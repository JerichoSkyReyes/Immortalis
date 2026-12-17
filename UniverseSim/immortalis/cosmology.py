"""
FLRW background solver for Project Immortalis.

This replaces the v7 three-fluid approximation. The substantive physical
changes are documented in CHANGELOG.md and justified in AUDIT.md; in summary:

  1. Radiation density is DERIVED from T_cmb and N_eff instead of being a
     hard-coded Omega_r = 9.1e-5.
  2. Neutrinos are treated as a separate species with the exact relativistic
     Fermi-Dirac energy integral, so they interpolate between rho ~ a^-4 and
     rho ~ a^-3 instead of being radiation forever. In v7 the massive
     neutrino was counted twice: once inside Planck's Omega_m (which includes
     omega_nu) and again inside Omega_r.
  3. Curvature and a CPL w(a) = w0 + wa(1-a) dark energy are supported.
  4. Dark-energy density follows from closure, so the flatness condition is an
     identity rather than something to test.
  5. The quadrature is composite Gauss-Legendre with a stated convergence
     order, and a(t) inversion is table + Newton instead of 55 bisections each
     costing a full 4096-point integral.

VALIDITY DOMAIN
---------------
This is a homogeneous, perfect-fluid background. It is NOT valid:
  * before e+e- annihilation (a < ~1e-9, T > ~0.5 MeV): the effective number
    of relativistic degrees of freedom g_*(T) changes from 106.75 to 10.75 to
    3.38, and the photon temperature does not scale as 1/a across e+e-
    annihilation. Outside the domain the solver raises unless explicitly
    overridden.
  * for perturbations of any kind. There is no transfer function here and
    no recombination. The sound horizon integral needs an end redshift:
    z_star and z_drag come from immortalis.recombination (RECFAST-type
    hydrogen and helium recombination, checked against CAMB, CLASS and
    Planck 2018 in RECOMBINATION.md) or from a published fit.
  * for anything spatial. This is a(t) and H(a), not a universe.

Pure standard library by design: the v7 README promised "no external
dependencies" and that property is preserved. numpy/scipy/camb are used only
by the optional validation suite.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from functools import lru_cache
from typing import List, Optional, Sequence, Tuple

from . import constants as K
from .parameters import CosmologyParameters, get_parameters

__all__ = ["Background", "SOLVER_VERSION", "OutsideValidityDomain",
           "fermi_dirac_energy_integral"]

SOLVER_VERSION = "immortalis.cosmology/2.0.0"

# Below this scale factor the constant-g_* assumption fails (see module docs).
A_MIN_VALID = 1.0e-9

_C = K.value("c")
_HBAR = K.value("hbar")
_KB = K.value("k_B")
_G = K.value("G")
_A_RAD = K.value("a_rad")
_MPC = K.value("Mpc")
_GYR = K.value("Gyr")
_EV = K.value("eV")


class OutsideValidityDomain(ValueError):
    """Raised when the background is evaluated where its physics does not hold."""


# ---------------------------------------------------------------------------
# Quadrature: composite Gauss-Legendre, pure Python
# ---------------------------------------------------------------------------

@lru_cache(maxsize=16)
def _gauss_legendre(n: int) -> Tuple[Tuple[float, ...], Tuple[float, ...]]:
    """Nodes and weights of n-point Gauss-Legendre on [-1, 1].

    Newton iteration on the Legendre polynomial. Exact for polynomials of
    degree <= 2n-1; error for smooth f falls faster than any power of 1/n.
    """
    nodes: List[float] = []
    weights: List[float] = []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        dp = 0.0
        for _ in range(100):
            p0, p1 = 1.0, 0.0
            for j in range(1, n + 1):
                p2, p1 = p1, p0
                p0 = ((2 * j - 1) * x * p1 - (j - 1) * p2) / j
            dp = n * (x * p0 - p1) / (x * x - 1.0)
            dx = -p0 / dp
            x += dx
            if abs(dx) < 1e-16:
                break
        nodes.append(x)
        weights.append(2.0 / ((1.0 - x * x) * dp * dp))
    return tuple(nodes), tuple(weights)


def _integrate(f, lo: float, hi: float, panels: int = 16, order: int = 20) -> float:
    """Composite Gauss-Legendre over [lo, hi]."""
    if hi == lo:
        return 0.0
    xs, ws = _gauss_legendre(order)
    width = (hi - lo) / panels
    half = 0.5 * width
    total = 0.0
    for p in range(panels):
        mid = lo + (p + 0.5) * width
        for x, w in zip(xs, ws):
            total += w * f(mid + half * x)
    return total * half


def _integrate_split(f, edges: Sequence[float], rtol: float = 1e-13
                     ) -> Tuple[float, float]:
    """Integrate over a pre-split domain, converging each piece separately.

    The cosmic-time integrand spans e^-92 in dynamic range over 46 e-folds of
    ln a. A single composite rule wastes almost all its panels in the region
    that contributes nothing, and stalls around 1e-10 relative. Splitting on
    the physical scales (radiation era, equality, Lambda era) lets each piece
    converge to near machine precision.
    """
    total = 0.0
    err = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        if hi <= lo:
            continue
        v, e = _integrate_converged(f, lo, hi, rtol=rtol, panels=4)
        total += v
        err += abs(e * v)
    return total, (err / abs(total) if total else 0.0)


def _log_edges(floor: float, top: float) -> Tuple[float, ...]:
    """Split points in ln a chosen on physical scales, clipped to [floor, top]."""
    cuts = [floor, -30.0, -23.0, -18.0, -14.0, -11.0, -9.0, -7.0, -5.0,
            -3.5, -2.5, -1.5, -0.8, -0.3, top]
    out = [floor]
    for c in cuts:
        if floor < c < top and c > out[-1]:
            out.append(c)
    out.append(top)
    return tuple(out)


def _integrate_converged(f, lo: float, hi: float, rtol: float = 1e-12,
                         panels: int = 8, order: int = 20,
                         max_panels: int = 4096) -> Tuple[float, float]:
    """Integrate, doubling the panel count until the estimate stops moving.

    Returns (value, estimated_relative_error). The error estimate is the
    relative change on the last doubling, which for a converging scheme bounds
    the true error from above by a safe margin.
    """
    prev = _integrate(f, lo, hi, panels, order)
    while panels < max_panels:
        panels *= 2
        cur = _integrate(f, lo, hi, panels, order)
        if cur == prev:
            return cur, 0.0
        err = abs(cur - prev) / max(abs(cur), 1e-300)
        if err < rtol:
            return cur, err
        prev = cur
    return prev, abs(err)


# ---------------------------------------------------------------------------
# Relativistic Fermi-Dirac energy integral
# ---------------------------------------------------------------------------

def fermi_dirac_energy_integral(y: float) -> float:
    """F(y) = int_0^inf x^2 sqrt(x^2 + y^2) / (exp(x) + 1) dx.

    Neutrinos decouple while ultra-relativistic, so their phase-space
    distribution stays frozen in MOMENTUM: f(p) = 1/(exp(pc/kT_nu) + 1) with
    T_nu ~ 1/a, even after they become non-relativistic. The Boltzmann factor
    therefore carries x = pc/kT_nu, not the energy. This is the standard
    treatment (Lesgourgues & Pastor 2006, Phys. Rept. 429, 307).

    Limits:
        F(0)     = 7 pi^4 / 120                  (ultra-relativistic)
        F(y->inf) ~ y * 3 zeta(3) / 2            (non-relativistic, rho = m n)
    """
    if y < 0:
        raise ValueError("y must be non-negative")
    # exp(-x) kills the integrand; 60 leaves a tail of order 1e-21.
    edges = (0.0, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 60.0)
    total = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        total += _integrate(lambda x: x * x * math.sqrt(x * x + y * y)
                            / (math.exp(x) + 1.0), lo, hi, panels=2, order=32)
    return total


F0_EXACT = 7.0 * math.pi ** 4 / 120.0        # 5.68219...
ZETA3 = 1.2020569031595942854


@lru_cache(maxsize=4)
def _nu_table(n: int) -> Tuple[Tuple[float, ...], Tuple[float, ...]]:
    """log10(y) -> log F(y), tabulated once per process.

    F(y) is a pure mathematical function with no cosmology in it, so the
    table is shared by every Background instance. Rebuilding it per instance
    cost ~1e5 quadrature evaluations each and dominated the test suite.
    """
    lo, hi = -12.0, 14.0
    logy = tuple(lo + (hi - lo) * i / (n - 1) for i in range(n))
    logF = tuple(math.log(fermi_dirac_energy_integral(10.0 ** v)) for v in logy)
    return logy, logF


@lru_cache(maxsize=4096)
def _three_p_over_rho_cached(y_key: int) -> float:
    """Pressure ratio, memoised on a quantised y so repeated calls are free."""
    y = 10.0 ** (y_key / 1000.0)
    F = fermi_dirac_energy_integral(y)
    if F <= 0.0:
        return 1.0
    edges = (0.0, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 60.0)
    P3 = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        P3 += _integrate(
            lambda x: x ** 4 / math.sqrt(x * x + y * y) / (math.exp(x) + 1.0),
            lo, hi, panels=2, order=32)
    return P3 / F


# ---------------------------------------------------------------------------
# Background
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class _Species:
    name: str
    kind: str          # 'matter' | 'photon' | 'neutrino' | 'curvature' | 'de'
    Omega0: float
    mass_eV: float = 0.0


class Background:
    """Homogeneous FLRW background for one parameter set.

    All densities are expressed as Omega_i(a) = rho_i(a) / rho_crit,0 so that

        H(a)^2 = H0^2 * sum_i Omega_i(a).
    """

    def __init__(self, params: Optional[CosmologyParameters] = None,
                 *, allow_outside_domain: bool = False,
                 nu_table_size: int = 512):
        self.params = params if params is not None else get_parameters()
        self.allow_outside_domain = allow_outside_domain
        p = self.params

        self.H0_SI = p.H0 * 1000.0 / _MPC                  # s^-1
        self.hubble_time_s = 1.0 / self.H0_SI
        self.hubble_distance_m = _C / self.H0_SI
        self.rho_crit0 = 3.0 * self.H0_SI ** 2 / (8.0 * math.pi * _G)  # kg m^-3

        h2 = p.h ** 2
        self.Omega_b = p.omega_b / h2
        self.Omega_cdm = p.omega_cdm / h2
        self.Omega_k = p.Omega_k

        # --- photons: fully determined by T_cmb (no free parameter) -------
        if p.T_cmb_K > 0.0:
            rho_gamma0 = _A_RAD * p.T_cmb_K ** 4 / _C ** 2   # kg m^-3
        else:
            rho_gamma0 = 0.0
        self.Omega_gamma = rho_gamma0 / self.rho_crit0

        # --- neutrinos ----------------------------------------------------
        # T_nu,0 = (4/11)^(1/3) T_gamma,0 * (N_eff / n_species)^(1/4).
        # The temperature correction is the CAMB-style way of reproducing
        # N_eff > 3 from incomplete decoupling: in the massless limit the
        # n_species together contribute exactly N_eff. It is an approximation
        # to the true non-thermal spectral distortion (Froustey et al. 2020).
        if p.n_nu_total > 0 and p.T_cmb_K > 0.0:
            self._T_nu0 = (p.T_cmb_K * (4.0 / 11.0) ** (1.0 / 3.0)
                           * (p.N_eff / p.n_nu_total) ** 0.25)
        else:
            self._T_nu0 = 0.0
        self._kT_nu0_eV = _KB * self._T_nu0 / _EV if self._T_nu0 else 0.0

        # One massless species, as a fraction of rho_gamma today.
        self._nu_massless_over_gamma = (
            (7.0 / 8.0) * (self._T_nu0 / p.T_cmb_K) ** 4 if p.T_cmb_K > 0 else 0.0)
        self.Omega_nu_massless_total = (
            p.n_massless * self._nu_massless_over_gamma * self.Omega_gamma)

        # Massive species: prefactor so that Omega_nu,i(a) =
        #   _nu_pref * F(y_i(a)) / a^4
        if self._T_nu0 > 0.0:
            rho_nu_rel_coeff = ((_KB * self._T_nu0) ** 4
                                / (math.pi ** 2 * (_HBAR * _C) ** 3 * _C ** 2))
            self._nu_pref = rho_nu_rel_coeff / self.rho_crit0
        else:
            self._nu_pref = 0.0
        self._m_nu_eV = tuple(p.m_nu_eV)

        # Interpolation table for F(y) in log y; F is smooth and monotone.
        self._build_nu_table(nu_table_size)

        self.Omega_nu0 = self.Omega_nu(1.0)
        self.Omega_nu_massive0 = self.Omega_nu_massive(1.0)
        self.Omega_nu_massless0 = self.Omega_nu_massless(1.0)
        self.Omega_m0 = self.Omega_b + self.Omega_cdm + self.Omega_nu_nonrel(1.0)
        self.Omega_r0 = self.Omega_gamma + self.Omega_nu_rel(1.0)

        # --- dark energy by closure --------------------------------------
        self.Omega_de = (1.0 - self.Omega_k - self.Omega_b - self.Omega_cdm
                         - self.Omega_gamma - self.Omega_nu0)

        # Planck-convention Omega_m: non-relativistic matter today, i.e.
        # (omega_b + omega_cdm + omega_nu_massive)/h^2. The MASSLESS species
        # are radiation and are excluded.
        self.Omega_m_planck_convention = (
            self.Omega_b + self.Omega_cdm + self.Omega_nu_massive0)

        self._t_table: Optional[Tuple[Tuple[float, ...], Tuple[float, ...]]] = None
        self._t_now: float = 0.0

    # ------------------------------------------------------------------
    # neutrino sector
    # ------------------------------------------------------------------
    def _build_nu_table(self, n: int) -> None:
        if not self._m_nu_eV or self._nu_pref == 0.0:
            self._nu_logy = ()
            self._nu_logF = ()
            return
        self._nu_logy, self._nu_logF = _nu_table(n)

    def _F(self, y: float) -> float:
        """F(y) by log-log linear interpolation on the precomputed table.

        Outside the table the analytic limits are exact to the shown order.
        """
        if y <= 0.0:
            return F0_EXACT
        ly = math.log10(y)
        if ly <= self._nu_logy[0]:
            return F0_EXACT
        if ly >= self._nu_logy[-1]:
            return y * 1.5 * ZETA3
        xs = self._nu_logy
        n = len(xs)
        step = (xs[-1] - xs[0]) / (n - 1)
        i = int((ly - xs[0]) / step)
        i = max(0, min(n - 2, i))
        f = (ly - xs[i]) / step
        return math.exp(self._nu_logF[i] * (1.0 - f) + self._nu_logF[i + 1] * f)

    def Omega_nu_massless(self, a: float) -> float:
        """Density parameter of the massless neutrino species (exact a^-4)."""
        if self._T_nu0 == 0.0:
            return 0.0
        return (self.params.n_massless * self._nu_massless_over_gamma
                * self.Omega_gamma / a ** 4)

    def Omega_nu_massive(self, a: float) -> float:
        """Density parameter of the MASSIVE neutrino species only.

        This is the quantity the familiar rule of thumb refers to:
            Omega_nu h^2 = sum(m_nu) / 93.14 eV   (non-relativistic limit).
        The total neutrino density, Omega_nu(), also contains the massless
        species, which are radiation and must not be folded into that rule.
        Conflating the two is a ~2% error in omega_nu today.
        """
        if not self._m_nu_eV or self._nu_pref == 0.0:
            return 0.0
        return sum(self._nu_pref * self._F(m * a / self._kT_nu0_eV) / a ** 4
                   for m in self._m_nu_eV)

    def Omega_nu(self, a: float) -> float:
        """Total neutrino density parameter at scale factor a."""
        return self.Omega_nu_massless(a) + self.Omega_nu_massive(a)

    def _three_p_over_rho(self, y: float) -> float:
        """3 p_nu / rho_nu for one species at dimensionless mass y.

            3p/rho = [int x^4 / sqrt(x^2+y^2) / (e^x+1) dx] / F(y)

        Equals 1 at y = 0 and falls as 1/y^2 in the non-relativistic limit.
        """
        if y <= 0.0:
            return 1.0
        if y < 1e-6:
            return 1.0
        if y > 1e8:
            return 0.0
        return _three_p_over_rho_cached(int(round(1000.0 * math.log10(y))))

    def Omega_nu_rel(self, a: float) -> float:
        """Part of the neutrino density that behaves as radiation (p = rho/3).

        Diagnostic only (z_eq conventions); never used inside H(a), where the
        full Omega_nu already carries the exact energy density.
        """
        if self._T_nu0 == 0.0:
            return 0.0
        total = self.Omega_nu_massless(a)
        for m in self._m_nu_eV:
            y = m * a / self._kT_nu0_eV
            rho_i = self._nu_pref * self._F(y) / a ** 4
            total += rho_i * self._three_p_over_rho(y)
        return total

    def Omega_nu_nonrel(self, a: float) -> float:
        return self.Omega_nu(a) - self.Omega_nu_rel(a)

    # ------------------------------------------------------------------
    # dark energy
    # ------------------------------------------------------------------
    def de_density_ratio(self, a: float) -> float:
        """rho_de(a) / rho_de(1) for w(a) = w0 + wa (1 - a) (CPL)."""
        w0, wa = self.params.w0, self.params.wa
        if w0 == -1.0 and wa == 0.0:
            return 1.0
        return a ** (-3.0 * (1.0 + w0 + wa)) * math.exp(-3.0 * wa * (1.0 - a))

    # ------------------------------------------------------------------
    # expansion
    # ------------------------------------------------------------------
    def _check(self, a: float) -> None:
        if a <= 0.0:
            raise ValueError("scale factor must be positive")
        if a < A_MIN_VALID and not self.allow_outside_domain:
            raise OutsideValidityDomain(
                f"a = {a:.3e} is below A_MIN_VALID = {A_MIN_VALID:.0e} "
                f"(T > ~0.5 MeV). The constant-g_* perfect-fluid background is "
                f"not valid there: g_*(T) changes and photons are reheated by "
                f"e+e- annihilation. Pass allow_outside_domain=True to "
                f"extrapolate anyway, and label the output MODEL/INVALID.")

    def E2(self, a: float) -> float:
        """(H/H0)^2."""
        self._check(a)
        return (self.Omega_b / a ** 3
                + self.Omega_cdm / a ** 3
                + self.Omega_gamma / a ** 4
                + self.Omega_nu(a)
                + self.Omega_k / a ** 2
                + self.Omega_de * self.de_density_ratio(a))

    def E(self, a: float) -> float:
        return math.sqrt(self.E2(a))

    def H(self, a: float) -> float:
        """Hubble rate in s^-1."""
        return self.H0_SI * self.E(a)

    def H_of_z(self, z: float) -> float:
        return self.H(1.0 / (1.0 + z))

    def H_km_s_Mpc(self, a: float) -> float:
        return self.H(a) * _MPC / 1000.0

    # ------------------------------------------------------------------
    # time
    # ------------------------------------------------------------------
    def age(self, a: float = 1.0, *, rtol: float = 1e-12,
            return_error: bool = False):
        """Cosmic time since a = 0, in seconds.

            t(a) = int_0^a da'/(a' H(a')) = int_{-inf}^{ln a} d(ln a')/H(a')

        The integrand falls as a'^2 in the radiation era, so truncating the
        lower limit at a_floor contributes about a_floor^2/(2 H0 sqrt(Omega_r)).
        With a_floor = 1e-20 that is of order 1e-21 s, which is below double
        precision relative to any age of interest.

        NOTE ON PHYSICAL MEANING: because the background is invalid below
        a ~ 1e-9, the first ~1 second of this integral is an extrapolation.
        Its numerical contribution to the present age is about 1e-17 of the
        total, so the age is unaffected, but t(a) for a < 1e-9 is not a
        physical prediction.
        """
        self._check(a)
        ln_a = math.log(a)
        floor = math.log(1e-20)
        if ln_a <= floor:
            raise ValueError("a below integration floor")
        saved = self.allow_outside_domain
        object.__setattr__(self, "allow_outside_domain", True)
        try:
            val, err = _integrate_split(
                lambda u: 1.0 / self.H(math.exp(u)),
                _log_edges(floor, ln_a), rtol=rtol)
        finally:
            object.__setattr__(self, "allow_outside_domain", saved)
        return (val, err) if return_error else val

    def age_Gyr(self, a: float = 1.0) -> float:
        return self.age(a) / _GYR

    def lookback_time(self, z: float) -> float:
        return self.age(1.0) - self.age(1.0 / (1.0 + z))

    def conformal_time(self, a: float = 1.0, *, rtol: float = 1e-12) -> float:
        """eta(a) = int_0^a da'/(a'^2 H(a')), in seconds."""
        self._check(a)
        floor = math.log(1e-20)
        saved = self.allow_outside_domain
        object.__setattr__(self, "allow_outside_domain", True)
        try:
            val, _ = _integrate_converged(
                lambda u: 1.0 / (math.exp(u) * self.H(math.exp(u))),
                floor, math.log(a), rtol=rtol)
        finally:
            object.__setattr__(self, "allow_outside_domain", saved)
        return val

    # ------------------------------------------------------------------
    # inverse: a(t)
    # ------------------------------------------------------------------
    def _ensure_t_table(self, n: int = 400) -> None:
        """Tabulate t(a) over the validity domain, built incrementally.

        Each entry is the previous one plus the integral over one small
        interval, so the table costs n cheap integrals rather than n
        full-range ones. Used only to bracket the Newton solve, which then
        refines against the exact integral.
        """
        if self._t_table is not None:
            return
        lo, hi = math.log(A_MIN_VALID), 0.0
        las = [lo + (hi - lo) * i / (n - 1) for i in range(n)]
        saved = self.allow_outside_domain
        object.__setattr__(self, "allow_outside_domain", True)
        try:
            f = lambda u: 1.0 / self.H(math.exp(u))
            t = self.age(math.exp(lo), rtol=1e-12)
            lts = [math.log(t)]
            for u0, u1 in zip(las[:-1], las[1:]):
                t += _integrate(f, u0, u1, panels=2, order=20)
                lts.append(math.log(t))
            # Pin the final entry to the exact present age so that
            # scale_at_age(age(1.0)) is representable and returns a = 1
            # instead of tripping the "beyond the data" guard by one ulp.
            self._t_now = self.age(1.0, rtol=1e-13)
            lts[-1] = math.log(self._t_now)
        finally:
            object.__setattr__(self, "allow_outside_domain", saved)
        self._t_table = (tuple(las), tuple(lts))

    def scale_at_age(self, t: float, *, exact: bool = True,
                     tol: float = 1e-13) -> float:
        """Invert t(a). Table lookup for the bracket, then Newton.

        dt/d(ln a) = 1/H(a), so Newton on ln a converges quadratically and
        needs no numerical derivative. v7 used 55 bisections, each evaluating
        a full 4096-point Simpson integral (~2.2e5 H evaluations per call);
        this needs the table once and then ~3 integrals per call.
        """
        if t <= 0.0:
            raise ValueError("positive cosmic time required")
        self._ensure_t_table()
        las, lts = self._t_table
        lt = math.log(t)
        if lt <= lts[0]:
            # radiation-era analytic continuation: t ~ a^2
            return math.exp(las[0] + 0.5 * (lt - lts[0]))
        if lt >= lts[-1]:
            # a == 1 exactly is a legitimate query, and round-off in t must
            # not turn it into an error. Anything genuinely beyond today is
            # refused.
            if t <= self._t_now * (1.0 + 1e-9):
                return 1.0
            raise ValueError(
                f"t = {t:.6e} s exceeds the present age "
                f"{self._t_now:.6e} s; this solver does not extrapolate "
                f"into the future (Omega_de and w(a) would have to be trusted "
                f"beyond the data).")
        lo_i, hi_i = 0, len(lts) - 1
        while hi_i - lo_i > 1:
            mid = (lo_i + hi_i) // 2
            if lts[mid] < lt:
                lo_i = mid
            else:
                hi_i = mid
        f = (lt - lts[lo_i]) / (lts[hi_i] - lts[lo_i])
        ln_a = las[lo_i] * (1.0 - f) + las[hi_i] * f
        if not exact:
            return math.exp(ln_a)
        for _ in range(60):
            a = math.exp(ln_a)
            resid = self.age(a, rtol=1e-13) - t
            if abs(resid) <= tol * t:
                return a
            ln_a -= resid * self.H(a)
            ln_a = min(0.0, max(math.log(A_MIN_VALID), ln_a))
        return math.exp(ln_a)

    # ------------------------------------------------------------------
    # distances
    # ------------------------------------------------------------------
    def comoving_distance(self, z: float, *, rtol: float = 1e-12) -> float:
        """Line-of-sight comoving distance in metres."""
        if z < 0:
            raise ValueError("z must be non-negative")
        if z == 0.0:
            return 0.0
        val, _ = _integrate_converged(
            lambda zz: _C / self.H(1.0 / (1.0 + zz)), 0.0, z, rtol=rtol)
        return val

    def transverse_comoving_distance(self, z: float) -> float:
        chi = self.comoving_distance(z)
        ok = self.Omega_k
        if abs(ok) < 1e-12:
            return chi
        dh = self.hubble_distance_m
        x = math.sqrt(abs(ok)) * chi / dh
        if ok > 0:
            return dh / math.sqrt(ok) * math.sinh(x)
        return dh / math.sqrt(-ok) * math.sin(x)

    def angular_diameter_distance(self, z: float) -> float:
        return self.transverse_comoving_distance(z) / (1.0 + z)

    def luminosity_distance(self, z: float) -> float:
        return self.transverse_comoving_distance(z) * (1.0 + z)

    # ------------------------------------------------------------------
    # diagnostics
    # ------------------------------------------------------------------
    def R_baryon_photon(self, a: float) -> float:
        """R = 3 rho_b / (4 rho_gamma); sets the baryon-photon sound speed."""
        return 3.0 * (self.Omega_b / a ** 3) / (4.0 * self.Omega_gamma / a ** 4)

    def sound_horizon(self, z_end: float, *, rtol: float = 1e-11) -> float:
        """Comoving sound horizon in metres, integrated from a=0 to z_end.

            r_s = int_0^{a_end} c_s da / (a^2 H),  c_s = c / sqrt(3 (1 + R)).

        z_end comes from outside this module: immortalis.recombination
        (Recombination.z_star / z_drag), a Boltzmann code or a published fit.
        On its own this is a probe of H(a) at high z; with the recombination
        module it gives r_star and r_drag (Recombination.acoustic_scales).
        """
        a_end = 1.0 / (1.0 + z_end)
        floor = math.log(1e-12)
        saved = self.allow_outside_domain
        object.__setattr__(self, "allow_outside_domain", True)
        try:
            def integrand(u: float) -> float:
                a = math.exp(u)
                cs = _C / math.sqrt(3.0 * (1.0 + self.R_baryon_photon(a)))
                return cs / (a * self.H(a))
            val, _ = _integrate_converged(integrand, floor, math.log(a_end),
                                          rtol=rtol, panels=16)
        finally:
            object.__setattr__(self, "allow_outside_domain", saved)
        return val

    def z_equality(self, *, definition: str = "planck") -> float:
        """Matter-radiation equality redshift.

        definition='planck'  : rho_b + rho_cdm  vs  rho_gamma + rho_nu(total)
        definition='photon'  : rho_b + rho_cdm  vs  rho_gamma
        definition='pressure': non-relativistic vs relativistic by pressure

        Which convention a published z_eq uses matters at the ~1% level, so
        the choice is explicit. 'planck' is the one compared against the
        Planck 2018 value in the validation suite.
        """
        def mismatch(ln_a: float) -> float:
            a = math.exp(ln_a)
            m = (self.Omega_b + self.Omega_cdm) / a ** 3
            if definition == "planck":
                r = self.Omega_gamma / a ** 4 + self.Omega_nu(a)
            elif definition == "photon":
                r = self.Omega_gamma / a ** 4
            elif definition == "pressure":
                m = m + self.Omega_nu_nonrel(a)
                r = self.Omega_gamma / a ** 4 + self.Omega_nu_rel(a)
            else:
                raise ValueError(f"unknown definition {definition!r}")
            return math.log(m / r)

        lo, hi = math.log(1e-8), 0.0
        saved = self.allow_outside_domain
        object.__setattr__(self, "allow_outside_domain", True)
        try:
            flo, fhi = mismatch(lo), mismatch(hi)
            if flo * fhi > 0:
                raise RuntimeError("no equality bracketed")
            for _ in range(200):
                mid = 0.5 * (lo + hi)
                fm = mismatch(mid)
                if flo * fm <= 0:
                    hi, fhi = mid, fm
                else:
                    lo, flo = mid, fm
                if hi - lo < 1e-15:
                    break
        finally:
            object.__setattr__(self, "allow_outside_domain", saved)
        return 1.0 / math.exp(0.5 * (lo + hi)) - 1.0

    def deceleration(self, a: float = 1.0) -> float:
        """q = -a a'' / a'^2, from the second Friedmann equation.

        q = (1/2) sum_i Omega_i(a) (1 + 3 w_i) / E^2
        """
        e2 = self.E2(a)
        w_de = self.params.w0 + self.params.wa * (1.0 - a)
        terms = (
            (self.Omega_b + self.Omega_cdm) / a ** 3 * 1.0,           # w=0
            self.Omega_gamma / a ** 4 * 2.0,                          # w=1/3
            self.Omega_nu_rel(a) * 2.0 + self.Omega_nu_nonrel(a) * 1.0,
            self.Omega_k / a ** 2 * 0.0,                              # w=-1/3
            self.Omega_de * self.de_density_ratio(a) * (1.0 + 3.0 * w_de),
        )
        return 0.5 * sum(terms) / e2

    # ------------------------------------------------------------------
    def summary(self) -> dict:
        """Every quantity the engine would report, each with a provenance tag."""
        p = self.params
        return {
            "parameter_set": p.name,
            "parameter_set_status": p.status,
            "parameter_hash": p.parameter_hash(),
            "solver_version": SOLVER_VERSION,
            "inputs": {
                "H0_km_s_Mpc": p.H0, "omega_b": p.omega_b,
                "omega_cdm": p.omega_cdm, "Omega_k": p.Omega_k,
                "N_eff": p.N_eff, "m_nu_eV": list(p.m_nu_eV),
                "T_cmb_K": p.T_cmb_K, "w0": p.w0, "wa": p.wa,
            },
            "derived": {
                "Omega_b": self.Omega_b,
                "Omega_cdm": self.Omega_cdm,
                "Omega_gamma": self.Omega_gamma,
                "Omega_nu_total_today": self.Omega_nu0,
                "Omega_nu_massive_today": self.Omega_nu_massive0,
                "Omega_nu_massless_today": self.Omega_nu_massless0,
                "omega_nu_massive_today": self.Omega_nu_massive0 * p.h ** 2,
                "sum_mnu_over_omega_nu_eV": (
                    p.sum_m_nu_eV / (self.Omega_nu_massive0 * p.h ** 2)
                    if self.Omega_nu_massive0 > 0 else float("nan")),
                "Omega_m_planck_convention": self.Omega_m_planck_convention,
                "Omega_r_today": self.Omega_r0,
                "Omega_de": self.Omega_de,
                "closure_residual": (self.Omega_b + self.Omega_cdm
                                     + self.Omega_gamma + self.Omega_nu0
                                     + self.Omega_k + self.Omega_de - 1.0),
                "rho_crit0_kg_m3": self.rho_crit0,
                "T_nu0_K": self._T_nu0,
                "age_Gyr": self.age_Gyr(),
                "z_eq_planck_definition": self.z_equality(),
                "q0": self.deceleration(1.0),
            },
            "validity": {
                "a_min": A_MIN_VALID,
                "z_max": 1.0 / A_MIN_VALID - 1.0,
                "caveat": "perfect-fluid background with constant g_*; "
                          "no perturbations, no recombination, no spatial "
                          "structure",
            },
        }


if __name__ == "__main__":
    import json
    bg = Background()
    print(json.dumps(bg.summary(), indent=2))
