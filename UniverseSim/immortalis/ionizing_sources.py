"""
Reionization driven by the measured light of galaxies and quasars.

reionization.py fixes the ionization history to a tanh shape through
Planck's optical depth, and igm.py takes the ionizing background from a
published model. Here the ionizing photons come from the measured
ultraviolet light of the sources, and the ionization history and the
optical depth follow from them.

SOURCES
-------
Galaxies. The rest-frame ultraviolet (1600 A) luminosity function of
Bouwens et al. 2021, AJ 162, 47, doi:10.3847/1538-3881/abf83e
(arXiv:2102.07775), Sect. 4.2, read 18 December 2026: Schechter
parameters that evolve smoothly with redshift,

    M*    = -20.89 - 1.09 (z - 2.46)               for z < 2.46
          = -21.03 - 0.04 (z - 6)                  for z > 2.46
    phi*  = 0.40e-3 Mpc^-3 10^(-0.33 (z-6) - 0.024 (z-6)^2)
    alpha = -1.94 - 0.11 (z - 6),

fitted to their measurements at z = 2 to 10 and extrapolated beyond. The
luminosity density rho_UV is integrated down to an absolute magnitude
M_lim. The rate of ionizing photons per comoving volume that reach the
intergalactic gas is

    N_gal = f_esc xi_ion rho_UV,

with the escape fraction f_esc and the photon production efficiency
xi_ion. The defaults, f_esc = 0.2, log10 xi_ion = 25.2 (Hz/erg) and
M_lim = -13, are those of Robertson et al. 2015, ApJL 802, L19,
doi:10.1088/2041-8205/802/2/L19 (arXiv:1502.02024). They quote xi_ion per
unit star formation rate, 10^53.14 photons s^-1 (M_sun/yr)^-1; with the
Madau & Dickinson conversion of 1.15e-28 M_sun/yr per erg/s/Hz this is
10^25.20 Hz/erg. f_esc may change with redshift as a power law in (1 + z).
Galaxies are taken to emit no photons above 4 Ry.

Quasars. The 912 A emissivity of Kulkarni, Worseck & Hennawi 2019, MNRAS
488, 1035, doi:10.1093/mnras/stz1493 (arXiv:1807.09774), Sect. 5.1: their
fit to epsilon_1450(z) for quasars brighter than M_1450 = -18 (or -21),
epsilon_912 = epsilon_1450 (912/1450)^0.61, with escape fraction one and
f_nu proportional to nu^-1.70 above 1 Ry. The alternative emissivity of
Madau & Haardt 2015, ApJL 813, L8, doi:10.1088/2041-8205/813/1/L8
(arXiv:1507.07678), Eq. 1, is used to reproduce their quasar-only
reionization.

Both luminosity functions were measured in a flat cosmology with
Omega_m = 0.3 and H0 = 70 km/s/Mpc. A luminosity density per comoving
volume scales with the assumed expansion as (1 + z)^2 H(z) (luminosities
go as D_L^2 and the volume of a thin shell as D_C^2 / H), so it is
converted to the engine's background by H(z) / H_ref(z). For galaxies the
characteristic magnitude is also shifted by 5 log10(D_C / D_C,ref), so
that the fixed faint-end limit M_lim keeps its meaning.

REIONIZATION
------------
The volume fractions of ionized hydrogen, Q_HII, and doubly ionized
helium, Q_HeIII, follow the "reionization equations" (Madau, Haardt & Rees
1999, ApJ 514, 648; in the form of Madau & Haardt 2015, Eqs. 2-5):

    dQ_HII/dt   = N_H / <n_H>  - Q_HII / t_rec,H
    dQ_HeIII/dt = N_He / <n_He> - Q_HeIII / t_rec,He
    t_rec,H  = [C (1 + chi)  <n_H> (1+z)^3 alpha_B(T)]^-1
    t_rec,He = [C (1 + 2 chi) <n_H> (1+z)^3 Z alpha_B(T / Z^2)]^-1,

with chi = n_He / n_H, Z = 2, N_H the photons between 1 and 4 Ry and N_He
those above 4 Ry. alpha_B is the case B coefficient of hydrogen in the fit
of Pequignot, Petitjean & Boisson 1991 that recombination.py uses. The
clumping factor C is constant (3, Robertson et al. 2015), or follows Shull
et al. 2012 (2.9 [(1+z)/6]^-1.1) or Finlator et al. 2012 (9.25 - 7.21
log10(1+z)), both as quoted by Madau & Haardt 2015. Each fraction is held
at 1 once it gets there, for as long as the photons outnumber the
recombinations. Helium is singly ionized together with hydrogen, so the
electron fraction is x_e = Q_HII (1 + chi) + chi Q_HeIII and the optical
depth leaves out the electrons left from recombination, as reionization.py
and Planck do.

The equations are integrated with the classical fourth-order Runge-Kutta
method on a fixed grid in redshift, and the step in which a fraction
reaches 1 is split there.

VALIDITY
--------
The sources are extrapolated: galaxies fainter than the measured
luminosity functions and above z = 10, quasars above z = 7. f_esc and xi_ion
are not measured for the galaxies that do the work, so the escape
fraction is a free parameter. The equations average over a patchy
process, assume that the mean free path of ionizing photons is short, and
describe the volume filled with ionized gas, not the ionization of the gas
inside it. Validation: IONIZING_SOURCES.md.

Pure standard library, like cosmology.py.
"""
from __future__ import annotations

import bisect
import copy
import math
from typing import Callable, Dict, List, Optional, Sequence, Tuple

from . import constants as K
from .cosmology import Background, _gauss_legendre
from .recombination import (M_H_MEAN_U, M_HE4_U, _PPB, _C, _G, _MPC, _SIGMA_T, _U)

__all__ = ["IonizingSources", "SourceReionization", "upper_gamma", "SOLVER_VERSION",
           "LF_BOUWENS2021", "LF_BOUWENS2021_TABLE", "QUASAR_EMISSIVITY"]

SOLVER_VERSION = "immortalis.ionizing_sources/1.0.0"

_H_ERG = K.value("h") * 1e7                  # erg s
_PC_CM = _MPC * 1e-6 * 100.0                 # cm per pc
# AB magnitude zero point, 3631 Jy (Oke & Gunn 1983), at 10 pc: L_nu in erg/s/Hz
_L_AB0 = 4.0 * math.pi * (10.0 * _PC_CM) ** 2 * 3631e-23
_MPC3_CM3 = (_MPC * 100.0) ** 3
_SEC_PER_GYR = K.value("Gyr")

# Bouwens et al. 2021, Sect. 4.2 (fit) and the table of Schechter parameters.
LF_BOUWENS2021 = dict(z_t=2.46, M_low=(-20.89, -1.09), M_high=(-21.03, -0.04),
                      phi=(0.40e-3, -0.33, -0.024), alpha=(-1.94, -0.11),
                      reference_cosmology=(0.3, 0.7, 70.0))
# (z, M*, phi* [Mpc^-3], alpha); z = 8.9 and 10.2 have M* fixed by the authors.
LF_BOUWENS2021_TABLE = (
    (2.1, -20.28, 4.0e-3, -1.52), (2.9, -20.87, 2.1e-3, -1.61),
    (3.8, -20.93, 1.69e-3, -1.69), (4.9, -21.10, 0.79e-3, -1.74),
    (5.9, -20.93, 0.51e-3, -1.93), (6.8, -21.15, 0.19e-3, -2.06),
    (7.9, -20.93, 0.09e-3, -2.23), (8.9, -21.15, 0.021e-3, -2.33),
    (10.2, -21.19, 0.0042e-3, -2.38),
)

# 912 A emissivity models, erg s^-1 Hz^-1 per comoving Mpc^3.
QUASAR_EMISSIVITY = {
    # Kulkarni et al. 2019, Eqs. 12-13 (epsilon_1450), times (912/1450)^0.61
    "kulkarni2019_m18": dict(log_e0=24.72, a=8.42, b=2.1, c=1.09, d=38.56,
                             alpha_uv=0.61, alpha_euv=1.70, z_max=None),
    "kulkarni2019_m21": dict(log_e0=23.91, a=8.26, b=1.3, c=1.62, d=13.6,
                             alpha_uv=0.61, alpha_euv=1.70, z_max=None),
    # Shen et al. 2020, Eq. 25 (global fit A, M_1450 < -18), already at 912 A
    "shen2020": dict(log_e0=24.108, a=5.865, b=-0.731, c=3.055, d=15.60,
                     alpha_uv=0.0, alpha_euv=1.70, z_max=None),
    # Madau & Haardt 2015, Eq. 1, zero above z_QSO = 12
    "madau_haardt2015": dict(alpha_euv=1.70, z_max=12.0),
}
_QUASAR_REF_COSMOLOGY = (0.3, 0.7, 70.0)
_E_HI_EV = 13.598                            # hydrogen threshold, as uv_background.py


def upper_gamma(s: float, x: float) -> float:
    """Upper incomplete gamma function Gamma(s, x) for any real s and x > 0.

    Integrated in u = ln t, where the integrand exp(s u - e^u) is smooth, with
    Gauss-Legendre panels of unit width up to u = 4.5 (e^-90 beyond).
    """
    if x <= 0.0:
        raise ValueError("upper_gamma needs x > 0")
    lo = math.log(x)
    hi = 4.5
    if lo >= hi:
        # x > 90: the asymptotic series is exact to double precision
        term, total = 1.0, 1.0
        for k in range(1, 30):
            term *= (s - k) / x
            total += term
            if abs(term) < 1e-17 * abs(total):
                break
        return x ** (s - 1.0) * math.exp(-x) * total
    n = max(1, int(math.ceil(hi - lo)))
    xs, ws = _GL20
    total = 0.0
    for i in range(n):
        a = lo + (hi - lo) * i / n
        b = lo + (hi - lo) * (i + 1) / n
        half, mid = 0.5 * (b - a), 0.5 * (a + b)
        total += half * sum(w * math.exp(s * (mid + half * t) - math.exp(mid + half * t))
                            for t, w in zip(xs, ws))
    return total


_GL20 = _gauss_legendre(20)
_GL8 = _gauss_legendre(8)


def _hubble_ref(z: float, cosmo: Tuple[float, float, float]) -> float:
    om, ol, h0 = cosmo
    return h0 * math.sqrt(om * (1.0 + z) ** 3 + ol + (1.0 - om - ol) * (1.0 + z) ** 2)


class IonizingSources:
    """Comoving rates of ionizing photons from galaxies and quasars.

    Parameters
    ----------
    background : Background, optional
        Expansion history the luminosity densities are converted to.
    escape_fraction : float
        f_esc at z = escape_pivot.
    escape_slope : float
        f_esc(z) = escape_fraction ((1+z) / (1+escape_pivot))^escape_slope,
        capped at 1. Zero keeps it constant.
    escape_curvature : float
        Multiplies f_esc by exp(c x^2) with x = ln((1+z) / (1+escape_pivot)),
        so that its logarithmic slope, escape_slope + 2 c x, changes with z.
    log_xi_ion : float
        log10 of the ionizing photons per unit 1600 A luminosity, Hz/erg.
    m_lim : float
        Faint limit of the galaxy luminosity function (absolute AB magnitude).
    galaxy_z_max : float, optional
        No galaxy photons above this redshift.
    quasars : str or None
        Key of QUASAR_EMISSIVITY, or None for galaxies alone.
    galaxies : bool
        False leaves the galaxies out.
    quasar_scale : float
        Factor on the quasar emissivity (1 keeps the published fit).
    quasar_alpha : float, optional
        Spectral index above 13.6 eV, f_nu ~ nu^-alpha (default: the one
        published with the emissivity).
    quasar_break_ev, quasar_alpha_high : float, optional
        A break: index quasar_alpha below quasar_break_ev and quasar_alpha_high
        above it. Give both or neither. Rising energies (e1, e2, ...) with the
        index above each make several breaks.
    """

    def __init__(self, background: Optional[Background] = None, *,
                 escape_fraction: float = 0.2, escape_slope: float = 0.0,
                 escape_pivot: float = 6.0, log_xi_ion: float = 25.2,
                 m_lim: float = -13.0, galaxy_z_max: Optional[float] = None,
                 quasars: Optional[str] = "kulkarni2019_m18",
                 quasar_alpha: Optional[float] = None, galaxies: bool = True,
                 quasar_scale: float = 1.0, quasar_break_ev: Optional[float] = None,
                 quasar_alpha_high: Optional[float] = None,
                 escape_curvature: float = 0.0):
        self.bg = background if background is not None else Background()
        if not 0.0 <= quasar_scale <= 100.0:
            raise ValueError("quasar_scale outside [0, 100]")
        if not 0.0 <= escape_fraction <= 1.0:
            raise ValueError("escape fraction outside [0, 1]")
        if quasars is not None and quasars not in QUASAR_EMISSIVITY:
            raise ValueError(f"unknown quasar emissivity {quasars!r}")
        if not -25.0 < m_lim < -5.0:
            raise ValueError("m_lim outside (-25, -5)")
        self.f_esc = float(escape_fraction)
        self.f_slope = float(escape_slope)
        self.f_pivot = float(escape_pivot)
        self.f_curve = float(escape_curvature)
        self.log_xi = float(log_xi_ion)
        self.m_lim = float(m_lim)
        self.galaxy_z_max = galaxy_z_max
        self.quasars = quasars
        self.galaxies = bool(galaxies)
        self.quasar_scale = float(quasar_scale)
        q = QUASAR_EMISSIVITY.get(quasars or "", {})
        self.quasar_alpha = float(quasar_alpha if quasar_alpha is not None
                                  else q.get("alpha_euv", 1.70))
        if (quasar_break_ev is None) != (quasar_alpha_high is None):
            raise ValueError("give both quasar_break_ev and quasar_alpha_high, or neither")
        if isinstance(quasar_break_ev, (tuple, list)):
            es, ups = tuple(map(float, quasar_break_ev)), tuple(map(float, quasar_alpha_high))
            if len(es) != len(ups) or not es or any(b <= a for a, b in zip((_E_HI_EV,) + es, es)) or min(ups) <= 0.0:
                raise ValueError("several breaks need rising energies above 13.6 eV and a positive index for each")
            self.quasar_break_ev, self.quasar_alpha_high = es, ups
        else:
            if quasar_break_ev is not None and not (quasar_break_ev > _E_HI_EV
                                                    and quasar_alpha_high > 0.0):
                raise ValueError("quasar_break_ev must be above 13.6 eV and quasar_alpha_high positive")
            self.quasar_break_ev = None if quasar_break_ev is None else float(quasar_break_ev)
            self.quasar_alpha_high = None if quasar_alpha_high is None else float(quasar_alpha_high)
        self._dc_cache: Dict[Tuple[float, ...], List[Tuple[float, float]]] = {}
        self._rho_cache: Dict[float, float] = {}

    def replace(self, **changes) -> "IonizingSources":
        """A copy with some settings changed. It shares the luminosity-density
        cache when the background and m_lim stay the same."""
        kw = dict(escape_fraction=self.f_esc, escape_slope=self.f_slope,
                  escape_pivot=self.f_pivot, log_xi_ion=self.log_xi, m_lim=self.m_lim,
                  galaxy_z_max=self.galaxy_z_max, quasars=self.quasars,
                  quasar_alpha=self.quasar_alpha, galaxies=self.galaxies,
                  quasar_scale=self.quasar_scale, quasar_break_ev=self.quasar_break_ev,
                  quasar_alpha_high=self.quasar_alpha_high,
                  escape_curvature=self.f_curve)
        if "quasars" in changes and "quasar_alpha" not in changes:
            kw["quasar_alpha"] = None
        kw.update(changes)
        new = IonizingSources(self.bg, **kw)
        new._dc_cache = self._dc_cache
        if new.m_lim == self.m_lim:
            new._rho_cache = self._rho_cache
        return new

    # -- cosmology conversion -----------------------------------------
    def _dc_ratio(self, z: float, cosmo: Tuple[float, float, float]) -> float:
        """D_C(engine) / D_C(reference) at z, interpolated on a 0.25 grid."""
        if z <= 0.0:
            return _hubble_ref(0.0, cosmo) / self.bg.params.H0
        key = cosmo
        if key not in self._dc_cache:
            grid = []
            d_ref = 0.0
            zs = [0.25 * i for i in range(0, 121)]
            for i, zz in enumerate(zs):
                if i > 0:
                    a, b = zs[i - 1], zz
                    half, mid = 0.5 * (b - a), 0.5 * (a + b)
                    d_ref += half * sum(w / _hubble_ref(mid + half * t, cosmo)
                                        for t, w in zip(*_GL8))
                if i == 0:
                    grid.append((zz, _hubble_ref(0.0, cosmo) / self.bg.params.H0))
                else:
                    # both in Mpc: d_ref is the integral of dz / H_ref in Mpc/(km/s)
                    d_eng = self.bg.comoving_distance(zz) / _MPC
                    grid.append((zz, d_eng / (d_ref * _C * 1e-3)))
            self._dc_cache[key] = grid
        grid = self._dc_cache[key]
        if z >= grid[-1][0]:
            return grid[-1][1]
        i = int(z / 0.25)
        (z0, r0), (z1, r1) = grid[i], grid[i + 1]
        return r0 + (r1 - r0) * (z - z0) / (z1 - z0)

    def _h_ratio(self, z: float, cosmo: Tuple[float, float, float]) -> float:
        return self.bg.H_km_s_Mpc(1.0 / (1.0 + z)) / _hubble_ref(z, cosmo)

    # -- galaxies ------------------------------------------------------
    @staticmethod
    def schechter(z: float) -> Tuple[float, float, float]:
        """Bouwens et al. 2021 (M*, phi* [Mpc^-3], alpha) at z, reference cosmology."""
        p = LF_BOUWENS2021
        if z < p["z_t"]:
            m_star = p["M_low"][0] + p["M_low"][1] * (z - p["z_t"])
        else:
            m_star = p["M_high"][0] + p["M_high"][1] * (z - 6.0)
        phi0, s1, s2 = p["phi"]
        phi = phi0 * 10.0 ** (s1 * (z - 6.0) + s2 * (z - 6.0) ** 2)
        alpha = p["alpha"][0] + p["alpha"][1] * (z - 6.0)
        return m_star, phi, alpha

    @staticmethod
    def luminosity_density_schechter(m_star: float, phi: float, alpha: float,
                                     m_lim: float) -> float:
        """Integral of L phi(L) down to absolute magnitude m_lim, erg/s/Hz per volume."""
        l_star = _L_AB0 * 10.0 ** (-0.4 * m_star)
        x_min = 10.0 ** (-0.4 * (m_lim - m_star))
        return phi * l_star * upper_gamma(alpha + 2.0, x_min)

    def rho_uv(self, z: float) -> float:
        """Galaxy luminosity density at 1600 A brighter than m_lim, erg/s/Hz/cMpc^3."""
        hit = self._rho_cache.get(z)
        if hit is not None:
            return hit
        m_star, phi, alpha = self.schechter(z)
        cosmo = LF_BOUWENS2021["reference_cosmology"]
        r = self._dc_ratio(z, cosmo)
        m_star -= 5.0 * math.log10(r)
        phi *= self._h_ratio(z, cosmo) / r ** 2
        val = self.luminosity_density_schechter(m_star, phi, alpha, self.m_lim)
        self._rho_cache[z] = val
        return val

    def escape(self, z: float) -> float:
        f = self.f_esc * ((1.0 + z) / (1.0 + self.f_pivot)) ** self.f_slope
        if self.f_curve != 0.0:
            f *= math.exp(self.f_curve * math.log((1.0 + z) / (1.0 + self.f_pivot)) ** 2)
        return min(1.0, f)

    def n_dot_galaxies(self, z: float) -> float:
        """Ionizing photons from galaxies reaching the gas, s^-1 per comoving Mpc^3."""
        if not self.galaxies or (self.galaxy_z_max is not None and z > self.galaxy_z_max):
            return 0.0
        return self.escape(z) * 10.0 ** self.log_xi * self.rho_uv(z)

    # -- quasars -------------------------------------------------------
    def epsilon_912(self, z: float) -> float:
        """Quasar emissivity at 912 A, erg/s/Hz per comoving Mpc^3 (engine cosmology)."""
        if self.quasars is None:
            return 0.0
        q = QUASAR_EMISSIVITY[self.quasars]
        if q["z_max"] is not None and z > q["z_max"]:
            return 0.0
        if self.quasars == "madau_haardt2015":
            e = 10.0 ** (25.15 * math.exp(-0.0026 * z) - 1.5 * math.exp(-1.3 * z))
        else:
            e = (10.0 ** q["log_e0"] * (1.0 + z) ** q["a"] * math.exp(-q["b"] * z)
                 / (math.exp(q["c"] * z) + q["d"])) * (912.0 / 1450.0) ** q["alpha_uv"]
        return self.quasar_scale * e * self._h_ratio(z, _QUASAR_REF_COSMOLOGY)

    def n_dot_quasars(self, z: float, band: str = "all") -> float:
        """Quasar photons, s^-1 per comoving Mpc^3: band 'H' (1-4 Ry), 'He' (> 4 Ry) or 'all'."""
        e = self.epsilon_912(z)
        if e == 0.0:
            return 0.0
        a = self.quasar_alpha
        if self.quasar_break_ev is None:
            total = e / (_H_ERG * a)
            above = total * 4.0 ** (-a)
        elif isinstance(self.quasar_break_ev, tuple):
            def photons(r):
                n, level, low, b = 0.0, 1.0, 1.0, a           # level: f_nu at low, of index b above it
                for top, up in zip(self.quasar_break_ev + (math.inf,), self.quasar_alpha_high + (1.0,)):
                    top /= _E_HI_EV
                    if top > r:
                        x = max(r, low)
                        n += level * ((x / low) ** -b - (top / low) ** -b) / b
                    level, low, b = level * (top / low) ** -b, top, up
                return n
            total, above = (e / _H_ERG * photons(r) for r in (1.0, 4.0))
        else:
            def photons(r):       # above r Ry, in units of e / h
                if r < rb:
                    return (r ** -a - rb ** -a) / a + rb ** -a / b
                return rb ** (b - a) * r ** -b / b
            b, rb = self.quasar_alpha_high, self.quasar_break_ev / _E_HI_EV
            total, above = (e / _H_ERG * photons(r) for r in (1.0, 4.0))
        return {"all": total, "He": above, "H": total - above}[band]

    def n_dot(self, z: float) -> float:
        """All ionizing photons (> 1 Ry) reaching the gas, s^-1 per comoving Mpc^3."""
        return self.n_dot_galaxies(z) + self.n_dot_quasars(z, "all")

    def describe(self) -> dict:
        broken = {} if self.quasar_break_ev is None else dict(
            quasar_break_ev=self.quasar_break_ev, quasar_alpha_high=self.quasar_alpha_high)
        if self.f_curve != 0.0:
            broken["escape_curvature"] = self.f_curve
        return dict(escape_fraction=self.f_esc, escape_slope=self.f_slope,
                    escape_pivot=self.f_pivot, log_xi_ion=self.log_xi, m_lim=self.m_lim,
                    galaxy_z_max=self.galaxy_z_max, galaxies=self.galaxies,
                    quasars=self.quasars, quasar_alpha=self.quasar_alpha, **broken)


CLUMPING = {
    "constant": None,
    "shull2012": lambda z: 2.9 * ((1.0 + z) / 6.0) ** -1.1,
    "finlator2012": lambda z: 9.25 - 7.21 * math.log10(1.0 + z),
}


def alpha_b_hydrogen(T: float) -> float:
    """Case B recombination coefficient of hydrogen, cm^3/s (Pequignot et al. 1991)."""
    a, b, c, d = _PPB
    t4 = T * 1e-4
    return 1e-13 * a * t4 ** b / (1.0 + c * t4 ** d)


class SourceReionization:
    """Ionized volume fractions of hydrogen and helium driven by IonizingSources.

    Parameters
    ----------
    sources : IonizingSources
    helium_fraction : float
        Primordial helium mass fraction.
    clumping : str or float
        'constant' (with clumping_value), 'shull2012', 'finlator2012', or a number.
    temperature : float
        Gas temperature for the recombination coefficients, K.
    z_start : float
        Both fractions are zero here.
    step : float
        Runge-Kutta step in redshift.
    floor : float
        Smallest clumping factor allowed (the Finlator fit goes below 1 at low z).
    """

    def __init__(self, sources: IonizingSources, *, helium_fraction: float = 0.2454,
                 clumping="constant", clumping_value: float = 3.0,
                 temperature: float = 2e4, z_start: float = 20.0, step: float = 0.01,
                 floor: float = 1.0):
        self.src = sources
        self.bg = sources.bg
        p = self.bg.params
        if not 0.0 < helium_fraction < 0.5:
            raise ValueError("helium mass fraction outside (0, 0.5)")
        if isinstance(clumping, (int, float)):
            self._clump = lambda z, c=float(clumping): c
            self.clumping = float(clumping)
        elif clumping == "constant":
            self._clump = lambda z, c=float(clumping_value): c
            self.clumping = float(clumping_value)
        elif clumping in CLUMPING:
            fn = CLUMPING[clumping]
            self._clump = lambda z: max(floor, fn(z))
            self.clumping = clumping
        else:
            raise ValueError(f"unknown clumping {clumping!r}")
        if not 1e3 <= temperature <= 1e5:
            raise ValueError("temperature outside [1e3, 1e5] K")
        if not 0.0 < step <= 0.1:
            raise ValueError("step outside (0, 0.1]")
        self.Y = float(helium_fraction)
        self.T = float(temperature)
        self.z_start = float(z_start)
        self.h = float(step)

        not4 = M_HE4_U / M_H_MEAN_U
        self.chi = self.Y / (not4 * (1.0 - self.Y))
        rho_b0 = 3.0 * (100e3 / _MPC) ** 2 * p.omega_b / (8.0 * math.pi * _G)
        n_H0 = rho_b0 * (1.0 - self.Y) / (M_H_MEAN_U * _U)        # m^-3, comoving
        self.n_H0_cm3 = n_H0 * 1e-6
        self.n_H_per_mpc3 = n_H0 * _MPC ** 3
        self._kappa = n_H0 * _SIGMA_T * _C
        self.alpha_H = alpha_b_hydrogen(self.T)
        self.alpha_He = 2.0 * alpha_b_hydrogen(self.T / 4.0)
        self._solve()

    # ------------------------------------------------------------------
    def _rates(self, z: float) -> Tuple[float, float, float, float]:
        """(source_H, sink_H, source_He, sink_He) per second at z."""
        s = self.src
        n_h = self.n_H_per_mpc3
        src_H = (s.n_dot_galaxies(z) + s.n_dot_quasars(z, "H")) / n_h
        src_He = s.n_dot_quasars(z, "He") / (self.chi * n_h)
        C = self._clump(z)
        nH = self.n_H0_cm3 * (1.0 + z) ** 3
        sink_H = C * (1.0 + self.chi) * nH * self.alpha_H
        sink_He = C * (1.0 + 2.0 * self.chi) * nH * self.alpha_He
        return src_H, sink_H, src_He, sink_He

    def _dtdz(self, z: float) -> float:
        return -1.0 / ((1.0 + z) * self.bg.H(1.0 / (1.0 + z)))

    def _deriv(self, z: float, q: Tuple[float, float], held: Tuple[bool, bool],
               rates=None) -> Tuple[float, float]:
        r = rates if rates is not None else self._rates(z)
        dtdz = self._dtdz(z)
        out = []
        for k, (src, sink) in enumerate(((r[0], r[1]), (r[2], r[3]))):
            dqdt = src - q[k] * sink
            if held[k] and dqdt >= 0.0:
                dqdt = 0.0
            out.append(dqdt * dtdz)
        return out[0], out[1]

    def _rk4(self, z: float, q, held, h: float, cache=None):
        """One step from z to z - h (h > 0)."""
        c = cache or {}
        r0 = c.get(0) or self._rates(z)
        rm = c.get(1) or self._rates(z - 0.5 * h)
        r1 = c.get(2) or self._rates(z - h)
        k1 = self._deriv(z, q, held, r0)
        q2 = tuple(q[i] - 0.5 * h * k1[i] for i in range(2))
        k2 = self._deriv(z - 0.5 * h, q2, held, rm)
        q3 = tuple(q[i] - 0.5 * h * k2[i] for i in range(2))
        k3 = self._deriv(z - 0.5 * h, q3, held, rm)
        q4 = tuple(q[i] - h * k3[i] for i in range(2))
        k4 = self._deriv(z - h, q4, held, r1)
        return tuple(q[i] - h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
                     for i in range(2))

    def _solve(self) -> None:
        h = self.h
        n = int(round(self.z_start / h))
        zs = [self.z_start - i * h for i in range(n + 1)]
        zs[-1] = 0.0
        # rates at every node and mid-point, computed once
        half = [self._rates(self.z_start - 0.5 * i * h) for i in range(2 * n + 1)]
        q = (0.0, 0.0)
        held = [False, False]
        self.events: Dict[str, List[float]] = {"HII_full": [], "HeIII_full": [],
                                                "HII_released": [], "HeIII_released": []}
        nodes = [(zs[0], q[0], q[1])]
        for i in range(n):
            z0, z1 = zs[i], zs[i + 1]
            hh = z0 - z1
            cache = {0: half[2 * i], 1: half[2 * i + 1], 2: half[2 * i + 2]} if abs(hh - h) < 1e-12 else None
            qn = self._rk4(z0, q, tuple(held), hh, cache)
            crossed = [not held[k] and qn[k] > 1.0 for k in range(2)]
            if any(crossed):
                # split the step where the first fraction reaches 1
                lo, hi = 0.0, hh
                k_first = None
                for _ in range(60):
                    mid = 0.5 * (lo + hi)
                    qm = self._rk4(z0, q, tuple(held), mid)
                    if any(not held[k] and qm[k] > 1.0 for k in range(2)):
                        hi = mid
                    else:
                        lo = mid
                qm = self._rk4(z0, q, tuple(held), hi)
                k_first = max(range(2), key=lambda k: (not held[k]) * qm[k])
                zc = z0 - hi
                qc = [min(1.0, qm[0]), min(1.0, qm[1])]
                qc[k_first] = 1.0
                held[k_first] = True
                self.events[("HII", "HeIII")[k_first] + "_full"].append(zc)
                nodes.append((zc, qc[0], qc[1]))
                q = tuple(qc)
                qn = self._rk4(zc, q, tuple(held), zc - z1)
                qn = tuple(min(1.0, x) if held[k] else x for k, x in enumerate(qn))
                if any(not held[k] and qn[k] > 1.0 for k in range(2)):
                    # the other fraction also crosses in the same step: one more split
                    k2 = 1 - k_first
                    lo, hi = 0.0, zc - z1
                    for _ in range(60):
                        mid = 0.5 * (lo + hi)
                        if self._rk4(zc, q, tuple(held), mid)[k2] > 1.0:
                            hi = mid
                        else:
                            lo = mid
                    qm = list(self._rk4(zc, q, tuple(held), hi))
                    zc2 = zc - hi
                    qm[k2] = 1.0
                    held[k2] = True
                    self.events[("HII", "HeIII")[k2] + "_full"].append(zc2)
                    nodes.append((zc2, min(1.0, qm[0]), min(1.0, qm[1])))
                    q = (min(1.0, qm[0]), min(1.0, qm[1]))
                    qn = self._rk4(zc2, q, tuple(held), zc2 - z1)
            # release a held fraction when recombinations win
            r = self._rates(z1)
            for k, (src, sink) in enumerate(((r[0], r[1]), (r[2], r[3]))):
                if held[k] and src < sink:
                    held[k] = False
                    self.events[("HII", "HeIII")[k] + "_released"].append(z1)
            q = tuple(min(1.0, x) if held[k] else x for k, x in enumerate(qn))
            nodes.append((z1, q[0], q[1]))
        nodes.sort(key=lambda t: t[0])
        self._z = [t[0] for t in nodes]
        self._qH = [t[1] for t in nodes]
        self._qHe = [t[2] for t in nodes]

    def with_neutral(self, x_HI: Callable[[float], float], z_full: Optional[float],
                     z_min: float = 0.0) -> "SourceReionization":
        """A copy whose hydrogen follows the neutral fraction x_HI(z), solved
        elsewhere (uv_background, count_photons), down to z_min; below z_min it
        keeps the value there. z_full is where the last of it was ionized.
        Helium is unchanged."""
        out = copy.copy(self)
        out._qH = [1.0 - x_HI(max(z, z_min)) for z in self._z]
        out.events = dict(self.events, HII_full=[] if z_full is None else [z_full], HII_released=[])
        out.clumping = "photons counted"
        return out

    def with_helium(self, Q_HeIII: Callable[[float], float], z_full: Optional[float],
                    z_min: float = 0.0) -> "SourceReionization":
        """The same for the share of helium that is fully ionized (uv_background,
        count_helium). z_full is where the last space outside the bubbles was
        ionized. Hydrogen is unchanged."""
        out = copy.copy(self)
        out._qHe = [Q_HeIII(max(z, z_min)) for z in self._z]
        out.events = dict(self.events, HeIII_full=[] if z_full is None else [z_full], HeIII_released=[])
        return out

    # ------------------------------------------------------------------
    def _interp(self, z: float, arr: Sequence[float]) -> float:
        if z >= self.z_start:
            return 0.0
        if z <= 0.0:
            return arr[0]
        j = bisect.bisect_right(self._z, z)
        z0, z1 = self._z[j - 1], self._z[j]
        w = (z - z0) / (z1 - z0) if z1 > z0 else 0.0
        return arr[j - 1] + w * (arr[j] - arr[j - 1])

    def Q_HII(self, z: float) -> float:
        return min(1.0, self._interp(z, self._qH))

    def Q_HeIII(self, z: float) -> float:
        return min(1.0, self._interp(z, self._qHe))

    def x_HI(self, z: float) -> float:
        return 1.0 - self.Q_HII(z)

    def x_e(self, z: float) -> float:
        """Free electrons per hydrogen nucleus from reionization (residual left out)."""
        return self.Q_HII(z) * (1.0 + self.chi) + self.chi * self.Q_HeIII(z)

    def dtau_dz(self, z: float, helium_double: bool = True) -> float:
        x = self.x_e(z) if helium_double else self.Q_HII(z) * (1.0 + self.chi)
        return x * self._kappa * (1.0 + z) ** 2 / self.bg.H(1.0 / (1.0 + z))

    def optical_depth(self, z: Optional[float] = None, helium_double: bool = True) -> float:
        """Thomson optical depth from today to z (default z_start).

        The integrand is piecewise linear between the solution's nodes, so the
        sum runs over those intervals with 8-point Gauss-Legendre.
        """
        z_hi = self.z_start if z is None else min(float(z), self.z_start)
        edges = [x for x in self._z if 0.0 <= x <= z_hi]
        if not edges or edges[-1] < z_hi:
            edges.append(z_hi)
        s = 0.0
        for a, b in zip(edges[:-1], edges[1:]):
            if b <= a:
                continue
            half, mid = 0.5 * (b - a), 0.5 * (a + b)
            s += half * sum(w * self.dtau_dz(mid + half * t, helium_double)
                            for t, w in zip(*_GL8))
        return s

    @property
    def tau(self) -> float:
        return self.optical_depth()

    def redshift_at(self, level: float, species: str = "HII") -> Optional[float]:
        """Highest redshift at which Q reaches `level` on its way up (None if never)."""
        arr = self._qH if species == "HII" else self._qHe
        zs = self._z
        for j in range(len(zs) - 1, 0, -1):
            if arr[j] < level <= arr[j - 1]:
                w = (level - arr[j]) / (arr[j - 1] - arr[j])
                return zs[j] + w * (zs[j - 1] - zs[j])
        return None

    def photons_per_hydrogen_per_gyr(self, z: float) -> float:
        """N_ion / <n_H> in photons per hydrogen atom per Gyr (all photons > 1 Ry)."""
        return self.src.n_dot(z) / self.n_H_per_mpc3 * _SEC_PER_GYR

    def table(self, redshifts: Sequence[float]) -> List[Dict[str, float]]:
        out = []
        for z in redshifts:
            out.append(dict(z=float(z), Q_HII=self.Q_HII(z), Q_HeIII=self.Q_HeIII(z),
                            x_e=self.x_e(z), clumping=self._clump(z),
                            n_dot_galaxies=self.src.n_dot_galaxies(z),
                            n_dot_quasars=self.src.n_dot_quasars(z, "all"),
                            rho_uv=self.src.rho_uv(z)))
        return out

    def summary(self) -> dict:
        tau = self.tau
        tau_noHe = self.optical_depth(helium_double=False)
        tau_H = tau_noHe / (1.0 + self.chi)
        full_H = self.events["HII_full"][0] if self.events["HII_full"] else None
        return dict(
            solver=SOLVER_VERSION, sources=self.src.describe(),
            helium_fraction=self.Y, chi=self.chi, clumping=self.clumping,
            temperature=self.T, z_start=self.z_start, step=self.h,
            z_HII_half=self.redshift_at(0.5, "HII"),
            z_HII_0p9=self.redshift_at(0.9, "HII"),
            z_HII_full=full_H,
            z_HeIII_half=self.redshift_at(0.5, "HeIII"),
            z_HeIII_full=self.events["HeIII_full"][0] if self.events["HeIII_full"] else None,
            Q_HeIII_at_HII_full=self.Q_HeIII(full_H) if full_H is not None else None,
            tau=tau, tau_helium_share=1.0 - tau_H / tau if tau > 0 else None,
            events=self.events)


if __name__ == "__main__":
    src = IonizingSources()
    rei = SourceReionization(src)
    s = rei.summary()
    for k in ("z_HII_half", "z_HII_full", "z_HeIII_full", "tau", "tau_helium_share"):
        print(k, s[k])
