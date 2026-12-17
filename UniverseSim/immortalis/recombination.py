"""
Recombination of hydrogen and helium, and the gas temperature after it.

Until this module the engine took the redshifts of last scattering (z_star)
and of the end of baryon drag (z_drag) from Planck, and the gas temperature
and free-electron fraction at the start of the volume runs from CAMB. Here
they are computed: the free-electron fraction x_e(z) = n_e/n_H, the gas
temperature T_m(z), the Thomson optical depth, z_star, z_drag, the sound
horizons at both and the acoustic angle 100 theta_star.

MODEL
-----
The effective three-level atom of RECFAST:

  * Seager, Sasselov & Scott 1999, ApJ 523, L1 and 2000, ApJS 128, 407
    (arXiv:astro-ph/9909275, astro-ph/9912182): Peebles-type equations for
    H and He I, Saha equilibrium for the earlier stages, the hydrogen
    fudge factor F and the Compton equation for the gas temperature.
  * Wong, Moss & Scott 2008, MNRAS 386, 1023 (arXiv:0711.1357, RECFAST 1.4):
    He I singlet and triplet escape probabilities, hydrogen continuum
    opacity in the He I lines (fit of Kholupenko, Ivanchik & Varshalovich
    2007) and the helium fudge exponent b_He.
  * Rubino-Martin, Chluba, Fendt & Wandelt 2010, MNRAS 403, 439
    (arXiv:0910.4383, RECFAST 1.5): F = 1.125 and a two-Gaussian correction
    of the Peebles K factor in ln(1+z) that stands in for the multilevel
    effects computed by CosmoRec and HyRec.

The equations, atomic data and fitted rates follow RECFAST 1.5.2 as CAMB
carries it (fortran/recfast.f90 in CAMB 2.0.5, read 17 December 2026). The
code here was written from those equations; no CAMB or RECFAST code is
copied. Two parameter sets are offered:

  'planck'   RECFAST 1.5.2 values, the ones behind the Planck 2018 tables.
  'cosmorec' CAMB 2.0.5's default refit to CosmoRec, with its extra helium
             rate factor between z = 1500 and 3000.

Differences from CAMB's own RECFAST, by design:

  * The whole helium-hydrogen-temperature system after helium leaves Saha
    equilibrium is integrated implicitly (a Rosenbrock method). Hydrogen is
    never switched to Saha, and the gas temperature is never switched to a
    tightly coupled approximation. CAMB 2.0.5 does the first by default and
    the second with RECFAST's switch at t_Compton = 1e-3 t_Hubble.
  * The expansion rate is the engine's own Background (exact neutrino
    energy integral), not CAMB's.
  * The helium Saha switch redshift is solved for exactly instead of being
    found on CAMB's redshift grid.

VALIDITY
--------
Standard recombination with no energy injection, no reionization and no
heating other than Compton scattering on the CMB. x_e is per hydrogen
nucleus. The model is a fit to multilevel codes; its accuracy is that of
the fit (a few parts in 1e3 in x_e near z ~ 1100 against CosmoRec and
HyRec), not that of the integrator. The validation report compares it with
CAMB, with CLASS running HyRec 2020 and with Planck 2018.

Pure standard library, like cosmology.py.
"""

from __future__ import annotations

import bisect
import math
from typing import Dict, List, Optional, Sequence, Tuple

from . import constants as K
from .cosmology import Background, _gauss_legendre

__all__ = ["Recombination", "RECFAST_PARAMETERS", "SOLVER_VERSION",
           "ATOMIC_DATA"]

SOLVER_VERSION = "immortalis.recombination/1.0.0"

_C = K.value("c")
_H = K.value("h")
_KB = K.value("k_B")
_G = K.value("G")
_ME = K.value("m_e")
_U = K.value("u")
_MPC = K.value("Mpc")
_A_RAD = K.value("a_rad")
# Thomson cross section from the registry: (8 pi / 3) r_e^2, r_e = alpha^2 a_0.
_SIGMA_T = 8.0 * math.pi / 3.0 * (K.value("alpha") ** 2 * K.value("a_0")) ** 2

# ---------------------------------------------------------------------------
# Atomic data. Wavenumbers in m^-1, rates in s^-1, cross sections in m^2.
# Values as tabulated in RECFAST 1.5.2 (see module docstring), with the
# primary references RECFAST gives for each.
# ---------------------------------------------------------------------------
ATOMIC_DATA: Dict[str, Tuple[float, str]] = {
    "L_H_ion": (1.096787737e7, "H 1s ionization (RECFAST)"),
    "L_H_alpha": (8.225916453e6, "H Lyman alpha, mean of 2p_1/2 and 2p_3/2"),
    "L_He1_ion": (1.98310772e7, "He I ionization, Drake 1993"),
    "L_He2_ion": (4.389088863e7, "He II ionization, J. Phys. Chem. Ref. Data 1987"),
    "L_He_2s": (1.66277434e7, "He I 2^1S, Drake 1993"),
    "L_He_2p": (1.71134891e7, "He I 2^1P, Drake 1993"),
    "L_He_2Pt": (1.690871466e7, "He I 2^3P, Drake & Morton 2007"),
    "L_He_2St": (1.5985597526e7, "He I 2^3S, Drake & Morton 2007"),
    "L_He2St_ion": (3.8454693845e6, "He I 2^3S ionization, Drake & Morton 2007"),
    "Lambda_H": (8.2245809, "H 2s-1s two-photon rate"),
    "Lambda_He": (51.3, "He I 2^1S-1^1S two-photon rate, Dalgarno"),
    "A2P_s": (1.798287e9, "He I 2^1P-1^1S, Morton, Wu & Drake 2006"),
    "A2P_t": (177.58, "He I 2^3P-1^1S, Lach & Pachucki 2001"),
    "sigma_He_2Ps": (1.436289e-22, "H photoionization at the He I singlet line, Hummer & Storey 1998"),
    "sigma_He_2Pt": (1.484872e-22, "H photoionization at the He I triplet line, Hummer & Storey 1998"),
}

# Atomic masses, AME2020 (Wang et al. 2021, Chinese Phys. C 45, 030003), in u.
# Deuterium recombines like hydrogen, so "hydrogen" here is 1H plus D with the
# measured primordial D/H of Cooke, Pettini & Steidel 2018 (ApJ 855, 102),
# (2.527 +/- 0.030) x 1e-5. Leaving D out would change n_H by 2.5e-5.
M_H1_U = 1.00782503223
M_H2_U = 2.01410177812
M_HE4_U = 4.00260325413
D_OVER_H = 2.527e-5
M_H_MEAN_U = (M_H1_U + D_OVER_H * M_H2_U) / (1.0 + D_OVER_H)

# Recombination-coefficient fits used by RECFAST.
_PPB = (4.309, -0.6166, 0.6703, 0.5300)    # Pequignot, Petitjean & Boisson 1991, case B H
_VF = (10.0 ** -16.744, 0.711)              # Verner & Ferland 1996 type fit, He I singlet
_TRIP = (10.0 ** -16.306, 0.761)            # He I triplets, Hummer & Storey table fit
_T0_VF = 10.0 ** 0.477121
_T1_VF = 10.0 ** 5.114
# Kholupenko, Ivanchik & Varshalovich 2007 continuum-opacity fit shapes.
_PB_S, _PB_T, _QB_T = 0.36, 0.66, 0.9
# Helium is dropped from the equations once x_He falls below this (RECFAST).
_X_HE_FREEZE = 1e-8
# Redshifts (scaled to T_cmb = 2.7255 K) at which the Saha stages change (RECFAST).
_T_REF = 2.7255
_Z_ALL_IONIZED = 8000.0
_Z_HEIII_END = 5000.0
_Z_HEII_SAHA = 3500.0

RECFAST_PARAMETERS: Dict[str, Dict[str, float]] = {
    "planck": dict(fudge_H=1.125, fudge_He=0.86, he_rate_correction=0.0,
                   A1=-0.14, A2=0.079, z1=7.28, z2=6.73, w1=0.18, w2=0.33),
    "cosmorec": dict(fudge_H=1.125, fudge_He=0.8472367977, he_rate_correction=1.0,
                     A1=-0.1395272483, A2=0.0729891952, z1=7.2813061282,
                     z2=6.7667038679, w1=0.1638966410, w2=0.2785834127),
}
# CAMB 2.0.5 helium rate factor for 'cosmorec', 1500 < z < 3000.
_HE_RATE = dict(a0=0.07805480599148856, a1=0.899368710079757,
                a2=-3.063896868095767, d2=3.752520187028219,
                d4=18.126758791787946, z0=1968.1134791219417,
                width=774.0312440582285, zmin=1500.0, zmax=3000.0)


def _atomic(name: str) -> float:
    return ATOMIC_DATA[name][0]


def _escape(tau: float) -> float:
    """Sobolev escape probability (1 - exp(-tau)) / tau."""
    if abs(tau) < 1e-6:
        return 1.0 - tau / 2.0 + tau * tau / 6.0
    return -math.expm1(-tau) / tau


def _solve3(m: List[List[float]], b: Sequence[float]) -> List[float]:
    """Gaussian elimination with partial pivoting for a small dense system."""
    n = len(b)
    a = [row[:] + [b[i]] for i, row in enumerate(m)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(a[r][col]))
        if a[piv][col] == 0.0:
            raise ZeroDivisionError("singular Rosenbrock matrix")
        a[col], a[piv] = a[piv], a[col]
        for r in range(col + 1, n):
            f = a[r][col] / a[col][col]
            if f:
                for c in range(col, n + 1):
                    a[r][c] -= f * a[col][c]
    x = [0.0] * n
    for r in range(n - 1, -1, -1):
        s = a[r][n] - sum(a[r][c] * x[c] for c in range(r + 1, n))
        x[r] = s / a[r][r]
    return x


class Recombination:
    """Ionization and gas temperature from z = 1e4 to 0 for one background.

    Parameters
    ----------
    background : Background, optional
        Expansion history. Defaults to the engine's default parameter set.
    helium_fraction : float
        Primordial helium mass fraction Y_He (CAMB's YHe convention:
        rho_He / rho_b with atomic masses). It is an input here, not a
        prediction; standard nucleosynthesis gives about 0.245 for Planck's
        baryon density.
    model : 'planck' or 'cosmorec'
        RECFAST fudge parameters (see RECFAST_PARAMETERS).
    rtol : float
        Relative tolerance of the implicit integrator.
    """

    def __init__(self, background: Optional[Background] = None, *,
                 helium_fraction: float = 0.2454, model: str = "planck",
                 rtol: float = 1e-7, z_initial: float = 1.0e4,
                 max_step_frac: float = 0.005):
        if model not in RECFAST_PARAMETERS:
            raise ValueError(f"unknown model {model!r}; use one of "
                             f"{sorted(RECFAST_PARAMETERS)}")
        if not 0.0 < helium_fraction < 0.5:
            raise ValueError("helium mass fraction outside (0, 0.5)")
        self.bg = background if background is not None else Background()
        p = self.bg.params
        if p.T_cmb_K <= 0.0 or p.omega_b <= 0.0:
            raise ValueError("recombination needs photons and baryons")
        self.model = model
        self.fit = dict(RECFAST_PARAMETERS[model])
        self.Y = float(helium_fraction)
        self.rtol = float(rtol)
        self.z_initial = float(z_initial)
        self.max_step_frac = float(max_step_frac)
        self.T0 = p.T_cmb_K

        m_H = M_H_MEAN_U * _U
        self.m_H = m_H
        self.not4 = M_HE4_U / M_H_MEAN_U
        self.fHe = self.Y / (self.not4 * (1.0 - self.Y))       # n_He / n_H
        rho_b0 = 3.0 * (100e3 / _MPC) ** 2 * p.omega_b / (8.0 * math.pi * _G)
        self.n_H0 = rho_b0 * (1.0 - self.Y) / m_H               # m^-3 today

        hc_k = _H * _C / _KB
        self.CR = 2.0 * math.pi * (_ME / _H) * (_KB / _H)
        self.CB1 = hc_k * _atomic("L_H_ion")
        self.CB1_He1 = hc_k * _atomic("L_He1_ion")
        self.CB1_He2 = hc_k * _atomic("L_He2_ion")
        self.CDB = hc_k * (_atomic("L_H_ion") - _atomic("L_H_alpha"))
        self.CDB_He = hc_k * (_atomic("L_He1_ion") - _atomic("L_He_2s"))
        self.CL = hc_k * _atomic("L_H_alpha")
        self.CL_He = hc_k * _atomic("L_He_2s")
        self.CK = 1.0 / (8.0 * math.pi * _atomic("L_H_alpha") ** 3)
        self.CK_He = 1.0 / (8.0 * math.pi * _atomic("L_He_2p") ** 3)
        self.Bfact = hc_k * (_atomic("L_He_2p") - _atomic("L_He_2s"))
        self.CL_PSt = hc_k * (_atomic("L_He_2Pt") - _atomic("L_He_2St"))
        self.C_2St = hc_k * _atomic("L_He_2St")
        self.C_2St_ion = hc_k * _atomic("L_He2St_ion")
        self.CT = (8.0 / 3.0) * (_SIGMA_T / (_ME * _C)) * _A_RAD

        self._h_cache = (float("nan"), 0.0)
        self.n_rhs_calls = 0
        self.n_steps = 0
        self.n_rejected = 0
        self._solve()
        self._tau_table: Optional[Tuple[List[float], List[float], List[float]]] = None

    # ------------------------------------------------------------------
    # helpers
    # ------------------------------------------------------------------
    def _zs(self, z: float) -> float:
        """Redshift rescaled to T_cmb = 2.7255 K, used for RECFAST's switches."""
        return self.T0 / _T_REF * (1.0 + z) - 1.0

    def _hubble(self, z: float) -> float:
        if z != self._h_cache[0]:
            self._h_cache = (z, self.bg.H(1.0 / (1.0 + z)))
        return self._h_cache[1]

    def _saha_rhs(self, z: float, chi_temp: float) -> float:
        """(2 pi m_e k T / h^2)^(3/2) exp(-chi/kT) / n_H at T = T_cmb(1+z)."""
        T0 = self.T0
        return math.exp(1.5 * math.log(self.CR * T0 / (1.0 + z))
                        - chi_temp / (T0 * (1.0 + z))) / self.n_H0

    def _saha_heiii(self, z: float) -> float:
        rhs = self._saha_rhs(z, self.CB1_He2)
        f = self.fHe
        return 0.5 * (math.sqrt((rhs - 1.0 - f) ** 2 + 4.0 * (1.0 + 2.0 * f) * rhs)
                      - (rhs - 1.0 - f))

    def _saha_hei(self, z: float) -> float:
        """Electrons per H with H ionized and He I in Saha equilibrium."""
        rhs = 4.0 * self._saha_rhs(z, self.CB1_He1)
        f = self.fHe
        return 0.5 * (math.sqrt((rhs - 1.0) ** 2 + 4.0 * (1.0 + f) * rhs) - (rhs - 1.0))

    def _saha_h(self, z: float) -> float:
        """Hydrogen Saha fraction with the electrons from hydrogen alone."""
        rhs = self._saha_rhs(z, self.CB1)
        return 0.5 * (math.sqrt(rhs * rhs + 4.0 * rhs) - rhs)

    # ------------------------------------------------------------------
    # right-hand side. The state is (u, w, a*T_m) with u = 1 - x_H and
    # w = 1 - x_He the NEUTRAL fractions, so that the tiny neutral fractions
    # just after the helium switch (u ~ 1e-10) keep full double precision.
    # Every (1 - x) factor of the RECFAST equations is taken from u or w.
    # Derivatives are with respect to z.
    # ------------------------------------------------------------------
    def rhs(self, z: float, y: Sequence[float]) -> List[float]:
        self.n_rhs_calls += 1
        fit = self.fit
        u, w, aT = y
        x_H = 1.0 - u
        x_He = 1.0 - w
        fHe = self.fHe
        x = max(x_H + fHe * x_He, 1e-300)
        ainv = 1.0 + z
        Tm = ainv * aT
        Tr = self.T0 * ainv
        n = self.n_H0 * ainv ** 3
        n_He = fHe * n
        Hz = self._hubble(z)
        denH = Hz * ainv
        zs = self._zs(z)
        cr32 = (self.CR * Tm) ** 1.5

        # hydrogen: case B coefficient (Pequignot et al. 1991) and n=2 photoionization
        a, b, c, d = _PPB
        t4 = Tm * 1e-4
        Rdown = 1e-19 * a * t4 ** b / (1.0 + c * t4 ** d)
        Rup = Rdown * cr32 * math.exp(-self.CDB / Tm)

        # helium singlet and triplet coefficients
        sq0 = math.sqrt(Tm / _T0_VF)
        sq1 = math.sqrt(Tm / _T1_VF)
        a_vf, b_vf = _VF
        Rdown_He = a_vf / (sq0 * (1.0 + sq0) ** (1.0 - b_vf) * (1.0 + sq1) ** (1.0 + b_vf))
        Rup_He = 4.0 * Rdown_He * cr32 * math.exp(-self.CDB_He / Tm)
        He_Boltz = math.exp(min(self.Bfact / Tm, 680.0))
        a_tr, b_tr = _TRIP
        Rdown_trip = a_tr / (sq0 * (1.0 + sq0) ** (1.0 - b_tr) * (1.0 + sq1) ** (1.0 + b_tr))
        Rup_trip = Rdown_trip * math.exp(-self.C_2St_ion / Tm) * cr32 * (4.0 / 3.0)

        # Peebles K for hydrogen with the RECFAST 1.5 two-Gaussian correction
        lz = math.log(1.0 + zs)
        Kh = self.CK / Hz * (1.0 + fit["A1"] * math.exp(-((lz - fit["z1"]) / fit["w1"]) ** 2)
                             + fit["A2"] * math.exp(-((lz - fit["z2"]) / fit["w2"]) ** 2))

        he_corr = _X_HE_FREEZE <= x_He <= 0.98
        K_He = self.CK_He / Hz
        CfHe_t = 0.0
        rate_factor = 1.0
        if fit["he_rate_correction"] and he_corr and _HE_RATE["zmin"] < zs < _HE_RATE["zmax"]:
            v = (zs - _HE_RATE["z0"]) / _HE_RATE["width"]
            u2 = v * v
            rate_factor = 1.0 + ((_HE_RATE["a0"] + _HE_RATE["a1"] * v + _HE_RATE["a2"] * u2)
                                 / (1.0 + _HE_RATE["d2"] * u2 + _HE_RATE["d4"] * u2 * u2))
        if he_corr:
            A2Ps = _atomic("A2P_s")
            A2Pt = _atomic("A2P_t")
            L2p = _atomic("L_He_2p")
            L2Pt = _atomic("L_He_2Pt")
            # singlet 2^1P - 1^1S: Sobolev escape
            tau_s = A2Ps * self.CK_He * 3.0 * n_He * w / Hz
            p_s = _escape(tau_s)
            K_He = 1.0 / (A2Ps * p_s * 3.0 * n_He * w)
            if u > 1e-7:
                # hydrogen continuum opacity in the singlet line (KIV 2007 fit)
                dop = _C * L2p * math.sqrt(2.0 * _KB * Tm / (self.m_H * self.not4 * _C * _C))
                g2 = (3.0 * A2Ps * fHe * w * _C * _C
                      / (math.sqrt(math.pi) * _atomic("sigma_He_2Ps") * 8.0 * math.pi
                         * dop * u) / (_C * L2p) ** 2)
                AHcon = A2Ps / (1.0 + _PB_S * g2 ** fit["fudge_He"])
                K_He = 1.0 / ((A2Ps * p_s + AHcon) * 3.0 * n_He * w)
            # triplet 2^3P - 1^1S
            tau_t = A2Pt * n_He * w * 3.0 / (8.0 * math.pi * Hz * L2Pt ** 3)
            p_t = _escape(tau_t)
            EPSt = math.exp(-self.CL_PSt / Tm)
            if u < 1e-5:
                CfHe_t = A2Pt * p_t * EPSt
            else:
                dop = _C * L2Pt * math.sqrt(2.0 * _KB * Tm / (self.m_H * self.not4 * _C * _C))
                g2 = (3.0 * A2Pt * fHe * w * _C * _C
                      / (math.sqrt(math.pi) * _atomic("sigma_He_2Pt") * 8.0 * math.pi
                         * dop * u) / (_C * L2Pt) ** 2)
                AHcon_t = A2Pt / (1.0 + _PB_T * g2 ** _QB_T) / 3.0
                CfHe_t = (A2Pt * p_t + AHcon_t) * EPSt
            den = Rup_trip + CfHe_t
            CfHe_t = CfHe_t / den if den > 0.0 else 0.0

        # dx_H/dz: Peebles equation with fudge F on both rates
        fu = fit["fudge_H"]
        lam = _atomic("Lambda_H")
        A_H = x * x_H * n * Rdown - Rup * u * math.exp(-self.CL / Tm)
        B_H = 1.0 + Kh * lam * n * u
        C_H = (1.0 / fu + Kh * lam * n * u / fu
               + Kh * Rup * n * u)
        f1 = A_H * B_H / (denH * C_H)

        # dx_He/dz
        if x_He < _X_HE_FREEZE:
            f2 = 0.0
        else:
            lam_He = _atomic("Lambda_He")
            A_He = (x * x_He * n * Rdown_He
                    - Rup_He * w * math.exp(-self.CL_He / Tm))
            B_He = 1.0 + K_He * lam_He * n_He * w * He_Boltz
            C_He = 1.0 + K_He * (lam_He + Rup_He) * n_He * w * He_Boltz
            f2 = A_He * B_He / (denH * C_He)
            if he_corr:
                trip = (x * x_He * n * Rdown_trip
                        - w * 3.0 * Rup_trip * math.exp(-self.C_2St / Tm))
                f2 += trip * CfHe_t / denH
            f2 *= rate_factor

        # d(a T_m)/dz: Compton exchange with the CMB plus adiabatic cooling
        ion_sum = 1.0 + x + fHe
        f3 = (self.CT * Tr ** 4 * x * (aT - self.T0) / (Hz * ion_sum) + aT) / ainv
        return [-f1, -f2, f3]

    # ------------------------------------------------------------------
    # integration
    # ------------------------------------------------------------------
    def _he_switch(self) -> float:
        """Redshift where Saha He I falls to x_He = 0.99, below z(3500 scaled)."""
        f = self.fHe
        target = 1.0 + 0.99 * f
        hi = (1.0 + _Z_HEII_SAHA) * _T_REF / self.T0 - 1.0
        if self._saha_hei(hi) <= target:
            return hi
        lo = 500.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if self._saha_hei(mid) > target:
                hi = mid
            else:
                lo = mid
            if hi - lo < 1e-10 * hi:
                break
        return 0.5 * (lo + hi)

    def _jacobian(self, z: float, y: List[float], f0: List[float]
                  ) -> Tuple[List[List[float]], List[float]]:
        """Forward differences; fractions are perturbed relative to the
        smaller of the neutral and ionized parts, away from the bounds."""
        n = len(y)
        J = [[0.0] * n for _ in range(n)]
        for j in range(n):
            if j < 2:
                small = max(min(y[j], 1.0 - y[j]), 1e-30)
                dy = 1e-7 * small * (1.0 if y[j] < 0.5 else -1.0)
            else:
                dy = 1e-7 * max(abs(y[j]), 1e-3)
            yp = list(y)
            yp[j] += dy
            fp = self.rhs(z, yp)
            for i in range(n):
                J[i][j] = (fp[i] - f0[i]) / dy
        dz = 1e-7 * (1.0 + abs(z))
        ft = self.rhs(z + dz, y)
        T = [(ft[i] - f0[i]) / dz for i in range(n)]
        return J, T

    def _scale(self, i: int, a: float, b: float) -> float:
        """Error scale: relative to the smaller of the neutral and ionized
        parts, with floors (1e-6 for H, 1e-4 for He) below which a fraction
        no longer matters for x_e."""
        if i < 2:
            floor = 1e-6 if i == 0 else 1e-4
            return self.rtol * max(min(abs(a), abs(1.0 - a)),
                                   min(abs(b), abs(1.0 - b)), floor)
        return 1e-12 + self.rtol * max(abs(a), abs(b))

    def _solve(self) -> None:
        """Integrate from the helium Saha switch down to z = 0.

        Rosenbrock 2(3) pair of Shampine & Reichelt (1997, SIAM J. Sci.
        Comput. 18, 1), L-stable, with the Jacobian and the explicit z
        derivative by finite differences. The step is limited to
        max_step_frac * (1+z) so the stored nodes resolve recombination.
        """
        z = self._he_switch()
        self.z_ode_start = z
        x_He0 = (self._saha_hei(z) - 1.0) / self.fHe
        # Hydrogen starts in Saha equilibrium counting the helium electrons:
        # (1-u)(1-u+c) = s u with c = f_He x_He and s the Saha ratio.
        s_ratio = self._saha_rhs(z, self.CB1)
        c = self.fHe * x_He0
        u = (1.0 + c) / s_ratio
        for _ in range(50):
            u = (1.0 - u) * (1.0 - u + c) / s_ratio
        y = [u, 1.0 - x_He0, self.T0]
        f0 = self.rhs(z, y)
        zs: List[float] = [z]
        ys: List[List[float]] = [list(y)]
        fs: List[List[float]] = [f0]
        d = 1.0 / (2.0 + math.sqrt(2.0))
        e32 = 6.0 + math.sqrt(2.0)
        h = -1e-3
        while z > 0.0:
            hmax = self.max_step_frac * (1.0 + z)
            h = -min(abs(h), hmax, z)
            J, T = self._jacobian(z, y, f0)
            while True:
                W = [[(1.0 if i == j else 0.0) - h * d * J[i][j] for j in range(3)]
                     for i in range(3)]
                try:
                    k1 = _solve3(W, [f0[i] + h * d * T[i] for i in range(3)])
                    y1 = [y[i] + 0.5 * h * k1[i] for i in range(3)]
                    F1 = self.rhs(z + 0.5 * h, y1)
                    k2 = _solve3(W, [F1[i] - k1[i] for i in range(3)])
                    k2 = [k2[i] + k1[i] for i in range(3)]
                    ynew = [y[i] + h * k2[i] for i in range(3)]
                    F2 = self.rhs(z + h, ynew)
                    k3 = _solve3(W, [F2[i] - e32 * (k2[i] - F1[i])
                                     - 2.0 * (k1[i] - f0[i]) + h * d * T[i]
                                     for i in range(3)])
                    err = 0.0
                    for i in range(3):
                        e = abs(h / 6.0 * (k1[i] - 2.0 * k2[i] + k3[i]))
                        err = max(err, e / self._scale(i, y[i], ynew[i]))
                    ok = (math.isfinite(err) and 0.0 <= ynew[0] <= 1.0
                          and 0.0 <= ynew[1] <= 1.0)
                except (ZeroDivisionError, OverflowError, ValueError):
                    ok, err = False, float("inf")
                if ok and err <= 1.0:
                    break
                self.n_rejected += 1
                fac = 0.2 if not math.isfinite(err) else max(0.2, 0.8 * err ** (-1.0 / 3.0))
                h *= fac
                if abs(h) < 1e-12 * (1.0 + z):
                    raise RuntimeError(f"recombination step underflow at z = {z:.6g}")
            z = z + h
            if z < 1e-12:
                z = 0.0
            y = ynew
            f0 = F2 if z != 0.0 else self.rhs(0.0, y)
            zs.append(z)
            ys.append(list(y))
            fs.append(f0)
            self.n_steps += 1
            grow = 5.0 if err == 0.0 else min(5.0, 0.8 * err ** (-1.0 / 3.0))
            h *= max(grow, 0.2)
        # store in increasing z for bisect
        self._z = zs[::-1]
        self._y = ys[::-1]
        self._f = fs[::-1]

    # ------------------------------------------------------------------
    # dense output
    # ------------------------------------------------------------------
    def _interp(self, z: float) -> List[float]:
        """Cubic Hermite interpolation between integrator nodes."""
        zs = self._z
        i = bisect.bisect_right(zs, z) - 1
        i = max(0, min(len(zs) - 2, i))
        z0, z1 = zs[i], zs[i + 1]
        hh = z1 - z0
        t = (z - z0) / hh
        h00 = (1 + 2 * t) * (1 - t) ** 2
        h10 = t * (1 - t) ** 2
        h01 = t * t * (3 - 2 * t)
        h11 = t * t * (t - 1)
        y0, y1, f0, f1 = self._y[i], self._y[i + 1], self._f[i], self._f[i + 1]
        return [h00 * y0[k] + h10 * hh * f0[k] + h01 * y1[k] + h11 * hh * f1[k]
                for k in range(3)]

    def state(self, z: float) -> Dict[str, float]:
        """x_H, x_He (He II per He), x_e per H, T_m and T_cmb at redshift z."""
        if z < 0.0 or z > self.z_initial:
            raise ValueError(f"z = {z} outside [0, {self.z_initial}]")
        Tr = self.T0 * (1.0 + z)
        f = self.fHe
        zs = self._zs(z)
        if z > self.z_ode_start:
            if zs > _Z_ALL_IONIZED:
                xe = 1.0 + 2.0 * f
            elif zs > _Z_HEIII_END:
                xe = self._saha_heiii(z)
            elif zs > _Z_HEII_SAHA:
                xe = 1.0 + f
            else:
                xe = self._saha_hei(z)
            x_He = min(1.0, (xe - 1.0) / f) if xe <= 1.0 + f else 1.0
            return dict(x_H=1.0, x_He=x_He, x_e=xe, T_m=Tr, T_cmb=Tr)
        y = self._interp(z)
        x_H = min(max(1.0 - y[0], 0.0), 1.0)
        x_He = min(max(1.0 - y[1], 0.0), 1.0)
        return dict(x_H=x_H, x_He=x_He, x_e=x_H + f * x_He,
                    T_m=y[2] * (1.0 + z), T_cmb=Tr)

    def x_e(self, z: float) -> float:
        return self.state(z)["x_e"]

    def T_m(self, z: float) -> float:
        return self.state(z)["T_m"]

    # ------------------------------------------------------------------
    # optical depths, last scattering and drag
    # ------------------------------------------------------------------
    def dtau_dz(self, z: float) -> float:
        """Thomson optical depth per unit redshift, no reionization."""
        return (self.x_e(z) * self.n_H0 * _SIGMA_T * _C * (1.0 + z) ** 2
                / self._hubble(z))

    def _build_tau(self, z_max: float = 3000.0, width: float = 1.0) -> None:
        xs, ws = _gauss_legendre(8)
        nodes = [0.0]
        tau = [0.0]
        drag = [0.0]
        z0 = 0.0
        r0 = self.bg.R_baryon_photon(1.0)
        while z0 < z_max - 1e-9:
            z1 = min(z0 + width, z_max)
            half = 0.5 * (z1 - z0)
            mid = 0.5 * (z0 + z1)
            st = sd = 0.0
            for x, w in zip(xs, ws):
                zz = mid + half * x
                g = self.dtau_dz(zz)
                st += w * g
                sd += w * g * (1.0 + zz) / r0
            nodes.append(z1)
            tau.append(tau[-1] + st * half)
            drag.append(drag[-1] + sd * half)
            z0 = z1
        self._tau_table = (nodes, tau, drag)

    def _depth(self, z: float, drag: bool) -> float:
        if self._tau_table is None:
            self._build_tau()
        nodes, tau, dg = self._tau_table
        if z > nodes[-1]:
            raise ValueError("optical depth table ends at z = 3000")
        i = max(0, min(len(nodes) - 2, bisect.bisect_right(nodes, z) - 1))
        z0 = nodes[i]
        base = dg[i] if drag else tau[i]
        if z == z0:
            return base
        xs, ws = _gauss_legendre(8)
        half = 0.5 * (z - z0)
        mid = 0.5 * (z + z0)
        r0 = self.bg.R_baryon_photon(1.0)
        s = 0.0
        for x, w in zip(xs, ws):
            zz = mid + half * x
            g = self.dtau_dz(zz)
            s += w * (g * (1.0 + zz) / r0 if drag else g)
        return base + s * half

    def optical_depth(self, z: float) -> float:
        """Thomson optical depth from 0 to z without reionization."""
        return self._depth(z, drag=False)

    def drag_depth(self, z: float) -> float:
        """Baryon drag depth: integral of dtau/R, R = 3 rho_b / (4 rho_gamma)."""
        return self._depth(z, drag=True)

    def _crossing(self, drag: bool) -> float:
        lo, hi = 700.0, 2000.0
        f = lambda zz: self._depth(zz, drag) - 1.0
        flo, fhi = f(lo), f(hi)
        if flo * fhi > 0:
            raise RuntimeError("depth does not cross one between z = 700 and 2000")
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            fm = f(mid)
            if flo * fm <= 0:
                hi, fhi = mid, fm
            else:
                lo, flo = mid, fm
            if hi - lo < 1e-9:
                break
        return 0.5 * (lo + hi)

    def z_star(self) -> float:
        """Redshift where the Thomson optical depth reaches one."""
        return self._crossing(drag=False)

    def z_drag(self) -> float:
        """Redshift where the baryon drag depth reaches one."""
        return self._crossing(drag=True)

    def visibility_peak(self) -> float:
        """Redshift of the maximum of g = -dtau/deta exp(-tau)."""
        best = None
        for i in range(8001):
            zz = 900.0 + 0.05 * i
            g = self.dtau_dz(zz) * math.exp(-self.optical_depth(zz)) * self._hubble(zz)
            if best is None or g > best[1]:
                best = (zz, g)
        lo, hi = best[0] - 0.05, best[0] + 0.05
        gr = (math.sqrt(5.0) - 1.0) / 2.0
        def g(zz):
            return self.dtau_dz(zz) * math.exp(-self.optical_depth(zz)) * self._hubble(zz)
        a, b = lo, hi
        for _ in range(60):
            c = b - gr * (b - a)
            dd = a + gr * (b - a)
            if g(c) > g(dd):
                b = dd
            else:
                a = c
        return 0.5 * (a + b)

    def acoustic_scales(self) -> Dict[str, float]:
        """z_star, z_drag, sound horizons (Mpc), D_M(z_star) and 100 theta_star."""
        zs = self.z_star()
        zd = self.z_drag()
        rs = self.bg.sound_horizon(zs) / _MPC
        rd = self.bg.sound_horizon(zd) / _MPC
        dm = self.bg.transverse_comoving_distance(zs) / _MPC
        return dict(z_star=zs, z_drag=zd, r_star_Mpc=rs, r_drag_Mpc=rd,
                    D_M_star_Mpc=dm, theta_star_100=100.0 * rs / dm)

    # ------------------------------------------------------------------
    def gas_start(self, z: float) -> Dict[str, float]:
        """Gas temperature, electron fraction and mean mass per particle at z.

        Same conventions as immortalis.components.thermal_start, so the two
        can be compared directly.
        """
        s = self.state(z)
        mu = 1.0 / ((1.0 - self.Y) * (1.0 + s["x_e"]) + self.Y / 4.0)
        return dict(temperature_K=s["T_m"], xe=s["x_e"], helium_mass_fraction=self.Y,
                    mu=mu)

    def summary(self) -> dict:
        p = self.bg.params
        out = {
            "solver_version": SOLVER_VERSION,
            "parameter_set": p.name,
            "parameter_hash": p.parameter_hash(),
            "model": self.model,
            "fit_parameters": self.fit,
            "helium_mass_fraction": self.Y,
            "n_H0_m3": self.n_H0,
            "f_He": self.fHe,
            "rtol": self.rtol,
            "z_ode_start": self.z_ode_start,
            "steps": self.n_steps,
            "rejected_steps": self.n_rejected,
            "rhs_calls": self.n_rhs_calls,
        }
        out.update(self.acoustic_scales())
        return out


if __name__ == "__main__":
    import json
    import time
    t = time.time()
    rec = Recombination()
    print(json.dumps(rec.summary(), indent=2))
    print(f"{time.time() - t:.2f} s")
