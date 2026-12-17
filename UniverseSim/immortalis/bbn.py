"""
Big Bang nucleosynthesis: the primordial helium, deuterium, helium-3 and
lithium-7 abundances computed from the baryon density and the neutron
lifetime.

Until this module the engine took the helium mass fraction Y_He as an input
(from the PArthENoPE table that Planck used). Here it is computed, with the
deuterium abundance D/H that is measured in distant gas clouds.

PHYSICS
-------
Background. Photons and electron-positron pairs in equilibrium at the
plasma temperature T (exact Fermi-Dirac integrals, no chemical potential),
three neutrino species with their own temperature T_nu, and the baryons.
Plasma entropy is conserved except for the small heating of the neutrinos
by e+e- annihilation (incomplete decoupling), taken from the fit of the
heating function N(z) in PArthENoPE (Pisanti et al. 2008, Comput. Phys.
Commun. 178, 956, arXiv:0705.0290, Eqs. A.24-A.25) and treated as in
PRIMAT (Pitrou et al. 2018, Phys. Rep. 754, 1, arXiv:1801.08023, Sec. 2.6).
QED corrections to the plasma equation of state are NOT included; PRIMAT
finds they change Y_p by < 1e-5 and D/H by +0.1%.

Weak rates n <-> p. Born rates (infinite nucleon mass, Fermi-Dirac
electrons at T and neutrinos at T_nu), plus, following PRIMAT Sec. 3 and
App. B:
  * Coulomb correction with the relativistic Fermi function and the
    radiative corrections of Sirlin (1967) with the resummation of
    Czarnecki, Marciano & Sirlin (2004), PRIMAT Eqs. (B.26)-(B.30);
  * finite nucleon mass corrections to first order in T/m_N, including
    weak magnetism, PRIMAT Eq. (B.21) and Eq. (102), multiplied by the
    same radiative factor;
  * normalization to the measured neutron lifetime through lambda_0.
Finite-temperature radiative corrections and bremsstrahlung are NOT
included; together they change Y_p by < 1e-5 in PRIMAT (Table 5).

Nuclear network. Neutrons, protons, d, t, 3He, 4He, 7Li and 7Be with the
twelve reactions that set Y_p, D/H, 3He/H and 7Li/H (the "small network"
of PRyMordial and of Coc & Vangioni 2010), plus 7Be(n,a)4He. Adding the
next fourteen reactions among these nuclides changes Y_p, D/H and 3He/H by
less than 0.03 % and 7Li/H by 1 % (validation/bbn_check.py). Reverse rates
follow from detailed balance with AME2020 masses. Forward rates:
  * d(p,g)3He, d(d,n)3He, d(d,p)t: the polynomial S-factors of Pisanti et
    al. 2021 (JCAP 04, 020, arXiv:2011.11537, App. A), which include the
    LUNA 2020 d(p,g)3He data, folded with a Maxwell-Boltzmann distribution
    here by numerical integration. PArthENoPE 3.0 uses the same three.
  * 3He(a,g)7Be: the fit of Cyburt & Davids 2008 (PRC 78, 064614,
    arXiv:0809.3240).
  * the others: the rate fits of Serpico et al. 2004 (JCAP 12, 010,
    arXiv:astro-ph/0408076, App. D), continued below T9 = 0.06-0.1 where
    three of the fits leave their range (_FIT_T9_MIN). 7Be(n,a)4He there is
    Wagoner's 1969 estimate; the n_TOF measurement (Barbagallo et al. 2016,
    PRL 117, 152701) puts it about ten times lower, which would raise 7Li/H
    by 1.2 %.

The solver integrates the abundances Y_i = n_i / n_b in ln T with an
implicit Rosenbrock method from T = 10 MeV to 1 keV.

VALIDITY
--------
Standard BBN: three neutrino flavours with zero chemical potential, no
decaying particles, an optional extra radiation density Delta N_eff. The
validation report (BBN.md) compares the results with PRIMAT, PArthENoPE
3.0 and PRyMordial and with the measured primordial abundances, and
propagates the uncertainties of the neutron lifetime and of the four
reactions that set D/H.

Pure standard library, like cosmology.py.
"""
from __future__ import annotations

import bisect
import cmath
import math
from typing import Dict, List, Optional, Sequence, Tuple

from . import constants as K
from .cosmology import _gauss_legendre

__all__ = ["BBN", "NUCLIDES", "REACTIONS", "SOLVER_VERSION", "weak_constants",
           "lambda0", "fermi_function", "sirlin_g"]

SOLVER_VERSION = "bbn-1.0"

# ---------------------------------------------------------------------------
# Constants (MeV, s, cm)
# ---------------------------------------------------------------------------
_MEV_J = 1e6 * K.value("eV")
_C_CM = 100.0 * K.value("c")
_HBAR = K.value("hbar") / _MEV_J                     # MeV s
_HBARC = _HBAR * _C_CM                                 # MeV cm
_ME = K.value("m_e_MeV")
_MP = K.value("m_p_MeV")
_MN = K.value("m_n_MeV")
_DELTA = _MN - _MP
_MNUC = 0.5 * (_MN + _MP)
_U_MEV = K.value("u") * K.value("c") ** 2 / _MEV_J     # atomic mass unit
_ALPHA = K.value("alpha")
_MPL = math.sqrt(K.value("hbar") * K.value("c") / K.value("G")) * K.value("c") ** 2 / _MEV_J
_K_B_MEV = K.value("k_B") / _MEV_J                    # MeV per kelvin
_ZETA3 = 1.2020569031595942
_RHO_CRIT_H2 = 3.0 * (100e3 / K.value("Mpc")) ** 2 / (8.0 * math.pi * K.value("G")) * 1e-3  # g cm^-3
_U_G = K.value("u") * 1e3                              # g

# Proton charge radius, CODATA 2022 (0.84075 fm), for the relativistic Fermi
# function; Z boson mass for the radiative correction.
_R_PROTON_MEV = 0.84075e-13 / _HBARC                   # 1/MeV
_MZ = K.value("m_Z_GeV") * 1e3

# Weak-interaction inputs. g_A: PDG 2024 lambda = g_A/g_V = -1.2754 +- 0.0013
# (PRIMAT's sign convention, g_A > 0). f_wm = (kappa_p - kappa_n)/2 from the
# CODATA 2022 magnetic moments in nuclear magnetons, mu_p = 2.79284734463,
# mu_n = -1.91304276.
G_A = 1.2754
F_WM = ((2.79284734463 - 1.0) - (-1.91304276)) / 2.0

# Radiative-correction constants, PRIMAT Eqs. (B.27) and (B.30), from
# Czarnecki, Marciano & Sirlin 2004 (PRD 70, 093006). Energy-independent
# factors cancel against the neutron-lifetime normalization.
_RC = dict(C=0.891, A_g=-0.34, m_A=1.2e3, alpha_mp=1.0 / 134.0,
           delta_term=-0.00043, NLL=-1e-4, L=1.02094, S=1.02248)

# AME2020 atomic masses in u (neutron: CODATA 2022), spins and charges.
NUCLIDES: Dict[str, Dict[str, float]] = {
    "n":   dict(A=1, Z=0, mass_u=1.00866491606, spin=0.5),
    "p":   dict(A=1, Z=1, mass_u=1.00782503223, spin=0.5),
    "d":   dict(A=2, Z=1, mass_u=2.01410177812, spin=1.0),
    "t":   dict(A=3, Z=1, mass_u=3.01604928132, spin=0.5),
    "He3": dict(A=3, Z=2, mass_u=3.01602932197, spin=0.5),
    "He4": dict(A=4, Z=2, mass_u=4.00260325413, spin=0.0),
    "Li7": dict(A=7, Z=3, mass_u=7.01600343426, spin=1.5),
    "Be7": dict(A=7, Z=4, mass_u=7.016928717, spin=1.5),
}
_SPECIES = ("n", "p", "d", "t", "He3", "He4", "Li7", "Be7")
_IDX = {s: i for i, s in enumerate(_SPECIES)}


# ---------------------------------------------------------------------------
# Small numerical helpers
# ---------------------------------------------------------------------------
def _fd(x: float) -> float:
    """1 / (exp(x) + 1) without overflow."""
    if x > 0.0:
        if x > 700.0:
            return 0.0
        e = math.exp(-x)
        return e / (1.0 + e)
    if x < -700.0:
        return 1.0
    return 1.0 / (math.exp(x) + 1.0)


def _gl(n: int) -> Tuple[Tuple[float, ...], Tuple[float, ...]]:
    return _gauss_legendre(n)


def _integrate(f, a: float, b: float, n: int = 32) -> float:
    if b <= a:
        return 0.0
    xs, ws = _gl(n)
    half, mid = 0.5 * (b - a), 0.5 * (b + a)
    return half * sum(w * f(mid + half * x) for x, w in zip(xs, ws))


def _li2(x: float) -> float:
    """Dilogarithm Li2(x) for 0 <= x <= 1."""
    if x == 0.0:
        return 0.0
    if x > 0.5:
        if x >= 1.0:
            return math.pi ** 2 / 6.0
        return math.pi ** 2 / 6.0 - math.log(x) * math.log(1.0 - x) - _li2(1.0 - x)
    total, term, k = 0.0, x, 1
    while True:
        add = term / (k * k)
        total += add
        if abs(add) < 1e-17 * abs(total):
            break
        k += 1
        term *= x
    return total


_LANCZOS = (0.99999999999980993, 676.5203681218851, -1259.1392167224028,
            771.32342877765313, -176.61502916214059, 12.507343278686905,
            -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7)


def _clgamma(z: complex) -> complex:
    """log Gamma(z) for complex z with Re z > 0.5 (Lanczos, g = 7)."""
    z = z - 1.0
    x = _LANCZOS[0]
    for i in range(1, 9):
        x += _LANCZOS[i] / (z + i)
    t = z + 7.5
    return 0.5 * math.log(2.0 * math.pi) + (z + 0.5) * cmath.log(t) - t + cmath.log(x)


def fermi_function(E: float, relativistic: bool = True,
                   p: Optional[float] = None) -> float:
    """Coulomb (Fermi) function for an electron of total energy E (MeV)
    in the field of a proton, PRIMAT Eqs. (93)-(94). Pass the momentum p
    when it is known, to keep precision for slow electrons."""
    if p is None:
        p = math.sqrt(max(E * E - _ME * _ME, 0.0))
    if p <= 0.0:
        return float("inf")
    beta = p / E
    if not relativistic:
        y = 2.0 * math.pi * _ALPHA / beta
        return y / (1.0 - math.exp(-y))
    gam = math.sqrt(1.0 - _ALPHA ** 2) - 1.0
    eta = _ALPHA / beta
    lg = _clgamma(complex(1.0 + gam, eta))
    log_f = (math.log(4.0 * (1.0 + 0.5 * gam))
             + 2.0 * gam * math.log(2.0 * _R_PROTON_MEV * p)
             - 2.0 * math.lgamma(3.0 + 2.0 * gam)
             + math.pi * eta + 2.0 * lg.real)
    return math.exp(log_f)


def sirlin_g(E: float, k_max: float, p: Optional[float] = None) -> float:
    """Sirlin's universal function g(E, k_max), PRIMAT Eq. (B.28)."""
    if p is None:
        p = math.sqrt(max(E * E - _ME * _ME, 1e-300))
    p = max(p, 1e-150)
    beta = p / E
    R = math.atanh(beta) / beta if beta > 1e-8 else 1.0 + beta * beta / 3.0
    spence = -_li2(2.0 * beta / (1.0 + beta))          # L(x) = -Li2(x)
    k = max(k_max, 1e-300)
    return (3.0 * math.log(_MP / _ME) - 0.75 + 4.0 / beta * spence
            + 4.0 * (R - 1.0) * (k / (3.0 * E) - 1.5 + math.log(2.0 * k / _ME))
            + R * (2.0 * (1.0 + beta * beta) + k * k / (6.0 * E * E) - 4.0 * beta * R))


def _radiative(E: float, k_max: float, p: Optional[float] = None) -> float:
    """Resummed radiative correction R(E, k_max), PRIMAT Eq. (B.30)."""
    a2p = _ALPHA / (2.0 * math.pi)
    first = 1.0 + a2p * (sirlin_g(E, k_max, p) - 3.0 * math.log(_MP / (2.0 * _DELTA)))
    second = _RC["L"] + _ALPHA / math.pi * _RC["C"] + _RC["delta_term"]
    third = (_RC["S"] + _RC["alpha_mp"] / (2.0 * math.pi)
             * (math.log(_MP / _RC["m_A"]) + _RC["A_g"]) + _RC["NLL"])
    return first * second * third


def weak_constants(g_A: float = G_A, f_wm: float = F_WM,
                   weak_magnetism: bool = True) -> Tuple[float, float, float]:
    """Reduced couplings (c_LL, c_RR, c_LR) of PRIMAT Eqs. (B.22) and (102)."""
    wm = f_wm if weak_magnetism else 0.0
    norm = 4.0 / (1.0 + 3.0 * g_A ** 2)
    c_ll = (1.0 + g_A) ** 2 / 4.0 + wm * g_A
    c_rr = (1.0 - g_A) ** 2 / 4.0 - wm * g_A
    c_lr = (g_A ** 2 - 1.0) / 4.0
    return norm * c_ll, norm * c_rr, norm * c_lr


def _gnu_derivs(Ev: float, Tnu: float) -> Tuple[float, float, float]:
    """g_nu, dg_nu/dE, d2g_nu/dE2 for a Fermi-Dirac distribution at Tnu."""
    if Tnu <= 0.0:
        return (1.0 if Ev < 0.0 else 0.0), 0.0, 0.0
    g = _fd(Ev / Tnu)
    q = g * (1.0 - g)
    return g, -q / Tnu, q * (1.0 - 2.0 * g) / (Tnu * Tnu)


def _chi(E: float, sign: int, T: float, Tnu: float, couplings,
         finite_mass: bool) -> float:
    """Born integrand chi_pm(E) plus, optionally, chi^FM_pm(E), PRIMAT
    Eqs. (79) and (B.21). E is signed (E < 0 is a positron in the opposite
    state); sign = +1 for n -> p, -1 for p -> n."""
    Ev = E - sign * _DELTA                     # E_nu^-+ = E -+ Delta
    g0, g1, g2 = _gnu_derivs(Ev, Tnu)
    gm = _fd(-E / T) if T > 0.0 else (1.0 if E > 0.0 else 0.0)  # g(-E)
    born = Ev * Ev * g0 * gm
    if not finite_mass:
        return born
    c_ll, c_rr, c_lr = couplings
    p2 = E * E - _ME * _ME
    mN = _MNUC
    # g_nu^{(n,k)}(Ev) = d^k [Ev^n g_nu] / dEv^k
    g20 = Ev ** 2 * g0
    g21 = 2.0 * Ev * g0 + Ev ** 2 * g1
    g22 = 2.0 * g0 + 4.0 * Ev * g1 + Ev ** 2 * g2
    g31 = 3.0 * Ev ** 2 * g0 + Ev ** 3 * g1
    g32 = 6.0 * Ev * g0 + 6.0 * Ev ** 2 * g1 + Ev ** 3 * g2
    g41 = 4.0 * Ev ** 3 * g0 + Ev ** 4 * g1
    g42 = 12.0 * Ev ** 2 * g0 + 8.0 * Ev ** 3 * g1 + Ev ** 4 * g2
    s3 = c_ll + c_rr + c_lr
    ratio = (_MN / _MP) ** sign
    fm = (c_ll * p2 / (mN * E) * g20
          - c_rr * Ev / mN * g20
          + (c_ll + c_rr) * T / mN * (g21 * p2 / E - g31)
          + s3 * (T / (2.0 * mN) * (g42 + g22 * p2) + (g41 + g21 * p2) / (2.0 * mN))
          - s3 * 1.5 * T * (1.0 - ratio) * g21
          + c_lr * (-3.0 * T / mN * g20 + p2 / (3.0 * mN * E) * g31
                    + p2 * T / (3.0 * mN * E) * g32))
    return born + fm * gm


def _lambda_integrand(p: float, radiative: bool, finite_mass: bool,
                      couplings) -> float:
    E = math.sqrt(p * p + _ME * _ME)
    Enu = _DELTA - E
    val = p * p * Enu * Enu
    if finite_mass:
        c_ll, c_rr, c_lr = couplings
        p2 = p * p
        val += (c_ll * p2 * Enu ** 2 / (_MNUC * E) + c_rr * Enu ** 3 / _MNUC
                - (c_ll + c_rr + c_lr) * (2.0 * Enu ** 3 + Enu * p2) / _MNUC
                + c_lr * p2 * Enu ** 2 / (_MNUC * E)) * p2
    if radiative:
        val *= fermi_function(E, True, p) * _radiative(E, Enu, p)
    return val


def lambda0(radiative: bool = True, finite_mass: bool = True,
            weak_magnetism: bool = True, g_A: float = G_A,
            f_wm: float = F_WM, n: int = 96) -> float:
    """Dimensionless neutron-decay phase space lambda_0 (PRIMAT Eq. 84 and
    Table 2): 1/tau_n = K m_e^5 lambda_0."""
    couplings = weak_constants(g_A, f_wm, weak_magnetism)
    pmax = math.sqrt(_DELTA ** 2 - _ME ** 2)
    # sqrt substitution p = pmax * s^2 tames the Coulomb 1/beta at p -> 0
    xs, ws = _gl(n)
    total = 0.0
    for x, w in zip(xs, ws):
        s = 0.5 * (x + 1.0)
        p = pmax * s * s
        total += 0.5 * w * 2.0 * pmax * s * _lambda_integrand(p, radiative, finite_mass,
                                                                couplings)
    return total / _ME ** 5


# ---------------------------------------------------------------------------
# Nuclear reaction rates N_A <sigma v> (cm^3 mol^-1 s^-1) as functions of T9
# ---------------------------------------------------------------------------
def _poly13(T9: float, coeffs: Sequence[float]) -> float:
    """sum_k c_k T9^(k/3)."""
    t = T9 ** (1.0 / 3.0)
    s, tk = 0.0, 1.0
    for c in coeffs:
        s += c * tk
        tk *= t
    return s


def _poly12(T9: float, coeffs: Sequence[float]) -> float:
    """sum_k c_k T9^(k/2)."""
    t = math.sqrt(T9)
    s, tk = 0.0, 1.0
    for c in coeffs:
        s += c * tk
        tk *= t
    return s


def _r_npg(T9):
    return 44060.0 * _poly12(T9, (1.0, 0.106597, -2.75037, 4.62949, -3.52204,
                                  1.34596, -0.209351))


def _r_tdn(T9):
    return (T9 ** (-2.0 / 3.0) * math.exp(-1.34274 * T9 ** (-1.0 / 3.0) - 0.233098 * T9 ** 2)
            * (-8.11449e7 + 2.23153e9 * T9 - 2.94397e9 * T9 ** 2 + 1.87645e9 * T9 ** 3
               - 6.05116e8 * T9 ** 4 + 9.51966e7 * T9 ** 5 - 5.29011e6 * T9 ** 6)
            + 6.22657e8 * T9 ** -0.567854 * math.exp(-0.497116 / T9))


def _r_he3dp(T9):
    return (T9 ** (-2.0 / 3.0) * math.exp(-1.45406 * T9 ** (-1.0 / 3.0) - 0.00623408 * T9 ** 2)
            * _poly13(T9, (-3.13359e7, 1.14185e8, 1.75002e8, -6.20511e8, -1.75134e9,
                           5.27922e9, -1.87822e9, -3.32382e9, 2.03463e9, 6.56428e8,
                           -4.95421e8, -1.77029e8, 1.53089e8, -2.51653e7))
            + 3.10384e8 * math.exp(-1.6191 / T9) * T9 ** -0.121595)


def _r_he3np(T9):
    return 1e8 * _poly12(T9, (7.06494, -4.92737, 6.73321, -13.6597, 17.1812,
                              -6.62993, -4.53677, 4.83495, -1.22167))


def _r_be7np(T9):
    return (_poly12(T9, (6.8423e9, -1.4988e10, 1.76749e10, -1.05769e10, 2.6622e9,
                         2.74476e8, -3.35616e8, 7.64252e7, -5.93091e6))
            - 2.28294e7 * math.exp(-0.0503518 / T9) * T9 ** -1.5)


def _r_he3ag(T9):
    # Cyburt & Davids 2008 (PRC 78, 064614, arXiv:0809.3240, Table III,
    # adopted column): S_34(0) = 0.580 keV b from the modern activation and
    # prompt-gamma data; the fit reproduces their numerical rate to 0.5 %.
    t13 = T9 ** (1.0 / 3.0)
    t23, t43 = t13 * t13, t13 ** 4
    return (math.exp(15.609867 - 12.82707707 / t13 - (2.0 / 3.0) * math.log(T9))
            * (1.0 - 0.020478 * t23 + 0.211995 * t43)
            / (1.0 + 0.255059 * t23 + 0.338573 * t43))


def _r_tag(T9):
    poly = 0.0
    for k, c in enumerate((0.0946142, -4.92731, 99.359, -989.812, 4368.45, 931.936,
                           -391.079, 159.231, -34.4076, 3.3919, 0.0175562,
                           -0.0362534, 0.00311188, -0.0000871447)):
        poly += c * T9 ** k
    return math.exp(-8.4e-7 * T9) / (math.sqrt(T9) * (1.0 + 1.78617 * T9) ** 3) * poly


def _r_li7pa(T9):
    return (T9 ** (-2.0 / 3.0) * math.exp(-7.7339 * T9 ** (-1.0 / 3.0))
            * _poly13(T9, (-8.96541e7, 3.86917e8, 4.97213e8, -2.58516e8, 2.64448e7,
                           -1.29464e6, -2.68313e7, -1.09411e8, 9.98996e7)))


def _r_tpg(T9):
    return (2.2e4 * T9 ** (-2.0 / 3.0) * math.exp(-3.869 * T9 ** (-1.0 / 3.0))
            * _poly13(T9, (1.0, 0.108, 1.68, 1.26, 0.551, 1.06)))


def _r_be7na(T9):
    return 2.05e4 * (1.0 + 3760.0 * T9)


# Polynomial S-factors (MeV b, E in MeV) of Pisanti et al. 2021, App. A.
S_FACTORS = {
    "dpg": (0.2121e-6, 5.975e-6, 5.463e-6, -1.665e-6),
    "ddn": (0.05225, 0.3655, -0.1799, 0.05832, -0.007393),
    "ddp": (0.05520, 0.2151, -0.02555),
}


def _sigma_v_from_s(coeffs: Sequence[float], mu_mev: float, Z1: int, Z2: int,
                    T: float) -> float:
    """N_A <sigma v> in cm^3 mol^-1 s^-1 from a polynomial S-factor."""
    EG = 2.0 * math.pi ** 2 * mu_mev * (Z1 * Z2 * _ALPHA) ** 2
    E0 = (EG * T * T / 4.0) ** (1.0 / 3.0)            # Gamow peak
    width = 4.0 * math.sqrt(E0 * T / 3.0)
    lo = max(0.0, E0 - 8.0 * width)
    hi = E0 + 12.0 * width + 40.0 * T

    def f(E):
        if E <= 0.0:
            return 0.0
        S = 0.0
        for c in reversed(coeffs):
            S = S * E + c
        return S * math.exp(-math.sqrt(EG / E) - E / T + 3.0 * E0 / T)

    # split at the peak; most weight is near E0
    total = 0.0
    for a, b in ((lo, E0), (E0, E0 + 3 * width), (E0 + 3 * width, hi)):
        total += _integrate(f, a, b, 48)
    sv = (math.sqrt(8.0 / (math.pi * mu_mev)) * T ** -1.5 * total
          * math.exp(-3.0 * E0 / T) * 1e-24 * _C_CM)     # cm^3/s
    return sv * K.value("N_A")


def _mass_mev(s: str) -> float:
    """Nuclear mass in MeV (atomic mass minus electrons)."""
    nd = NUCLIDES[s]
    return nd["mass_u"] * _U_MEV - nd["Z"] * _ME


def _reduced_mass(a: str, b: str) -> float:
    ma, mb = _mass_mev(a), _mass_mev(b)
    return ma * mb / (ma + mb)


# Reaction table: (label, reactants, products, rate function or S-factor key)
REACTIONS: Tuple[Tuple[str, Tuple[str, ...], Tuple[str, ...], str], ...] = (
    ("p(n,g)d",     ("n", "p"),     ("d",),           "npg"),
    ("d(p,g)3He",   ("d", "p"),     ("He3",),         "dpg"),
    ("d(d,n)3He",   ("d", "d"),     ("He3", "n"),     "ddn"),
    ("d(d,p)t",     ("d", "d"),     ("t", "p"),       "ddp"),
    ("t(d,n)4He",   ("t", "d"),     ("He4", "n"),     "tdn"),
    ("3He(n,p)t",   ("He3", "n"),   ("t", "p"),       "he3np"),
    ("3He(d,p)4He", ("He3", "d"),   ("He4", "p"),     "he3dp"),
    ("3He(a,g)7Be", ("He3", "He4"), ("Be7",),         "he3ag"),
    ("t(a,g)7Li",   ("t", "He4"),   ("Li7",),         "tag"),
    ("7Be(n,p)7Li", ("Be7", "n"),   ("Li7", "p"),     "be7np"),
    ("7Li(p,a)4He", ("Li7", "p"),   ("He4", "He4"),   "li7pa"),
    ("t(p,g)4He",   ("t", "p"),     ("He4",),         "tpg"),
    ("7Be(n,a)4He", ("Be7", "n"),   ("He4", "He4"),   "be7na"),
)

_FIT_RATES = {"npg": _r_npg, "tdn": _r_tdn, "he3np": _r_he3np, "he3dp": _r_he3dp,
              "he3ag": _r_he3ag, "tag": _r_tag, "be7np": _r_be7np, "li7pa": _r_li7pa,
              "tpg": _r_tpg, "be7na": _r_be7na}

# Below these temperatures the Serpico et al. polynomial fits leave the range
# they were fitted on: they turn negative (t(d,n), 3He(d,p)) or oscillate
# (t(a,g)). There the rate is continued with a constant S-factor, i.e. the
# non-resonant form T9^(-2/3) exp(-tau0 T9^(-1/3)) matched at the bound. Below
# T9 = 0.1 these reactions no longer change any abundance by more than 1e-4.
_FIT_T9_MIN = {"tdn": 0.06, "he3dp": 0.1, "tag": 0.1, "li7pa": 0.03}

# Above these temperatures two fits turn negative (p(n,g)d near T9 = 5.6,
# 3He(n,p)t near T9 = 3.6). Serpico et al. fitted p(n,g)d for T9 <= 1.5 only.
# The rate is held at its value at the bound: there every nucleus is still in
# statistical equilibrium, which any fast rate maintains. All other rates are
# held at their T9 = 10 value above T9 = 10 (BBN.nuclear_rate).
_FIT_T9_MAX = {"npg": 1.5, "he3np": 2.0}
_S_REACTIONS = {"dpg": ("d", "p"), "ddn": ("d", "d"), "ddp": ("d", "d")}


def _gamow_tau0(a: str, b: str) -> float:
    """tau0 in exp(-tau0 T9^(-1/3)), i.e. 3 E0 / T for a constant S-factor."""
    EG = 2.0 * math.pi ** 2 * _reduced_mass(a, b) * (NUCLIDES[a]["Z"] * NUCLIDES[b]["Z"] * _ALPHA) ** 2
    return 3.0 * (EG / (4.0 * _K_B_MEV * 1e9)) ** (1.0 / 3.0)


_TAU0 = {key: _gamow_tau0(*reac) for _, reac, _, key in REACTIONS if key in _FIT_T9_MIN}


def _fit_rate(key: str, T9: float) -> float:
    """A fitted forward rate, continued outside its fitted range (_FIT_T9_MIN/MAX)."""
    T9 = min(T9, _FIT_T9_MAX.get(key, T9))
    lo = _FIT_T9_MIN.get(key)
    if lo is None or T9 >= lo:
        return max(_FIT_RATES[key](T9), 0.0)
    return (max(_FIT_RATES[key](lo), 0.0) * (lo / T9) ** (2.0 / 3.0)
            * math.exp(-_TAU0[key] * (T9 ** (-1.0 / 3.0) - lo ** (-1.0 / 3.0))))


def _multiplicity(names: Sequence[str]) -> Dict[str, int]:
    out: Dict[str, int] = {}
    for s in names:
        out[s] = out.get(s, 0) + 1
    return out


def _detailed_balance(reactants, products):
    """Return (prefactor, Q in MeV, n_photon) for the reverse rate.

    For a 2 -> 2 reaction: <sv>_rev = pref * exp(-Q/T) * <sv>_fwd.
    For a 2 -> 1 + gamma reaction: lambda_rev [s^-1] = pref * T^{3/2} *
    exp(-Q/T) * <sv>_fwd [cm^3/s] with T in MeV.
    Identical particles are counted through the factorials in the flows.
    """
    Q = sum(_mass_mev(s) for s in reactants) - sum(_mass_mev(s) for s in products)
    g = lambda s: 2.0 * NUCLIDES[s]["spin"] + 1.0
    mult_r, mult_p = _multiplicity(reactants), _multiplicity(products)
    fact = lambda m: math.prod(math.factorial(v) for v in m.values())
    gr = math.prod(g(s) for s in reactants)
    gp = math.prod(g(s) for s in products)
    mr = math.prod(_mass_mev(s) for s in reactants)
    mp_ = math.prod(_mass_mev(s) for s in products)
    pref = (fact(mult_p) / fact(mult_r)) * (gr / gp)
    if len(products) == len(reactants):
        pref *= (mr / mp_) ** 1.5
        return pref, Q, 0
    # one product + photon: thermal phase space of the extra particle
    pref *= (mr / mp_ / (2.0 * math.pi)) ** 1.5 / _HBARC ** 3
    return pref, Q, 1


# ---------------------------------------------------------------------------
# Thermodynamics of the plasma
# ---------------------------------------------------------------------------
def _electron_thermo(T: float) -> Tuple[float, float, float]:
    """Energy density, pressure and d(rho)/dT of e+ and e- together (MeV^4)
    for zero chemical potential."""
    if T <= 0.0 or _ME / T > 300.0:
        return 0.0, 0.0, 0.0
    # integrate over p = T u, u in [0, umax]
    umax = max(_ME / T, 0.0) + 50.0
    rho = pres = drho = 0.0
    xs, ws = _gl(48)
    for a, b in ((0.0, min(umax, 3.0)), (min(umax, 3.0), umax)):
        half, mid = 0.5 * (b - a), 0.5 * (b + a)
        for x, w in zip(xs, ws):
            u = mid + half * x
            p = T * u
            E = math.sqrt(p * p + _ME * _ME)
            f = _fd(E / T)
            wt = half * w * T * p * p
            rho += wt * E * f
            pres += wt * p * p / (3.0 * E) * f
            drho += wt * E * f * (1.0 - f) * E / (T * T)
    k = 2.0 / math.pi ** 2      # 4 spin states / (2 pi^2)
    return k * rho, k * pres, k * drho


def heating_N(T: float) -> float:
    """Neutrino heating function N(z), z = m_e/T, PArthENoPE Eq. A.25."""
    z = _ME / T
    if z >= 4.0:
        return 0.0
    c = (-10.21703221236002, 61.24438067531452, -340.3323864212157,
         1057.2707914654834, -2045.577491331372, 2605.9087171012848,
         -2266.1521815470196, 1374.2623075963388, -586.0618273295763,
         174.87532902234145, -35.715878215468045, 4.7538967685808755,
         -0.3713438862054167, 0.012908416591272199)
    s = 0.0
    for k in range(13, -1, -1):
        s = s * z + c[k]
    return math.exp(s)


# ---------------------------------------------------------------------------
# Rosenbrock solver for the network
# ---------------------------------------------------------------------------
def _lu_solve(m: List[List[float]], b: Sequence[float]) -> List[float]:
    n = len(b)
    a = [row[:] + [b[i]] for i, row in enumerate(m)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(a[r][col]))
        if a[piv][col] == 0.0:
            raise ZeroDivisionError("singular matrix")
        a[col], a[piv] = a[piv], a[col]
        acc = a[col][col]
        for r in range(col + 1, n):
            f = a[r][col] / acc
            if f:
                rowr, rowc = a[r], a[col]
                for c in range(col, n + 1):
                    rowr[c] -= f * rowc[c]
    x = [0.0] * n
    for r in range(n - 1, -1, -1):
        s = a[r][n]
        for c in range(r + 1, n):
            s -= a[r][c] * x[c]
        x[r] = s / a[r][r]
    return x


class _Spline:
    """Natural cubic spline on increasing x."""

    def __init__(self, x: Sequence[float], y: Sequence[float]):
        n = len(x)
        self.x, self.y = list(x), list(y)
        h = [x[i + 1] - x[i] for i in range(n - 1)]
        alpha = [0.0] * n
        for i in range(1, n - 1):
            alpha[i] = 3.0 * ((y[i + 1] - y[i]) / h[i] - (y[i] - y[i - 1]) / h[i - 1])
        l, mu, z = [1.0] * n, [0.0] * n, [0.0] * n
        for i in range(1, n - 1):
            l[i] = 2.0 * (x[i + 1] - x[i - 1]) - h[i - 1] * mu[i - 1]
            mu[i] = h[i] / l[i]
            z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i]
        c = [0.0] * n
        b, d = [0.0] * (n - 1), [0.0] * (n - 1)
        for j in range(n - 2, -1, -1):
            c[j] = z[j] - mu[j] * c[j + 1]
            b[j] = (y[j + 1] - y[j]) / h[j] - h[j] * (c[j + 1] + 2.0 * c[j]) / 3.0
            d[j] = (c[j + 1] - c[j]) / (3.0 * h[j])
        self.b, self.c, self.d = b, c, d

    def __call__(self, t: float) -> float:
        x = self.x
        i = bisect.bisect_right(x, t) - 1
        i = max(0, min(len(x) - 2, i))
        dx = t - x[i]
        return self.y[i] + dx * (self.b[i] + dx * (self.c[i] + dx * self.d[i]))

    def deriv(self, t: float) -> float:
        x = self.x
        i = bisect.bisect_right(x, t) - 1
        i = max(0, min(len(x) - 2, i))
        dx = t - x[i]
        return self.b[i] + dx * (2.0 * self.c[i] + 3.0 * dx * self.d[i])


# ---------------------------------------------------------------------------
# The solver
# ---------------------------------------------------------------------------
class BBN:
    """Standard Big Bang nucleosynthesis for one baryon density.

    Parameters
    ----------
    omega_b : float
        Physical baryon density Omega_b h^2 today.
    tau_n : float
        Neutron lifetime in seconds (default: the constants registry, PDG).
    delta_N : float
        Extra relativistic species, in units of one decoupled neutrino.
    T_cmb : float
        Photon temperature today in K.
    radiative, finite_mass, weak_magnetism, incomplete_decoupling : bool
        Switch the weak-rate corrections and the neutrino heating; all on
        by default. With all four off the rates are the Born rates.
    rate_factors : dict, optional
        Multiply a forward nuclear rate (key: label in REACTIONS) by a
        constant, for sensitivity studies. Detailed balance is kept.
    rtol : float
        Relative tolerance of the implicit integrator.
    """

    T_START = 10.0        # MeV
    T_END = 1.0e-3        # MeV
    T_BG_START = 25.0     # MeV, start of the background integration

    def __init__(self, omega_b: float = 0.02242, *, tau_n: Optional[float] = None,
                 delta_N: float = 0.0, T_cmb: float = 2.7255,
                 radiative: bool = True, finite_mass: bool = True,
                 weak_magnetism: bool = True, incomplete_decoupling: bool = True,
                 g_A: float = G_A, rate_factors: Optional[Dict[str, float]] = None,
                 rtol: float = 1e-5, helium_guess: float = 0.2455):
        if not 0.0 < omega_b < 1.0:
            raise ValueError("omega_b outside (0, 1)")
        if delta_N <= -3.0:
            raise ValueError("delta_N must exceed -3")
        self.omega_b = float(omega_b)
        self.tau_n = float(tau_n if tau_n is not None else K.value("tau_n"))
        self.delta_N = float(delta_N)
        self.T_cmb = float(T_cmb)
        self.radiative = bool(radiative)
        self.finite_mass = bool(finite_mass)
        self.weak_magnetism = bool(weak_magnetism)
        self.incomplete_decoupling = bool(incomplete_decoupling)
        self.g_A = float(g_A)
        self.rate_factors = dict(rate_factors or {})
        for key in self.rate_factors:
            if key not in {r[0] for r in REACTIONS}:
                raise ValueError(f"unknown reaction {key!r}")
        self.rtol = float(rtol)
        self.n_steps = 0
        self.n_rejected = 0
        self._build_background()
        self._build_weak()
        self._build_nuclear()
        # The mass per baryon today, which converts omega_b into eta, depends
        # on Y_p through the binding energy of helium: d eta / eta = 0.007 dY.
        # One solve with a close guess is enough; re-solve only if it was far.
        self._set_baryon_density(helium_guess)
        self._solve()
        if abs(self.Y_p - helium_guess) > 2e-3:
            self._set_baryon_density(self.Y_p)
            self._solve()

    # ------------------------------------------------------------------
    # background
    # ------------------------------------------------------------------
    def _build_background(self) -> None:
        """Integrate a T and the neutrino energy density on a grid in ln T."""
        lnT0, lnT1 = math.log(self.T_BG_START), math.log(self.T_END * 0.5)
        n = 900
        grid = [lnT0 + (lnT1 - lnT0) * i / (n - 1) for i in range(n)]
        sg = 4.0 * math.pi ** 2 / 45.0                # photon s/T^3
        rho_nu1 = 7.0 * math.pi ** 2 / 120.0           # one flavour nu + nubar

        def sigma(lnT):
            T = math.exp(lnT)
            re, pe, _ = _electron_thermo(T)
            return sg + (re + pe) / T ** 4

        def dsigma(lnT):
            # d sigma / d ln T from the exact derivative of (rho + P)/T^4
            T = math.exp(lnT)
            re, pe, dre = _electron_thermo(T)
            # d(rho+P)/dT = d rho/dT + s = d rho/dT + (rho+P)/T
            d_sum = dre + (re + pe) / T
            return d_sum / T ** 3 - 4.0 * (re + pe) / T ** 4

        def rhs(lnT, y):
            # y = [ln(aT), a^4 rho_nu / (aT0)^4 normalised]
            s, ds = sigma(lnT), dsigma(lnT)
            N = heating_N(math.exp(lnT)) if self.incomplete_decoupling else 0.0
            dlnaT = (N - ds) / (N + 3.0 * s)
            # d ln a / d ln T = dlnaT - 1 ; d(a^4 rho_nu)/d ln a = (aT)^4 N
            dlna = dlnaT - 1.0
            return [dlnaT, math.exp(4.0 * y[0]) * N * dlna]

        # RK4 on the fine grid (smooth problem)
        s_inf = sg * 11.0 / 4.0
        y = [-(1.0 / 3.0) * math.log(sigma(grid[0]) / s_inf), 0.0]
        # neutrinos start at the plasma temperature, a T_nu = a T at T_start
        lnaT_start = y[0]
        if not self.incomplete_decoupling:
            lnaT_start = 0.0         # decoupled at T -> infinity: a T_nu = 1
        rho_nu_a4 = 3.0 * rho_nu1 * math.exp(4.0 * lnaT_start)
        y[1] = rho_nu_a4
        lnaT, rnu = [y[0]], [y[1]]
        for i in range(n - 1):
            h = grid[i + 1] - grid[i]
            k1 = rhs(grid[i], y)
            k2 = rhs(grid[i] + h / 2, [y[j] + h / 2 * k1[j] for j in range(2)])
            k3 = rhs(grid[i] + h / 2, [y[j] + h / 2 * k2[j] for j in range(2)])
            k4 = rhs(grid[i] + h, [y[j] + h * k3[j] for j in range(2)])
            y = [y[j] + h / 6 * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]) for j in range(2)]
            lnaT.append(y[0])
            rnu.append(y[1])
        self._bg_lnT = grid[::-1]                  # increasing ln T
        lnaT = lnaT[::-1]
        rnu = rnu[::-1]
        self.z_end = math.exp(lnaT[0])             # a T at the end, a T -> 1 early
        self.znu_end = (rnu[0] / (3.0 * rho_nu1)) ** 0.25
        self.N_eff = (3.0 * (self.znu_end * (11.0 / 4.0) ** (1.0 / 3.0) / self.z_end) ** 4
                      + self.delta_N)
        self._lnaT = _Spline(self._bg_lnT, lnaT)
        self._rnu = _Spline(self._bg_lnT, rnu)
        self._rho_nu1 = rho_nu1
        self._lnrho = _Spline(self._bg_lnT, [
            math.log(self._rho_rad_direct(x, la, rn))
            for x, la, rn in zip(self._bg_lnT, lnaT, rnu)])

    def T_nu(self, T: float) -> float:
        """Effective (energy-density) neutrino temperature at plasma T."""
        lnT = math.log(T)
        aT = math.exp(self._lnaT(lnT))
        z_nu = (max(self._rnu(lnT), 0.0) / (3.0 * self._rho_nu1)) ** 0.25
        return T * z_nu / aT

    def _rho_rad(self, T: float) -> float:
        """Photons, e+e-, neutrinos and Delta N extra species (MeV^4)."""
        return math.exp(self._lnrho(math.log(T)))

    def _rho_rad_direct(self, lnT: float, lnaT: float, rnu: float) -> float:
        T = math.exp(lnT)
        aT = math.exp(lnaT)
        re, _, _ = _electron_thermo(T)
        rho_g = math.pi ** 2 / 15.0 * T ** 4
        rho_nu = rnu * (T / aT) ** 4
        # extra species: decoupled early, never heated, T_x = 1/a
        rho_x = self.delta_N * self._rho_nu1 * (T / aT) ** 4
        return rho_g + re + rho_nu + rho_x

    # ------------------------------------------------------------------
    # weak rates
    # ------------------------------------------------------------------
    def _build_weak(self) -> None:
        self.couplings = weak_constants(self.g_A, F_WM, self.weak_magnetism)
        self.lambda_0 = lambda0(self.radiative, self.finite_mass, self.weak_magnetism,
                                self.g_A)
        self.K_weak = 1.0 / (self.tau_n * self.lambda_0 * _ME ** 5)
        lnTs = [math.log(self.T_END * 0.5) + (math.log(30.0) - math.log(self.T_END * 0.5))
                * i / 239 for i in range(240)]
        lnTs = [x for x in lnTs if x <= math.log(self.T_BG_START)]
        np_, pn_ = [], []
        for lnT in lnTs:
            T = math.exp(lnT)
            a, b = self.weak_rates(T)
            np_.append(math.log(a))
            pn_.append(math.log(max(b, 1e-300)))
        self._w_lnT = lnTs
        self._w_np = _Spline(lnTs, np_)
        self._w_pn = _Spline(lnTs, pn_)

    def weak_rates(self, T: float, T_nu: Optional[float] = None) -> Tuple[float, float]:
        """Gamma(n -> p) and Gamma(p -> n) in s^-1 at plasma temperature T."""
        Tnu = self.T_nu(T) if T_nu is None else T_nu
        fm, rc = self.finite_mass, self.radiative
        cpl_n = self.couplings
        cpl_p = weak_constants(-self.g_A, F_WM, self.weak_magnetism)
        delta = _DELTA
        pthr = math.sqrt(delta * delta - _ME * _ME)
        tmax = max(T, Tnu)
        pmax = delta + 45.0 * tmax + 5.0 * _ME

        def integrand(p):
            E = math.sqrt(p * p + _ME * _ME)
            p2 = p * p
            F = fermi_function(E, True, p) if rc else 1.0
            r_lo = _radiative(E, abs(delta - E), p) if rc else 1.0
            r_hi = _radiative(E, delta + E, p) if rc else 1.0
            # n -> p
            a = (F * r_lo * _chi(E, +1, T, Tnu, cpl_n, fm)
                 + r_hi * _chi(-E, +1, T, Tnu, cpl_n, fm))
            # p -> n
            b = (r_hi * _chi(E, -1, T, Tnu, cpl_p, fm)
                 + F * r_lo * _chi(-E, -1, T, Tnu, cpl_p, fm))
            return p2 * a, p2 * b

        xs, ws = _gl(40)
        tot_a = tot_b = 0.0
        # p = s^2 near zero (Coulomb), split at the neutrino-energy zero
        edges = [0.0, pthr, min(pmax, pthr + 10.0 * tmax + 1.0), pmax]
        for lo, hi in zip(edges, edges[1:]):
            if hi <= lo:
                continue
            half, mid = 0.5 * (hi - lo), 0.5 * (hi + lo)
            for x, w in zip(xs, ws):
                if lo == 0.0:
                    s = 0.5 * (x + 1.0)
                    p = hi * s * s
                    jac = 0.5 * w * 2.0 * hi * s
                else:
                    p = mid + half * x
                    jac = half * w
                fa, fb = integrand(p)
                tot_a += jac * fa
                tot_b += jac * fb
        return self.K_weak * tot_a, self.K_weak * tot_b

    def _weak(self, lnT: float) -> Tuple[float, float]:
        np_ = math.exp(self._w_np(lnT))
        pn_ = math.exp(self._w_pn(lnT)) if lnT > math.log(0.02) else 0.0
        return np_, pn_

    # ------------------------------------------------------------------
    # nuclear rates
    # ------------------------------------------------------------------
    def _build_nuclear(self) -> None:
        self._react = []
        for label, reac, prod, key in REACTIONS:
            pref, Q, nphot = _detailed_balance(reac, prod)
            self._react.append(dict(label=label, r=[_IDX[s] for s in reac],
                                    p=[_IDX[s] for s in prod], key=key, pref=pref,
                                    Q=Q, nphot=nphot,
                                    fr=math.prod(math.factorial(v) for v in
                                                 _multiplicity(reac).values()),
                                    fp=math.prod(math.factorial(v) for v in
                                                 _multiplicity(prod).values()),
                                    factor=self.rate_factors.get(label, 1.0)))
        # tabulate the S-factor rates on a grid in ln T9
        lnT9 = [math.log(1e-3) + (math.log(12.0) - math.log(1e-3)) * i / 299
                for i in range(300)]
        self._s_tab = {}
        for key, (a, b) in _S_REACTIONS.items():
            mu = _reduced_mass(a, b)
            vals = []
            for x in lnT9:
                T = math.exp(x) * 1e9 * _K_B_MEV
                vals.append(math.log(max(_sigma_v_from_s(S_FACTORS[key], mu,
                                                           int(NUCLIDES[a]["Z"]),
                                                           int(NUCLIDES[b]["Z"]), T),
                                         1e-300)))
            self._s_tab[key] = _Spline(lnT9, vals)

    def nuclear_rate(self, key: str, T9: float) -> float:
        """Forward N_A <sigma v> (cm^3 mol^-1 s^-1) by internal key."""
        # the fits and S-factor tables cover 1e-3 <= T9 <= 10; above that
        # every light nucleus is in statistical equilibrium and the rate is
        # held at its T9 = 10 value
        T9 = min(max(T9, 1e-3), 10.0)
        if key in self._s_tab:
            return math.exp(self._s_tab[key](math.log(T9)))
        return _fit_rate(key, T9)

    def rate(self, label: str, T9: float) -> float:
        """Forward N_A <sigma v> (cm^3 mol^-1 s^-1) by reaction label."""
        for lab, _, _, key in REACTIONS:
            if lab == label:
                return self.nuclear_rate(key, T9)
        raise KeyError(label)

    # ------------------------------------------------------------------
    # baryons
    # ------------------------------------------------------------------
    def _set_baryon_density(self, Y: float) -> None:
        m_b = _U_G * ((1.0 - Y) * NUCLIDES["p"]["mass_u"] + Y * NUCLIDES["He4"]["mass_u"] / 4.0)
        self.n_b0 = self.omega_b * _RHO_CRIT_H2 / m_b               # cm^-3 today
        T0 = self.T_cmb * _K_B_MEV
        n_gamma0 = 2.0 * _ZETA3 / math.pi ** 2 * (T0 / _HBARC) ** 3
        self.eta = self.n_b0 / n_gamma0
        self.mass_per_baryon_g = m_b

    def n_b(self, T: float) -> float:
        """Baryon number density (cm^-3) at plasma temperature T (MeV)."""
        aT = math.exp(self._lnaT(math.log(T)))
        a = aT / self.z_end * (self.T_cmb * _K_B_MEV) / T
        return self.n_b0 / a ** 3

    def hubble(self, T: float) -> float:
        """Expansion rate in s^-1 at plasma temperature T (MeV)."""
        m_b_mev = self.mass_per_baryon_g * 1e-3 * K.value("c") ** 2 / _MEV_J
        rho = self._rho_rad(T) + self.n_b(T) * m_b_mev * _HBARC ** 3
        return math.sqrt(8.0 * math.pi * rho / 3.0) / _MPL / _HBAR

    # ------------------------------------------------------------------
    # network
    # ------------------------------------------------------------------
    def _rhs_jac(self, lnT: float, Y: Sequence[float], want_jac: bool = True):
        T = math.exp(lnT)
        T9 = T / (_K_B_MEV * 1e9)
        nb = self.n_b(T)
        H = self.hubble(T)
        dlna_dlnT = self._lnaT.deriv(lnT) - 1.0
        dt = dlna_dlnT / H                      # dt / d lnT (negative)
        ns = len(Y)
        dY = [0.0] * ns
        J = [[0.0] * ns for _ in range(ns)] if want_jac else None
        # weak
        lnp, lpn = self._weak(lnT)
        f = lnp * Y[0] - lpn * Y[1]
        dY[0] -= f
        dY[1] += f
        if want_jac:
            J[0][0] -= lnp; J[0][1] += lpn
            J[1][0] += lnp; J[1][1] -= lpn
        NA = K.value("N_A")
        for rx in self._react:
            fwd = self.nuclear_rate(rx["key"], T9) * rx["factor"] / NA * nb   # s^-1 per Y
            if rx["nphot"]:
                rev = (rx["pref"] * T ** 1.5 * math.exp(-rx["Q"] / T)
                       * self.nuclear_rate(rx["key"], T9) * rx["factor"] / NA)
            else:
                rev = rx["pref"] * math.exp(-rx["Q"] / T) * fwd
            r, p = rx["r"], rx["p"]
            # flows per baryon: fwd * prod Y_r / fr ; rev * prod Y_p * nb^(np-1) / fp
            prod_r = 1.0
            for i in r:
                prod_r *= Y[i]
            prod_p = 1.0
            for i in p:
                prod_p *= Y[i]
            Ff = fwd * prod_r / rx["fr"]
            if rx["nphot"]:
                Fr = rev * prod_p / rx["fp"]
            else:
                Fr = rev * prod_p / rx["fp"]
            net = Ff - Fr
            for i in r:
                dY[i] -= net
            for i in p:
                dY[i] += net
            if want_jac:
                # d(prod)/dY_k
                dfr = [0.0] * ns
                for j, k in enumerate(r):
                    pr = fwd / rx["fr"]
                    for jj, kk in enumerate(r):
                        if jj != j:
                            pr *= Y[kk]
                    dfr[k] += pr
                for j, k in enumerate(p):
                    pr = rev / rx["fp"]
                    for jj, kk in enumerate(p):
                        if jj != j:
                            pr *= Y[kk]
                    dfr[k] -= pr
                for k in range(ns):
                    if dfr[k]:
                        for i in r:
                            J[i][k] -= dfr[k]
                        for i in p:
                            J[i][k] += dfr[k]
        dY = [v * dt for v in dY]
        if want_jac:
            J = [[v * dt for v in row] for row in J]
        return dY, J

    def _initial(self, T: float) -> List[float]:
        lnp, lpn = self._weak(math.log(T))
        Xn = lpn / (lnp + lpn)
        Y = [Xn, 1.0 - Xn] + [0.0] * 6
        # nuclear statistical equilibrium for d (others negligible)
        nb = self.n_b(T)
        rx = self._react[0]
        lam = rx["pref"] * T ** 1.5 * math.exp(-rx["Q"] / T)   # Y_n Y_p nb / Y_d
        Y[2] = Y[0] * Y[1] * nb / lam
        return Y

    def _solve(self) -> None:
        lnT = math.log(self.T_START)
        lnT_end = math.log(self.T_END)
        Y = self._initial(self.T_START)
        ns = len(Y)
        d = 1.0 / (2.0 + math.sqrt(2.0))
        e32 = 6.0 + math.sqrt(2.0)
        h = -1e-4
        atol = 1e-16
        self._hist_lnT = [lnT]
        self._hist_Y = [list(Y)]
        f0, J = self._rhs_jac(lnT, Y)
        steps = rejected = 0
        while lnT > lnT_end:
            h = -min(abs(h), lnT - lnT_end, 0.05)
            # explicit lnT derivative by finite difference
            eps = 1e-6
            fT, _ = self._rhs_jac(lnT + eps, Y, want_jac=False)
            Tdot = [(fT[i] - f0[i]) / eps for i in range(ns)]
            while True:
                W = [[(1.0 if i == j else 0.0) - h * d * J[i][j] for j in range(ns)]
                     for i in range(ns)]
                try:
                    k1 = _lu_solve(W, [f0[i] + h * d * Tdot[i] for i in range(ns)])
                    y1 = [Y[i] + 0.5 * h * k1[i] for i in range(ns)]
                    F1, _ = self._rhs_jac(lnT + 0.5 * h, y1, want_jac=False)
                    k2 = _lu_solve(W, [F1[i] - k1[i] for i in range(ns)])
                    k2 = [k2[i] + k1[i] for i in range(ns)]
                    Ynew = [Y[i] + h * k2[i] for i in range(ns)]
                    F2, Jn = self._rhs_jac(lnT + h, Ynew)
                    k3 = _lu_solve(W, [F2[i] - e32 * (k2[i] - F1[i])
                                       - 2.0 * (k1[i] - f0[i]) + h * d * Tdot[i]
                                       for i in range(ns)])
                    err = 0.0
                    for i in range(ns):
                        e = abs(h / 6.0 * (k1[i] - 2.0 * k2[i] + k3[i]))
                        sc = atol + self.rtol * max(abs(Y[i]), abs(Ynew[i]))
                        err = max(err, e / sc)
                    ok = math.isfinite(err) and min(Ynew) > -1e-12
                except (ZeroDivisionError, OverflowError, ValueError):
                    ok, err = False, float("inf")
                if ok and err <= 1.0:
                    break
                rejected += 1
                fac = 0.2 if not math.isfinite(err) else max(0.2, 0.8 * err ** (-1.0 / 3.0))
                h *= fac
                if abs(h) < 1e-14:
                    raise RuntimeError(f"BBN step underflow at T = {math.exp(lnT):.4g} MeV")
            lnT += h
            Y = [max(v, 0.0) for v in Ynew]
            f0, J = F2, Jn
            steps += 1
            self._hist_lnT.append(lnT)
            self._hist_Y.append(list(Y))
            grow = 5.0 if err == 0.0 else min(5.0, 0.8 * err ** (-1.0 / 3.0))
            h *= max(grow, 0.2)
        self.n_steps, self.n_rejected = steps, rejected
        self.Y_final = Y

    # ------------------------------------------------------------------
    # results
    # ------------------------------------------------------------------
    def _final(self) -> Dict[str, float]:
        Y = self.Y_final
        Yn, Yp, Yd, Yt, Y3, Y4, Y7, Yb = Y
        # after BBN: n -> p, t -> 3He, 7Be -> 7Li
        H = Yp + Yn
        return dict(H=H, D=Yd, He3=Y3 + Yt, He4=Y4, Li7=Y7 + Yb)

    @property
    def Y_p_bbn(self) -> float:
        """4 n_He4 / n_b (the nucleon fraction usually quoted by BBN codes)."""
        return 4.0 * self._final()["He4"]

    @property
    def Y_p(self) -> float:
        """Helium mass fraction with atomic masses, the Y_He of CMB codes."""
        f = self._final()
        mHe = NUCLIDES["He4"]["mass_u"] * f["He4"]
        mH = NUCLIDES["p"]["mass_u"] * (1.0 - 4.0 * f["He4"])
        return mHe / (mHe + mH)

    @property
    def D_H(self) -> float:
        f = self._final()
        return f["D"] / f["H"]

    @property
    def He3_H(self) -> float:
        f = self._final()
        return f["He3"] / f["H"]

    @property
    def Li7_H(self) -> float:
        f = self._final()
        return f["Li7"] / f["H"]

    @property
    def eta10(self) -> float:
        return 1e10 * self.eta

    def time(self, T: float) -> float:
        """Cosmic time in seconds at plasma temperature T (MeV), T_END <= T <= 25 MeV.

        t = 1/(2H) at 25 MeV (radiation domination, error < 1e-5 s) plus the
        integral of (d ln a / d ln T) / H over ln T.
        """
        lnT, lnT0 = math.log(T), math.log(self.T_BG_START)
        if not math.log(self.T_END) - 1e-9 <= lnT <= lnT0:
            raise ValueError("T outside the integrated range")
        t0 = 0.5 / self.hubble(self.T_BG_START)
        f = lambda x: -(self._lnaT.deriv(x) - 1.0) / self.hubble(math.exp(x))
        n = max(2, int((lnT0 - lnT) / 0.5) + 1)
        step = (lnT0 - lnT) / n
        return t0 + sum(_integrate(f, lnT + i * step, lnT + (i + 1) * step, 16) for i in range(n))

    def abundances(self, T: float) -> Dict[str, float]:
        """Y_i = n_i / n_b at plasma temperature T (MeV) from the stored solution."""
        lnT = math.log(T)
        xs = self._hist_lnT                     # decreasing
        if not xs[-1] - 1e-12 <= lnT <= xs[0] + 1e-12:
            raise ValueError("T outside the solved range")
        neg = [-x for x in xs]
        i = min(max(bisect.bisect_left(neg, -lnT) - 1, 0), len(xs) - 2)
        w = (lnT - xs[i]) / (xs[i + 1] - xs[i])
        y0, y1 = self._hist_Y[i], self._hist_Y[i + 1]
        out = {}
        for k, s in enumerate(_SPECIES):
            a, b = y0[k], y1[k]
            # abundances change by orders of magnitude between steps late on
            out[s] = (math.exp((1.0 - w) * math.log(a) + w * math.log(b)) if a > 0.0 and b > 0.0
                      else (1.0 - w) * a + w * b)
        return out

    def summary(self) -> Dict[str, object]:
        return {
            "solver": SOLVER_VERSION,
            "inputs": {"omega_b": self.omega_b, "tau_n_s": self.tau_n,
                       "delta_N": self.delta_N, "T_cmb_K": self.T_cmb,
                       "g_A": self.g_A,
                       "corrections": {"radiative": self.radiative,
                                       "finite_mass": self.finite_mass,
                                       "weak_magnetism": self.weak_magnetism,
                                       "incomplete_decoupling": self.incomplete_decoupling},
                       "rate_factors": self.rate_factors},
            "eta10": self.eta10,
            "lambda_0": self.lambda_0,
            "N_eff": self.N_eff,
            "Y_p": self.Y_p,
            "Y_p_bbn": self.Y_p_bbn,
            "D_H": self.D_H,
            "He3_H": self.He3_H,
            "Li7_H": self.Li7_H,
            "steps": self.n_steps,
            "rejected": self.n_rejected,
        }
