"""
Temperature and ionization of the intergalactic gas after the dark ages,
heated and ionized by a model of the ultraviolet background.

Until this module the engine followed the gas temperature only through
recombination (recombination.py), where Compton scattering on the CMB is
the only heating, and the reionization history only as a tanh shape with
no temperature (reionization.py). Here one parcel of gas at the mean
baryon density (or at a small linear overdensity) is followed from z = 20
to today through hydrogen and helium reionization: its hydrogen and helium
ionization states, out of equilibrium, and its temperature. The
temperature at mean density, T_0, and the slope gamma of the
temperature-density relation T = T_0 Delta^(gamma - 1) are what Lyman-alpha
forest measurements report.

MODEL
-----
Photoionization and photoheating rates per ion (H I, He I, He II) of the
fiducial ultraviolet background of Puchwein, Haardt, Haehnelt & Madau
2019, MNRAS, doi:10.1093/mnras/stz222 (arXiv:1801.04931), Table D1, as
printed (read 18 December 2026; it matches the arXiv ancillary file
rates_fiducial.txt). Its authors built it for solvers that follow
ionization out of equilibrium, as this one does. The rates are
interpolated linearly in ln(rate) against ln(1+z), as Gadget and Grackle
do, and are zero above the table's top, z = 15.1.

The other rates are those Puchwein et al. 2015 (doi:10.1093/mnras/stv773,
arXiv:1410.1531, Sect. 2.2) and the Sherwood simulations (Bolton et al.
2017, doi:10.1093/mnras/stw2397, arXiv:1605.03462) list for their solver:

  * case A radiative recombination of H II, He II and He III: Verner &
    Ferland 1996, doi:10.1086/192284 (arXiv:astro-ph/9509083), Table 1
    (the He I fit "a", valid below 1e6 K);
  * dielectronic recombination of He II: Aldrovandi & Pequignot 1973, as
    tabulated by Theuns et al. 1998, MNRAS 301, 478
    (arXiv:astro-ph/9805119), Appendix B, table of recombination rates;
  * collisional ionization of H I, He I and He II: Voronov 1997, Atomic
    Data and Nuclear Data Tables, Table 1. That paper could not be read;
    the coefficients are those quoted from it in MP-Gadget's
    libgadget/cooling_rates.c (read 18 December 2026). Collisional
    ionization cooling is that rate times the ionization energy;
  * collisional excitation cooling of H I and He II: Cen 1992, ApJS, as
    tabulated by Theuns et al. 1998, Appendix B, table of cooling rates,
    with Cen's factor (1 + (T / 1e5 K)^(1/2))^-1;
  * bremsstrahlung: the same table, with its Gaunt factor;
  * inverse Compton scattering on the CMB (Weymann 1966), with the
    engine's T_cmb.

Recombination cooling is not specified by those papers. The default here
is the set in the same table of Theuns et al. 1998 (Black 1981 and Cen
1992 fits). recombination_cooling="three_quarters_kT" replaces it with
0.75 k_B T times the recombination rate, as MP-Gadget does for its
Sherwood option.

The temperature equation is

    dT/dt = -2 H T + (2/3) T dln(Delta)/dt - T (dx_e/dt) / (1 + f + x_e)
            + (2/3) (heating - cooling) / (k_B n_tot)

with f = n_He / n_H, x_e = n_e / n_H and n_tot = n_H (1 + f + x_e). The
ionization equations are the standard balance of photoionization,
collisional ionization and recombination for H II, He II and He III. The
parcel starts at z_start from the recombination solution (x_e and T_m of
recombination.py). With an overdensity, Delta = 1 + delta_0 D(z) / D(0)
with the linear growth factor D of the engine's background, as in Hui &
Gnedin 1997 (MNRAS 292, 27, arXiv:astro-ph/9612232).

The system is stiff (photoionization is up to 1e5 times faster than the
expansion), so it is integrated with the same L-stable Rosenbrock 2(3)
pair as recombination.py, stepping exactly onto every node of the rate
table so that no step straddles a kink.

VALIDITY
--------
One homogeneous parcel in a uniform ultraviolet background. Reionization
in reality was patchy: during it, regions were reionized at different
times and the temperature varied from place to place, so the model's
ionized fraction and temperature before about z = 6 stand for averages at
best. Shock heating, which matters well above the mean density, is not
included. The ultraviolet background is a model input, not a prediction of
this engine. The validation report (IGM.md) compares the results with
Lyman-alpha forest temperature measurements, with Puchwein et al.'s own
one-cell calculation and with Planck's optical depth.

Pure standard library, like cosmology.py.
"""
from __future__ import annotations

import bisect
from copy import copy
import math
from typing import Dict, List, Optional, Sequence, Tuple

from . import constants as K
from .cosmology import Background, _gauss_legendre
from .recombination import (ATOMIC_DATA, M_H_MEAN_U, Recombination, _A_RAD,
                            _C, _H, _KB, _ME, _SIGMA_T)

__all__ = ["IntergalacticGas", "thermal_state", "SOLVER_VERSION",
           "UVB_PUCHWEIN2019", "rate_coefficients"]

SOLVER_VERSION = "immortalis.igm/1.1.0"

_EV_ERG = K.value("eV") * 1e7            # erg per eV
_KB_CGS = _KB * 1e7                      # erg / K
_KB_EV = _KB / K.value("eV")             # eV / K
# Ionization energies (erg) from the wavenumbers recombination.py carries.
_E_ION = {name: _H * _C * ATOMIC_DATA[key][0] * 1e7
          for name, key in (("HI", "L_H_ion"), ("HeI", "L_He1_ion"),
                            ("HeII", "L_He2_ion"))}
# Compton cooling per electron per kelvin of T - T_cmb at T_cmb = 1 K, erg/s:
# 4 sigma_T a_rad k_B / (m_e c) (Weymann 1966).
_COMPTON = 4.0 * _SIGMA_T * _A_RAD * _KB / (_ME * _C) * 1e7

# Puchwein et al. 2019, Table D1: z, Gamma_HI [1/s], heating_HI [eV/s],
# Gamma_HeI, heating_HeI, Gamma_HeII, heating_HeII.
UVB_PUCHWEIN2019: Tuple[Tuple[float, ...], ...] = (
    (0.0, 6.06e-14, 2.28e-13, 3.03e-14, 2.49e-13, 1.10e-15, 2.08e-14),
    (0.0491, 7.43e-14, 2.81e-13, 3.76e-14, 3.06e-13, 1.32e-15, 2.50e-14),
    (0.101, 9.08e-14, 3.44e-13, 4.63e-14, 3.75e-13, 1.59e-15, 3.00e-14),
    (0.155, 1.10e-13, 4.19e-13, 5.68e-14, 4.58e-13, 1.90e-15, 3.59e-14),
    (0.211, 1.34e-13, 5.09e-13, 6.94e-14, 5.58e-13, 2.26e-15, 4.28e-14),
    (0.271, 1.61e-13, 6.15e-13, 8.44e-14, 6.76e-13, 2.69e-15, 5.08e-14),
    (0.333, 1.94e-13, 7.40e-13, 1.02e-13, 8.15e-13, 3.19e-15, 6.00e-14),
    (0.399, 2.31e-13, 8.85e-13, 1.23e-13, 9.77e-13, 3.77e-15, 7.07e-14),
    (0.468, 2.75e-13, 1.05e-12, 1.46e-13, 1.17e-12, 4.43e-15, 8.27e-14),
    (0.54, 3.24e-13, 1.24e-12, 1.74e-13, 1.38e-12, 5.17e-15, 9.63e-14),
    (0.615, 3.81e-13, 1.46e-12, 2.05e-13, 1.62e-12, 6.00e-15, 1.11e-13),
    (0.695, 4.43e-13, 1.70e-12, 2.39e-13, 1.89e-12, 6.90e-15, 1.28e-13),
    (0.778, 5.13e-13, 1.97e-12, 2.77e-13, 2.19e-12, 7.88e-15, 1.45e-13),
    (0.865, 5.88e-13, 2.26e-12, 3.19e-13, 2.51e-12, 8.91e-15, 1.64e-13),
    (0.957, 6.69e-13, 2.56e-12, 3.63e-13, 2.85e-12, 9.97e-15, 1.83e-13),
    (1.05, 7.53e-13, 2.88e-12, 4.08e-13, 3.20e-12, 1.10e-14, 2.01e-13),
    (1.15, 8.38e-13, 3.20e-12, 4.54e-13, 3.55e-12, 1.19e-14, 2.18e-13),
    (1.26, 9.22e-13, 3.52e-12, 4.99e-13, 3.88e-12, 1.27e-14, 2.33e-13),
    (1.37, 1.00e-12, 3.81e-12, 5.39e-13, 4.17e-12, 1.32e-14, 2.43e-13),
    (1.49, 1.07e-12, 4.06e-12, 5.74e-13, 4.41e-12, 1.33e-14, 2.46e-13),
    (1.61, 1.13e-12, 4.26e-12, 6.01e-13, 4.58e-12, 1.30e-14, 2.43e-13),
    (1.74, 1.17e-12, 4.42e-12, 6.19e-13, 4.68e-12, 1.24e-14, 2.33e-13),
    (1.87, 1.20e-12, 4.52e-12, 6.29e-13, 4.70e-12, 1.15e-14, 2.18e-13),
    (2.01, 1.21e-12, 4.55e-12, 6.28e-13, 4.63e-12, 1.04e-14, 1.98e-13),
    (2.16, 1.21e-12, 4.52e-12, 6.17e-13, 4.46e-12, 8.92e-15, 1.72e-13),
    (2.32, 1.20e-12, 4.43e-12, 5.96e-13, 4.20e-12, 7.23e-15, 1.42e-13),
    (2.48, 1.17e-12, 4.29e-12, 5.66e-13, 3.86e-12, 5.30e-15, 1.07e-13),
    (2.65, 1.12e-12, 4.10e-12, 5.30e-13, 3.45e-12, 3.17e-15, 6.99e-14),
    (2.83, 1.07e-12, 3.89e-12, 4.93e-13, 3.03e-12, 1.21e-15, 3.45e-14),
    (3.02, 1.02e-12, 3.69e-12, 4.61e-13, 2.75e-12, 4.26e-16, 1.58e-14),
    (3.21, 9.68e-13, 3.50e-12, 4.33e-13, 2.54e-12, 2.10e-16, 9.00e-15),
    (3.42, 9.18e-13, 3.32e-12, 4.09e-13, 2.38e-12, 1.35e-16, 6.17e-15),
    (3.64, 8.73e-13, 3.17e-12, 3.90e-13, 2.24e-12, 9.56e-17, 4.51e-15),
    (3.87, 8.34e-13, 3.04e-12, 3.75e-13, 2.15e-12, 7.04e-17, 3.38e-15),
    (4.11, 8.02e-13, 2.94e-12, 3.65e-13, 2.09e-12, 5.30e-17, 2.56e-15),
    (4.36, 7.77e-13, 2.86e-12, 3.60e-13, 2.05e-12, 4.04e-17, 1.94e-15),
    (4.62, 7.58e-13, 2.81e-12, 3.59e-13, 2.04e-12, 2.98e-17, 1.44e-15),
    (4.89, 7.45e-13, 2.79e-12, 3.61e-13, 2.04e-12, 2.21e-17, 1.06e-15),
    (5.18, 7.32e-13, 2.76e-12, 3.63e-13, 2.05e-12, 1.66e-17, 7.72e-16),
    (5.49, 7.09e-13, 2.68e-12, 3.55e-13, 2.00e-12, 1.26e-17, 5.58e-16),
    (5.81, 6.09e-13, 2.29e-12, 2.97e-13, 1.66e-12, 9.88e-18, 4.02e-16),
    (6.14, 3.11e-15, 1.86e-14, 3.77e-15, 3.21e-14, 7.83e-18, 2.82e-16),
    (6.49, 7.29e-16, 4.41e-15, 8.94e-16, 7.65e-15, 3.45e-18, 1.45e-16),
    (6.86, 3.37e-16, 2.05e-15, 4.16e-16, 3.55e-15, 1.72e-18, 8.03e-17),
    (7.25, 2.15e-16, 1.32e-15, 2.68e-16, 2.26e-15, 9.34e-19, 4.54e-17),
    (7.65, 1.56e-16, 9.58e-16, 1.95e-16, 1.63e-15, 5.21e-19, 2.56e-17),
    (8.07, 1.20e-16, 7.44e-16, 1.52e-16, 1.26e-15, 2.94e-19, 1.43e-17),
    (8.52, 9.67e-17, 6.02e-16, 1.24e-16, 1.02e-15, 1.68e-19, 7.95e-18),
    (8.99, 7.96e-17, 4.99e-16, 1.03e-16, 8.49e-16, 9.97e-20, 4.46e-18),
    (9.48, 6.67e-17, 4.21e-16, 8.70e-17, 7.19e-16, 6.27e-20, 2.58e-18),
    (9.99, 5.66e-17, 3.58e-16, 7.43e-17, 6.15e-16, 4.28e-20, 1.56e-18),
    (10.5, 4.83e-17, 3.08e-16, 6.40e-17, 5.31e-16, 3.21e-20, 1.01e-18),
    (11.1, 4.15e-17, 2.65e-16, 5.52e-17, 4.59e-16, 2.59e-20, 6.96e-19),
    (11.7, 3.56e-17, 2.27e-16, 4.74e-17, 3.94e-16, 2.11e-20, 5.00e-19),
    (12.3, 3.06e-17, 1.96e-16, 4.08e-17, 3.39e-16, 1.78e-20, 3.72e-19),
    (13.0, 2.65e-17, 1.69e-16, 3.53e-17, 2.93e-16, 1.54e-20, 2.82e-19),
    (13.7, 2.30e-17, 1.47e-16, 3.06e-17, 2.55e-16, 1.33e-20, 2.13e-19),
    (14.4, 2.00e-17, 1.28e-16, 2.66e-17, 2.21e-16, 1.16e-20, 1.58e-19),
    (15.1, 1.74e-17, 1.11e-16, 2.32e-17, 1.92e-16, 1.01e-20, 1.10e-19),
)

# Verner & Ferland 1996, Table 1: a [cm^3/s], b, T0 [K], T1 [K].
_VF96 = {"HII": (7.982e-11, 0.7480, 3.148, 7.036e5),
         "HeII": (3.294e-11, 0.6910, 1.554e1, 3.676e7),
         "HeIII": (1.891e-10, 0.7524, 9.370, 2.774e6)}
# Voronov 1997, Table 1 (via MP-Gadget): dE [eV], P, A [cm^3/s], X, K.
_VORONOV = {"HI": (13.6, 0.0, 0.291e-7, 0.232, 0.39),
            "HeI": (24.6, 0.0, 0.175e-7, 0.180, 0.35),
            "HeII": (54.4, 1.0, 0.205e-8, 0.265, 0.25)}


def _vf96(T: float, a: float, b: float, t0: float, t1: float) -> float:
    s0 = math.sqrt(T / t0)
    s1 = math.sqrt(T / t1)
    return a / (s0 * (1.0 + s0) ** (1.0 - b) * (1.0 + s1) ** (1.0 + b))


def _voronov(T: float, dE: float, P: float, A: float, X: float, Kp: float
             ) -> float:
    U = dE / (_KB_EV * T)
    if U > 700.0:
        return 0.0
    return A * (1.0 + P * math.sqrt(U)) * U ** Kp * math.exp(-U) / (X + U)


def rate_coefficients(T: float, *, recombination_cooling: str = "black1981",
                      excitation_t0: float = 1e5) -> Dict[str, float]:
    """Rate coefficients (cm^3/s) and cooling coefficients (erg cm^3/s)
    at temperature T in kelvin. Cooling coefficients multiply n_e n_ion;
    'brems' multiplies n_e (n_HII + n_HeII + 4 n_HeIII)."""
    T = max(T, 1.0)
    out = {"alpha_HII": _vf96(T, *_VF96["HII"]),
           "alpha_HeII": _vf96(T, *_VF96["HeII"]),
           "alpha_HeIII": _vf96(T, *_VF96["HeIII"])}
    die = (1.9e-3 * T ** -1.5 * math.exp(-4.7e5 / T)
           * (1.0 + 0.3 * math.exp(-9.4e4 / T)))
    out["alpha_d"] = die
    for ion in ("HI", "HeI", "HeII"):
        out["k_" + ion] = _voronov(T, *_VORONOV[ion])
        out["ci_" + ion] = out["k_" + ion] * _E_ION[ion]
    cen = 1.0 / (1.0 + math.sqrt(T / excitation_t0))
    out["ce_HI"] = 7.5e-19 * math.exp(-118348.0 / T) * cen
    out["ce_HeII"] = 5.54e-17 * T ** -0.397 * math.exp(-473638.0 / T) * cen
    if recombination_cooling == "black1981":
        shape = math.sqrt(T) * (T / 1e3) ** -0.2 / (1.0 + (T / 1e6) ** 0.7)
        out["rc_HII"] = 8.70e-27 * shape
        out["rc_HeII"] = 1.55e-26 * T ** 0.3647
        out["rc_HeIII"] = 3.48e-26 * shape
        out["rc_d"] = (1.24e-13 * T ** -1.5 * math.exp(-4.7e5 / T)
                       * (1.0 + 0.3 * math.exp(-9.4e4 / T)))
    elif recombination_cooling == "three_quarters_kT":
        kt = 0.75 * _KB_CGS * T
        out["rc_HII"] = kt * out["alpha_HII"]
        out["rc_HeII"] = kt * out["alpha_HeII"]
        out["rc_HeIII"] = kt * out["alpha_HeIII"]
        out["rc_d"] = 1.24e-13 / 1.9e-3 * die
    else:
        raise ValueError("recombination_cooling must be 'black1981' or "
                         "'three_quarters_kT'")
    gaunt = 1.1 + 0.34 * math.exp(-(5.5 - math.log10(T)) ** 2 / 3.0)
    out["brems"] = 1.42e-27 * gaunt * math.sqrt(T)
    return out


def _solve_linear(m: List[List[float]], b: List[float]) -> List[float]:
    """Gaussian elimination with partial pivoting (small dense systems)."""
    n = len(b)
    a = [row[:] + [b[i]] for i, row in enumerate(m)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(a[r][c]))
        if a[p][c] == 0.0:
            raise ZeroDivisionError("singular matrix")
        if p != c:
            a[c], a[p] = a[p], a[c]
        piv = a[c][c]
        for r in range(c + 1, n):
            fct = a[r][c] / piv
            if fct != 0.0:
                ar, ac = a[r], a[c]
                for k in range(c, n + 1):
                    ar[k] -= fct * ac[k]
    x = [0.0] * n
    for r in range(n - 1, -1, -1):
        s = a[r][n] - sum(a[r][k] * x[k] for k in range(r + 1, n))
        x[r] = s / a[r][r]
    return x


_GL_X, _GL_W = _gauss_legendre(4)


class IntergalacticGas:
    """One parcel of intergalactic gas from z_start to today.

    Parameters
    ----------
    background : Background, optional
        Expansion history. Defaults to the engine's default parameter set.
    helium_fraction : float
        Primordial helium mass fraction (CAMB's YHe convention).
    uvb : sequence of rows, optional
        (z, Gamma_HI, H_HI, Gamma_HeI, H_HeI, Gamma_HeII, H_HeII) with
        rates in 1/s and heating in eV/s, increasing in z. Defaults to
        Puchwein et al. 2019 (UVB_PUCHWEIN2019).
    z_start : float
        Starting redshift, above the top of the rate table.
    overdensity : float
        Linear density contrast today, delta_0. The parcel's density is
        (1 + delta_0 D(z) / D(0)) times the mean. Zero for the mean.
    recombination : Recombination, optional
        Supplies x_e and T_m at z_start; built if not given.
    recombination_cooling, excitation_t0 : see rate_coefficients.
    rtol : float
        Relative tolerance of the integrator.
    """

    def __init__(self, background: Optional[Background] = None, *,
                 helium_fraction: float = 0.2454,
                 uvb: Optional[Sequence[Sequence[float]]] = None,
                 z_start: float = 20.0, overdensity: float = 0.0,
                 recombination: Optional[Recombination] = None,
                 recombination_cooling: str = "black1981",
                 excitation_t0: float = 1e5, rtol: float = 1e-6,
                 max_step_frac: float = 0.01):
        self.bg = background if background is not None else Background()
        p = self.bg.params
        if not 0.0 < helium_fraction < 0.5:
            raise ValueError("helium mass fraction outside (0, 0.5)")
        if abs(overdensity) >= 0.5:
            raise ValueError("overdensity must be a small linear contrast")
        rows = [tuple(float(v) for v in r)
                for r in (uvb if uvb is not None else UVB_PUCHWEIN2019)]
        if len(rows) < 2 or any(len(r) != 7 for r in rows):
            raise ValueError("uvb needs rows of 7 numbers")
        if any(b[0] <= a[0] for a, b in zip(rows, rows[1:])):
            raise ValueError("uvb redshifts must increase")
        if rows[0][0] > 0.0:
            raise ValueError("uvb must start at z = 0")
        if any(v <= 0.0 for r in rows for v in r[1:]):
            raise ValueError("uvb rates must be positive")
        if z_start < rows[-1][0]:
            raise ValueError("z_start must be at or above the top of the uvb")
        rate_coefficients(1e4, recombination_cooling=recombination_cooling,
                          excitation_t0=excitation_t0)
        self.uvb = rows
        self._uvb_z = [r[0] for r in rows]
        self._uvb_l1z = [math.log1p(r[0]) for r in rows]
        self._uvb_log = [[math.log(v) for v in r[1:]] for r in rows]
        self.Y = float(helium_fraction)
        self.z_start = float(z_start)
        self.delta0 = float(overdensity)
        self.rtol = float(rtol)
        self.max_step_frac = float(max_step_frac)
        self.rc_mode = recombination_cooling
        self.excitation_t0 = float(excitation_t0)
        self.T0_cmb = p.T_cmb_K
        rec = recombination if recombination is not None else Recombination(
            self.bg, helium_fraction=self.Y)
        if rec.bg is not self.bg and rec.bg.params != p:
            raise ValueError("recombination solved on another background")
        self.rec = rec
        self.fHe = rec.fHe
        self.n_H0 = rec.n_H0 * 1e-6                      # cm^-3 today
        self._growth_table()
        self.n_rhs_calls = 0
        self.n_steps = 0
        self.n_rejected = 0
        self._solve()

    # ------------------------------------------------------------------
    # inputs
    # ------------------------------------------------------------------
    def _growth_table(self) -> None:
        """D(z) / D(0) and f = dln D / dln a on a grid, for overdensity.

        D = E(a) int_0^a da' / (a' E)^3, exact for matter and a cosmological
        constant. Photons and relativistic neutrinos, below 1 % of the
        matter density at z < 20, are left out of E for this purpose."""
        if self.delta0 == 0.0:
            self._gz = None
            return
        bg = self.bg

        def E(a: float) -> float:
            return math.sqrt(bg.E2(a) - bg.Omega_gamma / a ** 4 - bg.Omega_nu_rel(a))
        n = 400
        lna_lo = math.log(1.0 / (1.0 + self.z_start)) - 0.05
        grid = [lna_lo + (0.0 - lna_lo) * i / (n - 1) for i in range(n)]
        # I(a) = int_0^a da / (a E)^3; from 0 to a_lo by Gauss-Legendre in a.
        a_lo = math.exp(grid[0])
        xs, ws = _gauss_legendre(20)
        I0 = sum(w * 0.5 * a_lo / (0.5 * a_lo * (1 + x) * E(0.5 * a_lo * (1 + x))) ** 3
                 for x, w in zip(xs, ws))
        Is = [I0]
        for l0, l1 in zip(grid, grid[1:]):
            h = 0.5 * (l1 - l0)
            m = 0.5 * (l0 + l1)
            s = 0.0
            for x, w in zip(_GL_X, _GL_W):
                a = math.exp(m + h * x)
                s += w * a / (a * E(a)) ** 3
            Is.append(Is[-1] + h * s)
        Ds, fs = [], []
        for lna, I in zip(grid, Is):
            a = math.exp(lna)
            e = E(a)
            eps = 1e-5
            dlnE = (math.log(E(a * math.exp(eps))) - math.log(E(a * math.exp(-eps)))) / (2 * eps)
            Ds.append(e * I)
            fs.append(dlnE + 1.0 / (I * a * a * e ** 3))
        D0 = Ds[-1]
        self._gz = (grid, [d / D0 for d in Ds], fs)

    def _density(self, z: float) -> Tuple[float, float]:
        """(Delta, dln Delta / dt / H) at redshift z."""
        if self._gz is None:
            return 1.0, 0.0
        grid, Ds, fs = self._gz
        lna = -math.log1p(z)
        i = min(max(bisect.bisect_right(grid, lna) - 1, 0), len(grid) - 2)
        t = (lna - grid[i]) / (grid[i + 1] - grid[i])
        D = Ds[i] + t * (Ds[i + 1] - Ds[i])
        fg = fs[i] + t * (fs[i + 1] - fs[i])
        d = self.delta0 * D
        return 1.0 + d, fg * d / (1.0 + d)

    def _uvb_rates(self, z: float, seg: Optional[int]) -> Tuple[float, ...]:
        """Rates on table interval seg (extrapolated linearly in log within
        it), or zero for seg None (above the table)."""
        if seg is None:
            return (0.0,) * 6
        l = math.log1p(z)
        l0, l1 = self._uvb_l1z[seg], self._uvb_l1z[seg + 1]
        t = (l - l0) / (l1 - l0)
        g0, g1 = self._uvb_log[seg], self._uvb_log[seg + 1]
        return tuple(math.exp(a + t * (b - a)) for a, b in zip(g0, g1))

    def uvb_rates(self, z: float) -> Dict[str, float]:
        """Photoionization (1/s) and photoheating (erg/s) rates at z."""
        seg = self._segment(z)
        r = self._uvb_rates(z, seg)
        return dict(Gamma_HI=r[0], heat_HI=r[1] * _EV_ERG, Gamma_HeI=r[2],
                    heat_HeI=r[3] * _EV_ERG, Gamma_HeII=r[4],
                    heat_HeII=r[5] * _EV_ERG)

    def _segment(self, z: float) -> Optional[int]:
        if z > self._uvb_z[-1]:
            return None
        i = bisect.bisect_right(self._uvb_z, z) - 1
        return min(max(i, 0), len(self._uvb_z) - 2)

    # ------------------------------------------------------------------
    # equations
    # ------------------------------------------------------------------
    def rhs(self, z: float, y: Sequence[float], seg: Optional[int] = None,
            parts: bool = False):
        """d/dz of (x_HII, x_HeII, x_HeIII, T); fractions per H nucleus."""
        self.n_rhs_calls += 1
        x2, x3, x4, T = y
        f = self.fHe
        x1 = 1.0 - x2
        x5 = f - x3 - x4                                 # He I per H
        Delta, dlnD = self._density(z)
        H = self.bg.H(1.0 / (1.0 + z))
        nH = self.n_H0 * (1.0 + z) ** 3 * Delta
        xe = x2 + x3 + 2.0 * x4
        ne = nH * xe
        G1, E1, G2, E2, G3, E3 = self._uvb_rates(z, seg)
        r = rate_coefficients(T, recombination_cooling=self.rc_mode,
                              excitation_t0=self.excitation_t0)
        ion_H = x1 * (G1 + ne * r["k_HI"])
        rec_H = x2 * ne * r["alpha_HII"]
        ion_He1 = x5 * (G2 + ne * r["k_HeI"])
        ion_He2 = x3 * (G3 + ne * r["k_HeII"])
        rec_He2 = x3 * ne * (r["alpha_HeII"] + r["alpha_d"])
        rec_He3 = x4 * ne * r["alpha_HeIII"]
        dx2 = ion_H - rec_H
        dx3 = ion_He1 + rec_He3 - ion_He2 - rec_He2
        dx4 = ion_He2 - rec_He3
        dxe = dx2 + dx3 + 2.0 * dx4
        heat = nH * (x1 * E1 + x5 * E2 + x3 * E3) * _EV_ERG
        Tr = self.T0_cmb * (1.0 + z)
        cool_parts = {
            "collisional_ionization": ne * nH * (x1 * r["ci_HI"] + x5 * r["ci_HeI"]
                                                 + x3 * r["ci_HeII"]),
            "collisional_excitation": ne * nH * (x1 * r["ce_HI"] + x3 * r["ce_HeII"]),
            "recombination": ne * nH * (x2 * r["rc_HII"] + x3 * (r["rc_HeII"] + r["rc_d"])
                                        + x4 * r["rc_HeIII"]),
            "bremsstrahlung": ne * nH * r["brems"] * (x2 + x3 + 4.0 * x4),
            "compton": ne * _COMPTON * Tr ** 4 * (T - Tr),
        }
        cool = sum(cool_parts.values())
        ntot = nH * (1.0 + f + xe)
        dT = (-2.0 * H * T + (2.0 / 3.0) * T * H * dlnD
              - T * dxe / (1.0 + f + xe)
              + (2.0 / 3.0) * (heat - cool) / (_KB_CGS * ntot))
        dzdt = -(1.0 + z) * H
        out = [dx2 / dzdt, dx3 / dzdt, dx4 / dzdt, dT / dzdt]
        if parts:
            return out, dict(heating=heat, cooling=cool_parts, n_H=nH, n_e=ne,
                             hubble_cooling=3.0 * H * ntot * _KB_CGS * T)
        return out

    # ------------------------------------------------------------------
    # integration
    # ------------------------------------------------------------------
    def _jacobian(self, z: float, y: List[float], f0: List[float],
                  seg: Optional[int]) -> Tuple[List[List[float]], List[float]]:
        n = 4
        J = [[0.0] * n for _ in range(n)]
        comp = (1.0, self.fHe, self.fHe)
        for j in range(n):
            if j < 3:
                small = max(min(abs(y[j]), abs(comp[j] - y[j])), 1e-10)
                dy = 1e-7 * small * (1.0 if y[j] < 0.5 * comp[j] else -1.0)
            else:
                dy = 1e-7 * max(abs(y[j]), 1.0)
            yp = list(y)
            yp[j] += dy
            fp = self.rhs(z, yp, seg)
            for i in range(n):
                J[i][j] = (fp[i] - f0[i]) / dy
        dz = -1e-7 * (1.0 + abs(z))
        ft = self.rhs(z + dz, y, seg)
        Tt = [(ft[i] - f0[i]) / dz for i in range(n)]
        return J, Tt

    def _scale(self, i: int, a: float, b: float) -> float:
        if i < 3:
            c = 1.0 if i == 0 else self.fHe
            return self.rtol * max(min(abs(a), abs(c - a)),
                                   min(abs(b), abs(c - b)), 1e-10)
        return 1e-6 + self.rtol * max(abs(a), abs(b))

    def _valid(self, y: Sequence[float]) -> bool:
        tol = 1e-12
        x5 = self.fHe - y[1] - y[2]
        return (-tol <= y[0] <= 1.0 + tol and y[1] >= -tol and y[2] >= -tol
                and x5 >= -tol and y[3] > 0.0)

    def _trial(self, z, y, f0, seg, h, jac):
        """One Rosenbrock 2(3) trial. The caller owns accept/reject decisions."""
        d = 1.0 / (2.0 + math.sqrt(2.0))
        e32 = 6.0 + math.sqrt(2.0)
        n = 4
        J, Tt = jac
        W = [[(1.0 if i == j else 0.0) - h * d * J[i][j] for j in range(n)]
             for i in range(n)]
        try:
            k1 = _solve_linear(W, [f0[i] + h * d * Tt[i] for i in range(n)])
            y1 = [y[i] + 0.5 * h * k1[i] for i in range(n)]
            F1 = self.rhs(z + 0.5 * h, y1, seg)
            k2 = _solve_linear(W, [F1[i] - k1[i] for i in range(n)])
            k2 = [k2[i] + k1[i] for i in range(n)]
            ynew = [y[i] + h * k2[i] for i in range(n)]
            F2 = self.rhs(z + h, ynew, seg)
            k3 = _solve_linear(W, [F2[i] - e32 * (k2[i] - F1[i])
                                   - 2.0 * (k1[i] - f0[i]) + h * d * Tt[i]
                                   for i in range(n)])
            err = 0.0
            for i in range(n):
                e = abs(h / 6.0 * (k1[i] - 2.0 * k2[i] + k3[i]))
                err = max(err, e / self._scale(i, y[i], ynew[i]))
            ok = math.isfinite(err) and self._valid(ynew)
        except (ZeroDivisionError, OverflowError, ValueError):
            ok, err = False, float("inf")
        if not ok:
            return None, None, float("inf")
        return ynew, F2, err

    def _integrate(self, z_hi, z_lo, states, seg, parcels):
        """Advance one parcel or a symmetric pair with one adaptive step size.

        A slope divides two small differences. Independent controller decisions
        amplify interpolation and truncation errors. Reject the entire pair
        when either trial fails, without coupling their physical equations.
        """
        z = z_hi
        f = [p.rhs(z, y, seg) for p, y in zip(parcels, states)]
        h = -min(1e-3 * (1.0 + z), z_hi - z_lo)
        while z > z_lo:
            h = -min(abs(h), self.max_step_frac * (1.0 + z), z - z_lo)
            jac = [p._jacobian(z, y, f0, seg) for p, y, f0 in zip(parcels, states, f)]
            while True:
                trials = [p._trial(z, y, f0, seg, h, j)
                          for p, y, f0, j in zip(parcels, states, f, jac)]
                err = max(trial[2] for trial in trials)
                if err <= 1.0:
                    break
                for p in parcels:
                    p.n_rejected += 1
                h *= 0.2 if not math.isfinite(err) else max(0.2, 0.8 * err ** (-1.0 / 3.0))
                if abs(h) < 1e-13 * (1.0 + z):
                    raise RuntimeError(f"IGM step underflow at z = {z:.6g}")
            znew = z + h
            if znew - z_lo < 1e-12 * (1.0 + z_lo):
                znew = z_lo
            for i, (p, (y, F2, _)) in enumerate(zip(parcels, trials)):
                y = [min(max(y[0], 0.0), 1.0), max(y[1], 0.0), max(y[2], 0.0), y[3]]
                f1 = F2 if znew == z + h else p.rhs(znew, y, seg)
                p._steps.append((znew, z, y, states[i], f1, f[i]))
                states[i], f[i] = y, f1
                p.n_steps += 1
            z = znew
            grow = 5.0 if err == 0.0 else min(5.0, 0.8 * err ** (-1.0 / 3.0))
            h *= max(grow, 0.2)

    def _solve(self, partner=None) -> None:
        parcels = (self,) if partner is None else (self, partner)
        st = self.rec.state(self.z_start)
        initial = [st["x_H"], self.fHe * st["x_He"], 0.0, st["T_m"]]
        states = [initial.copy() for _ in parcels]
        for p in parcels:
            p.y_start = initial.copy()
            p._steps = []
            p.n_rhs_calls = p.n_steps = p.n_rejected = 0
            p._tau_cache = {}
        top = self._uvb_z[-1]
        if self.z_start > top:
            self._integrate(self.z_start, top, states, None, parcels)
        for seg in range(len(self._uvb_z) - 2, -1, -1):
            self._integrate(self._uvb_z[seg + 1], self._uvb_z[seg], states, seg, parcels)
        for p in parcels:
            p._steps.reverse()                         # increasing z
            p._step_lo = [s[0] for s in p._steps]

    def symmetric_pair(self, delta):
        """Reuse immutable background inputs. Give each parcel its own trajectory."""
        if not 0.0 < delta < 0.5:
            raise ValueError("Expected 0 < delta < 0.5")
        hi = copy(self)
        hi.delta0 = float(delta)
        hi._growth_table()
        lo = copy(hi)
        lo.delta0 = -hi.delta0
        hi._solve(partner=lo)
        return hi, lo

    # ------------------------------------------------------------------
    # dense output
    # ------------------------------------------------------------------
    def _interp(self, z: float) -> List[float]:
        if z < 0.0 or z > self.z_start:
            raise ValueError(f"z = {z} outside [0, {self.z_start}]")
        i = bisect.bisect_right(self._step_lo, z) - 1
        i = min(max(i, 0), len(self._steps) - 1)
        z0, z1, y0, y1, f0, f1 = self._steps[i]
        hh = z1 - z0
        t = (z - z0) / hh
        h00 = (1 + 2 * t) * (1 - t) ** 2
        h10 = t * (1 - t) ** 2
        h01 = t * t * (3 - 2 * t)
        h11 = t * t * (t - 1)
        return [h00 * y0[k] + h10 * hh * f0[k] + h01 * y1[k] + h11 * hh * f1[k]
                for k in range(4)]

    def state(self, z: float) -> Dict[str, float]:
        """Ionization fractions (per H for hydrogen, per He for helium),
        x_e per H, temperature, and density contrast at redshift z."""
        x2, x3, x4, T = self._interp(z)
        f = self.fHe
        x2 = min(max(x2, 0.0), 1.0)
        x3 = max(x3, 0.0)
        x4 = max(x4, 0.0)
        return dict(x_HI=1.0 - x2, x_HII=x2, x_HeI=max(f - x3 - x4, 0.0) / f,
                    x_HeII=x3 / f, x_HeIII=x4 / f, x_e=x2 + x3 + 2.0 * x4,
                    T=T, Delta=self._density(z)[0])

    def T(self, z: float) -> float:
        return self._interp(z)[3]

    def x_e(self, z: float) -> float:
        x2, x3, x4, _ = self._interp(z)
        return x2 + x3 + 2.0 * x4

    def heating_and_cooling(self, z: float) -> Dict[str, float]:
        """Heating and the cooling terms (erg cm^-3 s^-1) at redshift z."""
        y = self._interp(z)
        _, parts = self.rhs(z, y, self._segment(z), parts=True)
        out = {"photoheating": parts["heating"],
               "adiabatic_expansion": parts["hubble_cooling"]}
        out.update(parts["cooling"])
        return out

    # ------------------------------------------------------------------
    # derived quantities
    # ------------------------------------------------------------------
    def dtau_dz(self, z: float) -> float:
        """Thomson optical depth per unit redshift (mean density)."""
        a = 1.0 / (1.0 + z)
        ne = self.n_H0 * 1e6 * (1.0 + z) ** 3 * self.x_e(z)   # m^-3
        return ne * _SIGMA_T * _C / ((1.0 + z) * self.bg.H(a))

    def optical_depth(self, z: Optional[float] = None) -> float:
        """Thomson optical depth from today to z (default z_start),
        counting every free electron, residual ones included."""
        z = self.z_start if z is None else float(z)
        if not 0.0 <= z <= self.z_start:
            raise ValueError("z outside [0, z_start]")
        key = round(z, 12)
        if key in self._tau_cache:
            return self._tau_cache[key]
        total = 0.0
        for z0, z1, *_ in self._steps:
            if z0 >= z:
                break
            hi = min(z1, z)
            mid, half = 0.5 * (z0 + hi), 0.5 * (hi - z0)
            total += half * sum(w * self.dtau_dz(mid + half * x)
                                for x, w in zip(_GL_X, _GL_W))
        self._tau_cache[key] = total
        return total

    def crossing(self, quantity: str, level: float) -> Optional[float]:
        """Lowest redshift at which `quantity` (a key of state) crosses
        `level`; for x_HII and x_HeIII, where the gas last became that
        ionized. None if it never does."""
        zs = [s[0] for s in self._steps] + [self._steps[-1][1]]
        vals = [self.state(z)[quantity] for z in zs]
        for i in range(1, len(zs)):
            if (vals[i] - level) * (vals[i - 1] - level) <= 0.0 and vals[i] != vals[i - 1]:
                lo, hi = zs[i - 1], zs[i]
                for _ in range(60):
                    mid = 0.5 * (lo + hi)
                    if (self.state(mid)[quantity] - level) * (vals[i - 1] - level) > 0.0:
                        lo = mid
                    else:
                        hi = mid
                return 0.5 * (lo + hi)
        return None

    def peak_temperature(self, z_lo: float, z_hi: float) -> Tuple[float, float]:
        """(z, T) of the highest temperature with z_lo <= z <= z_hi."""
        n = int(max(200, 400 * (z_hi - z_lo)))
        best = max(((z_lo + (z_hi - z_lo) * i / n) for i in range(n + 1)),
                   key=self.T)
        lo, hi = max(z_lo, best - (z_hi - z_lo) / n), min(z_hi, best + (z_hi - z_lo) / n)
        g = (math.sqrt(5.0) - 1.0) / 2.0
        for _ in range(60):
            a, b = hi - g * (hi - lo), lo + g * (hi - lo)
            if self.T(a) > self.T(b):
                hi = b
            else:
                lo = a
        zb = 0.5 * (lo + hi)
        return zb, self.T(zb)

    def table(self, redshifts: Sequence[float]) -> List[Dict[str, float]]:
        return [dict(z=float(z), **self.state(z)) for z in redshifts]

    def summary(self) -> dict:
        zp, Tp = self.peak_temperature(4.5, self.uvb[-1][0])
        zq, Tq = self.peak_temperature(1.5, 4.5)
        return {
            "solver": SOLVER_VERSION,
            "parameter_hash": self.bg.params.parameter_hash(),
            "helium_fraction": self.Y,
            "z_start": self.z_start,
            "overdensity_today": self.delta0,
            "recombination_cooling": self.rc_mode,
            "uvb_z_max": self.uvb[-1][0],
            "z_HII_half": self.crossing("x_HII", 0.5),
            "z_HII_0p99": self.crossing("x_HII", 0.99),
            "z_HII_0p999": self.crossing("x_HII", 0.999),
            "z_HeIII_half": self.crossing("x_HeIII", 0.5),
            "z_HeIII_0p99": self.crossing("x_HeIII", 0.99),
            "T_peak_hydrogen": {"z": zp, "T": Tp},
            "T_peak_helium": {"z": zq, "T": Tq},
            "T0": {f"{z:g}": self.T(z) for z in (0.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0)},
            "tau_to_z_start": self.optical_depth(),
            "steps": self.n_steps,
        }


def thermal_state(background: Optional[Background] = None, *,
                  redshifts: Sequence[float] = (2.0, 3.0, 4.0, 5.0),
                  delta: float = 1e-3, **kwargs) -> Dict[str, object]:
    """T_0 and the linear slope gamma of the temperature-density relation.

    Three parcels are run: the mean, and linear contrasts +delta and -delta
    today. The two contrasts use the same adaptive time steps.
    gamma - 1 = dln T / dln Delta between the two outer parcels
    (Hui & Gnedin 1997, linear theory)."""
    bg = background if background is not None else Background()
    rec = kwargs.pop("recombination", None)
    if rec is None:
        rec = Recombination(bg, helium_fraction=kwargs.get("helium_fraction", 0.2454))
    mean = IntergalacticGas(bg, recombination=rec, **kwargs)
    hi, lo = mean.symmetric_pair(delta)
    rows = []
    for z in redshifts:
        sh, sl = hi.state(z), lo.state(z)
        g = 1.0 + (math.log1p((sh["T"] - sl["T"]) / sl["T"]) /
                   math.log1p((sh["Delta"] - sl["Delta"]) / sl["Delta"]))
        rows.append(dict(z=float(z), T0=mean.T(z), gamma=g))
    return {"mean": mean, "rows": rows}


if __name__ == "__main__":  # pragma: no cover
    import json
    import time
    t0 = time.time()
    gas = IntergalacticGas()
    print(json.dumps(gas.summary(), indent=1))
    print(f"{time.time() - t0:.2f} s")
