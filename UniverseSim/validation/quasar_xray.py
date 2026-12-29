"""The X-ray light of quasars, which their spectrum above 54.4 eV must lead to.

Nobody sees quasars between 54.4 eV and 0.2 keV, where the light lies that heats
helium, since gas absorbs it. Ultraviolet and X-ray telescopes see both ends.
Two sets of measurements give the X-ray end, as light at 2 keV per comoving
volume:

  X-ray counts    the luminosity function at 2-10 keV of Ueda et al. 2014
                  (arXiv:1402.1836) with the share of each kind of absorption.
                  Only those with little gas in front of them count here, since
                  the others let no light above 54.4 eV out
  ultraviolet     the luminosity function of Kulkarni, Worseck & Hennawi 2019
                  (arXiv:1807.09774) with the relation of Lusso & Risaliti 2016
                  (arXiv:1602.01090) between the light at 2500 A and at 2 keV

LIGHT is the result, over the light at 912 A of the counts that the fits scale.
validation/helium_end_check.py runs it.
"""
import math

import numpy as np

E_X = 2000.0                       # eV at which the X-ray light is quoted
ERG_PER_EV, PLANCK = 1.602176634e-12, 6.62607015e-27
HZ_PER_KEV = 1e3 * ERG_PER_EV / PLANCK
Z = (2.0, 2.5, 3.0, 3.5, 4.0, 5.0)
LIGHT = (-3.65, 0.2)               # log10 of the light at 2 keV over that at 912 A, and its error

# -- X-ray counts (Ueda et al. 2014) --------------------------------------------------
# Table 4, 2-10 keV: A [1e-6 / Mpc^3], log L*, gamma_1, gamma_2, p1*, beta_1, z_c1*, log L_a1, alpha_1,
# and the fixed p2, p3, z_c2*, log L_a2, alpha_2 of their Sect. 6 (h = 0.7).
XLF = dict(A=2.91e-6, L=43.97, g1=0.96, g2=2.71, p1=4.78, b1=0.84, z1=1.86, L1=44.61, a1=0.29,
           p2=-1.5, p3=-6.2, z2=3.0, L2=44.0, a2=-0.1)
PHOTON_INDEX = 1.94                # of those with little absorption, their Table 3
EPSILON = 1.7                      # of the shares of absorption, their Table 2


def xray_function(log_l, z):
    """AGN per Mpc^3 and dex of 2-10 keV luminosity."""
    c = XLF
    p1 = c["p1"] + c["b1"] * (log_l - 44.0)
    z1 = c["z1"] * 10.0 ** (c["a1"] * min(log_l - c["L1"], 0.0))
    z2 = c["z2"] * 10.0 ** (c["a2"] * min(log_l - c["L2"], 0.0))
    e = (1.0 + min(z, z1)) ** p1
    if z > z1:
        e *= ((1.0 + min(z, z2)) / (1.0 + z1)) ** c["p2"]
    if z > z2:
        e *= ((1.0 + z) / (1.0 + z2)) ** c["p3"]
    x = 10.0 ** (log_l - c["L"])
    return c["A"] / (x ** c["g1"] + x ** c["g2"]) * e


def unabsorbed(log_l, z):
    """Share of the AGN with less than 1e22 hydrogen atoms per cm^2 in front of them,
    among those that hide less than all X-rays (their Eqs. 3-6)."""
    top = 0.43 * (1.0 + min(z, 2.0)) ** 0.48
    psi = min(0.84, max(top - 0.24 * (log_l - 43.75), 0.2))
    return 1.0 - psi


def from_xray_counts(z, low=41.0, high=47.0):
    """erg/s/Hz/Mpc^3 at 2 keV: of all AGN with the absorption taken off, and of those
    with little."""
    lx = np.linspace(low, high, 601)
    light = np.array([xray_function(v, z) for v in lx]) * 10.0 ** lx
    clear = np.array([unabsorbed(v, z) for v in lx])
    g = 2.0 - PHOTON_INDEX
    per_kev = (E_X / 1e3) ** (1.0 - PHOTON_INDEX) * g / (10.0 ** g - 2.0 ** g)     # of the light at 2-10 keV
    f = per_kev / HZ_PER_KEV
    return float(np.trapezoid(light, lx)) * f, float(np.trapezoid(light * clear, lx)) * f


# -- ultraviolet counts (Kulkarni et al. 2019) and the relation of the two lights ---------
# Table 3: Chebyshev series in 1 + z for log10 phi*, M*, alpha; and beta, a series in model 3
# and in models 1 and 2 the five numbers of their Eq. 9.
UVLF = {1: ((-7.798, 1.128, -0.120), (-17.163, -5.512, 0.593, -0.024), (-3.223, -0.258), (-2.312, 0.559, 3.773, 141.884, -0.171)),
        2: ((-7.432, 0.953, -0.112), (-15.412, -6.869, 0.778, -0.032), (-2.959, -0.351), (-2.264, 0.530, 2.379, 12.527, -0.229)),
        3: ((-6.942, 0.629, -0.086), (-15.038, -7.046, 0.772, -0.030), (-2.888, -0.383), (-1.602, -0.082))}
RELATION = (0.618, 7.570, 0.24)    # log L(2 keV) = 0.618 log L(2500 A) + 7.570, and its scatter in dex
UV_SLOPE = 0.61                    # f_nu ~ nu^-0.61 between 912 and 2500 A (Lusso et al. 2015)


def uv_function(M, z, model):
    """Quasars per Mpc^3 and magnitude at 1450 A."""
    phi, bright, a, b = UVLF[model]
    x, series = 1.0 + z, np.polynomial.chebyshev.chebval
    if model < 3:
        t = math.log10(x / (1.0 + b[2]))
        beta = b[0] + b[1] / (10.0 ** (b[3] * t) + 10.0 ** (b[4] * t))
    else:
        beta = series(x, b)
    d = M - series(x, bright)
    return 10.0 ** series(x, phi) / (10.0 ** (0.4 * (series(x, a) + 1.0) * d) + 10.0 ** (0.4 * (beta + 1.0) * d))


def from_uv_counts(z, model, faint=-21.0):
    """erg/s/Hz/Mpc^3 at 912 A and at 2 keV."""
    M = np.linspace(-32.0, faint, 1101)
    n, L = uv_function(M, z, model), 10.0 ** (-0.4 * (M - 51.595))
    g, b, s = RELATION
    x = 10.0 ** (g * np.log10(L * (2500.0 / 1450.0) ** UV_SLOPE) + b) * math.exp(0.5 * (s * math.log(10.0)) ** 2)
    return float(np.trapezoid(n * L * (912.0 / 1450.0) ** UV_SLOPE, M)), float(np.trapezoid(n * x, M))


def record(counted):
    """Both ends for each of Z, beside the light at 912 A that the fits scale, counted(z)."""
    rows = []
    for z in Z:
        every, clear = from_xray_counts(z)
        uv = {str(m): from_uv_counts(z, m) for m in UVLF}
        rows.append(dict(z=z, counted_912=counted(z), xray_all=every, xray_unabsorbed=clear,
                         uv={m: dict(at_912=a, at_2kev=x) for m, (a, x) in uv.items()},
                         log10_ratio=[math.log10(v / counted(z)) for v in (clear, *(uv[m][1] for m in uv))]))
    first = [r["log10_ratio"][0] for r in rows]
    every = [v for r in rows if r["z"] <= 4.0 for v in r["log10_ratio"]]
    return dict(rows=rows, used=LIGHT, from_xray_counts=float(np.mean(first)), spread=float(np.std(every)),
                lowest=min(every), highest=max(every))
