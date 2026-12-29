"""Do thin and thick gas clouds change separately, and what is left of the
hydrogen rate problem then?

rate_shape_check fits one factor 10^d ((1+z)/4.5)^s on all absorbers. It meets
DESI's paths, but then the counted Lyman-limit systems (optical depth above 2
at 912 A) grow far too slowly with redshift, and the model stays a third below
the H I rates of Becker & Bolton 2013 (BB13). This check does two things.

CLOUDS. Thin and thick absorbers get a factor each (uv_background,
absorber_evolution of four numbers; the change-over is between 10^17 and 10^18
cm^-2). They are fitted to

  paths    the 17 DESI paths of Gao et al. 2025, as in rate_shape_check;
  counts   Lyman-limit systems per unit redshift: O'Meara et al. 2013 with
           Ribaudo et al. 2011, Fumagalli et al. 2013, Prochaska et al. 2010
           (six bins, one common shift for the 10-20% systematic error they
           quote) and Crighton et al. 2019;
  thin     the opacity of thin absorbers at z = 2.3-2.4 that two teams count
           line by line: Rudie et al. 2013 and Kim et al. 2013.

RATES. BB13 turn a mean Lyman-alpha optical depth into Gamma_HI for a gas
temperature. Both inputs can be replaced with their own scaling relations
(their Appendix A):

  optical depth   DESI's (Turner et al. 2024, Table 3) instead of Becker et
                  al. 2013, at z < 4.2 where DESI measures it;
  temperature     T0 and gamma of this model's gas instead of Becker et al.
                  2011 with gamma = 1.4, for its two bounding histories (gas
                  ionized by the first sources, or as the volume finishes).
                  The gas depends on the fit and the fit on the rates, so the
                  two are repeated until the rates stop moving.

BB13's covariance is taken apart into optical depth, temperature and cosmology
(their Table 1 gives each part's size) so that the optical depth's part can be
replaced with DESI's. The published temperature error stays in every fit: a
one-parcel gas history is no better known than that.

All other data are those of rate_shape_check. Not fitted, and compared: the
numbers of lines at 10^14-10^17 cm^-2 (Kim et al. 2021), the column density
distributions at z = 2.3-2.4, systems with an optical depth above 0.5 and 1,
Crighton et al.'s fit, and everything rate_shape_check compares. A third set of
Lyman-alpha optical depths (Gaikwad et al. 2021, Keck) tests the other two.

    python -m validation.gas_cloud_check [--workers N] [--cache FILE]

Needs numpy, scipy and camb. Writes runs/gas_cloud_check.json. Delete the
cache file after any change to the solvers or the data.
"""
import argparse
import math
import os
from pathlib import Path
import platform
import time

import numpy as np

from immortalis.igm import thermal_state
from immortalis.recombination import Recombination
from immortalis.uv_background import (EVOLUTION_PIVOT, SOLVER_VERSION, THIN_THICK, E_HI,
                                      absorber_distribution, cross_section, from_sources)
from . import helium_fit_check as hf
from . import quasar_light_check as ql
from . import rate_shape_check as rs
from . import source_fit_check as sf
from .qualification import read, write
from .recombination_check import bbn_helium
from .uv_background_check import BB13_GAMMA, REF_COSMOLOGY

NAMES = rs.NAMES + ("thick_dex", "thick_slope")
BOUNDS = (rs.BOUNDS[0] + [-0.7, -6.0], rs.BOUNDS[1] + [0.7, 6.0])
X_SCALE = rs.X_SCALE + (0.03, 0.4)
STEPS = rs.STEPS + (0.02, 0.2)
SPACE = (NAMES, BOUNDS, X_SCALE, STEPS)
I_HE, I_DEX, I_SLOPE, I_CURVE = rs.I_HE, rs.I_DEX, rs.I_SLOPE, rs.I_CURVE
I_TDEX, I_TSLOPE = (NAMES.index(n) for n in ("thick_dex", "thick_slope"))
ONE = {I_TDEX: 0.0, I_TSLOPE: 0.0}      # not used when one factor serves all absorbers
P19 = {**rs.P19, **ONE}
NOT_DATA = rs.NOT_DATA + ("SDSS_common_shift",)

# Lyman-limit systems with an optical depth above 2 per unit redshift, as
# (z, l, +, -, survey). z is the middle of the bin, or the median redshift.
# O'Meara et al. 2013 (arXiv:1204.3093), Table 5, combined with Ribaudo et al.
# 2011; Fumagalli et al. 2013 (arXiv:1308.1101), Sect. 5.2, the quasars not
# selected by color; Prochaska et al. 2010 (arXiv:0912.0292), Table 4;
# Crighton et al. 2019, Table 4 (corrected for blending).
COUNTS = (
    (2.21, 0.92, 0.18, 0.18, "HST"), (2.80, 1.21, 0.28, 0.28, "MagE"),
    (3.35, 1.31, 0.43, 0.60, "SDSS"), (3.47, 2.17, 0.40, 0.49, "SDSS"),
    (3.58, 1.59, 0.23, 0.27, "SDSS"), (3.74, 2.05, 0.27, 0.31, "SDSS"),
    (3.97, 2.89, 0.52, 0.63, "SDSS"), (4.23, 3.22, 0.68, 0.84, "SDSS"),
) + tuple((0.5 * (lo + hi), v, a, b, "GMOS") for lo, hi, v, a, b in rs.CRIGHTON2019["rows"])
SDSS_SYSTEMATIC = 0.15             # Prochaska et al. 2010, Sect. 7.6: 10-20%
# Not fitted: the same table of O'Meara et al. (WFC3, z = 2.0-2.6) above lower
# optical depths, and the Hubble counts below the redshifts used here (Ribaudo
# et al. 2011, arXiv:1105.0659, Table 7, and O'Meara et al., Table 5, at 1.77).
OMEARA_DEPTHS = ((2.22, 0.5, 1.97, 0.36, 0.44), (2.19, 1.0, 1.51, 0.30, 0.37),
                 (2.20, 2.0, 0.96, 0.23, 0.29))
LOW_COUNTS = ((0.895, 0.37, 0.10, 0.10), (1.157, 0.52, 0.14, 0.14), (1.77, 0.69, 0.15, 0.15))

# Thin absorbers. Rudie et al. 2013 (arXiv:1304.6719), Table 4 and Sect. 5: the
# opacity at 912 A of absorbers with 10^13.5-10^17.2 cm^-2 at z = 2.37 per
# proper Mpc (h = 0.7, Omega_m = 0.3), with a bootstrap error.
RUDIE2013 = dict(z=2.37, log_n=(13.5, 17.2), kappa=0.0039, sigma=0.0005)
# log10 f(N, X) from Prochaska et al. 2014 (arXiv:1310.0052), Table 1, as
# (log N_lo, log N_hi, value, +, -): Rudie et al. at z = 2.37 and Kim et al.
# 2013 at z = 2.30. The two disagree bin by bin (their Sect. 2).
RUDIE_F = ((14.50, 14.73, -13.74, 0.04, 0.04), (14.73, 15.00, -14.20, 0.05, 0.05),
           (15.00, 15.28, -14.75, 0.06, 0.07), (15.28, 15.60, -15.19, 0.07, 0.08),
           (15.60, 15.94, -15.66, 0.08, 0.09), (15.94, 16.32, -16.25, 0.09, 0.12),
           (16.32, 16.73, -16.91, 0.11, 0.16), (16.73, 17.20, -17.37, 0.11, 0.15))
KIM_F = ((14.50, 14.75, -13.78, 0.05, 0.04), (14.75, 15.06, -14.29, 0.07, 0.06),
         (15.06, 15.50, -14.93, 0.06, 0.05), (15.50, 16.00, -15.97, 0.12, 0.10),
         (16.00, 16.50, -16.67, 0.17, 0.12), (16.50, 17.00, -17.22, 0.18, 0.12),
         (17.00, 17.50, -17.90, 0.23, 0.15))
Z_RUDIE, Z_KIM = 2.37, 2.30
KIM_RANGE = (15.06, 17.50)         # the bins that carry its opacity
# Kim et al. 2021 (arXiv:2012.05861), Table 7, Lyman-series fit: log10 (1+z)
# and log10 dn/dz at 10^14-10^17 cm^-2 with Poisson and bootstrap errors, and
# the index of (1+z) at z > 1.5 (Table 8).
KIM2021 = dict(log_n=(14.0, 17.0), rows=((0.494, 1.70, 0.03, 0.04), (0.546, 2.00, 0.03, 0.03),
                                         (0.600, 2.13, 0.03, 0.03), (0.641, 2.21, 0.04, 0.04)),
               index=3.33, sigma_index=0.64)

# Becker & Bolton 2013, Fig. A1: how Gamma_HI scales with the optical depth,
# with the temperature T at the overdensity where Becker et al. 2011 measure it
# (powers), and with gamma at that T fixed (exp(x gamma)). Read from the
# curves in the paper's PDF, whose axes fix them to 0.002; Table 1's rates for
# gamma +- 0.2 follow from the last column to 0.002 dex.
SCALING = (
    (1.998, -1.464, -0.570, 0.782), (2.173, -1.534, -0.557, 0.878),
    (2.355, -1.571, -0.544, 0.974), (2.553, -1.616, -0.540, 1.005),
    (2.760, -1.650, -0.537, 0.998), (2.976, -1.661, -0.539, 0.976),
    (3.211, -1.667, -0.547, 0.954), (3.457, -1.674, -0.552, 0.914),
    (3.713, -1.686, -0.558, 0.869), (3.991, -1.697, -0.562, 0.818),
    (4.282, -1.724, -0.567, 0.770), (4.586, -1.739, -0.571, 0.735),
    (4.915, -1.776, -0.574, 0.730))
# Their Table 1: the parts of the error of log10 Gamma_HI.
BB13_PARTS = dict(tau=(0.040, 0.026, 0.018, 0.013, 0.012, 0.015, 0.026),
                  temperature=(0.016, 0.017, 0.021, 0.028, 0.035, 0.043, 0.056),
                  cosmology=(0.019, 0.019, 0.020, 0.021, 0.022, 0.023, 0.024))
# Becker et al. 2011 (arXiv:1008.2622), Table 3: mean redshift, overdensity,
# temperature there [K] and its 2 sigma error. BB13 add 2000 K.
BECKER2011 = ((2.05, 5.69, 28670, 2200), (2.40, 4.39, 25430, 1320), (2.79, 3.35, 22630, 960),
              (3.16, 2.62, 18460, 1180), (3.60, 2.02, 13870, 960), (3.98, 1.64, 11160, 1000),
              (4.37, 1.40, 9330, 1040), (4.81, 1.23, 8930, 2020))
T_SYSTEMATIC = 2000.0
# Becker et al. 2013 (arXiv:1208.2584), Table 2: mean transmission from z =
# 2.15 in steps of 0.1, whose optical depths BB13 average over these bins.
BECKER2013_F = (0.8806, 0.8590, 0.8304, 0.7968, 0.7810, 0.7545, 0.7371, 0.7167, 0.6966, 0.6670,
                0.6385, 0.6031, 0.5762, 0.5548, 0.5325, 0.4992, 0.4723, 0.4470, 0.4255, 0.4030,
                0.3744, 0.3593, 0.3441, 0.3216, 0.3009, 0.2881, 0.2419, 0.2225)
BINS = tuple(tuple(round(c - 0.15 + 0.1 * i, 2) for i in range(4))
             for c in (2.4, 2.8, 3.2, 3.6, 4.0, 4.4)) + ((4.65, 4.75, 4.85),)
# Turner et al. 2024 (arXiv:2405.06743), Table 3, final values from z = 2.05 in
# steps of 0.1: optical depth without metals and thick absorbers, statistical
# and total error. The correction for metals dominates the total.
TURNER2024 = (
    (0.147, 0.001, 0.012), (0.158, 0.001, 0.012), (0.179, 0.001, 0.015), (0.200, 0.001, 0.016),
    (0.226, 0.001, 0.016), (0.235, 0.001, 0.018), (0.268, 0.002, 0.019), (0.292, 0.002, 0.020),
    (0.316, 0.003, 0.021), (0.342, 0.003, 0.022), (0.373, 0.003, 0.023), (0.410, 0.003, 0.023),
    (0.455, 0.004, 0.022), (0.498, 0.005, 0.025), (0.527, 0.006, 0.030), (0.579, 0.007, 0.032),
    (0.638, 0.008, 0.031), (0.694, 0.009, 0.032), (0.770, 0.010, 0.033), (0.830, 0.016, 0.034),
    (0.854, 0.019, 0.036), (0.928, 0.023, 0.039))
# Gaikwad et al. 2021 (arXiv:2009.00016), Table 1: mean transmission of 103
# Keck spectra of high resolution, without metal lines and damped absorbers.
# The errors include the placement of the continuum. Not used in any fit.
GAIKWAD2021_F = (
    (2.0, 0.8690, 0.0214), (2.2, 0.8261, 0.0206), (2.4, 0.7919, 0.0210), (2.6, 0.7665, 0.0216),
    (2.8, 0.7398, 0.0212), (3.0, 0.7105, 0.0213), (3.2, 0.6731, 0.0223), (3.4, 0.5927, 0.0247),
    (3.6, 0.5320, 0.0280), (3.8, 0.4695, 0.0278))
_LN10 = math.log(10.0)
_C_KM = 299792.458


# -- clouds -------------------------------------------------------------------
def _dx_dz(z):
    """Absorption distance per unit redshift for REF_COSMOLOGY."""
    om = REF_COSMOLOGY["omega_m"]
    return (1.0 + z) ** 2 / math.sqrt(om * (1.0 + z) ** 3 + 1.0 - om)


def _integral(dist, z, lo, hi, weight=None, n=201):
    """int dN f(N, z) weight(N) over log10 N from lo to hi (Simpson)."""
    x = np.linspace(lo, hi, n)
    N = 10.0 ** x
    y = np.array([10.0 ** dist.log_f(v, z) for v in x]) * N * _LN10
    return float((x[1] - x[0]) * rs._simpson(n) @ (y if weight is None else y * weight(N)))


def lines(dist, z, lo, hi):
    """Absorbers per unit redshift between two log10 N_HI."""
    return _integral(dist, z, lo, hi)


def opacity(dist, z, lo, hi):
    """Effective optical depth at 912 A per unit redshift of absorbers between
    two log10 N_HI."""
    s = cross_section("HI", E_HI)
    return _integral(dist, z, lo, hi, lambda N: -np.expm1(-N * s))


def opacity_per_mpc(dist, z, lo, hi):
    """The same per proper Mpc in REF_COSMOLOGY."""
    om = REF_COSMOLOGY["omega_m"]
    e = math.sqrt(om * (1.0 + z) ** 3 + 1.0 - om)
    return opacity(dist, z, lo, hi) * 100.0 * REF_COSMOLOGY["h"] * e * (1.0 + z) / _C_KM


def counted_opacity(rows, lo, hi):
    """Opacity per unit absorption distance, and its error, of a measured
    f(N, X): each bin's f dN times the mean of 1 - exp(-N sigma) over the bin
    for f ~ N^-1.5. The bins' errors are independent."""
    s = cross_section("HI", E_HI)
    total, var = 0.0, 0.0
    for a, b, f, up, down in rows:
        if a < lo - 1e-9 or b > hi + 1e-9:
            continue
        N = 10.0 ** np.linspace(a, b, 41)
        w = rs._simpson(41) * N ** -0.5
        part = 10.0 ** f * (10.0 ** b - 10.0 ** a) * float(w @ -np.expm1(-N * s) / w.sum())
        total += part
        var += (part * 0.5 * (10.0 ** up - 10.0 ** -down)) ** 2
    return total, math.sqrt(var)


KIM_OPACITY = counted_opacity(KIM_F, *KIM_RANGE)


def cloud_pulls(dist, counts=COUNTS):
    """Pulls of the counts, the shift common to the SDSS ones, and the thin
    absorbers' opacity."""
    model = [rs.lyman_limit_systems(dist, r[0]) for r in counts]

    def pulls(s):
        out = []
        for (z, v, a, b, who), m in zip(counts, model):
            f = 1.0 + SDSS_SYSTEMATIC * s if who == "SDSS" else 1.0
            out.append((m - v * f) / ((a if m > v * f else b) * f))
        return out
    # chi2 has one minimum in s but a kink where a pull changes sign
    lo, hi, g = -4.0, 4.0, 0.5 * (math.sqrt(5.0) - 1.0)

    def chi2(s):
        return s * s + sum(v * v for v in pulls(s))
    a, b = hi - g * (hi - lo), lo + g * (hi - lo)
    fa, fb = chi2(a), chi2(b)
    for _ in range(60):
        if fa < fb:
            hi, b, fb = b, a, fa
            a = hi - g * (hi - lo)
            fa = chi2(a)
        else:
            lo, a, fa = a, b, fb
            b = lo + g * (hi - lo)
            fb = chi2(b)
    s = 0.5 * (lo + hi)
    r = RUDIE2013
    thin = [(opacity_per_mpc(dist, r["z"], *r["log_n"]) - r["kappa"]) / r["sigma"],
            (opacity(dist, Z_KIM, *KIM_RANGE) / _dx_dz(Z_KIM) - KIM_OPACITY[0]) / KIM_OPACITY[1]]
    return pulls(s), s, thin, model


# -- Becker & Bolton's rates from other optical depths or temperatures --------
def _scale(z, column):
    return np.interp(z, [r[0] for r in SCALING], [r[column] for r in SCALING])


def temperature_shift(gas):
    """Change of log10 Gamma_HI at the seven redshifts for gas with (T0, gamma)
    at the redshifts of BECKER2011 instead of their temperatures and gamma =
    1.4. The temperature is compared at the overdensity they measure it at."""
    z = [r[0] for r in BECKER2011]
    t = [math.log10(T0 * d ** (g - 1.0) / T) for (_, d, T, _), (T0, g) in zip(BECKER2011, gas)]
    g = [row[1] for row in gas]
    return [float(np.mean([_scale(v, 2) * np.interp(v, z, t)
                           + _scale(v, 3) * (np.interp(v, z, g) - 1.4) / _LN10 for v in b]))
            for b in BINS]


def _tau2013(z):
    return -math.log(BECKER2013_F[round((z - 2.15) / 0.1)])


def _tau2024(z):
    return TURNER2024[round((z - 2.05) / 0.1)]


def in_desi(b):
    return b[-1] < 2.05 + 0.1 * len(TURNER2024)


def optical_depth_shift():
    """Change of log10 Gamma_HI for DESI's optical depths where they exist."""
    return [float(np.mean([_scale(v, 1) * math.log10(_tau2024(v)[0] / _tau2013(v)) for v in b]))
            if in_desi(b) else 0.0 for b in BINS]


def third_optical_depth():
    """Gaikwad et al. 2021's Keck optical depths beside the two sets that lead
    to different rates, interpolated in log tau, where all three exist. chi2
    uses the Keck errors only, as if they were independent."""
    sets = dict(
        becker2013=([2.15 + 0.1 * i for i in range(len(BECKER2013_F))],
                    [math.log(-math.log(f)) for f in BECKER2013_F]),
        turner2024=([2.05 + 0.1 * i for i in range(len(TURNER2024))],
                    [math.log(r[0]) for r in TURNER2024]))
    rows = []
    for z, f, e in GAIKWAD2021_F:
        if z < 2.15:
            continue
        row = dict(z=z, tau=-math.log(f), sigma=e / f)
        for name, (zs, lt) in sets.items():
            row[name] = math.exp(float(np.interp(z, zs, lt)))
        rows.append(row)
    return dict(rows=rows, n=len(rows),
                chi2={k: sum(((r["tau"] - r[k]) / r["sigma"]) ** 2 for r in rows) for k in sets})


def temperature_covariance():
    """The part of BB13's covariance from Becker et al.'s temperatures: their
    independent errors, interpolated and averaged as BB13 do."""
    z = np.array([r[0] for r in BECKER2011])
    rel = np.array([math.hypot(0.5 * r[3], T_SYSTEMATIC) / r[2] for r in BECKER2011])
    W = np.zeros((len(BINS), len(z)))
    for i, b in enumerate(BINS):
        for v in b:
            share = np.array([np.interp(v, z, e) for e in np.eye(len(z))])
            W[i] += _scale(v, 2) * share * rel / _LN10 / len(b)
    return W @ W.T


def _published_covariance():
    c = np.zeros((7, 7))
    for i, row in enumerate(ql.BB13_COVARIANCE_100):
        for j, v in enumerate(row, start=i):
            c[i, j] = c[j, i] = 0.01 * v
    return c


def optical_depth_covariance():
    """What is left of BB13's covariance for the optical depth."""
    cosmo = np.array(BB13_PARTS["cosmology"])
    return _published_covariance() - temperature_covariance() - np.outer(cosmo, cosmo)


def rate_covariance(tau="becker2013"):
    """BB13's covariance, or the same with the optical depth's part replaced by
    DESI's: errors of the metal correction shared by all bins, the statistical
    ones independent."""
    c = _published_covariance()
    if tau == "desi":
        old = optical_depth_covariance()
        use = np.array([in_desi(b) for b in BINS])
        shared, own = np.zeros(7), np.zeros(7)
        for i, b in enumerate(BINS):
            if use[i]:
                row = [(_scale(v, 1) / _LN10, *_tau2024(v)) for v in b]
                shared[i] = np.mean([k * math.sqrt(t * t - s * s) / x for k, x, s, t in row])
                own[i] = math.sqrt(sum((k * s / x) ** 2 for k, x, s, t in row)) / len(row)
        c = c - np.where(np.logical_or.outer(use, use), old, 0.0)
        c = c + np.outer(shared, shared) + np.diag(own ** 2)
    return c


def rate_pulls(tau="becker2013", shift=None):
    """A function like quasar_light_check.bb13_pulls for rates rederived with
    another optical depth and a temperature shift."""
    move = np.array(optical_depth_shift() if tau == "desi" else [0.0] * 7)
    if shift is not None:
        move = move + np.asarray(shift, dtype=float)
    W = np.linalg.inv(np.linalg.cholesky(rate_covariance(tau)))

    def pulls(diff):
        d = W @ (np.asarray(diff, dtype=float) - move)
        best = None
        for side, sign in (("plus", 1.0), ("minus", -1.0)):
            k = W @ np.asarray(ql.BB13_SYSTEMATIC[side])
            s = float(k @ d / (1.0 + k @ k))
            s = max(s, 0.0) if sign > 0 else min(s, 0.0)
            r = d - s * k
            chi2 = float(r @ r) + s * s
            if best is None or chi2 < best[0]:
                best = (chi2, [float(v) for v in r], s)
        return best[1], best[2]
    return pulls


# -- model and pulls ----------------------------------------------------------
def residuals(base, Y, p, x, *, one_factor=False, ramp=None, tau="becker2013", shift=None,
              counts=True, thin=True, absorbers="puchwein2019", clouds=None, late=None, **kw):
    """Pulls by data set. one_factor uses the thin pair for all absorbers;
    ramp moves the range between thin and thick; clouds replaces the absorber
    evolution that x gives."""
    x = tuple(map(float, x))
    v = x[:len(rs.NAMES)] if one_factor else x + tuple(ramp or ())
    if tau != "becker2013" or shift is not None:
        kw["rates"] = rate_pulls(tau, shift)
    clouds = rs.evolution(v) if clouds is None else clouds
    out = rs.residuals(base, Y, p, v, absorbers=absorbers, clouds=clouds, late=late, **kw)
    n, s, t, _ = cloud_pulls(absorber_distribution(absorbers, evolution=clouds, late=late))
    if counts:
        out["LLS_counts"], out["SDSS_common_shift"] = n, [s]
    if thin:
        out["thin_opacity"] = t
    return out


def _task(task):
    parameter_set, Y, x0, fixed, kw = task
    base, p = sf._context(parameter_set)
    return hf.fit(base, Y, p, x0, fixed=fixed, run=residuals, not_data=NOT_DATA, space=SPACE, **kw)


def xs(f):
    return tuple(f["x"][n] for n in NAMES)


HISTORIES = ("first", "overlap")


def gas_at(base, Y, rec, x, quasars, history, clouds=rs.evolution, late=None, uv=None):
    """(T0, gamma) at the redshifts of BECKER2011 in the model at x, for gas
    ionized by the first sources or as the volume finishes. clouds gives the
    absorber evolution at x, late is the solver's absorber_late and uv holds
    more of its options."""
    both = dict(uv or {}, helium_fraction=Y, absorber_evolution=clouds(x), absorber_late=late,
                resolution=sf.FIT_RESOLUTION)
    src = rs.sources(base, x, quasars).replace(**(both.pop("spectrum", None) or {}))
    kw = dict(island_radius_cmpc=10.0 ** x[3])
    if not both.get("count_helium"):
        kw["helium_island_radius_cmpc"] = 10.0 ** x[I_HE]
    if history != "first" and both.pop("count_photons", False):
        # the date of the counted photons for the gas ionized as the volume is
        both["reionization"] = from_sources(src, **both, **kw, count_photons=True).reionization
        for k in ("island_shrink", "island_history", "count_helium", "helium_paths", "helium_split_ev"):
            both.pop(k, None)                                      # they need the photons counted
    u = from_sources(src, **both, **(kw if history == "first" else {}))
    rows = thermal_state(base.bg, redshifts=[r[0] for r in BECKER2011], helium_fraction=Y,
                         recombination=rec, uvb=u.uvb_table())["rows"]
    return [(r["T0"], r["gamma"]) for r in rows]


def _own_gas(task, run=residuals, space=SPACE, clouds=rs.evolution):
    """The fit and the gas repeated until the rates move by less than TOLERANCE.
    run, space and clouds are for checks with other parameters."""
    parameter_set, Y, x0, fixed, kw = task
    kw = dict(kw)
    history = kw.pop("history")
    base, p = sf._context(parameter_set)
    rec = Recombination(base.bg, helium_fraction=Y)
    quasars = kw["quasars"]
    x, steps = tuple(x0), []
    shift = temperature_shift(gas_at(base, Y, rec, x, quasars, history, clouds))
    for _ in range(MAX_ROUNDS):
        f = hf.fit(base, Y, p, x, fixed=fixed, run=run, not_data=NOT_DATA, space=space,
                   shift=shift, **kw)
        x = tuple(f["x"][n] for n in space[0])
        gas = gas_at(base, Y, rec, x, quasars, history, clouds)
        new = temperature_shift(gas)
        steps.append(max(abs(a - b) for a, b in zip(new, shift)))
        if steps[-1] < TOLERANCE:
            break
        shift = new
    return dict(fit=f, shift=shift, gas=[dict(z=r[0], T0=t, gamma=g)
                                         for r, (t, g) in zip(BECKER2011, gas)],
                rounds=len(steps), last_move=steps[-1])


TOLERANCE, MAX_ROUNDS = 0.004, 5


# -- comparisons --------------------------------------------------------------
def cloud_record(dist, z_table=(2.4, 3.0, 3.5, 4.0, 4.5, 5.0)):
    """Every count of absorbers beside the model, fitted or not."""
    n, s, thin, model = cloud_pulls(dist)
    fitted = [dict(z=z, value=v, plus=a, minus=b, survey=who, model=m, pull=p)
              for (z, v, a, b, who), m, p in zip(COUNTS, model, n)]
    c = rs.CRIGHTON2019
    at3 = rs.lyman_limit_systems(dist, 3.0)
    lo, hi = (rs.lyman_limit_systems(dist, z) for z in (2.5, 5.0))

    def row(z, v, a, b, m):
        return dict(z=z, value=v, plus=a, minus=b, model=m, pull=sf._pull(m, v, a, b))

    def distribution(rows, z):
        out = []
        for a, b, f, up, down in rows:
            m = math.log10(lines(dist, z, a, b) / (10.0 ** b - 10.0 ** a) / _dx_dz(z))
            out.append(dict(log_n=(a, b), value=f, plus=up, minus=down, model=m,
                            pull=sf._pull(m, f, up, down)))
        return dict(z=z, rows=out)
    k = KIM2021
    kim = []
    for lz, v, e1, e2 in k["rows"]:
        z = 10.0 ** lz - 1.0
        kim.append(dict(z=z, value=10.0 ** v, model=lines(dist, z, *k["log_n"]),
                        pull=(math.log10(lines(dist, z, *k["log_n"])) - v) / math.hypot(e1, e2)))
    limit = math.log10(1.0 / cross_section("HI", E_HI))
    shares, factors = {}, {}
    for z in z_table:
        t, all_ = (opacity(dist, z, dist.log_lo, top) for top in (limit, dist.log_hi))
        shares[f"{z:g}"] = t / all_
        factors[f"{z:g}"] = {name: 10.0 ** dist.log_factor(z, ln)
                             for name, ln in (("thin", THIN_THICK[0]), ("thick", 19.0))}
    return dict(
        counts=dict(rows=fitted, common_shift=s, chi2=sum(p * p for p in n) + s * s, n=len(n)),
        crighton_fit=dict(at_z3=at3, measured_at_z3=c["at_z3"], sigma_at_z3=c["sigma_at_z3"],
                          index=math.log(hi / lo) / math.log(6.0 / 3.5),
                          measured_index=c["index"], sigma_index=c["sigma_index"]),
        thin=dict(rudie2013=dict(RUDIE2013, model=opacity_per_mpc(dist, RUDIE2013["z"],
                                                                  *RUDIE2013["log_n"]),
                                 pull=thin[0]),
                  kim2013=dict(z=Z_KIM, log_n=KIM_RANGE, value=KIM_OPACITY[0],
                               sigma=KIM_OPACITY[1], pull=thin[1],
                               model=opacity(dist, Z_KIM, *KIM_RANGE) / _dx_dz(Z_KIM))),
        lower_depths=[dict(row(z, v, a, b, rs.lyman_limit_systems(dist, z, depth)), depth=depth)
                      for z, depth, v, a, b in OMEARA_DEPTHS],
        low_redshift=[row(z, v, a, b, lines(dist, z, limit + math.log10(2.0), 21.55))
                      for z, v, a, b in LOW_COUNTS],
        distribution=dict(rudie2013=distribution(RUDIE_F, Z_RUDIE),
                          kim2013=distribution(KIM_F, Z_KIM)),
        lines_14_17=dict(rows=kim, measured_index=k["index"], sigma_index=k["sigma_index"],
                         index=math.log(kim[-1]["model"] / kim[0]["model"])
                         / math.log((1.0 + kim[-1]["z"]) / (1.0 + kim[0]["z"]))),
        thin_share_of_opacity=shares, factor_on_published=factors)


def rate_record(u, shifts):
    """The model's H I rates beside BB13's as published, with DESI's optical
    depths, and with the gas of `shifts` ({history: seven shifts}) on top."""
    ratio = [math.log10(u.rates(z)["Gamma_HI"] / 1e-12) - lg for z, lg, _, _ in BB13_GAMMA]
    desi = optical_depth_shift()

    def case(tau, shift):
        r, s = rate_pulls(tau, shift)(ratio)
        move = [(a if tau == "desi" else 0.0) + b for a, b in zip(desi, shift or [0.0] * 7)]
        return dict(log10_measured=[lg + m for (_, lg, _, _), m in zip(BB13_GAMMA, move)],
                    model_over_measured=[10.0 ** (q - m) for q, m in zip(ratio, move)],
                    whitened_pulls=r, common_shift=s, chi2=sum(v * v for v in r) + s * s, n=len(r))
    out = dict(z=[row[0] for row in BB13_GAMMA], optical_depth_shift=desi, temperature_shift=shifts,
               published=case("becker2013", None), desi=case("desi", None))
    for name, shift in shifts.items():
        out[f"becker2013, {name} gas"] = case("becker2013", shift)
        out[f"desi, {name} gas"] = case("desi", shift)
    # DESI's values with Becker et al.'s errors: how much the errors alone do
    r, s = rate_pulls("becker2013", desi)(ratio)
    out["desi_values_published_errors"] = sum(v * v for v in r) + s * s
    return out


def full(parameter_set, Y, x, label, quasars, names=NAMES, clouds=rs.evolution, late=None, uv=None):
    """Every comparison of rate_shape_check at full resolution, and the new ones."""
    base, p = sf._context(parameter_set)
    out = rs.full(parameter_set, Y, x, label, quasars, clouds(x), late, uv)
    out["x"] = dict(zip(names, map(float, x)))
    rec = Recombination(base.bg, helium_fraction=Y)
    gas = {h: gas_at(base, Y, rec, x, quasars, h, clouds, late, uv) for h in HISTORIES}
    _, _, u = rs.background(base, Y, x, quasars, clouds=clouds(x), z_min=2.0, absorber_late=late,
                            **(uv or {}))
    out["clouds"] = cloud_record(u.abs)
    out["rates"] = rate_record(u, {h: temperature_shift(g) for h, g in gas.items()})
    out["gas_at_forest"] = {h: [dict(z=r[0], T0=t, gamma=g) for r, (t, g) in zip(BECKER2011, v)]
                            for h, v in gas.items()}
    return out


def _full(task):
    return full(*task)


# -- the check ----------------------------------------------------------------
PROFILED = rs.PROFILED + ("thick_dex", "thick_slope")


def _curvature(task, run=residuals, space=SPACE):
    """(J^T J)^-1 of the free parameters at a fit, with the steps of the search."""
    parameter_set, Y, x, fixed, kw = task
    base, p = sf._context(parameter_set)
    names, bounds, _, steps = space

    def pulls(v):
        return np.concatenate([np.asarray(r, dtype=float)
                               for r in run(base, Y, p, v, **kw).values()])
    free = [i for i in range(len(names)) if i not in fixed]
    f0, cols = pulls(x), []
    for i in free:
        up = list(x)
        up[i] += steps[i] if x[i] + steps[i] <= bounds[1][i] else -steps[i]
        cols.append((pulls(up) - f0) / (up[i] - x[i]))
    J = np.array(cols).T
    return free, np.linalg.inv(J.T @ J)


def profile_starts(x, free, cov, profiled=PROFILED, space=SPACE):
    """As rate_shape_check.profile_starts, for the parameters here."""
    names, bounds = space[:2]
    out = []
    for n in profiled:
        i = free.index(names.index(n))
        for k in rs.PROFILE_SIGMAS:
            v = np.array(x, dtype=float)
            v[free] += k * cov[:, i] / math.sqrt(cov[i, i])
            v = np.clip(v, bounds[0], bounds[1])
            out.append((n, float(v[names.index(n)]), tuple(map(float, v))))
    return out


def _run(task):
    """One fit, or the fit repeated with its own gas; a dictionary either way."""
    if "history" in task[4]:
        o = _own_gas(task)
        return dict(o.pop("fit"), own_gas=o)
    return _task(task)


def _short(f, fixed, kw):
    out = dict(hf._brief(f), **hf.physical(f))
    out["fixed"] = {NAMES[i]: v for i, v in fixed.items()}
    out["settings"] = {k: list(v) if isinstance(v, tuple) else v for k, v in kw.items()}
    if "own_gas" in f:
        out["own_gas"] = f["own_gas"]
    return out


def clouds_alone(factors, ramp=()):
    """The absorber data alone, with one or two factors: no radiation, so the
    paths, the counts and the thin opacity are all there is."""
    from scipy.optimize import least_squares
    x0, scale = [0.11, -0.9, 0.12, 0.0][:2 * factors], [0.03, 0.4] * factors

    def parts(v):
        d = absorber_distribution(evolution=tuple(map(float, v)) + tuple(ramp))
        r, s, _ = rs.desi_pulls(d)
        n, t, thin, _ = cloud_pulls(d)
        return dict(paths=r + [s], counts=n + [t], thin=thin)
    o = least_squares(lambda v: np.concatenate(list(parts(v).values())), x0, x_scale=scale,
                      diff_step=1e-3)
    c = np.linalg.inv(o.jac.T @ o.jac)
    names = ("dex", "slope", "thick_dex", "thick_slope")
    got = parts(o.x)
    return dict({n: float(v) for n, v in zip(names, o.x)},
                **{"sigma_" + n: float(math.sqrt(c[i, i])) for i, n in enumerate(names[:len(o.x)])},
                ramp=list(ramp or THIN_THICK), chi2=float(2.0 * o.cost),
                chi2_parts={k: float(sum(a * a for a in v)) for k, v in got.items()},
                n=len(rs.GAO2025) + len(COUNTS) + 2)


def check(workers=1, cache=None):
    import camb
    import scipy
    p = sf.get_parameters(sf.PARAMETER_SET)
    base, _ = sf._context(sf.PARAMETER_SET)
    Y = bbn_helium(p)
    prev = read(Path(__file__).resolve().parents[1] / "runs" / "rate_shape_check.json")
    x_prev = rs.xs(prev["fit"])
    hold = {I_HE: x_prev[I_HE], I_CURVE: 0.0}
    res = dict(solver=SOLVER_VERSION, parameter_set=p.name, helium_mass_fraction=Y,
               environment=dict(python=platform.python_version(), platform=platform.platform(),
                                camb=camb.__version__, numpy=np.__version__,
                                scipy=scipy.__version__),
               fit_resolution=sf.FIT_RESOLUTION, fit_z_min=hf.Z_MIN, parameters=list(NAMES),
               evolution_pivot=EVOLUTION_PIVOT, thin_thick=list(THIN_THICK),
               data=dict(counts=COUNTS, sdss_systematic=SDSS_SYSTEMATIC, rudie2013=RUDIE2013,
                         omeara2013_depths=OMEARA_DEPTHS, low_counts=LOW_COUNTS,
                         kim2013_opacity=KIM_OPACITY, scaling=SCALING, becker2011=BECKER2011,
                         turner2024=TURNER2024, becker2013=BECKER2013_F,
                         rate_errors={t: [math.sqrt(v) for v in np.diag(rate_covariance(t))]
                                      for t in ("becker2013", "desi")}),
               third_optical_depth=third_optical_depth(),
               published_absorbers=cloud_record(absorber_distribution()))

    def task(x0, fixed=None, **kw):
        return (sf.PARAMETER_SET, Y, tuple(map(float, x0)), dict(hold if fixed is None else fixed), kw)
    t0 = time.time()

    def many(tasks, label):
        fits = hf.fit_all(tasks, workers, cache, run=_run)
        print(f"{time.time() - t0:.0f} s: {label}, {len(fits)} fits, lowest chi2 "
              f"{min(f['chi2_total'] for f in fits):.3f}", flush=True)
        return fits

    def lowest(fits):
        return min(fits, key=lambda f: f["chi2_total"])

    def at(x, **changes):
        x = list(x)
        for k, v in changes.items():
            x[NAMES.index(k)] = v
        return tuple(x)
    alone = dict(one=clouds_alone(1), two=clouds_alone(2),
                 lower=clouds_alone(2, (16.5, 17.5)), higher=clouds_alone(2, (18.0, 19.5)))
    res["clouds_alone"] = alone
    print(f"{time.time() - t0:.0f} s: absorber data alone", flush=True)
    a = alone["two"]
    x1 = x_prev + (0.0, 0.0)
    x2 = at(x1, absorber_dex=a["dex"], absorber_slope=a["slope"], thick_dex=a["thick_dex"],
            thick_slope=a["thick_slope"])
    x1 = at(x1, absorber_dex=alone["one"]["dex"], absorber_slope=alone["one"]["slope"])
    q = dict(quasars="kulkarni2019_m21")
    single = {**hold, **ONE}

    # one change at a time
    ladder = {
        "published absorbers": (at(x1, absorber_dex=0.0, absorber_slope=0.0), {**hold, **P19},
                                dict(q, one_factor=True)),
        "one factor": (x1, single, dict(q, one_factor=True)),
        "two factors": (x2, hold, q),
        "two factors, gas of the first history": (x2, hold, dict(q, history="first")),
        "two factors, gas of the second history": (x2, hold, dict(q, history="overlap")),
        "one factor, DESI optical depths": (x1, single, dict(q, one_factor=True, tau="desi")),
        "two factors, DESI optical depths": (x2, hold, dict(q, tau="desi")),
        "the same, gas of the first history": (x2, hold, dict(q, tau="desi", history="first")),
        "the same, gas of the second history": (x2, hold, dict(q, tau="desi", history="overlap")),
    }
    fits = dict(zip(ladder, many([task(x, f, **k) for x, f, k in ladder.values()],
                                 "one change at a time")))
    kw = dict(q, tau="desi")
    best = fits["two factors, DESI optical depths"]
    again = many([task(xs(fits[n]), **kw) for n in (
        "two factors", "the same, gas of the first history", "the same, gas of the second history")],
        "other starts")
    best = lowest([best] + again)
    free, cov = _curvature(task(xs(best), **kw))
    points = profile_starts(xs(best), free, cov)
    prof = many([task(x, {**hold, NAMES.index(n): v}, **kw) for n, v, x in points], "profiles")
    cand = lowest([best] + prof)
    best = lowest([many([task(xs(cand), **kw)], "polish")[0], cand])
    if best["n_free"] < len(NAMES) - len(hold):      # a profile point is the lowest: free it
        best = dict(best, n_free=len(NAMES) - len(hold), fixed={NAMES[i]: v for i, v in hold.items()})
    res["starts"] = [_short(f, hold, kw) for f in [fits["two factors, DESI optical depths"]] + again]
    res["ladder"] = {n: _short(best if n == "two factors, DESI optical depths" else fits[n], f, k)
                     for n, (_, f, k) in ladder.items()}
    res["fit"] = dict(best, **hf.physical(best), settings=_short(best, hold, kw)["settings"])
    res["parabolic_errors"] = {NAMES[i]: math.sqrt(cov[j, j]) for j, i in enumerate(free)}
    res["profiles"] = {}
    for n in PROFILED:
        pts = sorted([(v, f) for (m, v, _), f in zip(points, prof) if m == n]
                     + [(best["x"][n], best)], key=lambda t: t[0])
        res["profiles"][n] = dict(
            points=[dict(value=v, chi2_total=f["chi2_total"], x=f["x"]) for v, f in pts],
            interval_68=sf.interval([(v, f["chi2_total"]) for v, f in pts], best["x"][n],
                                    best["chi2_total"], parabolic=True))
    xm = xs(best)
    curved = {I_HE: hold[I_HE]}
    variants = {
        # clouds
        "change-over at 10^16.5-10^17.5": (xm, hold, dict(kw, ramp=(16.5, 17.5))),
        "change-over at 10^18-10^19.5": (xm, hold, dict(kw, ramp=(18.0, 19.5))),
        "without the thin absorbers' opacity": (xm, hold, dict(kw, thin=False)),
        "without the counts": (xm, hold, dict(kw, counts=False)),
        "without the DESI paths": (xm, hold, dict(kw, desi=None)),
        "DESI paths with the Lusso et al. 2015 template": (xm, hold, dict(kw, desi="lusso2015")),
        "HM12 absorbers": (xm, hold, dict(kw, absorbers="haardt_madau2012")),
        # sources
        "Kulkarni et al. 2019, M < -18": (xm, hold, dict(kw, quasars="kulkarni2019_m18")),
        "Shen et al. 2020": (xm, hold, dict(kw, quasars="shen2020")),
        "with Pahl et al. 2021": (xm, hold, dict(kw, pahl=True)),
        "with Pahl et al. 2021, escape with curvature": (xm, curved, dict(kw, pahl=True)),
        "galaxy index 1": (xm, hold, dict(kw, galaxy_alpha=1.0)),
        "galaxy index 3": (xm, hold, dict(kw, galaxy_alpha=3.0)),
        # rates
        "without Gaikwad et al. 2023": (xm, hold, dict(kw, drop=("Gaikwad2023", "Gaikwad2023_late"))),
        "He II rates of Gaikwad et al. 2025": (xm, hold, dict(kw, helium="gaikwad2025")),
        "He II islands free": (xm, {I_CURVE: 0.0}, kw),
    }
    vfits = many([task(x, f, **k) for x, f, k in variants.values()], "variants")
    res["variants"] = {n: _short(f, fx, k)
                       for (n, (_, fx, k)), f in zip(variants.items(), vfits)}
    runs = [("gas clouds", xm), ("one factor", xs(fits["one factor, DESI optical depths"])),
            ("rate shape", x_prev)]
    recs = sf.fit_many([(sf.PARAMETER_SET, Y, at(x, thick_dex=x[I_DEX], thick_slope=x[I_SLOPE])
                         if label == "one factor" else x, label, q["quasars"]) for label, x in runs],
                       workers, run=_full)
    print(f"{time.time() - t0:.0f} s: full-resolution models", flush=True)
    res["models"] = {m["label"]: m for m in recs}
    return res


def replay(out, rtol=1e-6):
    """Recompute the pulls at the stored fit and compare."""
    r = read(Path(out) / "gas_cloud_check.json")
    base, p = sf._context(r["parameter_set"])
    f = r["fit"]
    got = residuals(base, r["helium_mass_fraction"], p, xs(f), **f["settings"])
    if {k: len(v) for k, v in got.items()} != {k: len(v) for k, v in f["pulls"].items()}:
        raise ValueError("gas cloud mismatch in the data sets")
    for k, vals in got.items():
        for i, (a, b) in enumerate(zip(vals, f["pulls"][k])):
            if not math.isclose(a, b, rel_tol=rtol, abs_tol=1e-7):
                raise ValueError(f"gas cloud mismatch at {k}[{i}] ({a} vs {b})")
    others = [s["chi2_total"] for s in r["starts"]]
    others += [pt["chi2_total"] for prof in r["profiles"].values() for pt in prof["points"]]
    if f["chi2_total"] > min(others) + 1e-9:
        raise ValueError("the stored fit is not the lowest chi2 found")


def report(res):
    show = ("f6", "kappa", "quasar_scale", "island_radius_cmpc", "quasar_index")

    def line(label, f):
        x, c = f["x"], f["chi2"]
        print(label, "chi2 %.2f (%d, %d free)" % (f["chi2_total"], f["n_data"], f["n_free"]),
              {k: round(f[k], 3) for k in show}, "f3 %.3f" % f["escape_fraction_at"]["3"],
              "thin %.3f %.2f thick %.3f %.2f" % tuple(x[NAMES[i]] for i in (I_DEX, I_SLOPE, I_TDEX, I_TSLOPE)),
              "rates %.1f" % (c["BeckerBolton2013"] + c["BB13_common_shift"]),
              {k: round(v, 2) for k, v in c.items()}, f["at_bound"])
        if "own_gas" in f:
            o = f["own_gas"]
            print("    own gas", [round(v, 3) for v in o["shift"]], o["rounds"], "rounds, last move",
                  round(o["last_move"], 4), [(g["z"], round(g["T0"]), round(g["gamma"], 2)) for g in o["gas"]])
    print("Keck optical depths", res["third_optical_depth"]["n"], "chi2",
          {k: round(v, 1) for k, v in res["third_optical_depth"]["chi2"].items()})
    for name, a in res["clouds_alone"].items():
        print("clouds alone,", name, {k: (round(v, 3) if isinstance(v, float) else v)
                                      for k, v in a.items() if k != "chi2_parts"},
              {k: round(v, 2) for k, v in a["chi2_parts"].items()})
    for name, f in res["ladder"].items():
        line(name, f)
    line("fit", res["fit"])
    for s in res["starts"]:
        print("   start %.3f" % s["chi2_total"])
    for n, prof in res["profiles"].items():
        iv = prof["interval_68"]
        print("   profile", n, [(round(pt["value"], 3), round(pt["chi2_total"], 2))
                                for pt in prof["points"]],
              "68%%: %.3f .. %.3f" % (iv["lower"]["value"], iv["upper"]["value"]),
              iv["lower"]["closed"], iv["upper"]["closed"])
    for k, v in res["variants"].items():
        line(k, v)
    for k, m in res["models"].items():
        c, r, g = m["clouds"], m["rates"], m["galaxies"]
        s = m["reionization"]["summary"]
        print(k, "tau %.4f" % s["tau"], "H %.2f He half %.2f full %.2f" % (
            s["z_HII_full"], s["z_HeIII_half"], s["z_HeIII_full"]))
        for n, v in r.items():
            if isinstance(v, dict) and "chi2" in v:
                print("    rates", n, "chi2 %.1f" % v["chi2"],
                      [round(q, 2) for q in v["model_over_measured"]], "shift %.2f" % v["common_shift"])
        print("    DESI's values with the published errors: %.1f" % r["desi_values_published_errors"])
        print("    counts chi2 %.1f" % c["counts"]["chi2"], [(q["z"], q["value"], round(q["model"], 2))
                                                            for q in c["counts"]["rows"]])
        print("    fit of Crighton", {n: round(v, 2) for n, v in c["crighton_fit"].items()})
        print("    thin", c["thin"], "\n    depths", [(q["depth"], q["value"], round(q["model"], 2),
                                                       round(q["pull"], 1)) for q in c["lower_depths"]],
              "low z", [(q["z"], q["value"], round(q["model"], 2)) for q in c["low_redshift"]])
        print("    lines", [(round(q["z"], 2), round(q["value"]), round(q["model"]))
                            for q in c["lines_14_17"]["rows"]], "index %.2f" % c["lines_14_17"]["index"])
        print("    distribution", {n: [round(q["model"] - q["value"], 2) for q in v["rows"]]
                                   for n, v in c["distribution"].items()})
        print("    thin share", c["thin_share_of_opacity"], c["factor_on_published"])
        a = m["absorbers"]
        print("    DESI chi2 %.1f" % a["desi"]["chi2"], "other", [
            (q["z"], q["value"], round(q["model"], 2), round(q["pull"], 1)) for q in a["other_paths"]])
        print("    galaxies", [(q["z"], q["value"], round(q["model"], 2)) for q in g["cain2025"]],
              [(q["z"], q["below"], round(q["model"], 2)) for q in g["cain2025_limits"]],
              "f_esc(3) %.3f" % g["pahl2021"]["model"])
        print("    makan", round(m["helium"]["makan2022"]["chi2_rates"], 2), "gaikwad2025",
              {n: round(v.get("chi2", v.get("chi2_rates", 0.0)), 2)
               for n, v in m["gaikwad2025"].items() if isinstance(v, dict) and "rows" in v},
              m["gaikwad2025"]["HeII_volume"])
        print("    shaw2026 model %.2f pull %.2f" % (m["shaw2026"]["model"], m["shaw2026"]["pull"]))
        print("    emissivity", {n: (round(v["chi2"], 1), v["n"]) for n, v in m["emissivity"].items()},
              "mfp", {n: (round(v["chi2"], 1), v["n"]) for n, v in
                      m["uv_background"]["data"]["mean_free_path"].items()})
        for name, gas in (("first", m["uv_background"]["gas"]), ("overlap", m["gas_with_fog"])):
            print("    gas", name, {n: round(v) for n, v in gas["T0"].items()},
                  {n: (round(v["chi2_T0"], 1), round(v["mean_ratio_T0"], 2))
                   for n, v in gas["temperature_data"].items()})


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("runs"))
    ap.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1),
                    help="processes for the independent fits (default: up to 4)")
    ap.add_argument("--cache", type=Path,
                    help="keep finished fits in this file and continue from it after an interruption")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    res = check(max(1, args.workers), args.cache)
    write(args.out / "gas_cloud_check.json", res)
    report(res)
    print(f"{time.time() - t0:.0f} s with {args.workers} workers")


if __name__ == "__main__":
    main()
