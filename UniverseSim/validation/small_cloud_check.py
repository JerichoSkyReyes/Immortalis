"""How many small gas clouds are there, and does it matter?

gas_cloud_check lets thin and thick absorbers change separately. That fits the
paths of ionizing light and the counts of thick clouds, but one factor for all
thin ones gives 2.3 times too many lines at 10^14-10^17 cm^-2 at z = 2.1 and
too few clouds just below the Lyman limit. Here the clouds have three groups:

  small    up to 10^16 cm^-2, where P19's distribution (Puchwein et al. 2019)
           steepens;
  near     at 10^17, just below an optical depth of one at 912 A (10^17.2);
  thick    above 10^18, as before.

Each has a factor 10^d ((1+z)/4.5)^s on P19's distribution, and between the
three column densities d and s change linearly in log N (uv_background,
absorber_evolution given as points). Twenty numbers of lines counted by size
join the fit, in place of the two opacities that were added up from them:

  Rudie et al. 2013, z = 2.37: ten bins at 10^14.1-10^17.2 cm^-2;
  Kim et al. 2013, z = 2.30: six bins at 10^15.1-10^18.0 cm^-2;
  Kim et al. 2021, z = 2.1-3.4: lines of 10^14-10^17 cm^-2 at four redshifts.

All other data, and Becker & Bolton 2013's rates with DESI's optical depths,
are those of gas_cloud_check. Not fitted, and compared here: counts of clouds
with an optical depth of 0.5-2 (O'Meara et al. 2013) and above 1 (Songaila &
Cowie 2010, up to z = 5.7), weaker lines and slopes (Kim et al. 2021), the
distribution that Crighton et al. 2019 infer at z = 4.4, and the mean
Lyman-alpha absorption that the clouds imply beside DESI's.

    python -m validation.small_cloud_check [--workers N] [--cache FILE]

Needs numpy, scipy and camb. Writes runs/small_cloud_check.json. Delete the
cache file after any change to the solvers or the data.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import math
import os
from pathlib import Path
import platform
import time

import numpy as np

from immortalis import constants as K
from immortalis.uv_background import (E_HI, EVOLUTION_PIVOT, SOLVER_VERSION, absorber_distribution,
                                      cross_section)
from . import gas_cloud_check as gc
from . import helium_fit_check as hf
from . import rate_shape_check as rs
from . import source_fit_check as sf
from .qualification import read, write
from .recombination_check import bbn_helium

NAMES = gc.NAMES + ("near_dex", "near_slope")
BOUNDS = (gc.BOUNDS[0] + [-1.0, -12.0], gc.BOUNDS[1] + [1.5, 12.0])
X_SCALE = gc.X_SCALE + (0.15, 1.5)
STEPS = gc.STEPS + (0.05, 0.5)
SPACE = (NAMES, BOUNDS, X_SCALE, STEPS)
I_HE, I_DEX, I_SLOPE, I_CURVE, I_TDEX, I_TSLOPE = (gc.I_HE, gc.I_DEX, gc.I_SLOPE, gc.I_CURVE,
                                                   gc.I_TDEX, gc.I_TSLOPE)
I_NDEX, I_NSLOPE = (NAMES.index(n) for n in ("near_dex", "near_slope"))
TWO_GROUPS = {I_NDEX: 0.0, I_NSLOPE: 0.0}      # not used when there is no middle group
NOT_DATA = gc.NOT_DATA
POINTS = (16.0, 17.0, 18.0)

# log10 f(N, X) as (log N_lo, log N_hi, value, +, -) from Prochaska et al. 2014
# (arXiv:1310.0052), Table 1. gas_cloud_check holds most bins; these complete
# the ranges used here, which start at 10^14 as in Kim et al. 2021: weaker lines
# blend, and clouds below 10^14 hold 3% of the opacity at 912 A.
# Kim et al. 2013's bins start at 10^15 because many of its quasars are also in
# Kim et al. 2021, whose numbers are mostly lines below that.
RUDIE_LINES = ((14.08, 14.28, -13.11, 0.03, 0.04), (14.28, 14.50, -13.41, 0.04, 0.04)) + gc.RUDIE_F
KIM_LINES = tuple(r for r in gc.KIM_F if r[0] > 15.0) + ((17.50, 18.00, -19.17, 0.40, 0.30),)
# Not fitted. Kim et al. 2021 (arXiv:2012.05861), Table 7, Lyman-series fit:
# lines of 10^13.5-10^14.5, as KIM2021 in gas_cloud_check, and Table 6: the
# slope of f(N) at 10^13.5-10^16 with the error of the fit.
KIM_WEAK = dict(log_n=(13.5, 14.5), rows=((0.494, 2.04, 0.02, 0.02), (0.546, 2.24, 0.02, 0.01),
                                          (0.600, 2.27, 0.02, 0.02), (0.641, 2.40, 0.03, 0.02)))
KIM_SLOPES = ((2.12, 1.73, 0.01), (2.52, 1.69, 0.01), (2.99, 1.55, 0.01), (3.38, 1.60, 0.02))
# Songaila & Cowie 2010 (arXiv:1007.3262), Table 3: systems with an optical
# depth above 1 per unit redshift, at the mean redshift of the systems. The
# last value rests on six systems.
SONGAILA2010 = ((2.74, 1.84, 0.33), (3.20, 2.43, 0.33), (4.04, 3.77, 0.64), (4.39, 4.04, 0.70),
                (5.69, 8.91, 3.49))
# Crighton et al. 2019 (arXiv:1810.10040), Table 6: log10 f(N, X) at z = 4.4,
# inferred from the mean absorption, the paths and the counts together.
CRIGHTON_F = dict(z=4.4, rows=((14.0, -12.30, 0.06, 0.07), (16.0, -15.87, 0.13, 0.14),
                               (18.0, -18.94, 0.09, 0.11)))
# Line widths for the mean absorption: Prochaska et al. 2014, Fig. 2, and the
# median of Kim et al. 2013 (arXiv:1302.6622, Sect. 5).
WIDTHS_KMS = (24.0, 28.0)
_LN10 = math.log(10.0)


# -- clouds -------------------------------------------------------------------
def clouds(x, at=POINTS):
    """The absorber evolution at x: small, near and thick at the three column
    densities `at`, or small and thick at two."""
    x = tuple(map(float, x))
    pairs = [(x[I_DEX], x[I_SLOPE]), (x[I_NDEX], x[I_NSLOPE]), (x[I_TDEX], x[I_TSLOPE])]
    if len(at) == 2:
        del pairs[1]
    return tuple((float(n),) + p for n, p in zip(at, pairs, strict=True))


def _log_f(dist, z, a, b):
    """log10 of the mean f(N, X) of the model between two log10 N_HI."""
    return math.log10(gc.lines(dist, z, a, b) / (10.0 ** b - 10.0 ** a) / gc._dx_dz(z))


def line_pulls(dist, floor=0.0):
    """Pulls of the lines counted by size. floor is an extra error in dex on
    every value, for what the published errors leave out."""
    def bins(rows, z):
        out = []
        for a, b, f, up, down in rows:
            m = _log_f(dist, z, a, b)
            out.append((m - f) / math.hypot(up if m > f else down, floor))
        return out
    kim = [(math.log10(gc.lines(dist, 10.0 ** lz - 1.0, *gc.KIM2021["log_n"])) - v)
           / math.hypot(e1, e2, floor) for lz, v, e1, e2 in gc.KIM2021["rows"]]
    return dict(lines_Rudie2013=bins(RUDIE_LINES, gc.Z_RUDIE),
                lines_Kim2013=bins(KIM_LINES, gc.Z_KIM), lines_Kim2021=kim)


def thick_counts(dist):
    """Pulls of Songaila & Cowie's counts above an optical depth of one."""
    return [(rs.lyman_limit_systems(dist, z, 1.0) - v) / e for z, v, e in SONGAILA2010]


def _alpha_width(log_n, b_kms):
    """Equivalent width over wavelength of the Lyman-alpha line of a cloud."""
    from scipy.special import wofz
    c, wavelength = K.value("c"), K.value("h") * K.value("c") / (0.75 * E_HI * K.value("eV"))
    b, f = 1e3 * b_kms, 2.0 ** 13 / 3.0 ** 9         # oscillator strength of 1s-2p, exact
    r_e = K.value("alpha") * K.value("hbar") / (K.value("m_e") * c)
    decay = 8.0 * math.pi ** 2 * r_e * c / wavelength ** 2 * f / 3.0
    a = decay * wavelength / (4.0 * math.pi * b)
    tau0 = math.sqrt(math.pi) * r_e * c * f * wavelength / b * 1e4 * 10.0 ** log_n
    v = np.linspace(0.0, 60.0, 3001)
    y = -np.expm1(-tau0 * wofz(v + 1j * a).real)
    return float(2.0 * (v[1] - v[0]) * rs._simpson(len(v)) @ y) * b / c


def mean_absorption(dist, z, b_kms, lo=12.0, hi=17.0, n=101, width={}):
    """Effective Lyman-alpha optical depth of clouds placed at random, all with
    one Doppler parameter: (1+z) int dN f(N, z) W/lambda."""
    x = np.linspace(lo, hi, n)
    key = (b_kms, lo, hi, n)
    if key not in width:
        width[key] = np.array([_alpha_width(v, b_kms) for v in x])
    y = np.array([10.0 ** (dist.log_f(v, z) + v) for v in x]) * _LN10 * width[key]
    return float((1.0 + z) * (x[1] - x[0]) * rs._simpson(n) @ y)


# -- model and pulls ----------------------------------------------------------
def residuals(base, Y, p, x, *, at=POINTS, lines=True, floor=0.0, songaila=False,
              absorbers="puchwein2019", late=None, **kw):
    """Pulls by data set, as gas_cloud_check.residuals with the clouds of
    clouds(x, at) and the lines counted by size."""
    e = clouds(x, at)
    out = gc.residuals(base, Y, p, tuple(x)[:len(gc.NAMES)], thin=False, absorbers=absorbers,
                       clouds=e, late=late, **kw)
    dist = absorber_distribution(absorbers, evolution=e, late=late)
    if lines:
        out.update(line_pulls(dist, floor))
    if songaila:
        out["Songaila2010"] = thick_counts(dist)
    return out


def xs(f):
    return tuple(f["x"][n] for n in NAMES)


def _run(task):
    """One fit, or the fit repeated with its own gas; a dictionary either way."""
    parameter_set, Y, x0, fixed, kw = task
    if "history" in kw:
        o = gc._own_gas(task, residuals, SPACE, clouds)
        return dict(o.pop("fit"), own_gas=o)
    base, p = sf._context(parameter_set)
    return hf.fit(base, Y, p, x0, fixed=fixed, run=residuals, not_data=NOT_DATA, space=SPACE, **kw)


# -- comparisons --------------------------------------------------------------
def size_record(dist, z_table=(2.1, 2.4, 3.0, 3.5, 4.0, 4.5, 5.0)):
    """Every count of clouds by size beside the model, fitted or not."""
    pulls = line_pulls(dist)

    def bins(rows, z, r):
        return dict(z=z, chi2=sum(v * v for v in r),
                    rows=[dict(log_n=(a, b), value=f, plus=up, minus=down, model=_log_f(dist, z, a, b),
                               pull=v) for (a, b, f, up, down), v in zip(rows, r)])

    def numbers(data):
        rows = []
        for lz, v, e1, e2 in data["rows"]:
            z = 10.0 ** lz - 1.0
            m = gc.lines(dist, z, *data["log_n"])
            rows.append(dict(z=z, value=10.0 ** v, sigma_dex=math.hypot(e1, e2), model=m,
                             pull=(math.log10(m) - v) / math.hypot(e1, e2)))
        return dict(log_n=data["log_n"], rows=rows, chi2=sum(r["pull"] ** 2 for r in rows),
                    index=math.log(rows[-1]["model"] / rows[0]["model"])
                    / math.log((1.0 + rows[-1]["z"]) / (1.0 + rows[0]["z"])))

    def slope(z):
        x = np.linspace(13.5, 16.0, 26)
        return -float(np.polyfit(x, [dist.log_f(v, z) for v in x], 1)[0])
    # half-opaque clouds: the systems above 0.5 that are not above 2. The two
    # counts share systems, so the difference has the smaller variance.
    (z, _, a, ap, am), _, (_, _, c, cp, cm) = gc.OMEARA_DEPTHS
    half = dict(z=z, depth=(0.5, 2.0), value=a - c, plus=math.sqrt(ap * ap - cp * cp),
                minus=math.sqrt(am * am - cm * cm),
                model=rs.lyman_limit_systems(dist, z, 0.5) - rs.lyman_limit_systems(dist, z, 2.0))
    half["pull"] = sf._pull(half["model"], half["value"], half["plus"], half["minus"])
    zc = CRIGHTON_F["z"]
    limit = math.log10(1.0 / cross_section("HI", E_HI))
    edges = (dist.log_lo, 16.0, limit, 18.0, dist.log_hi)
    depth = [2.05 + 0.1 * i for i in range(len(gc.TURNER2024))]
    absorption = dict(z=depth, measured=[r[0] for r in gc.TURNER2024],
                      sigma=[r[2] for r in gc.TURNER2024], log_n=(12.0, 17.0), models={})
    for b in WIDTHS_KMS:
        m = [mean_absorption(dist, v, b) for v in depth]
        ratio = [q / r[0] for q, r in zip(m, gc.TURNER2024)]
        absorption["models"][f"{b:g}"] = dict(tau=m, lowest_ratio=min(ratio), highest_ratio=max(ratio),
                                              mean_ratio=sum(ratio) / len(ratio))
    return dict(
        lines=dict(rudie2013=bins(RUDIE_LINES, gc.Z_RUDIE, pulls["lines_Rudie2013"]),
                   kim2013=bins(KIM_LINES, gc.Z_KIM, pulls["lines_Kim2013"]),
                   kim2021=dict(numbers(gc.KIM2021), measured_index=gc.KIM2021["index"],
                                sigma_index=gc.KIM2021["sigma_index"]),
                   kim2021_weak=numbers(KIM_WEAK),
                   kim2021_slopes=[dict(z=z, value=v, sigma=e, model=slope(z)) for z, v, e in KIM_SLOPES]),
        half_opaque=half,
        songaila2010=dict(rows=[dict(z=z, value=v, sigma=e, model=rs.lyman_limit_systems(dist, z, 1.0),
                                     pull=q) for (z, v, e), q in zip(SONGAILA2010, thick_counts(dist))],
                          chi2=sum(q * q for q in thick_counts(dist))),
        crighton2019=dict(z=zc, rows=[dict(log_n=n, value=v, plus=a, minus=b,
                                           model=dist.log_f(n, zc) - math.log10(gc._dx_dz(zc)))
                                      for n, v, a, b in CRIGHTON_F["rows"]]),
        mean_absorption=absorption,
        opacity_shares=dict(log_n=edges, z={f"{z:g}": [
            gc.opacity(dist, z, a, b) / gc.opacity(dist, z, edges[0], edges[-1])
            for a, b in zip(edges, edges[1:])] for z in z_table}),
        factor_on_published={f"{z:g}": {n: 10.0 ** dist.log_factor(z, v) for n, v in
                                        (("small", 15.0), ("near", 17.0), ("thick", 19.0))}
                             for z in z_table})


def _full(task):
    """Every comparison of gas_cloud_check at full resolution, and the new ones."""
    parameter_set, Y, x, label, quasars = task
    out = gc.full(parameter_set, Y, x, label, quasars, NAMES, clouds)
    # its two names for groups of clouds do not fit three of them
    del out["clouds"]["factor_on_published"], out["clouds"]["thin_share_of_opacity"]
    out["sizes"] = size_record(absorber_distribution(evolution=clouds(x)))
    return out


# -- the check ----------------------------------------------------------------
PROFILED = gc.PROFILED + ("near_dex", "near_slope")


def clouds_alone(at, floor=0.0, absorbers="puchwein2019"):
    """The absorber data alone, with one pair at each column density of `at`:
    no radiation, so the paths and the counts are all there is."""
    from scipy.optimize import least_squares

    def dist(v):
        return absorber_distribution(absorbers, evolution=tuple(
            (n, float(v[2 * i]), float(v[2 * i + 1])) for i, n in enumerate(at)))

    def parts(v):
        d = dist(v)
        r, s, _ = rs.desi_pulls(d)
        n, t, _, _ = gc.cloud_pulls(d)
        return dict(paths=r + [s], counts=n + [t], **line_pulls(d, floor))
    o = least_squares(lambda v: np.concatenate(list(parts(v).values())), [0.1, -0.5] * len(at),
                      x_scale=[0.03, 0.4] * len(at), diff_step=1e-3)
    c = np.linalg.inv(o.jac.T @ o.jac)
    got = parts(o.x)
    return dict(points=[dict(log_n=n, dex=float(o.x[2 * i]), slope=float(o.x[2 * i + 1]),
                             sigma_dex=math.sqrt(c[2 * i, 2 * i]),
                             sigma_slope=math.sqrt(c[2 * i + 1, 2 * i + 1]))
                        for i, n in enumerate(at)],
                floor=floor, absorbers=absorbers, chi2=float(2.0 * o.cost),
                chi2_parts={k: float(sum(a * a for a in v)) for k, v in got.items()},
                n=len(rs.GAO2025) + len(gc.COUNTS) + len(RUDIE_LINES) + len(KIM_LINES)
                + len(gc.KIM2021["rows"]), n_free=2 * len(at))


ALONE = {
    "two groups": dict(at=(17.0, 18.0)),
    "three groups": dict(at=POINTS),
    "steps at 16, 16.8 and 18": dict(at=(16.0, 16.8, 18.0)),
    "steps at 16, 17 and 18.5": dict(at=(16.0, 17.0, 18.5)),
    "steps at 15, 17 and 18": dict(at=(15.0, 17.0, 18.0)),
    "four groups": dict(at=(15.0, 16.0, 17.0, 18.0)),
    "two groups, 0.07 dex more error": dict(at=(17.0, 18.0), floor=0.07),
    "three groups, 0.07 dex more error": dict(at=POINTS, floor=0.07),
    "three groups on HM12's distribution": dict(at=POINTS, absorbers="haardt_madau2012"),
}


def _alone(kw):
    return clouds_alone(**kw)


def _short(f, fixed, kw):
    out = dict(hf._brief(f), **hf.physical(f))
    out["fixed"] = {NAMES[i]: v for i, v in fixed.items()}
    out["settings"] = {k: list(v) if isinstance(v, tuple) else v for k, v in kw.items()}
    if "own_gas" in f:
        out["own_gas"] = f["own_gas"]
    return out


def check(workers=1, cache=None):
    import camb
    import scipy
    p = sf.get_parameters(sf.PARAMETER_SET)
    base, _ = sf._context(sf.PARAMETER_SET)
    Y = bbn_helium(p)
    prev = read(Path(__file__).resolve().parents[1] / "runs" / "gas_cloud_check.json")["fit"]
    x_prev = gc.xs(prev) + (0.0, 0.0)
    hold = {I_HE: x_prev[I_HE], I_CURVE: 0.0}
    kw = dict(quasars="kulkarni2019_m21", tau="desi")
    before = absorber_distribution(evolution=rs.evolution(gc.xs(prev)))
    res = dict(solver=SOLVER_VERSION, parameter_set=p.name, helium_mass_fraction=Y,
               environment=dict(python=platform.python_version(), platform=platform.platform(),
                                camb=camb.__version__, numpy=np.__version__,
                                scipy=scipy.__version__),
               fit_resolution=sf.FIT_RESOLUTION, fit_z_min=hf.Z_MIN, parameters=list(NAMES),
               evolution_pivot=EVOLUTION_PIVOT, points=list(POINTS),
               data=dict(lines_rudie2013=RUDIE_LINES, lines_kim2013=KIM_LINES,
                         lines_kim2021=gc.KIM2021, songaila2010=SONGAILA2010),
               published_absorbers=size_record(absorber_distribution()),
               previous_absorbers=size_record(before))

    def task(x0, fixed=None, **k):
        return (sf.PARAMETER_SET, Y, tuple(map(float, x0)), dict(hold if fixed is None else fixed), k)
    t0 = time.time()

    def many(tasks, label):
        fits = hf.fit_all(tasks, workers, cache, run=_run)
        print(f"{time.time() - t0:.0f} s: {label}, {len(fits)} fits, lowest chi2 "
              f"{min(f['chi2_total'] for f in fits):.3f}", flush=True)
        return fits

    def lowest(fits):
        return min(fits, key=lambda f: f["chi2_total"])

    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            alone = list(ex.map(_alone, ALONE.values()))
    else:
        alone = [_alone(k) for k in ALONE.values()]
    res["clouds_alone"] = alone = dict(zip(ALONE, alone))
    print(f"{time.time() - t0:.0f} s: absorber data alone", flush=True)

    def start(a, x):
        x, pts = list(x), alone[a]["points"]
        where = ((I_DEX, I_SLOPE), (I_NDEX, I_NSLOPE), (I_TDEX, I_TSLOPE))
        for (i, j), q in zip(where if len(pts) == 3 else where[::2], pts, strict=True):
            x[i], x[j] = q["dex"], q["slope"]
        return tuple(x)
    x2, x3 = start("two groups", x_prev), start("three groups", x_prev)

    # one change at a time
    ladder = {
        "two groups": (x2, {**hold, **TWO_GROUPS}, dict(kw, at=(17.0, 18.0))),
        "three groups": (x3, hold, kw),
        "three groups, gas of the first history": (x3, hold, dict(kw, history="first")),
        "three groups, gas of the second history": (x3, hold, dict(kw, history="overlap")),
    }
    fits = dict(zip(ladder, many([task(x, f, **k) for x, f, k in ladder.values()],
                                 "one change at a time")))
    r = residuals(base, Y, p, x_prev, at=(17.0, 18.0), **kw)
    res["previous_fit"] = dict(chi2={k: sum(v * v for v in q) for k, q in r.items()},
                               chi2_total=sum(v * v for q in r.values() for v in q),
                               n_data=sum(len(q) for k, q in r.items() if k not in NOT_DATA))
    best = fits["three groups"]
    x_wide = list(xs(best))                          # another valley: fewer near ones late
    x_wide[I_NDEX], x_wide[I_NSLOPE] = x_wide[I_DEX], x_wide[I_SLOPE]
    again = many([task(x, **kw) for x in (
        x_wide, xs(fits["three groups, gas of the first history"]),
        xs(fits["three groups, gas of the second history"]))], "other starts")
    best = lowest([best] + again)
    free, cov = gc._curvature(task(xs(best), **kw), residuals, SPACE)
    points = gc.profile_starts(xs(best), free, cov, PROFILED, SPACE)
    prof = many([task(x, {**hold, NAMES.index(n): v}, **kw) for n, v, x in points], "profiles")
    cand = lowest([best] + prof)
    best = lowest([many([task(xs(cand), **kw)], "polish")[0], cand])
    if best["n_free"] < len(NAMES) - len(hold):      # a profile point is the lowest: free it
        best = dict(best, n_free=len(NAMES) - len(hold), fixed={NAMES[i]: v for i, v in hold.items()})
    res["starts"] = [_short(f, hold, kw) for f in [fits["three groups"]] + again]
    res["ladder"] = {n: _short(best if n == "three groups" else fits[n], f, k)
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
    variants = {
        # clouds
        "steps at 16, 16.8 and 18": (xm, hold, dict(kw, at=(16.0, 16.8, 18.0))),
        "steps at 16, 17 and 18.5": (xm, hold, dict(kw, at=(16.0, 17.0, 18.5))),
        "0.07 dex more error on the lines": (xm, hold, dict(kw, floor=0.07)),
        "without the lines": (xm, hold, dict(kw, lines=False)),
        "without the counts of thick clouds": (xm, hold, dict(kw, counts=False)),
        "with Songaila & Cowie 2010's counts": (xm, hold, dict(kw, songaila=True)),
        "without the DESI paths": (xm, hold, dict(kw, desi=None)),
        "DESI paths with the Lusso et al. 2015 template": (xm, hold, dict(kw, desi="lusso2015")),
        "HM12 absorbers": (start("three groups on HM12's distribution", xm), hold,
                           dict(kw, absorbers="haardt_madau2012")),
        # sources
        "Kulkarni et al. 2019, M < -18": (xm, hold, dict(kw, quasars="kulkarni2019_m18")),
        "Shen et al. 2020": (xm, hold, dict(kw, quasars="shen2020")),
        "with Pahl et al. 2021": (xm, hold, dict(kw, pahl=True)),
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
    res["models"] = {"small clouds": _full((sf.PARAMETER_SET, Y, xm, "small clouds", kw["quasars"]))}
    print(f"{time.time() - t0:.0f} s: full-resolution model", flush=True)
    return res


def replay(out, rtol=1e-6):
    """Recompute the pulls at the stored fit and compare."""
    r = read(Path(out) / "small_cloud_check.json")
    base, p = sf._context(r["parameter_set"])
    f = r["fit"]
    got = residuals(base, r["helium_mass_fraction"], p, xs(f), **f["settings"])
    if {k: len(v) for k, v in got.items()} != {k: len(v) for k, v in f["pulls"].items()}:
        raise ValueError("small cloud mismatch in the data sets")
    for k, vals in got.items():
        for i, (a, b) in enumerate(zip(vals, f["pulls"][k])):
            if not math.isclose(a, b, rel_tol=rtol, abs_tol=1e-7):
                raise ValueError(f"small cloud mismatch at {k}[{i}] ({a} vs {b})")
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
              "small %.3f %.2f near %.3f %.2f thick %.3f %.2f" % tuple(
                  x[NAMES[i]] for i in (I_DEX, I_SLOPE, I_NDEX, I_NSLOPE, I_TDEX, I_TSLOPE)),
              "rates %.1f" % (c.get("BeckerBolton2013", 0.0) + c.get("BB13_common_shift", 0.0)),
              {k: round(v, 2) for k, v in c.items()}, f["at_bound"])
        if "own_gas" in f:
            o = f["own_gas"]
            print("    own gas", [round(v, 3) for v in o["shift"]], o["rounds"], "rounds, last move",
                  round(o["last_move"], 4), [(g["z"], round(g["T0"]), round(g["gamma"], 2)) for g in o["gas"]])

    def sizes(label, s):
        q = s["lines"]
        print(label, "lines", {n: round(q[n]["chi2"], 1) for n in ("rudie2013", "kim2013", "kim2021", "kim2021_weak")})
        for n in ("rudie2013", "kim2013"):
            print("    model - measured", n, [round(r["model"] - r["value"], 2) for r in q[n]["rows"]])
        for n in ("kim2021", "kim2021_weak"):
            print("   ", n, [(round(r["z"], 2), round(r["value"]), round(r["model"])) for r in q[n]["rows"]],
                  "index %.2f" % q[n]["index"])
        print("    slopes", [(r["z"], r["value"], round(r["model"], 2)) for r in q["kim2021_slopes"]])
        h = s["half_opaque"]
        print("    half opaque %.2f +%.2f -%.2f model %.2f (%.1f)" % tuple(
            h[k] for k in ("value", "plus", "minus", "model", "pull")))
        print("    Songaila", round(s["songaila2010"]["chi2"], 1),
              [(r["z"], r["value"], round(r["model"], 2), round(r["pull"], 1)) for r in s["songaila2010"]["rows"]])
        print("    Crighton f", [(r["log_n"], r["value"], round(r["model"], 2)) for r in s["crighton2019"]["rows"]])
        print("    mean absorption over DESI's", {b: [round(m[k], 2) for k in ("lowest_ratio", "mean_ratio", "highest_ratio")]
                                                  for b, m in s["mean_absorption"]["models"].items()})
        print("    shares", {z: [round(v, 2) for v in r] for z, r in s["opacity_shares"]["z"].items()})
        print("    factors", {z: {n: round(v, 2) for n, v in r.items()} for z, r in s["factor_on_published"].items()})
    for name, a in res["clouds_alone"].items():
        print("clouds alone,", name, "chi2 %.1f (%d, %d free)" % (a["chi2"], a["n"], a["n_free"]),
              [tuple(round(q[k], 2) for k in ("log_n", "dex", "sigma_dex", "slope", "sigma_slope"))
               for q in a["points"]], {k: round(v, 1) for k, v in a["chi2_parts"].items()})
    f = res["previous_fit"]
    print("previous fit, not refitted: chi2 %.1f (%d)" % (f["chi2_total"], f["n_data"]),
          {k: round(v, 1) for k, v in f["chi2"].items()})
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
    sizes("published", res["published_absorbers"])
    sizes("previous fit", res["previous_absorbers"])
    for k, m in res["models"].items():
        c, r, g = m["clouds"], m["rates"], m["galaxies"]
        s = m["reionization"]["summary"]
        print(k, "tau %.4f" % s["tau"], "H %.2f He half %.2f full %.2f" % (
            s["z_HII_full"], s["z_HeIII_half"], s["z_HeIII_full"]))
        for n, v in r.items():
            if isinstance(v, dict) and "chi2" in v:
                print("    rates", n, "chi2 %.1f" % v["chi2"],
                      [round(q, 2) for q in v["model_over_measured"]], "shift %.2f" % v["common_shift"])
        print("    counts chi2 %.1f" % c["counts"]["chi2"], [(q["z"], q["value"], round(q["model"], 2))
                                                            for q in c["counts"]["rows"]])
        print("    fit of Crighton", {n: round(v, 2) for n, v in c["crighton_fit"].items()})
        print("    thin", c["thin"], "\n    depths", [(q["depth"], q["value"], round(q["model"], 2),
                                                       round(q["pull"], 1)) for q in c["lower_depths"]],
              "low z", [(q["z"], q["value"], round(q["model"], 2)) for q in c["low_redshift"]])
        sizes("   ", m["sizes"])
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
    write(args.out / "small_cloud_check.json", res)
    report(res)
    print(f"{time.time() - t0:.0f} s with {args.workers} workers")


if __name__ == "__main__":
    main()
