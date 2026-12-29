"""Fit the measured sources to the He II forest as well as the H I forest, with
the quasar spectrum free.

source_fit_check matched the H I photoionization rates with a fifth of the
quasar light of Kulkarni et al. 2019, but its quasars, with the spectrum
f_nu ~ nu^-1.70 of Lusso et al. 2015, then ionize helium too late. This check
adds the measured He II photoionization rates and two parameters:

  f6, kappa, s_q, R    as in source_fit_check: escape fraction at z = 6 and
                       its slope, factor on the quasar emissivity at 912 A,
                       comoving radius of the neutral hydrogen islands
  alpha                quasar spectral index above 13.6 eV, f_nu ~ nu^-alpha
                       up to 1 keV (quasar_alpha of ionizing_sources.py)
  R_He                 comoving radius of the He II islands before He III
                       overlap (helium_island_radius_cmpc of uv_background.py)

Fitted data (36 points): the 27 of source_fit_check and the nine He II
photoionization rates of Worseck et al. 2019 (ApJ 875, 111, arXiv:1808.05247),
Table 6: six measurements at z = 2.30-3.26 and three upper limits at
z = 3.34-3.86. The model rate is taken at the middle of each redshift bin and
compared in log10. Their statistical errors are combined in quadrature with
the systematic error of their Sect. 6.3, +0.1 / -0.2 dex for the gas
temperature their simulation assumes. A limit is the 84th percentile of a
posterior that peaks at zero, so it enters as a half-Gaussian,
pull = 1.405 Gamma / limit.

Their rates are medians over a fluctuating background and the model's is the
mean, which is higher, most of all above z = 3 (their Sect. 6.1). One variant
therefore keeps only the rates below z = 3.

The search follows source_fit_check: several starts, a profile over fixed
values of each parameter run twice, and a polish of the lowest chi2 found.
The second pass starts each point from its better neighbour. The fits use
the background at half the default resolution, stopped at z = 2.35, below
the last datum; every reported model is run at full resolution down to
z = 0. chi2 at half resolution differs by up to 0.4 from the default one, as
the end of hydrogen reionization moves between redshift nodes, so fits
within that of the lowest are equally good.

Variants change one choice: the quasar light or its spectrum fixed at
published values, only quasars brighter than M_1450 = -21, the He II rates of
Makan et al. 2022 instead, no rates above z = 3, a shift common to all He II
rates instead of independent systematic errors, uniform He II fog, the galaxy
spectrum and the HM12 absorbers.

Not fitted, and compared: quasar spectral indices measured directly, the
rates of Makan et al. 2022 (which share sightlines with Worseck et al.), the
escape fraction measured at z ~ 3, the ionizing emissivities, the other mean
free paths and the forest temperatures.

    python -m validation.helium_fit_check [--workers N] [--cache FILE]

Needs numpy, scipy and camb, as source_fit_check. Writes
runs/helium_fit_check.json. The result does not depend on the number of
workers. It takes about 40 minutes with four. Delete the cache file after any
change to the solvers or the data.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import math
import os
from pathlib import Path
import platform
import time

import numpy as np

from immortalis.ionizing_sources import SourceReionization
from immortalis.recombination import Recombination
from immortalis.reionization import Reionization
from immortalis.uv_background import SOLVER_VERSION, from_sources
from . import source_fit_check as sf
from .qualification import read, write
from .recombination_check import BBN_TABLE, bbn_helium
from .uv_background_check import model_record, p19_eps_quasars

NAMES = sf.NAMES + ("quasar_index", "log10_helium_island_radius")
BOUNDS = (sf.BOUNDS[0] + [0.3, -0.5], sf.BOUNDS[1] + [3.5, 2.3])
X_SCALE = sf.X_SCALE + (0.3, 0.5)
# Absolute steps of the finite-difference Jacobian, wide enough to average
# over the small jumps the redshift grid leaves in the rates.
STEPS = (0.02, 0.06, 0.04, 0.05, 0.05, 0.10)
I_S, I_A = NAMES.index("log10_quasar_scale"), NAMES.index("quasar_index")
Z_MIN = 2.35                       # below the lowest datum, z = 2.4
LIMIT_SIGMA = 1.405                # 84th percentile of a half-Gaussian, in sigma

# Worseck et al. 2019, Table 6: (z_low, z_high, Gamma_HeII, plus, minus) and
# 1 sigma upper limits, in 1e-15 / s.
WORSECK2019 = dict(
    rates=((2.30, 2.54, 4.68, 1.21, 0.61), (2.54, 2.66, 5.01, 0.88, 0.75),
           (2.66, 2.74, 3.31, 0.40, 0.29), (2.74, 2.82, 3.02, 0.29, 0.20),
           (2.82, 2.94, 2.69, 0.26, 0.24), (3.06, 3.26, 0.91, 0.11, 0.12)),
    limits=((3.34, 3.50, 0.91), (3.50, 3.70, 1.20), (3.70, 3.86, 2.75)))
# Makan et al. 2022 (ApJ 927, 175, arXiv:2112.07691), Table 3. Their last bin,
# z = 3.57-3.76, is marked unreliable by the authors and left out.
MAKAN2022 = dict(
    rates=((2.50, 2.63, 4.62, 1.11, 0.86), (2.63, 2.77, 3.22, 0.46, 0.38),
           (2.77, 2.91, 1.89, 0.14, 0.12), (2.91, 3.06, 1.99, 0.31, 0.26),
           (3.06, 3.22, 1.23, 0.16, 0.14)),
    limits=((3.22, 3.39, 0.78), (3.39, 3.57, 1.03)))
HELIUM_DATA = {"worseck2019": WORSECK2019, "makan2022": MAKAN2022}
# Worseck et al. 2019, Sect. 6.3: colder or hotter gas would move their rates
# by +0.1 or -0.2 dex.
SYSTEMATIC_DEX = (0.1, 0.2)

# Mean spectral index of quasars below 912 A, measured in composites (abstracts).
QUASAR_INDEX = {
    "Telfer et al. 2002, all": (1.76, 0.12),
    "Telfer et al. 2002, radio-quiet": (1.57, 0.17),
    "Shull et al. 2012": (1.41, 0.21),
    "Stevans et al. 2014": (1.41, 0.15),
    "Lusso et al. 2015": (1.70, 0.61),
}

EXTRA_STARTS = {
    "source fit, softer and brighter quasars": (None, None, -0.4, None, 1.7, 1.0),
    "source fit, harder and fainter quasars": (None, None, -1.0, None, 1.0, 1.5),
    "source fit, hard spectrum and small islands": (None, None, -0.95, None, 1.05, 0.0),
    "distant": (-1.0, 3.0, -0.1, 0.3, 1.9, 0.5),
}
PROFILES = {
    "log10_f6": [round(-1.0 + 0.04 * i, 6) for i in range(7)],
    "kappa": [round(1.25 + 0.3 * i, 6) for i in range(7)],
    "log10_quasar_scale": [-1.5, -1.25, -1.0, -0.75, -0.55, -0.4, -0.25],
    "log10_island_radius": [round(-0.35 + 0.15 * i, 6) for i in range(7)],
    "quasar_index": [0.4, 0.7, 1.0, 1.3, 1.5, 1.7, 1.9],
    "log10_helium_island_radius": [-0.3, 0.0, 0.4, 0.8, 1.0, 1.2, 1.5],
}


def _z_mid(row):
    return 0.5 * (row[0] + row[1])


def helium_pulls(u, data="worseck2019", z_max=None, common_shift=False):
    """Pulls of log10 Gamma_HeII against the measured rates and limits.

    data is a key of HELIUM_DATA, or a set of the same form, which may bring
    its own systematic error in dex, (+, -), as "systematic".

    With common_shift the systematic error is one shift of all rates, chosen
    here to minimize chi2 and returned as one more pull, instead of an
    independent error on each rate."""
    d = HELIUM_DATA[data] if isinstance(data, str) else data
    keep = [r for r in d["rates"] if z_max is None or r[1] <= z_max]
    limits = [r for r in d["limits"] if z_max is None or r[1] <= z_max]
    diff, plus, minus = [], [], []
    for r in keep:
        g = 1e15 * u.rates(_z_mid(r))["Gamma_HeII"]
        diff.append(math.log10(g / r[2]))
        plus.append(math.log10(1.0 + r[3] / r[2]))
        minus.append(-math.log10(1.0 - r[4] / r[2]))
    lim = [LIMIT_SIGMA * 1e15 * u.rates(_z_mid(r))["Gamma_HeII"] / r[2] for r in limits]
    sp, sm = d.get("systematic", SYSTEMATIC_DEX)
    if not common_shift:
        rates = [sf._pull(x, 0.0, math.hypot(a, sp), math.hypot(b, sm))
                 for x, a, b in zip(diff, plus, minus)]
        return dict(rates=rates, limits=lim)

    def pulls(s):       # the true rates lie s dex above the published ones
        return ([sf._pull(x - s, 0.0, a, b) for x, a, b in zip(diff, plus, minus)],
                s / (sp if s > 0.0 else sm))
    # chi2 is convex and piecewise quadratic in s: iterate the weighted mean
    s = 0.0
    for _ in range(100):
        w = [(a if x > s else b) ** -2 for x, a, b in zip(diff, plus, minus)]
        w0 = (sp if s > 0.0 else sm) ** -2
        new = sum(wi * x for wi, x in zip(w, diff)) / (sum(w) + w0)
        if abs(new - s) < 1e-13:
            break
        s = new
    r, extra = pulls(s)
    return dict(rates=r, limits=lim, shift=[extra])


def model(base, Y, x, *, resolution=sf.FIT_RESOLUTION, quasars=None, helium_fog=False, **uv):
    src = sf.sources(base, x).replace(quasar_alpha=float(x[4]))
    if quasars is not None:
        src = src.replace(quasars=quasars, quasar_alpha=float(x[4]))
    rei = SourceReionization(src, helium_fraction=Y)
    u = from_sources(src, reionization=rei, helium_fraction=Y, resolution=resolution,
                     island_radius_cmpc=10.0 ** x[3],
                     helium_island_radius_cmpc=None if helium_fog else 10.0 ** x[5], **uv)
    return src, rei, u


def residuals(base, Y, p, x, *, helium="worseck2019", helium_z_max=None, common_shift=False,
              z_min=Z_MIN, **kw):
    _, rei, u = model(base, Y, x, z_min=z_min, **kw)
    out = sf.hydrogen_pulls(rei, u, p, base.bg)
    he = helium_pulls(u, helium, helium_z_max, common_shift)
    out["HeII_rates"] = he["rates"]
    if he["limits"]:
        out["HeII_limits"] = he["limits"]
    if "shift" in he:
        out["HeII_common_shift"] = he["shift"]
    return out


def _helium_light(alpha):
    """log10 of the photons above 54.4 eV per unit emissivity at 912 A, up to
    a constant: 4^-alpha / alpha."""
    return -alpha * math.log10(4.0) - math.log10(alpha)


def fit(base, Y, p, x0, fixed=None, *, run=None, light=_helium_light, not_data=(),
        space=None, **kw):
    """Least squares over the parameters not in `fixed` ({index: value}).

    run gives the pulls by data set (default: `residuals`), light the He II
    light per unit emissivity as a function of the index, and not_data the
    sets of pulls, besides the common He II shift, that are not measurements.
    space = (names, bounds, x_scale, steps) replaces the module's parameters;
    the quasar factor and index must keep their places in it.

    The He II data fix the quasars' photons above 54.4 eV, s_q 4^-alpha / alpha,
    far better than s_q or alpha. When both are free the search therefore runs
    in log10 of that product and alpha, along the valley instead of across it."""
    from scipy.optimize import least_squares
    names, bounds, x_scale, steps_all = space or (NAMES, BOUNDS, X_SCALE, STEPS)
    fixed = dict(fixed or {})
    free = [i for i in range(len(names)) if i not in fixed]
    x_full = np.asarray(x0, dtype=float).copy()
    for i, v in fixed.items():
        x_full[i] = v
    calls = [0]
    run = residuals if run is None else run
    valley = I_S in free and I_A in free
    lo, hi = (np.array([b[i] for i in free]) for b in bounds)
    steps = np.array([steps_all[i] for i in free])
    if valley:
        js, ja = free.index(I_S), free.index(I_A)
        lo[js] += light(bounds[1][I_A])
        hi[js] += light(bounds[0][I_A])

    def to_x(z):
        x = x_full.copy()
        x[free] = z
        if valley:
            x[I_S] = z[js] - light(z[ja])
        return x
    last = {}

    def fun(z):
        key = tuple(z)
        if key not in last:
            calls[0] += 1
            last[key] = np.concatenate([np.asarray(v, dtype=float)
                                        for v in run(base, Y, p, to_x(z), **kw).values()])
        return last[key]

    def jac(z):
        f0, cols = fun(z), []
        for i, h in enumerate(np.where(z + steps <= hi, steps, -steps)):
            up = z.copy()
            up[i] += h
            cols.append((fun(up) - f0) / (up[i] - z[i]))
        return np.array(cols).T
    t0 = time.time()
    z0 = np.clip(x_full[free], [bounds[0][i] for i in free], [bounds[1][i] for i in free])
    if valley:
        z0[js] += light(z0[ja])
    res = least_squares(fun, z0, jac, xtol=1e-3, ftol=3e-3, bounds=(lo, hi),
                        x_scale=[x_scale[i] for i in free], max_nfev=15)
    x = to_x(res.x)
    pulls = run(base, Y, p, x, **kw)
    chi2 = sf.chi2_sets(pulls)
    n = sum(len(v) for k, v in pulls.items() if k not in ("HeII_common_shift", *not_data))
    return dict(
        x={k: float(v) for k, v in zip(names, x)},
        fixed={names[i]: float(v) for i, v in fixed.items()},
        at_bound=[names[i] for i in free
                  if min(abs(x[i] - bounds[0][i]), abs(x[i] - bounds[1][i])) < 1e-4],
        chi2=chi2, chi2_total=float(sum(chi2.values())), n_data=int(n), n_free=len(free),
        pulls=pulls, evaluations=calls[0], seconds=time.time() - t0, status=int(res.status))


def _fit_task(task):
    parameter_set, Y, x0, fixed, kw = task
    base, p = sf._context(parameter_set)
    return fit(base, Y, p, x0, fixed=fixed, **kw)


def fit_all(tasks, workers, cache=None, run=None):
    """The fits of `tasks` in order, each by run(task). With a cache file each finished fit is
    added to it at once, and a fit already in it is not run again, so an
    interrupted check continues where it stopped."""
    keys = [json.dumps([t[0], t[1], list(t[2]), sorted((t[3] or {}).items()),
                        sorted(t[4].items())]) for t in tasks]
    done = {}
    if cache is not None and Path(cache).exists():
        for line in Path(cache).read_text(encoding="utf8").splitlines():
            entry = json.loads(line)
            done[entry["key"]] = entry["fit"]
    run = _fit_task if run is None else run
    todo = [i for i, k in enumerate(keys) if k not in done]

    def keep(i, f):
        done[keys[i]] = f
        if cache is not None:
            with open(cache, "a", encoding="utf8", newline="\n") as h:
                h.write(json.dumps(dict(key=keys[i], fit=f)) + "\n")
    if workers <= 1:
        for i in todo:
            keep(i, run(tasks[i]))
    elif todo:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            jobs = {ex.submit(run, tasks[i]): i for i in todo}
            for job in as_completed(jobs):
                keep(jobs[job], job.result())
    return [done[k] for k in keys]


def _brief(f):
    return {k: f[k] for k in ("x", "chi2_total", "chi2", "n_data", "n_free", "at_bound",
                              "evaluations", "status")}


def xs(f):
    return tuple(f["x"][n] for n in NAMES)


def physical(f):
    x = f["x"]
    return dict(f6=10.0 ** x["log10_f6"], kappa=x["kappa"],
                quasar_scale=10.0 ** x["log10_quasar_scale"],
                island_radius_cmpc=10.0 ** x["log10_island_radius"],
                quasar_index=x["quasar_index"],
                helium_island_radius_cmpc=10.0 ** x["log10_helium_island_radius"],
                escape_fraction_at={str(z): min(1.0, 10.0 ** x["log10_f6"]
                                                * ((1 + z) / 7.0) ** x["kappa"]
                                                * math.exp(x.get("escape_curvature", 0.0)
                                                           * math.log((1 + z) / 7.0) ** 2))
                                    for z in (3, 4, 5, 6, 7, 8, 10)})


def helium_table(rei, u, data):
    """Model and measured He II rates, bin by bin."""
    d = HELIUM_DATA[data] if isinstance(data, str) else data
    he = helium_pulls(u, data)
    rows = [dict(z_low=r[0], z_high=r[1], measured=r[2], plus=r[3], minus=r[4],
                 model=1e15 * u.rates(_z_mid(r))["Gamma_HeII"], pull=v)
            for r, v in zip(d["rates"], he["rates"])]
    rows += [dict(z_low=r[0], z_high=r[1], upper_limit=r[2],
                  model=1e15 * u.rates(_z_mid(r))["Gamma_HeII"], pull=v)
             for r, v in zip(d["limits"], he["limits"])]
    for row in rows:
        row["Q_HeIII"] = rei.Q_HeIII(0.5 * (row["z_low"] + row["z_high"]))
    return dict(rows=rows, chi2_rates=sum(v * v for v in he["rates"]), n_rates=len(d["rates"]),
                chi2_limits=sum(v * v for v in he["limits"]), n_limits=len(d["limits"]))


def quasar_light(base, res):
    """The fitted 912 A emissivity (erg/s/Hz per comoving Mpc^3) beside the
    published ones, and the photons above 54.4 eV relative to Kulkarni et
    al. 2019 with index 1.70, for the best fit and for every profile point
    within 1 of the lowest chi2."""
    f = res["fit"]
    faint = base.replace(quasars="kulkarni2019_m21")
    rows = [dict(z=z, kulkarni2019_m18=base.epsilon_912(z), kulkarni2019_m21=faint.epsilon_912(z),
                 puchwein2019=p19_eps_quasars(z), fit=f["quasar_scale"] * base.epsilon_912(z))
            for z in (2.4, 3.0, 3.5, 4.0, 5.0)]

    def above(x):
        return 10.0 ** (x["log10_quasar_scale"] + _helium_light(x["quasar_index"])
                        - _helium_light(QUASAR_INDEX["Lusso et al. 2015"][0]))
    near = [above(pt["x"]) for prof in res["profiles"].values() for pt in prof["points"]
            if pt["chi2_total"] - f["chi2_total"] <= 1.0]
    return dict(emissivity_912=rows, photons_above_54eV=dict(
        fit=above(f["x"]), lowest_within_1=min(near + [above(f["x"])]),
        highest_within_1=max(near + [above(f["x"])]), points=len(near)))


def full_record(base, Y, p, rec, tanh, x, label, *, islands=True, **uv):
    """Every comparison at full resolution. islands=False gives the uniform
    fogs, for the earlier models. uv goes to from_sources, but for its spectrum,
    fields of the sources."""
    src = sf.sources(base, x).replace(quasar_alpha=float(x[4]), **(uv.pop("spectrum", None) or {}))
    rei = SourceReionization(src, helium_fraction=Y)
    kw = dict(island_radius_cmpc=10.0 ** x[3] if x[3] is not None else None)
    if not uv.get("count_helium"):
        kw["helium_island_radius_cmpc"] = 10.0 ** x[5] if x[5] is not None else None
    u, record = model_record(src, Y, p, rec, label, **kw, **uv)
    if uv.pop("count_photons", False):             # the fogs then take the same history
        rei = uv["reionization"] = u.reionization
    out = dict(
        uv_background=record,
        helium={k: helium_table(rei, u, k) for k in HELIUM_DATA},
        mfp228={f"{z:g}": u.mean_free_path(z)["228"] for z in (2.5, 3.0, 3.4)},
        reionization=dict(summary=sf.describe(rei, p),
                          neutral_fraction=sf.neutral_section(rei, tanh)),
        emissivity={k: dict(chi2=v["chi2"], n=v.get("n", len(v.get("rows", []))))
                    for k, v in sf.emissivity_section(src).items()},
        photons_at_2p4=dict(galaxies=src.n_dot_galaxies(2.4), quasars=src.n_dot_quasars(2.4),
                            quasars_above_54eV=src.n_dot_quasars(2.4, "He")))
    if islands:
        # gas ionized only as the volume finishes, as in source_fit_check
        plain = {k: v for k, v in uv.items() if k not in ("island_shrink", "island_history", "count_helium",
                                                          "helium_paths", "helium_split_ev")}
        _, fog = model_record(src, Y, p, rec, label + ", uniform fogs", **plain)
        out["gas_with_fog"] = _gas(fog)
    return out


def _gas(record):
    g = record["gas"]
    return dict(summary=g["summary"], T0=g["T0"], thermal_state=g["thermal_state"],
                temperature_data={k: {kk: v[kk] for kk in ("n", "chi2_T0", "chi2_gamma",
                                                           "mean_ratio_T0")}
                                  for k, v in g["temperature_data"].items()})


def _gas_task(task):
    """The two bounding gas histories of one fit: rates with islands (gas
    ionized by the first sources) and with the fogs (ionized at overlap)."""
    parameter_set, Y, x = task
    base, p = sf._context(parameter_set)
    rec = Recombination(base.bg, helium_fraction=Y)
    src = sf.sources(base, x).replace(quasar_alpha=float(x[4]))
    isl = dict(island_radius_cmpc=10.0 ** x[3], helium_island_radius_cmpc=10.0 ** x[5])
    return dict(first=_gas(model_record(src, Y, p, rec, "islands", **isl)[1]),
                overlap=_gas(model_record(src, Y, p, rec, "fogs")[1]))


def _full_task(task):
    parameter_set, Y, x, label, islands = task
    base, p = sf._context(parameter_set)
    return full_record(base, Y, p, Recombination(base.bg, helium_fraction=Y),
                       Reionization(base.bg, helium_fraction=Y), x, label, islands=islands)


def check(workers=1, cache=None):
    import camb
    import scipy
    p = sf.get_parameters(sf.PARAMETER_SET)
    base, _ = sf._context(sf.PARAMETER_SET)
    Y = bbn_helium(p)
    prev = read(Path(__file__).resolve().parents[1] / "runs" / "source_fit_check.json")
    x4 = tuple(prev["fit"]["x"][n] for n in sf.NAMES)
    lusso = QUASAR_INDEX["Lusso et al. 2015"][0]
    stevans = QUASAR_INDEX["Stevans et al. 2014"][0]
    starts = {"source fit, index 1.41": x4 + (stevans, 1.0)}
    starts.update({k: tuple(x4[i] if v is None else v for i, v in enumerate(x))
                   for k, x in EXTRA_STARTS.items()})
    res = dict(solver=SOLVER_VERSION, parameter_set=p.name, helium_mass_fraction=Y,
               helium_source=f"CAMB {camb.__version__} bbn table {BBN_TABLE}",
               environment=dict(python=platform.python_version(), platform=platform.platform(),
                                camb=camb.__version__, numpy=np.__version__,
                                scipy=scipy.__version__),
               fit_resolution=sf.FIT_RESOLUTION, fit_z_min=Z_MIN, parameters=list(NAMES),
               helium_data=HELIUM_DATA, systematic_dex=dict(plus=SYSTEMATIC_DEX[0],
                                                            minus=SYSTEMATIC_DEX[1]),
               limit_sigma=LIMIT_SIGMA, starts={k: list(v) for k, v in starts.items()})
    # the source fit, which saw no He II data: index 1.70, He II fog
    res["source_fit_at_fit_resolution"] = dict(
        x=list(x4) + [lusso, None],
        chi2=sf.chi2_sets(residuals(base, Y, p, x4 + (lusso, None), helium_fog=True)))

    def task(x0, fixed=None, **kw):
        return (sf.PARAMETER_SET, Y, tuple(x0), fixed, kw)

    t0 = time.time()

    def many(tasks, label):
        fits = fit_all(tasks, workers, cache)
        print(f"{time.time() - t0:.0f} s: {label}, {len(fits)} fits, lowest chi2 "
              f"{min(f['chi2_total'] for f in fits):.3f}", flush=True)
        return fits

    start_fits = many([task(x) for x in starts.values()], "starts")
    res["start_fits"] = {k: _brief(f) for k, f in zip(starts, start_fits)}
    pkeys = [(i, n, v) for i, n in enumerate(NAMES) for v in PROFILES[n]]

    def lowest(fits):
        return min(fits, key=lambda f: f["chi2_total"])

    def polish(found):
        cand = lowest(found)
        return lowest([many([task(xs(cand))], "polish")[0], cand])

    pass1 = many([task(xs(lowest(start_fits)), {i: v}) for i, _, v in pkeys],
                 "first profiles")
    best1 = polish(start_fits + pass1)
    # second pass: from the better of the neighbouring points, or the best fit
    second = []
    for j, (i, n, v) in enumerate(pkeys):
        near = [pass1[k] for k in (j - 1, j + 1) if 0 <= k < len(pkeys) and pkeys[k][1] == n]
        cand = lowest(near)
        inside = abs(cand["x"][n] - best1["x"][n]) < abs(v - best1["x"][n])
        second.append(task(xs(cand if inside else best1), {i: v}))
    pass2 = many(second, "second profiles")
    prof = [lowest([a, b]) for a, b in zip(pass1, pass2)]
    best = polish([best1] + prof)
    chi2_min = best["chi2_total"]
    res["search"] = dict(first_polish=_brief(best1), profile_points=len(pkeys),
                         improved_by_second_pass=sum(b["chi2_total"] < a["chi2_total"] - 1e-9
                                                     for a, b in zip(pass1, pass2)),
                         largest_improvement=max(a["chi2_total"] - b["chi2_total"]
                                                 for a, b in zip(pass1, pass2)))
    res["profiles"] = {}
    for n in NAMES:
        pts = [(v, f) for (_, m, v), f in zip(pkeys, prof) if m == n]
        res["profiles"][n] = dict(
            points=[dict(value=v, chi2_total=f["chi2_total"], x=f["x"]) for v, f in pts],
            interval_68=sf.interval([(v, f["chi2_total"]) for v, f in pts], best["x"][n],
                                    chi2_min, parabolic=True))
    res["fit"] = dict(best, **physical(best))
    xb = xs(best)

    variants = {
        "published quasar light": ({I_S: 0.0}, {}),
        "published light and index 1.70": ({I_S: 0.0, I_A: lusso}, {}),
        "quasars brighter than -21, published light": ({I_S: 0.0},
                                                       dict(quasars="kulkarni2019_m21")),
        "index 1.70 (Lusso et al. 2015)": ({I_A: lusso}, {}),
        "index 1.41 (Stevans et al. 2014)": ({I_A: stevans}, {}),
        "He II rates of Makan et al. 2022": (None, dict(helium="makan2022")),
        "He II rates below z = 3 only": (None, dict(helium_z_max=3.0)),
        "common systematic shift": (None, dict(common_shift=True)),
        "uniform He II fog": ({NAMES.index("log10_helium_island_radius"): 0.0},
                              dict(helium_fog=True)),
        "galaxy index 1": (None, dict(galaxy_alpha=1.0)),
        "galaxy index 3": (None, dict(galaxy_alpha=3.0)),
        "HM12 absorbers": (None, dict(absorbers="haardt_madau2012")),
    }
    vfits = many([task(xb, fixed, **kw) for fixed, kw in variants.values()], "variants")
    res["variants"] = {k: dict(_brief(f), **physical(f),
                               fixed={NAMES[i]: v for i, v in (fixed or {}).items()}, settings=kw)
                       for (k, (fixed, kw)), f in zip(variants.items(), vfits)}

    full = [(sf.PARAMETER_SET, Y, xb, "fit to the H I and He II forests", True),
            (sf.PARAMETER_SET, Y, x4 + (lusso, None), "source fit, without He II data", True),
            (sf.PARAMETER_SET, Y, (math.log10(0.2), 0.0, 0.0, None, lusso, None),
             "published sources", False)]
    recs = sf.fit_many(full, workers, run=_full_task)
    res["best"], res["source_fit"], res["published_sources"] = recs
    a = best["x"]["quasar_index"]
    iv = res["profiles"]["quasar_index"]["interval_68"]
    res["quasar_light"] = quasar_light(base, res)
    # do the forest temperatures choose between the indices the fit allows?
    pts = [pt for pt in res["profiles"]["quasar_index"]["points"]
           if pt["chi2_total"] - chi2_min <= 2.5]
    gas = sf.fit_many([(sf.PARAMETER_SET, Y, tuple(pt["x"][n] for n in NAMES)) for pt in pts],
                      workers, run=_gas_task)
    res["temperature_by_index"] = [dict(quasar_index=pt["value"], chi2_total=pt["chi2_total"],
                                        quasar_scale=10.0 ** pt["x"]["log10_quasar_scale"], **g)
                                   for pt, g in zip(pts, gas)]
    res["independent"] = dict(
        quasar_index={k: dict(index=v, sigma=s,
                              pull=(a - v) / math.hypot(s, (iv["upper"]["value"] - a) if v > a
                                                        else (a - iv["lower"]["value"])))
                      for k, (v, s) in QUASAR_INDEX.items()},
        escape_fraction_z3=dict(model=res["fit"]["escape_fraction_at"]["3"],
                                pahl2021=sf.PAHL2021["escape_fraction"],
                                sigma=sf.PAHL2021["sigma"]))
    return res


def replay(out, rtol=1e-6):
    """Recompute the pulls at the stored best fit and compare."""
    r = read(Path(out) / "helium_fit_check.json")
    base, p = sf._context(r["parameter_set"])
    f = r["fit"]
    got = residuals(base, r["helium_mass_fraction"], p, xs(f))
    if set(got) != set(f["pulls"]):
        raise ValueError("helium fit mismatch in the data sets")
    for k, vals in got.items():
        if len(vals) != len(f["pulls"][k]):
            raise ValueError(f"helium fit mismatch in the size of {k}")
        for i, (a, b) in enumerate(zip(vals, f["pulls"][k])):
            if not math.isclose(a, b, rel_tol=rtol, abs_tol=1e-9):
                raise ValueError(f"helium fit mismatch at {k}[{i}] ({a} vs {b})")
    others = [s["chi2_total"] for s in r["start_fits"].values()]
    others += [pt["chi2_total"] for prof in r["profiles"].values() for pt in prof["points"]]
    if f["chi2_total"] > min(others) + 1e-9:
        raise ValueError("the stored helium fit is not the lowest chi2 found")


def report(res):
    f = res["fit"]
    s = res["source_fit_at_fit_resolution"]["chi2"]
    print("source fit on all 36 points: chi2 %.1f" % sum(s.values()),
          {k: round(v, 1) for k, v in s.items()})
    for k, v in res["start_fits"].items():
        print("start", k, {a: round(b, 3) for a, b in v["x"].items()}, "chi2 %.3f" % v["chi2_total"])
    print("search", {k: v for k, v in res["search"].items() if k != "first_polish"})
    print("fit chi2 %.3f for %d points" % (f["chi2_total"], f["n_data"]),
          {k: round(v, 2) for k, v in f["chi2"].items()})
    print("   ", {k: round(f[k], 3) for k in ("f6", "kappa", "quasar_scale", "island_radius_cmpc",
                                              "quasar_index", "helium_island_radius_cmpc")},
          {k: round(v, 3) for k, v in f["escape_fraction_at"].items()}, f["at_bound"])
    for n, prof in res["profiles"].items():
        iv = prof["interval_68"]
        print("   profile", n, [(pt["value"], round(pt["chi2_total"], 2)) for pt in prof["points"]],
              "68%%: %.3f%s .. %.3f%s" % (iv["lower"]["value"], "" if iv["lower"]["closed"] else " (open)",
                                          iv["upper"]["value"], "" if iv["upper"]["closed"] else " (open)"))
    for k, v in res["variants"].items():
        print("variant", k, "chi2 %.2f (%d)" % (v["chi2_total"], v["n_data"]),
              {a: round(v[a], 3) for a in ("f6", "kappa", "quasar_scale", "island_radius_cmpc",
                                           "quasar_index", "helium_island_radius_cmpc")},
              {a: round(b, 1) for a, b in v["chi2"].items()}, v["at_bound"])
    for key in ("best", "source_fit", "published_sources"):
        b = res[key]
        s = b["reionization"]["summary"]
        print(key, "tau %.4f" % s["tau"], "z_HII_full %.3f" % s["z_HII_full"],
              "He III half %.3f full %.3f" % (s["z_HeIII_half"], s["z_HeIII_full"]))
        for d, h in b["helium"].items():
            print("   ", d, "chi2 %.1f (%d) limits %.2f (%d)" % (
                h["chi2_rates"], h["n_rates"], h["chi2_limits"], h["n_limits"]),
                [(round(0.5 * (r["z_low"] + r["z_high"]), 2), round(r["model"], 2),
                  round(r["pull"], 2)) for r in h["rows"]])
        d = b["uv_background"]["data"]
        print("    Gamma_HI", {k: (round(v["chi2"], 1), v["n"], round(v["mean_log10_ratio"], 3))
                               for k, v in d["Gamma_HI"].items()})
        print("    mfp", {k: (round(v["chi2"], 1), v["n"]) for k, v in d["mean_free_path"].items()},
              "228 A", b["mfp228"])
        print("    emissivity", {k: (round(v["chi2"], 1), v["n"]) for k, v in b["emissivity"].items()})
        for name, g in (("gas", b["uv_background"]["gas"]), ("gas with fog", b.get("gas_with_fog"))):
            if g:
                print("   ", name, {k: round(v) for k, v in g["T0"].items()},
                      {k: (round(v["chi2_T0"], 1), v["n"], round(v["mean_ratio_T0"], 3))
                       for k, v in g["temperature_data"].items()})
        print("    photons at 2.4", b["photons_at_2p4"])
    print("quasar light", res["quasar_light"])
    for row in res["temperature_by_index"]:
        print("index %.2f factor %.2f chi2 %.2f" % (row["quasar_index"], row["quasar_scale"],
                                                    row["chi2_total"]),
              {h: ([round(row[h]["T0"][z]) for z in ("2.0", "3.0", "4.0")],
                   {k: (round(v["chi2_T0"], 1), round(v["mean_ratio_T0"], 2))
                    for k, v in row[h]["temperature_data"].items()}) for h in ("first", "overlap")})
    print("independent", res["independent"])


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
    write(args.out / "helium_fit_check.json", res)
    report(res)
    print(f"{time.time() - t0:.0f} s with {args.workers} workers")


if __name__ == "__main__":
    main()
