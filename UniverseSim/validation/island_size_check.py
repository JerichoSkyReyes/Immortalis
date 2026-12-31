"""How large are the last patches of neutral gas, and when are they gone?

photon_count_check gave all neutral gas between galaxies one size, fitted to the
data. Its last percent then lasted until z = 5. Here a box in which the light of
the fitted sources ionizes the gas (island_box) says how large the patches are
at each stage, how many atoms they hold and how much of the ionized gas lies
open to the light. The solver takes these as island_history, and the sources and
clouds are fitted again to the data of photon_count_check. The size of the
islands is then no longer a free number.

The box needs the sources and clouds of a fit, and the fit needs the box. The
check goes round: box with the last fit, fit, box with that fit, all fits below,
and once more the box with the final fit, which is compared with the solver.

  box         sizes from four boxes of 300 comoving Mpc in each round, and how
              they change with the cells, the halos, the density and the steps
  steps       the last fit's sources with one property of the box at a time
  ladder      the fits: one size, sizes of the box, sizes of the box times a
              free number
  profiles    kappa and the size of the islands held at other values
  variants    other islands, data, clouds and sources
  models      the best fit at full resolution against data that were not fitted

    python -m validation.island_size_check --cache FILE    # about an hour, 4 workers

ISLAND_SIZES.md holds the results.
"""
import argparse
import math
import os
from pathlib import Path
import platform
import time

import numpy as np

from immortalis.uv_background import SOLVER_VERSION, _FOUR_PI, _H_ERG, _MPC_CM as MPC_CM
from . import gas_cloud_check as gc
from . import helium_fit_check as hf
from . import island_box as ib
from . import photon_count_check as pc
from . import rate_shape_check as rs
from . import small_cloud_check as sc
from . import source_fit_check as sf
from .qualification import read, write

NAMES, SPACE, I_LATE, Z_LATE, XI, LEVELS = pc.NAMES, pc.SPACE, pc.I_LATE, pc.Z_LATE, pc.XI, pc.LEVELS
I_R, I_K = NAMES.index("log10_island_radius"), NAMES.index("kappa")
residuals, xs, date = pc.residuals, pc.xs, pc.date
# What simulations found for the sizes of the last neutral patches, comoving Mpc.
# Mean distance to the edge from inside, except for Xu et al.
PUBLISHED = {
    "Giri et al. 2024": dict(             # Fig. 5 and Sect. 3.2, 298 Mpc box, two sink models
        neutral=1e-4, mean=(3.2, 3.6), largest=20.0, largest_at_1e_3=40.0),
    "Giri et al. 2019": dict(neutral=(0.05, 0.10), peak=10.0),    # Fig. 4, 714 Mpc box
    "Xu et al. 2017": dict(neutral=(0.16, 0.10, 0.014), scale=10.0),   # 200 / h Mpc box
    # dates of hydrogen reionization in simulations fitted to the Lyman-alpha forest
    "Keating et al. 2019": dict(half=6.7, end=5.2),               # Sect. 3, 99.9% ionized
    "Maity et al. 2026": dict(end=5.4),                           # the closest of six models
    "Hashemi et al. 2026": pc.PUBLISHED["Hashemi et al. 2026"],
}
# Neutral share of space that is not fitted: (z, share, 1 sigma, kind, source).
# Zhu et al. 2022, Sect. 3.3: upper limits from dark gaps in the Lyman-beta
# forest; Zhu et al. 2024: lower limit from damping wings at their edges;
# Spina et al. 2024 as in early_path_check.
LIMITS = (
    (5.55, 0.05, 0.04, "at most", "Zhu et al. 2022"),
    (5.75, 0.17, 0.05, "at most", "Zhu et al. 2022"),
    (5.95, 0.29, 0.09, "at most", "Zhu et al. 2022"),
    (5.8, 0.061, 0.039, "at least", "Zhu et al. 2024"),
    (5.6, 0.19, 0.07, "value", "Spina et al. 2024"),
)


# -- the box ---------------------------------------------------------------------
SEEDS = (1, 2, 3, 4)
MAIN = dict(size=300.0, cells=192)
COARSE = dict(size=300.0, cells=96, noise_cells=192)               # the same large structures
SMALL = dict(size=150.0, cells=96, noise_cells=192)
Z_TABLE = (12.0, 10.0, 9.0, 8.0, 7.5, 7.0, 6.5, 6.2, 6.0, 5.8, 5.6, 5.5, 5.4, 5.3)
SIZE_LEVELS = (0.5, 0.3, 0.16, 0.1, 0.05, 0.014, 0.01, 1e-3, 3e-4)
SIZES = ("distance_edge", "radius_edge", "light_beside", "density_neutral")
# name: (its settings, the settings it is compared with)
BOX_VARIANTS = {
    "cells twice as wide": (COARSE, MAIN),
    "cells half as wide, small box": (dict(size=150.0, cells=192), SMALL),
    "small box": (SMALL, MAIN),
    "sources in halos above 1e10 suns": (dict(COARSE, halo_mass=1e10), COARSE),
    "sources in halos above 1e8 suns": (dict(COARSE, halo_mass=1e8), COARSE),
    "gas as clumpy as at z = 9": (dict(COARSE, z_density=9.0), COARSE),
    "clouds do not answer to the light": (dict(COARSE, xi=0.0), COARSE),
    "steps half as long": (dict(COARSE, step=0.05, share=0.06), COARSE),
    "24 directions": (dict(COARSE, rays=24), COARSE),
}


SLICES = (0.5, 0.3, 0.1, 0.01)     # neutral shares of space whose middle plane is kept


def _plane(neutral):
    """The middle plane of the box as one hexadecimal number for each row."""
    n = neutral.shape[0]
    return ["%0*x" % ((n + 3) // 4, int("".join("1" if v else "0" for v in row), 2))
            for row in neutral[n // 2]]


def mean_rows(base, Y, x, kw):
    """The fitted model as the box needs it (island_box.Model), one row per
    step of the solver between z = 4 and 16."""
    late = pc.answer(base, Y, x, kw["xi"], kw["quasars"], pc._uv(kw))[0]
    u = rs.background(base, Y, x, kw["quasars"], clouds=sc.clouds(x[:len(sc.NAMES)]), z_min=4.0,
                      absorber_late=late, **pc._uv(kw))[2]
    reference, rows = u.rates(Z_LATE)["Gamma_HI"], []
    for k in range(u.k_min + 2, u.K):
        z = u.z[k]
        if z > 16.0:
            break
        b, n = u.photon_budget(z), u.n_H0 * (1.0 + z) ** 3
        light = _FOUR_PI / _H_ERG * sum(j * w for j, w in zip(u.J[k], u.w["HI"])) / n * (1.0 + z) / MPC_CM
        net = b["clouds_hydrogen"] + b["clouds_helium"] - b["returned"] + b["redshifted"]
        answer = (u.rates(z)["Gamma_HI"] / reference) ** -kw["xi"] if z > Z_LATE else 1.0
        rows.append(dict(z=z, H=u.bg.H(1.0 / (1.0 + z)), emitted=b["emitted"], light=light,
                         clouds=net / (light * b["Q_HII"] * u._open(1.0 - b["Q_HII"])),
                         answer=min(max(answer, 1.0), ib.RESPONSE_MAX)))
    return rows


KEYS = ("z",) + ib.Model.KEYS


def _box(task, edges=None):
    """One box: what the solver needs at each level, and its sizes. edges(matter, cell) gives
    what island_box.run calls at each step with the light at the edges."""
    parameter_set, Y, rows, _, o = task
    _, p = sf._context(parameter_set)
    model = ib.Model([dict(zip(KEYS, r)) for r in rows], 1.0 + Y / (4.0 * (1.0 - Y)), o.get("xi", XI))
    k, power = ib.linear_power(p, Y)
    small = ib.spread(k, power, ib.halo_radius(o.get("halo_mass", ib.HALO_MASS), p.omega_b + p.omega_cdm))
    matter = ib.Matter(ib.density_field(k, power, o["size"], o["cells"], o["seed"], o.get("noise_cells")),
                       small, o.get("z_density", ib.Z_DENSITY))
    left, planes = list(SLICES if o.get("slices") else ()), []

    def watch(z, x, neutral):
        while left and x <= left[0]:
            left.pop(0)
            planes.append(dict(z=z, neutral=x, rows=_plane(neutral)))
    out = ib.run(model, matter, o["size"], seed=o["seed"], step=o.get("step", ib.STEP),
                 share=o.get("share", ib.SHARE), rays=o.get("rays", ib.DIRECTIONS), watch=watch,
                 edges=edges and edges(matter, o["size"] / o["cells"]))
    ln = [math.log(max(r["x"], 1e-9)) for r in out[::-1]]
    z = [r["z"] for r in out[::-1]]
    made = sum(r["made"] for r in out)
    used = sum(r["neutral"] + r["passed_on"] + r.get("clouds", 0.0) + r.get("in_flight", 0.0) for r in out)
    more = dict(planes=planes) if planes else {}
    return dict(more, levels=[ib.at_level(out, x) for x in ib.X_LEVELS],
                dates={f"{v:g}": ib.when(out, v) for v in LEVELS},
                neutral=[float(np.interp(v, z, [r["x"] for r in out[::-1]])) for v in Z_TABLE],
                sizes={n: [float(np.interp(math.log(x), ln, [r.get(n, 0.0) for r in out[::-1]]))
                           for x in SIZE_LEVELS] for n in SIZES},
                density_spread=float(matter.density.std()), steps=len(out), photons_found=used / made)


def box_tasks(name, Y, rows, settings, seeds):
    flat = [[r[k] for k in KEYS] for r in rows]
    return [(name, Y, flat, {}, dict(settings, seed=s)) for s in seeds]


def average(runs):
    """The mean of several boxes, and the scatter of its radius from box to box."""
    r0, table = ib.history([r["levels"] for r in runs])
    radii = np.array([[v[1] for v in r["levels"]] for r in runs])
    return dict(radius_cmpc=r0, history=[list(t) for t in table],
                scatter=[float(np.std(np.log(radii[:, i]), ddof=1)) if len(runs) > 1 else None
                         for i in range(radii.shape[1])],
                dates={k: float(np.mean([r["dates"][k] for r in runs])) for k in runs[0]["dates"]},
                neutral=np.mean([r["neutral"] for r in runs], axis=0).tolist(),
                sizes={n: np.mean([r["sizes"][n] for r in runs], axis=0).tolist() for n in SIZES},
                photons_found=[min(r["photons_found"] for r in runs), max(r["photons_found"] for r in runs)],
                density_spread=float(np.mean([r["density_spread"] for r in runs])),
                runs=[dict(levels=r["levels"], dates=r["dates"], steps=r["steps"]) for r in runs])


def scaled(main, other, reference):
    """The main history changed by the ratio of two others."""
    out = []
    for a, b, c in zip(main["history"], other["history"], reference["history"]):
        x = a[0]
        out.append((x, a[1] * b[1] / c[1], 1.0 if x == 1.0 else a[2] * b[2] / c[2],
                    min(a[3] * b[3] / c[3], 1.0)))
    return main["radius_cmpc"] * other["radius_cmpc"] / reference["radius_cmpc"], tuple(out)


def table_of(box):
    return box["radius_cmpc"], tuple(map(tuple, box["history"]))


# -- the check -------------------------------------------------------------------
RADIUS_FACTORS = (0.5, 0.7, 1.4, 2.0)


def check(workers=1, cache=None):
    from concurrent.futures import ProcessPoolExecutor
    import camb
    import scipy
    p = sf.get_parameters(sf.PARAMETER_SET)
    base, _ = sf._context(sf.PARAMETER_SET)
    last = read(Path(__file__).resolve().parents[1] / "runs" / "photon_count_check.json")
    Y, x_prev = last["helium_mass_fraction"], xs(last["fit"])
    still = {sc.I_HE: x_prev[sc.I_HE], sc.I_CURVE: 0.0, I_LATE: 0.0}
    kw = dict(quasars="kulkarni2019_m21", tau="desi", xi=XI)
    res = dict(solver=SOLVER_VERSION, parameter_set=p.name, helium_mass_fraction=Y,
               environment=dict(python=platform.python_version(), platform=platform.platform(),
                                camb=camb.__version__, numpy=np.__version__,
                                scipy=scipy.__version__),
               fit_resolution=sf.FIT_RESOLUTION, fit_z_min=hf.Z_MIN, parameters=list(NAMES),
               z_late=Z_LATE, xi=XI, published=PUBLISHED, z_table=list(Z_TABLE),
               size_levels=list(SIZE_LEVELS), levels=list(ib.X_LEVELS),
               box_settings=dict(MAIN, seeds=list(SEEDS), halo_mass=ib.HALO_MASS,
                                 z_density=ib.Z_DENSITY, step=ib.STEP, share=ib.SHARE,
                                 rays=ib.DIRECTIONS))
    t0 = time.time()

    def say(text):
        print(f"{time.time() - t0:.0f} s: {text}", flush=True)

    def boxes(groups):
        """{name: runs} of {name: (rows, settings, seeds)}, largest first."""
        tasks = [(n, t) for n, (rows, o, seeds) in groups.items()
                 for t in box_tasks(sf.PARAMETER_SET, Y, rows, o, seeds)]
        tasks.sort(key=lambda t: -t[1][4]["cells"])
        got = hf.fit_all([t for _, t in tasks], workers, cache, run=_box)
        out = {n: [g for (m, _), g in zip(tasks, got) if m == n] for n in groups}
        say("boxes " + ", ".join(f"{n} {average(b)['radius_cmpc']:.2f} Mpc" for n, b in out.items()))
        return out

    # (x, fixed, settings, history), history = (radius, table) or None
    def task(x, fixed, k, history=None, free_radius=False):
        x, fixed, k = list(map(float, x)), dict(fixed), dict(k)
        if history is not None:
            k["history"] = history[1]
            if not free_radius:
                x[I_R] = fixed[I_R] = math.log10(history[0])
        return sf.PARAMETER_SET, Y, tuple(x), fixed, k

    def many(tasks, label):
        fits = hf.fit_all(tasks, workers, cache, run=pc._run)
        say(f"{label}, {len(fits)} fits, lowest chi2 {min(f['chi2_total'] for f in fits):.3f}")
        return fits

    def lowest(fits):
        return min(fits, key=lambda f: f["chi2_total"])

    def each(run, jobs):
        if workers > 1:
            with ProcessPoolExecutor(max_workers=workers) as ex:
                return list(ex.map(run, jobs))
        return [run(j) for j in jobs]

    def short(f, t, name):
        out = dict(hf._brief(f), **hf.physical(f))
        out["fixed"] = {NAMES[i]: v for i, v in t[3].items()}
        out["settings"] = dict({k: v for k, v in t[4].items() if k != "history"}, history=name)
        return out

    # box, fit, box
    first = average(boxes({"last fit": (mean_rows(base, Y, x_prev, kw), MAIN, SEEDS)})["last fit"])
    fit1 = many([task(x_prev, still, kw, table_of(first))], "first round")[0]
    rows = mean_rows(base, Y, xs(fit1), dict(kw, history=table_of(first)[1]))
    settings = {n: (rows, o, SEEDS if n == "cells twice as wide" else SEEDS[:2])
                for n, (o, _) in BOX_VARIANTS.items()}
    got = boxes({"main": (rows, MAIN, SEEDS), **settings})
    main_box = average(got["main"])
    res["box"] = dict(rounds=[first, main_box], variants={})
    histories = {"box": table_of(main_box)}
    for n, (_, against) in BOX_VARIANTS.items():
        beside = got["main" if against is MAIN else "small box" if against is SMALL
                     else "cells twice as wide"]
        mine, ref = average(got[n]), average(beside[:len(got[n])])  # the same seeds
        histories[n] = scaled(main_box, mine, ref)
        res["box"]["variants"][n] = dict(mine, reference=dict(
            radius_cmpc=ref["radius_cmpc"], history=ref["history"], dates=ref["dates"]))

    # what each property does to the last fit's sources
    r0, table = histories["box"]
    r_last, flat = 10.0 ** x_prev[I_R], ((1e-3, 1.0, 1e-3, 1.0), (1.0, 1.0, 1.0, 1.0))
    parts = {
        "one size, as fitted before": (r_last, flat),
        "sizes of the box": (r0, tuple((x, r, x, 1.0) for x, r, _, _ in table)),
        "and their thin gas": (r0, tuple((x, r, m, 1.0) for x, r, m, _ in table)),
        "and the light kept in small bubbles": (r0, table),
    }
    jobs = [task(x_prev, still, kw, h) for h in parts.values()]
    chi = [sum(v * v for q in residuals(base, Y, p, t[2], **t[4]).values() for v in q) for t in jobs]
    res["steps"] = {n: dict(d, chi2_total=c, radius_cmpc=h[0]) for (n, h), d, c in zip(
        parts.items(), each(pc._dates, [(t[0], t[1], t[2], t[4]) for t in jobs]), chi)}

    # the fits
    x1, main = xs(fit1), histories["box"]
    begin = {
        "from the first round": x1,
        "from few early photons": x1[:I_K] + (0.5,) + x1[I_K + 1:],
        "from many early photons": x1[:I_K] + (3.0,) + x1[I_K + 1:],
    }
    other = {"free": task(x1, still, kw, main, free_radius=True)}
    tasks = [task(x, still, kw, main) for x in begin.values()] + list(other.values())
    fits = many(tasks, "starts and a free size")
    starts, free_fit = fits[:len(begin)], fits[-1]
    best = lowest(starts)
    fixed = tasks[0][3]
    names_free, cov = gc._curvature(task(xs(best), still, kw, main), residuals, SPACE)
    points = gc.profile_starts(xs(best), names_free, cov, ("kappa",), SPACE)
    prof_k = many([task(x, {**still, I_K: v}, kw, main) for _, v, x in points], "profile of kappa")
    cand = lowest([best] + prof_k)
    if cand is not best:
        best = lowest([many([task(xs(cand), still, kw, main)], "polish")[0], cand])
        best = dict(best, n_free=len(NAMES) - len(fixed), fixed={NAMES[i]: v for i, v in fixed.items()})
    xm = xs(best)
    radii = [(r0 * f, table) for f in RADIUS_FACTORS]
    prof_r = many([task(xm, still, kw, h) for h in radii], "other sizes")
    say("best chi2 %.3f, free size %.3f at %.1f Mpc" % (
        best["chi2_total"], free_fit["chi2_total"], 10.0 ** free_fit["x"]["log10_island_radius"]))
    open_all = (r0, tuple((x, r, m, 1.0) for x, r, m, _ in table))
    heavy, cells = "sources in halos above 1e10 suns", "cells half as wide, small box"
    variants = {
        # the islands
        heavy: (kw, heavy),
        cells: (kw, cells),
        "all ionized gas open": (kw, open_all),
        # neutral gas, clouds and paths
        "neutral gas as Spina et al. 2024": (dict(kw, neutral="spina2024"), "box"),
        "McGreer et al. 2015's limits": (dict(kw, neutral=None), "box"),
        "clouds answer with half the power": (dict(kw, xi=0.33), "box"),
        "Zhu et al. 2023's paths": (dict(kw, paths="zhu2023"), "box"),
        "without the counts of thick clouds": (dict(kw, counts=False), "box"),
        # sources and rates
        "Shen et al. 2020": (dict(kw, quasars="shen2020"), "box"),
        "galaxy index 1": (dict(kw, galaxy_alpha=1.0), "box"),
        "without Gaikwad et al. 2023": (dict(kw, drop=("Gaikwad2023", "Gaikwad2023_late")), "box"),
    }
    vt = [task(xm, still, k, h if isinstance(h, tuple) else histories[h]) for k, h in variants.values()]
    vfits = many(vt, "variants")
    res["starts"] = [short(f, t, "box") for f, t in zip(starts, tasks)]
    res["fit"] = dict(best, **hf.physical(best), settings=dict(kw, history="box"))
    res["ladder"] = {
        "one size": last["ladder"]["clouds answer to the light"],
        "sizes of the box": short(best, tasks[0], "box"),
        "sizes of the box times a free number": short(free_fit, tasks[-1], "box")}
    res["variants"] = {n: short(f, t, h if isinstance(h, str) else "open") for f, t, (n, (_, h))
                       in zip(vfits, vt, variants.items())}
    histories["open"] = open_all
    res["histories"] = {n: dict(radius_cmpc=h[0], history=[list(v) for v in h[1]])
                        for n, h in histories.items() if n in ("box", "open", heavy, cells)}
    res["parabolic_errors"] = {NAMES[i]: math.sqrt(cov[j, j]) for j, i in enumerate(names_free)}
    jobs = [(xs(best), dict(kw, history=table)), (xs(free_fit), dict(kw, history=table))]
    jobs += [(xs(f), t[4]) for f, t in zip(vfits, vt)]
    jobs += [(xs(f), dict(kw, history=table)) for f in prof_k + prof_r]
    when = each(pc._dates, [(sf.PARAMETER_SET, Y, x, k) for x, k in jobs])
    main_when = when[0]
    res["ladder"]["sizes of the box"]["when"] = main_when
    res["ladder"]["sizes of the box times a free number"]["when"] = when[1]
    for n, d in zip(variants, when[2:]):
        res["variants"][n]["when"] = d
    rest = when[2 + len(variants):]
    res["profiles"] = {}
    for n, pts in (("kappa", list(zip([v for _, v, _ in points], prof_k, rest))),
                   ("log10_island_radius", list(zip([math.log10(h[0]) for h in radii], prof_r,
                                                    rest[len(prof_k):])))):
        pts = sorted(pts + [(best["x"][n], best, main_when)], key=lambda t: t[0])
        res["profiles"][n] = dict(
            points=[dict(value=v, chi2_total=f["chi2_total"], x=f["x"], dates=d["dates"],
                         neutral_5p6=d["neutral"]["5.6"]) for v, f, d in pts],
            interval_68=sf.interval([(v, f["chi2_total"]) for v, f, _ in pts], best["x"][n],
                                    best["chi2_total"], parabolic=True) if n == "kappa" else None)
    say("dates")

    # the box with the final fit, beside the solver
    kh = dict(kw, history=table)
    rows = mean_rows(base, Y, xm, kh)
    got = boxes({"drawn": (rows, dict(MAIN, slices=True), SEEDS[:1]), "final fit": (rows, MAIN, SEEDS[1:])})
    final = average(got["drawn"] + got["final fit"])
    res["box"]["rounds"].append(final)
    res["box"]["planes"] = dict(size=MAIN["size"], cells=MAIN["cells"], planes=got["drawn"][0]["planes"])
    with ProcessPoolExecutor(max_workers=workers) as ex:
        full = ex.submit(pc._full, (sf.PARAMETER_SET, Y, xm, "sizes of the box", kh))
        res["numerics"] = list(ex.map(pc._numerics, [(sf.PARAMETER_SET, Y, xm, kh, r) for r in (210, 140, 70)]))
        res["models"] = {"sizes of the box": full.result()}
    late = pc.answer(base, Y, xm, XI, kw["quasars"], pc._uv(kh))[0]
    u = rs.background(base, Y, xm, kw["quasars"], clouds=sc.clouds(xm[:len(sc.NAMES)]), z_min=4.0,
                      absorber_late=late, **pc._uv(kh))[2]
    res["agreement"] = dict(z=list(Z_TABLE), solver=[u.x_HI(z) for z in Z_TABLE], box=final["neutral"],
                            dates=dict(solver={f"{v:g}": date(u.x_HI, v, 4.2) for v in LEVELS},
                                       box=final["dates"]))
    o = rs.background(base, Y, x_prev, kw["quasars"], clouds=sc.clouds(x_prev[:len(sc.NAMES)]), z_min=4.0,
                      absorber_late=pc.answer(base, Y, x_prev, XI, kw["quasars"])[0], count_photons=True)[2]
    res["limits"] = [dict(z=z, value=v, sigma=e, kind=k, source=n, model=u.x_HI(z), one_size=o.x_HI(z))
                     for z, v, e, k, n in LIMITS]
    say("full-resolution model")
    return res


def settings(r, f):
    """The options of pc.residuals for a stored fit."""
    k = dict(f["settings"])
    k["history"] = tuple(map(tuple, r["histories"][k["history"]]["history"]))
    return k


def replay(out, rtol=1e-6):
    """Recompute the pulls at the stored fit and the table of the box that it
    uses, and compare."""
    r = read(Path(out) / "island_size_check.json")
    base, p = sf._context(r["parameter_set"])
    f, b = r["fit"], r["box"]["rounds"][1]
    r0, table = ib.history([q["levels"] for q in b["runs"]], r["levels"])
    stored = r["histories"]["box"]
    if not math.isclose(r0, stored["radius_cmpc"], rel_tol=1e-9) or not np.allclose(
            table, stored["history"], rtol=1e-9):
        raise ValueError("the sizes of the islands do not follow from the boxes")
    if not math.isclose(f["x"]["log10_island_radius"], math.log10(r0), rel_tol=1e-9):
        raise ValueError("the fit does not use the radius of the boxes")
    got = residuals(base, r["helium_mass_fraction"], p, xs(f), **settings(r, f))
    if {k: len(v) for k, v in got.items()} != {k: len(v) for k, v in f["pulls"].items()}:
        raise ValueError("island size mismatch in the data sets")
    for k, vals in got.items():
        for i, (a, c) in enumerate(zip(vals, f["pulls"][k])):
            if not math.isclose(a, c, rel_tol=rtol, abs_tol=1e-6):
                raise ValueError(f"island size mismatch at {k}[{i}] ({a} vs {c})")
    others = [s["chi2_total"] for s in r["starts"]]
    others += [pt["chi2_total"] for pt in r["profiles"]["kappa"]["points"]]
    if f["chi2_total"] > min(others) + 1e-9:
        raise ValueError("the stored fit is not the lowest chi2 found")


def report(res):
    two = lambda d: {k: v and round(v, 2) for k, v in d.items()}

    def box(label, b):
        print("box", label, "R %.2f" % b["radius_cmpc"], two(b["dates"]),
              " ".join("%g:%.1f/%.3g/%.2f" % (x, r * b["radius_cmpc"], m, w) for x, r, m, w in b["history"]))

    def line(label, f):
        x = f["x"]
        print(label, "chi2 %.2f (%d, %d free)" % (f["chi2_total"], f["n_data"], f["n_free"]),
              {k: round(f[k], 3) for k in ("f6", "kappa", "quasar_scale", "island_radius_cmpc",
                                           "quasar_index")}, "f3 %.3f" % f["escape_fraction_at"]["3"],
              "small %.3f %.2f near %.3f %.2f thick %.3f %.2f" % tuple(
                  x[NAMES[i]] for i in (sc.I_DEX, sc.I_SLOPE, sc.I_NDEX, sc.I_NSLOPE, sc.I_TDEX,
                                        sc.I_TSLOPE)), {k: round(v, 2) for k, v in f["chi2"].items()},
              f["at_bound"])
        when(f["when"])

    def when(d):
        print("   ", two(d["dates"]), {k: round(v, 4) for k, v in d["neutral"].items()}, "tau %.4f" % d["tau"],
              "paths", [round(r["model"], 2) for r in d["paths"]],
              {k: round(v, 3) for k, v in d["gamma12"].items()})
    for label, b in zip(("last fit", "first round", "final fit"), res["box"]["rounds"]):
        box(label, b)
        print("    scatter", [round(v, 2) for v in b["scatter"]], "photons", b["photons_found"])
        for n, v in b["sizes"].items():
            print("   ", n, dict(zip(map(str, res["size_levels"]), (round(q, 2) for q in v))))
    for n, b in res["box"]["variants"].items():
        box(n, b)
        box("    against", b["reference"])
    a = res["agreement"]
    for z, s, b in zip(a["z"], a["solver"], a["box"]):
        print("    z %.1f solver %.4f box %.4f" % (z, s, b))
    print("   ", {k: two(v) for k, v in a["dates"].items()})
    for q in res["limits"]:
        print("    z %.2f %s %.3f +- %.3f model %.4f one size %.4f" % tuple(
            q[k] for k in ("z", "kind", "value", "sigma", "model", "one_size")), q["source"])
    for n, s in res["steps"].items():
        print("step", n, "chi2 %.2f R %.2f" % (s["chi2_total"], s["radius_cmpc"]))
        when(s)
    for group in ("ladder", "variants"):
        for n, f in res[group].items():
            line(n, f)
    print("starts", [round(s["chi2_total"], 3) for s in res["starts"]])
    print("errors", {k: round(v, 3) for k, v in res["parabolic_errors"].items()})
    for n, prof in res["profiles"].items():
        print("profile", n, [(round(q["value"], 3), round(q["chi2_total"], 2), round(q["neutral_5p6"], 4),
                              two(q["dates"])) for q in prof["points"]], prof["interval_68"])
    for r in res["numerics"]:
        print("resolution", r["resolution"], two(r["dates"]), round(r["neutral_5p6"], 4))
    m = res["models"]["sizes of the box"]
    b = m["photons_counted"]
    print("dates", m["dates"], "per hydrogen", b["emitted_per_hydrogen"], "per baryon", b["emitted_per_baryon"])
    for r in b["rows"]:
        print("   ", {k: round(v, 3) for k, v in r.items()})
    pc.ep.report_model(m)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("runs"))
    ap.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1),
                    help="processes for the boxes and fits (default: up to 4)")
    ap.add_argument("--cache", type=Path,
                    help="keep finished boxes and fits in this file and continue from it after an interruption")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    res = check(max(1, args.workers), args.cache)
    write(args.out / "island_size_check.json", res)
    report(res)
    print(f"{time.time() - t0:.0f} s with {args.workers} workers")


if __name__ == "__main__":
    main()
