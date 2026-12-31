"""How much heat does the light of the first galaxies leave in the gas?

Since rate_temperature_check the fits have assumed that hydrogen has 20,000 K when the edge of
an ionized region has passed it, and with the number free they ask for about 15,000 K. This check
calculates the heat instead (front_heat), from the light that reaches the edges in the box
of island_box, and fits the model again with it.

  solver    against the formula that D'Aloisio et al. 2019 fitted to theirs, and with other steps,
            cells and bins of the light
  boxes     how much light the gas sees that is ionized at the moment, over the mean light in the
            ionized gas, also with other cells, directions, steps and galaxies
  fit       helium_spectra_check with the calculated heat. Each trial model gives it from
            its own light at every date, so nothing new is free
  variants  a free factor on the heat, other light of the galaxies, each set of measured
            temperatures left out

Run from UniverseSim/:

    python -m validation.front_heat_check --out runs --workers 4

--cache FILE keeps every finished box and fit, so that a stopped run goes on where it was.
"""
import argparse
import json
import math
import os
from pathlib import Path
import platform
import time

import numpy as np

from immortalis.uv_background import SOLVER_VERSION
from . import front_heat as fh
from . import gas_cloud_check as gc
from . import helium_end_check as he
from . import helium_fit_check as hf
from . import helium_spectra_check as hx
from . import island_size_check as iz
from . import rate_temperature_check as rt
from . import source_fit_check as sf
from .fast_solver import fast
from .igm_check import T0_DATA, temperature_data
from .island_size_check import MPC_CM
from .qualification import read, write

LAST = "helium_spectra_check.json"
UNIT = 2.0                                   # front_temperature that stands for the calculated heat itself
SPEEDS = (100.0, 300.0, 1000.0, 3000.0, 10000.0, 30000.0)          # km/s, within the fit of D'Aloisio et al. 2019
FINE = dict(size=150.0, cells=192)           # 0.78 comoving Mpc
SMALL = iz.SMALL                             # the same box with cells of 1.56 Mpc
# name: (settings, seeds, the box that it is compared with)
BOXES = {
    "main": (FINE, iz.SEEDS, None),
    "box of the islands": (iz.MAIN, (1,), None),
    "cells of 1.56 Mpc": (SMALL, (1, 2), None),
    "24 directions": (dict(SMALL, rays=24), (1, 2), "cells of 1.56 Mpc"),
    "steps half as long": (dict(SMALL, step=0.05, share=0.06), (1, 2), "cells of 1.56 Mpc"),
    "sources in halos above 1e10 suns": (dict(SMALL, halo_mass=1e10), (1, 2), "cells of 1.56 Mpc"),
    "cells of 0.78 Mpc, box of 100 Mpc": (dict(size=100.0, cells=128, noise_cells=192), (1,), None),
    "cells of 0.52 Mpc, box of 100 Mpc": (dict(size=100.0, cells=192), (1,), "cells of 0.78 Mpc, box of 100 Mpc"),
}
LEVELS = (0.97, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05, 0.02, 0.01, 3e-3)       # neutral shares of space
EDGES = np.linspace(-9.0, 5.0, 57)           # bins of ln(light over the mean light)
Z_HEAT = (5.2, 5.3, 5.4, 5.6, 5.8, 6.0, 6.5, 7.0, 7.5, 8.0, 9.0, 10.0, 12.0)


# -- the light at the edges ------------------------------------------------------------------------
def _light(task):
    """A box of island_size_check, and the light that its newly ionized gas sees."""
    rows, per_atom = [], 1.0 + task[1] / (4.0 * (1.0 - task[1]))

    def look(matter, cell):
        radius = (3.0 / (4.0 * math.pi)) ** (1.0 / 3.0) * cell

        def edges(row, neutral, light, taken, inside):
            if "light" not in row:
                return
            lit, mean = ~neutral, row["light"]
            s, n = np.zeros_like(light), np.zeros(light.shape, np.int8)
            for axis in range(3):
                for d in (1, -1):
                    o = np.roll(lit, d, axis)
                    s += np.where(o, np.roll(light, d, axis), 0.0)
                    n += o
            beside = neutral & (n > 0) & (taken > 0.0)
            seen, w = s[beside] / n[beside] / mean, taken[beside].astype(float)
            # galaxies inside a neutral cell: the flux through a sphere as large as the cell. Behind
            # their edges the light grows inwards; over the sphere ln(flux) is 2/3 higher on average
            own = neutral & (inside > 0.0)
            flux, v = inside[own] * cell ** 3 / (4.0 * math.pi * radius ** 2) / mean, inside[own].astype(float)
            ln = [np.log(np.maximum(seen, 1e-9)), np.log(np.maximum(flux, 1e-9)) + 2.0 / 3.0]
            seen = [np.histogram(a, EDGES, weights=b)[0] for a, b in zip(ln, (w, v))]
            rows.append(dict(x=row["x"], z=row["z_mid"], w=mean / per_atom * MPC_CM / (1.0 + row["z_mid"]) / 1e5,
                             hist=seen[0] + seen[1], own=float(seen[1].sum()),
                             density=[float((matter.density[beside] * w).sum() + (matter.density[own] * v).sum()), float(w.sum() + v.sum())]))
        return edges
    box = iz._box(task, look)
    x, H = np.array([r["x"] for r in rows]), np.array([r["hist"] for r in rows])
    out = dict(spread=[], w=[], z=[], own=[], density=[])
    for level in LEVELS:
        k = np.exp(-0.5 * ((x - level) / 0.02) ** 2) if level >= 0.9 else np.exp(-0.5 * (np.log(np.maximum(x, 1e-9) / level) / 0.12) ** 2)
        h, total = k @ H, k * H.sum(axis=1)
        out["spread"].append([float(f"{v:.4g}") for v in h / h.sum()])
        out["w"].append(math.exp(float(total @ np.log([r["w"] for r in rows]) / total.sum())))
        out["z"].append(float(total @ np.array([r["z"] for r in rows]) / total.sum()))
        out["own"].append(float(k @ np.array([r["own"] for r in rows]) / h.sum()))
        a, b = k @ np.array([r["density"] for r in rows])
        out["density"].append(float(a / b))
    return dict(box, light=out)


def together(runs, islands=None):
    """The light of several boxes, as front_heat.Edges takes it. islands are the runs of
    the box whose islands the solver has."""
    mean = lambda key, these: np.mean([r["light"][key] for r in these], axis=0)
    shift = np.zeros(len(LEVELS)) if islands is None else np.log(mean("w", runs) / mean("w", islands))
    return dict(levels=list(LEVELS), over=(0.5 * (EDGES[1:] + EDGES[:-1])).tolist(),
                spread=[[float(f"{v:.4g}") for v in q / q.sum()] for q in mean("spread", runs)],
                shift=[round(float(v), 4) for v in shift])


def at_edges(light):
    """(mean, standard deviation) of ln(light at the edges over the solver's mean light), by level."""
    c, q = np.array(light["over"]), np.array(light["spread"])
    m = q @ c
    return (m + np.array(light["shift"])).tolist(), np.sqrt(np.maximum(q @ c ** 2 - m ** 2, 0.0)).tolist()


def moved(light, one, other):
    """`light` with the light at the edges changed as between two boxes."""
    d = np.array(at_edges(one)[0]) - np.array(at_edges(other)[0])
    return dict(light, shift=[round(float(v), 4) for v in np.array(light["shift"]) + d])


# -- the fits --------------------------------------------------------------------------------------------
def residuals(base, Y, p, x, *, heat=None, **kw):
    """Pulls as helium_spectra_check.residuals has them, with the temperature behind the edges
    calculated from the model's own light. front_temperature over UNIT multiplies it.

    heat : dict(rows of the table, light as `together` gives it, and optionally even: True to leave
        dense gas as warm as the rest). None for front_temperature itself, in units of 10^4 K.
    """
    if heat is not None:
        factor, even = x[he.I_FRONT] / UNIT, heat.get("even", False)

        def front(u):
            e = edges(u, heat)

            def at(z):
                T, tilt = e.at(z)
                return factor * T, 0.0 if even else tilt
            return at
        kw = dict(kw, front=front)
    return hx.residuals(base, Y, p, x, **kw)


def edges(u, heat):
    return fh.Edges(u, fh.Table(heat["rows"]), heat["light"], heat.get("factor", 1.0))


def solved(base, Y, p, x, kw):
    """(background, gas, pulls) of a fit."""
    kept = []
    pulls = residuals(base, Y, p, x, keep=lambda *a: kept.append(a), **kw)
    return (*kept[0], pulls)


def _run(task):
    parameter_set, Y, x0, fixed, kw = task
    base, p = sf._context(parameter_set)
    with fast():
        return hf.fit(base, Y, p, x0, fixed=fixed, run=residuals, not_data=he.NOT_DATA, space=he.SPACE,
                      light=he.edge_light, **kw)


def heat_record(u, heat, factor=1.0):
    """The light at the edges and the heat behind them through time, for a solved model."""
    e, out = edges(u, heat), []
    for z in Z_HEAT:
        w, q, slope = e.seen(z)
        T, tilt = e.at(z)
        t = e.table.at(w, slope)[0]
        out.append(dict(z=z, neutral=u.x_HI(z), mean=fh.strength(u, z), edge=math.exp(float(q @ w)), slope=slope,
                        T=factor * T, tilt=tilt, spread=math.sqrt(max(float(q @ np.log(t) ** 2) - float(q @ np.log(t)) ** 2, 0.0))))
    return out


def _compare(task):
    parameter_set, Y, x, kw, table, heat = task
    base, p = sf._context(parameter_set)
    with fast():
        u, own, pulls = solved(base, Y, p, x, kw)
    return dict(he.compare(u, own, kw.get("uneven")), spectra=hx.placed(u, own, table),
                heat=heat_record(u, kw.get("heat") or heat, x[he.I_FRONT] / UNIT if kw.get("heat") else 1.0),
                chi2_total=sum(v * v for q in pulls.values() for v in q), chi2={k: sum(v * v for v in q) for k, q in pulls.items()})


def _numerics(task):
    """The fitted model at another resolution of the solver."""
    parameter_set, Y, x, kw, resolution = task
    base, p = sf._context(parameter_set)
    with fast():
        u, own, pulls = solved(base, Y, p, x, dict(kw, resolution=resolution))
    gas = own.at((2.0, 3.0, 3.8, 5.0))
    return dict(resolution=resolution, helium_done=u.z_helium_end, hydrogen_done=u.z_neutral_end,
                front={f"{z:g}": edges(u, kw["heat"]).at(z)[0] for z in (5.4, 6.0, 7.0)}, T0={f"{z:g}": t for z, (t, _) in gas.items()},
                chi2_total=sum(v * v for q in pulls.values() for v in q))


# -- the solver of the edge ------------------------------------------------------------------------------
def _edge(task):
    """One run of front_heat.behind, by name."""
    name, helium = task
    o = dict(TESTS[name])
    light = fh.bins(o.pop("slope", 1.5), o.pop("n", 12), sky=o.get("beam", True) is False and fh.half_sky() or None)
    return fh.behind(light, SPEEDS, helium, **o).tolist()


TESTS = {
    "as in the fits, but a beam of slope 1.5": {},
    "cells and steps half as large": dict(cell=0.5 * fh.CELL, step=0.5 * fh.STEP),
    "25 bins of the light": dict(n=25),
    "gas at 1,000 K before": dict(start=1000.0),
    "electrons do not ionize": dict(collide=False),
    "10% less cooling by excited atoms": dict(excite=0.9),
    "10% more cooling by excited atoms": dict(excite=1.1),
    "light from half the sky": dict(beam=False),
    "slope 0.5": dict(slope=0.5),
    "slope 2.5": dict(slope=2.5),
}


# -- the check ------------------------------------------------------------------------------------------
BEST = "calculated"                          # of the ladder: the main fit
SCAN = (0.5, 0.6, 0.7, 0.8, 0.9, 1.1)        # factors on the heat besides 1
SLOPES = (1.0, 1.5, 2.5, 3.0, 3.5)           # of the galaxies' light besides 2


def check(workers=1, cache=None):
    from concurrent.futures import ProcessPoolExecutor
    import camb
    import scipy
    p = sf.get_parameters(sf.PARAMETER_SET)
    base, _ = sf._context(sf.PARAMETER_SET)
    last = read(Path(__file__).resolve().parents[1] / "runs" / LAST)
    before, Y, history = last["fit"], last["helium_mass_fraction"], last["histories"]["box"]
    x_last, kw = he.xs(before), hx.settings(last, before)
    held = {he.NAMES.index(n): v for n, v in before["fixed"].items()}
    tables, helium, t0 = last["scan"]["tables"], Y / (4.0 * (1.0 - Y)), time.time()

    def say(text):
        print(f"{time.time() - t0:.0f} s: {text}", flush=True)

    res = dict(solver=SOLVER_VERSION, parameter_set=p.name, helium_mass_fraction=Y,
               environment=dict(python=platform.python_version(), platform=platform.platform(),
                                camb=camb.__version__, numpy=np.__version__, scipy=scipy.__version__),
               fit_resolution=sf.FIT_RESOLUTION, fit_z_min=he.Z_MIN, parameters=list(he.NAMES), xi=he.XI, split_ev=he.SPLIT,
               xray=last["xray"], histories=last["histories"], unit=UNIT)

    # the solver of the edge, and the temperatures for the fits
    with ProcessPoolExecutor(max_workers=max(1, workers)) as ex:
        tests, rows = ex.map(_edge, [(n, helium) for n in TESTS]), ex.map(fh.row, [(a, helium, {}) for a in fh.SLOPES])
        res["edge"] = dict(speeds=list(SPEEDS), published=fh.daloisio(np.array(SPEEDS)).tolist(), tests=dict(zip(TESTS, tests)))
        res["table"] = dict(strengths=list(fh.STRENGTHS), slopes=list(fh.SLOPES), rows=list(rows))
    say("temperatures behind the edges")

    # the light at the edges, in boxes of the last model
    y, plain = x_last[:len(he.pc.NAMES)], dict(quasars=kw["quasars"], xi=kw["xi"], history=[list(v) for v in history["history"]])
    plain["options"] = he.options(x_last, kw["paths"])
    with fast():
        islands = iz.mean_rows(base, Y, y, plain)
    tasks = {n: iz.box_tasks(p.name, Y, islands, o, seeds) for n, (o, seeds, _) in BOXES.items()}
    done = iter(hf.fit_all([t for v in tasks.values() for t in v], workers, cache, run=_light))
    runs = {n: [next(done) for _ in v] for n, v in tasks.items()}
    reference = runs["box of the islands"]
    lights = {n: together(r, reference) for n, r in runs.items()}
    res["boxes"] = {n: dict(settings=BOXES[n][0], against=BOXES[n][2], light=lights[n], at_edges=at_edges(lights[n])[0],
                            scatter=at_edges(lights[n])[1], z=np.mean([r["light"]["z"] for r in runs[n]], axis=0).tolist(),
                            w=np.mean([r["light"]["w"] for r in runs[n]], axis=0).tolist(),
                            own=np.mean([r["light"]["own"] for r in runs[n]], axis=0).tolist(),
                            density=np.mean([r["light"]["density"] for r in runs[n]], axis=0).tolist(),
                            dates={k: float(np.mean([r["dates"][k] for r in runs[n]])) for k in runs[n][0]["dates"]},
                            runs=[at_edges(together([r], reference))[0] for r in runs[n]]) for n in runs}
    say(f"{sum(map(len, runs.values()))} boxes")

    # the fits
    heat = dict(rows=res["table"]["rows"], light=lights["main"])
    main = dict(kw, heat=heat)

    def task(x, fixed=held, **o):
        return p.name, Y, tuple(map(float, x)), dict(fixed), dict(main, **o)

    def fits(tasks, label):
        out = hf.fit_all(tasks, workers, cache, run=_run)
        say(f"{label}, {len(out)} fits, lowest chi2 {min(f['chi2_total'] for f in out):.3f}")
        return out

    def light_of(h):
        return None if h is None else next((n for n, q in other.items() if q == h["light"]), "main")

    def short(f, t):
        out = dict(hf._brief(f), **hf.physical(f))
        out["fixed"] = {he.NAMES[i]: v for i, v in t[3].items()}
        o = {k: v for k, v in t[4].items() if k not in ("history", "paths", "uneven", "table", "heat")}
        h = t[4]["heat"]
        out["settings"] = dict(o, history="box", box="first", table="past",
                               heat=None if h is None else dict({k: v for k, v in h.items() if k not in ("rows", "light")}, light=light_of(h)))
        return out
    other = {n: moved(lights["main"], lights[n], lights[against]) for n, (_, _, against) in BOXES.items() if against}
    other["cells of 1.56 Mpc"] = moved(lights["main"], lights["cells of 1.56 Mpc"], lights["main"])
    free = {i: v for i, v in held.items() if i != he.I_FRONT}
    without = lambda name: [n for n in rt.TEMPERATURES if n != name]
    variants = {
        "20,000 K": task(x_last, heat=None),
        "20,000 K times a free number": task([1.48 if i == he.I_FRONT else v for i, v in enumerate(x_last)], free, heat=None),
        "calculated, times a free number": task([1.3 if i == he.I_FRONT else v for i, v in enumerate(x_last)], free),
        "dense gas as warm as the rest": task(x_last, heat=dict(heat, even=True)),
        **{n: task(x_last, heat=dict(heat, light=q)) for n, q in other.items()},
        **{f"galaxies' light ~ nu^-{a:g}": task(x_last, galaxy_alpha=a) for a in SLOPES},
        **{f"without {n}": task(x_last, temperatures=without(n)) for n in rt.TEMPERATURES},
        "without Boera2019, times a free number": task([1.6 if i == he.I_FRONT else v for i, v in enumerate(x_last)], free,
                                                      temperatures=without("Boera2019")),
        "no measured temperatures above z = 4.2, times a free number": task(
            [1.4 if i == he.I_FRONT else v for i, v in enumerate(x_last)], free, temperatures=[]),
        **{f"calculated, times {a:g}": task(x_last, {**held, he.I_FRONT: a * UNIT}) for a in SCAN},
    }
    # two starts: the last fit, and the last fit with more light at late times
    begin = [task(x_last), task([v + (0.04 if i == 0 else 0.0) for i, v in enumerate(x_last)])]
    done = fits(begin + list(variants.values()), "starts and variants")
    best = min(done[:len(begin)], key=lambda f: f["chi2_total"])
    with fast():
        loose, cov = gc._curvature(task(he.xs(best)), residuals, he.SPACE)
        one = done[len(begin) + list(variants).index("calculated, times a free number")]
        wide, wide_cov = gc._curvature(task(he.xs(one), free), residuals, he.SPACE)
    x = he.xs(best)
    res["starts"] = [short(f, t) for f, t in zip(done, begin)]
    res["fit"] = dict(best, **hf.physical(best), settings=dict(short(best, begin[0])["settings"], paths=kw["paths"], uneven=kw["uneven"]))
    res["parabolic_errors"] = {he.NAMES[i]: math.sqrt(cov[j, j]) for j, i in enumerate(loose)}
    res["factor"] = dict(best=one["x"]["front_temperature"] / UNIT, error=math.sqrt(wide_cov[wide.index(he.I_FRONT), wide.index(he.I_FRONT)]) / UNIT,
                         chi2_total=one["chi2_total"])

    # what no fit has used, for each of them and for the last study
    todo = [task(x), task(x_last, heat=None)] + [t[:2] + (he.xs(f),) + t[3:] for t, f in zip(variants.values(), done[len(begin):])]
    with ProcessPoolExecutor(max_workers=max(1, workers)) as ex:
        seen = list(ex.map(_compare, [(t[0], t[1], t[2], t[4], tables["past"], heat) for t in todo]))
    res["ladder"] = {"last study": seen[1], BEST: dict(short(best, begin[0]), **seen[0])}
    res["variants"] = {m: dict(short(f, t), **c) for (m, t), f, c in zip(variants.items(), done[len(begin):], seen[2:])}
    q = sorted([(1.0, best["chi2_total"]), (res["factor"]["best"], one["chi2_total"])] + [
        (a, res["variants"][f"calculated, times {a:g}"]["chi2_total"]) for a in SCAN])
    res["factor"]["points"] = [dict(value=v, chi2_total=c) for v, c in q]
    res["factor"]["interval_68"] = sf.interval(q, res["factor"]["best"], res["factor"]["chi2_total"], parabolic=True)
    say("comparisons")

    # the fitted model at full resolution, and boxes of its own
    y = x[:len(he.pc.NAMES)]
    plain["options"] = he.options(x, kw["paths"])
    with fast():
        islands = iz.mean_rows(base, Y, y, plain)
    q = hf.fit_all([t for o, seeds in ((dict(iz.MAIN, slices=True), iz.SEEDS[:1]), (iz.MAIN, iz.SEEDS[1:]))
                    for t in iz.box_tasks(p.name, Y, islands, o, seeds)], workers, cache, run=_light)
    patches, mine = iz.average(q), together(q, reference)
    res["box"] = dict(radius_cmpc=patches["radius_cmpc"], history=patches["history"], dates=patches["dates"],
                      neutral=patches["neutral"], used=dict(radius_cmpc=history["radius_cmpc"], history=history["history"]),
                      at_edges=at_edges(dict(mine, shift=[0.0] * len(LEVELS)))[0],
                      planes=dict(size=iz.MAIN["size"], cells=iz.MAIN["cells"], planes=q[0]["planes"]))
    say("neutral patches %.2f Mpc, used %.2f" % (patches["radius_cmpc"], history["radius_cmpc"]))
    with ProcessPoolExecutor(max_workers=max(1, workers)) as ex:
        full = ex.submit(he._full, (p.name, Y, x, BEST, plain))
        numerics = ex.map(_numerics, [(p.name, Y, x, main, r) for r in (210, he.FULL, 70)])
        with fast():
            u, own, _ = solved(base, Y, p, x, dict(main, resolution=he.FULL))
        res["numerics"], res["models"] = list(numerics), {BEST: full.result()}
    res["final"] = dict(he.compare(u, own, kw["uneven"]), spectra=hx.placed(u, own, tables["past"]), heat=heat_record(u, heat))
    gas = own.at(rt.Z_AT)
    res["rates"] = rt.rates_record(u, gas)
    res["gas"] = he.page_gas(own, gas, last["gas"]["by_date"]["date"])
    res["light"] = he.helium_light(u, own, kw["uneven"])
    res["sets"] = temperature_data([dict(z=z, T0=t, gamma=g) for z, (t, g) in own.at(
        sorted({z for d in T0_DATA.values() for z, _, _ in d["rows"]})).items()])
    res["limits"] = [dict(z=z, value=v, sigma=e, kind=k, source=n, model=u.x_HI(z)) for z, v, e, k, n in iz.LIMITS]
    say("full-resolution model")
    return res


def settings(r, f, last=None):
    """The options of residuals for a stored fit."""
    last = last or read(Path(__file__).resolve().parents[1] / "runs" / LAST)
    o = hx.settings(last, dict(f, settings=dict(last["fit"]["settings"], **{k: v for k, v in f["settings"].items() if k not in ("heat", "paths", "uneven")})))
    h = f["settings"]["heat"]
    if h is not None:
        o["heat"] = dict({k: v for k, v in h.items() if k != "light"}, rows=r["table"]["rows"], light=light(r, h["light"]))
    return o


def light(r, name):
    """The light at the edges that a stored fit has used."""
    b = {n: q["light"] for n, q in r["boxes"].items()}
    if name == "main":
        return b["main"]
    return moved(b["main"], b[name], b[r["boxes"][name]["against"] or "main"])


def replay(out, rtol=1e-6):
    """Recompute one row of the table, the light of the boxes and the pulls at the stored fit without
    fast_solver, and compare."""
    r, last = read(Path(out) / "front_heat_check.json"), read(Path(out) / LAST)
    base, p = sf._context(r["parameter_set"])
    f, Y = r["fit"], r["helium_mass_fraction"]
    if r["histories"] != last["histories"] or r["xray"] != last["xray"]:
        raise ValueError("the islands or X-rays of the fit are not those of helium_spectra_check")
    i = r["table"]["slopes"].index(2.0)
    rt._close(fh.row((2.0, Y / (4.0 * (1.0 - Y)), {})), r["table"]["rows"][i], "temperatures behind the edges", 1e-9)
    for name, b in r["boxes"].items():
        rt._close(at_edges(b["light"])[0], b["at_edges"], f"light at the edges, {name}", 1e-9)
    got = residuals(base, Y, p, he.xs(f), **settings(r, f, last))
    if {k: len(v) for k, v in got.items()} != {k: len(v) for k, v in f["pulls"].items()}:
        raise ValueError("front heat mismatch in the data sets")
    for k, vals in got.items():
        for j, (a, c) in enumerate(zip(vals, f["pulls"][k])):
            if not math.isclose(a, c, rel_tol=rtol, abs_tol=1e-5):
                raise ValueError(f"front heat mismatch at {k}[{j}] ({a} vs {c})")
    if f["chi2_total"] > min(s["chi2_total"] for s in r["starts"]) + 1e-9:
        raise ValueError("the stored fit is not the lowest chi2 found")


def report(res):
    three = lambda v: [round(q, 3) for q in v]
    e = res["edge"]
    print("behind the edge, K:", dict(zip(e["speeds"], map(round, e["published"]))))
    for n, v in e["tests"].items():
        print("   ", n, [round(q) for q in v], three(np.array(v) / e["published"]))
    print("neutral shares", list(LEVELS))
    for n, b in res["boxes"].items():
        print(n, b["dates"], "\n    z", three(b["z"]), "\n    mean light km/s", [round(v) for v in b["w"]], "\n    exp<ln(edge / mean)>",
              three(np.exp(b["at_edges"])), "\n    scatter", three(b["scatter"]), "own galaxies", three(b["own"]), "density", three(b["density"]))

    def line(n, f):
        head = "(%d, %d free) %s" % (f["n_data"], f["n_free"], {k: round(f[k], 3) for k in (
            "f6", "kappa", "quasar_scale", "quasar_index")}) if "x" in f else ""
        print("%s: chi2 %.2f %s" % (n, f["chi2_total"], head), {k: round(v, 2) for k, v in f["chi2"].items()}, f.get("at_bound", ""),
              "factor %.3f" % (f["x"]["front_temperature"] / UNIT) if "x" in f else "")
        g = dict(zip(f["gas"]["z"], zip(f["gas"]["T0"], f["gas"]["gamma"])))
        print("    helium done %.3f" % f["done"], "hydrogen", {k: v and round(v, 3) for k, v in f["when"]["dates"].items()})
        print("    heat", [(q["z"], round(q["edge"]), round(q["T"]), round(q["tilt"], 2)) for q in f["heat"]])
        print("    gas", [(z, round(g[z][0]), round(g[z][1], 2)) for z in (2.8, 4.2, 4.6, 5.0, 5.4, 5.8) if z in g],
              {k: (round(d["chi2_T0"], 1), round(d["mean_ratio_T0"], 2)) for k, d in f["temperatures"].items()})
    for group in ("ladder", "variants"):
        print("====", group)
        for n, f in res[group].items():
            line(n, f)
    print("starts", [round(q["chi2_total"], 3) for q in res["starts"]])
    print("best", {k: round(v, 4) for k, v in res["fit"]["x"].items()})
    print("errors", {k: round(v, 3) for k, v in res["parabolic_errors"].items()})
    print("factor on the heat", res["factor"])
    if "box" not in res:
        return
    b, r, m = res["box"], res["rates"], res["models"][BEST]
    print("neutral patches %.2f Mpc, used %.2f" % (b["radius_cmpc"], b["used"]["radius_cmpc"]), b["dates"])
    print("light at the edges in the boxes of the fit", three(np.exp(b["at_edges"])), "of the last model",
          three(np.exp(np.array(res["boxes"]["box of the islands"]["at_edges"]))))
    for q in res["numerics"]:
        print("resolution", q)
    print("hydrogen rates", three(r["model_over_measured"]), "mean %.3f" % r["mean_ratio"])
    print("final heat", [(q["z"], round(q["mean"]), round(q["edge"]), round(q["slope"], 2), round(q["T"]), round(q["tilt"], 3), round(q["spread"], 3))
                         for q in res["final"]["heat"]])
    print("dates", m["dates"], "per hydrogen", m["photons_counted"]["emitted_per_hydrogen"])
    he.pc.ep.report_model(m)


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
    write(args.out / "front_heat_check.json", res)
    report(res)
    print(f"{time.time() - t0:.0f} s with {args.workers} workers")


if __name__ == "__main__":
    main()
