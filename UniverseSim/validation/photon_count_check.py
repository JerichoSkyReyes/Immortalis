"""When does hydrogen reionization end if the model counts its photons?

Up to early_path_check the reionization history came from an equation that lets
ionized gas recombine three times as fast as gas of average density, while the
ultraviolet background of the same sources lost its photons to gas clouds. Here
neutral gas is ionized by the photons that it absorbs in that background and by
no others (uv_background, count_photons), so no clumping factor is assumed.

The clouds above z = 4.5 answer to the light: their number goes as Gamma^-xi
with xi = 0.67 (Becker et al. 2021), solved together with the light at each step
(absorber_response). This replaces the free slope of early_path_check.

The data are those of early_path_check. The record holds

  steps       the older equation turned into the counted photons, one step at a time
  ladder      one change at a time, each fitted again, with the dates
  profiles    the island radius and kappa held at other values
  variants    other data, clouds, islands and sources
  models      the best fit at full resolution against data that were not fitted,
              with the photons counted and three definitions of the clumping factor

    python -m validation.photon_count_check --cache FILE    # 39 minutes, 4 workers

PHOTON_COUNT.md holds the results.
"""
import argparse
import math
import os
from pathlib import Path
import platform
import time

import numpy as np

from immortalis.uv_background import (E_HI, NEUTRAL_END, SOLVER_VERSION, _MPC_CM as MPC_CM,
                                      absorber_distribution, cross_section, recombination_coefficient)
from . import early_path_check as ep
from . import gas_cloud_check as gc
from . import helium_fit_check as hf
from . import rate_shape_check as rs
from . import small_cloud_check as sc
from . import source_fit_check as sf
from .qualification import read, write
from .recombination_check import bbn_helium

NAMES, SPACE, I_LATE, Z_LATE, XI = ep.NAMES, ep.SPACE, ep.I_LATE, ep.Z_LATE, ep.XI
NOT_DATA = ep.NOT_DATA
GAMMA_START = 0.7                  # first guess of Gamma_HI(Z_LATE) [1e-12 / s]
# What others find for the dates, the photons and the islands. None is fitted.
PUBLISHED = {
    "Hashemi et al. 2026": dict(       # abstract and Sect. 3.1: x_HI < 0.001, best of four
        end=5.3, half=7.2, others=dict(end=(5.7, 6.0, 6.6), half=(7.5, 7.3, 8.0))),
    "Qin & Wyithe 2026": dict(half=(6.2, 6.9), five_percent=(5.36, 5.57), clumping_at_end=10.0),
    "Spina et al. 2024": dict(z=5.6, neutral=0.19, sigma=0.07),
    "Davies et al. 2024": dict(z=(5.0, 6.0), clumping=12.0),
    "Asthana et al. 2024": dict(clumping_madau=(3.0, 6.0)),
    "Austin et al. 2025": dict(z=6.0, clumping=6.2, plus=4.1, minus=2.1),
    "Davies et al. 2021": dict(z=5.9, per_baryon=6.1, plus=11.0, minus=2.4),
    # Fig. 4 and Sect. 4.2.2: distance to the edge from inside neutral gas where
    # its distribution peaks, comoving Mpc, at x_HI = 0.05-0.10, read off the
    # figure, and the neutral fraction below which the neutral gas falls apart
    "Giri et al. 2019": dict(distance_to_edge=10.0, separate_below=0.05),
}


# -- clouds that answer to the light --------------------------------------------
def _uv(kw):
    """The solver's options for the settings of a fit."""
    out = dict(count_photons=kw.get("count", True))
    if kw.get("shrink") is not None:
        out["island_shrink"] = kw["shrink"]
    if kw.get("history") is not None:                              # of island_size_check
        out["island_history"] = tuple(map(tuple, kw["history"]))
    return dict(out, **(kw.get("options") or {}))                  # of rate_shape_check.background


def answer(base, Y, x, xi, quasars="kulkarni2019_m21", uv=None, tol=1e-4, **kw):
    """absorber_late for clouds whose number goes as Gamma^-xi above Z_LATE,
    with Gamma relative to its own value there, and how far that value is from
    the one used (a fraction). The solver finds the clouds at each step; three
    marches find the reference by secant steps."""
    def march(g):
        u = rs.background(base, Y, x, quasars, clouds=sc.clouds(x[:len(sc.NAMES)]),
                          z_min=Z_LATE - 0.1, absorber_response=(Z_LATE, 1e-12 * g, xi),
                          tol=tol, **(uv or _uv({})), **kw)[2]
        return u, 1e12 * u.rates(Z_LATE)["Gamma_HI"] - g
    a = GAMMA_START
    _, da = march(a)
    b = a + da / 1.5
    _, db = march(b)
    c = b if abs(da - db) < 1e-9 else b + db * (b - a) / (da - db)
    u, dc = march(c)
    return u.absorber_late, dc / c


def residuals(base, Y, p, x, *, xi=None, count=True, shrink=None, history=None,
              resolution=sf.FIT_RESOLUTION, options=None, **kw):
    """Pulls by data set, as early_path_check.residuals with counted photons
    and, with xi, clouds that answer to the light. shrink and history are the
    solver's island_shrink and island_history, options holds others of
    rate_shape_check.background."""
    x = tuple(map(float, x))
    uv = _uv(dict(count=count, shrink=shrink, history=history, options=options))
    late = None if xi is None else answer(
        base, Y, x, xi, kw.get("quasars", "kulkarni2019_m21"), uv, resolution=resolution,
        galaxy_alpha=kw.get("galaxy_alpha", 2.0))[0]
    return ep.residuals(base, Y, p, x, late=late, uv=uv, resolution=resolution, **kw)


def xs(f):
    return tuple(f["x"][n] for n in NAMES)


def _run(task):
    parameter_set, Y, x0, fixed, kw = task
    base, p = sf._context(parameter_set)
    return hf.fit(base, Y, p, x0, fixed=fixed, run=residuals, not_data=NOT_DATA, space=SPACE, **kw)


# -- where the photons go --------------------------------------------------------
GYR = 3.15576e16
Z_BUDGET = (5.0, 5.31, 5.5, 5.65, 5.8, 5.93, 6.1, 6.3, 6.6, 7.0, 7.5, 8.0, 9.0, 10.0)
LEVELS = (0.5, 0.05, 1e-3)         # neutral fractions whose dates are compared


def date(x_hi, level, z_lo=2.4, z_hi=15.0):
    """The lowest redshift at which the neutral fraction still exceeds level."""
    if x_hi(z_lo) > level:
        return None
    for _ in range(50):
        mid = 0.5 * (z_lo + z_hi)
        z_lo, z_hi = (z_lo, mid) if x_hi(mid) > level else (mid, z_hi)
    return 0.5 * (z_lo + z_hi)


def davies_clumping(gamma, path, n_h, chi_e=1.08, a_b=1.0, a_l=1.0):
    """Davies et al. 2024, Eqs. 15 and 17: the clumping factor from Gamma_HI
    [1/s] and the path at 912 A [proper Mpc], for J ~ nu^-a_b, path ~ nu^a_l
    and case B at 10,000 K."""
    lx = np.linspace(0.0, math.log(4.0), 401)
    sig = np.array([cross_section("HI", E_HI * math.exp(v)) for v in lx])
    flux = gamma / _trapz(np.exp(-a_b * lx) * sig, lx)            # 4 pi J_912 / h
    photons = flux * (1.0 - 4.0 ** -(a_b + a_l)) / (a_b + a_l)    # through nu / path
    return photons / (path * MPC_CM) / (recombination_coefficient("HII_B", 1e4) * chi_e * n_h ** 2)


def _trapz(y, x):
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))


def budget_record(src, rei, u):
    """Photons per hydrogen atom and Gyr at Z_BUDGET, the clumping factors that
    they stand for, and the photons counted from the start."""
    rows = []
    for z in Z_BUDGET:
        b = u.photon_budget(z)
        zn = b["z"]
        n, chi, q = u.n_H0 * (1.0 + zn) ** 3, u.chi, b["Q_HII"]
        net = b["clouds_hydrogen"] + b["clouds_helium"] - b["returned"]
        once = (1.0 + chi) * n * q                                 # times alpha
        growth = b["neutral"] / (1.0 + chi)                        # dQ/dt
        rows.append(dict(
            z=zn, neutral_fraction=1.0 - q,
            **{k: b[k] * GYR for k in ("emitted", "clouds_hydrogen", "clouds_helium", "returned",
                                       "neutral", "redshifted")},
            clumping=net / (once * rei.alpha_H),
            clumping_madau=(b["emitted"] - growth) / (once * recombination_coefficient("HII_A", 1e4)),
            clumping_davies=davies_clumping(u.rates(zn)["Gamma_HI"], ep.path_as_measured(u, zn), n)))
    # photons emitted per atom from the start to z, trapezoids in the solver's grid
    total, spent, k = 0.0, {}, u.K
    f = {}
    for i in range(u.K, u.k_min - 1, -1):
        z = u.z[i]
        f[i] = src.n_dot_galaxies(z) + src.n_dot_quasars(z)
        if i < u.K:
            dt = 0.5 * u.dx * sum(1.0 / u.bg.H(1.0 / (1.0 + u.z[j])) for j in (i, i + 1))
            total += 0.5 * (f[i] + f[i + 1]) * dt / rei.n_H_per_mpc3
        spent[i] = total
    zs = [u.z[i] for i in range(u.k_min, u.K + 1)]
    per_atom = {name: float(np.interp(z, zs, [spent[i] for i in range(u.k_min, u.K + 1)]))
                for name, z in (("5.9", 5.9), ("end", u.z_neutral_end or zs[0]))}
    baryons = 1.0 / (1.0 + u.chi * 4.0)                            # hydrogen atoms per nucleon
    return dict(rows=rows, emitted_per_hydrogen=per_atom,
                emitted_per_baryon={k: v * baryons for k, v in per_atom.items()})


def steps_to(base, Y, x, quasars, late):
    """What moves the end: the older equation at x, changed one step at a time
    into the counted photons. Each date is where 0.1% is still neutral."""
    clouds = sc.clouds(x[:len(sc.NAMES)])
    _, rei, u = rs.background(base, Y, x, quasars, clouds=clouds, z_min=Z_LATE - 0.1,
                              resolution=sf.FIT_RESOLUTION, absorber_late=late, count_photons=True)
    old = rs.background(base, Y, x, quasars, clouds=clouds, z_min=Z_LATE - 0.1,
                        resolution=sf.FIT_RESOLUTION, absorber_late=late)[1]
    zs = [u.z[k] for k in range(u.k_min, u.K)]
    net = [b["clouds_hydrogen"] + b["clouds_helium"] - b["returned"]
           for b in (u.photon_budget(z) for z in zs)]
    share = 1.0 / (1.0 + u.chi)

    def solve(rate):
        """x_HI(z) for dQ/dt = rate(z, Q), Euler's midpoint in steps of 0.005."""
        z, q, h, out = 20.0, 0.0, 0.005, [(20.0, 1.0)]
        while z > zs[0] + h:
            k = rate(z, q) * old._dtdz(z)
            q = q - h * rate(z - 0.5 * h, q - 0.5 * h * k) * old._dtdz(z - 0.5 * h)
            z -= h
            out.append((z, max(1.0 - q, 0.0)))
            if q >= 1.0:
                break
        a = out[::-1]
        return lambda v: float(np.interp(v, [t[0] for t in a], [t[1] for t in a]))
    histories = {
        "clumping 3": old.x_HI,
        "and a photon for each helium atom": solve(
            lambda z, q: share * (old._rates(z)[0] - q * old._rates(z)[1])),
        "and the clouds' own use": solve(
            lambda z, q: share * (old._rates(z)[0] - float(np.interp(z, zs, net)))),
        "every photon counted": rei.x_HI,
    }
    return {n: dict(dates={f"{v:g}": date(f, v, Z_LATE) for v in LEVELS},
                    neutral={f"{z:g}": f(z) for z in (5.6, 5.9, 6.5, 7.0)})
            for n, f in histories.items()}


def dates_record(base, Y, x, kw, late=None):
    """When the neutral gas of a fit runs out, and the paths and rates."""
    clouds, quasars = sc.clouds(x[:len(sc.NAMES)]), kw.get("quasars", "kulkarni2019_m21")
    uv = _uv(kw)
    gap = None
    if late is None:
        late = (kw.get("z_late", Z_LATE), x[I_LATE])
        if kw.get("xi") is not None:
            late, gap = answer(base, Y, x, kw["xi"], quasars, uv, resolution=sf.FIT_RESOLUTION,
                               galaxy_alpha=kw.get("galaxy_alpha", 2.0))
    _, rei, u = rs.background(base, Y, x, quasars, clouds=clouds, z_min=2.4,
                              resolution=sf.FIT_RESOLUTION, absorber_late=late,
                              galaxy_alpha=kw.get("galaxy_alpha", 2.0), **uv)
    out = dict(dates={f"{v:g}": date(rei.x_HI, v) for v in LEVELS},
               neutral={f"{z:g}": rei.x_HI(z) for z in (5.27, 5.48, 5.6, 5.9, 6.5, 7.0)}, tau=rei.tau,
               paths=[dict(z=r[0], model=ep.path_as_measured(u, r[0])) for r in ep.GAIKWAD2026],
               gamma12={f"{z:g}": 1e12 * u.rates(z)["Gamma_HI"] for z in (4.5, 5.0, 5.3, 5.6, 6.0)})
    if gap is not None:
        out["cloud_factor"] = {f"{v:g}": 10.0 ** (u.abs.log_factor(v, 17.0)
                                                  - absorber_distribution(evolution=clouds).log_factor(v, 17.0))
                               for v in (4.75, 5.0, 5.3, 5.6, 6.0, 7.0)}
        out["reference_gap"] = gap
    return out


def _dates(task):
    parameter_set, Y, x, kw = task
    return dates_record(sf._context(parameter_set)[0], Y, x, kw)


def _numerics(task):
    """The dates and rates of the fit at another resolution of the solver."""
    parameter_set, Y, x, kw, resolution = task
    base, _ = sf._context(parameter_set)
    late = answer(base, Y, x, kw["xi"], kw["quasars"], _uv(kw), resolution=resolution)[0]
    _, rei, u = rs.background(base, Y, x, kw["quasars"], clouds=sc.clouds(x[:len(sc.NAMES)]),
                              z_min=Z_LATE - 0.1, resolution=resolution, absorber_late=late, **_uv(kw))
    return dict(resolution=resolution, dates={f"{v:g}": date(rei.x_HI, v, Z_LATE) for v in LEVELS},
                neutral_5p6=rei.x_HI(5.6),
                gamma12={f"{z:g}": 1e12 * u.rates(z)["Gamma_HI"] for z in (4.5, 5.0, 5.5, 6.0)})


def _full(task):
    """Every comparison of early_path_check at full resolution, and the photons."""
    parameter_set, Y, x, label, kw = task
    base, _ = sf._context(parameter_set)
    y, uv = x[:len(sc.NAMES)], _uv(kw)
    late = answer(base, Y, x, kw["xi"], kw["quasars"], uv)[0]
    out = gc.full(parameter_set, Y, y, label, kw["quasars"], sc.NAMES, sc.clouds, late, uv)
    out["x"] = dict(zip(NAMES, map(float, x)))
    del out["clouds"]["factor_on_published"], out["clouds"]["thin_share_of_opacity"]
    out["sizes"] = sc.size_record(absorber_distribution(evolution=sc.clouds(y), late=late))
    out["early"] = ep.early_record(base, Y, x, kw["quasars"], late, uv)
    src, rei, u = rs.background(base, Y, x, kw["quasars"], clouds=sc.clouds(y), z_min=2.4,
                                absorber_late=late, **uv)
    out["photons_counted"] = budget_record(src, rei, u)
    out["dates"] = {f"{v:g}": date(rei.x_HI, v) for v in LEVELS}
    return out


# -- the check -------------------------------------------------------------------
PROFILED = ("log10_island_radius", "kappa")
SHRINK = 0.05                      # Giri et al. 2019: neutral gas falls apart into islands
ISLANDS_10 = 1.0                   # log10 of 10 comoving Mpc


def _short(f, fixed, kw):
    out = dict(hf._brief(f), **hf.physical(f))
    out["fixed"] = {NAMES[i]: v for i, v in fixed.items()}
    out["settings"] = dict(kw)
    return out


def check(workers=1, cache=None):
    from concurrent.futures import ProcessPoolExecutor
    import camb
    import scipy
    p = sf.get_parameters(sf.PARAMETER_SET)
    base, _ = sf._context(sf.PARAMETER_SET)
    Y = bbn_helium(p)
    last = read(Path(__file__).resolve().parents[1] / "runs" / "early_path_check.json")
    x_prev = ep.xs(last["fit"])
    hold = {sc.I_HE: x_prev[sc.I_HE], sc.I_CURVE: 0.0}
    still = {**hold, I_LATE: 0.0}
    plain = dict(quasars="kulkarni2019_m21", tau="desi")
    kw = dict(plain, xi=XI)
    res = dict(solver=SOLVER_VERSION, parameter_set=p.name, helium_mass_fraction=Y,
               environment=dict(python=platform.python_version(), platform=platform.platform(),
                                camb=camb.__version__, numpy=np.__version__,
                                scipy=scipy.__version__),
               fit_resolution=sf.FIT_RESOLUTION, fit_z_min=hf.Z_MIN, parameters=list(NAMES),
               z_late=Z_LATE, xi=XI, shrink=SHRINK, neutral_end=NEUTRAL_END, published=PUBLISHED)
    t0 = time.time()

    def task(x0, fixed, **k):
        return (sf.PARAMETER_SET, Y, tuple(map(float, x0)), dict(fixed), k)

    def many(tasks, label):
        fits = hf.fit_all(tasks, workers, cache, run=_run)
        print(f"{time.time() - t0:.0f} s: {label}, {len(fits)} fits, lowest chi2 "
              f"{min(f['chi2_total'] for f in fits):.3f}", flush=True)
        return fits

    def lowest(fits):
        return min(fits, key=lambda f: f["chi2_total"])

    def each(run, jobs):
        if workers > 1:
            with ProcessPoolExecutor(max_workers=workers) as ex:
                return list(ex.map(run, jobs))
        return [run(j) for j in jobs]

    # the last fit, and the same sources and clouds with counted photons
    old = dict(plain, count=False)
    late = (Z_LATE, x_prev[I_LATE])
    same = {n: residuals(base, Y, p, x_prev, count=c, **plain)
            for n, c in (("clumping 3", False), ("photons counted", True))}
    res["not_refitted"] = {
        n: dict(chi2={k: sum(v * v for v in q) for k, q in r.items()},
                chi2_total=sum(v * v for q in r.values() for v in q),
                **dates_record(base, Y, x_prev, old if n == "clumping 3" else plain))
        for n, r in same.items()}
    res["steps_last_fit"] = steps_to(base, Y, x_prev, plain["quasars"], late)
    x_wide = x_prev[:3] + (0.9,) + x_prev[4:]
    ladder = {
        "photons counted, clouds free": (x_prev, hold, plain),
        "photons counted, clouds not changed": (x_prev, still, plain),
        "clouds answer to the light": (x_prev, still, kw),
        "neutral gas as Spina et al. 2024": (x_wide, still, dict(kw, neutral="spina2024")),
        "the last islands shrink": (x_wide, still, dict(kw, shrink=SHRINK)),
        "the last islands shrink, neutral gas as Spina et al. 2024": (
            x_wide, still, dict(kw, shrink=SHRINK, neutral="spina2024")),
    }
    other = {"from large islands": (x_wide, still, kw),
             "from small islands": (x_prev[:1] + (1.0, x_prev[2], 0.0) + x_prev[4:], still, kw)}
    names = list(ladder) + list(other)
    fits = dict(zip(names, many([task(x, f, **k) for x, f, k in [*ladder.values(), *other.values()]],
                                "one change at a time")))
    main = "clouds answer to the light"
    starts = [fits[n] for n in (main, *other)]
    best = lowest(starts)
    free, cov = gc._curvature(task(xs(best), still, **kw), residuals, SPACE)
    points = gc.profile_starts(xs(best), free, cov, PROFILED, SPACE)
    prof = many([task(x, {**still, NAMES.index(n): v}, **kw) for n, v, x in points], "profiles")
    cand = lowest([best] + prof)
    if cand is not best:
        best = lowest([many([task(xs(cand), still, **kw)], "polish")[0], cand])
        best = dict(best, n_free=len(NAMES) - len(still), fixed={NAMES[i]: v for i, v in still.items()})
    xm = xs(best)
    res["starts"] = [_short(f, still, kw) for f in starts]
    res["ladder"] = {n: _short(best if n == main else fits[n], f, k) for n, (_, f, k) in ladder.items()}
    res["fit"] = dict(best, **hf.physical(best), settings=dict(kw))
    res["parabolic_errors"] = {NAMES[i]: math.sqrt(cov[j, j]) for j, i in enumerate(free)}
    ten = {**still, NAMES.index("log10_island_radius"): ISLANDS_10}
    variants = {
        # the neutral gas
        "islands of 10 Mpc": (xm, ten, kw),
        "islands shrink from 25% on": (xm, still, dict(kw, shrink=0.25)),
        "McGreer et al. 2015's limits": (xm, still, dict(kw, neutral=None)),
        # the clouds and the paths
        "clouds answer with half the power": (xm, still, dict(kw, xi=0.33)),
        "Zhu et al. 2023's paths": (xm, still, dict(kw, paths="zhu2023")),
        "without the counts of thick clouds": (xm, still, dict(kw, counts=False)),
        # sources and rates
        "Shen et al. 2020": (xm, still, dict(kw, quasars="shen2020")),
        "galaxy index 1": (xm, still, dict(kw, galaxy_alpha=1.0)),
        "without Gaikwad et al. 2023": (xm, still, dict(kw, drop=("Gaikwad2023", "Gaikwad2023_late"))),
    }
    vfits = many([task(x, f, **k) for x, f, k in variants.values()], "variants")
    res["variants"] = {n: _short(v, f, k) for v, (n, (_, f, k)) in zip(vfits, variants.items())}
    jobs = [(g, n) for g in ("ladder", "variants") for n in res[g]]
    got = each(_dates, [(sf.PARAMETER_SET, Y, xs(res[g][n]), res[g][n]["settings"]) for g, n in jobs]
               + [(sf.PARAMETER_SET, Y, xs(f), kw) for f in prof])
    for (g, n), d in zip(jobs, got):
        res[g][n]["when"] = d
    res["profiles"] = {}
    for n in PROFILED:
        pts = sorted([(v, f, d) for (m, v, _), f, d in zip(points, prof, got[len(jobs):]) if m == n]
                     + [(best["x"][n], best, res["ladder"][main]["when"])], key=lambda t: t[0])
        res["profiles"][n] = dict(
            points=[dict(value=v, chi2_total=f["chi2_total"], x=f["x"], dates=d["dates"],
                         neutral_5p6=d["neutral"]["5.6"]) for v, f, d in pts],
            interval_68=sf.interval([(v, f["chi2_total"]) for v, f, _ in pts], best["x"][n],
                                    best["chi2_total"], parabolic=True))
    print(f"{time.time() - t0:.0f} s: dates", flush=True)
    late = answer(base, Y, xm, XI, kw["quasars"], resolution=sf.FIT_RESOLUTION)[0]
    res["steps"] = steps_to(base, Y, xm, kw["quasars"], late)
    # the slowest first, beside the others
    with ProcessPoolExecutor(max_workers=workers) as ex:
        full = ex.submit(_full, (sf.PARAMETER_SET, Y, xm, "photons counted", kw))
        res["numerics"] = list(ex.map(_numerics, [(sf.PARAMETER_SET, Y, xm, kw, r) for r in (210, 140, 70)]))
        res["models"] = {"photons counted": full.result()}
    print(f"{time.time() - t0:.0f} s: full-resolution model", flush=True)
    return res


def replay(out, rtol=1e-6):
    """Recompute the pulls at the stored fit and compare."""
    r = read(Path(out) / "photon_count_check.json")
    base, p = sf._context(r["parameter_set"])
    f = r["fit"]
    got = residuals(base, r["helium_mass_fraction"], p, xs(f), **f["settings"])
    if {k: len(v) for k, v in got.items()} != {k: len(v) for k, v in f["pulls"].items()}:
        raise ValueError("photon count mismatch in the data sets")
    for k, vals in got.items():
        for i, (a, b) in enumerate(zip(vals, f["pulls"][k])):
            if not math.isclose(a, b, rel_tol=rtol, abs_tol=1e-6):
                raise ValueError(f"photon count mismatch at {k}[{i}] ({a} vs {b})")
    others = [s["chi2_total"] for s in r["starts"]]
    others += [pt["chi2_total"] for prof in r["profiles"].values() for pt in prof["points"]]
    if f["chi2_total"] > min(others) + 1e-9:
        raise ValueError("the stored fit is not the lowest chi2 found")


def report(res):
    def when(d):
        return ("half %.2f 5%% %s end %s" % (d["dates"]["0.5"], *(
            "-" if d["dates"][k] is None else "%.2f" % d["dates"][k] for k in ("0.05", "0.001"))),
            {k: round(v, 3) for k, v in d["neutral"].items()}, "tau %.4f" % d["tau"],
            "paths", [round(r["model"], 2) for r in d["paths"]],
            {k: round(v, 3) for k, v in d["gamma12"].items()},
            {k: round(v, 2) for k, v in d.get("cloud_factor", {}).items()})

    def line(label, f):
        x, c = f["x"], f["chi2"]
        print(label, "chi2 %.2f (%d, %d free)" % (f["chi2_total"], f["n_data"], f["n_free"]),
              {k: round(f[k], 3) for k in ("f6", "kappa", "quasar_scale", "island_radius_cmpc",
                                           "quasar_index")}, "f3 %.3f" % f["escape_fraction_at"]["3"],
              "small %.3f %.2f near %.3f %.2f thick %.3f %.2f" % tuple(
                  x[NAMES[i]] for i in (sc.I_DEX, sc.I_SLOPE, sc.I_NDEX, sc.I_NSLOPE, sc.I_TDEX,
                                        sc.I_TSLOPE)),
              "late %.2f" % x["late_slope"], {k: round(v, 2) for k, v in c.items()}, f["at_bound"])
        if "when" in f:
            print("   ", *when(f["when"]))
    for n, f in res["not_refitted"].items():
        print("not refitted,", n, "chi2 %.2f" % f["chi2_total"], *when(f))
    for title in ("steps_last_fit", "steps"):
        for n, s in res[title].items():
            print("   ", title, n, {k: v and round(v, 3) for k, v in s["dates"].items()},
                  {k: round(v, 3) for k, v in s["neutral"].items()})
    for name, f in res["ladder"].items():
        line(name, f)
    print("errors", {k: round(v, 3) for k, v in res["parabolic_errors"].items()})
    for s in res["starts"]:
        print("   start %.3f" % s["chi2_total"])
    for n, prof in res["profiles"].items():
        iv = prof["interval_68"]
        print("   profile", n, [(round(pt["value"], 3), round(pt["chi2_total"], 2), round(pt["neutral_5p6"], 3),
                                 {k: v and round(v, 2) for k, v in pt["dates"].items()})
                                for pt in prof["points"]],
              "68%%: %.3f .. %.3f" % (iv["lower"]["value"], iv["upper"]["value"]),
              iv["lower"]["closed"], iv["upper"]["closed"])
    for k, v in res["variants"].items():
        line(k, v)
    for r in res["numerics"]:
        print("resolution", r["resolution"], {k: v and round(v, 3) for k, v in r["dates"].items()},
              round(r["neutral_5p6"], 4), {k: round(v, 4) for k, v in r["gamma12"].items()})
    m = res["models"]["photons counted"]
    b = m["photons_counted"]
    print("dates", m["dates"], "per hydrogen", b["emitted_per_hydrogen"], "per baryon", b["emitted_per_baryon"])
    for r in b["rows"]:
        print("   ", {k: round(v, 3) for k, v in r.items()})
    ep.report_model(m)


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
    write(args.out / "photon_count_check.json", res)
    report(res)
    print(f"{time.time() - t0:.0f} s with {args.workers} workers")


if __name__ == "__main__":
    main()
