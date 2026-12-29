"""How far does ionizing light get between z = 5 and 6, and what shortens it?

In small_cloud_check light still gets 1.3-2.5 times as far after z = 5 as
stacked quasar spectra say, and almost nothing in that fit constrains the gas
clouds there. Here the measured paths join the fit, and the clouds may change
faster above z = 4.5, where DESI's paths end: one more number, a slope that
multiplies clouds of every size by ((1+z)/5.5)^slope (uv_background,
absorber_late).

New in the fit:

  Gaikwad et al. 2026: paths at z = 5.08, 5.31, 5.65 and 5.93 from the spectra
           of the 97 quasars of Zhu et al. 2023, measured again with simulated
           spectra in which reionization is patchy. They replace the path of
           Becker et al. 2021 at z = 6, which rests on some of the same quasars.
  Davies et al. 2025: upper limits on the neutral fraction at z = 5.48-6.04
           from dark pixels. They replace those of McGreer et al. 2015, which
           use fewer spectra and share quasars with them.

The model's path is found the way the spectra are used: its mean transmission
between 850 and 912 A, neutral islands included, fitted with one constant
opacity, whose distance to an optical depth of one is the path.

What could shorten the paths is tested in turn, each with its own fit:

  - reionization that ends later: the new limits allow it, and Spina et al.
    2024 measure x_HI = 0.19 +- 0.07 at z = 5.6;
  - clouds that respond to the light. Gas that is lit less is more opaque: from
    Miralda-Escude et al. 2000's argument and simulations Becker et al. 2021
    take the opacity to go as Gamma^-xi with xi = 0.67. With xi set, no new
    number is fitted;
  - clouds that change by a free amount.

Not fitted, and compared here: the older analyses of the same spectra (Zhu et
al. 2023; the uniform model of Gaikwad et al. 2026), Becker et al. 2021,
Satyavolu et al. 2024, the quasars of Worseck et al. 2014, the paths that
Gaikwad et al. 2023 infer from the Lyman-alpha forest, and the counts of clouds
of Songaila & Cowie 2010 up to z = 5.7.

    python -m validation.early_path_check [--workers N] [--cache FILE]

Needs numpy, scipy and camb. Writes runs/early_path_check.json. Delete the
cache file after any change to the solvers or the data.
"""
import argparse
import math
import os
from pathlib import Path
import platform
import time

import numpy as np

from immortalis.uv_background import SOLVER_VERSION, absorber_distribution
from . import gas_cloud_check as gc
from . import helium_fit_check as hf
from . import rate_shape_check as rs
from . import small_cloud_check as sc
from . import source_fit_check as sf
from .qualification import read, write
from .recombination_check import bbn_helium
from .uv_background_check import (BECKER2021_MFP, GAIKWAD2023, GAIKWAD2023_COSMOLOGY,
                                  REF_COSMOLOGY, _h_ratio)

NAMES = sc.NAMES + ("late_slope",)
BOUNDS = (sc.BOUNDS[0] + [-15.0], sc.BOUNDS[1] + [30.0])
X_SCALE = sc.X_SCALE + (1.5,)
STEPS = sc.STEPS + (0.6,)
SPACE = (NAMES, BOUNDS, X_SCALE, STEPS)
I_LATE = NAMES.index("late_slope")
NOT_DATA = sc.NOT_DATA
Z_LATE = 4.5                       # DESI's last median redshift is 4.489

# Paths as (z, proper Mpc, +, -). Gaikwad et al. 2026 (arXiv:2612.02601),
# abstract and Sect. 5: with a patchy and with a uniform background in the
# foreground of the quasars, for h = 0.678 and Omega_m = 0.308.
GAIKWAD2026 = ((5.08, 10.06, 1.69, 1.56), (5.31, 6.48, 1.92, 1.67),
               (5.65, 4.56, 1.73, 1.26), (5.93, 1.90, 1.56, 1.34))
GAIKWAD2026_UNIFORM = ((5.08, 10.90, 1.26, 1.24), (5.31, 5.96, 1.33, 1.33),
                       (5.65, 3.54, 0.89, 0.74), (5.93, 0.81, 0.26, 0.21))
# Zhu et al. 2023 and Worseck et al. 2014 as listed in rate_shape_check, for
# h = 0.7 and Omega_m = 0.3. Satyavolu et al. 2024 (arXiv:2311.06344), abstract,
# in the cosmology of Gaikwad et al. 2023: the quasars of Becker et al. 2021.
ZHU2023 = tuple(r[:4] for r in rs.OTHER_PATHS if r[4] == "Zhu et al. 2023")
WORSECK2014 = tuple(r[:4] for r in rs.OTHER_PATHS if r[4] == "Worseck et al. 2014")
SATYAVOLU2024 = ((6.0, 1.49, 0.47, 0.52),)
PATHS = {                          # rows, cosmology, source
    "gaikwad2026": (GAIKWAD2026, GAIKWAD2023_COSMOLOGY, "Gaikwad et al. 2026"),
    "gaikwad2026_uniform": (GAIKWAD2026_UNIFORM, GAIKWAD2023_COSMOLOGY,
                            "Gaikwad et al. 2026, uniform foreground"),
    "zhu2023": (ZHU2023, REF_COSMOLOGY, "Zhu et al. 2023"),
    "becker2021": (BECKER2021_MFP, REF_COSMOLOGY, "Becker et al. 2021"),
    "satyavolu2024": (SATYAVOLU2024, GAIKWAD2023_COSMOLOGY, "Satyavolu et al. 2024"),
    "worseck2014": (WORSECK2014, REF_COSMOLOGY, "Worseck et al. 2014"),
}
# Neutral fraction of the volume. Davies et al. 2025 (arXiv:2510.25829),
# Table 3, negative pixels: x_HI <= value + sigma, at 1 sigma. The four of
# their abstract are fitted; the model has no neutral gas in the lower bins.
DAVIES2025 = ((4.875, 0.060, 0.023), (5.056, 0.063, 0.017), (5.272, 0.055, 0.031),
              (5.481, 0.030, 0.048), (5.654, 0.095, 0.037), (5.831, 0.191, 0.056),
              (6.043, 0.199, 0.087), (6.225, 0.609, 0.143))
DAVIES2025_FITTED = DAVIES2025[3:7]
# Spina et al. 2024 (arXiv:2405.12273), abstract: damping wings beside dark gaps.
SPINA2024 = dict(z=5.6, value=0.19, sigma=0.07, z_limit=5.9, below=0.44)
XI = 0.67                          # Becker et al. 2021 (arXiv:2103.16610), Sect. 3
BAND = (850.0, 912.0)              # rest wavelengths of the stacked spectra [A]
Z_RESPONSE = tuple(round(Z_LATE + 0.1 * i, 6) for i in range(46))
# log10 of the factor on the clouds at Z_RESPONSE from which the iteration of
# `response` starts: near its result, so that a few rounds are enough.
_START = (0.0, 0.03, 0.06, 0.13, 0.27, 0.52, 0.58, 0.60, 0.59, 0.57, 0.54, 0.51, 0.47, 0.43, 0.40, 0.36)


# -- the path as stacked spectra give it ---------------------------------------
def path_as_measured(u, z, points=9, steps=12):
    """Proper Mpc: the model's mean transmission in BAND fitted with a constant
    opacity per proper length, as Becker et al. 2021 and Zhu et al. 2023 do.
    Their free normalization would add 1%."""
    lam = np.linspace(*BAND, points)
    y = np.array([math.exp(-u.continuum_depth(z, min(z, (1.0 + z) * v / BAND[1] - 1.0), steps))
                  for v in lam])
    g = rs.gao_shape(z, lam)
    i = int(np.argmin(np.abs(y[:-1] - 0.4)))         # start from the point nearest e^-1
    k = -math.log(y[i]) / g[i]
    for _ in range(12):
        m = np.exp(-k * g)
        J = -g * m
        k += float(J @ (y - m) / (J @ J))
    return rs.gao_path(z, k)


def path_rows(u, bg, name):
    rows, cosmology, _ = PATHS[name]
    out = []
    for z, v, a, b in rows:
        f = _h_ratio(bg, z, cosmology)
        m = path_as_measured(u, z)
        out.append(dict(z=z, value=v * f, plus=a * f, minus=b * f, model=m,
                        pull=sf._pull(m, v * f, a * f, b * f)))
    return out


def neutral_pulls(x_hi, neutral="davies2025"):
    """Pulls of the neutral fraction before z = 6.5 against a function of z."""
    if neutral == "davies2025":
        return [max(0.0, (x_hi(z) - v) / s) for z, v, s in DAVIES2025_FITTED]
    if neutral == "spina2024":
        s = SPINA2024
        return [(x_hi(s["z"]) - s["value"]) / s["sigma"]]
    raise ValueError(f"unknown neutral fractions {neutral!r}")


# -- clouds that respond to the light ------------------------------------------
def response(base, Y, x, xi, quasars="kulkarni2019_m21", at=sc.POINTS, rounds=4, **kw):
    """absorber_late for clouds whose number goes as Gamma^-xi above Z_LATE,
    and how far the last round moved it below z = 6 [dex]. Gamma is that of the
    ionized gas, so the mean rate over the ionized fraction.

    Fewer photons get through more clouds, which lowers Gamma again. If Gamma
    goes as 1 / opacity, the round's result d' solves
    d' = -xi (log Gamma + d - d' - log Gamma_0). Before overlap it falls less
    than that, so each round goes half of the way."""
    dex = np.interp(Z_RESPONSE, np.linspace(Z_RESPONSE[0], Z_RESPONSE[-1], len(_START)), _START)
    dex = dex * xi / XI
    move = None
    for _ in range(rounds):
        _, rei, u = rs.background(base, Y, x, quasars, clouds=sc.clouds(x, at), z_min=Z_LATE - 0.1,
                                  absorber_late=tuple(zip(Z_RESPONSE, map(float, dex))), **kw)
        g = np.array([math.log10(u.rates(z)["Gamma_HI"] / max(rei.Q_HII(z), 1e-3))
                      for z in Z_RESPONSE])
        new = np.clip(-xi * (g - g[0] + dex) / (1.0 - xi), 0.0, 2.0)
        move = float(np.max(np.abs(new - dex)[np.array(Z_RESPONSE) < 6.0]))
        dex = 0.5 * (dex + new)
    return tuple(zip(Z_RESPONSE, map(float, dex))), move


# -- model and pulls -----------------------------------------------------------
def residuals(base, Y, p, x, *, paths="gaikwad2026", neutral="davies2025", z_late=Z_LATE,
              xi=None, late=None, more=None, **kw):
    """Pulls by data set, as small_cloud_check.residuals with the early paths and
    the newer limits on neutral gas. paths and neutral None keep the older data.
    With xi the clouds respond to the light and the late slope is not used, nor
    is it where late gives the solver's absorber_late. more(rei, u, out) may
    change the pulls at the end."""
    x = tuple(map(float, x))
    y = x[:len(sc.NAMES)]

    def extra(rei, u, out):
        if paths is not None:
            del out["Becker2021_mfp_z6"]
            out["early_paths"] = [r["pull"] for r in path_rows(u, base.bg, paths)]
        if neutral is not None:
            older = sum(r["z"] < 6.5 for r in sf.NEUTRAL_A)
            out["neutral_A"] = neutral_pulls(rei.x_HI, neutral) + out["neutral_A"][older:]
        if more is not None:
            more(rei, u, out)
    if late is None:
        late = (z_late, x[I_LATE]) if xi is None else response(
            base, Y, y, xi, kw.get("quasars", "kulkarni2019_m21"), resolution=sf.FIT_RESOLUTION)[0]
    return sc.residuals(base, Y, p, y, late=late, extra=extra, **kw)


def xs(f):
    return tuple(f["x"][n] for n in NAMES)


def _run(task):
    parameter_set, Y, x0, fixed, kw = task
    base, p = sf._context(parameter_set)
    return hf.fit(base, Y, p, x0, fixed=fixed, run=residuals, not_data=NOT_DATA, space=SPACE, **kw)


# -- comparisons ---------------------------------------------------------------
def early_record(base, Y, x, quasars, late, uv=None):
    """Every measurement after z = 4.5 beside the model at x. uv holds more of
    the solver's options. Where it counts the photons, its rate is already that
    of the ionized gas."""
    clouds = sc.clouds(x[:len(sc.NAMES)])
    src, rei, u = rs.background(base, Y, x, quasars, clouds=clouds, z_min=2.35, absorber_late=late,
                                **(uv or {}))
    out = dict(paths={})
    for name, (_, _, source) in PATHS.items():
        rows = path_rows(u, base.bg, name)
        out["paths"][name] = dict(source=source, rows=rows, chi2=sum(r["pull"] ** 2 for r in rows))
    rows = []
    for z, _, (v, a, b) in GAIKWAD2023:
        f = _h_ratio(base.bg, z, GAIKWAD2023_COSMOLOGY) / (GAIKWAD2023_COSMOLOGY["h"] * (1.0 + z))
        m = u.mean_free_path(z)["912"]
        rows.append(dict(z=z, value=v * f, plus=a * f, minus=b * f, model=m,
                         pull=sf._pull(m, v * f, a * f, b * f)))
    out["paths"]["gaikwad2023_forest"] = dict(
        source="Gaikwad et al. 2023, from the Lyman-alpha forest", rows=rows,
        chi2=sum(r["pull"] ** 2 for r in rows))
    out["neutral"] = dict(
        davies2025=[dict(z=z, value=v, sigma=s, model=rei.x_HI(z)) for z, v, s in DAVIES2025],
        spina2024=dict(SPINA2024, model=rei.x_HI(SPINA2024["z"]),
                       model_at_limit=rei.x_HI(SPINA2024["z_limit"]),
                       pull=(rei.x_HI(SPINA2024["z"]) - SPINA2024["value"]) / SPINA2024["sigma"]),
        z_end=rei.summary()["z_HII_full"])
    # clouds: the fitted factor beside the one that the fading light calls for
    zs = [round(4.4 + 0.1 * i, 6) for i in range(19)]
    gamma = [u.rates(z)["Gamma_HI"] / (1.0 if u.count_photons else rei.Q_HII(z)) for z in zs]
    g0 = u.rates(Z_LATE)["Gamma_HI"]
    plain = absorber_distribution(evolution=clouds)
    n = rei.n_H_per_mpc3
    per_atom = [(src.n_dot_galaxies(z) + src.n_dot_quasars(z, "H")) / n for z in zs]
    # recombinations per second and hydrogen atom in ionized gas without clumps
    once = [rei._rates(z)[1] / rei._clump(z) for z in zs]
    out["table"] = dict(
        z=zs, path=[path_as_measured(u, z) for z in zs], local=[u.mean_free_path(z)["912"] for z in zs],
        neutral=[rei.x_HI(z) for z in zs], gamma12=[1e12 * g for g in gamma],
        cloud_factor=[10.0 ** (u.abs.log_factor(z, 17.0) - plain.log_factor(z, 17.0)) for z in zs],
        response={f"{q:g}": [max(1.0, (g / g0) ** -q) for g in gamma] for q in (0.33, XI, 1.0)},
        photons_per_atom_per_gyr=[v * 3.15576e16 for v in per_atom],
        photons_per_recombination=[a / b for a, b in zip(per_atom, once)])
    return out


def _full(task):
    """Every comparison of small_cloud_check at full resolution, and the new ones."""
    parameter_set, Y, x, label, quasars, late = task
    y = x[:len(sc.NAMES)]
    out = gc.full(parameter_set, Y, y, label, quasars, sc.NAMES, sc.clouds, late)
    out["x"] = dict(zip(NAMES, map(float, x)))
    del out["clouds"]["factor_on_published"], out["clouds"]["thin_share_of_opacity"]
    out["sizes"] = sc.size_record(absorber_distribution(evolution=sc.clouds(y), late=late))
    base, _ = sf._context(parameter_set)
    out["early"] = early_record(base, Y, x, quasars, late)
    return out


def _brief_record(task):
    """What a fit says about the time after z = 4.5, for the ladder."""
    parameter_set, Y, x, kw = task
    base, _ = sf._context(parameter_set)
    y = x[:len(sc.NAMES)]
    late, move = (kw.get("z_late", Z_LATE), x[I_LATE]), None
    if kw.get("xi") is not None:
        late, move = response(base, Y, y, kw["xi"], kw["quasars"], resolution=sf.FIT_RESOLUTION)
    _, rei, u = rs.background(base, Y, y, kw["quasars"], clouds=sc.clouds(y), z_min=4.4,
                              resolution=sf.FIT_RESOLUTION, absorber_late=late)
    out = dict(paths=[dict(z=r[0], model=path_as_measured(u, r[0])) for r in GAIKWAD2026],
               z_end=rei.summary()["z_HII_full"], neutral_5p6=rei.x_HI(5.6),
               gamma12={f"{z:g}": 1e12 * u.rates(z)["Gamma_HI"] for z in (4.5, 5.0, 5.5, 5.7)})
    if move is not None:
        out["cloud_factor"] = {f"{z:g}": 10.0 ** d for z, d in late if z in (4.5, 5.0, 5.3, 5.5, 5.7, 6.0)}
        out["last_move_dex"] = move
    return out


# -- the check -----------------------------------------------------------------
PROFILED = ("late_slope", "kappa")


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
    prev = read(Path(__file__).resolve().parents[1] / "runs" / "small_cloud_check.json")["fit"]
    x_prev = sc.xs(prev) + (0.0,)
    hold = {sc.I_HE: x_prev[sc.I_HE], sc.I_CURVE: 0.0}
    still = {**hold, I_LATE: 0.0}
    kw = dict(quasars="kulkarni2019_m21", tau="desi")
    res = dict(solver=SOLVER_VERSION, parameter_set=p.name, helium_mass_fraction=Y,
               environment=dict(python=platform.python_version(), platform=platform.platform(),
                                camb=camb.__version__, numpy=np.__version__,
                                scipy=scipy.__version__),
               fit_resolution=sf.FIT_RESOLUTION, fit_z_min=hf.Z_MIN, parameters=list(NAMES),
               z_late=Z_LATE, xi=XI, band=BAND,
               data=dict(paths=GAIKWAD2026, neutral=DAVIES2025_FITTED))
    t0 = time.time()

    def task(x0, fixed=None, **k):
        return (sf.PARAMETER_SET, Y, tuple(map(float, x0)), dict(hold if fixed is None else fixed), k)

    def many(tasks, label):
        fits = hf.fit_all(tasks, workers, cache, run=_run)
        print(f"{time.time() - t0:.0f} s: {label}, {len(fits)} fits, lowest chi2 "
              f"{min(f['chi2_total'] for f in fits):.3f}", flush=True)
        return fits

    def lowest(fits):
        return min(fits, key=lambda f: f["chi2_total"])

    # the last fit beside the new data, before any change
    r = residuals(base, Y, p, x_prev, **kw)
    res["previous_fit"] = dict(chi2={k: sum(v * v for v in q) for k, q in r.items()},
                               chi2_total=sum(v * v for q in r.values() for v in q),
                               n_data=sum(len(q) for k, q in r.items() if k not in NOT_DATA),
                               early=_brief_record((sf.PARAMETER_SET, Y, x_prev, kw)))
    x_free = x_prev[:-1] + (3.0,)
    ladder = {
        "paths in the fit": (x_prev, still, dict(kw, neutral=None)),
        "newer limits on neutral gas": (x_prev, still, kw),
        "neutral gas as Spina et al. 2024": (x_prev, still, dict(kw, neutral="spina2024")),
        "clouds respond to the light": (x_prev, still, dict(kw, xi=XI)),
        "clouds free": (x_free, hold, kw),
        "clouds free, neutral gas as Spina et al. 2024": (x_free, hold, dict(kw, neutral="spina2024")),
    }
    other = {
        "clouds free, from the opposite side": (x_prev[:-1] + (8.0,), hold, kw),
        "clouds free, from late reionization": (
            x_free[:3] + (0.7,) + x_free[4:], hold, kw),
    }
    # the slow one first, so that the others run beside it
    order = sorted(ladder, key=lambda n: ladder[n][2].get("xi") is None)
    got = many([task(*ladder[n][:2], **ladder[n][2]) for n in order]
               + [task(x, f, **k) for x, f, k in other.values()], "one change at a time")
    fits = dict(zip(order + list(other), got))
    # Spina et al.'s neutral gas pulls toward a later end, which is another valley
    name = "clouds free, neutral gas as Spina et al. 2024"
    x_late = xs(fits["neutral gas as Spina et al. 2024"])[:-1] + (3.0,)
    fits[name] = lowest([fits[name]] + many([task(x_late, hold, **dict(kw, neutral="spina2024"))],
                                            "with a later end"))
    starts = [fits["clouds free"]] + [fits[n] for n in other]
    best = lowest(starts)
    free, cov = gc._curvature(task(xs(best), **kw), residuals, SPACE)
    points = gc.profile_starts(xs(best), free, cov, PROFILED, SPACE)
    prof = many([task(x, {**hold, NAMES.index(n): v}, **kw) for n, v, x in points], "profiles")
    cand = lowest([best] + prof)
    best = lowest([many([task(xs(cand), **kw)], "polish")[0], cand])
    if best["n_free"] < len(NAMES) - len(hold):      # a profile point is the lowest: free it
        best = dict(best, n_free=len(NAMES) - len(hold), fixed={NAMES[i]: v for i, v in hold.items()})
    res["starts"] = [_short(f, hold, kw) for f in starts]
    res["ladder"] = {n: _short(best if n == "clouds free" else fits[n], f, k)
                     for n, (_, f, k) in ladder.items()}
    res["fit"] = dict(best, **hf.physical(best), settings=dict(kw))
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
        # the paths and the neutral gas
        "Zhu et al. 2023's paths": (xm, hold, dict(kw, paths="zhu2023")),
        "Gaikwad et al. 2026, uniform foreground": (xm, hold, dict(kw, paths="gaikwad2026_uniform")),
        "McGreer et al. 2015's limits": (xm, hold, dict(kw, neutral=None)),
        # the clouds
        "clouds free from z = 4.75": (xm, hold, dict(kw, z_late=4.75)),
        "clouds free from z = 5": (xm[:-1] + (8.0,), hold, dict(kw, z_late=5.0)),
        "without the counts of thick clouds": (xm, hold, dict(kw, counts=False)),
        "with Songaila & Cowie 2010's counts": (xm, hold, dict(kw, songaila=True)),
        "clouds respond with half the power": (xm, still, dict(kw, xi=0.33)),
        # sources and rates
        "Shen et al. 2020": (xm, hold, dict(kw, quasars="shen2020")),
        "galaxy index 1": (xm, hold, dict(kw, galaxy_alpha=1.0)),
        "without Gaikwad et al. 2023": (xm, hold, dict(kw, drop=("Gaikwad2023", "Gaikwad2023_late"))),
    }
    order = sorted(variants, key=lambda n: variants[n][2].get("xi") is None)
    vfits = dict(zip(order, many([task(variants[n][0], variants[n][1], **variants[n][2])
                                  for n in order], "variants")))
    res["variants"] = {n: _short(vfits[n], fx, k) for n, (_, fx, k) in variants.items()}
    jobs = [(sf.PARAMETER_SET, Y, xs(res[g][n]), res[g][n]["settings"])
            for g in ("ladder", "variants") for n in res[g]]
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            early = list(ex.map(_brief_record, jobs))
    else:
        early = [_brief_record(j) for j in jobs]
    for (g, n), e in zip(((g, n) for g in ("ladder", "variants") for n in res[g]), early, strict=True):
        res[g][n]["early"] = e
    res["models"] = {"early paths": _full((sf.PARAMETER_SET, Y, xm, "early paths", kw["quasars"],
                                           (Z_LATE, xm[I_LATE])))}
    print(f"{time.time() - t0:.0f} s: full-resolution model", flush=True)
    return res


def replay(out, rtol=1e-6):
    """Recompute the pulls at the stored fit and compare."""
    r = read(Path(out) / "early_path_check.json")
    base, p = sf._context(r["parameter_set"])
    f = r["fit"]
    got = residuals(base, r["helium_mass_fraction"], p, xs(f), **f["settings"])
    if {k: len(v) for k, v in got.items()} != {k: len(v) for k, v in f["pulls"].items()}:
        raise ValueError("early path mismatch in the data sets")
    for k, vals in got.items():
        for i, (a, b) in enumerate(zip(vals, f["pulls"][k])):
            if not math.isclose(a, b, rel_tol=rtol, abs_tol=1e-7):
                raise ValueError(f"early path mismatch at {k}[{i}] ({a} vs {b})")
    others = [s["chi2_total"] for s in r["starts"]]
    others += [pt["chi2_total"] for prof in r["profiles"].values() for pt in prof["points"]]
    if f["chi2_total"] > min(others) + 1e-9:
        raise ValueError("the stored fit is not the lowest chi2 found")


def report(res):
    def line(label, f):
        x, c = f["x"], f["chi2"]
        print(label, "chi2 %.2f (%d, %d free)" % (f["chi2_total"], f["n_data"], f["n_free"]),
              {k: round(f[k], 3) for k in ("f6", "kappa", "quasar_scale", "island_radius_cmpc",
                                           "quasar_index")}, "f3 %.3f" % f["escape_fraction_at"]["3"],
              "small %.3f %.2f near %.3f %.2f thick %.3f %.2f" % tuple(
                  x[NAMES[i]] for i in (sc.I_DEX, sc.I_SLOPE, sc.I_NDEX, sc.I_NSLOPE, sc.I_TDEX,
                                        sc.I_TSLOPE)),
              "late %.2f" % x["late_slope"], {k: round(v, 2) for k, v in c.items()}, f["at_bound"])
        if "early" in f:
            e = f["early"]
            print("    paths", [round(r["model"], 2) for r in e["paths"]], "end %.2f" % e["z_end"],
                  "x(5.6) %.3f" % e["neutral_5p6"], {k: round(v, 3) for k, v in e["gamma12"].items()},
                  {k: round(v, 2) for k, v in e.get("cloud_factor", {}).items()}, e.get("last_move_dex"))
    f = res["previous_fit"]
    print("previous fit, not refitted: chi2 %.1f (%d)" % (f["chi2_total"], f["n_data"]),
          {k: round(v, 1) for k, v in f["chi2"].items()},
          "paths", [round(r["model"], 2) for r in f["early"]["paths"]])
    for name, f in res["ladder"].items():
        line(name, f)
    line("fit", res["fit"])
    print("errors", {k: round(v, 3) for k, v in res["parabolic_errors"].items()})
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
    report_model(res["models"]["early paths"])


def report_model(m):
    e, s = m["early"], m["reionization"]["summary"]
    print("tau %.4f" % s["tau"], "H %.2f He half %.2f full %.2f" % (
        s["z_HII_full"], s["z_HeIII_half"], s["z_HeIII_full"]))
    for n, v in e["paths"].items():
        print("   ", n, "chi2 %.1f" % v["chi2"], [(r["z"], round(r["value"], 2), round(r["model"], 2),
                                                 round(r["pull"], 1)) for r in v["rows"]])
    print("    neutral", [(r["z"], r["value"], r["sigma"], round(r["model"], 3))
                          for r in e["neutral"]["davies2025"]], e["neutral"]["spina2024"])
    t = e["table"]
    for i, z in enumerate(t["z"]):
        print("    z %.1f path %.2f local %.2f x %.3f Gamma %.3f clouds %.2f response %s photons/atom/Gyr %.2f per recombination %.2f"
              % (z, t["path"][i], t["local"][i], t["neutral"][i], t["gamma12"][i], t["cloud_factor"][i],
                 {k: round(v[i], 2) for k, v in t["response"].items()},
                 t["photons_per_atom_per_gyr"][i], t["photons_per_recombination"][i]))
    for n, v in m["rates"].items():
        if isinstance(v, dict) and "chi2" in v:
            print("    rates", n, "chi2 %.1f" % v["chi2"], [round(q, 2) for q in v["model_over_measured"]])
    q = m["sizes"]
    print("    half opaque", {k: round(q["half_opaque"][k], 2) for k in ("value", "model", "pull")},
          "Songaila", round(q["songaila2010"]["chi2"], 1),
          [(r["z"], r["value"], round(r["model"], 2), round(r["pull"], 1)) for r in q["songaila2010"]["rows"]])
    print("    counts", [(r["z"], r["value"], round(r["model"], 2)) for r in m["clouds"]["counts"]["rows"]])
    print("    DESI chi2 %.1f" % m["absorbers"]["desi"]["chi2"], "f_esc(3) %.3f" % m["galaxies"]["pahl2021"]["model"])
    print("    emissivity", {n: (round(v["chi2"], 1), v["n"]) for n, v in m["emissivity"].items()})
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
    write(args.out / "early_path_check.json", res)
    report(res)
    print(f"{time.time() - t0:.0f} s with {args.workers} workers")


if __name__ == "__main__":
    main()
