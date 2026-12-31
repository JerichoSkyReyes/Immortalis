"""Why does the model's helium lose its last electron too early, and get too hot?

GAS_MIX.md left helium done at z = 3.11 and the gas afterwards a third hotter
than measured. This check finds two causes and fits the model again without them.

  spectrum    one power law up to 1 keV gives the quasars about twice the X-rays
              that telescopes see. Here it bends at 54.4 eV so that it reaches the
              measured light at 2 keV (quasar_xray), by one of SHAPES
  photons     helium is ionized by the photons that He II absorbs in the model
              (uv_background, count_helium), not by all photons above 54.4 eV
  bubbles     a 3-D box of quasars says how far their light goes in the bubbles
              before it meets He II (helium_box)
  forest      the measured rates move to the model's own gas (helium_forest), and
              the model's light to what a typical spectrum sees of light that is
              strong near quasars and absent outside the bubbles
  gas         every patch is heated by the fitted light itself (patch_gas)
  fits        with the temperatures measured at z = 2 to 3.8 and the X-ray light as
              new data. Steps from the last study, variants, and quantities that
              no fit has used

    python -m validation.helium_end_check --cache FILE    # 25 minutes with 4 workers

HELIUM_END.md holds the results.
"""
import argparse
from functools import lru_cache
import math
import os
from pathlib import Path
import platform
import time

import numpy as np

from immortalis.uv_background import E_HEII, E_HI, SOLVER_VERSION
from . import gas_cloud_check as gc
from . import gas_mix_check as gm
from . import helium_box as hb
from . import helium_fit_check as hf
from . import helium_forest as fo
from . import island_box as ib
from . import island_size_check as iz
from . import patch_gas
from . import photon_count_check as pc
from . import quasar_light_check as ql
from . import quasar_xray as qx
from . import rate_gap_check as rg
from . import rate_temperature_check as rt
from . import source_fit_check as sf
from .fast_solver import fast
from .igm_check import T0_DATA, temperature_data
from .qualification import read, write
from .uv_background_check import BB13_GAMMA

LAST = "gas_mix_check.json"
SPLIT = 150.0                      # eV; harder photons leave the bubbles (arXiv:1511.05992)
Z_MIN = 1.95                       # below the last measured temperature
FULL = 140                         # steps of the solver per factor of four, for the results. The fits use half

# -- model and pulls -------------------------------------------------------------------------
NAMES = gm.NAMES + ("log10_xray",)
I_X, I_FRONT, I_S, I_A = (NAMES.index(n) for n in ("log10_xray", "front_temperature", "log10_quasar_scale",
                                                   "quasar_index"))
SPACE = (NAMES, (list(gm.SPACE[1][0]) + [-5.0], list(gm.SPACE[1][1]) + [-2.5]),
         tuple(gm.SPACE[2]) + (0.1,), tuple(gm.SPACE[3]) + (0.05,))
NOT_DATA, XI = gm.NOT_DATA, gm.XI
BREAK = E_HEII * 1.0002            # just above the edge of He II, eV
E_TOP = 1000.0                     # eV, where the model's quasar light ends
# How the unseen light joins the X-rays: one power law from 54.4 eV up to an energy [eV],
# and the index above it. A straight line up to 2 keV, the templates of Hopkins et al. 2007
# (50 A) and Marconi et al. 2004, and the X-rays that Laor et al. 1997 saw down to 0.2 keV
SHAPES = dict(line=(2000.0, 0.9), hopkins2007=(248.0, 0.9), marconi2004=(1000.0, 0.9), laor1997=(200.0, 1.72))
SHAPE = "hopkins2007"
FAINT = 0.03                       # of the mean light, the least that a typical spectrum is given


def bent(x, shape=None):
    """Fields of the sources whose spectrum goes from its value at 54.4 eV to the
    measured light at 2 keV. x[I_X] is log10 of that light over the counted light at
    912 A, all of it, not the part that the fit uses. shape names one of SHAPES."""
    join, above = SHAPES[shape or SHAPE]
    here = x[I_S] - x[I_A] * math.log10(E_HEII / E_HI)
    slope = max((here - x[I_X] - above * math.log10(qx.E_X / join)) / math.log10(join / E_HEII), 0.05)
    if join >= E_TOP:
        return dict(quasar_break_ev=BREAK, quasar_alpha_high=slope)
    return dict(quasar_break_ev=(BREAK, join), quasar_alpha_high=(slope, above))


def options(x, paths=None, split=SPLIT, xray=True, shape=None):
    """The options of rate_shape_check.background that hold the helium."""
    out = dict(spectrum=bent(x, shape)) if xray else {}
    if paths is not None:
        out.update(count_helium=True, helium_paths=tuple(map(tuple, paths)), helium_split_ev=split)
    return out


class Gas:
    """The patches of a solved model in its own light."""

    def __init__(self, u, x, split=SPLIT, front=None):
        edge = None
        if not u.count_helium:                                     # as gas_mix_check
            above = u.sources.quasar_alpha_high or x[I_A]
            edge, soft = gm.bubble_heat(above[0] if isinstance(above, tuple) else above, split)
            self.outside = lambda z: max(1.0 - u.reionization.Q_HeIII(z), 0.0) ** soft
        else:
            self.outside = u.outside
        self.patches = patch_gas.PatchGas(u.bg, u.n_H0, u.chi, patch_gas.light(u, edge),
                                          front=front(u) if callable(front) else 1e4 * (x[I_FRONT] if front is None else front),
                                          z_min=Z_MIN)
        self.w = self.patches.shares(u.x_HI)

    def at(self, zs, bubbles=False):
        return self.patches.gas(zs, self.w, self.outside, bubbles)


def low_pulls(gas, names):
    """Pulls of the temperatures measured below z = 4."""
    return [sf._pull(gas[z][0], *T) for n in names for z, T, _ in T0_DATA[n]["rows"] if z < 4.0]


# -- the helium forest ------------------------------------------------------------------------
class Typical:
    """What a typical stretch of the helium forest sees of the light, over the mean light in
    the bubbles, from the rows of helium_box.uneven."""

    def __init__(self, rows):
        self.during = np.array([r for r in rows if r[0] > 0.0])[::-1]
        self.after = np.array([r for r in rows if r[0] <= 0.0]).reshape(-1, len(rows[0]))

    def at(self, z, v, z_end, depth):
        """At z, with v of space outside the bubbles, or since z_end when v = 0. depth is
        the optical depth in even light."""
        x, t = ((math.log(v), np.log(self.during[:, 0])) if v > 0.0
                else (z_end - z, np.concatenate([[0.0], -self.after[:, 0]])))
        y = self.during[:, 1:] if v > 0.0 else np.concatenate([self.during[:1, 1:], self.after[:, 1:]])
        d = np.log(np.clip(depth, hb.DEPTHS[0], hb.DEPTHS[-1]))
        return max(float(np.interp(d, np.log(hb.DEPTHS), [np.interp(x, t, c) for c in y.T])), FAINT)


# Studies of the helium forest, and the measured temperatures that they took for the gas. None: the
# simulation that Worseck et al. 2019 describe, which Makan et al. 2022 use too. Gaikwad et al.
# 2025 let the light vary from place to place and give its mean over all space, He II included.
STUDIES = {"worseck2019": (hf.WORSECK2019, None), "makan2022": (hf.MAKAN2022, None),
           "gaikwad2025": (ql.GAIKWAD2025, "Gaikwad2021")}


def helium_end(u):
    """Redshift at which the last helium outside the bubbles is ionized, 0 if none."""
    if u.count_helium:
        return u.z_helium_end or 0.0
    return (u.reionization.events["HeIII_full"] or [0.0])[0]


AT_DEPTHS = [0.5 * (q[0] + q[1]) for q in fo.WORSECK_DEPTHS]


def beyond(u):
    """dex of light that a depth of WORSECK_DEPTHS needs here beyond their simulation."""
    return [fo.Forest(u.bg, u.n_H0, u.chi, z).zero(q[2]) - math.log10(1e-15 * r[2])
            for z, q, r in zip(AT_DEPTHS, fo.WORSECK_DEPTHS, hf.WORSECK2019["rates"], strict=True)]


def forest_rows(u, gas, typical=None, study="worseck2019"):
    """Measured rates of He II [1e-15/s] moved to the model's gas in the bubbles, beside what
    a typical spectrum sees of the model's light. typical None takes the light as even."""
    (data, taken), out = STUDIES[study], []
    more = None if taken else beyond(u)
    for kind in ("rates", "limits"):
        for r in data[kind]:
            z = 0.5 * (r[0] + r[1])
            f, own = fo.Forest(u.bg, u.n_H0, u.chi, z), gas.at([z], bubbles=True)[z]
            mean, v = u.rates(z)["Gamma_HeII"], gas.outside(z)
            row = dict(kind=kind, z=z, published=r[2], errors=r[3:], outside=v, mean=1e15 * mean, T0=own[0], gamma=own[1])
            if taken is None:
                depth = float(np.interp(z, AT_DEPTHS, [q[2] for q in fo.WORSECK_DEPTHS]))
                there = mean * 10.0 ** np.interp(z, AT_DEPTHS, more)
                share = 1.0 if typical is None else typical.at(z, v, helium_end(u) or z, f.depth(there, own))
                row.update(move=f.move(depth, own), depth=f.depth(there * share, own), measured_depth=depth)
            else:
                t = T0_DATA[taken]["rows"]
                there = [float(np.interp(z, [q[0] for q in t], [q[k][0] for q in t])) for k in (1, 2)]
                share = 1.0 - v
                row["move"] = f.rate(f.depth(1e-15 * r[2], there), own) - math.log10(1e-15 * r[2])
            out.append(dict(row, model=1e15 * mean * share))
    return out


def waiting(u, gas, z):
    """Share of all helium that is outside the bubbles and still has an electron."""
    return gas.outside(z) * u.he2_outside(z) if u.count_helium else max(1.0 - u.reionization.Q_HeIII(z), 0.0)


def helium_left(u, gas, z, own=None):
    """Share of the helium that still has an electron, averaged over space: that outside the
    bubbles, and the little that recombines inside them in their mean light. own is the gas
    in the bubbles at z."""
    inside = fo.Forest(u.bg, u.n_H0, u.chi, z).left(u.rates(z)["Gamma_HeII"], own or gas.at([z], bubbles=True)[z])
    return waiting(u, gas, z) + (1.0 - gas.outside(z)) * inside


def taken(u, gas, z, d=0.1):
    """Share of the photons above 54.4 eV given off around z that ionize helium outside the bubbles."""
    done = (waiting(u, gas, z + d) - waiting(u, gas, z - d)) / (2.0 * d) * (1.0 + z) * u.bg.H(1.0 / (1.0 + z))
    return done * u.chi * u.reionization.n_H_per_mpc3 / u.sources.n_dot_quasars(z, "He")


def helium_light(u, gas, uneven):
    """Through time, for the page: the rate of He II [1/s] in the mean light of the bubbles and
    in the light that a typical spectrum sees, the share of space outside the bubbles and that
    of helium that still has an electron."""
    typical, more, out = Typical(uneven), beyond(u), []
    for i in range(37):
        z = round(2.2 + 0.05 * i, 6)
        f, own = fo.Forest(u.bg, u.n_H0, u.chi, z), gas.at([z], bubbles=True)[z]
        mean, v = u.rates(z)["Gamma_HeII"], gas.outside(z)
        share = typical.at(z, v, helium_end(u) or z, f.depth(mean * 10.0 ** np.interp(z, AT_DEPTHS, more), own))
        out.append(dict(z=z, mean=mean, typical=mean * share, outside=v, he2=helium_left(u, gas, z, own)))
    return out


def forest_pulls(rows, remaining=fo.REMAINING_DEX):
    rates, limits = [], []
    for r in rows:
        there = r["published"] * 10.0 ** r["move"]
        if r["kind"] == "limits":
            limits.append(hf.LIMIT_SIGMA * r["model"] / there)
            continue
        plus, minus = math.log10(1.0 + r["errors"][0] / r["published"]), -math.log10(1.0 - r["errors"][1] / r["published"])
        rates.append(sf._pull(math.log10(r["model"] / there), 0.0, math.hypot(plus, remaining), math.hypot(minus, remaining)))
    return rates, limits


def remaining(study):
    """What the published errors leave out, dex. Those of Gaikwad et al. 2025 are complete."""
    return 0.0 if study == "gaikwad2025" else fo.REMAINING_DEX


def residuals(base, Y, p, x, *, paths=None, uneven=None, split=SPLIT, xray=qx.LIGHT, shape=None, forest="worseck2019",
              move=True, low=("Gaikwad2021",), temperatures=rt.TEMPERATURES, front=None, keep=None, **kw):
    """Pulls by data set, as gas_mix_check.residuals, with the gas in the model's own light,
    the helium forest as forest_rows has it and the X-ray light xray = (log10, error),
    None for one power law up to 1 keV. low names the temperatures measured below z = 4.
    Without paths helium is ionized as before, by all photons above 54.4 eV; without
    move its measured rates stay as published. front(u) gives the temperature behind the
    edges of a solved model at a redshift (front_heat). keep(u, gas) gets the solved model."""
    x = tuple(map(float, x))

    def more(rei, u, out):
        own = Gas(u, x, split, front)
        gas = own.at(rt.Z_AT + tuple(z for z, _, _ in T0_DATA["Gaikwad2021"]["rows"]))
        diff = [math.log10(1e12 * u.rates(z)["Gamma_HI"]) - lg for z, lg, _, _ in BB13_GAMMA]
        out["BeckerBolton2013"], s = rt.bb13_pulls(diff, gas)
        out["BB13_common_shift"] = [s]
        out["early_rates"] = rt.early_pulls(u, gas, "davies2024")
        for name, v in zip(("gas_temperature", "gas_slope"), rt.temperature_pulls(gas, temperatures)):
            if v:
                out[name] = v
        if low:
            out["late_temperature"] = low_pulls(gas if set(low) <= {"Gaikwad2021", "Hiss2018"} else own.at(
                sorted({z for n in low for z, _, _ in T0_DATA[n]["rows"]})), low)
        if move and forest:
            out["HeII_rates"], out["HeII_limits"] = forest_pulls(forest_rows(
                u, own, Typical(uneven) if uneven else None, forest), remaining(forest))
        if not forest:
            del out["HeII_rates"], out["HeII_limits"]
        if xray is not None:
            out["xray_light"] = [(x[I_X] - xray[0]) / xray[1]]
        if keep is not None:
            keep(u, own)
    return pc.residuals(base, Y, p, x[:len(pc.NAMES)], rates=rg.rate_pulls("new"), more=more,
                        options=options(x, paths, split, xray is not None, shape), z_min=Z_MIN,
                        helium=forest if forest and not move else "worseck2019",
                        drop=("Gaikwad2023", "Gaikwad2023_late"), **kw)


# -- the box of quasars ----------------------------------------------------------------------
BOX, SEEDS = dict(size=400.0, cells=96), (1, 2, 3, 4)
SLICES = (0.8, 0.5, 0.2, 0.05)     # shares of space outside the bubbles whose middle plane is kept
OTHER_BOXES = {
    "smaller cells": dict(cells=128), "smaller box": dict(size=300.0),
    "quasars shine 10 Myr": dict(lifetime=10.0), "quasars shine 150 Myr": dict(lifetime=150.0),
    "quasars anywhere": dict(bias=0.0), "quasars 4 times brighter": dict(brightness=4.0),
    "only bright quasars": dict(faint=-23.0)}
FITTED_BOXES = tuple(OTHER_BOXES)[2:6]
# A model near the fitted one gives the box its light and clouds, and first paths give that
# model. The box of the fitted model then says whether it mattered.
START = dict(log10_f6=-0.82, kappa=1.76, log10_quasar_scale=-0.427, quasar_index=1.16, absorber_dex=0.105,
             absorber_slope=0.21, thick_dex=0.118, thick_slope=-0.15, near_dex=0.067, near_slope=-4.56,
             log10_xray=-3.46)
FIRST_PATHS = tuple((v, l, 0.94 - 0.46 * v ** 0.55) for v, l in zip(hb.LEVELS + (1.0,), (
    9900.0, 3900.0, 1400.0, 550.0, 280.0, 143.0, 76.0, 50.0, 38.0, 30.0, 25.0, 25.0)))


@lru_cache(maxsize=None)
def _power(name, Y):
    return ib.linear_power(sf.get_parameters(name), Y)


def _box(task):
    """What helium_box.record keeps of one box, and its planes where slices asks for them."""
    parameter_set, Y, (seed,), _, o = task
    o, planes = dict(o), []
    rows, size, cells = (o.pop(k) for k in ("rows", "size", "cells"))
    left = list(SLICES) if o.pop("slices", False) else []

    def watch(z, v, he2):
        while left and v <= left[0]:
            left.pop(0)
            planes.append(dict(z=z, outside=v, rows=iz._plane(he2 > 0.5)))
    matter = ib.Matter(ib.density_field(*_power(parameter_set, Y), size, cells, seed), 1.0, z_density=hb.Z_DENSITY)
    out = hb.run(hb.Model(rows), matter, size, seed=seed, watch=watch, **o)
    return dict(hb.record(out), seed=seed, **(dict(planes=planes) if planes else {}))


def box_tasks(name, Y, rows, slices=False, **settings):
    o = dict(BOX, rows=rows, **settings) if not set(settings) & set(BOX) else dict(BOX, **settings, rows=rows)
    return [(name, Y, (s,), {}, dict(o, slices=True) if slices and s == SEEDS[0] else o) for s in SEEDS]


# -- the check -------------------------------------------------------------------------------
def edge_light(index):
    """log10 of the light at 54.4 eV over that at 912 A."""
    return -index * math.log10(E_HEII / E_HI)


def _run(task):
    parameter_set, Y, x0, fixed, kw = task
    base, p = sf._context(parameter_set)
    with fast():
        return hf.fit(base, Y, p, x0, fixed=fixed, run=residuals, not_data=NOT_DATA, space=SPACE,
                      light=edge_light, **kw)


def xs(f):
    return tuple(f["x"][n] for n in NAMES)


def solved(base, Y, p, x, kw):
    """(background, gas, pulls) of a fit."""
    kept = []
    pulls = residuals(base, Y, p, x, keep=lambda *a: kept.append(a), **kw)
    return (*kept[0], pulls)


def spectrum_record(u, split=SPLIT):
    """The quasars' spectrum: its indices, and of the photons above 54.4 eV the share above
    the split and the mean energy that the others bring beside the 54.4 eV."""
    eps, *shape = u.emissivity(3.0)[-1]
    S, w, j0 = u._shape(*map(float, shape)), u.w["HI"], u.j_he2
    j1 = next(j for j, e in enumerate(u.E) if e > split * (1.0 - 1e-9))
    soft, hard = (sum(S[j] * w[j] for j in r) for r in (range(j0, j1), range(j1, len(S))))
    return dict(index=[shape[0], *shape[3::2]], breaks_ev=shape[2::2], hard_share=hard / (soft + hard),
                energy_ev=sum(S[j] * w[j] * (u.E[j] - E_HEII) for j in range(j0, j1)) / soft)


# Gaikwad et al. 2025 (arXiv:2503.04893), their table of measurements: the share of helium that
# still has an electron once most of it is done, beside quasar_light_check.GAIKWAD2025_HEII
LEFT_LATE = ((2.60, 0.008749, 0.017408, 0.005352), (2.70, 0.01456, 0.02356, 0.00848),
             (2.78, 0.02198, 0.04411, 0.01362), (2.88, 0.02263, 0.05512, 0.01305))
Z_SEEN = tuple(round(2.0 + 0.2 * i, 6) for i in range(21))         # where the gas is recorded
AT = (2.4, 2.6, 2.7, 2.8, 3.0, 3.16, 3.42, 3.6, 4.0, 5.0)


def photons_per_helium(u, zs, start=15.0, steps=1300):
    """Photons above 54.4 eV that quasars have given off by each of zs, per helium atom."""
    grid = np.linspace(start, min(zs), steps + 1)
    made = [u.sources.n_dot_quasars(z, "He") / ((1.0 + z) * u.bg.H(1.0 / (1.0 + z))) for z in grid]
    total = np.concatenate([[0.0], np.cumsum(0.5 * np.add(made[1:], made[:-1]) * (grid[0] - grid[1]))])
    return [float(np.interp(-z, -grid, total)) / (u.chi * u.reionization.n_H_per_mpc3) for z in zs]


def compare(u, own, uneven=None):
    """What the fits do not use, and when things happen, for a solved model."""
    typical, rei = Typical(uneven) if uneven else None, u.reionization
    gas = own.at(sorted({z for d in T0_DATA.values() for z, _, _ in d["rows"]} | set(Z_SEEN)))
    sets = temperature_data([dict(z=z, T0=t, gamma=g) for z, (t, g) in gas.items()])
    forest = {}
    for name in STUDIES:
        rows = forest_rows(u, own, typical, name)
        rates, limits = forest_pulls(rows, remaining(name))
        for r, v in zip(rows, rates + limits):
            r["pull"] = v
        forest[name] = dict(rows=rows, chi2=sum(v * v for v in rates), n=len(rates),
                            chi2_limits=sum(v * v for v in limits), n_limits=len(limits))
    he2 = {z: helium_left(u, own, z) for z in {*AT, *(q[0] for q in LEFT_LATE)}}
    left = [dict(z=z, value=v, plus=a, minus=b, model=he2[z], pull=sf._pull(he2[z], v, a, b))
            for z, v, a, b in LEFT_LATE + (ql.GAIKWAD2025_HEII["value"],)]
    left += [dict(z=z, above=v, model=he2[z]) for z, v in ql.GAIKWAD2025_HEII["above"]]
    level = lambda v: pc.date(own.outside, v, 2.0, 8.0)
    paths = ql.helium_2025(u.sources, rei, u, u.bg)
    return dict(
        done=helium_end(u), dates={f"{v:g}": level(v) for v in (0.9, 0.5, 0.1, 0.01)},
        outside={f"{z:g}": own.outside(z) for z in AT}, he2={f"{z:g}": he2[z] for z in AT},
        gas=dict(z=list(Z_SEEN), T0=[gas[z][0] for z in Z_SEEN], gamma=[gas[z][1] for z in Z_SEEN]),
        temperatures={n: {k: d[k] for k in ("chi2_T0", "chi2_gamma", "n", "mean_ratio_T0")} for n, d in sets.items()},
        forest=forest, left=left, paths_228={k: paths[k] for k in ("mean_free_path", "mean_free_path_limits")},
        spectrum=spectrum_record(u),
        photons_per_helium=dict(zip(("3.16", "end"), photons_per_helium(u, (3.16, helium_end(u))))),
        taken={f"{z:g}": taken(u, own, z) for z in (2.8, 3.0, 3.2, 3.4, 3.6, 3.8, 4.0)},
        when=dict(dates={f"{v:g}": pc.date(rei.x_HI, v) for v in pc.LEVELS}, tau=rei.tau,
                  neutral={f"{z:g}": rei.x_HI(z) for z in (5.27, 5.6, 5.9, 6.5, 7.0)},
                  gamma12={f"{z:g}": 1e12 * u.rates(z)["Gamma_HI"] for z in (2.4, 3.0, 4.0, 5.0, 5.6, 6.0)}))


def _compare(task):
    parameter_set, Y, x, kw = task
    base, p = sf._context(parameter_set)
    with fast():
        u, own, pulls = solved(base, Y, p, x, kw)
    return dict(compare(u, own, kw.get("uneven")), chi2_total=sum(v * v for q in pulls.values() for v in q),
                chi2={k: sum(v * v for v in q) for k, q in pulls.items()})


def _numerics(task):
    """The fitted model at another resolution of the solver."""
    parameter_set, Y, x, kw, resolution = task
    base, p = sf._context(parameter_set)
    with fast():
        u, own, pulls = solved(base, Y, p, x, dict(kw, resolution=resolution))
    gas = own.at((2.0, 3.0, 3.8, 5.0))
    return dict(resolution=resolution, helium_done=u.z_helium_end, hydrogen_done=u.z_neutral_end,
                outside={f"{z:g}": own.outside(z) for z in (3.16, 3.42)}, T0={f"{z:g}": t for z, (t, _) in gas.items()},
                chi2_total=sum(v * v for q in pulls.values() for v in q))


def _full(task):
    parameter_set, Y, x, label, kw = task
    with fast():
        return pc._full((parameter_set, Y, x[:len(pc.NAMES)], label, kw))


def page_gas(own, base_gas, dates):
    """The gas for the page: rows by redshift, the summary that gas_mix_check gives of the
    fitted redshifts, and what gas of each date has left at z = 4.2 and 5."""
    P, rows = own.patches, []
    for z in [round(2.0 + 0.1 * i, 6) for i in range(41)]:
        s, lt, g = P.patches(z, own.w, own.outside)
        rows.append(dict(z=z, T0=math.exp(float(s @ lt)), gamma=float(s @ g), outside=own.outside(z), spread=gm.spread(s, lt)))
    left = {}
    for z in (4.2, 5.0):
        i, t = P.node(z)
        a, b = (np.log(P.T_out[q, 0]) for q in (i, i + 1))
        ok = np.isfinite(b)
        left[f"{z:g}"] = np.exp(np.interp(dates, P.dates[ok][::-1], ((1.0 - t) * np.where(np.isfinite(a), a, b) + t * b)[ok][::-1])).tolist()
    summary = rt.gas_record(base_gas)
    summary["spread"] = {f"{z:g}": gm.spread(*P.patches(z, own.w, own.outside)[:2]) for z in base_gas}
    return dict(rows=rows, own_gas=summary, by_date=dict(date=list(dates), T0=left))


def check(workers=1, cache=None):
    from concurrent.futures import ProcessPoolExecutor
    import camb
    import scipy
    p = sf.get_parameters(sf.PARAMETER_SET)
    base, _ = sf._context(sf.PARAMETER_SET)
    last = read(Path(__file__).resolve().parents[1] / "runs" / LAST)
    Y, before, history = last["helium_mass_fraction"], last["fit"], last["histories"]["box"]
    plain = dict(quasars="kulkarni2019_m21", xi=XI, history=[list(v) for v in history["history"]])
    held = {NAMES.index(n): v for n, v in before["fixed"].items()}
    x_last = tuple(before["x"][n] for n in gm.NAMES) + (qx.LIGHT[0],)
    x_start = tuple(dict(before["x"], **START)[n] for n in NAMES)
    t0 = time.time()

    def say(text):
        print(f"{time.time() - t0:.0f} s: {text}", flush=True)

    res = dict(solver=SOLVER_VERSION, parameter_set=p.name, helium_mass_fraction=Y,
               environment=dict(python=platform.python_version(), platform=platform.platform(),
                                camb=camb.__version__, numpy=np.__version__, scipy=scipy.__version__),
               fit_resolution=sf.FIT_RESOLUTION, fit_z_min=Z_MIN, parameters=list(NAMES), xi=XI, split_ev=SPLIT,
               xray=qx.record(base.replace(quasars=plain["quasars"]).epsilon_912), histories={"box": history})

    # the boxes, with the light of a model near the fit
    with fast():
        u = solved(base, Y, p, x_start, dict(plain, paths=FIRST_PATHS))[0]
    rows = hb.model_rows(u)
    names, tasks = ["main"], box_tasks(p.name, Y, rows, slices=True)
    for n, o in OTHER_BOXES.items():
        names.append(n)
        tasks += box_tasks(p.name, Y, rows, **o)
    done = hf.fit_all(tasks, workers, cache, run=_box)
    k = len(SEEDS)
    boxes = {n: done[i * k:(i + 1) * k] for i, n in enumerate(names)}
    planes = boxes["main"][0].pop("planes")
    light = {n: dict(paths=[list(v) for v in hb.paths(r)], uneven=hb.uneven(r)) for n, r in boxes.items()}
    res["boxes"] = {n: dict(settings=dict(BOX, **OTHER_BOXES.get(n, {})), runs=r, shares=list(hb.shares(r)), **light[n])
                    for n, r in boxes.items()}
    res["planes"] = dict(size=BOX["size"], cells=BOX["cells"], planes=planes)
    say(f"{len(tasks)} boxes, helium done at z = %.2f" % np.mean([r["end"] for r in boxes["main"]]))

    # the fits
    main = dict(plain, **light["main"])
    even = dict(paths=[list(v) for v in hb.paths(boxes["main"], even=True)], uneven=None)
    none = {**held, I_X: qx.LIGHT[0]}

    def task(x, fixed=held, **o):
        return p.name, Y, tuple(map(float, x)), dict(fixed), dict(main, **o)

    def many(tasks, label):
        fits = hf.fit_all(tasks, workers, cache, run=_run)
        say(f"{label}, {len(fits)} fits, lowest chi2 {min(f['chi2_total'] for f in fits):.3f}")
        return fits

    def short(f, t):
        out = dict(hf._brief(f), **hf.physical(f))
        out["fixed"] = {NAMES[i]: v for i, v in t[3].items()}
        o = {k: v for k, v in t[4].items() if k != "history"}
        if o["paths"] is not None:
            o["paths"] = o["uneven"] = next((n for n, v in light.items() if v["paths"] == o["paths"]), "even")
        out["settings"] = dict(o, history="box")
        return out
    def counts(name):
        """Another count of quasars, whose light is another measure for the same X-rays."""
        shift = qx.record(base.replace(quasars=name).epsilon_912)["from_xray_counts"] - res["xray"]["from_xray_counts"]
        x = [v + shift * (i in (I_S, I_X)) for i, v in enumerate(x_start)]
        return task(x, quasars=name, xray=[qx.LIGHT[0] + shift, qx.LIGHT[1]])
    old = dict(paths=None, uneven=light["main"]["uneven"])
    ladder = {"helium as before": task(x_last, none, xray=None, **old),
              "and the X-rays measured": task(x_last, **old),
              "and the light counted": task(x_start, none, xray=None)}
    variants = {
        "one power law from 54.4 eV to 2 keV": task(x_start, shape="line"),
        "one power law from 54.4 eV to 1 keV": task(x_start, shape="marconi2004"),
        "X-rays as in Laor et al. 1997": task(x_start, shape="laor1997"),
        "X-ray light left free": task(x_start, xray=[qx.LIGHT[0], 5.0]),
        "quasars counted to M = -18": counts("kulkarni2019_m18"),
        "quasars of Shen et al. 2020": counts("shen2020"),
        **{n: task(x_start, **light[n]) for n in FITTED_BOXES},
        "bubbles keep light up to 100 eV": task(x_start, split=100.0),
        "bubbles keep light up to 300 eV": task(x_start, split=300.0),
        "light even in the bubbles": task(x_start, **even),
        "helium rates as published": task(x_start, move=False),
        "helium rates of Makan et al. 2022": task(x_start, forest="makan2022"),
        "helium rates of Gaikwad et al. 2025": task(x_start, forest="gaikwad2025"),
        "no helium rates": task(x_start, forest=None),
        "temperatures of Hiss et al. 2018": task(x_start, low=["Hiss2018"]),
        "temperatures of Walther et al. 2019": task(x_start, low=["Walther2019"]),
        "no temperatures below z = 4": task(x_start, low=[]),
        "front temperature free": task(x_start, {i: v for i, v in held.items() if i != I_FRONT}),
    }
    begin = [task(x_start), task(x_last)]
    every = begin + list(ladder.values()) + list(variants.values())
    fits = many(every, "starts, steps and variants")
    best = min(fits[:len(begin)], key=lambda f: f["chi2_total"])
    with fast():
        names_free, cov = gc._curvature(task(xs(best)), residuals, SPACE)
    points = gc.profile_starts(xs(best), names_free, cov, ("kappa", "log10_xray"), SPACE)
    prof = many([task(x, {**held, NAMES.index(n): v}) for n, v, x in points], "profiles")
    cand = min([best] + prof, key=lambda f: f["chi2_total"])
    if cand is not best:
        best = min(many([task(xs(cand))], "polish") + [dict(cand, n_free=best["n_free"], fixed=best["fixed"])],
                   key=lambda f: f["chi2_total"])
    x = xs(best)
    res["starts"] = [short(f, t) for f, t in zip(fits, begin)]
    res["fit"] = dict(best, **hf.physical(best), settings=short(best, begin[0])["settings"])
    res["parabolic_errors"] = {NAMES[i]: math.sqrt(cov[j, j]) for j, i in enumerate(names_free)}
    res["profiles"] = {}
    for n in ("kappa", "log10_xray"):
        q = sorted([(v, f) for (m, v, _), f in zip(points, prof) if m == n] + [(best["x"][n], best)], key=lambda t: t[0])
        res["profiles"][n] = dict(
            points=[dict(value=v, chi2_total=f["chi2_total"], x=f["x"]) for v, f in q],
            interval_68=sf.interval([(v, f["chi2_total"]) for v, f in q], best["x"][n], best["chi2_total"], parabolic=True))

    # what no fit has used, for each of them and for the last study
    n = len(begin)
    todo = [task(x), task(x_last, none, xray=None, **old)] + [
        t[:2] + (xs(f),) + t[3:] for t, f in zip(every[n:], fits[n:])]
    with ProcessPoolExecutor(max_workers=max(1, workers)) as ex:
        seen = list(ex.map(_compare, [(t[0], t[1], t[2], t[4]) for t in todo]))
    ladder_fits, variant_fits = fits[n:n + len(ladder)], fits[n + len(ladder):]
    res["ladder"] = {"last study": seen[1],
                     **{m: dict(short(f, t), **c) for (m, t), f, c in zip(ladder.items(), ladder_fits, seen[2:])},
                     BEST: dict(short(best, begin[0]), **seen[0])}
    res["variants"] = {m: dict(short(f, t), **c) for (m, t), f, c in
                       zip(variants.items(), variant_fits, seen[2 + len(ladder):])}
    say("comparisons")

    # the boxes with the fitted model, the fit again with their paths, and the model at full resolution
    y, kw = x[:len(pc.NAMES)], dict(plain, options=options(x, light["main"]["paths"]))
    with fast():
        u, own, _ = solved(base, Y, p, x, main)
        islands = iz.mean_rows(base, Y, y, kw)
    again = hf.fit_all(box_tasks(p.name, Y, hb.model_rows(u)), workers, cache, run=_box)
    new = dict(paths=[list(v) for v in hb.paths(again)], uneven=hb.uneven(again))
    res["again"] = dict(runs=again, **new)
    light["fitted model"] = new
    t = task(x, **new)
    f = many([t], "with the box of the fitted model")[0]
    res["again"]["fit"] = dict(short(f, t), **_compare((p.name, Y, xs(f), t[4])))
    runs = hf.fit_all([q for o, seeds in ((dict(iz.MAIN, slices=True), iz.SEEDS[:1]), (iz.MAIN, iz.SEEDS[1:]))
                       for q in iz.box_tasks(p.name, Y, islands, o, seeds)], workers, cache, run=iz._box)
    patches = iz.average(runs)
    res["box"] = dict(radius_cmpc=patches["radius_cmpc"], history=patches["history"], dates=patches["dates"],
                      neutral=patches["neutral"], used=dict(radius_cmpc=history["radius_cmpc"], history=history["history"]),
                      planes=dict(size=iz.MAIN["size"], cells=iz.MAIN["cells"], planes=runs[0]["planes"]))
    say("neutral patches %.2f Mpc, used %.2f" % (patches["radius_cmpc"], history["radius_cmpc"]))
    with ProcessPoolExecutor(max_workers=max(1, workers)) as ex:
        full = ex.submit(_full, (p.name, Y, x, BEST, kw))
        numerics = ex.map(_numerics, [(p.name, Y, x, main, r) for r in (210, FULL, 70)])
        with fast():
            u, own, _ = solved(base, Y, p, x, dict(main, resolution=FULL))
        res["numerics"], res["models"] = list(numerics), {BEST: full.result()}
    res["final"] = compare(u, own, light["main"]["uneven"])
    gas = own.at(rt.Z_AT)
    res["rates"] = rt.rates_record(u, gas)
    res["gas"] = page_gas(own, gas, last["by_date"]["date"])
    res["light"] = helium_light(u, own, light["main"]["uneven"])
    res["sets"] = temperature_data([dict(z=z, T0=t, gamma=g) for z, (t, g) in own.at(
        sorted({z for d in T0_DATA.values() for z, _, _ in d["rows"]})).items()])
    res["limits"] = [dict(z=z, value=v, sigma=e, kind=k, source=n, model=u.x_HI(z)) for z, v, e, k, n in iz.LIMITS]
    say("full-resolution model")
    return res


BEST = "both"                      # of the ladder: the main fit


def settings(r, f):
    """The options of residuals for a stored fit."""
    o = dict(f["settings"], history=tuple(map(tuple, r["histories"]["box"]["history"])))
    if isinstance(o["paths"], str):
        if o["paths"] == "even":
            o.update(paths=hb.paths(r["boxes"]["main"]["runs"], even=True), uneven=None)
        else:
            b = r["again"] if o["paths"] == "fitted model" else r["boxes"][o["paths"]]
            o.update(paths=b["paths"], uneven=b["uneven"])
    return o


def helium_options(r):
    """What the stored fit gives the solver for its helium, and the spectrum of its quasars."""
    f = r["fit"]
    o = settings(r, f)
    return options(xs(f), o["paths"], o.get("split", SPLIT), o.get("xray", True) is not None, o.get("shape"))


def replay(out, rtol=1e-6):
    """Recompute the X-ray light, the paths and the pulls at the stored fit without
    fast_solver, and compare."""
    r = read(Path(out) / "helium_end_check.json")
    base, p = sf._context(r["parameter_set"])
    f, last, Y = r["fit"], read(Path(out) / LAST), r["helium_mass_fraction"]
    if r["histories"]["box"] != last["histories"]["box"]:
        raise ValueError("the islands of the fit are not those of gas_mix_check")
    x = qx.record(base.replace(quasars=f["settings"]["quasars"]).epsilon_912)
    rt._close([r["xray"][k] for k in ("used", "from_xray_counts", "spread")], [x[k] for k in ("used", "from_xray_counts", "spread")],
              "X-ray light", 1e-9)
    for n, b in r["boxes"].items():
        rt._close([b["paths"], b["uneven"]], [hb.paths(b["runs"]), hb.uneven(b["runs"])], f"box {n}", 1e-9)
    got = residuals(base, Y, p, xs(f), **settings(r, f))
    if {k: len(v) for k, v in got.items()} != {k: len(v) for k, v in f["pulls"].items()}:
        raise ValueError("helium end mismatch in the data sets")
    for k, vals in got.items():
        for j, (a, c) in enumerate(zip(vals, f["pulls"][k])):
            if not math.isclose(a, c, rel_tol=rtol, abs_tol=1e-6):
                raise ValueError(f"helium end mismatch at {k}[{j}] ({a} vs {c})")
    others = [s["chi2_total"] for s in r["starts"]] + [
        q["chi2_total"] for v in r["profiles"].values() for q in v["points"]]
    if f["chi2_total"] > min(others) + 1e-9:
        raise ValueError("the stored fit is not the lowest chi2 found")


def report(res):
    two = lambda v: [round(q, 2) for q in v]
    q = res["xray"]
    print("X-ray light", q["used"], "counts %.2f spread %.2f, %.2f to %.2f" % tuple(
        q[k] for k in ("from_xray_counts", "spread", "lowest", "highest")))
    for r in q["rows"]:
        print("    z %.1f" % r["z"], two(r["log10_ratio"]))
    for n, b in {**res["boxes"], "with the fitted model": res["again"]}.items():
        print("box %-26s done" % n, two([r["end"] or 0.0 for r in b["runs"]]), "half", two([r["when"]["0.5"] for r in b["runs"]]),
              "paths", [round(v[1]) for v in b["paths"]])
        print("    g", two([v[2] for v in b["paths"]]), "typical light", [(round(v[0], 3), round(v[2], 2)) for v in b["uneven"]])

    def line(n, f):
        head = ""
        if "x" in f:
            head = "(%d, %d free) %s X-ray %.2f " % (f["n_data"], f["n_free"], {k: round(f[k], 3) for k in (
                "f6", "kappa", "quasar_scale", "quasar_index")}, f["x"]["log10_xray"])
        if "chi2" in f:
            print("%s: chi2 %.2f %s" % (n, f["chi2_total"], head), {k: round(v, 2) for k, v in f["chi2"].items()}, f.get("at_bound", ""))
        else:
            print(n)
        g, e = f["gas"], f["spectrum"]
        print("    helium done %.3f" % f["done"], {k: v and round(v, 2) for k, v in f["dates"].items()}, "outside",
              two(f["outside"].values()), "hydrogen", {k: v and round(v, 3) for k, v in f["when"]["dates"].items()},
              "tau %.4f" % f["when"]["tau"])
        print("    spectrum", two(e["index"]), "above the split %.3f, energy %.1f eV" % (e["hard_share"], e["energy_ev"]),
              "photons per helium atom", {k: round(v, 2) for k, v in f["photons_per_helium"].items()},
              "of these ionize helium", {k: round(v, 2) for k, v in f["taken"].items()})
        print("    T0", [round(t) for z, t in zip(g["z"], g["T0"]) if z <= 4.21], "gamma", two(g["gamma"][:11]))
        print("    temperatures", {k: (round(d["chi2_T0"], 1), round(d["chi2_gamma"], 1), d["n"], round(d["mean_ratio_T0"], 2))
                                   for k, d in f["temperatures"].items()})
        for k, d in f["forest"].items():
            print("    %-12s chi2 %.2f of %d, limits %.2f" % (k, d["chi2"], d["n"], d["chi2_limits"]), [
                "z %.2f %.2f/%.2f" % (v["z"], v["model"], v["published"] * 10 ** v["move"]) for v in d["rows"]])
        print("    left", [(v["z"], v.get("value", v.get("above")), round(v["model"], 3)) for v in f["left"]], "path at 228 A",
              [(v["z"], round(v["model"], 1), round(v["value"], 1), round(v["pull"], 2)) for v in f["paths_228"]["mean_free_path"]["rows"]])
    for group in ("ladder", "variants"):
        print("====", group)
        for n, f in res[group].items():
            line(n, f)
    line("with the box of the fitted model", res["again"]["fit"])
    line("the fit at full resolution", res["final"])
    print("starts", [round(s["chi2_total"], 3) for s in res["starts"]])
    print("best", {k: round(v, 4) for k, v in res["fit"]["x"].items()})
    print("errors", {k: round(v, 3) for k, v in res["parabolic_errors"].items()})
    for n, q in res["profiles"].items():
        print(n, [(round(v["value"], 3), round(v["chi2_total"], 2)) for v in q["points"]], q["interval_68"])
    for r in res["numerics"]:
        print("resolution", r)
    b = res["box"]
    print("neutral patches %.2f Mpc, used %.2f" % (b["radius_cmpc"], b["used"]["radius_cmpc"]), b["dates"])
    r = res["rates"]
    print("hydrogen rates", two(r["model_over_measured"]), "mean %.3f" % r["mean_ratio"], "early",
          two(r["early"]["davies2024"]["model_over_measured"]))
    m = res["models"][BEST]
    print("dates", m["dates"], "per hydrogen", m["photons_counted"]["emitted_per_hydrogen"])
    pc.ep.report_model(m)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("runs"))
    ap.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1),
                    help="processes for the fits and boxes (default: up to 4)")
    ap.add_argument("--cache", type=Path,
                    help="keep finished fits and boxes in this file and continue from it after an interruption")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    res = check(max(1, args.workers), args.cache)
    write(args.out / "helium_end_check.json", res)
    report(res)
    print(f"{time.time() - t0:.0f} s with {args.workers} workers")


if __name__ == "__main__":
    main()
