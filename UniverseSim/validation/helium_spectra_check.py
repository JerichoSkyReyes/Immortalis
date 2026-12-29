"""Does helium run out abruptly? The measured spectra, laid beside the model without a step between.

helium_end_check lets the last helium go gradually: 30% waits at z = 3.16 and 9% at z = 2.88.
Gaikwad et al. 2025 read 60% and 2% from spectra. This check draws the spectra that Hubble would
take through the model's own box of quasar bubbles (helium_spectra) and compares
them with every measured depth (helium_depths). Then it gives both kinds of depths, the measured
ones and mock ones whose helium is known, to a stand-in for the study's method (steady_light).

  scan      boxes with the light of the quasars scaled. For each redshift bin a table gives the
            likelihood of the measured depths for any share of He II and any strength
            of the light
  fit       helium_end_check with these likelihoods in place of the published rates
  boxes     of the fitted model: how its spectra look beside the measured ones, also with other
            quasars, other cells and other ways to read the gas
  method    what the study's kind of model makes of the same depths

Run from UniverseSim/:

    python -m validation.helium_spectra_check --out runs --workers 4

--cache FILE keeps every finished box and fit, so that a stopped run goes on where it was.
"""
import argparse
from functools import lru_cache
import json
import math
import os
from pathlib import Path
import platform
import time

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.special import log_ndtr, logsumexp

from immortalis.uv_background import SOLVER_VERSION
from . import helium_box as hb
from . import helium_depths as hd
from . import helium_end_check as he
from . import helium_fit_check as hf
from . import helium_spectra as hs
from . import gas_cloud_check as gc
from . import island_box as ib
from . import island_size_check as iz
from . import quasar_light_check as ql
from . import quasar_xray as qx
from . import rate_temperature_check as rt
from . import source_fit_check as sf
from . import steady_light as sl
from .fast_solver import fast
from .igm_check import T0_DATA, temperature_data
from .qualification import read, write

LAST = "helium_end_check.json"
SCALES = (0.5, 0.65, 0.8, 1.0, 1.2, 1.45, 1.75, 2.2)           # light of the quasars over that of the last fit
FAINT_STOP = dict(z_last=2.5)                # boxes with less than 0.8 of it stop here, with helium left
# Beyond this redshift Gaikwad et al. 2025 find most of the helium left. For what the depths allow there
# the scan goes on to less light, and more boxes that stop here even out chance.
EARLY = 3.0
BEYOND = tuple(b for b in hd.BINS if hd.middle(b) > EARLY)
FAINTER, MORE_SEEDS = (0.25, 0.35), (5, 6, 7, 8)
WHOLE = dict(level=True)                     # the quasars of a box give off the photons of the model at all times
LIGHTS = (0.6, 0.77, 1.0, 1.3, 1.7)          # rates in the spectra over those of the box
FEW = (0.65, 1.0, 1.5)
READINGS = {**{f"{v:g}": (v, "past") for v in LIGHTS}, **{f"sharp {v:g}": (v, "sharp") for v in FEW},
            **{f"balance {v:g}": (v, "balance") for v in FEW}}
DRAWS = 3                                    # of the gas along each line
FEWER_LOOKS = (0.7, 0.4, 0.15, 0.03)
Z_SKY = tuple(round(2.4 + 0.05 * i, 6) for i in range(33))
SETS = 4000                                  # mock sets of depths for a comparison


# -- boxes with spectra ------------------------------------------------------------------------
def _box(task):
    """One box and the spectra through it. short leaves most looks of helium_box out, and
    slices keeps the middle plane at he.SLICES."""
    parameter_set, Y, (seed,), _, o = task
    o, planes = dict(o), []
    rows, sky, atoms, size, cells, readings = (o.pop(k) for k in ("rows", "sky", "atoms", "size", "cells", "readings"))
    short, draws, left = o.pop("short", False), o.pop("draws"), list(he.SLICES) if o.pop("slices", False) else []
    wanted = BEYOND if o.pop("early", False) else hd.BINS
    power = he._power(parameter_set, Y)

    def watch(z, v, he2):
        while left and v <= left[0]:
            left.pop(0)
            planes.append(dict(z=z, outside=v, rows=iz._plane(he2 > 0.5)))
    linear = ib.density_field(*power, size, cells, seed)
    matter = ib.Matter(linear, 1.0, z_density=hb.Z_DENSITY)

    def of(key):
        return lambda z: float(np.interp(z, [q["z"] for q in sky], [q[key] for q in sky]))
    lines = hs.Lines(size, matter.density.astype(float) * atoms[0] * atoms[1], of("sigma"), of("he2"), seed=seed)
    out = hb.run(hb.Model(rows), matter, size, seed=seed, follow=lines, watch=watch, until=wanted[0][0],
                 **WHOLE, **(dict(o, looks=FEWER_LOOKS) if short else o))
    bins = hs.draw(lines, linear, power, sky, *atoms, {k: tuple(v) for k, v in readings.items()},
                   np.random.default_rng(seed + 77), bins=wanted, repeat=draws)
    for b in bins:
        for q in b["readings"].values():
            q["through"] = [[float(f"{v:.4g}") for v in line] for line in q["through"]]
    return dict(dict(end=out["end"]) if short else hb.record(out), seed=seed, bins=bins, **(dict(planes=planes) if planes else {}))


def box_tasks(name, Y, model, readings, slices=False, seeds=he.SEEDS, **settings):
    o = dict(dict(he.BOX, rows=model["rows"], sky=model["sky"], atoms=model["atoms"], draws=DRAWS,
                  readings={k: list(v) for k, v in readings.items()}), **settings)
    return [(name, Y, (s,), {}, dict(o, slices=True) if slices and s == he.SEEDS[0] else o) for s in seeds]


def for_box(u, own):
    """What the boxes take from a solved model."""
    return dict(rows=hb.model_rows(u, again=True), sky=hs.sky(u, own, Z_SKY), atoms=[u.n_H0, u.chi], end=u.z_helium_end)


def _own(task):
    """The solver's own shares of He II in each bin, at full resolution: what waits outside the
    bubbles, and what recombines inside them."""
    parameter_set, Y, x, kw = task
    base, p = sf._context(parameter_set)
    with fast():
        u, own, _ = he.solved(base, Y, p, x, dict(kw, resolution=he.FULL))
    zs = [hd.middle(b) for b in hd.BINS]
    waits = [he.waiting(u, own, z) for z in zs]
    return [(w, he.helium_left(u, own, z) - w) for z, w in zip(zs, waits)]


def travels(runs):
    """What the solver takes from boxes."""
    return dict(paths=[list(v) for v in hb.paths(runs, mass=True)], uneven=hb.uneven(runs))


# -- mock and measured depths --------------------------------------------------------------------
SLOTS = hd.slots()
NEAR, WIDER = 12, (0.08, 0.6)                # each mock line stands for transmissions as far as the 12th line next to it


def together(runs, reading):
    """[(transmissions of all lines, redshifts of the stretches)] for each bin."""
    return [(np.concatenate([r["bins"][i]["readings"][reading]["through"] for r in runs]), runs[0]["bins"][i]["stretches"])
            for i in range(len(runs[0]["bins"]))]


def average(runs, reading, key):
    return [float(np.mean([r["bins"][i]["readings"][reading][key] if key in r["bins"][i]["readings"][reading]
                           else r["bins"][i][key] for r in runs])) for i in range(len(runs[0]["bins"]))]


def beyond(runs):
    """The boxes with their spectra beyond EARLY alone, like those that stop there."""
    return [dict(r, bins=r["bins"][-len(BEYOND):]) for r in runs]


def bright(runs, reading="1", at=(0.025, 0.16, 0.5, 0.84, 0.975)):
    """How much light passes the stretches of these boxes: for each redshift the shares of the light
    that `at` of the lines stay below."""
    return [dict(z=z, below=np.quantile(through[:, i], at).tolist())
            for through, zs in together(runs, reading) for i, z in enumerate(zs)]


def beside(runs, reading, sets=SETS, seed=4, bins=hd.BINS):
    """Mock spectra beside the measured ones, bin by bin."""
    rng, out = np.random.default_rng(seed), []
    left, mass, outside = (average(runs, reading, k) for k in ("left", "by_mass", "outside"))
    for i, (b, (through, zs)) in enumerate(zip(bins, together(runs, reading), strict=True)):
        slots = hd.within(SLOTS, b)
        x, mock = hd.depths(slots), hd.samples(through, zs, slots, sets, rng)
        a2, p = hd.chance(x, mock)
        limits, dark = float(np.mean([s["limit"] for s in slots])), hd.dark(mock, slots)
        out.append(dict(
            z=hd.middle(b), n=len(x), quasars=len({s["quasar"] for s in slots}), left=left[i], by_mass=mass[i], outside=outside[i],
            measured=np.quantile(x, (0.16, 0.5, 0.84)).tolist(), mock=np.quantile(mock, (0.16, 0.5, 0.84)).tolist(),
            dark_measured=limits, dark_mock=float(dark.mean()), p_dark=[float(np.mean(dark <= limits + 1e-9)), float(np.mean(dark >= limits - 1e-9))],
            median_spread=float(np.median(mock, axis=1).std()), distance=a2, p=p))
    return out


def spacing(F, k=NEAR):
    """Half the distance in ln F between the lines k places before and after each one."""
    order, last = np.argsort(F), len(F) - 1
    y, i = np.log(np.maximum(F[order], 1e-9)), np.arange(len(F))
    low, high = np.maximum(i - k, 0), np.minimum(i + k, last)
    out = np.empty(len(F))
    out[order] = (y[high] - y[low]) / (high - low) * k
    return np.clip(out, *WIDER)


def log_chances(through, zs, slots, depths=None):
    """ln of the chance of each depth, or of a limit where a spectrum shows no light, among
    the mock lines. depths [sets, slots] default to the measured ones, as one set."""
    at, out = {round(z, 6): i for i, z in enumerate(zs)}, []
    wide = {i: spacing(through[:, i]) for i in at.values()}
    for j, s in enumerate(slots):
        i = at[round(s["z"], 6)]
        F = through[:, i]
        sigma = np.sqrt(s["floor"] ** 2 + s["shot"] * F + (wide[i] * F) ** 2)
        x = np.array([s["depth"]]) if depths is None else depths[:, j]
        dark = np.array([s["limit"]]) if depths is None else x >= -math.log(s["floor"]) - 1e-9
        seen = np.exp(-x)
        light = logsumexp(-0.5 * ((seen[:, None] - F) / sigma) ** 2 - np.log(sigma), axis=1) - 0.5 * math.log(2.0 * math.pi) - x
        out.append(np.where(dark, logsumexp(log_ndtr((s["floor"] - F) / sigma)), light) - math.log(len(F)))
    return np.stack(out, axis=1)


def independent(near, far, zs, slots, truth, rng, n=1500):
    """Share of the depths that counts: how much the likelihood ratio of two models (near, far)
    scatters if each stretch had its own line, over how much it does with whole sightlines."""
    alone = [dict(s, quasar=str(i)) for i, s in enumerate(slots)]
    spread = [float(np.var((log_chances(near, zs, slots, x) - log_chances(far, zs, slots, x)).sum(axis=1)))
              for x in (hd.samples(truth, zs, q, n, rng) for q in (alone, slots))]
    return min(spread[0] / spread[1], 1.0)


# -- a likelihood for any model ---------------------------------------------------------------------
BEFORE = (0.0, 0.1, 0.2, 0.3)                # in z: the space outside the bubbles now and a little earlier
                                             # stands for the past of the gas


def light_of(way):
    """The strengths of the light that READINGS has for a way to read the gas."""
    return tuple(v for v, w in READINGS.values() if w == way)


def past(outside, z):
    return float(np.mean([outside(z + d) for d in BEFORE]))


def effective(rate, T0):
    """Rate of He II [1/s] that leaves as much of it as `rate` does in gas of 10^4 K."""
    return rate * (T0 / 1e4) ** 0.7


def table(models, runs, way="past", seed=6, bins=hd.BINS):
    """The scan as likelihoods. models and runs by scale of the quasars' light. For each bin: ln of
    the likelihood of the measured depths by scale and strength of the light, the share of them that
    counts since stretches of one quasar resemble each other, and what tells a model its place."""
    name, lights = {"past": "{:g}"}.get(way, way + " {:g}"), light_of(way)
    drawn = {(a, g): together(runs[a], name.format(g)) for a in runs for g in lights}
    left = {(a, g): average(runs[a], name.format(g), "left") for a in runs for g in lights}
    scales, rng, out = sorted(runs), np.random.default_rng(seed), []
    for i, b in enumerate(bins):
        slots, z = hd.within(SLOTS, b), hd.middle(b)
        L = [[float(log_chances(*drawn[a, g][i], slots).sum()) for g in lights] for a in scales]
        # the two models next to the best tell how independent the stretches are
        j, k = np.unravel_index(np.argmax(L), np.shape(L))
        j, k = min(max(j, 1), len(scales) - 2), min(max(k, 1), len(lights) - 2)
        near, far = (drawn[scales[j + d], lights[k + d]][i][0] for d in (1, -1))
        share = independent(near, far, drawn[scales[j], lights[k]][i][1], slots, drawn[scales[j], lights[k]][i][0], rng)
        sky = [models[a]["sky"] for a in scales]
        of = [lambda v, key, s=s: float(np.interp(v, [q["z"] for q in s], [q[key] for q in s])) for s in sky]
        out.append(dict(z=z, n=len(slots), counts=share, scales=list(scales), lights=list(lights), likelihood=L,
                        past=[past(lambda v, f=f: f(v, "outside"), z) for f in of], outside=[f(z, "outside") for f in of],
                        rate=[effective(f(z, "rate"), f(z, "T0")) for f in of],
                        left=[[left[a, g][i] for g in lights] for a in scales]))
    return out


class Surface:
    """2 (best - ln likelihood) of the depths of one bin as a smooth function of a = ln of the
    quasars' light and g = ln of the strength of the light in the bubbles, both over the scan's."""

    def __init__(self, row):
        self.row = row
        a, g = np.log(row["scales"]), np.log(row["lights"])
        L = row["counts"] * np.array(row["likelihood"])
        weight = 1.0 / (1.0 + (L.max() - L) / 3.0)                      # far from the best the shape matters less
        A, G = np.meshgrid(a, g, indexing="ij")
        self.powers = [(i, j) for i in range(5) for j in range(min(5 - i, len(g)))]
        M = np.stack([(A ** i * G ** j).ravel() for i, j in self.powers], axis=1)
        self.c, *_ = np.linalg.lstsq(M * weight.ravel()[:, None], (L * weight).ravel(), rcond=None)
        self.rms = float(np.sqrt(np.average((M @ self.c - L.ravel()) ** 2, weights=weight.ravel() ** 2)))
        self.a, self.g = (a[0], a[-1]), (g[0], g[-1])
        order = np.argsort(row["past"])
        self.to_a = PchipInterpolator(np.log(np.array(row["past"])[order] + 1e-3), a[order], extrapolate=True)
        self.to_rate = PchipInterpolator(a, np.log(row["rate"]), extrapolate=True)
        self.over = np.linspace(*self.g, 161)
        self.best = max(self.along(v)[1] for v in np.linspace(*self.a, 161))

    def at(self, a, g):
        return sum(c * a ** i * g ** j for c, (i, j) in zip(self.c, self.powers))

    def along(self, a):
        """(g, value) of the most likely strength of the light for a."""
        L = self.at(a, self.over)
        k = int(np.argmax(L))
        if 0 < k < len(L) - 1:
            d = 0.5 * (L[k - 1] - L[k + 1]) / (L[k - 1] - 2.0 * L[k] + L[k + 1])
            g = self.over[k] + d * (self.over[1] - self.over[0])
            return g, float(self.at(a, g))
        return self.over[k], float(L[k])

    def place(self, u, own):
        """(a, g) of a solved model."""
        z = self.row["z"]
        a = float(self.to_a(math.log(past(own.outside, z) + 1e-3)))
        a = min(max(a, self.a[0]), self.a[1])
        rate = effective(u.rates(z)["Gamma_HeII"], own.at([z], bubbles=True)[z][0])
        return a, min(max(math.log(rate) - float(self.to_rate(a)), self.g[0]), self.g[1])

    def pulls(self, a, g):
        """Two pulls whose squares add up to 2 (best - ln likelihood): that of the helium outside
        with the light that suits it best (positive if too much waits), and that of the light."""
        there, value = self.along(a)
        top = getattr(self, "a_best", None)
        if top is None:
            scan = np.linspace(*self.a, 161)
            top = self.a_best = float(scan[np.argmax([self.along(v)[1] for v in scan])])
        return (math.copysign(math.sqrt(max(2.0 * (self.best - value), 0.0)), top - a),
                math.copysign(math.sqrt(max(2.0 * (value - self.at(a, g)), 0.0)), g - there))


# -- how well the likelihood works, and the share that each bin allows ---------------------------------------
TRUTHS = ((1.0, 1.0), (1.2, 0.77))           # models of the scan next to the best one, by light of the quasars and in the bubbles


def _coverage(task):
    """For one bin: 2 ln(best / true likelihood) of mock sets of depths from each of TRUTHS."""
    i, row, drawn, sets = task
    slots, rng, out = hd.within(SLOTS, hd.BINS[i]), np.random.default_rng(80 + i), []
    zs = drawn[TRUTHS[0]][1]
    for a, g in TRUTHS:
        x = hd.samples(drawn[a, g][0], zs, slots, sets, rng)
        L = np.array([[log_chances(drawn[q, w][0], zs, slots, x).sum(axis=1) for w in LIGHTS] for q in row["scales"]])
        for k in range(sets):
            s = Surface(dict(row, likelihood=L[:, :, k].tolist()))
            out.append(2.0 * (s.best - s.at(math.log(a), math.log(g))))
    return dict(z=row["z"], mean=float(np.mean(out)), below=float(np.mean(np.array(out) < 2.3)))


def coverage(runs, tables, workers=1, sets=200):
    """How well the likelihood works on depths whose truth is known: the mean of 2 ln(best / true
    likelihood) in each bin, near 2 for two free numbers, and the share below 2.3, near 0.68."""
    from concurrent.futures import ProcessPoolExecutor
    drawn = {(a, g): together(runs[a], f"{g:g}") for a in runs for g in LIGHTS}
    with ProcessPoolExecutor(max_workers=max(1, workers)) as ex:
        return list(ex.map(_coverage, [(i, row, {k: v[i] for k, v in drawn.items()}, sets) for i, row in enumerate(tables)]))


def allowed(row, own, levels=(1.0, 3.84), space=None):
    """The share of He II that the depths of one bin allow in boxes of bubbles, with any strength
    of the light: the best, and where 2 ln(best / likelihood) stays below the levels. own holds the
    solver's shares by scale, [what waits outside, what recombines inside]: the share is the one the
    solver counts, atom by atom. in_boxes has the share of space in the boxes instead. That is a little
    more, since it has the edges of the bubbles and gas whose quasar has gone out. as_given has the same
    with the strength of the light that the quasars of the boxes give, and by how much its best is worse.
    space: a share of space; off is then 2 ln(best / likelihood) there, None beyond the scan."""
    s = Surface(row)
    a = np.linspace(*s.a, 241)
    at = lambda q: np.exp([np.interp(v, np.log(row["scales"]), np.log(q)) for v in a])
    waits, inside = (at(np.maximum(q, 1e-9)) for q in zip(*own))
    boxes = np.log([at(q) for q in zip(*row["left"])])

    def of(g, L):
        down, k = 2.0 * (L.max() - L), int(L.argmax())

        def ranges(share):
            out = dict(best=float(share[k]))
            for v in levels:
                ok = share[down <= v]
                out[f"{v:g}"] = [float(ok.min()), float(ok.max()), bool(down[0] <= v), bool(down[-1] <= v)]  # and whether the scan ends there
            return out
        there = np.exp([np.interp(w, np.log(row["lights"]), q) for w, q in zip(g, boxes.T)])
        far = None if space is None or space > there[0] else float(np.interp(-space, -there, down))
        return dict(scale=math.exp(a[k]), light=math.exp(g[k]), **ranges(waits + inside * np.exp(-g)), in_boxes=ranges(there),
                    **({} if space is None else dict(off=far)))
    free, given = np.array([s.along(v) for v in a]).T, s.at(a, 0.0)
    return dict(z=row["z"], **of(*free), as_given=dict(of(np.zeros(len(a)), given), worse=float(2.0 * (free[1].max() - given.max()))))


def readings(scan, way):
    """What the depths allow in each bin, read one way: from the tables of the fits, and beyond
    EARLY from those of more boxes and less light."""
    more = {r["z"]: (r, q) for r, q in zip(scan["early"]["tables"][way], scan["early"]["own"])}
    shares = {q[0]: q[1] for q in he.LEFT_LATE + (ql.GAIKWAD2025_HEII["value"],)}
    return [allowed(*more.get(r["z"], (r, q)), space=shares.get(r["z"])) for r, q in zip(scan["tables"][way], scan["own"])]


def _less(task):
    models, runs, early, own = task
    rows = table(models, runs)[:-len(BEYOND)] + table(models, early, bins=BEYOND)
    brief = lambda q: {k: q[k] for k in ("best", "1")}
    return [dict(brief(q), z=q["z"], as_given=brief(q["as_given"])) for q in map(allowed, rows, own)]


def with_less(models, runs, early, own, workers=1):
    """What the depths allow when a quarter of the boxes is left out, for each quarter: how much
    chance in the boxes moves it."""
    from concurrent.futures import ProcessPoolExecutor
    n = len(he.SEEDS)
    but = lambda these, i: {a: [q for j, q in enumerate(r) if j % n != i] for a, r in these.items()}
    with ProcessPoolExecutor(max_workers=max(1, workers)) as ex:
        return list(ex.map(_less, [(models, but(runs, i), but(early, i), own) for i in range(n)]))


def likeliest(tables):
    """The light of the quasars, over that of the last fit, that all bins together like best: with
    the strength of the light in the bubbles as the boxes have it, and with one more factor
    for that. Each with the range in which 2 ln(best / likelihood) grows by up to 1."""
    these = [Surface(r) for r in tables]
    a = np.linspace(max(s.a[0] for s in these), min(s.a[1] for s in these), 401)
    g = np.linspace(max(s.g[0] for s in these), min(s.g[1] for s in these), 201)
    off = sum(2.0 * (s.best - s.at(a[:, None], g[None])) for s in these)
    out = {}
    for name, one in (("boxes", sum(2.0 * (s.best - s.at(a, 0.0)) for s in these)), ("any strength", off.min(axis=1))):
        k = int(one.argmin())
        ok = a[one <= one[k] + 1.0]
        out[name] = dict(scale=math.exp(a[k]), low=math.exp(ok[0]), high=math.exp(ok[-1]), off=float(one[k]),
                         light=1.0 if name == "boxes" else math.exp(g[off[k].argmin()]))
    return out


def dark_from(power, model, depth=5.0, rates=(-16.0, -15.6, -15.2, -14.8, -14.4, -14.0), lines=60, seed=9):
    """How little He II hides all light: for each bin the even light [1/s] in which half of the
    stretches are `depth` deep, about as faint as Hubble can see, and the share of the helium
    that has an electron in it, averaged over space as the study has it."""
    of = lambda key: lambda z: float(np.interp(z, [q["z"] for q in model["sky"]], [q[key] for q in model["sky"]]))
    rng, out = np.random.default_rng(seed), []
    for b in hd.BINS:
        gas = hs.Gas(*power, sorted({s["z"] for s in hd.within(SLOTS, b)}), of("H"), *model["atoms"], rng, lines=lines)
        T, rows = gas.temperature((of("T0")(gas.z), of("gamma")(gas.z))), []
        for g in rates:
            share = hs.balance(10.0 ** g, gas.recombination(T))
            rows.append((math.log(np.median(-np.log(np.maximum(gas.through(share, T), 1e-300)))), g,
                         math.log(gas.inside(share))))
        d, g, s = zip(*reversed(rows))
        out.append(dict(z=hd.middle(b), depth=depth, rate=10.0 ** float(np.interp(math.log(depth), d, g)),
                        share=math.exp(np.interp(math.log(depth), d, s))))
    return out


# -- fits --------------------------------------------------------------------------------------------------
@lru_cache(maxsize=None)
def _surfaces(text):
    return [Surface(r) for r in json.loads(text)]


def surfaces(table):
    return _surfaces(json.dumps(table))


def residuals(base, Y, p, x, *, table=None, bins=None, keep=None, **kw):
    """Pulls as helium_end_check.residuals has them, with the likelihood of the measured
    depths in place of the rates that others worked out from them. bins picks some of BINS."""
    kept = []
    out = he.residuals(base, Y, p, x, forest=None, keep=lambda *a: kept.append(a), **kw)
    if table is not None:
        out["HeII_spectra"] = [v for i, s in enumerate(surfaces(table)) if bins is None or i in bins
                               for v in s.pulls(*s.place(*kept[0]))]
    if keep is not None:
        keep(*kept[0])
    return out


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


def placed(u, own, table):
    """Where a solved model stands in the table, and the share of He II there."""
    out = []
    for r, s in zip(table, surfaces(table)):
        a, g = s.place(u, own)
        left = [np.interp(a, np.log(r["scales"]), np.log(q)) for q in np.transpose(r["left"])]
        out.append(dict(z=r["z"], scale=math.exp(a), light=math.exp(g), left=math.exp(np.interp(g, np.log(r["lights"]), left)),
                        pulls=list(s.pulls(a, g))))
    return out


def _compare(task):
    parameter_set, Y, x, kw, table = task
    base, p = sf._context(parameter_set)
    with fast():
        u, own, pulls = solved(base, Y, p, x, kw)
    return dict(he.compare(u, own, kw.get("uneven")), spectra=placed(u, own, table),
                chi2_total=sum(v * v for q in pulls.values() for v in q), chi2={k: sum(v * v for v in q) for k, q in pulls.items()})


# -- the study's kind of light ---------------------------------------------------------------------------
SNAPSHOTS = ((2.8, (0, 1, 2, 3)), (3.2, (4, 5, 6)))                    # redshift of the light, and BINS drawn in it
COARSE = 5.0                                                       # comoving Mpc/h: shorter paths take cells half as wide


def steady_tasks(power, sky, atoms, omega_m_h2, xi=sl.XI, fine=True):
    H = [[q["z"] for q in sky], [q["H"] for q in sky]]
    return [("steady", xi, (path, z), {}, dict(power=power, H=H, atoms=atoms, omega_m_h2=omega_m_h2, settings=dict(
        z=z, path=path, bins=list(bins), xi=xi, noise_cells=2 * sl.CELLS, cells=sl.CELLS * (2 if fine and path < COARSE else 1))))
        for path in sl.PATHS for z, bins in SNAPSHOTS]


def _steady(task):
    o = dict(task[4], power=he._power(*task[4]["power"]))
    return sl.spectra(tuple(o[k] for k in ("power", "H", "atoms", "omega_m_h2", "settings")))


def _read(task):
    """What the study's kind of model makes of sets of depths of one bin, and what share of He II
    it has in light with the rate and the mean free path that the study gives."""
    tables, rule, i, sets = task
    r = sl.Reading(tables, hd.within(SLOTS, hd.BINS[i]), rule)
    return [r.read(x) for x in sets], theirs(r.models, i)


def theirs(models, i):
    """The study's rate, mean free path and share of He II in a bin, and the share that
    `models` have in such light. None where the study gives limits."""
    z = hd.middle(hd.BINS[i])
    path, left = (next((q[1] for q in rows if q[0] == z), None) for rows in (
        ql.GAIKWAD2025_MFP, he.LEFT_LATE + (ql.GAIKWAD2025_HEII["value"],)))
    if path is None:
        return None
    rate = 1e-15 * next(q[2] for q in ql.GAIKWAD2025["rates"] if q[0] < z < q[1])
    near = min({m["rate"] for m in models}, key=lambda v: abs(math.log(v / rate)))
    rows = sorted((math.log(m["path"]), math.log(m["left"])) for m in models if m["rate"] == near)
    return dict(rate=rate, path=path, left=left, here=math.exp(np.interp(math.log(path), *zip(*rows))))


# -- the check -------------------------------------------------------------------------------------------
FINAL = {"1": (1.0, "past"), "sharp 1": (1.0, "sharp"), "balance 1": (1.0, "balance"), "study": (1.0, "study")}
WAYS = {"past": "1", "sharp": "sharp 1", "balance": "balance 1", "study": "study"}
MOCKS = 48                                   # sets of mock depths that the study's kind of model reads
PROFILED = ("log10_quasar_scale",)
BEST = "both"                                # of the ladder: the main fit, as in helium_end_check


def compact(runs):
    """What the record keeps of boxes: no spectra."""
    return [{k: v for k, v in r.items() if k not in ("bins", "planes")} for r in runs]


def direct(runs, tables, reading="1"):
    """2 ln(best / likelihood) of the measured depths in these boxes themselves, bin by bin, on the
    scale of the tables."""
    out = []
    for b, row, s, (through, zs) in zip(hd.BINS, tables, surfaces(tables), together(runs, reading)):
        L = float(log_chances(through, zs, hd.within(SLOTS, b)).sum())
        out.append(2.0 * (s.best - row["counts"] * L))
    return out


def check(workers=1, cache=None):
    from concurrent.futures import ProcessPoolExecutor
    import camb
    import scipy
    p = sf.get_parameters(sf.PARAMETER_SET)
    base, _ = sf._context(sf.PARAMETER_SET)
    last = read(Path(__file__).resolve().parents[1] / "runs" / LAST)
    before, Y, history = last["fit"], last["helium_mass_fraction"], last["histories"]["box"]
    x_last, kw = he.xs(before), he.settings(last, before)
    held = {he.NAMES.index(n): v for n, v in before["fixed"].items()}
    many, t0 = len(he.SEEDS), time.time()

    def say(text):
        print(f"{time.time() - t0:.0f} s: {text}", flush=True)

    def brighter(a):
        return tuple(v + math.log10(a) * (i == he.I_S) for i, v in enumerate(x_last))

    def by(names, done):
        return {n: done[i * many:(i + 1) * many] for i, n in enumerate(names)}

    res = dict(solver=SOLVER_VERSION, parameter_set=p.name, helium_mass_fraction=Y,
               environment=dict(python=platform.python_version(), platform=platform.platform(),
                                camb=camb.__version__, numpy=np.__version__, scipy=scipy.__version__),
               fit_resolution=sf.FIT_RESOLUTION, fit_z_min=he.Z_MIN, parameters=list(he.NAMES), xi=he.XI, split_ev=he.SPLIT,
               xray=last["xray"], histories=last["histories"],
               depths=[dict(quasar=q, paper=2016 if q in hd.FROM_2016 else 2019, z=z, depth=t, up=a, down=b)
                       for q, rows in hd.DEPTHS.items() for z, t, a, b in rows if hd.BINS[0][0] < z < hd.BINS[-1][1]])

    # how far light goes in boxes of the last model, for all that follows
    with fast():
        u, _, _ = he.solved(base, Y, p, x_last, kw)
    first = hf.fit_all(he.box_tasks(p.name, Y, hb.model_rows(u, again=True), **WHOLE), workers, cache, run=he._box)
    old, kw = kw, dict(kw, **travels(first))
    res["first"] = dict(runs=first, **travels(first))

    # boxes with more and less light, and what they say about the measured depths
    models, lights = {}, (*FAINTER, *SCALES)
    with fast():
        for a in lights:
            models[a] = for_box(*he.solved(base, Y, p, brighter(a), kw)[:2])
    every = by(lights, hf.fit_all([t for a in lights for t in box_tasks(
        p.name, Y, models[a], READINGS, short=True, **(FAINT_STOP if a < 0.8 else {}))], workers, cache, run=_box))
    more = by(lights, hf.fit_all([t for a in lights for t in box_tasks(
        p.name, Y, models[a], READINGS, seeds=MORE_SEEDS, short=True, early=True, z_last=EARLY)], workers, cache, run=_box))
    runs, early = {a: every[a] for a in SCALES}, {a: beyond(every[a]) + more[a] for a in lights}
    tables = {way: table(models, runs, way) for way in ("past", "sharp", "balance")}
    with ProcessPoolExecutor(max_workers=max(1, workers)) as ex:
        counted = [list(q) for q in zip(*ex.map(_own, [(p.name, Y, brighter(a), kw) for a in lights]))]
    own = [q[len(FAINTER):] for q in counted[:-len(BEYOND)]]                    # below EARLY as the fits have it

    def look(a):
        rows = beside(every[a], "1")[:-len(BEYOND)] + beside(early[a], "1", bins=BEYOND)
        return dict(light=a, end=models[a]["end"], box_end=[r["end"] for r in every[a]],
                    bins=[{k: q[k] for k in ("z", "left", "dark_measured", "dark_mock", "mock", "p")} for q in rows])
    res["scan"] = dict(
        light=list(SCALES), tables=tables, own=[q[len(FAINTER):] for q in counted],
        early=dict(light=list(lights), boxes=len(early[1.0]), own=counted[-len(BEYOND):],
                   tables={way: table(models, early, way, bins=BEYOND) for way in tables}),
        looks=[look(a) for a in lights], likeliest={way: likeliest(t) for way, t in tables.items()},
        coverage=coverage(runs, tables["past"], workers))
    res["scan"].update(allowed={way: readings(res["scan"], way) for way in tables},
                       with_less=with_less(models, runs, early, own + counted[-len(BEYOND):], workers))
    x_start = brighter(res["scan"]["likeliest"]["past"]["boxes"]["scale"])
    res["dark_from"] = dark_from(he._power(p.name, Y), models[1.0])
    say(f"{len(lights) * (many + len(MORE_SEEDS))} boxes with more and less light")

    # the fits
    main = dict(kw, table=tables["past"])

    def task(x, fixed=held, **o):
        return p.name, Y, tuple(map(float, x)), dict(fixed), dict(main, **o)

    def fits(tasks, label):
        out = hf.fit_all(tasks, workers, cache, run=_run)
        say(f"{label}, {len(out)} fits, lowest chi2 {min(f['chi2_total'] for f in out):.3f}")
        return out

    def short(f, t):
        out = dict(hf._brief(f), **hf.physical(f))
        out["fixed"] = {he.NAMES[i]: v for i, v in t[3].items()}
        o = {k: v for k, v in t[4].items() if k not in ("history", "paths", "uneven", "table")}
        name = lambda v, these: next((n for n, q in these.items() if q == v), None)
        out["settings"] = dict(o, history="box", box=name(t[4]["paths"], {n: travels(last["boxes"][n]["runs"])["paths"] for n in he.FITTED_BOXES}) or "first",
                               table=t[4]["table"] and (name(t[4]["table"], tables) or "counted in full"))
        return out

    def counts(name):
        shift = qx.record(base.replace(quasars=name).epsilon_912)["from_xray_counts"] - last["xray"]["from_xray_counts"]
        x = [v + shift * (i in (he.I_S, he.I_X)) for i, v in enumerate(x_start)]
        return task(x, quasars=name, xray=[qx.LIGHT[0] + shift, qx.LIGHT[1]])
    variants = {
        "no helium spectra": task(x_last, table=None),
        "spectra beyond z = 2.82 alone": task(x_start, bins=[3, 4, 5, 6]),
        "spectra below z = 2.82 alone": task(x_start, bins=[0, 1, 2]),
        "every stretch counted in full": task(x_start, table=[dict(r, counts=1.0) for r in tables["past"]]),
        "bubbles with sharp edges": task(x_start, table=tables["sharp"]),
        "helium in balance with the light": task(x_start, table=tables["balance"]),
        **{n: task(x_start, **travels(last["boxes"][n]["runs"])) for n in he.FITTED_BOXES},
        "bubbles keep light up to 100 eV": task(x_start, split=100.0),
        "bubbles keep light up to 300 eV": task(x_start, split=300.0),
        "one power law from 54.4 eV to 2 keV": task(x_start, shape="line"),
        "one power law from 54.4 eV to 1 keV": task(x_start, shape="marconi2004"),
        "X-rays as in Laor et al. 1997": task(x_start, shape="laor1997"),
        "X-ray light left free": task(x_start, xray=[qx.LIGHT[0], 5.0]),
        "quasars counted to M = -18": counts("kulkarni2019_m18"),
        "quasars of Shen et al. 2020": counts("shen2020"),
        "temperatures of Hiss et al. 2018": task(x_start, low=["Hiss2018"]),
        "temperatures of Walther et al. 2019": task(x_start, low=["Walther2019"]),
        "no temperatures below z = 4": task(x_start, low=[]),
        "front temperature free": task(x_start, {i: v for i, v in held.items() if i != he.I_FRONT}),
    }
    begin = [task(x_start), task(x_last)]
    every = begin + list(variants.values())
    done = fits(every, "starts and variants")
    best = min(done[:len(begin)], key=lambda f: f["chi2_total"])
    with fast():
        free, cov = gc._curvature(task(he.xs(best)), residuals, he.SPACE)
    points = gc.profile_starts(he.xs(best), free, cov, PROFILED, he.SPACE)
    prof = fits([task(x, {**held, he.NAMES.index(n): v}) for n, v, x in points], "profile")
    lowest = min([best] + prof, key=lambda f: f["chi2_total"])
    if lowest is not best:
        best = min(fits([task(he.xs(lowest))], "polish") + [dict(lowest, n_free=best["n_free"], fixed=best["fixed"])],
                   key=lambda f: f["chi2_total"])
    x = he.xs(best)
    res["starts"] = [short(f, t) for f, t in zip(done, begin)]
    res["fit"] = dict(best, **hf.physical(best), settings=dict(
        short(best, begin[0])["settings"], paths=kw["paths"], uneven=kw["uneven"]))
    res["parabolic_errors"] = {he.NAMES[i]: math.sqrt(cov[j, j]) for j, i in enumerate(free)}

    # what no fit has used, for each of them and for the last study
    todo = [task(x), task(x_last, **{k: old[k] for k in ("paths", "uneven")})] + [t[:2] + (he.xs(f),) + t[3:] for t, f in zip(every[2:], done[2:])] + [
        task(he.xs(f)) for f in prof]
    with ProcessPoolExecutor(max_workers=max(1, workers)) as ex:
        seen = list(ex.map(_compare, [(t[0], t[1], t[2], t[4], tables["past"]) for t in todo]))
    n = len(variants)
    res["ladder"] = {"last study": seen[1], BEST: dict(short(best, begin[0]), **seen[0])}
    res["variants"] = {m: dict(short(f, t), **c) for (m, t), f, c in zip(variants.items(), done[2:], seen[2:2 + n])}
    res["profiles"] = {}
    for name in PROFILED:
        q = sorted([(v, f, c["done"]) for (m, v, _), f, c in zip(points, prof, seen[2 + n:]) if m == name]
                   + [(best["x"][name], best, seen[0]["done"])], key=lambda t: t[0])
        res["profiles"][name] = dict(
            points=[dict(value=v, chi2_total=f["chi2_total"], done=d) for v, f, d in q],
            interval_68=sf.interval([(v, f["chi2_total"]) for v, f, _ in q], best["x"][name], best["chi2_total"], parabolic=True))
    say("comparisons")

    # boxes of the fitted model, and of the same light from other quasars or in other cells
    with fast():
        u, own, _ = solved(base, Y, p, x, main)
    fitted = for_box(u, own)
    boxes = by(["main", *he.OTHER_BOXES], hf.fit_all(
        box_tasks(p.name, Y, fitted, FINAL, slices=True) + [t for o in he.OTHER_BOXES.values() for t in box_tasks(
            p.name, Y, fitted, {"1": READINGS["1"]}, short=True, **o)], workers, cache, run=_box))
    own_light = travels(boxes["main"])
    res["boxes"] = {n: dict(settings=dict(he.BOX, **he.OTHER_BOXES.get(n, {})), runs=compact(r), **(own_light if n == "main" else {}),
                            spectra={w: beside(r, q) for w, q in WAYS.items() if n == "main" or w == "past"},
                            off={w: direct(r, tables[w], WAYS[w]) for w in tables if n == "main" or w == "past"})
                    for n, r in boxes.items()}
    res["planes"] = dict(size=he.BOX["size"], cells=he.BOX["cells"], planes=boxes["main"][0]["planes"])
    res["through"] = bright(boxes["main"])
    say("boxes of the fitted model, helium done at z = %.2f" % np.mean([r["end"] for r in boxes["main"]]))
    t = task(x, **own_light)
    f = fits([t], "with the paths of these boxes")[0]
    res["again"] = dict(short(f, t), **own_light, **_compare((p.name, Y, he.xs(f), t[4], tables["past"])))

    # the study's kind of model, for the measured depths and for those of the boxes
    res["study"] = study(p, Y, models[1.0], boxes["main"], workers, cache)
    say("the study's kind of model")

    # the fitted model at full resolution
    y, plain = x[:len(he.pc.NAMES)], dict(quasars=kw["quasars"], xi=kw["xi"], history=[list(v) for v in history["history"]])
    plain["options"] = he.options(x, kw["paths"])
    with fast():
        islands = iz.mean_rows(base, Y, y, plain)
    q = hf.fit_all([q for o, seeds in ((dict(iz.MAIN, slices=True), iz.SEEDS[:1]), (iz.MAIN, iz.SEEDS[1:]))
                    for q in iz.box_tasks(p.name, Y, islands, o, seeds)], workers, cache, run=iz._box)
    patches = iz.average(q)
    res["box"] = dict(radius_cmpc=patches["radius_cmpc"], history=patches["history"], dates=patches["dates"],
                      neutral=patches["neutral"], used=dict(radius_cmpc=history["radius_cmpc"], history=history["history"]),
                      planes=dict(size=iz.MAIN["size"], cells=iz.MAIN["cells"], planes=q[0]["planes"]))
    say("neutral patches %.2f Mpc, used %.2f" % (patches["radius_cmpc"], history["radius_cmpc"]))
    with ProcessPoolExecutor(max_workers=max(1, workers)) as ex:
        full = ex.submit(he._full, (p.name, Y, x, BEST, plain))
        numerics = ex.map(_numerics, [(p.name, Y, x, main, r) for r in (210, he.FULL, 70)])
        with fast():
            u, own, _ = solved(base, Y, p, x, dict(main, resolution=he.FULL))
        res["numerics"], res["models"] = list(numerics), {BEST: full.result()}
    res["final"] = dict(he.compare(u, own, own_light["uneven"]), spectra=placed(u, own, tables["past"]))
    gas = own.at(rt.Z_AT)
    res["rates"] = rt.rates_record(u, gas)
    res["gas"] = he.page_gas(own, gas, last["gas"]["by_date"]["date"])
    res["light"] = he.helium_light(u, own, own_light["uneven"])
    res["sets"] = temperature_data([dict(z=z, T0=t, gamma=g) for z, (t, g) in own.at(
        sorted({z for d in T0_DATA.values() for z, _, _ in d["rows"]})).items()])
    res["limits"] = [dict(z=z, value=v, sigma=e, kind=k, source=n, model=u.x_HI(z)) for z, v, e, k, n in iz.LIMITS]
    say("full-resolution model")
    return res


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


def study(p, Y, model, runs, workers, cache):
    """Depths read by the study's kind of model (steady_light): the measured ones, and mock
    ones from the boxes `runs`, whose helium is known."""
    from concurrent.futures import ProcessPoolExecutor
    kinds = {"study": (sl.XI, True, "study"), "warm gas": (sl.XI, True, "warm"), "paths longer in dense gas": (1.5, False, "study")}
    tables = {}
    for xi, fine in {v[:2] for v in kinds.values()}:
        tasks = steady_tasks((p.name, Y), model["sky"], model["atoms"], p.omega_b + p.omega_cdm, xi, fine)
        tables[xi] = [t for q in hf.fit_all(tasks, workers, cache, run=_steady) for t in q]
    rng, sets, truth = np.random.default_rng(12), [], average(runs, "1", "left")
    for b, (through, zs) in zip(hd.BINS, together(runs, "1")):
        slots = hd.within(SLOTS, b)
        sets.append(np.concatenate([[hd.depths(slots)], hd.samples(through, zs, slots, MOCKS, rng)]))
    todo = [(n, i) for n in kinds for i in range(len(hd.BINS))]
    with ProcessPoolExecutor(max_workers=max(1, workers)) as ex:
        read_all = list(ex.map(_read, [([t for t in tables[kinds[n][0]] if t["bin"] == i], kinds[n][2], i, sets[i]) for n, i in todo]))
    out = {n: [] for n in kinds}
    for (n, i), ((real, *mock), light) in zip(todo, read_all):
        best = [q["left"][0] for q in mock]
        out[n].append(dict(z=hd.middle(hd.BINS[i]), measured=real, theirs=light, truth=truth[i], mocks=len(mock),
                           best=np.quantile(best, (0.16, 0.5, 0.84)).tolist(),
                           lowest=float(np.median([q["left"][1] for q in mock])), highest=float(np.median([q["left"][2] for q in mock])),
                           holds_truth=float(np.mean([q["left"][1] <= truth[i] <= q["left"][2] for q in mock])),
                           reads=sorted(float(f"{v:.4g}") for v in best)))
    return out


def settings(r, f):
    """The options of residuals for the stored fit."""
    o = he.settings(r, f)
    return dict({k: v for k, v in o.items() if k != "box"}, table=r["scan"]["tables"][o["table"]])


def replay(out, rtol=1e-6):
    """Recompute the stored summaries of the scan and the pulls at the stored fit without
    fast_solver, and compare."""
    r, last = read(Path(out) / "helium_spectra_check.json"), read(Path(out) / LAST)
    base, p = sf._context(r["parameter_set"])
    f, Y = r["fit"], r["helium_mass_fraction"]
    if r["histories"] != last["histories"] or r["xray"] != last["xray"]:
        raise ValueError("the islands or X-rays of the fit are not those of helium_end_check")
    for i, (b, row) in enumerate(zip(hd.BINS, r["scan"]["tables"]["past"])):
        x, q = hd.depths(hd.within(SLOTS, b)), r["boxes"]["main"]["spectra"]["past"][i]
        rt._close([len(x), *np.quantile(x, (0.16, 0.5, 0.84))], [q["n"], *q["measured"]], f"measured depths at z = {row['z']}", 1e-9)
    for way, kept in r["scan"]["allowed"].items():
        for a, c in zip(readings(r["scan"], way), kept, strict=True):
            for v, w in ((a, c), (a["in_boxes"], c["in_boxes"]), (a["as_given"], c["as_given"])):
                rt._close([v["best"], *v["1"][:2], *v["3.84"][:2]], [w["best"], *w["1"][:2], *w["3.84"][:2]],
                          f"share of He II at z = {c['z']}, {way}", 1e-6)
    b = r["boxes"]["main"]
    for q in (b, r["first"]):
        rt._close([q["paths"], q["uneven"]], list(travels(q["runs"]).values()), "how far light goes in the boxes", 1e-9)
    got = residuals(base, Y, p, he.xs(f), **settings(r, f))
    if {k: len(v) for k, v in got.items()} != {k: len(v) for k, v in f["pulls"].items()}:
        raise ValueError("helium spectra mismatch in the data sets")
    for k, vals in got.items():
        for j, (a, c) in enumerate(zip(vals, f["pulls"][k])):
            if not math.isclose(a, c, rel_tol=rtol, abs_tol=1e-5):
                raise ValueError(f"helium spectra mismatch at {k}[{j}] ({a} vs {c})")
    others = [s["chi2_total"] for s in r["starts"]] + [q["chi2_total"] for v in r["profiles"].values() for q in v["points"]]
    if f["chi2_total"] > min(others) + 1e-9:
        raise ValueError("the stored fit is not the lowest chi2 found")


def report(res):
    three = lambda v: [round(q, 3) for q in v]
    s = res["scan"]
    print("light of the quasars, helium done, and in the boxes",
          [(q["light"], round(q["end"] or 0.0, 3), three([v or 0.0 for v in q["box_end"]])) for q in s["looks"]])
    for way, t in s["allowed"].items():
        print("share of He II that the depths allow,", way)
        for r in t:
            for name, q in (("", r), (" with the light of the boxes' quasars", r["as_given"])):
                print("    z %.2f best %.3f, 68%% %.3f to %.3f, 95%% %.3f to %.3f" % (r["z"], q["best"], *q["1"][:2], *q["3.84"][:2]),
                      "with %.2f of the light" % q["light"], "ends of the scan", q["1"][2:], q["3.84"][2:], "at the study's share", q.get("off"), name)
    for rows in s["with_less"]:
        for name, these in (("", rows), (" with the light of the boxes' quasars", [dict(q["as_given"], z=q["z"]) for q in rows])):
            print("without a quarter of the boxes", " | ".join("%.2f: %.3f (%.3f to %.3f)" % (q["z"], q["best"], *q["1"][:2]) for q in these), name)
    for t in s["looks"]:
        print("light x %.2f:" % t["light"], " | ".join("%.2f: left %.3f dark %.2f (%.2f) p %.3f" % (
            q["z"], q["left"], q["dark_mock"], q["dark_measured"], q["p"]) for q in t["bins"]))
    print("light of the quasars that the depths like best", s["likeliest"])
    print("share of He II in even light that leaves nothing to see", [(r["z"], round(r["share"], 4)) for r in res["dark_from"]])
    print("mock sets: 2 ln(best / true)", [(r["z"], round(r["mean"], 2), round(r["below"], 2)) for r in s["coverage"]])

    def line(n, f):
        head = "(%d, %d free) %s" % (f["n_data"], f["n_free"], {k: round(f[k], 3) for k in (
            "f6", "kappa", "quasar_scale", "quasar_index")}) if "x" in f else ""
        print("%s: chi2 %.2f %s" % (n, f["chi2_total"], head), {k: round(v, 2) for k, v in f["chi2"].items()}, f.get("at_bound", ""))
        g = f["gas"]
        print("    helium done %.3f" % f["done"], {k: v and round(v, 2) for k, v in f["dates"].items()}, "hydrogen",
              {k: v and round(v, 3) for k, v in f["when"]["dates"].items()}, "photons per helium atom",
              {k: round(v, 2) for k, v in f["photons_per_helium"].items()})
        print("    T0", [round(t) for z, t in zip(g["z"], g["T0"]) if z <= 4.21], {k: (round(d["chi2_T0"], 1), round(d["mean_ratio_T0"], 2))
                                                                                    for k, d in f["temperatures"].items()})
        print("    spectra", [(q["z"], round(q["scale"], 2), round(q["light"], 2), round(q["left"], 3), *(round(v, 1) for v in q["pulls"]))
                              for q in f["spectra"]])
        print("    left", [(v["z"], v.get("value", v.get("above")), round(v["model"], 3)) for v in f["left"]])
    for group in ("ladder", "variants"):
        print("====", group)
        for n, f in res[group].items():
            line(n, f)
    print("starts", [round(q["chi2_total"], 3) for q in res["starts"]])
    print("best", {k: round(v, 4) for k, v in res["fit"]["x"].items()})
    print("errors", {k: round(v, 3) for k, v in res["parabolic_errors"].items()})
    for n, q in res["profiles"].items():
        print(n, [(round(v["value"], 3), round(v["chi2_total"], 2), round(v["done"], 3)) for v in q["points"]], q["interval_68"])
    if "boxes" not in res:
        return
    print("==== boxes of the fitted model")
    for n, b in res["boxes"].items():
        print("%s: done" % n, [r["end"] and round(r["end"], 2) for r in b["runs"]])
        for w, rows in b["spectra"].items():
            print("   ", w, " | ".join("%.2f: p %.3f left %.3f depth %.2f (%.2f) dark %.2f (%.2f)" % (
                q["z"], q["p"], q["left"], q["mock"][1], q["measured"][1], q["dark_mock"], q["dark_measured"]) for q in rows))
        print("    2 ln(best / likelihood)", {w: (round(sum(v), 1), [round(q, 1) for q in v]) for w, v in b["off"].items()})
    line("with the paths of these boxes", res["again"])
    print("==== the study's kind of model")
    for n, rows in res["study"].items():
        for q in rows:
            m = q["measured"]
            print("    %s z %.2f measured: p %.2f left %.3f (%.3f to %.3f), rate %.2f, path %.1f (%.1f to %.1f)" % (
                n, q["z"], m["p"], *m["left"], 1e15 * m["rate"][0], *m["path"]), "| mocks with %.3f: %s, ranges %.3f to %.3f, truth inside %.2f" % (
                q["truth"], three(q["best"]), q["lowest"], q["highest"], q["holds_truth"]),
                "| in the study's own light %.3f, there %.3f" % (q["theirs"]["here"], q["theirs"]["left"]) if q["theirs"] else "")
    for r in res["numerics"]:
        print("resolution", r)
    b, r, m = res["box"], res["rates"], res["models"][BEST]
    print("neutral patches %.2f Mpc, used %.2f" % (b["radius_cmpc"], b["used"]["radius_cmpc"]), b["dates"])
    print("hydrogen rates", three(r["model_over_measured"]), "mean %.3f" % r["mean_ratio"])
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
    write(args.out / "helium_spectra_check.json", res)
    report(res)
    print(f"{time.time() - t0:.0f} s with {args.workers} workers")


if __name__ == "__main__":
    main()
