"""Do middle-sized gas clouds become rarer toward earlier times?

small_cloud_check needs clouds of about 10^17 hydrogen atoms per cm^2, which
stop about half of the ionizing light, to become rarer toward higher redshift
while all others become more common. It assumes a power law in 1+z for them,
and no survey in it counts them past z = 2.4. Here that result is tested with
the absorber data alone, without any radiation:

  laws      the middle group follows the published evolution (P19, Puchwein et
            al. 2019), or keeps a steady number per unit redshift, or per unit
            of absorption distance, or a free power law, or a free curve;
  steps     its number is free at five redshifts, for a range at each;
  counting  simulated sightlines on which clouds are counted one by one, with
            neighbours merged as Crighton et al. 2019 describe, or by the
            light lost to all of them, beside the 25 quasars of Songaila &
            Cowie 2010 at z = 4.2-6.0 and their optical depths.

The data are DESI's 17 paths, 11 counts of thick clouds and 20 numbers of
clouds by size, as in small_cloud_check, and the three paths of Worseck et al.
2014 at z = 4.56-5.16. Not fitted: Songaila & Cowie 2010, and the count of
Fumagalli et al. 2020 in SDSS DR16, except in one variant.

Then the whole fit of small_cloud_check is repeated with two of these laws to
see whether the sources of light depend on the choice.

    python -m validation.early_cloud_check [--workers N] [--cache FILE]

Needs numpy, scipy and camb. Writes runs/early_cloud_check.json. Delete the
cache file after any change to the solvers or the data.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
import math
import os
from pathlib import Path
import platform
import time

import numpy as np

from immortalis.uv_background import (E_HI, EVOLUTION_PIVOT, SOLVER_VERSION, absorber_distribution,
                                      cross_section)
from . import gas_cloud_check as gc
from . import rate_shape_check as rs
from . import small_cloud_check as sc
from . import source_fit_check as sf
from .qualification import read, write

C_KM = 299792.458
WORSECK = tuple(r[:4] for r in rs.OTHER_PATHS if r[4].startswith("Worseck"))
# Fumagalli, Fotopoulou & Thomson 2020 (arXiv:2009.03322), Sect. 5: clouds with
# an optical depth above 2 per unit redshift at z = 3.3-3.6 in SDSS DR16, found
# by a random forest. The error is Poisson's. They note that clouds just below
# 2 are in the sample.
FUMAGALLI2020 = dict(z=(3.3, 3.6), value=2.32, sigma=0.08)
# Prochaska et al. 2010 (arXiv:0912.0292), Sect. 8.3.1: the paths at z = 3.7
# need log10 f(N, X) of at least this at 10^17.
PROCHASKA2010_F17 = dict(z=3.7, at_least=-19.0)
# Songaila & Cowie 2010 (arXiv:1007.3262), Table 1: quasar redshift, redshift
# of the first cloud below it with an optical depth above 1, and that depth
# (True: a lower limit). They searched down to z = 3.923. The depths have a
# scatter of 0.3 from the continuum (Sect. 2.1).
SONGAILA_QUASARS = (
    (4.170, None, None, False), (4.170, 3.99060, 4.6, False), (4.190, None, None, False),
    (4.320, None, None, False), (4.363, 4.23037, 2.8, False), (4.390, 4.29520, 1.1, False),
    (4.420, 4.37745, 1.1, False), (4.460, 4.32691, 4.2, True), (4.510, 4.18764, 5.2, True),
    (4.550, 4.25832, 5.7, True), (4.565, 4.28753, 1.9, False), (4.580, 4.36619, 1.5, False),
    (4.610, 4.48567, 6.2, True), (4.780, 4.62166, 4.4, True), (4.810, 4.34606, 4.3, True),
    (4.850, 4.74902, 5.0, True), (4.900, 4.67670, 4.1, True), (5.010, 4.97626, 1.7, False),
    (5.070, None, None, False), (5.420, 5.40306, 4.6, True), (5.745, 5.64344, 2.6, True),
    (5.800, 5.72026, 3.6, True), (5.820, 5.47923, 2.5, True), (5.930, 5.89278, 2.3, False),
    (5.990, 5.97264, 2.6, False))
SONGAILA_LIMIT, SONGAILA_SCATTER = 3.923, 0.3
PROXIMATE_KMS = 3000.0             # clouds this close to the quasar are left out
# Crighton et al. 2019 (arXiv:1810.10040), Sect. 4.4: neighbours within this
# velocity are taken for one cloud with the sum of their depths.
MERGE_KMS, MERGE_ABOVE = 9000.0, 0.5
Z_STEPS = (2.3, 3.1, 3.8, 4.5, 5.1)
Z_SHOW = (2.2, 3.0, 3.7, 4.4, 5.0)
Z_DRAWN = tuple(round(2.0 + 0.1 * i, 1) for i in range(36))      # for the viewer


# -- three groups of clouds with any law for the middle one -------------------
@lru_cache(maxsize=None)
def _published(name):
    return absorber_distribution(name, evolution=((16.0, 0.0, 0.0), (17.0, 0.0, 0.0),
                                                  (18.0, 0.0, 0.0)))


@lru_cache(maxsize=20000)
def _published_nodes(name, z):
    return np.array(_published(name).nf_nodes(z))


@lru_cache(maxsize=200000)
def _published_f(name, log_n, z):
    return absorber_distribution(name).log_f(log_n, z)


class Clouds:
    """small_cloud_check's distribution, with the middle factor given as
    middle(z), the log10 of the factor on the published one at 10^17. small and
    thick are (d, s) as there. The same numbers as uv_background gives for a
    power law, but quicker, since the published values are kept."""

    def __init__(self, small, middle, thick, name="puchwein2019"):
        self.small, self.middle, self.thick, self.name = small, middle, thick, name
        self.base = _published(name)
        self.n, self.log_n = self.base.n, np.array(self.base.log_n)
        self.log_lo, self.log_hi = self.base.log_lo, self.base.log_hi
        self.z_low = self.base.spec["z_split"][0]
        self._t = np.clip(self.log_n - 16.0, 0.0, 2.0)

    def factors(self, z):
        z = max(z, self.z_low)
        x = math.log10((1.0 + z) / (1.0 + EVOLUTION_PIVOT))
        return (self.small[0] + self.small[1] * x, self.middle(z), self.thick[0] + self.thick[1] * x)

    def log_factor(self, z, log_n):
        return float(np.interp(log_n, sc.POINTS, self.factors(z)))

    def log_f(self, log_n, z):
        f = _published_f(self.name, float(log_n), z)
        return None if f is None else f + self.log_factor(z, log_n)

    def nf_nodes(self, z):
        return _published_nodes(self.name, z) * 10.0 ** np.interp(self._t, (0.0, 1.0, 2.0), self.factors(z))

    continuum_depth = property(lambda self: type(self.base).continuum_depth.__get__(self))
    redshift_at_depth = property(lambda self: type(self.base).redshift_at_depth.__get__(self))


def _x(z):
    return math.log10((1.0 + z) / (1.0 + EVOLUTION_PIVOT))


@lru_cache(maxsize=None)
def published_index(name="puchwein2019"):
    """Index of 1+z in the published number per unit redshift at 10^17."""
    a, b = Z_STEPS[0], Z_STEPS[-1]
    f = absorber_distribution(name)
    return (f.log_f(17.0, b) - f.log_f(17.0, a)) / (_x(b) - _x(a))


# Each law gives middle(z) from its free numbers v; v[0] is always d, the
# factor at z = 3.5.
LAWS = {
    "published evolution": (1, lambda v, g: lambda z: v[0]),
    "steady per unit redshift": (1, lambda v, g: lambda z: v[0] - g * _x(z)),
    "steady per absorption distance": (1, lambda v, g: lambda z: v[0] - g * _x(z) + math.log10(
        gc._dx_dz(z) / gc._dx_dz(EVOLUTION_PIVOT))),
    "free power law": (2, lambda v, g: lambda z: v[0] + v[1] * _x(z)),
    "free curve": (3, lambda v, g: lambda z: v[0] + v[1] * _x(z) + v[2] * _x(z) ** 2),
    "free at five redshifts": (5, lambda v, g: lambda z: float(np.interp(
        _x(z), [_x(q) for q in Z_STEPS], v))),
}
START = {1: [0.2], 2: [0.1, -3.0], 3: [0.1, -3.0, 0.0], 5: [0.6, 0.4, 0.0, -0.5, -0.4]}
SCALE = {1: [0.1], 2: [0.15, 1.0], 3: [0.15, 1.0, 10.0], 5: [0.15] * 5}


def distribution(law, v, absorbers="puchwein2019"):
    """The clouds of a law at v = (small d, s, thick d, s, the law's own)."""
    return Clouds(tuple(v[:2]), LAWS[law][1](list(v[4:]), published_index(absorbers)),
                  tuple(v[2:4]), absorbers)


# -- the data -----------------------------------------------------------------
@lru_cache(maxsize=1)
def _distances():
    om = rs.REF_COSMOLOGY["omega_m"]
    z = np.linspace(0.0, 8.0, 8001)
    f = 1.0 / ((1.0 + z) * np.sqrt(om * (1.0 + z) ** 3 + 1.0 - om))
    d = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1])) * (z[1] - z[0])])
    return z, d * C_KM / (100.0 * rs.REF_COSMOLOGY["h"])


def path(dist, z):
    """Proper Mpc from z to where the light has met an optical depth of one."""
    zs, d = _distances()
    end = dist.redshift_at_depth(z)
    return float(np.interp(z, zs, d) - np.interp(end, zs, d))


NEW_COUNT = tuple(r for r in gc.COUNTS if r[4] != "SDSS") + (
    (0.5 * sum(FUMAGALLI2020["z"]), FUMAGALLI2020["value"], FUMAGALLI2020["sigma"],
     FUMAGALLI2020["sigma"], "SDSS"),)


def pulls(dist, *, desi="telfer2002", counts=gc.COUNTS, sizes=("lines_Rudie2013", "lines_Kim2013",
                                                               "lines_Kim2021"),
          early_paths=True, floor=0.0):
    out = {}
    if desi:
        r, s, _ = rs.desi_pulls(dist, desi)
        out["DESI"], out["DESI_template_shift"] = r, [s]
    if counts:
        n, t, _, _ = gc.cloud_pulls(dist, counts)
        out["counts"], out["SDSS_common_shift"] = n, [t]
    lines = sc.line_pulls(dist, floor)
    out.update({k: lines[k] for k in sizes})
    if early_paths:
        out["Worseck2014"] = [sf._pull(path(dist, z), v, a, b) for z, v, a, b in WORSECK]
    return out


# -- fits without radiation ---------------------------------------------------
def number(dist, z, lo=0.5, hi=2.0):
    """Clouds per unit redshift with an optical depth between lo and hi."""
    return rs.lyman_limit_systems(dist, z, lo) - rs.lyman_limit_systems(dist, z, hi)


def fit(law, start=None, hold=None, absorbers="puchwein2019", **kw):
    """Least squares for one law; hold = (index of the law's number, value)."""
    from scipy.optimize import least_squares
    n = LAWS[law][0]
    x0 = [0.09, 0.0, 0.12, 0.0] + START[n] if start is None else list(start)
    scale = [0.03, 0.4, 0.03, 0.4] + SCALE[n]
    free = [i for i in range(4 + n) if hold is None or i != 4 + hold[0]]

    def full(u):
        v = np.array(x0, float)
        v[free] = u
        if hold is not None:
            v[4 + hold[0]] = hold[1]
        return v

    def fun(u):
        return np.concatenate(list(pulls(distribution(law, full(u), absorbers), **kw).values()))
    o = least_squares(fun, [x0[i] for i in free], x_scale=[scale[i] for i in free], diff_step=1e-3)
    v = full(o.x)
    dist = distribution(law, v, absorbers)
    cov = np.linalg.pinv(o.jac.T @ o.jac)
    parts = pulls(dist, **kw)
    return dict(law=law, x=[float(a) for a in v], sigma=[float(a) for a in np.sqrt(np.diag(cov))],
                n_free=len(free), n=sum(len(q) for k, q in parts.items() if k not in gc.NOT_DATA),
                chi2=float(2.0 * o.cost), chi2_parts={k: float(sum(a * a for a in q)) for k, q in parts.items()},
                absorbers=absorbers, half_opaque={f"{z:g}": number(dist, z) for z in Z_SHOW})


VARIANTS = {
    "all data": {},
    "without Worseck et al. 2014": dict(early_paths=False),
    "without DESI's paths": dict(desi=None),
    "DESI paths with the other template": dict(desi="lusso2015"),
    "without the counts of thick clouds": dict(counts=None),
    "SDSS count of 2020 instead of 2010's": dict(counts=NEW_COUNT),
    "without Rudie et al. 2013": dict(sizes=("lines_Kim2013", "lines_Kim2021")),
    "without Kim et al. 2013": dict(sizes=("lines_Rudie2013", "lines_Kim2021")),
    "without both": dict(sizes=("lines_Kim2021",)),
    "0.07 dex more error on the clouds by size": dict(floor=0.07),
    "absorbers of Haardt & Madau 2012": dict(absorbers="haardt_madau2012"),
}
TESTED = ("published evolution", "steady per unit redshift", "free power law")
VARIED = TESTED + ("free curve",)


def _fit(task):
    law, start, hold, kw = task
    return fit(law, start, hold, **kw)


# -- counting on simulated sightlines -----------------------------------------
class Sightlines:
    """Clouds placed at random with the numbers of a distribution. Those below
    10^15 cm^-2 only add a smooth depth."""

    def __init__(self, dist, z_lo, z_hi, log_lo=15.0, n_z=61, n_n=401):
        self.z_lo, self.z_hi = z_lo, z_hi
        self.sigma = cross_section("HI", E_HI)
        self.zg = np.linspace(z_lo, z_hi, n_z)
        self.ng = np.linspace(log_lo, dist.log_hi, n_n)
        f = np.array([[10.0 ** (dist.log_f(v, z) + v) for v in self.ng] for z in self.zg]) * math.log(10.0)
        step = self.ng[1] - self.ng[0]
        self.above = np.concatenate([np.zeros((n_z, 1)), np.cumsum(0.5 * (f[:, 1:] + f[:, :-1]), 1) * step], 1)
        self.rate = self.above[:, -1]
        thin = [gc.opacity(dist, z, dist.log_lo, log_lo) for z in self.zg]
        self.smooth = np.concatenate([[0.0], np.cumsum(0.5 * (np.array(thin[1:]) + thin[:-1])) * (self.zg[1] - self.zg[0])])

    def draw(self, rng, z_top, z_bottom):
        """Redshifts, falling, and depths at 912 A of the clouds on one line."""
        most = self.rate.max()
        z = rng.uniform(z_bottom, z_top, rng.poisson(most * (z_top - z_bottom)))
        z = np.sort(z[rng.uniform(0.0, most, len(z)) < np.interp(z, self.zg, self.rate)])[::-1]
        row = np.clip(np.rint((z - self.z_lo) / (self.zg[1] - self.zg[0])).astype(int), 0, len(self.zg) - 1)
        u = rng.uniform(size=len(z)) * self.rate[row]
        n = np.array([np.interp(a, self.above[i], self.ng) for a, i in zip(u, row)])
        return z, 10.0 ** n * self.sigma


def first_single(z, t, depth):
    k = np.flatnonzero(t > depth)
    return (z[k[0]], t[k[0]]) if len(k) else None


def first_merged(z, t, depth, above=MERGE_ABOVE, within=MERGE_KMS):
    """From low to high redshift, a cloud within `within` km/s of the one
    before is added to it, and the two get the higher redshift."""
    k = t > above
    out = []
    for q, d in zip(z[k][::-1], t[k][::-1]):
        if out and (q - out[-1][0]) / (1.0 + q) * C_KM < within:
            out[-1] = (q, out[-1][1] + d)
        else:
            out.append((q, d))
    return next(((q, d) for q, d in reversed(out) if d > depth), None)


def first_all_light(sight, z, t, depth, z_top, z_bottom, step=0.004):
    """Where the light lost to all clouds together reaches the depth, and the
    mean depth over the next 30 A at rest, as Songaila & Cowie measure it."""
    g = np.arange(z_top, z_bottom, -step)
    k = t > 3e-3
    shift = ((1.0 + g)[:, None] / (1.0 + z[k])[None, :]) ** 2.75
    total = (shift * t[k][None, :] * (g[:, None] <= z[k][None, :])).sum(1)
    total = total + np.interp(z_top, sight.zg, sight.smooth) - np.interp(g, sight.zg, sight.smooth)
    j = np.flatnonzero(total > depth)
    if not len(j):
        return None
    z1 = g[j[0]]
    here = (g <= z1) & (g >= (1.0 + z1) * 882.0 / 912.0 - 1.0)
    return z1, -math.log(max(float(np.exp(-total[here]).mean()), 1e-9))


WAYS = ("one by one", "neighbours merged", "all light")


def count(sight, rng, z_top, z_stop, n, depth, ways=WAYS):
    """The first cloud above the depth on n sightlines from a quasar at z_top
    down to z_stop, counted in each way: arrays of redshift (nan where there
    is none) and depth."""
    out = {w: np.full((n, 2), np.nan) for w in ways}
    for i in range(n):
        z, t = sight.draw(rng, z_top, sight.z_lo)
        for w in ways:
            got = (first_single(z, t, depth) if w == WAYS[0] else first_merged(z, t, depth) if w == WAYS[1]
                   else first_all_light(sight, z, t, depth, z_top, sight.z_lo))
            if got is not None and got[0] > z_stop:
                out[w][i] = got
    return out


def edge(z_quasar):
    return z_quasar - (1.0 + z_quasar) * PROXIMATE_KMS / C_KM


def songaila_used():
    """Their sightlines without a cloud beside the quasar."""
    return [r for r in SONGAILA_QUASARS if r[1] is None or r[1] <= edge(r[0])]


def songaila_test(dist, n, seed, window=0.15):
    """What Songaila & Cowie would find on their own sightlines: the number of
    clouds above a depth of one, how many have a depth of 1-2, and the
    likelihood of what they found (first redshift, then depth class)."""
    rng = np.random.default_rng(seed)
    top = max(r[0] for r in SONGAILA_QUASARS)
    sight = Sightlines(dist, SONGAILA_LIMIT - 0.1, top)
    out = {w: dict(found=0.0, thin=0.0, path=0.0, lnL=0.0) for w in WAYS}
    for z_q, z_l, depth, _ in songaila_used():
        first = count(sight, rng, z_q, SONGAILA_LIMIT, n, 1.0)
        for w in WAYS:
            z, t = first[w].T
            keep = ~(z > edge(z_q))
            z, t = z[keep], t[keep] + rng.normal(0.0, SONGAILA_SCATTER, int(keep.sum()))
            hit = np.isfinite(z)
            o = out[w]
            o["found"] += hit.mean()
            o["thin"] += (hit & (t < 2.0)).mean()
            o["path"] += float((edge(z_q) - np.where(hit, z, SONGAILA_LIMIT)).mean())
            if z_l is None:
                p = 1.0 - hit.mean()
            else:
                lo, hi = max(z_l - window, SONGAILA_LIMIT), min(z_l + window, edge(z_q))
                near = hit & (z > lo) & (z <= hi)
                p = near.sum() / len(z) / (hi - lo)
                share = (t[near] < 2.0).mean() if near.any() else 0.5
                share = min(max(share, 0.01), 0.99)
                o["lnL"] += math.log(share if depth < 2.0 else 1.0 - share)
            o["lnL"] += math.log(max(p, 1.0 / n))
    return {w: {k: float(v) for k, v in dict(o, per_redshift=o["found"] / o["path"],
                                             share_1_2=o["thin"] / o["found"]).items()}
            for w, o in out.items()}


def survey_rate(dist, z_range, quasars, depth, n, seed):
    """Clouds above a depth per unit redshift that a survey finds in z_range,
    in each way of counting."""
    rng = np.random.default_rng(seed)
    lo, hi = z_range
    sight = Sightlines(dist, lo - 0.1, max(quasars))
    found, length = dict.fromkeys(WAYS, 0), dict.fromkeys(WAYS, 0.0)
    for q in quasars:
        top = min(edge(q), hi)
        first = count(sight, rng, q, lo, n, depth)
        for w in WAYS:
            z = np.where(np.isfinite(first[w][:, 0]), first[w][:, 0], lo)
            found[w] += int(((z > lo) & (z <= top)).sum())
            length[w] += float(np.clip(top - z, 0.0, None).sum())
    return {w: found[w] / length[w] for w in WAYS}


def _counting(task):
    law, v, n, seed = task
    dist = distribution(law, v)
    z20, z10 = FUMAGALLI2020["z"], (4.2, 5.0)
    mid = 0.5 * sum(z20)
    own = songaila_used()
    return dict(
        law=law, songaila=songaila_test(dist, n, seed),
        # their published numbers join older samples, so the quasars differ
        songaila_bins=[dict(z=z, value=m, sigma=e, one_by_one=rs.lyman_limit_systems(dist, z, 1.0),
                            pull=(rs.lyman_limit_systems(dist, z, 1.0) - m) / e)
                       for z, m, e in sc.SONGAILA2010],
        merged_4_5=survey_rate(dist, z10, [r[0] for r in own if 4.4 < r[0] < 5.1], 1.0, n, seed + 1),
        fumagalli2020=dict(value=FUMAGALLI2020["value"], sigma=FUMAGALLI2020["sigma"],
                           above_2=rs.lyman_limit_systems(dist, mid, 2.0),
                           above_1=rs.lyman_limit_systems(dist, mid, 1.0),
                           counted=survey_rate(dist, z20, (3.7, 3.8, 3.9, 4.0), 2.0, n, seed + 2)),
        prochaska2010_f17=dict(PROCHASKA2010_F17, model=dist.log_f(17.0, PROCHASKA2010_F17["z"])
                               - math.log10(gc._dx_dz(PROCHASKA2010_F17["z"]))),
        half_opaque_z2=dict(z=2.2, model=number(dist, 2.2)),
        paths=[dict(z=z, value=m, plus=a, minus=b, source=who, model=path(dist, z))
               for z, m, a, b, who in rs.OTHER_PATHS])


# -- the check ----------------------------------------------------------------
def _cached(cache, name, tasks, run, workers):
    """run over tasks, keeping finished ones in the cache file."""
    keys = [json.dumps([name, t], sort_keys=True) for t in tasks]
    done = {}
    if cache is not None and Path(cache).exists():
        done = {e["key"]: e["fit"] for e in map(json.loads, Path(cache).read_text(encoding="utf8").splitlines())}
    todo = [i for i, k in enumerate(keys) if k not in done]
    with ProcessPoolExecutor(max_workers=max(1, workers)) as ex:
        for i, f in zip(todo, ex.map(run, [tasks[i] for i in todo])):
            done[keys[i]] = f
            if cache is not None:
                with open(cache, "a", encoding="utf8", newline="\n") as h:
                    h.write(json.dumps(dict(key=keys[i], fit=f)) + "\n")
    return [done[k] for k in keys]


def full_fits(workers, cache):
    """small_cloud_check's whole fit with the middle clouds held to a law."""
    r = read(Path(__file__).resolve().parents[1] / "runs" / "small_cloud_check.json")
    f = r["fit"]
    x0, hold = sc.xs(f), {sc.I_HE: f["x"][sc.NAMES[sc.I_HE]], sc.I_CURVE: 0.0}
    laws = {"steady per unit redshift": -published_index(), "published evolution": 0.0}
    tasks = []
    for s in laws.values():
        x = list(x0)
        x[sc.I_NSLOPE], x[sc.I_NDEX] = s, 0.25
        tasks.append((r["parameter_set"], r["helium_mass_fraction"], tuple(x), {**hold, sc.I_NSLOPE: s},
                      dict(quasars="kulkarni2019_m21", tau="desi")))
    fits = sc.hf.fit_all(tasks, workers, cache, run=sc._run)
    out = {"free power law": sc._short(f, hold, tasks[0][4])}
    for (n, s), g in zip(laws.items(), fits):
        out[n] = sc._short(g, {**hold, sc.I_NSLOPE: s}, tasks[0][4])
    steady = sc._full((r["parameter_set"], r["helium_mass_fraction"],
                       sc.xs(fits[0]), "steady middle clouds", "kulkarni2019_m21"))
    return out, dict(
        half_opaque=steady["sizes"]["half_opaque"], songaila2010=steady["sizes"]["songaila2010"],
        crighton2019=steady["sizes"]["crighton2019"], lines=steady["sizes"]["lines"],
        mean_absorption=steady["sizes"]["mean_absorption"]["models"],
        other_paths=steady["absorbers"]["other_paths"], reionization=steady["reionization"]["summary"],
        rates={k: v["model_over_measured"] for k, v in steady["rates"].items()
               if isinstance(v, dict) and "model_over_measured" in v})


def check(workers=1, cache=None, sightlines=4000, seed=20101224):
    import scipy
    t0 = time.time()

    def say(text):
        print(f"{time.time() - t0:.0f} s: {text}", flush=True)
    res = dict(solver=SOLVER_VERSION, parameter_set=sf.PARAMETER_SET,
               environment=dict(python=platform.python_version(), platform=platform.platform(),
                                numpy=np.__version__, scipy=scipy.__version__),
               data=dict(worseck2014=WORSECK, fumagalli2020=FUMAGALLI2020, prochaska2010_f17=PROCHASKA2010_F17,
                         songaila_quasars=SONGAILA_QUASARS, songaila2010=sc.SONGAILA2010),
               published_index=published_index(),
               published_index_hm12=published_index("haardt_madau2012"))
    laws = _cached(cache, "laws", [(n, None, None, {}) for n in LAWS], _fit, workers)
    res["laws"] = laws = dict(zip(LAWS, laws))
    res["drawn"] = dict(z=Z_DRAWN, half_opaque={
        n: [number(distribution(n, laws[n]["x"]), z) for z in Z_DRAWN] for n in VARIED})
    say("laws")
    names = [(v, n) for v in VARIANTS if VARIANTS[v] for n in VARIED]
    got = _cached(cache, "variants", [(n, None, None, VARIANTS[v]) for v, n in names], _fit, workers)
    res["variants"] = {"all data": {n: laws[n] for n in VARIED}}
    for (v, n), f in zip(names, got):
        res["variants"].setdefault(v, {})[n] = f
    say("variants")

    # the number at each of five redshifts, the others refitted
    steps = laws["free at five redshifts"]
    grid = []
    for i in range(len(Z_STEPS)):
        d, s = steps["x"][4 + i], min(max(steps["sigma"][4 + i], 0.05), 0.6)
        for q in (-2.0, -1.0, 1.0, 2.0):
            x = list(steps["x"])
            x[4 + i] = d + q * s
            grid.append((i, x[4 + i], x))
    prof = _cached(cache, "steps", [("free at five redshifts", x, (i, v), {}) for i, v, x in grid], _fit, workers)
    if min(f["chi2"] for f in prof) < steps["chi2"] - 1e-3:
        raise RuntimeError("a point of a profile lies below the fit")
    res["steps"] = []
    for i, z in enumerate(Z_STEPS):
        pts = [(v, f) for (j, v, _), f in zip(grid, prof) if j == i]
        best = distribution("free at five redshifts", steps["x"])

        def clouds_at(f):
            return number(distribution("free at five redshifts", f["x"]), z)
        iv = sf.interval([(v, f["chi2"]) for v, f in pts], steps["x"][4 + i], steps["chi2"], parabolic=True)
        by_v = sorted([(v, clouds_at(f)) for v, f in pts] + [(steps["x"][4 + i], number(best, z))])
        res["steps"].append(dict(
            z=z, dex=steps["x"][4 + i], half_opaque=number(best, z), interval_68=iv,
            half_opaque_68={k: float(np.interp(iv[k]["value"], *zip(*by_v))) for k in ("lower", "upper")},
            points=[dict(dex=v, chi2=f["chi2"], half_opaque=clouds_at(f)) for v, f in pts]))
    say("five redshifts")

    res["sightlines"] = sightlines
    own = songaila_used()
    res["songaila_found"] = dict(
        quasars=len(own), clouds=sum(r[1] is not None for r in own),
        thin=sum(r[1] is not None and r[2] < 2.0 for r in own),
        path=sum(edge(r[0]) - (r[1] or SONGAILA_LIMIT) for r in own))
    res["counting"] = dict(zip(TESTED, _cached(
        cache, "counting", [(n, laws[n]["x"], sightlines, seed) for n in TESTED], _counting, workers)))
    say("counting on simulated sightlines")
    res["whole_fit"], res["whole_fit_steady"] = full_fits(workers, cache)
    say("the whole fit")
    return res


def replay(out, rtol=1e-6):
    """Recompute chi2 of every law at its stored numbers, and the counts that
    need no simulation."""
    r = read(Path(out) / "early_cloud_check.json")
    for name, f in r["laws"].items():
        got = pulls(distribution(name, f["x"], f["absorbers"]))
        total = sum(a * a for q in got.values() for a in q)
        if not math.isclose(total, f["chi2"], rel_tol=rtol):
            raise ValueError(f"early cloud mismatch for {name} ({total} vs {f['chi2']})")
    for name, drawn in r["drawn"]["half_opaque"].items():
        dist = distribution(name, r["laws"][name]["x"])
        for z, v in list(zip(r["drawn"]["z"], drawn))[::7]:
            if not math.isclose(number(dist, z), v, rel_tol=rtol, abs_tol=1e-9):
                raise ValueError(f"early cloud mismatch in the drawn numbers of {name}")
    five = r["laws"]["free at five redshifts"]
    if five["chi2"] > min(p["chi2"] for s in r["steps"] for p in s["points"]) + 1e-3:
        raise ValueError("a stored profile point lies below the fit")
    for name, c in r["counting"].items():
        dist = distribution(name, r["laws"][name]["x"])
        for b in c["songaila_bins"]:
            if not math.isclose(rs.lyman_limit_systems(dist, b["z"], 1.0), b["one_by_one"], rel_tol=rtol):
                raise ValueError(f"early cloud mismatch in the counts of {name}")


def report(res):
    best = res["laws"]["free power law"]["chi2"]
    print("published index per unit redshift %.2f (HM12 %.2f)" % (res["published_index"], res["published_index_hm12"]))
    for n, f in res["laws"].items():
        print("%-32s chi2 %.2f (%d, %d free) %+.1f" % (n, f["chi2"], f["n"], f["n_free"], f["chi2"] - best),
              [round(v, 2) for v in f["x"]], [round(v, 2) for v in f["sigma"]],
              {k: round(v, 2) for k, v in f["half_opaque"].items()}, {k: round(v, 1) for k, v in f["chi2_parts"].items()})
    for v, fs in res["variants"].items():
        f = fs["free power law"]
        g = res["published_index_hm12" if "Haardt" in v else "published_index"]
        print("%-42s" % v, {n: round(q["chi2"] - f["chi2"], 1) for n, q in fs.items()},
              "index %.2f +- %.2f" % (g + f["x"][5], f["sigma"][5]), "chi2 %.1f (%d)" % (f["chi2"], f["n"]),
              "curve", {k: round(q, 2) for k, q in fs["free curve"]["half_opaque"].items()})
    for s in res["steps"]:
        iv = s["interval_68"]
        print("z %.1f half opaque %.2f (%.2f .. %.2f)" % (s["z"], s["half_opaque"], s["half_opaque_68"]["lower"],
                                                          s["half_opaque_68"]["upper"]),
              iv["lower"]["closed"], iv["upper"]["closed"], [(round(p["dex"], 2), round(p["chi2"], 1)) for p in s["points"]])
    print("Songaila & Cowie found", res["songaila_found"])
    for n, c in res["counting"].items():
        print(n)
        for w, o in c["songaila"].items():
            print("   ", w, {k: round(v, 2) for k, v in o.items()})
        print("    bins", [(b["z"], b["value"], round(b["one_by_one"], 2), round(b["pull"], 1)) for b in c["songaila_bins"]],
              "z 4.2-5.0", {k: round(v, 2) for k, v in c["merged_4_5"].items()})
        q = c["fumagalli2020"]
        print("    2020: above 2 %.2f, above 1 %.2f" % (q["above_2"], q["above_1"]), {k: round(v, 2) for k, v in q["counted"].items()},
              "f17 %.2f" % c["prochaska2010_f17"]["model"], "half opaque z 2.2 %.2f" % c["half_opaque_z2"]["model"])
        print("    paths", [(p["z"], p["value"], round(p["model"], 1)) for p in c["paths"]])
    for n, f in res["whole_fit"].items():
        print("whole fit,", n, "chi2 %.2f (%d, %d free)" % (f["chi2_total"], f["n_data"], f["n_free"]),
              {k: round(v, 3) for k, v in f["x"].items()}, "f3 %.4f" % f["escape_fraction_at"]["3"],
              {k: round(v, 1) for k, v in f["chi2"].items()})
    s = res["whole_fit_steady"]
    print("steady: half opaque", s["half_opaque"], "Songaila %.1f" % s["songaila2010"]["chi2"],
          "absorption", {b: [round(m[k], 2) for k in ("lowest_ratio", "highest_ratio")] for b, m in s["mean_absorption"].items()},
          "\n  paths", [(q["z"], q["value"], round(q["model"], 1), round(q["pull"], 1)) for q in s["other_paths"]],
          "\n  helium done", s["reionization"].get("z_HeIII_full"))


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
    write(args.out / "early_cloud_check.json", res)
    report(res)
    print(f"{time.time() - t0:.0f} s with {args.workers} workers")


if __name__ == "__main__":
    main()
