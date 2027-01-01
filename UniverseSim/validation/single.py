"""One small clump by itself, with many particles, on its orbit in the pull of a large halo and of the galaxy in it.

A test of the formulas in tides.py, which were made from runs of single clumps around a round halo without a disk (Errani &
Navarro 2021, arXiv:2011.07077). The particles of a clump of Navarro, Frenk and White, which thins out beyond ten core radii like
theirs, start in balance. They feel the pull around them and that of each other. The latter is taken as round about the middle of the
clump, so particles pass each other without a push, and some ten thousand of them do. Those that are bound most tightly stay longest.
They are picked from a larger number, so that there are more of them and each weighs less.

  clump   particles of a clump in balance
  around  the steady pull of the matter within some radii, and of a galaxy with its disk
  growing the pull of both while they grow
  back    where something was some time ago on its orbit
  follow  what is left of a clump after some time
  paper   two runs of that paper once more

Masses are in suns, lengths in kpc, speeds in km/s and times in billions of years.
"""
from functools import lru_cache
import math

import numpy as np

from . import milky_way_sky as ms
from .satellites import GYR

CUT = 10.0                                   # core radii beyond which a clump thins out
MANY = 2_000_000                             # particles of equal mass from which those of a run are picked
LEAST = 200                                  # bound particles below which a clump counts as gone
# mass left within the radius of the highest speed of rotation after so many orbits in two runs of Errani & Navarro 2021 with 10 million particles
# (printed in their figure 2), on a round orbit and on one that leads five times as far out as in. Around both clumps one turn at that radius takes
# 0.88 times as long as a round orbit at the nearest distance
ORBITS, SLOW = (1, 2, 5, 10, 20), 0.88
PRINTED = {1: (0.16, 0.07, 0.02, 0.01, 0.005), 5: (0.46, 0.30, 0.14, 0.06, 0.03)}


# -- a clump in balance -----------------------------------------------------------------------------------------------
@lru_cache
def profile(cut=CUT):
    """Radii in core radii, and there the density, the mass within and the depth of the potential, with 4 pi times the density of the core
    times its radius cubed as the unit of mass."""
    x = np.geomspace(1e-5, 20.0 * cut, 6000)
    density, each = np.exp(-x / cut) / (x * (1.0 + x) ** 2), math.log(x[1] / x[0])
    shells = lambda y: 0.5 * (y[1:] + y[:-1]) * each
    mass = 0.5 * x[0] ** 2 + np.concatenate([[0.0], np.cumsum(shells(density * x ** 3))])
    return x, density, mass, mass / x + np.concatenate([np.cumsum(shells(density * x ** 2)[::-1])[::-1], [0.0]])


@lru_cache
def _speeds(cut=CUT, steps=400):
    """Speeds over that of escape at which particles move, if they move alike in all directions: (log of the depth in the potential, table with a
    row for each depth, in which the share of slower particles rises evenly from 0 to 1). From the number of particles at each energy (Eddington 1916)"""
    _, density, _, deep = profile(cut)
    energy = np.geomspace(deep[-2], deep[0] * (1.0 - 1e-9), 1500)
    first = np.gradient(np.exp(np.interp(np.log(energy), np.log(deep[::-1]), np.log(density[::-1]))), energy)
    second, t = np.gradient(first, energy), np.linspace(0.0, 1.0, steps)
    many = np.array([np.trapezoid(np.interp(e * (1.0 - t * t), energy, second, left=0.0), t) * math.sqrt(e) for e in energy[5:]])
    many = np.log(np.maximum(many, 1e-300))
    depth, u, table = np.geomspace(energy[5], energy[-1], steps), np.linspace(0.0, 1.0, 1001), np.empty((steps, 513))
    for row, d in zip(table, depth):
        with np.errstate(divide="ignore"):
            slower = np.cumsum(u * u * np.exp(np.interp(np.log(d * (1.0 - u * u)), np.log(energy[5:]), many)))
        row[:] = np.interp(np.linspace(0.0, slower[-1], 513), slower, u)
    return np.log(depth), table


def clump(n, seed=1, cut=CUT, many=MANY):
    """(places in core radii, speeds, masses) of about n particles out of `many` with equal masses. The most tightly bound ones are all there, of the
    others fewer and fewer, which weigh more instead. Unit of speed: root of G times the unit of mass over the core radius"""
    x, _, mass, deep = profile(cut)
    depth, table = _speeds(cut)
    rng = np.random.default_rng(seed)
    r = np.interp((np.arange(many) + rng.random(many)) / many * mass[-1], mass, x)
    d = np.interp(r, x, deep)
    i, j = ((np.log(d) - depth[0]) / (depth[1] - depth[0])).clip(0.0, len(depth) - 1.001), rng.random(many) * (table.shape[1] - 1)
    a, b = i.astype(int), j.astype(int)
    i, j = i - a, j - b
    u = (1.0 - i) * ((1.0 - j) * table[a, b] + j * table[a, b + 1]) + i * ((1.0 - j) * table[a + 1, b] + j * table[a + 1, b + 1])
    keep, weight = np.arange(many), np.ones(many)
    if n < many:
        rank = np.empty(many)                                                          # 0 for the most tightly bound one, 1 for the last
        rank[np.argsort(-d * (1.0 - u * u))] = (np.arange(many) + 0.5) / many
        root = 1.0 - math.sqrt(1.0 - n / many)                                         # of the rank down to which all stay: then n are left in the mean
        chance = np.minimum(1.0, root / np.sqrt(rank))
        keep = np.flatnonzero(rng.random(many) < chance)
        weight = 1.0 / chance[keep]

    def ways():
        q = rng.standard_normal((3, len(keep)))
        return q / np.sqrt((q ** 2).sum(axis=0))
    return r[keep] * ways(), (u * np.sqrt(2.0 * d))[keep] * ways(), weight / weight.sum() * mass[-1]


def weight(wide, high, cut=CUT):
    """All mass [suns] of a clump before its way, from the radius and height of its highest speed of rotation."""
    x, _, mass, _ = profile(cut)
    i = int(np.argmax(mass / x))
    return high ** 2 * wide / ms.G * mass[-1] / mass[i]


def held(d, v, m, tries=30):
    """(whether each particle is bound to those that are, how tightly). d : distances from the middle, softened. v : squares of the speeds"""
    ok, o = np.ones(len(d), bool), np.argsort(d)
    for _ in range(tries):
        w = np.where(ok, m, 0.0)[o]
        deep = np.empty(len(d))
        deep[o] = ms.G * ((np.cumsum(w) - 0.5 * w) / d[o] + np.cumsum((w / d[o])[::-1])[::-1] - 0.5 * w / d[o])
        new = 0.5 * v < deep
        if np.array_equal(new, ok):
            break
        ok = new
    return ok, deep - 0.5 * v


def top(d, m, least=20, near=0.4):
    """Radius and height of the highest speed of rotation, and the mass within. The speed changes little around there, so the radius is that of the
    summit of a parabola through its square at the distances up to exp(near) times nearer or farther."""
    o = np.argsort(d)
    d, mass = d[o], np.cumsum(m[o])
    k = least + int(np.argmax((mass / d)[least:]))
    at = np.log(d / d[k])
    w = np.abs(at) < near
    bend, slope, _ = np.polyfit(at[w], (mass / d)[w], 2)
    r = d[k] * math.exp(min(near, max(-near, -0.5 * slope / bend))) if bend < 0.0 else d[k]
    inside = float(np.interp(r, d, mass))
    return r, math.sqrt(ms.G * inside / r), inside


# -- what pulls on it --------------------------------------------------------------------------------------------------
def _round(x, r, m):
    """Pull at the places x of the mass whose log is m within the radii whose log is r, taken as round. Further in the mass falls as between the first two."""
    square = (x ** 2).sum(axis=0)
    at = 0.5 * np.log(square)
    within = np.exp(np.where(at < r[0], m[0] + (m[1] - m[0]) / (r[1] - r[0]) * (at - r[0]), np.interp(at, r, m)))
    return -x * (ms.G * within / (square * np.sqrt(square)))


def around(radii, mass, galaxy=None):
    """Function of places (3, n) [kpc] from the middle of a halo and of the time before today: the pull [(km/s)^2 / kpc] of the mass within the radii and
    of the galaxy, both as they are today."""
    r, m = np.log(radii), np.log(np.maximum(mass, 1e-9))
    return lambda x, ago=0.0: _round(x, r, m) + (galaxy.pull(x) if galaxy else 0.0)


def growing(ago, a, radii, masses, galaxy):
    """The same while both grow. ago : dates, the first one first [billion years before today]. a : the scale factors then. masses : the mass within the
    radii at each date. Before the first date the pull is that of the first one"""
    ago, a = np.array(ago, float), np.array(a, float)
    r, m = np.log(radii), np.log(np.maximum(masses, 1e-9))

    def pull(x, when=0.0):
        i = min(max(int((ago > when).sum()) - 1, 0), len(ago) - 2)
        w = min(1.0, max(0.0, (ago[i] - when) / (ago[i] - ago[i + 1])))
        return _round(x, r, (1.0 - w) * m[i] + w * m[i + 1]) + galaxy.pull(x, (1.0 - w) * a[i] + w * a[i + 1])
    return pull


def back(place, speed, pull, years, shortest, fine=500):
    """(place, speed, nearest distance since) of something some billion years ago, from its place and speed today. shortest : time of a round orbit at the
    nearest distance [kpc / (km/s)], which is split into `fine` steps"""
    steps = math.ceil(years / GYR * fine / shortest)
    x, v, step, low = np.array(place, float)[:, None], -np.array(speed, float)[:, None], years / GYR / steps, math.inf
    a = pull(x, 0.0)
    for s in range(1, steps + 1):
        v += 0.5 * step * a
        x += step * v
        a = pull(x, years * s / steps)
        v += 0.5 * step * a
        low = min(low, math.sqrt(float((x ** 2).sum())))
    return x[:, 0], -v[:, 0], low


# -- its way ---------------------------------------------------------------------------------------------------------
def follow(wide, high, place, speed, pull, years, *, shortest=math.inf, at=None, n=60000, many=MANY, fine=200, seed=1, cut=CUT, rest=25):
    """What is left of a clump on its orbit.

    wide, high : radius and height of its highest speed of rotation. place, speed : where its orbit begins. pull : as from `around` or `growing`.
    years : how long, until today. at : times since then at which it is looked at, or only at the end. shortest : time of a round orbit at the nearest
    distance [kpc / (km/s)]. That, or the time around the clump at its highest speed if it is shorter, is split into `fine` steps. rest : steps after
    which those that have left are found
    Returns for each time dict(years, bound, wide, high, core, inside, far): all bound mass, radius and height of the highest speed and the mass
    within that radius, over those before, how many particles that is, and the distance from the middle of the halo"""
    x, _, mass, _ = profile(cut)
    i = int(np.argmax(mass / x))
    size, unit, soft = wide / x[i], high ** 2 * wide / ms.G / mass[i], 0.01 * wide
    x, v, m = clump(n, seed, cut, many)
    x, v, m = x * size, v * math.sqrt(ms.G * unit / size), m * unit
    away = lambda x: np.sqrt((x ** 2).sum(axis=0) + soft ** 2)
    ok, tight = held(away(x), (v ** 2).sum(axis=0), m)
    first = (unit * mass[-1], wide, high, unit * mass[i])
    centre = np.array(place, float)
    x, v = x + centre[:, None], v + np.array(speed, float)[:, None]
    steps = math.ceil(years / GYR * fine / min(shortest, 2.0 * math.pi * wide / high))
    step, core = years / GYR / steps, np.argsort(-tight)[:max(LEAST, n // 50)]
    marks = [steps] if at is None else [min(steps, max(1, round(q / years * steps))) for q in at]
    shells, low, high_ = 600, 2.0 * math.log(1e-3 * wide), 2.0 * math.log(300.0 * wide)

    def force(x, centre, ago):
        d = x - centre[:, None]
        square = (d ** 2).sum(axis=0)
        # the mass closer to the middle than each particle, from shells in equal steps of the log of the distance
        b = ((np.log(square + 1e-30) - low) * (shells / (high_ - low))).clip(0.0, shells - 1e-3)
        k = b.astype(np.int64)
        shell = np.bincount(k, m, shells)
        mass = np.concatenate([[0.0], np.cumsum(shell)])[k] + (b - k) * shell[k]
        mass[k == 0] = 0.0
        square += soft ** 2
        own = d * (ms.G * mass / (square * np.sqrt(square)))
        weight = np.where(ok, m, 0.0)
        own -= np.outer(own @ weight / weight.sum(), ok)                               # a clump does not pull itself along
        return pull(x, ago) - own

    a, out = force(x, centre, years), []
    for s in range(1, steps + 1):
        v += 0.5 * step * a
        x += step * v
        centre = np.median(x[:, core], axis=1)
        a = force(x, centre, years - s * step * GYR)
        v += 0.5 * step * a
        if s % rest and s not in marks:
            continue
        d = x - centre[:, None]
        ok, tight = held(away(d), ((v - np.median(v[:, core], axis=1)[:, None]) ** 2).sum(axis=0), m)
        d, far = np.sqrt((d ** 2).sum(axis=0)), float(np.linalg.norm(centre))
        if ok.sum() < LEAST:
            out += [dict(years=q * step * GYR, bound=0.0, wide=0.0, high=0.0, core=0.0, inside=0, far=far) for q in marks if q >= s]
            break
        if s in marks:
            now = (m[ok].sum(), *top(d[ok], m[ok]))
            share = [float(p / q) for p, q in zip(now, first)]
            out.append(dict(years=s * step * GYR, bound=share[0], wide=share[1], high=share[2], core=share[3], inside=int((d[ok] <= now[1]).sum()), far=far))
        # those that have left for good no longer matter
        stay = ok | (d < 4.0 * np.percentile(d[ok], 90))
        if stay.mean() < 0.95:
            x, v, a, m, ok, tight = x[:, stay], v[:, stay], a[:, stay], m[stay], ok[stay], tight[stay]
        core = np.argsort(-np.where(ok, tight, -np.inf))[:max(LEAST, int(ok.sum()) // 50)]
    return out


def paper(ratio, slow=SLOW, orbits=ORBITS, turning=220.0, near=20.0, high=20.0, **options):
    """Mass left within the radius of the highest speed after some orbits around a round halo where every round orbit turns at 220 km/s, as in the runs of
    Errani & Navarro 2021. ratio : farthest over nearest distance. slow : time around the clump at that radius over that of a round orbit at the nearest
    distance. near, high : that distance [kpc] and the highest speed of the clump [km/s]. Neither matters as long as the clump is small beside its orbit"""
    def pull(x, ago=0.0):
        return -turning ** 2 * x / (x ** 2).sum(axis=0)
    once, far = 2.0 * math.pi * near / turning, ratio * near
    across, each = turning, once
    if ratio > 1:
        across = turning * math.sqrt(2.0 * math.log(ratio) / (ratio ** 2 - 1.0))
        t = (np.arange(2000) + 0.5) / 2000 * 0.5 * math.pi
        r = near + (far - near) * np.sin(t) ** 2
        along = np.sqrt(2.0 * turning ** 2 * np.log(far / r) + across ** 2 * (1.0 - (far / r) ** 2))
        each = 2.0 * ((far - near) * np.sin(2.0 * t) / along).mean() * 0.5 * math.pi
    at = [n * each * GYR for n in orbits]
    return [q["core"] for q in follow(slow * once * high / (2.0 * math.pi), high, [far, 0.0, 0.0], [0.0, across, 0.0], pull, at[-1], shortest=once, at=at, **options)]
