"""One halo of the box of today.py, run again in much finer detail, and measured.

  Box        particles and halos of the box today, from the store of today_check.py
  choice     its halos of the Milky Way's mass that stand alone and had most of it early
  nest       a start with light particles where the matter of a halo comes from (zoom.py)
  begin      its particles
  follow     the march to today with the gravity of tree.py, one file for each epoch
  Run        such a run, or one of RAMSES with the same start
  ancestors  the halo at every epoch: its place, its mass and the groups that join it
  Halo       its profile, its shape and the small clumps in it
  families   every clump at every epoch, and lives: what each one went through
  shared     which clumps two runs of one halo have in common
  carried    how far two runs with one start have moved the matter of the rest of the box
  pictures   maps of any part of the box at any epoch

Masses are in suns. Places and sizes are in comoving Mpc unless a name says kpc.
"""
import json
import math
from pathlib import Path
import time

import numpy as np

from . import clumps as cl
from . import halos as ha
from . import milky_way_sky as ms
from . import today as td
from . import today_check as tc
from . import tree
from . import zoom as zo

# halos that are tried: suns in the box; nothing with more than half the mass within 3 Mpc, nothing above
# 1e13 suns within 6 Mpc; at least SHOWN particles since z = 0.6; mass within 200 times the mean density close to that
# of the group of friends, and no sudden growth
PICK = dict(mass=(1.03e12, 1.20e12), alone=3.0, half=0.5, away=6.0, heavy=1e13, since=0.6, round=0.1, jump=1.25,
            middle=1.11e12, tried=4)
SHARE = 60.0                                 # cells of a lattice in which one softening of its particles fits
NAME = "n256_m512_s0.02_z19_r42"             # of the box in the store of today_check.py
FRIENDS = 32                                 # smallest group that is searched for clumps
CORE = 40                                    # most bound particles by which a clump is found again


def near(d, length=td.LENGTH):
    return d - length * np.round(d / length)


def hubble(bg, a):
    """Expansion for matter and a cosmological constant alone [km/s/Mpc]."""
    om = bg.Omega_b + bg.Omega_cdm
    return bg.params.H0 * np.sqrt(om / a ** 3 + 1.0 - om)


def age(bg, a):
    """Time since the Big Bang in such a universe [billion years]."""
    om = bg.Omega_b + bg.Omega_cdm
    return 977.792 / bg.params.H0 * 2.0 / (3.0 * math.sqrt(1.0 - om)) * np.arcsinh(np.sqrt((1.0 - om) / om * np.asarray(a) ** 3))


# -- the choice --------------------------------------------------------------------------------------
class Box:
    def __init__(self, store, bg, lib):
        self.bg, self.lib = bg, lib
        with np.load(Path(store) / "particles.npz") as f:
            self.x = f["x"]
        with np.load(Path(store) / f"{NAME}.npz") as f:
            self.z = f["z"].astype(float)
            self.lists = [{k: f[f"{k}_{i}"] for k in ("n", "centre", "v", "mean", "critical")} for i in range(len(self.z))]
        self.mass = tc.density_of(bg) * td.LENGTH ** 3 / self.x.shape[1]

    def suns(self, n):
        return tc.corrected(np.asarray(n, float)) * self.mass

    def members(self, centre, radius):
        """Particles around a place today."""
        return np.flatnonzero(sum(near(self.x[d].astype(float) - centre[d]) ** 2 for d in range(3)) < radius ** 2)

    def around(self, place, radii):
        """Mass within the radii [kpc] of the densest part near a place today [suns]."""
        who = self.members(place, 2e-3 * max(radii))
        d = near(self.x[:, who].astype(float) - np.asarray(place, float)[:, None])
        d -= heart(d, np.zeros(3), 1.0, least=30)[:, None]
        return np.searchsorted(np.sort(1e3 * np.sqrt((d ** 2).sum(axis=0))), radii) * self.mass

    def back(self, number):
        """Mass of a halo of today at the epochs before, as long as it is in the lists."""
        from immortalis.particles import _integral
        a, h0, out = 1.0 / (1.0 + self.z), self.bg.params.H0, []
        last = self.lists[-1]
        at, v = last["centre"][:, number].astype(float), last["v"][:, number].astype(float)
        for i in range(len(a) - 2, -1, -1):
            q = self.lists[i]
            if not len(q["n"]):
                break
            want = at - v * a[i + 1] / h0 * _integral(self.bg, a[i], a[i + 1], 3)
            d = np.sqrt((near(q["centre"] - want[:, None]) ** 2).sum(axis=0))
            who = np.flatnonzero(d < 0.6)
            if not len(who):
                break
            j = who[np.argmax(np.log(self.suns(q["n"][who])) - (d[who] / 0.3) ** 2)]
            at, v = q["centre"][:, j].astype(float), q["v"][:, j].astype(float)
            out.append((float(self.z[i]), float(self.suns(q["n"][j]))))
        return out


def choice(box, pick=PICK):
    """The halos that are worth a try, the nearest to pick["middle"] first, and how many each
    condition leaves."""
    from scipy.spatial import cKDTree
    L, last = td.LENGTH, box.lists[-1]
    m, c = box.suns(last["n"]), last["centre"].astype(float) % L
    every = ha.Halos(box.x, L, lib=box.lib)
    mass, place = box.suns(every.n), every.centre % L
    tree_ = cKDTree(place.T, boxsize=L)
    some = np.flatnonzero((m > pick["mass"][0]) & (m < pick["mass"][1]))
    alone = []
    for i in some:
        who = np.array(tree_.query_ball_point(c[:, i], pick["away"]))
        d = np.sqrt((near(place[:, who] - c[:, i:i + 1]) ** 2).sum(axis=0))
        d[np.argmin(d + 10.0 * (np.abs(mass[who] / m[i] - 1.0) > 0.1))] = np.inf             # the halo itself
        if not np.any((mass[who] > pick["half"] * m[i]) & (d < pick["alone"])) and not np.any(mass[who] > pick["heavy"]):
            alone.append(int(i))
    early, calm = [], []
    for i in alone:
        line = [(0.0, float(m[i]))] + box.back(i)
        since = [q for q in line if q[0] <= pick["since"] + 1e-6]
        if len(since) < np.sum(box.z <= pick["since"] + 1e-6):
            continue
        early.append(i)
        jump = max(a / b for (_, a), (_, b) in zip(line, line[1:]))
        ratio = last["mean"][1][i] * box.mass / m[i]
        if abs(ratio - 1.0) < pick["round"] and jump < pick["jump"]:
            calm.append(dict(halo=i, mass=float(m[i]), place=[float(v) for v in c[:, i]], listed_since=line[-1][0], jump=float(jump),
                             ratio=float(ratio)))
    calm.sort(key=lambda q: abs(math.log(q["mass"] / pick["middle"])))
    return dict(of_the_mass=len(some), alone=len(alone), early=len(early), calm=len(calm)), calm[:pick["tried"]]


# -- the runs ----------------------------------------------------------------------------------------
def scenery(box, place, half, deep):
    """Cells of the lattice of the box from which a block around `place` is filled: where its matter
    of today began, and the block itself. half, deep : half its width and half its depth [Mpc]"""
    size = (half, half, deep)
    there = np.all([np.abs(near(box.x[d].astype(float) - place[d])) < size[d] for d in range(3)], axis=0)
    middle = (np.arange(2 ** zo.BOX) + 0.5) * td.LENGTH / 2 ** zo.BOX
    still = np.array(np.meshgrid(*[np.flatnonzero(np.abs(near(middle - place[d])) < size[d]) for d in range(3)], indexing="ij")).reshape(3, -1)
    return zo.filled(np.unique(np.concatenate([zo.origin_cells(np.flatnonzero(there)), still], axis=1), axis=1), zo.BOX)


def finer(cells, by):
    """The cells of a lattice `by` steps finer that fill the given ones."""
    n = 2 ** by
    inside = np.array(np.meshgrid(*[np.arange(n)] * 3, indexing="ij")).reshape(3, 1, -1)
    return (np.asarray(cells)[:, :, None] * n + inside).reshape(3, -1)


def nest(cells, own, high, low, table, first=None, later=None, z=zo.START, most=256, also=None):
    """(layers, scale factor, function of a lattice) of a start: what zoom.particles and the nested
    start for RAMSES need. first, later : sheets of the box from an earlier call of zoom.waves and
    zoom.second. most : waves of second order are worked out in cubes that the finest lattice
    divides into at most this many cells along a side, if the region fits. also : as in zoom.Layers"""
    from immortalis.cosmology import Background
    bg = Background()
    layers, a = zo.Layers(cells, own, high, low=low, also=also), 1.0 / (1.0 + z)
    one = zo.waves(table, high, least=(1.0 if also else 1.4) * layers.extent(), box=first)
    sides = [td.LENGTH]
    for l, band in enumerate(one[1:], zo.BOX + 1):
        side = band.side
        while l in (also or {}) and side < 1.1 * layers.extent(l):
            side *= 2.0
        while 2 ** l * side / td.LENGTH > most and 0.5 * side > 1.2 * layers.extent():
            side *= 0.5
        sides.append(side)
    two = zo.second(one, layers.centre(), sides, box=later)
    pace = zo.Growth(bg.Omega_b + bg.Omega_cdm)
    return layers, a, lambda l: zo.start(one, two, l, layers.points(l), a, pace)


def begin(layers, a, block):
    """Particles of a start, as arrays for a file."""
    x, u, kind = zo.particles(layers, block)
    corner, _ = layers.frame[layers.high]
    origin = np.array(np.nonzero(layers.begin(layers.high))) + corner[:, None] + layers.shift[:, None] * 2 ** (layers.high - layers.low)
    return dict(x=x, u=u, kind=kind, origin=(origin % 2 ** layers.high).astype(np.int32), shift=np.array(layers.shift),
                low=np.array(layers.low), high=np.array(layers.high), a=np.array(a), extent=np.array(layers.extent()))


def bends(start, table, steps=(1, 2, 4, 8)):
    """How strongly the displacement of the lightest particles of a start, its .npz file, bends over so many cells,
    beside linear theory. Only waves of about two to eight times that distance take part, so this says whether the
    short waves are as strong as they should be. table : (k, power) at the start. Each row: the distance [kpc], the
    mean square of the bend over the expected one, and the waves that make the middle 68% of it [kpc]"""
    with np.load(start) as f:
        low, high, origin = int(f["low"]), int(f["high"]), f["origin"].astype(np.int64)
        x, shift = f["x"][:, f["kind"] == high - low], f["shift"]
    n = 2 ** high
    cell = td.LENGTH / n
    move = (x - (origin - shift[:, None] * 2 ** (high - low) + 0.5) * cell + 0.5 * td.LENGTH) % td.LENGTH - 0.5 * td.LENGTH
    at = (origin - origin[:, :1] + n // 2) % n
    at -= at.min(axis=1)[:, None]
    grid = np.full(at.max(axis=1) + 1, -1, np.int32)
    grid[tuple(at)] = np.arange(at.shape[1], dtype=np.int32)
    k = np.geomspace(0.05, math.sqrt(3.0) * math.pi / cell, 1000)
    ways = np.random.default_rng(1).standard_normal((3, 4000))
    ways /= np.sqrt((ways ** 2).sum(axis=0))
    there = np.stack([(np.abs(v * ways) < math.pi / cell).all(axis=0) for v in k])              # the waves that the lattice carries
    power, out = np.exp(np.interp(np.log(k), np.log(table[0]), np.log(table[1]))), []
    for step in steps:
        seen = []
        for axis in range(3):
            g = np.moveaxis(grid, axis, 0)
            a, b, c = g[:-2 * step], g[step:-step], g[2 * step:]
            ok = (a >= 0) & (b >= 0) & (c >= 0)
            seen.append(((move[:, a[ok]] - 2.0 * move[:, b[ok]] + move[:, c[ok]]) ** 2).sum(axis=0))
        part = k * power * (4.0 * (1.0 - np.cos(np.outer(k * step * cell, ways[2]))) ** 2 * there).mean(axis=1)
        within = np.cumsum(part) / part.sum()
        out.append([1e3 * step * cell, float(np.concatenate(seen).mean() / (np.trapezoid(part, np.log(k)) / (2.0 * math.pi ** 2))),
                    *(1e3 * 2.0 * math.pi / k[np.searchsorted(within, v)] for v in (0.84, 0.16))])
    return out


def follow(folder, epochs, bg, lib, *, share=SHARE, step=td.STEP, threads=4, say=None, **options):
    """March a start, folder / start.npz, to today. Each epoch becomes folder / NNN.npz. A run that was
    stopped goes on from the last one."""
    folder = Path(folder)
    with np.load(folder / "start.npz") as f:
        s = {k: f[k] for k in f.files}
    low, high = int(s["low"]), int(s["high"])
    levels = np.arange(low, high + 1).astype(float)
    a = [float(s["a"]), *(float(v) for v in epochs)]
    done = sorted(int(p.stem) for p in folder.glob("[0-9][0-9][0-9].npz"))
    log = folder / "log.json"
    rows = json.loads(log.read_text(encoding="utf8")) if log.exists() else []
    first = 0
    if done and (folder / "state.npz").exists():
        with np.load(folder / "state.npz") as f:
            first, s["x"], s["u"] = int(f["number"]), f["x"], f["u"]
        rows = rows[:first + 1]
    elif done:
        raise ValueError(f"{folder} has epochs but no state to go on from")
    td.WORKERS = threads
    w = tree.World(lib, s["x"], s["u"], s["kind"], 0.125 ** levels, td.LENGTH / 2.0 ** levels / share,
                   bg.Omega_b + bg.Omega_cdm, threads=threads, **options)
    begun, number = time.time(), [first]
    earlier = rows[-1] if rows else {}                                # what the march had taken where it was stopped

    def look(now, w):
        i = number[0]
        number[0] += 1
        if i == first and first:
            return
        x, u = w.state()
        np.savez(folder / f"{i:03d}.npz", a=now, x=x.astype(np.float32), u=u.astype(np.float32))
        np.savez(folder / "state.new.npz", number=i, x=x, u=u)
        (folder / "state.new.npz").replace(folder / "state.npz")
        before = rows[-1]["total"] if rows else 0.0
        rows.append(dict(a=now, seconds=round(time.time() - begun, 1), total=round(before + time.time() - look.last, 1),
                         **{k: v + earlier.get(k, 0) for k, v in w.effort().items()}))
        look.last = time.time()
        log.write_text(json.dumps(rows), encoding="utf8", newline="\n")
        if say:
            say(f"a {now:.4f}, {rows[-1]['total']:.0f} s, {rows[-1]['steps']} steps")
    look.last = begun
    w.march(a[first:], step, look)
    (folder / "state.npz").unlink()
    (folder / "done.json").write_text(json.dumps(dict(options=options, share=share, step=step, threads=threads, seconds=rows[-1]["total"])),
                                      encoding="utf8", newline="\n")
    return rows


class Run:
    """A finished run of follow()."""

    def __init__(self, folder, bg):
        self.folder, self.bg = Path(folder), bg
        with np.load(self.folder / "start.npz") as f:
            self.low, self.high, self.kind = int(f["low"]), int(f["high"]), f["kind"]
            self.shift, self.origin = f["shift"], f["origin"]
        self.files = sorted(self.folder.glob("[0-9][0-9][0-9].npz"))
        about = self.folder / "done.json"
        self.share = json.loads(about.read_text(encoding="utf8"))["share"] if about.exists() else SHARE
        self._common()
        self.a = []
        for p in self.files:
            with np.load(p) as f:
                self.a.append(float(f["a"]))

    def _common(self):
        self.all = tc.density_of(self.bg) * td.LENGTH ** 3
        self.particle = self.all * 0.125 ** self.high
        self.spacing = td.LENGTH / 2 ** self.high
        self.soft = self.spacing / self.share
        self.fine = np.flatnonzero(self.kind == self.high - self.low)
        self.mass = self.all * 0.125 ** (float(self.low) + self.kind)

    def load(self, i, fine=False):
        """(x, v) at epoch i, x in the moved box and v in km/s against the expansion."""
        with np.load(self.files[i]) as f:
            x, u = f["x"], f["u"]
        if fine:
            x, u = x[:, self.fine], u[:, self.fine]
        return x.astype(float), u.astype(float) * (self.bg.params.H0 / self.a[i])

    def moved(self, place):
        """A place of the box of today.py in the box of this run."""
        return (np.asarray(place, float) - self.shift * td.LENGTH / 2 ** self.low) % td.LENGTH


class Ramses(Run):
    """The same from the outputs of RAMSES. Its particles are in an order of their own."""

    def __init__(self, folder, bg):
        from .ramses import zoom as rz
        self.folder, self.bg, self.read = Path(folder), bg, rz
        about = json.loads((self.folder / "layers.json").read_text(encoding="utf8"))
        self.low, self.high, self.shift, self.share = about["low"], about["high"], np.array(about["shift"]), SHARE
        self.files = sorted(p for p in self.folder.glob("output_*"))
        self.a = [rz.header(p)["aexp"] for p in self.files]
        *_, number, level = rz.output(self.files[0], finest=False)
        self.order = np.argsort(number)
        self.kind = (level[self.order] - self.low).astype(np.uint8)
        self._common()

    def load(self, i, fine=False):
        _, x, u, number, _ = self.read.output(self.files[i], finest=False)
        order = np.argsort(number)
        if fine:
            order = order[self.fine]
        return x[:, order], u[:, order] * (self.bg.params.H0 / self.a[i])


# -- the halo through time ------------------------------------------------------------------------------
def heart(p, place, radius, least=60):
    """Densest part near a place, from spheres that shrink."""
    place = np.array(place, float)
    while True:
        d = p - place[:, None]
        inside = (d ** 2).sum(axis=0) < radius * radius
        if inside.sum() < least:
            return place
        place = place + d[:, inside].mean(axis=1)
        radius *= 0.9


def sphere(d, mass, over):
    """(mass, radius, particles) of the sphere with the mean density `over`. d : distances in order,
    mass : that within each"""
    dense = mass / (4.0 / 3.0 * math.pi * np.maximum(d, 1e-9) ** 3)
    k = np.flatnonzero((dense < over) & (np.arange(len(d)) >= 30))
    k = k[0] - 1 if len(k) else len(d) - 1
    return float(mass[k]), float((mass[k] / (4.0 / 3.0 * math.pi * over)) ** (1.0 / 3.0)), int(k + 1)


def spheres(run, a, d, mass):
    """Mass and comoving radius within 200 times the critical and the mean density."""
    om = run.bg.Omega_b + run.bg.Omega_cdm
    mean = tc.density_of(run.bg)
    critical = mean * (1.0 + (1.0 - om) / om * a ** 3)
    return {name: sphere(d, mass, 200.0 * v) for name, v in (("critical", critical), ("mean", mean))}


def ancestors(run, place, halos, least=100, partner=0.02):
    """The halo that is near `place` today, back through the epochs. Each row: where it is, its mass, and
    the groups of more than `partner` of its mass that are part of it at the next epoch."""
    out, inside = [], None
    for i in range(len(run.a) - 1, 0, -1):
        a = run.a[i]
        x, _ = run.load(i)
        p = x[:, run.fine]
        g = cl.friends(p, ha.LINK * run.spacing, halos)
        size = np.bincount(g)
        if inside is None:
            best = [k for k in range(min(30, len(size))) if np.linalg.norm(p[:, g == k].mean(axis=1) - place) < 0.6]
            if not best:
                raise ValueError("no halo at the place")
            k = best[0]
        else:
            share = np.bincount(g[inside], minlength=len(size))
            k = int(np.argmax(share))
        if size[k] < least:
            break
        who = np.flatnonzero(g == k)
        middle = p[:, who].mean(axis=1)
        reach = math.sqrt(float(((p[:, who] - middle[:, None]) ** 2).sum(axis=0).max()))
        centre = heart(p[:, who], middle, reach, max(30, size[k] // 200))
        d = np.sqrt(((x - centre[:, None]) ** 2).sum(axis=0))
        order = np.argsort(d)
        s = spheres(run, a, d[order], np.cumsum(run.mass[order]))
        heavy = run.kind[order] < run.high - run.low
        row = dict(a=a, z=1.0 / a - 1.0, age=float(age(run.bg, a)), centre=[float(v) for v in centre], friends=float(size[k] * run.particle),
                   critical=s["critical"][0], radius_kpc=1e3 * a * s["critical"][1], mean=s["mean"][0], radius_mean=s["mean"][1],
                   clean=float(d[order][heavy][0]) if heavy.any() else math.inf,
                   offset=float(np.linalg.norm(middle - centre) / s["mean"][1]))
        if inside is not None:
            row["partners"] = [dict(share=float(size[j] / size[k]), distance_kpc=float(1e3 * a * np.linalg.norm(p[:, g == j].mean(axis=1) - centre)))
                               for j in np.argsort(-share)[:12] if j != k and size[j] > max(20, partner * size[k]) and share[j] > 0.3 * size[j]]
        out.append(row)
        inside = np.flatnonzero(((p - centre[:, None]) ** 2).sum(axis=0) < s["mean"][1] ** 2) if s["mean"][2] >= 50 else who
    return out[::-1]


def half_time(rows):
    """Age at which the main ancestor first had half of the mass of today."""
    m = np.maximum.accumulate([r["critical"] for r in rows])
    return float(np.interp(0.5 * rows[-1]["critical"], m, [r["age"] for r in rows]))


# -- the halo today ----------------------------------------------------------------------------------------
EDGES = np.geomspace(0.25, 2500.0, 81)       # kpc, twenty to a factor of ten
SPEEDS = np.geomspace(4.0, 400.0, 81)        # km/s
CLUMPS = np.geomspace(1e6, 1e12, 121)        # suns


class Halo:
    """The halo of a run at one epoch.

    place : near its middle in the moved box. libs : libraries of halos.py and clumps.py
    """

    def __init__(self, run, i, place, libs, reach=1.5):
        self.run, self.i, self.a = run, i, run.a[i]
        x, v = run.load(i)
        a, self.hubble = self.a, float(hubble(run.bg, self.a))
        fine = run.fine
        centre = heart(x[:, fine], place, 0.1)
        d = np.sqrt(((x - centre[:, None]) ** 2).sum(axis=0))
        first = spheres(run, a, *self._sorted(d))
        # clumps in everything around it; the largest is the halo itself
        who = fine[d[fine] < reach * first["mean"][1]]
        mean = v[:, who].mean(axis=1)
        self.who, self.p, self.v = who, (x[:, who] - centre[:, None]) * a, v[:, who] - mean[:, None]
        self.clumps = cl.Clumps(self.p, self.v, self.hubble, run.particle, run.soft * a, libs["clumps"])
        k = self.clumps
        self.p -= k.centre[:, :1]                                         # lowest potential
        self.v -= k.v[:, :1]
        k.centre, k.v = k.centre - k.centre[:, :1], k.v - k.v[:, :1]
        self.centre = x[:, who[0]] - self.p[:, 0] / a
        d = np.sqrt(((x - self.centre[:, None]) ** 2).sum(axis=0))
        self.d, self.mass = self._sorted(d)
        s = spheres(run, a, self.d, self.mass)
        self.m200, self.r200 = s["critical"][0], 1e3 * a * s["critical"][1]
        self.m200m, self.r200m = s["mean"][0], 1e3 * a * s["mean"][1]
        self.v200 = math.sqrt(ms.G * self.m200 / self.r200)
        self.inside = s["critical"][2]                                    # particles within r200
        heavy = d[run.kind < run.high - run.low]
        self.clean = 1e3 * a * float(heavy.min()) if len(heavy) else math.inf
        om = run.bg.Omega_b + run.bg.Omega_cdm
        share = om / a ** 3 / (om / a ** 3 + 1.0 - om)
        self.critical = 3.0 * (self.hubble / 1e3) ** 2 / (8.0 * math.pi * ms.G)        # suns / kpc^3
        self.virial = self._at(ms.virial(share) * self.critical)
        self.r50 = self._at(50.0 * self.critical)

    def _sorted(self, d):
        order = np.argsort(d)
        return d[order], np.cumsum(self.run.mass[order])

    def _at(self, over):
        """(mass, radius in kpc) of the sphere with a mean density `over` [suns / kpc^3]."""
        m, r, _ = sphere(1e3 * self.a * self.d, self.mass, over)
        return m, r

    def within(self, r):
        """Mass within radii [kpc]."""
        return np.interp(r, 1e3 * self.a * self.d, self.mass)

    def certain(self, level):
        """Radius [kpc] from which on the number of particles is enough."""
        r = np.geomspace(0.05, self.r200, 400)
        m = self.within(r)
        k = ms.certain(m / self.run.particle, m / (4.0 / 3.0 * math.pi * r ** 3) / self.critical)
        low = np.flatnonzero(k < level)
        return float(r[low[-1] + 1]) if len(low) and low[-1] + 1 < len(r) else float(r[0])

    def profile(self, edges=EDGES):
        """Mass within the edges, and in the shells between them the density and the speeds along and
        across the radius."""
        r = 1e3 * np.sqrt((self.p ** 2).sum(axis=0))
        out = 1e3 * self.p / np.maximum(r, 1e-9)
        flow = (self.v * out).sum(axis=0) + self.hubble * 1e-3 * r
        across = (self.v ** 2).sum(axis=0) - (self.v * out).sum(axis=0) ** 2
        n = np.histogram(r, edges)[0]
        some = np.maximum(n, 1)
        mean = np.histogram(r, edges, weights=flow)[0] / some
        square = np.histogram(r, edges, weights=flow ** 2)[0] / some
        m = self.within(edges)
        return dict(edges=edges, mass=m, count=n, dense=np.diff(m) / (4.0 / 3.0 * math.pi * np.diff(edges ** 3)),
                    flow=mean, along=np.sqrt(np.maximum(square - mean ** 2, 0.0)), across=np.sqrt(np.histogram(r, edges, weights=across)[0] / some / 2.0))

    def fits(self, bins=32):
        """Concentrations from the nearest profiles of Navarro, Frenk and White and of Einasto."""
        low = max(self.certain(7.0), 0.01 * self.r200)
        e = np.geomspace(low, self.r200, bins + 1)
        m = self.within(e)
        r, rho = np.sqrt(e[1:] * e[:-1]), np.diff(m) / (4.0 / 3.0 * math.pi * np.diff(e ** 3))
        keep = rho > 0
        (dense, core), off = ms.fitted(r[keep], rho[keep])
        (dense2, core2, bend), off2 = ms.fitted(r[keep], rho[keep], free=True)
        return dict(from_kpc=low, nfw=self.r200 / core, nfw_spread=off, einasto=self.r200 / core2, bend=bend, einasto_spread=off2)

    def top(self):
        """Highest speed of rotation and its radius [kpc]."""
        r = np.geomspace(1.0, self.r200, 2000)
        v = np.sqrt(ms.G * self.within(r) / r)
        k = int(np.argmax(v))
        return float(v[k]), float(r[k])

    def shape(self, radius=None, rounds=60):
        """Axes of the matter within a radius over the longest one, from its second moments."""
        radius = (radius or self.r200) * 1e-3
        turn, axes = np.eye(3), np.ones(3)
        who = (self.p ** 2).sum(axis=0) < (2.0 * radius) ** 2
        p = self.p[:, who]
        for _ in range(rounds):
            q = turn.T @ p
            e2 = ((q / axes[:, None]) ** 2).sum(axis=0)
            keep = (e2 < radius ** 2) & (e2 > 0)
            t = (p[:, keep] / e2[keep]) @ p[:, keep].T
            w, turn = np.linalg.eigh(t)
            new = np.sqrt(w / w[-1])
            done = np.max(np.abs(new - axes)) < 1e-4
            axes = new
            if done:
                break
        return [float(axes[1]), float(axes[0])]

    def small(self, within=None):
        """Clumps within a radius [kpc] without the halo itself: members, mass, distance, highest speed."""
        k = self.clumps
        r = 1e3 * np.sqrt((k.centre ** 2).sum(axis=0))
        who = np.flatnonzero(r < (within or self.r200))
        who = who[who != 0]
        return dict(who=who, n=k.n[who], mass=k.n[who] * self.run.particle, r=r[who], top=k.top[who], at=1e3 * k.at[who])


# -- every clump at every epoch -----------------------------------------------------------------------------
def catalogue(run, i, libs, least=FRIENDS):
    """All clumps in the light particles at an epoch: arrays over the clumps, the clump of each
    particle, and the CORE most bound particles of each clump."""
    x, v = run.load(i, fine=True)
    a, H = run.a[i], float(hubble(run.bg, run.a[i]))
    g = cl.friends(x, ha.LINK * run.spacing, libs["halos"])
    size = np.bincount(g)
    many = int(np.count_nonzero(size >= least))
    order, edge = np.argsort(g, kind="stable"), np.concatenate([[0], np.cumsum(size)])
    owner = np.full(x.shape[1], -1, np.int32)
    parts = {k: [] for k in ("n", "centre", "v", "top", "at", "half", "group", "first")}
    core, count = [], 0
    for j in range(many):
        who = order[edge[j]:edge[j + 1]]
        dense = min(cl.DENSE, len(who) // 2)
        c = cl.Clumps(x[:, who] * a, v[:, who], H, run.particle, run.soft * a, libs["clumps"], dense=dense, link=min(cl.LINK, dense - 1))
        if not len(c.n):
            continue
        mine = c.owner >= 0
        owner[who[mine]] = c.owner[mine] + count
        deep = np.lexsort((c.energy[mine], c.owner[mine]))
        begin_ = np.concatenate([[0], np.cumsum(c.n)[:-1]])
        for s, n in zip(begin_, c.n):
            q = np.full(CORE, -1, np.int32)
            q[:min(CORE, n)] = who[mine][deep[s:s + min(CORE, n)]]
            core.append(q)
        for k, q in (("n", c.n), ("centre", c.centre / a), ("v", c.v), ("top", c.top), ("at", c.at), ("half", c.half),
                     ("group", np.full(len(c.n), j)), ("first", np.arange(len(c.n)) == 0)):
            parts[k].append(q)
        count += len(c.n)
    out = {k: np.concatenate(q, axis=-1) if q else np.zeros(0) for k, q in parts.items()}
    return out, owner, np.array(core, np.int32).reshape(-1, CORE)


def leads(core, owner, many):
    """For each clump of an epoch the clump of another one, given by `owner`, that holds most of its
    most bound particles, or -1. The deepest particles count most."""
    weight = np.arange(1, CORE + 1) ** (-2.0 / 3.0)
    known = core >= 0
    to = np.where(known, owner[np.maximum(core, 0)], -1)
    row = np.broadcast_to(np.arange(len(core))[:, None], core.shape)
    keep = to >= 0
    key = row[keep].astype(np.int64) * max(many, 1) + to[keep]
    pair, where = np.unique(key, return_inverse=True)
    vote = np.bincount(where, weights=np.broadcast_to(weight, core.shape)[keep])
    best = np.full(len(core), -1, np.int64)
    order = np.argsort(vote, kind="stable")
    best[pair[order] // max(many, 1)] = pair[order] % max(many, 1)
    return best


def families(run, libs, epochs=None, gap=4, say=None, cores=False):
    """The clumps of all epochs. `before` (2, clumps) is the place in the list and the number of the
    clump that each one was: the one that held most of its most bound particles, if most of that
    clump's own ones are in it now. Where there is none at the epoch before, up to `gap` epochs
    back are searched, because a clump is easily overlooked near the middle of a large halo.
    `after` is the clump of the next epoch that holds the most bound particles, -1 for none.
    cores : keep the most bound particles of each clump too, as `core` (clumps, CORE)"""
    epochs = list(range(1, len(run.a))) if epochs is None else list(epochs)
    out, past = [], []
    for i in epochs:
        begun = time.time()
        now, owner, core = catalogue(run, i, libs)
        n = len(core)
        now.update(a=run.a[i], before=np.full((2, n), -1, np.int64), after=np.full(n, -1, np.int64), **({"core": core} if cores else {}))
        for back, (held, its) in enumerate(reversed(past), 1):
            was, goes = leads(core, held, len(its)), leads(its, owner, n)
            if back == 1:
                out[-1]["after"] = goes
            who = np.flatnonzero((now["before"][1] < 0) & (was >= 0))
            who = who[goes[was[who]] == who]
            now["before"][0, who], now["before"][1, who] = len(out) - back, was[who]
        past = (past + [(owner, core)])[-gap:]
        out.append(now)
        if say:
            say(f"z {1.0 / run.a[i] - 1.0:5.2f}: {n} clumps, {time.time() - begun:.1f} s")
    return out


def lives(fam, rows, particle):
    """What the clumps of every epoch went through, next to the main ancestor in rows. Adds to each epoch
      peak     largest mass so far [suns], and peaked, its epoch
      entered  epoch at which it first was within 200 times the critical density of the main ancestor, -1 before
      goes_on  whether a later clump continues it
      far      distance to the main ancestor [kpc], and main, the number of that one itself
    main is the heaviest clump within that radius that is the first one of its group, unless the row names it as `number`"""
    main = {round(r["a"], 9): r for r in rows}
    for t, now in enumerate(fam):
        n, r = len(now["n"]), main.get(round(now["a"], 9))
        peak, when, entered = now["n"] * particle, np.full(n, t), np.full(n, -1)
        e, k = now["before"]
        for s in np.unique(e[e >= 0]):
            w = np.flatnonzero(e == s)
            old, was = fam[s], k[w]
            old["goes_on"][was] = True
            higher = old["peak"][was] > peak[w]
            peak[w], when[w] = np.where(higher, old["peak"][was], peak[w]), np.where(higher, old["peaked"][was], t)
            entered[w] = old["entered"][was]
        now["main"], now["far"] = -1, np.full(n, np.inf)
        if r is not None and n:
            now["far"] = 1e3 * now["a"] * np.sqrt(((now["centre"] - np.array(r["centre"])[:, None]) ** 2).sum(axis=0))
            near_ = np.flatnonzero((now["far"] < r["radius_kpc"]) & now["first"])
            now["main"] = r["number"] if "number" in r else int(near_[np.argmax(now["n"][near_])]) if len(near_) else -1
            inside = (now["far"] < r["radius_kpc"]) & (entered < 0)
            inside[now["main"]] &= now["main"] < 0
            entered[inside] = t
        now.update(peak=peak, peaked=when, entered=entered, goes_on=np.zeros(n, bool))
    return fam


def dissolved(fam):
    """Clumps that ended in the main ancestor: largest mass [suns], the epoch of the end, and the one at
    which it came into the halo, or the end if it was gone before it was seen inside."""
    mass, when, came = [], [], []
    for t, now in enumerate(fam[:-1]):
        who = np.flatnonzero(~now["goes_on"] & (now["after"] >= 0))
        who = who[(now["after"][who] == fam[t + 1]["main"]) & (who != now["main"])]
        mass.append(now["peak"][who])
        when.append(np.full(len(who), t))
        came.append(np.where(now["entered"][who] >= 0, now["entered"][who], t))
    return np.concatenate(mass), np.concatenate(when), np.concatenate(came)


def parents(coarse, fine):
    """For each light particle of a run the one of a coarser run in whose cell it began."""
    n = 2 ** coarse.high
    cell = lambda o: (o[0].astype(np.int64) * n + o[1]) * n + o[2]
    place, want = cell(coarse.origin), cell(fine.origin >> (fine.high - coarse.high))
    order = np.argsort(place)
    parent = order[np.minimum(np.searchsorted(place, want, sorter=order), len(place) - 1)]
    if np.any(place[parent] != want):
        raise ValueError("The runs do not fill the same region")
    return parent


def shared(coarse, fine, libs):
    """Clumps of today that two runs of one halo have in common. Every particle of the finer run began in the
    cell of one of the coarser run, and a clump is the same where each of the two holds most of the other's most
    bound matter. Returns both catalogues and, for each clump of the coarser one, the number of the same clump
    in the finer one, or -1."""
    last = len(coarse.a) - 1
    (a, own_a, core_a), (b, own_b, core_b) = (catalogue(r, last, libs) for r in (coarse, fine))
    parent = parents(coarse, fine)
    child = np.empty(coarse.origin.shape[1], np.int64)
    child[parent] = np.arange(len(parent))                            # one of them
    there = leads(np.where(core_a >= 0, child[np.maximum(core_a, 0)], -1), own_b, len(core_b))
    back = leads(core_b, own_a[parent], len(core_a))
    there[(there < 0) | (back[np.maximum(there, 0)] != np.arange(len(there)))] = -1
    return a, b, there


def carried(run, other, blocks=(4, 8, 16)):
    """How far the heaviest particles have come at the last epoch of `run` over how far they have come in the run `other`
    with the same start: each by itself, and the middle of blocks of so many cells along a side. Those of both runs
    fill one lattice, and the cells in which they began tell which are the same."""
    n, L = 2 ** run.low, td.LENGTH
    begin_, end = [], []
    for r in (run, other):
        who = r.kind == 0
        begin_.append(np.ravel_multi_index(np.floor(r.load(0)[0][:, who] * n / L).astype(int) % n, (n,) * 3))
        end.append(r.load(int(np.argmin(np.abs(np.array(r.a) - run.a[-1]))))[0][:, who])
    cells, *where = np.intersect1d(*begin_, return_indices=True)
    place = np.array(np.unravel_index(cells, (n,) * 3))
    move = [near(x[:, i] - (place + 0.5) * L / n) for x, i in zip(end, where)]
    over = lambda a, b: float((a * b).sum() / (b * b).sum())
    out = [over(*move)]
    for b in blocks:
        number = np.ravel_multi_index(tuple(place // b), (n // b,) * 3)
        full = np.bincount(number, minlength=(n // b) ** 3) == b ** 3
        out.append(over(*(np.array([np.bincount(number, v, len(full))[full] for v in m]) for m in move)))
    return out


# -- maps ------------------------------------------------------------------------------------------------------
def path(run, rows):
    """Where the main ancestor is at every epoch, and where its matter was before it was a halo."""
    known = {round(r["a"], 9): np.array(r["centre"], float) for r in rows}
    first = next(i for i, a in enumerate(run.a) if round(a, 9) in known)
    x, _ = run.load(first, fine=True)
    who = np.flatnonzero(((x - np.array(rows[0]["centre"])[:, None]) ** 2).sum(axis=0) < rows[0]["radius_mean"] ** 2)
    early = [run.load(i, fine=True)[0][:, who].mean(axis=1) for i in range(first)]
    return np.array(early + [known[round(a, 9)] for a in run.a[first:]])


def pictures(run, i, centre, views, lib, pixels=512, near_=48, floor=0.0):
    """Mass along the line of sight over that of a mean place, for views (half width, half depth) around a
    centre, all comoving Mpc. floor : smallest radius of a particle in cells of the picture"""
    x, _ = run.load(i)
    p = near(x - np.asarray(centre)[:, None])
    # all that can be seen, and around it enough for the neighbours of the heaviest particles
    rim = 6.0 * td.LENGTH / 2 ** run.low
    reach = [max(v[k] for v in views) + rim for k in (0, 0, 1)]
    who = np.flatnonzero((np.abs(p[0]) < reach[0]) & (np.abs(p[1]) < reach[1]) & (np.abs(p[2]) < reach[2]))
    p, mass = p[:, who], run.mass[who]
    h = cl.widths(p, lib, near_)
    mean, out = tc.density_of(run.bg), []
    for half, deep in views:
        cell = 2.0 * half / pixels
        out.append(cl.picture(p, np.maximum(h, floor * cell), mass, half, deep, pixels, lib) / (mean * 2.0 * deep))
    return np.array(out)
