"""One halo as heavy as the Milky Way's in much finer detail, and what it is compared with.

  tries     four halos of the box of today.py that qualify, run again with particles of 150 million
            suns. The one whose mass is closest to that of the Milky Way goes on
  detail    that halo with particles of 150, 19 and 2.3 million suns in and around it, and which
            small clumps the last two have in common. The short waves of their starts beside theory
  rockstar  the small clumps of these two once more, found by the public program Rockstar
  changes   the first of these with shorter steps, more exact forces, other softenings, a finer mesh, a
            later start, a larger region and another lattice around
  ramses    the first one by RAMSES, whose mesh refines itself
  gizmo     the second one by GIZMO, whose gravity is that of GADGET, and its small clumps beside ours,
            and the same start with shorter steps
  others    the halos that were tried and not taken with particles of 19 million suns, to see how much
            the number of small clumps differs from halo to halo
  theory    its growth, its profile and its small clumps against published formulas
  sky       its rotation against the Milky Way's, with the measured stars and gas put in

Run from UniverseSim/ after validation/today_check.py, whose store holds the particles of the box
(about 8 hours with 4 threads, 10 GB of memory, 26 GB of disk):

    python -m validation.halos /tmp/halos.so
    python -m validation.tree /tmp/tree.so
    python -m validation.clumps /tmp/clumps.so
    python -m validation.milky_way_check --out runs --box /tmp/today --halos /tmp/halos.so \\
        --tree /tmp/tree.so --clumps /tmp/clumps.so --ramses PATH/ramses3d --rockstar PATH/rockstar \\
        --gizmo PATH/gizmo --store /tmp/milky_way

--store DIR keeps every start, every epoch of every run and the finished parts, so that a stopped
run goes on where it was. RAMSES is built with --mpi as in REPRODUCE.md, Rockstar as in rockstar.py
and GIZMO as in gizmo.py.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
import math
from pathlib import Path
import platform
import time

import numpy as np

from . import clumps as cl
from . import gizmo
from . import halos as ha
from . import milky_way as mw
from . import milky_way_sky as ms
from . import rockstar
from . import today as td
from . import today_check as tc
from . import today_sky as ts
from . import tree
from . import zoom as zo
from .qualification import read, write

RECORD = "milky_way_check.json"
# epochs of the runs: those of the maps of today.py, and one between each two of them
Z_MAPS = tc.Z_OUT
TRIES = dict(high=10, low=6, mesh=128, z=(19.0, 9.0, 6.0, 5.0, 4.0, 3.5, 3.0, 2.5, 2.0, 1.75, 1.5, 1.25, 1.0, 0.8, 0.6, 0.4, 0.2, 0.1, 0.0))
AROUND = 1.0                                 # Mpc around a halo today: matter that begins as the lightest particles
GROW = {8: 1, 10: 2}                         # cells of the lattice from which that is traced that are added all around
WANTED = math.sqrt(1.17e12 * 1.08e12)        # suns: what is measured for the Milky Way (milky_way_sky.MASSES)
DETAIL = {"150 million suns": 10, "19 million suns": 11, "2.3 million suns": 12}
LOW = 7
# the runs with something changed have a lattice of 64^3 around, which costs a quarter, and so has RAMSES
PLAIN = dict(high=10, low=6, mesh=128)
CHANGES = {
    "steps half as long": dict(eta=0.00625, step=0.01),
    "forces three times as exact": dict(open=0.003),
    "softening half as long": dict(share=2.0 * mw.SHARE),
    "softening twice as long": dict(share=0.5 * mw.SHARE),
    "mesh twice as fine": dict(mesh=256),
    "start at z = 49": dict(z0=49.0),
    "larger region": dict(wide=True)}
AMR = dict(high=10, low=6, levels=6, z=(5.0, 3.0, 2.0, 1.5, 1.0, 0.5, 0.22, 0.0))
BLOCKS = 4, 8, 16                            # cells of its coarsest lattice along the blocks whose way is compared with that in the run "plain"
SECOND = dict(high=11, low=6, mesh=128)      # the start that GIZMO carries on too, and those of the other halos: light enough particles for some small clumps
OTHER, OWN = "GIZMO", "beside GIZMO"
SHORT = "beside GIZMO, steps half as long"     # the second of these with the first of the changes
SPEED_CUTS = (0.07, 0.085, 0.10, 0.125, 0.15, 0.175, 0.20, 0.25, 0.30, 0.35)       # highest speed over that at the edge
MASS_CUTS = (1e-4, 2e-4, 3e-4, 5e-4, 1e-3, 2e-3, 3e-3, 5e-3, 1e-2, 2e-2, 3e-2)     # mass over that of the halo
RADII = (1.0, 2.0, 3.0, 5.0, 8.122, 12.0, 20.0, 30.0, 50.0, 80.0, 120.0, 200.0)    # kpc, for comparisons of runs
FAR = (100.0, 120.0, 150.0, 200.0, 250.0, 300.0, 400.0, 500.0, 700.0, 1000.0, 1500.0, 2000.0)      # the same where the box of today has particles
MEMBERS = 50                                 # a run is compared with published counts of clumps by mass that have so many particles in it
HEAVY = 1e-3                                 # of these cuts the lowest one at which the clumps of the halos that were tried have so many with SECOND
PEAKS = tuple(ms.FAINTEST * v for v in (1.0, 2.0, 5.0, 10.0, 30.0, 100.0))          # largest mass that a clump ever had [suns]
NEAR = 300.0                                 # kpc from the middle, as far as satellites of the Milky Way are counted
NEARER = (50.0, 100.0, 150.0, 200.0, 300.0)  # kpc, how many of them are within
SAME = (50, 100, 200)                        # particles that a clump of the second run has at least, to look for it in the finest one
HELD = (20, 50, 100)                         # particles of the clumps that two searches are compared for
FASTER = (10.0, 12.5, 15.0, 20.0, 25.0, 30.0)                                      # km/s, the same by their highest speed
SEARCHED, CLOSE = 1.3, 5.0                   # Mpc around the halo that Rockstar gets to see, and kpc between two places of one clump
MERGER = 0.05                                # share of the halo's mass from which a clump that comes in is written down
# maps for the page: half the width and half the depth [Mpc], every how many epochs, and the run that they show,
# the finest one if none is given. The run "larger region" has light particles wherever the two widest ones look:
# those of the lattice 10 in the second and those of the lattice 9 in the first
WIDE = "larger region"
VIEWS = ((20.0, 5.0, 2, WIDE), (5.0, 2.5, 2, WIDE), (1.25, 1.25, 1, None), (0.3125, 0.3125, 1, None))
RIM = 0.3                                    # Mpc around these two
PIXELS = 768
QUALITY = 60, 90                             # of the images: of the whole box, whose grain takes much room, and of the others


def scales(z):
    """Scale factors of the epochs z and of the middles between them."""
    a = 1.0 / (1.0 + np.array(z))
    out = np.sort(np.concatenate([a, np.sqrt(a[1:] * a[:-1])]))
    out[-1] = 1.0
    return [float(v) for v in out]


def _r(v, digits=6):
    return None if v is None or not math.isfinite(v) else float(f"{float(v):.{digits}g}")


def line(v, digits=6):
    return [_r(q, digits) for q in v]


# -- what is kept of a run -----------------------------------------------------------------------
def story(rows):
    """The main ancestor at every epoch, in few digits."""
    keep = ("z", "age", "critical", "radius_kpc", "friends", "mean", "radius_mean", "clean", "offset")
    return [dict({k: _r(r[k], 5) for k in keep}, a=r["a"], centre=line(r["centre"], 8),
                 partners=[[_r(q["share"], 3), _r(q["distance_kpc"], 4)] for q in r.get("partners", [])]) for r in rows]


def today(halo):
    """The halo of the last epoch."""
    p = halo.profile()
    k = halo.clumps
    r = 1e3 * np.sqrt((k.centre ** 2).sum(axis=0))
    inside = lambda radius: np.flatnonzero((r < radius) & (np.arange(len(r)) > 0))
    a, b, c = inside(halo.r200), inside(halo.virial[1]), inside(halo.r50[1])
    mass = k.n * halo.run.particle
    top, at = halo.top()
    sharp = ms.sharp(k.top, 1e3 * np.maximum(k.at, 1e-9), 1e3 * halo.run.soft * halo.a)
    faster = lambda who, speed: [int(np.sum(speed[who] > v * halo.v200)) for v in SPEED_CUTS]
    out = dict(mass=_r(halo.m200), radius_kpc=_r(halo.r200), speed=_r(halo.v200), particles=int(halo.inside), mass_mean=_r(halo.m200m),
               radius_mean_kpc=_r(halo.r200m), virial=line(halo.virial), r50=line(halo.r50), clean_kpc=_r(halo.clean), top=_r(top), top_kpc=_r(at),
               certain_kpc=[_r(halo.certain(v), 4) for v in (1.0, 7.0)], fits={n: _r(v, 5) for n, v in halo.fits().items()},
               axes=line(halo.shape(), 4), axes_30=line(halo.shape(30.0), 4), centre=line(halo.centre, 8),
               edges_kpc=line(p["edges"], 5), within=line(p["mass"]), count=p["count"].tolist(), along=line(p["along"], 4), across=line(p["across"], 4),
               clumps=dict(inside=len(a), in_r50=len(c), share=_r(mass[a].sum() / halo.m200), share_r50=_r(mass[c].sum() / halo.r50[0]),
                           by_speed=faster(a, sharp), by_speed_soft=faster(a, k.top), by_speed_virial=faster(b, sharp),
                           by_mass=[int(np.sum(mass[b] > m * halo.virial[0])) for m in MASS_CUTS],
                           by_mass_r50=np.histogram(np.log10(mass[c]), np.arange(7.0, 11.01, 0.25))[0].tolist()))
    return out


def satellites(fam, rows, run):
    """What became of the clumps that came into the halo. fam : milky_way.families"""
    mw.lives(fam, rows, run.particle)
    now, age = fam[-1], [float(mw.age(run.bg, q["a"])) for q in fam]
    who = np.flatnonzero((now["far"] < NEAR) & (np.arange(len(now["n"])) != now["main"]))
    who = who[np.argsort(-now["peak"][who], kind="stable")]
    ago = lambda t: [_r(age[-1] - age[v], 4) if v >= 0 else None for v in t]
    place = 1e3 * (now["centre"][:, who] - np.array(rows[-1]["centre"])[:, None])
    gone, when, came = mw.dissolved(fam)
    count = lambda m: [int(np.sum(m > v)) for v in PEAKS]
    shown = now["peak"][who] > 0.3 * PEAKS[0]
    last = np.argsort(-gone, kind="stable")[:20]
    main = {round(r["a"], 9): r for r in rows}
    marks = []
    for q in fam:
        r = main.get(round(q["a"], 9))
        if r is None:
            marks.append([])
            continue
        d = q["centre"] - np.array(r["centre"])[:, None]
        k = np.flatnonzero((np.abs(d).max(axis=0) < VIEWS[2][0]) & (q["peak"] > PEAKS[0]) & (np.arange(len(q["n"])) != q["main"])) if len(q["n"]) else []
        marks.append([[_r(d[0, j], 4), _r(d[1, j], 4), _r(math.log10(q["peak"][j]), 3)] for j in k])

    # everything heavy that came in: its largest mass over that of the halo at that time
    inside = np.flatnonzero((now["entered"] >= 0) & (np.arange(len(now["n"])) != now["main"]))
    joined = [(m, c, e) for m, c, e in zip(gone, came, when)] + [(now["peak"][j], now["entered"][j], -1) for j in inside]
    mergers = []
    for m, c, e in sorted(joined, key=lambda q: -q[1]):
        r = main.get(round(fam[c]["a"], 9))
        if r is not None and m >= MERGER * r["critical"]:
            mergers.append(dict(mass=_r(m, 4), share=_r(m / r["critical"], 3), came_ago=ago([c])[0], gone_ago=ago([e])[0]))
    return dict(peaks=line(PEAKS), within_kpc=NEAR, now=count(now["peak"][who]), within_r200=count(now["peak"][who][now["far"][who] < rows[-1]["radius_kpc"]]),
                gone=count(gone), share_gone=_r(gone.sum() / rows[-1]["critical"], 4),
                heaviest_gone=dict(mass=line(gone[last], 4), ago=ago(when[last]), came_ago=ago(came[last])), mergers=mergers, marks=marks,
                list=dict(mass=line(now["n"][who][shown] * run.particle, 4), peak=line(now["peak"][who][shown], 4), top=line(now["top"][who][shown], 4),
                          half_kpc=line(1e3 * now["half"][who][shown], 4), far_kpc=line(now["far"][who][shown], 4), entered_ago=ago(now["entered"][who][shown]), peaked_ago=ago(now["peaked"][who][shown]),
                          **{n: line(place[d, shown], 4) for d, n in enumerate("xyz")}))


# -- maps for the page -----------------------------------------------------------------------------------
def webp(shades, quality):
    """An image of uint8 shades [column][row], the second axis upwards."""
    from io import BytesIO
    from PIL import Image
    f = BytesIO()
    Image.fromarray(np.ascontiguousarray(shades.T[::-1])).save(f, "WEBP", quality=quality, method=6)
    return f.getvalue()


def limits(maps):
    """Darkest and brightest value of each map, without jumps from one epoch to the next."""
    q = np.array([np.percentile(m, (1.0, 99.95)) for m in maps])
    w = np.array([1.0, 2.0, 3.0, 2.0, 1.0])
    edge = np.concatenate([q[:1]] * 2 + [q] + [q[-1:]] * 2)
    return np.array([w @ edge[i:i + 5] / w.sum() for i in range(len(q))])


def draw(w, finest, rows, place):
    """The maps of the runs and, for the widest view, those of the whole box. rows : main ancestor in each run. The
    images go to maps.json in the store, and what belongs to them comes back."""
    import base64
    lib, images, views, path = w.libs()["clumps"], [], [], None
    with np.load(w.box_store / f"{mw.NAME}.npz") as f:
        slab = int(place[2] // (td.LENGTH / f["maps"].shape[1]))
        whole, z = f["maps"][:, slab], f["z"]
    images.append([webp(m, QUALITY[0]) for m in whole])
    a = scales(Z_MAPS)
    views.append(dict(half=td.LENGTH / 2, deep=td.LENGTH / tc.SLABS / 2, pixels=whole.shape[-1], slab=slab, epochs=[int(np.argmin(np.abs(np.array(a) - 1.0 / (1.0 + v)))) for v in z],
                      low=[tc.DARK] * len(z), high=[tc.BRIGHT] * len(z)))
    maps = {k: [] for k in range(len(VIEWS))}
    for name in dict.fromkeys(v[3] or finest for v in VIEWS):
        run, folder = mw.Run(w.folder(name), w.bg), w.folder(name) / "maps"
        folder.mkdir(exist_ok=True)
        centre, last = mw.path(run, rows[name]), len(run.a) - 1
        if name == finest:
            path = centre + run.shift * td.LENGTH / 2 ** run.low
        for i in range(1, last + 1):
            which = [k for k, v in enumerate(VIEWS) if (v[3] or finest) == name and (last - i) % v[2] == 0]
            if not which:
                continue
            file = folder / f"{i:03d}.npz"
            if not file.exists():
                p = mw.pictures(run, i, centre[i], [VIEWS[k][:2] for k in which], lib, PIXELS, floor=1.0)
                np.savez(file, log=np.log10(np.maximum(p, 1e-4)).astype(np.float16))
            with np.load(file) as f:
                for k, m in zip(which, f["log"], strict=True):
                    maps[k].append((i - 1, m.astype(np.float32)))
    for k, (half, deep, *_) in enumerate(VIEWS):
        edge = limits([m for _, m in maps[k]])
        images.append([webp(np.clip((m - low) / (high - low) * 255.0 + 0.5, 0.0, 255.0).astype(np.uint8), QUALITY[1]) for (_, m), (low, high) in zip(maps[k], edge)])
        views.append(dict(half=half, deep=deep, pixels=PIXELS, epochs=[i for i, _ in maps[k]], low=line(edge[:, 0], 4), high=line(edge[:, 1], 4), run=VIEWS[k][3] or finest))
    every = hashlib.sha256()
    for q in images:
        for image in q:
            every.update(image)
    (w.store / "maps.json").write_text(json.dumps([[base64.b64encode(v).decode("ascii") for v in q] for q in images]), encoding="ascii", newline="\n")
    return dict(quality=QUALITY, views=views, centre=[line(c, 7) for c in path[1:]], a=a, sha256=every.hexdigest(), bytes=sum(len(v) for q in images for v in q))


# -- comparisons --------------------------------------------------------------------------------------
def rotation(t, r=RADII):
    """Speed of rotation at radii [kpc] from the mass within them."""
    edges, m = np.array(t["edges_kpc"]), np.maximum(np.array(t["within"]), 1.0)
    return np.sqrt(ms.G * np.exp(np.interp(np.log(r), np.log(edges), np.log(m))) / np.asarray(r))


def beside(a, b):
    """The halo of run a over that of run b today. from_kpc : where both have enough particles"""
    s, t = a["today"], b["today"]
    far = [r for r in RADII if r >= max(s["certain_kpc"][0], t["certain_kpc"][0])]
    ratio = rotation(s) / rotation(t)
    half = [mw.half_time(q["rows"]) for q in (a, b)]
    return dict(mass=_r(s["mass"] / t["mass"], 5), top=_r(s["top"] / t["top"], 5), speed=line(ratio, 5),
                worst=_r(max(abs(v - 1.0) for r, v in zip(RADII, ratio) if r in far), 3), from_kpc=far[0], half_gyr=_r(half[0] - half[1], 3),
                nfw=_r(s["fits"]["nfw"] / t["fits"]["nfw"], 4), clumps=[s["clumps"]["inside"], t["clumps"]["inside"]])


def growth(rows, mass, th):
    """Mass of the main ancestor over that of today, and the middle ones of such halos from two formulas."""
    z = [r["z"] for r in rows][::-1]
    k, p = th.power(0.0)
    spread, slope = lambda m: ts.sigma(m, k, p, th.rho), -th.speed(0.0) / th.sigma8(0.0)
    first = ts.growth_of_halos(mass, z, th.bg) / mass
    own = ts.history_of_halos(mass, z, spread, slope) / mass
    end, out = rows[-1]["age"], dict(z=line(z), ago=line([rows[-1]["age"] - r["age"] for r in rows[::-1]], 5),
                                     fakhouri=line(first, 5), correa=line(own, 5))
    when = lambda y: _r(np.interp(-0.5, -np.maximum.accumulate(np.array(y)[::-1])[::-1], out["ago"]), 4)
    out["run"] = line([r["critical"] / rows[-1]["critical"] for r in rows[::-1]], 5)
    out.update(half_run=when(out["run"]), half_fakhouri=when(first), half_correa=when(own), age=_r(end, 6))
    return out


def scatter(mean, spread=0.0):
    """Distribution of a number that varies by chance around a mean which itself varies by a share `spread`."""
    from scipy.stats import nbinom, poisson
    if not spread:
        return poisson(mean)
    r = 1.0 / spread ** 2
    return nbinom(r, r / (r + mean))


def odds(k, mean, spread=0.0):
    """How many sigmas of a Gaussian the number k is away from that mean."""
    from scipy.stats import norm
    d = scatter(mean, spread)
    p = min(1.0, 2.0 * min(float(d.cdf(k)), float(d.sf(k - 1))))
    return _r(norm.isf(0.5 * p) if p < 1.0 else 0.0, 3)


def clumps(t, particle, h, peak):
    """Small clumps beside published counts. members : particles that such a clump has in the run, certain : whether
    the run has enough of them, equal : next to halos of Aquarius with as many particles, build : next to what belongs
    to a halo as dense in the middle as this one, and to a usual one of this mass"""
    c, least = t["clumps"], min(ms.ENOUGH)

    def row(above, counted, mean, mass, certain):
        d = scatter(mean, ms.SPREAD)
        return dict(above=_r(above, 4), counted=counted, expected=_r(mean, 4), low=int(d.ppf(0.1587)), high=int(d.ppf(0.8413)), sigma=odds(counted, mean, ms.SPREAD),
                    members=_r(mass / particle, 4), certain=bool(certain))
    speed = [row(v, n, float(ms.by_speed(v)), float(ms.weight(v * t["speed"])), t["particles"] >= ms.enough(v)) for v, n in zip(SPEED_CUTS, c["by_speed"]) if v >= least]
    mass = [row(m, n, float(ms.by_mass(m)), m * t["virial"][0], m * t["virial"][0] >= MEMBERS * particle) for m, n in zip(MASS_CUTS, c["by_mass"])]
    edges = 10.0 ** np.arange(7.0, 11.01, 0.25)
    shells = [dict(low=_r(a, 4), high=_r(b, 4), counted=n, expected=_r(ms.aquarius(a, b, t["r50"][0]), 4), members=_r(a / particle, 4))
              for a, b, n in zip(edges, edges[1:], c["by_mass_r50"])]
    many, spread = ms.equal(t["r50"][0] / particle)
    inner = ms.closer(1.0, t["r50"][1] / t["radius_kpc"])
    beside = lambda n, mean: {k: v for k, v in row(0.0, n, mean, 20.0 * particle, True).items() if k not in ("above", "members", "certain")}
    edge, usual = math.sqrt(ms.G * t["virial"][0] / t["virial"][1]), t["speed"] * ms.top(ms.concentration(t["mass"], h))
    build = [dict(above=v, counted=n, expected=_r(ms.by_build(v * t["speed"], t["top"], edge, peak), 4), usual=_r(ms.by_build(v * t["speed"], usual, edge, peak), 4))
             for v, n in zip(SPEED_CUTS, c["by_speed_virial"]) if v >= least]
    return dict(by_speed=speed, by_mass=mass, aquarius=shells, share_r50=c["share_r50"], build=build,
                equal=dict(particles=_r(t["r50"][0] / particle), spread=_r(spread, 3), within_r50=beside(c["in_r50"], many), within_r200=beside(c["inside"], inner * many)))


def few_left(grown, small, t):
    """Why a halo has more or fewer small clumps than others. came : how many ever came in that weighed more than the
    values PEAKS, next to published ones. half_z : when it had half its mass, and usual_z when such halos do by either
    formula for the growth. early : published share of small clumps that halos have which formed early. once : how many
    of those left within the virial radius were ever heavier than these values, next to the mean of 48 published halos"""
    at = lambda ago: float(np.interp(ago, grown["ago"], grown["z"]))
    z, usual = at(grown["half_run"]), [at(grown[k]) for k in ("half_fakhouri", "half_correa")]
    counted = [a + b for a, b in zip(small["gone"], small["within_r200"])]
    peak = np.array(small["list"]["peak"])[np.array(small["list"]["far_kpc"]) < t["virial"][1]]
    return dict(half_z=_r(z, 4), usual_z=line(usual, 4), early=_r(ms.early(), 3),
                once=[dict(above=_r(m, 4), counted=int(np.sum(peak > m)), expected=_r(ms.once(m / t["virial"][0]), 4)) for m in PEAKS],
                came=[dict(above=_r(m, 4), counted=n, expected=_r(ms.came(m / t["virial"][0]), 4), left=b, sigma=odds(n, float(ms.came(m / t["virial"][0]))))
                      for m, n, b in zip(PEAKS, counted, small["within_r200"])])


def crowd(t, small, omega):
    """The halo next to 68 published ones, measured and counted as those were. as_few : how many of them have as few
    clumps or fewer, denser : how many are as dense in the middle or denser, third : the third that is densest"""
    r, m = np.array(t["edges_kpc"]), np.array(t["within"])
    dense = m / (4.0 / 3.0 * math.pi * r ** 3)
    critical = t["mass"] / (200.0 * 4.0 / 3.0 * math.pi * t["radius_kpc"] ** 3)
    out = r > 0.5 * t["radius_kpc"]
    edge = float(np.exp(np.interp(-math.log(ms.VIRIAL * omega ** 0.4 * critical), -np.log(dense[out]), np.log(r[out]))))
    mid, rho = np.sqrt(r[1:] * r[:-1]), np.diff(m) / (4.0 / 3.0 * math.pi * np.diff(r ** 3))
    use = (mid > t["certain_kpc"][1]) & (mid < edge)
    (_, core), _ = ms.fitted(mid[use], rho[use], shape=ms.moore)
    own = edge / core
    counted = int(np.sum((np.array(small["list"]["top"]) > 0.1 * t["top"]) & (np.array(small["list"]["far_kpc"]) < edge)))
    other = np.array(sorted(ms.CROWDS))
    third = other[-round(len(other) / 3):]
    some = lambda q: dict(of=len(q), mean=_r(q[:, 1].mean(), 4), low=int(q[:, 1].min()), high=int(q[:, 1].max()), as_few=int(np.sum(q[:, 1] <= counted)))
    return dict(edge_kpc=_r(edge, 4), concentration=_r(own, 3), counted=counted, **some(other), denser=int(np.sum(other[:, 0] >= own)),
                third=dict(least=float(third[0, 0]), **some(third)), halos=[[float(c), int(n)] for c, n in other])


def other_halos(parts, h, peak):
    """The small clumps in all halos that were tried, run with the settings SECOND, next to published counts: clumps of at
    least 20 particles beside halos of Aquarius with as many particles, and those above a thousandth of the mass. The
    halo of this check comes first. together : the sum over all of them, with the scatter that each one has"""
    rows = []
    for name in [OWN] + [n for n in parts if n.startswith("halo ")]:
        t, small = parts[name]["today"], parts[f"small clumps, {name}"]
        q = clumps(t, parts[name]["particle"], h, peak)
        heavy = next(r for r in q["by_mass"] if r["above"] == HEAVY)
        if not heavy["certain"]:
            raise ValueError(f"{name} has too few particles for its clumps")
        rows.append(dict(name=name, mass=t["mass"], particles=t["particles"], top=t["top"], nfw=t["fits"]["nfw"],
                         half_ago=_r(parts[name]["rows"][-1]["age"] - mw.half_time(parts[name]["rows"]), 4),
                         within_r200=q["equal"]["within_r200"], within_r50=q["equal"]["within_r50"], heavy={k: v for k, v in heavy.items() if k != "certain"},
                         came=[a + b for a, b in zip(small["gone"], small["within_r200"])], left=small["within_r200"]))

    def together(kind):
        k, mean = (sum(r[kind][v] for r in rows) for v in ("counted", "expected"))
        return dict(counted=k, expected=_r(mean, 4), sigma=_r(abs(k - mean) / math.sqrt(sum(r[kind]["expected"] + (ms.SPREAD * r[kind]["expected"]) ** 2 for r in rows)), 3))
    return dict(halos=rows, together={k: together(k) for k in ("within_r200", "within_r50", "heavy")})


def two_searches(halo, q):
    """The halo of today and its small clumps, as this project finds them and as Rockstar does, q."""
    from scipy.spatial import cKDTree
    k, place = halo.clumps, 1e3 * (q["x"] - halo.centre[:, None])
    far = np.sqrt((place ** 2).sum(axis=0))
    main = int(np.argmax(np.where(far < 50.0, q["mass"], 0.0)))
    rest = np.arange(len(far)) != main
    here = dict(far=1e3 * np.sqrt((k.centre ** 2).sum(axis=0))[1:], n=k.n[1:], top=k.top[1:], x=1e3 * k.centre[:, 1:])
    there = dict(far=far[rest], n=np.rint(q["n"][rest]), top=q["top"][rest], x=place[:, rest])
    edge = halo.r50[1]

    def count(s, radius):
        inside = s["far"] < radius
        return dict(particles=[int(np.sum(inside & (s["n"] >= v))) for v in HELD], speed=[int(np.sum(inside & (s["top"] > v))) for v in FASTER])

    def find(s, other):
        who = np.flatnonzero((s["far"] < edge) & (s["n"] >= MEMBERS))
        apart, at = cKDTree(other["x"].T).query(s["x"][:, who].T)
        return who[apart < CLOSE], at[apart < CLOSE], dict(of=len(who), found=int(np.sum(apart < CLOSE)))
    a, b, mine = find(here, there)
    marks = lambda name: line(np.percentile(here[name][a] / there[name][b], (16.0, 50.0, 84.0)), 4)
    return dict(halo=dict(mass=_r(q["mass"][main]), top=_r(q["top"][main]), apart_kpc=_r(far[main], 3)), least=HELD, faster=FASTER,
                counts=[dict(radius_kpc=_r(r), here=count(here, r), there=count(there, r)) for r in (halo.r200, edge)],
                here=mine, there=find(there, here)[2], particles=marks("n"), top=marks("top"))


def in_common(k):
    """How many clumps of a run the next finer one has too, and the middle and the 16 and 84% marks of how much
    they differ there: mass and highest speed over those in the first run, and the distance between the two places."""
    out = []
    for least in SAME:
        who = [i for i, n in enumerate(k["particles"]) if n >= least]
        both = [i for i in who if k["also"]["mass"][i] is not None]
        marks = lambda q: line(np.percentile(q, (16.0, 50.0, 84.0)), 3) if both else None
        out.append(dict(least=least, of=len(who), found=len(both), mass=marks([k["also"]["mass"][i] / k["mass"][i] for i in both]),
                        top=marks([k["also"]["top"][i] / k["top"][i] for i in both]), apart_kpc=marks([k["also"]["apart_kpc"][i] for i in both])))
    return out


def with_galaxy(t, draw=True, factor=1.0):
    """Square of the speed of rotation at the radii of ms.ROTATION with the measured stars and gas in the
    middle of the halo of a run, and the density of dark matter at the place of the Sun [GeV/cm^3]."""
    R = np.array([q[0] for q in ms.ROTATION])
    edges, m = np.array(t["edges_kpc"]), np.maximum(np.array(t["within"]), 1.0)
    within = lambda r: np.exp(np.interp(np.log(r), np.log(edges), np.log(m)))

    def dark(r):
        gone = ms.BARYONS * within(r)
        stars = factor * sum(v for n, v in ms.galaxy(r, t["mass"], t["radius_kpc"]).items())
        return ms.drawn_in(within(r) - gone, stars, gone) if draw else within(r) - gone
    parts = {n: factor * v for n, v in ms.pull(R, t["mass"], t["radius_kpc"]).items()}
    parts["dark matter"] = ms.G * dark(R) / R
    near = np.array([ms.SUN * 0.93, ms.SUN * 1.07])
    d = dark(near)
    return R, parts, float((d[1] - d[0]) / (4.0 / 3.0 * math.pi * (near[1] ** 3 - near[0] ** 3)) * 1e-9 * ms.GEV)


def milky(t):
    """The halo with the Milky Way's stars and gas beside what is measured."""
    data = np.array(ms.ROTATION)
    error = 0.5 * (data[:, 2] + data[:, 3])
    out = dict(radius=line(data[:, 0]), measured=line(data[:, 1]), error=line(error, 4))
    for name, draw in (("drawn in", True), ("left as it was", False)):
        R, parts, dense = with_galaxy(t, draw)
        v = np.sqrt(sum(parts.values()))
        # difference to the measured speeds, far less certain points count less
        weight = 1.0 / (error ** 2 + (0.01 * v) ** 2)
        off = math.sqrt(float(np.sum(weight * (v / data[:, 1] - 1.0) ** 2) / np.sum(weight)))
        at = lambda r: float(np.interp(r, R, v))
        out[name] = dict(speed=line(v, 5), at_sun=_r(at(ms.SUN), 5), at_20=_r(at(20.0), 5), slope=_r(np.polyfit(R, v, 1, w=1.0 / error)[0], 4),
                         off=_r(off, 3), dense=_r(dense, 4), parts={n: line(np.sign(q) * np.sqrt(np.abs(q)), 5) for n, q in parts.items()})
    out["measured_at_sun"] = _r(np.interp(ms.SUN, data[:, 0], data[:, 1]), 5)
    out["measured_slope"] = _r(np.polyfit(data[:, 0], data[:, 1], 1, w=1.0 / error)[0], 4)
    return out


def galaxies(run, small):
    """The clumps that could hold a galaxy. within : how many are between 10 kpc and the distances NEARER, left : the
    same where a galaxy in the middle tears at them, sound : how many can be trusted by themselves"""
    k = {n: np.array(small["list"][n], float) for n in ("mass", "peak", "half_kpc", "far_kpc")}
    some = k["peak"] > PEAKS[0]
    far, share = k["far_kpc"][some], ms.left(k["far_kpc"][some])
    inside = [(far >= ms.BETWEEN[0]) & (far < r) for r in NEARER]
    sound = ms.sound(k["mass"] / run["particle"], k["peak"] / run["particle"], k["half_kpc"], run["softening_kpc"])
    return dict(today=small["now"], gone=small["gone"], within=[int(q.sum()) for q in inside], left=line([share[q].sum() for q in inside], 4),
                sound=int(np.sum(sound & some)), sound_from=_r(np.min(k["peak"][sound]) if sound.any() else None, 3))


def beside_others(t, res, h):
    """The halo of a run next to published halos and the Milky Way. test : whether the halo was not picked for it"""
    rows = []

    def add(what, unit, kind, here, there, low, high, source, sigma=None, note="", test=True):
        """low, high : errors, one sigma"""
        if sigma is None:
            sigma = abs(here - there) / (high if here > there else low)
        rows.append(dict(what=what, unit=unit, kind=kind, here=_r(here, 5), there=_r(there, 5), low=_r(there - low, 5), high=_r(there + high, 5), sigma=_r(sigma, 3),
                         source=source, note=note, test=test))
    for name, (v, low, high) in ms.MASSES.items():
        add("Mass", "suns", "Milky Way", t["mass"], v, low, high, ms.PAPERS[name], note="The halo was picked for it.", test=False)
    c, mean = t["fits"]["nfw"], ms.concentration(t["mass"], h)
    add("Concentration", "", "published halos", c, mean, mean * (1.0 - 10.0 ** -ms.SCATTER), mean * (10.0 ** ms.SCATTER - 1.0), ms.PAPERS["Dutton & Macciò 2014"],
        sigma=abs(math.log10(c / mean)) / ms.SCATTER, note="Halos that grew early are denser in the middle, and this one was picked among those.")
    for name, (v, low, high) in ms.CONCENTRATION.items():
        add("Concentration", "", "Milky Way", c, v, low, high, ms.PAPERS[name], note="Before the stars and the gas drew the dark matter in.")
    q = res["clumps"]
    for kind, what, source, above in (("by_speed", "Small clumps by speed", "Wang et al. 2012", 0.15), ("by_mass", "Small clumps by mass", "Boylan-Kolchin et al. 2010", 1e-3)):
        r = next(r for r in q[kind] if r["above"] == above)
        add(what, "", "published halos", r["counted"], r["expected"], r["expected"] - r["low"], r["high"] - r["expected"], ms.PAPERS[source], sigma=r["sigma"],
            note=f"More than {above:g} times the {'speed' if kind == 'by_speed' else 'mass'} of the halo.")
    for where, note in (("within_r50", "Out to where the mean density is 50 times the critical one, next to five halos that were run with about as many particles."),
                        ("within_r200", "Within the edge. How many of those of the published halos are there follows from how larger clumps thin out towards the middle.")):
        r = q["equal"][where]
        add("Small clumps of 20 particles or more", "", "published halos", r["counted"], r["expected"], r["expected"] - r["low"], r["high"] - r["expected"],
            ms.PAPERS["Springel et al. 2008"], sigma=r["sigma"], note=note)
    m = res["milky"]["drawn in"]
    for scale in ms.ROTATION_SCALE[1:]:
        add("Rotation at the place of the Sun", "km/s", "Milky Way", m["at_sun"], res["milky"]["measured_at_sun"], scale * m["at_sun"], scale * m["at_sun"], ms.PAPERS["Eilers et al. 2019"],
            note="With the Milky Way's stars and gas put in. Their masses come from a fit to this curve, so this tests only the dark matter.")
    slope, error, scale = ms.SLOPE
    both = math.hypot(error, scale)
    add("Fall of the rotation with distance", "km/s per kpc", "Milky Way", m["slope"], slope, both, both, ms.PAPERS["Eilers et al. 2019"], note="With the Milky Way's stars and gas put in.")
    for name, (v, low, high) in ms.LOCAL.items():
        add("Dark matter at the place of the Sun", "GeV/cm³", "Milky Way", m["dense"], v, low, high, ms.PAPERS[name],
            note=f"Other studies find {ms.LOCAL_RANGE[0]} to {ms.LOCAL_RANGE[1]}. This halo is not round, so the mean over all directions is only a guide.")
    many = res["galaxies"]["within"]
    share, (core, low, high) = many[1] / many[-1], ms.THINNING
    there, few, more = (float(ms.nearer(NEARER[1], v)) for v in (core, core + high, core - low))
    chance = math.sqrt(share * (1.0 - share) / many[-1])
    add("Share of the satellites in the inner third", "", "Milky Way", share, there, there - few, more - there, ms.PAPERS["Tan et al. 2025"],
        sigma=abs(share - there) / math.hypot(more - there if share > there else there - few, chance),
        note=f"Within {NEARER[1]:.0f} of {NEARER[-1]:.0f} kpc. Here these are the clumps that once weighed more than {PEAKS[0] / 1e6:.0f} million suns.")
    return rows


def compare(parts):
    """Everything that follows from the finished parts."""
    th = tc.Theory()
    h = th.bg.params.H0 / 100.0
    best = parts[list(DETAIL)[-1]]
    t = best["today"]
    within = np.exp(np.interp(np.log(FAR), np.log(t["edges_kpc"]), np.log(np.maximum(t["within"], 1.0))))
    peak = 1.686 / float(ts.sigma(t["virial"][0], *th.power(0.0), th.rho))
    res = dict(box=dict(radius=line(FAR), mass=line(np.array(parts["box"]["within"]) / within, 4)), detail={n: beside(parts[n], best) for n in list(DETAIL)[:-1]},
               changes={n: beside(parts[n], parts["plain"]) for n in CHANGES},
               lattice=beside(parts["plain"], parts[list(DETAIL)[0]]),
               growth=growth(best["rows"], t["mass"], th), clumps={n: clumps(parts[n]["today"], parts[n]["particle"], h, peak) for n in DETAIL},
               milky={n: milky(parts[n]["today"]) for n in DETAIL})
    res["profile"] = dict(nfw=t["fits"]["nfw"], expected=_r(ms.concentration(t["mass"], h), 4),
                          sigmas=_r(math.log10(t["fits"]["nfw"] / ms.concentration(t["mass"], h)) / ms.SCATTER, 3),
                          einasto=t["fits"]["einasto"], expected_einasto=_r(ms.concentration(t["mass"], h, True), 4), bend=t["fits"]["bend"])
    finest = list(DETAIL)[-1]
    res["galaxies"] = {n: galaxies(parts[n], parts[f"small clumps, {n}"]) for n in DETAIL}
    res["same"] = in_common(parts["same clumps"])
    res["few left"] = few_left(res["growth"], parts[f"small clumps, {finest}"], t)
    res["crowd"] = crowd(t, parts[f"small clumps, {finest}"], th.bg.Omega_b + th.bg.Omega_cdm)
    res["beside"] = beside_others(t, {k: res[k][finest] for k in ("clumps", "milky", "galaxies")}, h)
    res["mergers"] = {n: parts[f"small clumps, {n}"]["mergers"] for n in DETAIL}
    core, low, high = ms.THINNING
    res["distances"] = dict(radius=line(NEARER), **{k: line(ms.nearer(np.array(NEARER), v), 4) for k, v in (("published", core), ("low", core + high), ("high", core - low))})
    res["ramses"] = against_ramses(parts["RAMSES"], parts["plain"])
    res["gizmo"] = against_gizmo(parts)
    res["short steps"] = dict(beside(parts[SHORT], parts[OWN]), in_r50=[parts[n]["today"]["clumps"]["in_r50"] for n in (SHORT, OWN)])
    res["others"] = other_halos(parts, h, peak)
    return res


def against_ramses(a, b):
    """The run of RAMSES over the one of this project with the same start."""
    out = beside(a, b)
    z = [r["z"] for r in b["rows"]]
    at = lambda v: b["rows"][int(np.argmin(np.abs(np.array(z) - v)))]
    out["growth"] = [dict(z=_r(r["z"], 4), mass=_r(r["critical"] / at(r["z"])["critical"], 4), radius=_r(r["radius_kpc"] / at(r["z"])["radius_kpc"], 4))
                     for r in a["rows"]]
    out["apart_mpc"] = _r(float(np.linalg.norm(np.array(a["today"]["centre"]) - np.array(b["today"]["centre"]))), 4)
    return out


def against_gizmo(parts):
    """The run of GIZMO over the one of this project with the same start, and the small clumps of both: those of today,
    how many of either the other has too, and those that were once heavier than the values PEAKS"""
    both = OTHER, OWN
    out = beside(*(parts[n] for n in both))
    small = [parts[f"small clumps, {n}"] for n in both]
    out.update(in_r50=[parts[n]["today"]["clumps"]["in_r50"] for n in both], same=[in_common(q) for q in parts["same clumps, GIZMO"]],
               now=[q["now"] for q in small], gone=[q["gone"] for q in small], share_gone=[q["share_gone"] for q in small])
    return out


# -- the parts of the check ---------------------------------------------------------------------------
class Work:
    """Starts, runs and finished parts in the folder `store`."""

    def __init__(self, files, box, store, threads):
        self.files, self.box_store, self.store, self.threads = files, box, store, threads
        self.bg = tc.setting()
        store.mkdir(parents=True, exist_ok=True)
        self.cache, self.kept, self._sheets = store / "parts.jsonl", {}, None
        if self.cache.exists():
            for row in self.cache.read_text(encoding="utf8").splitlines():
                row = json.loads(row)
                self.kept[row["name"]] = row["result"]

    def part(self, name, make):
        """The result of make(), or the one that an earlier run has left."""
        if name not in self.kept:
            begun = time.time()
            result = json.loads(json.dumps(make()))
            with open(self.cache, "a", encoding="utf8", newline="\n") as f:
                f.write(json.dumps(dict(name=name, result=result)) + "\n")
            self.kept[name] = result
            print(f"{name}: {time.time() - begun:.0f} s", flush=True)
        return self.kept[name]

    def libs(self, threads=None):
        n = threads or self.threads
        return dict(halos=ha.library(self.files["halos"], n), clumps=cl.library(self.files["clumps"], n))

    def sheets(self):
        """Power at the start and the waves of the box, first and second order."""
        if self._sheets is None:
            td.WORKERS = self.threads
            self._sheets = {}
        return self._sheets

    def nest(self, cells, own, high, low, z0=zo.START, also=None):
        q = self.sheets()
        if z0 not in q:
            table = zo.linear(self.bg, z0)
            first = zo.waves(table, zo.BOX)[0]
            q.clear()
            q[z0] = table, first, zo.second([first], None)[0]
        return mw.nest(cells, own, high, low, *q[z0], z=z0, also=also)

    def folder(self, name):
        return self.store / "runs" / name.replace(" ", "_").replace(",", "").replace("^", "").replace("=", "")

    def start(self, name, cells, own, high, low, z0=zo.START, also=None):
        folder = self.folder(name)
        if not (folder / "start.npz").exists():
            folder.mkdir(parents=True, exist_ok=True)
            np.savez(folder / "start.new.npz", **mw.begin(*self.nest(cells, own, high, low, z0, also)))
            (folder / "start.new.npz").replace(folder / "start.npz")
        return folder

    def follow(self, jobs, threads):
        """March the starts of jobs, {name: (epochs, options)}, at most self.threads at a time if each has one thread."""
        todo = {n: q for n, q in jobs.items() if not (self.folder(n) / "done.json").exists()}
        if threads > 1:
            for n, (epochs, options) in todo.items():
                _march(self.folder(n), epochs, self.files["tree"], threads, options)
            return
        with ProcessPoolExecutor(max_workers=self.threads) as ex:
            work = {ex.submit(_march, self.folder(n), epochs, self.files["tree"], 1, options): n for n, (epochs, options) in todo.items()}
            for job in as_completed(work):
                job.result()
                print(f"   {work[job]} has arrived at today, {time.strftime('%H:%M:%S')}", flush=True)

    def measure(self, folder, place, ramses=False):
        """A finished run: the main ancestor at every epoch and the halo today."""
        libs = self.libs()
        run = (mw.Ramses if ramses else mw.Run)(folder, tc.setting(True) if ramses else self.bg)
        rows = mw.ancestors(run, run.moved(place), libs["halos"])
        halo = mw.Halo(run, len(run.a) - 1, rows[-1]["centre"], libs)
        out = dict(particle=_r(run.particle), softening_kpc=_r(1e3 * run.soft), high=run.high, low=run.low,
                   particles=np.bincount(run.kind).tolist(), shift=[int(v) for v in run.shift], rows=story(rows), today=today(halo))
        if not ramses and (folder / "log.json").exists():
            log = json.loads((folder / "log.json").read_text(encoding="utf8"))[-1]
            about = json.loads((folder / "done.json").read_text(encoding="utf8"))
            out.update(steps=log["steps"], forces=log["forces"], seconds=about["seconds"], threads=about["threads"])
        return out

    def same(self, names):
        """The small clumps of today that the finished runs `names` have in common, the one with more particles last."""
        runs = [mw.Run(self.folder(n), self.bg) for n in names]
        one, two, there = mw.shared(*runs, self.libs())
        place = [1e3 * (q["centre"] - np.array(self.kept[n]["rows"][-1]["centre"])[:, None]) for q, n in zip((one, two), names)]
        far = [np.sqrt((p ** 2).sum(axis=0)) for p in place]
        halo = int(np.argmax(np.where(far[0] < 50.0, one["n"], 0)))
        who = np.flatnonzero((far[0] < NEAR) & (one["n"] >= SAME[0]) & (np.arange(len(there)) != halo))
        who = who[np.argsort(-one["n"][who], kind="stable")]
        apart = np.sqrt(((place[1][:, there[who]] - place[0][:, who]) ** 2).sum(axis=0))
        pick = lambda q: [_r(v, 4) if j >= 0 else None for v, j in zip(q, there[who])]
        return dict(runs=list(names), particles=one["n"][who].tolist(), mass=line(one["n"][who] * runs[0].particle, 4), top=line(one["top"][who], 4), far_kpc=line(far[0][who], 4),
                    also=dict(mass=pick(two["n"][there[who]] * runs[1].particle), top=pick(two["top"][there[who]]), far_kpc=pick(far[1][there[who]]), apart_kpc=pick(apart)))

    def second_search(self, name):
        """The small clumps of today in a finished run, found in two ways."""
        run = mw.Run(self.folder(name), self.bg)
        halo = mw.Halo(run, len(run.a) - 1, self.kept[name]["today"]["centre"], self.libs())
        x, v = run.load(len(run.a) - 1, fine=True)
        near = ((x - halo.centre[:, None]) ** 2).sum(axis=0) < SEARCHED ** 2
        return two_searches(halo, rockstar.find(self.files["rockstar"], x[:, near], v[:, near], run.particle, run.soft, self.bg.params.H0 / 100.0,
                                                self.bg.Omega_b + self.bg.Omega_cdm, td.LENGTH))

    def by_gizmo(self, name, start, epochs):
        """March a start of an earlier run with GIZMO."""
        folder = self.folder(name)
        if not (folder / "done.json").exists():
            gizmo.prepare(folder / "gizmo", start, self.bg, epochs, share=mw.SHARE)
            seconds = gizmo.follow(self.files["gizmo"], folder / "gizmo", self.threads)
            gizmo.collect(folder, start, mw.SHARE, seconds, self.threads)

    def lives(self, folder, rows):
        """The small clumps of a finished run through time."""
        run = mw.Run(folder, self.bg)
        return satellites(mw.families(run, self.libs()), rows, run)


def _march(folder, epochs, library, threads, options):
    o = dict(options)
    mw.follow(folder, epochs, tc.setting(), tree.library(library, threads), threads=threads,
              say=(lambda s: print("  ", folder.name, s, flush=True)) if threads > 1 else None, **o)


def _split(o):
    """Settings of a run: those of the start, and those of the march."""
    start = {k: o[k] for k in ("high", "low", "z0", "wide") if k in o}
    return start, {k: v for k, v in o.items() if k not in start and k != "z"}


def check(files, out, box, store, threads, only=None):
    w = Work(files, box, store, threads)
    bg = w.bg

    def choose():
        b = mw.Box(box, bg, w.libs()["halos"])
        many, best = mw.choice(b)
        for q in best:
            cells = zo.filled(zo.origin_cells(b.members(q["place"], AROUND)), zo.BOX, GROW[zo.BOX])
            w.start(f"try {q['halo']}", cells, zo.BOX, TRIES["high"], TRIES["low"])
        return dict(counts=many, halos=best, of=len(b.lists[-1]["n"]), particle=_r(b.mass))
    chosen = w.part("choice", choose)
    names = {q["halo"]: f"try {q['halo']}" for q in chosen["halos"]}
    place = {q["halo"]: q["place"] for q in chosen["halos"]}
    w.follow({n: ([1.0 / (1.0 + z) for z in TRIES["z"]], dict(mesh=TRIES["mesh"])) for n in names.values()}, 1)
    tries = {h: w.part(n, lambda: w.measure(w.folder(n), place[h])) for h, n in names.items()}
    halo = min(tries, key=lambda h: abs(math.log(tries[h]["today"]["mass"] / WANTED)))

    def region(h):
        """Where the matter around a halo of today comes from: cells of the lattice of its try."""
        first = mw.Run(w.folder(names[h]), bg)
        x, _ = first.load(len(first.a) - 1, fine=True)
        far = np.sqrt(((x - np.array(tries[h]["today"]["centre"])[:, None]) ** 2).sum(axis=0))
        return zo.filled(first.origin[:, far < AROUND], first.high, GROW[first.high])
    cells = region(halo)

    def start(name, o):
        q, own, also = dict(_split(o)[0]), cells, None
        if q.pop("wide", False):
            b = mw.Box(box, bg, w.libs()["halos"])
            outer, inner = (mw.scenery(b, place[halo], *(v + RIM for v in view[:2])) for view in VIEWS[:2])
            own, also = np.unique(np.concatenate([cells, mw.finer(inner, TRIES["high"] - zo.BOX)], axis=1), axis=1), {9: (outer, zo.BOX)}
        w.start(name, own, TRIES["high"], **q, also=also)
    epochs, parts = scales(Z_MAPS), {}
    wanted = lambda n: not only or n in only
    if wanted("box"):
        parts["box"] = w.part("box", lambda: dict(particle=_r(mw.Box(box, bg, None).mass), radius_kpc=line(FAR), within=line(mw.Box(box, bg, None).around(place[halo], FAR))))
    for name, high in DETAIL.items():
        if wanted(name):
            start(name, dict(high=high, low=LOW))
            w.follow({name: (epochs, {})}, threads)
            parts[name] = w.part(name, lambda: w.measure(w.folder(name), place[halo]))
        small = f"small clumps, {name}"
        if wanted(small):
            parts[small] = w.part(small, lambda: w.lives(w.folder(name), w.kept[name]["rows"]))
    if wanted("short waves"):
        def strong():
            table = zo.linear(bg)
            return {n: [line(r, 4) for r in mw.bends(w.folder(n) / "start.npz", table)] for n in DETAIL}
        parts["short waves"] = w.part("short waves", strong)
    if wanted("same clumps"):
        parts["same clumps"] = w.part("same clumps", lambda: w.same(list(DETAIL)[-2:]))
    if wanted("Rockstar"):
        parts["Rockstar"] = w.part("Rockstar", lambda: {n: w.second_search(n) for n in list(DETAIL)[-2:]})
    for name in (OWN, OTHER):
        if wanted(name):
            start(OWN, SECOND)
            if name == OWN:
                w.follow({name: (epochs, _split(SECOND)[1])}, threads)
            else:
                w.by_gizmo(name, w.folder(OWN) / "start.npz", epochs)
            parts[name] = w.part(name, lambda: w.measure(w.folder(name), place[halo]))
            small = f"small clumps, {name}"
            parts[small] = w.part(small, lambda: w.lives(w.folder(name), w.kept[name]["rows"]))
    if wanted("same clumps, GIZMO"):
        parts["same clumps, GIZMO"] = w.part("same clumps, GIZMO", lambda: [w.same(q) for q in ((OWN, OTHER), (OTHER, OWN))])
    if wanted(SHORT):
        if SHORT not in w.kept:
            start(SHORT, SECOND)
            w.follow({SHORT: (epochs, {**_split(SECOND)[1], **CHANGES["steps half as long"]})}, threads)
        parts[SHORT] = w.part(SHORT, lambda: w.measure(w.folder(SHORT), place[halo]))
    for h in tries:
        name, small = f"halo {h}", f"small clumps, halo {h}"
        if h != halo and wanted(name):
            if name not in w.kept:
                w.start(name, region(h), TRIES["high"], **_split(SECOND)[0])
                w.follow({name: (epochs, _split(SECOND)[1])}, threads)
            parts[name] = w.part(name, lambda: w.measure(w.folder(name), place[h]))
            parts[small] = w.part(small, lambda: w.lives(w.folder(name), w.kept[name]["rows"]))
    jobs = {n: o for n, o in {"plain": PLAIN, **{n: {**PLAIN, **o} for n, o in CHANGES.items()}}.items() if wanted(n)}
    for name, o in jobs.items():
        if name not in w.kept:
            start(name, o)
    todo = {n: (epochs, _split(o)[1]) for n, o in jobs.items() if n not in w.kept}
    w.follow({n: q for n, q in todo.items() if n == WIDE}, threads)
    w.follow({n: q for n, q in todo.items() if n != WIDE}, 1)
    for name in jobs:
        parts[name] = w.part(name, lambda: w.measure(w.folder(name), place[halo]))
    finest = list(DETAIL)[-1]
    maps = w.part("maps", lambda: draw(w, finest, {n: w.kept[n]["rows"] for n in (finest, WIDE)}, place[halo])) if wanted("maps") else None
    if wanted("RAMSES"):
        parts["RAMSES"] = w.part("RAMSES", lambda: amr(w, cells, place[halo]))
    if only:
        return None
    for name in parts:                                                # the page marks the clumps of the finest version alone
        if name.startswith("small clumps, ") and not name.endswith(finest):
            parts[name] = {k: v for k, v in parts[name].items() if k != "marks"}
    build = json.loads(Path(files["ramses"]).with_name("build.json").read_text(encoding="utf8"))
    return dict(record="milky_way_check",
                settings=dict(length=td.LENGTH, seed=td.SEED, box=mw.NAME, start=zo.START, step=td.STEP, share=mw.SHARE, pick=mw.PICK, tries=TRIES,
                              around=AROUND, detail=DETAIL, low=LOW, plain=PLAIN, changes=CHANGES, ramses=AMR, gizmo=SECOND, speed_cuts=SPEED_CUTS, mass_cuts=MASS_CUTS,
                              radii=RADII, far=FAR, cells=int(cells.shape[1])),
                environment=dict(python=platform.python_version(), system=platform.platform(), numpy=np.__version__, halos=ha.digest(),
                                 tree=tree.digest(), clumps=cl.digest(), rockstar=rockstar.REVISION, gizmo=gizmo.REVISION, ramses={k: build[k] for k in ("revision", "compiler", "flags", "sha256")}),
                choice=chosen, tries={str(h): t for h, t in tries.items()}, halo=halo, maps=maps, parts=parts, results=compare(parts))


def replay(out, rtol=1e-3):
    """Work out once more what follows from the stored runs."""
    res = read(out / RECORD)
    tc._same(res["results"], json.loads(json.dumps(compare(res["parts"]))), rtol, "results")
    if res["settings"] != json.loads(json.dumps({**res["settings"], "pick": mw.PICK, "tries": TRIES, "detail": DETAIL, "plain": PLAIN, "changes": CHANGES,
                                                 "ramses": AMR, "gizmo": SECOND})):
        raise ValueError(f"{RECORD} belongs to other settings")
    return res


def amr(w, cells, place):
    """The plain start carried on by RAMSES, after the run "plain"."""
    from .ramses import zoom as rz
    folder = w.store / "ramses"
    if not (folder / "exe.sha256").exists():                          # the last file of a finished run. A folder without it was cut off
        layers, a, block = w.nest(cells, 10, AMR["high"], AMR["low"])
        rz.prepare(folder, layers, block, tc.setting(True), a, [1.0 / (1.0 + z) for z in AMR["z"]], levels=AMR["levels"])
        rz.follow(w.files["ramses"], folder, processes=w.threads)
    out = w.measure(folder, place, ramses=True)
    log = (folder / "ramses.log").read_text(errors="replace")
    carried = mw.carried(mw.Ramses(folder, tc.setting(True)), mw.Run(w.folder("plain"), w.bg), BLOCKS)
    return dict(out, carried=dict(blocks_mpc=[td.LENGTH / 2 ** AMR["low"] * b for b in BLOCKS], alone=_r(carried[0], 5), together=line(carried[1:], 5)), executable=(folder / "exe.sha256").read_text(encoding="ascii"), ramses_steps=log.count("Main step"))


def report(res):
    for n, t in res["parts"].items():
        if "today" not in t:
            continue
        q = t["today"]
        print(f"{n}: mass {q['mass']:.3e}, radius {q['radius_kpc']:.1f} kpc, {q['particles']} particles, top speed {q['top']:.1f} km/s at {q['top_kpc']:.0f} kpc, "
              f"concentration {q['fits']['nfw']:.1f}, {q['clumps']['inside']} clumps, certain from {q['certain_kpc']} kpc, {t.get('seconds')} s")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=Path("runs"))
    ap.add_argument("--box", type=Path, help="store of today_check.py")
    for name in ("halos", "tree", "clumps", "ramses", "rockstar", "gizmo"):
        ap.add_argument(f"--{name}", type=Path)
    ap.add_argument("--store", type=Path)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--only", nargs="*", help="work out these parts and stop")
    ap.add_argument("--replay", action="store_true")
    args = ap.parse_args()
    if args.replay:
        report(replay(args.out))
        return
    files = {n: str(getattr(args, n).resolve(strict=True)) for n in ("halos", "tree", "clumps", "ramses", "rockstar", "gizmo")}
    res = check(files, args.out, args.box.resolve(strict=True), args.store.resolve(), args.threads, args.only)
    if res:
        write(args.out / RECORD, res)
        report(res)


if __name__ == "__main__":
    main()
