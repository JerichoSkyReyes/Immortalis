"""The small galaxies of halos like the Milky Way's, and those that are known.

  with a galaxy  the halos of milky_way_check.py run on from z = 3 to today with the pull of a galaxy in the middle that grows
                 as measured (galaxy.py): the one of 2.3 million suns a particle, and four halos with 19 million
  changes        one of them with a galaxy twice as heavy, one that grows late, one that lies the other way, and once
                 more without any
  small clumps   what each of them weighed at most, when it came in and where it is, with the galaxy and without, also those
                 that a run has lost (satellites.py), and how many of these the run with lighter particles still has
  tides          what published formulas leave of each clump on its orbit, and of its stars (tides.py)
  single clumps  what is left of the lost clumps that could hold a bright galaxy if each of them goes its way by itself, with
                 60,000 particles, around the same halo with the disk of the galaxy and without, and while both grow (single.py)
  sky            how many galaxies they hold by five published rules, how bright, how far away and how fast these are, beside
                 the satellites of the Milky Way (satellites_sky.py)
  dates          how many of them were ever heavy enough for gas to fall together, for five dates of the first light

Run from UniverseSim/ after validation/milky_way_check.py, whose store holds the runs without a galaxy
(about 7 hours with 4 threads, 5 GB of memory, 9 GB of disk):

    python -m validation.halos /tmp/halos.so
    python -m validation.clumps /tmp/clumps.so
    python -m validation.galaxy /tmp/galaxy.so
    python -m validation.satellites_check --out runs --before /tmp/milky_way --halos /tmp/halos.so \\
        --clumps /tmp/clumps.so --galaxy /tmp/galaxy.so --store /tmp/satellites

--store DIR keeps every epoch of every run, the clumps of all epochs and the finished parts, so that a stopped run
goes on where it was.
"""
import argparse
import base64
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import math
from pathlib import Path
import platform

import numpy as np

from . import clumps as cl
from . import galaxy as gx
from . import halos as ha
from . import milky_way as mw
from . import milky_way_check as mc
from . import milky_way_sky as ms
from . import satellites as sa
from . import satellites_sky as ss
from . import single
from . import tides
from . import today as td
from . import today_check as tc
from .milky_way_check import _r, line
from .qualification import read, write

RECORD = "satellites_check.json"
BEGIN = 21                                   # epoch at which the galaxy begins, z = 3
MIDDLE = dict(mesh=128)
# name: the run of milky_way_check.py that it goes on from, and the settings of its march
HALOS = {"finest": ("2.3 million suns", {}), "halo 5887": ("beside GIZMO", MIDDLE),
         **{f"halo {n}": (f"halo {n}", MIDDLE) for n in (6042, 5820, 5724)}}
FINEST, SAME = "finest", "halo 5887"         # two runs of one halo
CHANGES = {"begun again": None, "twice as heavy": dict(mass=2.0 * gx.MASS), "grown late": dict(growth="late"), "turned": dict(axis=(1.0, 0.0, 0.0))}
ALONE = "without, "                          # in front of the name of a run: the same without a galaxy
TODAY = ("mass", "radius_kpc", "top", "top_kpc", "edges_kpc", "within", "certain_kpc", "axes", "axes_30", "fits")     # what is kept of milky_way_check.today
HALF, PIXELS = 0.3, 768                      # of the maps: half the width and half the depth [Mpc]
GROWN = tuple(float(v) for v in np.geomspace(0.5, 800.0, 48))       # kpc
LIGHT = 7.0                                  # redshift at which the first light heated the gas: half of the hydrogen is ionized in runs/early_universe/front_heat.csv
DATES = (10.0, 8.0, LIGHT, 6.5, 5.5)         # other dates for it: 6, 26, 50, 66 and 97% are ionized there


def settings(name):
    """(run that it goes on from, galaxy or None, settings of the march) of a run."""
    if name in HALOS:
        return HALOS[name][0], gx.Galaxy(), HALOS[name][1]
    o = CHANGES[name]
    if o is not None:
        o = {k: gx.late if v == "late" else v for k, v in o.items()}
    return HALOS[SAME][0], None if o is None else gx.Galaxy(**o), MIDDLE


def base(name):
    """The same halo in a run without a galaxy, for a run with one."""
    return ALONE + (name if name in HALOS else SAME)


# -- what is kept of a run -----------------------------------------------------------------------------------------
def small(s):
    """The list of the small clumps that came into a halo, in few digits."""
    out = {n: line(getattr(s, n), 5) for n in ("peak", "z_peak", "a_in", "mass", "top", "at", "half", "a_last")}
    out.update(there=int(s.there.sum()), lit=[int(v) for v in s.lit], place=[line(v, 5) for v in s.place], speed=[line(v, 5) for v in s.speed])
    return out


class Stored:
    """A finished run out of the record: its list with the names of satellites.Small, and what follows for each clump from its orbit
    in the steady pull of the matter and of the galaxy today. `Today` is another date if the run was measured at the scale factor part["a"].

    alone : for each clump where the same run without a galaxy has it (Work.again). galaxy : the one in its middle. bulk : Work.bulk
    more        largest mass as the rules for stars count it, that within the virial density, over that of the bound particles
    low, high   closest and farthest distance of the orbit [kpc]
    years       since it came in [billion years], and orbits, how many it has made since then
    formula     share of its mass that the formulas of tides.py leave
    left        the same, or the share that the run still has, if that is more: with few particles a clump loses too much, not too little
    core        as `left`, for the mass within the radius of its highest speed of rotation
    wide, swift that radius [kpc] and that speed [km/s] before the clump was stripped
    turn        time of a round orbit at the nearest distance [kpc / (km/s)], and slow, the time around the clump at that radius over it"""

    def __init__(self, part, alone=None, galaxy=None, bulk=None, denser=0.0):
        q = part["small"]
        for n in ("peak", "z_peak", "a_in", "mass", "top", "at", "half", "a_last", "place", "speed"):
            setattr(self, n, np.array(q[n], float))
        self.lit, self.there = np.array(q["lit"], bool), np.arange(len(self.peak)) < q["there"]
        self.far = np.sqrt((self.place ** 2).sum(axis=0))
        self.torn = ~self.there & (np.array([v is not None for v in alone["far"]]) if alone else False)
        self.particle, self.soft, self.every = part["particle"], part["softening_kpc"], np.array(part["all"]["far"], float)
        self.radii, self.within = (np.array(part["today"][n], float) for n in ("edges_kpc", "within"))
        bg, self.now = tc.setting(), part.get("a", 1.0)
        critical, self.more = (np.interp(self.z_peak, [b["z"] for b in bulk], [b[k] for b in bulk]) if bulk else 1.0 for k in ("critical", "virial"))
        self.pull = self.radii, self.within + (galaxy.within(self.radii, self.now) if galaxy else 0.0)
        self.low, self.high = sa.turns(*sa.split(self.place, self.speed), *self.pull)
        self.years = mw.age(bg, self.now) - mw.age(bg, self.a_in)
        self.orbits = self.years / sa.period(self.low, self.high, *self.pull)
        self.wide, self.swift, dense = tides.built(self.peak * critical, self.z_peak, bg.params.H0 / 100.0, bg.Omega_b + bg.Omega_cdm, denser)
        self.turn = 2.0 * math.pi * self.low / np.sqrt(ms.G * np.exp(np.interp(np.log(self.low), np.log(self.radii), np.log(np.maximum(self.pull[1], 1.0)))) / self.low)
        self.slow = 2.0 * math.pi * self.wide / self.swift / self.turn
        with np.errstate(invalid="ignore"):
            slower = tides.delay(np.where(np.isfinite(self.high), self.high / self.low, 1.0))
        core = tides.left(self.slow, self.orbits / slower)[2]
        self.formula = tides.bound(core, dense)
        self.left = np.where(self.there, np.maximum(self.formula, self.mass / self.peak), self.formula)
        self.core = np.where(self.left > self.formula, tides.core(self.left, dense), core)

    def __len__(self):
        return len(self.peak)

    def stars(self, rule, core=None):
        """Share of its stars that each clump still has by the formulas. Before, half of them are as far from its middle as in the satellites of the same brightness.
        core : what is left of it, if not as in `core`"""
        return tides.stars(self.core if core is None else core, ss.size(ss.brightness(ss.RULES[rule][0](self.peak * self.more, 1.0 / self.a_in - 1.0))) / 1e3 / self.wide)


def _single(job):
    """What a clump still has if it goes its way by itself: (share of the mass within the radius of its highest speed of rotation, particles within that
    radius, all bound mass in suns)."""
    wide, swift, place, speed, turn, years, pull = job
    pull = (single.growing if "ago" in pull else single.around)(**pull)
    q = single.follow(wide, swift, *single.back(place, speed, pull, years, turn)[:2], pull, years, shortest=turn)[-1]
    return _r(q["core"], 4), q["inside"], _r(q["bound"] * single.weight(wide, swift), 4)


def _paper(job):
    """Mass that the formulas of tides.py and single.paper leave in a run of Errani & Navarro 2021."""
    ratio, slow = job
    return dict(ratio=ratio, slow=slow, orbits=list(single.ORBITS), formula=line(tides.left(slow, np.array(single.ORBITS) / tides.delay(float(ratio)))[2], 3), run=line(single.paper(ratio, slow), 3),
                printed=list(single.PRINTED[ratio]) if slow == single.SLOW else None)


def every(fam):
    """Distance, highest speed and mass in particles of all clumps of today around the halo."""
    now = fam[-1]
    who = np.flatnonzero((now["far"] < ss.REACH) & (np.arange(len(now["n"])) != now["main"]))
    who = who[np.argsort(-now["n"][who], kind="stable")]
    return dict(far=line(now["far"][who], 4), top=line(now["top"][who], 4), particles=now["n"][who].tolist())


class Work(mc.Work):
    """Runs and finished parts in the folder `store`. before : store of milky_way_check.py"""

    def __init__(self, files, before, store, threads):
        super().__init__(files, None, store, threads)
        self.before = before
        rows = [json.loads(r) for r in (before / "parts.jsonl").read_text(encoding="utf8").splitlines()]
        self.old = {r["name"]: r["result"] for r in rows}
        self.places = {q["halo"]: q["place"] for q in self.old["choice"]["halos"]}

    def where(self, name):
        """Folder of a run with a galaxy, or of one without it."""
        if name.startswith(ALONE):
            return self.before / "runs" / settings(name[len(ALONE):])[0].replace(" ", "_")
        return self.folder(name)

    def place(self, name):
        """The halo of a run today, in the box of today.py."""
        number = name.split()[-1]
        return self.places[int(number) if number.isdigit() else int(SAME.split()[-1])]

    def march(self, name):
        if (self.folder(name) / "done.json").exists():
            return
        other, galaxy, options = settings(name)
        old = self.before / "runs" / other.replace(" ", "_")
        with np.load(old / f"{BEGIN:03d}.npz") as f:
            a = float(f["a"])
        centre = next(r["centre"] for r in self.old[other]["rows"] if abs(r["a"] / a - 1.0) < 1e-6)
        gx.follow(self.folder(name), old, BEGIN, np.array(centre), mc.scales(mc.Z_MAPS), self.bg, gx.library(self.files["galaxy"], self.threads), galaxy,
                  threads=self.threads, say=lambda s: print("  ", name, s, flush=True), **options)

    def listed(self, name):
        """File of the clumps of a run at all epochs."""
        return self.store / "clumps" / f"{name.replace(' ', '_').replace(',', '')}.npz"

    def rows(self, name):
        """The main ancestor of the halo of a run at every epoch."""
        if name.startswith(ALONE):
            return self.old[settings(name[len(ALONE):])[0]]["rows"]
        file = self.listed(name).with_suffix(".json")
        if not file.exists():
            file.parent.mkdir(exist_ok=True)
            run = mw.Run(self.where(name), self.bg)
            file.write_text(json.dumps(mw.ancestors(run, run.moved(self.place(name)), self.libs()["halos"])), encoding="utf8", newline="\n")
        return json.loads(file.read_text(encoding="utf8"))

    def history(self, name):
        """(run, its main ancestor at every epoch, its clumps at every epoch)."""
        run, rows, file = mw.Run(self.where(name), self.bg), self.rows(name), self.listed(name)
        if not file.exists():
            file.parent.mkdir(exist_ok=True)
            fam = mw.families(run, self.libs(), cores=True)
            np.savez(file.with_suffix(".new.npz"), **{f"{t}_{k}": v for t, q in enumerate(fam) for k, v in q.items()})
            file.with_suffix(".new.npz").replace(file)
        with np.load(file) as f:
            fam = [{} for _ in run.a[1:]]
            for key in f.files:
                t, k = key.split("_", 1)
                fam[int(t)][k] = f[key] if f[key].ndim else float(f[key])
        sa.turned_on(mw.lives(fam, rows, run.particle), run.particle, LIGHT)
        return run, rows, fam

    def measure(self, name):
        """What is kept of a finished run."""
        run, rows, fam = self.history(name)
        out = dict(particle=_r(run.particle), softening_kpc=_r(1e3 * run.soft), small=small(sa.Small(run, fam, rows)), all=every(fam))
        if name.startswith(ALONE):
            old = self.old[settings(name[len(ALONE):])[0]]
            return dict(out, today={k: old["today"][k] for k in TODAY}, seconds=old["seconds"], steps=old["steps"])
        halo = mw.Halo(run, len(run.a) - 1, rows[-1]["centre"], self.libs())
        now = mc.today(halo)
        log = json.loads((run.folder / "log.json").read_text(encoding="utf8"))
        out.update(today={k: now[k] for k in TODAY},
                   rows=[[_r(r["z"], 4), _r(r["critical"], 5), _r(r["radius_kpc"], 5)] for r in rows], steps=log[-1]["steps"], seconds=_r(log[-1]["total"] - log[BEGIN - 1]["total"], 5))
        if (run.folder / "galaxy.json").exists():
            track = np.array(json.loads((run.folder / "galaxy.json").read_text(encoding="utf8")))
            apart = []
            for r in rows:
                j = int(np.argmin(np.abs(track[:, 0] - r["a"])))
                if abs(track[j, 0] / r["a"] - 1.0) < 1e-6:
                    apart.append([_r(r["z"], 4), _r(1e3 * r["a"] * np.linalg.norm(mw.near(track[j, 1:4] - np.array(r["centre"]))), 3)])
            out["apart_kpc"] = apart
        return out

    def again(self, name, other):
        """Which of the clumps that came into the halo in a run are there today in another run of it: for each one the distance [kpc]
        and the mass [suns] in that run, or None."""
        run, rows, fam = self.history(name)
        s = sa.Small(run, fam, rows)
        two, lines, its = self.history(other)
        _, owner, _ = mw.catalogue(two, len(two.a) - 1, self.libs())
        now = its[-1]
        who = sa.again(s, run, two, owner, now["main"], now["peak"])
        pick = lambda v: [_r(v[k], 4) if k >= 0 else None for k in who]
        return dict(far=pick(now["far"]), mass=pick(now["n"] * two.particle), peak=pick(now["peak"]))

    def middle(self, name, near=20.0):
        """How the matter in the middle of a halo came there. rows : z, and the matter [suns] closer to the middle than the Sun in the run without a
        galaxy and in the one with it, at every epoch since the galaxy began. partner : the heaviest clump since then that ended in the middle, so
        that most of its most bound particles are within `near` kpc today: its largest mass [suns], z at that time, and the mass of the halo itself then"""
        (run, rows, fam), other = self.history(ALONE + name), mw.Run(self.where(name), self.bg)
        centre, out = [{round(r["a"], 9): np.array(r["centre"])[:, None] for r in q} for q in (rows, self.rows(name))], []
        for i in range(BEGIN, len(run.a)):
            a = round(run.a[i], 9)
            if all(a in c for c in centre):
                far = [1e3 * a * np.sqrt((mw.near(q.load(i)[0] - c[a]) ** 2).sum(axis=0)) for q, c in zip((run, other), centre)]
                out.append([_r(1.0 / a - 1.0, 4), *(_r(q.mass[d < ms.SUN].sum(), 4) for q, d in zip((run, other), far))])
        today = 1e3 * np.sqrt(((run.load(len(run.a) - 1, fine=True)[0] - np.array(rows[-1]["centre"])[:, None]) ** 2).sum(axis=0))
        ended = []
        for q in fam[BEGIN - 1:-1]:
            core = np.ma.masked_array(today[q["core"]], q["core"] < 0)
            who = np.flatnonzero((np.ma.median(core, axis=1).filled(np.inf) < near) & (np.arange(len(q["n"])) != q["main"])) if q["main"] >= 0 else []
            if len(who):
                k = who[np.argmax(q["n"][who])]
                ended.append((float(q["n"][k] * run.particle), 1.0 / q["a"] - 1.0, float(q["n"][q["main"]] * run.particle)))
        return dict(rows=out, partner=dict(zip(("mass", "z", "halo"), line(max(ended), 4))) if ended else None)

    def growth(self, name, every=2):
        """The mass within GROWN around the middle of a halo at every second epoch since the galaxy began, as single.growing wants it."""
        run, rows = mw.Run(self.where(name), self.bg), {round(r["a"], 9): r for r in self.rows(name)}
        some = [i for i in range(len(run.a) - 1, BEGIN - 1, -every) if round(run.a[i], 9) in rows][::-1]
        masses = []
        for i in some:
            far = 1e3 * run.a[i] * np.sqrt((mw.near(run.load(i)[0] - np.array(rows[round(run.a[i], 9)]["centre"])[:, None]) ** 2).sum(axis=0))
            masses.append(np.cumsum(np.histogram(far, (0.0, *GROWN), weights=run.mass)[0]))
        a = np.array([run.a[i] for i in some])
        return dict(ago=mw.age(self.bg, 1.0) - mw.age(self.bg, a), a=a, radii=GROWN, masses=np.array(masses))

    def singles(self, name):
        """The clumps that a run has lost and that could hold a galaxy brighter than CLASSICAL, if nothing had happened to it, each by itself on its
        orbit, followed back from its place and speed today to when it came in. who : their numbers in the list. disk, round, grown : what _single has of
        each, in the steady pull of today with the disk of the galaxy, with the same galaxy made round, and with the disk in the pull that grew.
        kept : the same as grown for the clumps in `stayed`, as a test beside what the run has of them"""
        galaxy = settings(name)[1]
        s = Stored(self.kept[name], self.kept[f"{name} in {base(name)}"], galaxy, self.kept["bulk"])
        who = np.flatnonzero(~s.there & np.isfinite(s.high) & (galaxies(s, "all", MAIN, [CLASSICAL])[0] > 0.5))
        pulls = dict(disk=dict(radii=s.radii, mass=s.within, galaxy=galaxy), round=dict(radii=s.radii, mass=s.pull[1]), grown=dict(self.growth(name), galaxy=galaxy))
        these = {**{k: (who, pull) for k, pull in pulls.items()}, "kept": (np.flatnonzero(stayed(s)), pulls["grown"])}
        with ProcessPoolExecutor(max_workers=self.threads) as ex:
            out = {k: list(ex.map(_single, [(s.wide[i], s.swift[i], s.place[:, i], s.speed[:, i], s.turn[i], s.years[i], pull) for i in some])) for k, (some, pull) in these.items()}
        return dict(who=who.tolist(), **out)

    def papers(self):
        """Single clumps around the round halo of Errani & Navarro 2021: as in two of their runs, and some that turn more slowly."""
        with ProcessPoolExecutor(max_workers=self.threads) as ex:
            return list(ex.map(_paper, [(5, slow) for slow in SLOWER] + [(1, single.SLOW)]))

    def pictures(self):
        """Maps of the finest run today without and with the galaxy, seen along the disk. The images go to pictures.json in the store, and what
        belongs to them comes back."""
        lib, maps = self.libs()["clumps"], []
        for name in (ALONE + FINEST, FINEST):
            run, rows, _ = self.history(name)
            x, _ = run.load(len(run.a) - 1)
            p = mw.near(x - np.array(rows[-1]["centre"])[:, None])
            rim = 6.0 * td.LENGTH / 2 ** run.low
            who = np.flatnonzero(np.abs(p).max(axis=0) < HALF + rim)
            p = p[:, who][[0, 2, 1]]                                     # the axis of the disk upwards
            h = np.maximum(cl.widths(p, lib, 48), 2.0 * HALF / PIXELS)
            m = cl.picture(p, h, run.mass[who], HALF, HALF, PIXELS, lib) / (tc.density_of(self.bg) * 2.0 * HALF)
            maps.append(np.log10(np.maximum(m, 1e-4)))
        low, high = (float(v) for v in np.percentile(maps[0], (1.0, 99.95)))
        images = [mc.webp(np.clip((m - low) / (high - low) * 255.0 + 0.5, 0.0, 255.0).astype(np.uint8), mc.QUALITY[1]) for m in maps]
        (self.store / "pictures.json").write_text(json.dumps([base64.b64encode(v).decode("ascii") for v in images]), encoding="ascii", newline="\n")
        return dict(half=HALF, pixels=PIXELS, low=_r(low, 4), high=_r(high, 4), runs=[ALONE + FINEST, FINEST], sha256=hashlib.sha256(b"".join(images)).hexdigest())

    def dates(self, name):
        """Which clumps of a run could have lit up if the first light had come to them at each of DATES."""
        run, rows, fam = self.history(name)
        return {f"{z:g}": [int(v) for v in sa.Small(run, sa.turned_on(fam, run.particle, z), rows).lit] for z in DATES}

    def bulk(self, name, epochs=(0.0, 1.0, 2.0)):
        """Mass within 200 times the critical density, and within the virial density, over that of the bound particles."""
        run = mw.Run(self.where(name), self.bg)
        rows, out = self.old[settings(name[len(ALONE):])[0]]["rows"], []
        for z in epochs:
            i = int(np.argmin(np.abs(np.array(run.a) * (1.0 + z) - 1.0)))
            (critical, virial), many = sa.bulk(run, i, self.libs(), rows)
            out.append(dict(z=_r(1.0 / run.a[i] - 1.0, 4), critical=_r(critical, 4), virial=_r(virial, 4), of=many))
        return out


# -- what follows from the parts -------------------------------------------------------------------------------------
BRIGHT = tuple(float(v) for v in np.arange(-18.0, 0.01, 0.5))         # magnitudes
CLASSICAL = -8.0                             # all satellites brighter than that are known, in every direction
SEEN = -4.0                                  # those that are compared by distance
FAINTER = (-5.0, -2.0)                       # those whose number is compared with the corrected one
FAINTEST = (CLASSICAL, *FAINTER, ss.FAINT)
DRAWN = (5.0, 6.5, ms.SUN, 12.0, 20.0, 30.0, 50.0, 80.0, 120.0, 200.0)                # kpc
NEARER = tuple(float(v) for v in range(10, 301, 10))                  # kpc
CLOSEST = (0.0, 20.0, 50.0, 100.0, 300.0)    # kpc
NEARBY = 50.0                                # kpc
# how the clumps count that a run has lost: not at all; with what the formulas of tides.py leave of their stars, which hold for
# the clumps that it still has too; by the published chance of satellites_sky.lasting; or all of them as if nothing had happened
WAYS = ("still there", "by its orbit", "by chance", "all")
WAY = WAYS[1]
MAIN = "Danieli et al. 2023"                 # the rule that was fitted to satellites, but not to those of the Milky Way
SLOWEST = 2.0                                # time around a clump over that of a round orbit at its nearest distance, up to which the formulas of tides.py were made
SLOWER = (single.SLOW, 2.0, 3.0)             # the same for the clumps in Work.papers
KINDS = ("disk", "round", "grown")           # of the runs in Work.singles
MANY = 300                                   # of a clump that a run should hold well
ENOUGH = 3000                                # particles within the radius of the highest speed that an exact number needs (Errani & Navarro 2021, appendix A)
HEAVY = 3e10                                 # suns, of a clump that friction lets sink
LOST_GAS = math.sqrt(1.0 - ms.BARYONS)       # speeds of rotation in clumps that lost their gas over those in a run of dark matter alone
DRAWS, SEED = 400, 20270101


def galaxies(s, way, rule, than):
    """Chance that each clump of a run is a satellite brighter than the magnitudes `than`: (magnitudes, clumps). way : one of WAYS"""
    return sa.bright(s, rule, than, weight=sa.share(s, {"still there": 0.0, "by chance": 1.0}.get(way)), heavier=s.more, stars=s.stars(rule) if way == WAY else 1.0)


def holding(s):
    """Galaxies brighter than BRIGHT by each rule, for the four ways to count."""
    return {rule: {way: line(np.round(galaxies(s, way, rule, BRIGHT).sum(axis=1), 3), 4) for way in WAYS} for rule in ss.RULES}


def left(alone, beside):
    """Clumps of today within the published shells in runs without and with a galaxy, and their ratio with its error."""
    out = []
    for r in ss.SHELLS:
        a, b = (int(sum(np.sum(s.every < r) for s in some)) for some in (alone, beside))
        ratio = b / a if a else None
        out.append(dict(within=r, alone=a, beside=b, ratio=_r(ratio, 3), error=_r(ratio * math.sqrt(1.0 / a + 1.0 / b), 2) if a and b else None))
    return out


def chance(s, again, finer, least):
    """The published chance beside the same halo with lighter particles, for the clumps that once weighed more than `least`.

    there, again : that the run has, and how many of these the finer one has too. lost : of those that it has lost, how many the finer one
    still has (kept), and how many should be there by the chance, with the spread of that number. The same for the half whose orbits
    lead nearest to the middle, and for the other half. finer : the clumps above that mass that the finer run has, those that it has
    lost in its turn, and how many of these should be there by the same chance"""
    found_ = np.array([v is not None for v in again["far"]])
    odds = lambda r: np.where(r.torn, 0.0, ss.lasting(r.a_in))[~r.there & (r.peak >= least)]
    sums = lambda hope: dict(expected=_r(hope.sum(), 3), spread=_r(math.sqrt(np.sum(hope * (1.0 - hope))), 2))
    gone, heavy = ~s.there & (s.peak >= least), s.there & (s.peak >= least)
    kept, hope, low, theirs = found_[gone], odds(s), s.low[gone], odds(finer)
    some = lambda q: dict(of=int(q.sum()), kept=int(kept[q].sum()), **sums(hope[q]))
    return dict(there=int(heavy.sum()), again=int((heavy & found_).sum()), lost=some(np.ones(len(kept), bool)), near=some(low < np.median(low)), far=some(low >= np.median(low)),
                middle=_r(np.median(low), 3), finer=dict(there=int((finer.there & (finer.peak >= least)).sum()), lost=len(theirs), **sums(theirs)))


def formula(s, again, finer, least):
    """The formulas for tides beside the same halo with lighter particles, for the clumps that once weighed more than `least`.

    enough : mass of cl.LEAST of the lighter particles, the least that the finer run can find. lost : of those that the run has lost,
    how many should weigh more than that by the formulas (left), how many of these the finer run has (both), and how many others
    (missed). ratio : their mass by the formulas over that in the finer run, as marks. together : how many clumps with more than that
    each of the two runs has and should have, if its lost ones weigh what the formulas leave"""
    found_, mass = np.array([v is not None for v in again["far"]]), np.array([v or math.nan for v in again["mass"]])
    enough = cl.LEAST * finer.particle
    gone, heavy = (lambda r: ~r.there & (r.peak >= least)), (lambda r: r.peak * r.formula >= enough)
    both = gone(s) & found_
    count = lambda r: dict(there=int((r.there & (r.peak >= least) & (r.mass >= enough)).sum()), left=int((gone(r) & heavy(r)).sum()))
    return dict(enough=_r(enough), lost=dict(of=int(gone(s).sum()), left=int((gone(s) & heavy(s)).sum()), both=int((both & heavy(s)).sum()), missed=int((both & ~heavy(s)).sum())),
                ratio=marks((s.peak * s.formula / mass)[both], np.ones(both.sum())) if both.any() else None, together=dict(here=count(s), finer=count(finer)))


def stayed(s):
    """The clumps that a run still has and that came near the middle once at least."""
    return s.there & (s.orbits >= 1.0) & (s.far < ss.REACH)


def weighed(s):
    """Mass by the formulas over that in the run, for the clumps in `stayed`: marks, and how many there are."""
    q = stayed(s)
    return dict(of=int(q.sum()), ratio=marks((s.peak * s.formula / s.mass)[q], np.ones(q.sum())))


def singles(pairs):
    """What the formulas leave of the clumps in Work.singles beside what is left of each by itself. pairs : (finished run, its part), one for each halo.

    of : how many there are. slow : how many of them turn more slowly than the clumps for which the formulas were made. few : of how many something is
    left in the pull that grew, but with fewer particles than an exact number needs. ratio : mass left over that by the formulas, for the `more` of which these
    leave more than a hundredth, and beside : that around a round galaxy and that in the pull that grew over that with the disk, all as marks.
    bright : galaxies brighter than CLASSICAL in the whole halo with each of these numbers, and lost : in these clumps
    kept : for the clumps in `stayed` the mass by the formulas and that of the clump by itself over that in the run, as marks, and the same for those with
    at least MANY particles"""
    rows, bright, gone, kept = [], {}, {}, []
    for s, part in pairs:
        who, runs = np.array(part["who"], int), {k: np.array(part[k], float).reshape(-1, 3) for k in (*KINDS, "kept")}
        q = stayed(s)
        kept += list(zip(s.peak[q] * s.formula[q] / s.mass[q], runs["kept"][:, 2] / s.mass[q], s.mass[q] / s.particle))
        for k in ("formula", *KINDS):
            core = s.core.copy()
            if k in runs:
                core[who] = runs[k][:, 0]
            v = sa.bright(s, MAIN, [CLASSICAL], weight=sa.share(s, None), heavier=s.more, stars=s.stars(MAIN, core))[0]
            bright[k], gone[k] = bright.get(k, 0.0) + v.sum(), gone.get(k, 0.0) + v[who].sum()
        rows += [(s.slow[k], s.core[k], runs["grown"][i, 1], *(runs[q][i, 0] for q in KINDS)) for i, k in enumerate(who)]
    slow, old, many, *run = np.array(rows, float).reshape(-1, 3 + len(KINDS)).T
    run = dict(zip(KINDS, run))
    each = lambda v, w, q: marks(v[q] / w[q], np.ones(q.sum())) if q.any() else None
    by, alone, size = np.array(kept, float).reshape(-1, 3).T
    beside = lambda q: dict(of=int(q.sum()), formula=each(by, np.ones(len(by)), q), alone=each(alone, np.ones(len(by)), q))
    return dict(of=len(rows), slow=int((slow > SLOWEST).sum()), few=int(((many > 0) & (many < ENOUGH)).sum()), more=int((old > 0.01).sum()),
                ratio={k: each(v, old, old > 0.01) for k, v in run.items()}, beside={k: each(run[k], run["disk"], (run["disk"] > 0.01) & (run[k] > 0.01)) for k in KINDS[1:]},
                bright={k: _r(v, 4) for k, v in bright.items()}, lost={k: _r(v, 4) for k, v in gone.items()},
                kept=dict(beside(size > 0), many=beside(size >= MANY)))


def entered(pairs):
    """How far today's orbits of the lost clumps lead out, over the edge of the halo when they came in: marks, for those that once weighed less than HEAVY and
    for the heavier ones, and how many these are. pairs : (finished run, its rows), one for each halo."""
    out, peak = [], []
    for s, rows in pairs:
        z, _, edge = np.array(sorted(rows, reverse=True), float).T
        q = ~s.there & np.isfinite(s.high)
        out.append(s.high[q] / np.interp(s.a_in[q], 1.0 / (1.0 + z), edge))
        peak.append(s.peak[q])
    out, peak = np.concatenate(out), np.concatenate(peak)
    return {k: dict(of=int(q.sum()), out=marks(out[q], np.ones(q.sum())) if q.any() else None) for k, q in (("light", peak < HEAVY), ("heavy", peak >= HEAVY))}


def drawn(alone, beside, galaxy):
    """Matter within some distances in the run with a galaxy over that in the one without, next to the published formula for how the weight
    of a galaxy draws the dark matter in, and the speed of rotation at the place of the Sun."""
    r = np.array(DRAWN)
    at = lambda s: np.exp(np.interp(np.log(r), np.log(s.radii), np.log(np.maximum(s.within, 1.0))))
    a, b, stars = at(alone), at(beside), galaxy.within(r)
    # here the gas that belongs to the dark matter stays with it, and the galaxy comes on top
    formula = ms.drawn_in(1.0, ms.BARYONS * a + stars, ms.BARYONS * a)
    sun = list(DRAWN).index(ms.SUN)
    return dict(radius=line(r, 4), run=line(b / a, 4), formula=line(formula, 4), speed=line(np.sqrt(ms.G * ((1.0 - ms.BARYONS) * b + stars) / r), 4), at_sun=_r(math.sqrt(ms.G * ((1.0 - ms.BARYONS) * b + stars)[sun] / ms.SUN), 4))


def merged(part, galaxy, few=4):
    """Whether the run keeps to that formula through time, from Work.middle.

    step : by how much the matter closer to the middle than the Sun rose at the date at which it changed most for good, in the run without a galaxy,
    and ago, the last epoch before that and the first one after [billion years]. before, since : matter in the run over that by the formula, as marks over
    the epochs. partner : heaviest clump that ended in the middle over the halo itself. unmoved : the value for since if what came in at that date were not drawn in at all"""
    bg, (z, alone, beside) = tc.setting(), np.array(part["rows"], float).T
    a = 1.0 / (1.0 + z)
    formula = ms.drawn_in(1.0, ms.BARYONS * alone + np.array([galaxy.within([ms.SUN], v)[0] for v in a]), ms.BARYONS * alone)
    over, m = beside / alone / formula, np.log(alone)
    off = lambda q: np.abs(q - np.median(q)).sum()
    k = few + int(np.argmin([off(m[:k]) + off(m[k:]) for k in range(few, len(m) - few + 1)]))
    step = math.exp(np.median(m[k:]) - np.median(m[:k]))
    some = lambda q: marks(q, np.ones(len(q)))
    before, old = some(over[1:k]), min(1.0 / step, 1.0)                  # at the first epoch the galaxy has only just begun
    return dict(ago=line([mw.age(bg, 1.0) - mw.age(bg, v) for v in a[k - 1:k + 1]], 3), step=_r(step, 3), before=before, since=some(over[k:]), partner=_r(part["partner"]["mass"] / part["partner"]["halo"], 2) if part["partner"] else None,
                unmoved=_r(old * before[1] + (1.0 - old) / np.median(formula[k:]), 3))


def known(s, draws=DRAWS):
    """The known satellites: place around the centre [kpc], the speed of rotation that holds their stars [km/s] at the radius of half their
    light, and where their motion leads them in the pull of a run, as the middle and the 16 and 84% marks of draws from the errors."""
    k, rng, out = ss.known(), np.random.default_rng(SEED), []
    wide = {n: 0.5 * np.nan_to_num(k[f"{n}_em"] + k[f"{n}_ep"]) for n in ("distance", "v", "pmra", "pmdec")}
    place = ss.placed(k["ra"], k["dec"], k["distance"])
    for i, name in enumerate(k["name"]):
        row = dict(name=name, light=_r(k["M_V"][i], 4), far=_r(k["far"][i], 4), place=line(place[:, i], 4), half_kpc=_r(4.0 / 3.0 * k["half_pc"][i] / 1e3, 3),
                   turn=[None if name in ss.UNSETTLED else _r(ss.turning(k[c][i]), 4) for c in ("sigma", "sigma_em", "sigma_ep")])
        if np.isfinite([k[c][i] for c in ("v", "pmra", "pmdec")]).all():
            q = {c: k[c][i] + wide[c][i] * np.concatenate([[0.0], rng.standard_normal(draws)]) for c in wide}
            x, v = ss.placed(np.full(draws + 1, k["ra"][i]), np.full(draws + 1, k["dec"][i]), np.maximum(q["distance"], 1.0), q["v"], q["pmra"], q["pmdec"])
            far, along, across = sa.split(x, v)
            low, high = sa.turns(far, along, across, *s.pull)
            row.update(speed=_r(math.hypot(along[0], across[0]), 4), low=line(np.percentile(low[1:], (16.0, 50.0, 84.0)), 4), high=_r(float(np.median(high[1:])), 4))
        out.append(row)
    return out


def suns(magnitude):
    """Light of so many suns, in words with two digits."""
    return f"{float(f'{10.0 ** (0.4 * (ss.OURS - magnitude)):.2g}'):,.0f}"


def sigmas(share):
    """Distance in sigmas of a Gaussian of a value below which this share of the others lies."""
    from scipy.stats import norm
    return float(norm.isf(max(min(share, 1.0 - share), 1e-6)))


def marks(values, weight, at=(0.16, 0.5, 0.84)):
    """Values below which these shares of the weight lie."""
    order = np.argsort(values)
    c = np.cumsum(np.asarray(weight)[order])
    return line(np.asarray(values)[order][np.minimum(np.searchsorted(c, np.array(at) * c[-1]), len(c) - 1)], 4)


def satellites(s):
    """Every clump of a run as a satellite by the rule MAIN: its magnitude today, and before tides took stars from it, the shares of its mass and of its
    stars that the formulas leave, the published chance that it is there, its speed of rotation [km/s] at the radius of half its light (by the measured
    sizes, with the softening taken out and the gas lost), the closest and the farthest distance of its orbit [kpc], the time since it came in
    [billion years] and the orbits since then. None for the light of those with less than one sun of stars, and for speeds in clumps that the run has lost."""
    bg, stay = tc.setting(), s.stars(MAIN)
    before = ss.RULES[MAIN][0](s.peak * s.more, 1.0 / s.a_in - 1.0)
    stars = before + np.log10(np.maximum(stay, 1e-12))
    light = ss.brightness(np.maximum(stars, 0.0))
    half = 4.0 / 3.0 * ss.size(light) / 1e3
    turn = LOST_GAS * sa.rotation(half, s.top, s.at, s.soft)
    some = lambda v, ok, digits=4: [_r(q, digits) if t else None for q, t in zip(v, ok)]
    return dict(light=some(light, stars > 0.0), before=line(ss.brightness(before), 4), left=line(s.left, 3), stars=line(stay, 3), chance=line(sa.share(s), 4), turn=some(turn, s.there & (stars > 0.0)),
                half_kpc=some(half, stars > 0.0, 3), low=line(s.low, 4), high=line(s.high, 4), ago=line(mw.age(bg, 1.0) - mw.age(bg, s.a_in), 4), orbits=line(s.orbits, 3))


def spared(pairs, kept, galaxy):
    """Clumps that the runs without a galaxy have today, by how near to the middle their orbits would lead them if the galaxy pulled
    too, and how many of them the same runs with a galaxy have."""
    low, have = [], []
    for n, (alone, _) in pairs.items():
        mine = alone.there & (alone.far < ss.REACH)
        low.append(sa.turns(*sa.split(alone.place[:, mine], alone.speed[:, mine]), alone.radii, alone.within + galaxy.within(alone.radii))[0])
        have.append(np.array([v is not None for v in kept[n]["far"]])[mine])
    low, have = np.concatenate(low), np.concatenate(have)
    return [dict(low=a, high=b, of=int(q.sum()), kept=int(have[q].sum())) for a, b in zip(CLOSEST, CLOSEST[1:]) for q in ((low >= a) & (low < b),)]


def distances(s, known):
    """Share of the satellites that are within the distances NEARER, and share of those whose orbits lead there, for the ones brighter than
    SEEN of a run in all WAYS to count, and for the known ones brighter than CLASSICAL, which are all known."""
    share = lambda v, w: line([w[v <= r].sum() / w.sum() for r in NEARER], 3)
    out = dict(radius=line(NEARER), far={}, low={}, number={})
    for way in WAYS:
        w = galaxies(s, way, MAIN, [SEEN])[0]
        out["far"][way], out["low"][way], out["number"][way] = share(s.far, w), share(s.low, w), _r(w.sum(), 4)
    real = [r for r in known if r["light"] < CLASSICAL and "low" in r]
    out["far"]["known"], out["low"]["known"] = (share(np.array(v), np.ones(len(real))) for v in ([r["far"] for r in real], [r["low"][1] for r in real]))
    return dict(out, tan=line(ms.nearer(np.array(NEARER)), 4))


def found(than, reach=ss.REACH):
    """Number of known satellites brighter than the magnitudes `than`."""
    k = ss.known()
    return [int(np.sum((k["M_V"] < v) & (k["far"] <= reach))) for v in than]


def alike(sats, known):
    """Mean speed of rotation that holds the stars of the satellites brighter than CLASSICAL, in a run and around the Milky Way, each with
    its error in log10 and out of how many."""
    def mean(v):
        v = np.log10([q for q in v if q is not None])
        return dict(speed=_r(10.0 ** v.mean(), 4), error=_r(v.std(ddof=1) / math.sqrt(len(v)), 3), of=len(v))
    return dict(here=mean([v for v, m in zip(sats["turn"], sats["light"]) if m is not None and m < CLASSICAL]), there=mean([r["turn"][0] for r in known if r["light"] < CLASSICAL]))


def flatness(runs, draws=DRAWS):
    """How flat the brightest satellites lie around the middle, as many of them as are known to be brighter than CLASSICAL: shortest over longest axis
    of the known ones, with the error from their distances, and of the halos, in draws from the scatter of the rule MAIN. share : of such halos
    that would be as flat as the known ones, by the mean of these and the scatter between them (Student's t). random : the known ones with
    the same distances in random directions, and the share of these that are as flat"""
    from scipy.stats import t
    rng, k = np.random.default_rng(SEED + 1), ss.known()
    bright = k["M_V"] < CLASSICAL
    ra, dec, far, wide = (k[c][bright] for c in ("ra", "dec", "distance", "distance_ep"))
    there = [sa.flat(ss.placed(ra, dec, far + wide * e)) for e in (np.zeros(len(far)), *rng.standard_normal((draws, len(far))))]
    u = rng.standard_normal((100 * draws, 3, len(far)))
    loose = sa.flat(u * (k["far"][bright] / np.sqrt((u ** 2).sum(axis=1)))[:, None])
    halos = {}
    for n in HALOS:
        if n == SAME:                                                    # the finest run is of this halo
            continue
        s, here = runs[n], []
        middle, scatter, _, _ = ss.RULES[MAIN]
        stars = np.where(sa.share(s, None) > 0.0, middle(s.peak * s.more, 1.0 / s.a_in - 1.0) + np.log10(np.maximum(s.stars(MAIN), 1e-12)), -99.0)
        for _ in range(draws):
            who = np.argsort(-stars - scatter(s.peak) * rng.standard_normal(len(stars)))[:len(far)]
            here.append(sa.flat(s.place[:, who]))
        halos[n] = marks(here, np.ones(draws))
    middle = [v[1] for v in halos.values()]
    wide = np.std(middle, ddof=1)
    return dict(of=len(far), known=_r(there[0], 3), error=_r(np.std(there[1:]), 2), halos=halos, mean=_r(np.mean(middle), 3), scatter=_r(wide, 3),
                share=_r(t.cdf((there[0] - np.mean(middle)) / (wide * math.sqrt(1.0 + 1.0 / len(middle))), len(middle) - 1), 3),
                random=marks(loose, np.ones(len(loose))), random_share=_r(np.mean(loose <= there[0]), 3))


def beside_others(res):
    """The satellites of the finest run with a galaxy next to those of the Milky Way, and what the galaxy does next to published
    runs. test : whether the rule or the run was not made for this"""
    rows = []

    def add(what, unit, kind, here, there, low, high, sigma, source, note="", test=True):
        """low, high : one sigma below and above"""
        rows.append(dict(what=what, unit=unit, kind=kind, here=_r(here, 4), there=_r(there, 4), low=_r(low, 4), high=_r(high, 4), sigma=_r(sigma, 3), source=source, note=note, test=test))
    mean, scatter = ss.beside()
    for r, m, d, q in zip(ss.SHELLS, mean, scatter, res["galaxy"]["together"]):
        if q["error"]:
            add(f"Clumps that the galaxy leaves within {r:.0f} kpc", "", "published runs", q["ratio"], m, m - d, m + d, abs(q["ratio"] - m) / math.hypot(d, q["error"]), ss.PAPERS["Kelley et al. 2019"],
                "Number with the galaxy over number without it, in all pairs of runs together.")
    i = BRIGHT.index(CLASSICAL)
    here = res["numbers"][FINEST][MAIN][WAY]
    many = found([CLASSICAL])[0]
    low, high = (float(q) for q in mc.scatter(here[i], ms.SPREAD).interval(0.6827))
    others = [res["numbers"][FINEST][r][WAY][i] for r in ss.RULES if r != MAIN]
    add(f"Satellites brighter than {suns(CLASSICAL)} suns", "", "Milky Way", round(here[i], 1), many, many - math.sqrt(many), many + math.sqrt(many), mc.odds(many, here[i], ms.SPREAD), ss.PAPERS["Pace 2025"],
        f"Magnitude {CLASSICAL:.0f}. By the rule of {MAIN}, which lets two of three such halos have {low:.0f} to {high:.0f}. The other rules give {min(others):.0f} to {max(others):.0f}.")
    four = [res["numbers"][n][MAIN][WAY][i] for n in HALOS if n != SAME]
    mean_, finer = sum(four) / len(four), 100.0 * (res["detail"]["with"][MAIN][WAY] - 1.0)
    add(f"Satellites brighter than {suns(CLASSICAL)} suns, mean of four halos", "", "Milky Way", round(mean_, 1), many, many - math.sqrt(many), many + math.sqrt(many), mc.odds(many, mean_, ms.SPREAD), ss.PAPERS["Pace 2025"],
        f"The four have {', '.join(f'{v:.0f}' for v in four[:-1])} and {four[-1]:.0f}. This halo is the first of them. The others were run with particles 8 times heavier, for which this halo has {abs(finer):.0f}% {'fewer' if finer >= 0.0 else 'more'}.")
    total, below, above = ss.TOTAL["Tan et al. 2025"]
    for m in FAINTER:
        v, there = here[BRIGHT.index(m)], float(ss.counted(m))
        d = math.sqrt(there + (0.5 * (below + above) / total * there) ** 2 + (ms.SPREAD * v) ** 2)
        add(f"Satellites brighter than {suns(m)} suns", "", "Milky Way", round(v, 1), there, there * (1.0 - below / total), there * (1.0 + above / total), abs(v - there) / d, ss.PAPERS["Tan et al. 2025"],
            f"Magnitude {m:.0f}. By the rule of {MAIN}. Around the Milky Way with those that nobody can have seen yet, worked out from how well the surveys find them.")
    q, at = res["distances"], NEARER.index(100.0)
    core, low, high = ms.THINNING
    share, many = q["far"][WAY][at], q["number"][WAY]
    there, few, more = (float(ms.nearer(100.0, c)) for c in (core, core + high, core - low))
    err = math.hypot(more - there if share > there else there - few, math.sqrt(share * (1.0 - share) / many))
    add("Share of the satellites within 100 kpc", "", "Milky Way", share, there, few, more, abs(share - there) / err, ss.PAPERS["Tan et al. 2025"], f"Of those within 300 kpc. Here those brighter than {suns(SEEN)} suns.")
    at, real = NEARER.index(NEARBY), sum(r["light"] < CLASSICAL and "low" in r for r in res["known"])
    share, there = q["low"][WAY][at], q["low"]["known"][at]
    err = math.sqrt(there * (1.0 - there) / real)
    add(f"Share of the satellites that come within {NEARBY:.0f} kpc", "", "Milky Way", share, there, there - err, there + err, abs(share - there) / math.hypot(err, math.sqrt(share * (1.0 - share) / many)),
        ss.PAPERS["Pace 2025"], f"The {real} brightest known ones, and here those brighter than {suns(SEEN)} suns. Worked out from their motion today, for both in the same steady pull.")
    q = res["alike"]
    add("Speed that holds their stars", "km/s", "Milky Way", q["here"]["speed"], q["there"]["speed"], *(q["there"]["speed"] * 10.0 ** (f * q["there"]["error"]) for f in (-1.0, 1.0)),
        abs(math.log10(q["here"]["speed"] / q["there"]["speed"])) / math.hypot(q["here"]["error"], q["there"]["error"]), ss.PAPERS["Pace 2025"],
        f"Mean of those brighter than {suns(CLASSICAL)} suns, at the radius of half their light. Here only the {q['here']['of']} that the run still has.")
    q = res["flatness"]
    add(f"Flatness of the {q['of']} brightest", "", "Milky Way", q["mean"], q["known"], q["known"] - q["error"], q["known"] + q["error"], sigmas(q["share"]), ss.PAPERS["Pace 2025"],
        f"Shortest over longest axis of their places. Here the mean of the four halos, which have {' and '.join(', '.join(f'{v[1]:.2f}' for v in q['halos'].values()).rsplit(', ', 1))}. The distance follows from the scatter between them. "
        f"In random directions {100.0 * q['random_share']:.1f}% would lie as flat as around the Milky Way.")
    return rows


def compare(parts):
    """Everything that follows from the finished parts."""
    of = lambda a, b: parts["again"][f"{a} in {b}"]
    galaxy = {n: None if n.startswith(ALONE) else settings(n)[1] for n, q in parts.items() if "small" in q}
    stored = lambda n, denser=0.0: Stored(parts[n], None if n.startswith(ALONE) else of(n, base(n)), galaxy[n], parts["bulk"], denser)
    runs, res = {n: stored(n) for n in galaxy}, {}
    best, pairs = runs[FINEST], {n: (runs[ALONE + n], runs[n]) for n in HALOS}
    res["galaxy"] = dict(each={n: left([a], [b]) for n, (a, b) in pairs.items()}, together=left(*([q[i] for q in pairs.values()] for i in (0, 1))),
                         published=dict(zip(("mean", "scatter"), (line(v, 4) for v in ss.beside()))), spared=spared(pairs, {n: of(ALONE + n, n) for n in HALOS}, galaxy[FINEST]))
    res["drawn"] = {n: drawn(*pairs[n], galaxy[n]) for n in HALOS}
    res["merged"] = {n: merged(parts["middle"][n], galaxy[n]) for n in HALOS}
    res["least"] = least = {n: _r(sa.KEEP * runs[n].particle) for n in HALOS}
    two = dict(without=(ALONE + SAME, ALONE + FINEST), **{"with": (SAME, FINEST)})
    res["chance"], res["formula"] = ({k: test(runs[a], of(a, b), runs[b], least[SAME]) for k, (a, b) in two.items()} for test in (chance, formula))
    res["single"] = {n: singles([(runs[n], parts["single"][n])]) for n in HALOS}
    res["singles"] = singles([(runs[n], parts["single"][n]) for n in HALOS if n != SAME])
    res["entered"] = entered([(runs[n], parts[n]["rows"]) for n in HALOS if n != SAME])
    res["weighed"] = {n: weighed(s) for n, s in runs.items() if n.removeprefix(ALONE) in HALOS}
    res["numbers"] = {n: holding(s) for n, s in runs.items()}
    i = BRIGHT.index(CLASSICAL)
    # how many more bright satellites a halo has if its particles are eight times lighter, and if its clumps were denser or looser before
    res["detail"] = {k: {r: {way: _r(res["numbers"][b][r][way][i] / res["numbers"][a][r][way][i], 3) for way in WAYS[1:]} for r in ss.RULES} for k, (a, b) in two.items()}
    res["denser"] = {n: line([galaxies(stored(n, d), WAY, MAIN, [CLASSICAL]).sum() for d in (-ms.SCATTER, 0.0, ms.SCATTER)], 4) for n in HALOS}
    res["sky"] = dict(known=found(BRIGHT), counted=line(ss.counted(np.array(BRIGHT)), 4), total=ss.TOTAL["Tan et al. 2025"],
                      complete={r: {n: line(sa.complete(r, BRIGHT, least[n], heavier=1.08), 3) for n in (FINEST, SAME)} for r in ss.RULES})
    res["satellites"] = satellites(best)
    res["known"] = known(best)
    res["distances"] = distances(best, res["known"])
    sky = [(r["low"][1], r["light"]) for r in res["known"] if "low" in r]
    res["closest"] = {f"{m:g}": dict({way: marks(best.low, galaxies(best, way, MAIN, [m])[0]) for way in WAYS}, known=marks([v for v, light in sky if light < m], np.ones(sum(light < m for _, light in sky))))
                      for m in (CLASSICAL, SEEN)}
    res["alike"] = alike(res["satellites"], res["known"])
    res["flatness"] = flatness(runs)
    res["changes"] = {n: dict(mass=_r(parts[n]["today"]["mass"] / parts[SAME]["today"]["mass"], 4), there=int(runs[n].there.sum()), of=len(runs[n]), clumps=left([runs[ALONE + SAME]], [runs[n]]),
                              bright={way: res["numbers"][n][MAIN][way][i] for way in WAYS[1:]}, again=sum(v is not None for v in of(n, base(n))["far"][:int(runs[n].there.sum())])) for n in (SAME, *CHANGES)}
    # those that were ever heavy enough to light up, among the clumps that are there and among the lost ones that still have stars for the faintest satellite
    faint = {n: galaxies(runs[n], WAY, MAIN, [ss.FAINT])[0] for n in HALOS}
    res["lit"] = {n: dict(there=int(np.sum(q.lit & q.there & (q.far < ss.REACH))), of=int(np.sum(q.there & (q.far < ss.REACH))), lost=_r(faint[n][q.lit & ~q.there].sum(), 4), of_lost=_r(faint[n][~q.there].sum(), 4))
                  for n in HALOS for q in (runs[n],)}
    # and how many of the satellites of the finest run that leaves, by the date at which the first light came
    shine = galaxies(best, WAY, MAIN, FAINTEST)
    res["dates"] = [dict(z=float(z), left=line(shine[:, np.array(lit, bool)].sum(axis=1), 4)) for z, lit in parts["dates"].items()]
    res["beside"] = beside_others(res)
    return res


# -- the parts of the check --------------------------------------------------------------------------------------------
def check(files, before, store, threads, only=None):
    w, parts = Work(files, before, store, threads), {}
    wanted = lambda n: not only or n in only
    for name in (*HALOS, *CHANGES):
        if wanted(name):
            if name not in w.kept:
                w.march(name)
            parts[name] = w.part(name, lambda: w.measure(name))
        if name in HALOS and wanted(ALONE + name):
            parts[ALONE + name] = w.part(ALONE + name, lambda: w.measure(ALONE + name))
    if wanted("bulk"):
        parts["bulk"] = w.part("bulk", lambda: w.bulk(ALONE + FINEST))
    if wanted("again"):
        pairs = [(ALONE + SAME, ALONE + FINEST), (SAME, FINEST), *((ALONE + n, n) for n in HALOS), *((n, base(n)) for n in (*HALOS, *CHANGES))]
        parts["again"] = {f"{a} in {b}": w.part(f"{a} in {b}", lambda: w.again(a, b)) for a, b in pairs}
    if wanted("middle"):
        parts["middle"] = {n: w.part(f"middle of {n}", lambda: w.middle(n)) for n in HALOS}
    if wanted("dates"):
        parts["dates"] = w.part("dates of the first light", lambda: w.dates(FINEST))
    if wanted("single"):
        parts["single"] = {n: w.part(f"single clumps of {n}", lambda: w.singles(n)) for n in HALOS}
        parts["paper"] = w.part("single clumps as in the paper", w.papers)
    pictures = w.part("pictures", w.pictures) if wanted("pictures") else None
    if only:
        return None
    return dict(record="satellites_check",
                settings=dict(begin=BEGIN, halos={n: q[0] for n, q in HALOS.items()}, changes=list(CHANGES), light=LIGHT, keep=sa.KEEP, reach=ss.REACH, main=MAIN, way=WAY,
                              galaxy=dict(mass=gx.MASS, pieces=gx.PIECES, growth=gx.GROWTH, widens=gx.WIDENS, late=gx.LATE), before=mc.RECORD),
                environment=dict(python=platform.python_version(), system=platform.platform(), numpy=np.__version__, halos=ha.digest(), clumps=cl.digest(), galaxy=gx.digest()),
                pictures=pictures, parts=parts, results=compare(parts))


def replay(out, rtol=1e-3):
    """Work out once more what follows from the stored runs."""
    res = read(out / RECORD)
    tc._same(res["results"], json.loads(json.dumps(compare(res["parts"]))), rtol, "results")
    return res


def report(res):
    q = res["results"]
    for r in q["beside"]:
        print(f"{r['what']}: {r['here']} here, {r['there']} ({r['low']} to {r['high']}) {r['kind']}, {r['sigma']} sigma")
    for n, v in q["numbers"].items():
        print(f"{n}: brighter than {CLASSICAL:.0f} by {MAIN}: " + ", ".join(f"{way} {m[BRIGHT.index(CLASSICAL)]}" for way, m in v[MAIN].items()))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=Path("runs"))
    for name in ("before", "halos", "clumps", "galaxy", "store"):
        ap.add_argument(f"--{name}", type=Path)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--only", nargs="*", help="work out these parts and stop")
    ap.add_argument("--replay", action="store_true")
    args = ap.parse_args()
    if args.replay:
        report(replay(args.out))
        return
    files = {n: str(getattr(args, n).resolve(strict=True)) for n in ("halos", "clumps", "galaxy")}
    res = check(files, args.before.resolve(strict=True), args.store.resolve(), args.threads, args.only)
    if res:
        write(args.out / RECORD, res)
        report(res)


if __name__ == "__main__":
    main()
