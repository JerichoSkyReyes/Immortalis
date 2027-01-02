"""One halo like the Milky Way's into which a clump as heavy as the Large Magellanic Cloud's is falling, in the finest detail and
carried on past today.
"""
import argparse
import base64
import hashlib
import json
import math
from pathlib import Path
import platform

import numpy as np

from . import clumps as cl
from . import companion as co
from . import galaxy as gx
from . import halos as ha
from . import milky_way as mw
from . import milky_way_check as mc
from . import milky_way_sky as ms
from . import satellites as sa
from . import satellites_check as sc
from . import satellites_sky as ss
from . import today_check as tc
from . import tree
from . import zoom as zo
from .milky_way_check import _r, line
from .qualification import read, write

RECORD = "companion_check.json"
HALO = 5724                                  # of the box of today.py
BEGIN = sc.BEGIN                             # epoch at which the galaxy begins, z = 3
FINEST, COARSER, ALONE = "finest", "coarser", sc.ALONE
HIGH, LOW = 12, 7                            # lattices of the lightest and of the heaviest particles of the finest run
AFTER = tuple(round(0.1 * k, 1) for k in range(1, 16))               # billion years after today
SINCE = 3.1                                  # billion years before today from which on every epoch is measured
MAGS = (sc.CLASSICAL, -5.0, sc.SEEN, -2.0, ss.FAINT)                 # magnitudes
INSIDE = (50.0, 100.0, 300.0)                # kpc
SHELLS = (10.0, 20.0, 30.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0, 160.0, 200.0, 250.0, 300.0)             # kpc
REST = (40.0, 120.0)                         # kpc, between which the speed of the Milky Way's outer stars against it was measured
SHOWN, FAINTER = 2.2, -2.0                   # of the maps: billion years before today from which on there is one of every epoch, and the magnitude of the faintest marks
QUALITY = 60
HALF, PIXELS = 300.0, 448                    # of the maps: half the width and half the depth [kpc]


class Work(mc.Work):
    """Runs and finished parts in the folder `store`. before : store of milky_way_check.py. record : satellites_check.json"""

    def __init__(self, files, before, store, threads, record=Path("runs") / sc.RECORD):
        super().__init__(files, None, store, threads)
        old = read(record)
        self.before, self.bulk = before, old["parts"]["bulk"]
        # what satellites_check.py found for the same halo in the coarser run, and how flat the brightest lie in its four halos
        self.earlier = dict(mass=old["parts"][f"halo {HALO}"]["today"]["mass"], radius_kpc=old["parts"][f"halo {HALO}"]["today"]["radius_kpc"], number=[old["results"]["numbers"][f"halo {HALO}"][sc.MAIN][sc.WAY][sc.BRIGHT.index(m)] for m in MAGS],
                            particles=old["parts"][f"halo {HALO}"]["all"]["particles"], flatness=old["results"]["flatness"])
        rows = [json.loads(r) for r in (before / "parts.jsonl").read_text(encoding="utf8").splitlines()]
        self.old = {r["name"]: r["result"] for r in rows}
        self.place = next(q["place"] for q in self.old["choice"]["halos"] if q["halo"] == HALO)
        self.held = {}                                                 # what was read or worked out once, by the name of a run

    # -- runs ------------------------------------------------------------------------------------------------------------
    def where(self, name):
        return self.before / "runs" / f"halo_{HALO}" if name == ALONE + COARSER else self.folder(name)

    def region(self):
        """Where the matter around the halo of today comes from, as in milky_way_check.py."""
        name = f"try {HALO}"
        first = mw.Run(self.before / "runs" / name.replace(" ", "_"), self.bg)
        x, _ = first.load(len(first.a) - 1, fine=True)
        far = np.sqrt(((x - np.array(self.old[name]["today"]["centre"])[:, None]) ** 2).sum(axis=0))
        return zo.filled(first.origin[:, far < mc.AROUND], first.high, mc.GROW[first.high])

    def march(self, name):
        folder, say = self.where(name), lambda s: print("  ", name, s, flush=True)
        if (folder / "done.json").exists():
            return
        epochs = mc.scales(mc.Z_MAPS)
        if name.startswith(ALONE):
            self.start(name, self.region(), mc.TRIES["high"], HIGH, LOW)
            mw.follow(folder, epochs, self.bg, tree.library(self.files["tree"], self.threads), threads=self.threads, say=say)
            return
        other = self.where(ALONE + name)
        with np.load(other / f"{BEGIN:03d}.npz") as f:
            a = float(f["a"])
        centre = next(r["centre"] for r in self.ancestors(ALONE + name) if abs(r["a"] / a - 1.0) < 1e-6)
        gx.follow(folder, other, BEGIN, np.array(centre), epochs + [co.later(self.bg, t) for t in AFTER], self.bg, gx.library(self.files["galaxy"], self.threads),
                  gx.Galaxy(), threads=self.threads, say=say, **({} if name == FINEST else dict(mesh=128)))

    # -- the halo and its clumps at every epoch ---------------------------------------------------------------------------
    def listed(self, name, what):
        file = self.store / "clumps" / f"{name.replace(' ', '_').replace(',', '')}{what}"
        file.parent.mkdir(exist_ok=True)
        return file

    def ancestors(self, name):
        """The main ancestor of the halo of a run without a galaxy at every epoch."""
        file = self.listed(name, ".json")
        if not file.exists():
            run = mw.Run(self.where(name), self.bg)
            file.write_text(json.dumps(mw.ancestors(run, run.moved(self.place), self.libs()["halos"])), encoding="utf8", newline="\n")
        return json.loads(file.read_text(encoding="utf8"))

    def run(self, name):
        if (name, "run") not in self.held:
            self.held[name, "run"] = mw.Run(self.where(name), self.bg)
        return self.held[name, "run"]

    def rows(self, name):
        """The halo of a run at every epoch, from companion.weigh. Once there is a galaxy in it, its place is the middle and its speed
        that of the middle [km/s against the expansion]: a heavy clump pulls it away from the densest place of the halo."""
        file, run = self.listed(name, "_rows.json"), self.run(name)
        if not file.exists():
            old = {round(r["a"], 9): dict(centre=r["centre"]) for r in self.ancestors(name if name.startswith(ALONE) else ALONE + name)}
            if not name.startswith(ALONE):
                track = json.loads((run.folder / "galaxy.json").read_text(encoding="utf8"))
                a = np.array([r[0] for r in track])
                for v in run.a[BEGIN + 1:]:
                    j = int(np.argmin(np.abs(a - v)))
                    if abs(a[j] / v - 1.0) > 1e-6:
                        raise ValueError(f"The run {name} does not say where the galaxy was at the scale factor {v}")
                    old[round(v, 9)] = dict(centre=track[j][1:4], speed=[float(u) * self.bg.params.H0 / v for u in track[j][4:7]])
            out = [dict(co.weigh(run, i, old[round(v, 9)]["centre"]), **old[round(v, 9)]) for i, v in enumerate(run.a) if i and round(v, 9) in old]
            file.write_text(json.dumps(out), encoding="utf8", newline="\n")
        return json.loads(file.read_text(encoding="utf8"))

    def families(self, name):
        """milky_way.families of all epochs."""
        if (name, "families") not in self.held:
            run, file = self.run(name), self.listed(name, ".npz")
            if not file.exists():
                fam = mw.families(run, self.libs(), cores=True)
                np.savez(file.with_suffix(".new.npz"), **{f"{t}_{k}": v for t, q in enumerate(fam) for k, v in q.items()})
                file.with_suffix(".new.npz").replace(file)
            with np.load(file) as f:
                fam = [{} for _ in run.a[1:]]
                for key in f.files:
                    t, k = key.split("_", 1)
                    fam[int(t)][k] = f[key] if f[key].ndim else float(f[key])
            self.held[name, "families"] = fam
        return self.held[name, "families"]

    def history(self, name, last=None, rows=None):
        """(run, its halo at every epoch, its clumps at every epoch), as if it had ended at its epoch `last`. rows : of another halo"""
        run = self.run(name)
        last = len(run.a) - 1 if last is None else last
        run, rows = co.Until(run, last), [r for r in rows or self.rows(name) if r["a"] < run.a[last] * (1.0 + 1e-9)]
        fam = mw.lives(co.until(self.families(name), last), rows, run.particle)
        return run, rows, sa.turned_on(fam, run.particle, sc.LIGHT)

    # -- the heavy clump --------------------------------------------------------------------------------------------------
    def middles(self, name):
        """{epoch: (place, speed against the expansion)} of the middle of the halo since the galaxy began."""
        run, out = self.run(name), {}
        for r in self.rows(name):
            i = int(np.argmin(np.abs(np.array(run.a) - r["a"])))
            if i > BEGIN:
                speed = r.get("speed")
                if speed is None:                                     # as in satellites.Small
                    x, v = run.load(i, fine=True)
                    speed = v[:, ((x - np.array(r["centre"])[:, None]) ** 2).sum(axis=0) < (0.01 * r["radius_kpc"] / 1e3 / r["a"]) ** 2].mean(axis=1)
                out[i] = np.array(r["centre"]), np.array(speed)
        return out

    def followed(self, name):
        """The heavy clump of a run. line : its number in the list of every epoch, and when, these epochs. path : its way around the galaxy. edge : virial
        radius of the halo [kpc] at the same epochs. entry : the last epoch before it crossed that edge, and crossed, that time. own : rows of itself up to then, as a halo"""
        if (name, "followed") not in self.held:
            run, _, fam = self.history(name)
            its = co.line(fam, len(fam) - 1, co.heaviest(fam))
            middle, edges = self.middles(name), {round(r["a"], 9): r["virial_kpc"] for r in self.rows(name)}
            when = [t for t in its if t + 1 in middle]
            place = np.array([1e3 * run.a[t + 1] * mw.near(fam[t]["centre"][:, its[t]] - middle[t + 1][0]) for t in when]).T
            speed = np.array([fam[t]["v"][:, its[t]] - middle[t + 1][1] for t in when]).T + np.array([float(mw.hubble(run.bg, run.a[t + 1])) for t in when]) * 1e-3 * place
            time = np.array([float(mw.age(run.bg, run.a[t + 1])) for t in when])
            path, edge = co.Path(time, place, speed), np.array([edges[round(run.a[t + 1], 9)] for t in when])
            crossed = path.crosses(edge)
            entry = max(t + 1 for t, v in zip(when, time) if v < crossed)
            own = [dict(co.weigh(run, t + 1, fam[t]["centre"][:, k]), number=k, speed=[float(v) for v in fam[t]["v"][:, k]], bound=float(fam[t]["n"][k] * run.particle))
                   for t, k in its.items() if t + 1 <= entry]
            self.held[name, "followed"] = dict(line=its, when=when, path=path, edge=edge, crossed=crossed, entry=entry, own=own)
        return self.held[name, "followed"]

    def brought(self, name, core):
        """Which clumps came with it: those whose most bound particles were within its virial radius at the last epoch before it came in, as
        Nadler et al. 2020 count them. core : (clumps, CORE)"""
        q, run = self.followed(name), self.run(name)
        x, _ = run.load(q["entry"], fine=True)
        return co.within(x, core, q["own"][-1]["centre"], q["own"][-1]["virial_kpc"], run.a[q["entry"]])

    def followers(self, name):
        """The clumps around the heavy one at that epoch, as if it were a halo by itself, among them those that it had swallowed by then."""
        if (name, "followers") not in self.held:
            q = self.followed(name)
            run, rows, fam = self.history(name, q["entry"], q["own"])
            self.held[name, "followers"] = sa.Small(run, fam, rows, reach=rows[-1]["virial_kpc"])
        return self.held[name, "followers"]

    # -- what is kept of a run ------------------------------------------------------------------------------------------------
    def around(self, i, name, centre):
        """Mass within milky_way.EDGES around a place at an epoch."""
        run = self.run(name)
        d = np.sqrt((mw.near(run.load(i)[0] - np.asarray(centre)[:, None]) ** 2).sum(axis=0)) * 1e3 * run.a[i]
        return dict(edges_kpc=line(mw.EDGES, 5), within=line(np.cumsum(np.histogram(d, np.concatenate([[0.0], mw.EDGES]), weights=run.mass)[0])))

    def small(self, name, last):
        """What satellites_check.Stored reads of a run as it stood at the epoch `last`, and more.

        Clumps that were lost in the heavy one after it came in count as lost ones, too: inner says which. brought : those that came with it.
        itself : its own number in the list. all_brought : as brought, for the clumps in `all`"""
        run, rows, fam = self.history(name, last)
        r, q = rows[-1], self.followed(name)
        inner = co.into(fam, q["line"], q["entry"] - 1)
        s = sa.Small(run, fam, rows, gone=np.concatenate([sa.lost(fam), inner], axis=1))
        now, deep = fam[-1], {int(fam[t]["core"][k][0]) for t, k in inner.T}
        who = np.flatnonzero((now["far"] < ss.REACH) & (np.arange(len(now["n"])) != now["main"]))
        who = who[np.argsort(-now["n"][who], kind="stable")]           # the order of satellites_check.every
        heavy = q["line"].get(last - 1, -2)
        return dict(a=run.a[-1], particle=_r(run.particle), softening_kpc=_r(1e3 * run.soft), mass=_r(r["critical"]), radius_kpc=_r(r["radius_kpc"]), clean_kpc=_r(1e3 * r["a"] * r["clean"]),
                    small=sc.small(s), all=sc.every(fam), today=self.around(last, name, r["centre"]), brought=[int(v) for v in self.brought(name, s.core)],
                    inner=[int(not t and int(c) in deep) for t, c in zip(s.there, s.core[:, 0])], itself=next((k for k, n in enumerate(s.number.tolist()) if n == heavy), None),
                    all_brought=[int(v) for v in self.brought(name, now["core"][who])])

    def own(self, name):
        """The heavy clump with the small ones around it just before it came into the halo."""
        q, s = self.followed(name), self.followers(name)
        r = q["own"][-1]
        return dict(a=r["a"], particle=_r(self.run(name).particle), softening_kpc=_r(1e3 * self.run(name).soft), mass=_r(r["critical"]), radius_kpc=_r(r["radius_kpc"]),
                    virial=_r(r["virial"]), virial_kpc=_r(r["virial_kpc"]), bound=_r(r["bound"]), small=sc.small(s), all=dict(far=[]), today=self.around(q["entry"], name, r["centre"]))

    def orbit(self, name):
        """The way of the heavy clump around the galaxy, what it weighs, and the halo at the same epochs."""
        q, run, rows = self.followed(name), self.run(name), {round(r["a"], 9): r for r in self.rows(name)}
        fam, now = self.history(name)[2], float(mw.age(self.bg, 1.0))
        own = {round(r["a"], 9): r for r in q["own"]}
        out = []
        for j, t in enumerate(q["when"]):
            a = round(run.a[t + 1], 9)
            r, mine = rows[a], own.get(a)
            out.append(dict(a=run.a[t + 1], ago=_r(now - q["path"].t[j], 5), place=line(q["path"].place[:, j]), speed=line(q["path"].speed[:, j] * sa.GYR), bound=_r(fam[t]["n"][q["line"][t]] * run.particle),
                            top=_r(fam[t]["top"][q["line"][t]], 4), own=[_r(mine["critical"]), _r(mine["virial"]), _r(mine["virial_kpc"])] if mine else None,
                            halo=[_r(r["critical"]), _r(r["radius_kpc"]), _r(r["virial"]), _r(r["virial_kpc"])]))
        who = fam[-1]
        k = q["line"][len(fam) - 1]
        return dict(rows=out, crossed=_r(now - q["crossed"], 4), entry=_r(now - float(mw.age(self.bg, run.a[q["entry"]])), 4), peak=_r(who["peak"][k]), peaked=_r(fam[int(who["peaked"][k])]["a"]))

    def swallowed(self, name, last):
        """Places [kpc] around the galaxy at an epoch of the clumps that the heavy one had swallowed before it came in."""
        s, run = self.followers(name), self.run(name)
        x, _ = run.load(last, fine=True)
        return 1e3 * run.a[last] * mw.near(x[:, s.core[~s.there, 0]] - self.middles(name)[last][0][:, None])

    def sway(self, name, last):
        """Mean speed of the matter in SHELLS around the galaxy against it, and that between REST, both without what came with the heavy clump."""
        q, run, (place, speed) = self.followed(name), self.run(name), self.middles(name)[last]
        x, _ = run.load(q["entry"], fine=True)
        keep = 1e3 * run.a[q["entry"]] * np.sqrt((mw.near(x - np.array(q["own"][-1]["centre"])[:, None]) ** 2).sum(axis=0)) >= q["own"][-1]["virial_kpc"]
        x, v = run.load(last, fine=True)
        mean, weight = co.swayed(x[:, keep], v[:, keep], run.mass[run.fine][keep], place, speed, run.a[last], np.array(SHELLS))
        here = [k for k in range(len(SHELLS) - 1) if REST[0] <= SHELLS[k] and SHELLS[k + 1] <= REST[1]]
        return dict(shells=[line(v, 4) for v in mean], rest=line((mean[:, here] * weight[here]).sum(axis=1) / weight[here].sum(), 4))

    def date(self, name, last):
        """What the halo holds at an epoch, in numbers."""
        part = self.small(name, last)
        s, own = sc.Stored(part, None, gx.Galaxy(), self.bulk), sc.Stored(self.own(name), None, None, self.bulk)
        return dict(census(part, s, own, self.swallowed(name, last)), sway=self.sway(name, last))

    def pictures(self, name):
        """Maps of a run around the galaxy at every epoch since SHOWN, seen from above the orbit of the heavy clump at its nearest, which is to the right then.
        marks : of each one the clumps that hold a galaxy brighter than FAINTER in the middle case: a number that stays the same from map to map, place [kpc], its magnitude, and
        whether it came with the heavy one (1) or is that itself (2). trail : the way of the heavy one, [billion years after today, place]. The images go to pictures.json in the
        store, and what belongs to them comes back"""
        q, run, lib, middle = self.followed(name), self.run(name), self.libs()["clumps"], self.middles(name)
        when = q["path"].nearest()[0]
        turn = co.face_on(*(v[:, 0] for v in q["path"].at(when)))
        own, now, maps, out = sc.Stored(self.own(name), None, None, self.bulk), float(mw.age(self.bg, 1.0)), [], []
        gone, known_ = ~own.there, {}
        faint = ss.brightness(np.maximum(co.starry(own, sc.MAIN, everywhere=True)[0][gone], 0.0))
        for i in range(len(run.a)):
            after = float(mw.age(self.bg, run.a[i])) - now
            if after < -SHOWN:
                continue
            p = turn @ (1e3 * run.a[i] * mw.near(run.load(i)[0] - middle[i][0][:, None]))
            who = np.flatnonzero(np.abs(p).max(axis=0) < 2.0 * HALF)
            p = p[:, who]
            h = np.maximum(cl.widths(p, lib, 48), 2.0 * HALF / PIXELS)
            maps.append(np.log10(np.maximum(cl.picture(p, h, run.mass[who], HALF, HALF, PIXELS, lib), 1.0)))
            part = self.small(name, i)
            s = sc.Stored(part, None, gx.Galaxy(), self.bulk)
            kind = np.where(np.arange(len(s)) == (-1 if part["itself"] is None else part["itself"]), 2, part["brought"])
            shine = np.concatenate([ss.brightness(np.maximum(co.starry(s, sc.MAIN)[0], 0.0)), faint])
            place = turn @ np.concatenate([s.place, self.swallowed(name, i)], axis=1)
            some = np.flatnonzero((shine < FAINTER) & (np.sqrt((place ** 2).sum(axis=0)) < ss.REACH))
            kind = np.concatenate([kind, np.ones(gone.sum(), int)])
            # a clump is known again by the largest mass that it had and by when that was
            keys = [*zip(part["small"]["peak"], part["small"]["z_peak"]), *(("swallowed", int(k)) for k in range(gone.sum()))]
            number = [known_.setdefault(k, len(known_)) for k in keys]
            out.append(dict(a=run.a[i], after=_r(after, 4), radius_kpc=part["radius_kpc"], marks=[[number[k], *line(place[:, k], 4), _r(shine[k], 3), int(kind[k])] for k in some[np.argsort(shine[some], kind="stable")]]))
        low, high = (float(v) for v in np.percentile(maps[0], (1.0, 99.95)))
        images = [mc.webp(np.clip((m - low) / (high - low) * 255.0 + 0.5, 0.0, 255.0).astype(np.uint8), QUALITY) for m in maps]
        (self.store / "pictures.json").write_text(json.dumps([base64.b64encode(v).decode("ascii") for v in images]), encoding="ascii", newline="\n")
        t = np.arange(max(out[0]["after"], float(q["path"].t[0]) - now), out[-1]["after"] + 1e-6, STEP)
        trail = [line([v, *p], 4) for v, p in zip(t, (turn @ q["path"].at(t + now)[0]).T)]
        return dict(half=HALF, pixels=PIXELS, low=_r(low, 4), high=_r(high, 4), run=name, turn=[line(v) for v in turn], trail=trail, epochs=out, sha256=hashlib.sha256(b"".join(images)).hexdigest())


def light(s, than=MAGS, rule=sc.MAIN, everywhere=False):
    """Chance that each clump is a satellite brighter than the magnitudes `than`: (magnitudes, clumps). everywhere : also if it is not where satellites of the
    Milky Way are counted"""
    weight = sa.share(s, None, (0.0, math.inf) if everywhere else (ss.NEAR, ss.REACH))
    return sa.bright(s, rule, than, weight=weight, heavier=s.more, stars=s.stars(rule))


def census(part, s, own, place, draws=sc.DRAWS):
    """Small galaxies and clumps around the galaxy at one date. part, s : of the halo, as it is kept and as satellites_check.Stored. own : that of the heavy clump just
    before it came in. place : where the clumps are now that it had swallowed by then, and that the list of the halo does not have

    number      small galaxies brighter than MAGS, brought, those of them that came with the heavy clump, itself among them, and swallowed, those in the clumps
                that it had swallowed, which are not in number
    near        the same three within INSIDE, for the magnitude satellites_check.SEEN
    side        share of these, without what came with it, on the side of the heavy clump
    clumps      all clumps that the run has within INSIDE, and brought, those of them that came with it
    flat        flatness of the brightest, as many as are known, as marks, rest, that of the brightest of those that did not come with it"""
    came, gone = np.array(part["brought"], bool), ~own.there
    far = np.sqrt((place ** 2).sum(axis=0))
    here, there = light(s), light(own, everywhere=True)[:, gone] * ((far >= ss.NEAR) & (far < ss.REACH))
    seen, all_ = MAGS.index(sc.SEEN), np.array(part["all"]["far"], float)
    itself = s.place[:, part["itself"]] if part["itself"] is not None else None
    (stars, wide), (more, wider) = co.starry(s, sc.MAIN), co.starry(own, sc.MAIN, everywhere=True)
    more, wider = np.where((far >= ss.NEAR) & (far < ss.REACH), more[gone], -99.0), wider[gone]
    rng, many = np.random.default_rng(sc.SEED + 2), sum(ss.known()["M_V"] < sc.CLASSICAL)
    flat = lambda ok: sc.marks(co.flatness(np.concatenate([s.place[:, ok[0]], place[:, ok[1]]], axis=1), np.concatenate([stars[ok[0]], more[ok[1]]]),
                                           np.concatenate([wide[ok[0]], wider[ok[1]]]), many, draws, rng), np.ones(draws))
    everyone = np.ones(len(s), bool), np.ones(int(gone.sum()), bool)
    inside = lambda v, d: [_r((v[seen] * (d < r)).sum(), 4) for r in INSIDE]
    return dict(a=part["a"], mass=part["mass"], radius_kpc=part["radius_kpc"], clean_kpc=part["clean_kpc"], far=_r(s.far[part["itself"]], 5) if itself is not None else None,
                number=line(here.sum(axis=1), 4), brought=line(here[:, came].sum(axis=1), 4), swallowed=line(there.sum(axis=1), 4),
                near=dict(number=inside(here, s.far), brought=inside(here[:, came], s.far[came]), swallowed=inside(there, far)),
                side=_r(here[seen][~came & (itself @ s.place > 0.0)].sum() / here[seen][~came].sum(), 3) if itself is not None else None,
                clumps=[int((all_ < r).sum()) for r in INSIDE], clumps_brought=[int((all_[np.array(part["all_brought"], bool)] < r).sum()) for r in INSIDE],
                flat=flat(everyone), flat_rest=flat((~came, np.zeros(int(gone.sum()), bool))))


# -- what follows from the parts ---------------------------------------------------------------------------------------------------
NEARBY = 0.16                                # billion years before and after the time at which the clump is nearest, within which the dates are taken together
STEP = 0.02                                  # billion years between the points of its way in the record
PAPERS = {
    "Barry et al. 2023": "Barry et al. 2023, arXiv:2303.05527", "Buch et al. 2024": "Buch et al. 2024, arXiv:2404.08043", "Samuel et al. 2021": "Samuel et al. 2021, arXiv:2010.08571",
    "Petersen & Peñarrubia 2021": "Petersen & Peñarrubia 2021, arXiv:2011.10581", "Chandra et al. 2025": "Chandra et al. 2025, arXiv:2406.01676",
    "Vasiliev 2023": "Vasiliev 2023, arXiv:2304.09136", "Nadler et al. 2020": "Nadler et al. 2020, arXiv:1912.03303", "Pace 2025": "Pace 2025, arXiv:2411.07424",
    "Tan et al. 2025": "Tan et al. 2025, arXiv:2509.12313"}
CLOUD = dict(mass=(1e11, 2e11), far=(49.6, 49.1, 50.1), speed=327.0, since=2.0)    # the Large Magellanic Cloud: mass, distance [kpc] and time since it came in (Vasiliev 2023; Nadler et al. 2020), speed (Petersen & Peñarrubia 2021)
CAME = (48, 8, 41, 7)                        # galaxies that came with it, and those that the disk of the Milky Way leaves, each with its error (Nadler et al. 2020, section 7.2)
MORE = (1.42, 0.32)                          # clumps above 1e8 suns within 50 kpc over those 100 to 500 million years before, in four halos (Barry et al. 2023, table 4)
WITH = (0.10, 0.06)                          # share of the clumps of the halo that came with it, in 20 halos (Buch et al. 2024, section 4.2)
SWAY = (32.0, 4.0)                           # km/s, speed of the disk of the Milky Way against the stars between 40 and 120 kpc (Petersen & Peñarrubia 2021)


def way(orbit):
    """companion.Path out of the record. Its times are billion years after today."""
    q = orbit["rows"]
    return co.Path([-r["ago"] for r in q], np.array([r["place"] for r in q]).T, np.array([r["speed"] for r in q]).T)


def passage(orbit):
    """Where and when the heavy clump is nearest, and its way in small steps."""
    path, rows = way(orbit), orbit["rows"]
    when, far, speed = path.nearest()
    t = np.arange(math.ceil(path.t[0] / STEP) * STEP, path.t[-1] + 1e-9, STEP)
    x, v = path.at(t)
    _, along, _ = sa.split(x, v)
    k = max(i for i, r in enumerate(rows) if r["own"])
    at = lambda years: (lambda a: [_r(a[0][0], 4), _r(a[1][0], 4), _r(a[2][0], 4)])(sa.split(*path.at(years)))
    return dict(when=_r(when, 4), far=_r(far, 4), speed=_r(speed, 4), inside=when < path.t[-1] - 0.05, today=at(min(0.0, path.t[-1])), crossed=orbit["crossed"], peak=orbit["peak"], own=rows[k]["own"], halo=rows[k]["halo"],
                share=_r(rows[k]["own"][1] / rows[k]["halo"][2], 3), bound=[_r(r["bound"], 4) for r in rows if r["ago"] > -when][-1], way=dict(t=line(t, 5), far=line(np.sqrt((x ** 2).sum(axis=0)), 4), along=line(along, 4)))


def together(dates, when):
    """Means of what the halo holds at the dates within NEARBY of a time, and how many dates these are."""
    some = [d for d in dates if abs(d["after"] - when) <= NEARBY]
    mean = lambda f: line(np.mean([f(d) for d in some], axis=0), 4)
    return dict(of=len(some), number=mean(lambda d: np.add(d["number"], d["swallowed"])), brought=mean(lambda d: np.add(d["brought"], d["swallowed"])), clumps=mean(lambda d: d["clumps"]),
                clumps_brought=mean(lambda d: d["clumps_brought"]), near=mean(lambda d: np.add(d["near"]["number"], d["near"]["swallowed"])), flat=mean(lambda d: d["flat"]), flat_rest=mean(lambda d: d["flat_rest"]),
                sway=_r(np.mean([np.linalg.norm(d["sway"]["rest"]) for d in some]), 4), sway_shells=line(np.mean([np.linalg.norm(d["sway"]["shells"], axis=0) for d in some], axis=0), 4))


def brightest(s, own, place=None, rule=sc.MAIN):
    """Small galaxies brighter than MAGS by a rule: in the clumps of the halo, and in those that the heavy clump had swallowed. place : where these are"""
    far = np.sqrt((place ** 2).sum(axis=0)) if place is not None else None
    there = light(own, rule=rule, everywhere=True)[:, ~own.there]
    return light(s, rule=rule).sum(axis=1), (there * ((far >= ss.NEAR) & (far < ss.REACH)) if place is not None else there).sum(axis=1)


def household(own):
    """The small galaxies that the heavy clump had around itself just before it came in, without the one in itself, by each rule: those in clumps that the run still
    had then, and those in the clumps that it had swallowed."""
    return {r: dict(there=line(v[:, own.there].sum(axis=1), 4), swallowed=line(v[:, ~own.there].sum(axis=1), 4)) for r in ss.RULES for v in (light(own, rule=r, everywhere=True),)}


def clouds():
    """The known satellites that the Local Volume Database takes for those of the Large Magellanic Cloud: names, magnitudes and distances from the centre of the Milky Way."""
    k = ss.known()
    return [dict(name=n, light=_r(m, 3), far=_r(d, 4)) for n, h, m, d in zip(k["name"], k["host"], k["M_V"], k["far"]) if h == "lmc"]


def beside_others(parts, res):
    """The halo while the heavy clump is nearest in the finest run, next to the Milky Way with the Large Magellanic Cloud and to published runs. test : whether the halo was not picked for it"""
    rows, q, t, earlier = [], res["passage"][FINEST], res["together"][FINEST], parts["earlier"]
    near_, before, last = t["nearest"], t["before"], parts[FINEST]["at"][1]

    def add(what, unit, kind, here, there, low, high, sigma, source, note="", test=True):
        """low, high : one sigma below and above"""
        rows.append(dict(what=what, unit=unit, kind=kind, here=_r(here, 4), there=_r(there, 4), low=_r(low, 4), high=_r(high, 4), sigma=_r(sigma, 3), source=source, note=note, test=test))
    off = lambda here, there, *errors: abs(here - there) / math.hypot(*errors)
    low, high = CLOUD["mass"]
    add("Mass of the heavy clump", "suns", "Milky Way", q["own"][1], math.sqrt(low * high), low, high, 0.0, PAPERS["Vasiliev 2023"], "Before it came in. The one of the Large Magellanic Cloud.", False)
    add("Its nearest distance", "kpc", "Milky Way", q["far"], *CLOUD["far"], 0.0, PAPERS["Vasiliev 2023"], "The Large Magellanic Cloud is thought to have passed its nearest point a short while ago.", False)
    add("Its speed there", "km/s", "Milky Way", q["speed"], CLOUD["speed"], CLOUD["speed"], CLOUD["speed"], 0.0, PAPERS["Petersen & Peñarrubia 2021"], "Against the galaxy.", False)
    many, here = sc.found([sc.CLASSICAL])[0], near_["number"][0]
    add(f"Satellites brighter than {sc.suns(sc.CLASSICAL)} suns", "", "Milky Way", here, many, many - math.sqrt(many), many + math.sqrt(many), mc.odds(many, here, ms.SPREAD), PAPERS["Pace 2025"], f"By the rule of {sc.MAIN}.")
    for m in sc.FAINTER:
        v, there = near_["number"][MAGS.index(m)], float(ss.counted(m))
        total, below, above = ss.TOTAL["Tan et al. 2025"]
        add(f"Satellites brighter than {sc.suns(m)} suns", "", "Milky Way", v, there, there * (1.0 - below / total), there * (1.0 + above / total), off(v, there, math.sqrt(there), 0.5 * (below + above) / total * there, ms.SPREAD * v),
            PAPERS["Tan et al. 2025"], "Around the Milky Way with those that nobody can have seen yet.")
    core, low, high = ms.THINNING
    within, all_ = near_["near"][1], near_["number"][MAGS.index(sc.SEEN)]
    share, there, few, more = within / all_, *(float(ms.nearer(100.0, c)) for c in (core, core + high, core - low))
    add("Share of the satellites within 100 kpc", "", "Milky Way", share, there, few, more, abs(share - there) / math.hypot(more - there if share > there else there - few, math.sqrt(share * (1.0 - share) / all_)), PAPERS["Tan et al. 2025"],
        f"Of those within 300 kpc. Here those brighter than {sc.suns(sc.SEEN)} suns.")
    f = earlier["flatness"]
    add(f"Flatness of the {f['of']} brightest", "", "Milky Way", near_["flat"][1], f["known"], f["known"] - f["error"], f["known"] + f["error"], off(near_["flat"][1], f["known"], f["scatter"], f["error"]), PAPERS["Pace 2025"],
        "Shortest over longest axis of their places. The distance follows from the scatter between four halos without such a visitor.")
    for name, k, (value, error), source, note in (("Clumps within 50 kpc, over those before", 0, MORE, "Barry et al. 2023", "When such a clump first comes within 50 kpc, over the same halo 100 to 500 million years before. There clumps above 100 million suns in four halos with gas and stars."),):
        a, b = near_["clumps"][k], before["clumps"][k] if before else 0.0
        if a and b:
            add(name, "", "published runs", a / b, value, value - error, value + error, off(a / b, value, error, a / b * math.sqrt(1.0 / a + 1.0 / b)), PAPERS[source], note)
    far, size, came = (np.array(v) for v in (last["all"]["far"], last["all"]["particles"], last["all_brought"]))
    some = (far < 1.3 * last["radius_kpc"]) & (size * last["particle"] > 1.2e8)
    share = float(came[some].mean())
    add("Share of the clumps that came with it", "", "published runs", share, WITH[0], WITH[0] - WITH[1], WITH[0] + WITH[1], off(share, WITH[0], WITH[1], math.sqrt(max(share, 1.0 / some.sum()) / some.sum())), PAPERS["Buch et al. 2024"],
        f"Clumps of more than 120 million suns. Here {int(came[some].sum())} of {int(some.sum())}. There the mean of 20 halos without a galaxy in the middle.")
    had = sum(res["own"][FINEST][sc.MAIN][k][MAGS.index(ss.FAINT)] for k in ("there", "swallowed"))
    add("Small galaxies around the heavy clump before it came in", "", "published runs", had, CAME[0], CAME[0] - CAME[1], CAME[0] + CAME[1], off(had, CAME[0], CAME[1], math.sqrt(had)), PAPERS["Nadler et al. 2020"],
        "Brighter than magnitude 0. Theirs are two halos with such a clump and a model that was fitted to the satellites of the Milky Way.")
    add(f"Speed of the galaxy against the matter between {REST[0]:.0f} and {REST[1]:.0f} kpc", "km/s", "Milky Way", near_["sway"], SWAY[0], SWAY[0] - SWAY[1], SWAY[0] + SWAY[1], off(near_["sway"], SWAY[0], SWAY[1]), PAPERS["Petersen & Peñarrubia 2021"],
        "Measured for the disk of the Milky Way with the stars at these distances.")
    return rows


def compare(parts):
    """Everything that follows from the finished parts."""
    bulk, galaxy, res = parts["bulk"], gx.Galaxy(), {}
    stored = lambda n, j: sc.Stored(parts[n]["at"][j], None, None if n.startswith(ALONE) else galaxy, bulk)
    res["passage"] = {n: passage(parts[n]["orbit"]) for n in (ALONE + COARSER, COARSER, ALONE + FINEST, FINEST)}
    res["together"] = {}
    for n in (COARSER, FINEST):
        q, dates = res["passage"][n], parts[n]["dates"]
        early = [d["after"] for d in dates if d["after"] <= -q["crossed"]]
        res["together"][n] = dict(before=together([d for d in dates if d["after"] <= -q["crossed"]], float(np.mean(early))) if early else None, today=together(dates, 0.0), nearest=together(dates, q["when"]),
                                  end=together(dates, dates[-1]["after"]))
    owns = {n: sc.Stored(parts[n]["own"], None, None, bulk) for n in (COARSER, FINEST)}
    res["own"] = {n: household(v) for n, v in owns.items()}
    res["rules"] = {n: [{r: line(light(s, rule=r).sum(axis=1), 4) for r in ss.RULES} for s in (stored(n, j) for j in range(3))] for n in (COARSER, FINEST)}
    a, b = stored(ALONE + FINEST, 0), stored(FINEST, 0)
    res["galaxy"] = dict(left=sc.left([a], [b]), drawn=sc.drawn(a, b, galaxy))
    res["known"] = dict(clouds=clouds(), all=sc.found(MAGS))
    res["beside"] = beside_others(parts, res)
    return res


# -- the parts of the check ------------------------------------------------------------------------------------------------------------
def check(files, before, store, threads, only=None, record=Path("runs") / sc.RECORD):
    w, parts = Work(files, before, store, threads, record), {}
    wanted = lambda n: not only or n in only
    for name in (COARSER, FINEST):
        if not wanted(name):
            continue
        for n in (ALONE + name, name):
            w.march(n)
            orbit = w.part(f"orbit, {n}", lambda: w.orbit(n))
            log = json.loads((w.where(n) / "log.json").read_text(encoding="utf8"))
            end, now = len(log) - 1, int(np.argmin([abs(r["a"] - 1.0) for r in log]))
            places = [now] if n.startswith(ALONE) else [now, end - len(AFTER) + int(round(passage(orbit)["when"] / AFTER[0])), end]
            parts[n] = dict(orbit=orbit, own=w.part(f"own, {n}", lambda: w.own(n)), steps=log[now]["steps"], seconds=_r(log[now]["total"] - (0.0 if n.startswith(ALONE) else log[BEGIN - 1]["total"]), 5), further=_r(log[-1]["total"] - log[now]["total"], 5),
                            at=[w.part(f"clumps at {i}, {n}", lambda: w.small(n, i)) for i in places])
            if not n.startswith(ALONE):
                a = np.array(w.run(n).a)
                first = int(np.argmax(mw.age(w.bg, a) > mw.age(w.bg, 1.0) - SINCE))
                parts[n]["dates"] = [w.part(f"date {i}, {n}", lambda: dict(w.date(n, i), after=_r(float(mw.age(w.bg, a[i]) - mw.age(w.bg, 1.0)), 4))) for i in range(first, len(a))]
    if wanted("pictures"):
        pictures = w.part("pictures", lambda: w.pictures(FINEST))
    if only:
        return None
    parts.update(bulk=w.bulk, earlier=w.earlier)
    return dict(record="companion_check",
                settings=dict(halo=HALO, begin=BEGIN, high=HIGH, low=LOW, after=AFTER, light=sc.LIGHT, keep=sa.KEEP, reach=ss.REACH, main=sc.MAIN, way=sc.WAY, magnitudes=MAGS, inside=INSIDE, shells=SHELLS, rest=REST,
                              galaxy=dict(mass=gx.MASS, pieces=gx.PIECES, growth=gx.GROWTH, widens=gx.WIDENS), before=mc.RECORD),
                environment=dict(python=platform.python_version(), system=platform.platform(), numpy=np.__version__, halos=ha.digest(), clumps=cl.digest(), tree=tree.digest(), galaxy=gx.digest()),
                pictures=pictures, parts=parts, results=compare(parts))


def replay(out, rtol=1e-3):
    """Work out once more what follows from the stored runs."""
    res = read(out / RECORD)
    tc._same(res["results"], json.loads(json.dumps(compare(res["parts"]))), rtol, "results")
    return res


def report(res):
    for r in res["results"]["beside"]:
        print(f"{r['what']}: {r['here']} here, {r['there']} ({r['low']} to {r['high']}) {r['kind']}, {r['sigma']} sigma")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=Path("runs"))
    for name in ("before", "halos", "tree", "clumps", "galaxy", "store"):
        ap.add_argument(f"--{name}", type=Path)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--only", nargs="*", help="work out these parts and stop")
    ap.add_argument("--replay", action="store_true")
    args = ap.parse_args()
    if args.replay:
        report(replay(args.out))
        return
    files = {n: str(getattr(args, n).resolve(strict=True)) for n in ("halos", "tree", "clumps", "galaxy")}
    res = check(files, args.before.resolve(strict=True), args.store.resolve(), args.threads, args.only, args.out / sc.RECORD)
    if res:
        write(args.out / RECORD, res)
        report(res)


if __name__ == "__main__":
    main()
