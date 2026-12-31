"""The universe up to today: the run of today.py and what it is compared with.

  main      256^3 particles on a mesh of 512^3 nodes in the box of 160 comoving Mpc, from
            z = 19 to a = 1. Every other volume of this project stops at z = 2
  others    128^3 particles with the same long waves: half the steps, a finer mesh, an earlier
            start, and other random numbers
  ramses    the same 64^3 particles moved by RAMSES, whose mesh refines itself in halos
  gas       the volume with gas of cosmic.py carried on to a = 1 by this project and by RAMSES
  theory    long waves against linear theory, all waves against HMCode2020, halos against the
            counts of Watson et al. 2013 and the growth of Fakhouri et al. 2010 and Correa et al. 2015
  sky       speed of growth against surveys of galaxies, halos against counts of clusters and groups

Run from UniverseSim/ (3 hours with 4 threads, 10 GB of memory):

    python -m immortalis.native /tmp/imm.so
    python -m validation.halos /tmp/halos.so
    python -m validation.today_check --out runs --native /tmp/imm.so --halos /tmp/halos.so \\
        --ramses PATH/ramses3d --store /tmp/today --threads 4

--store DIR keeps the finished parts, the RAMSES cases, the maps and the lists of halos,
so that a stopped run goes on where it was. RAMSES is built as in REPRODUCE.md.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
import math
from pathlib import Path
import pickle
import platform
import shutil
import time

import numpy as np

from immortalis.cosmology import Background
from immortalis.gas import coupled, primitive
from immortalis.native import Kernels
from . import halos as ha
from . import today as td
from . import today_sky as ts
from .cosmic import initial
from .measure import primitive_array, shell_summary, spectrum, stack_spectra
from .qualification import read, write
from .ramses import gravity
from .ramses.cases import matter_background
from .ramses.interface import execute, prepare, snapshot

RECORD = "today_check.json"
CLOCK = "today_run.json"                     # the main run for validation/export_context.py
# epochs of the maps; the comparisons use COMPARE. z = 5.19 and 2.63 end the hydrogen and the helium of the
# early-universe model, z = 2 is where the volumes stopped, z = 0.42 is the age of the Sun
Z_OUT = (19.0, 14.0, 11.0, 9.0, 7.5, 6.0, 5.19, 4.5, 4.0, 3.5, 3.0, 2.63, 2.3, 2.0, 1.75, 1.5, 1.3, 1.15, 1.0,
         0.88, 0.78, 0.68, 0.6, 0.5, 0.42, 0.35, 0.28, 0.22, 0.16, 0.1, 0.05, 0.0)
COMPARE = (5.19, 3.0, 2.0, 1.0, 0.5, 0.1, 0.0)
MAIN = dict(n=256, mesh=512)
SMALL = dict(n=128, mesh=256)
OTHERS = {
    "128^3 particles": {},
    "steps half as long": dict(step=0.01),
    "mesh twice as fine": dict(mesh=512),
    "start at z = 49": dict(z0=49.0),
    **{f"random numbers {s}": dict(seed=s) for s in (43, 44, 45, 46, 47)}}
AMR = dict(n=64, mesh=128, levels=6)
Z_AMR = (2.0, 1.0, 0.5, 0.1, 0.0)
GAS = {64: 0.01, 128: 0.01}                  # cells along a side: step in ln a
Z_GAS = (2.0, 1.0, 0.5, 0.0)
LEAST = 20                                   # particles in the smallest group that is counted
SHOWN = 100                                  # in the smallest that gets a place and a sphere
MASSES = tuple(round(11.0 + 0.25 * i, 2) for i in range(20))       # edges of the counts, log10 suns
SLABS, PIXELS, LEVELS = 8, 512, 64           # maps: slices of the box, cells along a side, shades on the page
DARK, BRIGHT = -1.2, 2.3                     # log10 of the density over the mean at the ends of the map
HEAVY = 1e13                                 # suns, of the lightest halo in the list for today
MARKS = 60                                   # halos marked on the map of an epoch, at most
LONG = 3                                     # single shells of waves in the growth of the longest ones
FAMILIES = {"Milky Way": (0.8e12, 1.6e12), "small group": (0.3e13, 0.6e13), "group": (1e13, 2e13),
            "cluster": (1e14, 3e14)}
TOY = dict(n=32, mesh=64, step=0.05)         # small enough for the replay with NumPy and SciPy
KEEP = 20                                    # steps after which a run saves its state in the store


def setting(matched=False):
    full = Background()
    om = full.Omega_b + full.Omega_cdm
    return matter_background(full.Omega_b / om, om) if matched else full


def density_of(bg):
    """Mean density of dark matter and gas [suns / Mpc^3]."""
    return ts.RHO * (bg.params.H0 / 100.0) ** 2 * (bg.Omega_b + bg.Omega_cdm)


def corrected(n):
    """Members of groups without the few that chance adds (Warren et al. 2006), as in the counts of Watson et al."""
    return n * (1.0 - n ** -ts.WARREN)


# -- one run ----------------------------------------------------------------------------------
class Watch:
    """Measures a run at its epochs."""

    def __init__(self, n, force, bg, lib, maps=False, families=True):
        self.n, self.force, self.bg, self.lib, self.maps = n, force, bg, lib, maps
        self.mass = density_of(bg) * td.LENGTH ** 3 / n ** 3
        self.rows, self.lists, self.pictures, self.before, self.parents = [], [], [], None, []
        self.families = families

    STATE = ("rows", "lists", "pictures", "before", "parents")

    def __call__(self, a, x, u, e):
        L, bg = self.force.length, self.bg
        h = ha.Halos(x, L, u, least=LEAST, lib=self.lib)
        n = h.n.astype(float)
        z = 1.0 / a - 1.0
        over = 200.0 * bg.E(a) ** 2 * a ** 3 / (bg.Omega_b + bg.Omega_cdm)      # of the mean density of the particles
        row = dict(a=a, z=round(z, 9) + 0.0, age=bg.age_Gyr(a), power=[_r(v) for v in self.force.power],
                   rate=[_r(v) for v in self.rate(a, x, u)],
                   speed=_r(math.sqrt(3.0 * float(np.mean(u * u))) * bg.params.H0 / a),
                   halos=len(n), inside=_r(n.sum() / x.shape[1]),
                   counts=np.histogram(np.log10(corrected(n) * self.mass), MASSES)[0].tolist(),
                   heaviest=_r(n[0] * self.mass) if len(n) else None)
        shown = h.peaks(x, SHOWN) if len(n) and n[0] >= SHOWN else np.zeros((3, 0))
        if shown.shape[1] and self.lib is not None:
            mean = ha.spheres(x, L, shown, self.lib, 200.0)
            critical = ha.spheres(x, L, shown, self.lib, over)
            row["counts_mean"] = _count(mean[1] * self.mass)
            row["counts_critical"] = _count(critical[1] * self.mass)
        else:
            mean = critical = np.zeros((2, shown.shape[1]))
        many = shown.shape[1]
        self.lists.append(dict(a=a, n=h.n[:many].astype(np.int32), centre=shown.astype(np.float32),
                               v=(h.v[:, :many] * bg.params.H0 / a).astype(np.float32),
                               mean=mean.astype(np.float32), critical=critical.astype(np.float32), all=h.n.astype(np.int32)))
        if self.families:
            self._parents(h)
        if self.maps:
            d = td.density(x, self.force.n, L, self.force.kernels)
            f, t = self.force.n // PIXELS, self.force.n // SLABS
            d = d.reshape(PIXELS, f, PIXELS, f, SLABS, t).mean(axis=(1, 3, 5))
            self.pictures.append(np.rint(255 * np.clip((np.log10(np.maximum(d, 1e-9)) - DARK) / (BRIGHT - DARK), 0, 1)
                                         ).astype(np.uint8).transpose(2, 0, 1))
        self.rows.append(row)
        print(f"   z {z:5.2f}: {len(n)} halos, the heaviest {row['heaviest'] or 0:.2e} suns, {time.strftime('%H:%M:%S')}", flush=True)

    def rate(self, a, x, u, mesh=64):
        """d ln |d| / d ln a of the longest waves, shell by shell, from the flow of matter
        through the box: d' = -div(flow) holds for any motion."""
        L, m = self.force.length, min(mesh, self.force.n)
        i = td.numbers(m)
        shell = np.rint(np.sqrt(i[0] ** 2 + i[1] ** 2 + i[2] ** 2)).astype(int)
        carried = np.vstack([np.ones((1, x.shape[1])), u / (a * a * self.bg.E(a))])
        d, *flow = (np.fft.rfftn(q) for q in ha.deposit(x, carried, L, m, self.lib))
        change = sum(-2j * math.pi / L * i[j] * flow[j] for j in range(3))
        return [float(np.sum((change[shell == s] * d[shell == s].conj()).real) / np.sum(np.abs(d[shell == s]) ** 2))
                for s in range(1, LONG + 1)]

    def _parents(self, h):
        """The halo of the epoch before that gave each halo most of its particles."""
        now, best = h.member, np.full(len(h.n), -1, np.int64)
        if self.before is not None:
            both = (now >= 0) & (self.before[0] >= 0)
            many = max(1, self.before[1])
            pair, share = np.unique(now[both] * many + self.before[0][both], return_counts=True)
            order = np.argsort(share, kind="stable")                 # the largest share is written last
            best[pair[order] // many] = pair[order] % many
        self.parents.append(best)
        self.before = now, len(h.n)

    def histories(self):
        """Mass of the main ancestors of the halos of today, over their mass today: the middle
        one, and the ones a quarter from either end. A group that has just come loose
        from a bigger one has that as its ancestor, which spoils a mean."""
        out, last = {}, self.lists[-1]["all"]
        for name, (low, high) in FAMILIES.items():
            who = np.flatnonzero((corrected(last) * self.mass >= low) & (corrected(last) * self.mass < high))
            if len(who) < 5:
                continue
            own, at, line = corrected(last[who].astype(float)), who, []
            for i in range(len(self.rows) - 1, -1, -1):
                size, before = np.zeros(len(who)), np.full(len(who), -1)
                known = at >= 0
                size[known] = corrected(self.lists[i]["all"][at[known]].astype(float))
                before[known] = self.parents[i][at[known]]
                low, middle, high = np.percentile(size / own, (25, 50, 75))
                line.append(dict(z=self.rows[i]["z"], median=_r(middle), low=_r(low), high=_r(high), left=_r(np.mean(known))))
                at = before
            out[name] = dict(halos=len(who), mass=_r(np.mean(own) * self.mass), line=line)
        return out


def _r(v, digits=6):
    return float(f"{float(v):.{digits}g}")


def _count(mass):
    return np.histogram(np.log10(np.maximum(mass, 1.0)), MASSES)[0].tolist()


def drawn(waves, table):
    """Power of the waves that were drawn for a box at its start, in the bands of td.Bands."""
    i, n = td.numbers(waves.n), waves.n
    k = 2.0 * math.pi / td.LENGTH * np.sqrt(i[0] ** 2 + i[1] ** 2 + i[2] ** 2)
    k[0, 0, 0] = 1.0
    p = np.exp(np.interp(np.log(k), np.log(table[0]), np.log(table[1])))
    # Bands divides by the smoothing of a mesh, which these waves never had
    w = np.sinc(i[0] / n) ** 2 * np.sinc(i[1] / n) ** 2 * np.sinc(i[2] / n) ** 2
    return td.Bands(n)(waves.c * np.sqrt(p) * w * (n ** 6 / td.LENGTH ** 3) ** 0.5)


def simulate(o, files, threads, store=None):
    """One run from its settings o. files: libraries of the kernels and of the halos, or None."""
    begun = time.time()
    td.WORKERS = threads
    n, mesh, step, z0, seed = o["n"], o["mesh"], o.get("step", td.STEP), o.get("z0", td.START), o.get("seed", td.SEED)
    kernels = Kernels(files["native"], threads) if files["native"] else None
    lib = ha.library(files["halos"]) if files["halos"] else None
    bg = setting()
    table = td.linear(z0)
    waves = td.Waves(seed)
    force = td.Force(mesh, kernels=kernels, bands=td.Bands(mesh))
    x, u = td.start(waves, table, n, z=z0, bg=bg, mesh=mesh)
    watch = Watch(n, force, bg, lib, maps=store is not None and n == MAIN["n"])
    epochs = [1.0 / (1.0 + z) for z in ((z0,) if z0 != td.START else ()) + o.get("z", Z_OUT)]
    epochs[-1] = 1.0 if o.get("z", Z_OUT)[-1] == 0 else epochs[-1]
    name, log = f"n{n}_m{mesh}_s{step}_z{z0:g}_r{seed}", ()
    state = store and store / f"{name}.state"
    if state and state.exists():
        with open(state, "rb") as f:
            x, u, log, spent, seen = pickle.load(f)
        begun -= spent
        vars(watch).update(seen)
        print(f"   {name} goes on after step {len(log) - 1}", flush=True)

    def keep(x, u, log):
        if state and (len(log) - 1) % KEEP == 0:
            with open(state.with_suffix(".new"), "wb") as f:
                pickle.dump((x, u, log, time.time() - begun, {k: getattr(watch, k) for k in watch.STATE}), f, protocol=5)
            state.with_suffix(".new").replace(state)
    x, u, log = td.run(x, u, force, epochs, step, bg, watch, keep, log)
    res = dict(settings=dict(n=n, mesh=mesh, step=step, z0=z0, seed=seed, length=td.LENGTH), steps=len(log) - 1,
               particle=_r(watch.mass), energy=_r(td.energy_error(log, bg), 3), k=[_r(v) for v in force.bands.k],
               waves=force.bands.waves.astype(int).tolist(), put=[_r(v) for v in drawn(waves, table)], rows=watch.rows,
               histories=watch.histories(), threads=threads, native=bool(kernels))
    if store is not None:
        np.savez_compressed(store / f"{name}.npz", z=np.array([r["z"] for r in watch.rows]),
                            **({"maps": np.array(watch.pictures)} if watch.pictures else {}),
                            **{f"{k}_{i}": v for i, q in enumerate(watch.lists) for k, v in q.items()
                               if k in ("n", "centre", "v", "mean", "critical", "all")})
        if n == MAIN["n"]:
            np.savez(store / "particles.npz", x=x.astype(np.float32), v=(u * bg.params.H0).astype(np.float32))
        res["store"] = name
        state.unlink(missing_ok=True)
    res["seconds"] = round(time.time() - begun)
    return res


# -- RAMSES ------------------------------------------------------------------------------------
def _case(folder, make, exe):
    """The finished RAMSES case that make(folder) describes. One that is there already counts
    if its input is the same."""
    folder = Path(folder)
    trial = folder.with_name(folder.name + "_input")
    if trial.exists():
        shutil.rmtree(trial)
    make(trial)
    if folder.exists():
        log = folder / "ramses.log"
        same = (folder / "input.json").read_bytes() == (trial / "input.json").read_bytes()
        shutil.rmtree(trial)
        if not same or not log.exists() or "Run completed" not in log.read_text(errors="replace"):
            raise ValueError(f"{folder} holds an unfinished or different case; move it away")
        return folder
    trial.rename(folder)
    execute(exe, folder, timeout=80000)
    return folder


def _apart(c, ref, square, edges):
    """Size of the difference of two sets of waves over that of the second, band by band."""
    out = []
    for low, high in zip(edges, edges[1:]):
        who = (square > low * low) & (square <= high * high)
        out.append(_r(np.linalg.norm(c[who] - ref[who]) / np.linalg.norm(ref[who]), 4))
    return out


def _partners(a, b, length, far=1.0):
    """For each halo of b the nearest one of a within `far`, or -1."""
    from scipy.spatial import cKDTree
    d, i = cKDTree(a.T % length, boxsize=length).query(b.T % length, distance_upper_bound=far)
    return np.where(np.isfinite(d), i, -1), d


AMR_BANDS = (0, 2, 4, 8, 16, 32)


def amr(o, files, threads, store):
    """The same particles moved by this project and by RAMSES with a mesh that refines itself."""
    begun = time.time()
    td.WORKERS = threads
    n, mesh, seed, L = o["n"], o["mesh"], o.get("seed", td.SEED), td.LENGTH
    bg, epochs = setting(True), [1.0 / (1.0 + td.START)] + [1.0 / (1.0 + z) for z in Z_AMR]
    x, u = td.start(td.Waves(seed), td.linear(), n, bg=bg)
    folder = _case(store / f"gravity_{n}_{o['levels']}_r{seed}",
                   lambda f: gravity.prepare(f, x, u, n, L, bg, epochs, levels=o["levels"]), files["ramses"])
    lib, kernels = ha.library(files["halos"], threads), Kernels(files["native"], threads)
    i = td.numbers(mesh)
    square = i[0] ** 2 + i[1] ** 2 + i[2] ** 2
    bands, half, rows = td.Bands(mesh), 0.5 * L / mesh, []
    transform = lambda y: np.fft.rfftn(td.density(y, mesh, L, kernels) - 1.0)

    def look(a, y, v, e):
        if a <= epochs[0] * 1.001:
            return
        j = int(np.argmin(np.abs(np.array(epochs) - a)))
        b, y2, v2 = gravity.particles(folder / f"output_{j + 1:05d}", L, n)
        if abs(b / a - 1.0) > 1e-3:
            raise ValueError("RAMSES wrote another epoch")
        y = (y - half) % L
        c, ref = transform(y), transform(y2)
        own, other = (ha.Halos(q, L, w, least=LEAST, lib=lib) for q, w in ((y, v), (y2, v2)))
        row = dict(z=Z_AMR[j - 1], apart=_apart(c, ref, square, AMR_BANDS),
                   power=[_r(p / q, 5) for p, q in zip(bands(c), bands(ref))],
                   counts={str(m): [int(np.sum(own.n >= m)), int(np.sum(other.n >= m))] for m in (20, 50, 100, 200)})
        many = int(np.sum(other.n >= SHOWN))
        if many:
            to, far = _partners(own.centre, other.centre[:, :many], L)
            found = to >= 0
            ratio = own.n[to[found]] / other.n[:many][found]
            row["pairs"] = dict(halos=many, found=int(found.sum()), distance=_r(np.median(far[found])),
                                mass=[_r(v) for v in np.percentile(ratio, (16, 50, 84))])
            for name, over in (("mean", 200.0), ("critical", 200.0 * bg.E(a) ** 2 * a ** 3 / bg.Omega_m0)):
                inner = [ha.spheres(q, L, h.peaks(q, 20), lib, over)[1] for q, h in ((y, own), (y2, other))]
                share = inner[0][to[found]] / np.maximum(inner[1][:many][found], 1)
                row["pairs"][name] = [_r(v) for v in np.percentile(share, (16, 50, 84))]
                row["pairs"][name + "_of_friends"] = _r(np.median(inner[1][:many] / corrected(other.n[:many].astype(float))))
        rows.append(row)
    td.run((x + half) % L, u.copy(), td.Force(mesh, kernels=kernels), epochs, td.STEP, bg, look)
    log = (folder / "ramses.log").read_text(errors="replace")
    return dict(settings=dict(n=n, mesh=mesh, levels=o["levels"], seed=seed), bands=list(AMR_BANDS), k=[_r(v) for v in bands.k],
                particle=_r(density_of(bg) * L ** 3 / n ** 3), rows=rows, ramses_steps=log.count("Main step"),
                executable=(folder / "exe.sha256").read_text(encoding="ascii"), seconds=round(time.time() - begun))


def gas(o, files, threads, store, out):
    """The matched volume with gas to a = 1, by both codes."""
    begun = time.time()
    n, step, seed = o["n"], o["step"], td.SEED
    with np.load(out / "transfers.npz") as f:
        first = initial(dict(f), n, matched=True, seed=seed, z1=0.0)
    x, v, q, mesh, bg, a0, _ = first
    epochs = [1.0 / (1.0 + z) for z in Z_GAS]
    folder = _case(store / f"gas_{n}_r{seed}", lambda f: prepare(
        f, first, [t for a in epochs for t in (a * (1 - 1e-5), a)], courant=0.3, compact=True), files["ramses"])
    kernels, stats, rows = Kernels(files["native"], threads), dict(limited_faces=0, limited_stages=0, global_retries=0, bisections=0), []
    for j, (left, right) in enumerate(zip([a0] + epochs, epochs)):
        many = math.ceil(math.log(right / left) / step)
        for a, x, u, g, _ in coupled(x, v, q, mesh, bg, left, right, many, backend=kernels, stats=stats, adaptive=True):
            pass
        v, q = u * bg.params.H0 / a, g
        d, _, p = primitive(g)
        info, x2, u2, w = snapshot(folder / f"output_{2 * j + 3:05d}", td.LENGTH, strict=False)
        own, ref = (stack_spectra([spectrum(*s, td.LENGTH)]) for s in ((x, u, primitive_array(g)), (x2, u2, w)))
        rows.append(dict(z=Z_GAS[j], apart={k: {f: None if e is None else _r(e, 4) for f, e in r.items()}
                                            for k, r in shell_summary(own, ref, 8, 0).items()},
                         densest=[_r(d.max()), _r(w[0].max())], no_pressure=[int((p <= 0).sum()), int((w[4] <= 0).sum())],
                         ramses_steps=int(info["nstep_coarse"])))
        print(f"   gas {n}^3, z {Z_GAS[j]}: {rows[-1]['apart']}", flush=True)
    return dict(settings=dict(n=n, step=step, seed=seed), rows=rows, stats=stats, seconds=round(time.time() - begun),
                executable=(folder / "exe.sha256").read_text(encoding="ascii"))


# -- the parts of the check ------------------------------------------------------------------------
KINDS = dict(run=simulate, amr=amr, gas=gas)


def plan():
    """name: (kind, settings) of every part. The first one, or one that is left alone, takes all
    threads, the others one each."""
    out = {"main": ("run", MAIN)}
    out.update({name: ("run", {**SMALL, **o}) for name, o in OTHERS.items()})
    out["RAMSES, refined"] = ("amr", AMR)
    out.update({f"gas {n}^3": ("gas", dict(n=n, step=step)) for n, step in GAS.items()})
    return out


def _part(kind, o, files, threads, store, out):
    more = (out,) if kind == "gas" else ()
    return KINDS[kind](o, files, threads, store, *more)


def parts(names, files, out, store, threads):
    """The finished parts, each kept in store/parts.jsonl as soon as it is done."""
    cache, kept, tasks = store / "parts.jsonl", {}, plan()
    if cache.exists():
        for line in cache.read_text(encoding="utf8").splitlines():
            row = json.loads(line)
            kept[row["key"]] = row["result"]
    key = lambda name: json.dumps(tasks[name], sort_keys=True)

    def keep(name, result):
        kept[key(name)] = result
        with open(cache, "a", encoding="utf8", newline="\n") as f:
            f.write(json.dumps(dict(key=key(name), result=result)) + "\n")
        print(f"{name}: {result['seconds']} s", flush=True)
    todo = [n for n in names if key(n) not in kept]
    for n in [n for n in todo if n == "main" or len(todo) == 1]:
        keep(n, _part(*tasks[n], files, threads, store, out))
        todo.remove(n)
    if todo:
        with ProcessPoolExecutor(max_workers=threads) as ex:
            jobs = {ex.submit(_part, *tasks[n], files, 1, store, out): n for n in todo}
            for job in as_completed(jobs):
                keep(jobs[job], job.result())
    return {n: kept[key(n)] for n in names}


# -- what theory and telescopes say -----------------------------------------------------------------
class Theory:
    """Linear waves from CAMB at the starts of the runs, carried on by the gravity of the runs."""

    def __init__(self, starts=(td.START, 49.0)):
        self.bg = setting()
        self.tables = {z: td.linear(z) for z in starts}
        self.rho = density_of(self.bg)

    def growth(self, z, k, z0=td.START):
        """Amplitude over that at z0, and the rate, of waves k at the redshifts z."""
        table = self.tables[z0]
        rate = np.interp(np.log(k), np.log(table[0]), table[2])
        order = sorted({z0, *z}, reverse=True)
        D, f = td.growth(1.0 / (1.0 + np.array(order)), rate, self.bg)
        at = [order.index(v) for v in z]
        return D[at], f[at]

    def power(self, z, k=None):
        """Power of small waves at one redshift."""
        table = self.tables[td.START]
        k = table[0] if k is None else k
        p = np.exp(np.interp(np.log(k), np.log(table[0]), np.log(table[1])))
        return k, p * self.growth((z,), k)[0][0] ** 2

    def sigma8(self, z):
        k, p = self.power(z)
        return float(ts.sigma(4.0 / 3.0 * math.pi * (800.0 / self.bg.params.H0) ** 3 * self.rho, k, p, self.rho))

    def speed(self, z):
        """f sigma_8 of the waves that make up the spheres of 8 Mpc/h."""
        d = 1e-3
        up, down = (self.sigma8((1.0 + z) * math.exp(e) - 1.0) for e in (d, 0.0))
        return (down - up) / d

    def number(self, z, edges, share=ts.watson, own=None):
        """Halos in the box between the masses `edges`. own: a run, whose waves replace the average ones."""
        k, p = self.power(z)
        spread = lambda m: ts.sigma(m, k, p, self.rho)
        if own is not None:
            many = min(len(own["k"]), len(own["put"]))
            q, w, v = (np.array(own[name][:many]) for name in ("k", "waves", "put"))
            v = v * self.growth((z,), q, own["settings"]["z0"])[0][0] ** 2
            fine = np.geomspace(q[-1], k[-1], 200)
            rest = self.power(z, fine)[1]

            def spread(m):
                y = np.multiply.outer((3.0 * np.asarray(m) / (4.0 * math.pi * self.rho)) ** (1.0 / 3.0), q)
                part = np.sum(w * v * (3.0 * (np.sin(y) - y * np.cos(y)) / y ** 3) ** 2, axis=-1) / td.LENGTH ** 3
                return np.sqrt(part + ts.sigma(m, fine, rest, self.rho) ** 2)
        return ts.number(edges, spread, self.rho, share) * td.LENGTH ** 3


def _row(r, z):
    return next(q for q in r["rows"] if abs(q["z"] - z) < 1e-6)


def long_waves(r, th):
    """Height of the longest waves over linear theory, for each shell and for all of them."""
    k, w, put = (np.array(r[v][:LONG]) for v in ("k", "waves", "put"))
    out = []
    for z in COMPARE:
        D = th.growth((z,), k, r["settings"]["z0"])[0][0]
        p = np.array(_row(r, z)["power"][:LONG])
        out.append(dict(z=z, shells=[_r(v, 5) for v in np.sqrt(p / put) / D],
                        all=_r(math.sqrt(np.sum(w * p) / np.sum(w * put * D * D)), 5)))
    return out


def all_waves(r, th, boost):
    """Growth of the power in each band over that of HMCode2020, up to the shortest wave that
    the lattice of the particles holds and as long as single particles add less than a tenth."""
    n, many = r["settings"]["n"], min(len(r["k"]), len(r["put"]))
    k, put = np.array(r["k"][:many]), np.array(r["put"][:many])
    noise, top = td.LENGTH ** 3 / n ** 3, math.pi * n / td.LENGTH
    out = []
    for z in COMPARE:
        p = np.array(_row(r, z)["power"][:many])
        D = th.growth((z,), k, r["settings"]["z0"])[0][0]
        ratio = (p - noise) / (put * D * D) / np.exp(np.interp(np.log(k), np.log(boost["k"]), np.log(boost[str(z)])))
        ok = (k < 0.95 * top) & (p > 10.0 * noise)
        out.append(dict(z=z, k=[_r(v, 5) for v in k[ok]], ratio=[_r(v, 5) for v in ratio[ok]]))
    return out


def waves_of_boxes(runs, th, boost):
    """The same for several boxes: their mean, and what their scatter leaves in it."""
    out = []
    for rows in zip(*(all_waves(r, th, boost) for r in runs)):
        many = min(len(q["k"]) for q in rows)
        v = np.array([q["ratio"][:many] for q in rows])
        out.append(dict(z=rows[0]["z"], k=rows[0]["k"][:many], ratio=[_r(q, 5) for q in v.mean(axis=0)],
                        error=[_r(q, 4) for q in v.std(axis=0, ddof=1) / math.sqrt(len(v))]))
    return out


def halo_counts(r, th):
    """Halos in bins of mass beside the counts of Watson et al., for average waves and for those of the box."""
    edges = 10.0 ** np.array(MASSES)
    lowest = math.log10(corrected(float(LEAST)) * r["particle"])
    use = [i for i, m in enumerate(MASSES[:-1]) if m > lowest]
    out = dict(first=use[0], rows=[])
    for z in COMPARE:
        mean, own = th.number(z, edges[use[0]:]), th.number(z, edges[use[0]:], own=r)
        out["rows"].append(dict(z=z, counted=_row(r, z)["counts"][use[0]:], average=[_r(v, 5) for v in mean],
                                waves_of_box=[_r(v, 5) for v in own]))
    return out


def refined_counts(amr, own, th):
    """What the same formula expects of the 64^3 particles that both codes moved: halos of at least so
    many particles, for the waves of a run `own` with the same random numbers."""
    out = []
    for r in amr["rows"]:
        many = {m: th.number(r["z"], np.geomspace(corrected(float(m)) * amr["particle"], 3e16, 25), own=own).sum() for m in r["counts"]}
        out.append(dict(z=r["z"], waves_of_box={m: _r(v, 5) for m, v in many.items()}))
    return out


def speeds(r, th):
    """f sigma_8 from the flow of matter in the box beside theory: the rate and the height of its
    longest waves, times sigma_8 at the start."""
    k, w, put = (np.array(r[v][:LONG]) for v in ("k", "waves", "put"))
    first, out = th.sigma8(td.START), []
    D0 = th.growth((td.START,), k, r["settings"]["z0"])[0][0]
    for q in flow(r):
        if q["z"] > 6:
            continue
        p = np.array(q["power"][:LONG])
        height = math.sqrt(np.sum(w * p) / np.sum(w * put * D0 * D0))
        rate = float(np.sum(w * p * np.array(q["rate"])) / np.sum(w * p))
        out.append(dict(z=q["z"], rate=_r(rate, 5), box=_r(rate * height * first, 5)))
    return out


def speeds_of_boxes(runs, th):
    """The same for several boxes beside linear theory. One box holds so few long waves that chance
    decides its speed. error is what the scatter of the boxes leaves in their mean."""
    out = []
    for rows in zip(*(speeds(r, th) for r in runs)):
        v = [q["box"] for q in rows]
        out.append(dict(z=rows[0]["z"], theory=_r(th.speed(rows[0]["z"]), 5), mean=_r(np.mean(v), 5),
                        error=_r(np.std(v, ddof=1) / math.sqrt(len(v)), 4), each=v))
    return out


def against_surveys(th, rows):
    """Pull of every survey from theory and from the mean of the boxes, read between their epochs."""
    z, mean, error = (np.array([q[name] for q in rows])[::-1] for name in ("z", "mean", "error"))
    out = {}
    for name, data in ts.SPEEDS.items():
        line = []
        for at, value, low, high in data:
            t, b, e = th.speed(at), float(np.interp(at, z, mean)), float(np.interp(at, z, error))
            line.append(dict(z=at, value=value, low=low, high=high, theory=_r(t, 5), boxes=_r(b, 5), boxes_error=_r(e, 4),
                             pull_theory=_r((value - t) / (low if value > t else high), 4),
                             pull_boxes=_r((value - b) / math.hypot(low if value > b else high, e), 4)))
        out[name] = dict(points=line, chi2_theory=_r(sum(q["pull_theory"] ** 2 for q in line), 4),
                         chi2_boxes=_r(sum(q["pull_boxes"] ** 2 for q in line), 4))
    return out


def against_clusters(today, th, erosita):
    """Halos of today heavier than ts.CUTS within 200 times the critical density, per volume of the
    box: in the boxes, from the formula, and as telescopes count them. today: sizes of the
    halos of each run and the mass of its particles, the main run first."""
    h, omega, volume = th.bg.params.H0 / 100.0, th.bg.Omega_m0, td.LENGTH ** 3
    cuts = np.array(ts.CUTS) * 0.7 / h
    k, p = th.power(0.0)
    formula = [ts.above(cuts, lambda m: ts.sigma(m, k, p, th.rho), th.rho, omega, h, share) for share in (ts.watson, lambda s: ts.tinker(s, 0.0))]
    many, share = {}, {}
    for name, q in today.items():
        mass = ts.to_critical(corrected(np.asarray(q["sizes"], float)) * q["particle"], omega, h)
        many[name] = [int(np.sum(mass > c)) for c in cuts]
        share[name] = [_r(mass[mass > c * 0.7 / h].sum() / (th.rho * volume), 4) for c, _, _ in ts.REFLEX_SHARE]
    first, *boxes = many
    scatter = np.array([many[n] for n in boxes], float)
    per = lambda v: [_r(q * volume, 5) for q in v]
    at = ts.CUTS.index(1e14)
    return dict(cuts=[_r(v) for v in cuts], formula=per(formula[0]), formula_tinker=per(formula[1]), main=many[first],
                boxes=[many[n] for n in boxes], mean=[_r(v, 5) for v in scatter.mean(axis=0)],
                error=[_r(v, 4) for v in scatter.std(axis=0, ddof=1) / math.sqrt(len(boxes))],
                reflex=per(ts.reflex(cuts, h)), erosita=[per(row) for row in erosita], share_main=share[first],
                share_boxes=[_r(v, 4) for v in np.mean([share[n] for n in boxes], axis=0)],
                groups={name: per(ts.counted(data, cuts[at])) for name, data in ts.GROUPS.items()}, heavier_than=_r(cuts[at]))


def against_groups(sizes, particle, th):
    """Groups and clusters counted by telescopes beside the halos of the box at z = 0.1.
    Telescopes weigh what lies within 200 times the critical density. A group of friends weighs
    about as much as a sphere of 200 times the mean density, and the profile of such halos
    gives the rest."""
    h, omega, z = th.bg.params.H0 / 100.0, th.bg.Omega_m0, ts.Z_GROUPS
    omega = omega * (1 + z) ** 3 / th.bg.E(1.0 / (1.0 + z)) ** 2
    heavy = corrected(np.asarray(sizes, float)) * particle
    mass = np.log10(ts.to_critical(heavy[heavy > 10 ** 12.5], omega, h))
    grid = np.linspace(12.0, 16.2, 211)
    turned = np.log10(ts.to_critical(10 ** grid, omega, h))
    out = {}
    for name, data in ts.GROUPS.items():
        step = abs(data[0][0] - data[1][0])
        line = []
        for at, value, error in data:
            n = int(np.sum(np.abs(mass - at) <= 0.5 * step))
            low, high = (float(np.interp(v, turned, grid)) for v in (at - 0.5 * step, at + 0.5 * step))
            theory = float(th.number(z, 10.0 ** np.array([low, high]))[0]) / td.LENGTH ** 3 / step
            row = dict(mass=at, value=value, error=_r(error / math.log(10.0), 4), halos=n,
                       theory=_r(math.log10(theory), 5), box=_r(math.log10(n / td.LENGTH ** 3 / step), 5) if n else None)
            if n:
                row["pull"] = _r((value - row["box"]) / math.hypot(row["error"], 1.0 / math.log(10.0) / math.sqrt(n)), 4)
            row["pull_theory"] = _r((value - row["theory"]) / row["error"], 4)
            line.append(row)
        known = [q for q in line if "pull" in q]
        out[name] = dict(points=line, chi2=_r(sum(q["pull"] ** 2 for q in known), 4), used=len(known),
                         chi2_theory=_r(sum(q["pull_theory"] ** 2 for q in line), 4))
    return out


def family_growth(r, th):
    """Middle mass of the main ancestors beside Fakhouri et al. 2010, who followed halos in a universe
    with a little more structure, and Correa et al. 2015, for the matter of this project."""
    out, (k, p), slope = {}, th.power(0.0), -th.speed(0.0) / th.sigma8(0.0)
    spread = lambda m: ts.sigma(m, k, p, th.rho)
    for name, q in r["histories"].items():
        z = [v["z"] for v in q["line"]]
        shown = [v for v in q["line"] if v["median"] > 0]
        theory = ts.growth_of_halos(q["mass"], z, th.bg) / q["mass"]
        own = ts.history_of_halos(q["mass"], z, spread, slope) / q["mass"]
        half = lambda y: _r(np.interp(-0.5, -np.array(y), z[:len(y)]), 4)
        out[name] = dict(halos=q["halos"], mass=q["mass"], line=q["line"], theory=[_r(v, 5) for v in theory],
                         correa=[_r(v, 5) for v in own], half=half([v["median"] for v in shown]), half_theory=half(theory),
                         half_correa=half(own))
    return out


def beside(a, b):
    """Power and halos of run a over those of run b, both from the same waves."""
    many = min(len(a["put"]), len(b["put"]))
    lowest = math.log10(100.0 * max(a["particle"], b["particle"]))
    use = [i for i, m in enumerate(MASSES[:-1]) if m > lowest]
    return [dict(z=z, power=[_r(p / q, 5) for p, q in zip(_row(a, z)["power"][:many], _row(b, z)["power"][:many])],
                 halos=[[int(sum(_row(q, z)["counts"][i] for i in use))] for q in (a, b)],
                 first=MASSES[use[0]]) for z in COMPARE]


def boxes_of(p):
    """The runs that differ in their random numbers alone."""
    return ["128^3 particles"] + [n for n in p if n.startswith("random numbers")]


def flow(r):
    """What the speed of growth needs of every epoch."""
    return r.get("flow") or [dict(z=q["z"], power=q["power"][:LONG], rate=q["rate"]) for q in r["rows"]]


def slim(r):
    """A run without most of the epochs that no comparison uses."""
    return {**r, "flow": flow(r), "rows": [q for q in r["rows"] if any(abs(q["z"] - z) < 1e-6 for z in COMPARE)]}


def faster_from(bg):
    """Redshift from which space grows faster and faster: a' = a H is smallest there."""
    a = np.linspace(0.5, 0.75, 51)
    speed = np.array([v * bg.E(v) for v in a])
    i = int(np.argmin(speed))
    bend, slope, _ = np.polyfit(a[i - 2:i + 3] - a[i], speed[i - 2:i + 3], 2)
    return _r(1.0 / (a[i] - 0.5 * slope / bend) - 1.0, 5)


def compare(p, sizes, today, boost, erosita):
    """Everything that follows from the finished parts p. sizes: members of the halos of the main
    run at z = 0.1. today: heavy halos of all runs at z = 0. boost, erosita: from CAMB."""
    th, main, small = Theory(), p["main"], p["128^3 particles"]
    res = dict(sigma8=_r(th.sigma8(0.0), 5), density=_r(th.rho), faster_from=faster_from(th.bg), long=long_waves(main, th),
               waves=all_waves(main, th, boost), halos=halo_counts(main, th),
               speeds=speeds(main, th), families=family_growth(main, th))
    seeds = [p[n] for n in boxes_of(p)]
    res["waves_boxes"] = waves_of_boxes(seeds, th, boost)
    res["speeds_boxes"] = speeds_of_boxes(seeds, th)
    res["surveys"] = against_surveys(th, res["speeds_boxes"])
    res["groups"] = against_groups(sizes, main["particle"], th)
    res["clusters"] = against_clusters(today, th, erosita)
    each = [halo_counts(r, th) for r in seeds]
    res["boxes"] = dict(seeds=[r["settings"]["seed"] for r in seeds], first=each[0]["first"], rows=[
        dict(z=z, counted=[q["rows"][i]["counted"] for q in each], average=each[0]["rows"][i]["average"],
             waves_of_box=[q["rows"][i]["waves_of_box"] for q in each]) for i, z in enumerate(COMPARE)])
    res["long_boxes"] = [long_waves(r, th) for r in seeds]
    lines = [family_growth(r, th) for r in seeds]
    res["families_boxes"] = {n: [q[n]["half"] for q in lines] for n in ("group", "cluster")}
    res["refined"] = refined_counts(p["RAMSES, refined"], small, th)
    res["beside"] = {"256^3 particles": beside(main, small),
                     **{n: beside(p[n], small) for n in ("steps half as long", "mesh twice as fine", "start at z = 49")}}
    return res


def coarse(file, slab):
    """The maps of one slice as the page shows them: LEVELS shades, x to the right and y upwards."""
    with np.load(file) as f:
        return np.ascontiguousarray((f["maps"][:, slab] // (256 // LEVELS)).transpose(0, 2, 1)[:, ::-1])


def picture(file, particle):
    """What the page shows besides numbers: the slice of the box with the heaviest halo of today,
    the heaviest halos in it at every epoch, and all heavy halos of today."""
    mass = lambda n: corrected(np.asarray(n, float)) * particle
    with np.load(file) as f:
        z, thick = f["z"], td.LENGTH / SLABS
        lists = [{k: f[f"{k}_{i}"] for k in ("n", "centre", "v", "critical")} for i in range(len(z))]
    now = lists[-1]
    slab = int(now["centre"][2, 0] // thick)
    marks = []
    for q in lists:
        who = np.flatnonzero(q["centre"][2] // thick == slab)[:MARKS]                      # the heaviest come first
        marks.append([[_r(q["centre"][0, j], 5), _r(q["centre"][1, j], 5), _r(np.log10(mass(q["n"][j])), 4)] for j in who])
    who = np.flatnonzero(mass(now["n"]) >= HEAVY)
    line = lambda v, digits=5: [_r(q, digits) for q in v]
    heavy = dict(mass=line(mass(now["n"][who])), critical=line(now["critical"][1, who] * particle), radius=line(now["critical"][0, who], 4),
                 **{name: line(now["centre"][d, who]) for d, name in enumerate("xyz")}, speed=line(np.linalg.norm(now["v"][:, who], axis=0), 4))
    maps = coarse(file, slab)
    return dict(slab=slab, slabs=SLABS, pixels=maps.shape[-1], levels=LEVELS, dark=DARK, bright=BRIGHT, epochs=line(z),
                sha256=hashlib.sha256(maps.tobytes()).hexdigest(), marks=marks, halos=heavy)


def boosts():
    k = np.geomspace(0.03, 12.0, 80)
    return dict(k=[_r(v) for v in k], **{str(z): [_r(v) for v in q] for z, q in zip(COMPARE, ts.boost(COMPARE, k))})


def implied_by_erosita():
    """Clusters per Mpc^3 heavier than ts.CUTS if the matter is as eROSITA finds it: with sigma8 one error lower, as measured and higher."""
    cuts, q = np.array(ts.CUTS) * 70.0 / Background().params.H0, ts.EROSITA
    return [[_r(v) for v in ts.implied(cuts, q["omega_m"], q["sigma8"] + d * q["error"])] for d in (-1, 0, 1)]


def toy(files=None):
    """A run small enough to repeat anywhere."""
    r = simulate(dict(TOY, z=(19.0, 2.0, 0.0)), files or dict(native=None, halos=None), 1)
    return dict(settings=r["settings"], put=r["put"], rows=[{k: q[k] for k in ("z", "power", "rate", "halos", "inside")} for q in r["rows"]])


def check(files, out, store, threads, only=None):
    store.mkdir(parents=True, exist_ok=True)
    names = list(plan())
    if only:
        parts([n for n in names if n in only], files, out, store, threads)
        return None
    p = parts(names, files, out, store, threads)
    file, today = store / f"{p['main']['store']}.npz", {}
    with np.load(file) as f:
        at = int(np.argmin(np.abs(f["z"] - ts.Z_GROUPS)))
        sizes = f[f"all_{at}"]
    for name in ["main"] + boxes_of(p):
        with np.load(store / f"{p[name]['store']}.npz") as f:
            n, particle = f[f"all_{len(f['z']) - 1}"], p[name]["particle"]
            today[name] = dict(particle=particle, sizes=n[n * particle > 0.8 * HEAVY].tolist())
    boost, erosita = boosts(), implied_by_erosita()
    build = json.loads(Path(files["native"]).with_suffix(".json").read_text(encoding="utf8"))
    return dict(record="today_check", settings=dict(length=td.LENGTH, seed=td.SEED, start=td.START, step=td.STEP, epochs=list(Z_OUT),
                                                    compare=list(COMPARE), least=LEAST, shown=SHOWN, masses=list(MASSES)),
                environment=dict(python=platform.python_version(), system=platform.platform(), numpy=np.__version__,
                                 kernels=build["source"], halos=ha.digest(), compiler=build["compiler"]),
                parts={n: slim(r) if n != "main" and "rows" in r and "settings" in r and "mesh" in r["settings"] and "levels" not in r["settings"]
                       else r for n, r in p.items()},
                sizes=np.bincount(sizes).nonzero()[0].tolist(), many=[int(v) for v in np.bincount(sizes) if v],
                today=today, boost=boost, erosita=erosita, picture=picture(file, p["main"]["particle"]), toy=toy(files),
                results=compare(p, sizes, today, boost, erosita))


def replay(out, rtol=1e-3):
    """Compare what follows from the stored runs once more with new calculations of theory, and
    repeat the smallest run with NumPy and SciPy alone."""
    res = read(out / RECORD)
    sizes = np.repeat(res["sizes"], res["many"])
    _same(res["results"], compare(res["parts"], sizes, res["today"], res["boost"], res["erosita"]), rtol, "results")
    if read(out / CLOCK) != json.loads(json.dumps(clock(res["parts"]["main"]))):
        raise ValueError(f"{CLOCK} does not belong to {RECORD}")
    again = toy()
    _same(res["toy"], again, rtol, "toy")
    return res


def clock(main):
    """The epochs of the main run in the form that validation/export_context.py reads."""
    s = main["settings"]
    at = td.nodes([q["a"] for q in main["rows"]], s["step"])[1]
    return dict(matched=False, initial_parameters=json.loads(json.dumps(Background().params.canonical_dict())),
                settings=dict(length=s["length"], seed=s["seed"], z0=main["rows"][0]["z"], z1=main["rows"][-1]["z"]),
                n=s["mesh"], particles_per_axis=s["n"], steps=main["steps"],
                frames=[dict(step=int(i), a=q["a"], z=1.0 / q["a"] - 1.0, age_Gyr=q["age"]) for i, q in zip(at, main["rows"], strict=True)])


def _same(a, b, rtol, name):
    if isinstance(a, dict):
        if a.keys() != b.keys():
            raise ValueError(f"{name}: other entries")
        for k in a:
            _same(a[k], b[k], rtol, f"{name}.{k}")
    elif isinstance(a, (list, tuple)):
        if len(a) != len(b):
            raise ValueError(f"{name}: other length")
        for i, (x, y) in enumerate(zip(a, b)):
            _same(x, y, rtol, f"{name}[{i}]")
    elif isinstance(a, (int, float)) and not isinstance(a, bool):
        if not math.isclose(a, b, rel_tol=rtol, abs_tol=rtol):
            raise ValueError(f"{name}: {a} stored, {b} now")
    elif a != b:
        raise ValueError(f"{name}: {a} stored, {b} now")


def report(res):
    q, main = res["results"], res["parts"]["main"]
    last = main["rows"][-1]
    print(f"today: {main['settings']['n']}^3 particles, {main['steps']} steps, energy {100 * main['energy']:.2f}%, "
          f"{last['halos']} halos, the heaviest {last['heaviest']:.2e} suns, {100 * last['inside']:.0f}% of the matter in halos")
    for r in q["long"]:
        print(f"  z {r['z']:4}: longest waves over linear theory {r['all']:.4f} {r['shells']}")
    for r in q["waves"]:
        print(f"  z {r['z']:4}: power over HMCode2020", " ".join(f"{k:.2f}:{v:.3f}" for k, v in zip(r["k"], r["ratio"])))
    for name in ("halos", "boxes"):
        for r in q[name]["rows"]:
            many = r["counted"] if name == "halos" else np.sum(r["counted"], axis=0).tolist()
            scale = 1 if name == "halos" else len(r["counted"])
            own = r["waves_of_box"] if name == "halos" else np.sum(r["waves_of_box"], axis=0).tolist()
            print(f"  {name} z {r['z']:4}: counted over formula", " ".join(
                f"{MASSES[q[name]['first'] + i]:.2f}:{n}/{m * scale:.0f}/{o:.0f}" for i, (n, m, o) in enumerate(zip(many, r["average"], own)) if m * scale > 3))
    for name, r in q["surveys"].items():
        print(f"  {name}: chi2 {r['chi2_theory']} theory, {r['chi2_boxes']} boxes, {len(r['points'])} points")
    print("  clusters:", {k: v for k, v in q["clusters"].items() if k != "boxes"})
    for name, r in q["groups"].items():
        print(f"  {name}: chi2 {r['chi2']} for {r['used']} bins, theory {r['chi2_theory']} for {len(r['points'])}")
    for name, r in q["families"].items():
        print(f"  {name}: {r['halos']} halos of {r['mass']:.2e} suns, half at z {r['half']} (formulas {r['half_theory']} and {r['half_correa']})")
    for name, rows in q["beside"].items():
        print(f"  {name} over 128^3:", *(f"z {r['z']}: {r['power'][::4]} halos {r['halos']}" for r in rows if r["z"] in (2.0, 0.0)))
    for r in res["parts"]["RAMSES, refined"]["rows"]:
        print(f"  RAMSES z {r['z']}: apart {r['apart']} halos {r['counts']} pairs {r.get('pairs')}")
    for n in GAS:
        for r in res["parts"][f"gas {n}^3"]["rows"]:
            print(f"  gas {n}^3 z {r['z']}: {r['apart']['0_2']} {r['no_pressure']}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=Path("runs"))
    for name in ("native", "halos", "ramses"):
        ap.add_argument(f"--{name}", type=Path)
    ap.add_argument("--store", type=Path)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--only", nargs="*", help="work out these parts and stop: " + ", ".join(plan()))
    ap.add_argument("--replay", action="store_true")
    args = ap.parse_args()
    if args.replay:
        report(replay(args.out))
        return
    files = {n: str(getattr(args, n).resolve(strict=True)) for n in ("native", "halos", "ramses")}
    res = check(files, args.out, args.store.resolve(), args.threads, args.only)
    if res:
        write(args.out / RECORD, res)
        write(args.out / CLOCK, clock(res["parts"]["main"]))
        report(res)


if __name__ == "__main__":
    main()
