"""Tests of the halo that is run again in finer detail: validation/zoom.py (the nested start), tree.py and
tree.cpp (gravity), clumps.py and clumps.cpp (small clumps and maps), milky_way.py and
milky_way_sky.py, ramses/zoom.py, and the stored evidence (runs/milky_way_check.json)."""

import json
import math
import os
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "milky_way_check.json"
_LIBRARIES, _FOLDER = {}, None


def _module(name):
    try:
        import numpy  # noqa: F401
        import scipy  # noqa: F401
    except ImportError:
        raise unittest.SkipTest("needs numpy and scipy")
    from importlib import import_module
    return import_module("validation." + name)


def _library(name, threads=1):
    """tree.cpp, clumps.cpp or halos.cpp, compiled once for all tests."""
    global _FOLDER
    module = _module(name)
    if not shutil.which("g++"):
        raise unittest.SkipTest("needs g++")
    if name not in _LIBRARIES:
        if _FOLDER is None:
            _FOLDER = TemporaryDirectory()
        _LIBRARIES[name] = module.build(Path(_FOLDER.name) / f"{name}.so")
    return module.library(_LIBRARIES[name], threads)


def tearDownModule():
    if _FOLDER is not None:
        try:
            _FOLDER.cleanup()
        except OSError:                                       # Windows keeps a loaded library
            pass


def _evidence():
    return json.loads(EVIDENCE.read_text(encoding="utf8"))


class Start(unittest.TestCase):
    """The nested start, on a small analogue: a box with 16 cells along a side."""

    def setUp(self):
        self.zo, self.td = _module("zoom"), _module("today")
        import numpy as np
        self.np = np
        self.td.WORKERS, self.box = 1, self.zo.BOX
        self.zo.BOX = 4
        k = np.geomspace(0.006, 12.0, 300)
        self.table = k, 150.0 * (k / 0.05) / (1.0 + (k / 0.05) ** 2) ** 1.6

    def tearDown(self):
        self.zo.BOX = self.box

    def test_growth_against_the_differential_equation(self):
        np, td = self.np, self.td
        bg = _module("today_check").setting(True)
        pace = self.zo.Growth(bg.Omega_m0)
        D, rate = td.growth(np.array([0.01, 0.05, 1.0]), np.array([pace.rate(0.01)]), bg)
        for i, a in enumerate((0.01, 0.05, 1.0)):
            self.assertAlmostEqual(pace.D(a) / pace.D(0.01) / D[i, 0], 1.0, delta=2e-5)
            self.assertAlmostEqual(pace.rate(a), rate[i, 0], delta=1e-4)
            self.assertAlmostEqual(pace.E(a), bg.E(a), delta=1e-9 * pace.E(a))

    def test_second_order_waves_against_one_large_transform(self):
        np, td = self.np, self.td
        f = self.zo.waves(self.table, 5, least=160.0)
        g = self.zo.second(f, [80.0] * 3)
        n, inner, outer = 32, np.r_[0:8, 8:16], np.r_[0:8, 24:32]
        place = np.ix_(outer, outer, np.arange(9)), np.ix_(inner, inner, np.arange(9))
        c, mine = np.zeros((2, n, n, n // 2 + 1), complex)
        c[place[0]] = f[0].c[place[1]]
        c += f[1].c
        k = [2.0 * math.pi / td.LENGTH * v.astype(float) for v in td.numbers(n)]
        k2 = sum(v * v for v in k)
        k2[0, 0, 0] = np.inf
        here = n ** 3 * td._phase(n)
        full = td._second(c * here, k, k2, n) / here
        mine[place[0]] = g[0].c[place[1]]
        mine += g[1].c * np.exp(-1j * sum(q * o for q, o in zip(k, g[1].origin)))
        highest = np.maximum(np.maximum(abs(td.numbers(n)[0]), abs(td.numbers(n)[1])), td.numbers(n)[2]) < 16
        self.assertLess(float(np.linalg.norm((mine - full)[highest]) / np.linalg.norm(full[highest])), 1e-10)
        # and the displacement at the points of a lattice
        pace = self.zo.Growth(0.31)
        points = [(np.arange(n) + 0.5) * td.LENGTH / n] * 3
        x, u = self.zo.start(f, g, 5, points, 0.1, pace)
        for d in range(3):
            one, two = (1j * k[d] / k2 * q * here for q in (c, full))
            np.testing.assert_allclose(x[d], np.fft.irfftn((one + two) * highest, s=(n,) * 3, axes=(0, 1, 2)), atol=1e-9 * abs(x).max())
            speed = 0.01 * pace.E(0.1) * pace.rate(0.1)
            np.testing.assert_allclose(u[d], speed * np.fft.irfftn((one + 2.0 * two) * highest, s=(n,) * 3, axes=(0, 1, 2)), atol=1e-9 * abs(u).max())

    def test_short_waves_are_as_strong_as_they_should_be(self):
        np, td = self.np, self.td
        for sheet in self.zo.waves(self.table, 7, least=20.0):
            i = td.numbers(sheet.n)
            k = sheet.unit * np.sqrt((i[0] ** 2 + i[1] ** 2 + i[2] ** 2).astype(float))
            there = np.abs(sheet.c) > 0.0
            size = np.abs(sheet.c[there]) ** 2 * sheet.side ** 3 / np.exp(np.interp(np.log(k[there]), np.log(self.table[0]), np.log(self.table[1])))
            self.assertAlmostEqual(float(size.mean()), 1.0, delta=5.0 / math.sqrt(there.sum()))

    def test_layers_fill_the_box_once(self):
        np, zo = self.np, self.zo
        cells = np.array([[15, 0, 1, 15, 0], [3, 3, 3, 4, 4], [7, 7, 7, 7, 8]])              # across the edge of the box
        layers = zo.Layers(cells, 4, 6, low=4, pad=1, rim=1)
        many = layers.particles()
        self.assertEqual(many[6] % 64, 0)
        self.assertEqual(sum(n * 8 ** -l for l, n in many.items()), 1.0)
        for l in range(4, 7):
            self.assertEqual(int(layers.begin(l).sum()), many[l])
        # every wanted cell holds the finest particles
        corner, _ = layers.frame[6]
        fine = (np.array(np.nonzero(layers.begin(6))) + corner[:, None]) // 4
        have = {tuple(q) for q in ((fine + layers.shift[:, None]) % 16).T.tolist()}
        self.assertTrue({tuple(q) for q in cells.T.tolist()} <= have)
        # a start without waves is the lattice itself
        still = lambda l: self.np.zeros((2, 3) + layers.begin(l).shape)
        x, _, kind = zo.particles(layers, still)
        mass = 8.0 ** -(4.0 + kind)
        self.assertAlmostEqual(float(mass.sum()), 1.0, delta=1e-12)
        np.testing.assert_allclose((x * mass).sum(axis=1), 80.0, atol=1e-9)

    def test_a_second_region_gets_light_particles_too(self):
        np, zo = self.np, self.zo
        cells = np.array([[15, 0, 1, 15, 0], [3, 3, 3, 4, 4], [7, 7, 7, 7, 8]])
        wide = (np.array(np.meshgrid(np.arange(-4, 6), np.arange(0, 8), np.arange(4, 11), indexing="ij")).reshape(3, -1)) % 16
        alone, both = (zo.Layers(cells, 4, 6, low=4, pad=1, rim=1, also=q) for q in (None, {5: (wide, 4)}))
        self.assertEqual(alone.particles()[6], both.particles()[6])
        self.assertEqual(sum(n * 8 ** -l for l, n in both.particles().items()), 1.0)
        self.assertEqual(both.particles()[4], 16 ** 3 - wide.shape[1])                          # all of it, and the first region lies inside
        corner, _ = both.frame[4]
        heavy = (np.array(np.nonzero(both.begin(4))) + corner[:, None] + both.shift[:, None]) % 16
        self.assertFalse({tuple(q) for q in heavy.T.tolist()} & {tuple(q) for q in wide.T.tolist()})
        self.assertEqual((both.extent(), both.extent(5)), (alone.extent(), 10 * 10.0))

    def test_a_region_is_closed_and_grown(self):
        np, zo = self.np, self.zo
        ring = np.array([(x, y, 5) for x in (4, 5, 6) for y in (4, 5, 6) if (x, y) != (5, 5)]).T
        full = {tuple(q) for q in zo.filled(ring, 4, grow=0).T.tolist()}
        self.assertEqual(len(full), 9)
        self.assertEqual(zo.filled(ring, 4, grow=1).shape[1], 5 * 5 * 3)
        np.testing.assert_array_equal(zo.origin_cells(np.array([0, 17, 4095]), 16), [[0, 0, 15], [0, 1, 15], [0, 1, 15]])


class Gravity(unittest.TestCase):
    def setUp(self):
        self.tree, self.td = _module("tree"), _module("today")
        import numpy as np
        self.np, self.lib = np, _library("tree")
        self.td.WORKERS = 1
        rng = np.random.default_rng(1)
        self.om, self.few, many = 0.31, 200, 800
        x = np.concatenate([rng.random((3, self.few)) * 160.0, 80.0 + rng.standard_normal((3, many)) * 2.0], axis=1)
        self.x, self.kind = x % 160.0, np.r_[np.zeros(self.few, np.uint8), np.ones(many, np.uint8)]
        self.mass, self.rng = np.array([0.8 / self.few, 0.2 / many]), rng

    def world(self, x=None, soft=(1e-5, 1e-5), **options):
        x = self.x if x is None else x
        return self.tree.World(self.lib, x, self.np.zeros_like(x), self.kind, self.mass, self.np.array(soft), self.om,
                               **{**dict(mesh=128, threads=1), **options})

    def exact(self, who):
        """The force of all images of all particles (Ewald's sum)."""
        from scipy.special import erfc
        np, L, x = self.np, 160.0, self.x
        m, alpha = self.mass[self.kind] * 1.5 * self.om * L ** 3 / (4.0 * math.pi), 2.0 / L
        n = np.array(np.meshgrid(*[np.arange(-4, 5)] * 3)).reshape(3, -1).T
        square, out = (n ** 2).sum(axis=1), np.zeros((3, len(who)))
        waves, images = n[(square > 0) & (square <= 26)], n[square <= 12]
        for a, i in enumerate(who):
            r = (x - x[:, i:i + 1]).T
            r -= L * np.round(r / L)
            for s in images:
                q = r + s * L
                d = np.sqrt((q ** 2).sum(axis=1))
                own = d == 0.0
                d[own] = 1.0
                out[:, a] += (m * ~own / d ** 3 * (erfc(alpha * d) + 2.0 * alpha * d / math.sqrt(math.pi) * np.exp(-(alpha * d) ** 2))) @ q
            k2 = (2.0 * math.pi / L) ** 2 * (waves ** 2).sum(axis=1)
            phase = 2.0 * math.pi / L * (r @ waves.T)
            out[:, a] += 4.0 * math.pi / L ** 3 * ((m @ np.sin(phase)) * np.exp(-k2 / (4.0 * alpha ** 2)) / k2) @ (2.0 * math.pi / L * waves)
        return out

    def test_forces_against_the_exact_sum(self):
        np = self.np
        who = np.r_[self.rng.choice(self.few, 20, False), self.few + self.rng.choice(800, 30, False)]
        ref = self.exact(who)
        size = np.sqrt((ref ** 2).sum(axis=0))
        for options, middle, most in ((dict(open=1e-9, widest=0.05), 6e-4, 5e-3), ({}, 1.5e-3, 2e-2)):
            near, far = self.world(**options).forces()
            off = np.sqrt((((near + far)[:, who] - ref) ** 2).sum(axis=0)) / size
            self.assertLess(float(np.median(off)), middle)
            self.assertLess(float(off.max()), most)

    def test_the_energy_changes_by_the_work_of_the_force(self):
        np = self.np
        exact = dict(soft=(0.5, 0.05), open=1e-9, widest=0.02)
        w = self.world(**exact)
        near, far = w.forces()
        d, h = self.rng.standard_normal(self.x.shape), 3e-3
        up, down = (self.world((self.x + s * h * d) % 160.0, **exact).energy(1.0)[1] for s in (1.0, -1.0))
        work = -float((self.mass[self.kind] * ((near + far) * d)).sum())
        self.assertAlmostEqual((up - down) / (2.0 * h) / work, 1.0, delta=0.01)
        # where the force is split between tree and mesh makes no difference
        self.assertAlmostEqual(self.world(split=1.6, **exact).energy(1.0)[1] / w.energy(1.0)[1], 1.0, delta=1e-4)
        pull = self.mass[self.kind] * (near + far)
        self.assertLess(float(abs(pull.sum(axis=1)).max()), 1e-5 * float(np.sqrt((pull ** 2).sum())))

    def test_a_small_wave_grows_as_it_should(self):
        # a plane wave in a lattice: the growing mode of a universe with a cosmological constant
        np, n = self.np, 16
        pace = _module("zoom").Growth(self.om)
        q = (np.indices((n,) * 3).reshape(3, -1) + 0.5) * 160.0 / n
        wave = np.sin(2.0 * math.pi * q[0] / 160.0)
        a, b, size = 0.05, 0.2, 0.2
        move = np.zeros_like(q)
        move[0] = size * wave
        x, u = (q + move) % 160.0, a * a * pace.E(a) * pace.rate(a) * move
        w = self.tree.World(self.lib, x, u, np.zeros(n ** 3, np.uint8), np.array([n ** -3.0]), np.array([0.2]), self.om, mesh=32, threads=1)
        w.march([a, b], 0.05)
        x, u = w.state()
        d = x - q
        d -= 160.0 * np.round(d / 160.0)
        high = 2.0 * float(np.mean(d[0] * wave))
        self.assertAlmostEqual(high / size / (pace.D(b) / pace.D(a)), 1.0, delta=0.02)
        self.assertLess(float(abs(d[1:]).max()), 0.02 * high)
        self.assertAlmostEqual(2.0 * float(np.mean(u[0] * wave)) / (b * b * pace.E(b) * pace.rate(b) * high), 1.0, delta=0.02)

    def test_a_stopped_run_goes_on(self):
        np, mw = self.np, _module("milky_way")
        bg = type("Matter", (), dict(Omega_b=0.05, Omega_cdm=0.26))()
        q = (np.indices((16,) * 3).reshape(3, -1) + 0.5) * 10.0
        x = (q + np.random.default_rng(2).standard_normal(q.shape)) % 160.0
        epochs, kept = [0.1, 0.15, 0.2], []
        for stopped in (False, True):
            with TemporaryDirectory() as folder:
                folder = Path(folder)
                np.savez(folder / "start.npz", x=x, u=np.zeros_like(x), kind=np.zeros(4096, np.uint8), low=4, high=4, a=0.05)
                go = lambda say: mw.follow(folder, epochs, bg, self.lib, step=0.05, threads=1, say=say, mesh=32)

                def stop(line):
                    if line.startswith("a 0.1500"):
                        raise KeyboardInterrupt
                if stopped:
                    self.assertRaises(KeyboardInterrupt, go, stop)
                    self.assertTrue((folder / "state.npz").exists() and not (folder / "done.json").exists())
                rows = go(None)
                self.assertTrue((folder / "done.json").exists() and not (folder / "state.npz").exists())
                with np.load(folder / "003.npz") as f:
                    kept.append((rows, f["x"], f["u"]))
        (one, x1, u1), (two, x2, u2) = kept
        self.assertEqual([r["a"] for r in one], [r["a"] for r in two])
        self.assertEqual([r["steps"] for r in one], [r["steps"] for r in two])
        again = two[-1]["forces"] - one[-1]["forces"]                 # it works out every force anew where it goes on
        self.assertTrue(4096 <= again <= 3 * 4096, again)
        d = (x2 - x1 + 80.0) % 160.0 - 80.0
        self.assertLess(float(abs(d).max()), 1e-3)                    # a new tree, and so forces that differ a little
        self.assertLess(float(abs(u2 - u1).max()), 1e-3 * float(abs(u1).max()))

    def test_a_wrong_mass_is_refused(self):
        self.mass = self.mass * 1.1
        self.assertRaises(ValueError, self.world)


class Clumps(unittest.TestCase):
    def setUp(self):
        self.cl = _module("clumps")
        import numpy as np
        self.np, self.lib, self.rng = np, _library("clumps"), np.random.default_rng(3)

    def sphere(self, n, mass, core):
        """Places and speeds of a sphere of Plummer in balance (Aarseth, Henon & Wielen 1974)."""
        np, rng = self.np, self.rng
        r = core / np.sqrt(rng.random(n) ** (-2.0 / 3.0) - 1.0)

        def way():
            q = rng.standard_normal((3, n))
            return q / np.sqrt((q ** 2).sum(axis=0))
        share = []
        while len(share) < n:
            x, y = rng.random(4 * n), rng.random(4 * n) * 0.1
            share += list(x[y < x * x * (1.0 - x * x) ** 3.5])
        return r * way(), np.array(share[:n]) * np.sqrt(2.0 * self.cl.G * mass) * (r * r + core * core) ** -0.25 * way()

    def test_clumps_in_a_large_sphere_are_found(self):
        np, m = self.np, 1e6
        x, v = self.sphere(12000, 12000 * m, 0.02)
        part = [np.zeros(12000, int)]
        small = ((700, 0.0009, (0.03, 0.0, 0.0), (0.0, 60.0, 0.0)), (200, 0.0006, (0.0, 0.045, 0.0), (0.0, 0.0, 50.0)),
                 (60, 0.0004, (-0.05, 0.03, 0.0), (0.0, 40.0, 0.0)))
        for k, (n, core, place, speed) in enumerate(small, 1):
            p, q = self.sphere(n, n * m, core)
            near = (p ** 2).sum(axis=0) < (6.0 * core) ** 2
            x, v = np.c_[x, p[:, near] + np.array(place)[:, None]], np.c_[v, q[:, near] + np.array(speed)[:, None]]
            part.append(np.full(int(near.sum()), k))
        part, order = np.concatenate(part), self.rng.permutation(x.shape[1])
        x, v, part = x[:, order], v[:, order], part[order]
        c = self.cl.Clumps(x, v, 0.0, m, 5e-5, self.lib)
        self.assertLess(float(np.linalg.norm(c.centre[:, 0])), 0.003)
        found = {}
        for k in range(1, len(c.n)):
            members = np.bincount(part[c.owner == k], minlength=4)
            j = int(np.argmax(members))
            if j:
                found[j] = members[j] / np.sum(part == j), np.linalg.norm(c.centre[:, k] - small[j - 1][2]), c.top[k]
        self.assertEqual(sorted(found), [1, 2, 3])
        for j, (share, off, top) in found.items():
            n, core, *_ = small[j - 1]
            self.assertGreater(share, 0.6)
            self.assertLess(off, core)
            self.assertAlmostEqual(top / math.sqrt(self.cl.G * n * m / core * 2.0 / 3.0 ** 1.5), 1.0, delta=0.12)
        self.assertTrue(np.all(c.energy[c.owner >= 0] < 0.0))

    def test_nothing_is_found_in_a_hot_cloud(self):
        np = self.np
        x, v = self.rng.random((3, 2000)), 1000.0 * self.rng.standard_normal((3, 2000))
        c = self.cl.Clumps(x, v, 0.0, 1e3, 1e-3, self.lib)
        self.assertEqual(len(c.n), 0)
        self.assertTrue(np.all(c.owner == -1))

    def test_distance_to_neighbours_and_a_picture(self):
        np = self.np
        x = self.rng.random((3, 3000)) - 0.5
        h = self.cl.widths(x, self.lib, 20)
        for i in (0, 17, 2999):
            d = np.sort(np.sqrt(((x - x[:, i:i + 1]) ** 2).sum(axis=0)))
            self.assertAlmostEqual(h[i], d[19], delta=1e-5)
        # nothing is lost between the cells of a picture that is wide enough, and the slice counts
        for deep, want in ((1.0, 3000), (0.2, int(np.sum(abs(x[2]) < 0.2)))):
            p = self.cl.picture(x, h, 2.0, 1.0, deep, 64, self.lib)
            self.assertAlmostEqual(float(p.sum()) * (2.0 / 64) ** 2 / (2.0 * want), 1.0, delta=2e-3)
        one = self.cl.picture(np.array([[0.3], [-0.2], [0.0]]), np.array([0.01]), 1.0, 1.0, 1.0, 64, self.lib)
        self.assertEqual(np.unravel_index(int(np.argmax(one)), one.shape), (41, 25))


class Followed(unittest.TestCase):
    """Clumps followed from one epoch to the next (validation/milky_way.py), on lists made by hand."""

    def setUp(self):
        self.mw = _module("milky_way")
        import numpy as np
        self.np = np

    def epoch(self, a, clumps, particles=4000):
        """What mw.catalogue gives for clumps = [(their particles, the deepest first; x of the middle [Mpc])]."""
        np, mw = self.np, self.mw
        owner, core = np.full(particles, -1, np.int32), np.full((len(clumps), mw.CORE), -1, np.int32)
        for j, (who, _) in enumerate(clumps):
            owner[who] = j
            core[j, :min(mw.CORE, len(who))] = who[:mw.CORE]
        many = len(clumps)
        now = dict(n=np.array([len(w) for w, _ in clumps]), centre=np.array([[x, 0.0, 0.0] for _, x in clumps]).T, v=np.zeros((3, many)), top=np.zeros(many),
                   at=np.zeros(many), group=np.zeros(many, int), first=np.arange(many) == 0)
        return now, owner, core

    def story(self):
        """A halo of 2000 particles; A passes through it unseen once, B falls in and dissolves, C never comes near."""
        np = self.np
        halo, a, b, c = np.arange(2000), np.arange(2000, 2300), np.arange(2300, 2800), np.arange(3000, 3100)
        lists = [self.epoch(0.5, [(halo, 0.0), (b, 2.0), (a, 1.0), (c, 5.0)]),
                 self.epoch(0.6, [(halo, 0.0), (b[:300], 0.1), (a[:250], 0.15), (c, 5.0)]),
                 self.epoch(0.7, [(np.concatenate([halo, b, a]), 0.0), (c, 5.0)]),                      # A is overlooked, B is gone
                 self.epoch(0.8, [(np.concatenate([halo, b]), 0.0), (c, 5.0), (a[:200], 0.1)])]
        scale = [0.5, 0.6, 0.7, 0.8]
        run = type("Run", (), dict(a=scale, particle=1e6))()
        from unittest.mock import patch
        with patch.object(self.mw, "catalogue", side_effect=lists):
            fam = self.mw.families(run, None, epochs=range(4))
        rows = [dict(a=a_, centre=[0.0, 0.0, 0.0], radius_kpc=200.0) for a_ in scale]
        return self.mw.lives(fam, rows, run.particle)

    def test_a_clump_is_found_again_after_it_was_overlooked(self):
        fam = self.story()
        last = fam[-1]
        self.assertEqual([int(v) for v in last["before"][:, 2]], [1, 2])                                 # A comes from two epochs earlier
        self.assertEqual([int(v) for v in last["before"][:, 1]], [2, 1])
        self.assertEqual((last["peak"][2], last["peaked"][2], last["entered"][2]), (3e8, 0, 1))
        self.assertEqual((last["entered"][1], last["main"]), (-1, 0))

    def test_the_same_clumps_with_more_particles(self):
        np, mw = self.np, self.mw
        place = np.array(np.meshgrid(*[np.arange(16)] * 3, indexing="ij")).reshape(3, -1)[:, :4000] + 20
        origin = (2 * place[:, :, None] + np.array(np.meshgrid([0, 1], [0, 1], [0, 1], indexing="ij")).reshape(3, 1, 8)).reshape(3, -1)
        mix = np.random.default_rng(1).permutation(origin.shape[1])                                  # the finer particles in another order
        number = np.argsort(mix)
        fine = lambda who: number[(8 * np.asarray(who)[:, None] + np.arange(8)).ravel()]
        halo, a, b, c = np.arange(2000), np.arange(2000, 2300), np.arange(2300, 2800), np.arange(3000, 3100)
        lists = [self.epoch(1.0, [(halo, 0.0), (b, 2.0), (a, 1.0), (c, 5.0)]),                        # B has dissolved in the finer run
                 self.epoch(1.0, [(fine(np.concatenate([halo, b])), 0.0), (fine(c), 5.0), (fine(a), 1.0)], 32000)]
        run = lambda o, high: type("Run", (), dict(a=[0.5, 1.0], origin=o.astype(np.int32), high=high))()
        from unittest.mock import patch
        with patch.object(mw, "catalogue", side_effect=lists):
            self.assertEqual(mw.shared(run(place, 6), run(origin[:, mix], 7), None)[2].tolist(), [0, -1, 2, 1])

    def test_how_many_clumps_two_runs_have_in_common(self):
        k = dict(particles=[300, 150, 120, 60], mass=[3.0, 1.5, 1.2, 0.6], top=[20.0, 16.0, 15.0, 12.0],
                 also=dict(mass=[3.3, None, 0.6, 0.6], top=[20.0, None, 12.0, 18.0], apart_kpc=[5.0, None, 15.0, 10.0]))
        some, more, most = _module("milky_way_check").in_common(k)
        self.assertEqual([(q["least"], q["of"], q["found"]) for q in (some, more, most)], [(50, 4, 3), (100, 3, 2), (200, 1, 1)])
        self.assertEqual((some["mass"][1], some["top"][1], some["apart_kpc"][1], most["mass"]), (1.0, 1.0, 10.0, [1.1, 1.1, 1.1]))

    def test_a_clump_that_dissolved_is_counted_once(self):
        mass, when, came = self.mw.dissolved(self.story())
        self.assertEqual((mass.tolist(), when.tolist(), came.tolist()), ([5e8], [1], [1]))                 # B with its largest mass


class TwoSearches(unittest.TestCase):
    """The same clumps found in two ways (validation/rockstar.py and milky_way_check.two_searches)."""

    def test_clumps_are_matched_by_their_place(self):
        check = _module("milky_way_check")
        import numpy as np
        place = np.array([[0.0, 0.1, 0.2, 0.0, 0.3], [0.0, 0.0, 0.0, 0.15, 0.0], [0.0, 0.0, 0.0, 0.0, 0.0]])      # Mpc; the first is the halo
        found = type("Clumps", (), dict(centre=place, n=np.array([5000, 200, 100, 60, 30]), top=np.array([180.0, 30.0, 20.0, 15.0, 10.0])))()
        halo = type("Halo", (), dict(clumps=found, centre=np.array([80.0, 80.0, 80.0]), r200=180.0, r50=(1.0, 350.0)))()
        there = place[:, [3, 1, 0, 4]] + 80.0 + np.array([0.001, 0.0, 0.0])[:, None]                      # without the third
        q = dict(x=there, n=np.array([50.0, 220.0, 5100.0, 15.0]), mass=np.array([1e8, 1e9, 1e12, 1e7]), top=np.array([15.0, 32.0, 181.0, 9.0]), at=np.ones(4))
        r = check.two_searches(halo, q)
        self.assertEqual((r["halo"]["mass"], r["halo"]["top"], r["halo"]["apart_kpc"]), (1e12, 181.0, 1.0))
        self.assertEqual((r["here"], r["there"]), (dict(of=3, found=2), dict(of=2, found=2)))
        self.assertEqual([c["here"]["particles"] for c in r["counts"]], [[2, 2, 1], [4, 3, 2]])
        self.assertEqual([c["there"]["particles"] for c in r["counts"]], [[2, 2, 1], [2, 2, 1]])
        self.assertEqual(r["counts"][1]["here"]["speed"], [3, 3, 2, 1, 1, 0])
        self.assertAlmostEqual(r["particles"][1], (200 / 220 + 60 / 50) / 2, places=3)

    @unittest.skipIf(os.name == "nt", "starts a script by its first line")
    def test_units_of_rockstar(self):
        find = _module("rockstar").find
        import numpy as np
        with TemporaryDirectory() as folder:
            fake = Path(folder) / "rockstar"                       # one halo at the middle of what it is given
            fake.write_text(f'''#!{sys.executable}
import sys
about = dict(line.split(" = ") for line in open(sys.argv[2]))
rows = [[float(v) for v in line.split()] for line in open(sys.argv[3])]
middle = [sum(r[d] for r in rows) / len(rows) for d in range(3)]
with open("halos_0.0.ascii", "w") as f:
    print("#id m200c mbound_200c vmax rvmax x y z", "#a = 1", sep="\\n", file=f)
    print(0, 3e10, len(rows) * float(about["PARTICLE_MASS"]), rows[0][3], 7.0, *middle, file=f)
''', encoding="utf8")
            fake.chmod(0o755)
            x = np.array([[10.0, 10.2], [20.0, 20.2], [30.0, 30.4]])
            q = find(fake, x, np.full((3, 2), 25.0), 2e6, 1e-3, 0.7, 0.3, 160.0)
        np.testing.assert_allclose(q["x"][:, 0], [10.1, 20.1, 30.2], atol=1e-6)
        np.testing.assert_allclose([q[k][0] for k in ("n", "mass", "top", "at")], [2.0, 3e10 / 0.7, 25.0, 10.0], rtol=1e-6)


class SecondCode(unittest.TestCase):
    """A start handed to GIZMO, and its outputs taken back (validation/gizmo.py)."""

    def test_there_and_back(self):
        gizmo, mw = _module("gizmo"), _module("milky_way")
        import numpy as np
        rng = np.random.default_rng(7)
        kind = np.array([0, 2, 1, 2, 5, 0, 5])
        bg = type("Background", (), dict(Omega_b=0.05, Omega_cdm=0.26, params=type("Params", (), dict(H0=67.0))()))()
        starts = [dict(x=rng.uniform(0.0, 160.0, (3, 7)), u=rng.normal(size=(3, 7)), kind=kind.astype(np.uint8), low=5, high=10, a=a,
                       shift=np.zeros(3, int), origin=np.zeros((3, 3), int)) for a in (0.01, 0.25, 1.0)]
        with TemporaryDirectory() as folder:
            folder = Path(folder)
            for i, s in enumerate(starts):
                np.savez(folder / f"{i}.npz", **s)
                gizmo.prepare(folder / f"run{i}" / "gizmo", folder / f"{i}.npz", bg, [0.25, 1.0], share=50.0)
                a, x, u, mass = gizmo.read(folder / f"run{i}" / "gizmo" / "start")
                self.assertAlmostEqual(a, s["a"])
                np.testing.assert_allclose(x, s["x"], atol=1e-9)
                np.testing.assert_allclose(u, s["u"], atol=1e-12)
                np.testing.assert_allclose(mass / mass[0], 0.125 ** kind)
            self.assertAlmostEqual(float(mass[0]) * 2 ** 15 / (2.77536627e11 * 0.67 ** 2 * 0.31 * 160.0 ** 3), 1.0)           # one of 32^3 that fill the box
            work = folder / "run0" / "gizmo"
            about = dict(row.split() for row in (work / "params").read_text(encoding="ascii").splitlines())
            for name, level in dict(Halo=10, Disk=9, Stars=7, Bndry=5).items():                                               # from the lightest to all of the heaviest
                self.assertAlmostEqual(float(about["Softening" + name]), 160.0 * 0.67 / 2 ** level / 50.0)
            self.assertEqual((about["InitCondFile"], about["SofteningHalo"]), ("start", about["SofteningHaloMaxPhys"]))
            for i in (1, 2):                                          # what GIZMO would leave
                (folder / f"run{i}" / "gizmo" / "start").rename(work / "out" / f"snapshot_{i - 1:03d}")
            (work / "gizmo.log").write_text("Sync-Point 0\nPM-Step. Total:            7           0    Sum:          7\nSync-Point 1\nTotal active:      3    0\n", encoding="ascii", newline="\n")
            gizmo.collect(folder / "run0", folder / "0.npz", 50.0, 12.0, 4)
            run = mw.Run(folder / "run0", bg)
            self.assertEqual((run.a, run.share, run.fine.tolist()), ([0.01, 0.25, 1.0], 50.0, [4, 6]))
            for i, s in enumerate(starts):
                x, v = run.load(i)
                np.testing.assert_allclose(x, s["x"], rtol=1e-6)
                np.testing.assert_allclose(v, s["u"] * 67.0 / s["a"], rtol=1e-6)
            self.assertEqual(json.loads((folder / "run0" / "log.json").read_text(encoding="utf8")), [dict(steps=2, forces=10)])
            self.assertFalse((work / "out").exists())


class Way(unittest.TestCase):
    def test_how_far_the_rest_of_the_box_has_come(self):
        import numpy as np
        mw = _module("milky_way")
        n, L = 16, 160.0
        home = (np.array(np.meshgrid(*[np.arange(n)] * 3, indexing="ij")).reshape(3, -1) + 0.5) * L / n
        long = lambda q: np.array([4.0 * np.sin(2.0 * math.pi * q[0] / L), np.zeros(q.shape[1]), np.zeros(q.shape[1])])
        short = lambda q: np.array([np.zeros(q.shape[1]), np.zeros(q.shape[1]), np.where((q[0] * n / L).astype(int) % 2, 3.0, -3.0)])

        class Fake:
            low = 4

            def __init__(self, order, strong, weak, a):
                self.q, self.kind, self.a = home[:, order], np.zeros(len(order), int), a
                self.strong, self.weak = strong, weak

            def load(self, i):
                grown = (0.01, 0.5, 1.0)[i] if len(self.a) == 3 else (0.01, 1.0)[i]
                return (self.q + grown * (self.strong * long(self.q) + self.weak * short(self.q))) % L, None
        rng = np.random.default_rng(3)
        one, two = Fake(rng.permutation(n ** 3)[:-5], 0.9, 0.5, [0.01, 1.0]), Fake(np.arange(n ** 3), 1.0, 1.0, [0.01, 0.5, 1.0])
        alone, *blocks = mw.carried(one, two, (2, 4))
        self.assertAlmostEqual(alone, (0.9 * 8.0 + 0.5 * 9.0) / (8.0 + 9.0), delta=2e-3)                                  # both waves, by their mean squares
        for v in blocks:                                              # the short one is gone from the middles of blocks
            self.assertAlmostEqual(v, 0.9, places=9)


class Place(unittest.TestCase):
    """The halo in the box that it was picked from, and the blocks of cells around it."""

    def setUp(self):
        self.mw = _module("milky_way")
        import numpy as np
        self.np = np

    def test_mass_around_a_place_at_the_edge_of_the_box(self):
        np, mw = self.np, self.mw
        rng = np.random.default_rng(3)
        way = rng.standard_normal((3, 900))
        ball = way / np.sqrt((way ** 2).sum(axis=0)) * 0.3 * rng.random(900)                     # as many in every shell of the same width
        b = object.__new__(mw.Box)
        b.x, b.mass = ((ball + np.array([[159.95], [80.0], [0.04]])) % 160.0).astype(np.float32), 2.0
        got = b.around([159.8, 80.1, 0.2], [75.0, 150.0, 300.0, 1000.0])
        np.testing.assert_allclose(got, [450.0, 900.0, 1800.0, 1800.0], rtol=0.08)
        self.assertEqual(got[-1], 1800.0)

    def test_cells_around_a_halo(self):
        np, mw = self.np, self.mw
        b = object.__new__(mw.Box)
        n = 256 ** 3
        b.x = np.zeros((3, n), np.float32)                                                             # nothing but one particle is near
        b.x[0], number = 50.0, (255 * 256 + 3) * 256 + 7                                               # it began at the cell (255, 3, 7)
        b.x[:, number] = [159.9, 80.0, 0.1]
        cells = mw.scenery(b, [159.95, 80.0, 0.04], 1.0, 0.5)
        have = {tuple(q) for q in (cells % 256).T.tolist()}
        self.assertIn((255, 3, 7), have)
        self.assertTrue({(255, 128, 0), (0, 127, 255)} <= have)
        self.assertFalse(any(8 <= x < 240 for x, _, _ in have))
        fine = mw.finer(np.array([[3], [5], [7]]), 2)
        self.assertEqual((fine.shape, fine.min(axis=1).tolist(), fine.max(axis=1).tolist()), ((3, 64), [12, 20, 28], [15, 23, 31]))


class Sky(unittest.TestCase):
    def setUp(self):
        self.ms = _module("milky_way_sky")
        import numpy as np
        self.np = np

    def test_stars_and_gas_weigh_what_the_paper_says(self):
        # Cautun et al. 2020, table 2, in 1e10 suns
        q = self.ms.galaxy(self.np.array([200.0]), 1.08e12, 218.0)
        for name, mass, error in (("bulge", 0.94, 0.02), ("thin disk", 3.18, 0.02), ("thick disk", 0.92, 0.01), ("gas around", 5.8, 0.6)):
            self.assertAlmostEqual(float(q[name][0]) / 1e10, mass, delta=error, msg=name)
        self.assertAlmostEqual(float(q["atomic gas"][0] + q["molecular gas"][0]) / 1e10, 1.2, delta=0.02)

    def test_a_thin_disk_turns_as_freeman_says(self):
        from scipy.special import i0, i1, k0, k1
        np, ms = self.np, self.ms
        R, disks = np.array([2.0, 5.0, 8.0, 15.0, 25.0]), ms.DISKS
        try:
            ms.DISKS = {"sheet": (731.0, 2.63, 1e-6, 0.0)}
            mine = ms.pull(R, 1e12, 200.0)["sheet"]
        finally:
            ms.DISKS = disks
        y = R / (2.0 * 2.63)
        np.testing.assert_allclose(mine, 4.0 * math.pi * ms.G * 731e6 * 2.63 * y * y * (i0(y) * k0(y) - i1(y) * k1(y)), rtol=1e-3)

    def test_the_model_of_the_milky_way_turns_as_measured(self):
        np, ms = self.np, self.ms
        # the halo that Cautun et al. find, before the stars and the gas drew it in
        mass, c, edge, R = 0.97e12, 9.4, 218.0, np.array([5.27, 8.122, 15.0, 20.0])
        dark = mass * ms.inner(R / edge * c) / ms.inner(c)
        stars = sum(ms.galaxy(R, 1.08e12, edge).values())
        pulled = ms.drawn_in(dark, stars, dark * ms.BARYONS / (1.0 - ms.BARYONS))
        v = np.sqrt(sum(ms.pull(R, 1.08e12, edge).values()) + ms.G * pulled / R)
        seen = np.interp(R, [q[0] for q in ms.ROTATION], [q[1] for q in ms.ROTATION])
        np.testing.assert_allclose(v, seen, rtol=0.05)                    # the measured speeds: 2 to 5%

    def test_profiles_are_found_again(self):
        np, ms = self.np, self.ms
        r = np.geomspace(3.0, 220.0, 32)
        (dense, core), off = ms.fitted(r, ms.nfw(r, 4e6, 21.0))
        self.assertAlmostEqual(core, 21.0, delta=1e-3)
        self.assertLess(off, 1e-6)
        (dense, core, bend), off = ms.fitted(r, ms.einasto(r, 1e6, 18.0, 0.17), free=True)
        self.assertAlmostEqual(core, 18.0, delta=1e-2)
        self.assertAlmostEqual(bend, 0.17, delta=1e-3)
        (dense, core), off = ms.fitted(r, ms.moore(r, 4e6, 30.0), shape=ms.moore)
        self.assertAlmostEqual(core, 30.0, delta=1e-3)

    def test_published_counts(self):
        ms = self.ms
        self.assertAlmostEqual(float(ms.by_speed(0.15)), 10.2)
        self.assertAlmostEqual(float(ms.enough(0.2)), 1.2e5, places=3)
        self.assertAlmostEqual(float(ms.enough(math.sqrt(0.1 * 0.15))), 5e5, places=2)
        # the share of the halo's mass in clumps of 1e-7 to 1e-2 of it
        np = self.np
        edges = np.geomspace(1e-7, 1e-2, 400)
        share = sum(ms.aquarius(a, b, 1.0) * math.sqrt(a * b) for a, b in zip(edges, edges[1:]))
        self.assertAlmostEqual(share, 0.085, delta=0.03)
        self.assertGreater(float(ms.by_mass(1e-3)), float(ms.by_mass(1e-2)))
        # halo A of Aquarius with particles as heavy as in the finest run, and how its clumps thin out towards the middle
        many, spread = ms.equal(808479)
        self.assertAlmostEqual(many / 299, 1.0, delta=0.08)
        self.assertLess(spread, 0.1)
        y = np.linspace(0.0, 1.764, 200001)
        shells = np.cumsum(y ** 2 * ms.einasto(y, 1.0, 0.81, 0.678))
        self.assertAlmostEqual(ms.closer(1.0, 1.764), shells[np.searchsorted(y, 1.0)] / shells[-1], places=4)
        # clumps that ever came in, beside a plain sum, and how few an old halo has left
        m = np.geomspace(1e-4, 1.0, 40001)
        f = 0.21 * (m / 0.8) ** -0.8 * np.exp(-6.283 * (m / 0.8) ** 3)
        for least in (1e-4, 1e-2, 0.3):
            w = m >= least * (1.0 - 1e-9)
            self.assertAlmostEqual(float(ms.came(least)) / float(np.trapezoid(f[w], np.log(m[w]))), 1.0, delta=2e-3)
        first = ms.early()
        self.assertAlmostEqual((first + first * math.sqrt(ms.LATE) + first * ms.LATE) / 3.0, 1.0)
        # the 68 halos of one published run differ by 41%, as its authors say, and the dense ones have fewer clumps
        many = np.array(sorted(ms.CROWDS))
        self.assertEqual(len(many), 68)
        self.assertAlmostEqual(many[:, 1].std(ddof=1) / many[:, 1].mean(), 0.41, delta=0.005)
        self.assertLess(many[-23:, 1].mean(), 0.6 * many[:23, 1].mean())
        self.assertAlmostEqual(float(ms.once(0.01)), 3.85)
        # a speed that the softening had lowered, and the halo's own highest one
        self.assertAlmostEqual(float(ms.sharp(20.0, 2.0, 2.0)), 20.0 * math.sqrt(2.0))
        x = np.geomspace(0.01, 10.0, 20001)
        v = np.sqrt(ms.inner(x) / x)
        self.assertAlmostEqual(ms.top(10.0), float(v.max() / v[-1]), places=6)
        # equations 5 and 8 of Mao et al. by hand, and the fastest clump that there can be
        self.assertAlmostEqual(float(ms.by_build(10.0, 130.0, 100.0, 1.0)), 61.84, delta=0.01)
        self.assertEqual(float(ms.by_build(1.5 * 130.0, 130.0, 100.0, 1.0)), 0.0)
        self.assertLess(float(ms.by_build(10.0, 130.0, 100.0, 1.0)), float(ms.by_build(10.0, 120.0, 100.0, 1.0)))
        # how the satellites thin out with distance, beside the sum over shells
        x = np.linspace(10.0, 300.0, 200001)
        many = np.cumsum(x ** 2 / (x + 21.0) ** 3)
        self.assertAlmostEqual(float(ms.nearer(100.0)), many[np.searchsorted(x, 100.0)] / many[-1], places=4)
        self.assertEqual([float(ms.nearer(5.0)), float(ms.nearer(300.0))], [0.0, 1.0])
        # a galaxy leaves few clumps near the middle and most of those far out
        self.assertEqual([round(float(v), 2) for v in ms.left([10.0, 40.0, 70.0, 250.0])], [0.16, 0.33, 0.56, 0.72])
        # fewer than 240 particles at the start are never enough, and a clump within a few softenings is not sound either
        self.assertEqual(ms.sound([239, 400, 400, 300], [239, 1000, 1000, 1000], [9.0, 9.0, 4.0, 9.0], 0.65).tolist(), [False, True, False, False])
        # a thousand particles are not enough near the middle, a million are
        self.assertLess(float(ms.certain(100, 1e5)), 1.0)
        self.assertGreater(float(ms.certain(1e5, 1e5)), 7.0)


class Page(unittest.TestCase):
    """How the page is filled (validation/milky_way_view.py)."""

    def setUp(self):
        from validation import milky_way_view
        self.view = milky_way_view

    def test_maps_must_be_those_of_the_record(self):
        import base64
        import hashlib
        text = lambda b: base64.b64encode(b).decode("ascii")
        maps = [[text(b"one"), text(b"two")], [text(b"three")]]
        about = dict(views=[dict(epochs=[0, 2]), dict(epochs=[2])], sha256=hashlib.sha256(b"onetwothree").hexdigest())
        self.assertIs(self.view.checked(maps, about), maps)
        for wrong in ([maps[0][::-1], maps[1]], [maps[0][:1], maps[1]], maps[:1]):
            self.assertRaises(ValueError, self.view.checked, wrong, about)

    def test_date_of_half_the_mass(self):
        rows = [dict(age=t, critical=m) for t, m in ((1.0, 1.0), (2.0, 3.0), (3.0, 2.0), (4.0, 6.0), (5.0, 10.0), (6.0, 9.0))]
        for some, ago in ((rows[:-1], 4.0 / 3.0), (rows, 2.5)):       # neither a dip on the way nor one at the end counts
            self.assertAlmostEqual(self.view.half(some), ago, places=12)
            self.assertAlmostEqual(some[-1]["age"] - _module("milky_way").half_time(some), ago, places=12)

    def test_the_same_counts_of_galaxies_in_both_files(self):
        self.assertEqual(self.view.SATELLITES, _module("milky_way_sky").SATELLITES)


class Stored(unittest.TestCase):
    """The halo and its comparisons, as stored in runs/milky_way_check.json."""

    @classmethod
    def setUpClass(cls):
        cls.r = _evidence()
        cls.p, cls.q, cls.detail = cls.r["parts"], cls.r["results"], list(cls.r["settings"]["detail"])
        cls.best = cls.p[cls.detail[-1]]

    def test_how_the_halo_was_picked(self):
        counts = self.r["choice"]["counts"]
        self.assertTrue(self.r["choice"]["of"] > counts["of_the_mass"] > counts["alone"] > counts["early"] > counts["calm"] >= len(self.r["tries"]) == 4)
        wanted = math.sqrt(1.17e12 * 1.08e12)
        off = {h: abs(math.log(t["today"]["mass"] / wanted)) for h, t in self.r["tries"].items()}
        self.assertEqual(min(off, key=off.get), str(self.r["halo"]))

    def test_more_and_more_particles(self):
        for a, b in zip(self.detail, self.detail[1:]):
            a, b = self.p[a], self.p[b]
            self.assertAlmostEqual(a["particle"] / b["particle"], 8.0, places=3)
            self.assertAlmostEqual(a["softening_kpc"] / b["softening_kpc"], 2.0, places=3)
            self.assertAlmostEqual(b["today"]["particles"] / a["today"]["particles"], 8.0, delta=0.4)
            self.assertGreater(b["today"]["clumps"]["inside"], 3 * a["today"]["clumps"]["inside"])
        for name, t in self.p.items():
            if "today" in t:                                          # no heavy particle from outside comes near
                self.assertGreater(t["today"]["clean_kpc"], 1.5 * t["today"]["radius_kpc"], name)

    def test_the_same_halo_with_more_detail(self):
        for name, b in self.q["detail"].items():
            self.assertAlmostEqual(b["mass"], 1.0, delta=0.03, msg=name)
            self.assertLess(b["worst"], 0.1, name)

    def test_other_choices_change_little(self):
        self.assertEqual(len(self.q["changes"]), 7)
        for name, b in [*self.q["changes"].items(), ("lattice", self.q["lattice"])]:
            self.assertAlmostEqual(b["mass"], 1.0, delta=0.03, msg=name)
            self.assertLess(b["worst"], 0.1, name)

    def test_steps_short_enough(self):
        short, usual = self.p["beside GIZMO, steps half as long"], self.p["beside GIZMO"]
        self.assertGreater(short["steps"], 1.7 * usual["steps"])
        b = self.q["short steps"]
        self.assertAlmostEqual(b["mass"], 1.0, delta=0.02)
        self.assertLess(b["worst"], 0.03)

    def test_ramses_makes_the_same_halo(self):
        b = self.q["ramses"]
        self.assertAlmostEqual(b["mass"], 1.0, delta=0.05)
        self.assertLess(b["apart_mpc"], 0.2)

    def test_gizmo_makes_the_same_halo(self):
        b = self.q["gizmo"]
        self.assertAlmostEqual(b["mass"], 1.0, delta=0.05)
        self.assertAlmostEqual(b["top"], 1.0, delta=0.05)
        for theirs, ours in (b["clumps"], b["in_r50"]):                # within three sigmas of chance
            self.assertLess(abs(theirs - ours), 3.0 * math.sqrt(theirs + ours))

    def test_a_second_search_finds_the_same_clumps(self):
        for name, q in self.p["Rockstar"].items():
            self.assertAlmostEqual(q["halo"]["mass"] / self.p[name]["today"]["mass"], 1.0, delta=0.01)
            self.assertAlmostEqual(q["halo"]["top"] / self.p[name]["today"]["top"], 1.0, delta=0.01)
            for side in ("here", "there"):
                self.assertGreater(q[side]["found"], 0.9 * q[side]["of"], (name, side))

    def test_the_start_has_its_short_waves(self):
        for distance, power, short, long in self.p["short waves"][self.detail[-1]][:2]:
            self.assertAlmostEqual(power, 1.0, delta=0.03)
            self.assertTrue(distance < short < long)

    def test_as_many_clumps_fell_in_as_elsewhere(self):
        q = self.q["few left"]
        self.assertGreater(q["half_z"], max(q["usual_z"]))
        for r in q["came"]:
            self.assertLess(r["sigma"], 3.0, r["above"])
            self.assertGreaterEqual(r["counted"], r["left"])

    def test_few_clumps_but_not_fewer_than_any(self):
        q = self.q["crowd"]
        self.assertEqual((q["of"], len(q["halos"])), (68, 68))
        self.assertTrue(q["low"] <= q["counted"] < q["third"]["mean"] < q["mean"])
        self.assertTrue(1 <= q["third"]["as_few"] <= q["as_few"] < 0.1 * q["of"])
        self.assertGreater(q["concentration"], q["third"]["least"])
        for r in self.q["few left"]["once"]:
            self.assertLessEqual(r["counted"], r["expected"])

    def test_small_clumps_of_all_four_halos(self):
        q = self.q["others"]
        self.assertEqual([r["name"] for r in q["halos"]], ["beside GIZMO", *(f"halo {h}" for h in self.r["tries"] if h != str(self.r["halo"]))])
        for r in q["halos"]:
            own = self.p[r["name"]]["today"]
            self.assertEqual((r["within_r200"]["counted"], r["within_r50"]["counted"]), (own["clumps"]["inside"], own["clumps"]["in_r50"]))
            self.assertAlmostEqual(r["mass"] / self.r["tries"][r["name"].split()[1] if r["name"].startswith("halo") else str(self.r["halo"])]["today"]["mass"], 1.0, delta=0.06)
        for kind, s in q["together"].items():
            self.assertEqual(s["counted"], sum(r[kind]["counted"] for r in q["halos"]), kind)
            self.assertAlmostEqual(s["expected"], sum(r[kind]["expected"] for r in q["halos"]), delta=0.1, msg=kind)

    def test_it_was_left_alone(self):
        rows, g = self.best["rows"], self.q["growth"]
        self.assertEqual((rows[-1]["z"], rows[-1]["a"]), (0.0, 1.0))
        self.assertAlmostEqual(rows[-1]["age"], 13.81, delta=0.01)
        self.assertGreater(g["half_run"], max(g["half_fakhouri"], g["half_correa"]))
        for name, many in self.q["mergers"].items():
            self.assertFalse([m for m in many if m["share"] > 0.1 and m["came_ago"] < 7.0], name)
            self.assertTrue([m for m in many if m["share"] > 0.2 and m["came_ago"] > 10.0], name)

    def test_small_clumps_beside_published_counts(self):
        for kind in ("by_speed", "by_mass"):
            sure = [r for r in self.q["clumps"][self.detail[-1]][kind] if r["certain"]]
            self.assertGreater(len(sure), 5)
            for r in sure:
                self.assertLess(r["sigma"], 3.0, (kind, r["above"]))

    def test_the_milky_ways_stars_in_it(self):
        m = self.q["milky"][self.detail[-1]]
        self.assertAlmostEqual(m["drawn in"]["at_sun"] / m["measured_at_sun"], 1.0, delta=0.05)
        self.assertLess(m["left as it was"]["at_sun"], m["drawn in"]["at_sun"])

    def test_what_the_page_says(self):
        from validation import milky_way_view
        from validation.early_view import rows_of
        rows = rows_of(milky_way_view.comparisons(self.q["beside"]))
        said = {v: sum(r["verdict"] == v for r in rows) for v in ("agrees", "strained", "disagrees", "chosen")}
        self.assertEqual(said, dict(agrees=10, strained=2, disagrees=0, chosen=2))


if __name__ == "__main__":
    unittest.main()
