"""Tests of the small galaxies of a halo like the Milky Way's: validation/galaxy.py and galaxy.cpp (a growing galaxy in the
gravity of tree.py), satellites.py (small clumps, their stars and their orbits), satellites_sky.py with satellites.csv
(published rules and the known satellites), and the stored evidence (runs/satellites_check.json)."""

import json
import math
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "satellites_check.json"
_LIBRARY, _FOLDER = None, None


def _module(name):
    try:
        import numpy  # noqa: F401
        import scipy  # noqa: F401
    except ImportError:
        raise unittest.SkipTest("needs numpy and scipy")
    from importlib import import_module
    return import_module("validation." + name)


def _library(threads=1):
    """galaxy.cpp, compiled once for all tests."""
    global _LIBRARY, _FOLDER
    gx = _module("galaxy")
    if not shutil.which("g++"):
        raise unittest.SkipTest("needs g++")
    if _LIBRARY is None:
        _FOLDER = TemporaryDirectory()
        _LIBRARY = gx.build(Path(_FOLDER.name) / "galaxy.so")
    return gx.library(_LIBRARY, threads)


def tearDownModule():
    if _FOLDER is not None:
        try:
            _FOLDER.cleanup()
        except OSError:                                       # Windows keeps a loaded library
            pass


def _evidence():
    return json.loads(EVIDENCE.read_text(encoding="utf8"))


class Pull(unittest.TestCase):
    """The galaxy by itself."""

    def setUp(self):
        self.gx, self.ms = _module("galaxy"), _module("milky_way_sky")
        import numpy as np
        self.np = np

    def test_it_pulls_like_the_model_of_the_milky_way(self):
        np, g = self.np, self.gx.Galaxy()
        r = np.geomspace(0.8, 80.0, 41)
        parts = self.ms.pull(r, 1.08e12, 222.0)
        want = np.sqrt(sum(v for n, v in parts.items() if n != "gas around"))
        off = np.sqrt(g.rotation(r)) / want - 1.0
        self.assertLess(float(np.abs(off).max()), 0.0105)
        self.assertLess(float(np.sqrt(np.mean(off ** 2))), 0.006)

    def test_its_mass_and_size(self):
        np, gx, g = self.np, self.gx, self.gx.Galaxy()
        self.assertAlmostEqual(sum(p[0] for p in gx.PIECES), 1.0, delta=1e-12)
        self.assertAlmostEqual(float(g.mass(1.0)), 6.212e10, delta=1.0)
        self.assertAlmostEqual(float(g.mass(0.25) / g.mass(1.0)), 10.0 ** -1.305, delta=1e-9)
        self.assertAlmostEqual(float(g.size(0.25)), 10.0 ** (-1.305 * 0.27), delta=1e-9)
        self.assertAlmostEqual(float(gx.late(1.0)), 0.207, delta=1e-9)
        self.assertTrue(np.all(np.diff(gx.measured(np.linspace(0.0, 3.0, 31))) < 0.0))
        # far away all of it pulls as one point
        self.assertAlmostEqual(float(g.within(np.array([5e3]))[0]) / 6.212e10, 1.0, delta=1e-4)
        ball = gx.Galaxy(mass=1e10, pieces=((1.0, 0.0, 2.0),))
        r = np.array([0.5, 2.0, 10.0])
        np.testing.assert_allclose(ball.within(r), 1e10 * r ** 3 / (r * r + 4.0) ** 1.5, rtol=1e-9)

    def test_it_pulls_the_same_whichever_way_it_lies(self):
        np, gx = self.np, self.gx
        d = np.random.default_rng(4).normal(0.0, 10.0, (3, 50))
        up, side = gx.Galaxy(axis=(0.0, 0.0, 2.0)), gx.Galaxy(axis=(1.0, 0.0, 0.0))
        np.testing.assert_allclose(up.pull(d), side.pull(d[[2, 1, 0]])[[2, 1, 0]], rtol=1e-12)
        np.testing.assert_allclose(up.rotation(np.array([8.0])), side.rotation(np.array([8.0])), rtol=1e-12)


class Together(unittest.TestCase):
    """The galaxy among the particles of tree.py."""

    def setUp(self):
        self.gx, self.tree, self.td, self.tc, self.mw = (_module(n) for n in ("galaxy", "tree", "today", "today_check", "milky_way"))
        import numpy as np
        self.np, self.lib, self.td.WORKERS = np, _library(), 1
        self.bg = self.tc.setting()
        self.om, self.L = self.bg.Omega_b + self.bg.Omega_cdm, self.td.LENGTH

    def test_its_force_is_that_of_the_formula_and_has_a_reaction(self):
        np, L, n = self.np, self.L, 3000
        rng, c, a = np.random.default_rng(3), np.array([80.0, 5.0, 159.999]), 0.4
        x = np.concatenate([rng.uniform(0.0, L, (3, n // 2)), (c[:, None] + rng.normal(0.0, 0.1, (3, n // 2))) % L], axis=1)
        world = lambda lib: self.tree.World(lib, x, np.zeros_like(x), np.zeros(n, np.uint8), [1.0 / n], [2e-3], self.om, mesh=64, threads=1)
        near, far = world(self.lib).forces()
        for axis in ((0.0, 0.0, 1.0), (1.0, 2.0, -1.0)):
            g = self.gx.Galaxy(6e14, axis=axis)
            held = self.gx.Held(self.lib, g, c, [0.0, 0.0, 0.0], a, 1e-3, self.bg)
            near1, far1 = world(held).forces()
            d = self.mw.near(x - c[:, None])
            want = g.pull(1e3 * a * d, a, 1e3 * a * 1e-3) * a * a * 1e3 / self.bg.params.H0 ** 2
            self.assertLess(float(np.abs(near1 - near - want).max()), 1e-4 * float(np.abs(want).max()))
            np.testing.assert_array_equal(far1, far)
            *_, own, own_far = held.where()
            share = float(g.mass(a)) / (self.tc.density_of(self.bg) * L ** 3)
            np.testing.assert_allclose(share * own, -(near1 - near).mean(axis=1), rtol=1e-4)

    def test_round_orbits_stay_round(self):
        np, L, H0, n = self.np, self.L, self.bg.params.H0, 8
        q = (np.arange(n) + 0.5) * L / n
        grid = np.array(np.meshgrid(q, q, q, indexing="ij")).reshape(3, -1)
        g = self.gx.Galaxy(growth=lambda z: np.ones_like(np.asarray(z, float)))
        c, a0, soft, r = np.full(3, 0.5 * L), 0.97, 0.65e-3, np.array([8.0, 20.0, 50.0])
        v = np.sqrt(g.rotation(r, a0, 1e3 * soft * a0))
        rate = H0 * math.sqrt(self.om / a0 ** 3 + 1.0 - self.om)
        x = np.concatenate([grid, c[:, None] + np.array([r / 1e3 / a0, 0.0 * r, 0.0 * r])], axis=1)
        u = np.concatenate([np.zeros_like(grid), a0 * np.array([-rate * r / 1e3, v, 0.0 * r]) / H0], axis=1)
        held = self.gx.Held(self.lib, g, c, [0.0, 0.0, 0.0], a0, soft, self.bg)
        w = self.tree.World(held, x, u, np.r_[np.zeros(n ** 3, np.uint8), np.ones(3, np.uint8)], [(1.0 - 3e-14) / n ** 3, 1e-14], [soft, soft], self.om, mesh=16, threads=1)
        out = []

        def look(a, w):
            d = (w.state()[0][:, n ** 3:] - held.where()[0][:, None]) * 1e3 * a
            out.append([np.sqrt((d ** 2).sum(axis=0)), np.arctan2(d[1], d[0])])
        w.march(np.exp(np.linspace(math.log(a0), 0.0, 9)), self.td.STEP, look)
        far, angle = np.array(out).transpose(1, 0, 2)
        self.assertLess(float(np.abs(far / r - 1.0).max()), 0.006)
        time = 977.8 * (float(self.mw.age(self.bg, 1.0)) - float(self.mw.age(self.bg, a0))) / 977.8        # billion years
        turned = np.unwrap(angle, axis=0)[-1] - angle[0]
        np.testing.assert_allclose(turned, v * 1.0227 * time / r, rtol=0.02)
        self.assertEqual(len(held.track), 1 + len({round(q[0], 12) for q in held.track[1:]}))

    def test_without_mass_nothing_changes(self):
        np = self.np
        rng = np.random.default_rng(1)
        x, u, out = rng.uniform(0.0, self.L, (3, 1500)), rng.normal(0.0, 1.0, (3, 1500)), []
        for lib in (self.lib, self.gx.Held(self.lib, self.gx.Galaxy(mass=1e-30), [80.0] * 3, [0.0] * 3, 0.5, 1e-3, self.bg)):
            w = self.tree.World(lib, x, u, np.zeros(1500, np.uint8), [1.0 / 1500], [0.3], self.om, mesh=32, threads=1)
            w.march([0.5, 0.55], self.td.STEP)
            out.append(w.state())
        for one, two in zip(*out):
            np.testing.assert_array_equal(one, two)

    def test_a_finished_run_goes_on_with_a_galaxy(self):
        np, gx, mw = self.np, self.gx, self.mw
        q = (np.indices((16,) * 3).reshape(3, -1) + 0.5) * 10.0
        x = (q + np.random.default_rng(2).standard_normal(q.shape)) % 160.0
        epochs, g = [0.1, 0.15, 0.2], gx.Galaxy(mass=3e14, growth=lambda z: np.ones_like(np.asarray(z, float)))
        with TemporaryDirectory() as folder:
            old = Path(folder) / "old"
            old.mkdir()
            np.savez(old / "start.npz", x=x, u=np.zeros_like(x), kind=np.zeros(4096, np.uint8), low=4, high=4, a=0.05)
            options = dict(step=0.05, threads=1, mesh=32)
            mw.follow(old, epochs, self.bg, self.lib, **options)
            place, end = np.array([75.0, 75.0, 75.0]), {}
            go = lambda name, g, **o: gx.follow(Path(folder) / name, old, 1, place, epochs, self.bg, self.lib, g, near=4e3, **options, **o)

            def stop(line):
                if line.startswith("a 0.1500"):
                    raise KeyboardInterrupt
            for name, galaxy, say in (("again", None, None), ("with", g, None), ("stopped", g, stop)):
                if say:
                    self.assertRaises(KeyboardInterrupt, go, name, galaxy, say=say)
                go(name, galaxy)
                self.assertTrue((Path(folder) / name / "done.json").exists())
                self.assertTrue((Path(folder) / name / "001.npz").samefile(old / "001.npz"))
                with np.load(Path(folder) / name / "003.npz") as f:
                    end[name] = f["x"].astype(float)
            with np.load(old / "003.npz") as f:
                end["old"] = f["x"].astype(float)
            track = {n: np.array(json.loads((Path(folder) / n / "galaxy.json").read_text(encoding="utf8"))) for n in ("with", "stopped")}
        apart = lambda a, b: float(np.abs(mw.near(end[a] - end[b])).max())
        self.assertLess(apart("again", "old"), 2e-3)
        self.assertLess(apart("stopped", "with"), 5e-4)
        self.assertGreater(apart("with", "old"), 1.0)
        np.testing.assert_allclose(track["stopped"], track["with"], atol=2e-5)
        self.assertAlmostEqual(track["with"][0][0], 0.1, delta=1e-12)
        self.assertAlmostEqual(track["with"][-1][0], 0.2, delta=1e-12)


class Rules(unittest.TestCase):
    """Published rules for stars and the known satellites."""

    def setUp(self):
        self.ss = _module("satellites_sky")
        import numpy as np
        self.np = np

    def test_stars_in_clumps(self):
        np, ss = self.np, self.ss
        m = np.geomspace(1e8, 1e12, 81)
        for name, (stars, scatter, lit, _) in ss.RULES.items():
            s = stars(m, np.ones(81))
            self.assertTrue(np.all(np.diff(s) > 0.0), name)
            self.assertTrue(np.all(s < np.log10(0.157 * m)), name)     # no more than all the gas
            self.assertTrue(np.all(scatter(m, np.ones(81)) > 0.0), name)
            self.assertTrue(np.all((lit(m) >= 0.0) & (lit(m) <= 1.0)), name)
        # where the papers give a number: the bend of Behroozi et al. 2013 and the two masses of half the satellites
        self.assertAlmostEqual(float(ss.garrison(10.0 ** 11.514)), 11.514 - 1.777, delta=1e-9)
        self.assertAlmostEqual(float(ss.nadler(10.0 ** 11.39)), 11.39 + math.log10(0.021), delta=1e-9)
        self.assertAlmostEqual(float(ss.RULES["Nadler et al. 2020"][2](np.array([10.0 ** 7.51]))[0]), 0.5, delta=1e-9)
        self.assertAlmostEqual(float(ss.RULES["Manwadkar & Kravtsov 2022"][2](np.array([3.6e7]))[0]), 0.9, delta=0.1)
        self.assertAlmostEqual(float(ss.moster(10.0 ** 11.59)), 11.59 + math.log10(0.0351), delta=1e-9)

    def test_light(self):
        np, ss = self.np, self.ss
        # a hundred times the stars are five magnitudes, a little less where the stars are lighter for their light
        self.assertAlmostEqual(float(ss.brightness(8.0) - ss.brightness(6.0)), -5.0, delta=0.5)
        self.assertAlmostEqual(float(ss.brightness(5.0)), 4.8 - 2.5 * (5.0 - math.log10(2.5 - 0.65)), delta=1e-9)
        m = np.array([1e9, 1e10, 1e11])
        chance = ss.brighter("Danieli et al. 2023", m, np.zeros(3), [-20.0, -8.0, 0.0])
        self.assertTrue(np.all(np.diff(chance, axis=0) >= 0.0) and np.all(np.diff(chance, axis=1) >= 0.0))
        middle = float(ss.brightness(ss.danieli(1e10)))
        self.assertAlmostEqual(float(ss.brighter("Danieli et al. 2023", np.array([1e10]), np.zeros(1), [middle])[0, 0]), 0.5, delta=1e-3)

    def test_which_clumps_light_up(self):
        ss = self.ss
        self.assertAlmostEqual(float(ss.threshold(10.0, 7.0)), 4e7, delta=1.0)
        self.assertAlmostEqual(float(ss.threshold(0.0, 7.0)) / 1e10, (2.0 / 3.2) ** 1.5, delta=1e-9)
        self.assertGreater(float(ss.threshold(6.99, 7.0)), 2.0 * float(ss.threshold(7.01, 7.0)))

    def test_counts_and_sizes(self):
        np, ss = self.np, self.ss
        self.assertAlmostEqual(float(ss.counted(0.0)), 265.0, delta=1e-9)
        self.assertAlmostEqual(float(ss.counted(-4.0) - ss.counted(-20.0)) / 265.0, 10.0 ** -0.64, delta=2e-3)
        # Tan et al. 2025 name 29 between magnitudes -17.5 and -5.5
        self.assertAlmostEqual(float(ss.counted(-5.5) - ss.counted(-17.5)), 33.0, delta=5.0)
        self.assertAlmostEqual(float(ss.size(-6.0)), 117.5, delta=0.1)
        self.assertAlmostEqual(float(ss.turning(10.0)), 17.32, delta=0.01)
        np.testing.assert_allclose(ss.lasting(np.array([0.25, 1.0])), [0.25, 1.0])
        share, scatter = ss.beside()
        np.testing.assert_allclose(share, [0.108, 0.343, 0.510, 0.695], atol=5e-4)
        self.assertTrue(np.all(scatter < 0.07))

    def test_the_known_satellites(self):
        np, ss = self.np, self.ss
        k = ss.known()
        self.assertEqual((len(k["name"]), k["name"][0], k["name"][1]), (67, "LMC", "SMC"))
        self.assertEqual(int(np.sum(k["M_V"] < -8.0)), 14)
        self.assertTrue(np.all(np.diff(k["M_V"]) >= 0.0) and np.all(k["far"] <= 300.0))
        x, v = ss.placed(*(k[c] for c in ("ra", "dec", "distance", "v", "pmra", "pmdec")))
        far = np.sqrt((x ** 2).sum(axis=0))
        self.assertLess(float(np.abs(far - k["far"]).max()), 0.01)     # the catalogue works them out by itself
        self.assertAlmostEqual(float(np.sqrt((v[:, 0] ** 2).sum())), 321.0, delta=3.0)      # Kallivayalil et al. 2013
        np.testing.assert_allclose(ss.placed(k["ra"], k["dec"], k["distance"]), x)

    def test_directions_in_the_sky(self):
        np, ss = self.np, self.ss
        ra, dec = np.array([266.40499, 192.85948, 10.0]), np.array([-28.93617, 27.12825, 50.0])
        frame = ss.galactic(ra, dec)
        np.testing.assert_allclose(frame[0][:, :2], [[1.0, 0.0], [0.0, 0.0], [0.0, 1.0]], atol=2e-4)
        for i in range(3):
            np.testing.assert_allclose(frame[:, :, i] @ frame[:, :, i].T, np.eye(3), atol=1e-12)
        # the Sun itself: at rest beside itself it moves around the centre with its own speed
        x, v = ss.placed(np.zeros(1), np.zeros(1), np.zeros(1), np.zeros(1), np.zeros(1), np.zeros(1))
        np.testing.assert_allclose(x[:, 0], [-8.122, 0.0, 0.0208], atol=3e-5)
        np.testing.assert_allclose(v[:, 0], ss.MOVES)


class Clumps(unittest.TestCase):
    """The book that is kept of the small clumps, on a made-up halo of three epochs."""

    def setUp(self):
        self.sa, self.mw, self.ss = _module("satellites"), _module("milky_way"), _module("satellites_sky")
        import numpy as np
        self.np = np
        bg = _module("today_check").setting()
        a, n, centre = [0.25, 0.5, 1.0], 400, np.full(3, 80.0)
        rng = np.random.default_rng(5)

        class Fake:
            """Particles that stay where they are: the halo first, then three clumps of 20 each."""
            particle, soft, spacing, high, origin = 1e7, 1e-3, 0.04, 11, np.arange(3 * n).reshape(3, n)

            def __init__(self):
                self.a, self.bg = [0.1, *a], bg
                x = centre[:, None] + rng.normal(0.0, 1e-4, (3, n))
                for k, far in enumerate((0.05, 0.10, 0.25)):
                    x[:, 300 + 20 * k:320 + 20 * k] = (centre + np.array([far, 0.0, 0.0]))[:, None] + rng.normal(0.0, 1e-5, (3, 20))
                self.x, self.v, self.mass = x, np.zeros((3, n)), np.full(n, self.particle)
                self.v[1] = 100.0

            def load(self, i, fine=False):
                return self.x, self.v
        self.run = Fake()
        core = np.full((4, self.mw.CORE), -1)
        core[0] = np.arange(self.mw.CORE)
        for k in range(3):
            core[k + 1, :20] = np.arange(300 + 20 * k, 320 + 20 * k)
        fam = []
        # clump 1 is lost after the second epoch, clump 2 stays and had its largest mass early, clump 3 never was inside
        for t, (who, size) in enumerate((([0, 1, 2, 3], [300, 80, 90, 10]), ([0, 1, 2, 3], [300, 60, 50, 70]), ([0, 2, 3], [320, 40, 80]))):
            now = dict(a=a[t], n=np.array(size), centre=np.array([self.run.x[:, core[k][0]] for k in who]).T, v=np.zeros((3, len(who))), top=np.full(len(who), 20.0),
                       at=np.full(len(who), 2e-3), half=np.full(len(who), 1e-3), first=np.ones(len(who), bool), core=core[who])
            before = np.full((2, len(who)), -1, np.int64)
            if t:
                old = ([0, 1, 2, 3], [0, 1, 2, 3], None)[t - 1]
                before = np.array([[t - 1] * len(who), [old.index(k) for k in who]])
            now.update(before=before, after=np.array([[0, 1, 2, 3], [0, 0, 1, 2], [-1] * 3][t]))
            fam.append(now)
        rows = [dict(a=v, centre=list(centre), radius_kpc=r, critical=3e9) for v, r in zip(a, (20.0, 110.0, 220.0))]
        self.rows, self.fam = rows, self.sa.turned_on(self.mw.lives(fam, rows, self.run.particle), self.run.particle, 7.0)

    def test_what_became_of_them(self):
        np, s = self.np, self.sa.Small(self.run, self.fam, self.rows)
        self.assertEqual(s.there.tolist(), [True, True, False])
        np.testing.assert_allclose(s.peak, [9e8, 8e8, 8e8])
        np.testing.assert_allclose(s.z_peak, [3.0, 0.0, 3.0])
        np.testing.assert_allclose(s.a_in, [0.5, 1.0, 0.25])           # clump 1 is 12.5 kpc from the middle at the first epoch
        np.testing.assert_allclose(s.a_last, [1.0, 1.0, 0.5])
        np.testing.assert_allclose(s.far, [100.0, 250.0, 50.0], atol=0.2)
        np.testing.assert_allclose(s.place[0], s.far, atol=0.2)
        self.assertEqual(s.number.tolist(), [1, 2, -1])
        # the halo moves at 100 km/s, and so do the particles of the lost clump, while the others stand still
        np.testing.assert_allclose(s.speed[1], [-100.0, -100.0, 0.0], atol=0.1)
        np.testing.assert_allclose(s.speed[0], self.mw.hubble(self.run.bg, 1.0) * 1e-3 * s.far, rtol=1e-2)
        self.assertEqual(len(self.sa.Small(self.run, self.fam, self.rows, keep=85)), 1)

    def test_what_ended_in_the_middle(self):
        from unittest import mock
        sc, other = _module("satellites_check"), type(self.run)()
        other.mass = 2.0 * other.mass
        work = mock.Mock(bg=self.run.bg, history=lambda name: (self.run, self.rows, self.fam), rows=lambda name: self.rows)
        with mock.patch.object(sc, "BEGIN", 1), mock.patch.object(sc.mw, "Run", return_value=other):
            q, none = (sc.Work.middle(work, "any", near) for near in (60.0, 20.0))
        # 340 of the 400 particles are in the middle, and weigh twice as much in the other run. The first clump is 50 kpc away and weighed most at z = 3
        self.assertEqual(q["rows"], [[z, 3.4e9, 6.8e9] for z in (3.0, 1.0, 0.0)])
        self.assertEqual(q["partner"], dict(mass=8e8, z=3.0, halo=3e9))
        self.assertIsNone(none["partner"])

    def test_how_many_hold_galaxies(self):
        np, sa, ss = self.np, self.sa, self.ss
        s = sa.Small(self.run, self.fam, self.rows)
        np.testing.assert_allclose(sa.share(s, 0.0), [1.0, 1.0, 0.0])
        np.testing.assert_allclose(sa.share(s), [1.0, 1.0, 0.25])
        np.testing.assert_allclose(sa.share(s, None), 1.0)
        np.testing.assert_allclose(sa.share(s, None, (10.0, 240.0)), [1.0, 0.0, 1.0])
        np.testing.assert_allclose(sa.share(s, None, (60.0, 240.0)), [1.0, 0.0, 0.0])
        many = sa.bright(s, "Danieli et al. 2023", [-20.0, 0.0], weight=sa.share(s))
        np.testing.assert_allclose(many, [[0.0, 0.0, 0.0], [1.0, 1.0, 0.25]], atol=1e-6)
        np.testing.assert_allclose(sa.bright(s, "Danieli et al. 2023", [0.0], stars=np.array([1.0, 1e-3, 0.0]))[0], [1.0, 0.0, 0.0], atol=1e-6)
        # 8e8 suns are enough at z = 3, and for the clump that grew late they are not enough today
        self.assertEqual(s.lit.tolist(), [True, False, True])
        self.assertTrue(float(ss.threshold(3.0, 7.0)) < 8e8 < float(ss.threshold(0.0, 7.0)))

    def test_the_same_clump_in_another_run(self):
        np, s = self.np, self.sa.Small(self.run, self.fam, self.rows)
        owner = np.zeros(400, int)
        owner[320:340], owner[300:306], owner[340:343] = 1, 2, 3
        peak = np.array([3e9, 9e8, 7e8, 8e8])
        who = self.sa.again(s, self.run, self.run, owner, 0, peak)
        self.assertEqual(who.tolist(), [1, -1, 2])                     # three particles are too few
        self.assertEqual(self.sa.again(s, self.run, self.run, owner, 0, peak * np.array([1.0, 4.0, 1.0, 1.0])).tolist(), [-1, -1, 2])

    def test_what_a_run_can_show(self):
        sa = self.sa
        for rule in self.ss.RULES:
            near_all, none = sa.complete(rule, [-6.0], 1e6)[0], sa.complete(rule, [-6.0], 1e12)[0]
            self.assertAlmostEqual(near_all, 1.0, delta=1e-9)
            self.assertLess(none, 1e-2)
        faint = sa.complete("Danieli et al. 2023", [-10.0, -6.0, -4.0, -2.0], 1.2e9)
        self.assertTrue(all(b <= a for a, b in zip(faint, faint[1:])))


class Orbits(unittest.TestCase):
    def setUp(self):
        self.sa, self.ms = _module("satellites"), _module("milky_way_sky")
        import numpy as np
        self.np = np

    def test_around_a_point(self):
        np, G = self.np, self.ms.G
        r, m = np.geomspace(0.01, 1000.0, 200), np.full(200, 1e12)
        # an ellipse between 30 and 120 kpc, seen where the distance is 60
        near, far, d = 30.0, 120.0, 60.0
        half = 0.5 * (near + far)
        v2 = G * 1e12 * (2.0 / d - 1.0 / half)
        turn = math.sqrt(G * 1e12 * half * (1.0 - ((far - near) / (far + near)) ** 2)) / d
        low, high = self.sa.turns([d, d, d], [math.sqrt(v2 - turn ** 2), -math.sqrt(v2 - turn ** 2), 0.0], [turn, turn, 1.1 * math.sqrt(2.0 * G * 1e12 / d)], r, m)
        np.testing.assert_allclose(low[:2], near, rtol=5e-3)
        np.testing.assert_allclose(high[:2], far, rtol=5e-3)
        self.assertAlmostEqual(low[2], d, delta=0.3)
        self.assertEqual(high[2], math.inf)                            # faster than what can be held

    def test_time_of_an_orbit(self):
        np, sa, G = self.np, self.sa, self.ms.G
        r = np.geomspace(0.01, 1000.0, 200)
        # around a point by Kepler's law, and where the speed is the same everywhere by a direct integration
        np.testing.assert_allclose(sa.period([30.0, 1.0], [120.0, 200.0], r, np.full(200, 1e12)), [2.0 * math.pi * math.sqrt(a ** 3 / (G * 1e12)) * sa.GYR for a in (75.0, 100.5)], rtol=1e-3)
        flat = sa.period([10.0, 10.0, 10.0, 10.0], [50.0, 200.0, 10.0, math.inf], r, 220.0 ** 2 * r / G)
        np.testing.assert_allclose(flat[:2], [0.6176, 2.2653], rtol=1e-3)
        self.assertAlmostEqual(flat[2], 2.0 * math.pi * 10.0 / 220.0 * sa.GYR, delta=1e-4)         # once around
        self.assertEqual(flat[3], math.inf)

    def test_speed_along_and_across(self):
        np = self.np
        far, along, across = self.sa.split(np.array([[3.0], [4.0], [0.0]]), np.array([[3.0], [4.0], [12.0]]))
        np.testing.assert_allclose([far[0], along[0], across[0]], [5.0, 5.0, 12.0])

    def test_rotation_closer_in(self):
        np, sa = self.np, self.sa
        self.assertAlmostEqual(float(sa.rotation(4.0, 20.0, 4.0)), 20.0, delta=1e-3)
        r = np.geomspace(0.1, 40.0, 60)
        v = sa.rotation(r, 20.0, 4.0)
        self.assertLess(float(v.max()), 20.001)
        self.assertAlmostEqual(float(v[0] / v[1]), math.sqrt(r[0] / r[1]), delta=0.01)        # mass as the square of the radius
        self.assertGreater(float(sa.rotation(4.0, 20.0, 4.0, 1.0)), 20.5)

    def test_flat(self):
        np = self.np
        p = np.random.default_rng(6).normal(size=(3, 20000)) * np.array([[3.0], [2.0], [1.0]])
        self.assertAlmostEqual(self.sa.flat(p), 1.0 / 3.0, delta=0.01)
        np.testing.assert_allclose(self.sa.flat(np.array([p, 5.0 * p[::-1]])), self.sa.flat(p))


class Tides(unittest.TestCase):
    """The published formulas for what tides leave of a clump (validation/tides.py)."""

    def setUp(self):
        self.t, self.ms = _module("tides"), _module("milky_way_sky")
        import numpy as np
        self.np = np

    def test_like_the_runs_of_the_paper(self):
        np, t = self.np, self.t
        # Errani & Navarro 2021, figure 2: mass left after 1, 2, 5, 10 and 20 orbits, on a round one and on one that leads five times as far out
        for ratio, runs in ((1.0, (0.16, 0.07, 0.02, 0.01, 0.005)), (5.0, (0.46, 0.30, 0.14, 0.06, 0.03))):
            q = t.left(0.88, np.array([1.0, 2.0, 5.0, 10.0, 20.0]) / t.delay(ratio))[2] / np.array(runs)
            self.assertTrue(0.45 < q.min() and q.max() < 1.5, q)
        np.testing.assert_allclose(t.delay(np.array([1.0, 5.0, 10.0, 20.0])), [1.0, 5.0, 6.5, 8.0], rtol=0.05)        # section 3.3

    def test_a_dense_middle_always_stays(self):
        np, t = self.np, self.t
        r, v, m = t.left(np.array([0.1, 0.5, 1.0, 2.0]), 0.0)
        np.testing.assert_allclose([r, v, m], 1.0, atol=1e-3)
        r, v, m = t.left(np.array([0.1, 0.5, 1.0, 2.0]), 1e7)
        np.testing.assert_allclose((r / v)[2:], [0.22, 0.11], rtol=0.02)                        # as dense as the large halo allows at the nearest distance
        np.testing.assert_allclose((r / v)[:2], [1.1 ** -2.2, 1.5 ** -2.2], rtol=0.02)
        self.assertTrue(np.all(m > 0.0) and np.all(np.diff(m) < 0.0))
        for x in (0.3, 1.0, 3.0):
            self.assertTrue(np.all(np.diff(t.left(x, np.linspace(0.0, 30.0, 50))[2]) < 0.0), x)

    def test_all_the_mass_that_holds_together(self):
        np, t = self.np, self.t
        m = np.array([1.0, 0.3, 0.1, 0.01])
        b = t.bound(m, 10.0)
        self.assertAlmostEqual(b[0], 1.0, delta=1e-6)
        self.assertTrue(np.all(np.diff(b) < 0.0) and np.all(b[1:] < m[1:]))                     # the outer parts go first
        self.assertTrue(np.all(t.bound(m[1:], 20.0) < b[1:]))
        np.testing.assert_allclose(t.core(b, np.full(4, 10.0)), m, rtol=1e-3)

    def test_stars_go_later(self):
        np, t = self.np, self.t
        # Errani et al. 2022: stars that reach a quarter of the radius have the energy scale 1/3
        self.assertAlmostEqual(float(np.interp(0.25, *t._sizes())), 1.0 / 3.0, delta=0.01)
        m = np.array([1.0, 0.3, 0.1, 0.01, 1e-3])
        deep, wide = (t.stars(m, half) for half in (1.0 / 16.0, 3.0 / 4.0))
        self.assertEqual((deep[0], wide[0]), (1.0, 1.0))
        self.assertTrue(np.all(np.diff(wide) < 0.0) and np.all(deep >= wide) and np.all(deep[1:4] > m[1:4]))
        self.assertLess(deep[4], 0.1)

    def test_build_of_the_clumps(self):
        np, t, ms = self.np, self.t, self.ms
        r, v, c = t.built(np.array([1e12 / 0.67, 1e9]), np.array([0.0, 2.0]), 0.67, 0.31)
        self.assertAlmostEqual(c[0], 10.0 ** 0.905, delta=1e-9)                                # Dutton & Macciò 2014, equation 8 and table 3
        np.testing.assert_allclose(v * v * r / ms.G, np.array([1e12 / 0.67, 1e9]) * ms.inner(t.PEAK) / ms.inner(c), rtol=1e-9)
        edge = c[0] * r[0] / t.PEAK                                                            # within it the matter is 200 times as dense as the critical density
        self.assertAlmostEqual(float(100.0 * (0.1 * 0.67) ** 2 * edge ** 3 / ms.G) / (1e12 / 0.67), 1.0, delta=1e-9)
        self.assertAlmostEqual(float(t.built(1e9, 2.0, 0.67, 0.31, 0.11)[2] / c[1]), 10.0 ** 0.11, delta=1e-9)


class Single(unittest.TestCase):
    """One clump by itself on its orbit (validation/single.py)."""

    def setUp(self):
        self.s, self.ms = _module("single"), _module("milky_way_sky")
        import numpy as np
        self.np = np

    def test_a_clump_in_balance(self):
        np, s = self.np, self.s
        x, v, m = s.clump(20000, seed=3, many=400000)
        self.assertAlmostEqual(len(m) / 20000.0, 1.0, delta=0.05)
        r, _, mass, _ = s.profile()
        d = np.sqrt((x ** 2).sum(axis=0))
        o = np.argsort(d)
        np.testing.assert_allclose(np.interp([0.3, 1.0, 3.0, 10.0], d[o], np.cumsum(m[o])), np.interp([0.3, 1.0, 3.0, 10.0], r, mass), rtol=0.05)
        # all its mass in closed form, and in suns
        from scipy.special import exp1
        self.assertAlmostEqual(mass[-1], 1.1 * math.exp(0.1) * float(exp1(0.1)) - 1.0, places=4)
        top = int(np.argmax(mass / r))
        self.assertAlmostEqual(s.weight(2.0, 20.0) / (20.0 ** 2 * 2.0 / self.ms.G), mass[-1] / mass[top], places=9)
        # its motion carries its weight, and the light particles are those in the middle
        self.assertAlmostEqual(float((m * (v ** 2).sum(axis=0)).sum() / (m * np.interp(d, r, mass) / d).sum()), 1.0, delta=0.03)
        self.assertLess(m[d < 0.1].mean(), 0.3 * m[d > 10.0].mean())
        self.assertEqual(len(s.clump(5000, many=5000)[2]), 5000)

    def test_left_alone_it_stays_as_it_is(self):
        q, = self.s.follow(2.0, 20.0, [0.0] * 3, [0.0] * 3, lambda x, ago: 0.0 * x, 2.0, n=20000, many=400000, fine=100)
        self.assertGreater(q["bound"], 0.99)
        self.assertAlmostEqual(q["high"], 1.0, delta=0.02)
        self.assertAlmostEqual(q["wide"], 1.0, delta=0.1)
        self.assertLess(q["far"], 1.0)

    def test_like_the_runs_of_the_paper(self):
        for ratio, there in self.s.PRINTED.items():
            q = self.s.paper(ratio, orbits=(1, 2), n=20000, many=1000000, fine=150)
            self.np.testing.assert_allclose(q, there[:2], rtol=0.3)

    def test_there_and_back(self):
        np, s, g = self.np, self.s, _module("galaxy").Galaxy()
        radii = np.geomspace(0.5, 300.0, 60)
        pull = s.around(radii, 1e10 * radii, g)
        x = np.array([[3.0, 60.0, 0.1], [0.0, 10.0, 0.0], [4.0, -20.0, 0.0]])
        np.testing.assert_allclose(pull(x), g.pull(x) - self.ms.G * 1e10 * x / (x ** 2).sum(axis=0), rtol=1e-6, atol=1e-9)
        # as it is today, and on the way there
        same = s.growing([8.0, 4.0, 0.0], [0.5, 0.75, 1.0], radii, [2e9 * radii, 6e9 * radii, 1e10 * radii], g)
        np.testing.assert_allclose(same(x), pull(x), rtol=1e-9)
        for ago, a, mass in ((9.0, 0.5, 2e9), (6.0, 0.625, math.sqrt(2e9 * 6e9)), (4.0, 0.75, 6e9)):
            np.testing.assert_allclose(same(x, ago), g.pull(x, a) + s.around(radii, mass * radii)(x), rtol=1e-9)
        begin, way, low = s.back([60.0, 0.0, 20.0], [30.0, 120.0, -40.0], pull, 5.0, 1.0)
        end, speed, again = s.back(begin, -way, pull, 5.0, 1.0)
        np.testing.assert_allclose(end, [60.0, 0.0, 20.0], atol=0.02)
        np.testing.assert_allclose(speed, [-30.0, -120.0, 40.0], atol=0.1)
        self.assertAlmostEqual(low, again, delta=0.01)


class Compared(unittest.TestCase):
    """What follows from the finished runs (validation/satellites_check.py), on lists made by hand."""

    def setUp(self):
        self.sc = _module("satellites_check")
        import numpy as np
        self.np = np

    def run_of(self, far, a_in, there, peak=1e10, across=0.0, alone=None):
        """A run whose clumps lie along the x axis and stand still, or move across it. Its matter lets all orbits turn at 207 km/s."""
        n, zero = len(far), [0.0] * len(far)
        edges = [0.1 * 1.02 ** i for i in range(450)]
        return self.sc.Stored(dict(
            particle=1e6, softening_kpc=0.1, all=dict(far=far), today=dict(edges_kpc=edges, within=[1e10 * r for r in edges]),
            small=dict(there=there, peak=[peak] * n, z_peak=[1.0] * n, a_in=a_in, mass=[peak] * n, top=[20.0] * n, at=[3.0] * n, half=[2.0] * n, a_last=[1.0] * n, lit=[1] * n,
                       place=[far, zero, zero], speed=[zero, across if isinstance(across, list) else [across] * n, zero])), alone)

    def test_marks(self):
        self.assertEqual(self.sc.marks([3.0, 1.0, 2.0], [1.0, 1.0, 2.0]), [1.0, 2.0, 3.0])
        self.assertEqual(self.sc.marks([3.0, 1.0, 2.0], [0.0, 9.0, 1.0]), [1.0, 1.0, 1.0])
        self.assertAlmostEqual(self.sc.sigmas(0.5), 0.0)
        for share in (0.0228, 0.9772):
            self.assertAlmostEqual(self.sc.sigmas(share), 2.0, places=2)

    def test_what_a_galaxy_leaves(self):
        a, b = (self.run_of(far, [0.5] * len(far), len(far)) for far in ([20.0, 40.0, 60.0, 80.0, 200.0, 250.0], [80.0, 210.0, 240.0]))
        got = {r["within"]: r for r in self.sc.left([a, a], [b, b])}
        self.assertEqual([(got[r]["alone"], got[r]["beside"]) for r in (25.0, 50.0, 100.0, 300.0)], [(2, 0), (4, 0), (8, 2), (12, 6)])
        self.assertEqual((got[100.0]["ratio"], got[300.0]["ratio"]), (0.25, 0.5))
        self.assertEqual(got[300.0]["error"], 0.25)
        self.assertIsNone(got[25.0]["error"])

    def test_the_published_chance_beside_the_finer_run(self):
        args = ([20.0, 100.0, 50.0, 200.0, 250.0, 30.0], [0.9, 0.5, 0.2, 0.4, 0.6, 0.8], 2)
        s, finer = self.run_of(*args, across=60.0), self.run_of([25.0, 190.0, 240.0, 99.0], [0.5] * 4, 3)
        q = self.sc.chance(s, dict(far=[25.0, None, None, 190.0, 240.0, None]), finer, 1e9)
        self.assertEqual((q["there"], q["again"]), (2, 1))
        self.assertEqual(q["finer"], dict(there=3, lost=1, expected=0.5, spread=0.5))
        self.assertEqual((q["lost"]["of"], q["lost"]["kept"], q["lost"]["expected"]), (4, 2, 2.0))
        self.assertEqual((q["near"]["of"], q["near"]["kept"], q["far"]["of"], q["far"]["kept"]), (2, 0, 2, 2))
        # one that the same run without a galaxy still has was torn apart by the galaxy
        s = self.run_of(*args, across=60.0, alone=dict(far=[20.0, 99.0, None, None, 240.0, None]))
        self.assertEqual(s.torn.tolist(), [False, False, False, False, True, False])
        self.assertAlmostEqual(self.sc.chance(s, dict(far=[None] * 6), finer, 1e9)["lost"]["expected"], 1.4)

    def test_what_tides_leave_on_an_orbit(self):
        np, t = self.np, _module("tides")
        # round orbits 100 and 30 kpc from the middle for half of the age of the universe, one that falls to the middle, and one that never was inside
        s = self.run_of([100.0, 30.0, 100.0, 250.0], [0.5, 0.5, 0.5, 1.0], 0, across=[207.4, 207.4, 0.0, 0.0])
        np.testing.assert_allclose(s.low[:2], [100.0, 30.0], rtol=0.02)
        bg = _module("today_check").setting()
        once = 2.0 * math.pi * 100.0 / 207.4
        ago = float(_module("milky_way").age(bg, 1.0) - _module("milky_way").age(bg, 0.5))
        self.assertAlmostEqual(s.orbits[0], ago / (0.977792 * once), delta=0.05)
        r, v, c = t.built(1e10, 1.0, bg.params.H0 / 100.0, bg.Omega_b + bg.Omega_cdm)
        self.assertAlmostEqual(s.core[0], float(t.left(2.0 * math.pi * r / v / once, s.orbits[0])[2]), delta=0.02)
        self.assertAlmostEqual(s.formula[3], 1.0, delta=1e-6)
        self.assertTrue(0.5 > s.formula[0] > 30.0 * s.formula[1] > 30.0 * s.formula[2] > 0.0)
        # what the run still has counts if it is more, and tides take the stars last
        s = self.run_of([100.0, 30.0, 100.0], [0.5] * 3, 1)
        self.assertEqual(s.left[0], 1.0)
        self.assertLess(s.formula[0], 0.1)
        stay = s.stars(self.sc.MAIN)
        self.assertTrue(stay[0] > 0.99 > 0.01 > stay[2])

    def test_the_formulas_beside_the_finer_run(self):
        s, finer = self.run_of([20.0, 100.0, 50.0, 200.0, 250.0], [0.5] * 5, 2), self.run_of([30.0, 80.0, 150.0, 200.0], [0.5] * 4, 3)
        s.formula, finer.formula = self.np.array([0.5, 0.5, 0.4, 1e-5, 1e-5]), self.np.array([0.5, 0.5, 0.5, 0.2])
        q = self.sc.formula(s, dict(far=[20.0, 99.0, 50.0, None, 240.0], mass=[1e10, 1e10, 2e9, None, 1e8]), finer, 1e9)
        self.assertEqual(q["enough"], 20.0 * 1e6)
        self.assertEqual(q["lost"], dict(of=3, left=1, both=1, missed=1))
        self.assertEqual(q["ratio"], [1e-3, 1e-3, 2.0])
        self.assertEqual(q["together"], dict(here=dict(there=2, left=1), finer=dict(there=3, left=1)))
        self.assertEqual(self.sc.weighed(s), dict(of=2, ratio=[0.5, 0.5, 0.5]))

    def test_single_clumps_beside_the_formulas(self):
        np, sc = self.np, self.sc
        s = self.run_of([20.0, 100.0, 50.0, 200.0, 250.0], [0.5] * 5, 2, peak=3e10)
        s.formula = np.array([0.5, 0.5, 0.4, 0.02, 1e-3])
        s.core, s.slow = s.formula.copy(), np.array([1.0, 1.0, 1.0, 3.0, 5.0])
        gone = [0.0, 0, 0.0]
        one = (s, dict(who=[2, 3, 4], disk=[[0.2, 9000, 2e9], [0.011, 4000, 1e8], gone], round=[[0.4, 12000, 4e9], [0.02, 4000, 2e8], [1e-3, 300, 1e7]], grown=[[0.1, 2000, 1e9], gone, gone],
                       kept=[[0.5, 20000, 3e10], [0.6, 30000, 6e9]]))
        q = sc.singles([one])
        self.assertEqual((q["of"], q["slow"], q["few"], q["more"]), (3, 2, 1, 2))
        self.assertEqual(q["ratio"], dict(disk=[0.5, 0.5, 0.55], round=[1.0, 1.0, 1.0], grown=[0.0, 0.0, 0.25]))
        self.assertEqual(q["beside"], dict(round=[1.818, 1.818, 2.0], grown=[0.5] * 3))
        self.assertEqual(q["lost"]["round"], q["lost"]["formula"])
        self.assertTrue(q["lost"]["grown"] < q["lost"]["disk"] < q["lost"]["formula"])
        self.assertAlmostEqual(q["bright"]["formula"] - q["lost"]["formula"], 2.0, delta=0.01)               # the two that are there
        # the two that are there weigh 3e10 suns in the run, as they always did. The formula leaves half of that
        both = dict(of=2, formula=[0.5] * 3, alone=[0.2, 0.2, 1.0])
        self.assertEqual(q["kept"], dict(both, many=both))
        two = sc.singles([one, one])
        self.assertEqual((two["of"], two["slow"], two["ratio"]), (6, 4, q["ratio"]))
        self.assertAlmostEqual(two["bright"]["disk"], 2.0 * q["bright"]["disk"], delta=0.01)
        # nothing but the formulas where no clump was lost
        s.there[:] = False
        q = sc.singles([(s, dict(who=[], disk=[], round=[], grown=[], kept=[]))])
        self.assertEqual((q["of"], q["ratio"]["disk"], q["beside"]["grown"], q["kept"]["alone"]), (0, None, None, None))

    def test_how_far_out_their_orbits_lead(self):
        s = self.run_of([100.0, 50.0, 60.0, 70.0], [0.5, 0.5, 0.75, 0.75], 1)
        s.high, s.peak = self.np.array([9.0, 50.0, 300.0, self.np.inf]), self.np.array([1e9, 1e10, 5e10, 1e10])
        rows = [[0.0, 0.9, 200.0], [1.0, 1.0, 100.0]]
        # the edge was at 100 and at 150 kpc then. The first one is still there, and the last one not bound
        self.assertEqual(self.sc.entered([(s, rows)]), dict(light=dict(of=1, out=[0.5] * 3), heavy=dict(of=1, out=[2.0] * 3)))
        s.peak[2] = 1e10
        self.assertEqual(self.sc.entered([(s, rows), (s, rows)]), dict(light=dict(of=4, out=[0.5, 0.5, 2.0]), heavy=dict(of=0, out=None)))

    def test_matter_drawn_in(self):
        gx = _module("galaxy")
        a = self.run_of([100.0], [1.0], 1)
        b = self.run_of([100.0], [1.0], 1)
        b.within = 1.5 * b.within
        q = self.sc.drawn(a, b, gx.Galaxy())
        self.assertTrue(all(abs(v - 1.5) < 1e-3 for v in q["run"]))
        # a galaxy of no weight draws in nothing, and a heavy one more near the middle
        self.assertAlmostEqual(self.sc.drawn(a, a, gx.Galaxy(mass=1e-3))["formula"][0], 1.0, delta=0.03)
        self.assertEqual(q["formula"], sorted(q["formula"], reverse=True))
        self.assertGreater(q["formula"][0], 1.1)
        self.assertEqual(q["at_sun"], q["speed"][q["radius"].index(8.122)])

    def test_when_a_halo_fell_behind(self):
        np, sc, ms, g = self.np, self.sc, _module("milky_way_sky"), _module("galaxy").Galaxy()
        z = np.linspace(3.0, 0.0, 40)
        stars = np.array([g.within([ms.SUN], 1.0 / (1.0 + v))[0] for v in z])
        drawn = lambda m: ms.drawn_in(1.0, ms.BARYONS * m + stars, ms.BARYONS * m)
        calm = np.full(40, 2e10)
        q = sc.merged(dict(rows=np.transpose([z, calm, calm * drawn(calm)]).tolist(), partner=None), g)
        self.assertEqual((q["step"], q["before"], q["since"], q["unmoved"], q["partner"]), (1.0, [1.0] * 3, [1.0] * 3, 1.0, None))
        # a halo that brings 60% more at z = 1.3, none of which is drawn in
        late = z < 1.3
        m = np.where(late, 3.2e10, 2e10)
        q = sc.merged(dict(rows=np.transpose([z, m, np.where(late, 2e10 * drawn(m) + 1.2e10, m * drawn(m))]).tolist(), partner=dict(mass=3e11, halo=4e11, z=1.5)), g)
        self.assertEqual((q["step"], q["partner"], q["before"]), (1.6, 0.75, [1.0] * 3))
        self.assertTrue(q["ago"][0] > 9.0 > q["ago"][1] > 8.5, q["ago"])                  # z = 1.3 was 9.0 billion years ago
        self.assertAlmostEqual(q["since"][1], q["unmoved"], delta=0.005)
        self.assertTrue(0.8 < q["unmoved"] < 0.9)

    def test_places_of_the_satellites(self):
        s = self.run_of([40.0, 90.0, 140.0, 250.0], [1.0, 1.0, 0.5, 0.5], 2)
        s.low, s.core = self.np.array([10.0, 90.0, 20.0, 30.0]), self.np.array([1.0, 1.0, 1e-9, 1.0])
        known = [dict(light=m, far=f, low=[0.0, v, 0.0]) for m, f, v in ((-9.0, 50.0, 20.0), (-10.0, 150.0, 90.0), (-5.0, 10.0, 5.0))]
        q = self.sc.distances(s, known)
        at = q["radius"].index
        self.assertEqual([q["far"]["still there"][at(r)] for r in (30.0, 40.0, 90.0)], [0.0, 0.5, 1.0])
        self.assertEqual([q["far"]["by chance"][at(r)] for r in (90.0, 140.0, 250.0)], [0.667, 0.833, 1.0])
        self.assertEqual([q["low"]["all"][at(r)] for r in (10.0, 20.0, 30.0, 90.0)], [0.25, 0.5, 0.75, 1.0])
        self.assertEqual([q["far"]["known"][at(r)] for r in (40.0, 50.0, 150.0)], [0.0, 0.5, 1.0])        # the faint one does not count
        self.assertEqual([q["far"]["by its orbit"][at(r)] for r in (90.0, 140.0, 250.0)], [0.667, 0.667, 1.0])
        self.assertEqual(q["number"], {"still there": 2.0, "by its orbit": 3.0, "by chance": 3.0, "all": 4.0})

    def test_speeds_of_the_bright_ones(self):
        sats = dict(light=[-9.0, -8.5, -10.0, -4.0, None], turn=[10.0, 40.0, None, 99.0, None])
        q = self.sc.alike(sats, [dict(light=-9.0, turn=[20.0]), dict(light=-8.1, turn=[20.0 * 10 ** 0.2]), dict(light=-18.0, turn=[None]), dict(light=-3.0, turn=[5.0])])
        self.assertEqual((q["here"]["speed"], q["here"]["of"], q["there"]["of"]), (20.0, 2, 2))
        self.assertAlmostEqual(q["there"]["error"], 0.1, places=6)

    def test_the_known_ones_move_as_measured(self):
        rows = {r["name"]: r for r in self.sc.known(self.run_of([100.0], [1.0], 1), draws=40)}
        self.assertEqual(len(rows), 67)
        # the Magellanic Clouds turn, so the spread of their speeds says little
        self.assertEqual(rows["LMC"]["turn"], [None] * 3)
        self.assertAlmostEqual(rows["Draco"]["turn"][0], math.sqrt(3.0) * 9.55, delta=0.5)
        self.assertAlmostEqual(rows["LMC"]["speed"], 321.0, delta=6.0)           # Kallivayalil et al. 2013
        for r in rows.values():
            if "low" in r:
                self.assertTrue(r["low"][0] <= r["low"][1] <= r["low"][2] <= 1.2 * r["far"] + 1.0, r["name"])


class Page(unittest.TestCase):
    """What the page shows of them (validation/satellites_view.py)."""

    def setUp(self):
        from validation import satellites_view
        self.view = satellites_view

    def test_maps_must_be_those_of_the_record(self):
        import base64
        import hashlib
        skies = [base64.b64encode(b).decode("ascii") for b in (b"one", b"two")]
        about = dict(runs=["without", "with"], sha256=hashlib.sha256(b"onetwo").hexdigest())
        self.assertIs(self.view.checked(skies, about), skies)
        for wrong in (skies[::-1], skies[:1]):
            self.assertRaises(ValueError, self.view.checked, wrong, about)
        page = f"<p></p>{self.view.SLOT}{json.dumps(skies)}</script><script>1</script>"
        self.assertEqual(self.view.skies_in(page), skies)

    def test_light_in_suns(self):
        self.assertAlmostEqual(self.view.light(4.8), 1.0)
        self.assertAlmostEqual(self.view.light(-0.2), 100.0)
        # as the rules turn stars into light
        ss = _module("satellites_sky")
        self.assertAlmostEqual(self.view.light(float(ss.brightness(5.0))), 1e5 / (2.5 - 0.13 * 5.0), delta=1.0)
        self.assertEqual(set(self.view.SHORT), set(ss.RULES))
        for name, number in self.view.ARXIV.items():
            self.assertTrue(ss.PAPERS[name].endswith(number), name)


class Stored(unittest.TestCase):
    """The runs with a galaxy and their comparisons, as stored in runs/satellites_check.json."""

    @classmethod
    def setUpClass(cls):
        cls.r = _evidence()
        cls.p, cls.q = cls.r["parts"], cls.r["results"]
        cls.best, cls.same, *cls.others = cls.r["settings"]["halos"]
        cls.main = cls.r["settings"]["main"]

    def test_the_runs_with_a_galaxy(self):
        self.assertAlmostEqual(self.p[self.same]["particle"] / self.p[self.best]["particle"], 8.0, places=3)
        for name in (self.best, self.same, *self.others):
            alone, beside = self.p[f"without, {name}"], self.p[name]
            self.assertEqual(alone["particle"], beside["particle"])
            # in halo 5724 a heavy clump is falling in, which is inside the edge with the galaxy and still outside without it
            self.assertAlmostEqual(beside["today"]["mass"] / alone["today"]["mass"], 1.15 if name == "halo 5724" else 1.03, delta=0.04, msg=name)
            self.assertGreater(beside["today"]["top"], alone["today"]["top"])
            self.assertGreater(len(beside["apart_kpc"]), 40)
            # the galaxy stays in the middle. Once a clump fell in that the search took for the middle of halo 5724
            self.assertLess(sum(v > 2.0 for _, v in beside["apart_kpc"]), 2, name)
            for axes in ("axes", "axes_30"):                                                   # and makes the halo rounder
                self.assertGreater(beside["today"][axes][1], alone["today"][axes][1], (name, axes))

    def test_begun_again_it_is_the_same_halo(self):
        again, alone = self.p["begun again"]["today"], self.p[f"without, {self.same}"]["today"]
        self.assertAlmostEqual(again["mass"] / alone["mass"], 1.0, delta=0.02)
        self.assertAlmostEqual(again["top"] / alone["top"], 1.0, delta=0.03)
        self.assertNotIn("apart_kpc", self.p["begun again"])
        q = self.q["changes"]["begun again"]
        self.assertGreaterEqual(q["again"], 0.8 * q["there"])

    def test_the_galaxy_draws_the_matter_in(self):
        for name in (self.best, self.same, *self.others):
            d = self.q["drawn"][name]
            k = [i for i, r in enumerate(d["radius"]) if r > self.p[name]["today"]["certain_kpc"][0]]
            for i in k:
                self.assertAlmostEqual(d["run"][i] / d["formula"][i], 1.0, delta=0.25, msg=(name, d["radius"][i]))
            self.assertGreater(d["run"][k[0]], d["run"][-1], name)

    def test_two_halos_fell_behind_when_another_one_came(self):
        q = self.q["merged"]
        behind = [name for name, v in q.items() if v["step"] > 1.3]
        self.assertEqual(behind, ["halo 5820", "halo 5724"])
        for name, v in q.items():
            self.assertAlmostEqual(v["before"][1], 1.0, delta=0.06, msg=name)
            self.assertAlmostEqual(v["since"][1], v["unmoved"] if name in behind else 1.0, delta=0.04 if name in behind else 0.1, msg=name)
            self.assertEqual(v["partner"] > 0.7, name in behind, name)
            self.assertAlmostEqual(v["since"][1], self.q["drawn"][name]["run"][2] / self.q["drawn"][name]["formula"][2], delta=0.05, msg=name)

    def test_the_galaxy_takes_clumps_as_in_published_runs(self):
        for r, mean, scatter in zip(self.q["galaxy"]["together"], *(self.q["galaxy"]["published"][k] for k in ("mean", "scatter"))):
            self.assertEqual([r["alone"], r["beside"]], [sum(q[i][k] for q in self.q["galaxy"]["each"].values()) for i in [self.q["galaxy"]["together"].index(r)] for k in ("alone", "beside")])
            if r["error"]:
                self.assertLess(abs(r["ratio"] - mean), 3.0 * math.hypot(r["error"], scatter), r["within"])
        near, *_, far = self.q["galaxy"]["spared"]
        self.assertLess(near["kept"] / near["of"], 0.6 * far["kept"] / far["of"])

    def test_what_the_runs_lose(self):
        for k in ("without", "with"):
            c, f = self.q["chance"][k], self.q["formula"][k]
            # lighter particles keep more of the clumps. The chance makes up for it with a galaxy, but not quite without one
            self.assertGreater(c["finer"]["there"], c["there"], k)
            self.assertLess(c["finer"]["lost"], c["lost"]["of"], k)
            self.assertTrue(0.6 < (c["there"] + c["lost"]["expected"]) / (c["finer"]["there"] + c["finer"]["expected"]) < 1.1, k)
            self.assertEqual(c["lost"]["of"], c["near"]["of"] + c["far"]["of"], k)
            self.assertLessEqual(c["again"], c["there"], k)
            # by the formulas both runs hold as many, and what the finer run still has is among what they leave
            here, finer = (sum(f["together"][n].values()) for n in ("here", "finer"))
            self.assertLess(abs(here - finer), 2.0 * math.sqrt(here), k)
            self.assertLessEqual(f["lost"]["missed"], 1, k)
            self.assertEqual(f["lost"]["both"] + f["lost"]["missed"], c["lost"]["kept"], k)
        self.assertEqual(self.q["formula"]["without"]["lost"]["missed"], 0)                     # as the page says
        for name in (self.best, f"without, {self.best}"):
            # the runs take more from the clumps than the formulas, but not by much more than twice
            self.assertTrue(1.0 < self.q["weighed"][name]["ratio"][1] < 2.5, name)

    def test_lost_clumps_by_themselves(self):
        # as near to the numbers of the paper as its own formula
        printed = [q for q in self.p["paper"] if q["printed"]]
        self.assertEqual(sorted(q["ratio"] for q in printed), [1, 5])
        off = {k: [abs(math.log(a / b)) for q in printed for a, b in zip(q[k][:4], q["printed"])] for k in ("run", "formula")}
        self.assertLess(max(off["run"]), math.log(1.6))
        self.assertLess(sum(off["run"]), sum(off["formula"]))
        # less is left of them than by the formula, with a disk or without, but hardly fewer bright galaxies
        for name, q in self.q["single"].items():
            self.assertTrue(all(k >= self.p[name]["small"]["there"] for k in self.p["single"][name]["who"]), name)
            for kind in ("disk", "round", "grown"):
                self.assertTrue(-0.5 < q["bright"]["formula"] - q["bright"][kind] < 3.5, (name, q["bright"]))
        # their orbits of today lead about as far out as the edge of the halo was when they came in, but for the heavy ones, which have sunk
        out = {k: v["out"][1] for k, v in self.q["entered"].items()}
        self.assertTrue(0.7 < out["light"] < 1.5 and out["heavy"] < 0.8 * out["light"], out)
        q = self.q["singles"]
        self.assertEqual(q["of"], sum(v["of"] for n, v in self.q["single"].items() if n != self.same))
        self.assertTrue(0.3 < q["ratio"]["disk"][1] < 0.8, q["ratio"])
        self.assertAlmostEqual(q["bright"]["grown"] / q["bright"]["formula"], 1.0, delta=0.02)   # as the page says
        # the disk makes little difference. While the pull grows it takes less
        self.assertAlmostEqual(q["beside"]["round"][1], 1.0, delta=0.1)
        self.assertTrue(1.0 <= q["beside"]["grown"][1] < 2.0, q["beside"])
        # clumps that the runs still have: alone in the growing pull they come nearer to them than by the formula
        self.assertTrue(1.0 < q["kept"]["alone"][1] < q["kept"]["formula"][1] < 2.5, q["kept"])

    def test_small_galaxies_of_four_halos(self):
        at, way = self.q["sky"]["known"], self.r["settings"]["way"]
        self.assertEqual((len(at), at[20], at[-1]), (37, 14, 66))                              # brighter than -8, and than 0
        for name, rules in self.q["numbers"].items():
            for rule, ways in rules.items():
                for low, chance, orbit, high in zip(*(ways[w] for w in ("still there", "by chance", way, "all"))):
                    self.assertTrue(low <= chance + 1e-3 <= high + 2e-3 and orbit <= high + 1e-3, (name, rule))
        # a galaxy in the middle leaves fewer of them
        bright = {n: v[self.main][way][20] for n, v in self.q["numbers"].items()}
        for name in (self.best, self.same, *self.others):
            self.assertLess(bright[name], bright[f"without, {name}"], name)
            low, here, high = self.q["denser"][name]
            self.assertAlmostEqual(here, bright[name], delta=0.01)
            self.assertTrue(low <= here + 0.5 <= high + 1.0, name)

    def test_the_later_the_first_light_the_more_could_light_up(self):
        flags, left = self.p["dates"], {d["z"]: d["left"] for d in self.q["dates"]}
        z = sorted(left, reverse=True)
        self.assertEqual([f"{v:g}" for v in z], sorted(flags, key=float, reverse=True))
        self.assertEqual(flags[f"{self.r['settings']['light']:g}"], self.p[self.best]["small"]["lit"])
        for early, late in zip(z, z[1:]):
            self.assertTrue(all(a <= b for a, b in zip(left[early], left[late])), (early, late))
            self.assertLess(sum(flags[f"{early:g}"]), sum(flags[f"{late:g}"]))
        # all the bright ones could light up at every date, and never as many of the faintest as are expected around the Milky Way
        total, less, _ = self.q["sky"]["total"]
        for v in left.values():
            self.assertAlmostEqual(v[0], self.q["numbers"][self.best][self.main][self.r["settings"]["way"]][20], delta=0.01)
            self.assertLess(v[-1], total - less)

    def test_orbits_of_the_known_ones(self):
        k = {r["name"]: r for r in self.q["known"]}
        self.assertEqual(len(k), 67)
        # closest distances in a light and in a heavy Milky Way, Battaglia et al. 2022 (arXiv:2106.08819)
        for name, light, heavy in (("Antlia II", 54, 39), ("Crater II", 39, 27), ("Draco", 52, 38), ("Fornax", 89, 56), ("Leo I", 47, 35), ("Sculptor", 64, 49), ("Sextans", 74, 64), ("Tucana III", 4.0, 2.8), ("Ursa Minor", 49, 35)):
            self.assertTrue(0.8 * heavy < k[name]["low"][1] < 1.25 * light, (name, k[name]["low"]))

    def test_what_the_page_says(self):
        from validation import milky_way_view
        from validation.early_view import rows_of
        rows = rows_of(milky_way_view.comparisons(self.q["beside"]))
        said = {v: sum(r["verdict"] == v for r in rows) for v in ("agrees", "strained", "disagrees", "chosen")}
        self.assertEqual(said, dict(agrees=11, strained=0, disagrees=0, chosen=0))


if __name__ == "__main__":
    unittest.main()
