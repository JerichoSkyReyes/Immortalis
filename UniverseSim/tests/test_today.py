"""Tests of the universe that runs on to today: validation/today.py (gravity and the start),
halos.py, today_sky.py, ramses/gravity.py, and the stored evidence (runs/today_check.json)."""

import json
import math
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "today_check.json"


def _module(name):
    try:
        import numpy  # noqa: F401
        import scipy  # noqa: F401
    except ImportError:
        raise unittest.SkipTest("needs numpy and scipy")
    from importlib import import_module
    return import_module("validation." + name)


def _evidence():
    return json.loads(EVIDENCE.read_text(encoding="utf8"))


def _table(np, height=1.0):
    """A power spectrum with a turn, and one rate of growth for all waves."""
    k = np.geomspace(0.01, 10.0, 200)
    return k, height * 150.0 * (k / 0.05) / (1.0 + (k / 0.05) ** 2) ** 1.6, np.full_like(k, 1.0)


class Start(unittest.TestCase):
    def setUp(self):
        self.td = _module("today")
        import numpy as np
        self.np = np
        self.td.WORKERS = 1

    def test_the_same_waves_with_more_particles(self):
        w = self.td.Waves(3, 64)
        few, many = (np_fft / n ** 1.5 for n, np_fft in ((16, w.on(16)), (32, w.on(32))))
        i = self.np.r_[0:8, 24:32]
        inner = many[self.np.ix_(i, i, self.np.arange(9))]
        near = self.np.ones(inner.shape, bool)
        near[8] = near[:, 8] = near[:, :, 8] = False              # waves that the smaller grid cannot hold
        # both start half a spacing from the corner, so the same wave has another phase
        k = [self.np.r_[0:8, -8:0], self.np.r_[0:8, -8:0], self.np.arange(9)]
        turn = self.np.exp(1j * math.pi * (1 / 16 - 1 / 32) * sum(self.np.meshgrid(*k, indexing="ij")))
        self.np.testing.assert_allclose(few[near], (inner * turn)[near], atol=1e-12)
        self.assertRaises(ValueError, w.on, 128)

    def test_the_long_waves_are_those_of_the_older_volumes(self):
        # twofluid.fields draws white noise on a grid of 32 and keeps waves below number 8
        old = self.np.fft.rfftn(self.np.random.Generator(self.np.random.PCG64(42)).standard_normal((32,) * 3))
        new = self.td.Waves(42, 64).on(32)
        i = self.td.numbers(32)
        inside = (i[0] ** 2 + i[1] ** 2 + i[2] ** 2 < 64) & (i[0] ** 2 + i[1] ** 2 + i[2] ** 2 > 0)
        self.np.testing.assert_allclose(new[inside], old[inside], atol=1e-9)
        far = (i[0] ** 2 + i[1] ** 2 + i[2] ** 2 > 64) & (abs(i[0]) < 16) & (abs(i[1]) < 16) & (i[2] < 16)
        self.assertGreater(float(abs(new[far] - old[far]).mean()), 50.0)
        self.assertAlmostEqual(float((abs(new[far]) ** 2).mean()) / 32 ** 3, 1.0, delta=0.05)

    def test_waves_at_their_mean_height(self):
        w = self.td.Waves(5, 16, fixed=True, whole=False)
        self.np.testing.assert_allclose(abs(w.c), 1.0, atol=1e-12)
        self.np.testing.assert_allclose(self.td.Waves(5, 16, fixed=True, whole=False, sign=-1).c, -w.c)

    def test_displacement_and_speed_of_a_small_wave(self):
        # in linear theory density = -div(displacement) and the speed is a^2 E f times the displacement
        td, np = self.td, self.np
        table, w = _table(np, 1e-6), td.Waves(3, 32)
        bg = td.Background()
        x, u = td.start(w, table, 32, bg=bg)
        q = ((np.indices((32,) * 3) + 0.5) * td.LENGTH / 32).reshape(3, -1)
        move = (x - q + 80.0) % 160.0 - 80.0
        np.testing.assert_allclose(u, 0.05 ** 2 * bg.E(0.05) * move, atol=2e-4 * abs(u).max())
        psi = np.fft.rfftn(move.reshape(3, 32, 32, 32), axes=(1, 2, 3))
        i, k = td.numbers(32), 2.0 * math.pi / td.LENGTH
        d = -1j * k * sum(a * b for a, b in zip(i, psi))
        inside = np.sqrt(i[0] ** 2 + i[1] ** 2 + i[2] ** 2)
        low = (inside > 0) & (inside < 15)
        # the displacement is sampled at the lattice, half a spacing from the corner, as the waves are
        height = np.sqrt(np.exp(np.interp(np.log(k * inside[low]), np.log(table[0]), np.log(table[1]))) * (32 / td.LENGTH) ** 3)
        np.testing.assert_allclose(d[low], w.on(32)[low] * height, atol=2e-3 * abs(d[low]).max())

    def test_second_order(self):
        # crossed waves push each other: the part goes with the square of their height
        td, np = self.td, self.np
        w = td.Waves(3, 32)
        half = [td.start(w, _table(np, h), 16)[0] for h in (1e-2, 4e-2)]
        q = ((np.indices((16,) * 3) + 0.5) * 10.0).reshape(3, -1)
        one, two = ((v - q + 80.0) % 160.0 - 80.0 for v in half)
        flipped = (td.start(td.Waves(3, 32, sign=-1), _table(np, 1e-2), 16)[0] - q + 80.0) % 160.0 - 80.0
        second = 0.5 * (one + flipped)
        np.testing.assert_allclose(two - 2.0 * one, 2.0 * second, atol=1e-9)
        self.assertTrue(1e-4 < abs(second).max() / abs(one).max() < 0.1)


class Gravity(unittest.TestCase):
    def setUp(self):
        self.td = _module("today")
        import numpy as np
        self.np = np
        self.td.WORKERS = 1

    def test_a_mesh_finer_than_the_lattice(self):
        # The force on a small wave is its displacement. With the exact derivative on the mesh it was
        # 3% too strong for two nodes per particle, because the lattice is the shortest wave of that mesh.
        td, np = self.td, self.np
        w = td.Waves(42, 32)
        i = td.numbers(32)
        w.c = np.where(i[0] ** 2 + i[1] ** 2 + i[2] ** 2 <= 4, w.c, 0.0)
        for mesh, off in ((16, 0.05), (32, 0.01), (64, 0.01)):
            x, _ = td.start(w, _table(np, 1e-6), 16, mesh=mesh)
            q = ((np.indices((16,) * 3) + 8.0 / mesh) * 10.0).reshape(3, -1)
            move = (x - q + 80.0) % 160.0 - 80.0
            force, energy = td.Force(mesh)(x)
            self.assertAlmostEqual(np.vdot(move, force) / np.vdot(move, move), 1.0, delta=off, msg=mesh)
            self.assertGreater(energy, 0.0)

    def test_two_particles_attract_each_other(self):
        td, np = self.td, self.np
        apart = np.array([24.0, 17.0, 31.0])
        x = np.stack([np.array([60.0, 80.0, 90.0]), np.array([60.0, 80.0, 90.0]) + apart], axis=1)
        f, _ = td.Force(32)(x)
        np.testing.assert_allclose(f.sum(axis=1), 0.0, atol=1e-9 * abs(f).max())
        # the sum over all images of a point, less the mean density (Hernquist et al. 1991, for a side of 1)
        n = np.array(np.meshgrid(*[np.arange(-4, 5)] * 3)).reshape(3, -1).T
        r = apart / 160.0 - n
        near = sum(v / q ** 3 * (math.erfc(2 * q) + 4 * q / math.sqrt(math.pi) * math.exp(-4 * q * q))
                   for v, q in zip(r, np.sqrt((r ** 2).sum(axis=1))))
        far = sum(2 * h / (h @ h) * math.exp(-math.pi ** 2 * (h @ h) / 4) * math.sin(2 * math.pi * h @ apart / 160.0) for h in n if h @ h)
        np.testing.assert_allclose(f[:, 0] * 8 * math.pi / 160.0, near + far, atol=0.01 * np.linalg.norm(near + far))

    def test_growth_of_a_small_wave(self):
        td, np = self.td, self.np
        a = np.array([0.05, 0.1, 0.5, 1.0])
        from validation.ramses.cases import matter_background
        D, f = td.growth(a, np.array([1.0, 1.0]), matter_background())     # matter alone: D ~ a
        np.testing.assert_allclose(D, np.outer(a / 0.05, [1.0, 1.0]), rtol=1e-6)
        np.testing.assert_allclose(f, 1.0, atol=1e-6)
        D, f = td.growth(a, np.array([0.99, 1.0]))
        self.assertTrue(15.0 < D[-1, 0] < D[-1, 1] < 16.0 and 0.50 < f[-1, 0] < 0.54)

    def test_a_run_follows_the_growth(self):
        td, np = self.td, self.np
        w = td.Waves(42, 32)
        i = td.numbers(32)
        w.c = np.where(i[0] ** 2 + i[1] ** 2 + i[2] ** 2 <= 4, w.c, 0.0)
        bg = td.Background()
        x, u = td.start(w, _table(np, 1e-6), 16, bg=bg, mesh=32)
        q = ((np.indices((16,) * 3) + 0.25) * 10.0).reshape(3, -1)
        first, seen = (x - q + 80.0) % 160.0 - 80.0, []
        y, _, log = td.run(x.copy(), u.copy(), td.Force(32, bands=td.Bands(32)), [0.05, 0.2, 1.0], 0.1, bg,
                           lambda a, x, u, e: seen.append(a))
        self.assertEqual((seen, len(log)), ([0.05, 0.2, 1.0], 32))
        last = (y - q + 80.0) % 160.0 - 80.0
        D = td.growth(np.array([0.05, 1.0]), np.array([1.0]), bg)[0][1, 0]
        self.assertAlmostEqual(np.vdot(first, last) / np.vdot(first, first) / D, 1.0, delta=0.01)

    def test_a_stopped_run_goes_on(self):
        td, np = self.td, self.np
        x, u = td.start(td.Waves(3, 16), _table(np), 8, mesh=16)
        kept, seen = [], []
        keep = lambda x, u, log: kept.append((x.copy(), u.copy(), list(log)))
        look = lambda a, x, u, e: seen.append(a)
        whole = td.run(x.copy(), u.copy(), td.Force(16), [0.05, 0.2, 1.0], 0.1, look=look, keep=keep)
        y, v, log = kept[18]
        self.assertEqual((len(kept), len(log), seen), (31, 20, [0.05, 0.2, 1.0]))
        rest = td.run(y, v, td.Force(16), [0.05, 0.2, 1.0], 0.1, look=look, before=log)
        self.assertEqual(seen[3:], [1.0])
        self.assertEqual(rest[2], whole[2])
        for p, q in zip(rest[:2], whole[:2]):
            np.testing.assert_array_equal(p, q)

    def test_steps_end_at_the_epochs(self):
        a, at = self.td.nodes([0.05, 0.1, 1.0], 0.05)
        self.assertEqual([a[i] for i in at], [0.05, 0.1, 1.0])
        self.assertLessEqual(float(self.np.diff(self.np.log(a)).max()), 0.05 + 1e-9)

    def test_energy_of_a_fall_without_forces(self):
        # u is constant without forces: K ~ a^-2 and no potential energy
        a = self.np.geomspace(0.1, 1.0, 400)
        log = [(float(v), 1.0 / v ** 2, -1e-3) for v in a]
        kept = self.td.energy_error(log)
        self.assertLess(abs(kept * 1e-3) / 100.0, 1e-4)


class Spectrum(unittest.TestCase):
    def setUp(self):
        self.td = _module("today")
        import numpy as np
        self.np = np

    def test_one_wave(self):
        td, np = self.td, self.np
        b = td.Bands(32)
        x = (np.arange(32) / 32)[:, None, None]
        d = np.broadcast_to(0.1 * np.cos(2 * math.pi * 3 * x), (32,) * 3)
        P = b(np.fft.rfftn(d))
        w = np.sinc(3 / 32) ** 4                                   # smoothing of the mesh, divided out
        self.assertAlmostEqual(P[2] * b.waves[2] / td.LENGTH ** 3 * w, 0.1 ** 2 / 2, places=12)
        self.assertLess(np.delete(P, 2).max(), 1e-20)

    def test_the_same_bands_on_every_mesh(self):
        small, large = self.td.Bands(32), self.td.Bands(64)
        n = small.many
        self.np.testing.assert_allclose(small.k[:n - 1], large.k[:n - 1])
        self.np.testing.assert_array_equal(small.waves[:n - 1], large.waves[:n - 1])
        self.assertEqual(small.waves[0], 18)                       # 6 of length 1 and 12 of length sqrt(2)

    def test_random_particles(self):
        # points thrown at random have the power of the volume over their number
        td, np = self.td, self.np
        x = np.random.default_rng(2).uniform(0.0, td.LENGTH, (3, 40000))
        b = td.Bands(32)
        P = b(np.fft.rfftn(td.density(x, 32) - 1.0))
        many = b.waves[:12]
        self.assertAlmostEqual(float((P[:12] * many).sum() / many.sum()) / (td.LENGTH ** 3 / 40000), 1.0, delta=0.08)

    def test_spread_in_spheres(self):
        td, np = self.td, self.np
        x = (np.arange(16) / 16)[None, :, None]
        d = 1.0 + np.broadcast_to(0.2 * np.sin(2 * math.pi * 2 * x), (16,) * 3)
        y = 2.0 * math.pi * 2 / td.LENGTH * 8.0
        w = 3.0 * (math.sin(y) - y * math.cos(y)) / y ** 3
        self.assertAlmostEqual(td.spread_in_spheres(d, 8.0), 0.2 * w / math.sqrt(2.0), places=12)


class Groups(unittest.TestCase):
    """Clumps of known places and sizes, one of them across the edge of the box."""

    def setUp(self):
        self.ha = _module("halos")
        import numpy as np
        self.np, rng = np, np.random.default_rng(4)
        self.places = np.array([[1.0, 40.0, 70.0], [99.9, 50.0, 20.0], [50.0, 0.2, 80.0]])
        self.sizes = (300, 200, 120)
        x = [rng.normal(size=(3, n)) * 0.12 + self.places[:, i:i + 1] for i, n in enumerate(self.sizes)]
        x.append(rng.uniform(0.0, 100.0, (3, 1000)))
        self.x = np.concatenate(x, axis=1) % 100.0

    def test_clumps_are_found(self):
        h = self.ha.Halos(self.x, 100.0, self.x, link=0.03, least=50)
        self.assertEqual(len(h.n), 3)
        for n, size in zip(h.n, self.sizes):
            self.assertTrue(0.97 * size <= n <= size + 2, (n, size))
        off = (h.centre - self.places + 50.0) % 100.0 - 50.0
        self.assertLess(float(self.np.sqrt((off ** 2).sum(axis=0)).max()), 0.05)
        self.assertEqual(int((h.member == 1).sum()), h.n[1])

    def test_the_densest_place(self):
        # a wide wing drags the centre of mass, not the densest place
        rng = self.np.random.default_rng(5)
        core, wing = rng.normal(size=(3, 400)) * 0.05 + 50.0, rng.normal(size=(3, 300)) * 0.15 + 50.0
        wing[0] += 0.5
        x = self.np.concatenate([core, wing], axis=1)
        h = self.ha.Halos(x, 100.0, link=0.02, least=100)
        self.assertGreater(h.centre[0, 0], 50.1)
        self.np.testing.assert_allclose(h.peaks(x)[:, 0], 50.0, atol=0.03)

    def test_what_the_particles_carry(self):
        what = self.np.stack([self.np.ones(self.x.shape[1]), self.x[0]])
        got = self.ha.deposit(self.x, what, 100.0, 8)
        self.np.testing.assert_allclose(got.sum(axis=(1, 2, 3)), what.sum(axis=1))
        self.np.testing.assert_allclose(got[0], self.ha._stencil and _module("today").counts(self.x, 8, 100.0))

    def test_the_compiled_loops_find_the_same(self):
        np, ha = self.np, self.ha
        if not shutil.which("g++"):
            self.skipTest("needs g++")
        folder = TemporaryDirectory(ignore_cleanup_errors=True)   # Windows keeps a loaded library
        self.addCleanup(folder.cleanup)
        lib = ha.library(ha.build(Path(folder.name) / "halos.so"), 2)
        for link in (0.01, 0.03, 0.2):
            plain, quick = (ha.Halos(self.x, 100.0, self.x, link=link, least=5, lib=v) for v in (None, lib))
            self.assertGreaterEqual(len(plain.n), 3)
            np.testing.assert_array_equal(quick.n, plain.n)
            np.testing.assert_array_equal(quick.member, plain.member)
            np.testing.assert_allclose(quick.centre, plain.centre, rtol=1e-12)
            np.testing.assert_allclose(quick.v, plain.v, rtol=1e-12)
        what = np.stack([np.ones(self.x.shape[1]), self.x[0]])
        np.testing.assert_allclose(ha.deposit(self.x, what, 100.0, 8, lib), ha.deposit(self.x, what, 100.0, 8), atol=1e-9)
        # out to a sphere's radius the mean density is 200 times that of the box, and one particle more would be too few
        radius, inside = ha.spheres(self.x, 100.0, self.places, lib)
        mean = self.x.shape[1] / 100.0 ** 3 * 200.0 * 4.0 * math.pi / 3.0
        for i, size in enumerate(self.sizes):
            d = (self.x - self.places[:, i:i + 1] + 50.0) % 100.0 - 50.0
            r = np.sort(np.sqrt((d ** 2).sum(axis=0)))
            count = int(inside[i])
            self.assertGreaterEqual(count, 0.97 * size)
            self.assertAlmostEqual(radius[i], (count / mean) ** (1.0 / 3.0), places=12)
            self.assertLess(r[count - 1], radius[i])
            self.assertEqual(int((r < radius[i]).sum()), count)


class Published(unittest.TestCase):
    def setUp(self):
        self.ts = _module("today_sky")
        import numpy as np
        self.np = np

    def test_shares_in_halos(self):
        # Watson et al. 2013 at sigma = 1 and Tinker et al. 2008 at z = 0
        self.assertAlmostEqual(float(self.ts.watson(1.0)), 0.282 * (1.406 ** 2.163 + 1.0) * math.exp(-1.21), places=12)
        self.assertAlmostEqual(float(self.ts.tinker(1.0, 0.0)), 0.186 * ((1.0 / 2.57) ** -1.47 + 1.0) * math.exp(-1.19), places=12)
        self.assertLess(self.ts.tinker(0.7, 1.0), self.ts.tinker(0.7, 0.0))

    def test_spread_of_a_power_law(self):
        # P ~ k^-2 gives sigma ~ M^(-1/6)
        k = self.np.geomspace(1e-5, 1e3, 4000)
        s = self.ts.sigma(self.np.array([1e12, 1e15]), k, 1.0 / k ** 2, 4e10)
        self.assertAlmostEqual(float(s[0] / s[1]), 1e3 ** (1.0 / 6.0), delta=0.01)

    def test_halos_between_two_masses(self):
        # with sigma = (M / M0)^-0.2 and a constant share the number is an integral by hand
        edges = 10.0 ** self.np.array([12.0, 12.25, 12.5])
        got = self.ts.number(edges, lambda m: (m / 1e13) ** -0.2, 4e10, lambda s: 0.3 * self.np.ones_like(s))
        exact = 4e10 * 0.3 * 0.2 * (1.0 / edges[:-1] - 1.0 / edges[1:])
        self.np.testing.assert_allclose(got, exact, rtol=3e-3)

    def test_mass_within_another_radius(self):
        # with all matter at the critical density the two masses are the same; else the inner one is smaller
        m = self.np.array([1e12, 1e14])
        self.np.testing.assert_allclose(self.ts.to_critical(m, 1.0, 0.68), m, rtol=1e-6)
        inner = self.ts.to_critical(m, 0.31, 0.68) / m
        self.assertTrue((0.70 < inner).all() and (inner < 0.80).all() and inner[0] > inner[1], inner)
        self.assertAlmostEqual(float(self.ts.concentration(1e12 / 0.68, 0.68)), 10 ** 0.905, places=9)

    def test_when_space_grows_faster(self):
        # matter and a constant dark energy: (1 + z)^3 = 2 Omega_L / Omega_m
        from validation import today_check as tc
        from validation.ramses.cases import matter_background
        bg = matter_background(0.16, 0.315)
        self.assertAlmostEqual(tc.faster_from(bg), (2.0 * 0.685 / 0.315) ** (1.0 / 3.0) - 1.0, delta=2e-4)
        own = tc.setting().Omega_m0                                                 # radiation and neutrinos count too
        self.assertAlmostEqual(tc.faster_from(tc.setting()), (2.0 * (1.0 - own) / own) ** (1.0 / 3.0) - 1.0, delta=0.002)

    def test_growth_of_halos(self):
        # Fakhouri et al. 2010: a halo of 10^12 suns gains 46.1 suns a year today on average
        from immortalis.cosmology import Background
        z = self.np.array([0.0, 0.01, 1.0])
        m = self.ts.growth_of_halos(1e12, z, Background())
        years = 0.01 * 9.77792e11 / Background().params.H0
        self.assertAlmostEqual((m[0] - m[1]) / years, 46.1, delta=1.0)
        self.assertTrue(0.45 < m[2] / m[0] < 0.55)

    def test_growth_of_halos_by_spread(self):
        # Correa et al. 2015: heavier halos are younger, and equation 24 gives the growth of today, 71.6 (1 - a) f suns
        # a year for 10^12 suns and H0 = 70
        np, ts = self.np, self.ts
        spread = lambda m: (np.asarray(m) / 1e13) ** -0.18
        z = np.linspace(0.0, 3.0, 3001)
        m = np.array([ts.history_of_halos(10.0 ** x, z, spread, -0.52) for x in (12, 13, 14)])
        share = m / m[:, :1]
        self.assertTrue((np.diff(share, axis=1) < 0).all() and (np.diff(share, axis=0)[:, 1:] < 0).all())
        f = (float(spread(1e12 / (4.137 * 1.2465 ** -0.9476))) ** 2 - float(spread(1e12)) ** 2) ** -0.5
        rate = (m[0][0] - m[0][1]) / 1e-3 * 70.0 / 9.77792e11
        self.assertAlmostEqual(rate, 71.6 * f * 0.52 * 1.686 * math.sqrt(2.0 / math.pi), delta=0.2)

    def test_surveys(self):
        flat = [q for data in self.ts.SPEEDS.values() for q in data]
        self.assertEqual(len(flat), 13)
        self.assertTrue(all(0.0 < z < 1.5 and 0.2 < v < 0.65 and low > 0 and high > 0 for z, v, low, high in flat))
        self.assertEqual([len(v) for v in self.ts.GROUPS.values()], [14, 22])

    def test_clusters_seen_in_x_rays(self):
        # equation 1 of Boehringer et al. 2017 at 10^14 suns / h70, and the 4.4% of all matter that they give
        ts, np = self.ts, self.np
        self.assertAlmostEqual(float(ts.reflex(1e14, 0.7)) / (1.237e-5 * 2 ** 0.907 * math.exp(-1 / 0.961)), 1.0, places=12)
        m = np.geomspace(1e14, 1e16, 4000)
        n = ts.reflex(m, 0.7)
        self.assertAlmostEqual(float(np.sum(0.5 * (m[1:] + m[:-1]) * -np.diff(n))) / (ts.RHO * 0.49 * 0.285), 0.044, delta=0.004)
        # the matter density and the height of the waves of Ghirardini et al. 2024 give their S_8
        q = ts.EROSITA
        self.assertAlmostEqual(q["sigma8"] * math.sqrt(q["omega_m"] / 0.3), 0.86, delta=0.01)

    def test_halos_heavier_than_a_mass(self):
        # with all matter at the critical density no mass changes, and the number is an integral by hand
        ts, np = self.ts, self.np
        cuts = np.array([1e13, 1e14])
        got = ts.above(cuts, lambda m: (m / 1e13) ** -0.2, 4e10, 1.0, 0.68, lambda s: 0.3 * np.ones_like(s))
        np.testing.assert_allclose(got, 4e10 * 0.3 * 0.2 * (1.0 / cuts - 1.0 / 2e16), rtol=3e-3)
        # bins of 0.2 with 10^-4 and 10^-5 per factor of ten; half of the first one lies above the cut
        n, e = ts.counted(((14.2, -5.0, 0.5), (14.0, -4.0, 0.1)), 1e14)
        self.assertAlmostEqual(n, 0.1 * 1e-4 + 0.2 * 1e-5, places=12)
        self.assertAlmostEqual(e, math.hypot(0.1 * 1e-4 * 0.1, 0.2 * 1e-5 * 0.5), places=12)


class Comparisons(unittest.TestCase):
    """What today_check.py makes of finished runs, with runs and a theory whose answers are known."""

    def setUp(self):
        self.tc, self.ts = _module("today_check"), _module("today_sky")
        import numpy as np
        from types import SimpleNamespace
        from immortalis.cosmology import Background
        self.np, bg = np, Background()
        k = np.geomspace(1e-4, 50.0, 400)
        # matter alone: waves grow with the size of space
        self.th = SimpleNamespace(
            bg=bg, rho=self.tc.density_of(bg), power=lambda z: (k, 2e4 * (k / 0.02) / (1.0 + (k / 0.02) ** 2) ** 1.4 / (1.0 + z) ** 2),
            growth=lambda z, k, z0=19.0: (np.array([[(1.0 + z0) / (1.0 + v)] * len(k) for v in z]), np.ones((len(z), len(k)))),
            sigma8=lambda z: 0.8 / (1.0 + z), speed=lambda z: 0.8 / (1.0 + z))

    def _run(self, height, rate, z=(19.0, 2.0, 1.0, 0.0), z0=19.0):
        put = [30.0, 20.0, 10.0]
        rows = [dict(z=v, power=[q * height ** 2 * ((1.0 + z0) / (1.0 + v)) ** 2 for q in put], rate=[rate] * 3) for v in z]
        return dict(settings=dict(z0=z0), k=[0.05, 0.1, 0.15], waves=[18, 62, 98], put=put, rows=rows)

    def test_speed_of_growth(self):
        # a box whose waves have the mean height and grow at the mean rate has the speed of theory
        for start in (19.0, 49.0):
            got = self.tc.speeds(self._run(1.0, 1.0, z0=start), self.th)
            self.assertEqual([q["z"] for q in got], [2.0, 1.0, 0.0])                 # nothing before z = 6
            for q in got:
                self.assertAlmostEqual(q["box"], 0.8 / (1.0 + q["z"]), places=5)
        both = self.tc.speeds_of_boxes([self._run(1.1, 1.0), self._run(0.9, 0.9)], self.th)
        last = both[-1]
        self.assertAlmostEqual(last["mean"], 0.5 * (1.1 + 0.81) * 0.8, places=5)
        self.assertAlmostEqual(last["error"], 0.5 * (1.1 - 0.81) * 0.8, places=5)
        self.assertEqual(last["theory"], 0.8)

    def test_speeds_against_surveys(self):
        rows = [dict(z=z, mean=0.5, error=0.03) for z in (3.0, 1.0, 0.0)]
        got = self.tc.against_surveys(self.th, rows)
        for name, r in got.items():
            for q in r["points"]:
                side = q["low"] if q["value"] > 0.5 else q["high"]
                self.assertAlmostEqual(q["pull_boxes"], (q["value"] - 0.5) / math.hypot(side, 0.03), places=3)
            self.assertAlmostEqual(r["chi2_boxes"], sum(q["pull_boxes"] ** 2 for q in r["points"]), delta=2e-3 * r["chi2_boxes"] + 1e-3)

    def test_clusters_heavier_than_a_mass(self):
        sizes = {"main": [90000, 20000, 9000, 3000], "one": [40000, 3000], "two": [30000, 25000, 30], "three": [500]}
        today = {n: dict(particle=1e10, sizes=v) for n, v in sizes.items()}
        got = self.tc.against_clusters(today, self.th, [[1e-6] * 4, [2e-6] * 4, [3e-6] * 4])
        inner = lambda n: self.ts.to_critical(self.tc.corrected(self.np.array(n, float)) * 1e10, self.th.bg.Omega_m0, self.th.bg.params.H0 / 100.0)
        for name, row in zip(sizes, [got["main"], *got["boxes"]]):
            self.assertEqual(row, [int((inner(sizes[name]) > c).sum()) for c in got["cuts"]], name)
        heavy = [row[2] for row in got["boxes"]]
        self.assertEqual(heavy, [1, 2, 0])
        self.assertAlmostEqual(got["mean"][2], 1.0, places=6)
        self.assertAlmostEqual(got["error"][2], 1.0 / math.sqrt(3.0), places=3)
        self.assertAlmostEqual(got["erosita"][1][0], 2e-6 * 160.0 ** 3, places=3)
        self.assertAlmostEqual(got["heavier_than"] / (1e14 * 0.7 / (self.th.bg.params.H0 / 100.0)), 1.0, places=4)

    def test_ancestors(self):
        # two halos that merge: the bigger one is the ancestor. A new halo has none.
        np, tc = self.np, self.tc
        from types import SimpleNamespace
        w = tc.Watch(8, SimpleNamespace(length=160.0, n=8), self.th.bg, None)
        w.rows = [dict(z=1.0), dict(z=0.0)]
        w._parents(SimpleNamespace(member=np.array([0] * 5 + [1] * 3 + [-1] * 4), n=np.array([5, 3])))
        w._parents(SimpleNamespace(member=np.array([0] * 8 + [1] * 3 + [-1]), n=np.array([8, 3])))
        self.assertEqual([p.tolist() for p in w.parents], [[-1, -1], [0, -1]])

    def test_the_clock_for_the_exchange(self):
        rows = [dict(a=a, z=1.0 / a - 1.0, age=self.th.bg.age_Gyr(a)) for a in (0.05, 0.5, 1.0)]
        main = dict(settings=dict(n=8, mesh=16, step=0.1, seed=42, length=160.0), steps=30, rows=rows)
        c = self.tc.clock(main)
        self.assertEqual((c["settings"]["z0"], c["settings"]["z1"], c["n"], c["particles_per_axis"]), (rows[0]["z"], 0.0, 16, 8))
        self.assertEqual((c["frames"][0]["step"], c["frames"][-1]["step"], c["frames"][-1]["a"]), (0, 31, 1.0))
        self.assertAlmostEqual(c["frames"][-1]["age_Gyr"], 13.787, delta=0.001)


class Page(unittest.TestCase):
    """How the page keeps the maps and the comparisons (validation/today_view.py)."""

    def setUp(self):
        self.tv = _module("today_view")
        import numpy as np
        self.np = np

    def test_maps_come_back(self):
        import hashlib
        maps = self.np.random.default_rng(1).integers(0, 64, (3, 16, 16), dtype=self.np.uint8)
        text = self.tv.packed(maps)
        self.assertEqual([self.tv.unpacked(t, 16) for t in text], [m.tobytes() for m in maps])
        self.assertRaises(ValueError, self.tv.unpacked, text[0], 8)
        picture = dict(pixels=16, epochs=[2.0, 1.0, 0.0], sha256=hashlib.sha256(maps.tobytes()).hexdigest())
        self.assertEqual(self.tv.checked(text, picture), text)
        self.assertRaises(ValueError, self.tv.checked, text[::-1], picture)
        page = "x" + self.tv.SLOT + json.dumps(text) + "</script>y"
        self.assertEqual(self.tv.maps_in(page), text)

    def test_age_between_epochs(self):
        # matter alone: the age goes as (1 + z)^-1.5
        at = self.tv.ages(dict(rows=[dict(z=z, age=14.0 * (1.0 + z) ** -1.5) for z in (19.0, 3.0, 0.5, 0.0)]))
        for z in (19.0, 7.0, 1.0, 0.2, 0.0):
            self.assertAlmostEqual(at(z), 14.0 * (1.0 + z) ** -1.5, places=9)

    def test_comparisons_in_pairs(self):
        columns = ("quantity", "model", "against", "points", "sigma", "verdict", "source", "report")
        rows = [("Speed", m, "DESI", 6, s, v, "a paper", "TODAY.md") for m, s, v in (("theory", 0.4, "agrees"), ("boxes", 3.1, "disagrees"))]
        data = lambda rows: dict(tables=dict(comparisons=dict(
            columns=[dict(key=c) for c in columns], values={c: [r[i] for r in rows] for i, c in enumerate(columns)})))
        html = self.tv.comparison_table(data(rows))
        self.assertEqual((html.count("<tr>"), html.count("Agrees · 0.4"), html.count("Disagrees · 3.1")), (2, 1, 1))
        other = [rows[0], (rows[1][0], rows[1][1], "SDSS", *rows[1][3:])]
        self.assertRaises(ValueError, self.tv.comparison_table, data(other))


class Stored(unittest.TestCase):
    """The run to today and its comparisons, as stored in runs/today_check.json."""

    @classmethod
    def setUpClass(cls):
        cls.r = _evidence()
        cls.p, cls.q = cls.r["parts"], cls.r["results"]
        cls.main = cls.p["main"]

    def test_it_ends_today(self):
        s, rows = self.main["settings"], self.main["rows"]
        self.assertEqual((s["n"], s["mesh"], s["length"], s["seed"]), (256, 512, 160.0, 42))
        self.assertEqual((rows[0]["z"], rows[-1]["z"], rows[-1]["a"], len(rows)), (19.0, 0.0, 1.0, 32))
        self.assertAlmostEqual(rows[-1]["age"], 13.787, delta=0.001)
        steps = [b["age"] - a["age"] for a, b in zip(rows, rows[1:])]
        self.assertGreater(min(steps), 0.0)
        self.assertLess(max(steps), 1.0)                          # no leap of a billion years between the maps
        clock = json.loads((ROOT / "runs" / "today_run.json").read_text(encoding="utf8"))
        self.assertEqual([(f["z"], f["age_Gyr"]) for f in clock["frames"]][-1][1], rows[-1]["age"])
        self.assertEqual((clock["frames"][-1]["a"], clock["frames"][-1]["step"]), (1.0, self.main["steps"]))

    def test_energy(self):
        runs = {n: r["energy"] for n, r in self.p.items() if "energy" in r}
        self.assertEqual(len(runs), 10)
        for name, lost in runs.items():
            self.assertLess(abs(lost), 0.02, name)

    def test_structure_only_grows(self):
        rows = self.main["rows"]
        self.assertTrue(all(b["inside"] >= a["inside"] for a, b in zip(rows, rows[1:])))
        for first in (0, 1, 2):
            long = [r["power"][first] for r in rows]
            self.assertTrue(all(b > a for a, b in zip(long, long[1:])), first)

    def test_long_waves_follow_theory_while_they_are_small(self):
        early = next(r for r in self.q["long"] if r["z"] == 5.19)
        self.assertAlmostEqual(early["all"], 1.0, delta=0.03)

    def test_all_waves_follow_hmcode_down_to_six_megaparsecs(self):
        # six boxes together, because one is ruled by the chance of its few long waves
        for r in self.q["waves_boxes"]:
            for k, v, e in zip(r["k"], r["ratio"], r["error"]):
                if 2.0 * math.pi / k > 6.0:
                    self.assertLess(abs(v - 1.0), max(0.05, 3.0 * e), (r["z"], 2.0 * math.pi / k))
        now = self.q["waves_boxes"][-1]
        self.assertLess(now["ratio"][-1], 0.8)                   # shorter ones are lost to the mesh

    def test_choices_of_the_run(self):
        # waves longer than 10 Mpc, today
        for name, lines in self.q["beside"].items():
            many = sum(k < 2.0 * math.pi / 10.0 for k in self.p["128^3 particles"]["k"])
            now = next(r for r in lines if r["z"] == 0.0)
            for v in now["power"][:many]:
                self.assertAlmostEqual(v, 1.0, delta=0.05, msg=name)
            a, b = (v[0] for v in now["halos"])                   # above 1e13 suns
            finer = name in ("256^3 particles", "mesh twice as fine")
            self.assertAlmostEqual(a / b, 1.1 if finer else 1.0, delta=0.02, msg=name)      # only the mesh matters

    def test_ramses_moves_the_same_particles_alike(self):
        amr = self.p["RAMSES, refined"]
        self.assertEqual((amr["settings"]["n"], amr["settings"]["levels"], amr["rows"][-1]["z"]), (64, 6, 0.0))
        for row in amr["rows"]:
            for v, most in zip(row["apart"], (0.002, 0.007, 0.02, 0.07)):
                self.assertLess(v, most, row["z"])
            self.assertGreater(row["pairs"]["found"], 0.9 * row["pairs"]["halos"])
            self.assertAlmostEqual(row["pairs"]["mass"][1], 1.0, delta=0.06)
        # what the coarser mesh of this project misses: small halos and dense centres
        own, ref = amr["rows"][-1]["counts"]["20"]
        self.assertLess(own, 0.9 * ref)
        self.assertLess(amr["rows"][-1]["pairs"]["critical"][1], 0.5)

    def test_ramses_is_nearer_to_the_formula(self):
        now, expected = self.p["RAMSES, refined"]["rows"][-1], self.q["refined"][-1]
        self.assertEqual((now["z"], expected["z"]), (0.0, 0.0))
        for m, (own, ref) in now["counts"].items():
            self.assertAlmostEqual(ref / expected["waves_of_box"][m], 1.0, delta=0.13, msg=m)
        for m in ("20", "50", "100"):                            # what the coarser mesh of this project loses
            self.assertLess(now["counts"][m][0] / expected["waves_of_box"][m], 0.85, m)

    def test_gas_against_ramses(self):
        few, many = self.p["gas 64^3"]["rows"], self.p["gas 128^3"]["rows"]
        self.assertEqual([r["z"] for r in few], [2.0, 1.0, 0.5, 0.0])
        for a, b in zip(few, many):
            self.assertLess(a["apart"]["0_2"]["cold"], 0.004)
            self.assertLess(b["apart"]["0_2"]["cold"], a["apart"]["0_2"]["cold"])       # finer cells bring them together
            self.assertLess(b["apart"]["0_2"]["gas"], a["apart"]["0_2"]["gas"])
            self.assertEqual((a["no_pressure"][0], b["no_pressure"][0]), (0, 0))
        self.assertGreater(few[-1]["no_pressure"][1], 1000)                             # cells of RAMSES without pressure

    def test_halos_against_the_formula(self):
        now = self.q["boxes"]["rows"][-1]
        self.assertEqual((now["z"], len(now["counted"])), (0.0, 6))
        first, masses = self.q["boxes"]["first"], self.r["settings"]["masses"]
        heavy = next(i for i, m in enumerate(masses[first:]) if m >= 13.0)
        mean = sum(sum(row[heavy:]) for row in now["counted"]) / 6.0
        self.assertAlmostEqual(mean / sum(now["average"][heavy:]), 1.0, delta=0.1)
        large = self.q["halos"]["rows"][-1]                       # the large box has light halos too, but too few of them
        edges = masses[self.q["halos"]["first"]:]
        ratio = lambda who: math.fsum(c for c, m in zip(large["counted"], edges) if who(m)) / math.fsum(a for a, m in zip(large["average"], edges) if who(m))
        self.assertAlmostEqual(ratio(lambda m: m >= 13.0), 1.0, delta=0.1)
        self.assertAlmostEqual(ratio(lambda m: 12.0 <= m < 12.5), 0.82, delta=0.05)
        self.assertLess(ratio(lambda m: m < 12.0), 0.75)

    def test_clusters_against_telescopes(self):
        c = self.q["clusters"]
        i = c["cuts"].index(c["heavier_than"])
        low, middle, high = (r[i] for r in c["erosita"])
        self.assertLess(abs(c["formula"][i] - middle), 2.0 * 0.5 * (high - low))
        self.assertLess(abs(c["mean"][i] - middle), 2.0 * math.hypot(0.5 * (high - low), c["error"][i]))
        # Colossus 1.4.2 gives 41.7 with Tinker et al. 2008 and 42.1 with Despali et al. 2016 for the same matter
        for name in ("formula", "formula_tinker"):
            self.assertAlmostEqual(c[name][i] / 41.9, 1.0, delta=0.05, msg=name)
        # telescopes disagree with each other: these comparisons stay in the record
        self.assertGreater(c["groups"]["GAMA"][0], 3.0 * c["reflex"][i])
        for name, g in self.q["groups"].items():
            self.assertGreater(g["chi2_theory"], 3.0 * len(g["points"]), name)

    def test_surveys_of_growth(self):
        s = self.q["surveys"]
        self.assertEqual({n: len(r["points"]) for n, r in s.items()}, {"6dFGS": 1, "SDSS": 6, "DESI": 6})
        for name, r in s.items():
            self.assertLess(r["chi2_theory"], 2.0 * len(r["points"]), name)
            self.assertLess(r["chi2_boxes"], 2.0 * len(r["points"]), name)

    def test_growth_of_halos(self):
        f = self.q["families"]
        for name, r in f.items():
            low, high = sorted((r["half_theory"], r["half_correa"]))
            self.assertGreater(r["half"], 0.75 * low, name)
            self.assertLess(r["half"], 1.15 * high, name)
        self.assertGreater(f["Milky Way"]["half"], f["group"]["half"])                  # small things came first
        self.assertGreater(f["group"]["half"], f["cluster"]["half"])
        # the clusters of this box came late, by no more than chance allows in the six smaller boxes
        dates = self.q["families_boxes"]["cluster"]
        mean = sum(dates) / 6.0
        self.assertEqual(len(dates), 6)
        self.assertLess(abs(f["cluster"]["half"] - mean), 2.0 * math.sqrt(sum((v - mean) ** 2 for v in dates) / 5.0))

    def test_what_the_page_says_of_the_telescopes(self):
        from validation.early_view import rows_of
        rows = rows_of(_module("today_view").comparisons(self.r))
        self.assertEqual((len(rows), len(self.q["clusters"]["boxes"])), (14, 6))
        for r in rows:
            agrees = r["quantity"] == "Speed at which structure grows" or r["against"] == "eROSITA"
            self.assertEqual(r["verdict"] == "agrees", agrees, (r["quantity"], r["model"], r["against"]))
        now = self.q["speeds"][-1]
        self.assertGreater(now["box"], self.q["speeds_boxes"][-1]["theory"])            # chance gave this box high waves


class Refined(unittest.TestCase):
    """The files of a RAMSES run whose mesh refines itself."""

    def test_the_start_is_written(self):
        gravity, td = _module("ramses.gravity"), _module("today")
        import numpy as np
        from validation.ramses.cases import matter_background
        bg = matter_background(0.16, 0.31)
        td.WORKERS = 1
        x, u = td.start(td.Waves(3, 16), _table(np), 8, bg=bg)
        with TemporaryDirectory() as tmp:
            folder = Path(tmp) / "case"
            gravity.prepare(folder, x, u, 8, td.LENGTH, bg, [0.05, 0.5, 1.0], levels=3)
            text = (folder / "params.nml").read_text(encoding="ascii")
            for line in ("levelmin=3", "levelmax=6", "noutput=2", "m_refine=1*0.,2*8.", "hydro=.false."):
                self.assertIn(line, text)
            self.assertEqual(len(json.loads((folder / "input.json").read_text(encoding="utf8"))), 7)
            self.assertRaises(FileExistsError, gravity.prepare, folder, x, u, 8, td.LENGTH, bg, [0.05, 1.0], levels=3)
        with self.assertRaises(ValueError):
            gravity.prepare(Path("nowhere"), x, u, 8, td.LENGTH, td.Background(), [0.05, 1.0], levels=3)


if __name__ == "__main__":
    unittest.main()
