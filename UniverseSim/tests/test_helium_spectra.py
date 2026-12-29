"""Tests of the mock spectra of the helium forest and of the measured depths beside them, of
the modules behind validation/helium_spectra_check.py (helium_depths, helium_spectra,
steady_light), and of its stored evidence (runs/helium_spectra_check.json)."""

import json
import math
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "helium_spectra_check.json"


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


class Depths(unittest.TestCase):
    """The measured depths, and mock ones made in the same way."""

    def setUp(self):
        self.hd = _module("helium_depths")
        import numpy as np
        self.np, self.rng = np, np.random.default_rng(1)

    def test_the_published_medians(self):
        # Worseck et al. 2019, their table of medians: stretches, quasars and median in each bin
        published = ((11, 4, 1.43), (24, 13, 1.95), (28, 15, 2.21), (28, 13, 2.53), (42, 13, 5.22), (23, 9, 5.24), (29, 6, 4.80))
        self.assertEqual((len(self.hd.DEPTHS), sum(map(len, self.hd.DEPTHS.values()))), (24, 202))
        for b, (n, quasars, median) in zip(self.hd.BINS, published):
            s = self.hd.within(self.hd.slots(), b)
            self.assertEqual((len(s), len({q["quasar"] for q in s})), (n, quasars))
            self.assertAlmostEqual(float(self.np.median(self.hd.depths(s))), median, delta=0.021)

    def test_noise_as_the_limits_have_it(self):
        # a limit is one standard deviation of a dark spectrum: noise alone looks like light in 16% of them
        slot = dict(floor=0.005, shot=1e-4)
        x = self.hd.measure(self.np.zeros(40000), slot, self.rng)
        self.assertAlmostEqual(float(self.np.mean(x < -math.log(0.005) - 1e-9)), 0.1587, delta=0.006)
        x = self.hd.measure(self.np.full(40000, 0.2), slot, self.rng)
        self.assertAlmostEqual(float(self.np.exp(-x).std()), math.sqrt(0.005 ** 2 + 1e-4 * 0.2), delta=2e-4)

    def test_every_slot_has_its_noise(self):
        for s in self.hd.slots(2.0, 4.0):
            self.assertTrue(0.0 < s["floor"] < 0.2 and s["shot"] >= 0.0, s)
            if s["limit"]:
                self.assertAlmostEqual(s["depth"], -math.log(s["floor"]))

    def test_one_line_for_each_quasar(self):
        # each line has its own transmission, so that the stretches of one quasar show the same
        slots = [dict(quasar=q, z=z, floor=1e-9, shot=0.0) for q, z in (("a", 2.8), ("a", 2.84), ("b", 2.8))]
        lines = self.np.linspace(0.1, 0.9, 50)
        x = self.np.exp(-self.hd.samples(self.np.stack([lines, lines], axis=1), [2.8, 2.84], slots, 400, self.rng))
        self.assertLess(float(abs(x[:, 0] - x[:, 1]).max()), 1e-6)
        self.assertLess(abs(float(self.np.corrcoef(x[:, 0], x[:, 2])[0, 1])), 0.2)

    def test_chances_of_the_right_and_a_wrong_model(self):
        slots = [dict(quasar=str(i), z=3.0, floor=0.01, shot=0.0) for i in range(25)]
        lines = self.np.exp(-self.rng.lognormal(math.log(2.0), 0.3, 500))[:, None]
        sets = self.hd.samples(lines, [3.0], slots, 1000, self.rng)
        real = self.hd.samples(lines, [3.0], slots, 60, self.rng)
        p = self.np.array([self.hd.chance(x, sets)[1] for x in real])
        self.assertTrue(0.35 < p.mean() < 0.65, p.mean())
        self.assertLess(self.hd.chance(1.4 * real[0], sets)[1], 0.02)

    def test_dark_stretches(self):
        slots = [dict(floor=0.01), dict(floor=0.02)]
        self.assertEqual(self.hd.dark([[-math.log(0.01), 1.0], [2.0, 3.0]], slots).tolist(), [0.5, 0.0])


class Box(unittest.TestCase):
    """What this check asks of the box of quasars (helium_box) beyond helium_end_check."""

    @classmethod
    def setUpClass(cls):
        cls.hb = _module("helium_box")
        import numpy as np
        field = np.random.default_rng(4).standard_normal((24, 24, 24)).astype(np.float32) * 0.3

        class Matter:
            linear, density = field, np.exp(field - 0.045)
        cls.np, cls.matter = np, Matter

    def march(self, made, **kw):
        zs = self.np.linspace(2.0, 7.5, 40)
        rows = [dict(z=z, H=7e-18 * ((1 + z) / 4) ** 1.5, made=made, clouds=0.012, he2=1.0) for z in zs]
        return self.hb.run(self.hb.Model(rows), self.matter, 150.0, seed=3, packet=4.0, looks=(0.5,), **kw)

    def test_all_photons_of_the_model(self):
        """level: the quasars together give off the photons of the model in every step, and
        twice the light leaves the quasars the same."""
        dt = self.hb.LIFETIME * self.hb.MYR / self.hb.STEPS
        out, twice = (self.march(v, level=True)["rows"] for v in (2e-17, 4e-17))
        self.assertAlmostEqual(sum(r["made"] for r in out) / (2e-17 * dt * len(out)), 1.0, delta=1e-6)
        n = min(len(out), len(twice))
        self.assertEqual([r["quasars"] for r in out[:n]], [r["quasars"] for r in twice[:n]])
        self.assertGreater(len(out), len(twice))
        by_chance = self.march(2e-17)["rows"]
        self.assertGreater(self.np.std([r["made"] for r in by_chance]) / (2e-17 * dt), 0.1)

    def test_every_step_is_handed_over(self):
        seen = []
        out = self.march(4e-17, level=True, until=2.2, follow=lambda z, dt, where, photons, share, clouds, edge:
                         seen.append((z, len(where), float(photons.sum()), float(share.mean()))))
        self.assertEqual(len(seen), len(out["rows"]))
        self.assertLess(seen[-1][0], 2.2)
        for r, (z, n, photons, share) in zip(out["rows"], seen):
            self.assertEqual((n, z < r["z"]), (r["quasars"], True))
            self.assertAlmostEqual(photons / 24 ** 3, r["made"], places=9)
        # what is left at the end of one step is where the next one starts
        for r, (_, _, _, share) in zip(out["rows"][1:], seen):
            self.assertAlmostEqual(r["v"], share, delta=6e-4)

    def test_paths_by_mass(self):
        runs = [self.hb.record(self.march(2e-17, level=True))]
        space, mass = self.hb.paths(runs), self.hb.paths(runs, mass=True)
        self.assertEqual([p[1:] for p in space], [p[1:] for p in mass])
        for a, b, m in zip(space, mass, runs[0]["by_mass"] + [1.0]):
            self.assertAlmostEqual(b[0], a[0] * m)
        self.assertEqual(sorted(p[0] for p in mass), [p[0] for p in mass])

    def test_light_that_the_clouds_give_off_again(self):
        """Without it the bubbles take what quasars give off, less what redshift takes. A third of
        the electrons that He III catches make a photon that can ionize again, so that there is up
        to half as much light more."""
        from tests.test_helium_end import _counted
        ratios = []
        for again in (False, True):
            u = _counted(recombination_emission=again)
            made, taken = (self.hb.Model(self.hb.model_rows(u, v)) for v in (False, True))
            ratios.append([taken.at(z)["made"] / made.at(z)["made"] for z in (4.0, 3.5, 3.0)])
        for less, more in zip(*ratios):
            self.assertTrue(0.9 < less < 1.0, less)
            self.assertTrue(1.03 < more / less < 1.5, more / less)


class Spectra(unittest.TestCase):
    """Light and gas along lines through a box."""

    def setUp(self):
        self.hs, self.hb = _module("helium_spectra"), _module("helium_box")
        import numpy as np
        self.np, self.rng = np, np.random.default_rng(2)

    def test_fast_light(self):
        np, rng = self.np, self.rng
        dark = rng.random((24, 24, 24)) < 0.02
        points, where, photons = rng.random((150, 3)) * 24, rng.random((40, 3)) * 24, rng.lognormal(0.0, 1.0, 40)
        a = self.hb.flux(points, where, photons, dark, 0.01, 4.0)
        b = self.hs.shine(points, where, photons, dark, 0.01, 4.0)
        self.assertAlmostEqual(float(b.sum() / a.sum()), 1.0, delta=0.04)
        self.assertGreater(float(np.corrcoef(a, b)[0, 1]), 0.999)

    def test_new_he2_in_changing_light(self):
        # dY/dt = 1 - G Y, in one step and in many
        G, Y = self.np.array([0.0, 1e-16, 3e-15]), self.np.array([0.0, 1e14, 5e14])
        many, t = Y, 2e14
        for _ in range(20000):
            many = many + t / 20000 * (1.0 - G * many)
        self.assertLess(float(abs(self.hs.later(Y, G, t) / many - 1.0).max()), 1e-3)

    def test_the_edge_of_a_bubble(self):
        # A slab in steady light: photons enter with G0 and are taken by the He II before them. What is
        # left at a depth is 1 / (1 + e^x), with x = G0 (t - when half of it was left)
        np = self.np
        d, dt = 0.05, 0.02                       # in optical depths of whole He II, and in 1 / G0
        left, seen = np.ones(400), []
        for i in range(3000):
            before = np.cumsum(left * d) - 0.5 * left * d
            left = left * np.exp(-dt * np.exp(-before))
            seen.append(left[200])
        seen = np.array(seen)
        half = np.interp(0.5, seen[::-1], (np.arange(3000)[::-1] + 1) * dt)
        for x in (-2.0, 1.0, 3.0, 6.0):
            y = float(np.interp(half + x, (np.arange(3000) + 1) * dt, seen))
            self.assertAlmostEqual(y / (1.0 / (1.0 + math.exp(x))), 1.0, delta=0.06, msg=str(x))

    def test_lines_follow_the_light(self):
        # one steady quasar among clouds: the rate falls as e^(-r / 10 Mpc) / r^2, x grows with time
        np, hs = self.np, self.hs
        n, size, clouds = 16, 64.0, 0.1
        lines = hs.Lines(size, np.full((n, n, n), 1e-8), lambda z: 1e-18, lambda z: 1.0, lines=20, length=40.0)
        where, photons, share = np.array([[8.0, 8.0, 8.0]]), np.array([1e3]), np.zeros((n, n, n))
        for i in range(3):
            lines(3.0 - 0.01 * (i + 1), 1e14, where, photons, share, clouds)
        G, Y, x = lines.at([2.98, 2.97])[2.97]
        d = abs(lines.points - 8.0)
        r = 4.0 * np.sqrt((np.minimum(d, n - d) ** 2).sum(axis=1)).reshape(lines.shape)
        beyond = 1e3 / size ** 3 / clouds * np.exp(-clouds * lines.wall).mean()            # evenly from farther away
        ratio = G / (1e3 * np.exp(-clouds * r) / (4.0 * math.pi * np.maximum(r, 2.0) ** 2) + beyond)
        self.assertLess(float(ratio.std() / ratio.mean()), 1e-3)
        self.assertGreater(float(r.max() / r.min()), 5.0)
        before = lines.at([2.98])[2.98]
        self.assertTrue(np.allclose(x - before[2], G * 1e14, rtol=1e-5))
        self.assertTrue(np.allclose(lines.at([2.97], 2.0)[2.97][0], 2.0 * G))
        self.assertTrue((Y > 0.0).all() and (Y <= 3e14).all())

    def test_waiting_helium_has_no_past(self):
        np, hs = self.np, self.hs
        lines = hs.Lines(64.0, np.full((16, 16, 16), 1e-8), lambda z: 1e-18, lambda z: 1.0, lines=5, length=40.0)
        share = np.ones((16, 16, 16))
        lines(2.99, 1e14, np.array([[8.0, 8.0, 8.0]]), np.array([1e3]), share, 1e-4)
        G, Y, x = lines.at([2.99])[2.99]
        self.assertTrue(np.isnan(Y).all() and np.isnan(x).all() and (G == 0.0).all())

    def gas(self, z=2.88, lines=40, **kw):
        ib, he = _module("island_box"), _module("helium_end_check")
        Y = json.loads((ROOT / "runs" / "helium_end_check.json").read_text(encoding="utf8"))["helium_mass_fraction"]
        k, power = he._power(he.sf.PARAMETER_SET, Y)
        H = lambda z: 2.2e-18 * math.sqrt(0.311 * (1.0 + z) ** 3 + 0.689)
        self.assertAlmostEqual(ib.C_MPC, 2.99792458e10 / 3.0856775814913673e24, delta=1e-20)
        return self.hs.Gas(k, power, [z - 0.04, z, z + 0.04], H, 1.899e-7, 0.0819, self.rng, lines=lines, **kw)

    def test_sums_of_lines(self):
        # the Fourier sum against one Gaussian for each pixel
        np, gas = self.np, self.gas(lines=2, length=130.0, pixel=0.05)
        T, share = gas.temperature((12000.0, 1.5)), 1e-3 * gas.D
        fast = gas.through(share, T)
        width = gas.to_speed * gas.pixel
        b = np.sqrt(2.0 * 1.380649e-16 * T / (self.hs.HELIUM_4 * 1.66053907e-24)) * 1e-5 / width
        s = self.hs.SIGMA / gas.Hs * gas.n_H * gas.helium * gas.D * share
        place = np.arange(gas.n) + gas.v / width
        for line in range(2):
            u = np.arange(gas.n)[:, None] - place[line]
            u -= gas.n * np.round(u / gas.n)
            tau = (s[line] / (math.sqrt(math.pi) * b[line]) * np.exp(-(u / b[line]) ** 2)).sum(axis=1)
            seen = np.exp(-tau)
            for i, (a, e) in enumerate(zip(gas.edges[:-1], gas.edges[1:])):
                self.assertAlmostEqual(math.log(seen[a:e].mean()) / math.log(fast[line, i]), 1.0, delta=0.03)

    def test_even_light_as_in_their_simulation(self):
        rate, own = self.hs.EVEN_LIGHT["rate"], self.hs.EVEN_LIGHT["gas"]
        for z, depth in self.hs.EVEN_LIGHT["depth"][1:4:2]:
            gas = self.gas(z, 60)
            T = gas.temperature(own)
            tau = -self.np.log(gas.through(self.hs.balance(rate, gas.recombination(T)), T))
            self.assertAlmostEqual(float(self.np.median(tau)) / depth, 1.0, delta=0.12, msg=str(z))
            self.assertTrue(0.10 < float(tau.std() / tau.mean()) < 0.27)

    def test_dark_gas_is_dark(self):
        gas = self.gas(3.16, 4)
        self.assertLess(float(gas.through(self.np.ones_like(gas.D), gas.temperature((8000.0, 1.6))).max()), 1e-4)

    def test_balance(self):
        b = self.hs.balance(self.np.array([0.0, 1e-15, 1e-12]), 1e-17)
        self.assertEqual(b[0], 1.0)
        self.assertAlmostEqual(b[1], 1e-17 / 1.01e-15)
        self.assertLess(b[2], 1.1e-5)


class SteadyLight(unittest.TestCase):
    """The stand-in for the light of Gaikwad et al. 2025, and its Anderson-Darling test."""

    def setUp(self):
        self.sl = _module("steady_light")
        import numpy as np
        self.np, self.rng = np, np.random.default_rng(3)

    def test_the_distribution_of_a2(self):
        # quantiles of Anderson & Darling 1954: 10%, 5% and 1% above
        for a, below in ((1.933, 0.90), (2.492, 0.95), (3.857, 0.99)):
            self.assertAlmostEqual(float(self.sl.chance_below(a)), below, delta=0.001)

    def test_two_samples_as_scipy_has_them(self):
        import warnings
        from scipy.stats import anderson_ksamp
        np, a, b = self.np, self.rng.random((6, 20)).round(1), self.rng.random(20).round(1)
        mine = self.sl.between(b, a)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            theirs = np.array([anderson_ksamp([b, q], midrank=False).statistic for q in a])
        # scipy gives (A^2 - 1) / a constant for the size of the samples
        slope, zero = np.polyfit(mine, theirs, 1)
        self.assertLess(float(abs(slope * mine + zero - theirs).max()), 1e-8)
        self.assertAlmostEqual(-zero / slope, 1.0, delta=1e-6)

    def test_even_chances_for_the_right_model(self):
        p = 1.0 - self.sl.chance_below(self.sl.between(self.rng.random(28), self.rng.random((3000, 28))))
        self.assertTrue(0.0 <= p.min() and p.max() <= 1.0)
        many = self.np.array([1.0 - float(self.sl.chance_below(self.sl.between(self.rng.random(28), self.rng.random((1, 28))))[0]) for _ in range(500)])
        self.assertAlmostEqual(float(many.mean()), 0.5, delta=0.05)

    def test_light_of_halos(self):
        np, ib = self.np, _module("island_box")
        k = np.geomspace(1e-4, 50.0, 400)
        power = 9000.0 * (k / 0.02) / (1.0 + (k / 0.02) ** 2) ** 1.35 / 14.0          # like that of matter at z = 3
        linear = ib.density_field(k, power, 60.0, 24, 1)
        light = self.sl.sources(k, power, 0.142, linear, 2.5, self.rng)
        self.assertAlmostEqual(float(light.sum()), 1.0, places=6)
        dense = linear > np.quantile(linear, 0.8)
        self.assertGreater(float(light[dense].sum()), 0.35)
        short, long = (self.sl.field(light, np.ones(linear.shape), path, 2.5, self.rng, rays=12, rounds=5) for path in (4.0, 60.0))
        self.assertAlmostEqual(float(short.mean()), 1.0, delta=0.01)
        self.assertGreater(float(short.std()), 1.5 * float(long.std()))

    def test_reading_what_was_put_in(self):
        # models whose depths follow from their rate alone
        np, sl, hd = self.np, self.sl, _module("helium_depths")
        slots = hd.within(hd.slots(), hd.BINS[3])
        n = len({s["z"] for s in slots})

        def rows(path):
            out = []
            for g in sl.RATES:
                tau = np.minimum(2.0 * (10.0 ** g / 3e-15) ** -0.6 * np.random.default_rng(5).lognormal(0.0, 0.3, (100, n)), 27.0)
                one = dict(depth=tau.tolist(), left=0.02 * 3e-15 / 10.0 ** g, path=path)
                out.append(dict(cold=one, warm=one, dark=0.0))
            return out
        r = sl.Reading([dict(bin=3, path=q, rows=rows(q)) for q in (1.0, 10.0)], slots, "study", mocks=20)
        tau = np.array(rows(1.0)[0]["warm"]["depth"])
        true = 2.0 * tau / np.median(tau)
        got = r.read(hd.samples(np.exp(-true), sorted({s["z"] for s in slots}), slots, 1, self.rng)[0])
        self.assertLess(abs(math.log10(got["rate"][0] / 3e-15)), 0.25)
        self.assertTrue(got["left"][1] <= 0.02 * 1.3 and got["left"][2] >= 0.02 / 1.3, got)


class Likelihood(unittest.TestCase):
    """The chance of the measured depths in a model, and its smooth surface."""

    def setUp(self):
        self.c = _module("helium_spectra_check")
        import numpy as np
        self.np, self.rng = np, np.random.default_rng(4)

    def test_all_chances_add_up(self):
        np = self.np
        F = np.exp(-self.rng.lognormal(math.log(3.0), 0.4, 300))[:, None]
        slot = dict(quasar="a", z=2.8, floor=0.02, shot=1e-4)
        x = np.linspace(-0.5, -math.log(0.02) - 1e-6, 4000)
        seen = np.exp(self.c.log_chances(F, [2.8], [slot], x[:, None]))[:, 0]
        limit = float(np.exp(self.c.log_chances(F, [2.8], [slot], np.array([[-math.log(0.02)]])))[0, 0])
        self.assertAlmostEqual(float(np.trapezoid(seen, x)) + limit, 1.0, delta=0.01)
        self.assertTrue(0.05 < limit < 0.6)

    def test_lines_stand_for_their_neighbours(self):
        F = self.np.exp(-self.np.linspace(1.0, 4.0, 301))
        self.assertTrue(self.np.allclose(self.c.spacing(F), 0.12))
        self.assertEqual(float(self.c.spacing(self.np.full(30, 0.2)).max()), self.c.WIDER[0])

    def row(self, value):
        a, g = [0.5, 0.65, 0.8, 1.0, 1.2, 1.45, 1.75, 2.2], [0.6, 0.77, 1.0, 1.3, 1.7]
        L = [[value(math.log(x), math.log(y)) for y in g] for x in a]
        return dict(z=2.9, n=20, counts=1.0, scales=a, lights=g, likelihood=L, past=[0.45 / x for x in a], outside=[0.4 / x for x in a],
                    rate=[3e-15 * x for x in a], left=[[0.4 / x for _ in g] for x in a])

    def test_a_surface_and_its_pulls(self):
        s = self.c.Surface(self.row(lambda a, g: -40.0 - 8.0 * (a - 0.2) ** 2 - 5.0 * (g + 0.1 - 0.5 * a) ** 2))
        self.assertAlmostEqual(s.best, -40.0, delta=1e-3)
        for a, g in ((0.0, 0.0), (0.4, 0.3), (0.3, -0.2)):
            one, two = s.pulls(a, g)
            self.assertAlmostEqual(one ** 2 + two ** 2, 16.0 * (a - 0.2) ** 2 + 10.0 * (g + 0.1 - 0.5 * a) ** 2, delta=2e-3)
            self.assertEqual((one > 0.0, two > 0.0), (a < 0.2, g > 0.5 * a - 0.1))

    def test_the_share_that_a_bin_allows(self):
        row = self.row(lambda a, g: -20.0 * a * a - 5.0 * g * g)
        own = [(0.36 / x, 0.01 / x) for x in row["scales"]]
        r = self.c.allowed(row, own, space=0.5)
        self.assertAlmostEqual(r["best"], 0.37, delta=0.01)
        self.assertAlmostEqual(r["off"], 40.0 * math.log(0.5 / 0.4) ** 2, delta=0.03)
        self.assertIsNone(self.c.allowed(row, own, space=0.9)["off"])                      # more than any box has
        r = r["in_boxes"]
        low, high = (0.4 * math.exp(q) for q in (-math.sqrt(1.0 / 40.0), math.sqrt(1.0 / 40.0)))
        self.assertAlmostEqual(r["best"], 0.4, delta=0.01)
        self.assertAlmostEqual(r["1"][0], low, delta=0.01)
        self.assertAlmostEqual(r["1"][1], high, delta=0.01)
        self.assertEqual(r["1"][2:], [False, False])

    def test_the_share_with_the_light_of_the_boxes(self):
        """As far as it differs from the best share with any strength of the light."""
        row = self.row(lambda a, g: -8.0 * (a - 0.2) ** 2 - 5.0 * (g + 0.3 - 0.5 * a) ** 2)
        r = self.c.allowed(row, [(0.4 / x, 1e-6) for x in row["scales"]])
        self.assertAlmostEqual(math.log(r["scale"]), 0.2, delta=0.01)
        self.assertAlmostEqual(math.log(r["as_given"]["scale"]), 4.7 / 18.5, delta=0.01)
        self.assertAlmostEqual(r["as_given"]["worse"], 0.346, delta=0.01)
        self.assertAlmostEqual(r["as_given"]["best"], 0.4 * math.exp(-4.7 / 18.5), delta=0.005)

    def test_boxes_with_less_light_for_the_early_bins(self):
        near, far = (dict(self.row(lambda a, g: -20.0 * a * a - 5.0 * g * g), z=z) for z in (2.9, 3.16))
        wide = dict(far, scales=[0.3, *far["scales"][1:]])
        own = [(0.36 / x, 0.01 / x) for x in near["scales"]]
        scan = dict(tables=dict(past=[near, far]), own=[own, own], early=dict(tables=dict(past=[wide]), own=[own]))
        a, b = self.c.readings(scan, "past")
        self.assertEqual((a, b["z"]), (self.c.allowed(near, own), 3.16))
        self.assertEqual(b, self.c.allowed(wide, own, space=0.5964))

    def test_stretches_that_resemble_each_other(self):
        np, zs = self.np, [2.8, 2.84, 2.88]
        slots = [dict(quasar=q, z=z, floor=0.01, shot=0.0, depth=2.0, limit=False) for q in "abcdefgh" for z in zs]
        tau = lambda m, same: m * np.exp(0.3 * (np.repeat(self.rng.standard_normal((600, 1)), 3, axis=1) if same
                                                else self.rng.standard_normal((600, 3))))
        for same, low, high in ((True, 0.25, 0.5), (False, 0.8, 1.01)):
            share = self.c.independent(np.exp(-tau(2.0, same)), np.exp(-tau(2.5, same)), zs, slots, np.exp(-tau(2.2, same)), self.rng, 600)
            self.assertTrue(low < share < high, (same, share))


class Study(unittest.TestCase):
    """The stored run of validation/helium_spectra_check.py."""

    @classmethod
    def setUpClass(cls):
        cls.c, cls.r = _module("helium_spectra_check"), _evidence()

    def test_the_fit_is_the_lowest(self):
        r, best = self.r, self.r["fit"]["chi2_total"]
        others = [q["chi2_total"] for v in r["profiles"].values() for q in v["points"]]
        self.assertGreaterEqual(min(others + [s["chi2_total"] for s in r["starts"]]), best - 1e-9)
        self.assertLess(max(s["chi2_total"] for s in r["starts"]) - best, 0.5)
        self.assertEqual((r["fit"]["at_bound"], r["fit"]["n_free"], r["fit"]["n_data"]), ([], 11, 121))

    def test_every_measured_depth_is_used(self):
        rows = self.r["depths"]
        self.assertEqual((len(rows), len({q["quasar"] for q in rows})), (185, 24))
        self.assertEqual([q["n"] for q in self.r["boxes"]["main"]["spectra"]["past"]], [11, 24, 28, 28, 42, 23, 29])

    def test_boxes_and_solver_end_together(self):
        """With the light that helium gives off again in the boxes too."""
        end = lambda runs: sum(q["end"] for q in runs) / len(runs)
        self.assertAlmostEqual(end(self.r["boxes"]["main"]["runs"]), self.r["ladder"][self.c.BEST]["done"], delta=0.03)
        self.assertLess(abs(self.r["again"]["chi2_total"] - self.r["fit"]["chi2_total"]), 2.0)

    def test_what_the_spectra_allow(self):
        """Read with bubbles, they mean about a third at z = 3.16, where Gaikwad et al. 2025 find 60%, and
        as little as they do at z = 2.88. Then the last study's gradual end had too much helium there."""
        for way, rows in self.r["scan"]["allowed"].items():
            early, late = (next(q for q in rows if q["z"] == z) for z in (3.16, 2.88))
            given, most = early["as_given"], early["1"][1]
            self.assertTrue(0.2 < given["1"][0] < given["best"] < given["1"][1] < 0.55, way)
            self.assertTrue(0.1 < early["1"][0] < given["1"][0] and most < 0.6, way)     # any strength of the light allows more
            self.assertGreater(min(early["off"], given["off"]), 3.0, way)                 # the study's 60%
            self.assertTrue(0.01 < late["best"] < 0.06 and late["3.84"][1] < 0.18, way)
        early, late = (next(q for q in self.r["scan"]["allowed"]["past"] if q["z"] == z) for z in (3.16, 2.88))
        self.assertTrue(early["off"] > 5.0 and early["as_given"]["off"] > 9.0, early)
        self.assertLess(max(late["3.84"][1], late["as_given"]["3.84"][1]), 0.08)
        old = next(q["pulls"] for q in self.r["ladder"]["last study"]["spectra"] if q["z"] == 2.88)
        self.assertTrue(2.0 < math.hypot(*old) < 3.5, old)

    def test_with_fewer_boxes(self):
        """Without any quarter of the boxes the spectra still allow no more than half of the helium at z = 3.16."""
        self.assertEqual(len(self.r["scan"]["with_less"]), 4)
        for rows in self.r["scan"]["with_less"]:
            early, late = (next(q for q in rows if q["z"] == z) for z in (3.16, 2.88))
            self.assertTrue(early["1"][1] < 0.55 and late["best"] < 0.06, rows)

    def test_one_gradual_history_is_enough(self):
        """All bins at once are as likely as chance has it: 14 numbers, of which the fit moves a few."""
        for way, q in self.r["scan"]["likeliest"].items():
            self.assertLess(q["boxes"]["off"], 20.0, way)
            self.assertTrue(0.8 < q["boxes"]["scale"] < 1.3, way)
        self.assertLess(self.r["fit"]["chi2"]["HeII_spectra"], 20.0)

    def test_dark_with_little_helium(self):
        for q in self.r["dark_from"]:
            self.assertTrue(0.01 < q["share"] < 0.06, q)

    def test_the_likelihood_works(self):
        for q in self.r["scan"]["coverage"]:
            self.assertTrue(1.2 < q["mean"] < 3.2 and q["below"] > 0.5, q)

    def test_the_end_hardly_moves(self):
        """Among the versions of the fit that use spectra, and with either half of these."""
        ends = {n: q["done"] for n, q in self.r["variants"].items()}
        alone = ends.pop("no helium spectra")
        self.assertTrue(2.55 < min(ends.values()) and max(ends.values()) < 2.85, ends)
        self.assertLess(alone, 2.55)
        self.assertAlmostEqual(ends["spectra beyond z = 2.82 alone"], ends["spectra below z = 2.82 alone"], delta=0.03)

    def test_the_published_way_scatters(self):
        """The stand-in for the study's model at z = 3.16, whichever way paths depend on the density: from
        the measured depths it reads what the study does, and from mock ones of a known share anything
        between a few percent and more than half."""
        at = lambda rows: next(q for q in rows if q["z"] == 3.16)
        study = at(self.r["final"]["left"])
        for way in ("study", "paths longer in dense gas"):
            q = at(self.r["study"][way])
            self.assertTrue(study["value"] - study["minus"] < q["measured"]["left"][0] < study["value"] + study["plus"], way)
            self.assertGreater(q["best"][2] - q["best"][0], 0.35, way)
            self.assertTrue(q["best"][0] < q["truth"] < q["best"][2], way)
            self.assertGreater(q["highest"] - q["lowest"], 0.4, way)

    def test_finer_steps(self):
        a, b = (next(q for q in self.r["numerics"] if q["resolution"] == n) for n in (70, 210))
        self.assertAlmostEqual(a["helium_done"], b["helium_done"], delta=0.03)
        for z, t in a["T0"].items():
            self.assertAlmostEqual(t / b["T0"][z], 1.0, delta=0.02)

    def test_neutral_patches_still_fit(self):
        b = self.r["box"]
        self.assertAlmostEqual(b["radius_cmpc"] / b["used"]["radius_cmpc"], 1.0, delta=0.05)


if __name__ == "__main__":
    unittest.main()
