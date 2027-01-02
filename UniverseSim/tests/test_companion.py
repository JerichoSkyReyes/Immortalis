"""Tests of the heavy clump that falls into a halo like the Milky Way's: validation/companion.py (a run cut short, one clump through time,
its orbit, what came with it), the parts of satellites.py, satellites_check.py and galaxy.py that reach past today, and the stored evidence
(runs/companion_check.json)."""

import json
import math
from pathlib import Path
import unittest

from .test_satellites import _library, _module, tearDownModule  # noqa: F401

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "companion_check.json"


class Times(unittest.TestCase):
    def setUp(self):
        self.co, self.mw = _module("companion"), _module("milky_way")
        self.bg = _module("today_check").setting()

    def test_later(self):
        now = float(self.mw.age(self.bg, 1.0))
        self.assertAlmostEqual(self.co.later(self.bg, 0.0), 1.0, delta=1e-12)
        for years in (-3.0, 0.1, 1.5):
            self.assertAlmostEqual(float(self.mw.age(self.bg, self.co.later(self.bg, years))) - now, years, delta=1e-9)
        # the speed at which it grows today, in parts of its size in a billion years
        self.assertAlmostEqual((self.co.later(self.bg, 1e-3) - 1.0) * 977.792e3, self.bg.params.H0, delta=0.01)

    def test_a_galaxy_grows_on_after_today(self):
        """In the code of the run it pulls as its formula says at every date up to the last one of the run."""
        import numpy as np
        gx, lib = _module("galaxy"), _library()
        galaxy, soft, d = gx.Galaxy(6e14), 1e-3, np.array([[0.02, -0.01], [0.0, 0.03], [0.01, 0.0]])

        def off(until, a):
            held, g = gx.Held(lib, galaxy, np.full(3, 80.0), np.zeros(3), 0.25, soft, self.bg, until=until), np.empty((3, 2))
            lib.feel(held.b, a, 2, np.ascontiguousarray(d), g)
            want = galaxy.pull(1e3 * a * d, a, 1e3 * a * soft) * a * a * 1e3 / self.bg.params.H0 ** 2
            return float(np.abs(g - want).max() / np.abs(want).max())
        for until, a in ((1.0, 0.6), (1.1, 0.6), (1.1, 1.05), (1.1, 1.1)):
            self.assertLess(off(until, a), 1e-4)
        self.assertGreater(off(1.0, 1.1), 1e-3)                       # with a table that ends today it would stay as it is


class Orbit(unittest.TestCase):
    def setUp(self):
        import numpy as np
        self.np, self.co, self.sa = np, _module("companion"), _module("satellites")

    def test_a_straight_way(self):
        np, co = self.np, self.co
        t = np.array([0.0, 0.3, 0.7, 1.0])
        v = np.array([-200.0, 0.0, 0.0])
        place = np.array([100.0, 60.0, 0.0])[:, None] + v[:, None] * t / self.sa.GYR
        q = co.Path(t, place, np.repeat(v[:, None], 4, axis=1))
        when, far, speed = q.nearest()
        self.assertAlmostEqual(when, 0.5 * self.sa.GYR, delta=1e-3)
        self.assertAlmostEqual(far, 60.0, delta=1e-3)
        self.assertAlmostEqual(speed, 200.0, delta=1e-6)
        edge = np.full(4, math.hypot(60.0, 50.0))
        self.assertAlmostEqual(q.crosses(edge), 0.25 * self.sa.GYR, delta=2e-3)
        self.assertIsNone(q.crosses(np.full(4, 50.0)))
        self.assertAlmostEqual(q.nearest(0.8)[0], 0.8, delta=1e-9)

    def test_a_round_way(self):
        """Ten points to a turn are enough to find the distance within a two-hundredth."""
        np, co = self.np, self.co
        t = np.linspace(0.0, 1.0, 11)
        w = 2.0 * math.pi
        place = 70.0 * np.array([np.cos(w * t), np.sin(w * t), 0.0 * t])
        speed = 70.0 * w * self.sa.GYR * np.array([-np.sin(w * t), np.cos(w * t), 0.0 * t])
        q = co.Path(t, place, speed)
        some = np.linspace(0.0, 1.0, 301)
        np.testing.assert_allclose(q.far(some), 70.0, rtol=5e-3)
        np.testing.assert_allclose(np.sqrt((q.at(some)[1] ** 2).sum(axis=0)), 70.0 * w * self.sa.GYR, rtol=2e-2)
        np.testing.assert_allclose(q.at(t)[0], place, atol=1e-9)

    def test_seen_from_above(self):
        np = self.np
        place, speed = np.array([10.0, 20.0, -5.0]), np.array([-100.0, 30.0, 250.0])
        turn = self.co.face_on(place, speed)
        np.testing.assert_allclose(turn @ turn.T, np.eye(3), atol=1e-12)
        self.assertAlmostEqual(float(np.linalg.det(turn)), 1.0, delta=1e-12)
        p, v = turn @ place, turn @ speed
        np.testing.assert_allclose(p, [np.linalg.norm(place), 0.0, 0.0], atol=1e-9)
        self.assertGreater(v[1], 0.0)
        self.assertAlmostEqual(v[2], 0.0, delta=1e-9)


class Halo(unittest.TestCase):
    """A made-up halo whose run ends after today, with a heavy clump that comes in with others around it."""

    def setUp(self):
        import numpy as np
        self.np = np
        self.co, self.sa, self.mw = (_module(n) for n in ("companion", "satellites", "milky_way"))
        bg = _module("today_check").setting()
        a, n, self.centre = [0.5, 0.7, 1.0, 1.1], 1000, np.full(3, 80.0)
        rng = np.random.default_rng(8)
        # numbers of the particles: the halo, the heavy clump, one that comes with it, one that it swallows, one that the halo swallows
        ends = dict(halo=(0, 600), heavy=(600, 780), friend=(780, 850), eaten=(850, 920), other=(920, 1000))
        # distance from the middle of the halo [kpc] at each epoch
        far = dict(halo=(0, 0, 0, 0), heavy=(600, 400, 150, 60), friend=(630, 430, 190, 20), eaten=(560, 395, 155, 62), other=(100, 50, 8, 8))

        class Fake:
            particle, soft, spacing, high, low, share = 1e7, 1e-3, 0.04, 11, 6, 60.0
            origin, kind = np.arange(3 * n).reshape(3, n), np.full(n, 5, np.uint8)

            def __init__(self, centre):
                self.a, self.bg, self.fine, self.mass = [0.1, *a], bg, np.arange(n), np.full(n, self.particle)
                self.x = []
                for i, v in enumerate(a):
                    x = np.empty((3, n))
                    for name, (s, e) in ends.items():
                        x[:, s:e] = (centre + np.array([far[name][i] / 1e3 / v, 0.0, 0.0]))[:, None] + rng.normal(0.0, 1e-5, (3, e - s))
                    x[:, 300:600] = centre[:, None] + rng.normal(0.0, 3e-2, (3, 300))
                    self.x.append(x)
                self.v = np.zeros((3, n))
                self.v[1, :600] = 50.0

            def load(self, i, fine=False):
                return self.x[i - 1], self.v
        self.run, names = Fake(self.centre), list(ends)
        fam = []
        for t, who in enumerate((names, names[:3] + names[4:], names[:3], names[:3])):
            core = np.array([np.arange(ends[k][0], ends[k][0] + self.mw.CORE) for k in who])
            now = dict(a=a[t], n=np.array([ends[k][1] - ends[k][0] for k in who]), centre=np.array([self.run.x[t][:, c[0]] for c in core]).T, v=np.zeros((3, len(who))), top=np.full(len(who), 20.0),
                       at=np.full(len(who), 2e-3), half=np.full(len(who), 1e-3), first=np.ones(len(who), bool), core=core)
            before = np.full((2, len(who)), -1, np.int64)
            if t:
                before = np.array([[t - 1] * len(who), [last.index(k) for k in who]])
            now["before"], last = before, who
            fam.append(now)
        fam[0]["after"], fam[1]["after"] = np.array([0, 1, 2, 1, 3]), np.array([0, 1, 2, 0])
        fam[2]["after"], fam[3]["after"] = np.array([0, 1, 2]), np.full(3, -1)
        self.raw = fam
        self.rows = [dict(a=v, centre=list(self.centre), radius_kpc=r) for v, r in zip(a, (110.0, 160.0, 220.0, 240.0))]

    def lived(self, last, rows=None):
        fam = self.mw.lives(self.co.until(self.raw, last), rows or self.rows[:last], self.run.particle)
        return self.sa.turned_on(fam, self.run.particle, 7.0)

    def test_one_clump_through_time(self):
        fam = self.lived(4)
        self.assertEqual(self.co.heaviest(fam), 1)
        self.assertEqual(self.co.line(fam, 3, 1), {0: 1, 1: 1, 2: 1, 3: 1})
        self.assertEqual(self.co.line(fam, 1, 3), {0: 4, 1: 3})         # the one that the halo swallows
        self.assertEqual(self.co.line(fam, 0, 3), {0: 3})
        its = self.co.line(fam, 2, 1)
        self.assertEqual(self.co.into(fam, its).tolist(), [[0], [3]])
        self.assertEqual(self.co.into(fam, its, first=1).tolist(), [[], []])
        self.assertEqual(self.sa.lost(fam).tolist(), [[1], [3]])

    def test_a_run_cut_short(self):
        """As of an earlier epoch nothing is known of what comes later."""
        np = self.np
        cut, whole = self.co.Until(self.run, 2), self.lived(4)
        self.assertEqual((cut.a, self.run.a), ([0.1, 0.5, 0.7], [0.1, 0.5, 0.7, 1.0, 1.1]))
        s = self.sa.Small(cut, self.lived(2), self.rows[:2], reach=500.0)
        self.assertEqual(s.there.tolist(), [True, True, True])          # the heavy one, the one with it, and the one that will be swallowed
        np.testing.assert_allclose(s.peak, [1.8e9, 8e8, 7e8])
        np.testing.assert_allclose(np.sort(s.far), [50.0, 400.0, 430.0], atol=0.2)
        self.assertEqual(s.a_in[np.argmin(s.far)], 0.5)
        np.testing.assert_allclose(s.a_in[s.far > 100.0], 0.7)          # never was inside
        self.assertNotIn("peak", self.raw[0])                           # and the book of the run stays as it was
        self.assertTrue(whole[1]["goes_on"][1])

    def test_after_today(self):
        np = self.np
        s = self.sa.Small(self.run, self.lived(4), self.rows)
        self.assertEqual(s.there.tolist(), [True, True, False])
        np.testing.assert_allclose(s.far, [60.0, 20.0, 8.0], atol=0.2)  # in the lengths of that date, not of today
        np.testing.assert_allclose(s.a_in, [1.0, 1.0, 0.5])
        # the halo moves at 50 km/s and the others stand still, and the universe grows as fast as it does at that date
        np.testing.assert_allclose(s.speed[1], -50.0, atol=0.1)
        np.testing.assert_allclose(s.speed[0], float(self.mw.hubble(self.run.bg, 1.1)) * 1e-3 * s.far, atol=0.05)
        also = self.sa.Small(self.run, self.lived(4), self.rows, gone=np.array([[0, 1], [3, 3]]))
        np.testing.assert_allclose(also.far, [60.0, 20.0, 8.0, 62.0], atol=0.2)

    def test_the_heavy_clump_as_a_halo(self):
        """Its own book: what it swallowed, and what was around it."""
        np, co = self.np, self.co
        rows = [dict(a=self.run.a[t + 1], centre=self.raw[t]["centre"][:, 1].tolist(), radius_kpc=45.0, number=1, speed=[0.0, 0.0, 0.0]) for t in (0, 1)]
        fam = self.lived(2, rows)
        self.assertEqual([q["main"] for q in fam], [1, 1])
        s = self.sa.Small(co.Until(self.run, 2), fam, rows, reach=45.0)
        self.assertEqual(s.there.tolist(), [True, False])
        np.testing.assert_allclose(s.far, [30.0, 5.0], atol=0.2)
        np.testing.assert_allclose(s.speed[1], 0.0, atol=0.01)
        # those of the last date that were with it at the second one: itself and the one that came with it, but not the halo
        core = self.raw[3]["core"]
        self.assertEqual(co.within(self.run.x[1], core, rows[1]["centre"], 45.0, 0.7).tolist(), [False, True, True])
        self.assertEqual(co.within(self.run.x[1], np.full((1, self.mw.CORE), -1), rows[1]["centre"], 45.0, 0.7).tolist(), [False])

    def test_weight_of_a_halo(self):
        """A ball of even density inside which everything is found again."""
        np = self.np
        q = self.co.weigh(self.run, 3, self.centre)
        self.assertEqual(q["a"], 1.0)
        self.assertTrue(q["critical"] <= q["virial"] <= q["mean"] <= 1e10)
        self.assertTrue(0.0 < q["radius_kpc"] < q["virial_kpc"] < 1e3 * q["radius_mean"])
        critical = _module("today_check").density_of(self.run.bg) / (self.run.bg.Omega_b + self.run.bg.Omega_cdm)
        self.assertAlmostEqual(q["critical"] / (4.0 / 3.0 * math.pi * (1e-3 * q["radius_kpc"]) ** 3 * 200.0 * critical), 1.0, delta=1e-6)
        self.assertEqual(q["clean"], math.inf)


class Matter(unittest.TestCase):
    def setUp(self):
        import numpy as np
        self.np, self.co = np, _module("companion")

    def test_how_flat(self):
        np, rng = self.np, np_rng(self.np)
        place = rng.normal(0.0, 1.0, (3, 40)) * np.array([1.0, 1.0, 0.1])[:, None] * 100.0
        far = np.concatenate([place, rng.normal(0.0, 300.0, (3, 50))], axis=1)
        stars = np.concatenate([np.full(40, 7.0), np.full(50, 4.0)])
        q = self.co.flatness(far, stars, np.full(90, 0.1), 40, 20, rng)
        np.testing.assert_allclose(q, _module("satellites").flat(place), rtol=1e-9)
        self.assertLess(q[0], 0.15)
        self.assertGreater(self.co.flatness(far, stars[::-1], np.full(90, 0.1), 40, 20, rng).mean(), 0.3)

    def test_the_galaxy_against_the_matter_around_it(self):
        np, rng = self.np, np_rng(self.np)
        x = rng.normal(0.0, 1.0, (3, 5000))
        x *= rng.uniform(10.0, 120.0, 5000) / np.sqrt((x ** 2).sum(axis=0)) / 1e3 / 0.9
        v = np.zeros((3, 5000))
        out = np.sqrt((x ** 2).sum(axis=0)) * 1e3 * 0.9 > 60.0
        v[0, out] = 30.0
        mean, weight = self.co.swayed((x + 159.99) % _module("today").LENGTH, v, np.full(5000, 2.0), np.full(3, 159.99), np.array([0.0, -10.0, 0.0]), 0.9, np.array([10.0, 60.0, 120.0, 130.0]))
        np.testing.assert_allclose(mean, [[0.0, 30.0, 0.0], [10.0, 10.0, 0.0], [0.0, 0.0, 0.0]], atol=1e-9)
        self.assertAlmostEqual(weight.sum(), 10000.0)


class Compared(unittest.TestCase):
    """What follows from the parts of the record."""

    def setUp(self):
        import numpy as np
        self.np, self.cc = np, _module("companion_check")

    def orbit(self, straight=300.0, near=60.0, when=0.5):
        """A heavy clump that passes on a straight way."""
        v = straight / _module("satellites").GYR
        return dict(rows=[dict(ago=-t, place=[v * (t - when), near, 0.0], speed=[straight, 0.0, 0.0], bound=1e11 * (1.0 if t < 0 else 0.5), own=[1.1e11, 1.3e11, 120.0] if t < -0.4 else None, halo=[1.1e12, 210.0, 1.3e12, 280.0])
                          for t in self.np.arange(-10, 16) / 10.0], crossed=0.4, entry=0.5, peak=1.4e11, peaked=0.9)

    def test_the_passage(self):
        q = self.cc.passage(self.orbit())
        self.assertAlmostEqual(q["when"], 0.5, delta=2e-3)
        self.assertEqual((q["far"], q["speed"], q["inside"]), (60.0, 300.0, True))
        self.assertAlmostEqual(q["today"][0], math.hypot(60.0, 0.5 * 300.0 * 1.0227), delta=0.1)
        self.assertLess(q["today"][1], 0.0)
        self.assertEqual((q["share"], q["bound"], q["own"][1]), (0.1, 5e10, 1.3e11))
        self.assertEqual((len(q["way"]["t"]), q["way"]["t"][0], q["way"]["t"][-1]), (126, -1.0, 1.5))
        self.assertFalse(self.cc.passage(self.orbit(when=1.5))["inside"])

    def test_dates_taken_together(self):
        one = lambda t, n: dict(after=t, number=[n, 2.0 * n], swallowed=[1.0, 1.0], brought=[0.0, 1.0], clumps=[n], clumps_brought=[0], near=dict(number=[n], swallowed=[0.5]), flat=[0.1, n, 0.9], flat_rest=[0.0] * 3,
                                sway=dict(rest=[3.0, 4.0, 0.0], shells=[[1.0, n], [0.0, 0.0], [0.0, 0.0]]))
        q = self.cc.together([one(0.0, 1.0), one(0.1, 2.0), one(0.2, 3.0), one(0.4, 9.0)], 0.1)
        self.assertEqual((q["of"], q["number"], q["brought"], q["clumps"], q["near"]), (3, [3.0, 5.0], [1.0, 2.0], [2.0], [2.5]))
        self.assertEqual((q["flat"], q["sway"], q["sway_shells"]), ([0.1, 2.0, 0.9], 5.0, [1.0, 2.0]))

    def test_satellites_of_the_real_one(self):
        q = self.cc.clouds()
        self.assertEqual(len(q), 9)
        self.assertEqual(q[0]["name"], "SMC")
        self.assertTrue(all(25.0 < v["far"] < 81.0 for v in q))


def np_rng(np):
    return np.random.default_rng(11)


if __name__ == "__main__":
    unittest.main()
