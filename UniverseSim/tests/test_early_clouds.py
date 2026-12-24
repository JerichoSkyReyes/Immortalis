"""Tests of the check on middle-sized gas clouds at early times
(validation/early_cloud_check.py). The last group reads the stored evidence
(runs/early_cloud_check.json)."""

import json
import math
from pathlib import Path
import unittest

from immortalis.uv_background import absorber_distribution

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "early_cloud_check.json"


def _check():
    try:
        import numpy  # noqa: F401
        import scipy  # noqa: F401
    except ImportError:
        raise unittest.SkipTest("needs numpy and scipy")
    from validation import early_cloud_check
    return early_cloud_check


class Laws(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = _check()

    def test_same_as_the_engine(self):
        for name in ("puchwein2019", "haardt_madau2012"):
            a = absorber_distribution(name, evolution=((16.0, 0.09, 0.1), (17.0, 0.2, -4.0), (18.0, 0.13, -0.2)))
            b = self.c.distribution("free power law", (0.09, 0.1, 0.13, -0.2, 0.2, -4.0), name)
            self.assertEqual(a.n, b.n)
            for z in (0.7, 2.4, 3.5, 4.9):          # the factors are constant below z = 1.56
                for p, q in zip(a.nf_nodes(z), b.nf_nodes(z), strict=True):
                    self.assertAlmostEqual(p, q, delta=1e-12 * p)
                for n in (12.5, 16.0, 16.3, 17.0, 17.4, 18.0, 18.7, 20.6):
                    self.assertAlmostEqual(a.log_f(n, z), b.log_f(n, z), places=12)
            self.assertAlmostEqual(a.redshift_at_depth(4.5), b.redshift_at_depth(4.5), places=9)
        self.assertIsNone(b.log_f(25.0, 3.0))

    def test_what_stays_constant(self):
        c, x = self.c, (0.0, 0.0, 0.0, 0.0, 0.3)
        zs = (2.0, 3.0, 4.0, 5.0)
        f = {n: [c.distribution(n, x).log_f(17.0, z) for z in zs] for n in c.LAWS if c.LAWS[n][0] == 1}
        plain = [absorber_distribution().log_f(17.0, z) for z in zs]
        for v, p in zip(f["published evolution"], plain):
            self.assertAlmostEqual(v - p, 0.3, places=10)
        for v in f["steady per unit redshift"]:
            self.assertAlmostEqual(v, f["steady per unit redshift"][0], places=10)
        fx = [v - math.log10(c.gc._dx_dz(z)) for v, z in zip(f["steady per absorption distance"], zs)]
        for v in fx:
            self.assertAlmostEqual(v, fx[0], places=10)

    def test_the_laws_contain_each_other(self):
        c, zs = self.c, (2.0, 3.3, 4.4, 5.5)
        head = (0.1, 0.2, 0.1, -0.1)
        for wide, v, narrow, w in (
                ("free power law", (0.3, 0.0), "published evolution", (0.3,)),
                ("free power law", (0.3, -c.published_index()), "steady per unit redshift", (0.3,)),
                ("free curve", (0.3, -2.0, 0.0), "free power law", (0.3, -2.0))):
            a, b = c.distribution(wide, head + v), c.distribution(narrow, head + w)
            for z in zs:
                self.assertAlmostEqual(a.log_f(17.0, z), b.log_f(17.0, z), places=10)
        steps = c.distribution("free at five redshifts", head + (0.5, 0.4, 0.3, 0.2, 0.1))
        for z, d in zip(c.Z_STEPS, (0.5, 0.4, 0.3, 0.2, 0.1)):
            self.assertAlmostEqual(steps.log_factor(z, 17.0), d, places=10)
        self.assertEqual(steps.log_factor(1.8, 17.0), 0.5)       # level outside the five

    def test_index_of_the_published_number(self):
        self.assertAlmostEqual(self.c.published_index(), 2.85, places=6)

    def test_the_data_of_the_small_cloud_check(self):
        """Without the early paths, chi2 is small_cloud_check's for absorbers alone."""
        r = json.loads((ROOT / "runs" / "small_cloud_check.json").read_text(encoding="utf8"))
        r = r["clouds_alone"]["three groups"]
        (_, s), (_, n), (_, t) = ((p["log_n"], (p["dex"], p["slope"])) for p in r["points"])
        got = self.c.pulls(self.c.distribution("free power law", s + t + n), early_paths=False)
        self.assertAlmostEqual(sum(a * a for q in got.values() for a in q), r["chi2"], places=6)

    def test_other_counts(self):
        c = self.c
        d = absorber_distribution(evolution=((16.0, 0.1, 0.0), (17.0, 0.1, -3.0), (18.0, 0.1, 0.0)))
        self.assertEqual(c.gc.cloud_pulls(d), c.gc.cloud_pulls(d, c.gc.COUNTS))
        self.assertEqual(len(c.NEW_COUNT), len(c.gc.COUNTS) - 5)
        self.assertEqual(len(c.gc.cloud_pulls(d, c.NEW_COUNT)[0]), len(c.NEW_COUNT))


class Counting(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = _check()
        import numpy
        cls.np = numpy
        cls.dist = cls.c.distribution("steady per unit redshift", (0.05, -0.26, 0.11, -0.2, 0.24))

    def test_by_hand(self):
        """Clouds of depth 0.7 and 0.6 that lie 2,700 km/s apart, and one of 3."""
        c, np = self.c, self.np
        z, t = np.array([4.40, 4.35, 4.10]), np.array([0.7, 0.6, 3.0])
        self.assertEqual(c.first_single(z, t, 1.0), (4.10, 3.0))
        got = c.first_merged(z, t, 1.0)
        self.assertEqual(got[0], 4.40)
        self.assertAlmostEqual(got[1], 1.3)
        self.assertEqual(c.first_merged(z, t, 2.0), (4.10, 3.0))
        self.assertEqual(c.first_merged(z, t, 1.0, within=1000.0), (4.10, 3.0))
        self.assertIsNone(c.first_single(z, t, 5.0))
        self.assertIsNone(c.first_merged(z, t, 5.0))

    def test_all_light(self):
        """Where two half-opaque clouds together stop the light. Beyond its
        edge a cloud's depth falls as the cube of the wavelength, nearly."""
        c, np = self.c, self.np

        class Clear:
            zg, smooth = np.array([3.5, 5.0]), np.zeros(2)
        z, t = np.array([4.40, 4.35]), np.array([0.7, 0.6])
        at, depth = c.first_all_light(Clear, z, t, 1.0, 4.5, 3.9)
        self.assertTrue(4.345 < at <= 4.35)
        self.assertTrue(1.0 < depth < 1.3)
        self.assertIsNone(c.first_all_light(Clear, z, 0.5 * t, 1.0, 4.5, 3.9))

    def test_numbers_on_simulated_sightlines(self):
        c, np = self.c, self.np
        sight, rng = c.Sightlines(self.dist, 4.0, 4.6), np.random.default_rng(3)
        n, many = 3000, [0, 0]
        for _ in range(n):
            z, t = sight.draw(rng, 4.6, 4.0)
            self.assertTrue(all(np.diff(z) <= 0.0))
            many[0] += int((t > 1.0).sum())
            many[1] += int(((t > 0.5) & (t <= 2.0)).sum())
        for got, want in zip(many, (c.rs.lyman_limit_systems(self.dist, 4.3, 1.0), c.number(self.dist, 4.3))):
            self.assertLess(abs(got / n / 0.6 - want), 4.0 * math.sqrt(got) / n / 0.6 + 0.01 * want)

    def test_a_survey_that_counts_one_by_one(self):
        rate = self.c.survey_rate(self.dist, (4.2, 5.0), (4.6, 4.9), 1.0, 1500, 5)
        want = self.c.rs.lyman_limit_systems(self.dist, 4.5, 1.0)
        self.assertLess(abs(rate["one by one"] / want - 1.0), 0.08)
        self.assertGreater(rate["neighbours merged"], 0.99 * rate["one by one"])
        self.assertGreater(rate["all light"], 1.5 * rate["one by one"])

    def test_songaila_and_cowie_table(self):
        c = self.c
        rows = c.SONGAILA_QUASARS
        self.assertEqual((len(rows), sum(r[1] is not None for r in rows)), (25, 21))
        self.assertTrue(all(r[1] is None or c.SONGAILA_LIMIT < r[1] < r[0] for r in rows))
        used = c.songaila_used()
        self.assertEqual(len(used), 20)
        self.assertEqual(sorted(r[2] for r in used if r[1] and r[2] < 2.0), [1.1, 1.5, 1.9])

    def test_repeatable(self):
        a, b = (self.c.songaila_test(self.dist, 40, 7) for _ in range(2))
        self.assertEqual(a, b)


@unittest.skipUnless(EVIDENCE.exists(), "stored evidence is not there")
class Evidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r = json.loads(EVIDENCE.read_text(encoding="utf8"))

    def test_what_the_laws_say(self):
        chi2 = {n: f["chi2"] for n, f in self.r["laws"].items()}
        self.assertGreater(chi2["published evolution"], chi2["free power law"] + 25.0)
        self.assertLess(chi2["steady per unit redshift"], chi2["free power law"] + 4.0)
        self.assertLess(chi2["free curve"], chi2["steady per unit redshift"] - 4.0)
        for n, f in self.r["laws"].items():
            self.assertAlmostEqual(sum(f["chi2_parts"].values()), f["chi2"], places=6)
            self.assertEqual(f["n"], 51)

    def test_every_variant(self):
        for name, fits in self.r["variants"].items():
            best = fits["free power law"]["chi2"]
            self.assertGreater(fits["published evolution"]["chi2"], best + 4.0, name)
            self.assertLess(fits["steady per unit redshift"]["chi2"], best + 9.0, name)
            # the wider law contains the narrower ones
            self.assertLess(best, min(fits[n]["chi2"] for n in ("published evolution", "steady per unit redshift")) + 1e-3)
            self.assertLess(fits["free curve"]["chi2"], best + 1e-3, name)

    def test_the_five_redshifts(self):
        steps = self.r["steps"]
        self.assertEqual([s["z"] for s in steps], [2.3, 3.1, 3.8, 4.5, 5.1])
        for s in steps:
            lo, hi = (s["half_opaque_68"][k] for k in ("lower", "upper"))
            self.assertTrue(lo < s["half_opaque"] < hi)
        self.assertEqual([s["interval_68"]["lower"]["closed"] for s in steps], [True, True, True, False, False])

    def test_the_quasars_of_2010_cannot_tell(self):
        found = self.r["songaila_found"]
        self.assertEqual((found["quasars"], found["clouds"], found["thin"]), (20, 16, 3))
        lnl = [c["songaila"]["one by one"]["lnL"] for c in self.r["counting"].values()]
        self.assertLess(max(lnl) - min(lnl), 1.0)
        for c in self.r["counting"].values():
            rate = {w: o["per_redshift"] for w, o in c["songaila"].items()}
            self.assertLess(rate["one by one"], found["clouds"] / found["path"])
            self.assertGreater(rate["all light"], found["clouds"] / found["path"])

    def test_the_sources_do_not_depend_on_the_law(self):
        fits = self.r["whole_fit"]
        ref = fits["free power law"]
        for f in fits.values():
            self.assertLess(abs(f["f6"] / ref["f6"] - 1.0), 0.03)
            self.assertLess(abs(f["quasar_scale"] / ref["quasar_scale"] - 1.0), 0.03)
        self.assertLess(fits["steady per unit redshift"]["chi2_total"], ref["chi2_total"] + 4.0)
        self.assertGreater(fits["published evolution"]["chi2_total"], ref["chi2_total"] + 25.0)


if __name__ == "__main__":
    unittest.main()
