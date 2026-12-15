"""Tests for worldsim.regolith (task T16, 2026-12-13).

Expected values come from the sources' own text (S-CONNOLLY-CARRIER-2022/2023), from
textbook factors (Vesic 1973), or from closed-form maths, never from the code under test.
"""
import math
import os
import statistics
import unittest

from worldsim import regolith as R

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DB = os.path.join(ROOT, "data", "nasa", "regolith_db.csv")


class TestColumn(unittest.TestCase):
    def test_density_matches_paper_text(self):
        # "1.30 g/cm3 at the surface, 1.52 at 10 cm, 1.83 at 100 cm, approaches 1.92"
        self.assertAlmostEqual(R.density(0.0) / 1000, 1.30, delta=0.005)
        self.assertAlmostEqual(R.density(0.10) / 1000, 1.52, delta=0.005)
        self.assertAlmostEqual(R.density(1.00) / 1000, 1.83, delta=0.005)
        self.assertAlmostEqual(R.density(100.0) / 1000, 1.92, delta=0.002)

    def test_overburden_closed_form_equals_numeric(self):
        for z in (0.01, 0.1, 0.5, 2.0):
            n = 4000
            h = z / n
            num = sum(R.density((k + 0.5) * h) * R.G_SURFACE * h for k in range(n))
            self.assertAlmostEqual(R.overburden(z) / num, 1.0, places=6)

    def test_porosity_and_void_ratio(self):
        n = R.porosity(1.0)
        self.assertAlmostEqual(n, 1 - R.density(1.0) / 3100.0, places=12)
        self.assertAlmostEqual(R.void_ratio(1.0), n / (1 - n), places=12)
        self.assertTrue(0.38 < R.porosity(3.0) < 0.42)       # paper: about 40 to 50 % at depth

    def test_cohesion_table_follows_full_curve(self):
        # points of the full 89-point curve between the ones kept in the table
        full = [(0.33, 0.046), (1.24, 0.188), (3.20, 0.631), (6.71, 1.358), (10.19, 1.819), (22.19, 2.603), (42.22, 3.059), (62.09, 3.245), (78.19, 3.334)]
        for zc, c in full:
            self.assertAlmostEqual(R.cohesion(zc / 100) / 1000, c, delta=0.04)
        self.assertGreater(R.cohesion(0.5) / 1000, 3.0)       # "beyond 3 kPa below 50 cm"

    def test_friction_angle_reaches_about_55(self):
        self.assertTrue(54.0 < R.friction_angle(0.3) < 57.0)
        self.assertTrue(45.0 < R.friction_angle(0.0) < 52.0)
        self.assertEqual(R.friction_angle(2.0), R.friction_angle(0.8))
        self.assertTrue(R.beyond_published_depth(0.81) and not R.beyond_published_depth(0.8))

    def test_profiles(self):
        self.assertEqual(R.cohesion(0.5, "low"), R.LOW_COHESION_PA)
        self.assertEqual(R.friction_angle(0.5, "low"), R.LOW_FRICTION_DEG)
        with self.assertRaises(ValueError):
            R.cohesion(0.1, "medium")


class TestEngineering(unittest.TestCase):
    def test_vesic_factors(self):
        # Vesic (1973) table: phi 30 -> 30.14, 18.40, 22.40; phi 40 -> 75.31, 64.20, 109.41
        for phi, want in ((30, (30.14, 18.40, 22.40)), (40, (75.31, 64.20, 109.41))):
            for got, w in zip(R.bearing_factors(phi), want):
                self.assertAlmostEqual(got, w, delta=0.01 * w)

    def test_bearing_grows_with_width_and_phi(self):
        a = R.bearing_capacity(0.3)[0]
        b = R.bearing_capacity(1.0)[0]
        self.assertGreater(b, a)
        self.assertGreater(R.bearing_capacity(1.0, phi_offset_deg=2)[0], b)
        self.assertGreater(b, R.bearing_capacity(1.0, profile="low")[0] * 50)

    def test_winkler_matches_both_data_sets(self):
        # bootprint: 7000 Pa gives 7.6 mm; Lunokhod cone: k = q (n+1)(n+2) / (2 d^n) with q 33.6 kPa, d 44 mm
        self.assertAlmostEqual(R.sinkage(7000.0) * 1000, 7.6, delta=0.1)
        n = R.WINKLER_N
        k_cone = 33600 * (n + 1) * (n + 2) / (2 * 44 ** n)
        self.assertAlmostEqual(k_cone, R.WINKLER_K_PA_MM_N, delta=1.5)
        self.assertGreater(R.sinkage(7000.0, 5), R.sinkage(7000.0, 50))

    def test_norm_ppf(self):
        for p, z in ((0.5, 0.0), (0.975, 1.959964), (0.05, -1.644854), (0.001, -3.090232)):
            self.assertAlmostEqual(R._norm_ppf(p), z, places=5)

    def test_vertical_cut_is_self_consistent(self):
        h = R.vertical_cut_height()
        c = R.average_over(R.cohesion, 0.0, h)
        phi = R.average_over(R.friction_angle, 0.0, h)
        gam = R.average_over(R.density, 0.0, h) * R.G_SURFACE
        self.assertAlmostEqual(h, 2 * c / gam * math.tan(math.radians(45 + phi / 2)), places=4)


@unittest.skipUnless(os.path.exists(DB), "regolith database not downloaded yet")
class TestLowProfileFromDatabase(unittest.TestCase):
    def test_low_profile_is_the_lower_quartile(self):
        import sys
        sys.path.insert(0, os.path.join(ROOT, "tools"))
        import regolith_validation as V
        coh, phi = V.strength_stats(V.load_db(DB))
        self.assertAlmostEqual(statistics.quantiles(coh, n=4, method="inclusive")[0] * 1000, R.LOW_COHESION_PA, delta=1)
        self.assertAlmostEqual(statistics.quantiles(phi, n=4, method="inclusive")[0], R.LOW_FRICTION_DEG, delta=0.1)


if __name__ == "__main__":
    unittest.main()
