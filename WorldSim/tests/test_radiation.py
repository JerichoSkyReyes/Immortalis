"""Tests for worldsim.radiation (task T20): stored published values, interpolation and cover mass."""
import math
import unittest

from worldsim import radiation as rad
from worldsim import regolith


class TableTests(unittest.TestCase):
    def test_published_points_return_exactly(self):
        for x, y in rad.GCR_EFFECTIVE_MSV_YR:
            self.assertAlmostEqual(rad.gcr_effective_msv_yr(x), y, places=12)
        for x, y in rad.GCR_WHOLE_BODY_MSV_D:
            self.assertAlmostEqual(rad.gcr_whole_body_msv_d(x), y, places=12)
        for x, y in rad.SPE_1972_BFO_MGY_EQ:
            self.assertAlmostEqual(rad.spe_1972_bfo_mgy_eq(x), y, places=9)

    def test_no_extrapolation(self):
        self.assertIsNone(rad.gcr_effective_msv_yr(61.0))
        self.assertIsNone(rad.gcr_whole_body_msv_d(181.0))
        self.assertIsNone(rad.spe_1972_bfo_mgy_eq(20.5))
        self.assertIsNone(rad.spe_1972_bfo_mgy_eq(-0.1))

    def test_spe_interpolation_is_exponential_between_points(self):
        mid = rad.spe_1972_bfo_mgy_eq(7.5)
        self.assertAlmostEqual(mid, math.sqrt(88.0 * 37.0), places=9)
        values = [rad.spe_1972_bfo_mgy_eq(x / 4.0) for x in range(81)]
        self.assertTrue(all(a > b for a, b in zip(values, values[1:])))

    def test_dose_to_thickness_inverse(self):
        for target in (400.0, 250.0, 100.0, 20.0):
            g = rad.g_cm2_for_dose(rad.SPE_1972_BFO_MGY_EQ, target)
            self.assertAlmostEqual(rad.spe_1972_bfo_mgy_eq(g), target, places=6)
        self.assertIsNone(rad.g_cm2_for_dose(rad.SPE_1972_BFO_MGY_EQ, 5.0))

    def test_source_consistency_checks_pass(self):
        for c in rad.checks():
            self.assertTrue(c["ok"], c)


class CoverTests(unittest.TestCase):
    def test_natural_mass_matches_numerical_integral(self):
        for depth in (0.1, 0.5, 1.0, 3.0):
            n = 20000
            h = depth / n
            s = sum(regolith.density((i + 0.5) * h) for i in range(n)) * h  # kg/m2
            self.assertAlmostEqual(rad.natural_g_cm2(depth), s / 10.0, delta=1e-5 * s)

    def test_natural_depth_round_trip(self):
        for g in (1.0, 20.0, 75.0, 150.0, 180.0):
            self.assertAlmostEqual(rad.natural_g_cm2(rad.natural_depth_m(g)), g, places=6)

    def test_placed_layer(self):
        self.assertAlmostEqual(rad.placed_g_cm2(0.5), 75.0)  # NASA 1988: 50 cm = 75 g/cm2 at 1.5 g/cm3
        self.assertAlmostEqual(rad.placed_thickness_m(150.0), 1.0)
        self.assertAlmostEqual(rad.placed_g_cm2(1.0, 1734.0), 173.4)


class StayTests(unittest.TestCase):
    def test_stay_dose_arithmetic(self):
        inside = rad.gcr_whole_body_msv_d(90.0)
        suit = rad.gcr_whole_body_msv_d(0.0)
        dose = rad.stay_dose_msv(100, 90.0, eva_hours_per_day=6.0)
        self.assertAlmostEqual(dose, 100 * (0.75 * inside + 0.25 * suit))
        self.assertAlmostEqual(rad.stay_dose_msv(10, 0.0, spread=rad.GCR_MODEL_SPREAD), 10 * 0.84 * 1.5)
        with self.assertRaises(ValueError):
            rad.stay_dose_msv(10, 200.0)

    def test_report_shape(self):
        data = rad.report()
        self.assertEqual(data["task"], "T20")
        first = data["cover"][0]
        self.assertEqual(first["g_cm2"], 0.0)
        self.assertAlmostEqual(first["days_to_career_limit"], 600.0 / 0.84)
        self.assertLess(data["spe_cover_needed"]["30-day BFO limit"]["aug1972_g_cm2"], 4.0)


if __name__ == "__main__":
    unittest.main()
