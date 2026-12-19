"""T15h source audit and T15j rigidity sensitivity, with optional live checks."""
import json
import math
import unittest

from worldsim import moon_creep, moon_laser as laser, moon_love, moon_rigidity as rigidity
from worldsim import moon_soft_layer as layer


class LaserTests(unittest.TestCase):
    def test_long_period_controls(self):
        self.assertEqual(laser.flags([74, .00035, 58, .00045]), (True, True))
        self.assertEqual(laser.flags([75, .000351, 59, .0004]), (True, False))
        self.assertEqual(laser.flags([73, .000349, 59, .0004]), (False, True))
        for value in (-.01, math.nan, math.inf):
            with self.assertRaises(ValueError):
                laser.loss_test(.0001, value)

    def test_annual_libration_sign_and_units(self):
        # Section 6.2, retaining the smaller negative short-period terms.
        self.assertAlmostEqual(laser.annual_mas(.0004, .00064, .00062), 5.102)

    def test_replay_both_interpretations(self):
        data = json.loads(laser.EVIDENCE.read_bytes())
        result = laser.summary(data)
        self.assertEqual(result["scan_total"], 424)
        self.assertEqual(result["changed_scan_indices"], [287])
        self.assertEqual(result["loss_counts_by_limit_multiplier"], {.99: 37, 1.: 38, 1.01: 39})
        self.assertEqual((result["fine_total"], result["fine_direct_pass"]), (39, 38))
        self.assertEqual(result["within_one_quoted_uncertainty"], 12)
        self.assertEqual(result["within_two_quoted_uncertainties"], 36)
        self.assertEqual(laser.flags(data["fine"][31]), (True, False))

    def test_mismatched_source_or_short_table_fails(self):
        data = json.loads(laser.EVIDENCE.read_bytes())
        with self.assertRaises(ValueError):
            laser.summary(dict(data, scan_sha256="changed"))
        with self.assertRaises(ValueError):
            laser.summary(dict(data, fine=data["fine"][:-1]))


class RigidityTests(unittest.TestCase):
    def test_replay_resolution_controls(self):
        data = json.loads(rigidity.EVIDENCE.read_bytes())
        result = rigidity.summary(data)
        for item in result.values():
            self.assertLess(item["max_absolute_change"]["half_step"], 1e-8)
            self.assertLess(item["max_absolute_change"]["half_delta"], 1e-5)
        self.assertGreater(result["inner_core"]["range_by_column"][0][0], -2e-6)
        self.assertLess(result["mantle"]["range_by_column"][0][1], -.9)
        with self.assertRaises(ValueError):
            rigidity.summary(dict(data, rows=data["rows"][:-1]))


@unittest.skipUnless(moon_love.have_table(), "Optional verified VPREMOON table")
class LiveChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.models = moon_creep.base_models(moon_love.read_table(moon_love.table_path()))
        cls.ev = layer.load_evidence()

    def test_borderline_model(self):
        row = layer._rows(self.ev["scan"])[287]
        result = laser.response_row(self.models, row, self.ev["scan_step_m"])
        self.assertEqual(laser.flags(result), (True, False))
        self.assertAlmostEqual(result[1], .000350691, delta=1e-9)

    def test_fixed_geometry_and_liquid_core_guard(self):
        model = layer.soften(self.models["weber2011"], 550e3, 26e9)
        new = rigidity.rescale(model, "inner_core", 1.01)
        self.assertEqual(model["body"].mass, new["body"].mass)
        for old, changed in zip(model["body"].segments, new["body"].segments, strict=True):
            if old.r_out <= 240e3:
                self.assertEqual(old.k_out, changed.k_out)
                self.assertEqual(1.01 * old.mu_out, changed.mu_out)
            else:
                self.assertIs(old, changed)
        liquid = layer.soften(self.models["garcia2011"], 550e3, 32e9)
        with self.assertRaises(ValueError):
            rigidity.rescale(liquid, "inner_core", 1.01)

    def test_finite_difference(self):
        record = json.loads(rigidity.EVIDENCE.read_bytes())["rows"][0]
        f = self.ev["fits"][record["fit_index"]]
        model = layer.soften(self.models[f["model"]], f["top_km"] * 1e3, f["mu_gpa"] * 1e9)
        result = rigidity.slope(model, f["params"], record["zone"], record["days"], .01, 1000)
        for value, expected in zip(result, record["base"], strict=True):
            self.assertAlmostEqual(value, expected, delta=1e-9)


if __name__ == "__main__":
    unittest.main()
