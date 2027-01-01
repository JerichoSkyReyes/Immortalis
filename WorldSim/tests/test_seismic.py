"""Tests for worldsim.seismic (task T21): the Apollo shallow-moonquake record, recurrence, distances
and pseudo-static consequences at lunar gravity."""
import math
import tempfile
import unittest
from pathlib import Path

from worldsim import regolith
from worldsim import seismic as s


class CatalogueTests(unittest.TestCase):
    def test_pds_table_is_verbatim_and_complete(self):
        rows = s.load_catalogue()
        self.assertEqual(len(rows), 28)
        self.assertEqual(sum(1 for r in rows if r["lat"] is None), 1)     # 1974 day 149, no location
        n9 = next(r for r in rows if (r["year"], r["day"]) == s.N9_KEY)
        self.assertEqual((n9["lat"], n9["lon"], n9["nakamura_mag"]), (-84.0, -134.0, 3.2))

    def test_changed_table_is_refused(self):
        raw = s.CATALOGUE_PATH.read_bytes().replace(b"-84,-134", b"-85,-134")
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "t.csv"
            p.write_bytes(raw)
            with self.assertRaises(ValueError):
                s.load_catalogue(p)

    def test_moment_magnitude(self):
        self.assertAlmostEqual(s.moment_magnitude(10 ** 9.05), 0.0, places=12)
        self.assertAlmostEqual(s.moment_magnitude(1.6e15), 4.10, places=2)
        for r in s.load_catalogue():
            self.assertAlmostEqual(round(r["mw"], 1), s.RUIZ_MW[(r["year"], r["day"])], places=9)


class RecurrenceTests(unittest.TestCase):
    def test_b_value_of_exact_exponential_sample(self):
        # Magnitudes spaced as quantiles of an exponential with b = 1, above Mc - dm/2
        b_true, mc, dm, n = 1.0, 3.0, 0.1, 4000
        beta = b_true * math.log(10)
        mags = [mc - dm / 2 - math.log(1 - (i + 0.5) / n) / beta for i in range(n)]
        b, sigma, used = s.b_value(mags, mc, dm)
        self.assertAlmostEqual(b, b_true, delta=0.03)
        self.assertLess(sigma, 0.05)

    def test_rate_density_scales_with_b(self):
        rows = s.load_catalogue()
        r1, r2 = s.rate_density(3.1, rows, b=1.0), s.rate_density(4.1, rows, b=1.0)
        self.assertAlmostEqual(r1 / r2, 10.0, places=9)
        self.assertAlmostEqual(r1 * s.MOON_AREA_KM2 * s.OBSERVATION_YEARS, 14.0, places=9)

    def test_chance_is_poisson(self):
        p = s.chance_within(4.0, 100.0, 50.0, density=1e-6)
        self.assertAlmostEqual(p, 1 - math.exp(-1e-6 * math.pi * 1e4 * 50), places=12)

    def test_distances(self):
        self.assertAlmostEqual(s.surface_distance_km(0, 0, 0, 90), math.pi / 2 * s.R_MOON_M / 1000, places=6)
        self.assertAlmostEqual(s.surface_distance_km(*s.CR1, -90, 0), (90 - 89.4394) * math.pi / 180 * 1737.4, places=6)


class PseudoStaticTests(unittest.TestCase):
    def test_cohesionless_slope_at_friction_angle_is_critical(self):
        for phi in (25.0, 30.0, 40.0):
            self.assertAlmostEqual(s.slope_yield_k(phi, 1.0, cohesion_pa=0.0, friction_deg=phi), 0.0, places=12)
            self.assertGreater(s.slope_yield_k(phi - 5, 1.0, cohesion_pa=0.0, friction_deg=phi), 0.0)
            self.assertLess(s.slope_yield_k(phi + 5, 1.0, cohesion_pa=0.0, friction_deg=phi), 0.0)

    def test_flat_ground_cohesionless_yield_is_tan_phi(self):
        self.assertAlmostEqual(s.slope_yield_k(0.0, 1.0, cohesion_pa=0.0, friction_deg=30.0),
                               math.tan(math.radians(30.0)), places=12)

    def test_factor_of_safety_is_one_at_yield(self):
        beta, z, c, phi = math.radians(25.0), 2.0, 300.0, math.radians(32.0)
        k = s.slope_yield_k(25.0, z, cohesion_pa=300.0, friction_deg=32.0)
        w = regolith.overburden(z)
        resist = c + w * math.cos(beta) * (math.cos(beta) - k * math.sin(beta)) * math.tan(phi)
        drive = w * math.cos(beta) * (math.sin(beta) + k * math.cos(beta))
        self.assertAlmostEqual(resist / drive, 1.0, places=12)

    def test_sliding_threshold(self):
        self.assertAlmostEqual(s.sliding_threshold(0.5), 0.5 * regolith.G_SURFACE, places=12)


class ReportTests(unittest.TestCase):
    def test_report_and_checks(self):
        rep = s.report()
        self.assertEqual(rep["task"], "T21")
        failed = [c["check"] for c in rep["checks"] if not c["ok"]]
        # The only known disagreement is inside the 1992 paper itself (its Eq. 1 vs its text).
        self.assertEqual(failed, [c["check"] for c in rep["checks"] if c["check"].startswith("Oberst-Nakamura")])
        self.assertAlmostEqual(rep["cr1"]["n9_distance_km"], 165.0, delta=0.5)
        # CR1 is beyond the 40 km of strong to moderate shaking that Watters et al. 2024 expect
        self.assertAlmostEqual(rep["cr1"]["de_gerlache_scarp_km"], 58.9, delta=0.1)
        self.assertGreater(rep["cr1"]["de_gerlache_scarp_km"], s.WATTERS_2024["light_shaking_km"])
        self.assertGreater(rep["lunar_gravity"]["ruiz_475yr_pga_over_g"], 0.9)


if __name__ == "__main__":
    unittest.main()
