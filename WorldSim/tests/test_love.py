"""Tests for worldsim.love and worldsim.moon_love (task T15b): tidal Love numbers."""
import math
import tempfile
import unittest

from worldsim import love as L
from worldsim import moon_love as M

R, RHO = 1737.1e3, 3340.0


def uniform(mu, k, rho=RHO, radius=R):
    return [(0.0, radius, rho, rho, k, k, mu, mu)]


class AnalyticTests(unittest.TestCase):
    def test_fluid_sphere(self):
        for n, k_exact in ((2, 1.5), (3, 0.75)):
            r = L.love_numbers(uniform(0.0, 1e11), n=n)
            self.assertAlmostEqual(r["k"], k_exact, places=10)
            self.assertAlmostEqual(r["h"], 1.0 + k_exact, places=10)

    def test_kelvin_limit_of_an_incompressible_solid(self):
        for mu in (1e9, 3e10, 7e10):
            exact = L.kelvin(2, RHO, mu, R)
            near = L.love_numbers(uniform(mu, 1e5 * mu))
            self.assertAlmostEqual(near["k"] / exact["k"], 1.0, delta=2e-6)
            self.assertAlmostEqual(near["h"] / exact["h"], 1.0, delta=5e-6)
            # the compressible correction shrinks in proportion to mu / K
            far = L.love_numbers(uniform(mu, 1e3 * mu))
            ratio = (far["k"] / exact["k"] - 1.0) / (near["k"] / exact["k"] - 1.0)
            self.assertAlmostEqual(ratio, 100.0, delta=2.0)

    def test_two_layer_moon_against_tidalpy(self):
        # liquid core 380 km + uniform solid mantle; TidalPy 0.8.1 gave k 0.02343497125697,
        # h 0.04061800349712, l 0.01065331047294 for the same layers (static, compressible)
        kc = 5171.0 * 4100.0 ** 2
        body = [(0.0, 380e3, 5171.0, 5171.0, kc, kc, 0.0, 0.0), (380e3, R, 3340.0, 3340.0, 1.2e11, 1.2e11, 6.7e10, 6.7e10)]
        r = L.love_numbers(body)
        self.assertAlmostEqual(r["k"] / 0.02343497125697, 1.0, delta=1e-8)
        self.assertAlmostEqual(r["h"] / 0.04061800349712, 1.0, delta=1e-8)
        self.assertAlmostEqual(r["l"] / 0.01065331047294, 1.0, delta=1e-8)

    def test_tiny_inner_core_changes_nothing(self):
        kc = 5171.0 * 4100.0 ** 2
        mantle = (380e3, R, 3340.0, 3340.0, 1.2e11, 1.2e11, 6.7e10, 6.7e10)
        liquid = L.love_numbers([(0.0, 380e3, 5171.0, 5171.0, kc, kc, 0.0, 0.0), mantle])
        inner = L.love_numbers([(0.0, 5e3, 5171.0, 5171.0, kc, kc, 3e10, 3e10),
                                (5e3, 380e3, 5171.0, 5171.0, kc, kc, 0.0, 0.0), mantle])
        self.assertAlmostEqual(inner["k"] / liquid["k"], 1.0, delta=1e-7)

    def test_mass_of_linear_density(self):
        b = L.Body([(0.0, 1000.0, 3000.0, 2000.0, 1e11, 1e11, 1e10, 1e10)])
        # rho = 3000 - r: M = 4 pi (3000 R^3 / 3 - R^4 / 4)
        self.assertAlmostEqual(b.mass / (4 * math.pi * (3000.0 * 1e9 / 3 - 1e12 / 4)), 1.0, places=12)

    def test_bad_segments(self):
        with self.assertRaises(ValueError):
            L.Body([(0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0)])          # half liquid
        with self.assertRaises(ValueError):
            L.Body([(0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0), (2.0, 3.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0)])   # gap


class MoonTests(unittest.TestCase):
    def test_reference_radius(self):
        self.assertAlmostEqual(M.k2_at_reference(0.02422, 1737.151e3) / 0.02416, 1.0, delta=5e-4)   # Williams 2014 pair

    def test_offline_report_uses_evidence(self):
        with tempfile.TemporaryDirectory() as td:
            out = M.report(td)
        self.assertTrue(out["computed"].startswith("stored evidence"))
        self.assertTrue(all(c["ok"] for c in out["checks"]), out["checks"])
        for s in out["scenarios"]:
            self.assertTrue(0.02 < s["k2_at_1738km"] < 0.025)

    def test_evidence_cross_check(self):
        ev = M.load_evidence()
        self.assertEqual(ev["file"]["sha256"], M.VPREMOON["sha256"])
        self.assertLess(ev["tidalpy_check"]["max_rel_diff"], 1e-6)
        self.assertEqual(ev["garcia_check"]["max_difference_kg_m3"], 0.0)

    def test_cached_table_reproduces_evidence(self):
        if not M.have_table():
            self.skipTest("vpremoon.dat is not in data/nasa/seis (step 3 fetches it)")
        rows = M.read_table(M.table_path())
        parts = M.table_parts(rows)
        self.assertEqual(parts["core_top_km"], 380.0)
        self.assertEqual(parts["inner_core"], (4.3, 2.3))
        res, _models, _parts = M.scenarios(rows)
        ref = {s["model"]: s for s in M.load_evidence()["scenarios"]}
        for s in res:
            self.assertAlmostEqual(s["k2"], ref[s["model"]]["k2"], places=9)

    def test_launcher_names_the_table_source(self):
        import start
        self.assertEqual(start.download_sources(["seis"]), "SPECFEM3D_GLOBE on GitHub")
        self.assertEqual(start.download_sources(["m80", "grav"]), "NASA")
        self.assertEqual(start.download_sources(["m80", "eph", "grav", "seis"]),
                         "NASA, JPL's kernels via PyPI and SPECFEM3D_GLOBE on GitHub")
        self.assertTrue(M.VPREMOON["url"].startswith("https://raw.githubusercontent.com/SPECFEM/specfem3d_globe/"))


if __name__ == "__main__":
    unittest.main()
