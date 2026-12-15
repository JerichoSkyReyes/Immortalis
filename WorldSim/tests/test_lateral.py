"""Tests for worldsim.moon_lateral (task T15f): a nearside-farside difference in mantle rigidity and k3."""
import math
import unittest

from worldsim import love as L
from worldsim import moon_creep as MC
from worldsim import moon_lateral as ML
from worldsim import moon_love as MLOVE


def _have_kernels():
    import sys
    sys.path.insert(0, str(ML.ROOT / "tools"))
    try:
        import fetch_maps
        return fetch_maps.have_kernels(str(ML.DATA))
    finally:
        sys.path.pop(0)


class HarmonicTests(unittest.TestCase):
    def test_quadrature_is_exact_for_polynomials(self):
        xs, ws = ML.gauss_legendre(8)
        self.assertAlmostEqual(sum(ws), 2.0, places=14)
        for k in range(16):
            self.assertAlmostEqual(sum(w * x ** k for x, w in zip(xs, ws)), (1 + (-1) ** k) / (k + 1), places=13)

    def test_harmonics_are_orthonormal_and_obey_the_gradient_identities(self):
        c = ML.angular_checks(ML.sphere_grid(*ML.GRID))
        self.assertLess(c["orthonormality"], 1e-10)
        self.assertLess(c["gradient_identities_rel"], 1e-10)

    def test_derivatives_match_finite_differences(self):
        h = 1e-5
        for hm in ((2, 1, "c"), (3, 2, "s"), (3, 3, "c"), (2, 0, "c")):
            t, p = 1.1, 0.7
            y = ML.ylm(hm, t, p)
            yt = (ML.ylm(hm, t + h, p)[0] - ML.ylm(hm, t - h, p)[0]) / (2 * h)
            yp = (ML.ylm(hm, t, p + h)[0] - ML.ylm(hm, t, p - h)[0]) / (2 * h)
            ytt = (ML.ylm(hm, t + h, p)[1] - ML.ylm(hm, t - h, p)[1]) / (2 * h)
            ypp = (ML.ylm(hm, t, p + h)[3] - ML.ylm(hm, t, p - h)[3]) / (2 * h)
            ytp = (ML.ylm(hm, t, p + h)[1] - ML.ylm(hm, t, p - h)[1]) / (2 * h)
            for a, b in ((y[1], yt), (y[3], yp), (y[2], ytt), (y[4], ypp), (y[5], ytp)):
                self.assertAlmostEqual(a, b, delta=1e-7 * max(1.0, abs(a)))

    def test_pattern_is_largest_at_the_sub_earth_point(self):
        self.assertAlmostEqual(ML.y11(math.pi / 2, 0.0), math.sqrt(3 / (4 * math.pi)), places=15)
        self.assertAlmostEqual(ML.y11(math.pi / 2, math.pi), -math.sqrt(3 / (4 * math.pi)), places=15)
        self.assertEqual(ML.nearside_cap(math.pi / 2, 0.1), 1.0)
        self.assertEqual(ML.nearside_cap(math.pi / 2, math.pi), 0.0)

    def test_apparent_k3_is_the_least_squares_slope(self):
        hs = ML.harmonics()
        cov = {(a, b): 0.0 for a in hs for b in hs}
        for h in hs:
            cov[(h, h)] = 4.0 if h[0] == 2 else 1e-4
        b, a = (3, 1, "c"), (2, 1, "c")
        cov[(a, b)] = cov[(b, a)] = 0.01                     # the two forcings move together
        dk = {(x, y): 0.0 for x in hs for y in hs}
        dk[(b, a)] = 2e-5
        out = ML.apparent_k3(0.009, dk, cov)
        self.assertAlmostEqual(out["by_harmonic"]["31c"], 0.009 + 2e-5 * 0.01 / 1e-4, places=15)
        self.assertAlmostEqual(out["by_harmonic"]["30c"], 0.009, places=15)
        self.assertAlmostEqual(out["single"], 0.009 + 2e-5 * 0.01 / 7e-4, places=15)


class SolverTests(unittest.TestCase):
    def setUp(self):
        if not MLOVE.have_table():
            self.skipTest("vpremoon.dat is not in data/nasa/seis (step 3 fetches it)")
        self.models = MC.base_models(MLOVE.read_table(MLOVE.table_path()))

    def test_profile_ends_with_the_love_number_solution(self):
        body = self.models["VPREMOON"]["body"]
        crept = MC.crept(self.models["weber2011"], {"alpha": 0.3, "log10_eta_mantle": 22.0, "log10_eta_basal": 15.5},
                         27.55455)
        for b in (body, crept):
            for n in (2, 3):
                k, rows = L.love_profile(b, n)
                self.assertEqual(k, L.love_numbers(b, n)["k"])
                y = rows[-1][2]
                self.assertEqual(rows[-1][1], b.radius)
                self.assertLess(abs(y[1]) + abs(y[3]), 1e-12 * abs(y[0]) * 1e11)
                self.assertAlmostEqual(abs(y[5] * b.radius / (2 * n + 1)), 1.0, places=9)

    def test_profile_is_continuous_across_layers(self):
        body = self.models["VPREMOON"]["body"]
        _k, rows = L.love_profile(body, 2)
        for (i, r, y), (j, r2, y2) in zip(rows, rows[1:]):
            if i != j and r == r2 and not body.segments[i].liquid and not body.segments[j].liquid:
                for q in (0, 1, 2, 3, 4):                        # y1-y5 continuous; y6 jumps with density
                    self.assertAlmostEqual(y[q], y2[q], delta=1e-9 * max(1e-12, abs(y[q])) + 1e-30)

    def test_uniform_change_matches_the_solver(self):
        base = {"body": self.models["VPREMOON"]["body"], "moho_m": self.models["VPREMOON"]["moho_m"]}
        c = ML.numeric_checks(base, ML.sphere_grid(*ML.GRID))
        self.assertLess(c["uniform_vs_solver_max_rel"], 1e-3)
        self.assertLess(c["uniform_off_diagonal_rel"], 1e-12)
        self.assertLess(c["symmetry_rel"], 1e-12)
        self.assertLess(c["same_degree_coupling_rel"], 1e-12)

    def test_nearside_farside_pattern_selection_rule(self):
        body = self.models["weber2011"]["body"]
        w = ML.mantle_weight(body, self.models["weber2011"]["moho_m"])
        _ks, dk = ML.couplings(body, w, ML.y11, ML.sphere_grid(*ML.GRID))
        top = max(abs(v) for v in dk.values())
        for (b, a), v in dk.items():
            allowed = b[0] != a[0] and b[2] == a[2] and abs(b[1] - a[1]) == 1     # cos(phi) times the two harmonics
            if allowed:
                self.assertGreater(abs(v), 1e-3 * top, (b, a))
            else:
                self.assertLess(abs(v), 1e-12 * top, (b, a))


class EvidenceTests(unittest.TestCase):
    def setUp(self):
        self.ev = ML.load_evidence()

    def test_stored_results_meet_the_published_comparisons(self):
        lo, hi = ML.PARK_MU11[0] - ML.PARK_MU11[1], ML.PARK_MU11[0] + ML.PARK_MU11[1]
        self.assertGreaterEqual(len(self.ev["interiors"]), 4)
        for r in self.ev["interiors"]:
            self.assertLess(r["mu11_for_measured_k3"], 0.0)
            self.assertTrue(lo <= abs(r["mu11_for_measured_k3"]) <= hi, r["interior"])
            self.assertLess(r["k3_layered"], 0.0100)
            self.assertLess(r["chi2_by_order"], 9.5)
        self.assertLess(abs(ML.peak_depth(self.ev["depth_kernel"]) - ML.PARK_PEAK_DEPTH_KM), 100.0)

    def test_offline_report_checks_pass(self):
        rep = ML.report(live=False)
        self.assertTrue(rep["findings"])
        bad = [c["check"] for c in rep["checks"] if not c["ok"]]
        self.assertEqual(bad, [])

    def test_live_run_reproduces_the_evidence(self):
        if not MLOVE.have_table() or not _have_kernels():
            self.skipTest("needs vpremoon.dat and the JPL kernels in data/nasa (step 3 fetches them)")
        rep = ML.report(live=True)
        live = [c for c in rep["checks"] if c["check"] == "This run reproduces the stored evidence"]
        self.assertEqual(len(live), 1)
        self.assertTrue(live[0]["ok"], live[0]["value"])


if __name__ == "__main__":
    unittest.main()
