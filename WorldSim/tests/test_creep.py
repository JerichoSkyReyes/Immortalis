"""Tests for worldsim.creep and worldsim.moon_creep (task T15d): creep laws and the Moon's tidal lag."""
import cmath
import math
import tempfile
import unittest

from worldsim import creep as C
from worldsim import love as L
from worldsim import moon_creep as MC
from worldsim import moon_love as ML

CHI = C.frequency(C.MONTH_DAYS)
RHO, R, MU = 3300.0, 1.7374e6, 6.5e10


def sphere(law, k_over_mu=1e5):
    k = k_over_mu * MU
    return L.Body([L.Segment(0.0, R, RHO, RHO, k, k, MU, MU, law)])


class LawTests(unittest.TestCase):
    def test_andrade_matches_written_out_form(self):
        # Walterova et al. 2023 Eq. 19b with Delta = 0
        eta, alpha, zeta = 3e21, 0.27, 0.4
        j = 1.0 / C.andrade(eta, alpha, zeta, CHI)(MU)
        x = CHI * eta / MU
        a = math.gamma(1 + alpha) * zeta ** -alpha * x ** -alpha
        self.assertAlmostEqual(j.real * MU, 1.0 + a * math.cos(alpha * math.pi / 2), places=14)
        self.assertAlmostEqual(j.imag * MU, -(a * math.sin(alpha * math.pi / 2) + 1.0 / x), places=14)

    def test_limits(self):
        self.assertAlmostEqual(C.maxwell(1e40, CHI)(MU) / MU, 1.0, places=12)          # no time to flow
        self.assertLess(abs(C.maxwell(1.0, CHI)(MU)) / MU, 1e-15)                        # flows freely
        slow = C.andrade(1e20, 0.3, 1e60, CHI)(MU)                                       # transient creep switched off
        self.assertAlmostEqual(abs(slow / C.maxwell(1e20, CHI)(MU) - 1.0), 0.0, places=12)
        self.assertGreater(C.andrade(1e20, 0.3, 1.0, CHI)(MU).imag, 0.0)                # friction delays the tide
        with self.assertRaises(ValueError):
            C.andrade(1e20, 1.2, 1.0, CHI)

    def test_quality(self):
        eps = 0.02
        q, kq = C.quality(0.025 * cmath.exp(-1j * eps))
        self.assertAlmostEqual(q, 1.0 / math.sin(eps), places=9)
        self.assertAlmostEqual(kq, 0.025 * math.sin(eps), places=15)

    def test_periods(self):
        self.assertAlmostEqual(CHI, 2.639e-6, delta=1e-9)
        self.assertAlmostEqual(C.frequency(C.YEAR_DAYS), 1.991e-7, delta=1e-10)


class SolverTests(unittest.TestCase):
    def test_homogeneous_viscoelastic_sphere(self):
        """Correspondence principle: the solver with a creep law vs the closed form for an
        incompressible sphere; the difference shrinks as mu / K."""
        for law in (C.maxwell(0.05 * MU / CHI, CHI), C.andrade(1e20, 0.3, 1.0, CHI)):
            for n in (2, 3):
                ref = C.homogeneous_k(n, RHO, R, 1.0 / law(MU))
                err = [abs(L.love_numbers(sphere(law, f), n=n)["k"] / ref - 1.0) for f in (1e3, 1e4)]
                self.assertLess(err[1], 1e-6)
                self.assertAlmostEqual(err[0] / err[1], 10.0, delta=0.2)
                self.assertLess(abs(L.love_numbers(sphere(law, 1e5), n=n)["k"] / ref - 1.0), 1e-7)

    def test_stiff_creep_is_elastic(self):
        elastic = L.love_numbers(sphere(None))["k"]
        slow = L.love_numbers(sphere(C.maxwell(1e40, CHI)))["k"]
        self.assertAlmostEqual(abs(slow / elastic - 1.0), 0.0, places=12)
        self.assertEqual(L.love_numbers(sphere(C.maxwell(1e40, CHI)))["k"].imag <= 0.0, True)

    def test_creep_needs_a_solid(self):
        with self.assertRaises(ValueError):
            L.Segment(0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, C.maxwell(1e20, CHI))

    def test_root_finder(self):
        root = MC._illinois(lambda x: x ** 3 - 2.0, 0.0, 2.0, -2.0, 6.0, xtol=1e-14)
        self.assertAlmostEqual(root, 2.0 ** (1.0 / 3.0), places=12)


class MoonTests(unittest.TestCase):
    def test_offline_report_uses_evidence(self):
        with tempfile.TemporaryDirectory() as td:
            out = MC.report(td)
        self.assertTrue(out["computed"].startswith("stored evidence"))
        self.assertTrue(all(c["ok"] for c in out["checks"]), out["checks"])
        self.assertTrue(out["findings"])
        for s in out["scenarios"]:
            self.assertAlmostEqual(s["k2_monthly"], MC.K2_MONTHLY[0], places=6)
            self.assertAlmostEqual(s["Q_monthly"], MC.Q_MONTHLY[0], places=2)

    def test_evidence_cross_checks(self):
        ev = MC.load_evidence()
        tp = ev["tidalpy_check"]
        self.assertLess(tp["max_rel_diff"], 1e-6)
        self.assertLess(tp["creep_law_max_rel_diff"], 1e-12)
        kinds = {f["params"]["kind"] for f in ev["fits"]}
        self.assertEqual(kinds, {"andrade", "basal"})

    def test_cached_table_reproduces_fits(self):
        if not ML.have_table():
            self.skipTest("vpremoon.dat is not in data/nasa/seis (step 3 fetches it)")
        models = MC.base_models(ML.read_table(ML.table_path()))
        fits = MC.load_evidence()["fits"]
        for f in fits:
            k2, q = MC.monthly(models[f["model"]], f["params"])
            self.assertAlmostEqual(k2 / MC.K2_MONTHLY[0], 1.0, places=9)
            self.assertAlmostEqual(q / MC.Q_MONTHLY[0], 1.0, places=7)
        # the viscosity search finds the stored mantle viscosity again
        f = next(x for x in fits if x["params"]["kind"] == "basal")
        p = {k: v for k, v in f["params"].items() if k != "log10_eta_mantle"}
        self.assertAlmostEqual(MC._mantle_eta_for_k2(models["weber2011"], p, MC.K2_MONTHLY[0]),
                               f["params"]["log10_eta_mantle"], places=6)


if __name__ == "__main__":
    unittest.main()
