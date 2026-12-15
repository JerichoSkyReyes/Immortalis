"""Tests for worldsim.moon_soft_layer (task T15g): a soft layer with free size, rigidity and viscosity."""
import tempfile
import unittest

from worldsim import creep as C
from worldsim import moon_creep as MC
from worldsim import moon_love as ML
from worldsim import moon_soft_layer as SL

STEP = SL.SCAN_H_MAX


def models():
    return MC.base_models(ML.read_table(ML.table_path()))


class LayerTests(unittest.TestCase):
    def setUp(self):
        if not ML.have_table():
            self.skipTest("vpremoon.dat is not in data/nasa/seis (step 3 fetches it)")
        self.m = models()

    def test_soften_changes_only_the_layer_rigidity(self):
        base = self.m["weber2011"]
        soft = SL.soften(base, 550e3, 25e9)
        self.assertEqual(soft["basal_m"], (330e3, 550e3))
        self.assertAlmostEqual(soft["body"].mass / base["body"].mass, 1.0, places=13)
        for r in (100e3, 300e3, 340e3, 500e3, 549e3, 551e3, 900e3, 1720e3):
            a = next(s for s in base["body"].segments if s.r_in <= r <= s.r_out).at(r)
            b = next(s for s in soft["body"].segments if s.r_in <= r <= s.r_out).at(r)
            self.assertAlmostEqual(a[0], b[0], places=9)                    # density
            self.assertAlmostEqual(a[1], b[1], delta=1e-3)                  # bulk modulus
            want = 25e9 if 330e3 < r < 550e3 else a[2]
            self.assertAlmostEqual(b[2], want, delta=1e-3)
        same = SL.soften(base, 480e3)                                        # rigidity kept: weber2011's own layer
        self.assertAlmostEqual(MC.monthly(same, {"alpha": 0.3, "log10_eta_mantle": 22.0, "log10_eta_basal": 15.5}, STEP)[1],
                               MC.monthly(base, {"alpha": 0.3, "log10_eta_mantle": 22.0, "log10_eta_basal": 15.5}, STEP)[1],
                               places=9)
        with self.assertRaises(ValueError):
            SL.soften(base, 300e3, 25e9)                                     # inside the core

    def test_andrade_time_only_acts_with_the_viscosity(self):
        soft = SL.soften(self.m["weber2011"], 550e3, 25e9)
        p = {"alpha": 0.15, "zeta": 1.0, "log10_eta_mantle": 27.0, "log10_eta_basal": 16.3}
        q = dict(p, zeta=100.0, log10_eta_mantle=25.0)
        for days in (C.MONTH_DAYS, 6 * C.YEAR_DAYS):
            a, _ = MC.response(soft, p, days, h_max=STEP)
            b, _ = MC.response(soft, q, days, h_max=STEP)
            self.assertLess(abs(b / a - 1.0), 1e-6)          # the Maxwell term adds 2e-7 at 6 years
        self.assertAlmostEqual(SL.mantle_q(p) / SL.mantle_q(q), 1.0, places=6)

    def test_lag_peak(self):
        soft = SL.soften(self.m["weber2011"], 550e3, 25e9)
        p = {"alpha": 0.15, "zeta": 1.0, "log10_eta_mantle": 28.39, "log10_eta_basal": 16.28}
        peak = SL.lag_peak(soft, p, STEP)
        self.assertTrue(C.MONTH_DAYS < peak < C.YEAR_DAYS, peak)
        # a softer layer relaxes faster: its peak moves to shorter periods
        self.assertLess(SL.lag_peak(soft, dict(p, log10_eta_basal=15.8), STEP), peak)
        # creep in the mantle alone grows with period and has no peak
        self.assertIsNone(SL.lag_peak(self.m["weber2011"], {"alpha": 0.2, "log10_eta_mantle": 21.0}, STEP))

    def test_stored_fits_reproduce(self):
        ev = SL.load_evidence()
        f = ev["fits"][0]
        soft = SL.soften(self.m[f["model"]], f["top_km"] * 1e3, None if f["mu_gpa"] is None else f["mu_gpa"] * 1e9)
        k2, q = MC.monthly(soft, f["params"])
        self.assertAlmostEqual(k2 / MC.K2_MONTHLY[0], 1.0, places=8)
        self.assertAlmostEqual(q / MC.Q_MONTHLY[0], 1.0, places=6)


class ReportTests(unittest.TestCase):
    def test_live_run_recomputes_one_fit_per_interior(self):
        ev = SL.load_evidence()
        picks = SL.live_picks(ev)
        self.assertEqual([f["model"] for f in picks], list(SL.MODEL_ORDER))
        rows = SL._rows_from_fits(ev)
        for f in picks:
            mine = [r for r in rows if r["model"] == f["model"]]
            best = min(mine, key=SL._closeness)
            self.assertEqual((best["top_km"], best["mu_gpa"], best["alpha"], best["branch"]),
                             (f["top_km"], f["mu_gpa"], f["alpha"], f["params"]["branch"]))

    def test_offline_report_uses_evidence(self):
        with tempfile.TemporaryDirectory() as td:
            out = SL.report(td)
        self.assertTrue(out["computed"].startswith("stored evidence"))
        self.assertTrue(all(c["ok"] for c in out["checks"]), out["checks"])
        self.assertTrue(out["fits"])
        for f in out["fits"]:
            self.assertTrue(f["matches_tidal_set"] and f["meets_bounds"])
            self.assertGreaterEqual(f["Q_3_years"], MC.Q_LOWER_BOUNDS[0][1])
            self.assertGreaterEqual(f["Q_6_years"], MC.Q_LOWER_BOUNDS[1][1])
        self.assertEqual(sum(m["both"] for m in out["per_model"]),
                         sum(SL.passes(r) for r in SL._rows(SL.load_evidence()["scan"])))

    def test_evidence_scan_is_complete(self):
        ev = SL.load_evidence()
        rows = SL._rows(ev["scan"])
        cases = {(r["model"], r["top_km"], r["mu_gpa"], r["alpha"]) for r in rows}
        cases |= {tuple(x[1:]) for x in ev["no_fit"]}
        want = {(name, t, m, a) for _stage, name, spec in SL.STAGES for t in spec["tops_km"] for m in spec["mus_gpa"]
                for a in spec["alphas"]}
        self.assertEqual(cases, want)
        for r in rows:
            self.assertAlmostEqual(r["k2_monthly"], MC.K2_MONTHLY[0], places=6)
            self.assertAlmostEqual(r["Q_monthly"], MC.Q_MONTHLY[0], places=2)


if __name__ == "__main__":
    unittest.main()
