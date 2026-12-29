"""Tests of the gas temperature behind the measured hydrogen rates, and the
stored evidence of validation/rate_temperature_check.py
(runs/rate_temperature_check.json)."""

import json
import math
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "rate_temperature_check.json"


def _check():
    try:
        import numpy  # noqa: F401
        import scipy  # noqa: F401
    except ImportError:
        raise unittest.SkipTest("needs numpy and scipy")
    from validation import rate_temperature_check
    return rate_temperature_check


def _evidence():
    return json.loads(EVIDENCE.read_text(encoding="utf8"))


class SameGas(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = _check()

    def test_scaling_is_the_one_published(self):
        """D'Aloisio et al. 2018 quote T0^-0.575 exp(0.7 gamma) in their appendix on the global rate."""
        c, gas = self.c, (9000.0, 1.4)
        per_t = (c.log_scaling((gas[0] * 1.01, gas[1])) - c.log_scaling(gas)) / math.log(1.01)
        per_g = (c.log_scaling((gas[0], gas[1] + 0.01)) - c.log_scaling(gas)) / 0.01
        self.assertAlmostEqual(per_t, -0.575, delta=0.005)
        self.assertAlmostEqual(per_g, 0.7, delta=0.1)

    def test_no_change_on_its_own_gas(self):
        for r in self.c.STUDIES["rows"]:
            ref = self.c.davies_gas(7.2, r["z"])
            back = r["on_common"] * math.exp(self.c.log_scaling((r["T0"], r["gamma"])) - self.c.log_scaling(ref))
            self.assertAlmostEqual(back, r["rate"], places=12)
        same = [r for r in self.c.STUDIES["rows"] if r["study"].startswith("Davies")]
        self.assertTrue(all(math.isclose(r["rate"], r["on_common"]) for r in same))

    def test_one_gas_brings_the_studies_together(self):
        for label, s in self.c.STUDIES["spread"].items():
            self.assertLess(s["on_common"]["sd_ln"], 0.6 * s["rate"]["sd_ln"], label)
            self.assertLess(s["on_common"]["largest_over_smallest"], 1.25, label)
        # no study is always the high one: Nyx falls below Gaikwad et al. where Sherwood stays above
        left = {(q["z"], q["high"].split(", ")[1]): q["ratio_on_common"] for q in self.c.STUDIES["pairs"]
                if q["low"] == "Gaikwad et al. 2023"}
        for z in (5.0, 5.1, 5.2):
            self.assertTrue(left[z, "Nyx"] < 1.0 < left[z, "Sherwood"])

    def test_both_find_the_same_neutral_gas(self):
        a, b = self.c.NEUTRAL.values()
        self.assertLess(max(abs(math.log(x / y)) for x, y in zip(a, b)), 0.09)

    def test_two_analyses_of_one_set_of_spectra(self):
        t = self.c.TWO
        self.assertEqual(len(t["rows"]), 11)
        self.assertTrue(0.8 < t["mean_ratio"] < 1.0)
        self.assertLess(t["scatter_ln"], 0.07)


class Response(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = _check()

    def test_five_temperatures_in_one_box(self):
        """BB13's scaling gives Davies et al.'s five rates at z = 5 within 5%."""
        rows = self.c.one_box()[0]["rows"]
        self.assertEqual(len(rows), 5)
        for r in rows:
            self.assertAlmostEqual(r["scaling"] / r["ratio"], 1.0, delta=0.05)
        self.assertGreater(max(r["ratio"] for r in rows) / min(r["ratio"] for r in rows), 1.6)

    def test_density_distribution(self):
        D, w, norm, c0 = self.c.density_distribution(4.0)
        self.assertAlmostEqual(float(w.sum()), 1.0, places=9)
        self.assertAlmostEqual(float((w * D).sum()), 1.0, places=6)
        # their Table 1 at z = 4: 0.711 per factor of ten in density, 0.611
        self.assertAlmostEqual(norm * math.log(10.0) / 0.711, 1.0, delta=0.08)
        self.assertAlmostEqual(c0, 0.611, delta=0.05)

    def test_own_sum(self):
        from immortalis.recombination import Recombination
        from validation import source_fit_check as sf
        base, _ = sf._context(sf.PARAMETER_SET)
        s = self.c.own_sum(base.bg, Recombination(base.bg, helium_fraction=0.2454))
        # recombination alone goes as T^-0.7; the width of the lines gives part of it back
        self.assertAlmostEqual(s["per_ln_T0"], -0.70, delta=0.02)
        self.assertLess(s["per_ln_T0"], s["scaling_per_ln_T0"])
        for k, v in s["scaling"].items():
            self.assertAlmostEqual(s["ratio"][k] / v, 1.0, delta=0.07, msg=k)


class Fit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = _check()
        cls.r = _evidence()
        cls.gas = cls.c.Gas(cls.r["gas"]["family"])

    def test_gas_meets_its_nodes(self):
        for i, z_gas in enumerate(self.c.Z_GAS):
            for j, z in enumerate(self.c.Z_AT):
                if z_gas >= z + self.c.SETTLE:
                    T0, g = self.gas.one(z_gas)[z]
                    self.assertAlmostEqual(T0 / self.r["gas"]["family"][i][j][0], 1.0, places=9)
                    self.assertAlmostEqual(g, self.r["gas"]["family"][i][j][1], places=9)

    def test_later_heat_means_hotter_gas(self):
        for z in (4.37, 5.0, 5.8):
            T = [self.gas.one(v)[z][0] for v in (6.2, 6.8, 7.7, 9.0, 12.0)]
            self.assertTrue(all(a > b for a, b in zip(T, T[1:])))

    def test_patches_of_one_date_are_that_gas(self):
        step = lambda z: 1.0 if z > 7.65 else 0.0
        got, want = self.gas.patches(step)[5.0], self.gas.one(7.65)[5.0]
        self.assertAlmostEqual(got[0] / want[0], 1.0, delta=0.01)
        self.assertAlmostEqual(got[1], want[1], delta=0.01)

    def test_rates_move_with_the_gas(self):
        c = self.c
        cool, warm = self.gas.one(12.0), self.gas.one(6.8)
        self.assertEqual(c.bb13_move(cool)[:4].tolist(), c.bb13_move(warm)[:4].tolist())
        self.assertTrue((c.bb13_move(cool)[5:] > c.bb13_move(warm)[5:] + 0.05).all())
        for name, (zs, _, _) in c.EARLY.items():
            for z in zs:
                self.assertGreater(c.early_rate(name, z, cool[z]), c.early_rate(name, z, warm[z]))
        # Davies et al.'s own five gases give their own rates, with half the factor for tied light
        for k, (t, g, rate) in c.DAVIES.items():
            for i in (0, 5, 11):
                got = 10.0 ** c.davies_rate(c.DAVIES_Z[i], (t[i], g[i]))
                self.assertAlmostEqual(got / rate[i], c.DAVIES_TIED[i] ** 0.5, places=9)

    def test_becker_gas_gives_the_older_rates(self):
        """With the gas that BB13 assumed, nothing but the absorption moves them."""
        c = self.c
        own = {z: (T / d ** 0.4, 1.4) for z, d, T, _ in c.gc.BECKER2011}
        self.assertLess(abs(c.bb13_move(own) - c.rg.rate_set("new")[0]).max(), 1e-12)

    def test_the_fit_is_the_lowest(self):
        r, best = self.r, self.r["fit"]["chi2_total"]
        for v in r["profiles"].values():
            self.assertGreaterEqual(min(q["chi2_total"] for q in v["points"]), best - 1e-9)
        self.assertGreaterEqual(min(f["chi2_total"] for f in r["held"].values()), best - 1e-9)
        self.assertLess(max(s["chi2_total"] for s in r["starts"]) - best, 0.5)
        self.assertEqual(r["fit"]["at_bound"], [])
        self.assertEqual(r["fit"]["n_free"], 11)

    def test_box_still_fits(self):
        b = self.r["box"]
        self.assertAlmostEqual(b["radius_cmpc"] / b["used"]["radius_cmpc"], 1.0, delta=0.05)

    def test_resolution(self):
        ends = {q["resolution"]: q["dates"]["0.001"] for q in self.r["numerics"]}
        self.assertLess(max(ends.values()) - min(ends.values()), 0.06)

    def test_limits_on_neutral_gas(self):
        for q in self.r["limits"]:
            if q["kind"] != "value":
                off = (q["model"] - q["value"]) / q["sigma"] * {"at most": 1, "at least": -1}[q["kind"]]
                self.assertLess(off, 1.0, (q["source"], q["z"]))


if __name__ == "__main__":
    unittest.main()
