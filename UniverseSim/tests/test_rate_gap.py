"""Tests of the newer absorption and gas temperatures behind the measured
hydrogen rates, and the stored evidence of validation/rate_gap_check.py
(runs/rate_gap_check.json)."""

import json
import math
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "rate_gap_check.json"


def _check():
    try:
        import numpy  # noqa: F401
        import scipy  # noqa: F401
    except ImportError:
        raise unittest.SkipTest("needs numpy and scipy")
    from validation import rate_gap_check
    return rate_gap_check


class Absorption(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = _check()
        import numpy as np
        cls.np = np

    def test_regions_are_those_of_the_paper(self):
        """D'Aloisio et al. 2018, Table 2, average the same regions: 0.16 +- 0.01."""
        g = self.c.group(4.7, 4.9)
        self.assertAlmostEqual(g["transmission"], 0.16, delta=0.01)
        self.assertEqual(sum(self.c.group(*b)["n"] for b in self.c.GROUPS),
                         sum(self.c.GROUPS[0][0] <= z < self.c.GROUPS[-1][1] for z, _ in self.c.BECKER2015))

    def test_line_goes_through_the_means(self):
        a = self.c.absorption_record()
        used = [r for r in a["rows"] if r["fitted"]]
        self.assertEqual(len(used), a["line"]["n"])
        chi2 = sum(((math.exp(-r["tau"]) - math.exp(-self.c.new_tau(r["z"]))) / (r["sigma"] * math.exp(-r["tau"]))) ** 2
                   for r in used)
        self.assertAlmostEqual(chi2, a["line"]["chi2"], places=9)
        self.assertLess(chi2, 9.5)                                 # 4 degrees of freedom, 5%
        # a small step of either number raises chi2
        np, base = self.np, self.c.NEW
        for d in ((1e-3, 0.0), (-1e-3, 0.0), (0.0, 1e-2), (0.0, -1e-2)):
            t = [base["tau_pivot"] * math.exp(d[0]) * ((1 + r["z"]) / 5.75) ** (base["index"] + d[1]) for r in used]
            off = sum(((math.exp(-r["tau"]) - math.exp(-v)) / (r["sigma"] * math.exp(-r["tau"]))) ** 2
                      for r, v in zip(used, t))
            self.assertGreater(off, chi2)
        self.assertTrue((np.linalg.eigvalsh(np.array(base["covariance"])) > 0).all())

    def test_older_set_holds_below_the_change_only(self):
        """The reason to replace Becker et al. 2013 above z = 4.5 and not below."""
        for r in self.c.absorption_record()["rows"]:
            if r["source"] != "Becker et al. 2015":
                continue
            pull = (r["tau"] - r["becker2013"]) / r["sigma"]
            if r["z"] < self.c.Z_NEW:
                self.assertLess(abs(pull), 1.0)
            else:
                self.assertGreater(pull, 2.0)

    def test_only_late_bins_move(self):
        move, cov, share = self.c.absorption_change("new")
        self.assertTrue((move[:5] == 0).all() and (cov[:5] == 0).all())
        self.assertEqual(share.tolist(), [0, 0, 0, 0, 0, 0.25, 1.0])
        self.assertTrue(move[6] < move[5] < 0.0)
        # one bin by hand
        gc = self.c.gc
        by_hand = sum(gc._scale(v, 1) * math.log10(self.c.new_tau(v) / gc._tau2013(v)) for v in gc.BINS[6]) / 3
        self.assertAlmostEqual(move[6], by_hand, places=12)
        with self.assertRaises(ValueError):
            self.c.absorption_change("older")


class Rates(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = _check()
        import numpy as np
        cls.np = np

    def test_no_change_is_the_check_before(self):
        d = [0.02, -0.05, 0.1, 0.0, -0.08, -0.12, -0.17]
        a, b = self.c.rate_pulls()(d), self.c.gc.rate_pulls("desi")(d)
        self.assertTrue(self.np.allclose(a[0], b[0], atol=1e-12))
        self.assertAlmostEqual(a[1], b[1], places=12)

    def test_covariances_are_usable(self):
        for name, o in self.c.SETS.items():
            _, cov, common = self.c.rate_set(**o)
            self.assertTrue(self.np.allclose(cov, cov.T), name)
            self.assertGreater(self.np.linalg.eigvalsh(cov).min(), 1e-5, name)
            self.assertTrue(all((v > 0).all() for v in common.values()), name)

    def test_pulls_find_the_lowest_chi2(self):
        np = self.np
        move, cov, common = self.c.rate_set("new", "measured")
        inv = np.linalg.inv(cov)
        for d in (np.full(7, -0.06), np.full(7, 0.09), np.linspace(-0.2, 0.1, 7)):
            r, s = self.c.rate_pulls("new", "measured")(d)
            got = sum(v * v for v in r) + s * s
            grid = []
            for t in np.linspace(-3, 3, 6001):
                q = d - move - t * common["plus" if t > 0 else "minus"]
                grid.append(float(q @ inv @ q) + t * t)
            self.assertAlmostEqual(got, min(grid), delta=1e-4)

    def test_no_shared_error(self):
        r, s = self.c.rate_pulls("new", shared=0.0)([-0.05] * 7)
        self.assertEqual(s, 0.0)
        self.assertGreater(sum(v * v for v in r), sum(v * v for v in self.c.rate_pulls("new")([-0.05] * 7)[0]))

    def test_gas_of_the_authors_changes_nothing(self):
        """Gas as Becker et al. 2011 have it gives Becker & Bolton's own rates."""
        rows = [(z, T / d ** 0.4, 1.0, 1.4, 0.1) for z, d, T, _ in self.c.gc.BECKER2011]
        self.assertTrue(self.np.allclose(self.c.gas_shift(rows), 0.0, atol=1e-12))

    def test_errors_of_the_gas(self):
        """Errors of each measurement alone against a simple estimate, and all
        together more than any alone."""
        move, cov, shared = self.c.gas_change("measured")
        self.assertTrue((self.np.sqrt(self.np.diag(cov)) < 0.06).all())
        one = self.c.gas_shift([(z, 1.1 * t, e, g, s) for z, t, e, g, s in self.c.GAS["measured"]]) - move
        want = [math.log10(1.1) * self.np.mean([self.c.gc._scale(v, 2) for v in b]) for b in self.c.gc.BINS]
        self.assertTrue(self.np.allclose(one, want, atol=1e-9))
        self.assertGreater(shared[5], 0.05)

    def test_gap(self):
        """Rates equal to a set's give a ratio of 1 and no pulls."""
        first = self.c.gap([1.0] * 7)
        for name, s in first["sets"].items():
            again = self.c.gap(s["measured"])["sets"][name]
            self.assertAlmostEqual(again["mean_ratio"], 1.0, places=12)
            self.assertLess(again["chi2"], 1e-20)

    def test_rates_at_another_depth(self):
        """At their own optical depths the scaled rates are the published ones."""
        gc = self.c.gc
        for (z, lg, _, _), b in zip(self.c.BB13_GAMMA, gc.BINS):
            tau = 10.0 ** (sum(gc._scale(v, 1) * math.log10(gc._tau2013(v)) for v in b) / len(b) / gc._scale(z, 1))
            self.assertAlmostEqual(math.log10(self.c.bb13_rate(z, tau)), lg, places=9)
        self.assertLess(self.c.bb13_rate(4.8, 1.8), self.c.bb13_rate(4.8, 1.6))

    def test_early_rates(self):
        class Flat:
            def __init__(self, f):
                self.f = f

            def rates(self, z):
                return dict(Gamma_HI=1e-12 * self.f * dict(self_c)[z])
        self_c = self.c.EARLY
        self.assertTrue(self.np.allclose(self.c.early_pulls(Flat(1.0)), 0.0, atol=1e-9))
        got = self.c.early_pulls(Flat(10.0 ** -0.15))              # one shared error low
        self.assertAlmostEqual(got[-1], -1.0, delta=0.05)
        self.assertLess(sum(v * v for v in got), 1.0)


class StoredEvidence(unittest.TestCase):
    """What runs/rate_gap_check.json holds and RATE_GAP.md says about it."""

    @classmethod
    def setUpClass(cls):
        cls.r = json.loads(EVIDENCE.read_text(encoding="utf8"))
        cls.before, cls.after = (cls.r["gap"][k]["sets"] for k in ("before", "after"))
        cls.main = cls.r["main"]

    def test_the_fit_is_the_lowest(self):
        f = self.r["fit"]
        self.assertEqual((f["n_data"], f["n_free"]), (91, 10))
        others = [s["chi2_total"] for s in self.r["starts"]] + [q["chi2_total"] for q in self.r["profiles"]["kappa"]["points"]]
        self.assertLessEqual(f["chi2_total"], min(others) + 1e-9)
        self.assertLess(max(s["chi2_total"] for s in self.r["starts"]) - f["chi2_total"], 0.05)
        self.assertLess(f["chi2_total"], json.loads((ROOT / "runs/island_size_check.json").read_text(
            encoding="utf8"))["fit"]["chi2_total"])
        self.assertAlmostEqual(f["chi2_total"], sum(f["chi2"].values()), places=9)

    def test_gap_before_is_the_one_reported(self):
        """ISLAND_SIZES.md: 16% low on average and 32% at z = 4.75."""
        old = self.before["as before"]
        self.assertAlmostEqual(old["mean_ratio"], 0.84, delta=0.005)
        self.assertAlmostEqual(old["model_over_measured"][-1], 0.68, delta=0.005)

    def test_newer_absorption_narrows_the_gap(self):
        a, b, c = self.before["as before"], self.before[self.main], self.after[self.main]
        self.assertTrue(a["mean_ratio"] < b["mean_ratio"] < c["mean_ratio"] < 1.0)
        self.assertTrue(a["model_over_measured"][-1] < b["model_over_measured"][-1])
        # only the last two redshifts change with the data
        for i in range(5):
            self.assertAlmostEqual(a["measured"][i], b["measured"][i], places=12)
        self.assertLess(abs(c["common_shift"]), 1.0)               # within the error that all share

    def test_what_stays_wrong(self):
        """No rate of the model is above the measured one, and the lowest is at z = 4.4."""
        q = self.after[self.main]["model_over_measured"]
        self.assertLess(max(q), 1.0)
        self.assertEqual(min(range(7), key=q.__getitem__), 5)
        self.assertLess(q[5], 0.85)
        # another choice of the gas temperature makes the gap wider
        self.assertLess(self.after["newer absorption, gas of Walther et al. 2019"]["mean_ratio"], 0.8)

    def test_other_simulations(self):
        near = {n: [q["ratio"] for q in rows] for n, rows in self.r["simulations"].items()}
        far = near.pop("Gaikwad et al. 2023")
        self.assertTrue(all(0.75 < q < 1.15 for rows in near.values() for q in rows))
        self.assertTrue(all(0.6 < q < 0.8 for q in far))

    def test_box_still_fits(self):
        """The islands of the fit are those of a box with the new sources."""
        b = self.r["box"]
        self.assertAlmostEqual(b["radius_cmpc"] / b["used"]["radius_cmpc"], 1.0, delta=0.05)
        last = json.loads((ROOT / "runs/island_size_check.json").read_text(encoding="utf8"))
        self.assertEqual(self.r["histories"]["box"], last["histories"]["box"])
        self.assertEqual(len(b["planes"]["planes"]), 4)
        for q in b["planes"]["planes"]:
            self.assertEqual(len(q["rows"]), b["planes"]["cells"])

    def test_resolution(self):
        ends = {q["resolution"]: q["dates"]["0.001"] for q in self.r["numerics"]}
        self.assertLess(max(ends.values()) - min(ends.values()), 0.06)

    def test_limits_on_neutral_gas(self):
        limits = [q for q in self.r["limits"] if q["kind"] != "value"]
        self.assertEqual(len(limits), 4)
        for q in limits:
            off = (q["model"] - q["value"]) / q["sigma"] * {"at most": 1, "at least": -1}[q["kind"]]
            self.assertLess(off, 1.0, (q["source"], q["z"]))

    def test_variants(self):
        mean = {n: f["gap"]["sets"][self.main]["mean_ratio"] for n, f in self.r["variants"].items()}
        for n, f in self.r["variants"].items():
            self.assertEqual(f["at_bound"], [], n)
            self.assertGreater(mean[n], 0.8, n)
        main = self.r["ladder"][self.main]
        self.assertAlmostEqual(main["gap"]["sets"][self.main]["mean_ratio"],
                               self.after[self.main]["mean_ratio"], delta=0.01)
        # the shared error allows the gap, the fit does not ask for it
        exact = self.r["variants"]["no shared error in the rates"]
        self.assertLess(exact["chi2_total"] - main["chi2_total"], 1.0)
        # the gap closes with the rates of other simulations at z = 5, and hydrogen ends sooner
        other = "Bosman et al. 2022's rates at z = 5"
        self.assertAlmostEqual(mean[other], 1.0, delta=0.03)
        self.assertGreater(self.r["variants"][other]["when"]["dates"]["0.001"], main["when"]["dates"]["0.001"] + 0.05)


if __name__ == "__main__":
    unittest.main()
