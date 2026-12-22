"""Tests of the check on small gas clouds (validation/small_cloud_check.py),
and of absorbers that evolve at any number of column densities. The last group
reads the stored evidence (runs/small_cloud_check.json)."""

import json
import math
from pathlib import Path
import unittest

from immortalis.cosmology import Background
from immortalis.uv_background import EVOLUTION_PIVOT, UVBackground, absorber_distribution

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "small_cloud_check.json"


def _check():
    try:
        import numpy  # noqa: F401
        import scipy  # noqa: F401
    except ImportError:
        raise unittest.SkipTest("needs numpy and scipy")
    from validation import small_cloud_check
    return small_cloud_check


class Points(unittest.TestCase):
    def test_factor_at_and_between_the_points(self):
        points = ((16.0, 0.1, 0.5), (17.0, 0.4, -4.0), (18.0, 0.2, 0.0))
        a, b = absorber_distribution(), absorber_distribution(evolution=points)
        for z in (2.4, EVOLUTION_PIVOT, 5.0):
            x = math.log10((1.0 + z) / 4.5)
            s, n, t = (d + e * x for _, d, e in points)
            for ln, want in ((12.0, s), (16.0, s), (16.25, 0.75 * s + 0.25 * n), (17.0, n),
                             (17.5, 0.5 * (n + t)), (18.0, t), (18.7, t), (20.5, t)):
                self.assertAlmostEqual(b.log_f(ln, z) - a.log_f(ln, z), want, places=10)

    def test_points_and_numbers_are_the_same(self):
        """The two older forms give bit for bit what the points give."""
        for numbers, points in (((0.1, -0.9), ((17.0, 0.1, -0.9),)),
                                ((0.1, -1.6, 0.2, 0.3), ((17.0, 0.1, -1.6), (18.0, 0.2, 0.3))),
                                ((0.1, -1.6, 0.2, 0.3, 16.5, 19.0), ((16.5, 0.1, -1.6), (19.0, 0.2, 0.3)))):
            a, b = absorber_distribution(evolution=numbers), absorber_distribution(evolution=points)
            self.assertEqual(a.log_n, b.log_n)
            for z in (0.7, 2.4, 4.8):
                self.assertEqual(a.nf_nodes(z), b.nf_nodes(z))

    def test_bad_points(self):
        for bad in (((16.0, 0.1),), ((17.0, 0.1, 0.0), (16.0, 0.1, 0.0)),
                    ((17.0, 0.1, 0.0), (17.0, 0.1, 0.0)), ()):
            with self.assertRaises(ValueError):
                absorber_distribution(evolution=bad)

    def test_the_solver_takes_points(self):
        kw = dict(filling=None, background=Background(), z_max=3.0, z_min=2.0, resolution=30)
        src = lambda z: [(3e24, 1.7, 1000.0)]
        points = ((16.0, 0.0, 0.0), (17.0, 0.5, 0.0), (18.0, 0.0, 0.0))
        a, b = UVBackground(src, **kw), UVBackground(src, absorber_evolution=points, **kw)
        self.assertLess(b.rates(2.0)["Gamma_HI"], 0.95 * a.rates(2.0)["Gamma_HI"])
        self.assertEqual(json.loads(json.dumps(b.summary()["absorber_evolution"])),
                         [list(p) for p in points])


class Lines(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = _check()

    def test_bins_join(self):
        for rows, lo, hi in ((self.c.RUDIE_LINES, 14.08, 17.20), (self.c.KIM_LINES, 15.06, 18.00)):
            self.assertEqual((rows[0][0], rows[-1][1]), (lo, hi))
            for a, b in zip(rows, rows[1:]):
                self.assertEqual(a[1], b[0])
                self.assertGreater(a[2], b[2])

    def test_a_pull_by_hand(self):
        """The bin 10^14.50-10^14.73 lies in one power law of P19, f(N, z) =
        A N^-1.6 (1+z)^2.85, and the absorption distance per redshift is
        (1+z)^2 / E(z)."""
        z, om = 2.37, self.c.gc.REF_COSMOLOGY["omega_m"]
        a, b = 10.0 ** 14.50, 10.0 ** 14.73
        n = 10.0 ** 8.497 * (1.0 + z) ** 2.85 * (a ** -0.6 - b ** -0.6) / 0.6
        dx = (1.0 + z) ** 2 / math.sqrt(om * (1.0 + z) ** 3 + 1.0 - om)
        m = math.log10(n / (b - a) / dx)
        pulls = self.c.line_pulls(absorber_distribution())["lines_Rudie2013"]
        self.assertLess(m, -13.74)                       # so the lower error counts
        self.assertAlmostEqual(pulls[2], (m + 13.74) / 0.04, places=5)

    def test_extra_error(self):
        d = absorber_distribution()
        tight, loose = self.c.line_pulls(d), self.c.line_pulls(d, 0.07)
        for k in tight:
            for a, b in zip(tight[k], loose[k]):
                self.assertLess(abs(b), abs(a))
        want = tight["lines_Kim2021"][0] * math.hypot(0.03, 0.04) / math.sqrt(0.0025 + 0.0049)
        self.assertAlmostEqual(loose["lines_Kim2021"][0], want, places=10)

    def test_clouds_from_parameters(self):
        c = self.c
        x = [0.0] * len(c.NAMES)
        for n, v in (("absorber_dex", 1.0), ("absorber_slope", 2.0), ("near_dex", 3.0),
                     ("near_slope", 4.0), ("thick_dex", 5.0), ("thick_slope", 6.0)):
            x[c.NAMES.index(n)] = v
        self.assertEqual(c.clouds(x), ((16.0, 1.0, 2.0), (17.0, 3.0, 4.0), (18.0, 5.0, 6.0)))
        self.assertEqual(c.clouds(x, (17.0, 18.0)), ((17.0, 1.0, 2.0), (18.0, 5.0, 6.0)))
        with self.assertRaises(ValueError):
            c.clouds(x, (17.0,))

    def test_two_groups_give_the_last_fit(self):
        """Without the lines, and with two groups at the best fit of
        gas_cloud_check, every pull is the one stored there."""
        c = self.c
        r = json.loads((ROOT / "runs" / "gas_cloud_check.json").read_text(encoding="utf8"))
        base, p = c.sf._context(r["parameter_set"])
        x = c.gc.xs(r["fit"]) + (0.0, 0.0)
        got = c.residuals(base, r["helium_mass_fraction"], p, x, at=(17.0, 18.0), lines=False,
                          **r["fit"]["settings"])
        want = dict(r["fit"]["pulls"])
        del want["thin_opacity"]
        self.assertEqual(sorted(got), sorted(want))
        for k, v in want.items():
            for a, b in zip(got[k], v, strict=True):
                self.assertAlmostEqual(a, b, delta=1e-6)


class MeanAbsorption(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = _check()

    def test_weak_line(self):
        """W/lambda = pi r_e f lambda N for a line that absorbs little, at any
        width; the oscillator strength 2^13/3^9 is 0.4162."""
        want = math.pi * 2.8179403e-15 * 0.41620 * 1.21567e-7 * 1e4 * 10.0 ** 10.5
        for b in (15.0, 24.0, 40.0):
            self.assertAlmostEqual(self.c._alpha_width(10.5, b) / want, 1.0, delta=2e-3)

    def test_saturated_line(self):
        # curve of growth: 2 b/c sqrt(ln tau0) with a small correction
        tau0 = 7.58e-13 * 1e15 / 24.0 * 1.0
        want = 2.0 * 24.0 / 299792.458 * math.sqrt(math.log(tau0))
        self.assertAlmostEqual(self.c._alpha_width(15.0, 24.0) / want, 1.0, delta=0.1)

    def test_linear_in_the_number_of_clouds(self):
        a = self.c.mean_absorption(absorber_distribution(), 3.0, 24.0)
        b = self.c.mean_absorption(absorber_distribution(evolution=(math.log10(2.0), 0.0)), 3.0, 24.0)
        self.assertAlmostEqual(b / a, 2.0, places=10)


class StoredEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.e = json.loads(EVIDENCE.read_text(encoding="utf8"))
        cls.sizes = cls.e["models"]["small clouds"]["sizes"]

    def test_best_is_the_lowest_chi2_found(self):
        f = self.e["fit"]
        others = [s["chi2_total"] for s in self.e["starts"]]
        others += [pt["chi2_total"] for prof in self.e["profiles"].values() for pt in prof["points"]]
        self.assertLessEqual(f["chi2_total"], min(others) + 1e-9)
        self.assertAlmostEqual(f["chi2_total"], sum(f["chi2"].values()), delta=1e-9)
        self.assertEqual((f["n_data"], f["n_free"]), (86, 11))
        self.assertEqual(f["at_bound"], [])

    def test_starts_agree(self):
        c = [s["chi2_total"] for s in self.e["starts"]]
        self.assertLess(max(c) - min(c), 0.5)

    def test_ranges_hold_the_best_fit(self):
        f = self.e["fit"]
        self.assertEqual(tuple(self.e["profiles"]), _check().PROFILED)
        for name, prof in self.e["profiles"].items():
            iv = prof["interval_68"]
            self.assertLessEqual(iv["lower"]["value"], f["x"][name], name)
            self.assertGreaterEqual(iv["upper"]["value"], f["x"][name], name)
            for pt in prof["points"]:
                self.assertAlmostEqual(pt["x"][name], pt["value"], places=12)

    def test_a_third_group_is_needed(self):
        """By far more than two free numbers explain, with and without the
        light, and also when every count gets 0.07 dex more error."""
        ladder, alone = self.e["ladder"], self.e["clouds_alone"]
        self.assertGreater(ladder["two groups"]["chi2_total"] - self.e["fit"]["chi2_total"], 25.0)
        for tail in ("", ", 0.07 dex more error"):
            self.assertGreater(alone["two groups" + tail]["chi2"] - alone["three groups" + tail]["chi2"], 25.0)
        self.assertLess(alone["three groups"]["chi2"] - alone["four groups"]["chi2"], 10.0)

    def test_counts_that_were_not_fitted(self):
        half = self.sizes["half_opaque"]
        self.assertLess(abs(half["pull"]), 1.0)
        for name in ("published_absorbers", "previous_absorbers"):
            self.assertLess(self.e[name]["half_opaque"]["model"], 0.6 * half["model"])
        share = self.sizes["mean_absorption"]["models"]["24"]
        self.assertTrue(0.8 < share["lowest_ratio"] < share["highest_ratio"] < 1.2)

    def test_previous_fit_is_the_one_of_gas_cloud_check(self):
        """Before the refit only the lines and what replaced them differ."""
        old = json.loads((ROOT / "runs" / "gas_cloud_check.json").read_text(encoding="utf8"))["fit"]["chi2"]
        new = self.e["previous_fit"]["chi2"]
        for k in set(old) & set(new):
            self.assertTrue(math.isclose(old[k], new[k], rel_tol=1e-6, abs_tol=1e-9), k)
        self.assertEqual(set(old) - set(new), {"thin_opacity"})
        self.assertEqual({k for k in new if k not in old}, {"lines_Rudie2013", "lines_Kim2013", "lines_Kim2021"})

    def test_what_still_fails(self):
        """Kept in the report: thick clouds counted in 2010 and helium."""
        rows = [r for r in self.sizes["songaila2010"]["rows"] if r["z"] > 4.0]
        self.assertTrue(all(r["model"] < r["value"] for r in rows))
        he = self.e["models"]["small clouds"]["gaikwad2025"]["HeII_volume"]
        self.assertLess(he["model"], he["value"] - 2.0 * he["minus"])


if __name__ == "__main__":
    unittest.main()
