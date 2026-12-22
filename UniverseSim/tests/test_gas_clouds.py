"""Tests of the check on thin and thick gas clouds and the hydrogen rates
(validation/gas_cloud_check.py), and of absorbers that evolve in two groups.
The last group reads the stored evidence (runs/gas_cloud_check.json)."""

import json
import math
from pathlib import Path
import random
import unittest

from immortalis.cosmology import Background
from immortalis.uv_background import (E_HI, EVOLUTION_PIVOT, THIN_THICK, UVBackground,
                                      absorber_distribution, cross_section)

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "gas_cloud_check.json"


def _check():
    try:
        import numpy  # noqa: F401
        import scipy  # noqa: F401
    except ImportError:
        raise unittest.SkipTest("needs numpy and scipy")
    from validation import gas_cloud_check
    return gas_cloud_check


class TwoGroups(unittest.TestCase):
    def test_equal_groups_are_one(self):
        one = absorber_distribution(evolution=(0.1, -0.9))
        two = absorber_distribution(evolution=(0.1, -0.9, 0.1, -0.9))
        for z in (0.5, 2.4, 4.5):
            for ln in (12.0, 16.9, 17.5, 18.6, 19.7, 20.5):
                self.assertAlmostEqual(one.log_f(ln, z), two.log_f(ln, z), places=12)

    def test_each_group_has_its_factor(self):
        thin, thick = (0.1, -1.5), (0.2, 0.5)
        a, b = absorber_distribution(), absorber_distribution(evolution=thin + thick)
        for z in (2.4, EVOLUTION_PIVOT, 5.0):
            x = math.log10((1.0 + z) / 4.5)
            want = [d + s * x for d, s in (thin, thick)]
            for ln, w in ((15.0, want[0]), (THIN_THICK[0], want[0]), (THIN_THICK[1], want[1]),
                          (19.0, want[1]), (20.5, want[1]), (17.5, 0.5 * sum(want))):
                self.assertAlmostEqual(b.log_f(ln, z) - a.log_f(ln, z), w, places=10)
        # held below the split at z = 1.56
        self.assertAlmostEqual(b.log_f(15.0, 0.5) - a.log_f(15.0, 0.5),
                               thin[0] + thin[1] * math.log10(2.56 / 4.5), places=10)

    def test_change_over_can_move(self):
        a = absorber_distribution()
        b = absorber_distribution(evolution=(0.0, 0.0, 0.3, 0.0, 18.0, 19.5))
        for ln, w in ((17.9, 0.0), (18.75, 0.15), (19.6, 0.3)):
            self.assertAlmostEqual(b.log_f(ln, 3.0) - a.log_f(ln, 3.0), w, places=10)

    def test_bad_input(self):
        for bad in ((0.1,), (0.1, 0.2, 0.3), (0.1, 0.2, 0.3, 0.4, 18.0, 17.0)):
            with self.assertRaises(ValueError):
                absorber_distribution(evolution=bad)
        with self.assertRaises(ValueError):       # no single factor any more
            absorber_distribution(evolution=(0.0, 0.0, 0.1, 0.0)).log_factor(3.0)

    def test_radiation_agrees_for_equal_groups(self):
        kw = dict(filling=None, background=Background(), z_max=3.0, z_min=2.0, resolution=30)
        src = lambda z: [(3e24, 1.7, 1000.0)]
        one = UVBackground(src, absorber_evolution=(0.1, -0.9), **kw)
        two = UVBackground(src, absorber_evolution=(0.1, -0.9, 0.1, -0.9), **kw)
        # only the quadrature nodes differ
        self.assertAlmostEqual(one.rates(2.0)["Gamma_HI"] / two.rates(2.0)["Gamma_HI"], 1.0, delta=2e-4)
        self.assertEqual(two.summary()["absorber_evolution"], [0.1, -0.9, 0.1, -0.9])


class Clouds(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g = _check()

    def test_lines_of_a_power_law(self):
        # 10^14-10^16 lies in one piece of P19: A N^-1.6 (1+z)^2.85
        d = absorber_distribution()
        want = 10.0 ** 8.497 * 4.0 ** 2.85 * (10.0 ** (-0.6 * 14.0) - 10.0 ** (-0.6 * 16.0)) / 0.6
        self.assertAlmostEqual(self.g.lines(d, 3.0, 14.0, 16.0) / want, 1.0, places=7)

    def test_opacity_matches_the_solver_nodes(self):
        d, s = absorber_distribution(evolution=(0.1, -1.5, 0.1, 0.0)), cross_section("HI", E_HI)
        nodes = sum(-w * math.expm1(-n * s) for w, n in zip(d.nf_nodes(3.0), d.n))
        edges = [11.0, 16.0, 17.0, 18.0, 19.5, 20.3, 21.6]
        got = sum(self.g.opacity(d, 3.0, a, b) for a, b in zip(edges, edges[1:]))
        self.assertAlmostEqual(got / nodes, 1.0, delta=1e-4)

    def test_counted_opacity_matches_their_table(self):
        # Rudie et al. 2013, Table 7: their own sum over 10^15-10^17.2, in
        # 1e-3 per proper Mpc at z = 2.37
        table = (0.123, 0.202, 0.314, 0.471, 0.661, 1.695)
        got, error = self.g.counted_opacity(self.g.RUDIE_F, 15.0, 17.2)
        per_mpc = got * 70.0 / 299792.458 * 3.37 ** 3
        self.assertAlmostEqual(per_mpc / (1e-3 * sum(table)), 1.0, delta=0.05)
        self.assertAlmostEqual(error / got, 0.0005 / 0.0039, delta=0.04)

    def test_counts_match_the_older_table(self):
        gmos = [r for r in self.g.COUNTS if r[4] == "GMOS"]
        self.assertEqual([r[1:4] for r in gmos], [r[2:5] for r in self.g.rs.CRIGHTON2019["rows"]])
        self.assertEqual(sum(r[4] == "SDSS" for r in self.g.COUNTS), 6)

    def test_common_shift_minimizes_chi2(self):
        n, s, _, model = self.g.cloud_pulls(absorber_distribution(evolution=(0.13, -1.2)))

        def chi2(t):
            total = t * t
            for (z, v, a, b, who), m in zip(self.g.COUNTS, model):
                f = 1.0 + 0.15 * t if who == "SDSS" else 1.0
                total += ((m - f * v) / (f * (a if m > f * v else b))) ** 2
            return total
        self.assertAlmostEqual(chi2(s), s * s + sum(v * v for v in n), places=10)
        self.assertLess(chi2(s), min(chi2(s - 0.02), chi2(s + 0.02)))


class Rates(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g = _check()

    def test_scaling_gives_their_table_1(self):
        # gamma = 1.6 instead of 1.4 at the measured temperature
        table = (0.084, 0.086, 0.083, 0.077, 0.071, 0.066, 0.064)
        gas = [(T * d ** -0.6, 1.6) for _, d, T, _ in self.g.BECKER2011]
        for got, want in zip(self.g.temperature_shift(gas), table):
            self.assertAlmostEqual(got, want, delta=0.002)

    def test_scaling_gives_their_text(self):
        # Appendix A: the power of the optical depth goes from -1.46 at z =
        # 1.998 to -1.78 at 4.915, that of the temperature is near -0.55
        first, last = self.g.SCALING[0], self.g.SCALING[-1]
        self.assertAlmostEqual(first[1], -1.46, delta=0.006)
        self.assertAlmostEqual(last[1], -1.78, delta=0.006)
        for row in self.g.SCALING:
            self.assertAlmostEqual(row[2], -0.55, delta=0.03)

    def test_their_own_gas_moves_nothing(self):
        gas = [(T * d ** -0.4, 1.4) for _, d, T, _ in self.g.BECKER2011]
        for v in self.g.temperature_shift(gas):
            self.assertAlmostEqual(v, 0.0, places=12)
        hotter = [(1.1 * T, g) for T, g in gas]
        for v in self.g.temperature_shift(hotter):
            self.assertAlmostEqual(v, -0.55 * math.log10(1.1), delta=0.002)

    def test_covariance_splits_as_published(self):
        """Interpolating Becker et al. 2011's errors gives the temperature row
        of Becker & Bolton's Table 1, and what is left their optical depth row."""
        import numpy as np
        t = np.sqrt(np.diag(self.g.temperature_covariance()))
        for got, want in zip(t, self.g.BB13_PARTS["temperature"]):
            self.assertAlmostEqual(got, want, delta=0.0035)
        rest = self.g.optical_depth_covariance()
        # no negative variance beyond the rounding of their Table 2 (0.002 dex squared)
        self.assertGreater(np.linalg.eigvalsh(rest)[0], -4e-6)
        for i, want in enumerate(self.g.BB13_PARTS["tau"][:6]):
            self.assertAlmostEqual(math.sqrt(rest[i, i]), want, delta=0.0035)

    def test_desi_covariance(self):
        import numpy as np
        c, old = self.g.rate_covariance("desi"), self.g.rate_covariance()
        self.assertGreater(np.linalg.eigvalsh(c)[0], 0.0)
        np.testing.assert_allclose(c, c.T)
        np.testing.assert_allclose(c[5:, 5:], old[5:, 5:])   # no DESI data above z = 4.2
        # z = 3.2: 0.038 dex from the optical depth instead of 0.018
        self.assertAlmostEqual(math.sqrt(c[2, 2] - self.g.temperature_covariance()[2, 2] - 0.020 ** 2),
                               0.038, delta=0.003)

    def test_optical_depth_shift(self):
        got = self.g.optical_depth_shift()
        self.assertEqual(got[5:], [0.0, 0.0])
        # z = 2.8 by hand, with one power for the bin
        F, t = (0.7545, 0.7371, 0.7167, 0.6966), (0.268, 0.292, 0.316, 0.342)
        want = -1.652 * sum(math.log10(b / -math.log(a)) for a, b in zip(F, t)) / 4.0
        self.assertAlmostEqual(got[1], want, delta=3e-4)
        self.assertLess(got[0], 0.0)        # DESI finds more absorption at z = 2.4
        self.assertTrue(all(v > 0.0 for v in got[1:5]))

    def test_published_rates_give_the_older_pulls(self):
        rng = random.Random(4)
        old, new = self.g.ql.bb13_pulls, self.g.rate_pulls()
        for _ in range(20):
            d = [rng.gauss(rng.choice((-0.2, 0.1)), 0.05) for _ in range(7)]
            (a, s), (b, t) = old(d), new(d)
            self.assertAlmostEqual(s, t, places=10)
            for p, q in zip(a, b):
                self.assertAlmostEqual(p, q, places=9)

    def test_a_shifted_model_has_no_pulls(self):
        gas = [0.01, -0.02, 0.03, 0.0, 0.01, 0.02, -0.01]
        d = [a + b for a, b in zip(self.g.optical_depth_shift(), gas)]
        r, s = self.g.rate_pulls("desi", gas)(d)
        self.assertAlmostEqual(sum(v * v for v in r) + s * s, 0.0, places=20)


class ThirdOpticalDepth(unittest.TestCase):
    def test_interpolation_and_verdict(self):
        """At z = 3.0 by hand, and the result the report rests on: Keck's
        optical depths fit DESI's and not the older ones."""
        r = _check().third_optical_depth()
        self.assertEqual((r["n"], len(r["rows"])), (9, 9))
        row = next(v for v in r["rows"] if v["z"] == 3.0)
        self.assertAlmostEqual(row["tau"], -math.log(0.7105), places=12)
        self.assertAlmostEqual(row["turner2024"], math.sqrt(0.342 * 0.373), delta=1e-9)
        self.assertAlmostEqual(row["becker2013"], math.sqrt(math.log(0.6966) * math.log(0.6670)), delta=1e-9)
        self.assertLess(r["chi2"]["turner2024"], 16.92)         # the 5% point for 9
        self.assertGreater(r["chi2"]["becker2013"], 3.0 * r["chi2"]["turner2024"])


class StoredEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.e = json.loads(EVIDENCE.read_text(encoding="utf8"))

    @staticmethod
    def rates(f):
        return f["chi2"]["BeckerBolton2013"] + f["chi2"]["BB13_common_shift"]

    def test_best_is_the_lowest_chi2_found(self):
        f = self.e["fit"]
        others = [s["chi2_total"] for s in self.e["starts"]]
        others += [pt["chi2_total"] for prof in self.e["profiles"].values() for pt in prof["points"]]
        self.assertLessEqual(f["chi2_total"], min(others) + 1e-9)
        self.assertAlmostEqual(f["chi2_total"], sum(f["chi2"].values()), delta=1e-9)
        self.assertEqual((f["n_data"], f["n_free"]), (68, 9))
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

    def test_two_factors_are_needed(self):
        """With either optical depths, and for the absorber data alone, by more
        than two free numbers explain; the thick clouds then grow as counted."""
        ladder, alone = self.e["ladder"], self.e["clouds_alone"]
        for tail in ("", ", DESI optical depths"):
            self.assertGreater(ladder["one factor" + tail]["chi2_total"]
                               - ladder["two factors" + tail]["chi2_total"], 9.0)
        self.assertGreater(alone["one"]["chi2"] - alone["two"]["chi2"], 9.0)
        for name in ("lower", "higher"):        # where the change-over lies does not matter
            self.assertLess(abs(alone[name]["chi2"] - alone["two"]["chi2"]), 1.0)
        c = self.e["models"]["gas clouds"]["clouds"]["crighton_fit"]
        self.assertLess(abs(c["index"] - c["measured_index"]), c["sigma_index"])
        self.assertLess(abs(c["at_z3"] - c["measured_at_z3"]), c["sigma_at_z3"])

    def test_optical_depths_repair_the_rates(self):
        """DESI's optical depths, not the second factor, bring the seven rates
        inside the 5% point (14.07); a common shift remains."""
        ladder = self.e["ladder"]
        self.assertGreater(self.rates(ladder["two factors"]), 14.07)
        self.assertLess(self.rates(self.e["fit"]), 14.07 / 2)
        r = self.e["models"]["gas clouds"]["rates"]
        self.assertAlmostEqual(r["desi"]["chi2"], self.rates(self.e["fit"]), delta=0.5)
        self.assertTrue(all(0.6 < v < 0.9 for v in r["desi"]["model_over_measured"]))

    def test_own_gas_settled(self):
        for name, f in self.e["ladder"].items():
            if "own_gas" in f:
                self.assertLess(f["own_gas"]["last_move"], _check().TOLERANCE, name)

    def test_what_still_fails(self):
        """Kept in the report: thin lines, short paths after z = 5 and helium."""
        m = self.e["models"]["gas clouds"]
        lines = m["clouds"]["lines_14_17"]
        self.assertGreater((lines["measured_index"] - lines["index"]) / lines["sigma_index"], 2.0)
        he = m["gaikwad2025"]["HeII_volume"]
        self.assertLess(he["model"], he["value"] - 2.0 * he["minus"])


if __name__ == "__main__":
    unittest.main()
