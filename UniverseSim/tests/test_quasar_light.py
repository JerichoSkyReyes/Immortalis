"""Tests of the check on the missing quasar light
(validation/quasar_light_check.py) and of what it adds to the sources: Shen et
al. 2020's emissivity and a quasar spectrum with a break. The last group reads
the stored evidence (runs/quasar_light_check.json)."""

import json
import math
from pathlib import Path
import unittest

from immortalis.cosmology import Background
from immortalis.ionizing_sources import IonizingSources
from immortalis.uv_background import E_HI, UVBackground

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "quasar_light_check.json"


class Sources(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src = IonizingSources(Background())

    def test_shen_emissivity(self):
        # Eq. 25 by hand at z = 3, in the authors' cosmology
        s = self.src.replace(quasars="shen2020")
        want = 10.0 ** 24.108 * 4.0 ** 5.865 * math.exp(0.731 * 3) / (math.exp(3.055 * 3) + 15.60)
        got = s.epsilon_912(3.0) / s._h_ratio(3.0, (0.3, 0.7, 70.0))
        self.assertAlmostEqual(got / want, 1.0, places=12)
        self.assertLess(s.epsilon_912(3.0), 0.4 * self.src.epsilon_912(3.0))

    def test_break_with_equal_indices_changes_nothing(self):
        b = self.src.replace(quasar_break_ev=25.0, quasar_alpha_high=self.src.quasar_alpha)
        for band in ("H", "He", "all"):
            self.assertAlmostEqual(b.n_dot_quasars(3.0, band) / self.src.n_dot_quasars(3.0, band),
                                   1.0, places=12)

    def test_break_photons_match_a_numerical_integral(self):
        for eb in (25.0, 80.0):
            s = self.src.replace(quasar_alpha=1.4, quasar_break_ev=eb, quasar_alpha_high=2.5)
            rb = eb / 13.598

            def f(r):
                return r ** -1.4 if r < rb else rb ** (2.5 - 1.4) * r ** -2.5
            n, lo, hi = 40000, math.log(4.0), math.log(4e4)
            h = (hi - lo) / n
            total = h * (0.5 * (f(4.0) + f(4e4))
                         + sum(f(math.exp(lo + i * h)) for i in range(1, n)))
            unit = self.src.n_dot_quasars(3.0) * self.src.quasar_alpha      # eps_912 / h
            self.assertAlmostEqual(s.n_dot_quasars(3.0, "He") / unit / total, 1.0, delta=1e-4)
            self.assertAlmostEqual(s.n_dot_quasars(3.0, "H") + s.n_dot_quasars(3.0, "He"),
                                   s.n_dot_quasars(3.0), delta=1e-9 * s.n_dot_quasars(3.0))

    def test_break_needs_both_numbers(self):
        with self.assertRaises(ValueError):
            self.src.replace(quasar_break_ev=25.0)
        with self.assertRaises(ValueError):
            self.src.replace(quasar_alpha_high=2.0)
        with self.assertRaises(ValueError):
            self.src.replace(quasar_break_ev=10.0, quasar_alpha_high=2.0)

    def test_describe_is_unchanged_without_a_break(self):
        self.assertNotIn("quasar_break_ev", self.src.describe())
        b = self.src.replace(quasar_break_ev=25.0, quasar_alpha_high=2.0)
        self.assertEqual(b.describe()["quasar_alpha_high"], 2.0)


class Components(unittest.TestCase):
    @staticmethod
    def background(comp):
        return UVBackground(lambda z: [comp], None, Background(), z_max=1.0, resolution=30)

    def test_equal_indices_are_one_power_law(self):
        one = self.background((3e24, 1.7, 1000.0))
        two = self.background((3e24, 1.7, 1000.0, 25.0, 1.7))
        for k in ("Gamma_HI", "Gamma_HeII"):
            self.assertAlmostEqual(one.rates(0.5)[k] / two.rates(0.5)[k], 1.0, places=9)

    def test_break_keeps_the_photon_number(self):
        u = self.background((3e24, 1.4, 1000.0, 25.0, 2.5))
        grid = sum(v * w for v, w in zip(u._shape(1.4, 1000.0, 25.0, 2.5), u.w["HI"]))
        rb, r = 25.0 / E_HI, 1000.0 / E_HI
        exact = (1.0 - rb ** -1.4) / 1.4 + rb ** 1.1 * (rb ** -2.5 - r ** -2.5) / 2.5
        self.assertAlmostEqual(grid / exact, 1.0, places=9)
        shape = u._shape(1.4, 1000.0, 25.0, 2.5)
        j = u.j_he2                                   # both above the break: index 2.5
        self.assertAlmostEqual(math.log(shape[j] / shape[j + 5]) / math.log(u.E[j + 5] / u.E[j]),
                               2.5, places=9)

    def test_break_outside_the_spectrum_is_refused(self):
        u = self.background((3e24, 1.7, 1000.0))
        for e_break in (10.0, 2000.0):
            with self.assertRaises(ValueError):
                u._shape(1.7, 1000.0, e_break, 2.0)


def _requires_packages():
    try:
        import camb      # noqa: F401
        import scipy     # noqa: F401
    except ImportError:
        return False
    return True


@unittest.skipUnless(_requires_packages(), "needs scipy and camb")
class Data(unittest.TestCase):
    def test_becker_bolton_covariance_matches_table_1(self):
        from validation import quasar_light_check as q
        # the diagonal of their Table 2 is the square of the error in Table 1
        table1 = (0.047, 0.037, 0.036, 0.038, 0.043, 0.052, 0.070)
        for row, sigma in zip(q.BB13_COVARIANCE_100, table1):
            self.assertAlmostEqual(math.sqrt(0.01 * row[0]), sigma, delta=6e-4)

    def test_common_shift_is_the_minimum(self):
        import numpy as np
        from validation import quasar_light_check as q
        pulls, s = q.bb13_pulls([0.0] * 7)
        self.assertEqual((max(map(abs, pulls)), s), (0.0, 0.0))
        for sign in (1.0, -1.0):
            d = [sign * v for v in (0.10, 0.12, 0.09, 0.08, 0.11, 0.07, 0.10)]
            pulls, s = q.bb13_pulls(d)
            self.assertGreater(sign * s, 0.0)
            k = np.array(q.BB13_SYSTEMATIC["plus" if sign > 0 else "minus"])

            def chi2(t):
                r = q._BB13_W @ (np.array(d) - t * k)
                return float(r @ r) + t * t
            self.assertAlmostEqual(chi2(s), sum(v * v for v in pulls) + s * s, places=9)
            self.assertLess(chi2(s), min(chi2(s - 1e-3), chi2(s + 1e-3)))

    def test_flux_ratio_is_iwatas_escape_fraction(self):
        from validation import quasar_light_check as q
        d = q.IWATA2021
        # 30.3% of Lusso et al.'s spectrum is their ratio of 0.182
        self.assertAlmostEqual(q.lyc_ratio(d["escape_fraction"], 1.70), d["ratio"], delta=5e-4)
        self.assertTrue(780.0 < q.IWATA_WAVELENGTH < 900.0)
        self.assertEqual((q.COMPOSITE_INDEX["mean"], q.COMPOSITE_INDEX["sigma"]), (1.62, 0.19))
        self.assertAlmostEqual(q.BREAK_EV, 911.75 / 500.0 * E_HI, places=12)

    def test_own_systematic_error_is_used(self):
        from validation import helium_fit_check as h, quasar_light_check as q

        class Rates:
            def rates(self, z):
                return {"Gamma_HeII": 2.0 * 1.862e-15}
        pull = h.helium_pulls(Rates(), q.GAIKWAD2025)["rates"][1]
        self.assertAlmostEqual(pull, math.log10(2.0) / math.log10(1.0 + 0.829 / 1.862), places=12)


@unittest.skipUnless(EVIDENCE.exists(), "no stored evidence")
class StoredEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.e = json.loads(EVIDENCE.read_text(encoding="utf8"))
        cls.helium = json.loads((ROOT / "runs" / "helium_fit_check.json").read_text(encoding="utf8"))

    def test_best_is_the_lowest_chi2_found(self):
        f = self.e["fit"]
        others = [s["chi2_total"] for s in self.e["starts"].values()]
        others += [pt["chi2_total"] for prof in self.e["profiles"].values()
                   for pt in prof["points"]]
        self.assertLessEqual(f["chi2_total"], min(others) + 1e-9)
        self.assertAlmostEqual(f["chi2_total"], sum(f["chi2"].values()), delta=1e-9)
        self.assertEqual((f["n_data"], f["n_free"]), (38, 6))
        self.assertEqual(f["at_bound"], [])

    def test_measured_quasars_fit_both_forests(self):
        """The result: two more data cost about as much chi2 as two data may."""
        f = self.e["fit"]
        self.assertLess(f["chi2_total"], self.helium["fit"]["chi2_total"] + 2.0)
        self.assertLess(f["chi2"]["escape"] + f["chi2"]["index"], 1.0)

    def test_ranges_hold_the_best_fit(self):
        f = self.e["fit"]
        for name, prof in self.e["profiles"].items():
            iv = prof["interval_68"]
            self.assertLessEqual(iv["lower"]["value"], f["x"][name], name)
            self.assertGreaterEqual(iv["upper"]["value"], f["x"][name], name)
            for pt in prof["points"]:
                self.assertAlmostEqual(pt["x"][name], pt["value"], places=12)

    def test_grid_and_variants_hold_their_parameters(self):
        grid = self.e["counts_and_escape"]
        self.assertEqual(len(grid), 9)
        for g in grid:
            self.assertAlmostEqual(g["quasar_scale"], g["escape_fraction_quasars"], places=12)
            self.assertEqual((g["settings"]["quasars"], g["n_data"]), (g["counts"], 37))
        for name, v in self.e["variants"].items():
            for k, value in v["fixed"].items():
                self.assertAlmostEqual(v["x"][k], value, places=12, msg=name)
            self.assertEqual(v["n_free"] + len(v["fixed"]), 6, name)

    def test_emissivity_table(self):
        for row in self.e["emissivity_912"]:
            self.assertAlmostEqual(row["fit"] / row["kulkarni2019_m18"],
                                   self.e["fit"]["quasar_scale"], places=9)


if __name__ == "__main__":
    unittest.main()
