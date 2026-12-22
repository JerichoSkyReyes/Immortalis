"""Tests of the check on how the hydrogen rate changes with redshift
(validation/rate_shape_check.py) and of what it adds to the solvers: absorbers
that evolve differently, the path to an optical depth of one and a curved
escape fraction. The last group reads the stored evidence
(runs/rate_shape_check.json)."""

import json
import math
from pathlib import Path
import unittest

from immortalis.cosmology import Background
from immortalis.ionizing_sources import IonizingSources
from immortalis.uv_background import (E_HI, EVOLUTION_PIVOT, UVBackground, _Absorbers,
                                      absorber_distribution, cross_section)

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "rate_shape_check.json"


class Absorbers(unittest.TestCase):
    def test_no_evolution_changes_nothing(self):
        a, b = absorber_distribution(), absorber_distribution(evolution=(0.0, 0.0))
        for z in (0.5, 2.4, 6.0):
            self.assertEqual(a.nf_nodes(z), b.nf_nodes(z))

    def test_evolution_factor(self):
        dex, slope = 0.1, -0.9
        a, b = absorber_distribution(), absorber_distribution(evolution=(dex, slope))
        for z in (1.6, EVOLUTION_PIVOT, 5.0):
            want = 10.0 ** dex * ((1.0 + z) / 4.5) ** slope
            for p, q in zip(a.nf_nodes(z), b.nf_nodes(z)):
                self.assertAlmostEqual(q / p, want, places=10)
        low = 10.0 ** dex * (2.56 / 4.5) ** slope       # held below the split at 1.56
        self.assertAlmostEqual(b.nf_nodes(0.5)[10] / a.nf_nodes(0.5)[10], low, places=10)

    def test_scale_and_constant_evolution_agree(self):
        kw = dict(filling=None, background=Background(), z_max=1.0, resolution=30)
        src = lambda z: [(3e24, 1.7, 1000.0)]
        one = UVBackground(src, absorber_scale=2.0, **kw)
        two = UVBackground(src, absorber_evolution=(math.log10(2.0), 0.0), **kw)
        self.assertAlmostEqual(one.rates(0.5)["Gamma_HI"] / two.rates(0.5)["Gamma_HI"], 1.0,
                               places=9)

    def test_depth_of_thin_absorbers(self):
        # columns so low that 1 - exp(-N sigma) = N sigma: one integral over z is left
        thin = _Absorbers(dict(z_split=(0.1,), lls=(12.0, 12.0),
                               pieces=(((11.0, 12.0, 1.5, 9.0, 2.0),),) * 2))
        column = 1e9 * (10.0 ** 6.0 - 10.0 ** 5.5) / 0.5       # int N f dN, per (1+z)^2
        z9, zq, n = 3.0, 3.6, 2000
        h = (zq - z9) / n
        total = sum((0.5 if i in (0, n) else 1.0) * (1.0 + z9 + i * h) ** 2
                    * cross_section("HI", E_HI * max(1.0, (1.0 + z9 + i * h) / (1.0 + z9)))
                    for i in range(n + 1)) * h
        self.assertAlmostEqual(thin.continuum_depth(zq, z9) / (column * total), 1.0, places=5)

    def test_redshift_at_depth(self):
        a = absorber_distribution()
        z9 = a.redshift_at_depth(4.0)
        self.assertAlmostEqual(a.continuum_depth(4.0, z9), 1.0, places=8)
        self.assertEqual(a.continuum_depth(4.0, 4.0), 0.0)
        self.assertEqual(absorber_distribution(scale=1e-3).redshift_at_depth(2.0), 0.0)
        with self.assertRaises(ValueError):
            a.continuum_depth(3.0, 3.1)

    def test_path_is_longer_than_the_local_one(self):
        u = UVBackground(lambda z: [(3e24, 1.7, 1000.0)], None, Background(), z_max=5.0,
                         resolution=30, z_min=2.9)
        for z, low, high in ((3.0, 1.3, 1.6), (4.5, 1.05, 1.25)):
            ratio = u.path_at_depth_one(z) / u.mean_free_path(z)["912"]
            self.assertTrue(low < ratio < high, (z, ratio))


class Escape(unittest.TestCase):
    def test_curvature(self):
        s = IonizingSources(Background(), escape_fraction=0.1, escape_slope=2.0)
        c = s.replace(escape_curvature=-3.0)
        self.assertEqual(c.escape(6.0), s.escape(6.0))
        x = math.log(4.0 / 7.0)
        self.assertAlmostEqual(c.escape(3.0) / s.escape(3.0), math.exp(-3.0 * x * x), places=12)
        self.assertEqual(s.replace(escape_curvature=50.0).escape(20.0), 1.0)
        self.assertEqual(c.replace(quasar_scale=0.3).escape(3.0), c.escape(3.0))
        self.assertNotIn("escape_curvature", s.describe())
        self.assertEqual(c.describe()["escape_curvature"], -3.0)


def _check():
    try:
        from validation import rate_shape_check
    except ImportError as e:
        raise unittest.SkipTest(f"needs the validation packages ({e})")
    return rate_shape_check


class Measurement(unittest.TestCase):
    """The path as Gao et al. 2025 measure it."""
    @classmethod
    def setUpClass(cls):
        cls.r = _check()

    def test_their_path_has_depth_one(self):
        # integrate their opacity k (nu/nu_912)^-2.75 dr with dr ~ (1+z)^-2.5 dz
        zq, k = 3.976, 200.0
        L = self.r.gao_path(zq, k)
        lo, hi = 2.0, zq
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            n = 400
            h = (zq - mid) / n
            t = k * h * sum((0.5 if i in (0, n) else 1.0) * (1 + mid + i * h) ** -2.5
                            * ((1 + mid + i * h) / (1 + mid)) ** -2.75 for i in range(n + 1))
            lo, hi = (mid, hi) if t > 1.0 else (lo, mid)
        h = (zq - lo) / 400
        want = 299792.458 / 70.0 * h * sum(
            (0.5 if i in (0, 400) else 1.0) / ((1 + lo + i * h)
                                               * math.sqrt(0.3 * (1 + lo + i * h) ** 3 + 0.7))
            for i in range(401))
        self.assertAlmostEqual(L / want, 1.0, delta=1e-4)

    def test_fit_recovers_its_own_model(self):
        zq, k = 3.653, 300.0
        old = self.r.continuum_depths
        try:       # spectra that follow their model exactly, 3% too bright
            self.r.continuum_depths = lambda d, z, w: k * self.r.gao_shape(z, w) - math.log(1.03)
            got = self.r.as_measured(None, zq, 800.0)
        finally:
            self.r.continuum_depths = old
        self.assertAlmostEqual(got / self.r.gao_path(zq, k), 1.0, places=9)

    def test_template_shift_minimizes_chi2(self):
        import numpy as np
        dist = absorber_distribution(evolution=(0.05, -0.5))
        pulls, s, model = self.r.desi_pulls(dist)
        rows = np.array(self.r.GAO2025)

        def chi2(t):
            d = (np.array(model) - rows[:, 2] - t * (rows[:, 4] - rows[:, 2])) / rows[:, 3]
            return float(d @ d + t * t)
        self.assertAlmostEqual(chi2(s), sum(v * v for v in pulls) + s * s, places=8)
        self.assertLess(chi2(s), min(chi2(s - 0.05), chi2(s + 0.05)))

    def test_depths_agree_with_the_solver(self):
        a = absorber_distribution()
        z9 = 850.0 / 912.0 * 4.5 - 1.0
        got = self.r.continuum_depths(a, 3.5, [850.0])[0]
        self.assertAlmostEqual(got / a.continuum_depth(3.5, z9), 1.0, places=6)

    def test_lyman_limit_count(self):
        # one power law: int f dN = A N0^-(beta-1) (1+z)^gamma / (beta-1)
        d = _Absorbers(dict(z_split=(1.0,), lls=(21.0, 21.0),
                            pieces=(((16.0, 21.0, 1.5, 8.0, 1.0),),) * 2))
        n0 = 2.0 / cross_section("HI", E_HI)
        want = 1e8 * 4.0 * (n0 ** -0.5 - 10.0 ** -10.5) / 0.5
        self.assertAlmostEqual(self.r.lyman_limit_systems(d, 3.0) / want, 1.0, places=8)

    def test_gamma_shift(self):
        # gamma = 1.325 at z = 2.4 against the nominal 1.4
        self.assertAlmostEqual(self.r.bb13_gamma_shift(2.4), 0.084 * -0.075 / 0.2, places=12)
        self.assertGreater(self.r.bb13_gamma_shift(4.4), 0.0)


class StoredEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.e = json.loads(EVIDENCE.read_text(encoding="utf8"))

    def test_best_is_the_lowest_chi2_found(self):
        f = self.e["fit"]
        others = [s["chi2_total"] for s in self.e["starts"]]
        others += [pt["chi2_total"] for prof in self.e["profiles"].values() for pt in prof["points"]]
        others += [g["chi2_total"] for g in self.e["counts_and_absorbers"]]
        self.assertLessEqual(f["chi2_total"], min(others) + 1e-9)
        self.assertAlmostEqual(f["chi2_total"], sum(f["chi2"].values()), delta=1e-9)
        self.assertEqual((f["n_data"], f["n_free"]), (55, 7))
        self.assertEqual(f["at_bound"], [])

    def test_starts_agree(self):
        c = [s["chi2_total"] for s in self.e["starts"]]
        self.assertLess(max(c) - min(c), 0.2)

    def test_ranges_hold_the_best_fit(self):
        rs = _check()
        f = self.e["fit"]
        self.assertEqual(tuple(self.e["profiles"]), rs.PROFILED)
        for name, prof in self.e["profiles"].items():
            iv = prof["interval_68"]
            self.assertLessEqual(iv["lower"]["value"], f["x"][name], name)
            self.assertGreaterEqual(iv["upper"]["value"], f["x"][name], name)
            for pt in prof["points"]:
                self.assertAlmostEqual(pt["x"][name], pt["value"], places=12)

    def test_both_changes_are_needed(self):
        """The result: DESI's paths rule out the published absorbers for every
        count, and with fitted absorbers the count without extrapolated faint
        quasars is the best."""
        rs = _check()
        cells = {(g["quasars"], g["absorbers"]): g["chi2_total"] for g in self.e["counts_and_absorbers"]}
        self.assertEqual(len(cells), 6)
        for q in rs.COUNTS:
            self.assertGreater(cells[q, "published"] - cells[q, "fitted"], 50.0, q)
        self.assertEqual(min(cells, key=cells.get), ("kulkarni2019_m21", "fitted"))
        self.assertEqual(self.e["fit"]["settings"]["quasars"], "kulkarni2019_m21")

    def test_shape_improves_but_stays_strained(self):
        now, was = (self.e["models"][k]["becker_bolton"]["chi2"] for k in ("rate shape", "measured quasars"))
        self.assertLess(now, 0.7 * was)
        self.assertGreater(now, 14.07)      # the 5% point for 7 measurements

    def test_variants_hold_their_parameters(self):
        rs = _check()
        for name, v in self.e["variants"].items():
            for k, value in v["fixed"].items():
                self.assertAlmostEqual(v["x"][k], value, places=12, msg=name)
            self.assertEqual(v["n_free"] + len(v["fixed"]), len(rs.NAMES), name)


if __name__ == "__main__":
    unittest.main()
