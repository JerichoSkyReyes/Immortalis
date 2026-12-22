"""Tests of the fit to both forests (validation/helium_fit_check.py) and the
two background options it uses: He II islands and an early stop of the march.
The last group reads the stored evidence (runs/helium_fit_check.json)."""

import json
import math
from pathlib import Path
import unittest

from immortalis.cosmology import Background
from immortalis.uv_background import UVBackground

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "helium_fit_check.json"


def _filling(z):
    """Hydrogen ionized below z = 6, helium doubly ionized from 5 to 3."""
    return min(1.0, max(0.0, 8.0 - z)), min(1.0, max(0.0, 0.5 * (5.0 - z)))


def _background(**kw):
    kw.setdefault("z_max", 7.0)
    kw.setdefault("resolution", 30)
    return UVBackground(lambda z: [(3e24, 1.7, 1000.0)], _filling, Background(), **kw)


class HeliumIslands(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fog = _background()
        cls.big = _background(helium_island_radius_cmpc=10.0)

    def test_tiny_islands_are_the_fog(self):
        tiny = _background(helium_island_radius_cmpc=1e-7)
        for z in (3.5, 4.5):
            self.assertAlmostEqual(
                tiny.rates(z)["Gamma_HeII"] / self.fog.rates(z)["Gamma_HeII"], 1.0, delta=1e-4)

    def test_islands_raise_the_helium_rate_before_overlap_only(self):
        z = 3.5
        self.assertGreater(self.big.mean_free_path(z)["228"], 5 * self.fog.mean_free_path(z)["228"])
        self.assertGreater(self.big.rates(z)["Gamma_HeII"], 2 * self.fog.rates(z)["Gamma_HeII"])
        # hydrogen barely notices: He II does not absorb below 54.4 eV
        self.assertAlmostEqual(self.big.rates(z)["Gamma_HI"] / self.fog.rates(z)["Gamma_HI"], 1.0,
                               delta=0.05)
        self.assertAlmostEqual(self.big.mean_free_path(2.0)["228"]
                               / self.fog.mean_free_path(2.0)["228"], 1.0, delta=0.05)

    def test_bounds_and_summary(self):
        self.assertEqual(self.big.summary()["helium_island_radius_cmpc"], 10.0)
        self.assertNotIn("helium_island_radius_cmpc", self.fog.summary())
        with self.assertRaises(ValueError):
            _background(helium_island_radius_cmpc=0.0)


class EarlyStop(unittest.TestCase):
    def test_nodes_above_z_min_do_not_change(self):
        full, part = _background(), _background(z_min=2.35)
        for z in (2.35, 2.4, 3.1, 5.0):
            self.assertEqual(full.rates(z), part.rates(z))
            self.assertEqual(full.mean_free_path(z), part.mean_free_path(z))
        with self.assertRaises(ValueError):
            part.rates(2.3)
        with self.assertRaises(ValueError):
            part.uvb_table()
        with self.assertRaises(ValueError):
            _background(z_min=8.0)


class _Rates:
    """A background whose He II rate is `factor` times the measured one."""

    def __init__(self, data, factor):
        rows = [(r[0], r[1], r[2]) for r in data["rates"]] + list(data["limits"])
        self.table = {0.5 * (a + b): 1e-15 * factor * g for a, b, g in rows}

    def rates(self, z):
        return dict(Gamma_HeII=self.table[z])


def _requires_packages():
    try:
        import camb      # noqa: F401
        import scipy     # noqa: F401
    except ImportError:
        return False
    return True


@unittest.skipUnless(_requires_packages(), "needs scipy and camb")
class HeliumPulls(unittest.TestCase):
    def pulls(self, factor, **kw):
        from validation.helium_fit_check import WORSECK2019, helium_pulls
        return helium_pulls(_Rates(WORSECK2019, factor), **kw)

    def test_exact_model(self):
        from validation.helium_fit_check import LIMIT_SIGMA
        r = self.pulls(1.0)
        self.assertEqual(len(r["rates"]), 6)
        for v in r["rates"]:
            self.assertAlmostEqual(v, 0.0, places=12)
        for v in r["limits"]:
            self.assertAlmostEqual(v, LIMIT_SIGMA, places=12)
        # 84% of a half-Gaussian lies below the limit
        self.assertAlmostEqual(math.erf(LIMIT_SIGMA / math.sqrt(2.0)), 0.84, delta=1e-3)

    def test_errors_follow_the_side(self):
        # 3.02 +0.29 -0.20 with +0.1 / -0.2 dex, model 0.1 dex above and below
        up, down = (self.pulls(10.0 ** s)["rates"][3] for s in (0.1, -0.1))
        self.assertAlmostEqual(up, 0.1 / math.hypot(math.log10(1 + 0.29 / 3.02), 0.1), places=12)
        self.assertAlmostEqual(down, -0.1 / math.hypot(math.log10(1 - 0.20 / 3.02), 0.2), places=12)

    def test_common_shift_minimizes_chi2(self):
        r = self.pulls(1.3, common_shift=True)
        chi2 = sum(v * v for v in r["rates"] + r["shift"])
        self.assertLess(chi2, sum(v * v for v in self.pulls(1.3)["rates"]) + 1.0)
        s = r["shift"][0] * 0.1
        self.assertTrue(0.0 < s < math.log10(1.3))
        from validation.helium_fit_check import WORSECK2019

        def total(shift):
            out = (shift / (0.1 if shift > 0 else 0.2)) ** 2
            for _, _, g, p, m in WORSECK2019["rates"]:
                d = math.log10(1.3) - shift
                out += (d / (math.log10(1 + p / g) if d > 0 else -math.log10(1 - m / g))) ** 2
            return out
        self.assertAlmostEqual(total(s), chi2, places=9)
        self.assertLess(total(s), min(total(s - 1e-3), total(s + 1e-3)))

    def test_redshift_cut(self):
        r = self.pulls(1.0, z_max=3.0)
        self.assertEqual((len(r["rates"]), len(r["limits"])), (5, 0))


@unittest.skipUnless(_requires_packages(), "needs scipy and camb")
class Search(unittest.TestCase):
    def test_parabolic_interval_is_exact_for_a_parabola(self):
        from validation.source_fit_check import interval
        pts = [(v, 5.0 + ((v - 0.3) / 0.2) ** 2) for v in (-1.0, 0.0, 1.0, 2.0)]
        iv = interval(pts, 0.3, 5.0, parabolic=True)
        self.assertAlmostEqual(iv["lower"]["value"], 0.1, places=12)
        self.assertAlmostEqual(iv["upper"]["value"], 0.5, places=12)

    def test_finished_fits_are_read_back(self):
        import tempfile
        from validation import helium_fit_check as h
        calls = []

        def fake(task):
            calls.append(task)
            return dict(chi2_total=task[2][0])
        original, h._fit_task = h._fit_task, fake
        try:
            with tempfile.TemporaryDirectory() as d:
                cache = Path(d) / "fits.jsonl"
                tasks = [("p", 0.25, (v, 1.0), {2: 0.5}, dict(helium_fog=True)) for v in (1.5, 0.1)]
                first = h.fit_all(tasks[:1], 1, cache)
                again = h.fit_all(tasks, 1, cache)
        finally:
            h._fit_task = original
        self.assertEqual(len(calls), 2)
        self.assertEqual(again, first + [dict(chi2_total=0.1)])


@unittest.skipUnless(EVIDENCE.exists(), "no stored evidence")
class StoredEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.e = json.loads(EVIDENCE.read_text(encoding="utf8"))

    def test_best_is_the_lowest_chi2_found(self):
        f = self.e["fit"]
        others = [s["chi2_total"] for s in self.e["start_fits"].values()]
        others += [pt["chi2_total"] for prof in self.e["profiles"].values()
                   for pt in prof["points"]]
        self.assertLessEqual(f["chi2_total"], min(others) + 1e-9)
        self.assertAlmostEqual(f["chi2_total"], sum(f["chi2"].values()), delta=1e-9)
        self.assertEqual((f["n_data"], f["n_free"]), (36, 6))
        self.assertEqual(f["at_bound"], [])

    def test_helium_data_change_the_answer(self):
        before = self.e["source_fit_at_fit_resolution"]["chi2"]
        after = self.e["fit"]["chi2"]
        self.assertGreater(before["HeII_rates"], 50.0 * after["HeII_rates"])
        hydrogen = [k for k in after if not k.startswith("HeII")]
        self.assertLess(sum(after[k] for k in hydrogen), sum(before[k] for k in hydrogen) + 1.0)

    def test_parameters_and_profiles(self):
        f = self.e["fit"]
        self.assertAlmostEqual(math.log10(f["quasar_scale"]), f["x"]["log10_quasar_scale"], places=9)
        self.assertEqual(f["quasar_index"], f["x"]["quasar_index"])
        for name, prof in self.e["profiles"].items():
            iv = prof["interval_68"]
            self.assertLessEqual(iv["lower"]["value"], f["x"][name], name)
            self.assertGreaterEqual(iv["upper"]["value"], f["x"][name], name)
            for pt in prof["points"]:
                self.assertAlmostEqual(pt["x"][name], pt["value"], places=12)

    def test_variants_hold_their_parameters(self):
        for name, v in self.e["variants"].items():
            for k, value in v["fixed"].items():
                self.assertAlmostEqual(v["x"][k], value, places=12, msg=name)
            self.assertEqual(v["n_free"] + len(v["fixed"]), 6, name)

    def test_full_resolution_helium_record(self):
        h = self.e["best"]["helium"]["worseck2019"]
        self.assertEqual((h["n_rates"], h["n_limits"]), (6, 3))
        self.assertAlmostEqual(h["chi2_rates"],
                               sum(r["pull"] ** 2 for r in h["rows"] if "measured" in r), places=9)
        self.assertAlmostEqual(h["chi2_rates"], self.e["fit"]["chi2"]["HeII_rates"], delta=0.5)


if __name__ == "__main__":
    unittest.main()
