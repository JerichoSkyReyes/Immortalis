"""Tests of the source fit to the forest (validation/source_fit_check.py) and
the two options it and the island study rely on: the quasar emissivity
factor of IonizingSources and the neutral islands of UVBackground. The last
group reads the stored evidence (runs/source_fit_check.json)."""

import json
import math
from pathlib import Path
import unittest

from immortalis.cosmology import Background
from immortalis.ionizing_sources import IonizingSources, SourceReionization
from immortalis.uv_background import UVBackground, _island_opacity

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "source_fit_check.json"


class QuasarScale(unittest.TestCase):
    def test_scales_emissivity_and_photons(self):
        a = IonizingSources()
        b = a.replace(quasar_scale=2.5)
        for z in (1.0, 3.0, 5.0):
            self.assertAlmostEqual(b.epsilon_912(z) / a.epsilon_912(z), 2.5, places=12)
            self.assertAlmostEqual(b.n_dot_quasars(z) / a.n_dot_quasars(z), 2.5, places=12)
            self.assertEqual(b.n_dot_galaxies(z), a.n_dot_galaxies(z))
        self.assertEqual(b.replace(escape_fraction=0.1).quasar_scale, 2.5)

    def test_default_and_bounds(self):
        self.assertEqual(IonizingSources().quasar_scale, 1.0)
        for bad in (-0.1, 101.0):
            with self.assertRaises(ValueError):
                IonizingSources(quasar_scale=bad)

    def test_zero_quasars_delay_helium(self):
        a = SourceReionization(IonizingSources())
        b = SourceReionization(IonizingSources(quasar_scale=0.0))
        self.assertLess(b.Q_HeIII(3.0), a.Q_HeIII(3.0))


class Islands(unittest.TestCase):
    def test_limits(self):
        k = 1e-20
        # small spheres: a uniform fog
        self.assertAlmostEqual(_island_opacity(k, 1e10) / k, 1.0, delta=1e-9)
        # opaque spheres: the geometric cross section, 3 / 4R per unit fraction
        R = 1e25
        self.assertAlmostEqual(_island_opacity(1e-18, R) * 4.0 * R / 3.0, 1.0, delta=1e-6)
        # continuous where the series hands over to the closed form
        x = 0.01
        lo = _island_opacity(1.0, 0.5 * x * (1 - 1e-12)) * x
        hi = _island_opacity(1.0, 0.5 * x * (1 + 1e-12)) * x
        self.assertAlmostEqual(lo / hi, 1.0, delta=1e-10)

    def test_islands_lengthen_the_path_before_overlap(self):
        bg = Background()

        def filling(z):
            q = min(1.0, max(0.0, (8.0 - z) / 3.0))
            return q, 0.0
        kw = dict(z_max=9.0, resolution=30)
        em = lambda z: [(3e24, 2.0, 54.42)]
        fog = UVBackground(em, filling, bg, **kw)
        tiny = UVBackground(em, filling, bg, island_radius_cmpc=1e-9, **kw)
        big = UVBackground(em, filling, bg, island_radius_cmpc=10.0, **kw)
        z = 6.5
        self.assertAlmostEqual(tiny.mean_free_path(z)["912"] / fog.mean_free_path(z)["912"], 1.0,
                               delta=1e-5)
        self.assertGreater(big.mean_free_path(z)["912"], 10.0 * fog.mean_free_path(z)["912"])
        self.assertGreater(big.rates(z)["Gamma_HI"], fog.rates(z)["Gamma_HI"])
        # after overlap there is no neutral volume and the option does nothing
        self.assertAlmostEqual(big.mean_free_path(4.0)["912"] / fog.mean_free_path(4.0)["912"], 1.0,
                               delta=1e-12)
        with self.assertRaises(ValueError):
            UVBackground(em, filling, bg, island_radius_cmpc=0.0, **kw)


@unittest.skipUnless(EVIDENCE.exists(), "no stored evidence")
class Profile(unittest.TestCase):
    def test_interval(self):
        from validation.source_fit_check import interval
        iv = interval([(1.0, 3.0), (1.5, 1.2), (2.5, 0.8), (3.0, 2.5)], 2.0, 0.0)
        self.assertAlmostEqual(iv["lower"]["value"], 2.0 - 0.5 / 1.2, places=12)
        self.assertAlmostEqual(iv["upper"]["value"], 2.5 + 0.5 * 0.2 / 1.7, places=12)
        self.assertTrue(iv["lower"]["closed"] and iv["upper"]["closed"])
        open_side = interval([(1.0, 0.5), (3.0, 4.0)], 2.0, 0.0)
        self.assertFalse(open_side["lower"]["closed"])
        self.assertEqual(open_side["lower"]["value"], 1.0)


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
        for prev in self.e["previous_at_fit_resolution"].values():
            self.assertLess(f["chi2_total"], sum(prev["chi2"].values()))
        self.assertAlmostEqual(f["chi2_total"], sum(f["chi2"].values()), delta=1e-9)
        self.assertEqual(f["n_data"], sum(len(v) for v in f["pulls"].values()))
        self.assertEqual(f["n_data"], 27)

    def test_parameters_consistent(self):
        f = self.e["fit"]
        self.assertAlmostEqual(math.log10(f["f6"]), f["x"]["log10_f6"], places=9)
        self.assertAlmostEqual(math.log10(f["quasar_scale"]), f["x"]["log10_quasar_scale"], places=9)
        self.assertAlmostEqual(math.log10(f["island_radius_cmpc"]), f["x"]["log10_island_radius"],
                               places=9)
        self.assertTrue(0.0 < f["escape_fraction_at"]["6"] <= 1.0)

    def test_profiles_bracket_the_best_fit(self):
        f = self.e["fit"]
        for name, prof in self.e["profiles"].items():
            iv = prof["interval_68"]
            self.assertLessEqual(iv["lower"]["value"], f["x"][name], name)
            self.assertGreaterEqual(iv["upper"]["value"], f["x"][name], name)
            for pt in prof["points"]:
                self.assertAlmostEqual(pt["x"][name], pt["value"], places=12)

    def test_islands(self):
        isl = self.e["islands"]
        for label, rows in isl["models"].items():
            mfp = [r["mfp912_z6"] for r in rows["radii"]]
            self.assertTrue(all(b >= a for a, b in zip(mfp, mfp[1:])), label)
            same = {round(r["mfp912_z5p5"], 9) for r in rows["radii"]}
            self.assertEqual(len(same), 1, f"{label}: islands changed the path after overlap")

    def test_independent_checks_recorded(self):
        ind = self.e["independent"]["models"]
        best, fid = ind["best fit"], ind["fiducial"]
        self.assertAlmostEqual(best["escape_fraction_z3"], self.e["fit"]["escape_fraction_at"]["3"],
                               delta=1e-12)
        eps = best["galaxy_emissivity_912_z3"]
        self.assertLess(eps["index 1"], eps["index 2"])
        self.assertLess(eps["index 2"], eps["index 3"])
        # fewer quasars end helium reionization later
        self.assertLess(best["z_HeIII_full"], fid["z_HeIII_full"])
        self.assertGreaterEqual(best["x_HeII_z3p4"], fid["x_HeII_z3p4"])


if __name__ == "__main__":
    unittest.main()
