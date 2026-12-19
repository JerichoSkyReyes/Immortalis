"""The early-universe data files and viewer against the records and the solvers."""
import copy
import csv
import json
import math
from pathlib import Path
import unittest

from immortalis.cosmology import Background
from immortalis.parameters import get_parameters
from immortalis.recombination import Recombination
from immortalis.reionization import Reionization
from validation import early_view as ev

RUNS = Path(__file__).resolve().parents[1] / "runs"


class TestStatistics(unittest.TestCase):
    def test_chi2_tail_known_values(self):
        # Upper 5% points of chi-squared (Abramowitz & Stegun, Table 26.8)
        for n, x in ((1, 3.84146), (2, 5.99146), (3, 7.81473), (6, 12.5916), (7, 14.0671), (16, 26.2962)):
            self.assertAlmostEqual(ev.chi2_tail(x, n), 0.05, delta=2e-6)

    def test_one_point_is_a_pull(self):
        for pull in (0.3, 1.7, 4.2):
            p = ev.chi2_tail(pull ** 2, 1)
            self.assertAlmostEqual(ev.sigma_of(p), pull, places=9)

    def test_verdict_edges(self):
        for sigma, word in ((1.99, "agrees"), (2.01, "strained"), (2.99, "strained"), (3.01, "disagrees")):
            self.assertEqual(ev.verdict(math.erfc(sigma / math.sqrt(2))), word)


class TestStoredFiles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = ev.replay(RUNS)          # raises if a file is stale

    def test_csv_matches_json(self):
        for name, t in self.data["tables"].items():
            with (RUNS / ev.FOLDER / f"{name}.csv").open(encoding="utf8", newline="") as f:
                rows = list(csv.reader(f))
            self.assertEqual(rows[0], [c["key"] for c in t["columns"]])
            for j, c in enumerate(t["columns"]):
                for text, v in zip((r[j] for r in rows[1:]), t["values"][c["key"]], strict=True):
                    if v is None:
                        self.assertEqual(text, "")
                    elif isinstance(v, (int, float)) and not isinstance(v, bool):
                        self.assertEqual(float(text), v)
                self.assertTrue(c["about"], (name, c["key"]))

    def test_page_embeds_the_same_data(self):
        html = (RUNS / ev.PAGE).read_text(encoding="utf8")
        start = html.index('id="data">') + len('id="data">')
        embedded = json.loads(html[start:html.index("</script>", start)])
        self.assertEqual(embedded, self.data)
        for leftover in ("{{", "__DATA__", "__FILES__", "NaN", "undefined"):
            self.assertNotIn(leftover, html.split('<script type="application/json"')[0])

    def test_known_failures_stay_visible(self):
        """Lithium, the ionization rate and three temperature sets do not agree."""
        failed = {(r["quantity"], r["model"], r["against"]) for r in ev.rows_of(self.data["tables"]["comparisons"])
                  if r["verdict"] == "disagrees"}
        src = "Galaxies and quasars"
        self.assertIn(("Lithium-7", "Nucleosynthesis", "Sbordone et al. 2010"), failed)
        self.assertIn(("Hydrogen ionization rate", src, "Becker & Bolton 2013"), failed)
        self.assertIn(("Temperature", "Published background", "Walther et al. 2019"), failed)
        self.assertIn(("Neutral hydrogen, set A", "Planck's smooth curve", "Quasar and galaxy spectra"), failed)

    def test_fitted_models_are_not_scored_on_their_own_data(self):
        rows = ev.rows_of(self.data["tables"]["comparisons"])
        fitted = {(r["quantity"], r["against"]) for r in rows if r["model"] == "Galaxies and quasars, escape fitted"}
        self.assertTrue(fitted)
        for pair in (("Optical depth", ev.PLANCK), ("Ionizing photons", "Becker & Bolton 2013"),
                     ("Ionizing photons", "Becker et al. 2021"), ("Neutral hydrogen, set A", "Quasar and galaxy spectra")):
            self.assertNotIn(pair, fitted)
        self.assertNotIn("Recombination", {r["model"] for r in rows})

    def test_small_changes_are_caught(self):
        """A one percent error in any numeric column fails the comparison, however small the numbers."""
        for name in ("uv_background", "uv_background_measured", "nucleosynthesis", "light_elements", "gas_temperature"):
            good = self.data["tables"][name]
            for key, col in good["values"].items():
                i = max((i for i, v in enumerate(col) if isinstance(v, float)), key=lambda i: abs(col[i]), default=None)
                if i is None:
                    continue
                bad = copy.deepcopy(good)
                bad["values"][key][i] *= 1.01
                with self.assertRaises(ValueError, msg=f"{name}/{key}"):
                    ev.close_table(bad, good, name)

    def test_changed_records_are_caught(self):
        """The page's numbers and curves stop matching when a record changes."""
        def changed(*path):
            rec = ev.read_records(RUNS)
            node = rec
            for k in path[:-1]:
                node = node[k]
            node[path[-1]] *= 1.01
            return rec
        for path in (("igm", "default_solution", "summary", "T_peak_helium", "T"), ("igm", "planck2018", "tau"),
                     ("ionizing_sources", "fiducial", "summary", "tau"),
                     ("recombination", "class", "HyRec", "ours_minus_class", "z_star")):
            rec = changed(*path)
            new = ev.record_numbers(rec, ev.comparisons(rec))
            self.assertTrue(any(not math.isclose(new[k], self.data["numbers"][k], rel_tol=1e-4) for k in new), path)
        for path in (("uv_background", "fiducial", "table", 6, "Gamma_HeII"), ("igm", "default_solution", "table", 7, "T"),
                     ("bbn", "default_solution", "summary", "D_H"),
                     ("igm", "thermal_state", 0, "gamma"),
                     ("uv_background", "fiducial", "gas", "thermal_state", 0, "gamma")):
            with self.assertRaises(ValueError, msg=str(path)):
                ev.through_records(self.data["tables"], changed(*path))

    def test_thermal_history_joins(self):
        """Time runs forward, and the solvers meet without a step in temperature."""
        v = self.data["tables"]["thermal_history"]["values"]
        self.assertTrue(all(a < b for a, b in zip(v["time_s"], v["time_s"][1:])))
        self.assertTrue(all(a > b for a, b in zip(v["light_temperature_K"], v["light_temperature_K"][1:])))
        for i in range(1, len(v["from"])):
            if v["from"][i] != v["from"][i - 1]:
                slope = [math.log(v["light_temperature_K"][j + 1] / v["light_temperature_K"][j])
                         / math.log(v["time_s"][j + 1] / v["time_s"][j]) for j in (i - 1, i)]
                self.assertLess(abs(slope[0] - slope[1]), 0.02, v["from"][i])
                self.assertLess(max(slope), -0.49)


class TestAgainstSolvers(unittest.TestCase):
    def test_recombination_and_reionization_points(self):
        data = ev.stored(RUNS)
        bg = Background(get_parameters(data["parameter_set"]))
        rec = Recombination(bg, helium_fraction=data["helium_mass_fraction"])
        v = data["tables"]["recombination"]["values"]
        for z in (200, 900, 1090, 1400):
            i = v["z"].index(z)
            self.assertTrue(math.isclose(v["electrons_per_hydrogen"][i], rec.x_e(z), rel_tol=1e-5))
            self.assertTrue(math.isclose(v["age_yr"][i], bg.age(1 / (1 + z)) / ev.YEAR_S, rel_tol=1e-5))
        tanh = Reionization(bg, helium_fraction=data["helium_mass_fraction"], recombination=rec)
        v = data["tables"]["reionization"]["values"]
        for z in (6.5, 7.0, 8.0):
            self.assertAlmostEqual(v["neutral_tanh"][v["z"].index(z)], tanh.x_HI(z), places=5)

    def test_light_released(self):
        """Eighty percent of the light last scattered between the two quoted redshifts."""
        data = ev.stored(RUNS)
        v, n = data["tables"]["recombination"]["values"], data["numbers"]
        pts = [(z, g) for z, g in zip(v["z"], v["last_scattering_per_z"]) if g is not None]
        area = lambda a, b: sum(0.5 * (g0 + g1) * (z1 - z0) for (z0, g0), (z1, g1) in zip(pts, pts[1:]) if a <= z0 and z1 <= b)
        self.assertAlmostEqual(area(0, 3000), 1.0, places=3)
        lo, hi = 5 * round(n["release_end_z"] / 5), 5 * round(n["release_start_z"] / 5)
        self.assertAlmostEqual(area(lo, hi), 0.8, delta=0.01)


if __name__ == "__main__":
    unittest.main()
