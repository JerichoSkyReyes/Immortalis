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
        """Lithium, the ionization rate and two temperature sets do not agree."""
        failed = {(r["quantity"], r["model"], r["against"]) for r in ev.rows_of(self.data["tables"]["comparisons"])
                  if r["verdict"] == "disagrees"}
        src = "Galaxies and quasars"
        self.assertIn(("Lithium-7", "Nucleosynthesis", "Sbordone et al. 2010"), failed)
        self.assertIn(("Hydrogen ionization rate", src, "Becker & Bolton 2013"), failed)
        self.assertIn(("Temperature", "Published background", "Walther et al. 2019"), failed)
        self.assertIn(("Neutral hydrogen, set A", "Planck's smooth curve", "Quasar and galaxy spectra"), failed)
        self.assertIn(("Helium ionization rate", src, "Worseck et al. 2019"), failed)
        both = "Galaxies and quasars, fitted to both forests"
        for against in ("Walther et al. 2019", "Hiss et al. 2018"):            # "pull in opposite directions"
            self.assertIn(("Temperature", both, against), failed)
        rows = {(r["quantity"], r["model"]): r["verdict"] for r in ev.rows_of(self.data["tables"]["comparisons"])}
        dim = "Clouds that dim ionizing light to "
        self.assertNotEqual(rows[dim + "37% or less", both], "agrees")          # "one older survey disagrees"
        self.assertEqual(rows[dim + "14\u201361%", both], "agrees")
        self.assertIn(("Small clouds", src, "Rudie et al. 2013"), failed)
        share = next(r["pull"] for r in ev.rows_of(self.data["tables"]["comparisons"])
                     if (r["quantity"], r["model"]) == ("Share of light leaving galaxies, z = 3", both))
        self.assertLess(abs(share), 1.0)                   # "about as much light as measured"

    def test_fitted_models_are_not_scored_on_their_own_data(self):
        rows = ev.rows_of(self.data["tables"]["comparisons"])
        fitted = {(r["quantity"], r["against"]) for r in rows if r["model"] == "Galaxies and quasars, escape fitted"}
        self.assertTrue(fitted)
        for pair in (("Optical depth", ev.PLANCK), ("Ionizing photons", "Becker & Bolton 2013"),
                     ("Ionizing photons", "Becker et al. 2021"), ("Neutral hydrogen, set A", "Quasar and galaxy spectra")):
            self.assertNotIn(pair, fitted)
        self.assertNotIn("Recombination", {r["model"] for r in rows})
        both = {(r["quantity"], r["against"]) for r in rows if r["model"] == "Galaxies and quasars, fitted to both forests"}
        self.assertTrue(both)
        for pair in (("Optical depth", ev.PLANCK), ("Neutral hydrogen, set A", "Quasar and galaxy spectra"),
                     ("Hydrogen ionization rate", "Becker & Bolton 2013"), ("Hydrogen ionization rate", "Gaikwad et al. 2023"),
                     ("Helium ionization rate", "Worseck et al. 2019"), ("Mean free path", "Becker et al. 2021"),
                     ("Path of quasar light", "Gao et al. 2025"), ("Path of quasar light", "Gaikwad et al. 2026"),
                     ("Path of quasar light", "Zhu et al. 2023"), ("Clouds that block ionizing light", "Crighton et al. 2019"),
                     ("Clouds that block ionizing light", "O'Meara et al. 2013"), ("Small clouds", "Rudie et al. 2013"),
                     ("Small clouds", "Kim et al. 2013"), ("Small clouds", "Kim et al. 2021"),
                     ("Ionizing photons", "Becker & Bolton 2013"), ("Ionizing photons", "Gaikwad et al. 2023")):
            self.assertNotIn(pair, both)

    def test_helium_rates_scored_as_in_the_fit(self):
        """The page's chi-squared of the He II rates is the one the checks store."""
        rec = ev.read_records(RUNS)
        best, start = rec[ev.FITTED]["final"]["forest"], rec["helium_fit"]["published_sources"]
        fitted, assumed = "Galaxies and quasars, fitted to both forests", "Galaxies and quasars"
        want = {(assumed, "Worseck et al. 2019"): (start["helium"]["worseck2019"]["chi2_rates"], 6),
                (assumed, "Makan et al. 2022"): (start["helium"]["makan2022"]["chi2_rates"], 5),
                (fitted, "Makan et al. 2022"): (best["makan2022"]["chi2"], 5),
                (fitted, "Gaikwad et al. 2025"): (best["gaikwad2025"]["chi2"], 5)}
        rows = {(r["model"], r["against"]): r for r in ev.rows_of(self.data["tables"]["comparisons"]) if r["quantity"] == "Helium ionization rate"}
        self.assertEqual(set(rows), set(want) | {(assumed, "Gaikwad et al. 2025")})
        for k, (chi2, n) in want.items():
            self.assertTrue(math.isclose(rows[k]["chi2"], chi2, rel_tol=1e-5), k)
            self.assertEqual(rows[k]["points"], n)

    def test_assumed_sources_are_the_ones_of_the_helium_fit(self):
        """The helium comparisons of the assumed sources come from another record than their curve."""
        rec = ev.read_records(RUNS)
        a, b = rec["uv_background"]["fiducial"]["table"], rec["helium_fit"]["published_sources"]["uv_background"]["table"]
        for x, y in zip(a, b, strict=True):
            for k in ("z", "Gamma_HI", "Gamma_HeII"):
                self.assertTrue(math.isclose(x[k], y[k], rel_tol=1e-6), (x["z"], k))

    def test_text_about_the_fit(self):
        """Statements in the page's text that are words, not filled-in numbers."""
        rows = ev.rows_of(self.data["tables"]["comparisons"])
        got = {}
        for r in rows:
            if r["quantity"] == "Temperature":
                got.setdefault(r["model"], []).append(r["verdict"])
        count = lambda model: tuple(got[model].count(v) for v in ("agrees", "strained"))
        self.assertEqual(count("Published background")[0], 2)
        self.assertEqual(count("Galaxies and quasars")[0], 1)
        self.assertEqual(len(got["Galaxies and quasars, fitted to both forests"]), 2)      # the other three were fitted
        rec = ev.read_records(RUNS)
        pahl = rec["source_fit"]["independent"]["pahl2021"]
        self.assertEqual((pahl["z"], pahl["escape_fraction"], pahl["sigma"]), (3.0, 0.06, 0.01))
        gc, sc, ep, isl = rec["gas_cloud"], rec["small_cloud"], rec[ev.FITTED], rec[ev.ISLANDS]
        x, sizes = ep["fit"]["x"], ep["models"][ev.BEST]["sizes"]
        self.assertGreater(min(x["absorber_dex"], x["thick_dex"]), 0.0)                    # "more small clouds", "more thick ones"
        self.assertLess(x["near_slope"], -2.0)                                             # "the middle ones are down"
        self.assertLess(sizes["factor_on_published"]["4"]["near"], 1.0)
        now = ep["models"][ev.BEST]["early"]
        self.assertTrue(all(abs(q["pull"]) < 1.0 for q in now["paths"]["gaikwad2026"]["rows"]))   # "as far as measured"
        self.assertEqual(isl["z_late"], 4.5)                                               # "Above redshift 4.5"
        before = rec[ev.BEFORE[0]]["models"][ev.BEFORE[1]]                                 # the fit with one size for all patches
        self.assertTrue(before["dates"]["0.001"] + 0.1 < ep["models"][ev.BEST]["dates"]["0.001"])    # "the last ones lingered"
        self.assertEqual(isl["fit"]["n_free"], rec[ev.BEFORE[0]]["fit"]["n_free"] - 1)     # "no longer tuned"
        self.assertIn("log10_island_radius", ep["fit"]["fixed"])
        self.assertTrue(-3.0 < now["neutral"]["spina2024"]["pull"] < -1.0)                 # "too little neutral gas"
        patches = [r[1] for r in ep["histories"]["box"]["history"] if r[0] <= 0.5]
        self.assertTrue(all(a < b for a, b in zip(patches, patches[1:])))                  # "shrink as they go"
        self.assertTrue(5.2 <= round(ep["models"][ev.BEST]["dates"]["0.001"], 1) <= 5.4)     # "when other studies see the end"
        for q in ep["limits"]:                                                             # "all agree with the fit"
            off = (q["model"] - q["value"]) / q["sigma"] * {"at most": 1, "at least": -1}.get(q["kind"], 0)
            self.assertLess(off, 1.0, (q["source"], q["z"]))
        final = isl["box"]["rounds"][-1]["sizes"]["density_neutral"]
        self.assertTrue(all(d < 0.9 for x, d in zip(isl["size_levels"], final) if x <= 0.5))   # "hold thin gas"
        rates, low = ep["rates"], rec[ev.LAST[0]]
        self.assertEqual(low["absorption"]["z_new"], 4.5)                                  # "newer absorption data"
        self.assertLess(low["gap"]["after"]["sets"][ev.LAST[1]]["mean_ratio"], 1.0)        # "used to run below"
        self.assertLess(abs(rates["mean_ratio"] - 1.0), 0.05)                              # "now the two agree"
        gas = rec[ev.ONE_GAS]
        for name, a, b in zip(("Sherwood", "Nyx"), (1.0, 0.8), (1.1, 1.0)):                # "because of the temperature"
            for q in gas["studies"]["pairs"]:
                if q["high"].endswith(name) and q["low"].startswith("Gaikwad"):
                    self.assertTrue(q["ratio"] > 1.3 and a < q["ratio_on_common"] < b, q)
        see = list(gas["studies"]["neutral_1e5"].values())                                 # "both see the same hydrogen"
        self.assertLess(max(abs(math.log(x / y)) for x, y in zip(*see)), 0.09)
        self.assertEqual(sum(q["same_spectra"] for q in gas["studies"]["rows"] if q["z"] == 5.0), 4)    # "all four rates"
        own, mix = ep["gas"]["own_gas"], rec[ev.MIX]                                       # "warmer than the measurements"
        self.assertTrue(all(p > 0.8 for p in own["pulls_T"][:3]))
        self.assertLess(own["T0"]["5"], gas["own_gas"]["T0"]["5"] - 300.0)                 # "an earlier version had"
        s = mix["steps"]                                                                   # "partly because it let quasars heat"
        self.assertLess(s["bubbles as counted"]["T0"]["5"], s["all light on the helium"]["T0"]["5"] - 300.0)
        heat = [q["T"] for q in ep["final"]["heat"]]                                       # "does not come out lower than assumed"
        self.assertTrue(18000.0 < min(heat) and sum(heat) / len(heat) > 2e4 == 1e4 * rec[ev.SPECTRA]["fit"]["fixed"]["front_temperature"])
        late = rates["early"]["davies2024"]                                                # "too much light at redshift 4.75 and from 5.7"
        self.assertTrue(all(r > 1.1 for z, r in zip(late["z"], late["model_over_measured"]) if z > 5.75))
        self.assertTrue(all(1.0 < r < 1.21 for z, r in zip(late["z"], late["model_over_measured"]) if z > 5.65))
        self.assertGreater(rates["model_over_measured"][-1], 1.1)
        self.assertLess(ep["sets"]["Hiss2018"]["mean_ratio_T0"], 0.9)                      # "cooler than", "hotter than"
        self.assertGreater(ep["sets"]["Walther2019"]["mean_ratio_T0"], 1.1)
        self.assertLess(abs(ep["sets"]["Gaikwad2021"]["mean_ratio_T0"] - 1.0), 0.05)       # "no longer gets too hot"
        first = rec[ev.END]["ladder"]["last study"]                                        # before the helium was counted
        self.assertGreater(first["temperatures"]["Gaikwad2021"]["mean_ratio_T0"], 1.25)
        left, wide = ({q["z"]: q for q in rows} for rows in (ep["final"]["left"], rec[ev.SPECTRA]["scan"]["allowed"]["past"]))
        read = {z: q["as_given"] for z, q in wide.items()}
        self.assertLess(read[3.16]["3.84"][1], left[3.16]["value"])                        # "the spectra do not say so"
        self.assertTrue(read[3.16]["1"][0] < left[3.16]["model"] < read[3.16]["1"][1])
        self.assertTrue(0.0 < left[2.88]["model"] - read[2.88]["1"][1] < 0.03)             # "slightly too much"
        self.assertLess(left[2.88]["model"], read[2.88]["3.84"][1] + 0.005)
        self.assertTrue(wide[3.16]["1"][1] < left[3.16]["value"] and wide[3.16]["off"] > 4.0)      # "suits them clearly less"
        self.assertTrue(all(q["model"] < q["above"] for q in left.values() if "above" in q))
        need = [q["photons_per_helium"]["end"] for q in (first, ep["final"])]
        self.assertTrue(1.4 < need[0] < 1.8 < 2.3 < need[1] < 3.0)                         # "have to give off"
        self.assertTrue(1.6 < own["spread"]["5.4"][2] / own["spread"]["5.4"][0] < 2.4)     # "differ by a factor of two"
        fade = [own["spread"][z][2] / own["spread"][z][0] for z in ("5.4", "5", "4.6", "4.2")]
        self.assertTrue(all(a > b for a, b in zip(fade, fade[1:])))                        # "the difference then fades"
        ladder = rec[ev.BEFORE[0]]["ladder"]                                               # "did not fit better"
        self.assertGreater(ladder["photons counted, clouds free"]["chi2_total"], rec[ev.BEFORE[0]]["fit"]["chi2_total"])
        far = [r["model"] / r["value"] for r in sizes["songaila2010"]["rows"] if 4.0 < r["z"] < 5.0]
        self.assertGreater(sizes["songaila2010"]["rows"][-1]["z"], 5.0)                    # "after redshift 5 the two agree"
        self.assertLess(abs(sizes["songaila2010"]["rows"][-1]["pull"]), 1.0)
        self.assertLess(max(far) - min(far), 0.1)                                          # "only about 0.6 times"
        early = rec["early_cloud"]                                                         # "does not prove"
        chi2 = {k: f["chi2"] for k, f in early["laws"].items()}
        self.assertLess(chi2["steady per unit redshift"] - chi2["free power law"], 4.0)    # "almost as well"
        self.assertGreater(chi2["published evolution"] - chi2["free power law"], 25.0)     # "fits badly"
        steady = early["laws"]["steady per unit redshift"]["half_opaque"].values()
        self.assertTrue(0.8 < min(steady) and max(steady) < 1.2)                           # "about 1"
        at = {s["z"]: s["half_opaque_68"]["upper"] for s in early["steps"]}
        self.assertLess(at[4.5], 0.5)                                                      # "hint at fewer"
        half = ev.blocked(17.0)                                                            # "stop about half of the light"
        self.assertTrue(0.4 < half < 0.6)
        self.assertLess(abs(sizes["half_opaque"]["pull"]), 1.0)                            # "two tests came out well"
        share, earlier = (k["mean_absorption"]["models"][ev.WIDTH] for k in (sizes, sc["previous_absorbers"]))
        self.assertTrue(0.8 < share["lowest_ratio"] < share["highest_ratio"] < 1.2)
        self.assertGreater(earlier["highest_ratio"], 1.5)
        third = gc["third_optical_depth"]["chi2"]                                          # "sides with DESI"
        self.assertLess(3 * third["turner2024"], third["becker2013"])
        shape = rec["rate_shape"]
        self.assertGreater(max(shape["paths_alone"]["puchwein2019"]["published"]["model_over_measured"]), 1.3)

    def test_small_changes_are_caught(self):
        """A one percent error in any numeric column fails the comparison, however small the numbers."""
        for name in ("uv_background", "uv_background_measured", "nucleosynthesis", "light_elements", "gas_temperature",
                     "forest_fit", "late_neutral_measured", "neutral_islands", "quasar_bubbles", "helium_rate_measured",
                     "helium_left_measured", "helium_light_measured", "helium_light", "helium_reading",
                     "gas_clouds_measured", "cloud_sizes", "cloud_sizes_measured",
                     "forest_absorption", "middle_clouds", "middle_clouds_measured", "gas_by_patch"):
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
                     ("recombination", "class", "HyRec", "ours_minus_class", "z_star"),
                     (ev.FITTED, "fit", "chi2_total"),
                     ("early_cloud", "laws", "steady per unit redshift", "chi2")):
            rec = changed(*path)
            new = ev.record_numbers(rec, ev.comparisons(rec))
            self.assertTrue(any(not math.isclose(new[k], self.data["numbers"][k], rel_tol=1e-4) for k in new), path)
        for path in (("uv_background", "fiducial", "table", 6, "Gamma_HeII"), ("igm", "default_solution", "table", 7, "T"),
                     ("bbn", "default_solution", "summary", "D_H"),
                     ("igm", "thermal_state", 0, "gamma"),
                     ("uv_background", "fiducial", "gas", "thermal_state", 0, "gamma"),
                     (ev.FITTED, "models", ev.BEST, "uv_background", "table", 6, "Gamma_HeII"),
                     (ev.FITTED, "models", ev.BEST, "sizes", "factor_on_published", "2.4", "near"),
                     (ev.FITTED, "models", ev.BEST, "gas_with_fog", "thermal_state", 0, "T0")):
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
