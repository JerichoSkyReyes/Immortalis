"""T15 checks: exact shell integrals, transcription of published models, two-constraint mantle.

Run:  python3 -m unittest discover -s tests -t .
Reference numbers come from Williams et al. 2014 (S-WILLIAMS-2014) unless a test says otherwise.
"""

import math
import unittest
from types import SimpleNamespace
from unittest import mock

from worldsim import moon_interior as mi
from worldsim.constants import G
from worldsim.moon_interior import (
    GRAIL_IS_OVER_MR2,
    GRAIL_REFERENCE_RADIUS_M,
    LOLA_MEAN_RADIUS_M,
    UPPER_MANTLE_RANGE_KG_M3,
    Shell,
    crust_scenario_table,
    load_crust_scenarios,
    load_models,
    moon_mass_target_kg,
    porous_crust_shells,
    renormalise_moment,
    sensitivity,
    shells_from_scaffold,
    solve_linear_mantle,
    summarize,
    with_crust_scenario,
)

MODELS = load_models()


def _fractions(shells):
    mass = sum(s.mass() for s in shells)
    inertia = sum(s.inertia() for s in shells)
    fluid = [s for s in shells if s.fluid]
    inner = [s for s in shells if s.name == "inner_core"]
    return (sum(s.mass() for s in fluid) / mass, sum(s.mass() for s in inner) / mass,
            sum(s.inertia() for s in fluid) / inertia, sum(s.inertia() for s in inner) / inertia)


class TestShellIntegrals(unittest.TestCase):
    def test_uniform_sphere(self):
        r, rho = 1.0e6, 3000.0
        s = Shell("ball", 0.0, r, rho, rho)
        self.assertAlmostEqual(s.mass() / (4.0 / 3.0 * math.pi * r**3 * rho), 1.0, places=12)
        self.assertAlmostEqual(s.inertia() / (s.mass() * r**2), 0.4, places=12)

    def test_linear_shell_matches_brute_force_sum(self):
        s = Shell("mantle", 380e3, 1697.4e3, 3442.0, 3312.0)
        n = 20000
        h = (s.r_out - s.r_in) / n
        mids = [s.r_in + (k + 0.5) * h for k in range(n)]
        mass = sum(s.density(r) * 4.0 * math.pi * r**2 * h for r in mids)
        inertia = sum(s.density(r) * 8.0 * math.pi / 3.0 * r**4 * h for r in mids)
        self.assertAlmostEqual(mass / s.mass(), 1.0, places=7)
        self.assertAlmostEqual(inertia / s.inertia(), 1.0, places=7)

    def test_density_line_hits_both_ends(self):
        s = Shell("m", 500e3, 1500e3, 3450.0, 3300.0)
        self.assertAlmostEqual(s.density(500e3), 3450.0, places=9)
        self.assertAlmostEqual(s.density(1500e3), 3300.0, places=9)

    def test_mass_within(self):
        s = Shell("m", 500e3, 1500e3, 3450.0, 3300.0)
        self.assertEqual(s.mass_within(400e3), 0.0)
        self.assertAlmostEqual(s.mass_within(1500e3) / s.mass(), 1.0, places=12)
        self.assertLess(s.mass_within(900e3), s.mass_within(1000e3))


class TestReferenceConventions(unittest.TestCase):
    def test_renormalisation_reproduces_williams(self):
        # Williams 2014 Sect. 5: 0.392728 at 1738 km becomes 0.393112 at 1737.151 km.
        value = renormalise_moment(GRAIL_IS_OVER_MR2, GRAIL_REFERENCE_RADIUS_M, LOLA_MEAN_RADIUS_M)
        self.assertAlmostEqual(value, 0.393112, delta=0.000001)

    def test_mass_target_is_gm_over_g(self):
        self.assertAlmostEqual(moon_mass_target_kg() / 7.345789e22, 1.0, places=6)

    def test_mass_target_accepts_km3_naming(self):
        # The v0.1.3 master names the constant GM_MOON_KM3_S2 (km^3/s^2).
        fake = SimpleNamespace(G=G, GM_MOON_KM3_S2=4902.800, R_MOON_M=1737.4e3)
        with mock.patch.object(mi, "_c", fake):
            self.assertAlmostEqual(moon_mass_target_kg() / 7.345789e22, 1.0, places=6)


class TestPublishedModelTranscription(unittest.TestCase):
    """Our rows must reproduce Williams 2014 Table 6, which lists these models' core fractions."""

    def test_weber_core_fractions(self):
        mf, mi_, if_, ii = _fractions(MODELS["weber2011"])
        self.assertAlmostEqual(mf, 0.0064, delta=0.00006)
        self.assertAlmostEqual(mi_, 0.0063, delta=0.00006)
        self.assertAlmostEqual(if_, 3.0e-4, delta=0.1e-4)
        self.assertAlmostEqual(ii, 1.2e-4, delta=0.1e-4)

    def test_garcia_core_fraction(self):
        mf, mi_, _if, _ii = _fractions(MODELS["garcia2011"])
        self.assertAlmostEqual(mf, 0.0162, delta=0.00006)
        self.assertEqual(mi_, 0.0)

    def test_published_models_close_to_observed(self):
        # Williams 2014: both were adjusted by under 0.3% to fit mass and moment. The relayed
        # mantle values and the straight-line Garcia mantle get 0.5%.
        for name in ("weber2011", "garcia2011"):
            s = summarize(MODELS[name])
            self.assertLess(abs(s["mass_misfit_pct"]), 0.5, name)
            self.assertLess(abs(s["Is_misfit_pct"]), 0.5, name)

    def test_density_order(self):
        for name, shells in MODELS.items():
            core = min(s.rho_in for s in shells if s.zone == "moon_core")
            mantle = [s for s in shells if s.zone == "moon_mantle"]
            crust = max(s.rho_out for s in shells if s.zone == "moon_crust")
            self.assertGreater(core, max(max(s.rho_in, s.rho_out) for s in mantle), name)
            self.assertGreater(min(min(s.rho_in, s.rho_out) for s in mantle), crust, name)

    def test_only_outer_cores_are_fluid(self):
        for name, shells in MODELS.items():
            for s in shells:
                self.assertEqual(s.fluid, s.zone == "moon_core" and s.name != "inner_core", (name, s.name))


class TestTwoConstraintMantle(unittest.TestCase):
    def setUp(self):
        self.solved, (self.top, self.bottom) = solve_linear_mantle(MODELS["weber2011"])
        self.summary = summarize(self.solved)

    def test_matches_both_targets_exactly(self):
        self.assertLess(abs(self.summary["mass_misfit_pct"]), 1e-9)
        self.assertAlmostEqual(self.summary["Is_over_MR2_at_1738km"], GRAIL_IS_OVER_MR2, places=10)

    def test_replaces_all_mantle_shells_with_one(self):
        mantle = [s for s in self.solved if s.zone == "moon_mantle"]
        self.assertEqual(len(mantle), 1)
        self.assertEqual(len(self.solved), 4)   # inner core, outer core, mantle, crust

    def test_density_rises_with_depth(self):
        self.assertGreater(self.bottom, self.top)

    def test_top_inside_issi_upper_mantle_range(self):
        # S-GARCIA-2019 Sect. 2.2: uppermost mantle 3150-3360 kg/m3 (40 km, 2760 kg/m3 crust here).
        low, high = UPPER_MANTLE_RANGE_KG_M3
        self.assertTrue(low <= self.top <= high, self.top)

    def test_fluid_core_is_left_out_of_the_solid_moment(self):
        solid_core = [Shell(s.name, s.r_in, s.r_out, s.rho_in, s.rho_out, False, s.zone)
                      for s in MODELS["weber2011"]]
        _, (top_solid, _b) = solve_linear_mantle(solid_core)
        self.assertNotAlmostEqual(top_solid, self.top, places=3)

    def test_sensitivity_grid_runs_and_stays_physical(self):
        rows = sensitivity()
        self.assertEqual(len(rows), 12)
        for row in rows:
            self.assertGreaterEqual(row["mantle_bottom_kg_m3"], row["mantle_top_kg_m3"])
            self.assertTrue(3150.0 < row["mantle_top_kg_m3"] < 3600.0, row)

    def test_crust_that_swallows_a_layer_is_refused(self):
        with self.assertRaises(ValueError):
            load_models(crust_thickness_km=300.0)


class TestPorousCrust(unittest.TestCase):
    R = 1737.4e3

    def test_zero_closure_is_uniform(self):
        shells = porous_crust_shells(self.R - 40e3, self.R, 2550.0, 2550.0, 0.0)
        self.assertEqual(len(shells), 1)
        self.assertEqual(shells[0].rho_in, 2550.0)

    def test_two_part_profile_matches_brute_force(self):
        shells = porous_crust_shells(self.R - 40e3, self.R, 2400.0, 2900.0, 15.0)
        self.assertEqual(len(shells), 2)
        n = 40000
        h = 40e3 / n
        brute = 0.0
        for k in range(n):
            depth = (k + 0.5) * h
            rho = 2400.0 + 500.0 * depth / 15e3 if depth < 15e3 else 2900.0
            r = self.R - depth
            brute += rho * 4.0 * math.pi * r**2 * h
        self.assertAlmostEqual(sum(s.mass() for s in shells) / brute, 1.0, places=7)

    def test_closure_below_moho_is_cut_at_moho(self):
        shells = porous_crust_shells(self.R - 40e3, self.R, 2400.0, 2900.0, 80.0)
        self.assertEqual(len(shells), 1)
        self.assertAlmostEqual(shells[0].rho_in, 2400.0 + 500.0 * 40.0 / 80.0, places=9)

    def test_scenarios_are_sourced(self):
        for scenario_id, row in load_crust_scenarios().items():
            self.assertTrue(row["source_id"].startswith("S-"), scenario_id)
            self.assertIn(row["confidence"], ("high", "medium", "low", "derived"), scenario_id)
            self.assertGreaterEqual(float(row["grain_density_kg_m3"]), float(row["surface_density_kg_m3"]))

    def test_solver_hits_targets_with_layered_crust(self):
        scenario = load_crust_scenarios()["han2014_close10_grain2800"]
        solved, _ = solve_linear_mantle(with_crust_scenario("weber2011", 40.0, scenario))
        s = summarize(solved)
        self.assertLess(abs(s["mass_misfit_pct"]), 1e-9)
        self.assertAlmostEqual(s["Is_over_MR2_at_1738km"], GRAIL_IS_OVER_MR2, places=10)

    def test_scenario_table_shape(self):
        rows = crust_scenario_table()
        self.assertEqual(len(rows), 3 * len(load_crust_scenarios()))
        for row in rows:
            self.assertTrue(2300.0 < row["crust_mean_density_kg_m3"] < 2950.0, row)


class TestScaffoldComparison(unittest.TestCase):
    def test_scaffold_summary(self):
        s = summarize(shells_from_scaffold())
        self.assertLess(abs(s["mass_misfit_pct"]), 1e-6)     # solved to the mass, so this is no test
        self.assertTrue(math.isfinite(s["Is_misfit_sigma"]))  # the moment of inertia IS a test


if __name__ == "__main__":
    unittest.main()
