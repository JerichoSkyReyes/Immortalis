"""Checks against accepted values. Run:  python3 -m unittest discover -s tests -t .

Tolerances come from the precision of the reference numbers, not from what the code
happens to output. If a test fails, find out why before widening a tolerance, and
record the reason in CHANGELOG.md.
"""

import math
import unittest

from worldsim.atoms import atoms_by_zone, total_atoms, totals_by_element
from worldsim.bodies import build_earth, build_moon, build_moon_independent
from worldsim.interior_check import run as interior_band
from worldsim.composition import (
    derive_core,
    load_elements,
    load_zones,
    molar_mass,
    parse_formula,
)
from worldsim.constants import (
    EARTH_C_OVER_MR2,
    G,
    GM_EARTH_M3_S2,
    GM_MOON_M3_S2,
    GM_MOON_SIGMA_M3_S2,
    M_EARTH_KG,
    M_MOON_KG,
    M_MOON_LEGACY_KG,
    M_MOON_NASA_FACTSHEET_KG,
    MOON_MEAN_DENSITY_REF_KG_M3,
    MOON_MEAN_DENSITY_REF_SIGMA_KG_M3,
    R_MOON_M,
    R_MOON_SIGMA_M,
    mass_from_gm,
    surface_gravity_from_gm,
    MOON_C_OVER_MR2,
    MOON_I_MR2_GRAIL,
    MOON_I_MR2_GRAIL_SIGMA,
    MOON_MEAN_DENSITY_GRAIL_KG_M3,
    MOON_MEAN_DENSITY_GRAIL_SIGMA_KG_M3,
    R_MOON_LOLA_M,
    moon_i_mr2_grail_at,
    MOON_SIDEREAL_PERIOD_DAYS,
    PREM_CENTRAL_PRESSURE_GPA,
    R_EARTH_M,
)
from worldsim.earthmoon import barycenter_from_earth_centre_m, orbital_period_days
from worldsim.hemispheres import grid_cells, hemisphere_report, in_hemisphere
from worldsim.moonbase import overburden_kpa, shield_depth_m

ELEMENTS = load_elements()
ZONES = load_zones(ELEMENTS)
EARTH = build_earth()
MOON = build_moon()
MOON_INDEPENDENT = build_moon_independent()
INTERIOR_BAND = interior_band()


class TestFormulas(unittest.TestCase):
    def test_parse(self):
        self.assertEqual(parse_formula("Al2O3"), {"Al": 2, "O": 3})
        self.assertEqual(parse_formula("CO2"), {"C": 1, "O": 2})

    def test_bad_formula(self):
        with self.assertRaises(ValueError):
            parse_formula("al2o3")

    def test_water_molar_mass(self):
        self.assertAlmostEqual(molar_mass("H2O", ELEMENTS), 18.015, places=2)


class TestComposition(unittest.TestCase):
    def test_zones_tracked_close_to_one(self):
        for zone in ("earth_bulk", "earth_mantle", "earth_core", "earth_ocean", "earth_atmosphere"):
            self.assertGreater(ZONES[zone]["tracked"], 0.996, zone)
            self.assertLessEqual(ZONES[zone]["tracked"], 1.0000001, zone)

    def test_oxide_conversion_stays_at_or_below_100_percent(self):
        for zone in ("moon_crust", "moon_mantle", "moon_core"):
            self.assertLessEqual(ZONES[zone]["tracked"], 1.0000001, zone)
            self.assertGreater(ZONES[zone]["tracked"], 0.95, zone)

    def test_core_is_mostly_iron_and_nickel(self):
        core = ZONES["earth_core"]["fractions"]
        self.assertGreater(core["Fe"] + core["Ni"], 0.88)

    def test_derive_core_mass_balance(self):
        bulk, mantle = {"A": 0.5, "B": 0.5}, {"A": 0.25, "B": 0.75}
        core, clamped = derive_core(bulk, mantle, 0.5)
        self.assertAlmostEqual(core["A"], 0.75)
        self.assertAlmostEqual(core["B"], 0.25)
        self.assertEqual(clamped, [])

    def test_derive_core_order_follows_inputs(self):
        # A set here made the Earth core rows come out in a new order on every run.
        bulk, mantle = {"B": 0.4, "A": 0.4, "C": 0.2}, {"B": 0.3, "A": 0.3, "D": 0.1}
        core, _ = derive_core(bulk, mantle, 0.5)
        self.assertEqual(list(core), ["B", "A", "C"])

    def test_derive_core_clamps_negative_and_renormalises(self):
        bulk, mantle = {"A": 0.9, "B": 0.1}, {"A": 0.7, "B": 0.3}
        core, clamped = derive_core(bulk, mantle, 0.5)  # B would be -0.1
        self.assertEqual(clamped, ["B"])
        self.assertNotIn("B", core)
        self.assertAlmostEqual(core["A"], 1.0)


class TestEarth(unittest.TestCase):
    def test_mass(self):
        self.assertLess(abs(EARTH.solid_mass / M_EARTH_KG - 1.0), 0.005)

    def test_surface_gravity(self):
        self.assertAlmostEqual(EARTH.surface_gravity, 9.82, delta=0.02)

    def test_central_pressure(self):
        self.assertAlmostEqual(EARTH.central_pressure / 1e9, PREM_CENTRAL_PRESSURE_GPA, delta=3.0)

    def test_moment_of_inertia_factor(self):
        self.assertAlmostEqual(EARTH.c_over_mr2(), EARTH_C_OVER_MR2, delta=0.005)

    def test_core_mass_fraction(self):
        zones = EARTH.zone_masses()
        fraction = zones["earth_core"] / EARTH.solid_mass
        self.assertTrue(0.32 < fraction < 0.33, fraction)

    def test_atmosphere_surface_pressure(self):
        # mass of air column over one square metre times g, in kPa
        mass = EARTH.layer_masses()["atmosphere"]
        pressure_kpa = mass / (4 * math.pi * R_EARTH_M**2) * EARTH.surface_gravity / 1000
        self.assertAlmostEqual(pressure_kpa, 101.3, delta=5.0)

    def test_ocean_base_pressure(self):
        pressure_mpa = EARTH.pressure_at(6.368e6) / 1e6
        self.assertAlmostEqual(pressure_mpa, 30.0, delta=1.5)  # about 3 km of water

    def test_gravity_zero_at_centre_and_peaks_near_core_boundary(self):
        self.assertEqual(EARTH.gravity_at(0.0), 0.0)
        self.assertGreater(EARTH.gravity_at(3.48e6), EARTH.gravity_at(R_EARTH_M))

    def test_mass_within_is_monotonic(self):
        values = [EARTH.mass_within(r * 1e5) for r in range(1, 64)]
        self.assertEqual(values, sorted(values))


class TestAtoms(unittest.TestCase):
    TABLE = atoms_by_zone(EARTH, ZONES, ELEMENTS)

    def test_total_atoms_order_of_magnitude(self):
        total = total_atoms(self.TABLE)
        self.assertTrue(1.0e50 < total < 1.6e50, total)

    def test_bulk_iron_fraction_matches_published_bulk_earth(self):
        totals = totals_by_element(self.TABLE)
        tracked = sum(z["mass_kg"] for z in self.TABLE.values())
        iron = totals["Fe"]["mass_kg"] / tracked
        self.assertAlmostEqual(iron, 0.326, delta=0.015)

    def test_bulk_oxygen_fraction_matches_published_bulk_earth(self):
        totals = totals_by_element(self.TABLE)
        tracked = sum(z["mass_kg"] for z in self.TABLE.values())
        self.assertAlmostEqual(totals["O"]["mass_kg"] / tracked, 0.297, delta=0.015)

    def test_atoms_equal_mass_over_molar_mass(self):
        data = self.TABLE["earth_core"]["elements"]["Fe"]
        expected = data["mass_kg"] * 1000 / ELEMENTS["Fe"]["molar_mass"] * 6.02214076e23
        self.assertAlmostEqual(data["atoms"] / expected, 1.0, places=12)


class TestHemispheres(unittest.TestCase):
    CELLS = grid_cells(10.0, 10.0)

    def test_solid_angles_sum_to_4pi(self):
        self.assertAlmostEqual(sum(c["solid_angle_sr"] for c in self.CELLS), 4 * math.pi, places=9)

    def test_each_hemisphere_is_half(self):
        for spec in ("north", "south", "east", "west", ("pole", 47.2, -1.6), ("pole", 0.0, 0.0)):
            report = hemisphere_report(self.CELLS, spec, 1.0, 1.0)
            self.assertAlmostEqual(report["area_fraction"], 0.5, delta=0.02, msg=str(spec))

    def test_opposite_poles_partition_the_sphere(self):
        for cell in self.CELLS:
            self.assertNotEqual(
                in_hemisphere(cell, ("pole", 30.0, 40.0)),
                in_hemisphere(cell, ("pole", -30.0, -140.0)),
            )


class TestReferenceConstants(unittest.TestCase):
    """T3: masses come from JPL GM divided by CODATA G."""

    def test_moon_mass_is_gm_over_g(self):
        self.assertAlmostEqual(M_MOON_KG / (GM_MOON_M3_S2 / G), 1.0, places=12)
        self.assertAlmostEqual(M_MOON_KG / 7.34578907e22, 1.0, places=8)

    def test_moon_mass_uncertainty_dominated_by_g(self):
        _, sigma = mass_from_gm(GM_MOON_M3_S2, GM_MOON_SIGMA_M3_S2)
        self.assertAlmostEqual(sigma / 1e18, 1.65, delta=0.01)

    def test_moon_mass_agrees_with_nasa_factsheet_rounding(self):
        # Fact sheet gives 0.07346e24 kg: four significant figures, so +/- 0.00005e24.
        self.assertLess(abs(M_MOON_KG - M_MOON_NASA_FACTSHEET_KG), 0.0005e22)

    def test_legacy_mass_is_recorded_as_different(self):
        self.assertAlmostEqual(1.0 - M_MOON_LEGACY_KG / M_MOON_KG, 0.000516, delta=0.000002)

    def test_moon_gravity_from_gm(self):
        g, sigma = surface_gravity_from_gm(GM_MOON_M3_S2, R_MOON_M, GM_MOON_SIGMA_M3_S2, R_MOON_SIGMA_M)
        self.assertAlmostEqual(g, 1.624219, places=6)
        self.assertAlmostEqual(sigma, 0.000187, delta=0.000002)

    def test_moon_mean_density_matches_jpl(self):
        rho = M_MOON_KG / (4.0 / 3.0 * math.pi * R_MOON_M**3)
        self.assertLess(abs(rho - MOON_MEAN_DENSITY_REF_KG_M3), 2 * MOON_MEAN_DENSITY_REF_SIGMA_KG_M3)

    def test_earth_mass_matches_nasa_factsheet(self):
        # Earth fact sheet: 5.9722e24 kg, four decimals in 1e24 kg.
        self.assertLess(abs(M_EARTH_KG - 5.9722e24), 0.00005e24)
        self.assertAlmostEqual(M_EARTH_KG * G / GM_EARTH_M3_S2, 1.0, places=12)


class TestMoon(unittest.TestCase):
    def test_mass_matches_target(self):
        self.assertAlmostEqual(MOON.solid_mass / M_MOON_KG, 1.0, places=9)

    def test_surface_gravity(self):
        self.assertAlmostEqual(MOON.surface_gravity, 1.62, delta=0.02)

    def test_surface_gravity_matches_gm_over_r2(self):
        # Integrated model mass is closed to GM/G, so g must equal GM/R^2 closely.
        expected, _ = surface_gravity_from_gm(GM_MOON_M3_S2, R_MOON_M)
        self.assertAlmostEqual(MOON.surface_gravity / expected, 1.0, places=6)

    def test_solved_mantle_density_is_physical(self):
        density = next(l.p[0] for l in MOON.layers if l.name == "mantle")
        self.assertTrue(3200 < density < 3500, density)

    def test_central_pressure_range(self):
        self.assertTrue(3.0 < MOON.central_pressure / 1e9 < 7.0)

    def test_moment_of_inertia_factor(self):
        self.assertAlmostEqual(MOON.c_over_mr2(), MOON_C_OVER_MR2, delta=0.01)


class TestMoonIndependent(unittest.TestCase):
    """T15: a Moon with nothing fitted, compared with measurements.

    Tolerances are the model's own 95% band from interior_check.run(), not a
    chosen percentage. The band is wide (about 3%) because the mantle density
    spread is assumed; narrowing it is task T15b.
    """

    def test_no_layer_is_solved(self):
        self.assertTrue(all(l.model != "solve" for l in MOON_INDEPENDENT.layers))

    def test_layers_match_fitted_moon_geometry(self):
        geom = lambda body: [(l.name, l.r_in, l.r_out) for l in body.layers]
        self.assertEqual(geom(MOON_INDEPENDENT), geom(MOON))

    def test_integrated_mass_inside_own_band(self):
        lo, mid, hi = INTERIOR_BAND["mass_ratio"]
        self.assertLess(lo, 1.0)
        self.assertGreater(hi, 1.0)
        # Shell-sum Body and analytic band agree on the central value.
        self.assertAlmostEqual(MOON_INDEPENDENT.solid_mass / M_MOON_KG, mid, delta=0.002)

    def test_integrated_mass_within_one_percent(self):
        # Recorded result 2026-12-12: 0.99492 (0.51% light). A change past 1% means the inputs moved.
        self.assertAlmostEqual(MOON_INDEPENDENT.solid_mass / M_MOON_KG, 1.0, delta=0.01)

    def test_grail_moment_of_inertia_inside_band(self):
        lo, _mid, hi = INTERIOR_BAND["i_mr2"]
        self.assertTrue(lo < moon_i_mr2_grail_at(R_MOON_M) < hi)

    def test_band_is_reproducible(self):
        self.assertEqual(interior_band(n=200)["mass_ratio"], interior_band(n=200)["mass_ratio"])


class TestMoonGrailReferences(unittest.TestCase):
    def test_moi_rescaling_matches_paper(self):
        # Williams 2014 quotes 0.393112 +/- 0.000012 at the LOLA radius 1737.151 km.
        self.assertAlmostEqual(moon_i_mr2_grail_at(R_MOON_LOLA_M), 0.393112, delta=MOON_I_MR2_GRAIL_SIGMA)

    def test_grail_mean_density_with_lola_radius(self):
        rho = M_MOON_KG / (4.0 / 3.0 * math.pi * R_MOON_LOLA_M**3)
        self.assertLess(abs(rho - MOON_MEAN_DENSITY_GRAIL_KG_M3), 2 * MOON_MEAN_DENSITY_GRAIL_SIGMA_KG_M3)

    def test_radius_sources_disagree_on_record(self):
        # JPL 1737.4 +/- 0.1 km vs LOLA 1737.151 km: 2.5 sigma apart (task T3d). Not hidden.
        self.assertAlmostEqual((R_MOON_M - R_MOON_LOLA_M) / R_MOON_SIGMA_M, 2.49, delta=0.01)

    def test_crust_inside_grail_range(self):
        crust = next(l for l in MOON.layers if l.name == "crust")
        self.assertTrue(34e3 <= crust.r_out - crust.r_in <= 43e3)
        self.assertEqual(crust.p[0], 2550)

    def test_fitted_moon_moi_vs_grail(self):
        # The whole-body value remains available. Only the solid numerator compares with GRAIL.
        self.assertAlmostEqual(MOON.c_over_mr2(), 0.39371, delta=0.00001)
        gap = MOON.solid_moon_inertia() / (M_MOON_KG * R_MOON_M**2) - moon_i_mr2_grail_at(R_MOON_M)
        self.assertAlmostEqual(gap, 0.000593, delta=0.00001)


class TestEarthMoon(unittest.TestCase):
    def test_orbital_period(self):
        period = orbital_period_days(EARTH.solid_mass, MOON.solid_mass)
        self.assertAlmostEqual(period, MOON_SIDEREAL_PERIOD_DAYS, delta=0.2)

    def test_barycentre_is_inside_earth(self):
        km = barycenter_from_earth_centre_m(EARTH.solid_mass, MOON.solid_mass) / 1000
        self.assertAlmostEqual(km, 4670, delta=60)
        self.assertLess(km, 6371)


class TestMoonBase(unittest.TestCase):
    def test_shield_depth(self):
        self.assertAlmostEqual(shield_depth_m(1734.0, 20.0), 0.1153, places=3)

    def test_regolith_cover_does_not_hold_air_in(self):
        self.assertLess(overburden_kpa(3.0, MOON.surface_gravity), 101.3)


if __name__ == "__main__":
    unittest.main()
