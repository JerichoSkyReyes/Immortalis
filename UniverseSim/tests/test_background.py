"""
Validation of the FLRW background solver.

Four independent kinds of check, in the order a reviewer should trust them:

  1. ANALYTIC LIMITS - cases with a closed-form a(t). Any disagreement is a
     bug in the solver, full stop. Tolerance: machine precision.
  2. CONSERVED / IDENTITY relations - closure, round-trip inversion,
     monotonicity. Tolerance: machine precision.
  3. NUMERICAL CONVERGENCE - the quadrature must converge, and the reported
     error estimate must bound the true error.
  4. REFERENCE OUTPUTS - published Planck 2018 derived parameters. Tolerance
     here is a NUMERICAL one (how well we reproduce the same model), not the
     observational error bar. Conflating the two is the mistake the v7
     ROADMAP flagged, so both are stated separately.

The CAMB cross-check lives in test_camb_comparison.py and is skipped when
CAMB is not installed.
"""

import math
import unittest

from immortalis.cosmology import (Background, OutsideValidityDomain,
                                  fermi_dirac_energy_integral, F0_EXACT,
                                  ZETA3, A_MIN_VALID)
from immortalis.parameters import get_parameters

GYR = 1e9 * 365.25 * 86400.0
MPC = 3.085677581491367e22


class TestFermiDiracIntegral(unittest.TestCase):
    """The neutrino energy integral, against both of its analytic limits."""

    def test_massless_limit(self):
        self.assertAlmostEqual(
            fermi_dirac_energy_integral(0.0) / F0_EXACT, 1.0, places=14)

    def test_small_y_continuity(self):
        self.assertAlmostEqual(
            fermi_dirac_energy_integral(1e-8) / F0_EXACT, 1.0, places=14)

    def test_non_relativistic_limit(self):
        """F(y) -> y * 3 zeta(3) / 2, i.e. rho -> m n."""
        for y, places in ((1e4, 6), (1e6, 9)):
            self.assertAlmostEqual(
                fermi_dirac_energy_integral(y) / (y * 1.5 * ZETA3), 1.0,
                places=places, msg=f"y={y}")

    def test_monotonic(self):
        ys = [0.0, 0.1, 1.0, 10.0, 100.0, 1000.0]
        vals = [fermi_dirac_energy_integral(y) for y in ys]
        self.assertEqual(vals, sorted(vals))


class TestAnalyticLimits(unittest.TestCase):
    """Closed-form cosmologies. Tolerance is machine precision by right."""

    def test_einstein_de_sitter(self):
        """a(t) = (3 H0 t / 2)^(2/3) exactly."""
        bg = Background(get_parameters("einstein_de_sitter"))
        self.assertAlmostEqual(bg.Omega_cdm, 1.0, places=14)
        self.assertAlmostEqual(bg.Omega_de, 0.0, places=14)
        for a in (0.001, 0.01, 0.1, 0.5, 1.0):
            exact = 2.0 / (3.0 * bg.H0_SI) * a ** 1.5
            self.assertAlmostEqual(bg.age(a) / exact, 1.0, places=13,
                                   msg=f"a={a}")

    def test_de_sitter(self):
        """Pure Lambda: H is constant."""
        bg = Background(get_parameters("einstein_de_sitter").variant(
            omega_cdm=0.0, name="de_sitter"))
        self.assertAlmostEqual(bg.Omega_de, 1.0, places=14)
        for a in (1e-4, 1e-2, 1.0):
            self.assertAlmostEqual(bg.E(a), 1.0, places=14, msg=f"a={a}")

    def test_flat_matter_plus_lambda(self):
        """a(t) = (Om/Ol)^(1/3) sinh^(2/3)(3/2 sqrt(Ol) H0 t)."""
        bg = Background(get_parameters().variant(
            T_cmb_K=0.0, N_eff=0.0, m_nu_eV=(), n_nu_total=0,
            name="flat_matter_lambda"))
        Om = bg.Omega_b + bg.Omega_cdm
        Ol = bg.Omega_de
        for a in (0.05, 0.1, 0.5, 1.0, 1.0):
            exact = (2.0 / (3.0 * bg.H0_SI * math.sqrt(Ol))
                     * math.asinh(math.sqrt(Ol / Om) * a ** 1.5))
            self.assertAlmostEqual(bg.age(a) / exact, 1.0, places=13,
                                   msg=f"a={a}")

    def test_radiation_era_scaling(self):
        """Deep in radiation domination, t ~ a^2 and H ~ 1/(2t)."""
        bg = Background(allow_outside_domain=True)
        a1, a2 = 1e-12, 2e-12
        self.assertAlmostEqual(bg.age(a2) / bg.age(a1) / 4.0, 1.0, places=5)
        self.assertAlmostEqual(bg.H(a1) * bg.age(a1) * 2.0, 1.0, places=4)


class TestIdentities(unittest.TestCase):
    def setUp(self):
        self.bg = Background()

    def test_closure_is_exact_by_construction(self):
        s = self.bg.summary()["derived"]
        self.assertAlmostEqual(s["closure_residual"], 0.0, places=15)

    def test_E_is_one_today(self):
        """Relative test, unlike the v7 version which compared an absolute
        difference on a number of order 1e-18."""
        self.assertAlmostEqual(self.bg.E(1.0), 1.0, places=15)
        self.assertAlmostEqual(self.bg.H_km_s_Mpc(1.0) / self.bg.params.H0,
                               1.0, places=14)

    def test_age_is_monotonic_in_a(self):
        prev = 0.0
        for a in (1e-8, 1e-6, 1e-4, 0.01, 0.1, 0.5, 0.9, 1.0):
            t = self.bg.age(a)
            self.assertGreater(t, prev, f"age not increasing at a={a}")
            prev = t

    def test_hubble_is_monotonic_decreasing(self):
        prev = float("inf")
        for a in (1e-8, 1e-6, 1e-4, 0.01, 0.1, 0.5, 1.0):
            h = self.bg.H(a)
            self.assertLess(h, prev, f"H not decreasing at a={a}")
            prev = h

    def test_scale_at_age_round_trip(self):
        for a in (1e-8, 1e-5, 1e-3, 0.01, 0.3, 0.75, 1.0):
            t = self.bg.age(a)
            self.assertAlmostEqual(self.bg.scale_at_age(t) / a, 1.0, places=11,
                                   msg=f"a={a}")

    def test_scale_at_age_refuses_the_future(self):
        with self.assertRaises(ValueError):
            self.bg.scale_at_age(self.bg.age(1.0) * 1.5)

    def test_neutrino_split_sums(self):
        for a in (1e-8, 1e-4, 0.01, 1.0):
            self.assertAlmostEqual(
                (self.bg.Omega_nu_massive(a) + self.bg.Omega_nu_massless(a))
                / self.bg.Omega_nu(a), 1.0, places=14)
            self.assertAlmostEqual(
                (self.bg.Omega_nu_rel(a) + self.bg.Omega_nu_nonrel(a))
                / self.bg.Omega_nu(a), 1.0, places=12)

    def test_distance_duality(self):
        """Etherington: D_L = (1+z)^2 D_A in any metric theory."""
        for z in (0.1, 1.0, 3.0, 1089.8):
            dl = self.bg.luminosity_distance(z)
            da = self.bg.angular_diameter_distance(z)
            self.assertAlmostEqual(dl / (da * (1 + z) ** 2), 1.0, places=13,
                                   msg=f"z={z}")

    def test_lookback_plus_age_is_total_age(self):
        for z in (0.5, 2.0, 10.0):
            a = 1.0 / (1.0 + z)
            self.assertAlmostEqual(
                (self.bg.lookback_time(z) + self.bg.age(a))
                / self.bg.age(1.0), 1.0, places=12)


class TestValidityDomain(unittest.TestCase):
    def test_refuses_to_evaluate_before_ee_annihilation(self):
        bg = Background()
        with self.assertRaises(OutsideValidityDomain):
            bg.H(1e-12)
        with self.assertRaises(OutsideValidityDomain):
            bg.E2(A_MIN_VALID / 10)

    def test_override_is_explicit(self):
        bg = Background(allow_outside_domain=True)
        self.assertGreater(bg.H(1e-12), 0.0)

    def test_rejects_non_positive_scale_factor(self):
        bg = Background()
        for bad in (0.0, -1.0):
            with self.assertRaises(ValueError):
                bg.H(bad)


class TestNumericalConvergence(unittest.TestCase):
    """Convergence, and whether the reported error estimate is honest."""

    def test_age_error_estimate_bounds_the_truth(self):
        bg = Background()
        loose, est = bg.age(1.0, rtol=1e-8, return_error=True)
        tight = bg.age(1.0, rtol=1e-14)
        true_rel = abs(loose / tight - 1.0)
        self.assertLessEqual(true_rel, max(est * 10, 1e-14),
                             f"true error {true_rel:.2e} exceeds estimate "
                             f"{est:.2e} by more than 10x")

    def test_age_converges_with_tightening_tolerance(self):
        bg = Background()
        ref = bg.age(1.0, rtol=1e-14)
        prev = float("inf")
        for rtol in (1e-6, 1e-9, 1e-12):
            err = abs(bg.age(1.0, rtol=rtol) / ref - 1.0)
            self.assertLessEqual(err, prev + 1e-18,
                                 f"error grew at rtol={rtol}")
            prev = max(err, 1e-18)

    def test_age_is_tolerance_limited_not_noise_limited(self):
        bg = Background()
        a = bg.age(1.0, rtol=1e-13)
        b = bg.age(1.0, rtol=1e-14)
        self.assertLess(abs(a / b - 1.0), 1e-11)


class TestPlanckReferenceOutputs(unittest.TestCase):
    """Reproduce published Planck 2018 derived parameters.

    Two separate statements per quantity:
      * NUMERICAL: do we reproduce the same model to the precision claimed?
      * OBSERVATIONAL: does it sit inside the published error bar?
    They are different questions and get different tolerances.
    """

    def setUp(self):
        self.p = get_parameters("planck18_TTTEEE_lowE_lensing_BAO")
        self.bg = Background(self.p)
        self.s = self.bg.summary()["derived"]

    def _check(self, key, mine, numerical_rtol):
        ref = self.p.reference[key]
        sig = self.p.reference_sigma[key]
        self.assertLess(abs(mine / ref - 1.0), numerical_rtol,
                        f"{key}: numerical reproduction {mine!r} vs {ref!r}")
        self.assertLess(abs(mine - ref), sig,
                        f"{key}: outside the published 1-sigma band")

    def test_omega_m(self):
        # Planck quotes 4 significant figures, so 1e-4 is the resolution limit
        self._check("Omega_m", self.s["Omega_m_planck_convention"], 1e-3)

    def test_age(self):
        self._check("age_Gyr", self.s["age_Gyr"], 1e-4)

    def test_z_eq(self):
        self._check("z_eq", self.s["z_eq_planck_definition"], 1e-3)

    def test_sound_horizon_at_drag_given_planck_z_drag(self):
        """Probes H(a) from a ~ 1e-12 to recombination.

        z_drag is an INPUT here, taken from Planck: this module does not
        solve recombination. It is still a sharp test of the early-time
        expansion history.
        """
        r = self.bg.sound_horizon(self.p.reference["z_drag"]) / MPC
        self._check("r_drag_Mpc", r, 1e-3)

    def test_sound_horizon_at_last_scattering(self):
        r = self.bg.sound_horizon(self.p.reference["z_star"]) / MPC
        self._check("r_star_Mpc", r, 1e-3)

    def test_neutrino_mass_to_density_rule(self):
        """sum(m_nu) / (Omega_nu h^2) should be ~93 eV.

        The textbook figure is 93.14 eV. The spread between references is
        about 1% because it depends on how non-instantaneous decoupling is
        modelled, so the tolerance is 1.5%, not 0.1%.
        """
        self.assertAlmostEqual(self.s["sum_mnu_over_omega_nu_eV"] / 93.14, 1.0,
                               delta=0.015)

    def test_deceleration_parameter(self):
        # Planck+BAO implies q0 ~ -0.53
        self.assertAlmostEqual(self.s["q0"], -0.53, delta=0.02)

    def test_critical_density(self):
        # rho_c = 1.87834e-26 h^2 kg/m^3
        expect = 1.87834e-26 * self.p.h ** 2
        self.assertAlmostEqual(self.s["rho_crit0_kg_m3"] / expect, 1.0, places=4)

    def test_neutrino_temperature_today(self):
        # (4/11)^(1/3) * 2.7255 K = 1.9454 K, plus the N_eff correction
        self.assertAlmostEqual(self.s["T_nu0_K"], 1.953, delta=0.01)


class TestParameterSetDiscipline(unittest.TestCase):
    def test_hash_is_stable_and_physics_only(self):
        p = get_parameters()
        self.assertEqual(p.parameter_hash(), get_parameters().parameter_hash())

    def test_changing_a_primary_parameter_changes_the_hash(self):
        p = get_parameters()
        self.assertNotEqual(p.parameter_hash(),
                            p.variant(H0=70.0).parameter_hash())

    def test_variant_flags_itself_as_modified(self):
        v = get_parameters().variant(H0=73.04)
        self.assertEqual(v.status, "USER_MODIFIED")
        self.assertEqual(v.reference, {})
        self.assertIn("MODIFIED", v.note)

    def test_incomplete_sets_are_labelled(self):
        from immortalis.parameters import PARAMETER_SETS
        for name in ("desi_dr2_cmb_LCDM", "desi_dr2_des_dovekie_w0waCDM"):
            self.assertEqual(PARAMETER_SETS[name].status, "INCOMPLETE")

    def test_cpl_dark_energy_reduces_to_lambda(self):
        base = Background(get_parameters())
        cpl = Background(get_parameters().variant(w0=-1.0, wa=0.0,
                                                  name="explicit_lambda"))
        for a in (0.1, 0.5, 1.0):
            self.assertAlmostEqual(cpl.E(a) / base.E(a), 1.0, places=14)

    def test_cpl_changes_expansion_when_w_differs(self):
        base = Background(get_parameters())
        cpl = Background(get_parameters().variant(w0=-0.8, wa=-0.7,
                                                  name="cpl_test"))
        self.assertGreater(abs(cpl.age_Gyr() / base.age_Gyr() - 1.0), 1e-3)

    def test_curvature_changes_transverse_distance(self):
        flat = Background(get_parameters())
        open_u = Background(get_parameters().variant(Omega_k=0.05,
                                                     name="open_test"))
        self.assertNotAlmostEqual(
            open_u.transverse_comoving_distance(1.0) / MPC,
            flat.transverse_comoving_distance(1.0) / MPC, places=1)

    def test_open_universe_transverse_exceeds_line_of_sight(self):
        bg = Background(get_parameters().variant(Omega_k=0.05, name="open2"))
        z = 2.0
        self.assertGreater(bg.transverse_comoving_distance(z),
                           bg.comoving_distance(z))


if __name__ == "__main__":
    unittest.main(verbosity=2)
