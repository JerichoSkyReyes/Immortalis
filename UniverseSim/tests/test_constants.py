"""
Internal-consistency tests for the constants registry.

These cannot prove a value is right - only the primary database can do that
(OPEN_QUESTIONS Q1). What they CAN do is catch a transcription error in any
single entry, because the registry is over-determined: alpha, a_0, R_inf,
sigma_SB, the Rydberg energy, m_p/m_e and m_n - m_p are all algebraically
related to each other and to the exact SI constants. A mistyped digit in one
of them breaks a relation here.

Each tolerance is derived from the quoted uncertainties of the inputs, not
from a blanket "0.1%" rule (ROADMAP acceptance criteria).
"""

import math
import unittest

from immortalis import constants as K


class TestExactConstants(unittest.TestCase):
    def test_si_defining_constants_are_exact(self):
        for name in ("c", "h", "e", "k_B", "N_A"):
            self.assertEqual(K.get(name).std_uncertainty, 0.0, name)
            self.assertTrue(K.get(name).is_exact, name)

    def test_hbar(self):
        self.assertEqual(K.value("hbar"), K.value("h") / (2 * math.pi))

    def test_stefan_boltzmann_from_exact_constants(self):
        expect = (2 * math.pi ** 5 * K.value("k_B") ** 4
                  / (15 * K.value("h") ** 3 * K.value("c") ** 2))
        self.assertAlmostEqual(K.value("sigma_SB") / expect, 1.0, places=15)
        # cross-check against the CODATA printed value 5.670374419e-8
        self.assertAlmostEqual(K.value("sigma_SB") / 5.670374419e-8, 1.0, places=9)

    def test_radiation_constant(self):
        self.assertAlmostEqual(
            K.value("a_rad") / (4 * K.value("sigma_SB") / K.value("c")), 1.0,
            places=15)
        # printed value a = 7.565733e-16 J m^-3 K^-4
        self.assertAlmostEqual(K.value("a_rad") / 7.565733e-16, 1.0, places=6)


class TestOverdeterminedRelations(unittest.TestCase):
    """Relations that must hold between independently tabulated entries."""

    def test_alpha_and_its_inverse_agree(self):
        """alpha and alpha^-1 are tabulated separately and each is rounded to
        11 significant figures, so their product departs from 1 by a few
        units in the last place of the printed values (~4e-12 in practice).
        The tolerance is that rounding, not an arbitrary round number."""
        prod = K.value("alpha") * K.value("alpha_inverse")
        self.assertLess(abs(prod - 1.0), 1e-10)

    def test_bohr_radius_from_alpha_and_electron_mass(self):
        # a_0 = hbar / (alpha m_e c)
        a0 = K.value("hbar") / (K.value("alpha") * K.value("m_e") * K.value("c"))
        rel = abs(a0 / K.value("a_0") - 1.0)
        tol = 4 * math.sqrt(K.relative_uncertainty("alpha") ** 2
                            + K.relative_uncertainty("m_e") ** 2
                            + K.relative_uncertainty("a_0") ** 2)
        self.assertLess(rel, max(tol, 1e-12),
                        f"a_0 inconsistent at {rel:.2e} (tol {tol:.2e})")

    def test_rydberg_from_alpha_and_electron_mass(self):
        # R_inf = alpha^2 m_e c / (2 h)
        R = (K.value("alpha") ** 2 * K.value("m_e") * K.value("c")
             / (2 * K.value("h")))
        rel = abs(R / K.value("R_inf") - 1.0)
        tol = 4 * math.sqrt((2 * K.relative_uncertainty("alpha")) ** 2
                            + K.relative_uncertainty("m_e") ** 2
                            + K.relative_uncertainty("R_inf") ** 2)
        self.assertLess(rel, max(tol, 1e-12),
                        f"R_inf inconsistent at {rel:.2e} (tol {tol:.2e})")

    def test_rydberg_energy(self):
        # Ry = h c R_inf, expressed in eV
        Ry_J = K.value("h") * K.value("c") * K.value("R_inf")
        Ry_eV = Ry_J / K.value("eV")
        rel = abs(Ry_eV / K.value("Ry_eV") - 1.0)
        self.assertLess(rel, 1e-11, f"Rydberg energy inconsistent at {rel:.2e}")

    def test_proton_electron_mass_ratio(self):
        ratio = K.value("m_p") / K.value("m_e")
        rel = abs(ratio / K.value("m_p_over_m_e") - 1.0)
        tol = 4 * math.sqrt(K.relative_uncertainty("m_p") ** 2
                            + K.relative_uncertainty("m_e") ** 2
                            + K.relative_uncertainty("m_p_over_m_e") ** 2)
        self.assertLess(rel, max(tol, 1e-12),
                        f"m_p/m_e inconsistent at {rel:.2e} (tol {tol:.2e})")

    def test_mass_kg_and_MeV_entries_agree(self):
        """kg and MeV/c^2 entries for the same particle must be consistent."""
        MeV = 1e6 * K.value("eV") / K.value("c") ** 2
        for kg_name, mev_name in (("m_e", "m_e_MeV"), ("m_p", "m_p_MeV"),
                                  ("m_n", "m_n_MeV")):
            rel = abs(K.value(kg_name) / (K.value(mev_name) * MeV) - 1.0)
            self.assertLess(rel, 1e-9,
                            f"{kg_name} vs {mev_name} inconsistent at {rel:.2e}")

    def test_neutron_proton_mass_difference(self):
        """Q_np drives the n/p ratio at weak freeze-out and hence Y_p."""
        q = K.value("m_n_MeV") - K.value("m_p_MeV")
        self.assertAlmostEqual(q, K.value("Q_np_MeV"), places=10)
        # independent literature value quoted in the project research doc
        self.assertAlmostEqual(q, 1.293332, places=5)

    def test_epsilon0_reproduces_coulomb_constant(self):
        # alpha = e^2 / (4 pi eps0 hbar c) must round-trip
        alpha = (K.value("e") ** 2
                 / (4 * math.pi * K.value("epsilon_0")
                    * K.value("hbar") * K.value("c")))
        self.assertAlmostEqual(alpha / K.value("alpha"), 1.0, places=13)

    def test_higgs_vev_from_fermi_constant(self):
        # v = (sqrt(2) G_F)^(-1/2), G_F in GeV^-2
        v = (math.sqrt(2.0) * K.value("G_F_over_hbarc3")) ** -0.5
        rel = abs(v / K.value("higgs_vev_GeV") - 1.0)
        self.assertLess(rel, 1e-4, f"Higgs vev inconsistent at {rel:.2e}")


class TestPlanckUnits(unittest.TestCase):
    def test_planck_length_time_mass(self):
        hbar, G, c = K.value("hbar"), K.value("G"), K.value("c")
        self.assertAlmostEqual(
            K.value("l_Planck") / math.sqrt(hbar * G / c ** 3), 1.0, places=14)
        self.assertAlmostEqual(
            K.value("t_Planck") / (K.value("l_Planck") / c), 1.0, places=14)
        self.assertAlmostEqual(
            K.value("m_Planck") / math.sqrt(hbar * c / G), 1.0, places=14)

    def test_planck_values_match_codata_printed(self):
        for name, printed, places in (("l_Planck", 1.616255e-35, 6),
                                      ("t_Planck", 5.391247e-44, 6),
                                      ("m_Planck", 2.176434e-8, 6),
                                      ("T_Planck", 1.416784e32, 6)):
            self.assertAlmostEqual(K.value(name) / printed, 1.0, places=places,
                                   msg=name)

    def test_planck_uncertainty_is_dominated_by_G(self):
        """Half the relative uncertainty of G, because of the square root."""
        for name in ("l_Planck", "t_Planck", "m_Planck"):
            self.assertAlmostEqual(
                K.relative_uncertainty(name)
                / (0.5 * K.relative_uncertainty("G")), 1.0, places=6, msg=name)

    def test_reduced_planck_mass(self):
        self.assertAlmostEqual(
            K.value("M_Planck_reduced_GeV")
            / (K.value("E_Planck_GeV") / math.sqrt(8 * math.pi)), 1.0, places=14)
        self.assertAlmostEqual(
            K.value("M_Planck_reduced_GeV") / 2.435e18, 1.0, places=3)


class TestProvenanceDiscipline(unittest.TestCase):
    def test_every_non_exact_entry_has_a_source(self):
        for name, c in K.REGISTRY.items():
            self.assertTrue(c.source.strip(), f"{name} has no source")
            self.assertTrue(c.unit.strip(), f"{name} has no unit")

    def test_measured_entries_carry_an_uncertainty(self):
        missing = [n for n, c in K.REGISTRY.items()
                   if c.status == K.MEASURED and c.std_uncertainty == 0.0]
        self.assertEqual(missing, [],
                         f"MEASURED entries without an uncertainty: {missing}")

    def test_G_is_the_worst_known_CODATA_constant(self):
        """G is the worst-known of the CODATA fundamental constants.

        The claim is specifically about CODATA entries. PDG particle masses
        are far less precisely known (m_H to 9e-4, m_top to 2e-3) but they
        are measurements of particle properties, not fundamental constants,
        so they are excluded rather than allowed to falsify the statement.
        """
        self.assertAlmostEqual(K.relative_uncertainty("G") / 2.2e-5, 1.0, places=1)
        for name, c in K.REGISTRY.items():
            if (c.status == K.MEASURED and name != "G"
                    and "CODATA22" in c.source and "PDG" not in c.source):
                self.assertLessEqual(
                    c.relative_uncertainty, K.relative_uncertainty("G"),
                    f"{name} is now less well known than G - check the entry")

    def test_pdg_masses_are_less_precise_than_codata_constants(self):
        """Records the contrast, so the exclusion above is not a loophole."""
        self.assertGreater(K.relative_uncertainty("m_H_GeV"),
                           K.relative_uncertainty("G"))
        self.assertLess(K.relative_uncertainty("m_e"),
                        K.relative_uncertainty("G"))

    def test_disputed_entries_record_their_alternatives(self):
        for name, c in K.REGISTRY.items():
            if c.status == K.DISPUTED:
                self.assertTrue(c.alternatives,
                                f"{name} is DISPUTED but lists no alternatives")

    def test_neutron_lifetime_puzzle_is_represented(self):
        tau = K.get("tau_n")
        self.assertEqual(tau.status, K.DISPUTED)
        beam = tau.alternatives["beam_NIST_BL1_2013"]
        bottle = tau.alternatives["bottle_UCNtau_2021"]
        self.assertGreater(beam - bottle, 8.0)
        self.assertLess(beam - bottle, 12.0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
