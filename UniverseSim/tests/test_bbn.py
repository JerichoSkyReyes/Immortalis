"""Tests of the nucleosynthesis solver (immortalis/bbn.py).

The first groups check what the physics fixes on its own: the closed form of
the Born neutron-decay integral, detailed balance of the weak rates, entropy
conservation without neutrino heating, nuclear statistical equilibrium and
baryon-number conservation. The last group reads the stored evidence of
validation/bbn_check.py (runs/bbn_check.json).
"""

from functools import lru_cache
import json
import math
from pathlib import Path
import unittest

from immortalis import bbn as B
from immortalis.bbn import BBN, NUCLIDES, REACTIONS, fermi_function, lambda0

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "bbn_check.json"
G_A_PRIMAT, F_WM_PRIMAT = 1.2723, 1.853


def evidence():
    return json.loads(EVIDENCE.read_text(encoding="utf8"))


@lru_cache(maxsize=None)
def full():
    """The default solution at the Planck 2018 baryon density (about 3 s)."""
    return BBN(0.02242)


@lru_cache(maxsize=None)
def born():
    """Born weak rates, no neutrino heating."""
    return BBN(0.02242, radiative=False, finite_mass=False, weak_magnetism=False,
               incomplete_decoupling=False)


class TestWeakRates(unittest.TestCase):

    def test_born_lambda0_closed_form(self):
        """m_e^-5 int p^2 (Q - E)^2 dp has a closed form (PRIMAT Sect. 3.3)."""
        q = B._DELTA / B._ME
        exact = (math.sqrt(q * q - 1) * (-8 - 9 * q * q + 2 * q ** 4) / 60
                 + q / 4 * math.acosh(q))
        self.assertLess(abs(lambda0(False, False, False) / exact - 1), 1e-10)

    def test_lambda0_corrections_match_primat(self):
        # PRIMAT Sect. 3.3 and Table 2, with PRIMAT's g_A and f_WM
        rc = lambda0(True, False, False, G_A_PRIMAT, F_WM_PRIMAT)
        tot = lambda0(True, True, True, G_A_PRIMAT, F_WM_PRIMAT)
        self.assertLess(abs(rc / 1.75838 - 1), 1e-5)
        self.assertLess(abs(tot / 1.75474 - 1), 2e-5)
        self.assertLess(abs((tot - rc) / -3.6333e-3 - 1), 2e-3)

    def test_relativistic_fermi_function_close_to_nonrelativistic(self):
        # finite nuclear size and relativistic terms change F by ~1e-3
        for E in (0.6, 1.0):
            r = fermi_function(E, True) / fermi_function(E, False)
            self.assertLess(abs(r - 1), 2e-3)
            self.assertGreater(fermi_function(E, True), 1.0)

    def test_born_detailed_balance(self):
        """With T_nu = T and infinite nucleon mass, rate(p->n)/rate(n->p) = exp(-Delta/T)."""
        for T in (3.0, 1.0, 0.5, 0.2):
            lnp, lpn = born().weak_rates(T, T)
            self.assertLess(abs(lpn / lnp * math.exp(B._DELTA / T) - 1), 1e-9)

    def test_finite_mass_detailed_balance(self):
        """Nucleon recoil shifts the ratio by 3 Delta/(2 m_N) (PRIMAT Sect. 3.7)."""
        expect = 1.5 * B._DELTA / B._MNUC
        for T in (1.0, 0.3):
            lnp, lpn = full().weak_rates(T, T)
            self.assertLess(abs(lpn / lnp * math.exp(B._DELTA / T) - 1 - expect), 0.05 * expect)

    def test_free_neutron_decay_normalised_to_lifetime(self):
        lnp, _ = full().weak_rates(1e-3, 1e-3 * 0.714)
        self.assertLess(abs(lnp * full().tau_n - 1), 1e-4)


class TestBackground(unittest.TestCase):

    def test_entropy_conservation_without_neutrino_heating(self):
        b = born()
        self.assertLess(abs(b.z_end / (11 / 4) ** (1 / 3) - 1), 2e-6)
        self.assertLess(abs(b.N_eff - 3.0), 2e-5)

    def test_incomplete_decoupling_matches_primat_table1(self):
        b = full()
        self.assertLess(abs(b.z_end - 1.39911), 5e-5)
        self.assertLess(abs(b.znu_end - 1.00144), 2e-5)
        self.assertLess(abs(b.N_eff - 3.0338), 5e-4)

    def test_time_temperature_relation(self):
        """Radiation domination: t = 2.42 s g*^(-1/2) (MeV/T)^2, with g* = 10.75
        before e+e- annihilation and 3.36 after it (photons and three
        neutrino species at (4/11)^(1/3) of the photon temperature)."""
        b = full()
        self.assertLess(abs(b.time(10.0) / (2.42 / math.sqrt(10.75) / 100) - 1), 0.01)
        self.assertLess(abs(b.time(0.01) / (2.42 / math.sqrt(3.36) * 1e4) - 1), 0.01)


class TestNetwork(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.b = full()

    def test_rates_positive_over_fitted_range(self):
        bb = self.b
        for _, _, _, key in REACTIONS:
            for i in range(161):
                T9 = 10 ** (-3 + 4 * i / 160)
                self.assertGreater(bb.nuclear_rate(key, T9), 0.0, (key, T9))

    def test_s_factor_integral_independent_quadrature(self):
        """N_A<sigma v> from the d(d,p)t S-factor by plain Simpson on a fine grid."""
        mu = B._reduced_mass("d", "d")
        for T9 in (0.1, 1.0):
            T = T9 * 1e9 * B._K_B_MEV
            EG = 2 * math.pi ** 2 * mu * B._ALPHA ** 2
            n, hi = 20000, 60 * T
            h = hi / n
            tot = 0.0
            for k in range(1, n + 1):
                E = k * h
                S = sum(c * E ** j for j, c in enumerate(B.S_FACTORS["ddp"]))
                w = 4 if k % 2 else 2
                if k == n:
                    w = 1
                tot += w * S * math.exp(-math.sqrt(EG / E) - E / T)
            tot *= h / 3
            sv = math.sqrt(8 / (math.pi * mu)) * T ** -1.5 * tot * 1e-24 * B._C_CM
            ref = sv * B.K.value("N_A")
            self.assertLess(abs(B._sigma_v_from_s(B.S_FACTORS["ddp"], mu, 1, 1, T) / ref - 1), 1e-6)

    def test_deuterium_in_statistical_equilibrium_early(self):
        """Saha: n_d / (n_n n_p) = (3/4) (2 pi m_d / (m_n m_p T))^(3/2) (hbar c)^3 exp(B_d / T)."""
        mn, mp, md = (B._mass_mev(s) for s in ("n", "p", "d"))
        for T in (1.0, 0.5, 0.3):
            y = self.b.abundances(T)
            saha = (0.75 * (2 * math.pi * md / (mn * mp * T)) ** 1.5 * B._HBARC ** 3
                    * math.exp((mn + mp - md) / T) * self.b.n_b(T))
            self.assertLess(abs(y["d"] / (y["n"] * y["p"] * saha) - 1), 0.01, T)

    def test_baryon_number_conserved(self):
        y = self.b.Y_final
        total = sum(NUCLIDES[s]["A"] * y[i] for i, s in enumerate(B._SPECIES))
        self.assertLess(abs(total - 1), 1e-9)

    def test_mass_fraction_definition(self):
        b = self.b
        y4 = b.Y_p_bbn / 4
        mhe, mh = NUCLIDES["He4"]["mass_u"], NUCLIDES["p"]["mass_u"]
        self.assertAlmostEqual(b.Y_p, y4 * mhe / (y4 * mhe + (1 - 4 * y4) * mh), places=14)
        self.assertLess(b.Y_p, b.Y_p_bbn)

    def test_rate_factor_changes_deuterium_the_right_way(self):
        more = BBN(0.02242, rate_factors={"d(p,g)3He": 1.1})
        self.assertLess(more.D_H, self.b.D_H)
        self.assertGreater(more.He3_H, self.b.He3_H)
        with self.assertRaises(ValueError):
            BBN(0.02242, rate_factors={"x(y,z)w": 2.0})


class TestStoredEvidence(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.ev = evidence()

    def test_default_solution_reproduces(self):
        b = full()
        s = self.ev["default_solution"]["summary"]
        for k in ("Y_p_bbn", "Y_p", "D_H", "He3_H", "Li7_H"):
            self.assertLess(abs(getattr(b, k) / s[k] - 1), 1e-5, k)

    def test_corrections_track_primat_table5(self):
        for name, row in self.ev["corrections"].items():
            sh = row["shift_from_born"]
            self.assertLess(abs(sh["ours"] - sh["primat"]), 2e-5, name)
            self.assertLess(abs(row["Y_p_bbn_difference"]), 1.5e-4, name)

    def test_primat_rates_reproduce_primat(self):
        net = self.ev.get("network")
        if net is None:
            self.skipTest("evidence written with --offline")
        rel = net["relative_to_primat"]
        self.assertLess(abs(rel["Y_p_bbn"]), 1e-4)
        self.assertLess(abs(rel["D_H"]), 0.01)
        f = net["prymordial_fig3"]
        for k, (v, s) in f["prymordial"].items():
            self.assertLess(abs(f["ours_27_reactions"][k] - v), 1.0 * s, k)

    def test_other_codes(self):
        for wb, row in self.ev["codes"].items():
            if not wb.startswith("0."):
                self.assertLess(abs(row["Y_p_bbn_difference"]), 3e-4, wb)
                self.assertLess(abs(row["D_H_relative"]), 0.01, wb)
                continue
            fit = row["parthenope_3_fit"]
            self.assertLess(abs(fit["difference"]["Y_p_bbn"]), 2e-4)
            self.assertLess(abs(fit["D_H_relative"]), 0.01)
            primat = row["PRIMAT_Yp_DH_ErrorMC_2024.dat"]
            self.assertLess(abs(primat["difference"]["Y_p_bbn"]), 3e-4)

    def test_sensitivities_match_pisanti(self):
        s = self.ev["sensitivity"]
        for q, tol in (("D_H", 0.05), ("Y_p_bbn", 0.015)):
            for k, ref in s["pisanti_2021"][q].items():
                self.assertLess(abs(s["ours"][k][q] - ref), tol, (q, k))

    def test_measured_abundances(self):
        d = self.ev["data"]
        self.assertLess(abs(d["Y_p_bbn"]["pull"]), 2.0)
        self.assertLess(abs(d["D_H"]["pull"]), 2.0)
        self.assertTrue(d["He3_H"]["below_upper_bound"])
        # the lithium problem: the prediction stays about three times the
        # Spite plateau, as in every standard BBN code
        self.assertGreater(d["Li7_H"]["ratio_to_observed"], 2.5)
        self.assertLess(abs(d["omega_b_from_D_H"]["pull"]), 2.0)

    def test_recombination_with_computed_helium(self):
        rec = self.ev["recombination"]
        for k, v in rec["computed"]["values"].items():
            self.assertLess(abs(v["pull"]), 0.5, k)
        self.assertLess(abs(rec["computed_minus_table"]["theta_star_100"]), 1e-4)

    def test_converged(self):
        for row in self.ev["convergence_against_rtol_1e-5"].values():
            for k in ("Y_p_bbn", "D_H", "He3_H", "Li7_H"):
                self.assertLess(abs(row[k]), 2e-5, k)


if __name__ == "__main__":
    unittest.main()
