"""Tests of reionization by measured galaxies and quasars (immortalis/ionizing_sources.py).

The first groups check what the module fixes on its own: the incomplete
gamma function against closed forms, the luminosity function and its
conversion between cosmologies, the quasar photon bands, the reionization
equations against their exact solution in an Einstein-de Sitter universe,
and the quasar-only model of Madau & Haardt 2015. The last group reads the
stored evidence of validation/ionizing_sources_check.py
(runs/ionizing_sources_check.json).
"""

from functools import lru_cache
import json
import math
from pathlib import Path
import unittest

from immortalis.cosmology import Background
from immortalis.ionizing_sources import (IonizingSources, SourceReionization, upper_gamma,
                                         alpha_b_hydrogen, LF_BOUWENS2021_TABLE)
from immortalis.parameters import CosmologyParameters, get_parameters
from immortalis.recombination import M_HE4_U, M_H_MEAN_U

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "ionizing_sources_check.json"


def evidence():
    return json.loads(EVIDENCE.read_text(encoding="utf8"))


@lru_cache(maxsize=None)
def sources():
    return IonizingSources(Background())


def reference_background():
    """Flat Omega_m = 0.3, H0 = 70 with no radiation: the luminosity functions' cosmology."""
    p = CosmologyParameters(name="reference_0.3_0.7", source="test", H0=70.0,
                            omega_b=0.045 * 0.49, omega_cdm=0.255 * 0.49, N_eff=0.0,
                            m_nu_eV=(), n_nu_total=0, T_cmb_K=0.0, status="HYPOTHETICAL")
    return Background(p)


class TestUpperGamma(unittest.TestCase):
    def test_closed_forms(self):
        for x in (1e-3, 0.2, 1.0, 7.5, 40.0, 150.0):
            self.assertAlmostEqual(upper_gamma(1.0, x) / math.exp(-x), 1.0, delta=1e-10)
            self.assertAlmostEqual(upper_gamma(2.0, x) / ((1 + x) * math.exp(-x)), 1.0, delta=1e-10)
            self.assertAlmostEqual(upper_gamma(0.5, x) / (math.sqrt(math.pi) * math.erfc(math.sqrt(x))),
                                   1.0, delta=1e-9)

    def test_negative_and_zero_order(self):
        # E1(1) = Gamma(0, 1), Abramowitz & Stegun Table 5.1
        self.assertAlmostEqual(upper_gamma(0.0, 1.0), 0.219383934395520, delta=1e-12)
        for s in (-0.3, -0.9, -1.4):
            for x in (6e-4, 0.05, 2.0):
                rec = (upper_gamma(s + 1.0, x) - x ** s * math.exp(-x)) / s
                self.assertAlmostEqual(upper_gamma(s, x) / rec, 1.0, delta=1e-9)

    def test_argument_check(self):
        with self.assertRaises(ValueError):
            upper_gamma(1.0, 0.0)


class TestLuminosity(unittest.TestCase):
    def test_fit_constants(self):
        m, phi, a = IonizingSources.schechter(6.0)
        self.assertEqual((m, phi, a), (-21.03, 0.40e-3, -1.94))
        lo = IonizingSources.schechter(2.46 - 1e-9)[0]
        hi = IonizingSources.schechter(2.46 + 1e-9)[0]
        self.assertAlmostEqual(lo, hi, delta=0.002)

    def test_ab_zero_point(self):
        # Kulkarni et al. 2019 write L = 10^(-0.4 (M - 51.60)) erg/s/Hz
        L0 = IonizingSources.luminosity_density_schechter(0.0, 1.0, -1.0, 60.0)
        self.assertAlmostEqual(2.5 * math.log10(L0), 51.60, delta=0.01)

    def test_schechter_integral(self):
        # alpha = -1: the integral is phi L* exp(-x_min)
        got = IonizingSources.luminosity_density_schechter(-21.0, 1e-3, -1.0, -17.0)
        L_star = IonizingSources.luminosity_density_schechter(-21.0, 1.0, -1.0, 60.0)
        x_min = 10.0 ** (-0.4 * (-17.0 + 21.0))
        self.assertAlmostEqual(got / (1e-3 * L_star * math.exp(-x_min)), 1.0, delta=1e-9)

    def test_conversion_is_one_in_reference_cosmology(self):
        src = IonizingSources(reference_background())
        for z in (2.0, 6.0, 9.0):
            m, phi, a = IonizingSources.schechter(z)
            ref = IonizingSources.luminosity_density_schechter(m, phi, a, -13.0)
            self.assertAlmostEqual(src.rho_uv(z) / ref, 1.0, delta=2e-4)

    def test_fit_follows_table(self):
        for z, m, phi, a in LF_BOUWENS2021_TABLE[2:8]:
            t = IonizingSources.luminosity_density_schechter(m, phi, a, -17.0)
            f = IonizingSources.luminosity_density_schechter(*IonizingSources.schechter(z), -17.0)
            self.assertLess(abs(math.log10(f / t)), 0.15)

    def test_escape_fraction(self):
        src = sources().replace(escape_fraction=0.5, escape_slope=8.0)
        self.assertAlmostEqual(src.escape(6.0), 0.5, delta=1e-15)
        self.assertEqual(src.escape(12.0), 1.0)
        self.assertLess(src.escape(3.0), 0.5)
        with self.assertRaises(ValueError):
            IonizingSources(Background(), escape_fraction=1.5)
        with self.assertRaises(ValueError):
            IonizingSources(Background(), quasars="unknown")


class TestQuasars(unittest.TestCase):
    def test_bands(self):
        src = sources()
        for z in (1.0, 3.0, 5.0):
            h, he, al = (src.n_dot_quasars(z, b) for b in ("H", "He", "all"))
            self.assertAlmostEqual((h + he) / al, 1.0, delta=1e-14)
            self.assertAlmostEqual(he / al, 4.0 ** -1.70, delta=1e-14)
        self.assertEqual(sources().replace(quasars=None).n_dot_quasars(3.0), 0.0)

    def test_madau_haardt_cutoff(self):
        src = IonizingSources(reference_background(), galaxies=False, quasars="madau_haardt2015")
        self.assertEqual(src.epsilon_912(12.5), 0.0)
        self.assertAlmostEqual(math.log10(src.epsilon_912(0.0)), 25.15 - 1.5, delta=1e-9)


class _Constant(SourceReionization):
    """Constant source and recombination rates, to compare with the exact solution."""
    S, R = 2e-17, 1e-17

    def _rates(self, z):
        return (self.S, self.R, 0.5 * self.S, self.R)


class TestEquations(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bg = Background(get_parameters("einstein_de_sitter"))
        cls.src = IonizingSources(cls.bg, galaxies=False, quasars=None)
        cls.rei = _Constant(cls.src, z_start=20.0)
        cls.H0 = cls.bg.H0_SI

    def t(self, z):
        return 2.0 / (3.0 * self.H0) * (1.0 + z) ** -1.5

    def test_exact_solution_before_overlap(self):
        S, R, t0 = _Constant.S, _Constant.R, self.t(20.0)
        for z in (15.0, 10.0, 8.0):
            exact = S / R * (1.0 - math.exp(-R * (self.t(z) - t0)))
            self.assertAlmostEqual(self.rei.Q_HII(z) / exact, 1.0, delta=1e-8)
            exact_he = 0.5 * exact
            self.assertAlmostEqual(self.rei.Q_HeIII(z) / exact_he, 1.0, delta=1e-8)

    def test_overlap_redshift(self):
        S, R, t0 = _Constant.S, _Constant.R, self.t(20.0)
        t1 = t0 - math.log(1.0 - R / S) / R
        z1 = (3.0 * self.bg.H0_SI * t1 / 2.0) ** (-2.0 / 3.0) - 1.0
        self.assertAlmostEqual(self.rei.events["HII_full"][0], z1, delta=1e-7)
        self.assertEqual(self.rei.Q_HII(0.5), 1.0)
        # helium: S/2 equals R, so it approaches one but never gets there
        self.assertEqual(self.rei.events["HeIII_full"], [])

    def test_alpha_b(self):
        # Pequignot et al. 1991 at 10^4 K: 2.59e-13 cm^3/s (Osterbrock's case B value)
        self.assertAlmostEqual(alpha_b_hydrogen(1e4) / 2.59e-13, 1.0, delta=0.01)

    def test_argument_checks(self):
        with self.assertRaises(ValueError):
            SourceReionization(self.src, clumping="unknown")
        with self.assertRaises(ValueError):
            SourceReionization(self.src, temperature=10.0)


class TestMadauHaardt(unittest.TestCase):
    def test_quoted_values(self):
        p = CosmologyParameters(name="mh15", source="test", H0=70.0, omega_b=0.045 * 0.49,
                                omega_cdm=0.255 * 0.49, N_eff=0.0, m_nu_eV=(), n_nu_total=0,
                                T_cmb_K=0.0, status="HYPOTHETICAL")
        not4 = M_HE4_U / M_H_MEAN_U
        Y = 0.083 * not4 / (1.0 + 0.083 * not4)
        src = IonizingSources(Background(p), galaxies=False, quasars="madau_haardt2015")
        s = SourceReionization(src, helium_fraction=Y, clumping="shull2012",
                               z_start=12.0).summary()
        self.assertAlmostEqual(s["z_HII_full"], 5.7, delta=0.05)
        self.assertAlmostEqual(s["z_HeIII_full"], 4.2, delta=0.15)
        self.assertAlmostEqual(s["tau"] / 0.056, 1.0, delta=0.03)
        self.assertAlmostEqual(s["tau_helium_share"], 0.13, delta=0.01)
        self.assertAlmostEqual(s["Q_HeIII_at_HII_full"], 0.5, delta=0.05)


class TestStoredEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ev = evidence()

    def test_fiducial_solution(self):
        d = self.ev["fiducial"]
        p = get_parameters(self.ev["parameter_set"])
        src = IonizingSources(Background(p), escape_fraction=0.2, log_xi_ion=25.2, m_lim=-13.0)
        rei = SourceReionization(src, helium_fraction=self.ev["helium_mass_fraction"])
        self.assertAlmostEqual(rei.tau / d["summary"]["tau"], 1.0, delta=1e-6)
        for row in d["table"]:
            self.assertAlmostEqual(rei.Q_HII(row["z"]), row["Q_HII"], delta=1e-7)

    def test_records(self):
        ev = self.ev
        self.assertEqual(set(ev["fiducial"]["emissivity"]),
                         {"BeckerBolton2013", "Becker2021", "Gaikwad2023"})
        for sect in ev["fiducial"]["emissivity"].values():
            self.assertIn("arXiv", sect["source"])
            self.assertEqual(sect["n"], len(sect["rows"]))
        self.assertLess(abs(ev["fit_constant"]["summary"]["planck_pull"]), 1e-3)
        for name in ("emissivity", "joint"):
            f = ev["fit_evolving_" + name]["fit"]
            self.assertGreater(f["grid_points_within_2p30"], 0)
            self.assertNotIn("Gaikwad2023", f["fitted_to"])
        self.assertIn("neutral fractions, set A", ev["fit_evolving_joint"]["fit"]["fitted_to"])
        sm = ev["same_model"]
        self.assertLess(abs(sm["ours"]["z_HII_full"] - sm["quoted"]["z_HII_full"]), 0.05)

    def test_numerics(self):
        n = self.ev["numerics"]
        self.assertLess(n["scipy_lsoda"]["HII"]["max_abs_Q"], 1e-6)
        self.assertLess(n["scipy_lsoda"]["HeIII"]["max_abs_Q"], 1e-6)
        self.assertLess(abs(n["step_halved"]["tau"]), 1e-5)
        self.assertLess(abs(n["tau_quad"]["relative"]), 1e-6)
        self.assertLess(n["upper_gamma_max_relative"], 1e-8)


if __name__ == "__main__":
    unittest.main()
