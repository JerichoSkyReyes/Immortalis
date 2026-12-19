"""Tests of the intergalactic gas model (immortalis/igm.py).

The first groups check what the model fixes on its own: the rate fits
against statements in their source papers, the ultraviolet background
table, the join to the recombination solution, ionization equilibrium after
reionization, the growth factor and the temperature-density slope. The
last groups read the stored evidence of validation/igm_check.py
(runs/igm_check.json) and, when scipy is installed, compare the integrator
with scipy's Radau solver.
"""

from functools import lru_cache
import json
import math
from pathlib import Path
import unittest

from immortalis import igm
from immortalis.cosmology import Background
from immortalis.igm import (IntergalacticGas, UVB_PUCHWEIN2019, rate_coefficients,
                            thermal_state)
from immortalis.parameters import get_parameters
from immortalis.recombination import Recombination

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "igm_check.json"


def evidence():
    return json.loads(EVIDENCE.read_text(encoding="utf8"))


@lru_cache(maxsize=None)
def background():
    return Background()


@lru_cache(maxsize=None)
def recombination():
    return Recombination(background())


@lru_cache(maxsize=None)
def gas():
    return IntergalacticGas(background(), recombination=recombination())


class TestRates(unittest.TestCase):
    def test_hydrogenic_scaling(self):
        # Verner & Ferland 1996: alpha(Z, T) = Z alpha(1, T / Z^2) for
        # hydrogen-like ions; their separate fits keep rms errors below 0.5 %
        # and maximum errors below 1 %.
        for T in (1e3, 1e4, 3e4, 1e5, 1e6):
            a2 = rate_coefficients(T)["alpha_HeIII"]
            a1 = rate_coefficients(T / 4.0)["alpha_HII"]
            self.assertAlmostEqual(a2 / (2.0 * a1), 1.0, delta=0.02)

    def test_compton_coefficient(self):
        # Theuns et al. 1998, cooling table: 5.406e-36 (T - 2.7(1+z)) (1+z)^4
        # erg/s per electron, i.e. the coefficient at T_cmb = 2.7 K.
        self.assertAlmostEqual(igm._COMPTON * 2.7 ** 4 / 5.406e-36, 1.0, delta=2e-3)

    def test_ionization_energies(self):
        ev = igm._EV_ERG
        self.assertAlmostEqual(igm._E_ION["HI"] / ev, 13.598, delta=0.002)
        self.assertAlmostEqual(igm._E_ION["HeI"] / ev, 24.587, delta=0.002)
        self.assertAlmostEqual(igm._E_ION["HeII"] / ev, 54.418, delta=0.002)

    def test_recombination_cooling_options(self):
        a = rate_coefficients(1e4)
        b = rate_coefficients(1e4, recombination_cooling="three_quarters_kT")
        # Both give a mean energy per recombination below (3/2) k T.
        for r in (a, b):
            ratio = r["rc_HII"] / (igm._KB_CGS * 1e4 * r["alpha_HII"])
            self.assertTrue(0.5 < ratio < 1.5)
        self.assertAlmostEqual(b["rc_HII"], 0.75 * igm._KB_CGS * 1e4 * b["alpha_HII"], delta=1e-40)
        with self.assertRaises(ValueError):
            rate_coefficients(1e4, recombination_cooling="none")

    def test_rates_positive_and_finite(self):
        for T in (2.0, 10.0, 1e3, 1e4, 1e5, 1e7):
            for k, v in rate_coefficients(T).items():
                self.assertTrue(math.isfinite(v) and v >= 0.0, (T, k, v))


class TestBackgroundTable(unittest.TestCase):
    def test_nodes_and_top(self):
        g = gas()
        for row in UVB_PUCHWEIN2019[1:-1:7]:
            r = g.uvb_rates(row[0])
            self.assertAlmostEqual(r["Gamma_HI"] / row[1], 1.0, delta=1e-12)
            self.assertAlmostEqual(r["heat_HeII"] / (row[6] * igm._EV_ERG), 1.0, delta=1e-12)
        self.assertEqual(g.uvb_rates(15.2)["Gamma_HI"], 0.0)
        self.assertGreater(g.uvb_rates(15.0)["Gamma_HI"], 0.0)

    def test_table_shape(self):
        self.assertEqual(len(UVB_PUCHWEIN2019), 59)
        self.assertEqual(UVB_PUCHWEIN2019[0][0], 0.0)
        self.assertEqual(UVB_PUCHWEIN2019[-1][0], 15.1)


class TestSolution(unittest.TestCase):
    def test_join_to_recombination(self):
        # Above the table only expansion, Compton scattering and recombination
        # act, so the parcel follows recombination.py's T_m and x_e.
        g, rec = gas(), recombination()
        z = 15.15
        self.assertAlmostEqual(g.T(z) / rec.T_m(z), 1.0, delta=1e-4)
        self.assertAlmostEqual(g.x_e(z) / rec.x_e(z), 1.0, delta=1e-3)

    def test_ionization_equilibrium_after_reionization(self):
        g = gas()
        for z in (1.0, 2.0, 4.0):
            s = g.state(z)
            r = rate_coefficients(s["T"])
            nH = g.n_H0 * (1 + z) ** 3
            ne = nH * s["x_e"]
            G = g.uvb_rates(z)["Gamma_HI"]
            eq = r["alpha_HII"] * ne / (G + r["alpha_HII"] * ne + r["k_HI"] * ne)
            self.assertAlmostEqual(s["x_HI"] / eq, 1.0, delta=0.02)

    def test_fractions_conserved(self):
        g = gas()
        for z in (0.0, 3.0, 6.5, 12.0, 18.0):
            s = g.state(z)
            self.assertAlmostEqual(s["x_HI"] + s["x_HII"], 1.0, delta=1e-12)
            self.assertAlmostEqual(s["x_HeI"] + s["x_HeII"] + s["x_HeIII"], 1.0, delta=1e-9)

    def test_reionization_milestones(self):
        s = gas().summary()
        self.assertTrue(5.8 < s["z_HII_0p999"] < s["z_HII_0p99"] < s["z_HII_half"] < 9.0)
        self.assertTrue(2.5 < s["z_HeIII_0p99"] < s["z_HeIII_half"] < 4.0)
        self.assertTrue(1.1e4 < s["T_peak_hydrogen"]["T"] < 1.35e4)

    def test_tolerance(self):
        fine = IntergalacticGas(background(), recombination=recombination(), rtol=1e-8)
        for z in (2.0, 3.0, 5.0, 6.2):
            self.assertAlmostEqual(fine.T(z) / gas().T(z), 1.0, delta=1e-5)

    def test_optical_depth_partial(self):
        g = gas()
        self.assertLess(g.optical_depth(6.0), g.optical_depth(10.0))
        self.assertLess(g.optical_depth(10.0), g.optical_depth())
        with self.assertRaises(ValueError):
            g.optical_depth(25.0)

    def test_heating_and_cooling_terms(self):
        h = gas().heating_and_cooling(3.0)
        self.assertGreater(h["photoheating"], 0.0)
        for k in ("collisional_ionization", "collisional_excitation", "recombination",
                  "bremsstrahlung", "compton", "adiabatic_expansion"):
            self.assertIn(k, h)
        self.assertGreater(h["compton"], 0.0)

    def test_argument_checks(self):
        bg, rec = background(), recombination()
        with self.assertRaises(ValueError):
            IntergalacticGas(bg, recombination=rec, z_start=10.0)
        with self.assertRaises(ValueError):
            IntergalacticGas(bg, recombination=rec, overdensity=0.6)
        with self.assertRaises(ValueError):
            IntergalacticGas(bg, recombination=rec, uvb=UVB_PUCHWEIN2019[::-1])
        with self.assertRaises(ValueError):
            IntergalacticGas(bg, recombination=rec, recombination_cooling="x")
        with self.assertRaises(ValueError):
            gas().state(21.0)


class TestDensitySlope(unittest.TestCase):
    def test_growth(self):
        g = IntergalacticGas(background(), recombination=recombination(), overdensity=1e-3)
        grid, D, f = g._gz
        self.assertAlmostEqual(D[-1], 1.0, delta=1e-12)
        self.assertAlmostEqual(f[0], 1.0, delta=0.01)          # matter era, z ~ 21
        self.assertTrue(0.45 < f[-1] < 0.6)                     # about Omega_m^0.55 today

    def test_slope(self):
        rows = thermal_state(background(), redshifts=(2.0, 6.0),
                             recombination=recombination())["rows"]
        # Nearly isothermal just after hydrogen reionization, steepening
        # towards the asymptote of about 1.6 (Hui & Gnedin 1997).
        self.assertLess(rows[1]["gamma"], 1.2)
        self.assertTrue(1.35 < rows[0]["gamma"] < 1.62)


class TestPairedParcels(unittest.TestCase):
    def test_shared_grid_and_independent_states(self):
        mean = gas()
        t = mean.T(3.)
        high, low = mean.symmetric_pair(.001)
        self.assertEqual(high._step_lo, low._step_lo)
        self.assertEqual(high.n_rejected, low.n_rejected)
        self.assertIsNot(high._steps, low._steps)
        self.assertIsNot(high._tau_cache, low._tau_cache)
        self.assertGreater(high.T(3.), low.T(3.))
        self.assertEqual(mean.T(3.), t)
        self.assertEqual(mean.delta0, 0.)

    def test_reject_invalid_contrast(self):
        for x in (0., -.1, .5, float("nan")):
            with self.assertRaises(ValueError):
                gas().symmetric_pair(x)

    def test_saved_slope_vs_independent_integrator(self):
        d = evidence()
        rows = d["numerics"]["slope"]["rows"]
        self.assertEqual(len(rows), 18)
        for model, reference in zip(d["thermal_state"], rows, strict=True):
            self.assertEqual(model["z"], reference["z"])
            self.assertLess(abs(model["gamma"] - reference["gamma_radau"]), 1e-6)


class TestStoredEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ev = evidence()

    def test_default_solution(self):
        d = self.ev["default_solution"]
        p = get_parameters(self.ev["parameter_set"])
        bg = Background(p)
        Y = self.ev["helium_mass_fraction"]
        g = IntergalacticGas(bg, helium_fraction=Y,
                             recombination=Recombination(bg, helium_fraction=Y))
        for row in d["table"]:
            self.assertAlmostEqual(g.T(row["z"]) / row["T"], 1.0, delta=1e-6)
        self.assertAlmostEqual(g.optical_depth(), d["summary"]["tau_to_z_start"], delta=1e-8)

    def test_same_model(self):
        sm = self.ev["same_model"]
        self.assertLess(sm["T0_worst_relative"]["z<6"], 0.03)
        self.assertLess(sm["T0_worst_relative"]["6<=z<12"], 0.03)
        self.assertLess(sm["x_HII_worst"], 0.02)
        self.assertLess(sm["x_HeIII_worst"], 0.02)
        q = sm["quoted"]
        self.assertLess(abs(q["z_HI_end"]["ours_T_peak"] - q["z_HI_end"]["p19"]), 0.1)
        self.assertLess(abs(q["z_HeII_end"]["ours_x_HeIII_0p99"] - q["z_HeII_end"]["p19"]), 0.15)
        self.assertLess(abs(q["T_at_HeII_onset"]["ours"] / q["T_at_HeII_onset"]["p19"] - 1), 0.05)

    def test_data_record(self):
        td = self.ev["temperature_data"]
        self.assertEqual(set(td), {"Hiss2018", "Walther2019", "Gaikwad2021", "Boera2019",
                                   "Gaikwad2020"})
        for sect in td.values():
            self.assertIn("arXiv", sect["source"])
            self.assertEqual(sect["n"], len(sect["rows"]))
        self.assertLess(td["Gaikwad2020"]["chi2_T0"], td["Gaikwad2020"]["n"])
        nf = self.ev["neutral_fraction"]["chi2"]
        for label in ("A", "B"):
            self.assertLess(nf[label]["model"], nf[label]["tanh_at_planck_tau"])

    def test_planck_and_numerics(self):
        self.assertLess(abs(self.ev["planck2018"]["pull"]), 2.0)
        self.assertLess(self.ev["numerics"]["scipy"]["max_relative_T"], 1e-4)
        self.assertLess(abs(self.ev["numerics"]["join"]["relative_T"]), 1e-4)


class TestAgainstScipy(unittest.TestCase):
    def test_radau(self):
        try:
            import scipy  # noqa: F401
        except ImportError:
            self.skipTest("scipy not installed")
        from validation.igm_check import scipy_check
        r = scipy_check(gas())
        self.assertLess(r["max_relative_T"], 1e-4)
        self.assertLess(r["max_relative_x_HI"], 1e-3)


if __name__ == "__main__":
    unittest.main()
