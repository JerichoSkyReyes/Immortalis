"""Tests of the recombination solver (immortalis/recombination.py).

The standard-library tests check limits the physics fixes on its own, the
integrator's convergence and the stored evidence in
runs/recombination_check.json. The CAMB tests repeat the core of
validation/recombination_check.py and skip when CAMB is absent.
"""

import json
import math
from pathlib import Path
import unittest

try:
    import camb
    HAVE_CAMB = True
except ImportError:                                   # pragma: no cover
    HAVE_CAMB = False

from immortalis import constants as K
from immortalis.cosmology import Background
from immortalis.parameters import get_parameters
from immortalis.recombination import ATOMIC_DATA, Recombination, _SIGMA_T

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "recombination_check.json"


def evidence():
    return json.loads(EVIDENCE.read_text(encoding="utf8"))


class TestAtomicData(unittest.TestCase):

    def test_thomson_cross_section_matches_codata_2022(self):
        # CODATA 2022 sigma_e = 6.6524587051(62) x 1e-29 m^2
        self.assertLess(abs(_SIGMA_T / 6.6524587051e-29 - 1.0), 2e-9)

    def test_hydrogen_levels_against_rydberg(self):
        """Dirac levels with the reduced mass reproduce RECFAST's wavenumbers.

        1s binding is R_H (1 + alpha^2/4) and Lyman alpha averaged over
        2p_1/2 and 2p_3/2 with weights 1/3 and 2/3 is (3/4) R_H (1 + 41
        alpha^2/144). What is left is the 1s Lamb shift, 8.17 GHz: 2.5e-6 of
        the binding and 3.3e-6 of Lyman alpha.
        """
        a2 = K.value("alpha") ** 2
        R_H = K.value("R_inf") / (1.0 + 1.0 / K.value("m_p_over_m_e"))
        ion = ATOMIC_DATA["L_H_ion"][0]
        lya = ATOMIC_DATA["L_H_alpha"][0]
        self.assertLess(abs(ion / (R_H * (1 + a2 / 4)) - 1), 3e-6)
        self.assertLess(abs(lya / (0.75 * R_H * (1 + 41 * a2 / 144)) - 1), 4e-6)


class TestRecombinationLimits(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.bg = Background()
        cls.rec = Recombination(cls.bg)

    def test_saha_stages_before_helium_recombination(self):
        r, f = self.rec, self.rec.fHe
        self.assertEqual(r.x_e(9000.0), 1.0 + 2.0 * f)
        self.assertEqual(r.x_e(4000.0), 1.0 + f)
        x6 = r.x_e(6000.0)
        self.assertTrue(1.0 + f < x6 < 1.0 + 2.0 * f)
        z = 0.5 * (r.z_ode_start + 3500.0)
        self.assertEqual(r.x_e(z), r._saha_hei(z))

    def test_continuous_where_integration_starts(self):
        r = self.rec
        z0 = r.z_ode_start
        above, below = r.state(z0 + 1e-6), r.state(z0 - 1e-6)
        self.assertLess(abs(above["x_e"] / below["x_e"] - 1), 1e-7)
        self.assertLess(abs(above["T_m"] / below["T_m"] - 1), 1e-8)

    def test_fractions_bounded_and_falling(self):
        r = self.rec
        prev = None
        for i in range(3001):
            z = float(i)
            s = r.state(z)
            self.assertTrue(0.0 <= s["x_H"] <= 1.0 and 0.0 <= s["x_He"] <= 1.0)
            if prev is not None:
                self.assertGreaterEqual(s["x_e"], prev * (1 - 1e-12), f"z = {z}")
            prev = s["x_e"]

    def test_gas_follows_cmb_while_compton_coupled(self):
        r = self.rec
        for z in (1500.0, 2000.0, 2800.0):
            self.assertLess(abs(r.T_m(z) / (r.T0 * (1 + z)) - 1), 5e-6, z)
        self.assertLess(abs(r.T_m(1000.0) / (r.T0 * 1001.0) - 1), 1e-4)

    def test_gas_cools_adiabatically_late(self):
        """Below z ~ 150 the gas decouples: T_m ~ (1+z)^2 and T_m < T_cmb."""
        r = self.rec
        slope = math.log(r.T_m(30.0) / r.T_m(20.0)) / math.log(31.0 / 21.0)
        self.assertTrue(1.8 < slope < 2.0, slope)
        self.assertLess(r.T_m(50.0), 0.5 * r.T0 * 51.0)
        self.assertGreater(r.T_m(200.0), 0.8 * r.T0 * 201.0)

    def test_residual_ionization_freezes_out(self):
        r = self.rec
        self.assertTrue(1e-4 < r.x_e(20.0) < 4e-4)
        self.assertLess(abs(r.x_e(20.0) / r.x_e(40.0) - 1), 0.1)

    def test_depths_cross_one_at_the_returned_redshifts(self):
        r = self.rec
        self.assertEqual(r.optical_depth(0.0), 0.0)
        self.assertLess(abs(r.optical_depth(r.z_star()) - 1.0), 1e-8)
        self.assertLess(abs(r.drag_depth(r.z_drag()) - 1.0), 1e-8)
        self.assertGreater(r.z_star(), r.z_drag())

    def test_integrator_convergence(self):
        loose = Recombination(self.bg, rtol=1e-6)
        self.assertLess(abs(loose.z_star() - self.rec.z_star()), 5e-3)
        self.assertLess(abs(loose.z_drag() - self.rec.z_drag()), 5e-3)
        for z in (20.0, 200.0, 800.0, 1000.0, 1100.0, 1400.0, 2000.0):
            self.assertLess(abs(loose.x_e(z) / self.rec.x_e(z) - 1), 5e-5, z)

    def test_rejects_bad_inputs(self):
        with self.assertRaises(ValueError):
            Recombination(self.bg, model="nope")
        with self.assertRaises(ValueError):
            Recombination(self.bg, helium_fraction=0.7)
        with self.assertRaises(ValueError):
            self.rec.state(-1.0)


class TestStoredEvidence(unittest.TestCase):
    """runs/recombination_check.json was written by validation.recombination_check."""

    def test_default_solution_reproduced(self):
        ev = evidence()["default_solution"]
        rec = Recombination()
        self.assertEqual(rec.Y, ev["helium_mass_fraction"])
        a = rec.acoustic_scales()
        for k, v in ev["acoustic"].items():
            self.assertLess(abs(a[k] / v - 1), 1e-6, k)
        for row in ev["table"]:
            s = rec.state(row["z"])
            for k in ("x_e", "T_m"):
                self.assertLess(abs(s[k] / row[k] - 1), 1e-6, (row["z"], k))

    def test_planck_2018_acoustic_scales(self):
        """Measured CMB quantities (Planck 2018 Table 2) within half a sigma."""
        ev = evidence()["planck2018"]
        for name, row in ev.items():
            p = get_parameters(name)
            rec = Recombination(Background(p), helium_fraction=row["helium_mass_fraction"])
            a = rec.acoustic_scales()
            for key in ("z_star", "r_star_Mpc", "theta_star_100", "z_drag", "r_drag_Mpc"):
                pull = (a[key] - p.reference[key]) / p.reference_sigma[key]
                self.assertLess(abs(pull), 0.5, f"{name} {key} pull {pull:.2f}")

    def test_gas_start_matches_the_stored_camb_start(self):
        start = json.loads((ROOT / "runs" / "thermal_start.json").read_text(encoding="utf8"))
        rec = Recombination(helium_fraction=start["helium_mass_fraction"], model="cosmorec")
        g = rec.gas_start(19.0)
        self.assertLess(abs(g["temperature_K"] / start["temperature_K"] - 1), 1e-4)
        self.assertLess(abs(g["xe"] / start["xe"] - 1), 2e-4)
        self.assertLess(abs(g["mu"] / start["mu"] - 1), 1e-7)


@unittest.skipUnless(HAVE_CAMB, "CAMB not installed")
class TestAgainstCAMB(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        p = cls.p = get_parameters()
        pars = camb.CAMBparams()
        pars.set_cosmology(H0=p.H0, ombh2=p.omega_b, omch2=p.omega_cdm, omk=p.Omega_k,
                           mnu=p.sum_m_nu_eV, nnu=p.N_eff, TCMB=p.T_cmb_K, tau=p.tau_reio,
                           num_massive_neutrinos=p.n_massive,
                           neutrino_hierarchy="degenerate", YHe=0.2454)
        pars.Recomb.set_params(recfast_approx_model="planck")
        pars.Reion.Reionization = False
        pars.InitPower.set_params(As=math.exp(p.ln10As) / 1e10, ns=p.n_s)
        cls.res = camb.get_background(pars, no_thermo=False)
        cls.rec = Recombination(Background(p), helium_fraction=0.2454, model="planck")

    def test_ionization_and_temperature(self):
        zs = [20.0 + 10.0 * i for i in range(289)]
        ev = self.res.get_background_redshift_evolution(zs, ["x_e", "T_b"])
        for z, xe, tb in zip(zs, ev["x_e"], ev["T_b"]):
            s = self.rec.state(z)
            self.assertLess(abs(s["x_e"] / xe - 1), 1e-4, z)
            self.assertLess(abs(s["T_m"] / tb - 1), 1e-5, z)

    def test_derived_acoustic_scales(self):
        d = self.res.get_derived_params()
        a = self.rec.acoustic_scales()
        self.assertLess(abs(a["z_star"] - d["zstar"]), 5e-3)
        self.assertLess(abs(a["z_drag"] - d["zdrag"]), 5e-3)
        self.assertLess(abs(a["theta_star_100"] / d["thetastar"] - 1), 5e-6)
        self.assertLess(abs(a["r_drag_Mpc"] / d["rdrag"] - 1), 5e-6)


if __name__ == "__main__":
    unittest.main()
