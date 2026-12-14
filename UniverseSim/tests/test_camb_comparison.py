"""
Cross-validation of the background against CAMB (ROADMAP item 2 / brief 3).

CAMB is an independent, peer-reviewed Boltzmann code (Lewis, Challinor &
Lasenby, ApJ 538, 473, 2000). Agreeing with it is the strongest external
check available for a background solver short of CLASS as well.

Skipped automatically when CAMB is not installed, so the core suite keeps the
"no external dependencies" property of the engine itself.

A NOTE ON THE AGE COMPARISON
----------------------------
CAMB's results.physical_time() differs from this solver by about 2e-5
relative, which is far larger than the ~1e-6 agreement seen in H(z) and
distances. Integrating CAMB's OWN hubble_parameter(z) with an independent
QUADPACK call reproduces THIS solver's value, not CAMB's physical_time().
The discrepancy therefore sits in CAMB's cached age spline, not in either
H(z). The tolerance below is set accordingly and the reason is recorded so
nobody later "fixes" a non-bug. See AUDIT.md section 5.
"""

import math
import unittest

try:
    import camb
    HAVE_CAMB = True
except ImportError:                                   # pragma: no cover
    HAVE_CAMB = False

from immortalis.cosmology import Background
from immortalis.parameters import get_parameters

MPC = 3.085677581491367e22
GYR = 1e9 * 365.25 * 86400.0


def build_camb(p):
    pars = camb.CAMBparams()
    pars.set_cosmology(H0=p.H0, ombh2=p.omega_b, omch2=p.omega_cdm,
                       omk=p.Omega_k, mnu=p.sum_m_nu_eV, nnu=p.N_eff,
                       TCMB=p.T_cmb_K, tau=p.tau_reio,
                       num_massive_neutrinos=p.n_massive,
                       neutrino_hierarchy='degenerate')
    pars.InitPower.set_params(As=math.exp(p.ln10As) / 1e10, ns=p.n_s)
    return camb.get_background(pars)


@unittest.skipUnless(HAVE_CAMB, "CAMB not installed")
class TestAgainstCAMB(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.p = get_parameters("planck18_TTTEEE_lowE_lensing_BAO")
        cls.bg = Background(cls.p)
        cls.res = build_camb(cls.p)
        cls.derived = cls.res.get_derived_params()

    def test_hubble_parameter_low_z(self):
        for z in (0.0, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0):
            mine = self.bg.H_km_s_Mpc(1.0 / (1.0 + z))
            theirs = self.res.hubble_parameter(z)
            self.assertLess(abs(mine / theirs - 1.0), 2e-6,
                            f"H(z={z}): {mine} vs CAMB {theirs}")

    def test_hubble_parameter_high_z(self):
        """Out to z = 1e8, i.e. back to the edge of the validity domain."""
        for z in (1e2, 1e3, 3.387e3, 1e4, 1e5, 1e6, 1e7, 1e8):
            mine = self.bg.H_km_s_Mpc(1.0 / (1.0 + z))
            theirs = self.res.hubble_parameter(z)
            self.assertLess(abs(mine / theirs - 1.0), 5e-6,
                            f"H(z={z}): {mine} vs CAMB {theirs}")

    def test_comoving_distance(self):
        for z in (0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 100.0, 1089.8):
            mine = self.bg.comoving_distance(z) / MPC
            theirs = self.res.comoving_radial_distance(z)
            self.assertLess(abs(mine / theirs - 1.0), 5e-6,
                            f"chi(z={z}): {mine} vs CAMB {theirs}")

    def test_angular_diameter_distance(self):
        for z in (0.5, 1.0, 1089.8):
            mine = self.bg.angular_diameter_distance(z) / MPC
            theirs = self.res.angular_diameter_distance(z)
            self.assertLess(abs(mine / theirs - 1.0), 5e-6, f"D_A(z={z})")

    def test_sound_horizon_at_drag(self):
        """Uses CAMB's own z_drag, so this isolates the expansion history."""
        mine = self.bg.sound_horizon(self.derived['zdrag']) / MPC
        self.assertLess(abs(mine / self.derived['rdrag'] - 1.0), 1e-4,
                        f"r_drag {mine} vs CAMB {self.derived['rdrag']}")

    def test_sound_horizon_at_last_scattering(self):
        mine = self.bg.sound_horizon(self.derived['zstar']) / MPC
        self.assertLess(abs(mine / self.derived['rstar'] - 1.0), 1e-4,
                        f"r_star {mine} vs CAMB {self.derived['rstar']}")

    def test_matter_radiation_equality(self):
        mine = self.bg.z_equality(definition="planck")
        self.assertLess(abs(mine / self.derived['zeq'] - 1.0), 1e-3,
                        f"z_eq {mine} vs CAMB {self.derived['zeq']}")

    def test_age_within_camb_spline_accuracy(self):
        mine = self.bg.age_Gyr()
        theirs = self.res.physical_time(0.0)
        self.assertLess(abs(mine / theirs - 1.0), 5e-5,
                        f"age {mine} vs CAMB {theirs}")

    def test_age_matches_integral_of_cambs_own_Hz(self):
        """Discriminates: is the age offset ours or CAMB's?

        Integrating CAMB's published H(z) must reproduce OUR age far better
        than CAMB's own physical_time() does. If this test ever fails while
        test_age_within_camb_spline_accuracy passes, the fault has moved to
        our integrator and the AUDIT.md note must be revisited.
        """
        try:
            from scipy.integrate import quad
        except ImportError:                            # pragma: no cover
            self.skipTest("scipy not installed")
        MPC_KM = 3.085677581491367e19
        f = lambda u: 1.0 / self.res.hubble_parameter(math.exp(u) - 1.0)
        v, _ = quad(f, 0.0, math.log(1 + 3e7), epsabs=0, epsrel=1e-11,
                    limit=800)
        age_from_camb_Hz = v * MPC_KM / GYR
        mine = self.bg.age_Gyr()
        theirs = self.res.physical_time(0.0)
        self.assertLess(
            abs(mine / age_from_camb_Hz - 1.0),
            abs(theirs / age_from_camb_Hz - 1.0),
            "our age is now further from the integral of CAMB's own H(z) "
            "than CAMB's physical_time() is: the offset is ours after all")
        self.assertLess(abs(mine / age_from_camb_Hz - 1.0), 5e-6)


@unittest.skipUnless(HAVE_CAMB, "CAMB not installed")
class TestV7RegressionAgainstCAMB(unittest.TestCase):
    """Quantifies what the v7 approximation actually cost.

    Kept as a test so the improvement cannot silently regress.
    """

    @classmethod
    def setUpClass(cls):
        cls.p = get_parameters("planck18_TTTEEE_lowE_lensing_BAO")
        cls.bg = Background(cls.p)
        cls.res = build_camb(cls.p)

    def _v7_H(self, a):
        """v7's three-fluid H(a), reproduced inline so the test is
        self-contained and does not depend on the legacy package layout."""
        H0 = self.p.H0 * 1000.0 / MPC
        Om, Or = 0.3111, 9.1e-5
        Ol = 1.0 - Om - Or
        return H0 * math.sqrt(Or / a ** 4 + Om / a ** 3 + Ol)

    def test_v8_beats_v7_at_every_redshift(self):
        for z in (1.0, 10.0, 100.0, 1000.0, 3387.0, 1e5, 1e7):
            a = 1.0 / (1.0 + z)
            theirs = self.res.hubble_parameter(z)
            e7 = abs(self._v7_H(a) * 3.085677581491367e19 / theirs - 1.0)
            e8 = abs(self.bg.H_km_s_Mpc(a) / theirs - 1.0)
            self.assertLess(e8, e7,
                            f"z={z}: v8 error {e8:.2e} not better than "
                            f"v7 error {e7:.2e}")

    def test_v7_error_was_order_1e_3(self):
        """Documents the size of the defect that was fixed."""
        worst = max(abs(self._v7_H(1.0 / (1.0 + z)) * 3.085677581491367e19
                        / self.res.hubble_parameter(z) - 1.0)
                    for z in (100.0, 1000.0, 1e5))
        self.assertGreater(worst, 1e-3)


if __name__ == "__main__":
    unittest.main(verbosity=2)
