"""Tests of the reionization history (immortalis/reionization.py).

The first groups check what the model fixes on its own: the tanh mid-point
and its inverse, the helium terms, continuity with recombination, and the
optical depth against a closed form in a matter-only universe and against a
fine Simpson rule. The last groups read the stored evidence of
validation/reionization_check.py (runs/reionization_check.json) and, when
CAMB is installed, compare z_re with CAMB directly.
"""

from functools import lru_cache
import json
import math
from pathlib import Path
import unittest

from immortalis.cosmology import Background
from immortalis.parameters import get_parameters
from immortalis.recombination import Recombination
from immortalis.reionization import Reionization

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "reionization_check.json"


def evidence():
    return json.loads(EVIDENCE.read_text(encoding="utf8"))


@lru_cache(maxsize=None)
def background():
    return Background()


@lru_cache(maxsize=None)
def recombination():
    return Recombination(background())


def default(**kw):
    return Reionization(background(), **kw)


class _Params:
    """The few parameter-set fields Reionization reads."""
    omega_b = 0.0224
    tau_reio = None
    name = "matter-only test"

    @staticmethod
    def parameter_hash():
        return "test"


class _MatterOnly:
    """H(z) = H0 (1 + z)^(3/2): dtau/dy is constant, y = (1 + z)^(3/2)."""
    params = _Params()
    H0 = 2.2e-18

    def H(self, a):
        return self.H0 * a ** -1.5


class TestTanh(unittest.TestCase):
    def test_midpoint_and_inverse(self):
        r = default(z_re=7.5)
        self.assertAlmostEqual(r.x_HII(7.5), 0.5, places=15)
        self.assertAlmostEqual(r.redshift_at(0.5), 7.5, places=12)
        for x in (0.01, 0.1, 0.25, 0.75, 0.9, 0.99):
            self.assertAlmostEqual(r.x_HII(r.redshift_at(x)), x, places=12)
        self.assertGreater(r.redshift_at(0.1), r.redshift_at(0.9))

    def test_width_in_y(self):
        """The tanh step is in y = (1+z)^1.5 with dy = 1.5 (1+z_re)^0.5 dz (Planck 2018, footnote)."""
        r = default(z_re=8.0)
        y = lambda z: (1 + z) ** 1.5
        dy = 1.5 * 3.0 * 0.5
        for z in (6.0, 7.5, 8.5, 10.0):
            want = 0.5 * (1 + math.tanh((y(8.0) - y(z)) / dy))
            self.assertAlmostEqual(r.x_HII(z), want, places=14)

    def test_helium_terms(self):
        r = default(z_re=8.0)
        rec = Recombination(background(), helium_fraction=r.Y)
        self.assertAlmostEqual(r.fHe, rec.fHe, places=15)
        # above z = 5.5 only hydrogen and the first electron of helium
        self.assertEqual(r.x_HeII(6.0), 0.0)
        self.assertAlmostEqual(r.x_e_reion(6.0), (1 + r.fHe) * r.x_HII(6.0), places=15)
        # today both electrons of helium are free
        self.assertAlmostEqual(r.x_e_reion(0.0), 1 + 2 * r.fHe, delta=1e-7)
        self.assertAlmostEqual(r.x_HeII(3.5), r.fHe / 2, places=15)
        off = default(z_re=8.0, helium_redshift=None)
        # the hydrogen tanh is 1 - 9e-11 at z = 0 for z_re = 8
        self.assertAlmostEqual(off.x_e_reion(0.0), 1 + r.fHe, delta=1e-9)

    def test_joins_recombination(self):
        r = default(recombination=recombination())
        zs = r.z_start
        # as in CAMB, the tanh is cut at z_start = z_re + 8 dz, where it is 2e-8
        jump = r.x_e(zs - 1e-12) - r.x_e(zs + 1e-12)
        x_s = recombination().x_e(zs)
        self.assertAlmostEqual(jump, (r.fraction - x_s) * r.x_HII(zs), delta=1e-12)
        self.assertLess(jump, 1e-7)
        self.assertEqual(r.x_e(zs + 1.0), recombination().x_e(zs + 1.0))
        self.assertGreater(r.x_e(zs - 1.0), recombination().x_e(zs - 1.0))
        with self.assertRaises(ValueError):
            default().x_e(5.0)

    def test_argument_checks(self):
        with self.assertRaises(ValueError):
            default(z_re=8.0, tau=0.05)
        with self.assertRaises(ValueError):
            default(tau=0.9)
        with self.assertRaises(ValueError):
            default(z_re=8.0, delta_z=0.01)


class TestOpticalDepth(unittest.TestCase):
    def test_matter_only_closed_form(self):
        """With H ~ (1+z)^1.5 the depth has a closed form, equal to a sharp step at y_re to 1e-8."""
        bg = _MatterOnly()
        for z_re in (6.0, 8.0, 11.0):
            r = Reionization(bg, z_re=z_re, helium_redshift=None)
            y_re, dy = (1 + z_re) ** 1.5, 1.5 * math.sqrt(1 + z_re) * 0.5

            def lncosh(u):
                u = abs(u)
                return u + math.log1p(math.exp(-2 * u)) - math.log(2)

            def window_integral(y):      # integral of (1 + tanh((y_re - y)/dy))/2 dy
                return 0.5 * y - 0.5 * dy * lncosh((y_re - y) / dy)
            y_start = (1 + r.z_start) ** 1.5
            want = (r._kappa * r.fraction / bg.H0 * (2.0 / 3.0)
                    * (window_integral(y_start) - window_integral(1.0)))
            self.assertAlmostEqual(r.tau / want, 1.0, delta=1e-12)
            # and the sharp step at y_re to 1e-8, since the tanh is symmetric in y
            sharp = r._kappa * r.fraction / bg.H0 * (2.0 / 3.0) * (y_re - 1.0)
            self.assertAlmostEqual(r.tau / sharp, 1.0, delta=1e-8)

    def test_quadrature_against_simpson(self):
        r = default()
        n = 40000
        h = r.z_start / n
        f = [r.dtau_dz(i * h) for i in range(n + 1)]
        simpson = h / 3 * (f[0] + f[-1] + 4 * sum(f[1:-1:2]) + 2 * sum(f[2:-1:2]))
        self.assertAlmostEqual(r.tau / simpson, 1.0, delta=1e-9)

    def test_round_trip_and_monotonic(self):
        r = default()
        self.assertAlmostEqual(r.tau, r.bg.params.tau_reio, delta=1e-12)
        taus = [r.tau_of_z_re(z) for z in (4.0, 6.0, 8.0, 10.0, 12.0)]
        self.assertTrue(all(a < b for a, b in zip(taus, taus[1:])))
        for t in (0.03, 0.0544, 0.08):
            self.assertAlmostEqual(r.tau_of_z_re(r.z_re_from_tau(t)), t, delta=1e-12)
        self.assertEqual(r.z_re, r.z_re_from_tau(r.bg.params.tau_reio))

    def test_residual_electrons(self):
        """CLASS's definition adds the electrons left from recombination: about 1e-5."""
        r = default(recombination=recombination())
        extra = r.optical_depth(residual=True) - r.tau
        self.assertGreater(extra, 2e-6)
        self.assertLess(extra, 2e-5)

    def test_helium_second_ionization(self):
        r = default(z_re=8.0)
        off = default(z_re=8.0, helium_redshift=None)
        # the extra electron of helium below z ~ 3.5 adds about 2 % to tau
        self.assertAlmostEqual((r.tau - off.tau) / r.tau, 0.024, delta=0.003)

    def test_partial_depth(self):
        r = default()
        self.assertEqual(r.optical_depth(0.0), 0.0)
        self.assertAlmostEqual(r.optical_depth(100.0), r.tau, places=15)
        self.assertLess(r.optical_depth(r.z_re), r.tau)


class TestStoredEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ev = evidence()

    def test_default_solution(self):
        d = self.ev["default_solution"]
        r = Reionization(recombination=recombination())
        for k in ("z_re", "tau", "z_start"):
            self.assertAlmostEqual(r.summary()[k], d["summary"][k], delta=1e-9 * abs(d["summary"][k]) + 1e-12)
        for row in d["table"]:
            self.assertAlmostEqual(r.x_e(row["z"]), row["x_e"], delta=1e-9 * row["x_e"])

    def test_camb(self):
        self.assertLess(self.ev["camb"]["max_z_re_difference"], 1e-4)
        for row in self.ev["camb"]["x_e"]:
            if row["z"] <= 9.0:
                self.assertLess(abs(row["relative"]), 1e-4)

    def test_class(self):
        if "class" not in self.ev:
            self.skipTest("stored record has no CLASS rows")
        c = self.ev["class"]
        self.assertLess(abs(c["tau_from_z_re"]["difference_same_definition"]), 2e-6)
        self.assertLess(c["x_e_relative"]["z_0_7"], 1e-5)
        self.assertLess(abs(c["z_re_from_tau"]["difference"]), 2e-3)

    def test_planck(self):
        for name in ("planck18_TTTEEE_lowE_lensing_BAO", "planck18_TTTEEE_lowE_lensing"):
            row = self.ev["planck2018"][name]["z_re"]
            q = get_parameters(name)
            self.assertEqual(row["planck"], q.reference["z_re"])
            self.assertEqual(row["sigma"], q.reference_sigma["z_re"])
            self.assertLess(abs(row["pull"]), 0.1)
        bf = self.ev["planck2018"]["best_fit_table1"]
        self.assertLessEqual(abs(bf["ours"] - bf["planck"]), 0.005)
        self.assertLess(abs(bf["ours"] - bf["camb"]), 1e-4)

    def test_neutral_fraction_record(self):
        nf = self.ev["neutral_fraction"]
        for row in nf["rows"]:
            self.assertIn("arXiv:", row["source"])
            if row.get("upper_limit"):
                self.assertTrue(row["within_limit"])
        for label in ("A", "B"):
            for k in ("fixed_width", "free_width"):
                t = nf["fits"][label][k]["tau"]
                self.assertTrue(0.02 < t["mean"] < 0.1 and t["sd"] > 0)

    def test_numerics(self):
        self.assertLess(abs(self.ev["numerics"]["relative"]), 1e-9)


class TestAgainstCAMB(unittest.TestCase):
    def test_z_re_from_tau(self):
        try:
            import camb
        except ImportError:
            self.skipTest("camb not installed")
        p = get_parameters()
        Y = 0.2454
        pars = camb.set_params(H0=p.H0, ombh2=p.omega_b, omch2=p.omega_cdm, mnu=p.sum_m_nu_eV,
                               nnu=p.N_eff, num_massive_neutrinos=p.n_massive, YHe=Y,
                               tau=p.tau_reio, neutrino_hierarchy="degenerate")
        pars.Reion.tau_solve_accuracy_boost = 100
        for t in (0.04, 0.0561, 0.08):
            self.assertAlmostEqual(default(helium_fraction=Y).z_re_from_tau(t),
                                   camb.get_zre_from_tau(pars, t), delta=1e-4)


if __name__ == "__main__":
    unittest.main()
