"""Independent checks of the analytic reference, pressure budget and controls."""
import unittest

import numpy as np

from immortalis.gas import primitive
from validation import transport_isolation as wave


class TransportIsolationTests(unittest.TestCase):
    def test_cell_averages_and_return_at_one_period(self):
        n, t = 64, .071
        cs, forced, shear = wave.CASES["supported"]
        theta = 2*np.pi*6*(np.arange(n)/n-t)
        q, p = wave.exact(n, t, cs, forced, shear)
        d = 1 + .25*np.sinc(6/n)*np.cos(theta)
        # Integral of (1 + A cos x)*V sin x includes the second harmonic.
        m = .5*(np.sinc(6/n)*np.sin(theta) + .125*np.sinc(12/n)*np.sin(2*theta))
        np.testing.assert_allclose(q[0, :, 0, 0], d, rtol=0, atol=1e-14)
        np.testing.assert_allclose(q[2, :, 0, 0], m, rtol=0, atol=1e-14)
        other, mean = wave.exact(n, t + 1/6, cs, forced, shear, order=24)
        np.testing.assert_allclose(q, other, rtol=0, atol=1e-14)
        np.testing.assert_allclose(p, mean, rtol=0, atol=1e-14)

    def test_pressure_support_integrates_exactly(self):
        n, t, cs = 128, .052, .30
        q, _ = wave.exact(n, t, cs, True, .5)
        a = wave.acceleration(n, t, cs, True)
        faces = (np.arange(n+1)-.5)/n
        p = .6*cs**2*(1+.25*np.cos(12*np.pi*(faces-t)))**(5/3)
        np.testing.assert_allclose((q[0]*a[0]).ravel()/n, np.diff(p), atol=1e-15, rtol=0)
        self.assertAlmostEqual(float(np.sum(q[0]*a[0])), 0., places=12)
        np.testing.assert_array_equal(a[1:], 0.)
        np.testing.assert_array_equal(wave.acceleration(n, t, cs, False), 0.)

    def test_pressure_bias_is_positive_for_shear_only(self):
        moving, p = wave.exact(64, .02, .03, True, .5)
        no_shear, p0 = wave.exact(64, .02, .03, True, 0.)
        np.testing.assert_array_equal(p, p0)
        self.assertTrue(np.all(primitive(moving)[2] > p))
        np.testing.assert_allclose(primitive(no_shear)[2], p, atol=5e-16, rtol=0)

    def test_kinetic_loss_becomes_internal_energy(self):
        q, p = wave.exact(64, .037, .03, False, .5)
        altered = q.copy()
        altered[2] *= .5
        b = wave.pressure_budget(altered, q, p, 0.)
        self.assertGreater(b["kinetic_loss"], 0.)
        self.assertLess(abs(b["closure_residual"]), 1.e-11)
        with self.assertRaises(ArithmeticError):
            wave.pressure_budget(altered, q, p, .1)

    def test_periodic_balance_and_resolution(self):
        for method in wave.LIMITERS:
            coarse, _ = wave.run(64, 96, "free", method)
            fine, _ = wave.run(128, 96, "free", method)
            self.assertLess(fine["peak"]["pressure_evolution"], coarse["peak"]["pressure_evolution"])
            self.assertLess(max(fine["peak_balance"].values()), 1e-13)
            self.assertEqual(fine["pressure_budget"]["source_work"], 0.)
            self.assertEqual(fine["limited_faces"], 0)
            self.assertTrue(0 < fine["peak_cfl"] <= .45)

    def test_supported_shear_control(self):
        shear, _ = wave.run(128, 96, "cold_supported", "minmod")
        flat, _ = wave.run(128, 96, "cold_no_shear", "minmod")
        self.assertGreater(shear["peak"]["pressure_evolution"], flat["peak"]["pressure_evolution"])
        self.assertLess(max(shear["peak_balance"].values()), 1e-13)
        for n, steps in ((8, 96), (64, 0), (64, 97)):
            with self.assertRaises(ValueError):
                wave.run(n, steps, "supported", "mc")
