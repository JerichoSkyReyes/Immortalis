"""Test field statistics independently of the background quadrature."""
import unittest

try:
    import numpy as np
except ImportError:
    np = None
else:
    from immortalis.field import draw, shells, wavenumbers, linear_power
try:
    import camb
except ImportError:
    camb = None


@unittest.skipIf(np is None, "NumPy optional")
class FieldTests(unittest.TestCase):
    def setUp(self):
        self.k = wavenumbers(16, 80.)
        self.power = np.where(self.k > 0, 1/(1+self.k**2), 0.)

    def test_units(self):
        self.assertAlmostEqual(self.k[0, 0, -1], 2*np.pi/80.)
        self.assertAlmostEqual(self.k[0, 8, 0], np.pi/5)
        self.assertAlmostEqual(self.k[1, 1, 1], np.sqrt(3)*2*np.pi/80.)

    def test_bad_input(self):
        for size, length in [(5, 8), (2, 1), (12, 0), (12, np.nan)]:
            with self.assertRaises(ValueError):
                wavenumbers(size, length)
        for i, value in [(0,1), (1,-1), (1,np.nan), (1,2.), (1,np.inf)]:
            p = self.power.copy()
            p[0,0,i] = value
            with self.assertRaises(ValueError):
                draw(p, 80, 42)

    def test_replay_and_phase(self):
        a = draw(self.power, 80, 4)
        self.assertTrue(np.array_equal(a, draw(self.power, 80, 4)))
        self.assertFalse(np.array_equal(a, draw(self.power, 80, 5)))
        np.testing.assert_array_equal(draw(4*self.power, 80, 4), 2*a)
        self.assertLess(abs(a.mean()), 1e-15)

    def test_single_pair(self):
        p = np.zeros_like(self.power)
        p[0,0,1] = p[0,0,-1] = 1
        delta = draw(p, 80, 17)
        self.assertEqual(np.count_nonzero(abs(np.fft.fftn(delta)) > 1e-10), 2)
        np.testing.assert_allclose(delta, -np.roll(delta, 8, axis=2), atol=1e-15)

    def test_shell_parseval(self):
        delta = draw(self.power, 80, 17)
        bins = shells(delta, self.k, self.power, 80)
        self.assertEqual(sum(b["modes"] for b in bins), delta.size-1)
        self.assertAlmostEqual(sum(b["modes"]*b["sample"] for b in bins)/80**3,
                               delta.var(), places=14)

    def test_ensemble_power(self):
        # For real Gaussian fields, var(mean square) = 2 sum(P^2)/V^2.
        variances = [draw(self.power, 80, i).var() for i in range(64)]
        error = np.sqrt(2*np.sum(self.power**2)/len(variances))/80**3
        self.assertLess(abs(np.mean(variances)-self.power.sum()/80**3), 5*error)

    @unittest.skipIf(camb is None, "CAMB optional")
    def test_camb_field(self):
        k = wavenumbers(16, 200.)
        history = list(linear_power(k, 200., [99,49,19,9]))
        mask = (k > 0) & (k < np.pi*16/200)
        for z, p in history:
            np.testing.assert_array_equal(p>0, mask)
            self.assertTrue(np.isfinite(draw(p, 200., 42)).all())
        self.assertTrue(np.all(history[-1][1][mask] > history[0][1][mask]))
