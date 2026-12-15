"""Checks for the matched sampling experiment and fixed-particle readout."""
from pathlib import Path
import tempfile
import unittest

import numpy as np

from tests.test_twofluid import model
from validation.cosmic import initial
from validation.measure import modes
from validation.refinement_split import bands, checked_spectra, gas_window, project, split


class MatchedResolutionTests(unittest.TestCase):
    def test_independent_cell_and_particle_grids(self):
        tab = model()
        a = initial(tab, 32, matched=True)
        b = initial(tab, 32, matched=True, particle_n=40)
        c = initial(tab, 40, matched=True)
        self.assertEqual(b[0].shape, (3, 40**3))
        self.assertEqual(b[3].n, 32)
        np.testing.assert_array_equal(a[2], b[2])
        for j in (0, 1):
            np.testing.assert_array_equal(b[j], c[j])
        self.assertEqual(a[4].params.canonical_dict(), c[4].params.canonical_dict())
        for bad in (16, 33, 40., False):
            with self.assertRaises(ValueError):
                initial(tab, 32, matched=True, particle_n=bad)

    def test_complex_phase_and_common_reference(self):
        # Even with identical amplitudes, changing phase moves the field.
        coarse = np.array([2j])
        middle = np.array([-2.])
        fine = np.array([2.])
        d = split(coarse, middle, fine)
        self.assertAlmostEqual(d["first"], np.sqrt(2.))
        self.assertAlmostEqual(d["second"], 2.)
        self.assertAlmostEqual(d["cross"], -4.)
        self.assertAlmostEqual(d["joint"], np.sqrt(2.))

    def test_exact_cancellation(self):
        x = np.array([1+2j, 1-2j])
        d = split(x, 3*x, x)
        self.assertAlmostEqual(d["first"], 2.)
        self.assertAlmostEqual(d["second"], 2.)
        self.assertAlmostEqual(d["cross"], -8.)
        self.assertEqual(d["joint"], 0.)

    def test_invalid_vectors(self):
        x = np.ones((3, 4))
        for other in (np.zeros_like(x), np.ones(4), x*np.nan, x*np.inf):
            with self.assertRaises(ValueError):
                split(x, x, other)

    def test_shell_boundaries(self):
        k = modes(64)
        one = np.ones((3, k.shape[1]))
        changed = one.copy()
        # Modes on the boundary are included only in the lower shell.
        changed[:, np.sum(k*k, axis=0) == 16] = 2.
        values = bands([{"v": a} for a in (one, changed, one)], ["v"])
        self.assertEqual(values["0_2"]["v"]["first"], 0.)
        self.assertGreater(values["2_4"]["v"]["first"], 0.)
        self.assertEqual(values["4_8"]["v"]["first"], 0.)

    def test_fixed_particle_readout(self):
        # One particle straddles the periodic seam. Derive its two nonzero
        # weights directly from its location and compare every stored mode.
        x = np.array([[31.75], [1.], [0.]])
        u = np.array([[1.], [-2.], [3.]])
        field = project(x, u, 32, 32.)
        kx, ky, _ = modes(32)
        expected = (.75 + .25*np.exp(2j*np.pi*kx/32))*np.exp(-2j*np.pi*ky/32)
        np.testing.assert_allclose(field["cold"], expected, rtol=0, atol=1e-14)
        np.testing.assert_allclose(field["cold_momentum"], u*expected, rtol=0, atol=1e-14)

    def test_gas_cell_average(self):
        # Integrate a separable wave directly over each cell.
        k = np.array([[0, 2, -3], [0, -1, 4], [0, 6, -2]])
        def mean(n):
            nodes, weights = np.polynomial.legendre.leggauss(12)
            wave = np.exp(1j*np.pi*k[..., None]*nodes/n)
            return np.prod(wave @ weights / 2, axis=0)
        np.testing.assert_allclose(gas_window(k) * mean(128), mean(64), atol=1e-14, rtol=0)

    def test_reject_mismatched_evidence(self):
        k = modes(64)
        scalar = np.ones((3, k.shape[1]), complex)
        vector = np.stack([scalar]*3, axis=1)
        data = dict(a=np.geomspace(.05, 1/3, 3), k=k, gas=scalar, cold=scalar,
                    gas_u=vector, cold_momentum=vector, pressure=scalar)
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "test.npz"
            np.savez(path, **data)
            checked_spectra(path)
            for item in (dict(k=k[:, ::-1]), dict(a=[.05, .1, 1/3]),
                         dict(gas_u=scalar), dict(pressure=scalar*np.nan)):
                np.savez(path, **{**data, **item})
                with self.assertRaises((AssertionError, ValueError)):
                    checked_spectra(path)
