"""Synthetic checks for the two gravity grids crossed with two gas limiters."""
import unittest

import numpy as np

from validation.force_study import factorial
from validation.measure import FIELDS, modes


def spectra(z, reference=False):
    """Conjugate pairs on the upper edge of each band, with distinct reference norms."""
    x, y, k = modes(64)
    a = np.zeros(x.size, dtype=complex)
    for n in (2, 4, 8):
        value = n if reference else z
        axis = (y == 0) & (k == 0)
        a[axis & (x == n)] = value
        a[axis & (x == -n)] = np.conj(value)
    vector = np.stack((a, -2 * a, 3 * a))
    return dict(gas=a, cold=2 * a, gas_u=vector, cold_momentum=-vector, pressure=4 * a)


class ForceFactorialTests(unittest.TestCase):
    def test_opposite_gravity_responses_have_equal_norm_but_interact(self):
        states = dict(dense=spectra(1), retain=spectra(1j),
                      mcdense=spectra(-1), mcretain=spectra(-1j))
        result = factorial(states, spectra(None, reference=True))
        # The two gravity changes are i-1 and 1-i. Subtracting their norms
        # would miss the interaction, which has twice either magnitude.
        expected = dict(gravity_minmod=abs(1j - 1), gravity_mc=abs(1 - 1j),
                        limiter_coarse=2, limiter_retained=2, interaction=abs(2 - 2j))
        self.assertEqual(result.keys(), expected.keys())
        for name, amplitude in expected.items():
            for band, den in (("0_2", 2), ("2_4", 4), ("4_8", 8)):
                for field in FIELDS:
                    self.assertAlmostEqual(result[name][band][field], amplitude / den)

    def test_additive_changes_have_zero_interaction(self):
        states = dict(dense=spectra(1), retain=spectra(1 + 2j),
                      mcdense=spectra(-2), mcretain=spectra(-2 + 2j))
        result = factorial(states, spectra(1))
        for name, expected in (("gravity_minmod", 2), ("gravity_mc", 2),
                               ("limiter_coarse", 3), ("limiter_retained", 3),
                               ("interaction", 0)):
            for band in result[name].values():
                for field in FIELDS:
                    self.assertAlmostEqual(band[field], expected)
