import unittest
try:
    import numpy as np
except ImportError:
    np = None


@unittest.skipIf(np is None, "NumPy optional")
class GridRefinement(unittest.TestCase):
    def test_cell_centre_phase(self):
        from validation.refine import refine_grid
        def wave(n):
            x,y,z = (np.indices((n,)*3)+.5)/n
            return np.sin(2*np.pi*(x+2*y-3*z)+.17)
        np.testing.assert_allclose(refine_grid(wave(16),47.),wave(32),atol=1e-13,rtol=0)
