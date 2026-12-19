"""Checks of the square-cell reference, symmetry reduction and Euler transport."""
import unittest

import numpy as np

from immortalis.gas import drift, primitive
from validation import oblique as wave


class ObliqueTests(unittest.TestCase):
    def test_reference_by_tensor_quadrature(self):
        pts, weights = np.polynomial.legendre.leggauss(10)
        area = weights[:, None]*weights[None, :]/4
        n, time = 60, .037
        for direction, k in (("axis", (5, 0)), ("oblique", (3, 4))):
            a, b = np.asarray(k)/5
            for polarization in ("vertical", "in_plane"):
                q = wave.exact(n, time, direction, polarization)
                for i, j in ((0, 0), (7, 0), (10, q.shape[2]-1)):
                    x = (i + pts[:, None]/2)/n
                    y = (j + pts[None, :]/2)/n
                    theta = 2*np.pi*(k[0]*x+k[1]*y-5*time)
                    rho = 1 + .25*np.cos(theta)
                    v = .5*np.sin(theta)
                    if polarization == "vertical":
                        ux, uy, uz = a, b, v
                    else:
                        ux, uy, uz = a - b*v, b + a*v, 0.
                    energy = (.03**2/(5/3))/(2/3) + rho*(ux**2+uy**2+uz**2)/2
                    expected = [np.sum(value*area) for value in (rho, rho*ux, rho*uy, rho*uz, energy)]
                    np.testing.assert_allclose(q[:, i, j, 0], expected, atol=2e-15, rtol=0)

    def test_one_period_and_bulk_integrals(self):
        for direction in wave.MODES:
            for p in wave.POLARIZATIONS:
                first = wave.exact(120, 0., direction, p)
                last = wave.exact(120, .2, direction, p)
                np.testing.assert_allclose(first, last, rtol=0, atol=1e-14)
                bulk = first.mean(axis=(1, 2, 3))
                normal = [1., 0., 0.] if direction == "axis" else [.6, .8, 0.]
                energy = .5 + wave.PRESSURE/(wave.GAMMA-1)
                if p != "none":
                    energy += .5**2/4
                np.testing.assert_allclose(bulk, [1., *normal, energy], atol=2e-15, rtol=0)

    def test_tiling_preserves_two_direction_update(self):
        n = 60
        q = wave.exact(n, .013, "oblique", "in_plane")
        self.assertEqual(q.shape, (5, 20, 15, 1))
        repeat = (1, 3, 4, 1)
        full = np.tile(q, repeat)
        for _ in range(4):
            q, small_cfl = drift(q, 1/n, .002, limiter="mc")
            full, full_cfl = drift(full, 1/n, .002, limiter="mc")
            np.testing.assert_allclose(np.tile(q, repeat), full, atol=1e-14, rtol=0)
            self.assertAlmostEqual(small_cfl, full_cfl, places=13)

    def test_removing_shear_protects_pressure(self):
        for limiter in wave.LIMITERS:
            row, state = wave.run(60, 96, "oblique", "none", limiter)
            np.testing.assert_allclose(primitive(state)[2], wave.PRESSURE, rtol=0, atol=1e-14)
            self.assertLess(row["peak"]["pressure_evolution"], 1e-11)
            self.assertGreater(row["peak"]["density"], .01)

    def test_conservative_shear_and_refinement(self):
        for limiter in wave.LIMITERS:
            coarse, _ = wave.run(60, 144, "oblique", "in_plane", limiter)
            fine, _ = wave.run(120, 144, "oblique", "in_plane", limiter)
            self.assertLess(fine["peak"]["pressure_evolution"], coarse["peak"]["pressure_evolution"])
            for row in (coarse, fine):
                self.assertLessEqual(row["peak_cfl"], .45)
                self.assertLess(max(row["peak_balance"].values()), 1e-13)
                self.assertEqual(row["limited_faces"], 0)
                self.assertGreater(row["pressure_budget"]["kinetic_loss"], .1)
                self.assertLess(abs(row["pressure_budget"]["closure_residual"]), 1e-10)

    def test_entropy_drift_responds_to_heat_and_density_mixing(self):
        q = wave.exact(60, .01, "oblique", "none")
        hot = q.copy()
        hot[4] += wave.PRESSURE/(wave.GAMMA-1)
        change = wave.entropy_drift(hot, q)
        self.assertAlmostEqual(change["net"], np.log(2.), places=12)
        self.assertEqual(change["density_term"], 0.)
        flat = q.mean(axis=(1, 2, 3), keepdims=True)
        mixed = wave.entropy_drift(flat, q)
        self.assertAlmostEqual(mixed["pressure_term"], 0., places=12)
        self.assertGreater(mixed["density_term"], 0.)
        self.assertAlmostEqual(wave.entropy_drift(q, flat)["net"], -mixed["net"])

    def test_inputs_and_unsupported_harmonics(self):
        for n, steps, direction, p, method in (
                (30, 96, "oblique", "vertical", "mc"), (60, 0, "axis", "none", "mc"),
                (60, 93, "axis", "none", "mc"), (60, 96, "tilted", "vertical", "mc"),
                (60, 96, "axis", "normal", "mc"), (60, 96, "axis", "none", "other")):
            with self.assertRaises(ValueError):
                wave.run(n, steps, direction, p, method)
