"""Unit and integration tests for optional force refinement."""
import os
import unittest
import numpy as np
from immortalis.gas import _prolong, _restrict, gravity, coupled, StepLimit, gas_self_delta
from immortalis.particles import Mesh
from validation.force_waves import wave
from validation.ramses.cases import case


class ForceTests(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(891)
        self.ic = case("forcing", 8)
        self.mesh = self.ic[3]
        self.fine = Mesh(16, self.mesh.length)

    def test_density_transfer_and_periodic_wrap(self):
        d = self.rng.uniform(.1, 2., (8,)*3)
        p = _prolong(d)
        np.testing.assert_array_equal(p[::2, ::2, ::2], d)
        self.assertAlmostEqual(p[-1, -1, -1], d[np.ix_(*([[-1, 0]]*3))].mean())
        self.assertAlmostEqual(d.mean(), p.mean())
        self.assertTrue(p.min() >= d.min() and p.max() <= d.max())

    def test_weighted_transpose(self):
        d = self.rng.uniform(.3, 1.8, (8,)*3)
        f = self.rng.normal(size=(3, 16, 16, 16))
        np.testing.assert_allclose((f*_prolong(d)).mean((1,2,3)),
                                   (_restrict(f)*d).mean((1,2,3)), atol=1.e-16, rtol=0)

    def test_net_impulse_and_translation(self):
        x, _, gas = self.ic[:3]
        x = x + self.rng.normal(size=x.shape)*12.
        fb = .16
        f, g = gravity(x, gas, self.mesh, fb, force_mesh=self.fine)
        np.testing.assert_allclose((1-fb)*f.mean(1) + fb*(g*gas[0]).mean((1,2,3)),
                                   0., atol=1.e-14)
        shift = np.array([[20.], [-40.], [160.]])
        other = np.roll(gas, (1, -2), axis=(1, 2))
        h, j = gravity(x + shift, other, self.mesh, fb, force_mesh=self.fine)
        np.testing.assert_allclose(f, h, rtol=0, atol=2.e-13)
        np.testing.assert_allclose(np.roll(g, (1, -2), axis=(1,2)), j, rtol=0, atol=2.e-13)

    def test_analytic_cold_wave(self):
        for m in (1, 3):
            r = wave(16, m)
            self.assertLess(r["double"]["cold_particle"], .4*r["base"]["cold_particle"])

    def test_self_correction_does_not_modify_mixed_forces(self):
        x, _, gas = self.ic[:3]
        x = x + self.rng.normal(size=x.shape)
        gas[0] = self.rng.uniform(.5, 1.5, gas[0].shape)
        gas[0] /= gas[0].mean()
        uniform = gas.copy()
        uniform[0] = 1.
        fb = .16
        corr = gas_self_delta(self.mesh, self.fine)
        refined = dict(force_mesh=self.fine)
        a, b = gravity(x, gas, self.mesh, fb, **refined, gas_correction=corr)
        # Independently add the coarse gas contribution to the fine cold
        # contribution after subtracting the cold contribution on the coarse grid.
        cold = gravity(x, uniform, self.mesh, fb, **refined)[1]
        baseline = gravity(x, gas, self.mesh, fb)[1]
        old_cold = gravity(x, uniform, self.mesh, fb)[1]
        np.testing.assert_allclose(b, cold + baseline - old_cold, atol=2e-14, rtol=0)
        np.testing.assert_array_equal(a, gravity(x, gas, self.mesh, fb, **refined)[0])
        np.testing.assert_allclose((1-fb)*a.mean(1)+fb*(b*gas[0]).mean((1,2,3)), 0., atol=1e-14)

    def test_corrected_self_wave(self):
        result = wave(8, 1)
        self.assertLess(result["retained"]["gas_cell"], 1e-12)
        self.assertGreater(result["double"]["gas_cell"], .01)
        with self.assertRaises(ValueError):
            next(coupled(*self.ic, 24, retain_gas_self=True))

    def test_geometry_and_factor(self):
        for n, side in ((8, 160.), (16, 80.)):
            with self.assertRaises(ValueError):
                gravity(self.ic[0], self.ic[2], self.mesh, .16, force_mesh=Mesh(n, side))
        for bad in (0, True, 1.5, 3):
            with self.assertRaises(ValueError):
                next(coupled(*self.ic, 24, force_factor=bad))

    def test_default_unchanged_and_adaptive_bound(self):
        a = list(coupled(*self.ic, 24))
        b = list(coupled(*self.ic, 24, force_factor=1))
        for old, new in zip(a, b, strict=True):
            for value, ref in zip(old, new, strict=True):
                np.testing.assert_array_equal(value, ref)
        fast = list(self.ic)
        fast[1][0] = 8000.
        with self.assertRaises(StepLimit):
            list(coupled(*fast, 1, force_factor=2))
        stats = {}
        states = list(coupled(*fast, 1, adaptive=True, force_factor=2, stats=stats))
        self.assertLess(stats["max_substep_motion"], .5)
        self.assertGreater(stats["bisections"], 0)
        self.assertAlmostEqual(states[-1][3][0].mean(), 1., places=13)

    @unittest.skipUnless(os.getenv("IMMORTALIS_KERNELS"), "Optional native backend")
    def test_native_matches_numpy(self):
        from immortalis.native import Kernels
        native = Kernels(os.environ["IMMORTALIS_KERNELS"], 2)
        a = coupled(*self.ic, 24, force_factor=2, retain_gas_self=True)
        b = coupled(*self.ic, 24, force_factor=2, retain_gas_self=True, backend=native)
        for slow, fast in zip(a, b, strict=True):
            for ref, value in zip(slow, fast, strict=True):
                np.testing.assert_allclose(ref, value, rtol=0, atol=3.e-12)
