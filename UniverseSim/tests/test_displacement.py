"""Zel'dovich displacement, linear velocity and growth rate.

Tolerances are argued at each assertion. Spectral identities are exact up
to FFT roundoff; the particle test is limited by second-order terms; the
growth-rate checks are limited by the physics differences named there.
"""
import math
import unittest

try:
    import numpy as np
except ImportError:
    np = None
else:
    from immortalis.field import (draw, wavenumbers, wavevectors, displacement,
                                  peculiar_velocity, linear_power, linear_growth)
try:
    import camb
except ImportError:
    camb = None
try:
    from scipy.integrate import solve_ivp
except ImportError:
    solve_ivp = None

MPC_KM = 3.085677581491367e19


def spectral_divergence(psi, length):
    kx, ky, kz = wavevectors(psi.shape[1], length)
    return np.fft.ifftn(1j*(kx*np.fft.fftn(psi[0]) + ky*np.fft.fftn(psi[1])
                            + kz*np.fft.fftn(psi[2]))).real


def band_limited(n, length, kmax_fraction=1.0):
    k = wavenumbers(n, length)
    return k, np.where((k > 0) & (k < kmax_fraction*np.pi*n/length), 1/(1+k**2), 0.)


@unittest.skipIf(np is None, "NumPy optional")
class DisplacementTests(unittest.TestCase):
    L = 80.

    def setUp(self):
        self.k, self.power = band_limited(16, self.L)
        self.delta = draw(self.power, self.L, 7)

    def test_divergence_recovers_delta(self):
        # Exact identity for every retained mode; only FFT roundoff remains.
        psi = displacement(self.delta, self.L)
        self.assertEqual(psi.shape, (3,) + self.delta.shape)
        np.testing.assert_allclose(-spectral_divergence(psi, self.L), self.delta,
                                   atol=1e-14*abs(self.delta).max()*self.delta.size**0.5)

    def test_curl_free(self):
        psi = displacement(self.delta, self.L)
        kx, ky, kz = wavevectors(16, self.L)
        fx, fy, fz = (np.fft.fftn(c) for c in psi)
        curl = abs(ky*fz - kz*fy) + abs(kz*fx - kx*fz) + abs(kx*fy - ky*fx)
        self.assertLess(curl.max(), 1e-12*abs(fx).max())

    def test_plane_wave_sign(self):
        # delta = A cos(kx) => psi_x = -(A/k) sin(kx): matter flows into the peak.
        n, A = 16, 1e-2
        x = np.arange(n) * self.L / n
        kf = 2*np.pi/self.L * 3
        delta = np.broadcast_to(A*np.cos(kf*x)[:, None, None], (n, n, n)).copy()
        psi = displacement(delta, self.L)
        expect = -(A/kf)*np.sin(kf*x)
        np.testing.assert_allclose(psi[0][:, 0, 0], expect, atol=1e-15)
        np.testing.assert_allclose(psi[1:], 0, atol=1e-15)
        self.assertLess(psi[0][1, 0, 0], 0)   # just right of the peak, moving left

    def test_velocity_is_aHf_psi(self):
        # Scalar f: v must equal a H f psi exactly (up to roundoff), in km/s.
        a, H, f = 0.01, 1.2e-15, 0.98
        psi = displacement(self.delta, self.L)
        v = peculiar_velocity(self.delta, f, self.L, a, H)
        np.testing.assert_allclose(v, a*H*f*MPC_KM*psi, rtol=0,
                                   atol=1e-13*abs(v).max())

    def test_scale_dependent_f(self):
        # f(k) applied per mode: a single-pair field picks up exactly its f.
        p = np.zeros_like(self.power)
        p[0, 0, 2] = p[0, 0, -2] = 1
        delta = draw(p, self.L, 3)
        f = np.where(self.k > 0, 1 - 0.01*self.k, 0)
        v = peculiar_velocity(delta, f, self.L, 0.1, 2e-17)
        psi = displacement(delta, self.L)
        np.testing.assert_allclose(v, 0.1*2e-17*MPC_KM*f[0, 0, 2]*psi,
                                   atol=1e-13*abs(v).max())

    def test_zeldovich_particles_reproduce_delta(self):
        # Independent of the spectral algebra: move a particle lattice by psi,
        # deposit with cloud-in-cell and compare with the first-order
        # prediction. Particles start at cell centres, where CIC is smooth
        # (on a node it has a kink and no linearization). Node j then gets,
        # to first order, a difference of psi_i between the particles either
        # side of it along axis i, averaged over the four neighbours in the
        # other two axes: per axis a factor (exp(-i k_i h) - 1)/h in place of
        # i k_i and (1 + exp(-i k_j h))/2 on the others. The residual is then
        # second order in the displacement and grows linearly with A.
        n = 32
        k, p = band_limited(n, self.L, 0.5)
        base = draw(p, self.L, 11)
        h = self.L / n
        errors = []
        for amplitude in (1e-3, 1e-2):
            delta = base * amplitude / base.std()
            psi = displacement(delta, self.L)
            pos = ((np.indices((n, n, n)) + 0.5) * h + psi).reshape(3, -1) / h
            rho = np.zeros((n, n, n))
            i0 = np.floor(pos).astype(int)
            w1 = pos - i0
            for dx in (0, 1):
                for dy in (0, 1):
                    for dz in (0, 1):
                        w = ((w1[0] if dx else 1-w1[0]) * (w1[1] if dy else 1-w1[1])
                             * (w1[2] if dz else 1-w1[2]))
                        np.add.at(rho, ((i0[0]+dx) % n, (i0[1]+dy) % n, (i0[2]+dz) % n), w)
            q = 2*np.pi*np.fft.fftfreq(n, d=h)
            axes = ((slice(None), None, None), (None, slice(None), None), (None, None, slice(None)))
            diff = [((np.exp(-1j*q*h) - 1)/h)[a] for a in axes]
            avg = [((1 + np.exp(-1j*q*h))/2)[a] for a in axes]
            predicted = sum(diff[i]*avg[(i+1) % 3]*avg[(i+2) % 3]*np.fft.fftn(psi[i])
                            for i in range(3))
            measured = np.fft.fftn(rho - 1)
            use = p > 0
            errors.append(np.linalg.norm((measured - predicted)[use])
                          / np.linalg.norm(predicted[use]))
        self.assertLess(errors[0], 2e-3)
        # Second order: ten times the amplitude, roughly ten times the error.
        self.assertGreater(errors[1] / errors[0], 5)
        self.assertLess(errors[1] / errors[0], 20)
        # And the predicted field is delta itself up to the discrete-difference
        # factor, which tends to 1 as kh -> 0: check the sign on the longest mode.
        target = np.fft.fftn(delta)
        lo = (k > 0) & (k < 1.01*2*np.pi/self.L)
        self.assertTrue(np.all((predicted[lo] / target[lo]).real > 0.9))

    def test_bad_input(self):
        with self.assertRaises(ValueError):
            displacement(np.zeros((4, 4, 5)), 1.)
        with self.assertRaises(ValueError):
            displacement(self.delta, 0.)
        nyq = np.zeros((16, 16, 16)); nyq[::2] = 1; nyq[1::2] = -1   # pure Nyquist mode
        with self.assertRaises(ValueError):
            displacement(nyq, self.L)
        for a, H in [(0, 1e-17), (1.5, 1e-17), (0.5, -1), (0.5, np.nan)]:
            with self.assertRaises(ValueError):
                peculiar_velocity(self.delta, 1., self.L, a, H)
        with self.assertRaises(ValueError):
            peculiar_velocity(self.delta, np.nan, self.L, 0.5, 1e-17)

    def test_replay(self):
        a = displacement(self.delta, self.L)
        np.testing.assert_array_equal(a, displacement(self.delta.copy(), self.L))


@unittest.skipIf(np is None or camb is None, "NumPy and CAMB optional")
class GrowthRateTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.L, cls.n = 800., 16
        cls.k = wavenumbers(cls.n, cls.L)
        cls.zs = [99, 9]
        cls.history = list(linear_growth(cls.k, cls.L, cls.zs))
        cls.mask = (cls.k > 0) & (cls.k < np.pi*cls.n/cls.L)

    def test_power_matches_linear_power(self):
        # Extra CAMB output redshifts must not move P(k) materially. CAMB's
        # own time stepping depends weakly on the output list, so this is a
        # 1e-5 statement, not bit identity.
        plain = dict(linear_power(self.k, self.L, self.zs))
        for z, power, f in self.history:
            np.testing.assert_array_equal(power > 0, self.mask)
            np.testing.assert_allclose(power, plain[z], rtol=1e-5)
            np.testing.assert_array_equal(f > 0, self.mask)

    def test_physical_range(self):
        # Matter-dominated era with Lambda negligible: f is just below 1.
        for z, power, f in self.history:
            self.assertTrue(np.all((f[self.mask] > 0.97) & (f[self.mask] < 1.0)))

    def test_step_convergence(self):
        # Central difference error is O(dlna^2); halving the step must move f
        # by far less than the physics differences tested below (1e-4).
        coarse = list(linear_growth(self.k, self.L, [9], dlna=0.02))[0][2]
        fine = self.history[1][2]
        self.assertLess(abs(coarse - fine)[self.mask].max(), 5e-5)

    @unittest.skipIf(solve_ivp is None, "SciPy optional")
    def test_against_immortalis_growth_ode(self):
        # Independent check: the scale-independent growth ODE for CDM+baryons
        # on the Immortalis background,
        #   D'' + (2 + dlnH/dlna) D' = 1.5 Omega_cb(a) D,  ' = d/dlna,
        # started frozen (Meszaros) at a = 1e-7. At z = 9 baryons have caught
        # up with CDM and the box modes are well inside the horizon, so the
        # only expected difference is neutrino free-streaming, a few 1e-4
        # at most for sum m_nu = 0.06 eV. At z = 99 the baryon lag after
        # recombination raises CAMB's total-matter f by ~0.25%, so the ODE is
        # only asserted as a lower bound there.
        from immortalis.cosmology import Background
        bg = Background()
        ocb = bg.Omega_b + bg.Omega_cdm

        def rhs(x, y):
            a, e = math.exp(x), 1e-6
            dlnh = (math.log(bg.E2(a*math.exp(e))) - math.log(bg.E2(a*math.exp(-e)))) / (4*e)
            return [y[1], -(2+dlnh)*y[1] + 1.5*ocb*a**-3/bg.E2(a)*y[0]]

        sol = solve_ivp(rhs, [math.log(1e-7), 0], [1., 0.], rtol=1e-11, atol=1e-14,
                        dense_output=True)
        f_ode = {z: (lambda y: y[1]/y[0])(sol.sol(-math.log(1+z))) for z in self.zs}
        # Restricted to k >= 0.045/Mpc. Toward the box scale the difference
        # rises smoothly (measured 2e-4 at k = 0.05, 1.5e-3 at k = 0.008):
        # CAMB's synchronous-gauge delta_tot carries horizon-scale terms the
        # Newtonian ODE lacks, plus the neutrino free-streaming transition.
        # Recorded in OPEN_QUESTIONS Q11 rather than hidden by a loose bound.
        inside = self.mask & (self.k >= 0.045)
        f9 = self.history[1][2][inside]
        self.assertLess(abs(f9 - f_ode[9]).max(), 3e-4)
        self.assertGreater(abs(self.history[1][2][self.mask] - f_ode[9]).max(), 1e-3)
        f99 = self.history[0][2][self.mask]
        self.assertTrue(np.all(f99 > f_ode[99]))
        self.assertLess(abs(f99 - f_ode[99]).max(), 1.5e-2)

    def test_f_falls_toward_small_scales(self):
        # At z = 9, f at the largest grid k is below f at the smallest. Two
        # effects push the same way (neutrino free-streaming slows small-scale
        # growth; horizon-scale gauge terms raise f on the box scale), so this
        # checks direction only and cannot separate them.
        f = self.history[1][2]
        kk = self.k[self.mask]
        ff = f[self.mask]
        self.assertLess(ff[kk.argmax()], ff[kk.argmin()])

    def test_velocity_scale(self):
        # Sanity on magnitude: with this box and z = 9 the 1D velocity RMS
        # follows from the spectrum, sigma_v^2 = (aHf)^2 sum P/k^2 / (3 L^3).
        from immortalis.cosmology import Background
        bg = Background()
        z, power, f = self.history[1]
        delta = draw(power, self.L, 42)
        a, H = 1/(1+z), bg.H_of_z(z)
        v = peculiar_velocity(delta, f, self.L, a, H)
        with np.errstate(divide="ignore", invalid="ignore"):
            expect = np.sqrt(np.sum(np.where(self.mask, (a*H*MPC_KM*f)**2*power/self.k**2, 0))
                             / (3*self.L**3))
        # One realization of a 16^3 grid dominated by a few long modes:
        # cosmic variance is tens of percent, so this is an order-of-magnitude
        # unit check, not a precision test.
        self.assertLess(abs(v.std(axis=(1, 2, 3)).mean()/expect - 1), 0.5)
