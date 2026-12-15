"""Tests for worldsim.rtm (task T22b): residual-terrain gravity on the nested lattice."""
import math
import unittest

from worldsim import rtm
from worldsim.constants import G

RHO = rtm.RHO


class FilterTests(unittest.TestCase):
    def test_sigma_and_half_response_at_cutoff(self):
        self.assertAlmostEqual(rtm.sigma_for_degree(1199), 1706.7, delta=0.5)
        n, lam = 96, 16                       # cells; wavelength in cells
        sig = rtm.sigma_for_degree(1.0, radius=lam / (2 * math.pi))      # sigma in cells for that wavelength
        grid = [math.cos(2 * math.pi * j / lam) for i in range(n) for j in range(n)]
        out = rtm._gaussian_rows(grid, n, sig)
        mid = n // 2
        amp = max(abs(out[mid * n + j]) for j in range(mid - lam, mid + lam))
        self.assertAlmostEqual(amp, 0.5, delta=0.01)


class PrismTests(unittest.TestCase):
    def test_box_matches_a_sum_of_small_cubes(self):
        box, n = (3.0, 5.0, -1.0, 2.0, 0.5, 4.0), 40
        x1, x2, y1, y2, z1, z2 = box
        dx, dy, dz = (x2 - x1) / n, (y2 - y1) / n, (z2 - z1) / n
        want = [0.0, 0.0, 0.0, 0.0]
        for i in range(n):
            x = x1 + (i + 0.5) * dx
            for j in range(n):
                y = y1 + (j + 0.5) * dy
                for k in range(n):
                    z = z1 + (k + 0.5) * dz
                    r = math.sqrt(x * x + y * y + z * z)
                    w = dx * dy * dz / r ** 3
                    want[0] += w * x
                    want[1] += w * y
                    want[2] += w * z
                    want[3] += w * r * r
        for got, exp in zip(rtm.prism(*box), want):
            self.assertAlmostEqual(got / exp, 1.0, delta=2e-4)

    def test_point_on_top_face_and_inside(self):
        gx, gy, gz, v = rtm.prism(-1.0, 1.0, -1.0, 1.0, -2.0, 0.0)    # point at the centre of the top face
        self.assertAlmostEqual(gx, 0.0, places=12)
        self.assertAlmostEqual(gy, 0.0, places=12)
        self.assertLess(gz, 0.0)
        gx, gy, gz, v = rtm.prism(-1.0, 1.0, -1.0, 1.0, -1.0, 1.0)    # centre of a cube: no pull
        self.assertAlmostEqual(gx, 0.0, places=12)
        self.assertAlmostEqual(gz, 0.0, places=12)
        self.assertAlmostEqual(v / 4.0, 2.3800772, places=6)    # potential at a unit cube's centre: 2.3800772
        # a thin wide plate seen from just above its middle pulls like an infinite sheet: 2 pi t
        gz = rtm.prism(-1e4, 1e4, -1e4, 1e4, -1.0, 0.0)[2]
        self.assertAlmostEqual(-gz / (2 * math.pi), 1.0, delta=1e-3)


class LatticeTests(unittest.TestCase):
    def test_bouguer_slab(self):
        t = 100.0
        T = rtm.Terrain.synthetic(lambda x, y, s: t, lambda x, y: 0.0, half=30720.0)
        e = T.effect(10.0, 10.0, t)
        slab = 2 * math.pi * G * RHO * t
        box = -G * RHO * rtm.prism(-30730.0, 30710.0, -30730.0, 30710.0, -t, 0.0)[2]   # the same slab, exact
        self.assertAlmostEqual(-e["g_up"] / box, 1.0, delta=3e-4)
        self.assertAlmostEqual(-e["g_up"] / slab, 1.0, delta=0.003)   # 61 km wide, 100 m thick: 0.15% short
        self.assertLess(math.hypot(e["gx"], e["gy"]), 1e-3 * slab)

    def test_far_block_is_a_point_mass(self):
        t, d = 50.0, 20480.0 + 320.0
        T = rtm.Terrain.synthetic(lambda x, y, s: t if (x > 20480 and x < 21120 and 0 < y < 640) else 0.0,
                                  lambda x, y: 0.0, half=30720.0)
        e = T.effect(0.0, 320.0, 0.0)
        m = RHO * 640.0 ** 2 * t
        self.assertAlmostEqual(e["gx"] / (G * m / d ** 2), 1.0, delta=0.005)
        self.assertAlmostEqual(e["V"] / (G * m / d), 1.0, delta=0.005)
        self.assertGreater(e["g_up"], 0.0)     # mass above the point's level pulls up

    def test_symmetric_and_offset_hills(self):
        hill = lambda cx: (lambda x, y, s: 200.0 if abs(x - cx) < 1000 and abs(y) < 1000 else 0.0)
        flat = lambda x, y: 0.0
        e = rtm.Terrain.synthetic(hill(0.0), flat, half=10240.0).effect(0.0, 0.0, 0.0)
        self.assertLess(math.hypot(e["gx"], e["gy"]), 1e-6 * abs(e["g_up"]))
        e = rtm.Terrain.synthetic(hill(3000.0), flat, half=10240.0).effect(0.0, 0.0, 100.0)
        self.assertGreater(e["gx"], 0.0)            # pulled toward the hill (east, +x)
        self.assertLess(abs(e["gy"]), 1e-6 * e["gx"])

    def test_missing_rock_mirrors_extra_rock(self):
        up = rtm.Terrain.synthetic(lambda x, y, s: 50.0 if x > 500 else 0.0, lambda x, y: 0.0, half=10240.0)
        down = rtm.Terrain.synthetic(lambda x, y, s: -50.0 if x > 500 else 0.0, lambda x, y: 0.0, half=10240.0)
        a, b = up.effect(0.0, 0.0, 0.0), down.effect(0.0, 0.0, 0.0)
        self.assertAlmostEqual(a["gx"], -b["gx"], delta=1e-12)
        self.assertAlmostEqual(a["g_up"], b["g_up"], delta=1e-12)     # above vs below the point: same sign flip twice

    def test_harmonic_correction(self):
        T = rtm.Terrain.synthetic(lambda x, y, s: 0.0, lambda x, y: 100.0, half=640.0)
        self.assertAlmostEqual(T.harmonic_correction(0, 0, 40.0), 4 * math.pi * G * RHO * 60.0, delta=1e-15)
        self.assertEqual(T.harmonic_correction(0, 0, 140.0), 0.0)

    def test_east_north_on_the_map(self):
        # on the +y axis (longitude 0) map +x is east and +y is north (away from the south pole)
        self.assertEqual(rtm.east_north(0.0, 5000.0, 1.0, 0.0), (1.0, 0.0))
        self.assertEqual(rtm.east_north(0.0, 5000.0, 0.0, 1.0), (0.0, 1.0))
        e, n = rtm.east_north(5000.0, 0.0, 0.0, 1.0)   # longitude 90: +y points west
        self.assertAlmostEqual(e, -1.0)
        self.assertAlmostEqual(n, 0.0)


if __name__ == "__main__":
    unittest.main()
