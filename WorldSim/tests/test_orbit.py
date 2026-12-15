"""Regression and independent mechanics checks for the short-arc T11 study."""
import json
import math
from pathlib import Path
import tempfile
import unittest

from worldsim import orbit


def reference():
    return json.loads(orbit.FIXTURE.read_text(encoding="utf8"))


class OrbitTests(unittest.TestCase):
    def test_geocentric_position_chain(self):
        class Geometry:
            def position(self, target, origin, et):
                return {(301, 3): (9., -2., 3.), (399, 3): (1., 2., 4.),
                        (3, 0): (8., 3., 5.), (10, 0): (12., 8., 7.)}[target, origin]
        self.assertEqual(orbit.positions(Geometry(), 0), (8., -4., -1., 3., 3., -2.))

    def test_derivative_uses_only_prior_information(self):
        times = []
        def polynomial(t):
            times.append(t)
            return (1., t, t**2, t**3, t**4, -2*t)
        x = orbit.initial_state(polynomial, 5, 2)
        self.assertEqual(times, [5, 3, 1, -1, -3])
        self.assertEqual(x[6:], (0., 1., 10., 75., 500., -2.))

    def test_relative_forces_against_three_inertial_accelerations(self):
        state = tuple(reference()["arcs"][0]["state_300s"])
        bodies = [(0., 0., 0.), state[:3], state[3:6]]
        mu = [orbit.EARTH, orbit.MOON, orbit.SUN]
        def force(i):
            return tuple(sum(mu[j] * (bodies[j][k] - bodies[i][k])
                             / math.dist(bodies[i], bodies[j])**3
                             for j in range(3) if i != j) for k in range(3))
        expected = tuple(a-b for i in (1, 2) for a, b in zip(force(i), force(0)))
        self.assertLess(math.dist(orbit.derivative(state)[6:], expected), 1e-17)

    def test_two_body_circular_control(self):
        radius = 384400.
        rate = math.sqrt((orbit.EARTH+orbit.MOON)/radius**3)
        x = (radius, 0., 0., 0., 0., 0., 0., rate*radius, 0., 0., 0., 0.)
        final = orbit.integrate(x, 24, False, 28)[-1]
        phase = 28 * orbit.DAY * rate
        self.assertLess(math.dist(final, (radius*math.cos(phase),
                                         radius*math.sin(phase), 0.)), 0.001)

    def test_incomplete_or_invalid_data(self):
        bad = reference()
        bad["arcs"][1]["moon_km"].pop()
        with self.assertRaises(ValueError):
            orbit.replay(bad)
        with tempfile.TemporaryDirectory() as temp:
            f = Path(temp) / "invalid.bsp"
            f.write_bytes(b"unverified kernel")
            with self.assertRaises(ValueError):
                orbit.sample(f)
        for h in (0, -1, 1.5):
            with self.assertRaises(ValueError):
                orbit.integrate((0.,)*12, h)
        with self.assertRaises(ValueError):
            orbit.integrate((0.,)*12, 24)
        with self.assertRaises(ValueError):
            orbit.compare([(0., 0., math.inf)], [(0., 0., 0.)])

    def test_offline_replay(self):
        rows = orbit.replay(reference())
        self.assertEqual(len(rows), 4)
        for row, km in zip(rows.values(), (0.68275, 0.89499, 0.79649, 0.73679), strict=True):
            self.assertAlmostEqual(row["three_body"]["rms_km"], km, delta=0.0001)
            self.assertLess(row["three_body"]["max_km"], 1.50)
            self.assertGreater(row["two_body"]["rms_km"], 13000.)
            ratio = row["step_4h_2h"]["rms_km"] / row["step_2h_1h"]["rms_km"]
            self.assertTrue(15 < ratio < 19)
            self.assertLess(row["step_2h_1h"]["max_km"], 0.010)
            self.assertLess(row["step_1h_30min"]["max_km"], 0.0006)
            self.assertLess(row["step_30min_15min"]["max_km"], 0.00004)
            self.assertAlmostEqual(row["three_body_15min"]["rms_km"], km, delta=0.0005)
            self.assertLess(row["velocity_stencil"]["max_km"], 0.00003)
