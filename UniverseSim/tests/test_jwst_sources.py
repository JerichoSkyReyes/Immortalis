"""Controls for the two-bin ultraviolet source sensitivity calculation."""
import math
import unittest

from immortalis.ionizing_sources import IonizingSources
from validation.jwst_sources import BEACON, calibration, WeightedGalaxies


class SurveyComparisons(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.source = IonizingSources()
        cls.rows = [calibration(cls.source, row) for row in BEACON]

    def test_reference_integral(self):
        # Independently integrate over absolute magnitude using the AB zero point.
        for anchor, calc in zip(BEACON, self.rows):
            z, star, phi, slope, rho, *_ = anchor
            def luminosity(m):
                x = 10 ** (-.4*(m-star))
                number = .4*math.log(10)*phi*x**(slope+1)*math.exp(-x)
                return number * 4*math.pi*(3.08567758149e19)**2 * 3631e-23 * 10**(-.4*m)
            integral = .001*sum(luminosity(-30+(i+.5)*.001) for i in range(13000))
            self.assertAlmostEqual(integral / calc["integrated_fit_1500"], 1., places=6)
            self.assertAlmostEqual(integral / (rho*1e25), 1., delta=.01)

    def test_partition(self):
        for row in self.rows:
            f = row["factors"]
            old = row["old_bright_fraction"]
            self.assertAlmostEqual(f["bright_only"], 1-old + old*f["same_multiplier"])
            self.assertAlmostEqual(f["schechter_tail"] * row["fit_bright_fraction"],
                                   f["same_multiplier"] * old)

    def test_rates_and_support(self):
        variant = WeightedGalaxies(self.source, self.rows, "bright_only")
        for z in (0, 5.5, 6, 12, 19):
            self.assertEqual(variant.n_dot_galaxies(z), self.source.n_dot_galaxies(z))
        for row in self.rows:
            z = row["z"]
            self.assertAlmostEqual(variant.factor(z), row["factors"]["bright_only"])
            for band in ("H", "He"):
                self.assertEqual(variant.n_dot_quasars(z, band), self.source.n_dot_quasars(z, band))
        self.assertAlmostEqual(variant.factor(8.75)**2, variant.factor(7.5)*variant.factor(10.))

    def test_magnitude_and_color(self):
        for anchor in BEACON:
            blue = calibration(self.source, anchor, beta=-2.5)
            red = calibration(self.source, anchor, beta=-1.5)
            self.assertLess(blue["factors"]["schechter_tail"], red["factors"]["schechter_tail"])
            for label, value in calibration(self.source, anchor)["factors"].items():
                self.assertLess(calibration(self.source, anchor, shift=-1)["factors"][label], value)
                self.assertGreater(calibration(self.source, anchor, shift=1)["factors"][label], value)

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError):
            calibration(IonizingSources(m_lim=-19), BEACON[0])
        with self.assertRaises(ValueError):
            WeightedGalaxies(self.source, self.rows[::-1], "bright_only")
        with self.assertRaises(ValueError):
            calibration(self.source, BEACON[1], beta=math.inf)
