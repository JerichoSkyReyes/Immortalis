"""What spectra of the helium forest say about the light, for gas of any temperature.

Quasar spectra at 304 A show how much light He II lets through. The rate at
which light above 54.4 eV must ionize helium for that follows from the spread of
gas densities and from the gas temperature, since cooler gas recombines faster.
Worseck et al. 2019 take both from a simulation whose light is even and whose gas
nobody has fitted to the measured temperatures. This module moves their rates to
other gas:

  depth()   the effective optical depth of gas at a temperature and slope in
            even light, each density on its own, as rate_temperature_check does
            for hydrogen
  move()    how far a published rate moves when the gas is another. Their own two
            tests, colder gas (+0.1 dex) and hotter gas (-0.2 dex), say where the
            gas of their simulation lies. The two tests differ by 0.3 dex there and by
            0.26 to 0.33 dex here

Their simulation moves and broadens the lines, which depth() leaves out. The same depth
takes 0.12 to 0.29 dex more light here than there. Only differences between two kinds of
gas are used, and depths are compared after that shift.

tests/test_helium_end.py checks it.
"""
import math

import numpy as np

from immortalis.igm import rate_coefficients
from .rate_temperature_check import density_distribution

# Worseck, Davies, Hennawi & Prochaska 2019 (arXiv:1808.05247), the table of medians: the
# effective optical depth in stretches of 0.04 in z, median, 16% and 84%, and the number of
# stretches. None: beyond what the spectra can show.
WORSECK_DEPTHS = ((2.30, 2.54, 1.27, 1.20, 1.51), (2.54, 2.66, 1.43, 1.12, 1.78), (2.66, 2.74, 1.95, 1.58, 2.54),
                  (2.74, 2.82, 2.21, 1.68, 3.78), (2.82, 2.94, 2.53, 1.92, 3.74), (3.06, 3.26, 5.22, 3.30, None))
# Their Sect. 6.3: gas of 10,700 K with slope 1.80 and of 15,000 K with slope 1.36, about the
# span of the temperatures measured then, would change their rates by so many dex.
THEIR_TESTS = (((10700.0, 1.80), 0.1), ((15000.0, 1.36), -0.2))
# Their rates may be 10% high because the simulation does not resolve all of the gas
# (their appendix). Beside it the two tests are given to one digit.
REMAINING_DEX = math.hypot(0.04, 0.05)
SIGMA = math.pi * 4.80320e-10 ** 2 / (9.10938e-28 * 2.99792458e10) * 0.4164 * 303.78e-8     # x speed: cm^3/s

_T = np.geomspace(1e3, 1e6, 240)
_ALPHA = []


def _recombination(ln_t):
    if not _ALPHA:
        _ALPHA.append(np.log([rate_coefficients(float(t))["alpha_HeIII"] for t in _T]))
    return np.exp(np.interp(ln_t, np.log(_T), _ALPHA[0]))


class Forest:
    """Helium at z that has lost its last electron almost everywhere. n_H0 [1/cm^3] and
    fHe belong to today's gas."""

    def __init__(self, bg, n_H0, fHe, z):
        self.D, self.w, _, _ = density_distribution(z, 1201)
        n = n_H0 * (1.0 + z) ** 3
        self._electrons = n * (1.0 + 2.0 * fHe) * self.D
        self._deep = SIGMA / bg.H(1.0 / (1.0 + z)) * fHe * (1.0 + 2.0 * fHe) * (n * self.D) ** 2

    def _lines(self, gas):
        T0, gamma = gas
        return self._deep * _recombination(math.log(T0) + (gamma - 1.0) * np.log(self.D))

    def left(self, rate, gas):
        """Share of the helium in this gas that still has an electron, averaged over space."""
        T0, gamma = gas
        x = self._electrons * _recombination(math.log(T0) + (gamma - 1.0) * np.log(self.D)) / rate
        return float(self.w @ (x / (1.0 + x)))

    def depth(self, rate, gas):
        """Effective optical depth of gas (T0, gamma) in even light of a rate [1/s]."""
        return -math.log(float(self.w @ np.exp(-self._lines(gas) / rate)))

    def rate(self, depth, gas):
        """log10 of the rate that gives an effective optical depth."""
        lines, want = self._lines(gas), math.exp(-depth)
        q, lo, hi = -14.5, -18.0, -11.0
        for _ in range(60):
            x = lines * 10.0 ** -q
            e = self.w * np.exp(-x)
            f = float(e.sum()) - want
            lo, hi = (lo, q) if f > 0.0 else (q, hi)
            new = q - f / max(float(e @ x) * math.log(10.0), 1e-300)
            if not lo < new < hi:
                new = 0.5 * (lo + hi)
            if abs(new - q) < 1e-10:
                break
            q = new
        return new

    def zero(self, depth):
        """log10 of the rate that gives a depth in the gas of Worseck et al.'s simulation, by
        their two tests. It is that of gas at 10,500 K with slope 1.55 to 0.01 dex."""
        return sum(self.rate(depth, g) - d for g, d in THEIR_TESTS) / len(THEIR_TESTS)

    def move(self, depth, gas):
        """dex by which a rate that Worseck et al. infer from a depth changes for this gas."""
        return self.rate(depth, gas) - self.zero(depth)
