"""How hot light leaves the gas that it ionizes.

At the edge of an ionized region light meets neutral gas. Each photon frees one
electron from hydrogen (13.6 eV) or helium (24.6 eV) and leaves the rest of its
energy as heat. Before the gas is fully ionized it loses part of that heat again:
electrons hit the atoms that are left and make them shine. The brighter the light,
the sooner the last atoms are gone and the hotter the gas stays.

  bins      light between 13.6 and 54.4 eV as shares of its photons, for a power law
            or for a computed spectrum, as a beam or evenly from the half of the sky
            on the ionized side
  behind    a row of gas cells, first neutral, that light enters at one end. Follows
            H I, He I and the heat of each cell until the edge has passed. Time
            counts in photons per cm^2, so the density of the gas drops out.
  strength  of the light at the edge: photons per second and cm^2 from all sides (c
            times their density) for each atom per cm^3, as a speed w in km/s. A
            beam moves the edge with the speed w, light from half the sky with w / 2.
            The temperature follows w: at equal w the two differ by 2% or less.
  Table     temperatures over w and the slope of the spectrum
  Edges     temperatures behind the edges of a solved model through time, with its
            own light, and with the light at the edges over the mean light in the
            ionized gas that island_box finds

Left out: electrons that ionize again, cooling by expansion and by the microwave
background (patch_gas has both), and the time that light takes across the edge.
validation/front_heat_check.py compares it with published calculations.
"""
from functools import lru_cache
import math

import numpy as np

from immortalis.uv_background import _C_CM, _FOUR_PI, _H_ERG, E_HEI, E_HEII, E_HI, cross_section
from .patch_gas import K_EV, coefficients

EV = 1.602176634e-12                         # erg
TOP = 0.9999 * E_HEII                        # photons above it are counted with the helium
CELL, STEP = 2e17, 1e17                      # of the row: atoms per cm^2, photons per cm^2
LENGTH = 6e19                                # atoms per cm^2, about ten widths of the edge
START = 100.0                                # K, before the edge comes
# D'Aloisio et al. 2019 (arXiv:1807.09282), Eq. 6: ln T behind an edge of v [km/s] as a
# polynomial of ln v, for photons ~ nu^-1.5 up to four times the edge of hydrogen
DALOISIO2019 = (9.5432, -1.6441e-2, -9.8010e-3, 4.1664e-3, -2.2710e-4)


def daloisio(v):
    return np.exp(np.polyval(DALOISIO2019[::-1], np.log(v)))


# -- light ------------------------------------------------------------------------------
def half_sky(n=4):
    """(cosine to the edge, share of the photons that cross it) for even light from
    the half of the sky on the ionized side."""
    x, g = np.polynomial.legendre.leggauss(n)
    mu = 0.5 * (x + 1.0)
    return mu, mu * g


def bins(spectrum, n=12, sky=None):
    """(share of the photons that cross the edge, energy [eV], cross sections of H I and
    He I [cm^2] along the way in) of each bin. spectrum is the slope a of J_nu ~ nu^-a
    or pairs (eV, J_nu). sky holds directions as half_sky has them, None for a beam."""
    edges, x = np.geomspace(E_HI, TOP, n + 1), (np.arange(20) + 0.5) / 20
    e = edges[:-1, None] * (edges[1:, None] / edges[:-1, None]) ** x
    if np.ndim(spectrum) == 0:
        j = e ** -float(spectrum)
    else:
        E, J = (np.array(v) for v in zip(*spectrum))
        ok = (E > E_HI * (1.0 - 1e-9)) & (E < TOP) & (J > 0.0)
        j = np.exp(np.interp(np.log(e), np.log(E[ok]), np.log(J[ok])))
    share = j.sum(axis=1) / j.sum()                                # photons ~ J dlnE
    energy = (j * e).sum(axis=1) / j.sum(axis=1)
    s = [np.array([cross_section(k, v) for v in energy]) for k in ("HI", "HeI")]
    if sky is None:
        return (share, energy, *s)
    mu, part = sky
    return ((share[:, None] * part).ravel(), np.repeat(energy, len(mu)),
            *((v[:, None] / mu).ravel() for v in s))


def mean_energy(light):
    return float(light[0] @ light[1])


@lru_cache(maxsize=None)
def _slopes():
    a = np.linspace(8.0, -2.0, 401)
    return [mean_energy(bins(v, 60)) for v in a], a


def slope_of(spectrum):
    """The slope a of the power law with the same mean photon between 13.6 and 54.4 eV."""
    return float(np.interp(mean_energy(bins(spectrum, 60)), *_slopes()))


def strength(u, z):
    """w [km/s] of the mean light in the ionized gas of a solved background, from its
    photons between 13.6 and 54.4 eV and for gas of mean density."""
    E, J = (np.array(v) for v in zip(*u.spectrum(z)))
    ok = (E > E_HI * (1.0 - 1e-9)) & (E < TOP)
    flux = _FOUR_PI / _H_ERG * float(np.trapezoid(J[ok], np.log(E[ok])))
    return flux / (u.n_H0 * (1.0 + z) ** 3 * (1.0 + u.chi)) / 1e5


# -- the edge -----------------------------------------------------------------------------
def behind(light, w, helium, *, beam=True, cell=CELL, step=STEP, length=LENGTH, start=START, excite=1.0, collide=True,
           whole=False):
    """Temperature [K] of the gas after the edge has passed, for each strength w [km/s].

    light : bins()
    helium : helium atoms per hydrogen atom
    beam : whether the light is a beam. Even light brings half as many photons across
        the edge as a beam with the same w.
    excite : factor on the cooling by excited atoms
    collide : whether electrons ionize too
    whole : also the rows (temperature, H I, He I) at the end
    """
    share, energy, s1, s2 = light
    w, f = np.atleast_1d(np.asarray(w, dtype=float)), helium
    speed = w if beam else 0.5 * w                                 # of the edge, light in no time
    slow = 1.0 / (speed * 1e5 * (1.0 + f))[:, None]                # density of atoms over the flux
    shape = (len(w), int(round(length / cell)))
    x1, x2, heat = np.ones(shape), np.ones(shape), np.full(shape, 1.5 * K_EV * start * (1.0 + f))
    left1, left2 = np.maximum(energy - E_HI, 0.0), np.maximum(energy - E_HEI, 0.0)
    a1, a2 = cell * s1, cell * f * s2

    def change(x1, x2, heat):
        t1, t2 = x1[..., None] * a1, x2[..., None] * a2
        t = t1 + t2
        taken = share * np.exp(t - np.cumsum(t, axis=1)) * -np.expm1(-t) / cell / np.maximum(t, 1e-300)
        p1, p2 = taken * t1, taken * t2
        xe = 1.0 - x1 + f * (1.0 - x2) + 1e-6
        c = coefficients(np.log(np.maximum(heat, 1e-6) / (1.5 * K_EV * (1.0 + f + xe))))
        ne = xe * slow
        gain = p1 @ left1 + p2 @ left2 - ne * (x1 * c[6] * excite + (f * x2 * c[7] if collide else 0.0)) / EV
        k1, k2 = (ne * x1 * c[3], ne * x2 * c[4]) if collide else (0.0, 0.0)
        return -p1.sum(-1) - k1, -p2.sum(-1) / f - k2, gain

    # until the edge has crossed 80% of the row
    for _ in range(int(0.8 * length * (1.0 + f) / step)):
        d1, d2, dh = change(x1, x2, heat)
        d1, d2, dh = change(np.clip(x1 + 0.5 * step * d1, 0.0, 1.0), np.clip(x2 + 0.5 * step * d2, 0.0, 1.0),
                            heat + 0.5 * step * dh)
        x1, x2, heat = np.clip(x1 + step * d1, 0.0, 1.0), np.clip(x2 + step * d2, 0.0, 1.0), heat + step * dh
    T = heat / (1.5 * K_EV * (1.0 + f + 1.0 - x1 + f * (1.0 - x2)))
    middle = T[:, shape[1] // 2]
    return (middle, (T, x1, x2)) if whole else middle


# -- temperatures for the fits ----------------------------------------------------------------
STRENGTHS = tuple(float(f"{v:.4g}") for v in np.geomspace(30.0, 1e5, 15))
SLOPES = (0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0)


def row(task):
    """One slope of a table."""
    slope, helium, settings = task
    sky = None if settings.get("beam") else half_sky()
    more = {k: v for k, v in settings.items() if k != "beam"}
    return behind(bins(slope, sky=sky), STRENGTHS, helium, beam=sky is None, **more).tolist()


class Table:
    """ln T over ln w and the slope of the spectrum."""

    def __init__(self, rows, strengths=STRENGTHS, slopes=SLOPES):
        from scipy.interpolate import RectBivariateSpline
        self.w, self.a = np.log(strengths), np.array(slopes)
        self.T = RectBivariateSpline(self.a, self.w, np.log(rows), kx=3, ky=3)

    def at(self, ln_w, slope):
        """(T, d ln T / d ln w)"""
        ln_w, slope = np.clip(ln_w, self.w[0], self.w[-1]), min(max(slope, self.a[0]), self.a[-1])
        ln_w = np.atleast_1d(ln_w)
        return np.exp(self.T(slope, ln_w, grid=False)), self.T(slope, ln_w, dy=1, grid=False)


class Edges:
    """The temperature behind the edges of a solved background.

    u : UVBackground
    table : Table
    light : dict of what the boxes show at some neutral shares of space (levels, from many to few):
        spread : the shares of the newly ionized gas (they add up to 1) that see light of
            exp(over) times the mean light in the ionized gas
        shift : ln of the box's mean light over that of the box whose islands u has
    factor : on the light
    """

    def __init__(self, u, table, light, factor=1.0):
        self.u, self.table, self.over = u, table, np.array(light["over"]) + math.log(factor)
        self.levels = np.log(light["levels"])[::-1]
        self.spread, self.shift = np.array(light["spread"])[::-1], np.array(light["shift"])[::-1]
        self._kept = {}

    def seen(self, z):
        """(ln w that the newly ionized gas sees at z, its shares, slope of the spectrum)"""
        ln = math.log(max(self.u.x_HI(z), 1e-12))
        q = np.array([np.interp(ln, self.levels, c) for c in self.spread.T])
        return (math.log(strength(self.u, z)) + self.over + np.interp(ln, self.levels, self.shift), q,
                slope_of(self.u.spectrum(z)))

    def at(self, z):
        """(T, d ln T / d ln density) of gas of mean density that is ionized at z: the mean
        of ln T over the newly ionized gas. Denser gas gets less light per atom."""
        k = int(round(math.log1p(z) / self.u.dx))
        if k not in self._kept:
            w, q, slope = self.seen(z)
            T, s = self.table.at(w, slope)
            self._kept[k] = math.exp(float(q @ np.log(T))), -float(q @ s)
        return self._kept[k]
