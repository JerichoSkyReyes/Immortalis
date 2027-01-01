"""What the pull of a large halo leaves of a small clump on its orbit, and of the stars in it, by published formulas.

Tides strip a clump from the outside. Runs of single clumps with millions of particles show how fast each one shrinks, and
that its dense middle lasts (Errani & Navarro 2021). A run of a whole halo has far too few particles for that and loses
many clumps by mistake. These formulas say what should be left of them.

  built    radius and height of the highest speed of rotation of a clump before it is stripped, for the usual build of halos
           of its mass and time (Dutton & Macciò 2014, arXiv:1402.7073, equations 10 and 11)
  delay    how many more orbits it takes on a long orbit than on a round one (Errani & Navarro 2021, arXiv:2011.07077, equation 4)
  left     radius and height of the highest speed after some orbits, and the mass within it, over those before (equations 5
           and 12 to 17)
  bound    all mass that still holds together over that before (equations 7 and 9), and core, the reverse of it
  stars    share of the stars that stay (Errani et al. 2022, arXiv:2111.05866, equations 9, 10, 13 and F1)

They were made for clumps with a cusp in a round and steady pull, on orbits that lead out 1 to 20 times as far as in, and that
turn 0.2 to 2 times as slowly in themselves as a round orbit at the nearest distance does around the large halo.
Masses are in suns, lengths in kpc and speeds in km/s.
"""
from functools import lru_cache
import math

import numpy as np

from . import milky_way_sky as ms

PAPERS = {"Errani & Navarro 2021": "Errani & Navarro 2021, arXiv:2011.07077", "Errani et al. 2022": "Errani et al. 2022, arXiv:2111.05866",
          "Dutton & Macciò 2014": ms.PAPERS["Dutton & Macciò 2014"]}
PEAK = 2.1626                                # radius of the highest speed of a halo of Navarro, Frenk and White over its core radius


def built(mass, z, h, matter, denser=0.0):
    """Radius and height of the highest speed of rotation and the concentration of clumps of some mass within 200 times the critical
    density at the redshift z. h : Hubble constant over 100 km/s/Mpc, matter : its share of the critical density today,
    denser : log10 of the concentration over the usual one, which differs by 0.11 from halo to halo"""
    mass, z = np.asarray(mass, float), np.asarray(z, float)
    c = 10.0 ** (0.520 + 0.385 * np.exp(-0.617 * z ** 1.21) + (0.026 * z - 0.101) * np.log10(mass * h / 1e12) + denser)
    critical = 3.0 * (0.1 * h) ** 2 / (8.0 * math.pi * ms.G) * (matter * (1.0 + z) ** 3 + 1.0 - matter)
    edge = (3.0 * mass / (800.0 * math.pi * critical)) ** (1.0 / 3.0)
    return PEAK * edge / c, np.sqrt(ms.G * mass / edge * c / PEAK * ms.inner(PEAK) / ms.inner(c)), c


# -- the clump ----------------------------------------------------------------------------------------------------
def delay(ratio):
    """ratio : farthest over nearest distance of the orbit"""
    return (2.0 * ratio / (ratio + 1.0)) ** 3.2


def track(r):
    """Highest speed of rotation over that before, when its radius is r times that before."""
    return 2.0 ** 0.4 * r ** 0.65 * (1.0 + r * r) ** -0.4


_R = np.geomspace(1e-5, 1.0, 20001)
_T = _R / track(_R)                          # time around the radius of the highest speed, over that before


def left(slow, orbits):
    """(radius, speed, mass) at the highest speed of rotation over those before.

    slow : time around the clump at that radius, before, over the time of a round orbit at its nearest distance. orbits : that it
    has made since it came in, over `delay`"""
    x, n = np.broadcast_arrays(np.asarray(slow, float), np.asarray(orbits, float))
    heavy = x > 2.0 / 3.0                                                            # loses most of its mass
    end = np.where(heavy, 0.22, x / (1.0 + x) ** 2.2)
    more = x - end
    wait = np.where(heavy, 0.65 / np.maximum(more, 1e-12), 1.2 / np.sqrt(x))
    bend = np.where(heavy, 1.0 - np.exp(-2.5 * more), 0.67)
    now = end + more * (1.0 + (n / wait) ** bend) ** (-1.0 / bend)
    r = np.interp(now / x, _T, _R)
    v = track(r)
    return r, v, r * v * v


def bound(mass, c):
    """All bound mass over that before. mass : that within the radius of the highest speed over the one before, c : concentration"""
    mass, c = np.broadcast_arrays(np.asarray(mass, float), np.asarray(c, float))
    x = np.geomspace(1e-4, 1.0, 600) * c[..., None]                                    # core radii, out to the edge before
    cut = 0.44 * PEAK * mass ** 0.44 * np.maximum(1.0 - mass ** 0.3, 1e-9) ** -1.1
    shell = x * x / (1.0 + x) ** 2                                                     # mass in equal steps of log radius
    return np.trapezoid(shell * np.exp(-x / cut[..., None]), axis=-1) / (1.0 + 1.0 / cut) ** 0.3 / np.trapezoid(shell, axis=-1)


def core(all_, c):
    """Mass within the radius of the highest speed over that before, from all bound mass over that before."""
    low, high = np.full(np.shape(all_), -12.0), np.zeros(np.shape(all_))
    for _ in range(40):
        middle = 0.5 * (low + high)
        more = bound(10.0 ** middle, c) > all_
        low, high = np.where(more, low, middle), np.where(more, middle, high)
    return 10.0 ** high


# -- its stars ------------------------------------------------------------------------------------------------------
@lru_cache
def _sizes():
    """(radii around half of the light on the sky over that of the highest speed, the energy scales that stars have there)"""
    x = np.geomspace(1e-4, 1e4, 800)
    deep = 1.0 - np.log1p(x) / x                                                       # energy 0 in the middle, 1 far away
    e = np.geomspace(1e-4, 0.999, 350)
    speed = np.sqrt(np.maximum(e[:, None] - deep, 0.0))
    states = np.trapezoid(x ** 3 * speed, np.log(x), axis=1)
    sky, scales, half = np.geomspace(1e-4, 1e2, 400), np.geomspace(0.01, 0.97, 70), []
    middle = np.sqrt(x[1:] * x[:-1])
    inside = 1.0 - np.sqrt(np.maximum(1.0 - (sky[:, None] / middle) ** 2, 0.0))          # share of a shell that is seen within a radius
    for scale in scales:
        dense = np.trapezoid((e ** 3 * np.exp(-(e / scale) ** 3) / states)[:, None] * speed * e[:, None], np.log(e), axis=0) * x ** 3
        shell = 0.5 * (dense[1:] + dense[:-1])
        half.append(np.interp(0.5, inside @ shell / shell.sum(), sky) / PEAK)
    return np.array(half), scales


def stars(mass, half):
    """Share of the stars that stay. mass : as for `bound`, half : radius around half of their light on the sky before, over that of the highest speed

    The paper gives the cut in energy for clumps with less than a third of that mass left. Here it holds for the others too, over the share at no loss,
    so that nothing is missing at the start"""
    mass, half = np.broadcast_arrays(np.asarray(mass, float), np.asarray(half, float))
    e = np.linspace(1e-4, 1.0, 2000)
    many = e ** 3 * np.exp(-(e / np.interp(half, *_sizes())[..., None]) ** 3)
    stay = lambda m: (many / (1.0 + (0.85 * e / (0.77 * m ** 0.43)[..., None]) ** 12)).sum(axis=-1)
    return stay(np.maximum(mass, 1e-12)) / stay(np.ones(mass.shape))
