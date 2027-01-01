"""The small galaxies around the Milky Way as they are measured, and published rules that give stars to clumps of
dark matter.

  RULES       how many stars a clump of some mass holds, and how much that differs from clump to clump:
              Nadler et al. 2020 (arXiv:1912.03303, sections 4 and 7.4), fitted to the satellites that two surveys
              saw around the Milky Way, in the closed form of Manwadkar & Kravtsov 2022;
              Manwadkar & Kravtsov 2022 (arXiv:2112.04511, equations B1 to B6), a model of how gas comes in, cools and is
              blown out, which brings in the heating by the first light;
              Garrison-Kimmel et al. 2017 (arXiv:1603.04855, equations 1 to 3 and 7), fitted to the bright satellites of the
              Milky Way and of Andromeda, on top of Behroozi et al. 2013 (arXiv:1207.6105, section 5);
              Danieli et al. 2023 (arXiv:2210.14233, equation 1 and sections 4.2 and 5), fitted to the satellites
              of 27 other galaxies;
              Moster et al. 2013 (arXiv:1205.5807, equations 2 and 11 to 14, table 1), from the numbers of all
              galaxies, large ones above all, by the mass and the time at which a clump came in
  light       their brightness (Manwadkar & Kravtsov 2022, equations B7 and B8)
  threshold   mass that a clump needs for gas to fall together in it, before and after the first light heated all gas
              (Benitez-Llambay & Frenk 2020, arXiv:2004.06124, equations 1 and 2)
  lasting     chance that a clump which a run of dark matter alone has lost is still there in the pull of a galaxy
              (Nadler et al. 2019, arXiv:1809.05542, section 3.6)
  BESIDE      small clumps of 12 halos that were run with and without a galaxy (Kelley et al. 2019, arXiv:1811.12413, table 2)
  counted     satellites of the Milky Way by brightness, with those that nobody can have seen yet, and their sizes
              (Tan et al. 2025, arXiv:2509.12313, equations 8 to 11 and table 4)
  known       the satellites that are known: satellites.csv, from the Local Volume Database (Pace 2025,
              arXiv:2411.07424), release 1.1.3, which is in the public domain (CC0)
  turning     rotation speed that holds its stars where they are (Wolf et al. 2010, arXiv:0908.2995, equation 2)

Masses are in suns, lengths in kpc and speeds in km/s, without factors of h. Brightness is the absolute magnitude in
visible light: the smaller, the brighter, and 5 less is 100 times as bright.

    python -m validation.satellites_sky dwarf_mw.csv       # makes satellites.csv from the file of the database
"""
import argparse
import csv
import math
from pathlib import Path

import numpy as np
from scipy import special

PAPERS = {
    "Nadler et al. 2019": "Nadler et al. 2019, arXiv:1809.05542", "Nadler et al. 2020": "Nadler et al. 2020, arXiv:1912.03303",
    "Manwadkar & Kravtsov 2022": "Manwadkar & Kravtsov 2022, arXiv:2112.04511", "Garrison-Kimmel et al. 2017": "Garrison-Kimmel et al. 2017, arXiv:1603.04855",
    "Danieli et al. 2023": "Danieli et al. 2023, arXiv:2210.14233", "Moster et al. 2013": "Moster et al. 2013, arXiv:1205.5807",
    "Benitez-Llambay & Frenk 2020": "Benitez-Llambay & Frenk 2020, arXiv:2004.06124", "Tan et al. 2025": "Tan et al. 2025, arXiv:2509.12313",
    "Boylan-Kolchin et al. 2011": "Boylan-Kolchin et al. 2011, arXiv:1103.0007",
    "Pace 2025": "Pace 2025, arXiv:2411.07424", "Wolf et al. 2010": "Wolf et al. 2010, arXiv:0908.2995", "Kelley et al. 2019": "Kelley et al. 2019, arXiv:1811.12413"}


# -- stars ------------------------------------------------------------------------------------------------
def _bent(x, steep, more, bend):
    """Shape of the rule of Behroozi et al. 2013, in log10."""
    return -np.log10(10.0 ** (-steep * x) + 1.0) + more * np.log10(1.0 + np.exp(x)) ** bend / (1.0 + np.exp(np.minimum(10.0 ** -x, 700.0)))


def _stars(m, most, share, steep, more, bend):
    """log10 of the stars in clumps of the mass m. most, share : log10 of the mass where the rule bends, and of the
    share of it that is stars"""
    return share + most + _bent(np.log10(m) - most, steep, more, bend) - _bent(0.0, steep, more, bend)


def nadler(m, z=0.0):
    return _stars(m, 11.39, math.log10(0.021), 2.0, 4.335, 0.531)


def manwadkar(m, z=0.0):
    m = np.asarray(m, float)
    return np.log10(10.0 ** _stars(m, 11.39, math.log10(0.041), 1.6, 4.335, 0.531) / (1.0 + (m / 1e10) ** -1.3) + 500.0 * (m / 1e8) ** 0.9)


def _manwadkar_spread(m, z=0.0):
    x = np.log10(m)
    return np.where(x < 8.9, 0.181 * x - 0.941, np.where(x < 10.0, -0.432 * x + 4.518, 0.2))


def garrison(m, z=0.0):
    x = np.log10(m)
    return np.where(x < 11.514, _stars(m, 11.514, -1.777, 1.69, 3.508, 0.316), _stars(m, 11.514, -1.777, 1.412, 3.508, 0.316))


def danieli(m, z=0.0, steep=2.10):
    x = np.log10(m) - 11.889
    return 11.889 - 1.432 - np.log10(10.0 ** (-steep * x) + 10.0 ** (-0.464 * x)) + 10.0 ** -0.812 * np.exp(-0.5 * (x / 0.319) ** 2)


def moster(m, z=0.0):
    """z : redshift at which the clump came into the large halo"""
    s = np.asarray(z, float) / (1.0 + np.asarray(z, float))
    most, share, low, high = 11.590 + 1.195 * s, 0.0351 - 0.0247 * s, 1.376 - 0.826 * s, 0.608 + 0.329 * s
    x = np.log10(m) - most
    return np.log10(m) + np.log10(2.0 * share / (10.0 ** (-low * x) + 10.0 ** (high * x)))


def _half(m, middle, wide):
    return 0.5 * (1.0 + special.erf((np.log10(m) - middle) / (math.sqrt(2.0) * wide)))


# name: (log10 of the stars, scatter in log10, share of the clumps that have any, what it was fitted to)
RULES = {
    "Nadler et al. 2020": (nadler, lambda m, z=0.0: np.full(np.shape(m), 0.05), lambda m: _half(m, 7.51, 0.1), "satellites of the Milky Way"),
    "Manwadkar & Kravtsov 2022": (manwadkar, _manwadkar_spread, lambda m: 1.0 - 0.17 * np.clip(8.2 - np.log10(m), 0.0, 2.4) ** 2, "a model of the gas, checked with satellites of the Milky Way"),
    "Garrison-Kimmel et al. 2017": (garrison, lambda m, z=0.0: np.full(np.shape(m), 0.2), lambda m: np.ones(np.shape(m)), "bright satellites of the Milky Way and Andromeda"),
    "Danieli et al. 2023": (danieli, lambda m, z=0.0: np.full(np.shape(m), 0.06), lambda m: np.ones(np.shape(m)), "satellites of 27 other galaxies"),
    "Moster et al. 2013": (moster, lambda m, z=0.0: np.full(np.shape(m), 0.15), lambda m: np.ones(np.shape(m)), "all galaxies, large ones above all")}


OURS = 4.8                                   # magnitude of the Sun in the rule for the light of stars


def brightness(stars):
    """Absolute magnitude of so many suns of old stars. stars : log10 of their mass"""
    stars = np.asarray(stars, float)
    return OURS - 2.5 * (stars - np.log10(2.5 - 0.13 * stars))


def brighter(rule, m, z, than, left=1.0):
    """Chance that the clumps of the masses m hold galaxies brighter than the magnitudes `than`: (magnitudes, clumps).
    left : share of their stars that they still have"""
    middle, scatter, lit, _ = RULES[rule]
    at, wide = middle(m, z) + np.log10(np.maximum(left, 1e-12)), scatter(m, z)
    grid = np.linspace(-2.0, 13.0, 1501)
    need = np.interp(-np.asarray(than, float), -brightness(grid), grid)             # stars that are as bright
    return lit(m) * 0.5 * special.erfc((need[:, None] - at) / (math.sqrt(2.0) * wide))


def threshold(z, end, warm=2e4):
    """Mass that a clump needs at the redshift z for stars to form in it. end : redshift at which the first light
    reached it, warm : temperature of the gas after that [K]"""
    z = np.asarray(z, float)
    return np.where(z > end, 4e7 * ((1.0 + z) / 11.0) ** -1.5, 1e10 * (warm / 3.2e4) ** 1.5 * (1.0 + z) ** -1.5)


def lasting(a, power=1.0):
    """Chance that a clump which a run of dark matter alone has lost is still there as a galaxy: all of this loss is taken for a fault
    of the run, and clumps that came in at the scale factor a outlast the pull of the large galaxy by this chance."""
    return 1.0 - (1.0 - np.asarray(a, float)) ** power


# clumps that turn faster than 4.5 km/s within 25, 50, 100 and 300 kpc of halos of 0.7 to 2e12 suns today, in runs of dark
# matter alone and with a galaxy like the Milky Way's put into them from z = 3 on
SHELLS = (25.0, 50.0, 100.0, 300.0)
BESIDE = (
    ((118, 551, 1858, 6212), (12, 213, 925, 4351)), ((48, 304, 1139, 4368), (4, 106, 678, 3082)), ((62, 411, 1562, 5138), (4, 130, 817, 3668)),
    ((65, 336, 1237, 4200), (8, 104, 644, 2992)), ((71, 283, 965, 3384), (13, 104, 486, 2555)), ((60, 339, 1156, 3520), (10, 133, 666, 2639)),
    ((75, 298, 899, 2791), (9, 85, 365, 1761)), ((91, 378, 1154, 3390), (5, 121, 494, 2164)), ((74, 344, 1070, 3190), (7, 97, 448, 2112)),
    ((97, 492, 1389, 3296), (14, 175, 782, 2412)), ((92, 346, 1007, 2740), (8, 138, 561, 1767)), ((66, 328, 898, 2544), (5, 116, 479, 1765)))


def beside():
    """Share of the clumps within SHELLS that a galaxy leaves in those 12 halos: mean and scatter from halo to halo."""
    q = np.array(BESIDE, float)
    share = q[:, 1] / q[:, 0]
    return share.mean(axis=0), share.std(axis=0, ddof=1)


# -- the Milky Way's satellites -----------------------------------------------------------------------------------
TOTAL = {"Nadler et al. 2020": (220, 50, 50), "Tan et al. 2025": (265, 47, 79)}       # brighter than magnitude 0 within 300 kpc
WITH_LMC = 41                                # of the 220 that came with the Large Magellanic Cloud (Nadler et al. 2020, section 7.2)
STEEP = (0.16, 0.02)                         # slope of their number with brightness in log10 per magnitude, and its error
FAINT, BRIGHT = 0.0, -20.0
SIZES = (2.07, -0.12, 0.24)                  # log10 of half their radius [pc] at magnitude -6, its change per magnitude, and its scatter
NEAR, REACH = 10.0, 300.0                    # kpc from the centre, between which Tan et al. 2025 count


def counted(than, total=TOTAL["Tan et al. 2025"][0], steep=STEEP[0]):
    """Satellites of the Milky Way between NEAR and REACH that are brighter than a magnitude, seen or not."""
    f = lambda v: 10.0 ** (steep * np.asarray(v, float))
    return total * (f(than) - f(BRIGHT)) / (f(FAINT) - f(BRIGHT))


def size(magnitude):
    """Middle one of the radii [pc] around half the light."""
    return 10.0 ** (SIZES[0] + SIZES[1] * (np.asarray(magnitude, float) + 6.0))


def turning(spread):
    """Rotation speed at the radius of half the stars in space, which is 4/3 of that on the sky, from the
    spread of their speeds along the line of sight."""
    return math.sqrt(3.0) * np.asarray(spread, float)


UNSETTLED = ("LMC", "SMC", "Sagittarius")    # the spread of their speeds does not weigh them: their stars circle, or they are being torn apart (Boylan-Kolchin et al. 2011)
TABLE = Path(__file__).with_name("satellites.csv")
COLUMNS = ("name", "host", "galaxy", "ra", "dec", "distance", "distance_em", "distance_ep", "far", "M_V", "M_V_em", "M_V_ep", "half_pc", "half_pc_em", "half_pc_ep",
           "sigma", "sigma_em", "sigma_ep", "sigma_below", "v", "v_em", "v_ep", "pmra", "pmra_em", "pmra_ep", "pmdec", "pmdec_em", "pmdec_ep")
TAKEN = dict(galaxy="confirmed_galaxy", far="distance_gc", half_pc="rhalf_sph_physical", half_pc_em="rhalf_sph_physical_em", half_pc_ep="rhalf_sph_physical_ep",
             sigma="vlos_sigma", sigma_em="vlos_sigma_em", sigma_ep="vlos_sigma_ep", sigma_below="vlos_sigma_ul", v="vlos_systemic", v_em="vlos_systemic_em", v_ep="vlos_systemic_ep")


def extract(source, out=TABLE):
    """satellites.csv from the file dwarf_mw.csv of the Local Volume Database: the confirmed ones within 300 kpc."""
    with open(source, encoding="utf8", newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["confirmed_real"] == "1" and float(r["distance_gc"]) <= REACH]
    rows.sort(key=lambda r: float(r["M_V"]))
    with open(out, "w", encoding="utf8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(COLUMNS)
        w.writerows([[r[TAKEN.get(c, c)] for c in COLUMNS] for r in rows])
    return len(rows)


def known(file=TABLE):
    """The known satellites within 300 kpc: arrays by column, with nan where nothing is measured."""
    with open(file, encoding="utf8", newline="") as f:
        rows = list(csv.DictReader(f))
    return {c: [r[c] for r in rows] if c in ("name", "host") else np.array([float(r[c] or "nan") for r in rows]) for c in COLUMNS}


# the Sun: distance from the centre and height over the disk [kpc], and its speed towards the centre, along the rotation and upwards
# [km/s] (GRAVITY 2018; Bennett & Bovy 2019; Drimmel & Poggio 2018, as astropy has them since version 4)
SUN, ABOVE, MOVES = 8.122, 0.0208, (12.9, 245.6, 7.78)
POLE, TURN = (192.85948, 27.12825), 122.93192                       # north of the Galaxy on the sky of 2000, and its angle there


def galactic(ra, dec):
    """Matrix from directions in the system of 2000 to (centre, rotation, north of the Galaxy), and the unit vectors of a
    place in the sky: outwards, to the east and to the north, (3, 3, places)."""
    a, d, t = np.radians(POLE[0]), np.radians(POLE[1]), np.radians(TURN)
    north = np.array([math.cos(d) * math.cos(a), math.cos(d) * math.sin(a), math.sin(d)])
    # direction of longitude 0 in the plane
    up = np.array([-math.sin(d) * math.cos(a), -math.sin(d) * math.sin(a), math.cos(d)])
    east = np.array([-math.sin(a), math.cos(a), 0.0])
    centre = math.cos(t) * up + math.sin(t) * east
    turn = np.array([centre, np.cross(north, centre), north])
    a, d = np.radians(ra), np.radians(dec)
    o = np.zeros_like(a)
    frame = np.array([[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], [-np.sin(a), np.cos(a), o],
                      [-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)]])
    return np.einsum("ij,kjn->kin", turn, frame)


def placed(ra, dec, distance, v=None, pmra=None, pmdec=None):
    """Places [kpc] around the centre of the Milky Way, x from the Sun to it and z to the north of the disk, and speeds
    [km/s] if the motions are given: v along the line of sight, pmra (with cos dec) and pmdec in thousandths of an arcsecond a year."""
    out, east, north = galactic(ra, dec)
    tilt = math.asin(ABOVE / SUN)
    lean = np.array([[math.cos(tilt), 0.0, math.sin(tilt)], [0.0, 1.0, 0.0], [-math.sin(tilt), 0.0, math.cos(tilt)]])
    x = lean @ (out * distance - np.array([SUN, 0.0, 0.0])[:, None])
    if v is None:
        return x
    k = 4.740470463 * distance
    return x, lean @ (out * v + east * (k * pmra) + north * (k * pmdec)) + np.array(MOVES)[:, None]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("source", type=Path)
    print(extract(p.parse_args().source), "satellites")
