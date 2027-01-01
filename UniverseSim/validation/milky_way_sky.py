"""Published formulas and measurements for one halo as heavy as the Milky Way's.

  profiles         Navarro, Frenk & White 1997 and Einasto, with the concentrations of relaxed
                   halos from Dutton & Maccio 2014 (arXiv:1402.7073, equations 8 and 14 to 17)
  detail           radius down to which the number of particles is enough: Power et al. 2003
                   (arXiv:astro-ph/0201544) as Navarro et al. 2010 write it (arXiv:0810.1522, equation 1)
  small clumps     Wang et al. 2012 (arXiv:1203.4097, equation 1, section 3 and table 1) by rotation speed,
                   Boylan-Kolchin et al. 2010 (arXiv:0911.4484, equations 8 and 13) by mass, and the six
                   halos of Aquarius (Springel et al. 2008, arXiv:0809.0898, equations 4 and 10, tables 1
                   and 2, figures 11 and 27). How many belong to a halo that is dense in the middle: Mao et al.
                   2015 (arXiv:1503.02637, equations 5, 8 and 9 and table 1). How much 68 halos of one run differ:
                   Ishiyama et al. 2009 (arXiv:0812.0683, figure 4b). How many were once heavier than some mass:
                   Garrison-Kimmel et al. 2014 (arXiv:1310.6746, equation 1). How many ever come into a halo: Giocoli
                   et al. 2008 (arXiv:0712.1563, equation 2). How many fewer are left in halos that formed early:
                   Gao et al. 2011 (arXiv:1006.2882, section 3.3).
                   Which of them can be trusted one by one: van den Bosch & Ogiya 2018 (arXiv:1801.05427,
                   equation 19 and section 6.1). How many a galaxy in the middle leaves: Garrison-Kimmel et al.
                   2017 (arXiv:1701.03792, table 1)
  Milky Way        its mass (Callingham et al. 2019, arXiv:1808.10456; Cautun et al. 2020,
                   arXiv:1911.04557), its rotation (Eilers et al. 2019, arXiv:1810.09466, table 3)
                   and the number of its satellites (Nadler et al. 2020, arXiv:1912.03303; Tan et al. 2025,
                   arXiv:2509.12313, equation 9 and table 4)
  stars and gas    the disks, the bulge and the thin gas around them as Cautun et al. fit them
                   (tables 1 and 2), and how much their weight draws the dark matter in (equation 11)

Masses are in suns, lengths in kpc and speeds in km/s, without factors of h.
"""
from functools import lru_cache
import math

import numpy as np
from scipy import special

G = 4.30091e-6                               # kpc (km/s)^2 / sun
GEV = 37.96                                  # GeV/cm^3 in a sun per cubic parsec

PAPERS = {
    "Callingham et al. 2019": "Callingham et al. 2019, arXiv:1808.10456", "Cautun et al. 2020": "Cautun et al. 2020, arXiv:1911.04557",
    "Eilers et al. 2019": "Eilers et al. 2019, arXiv:1810.09466", "Dutton & Macciò 2014": "Dutton & Macciò 2014, arXiv:1402.7073",
    "Wang et al. 2012": "Wang et al. 2012, arXiv:1203.4097", "Boylan-Kolchin et al. 2010": "Boylan-Kolchin et al. 2010, arXiv:0911.4484",
    "Springel et al. 2008": "Springel et al. 2008, arXiv:0809.0898", "Mao et al. 2015": "Mao et al. 2015, arXiv:1503.02637",
    "Ishiyama et al. 2009": "Ishiyama et al. 2009, arXiv:0812.0683", "Giocoli et al. 2008": "Giocoli et al. 2008, arXiv:0712.1563", "Gao et al. 2011": "Gao et al. 2011, arXiv:1006.2882",
    "Nadler et al. 2020": "Nadler et al. 2020, arXiv:1912.03303", "Tan et al. 2025": "Tan et al. 2025, arXiv:2509.12313",
    "de Salas & Widmark 2021": "de Salas & Widmark 2021, arXiv:2012.11477"}
# total mass within 200 times the critical density: value, error down, error up
MASSES = {
    "Callingham et al. 2019": (1.17e12, 0.15e12, 0.21e12),       # satellites
    "Cautun et al. 2020": (1.08e12, 0.14e12, 0.20e12)}           # rotation, satellites and others
# concentration of the dark matter before the stars and the gas drew it in
CONCENTRATION = {"Callingham et al. 2019": (10.9, 2.0, 2.6), "Cautun et al. 2020": (9.4, 2.6, 1.9)}
# dark matter at the place of the Sun [GeV/cm^3]
LOCAL = {"Eilers et al. 2019": (0.30, 0.03, 0.03), "Cautun et al. 2020": (0.33, 0.02, 0.02)}
LOCAL_RANGE = (0.3, 0.6)                     # of other studies (de Salas & Widmark 2021, arXiv:2012.11477)
SLOPE = (-1.7, 0.1, 0.46)                    # of the rotation with distance [km/s/kpc], its error and that of the whole scale (Eilers et al. 2019)
SUN = 8.122                                  # distance of the Sun from the centre that Eilers et al. use
# galaxies around the Milky Way: number, error down, error up, and what is counted
SATELLITES = {"Nadler et al. 2020": (220, 50, 50), "Tan et al. 2025": (265, 47, 79)}
# the faintest of them sit in clumps that never weighed more than this (Nadler et al. 2020, 95% sure), so that
# heavier ones can hold a galaxy [suns]
FAINTEST = 3.2e8
# how the satellites thin out with distance: core of the profile of Tan et al. 2025 [kpc], its errors, and the
# distances that it holds for
THINNING = (21.0, 6.0, 9.0)
BETWEEN = (10.0, 300.0)

# rotation of the Milky Way: radius, speed, error down, error up. The scale as a whole is uncertain by 2 to 5%
ROTATION = (
    (5.27, 226.83, 1.91, 1.90), (5.74, 230.80, 1.43, 1.35), (6.23, 231.20, 1.70, 1.10), (6.73, 229.88, 1.44, 1.32),
    (7.22, 229.61, 1.37, 1.11), (7.82, 229.91, 0.92, 0.88), (8.19, 228.86, 0.80, 0.67), (8.78, 226.50, 1.07, 0.95),
    (9.27, 226.20, 0.72, 0.62), (9.76, 225.94, 0.42, 0.52), (10.26, 225.68, 0.44, 0.40), (10.75, 224.73, 0.38, 0.41),
    (11.25, 224.02, 0.33, 0.54), (11.75, 223.86, 0.40, 0.39), (12.25, 222.23, 0.51, 0.37), (12.74, 220.77, 0.54, 0.46),
    (13.23, 220.92, 0.57, 0.40), (13.74, 217.47, 0.64, 0.51), (14.24, 217.31, 0.77, 0.66), (14.74, 217.60, 0.65, 0.68),
    (15.22, 217.07, 1.06, 0.80), (15.74, 217.38, 0.84, 1.07), (16.24, 216.14, 1.20, 1.48), (16.74, 212.52, 1.39, 1.43),
    (17.25, 216.41, 1.44, 1.85), (17.75, 213.70, 2.22, 1.65), (18.24, 207.89, 1.76, 1.88), (18.74, 209.60, 2.31, 2.77),
    (19.22, 206.45, 2.54, 2.36), (19.71, 201.91, 2.99, 2.26), (20.27, 199.84, 3.15, 2.89), (20.78, 198.14, 3.33, 3.37),
    (21.24, 195.30, 5.99, 6.50), (21.80, 213.67, 15.38, 12.18), (22.14, 176.97, 28.58, 18.57), (22.73, 193.11, 27.64, 19.05),
    (23.66, 176.63, 18.67, 16.74), (24.82, 198.42, 6.50, 6.12))
ROTATION_SCALE = (0.02, 0.05)                # size of the errors that all its points share

# The model of Cautun et al.: bulge, then disks as (suns / pc^2, radius [kpc], height [kpc], hole [kpc])
BULGE = dict(dense=103.0, core=0.075, cut=2.1, flat=0.5, slope=1.8)
DISKS = {"thin disk": (731.0, 2.63, 0.300, 0.0), "thick disk": (101.0, 3.80, 0.900, 0.0),
         "atomic gas": (53.0, 7.0, 0.085, 4.0), "molecular gas": (2200.0, 1.5, 0.045, 12.0)}
AROUND = dict(share=0.058, slope=-1.46)      # thin gas around the disk: share of the total mass, slope of its density
BARYONS = 0.157                              # share of the gas and stars in all matter


# -- profiles ---------------------------------------------------------------------------------------
def inner(x):
    """Mass of a halo of Navarro, Frenk and White within x core radii, over 4 pi rho r^3."""
    return np.log1p(x) - x / (1.0 + x)


def nfw(r, dense, core):
    x = r / core
    return dense / (x * (1.0 + x) ** 2)


def einasto(r, dense, core, bend):
    """dense : density where the profile falls as r^-2, which is at the radius `core`"""
    return dense * np.exp(-2.0 / bend * ((r / core) ** bend - 1.0))


def moore(r, dense, core):
    """The profile of Moore et al. 1999, steeper in the middle."""
    x = (r / core) ** 1.5
    return dense / (x * (1.0 + x))


def fitted(r, rho, free=False, shape=nfw):
    """(dense, core) of the nearest profile of Navarro, Frenk and White or of another shape, or with `free`
    (dense, core, bend) of the nearest one of Einasto, and the spread in ln rho."""
    from scipy.optimize import least_squares
    y = np.log(rho)
    shape = einasto if free else shape
    begin = [y[len(y) // 2], math.log(0.1 * r[-1])] + ([math.log(0.17)] if free else [])
    off = lambda p: np.log(shape(r, *np.exp(p))) - y
    got = least_squares(off, begin, bounds=([-np.inf, math.log(0.01 * r[-1])] + [math.log(0.05)] * free,
                                            [np.inf, math.log(r[-1])] + [math.log(0.6)] * free))
    return [float(v) for v in np.exp(got.x)], float(np.sqrt(np.mean(got.fun ** 2)))


def concentration(mass, h, free=False):
    """Middle one of relaxed halos today. The scatter is 0.11 dex."""
    a, b = (0.977, -0.130) if free else (0.905, -0.101)
    return 10.0 ** (a + b * math.log10(mass * h / 1e12))


SCATTER = 0.11


def certain(count, dense):
    """Relaxation time over the time of an orbit at the edge. From 1 on speeds of rotation
    are right to about 10%, from 7 on to 2.5%.

    count : particles within a radius, dense : mean density within it over the critical one"""
    n = np.maximum(count, 2.0)
    return math.sqrt(200.0) / 8.0 * n / np.log(n) / np.sqrt(dense)


def top(c):
    """Highest speed of rotation of a halo of Navarro, Frenk and White over that at its edge."""
    return math.sqrt(c / 2.1626 * inner(2.1626) / inner(c))


# -- small clumps -----------------------------------------------------------------------------------
# speeds over that of the halo at its edge, and how many particles a halo needs for all of its clumps that are
# faster (Wang et al. 2012, table 1). The next formula was made for these speeds
ENOUGH = {0.1: 1.0e6, 0.15: 2.5e5, 0.2: 1.2e5, 0.25: 7.5e4, 0.3: 2.5e4, 0.35: 1.8e4, 0.4: 1.0e4, 0.45: 7.5e3, 0.5: 5.0e3}


def by_speed(v):
    """Mean number of clumps within 200 times the critical density whose highest rotation
    speed is more than v times that of the halo at its edge."""
    return 10.2 * (np.asarray(v) / 0.15) ** -3.11


def enough(v):
    """Particles within 200 times the critical density from which on that number can be counted in a run."""
    return np.exp(np.interp(np.log(v), np.log(list(ENOUGH)), np.log(list(ENOUGH.values()))))


def weight(v):
    """Typical mass [suns] of a clump whose highest rotation speed is v [km/s] (Springel et al. 2008, figure 27)."""
    return 3.37e7 * (np.asarray(v) / 10.0) ** 3.49


def by_mass(m):
    """Mean number of clumps within the virial radius heavier than m times the halo."""
    m = np.asarray(m)
    return (m / 0.01) ** -0.935 * np.exp(-(m / 0.096) ** 1.29)


# spread of by_mass from halo to halo, beside chance. That of by_speed in table 1 of Wang et al. 2012 is as large
SPREAD = 0.18


def sharp(top, at, soft):
    """Highest rotation speed that a clump would have if gravity were not softened. at : radius of the speed
    `top` in the run, soft : softening as the length of a Plummer sphere (Springel et al. 2008, equation 10)"""
    return np.asarray(top) * np.sqrt(1.0 + (soft / np.asarray(at)) ** 2)


def by_build(v, top, edge, peak):
    """Mean number of clumps within the virial radius that rotate faster than v, in a halo whose own highest
    speed is `top` and whose speed at that radius is `edge`: the denser its middle, the fewer (Mao et al. 2015).
    peak : 1.686 over the spread of matter on the scale of its mass"""
    a, b, n = 0.49 * (top / edge) ** -0.9, 1.4 * (top / edge) ** -2.5, -3.05 * peak ** -0.1
    return np.maximum((np.asarray(v) / (a * edge)) ** n - (b / a) ** n, 0.0)


def came(m):
    """Mean number of clumps that ever came into a halo by themselves and weighed more than m times what it weighs
    today (Giocoli et al. 2008)."""
    s, many, cut = 0.8, 0.21, 6.283
    u = cut * (np.asarray(m, float) / s) ** 3
    k = s / 3.0
    return many / 3.0 * cut ** k * (u ** -k * np.exp(-u) - special.gammaincc(1.0 - k, u) * special.gamma(1.0 - k)) / k


# 68 halos of 1.5 to 3e12 suns in one published run with particles of 1e6 suns and a softening of 0.7 kpc: how dense
# the middle is, as the virial radius over the core of the profile of Moore et al., and how many clumps within that
# radius turn faster than a tenth of the halo's own highest speed (Ishiyama et al. 2009, read off their figure 4b)
CROWDS = (
    (1.34, 79), (1.88, 91), (3.16, 34), (3.24, 56), (3.32, 55), (4.09, 55), (4.26, 44), (4.38, 39), (4.42, 55),
    (4.63, 37), (4.81, 21), (4.89, 39), (5.02, 46), (5.03, 64), (5.06, 83), (5.1, 58), (5.12, 39), (5.19, 28),
    (5.23, 44), (5.24, 42), (5.3, 55), (5.33, 46), (5.36, 35), (5.38, 40), (5.39, 80), (5.4, 45), (5.41, 65),
    (5.47, 35), (5.64, 15), (5.75, 54), (5.76, 45), (5.82, 33), (5.85, 36), (5.85, 59), (5.97, 55), (6.01, 25),
    (6.01, 29), (6.06, 68), (6.11, 52), (6.13, 42), (6.23, 36), (6.64, 38), (6.79, 25), (6.84, 50), (6.88, 23),
    (6.9, 36), (6.91, 43), (7.02, 18), (7.03, 19), (7.06, 50), (7.07, 44), (7.23, 38), (7.28, 34), (7.3, 28),
    (7.36, 29), (7.39, 23), (7.5, 16), (7.65, 36), (7.69, 32), (7.72, 34), (7.75, 32), (7.99, 23), (8.05, 26),
    (8.13, 20), (8.27, 22), (8.33, 30), (9.06, 25), (9.34, 14))
VIRIAL = 178.0                               # their virial density over the critical one, times the share of matter to the power 0.4


def once(m):
    """Mean number of clumps within the virial radius today that once weighed more than m times the halo. From 48 halos
    that were run with particles of 1.9e5 suns in a universe close to the measured one (Garrison-Kimmel et al. 2014)."""
    return 3.85 * (np.asarray(m) / 0.01) ** -0.9


# small clumps of the halos of one mass that formed last over those of the ones that formed first, a third of all
# each (Gao et al. 2011, 219 halos)
LATE = 1.25


def early():
    """Small clumps of a halo of the third that formed first over those of the mean halo of its mass."""
    return 3.0 / (1.0 + math.sqrt(LATE) + LATE)


# the halos of Aquarius in the runs with 0.8 to 9.6 million particles where the mean density is 50 times the
# critical one: these particles, clumps of at least 20 of them, and their share of the mass
EQUAL = {"A-5": (808479, 299, 0.0864), "A-4": (6424399, 1960, 0.0968), "B-4": (4683037, 1614, 0.0826), "C-4": (7110775, 1972, 0.0602),
         "D-4": (9579672, 3116, 0.1067), "E-4": (5982797, 2024, 0.0753)}


def equal(particles):
    """Clumps of at least 20 particles that the halos of Aquarius have with as much detail: so many particles
    where the mean density is 50 times the critical one. The mean, and the spread from halo to halo over it"""
    many = np.array([k / (n / 20.0) ** 0.9 for n, k, _ in EQUAL.values()])
    return float(many.mean()) * (particles / 20.0) ** 0.9, float(many.std(ddof=1) / many.mean())


def closer(r, edge):
    """Share of the clumps within `edge` that is within r, both over the radius of 200 times the critical density."""
    bend, core = 0.678, 0.81
    many = lambda x: special.gammainc(3.0 / bend, 2.0 / bend * (x / core) ** bend)
    return float(many(r) / many(edge))


def aquarius(low, high, half):
    """Clumps of masses between low and high where the mean density is 50 times the critical
    one, in the mean halo of Aquarius. half : mass within that radius"""
    a, m0 = 8.21e7 / half, 1e-5 * half
    return a * m0 / 0.9 * ((low / m0) ** -0.9 - (high / m0) ** -0.9)


# clumps that turn faster than 5 km/s in two halos of 1.1 and 1.6e12 suns, in shells that end at these distances [kpc]:
# in runs of dark matter alone, and in runs with gas, stars and a galaxy in the middle
GALAXY = ((25.0, 81, 13), (50.0, 323, 106), (100.0, 921, 517), (300.0, 3167, 2278))


def left(far):
    """Share of the clumps at the distances far [kpc] that is left where a galaxy sits in the middle."""
    edge, alone, beside = np.array(GALAXY).T
    return (beside / alone)[np.minimum(np.searchsorted(edge, far), len(edge) - 1)]


def sound(now, most, half, soft):
    """Whether a clump can be trusted by itself: it has enough particles for what it came in with, and half of its
    mass lies well beyond the softening. now, most : particles today and at most, half : radius of half its mass,
    soft : softening as the length of a Plummer sphere"""
    return (np.asarray(now) > 80.0 * np.asarray(most, float) ** 0.2) & (np.asarray(half) > 6.9 * soft)


def nearer(r, core=THINNING[0], between=BETWEEN):
    """Share of the Milky Way's satellites that are within r, of those between the two distances `between` [kpc]."""
    def many(x):
        y = core / (x + core)
        return np.log(x + core) + 2.0 * y - 0.5 * y * y
    low, high = many(between[0]), many(between[1])
    return (many(np.clip(r, *between)) - low) / (high - low)


def virial(omega):
    """Density of a virialized halo over the critical one (Bryan & Norman 1998)."""
    x = omega - 1.0
    return 18.0 * math.pi ** 2 + 82.0 * x - 39.0 * x * x


# -- stars and gas --------------------------------------------------------------------------------------
def _bulge(r):
    """Density at the distance r, with the flattening taken out [suns / kpc^3]."""
    b = BULGE
    return 1e9 * b["dense"] / (1.0 + r / b["core"]) ** b["slope"] * np.exp(-(r / b["cut"]) ** 2)


def _surface(R, disk):
    s, scale, _, hole = disk
    return 1e6 * s * np.exp(-hole / np.maximum(R, 1e-9) - R / scale)


def _around(r, mass, edge):
    return AROUND["share"] * mass * (np.asarray(r, float) / edge) ** (3.0 + AROUND["slope"])


def galaxy(r, mass, edge):
    """Mass of stars and gas within spheres of the radii r, part by part.

    mass, edge : those of the whole halo, for the thin gas around the disk"""
    r = np.asarray(r, float)
    out = {}
    b = BULGE
    # a flattened body: surfaces of equal density are ellipsoids. Its mass within a sphere
    mu, w = np.polynomial.legendre.leggauss(24)
    mu, w = 0.5 * (mu + 1.0), 0.5 * w
    q = np.geomspace(1e-4, 30.0, 1200)
    d = _bulge(q[:, None] * np.sqrt(1.0 - mu ** 2 + (mu / b["flat"]) ** 2)) @ w
    grown = np.concatenate([[0.0], np.cumsum(0.5 * np.diff(q) * 4.0 * math.pi * (d[1:] * q[1:] ** 2 + d[:-1] * q[:-1] ** 2))])
    out["bulge"] = np.interp(r, q, grown)
    for name, disk in DISKS.items():
        R = np.linspace(0.0, 1.0, 801)[1:] - 0.5 / 800
        y = r[..., None] * R
        inside = 1.0 - np.exp(-np.sqrt(np.maximum(r[..., None] ** 2 - y ** 2, 0.0)) / disk[2])
        out[name] = np.sum(2.0 * math.pi * y * _surface(y, disk) * inside, axis=-1) * r / 800
    out["gas around"] = _around(r, mass, edge)
    return out


@lru_cache(maxsize=64)
def _sheet(R, disk):
    """The same for a disk alone, from the waves that it is made of. R : tuple of radii"""
    R = np.array(R)
    k = np.linspace(0.0, 1.0, 6001)[1:] ** 2 * 120.0                     # 1/kpc
    s = np.linspace(0.0, 1.0, 4001)[1:] * max(40.0, 14.0 * disk[1])
    sheet = _surface(s, disk) * s
    wave = np.array([np.trapezoid(sheet * special.j0(q * s), s) for q in k]) / (1.0 + k * disk[2])
    return 2.0 * math.pi * G * R * np.trapezoid(wave * k * special.j1(np.outer(R, k)), k, axis=1)


def pull(R, mass, edge):
    """Square of the speed of rotation in the plane of the disk that each part gives."""
    R = np.asarray(R, float)
    ball = galaxy(R, mass, edge)
    return {**{name: G * ball[name] / R for name in ("bulge", "gas around")},
            **{name: _sheet(tuple(R.tolist()), disk) for name, disk in DISKS.items()}}


def drawn_in(dark, stars, before):
    """Dark mass within a radius after the stars and the gas have gathered there.

    dark : dark mass within it in a run with gravity alone, stars : stars and gas there now,
    before : the same in the run with gravity alone, in which they follow the dark matter"""
    return dark * (0.45 + 0.38 * (stars / before + 1.16) ** 0.53)
