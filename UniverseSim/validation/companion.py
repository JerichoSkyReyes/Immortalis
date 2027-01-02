"""A heavy clump that falls into a halo like the Milky Way's, as that of the Large Magellanic Cloud does, and what it brings.

  later      scale factor some time after today
  Until      a run as it stood at one of its epochs, and until, its clumps
  weigh      mass and radius of the halo around a place
  line       one clump through all epochs, heaviest the one to follow, and into, the clumps that ended in it
  Path       how far apart two bodies are between the epochs, and where they are nearest to each other
  within     which clumps had their most bound matter within a ball at some epoch
  flatness   how flat the brightest small galaxies lie around the middle
  swayed     speed of the galaxy against the shells of matter around it
  face_on    directions in which the orbit of the heavy clump is seen from above

Masses are in suns, lengths in kpc, speeds in km/s and times in billion years.
"""
import math

import numpy as np

from . import milky_way as mw
from . import milky_way_sky as ms
from . import satellites as sa
from . import satellites_sky as ss
from . import today_check as tc

WIDE = 1.5                                   # comoving Mpc around a place in which its halo ends
DEEP = 5                                     # most bound particles that stand for a clump


def later(bg, years):
    """Scale factor so many billion years after today."""
    om = bg.Omega_b + bg.Omega_cdm
    x = math.sinh(1.5 * math.sqrt(1.0 - om) * bg.params.H0 / 977.792 * (float(mw.age(bg, 1.0)) + years))
    return (om / (1.0 - om) * x * x) ** (1.0 / 3.0)


# -- a run that is not over yet ------------------------------------------------------------------------------------------
class Until:
    """A run of milky_way.Run as it stood at its epoch `last`, as if it had ended there."""

    def __init__(self, run, last):
        self.run, self.a = run, list(run.a[:last + 1])

    def __getattr__(self, name):
        return getattr(self.__dict__["run"], name)


def until(fam, last):
    """Its clumps. fam : milky_way.families of all epochs, whose first one is that of epoch 1. lives and turned_on must come after this."""
    return [dict(q) for q in fam[:last]]


# -- halos -------------------------------------------------------------------------------------------------------------------
def weigh(run, i, centre, x=None):
    """The halo around a place at epoch i as a row of milky_way.ancestors, and its virial mass and radius. clean : distance to the nearest
    particle that is not one of the lightest [comoving Mpc], inf if there is none within WIDE"""
    x = run.load(i)[0] if x is None else x
    a, centre = run.a[i], np.asarray(centre, float)
    d = np.sqrt((mw.near(x - centre[:, None]) ** 2).sum(axis=0))
    who = np.flatnonzero(d < WIDE)
    who = who[np.argsort(d[who])]
    d, m = d[who], np.cumsum(run.mass[who])
    s, om = mw.spheres(run, a, d, m), run.bg.Omega_b + run.bg.Omega_cdm
    critical = tc.density_of(run.bg) * (1.0 + (1.0 - om) / om * a ** 3)
    v = mw.sphere(d, m, ms.virial(om / a ** 3 / (om / a ** 3 + 1.0 - om)) * critical)
    heavy = run.kind[who] < run.high - run.low
    return dict(a=a, z=1.0 / a - 1.0, age=float(mw.age(run.bg, a)), centre=[float(q) for q in centre], critical=s["critical"][0], radius_kpc=1e3 * a * s["critical"][1],
                mean=s["mean"][0], radius_mean=s["mean"][1], virial=v[0], virial_kpc=1e3 * a * v[1], clean=float(d[heavy][0]) if heavy.any() else math.inf)


# -- one clump among many ----------------------------------------------------------------------------------------------
def line(fam, t, k):
    """{t: number} of a clump at every epoch of `fam` at which it is found. t, k : one of them"""
    out, later_ = {t: int(k)}, {}
    e, j = t, int(k)
    while fam[e]["before"][1][j] >= 0:
        e, j = int(fam[e]["before"][0][j]), int(fam[e]["before"][1][j])
        out[e] = j
    for s in range(t + 1, len(fam)):                                  # and on
        e, j = fam[s]["before"]
        last = max(out)
        who = np.flatnonzero((e == last) & (j == out[last]))
        if len(who):
            out[s] = int(who[np.argmax(fam[s]["n"][who])])
    return dict(sorted(out.items()))


def heaviest(fam):
    """Number of the clump of the last epoch that once weighed the most, besides the halo itself, of those that came into it."""
    last = fam[-1]
    who = np.flatnonzero((last["entered"] >= 0) & (np.arange(len(last["n"])) != last["main"]))
    return int(who[np.argmax(last["peak"][who])])


def into(fam, its, first=0):
    """(epoch, number in its list) of the clumps whose matter went into the clump `its`, which comes from `line`, and that are not found
    after that. first : from this epoch on"""
    out = []
    for t, now in enumerate(fam[:-1]):
        if t >= first and t + 1 in its:
            who = np.flatnonzero(~now["goes_on"] & (now["after"] == its[t + 1]))
            out += [(t, int(k)) for k in who if k != its.get(t, -1)]
    return np.array(out, np.int64).reshape(-1, 2).T


def within(x, core, centre, radius, a):
    """Which clumps have their most bound matter within a ball. x : places of the lightest particles at the scale factor a [comoving Mpc].
    core : (clumps, CORE) numbers of the most bound particles. radius : [kpc]"""
    some = np.ma.masked_array(np.maximum(core[:, :DEEP], 0), core[:, :DEEP] < 0)
    d = np.sqrt((mw.near(x[:, some.data] - np.asarray(centre, float)[:, None, None]) ** 2).sum(axis=0))
    return 1e3 * a * np.ma.median(np.ma.masked_array(d, some.mask), axis=1).filled(np.inf) < radius


# -- orbit -------------------------------------------------------------------------------------------------------------------
class Path:
    """The way of a body from another one. t : times. place, speed : (3, times), the speed with the expansion in it. Between the times the
    way is the curve of third degree through the places with these speeds."""

    def __init__(self, t, place, speed):
        self.t, self.place, self.speed = np.asarray(t, float), np.asarray(place, float), np.asarray(speed, float) / sa.GYR

    def at(self, t):
        """(place, speed [km/s]) at some times."""
        t = np.atleast_1d(np.asarray(t, float))
        k = np.clip(np.searchsorted(self.t, t, side="right") - 1, 0, len(self.t) - 2)
        h = self.t[k + 1] - self.t[k]
        s = (t - self.t[k]) / h
        p, q, u, v = self.place[:, k], self.place[:, k + 1], h * self.speed[:, k], h * self.speed[:, k + 1]
        x = (2 * s ** 3 - 3 * s ** 2 + 1) * p + (s ** 3 - 2 * s ** 2 + s) * u + (3 * s ** 2 - 2 * s ** 3) * q + (s ** 3 - s ** 2) * v
        d = ((6 * s ** 2 - 6 * s) * (p - q) + (3 * s ** 2 - 4 * s + 1) * u + (3 * s ** 2 - 2 * s) * v) / h
        return x, d * sa.GYR

    def far(self, t):
        return np.sqrt((self.at(t)[0] ** 2).sum(axis=0))

    def nearest(self, begin=None, step=1e-3):
        """(time, distance, speed) where the two are nearest to each other after the time `begin`."""
        t = np.arange(self.t[0] if begin is None else begin, self.t[-1] + 0.5 * step, step)
        d = self.far(np.minimum(t, self.t[-1]))
        k = int(np.argmin(d))
        return float(t[k]), float(d[k]), float(np.sqrt((self.at(t[k])[1] ** 2).sum()))

    def crosses(self, edge, step=1e-3):
        """First time at which the distance is less than `edge`, a distance at each of the times. None if never."""
        t = np.arange(self.t[0], self.t[-1] + 0.5 * step, step)
        who = np.flatnonzero(self.far(np.minimum(t, self.t[-1])) < np.interp(t, self.t, edge))
        return float(t[who[0]]) if len(who) else None


def face_on(place, speed):
    """Directions (right, up, towards the eye) as rows, so that an orbit with this place and speed is seen from above, going round
    against the clock, with the place to the right."""
    right = place / np.linalg.norm(place)
    eye = np.cross(place, speed)
    eye /= np.linalg.norm(eye)
    return np.array([right, np.cross(eye, right), eye])


# -- small galaxies ------------------------------------------------------------------------------------------------------
def flatness(place, stars, scatter, many, draws, rng):
    """Shortest over longest axis of the places (3, clumps) of the `many` clumps with the most stars, in draws from the scatter of the
    rule. stars, scatter : log10 of the stars and its scatter, -99 for a clump that does not count"""
    out = []
    for _ in range(draws):
        who = np.argsort(-stars - scatter * rng.standard_normal(len(stars)), kind="stable")[:many]
        out.append(sa.flat(place[:, who]))
    return np.array(out)


def starry(s, rule, everywhere=False):
    """(log10 of the stars that each clump of satellites_check.Stored still has, and the scatter), -99 if it is not where satellites of the Milky Way
    are counted. everywhere : do not ask for that"""
    middle, scatter, _, _ = ss.RULES[rule]
    there = everywhere | (sa.share(s, None) > 0.0)
    return np.where(there, middle(s.peak * s.more, 1.0 / s.a_in - 1.0) + np.log10(np.maximum(s.stars(rule), 1e-12)), -99.0), scatter(s.peak)


# -- what the halo feels ---------------------------------------------------------------------------------------------------
def swayed(x, v, mass, place, speed, a, edges):
    """Mean speed (3, shells) of the matter in shells around the galaxy against it, and the mass in each. x, v : places [comoving Mpc] and
    speeds against the expansion of the particles that count. place, speed : those of the galaxy. edges : [kpc]"""
    d = mw.near(x - np.asarray(place, float)[:, None])
    far = 1e3 * a * np.sqrt((d ** 2).sum(axis=0))
    shell = np.searchsorted(edges, far, side="right") - 1
    ok = np.flatnonzero((shell >= 0) & (shell < len(edges) - 1))
    weight = np.bincount(shell[ok], mass[ok], len(edges) - 1)
    return np.array([np.bincount(shell[ok], mass[ok] * (v[k, ok] - speed[k]), len(edges) - 1) for k in range(3)]) / np.maximum(weight, 1e-30), weight
