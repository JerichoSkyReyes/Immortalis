"""Which small clumps of a halo hold a galaxy, where these are today, and how they moved.

  Small      the small clumps that came into the halo of a run: what each weighed at most, when it came in, and where
             it is today. Those that the run has lost too: their most bound particle shows where they would be
  again      which clump of another run of the same halo holds the matter of each of them today
  bright     chance that each of them holds a galaxy brighter than some magnitudes by a published rule
  complete   how much of their number lies in clumps that a run can show
  turns      how near to the middle and how far from it an orbit leads
  period     how long it takes
  rotation   speeds of rotation of a clump closer in than a run can show
  bulk       mass of a clump as the published rules count it, over that of its bound particles
  flat       how flat a set of places lies around the middle

Masses are in suns, lengths in kpc and speeds in km/s.
"""
import math

import numpy as np

from . import milky_way as mw
from . import milky_way_sky as ms
from . import satellites_sky as ss
from . import today_check as tc

KEEP = 64                                    # particles that a clump once had at least to be counted
GYR = 0.977792                               # billion years in kpc / (km/s)
NEAR, REACH = ss.NEAR, ss.REACH


def turned_on(fam, particle, end):
    """Adds to each epoch of milky_way.lives whether a clump was ever heavy enough for stars to form, before it came into
    the large halo. end : redshift at which the first light heated the gas"""
    for t, now in enumerate(fam):
        now["lit"] = now["n"] * particle > ss.threshold(1.0 / now["a"] - 1.0, end)
        now["lit"][(now["entered"] >= 0) & (now["entered"] < t)] = False
        e, k = now["before"]
        for s in np.unique(e[e >= 0]):
            w = np.flatnonzero(e == s)
            now["lit"][w] |= fam[s]["lit"][k[w]]
    return fam


def lost(fam):
    """(epoch, number in its list) of the clumps whose matter went into the main ancestor and that are not found after that."""
    out = []
    for t, now in enumerate(fam[:-1]):
        who = np.flatnonzero(~now["goes_on"] & (now["after"] >= 0))
        out += [(t, int(k)) for k in who if now["after"][k] == fam[t + 1]["main"] and k != now["main"]]
    return np.array(out, np.int64).reshape(-1, 2).T


class Small:
    """The small clumps of a finished run that once had KEEP particles and came into its halo.

    fam : milky_way.families with cores=True, lives and turned_on. rows : milky_way.ancestors
    Arrays over the clumps, those that are still there first, the heaviest first among them and among the others:
    there       whether the run still has it
    peak        largest mass, and z_peak, its redshift
    a_in        scale factor at which it came into the halo, that of the last epoch if it is around it and never was inside
    lit         whether it was ever heavy enough for stars by the rule of Benitez-Llambay & Frenk
    mass, top, at, half      mass, highest speed of rotation and its radius, radius of half the mass today, or where it was seen last
    a_last      scale factor at which it was seen last
    torn        whether it was the galaxy that tore it apart: the same run without a galaxy still has it. None here,
                satellites_check.py finds them
    place, speed             (3, clumps) from the middle of the halo and its speed

    `Today` is the last epoch of the run, whenever that is. gone : the clumps that count as lost, if not those of `lost`"""

    def __init__(self, run, fam, rows, *, keep=KEEP, reach=REACH, gone=None):
        last, end, now = fam[-1], rows[-1], run.a[-1]
        main = last["main"]
        ok = np.flatnonzero((last["peak"] >= keep * run.particle) & (last["far"] < reach) & (np.arange(len(last["n"])) != main))
        ok = ok[np.argsort(-last["peak"][ok], kind="stable")]
        t, k = lost(fam) if gone is None else gone
        peak = np.array([fam[i]["peak"][j] for i, j in zip(t, k)])
        some = np.flatnonzero(peak >= keep * run.particle)
        some = some[np.argsort(-peak[some], kind="stable")]
        t, k = np.concatenate([np.full(len(ok), len(fam) - 1), t[some]]), np.concatenate([ok, k[some]])
        pick = lambda name: np.array([fam[i][name][..., j] for i, j in zip(t, k)])
        self.there = np.arange(len(t)) < len(ok)
        a = np.array([q["a"] for q in fam])
        self.peak, self.z_peak = pick("peak"), 1.0 / a[pick("peaked").astype(int)] - 1.0
        entered = pick("entered").astype(int)
        self.a_in = np.where(entered >= 0, a[entered], np.where(self.there, now, a[t]))
        self.lit, self.a_last = pick("lit").astype(bool), a[t]
        self.mass, self.top, self.at, self.half = pick("n") * run.particle, pick("top"), 1e3 * pick("at"), 1e3 * pick("half")
        # the middle of the halo moves with its innermost matter, if its row does not say how
        x, v = run.load(len(run.a) - 1, fine=True)
        centre = np.array(end["centre"])
        inner = ((x - centre[:, None]) ** 2).sum(axis=0) < (0.01 * end["radius_kpc"] / 1e3 / now) ** 2
        flow = np.array(end["speed"]) if "speed" in end else v[:, inner].mean(axis=1)
        place, speed = pick("centre").T, pick("v").T
        deep = np.array([fam[i]["core"][j][0] for i, j in zip(t, k)])
        gone = ~self.there
        place[:, gone], speed[:, gone] = x[:, deep[gone]], v[:, deep[gone]]
        self.place = 1e3 * now * (place - centre[:, None])
        self.speed = speed - flow[:, None] + float(mw.hubble(run.bg, now)) * 1e-3 * self.place
        self.far = np.sqrt((self.place ** 2).sum(axis=0))
        self.core = np.array([fam[i]["core"][j] for i, j in zip(t, k)], np.int32).reshape(-1, mw.CORE)
        self.number = np.where(self.there, k, -1)                         # in the list of today
        self.torn = np.zeros(len(t), bool)

    def __len__(self):
        return len(self.peak)


def again(small, run, other, owner, main, peak, alike=3.0, least=5):
    """For each clump of `small`, which come from `run`, the clump of today in the run `other` that holds most of its most
    bound matter, or -1. Both runs began with the same waves, and every particle of `other`, which has the same or more
    of them, began in the cell of one of `run`.

    owner : clump of each light particle of `other` today. main : the halo itself in that list. peak : largest mass that
    each clump of the list ever had. alike : by how much that mass may differ. least : particles of it that are needed"""
    if other.high == run.high and np.array_equal(run.origin, other.origin):
        parent = np.arange(run.origin.shape[1])
    else:
        parent = mw.parents(run, other)
    n = run.origin.shape[1]
    order = np.argsort(parent, kind="stable")
    edge = np.searchsorted(parent[order], np.arange(n + 1))
    votes = []
    for k, core in enumerate(small.core):
        children = np.concatenate([order[edge[p]:edge[p + 1]] for p in core[core >= 0]])
        to = owner[children]
        to = to[(to >= 0) & (to != main)]
        if len(to):
            clump, many = np.unique(to, return_counts=True)
            ok = (many >= least) & (np.abs(np.log(peak[clump] / small.peak[k])) < math.log(alike))
            votes += [(int(v), k, int(c)) for c, v in zip(clump[ok], many[ok])]
    out, taken = np.full(len(small), -1), set()
    for _, k, c in sorted(votes, key=lambda q: (-q[0], q[1])):          # each clump of the other run belongs to one
        if out[k] < 0 and c not in taken:
            out[k] = c
            taken.add(c)
    return out


# -- stars ------------------------------------------------------------------------------------------------------
def share(small, power=1.0, between=(NEAR, REACH)):
    """Chance that each clump is there as a satellite, between two distances from the middle [kpc]: 1 if the run still has it. If the run
    has lost it, that of satellites_sky.lasting, but 0 if the galaxy tore it apart. power : 0 for those alone that the run has, None for all"""
    gone = 1.0 if power is None else ss.lasting(small.a_in, power) * ~small.torn if power else 0.0
    return np.where(small.there, 1.0, gone) * (small.far >= between[0]) * (small.far < between[1])


def bright(small, rule, than, *, weight=1.0, heavier=1.0, stars=1.0):
    """Chance that each clump is a satellite brighter than the magnitudes `than` by one of the rules of satellites_sky: (magnitudes, clumps).
    weight : chance that it is there. heavier : mass as the rules count it over that of the bound particles. stars : share of its stars that it still has"""
    return ss.brighter(rule, small.peak * heavier, 1.0 / small.a_in - 1.0, than, stars) * weight


def complete(rule, than, least, *, heavier=1.0, steep=0.9, z=1.0):
    """Share of the galaxies brighter than the magnitudes `than` whose clumps once weighed more than `least`, if the number
    of clumps above a mass goes as the mass to the power -steep."""
    m = np.geomspace(1e6, 1e13, 1401)
    many = ss.brighter(rule, m * heavier, np.full(len(m), z), than) * m ** -steep          # in equal steps of log mass
    return (many * (m >= least)).sum(axis=1) / many.sum(axis=1)


# -- orbits -----------------------------------------------------------------------------------------------------
def _deep(radii, mass):
    """Distances, and the potential there over that at the first one, in the pull of the mass within the radii."""
    r = np.geomspace(0.05, radii[-1], 4000)
    pull = ms.G * np.exp(np.interp(np.log(r), np.log(radii), np.log(np.maximum(mass, 1e-9)))) / r ** 2
    return r, np.concatenate([[0.0], np.cumsum(0.5 * (pull[1:] + pull[:-1]) * np.diff(r))])


def turns(far, along, across, radii, mass):
    """Nearest and farthest distance of orbits [kpc] in the steady pull of the mass within the radii.

    far : distance now. along, across : speed along and across the radius. The farthest one is inf if the orbit leads
    beyond the last radius"""
    r, deep = _deep(radii, mass)
    low, high = np.empty((2, len(far)))
    for i, (d, u, w) in enumerate(zip(far, along, across)):
        left = u * u + w * w + 2.0 * (np.interp(d, r, deep) - deep) - (d * w / r) ** 2         # square of the speed along the radius
        k = int(np.searchsorted(r, d))
        inside, outside = np.flatnonzero(left[:k] < 0.0), np.flatnonzero(left[k:] < 0.0)
        low[i] = min(r[inside[-1] + 1], d) if len(inside) and inside[-1] + 1 < len(r) else r[0]
        high[i] = (max(r[k + outside[0] - 1], d) if k + outside[0] > 0 else d) if len(outside) else math.inf
    return low, high


def period(low, high, radii, mass, steps=200):
    """Time [billion years] from one nearest distance to the next on such orbits, but not less than it takes once around at the nearest
    distance, which is the time of a round orbit. inf where the farthest distance is"""
    r, deep = _deep(radii, mass)
    at = lambda q: np.interp(q, r, deep)
    a, b = np.asarray(low, float), np.asarray(high, float)
    there = np.isfinite(b)
    b = np.maximum(np.where(there, b, 2.0 * a), 1.02 * a)
    turning = 2.0 * (at(b) - at(a)) / (a ** -2 - b ** -2)                                 # square of distance times speed across
    t = (np.arange(steps)[:, None] + 0.5) / steps * 0.5 * math.pi
    q = a + (b - a) * np.sin(t) ** 2
    speed = np.sqrt(np.maximum(2.0 * (at(a) - at(q)) + turning * (a ** -2 - q ** -2), 1e-9 * (at(b) - at(a))))       # along the radius
    along = 2.0 * ((b - a) * np.sin(2.0 * t) / speed).sum(axis=0) * 0.5 * math.pi / steps
    around = 2.0 * math.pi * a / np.sqrt(ms.G * np.exp(np.interp(np.log(a), np.log(radii), np.log(np.maximum(mass, 1e-9)))) / a)
    return np.where(there, np.maximum(along, around) * GYR, math.inf)


def split(place, speed):
    """Distance, and speed along and across the radius."""
    far = np.sqrt((place ** 2).sum(axis=0))
    along = (place * speed).sum(axis=0) / far
    return far, along, np.sqrt(np.maximum((speed ** 2).sum(axis=0) - along ** 2, 0.0))


# -- what the stars feel ------------------------------------------------------------------------------------------
def rotation(r, top, at, soft=0.0):
    """Speed of rotation at the radii r of a clump whose highest speed is `top` at the radius `at`, if its profile is that
    of Navarro, Frenk and White. soft : softening of the run, as the length of a Plummer sphere, whose effect on the
    highest speed is taken out (Springel et al. 2008)"""
    x = 2.1626 * np.asarray(r, float) / at
    return ms.sharp(top, at, soft) * np.sqrt(2.1626 / x * ms.inner(x) / ms.inner(2.1626))


def bulk(run, i, libs, rows, least=200, most=400, away=3.0):
    """Mass within 200 times the critical density and within the virial density over that of the bound particles, for the
    clumps of an epoch that stand alone: medians, and how many there are."""
    x, _ = run.load(i, fine=True)
    now, _, _ = mw.catalogue(run, i, libs)
    a, om = run.a[i], run.bg.Omega_b + run.bg.Omega_cdm
    critical = tc.density_of(run.bg) * (1.0 + (1.0 - om) / om * a ** 3)
    share = om / a ** 3 / (om / a ** 3 + 1.0 - om)
    r = {round(q["a"], 9): q for q in rows}.get(round(a, 9))
    far = np.sqrt(((now["centre"] - np.array(r["centre"])[:, None]) ** 2).sum(axis=0)) * 1e3 * a if r else np.full(len(now["n"]), np.inf)
    who = np.flatnonzero(now["first"] & (now["n"] >= least) & (far > away * (r["radius_kpc"] if r else 0.0)))[:most]
    from scipy.spatial import cKDTree
    tree, out = cKDTree(x.T), []
    for k in who:
        # a ball four times as wide as the bound mass would fill at 200 times the critical density holds all that is asked for
        reach = 2.0 * (now["n"][k] * run.particle / (4.0 / 3.0 * math.pi * 200.0 * critical)) ** (1.0 / 3.0)
        d = np.sort(np.sqrt(((x[:, tree.query_ball_point(now["centre"][:, k], reach)] - now["centre"][:, k:k + 1]) ** 2).sum(axis=0)))
        m = run.particle * np.arange(1, len(d) + 1)
        out.append([mw.sphere(d, m, v * critical)[0] / (now["n"][k] * run.particle) for v in (200.0, ms.virial(share))])
    return [float(v) for v in np.median(out, axis=0)], len(out)


def flat(place):
    """Shortest over longest axis of sets of places around the middle, (..., 3, places), from their second moments."""
    w = np.linalg.eigvalsh(place @ np.swapaxes(place, -1, -2))
    return np.sqrt(np.maximum(w[..., 0], 0.0) / w[..., -1])
