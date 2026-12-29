"""A box of quasar bubbles in which helium loses its last electron.

uv_background counts the photons that He II takes. It needs to know how far the
light of quasars goes inside their He III bubbles before it meets He II, since
the gas clouds on the way take their share first. Here a box of 400 comoving
Mpc shows that, and what spectra of the helium forest see of the light.

  density   as island_box: a Gaussian field with the linear power spectrum of
            CAMB, made lognormal in cells of 3 comoving Mpc
  quasars   drawn from the luminosity function of Kulkarni, Worseck & Hennawi
            2019 (arXiv:1807.09774), brighter than M_1450 = -21, more often where
            the gas is dense. Each shines evenly in all directions for a fixed
            time. Together they give off the photons of the fitted model
  light     packets of photons below 150 eV that go straight until He II takes
            them, one photon for each ion. In the bubbles the clouds of the
            fitted model weaken them on the way
  outside   photons above 150 eV ionize the He II there evenly, as in the model
  looks     from time to time the light of all quasars at points in the box. Near
            a quasar it is stronger than on average, and clouds there hold less
            He II. The share g of the mean opacity that the light meets follows
            from Gamma^-CLOUDS, the answer of the model's own clouds

Light that takes time to cross the box, gas that moves and He III that
recombines between two quasars are left out.

paths() turns runs into the helium_paths of uv_background: for each share v of
space outside the bubbles the path l = light x path / photons that He II takes,
and g. uneven() gives the light that a typical spectrum of the helium forest
sees over the mean light in the bubbles. validation/helium_end_check.py runs it.

helium_spectra_check.py runs it with quasars that together give off exactly the photons
of the model (level), among them those that helium gives off again when it recombines
(model_rows with again), and hands every step to helium_spectra.Lines (follow).
"""
import math

import numpy as np

from immortalis import uv_background as uv
from . import island_box as ib

MYR = 3.15576e13                             # s
Z_START = 7.0
Z_DENSITY = 3.3                              # redshift at which the gas is held
BRIGHT, FAINT = -30.0, -21.0                 # M_1450 of the quasars
LIFETIME = 50.0                              # Myr, as Davies, Furlanetto & Dixon 2017 and Worseck et al. 2019
BIAS = 4.0                                   # of the quasars: a place counts exp(BIAS x linear density)
CLOUDS = 0.6                                 # opacity of the clouds as Gamma^-CLOUDS
STEPS = 6                                    # time steps per lifetime
PACKET = 0.5                                 # photons per packet, in helium atoms of a mean cell
STRIDE = 0.8                                 # cells between two looks at a packet
LEVELS = (1e-3, 3e-3, 0.01, 0.03, 0.07, 0.15, 0.3, 0.45, 0.6, 0.75, 0.88)     # v of the paths, and 1
LOOKS = (0.985, 0.95, 0.88, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.12, 0.06, 0.03, 0.01, 2e-3)
AFTER = (0.05, 0.12, 0.2, 0.3)               # and at these steps in z after the last He II
POINTS = 1200                                # points of a look
STRETCH = 0.04                               # in z, over which Worseck et al. 2019 average spectra
DEPTHS = (1.5, 2.5, 5.0)                     # effective optical depths of a stretch in even light, and how
DEPTH_SLOPE = 0.55                           # they fall with it, Gamma^-DEPTH_SLOPE (helium_end_check.depth)

# Kulkarni, Worseck & Hennawi 2019, Table 3, model 3: Chebyshev series in 1 + z for
# log10 phi*, M*, and the slopes at the bright and faint end.
LF = ((-6.942, 0.629, -0.086), (-15.038, -7.046, 0.772, -0.030), (-2.888, -0.383), (-1.602, -0.082))


def luminosity_function(M, z):
    """Quasars per comoving Mpc^3 and magnitude."""
    phi, bright, a, b = (np.polynomial.chebyshev.chebval(1.0 + z, c) for c in LF)
    return 10.0 ** phi / (10.0 ** (0.4 * (a + 1.0) * (M - bright)) + 10.0 ** (0.4 * (b + 1.0) * (M - bright)))


class Quasars:
    """Numbers and light (relative to M_1450 = -25) of the luminosity function."""

    def __init__(self, faint=FAINT):
        self.M = np.linspace(BRIGHT, faint, 721)
        self.light = 10.0 ** (-0.4 * (self.M + 25.0))
        self.d = self.M[1] - self.M[0]

    def at(self, z):
        """(number, light) per comoving Mpc^3."""
        n = luminosity_function(self.M, z)
        return float(n.sum() * self.d), float((n * self.light).sum() * self.d)

    def draw(self, z, n, rng):
        c = np.cumsum(luminosity_function(self.M, z))
        return np.interp(rng.random(n), c / c[-1], self.light)


class Model:
    """What the box takes from the fitted model, by redshift: photons between
    54.4 eV and the split per second and helium atom from quasars, the opacity of the
    clouds in the bubbles per comoving Mpc, the He II share outside, and H."""

    KEYS = ("H", "made", "clouds", "he2")

    def __init__(self, rows):
        rows = sorted(rows, key=lambda r: r["z"])
        self.z = np.array([r["z"] for r in rows])
        self.values = {k: np.log([max(r[k], 1e-40) for r in rows]) for k in self.KEYS}

    def at(self, z):
        return {k: float(np.exp(np.interp(z, self.z, v))) for k, v in self.values.items()}


def model_rows(u, again=False):
    """The rows of Model from a solved background with count_helium. again: made holds all
    photons that the bubbles take in the model. That adds the light that clouds in the bubbles
    give off when He III in them catches an electron, and leaves out what redshift
    takes below 54.4 eV."""
    out = []
    for k in range(u.k_min, u.K):
        z = u.z[k]
        if z > Z_START + 0.5:
            break
        H = u.bg.H(1.0 / (1.0 + z))
        made = sum(s * w for s, w in list(zip(u._source(z, H), u.w["HI"]))[u.j_he2:u.j_split])
        out.append(dict(z=z, H=H, made=(u.light_nodes[k]["taken"] if again else
                                        4.0 * math.pi / uv._H_ERG * H / uv._C_CM / u.n_He0 * made),
                        clouds=u.light_nodes[k]["clouds"], he2=u.he2_nodes[k]))
    return out


def fly(where, way, photons, need, clouds, stride, cell, rng):
    """Send packets out from where [cells] along way until He II or the clouds have
    taken them. need holds the He II of each cell and is used up. Returns light
    times path [comoving Mpc] and the photons that He II and clouds take."""
    n = round(need.size ** (1.0 / 3.0))
    left, path, taken, lost = need.ravel(), 0.0, 0.0, 0.0
    way = (way * stride).astype(np.float32)
    fades = math.exp(-clouds * stride * cell)
    weight = (1.0 - fades) / clouds if clouds > 0.0 else stride * cell
    faint = 0.1 * photons.astype(np.float32)
    photons = photons.astype(np.float32)
    where = (where + way * rng.random((len(photons), 1), np.float32)).astype(np.float32)
    while len(photons):
        total = float(photons.sum())
        path += total * weight
        lost += total * (1.0 - fades)
        photons = photons * np.float32(fades)
        where += np.float32(n) * ((where < 0.0).astype(np.float32) - (where >= n))
        i = np.minimum(where.astype(np.int32), n - 1)
        i = (i[:, 0] * n + i[:, 1]) * n + i[:, 2]
        meets = np.flatnonzero(left[i] > 0.0)
        if len(meets):
            j, come = i[meets], photons[meets]
            if len(meets) > 20000:                                       # all that comes to the cell of each packet
                all_come = np.bincount(j, come, minlength=left.size)[j]
            else:
                _, k = np.unique(j, return_inverse=True)
                all_come = np.bincount(k, come)[k]
            has = left[j]
            left[j] = np.maximum(has - all_come, 0.0)
            used = come * np.minimum(1.0, has / all_come)
            taken += float(used.sum())
            photons[meets] -= used.astype(np.float32)
        weak = np.flatnonzero(photons < faint)                           # one in four goes on, with four times the light
        if len(weak):
            keep = rng.random(len(weak)) < 0.25
            photons[weak] *= np.where(keep, 4.0, 0.0).astype(np.float32)
            faint[weak] *= np.float32(0.25)                               # it has to fade as much again
            stay = photons > 0.0
            where, way, photons, faint = where[stay], way[stay], photons[stay], faint[stay]
        where += way
    return path, taken, lost


def flux(points, where, photons, dark, clouds, cell, along=20):
    """Light at points [cells]: the sum over quasars of N e^(-clouds d) / 4 pi d^2, photons
    per comoving Mpc^2, of those that no He II hides."""
    n, out = dark.shape[0], np.zeros(len(points))
    s = (np.arange(along) + 0.5) / along
    for a in range(0, len(points), 200):
        p = points[a:a + 200]
        d = where[None] - p[:, None]
        d -= n * np.round(d / n)
        r = np.sqrt((d ** 2).sum(axis=-1)) * cell
        f = photons * np.exp(-clouds * r) / (4.0 * math.pi * np.maximum(r, 0.5 * cell) ** 2)
        i, j = np.nonzero(f > 1e-3 * f.max(axis=1, keepdims=True))
        q = np.floor(p[i][:, None] + d[i, j][:, None] * s[None, :, None]).astype(int) % n
        f = np.where(dark[q[..., 0], q[..., 1], q[..., 2]].any(axis=1), 0.0, f[i, j])
        out[a:a + 200] = np.bincount(i, f, minlength=len(p))
    return out


def look(where, photons, dark, clouds, cell, stretch, rng, points=POINTS):
    """What the light of the moment looks like. Returns g, and the light over its mean in the
    bubbles at points along random lines, one row for each stretch [comoving Mpc]."""
    n = dark.shape[0]
    fly_to, w = [], []                                                    # places that light passes, by its strength there
    m = 400
    i = rng.choice(len(where), m, p=photons / photons.sum())
    way = rng.standard_normal((m, 3))
    way /= np.sqrt((way ** 2).sum(axis=1))[:, None]
    for t in np.arange(0.35, 5.0 / clouds / cell, 0.7):
        p = where[i] + way * t
        q = np.floor(p).astype(int) % n
        ok = ~dark[q[:, 0], q[:, 1], q[:, 2]]
        i, way = i[ok], way[ok]
        fly_to.append(p[ok])
        w.append(np.full(len(i), math.exp(-clouds * t * cell)))
        if not len(i):
            break
    fly_to, w, steps = np.concatenate(fly_to), np.concatenate(w), 10
    if not len(w):                                                        # no quasar has lit its surroundings yet
        return 1.0, np.zeros((points // steps, steps))
    met = flux(fly_to[rng.choice(len(fly_to), points // 2, p=w / w.sum())], where, photons, dark, clouds, cell)
    lines = rng.random((points // steps, 3)) * n
    way = rng.standard_normal((len(lines), 3))
    way /= np.sqrt((way ** 2).sum(axis=1))[:, None]
    p = (lines[:, None] + way[:, None] * (np.arange(steps)[None, :, None] + 0.5) * stretch / steps / cell).reshape(-1, 3)
    q = np.floor(p).astype(int) % n
    lit = ~dark[q[:, 0], q[:, 1], q[:, 2]]
    seen = np.zeros(len(p))
    seen[lit] = flux(p[lit], where, photons, dark, clouds, cell)
    mean = float(seen.sum() / max(lit.sum(), 1))
    if mean <= 0.0:
        return 1.0, np.zeros((len(lines), steps))
    g = float(np.mean(np.minimum(np.maximum(met / mean, 1e-9) ** -CLOUDS, 5.0)))
    return min(g, 1.0), (seen / mean).reshape(-1, steps)


def run(model, matter, size, *, seed=1, lifetime=LIFETIME, bias=BIAS, faint=FAINT, packet=PACKET,
        steps=STEPS, stride=STRIDE, z_last=2.0, v_last=5e-4, brightness=1.0, g=None, looks=LOOKS, watch=None,
        follow=None, until=math.inf, level=False):
    """March the box from Z_START until almost no He II is left, and through the looks
    AFTER that, at least to the redshift until. brightness > 1 gives each quasar more light and
    lowers their number. g holds the clouds' share, otherwise the looks find it. Each row holds
    the state at z and what the light did in the step that starts there.

    level: the quasars of each step together give off exactly the photons of the model, and
    a seed has the same quasars whatever their light does. Without it the light
    of a box is a matter of chance, since a few bright quasars give most of it (24% at
    z = 4 and 11% at z = 3 from box to box).

    follow gets the end of each step: z, its time dt [s], places and photons of the quasars,
    the He II shares of the cells, and what weakens the light [1/comoving Mpc]:
    clouds, and He II on average."""
    density = matter.density.astype(float)
    n = density.shape[0]
    cell, rng = size / n, np.random.default_rng(seed + 5000)
    dice = np.random.default_rng(seed + 9000) if level else rng                    # for the packets and looks
    need, quasars, thin = density.copy(), Quasars(faint), 1.0 / density
    place = np.exp(bias * matter.linear.astype(float) * (1.0 + ib.Z_FIELD) / (1.0 + Z_DENSITY))
    place = np.cumsum(place.ravel())
    place /= place[-1]
    where, light, age = np.zeros((0, 3)), np.zeros(0), np.zeros(0)
    rows, seen, z, he2, dt = [], [], Z_START, 1.0, lifetime * MYR / steps
    to_look, after, share, first, end = list(looks), list(AFTER), 0.35 if g is None else g, True, None
    owed = 0.0                                                                     # photons that no quasar has given off yet
    while z > z_last:
        a = model.at(z)
        dz = dt * (1.0 + z) * a["H"]
        a = model.at(z - 0.5 * dz)
        if end is None:
            need *= a["he2"] / he2
            he2 = a["he2"]
            v, m = float((need * thin).mean()) / he2, float(need.mean()) / he2
            if v < v_last:
                end, v, m = z, 0.0, 0.0
                need[:] = 0.0
        if watch:
            watch(z, v, need * thin / he2)
        number, all_light = quasars.at(z - 0.5 * dz)
        # new quasars; those of the first step have shone for a random part of their time
        k = rng.poisson(number / brightness * size ** 3 * (1.0 if first else 1.0 / steps))
        spots = np.stack(np.unravel_index(np.searchsorted(place, rng.random(k)), density.shape), axis=1)
        where = np.concatenate([where, spots + rng.random((k, 3))])
        light = np.concatenate([light, quasars.draw(z - 0.5 * dz, k, rng) * brightness])
        age = np.concatenate([age, rng.integers(0, steps, k) if first else np.zeros(k)])
        first = False
        photons = light * a["made"] * dt * n ** 3 / (all_light * size ** 3)       # in atoms of a mean cell
        if level:
            owed += a["made"] * dt * n ** 3
            photons, owed = (light * owed / light.sum(), 0.0) if len(light) else (photons, owed)
        due = (to_look and v < to_look[0]) if end is None else (after and z < end - after[0])
        if due and len(light) > 1:
            (to_look if end is None else after).pop(0)
            now, j = look(where, photons, need * thin / he2 > 0.5, a["clouds"] * share, cell,
                          STRETCH * ib.C_MPC / a["H"], dice)
            seen.append(dict(z=z, v=v, clouds=a["clouds"], g=now, light=j))
            share = now if g is None else share
        row = dict(z=z, v=v, m=m, quasars=len(light), made=float(photons.sum()) / n ** 3)
        if end is None:
            c = np.maximum(np.round(photons / packet), 12).astype(int)
            way = dice.standard_normal((int(c.sum()), 3))
            way /= np.sqrt((way ** 2).sum(axis=1))[:, None]
            path, taken, lost = fly(np.repeat(where, c, axis=0), way, np.repeat(photons / c, c), need,
                                    a["clouds"] * share, stride, cell, dice)
            row.update(path=path / n ** 3, taken=taken / n ** 3, clouds=lost / n ** 3, g=share)
        rows.append(row)
        if follow:
            follow(z - dz, dt, where, photons, need * thin / he2, a["clouds"] * share,
                   row["taken"] / row["path"] if row.get("path") else 0.0)
        if end is not None and not after and z - dz < until:
            break
        age = age + 1
        on = age < steps
        where, light, age = where[on], light[on], age[on]
        z -= dz
    return dict(rows=rows, looks=seen, end=end)


def path_at(rows, v):
    """Comoving Mpc at a share v outside the bubbles: light x path over the photons taken,
    in the steps within a factor 1.3 of v (or 0.05)."""
    rows = [r for r in rows if r.get("taken", 0.0) > 0.0]
    a, p, t = (np.array([r[k] for r in rows]) for k in ("v", "path", "taken"))
    near = (np.abs(np.log(a / v)) < 0.26) & (np.abs(a - v) < 0.05)
    if near.sum() < 2:
        near = np.argsort(np.abs(np.log(a / v)))[:2]
    return float(p[near].sum() / t[near].sum())


def when(rows, v):
    """Redshift at which the share of space outside the bubbles falls to v."""
    a, z = np.array([r["v"] for r in rows]), np.array([r["z"] for r in rows])
    return None if a[-1] > v else float(np.interp(-math.log(v), -np.log(np.maximum(a, 1e-12)), z))


def seen(light):
    """The even light that would let as much through as each stretch of look() does, for
    each of DEPTHS. Dark points let nothing through."""
    j = np.maximum(light, 1e-9) ** -DEPTH_SLOPE
    return [np.maximum(-np.log(np.maximum(np.exp(-t * j).mean(axis=1), 1e-300)) / t, 1e-9) ** (-1.0 / DEPTH_SLOPE)
            for t in DEPTHS]


def record(out):
    """What is kept of a run: when, the paths at LEVELS and at first, and of each look v,
    g and the 16th, 50th and 84th percentile of seen(), or -(z since the end) for v."""
    rows = [r for r in out["rows"] if "path" in r]
    early = [r for r in rows if r["v"] > 0.97]
    return dict(end=out["end"], when={f"{v:g}": when(out["rows"], v) for v in (0.9, 0.5, 0.1, 0.01)},
                path=[path_at(rows, v) for v in LEVELS] + [sum(r["path"] for r in early) / sum(r["taken"] for r in early)],
                by_mass=[float(np.interp(-math.log(v), [-math.log(r["v"]) for r in rows], [r["m"] / r["v"] for r in rows]))
                         for v in LEVELS],
                looks=[dict(v=q["v"] if q["v"] > 0.0 else q["z"] - out["end"], z=q["z"], g=q["g"],
                            seen=[np.quantile(t, (0.16, 0.5, 0.84)).tolist() for t in seen(q["light"])])
                       for q in out["looks"]])


def shares(records):
    """(a, b, c) of g = a - b v^c, through the looks of all runs before the end."""
    v, g = np.array([(q["v"], q["g"]) for r in records for q in r["looks"] if q["v"] > 0.0]).T
    best = None
    for c in np.arange(0.2, 2.01, 0.05):
        A = np.stack([np.ones_like(v), -v ** c], axis=1)
        x, *_ = np.linalg.lstsq(A, g, rcond=None)
        r = float(((A @ x - g) ** 2).sum())
        if best is None or r < best[0]:
            best = (r, float(x[0]), float(x[1]), float(c))
    return best[1:]


def paths(records, even=False, mass=False):
    """helium_paths of uv_background from the records of runs: the geometric mean
    of their paths, and g from shares(), or 1 if even. mass: by the share of helium outside the
    bubbles, which is what photons count, and not by the share of space."""
    a, b, c = (1.0, 0.0, 1.0) if even else shares(records)
    ell = np.exp(np.mean([np.log(r["path"]) for r in records], axis=0))
    heavy = np.mean([r["by_mass"] for r in records], axis=0) if mass else np.ones(len(LEVELS))
    return tuple((v * float(m), float(l), a - b * v ** c) for v, m, l in zip(LEVELS + (1.0,), [*heavy, 1.0], ell))


def uneven(records):
    """Rows (v, median of seen() for each of DEPTHS), averaged over runs, for falling v and
    then for -(z since the end)."""
    n = min(len(r["looks"]) for r in records)
    return [[float(np.mean([r["looks"][i]["v"] for r in records]))]
            + [float(np.mean([r["looks"][i]["seen"][k][1] for r in records])) for k in range(len(DEPTHS))]
            for i in range(n)]
