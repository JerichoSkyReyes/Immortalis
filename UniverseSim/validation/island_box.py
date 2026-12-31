"""A small box in which light ionizes the last neutral gas, for its sizes.

uv_background describes the neutral gas between galaxies by one number, the
radius of spheres that absorb as much light. Here a box of 150 to 300 comoving
Mpc shows what that number should be, and how it changes while the gas is
ionized.

  density   a Gaussian field with the linear power spectrum of CAMB, made
            lognormal in cells of 0.8 to 3 comoving Mpc and held at its state
            at z = 6.5, so that no neutral atoms get lost between cells
  sources   the mass in halos above a limit (extended Press-Schechter in each
            cell), scaled to the photons per atom that the fitted model gives off
  clouds    the opacity of the fitted model's gas clouds in ionized cells, which
            answers to the light of each cell as Gamma^-xi like in the model
  light     straight rays along 8 directions that turn at every step. A neutral
            cell takes all light that enters it and is ionized once it has taken
            one photon for each hydrogen and helium atom. Light that it does not
            need goes on from there. Light in flight is counted through its growth.

Everything else is left out: hard photons that pass a neutral cell, gas that
moves, and light that takes time to cross the box.

history() turns runs into the island_history of uv_background: for each neutral
share of space x the radius R of equal absorption, (3 / 4R) x light = photons
taken by neutral gas, the share m of atoms in it, and the share w of the ionized
gas that lies open to the light. validation/island_size_check.py runs it.
"""
import math

import numpy as np
from scipy.fft import irfftn, rfftn
from scipy.special import erfc

DELTA_C = 1.686
RHO_CRIT = 2.77536627e11                     # h^2 solar masses per Mpc^3
C_MPC = 9.7156119e-15                        # speed of light, Mpc per s
HALO_MASS = 1e9                              # solar masses, lowest halo with sources
Z_FIELD = 6.0                                # redshift of the stored linear density
Z_DENSITY = 6.5                              # redshift at which the gas is held
Z_START = 14.0
STEP = 0.1                                   # longest step in z (2.5 times that above z = 9)
SHARE = 0.12                                 # of the neutral atoms, most to ionize in a step
SMALLEST = 0.004                             # shortest step in z
DIRECTIONS = 8
RESPONSE_MAX = 100.0                         # as uv_background
X_LEVELS = (1e-3, 2e-3, 5e-3, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)
X_REFERENCE = 0.1                            # where the radius of the islands is quoted


# -- density and sources ---------------------------------------------------------
def linear_power(p, Y, z=Z_FIELD):
    """(k in 1/Mpc, P in Mpc^3) of CAMB for a parameter set of this project."""
    import camb
    from .reionization_check import camb_params
    pars = camb_params(p, Y, tau=p.tau_reio)
    pars.set_matter_power(redshifts=[z], kmax=60.0)
    k, _, power = camb.get_results(pars).get_matter_power_spectrum(minkh=1e-4, maxkh=50.0, npoints=600)
    h = p.H0 / 100.0
    return k * h, power[0] / h ** 3


def spread(k, power, radius):
    """Standard deviation of the linear density in spheres of a radius."""
    x = k * radius
    w = np.where(x < 1e-2, 1.0 - x * x / 10.0,
                 3.0 * (np.sin(x) - x * np.cos(x)) / np.maximum(x, 1e-9) ** 3)
    y = k ** 3 * power * w * w / (2.0 * math.pi ** 2)
    return math.sqrt(float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(np.log(k)))))


def halo_radius(mass, omega_m_h2):
    """Comoving radius in Mpc of the sphere that holds a mass at mean density."""
    return (3.0 * mass / (4.0 * math.pi * omega_m_h2 * RHO_CRIT)) ** (1.0 / 3.0)


def density_field(k, power, size, cells, seed, noise_cells=None):
    """Linear density at Z_FIELD in cells of size / cells. The same seed and
    noise_cells give the same large structures for any number of cells."""
    n = noise_cells or cells
    if n < cells or n % 2 or cells % 2:
        raise ValueError("needs even numbers of cells, and noise_cells >= cells")
    f = rfftn(np.random.default_rng(seed).standard_normal((n, n, n), dtype=np.float32))
    if n > cells:                                                  # keep the long waves
        i = np.r_[0:cells // 2, n - cells // 2:n]
        f = f[np.ix_(i, i, np.arange(cells // 2 + 1))]
    kf = 2.0 * math.pi / size
    kx = np.fft.fftfreq(cells, 1.0 / cells) * kf
    kz = np.arange(cells // 2 + 1) * kf
    kk = np.sqrt(kx[:, None, None] ** 2 + kx[None, :, None] ** 2 + kz[None, None, :] ** 2)
    amp = np.exp(0.5 * np.interp(np.log(np.maximum(kk, 1e-5)), np.log(k), np.log(power)))
    amp[0, 0, 0] = 0.0
    # white noise of n^3 cells has <|f|^2> = n^3; a field on N^3 cells needs N^6 P / V
    f *= (amp * (cells / size) ** 1.5 * (cells / n) ** 1.5).astype(np.float32)
    return irfftn(f, s=(cells,) * 3).astype(np.float32)


class Matter:
    """Density and sources of the cells, both relative to their mean."""

    def __init__(self, linear, smallest_spread, z_density=Z_DENSITY):
        self.linear, self.small = linear, smallest_spread
        self.spread = float(linear.std())
        self.density = self._density(z_density)

    def _density(self, z):
        d = self.linear * ((1.0 + Z_FIELD) / (1.0 + z))            # growth, matter alone
        d = np.exp(d - d.max())
        return (d / d.mean()).astype(np.float32)

    def light(self, z):
        """Mass in halos, of cells whose density follows the growth."""
        g = (1.0 + Z_FIELD) / (1.0 + z)
        left = max((self.small ** 2 - self.spread ** 2) * g * g, 1e-6)
        light = self._density(z) * erfc((DELTA_C - np.minimum(self.linear * g, 0.95 * DELTA_C))
                                        / math.sqrt(2.0 * left))
        return (light / light.mean()).astype(np.float32)


class Uniform:
    """The same everywhere, for tests."""

    def __init__(self, cells):
        self.density = np.ones((cells,) * 3, np.float32)

    def light(self, z):
        return self.density


# -- light -----------------------------------------------------------------------
def directions(n, rng):
    """n unit vectors spread evenly over the sphere, turned at random."""
    i = np.arange(n) + 0.5
    phi, c = math.pi * (1.0 + math.sqrt(5.0)) * i, 1.0 - 2.0 * i / n
    s = np.sqrt(1.0 - c * c)
    turn, _ = np.linalg.qr(rng.standard_normal((3, 3)))
    return np.stack([np.cos(phi) * s, np.sin(phi) * s, c], axis=1) @ turn


def _shift(a, by, axis):
    i = math.floor(by)
    w = by - i
    return (1.0 - w) * np.roll(a, i, axis) + w * np.roll(a, i + 1, axis)


def shine(rays, emitted, depth, neutral, cell, entering=0.0, warm=0.25):
    """Follow light along rays through a periodic box.

    emitted is per cell volume, depth the optical depth of a cell and neutral
    marks cells that let nothing through. Returns the mean intensity in the open
    cells (light times path, so that intensity times opacity is what is taken)
    and what each neutral cell receives from outside. Each ray starts with the
    intensity `entering` a quarter of the box early."""
    mean, taken = np.zeros_like(emitted), np.zeros_like(emitted)
    n = emitted.shape[0]
    for axis in range(3):
        mine = [v for v in rays if int(np.argmax(np.abs(v))) == axis]
        if not mine:
            continue
        order = (axis,) + tuple(b for b in range(3) if b != axis)
        back = tuple(np.argsort(order))
        e, t, opaque = (np.ascontiguousarray(a.transpose(order)) for a in (emitted, depth, neutral))
        m, g = np.zeros_like(e), np.zeros_like(e)
        for v in mine:
            mu, sign = abs(v[axis]), 1 if v[axis] > 0 else -1
            s1, s2 = v[order[1]] / mu, v[order[2]] / mu
            light = np.full(e.shape[1:], entering, np.float32)
            for j in range(-int(n * warm), n):
                i = (j if sign > 0 else -j) % n
                tau = t[i] / mu
                through = np.exp(-tau)
                small = tau < 1e-3
                f = np.where(small, 1.0 - 0.5 * tau, (1.0 - through) / np.maximum(tau, 1e-6))
                here = e[i] * (cell / mu)
                if j >= 0:
                    g[i] += np.where(opaque[i], light, 0.0) * (mu / cell)
                    m[i] += np.where(opaque[i], 0.0, light * f + here * np.where(
                        small, 0.5 - tau / 6.0, (1.0 - f) / np.maximum(tau, 1e-6)))
                light = np.where(opaque[i], 0.0, light * through + here * f)
                light = _shift(_shift(light, s1, 0), s2, 1).astype(np.float32)
        mean += m.transpose(back)
        taken += g.transpose(back)
    return mean / len(rays), taken / len(rays)


def boundary_radius(neutral, cell):
    """Radius of spheres with the same surface per volume as the neutral cells."""
    edges = np.mean([np.mean(neutral != np.roll(neutral, 1, a)) for a in range(3)]) / cell
    return 1.5 * float(neutral.mean()) / edges if edges > 0.0 else 0.0


def edge_distance(neutral, cell):
    """Mean distance from a random neutral point to the edge along an axis, as
    the mean-free-path sizes of simulations are measured."""
    square = length = 0.0
    for a in range(3):
        m = np.moveaxis(neutral, a, -1).reshape(-1, neutral.shape[a])
        m = np.concatenate([m, np.zeros((len(m), 1), bool)], axis=1).ravel()
        d = np.diff(np.concatenate([[0], m.view(np.int8), [0]]))
        run = (np.where(d == -1)[0] - np.where(d == 1)[0]) * cell
        square, length = square + float((run ** 2).sum()), length + float(run.sum())
    return 0.5 * square / length if length > 0.0 else 0.0


# -- the run ---------------------------------------------------------------------
class Model:
    """What the box takes from the fitted model, by redshift: photons emitted per
    second and hydrogen atom, light (photons per atom times comoving Mpc per s),
    the clouds' opacity per comoving Mpc and by how much it answers to the light."""

    KEYS = ("H", "emitted", "light", "clouds", "answer")

    def __init__(self, rows, per_atom, xi):
        self.z = np.array([r["z"] for r in rows])
        self.values = {k: np.log([max(r[k], 1e-40) for r in rows]) for k in self.KEYS}
        self.per_atom, self.xi = per_atom, xi

    def at(self, z):
        return {k: float(np.exp(np.interp(z, self.z, v))) for k, v in self.values.items()}


def cloud_factor(answer, light, xi):
    """Clouds over those without an answer to the light, for light relative to the
    model's: (Gamma / Gamma_ref)^-xi between 1 and 100."""
    return np.clip(answer * np.maximum(light, 1e-30) ** -xi, 1.0, RESPONSE_MAX)


def run(model, matter, size, *, seed=1, step=STEP, share=SHARE, rays=DIRECTIONS,
        sources=1.0, x_last=2e-4, z_last=4.5, log=None, watch=None, edges=None):
    """March the box from Z_START until almost no neutral gas is left. Each row
    holds the state at z and the rates of the step that starts there. watch is
    called with (z, neutral share of space, neutral cells) at each step, edges
    with the row, the neutral cells, the light in the cells, the photons that
    neutral cells take from outside and those given off in them, all per second."""
    density = matter.density
    cells = density.shape[0]
    cell = size / cells
    need = density * model.per_atom                                # photons that a cell needs
    extra = np.zeros_like(need)                                    # light that it did not need
    rng = np.random.default_rng(seed + 1000)
    rows, past, clock, z, j_cell, j_mean = [], [], 0.0, Z_START, None, 0.0
    while z > z_last:
        a = model.at(z)
        dz = step * (2.5 if z > 9.0 else 1.0)
        if rows and rows[-1]["neutral"] > 0.0:
            rate = rows[-1]["neutral"] / (model.per_atom * rows[-1]["m"])
            dz = min(dz, max(share / rate * (1.0 + z) * a["H"], SMALLEST))
        mid = z - 0.5 * dz
        a = model.at(mid)
        dt = dz / ((1.0 + mid) * a["H"])
        neutral = need > 0.0
        open_share = 1.0 - float(neutral.mean())
        x = float((need / density).mean()) / model.per_atom
        m = float(need.mean()) / model.per_atom
        if watch:
            watch(z, x, neutral)
        made = sources * a["emitted"] * dt * matter.light(mid) + extra
        # light in flight: its growth takes photons, as an opacity d ln J / (c dt)
        near = [h for h in past if h[0] <= mid + 0.2]
        near = near if len(near) > 2 else past[-3:]
        trend = float(np.polyfit([h[1] for h in near], [h[2] for h in near], 1)[0]) if len(near) > 2 else 0.0
        bare = a["clouds"] / a["answer"]
        if j_cell is None:
            clouds, flight = np.full_like(need, a["clouds"]), 0.0
        else:
            grown = math.exp(min(max(trend * dt, -0.7), 0.7))
            clouds = bare * cloud_factor(a["answer"], j_cell * (grown / a["light"]), model.xi)
            flight = trend / (C_MPC * (1.0 + mid))
            if flight < 0.0:
                flight = max(flight, -0.5 * float(np.median(clouds[~neutral])))
        depth = ((clouds + flight) * cell).astype(np.float32)
        j, got = shine(directions(rays, rng), made.astype(np.float32), depth, neutral, cell, j_mean * dt)
        inside = np.where(neutral, made, 0.0)
        left = need - got - inside
        extra = np.where(neutral, np.maximum(-left, 0.0), 0.0).astype(np.float32)
        used = float((got + inside - extra)[neutral].sum()) / need.size
        row = dict(z=z, z_mid=mid, x=x, m=m, cells_neutral=1.0 - open_share,
                   made=float(made.mean()) / dt, neutral=used / dt, inside=float(inside.mean()) / dt,
                   passed_on=float(extra.mean()) / dt,
                   radius_edge=boundary_radius(neutral, cell), distance_edge=edge_distance(neutral, cell))
        if open_share > 0.0:
            lit = ~neutral
            j_mean = float(j[lit].mean()) / dt
            row.update(light=j_mean, clouds=float((j * clouds)[lit].sum()) / need.size / dt,
                       in_flight=float((j * flight)[lit].sum()) / need.size / dt)
            row["clouds_even"] = float(bare * cloud_factor(a["answer"], j_mean / a["light"], model.xi)
                                       * j_mean)                   # if all ionized gas were open
            j_cell = np.where(neutral, j_mean, j / dt).astype(np.float32)
            past.append((mid, clock + 0.5 * dt, math.log(j_mean)))
            if neutral.any():
                beside = np.zeros_like(neutral)
                for ax in range(3):
                    for s in (1, -1):
                        beside |= lit & np.roll(neutral, s, ax)
                row.update(light_beside=float(j[beside].mean()) / dt / j_mean,
                           density_neutral=float(density[neutral].mean()))
        if edges:
            edges(row, neutral, j / dt, (got + np.minimum(inside - extra, 0.0)) / dt, np.maximum(inside - extra, 0.0) / dt)
        need = np.where(neutral, np.maximum(left, 0.0), 0.0).astype(np.float32)
        rows.append(row)
        clock += dt
        z -= dz
        if log and len(rows) % 20 == 0:
            log(f"z {z:.2f}  x {x:.4f}  m {m:.4f}")
        if x < x_last or not (need > 0.0).any():
            break
    return rows


# -- what the solver needs -------------------------------------------------------
def closure(rows):
    """(x, m, radius, open share) at the middle of each step."""
    out = []
    for a, b in zip(rows, rows[1:]):
        if a.get("light", 0.0) > 0.0 and a["neutral"] > 0.0:
            x = 0.5 * (a["x"] + b["x"])
            out.append((x, 0.5 * (a["m"] + b["m"]), 0.75 * x * a["light"] / a["neutral"],
                        a["clouds"] / ((1.0 - x) * a["clouds_even"])))
    return np.array(out)


def at_level(rows, x):
    """(m, radius, open share) of one run at a neutral share of space, from the
    steps within 12% of it, or the two around it."""
    c = closure(rows)[::-1]
    ln = np.log(c[:, 0])
    near = np.abs(ln - math.log(x)) < 0.12
    if near.sum() >= 3:
        fit = [np.polyval(np.polyfit(ln[near], np.log(c[near, i]), 1), math.log(x)) for i in (1, 2, 3)]
    else:
        fit = [np.interp(math.log(x), ln, np.log(c[:, i])) for i in (1, 2, 3)]
    return tuple(math.exp(v) for v in fit)


def history(tables, levels=X_LEVELS):
    """(radius at X_REFERENCE, island_history of uv_background) for the mean of
    several runs, each given as its at_level() at every level: m and the open
    share averaged, the radius through 1 / R, which is what adds up."""
    table = []
    for x, v in zip(levels, np.swapaxes(np.array(tables, dtype=float), 0, 1)):
        table.append((x, 1.0 / float(np.mean(1.0 / v[:, 1])), float(v[:, 0].mean()),
                      min(float(v[:, 2].mean()), 1.0)))
    r0 = math.exp(np.interp(math.log(X_REFERENCE), np.log([t[0] for t in table]),
                            np.log([t[1] for t in table])))
    out = [(x, r / r0, m, w) for x, r, m, w in table]
    return r0, tuple(out) + ((1.0, out[-1][1], 1.0, out[-1][3]),)


def when(rows, level):
    """Redshift at which the neutral share of space falls to a level."""
    x = np.array([r["x"] for r in rows])
    z = np.array([r["z"] for r in rows])
    if x[-1] > level:
        return None
    return float(np.interp(-math.log(level), -np.log(np.maximum(x, 1e-12)), z))
