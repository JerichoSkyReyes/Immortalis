"""Mock spectra of the helium forest through the box of quasar bubbles.

helium_box knows where its helium still has an electron. This module draws the absorption
that Hubble would see there, so that a model can be laid beside the measured depths
(helium_depths) without turning either into a share of helium first.

  lines     straight lines through the box, 4 comoving Mpc from point to point. helium_box.run
            hands over its quasars at every step, and Lines follows the rate G at which
            their light ionizes He II at each point
  helium    a point outside the bubbles is dark. The edge of a bubble is not sharp: He II that has
            met x = int G dt since the edge passed is down to a share 1 / (1 + e^x), as in a slab
            under steady light. Beside it recombination makes new He II,
            n_e alpha Y with dY/dt = 1 - G Y. Y is the same at every density: 1 / G in
            balance, and the time since the last quasar went out in the dark
  gas       matter along each line with the linear power spectrum of CAMB, smoothed as gas is
            below 1 / SMOOTH. The box gives the long waves. The spread of densities is that of
            Miralda-Escude et al. 2000, the temperature follows the density
  spectra   each step of gas absorbs at the speed that it has, over the width of its
            thermal motion. A stretch of 0.04 in z gives one mean transmission

In linear theory gas leaves empty regions too fast. MOTION weakens its speeds so that the depths
of gas in even light are those of the simulation of Worseck et al. 2019 (EVEN_LIGHT).
Damped wings, the width of the spectrograph's lines and clouds that hide all light are left out.

validation/helium_spectra_check.py runs it.
"""
import math

import numpy as np
from scipy.special import expit, ndtr

from immortalis import uv_background as uv
from . import helium_box as hb
from . import helium_depths as hd
from . import island_box as ib
from .helium_forest import SIGMA, _recombination
from .rate_temperature_check import density_distribution

MPC = 3.0856775814913673e24                  # cm
PIXEL = 0.025                                # comoving Mpc
LENGTH, SPACING, LINES = 200.0, 4.0, 100     # comoving Mpc, and lines in each box
SMOOTH = 12.0                                # 1 / comoving Mpc
MOTION = 0.45                                # of the speeds in linear theory
WIDTHS = 12                                  # of the lines, in Gas.through
HELIUM_4 = 4.002602
# Worseck et al. 2019, Fig. 3 (blue lines): median depth of a stretch in their simulation for an
# even rate of 4e-15 / s. Their gas has the recombination of 10,500 K and slope 1.55 (helium_forest.zero)
EVEN_LIGHT = dict(rate=4e-15, gas=(10500.0, 1.55),
                  depth=((2.60, 1.592), (2.80, 1.906), (2.88, 2.044), (3.16, 2.590), (3.44, 3.196), (3.60, 3.642)))


def shine(points, where, photons, dark, clouds, cell, along=20, least=3e-3, block=400):
    """helium_box.flux four times faster, for many points: in single precision, and without the
    quasars below `least` of the brightest at each point (1 to 4% of the light)."""
    n, hidden, out = dark.shape[0], dark.ravel(), np.zeros(len(points))
    s = ((np.arange(along) + 0.5) / along).astype(np.float32)
    where, photons, half = where.astype(np.float32), photons.astype(np.float32), np.float32(0.5 * n)
    for a in range(0, len(points), block):
        p, ways, r = points[a:a + block].astype(np.float32), [], 0.0
        for c in range(3):
            d = where[None, :, c] - p[:, None, c]
            d -= np.float32(n) * ((d > half).astype(np.float32) - (d < -half))
            ways.append(d)
            r = r + d * d
        r = np.sqrt(r) * np.float32(cell)
        f = photons * np.exp(-np.float32(clouds) * r) / (4.0 * math.pi * np.maximum(r, np.float32(0.5 * cell)) ** 2)
        i, j = np.nonzero(f > least * f.max(axis=1, keepdims=True))
        at = np.zeros((len(i), along), np.int32)
        for c in range(3):
            at = at * n + np.floor(p[i, c][:, None] + ways[c][i, j][:, None] * s).astype(np.int32) % n
        out[a:a + block] = np.bincount(i, np.where(hidden[at].any(axis=1), 0.0, f[i, j]), minlength=len(p))
    return out


class Lines:
    """Straight lines through a box, to be given to helium_box.run as `follow`. They keep the
    light at each point after each step. need is today's helium per cm^3 in the box's cells,
    sigma(z) the cross-section [cm^2] that turns photons into the rate of the model (see
    sky) and he2(z) the share outside the bubbles that still has an electron."""

    def __init__(self, size, need, sigma, he2, *, lines=LINES, length=LENGTH, spacing=SPACING, seed=1):
        rng, n = np.random.default_rng(seed + 9000), need.shape[0]
        self.size, self.cell, self.sigma, self.he2, self.spacing = size, size / n, sigma, he2, spacing
        self.per_mpc2 = float(need.mean()) * (self.cell * MPC) ** 3 / MPC ** 2      # photons per comoving cm^2 for one atom per Mpc^2
        s = (np.arange(round(length / spacing)) + 0.5) * spacing
        way = rng.standard_normal((lines, 3))
        way /= np.sqrt((way ** 2).sum(axis=1))[:, None]
        start = rng.random((lines, 1, 3)) * n
        self.points = ((start + way[:, None] * (s / self.cell)[:, None]) % n).reshape(-1, 3)
        self.cells = tuple(np.minimum(self.points.astype(int), n - 1).T)
        self.shape, self.steps = (lines, len(s)), []
        # photons per cm^2 that a cell takes from one side, and how deep in its cell each point lies.
        # A cube shows 3/2 of a face on average
        self.deep = need[self.cells] * self.cell * MPC / 1.5
        self.inside = rng.random(len(self.points))
        self.first, self.since = np.full(len(self.points), -1), np.zeros(len(self.points))      # step in which the light arrives
        # how far it is from the middle of the box to its walls, in many directions
        far = np.random.default_rng(1).standard_normal((4000, 3))
        self.wall = 0.5 * size * np.sqrt((far ** 2).sum(axis=1)) / np.abs(far).max(axis=1)

    def __call__(self, z, dt, where, photons, share, clouds, edge=0.0):
        """Light at the points: from the nearest image of each quasar, and evenly from all
        that is farther away, of which clouds and He II leave little."""
        dark, here = share > 0.5, share[self.cells]
        lit = here <= 0.5
        G = np.zeros(len(self.points), np.float32)
        if len(where) and lit.any():
            beyond = float(photons.sum()) / self.size ** 3 / clouds * float(np.exp(-(clouds + edge) * self.wall).mean())
            G[lit] = (shine(self.points[lit], where, photons, dark, clouds, self.cell) + beyond) * (
                self.per_mpc2 * (1.0 + z) ** 2 * self.sigma(z) / dt)
        new = lit & (self.first < 0)
        self.first[new] = len(self.steps)
        # where the edge stands at the end of this step. Half of the step's light came after it left the cell
        self.since[new] = ((1.0 - here - self.inside) * self.deep * (1.0 + z) ** 2 * self.sigma(z) * self.he2(z)
                           + np.where(here > 0.0, 0.0, 0.5 * dt * G))[new]
        self.steps.append((z, dt, G))

    def at(self, zs, light=1.0):
        """{z: (G, Y, x)} by line and point after the step that passes z. Y and x are NaN where
        He II still waits for its first light. light multiplies all rates."""
        keep, out = sorted(zs, reverse=True), {}
        Y, x = np.full(len(self.points), np.nan), np.full(len(self.points), np.nan)
        for i, (z, dt, G) in enumerate(self.steps):
            new, G = self.first == i, light * G.astype(float)
            Y, x = later(Y, G, dt), x + G * dt
            Y[new], x[new] = 0.0, self.since[new]
            while keep and z <= keep[0] + 1e-9:
                out[keep.pop(0)] = tuple(a.reshape(self.shape) for a in (G, Y, x))
        return out


def later(Y, G, dt):
    """Y after a time dt [s] in a steady rate G."""
    x = G * dt
    return Y * np.exp(-x) + dt * np.where(x > 1e-6, -np.expm1(-x) / np.maximum(x, 1e-30), 1.0)


def sky(u, own, zs):
    """What the spectra need from a solved model (uv_background) with its gas: at each z H [1/s],
    the rate of He II in the bubbles [1/s], the cross-section [cm^2] that makes it of the photons
    below the split, the space outside the bubbles, the He II share there, and the gas in
    the bubbles. The quasars of the box are to give off all of these photons (helium_box.model_rows
    with again)."""
    gas, out, rows = own.at(zs, bubbles=True), [], []
    jm, js = u.j_he2, u.j_split
    for k in range(u.k_min, u.K):
        if zs[0] - 0.2 < u.z[k] < zs[-1] + 0.2:
            photons = 4.0 * math.pi / uv._H_ERG * sum(a * b for a, b in zip(u.J[k][jm:js], u.w["HI"][jm:js]))
            rows.append((u.z[k], u.rates(u.z[k])["Gamma_HeII"] / photons))
    for z in zs:
        out.append(dict(z=z, H=u.bg.H(1.0 / (1.0 + z)), rate=u.rates(z)["Gamma_HeII"], sigma=float(np.interp(z, *zip(*rows))),
                        outside=own.outside(z), he2=u.he2_outside(z), T0=gas[z][0], gamma=gas[z][1]))
    return out


# -- gas -----------------------------------------------------------------------------------
def _beyond(k, f):
    """Integral of f dk from each k to the last."""
    y = f * k
    s = 0.5 * (y[1:] + y[:-1]) * np.diff(np.log(k))
    return np.concatenate([np.cumsum(s[::-1])[::-1], [0.0]])


class Gas:
    """Gas along lines for the stretches at redshifts zs, one after the other, in the middle of
    lines of `length`. power is the linear power [comoving Mpc^3] at Z_FIELD, big the linear density of the box
    at the points of the lines (None: all waves are drawn), n_H the hydrogen per cm^3 today, H(z) in 1/s."""

    def __init__(self, k, power, zs, H, n_H, helium, rng, *, big=None, cell=None, lines=LINES, length=LENGTH,
                 smooth=SMOOTH, motion=MOTION, pixel=PIXEL):
        z = self.z = float(np.mean(zs))
        growth, self.H, self.helium, self.pixel = (1.0 + ib.Z_FIELD) / (1.0 + z), H, helium, pixel
        n = self.n = round(length / pixel)
        lines = lines if big is None else len(big)
        # the box holds waves up to a cube in k, here a sphere of the same volume
        cut = k[0] if big is None else 2.0 * math.pi / cell * (3.0 / (4.0 * math.pi)) ** (1.0 / 3.0)
        kk = np.geomspace(cut, k[-1], 3000)
        P = growth ** 2 * np.exp(np.interp(np.log(kk), np.log(k), np.log(power)) - 2.0 * (kk / smooth) ** 2)
        q = 2.0 * math.pi * np.fft.rfftfreq(n, pixel)
        # power along a line, and the part of it that goes with the speeds (Bi & Davidsen 1997)
        a, b, c = (np.interp(np.maximum(q, cut), kk, _beyond(kk, f)) / (2.0 * math.pi) for f in (kk * P, P / kk, P / kk ** 3))
        ratio = c / np.maximum(b, 1e-300)
        moving = b / np.maximum(ratio, 1e-300)
        w, still = (np.fft.rfft(rng.standard_normal((lines, n)), axis=1) for _ in range(2))
        w *= np.sqrt(moving / pixel)
        self.to_speed = H(z) / (1.0 + z) * MPC * 1e-5                      # km/s per comoving Mpc
        d = np.fft.irfft(w + still * np.sqrt(np.maximum(a - moving, 0.0) / pixel), n, axis=1)
        v = np.fft.irfft(1j * q * ratio * w, n, axis=1) * self.to_speed
        spread = float(a[0] + 2.0 * a[1:].sum()) / (n * pixel)
        if big is not None:
            at = (np.arange(big.shape[1]) + 0.5) * length / big.shape[1]
            big = growth * np.stack([np.interp((np.arange(n) + 0.5) * pixel, at, r) for r in big])
            d += big
            v -= np.cumsum(big - big.mean(axis=1, keepdims=True), axis=1) * pixel * self.to_speed / 3.0
            spread += float(big.var())
        D, weight, _, _ = density_distribution(z, 4001)
        below = np.cumsum(weight) - 0.5 * weight
        self.D = np.exp(np.interp(ndtr(d / math.sqrt(spread)), below, np.log(D)))
        self.v = motion * (v - v.mean(axis=1, keepdims=True))
        # the stretches
        steps = [round(hd.STEP * ib.C_MPC / H(zi) / pixel) for zi in zs]
        if sum(steps) > n:
            raise ValueError("the stretches are longer than the lines")
        first = (n - sum(steps)) // 2
        self.edges = first + np.concatenate([[0], np.cumsum(steps)])
        self.stretch = np.clip(np.searchsorted(self.edges, np.arange(n), "right") - 1, 0, len(zs) - 1)
        self.zs = np.array(zs)[self.stretch]
        self.n_H, self.Hs = n_H * (1.0 + self.zs) ** 3, np.array([H(zi) for zi in zs])[self.stretch]

    def temperature(self, gas):
        T0, gamma = gas
        return np.clip(T0 * self.D ** (gamma - 1.0), 1e3, 2e5)

    def recombination(self, T):
        """n_e alpha [1/s] where helium has lost both electrons."""
        return self.n_H * (1.0 + 2.0 * self.helium) * self.D * _recombination(np.log(T))

    def through(self, share, T):
        """Mean transmission of each stretch of each line when a share of the helium is He II.
        Each pixel absorbs as a Gaussian of the width b around its speed. The widths are
        spread over WIDTHS values, so that Fourier transforms can add the lines up."""
        width = self.to_speed * self.pixel                                 # km/s per pixel
        b = 0.5 * np.log(2.0 * 1.380649e-16 / (HELIUM_4 * 1.66053907e-24) * 1e-10 * T) - math.log(width)      # ln of pixels
        strength = SIGMA / self.Hs * self.n_H * self.helium * self.D * share
        place = (np.arange(self.n) + self.v / width) % self.n
        i = np.floor(place).astype(np.int64)
        off, line = place - i, np.arange(len(place))[:, None] * self.n
        here, after = (i % self.n + line).ravel(), ((i + 1) % self.n + line).ravel()
        low, high = float(b.min()), float(b.max()) + 1e-9
        step = (high - low) / (WIDTHS - 1)
        k = np.minimum(((b - low) / step).astype(np.int64), WIDTHS - 2)
        more = (b - low) / step - k
        q = 2.0 * math.pi * np.fft.rfftfreq(self.n)
        total = 0.0
        for j in range(WIDTHS):
            s = np.where(k == j, 1.0 - more, np.where(k == j - 1, more, 0.0)) * strength
            put = np.bincount(here, (s * (1.0 - off)).ravel(), place.size) + np.bincount(after, (s * off).ravel(), place.size)
            total = total + np.fft.rfft(put.reshape(place.shape), axis=1) * np.exp(-0.25 * (q * math.exp(low + j * step)) ** 2)
        total /= np.maximum(np.sinc(q / (2.0 * math.pi)), 0.5) ** 2        # what sharing a pixel's gas between two has blurred
        seen = np.exp(-np.maximum(np.fft.irfft(total, self.n, axis=1), 0.0))
        return np.stack([seen[:, a:e].mean(axis=1) for a, e in zip(self.edges[:-1], self.edges[1:])], axis=1)

    def inside(self, f):
        """Mean of f over the stretches."""
        return float(np.asarray(f)[:, self.edges[0]:self.edges[-1]].mean())


def balance(rate, recombination):
    """Share of He II where light at a rate and recombination hold each other."""
    return np.where(rate > 0.0, recombination / (recombination + np.maximum(rate, 1e-30)), 1.0)


# -- spectra of a box -----------------------------------------------------------------------
COLD, WARM_RATE = (6000.0, 1.6), 10.0 ** -14.6      # Gaikwad et al. 2025: gas that sees less light than this [1/s]


def study_share(G, gas, own, H):
    """Share of He II and temperature as Gaikwad et al. 2025 read them from the light: gas
    in balance, cold where the light is weak, and all He II where one ion would wait
    longer than the Hubble time for its photon."""
    T = np.where(G > WARM_RATE, gas.temperature(own), gas.temperature(COLD))
    share = np.minimum(gas.recombination(T) / np.maximum(G, 1e-30), 1.0)
    return np.where(G > H, share, 1.0), T


def draw(lines, linear, power, sky_rows, n_H, helium, readings, rng, bins=hd.BINS, rows=None, repeat=1, **settings):
    """Mock spectra of the stretches at which hd.slots has data, for each of the bins. linear
    is the box's density field and sky_rows a list from sky(). readings maps names to (light,
    way): light multiplies the rates. way "past" gives the gas the He II that its past has left,
    "sharp" the same with sharp edges of the bubbles, "balance" the He II that would be in
    balance with the light of the moment, and "study" reads the light as study_share. "past" is
    drawn `repeat` times, with the same long waves and other short ones. For each bin and reading: the
    mean transmissions by line and stretch, and the share of helium with an electron, by space and mass."""
    H = lambda z: math.exp(np.interp(z, [q["z"] for q in sky_rows], np.log([q["H"] for q in sky_rows])))
    of = lambda key, z: float(np.interp(z, [q["z"] for q in sky_rows], [q[key] for q in sky_rows]))
    every, out = sorted({s["z"] for s in rows or hd.slots()}), []
    states = {light: lines.at(every, light) for light in {v[0] for v in readings.values()}}
    big = linear[lines.cells].reshape(lines.shape)
    for b in bins:
        zs = [z for z in every if b[0] < z < b[1]]
        parts = {name: [] for name in readings}
        for again in range(repeat):
            gas = Gas(*power, zs, H, n_H, helium, rng, big=big, cell=lines.cell, **settings)
            at = np.minimum(np.arange(gas.n) * lines.shape[1] // gas.n, lines.shape[1] - 1)
            own, he2 = (of("T0", gas.z), of("gamma", gas.z)), of("he2", gas.z)
            T = gas.temperature(own)
            alpha = gas.recombination(T)
            for name, (light, way) in readings.items():
                if again and way != "past":
                    continue
                G, Y, x = (np.stack([states[light][z][i] for z in zs])[gas.stretch, :, at].T for i in range(3))
                lit, warm = ~np.isnan(Y), T
                G, Y, edge = np.where(lit, G, 0.0), np.nan_to_num(Y), 0.0 if way == "sharp" else expit(-np.where(lit, x, 0.0))
                if way == "study":
                    share, warm = study_share(G, gas, own, H(gas.z))
                else:
                    share = np.where(lit, balance(G, alpha) if way == "balance" else np.minimum(edge + alpha * Y, 1.0), 1.0)
                real = share if way == "study" else np.where(lit, share, he2)
                parts[name].append((gas.through(share, warm), gas.inside(real), gas.inside(real * gas.D) / gas.inside(gas.D)))
                if name == next(iter(readings)) and not again:
                    around = dict(outside=1.0 - gas.inside(lit), rate=gas.inside(G) / light / max(gas.inside(lit), 1e-9))
        out.append(dict(z=gas.z, stretches=zs, **around, readings={name: dict(
            through=np.concatenate([q[0] for q in v]).tolist(), left=float(np.mean([q[1] for q in v])),
            by_mass=float(np.mean([q[2] for q in v]))) for name, v in parts.items()}))
    return out
