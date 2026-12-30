"""A stand-in for the light of Gaikwad et al. 2025, to read depths of helium as they do.

Gaikwad et al. 2025 (arXiv:2503.04893) turn the depths of the helium forest into a share of
helium that still has an electron. Their light has no quasars that switch on and off:

  sources   all halos above 1e11 solar masses shine steadily, each in proportion to M^1.41
  light     adds up along straight ways and fades with a local mean free path,
            lambda = lambda_0 Delta^XI (Gamma / <Gamma>)^(2/3) (60.2 eV / 54.4 eV)^0.9
  helium    is in balance with the light of its place, and all He II where an ion would wait
            longer than the Hubble time for its photon
  gas       as warm as Gaikwad et al. 2021 measure it. Where the light is weaker than 10^-14.6 / s it
            is cold (6000 K, slope 1.6), unless helium is fully ionized in the model
  reading   lambda_0 and <Gamma> are free in each redshift bin. For every pair of them an
            Anderson-Darling test compares the measured depths with each of many mock sets, and
            the median of the chances p ranks the models. Those with p >= 0.32 make up the 1 sigma range

They use the Sherwood simulation (160 Mpc/h, 2048^3 particles) and an octree. Here the halos are drawn
from the mass function of Sheth & Tormen 1999 where a Gaussian field is dense, island_box.shine
follows the light, and the gas is that of helium_spectra. They print XI = 1.5, a path
that is longer in dense gas. Their earlier paper on hydrogen has Delta^-1 there, so that XI = -1.5 is
used here and +1.5 is a variant. So this is a model of the same kind, not theirs. It
shows what such a model makes of the same depths, and of depths whose helium is known.

validation/helium_spectra_check.py runs it.
"""
import math

import numpy as np
from scipy.fft import irfftn, rfftn

from . import helium_depths as hd
from . import helium_spectra as hs
from . import island_box as ib
from .igm_check import T0_DATA

LITTLE_H = 0.678
SIZE, CELLS = 160.0 / LITTLE_H, 96           # comoving Mpc
LEAST_MASS, WEIGHT = 1e11, 1.41              # solar masses, and light in proportion to M^WEIGHT
XI, ZETA, HARDER = -1.5, 2.0 / 3.0, (60.2 / 54.4) ** 0.9
SMOOTH = 5.0                                 # comoving Mpc, of the field that says where halos form
PATHS = tuple(10.0 ** (0.2 * i) for i in range(11))          # lambda_0, comoving Mpc/h
RATES = tuple(-16.2 + 0.2 * i for i in range(13))            # log10 of <Gamma> [1/s] with spectra
FINE = 0.05                                  # dex, between the models that the depths are compared with
RULES = ("study", "warm")                    # cold gas in weak light as above, or warm wherever helium has lost its electron
ACCEPTED = 0.32
EDGE_CM2 = 1.588e-18


def warm_gas(z):
    """(T0, slope) of Gaikwad et al. 2021 at z."""
    rows = [(q[0], q[1][0], q[2][0]) for q in T0_DATA["Gaikwad2021"]["rows"]]
    return tuple(float(np.interp(z, [q[0] for q in rows], [q[i] for q in rows])) for i in (1, 2))


def sources(k, power, omega_m_h2, linear, cell, rng):
    """Light of the halos in each cell, with sum 1. power and linear are those of the redshift."""
    M = np.geomspace(LEAST_MASS, 3e14, 90)
    s = np.array([ib.spread(k, power, r) for r in ib.halo_radius(M, omega_m_h2)])
    nu2, a, p = 0.707 * (ib.DELTA_C / s) ** 2, 0.3222, 0.3
    many = a * np.sqrt(2.0 * nu2 / math.pi) * (1.0 + nu2 ** -p) * np.exp(-0.5 * nu2)
    many *= omega_m_h2 * ib.RHO_CRIT / M * -np.gradient(np.log(s), np.log(M))                 # per ln M and Mpc^3
    bias = 1.0 + (nu2 - 1.0) / ib.DELTA_C + 2.0 * p / ib.DELTA_C / (1.0 + nu2 ** p)
    n = linear.shape[0]
    kx, kz = 2.0 * math.pi * np.fft.fftfreq(n, cell), 2.0 * math.pi * np.fft.rfftfreq(n, cell)
    k2 = kx[:, None, None] ** 2 + kx[None, :, None] ** 2 + kz ** 2
    field = irfftn(rfftn(linear) * np.exp(-0.5 * k2 * (0.5 * SMOOTH) ** 2), s=linear.shape)
    light = np.zeros(linear.shape)
    for m, x, b in zip(M, many * math.log(M[1] / M[0]) * cell ** 3, bias):
        e = np.exp(b * field)
        light += rng.poisson(x * e / e.mean()) * m ** WEIGHT
    return light / light.sum()


def field(light, density, path, cell, rng, rays=36, rounds=12, xi=XI, zeta=ZETA):
    """Gamma over its mean in each cell for lambda_0 = path [comoving Mpc]. The light sets the
    paths that it fades with, so it is found in rounds. The last three are averaged."""
    e, none, g, total = (light / light.mean()).astype(np.float32), np.zeros(light.shape, bool), np.ones(light.shape, np.float32), 0.0
    base = (cell / (path * HARDER) * density ** -xi).astype(np.float32)
    warm = min(1.0, 8.0 * path / (len(light) * cell) + 0.25)
    for i in range(rounds):
        depth = np.minimum(base * np.maximum(g, 1e-6) ** -zeta, 50.0).astype(np.float32)
        new, _ = ib.shine(ib.directions(rays, rng), e, depth, none, cell, warm=warm)
        new /= new.mean()
        g = np.sqrt(np.maximum(g, 1e-12) * np.maximum(new, 1e-12)).astype(np.float32) if i < rounds - 3 else new.astype(np.float32)
        total = total + new * (i >= rounds - 3)
    return total / 3.0


def spectra(task):
    """Depths of the stretches in the light of one lambda_0 and all RATES, for the bins that
    one redshift stands for. task: (power, H by z, atoms (H per cm^3, He/H), omega_m h^2, settings)."""
    (k, P6), H, atoms, omega_m_h2, o = task
    z, cells, seed = o["z"], o.get("cells", CELLS), o.get("seed", 1)
    cell, growth, rng = SIZE / cells, (1.0 + ib.Z_FIELD) / (1.0 + z), np.random.default_rng(seed)
    first = ib.density_field(k, P6, SIZE, cells, 77 + seed, noise_cells=o.get("noise_cells"))
    linear = first * growth
    density = np.exp(linear - linear.max())
    light = field(sources(k, P6 * growth ** 2, omega_m_h2, linear, cell, rng), density / density.mean(), o["path"] / LITTLE_H,
                  cell, rng, xi=o.get("xi", XI))
    # lines as in helium_spectra
    rng = np.random.default_rng(seed + 5)
    n, s = o.get("lines", hs.LINES), (np.arange(round(hs.LENGTH / 2.5)) + 0.5) * 2.5
    way = rng.standard_normal((n, 3))
    way /= np.sqrt((way ** 2).sum(axis=1))[:, None]
    at = ((rng.random((n, 1, 3)) * cells + way[:, None] * (s / cell)[:, None]) % cells).reshape(-1, 3)
    at = tuple(np.minimum(at.astype(int), cells - 1).T)
    seen, big, every, out = light[at].reshape(n, len(s)), first[at].reshape(n, len(s)), sorted({q["z"] for q in hd.slots()}), []
    rate_of = lambda v: math.exp(np.interp(v, H[0], np.log(H[1])))
    for b in o["bins"]:
        zs = [v for v in every if hd.BINS[b][0] < v < hd.BINS[b][1]]
        gas = hs.Gas(k, P6, zs, rate_of, *atoms, np.random.default_rng(seed + 11), big=big, cell=cell)
        G = seen[:, np.minimum(np.arange(gas.n) * len(s) // gas.n, len(s) - 1)]
        own, cold = gas.temperature(warm_gas(gas.z)), gas.temperature(hs.COLD)
        a, c = gas.recombination(own), gas.recombination(cold)
        x, column = (np.arange(gas.n) + 0.5) * gas.pixel, gas.D * gas.n_H * gas.helium * EDGE_CM2 * gas.pixel * hs.MPC / (1.0 + gas.z)
        rows = []
        for lg in RATES:
            R = 10.0 ** lg * G
            none, row = R < rate_of(gas.z), {}
            for name, T, r in (("cold", np.where(R > hs.WARM_RATE, own, cold), np.where(R > hs.WARM_RATE, a, c)), ("warm", own, a)):
                share = np.where(none, 1.0, np.minimum(r / np.maximum(R, 1e-30), 1.0))
                tau = -np.log(np.clip(gas.through(share, T), 1e-12, 1.0 - 1e-9))
                light_left = np.exp(-np.cumsum(share * column, axis=1)).mean(axis=0)
                ok = (light_left > math.exp(-3.0)) & (x < 100.0)
                ok = ok if ok.sum() > 5 else x < 1.0
                row[name] = dict(depth=[[float(f"{v:.4g}") for v in q] for q in tau], left=gas.inside(share),
                                 path=float(-LITTLE_H / np.polyfit(x[ok], np.log(light_left[ok]), 1)[0]))
            rows.append(dict(row, dark=gas.inside(none)))
        out.append(dict(bin=b, path=o["path"], rows=rows))
    return out


# -- Anderson-Darling ------------------------------------------------------------------------
def chance_below(a):
    """P(A^2 < a) for a sample from the right distribution (Marsaglia & Marsaglia 2004)."""
    a = np.maximum(np.asarray(a, float), 1e-3)
    low = np.exp(-1.2337141 / a) / np.sqrt(a) * (2.00012 + (0.247105 - (0.0649821 - (0.0347962 - (
        0.011672 - 0.00168691 * a) * a) * a) * a) * a)
    high = np.exp(-np.exp(1.0776 - (2.30695 - (0.43424 - (0.082433 - (0.008056 - 0.0003146 * a) * a) * a) * a) * a))
    return np.where(a < 2.0, low, high)


def between(x, sets):
    """A^2 between the values x and each row of sets (Scholz & Stephens 1987, Eq. 6, which takes
    equal values together)."""
    n, m = len(x), sets.shape[1]
    N = n + m
    both = np.concatenate([np.broadcast_to(x, (len(sets), n)), sets], axis=1)
    order = np.argsort(both, axis=1, kind="stable")
    both = np.take_along_axis(both, order, 1)
    M, B = np.cumsum(order < n, axis=1)[:, :-1], np.arange(1, N)[None]
    last = np.diff(both, axis=1) > 0.0
    done = np.maximum.accumulate(np.where(last, B, 0), axis=1)
    done = np.concatenate([np.zeros((len(sets), 1), int), done[:, :-1]], axis=1)
    return (np.where(last, B - done, 0) * (N * M - n * B) ** 2 / (B * (N - B))).sum(axis=1) / (n * m)


class Reading:
    """The models of one redshift bin, ready to be compared with sets of depths."""

    def __init__(self, tables, slots, rule, mocks=60, seed=3):
        """tables: what spectra() gives for the bin, one for each lambda_0. slots: helium_depths.within."""
        every = sorted({s["z"] for s in hd.slots()})
        b = hd.BINS[tables[0]["bin"]]
        zs, self.models, sets = [z for z in every if b[0] < z < b[1]], [], []
        lg, rng = np.array(RATES), np.random.default_rng(seed)
        for t in sorted(tables, key=lambda t: t["path"]):
            of = {n: [np.log([r[n][q] for r in t["rows"]]) for q in ("depth", "left", "path")] for n in ("cold", "warm")}
            dark = np.array([r["dark"] for r in t["rows"]])
            for g in np.arange(RATES[0], RATES[-1] + 1e-9, FINE):
                i = min(max(int(np.searchsorted(lg, g - 1e-9)) - 1, 0), len(lg) - 2)
                w = (g - lg[i]) / (lg[i + 1] - lg[i])
                name = "warm" if rule == "warm" or (1.0 - w) * dark[i] + w * dark[i + 1] <= 1e-4 else "cold"
                tau, left, path = (np.exp((1.0 - w) * v[i] + w * v[i + 1]) for v in of[name])
                self.models.append(dict(path_0=t["path"], rate=10.0 ** g, left=float(left), path=float(path)))
                sets.append(hd.samples(np.exp(-tau), zs, slots, mocks, rng))
        self.sets = np.stack(sets)

    def chances(self, x):
        """The median p of each model for depths x."""
        s = self.sets
        p = 1.0 - chance_below(between(np.asarray(x, float), s.reshape(-1, s.shape[2])))
        return np.median(p.reshape(s.shape[:2]), axis=1)

    def read(self, x):
        """The best model for depths x, and the range of the accepted ones: p, and for <Gamma>,
        lambda_0, the mean free path [Mpc/h] and the share of He II (best, lowest, highest)."""
        p = self.chances(x)
        i = int(p.argmax())
        ok = [m for m, v in zip(self.models, p) if v >= min(ACCEPTED, float(p[i]))]
        return dict(p=float(p[i]), accepted=len(ok), models=len(p), **{
            key: [self.models[i][key], min(m[key] for m in ok), max(m[key] for m in ok)] for key in ("rate", "path_0", "path", "left")})
