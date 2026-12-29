"""What if the gas is followed patch by patch, each heated when it was ionized?

RATE_TEMPERATURE.md put every rate on one gas, ionized at once at a redshift
that the measured temperatures choose (z = 8.0). The model's own reionization
is later, and gas heated by it came out hotter than measured. This check
follows that gas properly and puts it into the fit in place of the free
redshift.

  parcels     gas ionized at z = 5.2-15 and heated by the passing front to a
              given temperature. Outside the quasars' own bubbles only photons
              above 150 eV reach its helium. In a bubble the helium loses its
              last electron at once, at z = 3-6. (Upton Sanderbeck, D'Aloisio
              & McQuinn 2016, arXiv:1511.05992, split the light this way.)
  mix         every parcel with the share of space that the model ionizes at
              its time: hydrogen from the neutral share, helium from the share
              that the counted photons have ionized
  smoothing   the heat per mass taken up since ionization, which smooths the
              gas, beside the joint limits on temperature and smoothing
  fronts      the 3-D box says how fast the fronts run in each place, and
              D'Aloisio et al. 2019 (arXiv:1807.09282) how hot such fronts are
  fits        the rates above z = 4.3 and the measured temperatures for the
              model's own mix, which leaves one free number less
  variants    one gas as before with the helium counted right, the front
              temperature free, held or from the box, and data left out

    python -m validation.gas_mix_check --cache FILE    # 4 workers

GAS_MIX.md holds the results.
"""
import argparse
import math
import os
from pathlib import Path
import platform
import time

import numpy as np

from immortalis import uv_background as uv
from immortalis.igm import rate_coefficients, thermal_state
from immortalis.recombination import Recombination
from immortalis.uv_background import SOLVER_VERSION
from . import gas_cloud_check as gc
from . import helium_fit_check as hf
from . import island_box as ib
from . import island_size_check as iz
from . import photon_count_check as pc
from . import rate_gap_check as rg
from . import rate_shape_check as rs
from . import rate_temperature_check as rt
from . import small_cloud_check as sc
from . import source_fit_check as sf
from .igm_check import temperature_data
from .qualification import read, write
from .uv_background_check import BB13_GAMMA

LAST = "rate_temperature_check.json"
Z_AT = rt.Z_AT
EV = 1.602176634e-12
K_EV = 8.617333e-5                 # Boltzmann's constant [eV / K]

# -- the light that reaches the helium -------------------------------------------------
HE2 = 54.418                       # eV that free the last electron of helium
E_HARD = 150.0                     # photons above this leave the bubbles (arXiv:1511.05992)


def bubble_heat(index, hard=E_HARD):
    """Of a quasar spectrum L_nu ~ nu^-index: the mean heat in eV of the photons
    between 54.4 eV and hard, and their share of all photons above 54.4 eV."""
    q = hard / HE2
    n = (1.0 - q ** -index) / index
    e = math.log(q) if abs(index - 1.0) < 1e-9 else (1.0 - q ** (1.0 - index)) / (index - 1.0)
    return HE2 * (e / n - 1.0), 1.0 - q ** -index


def light_table(u, hard=E_HARD):
    """uv_background.uvb_table of a solved background, and the rate and heating
    of He II [1/s, eV/s] by photons above hard at the same redshifts."""
    table, out = [list(map(float, r)) for r in u.uvb_table()], []
    for k in range(len(table)):
        rate = heat = 0.0
        for j in range(u.j_he2, u.J_top + 1):
            if u.E[j] >= hard:
                a = 4.0 * math.pi * u.J[k][j] * u.sig["HeII"][j] / uv._H_ERG * u.dx * (0.5 if j == u.J_top else 1.0)
                rate, heat = rate + a, heat + a * (u.E[j] - HE2)
        out.append([max(rate, 1e-30), max(heat, 1e-28)])
    return table, out


# -- parcels ---------------------------------------------------------------------------
FRONT_EV = (3.1, 5.27, 6.8, 8.6)   # heat per ionization in the front: 12,000 to 30,000 K
MAIN = 1                           # 20,000 K
Z_GAS = rt.Z_GAS                   # redshifts at which hydrogen is ionized
Z_HELIUM = (4.1, 4.3, 4.55, 4.85, 5.3, 6.0)       # and helium, in the quasars' bubbles
Z_GAS_HELIUM = (5.2, 5.8, 6.5, 7.6, 9.5, 15.0)    # hydrogen dates of the parcels in bubbles
Z_LOW = (1.8, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.6, 3.8, 4.0)     # after the fit's range, not fitted
Z_HELIUM_LOW = (2.9, 3.05, 3.2, 3.4, 3.6, 3.85) + Z_HELIUM
Z_HEAT = (4.2, 4.6, 6.0)           # Boera et al. 2019 sum the heat down to these, for z = 4.2, 4.6, 5.0


def _at(rows, z):
    """The rates of a table at z, on straight lines in ln(1 + z)."""
    x = [math.log1p(r[0]) for r in rows]
    return [z] + [math.exp(float(np.interp(math.log1p(z), x, [math.log(r[j]) for r in rows]))) for j in range(1, 7)]


def parcel_table(table, hard, z_gas, front_ev, z_helium, heat):
    """The rates that one parcel sees: a burst that ionizes it at z_gas, only
    hard photons on its helium, and all of them after a second burst at z_helium."""
    dim = [r[:5] + h for r, h in zip(table, hard)]
    rows = dim
    if z_helium is not None:
        end = z_helium - rt.BURST
        hot = [2e-13, 2e-13 * heat]
        rows = ([r for r in table if r[0] < end - 1e-6] + [_at(table, end), _at(table, end + 1e-4)[:5] + hot,
                _at(table, z_helium)[:5] + hot, _at(dim, z_helium + 1e-4)] + [r for r in dim if r[0] > z_helium + 2e-4])
    out = rt.burst(rows, z_gas)
    for r in out[-2:]:                                                # the front's own heat
        r[2], r[4] = r[1] * front_ev, r[3] * front_ev
    return out


def _parcel(task):
    """(T0, gamma) at zs, the temperature behind the front, and the heat per
    proton mass [eV] taken up between the front and each of Z_HEAT."""
    parameter_set, Y, (z_gas, front_ev, z_helium, heat, *zs), _, light = task
    base, _ = sf._context(parameter_set)
    rec = Recombination(base.bg, helium_fraction=Y)
    use = [z for z in zs if z <= z_gas - rt.SETTLE + 1e-9] or [round(z_gas - 0.15, 3)]
    out = thermal_state(base.bg, redshifts=use, helium_fraction=Y, recombination=rec,
                        uvb=parcel_table(light["table"], light["hard"], z_gas, front_ev, z_helium, heat))
    m = out["mean"]
    rows = {r["z"]: [round(r["T0"], 2), round(r["gamma"], 6)] for r in out["rows"]}
    res = dict(rows=[rows.get(z) for z in zs], front=round(max(m.T(z_gas - 0.002 * i) for i in range(30)), 2))
    if z_helium is None:
        def rate(z):
            return (m.heating_and_cooling(z)["photoheating"] / EV / (m.n_H0 / (1.0 - Y) * (1.0 + z) ** 3)
                    / (base.bg.H(1.0 / (1.0 + z)) * (1.0 + z)))
        res["heat"] = []
        for z0 in Z_HEAT:
            g = np.linspace(z0, max(z_gas - rt.BURST - 0.005, z0), 60)
            res["heat"].append(round(float(np.trapezoid([rate(float(z)) for z in g], g)), 5) if g[-1] > z0 else 0.0)
    return res


def parcel_tasks(parameter_set, Y, table, hard, heat, zs=Z_AT, fronts=FRONT_EV, z_helium=Z_HELIUM):
    """The parcels of a family: for each front all hydrogen dates without a
    bubble, then the bubbles of each helium date."""
    light, dates = dict(table=table, hard=hard), []
    for f in fronts:
        dates += [(z, f, None) for z in Z_GAS]
        dates += [(z, f, h) for h in z_helium for z in Z_GAS_HELIUM if z > h + 0.15]
    return [(parameter_set, Y, [*d, heat, *zs], {}, light) for d in dates]


def family(tasks, done, soft, fHe, Y):
    """The solved parcels as one record."""
    _, _, _, heat, *zs = tasks[0][2]
    out = dict(z=zs, heat_ev=heat, soft=soft, fHe=fHe, helium_mass_fraction=Y, fronts=[], dim=[], bubbles=[])
    for t, r in zip(tasks, done):
        z_gas, front, z_helium = t[2][:3]
        if front not in out["fronts"]:
            out["fronts"].append(front)
            out["dim"].append([])
            out["bubbles"].append([])
        if z_helium is None:
            out["dim"][-1].append(dict(z_gas=z_gas, **r))
        else:
            out["bubbles"][-1].append(dict(z_gas=z_gas, z_helium=z_helium, rows=r["rows"]))
    return out


# -- the mix ---------------------------------------------------------------------------
EDGE = np.concatenate([np.arange(4.9, 8.0, 0.05), np.arange(8.0, 15.01, 0.25)])      # dates of the patches
DATE = 0.5 * (EDGE[1:] + EDGE[:-1])
JUST = 0.04                        # a bubble younger than this counts as just heated


class Parcels:
    """The family on a fine grid of dates. For each redshift: ln T0 and gamma of
    gas outside the bubbles for each front (front, date), and what a bubble of
    each age adds to them (helium date, front, date)."""

    def __init__(self, fam):
        from scipy.interpolate import PchipInterpolator
        self.z, self.soft = tuple(fam["z"]), fam["soft"]
        nf, zg = len(fam["fronts"]), np.array([r["z_gas"] for r in fam["dim"][0]])
        fHe, Y = fam["fHe"], fam["helium_mass_fraction"]
        self.jump = fam["heat_ev"] * fHe / (1.5 * K_EV * (2.0 + 3.0 * fHe))          # K in a new bubble
        self.peak = np.log([[r["front"] for r in d] for d in fam["dim"]])            # front, z_gas
        self.ln_front = PchipInterpolator(zg, self.peak.T)(np.clip(DATE, zg[0], zg[-1])).T
        per_ev = (1.0 - Y) * (1.0 + fHe)
        self.front_heat = np.array([[f * per_ev] * len(DATE) for f in fam["fronts"]])
        self.bubble_heat = fam["heat_ev"] * fHe * (1.0 - Y)
        self.heat = [PchipInterpolator(zg, np.array([[r["heat"][k] for r in d] for d in fam["dim"]]).T)(
            np.clip(DATE, zg[0], zg[-1])).T for k in range(len(Z_HEAT))]
        self.dim, self.bubbles = [], []
        for j, z in enumerate(self.z):
            use = np.array([r["rows"][j] is not None for r in fam["dim"][0]])
            v = np.array([[r["rows"][j] for r, k in zip(d, use) if k] for d in fam["dim"]], dtype=float)
            f = PchipInterpolator(zg[use], np.stack([np.log(v[:, :, 0]), v[:, :, 1]], axis=2).swapaxes(0, 1))
            lo = zg[use][0]
            y = f(np.clip(DATE, lo, zg[-1])).swapaxes(0, 1)                          # front, date, (ln T0, gamma)
            a = np.clip((DATE - z) / (lo - z), 0.0, 1.0)[None, :]                    # on to the front itself
            ln_t = np.where(DATE < lo, a * y[:, :, 0] + (1.0 - a) * self.ln_front, y[:, :, 0])
            gamma = np.where(DATE < lo, 1.0 + a * (y[:, :, 1] - 1.0), y[:, :, 1])
            self.dim.append((ln_t, gamma))
            T = np.exp(ln_t)
            nodes = [(z, np.log((T + self.jump) / T), (gamma - 1.0) * (T / (T + self.jump) - 1.0))]
            for h in sorted({b["z_helium"] for b in fam["bubbles"][0]} if fam["bubbles"][0] else ()):
                if h < z + JUST:
                    continue
                g = [[b for b in bs if b["z_helium"] == h] for bs in fam["bubbles"]]
                zh = np.array([b["z_gas"] for b in g[0]])
                i = [int(np.argmin(np.abs(zg - q))) for q in zh]
                rows = np.array([[b["rows"][j] for b in bs] for bs in g], dtype=float)
                base = np.array([[fam["dim"][n][k]["rows"][j] for k in i] for n in range(nf)], dtype=float)
                d = np.stack([np.log(rows[:, :, 0] / base[:, :, 0]), rows[:, :, 1] - base[:, :, 1]], axis=2)
                q = PchipInterpolator(zh, d.swapaxes(0, 1))(np.clip(DATE, zh[0], zh[-1])).swapaxes(0, 1)
                nodes.append((h, q[:, :, 0], q[:, :, 1]))
            self.bubbles.append(([n[0] for n in nodes], np.array([n[1] for n in nodes]), np.array([n[2] for n in nodes])))

    def weights(self, front):
        """How much each front of the family counts, for each date: the cubic
        through them in ln T. front is a temperature or a table (z, T)."""
        if np.ndim(front):
            z, T = zip(*[r[:2] for r in front])
            lt = np.interp(DATE, z, np.log(T))
        else:
            lt = np.full(len(DATE), math.log(front))
        x = self.ln_front                                              # early fronts cool while they pass
        lt = np.clip(lt, x.min(axis=0), x.max(axis=0)) if len(x) > 1 else lt
        return np.array([np.prod([(lt - x[m]) / (x[k] - x[m]) for m in range(len(x)) if m != k], axis=0)
                         if len(x) > 1 else np.ones(len(DATE)) for k in range(len(x))])

    @staticmethod
    def shares(neutral=None, z_gas=None):
        """The share of space ionized at each date: from the neutral share, or
        all of it at z_gas."""
        if z_gas is not None:
            w = np.zeros(len(DATE))
            i = int(np.clip(np.searchsorted(DATE, z_gas) - 1, 0, len(DATE) - 2))
            a = min(max((z_gas - DATE[i]) / (DATE[i + 1] - DATE[i]), 0.0), 1.0)
            w[i], w[i + 1] = 1.0 - a, a
            return w
        q = np.array([1.0 - neutral(float(z)) for z in EDGE])
        w = np.maximum(q[:-1] - q[1:], 0.0)
        w[-1] += q[-1]
        return w

    def bubble_shares(self, j, helium):
        """Share of space in bubbles of each age node at redshift j. helium(z)
        is the share of helium that the counted photons have ionized fully. The
        photons below E_HARD do so in the bubbles, the rest everywhere."""
        z, nodes = self.z[j], self.bubbles[j][0]
        e = np.append(np.arange(z, 6.95, 0.1), 7.0)
        full = np.array([1.0 - max(1.0 - helium(float(v)), 0.0) ** self.soft for v in e])
        w, mid, out = np.maximum(full[:-1] - full[1:], 0.0), 0.5 * (e[1:] + e[:-1]), np.zeros(len(nodes))
        for k in range(len(nodes)):
            out[k] = float(w @ np.interp(mid, nodes, np.eye(len(nodes))[k]))
        return out

    def patches(self, j, w, helium, L):
        """(share, ln T0, gamma) of every patch at redshift j."""
        ln_t, gamma = (np.einsum("fd,fd->d", L, v) for v in self.dim[j])
        w = np.where(EDGE[:-1] >= self.z[j] - 1e-9, w, 0.0)
        w = w / w.sum()
        b = self.bubble_shares(j, helium) if helium else np.zeros(1)
        _, dt, dg = self.bubbles[j]
        s, lt, g = [(1.0 - b.sum()) * w], [ln_t], [gamma]
        for k in range(len(b)):
            if b[k] > 0.0:
                s.append(b[k] * w)
                lt.append(ln_t + np.einsum("fd,fd->d", L, dt[k]))
                g.append(gamma + np.einsum("fd,fd->d", L, dg[k]))
        return np.concatenate(s), np.concatenate(lt), np.concatenate(g)

    def gas(self, w, helium, front=rt.FLASH):
        """Means of ln T0 and gamma over space, as rate_temperature_check.Gas."""
        L, out = self.weights(front), {}
        for j, z in enumerate(self.z):
            s, lt, g = self.patches(j, w, helium, L)
            out[z] = (math.exp(float(s @ lt)), float(s @ g))
        return out

    def heat_per_mass(self, w, helium, front=rt.FLASH):
        """Boera et al.'s u0 [eV per proton mass] for z = 4.2, 4.6 and 5.0: the
        mean over space of the heat taken up since ionization."""
        L, out = self.weights(front), []
        for z0, after in zip(Z_HEAT, self.heat):
            v = np.einsum("fd,fd->d", L, self.front_heat + after) * (DATE > z0)
            b = 1.0 - max(1.0 - helium(z0), 0.0) ** self.soft if helium else 0.0
            out.append(float(w @ v / w.sum()) + b * self.bubble_heat)
        return out


_KEPT = {}


def parcels(fam):
    """Parcels(fam), kept as long as the same record is used."""
    if _KEPT.get("of") is not fam:
        _KEPT.update(of=fam, made=Parcels(fam))
    return _KEPT["made"]


# -- temperature and smoothing together -------------------------------------------------
# Boera et al. 2019 (arXiv:1809.06980): their 68% and 95% contours of T0 [1000 K]
# and u0 [eV per proton mass] at z = 4.2, 4.6 and 5.0, read from the vector
# graphics of their posterior figures: the middle of the inner one, and the
# distances to both every 20 degrees from the direction of a higher T0 to that
# of a higher u0.
BOERA_JOINT = {
    4.2: ((7.729, 7.606),
          (1.04, 1.28, 1.50, 1.26, 0.95, 0.77, 0.70, 0.69, 0.76, 0.93, 1.24, 1.49, 1.28, 1.07, 0.97, 0.91, 0.89, 0.92),
          (2.43, 2.56, 3.51, 2.34, 1.64, 1.33, 1.20, 1.19, 1.32, 1.62, 2.21, 2.75, 2.39, 2.66, 3.33, 3.51, 3.61, 3.05)),
    4.6: ((6.834, 7.377),
          (1.07, 1.07, 1.14, 1.19, 1.13, 1.04, 0.98, 0.97, 1.00, 1.07, 1.08, 0.96, 0.85, 0.84, 0.97, 1.29, 1.33, 1.15),
          (2.33, 2.09, 2.15, 2.13, 1.86, 1.63, 1.51, 1.49, 1.57, 1.74, 1.94, 1.94, 1.73, 1.88, 2.80, 3.55, 4.08, 3.35)),
    5.0: ((7.297, 4.661),
          (0.50, 0.40, 0.39, 0.43, 0.56, 0.96, 1.84, 2.09, 2.09, 1.49, 1.08, 0.93, 0.91, 0.98, 1.18, 1.67, 2.34, 1.75),
          (2.75, 2.09, 1.87, 2.02, 2.68, 2.88, 2.82, 2.89, 2.97, 3.08, 2.60, 2.06, 2.02, 2.11, 2.35, 2.94, 3.48, 3.38))}
SIGMA_68, SIGMA_95 = math.sqrt(2.2958), math.sqrt(5.9915)          # of two numbers together
# Garcia-Gallego et al. 2026 (arXiv:2510.00107), the figure of T0 and u0 at z = 5.0
# from the same spectra with another set of simulations: for each u0 the span of
# T0 [K] inside their 95% contour.
GARCIA_GALLEGO = ((3.0, 7260, 11440), (3.5, 6820, 11020), (4.0, 6460, 10460), (4.5, 6230, 9810), (5.0, 6180, 9140),
                  (5.5, 6330, 8510))


def joint_pull(z, T0, u0):
    """sqrt(Delta chi2) of a pair, on straight lines from the middle of the
    contours outwards."""
    (t, u), inner, outer = BOERA_JOINT[z]
    dt, du = T0 / 1000.0 - t, u0 - u
    r, angle = math.hypot(dt, du), math.degrees(math.atan2(du, dt)) % 360.0
    a, b = (float(np.interp(angle, np.arange(19) * 20.0, v + v[:1])) for v in (inner, outer))
    return SIGMA_68 * r / a if r <= a else SIGMA_68 + (SIGMA_95 - SIGMA_68) * (r - a) / (b - a)


# Wu et al. 2019 (arXiv:1907.04860), Tables 1-3: simulations with their own
# reionization against the spectra of Boera et al. 2019 themselves. Midpoint,
# T0(z = 5) [K], and chi2 of the 13 points with k <= 0.1 s/km at z = 5.0 and 4.6
# with the light free. The first three have patches, the others one date.
WU2019 = (("late, patches", 6.69, 12100, 11, None), ("early, patches", 8.0, 10400, 13, None),
          ("extended, patches", 8.0, 10100, 10, None), ("at once, 6.7", 6.7, 12900, 12, 6),
          ("at once, 8.0", 8.0, 10500, 15, 9), ("at once, 10", 10.0, 9600, 21, 17), ("at once, 12", 12.0, 9400, 26, None))

# Molaro et al. 2022 (arXiv:2109.06897), Table 1: simulations of the Sherwood-Relics
# suite whose light follows a reionization that ends at the first number, with
# T0 [K] and u0 [eV per proton mass] at z = 4.6.
MOLARO2022 = ((5.30, 10545, 5.4), (5.99, 10431, 5.5), (6.64, 10245, 6.2))


def published():
    """What others find and this check only compares with."""
    return dict(boera_joint={f"{z:g}": [list(q) for q in v] for z, v in BOERA_JOINT.items()},
                garcia_gallego=[list(v) for v in GARCIA_GALLEGO], wu2019=[list(v) for v in WU2019],
                molaro2022=[list(v) for v in MOLARO2022])


# -- fronts ------------------------------------------------------------------------------
# D'Aloisio et al. 2019, Eq. 4 and Table 2: ln T behind a front of speed v [km/s] for a
# spectrum of index 1.5, good to 2% for 100 to 70,000 km/s.
FRONT_FIT = (9.5432, -1.6441e-2, -9.8010e-3, 4.1664e-3, -2.2710e-4)
FRONT_BINS = (5.0, 5.5, 5.7, 6.0, 6.5, 7.0, 8.0, 9.0, 14.0)


def front_temperature(v):
    x = np.log(np.clip(v, 1e2, 7e4))
    return np.exp(sum(c * x ** i for i, c in enumerate(FRONT_FIT)))


def _dates_box(task):
    """The 3-D box once more, keeping the redshift at which each cell is
    ionized: the speed of the fronts, how the date goes with density, and the
    dates in the middle plane."""
    parameter_set, Y, rows, _, o = task
    base, p = sf._context(parameter_set)
    model = ib.Model([dict(zip(iz.KEYS, r)) for r in rows], 1.0 + Y / (4.0 * (1.0 - Y)), rt.XI)
    k, power = ib.linear_power(p, Y)
    small = ib.spread(k, power, ib.halo_radius(ib.HALO_MASS, p.omega_b + p.omega_cdm))
    matter = ib.Matter(ib.density_field(k, power, o["size"], o["cells"], o["seed"], o.get("noise_cells")), small)
    date, last = np.zeros((o["cells"],) * 3, np.float32), {}

    def watch(z, x, neutral):
        if last:
            date[last["neutral"] & ~neutral] = 0.5 * (z + last["z"])
        last.update(z=z, neutral=neutral.copy())
    out = ib.run(model, matter, o["size"], seed=o["seed"], step=o.get("step", ib.STEP), watch=watch)
    date[date == 0.0] = out[-1]["z"]
    ln, w = np.log(matter.density), matter.density / matter.density.sum()
    g = np.arange(4.4, 16.0, 1e-3)
    f = np.array([1.0 / ((1.0 + z) * base.bg.H(1.0 / (1.0 + z))) for z in g]) / 3.0856775814913673e19   # Mpc / (km/s)
    clock = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * 1e-3)])
    t, cell = -np.interp(date, g, clock), o["size"] / o["cells"]
    slope = np.sqrt(sum(((np.roll(t, -1, i) - np.roll(t, 1, i)) / (2.0 * cell)) ** 2 for i in range(3)))
    v = 1.0 / np.maximum(slope, 1e-9) / (1.0 + date)                                # proper km/s
    fronts = []
    for lo, hi in zip(FRONT_BINS, FRONT_BINS[1:]):
        s = (date >= lo) & (date < hi)
        fronts.append(dict(z=float(date[s].mean()), share=float(s.mean()), speed=np.percentile(v[s], (16, 50, 84)).tolist(),
                           T=math.exp(float(np.log(front_temperature(v[s])).mean()))))
    n = o["cells"]
    plane = date[n // 2].reshape(n // 2, 2, n // 2, 2).mean(axis=(1, 3)) if n > 96 else date[n // 2]
    return dict(settings=dict(o), end=out[-1]["z"], date_by_volume=float(date.mean()), date_by_mass=float((date * w).sum()),
                date_at_mean_density=float(date[np.abs(ln) < 0.07].mean()),
                date_per_ln_density=float(np.cov(date.ravel(), ln.ravel())[0, 1] / ln.var()), sd_ln_density=float(ln.std()),
                fronts=fronts, plane=dict(size=o["size"], z0=4.5, step=0.05, rows=[
                    "".join("%02x" % min(max(int(round((float(q) - 4.5) / 0.05)), 0), 255) for q in row) for row in plane]))


def _piece(task):
    return (_dates_box if "dates" in task[4] else _parcel)(task)


# -- how the forest sees a mix -------------------------------------------------------------
def seen(bg, rec, z, transmission, s, ln_t, gamma):
    """A mix of patches under one light that lets through the measured share.
    Returns the temperature that a power spectrum reads, in which a patch counts
    with the square of its transmission (Wu et al. 2019, their Sect. 3.2), over
    the mean, and the rate over that of even gas with the mean T0 and gamma."""
    from scipy.optimize import brentq
    D, w, _, _ = rt.density_distribution(z, 2001)
    t = np.geomspace(1e3, 3e5, 120)
    alpha = np.array([rate_coefficients(v)["alpha_HII"] for v in t])
    sigma = math.pi * 4.80320e-10 ** 2 / (9.10938e-28 * 2.99792458e10) * 0.4164 * 1215.67e-8
    c = sigma / bg.H(1.0 / (1.0 + z)) * (rec.n_H0 * 1e-6 * (1.0 + z) ** 3) ** 2 * (1.0 + rec.fHe) * 1e12

    def through(lt, g, q):
        a = np.interp(np.clip(lt[:, None] + (g[:, None] - 1.0) * np.log(D), math.log(1e3), math.log(3e5)), np.log(t), alpha)
        return np.exp(-c * D ** 2 * a * math.exp(-q)) @ w
    mean, slope = float(s @ ln_t), float(s @ gamma)
    solve = lambda s, lt, g: brentq(lambda q: float(s @ through(lt, g, q)) - transmission, -8.0, 8.0, xtol=1e-9)
    even = solve(np.ones(1), np.array([mean]), np.array([slope]))
    own = solve(s, ln_t, gamma)
    f = s * through(ln_t, gamma, own) ** 2
    return dict(z=z, T0_mean=math.exp(mean), T0_seen=math.exp(float(f @ ln_t / f.sum())), rate_over_even=math.exp(own - even),
                sd_ln_T0=math.sqrt(max(float(s @ (ln_t - mean) ** 2), 0.0)))


# -- model and pulls -------------------------------------------------------------------------
FRONT = 2.0                        # temperature behind the front [10,000 K]
NAMES = pc.NAMES + ("front_temperature",)
I_FRONT = NAMES.index("front_temperature")
SPACE = (NAMES, (list(pc.SPACE[1][0]) + [1.15], list(pc.SPACE[1][1]) + [3.0]),
         tuple(pc.SPACE[2]) + (0.2,), tuple(pc.SPACE[3]) + (0.05,))
NOT_DATA, XI, I_K = pc.NOT_DATA, pc.XI, rt.I_K


def mix_of(P, x, rei, one=False, front=None):
    """Dates, helium and fronts of the gas that belongs to a model."""
    if one:                                                            # x ends with the redshift of the gas
        return P.shares(z_gas=x[-1]), rei.Q_HeIII, rt.FLASH
    return P.shares(rei.x_HI), rei.Q_HeIII, front or 1e4 * x[I_FRONT]


def residuals(base, Y, p, x, *, family, one=False, front=None, joint=False, temperatures=rt.TEMPERATURES, **kw):
    """Pulls by data set, as rate_temperature_check.residuals for the mix of the
    model's own patches. one=True puts all hydrogen at one date instead. front
    is a table (z, T) in place of the parameter, and joint takes Boera et al.'s
    temperatures together with the smoothing."""
    P = parcels(family)

    def more(rei, u, out):
        m = mix_of(P, x, rei, one, front)
        gas = P.gas(*m)
        diff = [math.log10(1e12 * u.rates(z)["Gamma_HI"]) - lg for z, lg, _, _ in BB13_GAMMA]
        out["BeckerBolton2013"], s = rt.bb13_pulls(diff, gas)
        out["BB13_common_shift"] = [s]
        out["early_rates"] = rt.early_pulls(u, gas, "davies2024")
        t = rt.temperature_pulls(gas, [n for n in temperatures if not (joint and n == "Boera2019")])[0]
        g = rt.temperature_pulls(gas, temperatures)[1]
        if joint:
            out["temperature_and_smoothing"] = [joint_pull(z, gas[z][0], v) for z, v in zip(BOERA_JOINT, P.heat_per_mass(*m))]
        if t:
            out["gas_temperature"] = t
        if g:
            out["gas_slope"] = g
    return pc.residuals(base, Y, p, tuple(x)[:len(pc.NAMES)], rates=rg.rate_pulls("new"), more=more,
                        drop=("Gaikwad2023", "Gaikwad2023_late"), **kw)


def space_of(kw):
    return rt.SPACE if kw.get("one") else SPACE


def xs(f):
    return tuple(f["x"].values())


def _run(task):
    parameter_set, Y, x0, fixed, kw = task
    base, p = sf._context(parameter_set)
    return hf.fit(base, Y, p, x0, fixed=fixed, run=residuals, not_data=NOT_DATA, space=space_of(kw), **kw)


def gas_record(P, m):
    """The gas of a mix beside the measured temperatures and smoothing."""
    gas, u = P.gas(*m), P.heat_per_mass(*m)
    out = rt.gas_record(gas)
    out.update(heat=u, joint=[joint_pull(z, gas[z][0], v) for z, v in zip(BOERA_JOINT, u)], spread={})
    L = P.weights(m[2])
    for j, z in enumerate(P.z):
        out["spread"][f"{z:g}"] = spread(*P.patches(j, m[0], m[1], L)[:2])
    return out


def spread(s, ln_t):
    """Temperatures that 16, 50 and 84% of the patches stay below."""
    o = np.argsort(ln_t)
    c = np.cumsum(s[o])
    return [math.exp(float(np.interp(q, c, ln_t[o]))) for q in (0.16, 0.5, 0.84)]


def by_date(P, front=rt.FLASH, dates=(5.2, 5.35, 5.5, 5.75, 6.0, 6.25, 6.5, 6.75, 7.0, 7.5, 8.0, 9.0, 10.0, 12.0, 15.0)):
    """What gas outside the bubbles has left at z = 4.2 and 5, by the redshift at
    which it was ionized."""
    L = P.weights(front)
    return dict(date=list(dates), T0={f"{z:g}": np.exp(np.interp(
        dates, DATE, np.einsum("fd,fd->d", L, P.dim[P.z.index(z)][0]))).tolist() for z in (4.2, 5.0)})


def _rates(task):
    """Rates and gas of a fit at the resolution of the fits."""
    parameter_set, Y, x, kw = task
    P = parcels(kw["family"])
    k = {n: v for n, v in kw.items() if n in ("quasars", "xi", "history")}
    u = rg.solution(sf._context(parameter_set)[0], Y, rt._short_x(x), k, sf.FIT_RESOLUTION)
    m = mix_of(P, x, u.reionization, kw.get("one", False), kw.get("front"))
    return dict(gas=gas_record(P, m), rates=rt.rates_record(u, P.gas(*m)))


# -- the check -------------------------------------------------------------------------------
FRONT_HELD = (1.2, 1.5, 1.75, 2.25, 2.5, 3.0)
HARD = (100.0, 300.0)              # other divisions between bubbles and space


def ladder(P, rei, front_table, last):
    """The gas of one reionization, step by step from the last study's."""
    w, he = P.shares(rei.x_HI), rei.Q_HeIII
    rows = {"all light on the helium": last["own_gas"]}
    for n, m in (("only hard light outside the bubbles", (w, None, rt.FLASH)),
                 ("bubbles as counted", (w, he, rt.FLASH)),
                 ("fronts as fast as in the box", (w, he, front_table))):
        rows[n] = gas_record(P, m)
    return rows


def low_redshift(low, P, rei, front=rt.FLASH):
    """The mix after the range of the fit, where helium is ionized, and all of
    it beside every measured temperature."""
    m, rows = (low.shares(rei.x_HI), rei.Q_HeIII, front), []
    gas, L = low.gas(*m), low.weights(front)
    for j, z in enumerate(low.z):
        rows.append(dict(z=z, T0=gas[z][0], gamma=gas[z][1], helium=rei.Q_HeIII(z),
                         spread=spread(*low.patches(j, m[0], m[1], L)[:2])))
    every = {**P.gas(P.shares(rei.x_HI), rei.Q_HeIII, front), **gas}
    return dict(rows=rows, sets=temperature_data([dict(z=z, T0=t, gamma=g) for z, (t, g) in every.items()]))


def check(workers=1, cache=None):
    from concurrent.futures import ProcessPoolExecutor
    import camb
    import scipy
    p = sf.get_parameters(sf.PARAMETER_SET)
    base, _ = sf._context(sf.PARAMETER_SET)
    last = read(Path(__file__).resolve().parents[1] / "runs" / LAST)
    Y, before = last["helium_mass_fraction"], last["fit"]
    still = {NAMES.index(n): v for n, v in before["fixed"].items()}
    history = last["histories"]["box"]
    plain = dict(quasars="kulkarni2019_m21", xi=XI, history=[list(v) for v in history["history"]])
    t0 = time.time()

    def say(text):
        print(f"{time.time() - t0:.0f} s: {text}", flush=True)

    rec = Recombination(base.bg, helium_fraction=Y)
    res = dict(solver=SOLVER_VERSION, parameter_set=p.name, helium_mass_fraction=Y,
               environment=dict(python=platform.python_version(), platform=platform.platform(),
                                camb=camb.__version__, numpy=np.__version__, scipy=scipy.__version__),
               fit_resolution=sf.FIT_RESOLUTION, fit_z_min=hf.Z_MIN, parameters=list(NAMES), xi=XI)

    # the parcels, and the box of the last fit with its dates
    x_last = rt._short_x(rt.xs(before))
    u = rs_background(base, Y, x_last, plain)
    index = before["x"]["quasar_index"]
    todo, parts = [], {}
    for name, hard, zs, fronts, z_he in [("main", E_HARD, Z_AT, FRONT_EV, Z_HELIUM),
                                         ("low", E_HARD, Z_LOW, FRONT_EV[MAIN:MAIN + 1], Z_HELIUM_LOW)] + [
            (f"{h:g}", h, Z_AT, FRONT_EV[MAIN:MAIN + 1], Z_HELIUM) for h in HARD]:
        heat, soft = bubble_heat(index, hard)
        table, dim = light_table(u, hard)
        tasks = parcel_tasks(sf.PARAMETER_SET, Y, table, dim, heat, zs, fronts, z_he)
        parts[name] = (len(todo), tasks, soft)
        todo += tasks
        if name == "main":
            res["light"] = dict(table=table, hard=dim, E_hard=E_HARD, heat_ev=heat, soft=soft)
    rows = iz.mean_rows(base, Y, x_last, plain)
    boxes = [t for o in (iz.MAIN, iz.COARSE)
             for t in iz.box_tasks(sf.PARAMETER_SET, Y, rows, dict(o, dates=True), iz.SEEDS[:1])]
    done = hf.fit_all(boxes + todo, workers, cache, run=_piece)
    dates, done = done[:len(boxes)], done[len(boxes):]
    say(f"{len(todo)} parcels")
    fams = {n: family(t, done[i:i + len(t)], soft, rec.fHe, Y) for n, (i, t, soft) in parts.items()}
    fam, P = fams["main"], parcels(fams["main"])
    res["family"], res["family_low"] = fam, fams["low"]
    front_table = [[f["z"], f["T"]] for f in dates[0]["fronts"]]
    res["dates_box"] = dict(main=dates[0], coarse={k: v for k, v in dates[1].items() if k != "plane"})
    u = rg.solution(base, Y, x_last, plain, sf.FIT_RESOLUTION)
    res["steps"] = ladder(P, u.reionization, front_table, last)
    say("dates box, own T0(5) %.0f K, before %.0f" % (res["steps"]["bubbles as counted"]["T0"]["5"], last["own_gas"]["T0"]["5"]))
    kw = dict(plain, family=fam)

    def task(x, fixed, **k):
        return sf.PARAMETER_SET, Y, tuple(map(float, x)), dict(fixed), dict(kw, **k)

    def many(tasks, label):
        fits = hf.fit_all(tasks, workers, cache, run=_run)
        say(f"{label}, {len(fits)} fits, lowest chi2 {min(f['chi2_total'] for f in fits):.3f}")
        return fits

    def short(f, t):
        out = dict(hf._brief(f), **hf.physical(f))
        out["fixed"] = {space_of(t[4])[0][i]: v for i, v in t[3].items()}
        out["settings"] = dict({k: v for k, v in t[4].items() if k not in ("history", "family")}, history="box",
                               family="family")
        return out

    # the fits
    held = {**still, I_FRONT: FRONT}
    x_prev = x_last + (FRONT,)
    begin = {"from the last fit": x_prev, "from few early photons": x_prev[:I_K] + (0.5,) + x_prev[I_K + 1:],
             "from many early photons": x_prev[:I_K] + (3.0,) + x_prev[I_K + 1:]}
    tasks = [task(x, held) for x in begin.values()]
    one = x_last + (before["x"]["gas_redshift"],)
    variants = {
        "one gas, one date": (one, still, dict(one=True)),
        "front temperature free": (x_prev, still, {}),
        "fronts as fast as in the box": (x_prev, held, dict(front=front_table)),
        "without Boera et al. 2019": (x_prev, held, dict(temperatures=("Becker2011", "Gaikwad2020"))),
        "no measured temperatures": (x_prev, held, dict(temperatures=())),
        "temperature and smoothing": (x_prev, held, dict(joint=True)),
        "one gas, temperature and smoothing": (one, still, dict(one=True, joint=True)),
    }
    vt = [task(x, f, **k) for x, f, k in variants.values()]
    ht = [task(x_prev[:-1] + (v,), {**still, I_FRONT: v}) for v in FRONT_HELD]
    fits = many(tasks + vt + ht, "starts, variants and fronts held")
    starts, vfits, hfits = fits[:len(tasks)], fits[len(tasks):-len(ht)], fits[-len(ht):]
    lowest = lambda fs: min(fs, key=lambda f: f["chi2_total"])
    best = lowest(starts)
    names_free, cov = gc._curvature(task(xs(best), held), residuals, SPACE)
    points = gc.profile_starts(xs(best), names_free, cov, ("kappa",), SPACE)
    prof = many([task(x, {**held, NAMES.index(n): v}) for n, v, x in points], "profile")
    cand = lowest([best] + prof)
    if cand is not best:
        best = lowest([many([task(xs(cand), held)], "polish")[0], cand])
        best = dict(best, n_free=len(NAMES) - len(held), fixed={NAMES[i]: v for i, v in held.items()})
    res["starts"] = [short(f, t) for f, t in zip(starts, tasks)]
    res["fit"] = dict(best, **hf.physical(best), settings=short(best, tasks[0])["settings"])
    res["histories"] = {"box": history}
    res["parabolic_errors"] = {NAMES[i]: math.sqrt(cov[j, j]) for j, i in enumerate(names_free)}
    pts = sorted([(v, f) for (_, v, _), f in zip(points, prof)] + [(best["x"]["kappa"], best)], key=lambda t: t[0])
    free = vfits[list(variants).index("front temperature free")]
    fronts = sorted([(v, f) for v, f in zip(FRONT_HELD, hfits)] + [(FRONT, best), (free["x"]["front_temperature"], free)],
                    key=lambda t: t[0])
    res["profiles"] = {n: dict(points=[dict(value=v, chi2_total=f["chi2_total"], x=f["x"]) for v, f in q],
                               interval_68=sf.interval([(v, f["chi2_total"]) for v, f in q], b["x"][n], b["chi2_total"],
                                                       parabolic=True))
                       for n, q, b in (("kappa", pts, best), ("front_temperature", fronts, free))}
    xm = xs(best)
    done = [(xm, kw), (x_prev, kw)] + [(xs(f), t[4]) for f, t in zip(vfits + hfits, vt + ht)]
    with ProcessPoolExecutor(max_workers=max(1, workers)) as ex:
        records = list(ex.map(_rates, [(sf.PARAMETER_SET, Y, x, k) for x, k in done]))
        when = list(ex.map(pc._dates, [(sf.PARAMETER_SET, Y, rt._short_x(x), plain) for x, _ in done]))
    more = [dict(r, when=d) for r, d in zip(records, when)]
    res["ladder"] = {"one gas, last study": dict(last["ladder"]["one gas"]),
                     "own gas, last study": dict(last["variants"]["gas heated by the model's own reionization"]),
                     "own mix, sources of the last study": more[1],
                     "own mix": dict(short(best, tasks[0]), **more[0])}
    res["variants"] = {n: dict(short(f, t), **m) for n, f, t, m in zip(variants, vfits, vt, more[2:])}
    res["held"] = {f"{v:g}": dict(short(f, t), **m) for v, f, t, m in zip(FRONT_HELD, hfits, ht, more[2 + len(variants):])}
    say("rates and dates")

    # the box with the new sources, and the model at full resolution
    boxes = [t for o, seeds in ((dict(iz.MAIN, slices=True), iz.SEEDS[:1]), (iz.MAIN, iz.SEEDS[1:]))
             for t in iz.box_tasks(sf.PARAMETER_SET, Y, iz.mean_rows(base, Y, rt._short_x(xm), plain), o, seeds)]
    runs = hf.fit_all(boxes, workers, cache, run=iz._box)
    box = iz.average(runs)
    res["box"] = dict(radius_cmpc=box["radius_cmpc"], history=box["history"], dates=box["dates"],
                      neutral=box["neutral"], used=dict(radius_cmpc=history["radius_cmpc"], history=history["history"]),
                      planes=dict(size=iz.MAIN["size"], cells=iz.MAIN["cells"], planes=runs[0]["planes"]))
    say("box %.2f Mpc, used %.2f" % (box["radius_cmpc"], history["radius_cmpc"]))
    y = rt._short_x(xm)
    u = rs_background(base, Y, y, plain)                      # do the parcels change with the new light?
    heat, soft = bubble_heat(best["x"]["quasar_index"])
    again = parcel_tasks(sf.PARAMETER_SET, Y, *light_table(u), heat, Z_AT, FRONT_EV[MAIN:MAIN + 1])
    with ProcessPoolExecutor(max_workers=max(1, workers)) as ex:
        full = ex.submit(pc._full, (sf.PARAMETER_SET, Y, y, "own mix", plain))
        numerics = ex.map(pc._numerics, [(sf.PARAMETER_SET, Y, y, plain, r) for r in (210, 140, 70)])
        new = family(again, list(ex.map(_parcel, again)), soft, rec.fHe, Y)
        res["numerics"], res["models"] = list(numerics), {"own mix": full.result()}
    u = rg.solution(base, Y, y, plain)
    rei, mine = u.reionization, mix_of(P, xm, u.reionization)
    res["rates"] = dict(rt.rates_record(u, P.gas(*mine)), at={f"{z:g}": 1e12 * u.rates(z)["Gamma_HI"]
                                                              for z in (4.8, 5.0, 5.1, 5.5, 6.0)})
    res["own_gas"] = gas_record(P, mine)
    res["own_gas_new_light"] = gas_record(Parcels(new), mine)
    res["low"], res["by_date"] = low_redshift(Parcels(fams["low"]), P, rei), by_date(P)
    res["limits"] = [dict(z=z, value=v, sigma=e, kind=k, source=n, model=u.x_HI(z)) for z, v, e, k, n in iz.LIMITS]
    res["choices"] = choices(base.bg, rec, P, fams, rei, history["history"], front_table)
    res["published"] = published()
    say("full-resolution model")
    return res


def rs_background(base, Y, x, kw):
    """The model's background down to z = 0 at the resolution of the fits."""
    late = pc.answer(base, Y, x, kw["xi"], kw["quasars"], pc._uv(kw), resolution=sf.FIT_RESOLUTION)[0]
    return rs.background(base, Y, x, kw["quasars"], clouds=sc.clouds(x[:len(sc.NAMES)]), z_min=0.0,
                         absorber_late=late, resolution=sf.FIT_RESOLUTION, **pc._uv(kw))[2]


def choices(bg, rec, P, fams, rei, levels, front_table):
    """The gas of the fitted reionization with other choices, without a new fit."""
    w, he = P.shares(rei.x_HI), rei.Q_HeIII
    x, m = zip(*sorted((r[0], r[2]) for r in levels))                  # neutral share by volume, and by mass
    by_mass = lambda z: float(np.interp(rei.x_HI(z), (0.0,) + x, (0.0,) + m))
    out = {"main": gas_record(P, (w, he, rt.FLASH)), "without bubbles": gas_record(P, (w, None, rt.FLASH)),
           "dates by mass": gas_record(P, (P.shares(by_mass), he, rt.FLASH)),
           "fronts as fast as in the box": gas_record(P, (w, he, front_table))}
    for h in HARD:
        Q = Parcels(fams[f"{h:g}"])
        out[f"bubbles take up to {h:g} eV"] = gas_record(Q, (w, he, rt.FLASH))
    L, see = P.weights(rt.FLASH), []
    for z, f in ((4.2, 0.367), (4.6, 0.294), (5.0, rt.BOSMAN[0][1])):      # Becker et al. 2013; Bosman et al. 2022
        see.append(seen(bg, rec, z, f, *P.patches(P.z.index(z), w, he, L)))
    return dict(rows=out, seen=see)


def settings(r, f):
    """The options of residuals for a stored fit."""
    k = dict(f["settings"], family=r["family"])
    k["history"] = tuple(map(tuple, r["histories"][k["history"]]["history"]))
    if "temperatures" in k:
        k["temperatures"] = tuple(k["temperatures"])
    return k


def replay(out, rtol=1e-6):
    """Recompute the pulls at the stored fit and three of its parcels, and compare."""
    r = read(Path(out) / "gas_mix_check.json")
    base, p = sf._context(r["parameter_set"])
    f, last, Y = r["fit"], read(Path(out) / LAST), r["helium_mass_fraction"]
    if r["histories"]["box"] != last["histories"]["box"]:
        raise ValueError("the islands of the fit are not those of rate_temperature_check")
    fam, light = r["family"], r["light"]
    rt._close([light["heat_ev"], light["soft"]], list(bubble_heat(last["fit"]["x"]["quasar_index"])), "light", 1e-9)
    rt._close(r["published"], published(), "published", 1e-12)
    i, zg = MAIN, Z_GAS.index(7.2)
    cases = [(fam["dim"][i][zg], 7.2, None)] + [(b, b["z_gas"], b["z_helium"]) for b in fam["bubbles"][i]
                                               if (b["z_gas"], b["z_helium"]) in ((7.6, 4.55),)]
    for stored, z_gas, z_he in cases:
        now = _parcel((r["parameter_set"], Y, [z_gas, FRONT_EV[i], z_he, light["heat_ev"], *fam["z"]], {}, light))
        rt._close(stored["rows"], now["rows"], f"parcel {z_gas} {z_he}", 1e-5)
    got = residuals(base, Y, p, xs(f), **settings(r, f))
    if {k: len(v) for k, v in got.items()} != {k: len(v) for k, v in f["pulls"].items()}:
        raise ValueError("gas mix mismatch in the data sets")
    for k, vals in got.items():
        for j, (a, c) in enumerate(zip(vals, f["pulls"][k])):
            if not math.isclose(a, c, rel_tol=rtol, abs_tol=1e-6):
                raise ValueError(f"gas mix mismatch at {k}[{j}] ({a} vs {c})")
    others = [s["chi2_total"] for s in r["starts"]] + [q["chi2_total"] for q in r["profiles"]["kappa"]["points"]]
    if f["chi2_total"] > min(others) + 1e-9:
        raise ValueError("the stored fit is not the lowest chi2 found")


def report(res):
    two = lambda v: [round(q, 2) for q in v]
    t = lambda g: {k: round(v) for k, v in g["T0"].items() if k in ("3.98", "4.2", "4.6", "5", "5.4", "6")}
    print("light on helium: %.1f eV in a bubble, share %.3f" % (res["light"]["heat_ev"], res["light"]["soft"]))
    print("behind the fronts", [[round(r["front"]) for r in d][::4] for d in res["family"]["dim"]])
    for n, b in res["dates_box"].items():
        print("dates box %s: end %.2f, by volume %.2f, by mass %.2f, at mean density %.2f, per ln density %.2f (sd %.2f)" % (
            n, *(b[k] for k in ("end", "date_by_volume", "date_by_mass", "date_at_mean_density", "date_per_ln_density",
                                "sd_ln_density"))))
        for f in b["fronts"]:
            print("    z %.2f share %.3f speed" % (f["z"], f["share"]), [round(v) for v in f["speed"]], "T %.0f" % f["T"])

    def gas(n, g):
        print("  %-44s" % n, t(g), "chi2 %.2f of %d" % (g["chi2"], g["n"]), two(g["pulls_T"]),
              "u0 %s joint %s" % (two(g["heat"]), two(g["joint"])) if "heat" in g else "",
              [round(v) for v in g["spread"]["5"]] if "spread" in g else "")
    print("one reionization, step by step")
    for n, g in res["steps"].items():
        gas(n, g)

    def line(label, f):
        if "chi2_total" in f:
            print(label, "chi2 %.2f (%d, %d free)" % (f["chi2_total"], f["n_data"], f["n_free"]),
                  {k: round(f[k], 3) for k in ("f6", "kappa", "quasar_scale", "quasar_index")},
                  "f3 %.3f" % f["escape_fraction_at"]["3"], {k: round(v, 2) for k, v in f["chi2"].items()}, f["at_bound"],
                  {k: round(v, 3) for k, v in f["x"].items() if k in ("front_temperature", "gas_redshift")})
        d = f["when"]
        print("    dates", {k: v and round(v, 2) for k, v in d["dates"].items()}, "tau %.4f" % d["tau"],
              {k: round(v, 3) for k, v in d["gamma12"].items()}, "paths", [round(q["model"], 2) for q in d["paths"]])
        if "rates" in f:
            r = f["rates"]
            gas("  gas", f["gas"])
            print("    late", two(r["model_over_measured"]), "mean %.3f shift %.2f chi2 %.2f" % (
                r["mean_ratio"], r["common_shift"], r["chi2"]))
            e = r["early"]["davies2024"]
            print("    early", two(e["model_over_measured"]), "chi2 %.2f" % e["chi2"])
    for group in ("ladder", "variants", "held"):
        for n, f in res[group].items():
            line(n, f)
    print("starts", [round(s["chi2_total"], 3) for s in res["starts"]])
    print("errors", {k: round(v, 3) for k, v in res["parabolic_errors"].items()})
    for n, q in res["profiles"].items():
        print(n, [(round(v["value"], 3), round(v["chi2_total"], 2)) for v in q["points"]], q["interval_68"])
    b = res["box"]
    print("box R %.2f used %.2f" % (b["radius_cmpc"], b["used"]["radius_cmpc"]), b["dates"])
    for r in res["numerics"]:
        print("resolution", r["resolution"], r["dates"], r["gamma12"])
    r = res["rates"]
    print("rates", two(r["model"]), two(r["measured"]), two(r["model_over_measured"]), r["mean_ratio"],
          r["mean_ratio_z_above_4p3"], r["at"])
    gas("own gas, full resolution", res["own_gas"])
    gas("parcels with the new light", res["own_gas_new_light"])
    print("ionized at", res["by_date"]["date"], {k: [round(q) for q in v] for k, v in res["by_date"]["T0"].items()})
    print("other choices")
    for n, g in res["choices"]["rows"].items():
        gas(n, g)
    for s in res["choices"]["seen"]:
        print("    seen", {k: round(v, 3) for k, v in s.items()})
    print("low redshift", [(q["z"], round(q["T0"]), round(q["gamma"], 2), round(q["helium"], 2)) for q in res["low"]["rows"]])
    for n, s in res["low"]["sets"].items():
        print("    %-14s chi2 %.1f of %d, slopes %.1f, ratio %.3f" % (n, s["chi2_T0"], s["n"], s["chi2_gamma"], s["mean_ratio_T0"]),
              two([r["pull_T0"] for r in s["rows"]]))
    for r in res["limits"]:
        print("    z %.2f %s %.3f +- %.3f model %.4f" % tuple(r[k] for k in ("z", "kind", "value", "sigma", "model")),
              r["source"])
    m = res["models"]["own mix"]
    print("dates", m["dates"], "per hydrogen", m["photons_counted"]["emitted_per_hydrogen"])
    pc.ep.report_model(m)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("runs"))
    ap.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1),
                    help="processes for the fits and boxes (default: up to 4)")
    ap.add_argument("--cache", type=Path,
                    help="keep finished fits and boxes in this file and continue from it after an interruption")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    res = check(max(1, args.workers), args.cache)
    write(args.out / "gas_mix_check.json", res)
    report(res)
    print(f"{time.time() - t0:.0f} s with {args.workers} workers")


if __name__ == "__main__":
    main()
