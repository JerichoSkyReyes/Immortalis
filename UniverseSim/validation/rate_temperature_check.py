"""Why do two studies of the same quasar spectra give different ionization rates?

Gaikwad et al. 2023 and Bosman et al. 2022 use the same spectra. At z = 5.0-5.2
the second need 1.3-1.5 times as much ionizing light. Both agree on how much
light the hydrogen absorbs. They differ in the gas they assume: hot gas
recombines more slowly, holds fewer neutral atoms, and needs less light to look
the same. This check asks how much of the difference that explains, and then
puts every rate of the model's fit on one gas temperature.

  same gas    the rates of six studies at z = 5.0, and of the four with the
              same spectra at 5.0-5.2, as published and brought to one gas with
              the scaling of Becker & Bolton 2013 (BB13)
  one box     Davies et al. 2024 ran one simulation and one set of spectra with
              five temperatures: the scaling against their rates
  own sum     the same response from recombination alone: a published
              distribution of gas densities, and no simulation
  gas         our own gas, ionized at once at a redshift z_gas and heated to
              20,000 K, against the measured temperatures at z = 4.2-5.8
  fits        the rates above z = 4.3 all belong to one gas, whose z_gas is
              fitted to the measured temperatures along with the rest. BB13's
              rates there assumed cool gas and Gaikwad et al.'s warm gas, and
              the fits before this one mixed the two.
  variants    the gas held cool or warm, gas heated by the model's own
              reionization, one set of temperatures left out, and Gaikwad et
              al.'s rates in place of Davies et al.'s

    python -m validation.rate_temperature_check --cache FILE    # 4 workers

RATE_TEMPERATURE.md holds the results.
"""
import argparse
import math
import os
from pathlib import Path
import platform
import time

import numpy as np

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
from . import small_cloud_check as sc
from . import source_fit_check as sf
from .igm_check import T0_DATA
from .qualification import read, write
from .uv_background_check import BB13_GAMMA, GAIKWAD2023

LAST = "rate_gap_check.json"
_LN10 = math.log(10.0)

# -- the studies -------------------------------------------------------------------
# Gas that each study gives its simulation: (z, T0 [K], gamma).
# Bolton et al. 2017 (arXiv:1605.03462), Fig. 1, run 40-2048 of Sherwood, which
# Bosman et al. 2022 use with its own gas. Read from the curves in the PDF.
SHERWOOD_GAS = ((4.4, 8170, 1.476), (4.7, 7720, 1.493), (5.0, 7500, 1.516), (5.3, 7410, 1.530))
# Gaikwad et al. 2023 (arXiv:2304.02038), the line of default values in their
# figure of the assumed gas, read from the PDF.
GAIKWAD_GAS = ((4.0, 9370, 1.49), (4.4, 9600, 1.42), (5.0, 10000, 1.33), (5.2, 10500, 1.25), (5.4, 11000, 1.20),
               (5.6, 10500, 1.28), (5.8, 12000, 1.04), (6.0, 12500, 1.00))
# D'Aloisio et al. 2018 (arXiv:1611.02711), Fig. 13, solid curves at z = 5.0.
DALOISIO_GAS = ((4.8, 8590, 1.468), (5.0, 8875, 1.441))
# Davies et al. 2024 (arXiv:2312.08464): the gas of their Fig. 1 and the rates
# of their Fig. 6 [1e-12/s] at z = 5.0-6.1 for gas ionized at the redshift in
# the first column. The first is the simulation's own gas, which Bosman et al.
# 2022 use with the same simulation, Nyx. Curves of 12 points, read from the PDF.
DAVIES_Z = tuple(round(5.0 + 0.1 * i, 1) for i in range(12))
DAVIES = {
    15.0: ((6909, 6934, 6957, 6979, 7000, 7020, 7038, 7055, 7071, 7086, 7099, 7112),
           (1.552, 1.551, 1.551, 1.550, 1.550, 1.550, 1.549, 1.549, 1.549, 1.548, 1.548, 1.548),
           (0.780, 0.786, 0.761, 0.755, 0.696, 0.623, 0.583, 0.461, 0.387, 0.358, 0.337, 0.312)),
    7.7: ((8445, 8606, 8776, 8957, 9148, 9353, 9571, 9804, 10052, 10318, 10602, 10905),
          (1.402, 1.391, 1.378, 1.366, 1.352, 1.338, 1.324, 1.309, 1.294, 1.278, 1.262, 1.246),
          (0.665, 0.653, 0.617, 0.568, 0.508, 0.435, 0.395, 0.294, 0.240, 0.215, 0.195, 0.172)),
    7.2: ((9304, 9534, 9777, 10036, 10313, 10606, 10919, 11252, 11607, 11988, 12392, 12823),
          (1.340, 1.326, 1.311, 1.296, 1.280, 1.264, 1.248, 1.232, 1.215, 1.199, 1.182, 1.166),
          (0.599, 0.582, 0.547, 0.503, 0.447, 0.381, 0.343, 0.255, 0.208, 0.185, 0.167, 0.147)),
    6.7: ((10559, 10883, 11227, 11593, 11982, 12395, 12834, 13302, 13799, 14329, 14892, 15491),
          (1.268, 1.252, 1.235, 1.219, 1.202, 1.185, 1.169, 1.152, 1.136, 1.119, 1.103, 1.087),
          (0.528, 0.512, 0.478, 0.439, 0.388, 0.328, 0.296, 0.219, 0.178, 0.157, 0.143, 0.125)),
    6.2: ((12347, 12797, 13274, 13781, 14318, 14888, 15494, 16136, 16818, 17542, 18311, 19129),
          (1.189, 1.173, 1.156, 1.139, 1.123, 1.106, 1.090, 1.074, 1.058, 1.043, 1.028, 1.014),
          (0.458, 0.442, 0.411, 0.378, 0.332, 0.280, 0.250, 0.185, 0.151, 0.134, 0.123, 0.107))}
# Their Table 1: the statistical error (-, +) of the rates for z_gas = 7.2, and
# the factor that a light field tied to the gas density asks for on top.
DAVIES_ERROR = ((.031, .035), (.024, .028), (.023, .022), (.021, .024), (.024, .025), (.017, .019),
                (.021, .024), (.016, .019), (.019, .021), (.020, .021), (.029, .032), (.039, .055))
DAVIES_TIED = (1.034, 1.043, 1.035, 1.066, 1.135, 1.103, 1.137, 1.139, 1.161, 1.125, 1.195, 1.229)
JEANS_DEX = 0.03                   # their error for the smoothing by gas pressure
# Bosman et al. 2022 (arXiv:2108.03699), Table 5, at the mean transmissions of
# Table 4: (z, transmission, rate with Sherwood, rate with Nyx).
BOSMAN = ((5.0, 0.1581, 0.785, 0.734), (5.1, 0.1428, 0.757, 0.692), (5.2, 0.1222, 0.739, 0.662))
# Neutral hydrogen per hydrogen atom [1e-5] that each study finds at z = 5.0,
# 5.1, 5.2: Gaikwad et al.'s Table 3, Bosman et al.'s Table 5 with Nyx.
NEUTRAL = {"Gaikwad et al. 2023": (2.267, 2.668, 2.758), "Bosman et al. 2022, Nyx": (2.446, 2.651, 2.988)}
COMMON = DAVIES_Z.index(5.0)       # the gas to which all are brought: Davies et al.'s for 7.2


def at(rows, z):
    """(T0, gamma) on straight lines in ln T0 and gamma."""
    x = [r[0] for r in rows]
    return (math.exp(float(np.interp(z, x, [math.log(r[1]) for r in rows]))),
            float(np.interp(z, x, [r[2] for r in rows])))


def davies_gas(which, z):
    t, g, _ = DAVIES[which]
    return at([(a, b, c) for a, b, c in zip(DAVIES_Z, t, g)], z)


def log_scaling(gas, z=5.0):
    """ln of BB13's scaling of the rate with the gas (their Fig. A1), up to a
    constant. They measure the temperature at the density of Becker et al. 2011."""
    T0, g = gas
    d = gc.BECKER2011[-1][1] if z > 4.6 else float(np.interp(z, *zip(*[r[:2] for r in gc.BECKER2011])))
    return float(gc._scale(z, 2)) * math.log(T0 * d ** (g - 1.0)) + float(gc._scale(z, 3)) * g


def becker_gas():
    """BB13's own gas at z = 4.8: Becker et al. 2011 with gamma = 1.4."""
    _, d, T, _ = gc.BECKER2011[-1]
    return T / d ** 0.4, 1.4


def studies():
    """Each study's rates as published and on the common gas."""
    rows = []
    for i, (z, f, sherwood, nyx) in enumerate(BOSMAN):
        tau = -math.log(f)
        ref = davies_gas(7.2, z)
        lines = [("Bosman et al. 2022, Sherwood", sherwood, at(SHERWOOD_GAS, z), True),
                 ("Bosman et al. 2022, Nyx", nyx, davies_gas(15.0, z), True),
                 ("Davies et al. 2024, Nyx", DAVIES[7.2][2][i], ref, True),
                 ("Gaikwad et al. 2023", dict((r[0], r[1][0]) for r in GAIKWAD2023)[z], at(GAIKWAD_GAS, z), True)]
        if z == 5.0:
            other = 0.53 * (tau / -math.log(0.14)) ** float(gc._scale(z, 1))
            lines += [("D'Aloisio et al. 2018", other, at(DALOISIO_GAS, z), False),
                      ("Becker & Bolton 2013, carried on", rg.bb13_rate(z, tau), becker_gas(), False)]
        for name, rate, gas, same in lines:
            rows.append(dict(z=z, study=name, rate=rate, T0=gas[0], gamma=gas[1], same_spectra=same,
                             on_common=rate * math.exp(log_scaling(ref) - log_scaling(gas))))
    out = dict(rows=rows, neutral_1e5={k: list(v) for k, v in NEUTRAL.items()}, spread={}, pairs=[])
    for label, sel in (("six studies, z = 5.0", lambda r: r["z"] == 5.0),
                       ("same spectra, z = 5.0", lambda r: r["z"] == 5.0 and r["same_spectra"]),
                       ("same spectra, z = 5.1", lambda r: r["z"] == 5.1),
                       ("same spectra, z = 5.2", lambda r: r["z"] == 5.2)):
        v = [r for r in rows if sel(r)]
        out["spread"][label] = {k: dict(sd_ln=float(np.std([math.log(r[k]) for r in v], ddof=1)),
                                        largest_over_smallest=max(r[k] for r in v) / min(r[k] for r in v))
                                for k in ("rate", "on_common")}
    for z, *_ in BOSMAN:
        r = {q["study"]: q for q in rows if q["z"] == z}
        for a in ("Bosman et al. 2022, Sherwood", "Bosman et al. 2022, Nyx"):
            for b in ("Gaikwad et al. 2023", "Davies et al. 2024, Nyx"):
                whole, left = (math.log(r[a][k] / r[b][k]) for k in ("rate", "on_common"))
                out["pairs"].append(dict(z=z, high=a, low=b, ratio=math.exp(whole), ratio_on_common=math.exp(left),
                                         explained=1.0 - left / whole))
    return out


# -- the response to the temperature -------------------------------------------------
def one_box():
    """Davies et al.'s five rates over that for 7.2, beside BB13's scaling."""
    out = []
    for i, z in enumerate(DAVIES_Z):
        ref = davies_gas(7.2, z)
        out.append(dict(z=z, rows=[dict(
            z_gas=k, T0=t[i], gamma=g[i], rate=r[i], ratio=r[i] / DAVIES[7.2][2][i],
            scaling=math.exp(log_scaling((t[i], g[i])) - log_scaling(ref))) for k, (t, g, r) in DAVIES.items()]))
    return out


def density_distribution(z, n=20001):
    """Volume-weighted distribution of the gas density Delta of Miralda-Escude,
    Haehnelt & Rees 2000 (arXiv:astro-ph/9812306), Eq. 4 and Table 1, with
    delta_0 = 7.61 / (1 + z) as they carry it on; the norm and C_0 follow from
    volume and mass. Returns Delta, its weights, the norm and C_0."""
    from scipy.optimize import brentq
    d0, beta = 7.61 / (1.0 + z), float(np.interp(z, (2.0, 3.0, 4.0, 6.0), (2.23, 2.35, 2.48, 2.50)))
    x = np.linspace(math.log(1e-3), math.log(1e5), n)
    D, h = np.exp(x), x[1] - x[0]
    P = lambda c: np.exp(-(D ** (-2.0 / 3.0) - c) ** 2 / (2.0 * (2.0 * d0 / 3.0) ** 2) + (1.0 - beta) * x) * h
    c = brentq(lambda c: float((P(c) * D).sum() / P(c).sum()) - 1.0, 0.2, 1.3, xtol=1e-10)
    w = P(c)
    return D, w / w.sum(), 1.0 / float(w.sum()), c


def forest_rate(bg, rec, z, transmission, gas):
    """The rate [1e-12/s] at which gas with that distribution lets through the
    measured share of the light: photoionization against recombination, each
    density on its own, with neither gas motions nor line widths."""
    from scipy.optimize import brentq
    T0, g = gas
    D, w, _, _ = density_distribution(z)
    t = np.geomspace(1e3, 3e5, 120)
    alpha = np.interp(np.log(np.clip(T0 * D ** (g - 1.0), 1e3, 3e5)), np.log(t),
                      [rate_coefficients(v)["alpha_HII"] for v in t])
    n = rec.n_H0 * 1e-6 * (1.0 + z) ** 3
    sigma = math.pi * 4.80320e-10 ** 2 / (9.10938e-28 * 2.99792458e10) * 0.4164 * 1215.67e-8
    tau = sigma / bg.H(1.0 / (1.0 + z)) * n ** 2 * D ** 2 * (1.0 + rec.fHe) * alpha * 1e12
    return math.exp(brentq(lambda q: float(w @ np.exp(-tau * math.exp(-q))) - transmission, -8.0, 8.0, xtol=1e-10))


def own_sum(bg, rec):
    """The response at z = 5 for Davies et al.'s five gases and Gaikwad et al.'s."""
    z, f = BOSMAN[0][:2]
    gases = {**{f"{k:g}": davies_gas(k, z) for k in DAVIES}, "Gaikwad et al. 2023": at(GAIKWAD_GAS, z),
             "Sherwood": at(SHERWOOD_GAS, z)}
    ref = forest_rate(bg, rec, z, f, gases["7.2"])
    e, r = 0.02, lambda a, b: math.log(forest_rate(bg, rec, z, f, (gases["7.2"][0] * math.exp(a), gases["7.2"][1] + b)))
    return dict(z=z, transmission=f, rate=ref,
                ratio={k: forest_rate(bg, rec, z, f, v) / ref for k, v in gases.items()},
                scaling={k: math.exp(log_scaling(v) - log_scaling(gases["7.2"])) for k, v in gases.items()},
                per_ln_T0=(r(e, 0.0) - r(-e, 0.0)) / (2 * e), per_gamma=(r(0.0, e) - r(0.0, -e)) / (2 * e),
                scaling_per_ln_T0=float(gc._scale(z, 2)),
                scaling_per_gamma=float(gc._scale(z, 3)) + float(gc._scale(z, 2)) * math.log(gc.BECKER2011[-1][1]))


# -- the gas -------------------------------------------------------------------------
FLASH = 20000.0                    # Davies et al. 2024; D'Aloisio et al. 2019 find 17,000-22,000 K
FLASH_EV = 5.27                    # heat per ionization in the burst that gives it
BURST = 0.02                       # width of the burst in redshift
Z_GAS = (5.2, 5.5, 5.8, 6.2, 6.5, 6.8, 7.2, 7.6, 8.0, 8.6, 9.5, 11.0, 13.0, 15.0)
Z_AT = (3.98, 4.2, 4.37, 4.6, 4.81, 4.9) + DAVIES_Z
SETTLE = 0.1                       # gas ionized later than this before z counts as just heated


def burst(table, z_gas):
    """A table of ultraviolet rates (uv_background.uvb_table) that starts at
    z_gas with a burst that ionizes the gas and heats it to FLASH."""
    lx = [math.log1p(r[0]) for r in table]
    end = z_gas - BURST
    low = [end] + [math.exp(float(np.interp(math.log1p(end), lx, [math.log(r[j]) for r in table])))
                   for j in range(1, 7)]
    low[1], low[2] = max(low[1], 2e-13), low[2] * max(1.0, 2e-13 / low[1])
    hot = [low[0] + 1e-4, low[1], low[1] * FLASH_EV, low[3], low[3] * FLASH_EV] + low[5:]
    return [list(r) for r in table if r[0] < end - 1e-6] + [low, hot, [z_gas] + hot[1:]]


def _family_row(task):
    parameter_set, Y, table, z_gas = task
    base, _ = sf._context(parameter_set)
    rec = Recombination(base.bg, helium_fraction=Y)
    zs = [z for z in Z_AT if z <= z_gas - SETTLE + 1e-9]
    out = thermal_state(base.bg, redshifts=zs, helium_fraction=Y, recombination=rec, uvb=burst(table, z_gas))
    peak = max(out["mean"].T(z_gas - 0.002 * i) for i in range(30))
    rows = {r["z"]: (r["T0"], r["gamma"]) for r in out["rows"]}
    return peak, [list(rows.get(z, (FLASH, 1.0))) for z in Z_AT]


def uvb(base, Y, x, kw):
    """The model's background down to z = 0 as a table of rates."""
    late = pc.answer(base, Y, x, kw["xi"], kw["quasars"], pc._uv(kw), resolution=sf.FIT_RESOLUTION)[0]
    u = rs.background(base, Y, x, kw["quasars"], clouds=sc.clouds(x[:len(sc.NAMES)]), z_min=0.0,
                      absorber_late=late, resolution=sf.FIT_RESOLUTION, **pc._uv(kw))[2]
    return [list(map(float, r)) for r in u.uvb_table()]


class Gas:
    """(T0, gamma) at Z_AT for gas ionized at z_gas, from the stored family:
    smooth in z_gas, and FLASH with gamma = 1 for gas ionized just before."""

    def __init__(self, family):
        from scipy.interpolate import PchipInterpolator
        F = np.array(family, dtype=float)                             # z_gas, z, (T0, gamma)
        zg = np.array(Z_GAS)
        self.of = []
        for j, z in enumerate(Z_AT):
            use = zg >= z + SETTLE - 1e-9
            self.of.append((PchipInterpolator(zg[use], np.log(F[use, j, 0])),
                            PchipInterpolator(zg[use], F[use, j, 1]), zg[use][0]))

    def row(self, j, z_gas):
        t, g, lo = self.of[j]
        if z_gas >= lo:
            return math.exp(float(t(z_gas))), float(g(z_gas))
        a = max(0.0, min(1.0, (z_gas - Z_AT[j]) / (lo - Z_AT[j])))    # on to the flash itself
        return (math.exp(a * float(t(lo)) + (1.0 - a) * math.log(FLASH)), 1.0 + a * (float(g(lo)) - 1.0))

    def one(self, z_gas):
        return {z: self.row(j, z_gas) for j, z in enumerate(Z_AT)}

    def patches(self, neutral):
        """Means of ln T0 and gamma over the ionized volume when each part of it
        was ionized at another time: neutral(z) is the neutral share."""
        edge = np.concatenate([np.arange(4.9, 8.0, 0.1), np.arange(8.0, 15.01, 0.5)])
        q = np.array([1.0 - neutral(float(z)) for z in edge])
        mid, d = 0.5 * (edge[1:] + edge[:-1]), np.maximum(q[:-1] - q[1:], 0.0)
        out = {}
        for j, z in enumerate(Z_AT):
            v = [(w, self.row(j, float(m))) for w, m in zip(d, mid) if m > z and w > 0.0]
            s = sum(w for w, _ in v)
            out[z] = (math.exp(sum(w * math.log(r[0]) for w, r in v) / s), sum(w * r[1] for w, r in v) / s)
        return out


# -- the measured temperatures -------------------------------------------------------
def _measured(name):
    if name == "Becker2011":                 # at the density where they measure it, with BB13's 2000 K
        return [(z, d, (T, e, e), None) for z, d, T, s in gc.BECKER2011[-2:]
                for e in (math.hypot(0.5 * s, gc.T_SYSTEMATIC),)]
    return [(z, 1.0, t, g) for z, t, g in T0_DATA[name]["rows"] if z > 4.1]


TEMPERATURES = ("Boera2019", "Becker2011", "Gaikwad2020")
MEASURED = {n: _measured(n) for n in TEMPERATURES + ("Walther2019",)}
# Irsic et al. 2024 (arXiv:2309.04533), Sect. IV: the same spectra as Boera et
# al. 2019, fitted again. Not used in a fit.
IRSIC2024 = ((4.2, 8000), (4.6, 7500), (5.0, 7800))


def temperature_pulls(gas, names=TEMPERATURES):
    """Pulls of the measured temperatures and slopes."""
    t, s = [], []
    for n in names:
        for z, d, (T, a, b), g in MEASURED[n]:
            T0, gamma = gas[z]
            t.append(sf._pull(T0 * d ** (gamma - 1.0), T, a, b))
            if g is not None:
                s.append(sf._pull(gamma, *g))
    return t, s


def best_gas(family, names=TEMPERATURES):
    """The z_gas that the temperatures alone prefer, with its 68% interval."""
    G, zs = Gas(family), np.arange(6.2, 15.001, 0.02)
    c = np.array([sum(v * v for p in temperature_pulls(G.one(float(z)), names) for v in p) for z in zs])
    i = int(c.argmin())
    ok = zs[c <= c[i] + 1.0]
    t, s = temperature_pulls(G.one(float(zs[i])), names)
    return dict(z_gas=float(zs[i]), interval_68=[float(ok[0]), float(ok[-1])], chi2=float(c[i]), n=len(t) + len(s),
                pulls_T=t, pulls_gamma=s, T0_at_5=G.one(float(zs[i]))[5.0][0], gamma_at_5=G.one(float(zs[i]))[5.0][1],
                T0_range_at_5=sorted(G.one(float(z))[5.0][0] for z in (ok[0], ok[-1])))


# -- the rates on one gas --------------------------------------------------------------
STUDIES = studies()
SIMULATION_DEX = STUDIES["spread"]["six studies, z = 5.0"]["on_common"]["sd_ln"] / _LN10


def _bb13_parts():
    """BB13's rates with the newer absorption (rate_gap_check); above z = 4.3 the
    errors of the temperature and of its slope with density leave them, because
    the gas is fitted, and one error of the simulation is shared by all."""
    move, cov, common = rg.rate_set("new")
    keep = np.diag([1.0] * 5 + [0.0] * 2)
    T = gc.temperature_covariance()
    cov = cov - T + keep @ T @ keep + SIMULATION_DEX ** 2
    common = {k: np.where(np.arange(7) < 5, v, np.array(rg.JEANS[k])) for k, v in common.items()}
    return move, cov, common


BB13_PARTS = _bb13_parts()


def bb13_move(gas):
    """Change of log10 of BB13's seven rates: the newer absorption, and the gas
    in place of Becker et al. 2011's at z = 4.37 and 4.81."""
    rows = [(T / d ** 0.4, 1.4) for _, d, T, _ in gc.BECKER2011[:-2]] + [gas[z] for z in (4.37, 4.81)]
    return BB13_PARTS[0] + np.array(gc.temperature_shift(rows))


def bb13_pulls(diff, gas):
    """As rate_gap_check.rate_pulls, for this gas."""
    _, cov, common = BB13_PARTS
    W, best = np.linalg.inv(np.linalg.cholesky(cov)), None
    d = W @ (np.asarray(diff, dtype=float) - bb13_move(gas))
    for side, sign in (("plus", 1.0), ("minus", -1.0)):
        k = W @ common[side]
        s = float(k @ d / (1.0 + k @ k))
        s = max(s, 0.0) if sign > 0 else min(s, 0.0)
        r = d - s * k
        chi2 = float(r @ r) + s * s
        if best is None or chi2 < best[0]:
            best = (chi2, [float(v) for v in r], s)
    return best[1], best[2]


def davies_rate(z, gas):
    """log10 of Davies et al.'s rate [1e-12/s] for this gas: straight lines in ln
    T0 through their five, half of the factor for light tied to the density, and
    BB13's scaling for what is left of the slope."""
    i = DAVIES_Z.index(z)
    p = sorted((math.log(t[i]), math.log(r[i]), g[i]) for t, g, r in DAVIES.values())
    x, y, g = (np.array(v) for v in zip(*p))
    lt = math.log(gas[0])
    j = int(np.clip(np.searchsorted(x, lt) - 1, 0, len(x) - 2))
    a = (lt - x[j]) / (x[j + 1] - x[j])
    slope = float(gc._scale(z, 3)) + float(gc._scale(z, 2)) * math.log(gc.BECKER2011[-1][1])
    v = y[j] + a * (y[j + 1] - y[j]) + slope * (gas[1] - (g[j] + a * (g[j + 1] - g[j])))
    return (v + 0.5 * math.log(DAVIES_TIED[i])) / _LN10


def gaikwad_rate(z, gas):
    """log10 of Gaikwad et al.'s rate [1e-12/s], brought to this gas by BB13's scaling."""
    rate = dict((r[0], r[1][0]) for r in GAIKWAD2023)[z]
    return math.log10(rate) + (log_scaling(gas) - log_scaling(at(GAIKWAD_GAS, z))) / _LN10


def two_analyses():
    """Gaikwad et al.'s and Davies et al.'s rates from the same spectra on one
    gas (z_gas = 7.2) at z = 5.0-6.0, the mean ratio, and the scatter of ln
    ratio from bin to bin: what the choice of method adds to each bin."""
    rows = []
    for z in DAVIES_Z[:11]:
        gas = davies_gas(7.2, z)
        a, b = 10.0 ** davies_rate(z, gas), 10.0 ** gaikwad_rate(z, gas)
        rows.append(dict(z=z, davies=a, gaikwad=b, ratio=b / a))
    q = np.log([r["ratio"] for r in rows])
    return dict(rows=rows, mean_ratio=float(math.exp(q.mean())), scatter_ln=float(q.std(ddof=1)))


TWO = two_analyses()


def _early_errors(zs, tied):
    """The whitening of the early rates and their errors in dex. Independent
    errors of the spectra and of the method, and shared ones of the gas
    pressure, the simulation and, with tied, half of the factor for light tied
    to density."""
    i = [min(max(int(round(10.0 * (z - 5.0))), 0), 11) for z in zs]
    own = [math.hypot(0.5 * sum(DAVIES_ERROR[k]) / DAVIES[7.2][2][k], TWO["scatter_ln"]) / _LN10 for k in i]
    cov = np.diag(np.square(own)) + JEANS_DEX ** 2 + SIMULATION_DEX ** 2
    if tied:
        t = np.array([0.5 * math.log10(DAVIES_TIED[k]) for k in i])
        cov = cov + np.outer(t, t)
    return np.linalg.inv(np.linalg.cholesky(cov)), [math.sqrt(v) for v in np.diag(cov)]


EARLY = {"davies2024": (DAVIES_Z, *_early_errors(DAVIES_Z, True)),
         "gaikwad2023": (tuple(r[0] for r in GAIKWAD2023), *_early_errors([r[0] for r in GAIKWAD2023], False))}


def early_rate(name, z, gas):
    """log10 of the rate that a study finds at z for this gas."""
    return {"davies2024": davies_rate, "gaikwad2023": gaikwad_rate}[name](z, gas)


def early_model(u, z):
    """The model's rate [1e-12/s] averaged over all of space, as both studies
    average theirs: that of the ionized gas times its share of the volume."""
    return 1e12 * u.rates(z)["Gamma_HI"] * (1.0 - u.x_HI(z))


def early_pulls(u, gas, name="davies2024"):
    zs, W, _ = EARLY[name]
    d = [math.log10(early_model(u, z)) - early_rate(name, z, gas[z]) for z in zs]
    return [float(v) for v in W @ np.array(d)]


# -- model and pulls -------------------------------------------------------------------
NAMES = pc.NAMES + ("gas_redshift",)
I_GAS = NAMES.index("gas_redshift")
SPACE = (NAMES, (list(pc.SPACE[1][0]) + [6.2], list(pc.SPACE[1][1]) + [15.0]),
         tuple(pc.SPACE[2]) + (0.3,), tuple(pc.SPACE[3]) + (0.1,))
NOT_DATA, XI = pc.NOT_DATA, pc.XI
I_K, I_CURVE = NAMES.index("kappa"), sc.I_CURVE


def residuals(base, Y, p, x, *, family, own=False, temperatures=TEMPERATURES, early="davies2024", **kw):
    """Pulls by data set, as rate_gap_check.residuals with every rate above z =
    4.3 for one gas: that of x's gas_redshift, or with own=True that of the
    model's own reionization. The measured temperatures are data as well."""
    G = Gas(family)

    def more(rei, u, out):
        gas = G.patches(rei.x_HI) if own else G.one(x[I_GAS])
        diff = [math.log10(1e12 * u.rates(z)["Gamma_HI"]) - lg for z, lg, _, _ in BB13_GAMMA]
        out["BeckerBolton2013"], s = bb13_pulls(diff, gas)
        out["BB13_common_shift"] = [s]
        out["early_rates"] = early_pulls(u, gas, early)
        t, g = temperature_pulls(gas, temperatures)
        if t:
            out["gas_temperature"] = t
        if g:
            out["gas_slope"] = g
    return pc.residuals(base, Y, p, tuple(x)[:len(pc.NAMES)], rates=rg.rate_pulls("new"), more=more,
                        drop=("Gaikwad2023", "Gaikwad2023_late"), **kw)


def xs(f):
    return tuple(f["x"][n] for n in NAMES)


def _run(task):
    parameter_set, Y, x0, fixed, kw = task
    base, p = sf._context(parameter_set)
    return hf.fit(base, Y, p, x0, fixed=fixed, run=residuals, not_data=NOT_DATA, space=SPACE, **kw)


def _short_x(x):
    return tuple(x)[:len(pc.NAMES)]


def rates_record(u, gas):
    """The model's rates beside the measured ones for this gas."""
    model = [1e12 * u.rates(r[0])["Gamma_HI"] for r in BB13_GAMMA]
    diff = [math.log10(m) - r[1] for m, r in zip(model, BB13_GAMMA)]
    late = [10.0 ** (r[1] + s) for r, s in zip(BB13_GAMMA, bb13_move(gas))]
    r, s = bb13_pulls(diff, gas)
    out = dict(z=[q[0] for q in BB13_GAMMA], model=model, measured=late,
               model_over_measured=[a / b for a, b in zip(model, late)],
               sigma_dex=[math.sqrt(v) for v in np.diag(BB13_PARTS[1])],
               shared_dex={k: v.tolist() for k, v in BB13_PARTS[2].items()},
               common_shift=s, chi2=sum(v * v for v in r) + s * s, early={})
    for name, (zs, _, sigma) in EARLY.items():
        m = [early_model(u, z) for z in zs]
        v = [10.0 ** early_rate(name, z, gas[z]) for z in zs]
        out["early"][name] = dict(z=list(zs), model=m, measured=v, sigma_dex=sigma,
                                  model_over_measured=[a / b for a, b in zip(m, v)],
                                  chi2=sum(q * q for q in early_pulls(u, gas, name)))
    q = out["model_over_measured"] + [a for z, a in zip(DAVIES_Z, out["early"]["davies2024"]["model_over_measured"])
                                      if z < 5.25]
    out["mean_ratio"] = math.exp(sum(map(math.log, out["model_over_measured"])) / 7)
    out["mean_ratio_z_above_4p3"] = math.exp(sum(map(math.log, q[5:])) / len(q[5:]))
    return out


def gas_record(gas):
    t, g = temperature_pulls(gas)
    w = temperature_pulls(gas, ("Walther2019",))
    return dict(T0={f"{z:g}": v[0] for z, v in gas.items()}, gamma={f"{z:g}": v[1] for z, v in gas.items()},
                chi2=sum(v * v for v in t + g), n=len(t + g), pulls_T=t, pulls_gamma=g,
                chi2_walther2019=sum(v * v for v in w[0] + w[1]))


def _rates(task):
    """Rates and gas of a fit at the resolution of the fits."""
    parameter_set, Y, x, kw = task
    G = Gas(kw["family"])
    k = {n: v for n, v in kw.items() if n in ("quasars", "xi", "history")}
    base = sf._context(parameter_set)[0]
    u = rg.solution(base, Y, _short_x(x), k, sf.FIT_RESOLUTION)
    own = G.patches(u.reionization.x_HI)
    gas = own if kw.get("own") else G.one(x[I_GAS])
    return dict(gas=gas_record(gas), own_gas=gas_record(own), rates=rates_record(u, gas))


def forecast(family, fits):
    """The rate at z = 5 that Davies et al.'s spectra give for each measured or
    assumed temperature, and how it answers to one."""
    G = Gas(family)
    T5 = lambda n: next((t[0], g[0]) for z, _, t, g in MEASURED[n] if z == 5.0)
    gases = {"Walther et al. 2019": T5("Walther2019"), "Boera et al. 2019": T5("Boera2019"),
             "Bosman et al. 2022, Sherwood": at(SHERWOOD_GAS, 5.0), "Gaikwad et al. 2023": at(GAIKWAD_GAS, 5.0)}
    gases.update({n: G.one(z)[5.0] for n, z in fits.items()})
    a, b = (G.one(fits["all temperatures"] + d)[5.0] for d in (-0.1, 0.1))
    return dict(rows=[dict(gas=n, T0=t, gamma=g, rate=10.0 ** davies_rate(5.0, (t, g))) for n, (t, g) in gases.items()],
                per_ln_T0=(davies_rate(5.0, a) - davies_rate(5.0, b)) * _LN10 / math.log(a[0] / b[0]))


# -- the check -------------------------------------------------------------------------
GAS_HELD = (6.5, 7.2, 8.6, 11.0, 15.0)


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

    def each(run, jobs):
        if workers > 1:
            with ProcessPoolExecutor(max_workers=workers) as ex:
                return list(ex.map(run, jobs))
        return [run(j) for j in jobs]

    rec = Recombination(base.bg, helium_fraction=Y)
    res = dict(solver=SOLVER_VERSION, parameter_set=p.name, helium_mass_fraction=Y,
               environment=dict(python=platform.python_version(), platform=platform.platform(),
                                camb=camb.__version__, numpy=np.__version__, scipy=scipy.__version__),
               fit_resolution=sf.FIT_RESOLUTION, fit_z_min=hf.Z_MIN, parameters=list(NAMES), xi=XI,
               studies=STUDIES, two_analyses=TWO, one_box=one_box(), own_sum=own_sum(base.bg, rec),
               simulation_dex=SIMULATION_DEX)

    # the gas
    table = uvb(base, Y, _short_x(rg.xs(before)), plain)
    rows = each(_family_row, [(sf.PARAMETER_SET, Y, table, z) for z in Z_GAS])
    family = [r[1] for r in rows]
    choice = {"all temperatures": TEMPERATURES, "Boera et al. 2019 and Becker et al. 2011": ("Boera2019", "Becker2011"),
              "Gaikwad et al. 2020": ("Gaikwad2020",), "Boera et al. 2019": ("Boera2019",),
              "Walther et al. 2019": ("Walther2019",)}
    alone = {n: best_gas(family, v) for n, v in choice.items()}
    res["gas"] = dict(z_gas=list(Z_GAS), z=list(Z_AT), family=family, peak=[r[0] for r in rows], uvb=table, flash=FLASH,
                      flash_ev=FLASH_EV, measured={n: [[z, d, list(t), g and list(g)] for z, d, t, g in v]
                                                   for n, v in MEASURED.items()},
                      irsic2024=IRSIC2024, alone=alone)
    res["forecast"] = forecast(family, {"all temperatures": alone["all temperatures"]["z_gas"]})
    say("the gas, z_gas %.2f from the temperatures" % alone["all temperatures"]["z_gas"])
    kw = dict(plain, family=family)

    def task(x, fixed, **k):
        return sf.PARAMETER_SET, Y, tuple(map(float, x)), dict(fixed), dict(kw, **k)

    def many(tasks, label):
        fits = hf.fit_all(tasks, workers, cache, run=_run)
        say(f"{label}, {len(fits)} fits, lowest chi2 {min(f['chi2_total'] for f in fits):.3f}")
        return fits

    def short(f, t):
        out = dict(hf._brief(f), **hf.physical(f))
        out["fixed"] = {NAMES[i]: v for i, v in t[3].items()}
        out["settings"] = dict({k: v for k, v in t[4].items() if k not in ("history", "family")}, history="box",
                               family="gas")
        return out

    # the fits
    zg = alone["all temperatures"]["z_gas"]
    x_prev = _short_x(rg.xs(before)) + (zg,)
    begin = {"from the last fit": x_prev, "from few early photons": x_prev[:I_K] + (0.5,) + x_prev[I_K + 1:],
             "from many early photons": x_prev[:I_K] + (3.0,) + x_prev[I_K + 1:-1] + (9.0,)}
    tasks = [task(x, still) for x in begin.values()]
    variants = {
        "gas heated by the model's own reionization": ({**still, I_GAS: zg}, dict(own=True)),
        "without Boera et al. 2019": (still, dict(temperatures=("Becker2011", "Gaikwad2020"))),
        "without Gaikwad et al. 2020": (still, dict(temperatures=("Boera2019", "Becker2011"))),
        "no measured temperatures": (still, dict(temperatures=())),
        "Gaikwad et al. 2023's rates": (still, dict(early="gaikwad2023")),
    }
    vt = [task(x_prev, f, **k) for f, k in variants.values()]
    ht = [task(x_prev[:-1] + (z,), {**still, I_GAS: z}) for z in GAS_HELD]
    fits = many(tasks + vt + ht, "starts, variants and gas held")
    starts, vfits, hfits = fits[:len(tasks)], fits[len(tasks):-len(ht)], fits[-len(ht):]
    lowest = lambda fs: min(fs, key=lambda f: f["chi2_total"])
    best = lowest(starts)
    names_free, cov = gc._curvature(task(xs(best), still), residuals, SPACE)
    points = gc.profile_starts(xs(best), names_free, cov, ("kappa", "gas_redshift"), SPACE)
    prof = many([task(x, {**still, NAMES.index(n): v}) for n, v, x in points], "profiles")
    cand = lowest([best] + prof + hfits)
    if cand is not best:
        best = lowest([many([task(xs(cand), still)], "polish")[0], cand])
        best = dict(best, n_free=len(NAMES) - len(still), fixed={NAMES[i]: v for i, v in still.items()})
    res["starts"] = [short(f, t) for f, t in zip(starts, tasks)]
    res["fit"] = dict(best, **hf.physical(best), settings=short(best, tasks[0])["settings"])
    res["histories"] = {"box": history}
    res["parabolic_errors"] = {NAMES[i]: math.sqrt(cov[j, j]) for j, i in enumerate(names_free)}
    res["profiles"] = {}
    for name in ("kappa", "gas_redshift"):
        pts = sorted([(v, f) for (n, v, _), f in zip(points, prof) if n == name] + [(best["x"][name], best)]
                     + ([(z, f) for z, f in zip(GAS_HELD, hfits)] if name == "gas_redshift" else []), key=lambda t: t[0])
        res["profiles"][name] = dict(
            points=[dict(value=v, chi2_total=f["chi2_total"], x=f["x"]) for v, f in pts],
            interval_68=sf.interval([(v, f["chi2_total"]) for v, f in pts], best["x"][name], best["chi2_total"],
                                    parabolic=True))
    xm = xs(best)
    done = [(xm, kw), (_short_x(x_prev) + (xm[I_GAS],), kw)] + [(xs(f), t[4]) for f, t in zip(vfits + hfits, vt + ht)]
    records = each(_rates, [(sf.PARAMETER_SET, Y, x, k) for x, k in done])
    when = each(pc._dates, [(sf.PARAMETER_SET, Y, _short_x(x), plain) for x, _ in done])
    more = [dict(r, when=d) for r, d in zip(records, when)]
    res["ladder"] = {"two gases": dict({k: v for k, v in last["ladder"][rg.MAIN].items() if k != "gap"}, **more[1]),
                     "one gas": dict(short(best, tasks[0]), **more[0])}
    res["variants"] = {n: dict(short(f, t), **m) for n, f, t, m in zip(variants, vfits, vt, more[2:])}
    res["held"] = {f"{z:g}": dict(short(f, t), **m)
                   for z, f, t, m in zip(GAS_HELD, hfits, ht, more[2 + len(variants):])}
    say("rates and dates")

    # the box with the new sources, and the model at full resolution
    boxes = [t for o, seeds in ((dict(iz.MAIN, slices=True), iz.SEEDS[:1]), (iz.MAIN, iz.SEEDS[1:]))
             for t in iz.box_tasks(sf.PARAMETER_SET, Y, iz.mean_rows(base, Y, _short_x(xm), plain), o, seeds)]
    runs = hf.fit_all(boxes, workers, cache, run=iz._box)
    box = iz.average(runs)
    res["box"] = dict(radius_cmpc=box["radius_cmpc"], history=box["history"], dates=box["dates"],
                      neutral=box["neutral"], used=dict(radius_cmpc=history["radius_cmpc"], history=history["history"]),
                      planes=dict(size=iz.MAIN["size"], cells=iz.MAIN["cells"], planes=runs[0]["planes"]))
    say("box %.2f Mpc, used %.2f" % (box["radius_cmpc"], history["radius_cmpc"]))
    with ProcessPoolExecutor(max_workers=workers) as ex:
        full = ex.submit(pc._full, (sf.PARAMETER_SET, Y, _short_x(xm), "one gas", plain))
        res["numerics"] = list(ex.map(pc._numerics, [(sf.PARAMETER_SET, Y, _short_x(xm), plain, r)
                                                     for r in (210, 140, 70)]))
        res["models"] = {"one gas": full.result()}
    u = rg.solution(base, Y, _short_x(xm), plain)
    G = Gas(family)
    res["rates"] = dict(rates_record(u, G.one(xm[I_GAS])), at={f"{z:g}": 1e12 * u.rates(z)["Gamma_HI"]
                                                               for z in (4.8, 5.0, 5.1, 5.5, 6.0)})
    res["fitted_gas"], res["own_gas"] = gas_record(G.one(xm[I_GAS])), gas_record(G.patches(u.reionization.x_HI))
    res["limits"] = [dict(z=z, value=v, sigma=e, kind=k, source=n, model=u.x_HI(z)) for z, v, e, k, n in iz.LIMITS]
    say("full-resolution model")
    return res


def settings(r, f):
    """The options of residuals for a stored fit."""
    k = dict(f["settings"], family=r["gas"]["family"])
    k["history"] = tuple(map(tuple, r["histories"][k["history"]]["history"]))
    if "temperatures" in k:
        k["temperatures"] = tuple(k["temperatures"])
    return k


def replay(out, rtol=1e-6):
    """Recompute the pulls at the stored fit and everything that needs no fit,
    and compare."""
    r = read(Path(out) / "rate_temperature_check.json")
    base, p = sf._context(r["parameter_set"])
    f, last, Y = r["fit"], read(Path(out) / LAST), r["helium_mass_fraction"]
    if r["histories"]["box"] != last["histories"]["box"]:
        raise ValueError("the islands of the fit are not those of rate_gap_check")
    rec = Recombination(base.bg, helium_fraction=Y)
    j = Z_GAS.index(7.2)
    peak, row = _family_row((r["parameter_set"], Y, r["gas"]["uvb"], Z_GAS[j]))
    for name, stored, now, tol in (
            ("studies", r["studies"], studies(), 1e-9), ("one box", r["one_box"], one_box(), 1e-9),
            ("two analyses", r["two_analyses"], two_analyses(), 1e-9),
            ("own sum", r["own_sum"], own_sum(base.bg, rec), 1e-6),
            ("gas", [r["gas"]["peak"][j], r["gas"]["family"][j]], [peak, row], 1e-6),
            ("rates", {k: r["rates"][k] for k in ("measured", "sigma_dex")},
             dict(measured=[10.0 ** (q[1] + s) for q, s in zip(BB13_GAMMA, bb13_move(
                 Gas(r["gas"]["family"]).one(f["x"]["gas_redshift"])))],
                 sigma_dex=[math.sqrt(v) for v in np.diag(BB13_PARTS[1])]), 1e-9)):
        _close(stored, now, name, tol)
    got = residuals(base, Y, p, xs(f), **settings(r, f))
    if {k: len(v) for k, v in got.items()} != {k: len(v) for k, v in f["pulls"].items()}:
        raise ValueError("rate temperature mismatch in the data sets")
    for k, vals in got.items():
        for i, (a, c) in enumerate(zip(vals, f["pulls"][k])):
            if not math.isclose(a, c, rel_tol=rtol, abs_tol=1e-6):
                raise ValueError(f"rate temperature mismatch at {k}[{i}] ({a} vs {c})")
    others = ([s["chi2_total"] for s in r["starts"]] + [s["chi2_total"] for s in r["held"].values()]
              + [q["chi2_total"] for v in r["profiles"].values() for q in v["points"]])
    if f["chi2_total"] > min(others) + 1e-9:
        raise ValueError("the stored fit is not the lowest chi2 found")


def _close(a, b, where, tol):
    if isinstance(a, dict):
        if set(a) != set(b):
            raise ValueError(f"rate temperature mismatch in {where}")
        for k in a:
            _close(a[k], b[k], f"{where} {k}", tol)
    elif isinstance(a, (list, tuple)):
        if len(a) != len(b):
            raise ValueError(f"rate temperature mismatch in {where}")
        for i, (v, w) in enumerate(zip(a, b)):
            _close(v, w, f"{where}[{i}]", tol)
    elif isinstance(a, (int, float)) and not isinstance(a, bool):
        if not math.isclose(a, b, rel_tol=tol, abs_tol=tol):
            raise ValueError(f"rate temperature mismatch in {where} ({a} vs {b})")
    elif a != b:
        raise ValueError(f"rate temperature mismatch in {where}")


def report(res):
    two = lambda v: [round(q, 3) for q in v]
    for r in res["studies"]["rows"]:
        print("%.1f %-34s rate %.3f T0 %5.0f gamma %.3f on one gas %.3f" % tuple(
            r[k] for k in ("z", "study", "rate", "T0", "gamma", "on_common")))
    for n, s in res["studies"]["spread"].items():
        print("spread", n, {k: two(v.values()) for k, v in s.items()})
    for q in res["studies"]["pairs"]:
        print("  z %.1f %s / %s %.2f, on one gas %.2f" % (q["z"], q["high"], q["low"], q["ratio"], q["ratio_on_common"]))
    t = res["two_analyses"]
    print("Gaikwad over Davies on one gas", two(q["ratio"] for q in t["rows"]), t["mean_ratio"], t["scatter_ln"])
    for b in res["one_box"][::5]:
        print("one box z", b["z"], [(r["z_gas"], round(r["ratio"], 2), round(r["scaling"], 2)) for r in b["rows"]])
    print("own sum", {k: round(v, 2) for k, v in res["own_sum"]["ratio"].items()}, res["own_sum"]["per_ln_T0"],
          res["own_sum"]["per_gamma"])
    for n, b in res["gas"]["alone"].items():
        print("gas %-42s z_gas %.2f %s chi2 %.2f (%d) T0(5) %.0f %s gamma %.2f" % (
            n, b["z_gas"], two(b["interval_68"]), b["chi2"], b["n"], b["T0_at_5"], [round(v) for v in b["T0_range_at_5"]],
            b["gamma_at_5"]), two(b["pulls_T"]), two(b["pulls_gamma"]))
    for r in res["forecast"]["rows"]:
        print("    rate at z = 5 for %-30s T0 %5.0f gamma %.2f: %.3f" % (r["gas"], r["T0"], r["gamma"], r["rate"]))
    print("    d ln rate / d ln T0 along the family", round(res["forecast"]["per_ln_T0"], 3))

    def line(label, f):
        print(label, "chi2 %.2f (%d, %d free)" % (f["chi2_total"], f["n_data"], f["n_free"]),
              {k: round(f[k], 3) for k in ("f6", "kappa", "quasar_scale", "quasar_index")},
              "f3 %.3f" % f["escape_fraction_at"]["3"], {k: round(v, 2) for k, v in f["chi2"].items()}, f["at_bound"])
        d = f["when"]
        print("    dates", {k: v and round(v, 2) for k, v in d["dates"].items()}, "tau %.4f" % d["tau"],
              {k: round(v, 3) for k, v in d["gamma12"].items()}, "paths", [round(q["model"], 2) for q in d["paths"]])
        if "rates" in f:
            g, r = f["gas"], f["rates"]
            print("    z_gas %.2f T0(5) %.0f, chi2 of the temperatures %.2f; own T0(5) %.0f, %.2f" % (
                f["x"].get("gas_redshift", 0.0), g["T0"]["5"], g["chi2"], f["own_gas"]["T0"]["5"], f["own_gas"]["chi2"]))
            print("    late", two(r["model_over_measured"]), "mean %.3f shift %.2f chi2 %.2f" % (
                r["mean_ratio"], r["common_shift"], r["chi2"]))
            for n, e in r["early"].items():
                print("    %-12s" % n, two(e["model_over_measured"]), "chi2 %.2f" % e["chi2"])
    for group in ("ladder", "variants", "held"):
        for n, f in res[group].items():
            line(n, f)
    print("starts", [round(s["chi2_total"], 3) for s in res["starts"]])
    print("errors", {k: round(v, 3) for k, v in res["parabolic_errors"].items()})
    for n, q in res["profiles"].items():
        print(n, [(round(v["value"], 3), round(v["chi2_total"], 2)) for v in q["points"]], q["interval_68"])
    b = res["box"]
    print("box R %.2f used %.2f" % (b["radius_cmpc"], b["used"]["radius_cmpc"]), b["dates"])
    for h, k in zip(b["history"], b["used"]["history"]):
        print("   ", [round(v, 3) for v in h], [round(v, 3) for v in k])
    for r in res["numerics"]:
        print("resolution", r["resolution"], r["dates"], r["gamma12"])
    r = res["rates"]
    print("rates", two(r["model"]), two(r["measured"]), two(r["model_over_measured"]), r["mean_ratio"],
          r["mean_ratio_z_above_4p3"], r["at"])
    for n in ("fitted_gas", "own_gas"):
        print(n, {k: round(v) for k, v in res[n]["T0"].items()}, "chi2 %.2f of %d" % (res[n]["chi2"], res[n]["n"]))
    for r in res["limits"]:
        print("    z %.2f %s %.3f +- %.3f model %.4f" % tuple(r[k] for k in ("z", "kind", "value", "sigma", "model")),
              r["source"])
    m = res["models"]["one gas"]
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
    write(args.out / "rate_temperature_check.json", res)
    report(res)
    print(f"{time.time() - t0:.0f} s with {args.workers} workers")


if __name__ == "__main__":
    main()
