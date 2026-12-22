"""Why does the fit to both Lyman-alpha forests want so little quasar light?

helium_fit_check kept 7-33% of the 912 A quasar emissivity that Kulkarni et
al. 2019 count, less than quasars brighter than M_1450 = -21 emit. This check
puts measured quasar properties in and asks which of them, if any, remove the
mismatch:

  escape    Iwata et al. 2021 (arXiv:2109.10138, Table 4) stack 38 AGN at
            z = 3.3-3.6 with M_1450 = -26 to -20 and find a ratio of ionizing
            to 1450 A light of 0.182 +- 0.043 after correction for the
            intergalactic gas, 0.303 +- 0.072 of what Lusso et al. 2015's
            spectrum would give, with no trend in luminosity. Cristiani et al.
            2016 (arXiv:1603.09351) find 0.75 for bright quasars at z = 3.6-4.0
            and Grazian et al. 2018 (arXiv:1802.01953) 0.74 for 16 AGN with
            M_1450 = -25.1 to -23.3.
  counts    Kulkarni et al. 2019 brighter than -18 or -21, and Shen et al.
            2020 (arXiv:2001.02696, Eq. 25) brighter than -18.
  spectrum  the indices measured in composites, and a break at 500 A, where
            the composites end.
  data      the H I rate Shaw & Croft 2026 (arXiv:2611.04316, a preprint)
            measure at z = 2.976 from the proximity effect in DESI DR1; Becker
            & Bolton 2013 with the covariance of their Table 2 and their
            systematic error (Table 1) as one shift of all seven rates,
            instead of seven independent total errors; and the He II rates of
            Makan et al. 2022 or Gaikwad, Davies & Haehnelt 2025
            (arXiv:2503.04893, Table 2) instead of Worseck et al. 2019.

The parameters and the 36 data points are those of helium_fit_check. The
"measured" fit adds two data: Iwata et al.'s ratio, and a spectral index of
1.62 +- 0.19, the mean and the scatter of the three independent composites of
Telfer et al. 2002 (all quasars), Stevans et al. 2014 and Lusso et al. 2015.
It is searched and profiled as in helium_fit_check. Every other fit changes
one thing.

The ratio enters as s_q (912/1450)^0.61 (912/798.3)^-alpha, where 798.3 A is
the wavelength at which their intrinsic ratio of 0.601 lies on Lusso et al.'s
broken power law. The escape fraction is the same at all ionizing energies.

    python -m validation.quasar_light_check [--workers N] [--cache FILE]

Needs numpy, scipy and camb, as helium_fit_check. Writes
runs/quasar_light_check.json. Delete the cache file after any change to the
solvers or the data.
"""
import argparse
import math
import os
from pathlib import Path
import platform
import time

import numpy as np

from immortalis.ionizing_sources import SourceReionization
from immortalis.recombination import Recombination
from immortalis.reionization import Reionization
from immortalis.uv_background import SOLVER_VERSION, E_HI, from_sources
from . import helium_fit_check as hf
from . import source_fit_check as sf
from .qualification import read, write
from .recombination_check import bbn_helium
from .uv_background_check import BB13_GAMMA, _h_ratio, p19_eps_quasars

NAMES, I_S, I_A = hf.NAMES, hf.I_S, hf.I_A

# Becker & Bolton 2013: statistical covariance of log10 Gamma_HI (Table 2,
# upper triangle, times 100) and total systematic error (Table 1), dex.
BB13_COVARIANCE_100 = (
    (0.218, 0.142, 0.112, 0.091, 0.079, 0.073, 0.069),
    (0.134, 0.097, 0.074, 0.068, 0.064, 0.057),
    (0.127, 0.085, 0.063, 0.064, 0.064),
    (0.141, 0.086, 0.058, 0.062),
    (0.181, 0.107, 0.063),
    (0.267, 0.164),
    (0.488,))
BB13_SYSTEMATIC = dict(plus=(0.085, 0.092, 0.095, 0.094, 0.092, 0.089, 0.086),
                       minus=(0.100, 0.095, 0.085, 0.080, 0.075, 0.071, 0.077))

# Iwata et al. 2021, Table 4 and Sect. 3.5.
IWATA2021 = dict(z=3.44, ratio=0.182, sigma=0.043, intrinsic_ratio=0.601,
                 escape_fraction=0.303, escape_sigma=0.072)
UV_INDEX = 0.61                    # Lusso et al. 2015, 912-1450 A, as Kulkarni et al. use
IWATA_WAVELENGTH = 912.0 * (IWATA2021["intrinsic_ratio"]
                            / (912.0 / 1450.0) ** UV_INDEX) ** (1.0 / 1.70)
_COMPOSITES = [hf.QUASAR_INDEX[k][0] for k in ("Telfer et al. 2002, all", "Stevans et al. 2014",
                                               "Lusso et al. 2015")]
COMPOSITE_INDEX = dict(mean=round(float(np.mean(_COMPOSITES)), 2),
                       sigma=round(float(np.std(_COMPOSITES, ddof=1)), 2))
BREAK_EV = E_HI * 911.75 / 500.0   # 500 A, about where the composites end
# Cai & Wang 2023 (arXiv:2309.01541): 4.8 +- 0.7 for bright quasars at z ~ 2,
# corrected for quasars that GALEX missed.
CAI2023_INDEX = 4.8

# Shaw & Croft 2026, Sect. 7.2 and 8.5: Gamma_HI [1e-12/s] with statistical and
# systematic errors combined.
SHAW2026 = dict(z=2.976, gamma12=1.376, plus=0.847, minus=0.524)

# Gaikwad, Davies & Haehnelt 2025, Table 2, total 1 sigma errors: Gamma_HeII
# [1e-15/s], mean free path [cMpc/h], emissivity at 228 A [1e23 erg/s/Hz/cMpc^3]
# and the He II fraction; cosmology of their Sect. 3 (h = 0.678).
GAIKWAD2025 = dict(
    rates=((2.54, 2.66, 2.723, 1.446, 0.944), (2.66, 2.74, 1.862, 0.829, 0.574),
           (2.74, 2.82, 1.622, 0.833, 0.550), (2.82, 2.94, 1.718, 0.912, 0.596),
           (3.06, 3.26, 0.398, 0.557, 0.232)),
    limits=((3.34, 3.50, 0.355), (3.50, 3.70, 0.417)), systematic=(0.0, 0.0))
GAIKWAD2025_MFP = ((2.60, 33.884, 26.372, 14.830), (2.70, 23.442, 12.866, 8.307),
                   (2.78, 18.621, 10.219, 6.598), (2.88, 17.179, 9.736, 6.214),
                   (3.16, 5.248, 4.302, 2.228))
GAIKWAD2025_MFP_LIMITS = ((3.42, 2.089), (3.60, 2.173))
GAIKWAD2025_EPS228 = ((2.60, 6.849, 2.561, 2.031), (2.70, 6.409, 1.715, 1.522),
                      (2.78, 6.733, 1.417, 1.357), (2.88, 7.338, 1.544, 1.479),
                      (3.16, 4.842, 0.373, 0.693))
GAIKWAD2025_HEII = dict(value=(3.16, 0.5964, 0.1207, 0.1732),
                        above=((3.42, 0.669), (3.60, 0.674)))
GAIKWAD2025_COSMOLOGY = dict(h=0.678, omega_m=0.308)
HELIUM = {"worseck2019": "worseck2019", "makan2022": "makan2022", "gaikwad2025": GAIKWAD2025}

COUNTS = {"kulkarni2019_m18": "Kulkarni et al. 2019, M < -18",
          "kulkarni2019_m21": "Kulkarni et al. 2019, M < -21",
          "shen2020": "Shen et al. 2020, M < -18"}
ESCAPES = (0.30, 0.75, 1.0)        # Iwata et al. 2021; Cristiani 2016 and Grazian 2018; all

PROFILES = {
    "log10_f6": [-1.0, -0.95, -0.9, -0.87, -0.84, -0.81, -0.78],
    "kappa": [1.2, 1.5, 1.8, 2.1, 2.4, 2.7, 3.0],
    "log10_quasar_scale": [-0.9, -0.75, -0.65, -0.55, -0.45, -0.35, -0.25],
    "log10_island_radius": hf.PROFILES["log10_island_radius"],
    "quasar_index": [1.1, 1.25, 1.4, 1.5, 1.6, 1.75, 1.9],
}
MEASURED = ("escape", "index")     # the extra data of the "measured" fit
NOT_DATA = ("BB13_common_shift",)


# -- data ---------------------------------------------------------------------
def _bb13_whitener():
    c = np.zeros((7, 7))
    for i, row in enumerate(BB13_COVARIANCE_100):
        for j, v in enumerate(row, start=i):
            c[i, j] = c[j, i] = 0.01 * v
    return np.linalg.inv(np.linalg.cholesky(c))


_BB13_W = _bb13_whitener()


def bb13_pulls(diff):
    """Pulls of log10 Gamma_HI(model / Becker & Bolton 2013) at their seven
    redshifts, whitened with their statistical covariance after one systematic
    shift of s sigma common to all, and s itself. s minimizes chi2."""
    d = _BB13_W @ np.asarray(diff, dtype=float)
    best = None
    for side, sign in (("plus", 1.0), ("minus", -1.0)):
        k = _BB13_W @ np.asarray(BB13_SYSTEMATIC[side])
        s = float(k @ d / (1.0 + k @ k))
        s = max(s, 0.0) if sign > 0 else min(s, 0.0)
        r = d - s * k
        chi2 = float(r @ r) + s * s
        if best is None or chi2 < best[0]:
            best = (chi2, [float(v) for v in r], s)
    return best[1], best[2]


def lyc_ratio(scale, index, low_index=None):
    """Ionizing to 1450 A flux ratio at Iwata et al.'s wavelength for quasars
    that keep `scale` of a spectrum with this index."""
    a = index if low_index is None else low_index
    return scale * (912.0 / 1450.0) ** UV_INDEX * (912.0 / IWATA_WAVELENGTH) ** -a


EXTRA = {
    "escape": lambda u, x, low: sf._pull(lyc_ratio(10.0 ** x[I_S], x[I_A], low),
                                         IWATA2021["ratio"], IWATA2021["sigma"], IWATA2021["sigma"]),
    "index": lambda u, x, low: (x[I_A] - COMPOSITE_INDEX["mean"]) / COMPOSITE_INDEX["sigma"],
    "shaw2026": lambda u, x, low: sf._pull(
        math.log10(1e12 * u.rates(SHAW2026["z"])["Gamma_HI"] / SHAW2026["gamma12"]), 0.0,
        math.log10(1.0 + SHAW2026["plus"] / SHAW2026["gamma12"]),
        -math.log10(1.0 - SHAW2026["minus"] / SHAW2026["gamma12"])),
}


# -- model and fits -----------------------------------------------------------
def sources(base, x, quasars="kulkarni2019_m18", low_index=None):
    """The sources at x. With low_index the spectrum breaks at 500 A: that
    index below the break, and the fitted one above it."""
    src = sf.sources(base, x).replace(quasars=quasars, quasar_alpha=float(x[I_A]))
    if low_index is not None:
        src = src.replace(quasar_alpha=float(low_index), quasar_break_ev=BREAK_EV,
                          quasar_alpha_high=float(x[I_A]))
    return src


def residuals(base, Y, p, x, *, quasars="kulkarni2019_m18", low_index=None,
              helium="worseck2019", extra=(), covariant=False, z_min=hf.Z_MIN,
              resolution=sf.FIT_RESOLUTION):
    src = sources(base, x, quasars, low_index)
    rei = SourceReionization(src, helium_fraction=Y)
    u = from_sources(src, reionization=rei, helium_fraction=Y, resolution=resolution,
                     island_radius_cmpc=10.0 ** x[3], helium_island_radius_cmpc=10.0 ** x[5],
                     z_min=z_min)
    out = sf.hydrogen_pulls(rei, u, p, base.bg)
    if covariant:
        r, s = bb13_pulls([math.log10(u.rates(z)["Gamma_HI"] / 1e-12) - lg
                           for z, lg, _, _ in BB13_GAMMA])
        out["BeckerBolton2013"], out["BB13_common_shift"] = r, [s]
    he = hf.helium_pulls(u, HELIUM[helium])
    out["HeII_rates"], out["HeII_limits"] = he["rates"], he["limits"]
    for name in extra:
        out[name] = [EXTRA[name](u, x, low_index)]
    return out


def _task(task):
    parameter_set, Y, x0, fixed, kw = task
    base, p = sf._context(parameter_set)
    low = kw.get("low_index")

    def light(a):          # photons above 54.4 eV per unit emissivity at 912 A
        shift = 0.0 if low is None else (a - low) * math.log10(BREAK_EV / E_HI)
        return hf._helium_light(a) + shift
    return hf.fit(base, Y, p, x0, fixed=fixed, run=residuals, light=light,
                  not_data=NOT_DATA, **kw)


# -- comparisons with data that were not fitted -------------------------------
def helium_2025(src, rei, u, bg):
    """The model beside Gaikwad, Davies & Haehnelt 2025."""
    c = GAIKWAD2025_COSMOLOGY

    def rows(data, model):
        out = [dict(z=z, value=v, plus=a, minus=b, model=model(z)) for z, v, a, b in data]
        for r in out:
            r["pull"] = sf._pull(r["model"], r["value"], r["plus"], r["minus"])
        return dict(rows=out, chi2=sum(r["pull"] ** 2 for r in out), n=len(out))

    def mfp(z):            # proper Mpc -> comoving Mpc/h of their cosmology
        return u.mean_free_path(z)["228"] * c["h"] * (1.0 + z) / _h_ratio(bg, z, c)

    def eps228(z):
        return 1e-23 * src.epsilon_912(z) * 4.0 ** -src.quasar_alpha
    z, v, a, b = GAIKWAD2025_HEII["value"]
    return dict(
        Gamma_HeII=hf.helium_table(rei, u, GAIKWAD2025),
        mean_free_path=rows(GAIKWAD2025_MFP, mfp),
        mean_free_path_limits=[dict(z=z1, below=lim, model=mfp(z1))
                               for z1, lim in GAIKWAD2025_MFP_LIMITS],
        emissivity_228=rows(GAIKWAD2025_EPS228, eps228),
        HeII_volume=dict(z=z, value=v, plus=a, minus=b, model=1.0 - rei.Q_HeIII(z),
                         above=[dict(z=z1, above=lim, model=1.0 - rei.Q_HeIII(z1))
                                for z1, lim in GAIKWAD2025_HEII["above"]]))


def _full(task):
    """Every comparison of helium_fit_check at full resolution, and the new ones."""
    parameter_set, Y, x, label, quasars = task
    base, p = sf._context(parameter_set)
    rec, tanh = Recombination(base.bg, helium_fraction=Y), Reionization(base.bg, helium_fraction=Y)
    out = hf.full_record(base.replace(quasars=quasars), Y, p, rec, tanh, x, label)
    src = sources(base, x, quasars)
    rei = SourceReionization(src, helium_fraction=Y)
    u = from_sources(src, reionization=rei, helium_fraction=Y, z_min=2.0,
                     island_radius_cmpc=10.0 ** x[3], helium_island_radius_cmpc=10.0 ** x[5])
    g = 1e12 * u.rates(SHAW2026["z"])["Gamma_HI"]
    out["label"], out["gaikwad2025"] = label, helium_2025(src, rei, u, base.bg)
    out["shaw2026"] = dict(model=g, **SHAW2026, pull=EXTRA["shaw2026"](u, x, None))
    out["epsilon_912"] = {f"{z:g}": src.epsilon_912(z) for z in (2.4, 3.0, 4.0)}
    return out


# -- the check ----------------------------------------------------------------
def _short(f, fixed=None, kw=None):
    out = dict(hf._brief(f), **hf.physical(f))
    out["fixed"] = {NAMES[i]: v for i, v in (fixed or {}).items()}
    out["settings"] = {k: list(v) if isinstance(v, tuple) else v for k, v in (kw or {}).items()}
    return out


def check(workers=1, cache=None):
    import camb
    import scipy
    p = sf.get_parameters(sf.PARAMETER_SET)
    base, _ = sf._context(sf.PARAMETER_SET)
    Y = bbn_helium(p)
    prev = read(Path(__file__).resolve().parents[1] / "runs" / "helium_fit_check.json")
    x_prev = hf.xs(prev["fit"])
    res = dict(solver=SOLVER_VERSION, parameter_set=p.name, helium_mass_fraction=Y,
               environment=dict(python=platform.python_version(), platform=platform.platform(),
                                camb=camb.__version__, numpy=np.__version__,
                                scipy=scipy.__version__),
               fit_resolution=sf.FIT_RESOLUTION, fit_z_min=hf.Z_MIN, parameters=list(NAMES),
               data=dict(iwata2021=dict(IWATA2021, wavelength=IWATA_WAVELENGTH),
                         composite_index=COMPOSITE_INDEX, break_ev=BREAK_EV,
                         shaw2026=SHAW2026, bb13_covariance_100=BB13_COVARIANCE_100,
                         bb13_systematic=BB13_SYSTEMATIC, gaikwad2025=GAIKWAD2025))

    def task(x0, fixed=None, **kw):
        return (sf.PARAMETER_SET, Y, tuple(x0), fixed, kw)
    t0 = time.time()

    def many(tasks, label):
        fits = hf.fit_all(tasks, workers, cache, run=_task)
        print(f"{time.time() - t0:.0f} s: {label}, {len(fits)} fits, lowest chi2 "
              f"{min(f['chi2_total'] for f in fits):.3f}", flush=True)
        return fits

    def lowest(fits):
        return min(fits, key=lambda f: f["chi2_total"])

    def at(x, **changes):
        x = list(x)
        for k, v in changes.items():
            x[NAMES.index(k)] = v
        return tuple(x)
    # two starts: the helium fit, and its valley at the index 1.7
    soft = next(pt["x"] for pt in prev["profiles"]["quasar_index"]["points"] if pt["value"] == 1.7)
    starts = {"helium fit": x_prev, "helium fit at index 1.7": hf.xs(dict(x=soft))}
    kw = dict(extra=MEASURED)
    first = many([task(x, **kw) for x in starts.values()], "starts")
    best = lowest(first)
    keys = [(n, v) for n, vs in PROFILES.items() for v in vs]
    pass1 = many([task(hf.xs(best), {NAMES.index(n): v}, **kw) for n, v in keys], "first profiles")
    # second pass from the better neighbour, as in helium_fit_check
    second = []
    for j, (n, v) in enumerate(keys):
        near = [pass1[k] for k in (j - 1, j + 1) if 0 <= k < len(keys) and keys[k][0] == n]
        second.append(task(hf.xs(lowest(near)), {NAMES.index(n): v}, **kw))
    pass2 = many(second, "second profiles")
    prof = [lowest([a, b]) for a, b in zip(pass1, pass2)]
    cand = lowest([best] + prof)
    best = lowest([many([task(hf.xs(cand), **kw)], "polish")[0], cand])
    res["starts"] = {k: _short(f) for k, f in zip(starts, first)}
    res["fit"] = dict(best, **hf.physical(best), settings=_short(best, kw=kw)["settings"])
    res["profiles"] = {}
    for n in PROFILES:
        pts = [(v, q) for (m, v), q in zip(keys, prof) if m == n]
        res["profiles"][n] = dict(
            points=[dict(value=v, chi2_total=q["chi2_total"], x=q["x"]) for v, q in pts],
            interval_68=sf.interval([(v, q["chi2_total"]) for v, q in pts], best["x"][n],
                                    best["chi2_total"], parabolic=True))
    xm = hf.xs(best)

    # published counts times a measured escape fraction, index near the composites
    grid = [(q, f) for q in COUNTS for f in ESCAPES]
    cells = [({I_S: math.log10(f)}, dict(quasars=q, extra=("index",))) for q, f in grid]
    gfits = many([task(at(xm, log10_quasar_scale=fixed[I_S]), fixed, **kw)
                  for fixed, kw in cells], "counts and escape fractions")
    res["counts_and_escape"] = [
        dict(_short(fit, fixed, kw), counts=q, escape_fraction_quasars=f)
        for (q, f), (fixed, kw), fit in zip(grid, cells, gfits)]

    full, mean = {I_S: 0.0}, COMPOSITE_INDEX["mean"]
    variants = {
        # one of the two new data at a time
        "escape fraction only": (xm, None, dict(extra=("escape",))),
        "index only": (xm, None, dict(extra=("index",))),
        # a break at 500 A; the fitted index is the one above it
        "break, all counted light": (xm, full, dict(low_index=mean)),
        "break, 30% of the light": (xm, {I_S: math.log10(0.30)}, dict(low_index=mean)),
        "break, free light": (xm, None, dict(low_index=mean)),
        "red below the break, free light": (at(xm, log10_quasar_scale=0.0, quasar_index=0.6), None,
                                            dict(low_index=CAI2023_INDEX)),
        # other data
        "with Shaw & Croft 2026": (xm, None, dict(extra=MEASURED + ("shaw2026",))),
        "Shaw & Croft 2026, quasars free": (x_prev, None, dict(extra=("shaw2026",))),
        "covariant H I errors": (xm, None, dict(extra=MEASURED, covariant=True)),
        "covariant H I errors, quasars free": (xm, None, dict(covariant=True)),
        "He II rates of Makan et al. 2022": (xm, None, dict(extra=MEASURED, helium="makan2022")),
        "He II rates of Gaikwad et al. 2025": (xm, None, dict(extra=MEASURED, helium="gaikwad2025")),
        "Gaikwad et al. 2025, quasars free": (x_prev, None, dict(helium="gaikwad2025")),
    }
    vfits = many([task(x, fixed, **kw) for x, fixed, kw in variants.values()], "variants")
    res["variants"] = {k: _short(f, fixed, kw)
                       for (k, (_, fixed, kw)), f in zip(variants.items(), vfits)}

    # full resolution: this fit, the helium fit, and pairs with other counts
    runs = [("measured quasars", xm, "kulkarni2019_m18"), ("helium fit", x_prev, "kulkarni2019_m18")]
    for q, f in (("shen2020", 0.75), ("shen2020", 1.0), ("kulkarni2019_m21", 0.75)):
        runs.append((f"{q}, {f:g} escaping", hf.xs(gfits[grid.index((q, f))]), q))
    recs = sf.fit_many([(sf.PARAMETER_SET, Y, x, label, q) for label, x, q in runs],
                       workers, run=_full)
    print(f"{time.time() - t0:.0f} s: full-resolution models", flush=True)
    res["models"] = {m["label"]: m for m in recs}
    res["emissivity_912"] = [
        dict(z=z, puchwein2019=p19_eps_quasars(z),
             **{q: base.replace(quasars=q).epsilon_912(z) for q in COUNTS},
             fit=res["fit"]["quasar_scale"] * base.epsilon_912(z)) for z in (2.4, 3.0, 3.5, 4.0, 5.0)]
    return res


def replay(out, rtol=1e-6):
    """Recompute the pulls at the stored fit and compare."""
    r = read(Path(out) / "quasar_light_check.json")
    base, p = sf._context(r["parameter_set"])
    f = r["fit"]
    got = residuals(base, r["helium_mass_fraction"], p, hf.xs(f), **f["settings"])
    if {k: len(v) for k, v in got.items()} != {k: len(v) for k, v in f["pulls"].items()}:
        raise ValueError("quasar light mismatch in the data sets")
    for k, vals in got.items():
        for i, (a, b) in enumerate(zip(vals, f["pulls"][k])):
            if not math.isclose(a, b, rel_tol=rtol, abs_tol=1e-8):
                raise ValueError(f"quasar light mismatch at {k}[{i}] ({a} vs {b})")
    others = [s["chi2_total"] for s in r["starts"].values()]
    others += [pt["chi2_total"] for prof in r["profiles"].values() for pt in prof["points"]]
    if f["chi2_total"] > min(others) + 1e-9:
        raise ValueError("the stored fit is not the lowest chi2 found")


def report(res):
    show = ("f6", "kappa", "quasar_scale", "island_radius_cmpc", "quasar_index",
            "helium_island_radius_cmpc")

    def line(label, f):
        print(label, "chi2 %.2f (%d)" % (f["chi2_total"], f["n_data"]),
              {k: round(f[k], 3) for k in show}, {k: round(v, 2) for k, v in f["chi2"].items()},
              f["at_bound"])
    line("fit", res["fit"])
    for k, v in res["starts"].items():
        print("   start", k, "%.3f" % v["chi2_total"])
    for n, prof in res["profiles"].items():
        iv = prof["interval_68"]
        print("   profile", n, [(pt["value"], round(pt["chi2_total"], 2)) for pt in prof["points"]],
              "68%%: %.3f .. %.3f" % (iv["lower"]["value"], iv["upper"]["value"]),
              iv["lower"]["closed"], iv["upper"]["closed"])
    for g in res["counts_and_escape"]:
        line(f"{g['counts']} x {g['escape_fraction_quasars']}", g)
    for k, v in res["variants"].items():
        line(k, v)
    for k, m in res["models"].items():
        s = m["reionization"]["summary"]
        print(k, "tau %.4f" % s["tau"], "H %.2f He half %.2f full %.2f" % (
            s["z_HII_full"], s["z_HeIII_half"], s["z_HeIII_full"]))
        print("    makan", round(m["helium"]["makan2022"]["chi2_rates"], 2), "gaikwad2025",
              {n: (round(v.get("chi2", v.get("chi2_rates", 0.0)), 2),
                   [round(r["model"], 2) for r in v["rows"]])
               for n, v in m["gaikwad2025"].items() if isinstance(v, dict) and "rows" in v},
              m["gaikwad2025"]["mean_free_path_limits"], m["gaikwad2025"]["HeII_volume"])
        print("    shaw2026 model %.2f pull %.2f" % (m["shaw2026"]["model"], m["shaw2026"]["pull"]),
              "photons at 2.4", m["photons_at_2p4"])
        print("    emissivity", {n: (round(v["chi2"], 1), v["n"]) for n, v in m["emissivity"].items()},
              "mfp", {n: (round(v["chi2"], 1), v["n"]) for n, v in
                      m["uv_background"]["data"]["mean_free_path"].items()})
        for name, g in (("first", m["uv_background"]["gas"]), ("overlap", m["gas_with_fog"])):
            print("    gas", name, {n: round(v) for n, v in g["T0"].items()},
                  {n: (round(v["chi2_T0"], 1), round(v["mean_ratio_T0"], 2))
                   for n, v in g["temperature_data"].items()})
    for row in res["emissivity_912"]:
        print({k: (v if k == "z" else float("%.3g" % v)) for k, v in row.items()})


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("runs"))
    ap.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1),
                    help="processes for the independent fits (default: up to 4)")
    ap.add_argument("--cache", type=Path,
                    help="keep finished fits in this file and continue from it after an interruption")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    res = check(max(1, args.workers), args.cache)
    write(args.out / "quasar_light_check.json", res)
    report(res)
    print(f"{time.time() - t0:.0f} s with {args.workers} workers")


if __name__ == "__main__":
    main()
