"""Why does the hydrogen ionization rate change with redshift in the wrong way?

quasar_light_check fits both Lyman-alpha forests with measured quasars, but
with the covariance Becker & Bolton 2013 publish the seven H I rates give
chi2 25: the model falls too slowly from z = 2.4 to 3.2 and is too low at
z = 4.4-4.75. This check lets three inputs change with redshift in ways that
are measured or tested here:

  absorbers  Gao et al. 2025 (arXiv:2411.15838, Table 1) measure the mean free
             path in 17 stacks of 12,595 DESI quasars at z = 3.2-4.6. It
             evolves as (1+z)^-4.03 there, much more slowly than the absorbers
             of Puchwein et al. 2019 (P19) make it. P19's distribution is
             multiplied by 10^d ((1+z)/4.5)^s, and d and s are fitted to the
             17 paths together with everything else.
  quasars    Kulkarni et al. 2019 brighter than -18 or -21, and Shen et al.
             2020, whose light evolves differently between z = 2.4 and 4.
  galaxies   a curvature in the escape fraction, ln f_esc = ... + c x^2 with
             x = ln((1+z)/7), alone and with the escape fraction Pahl et al.
             2021 measure at z = 3.

The model is treated as Gao et al. treat their spectra. Its mean optical depth
of the Lyman continuum is computed at the wavelengths each stack covers, their
Eqs. 5 and 12 (a constant proper opacity and a free normalization) are fitted
to exp(-tau), and the path follows from their Eq. 10. That comparison holds
for any expansion rate, because the optical depth does not depend on it.
Their quasar template (Telfer et al. 2002 or Lusso et al. 2015) moves all 17
paths together by 5-9%; that difference is one common shift with a prior of
one.

The other data are those of quasar_light_check, with the covariance of Becker
& Bolton 2013: tau, the neutral fractions, the H I and He II rates, the mean
free path at z = 6, the escape fraction and the spectral index of quasars.

Not fitted, and compared: other direct mean free paths, the counts of
Lyman-limit systems (Crighton et al. 2019), the escaping light of galaxies
that Cain et al. 2025 infer from the same kind of data, and everything
helium_fit_check and quasar_light_check compare.

    python -m validation.rate_shape_check [--workers N] [--cache FILE]

Needs numpy, scipy and camb, as quasar_light_check. Writes
runs/rate_shape_check.json. Delete the cache file after any change to the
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
from immortalis.uv_background import (EVOLUTION_PIVOT, SOLVER_VERSION, E_HI, absorber_distribution,
                                      cross_section, from_sources)
from . import helium_fit_check as hf
from . import quasar_light_check as ql
from . import source_fit_check as sf
from .igm_check import T0_DATA
from .qualification import read, write
from .recombination_check import bbn_helium
from .uv_background_check import BB13_GAMMA, REF_COSMOLOGY, _h_ratio

NAMES = hf.NAMES + ("absorber_dex", "absorber_slope", "escape_curvature")
BOUNDS = (hf.BOUNDS[0] + [-0.5, -4.0, -15.0], hf.BOUNDS[1] + [0.5, 4.0, 15.0])
X_SCALE = hf.X_SCALE + (0.03, 0.4, 2.0)
STEPS = hf.STEPS + (0.02, 0.2, 0.3)
SPACE = (NAMES, BOUNDS, X_SCALE, STEPS)
I_HE, I_DEX, I_SLOPE, I_CURVE = (NAMES.index(n) for n in (
    "log10_helium_island_radius", "absorber_dex", "absorber_slope", "escape_curvature"))
P19 = {I_DEX: 0.0, I_SLOPE: 0.0}        # absorbers as published
COUNTS = ("kulkarni2019_m18", "kulkarni2019_m21", "shen2020")

# Gao et al. 2025, Table 1: median redshift, shortest wavelength fitted [A],
# and the mean free path [proper Mpc, h = 0.7, Omega_m = 0.3] with its error,
# for the quasar templates of Telfer et al. 2002 and Lusso et al. 2015.
GAO2025 = (
    (3.217, 857, 65.4, 3.44, 59.7, 2.83), (3.255, 850, 64.6, 2.87, 59.1, 2.38),
    (3.297, 842, 66.5, 3.01, 60.5, 2.49), (3.341, 834, 60.1, 2.58, 55.1, 2.16),
    (3.389, 825, 63.3, 2.72, 57.6, 2.24), (3.443, 816, 60.6, 2.41, 55.3, 2.00),
    (3.506, 805, 52.0, 1.96, 48.0, 1.68), (3.577, 800, 50.4, 1.77, 46.6, 1.51),
    (3.653, 800, 47.1, 1.64, 43.7, 1.42), (3.724, 800, 43.7, 2.06, 40.7, 1.78),
    (3.782, 800, 41.4, 1.97, 38.6, 1.72), (3.837, 800, 41.3, 2.11, 38.5, 1.85),
    (3.896, 800, 35.4, 1.73, 33.3, 1.53), (3.976, 800, 35.9, 1.52, 33.7, 1.35),
    (4.082, 800, 31.6, 1.38, 29.8, 1.23), (4.270, 800, 29.5, 1.15, 27.8, 1.03),
    (4.489, 800, 23.5, 1.90, 22.4, 1.72))
# Other direct measurements as (z, path, +, -, source), same cosmology.
# Worseck et al. 2014, Table 3, and Gao et al. 2025, Table 3, list them.
OTHER_PATHS = (
    (2.09, 314.5, 64.9, 64.9, "Lusso et al. 2018"), (2.44, 140.7, 20.2, 20.2, "Lusso et al. 2018"),
    (2.44, 235.8, 40.3, 40.3, "O'Meara et al. 2013"),
    (3.00, 110.0, 34.0, 34.0, "Fumagalli et al. 2013"),
    (4.56, 22.2, 2.3, 2.3, "Worseck et al. 2014"), (4.86, 15.1, 1.8, 1.8, "Worseck et al. 2014"),
    (5.16, 10.3, 1.6, 1.6, "Worseck et al. 2014"),
    (5.08, 9.33, 2.06, 1.80, "Zhu et al. 2023"), (5.31, 5.40, 1.47, 1.40, "Zhu et al. 2023"),
    (5.65, 3.31, 2.74, 1.34, "Zhu et al. 2023"), (5.93, 0.81, 0.73, 0.48, "Zhu et al. 2023"))
# Crighton et al. 2019 (arXiv:1810.10040): Lyman-limit systems (optical depth
# above 2) per unit redshift, Table 4 (z_low, z_high, l, +, -), and their fit
# to surveys from z = 0 to 5.4, 1.46 +- 0.11 [(1+z)/4]^(1.70 +- 0.22).
CRIGHTON2019 = dict(rows=((3.75, 4.40, 2.21, 0.40, 0.34), (4.40, 4.70, 2.20, 0.47, 0.39),
                          (4.70, 5.40, 2.95, 0.58, 0.49)),
                    at_z3=1.46, sigma_at_z3=0.11, index=1.70, sigma_index=0.22)
# Cain, D'Aloisio & Munoz 2025 (arXiv:2503.08778), abstract: log10 of f_esc
# xi_ion averaged over galaxies brighter than -11 (z, value, +, -), and 1
# sigma upper limits. They use Becker & Bolton's and Gaikwad et al.'s rates,
# so this tests the calculation, not the data.
CAIN2025 = dict(m_lim=-11.0, values=((5.0, 24.47, 0.09, 0.17), (6.0, 24.75, 0.15, 0.28)),
                limits=((2.5, 24.48), (4.0, 24.31)))
NOT_DATA = ("BB13_common_shift", "DESI_template_shift")
_C_KM = 299792.458


# -- the mean free path as Gao et al. measure it -------------------------------
def _simpson(n):
    w = np.ones(n)
    w[1:-1:2], w[2:-1:2] = 4.0, 2.0
    return w / 3.0


def continuum_depths(dist, z_quasar, wavelengths, steps=13):
    """Optical depth of the Lyman continuum at rest wavelengths below 912 A in
    the mean spectrum of quasars at z_quasar."""
    N = np.array(dist.n)
    w = _simpson(steps)
    out = []
    for lam in wavelengths:
        z9 = lam / 912.0 * (1.0 + z_quasar) - 1.0
        z = np.linspace(z9, z_quasar, steps)
        s = np.array([cross_section("HI", E_HI * max(1.0, (1.0 + t) / (1.0 + z9))) for t in z])
        f = np.array([dist.nf_nodes(t) for t in z])
        out.append(float((z[1] - z[0]) * w @ (f * -np.expm1(-np.outer(s, N))).sum(axis=1)))
    return np.array(out)


def gao_shape(z_quasar, wavelengths):
    """Their Eq. 12 with gamma_kappa = 0, for a unit opacity coefficient."""
    a = 1.0 + np.asarray(wavelengths) / 912.0 * (1.0 + z_quasar) - 1.0
    return a ** 2.75 * (a ** -4.25 - (1.0 + z_quasar) ** -4.25) / 4.25


def gao_path(z_quasar, kappa):
    """Their Eq. 10: proper Mpc to an optical depth of one for this opacity."""
    lo, hi = 0.0, z_quasar
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        t = float(kappa * gao_shape(z_quasar, [912.0 * (1.0 + mid) / (1.0 + z_quasar)])[0])
        lo, hi = (mid, hi) if t > 1.0 else (lo, mid)
    z = np.linspace(0.5 * (lo + hi), z_quasar, 65)
    om, h0 = REF_COSMOLOGY["omega_m"], 100.0 * REF_COSMOLOGY["h"]
    y = 1.0 / ((1.0 + z) * np.sqrt(om * (1.0 + z) ** 3 + 1.0 - om))
    return float(_C_KM / h0 * (z[1] - z[0]) * _simpson(65) @ y)


def as_measured(dist, z_quasar, shortest, points=13):
    """The path Gao et al. would report for this absorber distribution: their
    model fitted to the mean transmission, with a free normalization."""
    lam = np.linspace(shortest, 912.0, points)
    y = np.exp(-continuum_depths(dist, z_quasar, lam))
    g = gao_shape(z_quasar, lam)
    k, f0 = -math.log(y[0]) / g[0], 1.0
    for _ in range(12):               # Gauss-Newton, quadratic convergence
        m = np.exp(-k * g)
        J = np.array([m, -f0 * g * m]).T
        d = np.linalg.lstsq(J, y - f0 * m, rcond=None)[0]
        f0, k = f0 + d[0], k + d[1]
    return gao_path(z_quasar, k)


def desi_pulls(dist, template="telfer2002"):
    """Pulls of the 17 paths after one common template shift, and the shift.
    A shift of one turns the paths of one template into those of the other."""
    rows = np.array(GAO2025)
    model = np.array([as_measured(dist, r[0], r[1]) for r in GAO2025])
    a, b = (2, 4) if template == "telfer2002" else (4, 2)
    sig = rows[:, a + 1]
    d, k = (model - rows[:, a]) / sig, (rows[:, b] - rows[:, a]) / sig
    s = float(k @ d / (1.0 + k @ k))
    return [float(v) for v in d - s * k], s, [float(v) for v in model]


# -- Becker & Bolton's rates for another temperature-density relation ----------
def bb13_gamma_shift(z):
    """Change of log10 Gamma_HI if the slope of the temperature-density
    relation is that of Gaikwad et al. 2021 (Table 2) instead of 1.4, from the
    +-0.2 of Becker & Bolton's Table 1. Their last value holds above z = 3.8."""
    rows = [(r[0], r[2][0]) for r in T0_DATA["Gaikwad2021"]["rows"]]
    g = float(np.interp(z, [r[0] for r in rows], [r[1] for r in rows]))
    per_02 = float(np.interp(z, [r[0] for r in BB13_GAMMA],
                             (0.084, 0.086, 0.083, 0.077, 0.071, 0.066, 0.064)))
    return per_02 * (g - 1.4) / 0.2


# -- model and pulls ----------------------------------------------------------
def sources(base, x, quasars):
    return ql.sources(base, x, quasars).replace(escape_curvature=float(x[I_CURVE]))


def evolution(x):
    """Two numbers for all absorbers; four if x carries a pair for the thick
    ones after its own parameters (gas_cloud_check)."""
    e = (float(x[I_DEX]), float(x[I_SLOPE])) + tuple(map(float, x[len(NAMES):]))
    return None if not any(e) else e


def background(base, Y, x, quasars, absorbers="puchwein2019", clouds=None, spectrum=None, **kw):
    """clouds replaces the absorber evolution that evolution(x) gives, and spectrum
    fields of the sources. The reionization returned is the solver's own where it
    counts the photons. Where it counts those of helium too, x[I_HE] is not used."""
    src = sources(base, x, quasars).replace(**(spectrum or {}))
    rei = SourceReionization(src, helium_fraction=Y)
    if not kw.get("count_helium"):
        kw["helium_island_radius_cmpc"] = 10.0 ** x[I_HE]
    u = from_sources(src, reionization=rei, helium_fraction=Y, absorbers=absorbers,
                     absorber_evolution=evolution(x) if clouds is None else clouds,
                     island_radius_cmpc=10.0 ** x[3], **kw)
    return src, u.reionization, u


def residuals(base, Y, p, x, *, quasars="kulkarni2019_m21", absorbers="puchwein2019",
              helium="worseck2019", covariant=True, desi="telfer2002", pahl=False, drop=(),
              gamma2021=False, rates=None, clouds=None, galaxy_alpha=2.0,
              resolution=sf.FIT_RESOLUTION, z_min=hf.Z_MIN, late=None, extra=None, uv=None):
    """Pulls by data set. desi=None leaves the DESI paths out. rates replaces
    bb13_pulls: a function of log10 (model / Becker & Bolton 2013) at their
    seven redshifts that returns the pulls and the common shift. clouds
    replaces the absorber evolution that evolution(x) gives, late is the
    solver's absorber_late, uv holds more of its options, and extra(rei, u,
    out) may change the pulls once the model is solved."""
    src, rei, u = background(base, Y, x, quasars, absorbers, clouds, galaxy_alpha=galaxy_alpha,
                             resolution=resolution, z_min=z_min, absorber_late=late, **(uv or {}))
    out = sf.hydrogen_pulls(rei, u, p, base.bg)
    if covariant:
        r, s = (rates or ql.bb13_pulls)(
            [math.log10(u.rates(z)["Gamma_HI"] / 1e-12) - lg
             - (bb13_gamma_shift(z) if gamma2021 else 0.0) for z, lg, _, _ in BB13_GAMMA])
        out["BeckerBolton2013"], out["BB13_common_shift"] = r, [s]
    he = hf.helium_pulls(u, ql.HELIUM[helium])
    out["HeII_rates"], out["HeII_limits"] = he["rates"], he["limits"]
    for name in ql.MEASURED:
        out[name] = [ql.EXTRA[name](u, x, None)]
    if desi is not None:
        r, s, _ = desi_pulls(u.abs, desi)
        out["DESI_paths"], out["DESI_template_shift"] = r, [s]
    if pahl:
        out["Pahl2021"] = [(src.escape(sf.PAHL2021["z"]) - sf.PAHL2021["escape_fraction"])
                           / sf.PAHL2021["sigma"]]
    for name in drop:
        out.pop(name)
    if extra is not None:
        extra(rei, u, out)
    return out


def _task(task):
    parameter_set, Y, x0, fixed, kw = task
    base, p = sf._context(parameter_set)
    return hf.fit(base, Y, p, x0, fixed=fixed, run=residuals, not_data=NOT_DATA, space=SPACE, **kw)


def xs(f):
    return tuple(f["x"][n] for n in NAMES)


# -- comparisons --------------------------------------------------------------
def lyman_limit_systems(dist, z, depth=2.0):
    """Absorbers per unit redshift whose optical depth at 912 A exceeds depth."""
    n0 = depth / cross_section("HI", E_HI)
    ln = np.linspace(math.log(n0), math.log(10.0) * dist.log_hi, 801)
    f = np.array([10.0 ** dist.log_f(min(v / math.log(10.0), dist.log_hi), z) for v in ln])
    return float((ln[1] - ln[0]) * _simpson(801) @ (f * np.exp(ln)))


def absorber_record(u, bg):
    pulls, shift, model = desi_pulls(u.abs)
    d = dict(rows=[dict(z=r[0], telfer2002=r[2], sigma_telfer2002=r[3], lusso2015=r[4],
                        sigma_lusso2015=r[5], model=m, pull=v)
                   for r, m, v in zip(GAO2025, model, pulls)],
             template_shift=shift, chi2=sum(v * v for v in pulls) + shift * shift, n=len(pulls))
    other = []
    for z, v, a, b, who in OTHER_PATHS:
        f = _h_ratio(bg, z, REF_COSMOLOGY)
        # above z = 5 the path is short and neutral islands add to it
        m = (u.path_at_depth_one(z) if z < 5.0 else u.mean_free_path(z)["912"]) / f
        other.append(dict(z=z, value=v, plus=a, minus=b, source=who, model=m,
                          pull=sf._pull(m, v, a, b)))
    c = CRIGHTON2019
    lls = [dict(z=0.5 * (lo + hi), value=v, plus=a, minus=b,
                model=lyman_limit_systems(u.abs, 0.5 * (lo + hi)))
           for lo, hi, v, a, b in c["rows"]]
    lls.append(dict(z=3.0, value=c["at_z3"], plus=c["sigma_at_z3"], minus=c["sigma_at_z3"],
                    model=lyman_limit_systems(u.abs, 3.0)))
    for r in lls:
        r["pull"] = sf._pull(r["model"], r["value"], r["plus"], r["minus"])
    lo, hi = (lyman_limit_systems(u.abs, z) for z in (2.5, 5.0))
    return dict(desi=d, other_paths=other, lyman_limit=dict(
        rows=lls, index=math.log(hi / lo) / math.log(6.0 / 3.5), measured_index=c["index"],
        sigma_index=c["sigma_index"]),
        paths={f"{z:g}": dict(depth_one=u.path_at_depth_one(z), local=u.mean_free_path(z)["912"])
               for z in (2.4, 3.0, 3.5, 4.0, 4.5)})


def galaxy_record(src):
    """The escaping light of galaxies beside Cain et al. 2025 and Pahl et al. 2021."""
    wide = src.replace(m_lim=CAIN2025["m_lim"])

    def m(z):
        return math.log10(src.n_dot_galaxies(z) / wide.rho_uv(z))
    return dict(cain2025=[dict(z=z, value=v, plus=a, minus=b, model=m(z),
                               pull=sf._pull(m(z), v, a, b)) for z, v, a, b in CAIN2025["values"]],
                cain2025_limits=[dict(z=z, below=v, model=m(z)) for z, v in CAIN2025["limits"]],
                pahl2021=dict(sf.PAHL2021, model=src.escape(sf.PAHL2021["z"])),
                escape={str(z): src.escape(z) for z in (2.4, 3, 4, 5, 6, 8, 10)})


def full(parameter_set, Y, x, label, quasars, clouds=None, late=None, uv=None):
    """Every comparison of quasar_light_check at full resolution, and the new
    ones. clouds, late and uv as in residuals."""
    uv = uv or {}
    clouds = evolution(x) if clouds is None else clouds
    base, p = sf._context(parameter_set)
    b = base.replace(quasars=quasars, escape_curvature=float(x[I_CURVE]))
    out = hf.full_record(b, Y, p, Recombination(base.bg, helium_fraction=Y),
                         Reionization(base.bg, helium_fraction=Y), x, label,
                         absorber_evolution=clouds, absorber_late=late, **uv)
    src, rei, u = background(base, Y, x, quasars, clouds=clouds, z_min=2.0, absorber_late=late, **uv)
    g = 1e12 * u.rates(ql.SHAW2026["z"])["Gamma_HI"]
    out.update(label=label, quasars=quasars, x=dict(zip(NAMES, map(float, x))),
               gaikwad2025=ql.helium_2025(src, rei, u, base.bg),
               shaw2026=dict(model=g, **ql.SHAW2026, pull=ql.EXTRA["shaw2026"](u, x, None)),
               absorbers=absorber_record(u, base.bg), galaxies=galaxy_record(src))
    ratio = [math.log10(u.rates(z)["Gamma_HI"] / 1e-12) - lg for z, lg, _, _ in BB13_GAMMA]
    r, s = ql.bb13_pulls(ratio)
    out["becker_bolton"] = dict(
        z=[row[0] for row in BB13_GAMMA], model_over_measured=[10.0 ** v for v in ratio],
        whitened_pulls=r, common_shift=s, chi2=sum(v * v for v in r) + s * s)
    out["photons"] = {str(z): dict(galaxies=src.n_dot_galaxies(z), quasars=src.n_dot_quasars(z))
                      for z in (2.4, 2.8, 3.2, 3.6, 4.0, 4.4, 4.75, 5.5)}
    return out


def _full(task):
    return full(*task)


# -- the check ----------------------------------------------------------------
PROFILED = ("log10_f6", "kappa", "log10_quasar_scale", "log10_island_radius", "quasar_index",
            "absorber_dex", "absorber_slope")
PROFILE_SIGMAS = (-2.0, -1.0, 1.0, 2.0)


def _curvature(task):
    """Covariance of the free parameters at a fit, (J^T J)^-1 with the steps
    of the search."""
    parameter_set, Y, x, fixed, kw = task
    base, p = sf._context(parameter_set)

    def pulls(v):
        return np.concatenate([np.asarray(r, dtype=float)
                               for r in residuals(base, Y, p, v, **kw).values()])
    free = [i for i in range(len(NAMES)) if i not in fixed]
    f0, cols = pulls(x), []
    for i in free:
        up = list(x)
        up[i] += STEPS[i] if x[i] + STEPS[i] <= BOUNDS[1][i] else -STEPS[i]
        cols.append((pulls(up) - f0) / (up[i] - x[i]))
    J = np.array(cols).T
    return free, np.linalg.inv(J.T @ J)


def profile_starts(x, free, cov):
    """(name, value, start) for each point of the profiles: the parameter held
    at PROFILE_SIGMAS of its error, the others moved to where the parabola
    around the fit has its minimum."""
    out = []
    for n in PROFILED:
        i = free.index(NAMES.index(n))
        for k in PROFILE_SIGMAS:
            v = np.array(x, dtype=float)
            v[free] += k * cov[:, i] / math.sqrt(cov[i, i])
            v = np.clip(v, BOUNDS[0], BOUNDS[1])
            out.append((n, float(v[NAMES.index(n)]), tuple(map(float, v))))
    return out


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
    prev = read(Path(__file__).resolve().parents[1] / "runs" / "quasar_light_check.json")
    x_prev = hf.xs(prev["fit"])
    cov = prev["variants"]["covariant H I errors"]
    start = hf.xs(cov) + (0.0, 0.0, 0.0)
    hold = {I_HE: x_prev[I_HE], I_CURVE: 0.0}      # neither changes the fit; see the variants
    res = dict(solver=SOLVER_VERSION, parameter_set=p.name, helium_mass_fraction=Y,
               environment=dict(python=platform.python_version(), platform=platform.platform(),
                                camb=camb.__version__, numpy=np.__version__,
                                scipy=scipy.__version__),
               fit_resolution=sf.FIT_RESOLUTION, fit_z_min=hf.Z_MIN, parameters=list(NAMES),
               evolution_pivot=EVOLUTION_PIVOT,
               data=dict(gao2025=GAO2025, other_paths=OTHER_PATHS, crighton2019=CRIGHTON2019,
                         cain2025=CAIN2025, pahl2021=sf.PAHL2021))

    def task(x0, fixed=None, **kw):
        return (sf.PARAMETER_SET, Y, tuple(x0), dict(hold if fixed is None else fixed), kw)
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

    # DESI's paths alone: what they ask of the absorbers
    def paths_alone(name, template):
        from scipy.optimize import least_squares

        def fun(v):
            r, s, _ = desi_pulls(absorber_distribution(name, evolution=tuple(v)), template)
            return r + [s]
        o = least_squares(fun, [0.05, -0.9], x_scale=[0.03, 0.4], diff_step=1e-3)
        c = np.linalg.inv(o.jac.T @ o.jac)
        return dict(dex=float(o.x[0]), sigma_dex=float(c[0, 0] ** 0.5), slope=float(o.x[1]),
                    sigma_slope=float(c[1, 1] ** 0.5), chi2=float(2.0 * o.cost), n=len(GAO2025))
    res["paths_alone"] = {}
    for name in ("puchwein2019", "haardt_madau2012"):
        r, s, m = desi_pulls(absorber_distribution(name))
        res["paths_alone"][name] = dict(
            published=dict(chi2=sum(v * v for v in r) + s * s, n=len(r), template_shift=s,
                           model_over_measured=[a / row[2] for a, row in zip(m, GAO2025)]),
            fitted={t: paths_alone(name, t) for t in ("telfer2002", "lusso2015")})
    alone = res["paths_alone"]["puchwein2019"]["fitted"]["telfer2002"]

    # three counts, with the absorbers as published and fitted to DESI's paths
    fixed19 = {**hold, **P19}
    cells = [(q, True) for q in COUNTS] + [(q, False) for q in COUNTS]
    x_desi = at(start, absorber_dex=alone["dex"], absorber_slope=alone["slope"])
    grid = many([task(start, fixed19, quasars=q) if published else task(x_desi, quasars=q)
                 for q, published in cells], "three counts, two sets of absorbers")
    res["counts_and_absorbers"] = [
        dict(_short(f, fixed19 if published else hold, dict(quasars=q)), quasars=q,
             absorbers="published" if published else "fitted")
        for (q, published), f in zip(cells, grid)]
    best = lowest(grid[3:])
    kw = dict(quasars=cells[3 + grid[3:].index(best)][0])
    # a start from the other counts' best fits
    again = many([task(xs(f), **kw) for f in grid[3:] if f is not best], "other starts")
    res["starts"] = [_short(f, hold, kw) for f in [best] + again]
    best = lowest([best] + again)
    free, cov = _curvature(task(xs(best), **kw))
    points = profile_starts(xs(best), free, cov)
    prof = many([task(x, {**hold, NAMES.index(n): v}, **kw) for n, v, x in points], "profiles")
    cand = lowest([best] + prof)
    best = lowest([many([task(xs(cand), **kw)], "polish")[0], cand])
    res["fit"] = dict(best, **hf.physical(best), settings=_short(best, kw=kw)["settings"])
    res["parabolic_errors"] = {NAMES[i]: math.sqrt(cov[j, j]) for j, i in enumerate(free)}
    res["profiles"] = {}
    for n in PROFILED:
        pts = sorted([(v, q) for (m, v, _), q in zip(points, prof) if m == n]
                     + [(best["x"][n], best)], key=lambda t: t[0])
        res["profiles"][n] = dict(
            points=[dict(value=v, chi2_total=q["chi2_total"], x=q["x"]) for v, q in pts],
            interval_68=sf.interval([(v, q["chi2_total"]) for v, q in pts], best["x"][n],
                                    best["chi2_total"], parabolic=True))
    xm = xs(best)

    free_curve = {I_HE: hold[I_HE]}
    k18 = xs(grid[3])
    variants = {
        # galaxies free to change with redshift
        "escape fraction with curvature": (xm, free_curve, kw),
        "the same, with Pahl et al. 2021": (xm, free_curve, dict(kw, pahl=True)),
        "Pahl et al. 2021, no curvature": (xm, None, dict(kw, pahl=True)),
        "curvature, published absorbers, M < -18": (
            at(k18, absorber_dex=0.0, absorber_slope=0.0), {**free_curve, **P19},
            dict(quasars="kulkarni2019_m18")),
        "curvature, M < -18": (k18, free_curve, dict(quasars="kulkarni2019_m18")),
        # absorbers
        "DESI paths with the Lusso et al. 2015 template": (xm, None, dict(kw, desi="lusso2015")),
        "HM12 absorbers": (at(xm, absorber_dex=xm[I_DEX] - 0.03), None,
                           dict(kw, absorbers="haardt_madau2012")),
        # H I rates
        "without Gaikwad et al. 2023": (xm, None, dict(kw, drop=("Gaikwad2023", "Gaikwad2023_late"))),
        "gas slopes of Gaikwad et al. 2021": (xm, None, dict(kw, gamma2021=True)),
        "independent H I errors": (xm, None, dict(kw, covariant=False)),
        # helium and galaxies' spectrum
        "He II rates of Gaikwad et al. 2025": (xm, None, dict(kw, helium="gaikwad2025")),
        "He II islands free": (xm, {I_CURVE: 0.0}, kw),
        "galaxy index 1": (xm, None, dict(kw, galaxy_alpha=1.0)),
        "galaxy index 3": (xm, None, dict(kw, galaxy_alpha=3.0)),
    }
    vfits = many([task(x, f, **k) for x, f, k in variants.values()], "variants")
    res["variants"] = {name: _short(f, fx or hold, k)
                       for (name, (_, fx, k)), f in zip(variants.items(), vfits)}

    # full resolution: this fit, the last one, and Shen et al.'s count
    runs = [("rate shape", xm, kw["quasars"]),
            ("measured quasars", x_prev + (0.0, 0.0, 0.0), "kulkarni2019_m18")]
    runs += [(f"{q}, fitted absorbers", xs(f), q) for (q, _), f in zip(cells[3:], grid[3:])
             if q != kw["quasars"]]
    recs = sf.fit_many([(sf.PARAMETER_SET, Y, x, label, q) for label, x, q in runs],
                       workers, run=_full)
    print(f"{time.time() - t0:.0f} s: full-resolution models", flush=True)
    res["models"] = {m["label"]: m for m in recs}
    return res


def replay(out, rtol=1e-6):
    """Recompute the pulls at the stored fit and compare."""
    r = read(Path(out) / "rate_shape_check.json")
    base, p = sf._context(r["parameter_set"])
    f = r["fit"]
    got = residuals(base, r["helium_mass_fraction"], p, xs(f), **f["settings"])
    if {k: len(v) for k, v in got.items()} != {k: len(v) for k, v in f["pulls"].items()}:
        raise ValueError("rate shape mismatch in the data sets")
    for k, vals in got.items():
        for i, (a, b) in enumerate(zip(vals, f["pulls"][k])):
            if not math.isclose(a, b, rel_tol=rtol, abs_tol=1e-8):
                raise ValueError(f"rate shape mismatch at {k}[{i}] ({a} vs {b})")
    others = [s["chi2_total"] for s in r["starts"]]
    others += [pt["chi2_total"] for prof in r["profiles"].values() for pt in prof["points"]]
    if f["chi2_total"] > min(others) + 1e-9:
        raise ValueError("the stored fit is not the lowest chi2 found")


def report(res):
    show = ("f6", "kappa", "quasar_scale", "island_radius_cmpc", "quasar_index")

    def line(label, f):
        x = f["x"]
        print(label, "chi2 %.2f (%d)" % (f["chi2_total"], f["n_data"]),
              {k: round(f[k], 3) for k in show},
              "absorbers %.3f %.2f curve %.2f" % (x["absorber_dex"], x["absorber_slope"],
                                                  x["escape_curvature"]),
              "f3 %.3f" % (f["escape_fraction_at"]["3"]),
              {k: round(v, 2) for k, v in f["chi2"].items()}, f["at_bound"])
    for name, a in res["paths_alone"].items():
        print(name, "published chi2 %.0f" % a["published"]["chi2"],
              {t: {k: round(v, 3) for k, v in f.items()} for t, f in a["fitted"].items()})
    for g in res["counts_and_absorbers"]:
        line(f"{g['quasars']}, {g['absorbers']} absorbers", g)
    line("fit", res["fit"])
    for s in res["starts"]:
        print("   start %.3f" % s["chi2_total"])
    for n, prof in res["profiles"].items():
        iv = prof["interval_68"]
        print("   profile", n, [(round(pt["value"], 3), round(pt["chi2_total"], 2))
                                for pt in prof["points"]],
              "68%%: %.3f .. %.3f" % (iv["lower"]["value"], iv["upper"]["value"]),
              iv["lower"]["closed"], iv["upper"]["closed"])
    for k, v in res["variants"].items():
        line(k, v)
    for k, m in res["models"].items():
        b, a, g = m["becker_bolton"], m["absorbers"], m["galaxies"]
        s = m["reionization"]["summary"]
        print(k, "tau %.4f" % s["tau"], "H %.2f He half %.2f full %.2f" % (
            s["z_HII_full"], s["z_HeIII_half"], s["z_HeIII_full"]))
        print("    BB13 chi2 %.1f" % b["chi2"], [round(v, 2) for v in b["model_over_measured"]])
        print("    DESI chi2 %.1f shift %.2f" % (a["desi"]["chi2"], a["desi"]["template_shift"]),
              "other", [(r["z"], r["value"], round(r["model"], 2), round(r["pull"], 1))
                        for r in a["other_paths"]])
        print("    LLS", [(round(r["z"], 2), r["value"], round(r["model"], 2)) for r in
                          a["lyman_limit"]["rows"]], "index %.2f" % a["lyman_limit"]["index"])
        print("    galaxies", [(r["z"], r["value"], round(r["model"], 2)) for r in g["cain2025"]],
              [(r["z"], r["below"], round(r["model"], 2)) for r in g["cain2025_limits"]],
              "f_esc(3) %.3f" % g["pahl2021"]["model"])
        print("    makan", round(m["helium"]["makan2022"]["chi2_rates"], 2), "gaikwad2025",
              {n: round(v.get("chi2", v.get("chi2_rates", 0.0)), 2)
               for n, v in m["gaikwad2025"].items() if isinstance(v, dict) and "rows" in v},
              m["gaikwad2025"]["HeII_volume"])
        print("    shaw2026 model %.2f pull %.2f" % (m["shaw2026"]["model"], m["shaw2026"]["pull"]))
        print("    emissivity", {n: (round(v["chi2"], 1), v["n"]) for n, v in m["emissivity"].items()},
              "mfp", {n: (round(v["chi2"], 1), v["n"]) for n, v in
                      m["uv_background"]["data"]["mean_free_path"].items()})
        for name, gas in (("first", m["uv_background"]["gas"]), ("overlap", m["gas_with_fog"])):
            print("    gas", name, {n: round(v) for n, v in gas["T0"].items()},
                  {n: (round(v["chi2_T0"], 1), round(v["mean_ratio_T0"], 2))
                   for n, v in gas["temperature_data"].items()})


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
    write(args.out / "rate_shape_check.json", res)
    report(res)
    print(f"{time.time() - t0:.0f} s with {args.workers} workers")


if __name__ == "__main__":
    main()
