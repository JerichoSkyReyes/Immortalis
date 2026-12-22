"""Fit the escape fraction of galaxies, the quasar emissivity and the size of
the last neutral islands to the measured H I photoionization rate, Planck's
optical depth, the measured neutral fractions and the mean free path at
z = 6, with the ultraviolet background in the loop.

UV_BACKGROUND.md found that the measured galaxies and quasars give 0.5 dex
more H I photoionization than the Lyman-alpha forest measurements at
z = 2.4-4.75, while the mean free path matches. ionizing_sources_check
fitted the escape fraction to emissivities that were themselves derived from
those rates with an assumed mean free path and spectrum. Here the rates are
fitted directly: reionization and the background are solved again for each
trial set of sources.

Four parameters, fitted by least squares (scipy, trust-region reflective):

  f6      escape fraction at z = 6
  kappa   f_esc = f6 [(1 + z) / 7]^kappa (capped at 1)
  s_q     factor on the Kulkarni et al. 2019 quasar emissivity
  R       comoving radius of the neutral islands before overlap
          (island_radius_cmpc of uv_background)

The islands are part of the fit because a uniform neutral fog makes the
fitted rates jump: just after overlap Gamma_HI changes by about 30% when the
end of reionization crosses a redshift node of the background, at the
default resolution as at half of it. With islands the rates change smoothly.

Fitted data (27 points): Planck 2018's tau, neutral fraction set A of
reionization_check (six points, two of them upper limits), the H I
photoionization rates of Becker & Bolton 2013 (seven, z = 2.4-4.75) and
Gaikwad et al. 2023 (twelve, z = 4.9-6.0), and Becker et al. 2021's 912 A
mean free path at z = 6. Not fitted, and kept as independent checks: the
three emissivity sets, the other mean free paths, the forest temperatures
(whose five sets disagree with one another by up to a factor of two), the
escape fraction and galaxy emissivity measured at z ~ 3 (Pahl et al. 2021)
and the end of helium reionization (Worseck et al. 2016).

The chi2 surface has a shallow valley along kappa and s_q, and the
background's redshift grid leaves steps of order 0.05 in chi2, so a single
least-squares run stops short of the minimum and its Jacobian errors are not
reliable. The check therefore fits from four starts, then refits on a grid
of fixed values of each parameter (a profile) and takes the 68% range where
chi2 rises by 1. The lowest chi2 found anywhere is polished by one more
free fit, the profiles are run again from that fit, and each profile point
keeps the lower of its two chi2. The fits use a background at half the default resolution (0.5% in
Gamma_HI); every reported model is then run at full resolution.

Variants refit with one choice changed: galaxy spectral index 1 and 3, the
HM12 absorbers, and no mean free path in the fit. For the fiducial and
fitted sources the 912 A mean free path at z = 6 is also tabulated for
island radii from 0.1 to 30 comoving Mpc and for the fog.

    python -m validation.source_fit_check [--workers N]

Needs numpy, scipy and camb (for the helium fraction, as the other checks).
Writes runs/source_fit_check.json; takes about 25 minutes with four workers.
The result does not depend on the number of workers.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import math
import os
from pathlib import Path
import platform
import time

import numpy as np

from immortalis.cosmology import Background
from immortalis.ionizing_sources import IonizingSources, SourceReionization
from immortalis.parameters import get_parameters
from immortalis.recombination import Recombination
from immortalis.reionization import Reionization
from immortalis.uv_background import E_HEII, E_HI, SOLVER_VERSION, _H_ERG, from_sources
from .ionizing_sources_check import (FIDUCIAL, describe, emissivity_section,
                                     neutral_section)
from .qualification import read, write
from .recombination_check import BBN_TABLE, bbn_helium
from .reionization_check import NEUTRAL_FRACTION
from .uv_background_check import (BB13_GAMMA, GAIKWAD2023, REF_COSMOLOGY, _h_ratio,
                                  model_record)

PARAMETER_SET = "planck18_TTTEEE_lowE_lensing_BAO"
FIT_RESOLUTION = 70
GAIKWAD_Z_EARLY = 5.5        # Gaikwad et al.'s points above this are reported apart
NEUTRAL_A = [r for r in NEUTRAL_FRACTION if "A" in r["fit"]]
NAMES = ("log10_f6", "kappa", "log10_quasar_scale", "log10_island_radius")
BOUNDS = ([-2.0, -3.0, -1.5, -1.5], [0.0, 4.0, 1.0, 1.5])
X_SCALE = (0.2, 0.5, 0.2, 0.3)
# Becker et al. 2021, Sect. 4: 912 A mean free path at z = 6, proper Mpc in
# (h, Omega_m) = (0.7, 0.3): 0.75 +0.65 -0.45
BECKER2021_Z6 = (6.0, 0.75, 0.65, 0.45)
FIXED_STARTS = {
    "first fit, uniform fog": (-0.877, 1.96, -0.58, 0.0),
    "high": (-1.0, 3.0, -0.8, 0.5),
    "low": (-0.7, 1.0, -0.3, -0.5),
}
PROFILES = {
    "log10_f6": [round(-1.0 + 0.03 * i, 6) for i in range(9)],
    "kappa": [round(1.25 + 0.25 * i, 6) for i in range(7)],
    "log10_quasar_scale": [round(-1.45 + 0.15 * i, 6) for i in range(9)],
    "log10_island_radius": [round(-0.35 + 0.15 * i, 6) for i in range(7)],
}
SETS = ("tau", "neutral_A", "BeckerBolton2013", "Gaikwad2023", "Gaikwad2023_late",
        "Becker2021_mfp_z6")


def sources(base, x):
    return base.replace(escape_fraction=10.0 ** x[0], escape_slope=float(x[1]),
                        quasar_scale=10.0 ** x[2])


def island_radius(x):
    """Comoving Mpc, or None (uniform fog) for a three-parameter x."""
    return 10.0 ** x[3] if len(x) > 3 and x[3] is not None else None


def _pull(model, value, plus, minus):
    return (model - value) / (plus if model > value else minus)


def becker_z6(bg):
    z, l6, lp, lm = BECKER2021_Z6
    f = _h_ratio(bg, z, REF_COSMOLOGY)
    return dict(mfp_pmpc=l6 * f, plus=lp * f, minus=lm * f)


def residuals(base, Y, p, x, *, resolution=FIT_RESOLUTION, mfp_z6=True, **uv):
    """Pulls of tau, the neutral fractions, the two Gamma_HI sets and the
    mean free path at z = 6. x has four entries (islands) or three (fog)."""
    src = sources(base, x)
    rei = SourceReionization(src, helium_fraction=Y)
    u = from_sources(src, reionization=rei, helium_fraction=Y, resolution=resolution,
                     island_radius_cmpc=island_radius(x), **uv)
    return hydrogen_pulls(rei, u, p, base.bg, mfp_z6)


def hydrogen_pulls(rei, u, p, bg, mfp_z6=True):
    """The pulls of `residuals` for a solved ionization history and background."""
    out = {"tau": [(rei.tau - p.tau_reio) / p.sigma["tau_reio"]]}
    nf = []
    for r in NEUTRAL_A:
        m = rei.x_HI(r["z"])
        if r.get("upper_limit"):
            nf.append(max(0.0, (m - r["value"]) / r["plus"]))
        else:
            nf.append(_pull(m, r["value"], r["plus"], r["minus"]))
    out["neutral_A"] = nf
    out["BeckerBolton2013"] = [
        _pull(math.log10(u.rates(z)["Gamma_HI"] / 1e-12), lg, plus, minus)
        for z, lg, plus, minus in BB13_GAMMA]
    g = [(z, _pull(u.rates(z)["Gamma_HI"] / 1e-12, gv, gp, gm))
         for z, (gv, gp, gm), _ in GAIKWAD2023]
    out["Gaikwad2023"] = [v for z, v in g if z <= GAIKWAD_Z_EARLY + 1e-9]
    out["Gaikwad2023_late"] = [v for z, v in g if z > GAIKWAD_Z_EARLY + 1e-9]
    if mfp_z6:
        b = becker_z6(bg)
        out["Becker2021_mfp_z6"] = [_pull(u.mean_free_path(BECKER2021_Z6[0])["912"],
                                          b["mfp_pmpc"], b["plus"], b["minus"])]
    return out


def chi2_sets(r):
    return {k: float(sum(v * v for v in vals)) for k, vals in r.items()}


def fit(base, Y, p, x0, fixed=None, **kw):
    """Least squares over the parameters not in `fixed` ({index: value})."""
    from scipy.optimize import least_squares
    fixed = dict(fixed or {})
    free = [i for i in range(len(NAMES)) if i not in fixed]
    x_full = np.asarray(x0, dtype=float).copy()
    for i, v in fixed.items():
        x_full[i] = v
    calls = [0]

    def fun(z):
        calls[0] += 1
        x = x_full.copy()
        x[free] = z
        r = residuals(base, Y, p, x, **kw)
        return np.concatenate([np.asarray(v, dtype=float) for v in r.values()])
    t0 = time.time()
    res = least_squares(fun, x_full[free], diff_step=0.02, xtol=1e-4, ftol=1e-6,
                        bounds=([BOUNDS[0][i] for i in free], [BOUNDS[1][i] for i in free]),
                        x_scale=[X_SCALE[i] for i in free])
    x = x_full.copy()
    x[free] = res.x
    pulls = residuals(base, Y, p, x, **kw)
    chi2 = chi2_sets(pulls)
    return dict(
        x={n: float(v) for n, v in zip(NAMES, x)},
        fixed={NAMES[i]: float(v) for i, v in fixed.items()},
        at_bound={NAMES[i]: bool(abs(x[i] - BOUNDS[0][i]) < 1e-6 or abs(x[i] - BOUNDS[1][i]) < 1e-6)
                  for i in free},
        f6=10.0 ** x[0], kappa=float(x[1]), quasar_scale=10.0 ** x[2],
        island_radius_cmpc=10.0 ** x[3],
        escape_fraction_at={str(z): min(1.0, 10.0 ** x[0] * ((1 + z) / 7.0) ** x[1])
                            for z in (3, 4, 5, 6, 7, 8, 10)},
        chi2=chi2, chi2_total=float(sum(chi2.values())),
        n_data=int(sum(len(v) for v in pulls.values())), n_free=len(free),
        pulls=pulls, evaluations=calls[0], seconds=time.time() - t0,
        status=int(res.status), message=str(res.message))


# -- parallel fits ------------------------------------------------------------
_CONTEXT = {}


def _context(parameter_set):
    if parameter_set not in _CONTEXT:
        p = get_parameters(parameter_set)
        _CONTEXT[parameter_set] = (IonizingSources(Background(p), **FIDUCIAL), p)
    return _CONTEXT[parameter_set]


def _fit_task(task):
    parameter_set, Y, x0, fixed, kw = task
    base, p = _context(parameter_set)
    return fit(base, Y, p, x0, fixed=fixed, **kw)


def fit_many(tasks, workers, run=_fit_task):
    """Independent fits; each is deterministic, so the order of completion
    and the number of workers do not change the results."""
    if workers <= 1:
        return [run(t) for t in tasks]
    with ProcessPoolExecutor(max_workers=workers) as ex:
        return list(ex.map(run, tasks))


# -- profiles -----------------------------------------------------------------
def interval(points, best_value, chi2_min, level=1.0, parabolic=False):
    """Where the profile chi2 rises by `level` on each side of the best value,
    by linear interpolation between grid points. A side that never rises that
    far within the grid is open and reports the last grid value.

    parabolic interpolates the square root of the rise instead, which is
    exact for a parabola; on a coarse grid the linear form is too narrow."""
    pts = sorted([(v, c) for v, c in points if v != best_value] + [(best_value, chi2_min)])
    i0 = pts.index((best_value, chi2_min))

    def walk(step):
        prev, j = pts[i0], i0 + step
        while 0 <= j < len(pts):
            v, c = pts[j]
            if c - chi2_min >= level:
                pv, pc = prev
                if parabolic:
                    a, b = (math.sqrt(max(q - chi2_min, 0.0)) for q in (pc, c))
                    t = (math.sqrt(level) - a) / (b - a)
                else:
                    t = (chi2_min + level - pc) / (c - pc)
                return dict(value=pv + t * (v - pv), closed=True)
            prev, j = pts[j], j + step
        return dict(value=prev[0], closed=False)
    return dict(lower=walk(-1), upper=walk(+1), level=level)


# -- unfitted checks ----------------------------------------------------------
# Pahl et al. 2021 (abstract): sample-averaged absolute escape fraction
# 0.06 +- 0.01 of z ~ 3 galaxies (Keck Lyman Continuum Spectroscopic Survey)
# and a galaxy Lyman-continuum emissivity of about 5.5e24 erg/s/Hz/Mpc^3.
# Worseck et al. 2016 (abstract): He II fractions below 0.01 at z ~ 3.4 from
# the He II Lyman-alpha forest.
PAHL2021 = dict(z=3.0, escape_fraction=0.06, sigma=0.01, galaxy_emissivity=5.5e24)
WORSECK2016 = dict(z=3.4, x_HeII_below=0.01)


def independent(base, Y, models):
    """Data that no fit used: the escape fraction and galaxy emissivity
    measured at z ~ 3 and the end of helium reionization."""
    r_cut = E_HEII / E_HI
    out = dict(pahl2021=PAHL2021, worseck2016=WORSECK2016, models={})
    for label, x in models.items():
        src = sources(base, x)
        rei = SourceReionization(src, helium_fraction=Y)
        n3 = src.n_dot_galaxies(PAHL2021["z"])
        eps = {f"index {a:g}": n3 * _H_ERG * a / (1.0 - r_cut ** (-a)) for a in (1.0, 2.0, 3.0)}
        out["models"][label] = dict(
            x=[float(v) for v in x],
            escape_fraction_z3=src.escape(PAHL2021["z"]),
            galaxy_emissivity_912_z3=eps,
            quasar_emissivity_912_z3=src.epsilon_912(PAHL2021["z"]),
            x_HeII_z3p4=1.0 - rei.Q_HeIII(WORSECK2016["z"]),
            z_HeIII_half=rei.redshift_at(0.5, "HeIII"),
            z_HeIII_full=rei.summary()["z_HeIII_full"])
    return out


def full_record(base, Y, p, rec, tanh, f, label, **kw):
    """Every comparison at full resolution for fitted parameters."""
    x = tuple(f["x"][n] for n in NAMES)
    src = sources(base, x)
    rei = SourceReionization(src, helium_fraction=Y)
    u, rec_uv = model_record(src, Y, p, rec, label, island_radius_cmpc=island_radius(x), **kw)
    m6 = u.mean_free_path(BECKER2021_Z6[0])["912"]
    b = becker_z6(base.bg)
    # The gas parcel of igm.py takes the volume-averaged rates. With islands
    # those are the rates inside ionized regions, so the mean-density parcel
    # stands for gas ionized by the first sources; with the fog it is ionized
    # only as the volume finishes. Both bound the gas the forest sees.
    _, fog = model_record(src, Y, p, rec, label + ", uniform fog", **kw)
    g = fog["gas"]
    gas_fog = dict(summary=g["summary"], T0=g["T0"], thermal_state=g["thermal_state"],
                   temperature_data={k: {kk: v[kk] for kk in ("n", "chi2_T0", "chi2_gamma",
                                                              "mean_ratio_T0")}
                                     for k, v in g["temperature_data"].items()})
    return dict(
        uv_background=rec_uv,
        gas_with_fog=gas_fog,
        mfp912_z6=dict(model=m6, becker2021=b,
                       pull=_pull(m6, b["mfp_pmpc"], b["plus"], b["minus"])),
        reionization=dict(summary=describe(rei, p), neutral_fraction=neutral_section(rei, tanh)),
        emissivity={k: dict(chi2=v["chi2"], n=v.get("n", len(v.get("rows", []))))
                    for k, v in emissivity_section(src).items()},
        photons_at_2p4=dict(galaxies=src.n_dot_galaxies(2.4), quasars=src.n_dot_quasars(2.4)))


ISLAND_RADII = (None, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0)     # comoving Mpc; None = uniform fog


def islands(base, Y, p, models):
    """The 912 A mean free path at z = 6 and Gamma_HI at z = 5.6-6.0 for the
    given sources with other island radii, and with the fog."""
    b = becker_z6(base.bg)
    out = dict(becker2021_z6=b, models={})
    for label, x in models.items():
        src = sources(base, x)
        rei = SourceReionization(src, helium_fraction=Y)
        rows = []
        for R in ISLAND_RADII:
            u = from_sources(src, reionization=rei, helium_fraction=Y,
                             resolution=FIT_RESOLUTION, island_radius_cmpc=R)
            m6 = u.mean_free_path(6.0)["912"]
            late = [(z, g, gp, gm) for z, (g, gp, gm), _ in GAIKWAD2023
                    if z > GAIKWAD_Z_EARLY + 1e-9]
            pulls = [_pull(u.rates(z)["Gamma_HI"] / 1e-12, g, gp, gm) for z, g, gp, gm in late]
            rows.append(dict(radius_cmpc=R, mfp912_z6=m6,
                             mfp912_z5p5=u.mean_free_path(5.5)["912"],
                             pull_becker2021_z6=_pull(m6, b["mfp_pmpc"], b["plus"], b["minus"]),
                             Gamma_HI_z6=u.rates(6.0)["Gamma_HI"],
                             chi2_gaikwad_z5p6_6p0=sum(v * v for v in pulls)))
        out["models"][label] = dict(x=[float(v) for v in x[:3]], Q_HII_z6=rei.Q_HII(6.0),
                                    radii=rows)
    return out


def _brief(f):
    return dict(x=f["x"], chi2_total=f["chi2_total"], chi2=f["chi2"],
                evaluations=f["evaluations"], status=f["status"])


def check(workers=1):
    import camb
    import scipy
    p = get_parameters(PARAMETER_SET)
    base, _ = _context(PARAMETER_SET)
    bg = base.bg
    Y = bbn_helium(p)
    rec = Recombination(bg, helium_fraction=Y)
    tanh = Reionization(bg, helium_fraction=Y)
    prev = read(Path(__file__).resolve().parents[1] / "runs" / "ionizing_sources_check.json")
    j = prev["fit_evolving_joint"]["fit"]
    joint = (math.log10(j["f6"]), j["kappa"], 0.0)
    fiducial = (math.log10(0.2), 0.0, 0.0)
    starts = {"earlier emissivity fit, quasars x 1": joint + (0.0,), **FIXED_STARTS}
    res = dict(solver=SOLVER_VERSION, parameter_set=p.name, helium_mass_fraction=Y,
               helium_source=f"CAMB {camb.__version__} bbn table {BBN_TABLE}",
               environment=dict(python=platform.python_version(), platform=platform.platform(),
                                camb=camb.__version__, numpy=np.__version__,
                                scipy=scipy.__version__),
               fit_resolution=FIT_RESOLUTION, gaikwad_z_early=GAIKWAD_Z_EARLY,
               becker2021_z6=becker_z6(bg), parameters=list(NAMES),
               starts={k: list(v) for k, v in starts.items()},
               start_source="ionizing_sources_check fit_evolving_joint; the first fit of this "
                            "check with the uniform fog; two distant points")
    # earlier models with the uniform fog, on the same 27 points
    res["previous_at_fit_resolution"] = {
        label: dict(x=list(x), chi2=chi2_sets(residuals(base, Y, p, x)))
        for label, x in (("fiducial, fog", fiducial), ("earlier emissivity fit, fog", joint))}

    def task(x0, fixed=None, **kw):
        return (PARAMETER_SET, Y, tuple(x0), fixed, kw)
    start_fits = fit_many([task(x) for x in starts.values()], workers)
    res["start_fits"] = {k: _brief(f) for k, f in zip(starts, start_fits)}
    b0 = min(start_fits, key=lambda f: f["chi2_total"])
    xb0 = [b0["x"][n] for n in NAMES]

    pkeys = [(i, name, v) for i, name in enumerate(NAMES) for v in PROFILES[name]]

    def profile_pass(x_start, label):
        fits = fit_many([task(x_start, {i: v}) for i, _, v in pkeys], workers)
        return [dict(f, profile_start=label) for f in fits]

    def polish(found):
        """One more free fit from the lowest chi2 found so far."""
        cand = min(found, key=lambda f: f["chi2_total"])
        polished = fit(base, Y, p, [cand["x"][n] for n in NAMES])
        better = polished["chi2_total"] <= cand["chi2_total"]
        out = polished if better else cand
        return dict(out, polished_from=dict(x=cand["x"], chi2_total=cand["chi2_total"]),
                    polish_improved=better)

    # Profiles twice: from the best start, then from the polished fit. Each
    # point keeps the lower chi2 of the two passes.
    pass1 = profile_pass(xb0, "best start")
    best1 = polish(start_fits + pass1)
    pass2 = profile_pass([best1["x"][n] for n in NAMES], "first polished fit")
    prof_fits = [min(a, b, key=lambda f: f["chi2_total"]) for a, b in zip(pass1, pass2)]
    best = min([best1, polish([best1] + prof_fits)], key=lambda f: f["chi2_total"])
    res["polish"] = dict(first=dict(x=best1["x"], chi2_total=best1["chi2_total"]),
                         profile_points_improved_by_second_pass=sum(
                             b["chi2_total"] < a["chi2_total"] - 1e-9 for a, b in zip(pass1, pass2)))
    chi2_min = best["chi2_total"]
    pkeys = [(name, v) for _, name, v in pkeys]
    profiles = {}
    for i, name in enumerate(NAMES):
        pts = [(v, f) for (n, v), f in zip(pkeys, prof_fits) if n == name]
        profiles[name] = dict(
            points=[dict(value=v, chi2_total=f["chi2_total"], x=f["x"],
                         evaluations=f["evaluations"], start=f["profile_start"])
                    for v, f in pts],
            interval_68=interval([(v, f["chi2_total"]) for v, f in pts], best["x"][name],
                                 chi2_min))
    res["profiles"] = profiles
    res["fit"] = best
    xb = tuple(best["x"][n] for n in NAMES)
    res["best"] = full_record(base, Y, p, rec, tanh, best,
                              "fit to Gamma_HI, tau, x_HI and the mean free path at z = 6")

    variants = {"galaxy index 1": dict(galaxy_alpha=1.0),
                "galaxy index 3": dict(galaxy_alpha=3.0),
                "HM12 absorbers": dict(absorbers="haardt_madau2012"),
                "no mean free path in the fit": dict(mfp_z6=False)}
    vfits = fit_many([task(xb, None, **kw) for kw in variants.values()], workers)
    res["variants"] = {k: dict(_brief(f), settings=kw, f6=f["f6"], quasar_scale=f["quasar_scale"],
                               island_radius_cmpc=f["island_radius_cmpc"], n_data=f["n_data"])
                       for (k, kw), f in zip(variants.items(), vfits)}

    # the largest quasar factor inside the 68% range, for the helium check
    within = [pt for pt in profiles["log10_quasar_scale"]["points"]
              if pt["chi2_total"] - chi2_min <= 1.0]
    models = {"fiducial": fiducial, "best fit": xb[:3]}
    if within:
        top = max(within, key=lambda pt: pt["value"])
        models["largest quasar factor within the 68% range"] = tuple(
            top["x"][n] for n in NAMES[:3])
    res["independent"] = independent(base, Y, models)
    res["islands"] = islands(base, Y, p, {"fiducial": fiducial, "best fit": xb[:3]})
    return res


def replay(out, rtol=1e-6):
    """Recompute the pulls at the stored best fit and compare."""
    rec_json = read(Path(out) / "source_fit_check.json")
    p = get_parameters(rec_json["parameter_set"])
    Y = rec_json["helium_mass_fraction"]
    base = IonizingSources(Background(p), **FIDUCIAL)
    f = rec_json["fit"]
    x = tuple(f["x"][n] for n in NAMES)
    r = residuals(base, Y, p, x)
    for k, vals in r.items():
        if len(vals) != len(f["pulls"][k]):
            raise ValueError(f"source fit mismatch in the size of {k}")
        for i, (a, b) in enumerate(zip(vals, f["pulls"][k])):
            if not math.isclose(a, b, rel_tol=rtol, abs_tol=1e-9):
                raise ValueError(f"source fit mismatch at {k}[{i}] ({a} vs {b})")
    others = [s["chi2_total"] for s in rec_json["start_fits"].values()]
    others += [pt["chi2_total"] for prof in rec_json["profiles"].values() for pt in prof["points"]]
    if f["chi2_total"] > min(others) + 1e-9:
        raise ValueError("the stored best fit is not the lowest chi2 found")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("runs"))
    ap.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1),
                    help="processes for the independent fits (default: up to 4)")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    res = check(max(1, args.workers))
    write(args.out / "source_fit_check.json", res)
    for label, v in res["previous_at_fit_resolution"].items():
        print(label, "chi2", round(sum(v["chi2"].values()), 1),
              {k: round(c, 1) for k, c in v["chi2"].items()})
    for label, v in res["start_fits"].items():
        print("start", label, {k: round(c, 3) for k, c in v["x"].items()},
              "chi2 %.3f" % v["chi2_total"], "evaluations", v["evaluations"])
    f = res["fit"]
    print("fit", {k: round(v, 3) for k, v in f["x"].items()}, "chi2 %.3f" % f["chi2_total"],
          "for", f["n_data"], "points, polish improved", f["polish_improved"])
    print("   f6 %.3f kappa %.2f quasar scale %.3f radius %.2f cMpc" % (
        f["f6"], f["kappa"], f["quasar_scale"], f["island_radius_cmpc"]),
        "f_esc", {k: round(v, 3) for k, v in f["escape_fraction_at"].items()})
    print("   chi2", {k: round(v, 2) for k, v in f["chi2"].items()})
    for name, prof in res["profiles"].items():
        iv = prof["interval_68"]
        print("   profile", name, [(pt["value"], round(pt["chi2_total"], 2)) for pt in prof["points"]],
              "68%%: %.3f%s .. %.3f%s" % (iv["lower"]["value"], "" if iv["lower"]["closed"] else " (open)",
                                          iv["upper"]["value"], "" if iv["upper"]["closed"] else " (open)"))
    b = res["best"]
    s = b["reionization"]["summary"]
    print("best: tau %.4f" % s["tau"], "z_HII_full %.3f" % s["z_HII_full"],
          "z_HeIII_full %.3f" % s["z_HeIII_full"], "mfp z6 %.3f (pull %.2f)" % (
              b["mfp912_z6"]["model"], b["mfp912_z6"]["pull"]))
    d = b["uv_background"]["data"]
    print("   Gamma", {k: (round(v["chi2"], 1), v["n"], round(v["mean_log10_ratio"], 3))
                       for k, v in d["Gamma_HI"].items()})
    print("   mfp", {k: (round(v["chi2"], 1), v["n"]) for k, v in d["mean_free_path"].items()})
    print("   emissivity", {k: (round(v["chi2"], 1), v["n"]) for k, v in b["emissivity"].items()})
    g = b["uv_background"]["gas"]
    print("   gas", {k: (round(v, 3) if isinstance(v, float) else v)
                     for k, v in g["summary"].items()})
    print("   T0", {k: round(v) for k, v in g["T0"].items()},
          {k: (round(v["chi2_T0"], 1), round(v["mean_ratio_T0"], 3))
           for k, v in g["temperature_data"].items()})
    g = b["gas_with_fog"]
    print("   with the fog: gas", {k: (round(v, 3) if isinstance(v, float) else v)
                                  for k, v in g["summary"].items()})
    print("   T0", {k: round(v) for k, v in g["T0"].items()},
          {k: (round(v["chi2_T0"], 1), round(v["mean_ratio_T0"], 3))
           for k, v in g["temperature_data"].items()})
    print("   photons at 2.4", b["photons_at_2p4"])
    for label, m in res["independent"]["models"].items():
        print("independent", label, "f_esc(3) %.3f" % m["escape_fraction_z3"],
              {k: "%.2e" % v for k, v in m["galaxy_emissivity_912_z3"].items()},
              "x_HeII(3.4) %.3f" % m["x_HeII_z3p4"], "He III half/full",
              m["z_HeIII_half"], m["z_HeIII_full"])
    for label, m in res["islands"]["models"].items():
        print("islands", label, "Q_HII(6) %.3f" % m["Q_HII_z6"],
              [(r["radius_cmpc"], round(r["mfp912_z6"], 3), round(r["pull_becker2021_z6"], 2),
                round(r["chi2_gaikwad_z5p6_6p0"], 1)) for r in m["radii"]])
    for name, v in res["variants"].items():
        print(name, {k: round(c, 3) for k, c in v["x"].items()},
              "chi2 %.2f" % v["chi2_total"], "points", v["n_data"])
    print(f"{time.time() - t0:.0f} s with {args.workers} workers")


if __name__ == "__main__":
    main()
