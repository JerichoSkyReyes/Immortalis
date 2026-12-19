"""Fit the escape fraction of galaxies and the quasar emissivity to the
measured H I photoionization rate, Planck's optical depth and the measured
neutral fractions together, with the ultraviolet background in the loop.

UV_BACKGROUND.md found that the measured galaxies and quasars give 0.5 dex
more H I photoionization than the Lyman-alpha forest measurements at
z = 2.4-4.75, while the mean free path matches. ionizing_sources_check
fitted the escape fraction to emissivities that were themselves derived from
those rates with an assumed mean free path and spectrum. Here the rates are
fitted directly: the background is solved for each trial set of sources.

Three parameters, fitted by least squares (scipy, trust-region reflective):

  f6      escape fraction at z = 6
  kappa   f_esc = f6 [(1 + z) / 7]^kappa (capped at 1)
  s_q     factor on the Kulkarni et al. 2019 quasar emissivity

Fitted data: Planck 2018's tau, neutral fraction set A of reionization_check
(six points, two of them upper limits), the H I photoionization rates of
Becker & Bolton 2013 (seven, z = 2.4-4.75) and Gaikwad et al. 2023 at
z = 4.9-5.5 (seven). Gaikwad et al.'s points at z = 5.6-6.0 sit where the
remaining neutral gas sets the rate, which the background treats as a
uniform fog (UV_BACKGROUND.md), so they are only compared. Not fitted, and
kept as independent checks: the three emissivity sets, the mean free paths,
the forest temperatures (whose five sets disagree with one another by
up to a factor of two), the escape fraction and galaxy emissivity measured
at z ~ 3 (Pahl et al. 2021) and the end of helium reionization (Worseck et
al. 2016). The fits use a background at half the default
resolution (0.5% in Gamma_HI); every reported model is then run at full
resolution.

Variants refit with one choice changed: Gaikwad et al.'s rates to z = 5.9,
galaxy spectral index 1 and 3, and the HM12 absorbers. Finally the neutral
gas before overlap is gathered into spheres of one comoving radius
(island_radius_cmpc of uv_background) for the fiducial and fitted sources,
and the 912 A mean free path at z = 6 and Gaikwad et al.'s rates at
z = 5.6-6.0 are compared for radii from 0.1 to 30 comoving Mpc.

    python -m validation.source_fit_check

Needs numpy, scipy and camb (for the helium fraction, as the other checks).
Writes runs/source_fit_check.json; takes about five minutes.
"""
import argparse
import math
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
from .uv_background_check import BB13_GAMMA, GAIKWAD2023, model_record

PARAMETER_SET = "planck18_TTTEEE_lowE_lensing_BAO"
FIT_RESOLUTION = 70
GAIKWAD_Z_MAX = 5.5
NEUTRAL_A = [r for r in NEUTRAL_FRACTION if "A" in r["fit"]]
BOUNDS = ([-2.0, -3.0, -1.5], [0.0, 4.0, 1.0])     # log10 f6, kappa, log10 s_q


def sources(base, x):
    return base.replace(escape_fraction=10.0 ** x[0], escape_slope=float(x[1]),
                        quasar_scale=10.0 ** x[2])


def _pull(model, value, plus, minus):
    return (model - value) / (plus if model > value else minus)


def residuals(base, Y, p, x, *, gaikwad_z_max=GAIKWAD_Z_MAX, resolution=FIT_RESOLUTION,
              **uv):
    """Pulls of tau, the neutral fractions and the two Gamma_HI sets."""
    src = sources(base, x)
    rei = SourceReionization(src, helium_fraction=Y)
    u = from_sources(src, reionization=rei, helium_fraction=Y, resolution=resolution, **uv)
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
    out["Gaikwad2023"] = [
        _pull(u.rates(z)["Gamma_HI"] / 1e-12, g, gp, gm)
        for z, (g, gp, gm), _ in GAIKWAD2023 if z <= gaikwad_z_max + 1e-9]
    return out


def fit(base, Y, p, x0, **kw):
    from scipy.optimize import least_squares
    calls = [0]

    def fun(x):
        calls[0] += 1
        r = residuals(base, Y, p, x, **kw)
        return np.concatenate([np.asarray(v, dtype=float) for v in r.values()])
    t0 = time.time()
    res = least_squares(fun, np.asarray(x0, dtype=float), bounds=BOUNDS, diff_step=0.02,
                        x_scale=[0.2, 0.5, 0.2], xtol=1e-4, ftol=1e-6)
    J = res.jac
    try:
        cov = np.linalg.inv(J.T @ J)
        sig = np.sqrt(np.diag(cov))
        corr = cov / np.outer(sig, sig)
    except np.linalg.LinAlgError:
        sig, corr = np.full(3, np.nan), np.full((3, 3), np.nan)
    pulls = residuals(base, Y, p, res.x, **kw)
    names = ("log10_f6", "kappa", "log10_quasar_scale")
    at_bound = [bool(abs(v - lo) < 1e-6 or abs(v - hi) < 1e-6)
                for v, lo, hi in zip(res.x, *BOUNDS)]
    return dict(
        x={n: float(v) for n, v in zip(names, res.x)},
        sigma={n: float(s) for n, s in zip(names, sig)},
        correlation=[[float(c) for c in row] for row in corr],
        at_bound=dict(zip(names, at_bound)),
        f6=10.0 ** res.x[0], kappa=float(res.x[1]), quasar_scale=10.0 ** res.x[2],
        escape_fraction_at={str(z): min(1.0, 10.0 ** res.x[0] * ((1 + z) / 7.0) ** res.x[1])
                            for z in (3, 4, 5, 6, 7, 8, 10)},
        chi2={k: float(sum(v * v for v in vals)) for k, vals in pulls.items()},
        chi2_total=float(2.0 * res.cost), n_data=int(res.fun.size), n_parameters=3,
        pulls=pulls, evaluations=calls[0], seconds=time.time() - t0,
        status=int(res.status), message=str(res.message))


def full_record(base, Y, p, rec, tanh, f, label, **kw):
    """Every comparison at full resolution for fitted parameters."""
    x = (f["x"]["log10_f6"], f["x"]["kappa"], f["x"]["log10_quasar_scale"])
    src = sources(base, x)
    rei = SourceReionization(src, helium_fraction=Y)
    u, rec_uv = model_record(src, Y, p, rec, label, **kw)
    return dict(
        uv_background=rec_uv,
        reionization=dict(summary=describe(rei, p), neutral_fraction=neutral_section(rei, tanh)),
        emissivity={k: dict(chi2=v["chi2"], n=v.get("n", len(v.get("rows", [])))) for k, v in emissivity_section(src).items()},
        photons_at_2p4=dict(galaxies=src.n_dot_galaxies(2.4), quasars=src.n_dot_quasars(2.4)))


ISLAND_RADII = (None, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0)     # comoving Mpc; None = uniform fog
BECKER2021_Z6 = (6.0, 0.75, 0.65, 0.45)                  # pMpc, (0.3, 0.7, 70)


def islands(base, Y, p, models):
    """Neutral gas before overlap gathered into spheres instead of a fog:
    the 912 A mean free path at z = 6 against Becker et al. 2021, and
    Gamma_HI at z = 5.6-6.0 against Gaikwad et al. 2023."""
    from .uv_background_check import REF_COSMOLOGY, _h_ratio
    bg = base.bg
    z6, l6, lp, lm = BECKER2021_Z6
    f = _h_ratio(bg, z6, REF_COSMOLOGY)
    out = dict(becker2021_z6=dict(mfp_pmpc=l6 * f, plus=lp * f, minus=lm * f), models={})
    for label, x in models.items():
        src = sources(base, x)
        rei = SourceReionization(src, helium_fraction=Y)
        rows = []
        for R in ISLAND_RADII:
            u = from_sources(src, reionization=rei, helium_fraction=Y,
                             resolution=FIT_RESOLUTION, island_radius_cmpc=R)
            m6 = u.mean_free_path(6.0)["912"]
            late = [(z, g, gp, gm) for z, (g, gp, gm), _ in GAIKWAD2023 if z > GAIKWAD_Z_MAX + 1e-9]
            pulls = [_pull(u.rates(z)["Gamma_HI"] / 1e-12, g, gp, gm) for z, g, gp, gm in late]
            rows.append(dict(radius_cmpc=R, mfp912_z6=m6,
                             mfp912_z5p5=u.mean_free_path(5.5)["912"],
                             pull_becker2021_z6=_pull(m6, l6 * f, lp * f, lm * f),
                             Gamma_HI_z6=u.rates(6.0)["Gamma_HI"],
                             chi2_gaikwad_z5p6_6p0=sum(v * v for v in pulls)))
        out["models"][label] = dict(x=list(x), Q_HII_z6=rei.Q_HII(6.0), radii=rows)
    return out


# Not fitted. Pahl et al. 2021 (abstract): sample-averaged absolute escape
# fraction 0.06 +- 0.01 of z ~ 3 galaxies (Keck Lyman Continuum Spectroscopic
# Survey) and a galaxy Lyman-continuum emissivity of about 5.5e24
# erg/s/Hz/Mpc^3. Worseck et al. 2016 (abstract): He II fractions below 0.01
# at z ~ 3.4 from the He II Lyman-alpha forest.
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
            escape_fraction_z3=src.escape(PAHL2021["z"]),
            galaxy_emissivity_912_z3=eps,
            quasar_emissivity_912_z3=src.epsilon_912(PAHL2021["z"]),
            x_HeII_z3p4=1.0 - rei.Q_HeIII(WORSECK2016["z"]),
            z_HeIII_half=rei.redshift_at(0.5, "HeIII"),
            z_HeIII_full=rei.summary()["z_HeIII_full"])
    return out


def check():
    import camb
    import scipy
    p = get_parameters(PARAMETER_SET)
    bg = Background(p)
    Y = bbn_helium(p)
    rec = Recombination(bg, helium_fraction=Y)
    tanh = Reionization(bg, helium_fraction=Y)
    base = IonizingSources(bg, **FIDUCIAL)
    prev = read(Path(__file__).resolve().parents[1] / "runs" / "ionizing_sources_check.json")
    j = prev["fit_evolving_joint"]["fit"]
    x0 = (math.log10(j["f6"]), j["kappa"], 0.0)
    res = dict(solver=SOLVER_VERSION, parameter_set=p.name, helium_mass_fraction=Y,
               helium_source=f"CAMB {camb.__version__} bbn table {BBN_TABLE}",
               environment=dict(python=platform.python_version(), platform=platform.platform(),
                                camb=camb.__version__, numpy=np.__version__,
                                scipy=scipy.__version__),
               fit_resolution=FIT_RESOLUTION, gaikwad_z_max=GAIKWAD_Z_MAX, start=dict(
                   zip(("log10_f6", "kappa", "log10_quasar_scale"), x0)),
               start_source="ionizing_sources_check fit_evolving_joint, quasar scale 1")
    res["previous_at_fit_resolution"] = {
        label: dict(chi2={k: float(sum(v * v for v in vals))
                          for k, vals in residuals(base, Y, p, x).items()})
        for label, x in (("fiducial", (math.log10(0.2), 0.0, 0.0)),
                         ("joint_emissivity_fit", x0))}
    best = fit(base, Y, p, x0)
    res["fit"] = best
    res["best"] = full_record(base, Y, p, rec, tanh, best, "fit to Gamma_HI, tau and x_HI")
    xb = tuple(best["x"].values())
    variants = {}
    for name, kw, uv in (("Gaikwad 2023 to z = 5.9", dict(gaikwad_z_max=5.9), {}),
                         ("galaxy index 1", {}, dict(galaxy_alpha=1.0)),
                         ("galaxy index 3", {}, dict(galaxy_alpha=3.0)),
                         ("HM12 absorbers", {}, dict(absorbers="haardt_madau2012"))):
        v = fit(base, Y, p, xb, **kw, **uv)
        v["settings"] = dict(kw, **uv)
        variants[name] = v
    res["variants"] = variants
    models = {"fiducial": (math.log10(0.2), 0.0, 0.0), "best fit": xb}
    res["independent"] = independent(base, Y, models)
    res["islands"] = islands(base, Y, p, models)
    return res


def replay(out, rtol=1e-6):
    """Recompute the pulls at the stored best fit and compare."""
    rec_json = read(Path(out) / "source_fit_check.json")
    p = get_parameters(rec_json["parameter_set"])
    Y = rec_json["helium_mass_fraction"]
    base = IonizingSources(Background(p), **FIDUCIAL)
    f = rec_json["fit"]
    x = (f["x"]["log10_f6"], f["x"]["kappa"], f["x"]["log10_quasar_scale"])
    r = residuals(base, Y, p, x)
    for k, vals in r.items():
        for i, (a, b) in enumerate(zip(vals, f["pulls"][k])):
            if not math.isclose(a, b, rel_tol=rtol, abs_tol=1e-9):
                raise ValueError(f"source fit mismatch at {k}[{i}] ({a} vs {b})")
    worse = rec_json["previous_at_fit_resolution"]["joint_emissivity_fit"]["chi2"]
    if f["chi2_total"] > sum(worse.values()) + 1e-9:
        raise ValueError("the fit is worse than its starting point")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("runs"))
    args = ap.parse_args()
    t0 = time.time()
    res = check()
    write(args.out / "source_fit_check.json", res)
    for label, v in res["previous_at_fit_resolution"].items():
        print(label, {k: round(c, 1) for k, c in v["chi2"].items()})
    f = res["fit"]
    print("fit", {k: round(v, 3) for k, v in f["x"].items()}, "sigma",
          {k: round(v, 3) for k, v in f["sigma"].items()}, "at bound", f["at_bound"])
    print("   f6 %.3f kappa %.2f quasar scale %.3f" % (f["f6"], f["kappa"], f["quasar_scale"]),
          "f_esc", {k: round(v, 3) for k, v in f["escape_fraction_at"].items()})
    print("   chi2", {k: round(v, 1) for k, v in f["chi2"].items()}, "total",
          round(f["chi2_total"], 1), "for", f["n_data"], "-", f["n_parameters"],
          "evaluations", f["evaluations"], "%.0f s" % f["seconds"])
    print("   correlation", [[round(c, 2) for c in row] for row in f["correlation"]])
    b = res["best"]
    s = b["reionization"]["summary"]
    print("best: tau %.4f" % s["tau"], "z_HII_full", s["z_HII_full"], "z_HeIII_full", s["z_HeIII_full"])
    d = b["uv_background"]["data"]
    print("   Gamma", {k: (round(v["chi2"], 1), v["n"], round(v["mean_log10_ratio"], 3)) for k, v in d["Gamma_HI"].items()})
    print("   mfp", {k: (round(v["chi2"], 1), v["n"]) for k, v in d["mean_free_path"].items()})
    print("   emissivity", {k: (round(v["chi2"], 1), v["n"]) for k, v in b["emissivity"].items()})
    g = b["uv_background"]["gas"]
    print("   T0", {k: round(v) for k, v in g["T0"].items()},
          {k: (round(v["chi2_T0"], 1), round(v["mean_ratio_T0"], 3)) for k, v in g["temperature_data"].items()})
    print("   photons at 2.4", b["photons_at_2p4"])
    for label, m in res["islands"]["models"].items():
        print("islands", label, "Q_HII(6) %.3f" % m["Q_HII_z6"],
              [(r["radius_cmpc"], round(r["mfp912_z6"], 3), round(r["pull_becker2021_z6"], 2),
                round(r["chi2_gaikwad_z5p6_6p0"], 1)) for r in m["radii"]],
              "Becker", res["islands"]["becker2021_z6"])
    for label, m in res["independent"]["models"].items():
        print("independent", label, "f_esc(3) %.3f" % m["escape_fraction_z3"],
              {k: "%.2e" % v for k, v in m["galaxy_emissivity_912_z3"].items()},
              "x_HeII(3.4) %.3f" % m["x_HeII_z3p4"], "He III half/full",
              m["z_HeIII_half"], m["z_HeIII_full"])
    for name, v in res["variants"].items():
        print(name, "f6 %.3f kappa %.2f s_q %.3f" % (v["f6"], v["kappa"], v["quasar_scale"]),
              "chi2", round(v["chi2_total"], 1), {k: round(c, 1) for k, c in v["chi2"].items()})
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
