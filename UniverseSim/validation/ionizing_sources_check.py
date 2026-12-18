"""Check reionization by measured galaxies and quasars against a published
calculation, Planck 2018, measured neutral fractions and measured ionizing
emissivities.

Six kinds of comparison, kept apart in the output:

  same_model     Madau & Haardt 2015 (arXiv:1507.07678) solved the same
                 equations for quasars alone and quote the redshifts at which
                 hydrogen and helium are fully ionized, the optical depth and
                 helium's share of it
  luminosity     the smooth fit of Bouwens et al. 2021 against their own
                 per-redshift Schechter parameters, and the size of the
                 cosmology conversion
  fiducial       the escape fraction and photon production of Robertson et
                 al. 2015 with the Bouwens et al. 2021 galaxies and the
                 Kulkarni et al. 2019 quasars, against Planck's tau, the
                 neutral fractions of reionization_check and three sets of
                 measured ionizing emissivity
  fits           an escape fraction fitted to Planck's tau alone, and one
                 that changes with redshift as a power of (1 + z), fitted on a
                 grid to tau and two of the emissivity sets, then again with
                 the neutral fractions of set A added; the third emissivity
                 set is never fitted
  sensitivity    faint-end limit, clumping, temperature, quasars, galaxies
                 above z = 10
  numerics       the Runge-Kutta solution against scipy's LSODA at rtol
                 1e-10, a halved step, and the incomplete gamma function
                 against scipy

    python -m validation.ionizing_sources_check

Needs numpy, scipy and camb (for the helium fraction, as the other checks).
Writes runs/ionizing_sources_check.json; takes about a minute.
"""
import argparse
import math
from pathlib import Path
import platform
import time

import numpy as np

from immortalis.cosmology import Background
from immortalis.ionizing_sources import (IonizingSources, SourceReionization, upper_gamma,
                                         SOLVER_VERSION, LF_BOUWENS2021_TABLE)
from immortalis.parameters import CosmologyParameters, get_parameters
from immortalis.recombination import M_HE4_U, M_H_MEAN_U
from immortalis.reionization import Reionization
from .qualification import write, read
from .recombination_check import BBN_TABLE, bbn_helium
from .reionization_check import NEUTRAL_FRACTION, neutral_chi2

PARAMETER_SET = "planck18_TTTEEE_lowE_lensing_BAO"
Z_TABLE = (0.0, 1.0, 2.0, 2.4, 3.0, 3.2, 3.5, 4.0, 4.75, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5,
           8.0, 9.0, 10.0, 12.0, 15.0)

# Madau & Haardt 2015, ApJL 813, L8, doi:10.1088/2041-8205/813/1/L8, arXiv:1507.07678
# (read 18 December 2026): flat (Omega_M, Omega_Lambda, Omega_b) = (0.3, 0.7, 0.045),
# H0 = 70; chi = Y / [4 (1 - Y)] = 0.083; C = 2.9 [(1+z)/6]^-1.1; T = 20,000 K;
# alpha_euv = 1.7; equations integrated from z_QSO = 12. Quoted in Sect. 3 and the
# abstract: "hydrogen reionization is completed by z ~ 5.7, helium is doubly ionized by
# z ~ 4.2, and the Thomson scattering optical depth is tau ~ 0.056"; "singly- and
# doubly-ionized helium contribute about 13% to tau, and the HeIII volume fraction is
# already 50% when hydrogen becomes fully reionized."
MH15_QUOTED = dict(z_HII_full=5.7, z_HeIII_full=4.2, tau=0.056, tau_helium_share=0.13,
                   Q_HeIII_at_HII_full=0.50)

# Measured comoving rates of ionizing photons, log10 of 1e51 photons s^-1 Mpc^-3,
# with the error on each side (z, log N, plus, minus). Read 18 December 2026.
EMISSIVITY_DATA = {
    "BeckerBolton2013": dict(
        source=("Becker & Bolton 2013, MNRAS 436, 1023, doi:10.1093/mnras/stt1610, "
                "arXiv:1307.2259, table 'Results and error budget for log epsilon_912 and "
                "log N_ion': nominal values (gamma = 1.4, source spectrum alpha = 2) with "
                "the total error"),
        method="hydrogen photoionization rate from the Lyman-alpha forest opacity, with "
               "the measured opacity of Lyman-limit systems",
        rows=((2.40, -0.046, 0.444, 0.372), (3.20, -0.211, 0.445, 0.352),
              (4.00, -0.139, 0.451, 0.346), (4.75, -0.014, 0.454, 0.355))),
    "Becker2021": dict(
        source=("Becker, D'Aloisio, Christenson et al. 2021, MNRAS 508, 1853, "
                "doi:10.1093/mnras/stab2696, arXiv:2103.16610, Sect. 'Ionizing emissivity', "
                "68% intervals"),
        method="measured mean free path and photoionization rate, local-source "
               "approximation, alpha_s = 2",
        rows=((5.1, 0.00, 0.16, 0.17), (6.0, 0.54, 0.43, 0.31))),
    "Gaikwad2023": dict(
        source=("Gaikwad, Haehnelt, Davies et al. 2023, arXiv:2304.02038, table of "
                "measurements (n_dot with total 1 sigma uncertainty, which includes "
                "alpha_s = 2.0 +/- 0.6)"),
        method="Lyman-alpha opacity fluctuations of 67 quasar spectra against simulations",
        linear=((4.9, 0.600, 0.304, 0.248), (5.0, 0.563, 0.352, 0.207),
                (5.1, 0.614, 0.475, 0.236), (5.2, 0.668, 0.461, 0.238),
                (5.3, 0.624, 0.421, 0.198), (5.4, 0.648, 0.462, 0.225),
                (5.5, 0.587, 0.417, 0.149), (5.6, 0.666, 0.402, 0.221),
                (5.7, 0.627, 0.340, 0.145), (5.8, 0.609, 0.420, 0.141),
                (5.9, 0.634, 0.343, 0.207), (6.0, 0.701, 0.357, 0.191))),
}
FIT_SETS = ("BeckerBolton2013", "Becker2021")

# Robertson et al. 2015, ApJL 802, L19, doi:10.1088/2041-8205/802/2/L19, arXiv:1502.02024
FIDUCIAL = dict(escape_fraction=0.2, log_xi_ion=25.2, m_lim=-13.0, quasars="kulkarni2019_m18")
FIDUCIAL_SOURCE = ("Robertson, Ellis, Furlanetto & Dunlop 2015: f_esc = 0.2, log10 xi_ion = "
                   "53.14 per M_sun/yr (25.20 in Hz/erg with kappa_UV = 1.15e-28), L_min = "
                   "0.001 L* (M ~ -13), C = 3, T = 20,000 K")


def emissivity_rows(name):
    d = EMISSIVITY_DATA[name]
    if "rows" in d:
        return [dict(z=z, log=v, plus=p, minus=m) for z, v, p, m in d["rows"]]
    out = []
    for z, v, p, m in d["linear"]:
        out.append(dict(z=z, log=math.log10(v), plus=math.log10(v + p) - math.log10(v),
                        minus=math.log10(v) - math.log10(v - m)))
    return out


def _pull(model, value, plus, minus):
    return (model - value) / (plus if model > value else minus)


def emissivity_section(src):
    out = {}
    for name, d in EMISSIVITY_DATA.items():
        rows = []
        for r in emissivity_rows(name):
            g = src.n_dot_galaxies(r["z"])
            q = src.n_dot_quasars(r["z"], "all")
            m = math.log10((g + q) / 1e51)
            rows.append(dict(r, model_log=m, galaxies=g / 1e51, quasars=q / 1e51,
                             pull=_pull(m, r["log"], r["plus"], r["minus"])))
        out[name] = dict(source=d["source"], method=d["method"], rows=rows, n=len(rows),
                         chi2=sum(r["pull"] ** 2 for r in rows),
                         mean_log_ratio=sum(r["model_log"] - r["log"] for r in rows) / len(rows))
    return out


def neutral_section(rei, tanh):
    rows = []
    for r in NEUTRAL_FRACTION:
        m = rei.x_HI(r["z"])
        row = dict(z=r["z"], value=r["value"], plus=r["plus"], minus=r["minus"],
                   source=r["source"], model=m, tanh_at_planck_tau=tanh.x_HI(r["z"]))
        if r.get("upper_limit"):
            row["within_limit"] = m <= r["value"] + r["plus"]
        else:
            row["pull"] = _pull(m, r["value"], r["plus"], r["minus"])
        rows.append(row)
    chi = {}
    for label in ("A", "B"):
        sel = [r for r in NEUTRAL_FRACTION if label in r["fit"]]
        chi[label] = dict(model=neutral_chi2([rei.x_HI(r["z"]) for r in sel], sel),
                          tanh_at_planck_tau=neutral_chi2([tanh.x_HI(r["z"]) for r in sel], sel),
                          n=len(sel))
    return dict(rows=rows, chi2=chi)


def describe(rei, p):
    s = rei.summary()
    tau = s["tau"]
    s["planck_pull"] = (tau - p.tau_reio) / p.sigma["tau_reio"]
    return s


def same_model():
    """Madau & Haardt 2015 quasar-only reionization in their own cosmology."""
    p = CosmologyParameters(
        name="madau_haardt_2015", source="Madau & Haardt 2015, Sect. 1",
        H0=70.0, omega_b=0.045 * 0.49, omega_cdm=0.255 * 0.49, N_eff=0.0, m_nu_eV=(),
        n_nu_total=0, T_cmb_K=0.0, status="HYPOTHETICAL",
        note="flat (0.3, 0.7) with no radiation, as in the paper")
    bg = Background(p)
    not4 = M_HE4_U / M_H_MEAN_U
    Y = 0.083 * not4 / (1.0 + 0.083 * not4)
    src = IonizingSources(bg, galaxies=False, quasars="madau_haardt2015")
    rei = SourceReionization(src, helium_fraction=Y, clumping="shull2012", temperature=2e4,
                             z_start=12.0)
    s = rei.summary()
    ours = {k: s[k] for k in MH15_QUOTED}
    variants = {}
    for label, kw, skw in (("finlator2012_clumping", {}, dict(clumping="finlator2012")),
                           ("T_15000K", {}, dict(temperature=1.5e4)),
                           ("alpha_euv_1.57", dict(quasar_alpha=1.57), {})):
        s2 = src.replace(**kw) if kw else src
        r2 = SourceReionization(s2, helium_fraction=Y, **dict(dict(clumping="shull2012",
                                temperature=2e4, z_start=12.0), **skw))
        v = r2.summary()
        variants[label] = {k: v[k] for k in MH15_QUOTED}
    return dict(quoted=MH15_QUOTED, ours=ours, helium_fraction=Y, chi=rei.chi,
                variants=variants,
                note=("Madau & Haardt do not say which fit of the case B coefficient they "
                      "used; this solver uses Pequignot et al. 1991. Their variants are shown "
                      "only as shading in their Fig. 2, so ours are listed without a "
                      "comparison."))


def luminosity_section(bg):
    """The Bouwens et al. 2021 fit against their per-redshift Schechter parameters."""
    rows = []
    for z, m, phi, a in LF_BOUWENS2021_TABLE:
        fm, fphi, fa = IonizingSources.schechter(z)
        row = dict(z=z, table=dict(M_star=m, phi_star=phi, alpha=a),
                   fit=dict(M_star=fm, phi_star=fphi, alpha=fa))
        for lim in (-17.0, -13.0):
            t = IonizingSources.luminosity_density_schechter(m, phi, a, lim)
            f = IonizingSources.luminosity_density_schechter(fm, fphi, fa, lim)
            row[f"rho_uv_{int(-lim)}"] = dict(table=t, fit=f, fit_over_table=f / t)
        rows.append(row)
    src = IonizingSources(bg)
    conv = []
    for z in (2.0, 4.0, 6.0, 8.0, 10.0):
        m, phi, a = IonizingSources.schechter(z)
        ref = IonizingSources.luminosity_density_schechter(m, phi, a, -13.0)
        conv.append(dict(z=z, engine_over_reference=src.rho_uv(z) / ref))
    return dict(rows=rows, conversion=conv,
                note=("The table rows at z = 8.9 and 10.2 have M* fixed by the authors; the "
                      "z = 10.2 row is Oesch et al. 2018 as listed by Bouwens et al. 2021. "
                      "Below z = 2 and above 10 the fit is extrapolated."))


def solve(src, Y, **kw):
    return SourceReionization(src, helium_fraction=Y, **kw)


def fit_constant(base, Y, p):
    """Escape fraction that gives Planck's tau (bisection)."""
    lo, hi = 0.01, 1.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if solve(base.replace(escape_fraction=mid), Y).tau > p.tau_reio:
            hi = mid
        else:
            lo = mid
    f = 0.5 * (lo + hi)
    # one-sigma range of tau
    rng = []
    for target in (p.tau_reio - p.sigma["tau_reio"], p.tau_reio + p.sigma["tau_reio"]):
        lo2, hi2 = 0.01, 1.0
        for _ in range(30):
            mid = 0.5 * (lo2 + hi2)
            if solve(base.replace(escape_fraction=mid), Y).tau > target:
                hi2 = mid
            else:
                lo2 = mid
        rng.append(0.5 * (lo2 + hi2))
    return f, rng


GRID_LOG_F6 = tuple(round(-1.5 + 0.075 * i, 4) for i in range(21))
GRID_KAPPA = tuple(round(-2.0 + 0.5 * i, 4) for i in range(29))


def evolving_fits(base, Y, p, tanh):
    """f_esc(z) = f6 ((1+z)/7)^kappa on a grid, then refined, for two choices of data.

    'emissivity' fits Planck's tau and the FIT_SETS emissivities; 'joint' adds the
    neutral fractions of set A. Gaikwad et al. 2023 is never fitted.
    """
    from scipy.optimize import minimize
    data = [r for name in FIT_SETS for r in emissivity_rows(name)]
    gk = emissivity_rows("Gaikwad2023")
    sel_A = [r for r in NEUTRAL_FRACTION if "A" in r["fit"]]
    sel_B = [r for r in NEUTRAL_FRACTION if "B" in r["fit"]]

    def terms(lf6, kappa, step=0.02):
        src = base.replace(escape_fraction=min(1.0, 10.0 ** lf6), escape_slope=kappa)
        rei = solve(src, Y, step=step)
        em = 0.0
        for r in data:
            m = math.log10(src.n_dot(r["z"]) / 1e51)
            em += _pull(m, r["log"], r["plus"], r["minus"]) ** 2
        g = 0.0
        for r in gk:
            m = math.log10(src.n_dot(r["z"]) / 1e51)
            g += _pull(m, r["log"], r["plus"], r["minus"]) ** 2
        return dict(tau=rei.tau, tau2=((rei.tau - p.tau_reio) / p.sigma["tau_reio"]) ** 2,
                    emissivity=em, gaikwad=g,
                    neutral_A=neutral_chi2([rei.x_HI(r["z"]) for r in sel_A], sel_A),
                    neutral_B=neutral_chi2([rei.x_HI(r["z"]) for r in sel_B], sel_B),
                    f_esc={str(z): src.escape(z) for z in (3, 5, 6, 8)})

    grid = []
    for lf in GRID_LOG_F6:
        for k in GRID_KAPPA:
            t = terms(lf, k)
            grid.append(dict(log10_f6=lf, kappa=k, **t))
    goals = dict(emissivity=lambda t: t["tau2"] + t["emissivity"],
                 joint=lambda t: t["tau2"] + t["emissivity"] + t["neutral_A"])
    out = dict(grid=dict(log10_f6=GRID_LOG_F6, kappa=GRID_KAPPA, step=0.02,
                         note="f_esc is capped at 1; the grid solutions use a step of 0.02 "
                              "in redshift (halving the step changes tau by 1e-6)"))
    for name, goal in goals.items():
        vals = [goal(t) for t in grid]
        i0 = int(np.argmin(vals))
        x0 = [grid[i0]["log10_f6"], grid[i0]["kappa"]]
        res = minimize(lambda x: goal(terms(x[0], x[1])) if 10.0 ** x[0] <= 1.0 else 1e6, x0,
                       method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-6, maxiter=300))
        best = terms(res.x[0], res.x[1])
        cmin = min(float(res.fun), min(vals))
        inside = [t for t, v in zip(grid, vals) if v <= cmin + 2.30]
        ranges = {}
        for key in ("tau",):
            ranges[key] = [min(t[key] for t in inside), max(t[key] for t in inside)]
        for z in ("3", "5", "6", "8"):
            ranges["f_esc_" + z] = [min(t["f_esc"][z] for t in inside),
                                    max(t["f_esc"][z] for t in inside)]
        ranges["kappa"] = [min(t["kappa"] for t in inside), max(t["kappa"] for t in inside)]
        out[name] = dict(f6=10.0 ** res.x[0], kappa=float(res.x[1]), chi2=float(res.fun),
                         terms=best, grid_points_within_2p30=len(inside), ranges=ranges,
                         fitted_to=(["Planck tau"] + list(FIT_SETS)
                                    + (["neutral fractions, set A"] if name == "joint" else [])))
    return out


def model_record(src, Y, p, tanh, label):
    rei = solve(src, Y)
    return dict(label=label, summary=describe(rei, p), table=rei.table(Z_TABLE),
                emissivity=emissivity_section(src), neutral_fraction=neutral_section(rei, tanh),
                escape_fraction_at=dict((str(z), src.escape(z)) for z in (3, 5, 6, 7, 8, 10)))


def sensitivity(base, Y, p):
    ref = solve(base, Y)
    out = {}
    cases = (
        ("m_lim_-17", dict(src=dict(m_lim=-17.0))),
        ("m_lim_-15", dict(src=dict(m_lim=-15.0))),
        ("m_lim_-10", dict(src=dict(m_lim=-10.0))),
        ("clumping_shull2012", dict(rei=dict(clumping="shull2012"))),
        ("clumping_finlator2012", dict(rei=dict(clumping="finlator2012"))),
        ("clumping_5", dict(rei=dict(clumping=5.0))),
        ("temperature_1e4", dict(rei=dict(temperature=1e4))),
        ("quasars_brighter_than_-21", dict(src=dict(quasars="kulkarni2019_m21"))),
        ("no_quasars", dict(src=dict(quasars=None))),
        ("no_galaxies_above_z10", dict(src=dict(galaxy_z_max=10.0))),
        ("z_start_30", dict(rei=dict(z_start=30.0))),
    )
    for label, c in cases:
        src = base.replace(**c.get("src", {})) if c.get("src") else base
        rei = solve(src, Y, **c.get("rei", {}))
        s = rei.summary()
        out[label] = dict(tau=s["tau"], d_tau=s["tau"] - ref.tau,
                          z_HII_half=s["z_HII_half"], z_HII_full=s["z_HII_full"],
                          z_HeIII_full=s["z_HeIII_full"],
                          n_dot_6=src.n_dot(6.0) / 1e51, n_dot_3=src.n_dot(3.0) / 1e51)
    out["note"] = ("Each case changes one setting of the tau-fitted constant escape fraction "
                   "model. xi_ion and f_esc enter only as their product.")
    return out


def numerics(src, Y):
    from scipy.integrate import solve_ivp, quad
    from scipy.special import gamma, gammaincc
    rei = solve(src, Y)
    fine = solve(src, Y, step=0.005)
    out = dict(step_halved=dict(
        tau=fine.tau / rei.tau - 1.0,
        z_HII_full=fine.summary()["z_HII_full"] - rei.summary()["z_HII_full"],
        z_HeIII_full=fine.summary()["z_HeIII_full"] - rei.summary()["z_HeIII_full"],
        max_dQ=max(abs(fine.Q_HII(z) - rei.Q_HII(z)) for z in np.arange(0.0, 15.0, 0.05))))
    # scipy LSODA on each (uncoupled) equation up to the moment it reaches one
    res = {}
    for k, label in ((0, "HII"), (1, "HeIII")):
        def rhs(z, q):
            r = rei._rates(z)
            src_, sink = (r[0], r[1]) if k == 0 else (r[2], r[3])
            return [(src_ - q[0] * sink) * rei._dtdz(z)]

        def full(z, q):
            return q[0] - 1.0
        full.terminal = True
        full.direction = 1
        sol = solve_ivp(rhs, (rei.z_start, 0.0), [0.0], method="LSODA", rtol=1e-10,
                        atol=1e-13, events=full, dense_output=True)
        z_end = float(sol.t_events[0][0]) if len(sol.t_events[0]) else None
        zs = [z for z in np.arange(14.0, 0.0, -0.25) if z_end is None or z > z_end]
        ours = [(rei.Q_HII if k == 0 else rei.Q_HeIII)(z) for z in zs]
        theirs = [float(sol.sol(z)[0]) for z in zs]
        res[label] = dict(z_full_scipy=z_end,
                          z_full_ours=rei.summary()[f"z_{label}_full"],
                          max_abs_Q=max(abs(a - b) for a, b in zip(ours, theirs)),
                          points=len(zs))
    out["scipy_lsoda"] = res
    breaks = sorted(rei.events["HII_full"] + rei.events["HeIII_full"])
    edges = [0.0] + breaks + [rei.z_start]
    tau_quad = sum(quad(lambda z: rei.dtau_dz(z), a, b, limit=400, epsabs=0, epsrel=1e-10)[0]
                   for a, b in zip(edges[:-1], edges[1:]))
    out["tau_quad"] = dict(relative=rei.tau / tau_quad - 1.0)
    g = []
    for s in (2.5, 1.0, 0.48, 0.06, 0.001, -0.001, -0.14, -0.33, -0.6):
        for x in (6.3e-4, 0.01, 0.3, 2.0, 15.0):
            ours = upper_gamma(s, x)
            if s > 0:
                ref = float(gamma(s) * gammaincc(s, x))
            else:
                # Gamma(s, x) = [Gamma(s + 1, x) - x^s e^-x] / s
                ref = float((gamma(s + 1.0) * gammaincc(s + 1.0, x) - x ** s * math.exp(-x)) / s)
            g.append(abs(ours / ref - 1.0))
    out["upper_gamma_max_relative"] = max(g)
    return out


def check():
    import camb
    import scipy
    p = get_parameters(PARAMETER_SET)
    bg = Background(p)
    Y = bbn_helium(p)
    tanh = Reionization(bg, helium_fraction=Y)
    res = dict(solver=SOLVER_VERSION, parameter_set=p.name, helium_mass_fraction=Y,
               helium_source=f"CAMB {camb.__version__} bbn table {BBN_TABLE}",
               planck_tau=dict(value=p.tau_reio, sigma=p.sigma["tau_reio"]),
               environment=dict(python=platform.python_version(), platform=platform.platform(),
                                camb=camb.__version__, numpy=np.__version__,
                                scipy=scipy.__version__))
    res["same_model"] = same_model()
    res["luminosity"] = luminosity_section(bg)
    base = IonizingSources(bg, **FIDUCIAL)
    res["fiducial"] = dict(model_record(base, Y, p, tanh, "fiducial"), source=FIDUCIAL_SOURCE)
    f, rng = fit_constant(base, Y, p)
    const = base.replace(escape_fraction=f)
    res["fit_constant"] = dict(model_record(const, Y, p, tanh, "constant f_esc fitted to tau"),
                               escape_fraction=f, escape_fraction_tau_1sigma=rng)
    ev = evolving_fits(base, Y, p, tanh)
    res["evolving_grid"] = ev["grid"]
    for name in ("emissivity", "joint"):
        e = ev[name]
        src = base.replace(escape_fraction=e["f6"], escape_slope=e["kappa"])
        res["fit_evolving_" + name] = dict(
            model_record(src, Y, p, tanh, "f_esc(z) fitted to " + ", ".join(e["fitted_to"])),
            fit=e)
    res["sensitivity"] = sensitivity(const, Y, p)
    res["numerics"] = numerics(base, Y)
    return res


def replay(out, rtol=1e-6):
    """Recompute the standard-library parts of the stored record."""
    rec_json = read(Path(out) / "ionizing_sources_check.json")

    def close(a, b, where):
        if a is None or b is None:
            if a is not b:
                raise ValueError(f"ionizing sources mismatch at {where} ({a} vs {b})")
            return
        if not math.isclose(a, b, rel_tol=rtol, abs_tol=1e-9):
            raise ValueError(f"ionizing sources mismatch at {where} ({a} vs {b})")
    p = get_parameters(rec_json["parameter_set"])
    bg = Background(p)
    Y = rec_json["helium_mass_fraction"]
    sm = same_model()
    for k, v in sm["ours"].items():
        close(v, rec_json["same_model"]["ours"][k], "same_model/" + k)
    if abs(sm["ours"]["z_HII_full"] - MH15_QUOTED["z_HII_full"]) > 0.1 or \
            abs(sm["ours"]["tau"] / MH15_QUOTED["tau"] - 1.0) > 0.03:
        raise ValueError("quasar-only run departs from Madau & Haardt 2015")
    base = IonizingSources(bg, **FIDUCIAL)
    models = [("fiducial", base),
              ("fit_constant", base.replace(
                  escape_fraction=rec_json["fit_constant"]["escape_fraction"]))]
    for name in ("emissivity", "joint"):
        f = rec_json["fit_evolving_" + name]["fit"]
        models.append(("fit_evolving_" + name,
                       base.replace(escape_fraction=f["f6"], escape_slope=f["kappa"])))
    for label, src in models:
        rei = solve(src, Y)
        s = rei.summary()
        stored = rec_json[label]["summary"]
        for k in ("tau", "z_HII_half", "z_HII_full", "z_HeIII_full", "tau_helium_share"):
            close(s[k], stored[k], f"{label}/{k}")
        for row, new in zip(rec_json[label]["table"], rei.table([r["z"] for r in rec_json[label]["table"]])):
            for k, v in row.items():
                close(new[k], v, f"{label}/z={row['z']}/{k}")
        em = emissivity_section(src)
        for name, sect in em.items():
            close(sect["chi2"], rec_json[label]["emissivity"][name]["chi2"], f"{label}/{name}")
    if abs(rec_json["fit_constant"]["summary"]["planck_pull"]) > 1e-3:
        raise ValueError("constant escape fraction no longer reproduces Planck's tau")
    if rec_json["numerics"]["scipy_lsoda"]["HII"]["max_abs_Q"] > 1e-5:
        raise ValueError("ionized fraction departs from the scipy solution")
    return rec_json


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("runs"))
    args = ap.parse_args()
    t0 = time.time()
    res = check()
    write(args.out / "ionizing_sources_check.json", res)
    sm = res["same_model"]
    print("Madau & Haardt 2015:", {k: round(v, 4) for k, v in sm["ours"].items()}, "quoted", sm["quoted"])
    for label in ("fiducial", "fit_constant", "fit_evolving_emissivity", "fit_evolving_joint"):
        r = res[label]
        s = r["summary"]
        print(f"{label}: tau {s['tau']:.4f} (pull {s['planck_pull']:+.2f}), Q_HII 0.5 at "
              f"{s['z_HII_half']:.2f}, full at {s['z_HII_full']}, HeIII full at {s['z_HeIII_full']}")
        print("   neutral chi2", {k: round(v['model'], 2) for k, v in r["neutral_fraction"]["chi2"].items()},
              " emissivity chi2", {k: (round(v['chi2'], 1), v['n'], round(v['mean_log_ratio'], 2))
                                   for k, v in r["emissivity"].items()})
    print("constant f_esc", res["fit_constant"]["escape_fraction"], res["fit_constant"]["escape_fraction_tau_1sigma"])
    for name in ("emissivity", "joint"):
        f = res["fit_evolving_" + name]["fit"]
        print("evolving", name, {k: f[k] for k in ("f6", "kappa", "chi2", "ranges", "grid_points_within_2p30")})
    print("sensitivity", {k: (round(v['tau'], 4), v['z_HII_full']) for k, v in res["sensitivity"].items()
                          if k != "note"})
    print("numerics", res["numerics"])
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
