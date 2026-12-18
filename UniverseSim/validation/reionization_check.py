"""Check the reionization history against CAMB, CLASS, Planck 2018 and measured
neutral fractions.

Four kinds of comparison, kept apart in the output:

  implementation  the same tanh model in CAMB 2.0.5 (Fortran) and in CLASS's
                  reio_camb (C): z_re from the optical depth, the optical
                  depth from z_re, and x_e(z)
  planck          Planck 2018 VI (arXiv:1807.06209): z_re mapped from tau at
                  the best-fit parameters of Table 1 and at the mean
                  parameters of Table 2
  data            volume-averaged neutral hydrogen fractions measured from
                  quasar spectra and Lyman-alpha emission of galaxies, against
                  the tanh history at Planck's optical depth, and the optical
                  depth those measurements imply on their own
  numerics        the optical-depth quadrature against a fine Simpson rule

    python -m validation.reionization_check --class-root ../scratch/class

Without --class-root the CLASS rows are left out. CAMB is required.
Writes runs/reionization_check.json; takes about a minute.
"""
import argparse
import math
from pathlib import Path
import platform
import re
import subprocess
import sys

import numpy as np

from immortalis.cosmology import Background
from immortalis.parameters import get_parameters
from immortalis.recombination import Recombination
from immortalis.reionization import Reionization, SOLVER_VERSION
from .qualification import write, read
from .recombination_check import BBN_TABLE, bbn_helium

PLANCK_SETS = ("planck18_TTTEEE_lowE_lensing_BAO", "planck18_TTTEEE_lowE_lensing")
# Planck 2018 VI, Table 1, "Plik best fit" (TT,TE,EE+lowE): the parameters and
# the z_re that Planck mapped from tau with CAMB at that point.
PLANCK_BEST_FIT = dict(H0=67.32, omega_b=0.022383, omega_cdm=0.12011, tau_reio=0.0543,
                       n_s=0.96605, ln10As=3.0448, z_re=7.68)
TAU_GRID = (0.02, 0.03, 0.04, 0.05, 0.0544, 0.0561, 0.06, 0.07, 0.08, 0.10, 0.15)
Z_XE = (0.0, 1.0, 2.0, 3.0, 3.5, 4.0, 5.0, 6.0, 6.5, 7.0, 7.5, 7.8, 8.0, 8.5, 9.0, 10.0,
        11.0, 12.0, 15.0, 20.0)

# Volume-averaged neutral hydrogen fraction x_HI with 68 % intervals, read from
# each paper's arXiv abstract on 17 December 2026. Upper limits are the
# dark-pixel bounds "x_HI <= value + sigma (1 sigma)".
NEUTRAL_FRACTION = [
    dict(z=5.6, value=0.04, plus=0.05, minus=None, upper_limit=True, method="dark pixels in quasar Lyman-alpha and beta forests",
         source="McGreer, Mesinger & D'Odorico 2015, doi:10.1093/mnras/stu2449, arXiv:1411.5375", fit="A B"),
    dict(z=5.9, value=0.06, plus=0.05, minus=None, upper_limit=True, method="dark pixels in quasar Lyman-alpha and beta forests",
         source="McGreer, Mesinger & D'Odorico 2015, doi:10.1093/mnras/stu2449, arXiv:1411.5375", fit="A B"),
    dict(z=7.0, value=0.59, plus=0.11, minus=0.15, method="Lyman-alpha emission of Lyman-break galaxies",
         source="Mason, Treu, Dijkstra et al. 2018, doi:10.3847/1538-4357/aab0a7, arXiv:1709.05356", fit="A B"),
    dict(z=7.0, value=0.70, plus=0.20, minus=0.23, method="quasar damping wing, J0252-0503",
         source="Wang, Davies, Yang et al. 2020, doi:10.3847/1538-4357/ab8c45, arXiv:2004.10877", fit="A B"),
    dict(z=7.09, value=0.48, plus=0.26, minus=0.26, method="quasar damping wing, ULAS J1120+0641",
         source="Davies, Hennawi, Banados et al. 2018, doi:10.3847/1538-4357/aad6dc, arXiv:1802.06066", fit="A"),
    dict(z=7.54, value=0.60, plus=0.20, minus=0.23, method="quasar damping wing, ULAS J1342+0928",
         source="Davies, Hennawi, Banados et al. 2018, doi:10.3847/1538-4357/aad6dc, arXiv:1802.06066", fit="A"),
    dict(z=7.08, value=0.40, plus=0.21, minus=0.19, method="quasar damping wing, ULAS J1120+0641",
         source="Greig, Mesinger, Haiman & Simcoe 2017, doi:10.1093/mnras/stw3351, arXiv:1606.00441", fit="B"),
    dict(z=7.54, value=0.21, plus=0.17, minus=0.19, method="quasar damping wing, ULAS J1342+0928",
         source="Greig, Mesinger & Banados 2019, doi:10.1093/mnras/stz230, arXiv:1807.01593", fit="B"),
]
FIT_NOTE = ("A and B use the same two quasars analysed by different groups, so they are "
            "alternatives, never combined. Each fit has a flat prior on z_re in [5, 12] and, "
            "when free, on delta_z in [0.1, 3] (CAMB's allowed range).")


def neutral_chi2(xhi_model, rows):
    chi2 = 0.0
    for r, x in zip(rows, xhi_model):
        if r.get("upper_limit"):
            if x > r["value"]:
                chi2 += ((x - r["value"]) / r["plus"]) ** 2
        else:
            s = r["plus"] if x > r["value"] else r["minus"]
            chi2 += ((x - r["value"]) / s) ** 2
    return chi2


def _xhi(z, z_re, dz):
    y_re = (1 + z_re) ** 1.5
    dy = 1.5 * math.sqrt(1 + z_re) * dz
    return 0.5 * (1 - math.tanh((y_re - (1 + z) ** 1.5) / dy))


def fit_neutral(bg, Y, rows, free_width):
    """Grid posterior of z_re (and delta_z) from the neutral fractions; tau implied."""
    zs = np.arange(5.0, 12.0 + 1e-9, 0.01 if not free_width else 0.02)
    dzs = np.array([0.5]) if not free_width else np.round(np.arange(0.1, 3.0 + 1e-9, 0.1), 3)
    chi = np.array([[neutral_chi2([_xhi(r["z"], z, d) for r in rows], rows) for z in zs] for d in dzs])
    post = np.exp(-0.5 * (chi - chi.min()))
    post /= post.sum()
    taus = np.array([[Reionization(bg, helium_fraction=Y, z_re=float(z), delta_z=float(d)).tau
                      for z in zs] for d in dzs])
    i, j = np.unravel_index(np.argmin(chi), chi.shape)
    mean = lambda a: float((post * a).sum())
    sd = lambda a: float(math.sqrt(max((post * a * a).sum() - mean(a) ** 2, 0.0)))
    Z, D = np.meshgrid(zs, dzs)
    out = dict(points=len(rows), best_fit=dict(z_re=float(zs[j]), delta_z=float(dzs[i]),
                                               chi2=float(chi[i, j]), tau=float(taus[i, j])),
               z_re=dict(mean=mean(Z), sd=sd(Z)), tau=dict(mean=mean(taus), sd=sd(taus)))
    if free_width:
        out["delta_z"] = dict(mean=mean(D), sd=sd(D))
    return out


def camb_params(p, Y, tau=None, z_re=None):
    import camb
    pars = camb.CAMBparams()
    pars.set_cosmology(H0=p.H0, ombh2=p.omega_b, omch2=p.omega_cdm, omk=p.Omega_k,
                       mnu=p.sum_m_nu_eV, nnu=p.N_eff, TCMB=p.T_cmb_K,
                       num_massive_neutrinos=p.n_massive, neutrino_hierarchy="degenerate",
                       YHe=Y, tau=tau)
    if z_re is not None:
        pars.Reion.set_zrei(z_re)
    pars.Reion.tau_solve_accuracy_boost = 100
    pars.InitPower.set_params(As=math.exp(p.ln10As) / 1e10, ns=p.n_s, pivot_scalar=.05)
    return pars


# ---------------------------------------------------------------------------
# CLASS
# ---------------------------------------------------------------------------
def class_run(root, p, Y, line, name):
    from .class_build import REV
    from .ramses.interface import sha
    root = Path(root).resolve()
    d = root / "cross_build"
    exe = d / ("class.exe" if sys.platform == "win32" else "class")
    build = read(d / "build.json")
    if build["revision"] != REV or sha(exe) != build["sha256"]:
        raise ValueError("Wrong CLASS revision or executable")
    n_massless = p.N_eff - p.N_eff / p.n_nu_total * p.n_massive
    temp = (4 / 11) ** (1 / 3) * (p.N_eff - n_massless) ** .25
    ini = d / f"{name}.ini"
    ini.write_text(f"""output =
root = cross_build/{name}_
overwrite_root = yes
write_thermodynamics = yes
thermodynamics_verbose = 2
format = class
H0 = {p.H0}
T_cmb = {p.T_cmb_K}
omega_b = {p.omega_b}
omega_cdm = {p.omega_cdm}
N_ur = {n_massless}
N_ncdm = {p.n_massive}
m_ncdm = {p.sum_m_nu_eV}
T_ncdm = {temp}
YHe = {Y}
recombination = RECFAST
reio_parametrization = reio_camb
{line}
reionization_width = 0.5
helium_fullreio_redshift = 3.5
helium_fullreio_width = 0.4
reionization_optical_depth_tol = 1e-9
""", encoding="ascii")
    proc = subprocess.run([str(exe), f"cross_build/{ini.name}"], cwd=root, capture_output=True,
                          text=True, errors="replace", timeout=600)
    if proc.returncode or "Error" in proc.stdout:
        raise RuntimeError(proc.stdout[-1800:] + "\n" + proc.stderr[-1200:])
    table = np.loadtxt(d / f"{name}__thermodynamics.dat")
    return proc.stdout, table[:, 1], table[:, 3], dict(revision=build["revision"],
                                                        sha256=build["sha256"])


def class_section(root, p, Y, bg):
    rec = Recombination(bg, helium_fraction=Y)
    mine = Reionization(bg, helium_fraction=Y, recombination=rec)
    out_t, _, _, build = class_run(root, p, Y, f"tau_reio = {p.tau_reio}", "reio_from_tau")
    z_class = float(re.search(r"-> reionization at z = ([0-9.]+)", out_t).group(1))
    out_z, z, xe, _ = class_run(root, p, Y, f"z_reio = {mine.z_re:.6f}", "reio_from_z")
    tau_class = float(re.search(r"reionization with optical depth = ([0-9.]+)", out_z).group(1))
    same = Reionization(bg, helium_fraction=Y, recombination=rec, z_re=round(mine.z_re, 6))
    keep = (z <= 30.0)
    ours = np.array([same.x_e(float(t)) for t in z[keep]])
    rel = ours / xe[keep] - 1
    band = lambda lo, hi: float(np.abs(rel[(z[keep] >= lo) & (z[keep] <= hi)]).max())
    return dict(
        build=build,
        z_re_from_tau=dict(tau=p.tau_reio, ours=mine.z_re, class_=z_class, difference=mine.z_re - z_class),
        tau_from_z_re=dict(z_re=round(mine.z_re, 6), class_=tau_class,
                           ours_without_residual=same.tau,
                           ours_with_residual=same.optical_depth(residual=True),
                           difference_same_definition=same.optical_depth(residual=True) - tau_class),
        x_e_relative=dict(z_0_7=band(0, 7), z_7_9=band(7, 9), z_9_11_5=band(9, 11.5),
                          z_11_5_30=band(11.5, 30)),
        note=("CLASS's tau_reio integrates the full x_e, including the electrons left from "
              "recombination; CAMB's and Planck's leave them out. The printed CLASS values "
              "carry six decimals."))


# ---------------------------------------------------------------------------
def check(class_root=None):
    import camb
    p = get_parameters("planck18_TTTEEE_lowE_lensing_BAO")
    bg = Background(p)
    Y = bbn_helium(p)
    result = dict(solver=SOLVER_VERSION, parameter_set=p.name, helium_mass_fraction=Y,
                  helium_source=f"CAMB {camb.__version__} bbn table {BBN_TABLE}",
                  environment=dict(python=platform.python_version(), platform=platform.platform(),
                                   camb=camb.__version__, numpy=np.__version__))
    rec = Recombination(bg, helium_fraction=Y)
    mine = Reionization(bg, helium_fraction=Y, recombination=rec)
    result["ours"] = mine.summary()

    # --- implementation: CAMB -------------------------------------------
    grid = []
    pars = camb_params(p, Y, tau=p.tau_reio)
    for t in TAU_GRID:
        zc = float(camb.get_zre_from_tau(pars, t))
        zo = mine.z_re_from_tau(t)
        grid.append(dict(tau=t, ours=zo, camb=zc, difference=zo - zc))
    res = camb.get_background(pars, no_thermo=False)
    ev = res.get_background_redshift_evolution(np.array(Z_XE), ["x_e"])
    xe_rows = [dict(z=z, camb=float(x), ours=mine.x_e(z), relative=mine.x_e(z) / float(x) - 1)
               for z, x in zip(Z_XE, ev["x_e"])]
    result["camb"] = dict(z_re_from_tau=grid, x_e=xe_rows,
                          max_z_re_difference=max(abs(r["difference"]) for r in grid))

    # --- implementation: CLASS ------------------------------------------
    if class_root:
        result["class"] = class_section(class_root, p, Y, bg)

    # --- Planck 2018 -------------------------------------------------------
    planck = {}
    for name in PLANCK_SETS:
        q = get_parameters(name)
        Yq = bbn_helium(q)
        r = Reionization(Background(q), helium_fraction=Yq)
        lo = r.z_re_from_tau(q.tau_reio - q.sigma["tau_reio"])
        hi = r.z_re_from_tau(q.tau_reio + q.sigma["tau_reio"])
        ref, sig = q.reference["z_re"], q.reference_sigma["z_re"]
        planck[name] = dict(helium_mass_fraction=Yq, tau=q.tau_reio, tau_sigma=q.sigma["tau_reio"],
                            z_re=dict(ours=r.z_re, planck=ref, sigma=sig, pull=(r.z_re - ref) / sig,
                                      ours_at_tau_minus_sigma=lo, ours_at_tau_plus_sigma=hi))
    bf = dict(PLANCK_BEST_FIT)
    zb = bf.pop("z_re")
    q = get_parameters("planck18_TTTEEE_lowE_lensing").variant(name="planck18_TTTEEE_lowE_bestfit", **bf)
    Yb = bbn_helium(q)
    rb = Reionization(Background(q), helium_fraction=Yb)
    zc = float(camb.get_zre_from_tau(camb_params(q, Yb, tau=q.tau_reio), q.tau_reio))
    planck["best_fit_table1"] = dict(inputs=PLANCK_BEST_FIT, helium_mass_fraction=Yb,
                                     ours=rb.z_re, camb=zc, planck=zb,
                                     difference=rb.z_re - zb, planck_rounding=0.005)
    result["planck2018"] = planck

    # --- data: measured neutral fractions --------------------------------
    rows = []
    sig = p.sigma["tau_reio"]
    lo = Reionization(bg, helium_fraction=Y, tau=p.tau_reio - sig)
    hi = Reionization(bg, helium_fraction=Y, tau=p.tau_reio + sig)
    for r in NEUTRAL_FRACTION:
        x = mine.x_HI(r["z"])
        row = dict(r, model=x, model_tau_minus_sigma=lo.x_HI(r["z"]),
                   model_tau_plus_sigma=hi.x_HI(r["z"]))
        if r.get("upper_limit"):
            row["within_limit"] = x <= r["value"] + r["plus"]
        else:
            s = r["plus"] if x > r["value"] else r["minus"]
            row["pull"] = (x - r["value"]) / s
        rows.append(row)
    fits = {}
    for label in ("A", "B"):
        sel = [r for r in NEUTRAL_FRACTION if label in r["fit"].split()]
        fits[label] = dict(sources=sorted({r["source"] for r in sel}),
                           fixed_width=fit_neutral(bg, Y, sel, free_width=False),
                           free_width=fit_neutral(bg, Y, sel, free_width=True))
        for k in ("fixed_width", "free_width"):
            t = fits[label][k]["tau"]
            fits[label][k]["tau_minus_planck_sigma"] = (
                (t["mean"] - p.tau_reio) / math.hypot(t["sd"], sig))
    result["neutral_fraction"] = dict(rows=rows, fits=fits, note=FIT_NOTE,
                                      model_tau=p.tau_reio, model_z_re=mine.z_re)

    # --- numerics -----------------------------------------------------------
    zz = np.linspace(0.0, mine.z_start, 400001)
    f = np.array([mine.dtau_dz(float(t)) for t in zz])
    h = zz[1] - zz[0]
    simpson = float(h / 3 * (f[0] + f[-1] + 4 * f[1:-1:2].sum() + 2 * f[2:-1:2].sum()))
    result["numerics"] = dict(tau_quadrature=mine.tau, tau_simpson_400001=simpson,
                              relative=mine.tau / simpson - 1,
                              helium_second_contribution=mine.tau - Reionization(
                                  bg, helium_fraction=Y, z_re=mine.z_re, helium_redshift=None).tau)

    # --- compact table of the default solution ------------------------
    default = Reionization(recombination=Recombination())
    result["default_solution"] = dict(
        summary=default.summary(),
        table=default.table([0, 2, 3, 3.5, 4, 5, 6, 6.5, 7, 7.5, 8, 8.5, 9, 10, 11, 12, 15]))
    return result


def replay(out, rtol=1e-7):
    """Recompute the standard-library parts of the stored record (no CAMB)."""
    rec = read(Path(out) / "reionization_check.json")

    def close(a, b, where):
        if not math.isclose(a, b, rel_tol=rtol, abs_tol=1e-12):
            raise ValueError(f"Reionization mismatch at {where} ({a} vs {b})")
    d = rec["default_solution"]
    default = Reionization(recombination=Recombination())
    s = default.summary()
    for k in ("z_re", "tau", "z_start", "z_10_percent_ionized", "z_90_percent_ionized"):
        close(s[k], d["summary"][k], "default/" + k)
    for row, new in zip(d["table"], default.table([r["z"] for r in d["table"]])):
        for k, v in row.items():
            close(new[k], v, f"default/z={row['z']}/{k}")
    for name in PLANCK_SETS:
        q = get_parameters(name)
        row = rec["planck2018"][name]
        r = Reionization(Background(q), helium_fraction=row["helium_mass_fraction"])
        close(r.z_re, row["z_re"]["ours"], f"{name}/z_re")
        if row["z_re"]["planck"] != q.reference["z_re"] or row["z_re"]["sigma"] != q.reference_sigma["z_re"]:
            raise ValueError(f"Planck z_re reference changed for {name}")
        if abs(row["z_re"]["pull"]) >= 0.1:
            raise ValueError(f"{name}: z_re is {row['z_re']['pull']:.2f} sigma from Planck 2018")
    bf = rec["planck2018"]["best_fit_table1"]
    if abs(bf["difference"]) > bf["planck_rounding"]:
        raise ValueError("Best-fit z_re no longer rounds to Planck's 7.68")
    if rec["camb"]["max_z_re_difference"] > 1e-4:
        raise ValueError("z_re departs from CAMB by more than 1e-4")
    if abs(rec["numerics"]["relative"]) > 1e-9:
        raise ValueError("Optical depth quadrature departs from the fine Simpson rule")
    return rec


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--class-root", type=Path)
    ap.add_argument("--out", type=Path, default=Path("runs"))
    args = ap.parse_args()
    import time
    t0 = time.time()
    res = check(args.class_root)
    write(args.out / "reionization_check.json", res)
    print("default z_re %.4f tau %.5f" % (res["ours"]["z_re"], res["ours"]["tau"]))
    print("CAMB max |dz_re| %.2e" % res["camb"]["max_z_re_difference"])
    if "class" in res:
        c = res["class"]
        print("CLASS z_re diff %.2e; tau same definition diff %.2e" % (
            c["z_re_from_tau"]["difference"], c["tau_from_z_re"]["difference_same_definition"]))
    for name, row in res["planck2018"].items():
        if "z_re" in row:
            print(f"{name}: z_re {row['z_re']['ours']:.3f} vs {row['z_re']['planck']} +/- "
                  f"{row['z_re']['sigma']} pull {row['z_re']['pull']:+.3f}")
    bf = res["planck2018"]["best_fit_table1"]
    print(f"best fit: z_re {bf['ours']:.4f} (CAMB {bf['camb']:.4f}, Planck {bf['planck']})")
    for r in res["neutral_fraction"]["rows"]:
        print(f"  z {r['z']:.2f} data {r['value']} model {r['model']:.3f} "
              f"[{r['model_tau_plus_sigma']:.3f}, {r['model_tau_minus_sigma']:.3f}] "
              + (f"pull {r['pull']:+.2f}" if 'pull' in r else f"limit ok {r['within_limit']}"))
    for label, f in res["neutral_fraction"]["fits"].items():
        for k in ("fixed_width", "free_width"):
            t = f[k]
            print(f"  fit {label} {k}: z_re {t['z_re']['mean']:.2f}+/-{t['z_re']['sd']:.2f} "
                  f"tau {t['tau']['mean']:.4f}+/-{t['tau']['sd']:.4f} best {t['best_fit']} "
                  f"vs Planck {t['tau_minus_planck_sigma']:+.2f} sigma")
    print("numerics", res["numerics"])
    print(f"{time.time() - t0:.0f} s")
