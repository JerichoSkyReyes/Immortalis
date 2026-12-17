"""Check the recombination solver against CAMB, CLASS and Planck 2018.

Three kinds of comparison, kept apart in the output:

  implementation  the same RECFAST model in CAMB 2.0.5 (Fortran) and in
                  CLASS's RecfastCLASS (C) with the same inputs
  model           CLASS with HyRec 2020, an effective multilevel atom, which
                  RECFAST's fudge factors are fitted to imitate
  data            Planck 2018 (arXiv:1807.06209, Table 2): z_star, r_star,
                  100 theta_star, z_drag and r_drag inferred from the measured
                  CMB spectra, at the published primary parameters

It also compares the gas temperature and electron fraction at z = 19 with
runs/thermal_start.json, which sets the starting entropy of the volume runs.

    python -m validation.recombination_check --class-root ../scratch/class

Without --class-root the CLASS rows are left out. CAMB is required.
Writes runs/recombination_check.json.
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
from immortalis.recombination import Recombination, SOLVER_VERSION
from .qualification import write, read

PLANCK_SETS = ("planck18_TTTEEE_lowE_lensing_BAO", "planck18_TTTEEE_lowE_lensing")
# Planck 2018 took the helium fraction from PArthENoPE with tau_n = 880.2 s
# (Planck 2018 VI, Sect. 7.6). CAMB ships that table.
BBN_TABLE = "PArthENoPE_880.2_standard.dat"
DATA_KEYS = ("z_star", "r_star_Mpc", "theta_star_100", "z_drag", "r_drag_Mpc")
BANDS = ((20, 200), (200, 800), (800, 1300), (1300, 1700), (1700, 2900))
Z_GRID = np.unique(np.concatenate([np.arange(20., 200., 5.), np.arange(200., 2901., 2.)]))


def bbn_helium(p):
    from camb import bbn
    return float(bbn.BBN_table_interpolator(BBN_TABLE).Y_He(p.omega_b, p.N_eff - 3.046))


def camb_case(p, Y, model, rosenbrock=True):
    import camb
    pars = camb.CAMBparams()
    pars.set_cosmology(H0=p.H0, ombh2=p.omega_b, omch2=p.omega_cdm, omk=p.Omega_k,
                       mnu=p.sum_m_nu_eV, nnu=p.N_eff, TCMB=p.T_cmb_K, tau=p.tau_reio,
                       num_massive_neutrinos=p.n_massive, neutrino_hierarchy="degenerate",
                       YHe=Y)
    pars.Recomb.set_params(recfast_approx_model=model)
    pars.Recomb.use_rosenbrock = rosenbrock
    pars.Reion.Reionization = False
    pars.InitPower.set_params(As=math.exp(p.ln10As) / 1e10, ns=p.n_s, pivot_scalar=.05)
    res = camb.get_background(pars, no_thermo=False)
    d = res.get_derived_params()
    ev = res.get_background_redshift_evolution(Z_GRID, ["x_e", "T_b"])
    derived = dict(z_star=d["zstar"], r_star_Mpc=d["rstar"], theta_star_100=d["thetastar"],
                   z_drag=d["zdrag"], r_drag_Mpc=d["rdrag"])
    return derived, np.asarray(ev["x_e"]), np.asarray(ev["T_b"])


def ours_on(rec, z):
    s = [rec.state(float(t)) for t in z]
    return np.array([v["x_e"] for v in s]), np.array([v["T_m"] for v in s])


def banded(z, mine, ref):
    rel = mine / ref - 1
    out = {}
    for lo, hi in BANDS:
        m = (z >= lo) & (z <= hi)
        if m.any():
            i = int(np.argmax(np.abs(rel[m])))
            out[f"{lo}_{hi}"] = dict(max_abs=float(np.abs(rel[m]).max()),
                                     at_z=float(z[m][i]), signed=float(rel[m][i]))
    return out


def differences(mine, ref):
    return {k: mine[k] - ref[k] for k in DATA_KEYS}


# ---------------------------------------------------------------------------
# CLASS
# ---------------------------------------------------------------------------
def class_ini(p, Y, recombination, root):
    n_massless = p.N_eff - p.N_eff / p.n_nu_total * p.n_massive
    temp = (4 / 11) ** (1 / 3) * (p.N_eff - n_massless) ** .25
    return f"""output =
root = {root}
overwrite_root = yes
write_thermodynamics = yes
thermodynamics_verbose = 1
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
reio_parametrization = reio_none
recombination = {recombination}
"""


def class_case(root, p, Y, recombination):
    from .class_build import REV
    from .ramses.interface import sha
    root = Path(root).resolve()
    d = root / "cross_build"
    exe = d / ("class.exe" if sys.platform == "win32" else "class")
    build = read(d / "build.json")
    if build["revision"] != REV or sha(exe) != build["sha256"]:
        raise ValueError("Wrong CLASS revision or executable")
    name = f"recombination_{recombination.lower()}"
    ini = d / (name + ".ini")
    ini.write_text(class_ini(p, Y, recombination, f"cross_build/{name}_"), encoding="ascii")
    proc = subprocess.run([str(exe), f"cross_build/{ini.name}"], cwd=root, capture_output=True,
                          text=True, errors="replace", timeout=600)
    if proc.returncode or "Error" in proc.stdout:
        raise RuntimeError(proc.stdout[-1800:] + "\n" + proc.stderr[-1200:])
    out = proc.stdout

    def grab(pattern):
        m = re.search(pattern, out)
        if not m:
            raise ValueError(f"CLASS output lacks {pattern}")
        return float(m.group(1))
    derived = dict(
        z_star=grab(r"crosses one at z_\* = ([0-9.]+)"),
        theta_star_100=grab(r"100\*theta_\* = ([0-9.]+)"),
        z_drag=grab(r"baryon drag stops at z = ([0-9.]+)"),
        r_drag_Mpc=grab(r"with comoving sound horizon rs = ([0-9.]+)"),
        z_visibility_peak=grab(r"maximum of visibility function\) at z = ([0-9.]+)"))
    table = np.loadtxt(d / f"{name}__thermodynamics.dat")
    z, xe, Tb = table[:, 1], table[:, 3], table[:, 7]
    keep = (z >= 20) & (z <= 2900)
    return derived, z[keep], xe[keep], Tb[keep], dict(revision=build["revision"],
                                                       sha256=build["sha256"], ini=ini.read_text())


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
    recs = {m: Recombination(bg, helium_fraction=Y, model=m) for m in ("planck", "cosmorec")}
    mine = {m: r.acoustic_scales() for m, r in recs.items()}
    for m, r in recs.items():
        mine[m]["z_visibility_peak"] = r.visibility_peak()
        mine[m]["steps"] = r.n_steps
    result["ours"] = mine
    xe_mine = {m: ours_on(r, Z_GRID) for m, r in recs.items()}

    # --- implementation: CAMB with the same RECFAST model ----------------
    impl = {}
    for m in ("planck", "cosmorec"):
        for rosen in (True, False):
            derived, xe, Tb = camb_case(p, Y, m, rosen)
            key = f"camb_{m}_" + ("rosenbrock" if rosen else "classic")
            impl[key] = dict(derived=derived, ours_minus_camb=differences(mine[m], derived),
                             x_e=banded(Z_GRID, xe_mine[m][0], xe),
                             T_m=banded(Z_GRID, xe_mine[m][1], Tb))
    result["implementation"] = impl

    # --- CLASS: RecfastCLASS (implementation) and HyRec 2020 (model) -----
    if class_root:
        cls = {}
        for rec, m in (("RECFAST", "planck"), ("HyRec", "planck")):
            derived, z, xe, Tb, build = class_case(class_root, p, Y, rec)
            ours_x, ours_T = ours_on(recs[m], z)
            ours = dict(mine[m])
            cls[rec] = dict(derived=derived,
                            ours_minus_class={k: ours[k] - derived[k] for k in derived},
                            x_e=banded(z, ours_x, xe), T_m=banded(z, ours_T, Tb),
                            compared_points=int(len(z)))
        cls["build"] = dict(revision=build["revision"], sha256=build["sha256"])
        result["class"] = cls

    # --- data: Planck 2018 Table 2 --------------------------------------
    data = {}
    for name in PLANCK_SETS:
        q = get_parameters(name)
        Yq = bbn_helium(q)
        rec = Recombination(Background(q), helium_fraction=Yq, model="planck")
        a = rec.acoustic_scales()
        camb_derived, _, _ = camb_case(q, Yq, "planck", rosenbrock=False)
        rows = {}
        for k in DATA_KEYS:
            ref, sig = q.reference[k], q.reference_sigma[k]
            rows[k] = dict(ours=a[k], planck=ref, sigma=sig, pull=(a[k] - ref) / sig,
                           camb_same_inputs=camb_derived[k])
        data[name] = dict(helium_mass_fraction=Yq, values=rows)
    result["planck2018"] = data

    # --- gas start at z = 19 against the stored CAMB value ---------------
    start = read(Path("runs") / "thermal_start.json")
    gas = {}
    for m in ("cosmorec", "planck"):
        rec = Recombination(bg, helium_fraction=start["helium_mass_fraction"], model=m)
        g = rec.gas_start(19.0)
        gas[m] = dict(temperature_K=g["temperature_K"], xe=g["xe"], mu=g["mu"],
                      temperature_relative=g["temperature_K"] / start["temperature_K"] - 1,
                      xe_relative=g["xe"] / start["xe"] - 1,
                      mu_relative=g["mu"] / start["mu"] - 1)
    gas["stored"] = {k: start[k] for k in ("temperature_K", "xe", "mu", "helium_mass_fraction")}
    result["gas_start_z19"] = gas

    # --- sensitivity and convergence ------------------------------------
    sens = {}
    for dY in (-0.003, 0.003):
        a = Recombination(bg, helium_fraction=Y + dY, model="planck").acoustic_scales()
        sens[f"helium_{dY:+.3f}"] = differences(a, mine["planck"])
    sens["cosmorec_minus_planck"] = differences(mine["cosmorec"], mine["planck"])
    conv = {}
    ref = Recombination(bg, helium_fraction=Y, model="planck", rtol=1e-9)
    ra = ref.acoustic_scales()
    rx = ours_on(ref, Z_GRID)
    for rtol in (1e-6, 1e-7, 1e-8):
        r = Recombination(bg, helium_fraction=Y, model="planck", rtol=rtol)
        x = ours_on(r, Z_GRID)
        conv[f"{rtol:.0e}"] = dict(steps=r.n_steps, **differences(r.acoustic_scales(), ra),
                                   x_e_max=float(np.abs(x[0] / rx[0] - 1).max()),
                                   T_m_max=float(np.abs(x[1] / rx[1] - 1).max()))
    result["sensitivity"] = sens
    result["convergence_against_rtol_1e-9"] = conv

    # --- a compact table of the default solution ------------------------
    default = Recombination(bg)
    zt = [0, 6, 10, 15, 19, 20, 30, 50, 100, 200, 300, 500, 700, 800, 900, 1000, 1050, 1100,
          1200, 1300, 1400, 1500, 1600, 1800, 2000, 2500, 3000, 4000, 6000, 9000]
    result["default_solution"] = dict(
        helium_mass_fraction=default.Y, model=default.model,
        acoustic=default.acoustic_scales(),
        table=[dict(z=z, **{k: v for k, v in default.state(z).items()}) for z in zt])
    return result


def replay(out, rtol=1e-6):
    """Recompute the standard-library parts of the stored record (no CAMB).

    Tolerance 1e-6: the adaptive step sequence may differ between platforms
    in the last bits, which moves results by much less than the integrator
    tolerance, not by rounding alone.
    """
    rec = read(Path(out) / "recombination_check.json")

    def close(a, b, where):
        if not math.isclose(a, b, rel_tol=rtol, abs_tol=1e-12):
            raise ValueError(f"Recombination mismatch at {where} ({a} vs {b})")
    ev = rec["default_solution"]
    default = Recombination()
    for k, v in default.acoustic_scales().items():
        close(v, ev["acoustic"][k], "default/" + k)
    for row in ev["table"]:
        s = default.state(row["z"])
        for k in ("x_e", "T_m", "x_H", "x_He"):
            close(s[k], row[k], f"default/z={row['z']}/{k}")
    for name, row in rec["planck2018"].items():
        q = get_parameters(name)
        a = Recombination(Background(q), helium_fraction=row["helium_mass_fraction"]).acoustic_scales()
        for k, v in row["values"].items():
            close(a[k], v["ours"], f"{name}/{k}")
            if v["planck"] != q.reference[k] or v["sigma"] != q.reference_sigma[k]:
                raise ValueError(f"Planck reference changed for {name}/{k}")
            if abs(v["pull"]) >= 0.5:
                raise ValueError(f"{name}/{k} is {v['pull']:.2f} sigma from Planck 2018")
    return rec


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--class-root", type=Path)
    ap.add_argument("--out", type=Path, default=Path("runs"))
    args = ap.parse_args()
    res = check(args.class_root)
    write(args.out / "recombination_check.json", res)
    for name, row in res["planck2018"].items():
        print(name)
        for k, v in row["values"].items():
            print(f"  {k:15s} ours {v['ours']:.5f}  Planck {v['planck']} +/- {v['sigma']}"
                  f"  pull {v['pull']:+.2f}")
