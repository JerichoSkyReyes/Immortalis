#!/usr/bin/env python3
"""
Generate VALIDATION_REPORT.md from actual computation.

Derived values are computed here. Published reference values are stored
in the parameter set. The CAMB comparisons are optional.

Usage:
    python validation/run_validation.py            # writes VALIDATION_REPORT.md
    python validation/run_validation.py --stdout   # print instead
"""

from __future__ import annotations

import math
import os
import platform
import warnings
import sys
from datetime import datetime, timezone

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from immortalis.cosmology import Background, SOLVER_VERSION, A_MIN_VALID
from immortalis.parameters import get_parameters

MPC = 3.085677581491367e22
MPC_KM = 3.085677581491367e19
GYR = 1e9 * 365.25 * 86400.0

try:
    import camb
    HAVE_CAMB = True
except ImportError:
    HAVE_CAMB = False

try:
    from scipy.integrate import quad, IntegrationWarning
    HAVE_SCIPY = True
except ImportError:
    HAVE_SCIPY = False


def v7_H(a, H0_km_s_Mpc=67.66, Om=0.3111, Or=9.1e-5):
    """The v7 three-fluid expansion rate, reproduced for regression testing."""
    H0 = H0_km_s_Mpc * 1000.0 / MPC
    return H0 * math.sqrt(Or / a ** 4 + Om / a ** 3 + (1.0 - Om - Or))


def build_camb(p):
    pars = camb.CAMBparams()
    pars.set_cosmology(H0=p.H0, ombh2=p.omega_b, omch2=p.omega_cdm,
                       omk=p.Omega_k, mnu=p.sum_m_nu_eV, nnu=p.N_eff,
                       TCMB=p.T_cmb_K, tau=p.tau_reio,
                       num_massive_neutrinos=p.n_massive,
                       neutrino_hierarchy='degenerate')
    pars.InitPower.set_params(As=math.exp(p.ln10As) / 1e10, ns=p.n_s)
    return camb.get_background(pars)


def main(to_stdout: bool = False) -> str:
    p = get_parameters("planck18_TTTEEE_lowE_lensing_BAO")
    bg = Background(p)
    s = bg.summary()["derived"]
    L = []
    w = L.append

    w("# Immortalis v8.2 dev - background validation report")
    w("")
    w(f"Generated {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')} "
      f"by `validation/run_validation.py`.")
    w("")
    w(f"- solver: `{SOLVER_VERSION}`")
    w(f"- parameter set: `{p.name}`")
    w(f"- parameter hash: `{p.parameter_hash()}`")
    w(f"- Python {platform.python_version()} on {platform.system()} "
      f"{platform.machine()}")
    w(f"- CAMB: {'version ' + camb.__version__ if HAVE_CAMB else 'NOT INSTALLED'}")
    w(f"- SciPy: {'available' if HAVE_SCIPY else 'NOT INSTALLED'}")
    w("")
    w("Computed outputs are compared with stored reference inputs. "
      "Tolerances are stated per quantity; there is no universal tolerance.")
    w("")

    # ---------------------------------------------------------------
    w("## 1. Derived background quantities")
    w("")
    w("| quantity | value |")
    w("|---|---|")
    for k in ("Omega_b", "Omega_cdm", "Omega_gamma", "Omega_nu_massive_today",
              "Omega_nu_massless_today", "Omega_m_planck_convention",
              "Omega_r_today", "Omega_de", "closure_residual",
              "rho_crit0_kg_m3", "T_nu0_K", "age_Gyr",
              "z_eq_planck_definition", "q0", "sum_mnu_over_omega_nu_eV"):
        w(f"| `{k}` | {s[k]:.10g} |")
    w("")

    # ---------------------------------------------------------------
    w("## 2. Against published Planck 2018 TT,TE,EE+lowE+lensing+BAO")
    w("")
    w("`numerical` = how well we reproduce the same model. "
      "`sigma` = offset in units of the published observational uncertainty. "
      "These are different questions and are reported separately.")
    w("")
    w("| quantity | this engine | Planck | published 1-sigma | rel. diff | sigma |")
    w("|---|---|---|---|---|---|")
    checks = [
        ("Omega_m", s["Omega_m_planck_convention"]),
        ("age_Gyr", s["age_Gyr"]),
        ("z_eq", s["z_eq_planck_definition"]),
        ("r_drag_Mpc", bg.sound_horizon(p.reference["z_drag"]) / MPC),
        ("r_star_Mpc", bg.sound_horizon(p.reference["z_star"]) / MPC),
    ]
    for key, mine in checks:
        ref, sig = p.reference[key], p.reference_sigma[key]
        w(f"| {key} | {mine:.6f} | {ref} | {sig} | "
          f"{(mine - ref) / ref:+.2e} | {(mine - ref) / sig:+.3f} |")
    w("")
    w("r_drag and r_star take z_drag / z_star as INPUTS from Planck; this "
      "engine does not solve recombination. They are nonetheless a sharp "
      "test of H(a) from the radiation era to last scattering.")
    w("")

    # ---------------------------------------------------------------
    w("## 3. Analytic limits (closed-form cosmologies)")
    w("")
    w("Disagreement here would be a bug, so the target is machine precision.")
    w("")
    w("| case | scale factor | relative error |")
    w("|---|---|---|")
    eds = Background(get_parameters("einstein_de_sitter"))
    for a in (0.01, 0.1, 1.0):
        exact = 2.0 / (3.0 * eds.H0_SI) * a ** 1.5
        w(f"| Einstein-de Sitter, t = (2/3H0)a^(3/2) | {a} | "
          f"{abs(eds.age(a) / exact - 1):.2e} |")
    fl = Background(get_parameters().variant(T_cmb_K=0.0, N_eff=0.0,
                                             m_nu_eV=(), n_nu_total=0,
                                             name="flat_m_lambda"))
    Om, Ol = fl.Omega_b + fl.Omega_cdm, fl.Omega_de
    for a in (0.1, 1.0):
        exact = (2.0 / (3.0 * fl.H0_SI * math.sqrt(Ol))
                 * math.asinh(math.sqrt(Ol / Om) * a ** 1.5))
        w(f"| flat matter+Lambda, sinh^(2/3) solution | {a} | "
          f"{abs(fl.age(a) / exact - 1):.2e} |")
    ds = Background(get_parameters("einstein_de_sitter").variant(
        omega_cdm=0.0, name="de_sitter"))
    w(f"| de Sitter, H = const | all | "
      f"{max(abs(ds.E(a) - 1) for a in (1e-4, 1e-2, 1.0)):.2e} |")
    w("")

    # ---------------------------------------------------------------
    w("## 4. Identities and round trips")
    w("")
    w("| check | worst relative error |")
    w("|---|---|")
    w(f"| closure sum(Omega_i) - 1 | {abs(s['closure_residual']):.2e} |")
    w(f"| E(a=1) - 1 | {abs(bg.E(1.0) - 1):.2e} |")
    rt = max(abs(bg.scale_at_age(bg.age(a)) / a - 1)
             for a in (1e-8, 1e-5, 1e-2, 0.3, 1.0))
    w(f"| a -> t -> a round trip | {rt:.2e} |")
    dd = max(abs(bg.luminosity_distance(z)
                 / (bg.angular_diameter_distance(z) * (1 + z) ** 2) - 1)
             for z in (0.1, 1.0, 1089.8))
    w(f"| Etherington duality D_L = (1+z)^2 D_A | {dd:.2e} |")
    nus = max(abs((bg.Omega_nu_massive(a) + bg.Omega_nu_massless(a))
                  / bg.Omega_nu(a) - 1) for a in (1e-8, 1e-3, 1.0))
    w(f"| neutrino species split sums to total | {nus:.2e} |")
    w("")

    # ---------------------------------------------------------------
    w("## 5. Quadrature convergence")
    w("")
    ref_age = bg.age(1.0, rtol=1e-14)
    w("| requested rtol | achieved rel. error vs rtol=1e-14 |")
    w("|---|---|")
    for rtol in (1e-6, 1e-8, 1e-10, 1e-12):
        w(f"| {rtol:.0e} | {abs(bg.age(1.0, rtol=rtol) / ref_age - 1):.2e} |")
    if HAVE_SCIPY:
        bgo = Background(allow_outside_domain=True)
        tot = 0.0
        for lo, hi in [(-46., -30), (-30, -20), (-20, -10), (-10, -5),
                       (-5, -2), (-2, -0.5), (-0.5, 0.)]:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always", IntegrationWarning)
                v, _ = quad(lambda u: 1.0 / bgo.H(math.exp(u)), lo, hi,
                            epsabs=0, epsrel=1e-13, limit=400)
            for item in caught:
                w("")
                w(f"**{item.category.__name__}** on ln(a) in [{lo}, {hi}]: "
                  + " ".join(str(item.message).split()))
            tot += v
        w("")
        w(f"Independent check: integrating the identical H(a) with SciPy "
          f"QUADPACK gives {tot / GYR:.10f} Gyr against this engine's "
          f"{bg.age_Gyr():.10f} Gyr, a relative difference of "
          f"{abs(bg.age_Gyr() / (tot / GYR) - 1):.2e}. The two share H(a) but "
          f"not the quadrature, so this isolates integration error.")
    w("")

    # ---------------------------------------------------------------
    if HAVE_CAMB:
        res = build_camb(p)
        d = res.get_derived_params()
        w("## 6. Cross-validation against CAMB")
        w("")
        w(f"CAMB {camb.__version__}, identical primary parameters "
          f"(H0, omega_b, omega_cdm, Omega_k, N_eff, m_nu, T_cmb, w0, wa).")
        w("")
        w("### 6a. Expansion rate H(z)")
        w("")
        w("| z | this engine (km/s/Mpc) | CAMB | rel. diff |")
        w("|---|---|---|---|")
        worst_h = 0.0
        for z in (0.0, 0.5, 1.0, 5.0, 10.0, 1e2, 1e3, 3.387e3, 1e4, 1e5,
                  1e6, 1e7, 1e8):
            mine = bg.H_km_s_Mpc(1.0 / (1.0 + z))
            theirs = res.hubble_parameter(z)
            rel = mine / theirs - 1.0
            worst_h = max(worst_h, abs(rel))
            w(f"| {z:g} | {mine:.10g} | {theirs:.10g} | {rel:+.2e} |")
        w("")
        w(f"Worst absolute relative difference over 0 <= z <= 1e8: "
          f"**{worst_h:.2e}**.")
        w("")
        w("### 6b. Distances and derived parameters")
        w("")
        w("| quantity | this engine | CAMB | rel. diff |")
        w("|---|---|---|---|")
        for z in (0.5, 1.0, 1089.8):
            mine = bg.comoving_distance(z) / MPC
            theirs = res.comoving_radial_distance(z)
            w(f"| comoving distance z={z} (Mpc) | {mine:.8g} | {theirs:.8g} | "
              f"{mine / theirs - 1:+.2e} |")
        for label, mine, theirs in (
            ("r_drag at CAMB z_drag (Mpc)",
             bg.sound_horizon(d['zdrag']) / MPC, d['rdrag']),
            ("r_star at CAMB z_star (Mpc)",
             bg.sound_horizon(d['zstar']) / MPC, d['rstar']),
            ("z_eq", bg.z_equality(), d['zeq']),
            ("age (Gyr)", bg.age_Gyr(), res.physical_time(0.0)),
        ):
            w(f"| {label} | {mine:.8g} | {theirs:.8g} | "
              f"{mine / theirs - 1:+.2e} |")
        w("")
        if HAVE_SCIPY:
            f = lambda u: 1.0 / res.hubble_parameter(math.exp(u) - 1.0)
            v, _ = quad(f, 0.0, math.log(1 + 3e7), epsabs=0, epsrel=1e-11,
                        limit=800)
            age_from_camb = v * MPC_KM / GYR
            w("### 6c. Comparing age estimates")
            w("")
            w("The numerical integral of CAMB H(z) below runs from z=0 to z=3e7.")
            w("")
            w("| source of age | Gyr | rel. diff vs integral of CAMB's H(z) |")
            w("|---|---|---|")
            w(f"| integral of CAMB's own H(z) | {age_from_camb:.10f} | - |")
            w(f"| this engine | {bg.age_Gyr():.10f} | "
              f"{bg.age_Gyr() / age_from_camb - 1:+.2e} |")
            w(f"| CAMB `physical_time(0)` | {res.physical_time(0.0):.10f} | "
              f"{res.physical_time(0.0) / age_from_camb - 1:+.2e} |")
            w("")
            w("Compare the residuals for CAMB physical_time and integrated "
              "H(z) above. These results alone do not establish the internal "
              "cause of any discrepancy.")
            w("")

        w("## 7. What the v7 approximation cost")
        w("")
        w("v7 used a fixed `Omega_r = 9.1e-5` as a pure a^-4 fluid and took "
          "`Omega_m = 0.3111` from Planck, which already includes the massive "
          "neutrino. The neutrino was therefore counted twice and never left "
          "the radiation regime.")
        w("")
        w("| z | v7 error vs CAMB | v8 error vs CAMB | improvement |")
        w("|---|---|---|---|")
        for z in (1.0, 10.0, 1e2, 1e3, 3387.0, 1e5, 1e7):
            a = 1.0 / (1.0 + z)
            theirs = res.hubble_parameter(z)
            e7 = abs(v7_H(a) * MPC_KM / theirs - 1.0)
            e8 = abs(bg.H_km_s_Mpc(a) / theirs - 1.0)
            w(f"| {z:g} | {e7:.2e} | {e8:.2e} | {e7 / max(e8, 1e-18):.0f}x |")
        w("")
        v7age = None
        if HAVE_SCIPY:
            fv7 = lambda u: 1.0 / v7_H(math.exp(u))
            tot = 0.0
            for lo, hi in [(-46., -20), (-20, -10), (-10, -5), (-5, -2),
                           (-2, -0.5), (-0.5, 0.)]:
                vv, _ = quad(fv7, lo, hi, epsabs=0, epsrel=1e-12, limit=400)
                tot += vv
            v7age = tot / GYR
            w(f"- v7 age: {v7age:.6f} Gyr "
              f"(rel. diff vs CAMB {v7age / res.physical_time(0.0) - 1:+.2e})")
        w(f"- v8 age: {bg.age_Gyr():.6f} Gyr "
          f"(rel. diff vs CAMB {bg.age_Gyr() / res.physical_time(0.0) - 1:+.2e})")
        w("")
    else:
        w("## 6. Cross-validation against CAMB")
        w("")
        w("**NOT RUN** - CAMB is not installed in this environment, so no "
          "comparison was performed. Install with `pip install camb` and "
          "re-run. No remembered values are quoted here.")
        w("")

    w("## 8. Validity domain")
    w("")
    w(f"- Background evaluation defaults to a >= {A_MIN_VALID:g} (z <= {1/A_MIN_VALID-1:.2g}), "
      f"an adopted cutoff. Integrals to earlier times use a model extrapolation. Below that g_*(T) changes and the photon "
      f"temperature does not scale as 1/a; the solver raises "
      f"`OutsideValidityDomain` unless explicitly overridden.")
    w("- This background report excludes recombination and "
      "spatial structure. See example/FIELD.json for the separate linear field.")
    w("- Reported agreement is with CAMB's **background**, not its "
      "perturbation output.")
    w("")

    text = "\n".join(L) + "\n"
    if to_stdout:
        print(text)
    else:
        out = os.path.join(ROOT, "VALIDATION_REPORT.md")
        with open(out, "w", encoding="utf-8") as fh:
            fh.write(text)
        print(f"wrote {out} ({len(text)} bytes)")
    return text


if __name__ == "__main__":
    main("--stdout" in sys.argv)
