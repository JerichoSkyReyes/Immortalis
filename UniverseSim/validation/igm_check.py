"""Check the intergalactic gas temperature against Lyman-alpha forest
measurements, Puchwein et al.'s own calculation and Planck 2018.

Puchwein, Haardt, Haehnelt & Madau 2019, doi:10.1093/mnras/stz222.

Five kinds of comparison, kept apart in the output:

  same_model     Puchwein et al. 2019 (arXiv:1801.04931) ran the same
                 ultraviolet background and rate network in their one-cell
                 code: their T_0, H II and He III curves (digitized from the
                 vector paths of their Fig. 5) and the redshifts and optical
                 depth they quote
  data           temperatures at mean density T_0 and slopes gamma measured
                 from the Lyman-alpha forest by five groups, and the neutral
                 hydrogen fractions of reionization_check
  planck         the Thomson optical depth against Planck 2018
  sensitivity    the choices the published rate network leaves open, the
                 parameter set and the starting redshift
  numerics       the Rosenbrock integrator against scipy's Radau at rtol
                 1e-10, and the join to the recombination solution

    python -m validation.igm_check

Needs numpy, scipy and camb (for the helium fraction, as the other checks).
Writes runs/igm_check.json; takes about half a minute.
"""
import argparse
import math
from pathlib import Path
import platform
import sys
import time

import numpy as np

from immortalis.cosmology import Background
from immortalis.igm import IntergalacticGas, thermal_state, SOLVER_VERSION
from immortalis.parameters import get_parameters
from immortalis.recombination import Recombination
from immortalis.reionization import Reionization
from .qualification import write, read
from .recombination_check import BBN_TABLE, bbn_helium
from .reionization_check import NEUTRAL_FRACTION, neutral_chi2

PARAMETER_SET = "planck18_TTTEEE_lowE_lensing_BAO"
Z_TABLE = (0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 2.75, 3.0, 3.25, 3.5, 4.0, 4.5, 5.0, 5.5,
           6.0, 6.2, 6.5, 7.0, 7.5, 8.0, 9.0, 10.0, 12.0, 14.0, 15.0, 15.1, 17.0, 20.0)

# Puchwein et al. 2019, arXiv:1801.04931v1 source, figures/ionization_Q_vs_sim_temp.pdf
# (Fig. 5), blue solid curves (fiducial model, non-equilibrium one-cell code).
# Vertex coordinates read with PyMuPDF 2.2 (page.get_drawings) on 18 December
# 2026 and mapped to data with the axis tick marks: z = 0 and 16 at x = 39.5
# and 227.8 pt; fraction 0 and 1 at y = 174.7 and 61.4 pt; T = 0 and 15000 K at
# y = 344.6 and 210.4 pt. One point is about 0.08 in z, 0.009 in fraction and
# 112 K in temperature; the line positions are given to 0.01 pt.
P19_T0 = (
    (0.001, 3699.3), (0.249, 4761.5), (1.038, 7872), (1.429, 9423.9), (1.739, 10725.2),
    (2.004, 11918.1), (2.249, 13113), (2.58, 14873.3), (2.732, 15682.8), (2.819,
    16076.5), (2.872, 16250.1), (2.908, 16320.5), (2.944, 16345.6), (2.981, 16324.2),
    (3.037, 16218.6), (3.093, 16031.1), (3.208, 15491.9), (3.346, 14725.5), (3.615,
    13140.2), (3.767, 12328.4), (3.901, 11701), (4.015, 11240), (4.132, 10841), (4.228,
    10569.1), (4.325, 10340), (4.425, 10154.2), (4.5, 10044.9), (4.577, 9960.7), (4.655,
    9901.3), (4.734, 9866.6), (4.814, 9856.1), (4.895, 9869.2), (4.977, 9905.7), (5.061,
    9965.4), (5.174, 10080.9), (5.289, 10237.6), (5.406, 10436.6), (5.525, 10679.3),
    (5.678, 11048.4), (5.865, 11589.5), (5.994, 11950.8), (6.059, 12092), (6.091,
    12120.6), (6.124, 12125.6), (6.19, 12143.2), (6.223, 12128.2), (6.29, 12043.1),
    (6.392, 11820.9), (6.706, 11221.7), (6.813, 11042.8), (7.609, 10130.9), (7.81,
    9890.5), (8.016, 9605.2), (8.227, 9274.3), (8.443, 8890.8), (8.798, 8202.9), (9.356,
    7100.1), (9.746, 6368), (10.099, 5744.5), (10.464, 5141.1), (10.896, 4474.1),
    (11.287, 3906.6), (11.632, 3438.3), (11.987, 2988.1), (12.352, 2556.1), (12.791,
    2071), (13.244, 1603.8), (13.712, 1154.2), (14.195, 723.8), (14.623, 371.6),
    (15.062, 37)
)
P19_X_HII = (
    (0.001, 0.99984), (5.089, 0.99982), (5.865, 0.99974), (5.994, 0.99894), (6.059,
    0.99627), (6.157, 0.98207), (6.223, 0.96898), (6.29, 0.94956), (6.426, 0.8983),
    (6.742, 0.7796), (6.922, 0.71903), (7.145, 0.65108), (7.335, 0.59893), (7.53,
    0.54985), (7.729, 0.50424), (7.933, 0.46161), (8.142, 0.42208), (8.356, 0.38512),
    (8.574, 0.35066), (8.798, 0.31857), (9.027, 0.28878), (9.261, 0.26115), (9.501,
    0.23555), (9.746, 0.21186), (9.997, 0.18994), (10.254, 0.16974), (10.57, 0.14766),
    (10.896, 0.12757), (11.23, 0.10925), (11.574, 0.09266), (11.927, 0.07768), (12.352,
    0.0621), (12.791, 0.04824), (13.31, 0.03419), (13.848, 0.02188), (14.408, 0.01115),
    (15.062, 0.00079)
)
P19_X_HEIII = (
    (0.001, 0.999), (1.287, 0.99935), (2.088, 0.99854), (2.434, 0.99712), (2.613,
    0.9948), (2.68, 0.99263), (2.749, 0.98845), (2.801, 0.98306), (2.854, 0.97313),
    (2.908, 0.95566), (2.963, 0.92921), (3.247, 0.73159), (3.427, 0.60512), (3.594,
    0.4989), (3.745, 0.41443), (3.878, 0.34962), (4.015, 0.29229), (4.132, 0.25011),
    (4.252, 0.21269), (4.375, 0.17966), (4.5, 0.15115), (4.629, 0.12699), (4.76,
    0.10662), (4.895, 0.08952), (5.033, 0.07508), (5.174, 0.06281), (5.347, 0.05037),
    (5.525, 0.03988), (5.771, 0.02795), (6.091, 0.01515), (6.257, 0.00988), (6.461,
    0.00599), (6.742, 0.00327), (7.297, 0.00121)
)
# Quoted in the text and Table 1 of Puchwein et al. 2019 (fiducial model).
P19_QUOTED = dict(z_HI_end=6.2, z_HeII_end=2.8, tau=0.065, T_peak_z=6.2,
                  T_peak=1.2e4, T_before_HeII=1.0e4, z_HeII_onset=4.5)

# Temperature at mean density T_0 [K] and slope gamma, each (value, +, -), read
# from the papers' LaTeX sources on arXiv on 18 December 2026.
T0_DATA = {
    "Hiss2018": dict(
        source="Hiss, Walther, Hennawi et al. 2018, doi:10.3847/1538-4357/aada86, arXiv:1710.00700, table of measured and adopted values",
        method="cutoff of the line-width/column-density distribution (Voigt profiles)",
        rows=[(2.0, (13721, 1694, 2152), (1.47, 0.12, 0.10)),
              (2.2, (10927, 1961, 3843), (1.67, 0.27, 0.14)),
              (2.4, (13334, 1206, 1530), (1.56, 0.12, 0.12)),
              (2.6, (16281, 1940, 1601), (1.38, 0.08, 0.10)),
              (2.8, (20036, 1416, 1507), (1.29, 0.07, 0.07)),
              (3.0, (18371, 1087, 1388), (1.12, 0.12, 0.06)),
              (3.2, (16244, 1153, 1135), (1.38, 0.13, 0.13)),
              (3.4, (13439, 1542, 2318), (1.31, 0.14, 0.10))]),
    "Walther2019": dict(
        source="Walther, Onorbe, Hennawi & Lukic 2019, doi:10.3847/1538-4357/aafad1, arXiv:1808.04367, "
               "Table 3, results with a flat prior on the mean flux (statistical errors; "
               "the authors expect systematics of 0.5-1 sigma)",
        method="small-scale Lyman-alpha flux power spectrum",
        rows=[(1.8, (6840, 1800, 1200), (1.97, 0.16, 0.26)),
              (2.0, (7340, 930, 710), (2.15, 0.09, 0.26)),
              (2.2, (7890, 850, 680), (2.13, 0.09, 0.13)),
              (2.4, (8310, 1100, 780), (2.07, 0.13, 0.18)),
              (2.6, (10000, 1500, 900), (1.93, 0.15, 0.17)),
              (2.8, (10000, 1100, 870), (2.16, 0.09, 0.13)),
              (3.0, (14290, 3100, 2700), (1.47, 0.26, 0.24)),
              (3.2, (11150, 2300, 1500), (1.85, 0.21, 0.25)),
              (3.4, (13300, 3000, 2200), (1.82, 0.24, 0.27)),
              (3.6, (10100, 3600, 3000), (1.74, 0.28, 0.36)),
              (3.8, (10290, 2900, 2500), (1.74, 0.29, 0.39)),
              (4.0, (8630, 2700, 1900), (1.42, 0.37, 0.34)),
              (4.2, (9050, 1200, 820), (1.73, 0.33, 0.40)),
              (4.6, (9100, 1200, 1200), (1.54, 0.37, 0.39)),
              (5.0, (5350, 1200, 920), (1.54, 0.31, 0.33)),
              (5.4, (5970, 1500, 1300), (1.55, 0.29, 0.29))]),
    "Gaikwad2021": dict(
        source="Gaikwad, Srianand, Haehnelt & Choudhury 2021, doi:10.1093/mnras/stab2017, "
               "arXiv:2009.00016, Table 2 (total uncertainty)",
        method="four statistics combined: flux power spectrum, b-N distribution, "
               "wavelets and curvature",
        rows=[(2.0, (9500, 1393, 1393), (1.500, 0.096, 0.096)),
              (2.2, (11000, 1028, 1028), (1.425, 0.133, 0.133)),
              (2.4, (12750, 1132, 1132), (1.325, 0.122, 0.122)),
              (2.6, (13500, 1390, 1390), (1.275, 0.122, 0.122)),
              (2.8, (14750, 1341, 1341), (1.250, 0.109, 0.109)),
              (3.0, (14750, 1322, 1322), (1.225, 0.120, 0.120)),
              (3.2, (12750, 1493, 1493), (1.275, 0.129, 0.129)),
              (3.4, (11250, 1125, 1125), (1.350, 0.108, 0.108)),
              (3.6, (10250, 1070, 1070), (1.400, 0.101, 0.101)),
              (3.8, (9250, 876, 876), (1.525, 0.140, 0.140))]),
    "Boera2019": dict(
        source="Boera, Becker, Bolton & Nasir 2019, doi:10.3847/1538-4357/aafee4, arXiv:1809.06980, Table 5",
        method="Lyman-alpha flux power spectrum",
        rows=[(4.2, (8130, 1340, 970), (1.21, 0.23, 0.28)),
              (4.6, (7310, 1350, 880), (1.29, 0.19, 0.26)),
              (5.0, (7370, 1670, 1390), (1.33, 0.18, 0.27))]),
    "Gaikwad2020": dict(
        source="Gaikwad, Rauch, Haehnelt et al. 2020, doi:10.1093/mnras/staa907, arXiv:2001.10018, "
               "Table 3, constraints from optically thin simulations",
        method="transmission spikes in the Lyman-alpha forest at z > 5",
        rows=[(5.4, (11000, 1600, 1600), (1.20, 0.18, 0.18)),
              (5.6, (10500, 2100, 2100), (1.28, 0.19, 0.19)),
              (5.8, (12000, 2200, 2200), (1.04, 0.22, 0.22))]),
}


def _interp(x, xs, ys):
    return float(np.interp(x, xs, ys))


def _pull(model, value, plus, minus):
    return (model - value) / (plus if model > value else minus)


def same_model(gas):
    """Our run against Puchwein et al.'s curves and quoted numbers."""
    rows_T = [dict(z=z, p19=v, ours=gas.T(z), relative=gas.T(z) / v - 1.0) for z, v in P19_T0]
    rows_H = [dict(z=z, p19=v, ours=gas.state(z)["x_HII"], difference=gas.state(z)["x_HII"] - v)
              for z, v in P19_X_HII]
    rows_He = [dict(z=z, p19=v, ours=gas.state(z)["x_HeIII"], difference=gas.state(z)["x_HeIII"] - v)
               for z, v in P19_X_HEIII]

    def worst(rows, key, lo, hi):
        sel = [r for r in rows if lo <= r["z"] < hi]
        return max(abs(r[key]) for r in sel) if sel else None
    s = gas.summary()
    quoted = dict(
        z_HI_end=dict(p19=P19_QUOTED["z_HI_end"], ours_T_peak=s["T_peak_hydrogen"]["z"],
                      ours_x_HII_0p99=s["z_HII_0p99"], ours_x_HII_0p999=s["z_HII_0p999"]),
        z_HeII_end=dict(p19=P19_QUOTED["z_HeII_end"], ours_x_HeIII_0p99=s["z_HeIII_0p99"],
                        ours_T_peak=s["T_peak_helium"]["z"]),
        T_peak=dict(p19=P19_QUOTED["T_peak"], ours=s["T_peak_hydrogen"]["T"]),
        T_at_HeII_onset=dict(z=P19_QUOTED["z_HeII_onset"], p19=P19_QUOTED["T_before_HeII"],
                             ours=gas.T(P19_QUOTED["z_HeII_onset"])),
        tau=dict(p19=P19_QUOTED["tau"], ours=s["tau_to_z_start"]))
    return dict(
        T0=rows_T, x_HII=rows_H, x_HeIII=rows_He, quoted=quoted,
        T0_worst_relative={"z<6": worst(rows_T, "relative", 0, 6),
                           "6<=z<12": worst(rows_T, "relative", 6, 12),
                           "12<=z<14.5": worst(rows_T, "relative", 12, 14.5)},
        x_HII_worst=worst(rows_H, "difference", 0, 15.2),
        x_HeIII_worst=worst(rows_He, "difference", 0, 15.2),
        note=("Puchwein et al. do not state their cosmology or recombination cooling rates; "
              "this run uses the engine's Planck 2018 parameters. Their curves were digitized "
              "from a figure, about 0.01 in fraction and 100 K in temperature."))


def temperature_data(ts_rows):
    """Pulls of T_0 and gamma against each data set."""
    by_z = {round(r["z"], 6): r for r in ts_rows}
    out = {}
    for name, d in T0_DATA.items():
        rows = []
        for z, (T, Tp, Tm), (g, gp, gm) in d["rows"]:
            m = by_z[round(z, 6)]
            rows.append(dict(z=z, T0=T, T0_plus=Tp, T0_minus=Tm, model_T0=m["T0"],
                             pull_T0=_pull(m["T0"], T, Tp, Tm),
                             gamma=g, gamma_plus=gp, gamma_minus=gm, model_gamma=m["gamma"],
                             pull_gamma=_pull(m["gamma"], g, gp, gm)))
        out[name] = dict(source=d["source"], method=d["method"], rows=rows,
                         chi2_T0=sum(r["pull_T0"] ** 2 for r in rows),
                         chi2_gamma=sum(r["pull_gamma"] ** 2 for r in rows),
                         n=len(rows),
                         mean_ratio_T0=sum(r["model_T0"] / r["T0"] for r in rows) / len(rows))
    return out


def data_redshifts():
    return sorted({z for d in T0_DATA.values() for z, *_ in d["rows"]})


def neutral_section(gas, bg, Y, rec):
    tanh = Reionization(bg, helium_fraction=Y, recombination=rec)
    rows = []
    for r in NEUTRAL_FRACTION:
        m = gas.state(r["z"])["x_HI"]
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
        chi[label] = dict(model=neutral_chi2([gas.state(r["z"])["x_HI"] for r in sel], sel),
                          tanh_at_planck_tau=neutral_chi2([tanh.x_HI(r["z"]) for r in sel], sel),
                          n=len(sel))
    return dict(rows=rows, chi2=chi,
                note=("The model's x_HI is the neutral fraction of one parcel at mean density in "
                      "a uniform background, not a volume average over ionized bubbles and "
                      "neutral regions. Puchwein et al. show that their one-cell ionized "
                      "fraction follows the ionized volume implied by their photon budget."))


def scipy_check(gas):
    from scipy.integrate import solve_ivp
    y = list(gas.y_start)
    zs_out, T_ours, T_ref, xhi_ours, xhi_ref = [], [], [], [], []
    segs = [(gas.z_start, gas._uvb_z[-1], None)] + [
        (gas._uvb_z[s + 1], gas._uvb_z[s], s) for s in range(len(gas._uvb_z) - 2, -1, -1)]
    for zhi, zlo, seg in segs:
        if zhi <= zlo:
            continue
        sol = solve_ivp(lambda z, v: gas.rhs(z, v, seg), (zhi, zlo), y, method="Radau",
                        rtol=1e-10, atol=[1e-16, 1e-16, 1e-16, 1e-8], dense_output=True)
        if not sol.success:
            raise RuntimeError(sol.message)
        for z in (zhi, 0.5 * (zhi + zlo)):
            v = sol.sol(z)
            zs_out.append(z)
            T_ref.append(float(v[3]))
            xhi_ref.append(1.0 - float(v[0]))
            T_ours.append(gas.T(z))
            xhi_ours.append(gas.state(z)["x_HI"])
        y = list(sol.y[:, -1])
    rel_T = max(abs(a / b - 1) for a, b in zip(T_ours, T_ref))
    rel_x = max(abs(a / b - 1) for a, b in zip(xhi_ours, xhi_ref) if b > 0)
    return dict(method="scipy Radau, rtol 1e-10", points=len(zs_out),
                max_relative_T=rel_T, max_relative_x_HI=rel_x)


def slope_check(mean, redshifts, rows, delta=1e-3):
    """Integrate the two perturbed parcels independently with SciPy Radau."""
    from scipy.integrate import solve_ivp
    hi, lo = mean.symmetric_pair(delta)
    if hi._step_lo != lo._step_lo:
        raise RuntimeError("Parcel step sequences diverged")

    def reference(gas):
        y = list(gas.y_start)
        temperatures = {}
        segs = [(gas.z_start, gas._uvb_z[-1], None)] + [
            (gas._uvb_z[i+1], gas._uvb_z[i], i) for i in range(len(gas._uvb_z)-2, -1, -1)]
        for a, b, seg in segs:
            if a <= b:
                continue
            sol = solve_ivp(lambda z, v: gas.rhs(z, v, seg), (a, b), y, method="Radau",
                            rtol=1e-10, atol=[1e-16, 1e-16, 1e-16, 1e-8], dense_output=True)
            if not sol.success:
                raise RuntimeError(sol.message)
            for z in redshifts:
                if b <= z <= a:
                    temperatures[z] = float(sol.sol(z)[3])
            y = list(sol.y[:, -1])
        return temperatures

    hot, cold = reference(hi), reference(lo)
    checks = []
    for row in rows:
        z = row["z"]
        # The linear growth factor is an input to both integrations.
        slope = 1 + math.log(hot[z] / cold[z]) / math.log(hi._density(z)[0] / lo._density(z)[0])
        checks.append(dict(z=z, gamma_radau=slope, difference=row["gamma"]-slope))
    return dict(delta=delta, method="independent Radau steps, rtol 1e-10",
                max_absolute_gamma=max(abs(r["difference"]) for r in checks), rows=checks)


def join_check(gas, rec):
    z = gas.uvb[-1][0] + 0.05
    st = gas.state(z)
    return dict(z=z, T=st["T"], T_recombination=rec.T_m(z), relative_T=st["T"] / rec.T_m(z) - 1,
                x_e=st["x_e"], x_e_recombination=rec.x_e(z),
                relative_x_e=st["x_e"] / rec.x_e(z) - 1,
                note=("Above the top of the rate table only recombination, Compton scattering "
                      "and expansion act; this network uses case A rates without RECFAST's "
                      "three-level atom, so x_e drifts slightly."))


def sensitivity(bg, Y, rec, base):
    zs = (2.0, 3.0, 4.0, 5.0, 6.0)
    cases = {
        "recombination_cooling_three_quarters_kT": dict(recombination_cooling="three_quarters_kT"),
        "excitation_t0_5e7": dict(excitation_t0=5e7),
        "z_start_30": dict(z_start=30.0),
        "rtol_1e-8": dict(rtol=1e-8),
    }
    out = {}
    for name, kw in cases.items():
        g = IntergalacticGas(bg, helium_fraction=Y, recombination=rec, **kw)
        out[name] = dict(T0_relative={f"{z:g}": g.T(z) / base.T(z) - 1 for z in zs},
                         tau=g.optical_depth())
    q = get_parameters("planck18_TTTEEE_lowE_lensing")
    g = IntergalacticGas(Background(q), helium_fraction=Y)
    out["parameter_set_lensing"] = dict(T0_relative={f"{z:g}": g.T(z) / base.T(z) - 1 for z in zs},
                                        tau=g.optical_depth())
    return out


def check():
    import camb
    import scipy
    p = get_parameters(PARAMETER_SET)
    bg = Background(p)
    Y = bbn_helium(p)
    rec = Recombination(bg, helium_fraction=Y)
    gas = IntergalacticGas(bg, helium_fraction=Y, recombination=rec)
    res = dict(solver=SOLVER_VERSION, parameter_set=p.name, helium_mass_fraction=Y,
               helium_source=f"CAMB {camb.__version__} bbn table {BBN_TABLE}",
               environment=dict(python=platform.python_version(), platform=platform.platform(),
                                camb=camb.__version__, numpy=np.__version__,
                                scipy=scipy.__version__))
    res["default_solution"] = dict(summary=gas.summary(), table=gas.table(Z_TABLE))
    zd = data_redshifts()
    ts = thermal_state(bg, redshifts=zd, helium_fraction=Y, recombination=rec)
    res["thermal_state"] = ts["rows"]
    res["same_model"] = same_model(gas)
    res["temperature_data"] = temperature_data(ts["rows"])
    res["neutral_fraction"] = neutral_section(gas, bg, Y, rec)
    tau = gas.optical_depth()
    res["planck2018"] = dict(tau=tau, planck=p.tau_reio, sigma=p.sigma["tau_reio"],
                             pull=(tau - p.tau_reio) / p.sigma["tau_reio"],
                             note="tau counts every free electron from today to z = 20.")
    res["sensitivity"] = sensitivity(bg, Y, rec, gas)
    res["numerics"] = dict(scipy=scipy_check(gas), join=join_check(gas, rec),
                           slope=slope_check(gas, zd, ts["rows"]))
    return res


def compare_slopes(ts, stored, reference, close):
    """Compare the synchronized solver with the stored independent integration."""
    if reference["delta"] != 1e-3:
        raise ValueError("Wrong density contrast")
    if [r["z"] for r in ts] != data_redshifts():
        raise ValueError("Missing or reordered IGM observations")
    deviations = []
    for a, b, radau in zip(ts, stored, reference["rows"], strict=True):
        if a["z"] != radau["z"] or a["z"] != b["z"]:
            raise ValueError("Mismatched redshifts for slope comparison")
        residual = b["gamma"] - radau["gamma_radau"]
        close(residual, radau["difference"], "stored slope residual")
        deviations.append(abs(residual))
        if not abs(a["gamma"] - radau["gamma_radau"]) < 1.e-6:
            raise ValueError(f"IGM slope disagrees with Radau at z={a['z']}")
        close(a["T0"], b["T0"], f"thermal_state/{b['z']}/T0")
        close(a["gamma"], b["gamma"], f"thermal_state/{b['z']}/gamma")
    close(max(deviations), reference["max_absolute_gamma"], "slope residual maximum")


def replay(out, rtol=1e-6):
    """Recompute the standard-library parts of the stored record."""
    rec_json = read(Path(out) / "igm_check.json")

    def close(a, b, where):
        if a is None or b is None:
            if a is not b:
                raise ValueError(f"IGM mismatch at {where} ({a} vs {b})")
            return
        if not math.isclose(a, b, rel_tol=rtol, abs_tol=1e-9):
            raise ValueError(f"IGM mismatch at {where} ({a} vs {b})")
    p = get_parameters(rec_json["parameter_set"])
    bg = Background(p)
    Y = rec_json["helium_mass_fraction"]
    rec = Recombination(bg, helium_fraction=Y)
    gas = IntergalacticGas(bg, helium_fraction=Y, recombination=rec)
    d = rec_json["default_solution"]
    s = gas.summary()
    for k in ("z_HII_half", "z_HII_0p99", "z_HII_0p999", "z_HeIII_half", "z_HeIII_0p99",
              "tau_to_z_start"):
        close(s[k], d["summary"][k], "default/" + k)
    for k in ("z", "T"):
        close(s["T_peak_hydrogen"][k], d["summary"]["T_peak_hydrogen"][k], "peak/" + k)
    for row, new in zip(d["table"], gas.table([r["z"] for r in d["table"]])):
        for k, v in row.items():
            close(new[k], v, f"default/z={row['z']}/{k}")
    sm = same_model(gas)
    if sm["T0_worst_relative"]["z<6"] > 0.03 or sm["x_HII_worst"] > 0.02 or sm["x_HeIII_worst"] > 0.02:
        raise ValueError("IGM run departs from Puchwein et al.'s one-cell curves")
    for k, v in sm["T0_worst_relative"].items():
        close(v, rec_json["same_model"]["T0_worst_relative"][k], "same_model/" + k)
    ts = thermal_state(bg, redshifts=[r["z"] for r in rec_json["thermal_state"]],
                       helium_fraction=Y, recombination=rec)["rows"]
    if rec_json["solver"] != SOLVER_VERSION:
        raise ValueError("Wrong IGM version")
    compare_slopes(ts, rec_json["thermal_state"], rec_json["numerics"]["slope"], close)
    td = temperature_data(ts)
    for name, sect in td.items():
        close(sect["chi2_T0"], rec_json["temperature_data"][name]["chi2_T0"], name + "/chi2")
    if rec_json["numerics"]["scipy"]["max_relative_T"] > 1e-4:
        raise ValueError("IGM temperature departs from the scipy Radau solution")
    return rec_json


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("runs"))
    args = ap.parse_args()
    t0 = time.time()
    res = check()
    write(args.out / "igm_check.json", res)
    s = res["default_solution"]["summary"]
    print(f"x_HII 0.5 at z {s['z_HII_half']:.3f}, 0.99 at {s['z_HII_0p99']:.3f}; "
          f"He III 0.99 at {s['z_HeIII_0p99']:.3f}; tau {s['tau_to_z_start']:.5f}")
    print("peaks", s["T_peak_hydrogen"], s["T_peak_helium"])
    sm = res["same_model"]
    print("vs Puchwein one-cell: T0 worst", sm["T0_worst_relative"],
          "x_HII worst %.4f x_HeIII worst %.4f" % (sm["x_HII_worst"], sm["x_HeIII_worst"]))
    print("quoted", sm["quoted"])
    for name, sect in res["temperature_data"].items():
        print(f"{name}: n {sect['n']} chi2 T0 {sect['chi2_T0']:.1f} gamma {sect['chi2_gamma']:.1f} "
              f"mean model/data {sect['mean_ratio_T0']:.3f}")
        for r in sect["rows"]:
            print(f"   z {r['z']:.1f} T0 {r['T0']:6.0f} model {r['model_T0']:6.0f} pull {r['pull_T0']:+.2f}"
                  f" | gamma {r['gamma']:.2f} model {r['model_gamma']:.3f} pull {r['pull_gamma']:+.2f}")
    nf = res["neutral_fraction"]
    for r in nf["rows"]:
        print(f"  x_HI z {r['z']:.2f} data {r['value']} model {r['model']:.3f} tanh {r['tanh_at_planck_tau']:.3f} "
              + (f"pull {r['pull']:+.2f}" if 'pull' in r else f"limit ok {r['within_limit']}"))
    print("neutral chi2", nf["chi2"])
    print("planck", res["planck2018"])
    print("sensitivity", res["sensitivity"])
    print("numerics", res["numerics"])
    print(f"{time.time() - t0:.0f} s")
