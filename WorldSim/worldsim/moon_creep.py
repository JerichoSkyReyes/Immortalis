"""The Moon's tidal lag: creep in the interior models (task T15d, standard library only).

T15c gave the elastic (seismic, about 1 Hz) Love numbers of each interior model; all fall 7-10%
below the monthly k2 that GRAIL measures. Over a month lunar rock also creeps, which stretches the
Moon further and delays the tide. Lunar laser ranging measures that delay as the tidal quality
factor Q at several periods (Williams and Boggs 2015), and GRAIL and LRO tracking measures k2 and Q
for the monthly and the yearly tide (Goossens et al. 2024). This module gives each model a creep
law (worldsim/creep.py), fits the law's free numbers to the monthly k2 and Q, and then predicts what
was not fitted: the yearly k2 and Q, the lag at 3 and 6 years, h2 and k3.

Two kinds of interior are fitted, both with an elastic crust and core:

  andrade  the whole mantle follows the Andrade law with Andrade time = Maxwell time (zeta = 1).
           Free: the mantle viscosity and the Andrade exponent alpha (two numbers, two data).
  basal    weber2011's partial-melt layer (330-480 km from the centre) follows the Maxwell law;
           the mantle above it follows Andrade with a laboratory alpha (0.2 or 0.3, zeta = 1).
           Free: the two viscosities. The lag peaks at one basal viscosity, so up to two
           solutions exist, one on each side of the peak.

The elastic moduli are those of moon_love (VPREMOON wave speeds, each model's own density).
GRAIL's k2 is compared with the real part of the complex k2 (Walterova et al. 2023 note that
satellite tracking measures the real part); at Q = 37 it differs from |k2| by 0.04%.

    python -m worldsim.moon_creep              results at the stored fitted values
    python -m worldsim.moon_creep --evidence   refit (about 5 minutes) and rebuild evidence/moon_creep.json
                                               (TidalPy cross-check when TidalPy is installed)
    ... --evidence --fetch                     also summarise Goossens et al.'s published model
                                               ensembles (94 MB download, cached in data/nasa/seis)
"""

import argparse
import datetime
import hashlib
import io
import json
import math
import os
import sys
import urllib.request
import zipfile
from pathlib import Path

from . import creep
from . import love
from . import moon_interior
from . import moon_love

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "nasa"
EVIDENCE = ROOT / "evidence" / "moon_creep.json"
REF_RADIUS_M = moon_love.K2_REFERENCE_RADIUS_M

# Measured values (DATA_SOURCES.md)
# GRAIL and LRO tracking, S-GOOSSENS-2024 (PGDA product 96, Table 1); k2 at 1738 km
K2_MONTHLY = (moon_love.K2_MONTHLY, moon_love.K2_MONTHLY_SIGMA)
Q_MONTHLY = (36.73, 3.519)
K2_YEARLY = (0.025909, 0.00070)
Q_YEARLY = (53.09, 13.53)
K2_PARK = (0.024223, 0.000037)          # S-PARK-2025 GL1800F case 1, 1738 km (15 x formal sigma)
# Lunar laser ranging, S-WILLIAMS-BOGGS-2015 (as tabulated by S-GOOSSENS-2024 and S-WALTEROVA-2023)
LLR_Q_MONTHLY = (38.0, 4.0)
LLR_Q_YEARLY = (41.0, 9.0)
LLR_K2_OVER_Q_YEARLY = (6.2e-4, 1.4e-4)
Q_LOWER_BOUNDS = ((3, 74.0), (6, 58.0))  # years, lowest Q allowed
H2 = (moon_love.H2_MONTHLY, moon_love.H2_MONTHLY_SIGMA)            # S-THOR-2021
K3_PARK = (0.0163, 0.0007)              # S-PARK-2025, needs a nearside-farside difference
K3_SPHERICAL_PARK = 0.00945             # S-PARK-2025: k3 their 1D seismic reference model gives
K3_PRIMARY_MISSION = ((0.0089, 0.0021, "S-KONOPLIV-2013 (as quoted by S-PARK-2025)"),
                      (0.00734, 0.0015, "S-LEMOINE-2013"))
PARK_LVZ = {"depth_km": [1257, 1407], "shear_modulus_drop": 0.97, "viscosity_pa_s": [1e15, 1e16],
            "source": "S-PARK-2025: a 97% lower monthly shear modulus 1257-1407 km deep explains the high k2; "
                      "Maxwell viscosity about 1e15-1e16 Pa s"}

# Published MCMC model ensembles of S-GOOSSENS-2024 (PGDA product 96), summarised for comparison
# (python -m worldsim.moon_creep --evidence --fetch; 94 MB, kept in data/nasa/seis/goossens2024)
GOOSSENS_DIR = "goossens2024"
GOOSSENS_ARCHIVES = {
    "with_LVZ_Andrade": {"size": 79142009,
                         "sha256": "988b29df4a7c496860c371ba2551dedba2350faaa6dcf7c4279c303f472d451e"},
    "without_LVZ_Andrade": {"size": 15220084,
                            "sha256": "63b6e39b7f1c1b6ade6bd212bc9c2db8ef2a3f3a1956420fee9f00ec48c06bf6"},
}
GOOSSENS_URL = "https://pgda.gsfc.nasa.gov/data/MoonFrequency/{name}.zip"
GOOSSENS_BURN_IN = 0.2                  # leading share of each chain left out (the archive notes give none)

LAB_ALPHAS = (0.2, 0.3)                 # S-WALTEROVA-2023: laboratory 0.2-0.4; Earth tides 0.14-0.2
ZETA = 1.0                              # Andrade time = Maxwell time (S-WALTEROVA-2023, lab olivine)
FIT_ALPHAS = [0.10 + 0.02 * i for i in range(16)]     # 0.10 ... 0.40, bracketing grid for alpha
BASAL_GRID = [12.0 + 0.25 * i for i in range(29)]     # log10 basal viscosity 12 ... 19
ETA_BOUNDS = (14.0, 32.0)                              # log10 mantle viscosity searched
PERIODS = [("fortnight", 13.660791), ("month", creep.MONTH_DAYS), ("half year", creep.YEAR_DAYS / 2.0),
           ("year", creep.YEAR_DAYS), ("3 years", 3.0 * creep.YEAR_DAYS), ("6 years", 6.0 * creep.YEAR_DAYS)]


# --- interior models with creep ------------------------------------------------------

def base_models(rows):
    """Elastic bodies and Moho radii: VPREMOON itself and the WorldSim interior models."""
    parts = moon_love.table_parts(rows)
    moho_table = 1e3 * max(r for r, vp, vs, rho in rows if vs > 4.0)     # top of the mantle rows
    out = {"VPREMOON": {"body": moon_love.table_body(rows), "moho_m": moho_table, "basal_m": None}}
    for name, shells in moon_interior.load_models().items():
        crust = next(s for s in shells if s.zone == "moon_crust")
        pml = next((s for s in shells if s.name == "partial_melt"), None)
        out[name] = {"body": moon_love.model_body(shells, parts), "moho_m": crust.r_in,
                     "basal_m": (pml.r_in, pml.r_out) if pml else None}
    return out


def crept(model, params, period_days):
    """The model's body with creep laws at one forcing period. The crust and the core stay elastic."""
    chi = creep.frequency(period_days)
    body = model["body"]
    core_top = max((s.r_out for s in body.segments if s.liquid), default=0.0)
    mantle = creep.andrade(10.0 ** params["log10_eta_mantle"], params["alpha"], params.get("zeta", ZETA), chi)
    basal = None
    if params.get("log10_eta_basal") is not None:
        basal = creep.maxwell(10.0 ** params["log10_eta_basal"], chi)
    segs = []
    for s in body.segments:
        mid = 0.5 * (s.r_in + s.r_out)
        if s.liquid or mid < core_top or mid > model["moho_m"]:
            segs.append(s)
        elif basal and model["basal_m"][0] <= mid <= model["basal_m"][1]:
            segs.append(s.with_creep(basal))
        else:
            segs.append(s.with_creep(mantle))
    return love.Body(segs)


def response(model, params, period_days, n=2, h_max=love.H_MAX):
    """Complex k_n (restated to the 1738 km reference radius) and h_n at one forcing period."""
    body = crept(model, params, period_days)
    r = love.love_numbers(body, n=n, h_max=h_max)
    return complex(r["k"]) * (body.radius / REF_RADIUS_M) ** (2 * n + 1), complex(r["h"])


def monthly(model, params, h_max=love.H_MAX):
    k, _h = response(model, params, creep.MONTH_DAYS, h_max=h_max)
    q, _kq = creep.quality(k)
    return k.real, q


# --- fitting -------------------------------------------------------------------------

def _illinois(f, a, b, fa, fb, xtol=1e-10, ftol=0.0, maxit=80):
    """Root of f between a and b (fa, fb of opposite sign): regula falsi, Illinois variant."""
    side = 0
    for _ in range(maxit):
        c = (a * fb - b * fa) / (fb - fa)
        fc = f(c)
        if fc == 0.0 or abs(b - a) < xtol or abs(fc) <= ftol:
            return c
        if (fc > 0) == (fb > 0):
            b, fb = c, fc
            if side == -1:
                fa *= 0.5
            side = -1
        else:
            a, fa = c, fc
            if side == 1:
                fb *= 0.5
            side = 1
    return c


def _mantle_eta_for_k2(model, params, k2_target, h_max=love.H_MAX):
    """log10 mantle viscosity that gives the target real k2 (None when out of reach)."""
    def f(x):
        return monthly(model, dict(params, log10_eta_mantle=x), h_max)[0] - k2_target
    lo, hi = ETA_BOUNDS
    flo, fhi = f(lo), f(hi)
    if flo < 0.0 or fhi > 0.0:          # too stiff even when soft, or too soft even when stiff
        return None
    return _illinois(f, lo, hi, flo, fhi, xtol=1e-11, ftol=1e-12 * k2_target)


def fit_andrade(model, k2_target=K2_MONTHLY[0], q_target=Q_MONTHLY[0]):
    """Mantle viscosity and Andrade alpha (zeta = 1) that give the monthly k2 and Q."""
    def g(alpha):
        eta = _mantle_eta_for_k2(model, {"alpha": alpha}, k2_target)
        if eta is None:
            return None, None
        return monthly(model, {"alpha": alpha, "log10_eta_mantle": eta})[1] - q_target, eta
    grid = []
    for a in FIT_ALPHAS:
        val, eta = g(a)
        if val is not None:
            grid.append((a, val))
    for (a1, v1), (a2, v2) in zip(grid, grid[1:]):
        if (v1 > 0) != (v2 > 0):
            alpha = _illinois(lambda a: g(a)[0], a1, a2, v1, v2, xtol=1e-12, ftol=1e-9 * q_target)
            return {"kind": "andrade", "alpha": alpha, "zeta": ZETA,
                    "log10_eta_mantle": _mantle_eta_for_k2(model, {"alpha": alpha}, k2_target),
                    "log10_eta_basal": None}
    return None


def fit_basal(model, alpha, k2_target=K2_MONTHLY[0], q_target=Q_MONTHLY[0], zeta=ZETA, grid_x=None,
              h_max=love.H_MAX):
    """Mantle and basal-layer viscosities that give the monthly k2 and Q, one fit per side of the
    basal layer's lag peak (grid_x: the log10 basal viscosities searched, BASAL_GRID by default)."""
    def g(xb):
        p = {"alpha": alpha, "zeta": zeta, "log10_eta_basal": xb}
        eta = _mantle_eta_for_k2(model, p, k2_target, h_max)
        if eta is None:
            return None, None
        return monthly(model, dict(p, log10_eta_mantle=eta), h_max)[1] - q_target, eta
    grid = []
    for xb in grid_x or BASAL_GRID:
        val, eta = g(xb)
        if val is not None:
            grid.append((xb, val))
    fits = []
    for (x1, v1), (x2, v2) in zip(grid, grid[1:]):
        if (v1 > 0) != (v2 > 0):
            xb = _illinois(lambda x: g(x)[0], x1, x2, v1, v2, xtol=1e-12, ftol=1e-9 * q_target)
            eta = _mantle_eta_for_k2(model, {"alpha": alpha, "zeta": zeta, "log10_eta_basal": xb}, k2_target, h_max)
            fits.append({"kind": "basal", "alpha": alpha, "zeta": zeta, "log10_eta_mantle": eta,
                         "log10_eta_basal": xb, "branch": "below the lag peak" if not fits else "above the lag peak"})
    return fits


# --- predictions ------------------------------------------------------------------------

def _sigma(value, measured):
    return round((value - measured[0]) / measured[1], 2)


def predict(model, params, h_max=love.H_MAX):
    """Everything a fitted model says: Love numbers and lag from a fortnight to six years, h2, k3."""
    spectrum = []
    for label, days in PERIODS:
        k, h = response(model, params, days, h_max=h_max)
        q, kq = creep.quality(k)
        row = {"period": label, "days": round(days, 4), "k2_real": round(k.real, 7), "Q": round(q, 3),
               "k2_over_Q": round(kq, 9)}
        if label == "month":
            row["h2"] = round(abs(h), 6)
        spectrum.append(row)
    k3, _h3 = response(model, params, creep.MONTH_DAYS, n=3, h_max=h_max)
    by = {r["period"]: r for r in spectrum}
    month, year = by["month"], by["year"]
    out = {"k2_monthly": month["k2_real"], "Q_monthly": month["Q"], "h2": month["h2"], "k3": round(k3.real, 6),
           "k2_yearly": year["k2_real"], "Q_yearly": year["Q"], "k2_over_Q_yearly": year["k2_over_Q"],
           "Q_3_years": by["3 years"]["Q"], "Q_6_years": by["6 years"]["Q"], "spectrum": spectrum}
    out["sigma"] = {"k2_monthly": _sigma(month["k2_real"], K2_MONTHLY), "Q_monthly": _sigma(month["Q"], Q_MONTHLY),
                    "k2_yearly": _sigma(year["k2_real"], K2_YEARLY), "Q_yearly": _sigma(year["Q"], Q_YEARLY),
                    "llr_Q_monthly": _sigma(month["Q"], LLR_Q_MONTHLY), "llr_Q_yearly": _sigma(year["Q"], LLR_Q_YEARLY),
                    "llr_k2_over_Q_yearly": _sigma(year["k2_over_Q"], LLR_K2_OVER_Q_YEARLY),
                    "h2": _sigma(month["h2"], H2), "k3_park": _sigma(k3.real, K3_PARK)}
    out["lower_bounds_met"] = {f"Q_{y}_years_at_least_{int(b)}": by[f"{y} years"]["Q"] >= b for y, b in Q_LOWER_BOUNDS}
    # what a layered model should match beyond its fit: the yearly tide from both data sets and h2
    out["matches_tidal_set"] = all(abs(out["sigma"][x]) <= 2.0
                                   for x in ("k2_yearly", "Q_yearly", "llr_k2_over_Q_yearly", "h2"))
    return out


def _label(name, p):
    if p["kind"] == "andrade":
        return f"{name}: Andrade mantle"
    return f"{name}: Andrade mantle (alpha {p['alpha']:.1f}) + Maxwell partial-melt layer, {p['branch']}"


def _rounded_params(p):
    out = dict(p)
    for key in ("alpha", "log10_eta_mantle", "log10_eta_basal"):
        if out.get(key) is not None:
            out[key] = round(out[key], 12)
    return out


def scenarios(models, fits):
    """Predictions at the given fitted parameters, with the elastic k2 and k3 for comparison."""
    out = []
    for f in fits:
        model = models[f["model"]]
        p = f["params"]
        elastic2 = love.love_numbers(model["body"], n=2)
        elastic3 = love.love_numbers(model["body"], n=3)
        scale = model["body"].radius / REF_RADIUS_M
        row = {"model": f["model"], "label": _label(f["model"], p), "params": p,
               "elastic_k2": round(elastic2["k"] * scale ** 5, 6), "elastic_k3": round(elastic3["k"] * scale ** 7, 6)}
        row.update(predict(model, p))
        out.append(row)
    return out


def fit_all(models):
    fits = []
    for name in ("VPREMOON", "weber2011", "garcia2011"):
        p = fit_andrade(models[name])
        if p:
            fits.append({"model": name, "params": _rounded_params(p)})
    for alpha in LAB_ALPHAS:
        for p in fit_basal(models["weber2011"], alpha):
            fits.append({"model": "weber2011", "params": _rounded_params(p)})
    return fits


def park_k2_sensitivity(models):
    """The weber2011 fits again with the newer, slightly larger k2 of Park et al. (2025)."""
    out = []
    m = models["weber2011"]
    fits = [fit_andrade(m, k2_target=K2_PARK[0])] + fit_basal(m, LAB_ALPHAS[-1], k2_target=K2_PARK[0])[:1]
    for p in fits:
        if p:
            p = _rounded_params(p)
            pr = predict(m, p)
            out.append({"label": _label("weber2011", p), "params": p, "k2_monthly": pr["k2_monthly"],
                        "k2_yearly": pr["k2_yearly"], "Q_yearly": pr["Q_yearly"], "h2": pr["h2"]})
    return out


def findings(sc, sens=None, ens=None):
    """Plain-language results, built from the numbers."""
    out = []
    a = [s for s in sc if s["params"]["kind"] == "andrade"]
    b = [s for s in sc if s["params"]["kind"] == "basal"]

    def span(key, rows, fmt):
        vals = [r[key] for r in rows]
        return f"{min(vals):{fmt}}-{max(vals):{fmt}}"

    def sspan(key, rows):
        vals = [r["sigma"][key] for r in rows]
        return f"{min(vals):+.1f} to {max(vals):+.1f}"
    if a:
        out.append(f"Creep in the whole mantle alone (Andrade law, zeta 1) matches the monthly k2 and Q with alpha "
                   f"{span('alpha', [r['params'] for r in a], '.2f')} and a mantle viscosity of "
                   f"10^{min(r['params']['log10_eta_mantle'] for r in a):.1f}-10^{max(r['params']['log10_eta_mantle'] for r in a):.1f} Pa s. "
                   f"Its yearly k2, {span('k2_yearly', a, '.5f')}, is close to the measured {K2_YEARLY[0]} "
                   f"({sspan('k2_yearly', a)} sigma), but its lag grows with period: yearly Q {span('Q_yearly', a, '.0f')} "
                   f"against {Q_YEARLY[0]:.0f} +/- {Q_YEARLY[1]:.0f} from tracking ({sspan('Q_yearly', a)} sigma) and "
                   f"{LLR_Q_YEARLY[0]:.0f} +/- {LLR_Q_YEARLY[1]:.0f} from laser ranging, and Q at 3 and 6 years "
                   f"({span('Q_3_years', a, '.0f')} and {span('Q_6_years', a, '.0f')}) far below the laser-ranging lower bounds "
                   f"of {Q_LOWER_BOUNDS[0][1]:.0f} and {Q_LOWER_BOUNDS[1][1]:.0f}.")
    for s in b:
        p = s["params"]
        met = all(s["lower_bounds_met"].values())
        out.append(f"weber2011's partial-melt layer (330-480 km from the centre) as a Maxwell body of "
                   f"{10 ** p['log10_eta_basal']:.1e} Pa s under an Andrade mantle with alpha {p['alpha']:.1f} "
                   f"(10^{p['log10_eta_mantle']:.1f} Pa s): yearly k2 {s['k2_yearly']:.5f} ({s['sigma']['k2_yearly']:+.1f} sigma), "
                   f"yearly Q {s['Q_yearly']:.0f} ({s['sigma']['Q_yearly']:+.1f} sigma; laser ranging "
                   f"{s['sigma']['llr_Q_yearly']:+.1f}); Q {s['Q_3_years']:.0f} at 3 years and {s['Q_6_years']:.0f} at 6 years "
                   + ("(above the lower bounds)." if met else "(below the lower bounds)."))
    if b:
        out.append("For each alpha one basal viscosity between 1e12 and 1e19 Pa s fits; it sits on the soft side of the "
                   "layer's lag peak, where the layer has nearly lost its rigidity over a month. Park et al. (2025) find "
                   "1e15-1e16 Pa s for a layer at the same depths from k2 alone, and Goossens et al. (2024) conclude from "
                   "the same monthly and yearly tides that the lower mantle has a low viscosity.")
    if ens and "with_LVZ_Andrade" in ens and "without_LVZ_Andrade" in ens:
        w, wo = ens["with_LVZ_Andrade"]["percentiles_16_50_84"], ens["without_LVZ_Andrade"]["percentiles_16_50_84"]

        def rng(d, key, fmt):
            return f"{d[key][0]:{fmt}}-{d[key][2]:{fmt}}"
        out.append("Goossens et al. (2024) fitted the monthly and yearly tide with many interior models (their published "
                   "ensembles, 16th-84th percentiles). Andrade mantles without a soft layer give a yearly Q of "
                   f"{rng(wo, 'Yearly Q', '.0f')}, too low like the Andrade fits here; with a soft layer (top "
                   f"{rng(w, 'LVZ radius (km)', '.0f')} km from the centre, viscosity 10^{rng(w, 'Log10 of LVZ viscosity (Pa·s)', '.1f')} "
                   f"Pa s) the yearly Q is {rng(w, 'Yearly Q', '.0f')}. Their k3 ({rng(w, 'Monthly k3', '.4f')}) and h2 "
                   f"({rng(w, 'Monthly h2', '.4f')}) are layered-model values like these.")
    both = [s for s in sc if s["matches_tidal_set"] and all(s["lower_bounds_met"].values())]
    if not both:
        out.append("No fit matches the yearly tide and the 3- and 6-year lower bounds on Q together. That needs the lag to "
                   "peak between a month and a year, which these few free numbers do not reach (Walterova et al. 2023 "
                   "also vary the layer's thickness and rigidity and the Andrade time).")
    out.append(f"Creep raises h2 too: {span('h2', sc, '.4f')}, {sspan('h2', sc)} sigma from LOLA's {H2[0]}.")
    k3 = [s["k3"] for s in sc]
    gap = [-s["sigma"]["k3_park"] for s in sc]
    pm = max(abs(k - v) / e for k in k3 for v, e, _src in K3_PRIMARY_MISSION)
    out.append(f"k3 is {min(k3):.4f}-{max(k3):.4f} in every layered fit, near the {K3_SPHERICAL_PARK} Park et al. compute "
               f"for a layered Moon. GRAIL's newest k3, {K3_PARK[0]} +/- {K3_PARK[1]} (Park et al. 2025, with the "
               f"extended-mission data), is {min(gap):.0f}-{max(gap):.0f} sigma higher; they explain it by a 2-3% "
               "nearside-farside difference in mantle stiffness, which no layered model has. The older primary-mission "
               f"values ({', '.join(str(v) for v, _e, _s in K3_PRIMARY_MISSION)}) are within {pm:.1f} sigma of the layered fits.")
    for x in sens or []:
        out.append(f"With Park et al.'s monthly k2 {K2_PARK[0]} instead of {K2_MONTHLY[0]}: {x['label']} needs alpha "
                   f"{x['params']['alpha']:.3f}, mantle 10^{x['params']['log10_eta_mantle']:.2f} Pa s"
                   + (f", basal {10 ** x['params']['log10_eta_basal']:.1e} Pa s" if x["params"].get("log10_eta_basal") else "")
                   + f"; yearly k2 {x['k2_yearly']:.5f}, yearly Q {x['Q_yearly']:.0f}.")
    return out


# --- evidence ------------------------------------------------------------------------------

def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def goossens_archive(name, data_dir=DATA, fetch=False):
    """Path of one Goossens et al. (2024) MCMC archive, downloaded once when fetch is set."""
    meta = GOOSSENS_ARCHIVES[name]
    path = Path(data_dir) / moon_love.SEIS_DIR / GOOSSENS_DIR / f"{name}.zip"
    if path.is_file() and path.stat().st_size == meta["size"] and _sha256(path) == meta["sha256"]:
        return path
    if not fetch:
        return None
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.name + ".part")
    with urllib.request.urlopen(GOOSSENS_URL.format(name=name), timeout=120) as response, open(part, "wb") as out:
        while True:
            block = response.read(1 << 20)
            if not block:
                break
            out.write(block)
    if part.stat().st_size != meta["size"] or _sha256(part) != meta["sha256"]:
        raise IOError(f"{name}.zip does not match its expected size and SHA-256")
    os.replace(part, path)
    return path


def goossens_posterior(path, name):
    """16th, 50th and 84th percentiles of every column of a Goossens et al. (2024) model ensemble."""
    with zipfile.ZipFile(path) as z:
        notes = z.read(f"{name}.txt").decode("utf-8")
        heads = [line.split(".", 1)[1].strip() for line in notes.splitlines()
                 if line[:1].isdigit() and "." in line[:4]]
        rows = []
        with z.open(f"{name}.dat") as fh:
            for line in io.TextIOWrapper(fh, encoding="ascii"):
                parts = line.split()
                if len(parts) == len(heads):
                    rows.append([float(x) for x in parts])
    keep = rows[int(GOOSSENS_BURN_IN * len(rows)):]
    out = {"archive": f"{name}.zip", "sha256": GOOSSENS_ARCHIVES[name]["sha256"], "samples": len(rows),
           "used": len(keep), "percentiles_16_50_84": {}}
    for i, head in enumerate(heads):
        vals = sorted(r[i] for r in keep)
        out["percentiles_16_50_84"][head] = [vals[int(q * (len(vals) - 1))] for q in (0.16, 0.5, 0.84)]
    return out


def tidalpy_check(models, fit):
    """Complex Love numbers of a fitted model from TidalPy (independent code; numpy needed) and its
    Andrade and Maxwell laws against worldsim.creep."""
    try:
        import numpy as np
        import TidalPy
        from TidalPy.RadialSolver import radial_solver
        from TidalPy.Rheology import Andrade, Maxwell
    except ImportError:
        return None
    model = models[fit["model"]]
    p = fit["params"]
    chi = creep.frequency(creep.MONTH_DAYS)
    law_diff = 0.0
    eta_m, eta_b = 10.0 ** p["log10_eta_mantle"], 10.0 ** p["log10_eta_basal"]
    for mu in (2.0e10, 6.0e10, 7.5e10):
        a = Andrade(alpha=p["alpha"], zeta=p["zeta"]).calc_complex_modulus(mu, eta_m, chi)
        b = Maxwell().calc_complex_modulus(mu, eta_b, chi)
        law_diff = max(law_diff, abs(a / creep.andrade(eta_m, p["alpha"], p["zeta"], chi)(mu) - 1.0),
                       abs(b / creep.maxwell(eta_b, chi)(mu) - 1.0))
    body = crept(model, p, creep.MONTH_DAYS)
    layers = []
    for s in body.segments:
        same = (layers and layers[-1][-1].liquid == s.liquid and layers[-1][-1].creep is s.creep
                and layers[-1][-1].at(layers[-1][-1].r_out) == s.at(s.r_in))
        if same:
            layers[-1].append(s)
        else:
            layers.append([s])
    radii, rho, kk, mu, types, tops = [], [], [], [], [], []
    for layer in layers:
        for j, s in enumerate(layer):
            for i in range(0 if j == 0 else 1, 41):
                r = s.r_in + i / 40.0 * (s.r_out - s.r_in)
                d, k, m = s.at(r)
                radii.append(r); rho.append(d); kk.append(k); mu.append(m)
        types.append("liquid" if layer[0].liquid else "solid")
        tops.append(layer[-1].r_out)
    out = radial_solver(np.array(radii), np.array(rho), np.array(kk, dtype=np.complex128),
                        np.array(mu, dtype=np.complex128), chi, float(np.mean(rho)), tuple(types),
                        tuple(True for _ in layers), tuple(False for _ in layers), np.array(tops), degree_l=2,
                        solve_for=("tidal",), integration_rtol=1e-10, integration_atol=1e-14,
                        eos_rtol=1e-10, eos_atol=1e-14)
    mine = love.love_numbers(body)
    theirs = {"k": complex(out.k), "h": complex(out.h)}
    return {"tidalpy": TidalPy.__version__, "model": _label(fit["model"], p),
            "k2": [theirs["k"].real, theirs["k"].imag], "h2": [theirs["h"].real, theirs["h"].imag],
            "worldsim_k2": [mine["k"].real, mine["k"].imag], "worldsim_h2": [mine["h"].real, mine["h"].imag],
            "max_rel_diff": max(abs(complex(mine[x]) / theirs[x] - 1.0) for x in ("k", "h")),
            "creep_law_max_rel_diff": law_diff,
            "note": "monthly forcing; complex shear modulus from the same laws, sampled 40 times per segment; "
                    "static solid and liquid layers in both codes"}


def build_evidence(data_dir=DATA, fetch=False):
    old = load_evidence() if EVIDENCE.is_file() else {}
    rows = moon_love.read_table(moon_love.fetch_table(data_dir))
    models = base_models(rows)
    fits = fit_all(models)
    ev = {"task": "T15d", "made": datetime.date.today().isoformat(), "fits": fits,
          "scenarios": scenarios(models, fits), "park_k2_sensitivity": park_k2_sensitivity(models)}
    chk = next((f for f in fits if f["params"]["kind"] == "basal"), None)
    tp = tidalpy_check(models, chk) if chk else None
    if tp:
        ev["tidalpy_check"] = tp
    post = {}
    for name in GOOSSENS_ARCHIVES:
        path = goossens_archive(name, data_dir, fetch)
        if path:
            post[name] = goossens_posterior(path, name)
        elif old.get("goossens_2024_ensembles", {}).get(name):
            post[name] = old["goossens_2024_ensembles"][name]          # kept from the last run with --fetch
    if post:
        ev["goossens_2024_ensembles"] = post
    EVIDENCE.parent.mkdir(exist_ok=True)
    EVIDENCE.write_text(json.dumps(ev, indent=1) + "\n", encoding="utf-8", newline="\r\n")
    return ev


def load_evidence(path=EVIDENCE):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


# --- report --------------------------------------------------------------------------------

def checks(live, ev):
    out = []

    def add(name, value, expected, ok, note=""):
        out.append({"check": name, "value": value, "expected": expected, "ok": bool(ok), "note": note})

    tp = ev.get("tidalpy_check")
    if tp:
        add(f"Creep laws vs TidalPy {tp['tidalpy']}'s Andrade and Maxwell code", f"{tp['creep_law_max_rel_diff']:.0e} relative",
            "below 1e-12", tp["creep_law_max_rel_diff"] < 1e-12, "run once when the evidence was made")
        add(f"Complex k2 and h2 vs TidalPy {tp['tidalpy']} ({tp['model']}, monthly)",
            f"k2 {tp['worldsim_k2'][0]:.6f}{tp['worldsim_k2'][1]:+.6f}i vs {tp['k2'][0]:.6f}{tp['k2'][1]:+.6f}i; "
            f"largest difference {tp['max_rel_diff']:.0e}", "below 1e-6", tp["max_rel_diff"] < 1e-6,
            "TidalPy is not needed to run WorldSim")
    sc = (live or ev)["scenarios"]
    dk = max(abs(s["k2_monthly"] / K2_MONTHLY[0] - 1.0) for s in sc)
    dq = max(abs(s["Q_monthly"] / Q_MONTHLY[0] - 1.0) for s in sc)
    add("Every fit gives the monthly k2 and Q it was fitted to", f"k2 within {dk:.0e}, Q within {dq:.0e}",
        "below 1e-5", dk < 1e-5 and dq < 1e-5, f"k2 {K2_MONTHLY[0]} and Q {Q_MONTHLY[0]} (GRAIL and LRO tracking)")
    good = [s["label"] for s in sc if s["matches_tidal_set"]]
    add("At least one fit also matches the yearly tide and h2, which it was not fitted to",
        f"{len(good)} of {len(sc)}", "at least 1", good,
        f"yearly k2 {K2_YEARLY[0]} and Q {Q_YEARLY[0]} (tracking), yearly k2/Q {LLR_K2_OVER_Q_YEARLY[0]} (laser ranging) "
        f"and h2 {H2[0]} (LOLA), each within 2 sigma. Matching: " + ("; ".join(good) if good else "none"))
    k3s = [s["k3"] for s in sc]
    worst = max(abs(k / K3_SPHERICAL_PARK - 1.0) for k in k3s)
    add("k3 of the fitted layered models vs the layered-model k3 of Park et al. (2025)",
        f"{min(k3s):.5f} to {max(k3s):.5f}", f"within 15% of {K3_SPHERICAL_PARK}", worst <= 0.15,
        f"GRAIL's newest k3 is {K3_PARK[0]} +/- {K3_PARK[1]}: Park et al. explain it by a 2-3% nearside-farside "
        "difference in mantle stiffness, which a layered model cannot have")
    low = [s for s in sc if s["params"]["kind"] == "basal" and s["params"]["branch"] == "below the lag peak"]
    if low:
        etas = [10.0 ** s["params"]["log10_eta_basal"] for s in low]
        lo, hi = PARK_LVZ["viscosity_pa_s"]
        add("Partial-melt layer viscosity (fits below the lag peak) vs Park et al. (2025)",
            f"{min(etas):.1e} to {max(etas):.1e} Pa s", f"{lo:.0e}-{hi:.0e} Pa s", lo <= min(etas) and max(etas) <= hi,
            "Park et al. infer it from k2 alone for a layer 1257-1407 km deep, the same depths as this layer")
        ens = (ev.get("goossens_2024_ensembles") or {}).get("with_LVZ_Andrade")
        if ens:
            lo, _mid, hi = ens["percentiles_16_50_84"]["Log10 of LVZ viscosity (Pa·s)"]
            xs = [s["params"]["log10_eta_basal"] for s in low]
            add("Partial-melt layer viscosity vs the published models of Goossens et al. (2024)",
                f"10^{min(xs):.2f} to 10^{max(xs):.2f} Pa s", f"10^{lo:.1f}-10^{hi:.1f} Pa s (16th-84th percentile)",
                lo <= min(xs) and max(xs) <= hi, "their Andrade mantles with a soft basal layer, fitted to the same "
                "monthly and yearly tide; layer thickness and rigidity free there")
    if live:
        ref = {s["label"]: s for s in ev["scenarios"]}
        d = max(max(abs(s[x] - ref[s["label"]][x]) for x in ("k2_monthly", "k3", "h2", "k2_yearly", "k2_over_Q_yearly"))
                for s in live["scenarios"])
        add("This run reproduces the stored evidence", f"{d:.1e}", "same to rounding", d < 1e-6)
    return out


def report(data_dir=DATA, live=True):
    ev = load_evidence()
    run = None
    if live and moon_love.have_table(data_dir):
        models = base_models(moon_love.read_table(moon_love.table_path(data_dir)))
        run = {"scenarios": scenarios(models, ev["fits"])}
    main = run or ev
    return {
        "task": "T15d",
        "computed": "live from data/nasa/seis/vpremoon.dat at the stored fitted values" if run
                    else f"stored evidence ({ev['made']})",
        "measured": {
            "k2_monthly": list(K2_MONTHLY), "Q_monthly": list(Q_MONTHLY), "k2_yearly": list(K2_YEARLY),
            "Q_yearly": list(Q_YEARLY), "tracking_source": "S-GOOSSENS-2024 (GRAIL and LRO)",
            "llr_Q_monthly": list(LLR_Q_MONTHLY), "llr_Q_yearly": list(LLR_Q_YEARLY),
            "llr_k2_over_Q_yearly": list(LLR_K2_OVER_Q_YEARLY), "Q_lower_bounds_years": [list(b) for b in Q_LOWER_BOUNDS],
            "llr_source": "S-WILLIAMS-BOGGS-2015 (values as tabulated by S-GOOSSENS-2024 and S-WALTEROVA-2023)",
            "k2_park_2025": list(K2_PARK),
            "h2": list(H2), "h2_source": "S-THOR-2021", "k3_park_2025": list(K3_PARK),
            "k3_layered_model_park_2025": K3_SPHERICAL_PARK,
            "k3_primary_mission": [list(x) for x in K3_PRIMARY_MISSION]},
        "creep_laws": {"andrade": "J = J_U [1 + (i chi zeta tau_M)^-alpha Gamma(1+alpha) - i/(chi tau_M)], tau_M = eta/mu_U",
                       "maxwell": "J = J_U - i/(eta chi)", "zeta": ZETA, "source": "S-WALTEROVA-2023 Eqs. 7, 11"},
        "periods_days": {label: round(days, 4) for label, days in PERIODS},
        "scenarios": main["scenarios"],
        "park_k2_sensitivity": ev.get("park_k2_sensitivity"),
        "park_low_velocity_zone": PARK_LVZ,
        "findings": findings(main["scenarios"], ev.get("park_k2_sensitivity"), ev.get("goossens_2024_ensembles")),
        "goossens_2024_ensembles": ev.get("goossens_2024_ensembles"),
        "tidalpy_check": ev.get("tidalpy_check"),
        "checks": checks(run, ev),
        "evidence": {"file": "evidence/moon_creep.json", "made": ev["made"]},
        "limits": [
            "Layered (1D) models only. GRAIL's newest k3 needs a nearside-farside difference in the mantle (Park et al. "
            "2025); that is task T15f.",
            "One creep law per region with uniform viscosity; real viscosity changes with temperature and depth.",
            "zeta is fixed at 1 and alpha at 0.2 or 0.3 in the basal fits; Walterova et al. (2023) sample both widely "
            "and also fit a grain-boundary (Sundberg-Cooper) mantle that needs no melt.",
            "The laser-ranging Q values (Williams and Boggs 2015) are read through Goossens et al. 2024 and Walterova et "
            "al. 2023, not from the paper; another laser-ranging analysis found Q = 45 at both periods.",
            "Liquid core layers are static liquids; the core's own friction is not included.",
        ],
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--data", default=str(DATA))
    ap.add_argument("--evidence", action="store_true", help="refit and rebuild evidence/moon_creep.json")
    ap.add_argument("--fetch", action="store_true", help="with --evidence: download Goossens et al.'s model ensembles (94 MB)")
    ap.add_argument("--out", default=str(ROOT / "outputs" / "moon_creep.json"))
    a = ap.parse_args(argv)
    if a.evidence:
        build_evidence(a.data, fetch=a.fetch)
        print("evidence written")
    out = report(a.data)
    Path(a.out).parent.mkdir(exist_ok=True)
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8", newline="\r\n")
    for s in out["scenarios"]:
        p = s["params"]
        basal = f", basal 1e{p['log10_eta_basal']:.2f} Pa s" if p.get("log10_eta_basal") is not None else ""
        print(f"{s['label']}: alpha {p['alpha']:.3f}, mantle 1e{p['log10_eta_mantle']:.2f} Pa s{basal}; "
              f"yearly k2 {s['k2_yearly']:.5f}, Q {s['Q_yearly']:.1f}, h2 {s['h2']:.4f}, k3 {s['k3']:.5f}")
    for ch in out["checks"]:
        print(f"[{'ok' if ch['ok'] else 'CHECK'}] {ch['check']}: {ch['value']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
