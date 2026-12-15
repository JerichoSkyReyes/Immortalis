"""A soft layer above the core with free size, stiffness and viscosity (task T15g, standard library only).

T15d fitted creep to the monthly tide (k2 and Q) with weber2011's partial-melt layer held at
330-480 km from the centre and at seismic stiffness. Those fits miss one more measurement: lunar
laser ranging finds that the lag stays small at long periods, Q at least 74 at 3 years and at least
58 at 6 years (Williams and Boggs 2015). Walterova et al. (2023) report that among their models
only those whose lag peaks between a month and a year meet these bounds.

Here the soft layer is freed as in Walterova et al. (2023) and Goossens et al. (2024): it runs from
the top of the liquid core up to a free top radius, with its own unrelaxed rigidity, and creeps as a
Maxwell body. The mantle above creeps by the Andrade law. For every layer top, layer rigidity and
Andrade alpha on a grid, the layer and mantle viscosities are fitted to the monthly k2 and Q (both
sides of the layer's lag peak); each fit is then tested against what was not fitted: the yearly k2
and Q, the laser-ranging yearly k2/Q, h2 and the 3- and 6-year bounds.

The Andrade time (zeta times the Maxwell time) is the remaining free number. Between a fortnight and
six years the mantle's Maxwell term is negligible for the fitted viscosities, so only the product
zeta * eta acts: refitting with zeta = 0.01 or 100 moves the fitted viscosity by -/+2 decades and
leaves every prediction unchanged (shown in the evidence).

    python -m worldsim.moon_soft_layer              results at the stored fits, one per interior recomputed
                                                    (about 10 s)
    python -m worldsim.moon_soft_layer --evidence   rescan and refit (about 1 CPU hour; --jobs N
                                                    runs N processes, all cores by default)
"""

import argparse
import concurrent.futures
import datetime
import json
import math
import os
import sys
from pathlib import Path

from . import creep
from . import love
from . import moon_creep as mc
from . import moon_love

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "evidence" / "moon_soft_layer.json"

SCAN_H_MAX = 10000.0        # radial step (m) of the scan; 1 km steps differ by about 3e-8 in k2
MANTLE_MU_REF = 7.0e10      # unrelaxed mantle rigidity for the mantle's own Q (VPREMOON: 62-74 GPa)
# The scan: a coarse grid over the whole range on weber2011, then fine grids where fits pass (found with
# the coarse grid and trial scans). Rigidity None keeps the seismic (VPREMOON) value in the layer.
COARSE = {"tops_km": [450.0, 500.0, 550.0, 600.0, 650.0], "mus_gpa": [15.0, 25.0, 35.0, 50.0, None],
          "alphas": [0.10, 0.15, 0.20, 0.25, 0.30]}
FINE_330 = {"tops_km": [512.5, 525.0, 537.5, 550.0, 562.5, 575.0], "mus_gpa": [20.0, 22.0, 24.0, 26.0, 28.0, 30.0],
            "alphas": [0.12, 0.14, 0.16, 0.18, 0.20]}          # weber2011: core top 330 km
FINE_380 = {"tops_km": [487.5, 500.0, 512.5, 525.0, 537.5, 550.0, 562.5, 575.0], "mus_gpa": [28.0, 32.0, 36.0, 40.0, 44.0],
            "alphas": [0.12, 0.16, 0.20]}                       # VPREMOON and garcia2011: core top 380 km
STAGES = (("coarse", "weber2011", COARSE), ("fine", "weber2011", FINE_330), ("fine", "VPREMOON", FINE_380),
          ("fine", "garcia2011", FINE_380))
LAYER_GRID = [12.0 + 0.25 * i for i in range(33)]         # log10 layer viscosity searched, 12 ... 20
PEAK_PERIODS = [5.0 * 10.0 ** (i / 12.0) for i in range(41)]   # 5 days ... about 21 years
ZETAS = (0.01, 100.0)
# Published comparisons
WALTEROVA_LAYER_ETA = (15.0, 17.0)       # S-WALTEROVA-2023: "a basal layer's viscosity of the order 1e16 Pa s" (factor 10)
GOOSSENS_KEYS = {"top_km": "LVZ radius (km)", "mu_gpa": "LVZ rigidity (GPa)",
                 "log10_eta_layer": "Log10 of LVZ viscosity (Pa·s)"}
COLUMNS = ["stage", "model", "top_km", "mu_gpa", "alpha", "branch", "log10_eta_layer", "log10_eta_mantle",
           "mantle_Q_month", "lag_peak_days", "k2_monthly", "Q_monthly", "Q_fortnight", "Q_half_year", "k2_yearly",
           "Q_yearly", "k2_over_Q_yearly", "Q_3_years", "Q_6_years", "h2", "k3", "matches_tidal_set",
           "meets_bounds"]


# --- the layer -------------------------------------------------------------------------------

def soften(model, top_m, mu_pa=None):
    """The model with a soft layer from the top of the liquid core up to top_m. Its unrelaxed
    rigidity is mu_pa (None keeps the seismic value); density and bulk modulus are unchanged, so the
    mass and moment of inertia stay those of the model."""
    body = model["body"]
    core_top = max(s.r_out for s in body.segments if s.liquid)
    if not core_top < top_m < model["moho_m"]:
        raise ValueError("the layer top must lie between the core and the crust")
    segs = []
    for s in body.segments:
        cuts = sorted({s.r_in, s.r_out} | {r for r in (core_top, top_m) if s.r_in < r < s.r_out})
        for r1, r2 in zip(cuts, cuts[1:]):
            (d1, k1, m1), (d2, k2, m2) = s.at(r1), s.at(r2)
            if mu_pa is not None and not s.liquid and core_top <= 0.5 * (r1 + r2) <= top_m:
                m1 = m2 = mu_pa
            segs.append(love.Segment(r1, r2, d1, d2, k1, k2, m1, m2))
    return {"body": love.Body(segs), "moho_m": model["moho_m"], "basal_m": (core_top, top_m)}


def mantle_q(params, period_days=creep.MONTH_DAYS, mu_u=MANTLE_MU_REF):
    """The mantle rock's own Q (not the Moon's) at one period: Re mu / Im mu of its Andrade law."""
    law = creep.andrade(10.0 ** params["log10_eta_mantle"], params["alpha"], params.get("zeta", mc.ZETA),
                        creep.frequency(period_days))
    m = law(mu_u)
    return m.real / m.imag


def lag_peak(model, params, h_max=love.H_MAX):
    """Period (days) where the tidal friction -Im k2 peaks between 5 days and 21 years (None when it
    only grows with period, as for creep in the mantle alone)."""
    vals = [-mc.response(model, params, d, h_max=h_max)[0].imag for d in PEAK_PERIODS]
    best = None
    for i in range(1, len(vals) - 1):
        if vals[i] >= vals[i - 1] and vals[i] > vals[i + 1] and (best is None or vals[i] > vals[best]):
            best = i
    if best is None:
        return None
    a, b, c = vals[best - 1], vals[best], vals[best + 1]
    shift = 0.5 * (a - c) / (a - 2.0 * b + c)                      # parabola in log(period)
    return PEAK_PERIODS[best] * 10.0 ** (shift / 12.0)


def summarise(model, params, h_max=love.H_MAX):
    """Predictions of one fit, flattened for the scan table."""
    pr = mc.predict(model, params, h_max=h_max)
    by = {r["period"]: r for r in pr["spectrum"]}
    peak = lag_peak(model, params, h_max)
    return {"log10_eta_layer": params["log10_eta_basal"], "log10_eta_mantle": params["log10_eta_mantle"],
            "mantle_Q_month": round(mantle_q(params), 1), "lag_peak_days": None if peak is None else round(peak, 1),
            "k2_monthly": pr["k2_monthly"], "Q_monthly": pr["Q_monthly"], "Q_fortnight": by["fortnight"]["Q"],
            "Q_half_year": by["half year"]["Q"], "k2_yearly": pr["k2_yearly"], "Q_yearly": pr["Q_yearly"],
            "k2_over_Q_yearly": pr["k2_over_Q_yearly"], "Q_3_years": pr["Q_3_years"], "Q_6_years": pr["Q_6_years"],
            "h2": pr["h2"], "k3": pr["k3"], "sigma": pr["sigma"], "matches_tidal_set": pr["matches_tidal_set"],
            "meets_bounds": all(pr["lower_bounds_met"].values())}


def passes(row):
    return bool(row["matches_tidal_set"] and row["meets_bounds"])


# --- scanning ---------------------------------------------------------------------------------

_MODELS = {}


def _models(data_dir):
    if data_dir not in _MODELS:
        rows = moon_love.read_table(moon_love.table_path(data_dir))
        _MODELS[data_dir] = mc.base_models(rows)
    return _MODELS[data_dir]


def fit_case(data_dir, name, top_km, mu_gpa, alpha, zeta=mc.ZETA, h_max=SCAN_H_MAX, grid_x=None):
    """All fits (both sides of the lag peak) of one layer top, rigidity and alpha, with predictions."""
    soft = soften(_models(data_dir)[name], top_km * 1e3, None if mu_gpa is None else mu_gpa * 1e9)
    out = []
    for p in mc.fit_basal(soft, alpha, zeta=zeta, grid_x=grid_x or LAYER_GRID, h_max=h_max):
        p = mc._rounded_params(p)
        row = {"model": name, "top_km": top_km, "mu_gpa": mu_gpa, "alpha": alpha, "zeta": zeta,
               "branch": p["branch"], "params": p}
        row.update(summarise(soft, p, h_max))
        out.append(row)
    return out


def _run(job):
    return job, fit_case(*job)


def _pool_map(jobs, n_jobs):
    if n_jobs <= 1:
        return [_run(j) for j in jobs]
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_jobs) as ex:
        return list(ex.map(_run, jobs, chunksize=1))


def _grid(stage, name, spec):
    return [(stage, name, t, m, a) for t in spec["tops_km"] for m in spec["mus_gpa"] for a in spec["alphas"]]


def _table(rows):
    return [[r.get(c) for c in COLUMNS] for r in rows]


def _rows(table):
    return [dict(zip(COLUMNS, t)) for t in table]


def build_evidence(data_dir=mc.DATA, n_jobs=None):
    data_dir = str(data_dir)
    n_jobs = n_jobs or os.cpu_count() or 1
    cases = [c for stage, name, spec in STAGES for c in _grid(stage, name, spec)]
    done = _pool_map([(data_dir, name, t, m, a) for _s, name, t, m, a in cases], n_jobs)
    scan, empty = [], []
    for (stage, name, t, m, a), (_job, fits) in zip(cases, done):
        for f in fits:
            scan.append(dict(f, stage=stage))
        if not fits:
            empty.append([stage, name, t, m, a])
    passing = [r for r in scan if passes(r)]

    def near(x):
        return [x - 0.1 + 0.05 * i for i in range(5)]
    # each passing fit again with 1 km steps (these are the stored fits), searched next to its scan value; the
    # other side of the lag peak can lie only 0.25 in log10 viscosity away, so the search stays within 0.1
    fine_jobs = [(data_dir, r["model"], r["top_km"], r["mu_gpa"], r["alpha"], mc.ZETA, love.H_MAX,
                  near(r["log10_eta_layer"])) for r in passing]
    # the Andrade time: refit the best weber2011 fit with other zeta (mantle viscosity kept inside the search range)
    pw = [r for r in passing if r["model"] == "weber2011"]
    room = [r for r in pw if r["log10_eta_mantle"] - math.log10(min(ZETAS)) < mc.ETA_BOUNDS[1] - 0.5] or pw
    best = min(room, key=lambda r: sum(r["sigma"][x] ** 2 for x in ("k2_yearly", "Q_yearly", "llr_k2_over_Q_yearly", "h2")))
    zeta_jobs = [(data_dir, "weber2011", best["top_km"], best["mu_gpa"], best["alpha"], z, love.H_MAX,
                  near(best["log10_eta_layer"])) for z in (mc.ZETA,) + ZETAS]
    res = _pool_map(fine_jobs + zeta_jobs, n_jobs)
    fits, fit_rows = [], []
    for scan_row, (_job, rows) in zip(passing, res[:len(fine_jobs)]):
        if not rows:
            continue
        r = min(rows, key=lambda f: abs(f["log10_eta_layer"] - scan_row["log10_eta_layer"]))
        r["branch"] = r["params"]["branch"] = scan_row["branch"]           # the narrow search sees one side only
        fit_rows.append(r)
        fits.append({k: r[k] for k in ("model", "top_km", "mu_gpa", "alpha", "params")})
    zeta_rows = [rows[0] for _job, rows in res[len(fine_jobs):] if rows]
    ev = {"task": "T15g", "made": datetime.date.today().isoformat(), "scan_step_m": SCAN_H_MAX,
          "grids": {f"{stage} {name}": spec for stage, name, spec in STAGES}, "layer_log10_eta": LAYER_GRID,
          "columns": COLUMNS, "scan": _table(scan), "no_fit": empty, "fits": fits, "fit_rows": _table(fit_rows),
          "zeta_check": _table(zeta_rows), "zeta_check_params": [r["params"] for r in zeta_rows]}
    EVIDENCE.parent.mkdir(exist_ok=True)
    EVIDENCE.write_text(json.dumps(ev, indent=1) + "\n", encoding="utf-8", newline="\r\n")
    return ev


def load_evidence(path=None):
    with open(path or EVIDENCE, encoding="utf-8") as fh:
        return json.load(fh)


# --- results ----------------------------------------------------------------------------------

def stored_fits(data_dir, ev, fits=None):
    """Predictions at the stored (1 km step) fits (all, or the given ones), recomputed from the VPREMOON table."""
    models = _models(str(data_dir))
    out = []
    for f in ev["fits"] if fits is None else fits:
        soft = soften(models[f["model"]], f["top_km"] * 1e3, None if f["mu_gpa"] is None else f["mu_gpa"] * 1e9)
        row = {k: f[k] for k in ("model", "top_km", "mu_gpa", "alpha")}
        row["branch"] = f["params"]["branch"]
        row.update(summarise(soft, f["params"]))
        out.append(row)
    return out


def _span(rows, key, fmt):
    vals = [r[key] for r in rows if r[key] is not None]
    if not vals:
        return "none"
    lo, hi = f"{min(vals):{fmt}}", f"{max(vals):{fmt}}"
    return lo if lo == hi else f"{lo}-{hi}"


def _rel(d):
    return "identical at the stored precision" if d == 0 else f"{d:.0e} relative"


MODEL_ORDER = ("weber2011", "VPREMOON", "garcia2011")


def per_model(scan, fits):
    """Counts and passing ranges for each interior model."""
    out = []
    for name in MODEL_ORDER:
        rows = [r for r in scan if r["model"] == name]
        if not rows:
            continue
        ok = [r for r in fits if r["model"] == name]
        out.append({"model": name, "fits": len(rows), "match_yearly_tide_and_h2": sum(bool(r["matches_tidal_set"]) for r in rows),
                    "meet_bounds": sum(bool(r["meets_bounds"]) for r in rows), "both": sum(passes(r) for r in rows),
                    "top_km": _span(ok, "top_km", ".1f"), "mu_gpa": _span(ok, "mu_gpa", ".0f"),
                    "log10_eta_layer": _span(ok, "log10_eta_layer", ".2f"), "alpha": _span(ok, "alpha", ".2f"),
                    "mantle_Q_month": _span(ok, "mantle_Q_month", ".0f"), "lag_peak_days": _span(ok, "lag_peak_days", ".0f")})
    return out


def grid_edges(fits):
    """Where the passing fits of each model touch the edge of that model's fine grid."""
    names = {"tops_km": ("top_km", "layer top", "km", ".1f"), "mus_gpa": ("mu_gpa", "rigidity", "GPa", ".0f"),
             "alphas": ("alpha", "alpha", "", ".2f")}
    out = []
    for stage, name, spec in STAGES:
        ok = [r for r in fits if r["model"] == name]
        if stage != "fine" or not ok:
            continue
        hits = []
        for key, (col, label, unit, fmt) in names.items():
            vals = [r[col] for r in ok]
            for edge in sorted({min(spec[key]), max(spec[key])}):
                if edge in vals:
                    hits.append(f"{label} {edge:{fmt}}{' ' + unit if unit else ''}")
        if hits:
            out.append(f"{name}: {', '.join(hits)}")
    return out


def findings(scan, fits, zeta_rows, ens=None):
    out = []
    pm = per_model(scan, fits)
    co = [r for r in scan if r["stage"] == "coarse"]
    if co:
        out.append(f"Coarse scan on weber2011 (layer top 450-650 km, rigidity 15-50 GPa or seismic, alpha 0.10-0.30): "
                   f"{len(co)} fits to the monthly k2 and Q; {sum(bool(r['matches_tidal_set']) for r in co)} match the "
                   f"yearly tide and h2, {sum(bool(r['meets_bounds']) for r in co)} keep Q at or above "
                   f"{mc.Q_LOWER_BOUNDS[0][1]:.0f} at 3 years and {mc.Q_LOWER_BOUNDS[1][1]:.0f} at 6 years, "
                   f"{sum(passes(r) for r in co)} do both.")
    for m in pm:
        if m["both"]:
            out.append(f"{m['model']}: {m['both']} of {m['fits']} fits do both. Layer top {m['top_km']} km from the centre, "
                       f"rigidity {m['mu_gpa']} GPa, viscosity 10^{m['log10_eta_layer']} Pa s; the lag peaks at "
                       f"{m['lag_peak_days']} days; mantle alpha {m['alpha']} with its own monthly Q {m['mantle_Q_month']}.")
        else:
            out.append(f"{m['model']}: none of {m['fits']} fits does both.")
    if fits:
        out.append("So the long-period bounds can be met, but only in a narrow family: a soft layer from the core to about "
                   f"{_span(fits, 'top_km', '.0f')} km with a viscosity near 10^{_span(fits, 'log10_eta_layer', '.1f')} Pa s, "
                   f"whose lag peaks {_span(fits, 'lag_peak_days', '.0f')} days, between the month and the year (as "
                   "Walterova et al. 2023 found), under a mantle that creeps little. Its rigidity depends on the interior "
                   "model (how stiff the rest of the Moon is).")
        out.append(f"The mantle's own Q at a month is {_span(fits, 'mantle_Q_month', '.0f')} in the passing fits, so most "
                   "of the monthly lag comes from the layer. With more mantle creep the lag keeps growing with period and Q "
                   "falls below the 3- and 6-year bounds, as in every T15d fit.")
        out.append(f"Their predictions: yearly k2 {_span(fits, 'k2_yearly', '.5f')} (measured {mc.K2_YEARLY[0]} +/- "
                   f"{mc.K2_YEARLY[1]}), yearly Q {_span(fits, 'Q_yearly', '.0f')} ({mc.Q_YEARLY[0]:.0f} +/- "
                   f"{mc.Q_YEARLY[1]:.0f} tracking), Q {_span(fits, 'Q_3_years', '.0f')} at 3 years and "
                   f"{_span(fits, 'Q_6_years', '.0f')} at 6 years, h2 {_span(fits, 'h2', '.4f')} ({mc.H2[0]} +/- {mc.H2[1]}).")
        edges = grid_edges(fits)
        if edges:
            out.append(f"Passing fits reach the edge of the fine grids ({'; '.join(edges)}), so the family may extend "
                       "beyond the ranges above there. With a smaller alpha or a softer layer many cases have no fit at all "
                       f"(the mantle would have to be stiffer than a viscosity of 10^{mc.ETA_BOUNDS[1]:.0f} Pa s allows).")
        llr = [mc._sigma(r["Q_yearly"], mc.LLR_Q_YEARLY) for r in fits]
        out.append(f"The laser-ranging yearly Q ({mc.LLR_Q_YEARLY[0]:.0f} +/- {mc.LLR_Q_YEARLY[1]:.0f}) is the hardest to "
                   f"meet together with the bounds: the passing fits sit {min(llr):+.1f} to {max(llr):+.1f} sigma from it, "
                   "while the tracking value of Goossens et al. (2024) and the laser-ranging yearly k2/Q are met.")
    if len(zeta_rows) == 3:
        z1, za, zb = zeta_rows
        d = max(abs(r[x] / z1[x] - 1.0) for r in (za, zb) for x in ("k2_yearly", "Q_yearly", "Q_3_years", "Q_6_years", "h2"))
        out.append(f"Andrade time: refitting with zeta {ZETAS[0]:g} and {ZETAS[1]:g} instead of 1 moves the mantle viscosity "
                   f"from 10^{z1['log10_eta_mantle']:.2f} to 10^{za['log10_eta_mantle']:.2f} and 10^{zb['log10_eta_mantle']:.2f} "
                   f"Pa s; the predictions are {_rel(d)}. Only zeta times the viscosity is measured, so the very high "
                   "viscosities stand for a long Andrade time (little transient creep), not for a stiff mantle in flow.")
    if ens:
        w = ens["percentiles_16_50_84"]
        out.append(f"Goossens et al. (2024)'s soft-layer models (16th-84th percentile): top {w[GOOSSENS_KEYS['top_km']][0]:.0f}-"
                   f"{w[GOOSSENS_KEYS['top_km']][2]:.0f} km, rigidity {w[GOOSSENS_KEYS['mu_gpa']][0]:.0f}-"
                   f"{w[GOOSSENS_KEYS['mu_gpa']][2]:.0f} GPa, viscosity 10^{w[GOOSSENS_KEYS['log10_eta_layer']][0]:.1f}-"
                   f"10^{w[GOOSSENS_KEYS['log10_eta_layer']][2]:.1f} Pa s, yearly Q {w['Yearly Q'][0]:.0f}-{w['Yearly Q'][2]:.0f}; "
                   "they did not apply the 3- and 6-year bounds.")
    out.append("Williams and Boggs (2015) derived the 3- and 6-year bounds with their own creep model, so they are "
               "model-dependent; Walterova et al. (2023) chose not to use them to reject models. They are used here as "
               "a test, not as a fact about the Moon.")
    return out


def checks(live, ev, scan, fits, zeta_rows, ens=None):
    out = []

    def add(name, value, expected, ok, note=""):
        out.append({"check": name, "value": value, "expected": expected, "ok": bool(ok), "note": note})

    models = sorted({r["model"] for r in fits}, key=MODEL_ORDER.index)
    add("Fits with a free soft layer that match the yearly tide and h2 and keep the long-period lag small",
        f"{len(fits)} ({', '.join(models) or 'none'})", "at least 1", fits,
        f"yearly k2 and Q (tracking), yearly k2/Q (laser ranging) and h2 within 2 sigma; Q >= "
        f"{mc.Q_LOWER_BOUNDS[0][1]:.0f} at 3 years and >= {mc.Q_LOWER_BOUNDS[1][1]:.0f} at 6 years")
    if not fits:
        return out
    dk = max(abs(r["k2_monthly"] / mc.K2_MONTHLY[0] - 1.0) for r in fits)
    dq = max(abs(r["Q_monthly"] / mc.Q_MONTHLY[0] - 1.0) for r in fits)
    add("Every stored fit gives the monthly k2 and Q it was fitted to", f"k2 {_rel(dk)}, Q {_rel(dq)}",
        "below 1e-5", dk < 1e-5 and dq < 1e-5)
    peaks = [r["lag_peak_days"] or 0.0 for r in fits]
    add("The lag of every passing fit peaks between a month and a year", f"{min(peaks):.0f}-{max(peaks):.0f} days",
        f"{creep.MONTH_DAYS:.1f}-{creep.YEAR_DAYS:.1f} days", all(creep.MONTH_DAYS < p < creep.YEAR_DAYS for p in peaks),
        "Walterova et al. (2023): only such models meet the 3- and 6-year bounds")
    xs = [r["log10_eta_layer"] for r in fits]
    lo, hi = WALTEROVA_LAYER_ETA
    add("Layer viscosity of the passing fits vs Walterova et al. (2023)", f"10^{min(xs):.2f} to 10^{max(xs):.2f} Pa s",
        f"of the order 1e16 (10^{lo}-10^{hi})", lo <= min(xs) and max(xs) <= hi,
        "their models that meet the bounds have a basal-layer viscosity of the order 1e16 Pa s")
    if ens:
        w = ens["percentiles_16_50_84"]
        inside = all(w[GOOSSENS_KEYS[k]][0] <= r[k] <= w[GOOSSENS_KEYS[k]][2] for r in fits for k in GOOSSENS_KEYS)
        add("Layer top, rigidity and viscosity of the passing fits vs Goossens et al. (2024)",
            f"{_span(fits, 'top_km', '.0f')} km, {_span(fits, 'mu_gpa', '.0f')} GPa, 10^{_span(fits, 'log10_eta_layer', '.1f')} Pa s",
            "inside their 16th-84th percentiles", inside, "soft-layer (with_LVZ_Andrade) ensemble, summarised in "
            "evidence/moon_creep.json")
    ref = {(r["model"], r["top_km"], r["mu_gpa"], r["alpha"], r["branch"]): r for r in scan if passes(r)}
    diffs = []
    for r in fits:
        s = ref.get((r["model"], r["top_km"], r["mu_gpa"], r["alpha"], r["branch"]))
        if s:
            diffs.append(max(abs(r[x] / s[x] - 1.0) for x in ("Q_yearly", "Q_3_years", "Q_6_years", "k2_yearly")))
    if diffs:
        add("Scan (10 km steps) vs the stored fits (1 km steps)",
            f"{_rel(max(diffs))}; {len(diffs)} of {len(ref)} passing scan fits refitted", "below 1e-3, all refitted",
            max(diffs) < 1e-3 and len(diffs) == len(ref), "yearly k2 and Q, Q at 3 and 6 years")
    if len(zeta_rows) == 3:
        z1 = zeta_rows[0]
        d = max(abs(r[x] / z1[x] - 1.0) for r in zeta_rows[1:] for x in ("k2_yearly", "Q_yearly", "Q_3_years", "Q_6_years", "h2"))
        add(f"Andrade time: refitting with zeta {ZETAS[0]:g} and {ZETAS[1]:g} changes no prediction", _rel(d), "below 1e-3",
            d < 1e-3, "only zeta times the mantle viscosity acts between a fortnight and 6 years")
    if live:
        st = {(r["model"], r["top_km"], r["mu_gpa"], r["alpha"], r["branch"]): r for r in _rows_from_fits(ev)}
        pairs = [(r, st[(r["model"], r["top_km"], r["mu_gpa"], r["alpha"], r["branch"])]) for r in live]
        dk = max(abs(r[x] - s[x]) for r, s in pairs for x in ("k2_monthly", "k2_yearly", "k2_over_Q_yearly", "h2", "k3"))
        dq = max(abs(r[x] / s[x] - 1.0) for r, s in pairs for x in ("Q_monthly", "Q_yearly", "Q_3_years", "Q_6_years",
                                                                   "lag_peak_days"))
        add("This run reproduces the stored evidence",
            f"{len(pairs)} fits recomputed ({', '.join(r['model'] for r, _s in pairs)}): k2, h2, k3 {dk:.1e}; Q and lag peak "
            f"{_rel(dq)}", "same to rounding (1e-6 in k, 1e-4 relative in Q)", dk < 1e-6 and dq < 1e-4,
            "one fit per interior, the one closest to the yearly tide and h2")
    return out


def _rows_from_fits(ev):
    return _rows(ev.get("fit_rows") or [])


def _closeness(row):
    return sum(mc._sigma(row[x], m) ** 2 for x, m in (("k2_yearly", mc.K2_YEARLY), ("Q_yearly", mc.Q_YEARLY), ("h2", mc.H2)))


def live_picks(ev):
    """One stored fit per interior, the one closest to the yearly tide and h2: the fits a normal run
    recomputes (all 39 take several minutes on a slower computer)."""
    pairs = list(zip(_rows_from_fits(ev), ev["fits"]))
    picks = []
    for name in MODEL_ORDER:
        mine = [pr for pr in pairs if pr[0]["model"] == name]
        if mine:
            picks.append(min(mine, key=lambda pr: _closeness(pr[0]))[1])
    return picks


def report(data_dir=mc.DATA, live=True):
    ev = load_evidence()
    scan = _rows(ev["scan"])
    zeta_rows = _rows(ev["zeta_check"])
    run = None
    if live and moon_love.have_table(data_dir):
        run = stored_fits(data_dir, ev, live_picks(ev))
    fits = _rows_from_fits(ev)
    creep_ev = mc.load_evidence() if mc.EVIDENCE.is_file() else {}
    ens = (creep_ev.get("goossens_2024_ensembles") or {}).get("with_LVZ_Andrade")
    near = sorted((r for r in scan if not passes(r) and r["matches_tidal_set"]),
                  key=lambda r: -min(r["Q_3_years"] / mc.Q_LOWER_BOUNDS[0][1], r["Q_6_years"] / mc.Q_LOWER_BOUNDS[1][1]))[:5]
    return {
        "task": "T15g",
        "computed": (f"stored fits ({ev['made']}), one per interior recomputed live from data/nasa/seis/vpremoon.dat"
                     if run else f"stored evidence ({ev['made']})"),
        "measured": {"k2_monthly": list(mc.K2_MONTHLY), "Q_monthly": list(mc.Q_MONTHLY), "k2_yearly": list(mc.K2_YEARLY),
                     "Q_yearly": list(mc.Q_YEARLY), "llr_Q_yearly": list(mc.LLR_Q_YEARLY),
                     "llr_k2_over_Q_yearly": list(mc.LLR_K2_OVER_Q_YEARLY),
                     "Q_lower_bounds_years": [list(b) for b in mc.Q_LOWER_BOUNDS], "h2": list(mc.H2)},
        "setup": {"layer": "Maxwell, from the top of the liquid core (330 km in weber2011, 380 km in VPREMOON and "
                  "garcia2011) to the free top radius; rigidity free, density and bulk modulus unchanged",
                  "mantle": "Andrade, zeta 1 (see the zeta check)", "crust_and_core": "elastic",
                  "grids": ev["grids"], "layer_log10_eta": ev["layer_log10_eta"], "scan_step_m": ev["scan_step_m"]},
        "per_model": per_model(scan, fits),
        "fits": fits,
        "near_misses": near,
        "zeta_check": zeta_rows,
        "findings": findings(scan, fits, zeta_rows, ens),
        "checks": checks(run, ev, scan, fits, zeta_rows, ens),
        "evidence": {"file": "evidence/moon_soft_layer.json", "made": ev["made"]},
        "limits": [
            "The layer is uniform (one rigidity, one viscosity) and starts at the core; real partial melt would grade.",
            "Grids, not a full search: the passing region is mapped at 12.5 km in layer top, 2-4 GPa and 0.02-0.04 in alpha.",
            "The mantle keeps the density and seismic stiffness of each interior model; Goossens et al. (2024) also free them.",
            "The 3- and 6-year bounds come from one laser-ranging analysis and depend on its own creep model.",
            "Layered (1D) models: k3 stays near 0.0094; the measured 0.0163 needs lateral structure (T15f).",
        ],
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--data", default=str(mc.DATA))
    ap.add_argument("--evidence", action="store_true", help="rescan and refit, rebuild evidence/moon_soft_layer.json")
    ap.add_argument("--jobs", type=int, default=None, help="processes for --evidence (default: all cores)")
    ap.add_argument("--out", default=str(ROOT / "outputs" / "moon_soft_layer.json"))
    a = ap.parse_args(argv)
    if a.evidence:
        build_evidence(a.data, a.jobs)
        print("evidence written")
    out = report(a.data)
    Path(a.out).parent.mkdir(exist_ok=True)
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8", newline="\r\n")
    for line in out["findings"]:
        print("-", line)
    for ch in out["checks"]:
        print(f"[{'ok' if ch['ok'] else 'CHECK'}] {ch['check']}: {ch['value']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
