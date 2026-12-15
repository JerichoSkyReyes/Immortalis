"""The Moon's tidal stretch (Love numbers k2, h2) for the interior models (task T15c, standard library only).

GRAIL and lunar laser ranging measure how much Earth's tide deforms the Moon: k2 (the extra
gravity of the deformed Moon) and h2 (how far the surface rises). Mass and moment of inertia say
how the Moon's mass is arranged; k2 and h2 say how stiff it is inside. This module computes the
elastic k2 and h2 of each interior model with worldsim/love.py and compares them with the
measured values.

Stiffness comes from seismology. VPREMOON (Garcia et al. 2011, Table 6, seismic model) gives
P- and S-wave speeds through the crust and mantle; SPECFEM3D_GLOBE keeps it as DATA/moon/
vpremoon.dat with a solid inner core and a fluid outer core from Weber et al. (2011). The file is
fetched once into data/nasa/seis (SHA-256 checked) and is not copied into the repository. For an
interior model, each layer keeps its own density and takes the wave speeds VPREMOON has at the
same depth: mu = rho vs^2 and K = rho (vp^2 - 4/3 vs^2). Fluid core layers use VPREMOON's outer
core vp, solid inner cores its inner core speeds.

Elastic Love numbers belong to seismic frequencies (about 1 Hz). Over a month the mantle also
creeps a little (anelasticity), so the measured monthly k2 is larger than the elastic one by an
amount that depends on the mantle's rheology. A model whose elastic k2 already exceeds the
measured monthly k2 is too soft; one far below needs a large anelastic or soft-layer contribution.

    python -m worldsim.moon_love               results from the cached table (or the stored evidence)
    python -m worldsim.moon_love --evidence    also rebuild evidence/moon_love.json (TidalPy check
                                               when TidalPy is installed; WorldSim itself needs none)
"""

import argparse
import datetime
import hashlib
import json
import math
import os
import sys
import urllib.request
from pathlib import Path

from . import constants as _c
from . import love
from . import moon_interior

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "nasa"
SEIS_DIR = "seis"
EVIDENCE = ROOT / "evidence" / "moon_love.json"

SPECFEM_COMMIT = "b6fa4b6bea4369a9f6a933732aa15fa6c5e4df32"
VPREMOON = {
    "name": "vpremoon.dat",
    "url": f"https://raw.githubusercontent.com/SPECFEM/specfem3d_globe/{SPECFEM_COMMIT}/DATA/moon/vpremoon.dat",
    "size": 3525,
    "sha256": "19be1f48e948f0c2ca546ba145b24cbde442687b277486357e258663da8c6b34",
    "source": "S-GARCIA-2011 (Table 6, seismic model) with the core of S-WEBER-2011, as kept by SPECFEM3D_GLOBE",
}

# Measured values (DATA_SOURCES.md)
K2_MONTHLY = _c.MOON_K2_MONTHLY             # S-GOOSSENS-2024, reference radius 1738 km
K2_MONTHLY_SIGMA = _c.MOON_K2_MONTHLY_SIGMA
K2_REFERENCE_RADIUS_M = 1738.0e3
H2_MONTHLY, H2_MONTHLY_SIGMA = 0.0387, 0.0025   # S-THOR-2021 (LOLA altimetry)
K2_ELASTIC_WEBER = 0.0232                   # S-WEBER-2011: elastic k2 of their seismic model (S-WALTEROVA-2023)
# S-WALTEROVA-2023: best-fitting anelastic interior models have elastic k2 (1 Hz) of 0.0195-0.024
K2_ELASTIC_FITTED_RANGE = (0.0195, 0.024)
# Basal soft layer rigidities proposed to explain the tides (S-WALTEROVA-2023 Table 1): Briaud et al.
# 2023 25 GPa; Harada et al. 2014/2016, Williams and Boggs 2015 35 GPa.
BASAL_RIGIDITIES_PA = (25e9, 35e9)


# --- the VPREMOON table ---------------------------------------------------------------

def table_path(data_dir=DATA):
    return Path(data_dir) / SEIS_DIR / VPREMOON["name"]


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 16), b""):
            h.update(block)
    return h.hexdigest()


def have_table(data_dir=DATA):
    p = table_path(data_dir)
    return p.is_file() and p.stat().st_size == VPREMOON["size"] and _sha256(p) == VPREMOON["sha256"]


def fetch_table(data_dir=DATA):
    """Download the VPREMOON table into data/nasa/seis and check its SHA-256."""
    path = table_path(data_dir)
    if have_table(data_dir):
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    with urllib.request.urlopen(VPREMOON["url"], timeout=60) as response:
        body = response.read(VPREMOON["size"] + 1)
    got = hashlib.sha256(body).hexdigest()
    if len(body) != VPREMOON["size"] or got != VPREMOON["sha256"]:
        raise IOError(f"vpremoon.dat: SHA-256 {got} does not match the expected {VPREMOON['sha256']}")
    part = path.with_name(path.name + ".part")
    part.write_bytes(body)
    os.replace(part, path)
    return path


def read_table(path):
    """Rows (radius km, vp km/s, vs km/s, density kg/m^3) from the surface down, as in the file."""
    rows = []
    with open(path, encoding="ascii") as fh:
        for line in fh:
            line = line.split("#", 1)[0].strip()
            if not line:
                continue
            r, vp, vs, rho = (float(x) for x in line.split()[:4])
            rows.append((r, vp, vs, rho * 1000.0))
    if len(rows) < 4 or rows[0][0] <= rows[-1][0] or rows[-1][0] != 0.0:
        raise ValueError("unexpected VPREMOON table")
    return rows


def _moduli(rho, vp, vs):
    vp, vs = vp * 1e3, vs * 1e3
    return rho * (vp * vp - 4.0 / 3.0 * vs * vs), rho * vs * vs


def table_body(rows):
    """VPREMOON as it stands (its own densities): segments between successive table radii."""
    up = rows[::-1]                       # centre first
    segs = []
    for a, b in zip(up, up[1:]):
        if b[0] <= a[0]:
            continue                      # a repeated radius marks a discontinuity
        k1, m1 = _moduli(a[3], a[1], a[2])
        k2, m2 = _moduli(b[3], b[1], b[2])
        segs.append(love.Segment(a[0] * 1e3, b[0] * 1e3, a[3], b[3], k1, k2, m1, m2))
    return love.Body(segs)


def table_parts(rows):
    """VPREMOON split into its mantle-and-crust profile (by depth), outer core and inner core speeds."""
    surface = rows[0][0]
    core_top = max(r for r, vp, vs, rho in rows if vs == 0.0)
    mantle = [(surface - r, vp, vs) for r, vp, vs, rho in rows if r >= core_top and vs > 0.0]
    outer = next((vp, vs) for r, vp, vs, rho in rows if vs == 0.0)
    inner = next((vp, vs) for r, vp, vs, rho in rows[::-1] if vs > 0.0)
    return {"surface_km": surface, "core_top_km": core_top, "mantle": mantle, "outer_core": outer,
            "inner_core": inner}


def _speeds_at_depth(mantle, depth_km, side):
    """vp, vs at a depth in the VPREMOON crust and mantle; side -1 / +1 picks the shallow / deep
    value at a discontinuity. Below the deepest mantle row the deepest values are kept."""
    if depth_km >= mantle[-1][0]:
        return mantle[-1][1], mantle[-1][2]
    for (d1, p1, s1), (d2, p2, s2) in zip(mantle, mantle[1:]):
        if d1 <= depth_km <= d2 and d2 > d1:
            if depth_km == d1 and side > 0:
                continue
            t = (depth_km - d1) / (d2 - d1)
            return p1 + t * (p2 - p1), s1 + t * (s2 - s1)
    return mantle[-1][1], mantle[-1][2]


def model_body(shells, parts, soft=None):
    """An interior model's shells with VPREMOON wave speeds at the same depth.

    soft: optional (r_in_m, r_out_m, mu_pa): a basal layer whose shear modulus is replaced."""
    surface_m = shells[-1].r_out
    depths = sorted({d for d, _p, _s in parts["mantle"]})
    segs = []
    for s in shells:
        cuts = [s.r_in, s.r_out]
        if not s.fluid and s.zone != "moon_core":
            cuts += [surface_m - d * 1e3 for d in depths if s.r_in < surface_m - d * 1e3 < s.r_out]
        if soft:
            cuts += [r for r in soft[:2] if s.r_in < r < s.r_out]
        cuts = sorted(set(cuts))
        for r1, r2 in zip(cuts, cuts[1:]):
            ends = []
            for r, side in ((r1, 1), (r2, -1)):
                rho = s.density(r)
                if s.fluid:
                    vp, vs = parts["outer_core"]
                elif s.zone == "moon_core":
                    vp, vs = parts["inner_core"]
                else:
                    vp, vs = _speeds_at_depth(parts["mantle"], (surface_m - r) / 1e3, side)
                k, mu = _moduli(rho, vp, vs)
                if soft and soft[0] <= 0.5 * (r1 + r2) <= soft[1] and not s.fluid:
                    mu = soft[2]
                ends.append((rho, k, mu))
            (ra, ka, ma), (rb, kb, mb) = ends
            segs.append(love.Segment(r1, r2, ra, rb, ka, kb, ma, mb))
    return love.Body(segs)


def k2_at_reference(k2, radius_m, ref_m=K2_REFERENCE_RADIUS_M):
    """k2 given at the model's surface radius, restated for the 1738 km radius the measurements use."""
    return k2 * (radius_m / ref_m) ** 5


def _numbers(body, name, note):
    r = love.love_numbers(body)
    k_ref = k2_at_reference(r["k"], body.radius)
    return {"model": name, "note": note, "surface_radius_km": round(body.radius / 1e3, 3),
            "mass_misfit_pct": round(100.0 * (body.mass * _c.G / _c.GM_MOON_M3_S2 - 1.0), 3),
            "k2": round(r["k"], 6), "k2_at_1738km": round(k_ref, 6), "h2": round(r["h"], 5), "l2": round(r["l"], 5),
            "k2_vs_monthly_pct": round(100.0 * (k_ref / K2_MONTHLY - 1.0), 2),
            "h2_vs_measured_sigma": round((r["h"] - H2_MONTHLY) / H2_MONTHLY_SIGMA, 2)}


def scenarios(rows):
    """Elastic Love numbers for VPREMOON itself and for each WorldSim interior model."""
    parts = table_parts(rows)
    out = [_numbers(table_body(rows), "VPREMOON (its own densities)",
                    "Garcia et al. 2011 seismic model with Weber et al. 2011 core, as in SPECFEM3D_GLOBE")]
    models = moon_interior.load_models()
    for name, shells in models.items():
        out.append(_numbers(model_body(shells, parts), name, "WorldSim densities, VPREMOON wave speeds"))
        fitted, (top, bottom) = moon_interior.solve_linear_mantle(shells)
        row = _numbers(model_body(fitted, parts), name + " (mantle fitted to mass and inertia)",
                       "one straight-line mantle that matches the mass and GRAIL's moment of inertia")
        row["mantle_density_kg_m3"] = [round(top, 1), round(bottom, 1)]
        out.append(row)
    return out, models, parts


def sensitivities(models, parts):
    """How k2 responds to a soft basal layer and to slower mantle shear waves (weber2011 model)."""
    shells = models["weber2011"]
    base = love.love_numbers(model_body(shells, parts))
    radius = shells[-1].r_out
    out = {"model": "weber2011", "k2_at_1738km": round(k2_at_reference(base["k"], radius), 6), "basal_layer": [],
           "slower_mantle": []}
    pml = next(s for s in shells if s.name == "partial_melt")
    for mu in BASAL_RIGIDITIES_PA:
        r = love.love_numbers(model_body(shells, parts, soft=(pml.r_in, pml.r_out, mu)))
        out["basal_layer"].append({"r_in_km": pml.r_in / 1e3, "r_out_km": pml.r_out / 1e3, "shear_modulus_gpa": mu / 1e9,
                                   "k2_at_1738km": round(k2_at_reference(r["k"], radius), 6), "h2": round(r["h"], 5)})
    for pct in (-2.0, -5.0):
        f = 1.0 + pct / 100.0
        scaled = dict(parts)
        scaled["mantle"] = [(d, p, s * f) for d, p, s in parts["mantle"]]
        r = love.love_numbers(model_body(shells, scaled))
        out["slower_mantle"].append({"vs_change_pct": pct, "k2_at_1738km": round(k2_at_reference(r["k"], radius), 6),
                                     "h2": round(r["h"], 5)})
    # shear-wave slowdown that would make the elastic k2 equal the measured monthly k2 (linear in ln vs)
    k0 = out["k2_at_1738km"]
    k5 = out["slower_mantle"][-1]["k2_at_1738km"]
    slope = (math.log(k5) - math.log(k0)) / math.log(0.95)
    out["vs_change_to_match_monthly_pct"] = round(100.0 * ((K2_MONTHLY / k0) ** (1.0 / slope) - 1.0), 2)
    return out


def garcia_check(rows, models):
    """The garcia2011 densities in moon_interior_models.csv were relayed, not read; compare them with
    the SPECFEM transcription of the same Table 6."""
    parts = table_parts(rows)
    mantle_top = next(rho for r, vp, vs, rho in rows if vs > 4.0)          # first mantle row below the Moho
    cmb = next(rho for r, vp, vs, rho in rows if r == parts["core_top_km"] and vs > 0.0)
    crust = next(rho for r, vp, vs, rho in rows if 3.0 < vs < 4.0)
    core = next(rho for r, vp, vs, rho in rows if vs == 0.0)
    g = {s.name: s for s in models["garcia2011"]}
    pairs = [("mantle top", g["mantle"].rho_out, mantle_top), ("mantle bottom", g["mantle"].rho_in, cmb),
             ("crust", g["crust"].rho_in, crust), ("core", g["core"].rho_in, core)]
    return {"pairs": [{"what": w, "worldsim_kg_m3": a, "vpremoon_kg_m3": b} for w, a, b in pairs],
            "max_difference_kg_m3": max(abs(a - b) for _w, a, b in pairs),
            "moho_depth_km_vpremoon": round(parts["surface_km"] - max(r for r, vp, vs, rho in rows if vs > 4.0), 1),
            "moho_depth_km_worldsim": round((g["crust"].r_out - g["crust"].r_in) / 1e3, 1)}


# --- evidence (TidalPy cross-check, run once) ------------------------------------------

def tidalpy_check(rows):
    """Love numbers of VPREMOON from TidalPy, an independent code (optional, numpy needed)."""
    try:
        import numpy as np
        import TidalPy
        from TidalPy.RadialSolver import radial_solver
    except ImportError:
        return None
    body = table_body(rows)
    layers = []                    # one TidalPy layer per stretch without a jump in any property
    for s in body.segments:
        if layers and layers[-1][-1].liquid == s.liquid and layers[-1][-1].at(s.r_in) == s.at(s.r_in):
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
    month = 2.0 * math.pi / (_c.MOON_SIDEREAL_PERIOD_DAYS * 86400.0)
    out = radial_solver(np.array(radii), np.array(rho), np.array(kk, dtype=np.complex128),
                        np.array(mu, dtype=np.complex128), month, float(np.mean(rho)), tuple(types),
                        tuple(True for _ in layers), tuple(False for _ in layers), np.array(tops), degree_l=2,
                        solve_for=("tidal",), integration_rtol=1e-10, integration_atol=1e-14,
                        eos_rtol=1e-10, eos_atol=1e-14)
    mine = love.love_numbers(body)
    their = {"k": float(np.real(out.k)), "h": float(np.real(out.h)), "l": float(np.real(out.l))}
    return {"tidalpy": TidalPy.__version__, "k2": their["k"], "h2": their["h"], "l2": their["l"],
            "worldsim_k2": mine["k"], "worldsim_h2": mine["h"], "worldsim_l2": mine["l"],
            "max_rel_diff": max(abs(mine[x] / their[x] - 1.0) for x in ("k", "h", "l")),
            "note": "static solid and liquid layers in both codes; TidalPy samples the same piecewise-linear profile"}


def build_evidence(data_dir=DATA):
    rows = read_table(fetch_table(data_dir))
    res, models, parts = scenarios(rows)
    ev = {"task": "T15c", "made": datetime.date.today().isoformat(),
          "file": {k: VPREMOON[k] for k in ("url", "size", "sha256", "source")},
          "scenarios": res, "sensitivity": sensitivities(models, parts), "garcia_check": garcia_check(rows, models)}
    chk = tidalpy_check(rows)
    if chk:
        ev["tidalpy_check"] = chk
    EVIDENCE.parent.mkdir(exist_ok=True)
    EVIDENCE.write_text(json.dumps(ev, indent=1) + "\n", encoding="utf-8", newline="\r\n")
    return ev


def load_evidence(path=EVIDENCE):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


# --- report ----------------------------------------------------------------------------

def checks(live, ev):
    out = []

    def add(name, value, expected, ok, note=""):
        out.append({"check": name, "value": value, "expected": expected, "ok": bool(ok), "note": note})

    tp = ev.get("tidalpy_check")
    if tp:
        add(f"VPREMOON Love numbers vs TidalPy {tp['tidalpy']} (independent code)",
            f"k2 {tp['worldsim_k2']:.6f} vs {tp['k2']:.6f}; largest difference {tp['max_rel_diff']:.0e} relative",
            "below 1e-6", tp["max_rel_diff"] < 1e-6, "run once when the evidence was made; TidalPy is not needed to run WorldSim")
    gc = ev["garcia_check"]
    add("garcia2011 densities (relayed, not read) vs the SPECFEM copy of Garcia et al. 2011 Table 6",
        f"largest difference {gc['max_difference_kg_m3']:.0f} kg/m^3", "equal", gc["max_difference_kg_m3"] < 1.0,
        f"Moho depth differs: {gc['moho_depth_km_vpremoon']:.0f} km in the table, {gc['moho_depth_km_worldsim']:.0f} km in WorldSim")
    sc = (live or ev)["scenarios"]
    lo, hi = K2_ELASTIC_FITTED_RANGE
    ks = [s["k2_at_1738km"] for s in sc]
    add("Elastic k2 of every model vs the elastic k2 of published models that fit the measured tides with creep",
        f"{min(ks):.4f} to {max(ks):.4f}", f"inside {lo}-{hi} (Walterova et al. 2023)", lo <= min(ks) and max(ks) <= hi,
        "those models fit the monthly k2, h2, k3 and tidal Q; their elastic (1 Hz) k2 spans this range")
    hs = [s["h2_vs_measured_sigma"] for s in sc]
    add("h2 of every model vs LOLA's measured h2 (Thor et al. 2021)", f"{min(hs):+.1f} to {max(hs):+.1f} sigma",
        "within 2 sigma", max(abs(x) for x in hs) <= 2.0, f"measured {H2_MONTHLY} +/- {H2_MONTHLY_SIGMA}")
    top = max(s["k2_at_1738km"] for s in sc)
    add("No model is softer than the Moon (elastic k2 below the measured monthly k2 + 2 sigma)",
        f"largest elastic k2 {top:.5f}", f"below {K2_MONTHLY + 2 * K2_MONTHLY_SIGMA:.5f}",
        top < K2_MONTHLY + 2 * K2_MONTHLY_SIGMA, "creep over a month can only add to the elastic value")
    if live:
        ref = {s["model"]: s for s in ev["scenarios"]}
        d = max(abs(s["k2"] - ref[s["model"]]["k2"]) for s in live["scenarios"] if s["model"] in ref)
        add("This run reproduces the stored evidence", f"k2 {d:.1e}", "same to rounding", d < 1e-9)
    return out


def report(data_dir=DATA, live=True):
    ev = load_evidence()
    run = None
    if live and have_table(data_dir):
        rows = read_table(table_path(data_dir))
        res, models, parts = scenarios(rows)
        run = {"scenarios": res, "sensitivity": sensitivities(models, parts)}
    main = run or ev
    return {
        "task": "T15c",
        "computed": "live from data/nasa/seis/vpremoon.dat" if run else f"stored evidence ({ev['made']})",
        "measured": {"k2_monthly_at_1738km": K2_MONTHLY, "k2_sigma": K2_MONTHLY_SIGMA, "k2_source": "S-GOOSSENS-2024",
                     "h2": H2_MONTHLY, "h2_sigma": H2_MONTHLY_SIGMA, "h2_source": "S-THOR-2021",
                     "k2_elastic_range_of_fitted_models": list(K2_ELASTIC_FITTED_RANGE),
                     "k2_elastic_range_source": "S-WALTEROVA-2023"},
        "scenarios": main["scenarios"],
        "sensitivity": main["sensitivity"],
        "garcia_check": ev["garcia_check"],
        "tidalpy_check": ev.get("tidalpy_check"),
        "comparison": {"weber2011_elastic_k2_published": K2_ELASTIC_WEBER, "source": "S-WEBER-2011",
                       "note": "elastic k2 Weber et al. computed for their own seismic model, which has slower "
                               "partial-melt and mantle layers than VPREMOON"},
        "checks": checks(run, ev),
        "evidence": {"file": "evidence/moon_love.json", "made": ev["made"]},
        "limits": [
            "Elastic Love numbers only. The monthly tide also stretches the Moon by slow creep; how much depends on "
            "the mantle's rheology, which is not modelled.",
            "Wave speeds are VPREMOON's at the same depth for every model; each model keeps its own density. Models "
            "with a different crust thickness inherit VPREMOON's 28 km crust-mantle step in wave speed.",
            "Fluid layers are treated as static liquids, the usual choice for monthly tides.",
            "The weber2011 partial-melt layer has no wave speeds in a read source, so it gets VPREMOON's mantle speeds; "
            "the soft basal layer runs show what lower rigidity there does.",
        ],
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--data", default=str(DATA))
    ap.add_argument("--evidence", action="store_true", help="fetch the table and rebuild evidence/moon_love.json")
    ap.add_argument("--out", default=str(ROOT / "outputs" / "moon_love.json"))
    a = ap.parse_args(argv)
    if a.evidence:
        build_evidence(a.data)
        print("evidence written")
    out = report(a.data)
    Path(a.out).parent.mkdir(exist_ok=True)
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8", newline="\r\n")
    for s in out["scenarios"]:
        print(f"{s['model']}: k2 {s['k2_at_1738km']:.5f} ({s['k2_vs_monthly_pct']:+.1f}% vs monthly), h2 {s['h2']:.4f}")
    for ch in out["checks"]:
        print(f"[{'ok' if ch['ok'] else 'CHECK'}] {ch['check']}: {ch['value']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
