"""T19: regolith temperatures day and night, checked against measurements, then predicted at CR1.

    python3 tools/thermal_validation.py DATA_DIR             # checks + CR1 2026-2045, about 1 minute
    python3 tools/thermal_validation.py DATA_DIR --diviner   # also redo the Diviner comparison
                                                             # (about 15 minutes on 4 processes)

Writes outputs/thermal.json. With --diviner it also writes outputs/thermal_diviner_cr1.json;
the plain run reads that file back so the launcher can show it without redoing it.

Checks (S-HAYNE-2017 Table A2):
  equator, A0 = 0.12: noon 385 K, midnight 101 K, minimum 95 K (Vasavada et al. 2012)
  Apollo 17 (20.19 N) and 15 (26.13 N) heat-flow probes: diurnal mean temperature at the
  surface and at 1.3 m / 0.83 m depth (Keihm et al. 1973; Keihm & Langseth 1973), +/- 5 K
Site (needs the maps and kernels from tools/fetch_maps.py):
  CR1 natural ground (its 20 m patch with its slope) and a level pad, 2026-2045 hourly with
  the dated Sun (DE421) and the ground-level horizon; sensitivity runs.
Diviner (--diviner, needs data/diviner_pcp_cr1.json from tools/fetch_diviner_pcp.py):
  measured bolometric temperatures 2009-2019 in the 3 x 3 Diviner 240 m pixels around CR1
  vs the model over the same pixels (40 m patches, each with its own slope and horizon).
"""
import datetime
import json
import math
import os
import sys
import time
from array import array

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

from worldsim import thermal as th  # noqa: E402

CR1 = (-89.4394, 222.8065)
LOLA_ALBEDO_CR1 = 0.384    # LDAM_50S_1000M (Lemelin et al. 2016 product), bilinear at CR1; 3x3 km 0.37-0.39
LOLA_ALBEDO_A17 = 0.166    # LDAM_10 pixel at 20.19 N 30.77 E (valley floor); neighbours 0.19-0.20
LOLA_ALBEDO_A15 = 0.222    # LDAM_10 pixel at 26.13 N 3.63 E; neighbours 0.21-0.23
EQUATOR = {"noon": 385.0, "midnight": 101.0, "minimum": 95.0}
APOLLO = (  # name, lat, LOLA albedo, depth m, surface mean K, deep mean K, source
    ("Apollo 17", 20.19, LOLA_ALBEDO_A17, 1.30, 216.0, 256.0, "Keihm et al. 1973 via S-HAYNE-2017 Table A2"),
    ("Apollo 15", 26.13, LOLA_ALBEDO_A15, 0.83, 211.0, 252.0, "Keihm & Langseth 1973 via S-HAYNE-2017 Table A2"),
)
TOL_K = 5.0
STEP_S = 3600.0
PREDICT_FROM, PREDICT_TO = 2026, 2046
SPINUP_YEARS = 6
YEAR_S = 365.25 * 86400.0
DEPTHS = (0.1, 0.3, 0.5, 1.0)
DEEP = (2.0, 3.0, 5.0)
# Diviner comparison
PCP_START = datetime.datetime(2009, 7, 5, 16, 50)
PCP_END = datetime.datetime(2019, 2, 17)
PCP_CELL_M = 240.0
AREA_HALF_M = 360.0        # 3 x 3 pixels
PATCH_STRIDE = 2           # every 2nd 20 m cell: 40 m patches
FOOTPRINT_SIGMA_M = 150.0  # Gaussian alternative (about 350 m wide at half height)


# --- flat-ground checks -------------------------------------------------------------------------

def flat_checks():
    rows = []
    eq = th.periodic_flat(0.0, a0=th.A0_MOON_AVERAGE, r_au=1.0, keep_series=False)
    for key, model in (("noon", eq["t_noon"]), ("midnight", eq["t_midnight"]), ("minimum", eq["t_min"])):
        rows.append({"check": "Equator %s surface temperature (A0 = 0.12)" % key, "model_k": round(model, 1),
                     "published_k": EQUATOR[key], "tol_k": TOL_K,
                     "diff_k": round(model - EQUATOR[key], 1), "ok": abs(model - EQUATOR[key]) <= TOL_K,
                     "source": "Vasavada et al. 2012 via S-HAYNE-2017 Table A2"})
    variants = []
    for name, lat, lola, depth, pub_s, pub_d, src in APOLLO:
        a0 = th.bolometric_albedo_from_lola(lola)
        r = th.periodic_flat(lat, a0=a0, r_au=1.0, depths=(depth,), keep_series=False)
        for what, model, pub in (("surface", r["t_mean"], pub_s),
                                 ("%.2f m deep" % depth, r["mean_at_depth"][depth], pub_d)):
            rows.append({"check": "%s diurnal mean, %s" % (name, what), "model_k": round(model, 1),
                         "published_k": pub, "tol_k": TOL_K, "diff_k": round(model - pub, 1),
                         "ok": abs(model - pub) <= TOL_K, "source": src,
                         "albedo": round(a0, 3), "lola_albedo": lola})
        for label, a0v, rau in (("paper Fig. A1 settings: A0 0.12, Sun at 1.017 au", 0.12, 1.017),
                                ("mare albedo 0.06 (heat1d code), 1 au", 0.06, 1.0),
                                ("LOLA albedo, Sun at 0.983 au (closest)", a0, 0.983),
                                ("LOLA albedo, Sun at 1.017 au (farthest)", a0, 1.017)):
            q = th.periodic_flat(lat, a0=a0v, r_au=rau, depths=(depth,), keep_series=False)
            variants.append({"site": name, "variant": label, "surface_k": round(q["t_mean"], 1),
                             "deep_k": round(q["mean_at_depth"][depth], 1), "depth_m": depth})
    return {"rows": rows, "apollo_variants": variants,
            "equator_spinup_days": eq["spinup_days"], "grid_nodes": eq["nodes"]}


# --- site set-up --------------------------------------------------------------------------------

def _site(d):
    import fetch_maps
    from worldsim.ephem import SunInMoonFrame
    from worldsim.geotiff import load_window
    sun = SunInMoonFrame(*fetch_maps.kernel_paths(d))
    m20 = load_window(os.path.join(d, "m20.f32"))
    m80 = load_window(os.path.join(d, "m80.f32"))
    return sun, m20, m80


def _have_site_data(d):
    try:
        import fetch_maps
        need = [os.path.join(d, n) for n in ("m20.f32.json", "m80.f32.json")] + list(fetch_maps.kernel_paths(d))
        return all(os.path.exists(p) for p in need)
    except Exception:
        return False


def _et(year_or_dt):
    from worldsim.ephem import utc_to_et
    if isinstance(year_or_dt, int):
        year_or_dt = datetime.datetime(year_or_dt, 1, 1)
    return utc_to_et(year_or_dt)


# --- CR1 prediction -----------------------------------------------------------------------------

def cr1_prediction(d):
    from worldsim.ephem import et_to_utc
    from worldsim.site import horizon_profile_multi, xy_south_polar
    sun, m20, m80 = _site(d)
    x, y = xy_south_polar(*CR1)
    i, j = m20.cell_of_xy(x, y)
    frame, normal, slope, aspect = th.facet_geometry(m20, i, j)
    horizon = horizon_profile_multi([m20, m80], m20.x(j), m20.y(i), 720, 0.0)
    et_rec, et_end = _et(PREDICT_FROM), _et(PREDICT_TO)
    et0 = et_rec - SPINUP_YEARS * YEAR_S
    n = int(round((et_end - et0) / STEP_S))
    track = th.sun_track(sun, et0, n, STEP_S)
    rec = int(round((et_rec - et0) / STEP_S))
    a0 = th.bolometric_albedo_from_lola(LOLA_ALBEDO_CR1)
    runs = (
        ("natural", "CR1 natural ground (its 20 m patch: slope %.1f deg)" % slope, normal, a0, 0.0, 0.0, th.H_STANDARD, th.Q_GEOTHERMAL),
        ("pad", "Level graded pad at CR1", frame[0], a0, 0.0, 0.0, th.H_STANDARD, th.Q_GEOTHERMAL),
        ("albedo_low", "Natural ground, albedo 0.03 lower", normal, a0 - 0.03, 0.0, 0.0, th.H_STANDARD, th.Q_GEOTHERMAL),
        ("albedo_high", "Natural ground, albedo 0.03 higher", normal, a0 + 0.03, 0.0, 0.0, th.H_STANDARD, th.Q_GEOTHERMAL),
        ("h0", "Natural ground, dense soil to the surface (H = 0)", normal, a0, 0.0, 0.0, 0.0, th.Q_GEOTHERMAL),
        ("h012", "Natural ground, deeper fluffy layer (H = 0.12 m)", normal, a0, 0.0, 0.0, 0.12, th.Q_GEOTHERMAL),
        ("q_low", "Natural ground, interior heat 0.014 W/m2", normal, a0, 0.0, 0.0, th.H_STANDARD, th.Q_GEOTHERMAL_RANGE[0]),
        ("q_high", "Natural ground, interior heat 0.021 W/m2", normal, a0, 0.0, 0.0, th.H_STANDARD, th.Q_GEOTHERMAL_RANGE[1]),
        ("hayne_angle", "Natural ground with the flat-ground albedo law A(theta) (rejected by Diviner)", normal, a0, th.ALBEDO_A, th.ALBEDO_B, th.H_STANDARD, th.Q_GEOTHERMAL),
    )
    out = {"site": "CR1 point 1", "lat": CR1[0], "lon_e": CR1[1], "ground_m": round(m20.height(i, j), 2),
           "slope_deg": round(slope, 2), "aspect_deg": round(aspect, 1), "albedo": round(a0, 3),
           "lola_albedo": LOLA_ALBEDO_CR1, "from_utc": "%d-01-01" % PREDICT_FROM, "to_utc": "%d-01-01" % PREDICT_TO,
           "spinup_years": SPINUP_YEARS, "step_s": STEP_S, "runs": []}
    for key, label, nrm, a0v, a, b, h, q in runs:
        flux = th.facet_flux(track, frame, nrm, horizon, a0v, a, b)
        r = th.run_flux_series(flux, STEP_S, record_from=rec, h=h, q_geo=q,
                               reset_every=int(round(YEAR_S / STEP_S)), resets=SPINUP_YEARS - 2,
                               depths=DEPTHS, deep_depths=DEEP)
        s = r["surface"]
        sunlit = sum(1 for v in flux[rec:] if v > 0.0) / (len(flux) - rec)
        out["runs"].append({
            "key": key, "label": label, "albedo": round(a0v, 3), "h_m": h, "q_w_m2": q,
            "sunlit_pct": round(100 * sunlit, 2),
            "surface": {"min": round(s["min"], 1), "max": round(s["max"], 1), "mean": round(s["mean"], 1),
                        "min_utc": et_to_utc(track[s["k_min"]][0]).strftime("%Y-%m-%d %H:%M"),
                        "max_utc": et_to_utc(track[s["k_max"]][0]).strftime("%Y-%m-%d %H:%M")},
            "depths": [{"depth_m": dd, "min": round(v["min"], 1), "mean": round(v["mean"], 1), "max": round(v["max"], 1)}
                       for dd, v in r["depths"].items()],
            "deep": [{"depth_m": dd, "mean": round(v, 1)} for dd, v in r["deep"].items()],
            "bottom_swing_k": round(r["bottom"]["max"] - r["bottom"]["min"], 2),
            "z_bottom_m": round(r["z_bottom_m"], 3),
        })
    return out


# --- Diviner comparison -----------------------------------------------------------------------

_W = {}


def _init_worker(d, et0, n):
    sun, m20, m80 = _site(d)
    _W.update(m20=m20, m80=m80, track=th.sun_track(sun, et0, n, STEP_S))


def _patch(job):
    i, j, rec, a0, options = job
    from worldsim.site import horizon_profile_multi
    m20, m80, track = _W["m20"], _W["m80"], _W["track"]
    frame, normal, slope, aspect = th.facet_geometry(m20, i, j)
    horizon = horizon_profile_multi([m20, m80], m20.x(j), m20.y(i), 720, 0.0)
    res = {"i": i, "j": j, "slope": slope, "aspect": aspect, "series": {}, "stats": {}}
    for name, a, b in options:
        flux = th.facet_flux(track, frame, normal, horizon, a0, a, b)
        acc = array("d", bytes(8 * (len(track) - rec)))

        def cb(k, ts, acc=acc):
            acc[k - rec] = th.EMISSIVITY * ts ** 4
        r = th.run_flux_series(flux, STEP_S, record_from=rec, reset_every=int(round(YEAR_S / STEP_S)), resets=2,
                               depths=(0.5,), deep_depths=(), surface_callback=cb)
        res["series"][name] = acc.tobytes()
        res["stats"][name] = {"surface_mean": r["surface"]["mean"], "t05": r["depths"][0.5]["mean"]}
    return res


def diviner_comparison(d, procs=4, pcp_path=None):
    import fetch_diviner_pcp as fdp
    from multiprocessing import Pool
    from worldsim.site import xy_south_polar
    pcp_path = pcp_path or os.path.join(ROOT, "data", "diviner_pcp_cr1.json")
    with open(pcp_path) as fh:
        pcp = json.load(fh)
    cells = fdp.bins_by_cell(pcp)
    sun, m20, m80 = _site(d)
    et_rec, et_end = _et(PCP_START), _et(PCP_END)
    et0 = et_rec - 4 * YEAR_S
    n = int((et_end - et0) // STEP_S)
    track = th.sun_track(sun, et0, n, STEP_S)
    rec = int(round((et_rec - et0) / STEP_S))
    nrec = len(track) - rec
    x, y = xy_south_polar(*CR1)
    cbx, cby = round(x / PCP_CELL_M), round(y / PCP_CELL_M)       # centre pixel index
    xc, yc = cbx * PCP_CELL_M, cby * PCP_CELL_M
    a0 = th.bolometric_albedo_from_lola(LOLA_ALBEDO_CR1)
    options = (("constant_albedo", 0.0, 0.0), ("hayne_angle_albedo", th.ALBEDO_A, th.ALBEDO_B))
    jobs = []
    for i in range(0, m20.n_rows, PATCH_STRIDE):
        if abs(m20.y(i) - yc) > AREA_HALF_M:
            continue
        for j in range(0, m20.n_cols, PATCH_STRIDE):
            if abs(m20.x(j) - xc) > AREA_HALF_M:
                continue
            jobs.append((i, j, rec, a0, options))
    # accumulators: per pixel and two footprint weightings of the centre pixel
    acc = {}
    weights = {}

    def add(key, name, series, w):
        a = acc.setdefault((key, name), array("d", bytes(8 * nrec)))
        for k in range(nrec):
            a[k] += w * series[k]
        weights[(key, name)] = weights.get((key, name), 0.0) + w
    patches = []
    t0 = time.time()
    with Pool(procs, initializer=_init_worker, initargs=(d, et0, n)) as pool:
        for res in pool.imap_unordered(_patch, jobs):
            px, py = m20.x(res["j"]), m20.y(res["i"])
            pix = (round(px / PCP_CELL_M), round(py / PCP_CELL_M))
            g = math.exp(-((px - xc) ** 2 + (py - yc) ** 2) / (2 * FOOTPRINT_SIGMA_M ** 2))
            for name, _a, _b in options:
                s = array("d")
                s.frombytes(res["series"][name])
                add(("pixel",) + pix, name, s, 1.0)
                add(("area_uniform",), name, s, 1.0)
                add(("area_gauss",), name, s, g)
            patches.append({"x": round(px, 1), "y": round(py, 1), "slope": round(res["slope"], 2),
                            "aspect": round(res["aspect"], 1),
                            "stats": {k: {kk: round(vv, 2) for kk, vv in v.items()} for k, v in res["stats"].items()}})
    for (key, name), a in acc.items():
        if max(a) <= 0.0:
            raise RuntimeError("no model temperatures recorded for %s %s" % (key, name))
    # bin every recorded hour by season and subsolar longitude
    keys = []
    for k in range(nrec):
        s = track[rec + k][1]
        lat = math.degrees(math.asin(s[2]))
        lon = math.degrees(math.atan2(s[1], s[0])) % 360.0
        keys.append(("sum" if lat < 0 else "win", int(lon // 3.75) + 1))

    def binned(a, wsum):
        b = {}
        for k in range(nrec):
            tb = (a[k] / wsum) ** 0.25
            v = b.setdefault(keys[k], [0.0, 0, 1e9, -1e9])
            v[0] += tb
            v[1] += 1
            v[2] = min(v[2], tb)
            v[3] = max(v[3], tb)
        return {key: (v[0] / v[1], v[2], v[3], v[1]) for key, v in b.items()}

    def compare(model_bins, obs):
        pairs = []
        for season in ("sum", "win"):
            for slon, tb in sorted(obs.get(season, {}).items()):
                m = model_bins.get((season, slon))
                if m:
                    pairs.append((season, slon, tb, m[0], m[1], m[2]))
        stats = {}
        for season in ("sum", "win", "all"):
            sel = [p for p in pairs if season == "all" or p[0] == season]
            if len(sel) < 3:
                continue
            diff = [p[3] - p[2] for p in sel]
            mo = sum(p[2] for p in sel) / len(sel)
            mm = sum(p[3] for p in sel) / len(sel)
            so = math.sqrt(sum((p[2] - mo) ** 2 for p in sel))
            sm = math.sqrt(sum((p[3] - mm) ** 2 for p in sel))
            stats[season] = {"n": len(sel), "diviner_mean_k": round(mo, 1), "model_mean_k": round(mm, 1),
                             "bias_k": round(sum(diff) / len(diff), 1),
                             "rms_k": round(math.sqrt(sum(v * v for v in diff) / len(diff)), 1),
                             "corr": round(sum((p[2] - mo) * (p[3] - mm) for p in sel) / (so * sm), 3) if so and sm else None,
                             "inside_model_range": sum(1 for p in sel if p[4] <= p[2] <= p[5])}
        return stats, [{"season": p[0], "slon": p[1], "diviner_k": round(p[2], 1), "model_k": round(p[3], 1),
                        "model_min_k": round(p[4], 1), "model_max_k": round(p[5], 1)} for p in pairs]
    out = {"pcp_file": os.path.relpath(pcp_path, ROOT), "period_utc": [PCP_START.isoformat(), PCP_END.isoformat()],
           "albedo": round(a0, 3), "patch_m": PATCH_STRIDE * m20.cell, "patches": len(jobs),
           "area_half_m": AREA_HALF_M, "footprint_sigma_m": FOOTPRINT_SIGMA_M,
           "centre_pixel": [cbx, cby], "seconds": None, "pixels": [], "centre": {}}
    for name, _a, _b in options:
        for label, key in (("pixel 240 m", ("pixel", cbx, cby)), ("3 x 3 pixels, equal weight", ("area_uniform",)),
                           ("Gaussian footprint, sigma 150 m", ("area_gauss",))):
            st, pairs = compare(binned(acc[(key, name)], weights[(key, name)]), cells.get((cbx, cby), {}))
            out["centre"].setdefault(name, []).append({"model_area": label, "stats": st, "bins": pairs})
        for (kind, *rest), nm in list(acc):
            if kind != "pixel" or nm != name:
                continue
            pix = tuple(rest)
            st, _pairs = compare(binned(acc[(("pixel",) + pix, name)], weights[(("pixel",) + pix, name)]), cells.get(pix, {}))
            out["pixels"].append({"albedo_law": name, "pixel": list(pix), "dx_m": (pix[0] - cbx) * PCP_CELL_M,
                                  "dy_m": (pix[1] - cby) * PCP_CELL_M, "stats": st})
    out["patch_table"] = patches
    out["seconds"] = round(time.time() - t0, 1)
    return out


# --- run --------------------------------------------------------------------------------------

def run(d, out_dir=None, diviner=False, procs=4):
    t0 = time.time()
    out_dir = out_dir or os.path.join(ROOT, "outputs")
    os.makedirs(out_dir, exist_ok=True)
    out = {"task": "T19", "model": "worldsim.thermal (S-HAYNE-2017 Appendix A, implicit time steps)",
           "flat": flat_checks()}
    if _have_site_data(d):
        out["cr1"] = cr1_prediction(d)
    else:
        out["cr1"] = None
        out["cr1_skipped"] = "maps or kernels missing: run tools/fetch_maps.py"
    path = os.path.join(out_dir, "thermal.json")
    dpath = os.path.join(out_dir, "thermal_diviner_cr1.json")
    if diviner and _have_site_data(d):
        div = diviner_comparison(d, procs)
        with open(dpath, "w", newline="\r\n") as fh:
            json.dump(div, fh, indent=1)
    if os.path.exists(dpath):
        with open(dpath) as fh:
            div = json.load(fh)
        out["diviner"] = {k: v for k, v in div.items() if k != "patch_table"}
        for blocks in out["diviner"].get("centre", {}).values():
            for b in blocks:
                if b["model_area"] != "3 x 3 pixels, equal weight":
                    b.pop("bins", None)          # keep one bin-by-bin table for the page
    elif os.path.exists(path):
        # The detailed file is left out of PROJECT_BUNDLE.txt (235 kB). A folder rebuilt from the
        # bundle still has thermal.json: keep its Diviner summary instead of dropping it.
        try:
            with open(path) as fh:
                previous = json.load(fh)
        except (OSError, ValueError):
            previous = {}
        if previous.get("diviner"):
            out["diviner"] = previous["diviner"]
            out["diviner_note"] = ("kept from the previous outputs/thermal.json; "
                                   "run tools/thermal_validation.py DATA --diviner to recompute")
    out["seconds"] = round(time.time() - t0, 1)
    with open(path, "w", newline="\r\n") as fh:
        json.dump(out, fh, indent=1)
    out["path"] = path
    return out


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    out = run(argv[0], diviner="--diviner" in argv)
    for r in out["flat"]["rows"]:
        print("%-48s model %6.1f K  published %6.1f K  diff %+5.1f  %s" % (r["check"], r["model_k"], r["published_k"],
                                                                          r["diff_k"], "ok" if r["ok"] else "OUTSIDE"))
    if out.get("cr1"):
        for r in out["cr1"]["runs"]:
            s = r["surface"]
            print("%-60s surface %5.1f..%5.1f mean %5.1f | 1 m %5.1f | 3 m %5.1f" % (
                r["label"][:60], s["min"], s["max"], s["mean"],
                [x for x in r["depths"] if x["depth_m"] == 1.0][0]["mean"],
                [x for x in r["deep"] if x["depth_m"] == 3.0][0]["mean"]))
    if out.get("diviner"):
        for name, blocks in out["diviner"]["centre"].items():
            for b in blocks:
                a = b["stats"].get("all", {})
                print("Diviner %-20s %-32s bias %+6.1f K  rms %5.1f  corr %s" % (name, b["model_area"], a.get("bias_k", 0),
                                                                                a.get("rms_k", 0), a.get("corr")))
    print("wrote", out["path"], "in", out["seconds"], "s")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
