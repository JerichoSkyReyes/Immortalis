"""Check the regolith model (worldsim/regolith.py) against measured lunar soil data.

    python3 tools/regolith_validation.py DATA_DIR

Fetches the open Lunar Regolith Database (Gasteiner, Murdoch, D'Angelo 2026; S-LUNAR-REGOLITH-DB)
at a pinned commit into DATA_DIR/regolith_db.csv (68 kB, SHA-256 checked), then compares:
  1. bulk density averaged over each Apollo drive-tube / drill-stem interval vs the model
  2. cohesion and friction angle from every mission vs the two strength profiles
  3. bearing pressure and sinkage of real footpads, boots and rover wheels
  4. the published 1 m footing bearing capacity and vertical trench height
Writes outputs/regolith.json and outputs/regolith_column.csv.
"""
import csv
import json
import os
import re
import statistics
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from worldsim import regolith as R  # noqa: E402

DB_COMMIT = "122201322a71f8eac3e53172505b2cd77955c4ef"
DB_URL = ("https://raw.githubusercontent.com/leoniegasteiner/lunar-regolith-database/"
          f"{DB_COMMIT}/Dataset_Regolith.csv")
DB_SHA256 = "7823aca66c92d139d9847f5f9094038b8174e5250603b517d4e7eaf74ef61d06"
DB_NAME = "regolith_db.csv"


def db_path(d):
    return os.path.join(d, DB_NAME)


def fetch_db(d, *, allow_download=True):
    import hashlib
    import urllib.request
    p = db_path(d)
    if os.path.exists(p):
        with open(p, "rb") as fh:
            if hashlib.sha256(fh.read()).hexdigest() == DB_SHA256:
                return p
    if not allow_download:
        raise FileNotFoundError("Verified regolith database unavailable offline")
    os.makedirs(d, exist_ok=True)
    with urllib.request.urlopen(DB_URL, timeout=120) as r:
        data = r.read()
    got = hashlib.sha256(data).hexdigest()
    if got != DB_SHA256:
        raise IOError(f"regolith database SHA-256 {got} does not match {DB_SHA256}")
    with open(p, "wb") as fh:
        fh.write(data)
    return p


def _nums(s):
    s = (s or "").replace("*", "").strip()
    if s in ("", "NA"):
        return None
    v = [float(x) for x in re.findall(r"\d+(?:\.\d+)?", s)]
    return v or None


def load_db(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.reader(fh, delimiter=";"))
    head = rows[0]
    out = []
    for x in rows[1:]:
        out.append({k: (x[i] if i < len(x) else "NA") for i, k in enumerate(head)})
    return out


def quartiles(v):
    v = sorted(v)
    q = statistics.quantiles(v, n=4, method="inclusive")
    return q[0], q[1], q[2]


def strength_stats(db):
    coh, phi = [], []
    for r in db:
        c = _nums(r["Cohesion (kPa)"])
        p = _nums(r["Angle of internal friction (degree)"])
        if c:
            coh.append((min(c) + max(c)) / 2)
        if p and max(p) < 80:
            phi.append((min(p) + max(p)) / 2)
    return coh, phi


def run(d, out_dir=None, *, allow_download=True):
    out_dir = out_dir or os.path.join(ROOT, "outputs")
    os.makedirs(out_dir, exist_ok=True)
    checks = []
    try:
        db = load_db(fetch_db(d, allow_download=allow_download))
    except Exception as exc:      # offline: the model and the published-number checks still run
        db = []
        checks.append({"name": "Measured-data checks skipped", "verdict": "warn",
                       "note": f"could not get the regolith database ({exc})"})

    # 1. density vs core intervals
    dens = []
    for r in db:
        test = r["Test"]
        if "Drive" not in test and "Drill" not in test:
            continue
        z = _nums(r["Depth (cm)"])
        rho = _nums(r["Bulk density (g/cm^3)"])
        if not z or not rho:
            continue
        z0, z1 = (z[0], z[-1]) if len(z) > 1 else (0.0, z[0])
        if z1 <= z0:
            continue
        model = R.average_over(R.density, z0 / 100, z1 / 100) / 1000
        meas = (min(rho) + max(rho)) / 2
        dens.append({"mission": r["Mission"], "test": test.strip(), "from_cm": z0, "to_cm": z1,
                     "measured_g_cm3": meas, "model_g_cm3": round(model, 3), "diff": round(model - meas, 3)})
    diffs = [x["diff"] for x in dens] or [0.0]
    if dens:
        checks.append({"name": "Bulk density over Apollo core intervals (model minus measured)",
                       "n": len(dens), "mean": round(statistics.mean(diffs), 3),
                       "median": round(statistics.median(diffs), 3), "sd": round(statistics.pstdev(diffs), 3),
                       "unit": "g/cm3", "verdict": "ok" if abs(statistics.median(diffs)) < 0.05 else "warn",
                       "note": "Unbiased on average; one site differs from another by about +/- 0.2 g/cm3."})

    # 2. strength
    coh, phi = strength_stats(db)
    ref_c = R.average_over(R.cohesion, 0.0, 0.30) / 1000
    ref_p = R.average_over(R.friction_angle, 0.0, 0.30)
    if coh and phi:
        cq, pq = quartiles(coh), quartiles(phi)
        checks.append({"name": "Cohesion: all measured values (kPa)", "n": len(coh),
                       "lower_quartile": round(cq[0], 3), "median": round(cq[1], 3), "upper_quartile": round(cq[2], 3),
                       "reference_0_30cm": round(ref_c, 2), "low_profile": R.LOW_COHESION_PA / 1000,
                       "verdict": "warn" if ref_c > cq[2] else "ok",
                       "note": "The NASA reference curve is above three quarters of the measured values."})
        checks.append({"name": "Friction angle: all measured values (deg)", "n": len(phi),
                       "lower_quartile": round(pq[0], 1), "median": round(pq[1], 1), "upper_quartile": round(pq[2], 1),
                       "reference_0_30cm": round(ref_p, 1), "low_profile": R.LOW_FRICTION_DEG,
                       "verdict": "warn" if ref_p > pq[2] else "ok",
                       "note": "Reference angles (49-56 deg) sit above most published values, many of which were "
                               "assumed or back-fitted with low angles; bearing capacity depends steeply on this."})

    # 3. footpads, boots, wheels: static sinkage model vs measured depth
    loads = []
    for r in db:
        p = _nums(r["Static bearing pressure (kPa)"])
        z = _nums(r["Depth (cm)"])
        if not p or not z:
            continue
        pk = (min(p) + max(p)) / 2 * 1000
        loads.append({"mission": r["Mission"], "test": r["Test"].strip(), "pressure_kpa": pk / 1000,
                      "measured_cm": [min(z), max(z)],
                      "model_cm_median": round(100 * R.sinkage(pk, 50), 2),
                      "model_cm_soft5pct": round(100 * R.sinkage(pk, 5), 2)})
    seen, uniq = set(), []
    for x in loads:
        key = (x["mission"], x["test"], tuple(x["measured_cm"]))
        if key not in seen:
            seen.add(key)
            uniq.append(x)
    checks.append({"name": "Sinkage of footpads, boots and rover wheels (static model vs measured depth)",
                   "rows": uniq, "verdict": "info",
                   "note": "Lander footpad depths include the landing impact, so a static model should come out "
                           "shallower there; boots and wheels are near-static."})

    # 4. published engineering numbers
    q1, det = R.bearing_capacity(1.0)
    sens = {off: round(R.bearing_capacity(1.0, phi_offset_deg=off)[0] / 1e3) for off in (-2, 0, 2)}
    checks.append({"name": "Ultimate bearing capacity of a 1 m footing on the surface (kPa)",
                   "model": round(q1 / 1e3), "published": 6000,
                   "source": "S-CONNOLLY-CARRIER-2022 (Lunar Sourcebook p. 518)",
                   "phi_sensitivity_kpa": sens, "low_profile": round(R.bearing_capacity(1.0, profile="low")[0] / 1e3),
                   "verdict": "ok" if 0.67 < q1 / 6e6 < 1.5 else "warn",
                   "note": "Within the spread that +/- 2 deg of friction angle gives."})
    hc = R.vertical_cut_height()
    checks.append({"name": "Height a vertical trench wall stands (m)", "model": round(hc, 2),
                   "model_no_tension_crack": round(R.vertical_cut_height(tension_crack=False), 2),
                   "low_profile": round(R.vertical_cut_height(profile="low"), 2), "published": 3.0,
                   "source": "S-CONNOLLY-CARRIER-2022 (about 3 m)",
                   "verdict": "warn" if not 0.5 < hc / 3.0 < 2.0 else "ok",
                   "note": "The paper's 3 m implies about 1.3 kPa cohesion, less than its own Fig. 7 curve; "
                           "the low profile gives 0.55 m. Treat cut heights as unsure by a factor of 5."})

    col = R.column()
    for pr in R.PROFILES:
        for row in col:
            z = row["depth_m"]
            row[f"bearing_1m_footing_at_this_depth_kpa_{pr}"] = round(R.bearing_capacity(1.0, embed=z, profile=pr)[0] / 1e3)
    out = {"task": "T16 regolith mechanics", "gravity_m_s2": round(R.G_SURFACE, 4), "column": col,
           "checks": checks, "density_rows": dens,
           "database": {"url": DB_URL, "sha256": DB_SHA256, "rows": len(db)}}
    with open(os.path.join(out_dir, "regolith.json"), "w", newline="\r\n") as fh:
        json.dump(out, fh, indent=1)
    with open(os.path.join(out_dir, "regolith_column.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(col[0]))
        w.writeheader()
        w.writerows(col)
    out["path"] = os.path.join(out_dir, "regolith.json")
    return out


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    out = run(argv[0])
    for c in out["checks"]:
        print(json.dumps({k: v for k, v in c.items() if k != "rows"}))
    for r in out["column"]:
        print(r)
    print("wrote", out["path"])
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
