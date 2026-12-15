"""T10: sunlight at Connecting Ridge (CR1) on real LOLA terrain vs published values.

    python3 tools/fetch_maps.py DATA_DIR       # once (NASA 2023 maps, about 0.2 GB of network)
    python3 tools/site_validation.py DATA_DIR

Writes outputs/site_cr1.json. About 1-3 minutes.

Terrain (each used when its files are in DATA_DIR):
  * NASA PGDA 2023 maps (Barker et al. 2023): m20 + m80 from tools/fetch_maps.py  -> main result
  * NASA PGDA 5 m mosaic (Barker et al. 2021): m5 as near field                  -> extra
  * Shape-from-shading 5 m (Bertone et al. 2025): sfs_cr.f32 if present          -> extra
  * Old PDS grids (2017): ldem_85s_20m/80s_80m if present                         -> extra, legacy

Reference values (S-MARCOFIGUERA-2014, Tables 5.2-5.5; Table 5.4 quotes Glaser et al. 2014b
for the same two points): 2 m above ground, 20 m/px NAC-adjusted LOLA DTM, SPICE Sun.
"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from worldsim.site import (read_pds3_img, xy_south_polar, read_geotiff,  # noqa: E402
                           horizon_profile_multi, illumination_fraction)
from worldsim.geotiff import load_window  # noqa: E402

YEAR = 365.25
REFERENCE = [
    # name, lat, lon E, observer m, published %, period years, source
    ("CR1 point 1", -89.4394, 222.8065, 2.0, 88.0819, 20, "S-MARCOFIGUERA-2014 Table 5.2 (Glaser 2014b: 88.1)"),
    ("CR1 point 1", -89.4394, 222.8065, 2.0, 88.6445, 1, "S-MARCOFIGUERA-2014 Table 5.5 (one year)"),
    ("CR1 point 2", -89.4399, 222.8524, 2.0, 87.9122, 20, "S-MARCOFIGUERA-2014 Table 5.2 (Glaser 2014b: 87.9)"),
    ("CR1 point 2", -89.4399, 222.8524, 2.0, 88.5094, 1, "S-MARCOFIGUERA-2014 Table 5.5 (one year)"),
]
DATED_START, DATED_END = 2026, 2046   # whole calendar years (UTC); kernels cover 1900-2050
DATED_HEIGHTS = (2.0, 10.0)
# Published one-year pattern at CR1 point 1, 2 m (S-MARCOFIGUERA-2014 section 5.4.1, year not stated):
PUB_LONGEST_DARK_D, PUB_LONGEST_LIGHT_D = 4.58, 231.833
POINTS = (("p1", -89.4394, 222.8065), ("p2", -89.4399, 222.8524))
MAST_HEIGHTS = (2.0, 3.0, 4.0, 6.0, 10.0, 20.0)   # metres above ground


def _illum(grids, lat, lon, hobs, years):
    x, y = xy_south_polar(lat, lon)
    g = grids[0]
    i, j = g.cell_of_xy(x, y)
    prof = horizon_profile_multi(grids, g.x(j), g.y(i), 720, hobs)
    f = illumination_fraction(g, i, j, days=years * YEAR, step_hours=2.0 if years > 1 else 1.0, profile=prof)
    return 100.0 * f, g, i, j


def dated(grids, d, lat, lon, hobs):
    """Real dated Sun (DE421 + Moon orientation) over DATED_START..DATED_END, hourly.
    Returns whole-period numbers plus one row per calendar year."""
    import datetime
    from worldsim.ephem import SunInMoonFrame, utc_to_et, et_to_utc
    from worldsim.site import illumination_dated
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import fetch_maps
    sun = SunInMoonFrame(*fetch_maps.kernel_paths(d))
    x, y = xy_south_polar(lat, lon)
    g = grids[0]
    i, j = g.cell_of_xy(x, y)
    prof = horizon_profile_multi(grids, g.x(j), g.y(i), 720, hobs)

    def et(year):
        return utc_to_et(datetime.datetime(year, 1, 1))

    def utc(t):
        return et_to_utc(t).strftime("%Y-%m-%d %H:%M")
    r = illumination_dated(g, i, j, prof, sun, et(DATED_START), et(DATED_END), 3600.0)
    years = []
    for yr in range(DATED_START, DATED_END):
        q = illumination_dated(g, i, j, prof, sun, et(yr), et(yr + 1), 3600.0)
        years.append({"year": yr, "sun_pct": round(100 * q["fraction"], 2),
                      "any_sun_pct": round(100 * q["lit_fraction"], 2),
                      "longest_dark_d": round(q["longest_dark_h"] / 24, 2),
                      "longest_light_d": round(q["longest_light_h"] / 24, 1)})
    return {"observer_m": hobs, "from_utc": f"{DATED_START}-01-01", "to_utc": f"{DATED_END}-01-01",
            "sun_pct": round(100 * r["fraction"], 2), "any_sun_pct": round(100 * r["lit_fraction"], 2),
            "longest_dark_d": round(r["longest_dark_h"] / 24, 2),
            "longest_light_d": round(r["longest_light_h"] / 24, 1),
            "darkest_periods": [{"start_utc": utc(a), "end_utc": utc(b), "days": round((b - a) / 86400, 2)}
                                for a, b in r["dark_periods"][:5]],
            "per_year": years}


def load_terrain(d):
    """Return dict of available terrain sets (lists of grids, finest first)."""
    sets = {}

    def p(n):
        return os.path.join(d, n)
    if os.path.exists(p("m20.f32.json")) and os.path.exists(p("m80.f32.json")):
        m20, m80 = load_window(p("m20.f32")), load_window(p("m80.f32"))
        sets["nasa2023"] = [m20, m80]
        if os.path.exists(p("m5.f32.json")):
            sets["nasa_5m_mosaic"] = [load_window(p("m5.f32")), m20, m80]
        from tools.fetch_maps import cached_map, SFS_ZIP, SFS_MEMBER
        if cached_map(d, "sfs_cr", SFS_ZIP + " :: " + SFS_MEMBER):
            sets["sfs_2025"] = [load_window(p("sfs_cr.f32")), m20, m80]
    if os.path.exists(p("ldem_85s_20m.img")) and os.path.exists(p("ldem_80s_80m.img")):
        g20 = read_pds3_img(p("ldem_85s_20m.img"), p("ldem_85s_20m.lbl"))
        g80 = read_pds3_img(p("ldem_80s_80m.img"), p("ldem_80s_80m.lbl"))
        sets["pds2017"] = [g20, g80]
        site01 = p("Site01_final_adj_5mpp_surf.tif")
        if os.path.exists(site01):
            sets["pgda_site01_5m"] = [read_geotiff(site01), g20, g80]
    return sets


LABELS = {
    "nasa2023": "NASA LOLA 2023 maps, 20 m + 80 m (Barker et al. 2023)",
    "nasa_5m_mosaic": "NASA LOLA 5 m mosaic near the site (Barker et al. 2021), then 2023 maps",
    "sfs_2025": "5 m shape-from-shading terrain near the site (Bertone et al. 2025), then 2023 maps",
    "pds2017": "Old PDS LOLA grids, 20 m + 80 m (2017), kept for comparison",
    "pgda_site01_5m": "NASA 5 m Site01 map (2021) near the site, then old PDS grids",
}


def run(d, out_path=None, **_ignored):
    """Run the CR1 check with every terrain set found in folder d; returns the result dict."""
    t0 = time.time()
    sets = load_terrain(d)
    if not sets:
        raise FileNotFoundError(f"no terrain in {d}: run tools/fetch_maps.py {d}")
    main_key = "nasa2023" if "nasa2023" in sets else "pds2017"
    rows = []
    for name, lat, lon, hobs, pub, years, src in REFERENCE:
        f, g, i, j = _illum(sets[main_key], lat, lon, hobs, years)
        lat_c, lon_c = g.latlon(i, j)
        rows.append({"site": name, "lat": lat, "lon_e": lon, "grid_cell_lat": round(lat_c, 5),
                     "grid_cell_lon_e": round(lon_c, 5), "ground_m": round(g.height(i, j), 2),
                     "observer_m": hobs, "years": years, "model_pct": round(f, 2),
                     "published_pct": pub, "diff_points": round(f - pub, 2), "source": src})
    variants = []
    for key, grids in sets.items():
        for tag, lat, lon in POINTS:
            for hobs in MAST_HEIGHTS:
                f, *_ = _illum(grids, lat, lon, hobs, 20)
                variants.append({"terrain": key, "terrain_label": LABELS[key], "point": tag,
                                 "observer_m": hobs, "years": 20, "model_pct": round(f, 2)})
    dated_rows = []
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import fetch_maps
    if all(os.path.exists(p) for p in fetch_maps.kernel_paths(d)):
        for tag, lat, lon in POINTS:
            for hobs in DATED_HEIGHTS:
                row = dated(sets[main_key], d, lat, lon, hobs)
                row["point"] = tag
                dated_rows.append(row)
    out = {"task": "T10", "main_terrain": LABELS[main_key], "terrain_sets": list(sets),
           "dated_sun": {"model": "JPL DE421 + Moon PA DE421 orientation (worldsim.ephem), hourly; "
                                  "'any sun' = some part of the solar disk above the horizon",
                         "published_one_year_p1_2m": {"longest_dark_d": PUB_LONGEST_DARK_D,
                                                      "longest_light_d": PUB_LONGEST_LIGHT_D,
                                                      "source": "S-MARCOFIGUERA-2014 sec. 5.4.1"},
                         "rows": dated_rows},
           "sun_model": "mean-motion (worldsim.site.sun_vector), obliquity 1.543 deg",
           "azimuths": 720, "rows": rows, "variants": variants, "seconds": round(time.time() - t0, 1)}
    path = out_path or os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                    "outputs", "site_cr1.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="\r\n") as fh:
        json.dump(out, fh, indent=1)
    out["path"] = path
    return out


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    out = run(argv[0])
    print("main terrain:", out["main_terrain"])
    for r in out["rows"]:
        print(f"{r['site']}  {r['years']:>2} y  model {r['model_pct']:6.2f}%  published {r['published_pct']:6.2f}%"
              f"  diff {r['diff_points']:+.2f}")
    for r in out["dated_sun"]["rows"]:
        print(f"dated {r['point']} {r['observer_m']:.0f} m {r['from_utc']}..{r['to_utc']}: sun {r['sun_pct']}%"
              f"  any sun {r['any_sun_pct']}%  longest dark {r['longest_dark_d']} d  longest light {r['longest_light_d']} d")
    for v in out["variants"]:
        print(f"  {v['terrain']:<16} {v['point']} {v['observer_m']:>4.0f} m  {v['model_pct']:.2f}%")
    print("wrote", out["path"])
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
