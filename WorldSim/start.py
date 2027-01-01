"""One-click run of Jericho WorldSim: tests, Earth and Moon model, south-pole sunlight, results page.

Double-click START_HERE.bat (Windows) or run:   python3 start.py

What it does, in order:
  1. Runs every test.
  2. Runs the Earth and Moon model and writes outputs/*.csv and summary.json.
  3. Checks for the NASA lunar maps in data/nasa/ and fetches them if missing
     (NASA's 2023 LOLA maps, only the parts needed, the GRAIL gravity model, JPL's
     ephemeris kernels via PyPI and the 4 kB VPREMOON seismic table from SPECFEM3D_GLOBE on
     GitHub: about 0.25 GB of network and 0.3 GB on disk, once; asks first unless --yes).
  4. Runs the Connecting Ridge sunlight check against published values.
  5. Runs the regolith (soil) mechanics checks against Apollo, Surveyor and Luna data.
  6. Runs the ground-temperature model: checks against Apollo heat-flow probes and NASA
     Diviner, then CR1 temperatures 2026-2045 at the surface and buried (about 1-3 min).
  7. Tabulates radiation dose against regolith cover from published Geant4 results and the
     Chang'E 4 measurements (no transport calculation; instant).
  8. Tabulates moonquake loads: the Apollo shallow-moonquake record, published hazard results and
     what shaking means at lunar gravity for unanchored equipment and regolith slopes (instant).
  9. Works out local gravity at CR1 from NASA's GRAIL model and the finer LOLA terrain: strength,
     which way is down, the true level surface around the base, and Earth and Sun tides (about a
     minute).
 10. Works out how much the interior models stretch under Earth's tide (Love numbers k2, h2)
     and compares them with GRAIL and LOLA, then fits creep in the mantle to the measured monthly
     tide and lag and predicts the yearly lag, checks the stored fits with a free soft layer
     above the core against the lag at 3 and 6 years, and finds the nearside-farside difference
     in mantle stiffness that GRAIL's degree-3 tide k3 needs (about 20 seconds, up to a minute on
     a slower computer).
 11. Writes outputs/report.html and opens it in your browser.

Options: --yes (download without asking), --no-download, --no-open,
         --quick (skip steps 3 and 4, the CR1 part of step 6 and the live parts of steps 9 and 10).
Standard library only. Python 3.10 or newer.
"""

import datetime
import html
import io
import json
import math
import os
import sys
import time
import unittest
import webbrowser
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tools"))

DATA = ROOT / "data" / "nasa"
OUT = ROOT / "outputs"


def say(msg=""):
    print(msg, flush=True)


def step_tests():
    say("[1/11] Running tests ...")
    stream = io.StringIO()
    suite = unittest.defaultTestLoader.discover(str(ROOT / "tests"), top_level_dir=str(ROOT))
    res = unittest.TextTestRunner(stream=stream, verbosity=0).run(suite)
    failed = [str(t) for t, _ in res.failures + res.errors]
    say(f"      {res.testsRun} run, {len(failed)} failed, {len(res.skipped)} skipped")
    for name in failed:
        say(f"      FAILED: {name}")
    return {"ran": res.testsRun, "skipped": len(res.skipped), "failed": failed, "log": stream.getvalue() if failed else ""}


def step_model():
    say("[2/11] Running the Earth and Moon model ...")
    from worldsim.report import run_all, write_outputs
    result = run_all()
    write_outputs(result, OUT)
    say(f"      outputs written to {OUT}")
    return {k: v for k, v in result.items() if k != "_objects"}


DOWNLOAD_SOURCES = {"eph": "JPL's kernels via PyPI", "seis": "SPECFEM3D_GLOBE on GitHub"}


def download_sources(missing):
    """Where the missing files come from: NASA unless named in DOWNLOAD_SOURCES."""
    names = []
    for m in missing:
        name = DOWNLOAD_SOURCES.get(m, "NASA")
        if name not in names:
            names.append(name)
    return " and ".join(names) if len(names) < 3 else ", ".join(names[:-1]) + " and " + names[-1]


def step_data(assume_yes, allow_download):
    say("[3/11] Checking NASA lunar maps ...")
    import fetch_maps
    missing = fetch_maps.needed(str(DATA))
    if not missing:
        say("      all present")
        return True
    small = {"eph": 19, "grav": 36, "seis": 0}
    if all(m in small for m in missing):
        total = sum(small[m] for m in missing)
        size = f"about {total} MB" if total else "a few kB"
    else:
        size = "about 0.25 GB"
    say(f"      missing: {', '.join(missing)} ({size} from {download_sources(missing)}, "
        "fetched once into data/nasa)")
    if not allow_download:
        say("      skipped (--no-download): the sunlight check will not run")
        return False
    if not assume_yes:
        try:
            ans = input("      Download now? [Y/n] ").strip().lower()
        except EOFError:
            ans = "n"
        if ans not in ("", "y", "yes"):
            say("      skipped: the sunlight check will not run")
            return False
    try:
        fetch_maps.main([str(DATA)])
    except Exception as exc:  # network trouble should not hide the rest of the results
        say(f"      download failed: {exc}")
        return False
    return not fetch_maps.needed(str(DATA))


def step_sunlight(have_data):
    say("[4/11] South-pole sunlight check, including 20 years of real dated Sun (2 to 5 minutes) ...")
    if not have_data:
        say("      skipped (maps missing)")
        return None
    import site_validation
    out = site_validation.run(str(DATA), out_path=str(OUT / "site_cr1.json"))
    for r in out["rows"]:
        say(f"      {r['site']} {r['years']:>2} y: model {r['model_pct']:.2f}%  published {r['published_pct']:.2f}%")
    for r in out.get("dated_sun", {}).get("rows", []):
        say(f"      real Sun {r['point']} {r['observer_m']:.0f} m, 2026-2045: {r['sun_pct']:.2f}%, longest dark {r['longest_dark_d']:.2f} d")
    return out


def step_regolith(allow_download):
    say("[5/11] Regolith (lunar soil) mechanics vs Apollo, Surveyor and Luna data ...")
    import regolith_validation
    try:
        out = regolith_validation.run(str(DATA), out_dir=str(OUT), allow_download=allow_download)
    except Exception as exc:
        say(f"      failed: {exc}")
        return None
    for c in out["checks"]:
        say(f"      [{c['verdict']}] {c['name']}")
    return out


def step_thermal(have_data, site=True):
    say("[6/11] Ground temperatures day and night: checks, then CR1 2026-2045 (1-3 minutes) ...")
    import thermal_validation
    try:
        out = thermal_validation.run(str(DATA) if (have_data and site) else str(DATA / "_none"), out_dir=str(OUT))
    except Exception as exc:
        say(f"      failed: {exc}")
        return None
    for r in out["flat"]["rows"]:
        say(f"      {r['check']}: model {r['model_k']:.1f} K, published {r['published_k']:.0f} K "
            f"({'ok' if r['ok'] else 'outside +/-5 K'})")
    if out.get("cr1"):
        nat = out["cr1"]["runs"][0]
        one = next(x for x in nat["depths"] if x["depth_m"] == 1.0)
        say(f"      CR1 ground 2026-2045: surface {nat['surface']['min']:.0f} to {nat['surface']['max']:.0f} K, "
            f"1 m down {one['mean']:.0f} K")
    return out


def step_radiation():
    say("[7/11] Radiation dose against regolith cover (published results) ...")
    from worldsim import radiation
    try:
        out = radiation.report()
        OUT.mkdir(exist_ok=True)
        (OUT / "radiation.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8", newline="\r\n")
    except Exception as exc:
        say(f"      failed: {exc}")
        return None
    bad = [c["check"] for c in out["checks"] if not c["ok"]]
    say(f"      {len(out['checks'])} source checks, {len(bad)} failed")
    one = next(r for r in out["cover"] if r["cover_m"] == 1.0)
    say(f"      cosmic rays at solar minimum: suit only {out['cover'][0]['gcr_whole_body_msv_yr']:.0f} mSv/yr, "
        f"under 1 m of piled regolith {one['gcr_whole_body_msv_yr']:.0f} mSv/yr")
    return out


def step_seismic():
    say("[8/11] Moonquake loads (Apollo record and published hazard results) ...")
    from worldsim import seismic
    try:
        out = seismic.report()
        OUT.mkdir(exist_ok=True)
        (OUT / "seismic.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8", newline="\r\n")
    except Exception as exc:
        say(f"      failed: {exc}")
        return None
    bad = [c["check"] for c in out["checks"] if not c["ok"]]
    say(f"      {len(out['checks'])} source checks, {len(bad)} inconsistent within the sources")
    lg = out["lunar_gravity"]
    say(f"      Apollo 17 hazard study, 475-year shaking: {out['ruiz_2022']['pga_475yr_cm_s2'] / 100:.2f} m/s^2 "
        f"= {lg['ruiz_475yr_pga_over_g']:.2f} of lunar gravity; N9 epicentre {out['cr1']['n9_distance_km']:.0f} km from CR1")
    return out


def step_gravity(live=True):
    say("[9/11] Local gravity at CR1 from NASA's GRAIL model and the finer terrain (about a minute) ...")
    from worldsim import gravity
    try:
        out = gravity.report(str(DATA), live=live)
        OUT.mkdir(exist_ok=True)
        (OUT / "gravity.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8", newline="\r\n")
    except Exception as exc:
        say(f"      failed: {exc}")
        return None
    bad = [c["check"] for c in out["checks"] if not c["ok"]]
    say(f"      {len(out['checks'])} checks, {len(bad)} failed ({out['computed']})")
    c = out["cr1"]
    say(f"      CR1, GRAIL alone: g {c['g_m_s2']:.5f} m/s^2 ({c['vs_mean_surface_pct']:+.2f}% vs the mean surface value), "
        f"plumb line {c['deflection_arcsec']:.0f} arcsec off the Moon's centre")
    t = out.get("terrain")
    if t:
        say(f"      with the finer terrain ({t['density_kg_m3']:.0f} kg/m^3 fitted to GRAIL): g {t['cr1']['g_m_s2']:.5f} m/s^2, "
            f"plumb line {t['cr1']['deflection_arcsec']:.0f} arcsec")
    return out


def step_love(live=True):
    say("[10/11] The Moon's tidal stretch and lag (k2, h2, Q) for the interior models ...")
    from worldsim import moon_love
    try:
        out = moon_love.report(str(DATA), live=live)
        OUT.mkdir(exist_ok=True)
        (OUT / "moon_love.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8", newline="\r\n")
    except Exception as exc:
        say(f"      failed: {exc}")
        return None
    bad = [c["check"] for c in out["checks"] if not c["ok"]]
    say(f"      {len(out['checks'])} checks, {len(bad)} failed ({out['computed']})")
    ks = [s["k2_at_1738km"] for s in out["scenarios"]]
    say(f"      elastic k2 {min(ks):.4f}-{max(ks):.4f} against the measured monthly {out['measured']['k2_monthly_at_1738km']:.4f}; "
        f"h2 {min(s['h2'] for s in out['scenarios']):.4f}-{max(s['h2'] for s in out['scenarios']):.4f} against "
        f"{out['measured']['h2']:.4f}")
    return out


def step_creep(live=True):
    """Second half of step 10: creep in the interior models fitted to the monthly k2 and lag (T15d)."""
    from worldsim import moon_creep
    try:
        out = moon_creep.report(str(DATA), live=live)
        OUT.mkdir(exist_ok=True)
        (OUT / "moon_creep.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8", newline="\r\n")
    except Exception as exc:
        say(f"      creep: failed: {exc}")
        return None
    bad = [c["check"] for c in out["checks"] if not c["ok"]]
    say(f"      creep fitted to the monthly k2 and Q: {len(out['checks'])} checks, {len(bad)} failed ({out['computed']})")
    good = [s for s in out["scenarios"] if s["matches_tidal_set"]]
    for s in good:
        ms = out["measured"]
        say(f"      {s['label']}: yearly k2 {s['k2_yearly']:.4f} (measured {ms['k2_yearly'][0]:.4f}), yearly Q "
            f"{s['Q_yearly']:.0f} (measured {ms['Q_yearly'][0]:.0f} +/- {ms['Q_yearly'][1]:.0f})")
    return out


def step_soft_layer(live=True):
    """Last part of step 10: a soft layer with free size, rigidity and viscosity against the lag at
    3 and 6 years (T15g)."""
    from worldsim import moon_soft_layer
    try:
        out = moon_soft_layer.report(str(DATA), live=live)
        OUT.mkdir(exist_ok=True)
        (OUT / "moon_soft_layer.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8", newline="\r\n")
    except Exception as exc:
        say(f"      soft layer: failed: {exc}")
        return None
    bad = [c["check"] for c in out["checks"] if not c["ok"]]
    say(f"      soft layer freed (size, rigidity, viscosity): {len(out['checks'])} checks, {len(bad)} failed ({out['computed']})")
    fits = out["fits"]
    if fits:
        top = [f["top_km"] for f in fits]
        eta = [f["log10_eta_layer"] for f in fits]
        peak = [f["lag_peak_days"] for f in fits]
        say(f"      {len(fits)} fits also keep Q >= 74 at 3 years and >= 58 at 6 years: layer top {min(top):.0f}-{max(top):.0f} km, "
            f"viscosity 10^{min(eta):.1f}-10^{max(eta):.1f} Pa s, lag peak {min(peak):.0f}-{max(peak):.0f} days")
    return out


def step_lateral(live=True):
    """End of step 10: the nearside-farside difference in mantle rigidity that the measured k3 needs (T15f)."""
    from worldsim import moon_lateral
    try:
        out = moon_lateral.report(str(DATA), live=live)
        OUT.mkdir(exist_ok=True)
        (OUT / "moon_lateral.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8", newline="\r\n")
    except Exception as exc:
        say(f"      near and far side: failed: {exc}")
        return None
    bad = [c["check"] for c in out["checks"] if not c["ok"]]
    say(f"      near and far side (k3): {len(out['checks'])} checks, {len(bad)} failed ({out['computed']})")
    rows = out["interiors"]
    if rows:
        mu = [abs(r["mu11_for_measured_k3"]) for r in rows]
        sw = [r["nearside_farside_swing_pct"] for r in rows]
        say(f"      k3 {out['measured']['k3'][0]} needs a near side {min(sw):.2f}-{max(sw):.2f}% softer than the far side "
            f"(|mu11| {min(mu):.2f}-{max(mu):.2f}; Park et al. 2025: 2.74 +/- 1.3)")
    return out


# --- results page -------------------------------------------------------------

CSS = """
body{font:15px/1.5 system-ui,Segoe UI,sans-serif;max-width:980px;margin:2em auto;padding:0 1em;color:#1d1d1f}
h1{font-size:1.6em;margin-bottom:.2em} h2{margin-top:1.8em;border-bottom:1px solid #ddd;padding-bottom:.2em}
table{border-collapse:collapse;width:100%;margin:.6em 0} th,td{text-align:left;padding:.35em .6em;border-bottom:1px solid #eee;vertical-align:top}
th{background:#f6f6f7} .ok{color:#0a7f3f;font-weight:600} .warn{color:#a15c00;font-weight:600} .bad{color:#b00020;font-weight:600}
.muted{color:#666;font-size:.9em} code{background:#f3f3f3;padding:0 .3em;border-radius:3px}
@media(max-width:800px){
  table{display:block;max-width:100%;overflow-x:auto}
  pre{overflow-x:auto}
  a,code{overflow-wrap:anywhere}
  li>a{display:block;padding:.55em 0}
}
"""


def _row(cells, head=False):
    tag = "th" if head else "td"
    return "<tr>" + "".join(f"<{tag}>{c}</{tag}>" for c in cells) + "</tr>"


def _status(model, ref, tol_rel=None, band=None):
    if band is not None:
        lo, hi = band
        return '<span class="ok">inside band</span>' if lo <= ref <= hi else '<span class="warn">outside band</span>'
    rel = abs(model - ref) / abs(ref)
    if rel <= tol_rel:
        return f'<span class="ok">{rel * 100:.3f}% off</span>'
    return f'<span class="warn">{rel * 100:.3f}% off</span>'


def thermal_section(th):
    """HTML for the ground-temperature step (task T19)."""
    parts = ["<h2>Ground temperature, day and night</h2>"]
    if th is None:
        return parts + ["<p class='warn'>Not run.</p>"]
    parts.append("<p>One column of lunar soil heated by the Sun and by the Moon's interior, cooling to space: "
                 "NASA's Diviner team model (Hayne et al. 2017), every number from that paper. "
                 "Temperatures in kelvin (K); subtract 273 for degrees C.</p>")
    parts.append("<h3>Checks against measurements</h3><table>"
                 + _row(["Check", "Model", "Measured", "Difference", "Verdict", "Source"], True))
    for r in th["flat"]["rows"]:
        verdict = "<span class='ok'>within 5 K</span>" if r["ok"] else "<span class='warn'>outside 5 K</span>"
        parts.append(_row([html.escape(r["check"]), f"{r['model_k']:.1f} K", f"{r['published_k']:.0f} K",
                           f"{r['diff_k']:+.1f} K", verdict, html.escape(r["source"])]))
    parts.append("</table><p class='muted'>Apollo albedo from NASA's LOLA map the way the paper does it (0.49 x "
                 "LOLA brightness). The model's mean temperature climbs about 13 K in the top 5 mm of soil, so "
                 "the 'surface' Apollo numbers depend on exactly where they were measured; the deep ones agree. "
                 "Other settings for the Apollo runs:</p><table>"
                 + _row(["Site", "Settings", "Surface mean", "Deep mean"], True))
    for v in th["flat"]["apollo_variants"]:
        parts.append(_row([v["site"], html.escape(v["variant"]), f"{v['surface_k']:.1f} K",
                           f"{v['deep_k']:.1f} K at {v['depth_m']:.2f} m"]))
    parts.append("</table>")
    c = th.get("cr1")
    if c:
        parts.append(f"<h3>Connecting Ridge (CR1), {c['from_utc'][:4]} to {int(c['to_utc'][:4]) - 1}, "
                     "real dated Sun, hourly</h3>")
        parts.append(f"<p>Ground at {c['ground_m']:.0f} m on the ridge, its 20 m patch tilted {c['slope_deg']:.1f} deg; "
                     f"albedo {c['albedo']:.3f} from NASA's LOLA map; shadows from the ground-level horizon. "
                     "Below 1.5 m the temperature hardly moves during a day or a year, so the deep rows are "
                     "the steady values.</p>")
        for run in c["runs"][:2]:
            s = run["surface"]
            parts.append(f"<h4>{html.escape(run['label'])}</h4><table>"
                         + _row(["Depth", "Coldest", "Average", "Hottest"], True)
                         + _row(["Surface", f"{s['min']:.0f} K ({s['min_utc'][:10]})", f"{s['mean']:.0f} K",
                                 f"{s['max']:.0f} K ({s['max_utc'][:10]})"]))
            for d in run["depths"]:
                parts.append(_row([f"{d['depth_m']:g} m", f"{d['min']:.0f} K", f"{d['mean']:.0f} K", f"{d['max']:.0f} K"]))
            for d in run["deep"]:
                parts.append(_row([f"{d['depth_m']:g} m", "", f"{d['mean']:.0f} K (steady)", ""]))
            parts.append("</table>")
        parts.append("<h4>How much the answer moves with each uncertain input</h4><table>"
                     + _row(["Run", "Surface coldest / average / hottest", "1 m average", "3 m"], True))
        for run in c["runs"]:
            s = run["surface"]
            one = next(x for x in run["depths"] if x["depth_m"] == 1.0)
            three = next(x for x in run["deep"] if x["depth_m"] == 3.0)
            parts.append(_row([html.escape(run["label"]), f"{s['min']:.0f} / {s['mean']:.0f} / {s['max']:.0f} K",
                               f"{one['mean']:.0f} K", f"{three['mean']:.0f} K"]))
        parts.append("</table>")
    elif th.get("cr1_skipped"):
        parts.append(f"<p class='warn'>CR1 part not run: {html.escape(th['cr1_skipped'])}.</p>")
    dv = th.get("diviner")
    if dv:
        parts.append("<h3>CR1 against NASA Diviner measurements (2009 to 2019)</h3>"
                     f"<p>Diviner's bolometric temperature in its 240 m pixel on CR1, by season and Sun direction "
                     f"(3.75 deg bins), against the model over the same ground: {dv['patches']} patches of "
                     f"{dv['patch_m']:.0f} m, each with its own tilt and horizon. Diviner's footprint is wider than "
                     "its 240 m pixel, so the model is also shown averaged over the 3 x 3 pixels around it.</p><table>"
                     + _row(["Albedo law", "Model averaged over", "Model minus Diviner (mean)", "Scatter (rms)",
                             "Correlation", "Summer / winter difference"], True))
        for law, blocks in dv["centre"].items():
            for b in blocks:
                a, su, wi = (b["stats"].get(k, {}) for k in ("all", "sum", "win"))
                parts.append(_row([html.escape(law.replace("_", " ")), html.escape(b["model_area"]),
                                   f"{a.get('bias_k', 0):+.1f} K", f"{a.get('rms_k', 0):.1f} K",
                                   f"{a.get('corr', 0):.2f}",
                                   f"{su.get('bias_k', 0):+.1f} / {wi.get('bias_k', 0):+.1f} K"]))
        parts.append("</table>")
        px = [p for p in dv.get("pixels", []) if p["albedo_law"] == "constant_albedo"]
        if px:
            parts.append("<details><summary>Each of the 9 pixels on its own (constant albedo)</summary><table>"
                         + _row(["Pixel offset", "Diviner mean", "Model mean", "Difference", "rms", "Correlation"], True))
            for p in sorted(px, key=lambda q: (-q["dy_m"], q["dx_m"])):
                a = p["stats"].get("all", {})
                parts.append(_row([f"{p['dx_m']:+.0f} m E-W, {p['dy_m']:+.0f} m N-S (map)",
                                   f"{a.get('diviner_mean_k', 0):.0f} K", f"{a.get('model_mean_k', 0):.0f} K",
                                   f"{a.get('bias_k', 0):+.1f} K", f"{a.get('rms_k', 0):.1f} K", f"{a.get('corr', 0):.2f}"]))
            parts.append("</table></details>")
        parts.append("<p class='muted'>Constant albedo is what the same team uses for 3-D polar terrain "
                     "(Hayne et al. 2021); the paper's flat-ground albedo law, which climbs steeply at grazing "
                     "Sun, is far colder than Diviner here and is not used for the site. What is still left out: "
                     "sunlight and heat bounced off nearby slopes, roughness smaller than the 20 m map, and when "
                     "exactly Diviner looked (it is a 10-year average per bin).</p>")
    return parts


def radiation_section(rd):
    """HTML for the radiation step (task T20)."""
    parts = ["<h2>Radiation under regolith cover</h2>"]
    if rd is None:
        return parts + ["<p class='warn'>Not run.</p>"]
    f = lambda v, fmt: "" if v is None else format(v, fmt)
    lnd = rd["lnd_measured"]
    parts.append("<p>Doses come from a published Geant4 study (Matthiä and Berger 2024): a person in a suit "
                 "(0.5 g/cm²) on the lunar surface under a half dome of regolith, cosmic rays at solar minimum "
                 "(their strongest), and two large solar particle events. WorldSim runs no particle transport. "
                 "It converts shielding mass to cover thickness with piled regolith of "
                 f"{rd['placed_density_kg_m3'] / 1000:.1f} g/cm³ and with the natural soil profile. "
                 f"Chang'E 4 measured {lnd['charged_dose_equivalent_usv_h'][0]} ± {lnd['charged_dose_equivalent_usv_h'][1]} "
                 "µSv/h from charged particles in early 2019. The same model gives 64.7 µSv/h for that "
                 "thin-detector quantity.</p>")
    parts.append("<table>" + _row(["Piled cover", "Mass", "Same mass in natural ground",
                                   "Cosmic rays, effective (mSv/yr)", "Cosmic rays, whole body (mSv/yr)",
                                   "Upper model (mSv/yr)", "Days to 600 mSv", "Aug 1972 event, BFO (mGy-Eq)",
                                   "Oct 1989 event, BFO (approx.)"], True))
    for r in rd["cover"]:
        parts.append(_row([f"{r['cover_m'] * 100:g} cm", f"{r['g_cm2']:.1f} g/cm²",
                           f"{r['same_mass_natural_depth_m'] * 100:.0f} cm",
                           f(r["gcr_effective_msv_yr"], ".0f"), f(r["gcr_whole_body_msv_yr"], ".0f"),
                           f(r["gcr_whole_body_upper_msv_yr"], ".0f"), f(r["days_to_career_limit"], ".0f"),
                           f(r["spe_1972_bfo_mgy_eq"], ".1f"), f(r["spe_oct1989_bfo_mgy_eq_approx"], ".0f")]))
    parts.append("</table><p class='muted'>Blank cells lie outside the published range (effective dose 0–60 g/cm², "
                 "whole body 0–180 g/cm², events 0–20 g/cm²). The upper model column is 1.5 times the "
                 "whole-body value, because other recent models give 40–50% more. The 600 mSv career limit "
                 "is requirement V1 4030 of NASA-STD-3001 Volume 1 Revision C (2023). NASA computes that dose "
                 "with its own quality factor and body model, so the days are a comparison. At solar maximum "
                 f"cosmic-ray doses fall to about {rd['solar_max_over_min']:.2f} of these values.</p>")
    need = rd["spe_cover_needed"]
    lim = need["30-day BFO limit"]
    half = need["half the limit"]
    st = rd["stay_example"]
    parts.append(f"<p>Against NASA's 30-day limit for blood-forming organs (250 mGy-Eq), the August 1972 event needs "
                 f"{lim['aug1972_g_cm2']:.1f} g/cm² and NASA's October 1989 design event about "
                 f"{lim['oct1989_g_cm2_approx']:.0f} g/cm² ({lim['oct1989_placed_cm']:.1f} cm of piled regolith). "
                 f"Half the limit needs about {half['oct1989_g_cm2_approx']:.0f} g/cm² ({half['oct1989_placed_cm']:.1f} cm). "
                 f"Cosmic rays barely respond: a {st['days']}-day stay under {st['inside_cover_m']:g} m of piled regolith "
                 f"with {st['eva_hours_per_day']:g} h of suit time a day gives {st['dose_msv']:.0f} mSv "
                 f"(upper model {st['dose_upper_msv']:.0f} mSv), against {st['suit_only_msv']:.0f} mSv in a suit "
                 "the whole time.</p><table>" + _row(["Source check", "Value", "Expected", "Result"], True))
    for c in rd["checks"]:
        verdict = "<span class='ok'>consistent</span>" if c["ok"] else "<span class='warn'>inconsistent</span>"
        parts.append(_row([html.escape(c["check"]), html.escape(str(c["value"])), html.escape(str(c["expected"])), verdict]))
    parts.append("</table><p class='muted'>NASA's 1988 and 1991 transport results, which earlier lunar-base "
                 "studies used, are 8 to 23 times higher for the 1972 event than the 2024 calculation. "
                 "Neutrons dominate deep cover and their share differs most between models. These numbers "
                 "describe exposure for planning. They are not medical predictions.</p>")
    return parts


def _sig2(x):
    """Round to two significant figures for display."""
    return 0 if x == 0 else round(x, 1 - int(math.floor(math.log10(abs(x)))))


def _latlon(lat, lon):
    lon = (lon + 180.0) % 360.0 - 180.0
    return f"{abs(lat):.0f}° {'S' if lat < 0 else 'N'}, {abs(lon):.0f}° {'W' if lon < 0 else 'E'}"


def seismic_section(sd):
    """HTML for the moonquake step (task T21)."""
    parts = ["<h2>Moonquake loads</h2>"]
    if sd is None:
        return parts + ["<p class='warn'>Not run.</p>"]
    cat, cr1, ru, lg = sd["catalogue"], sd["cr1"], sd["ruiz_2022"], sd["lunar_gravity"]
    big = cat["largest"]
    parts.append(f"<p>Apollo's seismometers recorded {cat['events']} shallow moonquakes in {cat['years']:.0f} years, the "
                 "kind that matters for structures. From their published seismic moments the moment magnitudes run "
                 f"from {cat['mw_range'][0]:.1f} to {cat['mw_range'][1]:.1f} (largest {big['year']} day {big['day']}). "
                 f"The b value above Mw 3.1 is {cat['b_value']:.2f} ± {cat['b_sigma']:.2f}. All of them happened "
                 "hundreds to thousands of kilometres from a seismometer, so the strongest acceleration ever "
                 f"recorded from one was only {sd['apollo_recorded_pga_m_s2'][1]:.1e} m/s². WorldSim runs no "
                 "ground-motion simulation. Shaking levels come from published hazard studies.</p>")
    parts.append(f"<p>CR1 is {cr1['distance_to_pole_km']:.0f} km from the south pole. The one shallow moonquake "
                 f"located near it is N9 (1973 day 72), placed by Nakamura at {_latlon(*cr1['n9_epicentre_nakamura'])}, "
                 f"{cr1['n9_distance_km']:.0f} km from CR1; the next is "
                 f"{cr1['next_nearest_km']:.0f} km away. Watters et al. (2024) link N9 to the de Gerlache lobate scarp, "
                 f"{cr1['de_gerlache_scarp_km']:.0f} km from CR1. For a moonquake of Mw 5.3 there they predict strong to moderate "
                 "shaking out to at least 40 km and moderate to light shaking beyond 50 km, so CR1 lies in the outer part. "
                 f"N9's moment gives Mw {cr1['n9_mw_from_moment']:.1f}, but their scarp model needs about Mw 5.3: magnitude "
                 "scales for moonquakes differ by more than one unit.</p>")
    parts.append("<table>" + _row(["If moonquakes were spread evenly over the Moon", "Within 50 km of CR1",
                                   "Within 100 km of CR1"], True))
    for m in (4.0, 5.0):
        cells = [x for x in sd["uniform_moon_chance_cr1"] if x["mw_at_least"] == m]
        parts.append(_row([f"Mw {m:.0f} or larger"] + [f"about once per {_sig2(x['once_per_years']):,.0f} years" for x in cells]))
    parts.append("</table><p class='muted'>The even spread is the 1992 assumption. Faults like de Gerlache "
                 "concentrate moonquakes, so a site next to an active scarp can be far more exposed.</p>")
    parts.append(f"<p>The only published hazard calculation for a lunar site (Ruiz et al. 2022, Apollo 17 site next to the "
                 f"Lee-Lincoln scarp) gives a peak ground acceleration of {ru['pga_475yr_cm_s2'] / 100:.2f} m/s² for a "
                 f"475-year return period, {lg['ruiz_475yr_pga_over_g']:.2f} of lunar gravity, and up to "
                 f"{ru['pga_max_near_fault_cm_s2'] / 100:.1f} m/s² ({lg['ruiz_near_fault_pga_over_g']:.1f} lunar g) over the fault. "
                 "It uses ground-motion equations made for Earth. A regolith-covered sulfur-concrete habitat analysed "
                 "with those spectra (Patiño et al. 2023) lost global stability for return periods above 475 years.</p>")
    th = lg["sliding_threshold_m_s2"]
    parts.append("<p>At lunar gravity, unanchored equipment starts to slide at " +
                 ", ".join(f"{v:.2f} m/s² (friction {k})" for k, v in th.items()) +
                 ". The 475-year shaking above exceeds all of them, so anything that must not move needs anchors.</p>")
    sl = [r for r in sd["slopes"] if r["depth_m"] == 1.0]
    if sl:
        parts.append("<table>" + _row(["Regolith slope, 1 m slab: yield acceleration (fraction of lunar g)"]
                                      + [f"{d}°" for d in sl[0]["slopes_deg"]], True))
        names = {"reference": "NASA reference soil", "low": "Weak soil (c 0.43 kPa, 30°)",
                 "watters": "Watters 2024 (0.1 kPa, 30°)"}
        for r in sl:
            parts.append(_row([names[r["profile"]]] + ["fails" if k <= 0 else f"{k:.2f}" for k in r["yield_k"]]))
        parts.append("</table>")
    parts.append("<table>" + _row(["Source check", "Value", "Expected", "Result"], True))
    for c in sd["checks"]:
        verdict = "<span class='ok'>consistent</span>" if c["ok"] else "<span class='warn'>inconsistent</span>"
        parts.append(_row([html.escape(c["check"]), html.escape(str(c["value"])), html.escape(str(c["expected"])), verdict]))
    parts.append("</table><p class='muted'>The 1992 paper's recurrence equation and its own one-in-400-years statement "
                 "disagree by a factor of six. The 2024 south-pole paper could not be read in full, so its numbers come "
                 "from its abstract and press summaries.</p>")
    return parts


def _vs_avg(rho, avg=2550.0):
    return "close to" if abs(rho - avg) < 100 else ("below" if rho < avg else "above")


def gravity_section(gd):
    """HTML for the local-gravity step (task T22)."""
    parts = ["<h2>Local gravity at CR1</h2>"]
    if gd is None:
        return parts + ["<p class='warn'>Not run.</p>"]
    c, mp = gd["cr1"], gd.get("maps") or {}
    src = "this run" if gd["computed"] == "this run" else "the stored evidence (NASA's model file is not on this computer)"
    parts.append(f"<p>NASA's GRAIL gravity model GRGM1200L (degree {gd['model']['nmax']}, details down to about 4.5 km) "
                 f"summed at the CR1 ground, {c['ground_m']:.0f} m above LOLA's 1737.4 km sphere; numbers from {src}. "
                 f"Gravity there is <b>{c['g_m_s2']:.5f} m/s²</b>, {abs(c['vs_mean_surface_pct']):.2f}% "
                 f"{'below' if c['vs_mean_surface_pct'] < 0 else 'above'} the mean surface value "
                 f"{gd['mean_surface_g_m_s2']:.5f} m/s². The height alone would give {c['point_mass_g_m_s2']:.5f}; the "
                 f"surrounding rock adds {c['disturbance_mgal']:.0f} mGal (1 mGal = 0.00001 m/s²). Going up, gravity drops "
                 f"{abs(c['vertical_gradient_mgal_per_m']):.3f} mGal per metre, against "
                 f"{abs(c['free_air_gradient_uniform_mgal_per_m']):.3f} for a uniform Moon.</p>")
    side = "east" if c["pull_from_pole_direction_deg"] < 0 else "west"
    parts.append(f"<p>A plumb line at CR1 hangs <b>{c['deflection_arcsec']:.0f} arcseconds</b> "
                 f"({c['deflection_arcsec'] / 3600:.3f}°) off the direction to the Moon's centre, pulled toward azimuth "
                 f"{c['pull_azimuth_deg']:.0f}° ({abs(c['pull_from_pole_direction_deg']):.0f}° {side} of the direction to "
                 f"the pole). That is {c['tilt_mm_per_100m'] / 10:.1f} cm per 100 m between a floor levelled by "
                 f"spirit level and one levelled on LOLA heights. Leaving out the 0.6 km offset between the frames of "
                 f"LOLA and GRAIL would change it by {abs(gd['frame_check']['deflection_change_arcsec']):.0f} arcseconds, "
                 "so the rotation is applied.</p>")
    if mp:
        parts.append("<table>" + _row(["Around CR1", "Ground height", "Gravity", "Plumb line off centre",
                                       "Level surface vs LOLA sphere"], True))
        for key, label in (("base", "Base footprint"), ("area", "Surrounding area")):
            if key not in mp:
                continue
            sm = mp[key]["summary"]
            w = 2 * mp[key]["half_width_m"] / 1000
            parts.append(_row([f"{label}, {w:.0f} × {w:.0f} km ({sm['points']} points, {mp[key]['spacing_m']:.0f} m apart)",
                               f"{sm['ground_m'][0]:.0f} to {sm['ground_m'][1]:.0f} m",
                               f"{sm['g_min']:.5f} to {sm['g_max']:.5f} m/s² ({sm['g_range_mgal']:.0f} mGal)",
                               f"{sm['deflection_min_arcsec']:.0f} to {sm['deflection_max_arcsec']:.0f} arcsec",
                               f"{sm['level_rise_m'][0]:+.2f} to {sm['level_rise_m'][1]:+.2f} m"]))
        parts.append("</table>")
        b, a = mp["base"]["summary"], mp["area"]["summary"]
        parts.append(f"<p>Liquids follow the level surface, not LOLA heights. The level surface through CR1 departs from "
                     f"LOLA's sphere by up to {max(map(abs, b['level_rise_m'])):.1f} m within 2 km and "
                     f"{max(map(abs, a['level_rise_m'])):.0f} m within 10 km, so pipes, tanks and drainage longer than a few "
                     "hundred metres should be laid out on level heights (outputs/gravity.json has every point). "
                     f"The three NASA models agree on that surface within {gd['model_spread']['area']['level_rise_spread_m'] * 100:.0f} cm. "
                     f"Ground gravity at {a['below_reference_sphere']} of the {a['points']} area points (deep in the craters, "
                     "below the model's 1738 km reference sphere) is less certain.</p>")
    t = gd.get("terrain")
    if t and mp:
        f, bc, tc = t["density_fit"], t["band_check"], t["cr1"]
        parts.append(f"<h3>Adding the terrain GRAIL cannot see</h3><p>Hills, ridges and crater walls smaller than "
                     "about 4.5 km are missing from the GRAIL model. They are added here from NASA's LOLA 20 m and 80 m "
                     "maps as the rock between the real ground and a smoothed copy that keeps only what GRAIL resolves "
                     f"(residual terrain method). CR1 stands {tc['ground_above_smoothed_m']:.0f} m above that smoothed "
                     f"ground. The rock density comes from GRAIL itself: in the band of degrees {f['degrees'][0]}-{f['degrees'][1]}, "
                     f"where GRAIL is sharp, terrain gravity matches GRAIL with correlation {f['correlation']:.2f} when the "
                     f"rock weighs {f['density_kg_m3']:,.0f} kg/m³ ({_vs_avg(f['density_kg_m3'])} the 2,550 GRAIL average for "
                     f"the highlands). Next to GRAIL's cutoff, degrees {bc['degrees'][0]}-{bc['degrees'][1]}, the correlation "
                     f"is still {bc['correlation']:.2f} and GRAIL carries {100 * bc['slope']:.0f}% of the terrain's pull, "
                     "which fits the damping of the model's finest degrees.</p>")
        rows = [("Gravity at CR1", f"{c['g_m_s2']:.5f} m/s²", f"{tc['g_m_s2']:.5f} m/s² ({tc['terrain_adds_mgal']:+.0f} mGal)"),
                ("Plumb line at CR1", f"{c['deflection_arcsec']:.0f} arcsec toward {c['pull_azimuth_deg']:.0f}°",
                 f"{tc['deflection_arcsec']:.0f} arcsec toward {tc['pull_azimuth_deg']:.0f}°"),
                ("Change with height at CR1", f"{c['vertical_gradient_mgal_per_m']:.3f} mGal per metre",
                 f"{tc['vertical_gradient_first_10m_mgal_per_m']:.3f} mGal per metre (first 10 m up)")]
        for key, label in (("base", "base footprint"), ("area", "surrounding area")):
            sm, tm = mp[key]["summary"], t["maps"][key]
            rows.append((f"Gravity, {label}", f"{sm['g_min']:.5f} to {sm['g_max']:.5f}", f"{tm['g_min']:.5f} to {tm['g_max']:.5f}"))
            rows.append((f"Plumb line, {label}", f"{sm['deflection_min_arcsec']:.0f} to {sm['deflection_max_arcsec']:.0f} arcsec",
                         f"{tm['deflection_min_arcsec']:.0f} to {tm['deflection_max_arcsec']:.0f} arcsec"))
            rows.append((f"Level surface vs LOLA sphere, {label}", f"{sm['level_rise_m'][0]:+.2f} to {sm['level_rise_m'][1]:+.2f} m",
                         f"{tm['level_rise_m'][0]:+.2f} to {tm['level_rise_m'][1]:+.2f} m"))
        parts.append("<table>" + _row(["", "GRAIL alone", "With the finer terrain (use this)"], True)
                     + "".join(_row(list(r)) for r in rows) + "</table>")
        sens = t["sensitivity"]
        parts.append("<p class='muted'>Other choices at CR1: " + "; ".join(
            f"cutoff degree {x['cutoff_degree']}, {x['density_kg_m3']:,.0f} kg/m³: {x['g_m_s2']:.5f} m/s², "
            f"{x['deflection_arcsec']:.0f} arcsec" for x in sens)
                     + f". These choices move CR1's gravity by up to {max(abs(x['g_m_s2'] - tc['g_m_s2']) for x in sens) / 1e-5:.0f} mGal "
                     f"and its plumb line by up to {max(abs(x['deflection_arcsec'] - tc['deflection_arcsec']) for x in sens):.0f} arcseconds.</p>")
    parts.append("<table>" + _row(["NASA model", "Gravity at CR1", "Plumb line", "Pull toward", "Formal error (diagonal)"], True))
    for name, m in gd["models"].items():
        fs = m.get("formal_sigma")
        err = f"{fs['g_mgal']:.0f} mGal, {fs['deflection_arcsec']:.0f} arcsec" if fs else "not published"
        parts.append(_row([f"{html.escape(name.replace('_', ' '))} <span class='muted'>({html.escape(m['note'])})</span>",
                           f"{m['g_m_s2']:.6f} m/s²", f"{m['deflection_arcsec']:.1f} arcsec", f"{m['pull_azimuth_deg']:.0f}°", err]))
    parts.append("</table><p class='muted'>All three come from the same GRAIL data, so their close agreement is not the "
                 "whole uncertainty. The formal errors are larger because the finest scales lean on each model's smoothing "
                 "constraint. Use the formal errors as the conservative band.</p>")
    parts.append("<table>" + _row(["Model detail kept (degree)"] + [str(x["nmax"]) for x in gd["convergence"]], True))
    parts.append(_row(["Gravity at CR1, m/s²"] + [f"{x['g_m_s2']:.5f}" for x in gd["convergence"]]))
    parts.append(_row(["Plumb line, arcsec"] + [f"{x['deflection_arcsec']:.0f}" for x in gd["convergence"]]))
    parts.append("</table><p class='muted'>The plumb line still changes with the model's finest degrees, which is why "
                 "the terrain finer than the model is added above.</p>")
    td = gd.get("tides")
    if td:
        e, s = td["earth"], td["sun"]
        parts.append(f"<p>Tides, {td['years'][0]}-{td['years'][1] - 1} (JPL DE421): seen from CR1, Earth stays between "
                     f"{e['elevation_deg'][0]:.1f}° and {e['elevation_deg'][1]:.1f}° elevation, at "
                     f"{e['distance_km'][0]:,.0f} to {e['distance_km'][1]:,.0f} km. Its tide adds "
                     f"{-e['up_max_m_s2'] / 1e-5:.1f} to {-e['up_min_m_s2'] / 1e-5:.1f} mGal to gravity and tilts the vertical "
                     f"by up to {e['tilt_max_arcsec']:.2f} arcseconds. The Sun's tide is "
                     f"{e['up_mean_m_s2'] / s['up_mean_m_s2']:.0f} times smaller. Both are negligible for structures and "
                     "matter only for precision instruments.</p>")
    else:
        parts.append("<p class='muted'>Tides need the JPL files fetched in step 3.</p>")
    parts.append("<table>" + _row(["Check", "Value", "Expected", "Result"], True))
    for ch in gd["checks"]:
        verdict = "<span class='ok'>passed</span>" if ch["ok"] else "<span class='bad'>failed</span>"
        note = f"<br><span class='muted'>{html.escape(ch['note'])}</span>" if ch.get("note") else ""
        parts.append(_row([html.escape(ch["check"]) + note, html.escape(str(ch["value"])),
                           html.escape(str(ch["expected"])), verdict]))
    parts.append("</table><ul class='muted'>" + "".join(f"<li>{html.escape(x)}</li>" for x in gd["limits"]) + "</ul>")
    return parts


def love_section(ld):
    """HTML for the tidal Love number step (task T15c)."""
    parts = ["<h2>The Moon's tidal stretch and the interior models</h2>"]
    if ld is None:
        return parts + ["<p class='warn'>Not run.</p>"]
    ms = ld["measured"]
    sc = ld["scenarios"]
    ks = [x["k2_at_1738km"] for x in sc]
    parts.append("<p>Earth's tide stretches the Moon. GRAIL measures the extra gravity this adds (Love number k2) and "
                 "LOLA how far the ground rises (h2). Mass and moment of inertia only say where the mass sits; k2 and h2 "
                 "say how stiff the inside is. Each interior model keeps its own densities and takes its stiffness from "
                 "the seismic model VPREMOON (Garcia et al. 2011) at the same depth. These are elastic values, for rock "
                 "that does not creep; over a month real rock creeps a little and stretches more. Numbers from "
                 f"{html.escape(ld['computed'])}.</p>")
    parts.append("<table>" + _row(["Model", "Elastic k2 (at 1738 km)", "vs measured monthly k2", "h2", "vs measured h2"], True))
    for x in sc:
        extra = ""
        if x.get("mantle_density_kg_m3"):
            extra = f" <span class='muted'>(mantle {x['mantle_density_kg_m3'][0]:,.0f} to {x['mantle_density_kg_m3'][1]:,.0f} kg/m³)</span>"
        parts.append(_row([html.escape(x["model"]) + extra, f"{x['k2_at_1738km']:.5f}", f"{x['k2_vs_monthly_pct']:+.1f}%",
                           f"{x['h2']:.4f}", f"{x['h2_vs_measured_sigma']:+.1f} σ"]))
    parts.append(_row(["<b>Measured</b>", f"{ms['k2_monthly_at_1738km']:.5f} ± {ms['k2_sigma']:.5f} (GRAIL, monthly)", "",
                       f"{ms['h2']:.4f} ± {ms['h2_sigma']:.4f} (LOLA)", ""]) + "</table>")
    sv = ld["sensitivity"]
    bl = sv["basal_layer"]
    sm = sv["slower_mantle"]
    parts.append(f"<p>All models are {abs(max(x['k2_vs_monthly_pct'] for x in sc)):.0f}–{abs(min(x['k2_vs_monthly_pct'] for x in sc)):.0f}% "
                 "stiffer than the measured monthly k2, and their h2 agrees with LOLA within its error. The density models "
                 f"differ from each other by only {100 * (max(ks) / min(ks) - 1):.1f}% in k2, so the tide cannot tell them apart; it "
                 "tests the stiffness instead. In the weber2011 model a soft layer at the base of the mantle "
                 f"({bl[0]['r_in_km']:.0f}–{bl[0]['r_out_km']:.0f} km from the centre) with the rigidities proposed in the literature "
                 + ", ".join(f"{b['shear_modulus_gpa']:.0f} GPa gives k2 {b['k2_at_1738km']:.5f}" for b in bl)
                 + f"; shear waves {abs(sm[0]['vs_change_pct']):.0f}% slower everywhere give {sm[0]['k2_at_1738km']:.5f}, and "
                 f"{abs(sv['vs_change_to_match_monthly_pct']):.0f}% slower match the monthly value. Published interior models "
                 "that fit the tides with creep have an elastic k2 of "
                 f"{ms['k2_elastic_range_of_fitted_models'][0]}–{ms['k2_elastic_range_of_fitted_models'][1]} (Walterová et al. 2023), "
                 f"which includes every model here. Weber et al. (2011) give {ld['comparison']['weber2011_elastic_k2_published']} for "
                 "their own seismic model, which has a slower partial-melt layer.</p>")
    parts.append("<table>" + _row(["Check", "Value", "Expected", "Result"], True))
    for ch in ld["checks"]:
        verdict = "<span class='ok'>passed</span>" if ch["ok"] else "<span class='bad'>failed</span>"
        note = f"<br><span class='muted'>{html.escape(ch['note'])}</span>" if ch.get("note") else ""
        parts.append(_row([html.escape(ch["check"]) + note, html.escape(str(ch["value"])),
                           html.escape(str(ch["expected"])), verdict]))
    parts.append("</table><ul class='muted'>" + "".join(f"<li>{html.escape(x)}</li>" for x in ld["limits"]) + "</ul>")
    return parts


def creep_section(cd):
    """HTML for creep and the tidal lag (task T15d)."""
    parts = ["<h2>Creep: the Moon's tidal lag</h2>"]
    if cd is None:
        return parts + ["<p class='warn'>Not run.</p>"]
    ms = cd["measured"]
    parts.append("<p>Over a month lunar rock also creeps, so the Moon stretches more than the elastic values above and "
                 "the tide lags behind Earth's pull. The lag is given as the tidal quality factor Q: the smaller Q, the "
                 "larger the lag. GRAIL and LRO tracking measure k2 and Q for the monthly and the yearly tide (Goossens et "
                 "al. 2024); lunar laser ranging measures Q at several periods (Williams and Boggs 2015). Each fit below "
                 f"gives the mantle a creep law and sets its free numbers so the model matches the monthly k2 {ms['k2_monthly'][0]} "
                 f"and Q {ms['Q_monthly'][0]}. The yearly tide, the lag at 3 and 6 years, h2 and k3 are then predictions. "
                 f"Numbers from {html.escape(cd['computed'])}.</p>")
    parts.append("<table>" + _row(["Interior", "alpha", "Viscosity (Pa s)", "Yearly k2", "Yearly Q",
                                   "Q at 3 / 6 years", "h2", "k3"], True))

    def mark(sig):
        return f"<span class='{'ok' if abs(sig) <= 2 else 'warn'}'>{sig:+.1f} σ</span>"
    for s in cd["scenarios"]:
        p = s["params"]
        visc = f"mantle 10^{p['log10_eta_mantle']:.1f}"
        if p.get("log10_eta_basal") is not None:
            visc += f", layer {10 ** p['log10_eta_basal']:.1e}"
        lb = s["lower_bounds_met"]
        bounds = (f"{s['Q_3_years']:.0f} / {s['Q_6_years']:.0f} "
                  + ("<span class='ok'>above bounds</span>" if all(lb.values()) else "<span class='warn'>below bounds</span>"))
        parts.append(_row([html.escape(s["label"]), f"{p['alpha']:.2f}", visc,
                           f"{s['k2_yearly']:.5f} {mark(s['sigma']['k2_yearly'])}",
                           f"{s['Q_yearly']:.0f} {mark(s['sigma']['Q_yearly'])}", bounds,
                           f"{s['h2']:.4f} {mark(s['sigma']['h2'])}", f"{s['k3']:.4f}"]))
    parts.append(_row(["<b>Measured</b>", "", "", f"{ms['k2_yearly'][0]:.5f} ± {ms['k2_yearly'][1]:.5f} (tracking)",
                       f"{ms['Q_yearly'][0]:.0f} ± {ms['Q_yearly'][1]:.0f} (tracking), {ms['llr_Q_yearly'][0]:.0f} ± "
                       f"{ms['llr_Q_yearly'][1]:.0f} (laser ranging)",
                       f"at least {ms['Q_lower_bounds_years'][0][1]:.0f} / {ms['Q_lower_bounds_years'][1][1]:.0f}",
                       f"{ms['h2'][0]:.4f} ± {ms['h2'][1]:.4f}", f"{ms['k3_park_2025'][0]} ± {ms['k3_park_2025'][1]}"]) + "</table>")
    parts.append("<ul>" + "".join(f"<li>{html.escape(x)}</li>" for x in cd["findings"]) + "</ul>")
    best = next((s for s in cd["scenarios"] if s["matches_tidal_set"]), None)
    if best:
        parts.append(f"<p>k2 and Q against period for {html.escape(best['label'])}:</p><table>"
                     + _row(["Period", "Days", "k2 (real part)", "Q", "k2/Q"], True)
                     + "".join(_row([html.escape(r["period"]), f"{r['days']:.1f}", f"{r['k2_real']:.5f}", f"{r['Q']:.1f}",
                                     f"{r['k2_over_Q']:.2e}"]) for r in best["spectrum"]) + "</table>")
    parts.append("<table>" + _row(["Check", "Value", "Expected", "Result"], True))
    for ch in cd["checks"]:
        verdict = "<span class='ok'>passed</span>" if ch["ok"] else "<span class='bad'>failed</span>"
        note = f"<br><span class='muted'>{html.escape(ch['note'])}</span>" if ch.get("note") else ""
        parts.append(_row([html.escape(ch["check"]) + note, html.escape(str(ch["value"])),
                           html.escape(str(ch["expected"])), verdict]))
    parts.append("</table><ul class='muted'>" + "".join(f"<li>{html.escape(x)}</li>" for x in cd["limits"]) + "</ul>")
    return parts


def soft_layer_section(sd):
    """HTML for the soft layer with free size, rigidity and viscosity (task T15g)."""
    parts = ["<h2>The lag over years: a soft layer above the core</h2>"]
    if sd is None:
        return parts + ["<p class='warn'>Not run.</p>"]
    ms = sd["measured"]
    b3, b6 = ms["Q_lower_bounds_years"][0][1], ms["Q_lower_bounds_years"][1][1]
    parts.append("<p>Laser ranging also finds that the lag stays small over years: Q at least "
                 f"{b3:.0f} at 3 years and {b6:.0f} at 6 years (Williams and Boggs 2015). None of the creep fits above "
                 "meets that. Here the soft layer above the core gets a free top, a free rigidity and its own viscosity, "
                 "as in Walterova et al. (2023) and Goossens et al. (2024), and every combination on a grid is fitted to "
                 "the monthly k2 and Q again. A fit passes when it also matches the yearly tide and h2 (within 2 sigma) "
                 f"and keeps Q above both bounds. Numbers from {html.escape(sd['computed'])}.</p>")
    parts.append("<table>" + _row(["Interior", "Fits", "Match yearly tide and h2", "Above both bounds", "Both",
                                   "Layer top (km)", "Rigidity (GPa)", "Viscosity (Pa s)", "Lag peak (days)"], True))
    for m in sd["per_model"]:
        parts.append(_row([html.escape(m["model"]), m["fits"], m["match_yearly_tide_and_h2"], m["meet_bounds"],
                           f"<b>{m['both']}</b>", m["top_km"], m["mu_gpa"], f"10^{m['log10_eta_layer']}" if m["both"] else "",
                           m["lag_peak_days"] if m["both"] else ""]))
    parts.append("</table>")
    if sd["fits"]:
        parts.append("<table>" + _row(["Interior", "Layer top (km)", "Rigidity (GPa)", "alpha", "Layer viscosity",
                                       "Mantle Q at a month", "Lag peak (days)", "Yearly k2", "Yearly Q", "Q at 3 / 6 years",
                                       "h2"], True))
        for f in sd["fits"]:
            parts.append(_row([html.escape(f["model"]), f"{f['top_km']:.1f}", f"{f['mu_gpa']:.0f}", f"{f['alpha']:.2f}",
                               f"{10 ** f['log10_eta_layer']:.1e}", f"{f['mantle_Q_month']:.0f}", f"{f['lag_peak_days']:.0f}",
                               f"{f['k2_yearly']:.5f}", f"{f['Q_yearly']:.0f}", f"{f['Q_3_years']:.0f} / {f['Q_6_years']:.0f}",
                               f"{f['h2']:.4f}"]))
        parts.append(_row(["<b>Measured</b>", "", "", "", "", "", "", f"{ms['k2_yearly'][0]:.5f} ± {ms['k2_yearly'][1]:.5f}",
                           f"{ms['Q_yearly'][0]:.0f} ± {ms['Q_yearly'][1]:.0f}", f"at least {b3:.0f} / {b6:.0f}",
                           f"{ms['h2'][0]:.4f} ± {ms['h2'][1]:.4f}"]) + "</table>")
    parts.append("<ul>" + "".join(f"<li>{html.escape(x)}</li>" for x in sd["findings"]) + "</ul>")
    parts.append("<table>" + _row(["Check", "Value", "Expected", "Result"], True))
    for ch in sd["checks"]:
        verdict = "<span class='ok'>passed</span>" if ch["ok"] else "<span class='bad'>failed</span>"
        note = f"<br><span class='muted'>{html.escape(ch['note'])}</span>" if ch.get("note") else ""
        parts.append(_row([html.escape(ch["check"]) + note, html.escape(str(ch["value"])),
                           html.escape(str(ch["expected"])), verdict]))
    parts.append("</table><ul class='muted'>" + "".join(f"<li>{html.escape(x)}</li>" for x in sd["limits"]) + "</ul>")
    return parts


def lateral_section(ld):
    """HTML for the nearside-farside difference and k3 (task T15f)."""
    parts = ["<h2>Near side and far side: the degree-3 tide</h2>"]
    if ld is None:
        return parts + ["<p class='warn'>Not run.</p>"]
    ms = ld["measured"]
    parts.append("<p>GRAIL's newest degree-3 Love number, k3 = "
                 f"{ms['k3'][0]} ± {ms['k3'][1]} (Park et al. 2025), is far above what any layered Moon gives. Park et al. "
                 "explain it by a mantle a few percent softer on the near side than on the far side: Earth's much stronger "
                 "degree-2 tide then raises degree-3 gravity in step with the degree-3 tide. Here that coupling is computed "
                 "by first-order perturbation theory on each layered interior, with Earth's tide over the GRAIL mapping "
                 f"from JPL's DE421 ephemeris. Numbers from {html.escape(ld['computed'])}.</p>")
    parts.append("<table>" + _row(["Interior", "Layered k3", "k3 per % mu11", "mu11 for the measured k3",
                                   "Near minus far side", "Hemisphere step", "Warmer near side",
                                   "k3 by order 0 / 1 / 2 / 3"], True))
    for r in ld["interiors"]:
        by = r["k3_by_order_at_fit"]
        parts.append(_row([html.escape(r["interior"]), f"{r['k3_layered']:.5f}", f"{r['k3_per_percent_mu11']:.5f}",
                           f"{r['mu11_for_measured_k3']:.2f}", f"{r['nearside_farside_swing_pct']:.2f}% softer",
                           f"{abs(r['hemisphere_step_pct']):.2f}%", f"{r['temperature_difference_k']:.0f} K",
                           " / ".join(f"{by[str(m)]:.4f}" for m in range(4))]))
    kb = ms["k3_by_order"]
    parts.append(_row(["<b>Measured / Park et al. (2025)</b>", f"{ms['park_layered_k3']} (their layered model)", "",
                       f"|mu11| {ms['park_mu11_pct'][0]} ± {ms['park_mu11_pct'][1]} (3 sigma)", "", "",
                       f"{ms['park_temperature_k'][0]:.0f}-{ms['park_temperature_k'][1]:.0f} K",
                       " / ".join(f"{kb[str(m)][0]:.4f}" for m in range(4))]) + "</table>")
    parts.append("<ul>" + "".join(f"<li>{html.escape(x)}</li>" for x in ld["findings"]) + "</ul>")
    parts.append("<table>" + _row(["Check", "Value", "Expected", "Result"], True))
    for ch in ld["checks"]:
        verdict = "<span class='ok'>passed</span>" if ch["ok"] else "<span class='bad'>failed</span>"
        note = f"<br><span class='muted'>{html.escape(ch['note'])}</span>" if ch.get("note") else ""
        parts.append(_row([html.escape(ch["check"]) + note, html.escape(str(ch["value"])),
                           html.escape(str(ch["expected"])), verdict]))
    parts.append("</table><ul class='muted'>" + "".join(f"<li>{html.escape(x)}</li>" for x in ld["limits"]) + "</ul>")
    return parts


def build_page(tests, model, sun, reg=None, thermal=None, radiation=None, seismic=None, gravity=None, love=None,
               creep=None, soft=None, lateral=None):
    from worldsim.constants import (GM_EARTH_M3_S2, GM_MOON_M3_S2, M_MOON_KG, R_MOON_M,
                                    surface_gravity_from_gm, moon_i_mr2_grail_at)
    e, m, s = model["earth"], model["moon"], model["earth_moon_system"]
    ind = m["independent_check_T15"]
    g_ref, g_sig = surface_gravity_from_gm(GM_MOON_M3_S2, R_MOON_M, 1e6, 100.0)
    parts = [f"<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'><title>Jericho WorldSim results</title>"
             f"<style>{CSS}</style></head><body>",
             f"<h1>Jericho WorldSim</h1><div class='muted'>version {html.escape(model['worldsim_version'])}, "
             f"run {datetime.datetime.now():%Y-%m-%d %H:%M}</div>"]
    ok = not tests["failed"]
    parts.append(f"<h2>Tests</h2><p class='{'ok' if ok else 'bad'}'>{tests['ran']} run, "
                 f"{len(tests['failed'])} failed, {tests['skipped']} skipped</p>")
    if not ok:
        parts.append("<pre>" + html.escape(tests["log"][-6000:]) + "</pre>")

    audit = model["lunar_audit"]
    parts.append(f"<h2>Moon interior</h2><p><a href='Moon.html'>Explore all {audit['cases']} lunar models</a>"
                 f" · <a href='Surface.html'>Explore the LOLA surface</a> · <a href='Crust.html'>Compare four GRAIL crust maps</a> · {audit['t15']['rows']} supplied T15 scenarios reproduced.</p>"
                 "<p>The alternative mantles fit mass and solid inertia by construction. The main simulation "
                 "retains the original mass-fitted Moon. Both GRAIL comparisons exclude the fluid core. "
                 "The input ranges used below include assumed spreads.</p><table>")
    parts.append(_row(["Quantity", "Model", "Reference", "Check"], True))
    parts.append(_row(["Mass", f"{m['solid_mass_kg']:.5e} kg", f"{M_MOON_KG:.5e} kg (JPL GM / CODATA G)",
                       "<span class='muted'>fitted to this (mantle density solved)</span>"]))
    lo, _, hi = ind["mass_ratio_band_95"]
    parts.append(_row(["Mass, unfitted scaffold", f"{ind['mass_ratio_to_gm_over_g']:.4f} x GM/G",
                       f"model 95% band {lo:.4f} to {hi:.4f}", _status(0, 1.0, band=(lo, hi))]))
    parts.append(_row(["Surface gravity", f"{m['surface_gravity_m_s2']:.5f} m/s2",
                       f"{g_ref:.5f} +/- {g_sig:.5f} (GM/R2)", _status(m['surface_gravity_m_s2'], g_ref, 2e-4)]))
    gi = moon_i_mr2_grail_at(R_MOON_M)
    parts.append(_row(["Solid Is/MR², mass-fitted model", f"{m['solid_I_over_MR2']:.5f}", f"{gi:.5f} +/- 0.000012 (GRAIL)",
                       _status(m['solid_I_over_MR2'], gi, 1e-4) + " <span class='muted'>(task T15b)</span>"]))
    lo, _, hi = ind["i_mr2_band_95"]
    parts.append(_row(["Solid Is/MR², unfitted scaffold", f"{ind['i_mr2_using_measured_mass']:.5f}", f"GRAIL {gi:.5f}",
                       _status(0, gi, band=(lo, hi))]))
    parts.append(_row(["Mantle density (solved)", f"{m['mantle_density_kg_m3']:.1f} kg/m3", "not measured directly", ""]))
    parts.append(_row(["Central pressure", f"{m['central_pressure_GPa']:.2f} GPa", "no direct measurement", ""]))
    parts.append("</table>")

    parts.append("<h2>Earth</h2><table>")
    parts.append(_row(["Quantity", "Model", "Reference", "Check"], True))
    parts.append(_row(["Mass", f"{e['solid_mass_kg']:.4e} kg", f"{GM_EARTH_M3_S2 / 6.6743e-11:.4e} kg (GM/G)",
                       _status(e['solid_mass_kg'], GM_EARTH_M3_S2 / 6.6743e-11, 1e-3)]))
    parts.append(_row(["Central pressure", f"{e['central_pressure_GPa']:.1f} GPa", "363.85 GPa (PREM)",
                       _status(e['central_pressure_GPa'], 363.85, 5e-3)]))
    parts.append(_row(["C/MR2", f"{e['c_over_mr2']:.4f}", "0.3307", _status(e['c_over_mr2'], 0.3307, 1e-3)]))
    parts.append("</table>")

    parts.append("<h2>Earth-Moon system</h2><table>")
    parts.append(_row(["Barycentre from Earth centre", f"{s['barycenter_from_earth_centre_km']:.0f} km"]))
    parts.append(_row(["Two-body orbital period", f"{s['orbital_period_days']:.2f} days "
                       "<span class='muted'>(27.32 d sidereal observed; Sun's pull not modelled yet, T11)</span>"]))
    parts.append("</table>")

    parts.append("<h2>South-pole sunlight: Connecting Ridge</h2>")
    if sun is None:
        parts.append("<p class='warn'>Sunlight calculation skipped or terrain unavailable for this run.</p>")
    else:
        parts.append("<table>" + _row(["Point", "Height", "Years", "Model", "Published", "Difference", "Source"], True))
        for r in sun["rows"]:
            parts.append(_row([r["site"], f"{r['observer_m']:.0f} m", r["years"], f"{r['model_pct']:.2f}%",
                               f"{r['published_pct']:.2f}%", f"{r['diff_points']:+.2f} pts", html.escape(r["source"])]))
        parts.append("</table>")
        parts.append(f"<p class='muted'>Main terrain: {html.escape(sun['main_terrain'])}</p>")
        heights = sorted({v["observer_m"] for v in sun["variants"]})
        parts.append("<h3>Sunlight vs mast height on every terrain map (percent of time lit, 20 years)</h3><table>"
                     + _row(["Terrain", "Point"] + [f"{h:.0f} m" for h in heights], True))
        seen = []
        for v in sun["variants"]:
            key = (v["terrain"], v["point"])
            if key in seen:
                continue
            seen.append(key)
            vals = {w["observer_m"]: w["model_pct"] for w in sun["variants"]
                    if (w["terrain"], w["point"]) == key}
            parts.append(_row([html.escape(v["terrain_label"]), v["point"]]
                              + [f"{vals[h]:.1f}%" for h in heights]))
        parts.append("</table><p class='muted'>At 2 m the answer depends on metre-scale ground detail that only "
                     "the sharpest map resolves; from about 6 m up all maps agree within 0.3 points.</p>")
        items = []
        clones = OUT / "site_cr1_clones.json"
        if clones.exists():
            c = json.loads(clones.read_text())
            v = sorted(r[0] for r in c["per_clone"])
            n = len(v)
            mean = sum(v) / n
            sd = (sum((a - mean) ** 2 for a in v) / n) ** 0.5
            items.append(f"Terrain uncertainty (100 NASA clone maps of the 2021 5 m Site01 map, point 1, 2 m): "
                         f"{mean:.1f}% +/- {sd:.1f} (95%: {v[int(.025 * n)]:.1f} to {v[int(.975 * n)]:.1f}%). "
                         "At 10 m the spread is +/- 0.03 points.")
        if items:
            parts.append("<ul>" + "".join(f"<li>{i}</li>" for i in items) + "</ul>")
        ds = sun.get("dated_sun", {})
        if ds.get("rows"):
            pub = ds["published_one_year_p1_2m"]
            parts.append("<h3>Real dated Sun, 2026 to 2045 (NASA JPL DE421 ephemeris, hourly)</h3><table>"
                         + _row(["Point", "Height", "Sun (disk-weighted)", "Any part of Sun up", "Longest dark",
                                 "Longest dark, per year", "Longest sunlit", "Darkest stretch (UTC)"], True))
            for r in ds["rows"]:
                ys = r["per_year"]
                lo, hi = min(y["longest_dark_d"] for y in ys), max(y["longest_dark_d"] for y in ys)
                dp = r["darkest_periods"][0] if r["darkest_periods"] else None
                parts.append(_row([r["point"], f"{r['observer_m']:.0f} m", f"{r['sun_pct']:.2f}%",
                                   f"{r['any_sun_pct']:.2f}%", f"{r['longest_dark_d']:.2f} d",
                                   f"{lo:.2f} to {hi:.2f} d", f"{r['longest_light_d']:.0f} d",
                                   f"{dp['start_utc']} ({dp['days']:.2f} d)" if dp else "-"]))
            parts.append("</table>")
            p1 = next((r for r in ds["rows"] if r["point"] == "p1" and r["observer_m"] == 2.0), None)
            if p1:
                ys = p1["per_year"]
                lo, hi = min(y["longest_dark_d"] for y in ys), max(y["longest_dark_d"] for y in ys)
                inside = lo <= pub["longest_dark_d"] <= hi
                parts.append(f"<p><span class='{'ok' if inside else 'warn'}'>{'Inside' if inside else 'Outside'}</span> "
                             f"published one-year longest darkness at point 1, 2 m: {pub['longest_dark_d']} d "
                             f"(model, per year 2026-2045: {lo:.2f} to {hi:.2f} d). Published longest sunlit stretch "
                             f"{pub['longest_light_d']:.0f} d (model's 20-year longest: {p1['longest_light_d']:.0f} d). "
                             f"Source: {html.escape(pub['source'])}.</p>")
                parts.append("<details><summary>Point 1, 2 m, year by year</summary><table>"
                             + _row(["Year", "Sun", "Any part up", "Longest dark", "Longest sunlit"], True)
                             + "".join(_row([y["year"], f"{y['sun_pct']:.2f}%", f"{y['any_sun_pct']:.2f}%",
                                             f"{y['longest_dark_d']:.2f} d", f"{y['longest_light_d']:.0f} d"]) for y in ys)
                             + "</table></details>")
            parts.append("<p class='muted'>Sun (disk-weighted) = average fraction of the Sun's disk above the "
                         "horizon, as in the published percentages above. Any part up = the definition behind the "
                         "published longest-darkness figure.</p>")
        else:
            parts.append("<p class='muted'>Dated Sun not run (NASA JPL files missing). Tables above use the "
                         "mean-motion Sun.</p>")

    parts.append("<h2>Ground: lunar soil (regolith) mechanics</h2>")
    if reg is None:
        parts.append("<p class='warn'>Not run.</p>")
    else:
        parts.append("<p>Mature regolith, top 3 m. Reference strength = NASA engineering curve "
                     "(Connolly and Carrier 2022); low = lower quartile of every measured lunar value, "
                     "as an illustrative sensitivity case. This model has no site-specific strength data. "
                     "Do not use it for construction decisions. Rows in <i>italics</i> are below "
                     "0.8 m, where the published strength curves end.</p><table>"
                     + _row(["Depth", "Density", "Porosity", "Overburden", "Cohesion", "Friction",
                             "Shear strength", "1 m footing, reference", "1 m footing, low"], True))
        for r in reg["column"]:
            cells = [f"{r['depth_m']:.2f} m", f"{r['density_kg_m3'] / 1000:.2f} g/cm3", f"{r['porosity_pct']:.0f}%",
                     f"{r['overburden_kpa']:.2f} kPa", f"{r['cohesion_kpa']:.2f} kPa", f"{r['friction_deg']:.0f} deg",
                     f"{r['shear_strength_kpa']:.2f} kPa",
                     f"{r['bearing_1m_footing_at_this_depth_kpa_reference'] / 1000:.1f} MPa",
                     f"{r['bearing_1m_footing_at_this_depth_kpa_low']:.0f} kPa"]
            if r["extrapolated"]:
                cells = [f"<i>{c}</i>" for c in cells]
            parts.append(_row(cells))
        parts.append("</table><h3>Checks against measurements and published numbers</h3><ul>")
        for c in reg["checks"]:
            cls = {"ok": "ok", "warn": "warn"}.get(c["verdict"], "muted")
            extra = {k: v for k, v in c.items() if k not in ("name", "verdict", "note", "rows", "source")}
            txt = ", ".join(f"{k.replace('_', ' ')} {v}" for k, v in extra.items())
            parts.append(f"<li><span class='{cls}'>{html.escape(c['verdict'])}</span> {html.escape(c['name'])}: "
                         f"{html.escape(txt)}. {html.escape(c.get('note', ''))}</li>")
            if c.get("rows"):
                parts.append("<table>" + _row(["Mission", "What", "Pressure", "Measured depth", "Model (median)",
                                               "Model (soft spot, 5%)"], True)
                             + "".join(_row([html.escape(x["mission"]), html.escape(x["test"]),
                                             f"{x['pressure_kpa']:.1f} kPa",
                                             f"{x['measured_cm'][0]:g} to {x['measured_cm'][1]:g} cm",
                                             f"{x['model_cm_median']:.1f} cm", f"{x['model_cm_soft5pct']:.1f} cm"])
                                       for x in c["rows"]) + "</table>")
        parts.append("</ul>")

    parts.extend(thermal_section(thermal))
    parts.extend(radiation_section(radiation))
    parts.extend(seismic_section(seismic))
    parts.extend(gravity_section(gravity))
    parts.extend(love_section(love))
    parts.extend(creep_section(creep))
    parts.extend(soft_layer_section(soft))
    parts.extend(lateral_section(lateral))

    tasks = []
    tp = ROOT / "TASKS.md"
    if tp.exists():
        for line in tp.read_text(encoding="utf-8").splitlines():
            if line.startswith("- [ ]"):
                t = line[6:]
                tasks.append(html.escape(t[:220] + ("..." if len(t) > 220 else "")))
    parts.append("<h2>Open tasks</h2><ul>" + "".join(f"<li>{t}</li>" for t in tasks) + "</ul>")
    files = sorted(p.name for p in OUT.iterdir() if p.suffix in (".csv", ".json") and (sun or not p.name.startswith("site_")))
    from urllib.parse import quote
    parts.append("<h2>Output files</h2><ul>" + "".join(f"<li><a href='{quote(f)}'>{html.escape(f)}</a></li>" for f in files) + "</ul>")
    parts.append("<p class='muted'>See DATA_SOURCES.md for provenance and MOON_REPORT.md for numerical limits.</p>")
    parts.append((ROOT/"worldsim/viewer_links.html.in").read_text(encoding="utf8") + "</body></html>")
    return "\n".join(parts)


def main(argv):
    t0 = time.time()
    if sys.version_info < (3, 10):
        say("Python 3.10 or newer is needed. Get it from https://www.python.org/downloads/")
        return 1
    say("Jericho WorldSim")
    tests = step_tests()
    model = step_model()
    allow = "--no-download" not in argv
    have = False if "--quick" in argv else step_data("--yes" in argv, allow)
    sun = None if "--quick" in argv else step_sunlight(have)
    reg = step_regolith(allow and "--yes" in argv)
    thermal = step_thermal(have, site="--quick" not in argv)
    rad = step_radiation()
    quake = step_seismic()
    grav = step_gravity(live="--quick" not in argv)
    tides = step_love(live="--quick" not in argv)
    lag = step_creep(live="--quick" not in argv)
    soft = step_soft_layer(live="--quick" not in argv)
    lateral = step_lateral(live="--quick" not in argv)
    say("[11/11] Writing results page ...")
    OUT.mkdir(exist_ok=True)
    page = OUT / "report.html"
    page.write_text(build_page(tests, model, sun, reg, thermal, rad, quake, grav, tides, lag, soft, lateral), encoding="utf-8",
                    newline="\r\n")
    say(f"      {page}")
    if "--no-open" not in argv:
        webbrowser.open(page.as_uri())
    say(f"Done in {time.time() - t0:.0f} s. Tests failed {len(tests['failed'])}, skipped {tests['skipped']}.")
    return 0 if not tests["failed"] else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
