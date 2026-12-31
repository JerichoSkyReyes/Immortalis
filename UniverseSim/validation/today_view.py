"""Build runs/Today.html, which plays the simulated universe up to today, and its data files.

  runs/today/data.json   every table, number and mark on the maps
  runs/today/*.csv       the same tables, one per file
  runs/today/README.md   what each file and column holds
  runs/Today.html        the page, with data.json and the maps embedded

Every number comes from runs/today_check.json. That record also has the digest of the maps, which
are too large for it. They come from the store of today_check the first time, and
afterwards from the page itself.

    python -m validation.today_view --maps STORE/NAME.npz    # after a new run (needs numpy)
    python -m validation.today_view                          # rebuild from the record and the page
"""
import argparse
import base64
import hashlib
from html import escape
from itertools import accumulate, zip_longest
import json
import math
from operator import add
from pathlib import Path
import re
import zlib

from .early_view import (ICONS, REPORTS, YEAR_S, as_csv, chi2_tail, described, dump, file_table, filled, rnd, rows_of, sigma_of,
                         table, verdict)

FORMAT = "immortalis.today/1"
RECORD = "today_check.json"
TEMPLATE = Path(__file__).with_name("today_view.html.in")
PAGE, FOLDER = "Today.html", "today"
REPORT = "TODAY.md"
MPC_LY = 3.261563777e6                       # light-years in a megaparsec
SLOT = '<script type="application/json" id="maps">'
SUN_GYR = 4.567                              # age of the Sun, Connelly et al. 2012, doi:10.1126/science.1226919
SURVEYS = {
    "6dFGS": "Beutler et al. 2012, arXiv:1204.4725",
    "SDSS": "Alam et al. 2021, arXiv:2007.08991, Table 3",
    "DESI": "DESI Collaboration 2024, arXiv:2411.12021, Tables 9 and 13"}
GROUPS = {"GAMA": "Driver et al. 2022, arXiv:2203.08540, Table 2", "SDSS": "Driver et al. 2022, arXiv:2203.08540, Table 3"}
X_RAYS = {"eROSITA": "Ghirardini et al. 2024, arXiv:2402.08458, abstract",
          "REFLEX II": "Böhringer, Chon & Fukugita 2017, arXiv:1708.02449, Table 1"}
REFLEX_ERROR = 0.10                          # one sigma of its numbers (abstract)


# -- the maps ------------------------------------------------------------------------------------------
def packed(maps):
    """Each map as the differences to its neighbours, deflated: uint8 (epochs, rows, columns)."""
    import numpy as np
    out = []
    for q in maps:
        d = np.diff(np.diff(q.astype(np.int16), axis=0, prepend=0), axis=1, prepend=0).astype(np.uint8)
        out.append(base64.b64encode(zlib.compress(d.tobytes(), 9)).decode("ascii"))
    return out


def unpacked(text, pixels):
    """The bytes of a packed map."""
    d, rows, above = zlib.decompress(base64.b64decode(text, validate=True)), [], bytes(pixels)
    if len(d) != pixels * pixels:
        raise ValueError("A map has another size")
    for r in range(pixels):
        above = bytes(v & 255 for v in map(add, accumulate(d[r * pixels:(r + 1) * pixels]), above))
        rows.append(above)
    return b"".join(rows)


def maps_in(page):
    start = page.index(SLOT) + len(SLOT)
    return json.loads(page[start:page.index("</script>", start)])


def checked(maps, picture):
    """The maps, if they are the ones of the record."""
    h = hashlib.sha256()
    for text in maps:
        h.update(unpacked(text, picture["pixels"]))
    if len(maps) != len(picture["epochs"]) or h.hexdigest() != picture["sha256"]:
        raise ValueError(f"The maps in {PAGE} are not those of {RECORD}")
    return maps


# -- the tables ------------------------------------------------------------------------------------------
def ages(main):
    """Age at a redshift between the epochs of the run, from ln(age) against ln(1 + z)."""
    x, y = zip(*sorted((math.log(1.0 + q["z"]), math.log(q["age"])) for q in main["rows"]))

    def at(z):
        v = math.log(1.0 + z)
        i = max(1, next((i for i, q in enumerate(x) if q >= v - 1e-12), len(x) - 1))
        w = (v - x[i - 1]) / (x[i] - x[i - 1])
        return math.exp(y[i - 1] + w * (y[i] - y[i - 1]))
    return at


def tables(res):
    main, q = res["parts"]["main"], res["results"]
    today, age, many = main["rows"][-1]["age"], ages(main), len(q["clusters"]["boxes"])
    z_age = [("z", "1", "Redshift"), ("age_gyr", "billion years", "Time since the Big Bang")]
    epochs = table(
        "The simulated box through time", "The epochs of the maps in the page.",
        z_age + [("ago_gyr", "billion years", "Time before today"), ("scale", "1", "Size of space over that of today"),
                 ("box_mpc", "Mpc", "Width of the box at that time"),
                 ("halos", "1", f"Halos of at least {res['settings']['least']} particles"),
                 ("in_halos_percent", "%", "Share of the matter in them"),
                 ("heaviest_suns", "suns", "Mass of the heaviest"), ("speed_km_s", "km/s", "Typical speed of the matter against the expansion")],
        [(r["z"], r["age"], today - r["age"], r["a"], r["a"] * res["settings"]["length"], r["halos"], 100.0 * r["inside"], r["heaviest"], r["speed"])
         for r in main["rows"]], REPORT)
    growth = table(
        "How fast structure grows", "The rate of growth times the size of the fluctuations in spheres of 8 Mpc/h, which "
        "surveys of galaxies measure as f sigma_8.",
        z_age + [("theory", "1", "From linear theory"), ("boxes", "1", f"Mean of {many} boxes with 128^3 particles, each with its own random numbers, from the flow of their matter"),
                 ("boxes_error", "1", "What the scatter of these boxes leaves in the mean"), ("box", "1", "In the box of the maps"),
                 ("rate", "1", "Rate of growth f in the box of the maps")],
        [(r["z"], age(r["z"]), r["theory"], r["mean"], r["error"], s["box"], s["rate"]) for r, s in zip(q["speeds_boxes"], q["speeds"], strict=True)], REPORT)
    measured = table(
        "How fast structure grows, as measured", "One row per redshift of a survey of galaxies. The errors are one sigma.",
        z_age + [("survey", "", "Survey"), ("value", "1", "f sigma_8"), ("error_down", "1", "Error downwards"), ("error_up", "1", "Error upwards"),
                 ("theory", "1", "From linear theory"), ("boxes", "1", f"Mean of {many} boxes"), ("boxes_error", "1", "Its error"),
                 ("pull_theory", "sigma", "Measurement minus theory over the error"), ("pull_boxes", "sigma", "The same for the mean of the boxes, over both errors"),
                 ("source", "", "Paper")],
        [(p["z"], age(p["z"]), name, p["value"], p["low"], p["high"], p["theory"], p["boxes"], p["boxes_error"], p["pull_theory"], p["pull_boxes"], SURVEYS[name])
         for name, r in q["surveys"].items() for p in r["points"]], REPORT)
    masses, first = res["settings"]["masses"], q["halos"]["first"]
    counts = table(
        "Halos in the box by mass", "Groups of friends of particles, with the correction of Warren et al. 2006 for groups of few "
        "particles, beside the formula of Watson et al. 2013 (arXiv:1212.0095).",
        z_age + [("mass_from", "log10 suns", "Lower end of the range of masses"), ("mass_to", "log10 suns", "Upper end"),
                 ("counted", "1", "Halos in the box"), ("formula", "1", "From the formula, for average waves"),
                 ("formula_waves", "1", "From the formula, for the waves of this box")],
        [(r["z"], age(r["z"]), masses[first + i], masses[first + i + 1], n, m, o) for r in q["halos"]["rows"]
         for i, (n, m, o) in enumerate(zip(r["counted"], r["average"], r["waves_of_box"]))], REPORT)
    clusters = table(
        "Clusters of galaxies today", "How many weigh more than a mass, in a volume as large as the box. Masses are those within 200 "
        "times the critical density.",
        [("heavier_than_suns", "suns", "Lightest mass that counts"), ("kind", "", "Calculation or telescope"), ("who", "", "Which one"),
         ("number", "1", "Clusters per volume of the box"), ("low", "1", "One sigma lower"), ("high", "1", "One sigma higher"), ("source", "", "Paper")],
        cluster_rows(q["clusters"]), REPORT)
    groups = table(
        "Groups of galaxies by mass, as counted by telescopes", "Number per cubic megaparsec and factor of ten in mass, at "
        "redshifts near 0.1. The masses come from the motions of the galaxies and are the least certain ones.",
        [("survey", "", "Survey"), ("mass", "log10 suns", "Middle of the range of masses"), ("measured", "log10", "Number, as measured"),
         ("error", "log10", "One sigma"), ("theory", "log10", "From the formula"), ("box", "log10", "In the box"), ("halos", "1", "Halos of the box in the range"),
         ("pull_theory", "sigma", "Measurement minus formula over the error"),
         ("pull_box", "sigma", "Measurement minus box over both errors"), ("source", "", "Paper")],
        [(name, p["mass"], p["value"], p["error"], p["theory"], p["box"], p["halos"], p["pull_theory"], p.get("pull"), GROUPS[name])
         for name, r in q["groups"].items() for p in r["points"]], REPORT)
    families = table(
        "How halos of today grew", "Mass of the main ancestors over the mass today, for halos of four kinds, beside two published formulas.",
        [("kind", "", "Kind of halo today"), ("halos", "1", "How many of them the box has"), ("mass", "suns", "Their mean mass today")] + z_age +
        [("middle", "1", "Middle one, 0 while more than half of them have no ancestor of 20 particles"), ("low", "1", "A quarter is below"),
         ("high", "1", "A quarter is above"), ("fakhouri", "1", "From Fakhouri et al. 2010 (arXiv:1001.2304), made for matter with a little more structure"),
         ("correa", "1", "From Correa et al. 2015 (arXiv:1409.5228), for the matter of this project")],
        [(name, r["halos"], r["mass"], p["z"], age(p["z"]), p["median"], p["low"], p["high"], t, c)
         for name, r in q["families"].items() for p, t, c in zip(r["line"], r["theory"], r["correa"])], REPORT)
    waves = table(
        "Growth of waves by length", "Power of the matter over that of the start grown by linear theory and by HMCode2020 "
        "(arXiv:2009.01858).",
        z_age + [("wavelength_mpc", "Mpc", "Length of the waves"), ("box", "1", "In the box of the maps"),
                 ("boxes", "1", f"Mean of {many} boxes with 128^3 particles, as far as they hold the waves"),
                 ("boxes_error", "1", "What the scatter of these boxes leaves in the mean")],
        [(r["z"], age(r["z"]), 2.0 * math.pi / k, v, m, e) for r, s in zip(q["waves"], q["waves_boxes"], strict=True)
         for k, v, m, e in zip_longest(r["k"], r["ratio"], s["ratio"], s["error"])], REPORT)
    amr = res["parts"]["RAMSES, refined"]
    L, rows = res["settings"]["length"], []
    for r in amr["rows"]:
        for low, high, v in zip(amr["bands"], amr["bands"][1:], r["apart"]):
            rows.append(("dark matter alone", amr["settings"]["n"], "cold matter", r["z"], age(r["z"]), L / high, L / low if low else L, 100.0 * v))
    for name, part in res["parts"].items():
        if not name.startswith("gas "):
            continue
        for r in part["rows"]:
            for band, fields in r["apart"].items():
                low, high = map(int, band.split("_"))
                for f, v in fields.items():
                    if v is not None:
                        rows.append(("dark matter and gas", part["settings"]["n"], FIELDS[f], r["z"], age(r["z"]), L / high, L / low if low else L, 100.0 * v))
    ramses = table(
        "Difference to RAMSES", "The same start carried on by this project and by the public code RAMSES (Teyssier 2002): size of the difference "
        "of the waves over the size of the waves.",
        [("run", "", "What the box holds"), ("particles", "1", "Particles or cells along a side"), ("quantity", "", "Quantity compared")] + z_age +
        [("wavelength_from", "Mpc", "Shortest waves compared"), ("wavelength_to", "Mpc", "Longest waves compared"), ("difference_percent", "%", "Difference")],
        rows, REPORT)
    h = res["picture"]["halos"]
    heavy = table(
        "Heavy halos of the box today", "Every halo of at least ten trillion suns, the heaviest first.",
        [("mass_suns", "suns", "Mass of the group of friends"), ("mass_200_suns", "suns", "Mass within 200 times the critical density"),
         ("radius_mpc", "Mpc", "Radius of that sphere"), ("x_mpc", "Mpc", "Place in the box"), ("y_mpc", "Mpc", "Place in the box"),
         ("z_mpc", "Mpc", "Place in the box"), ("speed_km_s", "km/s", "Speed against the expansion")],
        zip(h["mass"], h["critical"], h["radius"], h["x"], h["y"], h["z"], h["speed"]), REPORT)
    return dict(epochs=epochs, growth=growth, growth_measured=measured, clusters=clusters, halo_counts=counts, groups_measured=groups, halo_growth=families,
                wave_growth=waves, ramses=ramses, halos_today=heavy, comparisons=comparisons(res))


def cluster_rows(c):
    """Everything that is known about the number of clusters heavier than each mass."""
    rows = []
    for i, cut in enumerate(c["cuts"]):
        line = [("calculation", "formula, average place", c["formula"][i], None, None, "Watson et al. 2013, arXiv:1212.0095"),
                ("calculation", "the box of the maps", c["main"][i], None, None, REPORT),
                ("calculation", f"mean of {len(c['boxes'])} boxes", c["mean"][i], c["mean"][i] - c["error"][i], c["mean"][i] + c["error"][i], REPORT)]
        low, middle, high = (r[i] for r in c["erosita"])
        line.append(("telescope", "eROSITA", middle, low, high, X_RAYS["eROSITA"]))
        v = c["reflex"][i]
        line.append(("telescope", "REFLEX II", v, v * (1.0 - REFLEX_ERROR), v * (1.0 + REFLEX_ERROR), X_RAYS["REFLEX II"]))
        if cut == c["heavier_than"]:
            line += [("telescope", name, v, v - e, v + e, GROUPS[name]) for name, (v, e) in sorted(c["groups"].items(), reverse=True)]
        rows += [(cut, *r) for r in line]
    return rows


FIELDS = dict(cold="cold matter", gas="gas", gas_u="gas velocity", cold_momentum="flow of cold matter", pressure="pressure")


def comparisons(res):
    q, rows = res["results"], []

    def line(quantity, model, against, chi2, points, source):
        p = chi2_tail(chi2, points)
        rows.append((quantity, model, against, chi2, points, p, sigma_of(p), verdict(p), source, REPORT))
    c = q["clusters"]
    mean = f"mean of {len(c['boxes'])} boxes"
    for name, r in q["surveys"].items():
        for kind, model in (("theory", "linear theory"), ("boxes", mean)):
            line("Speed at which structure grows", model, name, r["chi2_" + kind], len(r["points"]), SURVEYS[name])
    i = c["cuts"].index(c["heavier_than"])
    low, middle, high = (r[i] for r in c["erosita"])
    for name, value, error in (("eROSITA", middle, 0.5 * (high - low)), ("REFLEX II", c["reflex"][i], REFLEX_ERROR * c["reflex"][i])):
        line("Number of clusters", "formula of Watson et al. 2013", name, ((value - c["formula"][i]) / error) ** 2, 1, X_RAYS[name])
        line("Number of clusters", mean, name, ((value - c["mean"][i]) / math.hypot(error, c["error"][i])) ** 2, 1, X_RAYS[name])
    for name, r in q["groups"].items():
        line("Number of groups by mass", "formula of Watson et al. 2013", name, r["chi2_theory"], len(r["points"]), GROUPS[name])
        line("Number of groups by mass", "the box of the maps", name, r["chi2"], r["used"], GROUPS[name])
    return table(
        "Comparisons with telescopes", "Every measurement on the page.",
        [("quantity", "", "Quantity"), ("model", "", "Calculation"), ("against", "", "Survey"), ("chi2", "1", "Sum of the squared pulls"),
         ("points", "1", "Measured points"), ("probability", "1", "Chance of a larger chi-squared"), ("sigma", "sigma", "The same as sigmas of a Gaussian"),
         ("verdict", "", "agrees below two sigma, strained below three, disagrees above"), ("source", "", "Paper"), ("report", "", "Report")], rows, REPORT)


# -- the numbers in the text -------------------------------------------------------------------------------
def numbers(res, early):
    main, q = res["parts"]["main"], res["results"]
    first, last = main["rows"][0], main["rows"][-1]
    row = lambda z: min(main["rows"], key=lambda r: abs(r["z"] - z))
    n, mesh, length = main["settings"]["n"], main["settings"]["mesh"], res["settings"]["length"]
    speeds, c = {r["z"]: r for r in q["speeds_boxes"]}, q["clusters"]
    i = c["cuts"].index(c["heavier_than"])
    amr = {r["z"]: r for r in res["parts"]["RAMSES, refined"]["rows"]}
    counted = {r["z"]: r for r in q["halos"]["rows"]}
    line = lambda name: q["families"][name]
    h = res["picture"]["halos"]
    out = dict(
        age_today_gyr=last["age"], age_start_myr=1e3 * first["age"], age_before_gyr=row(2.0)["age"], gap_gyr=last["age"] - row(2.0)["age"],
        faster_gyr=ages(main)(q["faster_from"]), sun_gyr=last["age"] - SUN_GYR, sun_ago_gyr=SUN_GYR, hydrogen_z=early["neutral_end_z"], helium_z=early["fit_helium_done_z"],
        hydrogen_gyr=ages(main)(early["neutral_end_z"]), helium_gyr=ages(main)(early["fit_helium_done_z"]),
        particles_million=n ** 3 / 1e6, side=n, mesh=mesh, particle_suns=main["particle"], particle_billion=main["particle"] / 1e9,
        box_mpc=length, box_mly=length * MPC_LY / 1e6, cell_mpc=length / mesh, cell_mly=length / mesh * MPC_LY / 1e6,
        cell_kpc=1e3 * length / mesh, slice_mly=length / res["picture"]["slabs"] * MPC_LY / 1e6, steps=main["steps"],
        energy_percent=100.0 * abs(main["energy"]), halos_today=last["halos"], halos_before=row(2.0)["halos"],
        inside_percent=100.0 * last["inside"], inside_before_percent=100.0 * row(2.0)["inside"], heaviest_suns=last["heaviest"],
        heaviest_trillion=last["heaviest"] / 1e12, heavy_halos=len(h["mass"]),
        least_billion=res["settings"]["least"] * main["particle"] / 1e9, sigma8=q["sigma8"],
        milky_particles=1e12 / main["particle"], speed_theory=speeds[0.0]["theory"], speed_boxes=speeds[0.0]["mean"],
        speed_boxes_error=speeds[0.0]["error"], boxes=len(c["boxes"]), clusters_formula=c["formula"][i], clusters_box=c["main"][i],
        clusters_boxes=c["mean"][i], clusters_boxes_error=c["error"][i], clusters_erosita=c["erosita"][1][i], clusters_reflex=c["reflex"][i],
        clusters_sdss=c["groups"]["SDSS"][0], clusters_gama=c["groups"]["GAMA"][0], clusters_heavier_trillion=c["heavier_than"] / 1e12,
        long_percent=100.0 * (next(r for r in q["long"] if r["z"] == 0.0)["all"] - 1.0),
        ramses_long_percent=100.0 * amr[0.0]["apart"][0], ramses_middle_percent=100.0 * amr[0.0]["apart"][2],
        halos_counted=sum(counted[0.0]["counted"]), halos_formula=sum(counted[0.0]["average"]))
    ago = lambda z: last["age"] - ages(main)(z)
    for name, key in (("Milky Way", "milky"), ("group", "group"), ("cluster", "cluster")):
        if name in q["families"]:
            r = line(name)
            low, high = sorted(ago(r[k]) for k in ("half_theory", "half_correa"))
            out.update({f"{key}_halos": r["halos"], f"{key}_half_z": r["half"], f"{key}_half_gyr": ago(r["half"]),
                        f"{key}_low_gyr": low, f"{key}_high_gyr": high, f"{key}_mass_trillion": r["mass"] / 1e12})
    dates = [ago(z) for z in q["families_boxes"]["cluster"]]
    today, first = counted[0.0], res["settings"]["masses"][q["halos"]["first"]:]
    share = lambda who: sum(v for v, m in zip(today["counted"], first) if who(m)) / sum(v for v, m in zip(today["average"], first) if who(m))
    pairs, gas = amr[0.0]["pairs"], res["parts"][max((n for n in res["parts"] if n.startswith("gas ")), key=lambda n: res["parts"][n]["settings"]["n"])]
    out.update(light_missing_percent=100.0 * (1.0 - share(lambda m: m < 12)), middle_missing_percent=100.0 * (1.0 - share(lambda m: 12 <= m < 12.5)),
               heavier_ratio=share(lambda m: m >= 13), cluster_first_gyr=max(dates), cluster_last_gyr=min(dates),
               giants_box=c["main"][-1], giants_boxes=c["mean"][-1], giants_formula=c["formula"][-1], giants_heavier_trillion=c["cuts"][-1] / 1e12,
               ramses_halos=pairs["halos"], ramses_found=pairs["found"], ramses_lighter_percent=100.0 * (1.0 - pairs["mass"][1]),
               ramses_inner_percent=100.0 * pairs["critical"][1],
               ramses_formula_percent=100.0 * max(abs(amr[0.0]["counts"][m][1] / v - 1.0) for m, v in q["refined"][-1]["waves_of_box"].items()),
               gas_empty_percent=100.0 * gas["rows"][-1]["no_pressure"][1] / gas["settings"]["n"] ** 3)
    return {k: rnd(v) for k, v in out.items()}


def compute(out, record=None):
    out = Path(out)
    res = record or json.loads((out / RECORD).read_text(encoding="utf8"))
    early = json.loads((out / "early_universe" / "data.json").read_text(encoding="utf8"))["numbers"]
    pic = res["picture"]
    return json.loads(dump(dict(
        format=FORMAT, note="Six significant digits. Built by validation/today_view.py from today_check.json.",
        numbers=numbers(res, early), map={k: pic[k] for k in ("slab", "slabs", "pixels", "dark", "bright", "levels", "epochs", "marks", "sha256")},
        tables=tables(res))))


# -- the files ------------------------------------------------------------------------------------------------
def dictionary(data):
    lines = ["# Data files of the run to today", "",
             "Written by `python -m validation.today_view` from `UniverseSim`. Do not edit by hand. Each CSV has one header row "
             "and plain numbers with six significant digits. A blank cell means the quantity does not exist there. "
             "[data.json](data.json) holds the same tables with these descriptions, and [Today.html](../Today.html) draws them. "
             f"[{REPORT}](../../{REPORT}) explains the results.", ""]
    return "\n".join(lines + described(data["tables"])) + "\n"


def comparison_table(data):
    """One row per quantity and telescope: what theory and what the boxes say of it."""
    def mark(r):
        return (f'<span class="mark"><svg width="14" height="14" viewBox="0 0 14 14" aria-hidden="true">{ICONS[r["verdict"]]}</svg>'
                f'{r["verdict"].capitalize()} · {r["sigma"]:.1f} σ</span><small>{escape(r["model"])}</small>')
    out = ['<div class="scroll"><table class="words both"><thead><tr><th>Quantity</th><th>Measured by</th><th>Theory</th><th>Boxes</th></tr></thead><tbody>']
    rows = rows_of(data["tables"]["comparisons"])
    for theory, boxes in zip(rows[::2], rows[1::2], strict=True):
        if (theory["quantity"], theory["against"]) != (boxes["quantity"], boxes["against"]):
            raise ValueError("The comparisons are not in pairs")
        many = f'{theory["points"]} points' if theory["points"] > 1 else "1 point"
        out.append(f'<tr><td><a href="{REPORTS}{theory["report"]}">{escape(theory["quantity"])}</a><small>{many}</small></td>'
                   f'<td>{escape(theory["against"])}<small>{escape(theory["source"])}</small></td><td>{mark(theory)}</td><td>{mark(boxes)}</td></tr>')
    return "\n".join(out) + "\n</tbody></table></div>"


def outputs(data, maps):
    files = {f"{FOLDER}/{name}.csv": as_csv(t) for name, t in data["tables"].items()}
    files[f"{FOLDER}/data.json"] = dump(data) + "\n"
    files[f"{FOLDER}/README.md"] = dictionary(data)
    files[PAGE] = filled(TEMPLATE, data, dict(COMPARISONS=comparison_table(data), FILES=file_table(data, FOLDER),
                                              MAPS=json.dumps(maps, separators=(",\n", ":"))))
    return files


def replay(out):
    """Check the maps, the files and the page against the record."""
    out = Path(out)
    data = compute(out)
    maps = checked(maps_in((out / PAGE).read_text(encoding="utf8")), data["map"])
    files = outputs(data, maps)
    for rel, text in files.items():
        if (out / rel).read_bytes() != text.encode("utf8"):
            raise ValueError(f"{rel} is stale; run python -m validation.today_view")
    extra = {p.name for p in (out / FOLDER).iterdir()} - {Path(r).name for r in files}
    if extra:
        raise ValueError(f"Unexpected files {sorted(extra)}")
    return data


def main():
    cli = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    cli.add_argument("--out", type=Path, default=Path("runs"))
    cli.add_argument("--maps", type=Path, help="file with the maps of the main run, from the store of today_check")
    args = cli.parse_args()
    data = compute(args.out)
    if args.maps:
        from .today_check import coarse
        maps = packed(coarse(args.maps, data["map"]["slab"]))
    else:
        maps = maps_in((args.out / PAGE).read_text(encoding="utf8"))
    checked(maps, data["map"])
    (args.out / FOLDER).mkdir(exist_ok=True)
    for rel, text in outputs(data, maps).items():
        (args.out / rel).write_bytes(text.encode("utf8"))
        print(f"{len(text.encode('utf8')):>9,}  {rel}")


if __name__ == "__main__":
    main()
