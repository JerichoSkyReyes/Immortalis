"""Build runs/MilkyWay.html, which flies into one halo as heavy as the Milky Way's, and its data files.

  runs/milky_way/data.json   every table, number and mark on the maps
  runs/milky_way/*.csv       the same tables, one per file
  runs/milky_way/README.md   what each file and column holds
  runs/MilkyWay.html         the page, with data.json and the maps embedded

Every number comes from runs/milky_way_check.json, and from runs/satellites_check.json for the small galaxies
(satellites_view.py). These records also have the digests of the maps, which are too large for them. The maps
come from the stores of milky_way_check and satellites_check the first time, and afterwards from the page itself.

    python -m validation.milky_way_view --maps STORE/maps.json          # after a new run of milky_way_check
    python -m validation.milky_way_view --skies STORE/pictures.json     # after a new run of satellites_check
    python -m validation.milky_way_view                                 # rebuild from the records and the page
"""
import argparse
import base64
import hashlib
from html import escape
import json
import math
from pathlib import Path

from . import satellites_view as sv
from .early_view import ICONS, as_csv, described, dump, file_table, filled, rnd, rows_of, table, verdict
from .today_view import MPC_LY, maps_in

FORMAT = "immortalis.milky_way/1"
RECORD = "milky_way_check.json"
TEMPLATE = Path(__file__).with_name("milky_way_view.html.in")
PAGE, FOLDER = "MilkyWay.html", "milky_way"
REPORT = "MILKY_WAY.md"
KPC_LY = MPC_LY / 1e3                        # light-years in a kiloparsec
FROM, TO = 1.0, 300.0                        # kpc, radii of the curves
DISK = 15.0                                  # kpc, radius of the circle that stands for the Milky Way's disk
# galaxies around the Milky Way, errors down and up, as in milky_way_sky.py, which needs NumPy
SATELLITES = {"Nadler et al. 2020": (220, 50, 50), "Tan et al. 2025": (265, 47, 79)}


def checked(maps, about):
    """The maps, if they are the ones of the record."""
    h = hashlib.sha256()
    for view in maps:
        for text in view:
            h.update(base64.b64decode(text, validate=True))
    if [len(v) for v in maps] != [len(v["epochs"]) for v in about["views"]] or h.hexdigest() != about["sha256"]:
        raise ValueError(f"The maps in {PAGE} are not those of {RECORD}")
    return maps


# -- the tables ------------------------------------------------------------------------------------------
def names(res):
    """The runs with more and more detail, the finest last."""
    return list(res["settings"]["detail"])


def tables(res):
    q, parts, detail = res["results"], res["parts"], names(res)
    best, others = detail[-1], [n for n in parts if "today" in parts[n] and not n.startswith("halo ")]
    now, rows = parts[best]["today"], parts[best]["rows"]
    z_age = [("z", "1", "Redshift"), ("age_gyr", "billion years", "Time since the Big Bang"), ("ago_gyr", "billion years", "Time before today")]
    end, g = rows[-1]["age"], q["growth"]
    line = {round(z, 9): i for i, z in enumerate(g["z"])}
    growth = table(
        "The halo through time", "Its main ancestor in the run with the most detail.",
        z_age + [("mass_suns", "suns", "Mass within 200 times the critical density of that time"), ("radius_kpc", "kpc", "Radius of that sphere"),
                 ("share", "1", "Mass over the one today"), ("fakhouri", "1", "Middle one of such halos, Fakhouri et al. 2010 (arXiv:1001.2304)"),
                 ("correa", "1", "Middle one of such halos, Correa et al. 2015 (arXiv:1409.5228), for the matter of this project")],
        [(r["z"], r["age"], end - r["age"], r["critical"], r["radius_kpc"], r["critical"] / rows[-1]["critical"],
          *(g[k][line[round(r["z"], 9)]] for k in ("fakhouri", "correa"))) for r in rows], REPORT)
    rotation = table(
        "Rotation speed by distance from the middle", "Speed of a circular orbit if all matter moves as dark matter does.",
        [("run", "", "Run, where box is the run to today from which the halo was picked"), ("radius_kpc", "kpc", "Distance from the middle"), ("mass_suns", "suns", "Mass within it"), ("speed_km_s", "km/s", "Speed of a circular orbit"),
         ("certain", "", "Whether enough particles are within it for the speed to be right to about 10%")],
        [(n, r, m, math.sqrt(4.30091e-6 * m / r), r >= parts[n]["today"]["certain_kpc"][0]) for n in others
         for r, m in zip(parts[n]["today"]["edges_kpc"], parts[n]["today"]["within"]) if FROM * 0.98 <= r <= TO and m > 0]
        + [("box", r, m, math.sqrt(4.30091e-6 * m / r), False) for r, m in zip(parts["box"]["radius_kpc"], parts["box"]["within"]) if r <= TO], REPORT)
    shells = list(zip(now["edges_kpc"], now["edges_kpc"][1:]))
    profile = table(
        "The halo in shells", "From the run with the most detail.",
        [("from_kpc", "kpc", "Inner radius of the shell"), ("to_kpc", "kpc", "Outer radius"), ("density", "suns/kpc^3", "Density of the matter in it"),
         ("particles", "1", "Particles of this halo in it"), ("along_km_s", "km/s", "Spread of their speeds along the radius"),
         ("across_km_s", "km/s", "Spread across it, in one direction")],
        [(a, b, (m2 - m1) / (4.0 / 3.0 * math.pi * (b ** 3 - a ** 3)), n, s, t) for (a, b), m1, m2, n, s, t in
         zip(shells, now["within"], now["within"][1:], now["count"], now["along"], now["across"]) if a < 400.0], REPORT)
    m = q["milky"][best]
    inner, left = m["drawn in"], m["left as it was"]
    stars = [math.sqrt(sum(inner["parts"][k][i] ** 2 for k in ("bulge", "thin disk", "thick disk"))) for i in range(len(m["radius"]))]
    gas = [sum(inner["parts"][k][i] * abs(inner["parts"][k][i]) for k in ("atomic gas", "molecular gas", "gas around")) for i in range(len(m["radius"]))]
    sun = table(
        "Rotation with the Milky Way's stars and gas in the middle", "The measured curve is the one of Eilers et al. 2019 (arXiv:1810.09466, Table 3). As a whole it is "
        "uncertain by 2 to 5%. The masses of the stars and the gas are those of Cautun et al. 2020 (arXiv:1911.04557), who fitted them to this curve among others.",
        [("radius_kpc", "kpc", "Distance from the middle"), ("measured", "km/s", "Rotation of the Milky Way"), ("error", "km/s", "One sigma of each point alone"),
         ("model", "km/s", "This halo with stars and gas, whose weight draws the dark matter in"), ("model_left", "km/s", "The same if the dark matter stayed where it was"),
         ("dark", "km/s", "Part of the dark matter, drawn in"), ("stars", "km/s", "Part of the stars"), ("gas", "km/s", "Part of the gas")],
        [(r, v, e, a, b, d, s, math.copysign(math.sqrt(abs(w)), w)) for r, v, e, a, b, d, s, w in
         zip(m["radius"], m["measured"], m["error"], inner["speed"], left["speed"], inner["parts"]["dark matter"], stars, gas)], REPORT)

    def counted(kind, about, text, source, empty):
        first = q["clumps"][best][kind]
        columns = [("above", "1", about)] + [(f"counted_{i + 1}", "1", f"Clumps in the run with particles of {n}") for i, n in enumerate(detail)]
        columns += [("published", "1", f"Mean of published halos, {source}"), ("low", "1", "One of six halos has this many or fewer"), ("high", "1", "One of six has more")]
        rows_ = []
        for i, r in enumerate(first):
            # a run with too few particles for such clumps does not count them
            seen = [q["clumps"][n][kind][i] for n in detail]
            rows_.append((r["above"], *(s["counted"] if s["certain"] else None for s in seen), r["expected"], r["low"], r["high"]))
        return table(text, f"Clumps inside the halo today. Empty for runs {empty}.", columns, rows_, REPORT)

    speeds = counted("by_speed", "Highest speed of rotation over that of the halo at its edge, at least", "Small clumps by their speed of rotation",
                     "Wang et al. 2012, arXiv:1203.4097", "whose halo has fewer particles than it takes to find them all (table 1 of that paper)")
    masses = counted("by_mass", "Mass over that of the halo, at least", "Small clumps by their mass", "Boylan-Kolchin et al. 2010, arXiv:0911.4484",
                     "where such a clump has fewer than 50 particles")
    k = q["crowd"]
    others_ = table(
        "Dense halos have fewer clumps", "68 halos of 1.5 to 3 trillion suns in one published run (Ishiyama et al. 2009, arXiv:0812.0683, read off their Figure 4b), and this one "
        "measured and counted as those were.",
        [("halo", "", "published, or this one"), ("concentration", "1", "How dense the middle is: the virial radius over the core of the profile of Moore et al. 1999"),
         ("clumps", "1", "Clumps within the virial radius that turn faster than a tenth of the halo's own highest speed")],
        [("published", c, n) for c, n in k["halos"]] + [("this one", k["concentration"], k["counted"])], REPORT)
    pair = lambda name, text: [(name, "1", text), (f"{name}_published", "1", "The same in published halos, on average")]
    more = table(
        "Small clumps in four halos", "The halos of the box that were tried, run with particles of 19 million suns, the one of this page first. Clumps of 20 particles or more are next to "
        "halos of Aquarius with as many particles (Springel et al. 2008, arXiv:0809.0898), and heavy ones next to Boylan-Kolchin et al. 2010 (arXiv:0911.4484).",
        [("halo", "1", "Number in the box"), ("mass_suns", "suns", "Mass within 200 times the critical density"), ("concentration", "1", "That radius over the one of the bend in the profile"),
         ("half_gyr", "billion years ago", "When it first had half its mass"), ("particles", "1", "Particles in it")]
        + pair("clumps", "Clumps of 20 particles or more within that radius") + pair("clumps_r50", "The same out to where the mean density is 50 times the critical one")
        + pair("heavy", "Clumps of more than a thousandth of the halo's mass"),
        [(res["halo"] if n == 0 else int(r["name"].split()[1]), r["mass"], r["nfw"], r["half_ago"], r["particles"],
          *(r[kind][v] for kind in ("within_r200", "within_r50", "heavy") for v in ("counted", "expected"))) for n, r in enumerate(q["others"]["halos"])], REPORT)
    k = parts[f"small clumps, {best}"]["list"]
    small = table(
        "The small clumps one by one", f"Those within {parts[f'small clumps, {best}']['within_kpc']:.0f} kpc of the middle that once weighed more than 100 million suns, in the run with the most detail.",
        [("mass_suns", "suns", "Mass today"), ("largest_suns", "suns", "Largest mass it ever had"), ("top_km_s", "km/s", "Highest speed of rotation today"),
         ("half_kpc", "kpc", "Radius that holds half of its mass today"), ("sound", "", "Whether it has enough particles to be trusted by itself, after van den Bosch & Ogiya 2018 (arXiv:1801.05427)"),
         ("far_kpc", "kpc", "Distance from the middle of the halo"), ("x_kpc", "kpc", "Place beside the middle"), ("y_kpc", "kpc", "Place beside the middle"),
         ("z_kpc", "kpc", "Place beside the middle"), ("entered_gyr", "billion years ago", "When it first came into the halo"),
         ("largest_gyr", "billion years ago", "When it was heaviest")],
        zip(k["mass"], k["peak"], k["top"], k["half_kpc"], trusted(parts[best], k), k["far_kpc"], k["x"], k["y"], k["z"], k["entered_ago"], k["peaked_ago"]), REPORT)
    setting = lambda n: "main" if n in detail else n if n in ("RAMSES", "GIZMO") else "reference" if n in ("plain", "beside GIZMO") else "changed"
    runs = table(
        "All runs of this halo", "The runs with something changed have the light particles of the first main run and a coarser lattice around them, "
        "and so has the run with RAMSES. Each of these belongs beside the run called plain. The run with GIZMO and one with shorter steps have the light particles of the second main run. "
        "These two belong beside the run called beside GIZMO.",
        [("run", "", "Run"), ("kind", "", "main, reference, changed, or the public code that made it"), ("particle_suns", "suns", "Mass of the lightest particles"),
         ("particles", "1", "All particles"), ("inside", "1", "Particles in the halo today"), ("softening_kpc", "kpc", "Below this distance gravity is weakened"),
         ("mass_suns", "suns", "Mass within 200 times the critical density"), ("radius_kpc", "kpc", "Radius of that sphere"),
         ("top_km_s", "km/s", "Highest speed of rotation"), ("top_kpc", "kpc", "Where it is"), ("concentration", "1", "That radius over the one of the bend in the profile"),
         ("clumps", "1", "Small clumps of at least 20 particles in it"), ("half_gyr", "billion years ago", "When it first had half its mass"),
         ("hours", "h", "Time the run took"), ("threads", "1", "With so many threads")],
        [(n, setting(n), r["particle"], sum(r["particles"]), t["particles"], r["softening_kpc"], t["mass"], t["radius_kpc"], t["top"], t["top_kpc"], t["fits"]["nfw"],
          t["clumps"]["inside"], half(r["rows"]), r["seconds"] / 3600.0 if "seconds" in r else None, r.get("threads")) for n in others for r in (parts[n],) for t in (r["today"],)], REPORT)
    ramses = table(
        "Growth beside RAMSES", "The same start carried on by the public code RAMSES (Teyssier 2002) over the run called plain.",
        [("z", "1", "Redshift"), ("mass", "1", "Mass over the one in the run of this project"), ("radius", "1", "Radius over the one in that run")],
        [(r["z"], r["mass"], r["radius"]) for r in q["ramses"]["growth"]], REPORT)
    return dict(growth=growth, rotation=rotation, profile=profile, sun=sun, clumps_by_speed=speeds, clumps_by_mass=masses, published_halos=others_, four_halos=more, small_clumps=small, runs=runs, ramses=ramses,
                comparisons=comparisons(res["results"]["beside"]))


def trusted(run, k):
    """milky_way_sky.sound, which needs NumPy, for the clumps of a list."""
    return [m / run["particle"] > 80.0 * (p / run["particle"]) ** 0.2 and r > 6.9 * run["softening_kpc"] for m, p, r in zip(k["mass"], k["peak"], k["half_kpc"])]


def half(rows):
    """Time before today at which the main ancestor first had half of its mass [billion years]."""
    top, last = 0.0, None
    for r in rows:
        if r["critical"] >= 0.5 * rows[-1]["critical"]:
            if last is None:
                return rows[-1]["age"] - r["age"]
            w = (0.5 * rows[-1]["critical"] - top) / (r["critical"] - top)
            return rows[-1]["age"] - (last + w * (r["age"] - last))
        if r["critical"] > top:
            top = r["critical"]
        last = r["age"]


def comparisons(rows, title="Next to published halos and the Milky Way", report=REPORT):
    return table(
        title, "Every comparison on the page.",
        [("quantity", "", "Quantity"), ("unit", "", "Its unit"), ("with", "", "What it is compared with"), ("here", "1", "In this halo"), ("there", "1", "There"),
         ("low", "1", "One sigma lower"), ("high", "1", "One sigma higher"), ("sigma", "sigma", "Distance in sigmas of a Gaussian"),
         ("verdict", "", "agrees below two sigma, strained below three, disagrees above"), ("note", "", "What to keep in mind"), ("source", "", "Paper")],
        [(r["what"], r["unit"], r["kind"], r["here"], r["there"], r["low"], r["high"], r["sigma"], verdict(math.erfc(r["sigma"] / math.sqrt(2.0))) if r["test"] else "chosen", r["note"], r["source"])
         for r in rows], report)


# -- the numbers in the text -------------------------------------------------------------------------------
def numbers(res, box):
    """box : the numbers of the page of the whole box (runs/today/data.json)"""
    q, parts, detail = res["results"], res["parts"], names(res)
    best = detail[-1]
    t, rows, c = parts[best]["today"], parts[best]["rows"], q["clumps"][best]
    first, middle = parts[detail[0]]["today"], parts[detail[1]]["today"]
    small, end = parts[f"small clumps, {best}"], rows[-1]["age"]
    sun, ramses, gizmo = q["milky"][best], q["ramses"], q["gizmo"]
    at = lambda kind, above: next(r for r in c[kind] if r["above"] == above)
    apart = lambda s, r: 100.0 * max(abs(v / w - 1.0) for v, w, far in zip(_speeds(s), _speeds(t), t["edges_kpc"]) if r <= far <= 300.0)
    changes = {n: b for n, b in q["changes"].items()}
    gone, crowd, others = small["heaviest_gone"], q["crowd"], [r["within_r50"] for r in q["others"]["halos"][1:]]
    big = [m for m in q["mergers"][best] if m["share"] >= 0.1]
    out = dict(
        mass_suns=t["mass"], mass_trillion=t["mass"] / 1e12, radius_kpc=t["radius_kpc"], radius_kly=t["radius_kpc"] * KPC_LY / 1e3, across_mly=2.0 * t["radius_kpc"] * KPC_LY / 1e6,
        inside=t["particles"], particle_suns=parts[best]["particle"], particle_million=parts[best]["particle"] / 1e6, lighter=box["particle_suns"] / parts[best]["particle"],
        before_particles=t["mass"] / box["particle_suns"], box_particle_billion=box["particle_suns"] / 1e9, particles_million=sum(parts[best]["particles"]) / 1e6,
        softening_kpc=parts[best]["softening_kpc"], softening_ly=parts[best]["softening_kpc"] * KPC_LY, softening_kly=parts[best]["softening_kpc"] * KPC_LY / 1e3,
        certain_kpc=t["certain_kpc"][0], certain_kly=t["certain_kpc"][0] * KPC_LY / 1e3, box_mly=box["box_mly"], box_mpc=box["box_mpc"], cell_mly=box["cell_mly"],
        age_today_gyr=end, half_gyr=half(rows), half_fakhouri=q["growth"]["half_fakhouri"], half_correa=q["growth"]["half_correa"],
        top=t["top"], top_kpc=t["top_kpc"], top_kly=t["top_kpc"] * KPC_LY / 1e3, speed=t["speed"], concentration=t["fits"]["nfw"], concentration_mean=q["profile"]["expected"],
        axis_middle=t["axes"][0], axis_short=t["axes"][1], clumps=t["clumps"]["inside"], clumps_percent=100.0 * t["clumps"]["share"],
        listed=len(small["list"]["mass"]), within_kpc=small["within_kpc"], within_kly=small["within_kpc"] * KPC_LY / 1e3,
        could=small["now"][0], could_gone=small["gone"][0], could_left=q["galaxies"][best]["left"][-1], could_sound=q["galaxies"][best]["sound"], could_million=small["peaks"][0] / 1e6, gone_percent=100.0 * small["share_gone"],
        gone_heaviest_billion=gone["mass"][0] / 1e9, gone_heaviest_gyr=gone["ago"][0],
        tried=len(res["tries"]), choices=res["choice"]["counts"]["of_the_mass"], alone=res["choice"]["counts"]["alone"], halos=res["choice"]["of"],
        detail_mass_percent=100.0 * abs(middle["mass"] / t["mass"] - 1.0), detail_top_percent=100.0 * abs(middle["top"] / t["top"] - 1.0),
        detail_apart_percent=apart(middle, middle["certain_kpc"][0]), first_apart_percent=apart(first, first["certain_kpc"][0]), first_certain_kpc=first["certain_kpc"][0],
        middle_certain_kpc=middle["certain_kpc"][0], first_certain_kly=first["certain_kpc"][0] * KPC_LY / 1e3, middle_certain_kly=middle["certain_kpc"][0] * KPC_LY / 1e3,
        ramses_mass_percent=100.0 * abs(ramses["mass"] - 1.0), ramses_apart_percent=100.0 * ramses["worst"], ramses_from_kpc=ramses["from_kpc"], ramses_from_kly=ramses["from_kpc"] * KPC_LY / 1e3,
        gizmo_mass_percent=100.0 * abs(gizmo["mass"] - 1.0), gizmo_apart_percent=100.0 * gizmo["worst"], gizmo_from_kpc=gizmo["from_kpc"], gizmo_from_kly=gizmo["from_kpc"] * KPC_LY / 1e3,
        gizmo_clumps=gizmo["in_r50"][0], gizmo_clumps_here=gizmo["in_r50"][1], short_clumps=q["short steps"]["in_r50"][0], **{f"other_{i}": r["counted"] for i, r in enumerate(others, 1)}, usual_low=min(r["expected"] for r in others), usual_high=max(r["expected"] for r in others),
        changes=len(changes), changes_mass_percent=100.0 * max(abs(b["mass"] - 1.0) for b in changes.values()), changes_worst_percent=100.0 * max(b["worst"] for b in changes.values()),
        speed_counted=at("by_speed", 0.15)["counted"], speed_expected=at("by_speed", 0.15)["expected"], mass_counted=at("by_mass", 1e-3)["counted"],
        mass_expected=at("by_mass", 1e-3)["expected"], early_percent=100.0 * (1.0 - q["few left"]["early"]),
        crowd=crowd["of"], crowd_mean=crowd["mean"], crowd_low=crowd["low"], crowd_high=crowd["high"], crowd_here=crowd["counted"], crowd_as_few=crowd["as_few"],
        crowd_denser=crowd["denser"], crowd_third=crowd["third"]["mean"],
        came=q["few left"]["came"][0]["counted"], came_expected=q["few left"]["came"][0]["expected"], came_left=q["few left"]["came"][0]["left"],
        once=q["few left"]["once"][0]["counted"], once_expected=q["few left"]["once"][0]["expected"],
        sun_model=sun["drawn in"]["at_sun"], sun_left=sun["left as it was"]["at_sun"], sun_measured=sun["measured_at_sun"],
        sun_off_percent=100.0 * sun["drawn in"]["off"], sun_dense=sun["drawn in"]["dense"], sun_slope=sun["drawn in"]["slope"], sun_slope_measured=sun["measured_slope"],
        merger_gyr=big[0]["came_ago"], merger_percent=100.0 * big[0]["share"], merger_billion=big[0]["mass"] / 1e9, merger_gone_gyr=big[0]["gone_ago"], disk_kpc=DISK,
        wide_million=parts["larger region"]["particle"] / 1e6, processor_hours=parts[best]["seconds"] * parts[best]["threads"] / 3600.0,
        pick_gyr=end - next(r["age"] for r in rows if r["z"] <= res["settings"]["pick"]["since"] + 1e-3), maps=sum(len(v["epochs"]) for v in res["maps"]["views"]))
    for name, key in (("Nadler et al. 2020", "nadler"), ("Tan et al. 2025", "tan")):
        many, low, high = SATELLITES[name]
        out.update({f"satellites_{key}": many, f"satellites_{key}_low": many - low, f"satellites_{key}_high": many + high})
    return {k: rnd(v) for k, v in out.items()}


def _speeds(t):
    return [math.sqrt(4.30091e-6 * max(m, 1.0) / r) for m, r in zip(t["within"], t["edges_kpc"])]


def shown(res):
    """What the page needs of the maps besides the images."""
    m, best = res["maps"], names(res)[-1]
    rows = {round(r["a"], 9): r for r in res["parts"][best]["rows"]}
    age = lambda a: next((r["age"] for k, r in rows.items() if abs(k - a) < 1e-8), None)
    first = min(rows)
    early = lambda a: rows[first]["age"] * (a / first) ** 1.5                       # matter alone drives space apart then
    return dict(views=m["views"], centre=m["centre"], a=m["a"], age=[rnd(age(a) or early(a)) for a in m["a"]],
                radius=[rnd(r["radius_kpc"] / 1e3 / a) if (r := rows.get(round(a, 9))) else None for a in m["a"]],
                mass=[r["critical"] if (r := rows.get(round(a, 9))) else None for a in m["a"]], marks=res["parts"][f"small clumps, {best}"]["marks"], sha256=m["sha256"])


def records(out):
    """The records of the halo and of the small galaxies around it."""
    return [json.loads((Path(out) / name).read_text(encoding="utf8")) for name in (RECORD, sv.RECORD)]


def compute(out, both=None):
    res, small = both or records(out)
    box = json.loads((Path(out) / "today" / "data.json").read_text(encoding="utf8"))["numbers"]
    return json.loads(dump(dict(format=FORMAT, note="Six significant digits. Built by validation/milky_way_view.py from milky_way_check.json and satellites_check.json.",
                                numbers={**numbers(res, box), **sv.numbers(small)}, runs=names(res), map=shown(res), sky=sv.shown(small), tables={**tables(res), **sv.tables(small, comparisons)})))


# -- the files ------------------------------------------------------------------------------------------------
def dictionary(data):
    lines = ["# Data files of the halo up close", "",
             "Written by `python -m validation.milky_way_view` from `UniverseSim`. Do not edit by hand. Each CSV has one header row "
             "and plain numbers with six significant digits. A blank cell means the quantity does not exist there, or that a run has too few particles for it. "
             "[data.json](data.json) holds the same tables with these descriptions, and [MilkyWay.html](../MilkyWay.html) draws them. "
             f"[{REPORT}](../../{REPORT}) explains the results.", ""]
    return "\n".join(lines + described(data["tables"])) + "\n"


def comparison_table(t):
    out = ['<div class="scroll"><table class="words both"><thead><tr><th>Quantity</th><th>Compared with</th><th>This halo</th><th>There</th><th>Result</th></tr></thead><tbody>']

    def text(v, unit):
        if unit == "suns":
            return f"{v / 1e12:.2f} trillion suns"
        return f"{v:.2f}".rstrip("0").rstrip(".") if abs(v) < 10 else f"{v:.1f}".removesuffix(".0") if abs(v) < 100 else f"{v:.0f}"
    for r in rows_of(t):
        unit = f" {r['unit']}" if r["unit"] not in ("", "suns") else ""
        minus = lambda s: s.replace("-", "\u2212")
        mark = (f'<span class="mark"><svg width="14" height="14" viewBox="0 0 14 14" aria-hidden="true">{ICONS[r["verdict"]]}</svg>{r["verdict"].capitalize()} · {r["sigma"]:.1f} σ</span>'
                if r["verdict"] in ICONS else '<span class="mark">Picked for it</span>')
        source = r["source"].split(", arXiv:")
        out.append(f'<tr><td>{escape(r["quantity"])}<small>{escape(r["note"])}</small></td><td>{escape(r["with"][0].upper() + r["with"][1:])}<small><a href="https://arxiv.org/abs/{source[1]}">{escape(source[0])}</a></small></td>'
                   f'<td>{minus(text(r["here"], r["unit"]))}{escape(unit)}</td><td>{minus(text(r["low"], r["unit"])).replace(" trillion suns", "")} to {minus(text(r["high"], r["unit"]))}{escape(unit)}</td><td>{mark}</td></tr>')
    return "\n".join(out) + "\n</tbody></table></div>"


def outputs(data, maps, skies):
    files = {f"{FOLDER}/{name}.csv": as_csv(t) for name, t in data["tables"].items()}
    files[f"{FOLDER}/data.json"] = dump(data) + "\n"
    files[f"{FOLDER}/README.md"] = dictionary(data)
    files[PAGE] = filled(TEMPLATE, data, dict(COMPARISONS=comparison_table(data["tables"]["comparisons"]), SATELLITES=comparison_table(data["tables"]["satellite_comparisons"]), FILES=file_table(data, FOLDER),
                                              MAPS=json.dumps(maps, separators=(",\n", ":")), SKIES=json.dumps(skies, separators=(",\n", ":"))))
    return files


def replay(out):
    """Check the maps, the files and the page against the records."""
    out = Path(out)
    res, small = records(out)
    data, page = compute(out, (res, small)), (out / PAGE).read_text(encoding="utf8")
    files = outputs(data, checked(maps_in(page), res["maps"]), sv.checked(sv.skies_in(page), small["pictures"]))
    for rel, text in files.items():
        if (out / rel).read_bytes() != text.encode("utf8"):
            raise ValueError(f"{rel} is stale; run python -m validation.milky_way_view")
    extra = {p.name for p in (out / FOLDER).iterdir()} - {Path(r).name for r in files}
    if extra:
        raise ValueError(f"Unexpected files {sorted(extra)}")
    return data


def main():
    cli = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    cli.add_argument("--out", type=Path, default=Path("runs"))
    cli.add_argument("--maps", type=Path, help="maps.json in the store of milky_way_check")
    cli.add_argument("--skies", type=Path, help="pictures.json in the store of satellites_check")
    args = cli.parse_args()
    res, small = records(args.out)
    page = (args.out / PAGE).read_text(encoding="utf8") if (args.out / PAGE).exists() else ""
    maps, skies = (json.loads(file.read_text(encoding="ascii")) if file else inside(page) for file, inside in ((args.maps, maps_in), (args.skies, sv.skies_in)))
    checked(maps, res["maps"])
    sv.checked(skies, small["pictures"])
    (args.out / FOLDER).mkdir(exist_ok=True)
    for rel, text in outputs(compute(args.out, (res, small)), maps, skies).items():
        (args.out / rel).write_bytes(text.encode("utf8"))
        print(f"{len(text.encode('utf8')):>9,}  {rel}")


if __name__ == "__main__":
    main()
