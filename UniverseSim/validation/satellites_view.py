"""The small galaxies on the page of the halo up close: their tables, the numbers in the text and the two maps.

Every number comes from runs/satellites_check.json (satellites_check.py). milky_way_view.py builds the page with them.
Standard library only.
"""
import base64
import hashlib
import json
import math

from .early_view import rnd, table
from .today_view import MPC_LY

RECORD, REPORT = "satellites_check.json", "SATELLITES.md"
SLOT = '<script type="application/json" id="skies">'
SHORT = {"Nadler et al. 2020": "nadler", "Manwadkar & Kravtsov 2022": "manwadkar", "Garrison-Kimmel et al. 2017": "garrison", "Danieli et al. 2023": "danieli", "Moster et al. 2013": "moster"}
ARXIV = {"Nadler et al. 2020": "1912.03303", "Manwadkar & Kravtsov 2022": "2112.04511", "Garrison-Kimmel et al. 2017": "1603.04855", "Danieli et al. 2023": "2210.14233", "Moster et al. 2013": "1205.5807"}
WAYS = {"still there": "there", "by its orbit": "orbit", "by chance": "chance", "all": "all"}        # ways to count, and the end of their columns
SUN = 4.8                                    # magnitude of the Sun in the rules


def light(magnitude):
    """Light in suns."""
    return 10.0 ** (0.4 * (SUN - magnitude))


def checked(skies, about):
    """The two maps, if they are the ones of the record."""
    if len(skies) != len(about["runs"]) or hashlib.sha256(b"".join(base64.b64decode(v, validate=True) for v in skies)).hexdigest() != about["sha256"]:
        raise ValueError(f"The maps of the small galaxies are not those of {RECORD}")
    return skies


def skies_in(page):
    start = page.index(SLOT) + len(SLOT)
    return json.loads(page[start:page.index("</script>", start)])


def names(res):
    """The finest run with a galaxy, and the other halos that were run with one and without."""
    best, *others = res["settings"]["halos"]
    return best, others


def tables(res, compared):
    """compared : makes the table of the comparisons out of their rows"""
    q, parts, (best, others), main, way = res["results"], res["parts"], names(res), res["settings"]["main"], res["settings"]["way"]
    s, k, n = parts[best]["small"], q["satellites"], q["numbers"][best]
    far = [math.sqrt(sum(v[i] ** 2 for v in s["place"])) for i in range(len(s["peak"]))]
    rule = f"{main}, arXiv:{ARXIV[main]}"
    place = [("x_kpc", "kpc", "Place beside the middle, in the plane of the disk"), ("y_kpc", "kpc", "Place beside the middle, in the plane of the disk"), ("z_kpc", "kpc", "Height over the plane of the disk")]
    orbit = [("closest_kpc", "kpc", "Closest distance to the middle on its orbit, in the pull of this halo and its galaxy as they are today"), ("farthest_kpc", "kpc", "Farthest distance on that orbit")]
    small = table(
        "The small clumps as galaxies", f"Every clump that came into the halo and once weighed more than {q['least'][best] / 1e6:.0f} million suns, in the run with the most detail and with a galaxy in the middle. "
        f"The light follows from the largest mass by the rule of {rule}. What tides leave of a clump and of its stars follows from its orbit by the formulas of Errani & Navarro 2021 (arXiv:2011.07077) and Errani et al. 2022 (arXiv:2111.05866).",
        [("there", "", "Whether the run still has the clump today"), ("magnitude", "mag", "Brightness in visible light today. Blank if less than one sun of stars is left"), ("light_suns", "suns", "The same as light of so many suns"),
         ("magnitude_before", "mag", "Brightness before tides took stars from it"), ("stars_left", "1", "Share of its stars that are left"), ("mass_left", "1", "Share of its largest mass that is left: by the formula, or in the run if that is more"),
         ("chance", "1", "For comparison, the chance that it is there by Nadler et al. 2019 (arXiv:1809.05542), who do not use its orbit. 1 if the run has it, 0 if the galaxy tore it apart and if it is not between 10 and 300 kpc"),
         ("largest_suns", "suns", "Largest mass that it ever had"), ("mass_suns", "suns", "Mass in the run today, or when the run had it last"), ("came_gyr", "billion years ago", "When it came into the halo"),
         ("orbits", "1", "Orbits that it has made since then"), ("far_kpc", "kpc", "Distance from the middle today")]
        + place + orbit + [("half_kpc", "kpc", "Radius that would hold half of its light in space, from the brightness"), ("turn_km_s", "km/s", "Speed of a circular orbit there. Blank if the run has lost the clump")],
        [(i < s["there"], k["light"][i], None if k["light"][i] is None else light(k["light"][i]), k["before"][i], k["stars"][i], k["left"][i], k["chance"][i], s["peak"][i], s["mass"][i], k["ago"][i], k["orbits"][i], far[i],
          *(v[i] for v in s["place"]), k["low"][i], k["high"][i], k["half_kpc"][i], k["turn"][i]) for i in range(len(far))], REPORT)
    real = table(
        "The known satellites of the Milky Way", "The confirmed ones within 300 kpc, from the Local Volume Database (Pace 2025, arXiv:2411.07424), release 1.1.3. The orbits are worked out here in the pull of this halo and its galaxy. "
        "The errors of distance and motion go into their range.",
        [("name", "", "Name"), ("magnitude", "mag", "Brightness in visible light"), ("light_suns", "suns", "The same as light of so many suns"), ("far_kpc", "kpc", "Distance from the centre of the Milky Way")] + place
        + [("half_kpc", "kpc", "Radius that holds half of its light in space, 4/3 of the measured one on the sky"), ("turn_km_s", "km/s", "Speed of a circular orbit there, from the spread of the speeds of its stars (Wolf et al. 2010, arXiv:0908.2995)"),
           ("turn_down", "km/s", "One sigma down"), ("turn_up", "km/s", "One sigma up"), orbit[0], ("closest_low", "kpc", "One sigma nearer"), ("closest_high", "kpc", "One sigma farther"), orbit[1]],
        [(r["name"], r["light"], light(r["light"]), r["far"], *r["place"], r["half_kpc"], *r["turn"], *((r["low"][1], r["low"][0], r["low"][2], r["high"]) if "low" in r else (None,) * 4)) for r in q["known"]], REPORT)
    bright = [(-18.0 + 0.5 * i) for i in range(len(q["sky"]["known"]))]
    others_ = [w for w in WAYS if w != way]
    meant = {"still there": "only in clumps that the run still has", "by its orbit": "with what tides leave of each clump on its orbit", "by chance": "the lost clumps counted by the chance of Nadler et al. 2019 (arXiv:1809.05542)", "all": "as if no clump had dissolved"}
    numbers_ = table(
        "Number of small galaxies by brightness", "Around this halo and around the Milky Way, within 300 kpc and brighter than each magnitude. Each clump counts with the stars that tides leave it on its orbit, also those that the run has lost.",
        [("magnitude", "mag", "Brighter than this"), ("light_suns", "suns", "The same as light of so many suns"), ("known", "1", "Known satellites of the Milky Way"),
         ("expected", "1", "Satellites of the Milky Way with those that nobody can have seen yet (Tan et al. 2025, arXiv:2509.12313)")]
        + [(SHORT[r], "1", f"Small galaxies here by the rule of {r}, arXiv:{ARXIV[r]}") for r in n]
        + [(f"{SHORT[main]}_{WAYS[w]}", "1", f"By the rule of {main}, {meant[w]}") for w in others_]
        + [("complete", "1", f"Share of them, by that rule, whose clumps once weighed more than {q['least'][best] / 1e6:.0f} million suns")],
        [(m, light(m), q["sky"]["known"][i], q["sky"]["counted"][i], *(v[way][i] for v in n.values()), *(n[main][w][i] for w in others_), q["sky"]["complete"][main][best][i]) for i, m in enumerate(bright)], REPORT)
    d = q["distances"]
    away = table(
        "Where the small galaxies are", "Shares of the small galaxies within a distance, and of those whose orbits lead there. Here those brighter than magnitude -4, next to those of the Milky Way that are brighter than -8, which are all known.",
        [("radius_kpc", "kpc", "Distance from the middle")]
        + [(f"{kind}_{WAYS[w]}", "1", f"{text}, {meant[w]}") for kind, text in (("far", "Share within it today"), ("low", "Share of those whose orbits lead within it")) for w in WAYS]
        + [("far_known", "1", "Share within it today, known satellites"), ("low_known", "1", "Share of those whose orbits lead within it, known satellites"), ("far_expected", "1", "Share within it, Milky Way with the unseen ones (Tan et al. 2025, arXiv:2509.12313)")],
        [(r, *(d[kind][w][i] for kind in ("far", "low") for w in WAYS), d["far"]["known"][i], d["low"]["known"][i], d["tan"][i]) for i, r in enumerate(d["radius"])], REPORT)
    g = q["galaxy"]
    effect = table(
        "What the pull of the galaxy does to the clumps", "Clumps of 20 particles or more today in runs of the same halos without and with a galaxy, next to the 12 halos of Kelley et al. 2019 (arXiv:1811.12413).",
        [("halo", "", "Run, or all of them together"), ("within_kpc", "kpc", "Within this distance"), ("without", "1", "Clumps without the galaxy"), ("with", "1", "Clumps with it"), ("ratio", "1", "With over without"),
         ("error", "1", "One sigma by chance"), ("published", "1", "The same in the published halos, mean"), ("published_scatter", "1", "Its scatter from halo to halo")],
        [(name, r["within"], r["alone"], r["beside"], r["ratio"], r["error"], g["published"]["mean"][i], g["published"]["scatter"][i]) for name, some in (*g["each"].items(), ("all together", g["together"])) for i, r in enumerate(some)], REPORT)
    d = q["drawn"][best]
    pulled = table(
        "How the galaxy draws the dark matter in", "In the run with the most detail, next to the formula of Cautun et al. 2020 (arXiv:1911.04557).",
        [("radius_kpc", "kpc", "Distance from the middle"), ("run", "1", "Matter within it with the galaxy over that without it, both without the galaxy itself"), ("formula", "1", "The same by the formula"),
         ("speed_km_s", "km/s", "Speed of a circular orbit by the dark matter and the galaxy together")],
        zip(d["radius"], d["run"], d["formula"], d["speed"]), REPORT)
    kind = lambda n_: "main" if n_ == best else "other halo" if n_ in others[1:] else "reference" if n_ in others else "changed"
    runs = table(
        "The runs with a galaxy", f"They go on from the runs without one at redshift 3. The runs with something changed belong beside {others[0]}.",
        [("run", "", "Run"), ("kind", "", "main, reference, other halo or changed"), ("particle_suns", "suns", "Mass of the lightest particles"), ("softening_kpc", "kpc", "Below this distance gravity is weakened"),
         ("mass_suns", "suns", "Mass of the matter within 200 times the critical density, without the galaxy itself"), ("radius_kpc", "kpc", "Radius of that sphere"), ("top_km_s", "km/s", "Highest speed of rotation by that matter alone"),
         ("top_kpc", "kpc", "Where it is"), ("concentration", "1", "That radius over the one of the bend in the profile"), ("middle_axis", "1", "Middle over longest axis of the halo"), ("short_axis", "1", "Shortest over longest axis"),
         ("there", "1", "Clumps that once had 64 particles and are there today"), ("came", "1", "All that came in"), ("bright", "1", f"Small galaxies brighter than magnitude -8 by the rule of {main}, {meant[way]}"), ("bright_chance", "1", f"The same with {meant['by chance']}"), ("hours", "h", "Time the run took from redshift 3 on, with 4 threads")],
        [(n_, kind(n_), p["particle"], p["softening_kpc"], t["mass"], t["radius_kpc"], t["top"], t["top_kpc"], t["fits"]["nfw"], *t["axes"], p["small"]["there"], len(p["small"]["peak"]),
          *(q["numbers"][n_][main][w][bright.index(-8.0)] for w in (way, "by chance")), p["seconds"] / 3600.0) for n_ in (*res["settings"]["halos"], *res["settings"]["changes"]) for p in (parts[n_],) for t in (p["today"],)], REPORT)
    return dict(small_galaxies=small, known_satellites=real, galaxies_by_brightness=numbers_, galaxies_by_distance=away, effect_of_galaxy=effect, matter_drawn_in=pulled, runs_with_galaxy=runs, satellite_comparisons=compared(q["beside"], "Small galaxies next to those of the Milky Way", REPORT))


def numbers(res):
    """Numbers for the text."""
    q, parts, (best, others), main, way = res["results"], res["parts"], names(res), res["settings"]["main"], res["settings"]["way"]
    i = {m: int(round(2.0 * (m + 18.0))) for m in (-8.0, -5.0, -2.0)}
    n, s, t, f = q["numbers"][best], parts[best]["small"], parts[best]["today"], q["formula"]["without"]
    by, near = {r: v[way] for r, v in n.items()}, {r["within"]: r for r in q["galaxy"]["together"]}
    others_ = [v[i[-8.0]] for r, v in by.items() if r != main]
    out = dict(
        galaxy_billion=res["settings"]["galaxy"]["mass"] / 1e9, sat_known=q["sky"]["known"][-1], sat_total=q["sky"]["total"][0], sat_total_low=q["sky"]["total"][0] - q["sky"]["total"][1], sat_total_high=q["sky"]["total"][0] + q["sky"]["total"][2],
        sat_least_million=q["least"][best] / 1e6, sat_there=s["there"], sat_lost=len(s["peak"]) - s["there"], sat_came=len(s["peak"]), sat_mass_trillion=t["mass"] / 1e12,
        sat_bright=by[main][i[-8.0]], sat_bright_known=q["sky"]["known"][i[-8.0]], sat_bright_low=min(others_), sat_bright_high=max(others_), sat_bright_lost_percent=100.0 * (1.0 - n[main]["still there"][i[-8.0]] / by[main][i[-8.0]]),
        sat_lit=q["lit"][best]["there"] + q["lit"][best]["lost"], sat_lit_most=max(d["left"][-1] for d in q["dates"]), sat_middle=by[main][i[-5.0]], sat_middle_expected=q["sky"]["counted"][i[-5.0]], sat_faint=by[main][i[-2.0]], sat_faint_expected=q["sky"]["counted"][i[-2.0]],
        sat_bright_suns=float(f"{light(-8.0):.2g}"), sat_middle_suns=float(f"{light(-5.0):.2g}"), sat_faint_suns=light(-2.0), sat_halos=1 + len(others), sat_changes=len(res["settings"]["changes"]),
        formula_lost=f["lost"]["of"], formula_left=f["lost"]["left"], formula_there=f["lost"]["both"] + f["lost"]["missed"],
        single_of=q["singles"]["of"], single_grown=q["singles"]["bright"]["grown"] / len(others),
        drawn_sun=q["drawn"][best]["at_sun"], drawn_run=100.0 * (q["drawn"][best]["run"][2] - 1.0), drawn_formula=100.0 * (q["drawn"][best]["formula"][2] - 1.0),
        flat_known=q["flatness"]["known"], flat_here=q["flatness"]["mean"], flat_least=min(v[1] for v in q["flatness"]["halos"].values()), flat_most=max(v[1] for v in q["flatness"]["halos"].values()),
        flat_random_percent=100.0 * q["flatness"]["random_share"], flat_of=q["flatness"]["of"],
        **{f"sat_halo_{j + 1}": q["numbers"][h][main][way][i[-8.0]] for j, h in enumerate((best, *others[1:]))},
        round_without=parts[f"without, {best}"]["today"]["axes"][1], round_with=t["axes"][1],
        sat_speed=q["alike"]["here"]["speed"], sat_speed_known=q["alike"]["there"]["speed"], sat_speed_of=q["alike"]["here"]["of"], sat_speed_known_of=q["alike"]["there"]["of"])
    for r, v in near.items():
        j = list(near).index(r)
        out.update({f"left_{r:.0f}": 100.0 * v["ratio"] if v["ratio"] is not None else 0.0, f"left_{r:.0f}_published": 100.0 * q["galaxy"]["published"]["mean"][j]})
    d, at = q["distances"], q["distances"]["radius"].index
    for name, kind, r in (("within_100", "far", 100.0), ("come_50", "low", 50.0)):
        out.update({f"{name}{end}": 100.0 * d[kind][w][at(r)] for end, w in (("", way), ("_there", "still there"), ("_chance", "by chance"), ("_known", "known"))})
    out.update(within_100_expected=100.0 * d["tan"][at(100.0)], shell_kly=10.0 * round(0.1 * MPC_LY / 1e4))
    return {k: rnd(v) for k, v in out.items()}


def shown(res):
    """What the page needs of the maps besides the images."""
    p = res["pictures"]
    return {k: p[k] for k in ("half", "pixels", "low", "high")}
