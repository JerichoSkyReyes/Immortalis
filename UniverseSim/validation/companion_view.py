"""The heavy clump that falls into the halo, on the page of the halo up close: its tables, the numbers in the text and the maps.

Every number comes from runs/companion_check.json (companion_check.py). milky_way_view.py builds the page with them.
Standard library only.
"""
import base64
import hashlib
import json
import math

from .early_view import rnd, table
from .satellites_view import light
from .today_view import MPC_LY

RECORD, REPORT = "companion_check.json", "COMPANION.md"
SLOT = '<script type="application/json" id="falls">'
RUNS = ("finest", "coarser")


def checked(falls, about):
    """The maps, if they are the ones of the record."""
    if len(falls) != len(about["epochs"]) or hashlib.sha256(b"".join(base64.b64decode(v, validate=True) for v in falls)).hexdigest() != about["sha256"]:
        raise ValueError(f"The maps of the heavy clump are not those of {RECORD}")
    return falls


def falls_in(page):
    start = page.index(SLOT) + len(SLOT)
    return json.loads(page[start:page.index("</script>", start)])


def shown(res):
    """What the page needs of the maps besides the images."""
    p = res["pictures"]
    return {k: p[k] for k in ("half", "pixels", "low", "high", "trail", "epochs")}


def tables(res, compared):
    """compared : makes the table of the comparisons out of their rows"""
    q, parts, mags, inside = res["results"], res["parts"], res["settings"]["magnitudes"], res["settings"]["inside"]
    run = ("run", "", "finest: particles of 2.3 million suns. coarser: particles of 19 million suns")
    after = ("after_gyr", "billion years", "Time after today. Negative before it")
    way = table(
        "The way of the heavy clump", "Its distance from the galaxy in the middle of the halo, between the epochs of the run by the curve of third degree through places and speeds.",
        [run, after, ("far_kpc", "kpc", "Distance from the galaxy"), ("along_km_s", "km/s", "Speed along the line to the galaxy, negative while it comes nearer")],
        [(n, *v) for n in RUNS for v in zip(*(q["passage"][n]["way"][k] for k in ("t", "far", "along")))], REPORT)
    plus = lambda a, b: None if a is None or b is None else a + b
    dates = table(
        "The halo while the heavy clump passes", "Small galaxies by the rule of Danieli et al. 2023 (arXiv:2210.14233) and with what tides leave of them, between 10 and 300 kpc from the galaxy. Those that came with the heavy clump were within its virial radius "
        "just before it came in. It counts as one of them itself.",
        [run, after, ("heavy_kpc", "kpc", "Distance of the heavy clump. Blank where the run does not find it")]
        + [(f"brighter_{abs(m):.0f}", "1", f"Small galaxies brighter than magnitude {m:g}, the light of {light(m):,.0f} suns") for m in mags]
        + [(f"came_{abs(m):.0f}", "1", f"Those of them that came with the heavy clump") for m in mags]
        + [(f"within_{r:.0f}", "1", f"Those brighter than magnitude -4 within {r:.0f} kpc") for r in inside] + [(f"came_within_{r:.0f}", "1", f"Those of these that came with the heavy clump") for r in inside]
        + [(f"clumps_{r:.0f}", "1", f"Clumps of 20 particles or more within {r:.0f} kpc") for r in inside] + [(f"clumps_came_{r:.0f}", "1", f"Those of them that came with the heavy clump") for r in inside]
        + [("flat", "1", "Flatness of the 14 brightest: shortest over longest axis of their places, middle value in draws from the scatter of the rule"), ("flat_low", "1", "One in six draws is flatter"), ("flat_high", "1", "One in six is thicker"),
           ("flat_rest", "1", "The same for the 14 brightest of those that did not come with the heavy clump"), ("sway_km_s", "km/s", "Mean speed of the matter between 40 and 120 kpc against the galaxy, without what came with the heavy clump")],
        [(n, d["after"], d["far"], *map(plus, d["number"], d["swallowed"]), *map(plus, d["brought"], d["swallowed"]), *map(plus, d["near"]["number"], d["near"]["swallowed"]), *map(plus, d["near"]["brought"], d["near"]["swallowed"]),
          *d["clumps"], *d["clumps_brought"], d["flat"][1], d["flat"][0], d["flat"][2], d["flat_rest"][1], math.hypot(*d["sway"]["rest"])) for n in RUNS for d in parts[n]["dates"]], REPORT)
    shells = res["settings"]["shells"]
    moments = [k for k in ("before", "today", "nearest") if q["together"]["finest"][k]]
    sway = table(
        "How the heavy clump pulls the galaxy out of the middle", "Mean speed of the matter in shells around the galaxy against it, without what came with the heavy clump.",
        [("from_kpc", "kpc", "Inner radius of the shell"), ("to_kpc", "kpc", "Outer radius")] + [(f"{k}_km_s", "km/s", dict(before="Mean of the dates before it came in", today="Around today", nearest="Around the time at which it is nearest")[k]) for k in moments],
        [(a, b, *(q["together"]["finest"][k]["sway_shells"][i] for k in moments)) for i, (a, b) in enumerate(zip(shells, shells[1:]))], REPORT)
    return dict(heavy_clump_way=way, heavy_clump_dates=dates, galaxy_sway=sway, heavy_clump_comparisons=compared(q["beside"], "The heavy clump next to the Large Magellanic Cloud and to published runs", REPORT))
