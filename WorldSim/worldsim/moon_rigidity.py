"""T15j. Local sensitivity of the measured tidal response to rigidity.

Gevorgyan (2026, doi:10.1093/mnras/stag2068, sections 6.2 and 6.4)
motivates testing inner-core rigidity at fixed density and geometry. Compare
with the same perturbation in the soft layer and overlying mantle. This
is a Love-number sensitivity, not a reconstruction of the effective modes.
"""
import argparse
import json
import math

from . import love, moon_creep, moon_love, moon_soft_layer as layer
from .moon_laser import LONG_DAYS, SHORT_DAYS, source_hash

EVIDENCE = layer.EVIDENCE.with_name("moon_rigidity.json")
PERIODS = (*SHORT_DAYS[1:], *LONG_DAYS)
ZONES = ("inner_core", "soft_layer", "mantle")


def rescale(model, zone, factor):
    """Change unrelaxed shear modulus alone, before evaluating the creep laws."""
    if zone not in ZONES or not (factor > 0 and math.isfinite(factor)):
        raise ValueError("Invalid layer or factor")
    body = model["body"]
    inner = min(s.r_in for s in body.segments if s.liquid)
    core, top = model["basal_m"]
    lo, hi = {"inner_core": (0, inner), "soft_layer": (core, top),
              "mantle": (top, model["moho_m"])}[zone]
    if not lo < hi or not {lo, hi}.issubset({s.r_in for s in body.segments}):
        raise ValueError("Expected a nonempty zone bounded by layer interfaces")
    segments = []
    for s in body.segments:
        if lo <= s.r_in and s.r_out <= hi:
            if s.liquid or s.creep is not None:
                raise ValueError("Expected unrelaxed solid layers")
            s = love.Segment(s.r_in, s.r_out, s.rho_in, s.rho_out, s.k_in, s.k_out,
                             s.mu_in * factor, s.mu_out * factor)
        segments.append(s)
    return dict(model, body=love.Body(segments))


def slope(model, params, zone, days, delta, step):
    """d ln(Re k2) and d ln(-Im k2) per d ln(mu) by central differences."""
    if not (math.isfinite(delta) and 0 < delta < 1):
        raise ValueError("Expected 0 < log step < 1")
    def sample(d):
        k, _ = moon_creep.response(rescale(model, zone, math.exp(d)), params, days, h_max=step)
        if not (k.real > 0 and k.imag < 0):
            raise ValueError("Invalid complex Love number")
        return math.log(k.real), math.log(-k.imag)
    return [(p - m) / (2 * delta) for p, m in zip(sample(delta), sample(-delta))]


def calculate():
    if not moon_love.have_table():
        raise FileNotFoundError("The verified VPREMOON table is required")
    ev = layer.load_evidence()
    models = moon_creep.base_models(moon_love.read_table(moon_love.table_path()))
    rows = []
    for fit in layer.live_picks(ev):
        base = models[fit["model"]]
        if base["body"].segments[0].liquid:
            continue
        model = layer.soften(base, fit["top_km"] * 1000, fit["mu_gpa"] * 1e9)
        for zone in ZONES:
            for days in PERIODS:
                row = dict(model=fit["model"], fit_index=ev["fits"].index(fit), zone=zone, days=days)
                for key, delta, step in (("base", .01, 1000), ("half_delta", .005, 1000),
                                         ("half_step", .01, 500)):
                    row[key] = [round(v, 11) for v in slope(model, fit["params"], zone, days, delta, step)]
                rows.append(row)
    return dict(scan_sha256=source_hash(), table_sha256=moon_love.VPREMOON["sha256"],
                columns=["dln_real_k2", "dln_loss"], per="dln_mu", rows=rows)


def summary(data):
    if data["scan_sha256"] != source_hash() or data["table_sha256"] != moon_love.VPREMOON["sha256"]:
        raise ValueError("Unexpected inputs")
    if data["columns"] != ["dln_real_k2", "dln_loss"] or data["per"] != "dln_mu":
        raise ValueError("Unexpected derivative convention")
    fits = layer.load_evidence()["fits"]
    rows = data["rows"]
    for r in rows:
        if fits[r["fit_index"]]["model"] != r["model"]:
            raise ValueError("Fit belongs to another interior")
        for key in ("base", "half_delta", "half_step"):
            if len(r[key]) != 2 or not all(math.isfinite(v) for v in r[key]):
                raise ValueError("Invalid derivative")
    want = {(name, z, d) for name in ("weber2011", "VPREMOON") for z in ZONES for d in PERIODS}
    if {(r["model"], r["zone"], r["days"]) for r in rows} != want or len(rows) != len(want):
        raise ValueError("Incomplete sensitivity table")
    result = {}
    for zone in ZONES:
        selected = [r for r in rows if r["zone"] == zone]
        result[zone] = dict(
            range_by_column=[[min(v), max(v)] for v in zip(*(r["base"] for r in selected))],
            max_absolute_change={key: max(abs(a-b) for r in selected
                                          for a, b in zip(r["base"], r[key], strict=True))
                                 for key in ("half_delta", "half_step")})
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--recompute", action="store_true", help="Rerun sensitivities at all three resolutions")
    args = parser.parse_args()
    data = calculate() if args.recompute else json.loads(EVIDENCE.read_bytes())
    results = summary(data)
    if args.recompute:
        EVIDENCE.write_text(json.dumps(data, indent=1, allow_nan=False) + "\n", encoding="utf8", newline="\n")
    print(json.dumps(results, indent=2))
