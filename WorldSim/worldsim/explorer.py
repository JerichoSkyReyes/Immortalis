"""Build a self-contained reader for the first 84 calibrated interior scenarios."""
from pathlib import Path
import argparse
import json
import math

from . import __version__
from .lunar import CORES, RADII, THICKNESSES, PRESSURE_CASES, Profile
from .lunar_audit import profile_case, garcia_reference, inverse_ambiguity
from .moon_interior import load_crust_scenarios


def samples(profile):
    """Depth, density, gravity, pressure and enclosed mass at real model samples.

    Store both limits at a jump. Pressure and gravity use identical coordinates
    on either side. Width is <= 5 km below the crust and <= 0.5 km inside it.
    """
    rows = []
    for layer in reversed(profile.shells):
        width = layer.r_out-layer.r_in
        n = max(1, math.ceil(width/(500 if layer.zone == "moon_crust" else 5000)))
        radii = [layer.r_in if j==n else layer.r_out-j*(width/n) for j in range(n+1)]
        if layer.r_in < profile.radius-60000. < layer.r_out:
            radii.append(profile.radius-60000.)
        for r in sorted(radii,reverse=True):
            v = profile.at(r)
            point = [round(v["depth_m"]/1e3,6), round(layer.density(r),6),
                     round(v["gravity_m_s2"],8), round(v["pressure_Pa"]/1e9,8),
                     round(v["mass_kg"]/1e22,8)]
            if not rows or point != rows[-1]:
                rows.append(point)
    if (rows[0][0]!=0 or rows[-1][0]!=profile.radius/1000 or
        any(u[0]>v[0] or u[3]>v[3] or u[4]<v[4] for u,v in zip(rows,rows[1:]))):
        raise ArithmeticError("Nonmonotonic profile")
    return rows


def data():
    cases = []
    for rad in RADII:
        for core in CORES:
            for name in list(load_crust_scenarios())+list(PRESSURE_CASES):
                for h in THICKNESSES:
                    row, profile = profile_case(core, name, h, rad)
                    core_layers = [s for s in profile.shells if s.zone=="moon_core"]
                    row["core_km"] = core_layers[-1].r_out/1e3
                    row["inner_km"] = core_layers[0].r_out/1e3 if len(core_layers)==2 else 0.
                    row["samples"] = samples(profile)
                    cases.append(row)
    meta, checks, _ = garcia_reference()
    return dict(cases=cases, reference=meta, checks=checks,
                versions=__version__, alternative=inverse_ambiguity())


def build(out_dir):
    path = Path(out_dir)/"Moon.html"
    path.parent.mkdir(parents=True, exist_ok=True)
    source = Path(__file__).with_name("moon.html.in").read_text(encoding="utf8")
    source=source.replace("</body>", Path(__file__).with_name("viewer_links.html.in").read_text(encoding="utf8")+"</body>")
    payload = json.dumps(data(), ensure_ascii=True, allow_nan=False, separators=(",",":"))
    if source.count("__LUNAR_MODELS__") != 1:
        raise ValueError("Missing payload slot")
    path.write_text(source.replace("__LUNAR_MODELS__", payload.replace("<", r"\u003c")),
                    encoding="utf8", newline="\n")
    return path


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path(__file__).resolve().parents[1]/"outputs")
    print(build(cli.parse_args().out))
