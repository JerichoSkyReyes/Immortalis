"""Explicit export of the present reference Moon. No universe input."""
import argparse
from pathlib import Path
import json
import math
from . import __version__, constants as c
from .bodies import build_moon
from sim_context import package, save


def export(file):
    raw = Path(file).read_bytes()
    record = json.loads(raw)
    m = record["moon"]
    s = build_moon()
    if (record["worldsim_version"]!=__version__ or
        not math.isclose(m["solid_I_over_MR2"],s.solid_moon_inertia()/(c.M_MOON_KG*c.R_MOON_M**2),
                         rel_tol=1.e-11)):
        raise ValueError("Expected the current mass-fitted Moon")
    context = dict(frame="moon_center_physical",epoch="present_reference",
                   model="mass_fitted_scaffold",radius_m=c.R_MOON_M,
                   mass_kg=m["solid_mass_kg"],GM_m3_s2=c.GM_MOON_M3_S2,
                   surface_g_m_s2=m["surface_gravity_m_s2"],solid_I_over_MR2=m["solid_I_over_MR2"])
    return package("Jericho WorldSim",__version__,raw,c.G,c.G_SIGMA,context)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=Path("outputs/summary.json"))
    p.add_argument("--out",type=Path,default=Path("outputs/world.json"))
    args=p.parse_args()
    if args.out.resolve()==args.source.resolve():
        raise ValueError("Export would replace the source")
    save(args.out,export(args.source))
    print("Saved",args.out)
