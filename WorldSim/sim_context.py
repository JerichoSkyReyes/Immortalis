"""Optional context exchange v1. Pure standard library, no solver imports.

Usage: python sim_context.py universe.json world.json
The contract compares periods, constants and scale. It cannot apply forces,
change model inputs, load code or assign a world to a point in the volume.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re

SCHEMA = "jericho.sim-context/1"
MAX_BYTES = 65536


def _fields(row, keys):
    if not isinstance(row,dict) or set(row) != set(keys.split()):
        raise ValueError(f"Expected exactly these fields: {keys}")


def _number(x, lower=0., upper=1.e100):
    if type(x) not in (int,float) or not lower < x <= upper or not math.isfinite(x):
        raise ValueError("Invalid number or range")
    return x


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _canonical(data):
    return json.dumps(data,allow_nan=False,sort_keys=True,separators=(",",":")).encode("ascii")


def _near(x,y):
    if not math.isclose(x,y,rel_tol=2.e-10,abs_tol=0.):
        raise ValueError("Derived quantities are inconsistent")


def validate(data):
    _fields(data,"schema project version purpose source_sha256 G_m3_kg_s2 G_sigma_m3_kg_s2 context")
    if data["schema"] != SCHEMA or data["purpose"] != "context_only":
        raise ValueError("Unsupported format or operation")
    if type(data["version"]) is not str or not re.fullmatch(r"\d+\.\d+\.\d+(-dev)?",data["version"]):
        raise ValueError("Invalid project version")
    if type(data["source_sha256"]) is not str or not re.fullmatch("[0-9a-f]{64}",data["source_sha256"]):
        raise ValueError("Missing source digest")
    G = _number(data["G_m3_kg_s2"],1.e-11,1.e-10)
    _number(data["G_sigma_m3_kg_s2"],0,G)
    c = data["context"]
    if data["project"]=="Immortalis":
        _fields(c,"frame length_Mpc Mpc_m cells_per_axis seed present_background_age_Gyr snapshots")
        if c["frame"]!="periodic_comoving" or type(c["cells_per_axis"]) is not int or not 1<=c["cells_per_axis"]<=100000:
            raise ValueError("Invalid comoving grid")
        if type(c["seed"]) is not int or not 0<=c["seed"]<2**64:
            raise ValueError("Missing realization seed")
        _number(c["length_Mpc"],1.e-6,1.e6)
        _near(_number(c["Mpc_m"]),3.085677581491367e22)
        age = _number(c["present_background_age_Gyr"],0.,1000.)
        rows = c["snapshots"]
        if type(rows) is not list or not 2<=len(rows)<=256:
            raise ValueError("Invalid snapshot list")
        last_a,last_t = 0.,0.
        for row in rows:
            _fields(row,"a z age_Gyr")
            last_a = _number(row["a"],last_a,1.)
            last_t = _number(row["age_Gyr"],last_t,age)
            _near(1.+_number(row["z"],-1.,1.e10),1./last_a)
            if row["z"]<0 or ((last_a==1.) != (last_t==age)):
                raise ValueError("Snapshot does not match expansion clock")
    elif data["project"]=="Jericho WorldSim":
        _fields(c,"frame epoch model radius_m mass_kg GM_m3_s2 surface_g_m_s2 solid_I_over_MR2")
        if (c["frame"],c["epoch"],c["model"])!=("moon_center_physical","present_reference","mass_fitted_scaffold"):
            raise ValueError("Unknown world convention")
        r = _number(c["radius_m"],1.e6,2.e6)
        m = _number(c["mass_kg"],1.e22,1.e23)
        gm = _number(c["GM_m3_s2"],1.e12,1.e13)
        _near(gm,G*m)
        _near(_number(c["surface_g_m_s2"]),gm/r**2)
        _number(c["solid_I_over_MR2"],0.,2/3)
    else:
        raise ValueError("Unknown project")
    return data


def package(project, version, source_bytes, G, sigma, context):
    doc = dict(schema=SCHEMA, project=project, version=version, purpose="context_only",
               source_sha256=_sha(source_bytes), G_m3_kg_s2=G, G_sigma_m3_kg_s2=sigma, context=context)
    return seal(doc)


def seal(doc):
    validate(doc)
    return dict(payload=doc, sha256=_sha(_canonical(doc)))


def _pairs(pairs):
    if len({k for k,_ in pairs})!=len(pairs):
        raise ValueError("Repeated JSON key")
    return dict(pairs)


def decode(raw, source_bytes=None):
    if not isinstance(raw,bytes) or len(raw)>MAX_BYTES:
        raise ValueError("Expected a small UTF-8 document")
    try:
        obj = json.loads(raw.decode("utf8"),object_pairs_hook=_pairs)
        _fields(obj, "payload sha256")
        data = validate(obj["payload"])
        if obj["sha256"]!=_sha(_canonical(data)):
            raise ValueError("Context integrity check failed")
        if source_bytes is not None and data["source_sha256"]!=_sha(source_bytes):
            raise ValueError("Source digest mismatch")
    except (RecursionError, OverflowError, TypeError) as exc:
        raise ValueError("Invalid JSON document") from exc
    return data


def read(path, source=None):
    with Path(path).open("rb") as f:
        return decode(f.read(MAX_BYTES+1), Path(source).read_bytes() if source else None)


def save(path, envelope):
    raw=(json.dumps(envelope,sort_keys=True,ensure_ascii=True,allow_nan=False,indent=2)+"\n").encode("ascii")
    decode(raw)
    path=Path(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_bytes(raw)


def pair(universe, world):
    validate(universe)
    validate(world)
    if universe["project"]!="Immortalis" or world["project"]!="Jericho WorldSim":
        raise ValueError("Expected universe first, world second")
    for key in ("G_m3_kg_s2","G_sigma_m3_kg_s2"):
        if universe[key]!=world[key]:
            raise ValueError("Different gravitational constant conventions")
    u,w = universe["context"],world["context"]
    final = u["snapshots"][-1]
    dx_m = final["a"]*u["length_Mpc"]*u["Mpc_m"]/u["cells_per_axis"]
    return dict(schema=SCHEMA, check="compatible_context", dynamics_enabled=False,
                unit_system="SI for the physical comparison",
                source_sha256=[universe["source_sha256"],world["source_sha256"]],
                G_m3_kg_s2=universe["G_m3_kg_s2"], final_z=final["z"],
                background_gap_to_present_Gyr=u["present_background_age_Gyr"]-final["age_Gyr"],
                physical_cell_at_final_m=dx_m, world_diameter_m=2*w["radius_m"],
                cell_width_in_world_diameters=dx_m/(2*w["radius_m"]),
                site_mapping=None, world_state_changed=False,
                limitations=["No shared spatial origin or resolved host system",
                             "The last snapshot shows matter today, but nothing smaller than its cells" if final["a"]==1.
                             else "Present background age is a model evaluation, not an evolved snapshot",
                             "No forces, temperatures, densities, positions or orbits are applied"])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("universe",type=Path)
    parser.add_argument("world",type=Path)
    parser.add_argument("--universe-source",type=Path)
    parser.add_argument("--world-source",type=Path)
    args=parser.parse_args()
    result=pair(read(args.universe,args.universe_source),read(args.world,args.world_source))
    print(json.dumps(result,indent=2,allow_nan=False))
