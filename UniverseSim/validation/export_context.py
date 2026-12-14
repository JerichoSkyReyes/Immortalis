"""Explicit export of the full-background replay's clock. No world input."""
import argparse
from pathlib import Path
import json
import math
from immortalis import __version__, constants
from immortalis.cosmology import Background
from sim_context import package, save


def export(file):
    raw = Path(file).read_bytes()
    record = json.loads(raw)
    b = Background()
    settings = record["settings"]
    if (record["matched"] is not False or
        record["initial_parameters"]!=json.loads(json.dumps(b.params.canonical_dict()))):
        raise ValueError("Need a default full-background run")
    series=[]
    frames=record["frames"]
    if not frames or frames[0]["step"]!=0 or frames[-1]["step"]!=record["steps"]:
        raise ValueError("Missing simulation endpoints")
    for key,frame in (("z0",frames[0]),("z1",frames[-1])):
        if not math.isclose(1+frame["z"],1+settings[key],rel_tol=1.e-12):
            raise ValueError("Mismatched redshift")
    for state in frames:
        if not math.isclose(b.age_Gyr(state["a"]),state["age_Gyr"],rel_tol=2.e-10):
            raise ValueError("Unexpected snapshot age")
        series.append({k:state[k] for k in ("a","z","age_Gyr")})
    context=dict(frame="periodic_comoving",length_Mpc=settings["length"],
                 Mpc_m=constants.value("Mpc"),cells_per_axis=record["n"],
                 seed=settings["seed"],present_background_age_Gyr=b.age_Gyr(),snapshots=series)
    return package("Immortalis",__version__,raw,constants.value("G"),constants.uncertainty("G"),context)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=Path("runs/volume/full_128.json"))
    p.add_argument("--out",type=Path,default=Path("runs/universe.json"))
    args=p.parse_args()
    if args.out.resolve()==args.source.resolve():
        raise ValueError("Export would replace the source")
    save(args.out,export(args.source))
    print("Saved",args.out)
