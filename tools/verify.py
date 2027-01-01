"""Check the stored evidence and interoperability contract without network or packages."""
import argparse
from pathlib import Path
import hashlib
import json
import math
import sys
from zipfile import ZipFile

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/"Exchange"),str(ROOT/"UniverseSim")]
import sim_context
from validation import early_view, milky_way_view, today_view


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def record(path):
    return json.loads((ROOT/path).read_text(encoding="utf8"))


def require(condition,why):
    if not condition:
        raise ValueError(why)


def inventory():
    seen=set()
    for row in (ROOT/"SHA256SUMS").read_text(encoding="utf8").splitlines():
        h,rel=row.split("  ",1)
        path=ROOT/rel
        if (not path.resolve().is_relative_to(ROOT) or rel in seen or
            path.is_symlink() or not path.is_file() or digest(path)!=h):
            raise ValueError("Missing, changed or repeated file "+rel)
        seen.add(rel)
    require({"README.md","WorldSim/outputs/summary.json","UniverseSim/runs/Immortalis.html",
             "Exchange/pair.json","tools/verify.py","WorldSim/evidence/orbit_de421.json",
             "UniverseSim/runs/refinement_split.json"}<=seen,"Incomplete index")
    print("File digests matched",len(seen))


def contexts():
    locations=["UniverseSim","WorldSim","Exchange"]
    require(len({digest(ROOT/p/"sim_context.py") for p in locations})==1,"Incompatible bridge versions")
    pair=sim_context.pair(
        sim_context.read(ROOT/"Exchange/universe.json",ROOT/"UniverseSim/runs/today_run.json"),
        sim_context.read(ROOT/"Exchange/world.json",ROOT/"WorldSim/outputs/summary.json"))
    require(pair==record("Exchange/pair.json") and pair["dynamics_enabled"] is False,
            "Unexpected context or dynamics")
    print("Source digests and context comparison matched. Dynamics disabled.")


def refinement(previous):
    """Check the new decomposition against the original two-resolution errors."""
    report=record("UniverseSim/runs/refinement_split.json")
    require(report["seeds"].keys()==previous["seeds"].keys(),"Seed set changed")
    for seed,row in previous["seeds"].items():
        current=report["seeds"][seed]
        for epoch,bands in row["local_64_128"].items():
            for band,fields in bands.items():
                for field,expected in fields.items():
                    parts=current[epoch][band][field]
                    squared=parts["first"]**2+parts["second"]**2+parts["cross"]
                    require(math.isclose(parts["joint"],expected,rel_tol=1e-12,abs_tol=1e-15)
                            and math.isclose(squared,expected**2,rel_tol=1e-12,abs_tol=1e-15),
                            f"Refinement mismatch for {seed}, {epoch}, {band}, {field}")
    print("Refinement components reproduce the original three-seed differences.")


def measurements():
    root=ROOT/"UniverseSim/runs"
    data=record("UniverseSim/runs/extended_128.json")
    checks=record("UniverseSim/runs/qualification.json")["checks"]
    require(len(checks)==28 and all(checks.values()),"Pilot checks changed")
    require(data["matched_density_velocity_checks"]=={"0_2":True,"2_4":True,"4_8":False}
        and set(data["seeds"])=={"42","43","44"},"Unexpected convergence scope")
    refinement(data)
    study=record("UniverseSim/runs/force_study.json")
    require(study["ramses_repeats"].keys()==data["seeds"].keys(),"Incomplete force study")
    for tag,run in study["records"].items():
        require(digest(root/"volume"/(tag+"_64.npz"))==run["spectra_sha256"],"Wrong force spectra")
    require(record("UniverseSim/runs/cold_volume_64.json")["pressure_validated"] is False,
            "Cold pressure status changed")
    for f in (root/"volume").glob("*.json"):
        settings=json.loads(f.read_text(encoding="utf8"))
        require(len(settings["frames"])==25 and settings["spectra_sha256"]==digest(f.with_suffix(".npz")),
                "Invalid trajectory "+f.stem)
        require(settings["transfer_sha256"]==digest(root/"transfers.npz"),"Mixed transfer functions")
    require(digest(root/"Immortalis.html")==record("UniverseSim/runs/Immortalis.json")["sha256"],
            "Viewer digest differs")
    w=ROOT/"WorldSim"
    audit=record("WorldSim/outputs/lunar_audit.json")
    require(audit["t15"]["exact_bytes"] and audit["t15"]["rows"]==15 and audit["cases"]==84
        and digest(w/"outputs/moon_crust_scenarios_solved.csv")==digest(w/"evidence/T15_crust_supplied.csv")
        ==audit["t15"]["input_sha256"],"Unexpected T15 reproduction")
    for name,h in record("WorldSim/evidence/inputs.json").items():
        require(digest(ROOT/"Originals/WorldSim"/name)==h,"Input digest differs for "+name)
    for k in ("grail","lola_global"):
        require(record(f"WorldSim/outputs/{k}.json")==record(f"WorldSim/evidence/{k}.json"),
                "Derived data mismatch "+k)
    print("Stored scope and T15 reproduction checked. See each project for numerical tests.")


def early():
    """Rebuild the early-universe CSV files and viewer from their stored data."""
    data=early_view.replay(ROOT/"UniverseSim/runs")
    rows=data["tables"]["comparisons"]["values"]["verdict"]
    print(f"Early-universe viewer and {len(data['tables'])} data files match the records "
          f"({rows.count('disagrees')} of {len(rows)} comparisons with measurements disagree).")


def today():
    """Rebuild the CSV files and the page of the run to today from its record."""
    data=today_view.replay(ROOT/"UniverseSim/runs")
    rows=data["tables"]["comparisons"]["values"]["verdict"]
    print(f"Page of the run to today, its maps and {len(data['tables'])} data files match the record "
          f"({rows.count('disagrees')} of {len(rows)} comparisons with measurements disagree).")


def halo():
    """Rebuild the CSV files and the page of the halo up close and its small galaxies from their records."""
    data=milky_way_view.replay(ROOT/"UniverseSim/runs")
    rows=[v for name in ("comparisons","satellite_comparisons") for v in data["tables"][name]["values"]["verdict"] if v!="chosen"]
    print(f"Page of the halo up close, its maps and {len(data['tables'])} data files match the records "
          f"({rows.count('disagrees')} of {len(rows)} comparisons disagree).")


def archives(directory):
    for name,info in record("data_index.json").items():
        path=directory/name
        require(path.stat().st_size==info["bytes"] and digest(path)==info["sha256"],"Archive digest "+name)
        with ZipFile(path) as z:
            require(sorted(z.namelist())==sorted(info["entries"]),"Archive content list "+name)
            for key,item in info["entries"].items():
                with z.open(key) as f:
                    require(z.getinfo(key).file_size==item["bytes"] and
                        hashlib.file_digest(f,"sha256").hexdigest()==item["sha256"],"Bad entry "+key)
        print("Verified",name,len(info["entries"]),"entries")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archives",type=Path,metavar="FOLDER")
    args=parser.parse_args()
    import check_start
    inventory()
    check_start.check(ROOT)
    contexts()
    measurements()
    early()
    today()
    halo()
    if args.archives:
        archives(args.archives)
