"""Recalculate the long-wave pilot decision from numerical data, not pass flags."""
import argparse
import json
from pathlib import Path
import numpy as np
from .criteria import LIMITS
from .linear_gas import SCENARIOS,solution
from .ramses.build import REV
from .ramses.reduce import compare_files


def read(file):
    def reject(v):
        raise ValueError(f"Nonfinite value {v} in {file}")
    return json.loads(Path(file).read_text(encoding="utf8"),parse_constant=reject)


def write(file,data):
    Path(file).write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf8")


def conserved(diag):
    return (all(0<=diag[x]<LIMITS[x] for x in ("mass","bulk","motion")) and
            0<=diag["cfl"]<=LIMITS["cfl"] and diag["min_pressure"]>0 and
            diag["min_density"]>0 and diag.get("global_retries",0)==0)


def match(imm,ref,model):
    err=compare_files(imm,ref)
    good=True
    for time in ("mid","end"):
        e=err[time]["0_2"]
        for group,fields in (("density",("gas","cold")),("velocity",("gas_u","cold_momentum")),
                             ("pressure",("pressure",))):
            limit=LIMITS[model+"_"+group]
            good &= all(e[f] is not None and 0<=e[f]<limit for f in fields)
    return err,bool(good)


def same_run(left,right):
    """Largest density change across the two measured epochs."""
    diff=compare_files(left,right)
    return max(diff[t]["0_2"][k] for t in ("mid","end") for k in ("gas","cold"))


def linear(out):
    result={}
    for name,spec in SCENARIOS.items():
        series={}
        for n in (16,32,64):
            row=read(out/"linear"/f"{name}_{n}.json")
            if (row["inputs"]!=spec or row["n"]!=n or row["amplitude"]!=1e-4
                or row["max_cfl"]>LIMITS["cfl"] or row["flux_stats"]):
                raise ValueError("Unexpected linear test settings")
            times=row["scale_factors"]
            np.testing.assert_allclose(times,np.geomspace(.05,.1,9),atol=1.e-14,rtol=0)
            exact=solution(times,**spec)
            np.testing.assert_allclose(exact,row["reference"],rtol=2.e-11,atol=1.e-13)
            peak=np.max(abs(exact),axis=0)
            measured=np.asarray(row["measured"])
            if measured.shape!=exact.shape:
                raise ValueError("Missing measurements")
            worst=np.max(abs(measured-exact),axis=0)/peak
            np.testing.assert_allclose(worst,row["worst"],rtol=2.e-8,atol=1.e-12)
            series[str(n)]=worst.tolist()
        result[name]=series
    return result


def qualify(out):
    out=Path(out)
    build=read(out/"ramses"/"build.json")
    check={"pinned_external_code":build["revision"]==REV}
    linear_results=linear(out)
    check["linear_response"]=all(
        (0<=series["64"][j]<series["32"][j]<series["16"][j] and
         series["64"][j]<LIMITS["linear_density"])
        for series in linear_results.values() for j in range(4))
    data={}
    for model in ("pilot","forcing"):
        for n in (16,32,64):
            for slow in ((False,True) if n==64 else (False,)):
                key=f"{model}_{n}"+("_slow" if slow else "")
                local=out/"check"/(key+".npz")
                ref=out/"ramses"/local.name
                case=read(local.with_suffix(".json"))
                ext=read(ref.with_suffix(".json"))
                if (ext["n"]!=n or case["n"]!=n or ext["exe"]!=build["sha256"] or
                    case["steps"]!=(64 if model=="forcing" else 24)*(2 if slow else 1) or
                    case["options"].get("limiter","minmod")!="minmod" or len(ext["diagnostics"])!=5 or
                    "pressure_fix=.true." in ext["namelist"]):
                    raise ValueError(f"Run identity mismatch in {key}")
                with np.load(local) as archive:
                    np.testing.assert_allclose(archive["a"],np.geomspace(.05,.1,3),rtol=0,atol=1.e-14)
                err,passing=match(local,ref,model)
                diag=case["diagnostics"]
                check["intake_"+key]=(max(ext["initial"].values())<LIMITS["input_max"] and
                   all(r["min_density"]>0 and r["min_pressure"]>0 and abs(r["mass"]-1)<1.e-6
                       for r in ext["diagnostics"]))
                check["conservation_"+key]=conserved(diag) and diag["limited_stages"]==0
                if n==64:
                    check["waves_"+key]=passing
                data[key]=dict(errors=err,external_steps=ext["steps"][-1],
                               measured=diag,largest_input_difference=max(ext["initial"].values()))
        base=model+"_64"
        for folder in ("check","ramses"):
            shift=same_run(out/folder/(base+".npz"),out/folder/(base+"_slow.npz"))
            data[base][folder+"_time_change"]=shift
            check["time_"+folder+"_"+model]=shift<LIMITS["pilot_time"]
        check["trend_"+model]=all(data[model+"_64"]["errors"]["end"]["0_2"][f] <
                                  data[model+"_32"]["errors"]["end"]["0_2"][f] <
                                  data[model+"_16"]["errors"]["end"]["0_2"][f]
                                  for f in ("gas","cold"))
    cold={}
    for n in (16,32,64):
        key=f"cool_{n}"
        cold[key]=dict(errors_vs_hybrid=compare_files(out/"check"/(key+".npz"),
                                                    out/"ramses"/(key+"_fix.npz")),
                       conservative=read(out/"check"/(key+".json"))["diagnostics"])
        if n<64:
            failure=read(out/"ramses"/(key+".rejected.json"))
            if failure["status"]!="rejected" or failure["rows"][-1]["nonpositive_cells"]<=0:
                raise ValueError("Unexpected pressure-control evidence")
            cold[key]["rejected_cells"]=failure["rows"][-1]["nonpositive_cells"]
        else:
            cold[key]["errors_vs_default"]=compare_files(out/"check"/(key+".npz"),
                                                        out/"ramses"/(key+".npz"))
    report=dict(limits=LIMITS,linear=linear_results,comparisons=data,cold_control=cold,
                checks=check,allow_banded_experiment=all(check.values()),
                scope="Smooth pilot waves only. Cold thermodynamics excluded.")
    return report


def require_pilots(out):
    result=qualify(out)
    if not result["allow_banded_experiment"]:
        raise ValueError([k for k,v in result["checks"].items() if not v])
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=Path("runs"))
    args=parser.parse_args()
    result=qualify(args.out)
    write(args.out/"qualification.json",result)
    print("Tests passed",sum(result["checks"].values()),"of",len(result["checks"]))
    if not result["allow_banded_experiment"]:
        raise SystemExit([k for k,v in result["checks"].items() if not v])
