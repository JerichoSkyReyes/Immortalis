"""Measured acceptance criteria for the long-wave gas pilot only."""
import json
import argparse
from pathlib import Path
import numpy as np
from .resolution import errors,L


def summarize(out,reference):
    def load(order,n,steps):
        key=f"lpt{order}_n{n}_s{steps}"
        root = out if n<=64 and steps==48 and order==2 else reference
        info=json.loads((root/(key+".json")).read_text())
        if (info["n"],info["steps"],info["order"],info["length"],info["seed"])!=(n,steps,order,L,42):
            raise ValueError("Mismatched resolution run")
        with np.load(root/(key+".npz"),allow_pickle=False) as archive:
            return archive["x"],info
    def rms(x,y):
        delta=(x-y+L/2)%L-L/2
        return float(np.sqrt(np.mean((delta**2).sum(0))))
    coarse,c=load(2,32,96)
    fine,f=load(2,64,96)
    best,b=load(2,128,96)
    early,e=load(2,64,24)
    mid,m=load(2,64,48)
    za,z=load(1,64,48)
    if len({i["parameter_hash"] for i in (c,f,b,e,m,z)})!=1:
        raise ValueError("Mismatched fit")
    a1,a2=errors(coarse,fine),errors(fine,best)
    t1,t2=rms(early,mid),rms(mid,fine)
    cross=json.loads((out/"engines.json").read_text())
    forces=json.loads((out/"forces.json").read_text())
    checks={
        "equal_time_forces":all(forces[i]["pmwd"]<1e-8 and forces[i]["jaxpm_matched_gradient"]<1e-5
                                for i in ("0","24","48")),
        "long_waves":a2[0]<.02 and a2[0]<a1[0],
        "refinement":all(y<x for x,y in zip(a1,a2)),
        "time":t2<t1/3 and t2<.01,
        "conservation":all(i["mass_error_saved"]<1e-12 and i["bulk_av_drift"]<1e-9
                           and i["max_jump_cells"]<.5 for i in (c,f,b)),
        "eds_2lpt":cross["32"]["pmwd_second_only"]<1e-6,
        "eds_evolution":all(max(cross[n].values())<.01 for n in ("16","32"))}
    report=dict(bands_fundamental=["(0,2]","(2,4]","(4,8]"],
                spatial_32_64=a1,spatial_64_128=a2,
                step_rms_Mpc_24_48=t1,step_rms_Mpc_48_96=t2,
                order1_vs_order2_rms_Mpc=rms(za,mid),order1_vs_order2=errors(za,mid),
                diagnostics_96=[{k:i[k] for k in ("n","mass_error_saved","bulk_av_drift","max_jump_cells")} for i in (c,f,b)],
                checks=checks,allow_smooth_gas=all(checks.values()))
    text=json.dumps(report,indent=2,allow_nan=False)
    print(text)
    (out/"convergence.json").write_text(text,encoding="utf8")
    if not report["allow_smooth_gas"]:
        raise ArithmeticError("Hold gas pilot for review")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference",type=Path,default=Path("reference"))
    parser.add_argument("--out",type=Path,default=Path("runs"))
    args=parser.parse_args()
    summarize(args.out,args.reference)
