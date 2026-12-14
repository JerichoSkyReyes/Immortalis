"""Separate pressure-law controls. No claims across shocks or reionization."""
from pathlib import Path
import argparse
import numpy as np
from immortalis.components import thermal_start
from .bench import run
from .cosmic import initial,inputs
from .qualification import write,read
from .ramses.cases import case
from .ramses.reduce import compare_files


def compare_cold(out):
    result={}
    for name in ("cool","thermal"):
        for n in ((16,32,64) if name=="cool" else (32,64)):
            key=f"{name}_{n}"
            ref=out/"ramses"/(key+("_fix" if name=="cool" else "")+".npz")
            local=out/"smooth"/(key+".npz")
            row=read(local.with_suffix(".json"))
            row["vs_ramses_hybrid"]=compare_files(local,ref)
            if name=="cool":
                row["energy_solver_vs_hybrid"]=compare_files(out/"check"/local.name,ref)
                row["mc_solver_vs_hybrid"]=compare_files(out/"mc"/local.name,ref)
            result[key]=row
    write(out/"smooth_check.json",result)
    return result


def controls(out,backend):
    tab=inputs(out)
    start=thermal_start(tab,19.)
    write(out/"thermal_start.json",start)
    for n in (16,32,64):
        run(case("cool",n),24,out/"smooth"/f"cool_{n}",backend=backend,closure="isentropic")
        if n>=32:
            args=initial(tab,n,matched=True,z1=9,cs=start["sound_kms"])
            run(args,48,out/"smooth"/f"thermal_{n}",backend=backend,closure="isentropic")
    for key,row in compare_cold(out).items():
        print(key,row["vs_ramses_hybrid"]["end"]["0_2"],flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=Path("runs"))
    p.add_argument("--native",type=Path)
    args=p.parse_args()
    backend=None
    if args.native:
        from immortalis.native import Kernels
        backend=Kernels(args.native)
    controls(args.out,backend)
