"""Isolate changes to the same seeded volume at fixed 64³ resolution."""
from pathlib import Path
import argparse
from .cosmic import inputs
from .volume import evolve_volume
from .qualification import write,read
from .ramses.reduce import compare_files

BASE=dict(length=160.,seed=42,z0=19.,z1=2.,order=2,cut=8,cs=400.,common=False)


def plan():
    # Keep the same initial adiabat when changing start time. cs(a)*a
    # stays fixed for smooth, uniform gamma=5/3 gas.
    return {
        "time":(96,{},{}),
        "matched":(192,{},dict(matched=True)),
        "first":(192,dict(order=1),{}),
        "zelmap":(192,dict(order=1,map_order=2),{}),
        "combined":(192,dict(common=True),{}),
        "earlier":(192,dict(z0=39.,cs=800.),{}),
        "mc":(192,{},dict(limiter="mc")),
        "band":(192,dict(cut=4),{}),
        "lower":(192,dict(cs=200.),{})
    }


def summarize(out):
    results={}
    for name in plan():
        left=out/"volume"/f"{name}_64.npz"
        right=out/"volume"/"full_64.npz"
        # Earlier starts have different midpoints. Compare only final epochs.
        if name=="earlier":
            import numpy as np
            from .measure import shell_summary
            with np.load(left) as x,np.load(right) as y:
                if x["a"][-1]!=y["a"][-1]:
                    raise ArithmeticError("Endpoint mismatch")
                errors=dict(end=shell_summary(dict(x),dict(y)))
        else:
            errors=compare_files(left,right)
        results[name]=dict(errors=errors,diagnostics=read(left.with_suffix(".json"))["diagnostics"])
    write(out/"sensitivity.json",results)
    return results


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=Path("runs"))
    p.add_argument("--native",type=Path)
    p.add_argument("--tests",nargs="+",choices=list(plan()),default=list(plan()))
    p.add_argument("--summarize",action="store_true")
    args=p.parse_args()
    if not args.summarize:
        tab=inputs(args.out)
        backend=None
        if args.native:
            from immortalis.native import Kernels
            backend=Kernels(args.native,2)
        for name in args.tests:
            steps,changes,mode=plan()[name]
            evolve_volume(args.out,tab,name+"_64",64,steps,{**BASE,**changes},backend=backend,**mode)
    if args.summarize or len(args.tests)==len(plan()):
        summarize(args.out)
