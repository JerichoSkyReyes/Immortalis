"""Compare the explicit acceleration option with NumPy on common data."""
from pathlib import Path
import argparse
import numpy as np
from immortalis.gas import gravity,_rhs
from immortalis.native import Kernels
from .cosmic import inputs,initial
from .bench import run
from .qualification import write
from .measure import FIELDS


def compare(out,kernels):
    tab=inputs(out)
    entries={}
    for n in (32,64):
        args=initial(tab,n,matched=True)
        x,v,g,mesh,bg,a0,a1=args
        fb=bg.Omega_b/(bg.Omega_b+bg.Omega_cdm)
        errors={}
        for limiter in ("minmod","mc"):
            q,c=_rhs(g,160/n,.01,limiter=limiter)
            b,d=_rhs(g,160/n,.01,limiter=limiter,backend=kernels)
            errors["flux_"+limiter]=float(abs(q-b).max())
            errors["cfl_"+limiter]=float(abs(c-d))
        f,grid=gravity(x,g,mesh,fb)
        a,u=gravity(x,g,mesh,fb,backend=kernels)
        errors["particle_acceleration"]=float(abs(a-f).max())
        errors["mesh_acceleration"]=float(abs(u-grid).max())
        key=f"volume_{n}"
        dest=out/"native"/key
        run(args,96,dest,backend=kernels)
        with np.load(dest.with_suffix(".npz")) as a,np.load(out/"trial"/(key+".npz")) as b:
            np.testing.assert_array_equal(a["a"],b["a"])
            np.testing.assert_array_equal(a["k"],b["k"])
            for field in FIELDS:
                errors[field]=float(abs(a[field]-b[field]).max())
        entries[str(n)]=errors
        if not all(0<=v<1.e-10 for v in errors.values()):
            raise ArithmeticError(f"Backend disagreement {errors}")
    write(out/"parity.json",dict(build=kernels.meta,threads=kernels.threads,errors=entries))
    return entries


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("library",type=Path)
    p.add_argument("--out",type=Path,default=Path("runs"))
    p.add_argument("--reference",action="store_true",help="Generate the NumPy reference first")
    args=p.parse_args()
    if args.reference:
        tab=inputs(args.out)
        for n in (32,64):
            run(initial(tab,n,matched=True),96,args.out/"trial"/f"volume_{n}")
    print(compare(args.out,Kernels(args.library)))
