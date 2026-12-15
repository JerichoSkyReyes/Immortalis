"""Matched banded volume. The full expansion and RAMSES runs are distinct."""
import argparse
from pathlib import Path
import numpy as np
from immortalis.cosmology import Background
from immortalis.particles import Mesh
from immortalis.twofluid import fields,sample
from .qualification import require_pilots,write
from .class_check import check
from .ramses.cases import matter_background,targets
from .ramses.reduce import reduce
from .ramses.interface import prepare,execute,sha


def inputs(out):
    require_pilots(out)
    with np.load(out/"transfers.npz") as dataset:
        tab=dict(dataset)
    if not check(tab,out/"class")["agreement"]:
        raise ValueError("CAMB and CLASS disagreement")
    return tab


def initial(tab,n,*,matched=False,length=160.,seed=42,z0=19.,z1=2.,
            order=2,cut=8,cs=400.,common=False,map_order=None,kernel="eds",particle_n=None):
    if type(n) is not int or n<32 or n%2 or not z0>z1>=0:
        raise ValueError("Invalid resolution or integration interval")
    a0,a1=1/(1+z0),1/(1+z1)
    bg=Background()
    if matched:
        om=bg.Omega_b+bg.Omega_cdm
        bg=matter_background(bg.Omega_b/om,om)
    data=fields(tab,z0,length,seed,cut,order,common,map_order,kernel=kernel)
    pos,v,q=sample(data,n,length,a0,bg.params.H0,cs,particle_n=particle_n)
    return pos,v,q,Mesh(n,length),bg,a0,a1


def common_args(p):
    p.add_argument("--out",type=Path,default=Path("runs"))
    p.add_argument("--length",type=float,default=160.)
    p.add_argument("--seed",type=int,default=42)
    p.add_argument("--z0",type=float,default=19.)
    p.add_argument("--z1",type=float,default=2.)
    p.add_argument("--order",type=int,choices=(1,2),default=2)
    p.add_argument("--cut",type=int,default=8)
    p.add_argument("--cs",type=float,default=400.,help="Physical initial sound speed in km/s")
    p.add_argument("--kernel",choices=("eds","flat_ratio"),default="eds",
                   help="Vary the shared quadratic coefficient as a sensitivity check")
    p.add_argument("--common",action="store_true",help="Use identical combined transfer functions")


def parameters(args):
    params={k:getattr(args,k) for k in ("length","seed","z0","z1","order","cut","cs","common")}
    if args.kernel!="eds":
        params["kernel"]=args.kernel
    return params


def reference(args):
    out=args.out
    tab=inputs(out)
    params=parameters(args)
    for n in args.grids:
        key=f"{args.label}_{n}"
        folder=args.scratch/key
        dest=out/"ramses"/key
        if not args.reduce_only:
            first=initial(tab,n,matched=True,**params)
            prepare(folder,first,targets(*first[-2:]),courant=args.courant,
                    pressure_fix=args.pressure_fix,compact=args.compact)
            # The independent binary does not need any live Python arrays.
            del first
            print("RAMSES started",key,flush=True)
            execute(args.exe,folder,timeout=args.timeout)
            print("RAMSES completed",key,flush=True)
        first=initial(tab,n,matched=True,**params)
        result=reduce(folder,first,dest)
        del first
        result["spectra_sha256"]=sha(dest.with_suffix(".npz"))
        result["settings"]=params
        result["transfer_sha256"]=sha(out/"transfers.npz")
        write(dest.with_suffix(".json"),result)
        print(key,result["steps"],result["initial"],result["diagnostics"][-1],flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    common_args(p)
    p.add_argument("exe",type=Path)
    p.add_argument("scratch",type=Path)
    p.add_argument("--label",default="volume")
    p.add_argument("--grids",type=int,nargs="+",default=[32,64])
    p.add_argument("--courant",type=float,default=.3)
    p.add_argument("--pressure-fix",action="store_true")
    p.add_argument("--reduce-only",action="store_true")
    p.add_argument("--compact",action="store_true",help="Use smaller serial fixed-depth particle and oct allocations")
    p.add_argument("--timeout",type=int,default=43200,help="Maximum wall time per external run in seconds")
    reference(p.parse_args())
