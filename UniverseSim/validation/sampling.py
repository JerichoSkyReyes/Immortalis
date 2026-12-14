"""Particle sampling and missing long modes, with one change in each pair."""
from pathlib import Path
import argparse
import numpy as np
from immortalis.twofluid import fields,sample
from immortalis.particles import Mesh
from immortalis.cosmology import Background
from .cosmic import inputs
from .bench import run
from .qualification import write,read,conserved
from .ramses.reduce import compare_files

CONFIG={
 "more_particles":dict(length=160.,particle_n=128,minimum=1),
 "box_320":dict(length=320.,particle_n=64,minimum=1),
 "box_320_short":dict(length=320.,particle_n=64,minimum=2),
}


def make_ic(tab,length,particle_n,minimum):
    bg=Background()
    raw=fields(tab,19.,length,42,minimum=minimum)
    x,v,g=sample(raw,64,length,.05,bg.params.H0,400.,particle_n=particle_n)
    return x,v,g,Mesh(64,length),bg,.05,1/3


def report(out):
    store=out/"sampling"
    data={}
    for name in CONFIG:
        row=read(store/(name+".json"))
        if not conserved(row["diagnostics"]) or row["steps"]!=192:
            raise ArithmeticError(f"Invalid sampling control {name}")
        data[name]=dict(settings=CONFIG[name],diagnostics=row["diagnostics"])
    dense=store/"more_particles.npz"
    baseline=out/"volume"/"full_64.npz"
    fine=out/"volume"/"full_128.npz"
    with np.load(baseline) as x,np.load(dense) as y:
        for key in ("gas","gas_u","pressure"):
            np.testing.assert_allclose(x[key][0],y[key][0],rtol=0,atol=2.e-14)
    data["sampling_only"]=compare_files(baseline,dense)
    data["fixed_particle_grid_change"]=compare_files(dense,fine)
    data["joint"]=compare_files(baseline,fine)
    long=store/"box_320.npz"
    short=store/"box_320_short.npz"
    with np.load(long) as x,np.load(short) as y:
        k2=np.sum(x["k"]**2,axis=0)
        # The omitted long modes have norm <2. At second order their
        # products also modify retained modes. Report, don't subtract,
        # this nonzero initial difference.
        mask=(k2>0)&(k2<4)
        if np.linalg.norm(x["gas"][0,mask])<np.linalg.norm(y["gas"][0,mask]):
            raise ArithmeticError("Unexpected long-mode power ordering")
        data["long_modes_count"]=int(np.count_nonzero(mask))
    # Compare the retained bands only. The box-fundamental is 2pi/320.
    data["missing_long"]={t:{k:v for k,v in table.items() if k!="0_2"}
                           for t,table in compare_files(short,long).items()}
    write(out/"sampling.json",data)
    return data


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=Path("runs"))
    p.add_argument("--native",type=Path)
    p.add_argument("--summarize",action="store_true")
    args=p.parse_args()
    if not args.summarize:
        tab=inputs(args.out)
        backend=None
        if args.native:
            from immortalis.native import Kernels
            backend=Kernels(args.native,threads=1)
        for name,params in CONFIG.items():
            run(make_ic(tab,**params),192,args.out/"sampling"/name,backend=backend,adaptive=True)
    print(report(args.out)["missing_long"]["end"])
