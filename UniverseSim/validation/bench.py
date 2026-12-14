"""Evolve a local gas/cold matter case and save compact comparison data."""
from pathlib import Path
import argparse
import json
import numpy as np
from immortalis.gas import coupled
from .measure import primitive_array, spectrum, stack_spectra, time_diagnostics, check_step
from .ramses.cases import case, NAMES


def run(initial,steps,out,backend=None,**options):
    if steps%2:
        raise ValueError("Need an even step count including the temporal midpoint")
    mesh,bg=initial[3:5]
    diag=time_diagnostics()
    flux_stats=dict(limited_faces=0,limited_stages=0,global_retries=0)
    frames=[]
    times=[]
    previous=bulk0=None
    fb=bg.Omega_b/(bg.Omega_cdm+bg.Omega_b)
    for i,state in enumerate(coupled(*initial,steps,stats=flux_stats,backend=backend,**options)):
        a,x,u,g,cfl=state
        bulk0=check_step(state,previous,diag,mesh,fb,bg.params.H0,bulk0)
        previous=x
        if i in (0,steps//2,steps):
            times.append(float(a))
            frames.append(spectrum(x,u,primitive_array(g),mesh.length))
    if len(frames)!=3 or i!=steps:
        raise ArithmeticError("Missing requested scale factors")
    out=Path(out)
    out.parent.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(out.with_suffix(".npz"),a=times,**stack_spectra(frames))
    diag.update(flux_stats)
    payload=dict(backend='numpy' if backend is None else 'native',times=times,steps=steps,n=mesh.n,options=options,diagnostics=diag)
    out.with_suffix(".json").write_text(json.dumps(payload,indent=2,allow_nan=False),encoding="utf8")
    print("Immortalis",out.stem,diag,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=Path("runs/bench"))
    parser.add_argument("--tests",nargs="+",choices=NAMES,default=NAMES)
    parser.add_argument("--grids",nargs="+",type=int,default=[16,32,64])
    parser.add_argument("--slow",action="store_true")
    parser.add_argument("--limiter",choices=["minmod","mc"],default="minmod")
    args=parser.parse_args()
    for n in args.grids:
        for name in args.tests:
            steps=64 if name=="forcing" else 24
            key=f"{name}_{n}"+("_slow" if args.slow else "")
            run(case(name,n),steps*(2 if args.slow else 1),args.out/key,limiter=args.limiter)
