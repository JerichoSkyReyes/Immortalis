"""Controlled coupled benchmarks. Start with 'python -m validation.ramses.cases --help'."""
from pathlib import Path
import argparse
import numpy as np
from immortalis.cosmology import Background
from immortalis.parameters import get_parameters
from immortalis.particles import Mesh
from immortalis.gas import GAMMA,conserved
from validation.gas_run import initial_state
from .interface import prepare,execute

NAMES=("pilot","cool","forcing")


def matter_background(fb=.16,omegam=1.):
    par=get_parameters("einstein_de_sitter")
    return Background(par.variant(omega_b=fb*omegam*par.h**2,
                                  omega_cdm=(1-fb)*omegam*par.h**2))


def case(name,n):
    if name=="pilot":
        return initial_state(n,400.)
    if name=="cool":
        return initial_state(n,40.)
    if name!="forcing":
        raise ValueError("Unknown idealized case")
    # No CDM perturbation or initial velocities. All CDM evolution must
    # originate in gas gravity. Add a diagonal mode and shift the phases.
    L,a0,a1=160.,.05,.1
    bg=matter_background()
    mesh=Mesh(n,L)
    nodes=np.indices((n,)*3,dtype=float)
    pos=((nodes+.5)*L/n).reshape(3,-1)
    i,j,k=nodes*(2*np.pi/n)
    d=1+.075*np.cos(i+j+.37)+.055*np.cos(k-.63)
    cs=8000.*a0/bg.params.H0
    gas=conserved(d,np.zeros_like(nodes),cs**2/GAMMA*d**GAMMA)
    return pos,np.zeros_like(pos),gas,mesh,bg,a0,a1


def targets(a0,a1):
    # Include an output very shortly before each comparison. RAMSES
    # writes before resynchronizing gravity kicks. This bounds the last
    # drift and thus the velocity time offset without editing RAMSES.
    mid=np.sqrt(a0*a1)
    return [mid*(1-1e-5),mid,a1*(1-1e-5),a1]


def launch(exe,scratch,key,initial,courant,slope=1,pressure_fix=False,*,beta=.01):
    folder=Path(scratch)/key
    _,_,_,_,_,a0,a1=initial
    prepare(folder,initial,targets(a0,a1),courant=courant,slope=slope,pressure_fix=pressure_fix,beta=beta)
    execute(exe,folder)
    print("RAMSES completed",key,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("exe",type=Path)
    p.add_argument("scratch",type=Path)
    p.add_argument("--tests",nargs="+",choices=NAMES,default=NAMES)
    p.add_argument("--grids",nargs="+",type=int,default=[16,32,64])
    p.add_argument("--slow",action="store_true",help="Repeat at half the Courant factor")
    p.add_argument("--pressure-fix",action="store_true")
    args=p.parse_args()
    for n in args.grids:
        for name in args.tests:
            key=f"{name}_{n}"+("_slow" if args.slow else "")
            key+="_fix" if args.pressure_fix else ""
            launch(args.exe,args.scratch,key,case(name,n),.06 if args.slow else .12,
                   pressure_fix=args.pressure_fix)
