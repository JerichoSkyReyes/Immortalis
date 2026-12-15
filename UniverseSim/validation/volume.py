"""Run the cosmological experiment and save directly measured states.

All code comparisons use the matched expansion. The science volume uses
the full default background. In both runs only the evolving gas and cold
particles source the Newtonian potential.
"""
import argparse
from pathlib import Path
import re
import numpy as np
from immortalis.gas import coupled,primitive,GAMMA
from immortalis.particles import counts
from .cosmic import common_args,parameters,initial,inputs
from .qualification import write,read,conserved
from .measure import time_diagnostics,check_step,spectrum,stack_spectra,primitive_array
from .ramses.interface import sha


def frame(i,state,bg,mesh):
    a,x,u,g,cfl=state
    d,w,p=primitive(g)
    h=bg.params.H0
    cold=counts(x,mesh.n,mesh.length)*(mesh.n**3/x.shape[1])
    cs=np.sqrt(GAMMA*p/d)*h/a
    row=dict(step=i,a=float(a),z=float(1/a-1),age_Gyr=float(bg.age_Gyr(a)),
             rms_gas=float(d.std()),rms_cold=float(cold.std()),
             min_gas=float(d.min()),max_gas=float(d.max()),
             mean_sound_kms=float(cs.mean()),
             gas_vrms_kms=float(np.sqrt(np.mean(np.sum(w*w,axis=0)))*h/a),
             dm_vrms_kms=float(np.sqrt(np.mean(np.sum(u*u,axis=0)))*h/a),
             min_pressure=float(p.min()),mean_pressure=float(p.mean()),
             mass_error_dm=float(abs(cold.mean()-1.)))
    if row["mass_error_dm"]>1.e-11:
        raise ArithmeticError("Particle assignment mass loss")
    return row,cold


def evolve_volume(out,tab,key,n,steps,settings,*,backend=None,matched=False,archive=False,
                  adaptive=True,closure="energy",limiter="minmod",force_factor=1,retain_gas_self=False):
    if not re.fullmatch("[a-z0-9_]+",key) or steps<24 or steps%24:
        raise ValueError("Need an alphanumeric label and a positive multiple of 24 steps")
    if backend:
        parity=read(out/"parity.json")
        if (parity["build"]["source"]!=backend.meta["source"] or
            not all(0<=x<1.e-10 for row in parity["errors"].values() for x in row.values())):
            raise ValueError("Recheck native kernels against NumPy before use")
    dest=out/"volume"/key
    dest.parent.mkdir(exist_ok=True,parents=True)
    store=out/"arrays"/key
    if archive:
        store.mkdir(parents=True,exist_ok=True)
    ic=initial(tab,n,matched=matched,**settings)
    mesh,bg=ic[3:5]
    fb=bg.Omega_b/(bg.Omega_b+bg.Omega_cdm)
    diag=time_diagnostics()
    work=dict(limited_faces=0,limited_stages=0,global_retries=0,bisections=0)
    arrays={}
    frames=[]
    modes=[]
    times=[]
    previous=bulk0=None
    policy=dict(closure=closure,limiter=limiter,adaptive=adaptive)
    if force_factor!=1:
        policy["force_factor"]=force_factor
    if retain_gas_self:
        policy["retain_gas_self"]=True
    iterator=coupled(*ic,steps,backend=backend,stats=work,**policy)
    for i,state in enumerate(iterator):
        a,x,u,g,cfl=state
        bulk0=check_step(state,previous,diag,mesh,fb,bg.params.H0,bulk0)
        previous=x
        if i in (0,steps//2,steps):
            times.append(a)
            modes.append(spectrum(x,u,primitive_array(g),mesh.length))
        if i%(steps//24)==0:
            meta,cold=frame(i,state,bg,mesh)
            if archive:
                target=store/f"frame_{len(frames):02d}.npz"
                np.savez(target,a=a,gas=g[0].astype("<f4"),cold=cold.astype("<f4"))
                arrays[target.name]=sha(target)
            frames.append(meta)
            del cold
            if i%(steps//6)==0:
                print(key,i,round(float(a),6),"CFL",round(diag["cfl"],5),flush=True)
    if len(frames)!=25 or i!=steps or len(times)!=3:
        raise ArithmeticError("Incomplete series")
    if archive:
        target=store/"endpoint.npz"
        np.savez(target,a=a,x_Mpc=x,u_Mpc=u,gas=g)
        arrays[target.name]=sha(target)
    diag.update(work)
    if force_factor!=1:
        diag["motion"]*=force_factor
    if adaptive:
        diag["output_motion"]=diag["motion"]
        diag["motion"]=work["max_substep_motion"]
    if not conserved(diag):
        raise ArithmeticError(diag)
    np.savez_compressed(dest.with_suffix(".npz"),a=times,**stack_spectra(modes))
    info=dict(n=n,steps=steps,matched=matched,settings=settings,policy=policy,diagnostics=diag,
              initial_parameters=bg.params.canonical_dict(),frames=frames,
              backend="numpy" if backend is None else "native",arrays=arrays,
              transfer_sha256=sha(out/"transfers.npz"),spectra_sha256=sha(dest.with_suffix(".npz")))
    write(dest.with_suffix(".json"),info)
    print(key,"completed",diag,flush=True)
    return info


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    common_args(p)
    p.add_argument("--label",default="full")
    p.add_argument("--grids",nargs="+",type=int,default=(32,64,128))
    p.add_argument("--native",type=Path)
    p.add_argument("--threads",type=int,default=4)
    p.add_argument("--matched",action="store_true")
    p.add_argument("--force-factor",type=int,choices=(1,2),default=1)
    p.add_argument("--retain-gas-self",action="store_true",help="Keep the original gas self-force on a doubled mesh")
    p.add_argument("--particle-n",type=int,help="Cold lattice width, defaults to the gas grid")
    p.add_argument("--steps",type=int,default=192)
    p.add_argument("--archive",action="store_true")
    p.add_argument("--fixed",action="store_true")
    p.add_argument("--closure",choices=("energy","isentropic","dual","incoming"),default="energy")
    p.add_argument("--limiter",choices=("minmod","mc"),default="minmod")
    args=p.parse_args()
    if (args.force_factor!=1 or args.particle_n is not None) and args.label=="full":
        p.error("Use a distinct --label for nonstandard resolution runs")
    settings=parameters(args)
    if args.particle_n is not None:
        settings["particle_n"]=args.particle_n
    tab=inputs(args.out)
    backend=None
    if args.native:
        from immortalis.native import Kernels
        backend=Kernels(args.native,args.threads)
    for n in args.grids:
        evolve_volume(args.out,tab,f"{args.label}_{n}",n,args.steps,settings,
                      backend=backend,matched=args.matched,archive=args.archive,adaptive=not args.fixed,
                      closure=args.closure,limiter=args.limiter,force_factor=args.force_factor,
                      retain_gas_self=args.retain_gas_self)
