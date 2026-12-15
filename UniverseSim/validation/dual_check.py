"""Measure a separate optional dual-energy model. No change to the primary gates.

Analytic colliding streams before boundary interactions, and a translated
smooth shear/contact wave with nonuniform entropy, followed by the cold
pilot and the short cosmological interval against RAMSES pressure_fix.
"""
from pathlib import Path
import argparse
import numpy as np
from immortalis.gas import GAMMA, conserved, primitive, drift
from immortalis.dual import drift_dual, entropy_density
from .qualification import read, write
from .cosmic import initial, inputs
from .bench import run
from .ramses.cases import case
from .ramses.reduce import compare_files
from .ramses.interface import sha
from .extended import same_start, external
from .sensitivity import BASE

THRESHOLDS={"tight":1.e-4,"base":1.e-3,"wide":1.e-2}


def integrate_line(q,tf,nsteps,eta,*,incoming=False):
    n=len(q[0])
    start=q.copy()
    s=entropy_density(q)
    stats={}
    max_cfl=0.
    for _ in range(nsteps):
        if eta is None:
            q,cfl=drift(q,1/n,tf/nsteps,stats=stats)
        else:
            q,s,cfl=drift_dual(q,s,1/n,tf/nsteps,eta=eta,stats=stats,incoming=incoming)
        max_cfl=max(cfl,max_cfl)
    difference=np.mean(q-start,axis=(1,2,3))
    accounting=float(difference[4]-stats.get("energy_adjustment",0.))
    info=dict(energy_balance=accounting, mass_momentum_residual=float(abs(difference[:4]).max()),
              cfl=max_cfl, stats=stats)
    if max(info["mass_momentum_residual"],abs(accounting))>1.e-9:
        raise ArithmeticError("Unaccounted change in periodic line")
    return [a[:,0,0] for a in primitive(q)[::2]],info


def collision(n,boost=0.,eta=.001,*,incoming=False):
    """Two equal inflows. Rankine-Hugoniot gives shock speed U - v."""
    tf=.08
    x=(np.arange(n)+.5)/n
    d=np.ones((n,1,1))
    v=np.zeros((3,n,1,1))
    v[0,:,0,0]=np.where(x<.5,1.,-1.)
    v[1]=boost
    v0,cs=1.,.01
    p0=cs**2/GAMMA
    U=(GAMMA+1)/4*v0+np.sqrt(((GAMMA+1)/4*v0)**2+cs**2)
    rho2,p2=U/(U-v0),p0+U*v0
    (rho,p),info=integrate_line(conserved(d,v,p0*d),tf,n,eta,incoming=incoming)
    # Include partial cells straddling the two shock fronts. No
    # comparison near the periodic expansion at x=0.
    span=(U-v0)*tf
    f=np.clip((span-abs(x-.5))*n+.5,0.,1.)
    use=abs(x-.5)<.2
    error=lambda a,b: float(np.mean(abs(a[use]-b[use])))
    info.update(density_l1=error(rho,1+(rho2-1)*f),pressure_l1=error(p,p0+(p2-p0)*f),
                exact_center_pressure=p2,center_pressure=float(p[n//2]),
                exact_shock_speed=float(U-v0),boost=boost)
    return np.stack([rho[use],p[use]]),info


def shear(n,eta=.001,*,incoming=False):
    """High-speed transverse shear advected normally, with exactly constant P."""
    x=(np.arange(n)+.5)/n
    def wave(x):
        return 1+.15*np.sin(2*np.pi*x), 50.*np.cos(2*np.pi*x+.3)
    d,v=wave(x)
    u=np.zeros((3,n,1,1))
    u[0]=1.
    u[1,:,0,0]=v
    rho=d[:,None,None]
    p0=.04
    (dens,p),info=integrate_line(conserved(rho,u,np.full_like(rho,p0)),.2,4*n,eta,incoming=incoming)
    exact,_=wave(x-.2)
    info.update(density_l1=float(abs(dens-exact).mean()),pressure_rel_l1=float(abs(p/p0-1).mean()),
                pressure_rel_max=float(abs(p/p0-1).max()))
    return info


def line_suite(*,incoming=False):
    results={}
    for n in (64,128,256,512):
        values,base=collision(n,incoming=incoming)
        boosted,test=collision(n,50.,incoming=incoming)
        err=float(abs(values-boosted).max())
        baseline=shear(n,None)
        dual=shear(n,incoming=incoming)
        results[str(n)]=dict(impact=base,boost50=test,boost_change=err,energy_shear=baseline,dual_shear=dual)
    return results


def volumes(out,backend,expanding,*,incoming=False):
    folder="incoming" if incoming else ("expanding" if expanding else "dual")
    tab=inputs(out)
    cs=read(out/"thermal_start.json")["sound_kms"]
    for n in (32,64):
        for label,eta in THRESHOLDS.items():
            for name in ("cool","thermal"):
                args=(case(name,n) if name=="cool" else initial(tab,n,matched=True,z1=9.,cs=cs))
                steps=24 if name=="cool" else 48
                file=out/folder/f"{name}_{n}_{label}"
                run(args,steps,file,backend=backend,closure="incoming" if incoming else "dual",eta=eta,adaptive=True,use_expansion=expanding)
                result=read(file.with_suffix(".json"))
                result.update(transfer_sha256=sha(out/"transfers.npz") if name=="thermal" else None,
                              spectra_sha256=sha(file.with_suffix(".npz")),case=name)
                write(file.with_suffix(".json"),result)


def summarize(out,expanding=True,*,incoming=False):
    folder="incoming" if incoming else ("expanding" if expanding else "dual")
    cs=read(out/"ramses"/"thermal_64.json")["settings"]["cs"]
    results={}
    for n in (32,64):
        for name in ("cool","thermal"):
            if name=="thermal":
                external(out,"thermal_slow",n,{**BASE,"cs":cs,"z1":9.},courant=.04,pressure_fix=True)
            key=f"{name}_{n}"
            ref=out/"ramses"/(f"thermal_slow_{n}.npz" if name=="thermal" else key+"_fix.npz")
            row={}
            for label,eta in THRESHOLDS.items():
                local=out/folder/f"{key}_{label}.npz"
                record=read(local.with_suffix(".json"))
                d=record["diagnostics"]
                if (record["n"]!=n or record["case"]!=name or record["spectra_sha256"]!=sha(local)
                    or {**{"use_expansion":False},**record["options"]}!=dict(
                            closure="incoming" if incoming else "dual",eta=eta,adaptive=True,use_expansion=expanding)
                    or (name=="thermal" and record["transfer_sha256"]!=sha(out/"transfers.npz"))
                    or not (d["cfl"]<=.45 and d["max_substep_motion"]<.5 and d["mass"]<1.e-10
                            and d["bulk"]<1.e-8 and d["min_pressure"]>0 and d["min_density"]>0)
                    or d["dual_updates"]!=2*n**3*d["accepted_steps"]):
                    raise ArithmeticError(f"Invalid cold case {key} {label}")
                same_start(local,ref,n,a1=.1)
                row[label]=dict(fraction=d["dual_replacements"]/d["dual_updates"],
                                diagnostics=d,vs_external=compare_files(local,ref))
                if label!="base":
                    row[label]["vs_base"]=compare_files(local,out/folder/f"{key}_base.npz")
            row["isentropic_control"]=compare_files(out/"smooth"/(key+".npz"),ref)
            results[key]=row
    return results


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=Path("runs"))
    cli.add_argument("--native",type=Path)
    cli.add_argument("--summarize",action="store_true")
    cli.add_argument("--line-only",action="store_true")
    switch=cli.add_mutually_exclusive_group()
    switch.add_argument("--incoming",action="store_true",help="Use incident flow and entropy proxy")
    switch.add_argument("--peculiar-only",action="store_true",help="Reproduce rejected cold control")
    cli.add_argument("--volumes-only",action="store_true")
    args=cli.parse_args()
    backend=None
    if args.native:
        from immortalis.native import Kernels
        backend=Kernels(args.native,2)
    if not args.summarize:
        lines={} if args.volumes_only else line_suite(incoming=args.incoming)
        if lines:
            write(args.out/("incoming_lines.json" if args.incoming else "dual_lines.json"),lines)
        for key,r in lines.items():
            print(key,r["impact"]["pressure_l1"],r["boost_change"],
                  r["energy_shear"]["pressure_rel_l1"],r["dual_shear"]["pressure_rel_l1"],flush=True)
        if not args.line_only:
            volumes(args.out,backend,not args.peculiar_only,incoming=args.incoming)
    if not args.line_only:
        measured=summarize(args.out,not args.peculiar_only,incoming=args.incoming)
        name="incoming" if args.incoming else ("dual" if args.peculiar_only else "expanding")
        write(args.out/(name+"_check.json"),measured)
        for name,row in measured.items():
            print(name,row["base"]["vs_external"]["end"]["0_2"],flush=True)
