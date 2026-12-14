"""Independent moving layers and comparisons for the cold plane collapse."""
from pathlib import Path
import argparse
import numpy as np
from . import moving_layers as ml
from .qualification import read,write
from .ramses.interface import sha

LEVELS=(64,128,256,512,1024,2048,4096)
VARIATIONS={"halfstep":dict(courant=.09),"fewer_sheets":dict(copies=2),
            "more_sheets":dict(copies=8),"viscous":dict(viscosity=1.5),
            "unlimited":dict(limited=False)}


def jobs():
    for n in LEVELS:
        yield n,"baseline",{}
        if n in (128,512):
            for label,opts in VARIATIONS.items():
                yield n,label,opts


def generate(out,replace=False):
    path=out/"layers"
    path.mkdir(exist_ok=True,parents=True)
    for n,name,opts in jobs():
        file=path/f"{name}_{n}"
        if not replace and file.with_suffix(".json").is_file():
            continue
        frames,meta=ml.advance(ml.Plane(),n,**opts)
        data={key:np.stack([s[i] for s in frames]) for i,key in enumerate(ml.State._fields)}
        np.savez_compressed(file.with_suffix(".npz"),**data)
        meta["sha256"]=sha(file.with_suffix(".npz"))
        write(file.with_suffix(".json"),meta)
        print(name,n,*(r["steps"] for r in meta["frames"]),
              *(r["mean_pressure"] for r in meta["frames"]),meta["frames"][-1]["max_density"],flush=True)



def wall(n,*,v0=1.,sound=.01,end=.08):
    """Symmetric, supersonic collision via reflection. No gravity in this test."""
    if type(n) is not int or n<16 or n%2 or min(v0,sound,end)<=0:
        raise ValueError("Invalid wall experiment")
    m=1./n
    x=np.linspace(0.,.5,n//2+1)
    v=np.full_like(x,-v0)
    v[0]=0
    gamma=ml.GAMMA
    p0=sound**2/gamma
    e=np.full(len(x)-1,p0/(gamma-1))
    energy=.5*ml.gas_energy(v,e)
    # Shock speed in the initial upstream rest frame, and then in the wall frame.
    q=(gamma+1)*v0/4
    U=q+np.sqrt(q*q+sound**2)
    front=(U-v0)*end
    p2=p0+v0*U
    d2=U/(U-v0)
    t=0.
    count=0
    maxdev=0.
    while t<end:
        dt=min(end-t,ml.limit(x,v,e,.18))
        x,v,e=ml.gas_step(x,v,e,m,dt)
        t+=dt
        count+=1
        maxdev=max(maxdev,abs(.5*ml.gas_energy(v,e)-energy-p0*v0*t))
        if count>100*n:
            raise ArithmeticError("Shock step count")
    rho=m/np.diff(x)
    press=(gamma-1)*rho*e
    extent=.2
    if not front<extent<x[-1]:
        raise ValueError("Shock has left comparison window")
    back=np.maximum(0.,np.minimum(front,x[1:])-x[:-1])
    ahead=np.maximum(0.,np.minimum(extent,x[1:])-np.maximum(front,x[:-1]))
    def l1(values,high,low):
        return float(np.sum(back*abs(values-high)+ahead*abs(values-low))/extent)
    return dict(steps=count,pressure_l1=l1(press,p2,p0),density_l1=l1(rho,d2,1.),
                front=front,pressure_exact=float(p2),pressure_peak=float(press.max()),
                max_energy_error=maxdev)


def read_states(out,n,name,opts):
    file=out/"layers"/f"{name}_{n}"
    path=file.with_suffix(".npz")
    meta=read(file.with_suffix(".json"))
    inputs=dict(copies=4,courant=.18,viscosity=1.,limited=True)
    inputs.update(opts)
    p=ml.Plane()
    if (meta["layers"]!=n or meta["plane"]!=vars(p) or meta["sha256"]!=sha(path)
        or any(meta[k]!=v for k,v in inputs.items()) or len(meta["frames"])!=2):
        raise ValueError(f"Invalid metadata {file}")
    initial=ml.initial(p,n,inputs["copies"])
    with np.load(path) as data:
        raw=[data[k] for k in ml.State._fields]
        for a,b in zip(raw,initial):
            if a.shape!=(3,)+b.shape or not np.isfinite(a).all():
                raise ValueError("Corrupt layer data")
            np.testing.assert_allclose(a[0],b,atol=1.e-14,rtol=1.e-12)
        states=[ml.State(*r) for r in zip(*raw)]
    for a,s,r in zip((.08,.16),states[1:],meta["frames"]):
        if (r["a"]!=a or not 0<=r["sum_abs_hydro_energy_drift"]<1.e-9
            or s.x[0]!=0. or s.x[-1]!=p.length/2 or s.v[0]!=0. or s.v[-1]!=0.
            or not (np.diff(s.x).min()>0 and s.e.min()>0 and 0<=s.y.min()
                    and s.y.max()<=p.length/2 and r["steps"]>0)
            or not abs(r["elapsed_tau"]-2*(1/np.sqrt(p.a0)-1/np.sqrt(a)))<1.e-8):
            raise ArithmeticError("Invalid layer evolution")
        d=(p.length/n)/np.diff(s.x)
        pressure=(ml.GAMMA-1)*d*s.e
        np.testing.assert_allclose([r["mean_pressure"],r["pressure_at_start_entropy"],r["max_density"]],
                [(pressure*np.diff(s.x)).sum()*2/p.length,
                 (p.entropy()*d**ml.GAMMA*np.diff(s.x)).sum()*2/p.length,d.max()],rtol=1.e-13,atol=0.)
    return states,meta


def layer_modes(state,length=20.,cap=8):
    """Integrate constant density and pressure in each layer and linear u(x).

    The mirrored flow is even in scalar fields and odd in velocity.
    Shift the centre back to x=L/2. Cold sheets are point masses.
    """
    x,u,e,y,_=state
    order=np.arange(1,cap+1)[:,None]
    k=order*(2*np.pi/length)
    phase=(-1.)**order
    dx=np.diff(x)
    d=(length/2)/len(dx)/dx
    pm=(ml.GAMMA-1)*d*e
    centers=.5*(x[1:]+x[:-1])
    angle=k*centers
    z=.5*k*dx
    span=np.sinc(z/np.pi)
    # Integral of t sin(z*t) for t in [-1,1], divided by 2.
    ramp=np.where(z<1.e-3,z*(1./3-z*z/30+z**4/840),(span-np.cos(z))/z)
    projection=phase*dx*2/length
    even=projection*np.cos(angle)*span
    odd=-1j*projection*(np.sin(angle)*span*(.5*(u[1:]+u[:-1]))
                        +np.cos(angle)*ramp*(.5*np.diff(u)))
    return np.stack([(even*d).sum(axis=1),(phase*np.cos(k*y)).mean(axis=1),
                     odd.sum(axis=1),(even*pm).sum(axis=1)])


def radius90(state):
    dx=np.diff(state.x)
    pressure=(ml.GAMMA-1)*state.e/dx  # constant layer mass cancels
    cum=np.r_[0.,np.cumsum(pressure*dx)]
    return float(np.interp(.9*cum[-1],cum,state.x))


def record(states):
    m=np.stack([layer_modes(s) for s in states])
    integral=np.asarray([float((ml.GAMMA-1)*np.mean(s.e)) for s in states])
    return m,integral,radius90(states[-1])


def errors(test,reference):
    from .pancake_check import rel,CHANNELS
    a,p,r=test
    b,q,s=reference
    ans={}
    for i,name in ((1,"before"),(2,"after")):
        ans[name]=dict(modes_1_8={k:rel(x,y) for k,x,y in zip(CHANNELS,a[i],b[i])},
                       pressure_mean_ratio=float(p[i]/q[i]))
    ans["radius90_ratio"]=r/s
    return ans


def validate_problem():
    from .pancake import SETTINGS, initial
    from .pancake_check import TIMES
    p=ml.Plane()
    if SETTINGS!=dict(length_Mpc=p.length,start=p.a0,crossing=p.collapse,
                      stop=TIMES[2],sound_kms=p.cs,baryon_fraction=p.fraction):
        raise ValueError("Layer and Eulerian problems differ")
    if tuple(TIMES)!=(p.a0,.08,.16) or initial(16,full=False)[-1].params.H0!=p.H0:
        raise ValueError("Units and output epochs must match")
    # The particle sampling and fluid representation are deliberately
    # different. At equal cold sampling the initial sheets MUST coincide.
    for n in (32,64):
        x,v,_,_=initial(n,full=False)
        s=ml.initial(p,n,1)
        np.testing.assert_allclose(s.y,x[n//2:]-p.length*.5,atol=5.e-15,rtol=1.e-14)
        np.testing.assert_allclose(s.w,v[n//2:],atol=5.e-15,rtol=1.e-14)


def compare_grid(out,name,n,reference):
    from .pancake_check import profiles,modes,pressure_radius
    v=profiles(out,name,n)
    return errors((modes(v),v[:,3].mean(axis=1),pressure_radius(v[2,3])),reference)


def assess(out,*,with_grid=True):
    """Use the most refined independent layer solution as a numerical comparator."""
    from .pancake_check import LEVELS as EULER,FORMULATIONS,EXTERNAL
    validate_problem()
    wall_runs={str(n):wall(n) for n in (64,128,256,512)}
    for field in ("density_l1","pressure_l1"):
        seq=[w[field] for w in wall_runs.values()]
        if not all(x>y>0 for x,y in zip(seq,seq[1:])):
            raise ArithmeticError("Reflecting wall refinement failed")
    if max(e["max_energy_error"] for e in wall_runs.values())>1.e-11:
        raise ArithmeticError("Wall work does not balance gas energy")
    summary={}
    controls={}
    by_size={}
    refined={}
    for n,name,opts in jobs():
        frames,r=read_states(out,n,name,opts)
        d=record(frames)
        b,a=r["frames"]
        if b["sheet_reflections"]!=0 or a["sheet_reflections"]<=0:
            raise ValueError("Before/after crossing phases changed")
        if name=="baseline":
            summary[str(n)]=dict(before_pressure=b["mean_pressure"],
                    before_adiabatic_mean_ratio=b["mean_pressure"]/b["pressure_at_start_entropy"],
                    after_pressure=a["mean_pressure"],after_pressure_radius90_Mpc=d[-1],
                    after_peak_density=a["max_density"],after_min_width_Mpc=a["min_width"],
                    sum_abs_hydro_energy_drift=a["sum_abs_hydro_energy_drift"],
                    sheet_reflections=a["sheet_reflections"],steps=a["steps"])
            by_size[n]=d
            if n//2 in by_size:
                refined[str(n)]=errors(by_size[n//2],d)
        else:
            controls.setdefault(str(n),{})[name]=errors(d,by_size[n])
    grid={}
    if with_grid:
        for label in (*FORMULATIONS,"pancake"):
            levels=EULER if label!="pancake" else EXTERNAL
            grid[label]={str(n):compare_grid(out,label,n,by_size[LEVELS[-1]]) for n in levels}
    return dict(wall=wall_runs,baseline=summary,coarse_vs_fine=refined,controls_vs_baseline=controls,
                reference_layers=LEVELS[-1],grid_vs_layers=grid,
                notes=["All ratios use the second named calculation as denominator.",
                       "Low modes include grid and mass-assignment effects. No deconvolution.",
                       "A separate implementation for plane symmetry. The independent external code is RAMSES.",
                       "The accumulated hydro residual excludes work by gravity."])


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=Path("runs"))
    cli.add_argument("--replace",action="store_true")
    cli.add_argument("--summarize",action="store_true")
    args=cli.parse_args()
    if not args.summarize:
        generate(args.out,args.replace)
    result=assess(args.out)
    write(args.out/"layer_check.json",result)
    for n,row in result["baseline"].items():
        print(n,row["before_adiabatic_mean_ratio"],row["after_pressure"],row["after_pressure_radius90_Mpc"])
