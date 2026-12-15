"""Resolution and cross-engine evidence for a cold gravitating plane wave."""
import argparse
import hashlib
from pathlib import Path
import numpy as np
from . import pancake as problem
from .pancake import A0,A1,AC,L,CHANNELS,SETTINGS
from immortalis.gas import GAMMA
from .qualification import read,write
from .ramses.build import REV
from .ramses.interface import sha

LEVELS=(32,64,128,256,512,1024,2048)
EXTERNAL=(32,64,128)
FORMULATIONS=("energy","dual","incoming")
TIMES=(A0,np.sqrt(A0*A1),A1)


def generate(out,backend=None,*,replace=False):
    dest=out/"plane"
    dest.mkdir(exist_ok=True,parents=True)
    for n in LEVELS:
        for model in FORMULATIONS:
            for slow in (False,True) if n in (128,512) else (False,):
                path=dest/(f"{model}_{n}"+("_slow" if slow else ""))
                if path.with_suffix(".json").is_file() and not replace:
                    continue
                v,r=problem.line(n,closure=model,steps=n*(4 if slow else 2))
                r.update(settings=SETTINGS,times=TIMES,eta=.001 if model!="energy" else None)
                data=dict(profiles=v)
                if n in (32,):
                    full=problem.full3d(n,model,backend)
                    data["full3d"]=full
                    r["max_3d_residual"]=float(abs(v-full).max())
                np.savez_compressed(path.with_suffix(".npz"),**data)
                r["profile_sha256"]=sha(path.with_suffix(".npz"))
                write(path.with_suffix(".json"),r)
                print(path.name,"3d",r.get("max_3d_residual"),"mean P",v[:,3].mean(axis=-1),flush=True)



def starting_line(n):
    x,_,g,_=problem.initial(n,full=False)
    return problem.line_state(x,g)


def check_profiles(v,n):
    if (v.shape!=(3,4,n) or not np.isfinite(v).all() or v[:,0].min()<=0
        or v[:,3].min()<=0 or v[:,1].min()<-1.e-12
        or abs(v[:,:2].mean(axis=-1)-1).max()>1.e-6):
        raise ValueError("Invalid planar profiles")
    np.testing.assert_allclose(v[0],starting_line(n),rtol=0,atol=2.e-6)


def profiles(out,name,n,*,slow=False):
    key=f"{name}_{n}"+("_slow" if slow else "")
    is_ext=name in problem.CONFIGS
    path=out/("ramses" if is_ext else "plane")/key
    r=read(path.with_suffix(".json"))
    data=path.with_suffix(".profiles.npz" if is_ext else ".npz")
    if (r["profile_sha256"]!=sha(data) or r["n"]!=n or r["settings"]!=SETTINGS):
        raise ValueError(f"Mismatched profiles {key}")
    np.testing.assert_allclose(r["times"],TIMES,rtol=1.e-7,atol=0)
    with np.load(data) as file:
        v=file["profiles"]
        check_profiles(v,n)
        if not is_ext and n==32:
            err=float(abs(file["full3d"]-v).max())
            if r["max_3d_residual"]!=err or not err<1.e-9:
                raise ArithmeticError(f"Plane reduction failed {key}")
    if is_ext:
        build=read(out/"ramses"/"build.json")
        cfg=r["namelist"]
        rate=.12 if slow else .24
        beta=problem.CONFIGS[name]
        if (build["revision"]!=REV or r["exe"]!=build["sha256"]
            or r["log_sha256"]!=sha(path.with_suffix(".log"))
            or r["inputs"]["params.nml"]!=hashlib.sha256(cfg.encode("ascii")).hexdigest()
            or f"courant_factor={rate}\n" not in cfg or "riemann='hllc'" not in cfg
            or r["courant_factor"]!=rate or ("pressure_fix=.true." in cfg)!=(beta is not None)
            or (beta is not None and cfg.splitlines().count(f"beta_fix={beta:.12g}")!=1)
            or (beta is None and "beta_fix=" in cfg)
            or ("spectra_sha256" in r and r["spectra_sha256"]!=sha(path.with_suffix(".npz")))
            or max(r["initial"].values())>1.e-6 or np.max(r["max_transverse_change"])>1.e-5
            or len(r["steps"])!=5 or min(np.diff(r["steps"]))<=0
            or len(r["diagnostics"])!=5 or not all(q["min_pressure"]>0 and q["min_density"]>0
                  and abs(q["mass"]-1)<1.e-6 for q in r["diagnostics"])):
            raise ValueError(f"Invalid RAMSES record {key}")
        # Independently verify that the transverse average is in register
        # with the Fourier projection of the full cubes saved by reduce().
        with np.load(path.with_suffix(".npz")) as file:
            k=file["k"]
            use=(k[1]==0)&(k[2]==0)&(k[0]>0)
            np.testing.assert_array_equal(k[0,use],np.arange(1,9))
            np.testing.assert_allclose(file["a"],TIMES,rtol=1.e-7,atol=0)
            for i,label in enumerate(CHANNELS):
                ref=file[label]
                if label=="gas_u":
                    ref=ref[:,0,:]
                np.testing.assert_allclose(ref[:,use],modes(v[:,i]),atol=1.e-12,rtol=1.e-10)
        np.testing.assert_allclose(v[:,3].mean(axis=-1),[q["pressure_mean"] for q in
                                    r["diagnostics"][::2]],rtol=1.e-12,atol=1.e-14)
    else:
        if (name not in FORMULATIONS or r["closure"]!=name or r["steps"]!=n*(4 if slow else 2)
            or r["eta"]!=(.001 if name!="energy" else None)
            or not (0<r["cfl"]<=.45 and 0<r["motion"]<.5 and 0<=r["mass"]<1.e-10
                    and 0<=r["bulk"]<1.e-9)
            or (name!="energy" and r["stats"]["dual_updates"]!=2*n*r["steps"])):
            raise ValueError(f"Invalid local plane {key}")
    return v


def modes(frame):
    return np.fft.rfft(frame,axis=-1)[...,1:9]/frame.shape[-1]


def rel(x,y):
    amp=np.linalg.norm(y)
    if not (np.isfinite(amp) and amp>0):
        raise ValueError("Unusable reference")
    return float(np.linalg.norm(x-y)/amp)


def delta(v,w):
    """Compare DC separately and always compare the same physical modes."""
    result={}
    for j,label in ((1,"before"), (2,"after")):
        x,y=v[j],w[j]
        a,b=modes(x),modes(y)
        row=dict(modes_1_8={k:rel(f,g) for k,f,g in zip(CHANNELS,a,b)},
                 pressure_mean_ratio=float(x[3].mean()/y[3].mean()))
        if x.shape==y.shape:
            row["profile_rel_rms"]={k:rel(f,g) for k,f,g in zip(CHANNELS,x,y)}
        result[label]=row
    return result


def pressure_radius(p,fraction=.9):
    """Half-width containing a fraction of the integral around the midplane.

    Piecewise-constant pressure in cells centred on x=i L/n, with a half cell
    at each end on [0,L/2]. This width is not a direct estimate of shock speed.
    """
    n=len(p)
    if n%2 or not 0<fraction<1 or not np.isfinite(p).all() or p.min()<=0:
        raise ValueError("Invalid pressure input")
    h=n//2
    j=np.arange(h+1)
    marginal=.5*(p[h-j]+p[(h+j)%n])
    widths=np.ones(h+1)*(L/n)
    widths[[0,-1]]*=.5
    cum=np.r_[0.,np.cumsum(widths*marginal)]
    return float(np.interp(fraction*cum[-1],cum,np.r_[0.,np.cumsum(widths)]))


def diagnostics(v):
    """The before-crossing adiabatic comparison uses the local evolved density."""
    n=v.shape[-1]
    d,u=problem.limiting_line(n,TIMES[1])
    entropy=np.mean(v[0,3]/v[0,0]**GAMMA)
    predicted=entropy*v[1,0]**GAMMA
    return dict(before_gas_vs_dust=rel(v[1,0],d),before_speed_vs_dust=rel(v[1,2],u),
                before_pressure_mean=float(v[1,3].mean()),
                before_adiabatic_mean_ratio=float(v[1,3].mean()/predicted.mean()),
                after_pressure_mean=float(v[2,3].mean()),
                after_pressure_max=float(v[2,3].max()),
                after_pressure_radius90_Mpc=pressure_radius(v[2,3]),
                after_gas_max=float(v[2,0].max()), min_pressure=float(v[:,3].min()))


def assess(out):
    details,grids,external,refinement,step={},{},{},{},{}
    for name in (*FORMULATIONS,"pancake"):
        levels=EXTERNAL if name=="pancake" else LEVELS
        grids[name]={}
        details[name]={}
        refinement[name]={}
        step[name]={}
        for n in levels:
            v=grids[name][n]=profiles(out,name,n)
            details[name][str(n)]=diagnostics(v)
            if n//2 in grids[name]:
                refinement[name][str(n)]=delta(grids[name][n//2],v)
            if n in ((64,) if name=="pancake" else (128,512)):
                step[name][str(n)]=delta(v,profiles(out,name,n,slow=True))
    for name in FORMULATIONS:
        external[name]={str(n):delta(grids[name][n],grids["pancake"][n]) for n in EXTERNAL}
    return dict(settings=SETTINGS,times=list(TIMES),diagnostics=details,vs_ramses=external,
                coarse_vs_fine=refinement,step_vs_half=step,
                interpretation="Exploratory stress test. Dust has no post-crossing gas solution here.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=Path("runs"))
    cli.add_argument("--native",type=Path)
    cli.add_argument("--replace",action="store_true")
    cli.add_argument("--summarize",action="store_true")
    args=cli.parse_args()
    backend=None
    if args.native:
        from immortalis.native import Kernels
        backend=Kernels(args.native,2)
    if not args.summarize:
        generate(args.out,backend,replace=args.replace)
    result=assess(args.out)
    write(args.out/"pancake.json",result)
    for name,rows in result["diagnostics"].items():
        for n,row in rows.items():
            print(name,n,*(f"{row[k]:.6g}" for k in ("before_gas_vs_dust","before_adiabatic_mean_ratio",
                        "after_pressure_mean","after_pressure_radius90_Mpc")))
