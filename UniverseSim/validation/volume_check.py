"""Recompute errors from measured modes, with matched times and backgrounds."""
from pathlib import Path
import argparse
import numpy as np
from .qualification import require_pilots,conserved,read,write
from .cosmic import inputs
from .ramses.reduce import compare_files
from .ramses.interface import snapshot,sha
from .measure import FIELDS,spectrum,primitive_array
from .criteria import LIMITS
from .sensitivity import BASE, summarize
from .cold import compare_cold
from .spectral import reference,summarize as spectral_summary

GRIDS=(32,64,128)
BANDS=("0_2","2_4","4_8")
DENSITIES=("gas","cold")
VELOCITIES=("gas_u","cold_momentum")


def compare(out,first,second):
    """Compare like coefficients. Ignore DC, require common physical band."""
    return compare_files(out/(first+".npz"),out/(second+".npz"))


def validate_identity(out,label,n,matched,transfer):
    file=out/"volume"/f"{label}_{n}"
    row=read(file.with_suffix(".json"))
    if (row["settings"]!=BASE or row["n"]!=n or row["steps"]!=192 or row["matched"]!=matched or
        row["policy"]!=dict(closure="energy",adaptive=True,limiter="minmod") or
        row["transfer_sha256"]!=transfer or row["spectra_sha256"]!=sha(file.with_suffix(".npz"))):
        raise ValueError(f"Run identity mismatch for {file}")
    diag=row["diagnostics"]
    if (not conserved(diag) or diag["accepted_steps"]!=row["steps"]+diag["bisections"]
        or len(row["frames"])!=25 or any(x["mass_error_dm"]>=1.e-10 for x in row["frames"])):
        raise ArithmeticError(f"Run quality failure in {file}")
    np.testing.assert_allclose([f["a"] for f in row["frames"]],np.geomspace(.05,1/3,25),
                               rtol=2e-14,atol=0)
    return row


def peak(err,band,keys=DENSITIES):
    values=[err[t][band][f] for t in ("mid","end") for f in keys]
    if any(x is None or not 0<=x<np.inf for x in values):
        raise ArithmeticError("Undefined comparison")
    return max(values)


def independent_solution(out):
    exact,info=reference()
    with np.load(out/"spectral.npz") as npz:
        np.testing.assert_allclose(npz["fine"],exact,atol=1.e-10,rtol=0)
        np.testing.assert_allclose(npz["coarse"],exact,atol=1.e-9,rtol=0)
        scores={str(n):spectral_summary(npz[f"grid_{n}"],exact) for n in (16,32,64)}
    return scores


def assessment(out,grids=GRIDS):
    inputs(out)
    transfer=sha(out/"transfers.npz")
    build=read(out/"ramses"/"build.json")
    result=dict(comparisons={},steps={},resolution={},background={},diagnostics={})
    for n in grids:
        full=validate_identity(out,"full",n,False,transfer)
        matched=validate_identity(out,"matched",n,True,transfer)
        label=f"volume_{n}"
        r=read(out/"ramses"/(label+".json"))
        if (r["exe"]!=build["sha256"] or r["transfer_sha256"]!=transfer or r["settings"]!=BASE
            or r["n"]!=n or r["steps"][0]!=0 or max(r["initial"].values())>=LIMITS["input_max"]
            or any(t["min_pressure"]<=0 or t["min_density"]<=0 or abs(t["mass"]-1.)>1.e-6
                   for t in r["diagnostics"])):
            raise ValueError(f"Unmatched or invalid independent volume at grid {n}")
        with (np.load(out/"volume"/f"matched_{n}.npz") as m,
              np.load(out/"volume"/f"full_{n}.npz") as f,
              np.load(out/"ramses"/(label+".npz")) as e):
            for field in FIELDS:
                np.testing.assert_allclose(m[field][0],f[field][0],rtol=0,atol=5e-14)
                np.testing.assert_allclose(m[field][0],e[field][0],rtol=0,atol=1.e-6)
        result["comparisons"][str(n)]=compare(out,f"volume/matched_{n}","ramses/"+label)
        result["background"][str(n)]=compare(out,f"volume/matched_{n}",f"volume/full_{n}")
        result["diagnostics"][str(n)]=dict(full=full["diagnostics"],matched=matched["diagnostics"],
                                            external_steps=r["steps"][-1],input=r["initial"])
    for a,b in zip(grids,grids[1:]):
        result["resolution"][f"{a}_{b}"]={
            k:compare(out,f"{stem}_{a}",f"{stem}_{b}") for k,stem in
            (("full","volume/full"),("matched","volume/matched"),("ramses","ramses/volume"))}
    result["steps"]["full"]=compare(out,"volume/time_64","volume/full_64")
    result["steps"]["matched"]=compare(out,"native/volume_64","volume/matched_64")
    result["steps"]["ramses"]=compare(out,"ramses/volume_64","ramses/volume_slow_64")
    if tuple(grids)==GRIDS:
        flags={}
        for b in BANDS:
            comparisons=result["comparisons"]
            dy=result["resolution"]["64_128"]
            coarser=result["resolution"]["32_64"]
            checks=dict(
                external_density=peak(comparisons["128"],b)<LIMITS["cosmo_density"],
                external_velocity=peak(comparisons["128"],b,VELOCITIES)<LIMITS["cosmo_velocity"],
                spatial_density=all(peak(test,b)<LIMITS["cosmo_density"] for test in dy.values()),
                spatial_velocity=all(peak(test,b,VELOCITIES)<LIMITS["cosmo_velocity"] for test in dy.values()),
                improving=all(peak(dy[k],b)<peak(coarser[k],b) for k in dy),
                time_64=all(peak(t,b)<LIMITS["cosmo_time"] for t in result["steps"].values()))
            flags[b]=dict(checks=checks,in_scope=all(checks.values()))
        result["bands"]=flags
    return result


def raw(out,scratch,n):
    """Inspect the actual RAMSES endpoint and preserve matched density fields."""
    from immortalis.particles import counts
    key=f"volume_{n}"
    ref=read(out/"ramses"/(key+".json"))
    folder=Path(scratch)/key
    for name,digest in ref["outputs"].items():
        if name.startswith("output_00005/") and sha(folder/name)!=digest:
            raise ValueError("External endpoint checksum mismatch")
    info,x,u,w=snapshot(folder/"output_00005",160.)
    if abs(info["aexp"]-1./3)>1e-10:
        raise ValueError("Unmatched scale factor")
    fields=spectrum(x,u,w,160.)
    with np.load(out/"ramses"/(key+".npz")) as stored:
        for name in FIELDS:
            np.testing.assert_allclose(fields[name],stored[name][-1],rtol=0,atol=1.e-12)
    dest=out/"external"
    dest.mkdir(exist_ok=True)
    np.savez(dest/(key+".npz"),gas=w[0].astype("<f4"),cold=counts(x,n,160.).astype("<f4"))
    print("Independent endpoint checked",n,flush=True)


def verify_archive(out,key):
    """Check all archived densities and recompute endpoint statistics."""
    row=read(out/"volume"/(key+".json"))
    n=row["n"]
    folder=out/"arrays"/key
    if len(row["arrays"])!=26:
        raise ValueError(f"Missing raw fields for {key}")
    for name,digest in row["arrays"].items():
        if sha(folder/name)!=digest:
            raise ValueError(f"Array checksum mismatch for {name}")
    for i,frame in enumerate(row["frames"]):
        with np.load(folder/f"frame_{i:02d}.npz") as f:
            if abs(float(f["a"])-frame["a"])>1.e-14:
                raise ValueError("Epoch mismatch")
            for field in DENSITIES:
                d=f[field].astype(float)
                if (d.shape!=(n,)*3 or abs(d.mean()-1)>1.e-7 or not np.isfinite(d).all() or
                    d.min()<0 or not np.isclose(d.std(),frame["rms_"+field],rtol=1.e-6,atol=1.e-9)):
                    raise ArithmeticError(f"Invalid saved density in {key} {i} {field}")
                if i in (0,12,24):
                    with np.load(out/"volume"/(key+".npz")) as ref:
                        vals=np.fft.fftn(d)[tuple(ref["k"])]/n**3
                        np.testing.assert_allclose(vals,ref[field][i//12],atol=8.e-9,rtol=0)
    with np.load(folder/"endpoint.npz") as end:
        fields=spectrum(end["x_Mpc"],end["u_Mpc"],primitive_array(end["gas"]),160.)
        with np.load(out/"volume"/(key+".npz")) as ref:
            for name in FIELDS:
                np.testing.assert_allclose(fields[name],ref[name][-1],rtol=0,atol=1.e-12)
    print("Archive checked",key,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=Path("runs"))
    p.add_argument("--raw",type=Path)
    p.add_argument("--grids",nargs="+",default=GRIDS,type=int)
    p.add_argument("--archives",action="store_true")
    p.add_argument("--reduce-only",action="store_true")
    args=p.parse_args()
    if args.raw:
        for n in args.grids:
            raw(args.out,args.raw,n)
    if args.archives:
        for n in args.grids:
            for label in ("full","matched"):
                verify_archive(args.out,f"{label}_{n}")
    if not args.reduce_only:
        result=assessment(args.out,args.grids)
        result["spectral"]=independent_solution(args.out)
        if tuple(args.grids)==GRIDS:
            write(args.out/"volume_check.json",result)
            print(result["bands"])
        else:
            print(result["comparisons"][str(args.grids[-1])]["end"])
