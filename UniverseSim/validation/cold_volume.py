"""Exploratory unheated gas from z=19 to z=2, with matched backgrounds.

The initialization uses the CAMB mean baryon temperature, uniform entropy
and separate species transfer functions. There is no reionization, radiative
evolution, or feedback. The diagnostic deliberately leaves the validated
smooth interval. No result here can promote a pressure law to the default.
"""
from pathlib import Path
import argparse
import numpy as np
from .qualification import read,write
from .cosmic import inputs,initial
from .volume import evolve_volume
from .ramses.cases import launch
from .ramses.reduce import reduce,record_failure
from .ramses.interface import sha
from .sensitivity import BASE
from .extended import local as local_record,external,same_start
from immortalis.gas import GAMMA
from .volume_check import compare

GRIDS=(32,64)
EXTERNAL={"cold_late":.15,"cold_slow":.075}
BETA={"cold_b001":.001,"cold_b100":.1}
LOCAL={"cold_late":("incoming",192),"cold_slow":("incoming",384),
       "cold_dual":("dual",192),"cold_energy":("energy",192)}


def params(out):
    return {**BASE,"cs":read(out/"thermal_start.json")["sound_kms"]}


def reference(out,exe,scratch,*,variation=False,fine=False):
    tab=inputs(out)
    cfg=params(out)
    sequence={key:.15 for key in BETA} if variation else EXTERNAL
    if fine:
        sequence={'cold_late':.15}
    for name,rate in sequence.items():
        for n in ((128,) if fine else GRIDS):
            key=f"{name}_{n}"
            case=scratch/key
            dest=out/"ramses"/key
            start=initial(tab,n,matched=True,**cfg)
            if not (case/"exe.sha256").exists():
                launch(exe,scratch,key,start,rate,pressure_fix=True,beta=BETA.get(name,.01))
            try:
                record=reduce(case,start,dest)
            except ValueError as e:
                if "Nonphysical gas" not in str(e):
                    raise
                record_failure(case,dest,start,e)
                print(key,"rejected",e,flush=True)
                continue
            record.update(settings=cfg,transfer_sha256=sha(out/"transfers.npz"),
                          spectra_sha256=sha(dest.with_suffix(".npz")))
            write(dest.with_suffix(".json"),record)
            print(key,record["steps"],record["diagnostics"][-1],flush=True)


def local(out,backend,names,*,fine=False):
    tab=inputs(out)
    cfg=params(out)
    for label in names:
        closure,steps=LOCAL[label]
        for n in ((128,) if fine else GRIDS):
            key=f"{label}_{n}"
            evolve_volume(out,tab,key,n,steps,cfg,backend=backend,matched=True,closure=closure)



def check_thermal_start(left,right):
    """The usual absolute check can miss a large *fractional* cold pressure error."""
    with np.load(left) as x,np.load(right) as y:
        measured={}
        for name in ("pressure","pressure_mean","pressure_std"):
            u,v=x[name][0],y[name][0]
            scale=float(np.linalg.norm(v))
            if not np.isfinite(scale) or scale<=0:
                raise ValueError("Missing initial thermal signal")
            error=float(np.linalg.norm(u-v)/scale)
            if not 0<=error<1.e-5:
                raise ArithmeticError(f"Initial {name} mismatch {error}")
            measured[name]=error
    return measured


def cold_stats(record):
    """Count stage interventions separately from net energy injected per volume."""
    d=record["diagnostics"]
    n=record["n"]
    label=record["policy"]["closure"]
    pressure=np.array([f["mean_pressure"] for f in record["frames"]])
    if not np.isfinite(pressure).all() or pressure.min()<=0:
        raise ValueError("Invalid pressure history")
    result=dict(closure=label,steps=d["accepted_steps"],mass=d["mass"],bulk=d["bulk"],
                motion=d["motion"],cfl=d["cfl"],min_pressure=d["min_pressure"],
                mean_pressure=pressure[::12].tolist())
    if label=="energy":
        if "dual_updates" in d or "absolute_adjustment" in d:
            raise ValueError("Unexpected entropy changes in energy control")
        return result
    count=d["dual_updates"]
    if (label not in ("dual","incoming") or count!=2*d["accepted_steps"]*n**3 or
        not 0<=d["dual_nonpositive_recovered"]<=d["dual_replacements"]<=count or
        not 0<=d["shock_guard"]<=count-d["dual_replacements"] or
        not 0<=d.get("entropy_unrepresentable",0)<=count-d["dual_replacements"] or
        not 0<=abs(d["energy_adjustment"])<=d["absolute_adjustment"]*(1.+1.e-12)<np.inf):
        raise ValueError("Inconsistent dual energy diagnostics")
    # Pressure and energy density are in common supercomoving units.
    # These are integrated corrections, NOT a total energy residual.
    thermal=float(pressure[-1]/(GAMMA-1))
    result.update(stage_updates=count,proxy_fraction=d["dual_replacements"]/count,
                  nonpositive_fraction=d["dual_nonpositive_recovered"]/count,
                  guarded_fraction=d["shock_guard"]/count,
                  entropy_unrepresentable=d.get("entropy_unrepresentable",0),
                  correction_net=d["energy_adjustment"],correction_abs=d["absolute_adjustment"],
                  net_over_final_thermal=d["energy_adjustment"]/thermal,
                  abs_over_final_thermal=d["absolute_adjustment"]/thermal)
    return result


def _evidence(path,means):
    with np.load(path) as saved:
        actual=saved["pressure_mean"]
        if actual.shape!=(3,) or not np.all(actual>0) or not np.isfinite(actual).all():
            raise ValueError("Empty pressure record")
        np.testing.assert_allclose(actual,means,rtol=5.e-13,atol=0)
        return actual.copy()


def assess(out, *, levels=(*GRIDS,128)):
    """Compare like starts, record all end states including strong disagreement."""
    cfg=params(out)
    all_runs={}
    comparisons={}
    grids={}
    for n in levels:
        if n not in (*GRIDS,128):
            raise ValueError("No planned cold experiment on this grid")
        sizes={}
        shared=None
        ref_path=out/"ramses"/f"cold_late_{n}.npz"
        main=out/"volume"/f"cold_late_{n}.npz"
        for name,courant in {**EXTERNAL,**dict.fromkeys(BETA,.15)}.items():
            if n==128 and name!="cold_late":
                continue
            base=f"ramses/{name}_{n}"
            path=out/(base+".npz")
            r=external(out,name,n,cfg,courant=courant,pressure_fix=True)
            beta=BETA.get(name,.01)
            ic={k:v for k,v in r["inputs"].items() if k.startswith("ic/")}
            if (r["spectra_sha256"]!=sha(path) or len(ic)!=11 or (shared is not None and shared!=ic)
                or r["namelist"].splitlines().count(f"beta_fix={beta:.12g}")!=1):
                raise ValueError(f"Cold inputs or switch differ for {base}")
            shared=ic
            if r["initial"]["pressure"]>1.e-5*r["diagnostics"][0]["pressure_mean"]:
                raise ValueError(f"Incorrect thermal scale for {base}")
            same_start(main,path,n)
            thermal=check_thermal_start(main,path)
            means=_evidence(path,[d["pressure_mean"] for d in r["diagnostics"][::2]])
            all_runs[base]=dict(steps=r["steps"][-1],courant=courant,beta=beta,
                                mean_pressure=means.tolist(),start_relative=thermal,
                                min_snapshot_pressure=min(d["min_pressure"] for d in r["diagnostics"]))
            if name!="cold_slow":
                sizes[name]=means[-1]
        for label,(closure,steps) in LOCAL.items():
            if n==128 and label!="cold_late":
                continue
            base=f"volume/{label}_{n}"
            path=out/(base+".npz")
            row=local_record(out,label,n,cfg,matched=True,steps=steps,closure=closure)
            record=cold_stats(row)
            _evidence(path,record["mean_pressure"])
            same_start(path,main,n)
            record["start_relative"]=check_thermal_start(path,ref_path)
            all_runs[base]=record
        if len(sizes)>1:
            grids[str(n)]=dict(beta_min=float(min(sizes.values())),beta_max=float(max(sizes.values())),
                               beta_spread=float(max(sizes.values())/min(sizes.values())))
    def between(x,y):
        p=np.array(all_runs[x]["mean_pressure"])
        q=np.array(all_runs[y]["mean_pressure"])
        ratios=p/q
        if not (np.isfinite(ratios).all() and ratios.min()>0):
            raise ArithmeticError("Undefined pressure comparison")
        errors=compare(out,x,y)
        comparisons[x+" vs "+y]=dict(mean_pressure_ratios=ratios.tolist(),modes=errors)
    for n in levels:
        v=f"volume/cold_late_{n}"
        r=f"ramses/cold_late_{n}"
        between(v,r)
        if n!=128:
            for name in ("cold_slow","cold_dual","cold_energy"):
                between(v,f"volume/{name}_{n}")
            for name in ("cold_slow",*BETA):
                between(r,f"ramses/{name}_{n}")
            between(f"volume/cold_slow_{n}",f"ramses/cold_slow_{n}")
        if n//2 in levels:
            for stem in ("volume","ramses"):
                between(f"{stem}/cold_late_{n//2}",f"{stem}/cold_late_{n}")
    return dict(settings=cfg,levels=list(levels),runs=all_runs,comparisons=comparisons,
                sensitivity=grids,pressure_validated=False,
                interpretation=["Initial, geometric midpoint and final pressure means are in code units.",
                   "The second run is the denominator for each reported ratio or fractional error.",
                   "Energy adjustments sum the absolute or signed entropy replacements with RK weights.",
                   "The cold experiment omits reionization and cooling. Pressure is diagnostic only."])


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=Path("runs"))
    cli.add_argument("--reference",type=Path)
    cli.add_argument("--fine",action="store_true",help="Reference or chosen model at 128 cubed")
    cli.add_argument("--scratch",type=Path)
    cli.add_argument("--native",type=Path)
    cli.add_argument("--beta",action="store_true",help="Repeat at beta=0.001 and 0.1")
    cli.add_argument("--local",nargs="+",choices=list(LOCAL))
    cli.add_argument("--summarize",action="store_true",help="Recompute the assessment of all grids")
    cli.add_argument("--through64",action="store_true",help="Summarize only the two grids with full control sweeps")
    args=cli.parse_args()
    if args.through64 and (not args.summarize or args.fine):
        cli.error("--through64 requires --summarize without --fine")
    if not (args.local or args.reference or args.summarize):
        cli.error("Choose --local, --reference or --summarize")
    if args.reference:
        if not args.scratch:
            cli.error("Reference path requires a scratch directory")
        if args.beta and args.fine:
            cli.error("Use the baseline correction for the fine reference")
        reference(args.out,args.reference,args.scratch,variation=args.beta,fine=args.fine)
    if args.local:
        backend=None
        if args.native:
            from immortalis.native import Kernels
            backend=Kernels(args.native,2)
        local(args.out,backend,args.local,fine=args.fine)
    if args.summarize:
        report=assess(args.out,levels=GRIDS if args.through64 else (*GRIDS,128))
        write(args.out/("cold_volume_64.json" if args.through64 else "cold_volume.json"),report)
        print(report["sensitivity"])
        for key,row in report["comparisons"].items():
            print(key,row["mean_pressure_ratios"][-1])
