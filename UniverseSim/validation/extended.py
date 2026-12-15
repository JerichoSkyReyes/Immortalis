"""Independent seeds and refinement checks on saved spectra, before any display.

This study is separate from the original pilot gates. No bins are removed
after measuring errors, including the 20–40 Mpc band. The reference for a
fractional error is always the second member of the comparison.
"""
import argparse
from pathlib import Path
import hashlib
import numpy as np
from .volume_check import compare, peak, BANDS, DENSITIES, VELOCITIES
from .criteria import LIMITS
from .sensitivity import BASE
from .qualification import read, write, conserved
from .ramses.build import REV
from .ramses.interface import sha
from .measure import FIELDS, modes

SEEDS=(42,43,44)
CHANNELS=dict(density=DENSITIES, velocity=VELOCITIES, pressure=("pressure",))


def local(out, tag, n, settings, *, matched, steps=192, adaptive=True, closure="energy",
          limiter="minmod", force_factor=1, retain_gas_self=False):
    file=out/"volume"/f"{tag}_{n}"
    row=read(file.with_suffix(".json"))
    diag=row["diagnostics"]
    policy=dict(closure=closure,limiter=limiter,adaptive=adaptive)
    if force_factor!=1:
        policy["force_factor"]=force_factor
    if retain_gas_self:
        policy["retain_gas_self"]=True
    if (row["n"]!=n or row["settings"]!=settings or row["matched"] is not matched
        or row["steps"]!=steps or row["transfer_sha256"]!=sha(out/"transfers.npz")
        or row["spectra_sha256"]!=sha(file.with_suffix(".npz"))
        or row["policy"]!=policy
        or not conserved(diag) or len(row["frames"])!=25
        or any(x["mass_error_dm"]>=LIMITS["mass"] for x in row["frames"])
        or (adaptive and diag["accepted_steps"]!=steps+diag["bisections"])):
        raise ValueError(f"Invalid local volume {tag} {n}")
    np.testing.assert_allclose([x["a"] for x in row["frames"]],np.geomspace(.05,1/3,25),
                               rtol=2.e-14,atol=0)
    return row


def external(out, tag, n, settings, *, courant=.3, pressure_fix=False):
    file=out/"ramses"/f"{tag}_{n}"
    ref=read(file.with_suffix(".json"))
    build=read(out/"ramses"/"build.json")
    cfg=ref["namelist"]
    if (build["revision"]!=REV or ref["exe"]!=build["sha256"] or ref["n"]!=n
        or ref["settings"]!=settings or ref["transfer_sha256"]!=sha(out/"transfers.npz")
        or ("spectra_sha256" in ref and ref["spectra_sha256"]!=sha(file.with_suffix(".npz")))
        or ref["log_sha256"]!=sha(file.with_suffix(".log"))
        or ref["inputs"]["params.nml"]!=hashlib.sha256(cfg.encode("ascii")).hexdigest()
        or f"courant_factor={courant}\n" not in cfg or "riemann='hllc'" not in cfg
        or ("pressure_fix=.true." in cfg)!=pressure_fix
        or ref["steps"][0]!=0 or len(ref["steps"])!=5 or min(np.diff(ref["steps"]))<=0
        or set(ref["initial"])!=set(FIELDS)
        or not all(0<=v<LIMITS["input_max"] for v in ref["initial"].values())
        or len(ref["diagnostics"])!=5 or any(not (r["min_pressure"]>0 and r["min_density"]>0
              and abs(r["mass"]-1)<1.e-6) for r in ref["diagnostics"])):
        raise ValueError(f"Invalid external volume {tag} {n}")
    return ref


def same_start(left,right,n,a1=1/3):
    with np.load(left) as x,np.load(right) as y:
        for data in (x,y):
            np.testing.assert_array_equal(data["k"],modes(n))
            np.testing.assert_allclose(data["a"],np.geomspace(.05,a1,3),rtol=1.e-7,atol=0)
        for key in FIELDS:
            np.testing.assert_allclose(x[key][0],y[key][0],rtol=0,atol=1.e-6)


def envelope(comparisons):
    """Worst field, realization and epoch in each channel, no cross-band pooling."""
    if not comparisons:
        raise ValueError("Empty ensemble")
    return {band:{channel:max(peak(err,band,fields) for err in comparisons)
                  for channel,fields in CHANNELS.items()} for band in BANDS}


def assess(out, *, fine=True):
    """Check all matched seeds, fixed-step repeat, thermal controls and refinement."""
    seeds={}
    observed=set()
    phases=set()
    for seed in SEEDS:
        a="matched" if seed==42 else f"seed{seed}"
        b="volume" if seed==42 else f"seed{seed}"
        params={**BASE,"seed":seed}
        row={"steps":{}}
        for n in (64,128):
            l=local(out,a,n,params,matched=True)
            r=external(out,b,n,params)
            row["steps"][str(n)]={"local":l["diagnostics"]["accepted_steps"],"external":r["steps"][-1],
                                  "initial_max":max(r["initial"].values())}
            if n==128:
                observed.add(r["inputs"]["ic/ic_deltab"])
                with np.load(out/"volume"/f"{a}_{n}.npz") as f:
                    phases.add(hashlib.sha256(f["gas"][0].tobytes()).hexdigest())
            same_start(out/"volume"/f"{a}_{n}.npz",out/"ramses"/f"{b}_{n}.npz",n)
            row["engines_"+str(n)]=compare(out,f"volume/{a}_{n}",f"ramses/{b}_{n}")
        row["local_64_128"]=compare(out,f"volume/{a}_64",f"volume/{a}_128")
        row["external_64_128"]=compare(out,f"ramses/{b}_64",f"ramses/{b}_128")
        if fine:
            l=local(out,a,192,params,matched=True,steps=288)
            row["steps"]["192"]={"local":l["diagnostics"]["accepted_steps"]}
            row["local_128_192"]=compare(out,f"volume/{a}_128",f"volume/{a}_192")
        seeds[str(seed)]=row
    if min(len(observed),len(phases))!=len(SEEDS):
        raise ValueError("Expected different initial phases for each seed")
    keys=[k for k in seeds["42"] if k!="steps"]
    maxima={k:envelope([row[k] for row in seeds.values()]) for k in keys}
    kept={}
    for band in BANDS:
        checks=[maxima[name][band] for name in ("local_64_128","external_64_128","engines_128")]
        kept[band]=all(e["density"]<LIMITS["cosmo_density"] and
                       e["velocity"]<LIMITS["cosmo_velocity"] for e in checks)
    local(out,"full",128,BASE,matched=False)
    local(out,"full",192,BASE,matched=False,steps=288)
    local(out,"fine_time",128,BASE,matched=False,steps=384,adaptive=False)
    spatial=compare(out,"volume/full_128","volume/full_192")
    temporal=compare(out,"volume/full_128","volume/fine_time_128")
    params={**BASE,"z1":9.,"cs":read(out/"ramses"/"thermal_64.json")["settings"]["cs"]}
    np.testing.assert_allclose(params["cs"],read(out/"thermal_start.json")["sound_kms"],rtol=1.e-13)
    control={}
    for name,courant in (("thermal",.3),("thermal_slow",.04)):
        external(out,name,64,params,courant=courant,pressure_fix=True)
        same_start(out/"smooth"/"thermal_64.npz",out/"ramses"/f"{name}_64.npz",64,.1)
        control[name]=compare(out,"smooth/thermal_64",f"ramses/{name}_64")
    control["reference_step_change"]=compare(out,"ramses/thermal_64","ramses/thermal_slow_64")
    return dict(seeds=seeds,envelope=maxima,matched_density_velocity_checks=kept,
                full_128_192=spatial,full_128_time=temporal,cold_early=control,
                limits=LIMITS,scope="Seed checks concern density and velocity on matched backgrounds only.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=Path("runs"))
    cli.add_argument("--through128",action="store_true",help="Use the 64 and 128 grids common to all paired seeds")
    args=cli.parse_args()
    result=assess(args.out,fine=not args.through128)
    write(args.out/("extended_128.json" if args.through128 else "extended.json"),result)
    print(result["envelope"])
    print(result["matched_density_velocity_checks"])
