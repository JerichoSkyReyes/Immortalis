"""Audit of the RAMSES pressure correction in the strong-shock comparison.

Vary the reference at fixed input and Courant factor. Include every variant,
even if the gas output fails the positivity check. Do not choose a correction
coefficient by proximity to the moving-layer solution.
"""
import argparse
import hashlib
from pathlib import Path
import numpy as np
from .qualification import read,write
from .pancake import CONFIGS,L
from .pancake_check import profiles,diagnostics,delta
from .layer_check import LEVELS,read_states,record,errors
from .pancake_check import modes,pressure_radius
from .ramses.interface import sha


def intervention(out,name,n,base):
    if name not in CONFIGS:
        raise ValueError("Unknown cold plane configuration")
    path=out/"ramses"/f"{name}_{n}"
    invalid=path.with_suffix(".rejected.json")
    if invalid.exists() and path.with_suffix(".json").exists():
        raise ValueError(f"Ambiguous run {path}")
    r=read(invalid if invalid.exists() else path.with_suffix(".json"))
    cfg=r["namelist"]
    # Only the pressure correction lines may differ.
    without=lambda s:[v for v in s.splitlines() if not v.startswith(("pressure_fix=","beta_fix="))]
    inputs=lambda row:{k:v for k,v in row["inputs"].items() if k!="params.nml"}
    if (without(cfg)!=without(base["namelist"]) or inputs(r)!=inputs(base) or len(inputs(r))!=11
        or r["inputs"]["params.nml"]!=hashlib.sha256(cfg.encode("ascii")).hexdigest()
        or r["exe"]!=base["exe"] or r["log_sha256"]!=sha(path.with_suffix(".log"))):
        raise ValueError(f"Unmatched control {path}")
    if not invalid.exists():
        return profiles(out,name,n),None
    log=path.with_suffix(".log").read_text(errors="replace")
    rows=r["rows"]
    if (CONFIGS[name] is not None or "pressure_fix=" in cfg or "beta_fix=" in cfg
        or r["status"]!="rejected" or r["reason"]!="Nonphysical gas snapshot"
        or "Run completed" not in log or len(rows)!=5 or rows[0]["min_pressure"]<=0
        or not any(v["nonpositive_cells"] for v in rows)
        or any(v["snapshot"]!=f"output_{j:05d}" or not 0<=v["nonpositive_cells"]<=n**3
               or not np.isfinite(v["min_pressure"])
               or (v["min_pressure"]<=0)!=(v["nonpositive_cells"]>0)
               for j,v in enumerate(rows,1))):
        raise ValueError(f"Rejected control lacks a positive initial state or measured failure {path}")
    return None,rows


def assess(out):
    frames,_=read_states(out,LEVELS[-1],"baseline",{})
    layer=record(frames)
    results={}
    for n in (32,64):
        base=read(out/"ramses"/f"pancake_{n}.json")
        primary=profiles(out,"pancake",n)
        cases={}
        for name,beta in CONFIGS.items():
            cube,err=intervention(out,name,n,base)
            if err is not None:
                cases[name]=dict(beta=beta,status="rejected",snapshots=err)
                continue
            np.testing.assert_allclose(cube[0],primary[0],atol=1.e-13,rtol=1.e-13)
            p=cube[:,3]
            d=diagnostics(cube)
            comparison=errors((modes(cube),p.mean(axis=-1),pressure_radius(p[-1])),layer)
            cases[name]=dict(beta=beta,status="measured",metrics=d,vs_layers=comparison,
                center_cell_fraction=float(p[-1,n//2]/p[-1].sum()),cell_width_Mpc=L/n,
                vs_default=delta(cube,primary))
        after=[v["metrics"]["after_pressure_mean"] for v in cases.values()
               if v["status"]=="measured" and v["beta"] is not None]
        results[str(n)]=dict(variants=cases,spread=max(after)/min(after))
    return dict(grids=results,interpretation="Reference sensitivity. The failed energy-only output "
                "is retained as a rejection and is excluded from the pressure ratios.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=Path("runs"))
    out=cli.parse_args().out
    results=assess(out)
    write(out/"plane_controls.json",results)
    for n,row in results["grids"].items():
        print(n,row["spread"],{k:v["status"] for k,v in row["variants"].items()})
