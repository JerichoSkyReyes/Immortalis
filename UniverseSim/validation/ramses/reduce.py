"""Read raw RAMSES outputs, check initialization and reduce to matched spectra."""
from pathlib import Path
import argparse
import json
import numpy as np
from .cases import case,targets,NAMES
from .interface import snapshot,sha,records
from ..measure import cold_fields,spectrum,stack_spectra,primitive_array,shell_summary


def mismatch(x,u,w,initial):
    """Check the initial gas cells and particle fields after the Fortran read."""
    pos,v,q,mesh,bg,a0,_=initial
    start=primitive_array(q)
    cold,mom=cold_fields(pos,v*a0/bg.params.H0,mesh.n,mesh.length)
    cold_r,mom_r=cold_fields(x,u,mesh.n,mesh.length)
    def err(s,t):
        return float(np.max(np.abs(s-t))/max(1.,float(np.max(abs(t)))))
    return dict(gas=err(w[0],start[0]),gas_u=err(w[1:4],start[1:4]),pressure=err(w[4],start[4]),
                cold=err(cold_r,cold),cold_momentum=err(mom_r,mom))


def reduce(folder,initial,out):
    folder=Path(folder)
    mesh,bg,a0,a1=initial[3:]
    files=sorted(folder.glob("output_?????"))
    if len(files)!=5:
        raise ValueError(f"Expected initial and four RAMSES outputs, found {len(files)}")
    requested=targets(a0,a1)
    series=[]
    steps=[]
    times=[]
    manifests={}
    diag=[]
    for i,f in enumerate(files):
        info,x,u,w=snapshot(f,mesh.length)
        a=info["aexp"]
        if ((i==0 and abs(a-a0)>1.e-7) or (i>0 and abs(a-requested[i-1])>1.e-10)
            or info["levelmin"]!=np.log2(mesh.n) or
            abs(info["omega_b"]-bg.Omega_b)>1.e-8 or
            abs(info["omega_m"]-bg.Omega_b-bg.Omega_cdm)>1.e-7 or
            abs(info["H0"]-bg.params.H0)>1.e-5):
            raise ArithmeticError(f"Unmatched scale factor or background in {folder}, {info}")
        for pattern in ("info_*txt","amr_*.out*","hydro_*.out*","part_*.out*"):
            path=next(f.glob(pattern))
            manifests[path.relative_to(folder).as_posix()]=sha(path)
        steps.append(int(info["nstep_coarse"]))
        diag.append(dict(a=a,mass=float(w[0].mean()),min_density=float(w[0].min()),
                         min_pressure=float(w[4].min()),pressure_mean=float(w[4].mean())))
        if i==0:
            initial_error=mismatch(x,u,w,initial)
        if i%2==0:
            times.append(a)
            series.append(spectrum(x,u,w,mesh.length))
        del x,u,w
    if steps[0]!=0 or np.any(np.diff(steps)<=0):
        raise ArithmeticError("Unexpected RAMSES step sequence")
    out=Path(out)
    out.parent.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(out.with_suffix(".npz"),a=times,**stack_spectra(series))
    log=(folder/"ramses.log").read_text(errors="replace")
    if "Run completed" not in log or "nan" in log.lower().split():
        raise ArithmeticError("Missing completion or nonfinite RAMSES output")
    payload=dict(times=times,steps=steps,n=mesh.n,initial=initial_error,diagnostics=diag,
                 inputs=json.loads((folder/"input.json").read_text()),outputs=manifests,
                 exe=(folder/"exe.sha256").read_text(),namelist=(folder/"params.nml").read_text(),
                 log_sha256=sha(folder/"ramses.log"))
    out.with_suffix(".json").write_text(json.dumps(payload,indent=2,allow_nan=False),encoding="utf8")
    out.with_suffix(".log").write_bytes((folder/"ramses.log").read_bytes())
    return payload


def compare_files(local,external):
    with np.load(local) as a,np.load(external) as b:
        x,y=dict(a),dict(b)
    if not np.allclose(x["a"],y["a"],rtol=1e-7,atol=0):
        raise ValueError("The two trajectories are at different times")
    cap=int(np.max(x["k"]))
    return dict(mid=shell_summary(x,y,cap,1),end=shell_summary(x,y,cap,-1))


def record_failure(folder,out,initial,reason):
    """Keep a rejected comparison auditable. Never turn a failed run into spectra."""
    folder=Path(folder)
    mesh,bg=initial[3:5]
    fb=bg.Omega_b/(bg.Omega_b+bg.Omega_cdm)
    rows=[]
    for f in sorted(folder.glob("output_?????")):
        path=next(f.glob("hydro_*.out*"))
        raw=list(records(path))
        p=np.stack([np.frombuffer(x,dtype="<f8") for x in raw[-36::5]])*mesh.length**2/fb
        rows.append(dict(snapshot=f.name,sha256=sha(path),min_pressure=float(p.min()),
                         nonpositive_cells=int(np.count_nonzero(p<=0))))
    if not any(r["nonpositive_cells"] for r in rows):
        raise ValueError("Failure not explained by nonpositive pressure")
    report=dict(status="rejected",reason=str(reason),rows=rows,log_sha256=sha(folder/"ramses.log"),
                exe=(folder/"exe.sha256").read_text(),namelist=(folder/"params.nml").read_text(),
                inputs=json.loads((folder/"input.json").read_text()))
    out.parent.mkdir(parents=True,exist_ok=True)
    out.with_suffix(".rejected.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf8")
    out.with_suffix(".log").write_bytes((folder/"ramses.log").read_bytes())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("scratch",type=Path)
    p.add_argument("--out",type=Path,default=Path("runs/ramses"))
    p.add_argument("--local",type=Path,default=Path("runs/bench"))
    p.add_argument("--tests",nargs="+",choices=NAMES,default=NAMES)
    p.add_argument("--grids",nargs="+",type=int,default=[16,32,64])
    p.add_argument("--slow",action="store_true")
    p.add_argument("--pressure-fix",action="store_true")
    args=p.parse_args()
    for n in args.grids:
        for name in args.tests:
            key=f"{name}_{n}"+("_slow" if args.slow else "")
            suffix="_fix" if args.pressure_fix else ""
            dest=args.out/(key+suffix)
            folder=args.scratch/(key+suffix)
            initial=case(name,n)
            try:
                result=reduce(folder,initial,dest)
            except ValueError as exc:
                if str(exc)!="Nonphysical gas snapshot" or name!="cool":
                    raise
                record_failure(folder,dest,initial,exc)
                print("REJECTED",folder,exc,flush=True)
                continue
            print("Read",key,max(result["initial"].values()),result["steps"],flush=True)
            local=(args.local/key).with_suffix(".npz")
            if local.exists():
                print(compare_files(local,dest.with_suffix(".npz"))["end"]["0_2"],flush=True)
