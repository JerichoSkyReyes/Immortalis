"""Build an offline explorer from archived 3D densities and solver measurements."""
from pathlib import Path
import argparse
import base64
import json
import hashlib
import numpy as np
from .qualification import read,write
from .volume_check import GRIDS,assessment
from .ramses.interface import sha
from .measure import modes


def encode(a):
    return base64.b64encode(np.ascontiguousarray(a)).decode("ascii")


def pack(d):
    """16 disjoint depth bins plus the actual 3D low-frequency coefficients.

    Pack in Z,Y,X order with X running fastest. Brightness views are
    averages over slabs, never a maximum projection or generated texture.
    """
    n=len(d)
    if d.shape!=(n,)*3 or n%16 or d.min()<0 or not np.isfinite(d).all():
        raise ValueError("Invalid projection input")
    slab=d.reshape(n,n,16,n//16).mean(-1,dtype=float).transpose(2,1,0)
    factor=float(np.log1p(slab.max())/65535)
    code=np.rint(np.log1p(slab)/factor).astype("<u2")
    back=np.expm1(code*factor)
    eps=float(np.max(abs(back-slab)/(1+slab)))
    if eps>5.e-5:
        raise ValueError("Display quantization too large")
    k=modes(n,8)
    F=np.fft.fftn(d.astype(float))/n**3
    vals=F[tuple(k)].astype("<c8")
    if abs(np.mean(d,dtype=float)-1)>1.e-7:
        raise ValueError("Expected unit mean")
    return dict(f=factor,slabs=encode(code),coeff=encode(vals),epsilon=eps)


def load_frame(out,key,row,i):
    name=f"frame_{i:02d}.npz"
    file=out/"arrays"/key/name
    if sha(file)!=row["arrays"][name]:
        raise ValueError("Corrupt frame")
    with np.load(file) as npz:
        if abs(float(npz["a"])-row["frames"][i]["a"])>1.e-14:
            raise ValueError("Wrong epoch")
        return [pack(npz[field]) for field in ("gas","cold")]


def payload(out,grids=GRIDS):
    n=grids[-1]
    key=f"full_{n}"
    run=read(out/"volume"/(key+".json"))
    result=read(out/"volume_check.json") if tuple(grids)==GRIDS else assessment(out,grids)
    bench=read(out/"qualification.json")
    replay=[load_frame(out,key,run,i) for i in range(25)]
    external={}
    for g in grids:
        label=f"matched_{g}"
        info=read(out/"volume"/(label+".json"))
        local=load_frame(out,label,info,24)
        with np.load(out/"external"/f"volume_{g}.npz") as raw:
            reference=[pack(raw[name]) for name in ("gas","cold")]
        external[str(g)]=dict(local=local,reference=reference,
                              errors=result["comparisons"][str(g)]["end"],
                              steps=result["diagnostics"][str(g)]["external_steps"])
    data=dict(n=n,length=run["settings"]["length"],grids=grids,times=run["frames"],
              diag=run["diagnostics"],transfers=read(out/"transfer_check.json")["by_z"]["19"],
              modes=modes(n,8).T.tolist(),replay=replay,external=external,
              scope=result.get("bands",{}),resolution=result["resolution"],
              steps=result["steps"],pilot=bench["comparisons"]["pilot_64"]["errors"]["end"]["0_2"],
              forcing=bench["comparisons"]["forcing_64"]["errors"]["end"]["0_2"],
              nsmooth=sum(bench["checks"].values()))
    return data


def build(out,grids=GRIDS,filename="Immortalis.html"):
    d=payload(out,grids)
    s=json.dumps(d,separators=(",",":"),allow_nan=False)
    template=Path(__file__).with_name("lab.html.in").read_text(encoding="utf8")
    if template.count("__MEASUREMENTS__")!=1 or "</" in s:
        raise ValueError("Unexpected template or data")
    (out/filename).write_text(template.replace("__MEASUREMENTS__",s),encoding="utf8",newline="\n")
    allmaps=[m for frame in d["replay"] for m in frame]
    for case in d["external"].values():
        allmaps+=case["local"]+case["reference"]
    stats=dict(sha256=sha(out/filename),map_count=len(allmaps),payload_bytes=len(s),
               max_log_error=max(m["epsilon"] for m in allmaps),
               data_sha256=hashlib.sha256(s.encode()).hexdigest())
    write((out/filename).with_suffix(".json"),stats)
    print(stats)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=Path("runs"))
    p.add_argument("--preview",action="store_true",help="Preview actual 32/64 data only")
    args=p.parse_args()
    if args.preview:
        build(args.out,(32,64),"Preview.html")
    else:
        build(args.out)
