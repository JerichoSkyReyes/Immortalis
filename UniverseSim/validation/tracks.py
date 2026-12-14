"""Pair each initial cold particle once and follow its ID across both codes.

Positions are compared directly on the torus, without any CIC or Fourier
projection. No final nearest-neighbour rematching is allowed.
"""
import argparse
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from .cosmic import inputs,initial
from .qualification import write,read
from .ramses.interface import records,sha,snapshot
from .sensitivity import BASE
from immortalis.gas import primitive


def shift(delta,L):
    return (delta+.5*L)%L-.5*L


def pair_by_position(local,ref,L,tol):
    if local.shape!=ref.shape or local.shape[0]!=3 or not tol>0:
        raise ValueError("Expected two equal periodic particle sets")
    tree=cKDTree((local.T%L),boxsize=L)
    distance,index=tree.query(ref.T%L,distance_upper_bound=tol,workers=2)
    if not np.isfinite(distance).all() or np.unique(index).size!=index.size:
        raise ArithmeticError("Initial assignment is not a bijection within tolerance")
    return index,float(distance.max())


def ids(folder,number,manifest,n):
    filename=f"output_{number:05d}/part_{number:05d}.out00001"
    if sha(folder/filename)!=manifest[filename]:
        raise ValueError("Different particle file")
    rec=list(records(folder/filename))
    value=np.frombuffer(rec[15],dtype="<i4").astype(np.int64)
    if not np.array_equal(np.sort(value),np.arange(1,n**3+1)):
        raise ValueError("Missing or duplicated particle ID")
    return value-1


def statistics(diff):
    values=np.sqrt(np.sum(diff*diff,axis=0))
    return dict(rms=float(np.sqrt(np.mean(values**2))),
                median=float(np.median(values)),p95=float(np.quantile(values,.95)),
                max=float(values.max()))


def track(out,scratch,n,tab):
    key=f"volume_{n}"
    folder=scratch/key
    ref=read(out/"ramses"/(key+".json"))
    params=ref["settings"]
    if params!=BASE or ref["transfer_sha256"]!=sha(out/"transfers.npz"):
        raise ValueError("Mismatched replay initial data")
    metadata=read(out/"volume"/f"matched_{n}.json")
    endpoint=out/"arrays"/f"matched_{n}"/"endpoint.npz"
    if metadata["arrays"]["endpoint.npz"]!=sha(endpoint):
        raise ValueError("Changed endpoint data")
    pos,vel,q,mesh,bg,start,end=initial(tab,n,matched=True,**params)
    length=mesh.length
    h=bg.params.H0
    before=ids(folder,1,ref["outputs"],n)
    after=ids(folder,5,ref["outputs"],n)
    info,ref_x,ref_u,w=snapshot(folder/"output_00001",length)
    if abs(info["aexp"]-start)>1.e-8:
        raise ValueError("Unexpected initial epoch")
    order,max_dx=pair_by_position(pos,ref_x,length,1.e-5*length/n)
    max_dv=float(np.linalg.norm(vel[:,order]-ref_u*h/info["aexp"],axis=0).max())
    if max_dv>1.e-3:
        raise ArithmeticError("Initial velocity mismatch")
    pressure=primitive(q)[2]
    pressure_rel=float(np.max(abs(w[4]/pressure-1)))
    if pressure_rel>1.e-5:
        raise ArithmeticError("Initial pressure mismatch")
    # RAMSES output ordering can change, IDs may not.
    local_id=np.empty_like(before)
    local_id[before]=order
    lookup=local_id[after]
    del before,after,local_id,vel,q,mesh,w,ref_u,ref_x,pressure,order
    info,ref_x,ref_u,w=snapshot(folder/"output_00005",length)
    if abs(info["aexp"]-end)>1.e-12:
        raise ValueError("Unexpected endpoint epoch")
    del w
    with np.load(endpoint) as arr:
        if abs(float(arr["a"])-end)>1.e-12:
            raise ValueError("Unexpected local epoch")
        local_x=arr["x_Mpc"][:,lookup]
        local_u=arr["u_Mpc"][:,lookup]
    residual=shift(local_x-ref_x,length)
    position=statistics(residual)
    reference=statistics(shift(ref_x-pos[:,lookup],length))
    speed=statistics((local_u-ref_u)*(h/end))
    reference_speed=statistics(ref_u*(h/end))
    return dict(n=n,count=n**3,start_max_position_Mpc=max_dx,start_max_speed_kms=max_dv,
                start_max_relative_pressure=pressure_rel,
                final_position_Mpc=position,final_velocity_kms=speed,
                reference_displacement_Mpc=reference,reference_speed_kms=reference_speed,
                fractional_displacement=position["rms"]/reference["rms"],
                rms_position_cells=position["rms"]*n/length,
                fractional_speed=speed["rms"]/reference_speed["rms"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("scratch",type=Path)
    p.add_argument("--out",type=Path,default=Path("runs"))
    args=p.parse_args()
    tab=inputs(args.out)
    results={}
    for n in (32,64,128):
        m=track(args.out,args.scratch,n,tab)
        results[str(n)]=m
        print(n,m["start_max_position_Mpc"],m["fractional_displacement"],
              m["fractional_speed"],flush=True)
    write(args.out/"tracks.json",results)
