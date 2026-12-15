"""Matched phases, 160 Mpc, fixed initial band, 32/64/128 per axis."""
import argparse
import json
from pathlib import Path
import numpy as np
from immortalis.cosmology import Background
from immortalis.field import draw, linear_growth, wavenumbers
from immortalis.particles import Mesh, counts, evolve
from immortalis.lpt import lpt_fields
from .refine import refine_grid

L = 160.
START, END = .05, 1/3


def seed_fields(bg, seed, order):
    k = wavenumbers(32,L)
    _,power,growth = next(linear_growth(k,L,[19,9],component="delta_nonu"))
    delta = draw(power*(k<8*2*np.pi/L),L,seed)
    return lpt_fields(delta,growth,L,bg,START,order)


def start_particles(fields,n):
    p,v = fields
    if n not in (32,64,128):
        raise ValueError("Unsupported matched grid")
    while len(p[0])<n:
        p,v = (np.stack([refine_grid(c,L) for c in arr]) for arr in (p,v))
    q = (np.indices((n,)*3)+.5)*L/n
    return (q+p).reshape(3,-1)%L, v.reshape(3,-1)


def run(out, n, order, steps, seed=42, save=False):
    bg = Background()
    x0,v0 = start_particles(seed_fields(bg,seed,order),n)
    mesh = Mesh(n,L)
    name = f"lpt{order}_n{n}_s{steps}"
    info = dict(n=n,steps=steps,order=order,seed=seed,length=L,
                parameter_hash=bg.params.parameter_hash(), frames=[])
    mass = bulk = max_jump = 0.
    snapshots,velocities = [],[]
    prev = x0
    for i,(a,x,v) in enumerate(evolve(x0,v0,mesh,bg,START,END,steps)):
        dx = (x-prev+L/2)%L-L/2
        max_jump = max(max_jump,np.linalg.norm(dx,axis=0).max()*n/L)
        bulk = max(bulk,np.linalg.norm(a*np.mean(v,axis=1)-START*v0.mean(1)))
        prev = x
        if i in (0,steps) or save and i%(steps//24)==0:
            rho = counts(x,n,L)
            mass = max(mass,abs(rho.mean()-1))
            if save:
                snapshots.append(x)
                velocities.append(v)
            info["frames"].append(dict(step=i,a=float(a),z=float(1/a-1),
              rms=float(rho.std()),speed=float(np.sqrt(np.mean((v*v).sum(0)))),
              age=bg.age_Gyr(a)))
        if i%8==0:
            print(name,i,flush=True)
    info.update(max_jump_cells=float(max_jump),mass_error_saved=float(mass),bulk_av_drift=float(bulk))
    if not (mass<1e-12 and bulk<1e-9 and max_jump<.6):
        raise ArithmeticError(info)
    out.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(out/(name+".npz"), x=x, v=v)
    if save:
        np.savez_compressed(out/"history.npz",x=snapshots,v=velocities)
    (out/(name+".json")).write_text(json.dumps(info,indent=2,allow_nan=False),encoding="utf8")
    return x


def errors(x,y):
    def modes(pos):
        return np.fft.fftn(counts(pos,32,L)/pos.shape[1])
    p,q = modes(x),modes(y)
    k = wavenumbers(32,L)
    vals = []
    for lo,hi in ((0,2),(2,4),(4,8)):
        take = (k>lo*2*np.pi/L)&(k<=hi*2*np.pi/L)
        vals.append(float(np.linalg.norm((p-q)[take])/np.linalg.norm(q[take])))
    return vals


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n",type=int,choices=[32,64,128],required=True)
    p.add_argument("--order",type=int,choices=[1,2],default=2)
    p.add_argument("--steps",type=int,choices=[24,48,96],default=48)
    p.add_argument("--out",type=Path,default=Path("runs"))
    p.add_argument("--save",action="store_true",help="Store 25 frames for replay in this directory")
    args=p.parse_args()
    run(args.out,args.n,args.order,args.steps,save=args.save)
