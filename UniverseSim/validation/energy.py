"""Cosmic energy accounting for adiabatic periodic volumes.

Let K be the sum of mass-weighted cold kinetic energy and gas kinetic
plus internal energy in the code's supercomoving variables. W=<delta phi>/2,
with Laplacian(phi)=3/2 Omega_cb a delta. At gamma=5/3 with smooth external
components in the Hubble factor, d(K+W)/d ln a = W in the continuum.
We measure the residual of this relation. The mesh, CIC and operator
splitting do not conserve this diagnostic identically.
"""
from pathlib import Path
import argparse
import numpy as np
from scipy import fft
from scipy.integrate import simpson
from .qualification import read,write
from .cosmic import initial
from .ramses.interface import sha
from immortalis.field import wavenumbers


def potential(delta,a,omega,k2):
    if delta.shape!=k2.shape or np.min(k2)<0 or not np.isfinite(delta).all():
        raise ValueError("Invalid density or kernel")
    power=abs(fft.fftn(delta)/delta.size)**2
    terms=np.divide(power,k2,where=k2>0,out=np.zeros_like(power))
    return float(-.75*omega*a*terms.sum())


def kinetic(u,g,fb):
    return float((1-fb)*.5*np.mean(np.sum(u*u,axis=0))+fb*np.mean(g[4]))


def budget(a,w,k0,k1):
    a,w=np.asarray(a),np.asarray(w)
    if a.shape!=w.shape or a.ndim!=1 or len(a)<5 or (len(a)-1)%4 or not np.all(np.diff(a)>0):
        raise ValueError("Expected increasing nested Simpson nodes")
    fine=simpson(w,x=np.log(a))
    coarse=simpson(w[::2],x=np.log(a[::2]))
    scale=max(abs(w[-1]),abs(w[0]),abs(k1),abs(k0))
    if scale<=0:
        raise ValueError("Zero energy scale")
    residual=(k1-k0)+(w[-1]-w[0])-fine
    return dict(nonpotential_start=k0,nonpotential_end=k1,potential_start=float(w[0]),
                potential_end=float(w[-1]),integral=float(fine),residual=float(residual),
                norm=float(scale),normalized_residual=float(residual/scale),
                quadrature_change=float(abs(coarse-fine)/scale))


def inspect(out,key,tab):
    row=read(out/"volume"/(key+".json"))
    folder=out/"arrays"/key
    n=row["n"]
    _,v,g,mesh,bg,start,stop=initial(tab,n,matched=row["matched"],**row["settings"])
    om=bg.Omega_b+bg.Omega_cdm
    fb=bg.Omega_b/om
    k0=kinetic(v*start/bg.params.H0,g,fb)
    del v,g,mesh,_
    k2=wavenumbers(n,row["settings"]["length"])**2
    a,w=[],[]
    for i in range(25):
        name=f"frame_{i:02d}.npz"
        if sha(folder/name)!=row["arrays"][name]:
            raise ValueError("Frame checksum mismatch")
        with np.load(folder/name) as f:
            a.append(float(f["a"]))
            d=(1-fb)*f["cold"].astype(float)+fb*f["gas"].astype(float)-1.
            w.append(potential(d,a[-1],om,k2))
    if a[0]!=start or a[-1]!=stop:
        raise ValueError("Energy endpoint mismatch")
    if sha(folder/"endpoint.npz")!=row["arrays"]["endpoint.npz"]:
        raise ValueError("Endpoint checksum mismatch")
    with np.load(folder/"endpoint.npz") as data:
        k1=kinetic(data["u_Mpc"],data["gas"],fb)
    return dict(budget(a,w,k0,k1),scale_factors=a,potential=w)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=Path("runs"))
    args=p.parse_args()
    with np.load(args.out/"transfers.npz") as data:
        tab=dict(data)
    result={}
    for n in (32,64,128):
        for tag in ("full","matched"):
            key=f"{tag}_{n}"
            row=result[key]=inspect(args.out,key,tab)
            print(key,row["normalized_residual"],row["quadrature_change"],flush=True)
    write(args.out/"energy.json",result)
