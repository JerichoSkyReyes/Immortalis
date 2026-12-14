"""Matched measurements for two-component simulations.

All perturbation errors use complex Fourier coefficients. The homogeneous
density and temperature do not enter the denominator. The cold velocity
observable is density times canonical velocity deposited by CIC.
"""
import numpy as np
from immortalis.gas import primitive
from immortalis.particles import _stencil,_counts

FIELDS=("gas","cold","gas_u","cold_momentum","pressure")


def cold_fields(x,u,n,length):
    if x.shape!=u.shape:
        raise ValueError("Mismatched particle arrays")
    weight=n**3/x.shape[1]
    stencil=list(_stencil(x,n,length))
    d=_counts(stencil,n)*weight
    mom=np.stack([_counts(((idx,w*c) for idx,w in stencil),n) for c in u])*weight
    return d,mom


def modes(n,cap=8):
    m=min(cap,(n-1)//2)
    coord=np.arange(-m,m+1)
    xyz=np.stack(np.meshgrid(coord,coord,coord,indexing="ij")).reshape(3,-1)
    sq=np.sum(xyz**2,axis=0)
    return xyz[:,(sq>0)&(sq<=m*m)]


def spectrum(x,u,w,length,cap=8):
    n=len(w[0])
    cold,mom=cold_fields(x,u,n,length)
    k=modes(n,cap)
    def project(a):
        return np.fft.fftn(a,axes=(-3,-2,-1))[(...,)+tuple(k)]/n**3
    out=dict(k=k)
    for name,data in zip(FIELDS,(w[0],cold,w[1:4],mom,w[4])):
        out[name]=project(data)
        out[name+"_mean"]=np.mean(data,axis=(-3,-2,-1))
        out[name+"_std"]=np.std(data,axis=(-3,-2,-1))
    return out


def primitive_array(g):
    d,u,p=primitive(g)
    return np.concatenate([d[None],u,p[None]])


def trajectory(frames,length,cap=8):
    return stack_spectra([spectrum(x,u,w,length,cap) for x,u,w in frames])


def stack_spectra(frames):
    if len(frames)==0 or any(not np.array_equal(f["k"],frames[0]["k"]) for f in frames):
        raise ValueError("Different or missing mode sets")
    return {key:(frames[0][key] if key=="k" else np.stack([f[key] for f in frames]))
            for key in frames[0]}


def relative(diff,reference):
    amp=float(np.linalg.norm(reference))
    if amp<1e-15:
        return None
    return float(np.linalg.norm(diff)/amp)


def compare(data,ref,lo=0,hi=2,idx=-1):
    k=data["k"]
    if not np.array_equal(k,ref["k"]):
        raise ValueError("Comparison requires common Fourier modes in the same order")
    r2=np.sum(k*k,axis=0)
    mask=(r2>lo**2)&(r2<=hi**2)
    if not np.any(mask):
        raise ValueError("Empty Fourier band")
    errors={}
    for name in FIELDS:
        a=data[name][idx][...,mask]
        b=ref[name][idx][...,mask]
        if a.shape!=b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
            raise ValueError("Invalid data for comparison")
        errors[name]=relative(a-b,b)
    return errors


def shell_summary(data,ref,cap=8,idx=-1):
    return {f"{lo}_{min(hi,cap)}":compare(data,ref,lo,min(hi,cap),idx)
            for lo,hi in [(0,2),(2,4),(4,8)] if cap>lo}


def time_diagnostics():
    return dict(mass=0.,bulk=0.,motion=0.,cfl=0.,min_density=1.,min_pressure=float("inf"))


def check_step(state,previous,diag,mesh,fb,h0,bulk0=None):
    a,x,u,g,cfl=state
    d,_,p=primitive(g)
    bulk=h0*((1-fb)*u.mean(1)+fb*g[1:4].mean(axis=(1,2,3)))
    if bulk0 is None:
        bulk0=bulk.copy()
    diag["mass"]=max(diag["mass"],float(abs(np.mean(d)-1.)))
    diag["bulk"]=max(diag["bulk"],float(np.linalg.norm(bulk-bulk0)))
    diag["cfl"]=max(diag["cfl"],float(cfl))
    diag["min_density"]=min(diag["min_density"],float(d.min()))
    diag["min_pressure"]=min(diag["min_pressure"],float(p.min()))
    if previous is not None:
        L=mesh.length
        dx=(x-previous+L/2)%L-L/2
        diag["motion"]=max(diag["motion"],float(np.linalg.norm(dx,axis=0).max()*mesh.n/L))
    return bulk0
