"""Planar two-component collapse across shell crossing.

This idealized Einstein-de Sitter problem has a common growing displacement
before collapse. We use a small positive gas pressure. The zero-pressure
plane solution is only a limiting check before crossing, never a reference
after crossing. RAMSES is run in 3D, with the same full periodic box.
"""
import argparse
from pathlib import Path
import numpy as np
from immortalis.gas import (GAMMA, conserved, primitive, coupled, drift, kick, StepLimit)
from immortalis.dual import drift_dual, entropy_density
from immortalis.particles import Mesh, counts
from .ramses.cases import matter_background, launch
from .ramses.reduce import reduce, record_failure
from .ramses.interface import sha, snapshot
from .qualification import read, write

L=20.
A0=.04
AC=.1
A1=.16
CS=5.
FB=.16
K=2*np.pi/L
SETTINGS=dict(length_Mpc=L, start=A0, crossing=AC, stop=A1, sound_kms=CS, baryon_fraction=FB)
CHANNELS=("gas","cold","gas_u","pressure")


def plane_map(q,a):
    f=q-L*.5
    return q-(a/AC)*np.sin(K*f)/K


def limiting_line(n,a):
    """Mass and mass-weighted velocity in cells, not point samples."""
    if not (0<a<AC and type(n) is int and n>=8 and n%2==0):
        raise ValueError("A pre-crossing positive scale factor and even grid are required")
    lam=a/AC
    dx=L/n
    edges=(np.arange(n+1)-.5)*dx
    left,right=edges-lam/K,edges+lam/K
    for _ in range(55):
        q=.5*(left+right)
        less=plane_map(q,a)<edges
        left=np.where(less,q,left)
        right=np.where(less,right,q)
    q=.5*(left+right)
    if np.max(abs(plane_map(q,a)-edges))>1.e-12:
        raise ArithmeticError("Inverse plane map failed")
    d=np.diff(q)/dx
    u=np.sqrt(a)*lam*np.diff(np.cos(K*(q-L/2)))/(K*K*np.diff(q))
    return d,u


def initial(n,*,full=True):
    bg=matter_background(FB)
    nodes=(np.arange(n)+.5)*L/n
    pos=plane_map(nodes,A0)
    u=np.sqrt(A0)*(pos-nodes)
    d,v=limiting_line(n,A0)
    p=(CS*A0/bg.params.H0)**2*d**GAMMA/GAMMA
    shape=(n,n,n) if full else (n,1,1)
    vel=np.zeros((3,)+shape)
    vel[0]=v[:,None,None]
    gas=conserved(np.broadcast_to(d[:,None,None],shape),vel,np.broadcast_to(p[:,None,None],shape))
    if not full:
        return pos,u,gas,bg
    xyz=(np.indices(shape,dtype=float)+.5)*(L/n)
    xyz[0]=pos[:,None,None]
    speed=np.zeros_like(xyz)
    speed[0]=(bg.params.H0/A0)*u[:,None,None]
    return xyz.reshape(3,-1),speed.reshape(3,-1),gas,Mesh(n,L),bg,A0,A1


CONFIGS={"pancake":.01,"pc_b001":.001,"pc_b100":.1,"pc_energy":None}


def external(exe,scratch,out,n,*,slow=False,reduce_only=False,variant="pancake"):
    beta=CONFIGS[variant]
    key=f"{variant}_{n}"+("_slow" if slow else "")
    folder=scratch/key
    settings=initial(n)
    rate=.12 if slow else .24
    if not reduce_only:
        launch(exe,scratch,key,settings,rate,pressure_fix=beta is not None,beta=beta or .01)
    dest=out/"ramses"/key
    try:
        info=reduce(folder,settings,dest)
    except ValueError as e:
        if str(e)!="Nonphysical gas snapshot" or variant=="pancake":
            raise
        record_failure(folder,dest,settings,e)
        print("Rejected",key,str(e),flush=True)
        return
    info["spectra_sha256"]=sha(dest.with_suffix(".npz"))
    info.update(settings=SETTINGS,courant_factor=rate)
    profiles=[]
    offsets=[]
    for index in (1,3,5):
        _,x,u,w=snapshot(folder/f"output_{index:05d}",L)
        fields=np.stack([w[0],counts(x,n,L),w[1],w[4]])
        line=fields.mean(axis=(2,3))
        offsets.append([float(t) for t in np.max(abs(fields-line[:,:,None,None]),axis=(1,2,3))])
        profiles.append(line)
    outdata=dest.with_suffix(".profiles.npz")
    np.savez_compressed(outdata,profiles=profiles)
    info["profile_sha256"]=sha(outdata)
    info["max_transverse_change"]=offsets
    write(dest.with_suffix(".json"),info)
    print(key,info["steps"],info["initial"],info["diagnostics"][-1],flush=True)


def assignment(x):
    n=len(x)
    u=(x%L)*(n/L)
    i=np.floor(u).astype(int)
    f=u-i
    left=i%n
    right=(i+1)%n
    d=np.bincount(left,1-f,minlength=n)+np.bincount(right,f,minlength=n)
    return d,left,right,f


def line_force(x,gas):
    """One-dimensional spectral Poisson and CIC, valid only for plane symmetry."""
    d,left,right,f=assignment(x)
    delta=(1-FB)*d+FB*gas[0,:,0,0]-1.
    spectrum=np.fft.rfft(delta)
    spectrum[0]=spectrum[-1]=0
    spectrum[1:-1]*=1j/(K*np.arange(1,len(spectrum)-1))
    grid=np.zeros((3,len(d),1,1))
    force=grid[0,:,0,0]=np.fft.irfft(spectrum,n=len(d))
    return (1-f)*force[left]+f*force[right],grid


def line_state(x,q):
    d,u,p=primitive(q)
    return np.stack([d[:,0,0],assignment(x)[0],u[0,:,0,0],p[:,0,0]])


def line(n,*,closure="energy",steps=None,eta=.001):
    """Independent dimension reduction with closed EdS time integrals.

    Shares the actual gas Riemann flux with the production solver. This
    reduction accelerates refinement. It is checked against the full 3D
    solver and does not count as an independent engine.
    """
    if closure not in ("energy","dual","incoming"):
        raise ValueError("Unknown energy closure")
    if steps is None:
        steps=n*2
    if steps<2 or steps%2:
        raise ValueError("Even step count required")
    x,u,q,_=initial(n,full=False)
    s=entropy_density(q)
    force,grid=line_force(x,q)
    dx=L/n
    frames=[line_state(x,q)]
    stats={}
    scale=np.geomspace(A0,A1,steps+1)
    max_cfl=max_drift=max_mass=max_bulk=0.
    for j,(a,b) in enumerate(zip(scale,scale[1:]),1):
        mid=np.sqrt(a*b)
        left=3*(np.sqrt(mid)-np.sqrt(a))
        dt=2*(1/np.sqrt(a)-1/np.sqrt(b))
        v=u+left*force
        q=kick(q,left*grid)
        if closure in ("dual","incoming"):
            q,s,cfl=drift_dual(q,s,dx,dt,eta=eta,stats=stats,expansion_speed=dx*np.sqrt(mid),
                               incoming=(closure=="incoming"))
        else:
            q,cfl=drift(q,dx,dt,stats=stats)
        max_drift=max(max_drift,float(abs(v).max()*dt/dx))
        if max_drift>=.5:
            raise StepLimit("Particle displacement reaches half a cell")
        max_cfl=max(max_cfl,cfl)
        x=(x+dt*v)%L
        force,grid=line_force(x,q)
        right=3*(np.sqrt(b)-np.sqrt(mid))
        u=v+right*force
        q=kick(q,right*grid)
        max_mass=max(max_mass,abs(float(q[0].mean())-1))
        max_bulk=max(max_bulk,abs(float((1-FB)*u.mean()+FB*q[1].mean())))
        if j in (steps//2,steps):
            frames.append(line_state(x,q))
    return np.stack(frames),dict(n=n,steps=steps,closure=closure,cfl=max_cfl,motion=max_drift,
                                 mass=max_mass,bulk=max_bulk,stats=stats)


def full3d(n,closure,backend=None):
    frames=[]
    stats={}
    for i,(a,x,u,q,cfl) in enumerate(coupled(*initial(n),2*n,closure=closure,backend=backend,stats=stats)):
        if i not in (0,n,2*n):
            continue
        d,v,p=primitive(q)
        cube=np.stack([d,counts(x,n,L),v[0],p])
        frames.append(cube.mean(axis=(2,3)))
    return np.stack(frames)


def run_external():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("exe",type=Path)
    cli.add_argument("scratch",type=Path)
    cli.add_argument("--out",type=Path,default=Path("runs"))
    cli.add_argument("--grids",type=int,nargs="+",default=[32,64,128])
    cli.add_argument("--slow",action="store_true")
    cli.add_argument("--reduce-only",action="store_true")
    cli.add_argument("--variants",nargs="+",choices=list(CONFIGS),default=["pancake"])
    args=cli.parse_args()
    for n in args.grids:
        for variant in args.variants:
            external(args.exe,args.scratch,args.out,n,slow=args.slow,
                     reduce_only=args.reduce_only,variant=variant)


if __name__=="__main__":
    run_external()
