"""A continuum check independent of the production gravity and Euler solvers.

Use the coupled perturbation equations in eta=ln(a), not the production
integrator's supercomoving time. Each delta is the coefficient of cos(kx).
The second and fourth entries are derivatives with respect to eta. The
gas is adiabatic (gamma=5/3), hence its physical sound speed goes as 1/a.
"""
from pathlib import Path
import argparse
import json
import numpy as np
from scipy.integrate import solve_ivp

L=160.
A0,A1=.05,.10
H0=67.66
K=2*np.pi/L
SCENARIOS={
    "mixed":dict(om=1.,fb=.16,cs=4500.,seed=[1.,1.,.6,.8],steps=48),
    "baryon_only":dict(om=1.,fb=.16,cs=8000.,seed=[0.,0.,1.,0.],steps=64),
    "lambda":dict(om=.3125,fb=.15625,cs=3500.,seed=[1.,.95,.75,.85],steps=64)
}


def solution(a,om,fb,cs,seed,steps=None):
    """Independent continuum perturbations. No mesh, CIC or background class."""
    if not (0<om<=1 and 0<=fb<=1 and cs>=0):
        raise ValueError("Unphysical two-fluid parameters")
    def slopes(eta,y):
        ac=np.exp(eta)
        matter=om/ac**3
        e2=matter+1-om
        omega=matter/e2
        drag=2-1.5*omega
        cold,vc,gas,vg=y
        coupling=1.5*omega*((1-fb)*cold+fb*gas)
        pressure=(K*cs*A0/(ac**2*H0))**2/e2
        return vc,coupling-drag*vc,vg,coupling-drag*vg-pressure*gas
    run=solve_ivp(slopes,(np.log(A0),np.log(A1)),seed,method="DOP853",
                  t_eval=np.log(a),atol=2e-14,rtol=3e-13)
    if not run.success:
        raise ArithmeticError(run.message)
    return run.y.T


def initialize(n,amplitude,om,fb,cs,seed,steps=None):
    from .ramses.cases import matter_background
    from immortalis.gas import GAMMA,conserved
    from immortalis.particles import Mesh
    bg=matter_background(fb,om)
    if abs(bg.params.H0-H0)>1.e-12:
        raise ValueError("Update the continuum parameters for this background")
    dc,vc,db,vb=amplitude*np.asarray(seed)
    q=(np.indices((n,)*3)+.5)*(L/n)
    x=q.copy()
    x[0]-=dc*np.sin(K*q[0])/K
    vel=np.zeros_like(x)
    H=H0*np.sqrt(om/A0**3+1-om)
    vel[0]=-A0*H*vc*np.sin(K*q[0])/K
    angle=K*(q[0]-.5*L/n)
    d=1+db*np.cos(angle)
    u=np.zeros_like(x)
    u[0]=-A0**2*(H/H0)*vb*np.sin(angle)/K
    p=(cs*A0/H0)**2*d**GAMMA/GAMMA
    return x.reshape(3,-1)%L,vel.reshape(3,-1),conserved(d,u,p),Mesh(n,L),bg,A0,A1


def evaluate(name,n,amplitude=1e-4,options=None):
    from immortalis.gas import coupled
    spec=SCENARIOS[name]
    steps=spec["steps"]
    initial=initialize(n,amplitude,**spec)
    times=[]
    samples=[]
    flux_stats={}
    cfl_max=0.
    angle=2*np.pi*np.arange(n)/n
    for i,(a,x,u,g,cfl) in enumerate(coupled(*initial,steps,stats=flux_stats,**(options or {}))):
        cfl_max=max(cfl_max,float(cfl))
        if i%(steps//8):
            continue
        # Direct cold-particle projections avoid assignment smoothing.
        # Momentum is used for both derivatives via mass continuity.
        phase=K*x[0]
        e=np.sqrt(spec["om"]/a**3+1-spec["om"])
        factor=-K/(a*a*e)
        dc=2*np.mean(np.cos(phase))
        vc=2*factor*np.mean(u[0]*np.sin(phase))
        dg=2*np.mean((g[0].mean(axis=(1,2))-1)*np.cos(angle))
        vg=2*factor*np.mean(g[1].mean(axis=(1,2))*np.sin(angle))
        times.append(float(a))
        samples.append(np.array([dc,vc,dg,vg])/amplitude)
    exact=solution(times,**spec)
    num=np.asarray(samples)
    # Scale by the peak amplitude of each component over the interval,
    # including the induced CDM perturbation in the baryon-only case.
    peak=np.max(abs(exact),axis=0)
    if np.any(peak==0):
        raise ArithmeticError("Zero reference amplitude in linear comparison")
    error=np.max(abs(num-exact),axis=0)/peak
    return dict(n=n,amplitude=amplitude,inputs=spec,scale_factors=times,
                reference=exact.tolist(),measured=num.tolist(),worst=error.tolist(),
                max_cfl=cfl_max,flux_stats=flux_stats)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=Path("runs/linear"))
    p.add_argument("--grids",type=int,nargs="+",default=(16,32,64))
    p.add_argument("--tests",nargs="+",choices=tuple(SCENARIOS),default=tuple(SCENARIOS))
    p.add_argument("--amplitude",type=float,default=1e-4)
    args=p.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    for n in args.grids:
        for name in args.tests:
            row=evaluate(name,n,args.amplitude)
            (args.out/f"{name}_{n}.json").write_text(json.dumps(row,indent=2,allow_nan=False),encoding="utf8")
            print(name,n,row["worst"],flush=True)
