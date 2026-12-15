"""Coupled large-scale pilot. This is a deliberately idealized experiment."""
import json
from pathlib import Path
import numpy as np
from immortalis.gas import coupled,deposit,primitive,GAMMA
from immortalis.cosmology import Background
from immortalis.parameters import get_parameters
from immortalis.particles import Mesh,counts
from immortalis.lpt import lpt_fields


def initial_state(n,cs=400.):
    # Hypothetical EdS universe. Use 16% gas, 84% cold matter, zero radiation.
    eds=get_parameters("einstein_de_sitter")
    bg=Background(eds.variant(omega_b=.16*eds.h**2,omega_cdm=.84*eds.h**2))
    L,a0,a1=160.,.05,.1
    mesh=Mesh(n,L)
    q=(np.indices((n,)*3)+.5)*L/n
    x,y,z=q*2*np.pi/L
    delta=.07*np.cos(x)+.05*np.cos(y)+.035*np.cos(z)
    psi,v=lpt_fields(delta,1.,L,bg,a0)
    pos=(q+psi).reshape(3,-1)%L
    v=v.reshape(3,-1)
    h=bg.params.H0
    state=deposit(pos,v*a0/h,mesh,cs*a0/h)
    return pos,v,state,mesh,bg,a0,a1


def experiment(n,steps,cs=400.):
    pos,v,state,mesh,bg,a0,a1=initial_state(n,cs)
    h=bg.params.H0
    L=mesh.length
    frames=[]
    diag=dict(mass_error=0.,bulk_av_drift_kms=0.,max_cfl=0.)
    for i,(a,p,u,g,cfl) in enumerate(coupled(pos,v,state,mesh,bg,a0,a1,steps)):
        d,flow,pressure=primitive(g)
        mom=h*(.84*u.mean(1)+.16*g[1:4].mean(axis=(1,2,3)))
        if not i:
            initial=mom
        diag["mass_error"]=max(diag["mass_error"],float(abs(d.mean()-1)))
        diag["bulk_av_drift_kms"]=max(diag["bulk_av_drift_kms"],float(np.linalg.norm(mom-initial)))
        diag["max_cfl"]=max(cfl,diag["max_cfl"])
        cold=counts(p,n,L)
        # Fourier amplitude of the fundamental cosine in each direction.
        def coeff(data):
            c=np.cos(2*np.pi*np.arange(n)/n)
            return [float(2*np.mean(c*np.moveaxis(data,axis,-1))) for axis in range(3)]
        frames.append(dict(a=float(a),z=float(1/a-1),age=bg.age_Gyr(a),gas=coeff(d),cold=coeff(cold),
            rms=float(d.std()),sound_kms=float(np.mean(np.sqrt(GAMMA*pressure/d))*h/a),
            min_density=float(d.min()),min_pressure=float(pressure.min()),
            gas_slice=d[:,:,0].tolist(),cold_slice=cold[:,:,0].tolist()))
    if diag["mass_error"]>1e-12 or diag["bulk_av_drift_kms"]>1e-9:
        raise ArithmeticError(diag)
    return dict(n=n,steps=steps,diagnostics=diag,frames=frames,
                background=bg.params.canonical_dict(),length=L,sound_input_kms=cs),g,p,u


def pilot(out):
    gates=json.loads((out/"convergence.json").read_text())
    if not gates["allow_smooth_gas"] or not all(gates["checks"].values()):
        raise ValueError("Gravity checks did not pass for the gas experiment")
    summary={}
    for n,steps in [(16,24),(32,24),(32,48),(64,24)]:
        run,q,x,u=experiment(n,steps)
        row=dict(run["diagnostics"],gas=run["frames"][-1]["gas"],cold=run["frames"][-1]["cold"])
        summary[f"{n}_{steps}"]=row
        print(n,steps,row,flush=True)
        if n==64:
            np.savez_compressed(out/"gas_end.npz",gas=q,dm_x_Mpc=x,dm_u_Mpc=u)
            (out/"gas.json").write_text(json.dumps(run,allow_nan=False),encoding="utf8")
    for key,reference in [("16_24","32_24"),("32_24","64_24"),("32_24","32_48")]:
        ref=np.array(summary[reference]["gas"])
        summary[key+"_vs_"+reference]=float(np.linalg.norm(summary[key]["gas"]-ref)/np.linalg.norm(ref))
    (out/"gas_checks.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf8")


if __name__=="__main__":
    pilot(Path("runs"))
