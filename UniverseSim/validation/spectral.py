"""Independent nonlinear plane-wave benchmark before shell crossing.

Reference evolution is Eulerian and uses spatial Fourier derivatives and
adaptive integration in log(a). There are no particles, assignment, gas
fluxes, gravity kicks, production cosmology functions or shared stepping
rules in reference(). The cold fluid represents single-stream flow only.
"""
from pathlib import Path
import argparse
import numpy as np
from scipy.integrate import solve_ivp
from .qualification import write

L,A0,A1,FB,H0,CS=160.,.05,.10,.16,67.66,2800.
DC,DB,VC,VB=.11,.085,.11,.08
K=2*np.pi/L
LABELS=("cold","gas","pressure","cold_flux","gas_flux")


def reference(n=192):
    x=np.arange(n)*L/n
    freq=2*np.pi*np.fft.fftfreq(n,d=L/n)
    # Project each operation onto the retained two-thirds band.
    band=abs(freq)<(n/3)*K
    wave=1j*freq*band
    inv=np.zeros(n,dtype=complex)
    inv[1:]=1j*band[1:]/freq[1:]
    def grad(x):
        return np.fft.ifft(wave*np.fft.fft(x)).real
    def project(x):
        return np.fft.ifft(band*np.fft.fft(x)).real
    def rhs(eta,y):
        a=np.exp(eta)
        dc,db,wc,wb=y.reshape(4,n)
        if min(dc.min(),db.min())<=0:
            raise ValueError("Density left smooth regime")
        grav=1.5*np.fft.ifft(inv*np.fft.fft((1-FB)*dc+FB*db-1)).real
        # w = dx/d ln(a). EdS has H/H0 = a^(-3/2).
        factor=(CS*A0/H0)**2/a
        # grad enthalpy for gamma=5/3, uniform initial entropy
        pressure=1.5*factor*grad(db**(2./3))
        return np.stack((-grad(dc*wc),-grad(db*wb),
                         grav-.5*wc-.5*grad(wc**2),
                         grav-.5*wb-.5*grad(wb**2)-pressure)).ravel()
    y0=np.stack([1+DC*np.cos(K*x),1+DB*np.cos(K*x),
                 -VC*np.sin(K*x)/K,-VB*np.sin(K*x)/K])
    result=solve_ivp(rhs,(np.log(A0),np.log(A1)),y0.ravel(),method="DOP853",
                     rtol=2.e-12,atol=1.e-13,t_eval=np.log(np.geomspace(A0,A1,9)))
    if not result.success:
        raise ArithmeticError(result.message)
    d1,d2,v1,v2=result.y.reshape(4,n,-1)
    raw=np.stack([d1,d2,d2**(5./3),d1*v1,d2*v2])
    amplitudes=np.fft.fft(raw,axis=1)[:,1:4,:]*(2/n)
    high=np.abs(np.fft.fft(raw,axis=1)[:,n//4:n//3,:])*(2/n)
    return amplitudes.transpose(2,0,1),dict(min_density=float(min(d1.min(),d2.min())),
                    max_density=float(max(d1.max(),d2.max())),tail=float(high.max()),nfev=result.nfev)


def initialize(n):
    from immortalis.gas import conserved,GAMMA
    from immortalis.particles import Mesh
    from .ramses.cases import matter_background
    q=(np.indices((n,)*3)+.5)*L/n
    x=q.copy()
    # Invert the exact mass coordinate, q=x+DC sin(kx)/k.
    for _ in range(8):
        x[0]-=(x[0]+DC*np.sin(K*x[0])/K-q[0])/(1+DC*np.cos(K*x[0]))
    v=np.zeros_like(x)
    v[0]=-VC*H0/np.sqrt(A0)*np.sin(K*x[0])/K
    phase=K*(q[0]-.5*L/n)
    d=1+DB*np.cos(phase)
    u=np.zeros_like(v)
    u[0]=-VB*np.sqrt(A0)*np.sin(phase)/K
    g=conserved(d,u,(CS*A0/H0)**2*d**GAMMA/GAMMA)
    return x.reshape(3,-1),v.reshape(3,-1),g,Mesh(n,L),matter_background(FB),A0,A1


def measure(n,backend=None,steps=48):
    from immortalis.gas import coupled,primitive
    frames=[]
    stats={}
    peak=0.
    for i,(a,x,u,g,cfl) in enumerate(coupled(*initialize(n),steps,backend=backend,stats=stats)):
        peak=max(cfl,peak)
        if i%(steps//8):
            continue
        d,_,p=primitive(g)
        field=np.stack([d,p*(5/3)/(CS*A0/H0)**2,g[1]/np.sqrt(a)]).mean(axis=(2,3))
        gas=np.fft.fft(field,axis=1)[:,1:4]*2/n
        phase=np.exp(-1j*K*x[0])
        cold=np.array([2*np.mean(phase**m) for m in (1,2,3)])
        flux=np.array([2*np.mean(phase**m*u[0]/np.sqrt(a)) for m in (1,2,3)])
        frames.append(np.stack((cold,gas[0],gas[1],flux,gas[2])))
    return np.asarray(frames),dict(peak_cfl=peak,flux=stats,steps=steps)


def summarize(data,exact):
    diff=abs(data-exact)
    ratio=diff.max(axis=0)/np.max(abs(exact),axis=0)
    return {name:row.tolist() for name,row in zip(LABELS,ratio)}


def run(out,backend=None):
    fine,info=reference(192)
    coarse,prior=reference(96)
    resolution=float(abs(fine-coarse).max())
    if resolution>1.e-9 or info["tail"]>1.e-8:
        raise ArithmeticError("Under-resolved reference")
    result=dict(reference=info,coarse=prior,reference_change=resolution,grids={})
    data=dict(fine=fine,coarse=coarse,a=np.geomspace(A0,A1,9))
    for n in (16,32,64):
        values,diagnostic=measure(n,backend)
        result["grids"][str(n)]=dict(diagnostic,errors=summarize(values,fine))
        data[f"grid_{n}"]=values
        print(n,result["grids"][str(n)]["errors"],flush=True)
    write(out/"spectral.json",result)
    np.savez_compressed(out/"spectral.npz",**data)
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=Path("runs"))
    p.add_argument("--native",type=Path)
    args=p.parse_args()
    backend=None
    if args.native:
        from immortalis.native import Kernels
        backend=Kernels(args.native,threads=2)
    run(args.out,backend)
