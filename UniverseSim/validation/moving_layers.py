"""An independent 1D Lagrangian reference for an idealized collapse.

Only NumPy and the standard library. No imported production gravity, FFT,
gas flux, jump detector, integrator or IC generator. The half-period uses
reflection symmetry at the caustic centre and the opposite symmetry plane.
Gas lives in contiguous equal-mass layers and cold sheets pass through one
another. The solver is a numerical cross-check, not an exact solution.
"""
import numpy as np
from dataclasses import dataclass
from typing import NamedTuple

GAMMA=5./3.


@dataclass(frozen=True)
class Plane:
    length: float = 20.
    collapse: float = .1
    fraction: float = .16
    a0: float = .04
    H0: float = 67.66
    cs: float = 5.

    def __post_init__(self):
        if not (all(np.isfinite(z) and z>0 for z in vars(self).values())
                and self.a0<self.collapse and self.fraction<1):
            raise ValueError("Invalid plane")

    def map(self,q):
        k=2.*np.pi/self.length
        disp=-(self.a0/self.collapse)*np.sin(k*q)/k
        return q+disp,np.sqrt(self.a0)*disp

    def entropy(self):
        return (self.a0*self.cs/self.H0)**2/GAMMA


class State(NamedTuple):
    x: np.ndarray        # gas boundaries, monotonically increasing
    v: np.ndarray        # gas velocities at boundaries
    e: np.ndarray        # specific gas internal energy, one value per layer
    y: np.ndarray        # cold sheet positions
    w: np.ndarray        # cold sheet velocities


def initial(p,n,copies=4):
    if not (type(n) is int and n>=8 and n%2==0 and type(copies) is int and copies>0):
        raise ValueError("Use an even number of full-domain layers and integer cold sampling")
    q=np.linspace(0.,p.length/2,n//2+1)
    x,v=p.map(q)
    x[0],x[-1]=0.,p.length/2
    v[0]=v[-1]=0.
    rho=(p.length/n)/np.diff(x)
    e=p.entropy()*rho**(GAMMA-1)/(GAMMA-1)
    y,w=p.map((np.arange(copies*n//2)+.5)*p.length/(n*copies))
    return State(x,v,e,y,w)


def gravity(p,x,y):
    """Integrate the slab Poisson equation from the reflecting centre.

    The spatial field is x - mass(<x) in units of the mean density.
    A self sheet sees half its own mass. At a tie use half the tied group.
    """
    q=np.linspace(0.,p.length/2,len(x))
    step=p.length/(2*len(y))
    order=np.argsort(y)
    ys=y[order]
    if (ys[0]<0 or ys[-1]>x[-1] or np.min(np.diff(x))<=0 or x[0]!=0
        or x[-1]!=p.length/2 or not np.isfinite(ys).all()):
        raise ValueError("Invalid layer ordering")
    left=np.searchsorted(ys,x,side="left")
    right=np.searchsorted(ys,x,side="right")
    gas=x-p.fraction*q-(1.-p.fraction)*(.5*step)*(left+right)
    gas[0]=gas[-1]=0.
    rank=np.arange(len(ys))+.5
    if np.any(ys[:-1]==ys[1:]):
        rank=.5*(np.searchsorted(ys,ys,side="left")+np.searchsorted(ys,ys,side="right"))
    dm=np.empty_like(y)
    dm[order]=ys-p.fraction*np.interp(ys,x,q)-(1.-p.fraction)*step*rank
    return gas,dm


def gas_energy(v,e):
    # Nodes have equal dual masses except for the two half-mass wall nodes.
    return float(np.mean(e+.25*(v[:-1]**2+v[1:]**2)))


def stress(width,jump,e,m,viscosity,limited):
    """Gas pressure plus a compression-only linear and quadratic viscosity.

    For the limited version subtract a common three-zone compression rate
    before constructing viscosity. A locally affine compression does not
    generate this viscosity. The unlimited result is a sensitivity check.
    """
    rho=m/width
    pressure=(GAMMA-1)*rho*e
    speed=np.sqrt(GAMMA*(GAMMA-1)*e)
    rate=np.maximum(0.,-jump/width)
    if limited:
        neighbors=np.empty_like(rate)
        neighbors[1:-1]=np.minimum(rate[:-2],rate[2:])
        neighbors[0],neighbors[-1]=rate[1],rate[-2]
        rate=np.maximum(rate-neighbors,0.)
    s=rate*width
    visc=viscosity*rho*s*(.5*speed+2.*s)
    return pressure+visc


def pressure_kick(v,force,dt_mass):
    out=v.copy()
    out[1:-1]-=dt_mass*np.diff(force)
    return out


def gas_step(x,v,e,m,dt,viscosity=1.,limited=True):
    """Compatible pressure work. With fixed walls total gas energy is conserved.

    The same predicted midpoint stress accelerates nodes and does internal
    work with the actual time-centred node velocities. No gas floor.
    """
    width=np.diff(x)
    jump=np.diff(v)
    p0=stress(width,jump,e,m,viscosity,limited)
    t=.5*dt
    vh=pressure_kick(v,p0,t/m)
    wh=width+t*jump
    eh=e-t*jump*p0/m
    if min(wh.min(),eh.min())<=0:
        raise ArithmeticError("Invalid midpoint")
    pm=stress(wh,np.diff(vh),eh,m,viscosity,limited)
    end=pressure_kick(v,pm,dt/m)
    move=.5*dt*(v+end)
    xx=x+move
    ee=e-pm*np.diff(move)/m
    if (np.min(np.diff(xx))<=0 or ee.min()<=0 or
        not (np.isfinite(ee).all() and np.isfinite(xx).all())):
        raise ArithmeticError("Invalid final moving layer")
    return xx,end,ee


def limit(x,v,e,courant):
    c=np.sqrt(GAMMA*(GAMMA-1)*e)
    return courant*float(np.min(np.diff(x)/(c+3.*abs(np.diff(v)))))


def advance(p,n,*,copies=4,courant=.18,viscosity=1.,limited=True,
            stops=(.08,.16),cap=500000):
    """Run with tau=-2/sqrt(a) in EdS, stopping exactly at each requested time."""
    if (not 0<courant<=.25 or not 0<viscosity<=2 or len(stops)==0
        or any(not a<b<=1 for a,b in zip((p.a0,*stops),stops))):
        raise ValueError("Invalid integration request")
    state=initial(p,n,copies)
    t=-2/np.sqrt(p.a0)
    m=p.length/n
    f,g=gravity(p,state.x,state.y)
    frames=[state]
    steps=0
    diagnostics=[]
    total_drift=0.
    elapsed=0.
    flip=0
    for scale in stops:
        stop=-2/np.sqrt(scale)
        while t<stop:
            if steps>=cap:
                raise RuntimeError("Step bound exceeded")
            x,v,e,y,w=state
            # A separate cap resolves initial gravitational infall and sheet
            # crossings even where the fluid has a very low sound speed.
            dt=min(stop-t, limit(x,v,e,courant), -.01*t,
                   2*courant*m/max(float(abs(w).max()),1.e-12))
            half=t+.5*dt
            end=min(t+dt,stop)
            if end<=t:
                raise ArithmeticError("Step underflow")
            k=3.*dt/(t*half)
            v0,w0=v+k*f,w+k*g
            xx,vv,ee=gas_step(x,v0,e,m,dt,viscosity,limited)
            total_drift+=abs(gas_energy(vv,ee)-gas_energy(v0,e))
            elapsed+=dt
            yy=y+dt*w0
            crossed=yy<0
            flip+=int(crossed.sum())
            yy=np.where(crossed,-yy,yy)
            ww=np.where(crossed,-w0,w0)
            if yy.max()>p.length/2:
                raise ArithmeticError("Sheet crossed the outer wall")
            f,g=gravity(p,xx,yy)
            k=3.*dt/(half*end)
            state=State(xx,vv+k*f,ee,yy,ww+k*g)
            t=end
            steps+=1
        frames.append(state)
        width=np.diff(state.x)
        d=m/width
        pressure=(GAMMA-1)*d*state.e
        entropy=pressure/d**GAMMA/p.entropy()
        diagnostics.append(dict(a=scale,steps=steps,sheet_reflections=flip,
                        sum_abs_hydro_energy_drift=total_drift,elapsed_tau=elapsed,
                        min_relative_entropy=float(entropy.min()),max_relative_entropy=float(entropy.max()),
                        mean_pressure=float(np.sum(pressure*width)/(p.length/2)),
                        pressure_at_start_entropy=float(np.sum(p.entropy()*d**GAMMA*width)/(p.length/2)),
                        max_density=float(d.max()),min_width=float(width.min())))
    info=dict(plane=vars(p),layers=n,copies=copies,courant=courant,
              viscosity=viscosity,limited=limited,frames=diagnostics)
    return frames,info
