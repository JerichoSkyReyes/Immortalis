"""Scalar one-fluid Lagrangian growth in a flat matter + Lambda background.

The sign convention is positive: D2 / D1**2 tends to 3/7 in the matter era.
This is for pressureless, scale-independent, growing modes. It does not
propagate radiation perturbations or provide two-fluid second-order kernels.
"""
import math
from dataclasses import dataclass
from functools import lru_cache


@dataclass(frozen=True)
class Growth:
    linear: float
    log_rate: float
    coefficient: float
    coefficient_derivative: float   # d(D2/D1**2)/d ln a, not a logarithmic slope

    @property
    def second(self):
        return self.coefficient*self.linear**2

    @property
    def second_log_rate(self):
        return 2*self.log_rate+self.coefficient_derivative/self.coefficient


@lru_cache(maxsize=128)
def flat_growth(omega_m, a, *, panels=192):
    """Return D1, d ln D1/d ln a, R=D2/D1² and dR/d ln a.

    Integrate f = D1'/D1 and R directly. The remaining variable is ln(D1/a).
    With B=3 Omega_m(a)/2, A=2-B, the linear operator L[y]=y''+A y'-B y
    obeys L[D1]=0 and L[D2]=B D1². A prime means d/d ln a. Dividing by
    D1² gives R''+(4 f+A)R'+(2 f²+B)R=B. Matter-era boundary data at
    a=1e-5, RK4, panels per e-fold. No fitted coefficient or table.
    """
    if (not (math.isfinite(omega_m) and .01<=omega_m<=1 and
             math.isfinite(a) and 1.e-5<=a<=1)
        or type(panels) is not int or not 8<=panels<=4096):
        raise ValueError("Expected 0.01<=Omega_m<=1, 1e-5<=a<=1 and 8..4096 panels per e-fold")
    omega_m,a=float(omega_m),float(a)
    x0=math.log(1.e-5)
    duration=math.log(a)-x0
    n=max(1,math.ceil(duration*panels))
    h=duration/n
    lam=(1.-omega_m)/omega_m

    def rhs(x,y):
        _,f,r,v=y
        b=1.5/(1.+lam*math.exp(3.*x))
        friction=2.-b
        return (f-1.,b-friction*f-f*f,v,b-(friction+4.*f)*v-(2.*f*f+b)*r)

    def shift(y,k,t):
        return tuple(u+t*v for u,v in zip(y,k))

    y=(0.,1.,3./7,0.)
    for i in range(n):
        x=x0+i*h
        k=rhs(x,y)
        l=rhs(x+.5*h,shift(y,k,.5*h))
        m=rhs(x+.5*h,shift(y,l,.5*h))
        p=rhs(x+h,shift(y,m,h))
        y=tuple(t+h/6.*(s+2.*(u+v)+w) for t,s,u,v,w in zip(y,k,l,m,p))
    log_scale,f,r,dr=y
    return Growth(a*math.exp(log_scale),f,r,dr)


def from_background(bg,a):
    """Reject mixed radiation, curvature or evolving dark energy."""
    p=bg.params
    if (p.Omega_k!=0. or p.T_cmb_K!=0. or p.N_eff!=0. or p.m_nu_eV
        or p.w0!=-1. or p.wa!=0.):
        raise ValueError("The flat_lambda kernel requires pressureless matter and Lambda only")
    return flat_growth(bg.Omega_b+bg.Omega_cdm,a)
