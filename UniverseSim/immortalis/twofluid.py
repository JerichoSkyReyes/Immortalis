"""Banded initial conditions for a cold lattice and finite-volume gas.

We use distinct linear CDM and baryon transfer functions. Both species
receive the same approximate EdS second-order displacement from the combined
linear density. Gas mass and momentum use the second-order expansion of
the Lagrangian map before top-hat cell averaging. No full two-fluid 2LPT
kernel, relative-mode nonlinear evolution or relativistic correction is
implied. This approximation is intended for initially smooth gas.
"""
import numpy as np
from .components import grid,wave_indices
from .cosmology import Background
from .field import displacement,draw,wavevectors
from .lpt import quadratic
from .gas import conserved,GAMMA


def map_gas(psi,du,second,du2,length,order):
    """D and D*u at gas centres before cell averaging, using u=a*v/H0.

    For x=q+psi, mass conservation gives
    D = 1 - div(psi1 + psi2) + 1/2 d_i d_j (psi1_i psi1_j)
    D u_i = u1_i + u2_i - d_j (u1_i psi1_j)
    through quadratic order. All inputs must be band limited on the
    same Lagrangian grid. The second-order density is not linear delta.
    """
    n=psi.shape[-1]
    if order not in (1,2) or any(x.shape!=(3,n,n,n) or not np.isfinite(x).all()
                                for x in (psi,du,second,du2)):
        raise ValueError("Expected four finite cubic displacement and velocity fields")
    k=wavevectors(n,length)
    fft=np.fft.fftn
    inv=lambda f:np.fft.ifftn(f).real
    delta=-sum(1j*k[j]*fft(psi[j]) for j in range(3))
    mom=du.copy()
    if order==2:
        for i in range(3):
            delta-=1j*k[i]*fft(second[i])
            mom[i]+=du2[i]
            for j in range(3):
                delta-=.5*k[i]*k[j]*fft(psi[i]*psi[j])
                mom[i]-=inv(1j*k[j]*fft(du[i]*psi[j]))
    return 1+inv(delta),mom


def regrid(field,n,*,gas=False):
    """Prolong an alias-free cubic field sampled at old half-cell centres.

    Particle samples remain at new half-cell centres. Gas values are
    shifted to gravity nodes (zero offset) and integrated over the
    target cell. The sinc product is the exact Fourier cell average.
    """
    m=len(field)
    if (field.shape!=(m,)*3 or m%2 or n<m or n%2 or not np.isrealobj(field)
        or not np.isfinite(field).all()):
        raise ValueError("Even, real cubic grids and no downsampling required")
    modes=np.fft.fftn(field)
    if max(np.max(abs(np.take(modes,m//2,axis=ax))) for ax in range(3))>1.e-11*max(
            1.,float(np.max(abs(modes)))):
        raise ValueError("Unexpected Nyquist component during IC refinement")
    modes[m//2,:,:]=modes[:,m//2,:]=modes[:,:,m//2]=0
    mi=np.rint(np.fft.fftfreq(m)*m).astype(int)
    shift=(0 if gas else .5/n)-.5/m
    factor=np.exp(2j*np.pi*mi*shift)
    if gas:
        factor*=np.sinc(mi/n)
    pad=np.zeros((n,)*3,dtype=complex)
    pad[np.ix_(mi,mi,mi)]=((n/m)**3*modes*factor[:,None,None]*
                           factor[None,:,None]*factor[None,None,:])
    return np.fft.ifftn(pad).real


def fields(tab,z,length,seed,cut=8,order=2,common=False,map_order=None,minimum=1,*,kernel="eds"):
    """Construct matched phases on the same 32³ base grid at every resolution.

    Optional flat_ratio varies only the shared quadratic coefficient. The
    input transfer functions and velocities are unchanged. This sensitivity
    experiment is approximate for two fluids and a radiative background.
    """
    if kernel not in ("eds","flat_ratio") or (order==1 and kernel!="eds"):
        raise ValueError("Expected eds or a second-order flat_ratio experiment")
    if order not in (1,2):
        raise ValueError("Use order 1 or 2")
    if map_order is None:
        map_order=order
    if map_order not in (1,2) or map_order<order:
        raise ValueError("Gas map must include the requested displacement order")
    a=1./(1+z)
    bg=Background()
    transfer=grid(tab,z,length,32,cut)
    if type(minimum) is not int or not 1<=minimum<cut:
        raise ValueError("Invalid minimum wave number")
    if minimum>1:
        excluded=wave_indices(32)<minimum**2
        for array in transfer.values():
            array[excluded]=0.
    factor=a*a*bg.E(a)
    def draw_species(name):
        delta=draw(transfer[name],length,seed)
        growth=transfer[name+"_growth"]
        return delta,growth
    combined,f=draw_species("delta_nonu")
    if order==2:
        model=None
        if kernel=="flat_ratio":
            from .lpt_growth import flat_growth
            model=flat_growth(bg.Omega_b+bg.Omega_cdm,a)
        s,t=quadratic(combined,f,length,growth_model=model)
        t*=factor
    else:
        s=t=np.zeros((3,)+combined.shape)
    def species(name):
        d,g=draw_species("delta_nonu" if common else name)
        psi=displacement(d,length)
        rate=displacement(np.fft.ifftn(np.fft.fftn(d)*g).real,length)
        return psi,factor*rate
    pc,uc=species("delta_cdm")
    pb,ub=species("delta_baryon")
    density,mom=map_gas(pb,ub,s,t,length,map_order)
    return pc+s,(uc+t)*bg.params.H0/a,density,mom


def sample(fields,n,length,a0,h0,sound_kms,*,particle_n=None):
    """Cold positions, peculiar km/s, and gas state at a chosen resolution."""
    psi,vc,density,mom=fields
    if not (0<a0<=1 and np.isfinite(sound_kms) and sound_kms>0 and h0>0):
        raise ValueError("Invalid thermal or background parameters")
    particle_n=n if particle_n is None else particle_n
    if type(particle_n) is not int or particle_n<n or particle_n%2:
        raise ValueError("Use an even particle sampling at least as fine as the gas")
    x=np.indices((particle_n,)*3,dtype=float)
    v=np.empty_like(x)
    for j in range(3):
        x[j]=((x[j]+.5)*length/particle_n+regrid(psi[j],particle_n))%length
        v[j]=regrid(vc[j],particle_n)
    d=regrid(density,n,gas=True)
    if not np.isfinite(d).all() or d.min()<=0 or abs(d.mean()-1)>1.e-12:
        raise ValueError("Invalid gas mapping. Start earlier or reduce the input band.")
    u=np.stack([regrid(c,n,gas=True)/d for c in mom])
    p=(a0*sound_kms/h0)**2/GAMMA*d**GAMMA
    return x.reshape(3,-1),v.reshape(3,-1),conserved(d,u,p)
