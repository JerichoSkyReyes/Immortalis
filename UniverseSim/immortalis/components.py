"""Scale-dependent linear gas and CDM initial data from a shared primordial mode.

Each density and growth rate is taken in the same (synchronous) convention
as field.linear_growth. The cross spectra fix relative signs. Newtonian-
gauge velocities are retained as a diagnostic, not silently mixed into the
initial densities. Lengths in Mpc, powers in Mpc**3, physical k in Mpc**-1.
"""
import math
import numpy as np
from .parameters import get_parameters

GAP=.01
EPOCHS=(39.,19.,9.,5.,2.)
COMPONENTS=("delta_cdm","delta_baryon","delta_nonu")


def wave_indices(n):
    idx=np.rint(np.fft.fftfreq(n)*n).astype(int)**2
    return idx[:,None,None]+idx[None,:,None]+idx[None,None,:]


def sample_waves(lengths=(160.,320.),cut=8):
    return np.unique(np.concatenate([2*np.pi/L*np.sqrt(np.arange(1,cut**2)) for L in lengths]))


def redshifts(epochs=EPOCHS,gap=GAP):
    return sorted({(z+1)*math.exp(i*gap)-1 for z in epochs for i in (1,0,-1)},reverse=True)


def transfer_table(k,epochs=EPOCHS,gap=GAP):
    """Run CAMB once for both species, the total and the time derivatives."""
    import camb
    k=np.asarray(k,dtype=float)
    if (k.ndim!=1 or k.size==0 or not np.isfinite(k).all() or k.min()<=0
        or not np.all(np.diff(k)>0) or not 0<gap<.05 or
        not epochs or len(set(epochs))!=len(epochs) or min(epochs)<math.expm1(gap)):
        raise ValueError("Need unique positive sorted modes and valid epochs")
    p=get_parameters()
    pars=camb.CAMBparams()
    pars.set_cosmology(H0=p.H0,ombh2=p.omega_b,omch2=p.omega_cdm,omk=p.Omega_k,
                       mnu=p.sum_m_nu_eV,nnu=p.N_eff,TCMB=p.T_cmb_K,tau=p.tau_reio,
                       num_massive_neutrinos=p.n_massive,neutrino_hierarchy="degenerate")
    pars.InitPower.set_params(As=math.exp(p.ln10As)/1e10,ns=p.n_s,pivot_scalar=.05)
    pars.WantCls=False
    pars.set_accuracy(AccuracyBoost=1.5)
    pars.set_matter_power(redshifts=redshifts(epochs,gap),kmax=max(1.,1.2*k.max()),
                          k_per_logint=50,nonlinear=False,accurate_massive_neutrino_transfers=True)
    data=camb.get_results(pars)

    def power(left,right):
        table=data.get_matter_power_interpolator(nonlinear=False,hubble_units=False,
                                                 k_hunit=False,var1=left,var2=right)
        if k[0]<table.kmin or k[-1]>table.kmax:
            raise ValueError("Transfer interpolation outside valid k interval")
        return np.stack([[table.P((1+z)*math.exp(i*gap)-1,k) for i in (1,0,-1)]
                         for z in epochs])

    values=dict(k=k,z=np.asarray(epochs),gap=gap,parameter_hash=p.parameter_hash(),
                camb=camb.__version__,helium=float(pars.YHe),n_massless=float(pars.num_nu_massless))
    for name in COMPONENTS:
        arr=power(name,name)
        if not np.isfinite(arr).all() or np.any(arr<=0):
            raise ValueError("Invalid linear power")
        values[name]=arr[:,1]
        values[name+"_growth"]=np.log(arr[:,2]/arr[:,0])/(4*gap)
    # On this band both fields track the same sign of the adiabatic
    # primordial curvature perturbation. Refuse any sign crossing here.
    cross=power("delta_cdm","delta_baryon")
    if not np.isfinite(cross).all() or np.any(cross<=0):
        raise ValueError("Unsupported sign change or missing cross-correlation")
    values["cdm_baryon_cross"]=cross[:,1]
    for tag in ("cdm","baryon"):
        name="delta_"+tag
        values[name+"_newtonian"]=power(name,"v_newtonian_"+tag)[:,1]/values[name]
    for key,arr in data.get_background_redshift_evolution(
            np.array(epochs),vars=["T_b","cs2b","x_e"]).items():
        values[key]=np.asarray(arr)
    validate_table(values)
    return values


def validate_table(tab):
    p=get_parameters()
    if str(tab["parameter_hash"])!=p.parameter_hash():
        raise ValueError("Unexpected primordial parameters")
    k,z=np.asarray(tab["k"]),np.asarray(tab["z"])
    if (k.ndim!=1 or k.size<1 or z.ndim!=1 or z.size<1 or not np.all(np.diff(k)>0)
        or k.min()<=0 or not np.all(np.isfinite(z)) or np.unique(z).size!=len(z)):
        raise ValueError("Invalid mode or epoch table")
    for key in [*COMPONENTS,"cdm_baryon_cross",*(t+"_growth" for t in COMPONENTS)]:
        v=tab[key]
        if v.shape!=(len(z),len(k)) or not np.isfinite(v).all() or np.any(v<=0):
            raise ValueError(f"Invalid power or growing mode in {key}")
    fb=p.omega_b/(p.omega_cdm+p.omega_b)
    c,g,m=[np.sqrt(tab[key]) for key in COMPONENTS]
    pair=tab["cdm_baryon_cross"]/(c*g)
    mixed=(1-fb)*c+fb*g
    d_mixed=(1-fb)*c*tab["delta_cdm_growth"]+fb*g*tab["delta_baryon_growth"]
    diffs=dict(correlation=float(abs(pair-1).max()),
               density=float(abs(mixed/m-1).max()),
               derivative=float(abs(d_mixed/(m*tab["delta_nonu_growth"])-1).max()))
    if max(diffs.values())>1.e-4:
        raise ValueError(f"Component closure failed {diffs}")
    return diffs


def grid(tab,z,length,n=32,cut=8):
    """Map the transfer samples without interpolation to the integer lattice."""
    validate_table(tab)
    if type(cut) is not int or not 2<=cut<=n//4 or n%2 or not length>0:
        raise ValueError("Use a positive box and an alias-free integer cutoff")
    loc=np.flatnonzero(tab["z"]==z)
    if len(loc)!=1:
        raise ValueError("Missing initial redshift")
    r2=wave_indices(n)
    keep=(r2>0)&(r2<cut**2)
    values,inv=np.unique(r2[keep],return_inverse=True)
    requested=np.sqrt(values)*(2*np.pi/length)
    choices=np.argmin(np.abs(tab["k"][None,:]-requested[:,None]),axis=1)
    if not np.allclose(tab["k"][choices],requested,rtol=1.e-13,atol=0):
        raise ValueError("Transfer table does not cover every lattice wave")
    result={}
    for tag in COMPONENTS:
        for name in (tag,tag+"_growth"):
            result[name]=np.zeros_like(r2,dtype=float)
            result[name][keep]=tab[name][loc[0],choices][inv]
    return result



def thermal_start(tab,z):
    """Neutral primordial gas estimate at the mean density of a chosen epoch.

    Use the CAMB background gas temperature and electron fraction per H
    nucleus. Treat H as one proton mass and He as four, ignoring binding
    energy and electron masses. This sets a starting entropy only.
    """
    from .constants import value
    from .gas import GAMMA
    index=np.flatnonzero(tab["z"]==z)
    if len(index)!=1:
        raise ValueError("Missing thermal epoch")
    i=index[0]
    T=float(tab["T_b"][i])
    Y=float(tab["helium"])
    xe=float(tab["x_e"][i])
    if not (0<Y<1 and 0<=xe<2 and 0<T<1e6):
        raise ValueError("Invalid thermal inputs")
    mu=1/((1-Y)*(1+xe)+Y/4)
    cs=math.sqrt(GAMMA*value("k_B")*T/(mu*value("m_p")))/1000
    return dict(temperature_K=T,helium_mass_fraction=Y,xe=xe,mu=mu,sound_kms=cs)
