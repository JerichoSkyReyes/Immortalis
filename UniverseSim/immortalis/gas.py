"""Adiabatic finite-volume Euler gas in periodic supercomoving coordinates.

D = physical gas density / mean physical gas density,
u = a v_pec / H0 in comoving Mpc, P = a² p_phys / (mean rho_phys H0²),
d tau = da/(a³ E). Gamma=5/3 cancels the expansion source in gas energy.
Cell centres coincide with the gravity mesh nodes. No cooling or feedback.
"""
import numpy as np
from .particles import Mesh, _stencil, _counts, _integral

GAMMA = 5/3


class StepLimit(ValueError):
    """A recoverable transport-step violation. Invalid states still raise."""


def conserved(d,u,p):
    """Pack density, momentum and total gas energy per comoving volume."""
    if u.shape != (3,)+d.shape or p.shape!=d.shape:
        raise ValueError("Nonmatching density, 3-velocity or pressure")
    if not (np.all(d>0) and np.all(p>0) and np.isfinite(d).all() and
            np.isfinite(p).all() and np.isfinite(u).all()):
        raise ValueError("Gas requires finite positive density and pressure")
    return np.concatenate((d[None],u*d,(p/(GAMMA-1)+.5*d*np.sum(u*u,axis=0))[None]))


def primitive(q):
    if q.ndim!=4 or q.shape[0]!=5 or not np.isfinite(q).all() or np.min(q[0])<=0:
        raise ValueError("Expected a finite 3D gas state with positive density")
    u=q[1:4]/q[0]
    p=(GAMMA-1)*(q[4]-.5*np.sum(q[1:4]*u,axis=0))
    if np.min(p)<=0 or not np.isfinite(p).all():
        raise ValueError("Nonpositive or nonfinite gas pressure")
    return q[0],u,p


def _flux(w,axis):
    d,u,p=w[0],w[1:4],w[4]
    q=conserved(d,u,p)
    f=q*u[axis]
    f[axis+1]+=p
    f[4]+=u[axis]*p
    return q,f,np.abs(u[axis])+np.sqrt(GAMMA*p/d)


def _slope(dl,dr,limiter):
    if limiter=="minmod":
        m=np.minimum(abs(dl),abs(dr))
    elif limiter=="mc":
        m=np.minimum(.5*abs(dl+dr),2*np.minimum(abs(dl),abs(dr)))
    else:
        raise ValueError("Use minmod or mc reconstruction")
    return .5*(np.sign(dl)+np.sign(dr))*m


def _rhs(q,dx,dt,low_order=None,limiter="minmod",backend=None,*,specific=None):
    """Optional specific scalar is transported with the very same face mass flux."""
    if specific is not None:
        if specific.shape!=q.shape[1:] or not np.isfinite(specific).all() or specific.min()<=0:
            raise ValueError("Invalid specific entropy proxy")
        transport=np.zeros_like(specific)
    if backend is not None and low_order is None and specific is None:
        return backend.rhs(q,dx,dt,limiter)
    d,u,p=primitive(q)
    w=np.concatenate((d[None],u,p[None]))
    rhs=np.zeros_like(q)
    courant=0.
    for i in range(3):
        if d.shape[i]==1:
            continue
        axis=i+1
        dl=w-np.roll(w,1,axis)
        dr=np.roll(w,-1,axis)-w
        # Limited primitive reconstruction at the right cell face.
        slope=_slope(dl,dr,limiter)
        left,fl,cl=_flux(w+.5*slope,i)
        right,fr,cr=_flux(np.roll(w-.5*slope,-1,axis),i)
        speed=np.maximum(cl,cr)
        flux=.5*(fl+fr-speed*(right-left))
        if low_order is not None:
            # Both sides of a marked face use the same first-order flux.
            # Never repair an individual cell by changing its energy.
            use=low_order | np.roll(low_order,-1,i)
            _,f,c=_flux(w,i)
            first_speed=np.maximum(c,np.roll(c,-1,i))
            first=.5*(f+np.roll(f,-1,axis)-first_speed*(np.roll(q,-1,axis)-q))
            flux=np.where(use[None],first,flux)
            speed=np.where(use,first_speed,speed)
        if specific is not None:
            dL=specific-np.roll(specific,1,i)
            dR=np.roll(specific,-1,i)-specific
            grad=_slope(dL,dR,limiter)
            face=np.where(flux[0]>=0,specific+.5*grad,np.roll(specific-.5*grad,-1,i))
            if low_order is not None:
                upwind=np.where(flux[0]>=0,specific,np.roll(specific,-1,i))
                face=np.where(use,upwind,face)
            scalar_flux=flux[0]*face
            transport+=(np.roll(scalar_flux,1,i)-scalar_flux)/dx
        courant+=dt/dx*float(speed.max())
        rhs+=(np.roll(flux,1,axis)-flux)/dx
    if courant>.45:
        raise StepLimit(f"Gas CFL {courant:.4g} exceeds 0.45. Increase step count.")
    if specific is not None:
        return rhs,courant,transport
    return rhs,courant


def _bad_cells(q):
    """Sign of the internal energy times 2*d, without dividing by density."""
    if not np.isfinite(q).all():
        raise ValueError("Nonfinite Euler step")
    return (q[0]<=0)|(2*q[0]*q[4]<=np.sum(q[1:4]**2,axis=0))


def _stage(q,dx,dt,repair,stats,limiter,backend):
    rhs,courant=_rhs(q,dx,dt,limiter=limiter,backend=backend)
    trial=q+dt*rhs
    bad=_bad_cells(trial)
    if not np.any(bad):
        return trial,courant
    if not repair:
        raise ValueError("Nonpositive gas state in Euler stage")
    # Expanding the set can be necessary because changing a face flux
    # also changes the adjacent cell. Bound the work, then retry the
    # whole stage with a conservative first-order Rusanov flux.
    low=bad
    for attempt in range(5):
        if attempt==4:
            low=np.ones_like(low)
        rhs,courant=_rhs(q,dx,dt,low,limiter)
        trial=q+dt*rhs
        bad=_bad_cells(trial)
        if not np.any(bad):
            if stats is not None:
                fields=sum(int(np.count_nonzero(low | np.roll(low,-1,i)))
                           for i,size in enumerate(low.shape) if size>1)
                stats["limited_stages"]=stats.get("limited_stages",0)+1
                stats["limited_faces"]=stats.get("limited_faces",0)+fields
                stats["global_retries"]=stats.get("global_retries",0)+int(attempt==4)
            return trial,courant
        low=low|bad
    raise ValueError("First-order gas step also nonpositive, refine the timestep")


def entropy_constant(q):
    """Return uniform P/D**gamma for the separate smooth-flow comparison."""
    d,u,p=primitive(q)
    A=p/d**GAMMA
    K=float(A.mean())
    if not np.isfinite(K) or K<=0 or np.max(abs(A/K-1))>1.e-7:
        raise ValueError("Isentropic mode requires uniform initial entropy")
    return K


def _impose_eos(q,K):
    # Pressure is a function of the mass in this model. Total energy is
    # diagnostic, not conserved. The density and momentum remain unchanged.
    d=q[0]
    if not np.isfinite(q).all() or np.min(d)<=0:
        raise ValueError("Nonphysical isentropic update")
    energy=K*d**GAMMA/(GAMMA-1)+.5*np.sum(q[1:4]**2,axis=0)/d
    change=energy-q[4]
    q[4]=energy
    return float(change.mean()),float(abs(change).mean())


def _smooth_drift(q,dx,dt,K,stats,limiter,backend):
    """Conservative mass/momentum with P=K D**gamma. Invalid across shocks."""
    k1,c1=_rhs(q,dx,dt,limiter=limiter,backend=backend)
    mid=q+dt*k1
    d1,a1=_impose_eos(mid,K)
    k2,c2=_rhs(mid,dx,dt,limiter=limiter,backend=backend)
    out=.5*(q+mid+dt*k2)
    d2,a2=_impose_eos(out,K)
    if stats is not None:
        stats["energy_adjustment"]=stats.get("energy_adjustment",0.)+.5*d1+d2
        stats["absolute_adjustment"]=stats.get("absolute_adjustment",0.)+.5*a1+a2
    primitive(out)
    return out,max(c1,c2)


def drift(q,dx,dt,*,repair=True,stats=None,limiter="minmod",backend=None):
    """Conservative periodic Rusanov fluxes and two-stage SSP Runge–Kutta."""
    if not (np.isfinite(dx) and np.isfinite(dt) and dx>0 and dt>0):
        raise ValueError("Positive finite spacing and step required")
    tmp,c1=_stage(q,dx,dt,repair,stats,limiter,backend)
    end,c2=_stage(tmp,dx,dt,repair,stats,limiter,backend)
    out=.5*(q+end)
    primitive(out)
    return out,max(c1,c2)


def kick(q,du):
    """Exact uniform-in-cell momentum kick preserving internal energy."""
    if du.shape!=q[1:4].shape:
        raise ValueError("Acceleration grid mismatch")
    out=q.copy()
    out[4]+=np.sum((q[1:4]+.5*q[0]*du)*du,axis=0)
    out[1:4]+=q[0]*du
    primitive(out)
    return out


def deposit(x,v,mesh,sound):
    """Initialize gas from equal-mass samples and an isentropic pressure law."""
    n=mesh.n
    stencil=list(_stencil(x,n,mesh.length))
    mass=_counts(stencil,n)
    if mass.min()<=0 or not np.isfinite(sound) or sound<=0:
        raise ValueError("Need populated gas cells and positive sound speed")
    u=np.stack([_counts(((idx,w*component) for idx,w in stencil),n)/mass for component in v])
    d=mass/mass.mean()
    return conserved(d,u,sound**2/GAMMA*d**GAMMA)


def _prolong(density):
    """Periodic linear interpolation from gas centres to twice as many nodes."""
    result=density
    for axis in range(3):
        arr=np.moveaxis(result,axis,0)
        fine=np.empty((2*len(arr),)+arr.shape[1:],dtype=float)
        fine[::2]=arr
        fine[1::2]=.5*(arr+np.roll(arr,-1,axis=0))
        result=np.moveaxis(fine,0,axis)
    return result


def _restrict(force):
    """Volume-weighted adjoint of _prolong on each force component.

    Every coarse point contributes to its coincident node and half to
    each neighbouring midpoint. The two cell volumes differ by 2 per
    direction. Transposing those same weights preserves total impulse.
    """
    result=force
    for axis in (3,2,1):
        arr=np.moveaxis(result,axis,0)
        odd=arr[1::2]
        coarse=.5*arr[::2]+.25*(odd+np.roll(odd,1,axis=0))
        result=np.moveaxis(coarse,0,axis)
    return np.ascontiguousarray(result)


def gas_self_delta(mesh, fine):
    """Coarse gas self-force kernel minus the interpolated self-force.

    Translating gas by one cell translates the fine problem by two, so
    R K_fine P is a periodic convolution on the gas grid. Its response to
    a single impulse gives the entire stencil. Cache once per integration.
    Only the gas-gas pair changes. Mixed forces use the same adjoint pair.
    """
    if fine.n!=2*mesh.n or fine.length!=mesh.length:
        raise ValueError("Incompatible gas and force meshes")
    unit=np.zeros((mesh.n,)*3)
    unit[0,0,0]=1.
    lifted=np.fft.fftn(_prolong(unit))
    impulse=np.stack([np.fft.ifftn(k*lifted).real for k in fine.kernel])
    projected=np.fft.fftn(_restrict(impulse),axes=(-3,-2,-1))
    # Remove the roundoff-sized even response. The odd part has zero DC.
    return 1j*(np.asarray(mesh.kernel).imag-projected.imag)


def gravity(x,q,mesh,frac,backend=None,*,force_mesh=None,gas_correction=None):
    """Shared mesh force with optional coarse gas self-interaction."""
    n=mesh.n
    if not 0<frac<1 or q.shape!=(5,n,n,n):
        raise ValueError("Need two positive components on a common mesh")
    if gas_correction is not None and (force_mesh is None or gas_correction.shape!=(3,n,n,n)):
        raise ValueError("Gas correction requires a doubled force grid and three gas-grid kernels")
    if force_mesh is None:
        if backend is not None:
            return backend.gravity(x,q,mesh,frac)
        return _density_gravity(x,q[0],mesh,frac)
    if force_mesh.n!=2*n or force_mesh.length!=mesh.length:
        raise ValueError("Force grid must double the resolution in the same periodic box")
    solve=_density_gravity if backend is None else backend.gravity_density
    force,fine=solve(x,_prolong(q[0]),force_mesh,frac)
    g=_restrict(fine)
    if gas_correction is not None:
        source=np.fft.fftn(frac*(q[0]-1))
        for i,kernel in enumerate(gas_correction):
            g[i]+=np.fft.ifftn(source*kernel).real
    return force,g


def _density_gravity(x,density,mesh,frac):
    n=mesh.n
    stencil=list(_stencil(x,n,mesh.length))
    dm=_counts(stencil,n)*(n**3/x.shape[1])
    dk=np.fft.fftn((1-frac)*dm+frac*density-1)
    grid=np.stack([np.fft.ifftn(k*dk).real for k in mesh.kernel])
    force=np.zeros_like(x,dtype=float)
    for i,component in enumerate(grid):
        for idx,w in stencil:
            force[i]+=component.ravel()[idx]*w
    return force,grid


def coupled(x,v,gas,mesh,bg,start,stop,steps,*,repair=True,stats=None,limiter="minmod",backend=None,
            closure="energy",adaptive=False,eta=1.e-3,use_expansion=True,force_factor=1,
            retain_gas_self=False):
    """Yield a, x, a*v/H0, Euler state, summed CFL.

    The default advances total energy. The optional isentropic model is
    only for smooth adiabatic comparisons before shocks. It cannot heat
    the gas irreversibly and never switches on automatically.

    The experimental "dual" closure advects a spatially varying entropy
    proxy on the same mass flux and records every total energy correction.
    It uses NumPy for gas transport, even when gravity uses a native backend.
    "incoming" is a second entropy experiment using the incident flow and
    proxy rather than requiring the trial total energy to remain cold.
    use_expansion=False is retained solely for the rejected peculiar-only
    control on this entropy switch. The background and kicks never change.

    With adaptive=True failed transport steps are rolled back and bisected
    in ln(a). Every substep recomputes gravity and respects both the gas
    Courant bound and half-cell particle bound. Requested outputs retain
    the original schedule. No density or pressure floor is applied.

    With force_factor=2 the particle and gas forces share a twice-finer
    Poisson mesh. Particle number and the gas transport grid are unchanged.
    The drift bound is in force cells and the gas CFL is in gas cells.
    If retain_gas_self is set, replace only the smoothed gas self-force
    with the original gas-grid self-force to isolate the interpolation.
    """
    if type(retain_gas_self) is not bool or (retain_gas_self and force_factor!=2):
        raise ValueError("Retaining gas self-gravity requires force_factor=2")
    if type(force_factor) is not int or force_factor not in (1,2):
        raise ValueError("Use force_factor=1 or 2")
    if type(steps) is not int or steps<1 or not 0<start<stop<=1:
        raise ValueError("Invalid time range")
    if (v.shape!=x.shape or not np.isrealobj(v) or not np.isfinite(v).all()):
        raise ValueError("Invalid particle velocities")
    if closure not in ("energy","isentropic","dual","incoming"):
        raise ValueError("Expected energy, isentropic, dual or incoming closure")
    if closure in ("dual","incoming"):
        from .dual import entropy_density, drift_dual
        entropy=entropy_density(gas)
        if not 0 < eta < 1:
            raise ValueError("Require a thermal fraction threshold in (0,1)")
    primitive(gas)
    K=entropy_constant(gas) if closure=="isentropic" else None
    if abs(gas[0].mean()-1)>1e-10:
        raise ValueError("Expected gas normalized to unit mean density")
    source=bg.Omega_b+bg.Omega_cdm
    if bg.Omega_b<=0 or bg.Omega_cdm<=0:
        raise ValueError("Positive cold and gas components required")
    frac=bg.Omega_b/source
    u=start*v/bg.params.H0
    x=x%mesh.length
    fine=Mesh(2*mesh.n,mesh.length) if force_factor==2 else None
    correction=gas_self_delta(mesh,fine) if retain_gas_self else None
    f,g=gravity(x,gas,mesh,frac,backend=backend,force_mesh=fine,gas_correction=correction)
    grid=np.geomspace(start,stop,steps+1)
    yield start,x.copy(),u.copy(),gas.copy(),0.
    dx=mesh.length/mesh.n
    for start_a,stop_a in zip(grid[:-1],grid[1:]):
        requests=[(start_a,stop_a,0)]
        last_cfl=0.
        while requests:
            a,b,depth=requests.pop()
            mid=np.sqrt(a*b)
            left=1.5*source*_integral(bg,a,mid,2)
            dt=_integral(bg,a,b,3)
            kicked=u+left*f
            trial_stats={} if stats is not None else None
            try:
                if adaptive or fine is not None:
                    jump=float(dt/dx*force_factor*np.sqrt(np.max(np.sum(kicked*kicked,axis=0))))
                    if jump>=.5:
                        raise StepLimit("Particle drift reached half a cell")
                trial=kick(gas,left*g)
                if closure in ("dual","incoming"):
                    # u=a*v/H0, and the proper Hubble speed across dx is a*H*dx.
                    speed=mid*mid*bg.E(mid)*dx if use_expansion else 0.
                    trial,trial_entropy,cfl=drift_dual(trial,entropy,dx,dt,limiter=limiter,expansion_speed=speed,
                                                        eta=eta,repair=repair,stats=trial_stats,incoming=(closure=="incoming"))
                elif K is None:
                    trial,cfl=drift(trial,dx,dt,repair=repair,stats=trial_stats,
                                    limiter=limiter,backend=backend)
                else:
                    trial,cfl=_smooth_drift(trial,dx,dt,K,trial_stats,limiter,backend)
            except StepLimit:
                if not adaptive or depth>=16 or not a<mid<b:
                    raise
                requests.extend([(mid,b,depth+1),(a,mid,depth+1)])
                if stats is not None:
                    stats["bisections"]=stats.get("bisections",0)+1
                continue
            x=(x+dt*kicked)%mesh.length
            f,g=gravity(x,trial,mesh,frac,backend=backend,force_mesh=fine,gas_correction=correction)
            right=1.5*source*_integral(bg,mid,b,2)
            u=kicked+right*f
            gas=kick(trial,right*g)
            if closure in ("dual","incoming"):
                # A gravity kick leaves rho and specific thermal entropy unchanged.
                entropy=trial_entropy
            if stats is not None:
                for key,value in trial_stats.items():
                    stats[key]=stats.get(key,0)+value
                if adaptive:
                    stats["accepted_steps"]=stats.get("accepted_steps",0)+1
                    stats["max_substep_motion"]=max(stats.get("max_substep_motion",0.),jump)
            last_cfl=max(last_cfl,cfl)
        yield stop_a,x.copy(),u.copy(),gas.copy(),last_cfl
