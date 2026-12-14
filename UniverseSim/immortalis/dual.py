"""Experimental dual energy/entropy transport for high Mach number gas.

S = P / D**(gamma-1) is conserved by smooth advection for gamma=5/3 in
these variables. S/D is carried by the mass flux. Total energy is the
primary equation wherever internal energy is resolved, including shocks.
The optional replacement in cold cells breaks total energy conservation,
so its signed and absolute amounts are returned in the step statistics.

The switch is an engineering control, not a physical shock classifier.
See validation.dual_check for the threshold sensitivity and failure cases.
"""
import numpy as np
from .gas import GAMMA, StepLimit, primitive, _rhs


def entropy_density(q):
    d,_,p=primitive(q)
    return p/d**(GAMMA-1)


def _stencil_energy(q, expansion_speed=0., *, incoming=False):
    # Measure energy in the box's barycentric gas frame. A uniform
    # transverse speed must never switch off shock heating.
    d,u,p=primitive(q)
    mean=q[1:4].mean((1,2,3),keepdims=True)/float(d.mean())
    ref=p/(GAMMA-1)+.5*d*np.sum((u-mean)**2,axis=0)
    # In cosmological runs a velocity gradient includes the expansion
    # across one physical cell. Use the 3D expansion scale as a second
    # estimate of the energy that is small compared with unresolved work.
    e=np.maximum(ref,.5*d*(3*expansion_speed)**2)
    compress=np.zeros_like(d,dtype=bool)
    divergence=np.zeros_like(d)
    unresolved=np.zeros_like(compress)
    curl=np.zeros_like(u)
    for i,n in enumerate(d.shape):
        if n==1:
            continue
        np.maximum(e,np.roll(ref,1,i),out=e)
        np.maximum(e,np.roll(ref,-1,i),out=e)
        jump=u[i]-np.roll(u[i],-1,i)
        divergence-=.5*(jump+np.roll(jump,1,i))
        # Centred curl and divergence in velocity units (one cell).
        j,k=(i+1)%3,(i+2)%3
        curl[k]+=.5*(np.roll(u[j],-1,i)-np.roll(u[j],1,i))
        curl[j]-=.5*(np.roll(u[k],-1,i)-np.roll(u[k],1,i))
        right=np.roll(p,-1,i)
        # Use total energy near a compressing, steep pressure front,
        # or colliding streams whose pressure jump is still forming.
        contraction=jump-expansion_speed
        steep=(np.maximum(p,right)>1.5*np.minimum(p,right))&(contraction>0)
        adjacent=np.maximum(abs(np.roll(jump,1,i)),abs(np.roll(jump,-1,i)))
        strong=(jump>2*adjacent)&(contraction>0)&(contraction**2>GAMMA*(p/d+np.roll(p/d,-1,i)))
        if incoming:
            # Test the cell-to-cell Mach number before updating the pressure.
            # Local compression smooth on both sides should remain adiabatic.
            # A steep *isentropic* pressure gradient can be smooth. With
            # incoming selection, guard on steep pressure only if the
            # specific entropy varies too. A fresh shock can still trigger
            # on the velocity jump alone, before pressure reacts.
            A=p/d**GAMMA
            AR=np.roll(A,-1,i)
            steep&=np.maximum(A,AR)>1.01*np.minimum(A,AR)
            sound2=GAMMA*p/d
            unresolved|=(jump*jump>sound2)|(np.roll(jump,1,i)**2>sound2)
            # A centred impact may straddle a node, splitting the incoming
            # jump into two equally large compressive jumps. Check both.
            nxt=np.roll(jump,-1,i)
            outer=np.maximum(abs(np.roll(jump,1,i)),abs(np.roll(jump,-2,i)))
            pair=(np.minimum(jump,nxt)>2*outer)&(
                 np.minimum(jump,nxt)>expansion_speed+np.sqrt(np.roll(sound2,-1,i)))
            strong|=pair|np.roll(pair,1,i)
        face=steep|strong
        compress|=face|np.roll(face,1,i)
    # Include one cell around the front for reconstruction.
    guard=compress.copy()
    for i,n in enumerate(d.shape):
        if n>1:
            guard|=np.roll(compress,1,i)|np.roll(compress,-1,i)
    # Large transverse velocity changes can produce spurious numerical
    # heat even at a zero of the shear velocity. Keep shock priority.
    vort2=np.sum(curl*curl,axis=0)
    shear=(vort2>GAMMA*p/d)&(vort2>64*(divergence+3*expansion_speed)**2)
    return e,guard,shear,unresolved


def _stage(q,s,dx,dt,limiter,eta,repair,expansion_speed,*,base=None,incoming=False):
    """One Euler stage, optionally blended with the initial state for SSPRK2."""
    ref,guard,shear,unresolved=_stencil_energy(q,expansion_speed,incoming=incoming)
    low=None
    for attempt in range(6):
        if attempt==5:
            low=np.ones_like(s,dtype=bool)
        rhs,cfl,adv=_rhs(q,dx,dt,low,limiter,specific=s/q[0])
        state=q+dt*rhs
        proxy=s+dt*adv
        if base is not None:
            state=.5*(base[0]+state)
            proxy=.5*(base[1]+proxy)
        if not np.isfinite(state).all() or not np.isfinite(proxy).all():
            raise ValueError("Nonfinite dual transport update")
        d=state[0]
        bad=(d<=0)|(proxy<=0)
        if bad.any():
            if not repair:
                raise ValueError("Nonpositive mass or entropy proxy")
            low=bad if low is None else low|bad
            continue
        kinetic=.5*np.sum(state[1:4]**2,axis=0)/d
        thermal=state[4]-kinetic
        cold=(thermal<eta*ref)&~guard
        # Only switch when the advected state is cold too. A bad energy
        # update in a previously hot cell still calls for flux repair.
        scale=d**(GAMMA-1)/(GAMMA-1)
        internal=proxy*scale
        cold &= internal<eta*ref
        if incoming:
            # The trial thermal energy can already contain spurious heating.
            # Decisions use upstream conditions and the advected entropy.
            cold=((internal<eta*ref)|unresolved)&~guard
        cold |= shear&~guard
        # Near a numerical vacuum, adding a tiny entropy-derived internal
        # energy to the kinetic energy may round it away entirely. In this
        # case retain the conservative flux update (or retry its fluxes).
        # Do not manufacture a positive pressure by changing an energy bit.
        # Use the same order of operations as primitive() for the check.
        loss=cold&(internal<=8.*np.spacing(kinetic))
        cold &= ~loss
        bad=(thermal<=0)&~cold
        if loss.any():
            recovered=state[4]-.5*np.sum(state[1:4]*(state[1:4]/d),axis=0)
            bad|=loss&(recovered<=0)
        if bad.any():
            if not repair:
                raise ValueError("Nonpositive primary energy in resolved gas")
            low=bad if low is None else low|bad
            continue
        energy=np.where(cold,kinetic+internal,state[4])
        delta=energy-state[4]
        state[4]=energy
        proxy=np.where(cold,proxy,thermal/scale)
        primitive(state)
        faces=0 if low is None else sum(int(np.count_nonzero(low|np.roll(low,-1,i)))
                                         for i,n in enumerate(d.shape) if n>1)
        record=dict(shock_guard=int(guard.sum()),shear_proxy=int((shear&~guard).sum()),
                    dual_replacements=int(cold.sum()),dual_updates=int(cold.size),
                    dual_nonpositive_recovered=int(np.count_nonzero(cold&(thermal<=0))),
                    energy_adjustment=float(delta.mean()),absolute_adjustment=float(abs(delta).mean()),
                    limited_faces=faces, limited_stages=int(low is not None),
                    global_retries=int(attempt==5))
        if loss.any():
            record["entropy_unrepresentable"]=int(loss.sum())
        return state,proxy,cfl,record
    raise StepLimit("Dual transport requires a smaller step")


def drift_dual(q,s,dx,dt,*,limiter="minmod",eta=.001,repair=True,stats=None,expansion_speed=0.,incoming=False):
    """Return the gas state, conserved entropy density and summed CFL."""
    if not (np.isfinite(dx) and np.isfinite(dt) and dx>0 and dt>0 and 0<eta<1):
        raise ValueError("Invalid geometry, step or dual-energy threshold")
    if not (np.isfinite(expansion_speed) and expansion_speed>=0):
        raise ValueError("Invalid cell expansion velocity")
    if s.shape!=q.shape[1:] or not np.isfinite(s).all() or s.min()<=0:
        raise ValueError("Invalid advected entropy field")
    first,t,c1,a=_stage(q,s,dx,dt,limiter,eta,repair,expansion_speed,incoming=incoming)
    end,final,c2,b=_stage(first,t,dx,dt,limiter,eta,repair,expansion_speed,base=(q,s),incoming=incoming)
    if stats is not None:
        for name in dict.fromkeys((*a,*b)):
            factor=.5 if name in ("energy_adjustment","absolute_adjustment") else 1
            stats[name]=stats.get(name,0)+factor*a.get(name,0)+b.get(name,0)
    return end,final,max(c1,c2)
