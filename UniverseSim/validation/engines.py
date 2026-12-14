"""Compare EdS multi-mode LPT and particle trajectories with external engines.

Use JaxPM 0.0.2 (force + ODE only) and pmwd at 0552bc0131755367574d8d51ae4fc08d6c29ecf1.
The core package does not import either engine.
"""
import json
from pathlib import Path
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
import jax_cosmo as jc
import jaxpm.pm as jp
import pmwd as m
import numpy as np
from immortalis.cosmology import Background
from immortalis.parameters import get_parameters
from immortalis.lpt import lpt_fields, quadratic
from immortalis.particles import Mesh,evolve


def relative(result,reference):
    return float(np.linalg.norm(result-reference)/np.linalg.norm(reference))


def compare(n):
    # Grid units, H0 factored out. Shared Einstein-de Sitter matter model.
    bg = Background(get_parameters("einstein_de_sitter"))
    start,end = .1,.2
    shape = (n,)*3
    grid = np.indices(shape,dtype=float)
    u,y,z = 2*np.pi*grid/n
    delta = .025*(np.cos(u+.2)+.8*np.cos(y-.7)+.6*np.sin(u+z)+.4*np.cos(y-z+.5))
    psi,v = lpt_fields(delta,1.,float(n),bg,start)
    psi2,_ = quadratic(delta,1.,float(n))
    conf = m.Configuration(1.,shape,a_start=start,a_stop=end,a_nbody_maxstep=.0025,
                          float_dtype=jnp.float64,lpt_order=2)
    cosmo = m.growth_integ(m.SimpleLCDM(conf,Omega_m=1.,Omega_b=.05,h=.6766),conf)
    pm_lpt,_ = m.lpt(jnp.fft.rfftn(jnp.asarray(delta/start)),cosmo,conf)
    pm_disp = np.array(pm_lpt.disp).T.reshape(psi.shape)
    pm_vel = np.array(pm_lpt.vel).T.reshape(v.shape)*bg.params.H0/start
    # Translating a continuous IC field by half a cell places particles
    # between nodes, so all three force solvers see the same coordinates.
    q = (grid+.5).reshape(3,-1)
    x0 = q+psi.reshape(3,-1)
    v0 = v.reshape(3,-1)
    p0 = start*v0/bg.params.H0
    mesh = Mesh(n,float(n))
    force = mesh.force(x0)
    p = m.Particles.from_pos(conf,jnp.asarray(x0.T)).replace(vel=jnp.asarray(p0.T))
    pm_force = np.array(m.gravity(start,p,cosmo,conf)).T/1.5
    pm_end,_ = m.nbody(p,None,cosmo,conf)
    jp_force = np.array(jp.pm_forces(jnp.asarray(x0.T),shape)).T
    jcosmo = jc.Planck15(Omega_c=.95, Omega_b=.05, h=.6766)
    ode = jp.make_ode_fn(shape)

    @jax.jit
    def evaluate(t,state):
        return jnp.stack(ode(state,t,jcosmo))

    state = jnp.asarray(np.stack([x0.T,p0.T]))
    dt = (end-start)/32
    for i in range(32):
        t=start+dt*i
        a=evaluate(t,state)
        b=evaluate(t+dt/2,state+dt*a/2)
        c=evaluate(t+dt/2,state+dt*b/2)
        d=evaluate(t+dt,state+dt*c)
        state=state+dt*(a+2*b+2*c+d)/6
    for _,x,vend in evolve(x0,v0,mesh,bg,start,end,64):
        pass

    def offset(x):
        return (x-q+n/2)%n-n/2

    return dict(pmwd_second_only=relative(psi2,pm_disp-(psi-psi2)),
                pmwd_lpt_velocity=relative(v,pm_vel),
                pmwd_force=relative(force,pm_force),
                jaxpm_force=relative(force,jp_force),
                pmwd_final_displacement=relative(offset(x),offset(np.array(pm_end.pos()).T)),
                pmwd_final_speed_vector=relative(vend,np.array(pm_end.vel).T*bg.params.H0/end),
                jaxpm_final_displacement=relative(offset(x),offset(np.array(state[0]).T)),
                jaxpm_final_speed_vector=relative(vend,np.array(state[1]).T*bg.params.H0/end))


if __name__=="__main__":
    results = {}
    for size in (16,32):
        results[str(size)] = compare(size)
        print(size,results[str(size)],flush=True)
    Path("runs").mkdir(exist_ok=True)
    Path("runs/engines.json").write_text(json.dumps(results,indent=2,allow_nan=False),encoding="utf8")
