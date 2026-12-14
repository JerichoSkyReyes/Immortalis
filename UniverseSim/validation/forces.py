"""Equal-time comparison of all 64³ accelerations at saved physical states.

Coordinates are expressed in grid units. Remove 1.5 Omega_m from pmwd
to compare the dimensionless mesh force without expansion parameters.
"""
import json
from pathlib import Path
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
import jaxpm.pm as jp
import pmwd as m
import numpy as np
from .engines import relative
from immortalis.particles import Mesh


def compare():
    root=Path("runs")
    n=64
    shape=(n,)*3
    conf=m.Configuration(1.,shape,float_dtype=jnp.float64)
    c=m.SimpleLCDM(conf,Omega_m=1.,Omega_b=.05)
    with np.load(root/"history.npz",allow_pickle=False) as data:
        x=data["x"]/(160/n)
    mesh=Mesh(n,float(n))
    # Auxiliary matched-stencil check. Production trajectories always use
    # the unmodified spectral kernel. JaxPM uses a fourth-order derivative.
    fd=Mesh(n,float(n))
    wave=2*np.pi*np.fft.fftfreq(n)
    ratio=np.ones_like(wave)
    ratio[1:]=(8*np.sin(wave[1:])-np.sin(2*wave[1:]))/(6*wave[1:])
    for i in range(3):
        fd.kernel[i]*=ratio.reshape(tuple(n if j==i else 1 for j in range(3)))
    report={}
    for frame in (0,12,24):
        pos=jnp.asarray(x[frame].T)
        target=mesh.force(x[frame])
        particles=m.Particles.from_pos(conf,pos)
        pmwd=np.asarray(m.gravity(1.,particles,c,conf)).T/1.5
        jaxpm=np.asarray(jp.pm_forces(pos,shape)).T
        report[str(2*frame)]=dict(pmwd=relative(target,pmwd),jaxpm=relative(target,jaxpm),
            jaxpm_matched_gradient=relative(fd.force(x[frame]),jaxpm))
        print(frame,report[str(2*frame)],flush=True)
    (root/"forces.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf8")


if __name__=="__main__":
    compare()
