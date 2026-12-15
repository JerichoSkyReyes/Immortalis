"""Instantaneous force checks against plane-symmetric continuum solutions."""
import numpy as np
from immortalis.gas import conserved, gravity, gas_self_delta
from immortalis.particles import Mesh


def wave(n, mode, backend=None):
    """Unit box. Hold the particles fixed between force resolutions.

    For the cold displacement map x(q)=q+s(q), the integrated excess mass
    at x is q-x. The normalized periodic force is exactly (1-fb)*s(q)
    until crossing, because the Jacobian is positive and the mean vanishes.
    In the gas-only test, integrate a cosine analytically over gas cells.
    """
    if not 0 < mode < n//2:
        raise ValueError("Expected a mode below the gas Nyquist frequency")
    fb = .16
    coarse, fine = Mesh(n, 1.), Mesh(2*n, 1.)
    q = ((np.indices((2*n,)*3, dtype=float) + .5)/(2*n)).reshape(3, -1)
    k, phase = 2*np.pi*mode, .34
    if .001*k >= 1:
        raise ValueError("Crossed wave")
    s = .001*np.sin(k*q[0] + phase)
    displaced = q.copy()
    displaced[0] += s
    d = np.ones((n,)*3)
    v = np.zeros((3,)+d.shape)
    uniform = conserved(d, v, .01*d)
    angle = k*np.arange(n)[:, None, None]/n + phase
    wavy = conserved(d + .05*np.sinc(mode/n)*np.cos(angle), v, .01*d)
    exact = {
        "cold_particle": (1-fb)*s,
        "gas_particle": -fb*.05*np.sin(k*q[0]+phase)/k,
        "gas_cell": -fb*.05*np.sinc(mode/n)*np.sin(angle)*d/k,
    }

    def error(acceleration, target):
        diff = acceleration.copy()
        diff[0] -= target
        return float(np.linalg.norm(diff.ravel()) / np.linalg.norm(target.ravel()))

    result = {}
    for label, mesh in (("base", None), ("double", fine), ("retained", fine)):
        correction = gas_self_delta(coarse, fine) if label == "retained" else None
        cold, _ = gravity(displaced, uniform, coarse, fb, backend, force_mesh=mesh)
        particle, gas = gravity(q, wavy, coarse, fb, backend, force_mesh=mesh, gas_correction=correction)
        result[label] = dict(cold_particle=error(cold, exact["cold_particle"]),
                             gas_particle=error(particle, exact["gas_particle"]),
                             gas_cell=error(gas, exact["gas_cell"]))
    return result


def assess():
    return {f"{n}_{m}": wave(n, m) for n in (8, 16, 32) for m in (1, 3)}
