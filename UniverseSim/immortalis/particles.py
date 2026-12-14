"""Periodic, equal-mass particle mesh experiment. Positions in comoving Mpc.

The Newtonian source is the combined CDM and baryon contrast. Radiation,
neutrinos and dark energy enter the expansion only. No gas, short-range
correction, force deconvolution, or N-body gauge transformation.
"""
from itertools import product
import numpy as np
from .field import wavevectors, wavenumbers, displacement, peculiar_velocity

_NODES, _WEIGHTS = np.polynomial.legendre.leggauss(6)


def _stencil(x, n, length):
    """Cloud-in-cell assignment and its transpose use exactly the same weights."""
    if (not isinstance(n, int) or n < 4 or n % 2 or not np.isfinite(length)
            or length <= 0 or x.ndim != 2 or x.shape[0] != 3 or x.shape[1] == 0
            or not np.isrealobj(x) or not np.isfinite(x).all()):
        raise ValueError("Need finite (3, count) positions, even mesh and positive side")
    u = (x % length) * (n/length)
    base = np.floor(u).astype(np.int64)
    frac = u - base
    lo, hi = base % n, (base+1) % n
    for bits in product((0,1), repeat=3):
        i, j, k = (hi[d] if b else lo[d] for d,b in enumerate(bits))
        w = np.ones(x.shape[1])
        for d,b in enumerate(bits):
            w *= frac[d] if b else 1-frac[d]
        yield (i*n+j)*n+k, w


def _counts(stencil, n):
    grid = np.zeros(n**3)
    for idx, weight in stencil:
        grid += np.bincount(idx, weights=weight, minlength=grid.size)
    return grid.reshape(n,n,n)


def counts(x, n, length):
    """Particle number per mesh node. Sum equals the particle count."""
    return _counts(_stencil(x,n,length), n)


class Mesh:
    def __init__(self, n, length):
        k2 = wavenumbers(n, length)**2
        k2[0,0,0] = np.inf
        self.kernel = [1j*ki/k2 for ki in wavevectors(n,length)]
        self.n, self.length = n, length

    def force(self, x):
        """Return -grad inverse-Laplacian of mesh contrast, gathered in Mpc.

        Retain full k² in Poisson inversion but zero the derivative along
        each component's own Nyquist plane. This gives an odd force kernel.
        """
        stencil = list(_stencil(x,self.n,self.length))
        mass = _counts(stencil,self.n)
        dk = np.fft.fftn(mass * (mass.size/x.shape[1]) - 1.)
        force = np.zeros_like(x, dtype=float)
        for axis, kernel in enumerate(self.kernel):
            grid = np.fft.ifftn(dk * kernel).real.ravel()
            for idx, w in stencil:
                force[axis] += w * grid[idx]
        return force


def initial(delta, growth, length, bg, a):
    """Perturb a cell-centred cubic lattice. Caller supplies CDM+baryon fields."""
    psi = displacement(delta, length)
    v = peculiar_velocity(delta, growth, length, a, bg.H(a))
    q = (np.indices(delta.shape)+0.5)*(length/len(delta))
    return (q+psi).reshape(3,-1) % length, v.reshape(3,-1)


def _integral(bg, left, right, power):
    mid, half = (left+right)/2, (right-left)/2
    return half * sum(w/(a**power * bg.E(a)) for w,a in zip(_WEIGHTS, mid+half*_NODES))


def evolve(x, v, mesh, bg, start, stop, steps):
    """Yield (scale factor, comoving positions, peculiar km/s) at full steps.

    Use canonical u=a*v/H0 in Mpc. In scale factor time,
    dx/da=u/(a³E), du/da=1.5 Omega_cb,0 F(x)/(a²E).
    Kick-drift-kick with log-spaced boundaries and geometric midpoints.
    """
    if (type(steps) is not int or steps < 1 or not 0 < start < stop <= 1
            or v.shape != x.shape or not np.isrealobj(v) or not np.isfinite(v).all()):
        raise ValueError("Invalid step count, scale interval or velocity")
    h0 = bg.params.H0
    source = 1.5*(bg.Omega_b+bg.Omega_cdm)
    nodes = np.geomspace(start,stop,steps+1)
    force = mesh.force(x)
    x = x % mesh.length
    u = start*v/h0
    yield start, x.copy(), v.copy()
    for left,right in zip(nodes[:-1],nodes[1:]):
        half = np.sqrt(left*right)
        u += source*force*_integral(bg,left,half,2)
        x = (x + u*_integral(bg,left,right,3)) % mesh.length
        force = mesh.force(x)
        u += source*force*_integral(bg,half,right,2)
        yield right, x.copy(), u*(h0/right)
