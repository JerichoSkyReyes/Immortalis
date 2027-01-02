"""Gravity by a tree and a mesh together, for particles of different mass that each move at
their own pace.

A mesh that covers the whole box cannot resolve one halo in it. Here the mesh (a Fourier
transform) gives only the smooth pull of far matter. The rest comes from the particles near
by, one by one or, further away, in clumps with their mass and shape. That is how the codes
work with which halos are usually simulated (Springel 2005, MNRAS 364, 1105), and it has
nothing in common with the refined meshes of RAMSES. The heavy loops are in tree.cpp.
`python -m validation.tree PATH` compiles them with g++.

  World   particles in a periodic box: forces, energy, and the march from epoch to epoch

Matter and a cosmological constant alone drive the expansion, as in RAMSES.
"""
import argparse
import ctypes as ct
import hashlib
import math
from pathlib import Path
import subprocess

import numpy as np
from scipy import fft

from immortalis.native import load

from . import today as td

F64 = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
I64 = np.ctypeslib.ndpointer(dtype=np.int64, flags="C_CONTIGUOUS")
U8 = np.ctypeslib.ndpointer(dtype=np.uint8, flags="C_CONTIGUOUS")
SOURCE = Path(__file__).with_name("tree.cpp")
DEEPEST = 14


def build(file):
    subprocess.run(["g++", "-std=c++17", "-O3", "-march=native", "-mprefer-vector-width=512", "-ffast-math", "-fopenmp",
                    "-shared", "-fPIC", str(SOURCE), "-o", str(file)], check=True)
    return str(file)


def digest():
    return hashlib.sha256(SOURCE.read_bytes()).hexdigest()


def library(file, threads=4):
    lib = load(file)
    lib.use_threads(threads)
    p, i, d, n = ct.c_void_p, ct.c_int, ct.c_double, ct.c_int64
    lib.world.argtypes, lib.world.restype = [n, F64, F64, U8, i, F64, F64, d, d, d, d, d, d, d], p
    for name, args in dict(discard=[p], attract=[p, p], deposit=[p, i, F64], gather=[p, i, F64], kick=[p, d],
                           cycle=[p, d, d, d, I64], state=[p, p, p, p, p], effort=[p, I64]).items():
        getattr(lib, name).argtypes, getattr(lib, name).restype = args, None
    return lib


class World:
    """Particles in a periodic box.

    x, u : positions [comoving Mpc] and a v / H0 [Mpc], (3, particles)
    kind : number of the kind of each particle
    mass : share of all matter that one particle of each kind has
    soft : softening of each kind [comoving Mpc], as the length of a Plummer sphere that is as
        deep. From three times this distance on, the force is that of a point
    om : share of matter in the critical density today, the rest is a cosmological constant
    mesh : nodes along each side. split : width of the smooth part in cells. cut : distance in
        units of the split beyond which the near part is left out (0.04% of the force at 6)
    open : error of a cell that is allowed, as a share of the force on the particle, if all of
        the cell's mass lay on one side at its rim
    eta : steps are sqrt(2 eta soft / acceleration)
    again : a new tree after this many forces per particle, between that the old one is adapted
    """

    def __init__(self, lib, x, u, kind, mass, soft, om, *, length=td.LENGTH, mesh=256, split=1.25, cut=6.0, open=0.01,
                 widest=0.7, eta=0.025, again=0.5, threads=4):
        self.lib, self.om, self.length, self.mesh, self.again, self.threads = lib, om, length, mesh, again, threads
        self.count = x.shape[1]
        self.split = split * length / mesh
        # a share m of the matter pulls with 3/2 om m L^3 / (4 pi r^2)
        self.unit = 1.5 * om * length ** 3 / (4.0 * math.pi)
        self.mass, self.soft = np.asarray(mass, float), np.asarray(soft, float)
        self.kind = np.ascontiguousarray(kind, dtype=np.uint8)
        total = float(np.bincount(self.kind, minlength=len(self.mass)) @ self.mass)
        if abs(total - 1.0) > 1e-9:
            raise ValueError(f"the particles hold {total} of the matter")
        self.w = lib.world(self.count, np.ascontiguousarray(x, dtype=float), np.ascontiguousarray(u, dtype=float), self.kind,
                           len(self.mass), self.mass * self.unit, 3.0 * self.soft, length, om, self.split,
                           cut * self.split, open, widest, eta)
        self.rungs = np.zeros(DEEPEST + 1, np.int64)
        i = td.numbers(mesh)
        k = [2.0 * math.pi / length * v.astype(float) for v in i]
        k2 = k[0] ** 2 + k[1] ** 2 + k[2] ** 2
        k2[0, 0, 0] = np.inf
        # both the spreading of the particles over nodes and the way back blur with sinc^3
        blur = np.sinc(i[0] / mesh) * np.sinc(i[1] / mesh) * np.sinc(i[2] / mesh)
        self._green = np.exp(-k2 * self.split ** 2) / k2 / blur ** 6
        for v in k:
            v[np.abs(v) >= math.pi * mesh / length * (1.0 - 1e-9)] = 0.0
        self._k = k

    def __del__(self):
        if getattr(self, "w", None):
            self.lib.discard(self.w)
            self.w = None

    def _transform(self):
        d = np.empty((self.mesh,) * 3)
        self.lib.deposit(self.w, self.mesh, d)
        d *= self.mesh ** 3 / self.unit
        return fft.rfftn(d, workers=self.threads, overwrite_x=True)

    def far(self):
        """The smooth part of the force from the mesh."""
        c = self._transform()
        c *= 1.5 * self.om * self._green
        field = np.empty((3,) + (self.mesh,) * 3)
        for i in range(3):
            field[i] = fft.irfftn(1j * self._k[i] * c, s=(self.mesh,) * 3, workers=self.threads, overwrite_x=True)
        self.lib.gather(self.w, self.mesh, field)

    def near(self):
        self.lib.attract(self.w, None)

    def forces(self):
        """(near part, far part) of the force of all particles [Mpc]."""
        self.far()
        self.near()
        near, far = np.empty((2, 3, self.count))
        self.lib.state(self.w, None, None, near.ctypes.data, far.ctypes.data)
        return near, far

    def energy(self, a):
        """(kinetic, potential) energy per unit mass in (Mpc H0)^2, as in today.run."""
        phi, m = np.empty(self.count), self.mass[self.kind]
        self.lib.attract(self.w, phi.ctypes.data)
        # without the pull of a particle on itself, whose cloud is as deep as a Plummer sphere,
        # and less that of the same matter spread evenly
        near = float(m @ (phi + self.unit * m / self.soft[self.kind])) + 1.5 * self.om * self.split ** 2
        twice = np.full(self.mesh // 2 + 1, 2.0)
        twice[0] = twice[-1] = 1.0
        far = float(np.einsum("ijk,ijk,k->", np.abs(self._transform()) ** 2, self._green, twice)) / self.mesh ** 6
        _, u = self.state()
        return 0.5 * float(m @ np.einsum("ij,ij->j", u, u)) / a ** 2, 0.5 * (near - 1.5 * self.om * far) / a

    def state(self):
        """(x, u) in the order in which the particles were given."""
        x, u = np.empty((2, 3, self.count))
        self.lib.state(self.w, x.ctypes.data, u.ctypes.data, None, None)
        return x, u

    def effort(self):
        out = np.zeros(5, np.int64)
        self.lib.effort(self.w, out)
        return dict(zip(("trees", "steps", "forces", "pairs", "cells"), (int(v) for v in out)))

    def _kick(self, left, right):
        x, w = np.polynomial.legendre.leggauss(8)
        a = np.exp(0.5 * (math.log(right / left) * x + math.log(left * right)))
        return 0.5 * math.log(right / left) * float(np.sum(w / (a * np.sqrt(self.om / a ** 3 + 1.0 - self.om))))

    def march(self, epochs, step=td.STEP, look=None, tell=None):
        """From epochs[0] to epochs[-1], scale factors, with steps of the mesh of at most `step`
        in ln a. look(a, self) is called at each epoch, tell(a, self) after each step."""
        a, at = td.nodes(epochs, step)
        self.far()
        self.near()
        if look:
            look(float(a[0]), self)
        for i, (left, right) in enumerate(zip(a, a[1:]), 1):
            half = math.sqrt(left * right)
            self.lib.kick(self.w, self._kick(left, half))
            self.lib.cycle(self.w, left, right, self.again, self.rungs)
            self.far()
            self.lib.kick(self.w, self._kick(half, right))
            if tell:
                tell(float(right), self)
            if look and i in at:
                look(float(right), self)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("library", type=Path)
    print(build(p.parse_args().library))
