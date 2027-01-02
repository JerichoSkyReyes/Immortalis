"""Small clumps inside a large one: what the halos that fell into a halo have left.

The heavy loops are in clumps.cpp. `python -m validation.clumps PATH` compiles them with
g++, together with tree.cpp.

  friends   groups of particles in open space, each closer than a linking length to another
  picture   mass along the line of sight, each particle as wide as the space between its neighbours
  Clumps    the parts of a group that are denser than what is around them and are held
            together by their own gravity, as SUBFIND counts them (Springel et al. 2001,
            MNRAS 328, 726), with their places, speeds and rotation curves
"""
import argparse
import ctypes as ct
import hashlib
from pathlib import Path
import subprocess

import numpy as np

from immortalis.native import load

F32 = np.ctypeslib.ndpointer(dtype=np.float32, flags="C_CONTIGUOUS")
F64 = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
I32 = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
SOURCE = Path(__file__).with_name("clumps.cpp")
G = 4.30091e-9                               # Mpc (km/s)^2 / solar mass
DENSE, LINK, LEAST = 64, 20, 20


def build(file):
    subprocess.run(["g++", "-std=c++17", "-O3", "-march=native", "-mprefer-vector-width=512", "-ffast-math", "-fopenmp",
                    "-shared", "-fPIC", str(SOURCE), "-o", str(file)], check=True)
    return str(file)


def digest():
    return hashlib.sha256(SOURCE.read_bytes() + SOURCE.with_name("tree.cpp").read_bytes()).hexdigest()


def library(file, threads=4):
    lib = load(file)
    lib.use_threads(threads)
    i, d, n = ct.c_int, ct.c_double, ct.c_int64
    lib.clumps.argtypes = [n, F64, F64, d, d, d, i, i, i, F64, I32, F64, i, F64]
    lib.clumps.restype = i
    lib.widths.argtypes, lib.widths.restype = [n, F64, i, F64], None
    lib.paint.argtypes, lib.paint.restype = [n, F64, F64, F64, F64, i, F64], None
    return lib


def widths(x, lib, near=48):
    """Distance of each particle, x (3, n), to its neighbour number `near`."""
    h = np.empty(x.shape[1])
    lib.widths(x.shape[1], np.ascontiguousarray(x.T, dtype=float), near, h)
    return h


def picture(x, h, mass, half, deep, pixels, lib):
    """Mass per area of a square that is 2 half wide, along the third axis of x through a slice
    that is 2 deep thick: [column][row], the middle at x = 0."""
    who = np.flatnonzero((np.abs(x[2]) < deep) & (np.abs(x[0]) < half + h) & (np.abs(x[1]) < half + h))
    out, cell = np.zeros((pixels, pixels)), 2.0 * half / pixels
    m = np.broadcast_to(mass, h.shape)[who]
    lib.paint(len(who), *(np.ascontiguousarray(q, dtype=float) for q in ((x[0, who] + half) / cell, (x[1, who] + half) / cell, h[who] / cell, m)),
              pixels, out)
    return out / cell ** 2


def friends(x, link, halos):
    """Number of the group of each particle, the largest group 0. x (3, n) in open space;
    halos is the library of validation/halos.py"""
    low = x.min(axis=1)
    side = float((x.max(axis=1) - low).max()) + 4.0 * link
    y = np.ascontiguousarray(x - low[:, None] + link, dtype=np.float32)
    label = np.empty(x.shape[1], np.int64)
    if halos.groups(y, x.shape[1], side, link, 1.5, label):
        raise ValueError("too few cells for the linking length")
    _, label, n = np.unique(label, return_inverse=True, return_counts=True)
    rank = np.empty(len(n), np.int64)
    rank[np.argsort(-n, kind="stable")] = np.arange(len(n))
    return rank[label]


class Clumps:
    """Clumps among the particles of one group, the largest first.

    x, v : positions [Mpc] and velocities [km/s] in a frame at rest, (3, particles), at one time.
        Lengths are real ones, not comoving
    hubble : expansion [km/s/Mpc], mass : of one particle [solar masses], soft : softening [Mpc]
        as the length of a Plummer sphere

    n : members, centre : place of the lowest potential, v : mean velocity of the deeper half
    owner : clump of each particle, -1 for none. energy : (km/s)^2, inside its clump
    top, at : highest rotation speed [km/s] and its radius [Mpc]. half : radius of half the mass
    """

    def __init__(self, x, v, hubble, mass, soft, lib, *, dense=DENSE, link=LINK, least=LEAST, most=200000):
        n = x.shape[1]
        self.mass, self.rho, self.energy = mass, np.empty(n), np.empty(n)
        owner, out = np.empty(n, np.int32), np.zeros((most, 8))
        many = lib.clumps(n, np.ascontiguousarray(x.T, dtype=float), np.ascontiguousarray(v.T, dtype=float), hubble, G * mass,
                          soft, dense, link, least, self.rho, owner, self.energy, most, out)
        if many > most:
            raise ValueError("too many clumps")
        out = out[:many]
        o = np.argsort(-out[:, 0], kind="stable")
        rank = np.full(many + 1, -1, np.int64)
        rank[o] = np.arange(many)
        self.owner = rank[owner]
        self.n, self.centre, self.v = out[o, 0].astype(np.int64), out[o, 1:4].T, out[o, 4:7].T
        self.top, self.at, self.half = np.zeros((3, many))
        inside = np.flatnonzero(self.owner >= 0)
        inside = inside[np.argsort(self.owner[inside], kind="stable")]
        end = np.cumsum(self.n)
        for k, part in enumerate(inside[e - m:e] for e, m in zip(end, self.n)):
            r = np.sort(np.sqrt(sum((x[d, part] - self.centre[d, k]) ** 2 for d in range(3))))
            c = G * mass * np.arange(1, len(r) + 1) / np.maximum(r, 1e-12)
            c[:min(9, len(r) - 1)] = 0.0                 # the first few say little
            j = int(np.argmax(c))
            self.top[k], self.at[k], self.half[k] = np.sqrt(c[j]), r[j], r[(len(r) - 1) // 2]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("library", type=Path)
    print(build(p.parse_args().library))
