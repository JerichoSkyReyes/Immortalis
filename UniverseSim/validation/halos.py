"""Halos in a box of particles: groups of friends, and spheres of a given mean density.

The heavy loops are in halos.cpp. `python -m validation.halos PATH` compiles them with
g++. Without them SciPy finds the groups, which is meant for small boxes.

  Halos     groups whose members have a neighbour within 0.2 of the mean distance between
            particles, as published counts of halos define them: members, centre of mass,
            mean velocity and densest place
  spheres   mass and radius of spheres around the centres with 200 times the mean density
  deposit   what the particles carry, on a mesh
"""
import argparse
import ctypes as ct
import hashlib
from pathlib import Path
import subprocess

import numpy as np

from immortalis.particles import _stencil

LINK = 0.2                                   # of the mean distance between particles
CELLS = 1.5                                  # cells for each particle, both along a side
F32 = np.ctypeslib.ndpointer(dtype=np.float32, flags="C_CONTIGUOUS")
F64 = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
I64 = np.ctypeslib.ndpointer(dtype=np.int64, flags="C_CONTIGUOUS")
SOURCE = Path(__file__).with_name("halos.cpp")


def build(file):
    subprocess.run(["g++", "-std=c++17", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(SOURCE),
                    "-o", str(file)], check=True)
    return str(file)


def library(file, threads=1):
    lib = ct.CDLL(str(Path(file).resolve(strict=True)))
    lib.use_threads(threads)
    lib.groups.argtypes = [F32, ct.c_int64, ct.c_double, ct.c_double, ct.c_double, I64]
    lib.spheres.argtypes = [F32, ct.c_int64, ct.c_double, ct.c_int, F64, ct.c_int64, ct.c_double, ct.c_double, F64]
    lib.deposit.argtypes = [F64, F64, ct.c_int64, ct.c_int, ct.c_double, ct.c_int, F64]
    lib.deposit.restype = None
    return lib


def _labels(x, length, link, lib):
    count = x.shape[1]
    if lib is None:
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        from scipy.spatial import cKDTree
        pairs = cKDTree(np.mod(x.T.astype(float), length), boxsize=length).query_pairs(link, output_type="ndarray")
        graph = coo_matrix((np.ones(len(pairs), bool), pairs.T), shape=(count, count))
        return connected_components(graph, directed=False)[1]
    label = np.empty(count, np.int64)
    if lib.groups(x, count, length, link, CELLS, label):
        raise ValueError("too few cells for the linking length")
    return label


class Halos:
    """Groups with at least `least` members, the largest first.

    n : members, centre : (3, halos) in the units of the box, v : mean of the velocities
    member : halo of each particle, -1 outside
    """

    def __init__(self, x, length, u=None, *, link=LINK, least=20, lib=None):
        x = np.ascontiguousarray(np.mod(x, length), dtype=np.float32)
        x[x >= length] = 0.0
        count = x.shape[1]
        label = _labels(x, length, link * length / count ** (1.0 / 3.0), lib)
        n = np.bincount(label)
        big = np.flatnonzero(n >= least)
        big = big[np.argsort(-n[big], kind="stable")]
        rank = np.full(len(n), -1, np.int64)
        rank[big] = np.arange(len(big))
        self.member, self.n, self.length = rank[label], n[big], length
        inside = np.flatnonzero(self.member >= 0)
        who = self.member[inside]
        first = np.zeros(len(big), np.int64)
        first[who[::-1]] = inside[::-1]                            # one member of each, to measure from
        near = lambda d: d - length * np.round(d / length)
        mean = lambda q: np.bincount(who, weights=q, minlength=len(big)) / self.n
        self.centre = np.array([(x[d, first] + mean(near(x[d, inside].astype(float) - x[d, first][who]))) % length
                                for d in range(3)])
        self.v = None if u is None else np.array([mean(c[inside]) for c in u])

    def peaks(self, x, least=100, stop=30):
        """Centres of the densest parts of the halos with at least `least` members, from
        spheres that shrink around their members until fewer than `stop` are left."""
        many, L = int(np.count_nonzero(self.n >= least)), self.length
        inside = np.flatnonzero((self.member >= 0) & (self.member < many))
        who, at = self.member[inside], self.centre[:, :many].copy()
        q = np.array([c[inside] for c in x], dtype=np.float32)
        near = lambda d: d - L * np.round(d / L)
        far = np.zeros(many)
        np.maximum.at(far, who, sum(near(q[d] - at[d, who]) ** 2 for d in range(3)))
        radius, going = np.sqrt(far), np.ones(many, bool)
        while going.any():
            radius *= 0.8
            keep = going[who]
            q, who = q[:, keep], who[keep]
            step = np.array([near(q[d] - at[d, who]) for d in range(3)])
            inner = step[0] ** 2 + step[1] ** 2 + step[2] ** 2 < radius[who] ** 2
            left = np.bincount(who[inner], minlength=many)
            going &= left >= stop
            for d in range(3):
                move = np.bincount(who[inner], weights=step[d, inner], minlength=many) / np.maximum(left, 1)
                at[d] += np.where(going, move, 0.0)
        return at % L


def spheres(x, length, centre, lib, over=200.0, reach=6.0):
    """(radius, particles inside) of spheres around centres with `over` times the mean
    density of the box."""
    x = np.ascontiguousarray(np.mod(x, length), dtype=np.float32)
    x[x >= length] = 0.0
    out = np.empty((2, centre.shape[1]))
    if lib.spheres(x, x.shape[1], length, int(round(x.shape[1] ** (1.0 / 3.0))),
                   np.ascontiguousarray(centre, dtype=np.float64), centre.shape[1], over, reach, out):
        raise ValueError("invalid spheres")
    return out


def deposit(x, what, length, n, lib=None):
    """Sums at the nodes of a mesh of what the particles carry: (kinds, n, n, n)."""
    out = np.zeros((len(what), n, n, n))
    if lib is not None:
        lib.deposit(np.ascontiguousarray(x, dtype=float), np.ascontiguousarray(what, dtype=float), x.shape[1], len(what), length, n, out)
        return out
    for cell, w in _stencil(x, n, length):
        for o, q in zip(out, what):
            o += np.bincount(cell, weights=w * q, minlength=n ** 3).reshape((n,) * 3)
    return out


def digest():
    return hashlib.sha256(SOURCE.read_bytes()).hexdigest()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("library", type=Path)
    print(build(p.parse_args().library))
