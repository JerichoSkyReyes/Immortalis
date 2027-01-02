"""A galaxy in the middle of a halo, for the gravity of tree.py.

Runs of dark matter alone miss what the stars and the gas of a galaxy do to the small clumps that come near it: their
pull strips and breaks them. Here the galaxy is a body of fixed shape in the middle of the halo, whose mass and size
grow as measured. That is how Garrison-Kimmel et al. 2017 (arXiv:1701.03792) and Kelley et al. 2019 (arXiv:1811.12413)
did it, and they found that such runs keep nearly as many clumps as runs in which the galaxy forms by itself out of gas.

  PIECES   the stars and the gas of the Milky Way today as four simple disks
  Galaxy   its mass and its size through time, and its pull
  Held     the library of tree.py with the galaxy in the world, so that tree.World needs no change
  follow   a run that goes on with the galaxy from an epoch of a finished run without it

The loops are in galaxy.cpp, which brings tree.cpp with it. `python -m validation.galaxy PATH` compiles both.
"""
import argparse
import ctypes as ct
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess

import numpy as np

from . import milky_way as mw
from . import milky_way_sky as ms
from . import today as td
from . import today_check as tc
from . import tree

SOURCE = Path(__file__).with_name("galaxy.cpp")
# Disks of Miyamoto & Nagai 1975 as (share of the mass, width [kpc], height [kpc]). A negative one thins out the rim.
# Together they pull within 1% like the bulge and the four disks of Cautun et al. 2020 from 0.8 to 80 kpc
PIECES = ((0.0214, 0.0, 0.150), (0.1991, 0.150, 1.010), (1.0809, 4.880, 0.358), (-0.3014, 17.84, 1.602))
MASS = 6.212e10                              # suns in these five parts today
# growth of the stars of galaxies that weigh as much as the Milky Way today, as log10 of the mass over that of today at the
# redshift z: terms in z and z^2. Their size goes as this power of the mass (van Dokkum et al. 2013, arXiv:1304.2391,
# section 3 and 4; measured to z = 2.5)
GROWTH = (-0.045, -0.13)
WIDENS = 0.27
# the same of the disks that grow in the two runs with gas of Garrison-Kimmel et al. 2017 (table 2), which are later: redshift
# and share of the mass of today, the middle of the two
LATE = ((0.0, 1.0), (0.5, 0.483), (1.0, 0.207), (2.0, 0.0505), (3.0, 0.0123))
ROWS = 257


def measured(z):
    """Mass over that of today at the redshift z, as van Dokkum et al. 2013 measured it."""
    z = np.asarray(z, float)
    return 10.0 ** (GROWTH[0] * z + GROWTH[1] * z * z)


def late(z):
    """The same for the galaxies in the runs of Garrison-Kimmel et al. 2017."""
    at, share = np.array(LATE).T
    return np.exp(np.interp(z, at, np.log(share)))


class Galaxy:
    """Stars and gas in the middle of a halo.

    mass : suns today. growth : function of the redshift, the mass over that of today. wide : its lengths over those of
    the Milky Way. axis : direction across the disk"""

    def __init__(self, mass=MASS, growth=measured, wide=1.0, axis=(0.0, 0.0, 1.0), pieces=PIECES):
        self.today, self.growth, self.wide, self.pieces = mass, growth, wide, np.array(pieces, float)
        self.axis = np.array(axis, float) / np.linalg.norm(axis)

    def mass(self, a):
        """Suns at the scale factor a."""
        return self.today * self.growth(1.0 / np.asarray(a, float) - 1.0)

    def size(self, a):
        """Its lengths over those of the Milky Way today."""
        return self.wide * (self.mass(a) / self.today) ** WIDENS

    def pull(self, d, a=1.0, soft=0.0):
        """Pull (3, points) in (km/s)^2 / kpc on points d [kpc] from its centre, worked out here and not in galaxy.cpp."""
        d = np.asarray(d, float)
        up = self.axis @ d
        plane, size, out = d - np.outer(self.axis, up), float(self.size(a)), np.zeros_like(d)
        for share, wide, high in self.pieces:
            s = np.sqrt(up ** 2 + (high * size) ** 2 + soft ** 2)
            t = wide * size + s
            far = (plane ** 2).sum(axis=0) + t * t
            f = share / (far * np.sqrt(far))
            out -= f * plane + np.outer(self.axis, f * t / s * up)
        return ms.G * float(self.mass(a)) * out

    def rotation(self, r, a=1.0, soft=0.0):
        """Square of the speed of rotation in its plane at the radii r [kpc], (km/s)^2."""
        r = np.asarray(r, float)
        along = np.cross(self.axis, [1.0, 0.0, 0.0] if abs(self.axis[0]) < 0.9 else [0.0, 1.0, 0.0])
        along /= np.linalg.norm(along)
        return -r * (along @ self.pull(np.outer(along, r), a, soft))

    def within(self, r, a=1.0, soft=0.0):
        """Mass [suns] of a ball that pulls as strongly at the radii r [kpc], in the mean over all directions."""
        r = np.asarray(r, float)
        mu, w = np.polynomial.legendre.leggauss(32)
        out = np.zeros_like(r)
        for m, v in zip(mu, w):
            way = m * self.axis + math.sqrt(1.0 - m * m) * np.cross(self.axis, self._side())
            out -= 0.5 * v * r ** 2 * (way @ self.pull(np.outer(way, r), a, soft)) / ms.G
        return out

    def _side(self):
        e = np.eye(3)[int(np.argmin(np.abs(self.axis)))]
        side = np.cross(self.axis, e)
        return side / np.linalg.norm(side)


# -- in the world of tree.py ---------------------------------------------------------------------------------
def build(file):
    subprocess.run(["g++", "-std=c++17", "-O3", "-march=native", "-mprefer-vector-width=512", "-ffast-math", "-fopenmp",
                    "-shared", "-fPIC", str(SOURCE), "-o", str(file)], check=True)
    return str(file)


def digest():
    """Of galaxy.cpp and of tree.cpp, which it brings with it."""
    return hashlib.sha256(SOURCE.read_bytes() + tree.SOURCE.read_bytes()).hexdigest()


def library(file, threads=4):
    lib = tree.library(file, threads)
    p, i, d, n, F64 = ct.c_void_p, ct.c_int, ct.c_double, ct.c_int64, tree.F64
    lib.body.argtypes, lib.body.restype = [F64, F64, F64, i, F64, d, i, d, d, F64, F64], p
    for name, args in dict(forget=[p], where=[p, F64], feel=[p, d, n, F64, F64], hold=[p, p, d], gather_body=[p, p, i, F64],
                           kick_body=[p, d], cycle_with=[p, p, d, d, d, tree.I64]).items():
        getattr(lib, name).argtypes, getattr(lib, name).restype = args, None
    return lib


class Held:
    """A library of tree.py for a world with a galaxy in it. Every call that finds a force or uses one does so for
    the particles and for the galaxy.

    x, u : place [comoving Mpc] and a v / H0 [Mpc] of the galaxy at the scale factor a
    soft : softening [comoving Mpc], as the length of a Plummer sphere
    until : scale factor up to which its growth is tabulated. After that it keeps its mass and its comoving size
    file : its place at every step of the mesh is written there whenever the particles are read out"""

    def __init__(self, lib, galaxy, x, u, a, soft, bg, *, length=td.LENGTH, file=None, track=(), until=1.0):
        self.lib, self.a, self.file, self.track, self.moved = lib, a, file, [list(r) for r in track], False
        om, rows = bg.Omega_b + bg.Omega_cdm, np.linspace(math.log(a), math.log(until), ROWS)
        share = galaxy.mass(np.exp(rows)) / (tc.density_of(bg) * length ** 3)
        self.b = lib.body(np.array(x, float), np.array(u, float), np.array(galaxy.axis, float), len(galaxy.pieces),
                          galaxy.pieces.ravel().copy(), soft, ROWS, float(rows[0]), float(rows[1] - rows[0]),
                          share * 1.5 * om * length ** 3 / (4.0 * math.pi), 1e-3 * galaxy.size(np.exp(rows)) / np.exp(rows))
        if not self.track:
            self.note()

    def __del__(self):
        if getattr(self, "b", None):
            self.lib.forget(self.b)
            self.b = None

    def __getattr__(self, name):
        return getattr(self.__dict__["lib"], name)

    def where(self):
        """Its place, its speed and the near and the far part of the force on it, (4, 3)."""
        out = np.empty(12)
        self.lib.where(self.b, out)
        return out.reshape(4, 3)

    def note(self):
        x, u = self.where()[:2]
        self.track.append([float(self.a), *(float(v) for v in x % td.LENGTH), *(float(v) for v in u)])

    def attract(self, w, phi):
        self.lib.attract(w, phi)
        self.lib.hold(w, self.b, self.a)

    def gather(self, w, mesh, field):
        self.lib.gather(w, mesh, field)
        self.lib.gather_body(w, self.b, mesh, field)

    def kick(self, w, by):
        self.lib.kick(w, by)
        self.lib.kick_body(self.b, by)
        if self.moved:                                                # the second one of a step: place and speed are of one time again
            self.moved = False
            self.note()

    def cycle(self, w, a0, a1, again, rungs):
        self.lib.cycle_with(w, self.b, a0, a1, again, rungs)
        self.a, self.moved = a1, True

    def state(self, w, *out):
        self.lib.state(w, *out)
        if self.file:
            Path(self.file).write_text(json.dumps(self.track), encoding="utf8", newline="\n")


def follow(folder, other, number, place, epochs, bg, lib, galaxy, *, near=1.5, share=mw.SHARE, **options):
    """Go on with a galaxy from epoch `number` of the finished run in the folder `other`, which has none. The new folder
    is a whole run for milky_way.Run: what came before is linked, not copied. A run that was stopped goes on.

    place : the middle of the halo then. near : the galaxy begins with the mean speed of the matter within so many kpc
    galaxy : None for a run that only begins again. epochs : scale factors of all epochs after the start, as in milky_way.follow. They may
    lead beyond today. The galaxy then grows on by the same formula"""
    folder, other = Path(folder), Path(other)
    folder.mkdir(parents=True, exist_ok=True)
    for i in [None, *range(number + 1)]:
        name = "start.npz" if i is None else f"{i:03d}.npz"
        if not (folder / name).exists():
            try:
                (folder / name).hardlink_to(other / name)
            except OSError:
                shutil.copyfile(other / name, folder / name)
    with np.load(folder / f"{number:03d}.npz") as f:
        a, x, u = float(f["a"]), f["x"].astype(float), f["u"].astype(float)
    if not (folder / "state.npz").exists():
        np.savez(folder / "state.npz", number=number, x=x, u=u)
        (folder / "log.json").write_text(json.dumps(json.loads((other / "log.json").read_text(encoding="utf8"))[:number + 1]),
                                         encoding="utf8", newline="\n")
    if galaxy is None:
        return mw.follow(folder, epochs, bg, lib, share=share, **options)
    with np.load(folder / "start.npz") as f:
        light, soft = f["kind"] == int(f["high"]) - int(f["low"]), td.LENGTH / 2 ** int(f["high"]) / share
    file, track = folder / "galaxy.json", []
    with np.load(folder / "state.npz") as f:
        at = int(f["number"])
    if at > number:                                                   # a run that was stopped
        with np.load(folder / f"{at:03d}.npz") as f:
            a = float(f["a"])
        track = [r for r in json.loads(file.read_text(encoding="utf8")) if r[0] < a * (1.0 + 1e-9)]
        if abs(track[-1][0] / a - 1.0) > 1e-9:
            raise ValueError(f"{file} does not say where the galaxy was")
        begin = track[-1][1:4], track[-1][4:7]
    else:
        middle = mw.heart(x[:, light], place, 3e-3 * near / a)
        who = ((mw.near(x - middle[:, None])) ** 2).sum(axis=0) < (1e-3 * near / a) ** 2
        begin = middle, u[:, who].mean(axis=1)
    held = Held(lib, galaxy, *begin, a, soft, bg, file=file, track=track, until=max(1.0, float(epochs[-1])))
    return mw.follow(folder, epochs, bg, held, share=share, **options)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("library", type=Path)
    print(build(p.parse_args().library))
