"""RAMSES with particles alone, on a mesh that refines itself where they gather.

prepare() of interface.py writes the runs with gas on a fixed mesh. Here all matter is
particles, and a cell with more than eight of them is split, level by level, so that halos
are resolved. today_check.py compares the halos and the clustering with those
of the project's own fixed mesh, from the same start.
"""
import json
import math
from pathlib import Path
import struct

import numpy as np

from .interface import _number, _real, grafic, records, sha

PER_CELL = 8                                 # more particles than this split a cell


def prepare(folder, x, u, n, length, bg, epochs, *, levels=6, whole=1, courant=0.8):
    """Write a run.

    x, u : (3, n^3) positions [Mpc] and a v / H0 [Mpc] of particles that began on a lattice,
        in its order
    bg : a flat background of matter and a cosmological constant
    epochs : scale factors, the first is that of x and u, the others are written out
    levels : how often a cell of the lattice may be halved
    whole : how often all of them are, from the start. With 0 the waves of a few cells grow too
        slowly until the mesh refines itself
    """
    level = int(math.log2(n))
    a0, h0, om = epochs[0], bg.params.H0, bg.Omega_b + bg.Omega_cdm
    if n != 2 ** level or x.shape != (3, n ** 3) or u.shape != x.shape:
        raise ValueError("Expected n^3 particles with n a power of two")
    if not np.isclose(bg.E(a0) ** 2, om / a0 ** 3 + 1.0 - om, rtol=1e-10, atol=0):
        raise ValueError("RAMSES knows matter and a cosmological constant alone")
    if not 0 < whole < levels:
        raise ValueError("Halve all cells at least once, and fewer times than some of them")
    folder = Path(folder)
    (folder / "ic").mkdir(parents=True, exist_ok=False)
    header = struct.pack("<3i8f", n, n, n, length / n, 0, 0, 0, a0, om, 1.0 - om, h0)
    for j, label in enumerate("xyz"):
        q = np.arange(n).reshape([n if i == j else 1 for i in range(3)]) * length / n
        d = (x[j].reshape((n,) * 3) - q + 0.5 * length) % length - 0.5 * length
        grafic(folder / "ic" / f"ic_velc{label}", header, u[j].reshape((n,) * 3) * h0 / a0)
        grafic(folder / "ic" / f"ic_posc{label}", header, d * (h0 / 100.0))
    text = f"""&RUN_PARAMS
cosmo=.true.
pic=.true.
poisson=.true.
hydro=.false.
nrestart=0
ncontrol=10
nsubcycle={whole + 1}*1,{levels - whole}*2
nstepmax=100000
/
&OUTPUT_PARAMS
noutput={len(epochs) - 1}
aout={','.join(format(a, '.16g') for a in epochs[1:])}
exact_output_time=.true.
/
&INIT_PARAMS
filetype='grafic'
initfile(1)='ic'
omega_b=0
/
&AMR_PARAMS
levelmin={level}
levelmax={level + levels}
ngridtot={(8 ** whole * n ** 3) // 7 + n ** 3 + 10000}
nparttot={n ** 3 + 5000}
nexpand=1
/
&REFINE_PARAMS
m_refine={whole}*0.,{levels - whole}*{PER_CELL}.
/
&HYDRO_PARAMS
courant_factor={courant}
/
&POISSON_PARAMS
epsilon=1.d-7
/
"""
    (folder / "params.nml").write_text(text, encoding="ascii", newline="\n")
    manifest = {p.relative_to(folder).as_posix(): sha(p) for p in [folder / "params.nml", *sorted((folder / "ic").iterdir())]}
    (folder / "input.json").write_text(json.dumps(manifest, indent=2), encoding="utf8")


def particles(folder, length, n):
    """(a, positions [Mpc], a v / H0 [Mpc]) of an output of such a run."""
    folder = Path(folder)
    name = folder.name.split("_")[-1]
    info = {}
    for line in (folder / f"info_{name}.txt").read_text(encoding="ascii").splitlines():
        if line.startswith("ordering"):
            break
        if "=" in line:
            k, v = line.split("=")
            info[k.strip()] = float(v)
    part = list(records(folder / f"part_{name}.out00001"))
    count = n ** 3
    if [_number(q) for q in part[:3]] != [1, 3, count] or not np.allclose(_real(part[14], count) * count, 1.0, rtol=2e-7, atol=0):
        raise ValueError("Expected particles of one mass that hold all matter")
    x = np.stack([_real(r, count) for r in part[8:11]])
    u = np.stack([_real(r, count) for r in part[11:14]]) * length
    return info["aexp"], (x * length - 0.5 * length / n) % length, u
