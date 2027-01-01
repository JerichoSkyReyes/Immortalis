"""RAMSES with nested particles around one halo, on several processes.

prepare   writes the layers of validation/zoom.py as nested GRAFIC files with a map of the
          cells to split, and the parameters
follow    runs RAMSES and hands over every output as soon as it is complete
output    reads the particles of an output that several processes wrote

The mesh follows the lightest particles alone. Where they are, a cell of their lattice is
halved from the start, and after that every cell with more than eight of them.
"""
import json
from pathlib import Path
import struct
import subprocess
import time

import numpy as np

from .. import today as td
from .interface import _record, records, sha

PER_CELL = 8                                 # more particles than this split a cell
MISSING = 0.5                                # a mean cell of the finest lattice is split down to this share of its particles


def _write(path, header, field, kind="<f4"):
    with open(path, "xb") as f:
        _record(f, header)
        for plane in field.transpose(2, 1, 0):
            _record(f, plane.astype(kind).tobytes())


def prepare(folder, layers, begin, bg, a, epochs, *, levels=6, courant=0.8, processes=4, room=8.0, per_cell=PER_CELL,
            epsilon=1e-5):
    """Write a run.

    layers : validation.zoom.Layers
    begin : begin(l) gives (displacement [Mpc], a v / H0 [Mpc]) of the particles in the block of
        the lattice l
    bg : background whose matter RAMSES moves, with a cosmological constant for the rest
    a, epochs : scale factors of the start and of the outputs. The first output is the start itself
    levels : how often a cell of the finest lattice may be halved
    room : memory for this many times the cells and particles of the start
    epsilon : what the solver for the gravity may leave over
    """
    folder = Path(folder)
    low, high = layers.low, layers.high
    h0, om = bg.params.H0, bg.Omega_b + bg.Omega_cdm
    (folder / "ic").mkdir(parents=True, exist_ok=False)
    first, blocks = 1, []
    for l in range(low, high + 1):
        corner, shape = layers.frame[l]
        size = td.LENGTH / 2 ** l
        header = struct.pack("<3i8f", *(int(v) for v in shape), size, *(float(c * size) for c in corner), a, om, 1.0 - om, h0)
        where = folder / "ic" / f"l{l}"
        where.mkdir()
        x, u = begin(l)
        if x.shape != (3, *shape) or u.shape != x.shape:
            raise ValueError("the particles do not fit the block")
        for j, label in enumerate("xyz"):
            _write(where / f"ic_velc{label}", header, u[j] * h0 / a)
            _write(where / f"ic_posc{label}", header, x[j] * (h0 / 100.0))
        count = int(np.prod(shape))
        ids = first + np.arange(count).reshape(shape)
        if first + count > 2 ** 31:
            raise ValueError("too many particles to number")
        _write(where / "ic_particle_ids", header, ids, "<i4")
        _write(where / "ic_refmap", header, layers.map(l))
        blocks.append(dict(level=l, corner=[int(v) for v in corner], shape=[int(v) for v in shape], first=first))
        first += count
    many = layers.particles()
    fine = high - low + 1
    grids = sum(8 ** l for l in range(low)) + sum(np.count_nonzero(m) for _, m in layers.split.values()) + many[high]
    counts = [0.1] * (high - low - 1) + [8 * MISSING, MISSING] + [per_cell] * levels
    text = f"""&RUN_PARAMS
cosmo=.true.
pic=.true.
poisson=.true.
hydro=.false.
nrestart=0
nremap=10
ncontrol=10
nsubcycle={fine}*1,{levels}*2
nstepmax=1000000
/
&OUTPUT_PARAMS
noutput={len(epochs)}
aout={','.join(format(v, '.16g') for v in epochs)}
exact_output_time=.true.
/
&INIT_PARAMS
filetype='grafic'
{chr(10).join(f"initfile({i + 1})='ic/l{l}'" for i, l in enumerate(range(low, high + 1)))}
omega_b=0
/
&AMR_PARAMS
levelmin={low}
levelmax={high + levels}
ngridtot={int(room * grids) + 40000 * processes}
nparttot={int(room * sum(many.values())) + 40000 * processes}
nexpand=1
/
&REFINE_PARAMS
m_refine={','.join(f'{v:g}' for v in counts)}
ivar_refine=0
mass_cut_refine={2.0 * 0.125 ** high:.6e}
/
&HYDRO_PARAMS
courant_factor={courant}
/
&POISSON_PARAMS
epsilon={epsilon:g}
/
"""
    (folder / "params.nml").write_text(text, encoding="ascii", newline="\n")
    about = dict(low=low, high=high, levels=levels, shift=[int(v) for v in layers.shift], blocks=blocks, a=a,
                 epochs=[a, *(float(v) for v in epochs)], particles={str(l): n for l, n in many.items()})
    (folder / "layers.json").write_text(json.dumps(about, indent=1), encoding="utf8", newline="\n")
    manifest = {p.relative_to(folder).as_posix(): sha(p) for p in
                [folder / "params.nml", folder / "layers.json", *sorted(q for q in (folder / "ic").rglob("*") if q.is_file())]}
    (folder / "input.json").write_text(json.dumps(manifest, indent=1), encoding="utf8", newline="\n")
    return about


def follow(executable, folder, processes=4, each=None, wait=2.0):
    """Run RAMSES. each(folder of the output, number) is called for every complete output."""
    folder, exe = Path(folder), Path(executable).resolve(strict=True)
    about = json.loads((folder / "layers.json").read_text(encoding="utf8"))
    command = [str(exe), "params.nml"]
    if processes > 1:
        command = ["mpirun", "--allow-run-as-root", "--bind-to", "none", "-np", str(processes)] + command
    done, many = 0, len(about["epochs"])
    begun = time.time()
    with (folder / "ramses.log").open("xb") as log:
        process = subprocess.Popen(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT)
        try:
            while True:
                over = process.poll() is not None
                # an output is complete when the next one exists or the run is over
                while done < many and (folder / f"output_{done + 1:05d}").exists() and (
                        over or (folder / f"output_{done + 2:05d}").exists()):
                    done += 1
                    if each:
                        each(folder / f"output_{done:05d}", done)
                if over:
                    break
                time.sleep(wait)
        finally:
            if process.poll() is None:
                process.terminate()
    text = (folder / "ramses.log").read_text(errors="replace")
    if process.returncode or "Run completed" not in text or done < many:
        raise RuntimeError(f"RAMSES exit {process.returncode}, {done} of {many} outputs\n{text[-1500:]}")
    (folder / "exe.sha256").write_text(sha(exe), encoding="ascii")
    return round(time.time() - begun)


def header(folder):
    """The numbers of the info file of an output."""
    folder, info = Path(folder), {}
    for line in (folder / f"info_{folder.name.split('_')[-1]}.txt").read_text(encoding="ascii").splitlines():
        if line.startswith("ordering"):
            break
        if "=" in line:
            k, v = line.split("=")
            info[k.strip()] = float(v)
    return info


def output(folder, finest=True):
    """(a, x, v, number) of the particles of an output, those of the finest lattice alone or
    with all others and their lattice as a fifth entry. x [comoving Mpc] in the moved box, v is
    a v / H0 [Mpc]."""
    folder = Path(folder)
    name, info = folder.name.split("_")[-1], header(folder)
    about = json.loads((folder.parent / "layers.json").read_text(encoding="utf8"))
    parts = []
    for p in range(1, int(info["ncpu"]) + 1):
        r = list(records(folder / f"part_{name}.out{p:05d}"))
        count = struct.unpack("<i", r[2])[0]
        real = lambda q: np.frombuffer(q, "<f8", count)
        level = np.rint(-np.log2(real(r[14])) / 3.0).astype(np.int8)
        keep = level == about["high"] if finest else np.ones(count, bool)
        parts.append((np.stack([real(q)[keep] for q in r[8:11]]), np.stack([real(q)[keep] for q in r[11:14]]),
                      np.frombuffer(r[15], "<i4", count)[keep], level[keep]))
    x, v, number, level = (np.concatenate(q, axis=-1) for q in zip(*parts))
    if not np.isfinite(x).all() or not np.isfinite(v).all() or len(np.unique(number)) != len(number):
        raise ValueError("particles are damaged or doubled")
    out = info["aexp"], x * td.LENGTH, v * td.LENGTH, number
    return out if finest else (*out, level)


def cells(about, number, level):
    """Cells of the lattice `level` in the moved box where the particles with these numbers began."""
    b = next(b for b in about["blocks"] if b["level"] == level)
    return np.array(np.unravel_index(number - b["first"], b["shape"])) + np.array(b["corner"])[:, None]
