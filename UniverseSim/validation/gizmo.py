"""A start of milky_way.begin carried on by the public code GIZMO (Hopkins 2015, arXiv:1409.7395). Its gravity
descends from that of GADGET, with which many published halos were run. To build it:

    git clone --branch FIRE3_production_runs_Sept2021code https://bitbucket.org/phopkins/gizmo-public.git SOURCE
    git -C SOURCE checkout 7182434ce2b0266f2941e28befad3dcdaa914091
    python -m validation.gizmo SOURCE PROGRAM

It needs mpicc, the GNU Scientific Library and FFTW 3 with MPI.

prepare   writes the particles of a start and the parameters
follow    runs GIZMO
collect   writes its outputs as milky_way.follow does, so that milky_way.Run reads them
"""
import argparse
import json
import math
from pathlib import Path
import re
import shutil
import struct
import subprocess
import time

import numpy as np

from . import today as td
from . import today_check as tc
from . import today_sky as ts

REVISION = "7182434ce2b0266f2941e28befad3dcdaa914091"
CONFIG = ("BOX_PERIODIC", "PMGRID=256", "USE_FFTW3", "DOUBLEPRECISION_FFTW", "MULTIPLEDOMAINS=16", "INPUT_IN_DOUBLEPRECISION",
          "OUTPUT_IN_DOUBLEPRECISION", "IO_DISABLE_HDF5", "LONGIDS", "DEVELOPER_MODE")
FLAGS = "-O3 -march=native -fcommon -w"
# as published, it writes velocities of up to half a step later than the places next to them. The lines that bring both
# to one time are there, but switched off
OFF, ON = ("#if {}\n                    for(k=0;k<3;k++) {{fp[k] = (MyOutputFloat) (P[pindex].Vel[k] * sqrt(All.cf_a3inv));}}".format(v) for v in (1, 0))
KINDS = 5                                    # types of particles other than gas. Each has one softening
BEYOND = 1.0005                              # ends so much later than the last output, which is then like the others
MASS = 1e10                                  # suns / h, its unit. The others are Mpc / h and km/s


def build(source, program):
    """Compile a clone of GIZMO."""
    source, program = Path(source).resolve(), Path(program).resolve()
    at = subprocess.run(["git", "-C", str(source), "rev-parse", "HEAD"], check=True, capture_output=True, text=True).stdout.strip()
    if at != REVISION:
        raise ValueError(f"{source} is at {at}, not at {REVISION}")
    text = (source / "io.c").read_text(encoding="latin-1")
    if text.count(OFF) + text.count(ON) != 1:
        raise ValueError("io.c of GIZMO is not as expected")
    (source / "io.c").write_text(text.replace(OFF, ON), encoding="latin-1", newline="\n")
    (source / "Config.sh").write_text("\n".join(CONFIG) + "\n", encoding="ascii", newline="\n")
    empty = [f"{n}=" for n in ("GSL_INCL", "GSL_LIBS", "FFTW_INCL", "FFTW_LIBS", "HDF5INCL", "HDF5LIB", "MPICHLIB")]
    subprocess.run(["make", "-j4", "CONFIG=Config.sh", f"EXEC={program}", "SYSTYPE=none", "CC=mpicc", "CXX=mpicxx", "FC=mpif90",
                    f"OPTIMIZE={FLAGS}", *empty], cwd=source, check=True, stdout=subprocess.DEVNULL)
    return program


def _write(path, blocks):
    with open(path, "xb") as f:
        for label, data in blocks:
            for part in (struct.pack("<4sI", label.ljust(4).encode("ascii"), len(data) + 8), data):
                size = struct.pack("<I", len(part))
                f.write(size + part + size)


def read(path):
    """(a, x [Mpc], a v / H0 [Mpc], mass [suns]) of all particles of a start or an output, in the order of the start."""
    parts, raw, at = {}, Path(path).read_bytes(), 0
    while at < len(raw):
        size = struct.unpack_from("<I", raw, at + 16)[0]
        parts[raw[at + 4:at + 8].decode("ascii").strip()] = memoryview(raw)[at + 20:at + 20 + size]
        at += 24 + size
    a, h = (struct.unpack_from("<d", parts["HEAD"], n)[0] for n in (72, 152))
    number = np.frombuffer(parts["ID"], "<u8")
    order = np.argsort(number)
    if not np.array_equal(number[order], np.arange(1, len(number) + 1)):
        raise ValueError(f"particles are lost or doubled in {path}")
    x, v = (np.frombuffer(parts[n], "<f8").reshape(-1, 3)[order].T for n in ("POS", "VEL"))
    return a, x / h, v * (a * math.sqrt(a) / (100.0 * h)), np.frombuffer(parts["MASS"], "<f8")[order] * MASS / h


def prepare(folder, start, bg, epochs, *, share, step=td.STEP, eta=0.025, open_=0.0025, memory=1500):
    """Write a run.

    start : file of milky_way.begin
    bg : background. Matter and a cosmological constant alone, as in milky_way.follow
    epochs : scale factors of the outputs
    share, step, eta : as in milky_way.follow
    open_ : exactness of the forces, ErrTolForceAcc of GADGET
    memory : MB for each process"""
    folder = Path(folder)
    (folder / "out").mkdir(parents=True, exist_ok=False)
    with np.load(start) as f:
        x, u, kind, low, high, a = f["x"], f["u"], f["kind"].astype(int), int(f["low"]), int(f["high"]), float(f["a"])
    h, om = bg.params.H0 / 100.0, bg.Omega_b + bg.Omega_cdm
    length = td.LENGTH * h
    of = np.minimum(high - low - kind + 1, KINDS)                     # the lightest particles are type 1, and the last type holds all of the heaviest
    order = np.argsort(of, kind="stable")
    counts = np.bincount(of, minlength=6).tolist()
    mass = tc.density_of(bg) * td.LENGTH ** 3 * 0.125 ** (low + kind[order].astype(float)) * h / MASS
    head = struct.pack("<6i6ddd2i6I2i4d2i6I2if", *counts, *[0.0] * 6, a, 1.0 / a - 1.0, 0, 0, *counts, 0, 1, length, om, 1.0 - om, h, 0, 0, *[0] * 6, 1, 0, 0.0)
    _write(folder / "start", (("HEAD", head.ljust(256, b"\0")), ("POS", ((x[:, order] * h) % length).T.astype("<f8").tobytes()),
                              ("VEL", (u[:, order] * (100.0 * h / (a * math.sqrt(a)))).T.astype("<f8").tobytes()),
                              ("ID", (order + 1).astype("<u8").tobytes()), ("MASS", mass.astype("<f8").tobytes())))
    (folder / "epochs").write_text("".join(f"{v:.16g}\n" for v in epochs), encoding="ascii", newline="\n")
    about = dict(
        InitCondFile="start", OutputDir="out", OutputListOn=1, OutputListFilename="epochs", ICFormat=2, SnapFormat=2, NumFilesPerSnapshot=1,
        NumFilesWrittenInParallel=1, TimeLimitCPU=10 ** 7, CpuTimeBetRestartFile=10 ** 7, ResubmitOn=0, ResubmitCommand="none", MaxMemSize=memory,
        PartAllocFactor=4, BufferSize=100, ComovingIntegrationOn=1, TimeBegin=a, TimeMax=BEYOND * epochs[-1], TimeBetStatistics=10.0,
        Omega0=om, OmegaLambda=1.0 - om, OmegaBaryon=0.0, OmegaRadiation=0.0, HubbleParam=h, BoxSize=length,
        UnitLength_in_cm=3.0856775814913673e24, UnitMass_in_g=1.98892e43, UnitVelocity_in_cm_per_s=1e5,
        GravityConstantInternal=3e4 / (8.0 * math.pi * ts.RHO / MASS),         # so that the mean density is exactly om
        MaxSizeTimestep=step, MinSizeTimestep=0.0, ErrTolIntAccuracy=eta, ErrTolTheta=0.7, ErrTolForceAcc=open_, MaxRMSDisplacementFac=0.25,
        TreeDomainUpdateFrequency=0.02, CourantFac=0.2, DesNumNgb=32, MaxNumNgbDeviation=0.05)
    for t, name in enumerate(("Gas", "Halo", "Disk", "Bulge", "Stars", "Bndry")):
        level = low if t == KINDS else max(high - max(t - 1, 0), low)
        about[f"Softening{name}"] = about[f"Softening{name}MaxPhys"] = length / 2 ** level / share
    (folder / "params").write_text("".join(f"{k} {v!r}\n".replace("'", "") for k, v in about.items()), encoding="ascii", newline="\n")


def follow(program, folder, processes=4):
    """Run GIZMO. Returns the seconds that it took."""
    begun = time.time()
    with open(Path(folder) / "gizmo.log", "xb") as log:
        done = subprocess.run(["mpirun", "--allow-run-as-root", "--bind-to", "none", "-np", str(processes), str(Path(program).resolve(strict=True)), "params"],
                              cwd=folder, stdout=log, stderr=subprocess.STDOUT)
    text = (Path(folder) / "gizmo.log").read_text(errors="replace")
    if done.returncode or "Simulation ends" not in text:
        raise RuntimeError(f"GIZMO exit {done.returncode}\n{text[-1500:]}")
    return time.time() - begun


def collect(folder, start, share, seconds, processes):
    """Write the outputs of the run in `folder` / gizmo as milky_way.follow does, and take them away there."""
    folder = Path(folder)
    work = folder / "gizmo"
    epochs = [float(v) for v in (work / "epochs").read_text(encoding="ascii").split()]
    with np.load(start) as f:
        np.savez(folder / "start.npz", **f)
        np.savez(folder / "000.npz", a=f["a"], x=f["x"].astype(np.float32), u=f["u"].astype(np.float32))
    for i, epoch in enumerate(epochs):
        a, x, u, _ = read(work / "out" / f"snapshot_{i:03d}")
        if abs(a / epoch - 1.0) > 1e-6:
            raise ValueError(f"output {i} is of a = {a}, not of {epoch}")
        np.savez(folder / f"{i + 1:03d}.npz", a=epoch, x=x.astype(np.float32), u=u.astype(np.float32))
    active = [int(n) for n in re.findall(r"(?:Total active|PM-Step\. Total): +(\d+)", (work / "gizmo.log").read_text(errors="replace"))]
    (folder / "log.json").write_text(json.dumps([dict(steps=len(active), forces=sum(active))]), encoding="utf8", newline="\n")
    (folder / "done.json").write_text(json.dumps(dict(share=share, threads=processes, seconds=round(seconds, 1))), encoding="utf8", newline="\n")
    shutil.rmtree(work / "out")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("source", type=Path)
    p.add_argument("program", type=Path)
    print(build(**vars(p.parse_args())))
