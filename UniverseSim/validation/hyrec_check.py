"""Direct HYREC-2 comparison, with the C sources kept outside this repository.

Use --source on a byte-for-byte upstream checkout to regenerate the histories.
With no arguments, replay the comparison from the compact reference samples.
"""
import argparse
import hashlib
import io
import json
import math
from pathlib import Path
import platform
import subprocess
import sys
import tempfile

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from immortalis.cosmology import Background
from immortalis.parameters import get_parameters
from immortalis.recombination import Recombination, _C, _MPC, _SIGMA_T
from .recombination_check import banded, differences, ours_on

REV = "fe23a4d18efac7dd18fd4b16d07256f0c986a2a4"
HERE = Path(__file__).resolve().parent
MANIFEST = HERE / "hyrec_sources.json"
DRIVER = HERE / "hyrec_driver.c"
SET = "planck18_TTTEEE_lowE_lensing_BAO"
Y = 0.24541487035598883  # Same PArthENoPE input as runs/recombination_check.json
Z = np.arange(2901, dtype=float)
CASES = ("swift_native", "full_native", "full_matched", "full_matched_half")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def build(source, work, compiler, mode, halve=False):
    """Compile only the pinned sources, including the native atomic tables."""
    if mode not in ("SWIFT", "FULL"):
        raise ValueError("Unknown HYREC-2 model")
    files = json.loads(MANIFEST.read_bytes())
    for name, expected in files.items():
        content = (source / name).read_bytes()
        if digest(content) != expected:
            raise ValueError(f"Wrong bytes in {name}, expected HYREC-2 {REV}")
        if name == "history.h" and mode == "FULL":
            # This option sets both the integrator step and the memory allocation.
            option = b"#define MODEL SWIFT"
            if content.count(option) != 1:
                raise ValueError("Ambiguous HYREC-2 model selection")
            content = content.replace(option, b"#define MODEL FULL")
        if name == "hydrogen.h" and halve:
            old = b"#define DLNA_HYREC   8.49e-5"
            if mode != "FULL" or content.count(old) != 1:
                raise ValueError("Ambiguous HYREC-2 step")
            content = content.replace(old, b"#define DLNA_HYREC   4.245e-5")
        (work / name).write_bytes(content)
    (work / DRIVER.name).write_bytes(DRIVER.read_bytes())
    exe = work / ("driver.exe" if sys.platform == "win32" else "driver")
    inputs = [name for name in files if name.endswith(".c") and name != "hyrec.c"]
    flags = [compiler, "-std=gnu99", "-O2", *inputs]
    subprocess.run([*flags, DRIVER.name, "-lm", "-o", exe.name], cwd=work, check=True, timeout=180)
    if mode == "SWIFT":
        stock = exe.with_name("stock" + exe.suffix)
        subprocess.run([*flags, "hyrec.c", "-lm", "-o", stock.name], cwd=work, check=True, timeout=180)
    return exe


def parameters(p):
    """Order and units from the pinned HYREC-2 input.dat and history.c."""
    if p.n_massive != 1:
        raise ValueError("This comparison expects one massive neutrino")
    values = [p.h, p.T_cmb_K, p.omega_b/p.h**2, (p.omega_b+p.omega_cdm)/p.h**2,
              p.Omega_k, p.w0, p.wa, p.n_massive, p.sum_m_nu_eV, 0, 0, Y, p.N_eff,
              1, 1, *([0]*9), 1, 0]  # standard constants and no energy injection
    return " ".join(map(str, values)) + "\n"


def solve(exe, rec, mode, grid_size=0):
    stdin = parameters(rec.bg.params) + f"{grid_size}\n"
    if grid_size:
        # rec_build_history interpolates a grid in z spaced by zmax/Nz.
        stdin += f"{rec.n_H0*1e-6} {rec.fHe}\n"
        stdin += "".join(f"{rec.bg.H_of_z(8000*i/grid_size)}\n" for i in range(grid_size))
    result = subprocess.run([str(exe)], cwd=exe.parent, input=stdin.encode("ascii"),
                            stdout=subprocess.PIPE, check=True, timeout=180)
    header, rows = result.stdout.split(b"\n", 1)
    model_id, size, n_h, f_he = header.split()
    if int(model_id) != {"SWIFT": 4, "FULL": 3}[mode] or (grid_size and int(size) != grid_size):
        raise ValueError("Unexpected HYREC-2 model or grid")
    data = np.loadtxt(io.BytesIO(rows))
    np.testing.assert_array_equal(data[:, 0], Z)
    meta = dict(Nz=int(size), n_H0_cm3=float(n_h), f_He=float(f_he),
                input_sha256=digest(stdin.encode("ascii")))
    return meta, data[:, 1:].T.copy()


def generate(source, out, compiler="gcc"):
    rec = Recombination(Background(get_parameters(SET)), helium_fraction=Y)
    runs, traces = {}, {}
    for mode in ("SWIFT", "FULL"):
        with tempfile.TemporaryDirectory() as path:
            exe = build(source, Path(path), compiler, mode)
            key = mode.lower() + "_native"
            runs[key], traces[key] = solve(exe, rec, mode)
            print(key, runs[key], flush=True)
            if mode == "SWIFT":
                # Cross-check the API driver with the upstream standalone program.
                stock = exe.with_name("stock" + exe.suffix)
                subprocess.run([str(stock)], cwd=exe.parent, check=True, timeout=180,
                               input=parameters(rec.bg.params).encode("ascii"), stderr=subprocess.PIPE)
                ref = np.loadtxt(exe.parent / "output_xe.dat")[::-1][:len(Z)-1]
                np.testing.assert_array_equal(ref[:, 0], Z[1:])
                np.testing.assert_allclose(traces[key][:, 1:], ref[:, 1:].T, rtol=6e-11, atol=0)
                runs[key]["stock_max_relative"] = float(np.abs(traces[key][:, 1:] / ref[:, 1:].T - 1).max())
            if mode == "FULL":
                runs["full_matched"], traces["full_matched"] = solve(exe, rec, mode, runs[key]["Nz"])
                print("full_matched", runs["full_matched"], flush=True)
    with tempfile.TemporaryDirectory() as path:
        exe = build(source, Path(path), compiler, "FULL", halve=True)
        # Same formula as hyrec_allocate. The C driver checks the supplied length.
        count = int(math.log(8001.) / 4.245e-5) + 2
        runs["full_matched_half"], traces["full_matched_half"] = solve(exe, rec, "FULL", count)
    meta = dict(revision=REV, source_manifest_sha256=digest(MANIFEST.read_bytes()),
                driver_sha256=digest(DRIVER.read_bytes()), runs=runs, parameter_hash=rec.bg.params.parameter_hash(),
                helium_mass_fraction=Y, python=platform.python_version(), system=platform.system(),
                compiler=subprocess.check_output([compiler, "--version"], text=True).splitlines()[0])
    np.savez_compressed(out / "hyrec_samples.npz", **traces, z=Z, metadata=json.dumps(meta))


def acoustic(rec, z, xe):
    """Project an electron history through UniverseSim's common background.

    Integrate a cubic spline of each differential depth. Use the production
    integrator on the local history as an independent quadrature check.
    """
    H = np.array([rec.bg.H_of_z(float(value)) for value in z])
    rate = xe * rec.n_H0 * _C * _SIGMA_T * (1+z)**2 / H

    def crossing(values):
        integral = CubicSpline(z, values, extrapolate=False).antiderivative()
        return brentq(lambda x: integral(x) - integral(0.) - 1., 700., 2000.)

    star = crossing(rate)
    drag = crossing(rate * (1+z) / rec.bg.R_baryon_photon(1.))
    rstar = rec.bg.sound_horizon(star) / _MPC
    dm = rec.bg.transverse_comoving_distance(star) / _MPC
    return dict(z_star=star, z_drag=drag, r_star_Mpc=rstar,
                r_drag_Mpc=rec.bg.sound_horizon(drag)/_MPC, theta_star_100=100*rstar/dm)


def compare(mine, other):
    """Both histories consist of electron fraction per H and matter temperature."""
    return {key: banded(Z, a, b) for key, a, b in zip(("x_e", "T_m"), mine, other, strict=True)}


def load_samples(path, rec):
    with np.load(path, allow_pickle=False) as data:
        np.testing.assert_array_equal(data["z"], Z)
        meta = json.loads(str(data["metadata"]))
        if (meta["revision"] != REV or meta["source_manifest_sha256"] != digest(MANIFEST.read_bytes())
                or meta["driver_sha256"] != digest(DRIVER.read_bytes())
                or meta["parameter_hash"] != rec.bg.params.parameter_hash()
                or meta["helium_mass_fraction"] != rec.Y):
            raise ValueError("HYREC-2 input or source mismatch")
        for key, step in (("full_matched", 8.49e-5), ("full_matched_half", 4.245e-5)):
            matched = meta["runs"][key]
            if (not math.isclose(matched["n_H0_cm3"], rec.n_H0*1e-6, rel_tol=1e-14)
                    or not math.isclose(matched["f_He"], rec.fHe, rel_tol=1e-14)
                    or matched["Nz"] != int(math.log(8001.) / step) + 2):
                raise ValueError("Matched inputs changed for " + key)
        traces = {key: data[key] for key in CASES}
    for key, trace in traces.items():
        if (trace.shape != (2, len(Z)) or not np.all(np.isfinite(trace)) or np.min(trace) <= 0
                or np.max(trace[0]) > 1+2*rec.fHe):
            raise ValueError("Invalid HYREC-2 samples for " + key)
    return meta, traces


def assess(out):
    p = get_parameters(SET)
    bg = Background(p)
    rec = Recombination(bg, helium_fraction=Y)
    path = out / "hyrec_samples.npz"
    meta, traces = load_samples(path, rec)
    scales = {name: acoustic(rec, Z, values[0]) for name, values in traces.items()}
    full = traces["full_matched"]
    fits = {}
    for fit in (rec, Recombination(bg, helium_fraction=Y, model="cosmorec")):
        local = ours_on(fit, Z)
        direct = fit.acoustic_scales()
        projected = acoustic(rec, Z, local[0])
        fits[fit.model] = dict(
            acoustic=direct, sampled_minus_native=differences(projected, direct),
            minus_full_matched=differences(projected, scales["full_matched"]),
            relative_to_full_matched=compare(local, full),
            z19=dict(x_e=float(local[0][19]), temperature_K=float(local[1][19])))
    # Independently double the output spacing to check projection sensitivity.
    coarse = acoustic(rec, Z[::2], full[0, ::2])
    return dict(
        source=meta, samples_sha256=digest(path.read_bytes()), acoustic=scales,
        full_matched_z19=dict(x_e=full[0, 19], temperature_K=full[1, 19]),
        double_spacing_minus_unit=differences(coarse, scales["full_matched"]),
        half_step_relative_to_full_matched=compare(traces["full_matched_half"], full),
        swift_relative_to_full_native=compare(traces["swift_native"], traces["full_native"]),
        full_matched_relative_to_native=compare(full, traces["full_native"]),
        fits=fits)


def replay(out=Path("runs")):
    """Recompute comparisons from the external histories without a C compiler."""
    target = json.loads((out / "hyrec_check.json").read_bytes())
    fresh = assess(out)

    def check(current, saved, path="hyrec"):
        if isinstance(current, dict):
            if current.keys() != saved.keys():
                raise ValueError("HYREC-2 fields changed in " + path)
            for key, val in current.items():
                check(val, saved[key], path + "/" + key)
        elif isinstance(current, float):
            if not math.isclose(current, saved, rel_tol=1e-8, abs_tol=2e-8):
                raise ValueError("HYREC-2 replay mismatch in " + path)
        elif current != saved:
            raise ValueError("HYREC-2 replay mismatch in " + path)
    check(fresh, target)
    return fresh


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--source", type=Path, help="Pinned HYREC-2 checkout")
    cli.add_argument("--out", type=Path, default=Path("runs"))
    cli.add_argument("--cc", default="gcc")
    args = cli.parse_args()
    if args.source:
        args.out.mkdir(parents=True, exist_ok=True)
        generate(args.source, args.out, args.cc)
        result = assess(args.out)
        (args.out / "hyrec_check.json").write_bytes((json.dumps(result, indent=2, allow_nan=False)+"\n").encode())
    else:
        result = replay(args.out)
        print("Replayed stored HYREC-2 comparisons")
    for label, row in result["fits"].items():
        print(label, "minus matched FULL", row["minus_full_matched"])
