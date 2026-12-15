"""Rebuild the offline field explorer, raw arrays and machine-readable diagnostics.

With --ics, also write ics.npz: Zel'dovich displacement psi (comoving Mpc),
linear peculiar velocity (km/s) and the growth rate f(k) for each epoch.
"""
from pathlib import Path
import argparse
import base64
import hashlib
import json
import platform
import numpy as np
import camb
import scipy
from immortalis.cosmology import Background, SOLVER_VERSION
from immortalis.parameters import get_parameters
from immortalis.field import (wavenumbers, draw, shells, linear_power, linear_growth,
                              displacement, peculiar_velocity, GROWTH_DLNA)


def _sha(array):
    return hashlib.sha256(np.ascontiguousarray(array, "<f8").tobytes()).hexdigest()


def build(folder, seed, ics=False):
    if not ics and (folder / "ics.npz").exists():
        raise ValueError("Use --ics or a fresh folder to avoid leaving stale velocities")
    n, length = 64, 800.
    redshifts = [99, 49, 19, 9]
    p = get_parameters()
    bg = Background(p)
    k = wavenumbers(n, length)
    arrays, packed = {}, []
    info = dict(side_Mpc=length, n=n, seed=seed, rng="PCG64", fit=p.name,
                params=p.canonical_dict(), parameter_hash=p.parameter_hash(),
                solver=SOLVER_VERSION, camb=camb.__version__, numpy=np.__version__,
                scipy=scipy.__version__, python=platform.python_version(),
                kind="linear delta_tot", pivot_Mpc_inverse=0.05,
                k_cut_exclusive_Mpc_inverse=np.pi*n/length, epochs=[])
    growth = {z: f for z, _, f in linear_growth(k, length, redshifts)} if ics else {}
    if ics:
        info["ics"] = dict(file="ics.npz", displacement="first-order Lagrangian (Zel'dovich), comoving Mpc",
                           velocity="linear peculiar v = a H f psi, km/s", growth_dlna=GROWTH_DLNA,
                           growth_source="CAMB delta_tot, central difference in ln a")
    ic_arrays = {}
    for z, power in linear_power(k, length, redshifts):
        delta = draw(power, length, seed)
        arrays[f"delta_z{z}"] = delta
        arrays[f"power_z{z}"] = power
        rms = float(delta.std())
        scale = float(abs(delta).max()) / 32767
        raw = np.rint(delta / scale).astype("<i2").tobytes()
        packed.append(base64.b64encode(raw).decode("ascii"))
        epoch = dict(z=z, age_Myr=bg.age_Gyr(1/(1+z))*1000, H=bg.H_of_z(z),
                     mean=float(delta.mean()), min=float(delta.min()), max=float(delta.max()),
                     rms=rms, expected_rms=float(np.sqrt(power.sum()/length**3)),
                     scale=scale, sha256_float64_le=hashlib.sha256(delta.astype("<f8").tobytes()).hexdigest(),
                     shells=shells(delta, k, power, length))
        if ics:
            a = 1/(1+z)
            psi = displacement(delta, length)
            vel = peculiar_velocity(delta, growth[z], length, a, bg.H_of_z(z))
            f = growth[z][power > 0]
            ic_arrays.update({f"psi_z{z}": psi, f"vel_z{z}": vel, f"growth_z{z}": growth[z]})
            epoch["ics"] = dict(f_min=float(f.min()), f_max=float(f.max()),
                                psi_rms_Mpc=float(np.sqrt((psi**2).sum(0).mean())),
                                psi_max_Mpc=float(np.sqrt((psi**2).sum(0)).max()),
                                v_rms_km_s=float(np.sqrt((vel**2).sum(0).mean())),
                                sha256_psi=_sha(psi), sha256_vel=_sha(vel), sha256_growth=_sha(growth[z]))
            print(f"   f {f.min():.5f}..{f.max():.5f}  psi_rms {epoch['ics']['psi_rms_Mpc']:.4f} Mpc"
                  f"  v_rms {epoch['ics']['v_rms_km_s']:.3f} km/s")
        info["epochs"].append(epoch)
        print(z, epoch["age_Myr"], rms, epoch["expected_rms"], epoch["min"])
    folder.mkdir(exist_ok=True, parents=True)
    np.savez_compressed(folder / "field.npz", **arrays)
    if ics:
        np.savez_compressed(folder / "ics.npz", **ic_arrays)
    (folder / "FIELD.json").write_text(json.dumps(info, indent=2, allow_nan=False), encoding="utf8")
    template = Path(__file__).with_name("explorer.html.in").read_text(encoding="utf8")
    text = template.replace("__INFO__", json.dumps(info, allow_nan=False)).replace("__DATA__", json.dumps(packed))
    (folder / "Immortalis.html").write_text(text, encoding="utf8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--out", type=Path, default=Path("example"))
    parser.add_argument("--ics", action="store_true",
                        help="also write displacement, velocity and growth rate to ics.npz")
    args = parser.parse_args()
    if not 0 <= args.seed < 2**53:
        parser.error("Seed must be a nonnegative JavaScript-safe integer")
    build(args.out, args.seed, args.ics)
