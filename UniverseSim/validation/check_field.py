"""Consistency checks for the exported field, embedded viewer and metadata."""
from contextlib import ExitStack
import argparse
import base64
import hashlib
import json
from pathlib import Path
import numpy as np
from immortalis.parameters import get_parameters
from immortalis.cosmology import Background
from immortalis.field import (draw, shells, wavenumbers, linear_power, linear_growth,
                              displacement, peculiar_velocity)


def check(folder):
    with ExitStack() as stack:
        _check(folder, stack)


def _check(folder, stack):
    html = (folder / "Immortalis.html").read_text(encoding="utf8")
    info = json.loads((folder / "FIELD.json").read_text(encoding="utf8"))
    line = next(s for s in html.splitlines() if s.startswith("const info="))
    embedded, tail = line.split(", packed=", 1)
    packed, _ = json.JSONDecoder().raw_decode(tail)
    p = get_parameters()
    if (json.loads(embedded.split("=", 1)[1]) != info or info["params"] != p.canonical_dict()
            or info["parameter_hash"] != p.parameter_hash()):
        raise ValueError("Inconsistent metadata")
    n, length = info["n"], info["side_Mpc"]
    k = wavenumbers(n, length)
    bg = Background(p)
    ics = None
    if ("ics" in info) != (folder / "ics.npz").exists():
        raise ValueError("Missing or stale IC archive")
    if "ics" in info:
        if info["ics"]["file"] != "ics.npz":
            raise ValueError("Unexpected IC file")
        ics = stack.enter_context(np.load(folder / "ics.npz", allow_pickle=False))
        growth = {z: f for z, _, f in linear_growth(k, length, [e["z"] for e in info["epochs"]],
                                                    dlna=info["ics"]["growth_dlna"])}
    with np.load(folder / "field.npz", allow_pickle=False) as data:
        computed = linear_power(k, length, [99, 49, 19, 9])
        for e, raw, (z, power) in zip(info["epochs"], packed, computed, strict=True):
            array = data[f"delta_z{z}"]
            if z != e["z"] or hashlib.sha256(array.astype("<f8").tobytes()).hexdigest() != e["sha256_float64_le"]:
                raise ValueError("Epoch or data hash mismatch")
            np.testing.assert_allclose(data[f"power_z{z}"], power, rtol=1e-8)
            np.testing.assert_allclose(draw(power, length, info["seed"]), array, atol=1e-9, rtol=1e-8)
            np.testing.assert_allclose(e["age_Myr"], bg.age_Gyr(1/(1+z))*1000, rtol=1e-9)
            np.testing.assert_allclose(e["rms"], array.std(), rtol=1e-12)
            np.testing.assert_allclose(e["expected_rms"], np.sqrt(power.sum()/length**3), rtol=1e-8)
            np.testing.assert_allclose(array.mean(), 0, atol=1e-14)
            for a,b in zip(e["shells"], shells(array, k, power, length), strict=True):
                for name in ("k", "modes", "target", "sample"):
                    np.testing.assert_allclose(a[name], b[name], rtol=1e-8)
            preview = np.frombuffer(base64.b64decode(raw), dtype="<i2").reshape(array.shape) * e["scale"]
            error = abs(array-preview).max()
            if error > 0.500001*e["scale"]:
                raise ValueError("Preview lost more than half a quantization step")
            note = ""
            if ics is not None:
                e_ic = e["ics"]
                for name, key in (("psi", "sha256_psi"), ("vel", "sha256_vel"), ("growth", "sha256_growth")):
                    stored = ics[f"{name}_z{z}"]
                    if hashlib.sha256(np.ascontiguousarray(stored, "<f8").tobytes()).hexdigest() != e_ic[key]:
                        raise ValueError(f"{name} hash mismatch at z={z}")
                np.testing.assert_allclose(ics[f"growth_z{z}"], growth[z], rtol=1e-6, atol=0)
                psi = displacement(array, length)
                np.testing.assert_allclose(ics[f"psi_z{z}"], psi, rtol=1e-8, atol=1e-12*abs(psi).max())
                vel = peculiar_velocity(array, ics[f"growth_z{z}"], length, 1/(1+z), bg.H_of_z(z))
                np.testing.assert_allclose(ics[f"vel_z{z}"], vel, rtol=1e-8, atol=1e-12*abs(vel).max())
                vals = growth[z][power > 0]
                for key, val in dict(f_min=vals.min(), f_max=vals.max(),
                        psi_rms_Mpc=np.sqrt((psi**2).sum(0).mean()),
                        psi_max_Mpc=np.sqrt((psi**2).sum(0)).max(),
                        v_rms_km_s=np.sqrt((vel**2).sum(0).mean())).items():
                    np.testing.assert_allclose(e_ic[key], val, rtol=1e-6)
                kx = 2*np.pi*np.fft.fftfreq(n, d=length/n)
                kx[n//2] = 0
                div = sum(np.fft.ifftn(1j*kx.reshape([-1 if j == i else 1 for j in range(3)])
                                       * np.fft.fftn(psi[i])).real for i in range(3))
                np.testing.assert_allclose(-div, array, atol=1e-12*abs(array).max())
                note = f"  psi_rms={e_ic['psi_rms_Mpc']:.4f} Mpc  v_rms={e_ic['v_rms_km_s']:.3f} km/s"
            print(f"z={z:2d}  RMS={array.std():.8f}  max preview error={error:.3g}{note}  PASS")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=Path("example"))
    check(parser.parse_args().folder)
