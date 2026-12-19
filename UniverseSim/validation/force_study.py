"""Fixed-particle force and transport controls for three matched volumes."""
import argparse
from pathlib import Path

import numpy as np

from . import force_waves
from .extended import SEEDS, external, local
from .measure import FIELDS, modes
from .qualification import write
from .ramses.interface import sha, snapshot
from .refinement_split import COLD, checked_spectra, gas_window, project
from .sensitivity import BASE
from .volume_check import BANDS

# Each row keeps 128^3 particles, a 64^3 transport grid and the same ICs.
RUNS = {
    "dense42": ("minmod", 1, False),
    "force42": ("minmod", 2, False),
    "retain42": ("minmod", 2, True),
    "mcdense42": ("mc", 1, False),
    "mcforce42": ("mc", 2, False),
    "mcretain42": ("mc", 2, True),
}


EPOCHS = {"mid": (1, "00003"), "end": (2, "00005")}


def reference_paths(out, seed):
    key = "volume" if seed == 42 else f"seed{seed}"
    row = external(out, key, 128, dict(BASE, seed=seed))
    spectra = checked_spectra(out / "ramses" / f"{key}_128.npz", grafic=True)
    return key + "_128", row, spectra


def save_projection(out, cases):
    """Check the original RAMSES snapshots, then project onto our readout grid."""
    fields = {"k": modes(64)}
    for seed in SEEDS:
        key, row, saved = reference_paths(out, seed)
        root = cases / key
        for time, (i, number) in EPOCHS.items():
            folder = "output_" + number
            files = {k: h for k, h in row["outputs"].items() if k.startswith(folder+"/")}
            if len(files) != 4 or any(sha(root / f) != h for f, h in files.items()):
                raise ValueError("Invalid RAMSES snapshot")
            info, x, u, gas = snapshot(root / folder, BASE["length"])
            if abs(info["aexp"] - saved["a"][i]) > 1e-12 or x.shape != (3, 128**3):
                raise ValueError("Wrong epoch or particle count")
            del gas
            native = project(x, u, 128, BASE["length"])
            for field in COLD:
                np.testing.assert_allclose(native[field], saved[field][i], rtol=0, atol=1e-12)
            prefix = f"{seed}_{time}_"
            fields[prefix+"source"] = files[f"{folder}/part_{number}.out00001"]
            for name, value in project(x, u, 64, BASE["length"]).items():
                fields[prefix+name] = value
            del x, u
            print("Verified and projected", seed, time, flush=True)
    np.savez_compressed(out / "ramses128_on64.npz", **fields)


def target(path, fine, i, source, prefix=""):
    """Match CIC readout and gas density cell width at the resolved modes.

    Pressure and velocity remain native primitive-variable diagnostics.
    They do not commute with cell averaging.
    """
    ref = {field: fine[field][i] for field in FIELDS}
    ref["gas"] = ref["gas"] * gas_window(fine["k"])
    with np.load(path) as f:
        np.testing.assert_array_equal(f["k"], fine["k"])
        if str(f[prefix+"source"]) != source:
            raise ValueError("Wrong source for particle projection")
        for name in COLD:
            if f[prefix+name].shape != ref[name].shape:
                raise ValueError("Wrong projected shape")
            ref[name] = f[prefix+name]
    return ref


def norms(delta, reference):
    """L2 norms of changes in complex modes on a shared reference denominator."""
    r2 = np.sum(modes(64)**2, axis=0)
    table = {}
    for band in BANDS:
        lo, hi = map(int, band.split("_"))
        use = (r2 > lo**2) & (r2 <= hi**2)
        table[band] = {}
        for field in FIELDS:
            den = np.linalg.norm(reference[field][..., use].ravel())
            num = np.linalg.norm(delta[field][..., use].ravel())
            if not (1e-15 < den < np.inf and np.isfinite(num)):
                raise ArithmeticError("Undefined comparison")
            table[band][field] = float(num/den)
    return table


def difference(a, b):
    return {k: a[k]-b[k] for k in FIELDS}


def factorial(states, ref):
    """Vary one option at a time. Keep phases until after differencing."""
    gravity = difference(states["retain"], states["dense"])
    limiter = difference(states["mcdense"], states["dense"])
    gravity_mc = difference(states["mcretain"], states["mcdense"])
    limiter_fine = difference(states["mcretain"], states["retain"])
    return {name: norms(field, ref) for name, field in (
        ("gravity_minmod", gravity), ("gravity_mc", gravity_mc),
        ("limiter_coarse", limiter), ("limiter_retained", limiter_fine),
        ("interaction", difference(gravity_mc, gravity)))}


def repeat(out):
    """Compare two gravity treatments crossed with two limiters at both epochs."""
    comparison, changes = {}, {}
    for seed in SEEDS:
        _, row, fine = reference_paths(out, seed)
        start, results = None, {}
        snapshots = {t: {} for t in EPOCHS}
        refs = {}
        for t, (i, number) in EPOCHS.items():
            source = row["outputs"][f"output_{number}/part_{number}.out00001"]
            refs[t] = target(out / "ramses128_on64.npz", fine, i, source, f"{seed}_{t}_")
        for tag, limiter, factor in (("dense", "minmod", 1), ("retain", "minmod", 2),
                                     ("mcdense", "mc", 1), ("mcretain", "mc", 2)):
            name = tag + str(seed)
            meta = local(out, name, 64, dict(BASE, seed=seed, particle_n=128), matched=True,
                         limiter=limiter, force_factor=factor, retain_gas_self=factor==2)
            local_data = checked_spectra(out / "volume" / f"{name}_64.npz")
            if start is None:
                start = local_data, meta["initial_parameters"]
            if start[1] != meta["initial_parameters"]:
                raise ValueError("Background changed")
            for field in FIELDS:
                np.testing.assert_allclose(start[0][field][0], local_data[field][0], atol=2e-14, rtol=0)
            times = {}
            for time, (i, _) in EPOCHS.items():
                ref = refs[time]
                state = {key: local_data[key][i] for key in FIELDS}
                snapshots[time][tag] = state
                times[time] = norms(difference(state, ref), ref)
            results[tag] = times
        comparison[str(seed)] = results
        changes[str(seed)] = {t: factorial(snapshots[t], refs[t]) for t in EPOCHS}
    return comparison, changes


def assess(out):
    states, records = {}, {}
    controls = None
    for name, (limiter, factor, retain) in RUNS.items():
        row = local(out, name, 64, dict(BASE, particle_n=128), matched=True,
                    limiter=limiter, force_factor=factor, retain_gas_self=retain)
        data = checked_spectra(out / "volume" / f"{name}_64.npz")
        if controls is None:
            controls = (row["initial_parameters"], data)
        if controls[0] != row["initial_parameters"]:
            raise ValueError("Unmatched backgrounds")
        for k in FIELDS:
            np.testing.assert_allclose(data[k][0], controls[1][k][0], atol=2e-14, rtol=0)
        states[name] = {field: data[field][-1] for field in FIELDS}
        records[name] = dict(policy=row["policy"], diagnostics=row["diagnostics"],
                             spectra_sha256=row["spectra_sha256"])
    baseline = local(out, "matched", 128, BASE, matched=True)
    saved = checked_spectra(out / "volume/matched_128.npz")
    _, row, fine = reference_paths(out, 42)
    refs = {
        "matched": target(out / "matched128_on64.npz", saved, -1, baseline["arrays"]["endpoint.npz"]),
        "ramses": target(out / "ramses128_on64.npz", fine, -1,
                         row["outputs"]["output_00005/part_00005.out00001"], "42_end_")
    }
    errors = {label: {key: norms(difference(values, ref), ref)
                      for key, values in states.items()} for label, ref in refs.items()}
    # Compare differences of fields, not differences of positive norms.
    # This captures the interaction of the two switches, including phase.
    base = difference(states["mcdense42"], states["dense42"])
    changes = {"limiter_on_base": norms(base, refs["matched"])}
    for name in ("force42", "retain42"):
        a, b = states[name], states["mc"+name]
        changes[name] = {
            "gravity_minmod": norms(difference(a, states["dense42"]), refs["matched"]),
            "gravity_mc": norms(difference(b, states["mcdense42"]), refs["matched"]),
            "limiter": norms(difference(b, a), refs["matched"]),
            "interaction": norms(difference(difference(b, a), base), refs["matched"]),
        }
    repeats, factorial_changes = repeat(out)
    return dict(ramses_repeats=repeats, changes_relative_to_ramses_norm=factorial_changes,
                seed=42, z=2, gas_grid=64, particle_grid=128, records=records,
                plane_waves=force_waves.assess(), relative_to_reference=errors,
                changes_relative_to_matched_norm=changes,
                scope="Six seed-42 configurations at z=2. Corrected gravity x limiter on three seeds at mid and end. Native gas velocity and pressure. Original gates unchanged.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path("runs"))
    cli.add_argument("--project", type=Path, help="Regenerate the RAMSES projection from the cases directory")
    args = cli.parse_args()
    if args.project:
        save_projection(args.out, args.project)
    else:
        report = assess(args.out)
        write(args.out / "force_study.json", report)
        for name, row in report["relative_to_reference"]["ramses"].items():
            print(name, row["4_8"])
