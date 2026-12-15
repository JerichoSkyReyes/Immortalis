"""Separate particle sampling and mesh refinement on the matched background."""
import argparse
from pathlib import Path

import numpy as np

from .cosmic import inputs
from .extended import SEEDS, external, local
from .measure import FIELDS, modes
from .qualification import write
from .sensitivity import BASE
from .volume import evolve_volume
from .volume_check import BANDS


def names(seed):
    original = "matched" if seed == 42 else f"seed{seed}"
    return original, f"dense{seed}"


def generate(out, seeds, native=None, threads=2):
    tab = inputs(out)
    backend = None
    if native:
        from immortalis.native import Kernels
        backend = Kernels(native, threads)
    for seed in seeds:
        if seed not in SEEDS:
            raise ValueError("Expected a matched reference seed")
        base, dense = names(seed)
        params = dict(BASE, seed=seed)
        for n in (64, 128):
            local(out, base, n, params, matched=True)
        evolve_volume(out, tab, f"{dense}_64", 64, 192, dict(params, particle_n=128),
                      matched=True, backend=backend)


EPOCHS = ("initial", "mid", "end")
COLD = ("cold", "cold_momentum")


def split(coarse, middle, fine):
    """Resolve one vector difference via a third state on a common denominator.

    The cross term is signed. Adding the two lengths would lose phase
    information and would overestimate changes in the presence of cancellation.
    """
    if (coarse.shape != fine.shape or middle.shape != fine.shape or
            not all(np.isfinite(v).all() for v in (coarse, middle, fine))):
        raise ValueError("Expected finite arrays of identical shape")
    denom = float(np.linalg.norm(fine))
    if not 1e-15 < denom < np.inf:
        raise ValueError("Undefined relative difference")
    a = (coarse - middle) / denom
    b = (middle - fine) / denom
    first = float(np.linalg.norm(a))
    second = float(np.linalg.norm(b))
    joint = float(np.linalg.norm(coarse - fine) / denom)
    cross = float(2 * np.vdot(a, b).real)
    if not np.isclose(joint**2, first**2 + second**2 + cross, rtol=1e-12, atol=1e-15):
        raise ArithmeticError("The squared differences do not close")
    return dict(first=first, second=second, joint=joint, cross=cross)


def bands(states, fields):
    squared = np.sum(modes(64)**2, axis=0)
    result = {}
    for band in BANDS:
        lo, hi = map(int, band.split("_"))
        keep = (squared > lo**2) & (squared <= hi**2)
        result[band] = {name: split(*(s[name][..., keep] for s in states)) for name in fields}
    return result


def checked_spectra(path, *, grafic=False):
    with np.load(path) as archive:
        data = {k: archive[k] for k in ("k", "a", *FIELDS)}
    np.testing.assert_array_equal(data["k"], modes(64))
    times = np.geomspace(.05, 1/3, 3)
    if grafic:
        # The binary GRAFIC header stores only the initial time in float32.
        times[0] = np.float32(times[0])
    np.testing.assert_allclose(data["a"], times, rtol=2e-14, atol=0)
    for name in FIELDS:
        shape = (3, 3, data["k"].shape[1]) if name in ("gas_u", "cold_momentum") else (3, data["k"].shape[1])
        if data[name].shape != shape or not np.isfinite(data[name]).all():
            raise ValueError("Invalid Fourier coefficients for " + name)
    return data


def matched(out, seed):
    base, dense = names(seed)
    items = ((base, 64), (dense, 64), (base, 128))
    rows, states = [], []
    for tag, n in items:
        parameters = dict(BASE, seed=seed)
        if tag == dense:
            parameters["particle_n"] = 128
        row = local(out, tag, n, parameters, matched=True)
        if rows and row["initial_parameters"] != rows[0]["initial_parameters"]:
            raise ValueError("Different expansion or initial parameters")
        rows.append(row)
        states.append(checked_spectra(out / "volume" / f"{tag}_{n}.npz"))
    # Same gas discretization, same phases. Deposited cold modes need
    # not match when the grid changes, even for identical particles.
    for field in ("gas", "gas_u", "pressure"):
        np.testing.assert_allclose(states[0][field][0], states[1][field][0], atol=2e-14, rtol=0)
    np.testing.assert_allclose(rows[1]["frames"][0]["dm_vrms_kms"],
                               rows[2]["frames"][0]["dm_vrms_kms"], rtol=2e-14, atol=0)
    if np.array_equal(states[0]["cold"][0], states[1]["cold"][0]):
        raise ValueError("Particle sampling control duplicated the coarse initial state")
    return states, [r["diagnostics"]["accepted_steps"] for r in rows]


def gas_window(k):
    """Apply the coarse/fine ratio of cell averages to a resolved Fourier wave.

    For integer mode m, the mean of exp(2 pi i m x/L) over a cell
    centred on x is the wave at x times sinc(m/n). This does not
    recover power aliased from frequencies above the measured band.
    """
    return np.prod(np.sinc(k / 64) / np.sinc(k / 128), axis=0)


def cell_average_check(coarse, fine):
    restricted = fine["gas"] * gas_window(fine["k"])
    return {t: bands([{"gas": g[i]} for g in (coarse["gas"], restricted, fine["gas"])],
                     ("gas",)) for i, t in enumerate(EPOCHS)}


def external_gas(out, seed):
    tag = "volume" if seed == 42 else names(seed)[0]
    ref = []
    for n in (64, 128):
        external(out, tag, n, dict(BASE, seed=seed))
        ref.append(checked_spectra(out / "ramses" / f"{tag}_{n}.npz", grafic=True))
    return cell_average_check(*ref)


def project(x, u, n, length):
    """Measure identical particle positions and momenta with another CIC mesh."""
    from .measure import cold_fields
    mass, momentum = cold_fields(x, u, n, length)
    np.testing.assert_allclose(mass.mean(), 1., atol=1e-12, rtol=0)
    np.testing.assert_allclose(momentum.mean(axis=(1, 2, 3)), u.mean(axis=1), atol=1e-12, rtol=0)
    k = modes(n)
    result = {}
    for field, values in zip(COLD, (mass, momentum)):
        result[field] = np.fft.fftn(values, axes=(-3, -2, -1))[(...,) + tuple(k)] / n**3
    return result


def project_endpoint(out, arrays):
    from .ramses.interface import sha
    row = local(out, "matched", 128, BASE, matched=True)
    path = arrays / "matched_128" / "endpoint.npz"
    if sha(path) != row["arrays"]["endpoint.npz"]:
        raise ValueError("Wrong seed-42 endpoint")
    with np.load(path) as end:
        x, u = end["x_Mpc"], end["u_Mpc"]
        if x.shape != (3, 128**3) or x.shape != u.shape or abs(float(end["a"]) - 1/3) > 1e-14:
            raise ValueError("Unexpected endpoint layout or epoch")
    control = project(x, u, 128, BASE["length"])
    saved = checked_spectra(out / "volume/matched_128.npz")
    for field in COLD:
        np.testing.assert_allclose(control[field], saved[field][-1], atol=1e-12, rtol=0)
    return project(x, u, 64, BASE["length"])


def save_projection(out, arrays):
    from .ramses.interface import sha
    fields = project_endpoint(out, arrays)
    np.savez_compressed(out / "matched128_on64.npz", k=modes(64),
                        source=sha(arrays / "matched_128/endpoint.npz"), **fields)


def assess(out, arrays=None):
    from .qualification import read
    row = read(out / "volume/matched_128.json")
    with np.load(out / "matched128_on64.npz") as saved:
        if str(saved["source"]) != row["arrays"]["endpoint.npz"]:
            raise ValueError("Projection came from a different endpoint")
        np.testing.assert_array_equal(saved["k"], modes(64))
        projected = {name: saved[name] for name in COLD}
    if arrays is not None:
        rebuilt = project_endpoint(out, arrays)
        for field in COLD:
            np.testing.assert_allclose(rebuilt[field], projected[field], atol=1e-12, rtol=0)
    result = dict(seeds={}, description="first = particle sampling, second = mesh change at fixed particle count")
    result["gas_window"] = {}
    result["window_description"] = "first = residual at common window, second = window on measured fine modes"
    for seed in SEEDS:
        states, steps = matched(out, seed)
        windows = dict(local=cell_average_check(states[0], states[2]),
                       dense=cell_average_check(states[1], states[2]),
                       ramses=external_gas(out, seed))
        for engine, table in windows.items():
            # The starting gas field is band-limited. Later it need not be.
            tol = 1e-6 if engine == "ramses" else 1e-12
            if any(row["gas"]["first"] >= tol for row in table["initial"].values()):
                raise ArithmeticError("Initial cell averages disagree")
        result["gas_window"][str(seed)] = windows
        report = {"accepted_steps": steps}
        for i, time in enumerate(EPOCHS):
            epoch = [{key: state[key][i] for key in FIELDS} for state in states]
            report[time] = bands(epoch, FIELDS)
            if seed == 42 and time == "end":
                result["seed42_end_remap"] = bands([epoch[1], projected, epoch[2]], COLD)
        result["seeds"][str(seed)] = report
    result["remap_description"] = "first = evolution at a common readout, second = CIC readout of fixed particles"
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("runs"))
    parser.add_argument("--generate", type=int, nargs="+", choices=SEEDS, metavar="SEED")
    parser.add_argument("--native", type=Path)
    parser.add_argument("--threads", type=int, default=3)
    parser.add_argument("--project", type=Path, metavar="ARRAYS", help="Rebuild seed-42 readout from archived endpoint")
    args = parser.parse_args()
    if args.generate:
        generate(args.out, args.generate, args.native, args.threads)
    if args.project:
        save_projection(args.out, args.project)
    if not (args.generate or args.project):
        report = assess(args.out)
        write(args.out / "refinement_split.json", report)
        for seed, row in report["seeds"].items():
            print(seed, "final 20-40 Mpc cold density", row["end"]["4_8"]["cold"])
