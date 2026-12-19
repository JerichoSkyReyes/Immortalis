"""Advect equal-wavelength, unforced shear waves along and across grid lines."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from immortalis.gas import drift, primitive
from .transport_isolation import AMPLITUDE, GAMMA, LIMITERS, SHEAR, errors, pressure_budget

# Unit box. The same longitudinal speed gives a period of 1/5 in both cases.
MODES = {"axis": (5, 0), "oblique": (3, 4)}
POLARIZATIONS = ("vertical", "in_plane", "none")
SOUND = .03
PRESSURE = SOUND**2 / GAMMA
PERIOD = 1/5
GRIDS = (60, 120, 240)
STEPS = 240


def exact(n, time, direction, polarization):
    """Average density, momentum and total energy over each square analytically.

    The full n by n grid repeats every n/gcd(n, k_i) cells along i. Compute
    one periodic tile. A singleton axis just means the exact solution is flat
    there. The independent tile lengths do not change the physical cell width.
    """
    if (type(n) is not int or n <= 30 or direction not in MODES
            or polarization not in POLARIZATIONS or not math.isfinite(time)):
        raise ValueError("Invalid wave or undersampled third harmonic")
    kx, ky = MODES[direction]
    nx, ny = (n // math.gcd(n, k) for k in (kx, ky))
    i, j = np.ogrid[:nx, :ny]
    phase = 2*np.pi*((kx*i + ky*j)/n - time/PERIOD)
    normal = np.array([kx, ky, 0.])/5
    tangent = np.array([-ky, kx, 0.])/5 if polarization == "in_plane" else np.array([0., 0., 1.])
    shear = 0. if polarization == "none" else SHEAR

    def window(j):
        return np.sinc(j*kx/n)*np.sinc(j*ky/n)

    c1 = window(1)*np.cos(phase)
    c2 = window(2)*np.cos(2*phase)
    c3 = window(3)*np.cos(3*phase)
    d = 1 + AMPLITUDE*c1
    ds = window(1)*np.sin(phase) + .5*AMPLITUDE*window(2)*np.sin(2*phase)
    ds2 = .5*(1-c2) + .25*AMPLITUDE*(c1-c3)
    q = np.empty((5, nx, ny, 1))
    q[0, ..., 0] = d
    q[1:4, ..., 0] = normal[:, None, None]*d + shear*tangent[:, None, None]*ds
    q[4, ..., 0] = PRESSURE/(GAMMA-1) + .5*(d + shear**2*ds2)
    return q


def entropy_drift(q, expected):
    """Signed mass-weighted log(P/D**gamma) differences against exact cells.

    Units are the constant-volume heat capacity per unit mass. The split is
    an algebraic diagnostic of state errors, not a separation of heat sources.
    """
    def terms(state):
        density, _, pressure = primitive(state)
        mass = density.mean()
        return np.array([(density*np.log(pressure/PRESSURE)).mean(),
                         -GAMMA*(density*np.log(density)).mean()])/mass

    press, dens = terms(q) - terms(expected)
    return dict(pressure_term=float(press), density_term=float(dens), net=float(press+dens))


def run(n, steps, direction, polarization, limiter):
    """Evolve one wavelength, sampling errors once per quarter period."""
    if type(steps) is not int or steps < 4 or steps % 4 or limiter not in LIMITERS:
        raise ValueError("Invalid step count or limiter")
    q = exact(n, 0., direction, polarization)
    start = q.mean(axis=(1, 2, 3))
    residual = np.zeros(5)
    stats, samples = {}, []
    peak_cfl = 0.
    p = np.full_like(q[0], PRESSURE)
    for step in range(1, steps+1):
        q, cfl = drift(q, 1/n, PERIOD/steps, limiter=limiter, stats=stats)
        peak_cfl = max(peak_cfl, cfl)
        residual = np.maximum(residual, np.abs(q.mean(axis=(1, 2, 3)) - start))
        if step % (steps//4) == 0:
            target = exact(n, PERIOD*step/steps, direction, polarization)
            samples.append(errors(q, target, p))
    if not (np.all(residual < 2.e-12) and 0 < peak_cfl <= .45):
        raise ArithmeticError("Failed conservation or Courant check")
    result = dict(n=n, steps=steps, peak_cfl=peak_cfl,
                  peak_balance=dict(mass=float(residual[0]), momentum=float(max(residual[1:4])),
                                    energy=float(residual[4])),
                  limited_faces=stats.get("limited_faces", 0),
                  peak={key: max(row[key] for row in samples) for key in samples[0]},
                  final=samples[-1], pressure_budget=pressure_budget(q, target, p, 0.),
                  final_entropy_drift=entropy_drift(q, target))
    return result, q


def assess():
    """Replay the spatial series, no-shear controls and fine-grid time repeats."""
    report = dict(modes={key: list(k) for key, k in MODES.items()},
                  speed=1, duration=PERIOD, sound=SOUND, gamma=GAMMA, shear=SHEAR,
                  contrast=AMPLITUDE, grids=list(GRIDS), steps=STEPS, cases={})
    for direction in MODES:
        for polarization in POLARIZATIONS:
            case = {}
            for limiter in LIMITERS:
                series = {}
                for n in GRIDS:
                    if polarization == "none" and n != GRIDS[-1]:
                        continue
                    row, q = run(n, STEPS, direction, polarization, limiter)
                    if n == GRIDS[-1] and polarization != "none":
                        repeat, refined = run(n, 2*STEPS, direction, polarization, limiter)
                        row["half_step"] = repeat
                        row["time_change"] = errors(q, refined)
                    series[str(n)] = row
                case[limiter] = series
            report["cases"][direction + "_" + polarization] = case
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("runs/oblique.json"))
    args = parser.parse_args()
    data = assess()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf8", newline="\n")
    for name, case in data["cases"].items():
        for method, rows in case.items():
            print(name, method, [round(r["peak"]["pressure_evolution"], 7) for r in rows.values()])
