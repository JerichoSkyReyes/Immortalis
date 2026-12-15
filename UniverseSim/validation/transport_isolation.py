"""Exact periodic gas transport test with prescribed pressure support.

    python -m validation.transport_isolation

Run the production kick and finite-volume drift without a gravity solve,
particle assignment or any feedback from the numerical state to the force.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from immortalis.gas import drift, kick, primitive

# Dimensionless supercomoving coordinates. Initial phase has its density
# maximum at x=0, in register with the periodic gravity mesh.
GAMMA = 5/3
MODE = 6
K = 2*np.pi*MODE
SPEED = 1.
END = 1/(MODE*SPEED)
AMPLITUDE = .25
SHEAR = .5
GRIDS = (64, 128, 256, 512)
STEPS = 320
LIMITERS = ("minmod", "mc")
CASES = {
    "supported": (.30, True, SHEAR),
    "free": (.30, False, SHEAR),
    "cold_supported": (.03, True, SHEAR),
    "cold_free": (.03, False, SHEAR),
    "cold_no_shear": (.03, True, 0.),
}


def phase(n, t):
    return K*(np.arange(n)/n - SPEED*t)


def pressure(theta, sound, supported):
    p0 = sound**2/GAMMA
    if supported:
        return p0*(1 + AMPLITUDE*np.cos(theta))**GAMMA
    return np.full_like(theta, p0)


def exact(n, t, sound, supported, shear, order=12):
    """Integrate each conserved field and the physical pressure separately."""
    nodes, weights = np.polynomial.legendre.leggauss(order)
    theta = phase(n, t)[:, None] + K/(2*n)*nodes
    d = 1 + AMPLITUDE*np.cos(theta)
    v = shear*np.sin(theta)
    p = pressure(theta, sound, supported)
    e = p/(GAMMA-1) + .5*d*(SPEED**2 + v**2)
    fields = np.stack([d, d*SPEED, d*v, np.zeros_like(d), e, p])
    cells = (fields @ (.5*weights))[:, :, None, None]
    return cells[:5], cells[5]


def acceleration(n, t, sound, supported):
    """Mass-weighted cell mean of P_x / D on the exact wave."""
    theta = phase(n, t)
    density = 1 + AMPLITUDE*np.sinc(MODE/n)*np.cos(theta)
    face = pressure(theta + K/(2*n), sound, supported)
    a = np.zeros((3, n, 1, 1))
    a[0, :, 0, 0] = n*(face - np.roll(face, 1))/density
    return a


def impulse(q, du):
    """Apply a physical kick and separately account for momentum and work."""
    out = kick(q, du)
    source = np.zeros(5)
    source[1:4] = np.mean(q[0]*du, axis=(1, 2, 3))
    source[4] = np.mean(np.sum(.5*(q[1:4] + out[1:4])*du, axis=0))
    return out, source


def pressure_budget(q, expected, mean_p, work):
    """Split signed mean pressure error into projection and evolution terms."""
    p = primitive(q)[2]
    pc = primitive(expected)[2]
    base = float(mean_p.mean())

    def kinetic(state):
        return float(np.mean(.5*np.sum(state[1:4]**2, axis=0)/state[0]))

    # Exact total energy does not change over a period or at intermediate
    # times. Source work is zero in the continuum and can differ numerically.
    change = (GAMMA-1)/base
    bias = float(np.mean(pc-mean_p))/base
    loss = change*(kinetic(expected)-kinetic(q))
    total = float(np.mean(p-mean_p))/base
    residual = total - (bias + loss + change*work)
    if abs(residual) > 5.e-10:
        raise ArithmeticError("Mean pressure budget did not close")
    return dict(cell_average_bias=bias, kinetic_loss=loss, source_work=change*work,
                net_error=total, closure_residual=residual)


def errors(q, expected, mean_p=None):
    """Relative L2 errors using cell averages at the same physical epoch."""
    p = primitive(q)[2]
    pc = primitive(expected)[2]

    def relative(actual, target):
        return float(np.linalg.norm(actual-target)/np.linalg.norm(target))

    values = dict(density=relative(q[0]-1, expected[0]-1),
                  momentum=relative(q[1:4], expected[1:4]))
    if mean_p is None:
        values["pressure"] = relative(p, pc)
    else:
        values.update(pressure_evolution=relative(p, pc), pressure_total=relative(p, mean_p))
    return values


def run(n, steps, case, limiter):
    if (type(n) is not int or n <= 2*MODE or type(steps) is not int or steps < 4
            or steps % 4 or case not in CASES or limiter not in LIMITERS):
        raise ValueError("Invalid grid, step count, case or limiter")
    sound, supported, shear = CASES[case]
    dt = END/steps
    q, _ = exact(n, 0., sound, supported, shear)
    start = q.mean(axis=(1, 2, 3))
    source = np.zeros(5)
    residual = np.zeros(5)
    change = .5*dt*acceleration(n, 0., sound, supported)
    peak_cfl = 0.
    stats = {}
    samples = []
    for i in range(1, steps+1):
        q, delta = impulse(q, change)
        source += delta
        q, cfl = drift(q, 1/n, dt, limiter=limiter, stats=stats)
        peak_cfl = max(peak_cfl, cfl)
        change = .5*dt*acceleration(n, i*dt, sound, supported)
        q, delta = impulse(q, change)
        source += delta
        balance = q.mean(axis=(1, 2, 3)) - start - source
        residual = np.maximum(residual, np.abs(balance))
        if i % (steps//4) == 0:
            target, p = exact(n, i*dt, sound, supported, shear)
            samples.append(errors(q, target, p))
    if not (np.all(residual < 2.e-12) and 0 < peak_cfl <= .45):
        raise ArithmeticError("Failed conservation or Courant check")
    result = dict(n=n, steps=steps, peak_cfl=peak_cfl,
                  peak_balance=dict(mass=float(residual[0]), momentum=float(max(residual[1:4])),
                                    energy=float(residual[4])),
                  limited_faces=stats.get("limited_faces", 0),
                  peak={name: max(row[name] for row in samples) for name in samples[0]},
                  final=samples[-1], pressure_budget=pressure_budget(q, target, p, source[4]))
    return result, q


def assess():
    """Reintegrate all cases without stored arrays, kernels or network access."""
    report = dict(mode=MODE, contrast=AMPLITUDE, speed=SPEED, gamma=GAMMA,
                  duration=END, grids=list(GRIDS), steps=STEPS, cases={})
    for case, (cs, forced, shear) in CASES.items():
        study = dict(sound=cs, support=forced, shear=shear, limiters={})
        for limiter in LIMITERS:
            series = {}
            for n in GRIDS:
                row, state = run(n, STEPS, case, limiter)
                if n in (128, 512):
                    repeat, slow = run(n, 2*STEPS, case, limiter)
                    row["half_step"] = repeat
                    row["time_change"] = errors(state, slow)
                    if n == 512 and case in ("cold_supported", "cold_free"):
                        finest, slower = run(n, 4*STEPS, case, limiter)
                        row["quarter_step"] = finest
                        row["half_to_quarter"] = errors(slow, slower)
                series[str(n)] = row
            study["limiters"][limiter] = series
        report["cases"][case] = study
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("runs/transport_isolation.json"))
    args = parser.parse_args()
    data = assess()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf8", newline="\n")
    for key, study in data["cases"].items():
        for limiter, series in study["limiters"].items():
            print(key, limiter, [round(r["peak"]["pressure_evolution"], 7) for r in series.values()])
