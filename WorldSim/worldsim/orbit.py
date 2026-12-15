"""A standalone Earth-Moon-Sun point-mass check against JPL DE421.

Use python -m worldsim.orbit for the offline replay. Supply --kernel PATH
to resample the JPL file and compare with the stored reference.
"""
import argparse
from datetime import datetime
from hashlib import sha256
import json
import math
from pathlib import Path

from .constants import GM_EARTH_M3_S2, GM_MOON_M3_S2
from .ephem import J2000, SPK

DAY = 86400
DAYS = 28
STARTS = tuple(datetime(2025, month, 1, 12) for month in (1, 4, 7, 10))  # TDB
DE421 = "a20a7139da04cbc462454634918e9a9ca69127044e2cc9d4f9c16e238d2deedc"
FIXTURE = Path(__file__).resolve().parents[1] / "evidence" / "orbit_de421.json"
EARTH = GM_EARTH_M3_S2 / 1e9
MOON = GM_MOON_M3_S2 / 1e9
SUN = 1.32712440041279419e20 / 1e9  # km^3/s^2, JPL S-JPL-ASTRO-PAR


def positions(spk, et):
    """Geometric Moon and Sun relative to Earth in km, J2000 axes."""
    earth = spk.position(399, 3, et)
    moon = spk.position(301, 3, et)
    emb = spk.position(3, 0, et)
    sun = spk.position(10, 0, et)
    return tuple(m - e for m, e in zip(moon, earth)) + tuple(
        s - b - e for s, b, e in zip(sun, emb, earth))


def initial_state(position, et, h):
    """Five-point backward derivative. No held-out times enter this state."""
    samples = [position(et - i * h) for i in range(5)]
    v = tuple(math.fsum((25*a, -48*b, 36*c, -16*d, 3*e)) / (12*h)
              for a, b, c, d, e in zip(*samples))
    return tuple(samples[0]) + v


def sample(kernel):
    if sha256(Path(kernel).read_bytes()).hexdigest() != DE421:
        raise ValueError("Expected the DE421 kernel listed in DATA_SOURCES.md")
    spk = SPK(kernel)
    arcs = []
    for start in STARTS:
        t = (start - J2000).total_seconds()
        def at(et):
            return positions(spk, et)
        arcs.append(dict(start_tdb=start.isoformat(), et_seconds=t,
                         state_300s=initial_state(at, t, 300),
                         state_600s=initial_state(at, t, 600),
                         moon_km=[at(t + d*DAY)[:3] for d in range(1, DAYS+1)]))
    return dict(kernel_sha256=DE421, arcs=arcs)


def inverse_cube(r):
    d = math.hypot(*r)
    if not (0 < d < math.inf):
        raise ValueError("Need finite, separated bodies")
    return tuple(x / d**3 for x in r)


def derivative(state, solar=True):
    """Geocentric motion with the Earth's own acceleration subtracted.

    State is (Moon position, Sun position, Moon velocity, Sun velocity),
    each a triple in km or km/s. The two-body control decouples the Sun.
    """
    x, y = state[:3], state[3:6]
    u = inverse_cube(x)
    if not solar:
        return state[6:] + tuple(-(EARTH+MOON)*a for a in u) + (0., 0., 0.)
    v = inverse_cube(y)
    w = inverse_cube(tuple(b - a for a, b in zip(x, y)))
    moon = tuple(-(EARTH+MOON)*a + SUN*(c-b) for a, b, c in zip(u, v, w))
    sun = tuple(-(EARTH+SUN)*b - MOON*(a+c) for a, b, c in zip(u, v, w))
    return state[6:] + moon + sun


def integrate(state, steps_per_day, solar=True, days=DAYS):
    """Classical RK4. Return one Moon position after each complete day."""
    if (type(steps_per_day) is not int or steps_per_day < 1 or type(days) is not int
            or days < 1 or len(state) != 12 or not all(map(math.isfinite, state))):
        raise ValueError("Expected a finite 12-component state and positive integer counts")
    state = tuple(state)
    h = DAY / steps_per_day
    result = []
    for step in range(1, days*steps_per_day + 1):
        def stage(k, dt):
            return derivative(tuple(a + dt*b for a, b in zip(state, k)), solar)
        k1 = derivative(state, solar)
        k2 = stage(k1, h/2)
        k3 = stage(k2, h/2)
        k4 = stage(k3, h)
        state = tuple(a + h/6*(b + 2*c + 2*d + e)
                      for a, b, c, d, e in zip(state, k1, k2, k3, k4))
        if step % steps_per_day == 0:
            result.append(state[:3])
    return result


def compare(a, b):
    """Root mean squared 3D position discrepancy and maximum, in km."""
    errors = [math.dist(x, y) for x, y in zip(a, b, strict=True)]
    if not errors or not all(map(math.isfinite, errors)):
        raise ValueError("Missing or nonfinite comparison")
    return dict(rms_km=math.sqrt(math.fsum(x*x for x in errors)/len(errors)), max_km=max(errors))


def replay(data):
    if data["kernel_sha256"] != DE421:
        raise ValueError("Unexpected reference digest")
    out = {}
    for start, arc in zip(STARTS, data["arcs"], strict=True):
        key = start.isoformat()
        if arc["start_tdb"] != key or arc["et_seconds"] != (start - J2000).total_seconds():
            raise ValueError("Unexpected reference epoch")
        x = arc["state_300s"]
        ref = arc["moon_km"]
        if x[:6] != arc["state_600s"][:6]:
            raise ValueError("Starting positions differ")
        coarse, mid, fine, half, quarter = (integrate(x, n) for n in (6, 12, 24, 48, 96))
        out[key] = dict(two_body=compare(integrate(x, 24, False), ref),
                        three_body=compare(fine, ref), three_body_15min=compare(quarter, ref),
                        step_1h_30min=compare(fine, half), step_30min_15min=compare(half, quarter),
                        step_4h_2h=compare(coarse, mid), step_2h_1h=compare(mid, fine),
                        velocity_stencil=compare(integrate(arc["state_600s"], 24), fine))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kernel", type=Path, help="Verify reference against a local de421.bsp")
    args = parser.parse_args()
    stored = json.loads(FIXTURE.read_text(encoding="utf8"))
    if args.kernel:
        fresh = sample(args.kernel)
        for expected, actual in zip(stored["arcs"], fresh["arcs"], strict=True):
            for field in ("state_300s", "state_600s"):
                if math.dist(expected[field][:6], actual[field][:6]) > 1e-6 or \
                        math.dist(expected[field][6:], actual[field][6:]) > 1e-8:
                    raise ValueError("Initial state differs from DE421")
            if compare(expected["moon_km"], actual["moon_km"])["max_km"] > 1e-6:
                raise ValueError("Reference differs from DE421")
    print(json.dumps(replay(stored), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
