"""How much of the light of quasars He II takes: every measured depth, one by one.

Worseck et al. 2016 (arXiv:1405.7405, table of measured depths) and Worseck, Davies,
Hennawi & Prochaska 2019 (arXiv:1808.05247, the same table for new or better spectra)
give the effective optical depth at 304 A in stretches of 0.04 in z for 24 quasars that
Hubble has seen with its spectrograph COS. The spread of these 202 numbers is what
Gaikwad et al. 2025 (arXiv:2503.04893) turn into a share of helium that still has an
electron. The four of HS 1157+3143, from an older spectrograph, are left out as they do.

  slots()     the stretches, and how faint a light each spectrum can show
  measure()   what such a spectrum makes of a true mean transmission
  samples()   mock sets of depths, whole sightlines at a time
  distance()  Anderson & Darling's distance of a set from all mock depths, and chance()
              how often a mock set lies as far

tests/test_helium_spectra.py checks that the medians are the published ones.
"""
import math

import numpy as np

STEP = 0.04                        # in z, of a stretch
BINS = ((2.54, 2.66), (2.66, 2.74), (2.74, 2.82), (2.82, 2.94), (3.06, 3.26), (3.34, 3.50), (3.50, 3.70))

# quasar: (z, effective optical depth, upper and lower error from the photon counts). Without
# errors the depth is a lower limit: one standard deviation of a spectrum without any light.
# The first eight are from the paper of 2016, the others from that of 2019.
DEPTHS = {
    "HS 1700+6416": ((2.32, 1.52, 0.60, 0.40), (2.44, 1.43, 0.22, 0.21), (2.48, 1.20, 0.21, 0.18),
        (2.52, 1.23, 0.21, 0.18), (2.56, 1.79, 0.16, 0.17), (2.60, 1.78, 0.08, 0.09), (2.64, 1.33, 0.04, 0.04)),
    "HE 2347-4342": ((2.32, 1.08, 0.14, 0.13), (2.44, 1.51, 0.10, 0.10), (2.48, 1.21, 0.09, 0.09),
        (2.52, 1.32, 0.09, 0.10), (2.56, 1.60, 0.07, 0.07), (2.60, 1.25, 0.03, 0.04), (2.64, 1.48, 0.03, 0.02),
        (2.68, 1.88, 0.02, 0.03), (2.72, 1.80, 0.02, 0.02), (2.76, 5.05, 0.07, 0.09), (2.80, 1.93, 0.01, 0.01),
        (2.84, 3.42, 0.01, 0.03)),
    "PC 0058+0215": ((2.68, 1.95, 0.37, 0.31), (2.72, 1.87, 0.22, 0.15), (2.76, 2.53, 0.22, 0.21),
        (2.80, 1.96, 0.13, 0.13)),
    "SDSS J0936+2927": ((2.68, 2.12, 0.37, 0.32), (2.72, 1.37, 0.16, 0.11), (2.76, 1.80, 0.12, 0.15),
        (2.80, 4.48, None, None)),
    "SDSS J0818+4908": ((2.68, 1.48, 0.29, 0.25), (2.72, 1.96, 0.23, 0.20), (2.76, 2.31, 0.24, 0.19),
        (2.80, 2.13, 0.19, 0.15), (2.84, 1.94, 0.14, 0.13), (2.88, 2.51, 0.21, 0.18)),
    "SDSS J0924+4852": ((2.68, 3.03, 0.42, 0.32), (2.72, 1.89, 0.10, 0.08), (2.76, 1.58, 0.06, 0.06),
        (2.80, 2.37, 0.09, 0.08), (2.84, 2.63, 0.10, 0.09), (2.88, 1.92, 0.06, 0.06), (2.92, 2.50, 0.09, 0.09)),
    "SDSS J1101+1053": ((2.68, 3.39, None, None), (2.72, 2.54, 0.32, 0.27), (2.76, 3.94, 1.06, 0.58),
        (2.80, 2.98, 0.35, 0.26), (2.88, 3.89, 1.05, 0.57), (2.92, 2.27, 0.24, 0.21)),
    "SDSS J1237+0126": ((2.68, 1.82, 0.24, 0.21), (2.72, 1.94, 0.18, 0.12), (2.76, 2.25, 0.14, 0.15),
        (2.80, 3.78, 0.61, 0.37), (2.84, 2.33, 0.13, 0.13), (2.88, 3.09, 0.25, 0.21), (3.08, 3.04, 0.21, 0.19)),
    "HS 1024+1849": ((2.60, 1.69, 0.61, 0.01), (2.64, 1.12, 0.10, 0.03), (2.68, 2.19, 0.08, 0.11),
        (2.72, 2.73, 0.15, 0.09), (2.76, 3.04, 0.18, 0.09)),
    "Q 1602+576": ((2.56, 1.37, 0.24, 0.15), (2.60, 1.43, 0.04, 0.11), (2.64, 1.09, 0.04, 0.03),
        (2.68, 1.58, 0.03, 0.03), (2.72, 1.75, 0.02, 0.04), (2.76, 1.55, 0.02, 0.02), (2.80, 2.29, 0.02, 0.05)),
    "HE2QS J2157+2330": ((2.68, 2.42, 0.18, 0.19), (2.72, 2.24, 0.13, 0.12), (2.76, 2.01, 0.09, 0.09),
        (2.80, 1.68, 0.07, 0.07), (2.84, 2.26, 0.09, 0.09), (2.88, 2.20, 0.10, 0.09)),
    "HE2QS J2149-0859": ((2.72, 1.17, 0.16, 0.13), (2.76, 1.52, 0.13, 0.13), (2.80, 4.19, None, None),
        (2.84, 1.83, 0.14, 0.12), (2.88, 1.91, 0.15, 0.14), (3.12, 4.50, None, None), (3.16, 4.39, None, None),
        (3.20, 4.41, None, None)),
    "Q 0302-003": ((2.76, 1.75, 0.06, 0.06), (2.80, 2.17, 0.07, 0.07), (2.84, 2.07, 0.05, 0.05),
        (2.88, 3.74, 0.22, 0.18), (2.92, 4.34, 0.45, 0.27), (3.08, 5.29, 0.93, 0.54), (3.12, 5.73, None, None),
        (3.16, 4.41, 0.30, 0.24)),
    "HE2QS J0233-0149": ((2.68, 2.12, 0.32, 0.22), (2.72, 1.93, 0.15, 0.13), (2.76, 2.32, 0.13, 0.12),
        (2.80, 1.84, 0.09, 0.09), (2.84, 1.47, 0.07, 0.06), (2.88, 3.16, 0.21, 0.18), (3.08, 2.14, 0.08, 0.09),
        (3.12, 2.89, 0.14, 0.13), (3.16, 5.21, None, None), (3.20, 5.37, None, None), (3.24, 4.45, 0.64, 0.40)),
    "HS 0911+4809": ((2.72, 2.12, 0.08, 0.07), (2.76, 2.74, 0.08, 0.12), (2.80, 2.06, 0.09, 0.01),
        (2.84, 2.63, 0.07, 0.07), (2.88, 5.02, 0.66, 0.49), (2.92, 4.66, 0.45, 0.28), (3.08, 4.47, 0.43, 0.28),
        (3.12, 5.36, 1.03, 0.52), (3.16, 3.30, 0.09, 0.10), (3.20, 4.07, 0.22, 0.16), (3.24, 5.70, None, None)),
    "HE2QS J0916+2408": ((2.80, 1.56, 0.06, 0.06), (2.84, 1.47, 0.05, 0.05), (2.88, 1.93, 0.08, 0.07),
        (3.12, 5.57, None, None), (3.16, 5.42, None, None), (3.20, 5.56, None, None), (3.36, 5.29, None, None)),
    "SDSS J1253+6817": ((2.84, 2.95, 0.15, 0.13), (2.88, 2.62, 0.10, 0.11), (3.12, 3.38, 0.18, 0.16),
        (3.16, 3.02, 0.14, 0.13), (3.20, 5.42, None, None), (3.24, 5.54, None, None), (3.36, 5.57, None, None)),
    "SDSS J2346-0016": ((2.84, 3.13, 0.14, 0.13), (2.88, 2.56, 0.09, 0.08), (3.12, 5.36, 1.05, 0.55),
        (3.16, 5.74, None, None), (3.20, 5.76, None, None), (3.36, 5.88, None, None), (3.40, 5.94, None, None),
        (3.44, 5.81, None, None)),
    "HE2QS J2311-1417": ((3.08, 3.25, 0.14, 0.13), (3.12, 3.91, 0.24, 0.21), (3.16, 5.22, 1.04, 0.56),
        (3.20, 5.60, None, None), (3.24, 5.56, None, None), (3.36, 5.40, None, None), (3.40, 5.39, None, None),
        (3.44, 5.24, None, None), (3.48, 5.17, None, None), (3.52, 5.12, None, None), (3.56, 5.19, None, None),
        (3.60, 5.12, None, None), (3.64, 5.01, None, None)),
    "SDSS J1137+6237": ((3.16, 5.23, None, None), (3.20, 5.21, None, None), (3.24, 5.13, None, None),
        (3.36, 5.01, None, None), (3.40, 5.02, None, None), (3.52, 4.80, None, None), (3.56, 4.80, None, None),
        (3.60, 4.77, None, None), (3.64, 4.71, None, None), (3.68, 4.68, None, None), (3.72, 3.96, 0.84, 0.46)),
    "HE2QS J1630+0435": ((3.08, 1.63, 0.06, 0.06), (3.12, 4.14, 0.36, 0.27), (3.16, 5.44, None, None),
        (3.20, 5.51, None, None), (3.24, 5.46, None, None), (3.36, 5.28, None, None), (3.40, 5.39, None, None),
        (3.44, 5.35, None, None), (3.48, 4.89, 1.05, 0.59), (3.52, 5.32, None, None), (3.56, 5.37, None, None),
        (3.60, 3.86, 0.42, 0.31), (3.64, 5.27, None, None), (3.68, 5.30, None, None), (3.72, 5.29, None, None)),
    "SDSS J1614+4859": ((3.20, 4.86, None, None), (3.36, 4.68, None, None), (3.40, 4.73, None, None),
        (3.52, 4.56, None, None), (3.56, 4.58, None, None), (3.60, 4.52, None, None), (3.64, 4.47, None, None),
        (3.68, 4.46, None, None), (3.72, 4.38, None, None)),
    "SDSS J1711+6052": ((3.36, 5.38, 1.16, 0.59), (3.40, 4.43, 0.40, 0.28), (3.52, 5.45, None, None),
        (3.56, 5.45, None, None), (3.60, 5.39, None, None), (3.64, 5.34, None, None), (3.68, 5.29, None, None),
        (3.72, 5.19, None, None), (3.76, 5.15, None, None)),
    "SDSS J1319+5202": ((3.20, 5.40, None, None), (3.36, 5.06, None, None), (3.40, 4.85, 1.18, 0.65),
        (3.44, 2.39, 0.15, 0.11), (3.48, 3.97, 0.76, 0.40), (3.52, 4.72, None, None), (3.56, 4.65, None, None),
        (3.60, 4.53, None, None), (3.64, 4.46, None, None), (3.68, 3.98, 1.00, 0.54), (3.72, 4.28, None, None),
        (3.76, 3.04, 0.44, 0.34), (3.80, 3.59, 1.00, 0.54), (3.84, 3.38, 0.84, 0.47)),
}


FROM_2016 = tuple(DEPTHS)[:8]       # the quasars whose depths are those of the paper of 2016


def middle(b):
    return round(0.5 * (b[0] + b[1]), 6)


def slots(low=2.54, high=3.70):
    """The stretches between two redshifts. floor is the transmission that is one standard
    deviation of the noise without any light. Where the depth is measured it is that of the
    nearest limit of the same quasar, or the smallest error of its other transmissions.
    shot times the transmission is the variance that the light itself adds."""
    out = []
    for quasar, rows in DEPTHS.items():
        errors = {z: 0.5 * math.exp(-t) * (math.exp(b) - math.exp(-a)) for z, t, a, b in rows if a is not None}
        limits = [(z, math.exp(-t)) for z, t, a, _ in rows if a is None]
        for z, t, a, _ in rows:
            floor = (math.exp(-t) if a is None else min(limits, key=lambda v: abs(v[0] - z))[1] if limits
                     else min(errors.values()))
            shot = None if a is None else max(errors[z] ** 2 - floor ** 2, 0.0) * math.exp(t)
            out.append(dict(quasar=quasar, z=z, depth=t, limit=a is None, floor=floor, shot=shot))
    usual = float(np.median([s["shot"] for s in out if s["shot"] is not None]))
    return [dict(s, shot=usual if s["shot"] is None else s["shot"]) for s in out if low < s["z"] < high]


def within(rows, b):
    return [s for s in rows if b[0] < s["z"] < b[1]]


def depths(rows):
    return np.array([s["depth"] for s in rows])


def measure(through, slot, rng):
    """Depths that the spectrum of a slot shows for true mean transmissions, limits as the
    measured ones have them."""
    through = np.asarray(through)
    seen = through + np.sqrt(slot["floor"] ** 2 + slot["shot"] * through) * rng.standard_normal(through.shape)
    return -np.log(np.maximum(seen, slot["floor"]))


def samples(through, zs, rows, n, rng):
    """n mock sets, one depth for each slot. through[line, i] is the true transmission of a
    line in the stretch at zs[i]. Slots of one quasar take the same line."""
    lines = {q: rng.integers(0, len(through), n) for q in dict.fromkeys(s["quasar"] for s in rows)}
    at = {round(z, 6): i for i, z in enumerate(zs)}
    return np.stack([measure(through[lines[s["quasar"]], at[round(s["z"], 6)]], s, rng) for s in rows], axis=1)


def _below(ordered, x):
    """Share of ordered values below x, half of those equal."""
    return 0.5 * (np.searchsorted(ordered, x, "left") + np.searchsorted(ordered, x, "right")) / len(ordered)


def distance(sets, everything, points=2000):
    """Anderson & Darling's A^2 between each row of sets and the depths of all mock sets."""
    p = np.sort(np.ravel(everything))
    x = p[np.linspace(0, len(p) - 1, min(points, len(p))).astype(int)]
    f = np.clip(_below(p, x), 0.5 / len(p), 1.0 - 0.5 / len(p))
    sets = np.atleast_2d(sets)
    return np.array([sets.shape[1] * float(np.mean((_below(np.sort(s), x) - f) ** 2 / (f * (1.0 - f)))) for s in sets])


def chance(measured, sets):
    """(A^2 of the measured depths, share of mock sets that lie farther out). Half of the sets
    say where the depths should lie, the others how far a set strays."""
    half = len(sets) // 2
    a = float(distance(measured, sets[:half])[0])
    return a, float(np.mean(distance(sets[half:], sets[:half]) >= a))


def dark(sets, rows):
    """Share of the depths that are limits, for each set."""
    top = np.array([-math.log(s["floor"]) for s in rows])
    return np.mean(np.atleast_2d(sets) >= top - 1e-9, axis=1)
