"""Sensitivity band for the unfitted Moon scaffold (task T15).

Samples the published layer radii and densities, integrates mass and moment of
inertia for each sample (all layers are constant-density shells, so this is exact),
and reports percentile bands. The reported interval describes input assumptions. The GRAIL comparison
excludes the fluid outer core from the numerator.

Each input below says where its spread comes from. Spreads marked ASSUMED are not
from a source; they are the main reason the band is wide (task T15b).
"""

import math
import random

from .constants import M_MOON_KG, R_MOON_M

FOUR_THIRDS_PI = 4.0 * math.pi / 3.0
EIGHT_FIFTEENTHS_PI = 8.0 * math.pi / 15.0

# (name, sampler kind, a, b, source)  gauss: mean, sigma; uniform: low, high
INPUTS = {
    "r_inner_core_m": ("gauss", 240e3, 10e3, "S-WEBER-2011 240+/-10 km"),
    "r_outer_core_m": ("gauss", 330e3, 20e3, "S-WEBER-2011 330+/-20 km"),
    "r_melt_top_m": ("gauss", 480e3, 15e3, "S-WEBER-2011 480+/-15 km"),
    "crust_thickness_m": ("uniform", 34e3, 43e3, "S-GRAIL-CRUST average 34-43 km"),
    "rho_inner_core": ("gauss", 8000.0, 500.0, "S-WEBER-2011 value; sigma ASSUMED"),
    "rho_outer_core": ("gauss", 5100.0, 500.0, "S-WEBER-2011 value; sigma ASSUMED"),
    "rho_melt": ("gauss", 3300.0, 60.0, "ASSUMED: slightly below mantle grain density"),
    "rho_mantle": ("gauss", 3360.0, 30.0, "S-GRAIL-CRUST value; sigma ASSUMED"),
    "rho_crust": ("gauss", 2550.0, 18.0, "S-GRAIL-CRUST 2550, mean per-estimate sigma 18"),
}


def shells(s, radius_m=R_MOON_M):
    return [
        (0.0, s["r_inner_core_m"], s["rho_inner_core"]),
        (s["r_inner_core_m"], s["r_outer_core_m"], s["rho_outer_core"]),
        (s["r_outer_core_m"], s["r_melt_top_m"], s["rho_melt"]),
        (s["r_melt_top_m"], radius_m - s["crust_thickness_m"], s["rho_mantle"]),
        (radius_m - s["crust_thickness_m"], radius_m, s["rho_crust"]),
    ]


def mass_and_inertia(s, radius_m=R_MOON_M, *, solid_only=False):
    """Return whole mass and either whole inertia or the GRAIL solid numerator."""
    sh = shells(s, radius_m)
    if any(not (0 <= a < b and math.isfinite(b) and rho > 0 and math.isfinite(rho))
           for a, b, rho in sh):
        raise ValueError("Invalid sampled geometry or density")
    mass = sum(FOUR_THIRDS_PI * (b**3 - a**3) * rho for a, b, rho in sh)
    inertia = sum(EIGHT_FIFTEENTHS_PI * (b**5 - a**5) * rho
                  for index, (a, b, rho) in enumerate(sh) if not solid_only or index != 1)
    return mass, inertia


def sample(rng):
    out = {}
    for name, (kind, a, b, _src) in INPUTS.items():
        out[name] = rng.gauss(a, b) if kind == "gauss" else rng.uniform(a, b)
    return out


def percentile(sorted_values, q):
    return sorted_values[min(len(sorted_values) - 1, int(q * len(sorted_values)))]


def run(n=4000, seed=20261212, radius_m=R_MOON_M):
    """Returns 2.5/50/97.5 percentiles of mass ratio (model / GM/G) and of I_s/(M R^2).

    I_s/(M R^2) uses the measured mass M = GM/G, so it compares directly with GRAIL.
    """
    if type(n) is not int or n < 1:
        raise ValueError('Positive sample count required')
    rng = random.Random(seed)
    ratios, moi = [], []
    for _ in range(n):
        m, i = mass_and_inertia(sample(rng), radius_m, solid_only=True)
        ratios.append(m / M_MOON_KG)
        moi.append(i / (M_MOON_KG * radius_m**2))
    ratios.sort()
    moi.sort()
    band = lambda v: tuple(percentile(v, q) for q in (0.025, 0.5, 0.975))
    return {"mass_ratio": band(ratios), "i_mr2": band(moi), "n": n, "seed": seed,
            "numerator": "solid, fluid outer core excluded"}
