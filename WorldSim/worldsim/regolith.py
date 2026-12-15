"""Lunar regolith mechanics: the ground a base is built on (standard library only).

Design-reference soil column for the top metre or so of mature lunar regolith, plus the
standard soil-mechanics checks an engineer runs on it: overburden stress, shear strength,
bearing capacity of a footing, sinkage of a pad or wheel under a given pressure, and the
height a vertical cut stands. Depth z is in metres below the surface everywhere.

Sources (DATA_SOURCES.md):
  S-CONNOLLY-CARRIER-2022  Connolly & Carrier, "An Engineering Guide to Lunar Geotechnical
                           Properties", IEEE Aerospace Conf. 2022 (NASA NTRS 20220014634).
                           Density hyperbola eq. (1), specific gravity 3.1, cohesion curve
                           (Fig. 7) and frictional-strength curve (Fig. 8), 1 m footing check.
  S-CONNOLLY-CARRIER-2023  LPSC 2023 abstract (NTRS 20220018853): non-linear Winkler model
                           q = k d^n, n = 1.86, k = 163 Pa/mm^1.86, log10 k sd 0.485.
  S-MITCHELL-1972-A16      Apollo 16 Preliminary Science Report ch. 8, soil mechanics
                           (NASA SP-315, in PDS a16l-l-lsrp-2_3-soil-mechanics-v1): cohesion
                           0.1-1.0 kPa and friction 30-50 deg most probable for the surface,
                           mean surface porosity 43.3 % (Houston et al.), slopes 46-47 %.
  S-LUNAR-REGOLITH-DB      Gasteiner, Murdoch, D'Angelo 2026 open database (arXiv 2602.03829):
                           every Surveyor, Luna, Apollo, Lunokhod and later value, used by
                           tools/regolith_validation.py as the measured band.

The cohesion and frictional curves were read from the vector drawing inside the NASA PDF
(89 points each, exact to the drawing; no hand digitising), then thinned to every 4th point
here; linear interpolation stays within 0.04 kPa of the full curve (tests/test_regolith.py).
Below 0.80 m (the end of the published curves) cohesion and friction angle are held at their
0.80 m values: flagged as extrapolation by `beyond_published_depth`.
"""

import math

from worldsim.constants import GM_MOON_M3_S2, R_MOON_M

G_SURFACE = GM_MOON_M3_S2 / R_MOON_M ** 2      # 1.624 m/s^2, mean surface gravity
RHO_WATER = 1000.0

# --- composition-independent soil constants -------------------------------------------
SPECIFIC_GRAVITY = 3.1             # S-CONNOLLY-CARRIER-2022: 2.3 to >3.2, average about 3.1
SPECIFIC_GRAVITY_RANGE = (2.3, 3.2)
MEDIAN_GRAIN_UM = 70.0             # S-CONNOLLY-CARRIER-2022: median 40-130 um, average 70 um
MEDIAN_GRAIN_RANGE_UM = (40.0, 130.0)
FINER_THAN_20UM_FRACTION = (0.10, 0.20)
PUBLISHED_DEPTH_LIMIT_M = 0.80     # end of the published c and friction curves

# --- density: eq. (1), z in cm ---------------------------------------------------------
RHO_DEEP = 1920.0                  # kg/m^3, asymptote
RHO_Z1_CM, RHO_Z2_CM = 12.2, 18.0


def density(z):
    """Bulk density (kg/m^3) at depth z (m): 1920 (z + 12.2) / (z + 18), z in cm."""
    zc = max(z, 0.0) * 100.0
    return RHO_DEEP * (zc + RHO_Z1_CM) / (zc + RHO_Z2_CM)


def porosity(z, gs=SPECIFIC_GRAVITY):
    return 1.0 - density(z) / (gs * RHO_WATER)


def void_ratio(z, gs=SPECIFIC_GRAVITY):
    n = porosity(z, gs)
    return n / (1.0 - n)


def overburden(z, g=G_SURFACE):
    """Vertical stress (Pa) at depth z from the soil above, integrated exactly.

    integral of 1920 (z+12.2)/(z+18) dz (cm) = 1920 [z - 5.8 ln((z+18)/18)]."""
    zc = max(z, 0.0) * 100.0
    mass_per_cm2 = RHO_DEEP * (zc - (RHO_Z2_CM - RHO_Z1_CM) * math.log((zc + RHO_Z2_CM) / RHO_Z2_CM))
    return mass_per_cm2 / 100.0 * g        # (kg/m^3 * cm) -> kg/m^2 needs /100


# --- strength curves (S-CONNOLLY-CARRIER-2022 Figs. 7 and 8) ---------------------------
# (depth cm, cohesion kPa)
_COHESION = [
    (0.0, 0.0), (0.18, 0.028), (0.93, 0.112), (2.16, 0.392), (5.19, 1.070), (8.21, 1.570),
    (12.17, 2.018), (16.11, 2.315), (20.21, 2.523), (24.15, 2.678), (28.10, 2.798),
    (32.20, 2.891), (36.14, 2.966), (40.24, 3.032), (44.18, 3.086), (48.14, 3.130),
    (52.24, 3.170), (56.17, 3.201), (60.12, 3.232), (64.21, 3.259), (68.17, 3.285),
    (72.11, 3.303), (76.21, 3.325), (80.14, 3.343)]
# (depth cm, frictional strength sigma tan(phi) kPa), as drawn by the authors
_FRICTIONAL = [
    (0.0, 0.0), (0.56, 0.013), (1.78, 0.045), (4.81, 0.141), (7.83, 0.246), (11.79, 0.393),
    (15.89, 0.547), (19.82, 0.710), (23.91, 0.869), (27.85, 1.035), (31.81, 1.197),
    (35.90, 1.364), (39.83, 1.530), (43.93, 1.697), (47.86, 1.867), (51.82, 2.033),
    (55.91, 2.203), (59.85, 2.370), (63.95, 2.540), (67.87, 2.710), (71.97, 2.876),
    (75.93, 3.046), (79.86, 3.217)]


def _interp(table, zc):
    if zc >= table[-1][0]:
        return table[-1][1]
    for (z0, v0), (z1, v1) in zip(table, table[1:]):
        if zc <= z1:
            return v0 + (v1 - v0) * (zc - z0) / (z1 - z0)
    return table[-1][1]


def beyond_published_depth(z):
    return z > PUBLISHED_DEPTH_LIMIT_M


# Two strength profiles. "reference" is the NASA design curve above. "low" is the lower
# quartile of every cohesion and friction value in S-LUNAR-REGOLITH-DB (82 cohesion and 83
# friction values from Surveyor, Luna, Lunokhod, Apollo in-situ and sample tests; midpoint of
# each reported range), held constant with depth: use it where a design must not rely on the
# reference strength. Recomputed from the database by tools/regolith_validation.py.
PROFILES = ("reference", "low")
LOW_COHESION_PA = 425.0
LOW_FRICTION_DEG = 30.0


def _check(profile):
    if profile not in PROFILES:
        raise ValueError(f"profile must be one of {PROFILES}")


def cohesion(z, profile="reference"):
    """Cohesion (Pa) at depth z (m). Held at the 0.80 m value below 0.80 m."""
    _check(profile)
    if profile == "low":
        return LOW_COHESION_PA
    return 1000.0 * _interp(_COHESION, max(z, 0.0) * 100.0)


_PHI_SURFACE_DEG = 48.6      # back-calculated at 0.6 cm; see friction_angle


def friction_angle(z, profile="reference"):
    """Friction angle (deg) at depth z (m): back-calculated from the authors' frictional
    curve divided by this module's overburden. Gives 49 deg near the surface, 55 deg at
    12 cm and 55.8-56.0 deg from 20 to 80 cm (the paper's text says the angle approaches
    55 deg); held at the 0.80 m value below that."""
    _check(profile)
    if profile == "low":
        return LOW_FRICTION_DEG
    zc = min(max(z, 0.0) * 100.0, _FRICTIONAL[-1][0])
    if zc < 0.56:
        return _PHI_SURFACE_DEG
    s = overburden(zc / 100.0, g=1.0) * G_SURFACE / 1000.0     # kPa
    return math.degrees(math.atan(_interp(_FRICTIONAL, zc) / s))


def shear_strength(z, normal_stress=None, profile="reference"):
    """Mohr-Coulomb strength (Pa) at depth z; normal stress defaults to the overburden."""
    sn = overburden(z) if normal_stress is None else normal_stress
    return cohesion(z, profile) + sn * math.tan(math.radians(friction_angle(z, profile)))


def average_over(f, z0, z1, n=200):
    h = (z1 - z0) / n
    return sum(f(z0 + (k + 0.5) * h) for k in range(n)) / n


# --- foundations -------------------------------------------------------------------------

def bearing_factors(phi_deg):
    """Vesic (1973) bearing-capacity factors Nc, Nq, N_gamma."""
    t = math.radians(phi_deg)
    nq = math.exp(math.pi * math.tan(t)) * math.tan(math.pi / 4 + t / 2) ** 2
    nc = (nq - 1.0) / math.tan(t) if phi_deg > 0 else 5.14
    ng = 2.0 * (nq + 1.0) * math.tan(t)
    return nc, nq, ng


def bearing_capacity(width, length=None, embed=0.0, g=G_SURFACE, phi_offset_deg=0.0, profile="reference"):
    """Ultimate bearing pressure (Pa) of a rectangular footing width x length (m), base at
    depth `embed`, general shear failure, Vesic factors with Vesic shape factors (depth
    factors left out, which is conservative). Soil c, phi, density are averaged from the
    base down to one footing width below it, the usual practice for a layered profile.
    phi_offset_deg shifts phi, to show how sensitive the answer is.
    Returns (q_ult_Pa, details dict)."""
    length = width if length is None else length
    b, l = min(width, length), max(width, length)
    z0, z1 = embed, embed + b
    c = average_over(lambda z: cohesion(z, profile), z0, z1)
    phi = average_over(lambda z: friction_angle(z, profile), z0, z1) + phi_offset_deg
    gamma = average_over(density, z0, z1) * g
    q = overburden(embed, g)
    nc, nq, ng = bearing_factors(phi)
    sc = 1.0 + (b / l) * (nq / nc)
    sq = 1.0 + (b / l) * math.tan(math.radians(phi))
    sg = 1.0 - 0.4 * (b / l)
    qult = c * nc * sc + q * nq * sq + 0.5 * gamma * b * ng * sg
    return qult, {"c_pa": c, "phi_deg": phi, "gamma_n_m3": gamma, "Nc": nc, "Nq": nq, "Ngamma": ng,
                  "beyond_published_depth": beyond_published_depth(z1)}


# --- sinkage under a pad, boot or wheel (S-CONNOLLY-CARRIER-2023) ------------------------
WINKLER_N = 1.86
WINKLER_K_PA_MM_N = 163.0           # median: 10**2.21 = 162 (abstract gives 163)
WINKLER_LOG10K_SD = 0.485           # combined bootprint + Lunokhod cone data


def sinkage(pressure_pa, percentile=50.0):
    """Depth (m) a flat plate sinks under pressure, q = k d^n. percentile is of soil
    stiffness k across the measured sites (5 = soft spot, so deeper sinkage)."""
    zq = _norm_ppf(percentile / 100.0)
    k = WINKLER_K_PA_MM_N * 10 ** (zq * WINKLER_LOG10K_SD)
    return (pressure_pa / k) ** (1.0 / WINKLER_N) / 1000.0


def _norm_ppf(p):
    """Inverse standard normal CDF (standard library)."""
    if not 0.0 < p < 1.0:
        raise ValueError("percentile must be between 0 and 100")
    from statistics import NormalDist
    return NormalDist().inv_cdf(p)


# --- excavation -------------------------------------------------------------------------

def vertical_cut_height(g=G_SURFACE, tension_crack=True, iterations=60, profile="reference"):
    """Height (m) a vertical trench wall stands (Rankine/Terzaghi):
    H = 4 c / gamma * tan(45 + phi/2), halved if a tension crack is allowed for (the usual
    design assumption). c, phi and gamma are averaged over the wall height, so the height
    is found by fixed-point iteration."""
    h = 1.0
    for _ in range(iterations):
        c = average_over(lambda z: cohesion(z, profile), 0.0, h)
        phi = average_over(lambda z: friction_angle(z, profile), 0.0, h)
        gamma = average_over(density, 0.0, h) * g
        new = (2.0 if tension_crack else 4.0) * c / gamma * math.tan(math.radians(45 + phi / 2))
        if abs(new - h) < 1e-6:
            break
        h = new
    return h


def column(depths_m=(0.0, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50, 0.80, 1.0, 2.0, 3.0)):
    """Table of the soil column (rows of dicts) for reports and CSV."""
    rows = []
    for z in depths_m:
        rows.append({"depth_m": z, "density_kg_m3": round(density(z), 1),
                     "porosity_pct": round(100 * porosity(z), 1),
                     "overburden_kpa": round(overburden(z) / 1000, 3),
                     "cohesion_kpa": round(cohesion(z) / 1000, 3),
                     "friction_deg": round(friction_angle(z), 1),
                     "shear_strength_kpa": round(shear_strength(z) / 1000, 3),
                     "extrapolated": beyond_published_depth(z)})
    return rows
