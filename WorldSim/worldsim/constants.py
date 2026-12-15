"""Physical constants and reference values. SI units; the suffix names the unit.

Masses are DERIVED, not entered: spacecraft tracking measures GM (gravitational
constant times mass) far more precisely than G itself, so GM is the primary input
and mass = GM / G. Every sourced value lists its source_id (see DATA_SOURCES.md)
and its standard uncertainty as *_SIGMA. An uncertainty that is not known is left
out, never set to zero.
"""

import math

# --- Fundamental constants -------------------------------------------------
G = 6.67430e-11               # m^3 kg^-1 s^-2   S-CODATA-2022 (same value as CODATA 2018)
G_SIGMA = 0.00015e-11         # standard uncertainty, relative 2.2e-5
N_A = 6.02214076e23           # 1/mol, exact by SI definition (S-SI-2019)

# --- Moon ------------------------------------------------------------------
GM_MOON_M3_S2 = 4902.800e9        # S-JPL-SAT-PHYS: 4902.800 +/- 0.001 km^3/s^2, ephemeris DE440
GM_MOON_SIGMA_M3_S2 = 0.001e9
R_MOON_M = 1737.4e3               # S-JPL-SAT-PHYS: volumetric mean radius 1737.4 +/- 0.1 km
R_MOON_SIGMA_M = 0.1e3
MOON_MEAN_DENSITY_REF_KG_M3 = 3344.0  # S-JPL-SAT-PHYS: 3.344 +/- 0.001 g/cm^3
MOON_MEAN_DENSITY_REF_SIGMA_KG_M3 = 1.0

M_MOON_KG = GM_MOON_M3_S2 / G     # 7.345789e22 kg (derived)

# Second radius, kept beside JPL's. The LOLA topographic mean radius used by GRAIL
# (S-GRAIL-INTERIOR) is 1737.151 km, 0.249 km (2.5 JPL sigma) below JPL's 1737.4 km.
# The model surface stays at R_MOON_M until the difference is explained (task T3d).
R_MOON_LOLA_M = 1737.151e3

# GRAIL moment of inertia (S-GRAIL-INTERIOR, Williams et al. 2014): solid-Moon mean
# I/MR^2 = 0.392728 +/- 0.000012 at R = 1738 km. Rescaled to another radius as
# I/MR^2 * (1738/R)^2; at 1737.151 km the paper itself gives 0.393112.
MOON_I_MR2_GRAIL = 0.392728
MOON_I_MR2_GRAIL_SIGMA = 0.000012
MOON_I_MR2_GRAIL_REF_RADIUS_M = 1738.0e3
MOON_MEAN_DENSITY_GRAIL_KG_M3 = 3345.56   # S-GRAIL-INTERIOR eq. 2, with R = 1737.151 km
MOON_MEAN_DENSITY_GRAIL_SIGMA_KG_M3 = 0.40


# Degree-2 tidal Love number k2 (monthly term). Newest: Goossens et al. 2024 (GRAIL + LRO
# tracking, S-GOOSSENS-2024): 0.024053 +/- 0.00022; also a yearly k2 0.025909 +/- 0.00070.
# Older value kept as a record: Williams et al. 2014 / Williams and Boggs 2015: 0.02416 +/- 0.00022.
MOON_K2_MONTHLY = 0.024053
MOON_K2_MONTHLY_SIGMA = 0.00022
MOON_K2_YEARLY = 0.025909
MOON_K2_YEARLY_SIGMA = 0.00070
MOON_K2_WILLIAMS_2014 = 0.02416


def moon_i_mr2_grail_at(radius_m):
    """GRAIL solid-Moon I/MR^2 expressed with a different reference radius."""
    return MOON_I_MR2_GRAIL * (MOON_I_MR2_GRAIL_REF_RADIUS_M / radius_m) ** 2

# Kept as records, not used by the model. Do not average them in.
M_MOON_LEGACY_KG = 7.342e22           # v0.1.0 value; source unknown; 0.052% below GM/G
M_MOON_NASA_FACTSHEET_KG = 7.346e22   # S-NASA-MOON-FACT, rounded to 4 figures (agrees with GM/G)

# --- Earth -----------------------------------------------------------------
GM_EARTH_M3_S2 = 398600.435507e9  # S-JPL-ASTRO-PAR: DE440 Earth GM, km^3/s^2 (no sigma on that page)
R_EARTH_M = 6.371e6               # volumetric mean radius; PREM surface (S-PREM)
M_EARTH_KG = GM_EARTH_M3_S2 / G   # 5.97217e24 kg (derived); NASA Earth fact sheet: 5.9722e24

# --- Earth-Moon system -----------------------------------------------------
EARTH_MOON_DISTANCE_M = 3.844e8   # mean distance, centre to centre (general knowledge; T3 follow-up)
MOON_SIDEREAL_PERIOD_DAYS = 27.321661  # S-LANG-1992 via S-NASA-LUNAR-LOD (mean sidereal month)
MOON_SYNODIC_PERIOD_DAYS = 29.530589   # S-LANG-1992 via S-NASA-LUNAR-LOD (mean synodic month)

# --- Reference values used only by tests as cross-checks -------------------
PREM_CENTRAL_PRESSURE_GPA = 363.85   # S-PREM
EARTH_C_OVER_MR2 = 0.3307            # general knowledge
MOON_C_OVER_MR2 = 0.393              # general knowledge; NASA fact sheet rounds to 0.394


def mass_from_gm(gm, gm_sigma=None, g=G, g_sigma=G_SIGMA):
    """Mass = GM / G, with its standard uncertainty when gm_sigma is given.

    Assumes the GM and G uncertainties are independent (they come from unrelated
    measurements), so relative uncertainties add in quadrature.
    Returns (mass_kg, sigma_kg or None).
    """
    mass = gm / g
    if gm_sigma is None:
        return mass, None
    rel = math.hypot(gm_sigma / gm, g_sigma / g)
    return mass, mass * rel


def surface_gravity_from_gm(gm, radius_m, gm_sigma=None, radius_sigma_m=None):
    """g = GM / R^2. Uses GM directly, so G's uncertainty never enters.

    Returns (g_m_s2, sigma or None). The sigma needs both input sigmas.
    """
    g_surface = gm / radius_m**2
    if gm_sigma is None or radius_sigma_m is None:
        return g_surface, None
    rel = math.hypot(gm_sigma / gm, 2.0 * radius_sigma_m / radius_m)
    return g_surface, g_surface * rel
