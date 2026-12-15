"""Ready-made bodies built from data/layers.csv."""

from .body import Body, layers_from_csv
from .constants import M_MOON_KG, R_EARTH_M, R_MOON_M


def build_earth():
    """Earth from core to the top of the atmosphere (100 km). Surface radius excludes the air."""
    return Body("earth", layers_from_csv("earth"), R_EARTH_M)


def build_moon():
    """Moon with the mantle density solved so the total mass matches M_MOON_KG (= JPL GM / G).

    The match is a closure fit, not a test of the mantle density. Use this model for
    loads and orbits, where the total mass must be exact.
    """
    return Body("moon", layers_from_csv("moon"), R_MOON_M, mass_target_kg=M_MOON_KG)


def build_moon_scenario(core, crust, thickness_km, radius="jpl", dr_m=500.):
    """Opt-in T15 alternative, sampled by the existing Body integrator."""
    from .lunar import as_body, scenario
    shells, _ = scenario(core, crust, thickness_km, radius)
    return as_body(shells, dr_m)


def build_moon_independent():
    """Constant-density scaffold with sourced and assumed layer values.

    No density is refitted locally. The sensitivity bands reflect assigned priors.
    """
    return Body("moon_independent", layers_from_csv("moon_independent"), R_MOON_M)
