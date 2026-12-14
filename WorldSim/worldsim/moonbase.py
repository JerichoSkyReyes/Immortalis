"""Hook from the planet models to the moon base lists and loads.

Uses the Moon's own surface gravity from the layered model, not a typed-in 1.62.
The earlier master list lives in data/moon_base/jericho_moon_base_master.csv.
"""

from .data import read_csv

HABITAT_PRESSURE_KPA = 101.3
SHIELD_GOAL_G_CM2 = 20.0      # NASA suggested solar-particle shielding goal (see DATA_SOURCES.md)
REGOLITH_DENSITY_KG_M3 = 1734.0  # Project Chrono CRM lunar example value


def load_master_list():
    return read_csv("moon_base/jericho_moon_base_master.csv")


def shield_depth_m(density_kg_m3=REGOLITH_DENSITY_KG_M3, goal_g_cm2=SHIELD_GOAL_G_CM2):
    """Depth of soil that gives `goal_g_cm2` of shielding. 1 g/cm2 = 10 kg/m2."""
    return goal_g_cm2 * 10.0 / density_kg_m3


def overburden_kpa(depth_m, gravity_m_s2, density_kg_m3=REGOLITH_DENSITY_KG_M3):
    return density_kg_m3 * gravity_m_s2 * depth_m / 1000.0


def habitat_loads(moon_gravity_m_s2, depths_m=(0.5, 1, 2, 3, 5)):
    rows = []
    for depth in depths_m:
        cover = overburden_kpa(depth, moon_gravity_m_s2)
        rows.append(
            {
                "depth_m": depth,
                "regolith_cover_kPa": cover,
                "habitat_pressure_kPa": HABITAT_PRESSURE_KPA,
                "net_outward_kPa": HABITAT_PRESSURE_KPA - cover,
            }
        )
    return rows
