"""Count atoms per element in every zone of a body.

atoms = mass_kg * 1000 / molar_mass_g_per_mol * N_A

This is a composition-weighted estimate. It tracks only the elements listed in
composition_inputs.csv; the rest of each zone's mass is reported as untracked.
"""

from .constants import N_A


def atoms_by_zone(body, zones, elements):
    """Return {zone: {'mass_kg', 'untracked_kg', 'elements': {el: {'mass_kg','atoms'}}}}."""
    result = {}
    for zone, zone_mass in body.zone_masses().items():
        if zone not in zones:
            raise KeyError(f"zone {zone!r} has no composition in composition_inputs.csv")
        fractions = zones[zone]["fractions"]
        per_element = {}
        for element, fraction in fractions.items():
            mass_kg = zone_mass * fraction
            atoms = mass_kg * 1000.0 / elements[element]["molar_mass"] * N_A
            per_element[element] = {"mass_kg": mass_kg, "atoms": atoms}
        result[zone] = {
            "mass_kg": zone_mass,
            "untracked_kg": zone_mass * (1.0 - zones[zone]["tracked"]),
            "elements": per_element,
        }
    return result


def totals_by_element(zone_table):
    """{element: {'mass_kg','atoms'}} summed over all zones."""
    out = {}
    for data in zone_table.values():
        for element, values in data["elements"].items():
            slot = out.setdefault(element, {"mass_kg": 0.0, "atoms": 0.0})
            slot["mass_kg"] += values["mass_kg"]
            slot["atoms"] += values["atoms"]
    return out


def total_atoms(zone_table):
    return sum(v["atoms"] for v in totals_by_element(zone_table).values())
