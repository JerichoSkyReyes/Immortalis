"""Turn composition tables into element mass fractions.

Three input bases are supported (column `basis` in composition_inputs.csv):
  element_mass_pct    value = percent of zone mass that is this element
  compound_mass_pct   value = percent of zone mass that is this compound (oxides, water)
  compound_mole_frac  value = mole fraction of this compound (gas mixtures)

Anything the table does not list stays UNTRACKED and is reported, never hidden.
"""

import re

from .data import read_csv

_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)")


def parse_formula(formula):
    """'Al2O3' -> {'Al': 2, 'O': 3}. Raises ValueError on anything it cannot read fully."""
    tokens = list(_TOKEN.finditer(formula))
    if "".join(t.group(0) for t in tokens) != formula or not tokens:
        raise ValueError(f"cannot parse formula {formula!r}")
    counts = {}
    for token in tokens:
        element = token.group(1)
        counts[element] = counts.get(element, 0) + int(token.group(2) or 1)
    return counts


def load_elements():
    """{symbol: {'z': int, 'name': str, 'molar_mass': g/mol}}"""
    return {
        row["symbol"]: {
            "z": int(row["z"]),
            "name": row["name"],
            "molar_mass": float(row["molar_mass_g_mol"]),
        }
        for row in read_csv("elements.csv")
    }


def molar_mass(formula, elements):
    return sum(elements[el]["molar_mass"] * n for el, n in parse_formula(formula).items())


def zone_element_fractions(rows, elements):
    """Convert the rows of ONE zone to {element: mass fraction of zone mass}."""
    bases = {row["basis"] for row in rows}
    if len(bases) != 1:
        raise ValueError(f"mixed bases in one zone: {bases}")
    basis = bases.pop()
    fractions = {}

    def add(element, value):
        fractions[element] = fractions.get(element, 0.0) + value

    if basis == "element_mass_pct":
        for row in rows:
            add(row["species"], float(row["value"]) / 100.0)
    elif basis == "compound_mass_pct":
        for row in rows:
            compound_mass = molar_mass(row["species"], elements)
            weight = float(row["value"]) / 100.0
            for element, count in parse_formula(row["species"]).items():
                add(element, weight * count * elements[element]["molar_mass"] / compound_mass)
    elif basis == "compound_mole_frac":
        total = sum(float(r["value"]) * molar_mass(r["species"], elements) for r in rows)
        for row in rows:
            compound_mass = molar_mass(row["species"], elements)
            weight = float(row["value"]) * compound_mass / total
            for element, count in parse_formula(row["species"]).items():
                add(element, weight * count * elements[element]["molar_mass"] / compound_mass)
    else:
        raise ValueError(f"unknown basis {basis!r}")
    return fractions


def derive_core(bulk, mantle, core_mass_fraction=0.324):
    """Core composition by mass balance: bulk = f*core + (1-f)*mantle.

    Source of f: the bulk-Earth table cited in DATA_SOURCES.md combines 0.676 of the
    bulk silicate Earth with 0.324 of the core. Negative results (rounding noise in
    the published tables) are clamped to zero, then the core is renormalised to the
    tracked total. Returns (fractions, clamped_elements).
    """
    mantle_share = 1.0 - core_mass_fraction
    core, clamped = {}, []
    for element in dict.fromkeys([*bulk, *mantle]):  # input order, not set order
        value = (bulk.get(element, 0.0) - mantle_share * mantle.get(element, 0.0)) / core_mass_fraction
        if value < 0:
            clamped.append(element)
            value = 0.0
        core[element] = value
    total = sum(core.values())
    return {el: v / total for el, v in core.items() if v > 0}, sorted(clamped)


def load_zones(elements=None):
    """Return {zone: {'fractions': {el: frac}, 'tracked': sum, 'confidence': [...]}}.

    Includes the derived 'earth_core' zone.
    """
    elements = elements or load_elements()
    rows_by_zone = {}
    for row in read_csv("composition_inputs.csv"):
        rows_by_zone.setdefault(row["zone"], []).append(row)

    zones = {}
    for zone, rows in rows_by_zone.items():
        fractions = zone_element_fractions(rows, elements)
        zones[zone] = {
            "fractions": fractions,
            "tracked": sum(fractions.values()),
            "confidence": sorted({r["confidence"] for r in rows}),
        }

    core, clamped = derive_core(zones["earth_bulk"]["fractions"], zones["earth_mantle"]["fractions"])
    zones["earth_core"] = {
        "fractions": core,
        "tracked": sum(core.values()),
        "confidence": ["derived"],
        "clamped_to_zero": clamped,
    }
    return zones
