"""Run the whole simulation and return one JSON-friendly dict, plus CSV writers."""

import csv
from pathlib import Path

from . import __version__
from .atoms import atoms_by_zone, total_atoms, totals_by_element
from .bodies import build_earth, build_moon
from .composition import load_elements, load_zones
from .earthmoon import (
    barycenter_from_earth_centre_m,
    earth_gravity_at_moon,
    force_on_moon_n,
    lunar_tidal_acceleration_at_earth,
    orbital_period_days,
)
from .hemispheres import grid_cells, hemisphere_report
from .moonbase import habitat_loads, shield_depth_m

HEMISPHERES = ["north", "south", "east", "west", ("pole", 47.2, -1.6)]


def _body_summary(body, zone_table):
    return {
        "solid_mass_kg": body.solid_mass,
        "total_model_mass_kg": body.total_mass,
        "surface_gravity_m_s2": body.surface_gravity,
        "central_pressure_GPa": body.central_pressure / 1e9,
        "c_over_mr2": body.c_over_mr2(),
        "layer_masses_kg": body.layer_masses(),
        "zone_masses_kg": body.zone_masses(),
        "total_atoms": total_atoms(zone_table),
        "untracked_mass_kg": sum(z["untracked_kg"] for z in zone_table.values()),
    }


def run_all():
    elements = load_elements()
    zones = load_zones(elements)
    earth, moon = build_earth(), build_moon()
    earth_atoms = atoms_by_zone(earth, zones, elements)
    moon_atoms = atoms_by_zone(moon, zones, elements)

    earth_summary = _body_summary(earth, earth_atoms)
    moon_summary = _body_summary(moon, moon_atoms)
    moon_summary["mantle_density_kg_m3"] = next(
        l.p[0] for l in moon.layers if l.name == "mantle"
    )
    from .bodies import build_moon_independent
    from .constants import M_MOON_KG, R_MOON_M, moon_i_mr2_grail_at
    from .interior_check import run as interior_band
    indep = build_moon_independent()
    band = interior_band()
    moon_summary["solid_I_over_MR2"] = moon.solid_moon_inertia() / (M_MOON_KG * R_MOON_M**2)
    moon_summary["independent_check_T15"] = {
        "interpretation": "Unfitted local scaffold. Assumed input distributions, no calibrated confidence level.",
        "samples": band["n"], "seed": band["seed"],
        "numerator": band["numerator"],
        "mass_kg": indep.solid_mass,
        "mass_ratio_to_gm_over_g": indep.solid_mass / M_MOON_KG,
        "mass_ratio_band_95": band["mass_ratio"],
        "whole_i_mr2_using_measured_mass": indep.moment_of_inertia() / (M_MOON_KG * R_MOON_M**2),
        "i_mr2_using_measured_mass": indep.solid_moon_inertia() / (M_MOON_KG * R_MOON_M**2),
        "i_mr2_band_95": band["i_mr2"],
        "i_mr2_grail_at_model_radius": moon_i_mr2_grail_at(R_MOON_M),
    }

    cells = grid_cells(10.0, 10.0)
    hemispheres = [
        hemisphere_report(cells, spec, earth_summary["total_model_mass_kg"], earth_summary["total_atoms"])
        for spec in HEMISPHERES
    ]

    m_e, m_m = earth.solid_mass, moon.solid_mass
    system = {
        "barycenter_from_earth_centre_km": barycenter_from_earth_centre_m(m_e, m_m) / 1000.0,
        "orbital_period_days": orbital_period_days(m_e, m_m),
        "earth_gravity_at_moon_m_s2": earth_gravity_at_moon(m_e),
        "force_on_moon_N": force_on_moon_n(m_e, m_m),
        "lunar_tidal_acceleration_at_earth_m_s2": lunar_tidal_acceleration_at_earth(m_m),
    }

    return {
        "worldsim_version": __version__,
        "earth": earth_summary,
        "moon": moon_summary,
        "earth_moon_system": system,
        "hemispheres_earth": hemispheres,
        "moon_base": {
            "moon_surface_gravity_m_s2": moon.surface_gravity,
            "shield_depth_m_for_20_g_cm2": shield_depth_m(),
            "habitat_loads": habitat_loads(moon.surface_gravity),
        },
        "zones": {z: {"tracked": v["tracked"], "confidence": v["confidence"]} for z, v in zones.items()},
        "_objects": {
            "earth": earth, "moon": moon, "earth_atoms": earth_atoms, "moon_atoms": moon_atoms,
            "zones": zones, "cells": cells,
        },
    }


def _write(path, rows, fields):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def write_outputs(result, out_dir):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    objs = result["_objects"]

    for name in ("earth", "moon"):
        rows = objs[name].profile_rows()
        _write(out / f"{name}_profile.csv", rows, list(rows[0]))

    for name in ("earth", "moon"):
        table = objs[f"{name}_atoms"]
        rows = []
        for zone, data in table.items():
            for element, vals in data["elements"].items():
                rows.append(
                    {"zone": zone, "element": element, "mass_kg": vals["mass_kg"], "atoms": vals["atoms"]}
                )
        _write(out / f"{name}_atoms_by_zone_element.csv", rows, ["zone", "element", "mass_kg", "atoms"])
        totals = totals_by_element(table)
        trows = [
            {"element": el, "mass_kg": v["mass_kg"], "atoms": v["atoms"]}
            for el, v in sorted(totals.items(), key=lambda kv: -kv[1]["atoms"])
        ]
        _write(out / f"{name}_atoms_totals.csv", trows, ["element", "mass_kg", "atoms"])

    total_mass = result["earth"]["total_model_mass_kg"]
    total_at = result["earth"]["total_atoms"]
    grid_rows = []
    for cell in objs["cells"]:
        grid_rows.append(
            {
                "lat": cell["lat"], "lon": cell["lon"],
                "solid_angle_sr": cell["solid_angle_sr"],
                "column_mass_kg": total_mass * cell["area_fraction"],
                "column_atoms": total_at * cell["area_fraction"],
            }
        )
    _write(out / "earth_grid_10deg.csv", grid_rows, list(grid_rows[0]))

    import json

    from .lunar_audit import run as audit
    from .explorer import build as build_explorer
    result["lunar_audit"] = audit(out)
    build_explorer(out)
    from .surface import build as build_surface
    build_surface(out)
    from .crust import build as build_crust
    from .grail import replay as fit_crust
    rows = fit_crust()
    _write(out / "grail_mantles.csv", rows, list(rows[0]))
    result["grail_crust"] = {
        "archive": "https://doi.org/10.5281/zenodo.997347",
        "fits": len(rows),
        "model_count": len({v["model"] for v in rows}),
        "far_minus_near_km": {str(v["model"]): v["far_km"] - v["near_km"] for v in rows},
        "interpretation": "Gravity-derived models. Mass and solid moment are fit inputs."
    }
    build_crust(out)
    from .moonmap import build as build_map, has_evidence
    if has_evidence():
        build_map(out)
    else:
        print("Moon map skipped: its evidence files are not in this folder (see README.md#moon-map).")
    clean = {k: v for k, v in result.items() if k != "_objects"}
    with open(out / "summary.json", "w", encoding="utf-8", newline="\r\n") as handle:
        json.dump(clean, handle, indent=2, allow_nan=False)
    return out
