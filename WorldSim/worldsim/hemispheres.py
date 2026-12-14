"""Latitude-longitude grid, hemisphere splits and per-column mass.

The base model is spherically symmetric, so every hemisphere holds exactly half of
everything. The hook `lateral_scale(lat_deg, lon_deg)` is where 3D data goes
(crust thickness, mantle plumes, ocean/land). It multiplies a column's mass; the
default of 1.0 keeps the symmetric model. Plug a real model in there.
"""

import math


def lateral_scale(lat_deg, lon_deg):  # noqa: ARG001 - hook for 3D data
    return 1.0


def grid_cells(dlat_deg=10.0, dlon_deg=10.0):
    """Equal-angle cells. Each is {lat, lon, solid_angle_sr, unit_area_fraction}."""
    cells = []
    n_lat = int(round(180.0 / dlat_deg))
    n_lon = int(round(360.0 / dlon_deg))
    dlon = math.radians(dlon_deg)
    for i in range(n_lat):
        lat_lo = -90.0 + i * dlat_deg
        lat_hi = lat_lo + dlat_deg
        band = dlon * (math.sin(math.radians(lat_hi)) - math.sin(math.radians(lat_lo)))
        for j in range(n_lon):
            lon_lo = -180.0 + j * dlon_deg
            cells.append(
                {
                    "lat": lat_lo + dlat_deg / 2.0,
                    "lon": lon_lo + dlon_deg / 2.0,
                    "solid_angle_sr": band,
                    "area_fraction": band / (4.0 * math.pi),
                }
            )
    return cells


def in_hemisphere(cell, spec):
    """spec: 'north' | 'south' | 'east' | 'west' | ('pole', lat_deg, lon_deg)."""
    lat, lon = cell["lat"], cell["lon"]
    if spec == "north":
        return lat > 0
    if spec == "south":
        return lat < 0
    if spec == "east":
        return lon > 0
    if spec == "west":
        return lon < 0
    if isinstance(spec, tuple) and spec[0] == "pole":
        _, plat, plon = spec
        a, b = math.radians(lat), math.radians(plat)
        dlon = math.radians(lon - plon)
        cos_angle = math.sin(a) * math.sin(b) + math.cos(a) * math.cos(b) * math.cos(dlon)
        return cos_angle > 0
    raise ValueError(f"unknown hemisphere spec {spec!r}")


def hemisphere_report(cells, spec, total_mass_kg, total_atoms):
    selected = [c for c in cells if in_hemisphere(c, spec)]
    fraction = sum(c["area_fraction"] * lateral_scale(c["lat"], c["lon"]) for c in selected)
    return {
        "hemisphere": spec if isinstance(spec, str) else f"pole@{spec[1]},{spec[2]}",
        "cells": len(selected),
        "area_fraction": fraction,
        "mass_kg": total_mass_kg * fraction,
        "atoms": total_atoms * fraction,
    }
