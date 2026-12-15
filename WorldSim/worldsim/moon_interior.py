"""Task T15: test Moon interior models against the Moon's mass AND moment of inertia.

Why this exists
---------------
The main Moon scaffold (layers.csv) solves ONE mantle density so the total mass comes
out right. One number fitted to one observation proves nothing about the interior.
The Moon gives us a second, independent observation: how its mass is spread out,
measured by GRAIL as the moment of inertia. A layered model has to match both.

This module:
  1. integrates spherical shells whose density varies linearly with radius, exactly
     (closed-form integrals, no step size);
  2. compares any model with the mass (JPL GM / G) and with GRAIL's solid-Moon moment
     of inertia, using GRAIL's own radius convention;
  3. solves a two-parameter mantle (density at its top and its bottom) from those two
     observations, for comparison with alternative interior assumptions.

Important: Williams et al. (2014, section 7) adjusted two historical density models
by under 0.3% for comparison with the measured mass and solid moment. These
simplified T15 profiles are scenario inputs. Reproducing the two fitted targets
checks the calculation and leaves the interior underdetermined.

Radii in data/moon_interior_models.csv are in km. "S" means the surface radius and
"S-40" means 40 km below it, so models follow whatever surface radius is chosen.

Run:  python3 -m worldsim.moon_interior      (prints a report, writes outputs/)
"""

import argparse
import json
import math
from dataclasses import dataclass, replace
from pathlib import Path

from . import constants as _c
from .data import read_csv

FOUR_PI = 4.0 * math.pi

# --- Observed reference values (kept here so this file drops into any project copy) ---
# S-WILLIAMS-2014 (Williams et al. 2014, JGR Planets 119, 1546, doi:10.1002/2013JE004559), Sect. 5:
# mean moment of inertia of the SOLID Moon (crust + mantle + solid inner core; the fluid
# outer core is excluded), normalised with the gravity reference radius R0 = 1738 km.
GRAIL_IS_OVER_MR2 = _c.MOON_I_MR2_GRAIL
GRAIL_IS_OVER_MR2_SIGMA = _c.MOON_I_MR2_GRAIL_SIGMA
GRAIL_REFERENCE_RADIUS_M = _c.MOON_I_MR2_GRAIL_REF_RADIUS_M
# Williams 2014 Sect. 2 and S-GARCIA-2019 Sect. 2.1: LOLA mean radius, uncertain by under 1 m.
# Renormalised to this radius GRAIL's value is 0.393112 (both papers state it).
LOLA_MEAN_RADIUS_M = _c.R_MOON_LOLA_M
# S-GARCIA-2019 reviews a range in selected inversions. A conditional diagnostic only.
UPPER_MANTLE_RANGE_KG_M3 = (3150.0, 3360.0)


def moon_mass_target_kg():
    """GM / G. Works with either naming used by the project copies (T3)."""
    if hasattr(_c, "GM_MOON_M3_S2"):
        gm = _c.GM_MOON_M3_S2
    elif hasattr(_c, "GM_MOON_KM3_S2"):
        gm = _c.GM_MOON_KM3_S2 * 1e9
    else:
        raise AttributeError("constants.py has no Moon GM; do task T3 first")
    return gm / _c.G


def renormalise_moment(value, from_radius_m, to_radius_m):
    """I/(M R^2) written for one reference radius, rewritten for another."""
    if any(not math.isfinite(r) or r <= 0 for r in (from_radius_m, to_radius_m)):
        raise ValueError("Positive reference radii required")
    return value * (from_radius_m / to_radius_m) ** 2


# --- Shells -----------------------------------------------------------------------
@dataclass(frozen=True)
class Shell:
    name: str
    r_in: float            # m
    r_out: float           # m
    rho_in: float          # kg/m3 at r_in
    rho_out: float         # kg/m3 at r_out
    fluid: bool = False
    zone: str = ""
    source_id: str = ""
    confidence: str = ""

    def __post_init__(self):
        if (not all(math.isfinite(x) for x in (self.r_in, self.r_out, self.rho_in, self.rho_out))
                or not 0 <= self.r_in < self.r_out or min(self.rho_in, self.rho_out) <= 0):
            raise ValueError(f"{self.name} needs positive thickness and density at finite radii")

    @property
    def slope(self):
        """d(rho)/dr in kg/m^4 (zero for a constant-density shell)."""
        width = self.r_out - self.r_in
        return 0.0 if width == 0 else (self.rho_out - self.rho_in) / width

    @property
    def intercept(self):
        """rho at r = 0 if the straight line were extended; rho(r) = intercept + slope * r."""
        return self.rho_in - self.slope * self.r_in

    def density(self, r):
        return self.rho_in + self.slope * (r - self.r_in)

    def mass(self):
        return self.mass_within(self.r_out)

    def mass_within(self, r):
        # Integrate in distance from the inner edge. Subtracting two powers
        # of planetary radii loses precision for narrow surface layers.
        a = self.r_in
        h = min(max(r, a), self.r_out) - a
        return FOUR_PI * h * (self.rho_in * (a*a + a*h + h*h/3)
                              + self.slope * h * (a*a/2 + 2*a*h/3 + h*h/4))

    def inertia(self):
        """Moment of inertia about any axis through the centre (kg m^2): (8 pi / 3) * integral rho r^4 dr."""
        a, h = self.r_in, self.r_out - self.r_in
        return 8.0 * math.pi / 3.0 * h * math.fsum(
            math.comb(4, j) * a**(4-j) * h**j
            * (self.rho_in/(j+1) + (self.rho_out-self.rho_in)/(j+2)) for j in range(5)
        )


def _radius_km(text, surface_km):
    text = text.strip().replace(" ", "")
    if text == "S":
        return surface_km
    if text.startswith("S-"):
        return surface_km - float(text[2:])
    return float(text)


def load_models(surface_radius_m=None, crust_thickness_km=None, crust_density=None):
    """Read data/moon_interior_models.csv into {model_id: [Shell, ...]} (centre first).

    crust_thickness_km and crust_density override the crust rows, for sensitivity runs.
    """
    surface_km = (_c.R_MOON_M if surface_radius_m is None else surface_radius_m) / 1000.0
    if not math.isfinite(surface_km) or surface_km <= 0:
        raise ValueError("Invalid radius")
    rows_by_model = {}
    for row in read_csv("moon_interior_models.csv"):
        rows_by_model.setdefault(row["model_id"], []).append(row)
    models = {}
    for model_id, rows in rows_by_model.items():
        moho_old = next(_radius_km(r["r_in_km"], surface_km) for r in rows if r["zone"] == "moon_crust")
        moho_new = surface_km - crust_thickness_km if crust_thickness_km is not None else moho_old
        if moho_new <= max(_radius_km(r["r_in_km"], surface_km) for r in rows if r["zone"] != "moon_crust"):
            raise ValueError(f"{model_id}: crust of {crust_thickness_km} km swallows a whole layer")
        shells = []
        for row in rows:
            r_in = _radius_km(row["r_in_km"], surface_km)
            r_out = _radius_km(row["r_out_km"], surface_km)
            r_in = moho_new if abs(r_in - moho_old) < 1e-9 else r_in      # move the Moho on both sides
            r_out = moho_new if abs(r_out - moho_old) < 1e-9 else r_out
            rho_in, rho_out = float(row["rho_in_kg_m3"]), float(row["rho_out_kg_m3"])
            if row["zone"] == "moon_crust" and crust_density is not None:
                rho_in = rho_out = crust_density
            shells.append(Shell(row["layer"], r_in * 1e3, r_out * 1e3, rho_in, rho_out, row["fluid"] == "1",
                                row["zone"], row["source_id"], row["confidence"]))
        shells.sort(key=lambda s: s.r_in)
        _check_contiguous(shells)
        models[model_id] = shells
    return models


def _check_contiguous(shells):
    if not shells:
        raise ValueError("Empty model")
    if abs(shells[0].r_in) > 1e-6:
        raise ValueError(f"first shell {shells[0].name} does not start at the centre")
    for lower, upper in zip(shells, shells[1:]):
        if abs(lower.r_out - upper.r_in) > 1e-7:
            raise ValueError(f"gap or overlap between {lower.name} and {upper.name}")
        if upper.r_in >= upper.r_out:
            raise ValueError(f"shell {upper.name} has zero or negative thickness")


def shells_from_scaffold():
    """The main project's Moon (layers.csv, mantle solved to the mass) as Shells."""
    from .bodies import build_moon
    shells = []
    for layer in build_moon().layers:
        if layer.model != "const":
            raise ValueError(f"scaffold layer {layer.name} uses model {layer.model}; only const is converted")
        rho = layer.p[0]
        shells.append(Shell(layer.name, layer.r_in, layer.r_out, rho, rho,
                            fluid=layer.fluid, zone=layer.zone,
                            source_id="layers.csv", confidence=layer.confidence))
    _check_contiguous(shells)
    return shells


# --- Summaries --------------------------------------------------------------------
def central_pressure_pa(shells, step_m=1000.0):
    """Hydrostatic pressure at the centre: integral of rho * g dr from the surface down.

    g uses the exact enclosed mass, so the only approximation is the midpoint rule in r.
    """
    _check_contiguous(shells)
    if not step_m > 0 or not math.isfinite(step_m):
        raise ValueError("Need a positive step")
    pressure = 0.0
    mass_below = []
    total = 0.0
    for s in shells:
        mass_below.append(total)
        total += s.mass()
    for s, m0 in zip(shells, mass_below):
        n = max(4, math.ceil((s.r_out - s.r_in) / step_m))
        h = (s.r_out - s.r_in) / n
        for k in range(n):
            r = s.r_in + (k + 0.5) * h
            g = _c.G * (m0 + s.mass_within(r)) / r**2
            pressure += s.density(r) * g * h
    return pressure


def summarize(shells, mass_target_kg=None):
    """Mass, moment of inertia and their misfits for one model. Nothing is fitted here."""
    _check_contiguous(shells)
    mass_target_kg = moon_mass_target_kg() if mass_target_kg is None else mass_target_kg
    if not math.isfinite(mass_target_kg) or mass_target_kg <= 0:
        raise ValueError("Invalid mass target")
    surface = shells[-1].r_out
    mass = sum(s.mass() for s in shells)
    inertia = sum(s.inertia() for s in shells)
    inertia_fluid = sum(s.inertia() for s in shells if s.fluid)
    inertia_solid = inertia - inertia_fluid
    is_norm = inertia_solid / (mass * GRAIL_REFERENCE_RADIUS_M**2)
    mantle = [s for s in shells if s.zone == "moon_mantle"]
    core_mass = sum(s.mass() for s in shells if s.zone == "moon_core")
    return {
        "surface_radius_km": surface / 1e3,
        "mass_kg": mass,
        "mass_misfit_pct": 100.0 * (mass / mass_target_kg - 1.0),
        "mean_density_kg_m3": mass / (FOUR_PI / 3.0 * surface**3),
        "I_over_MR2_whole_at_surface": inertia / (mass * surface**2),
        "Is_over_MR2_at_1738km": is_norm,
        "Is_misfit_sigma": (is_norm - GRAIL_IS_OVER_MR2) / GRAIL_IS_OVER_MR2_SIGMA,
        "Is_misfit_pct": 100.0 * (is_norm / GRAIL_IS_OVER_MR2 - 1.0),
        "fluid_core_mass_fraction": sum(s.mass() for s in shells if s.fluid) / mass,
        "core_mass_fraction": core_mass / mass,
        "fluid_inertia_fraction": inertia_fluid / inertia,
        "mantle_top_density_kg_m3": mantle[-1].rho_out if mantle else float("nan"),
        "mantle_bottom_density_kg_m3": mantle[0].rho_in if mantle else float("nan"),
        "central_pressure_GPa": central_pressure_pa(shells) / 1e9,
    }


# --- Two-constraint mantle ----------------------------------------------------------
def solve_linear_mantle(shells, mass_target_kg=None, is_target=GRAIL_IS_OVER_MR2,
                        reference_radius_m=GRAIL_REFERENCE_RADIUS_M):
    """Replace every mantle shell by ONE shell whose density is a straight line in radius,
    with its two end densities chosen so the model matches the mass AND GRAIL's
    solid-Moon moment of inertia.

    Mass and moment of inertia are both linear in the density, so this is an exact
    2 x 2 linear solve, not an iteration. Two numbers in, two numbers out: after this,
    neither mass nor moment of inertia tests the model. The tests are the mantle
    densities that come out, compared with the seismic models and with physical sense.
    Returns (new_shells, (rho_top, rho_bottom)).
    """
    _check_contiguous(shells)
    mass_target_kg = moon_mass_target_kg() if mass_target_kg is None else mass_target_kg
    if not math.isfinite(mass_target_kg) or mass_target_kg <= 0:
        raise ValueError("Invalid mass target")
    mantle = [s for s in shells if s.zone == "moon_mantle"]
    if not mantle or any(m.fluid for m in mantle):
        raise ValueError("A contiguous solid mantle is required")
    if not all(math.isfinite(q) and q > 0 for q in (reference_radius_m, is_target)):
        raise ValueError("Invalid inertia target")
    i0 = shells.index(mantle[0])
    if shells[i0:i0 + len(mantle)] != mantle:
        raise ValueError("mantle shells must be contiguous")
    r1, r2 = mantle[0].r_in, mantle[-1].r_out
    fixed = shells[:i0] + shells[i0 + len(mantle):]

    fixed_mass = sum(s.mass() for s in fixed)
    fixed_solid_inertia = sum(s.inertia() for s in fixed if not s.fluid)
    target_inertia = is_target * mass_target_kg * reference_radius_m**2

    # rho(r) = a + b r on [r1, r2]
    m_a, m_b = FOUR_PI * (r2**3 - r1**3) / 3.0, FOUR_PI * (r2**4 - r1**4) / 4.0
    i_a, i_b = 8.0 * math.pi / 15.0 * (r2**5 - r1**5), 8.0 * math.pi / 18.0 * (r2**6 - r1**6)
    rhs_m = mass_target_kg - fixed_mass
    rhs_i = target_inertia - fixed_solid_inertia
    det = m_a * i_b - m_b * i_a
    if det <= 1e-12 * abs(m_a * i_b):
        raise ValueError("Ill-conditioned mantle inversion")
    a = (rhs_m * i_b - m_b * rhs_i) / det
    b = (m_a * rhs_i - rhs_m * i_a) / det
    rho_bottom, rho_top = a + b * r1, a + b * r2
    solved = Shell("mantle_linear_solved", r1, r2, rho_bottom, rho_top, False, "moon_mantle",
                   "SOLVED-MASS-AND-MOI", "derived")
    return shells[:i0] + [solved] + shells[i0 + len(mantle):], (rho_top, rho_bottom)


def sensitivity(crust_thicknesses_km=(34.0, 40.0, 43.0), crust_densities=(2550.0, 2760.0),
                core_models=("weber2011", "garcia2011")):
    """Solve the two-constraint mantle over a grid of crust and core choices.

    Crust ranges: S-WIECZOREK-2013 (34-43 km average thickness, 2550 kg/m3 bulk density) and
    S-WILLIAMS-2014 (2760 kg/m3 average in the seismic base models).
    """
    rows = []
    for core in core_models:
        for thickness in crust_thicknesses_km:
            for density in crust_densities:
                shells = load_models(crust_thickness_km=thickness, crust_density=density)[core]
                solved, (top, bottom) = solve_linear_mantle(shells)
                summary = summarize(solved)
                mantle = next(s for s in solved if s.zone == "moon_mantle")
                rows.append({
                    "core_from": core, "crust_thickness_km": thickness, "crust_density_kg_m3": density,
                    "mantle_top_kg_m3": top, "mantle_bottom_kg_m3": bottom,
                    "mantle_gradient_kg_m3_per_100km": 100e3 * (bottom - top) / (mantle.r_out - mantle.r_in),
                    "top_in_issi_range": UPPER_MANTLE_RANGE_KG_M3[0] <= top <= UPPER_MANTLE_RANGE_KG_M3[1],
                    "central_pressure_GPa": summary["central_pressure_GPa"],
                })
    return rows


# --- Crust with porosity that closes with depth --------------------------------------
def porous_crust_shells(moho_radius_m, surface_radius_m, surface_density, grain_density, closure_depth_km):
    """Crust whose density rises in a straight line from surface_density at the surface to
    grain_density at closure_depth_km (where impact fractures have been squeezed shut), and
    stays at grain_density down to the Moho. closure_depth_km = 0 gives a uniform crust.

    If the closure depth is below the Moho, the line is cut at the Moho.
    """
    thickness = surface_radius_m - moho_radius_m
    closure = closure_depth_km * 1e3
    if not (math.isfinite(closure) and closure >= 0 and thickness > 0
            and 0 < surface_density <= grain_density and math.isfinite(grain_density)):
        raise ValueError("Invalid crust geometry, density or closure depth")
    if closure == 0.0 or surface_density == grain_density:
        return [Shell("crust", moho_radius_m, surface_radius_m, grain_density, grain_density,
                      zone="moon_crust", source_id="crust-scenario", confidence="low")]
    if closure >= thickness:
        rho_moho = surface_density + (grain_density - surface_density) * thickness / closure
        return [Shell("crust_porous", moho_radius_m, surface_radius_m, rho_moho, surface_density,
                      zone="moon_crust", source_id="crust-scenario", confidence="low")]
    r_closure = surface_radius_m - closure
    return [
        Shell("crust_compacted", moho_radius_m, r_closure, grain_density, grain_density,
              zone="moon_crust", source_id="crust-scenario", confidence="low"),
        Shell("crust_porous", r_closure, surface_radius_m, grain_density, surface_density,
              zone="moon_crust", source_id="crust-scenario", confidence="low"),
    ]


def load_crust_scenarios():
    return {row["scenario_id"]: row for row in read_csv("moon_crust_scenarios.csv")}


def with_crust_scenario(core_model, crust_thickness_km, scenario, surface_radius_m=None):
    """A model from moon_interior_models.csv with its crust replaced by a crust scenario row."""
    shells = load_models(surface_radius_m=surface_radius_m, crust_thickness_km=crust_thickness_km)[core_model]
    crust = [s for s in shells if s.zone == "moon_crust"]
    others = [s for s in shells if s.zone != "moon_crust"]
    new_crust = porous_crust_shells(crust[0].r_in, crust[-1].r_out,
                                    float(scenario["surface_density_kg_m3"]),
                                    float(scenario["grain_density_kg_m3"]),
                                    float(scenario["closure_depth_km"]))
    result = others + [replace(s, source_id=scenario.get("source_id", s.source_id),
                               confidence=scenario.get("confidence", s.confidence)) for s in new_crust]
    _check_contiguous(result)
    return result


def crust_scenario_table(core_model="weber2011", thicknesses_km=(34.0, 40.0, 43.0)):
    """Solve the two-constraint mantle under every crust scenario and thickness.

    The physical test is whether the solved uppermost mantle stays inside the ISSI range
    (S-GARCIA-2019) and whether density rises with depth.
    """
    rows = []
    for scenario_id, scenario in load_crust_scenarios().items():
        for thickness in thicknesses_km:
            shells = with_crust_scenario(core_model, thickness, scenario)
            solved, (top, bottom) = solve_linear_mantle(shells)
            crust = [s for s in solved if s.zone == "moon_crust"]
            crust_mass = sum(s.mass() for s in crust)
            crust_volume = FOUR_PI / 3.0 * (crust[-1].r_out**3 - crust[0].r_in**3)
            rows.append({
                "crust_scenario": scenario_id, "core_from": core_model, "crust_thickness_km": thickness,
                "crust_mean_density_kg_m3": crust_mass / crust_volume,
                "mantle_top_kg_m3": top, "mantle_bottom_kg_m3": bottom,
                "top_in_issi_range": UPPER_MANTLE_RANGE_KG_M3[0] <= top <= UPPER_MANTLE_RANGE_KG_M3[1],
                "density_rises_with_depth": bottom > top,
                "source_id": scenario["source_id"], "confidence": scenario["confidence"],
            })
    return rows


# --- Report -----------------------------------------------------------------------
def run(out_dir=None):
    models = load_models()
    named = {"scaffold (layers.csv)": shells_from_scaffold()}
    named.update({f"{k} (T15 approximation)": v for k, v in models.items()})
    for core in ("weber2011", "garcia2011"):
        named[f"two-constraint mantle, {core} core and crust"], _ = solve_linear_mantle(models[core])
    summaries = {name: summarize(shells) for name, shells in named.items()}
    sens = sensitivity()
    crust_rows = crust_scenario_table()
    if out_dir:
        out = Path(out_dir)
        out.mkdir(parents=True, exist_ok=True)
        with open(out / "moon_interior_summary.json", "w", encoding="utf-8", newline="\r\n") as handle:
            json.dump({
                "observed": {
                    "mass_kg_gm_over_g": moon_mass_target_kg(),
                    "grail_Is_over_MR2_at_1738km": GRAIL_IS_OVER_MR2,
                    "grail_sigma": GRAIL_IS_OVER_MR2_SIGMA,
                    "grail_at_lola_radius": renormalise_moment(GRAIL_IS_OVER_MR2, GRAIL_REFERENCE_RADIUS_M,
                                                               LOLA_MEAN_RADIUS_M),
                },
                "models": summaries,
                "sensitivity": sens,
                "crust_scenarios": crust_rows,
            }, handle, indent=2)
        _write_csv(out / "moon_interior_models.csv", [dict(model=k, **v) for k, v in summaries.items()])
        _write_csv(out / "moon_interior_sensitivity.csv", sens)
        _write_csv(out / "moon_crust_scenarios_solved.csv", crust_rows)
    return summaries, sens, crust_rows


def _write_csv(path, rows):
    import csv
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        for row in rows:
            writer.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in row.items()})


def main():
    parser = argparse.ArgumentParser(description="T15: Moon interior models vs mass and moment of inertia.")
    parser.add_argument("--out", default=str(Path(__file__).resolve().parent.parent / "outputs"))
    args = parser.parse_args()
    summaries, sens, crust_rows = run(args.out)
    print(f"Observed: mass {moon_mass_target_kg():.5e} kg (JPL GM / G);"
          f" solid-Moon Is/MR^2 {GRAIL_IS_OVER_MR2} +/- {GRAIL_IS_OVER_MR2_SIGMA} at R = 1738 km (GRAIL)\n")
    print(f"{'model':<46}{'mass':>9}{'Is/MR2':>10}{'off by':>10}{'mantle top':>12}{'bottom':>8}{'P0 GPa':>8}")
    for name, s in summaries.items():
        print(f"{name:<46}{s['mass_misfit_pct']:>+8.2f}%{s['Is_over_MR2_at_1738km']:>10.5f}"
              f"{s['Is_misfit_sigma']:>+9.0f}s{s['mantle_top_density_kg_m3']:>12.0f}"
              f"{s['mantle_bottom_density_kg_m3']:>8.0f}{s['central_pressure_GPa']:>8.2f}")
    print("\n(s = GRAIL standard deviations. Two-constraint rows match mass and Is by construction.)")
    print("\nTwo-constraint mantle over crust and core choices (kg/m3):")
    print(f"{'core':<12}{'crust km':>9}{'crust rho':>10}{'top':>8}{'bottom':>8}{'per 100 km':>11}{'top in ISSI range':>19}")
    for row in sens:
        print(f"{row['core_from']:<12}{row['crust_thickness_km']:>9.0f}{row['crust_density_kg_m3']:>10.0f}"
              f"{row['mantle_top_kg_m3']:>8.0f}{row['mantle_bottom_kg_m3']:>8.0f}"
              f"{row['mantle_gradient_kg_m3_per_100km']:>11.1f}{str(row['top_in_issi_range']):>19}")
    print("\nCrust scenarios (porosity closing with depth), Weber core, mantle solved from mass + moment (kg/m3):")
    print(f"{'scenario':<28}{'km':>4}{'crust mean':>11}{'mantle top':>11}{'bottom':>8}{'top in ISSI range':>19}")
    for row in crust_rows:
        print(f"{row['crust_scenario']:<28}{row['crust_thickness_km']:>4.0f}{row['crust_mean_density_kg_m3']:>11.0f}"
              f"{row['mantle_top_kg_m3']:>11.0f}{row['mantle_bottom_kg_m3']:>8.0f}{str(row['top_in_issi_range']):>19}")
    print(f"\nWrote moon_interior_summary.json, moon_interior_models.csv, moon_interior_sensitivity.csv,"
          f" moon_crust_scenarios_solved.csv to {args.out}")


if __name__ == "__main__":
    main()
