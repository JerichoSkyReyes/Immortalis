"""Reproduce T15, check spherical hydrostatics and quantify model dependence."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

from . import constants as c
from .data import read_csv
from .lunar import (CORES, THICKNESSES, PRESSURE_CASES, RADII, NODES, Profile,
                    alternate_mantle, scenario, as_body)
from .moon_interior import (Shell, load_crust_scenarios, run as run_table, solve_linear_mantle,
                            UPPER_MANTLE_RANGE_KG_M3)

ROOT = Path(__file__).resolve().parents[1]
TARGET = c.MOON_I_MR2_GRAIL * c.M_MOON_KG * c.MOON_I_MR2_GRAIL_REF_RADIUS_M**2


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf8") as f:
        writer = csv.DictWriter(f, fieldnames=tuple(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def verify_t15(path):
    """Compare every column of the supplied rounded table, not just a summary."""
    expected = ROOT / "evidence" / "T15_crust_supplied.csv"
    def rows(p):
        with p.open(encoding="utf8", newline="") as f:
            return list(csv.DictReader(f))
    ours, given = rows(path), rows(expected)
    if len(given) != 15 or given != ours:
        raise ArithmeticError("T15 scenario rows differ from the supplied results")
    digest = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    return dict(rows=len(given), exact_bytes=digest(path) == digest(expected),
                input_sha256=digest(expected), output_sha256=digest(path))


def gaussian_moments(shells):
    """Reintegrate with a quadrature rule independent of Shell's antiderivatives."""
    mass, solid = [], []
    for s in shells:
        h = (s.r_out-s.r_in)/2
        for node,w in NODES:
            f = (1+node)/2
            r = s.r_in+2*h*f
            dm = 4*math.pi*r*r*h*w*((1-f)*s.rho_in+f*s.rho_out)
            mass.append(dm)
            if not s.fluid:
                solid.append((2/3)*dm*r*r)
    return math.fsum(mass), math.fsum(solid)


def profile_case(core, name, thick, radius, n=128):
    shells, ode = scenario(core, name, thick, radius, n=n)
    profile = Profile(shells)
    mass, solid = gaussian_moments(shells)
    if max(abs(mass/c.M_MOON_KG-1), abs(solid/TARGET-1)) > 1e-12:
        raise ArithmeticError("Quadrature disagrees with inverse solution")
    crust = [s for s in shells if s.zone == "moon_crust"]
    mantle = next(s for s in shells if s.zone == "moon_mantle")
    volume = 4*math.pi/3*(profile.radius**3-mantle.r_out**3)
    moho = profile.at(mantle.r_out)
    top = mantle.rho_out
    lo, hi = UPPER_MANTLE_RANGE_KG_M3
    result = dict(core=core, crust=name, thickness_km=thick, radius=radius, surface_m=profile.radius,
                  mean_crust_kg_m3=math.fsum(s.mass() for s in crust)/volume,
                  mantle_top_kg_m3=top, mantle_bottom_kg_m3=mantle.rho_in,
                  in_comparison_range=lo <= top <= hi, denser_inward=mantle.rho_in > top,
                  moho_pressure_MPa=moho["pressure_Pa"]/1e6, moho_g_m_s2=moho["gravity_m_s2"],
                  central_pressure_GPa=profile.central_pressure/1e9,
                  surface_g_m_s2=profile.at(profile.radius)["gravity_m_s2"],
                  mass_residual=mass/c.M_MOON_KG-1, solid_inertia_residual=solid/TARGET-1,
                  closure_pressure_MPa=ode.get("Pc_Pa", 0.)/1e6 if ode else None,
                  pressure_segments=n if ode else None,
                  pressure_rel_error=moho["pressure_Pa"]/ode["moho_pressure_Pa"]-1 if ode else None,
                  moho_mass_rel_error=moho["mass_kg"]/ode["moho_mass_kg"]-1 if ode else None)
    return result, profile


def garcia_reference():
    """Interpolate a subset of the geodesic (right) half of corrected Table 6.

    Density is an input. Only compare outputs with published g and P columns.
    Preserve the 1 km surface layer and the two sides of each discontinuity.
    """
    rows = read_csv("garcia_density_subset.csv")
    pairs = [(float(r["radius_km"])*1e3, float(r["density_kg_m3"])) for r in rows[::-1]]
    shells = []
    for (a,x),(b,y) in zip(pairs,pairs[1:]):
        if b == a:
            continue
        zone = "moon_core" if b <= 380e3 else ("moon_mantle" if b <= 1697.1e3 else "moon_crust")
        shells.append(Shell("core" if zone=="moon_core" else f"segment_{len(shells)}",
                            a,b,x,y, zone=="moon_core",zone, "S-GARCIA-2012-T6","medium"))
    p = Profile(shells)
    results = []
    for row in read_csv("garcia_checks.csv"):
        km = float(row["radius_km"])
        v = p.at(km*1000)
        g, pr = v["gravity_m_s2"], v["pressure_Pa"]/1e9
        g_ref, pr_ref = float(row["gravity_m_s2"]), float(row["pressure_GPa"])
        results.append(dict(radius_km=km, model_g_m_s2=g, reference_g_m_s2=g_ref,
                            diff_g_m_s2=g-g_ref, model_P_GPa=pr, reference_P_GPa=pr_ref,
                            diff_P_GPa=pr-pr_ref))
    mass, solid = gaussian_moments(shells)
    fluid = shells[0].inertia()
    # Williams et al. Table 6 labels the denominator Im. Keep several normalizations
    # explicit. Neither the full nor solid-normalized ratio recovers that entry.
    result = dict(nodes=len(pairs), checks=len(results), reference_radius_m=p.radius,
                  max_abs_g_m_s2=max(abs(v["diff_g_m_s2"]) for v in results),
                  max_abs_P_GPa=max(abs(v["diff_P_GPa"]) for v in results),
                  peak_radius_g_km=max(results,key=lambda v:abs(v["diff_g_m_s2"]))["radius_km"],
                  peak_radius_P_km=max(results,key=lambda v:abs(v["diff_P_GPa"]))["radius_km"],
                  mass_ratio=mass/c.M_MOON_KG, P0_GPa=p.central_pressure/1e9,
                  solid_I_over_MR2_at_1738km=solid/(mass*c.MOON_I_MR2_GRAIL_REF_RADIUS_M**2),
                  fluid_over_whole=fluid/(fluid+solid), fluid_over_solid=fluid/solid,
                  fluid_over_measured_solid=fluid/TARGET,
                  Williams_2014_Table6_Garcia_If_over_Im=7.7e-4,
                  unresolved=True)
    # Locate the largest pressure discrepancy, then invert each observable
    # separately in a local +/- 10 km interval. Retain the listed row.
    worst = max(results,key=lambda v:abs(v["diff_P_GPa"]))
    r0 = worst["radius_km"]
    def locate(key, target):
        a,b = max(r0-10.,0.), min(r0+10.,p.radius/1e3)
        def residual(km):
            return p.at(km*1e3)[key]-target
        if residual(a)*residual(b)>0:
            return None
        for _ in range(45):
            middle = (a+b)/2
            if residual(a)*residual(middle) <= 0:
                b = middle
            else:
                a = middle
        return (a+b)/2
    result["diagnostic_only"] = {
        "listed_km": r0,
        "inverted_g_radius_km": locate("gravity_m_s2", worst["reference_g_m_s2"]),
        "inverted_P_radius_km": locate("pressure_Pa", worst["reference_P_GPa"]*1e9),
        "other_max_abs_g_m_s2": max(abs(t["diff_g_m_s2"]) for t in results if t is not worst),
        "other_max_abs_P_GPa": max(abs(t["diff_P_GPa"]) for t in results if t is not worst),
    }
    return result, results, p


def inverse_ambiguity():
    """One family at fixed mass, solid inertia, radius, crust and core."""
    shells,_ = scenario("weber2011","uniform_seismic_2760",40)
    rows = []
    for variation in (-5., 0., 5.):
        trial = alternate_mantle(shells, variation)
        m, i = gaussian_moments(trial)
        a,b = [s for s in trial if s.zone=="moon_mantle"]
        rows.append(dict(top_shift_kg_m3=variation, mantle_bottom_kg_m3=a.rho_in,
                         mantle_middle_kg_m3=a.rho_out, mantle_top_kg_m3=b.rho_out,
                         central_pressure_GPa=Profile(trial).central_pressure/1e9,
                         mass_residual=m/c.M_MOON_KG-1, solid_inertia_residual=i/TARGET-1))
    return rows


def independent_steps():
    """Midpoint Body solver vs exact mass/moment and Gaussian pressure on the same layers."""
    rows = []
    for core in CORES:
        for name in ("uniform_seismic_2760", "han2014_close10_grain2800", "pressure_20"):
            s, _ = scenario(core, name, 40)
            p = Profile(s)
            for step in (2000.,1000.,500.,250.):
                d = as_body(s, step)
                rows.append(dict(core=core, crust=name, dr_m=step,
                                 mass_rel=d.solid_mass/c.M_MOON_KG-1,
                                 solid_moment_rel=d.solid_moon_inertia()/TARGET-1,
                                 central_pressure_rel=d.central_pressure/p.central_pressure-1))
    return rows


def perturb_inputs():
    """One input at a time. No probability model for the structural choices."""
    rows = []
    for name in ("uniform_grail_2550", "uniform_seismic_2760", "besserer2014_farside"):
        baseline,_ = scenario("weber2011", name, 40)
        params = dict(G=c.G, GM=c.GM_MOON_M3_S2, Is=c.MOON_I_MR2_GRAIL)
        sigmas = dict(G=c.G_SIGMA, GM=c.GM_MOON_SIGMA_M3_S2, Is=c.MOON_I_MR2_GRAIL_SIGMA)
        for key, width in sigmas.items():
            for sign in (-1, 1):
                trial = {**params, key:params[key]+sign*width}
                _, (top, bottom) = solve_linear_mantle(baseline, trial["GM"]/trial["G"], trial["Is"])
                rows.append(dict(crust=name, varied=key, signed_sigma=sign,
                                 top_kg_m3=top, bottom_kg_m3=bottom))
    return rows


def run(out_dir):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    summaries, _, _ = run_table(out)
    receipt = verify_t15(out/"moon_crust_scenarios_solved.csv")
    cases, pressure = [], []
    names = list(load_crust_scenarios())+list(PRESSURE_CASES)
    for r in RADII:
        for core in CORES:
            for name in names:
                for h in THICKNESSES:
                    row, _ = profile_case(core,name,h,r)
                    cases.append(row)
    for name in PRESSURE_CASES:
        for n in (32,64,128,256,512):
            row,_ = profile_case(CORES[0],name,40,"jpl",n)
            pressure.append(row)
    ref, comparisons, _ = garcia_reference()
    steps = independent_steps()
    ambiguity = inverse_ambiguity()
    for k,rows in (("lunar_cases",cases), ("compaction_convergence",pressure),
                   ("mantle_ambiguity",ambiguity), ("lunar_mesh_check",steps),
                   ("garcia_benchmark", comparisons), ("lunar_input_sensitivity",perturb_inputs())):
        write_csv(out/(k+".csv"), rows)
    solved = [k for k in cases if k["in_comparison_range"] and k["denser_inward"]]
    result = dict(t15=receipt, cases=len(cases), comparison_range_kg_m3=UPPER_MANTLE_RANGE_KG_M3,
                  in_range_and_denser_inward=len(solved),
                  scaffold=summaries["scaffold (layers.csv)"], corrected_garcia=ref,
                  null_family=ambiguity,
                  interpretation="All inverted cases fit mass and solid inertia by construction.",
                  peak_constraint_residual=max(abs(x[k]) for x in cases+ambiguity
                                               for k in ("mass_residual","solid_inertia_residual")),
                  max_mesh_residual_250m={k:max(abs(x[k]) for x in steps if x["dr_m"]==250)
                                          for k in ("mass_rel","solid_moment_rel","central_pressure_rel")},
                  max_ode_pressure_residual_128=max(abs(x["pressure_rel_error"]) for x in cases
                                                    if x["pressure_segments"] is not None))
    (out/"lunar_audit.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n",encoding="utf8",newline="\r\n")
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=ROOT/"outputs")
    a = run(cli.parse_args().out)
    print(json.dumps(a,indent=2))
