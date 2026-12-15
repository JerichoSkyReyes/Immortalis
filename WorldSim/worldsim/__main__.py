"""python -m worldsim [--out outputs]  : run everything, print a report, write CSV/JSON."""

import argparse
from pathlib import Path

from .atoms import totals_by_element
from .report import run_all, write_outputs


def main():
    parser = argparse.ArgumentParser(description="Jericho WorldSim: Earth then Moon.")
    parser.add_argument("--out", default=str(Path(__file__).resolve().parent.parent / "outputs"))
    args = parser.parse_args()

    result = run_all()
    out = write_outputs(result, args.out)
    earth, moon, system = result["earth"], result["moon"], result["earth_moon_system"]
    objs = result["_objects"]

    print("EARTH (layered PREM model, core to 100 km up)")
    print(f"  mass below surface   {earth['solid_mass_kg']:.4e} kg")
    print(f"  surface gravity      {earth['surface_gravity_m_s2']:.4f} m/s^2")
    print(f"  central pressure     {earth['central_pressure_GPa']:.1f} GPa")
    print(f"  C/MR^2               {earth['c_over_mr2']:.4f}")
    print(f"  atoms (tracked)      {earth['total_atoms']:.4e}")
    print("  layer masses (kg):")
    for name, mass in earth["layer_masses_kg"].items():
        print(f"    {name:<24}{mass:.4e}")
    print("  top elements by atom count:")
    totals = totals_by_element(objs["earth_atoms"])
    for element, v in sorted(totals.items(), key=lambda kv: -kv[1]["atoms"])[:8]:
        print(f"    {element:<3}{v['atoms']:.3e} atoms  {v['mass_kg']:.3e} kg")

    print("\nMOON (GRAIL crust, Apollo seismic core, mantle density solved to GM/G)")
    print(f"  mass                 {moon['solid_mass_kg']:.4e} kg")
    print(f"  surface gravity      {moon['surface_gravity_m_s2']:.4f} m/s^2")
    print(f"  mantle density       {moon['mantle_density_kg_m3']:.0f} kg/m^3 (solved)")
    print(f"  central pressure     {moon['central_pressure_GPa']:.2f} GPa")
    print(f"  C/MR^2               {moon['c_over_mr2']:.4f}")
    print(f"  atoms (tracked)      {moon['total_atoms']:.4e}")
    ind = moon["independent_check_T15"]
    lo, _mid, hi = ind["mass_ratio_band_95"]
    print("  unfitted scaffold (assumed input spread, T15):")
    print(f"    mass / (GM/G)      {ind['mass_ratio_to_gm_over_g']:.4f}  (model 95% band {lo:.4f} to {hi:.4f})")
    lo, _mid, hi = ind["i_mr2_band_95"]
    print(f"    Solid I_s/MR^2     {ind['i_mr2_using_measured_mass']:.5f}  (band {lo:.5f} to {hi:.5f}; GRAIL {ind['i_mr2_grail_at_model_radius']:.5f})")

    audit = result["lunar_audit"]
    print(f"  T15 rows reproduced   {audit['t15']['rows']}")
    print(f"  Fitted alternatives   {audit['cases']} in Moon.html")
    print(f"  Corrected table check {audit['corrected_garcia']['P0_GPa']:.5f} GPa at the centre")
    print("\nEARTH-MOON SYSTEM")
    print(f"  barycentre from Earth centre {system['barycenter_from_earth_centre_km']:.0f} km")
    print(f"  orbital period               {system['orbital_period_days']:.2f} days")
    print(f"  Earth gravity at Moon        {system['earth_gravity_at_moon_m_s2']:.5f} m/s^2")

    print("\nHEMISPHERES (symmetric model: each is half)")
    for h in result["hemispheres_earth"]:
        print(f"  {h['hemisphere']:<18}area {h['area_fraction']:.4f}  atoms {h['atoms']:.3e}")

    print(f"\nOutputs written to {out}")


if __name__ == "__main__":
    main()
