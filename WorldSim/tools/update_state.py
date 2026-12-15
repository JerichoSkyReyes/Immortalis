"""Refresh project_state.json from the code: headline numbers, test result, open tasks.

    python3 tools/update_state.py

Run this before every handoff so the machine-readable state never goes stale.
"""

import io
import json
import re
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from worldsim import __version__  # noqa: E402
from worldsim.report import run_all  # noqa: E402


def run_tests():
    suite = unittest.defaultTestLoader.discover(str(ROOT / "tests"), top_level_dir=str(ROOT))
    result = unittest.TextTestRunner(stream=io.StringIO(), verbosity=0).run(suite)
    return {"ran": result.testsRun, "failures": len(result.failures) + len(result.errors),
            "skipped": len(result.skipped), "passing": result.wasSuccessful()}


def open_tasks():
    text = (ROOT / "TASKS.md").read_text(encoding="utf-8")
    return re.findall(r"^- \[ \] (T\d+[a-z]?)", text, re.M)


def main():
    result = run_all()
    e, m, s = result["earth"], result["moon"], result["earth_moon_system"]
    path = ROOT / "project_state.json"
    state = json.loads(path.read_text(encoding="utf-8"))
    state["worldsim_version"] = __version__
    state["schema_version"] = 2
    state["entrypoints"].update(offline="python start.py --quick --no-download --no-open",
                                 export="python -m worldsim.export_context", orbit="python -m worldsim.orbit")
    state["read_first"] = ["README.md", "MOON_REPORT.md", "TASKS.md", "DATA_SOURCES.md"]
    state["modules"].update({
        "worldsim/moon_interior.py": "T15 scenarios and two-constraint inversion",
        "worldsim/lunar.py": "layered pressure and gravity, porosity experiments",
        "worldsim/lunar_audit.py": "independent quadrature, mesh and reference checks",
        "worldsim/grail.py": "four principal-axis crustal models and a pole audit",
        "worldsim/lola_global.py": "solid-angle means and relief sensitivity",
        "worldsim/ephem.py": "dated Sun from JPL DE421",
        "worldsim/orbit.py": "Earth-Moon-Sun short-arc check against DE421",
        "worldsim/site.py": "terrain, horizon and solar visibility",
        "worldsim/regolith.py": "conditional, site-independent soil estimates",
        "worldsim/thermal.py": "1-D regolith temperatures day and night (Hayne et al. 2017)",
        "worldsim/radiation.py": "published dose against regolith cover; no transport code",
        "worldsim/seismic.py": "Apollo shallow-moonquake record, published hazard and pseudo-static checks",
        "worldsim/gravity.py": "Local gravity at CR1 from NASA's GRAIL model GRGM1200L: plumb line, level surface, tides",
        "worldsim/rtm.py": "gravity of terrain finer than GRAIL (residual terrain, prisms and line masses)",
        "worldsim/love.py": "tidal Love numbers of a layered sphere with liquid layers, elastic or with creep",
        "worldsim/moon_love.py": "k2 and h2 of the interior models with VPREMOON stiffness, against GRAIL and LOLA",
        "worldsim/creep.py": "Maxwell and Andrade creep laws as complex shear moduli at a tidal frequency",
        "worldsim/moon_creep.py": "creep fitted to the monthly k2 and tidal Q; predicted yearly lag, h2 and k3",
        "worldsim/moon_soft_layer.py": "soft layer above the core with free top, rigidity and viscosity vs the 3- and 6-year lag",
        "worldsim/moon_lateral.py": "nearside-farside mantle rigidity difference and the degree-3 tide k3 (perturbation theory)",
        "sim_context.py": "optional metadata validation, no dynamic coupling"
    })
    state["status"] = {
        "earth": "radial PREM approximation with derived element inventory",
        "moon": "legacy mass fit and separate alternative inversions",
        "atoms": "counts by element and zone",
        "hemispheres": "symmetric Earth, separate lateral GRAIL Moon scenarios",
        "moon_base": "site illumination and soil data checks remain exploratory"
    }
    state["known_limits"] = [
        "The default Moon fits mass and misses the solid moment constraint.",
        "Alternative mantle profiles are nonunique. The T15 core cases are simplified.",
        "The archive's south-pole samples differ from its zonal expansion.",
        "The Garcia 1467.1 km residual and fluid inertia ratio remain unresolved.",
        "An Earth ocean shell covers the globe. Element counts inherit assumed fractions.",
        "Apollo soil data do not determine the strength at a specific polar site.",
        "Four 28-day lunar orbit comparisons do not establish long-term accuracy.",
        "Ground temperatures at CR1 run colder than Diviner. Slope light, roughness and footprint size are open.",
        "Radiation doses are published values. Recent models differ by 40-50% for cosmic rays.",
        "Moonquake shaking comes from one Earth-equation hazard study at Apollo 17; CR1 has no site calculation.",
        "Terrain finer than GRAIL is rock of one fitted density from 20 m maps; regolith and buried changes are not in it.",
        "Creep is fitted to the monthly tide in layered models; only a narrow family with a soft layer near 1e16 Pa s "
        "also keeps Q high at 3 and 6 years. The newest k3 needs a nearside-farside rigidity difference of 1.6-1.7% at first "
        "order, less than Park et al. (2025) find; the reason is not traced.",
        "The optional context export cannot update either simulation."
    ]
    from worldsim.grail import replay
    from worldsim.lunar_audit import run
    from tempfile import TemporaryDirectory
    with TemporaryDirectory() as temp:
        audit = run(Path(temp))
    rows = replay()
    state["tests"] = run_tests()
    if not state["tests"]["passing"]:
        raise SystemExit("State left unchanged because the tests failed.")
    state["open_task_ids"] = open_tasks()
    state["headline_results"] = {
        "t15_rows": audit["t15"]["rows"],
        "t15_exact_bytes": audit["t15"]["exact_bytes"],
        "spherical_cases": audit["cases"],
        "lateral_crust_fits": len(rows),
        "scaffold_solid_inertia_misfit_pct": audit["scaffold"]["Is_misfit_pct"],
        "earth_mass_kg": e["solid_mass_kg"],
        "earth_surface_gravity_m_s2": e["surface_gravity_m_s2"],
        "earth_central_pressure_GPa": e["central_pressure_GPa"],
        "earth_c_over_mr2": e["c_over_mr2"],
        "earth_atoms_tracked": e["total_atoms"],
        "moon_surface_gravity_m_s2": m["surface_gravity_m_s2"],
        "moon_solved_mantle_density_kg_m3": m["mantle_density_kg_m3"],
        "moon_atoms_tracked": m["total_atoms"],
        "orbital_period_days": s["orbital_period_days"],
        "barycenter_from_earth_centre_km": s["barycenter_from_earth_centre_km"],
    }
    path.write_text(json.dumps(state, indent=2) + "\n", encoding="utf-8", newline="\r\n")
    print("updated", path.name, "| tests:", state["tests"])


if __name__ == "__main__":
    main()
