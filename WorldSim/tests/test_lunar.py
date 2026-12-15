"""Numerical and provenance checks for WorldSim 0.5."""
import hashlib
import math
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from worldsim import constants as c
from worldsim.bodies import build_moon, build_moon_scenario
from worldsim.explorer import samples
from worldsim.interior_check import run, mass_and_inertia, sample
from worldsim.lunar import (Profile, alternate_mantle, as_body, pressure_crust, scenario,
                            CORES, THICKNESSES, RADII, PRESSURE_CASES)
from worldsim.lunar_audit import (TARGET, verify_t15, gaussian_moments, garcia_reference,
                                  inverse_ambiguity, profile_case, independent_steps)
from worldsim.moon_interior import (Shell, load_models, shells_from_scaffold, solve_linear_mantle,
                                     load_crust_scenarios, run as table, central_pressure_pa)
from worldsim.report import run_all

ROOT = Path(__file__).resolve().parents[1]


class SolidComparison(unittest.TestCase):
    def test_report_uses_solid_inertia(self):
        a = run_all()["moon"]
        s = shells_from_scaffold()
        mass, solid = gaussian_moments(s)
        self.assertAlmostEqual(solid/(mass*c.R_MOON_M**2), a["solid_I_over_MR2"], places=12)
        self.assertGreater(a["c_over_mr2"], a["solid_I_over_MR2"])
        self.assertAlmostEqual(solid/TARGET-1, .00150248, delta=1e-7)
        b = a["independent_check_T15"]
        self.assertGreater(b["whole_i_mr2_using_measured_mass"], b["i_mr2_using_measured_mass"])

    def test_uncertainty_draw_removes_only_outer_core(self):
        import random
        draw = sample(random.Random(123))
        m, whole = mass_and_inertia(draw)
        m2, solid = mass_and_inertia(draw,solid_only=True)
        fluid = 8*math.pi/15*draw["rho_outer_core"]*(draw["r_outer_core_m"]**5-draw["r_inner_core_m"]**5)
        self.assertEqual(m,m2)
        self.assertAlmostEqual((whole-solid)/fluid,1.,places=11)
        self.assertAlmostEqual(run(n=1,seed=123)["i_mr2"][1],solid/(c.M_MOON_KG*c.R_MOON_M**2))

    def test_body_choice_is_local(self):
        before = build_moon().layer_masses()
        for core in CORES:
            b = build_moon_scenario(core,"uniform_seismic_2760",40)
            self.assertLess(abs(b.solid_moon_inertia()/TARGET-1),1e-7)
            self.assertLess(abs(b.solid_mass/c.M_MOON_KG-1),1e-7)
        self.assertEqual(build_moon().layer_masses(),before)

    def test_bad_geometry_rejected(self):
        for bad in [(1.,0.,1.,1.), (0.,1.,-1.,1.), (0.,math.inf,1.,1.),(0.,1.,math.nan,1.)]:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                Shell("x",*bad)
        with self.assertRaises(ValueError):
            load_models(0)
        with self.assertRaises(ValueError):
            solve_linear_mantle(load_models()["garcia2011"], mass_target_kg=0)
        with self.assertRaises(ValueError):
            solve_linear_mantle([], 1)
        with self.assertRaises(ValueError):
            solve_linear_mantle([Shell("m",0,1,1,1,True,"moon_mantle")])

    def test_model_choices_reject_nonphysical_values(self):
        for bad in [("x","pressure_10",40), (CORES[0],"x",40), (CORES[0],"pressure_10",0),
                    (CORES[0],"pressure_10",math.nan), (CORES[0],"pressure_10",40,"bad")]:
            with self.subTest(bad=bad),self.assertRaises(ValueError):
                scenario(*bad)
        with self.assertRaises(ValueError):
            scenario(CORES[0],"pressure_10",40,n=0)
        with self.assertRaises(ValueError):
            as_body(shells_from_scaffold(),-20)


class LunarIntegration(unittest.TestCase):
    def test_ultrathin_shell(self):
        s = Shell("thin",1737399.9999,1737400,2600,2900)
        v = 4*math.pi*s.r_in**2*(s.r_out-s.r_in)
        self.assertAlmostEqual(s.mass()/v,2750,delta=3e-7)
        self.assertAlmostEqual(s.inertia()/(s.mass()*s.r_out**2),2/3,delta=1e-10)

    def test_uniform_analytic_hydrostatics(self):
        R,rho = 1.7e6,3200.
        p = Profile([Shell("sphere",0,R,rho,rho)])
        for r in (0, R*.003, R/2, R):
            q = p.at(r)
            self.assertAlmostEqual(q["gravity_m_s2"],4*math.pi/3*c.G*rho*r,places=12)
            self.assertAlmostEqual(q["pressure_Pa"]/1e9,(2*math.pi/3*c.G*rho**2*(R*R-r*r))/1e9,places=11)
        for r in (-1,R+.2,math.nan):
            with self.assertRaises(ValueError):
                p.at(r)

    def test_mass_gravity_and_pressure_continuity(self):
        s,_=scenario(CORES[0],"uniform_grail_2550",40)
        p=Profile(s)
        for edge in p.edges[1:]:
            l,r=p.at(edge-.00001),p.at(edge)
            self.assertNotEqual(l["layer"],r["layer"])
            for k in ("pressure_Pa","gravity_m_s2","mass_kg"):
                self.assertLess(abs(l[k]/r[k]-1),1e-8)
        self.assertAlmostEqual(p.at(p.radius)["gravity_m_s2"],c.GM_MOON_M3_S2/p.radius**2,places=12)
        self.assertEqual(p.at(p.radius)["pressure_Pa"],0.)
        self.assertAlmostEqual(central_pressure_pa(s,250)/p.central_pressure,1.,delta=1e-7)

    def test_every_case_with_separate_quadrature(self):
        seen=set()
        for radius in RADII:
            for core in CORES:
                for k in list(load_crust_scenarios())+list(PRESSURE_CASES):
                    for h in THICKNESSES:
                        row,p = profile_case(core,k,h,radius)
                        self.assertLess(abs(row["mass_residual"]),1e-12)
                        self.assertLess(abs(row["solid_inertia_residual"]),1e-12)
                        self.assertEqual(p.radius,RADII[radius])
                        seen.add((radius,core,k,h))
        self.assertEqual(len(seen),84)

    def test_compaction_is_converging(self):
        for name in PRESSURE_CASES:
            trials=[profile_case(CORES[0],name,40,"jpl",n)[0] for n in (32,64,128,256)]
            for a,b in zip(trials,trials[1:]):
                self.assertLess(abs(b["pressure_rel_error"]),.26*abs(a["pressure_rel_error"]))
                self.assertLess(abs(b["moho_mass_rel_error"]),.26*abs(a["moho_mass_rel_error"]))
            self.assertLess(abs(trials[-1]["pressure_rel_error"]),5e-6)

    def test_uniform_compaction_limit(self):
        r = c.R_MOON_M
        k, data = pressure_crust(r,40e3,2750,2750,4e7,n=32)
        self.assertTrue(all(x.rho_in==2750 and x.rho_out==2750 for x in k))
        self.assertAlmostEqual((sum(q.mass() for q in k)+data["moho_mass_kg"])/c.M_MOON_KG,1.,places=13)
        for density,pc in ((3100,4e7),(2200,0),(2200,math.inf)):
            with self.assertRaises(ValueError):
                pressure_crust(r,40e3,density,2750,pc)

    def test_mesh_refinement(self):
        rows = independent_steps()
        for a,b in zip(rows[::4],rows[3::4]):
            for k in ("mass_rel","solid_moment_rel","central_pressure_rel"):
                self.assertLess(abs(b[k]),1.e-8)
                self.assertLess(abs(b[k]),abs(a[k])*.1+2.e-9)

    def test_mantle_null_direction(self):
        out = inverse_ambiguity()
        for item in out:
            self.assertLess(abs(item["solid_inertia_residual"]),1e-12)
            self.assertLess(abs(item["mass_residual"]),1e-12)
            self.assertGreater(item["mantle_bottom_kg_m3"],item["mantle_middle_kg_m3"])
            self.assertGreater(item["mantle_middle_kg_m3"],item["mantle_top_kg_m3"])
        self.assertGreater(out[2]["central_pressure_GPa"]-out[0]["central_pressure_GPa"],.01)
        with self.assertRaises(ValueError):
            alternate_mantle(shells_from_scaffold(),5)

    def test_density_jumps_preserved_in_display(self):
        for core in CORES:
            row,p = profile_case(core,"pressure_10",40,"jpl")
            pts = samples(p)
            pair = [s for s in pts if s[0]==40]
            self.assertEqual(len(pair),2)
            self.assertLess(pair[0][1],pair[1][1])
            self.assertEqual(pair[0][2:],pair[1][2:])
            self.assertEqual(pts[-1][-1],0.)
            self.assertIn(60.,[x[0] for x in pts])


class Evidence(unittest.TestCase):
    def test_scenario_bytes_and_tamper(self):
        with tempfile.TemporaryDirectory() as td:
            table(td)
            f=Path(td)/"moon_crust_scenarios_solved.csv"
            self.assertTrue(verify_t15(f)["exact_bytes"])
            self.assertEqual(hashlib.sha256(f.read_bytes()).hexdigest(),
                             "6e21f08b7f7feb60745190123326f9d76ad788d8dcb5bbd99eaa594348843a42")
            f.write_bytes(f.read_bytes().replace(b"3342.23",b"3342.24"))
            with self.assertRaises(ArithmeticError):
                verify_t15(f)

    def test_corrected_garcia_pressure_and_gravity(self):
        ref, rows, p = garcia_reference()
        self.assertEqual(len(rows),17)
        self.assertEqual(p.radius,1737100)
        self.assertAlmostEqual(ref["P0_GPa"],5.3055,delta=.0003)
        self.assertLess(abs(ref["mass_ratio"]-1),1e-4)
        # Keep the full residual, including the anomalous point.
        self.assertGreater(ref["max_abs_P_GPa"],.02)
        self.assertLess(ref["max_abs_P_GPa"],.03)
        self.assertEqual(ref["peak_radius_P_km"],1467.1)
        self.assertEqual(ref["peak_radius_g_km"],1467.1)
        d = ref["diagnostic_only"]
        self.assertLess(d["other_max_abs_g_m_s2"],.0001)
        self.assertLess(d["other_max_abs_P_GPa"],.0003)
        self.assertAlmostEqual(d["inverted_g_radius_km"],d["inverted_P_radius_km"],delta=.1)
        self.assertAlmostEqual(d["inverted_g_radius_km"],1461.7,delta=.1)
        self.assertTrue(ref["unresolved"])

    def test_no_regolith_network_when_offline(self):
        from tools import regolith_validation as reg
        with tempfile.TemporaryDirectory() as td, patch("urllib.request.urlopen") as net:
            with self.assertRaises(FileNotFoundError):
                reg.fetch_db(td,allow_download=False)
            net.assert_not_called()

    def test_partial_map_is_not_cached(self):
        from tools.fetch_maps import cached_map
        with tempfile.TemporaryDirectory() as td:
            path=Path(td)/"m.f32"
            (Path(td)/"m.f32.json").write_text('{"source":"s","cell_m":2,"n_rows":2,"n_cols":2}')
            self.assertFalse(cached_map(td,"m","s"))
            path.write_bytes(bytes(12))
            self.assertFalse(cached_map(td,"m","s"))
            path.write_bytes(bytes(16))
            self.assertTrue(cached_map(td,"m","s"))
            self.assertFalse(cached_map(td,"m","different"))
