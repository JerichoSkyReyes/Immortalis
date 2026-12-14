"""Regression tests for entropy switches, the independent sheet solver and evidence."""
import tempfile
from pathlib import Path
import unittest
import numpy as np
from immortalis.gas import conserved,primitive
from immortalis.dual import entropy_density,drift_dual
from validation import moving_layers as ml
from validation.layer_check import wall,validate_problem,layer_modes
from validation.cold_volume import check_thermal_start,cold_stats
from validation.pancake_check import pressure_radius
from validation.dual_check import collision
from validation.verify_release import equivalent


class ColdTests(unittest.TestCase):
    def test_pressure_relative(self):
        with tempfile.TemporaryDirectory() as td:
            a,b=Path(td)/"a.npz",Path(td)/"b.npz"
            for path,v in ((a,1.e-10),(b,2.e-10)):
                np.savez(path,pressure=[v],pressure_mean=[v],pressure_std=[v])
            self.assertEqual(max(check_thermal_start(a,a).values()),0.)
            with self.assertRaises(ArithmeticError):
                check_thermal_start(a,b)

    def test_reporting_uses_actual_steps(self):
        d=dict(accepted_steps=2,mass=0.,bulk=0.,motion=.1,cfl=.2,min_pressure=1.e-6,
               dual_updates=256,dual_nonpositive_recovered=1,dual_replacements=100,
               energy_adjustment=-.01,absolute_adjustment=.03,shock_guard=30)
        obj=dict(n=4,policy={"closure":"incoming"},diagnostics=d,frames=[{"mean_pressure":1.}]*25)
        self.assertAlmostEqual(cold_stats(obj)["abs_over_final_thermal"],.02)
        for key,x in (("dual_updates",255),("dual_replacements",257),
                      ("energy_adjustment",.04),("shock_guard",200)):
            with self.assertRaises(ValueError):
                cold_stats({**obj,"diagnostics":{**d,key:x}})

    def test_steady_state_and_input_guards(self):
        d=np.ones((8,1,1))
        v=np.full((3,8,1,1),.02)
        q=conserved(d,v,.05*d)
        s=entropy_density(q)
        for mode in (False,True):
            counts={}
            end,t,cfl=drift_dual(q,s,1.,.01,incoming=mode,stats=counts)
            np.testing.assert_allclose(end,q,atol=1.e-14)
            np.testing.assert_allclose(t,s,atol=1.e-14)
            self.assertEqual(counts["dual_updates"],16)
            self.assertEqual(counts["energy_adjustment"],0)
            self.assertTrue(0<cfl<.45)
        for kw in ({"eta":0},{"eta":1},{"expansion_speed":-1},{"expansion_speed":np.nan}):
            with self.assertRaises(ValueError):
                drift_dual(q,s,1.,.01,**kw)
        with self.assertRaises(ValueError):
            drift_dual(q,-s,1.,.01)

    def test_boosted_strong_impact(self):
        _,r=collision(512,50.,incoming=True)
        self.assertGreater(r["stats"].get("entropy_unrepresentable",0),0)
        self.assertLess(abs(r["energy_balance"]),1.e-9)
        self.assertLess(r["mass_momentum_residual"],1.e-9)
        self.assertTrue(np.isfinite(r["center_pressure"]) and r["center_pressure"]>1)

    def test_pressure_width(self):
        for n in (16,32,128):
            self.assertAlmostEqual(pressure_radius(np.ones(n)),9.)
            localized=np.full(n,1.e-12)
            localized[n//2]=1
            self.assertAlmostEqual(pressure_radius(localized),9./n,places=8)
        with self.assertRaises(ValueError):
            pressure_radius(np.ones(13))

    def test_small_changes_cannot_flip_flags(self):
        with self.assertRaises(ValueError):
            equivalent({"admitted":False},{"admitted":True})
        with self.assertRaises(ValueError):
            equivalent([1.],[np.nan])
        with self.assertRaises(ValueError):
            equivalent([.1],[.1,.1])


class SheetTests(unittest.TestCase):
    def test_uniform_gravity(self):
        p=ml.Plane()
        x=np.linspace(0,p.length/2,17)
        y=.5*(x[:-1]+x[1:])
        for f in ml.gravity(p,x,y):
            np.testing.assert_allclose(f,0.,atol=5.e-15)
        y[4]=y[5]
        dm=ml.gravity(p,x,y)[1]
        self.assertEqual(dm[4],dm[5])
        np.testing.assert_allclose(ml.gravity(p,x,y[::-1])[1],dm[::-1])

    def test_crossing_and_guard(self):
        validate_problem()
        p=ml.Plane()
        states,info=ml.advance(p,32)
        self.assertEqual(info["frames"][0]["sheet_reflections"],0)
        self.assertGreater(info["frames"][1]["sheet_reflections"],0)
        for s in states:
            self.assertTrue(np.all(np.diff(s.x)>0) and np.all(s.e>0))
            self.assertTrue(np.isfinite(layer_modes(s)).all())
        with self.assertRaises(RuntimeError):
            ml.advance(p,32,cap=1)
        with self.assertRaises(ValueError):
            ml.initial(p,13)

    def test_reflected_collision(self):
        a,b=wall(64),wall(128)
        self.assertLess(b["max_energy_error"],1.e-11)
        self.assertLess(b["pressure_l1"],a["pressure_l1"])
        self.assertLess(b["density_l1"],a["density_l1"])
