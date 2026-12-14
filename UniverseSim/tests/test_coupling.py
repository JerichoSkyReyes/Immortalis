"""Conservation, time refinement and control models."""
import os
import unittest
try:
    import numpy as np
except ImportError:
    np=None
else:
    from immortalis.gas import (GAMMA,conserved,primitive,coupled,gravity,drift,StepLimit,
                                entropy_constant,_smooth_drift,_rhs)
    from validation.ramses.cases import case


@unittest.skipIf(np is None,"NumPy optional")
class CoupledTests(unittest.TestCase):
    def test_positivity_conserves_five_components(self):
        v=np.sin(2*np.pi*np.arange(16)/16)[:,None,None]
        u=np.stack([v,.1*v,.25*v])
        q=conserved(1+.2*v,u,np.full_like(v,1e-5))
        old=q.copy()
        with self.assertRaisesRegex(ValueError,"Nonpositive"):
            drift(q,1.,.2,repair=False)
        stats={}
        new,cfl=drift(q,1.,.2,stats=stats)
        self.assertLess(cfl,.45)
        self.assertGreater(stats["limited_faces"],0)
        self.assertEqual(stats["global_retries"],0)
        np.testing.assert_array_equal(q,old)
        np.testing.assert_allclose(new.sum(axis=(1,2,3)),q.sum(axis=(1,2,3)),atol=8.e-15,rtol=0)
        self.assertGreater(primitive(new)[2].min(),0.)

    def test_cold_control_retry_is_local(self):
        state=case("cool",16)
        with self.assertRaisesRegex(ValueError,"Nonpositive"):
            list(coupled(*state,24,repair=False))
        stats={}
        final=list(coupled(*state,24,stats=stats))[-1]
        self.assertGreater(stats["limited_faces"],0)
        self.assertLess(stats["limited_faces"],3*16**3)
        self.assertEqual(stats["global_retries"],0)
        self.assertAlmostEqual(final[3][0].mean(),1.,places=14)

    def test_cfl_rollback_matches_explicit_subdivision(self):
        ic=case("forcing",8)
        before=[a.copy() for a in ic[:3]]
        with self.assertRaises(StepLimit):
            list(coupled(*ic,1))
        stats={}
        got=list(coupled(*ic,1,adaptive=True,stats=stats))
        self.assertEqual(len(got),2)
        self.assertEqual(stats["accepted_steps"],stats["bisections"]+1)
        self.assertEqual(stats["accepted_steps"],8)
        exact=list(coupled(*ic,8))
        self.assertLessEqual(got[-1][4],.45)
        self.assertAlmostEqual(got[-1][4],max(t[4] for t in exact),places=12)
        for a,b in zip(got[-1][1:4],exact[-1][1:4]):
            np.testing.assert_allclose(a,b,atol=2e-12,rtol=0)
        for a,b in zip(before,ic[:3]):
            np.testing.assert_array_equal(a,b)

    def test_quiet_solution_stays_unchanged(self):
        ic=case("pilot",8)
        a=list(coupled(*ic,24))
        b=list(coupled(*ic,24,adaptive=True))
        for t,s in zip(a,b):
            for x,y in zip(t,s):
                np.testing.assert_array_equal(x,y)

    def test_particle_bound_with_tiny_gas_velocity(self):
        ic=list(case("pilot",8))
        ic[1][:]=0
        ic[1][0]=14000
        stats={}
        list(coupled(*ic,1,adaptive=True,stats=stats))
        self.assertGreater(stats["bisections"],0)
        self.assertLess(stats["max_substep_motion"],.5)

    def test_invalid_inputs_do_not_retry(self):
        ic=list(case("pilot",8))
        stats={}
        with self.assertRaisesRegex(ValueError,"limiter|reconstruction"):
            list(coupled(*ic,24,adaptive=True,limiter="invalid",stats=stats))
        with self.assertRaises(ValueError):
            list(coupled(*ic,24,closure="automatic"))
        ic[2][4,0,0,0]=-1.
        with self.assertRaisesRegex(ValueError,"pressure"):
            list(coupled(*ic,24,adaptive=True,stats=stats))
        self.assertFalse(stats)

    def test_isentropic_diagnostic_energy_budget(self):
        ic=case("cool",8)
        g=ic[2]
        k=entropy_constant(g)
        stats={}
        out,c=_smooth_drift(g,20.,.2,k,stats,"minmod",None)
        self.assertAlmostEqual(k,entropy_constant(out),places=14)
        self.assertAlmostEqual(stats["energy_adjustment"],float(np.mean(out[4]-g[4])),places=14)
        self.assertGreaterEqual(stats["absolute_adjustment"],abs(stats["energy_adjustment"]))
        np.testing.assert_allclose(out[:4].mean((1,2,3)),g[:4].mean((1,2,3)),atol=1.e-14)
        g[4,0,0,0]*=1.1
        with self.assertRaisesRegex(ValueError,"uniform"):
            list(coupled(*ic,24,closure="isentropic"))

    def test_gas_can_source_cold_motion(self):
        x,v,g,mesh,bg,a,b=case("forcing",8)
        force,grid=gravity(x,g,mesh,.16)
        self.assertGreater(float(np.linalg.norm(force)),1.)
        f2,other=gravity(x,g,mesh,.32)
        np.testing.assert_allclose(f2,2*force,atol=1e-13)
        np.testing.assert_allclose(other,2*grid,atol=1e-13)

    @unittest.skipUnless(os.getenv("IMMORTALIS_KERNELS"),"Optional native backend")
    def test_acceleration_and_flux_parity(self):
        from immortalis.native import Kernels
        native=Kernels(os.environ["IMMORTALIS_KERNELS"],threads=2)
        rng=np.random.default_rng(1337)
        x,v,g,mesh,bg,a,b=case("pilot",8)
        pos=rng.uniform(-1.5,3.5,size=(3,623))*mesh.length
        pos[:,:3]=np.array([0.,mesh.length,-mesh.length])
        ref=gravity(pos,g,mesh,.16)
        fast=gravity(pos,g,mesh,.16,native)
        for t,s in zip(fast,ref):
            np.testing.assert_allclose(t,s,atol=1.e-13)
        for n in ((5,7,1),(3,2,5),(4,1,1),(8,8,8)):
            q=conserved(rng.uniform(.1,1.,n),rng.uniform(-.2,.2,(3,)+n),rng.uniform(.01,1.,n))
            for limiter in ("mc","minmod"):
                f,c=_rhs(q,1.,.01,limiter=limiter)
                q2,c2=_rhs(q,1.,.01,limiter=limiter,backend=native)
                np.testing.assert_allclose(f,q2,atol=1e-13)
                self.assertAlmostEqual(c,c2,places=13)
        with self.assertRaises(StepLimit):
            list(coupled(*case("forcing",8),1,backend=native))
