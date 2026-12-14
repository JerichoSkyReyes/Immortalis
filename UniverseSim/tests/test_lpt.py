"""Analytic limits and sign tests for the EdS-kernel 2LPT implementation."""
import unittest
try:
    import numpy as np
except ImportError:
    np = None
else:
    from immortalis.lpt import quadratic,lpt_fields
    from immortalis.cosmology import Background
    from immortalis.parameters import get_parameters
    from immortalis.particles import initial


@unittest.skipIf(np is None,"NumPy optional")
class SecondOrder(unittest.TestCase):
    def setUp(self):
        self.n=16
        self.L=2*np.pi
        self.x,self.y,self.z=np.indices((16,)*3)*self.L/16
        self.a=.03*np.cos(self.x)
        self.b=.04*np.cos(2*self.y+.31)
        self.bg=Background(get_parameters("einstein_de_sitter"))

    def test_planar(self):
        for d in [self.a,.1*np.cos(self.x+self.y-self.z),self.a*0]:
            p,_=quadratic(d,1.,self.L)
            self.assertLess(abs(p).max(),1e-16)

    def test_cross_wave(self):
        # For perpendicular modes S=A B cos(x)cos(2y+.31); |k|²=5.
        p,d=quadratic(self.a+self.b,1.,self.L)
        scale=-3/7*.03*.04/5
        np.testing.assert_allclose(p[0],scale*np.sin(self.x)*np.cos(2*self.y+.31),atol=1e-17)
        np.testing.assert_allclose(p[1],scale*2*np.cos(self.x)*np.sin(2*self.y+.31),atol=1e-17)
        np.testing.assert_allclose(p[2],0.,atol=1e-17)
        np.testing.assert_allclose(d,2*p,atol=1e-17)

    def test_quadratic_scaling(self):
        x=self.a+self.b
        p,d=quadratic(x,1.,self.L)
        p2,d2=quadratic(-3*x,1.,self.L)
        np.testing.assert_allclose(p2,9*p,atol=1e-16)
        np.testing.assert_allclose(d2,9*d,atol=1e-16)

    def test_scale_dependent_derivative(self):
        f=np.ones(self.x.shape)
        f[0,[2,-2],0]=.8
        p,d=quadratic(self.a+self.b,f,self.L)
        np.testing.assert_allclose(d,1.8*p,atol=1e-17)
        eps=1e-5
        def position(t):
            y=self.a*np.exp(t)+self.b*np.exp(.8*t)
            return quadratic(y,f,self.L)[0]
        np.testing.assert_allclose(d,(position(eps)-position(-eps))/(2*eps),atol=1e-13)

    def test_velocity_conversion(self):
        delta=self.a+self.b
        p,v=lpt_fields(delta,1.,self.L,self.bg,.1,order=2)
        p1,v1=lpt_fields(delta,1.,self.L,self.bg,.1,order=1)
        np.testing.assert_allclose(v-v1,2*.1*self.bg.H_km_s_Mpc(.1)*(p-p1),atol=2e-14)
        _,old=initial(delta,1.,self.L,self.bg,.1)
        np.testing.assert_array_equal(v1.reshape(3,-1),old)

    def test_alias_and_mean(self):
        for d in [self.a+1,np.cos(4*self.x),np.cos(3*self.x+3*self.y)]:
            with self.assertRaises(ValueError):
                quadratic(d,1.,self.L)

    def test_growth_inputs(self):
        f=np.ones_like(self.x)
        f[0,0,1]=1.2
        for bad in (np.nan,f,1j):
            with self.assertRaises(ValueError):
                quadratic(self.a,bad,self.L)
