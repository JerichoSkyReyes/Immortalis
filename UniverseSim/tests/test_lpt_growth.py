"""The growth of the quadratic displacement and its velocity term."""
import math
import unittest

from immortalis.lpt_growth import flat_growth
try:
    import numpy as np
except ImportError:
    np=None


class GrowthModel(unittest.TestCase):
    def test_young_limit(self):
        m=flat_growth(.205,1.e-5)
        self.assertEqual(m.coefficient,3./7)
        self.assertEqual(m.second_log_rate,2.)
        self.assertEqual(m.linear,1.e-5)

    def test_eds_exact(self):
        for a in (.05,.25,1.):
            m=flat_growth(1.,a)
            self.assertAlmostEqual(m.linear,a,places=14)
            self.assertAlmostEqual(m.second,3*a*a/7,places=14)
            self.assertAlmostEqual(m.log_rate,1.,places=14)
            self.assertAlmostEqual(m.coefficient_derivative,0.,places=14)

    def test_roundtrip_derivatives(self):
        h=1.e-5
        for om,a in ((.05,.35),(.31,.9),(.7,.12)):
            lo,m,hi=[flat_growth(om,a*math.exp(sign*h)) for sign in (-1,0,1)]
            for k,slope in (("linear",m.log_rate),("second",m.second_log_rate)):
                estimate=math.log(getattr(hi,k)/getattr(lo,k))/(2*h)
                self.assertAlmostEqual(slope,estimate,delta=1.e-8)
            estimate=(hi.coefficient-lo.coefficient)/(2*h)
            self.assertAlmostEqual(m.coefficient_derivative,estimate,delta=1.e-8)

    def test_integral_growth_check(self):
        # In flat dust + Lambda the Heath integral D=5 Om E(a) int_0^a
        # dx/(x E(x))^3 / 2 supplies an independent linear solution.
        # x=a*t^2 makes the lower endpoint smooth.
        for om,a in ((.1,1.),(.31,.5),(.31,.05),(.8,1.)):
            n=4096
            def integrand(i):
                t=i/n
                x=a*t*t
                return 2*a*t*(x/(om+(1-om)*x**3))**1.5
            integral=math.fsum(integrand(i)*(1 if i in (0,n) else 2 if i%2==0 else 4)
                               for i in range(n+1))/(3*n)
            ref=2.5*om*math.sqrt(om/a**3+1-om)*integral
            self.assertAlmostEqual(flat_growth(om,a).linear,ref,delta=3.e-10)

    def test_refinement(self):
        a,b,c=[flat_growth(.31,.9,panels=n).coefficient for n in (24,48,96)]
        self.assertLess(abs(c-b),abs(b-a)/10)

    def test_invalid(self):
        for om,a in ((0.,.2),(.009,.1),(.31,0),(.31,1.01),(1.5,.1),(math.nan,1.)):
            with self.assertRaises(ValueError):
                flat_growth(om,a)
        with self.assertRaises(ValueError):
            flat_growth(.31,.2,panels=2)


@unittest.skipIf(np is None,"NumPy optional")
class GrowthField(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from validation.ramses.cases import matter_background
        cls.bg=matter_background(.16,.31)
        cls.a=.5
        x,y,_=np.indices((12,)*3)*np.pi/6
        cls.pattern=.1*(np.cos(x)+np.sin(y))

    def test_velocity_derivative(self):
        from immortalis.lpt import lpt_fields
        def measure(a):
            g=flat_growth(.31,a)
            x,v=lpt_fields(self.pattern*g.linear,g.log_rate,12,self.bg,a,kernel="flat_lambda")
            x1,v1=lpt_fields(self.pattern*g.linear,g.log_rate,12,self.bg,a,order=1)
            return x-x1,v-v1
        a=self.a
        h=1.e-4
        derivative=(measure(a*math.exp(h))[0]-measure(a*math.exp(-h))[0])/(2*h)
        np.testing.assert_allclose(a*self.bg.H_km_s_Mpc(a)*derivative,measure(a)[1],
                                   rtol=2.e-7,atol=2.e-10)

    def test_rejects_background_mismatch(self):
        from immortalis.lpt import lpt_fields
        from immortalis.cosmology import Background
        for bg,f in ((Background(),1.),(self.bg,1.),(self.bg,np.ones_like(self.pattern))):
            with self.assertRaises(ValueError):
                lpt_fields(self.pattern,f,12,bg,self.a,kernel="flat_lambda")

    def test_eds_backward_equivalent(self):
        from immortalis.lpt import lpt_fields
        from validation.ramses.cases import matter_background
        bg=matter_background(.16)
        inputs=(self.pattern,1.,12,bg,.5)
        for x,y in zip(lpt_fields(*inputs),lpt_fields(*inputs,kernel="flat_lambda")):
            np.testing.assert_allclose(x,y,rtol=1.e-14,atol=1.e-14)
