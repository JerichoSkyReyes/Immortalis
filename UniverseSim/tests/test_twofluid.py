"""Initialization checks independent of any saved simulation."""
import unittest
try:
    import numpy as np
except ImportError:
    np=None
else:
    from immortalis.components import grid,thermal_start,validate_table
    from immortalis.twofluid import fields,sample,regrid,map_gas
    from immortalis.parameters import get_parameters
    from immortalis.gas import primitive,GAMMA
    from validation.refine import refine_grid


def model(scale=4.):
    p=get_parameters()
    f=p.omega_b/(p.omega_b+p.omega_cdm)
    k=2*np.pi*np.sqrt(np.arange(1,64))/160
    c=(scale/(1+3*k))[None,:]
    b=.82*c
    m=(1-f)*c+f*b
    return dict(k=k,z=np.array([19.]),helium=.245,T_b=np.array([8.5]),x_e=np.array([.00021]),
                parameter_hash=p.parameter_hash(),delta_cdm=c**2,delta_baryon=b**2,delta_nonu=m**2,
                cdm_baryon_cross=b*c,delta_cdm_growth=np.ones_like(c),
                delta_baryon_growth=np.ones_like(c)*1.2,delta_nonu_growth=((1-f)*c+1.2*f*b)/m)


@unittest.skipIf(np is None,"NumPy optional")
class TwoFluidTests(unittest.TestCase):
    def test_signed_closure(self):
        tab=model()
        self.assertLess(max(validate_table(tab).values()),1e-12)
        for name,value in (("cdm_baryon_cross",-1.),("delta_nonu_growth",.99),
                           ("delta_nonu",1.001),("delta_baryon",np.nan)):
            with self.assertRaises(ValueError):
                validate_table({**tab,name:tab[name]*value})

    def test_transfer_grid(self):
        tab=model()
        grid0=grid(tab,19.,160.)
        p=grid0["delta_baryon"]
        self.assertEqual(np.count_nonzero(p),2102)
        self.assertEqual(p[0,0,0],0.)
        self.assertEqual(p[8,0,0],0.)
        self.assertEqual(p[0,-1,0],tab["delta_baryon"][0,0])
        with self.assertRaises(ValueError):
            grid(tab,19.,130.)
        with self.assertRaises(ValueError):
            grid(tab,19.,160.,cut=9)
        with self.assertRaises(ValueError):
            grid(tab,9.,160.)

    def test_exact_finite_volume_sinusoid(self):
        m=16
        i,j,k=np.indices((m,)*3)+.5
        field=np.cos(2*np.pi*(i+2*j-3*k)/m+.3)
        for n in (16,24,32):
            x,y,z=np.indices((n,)*3)
            expected=np.cos(2*np.pi*(x+2*y-3*z)/n+.3)*np.prod(np.sinc(np.array([1,2,3])/n))
            np.testing.assert_allclose(regrid(field,n,gas=True),expected,atol=5.e-14)

    def test_particles_registration(self):
        n=16
        x=np.indices((n,)*3)
        d=np.cos(2*np.pi*(x[1]+.5)/n+.3)
        np.testing.assert_allclose(regrid(d,n),d,atol=1.e-14)
        np.testing.assert_allclose(regrid(d,2*n),refine_grid(d,160.),atol=2.e-14)
        with self.assertRaises(ValueError):
            regrid((-1.)**x[0],n)
        with self.assertRaises(ValueError):
            regrid(d,8)

    def test_eulerian_quadratic_plane(self):
        # x = q - A sin(kq)/k implies delta = A cos(kx)+A^2 cos(2kx).
        n=16
        A=.023
        x=2*np.pi*(np.indices((n,)*3)[0]+.5)/n
        s=np.zeros((3,)+(n,)*3)
        s[0]=-A*np.sin(x)
        zero=np.zeros_like(s)
        d,m=map_gas(s,s,zero,zero,2*np.pi,2)
        np.testing.assert_allclose(d,1+A*np.cos(x)+A*A*np.cos(2*x),atol=1e-14,rtol=0)
        np.testing.assert_allclose(m[0],-A*np.sin(x)-A*A*np.sin(2*x),atol=1e-14,rtol=0)
        np.testing.assert_array_equal(m[1:],0)
        d,m=map_gas(s,s,zero,zero,2*np.pi,1)
        np.testing.assert_allclose(d,1+A*np.cos(x),atol=1.e-14,rtol=0)
        np.testing.assert_array_equal(m,s)

    def test_second_order_continuity(self):
        # Time derivative of density equals minus divergence of momentum
        # even when the first- and second-order input modes grow differently.
        n=16
        i,j,k=np.indices((n,)*3)*(2*np.pi/n)
        s=.02*np.array([np.sin(i),np.cos(2*j),np.sin(k-i)])
        t=.0001*np.array([np.sin(3*i+j),np.cos(i+k),np.sin(2*k)])
        u=s*np.array([.9,1.,1.2])[:,None,None,None]
        v=1.7*t
        eps=.0001
        def density(time):
            return map_gas(s+time*u,u,t+time*v,v,2*np.pi,2)[0]
        dm=(density(eps)-density(-eps))/(2*eps)
        mom=map_gas(s,u,t,v,2*np.pi,2)[1]
        freq=np.fft.fftfreq(n)*n
        div=sum(np.fft.ifft(1j*freq.reshape([n if j==a else 1 for j in range(3)])*
                   np.fft.fft(mom[a],axis=a),axis=a).real for a in range(3))
        np.testing.assert_allclose(dm,-div,atol=3e-12,rtol=0)

    def test_sample_mass_momentum_and_temperature(self):
        tab=model()
        start=thermal_start(tab,19.)
        self.assertTrue(.30<start["sound_kms"]<.32)
        with self.assertRaisesRegex(ValueError,"Invalid gas mapping"):
            sample(fields(model(200.),19.,160.,42),32,160.,.05,67.66,1.)
        raw=fields(tab,19.,160.,42)
        x,v,g=sample(raw,32,160.,.05,67.66,start["sound_kms"])
        self.assertTrue((x>=0).all() and (x<160.).all())
        self.assertAlmostEqual(g[0].mean(),1.,places=14)
        np.testing.assert_allclose(g[1:4].mean(axis=(1,2,3)),0.,atol=1.e-14)
        np.testing.assert_allclose(v.mean(axis=1),0.,atol=1.e-12)
        d,u,p=primitive(g)
        c0=np.sqrt(GAMMA*p/d**GAMMA)*67.66/.05
        np.testing.assert_allclose(c0,start["sound_kms"],rtol=2e-8)
        with self.assertRaises(ValueError):
            sample(raw,32,160.,.05,67.66,0.)

    def test_common_and_split(self):
        tab=model()
        pc,uc,db,mb=fields(tab,19.,160.,42,order=1)
        p0,u0,d0,m0=fields(tab,19.,160.,42,order=1,common=True)
        p=get_parameters()
        f=p.omega_b/(p.omega_b+p.omega_cdm)
        np.testing.assert_allclose(p0,pc*(1-.18*f),atol=2.e-14)
        np.testing.assert_allclose(db-1,.82/(1-.18*f)*(d0-1),atol=2.e-14)
        np.testing.assert_allclose(u0,uc*(1-f+.82*1.2*f),atol=1.e-12)
        self.assertGreater(float(np.max(abs(m0-mb))),1.e-5)
        with self.assertRaises(ValueError):
            fields(tab,19.,160.,42,order=3)
