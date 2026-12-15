import unittest
try:
    import numpy as np
except ImportError:
    np=None
else:
    from immortalis.gas import GAMMA,conserved,primitive,kick,drift,gravity,coupled
    from immortalis.particles import Mesh
    from immortalis.cosmology import Background


def sod(n):
    """Exact ideal-gas Riemann solution at t=.1 on [0,1]. Compare inner half
    so waves from the second (periodic) interface do not enter the comparison.
    """
    g=GAMMA
    x=(np.arange(n)+.5)/n
    r=np.where(x<.5,1.,.125)[:,None,None]
    p=np.where(x<.5,1.,.1)[:,None,None]
    state=conserved(r,np.zeros((3,n,1,1)),p)
    for _ in range(n):
        state,_=drift(state,1/n,.1/n)
    cl=np.sqrt(g)
    cr=np.sqrt(g*.1/.125)
    def speed_left(P):
        return 2*cl/(g-1)*(1-P**((g-1)/(2*g)))
    def speed_right(P):
        return (P-.1)*np.sqrt(2/((g+1)*.125*(P+.1*(g-1)/(g+1))))
    low,high=.1,1.
    for _ in range(64):
        P=(low+high)/2
        if speed_left(P)>speed_right(P):
            low=P
        else:
            high=P
    u=speed_left(P)
    tail=u-cl*P**((g-1)/(2*g))
    shock=cr*np.sqrt((g+1)/(2*g)*P/.1+(g-1)/(2*g))
    xi=(x-.5)/.1
    b=(g-1)/(g+1)
    rho=np.full(n,.125)
    rho[xi<shock]=.125*(P/.1+b)/(b*P/.1+1)
    rho[xi<u]=P**(1/g)
    fan=(xi>=-cl)&(xi<tail)
    rho[fan]=(2/(g+1)-(g-1)/(g+1)*xi[fan]/cl)**(2/(g-1))
    rho[xi< -cl]=1.
    return float(abs(state[0,:,0,0]-rho)[abs(xi)<2.5].mean())


@unittest.skipIf(np is None,"NumPy optional")
class GasTests(unittest.TestCase):
    def setUp(self):
        rng=np.random.default_rng(3)
        self.d=rng.uniform(.8,1.2,(8,)*3)
        self.d/=self.d.mean()
        self.u=rng.normal(size=(3,8,8,8))*.02
        self.p=self.d**GAMMA
        self.q=conserved(self.d,self.u,self.p)

    def test_kick_preserves_pressure(self):
        d,u,p=primitive(kick(self.q,self.u))
        np.testing.assert_allclose(p,self.p,rtol=1e-14)
        np.testing.assert_allclose(u,2*self.u,atol=1e-14)

    def test_conserved_fluxes(self):
        q,_=drift(self.q,1.,.05)
        np.testing.assert_allclose(q.sum(axis=(1,2,3)),self.q.sum(axis=(1,2,3)),atol=1e-12,rtol=0)

    def test_reject_cfl(self):
        with self.assertRaisesRegex(ValueError,"CFL"):
            drift(self.q,1.,1.)

    def test_reject_pressure(self):
        self.q[4]=0
        with self.assertRaises(ValueError):
            primitive(self.q)

    def test_sod_convergence(self):
        errors=[sod(n) for n in (64,128,256)]
        self.assertTrue(errors[2]<errors[1]<errors[0])
        self.assertLess(errors[2],.01)

    def test_two_component_net_force(self):
        mesh=Mesh(8,8.)
        x=np.random.default_rng(2).uniform(0,8,(3,512))
        f,g=gravity(x,self.q,mesh,.16)
        net=.84*f.mean(1)+.16*(self.d*g).mean(axis=(1,2,3))
        np.testing.assert_allclose(net,0,atol=1e-14)

    def test_expansion_cooling(self):
        d=np.ones_like(self.d)
        gas=conserved(d,0*self.u,d)
        x=20*np.indices((8,)*3).reshape(3,-1).astype(float)
        for a,_,_,q,_ in coupled(x,x*0,gas,Mesh(8,160.),Background(),.05,.1,16):
            np.testing.assert_array_equal(q,gas)
        # Physical P/rho is proportional to 1/a² at constant comoving temperature.
        self.assertAlmostEqual(primitive(q)[2].mean()*(.05/a)**2,.25)

    def test_acoustic_wave(self):
        def error(n):
            x=(np.arange(n)+.5)[:,None,None]/n
            eps=1e-6
            d=1+eps*np.cos(2*np.pi*x)
            v=np.zeros((3,n,1,1))
            v[0]=d-1
            q=conserved(d,v,d**GAMMA/GAMMA)
            for _ in range(n):
                q,_=drift(q,1/n,.25/n)
            return np.linalg.norm(q[0]-1-eps*np.sin(2*np.pi*x))/np.linalg.norm(d-1)
        lo,hi=error(32),error(64)
        self.assertLess(hi,lo/2)
        self.assertLess(hi,.02)
