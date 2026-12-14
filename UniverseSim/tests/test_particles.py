import unittest
from immortalis.cosmology import Background
from immortalis.parameters import get_parameters
try:
    import numpy as np
except ImportError:
    np = None
else:
    from immortalis.particles import Mesh, initial, evolve, counts
    from immortalis.field import displacement, peculiar_velocity, linear_growth, wavenumbers


def plane(n, steps):
    """Before shell crossing a single 1D growing displacement in EdS grows as a."""
    bg = Background(get_parameters("einstein_de_sitter"))
    side = 100.
    k = 2*np.pi/side
    q = (np.indices((n,n,n))+.5)*side/n
    delta = 1e-3*np.cos(k*q[0])
    x, v = initial(delta, 1., side, bg, 0.05)
    _, final, _ = list(evolve(x,v,Mesh(n,side),bg,.05,.1,steps))[-1]
    target = -2e-3*np.sin(k*q[0].ravel())/k
    return np.linalg.norm(final[0]-q[0].ravel()-target)/np.linalg.norm(target)


@unittest.skipIf(np is None,"NumPy optional")
class ParticleTests(unittest.TestCase):
    def setUp(self):
        self.mesh = Mesh(8, 50.)
        self.x = np.random.default_rng(15).uniform(-50,100,(3,333))
        self.bg = Background()

    def test_period_and_mass(self):
        grid = counts(self.x,8,50.)
        self.assertAlmostEqual(grid.sum(),333,places=11)
        np.testing.assert_allclose(counts(self.x+100,8,50.), grid, atol=1e-13)
        self.assertTrue((grid>=0).all())

    def test_self_force_and_momentum(self):
        np.testing.assert_allclose(self.mesh.force(self.x[:,:1]),0,atol=1e-12)
        np.testing.assert_allclose(self.mesh.force(self.x).sum(1),0,atol=1e-11)

    def test_static_lattice(self):
        x = np.indices((8,8,8)).reshape(3,-1)*50./8
        for _, y,v in evolve(x,np.zeros_like(x),self.mesh,self.bg,.05,.1,4):
            np.testing.assert_array_equal(x,y)
            np.testing.assert_array_equal(v,0)

    def test_free_drift(self):
        bg = Background(get_parameters("einstein_de_sitter"))
        x = np.indices((8,8,8)).reshape(3,-1)*50./8
        v = np.full_like(x, 120.)
        a0 = .05
        for a,y,w in evolve(x,v,self.mesh,bg,a0,.1,8):
            target = (x+2*a0*v/bg.params.H0*(a0**-.5-a**-.5)) % 50.
            np.testing.assert_allclose(y,target,atol=1e-11,rtol=0)
            np.testing.assert_allclose(a*w,a0*v,atol=1e-11,rtol=0)

    def test_growing_wave(self):
        coarse, fine = plane(8,16), plane(16,16)
        self.assertLess(fine, .01)
        self.assertGreater(coarse/fine, 3)

    def test_replay_and_bulk_momentum(self):
        v = self.x*.1
        def run():
            return list(evolve(self.x,v,self.mesh,self.bg,.05,.1,6))[-1]
        a,x,w = run()
        np.testing.assert_array_equal(run()[1],x)
        np.testing.assert_allclose(a*w.mean(1),.05*v.mean(1),atol=1e-12,rtol=0)
        self.assertTrue(((0<=x)&(x<50)).all())

    def test_bad_step(self):
        for args in ((0,.1,2),(.1,.05,1),(.05,.1,0)):
            with self.assertRaises(ValueError):
                next(evolve(self.x,self.x,self.mesh,self.bg,*args))

    def test_reject_invalid_fourier_inputs(self):
        d = np.ones((8,8,8))
        with self.assertRaises(ValueError):
            displacement(d,50.)
        d.fill(0)
        f = d.copy()
        f[0,0,1] = 1
        with self.assertRaises(ValueError):
            peculiar_velocity(d,f,50.,.1,1e-17)
        with self.assertRaises(ValueError):
            displacement(d.astype(complex),50.)
        with self.assertRaises(ValueError):
            next(linear_growth(wavenumbers(8,50.),50.,[0]))
