import unittest
from engine.cosmology import Cosmology,GYR
class Tests(unittest.TestCase):
    def test_normalization(self):
        u=Cosmology(); self.assertAlmostEqual(u.H(1),u.H0,places=30)
    def test_age(self):
        self.assertLess(abs(Cosmology().age()/GYR-13.787),.03)
    def test_convergence(self):
        u=Cosmology(); self.assertLess(abs(u.age(n=2048)/u.age(n=4096)-1),1e-7)
    def test_monotonic(self):
        u=Cosmology(); self.assertLess(u.age(.1),u.age(.5)); self.assertLess(u.age(.5),u.age())
    def test_inverse(self):
        u=Cosmology(); self.assertAlmostEqual(u.scale_at_age(u.age(.5)),.5,places=9)
if __name__=='__main__': unittest.main()
