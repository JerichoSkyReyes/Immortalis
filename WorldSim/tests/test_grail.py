"""Verification of the published-grid integration and the offline fallback."""
import json
import math
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from worldsim import grail as g, crust


class LunarCrustTests(unittest.TestCase):
    def test_weights(self):
        for method in (g.weights,g.open_weights):
            for n in (8,16,32):
                w=method(n)
                self.assertAlmostEqual(math.fsum(w),1.,places=14)
                for power in range(n-1):
                    value=math.fsum(t*math.cos(j*math.pi/n)**power for j,t in enumerate(w))
                    self.assertAlmostEqual(value,0 if power%2 else 1/(power+1),places=13)
            with self.assertRaises(ValueError):
                method(9)
        self.assertEqual(g.open_weights(720)[0],0)
        self.assertEqual(g.open_weights(720)[-1],0)

    def test_zonal(self):
        for x in (0,math.pi/2,math.pi):
            expected=42+math.sqrt(3)*math.cos(x)+math.sqrt(5)*(3*math.cos(x)**2-1)
            self.assertAlmostEqual(g.zonal_mean([42,1,2],x),expected)

    def test_periodic_grid(self):
        a=list(range(8))
        self.assertEqual(g.half_means(a),(3.,4.))
        values=[0.]*45
        g.validate_grid(values,4)
        values[9]=3.
        with self.assertRaises(ValueError):
            g.validate_grid(values,4)
        values[9]=0.
        values[1]=10.
        with self.assertRaises(ValueError):
            g.validate_grid(values,4)

    def test_spherical_limit(self):
        n=8
        R=1737151.
        data=lambda v:[v]*((n+1)*(2*n+1))
        r=g.integrate(data(0),data(3000),data(34),data(-34),R,.1,n=n)
        self.assertAlmostEqual(r["bulk_kg_m3"],2700.,places=9)
        self.assertAlmostEqual(r["mass_kg"]/(4*math.pi/3*2700*(R**3-(R-34000)**3)),1.,places=12)
        self.assertAlmostEqual(r["solid_moment_kg_m2"]/(8*math.pi/15*2700*(R**5-(R-34000)**5)),1.,places=12)
        for key,v in g.fit(r,R,34).items():
            self.assertLess(abs(v["top_shift_kg_m3"]),1.e-8)
            self.assertLess(abs(v["bottom_shift_kg_m3"]),1.e-8)
        with self.assertRaises(ValueError):
            g.integrate(data(0),data(3000),data(34),data(-35),R,.1,n=n)

    def test_angular_integral(self):
        # Independent three-point Gauss rule on unequal radial columns.
        from worldsim.lunar import NODES
        a=330000
        b=(1670000.,1693000.,1706000.)
        moments=[math.fsum(x**i for x in b)/3 for i in range(6)]
        for p in (2,4):
            bottom,top=g.coefficients(p,a,moments)
            for y,z in [(3400,3320),(3400,3400),(3200,3600)]:
                modeled=bottom*y+top*z
                exact=math.fsum((s-a)*.5*w*(a+(s-a)*(1+t)*.5)**p*
                    (y+(z-y)*(1+t)*.5)/3 for s in b for t,w in NODES)
                self.assertAlmostEqual(modeled/exact,1.,places=13)

    def test_replay_and_flags(self):
        r=g.replay()
        self.assertEqual(len(r),8)
        self.assertTrue(all(v["far_km"]>v["near_km"] for v in r))
        stored=json.loads(g.EVIDENCE.read_text(encoding="utf8"))
        self.assertEqual(len(stored["zonal_audit"]),10)
        for result in stored["zonal_audit"].values():
            self.assertLess(abs(result["south_minus_adjacent_mean"]),1.e-6)
            self.assertLess(abs(result["open_mean_minus_degree_zero"]),1.e-6)
        self.assertAlmostEqual(stored["zonal_audit"]["LOLA_PA_310"]["south_minus_harmonics"],118.60,places=2)
        stored["models"]["1"]["solutions"]["weber2011"]["top_kg_m3"]*=1.05
        with tempfile.TemporaryDirectory() as td:
            path=Path(td)/"bad.json"
            path.write_text(json.dumps(stored),encoding="utf8")
            with self.assertRaises(ValueError):
                g.replay(path)

    def test_archive_offline(self):
        with tempfile.TemporaryDirectory() as td,patch("urllib.request.urlopen") as net:
            p=Path(td)/"archive"
            with self.assertRaises(FileNotFoundError):
                g.verified(p)
            p.write_bytes(b"damaged")
            with self.assertRaises(ValueError):
                g.verified(p,fetch=True)
            net.assert_not_called()

    def test_map(self):
        data=crust.dataset()["map"]
        self.assertEqual(len(crust.decode(data)),6)
        for k in (0,719,720,120345,crust.H*crust.W-1):
            self.assertEqual(k,crust.index_at(*crust.coordinates(k)))
        self.assertEqual(crust.index_at(0.,-.5),crust.index_at(0.,359.5))
        self.assertEqual(crust.index_at(-90.,360.),(crust.H-1)*crust.W)
        data["data"]["Model1_thick"]["sha256"]="0"*64
        with self.assertRaises(ValueError):
            crust.decode(data)
