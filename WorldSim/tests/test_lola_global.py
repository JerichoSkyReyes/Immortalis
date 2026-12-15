"""Global solid-angle integration, independent of the spherical interior solver."""
import json
import math
from pathlib import Path
import struct
import tempfile
import unittest
from unittest import mock

from worldsim import lola_global as g


class AngularTests(unittest.TestCase):
    def test_solid_angle_rows(self):
        for n in (1,2,3,24,1440):
            w=g.weights(n)
            self.assertAlmostEqual(math.fsum(w),1.,places=14)
            self.assertGreater(min(w),0.)
            self.assertLess(max(abs(x-y) for x,y in zip(w,reversed(w))),5.e-15)

    def test_equal_heights(self):
        r=g.moments([(1.25,)*12]*6,6)
        self.assertAlmostEqual(r["volume_minus_mean_m"],0.,places=7)
        self.assertAlmostEqual(r["angular_mean_radius_m"],1738650.,places=7)
        self.assertAlmostEqual(r["standard_deviation_m"],0.,places=7)

    def test_hemispheres(self):
        shape=[(1.,)*8]*2+[(-1.,)*8]*2
        r=g.moments(shape,4)
        r0=1737.4
        self.assertAlmostEqual(r["angular_mean_radius_m"],1000*r0)
        self.assertAlmostEqual(r["standard_deviation_m"],1000.)
        self.assertAlmostEqual(r["volume_equivalent_radius_m"],1000*(r0**3+3*r0)**(1/3))

    def test_latitude_weight(self):
        # Middle row between -30 and +30 is exactly half the solid angle.
        r=g.moments([(0.,)*6,(2.,)*6,(0.,)*6],3)
        self.assertAlmostEqual(r["angular_mean_radius_m"],1738400.)
        self.assertNotAlmostEqual(r["angular_mean_radius_m"],1737400.+2000/3)
        self.assertGreater(r["volume_minus_mean_m"],0)

    def test_rebin(self):
        shape=[tuple(math.sin(i*j) for i in range(24)) for j in range(12)]
        a=g.moments(shape,12)
        for k in (1,2,3,6):
            b=g.moments(g.coarsen(shape,12,k),12//k)
            self.assertAlmostEqual(a["angular_mean_radius_m"],b["angular_mean_radius_m"],places=8)
            self.assertGreaterEqual(a["volume_equivalent_radius_m"]+1.e-8,b["volume_equivalent_radius_m"])
        with self.assertRaises(ValueError):
            list(g.coarsen(shape,12,5))

    def test_bad_inputs(self):
        for row in ([],[(0.,)*4],[(0.,)*4]*3,[(0.,)*3]*2,
                    [(float("nan"),)*4]*2,[(29.,)*4]*2):
            with self.assertRaises(ValueError):
                g.moments(row,2)
        with self.assertRaises(ValueError):
            g.labels("UNIT = METER",4)

    def test_radial_moments(self):
        d=2710.
        R=1737400.
        for h in (0.,-1.,2.):
            r=g.moments([(h,h)],1)
            m,i=g.relief_terms(r,R,d)
            B=R+h*1000
            self.assertAlmostEqual(m/max(abs(m),1.),4*math.pi*d*(B**3-R**3)/3/max(abs(m),1.),places=11)
            self.assertAlmostEqual(i/max(abs(i),1.),8*math.pi*d*(B**5-R**5)/15/max(abs(i),1.),places=11)

    def test_uniform_surface_solve(self):
        flat=g.moments([(0.,0.)],1)
        rows=g.shape_sensitivity(flat)
        self.assertEqual(len(rows),24)
        for row in rows:
            self.assertLess(abs(row["mass_residual"]),1.e-12)
            self.assertLess(abs(row["solid_inertia_residual"]),1.e-12)
            if row["surface"]=="jpl":
                self.assertAlmostEqual(row["top_shift_kg_m3"],0.,places=9)
                self.assertAlmostEqual(row["bottom_shift_kg_m3"],0.,places=9)

    def test_binary_layout(self):
        with tempfile.TemporaryDirectory() as td:
            path=Path(td)/"grid"
            data=struct.pack("<8f",*range(8))
            path.write_bytes(data)
            self.assertEqual(list(g.stream(path,2)),[(0.,1.,2.,3.),(4.,5.,6.,7.)])
            for bad in (data[:-1],data+b"x"):
                path.write_bytes(bad)
                with self.assertRaises(ValueError):
                    list(g.stream(path,2))

    def test_no_implicit_download(self):
        with tempfile.TemporaryDirectory() as td, mock.patch("urllib.request.urlopen") as op:
            with self.assertRaises(FileNotFoundError):
                g.analyze(Path(td),4)
            op.assert_not_called()

    def test_tamper_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            f=Path(td)/"a"
            f.write_bytes(b"abc")
            g.fetch(f,3,g.sha(f))
            with self.assertRaises(ValueError):
                g.fetch(f,3,"0"*64)
            self.assertEqual(f.read_bytes(),b"abc")

    def test_stored_moments(self):
        archive=g.ROOT/"evidence"/"lola_global.json"
        report=json.loads(archive.read_text(encoding="utf8"))
        self.assertEqual([r["pixels_per_degree"] for r in report["products"]],[4,8,16])
        for case in report["products"]:
            n=case["pixels_per_degree"]
            self.assertEqual(case["samples"],180*360*n*n)
            self.assertTrue(case["pds_md5_match"])
            self.assertEqual(case["raster_sha256"],g.SOURCES[n][-1])
            self.assertEqual(case["label_sha256"],g.SOURCES[n][-2])
            self.assertLess(abs(case["mean_minus_williams_m"]),1.)
            self.assertTrue(3.<case["volume_minus_mean_m"]<3.3)
        self.assertFalse(report["products"][-1]["label_matches_extrema_at_metre"])
        expected=g.shape_sensitivity(report["products"][-1])
        self.assertEqual(len(report["relief"]),len(expected))
        for actual,ref in zip(report["relief"],expected):
            self.assertEqual(set(actual),set(ref))
            for k,v in ref.items():
                if type(v) is float:
                    self.assertTrue(math.isclose(actual[k],v,rel_tol=5.e-12,abs_tol=1.e-9),k)
                else:
                    self.assertEqual(actual[k],v)
