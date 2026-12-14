"""Offline regression checks for the topography browser's input and coordinates."""
import json
import math
import tempfile
import unittest

from worldsim import surface as s


class SurfaceTests(unittest.TestCase):
    def test_wrap_and_poles(self):
        self.assertEqual(s.cell(90.,0.),0)
        self.assertEqual(s.cell(-90.,360.),s.WIDTH*(s.HEIGHT-1))
        self.assertEqual(s.cell(89.75, .25),s.WIDTH+1)
        self.assertEqual(s.cell(90.,-.125),s.WIDTH-1)
        self.assertEqual(s.cell(-90.,-720.125),s.WIDTH*s.HEIGHT-1)
        for i in (0,1,s.WIDTH,s.WIDTH*s.HEIGHT-1,s.WIDTH*421+24):
            self.assertEqual(s.cell(*s.coordinates(i)),i)
        for p in ((math.nan,0.),(0.,math.inf),(90.1,0.),(-90.1,180.)):
            with self.assertRaises(ValueError):
                s.cell(*p)
        for i in (-1,s.WIDTH*s.HEIGHT,3.2,True):
            with self.assertRaises(ValueError):
                s.coordinates(i)

    def test_payload(self):
        data=s.dataset()
        raw=s.pixels(data["grid"])
        self.assertEqual(len(raw),1036800)
        self.assertEqual(raw[data["high"]],max(raw))
        self.assertEqual(raw[data["low"]],min(raw))
        self.assertEqual(set(data["sensitivity"]),{"lola","jpl"})
        self.assertLessEqual(data["grid"]["maximum_rounding_m"],.5)
        self.assertEqual(s.coordinates(0),(89.875,.125))
        self.assertEqual(s.coordinates(len(raw)-1),(-89.875,359.875))

    def test_grid_changes(self):
        record=json.loads(s.RASTER.read_text(encoding="ascii"))
        for key,value in (("type","int16be"),("unit","kilometre"),("datum_m",1.),
                          ("source","0"*64),("width",360),("height",180),
                          ("sha256","0"*64),("maximum_rounding_m",.6),("encoded","AAAA")):
            with self.subTest(key=key),self.assertRaises(ValueError):
                s.pixels({**record,key:value})

    def test_build_offline(self):
        with tempfile.TemporaryDirectory() as td:
            html=s.build(td).read_text(encoding="utf8")
        self.assertNotIn("__MEASURED_MOON__",html)
        self.assertIn(s.SOURCES[4][-1],html)
        self.assertIn("Moon.html",html)
        self.assertNotIn("<script src=",html)
