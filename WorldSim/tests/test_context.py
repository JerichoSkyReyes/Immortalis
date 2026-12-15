"""Synthetic fixtures exercise the exchange only. They are not simulation evidence."""
import copy
import json
import math
from pathlib import Path
import tempfile
import unittest
import sim_context as api


def fixtures():
    shared = 6.6743e-11, 1.5e-15
    radius, mass = 1.7e6, 7.e22
    u = dict(frame="periodic_comoving", length_Mpc=10., Mpc_m=3.085677581491367e22,
             cells_per_axis=10, seed=0, present_background_age_Gyr=14.,
             snapshots=[dict(a=.25,z=3.,age_Gyr=2.),dict(a=.5,z=1.,age_Gyr=5.)])
    w = dict(frame="moon_center_physical", epoch="present_reference", model="mass_fitted_scaffold",
             radius_m=radius, mass_kg=mass, GM_m3_s2=shared[0]*mass,
             surface_g_m_s2=shared[0]*mass/radius**2,solid_I_over_MR2=.395)
    return (api.package("Immortalis","8.5.0-dev",b"test-u",*shared,u),
            api.package("Jericho WorldSim","0.5.0",b"test-w",*shared,w))


class ContextTests(unittest.TestCase):
    def setUp(self):
        self.left,self.right = fixtures()
        self.u,self.w = self.left["payload"],self.right["payload"]

    def test_detached_roundtrip(self):
        orig = copy.deepcopy((self.u,self.w))
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            api.save(base/"u.json",self.left)
            api.save(base/"w.json",self.right)
            (base/"ref").write_bytes(b"test-w")
            r = api.pair(api.read(base/"u.json"),api.read(base/"w.json",base/"ref"))
        self.assertFalse(r["dynamics_enabled"])
        self.assertIsNone(r["site_mapping"])
        self.assertEqual(r["background_gap_to_present_Gyr"],9.)
        self.assertAlmostEqual(r["physical_cell_at_final_m"]/3.085677581491367e22,.5)
        self.assertEqual(orig,(self.u,self.w))

    def test_integrity_and_provenance(self):
        raw=json.dumps(self.left).encode()
        self.assertEqual(api.decode(raw,b"test-u"), self.u)
        for changed in (raw.replace(b"8.5.0",b"8.5.1"),b'{"a":1,"a":2}',raw+b" "*api.MAX_BYTES):
            with self.assertRaises(ValueError):
                api.decode(changed)
        with self.assertRaises(ValueError):
            api.decode(raw,b"test-w")

    def test_no_control_or_extra_units(self):
        for context,k,x in ((self.u,"length_km",10.),(self.w,"force",1.),
                            (self.u,"frame","physical"),(self.w,"radius_m",1737.4),
                            (self.w,"GM_m3_s2",4902.8),(self.w,"solid_I_over_MR2",True),
                            (self.u,"cells_per_axis",0),(self.u,"present_background_age_Gyr",math.inf)):
            test = copy.deepcopy(context)
            test["context"][k]=x
            with self.subTest(key=k),self.assertRaises(ValueError):
                api.seal(test)

    def test_reversed_and_mismatched_roles(self):
        with self.assertRaises(ValueError):
            api.pair(self.w,self.u)
        self.u["G_sigma_m3_kg_s2"]*=2.
        with self.assertRaises(ValueError):
            api.pair(self.u,self.w)

    def test_clock_checks(self):
        for k,v in (("a",.25),("z",5.),("age_Gyr",2.),("age_Gyr",15.),("age_Gyr",math.nan)):
            test = copy.deepcopy(self.u)
            test["context"]["snapshots"][1][k] = v
            with self.assertRaises(ValueError):
                api.seal(test)
