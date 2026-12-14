"""Tests for worldsim.ephem (real dated Sun, task T10b, 2026-12-13) and dated sunlight.

1. A tiny SPK file is written here with known Chebyshev coefficients, so the reader has an
   exact expected answer without any download.
2. If the real NAIF files are present (data/nasa/eph, fetched by start.py), the Sun vector
   is checked against values computed with NASA's own CSPICE toolkit (spiceypy 8.4.0,
   furnsh de421.bsp + moon_pa_de421_1900-2050.bpc + moon_080317.tf + moon_assoc_me.tf,
   spkpos('SUN', et, 'MOON_ME', 'LT', 'MOON')). Skipped when the files are missing.
"""
import datetime
import math
import os
import struct
import tempfile
import unittest

from worldsim.ephem import SPK, SunInMoonFrame, utc_to_et, et_to_utc
from worldsim.site import TerrainGrid, illumination_dated, local_frame

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EPH = os.path.join(ROOT, "data", "nasa", "eph")
KERNELS = [os.path.join(EPH, n) for n in ("de421.bsp", "moon_pa_de421_1900-2050.bpc", "moon_080317.tf")]


def write_spk(path, coeffs_per_record, init, intlen, target=10, center=0):
    """One type-2 segment; coeffs_per_record = list of [cx, cy, cz] coefficient lists."""
    nc = len(coeffs_per_record[0][0])
    rsize = 2 + 3 * nc
    n = len(coeffs_per_record)
    data = []
    for k, (cx, cy, cz) in enumerate(coeffs_per_record):
        mid = init + (k + 0.5) * intlen
        data += [mid, intlen / 2.0] + list(cx) + list(cy) + list(cz)
    data += [init, intlen, float(rsize), float(n)]
    begin = 3 * 128 + 1
    end = begin + len(data) - 1
    rec1 = bytearray(1024)
    rec1[0:8] = b"DAF/SPK "
    struct.pack_into("<ii", rec1, 8, 2, 6)
    struct.pack_into("<iii", rec1, 76, 2, 2, end + 1)
    rec1[88:96] = b"LTL-IEEE"
    rec2 = bytearray(1024)
    struct.pack_into("<ddd", rec2, 0, 0.0, 0.0, 1.0)
    struct.pack_into("<dd", rec2, 24, init, init + n * intlen)
    struct.pack_into("<6i", rec2, 40, target, center, 1, 2, begin, end)
    rec3 = bytearray(b" " * 1024)
    with open(path, "wb") as fh:
        fh.write(rec1 + rec2 + rec3 + struct.pack("<%dd" % len(data), *data))


class TestSPKReader(unittest.TestCase):
    def test_chebyshev_values(self):
        # x = 1 + 2 T1 + 3 T2, y = -4 T1, z = 0.5 T2 in record 0; record 1 is shifted by +10
        recs = [([1, 2, 3], [0, -4, 0], [0, 0, 0.5]), ([11, 2, 3], [10, -4, 0], [10, 0, 0.5])]
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "t.bsp")
            write_spk(p, recs, init=100.0, intlen=50.0)
            spk = SPK(p)
            for et in (100.0, 112.5, 125.0, 149.0, 160.0, 199.0):
                k = 0 if et < 150.0 else 1
                s = (et - (100.0 + (k + 0.5) * 50.0)) / 25.0
                t2 = 2 * s * s - 1
                want = [1 + 2 * s + 3 * t2 + 10 * k, -4 * s + 10 * k, 0.5 * t2 + 10 * k]
                got = spk.position(10, 0, et)
                for a, b in zip(got, want):
                    self.assertAlmostEqual(a, b, places=12)
            with self.assertRaises(ValueError):
                spk.position(10, 0, 250.0)

    def test_time_scale(self):
        self.assertAlmostEqual(utc_to_et(datetime.datetime(2000, 1, 1, 12)), 69.184, places=6)
        t = datetime.datetime(2031, 7, 4, 3, 2, 1)
        self.assertEqual(et_to_utc(utc_to_et(t)), t)


@unittest.skipUnless(all(os.path.exists(p) for p in KERNELS), "NAIF files not downloaded yet")
class TestSunAgainstCSPICE(unittest.TestCase):
    def setUp(self):
        self.sun = SunInMoonFrame(*KERNELS)

    def test_vectors(self):
        u, d = self.sun.sun_vector(0.0)
        want = (-68511655.33718991, -129919865.70742711, 1589010.6226308635)   # CSPICE, km
        for a, b in zip(u, want):
            self.assertAlmostEqual(a * d, b, delta=2.0)      # 2 km of 147 million km
        u, _ = self.sun.sun_vector(1436574140.8473897)
        want = (-0.69052229496, -0.723137511901, 0.015846105003)
        cx = (u[1] * want[2] - u[2] * want[1], u[2] * want[0] - u[0] * want[2], u[0] * want[1] - u[1] * want[0])
        ang = math.degrees(math.sqrt(sum(c * c for c in cx))) * 3600   # small-angle separation
        self.assertLess(ang, 0.05)                           # arcsec

    def test_subsolar_latitude_within_obliquity(self):
        t0 = utc_to_et(datetime.datetime(2026, 1, 1))
        lats = [self.sun.subsolar_latlon(t0 + k * 86400.0 * 7)[0] for k in range(53 * 19)]
        self.assertLess(max(abs(v) for v in lats), 1.70)
        self.assertGreater(max(lats), 1.5)
        self.assertLess(min(lats), -1.5)


class FakeSun:
    """Sun circling the south pole at an elevation that steps between two values."""

    def __init__(self, frame, plan):
        self.up, self.ex, self.ey = frame
        self.plan = plan                        # list of (until_et, elevation_deg)

    def sun_vector(self, et):
        el = next(e for t, e in self.plan if et < t)
        az = math.radians(et / 3600.0)
        c, s = math.cos(math.radians(el)), math.sin(math.radians(el))
        v = [c * math.sin(az) * a + c * math.cos(az) * b + s * u for a, b, u in zip(self.ex, self.ey, self.up)]
        return v, 1.5e8


class TestIlluminationDated(unittest.TestCase):
    def test_runs_and_fractions(self):
        g = TerrainGrid([0.0] * 9, 3, 3, 20.0, -20.0, 20.0)
        prof = [0.0] * 720                      # flat horizon at 0 deg
        h = 3600.0
        # 10 h up (2 deg), 5 h down (-2 deg), 20 h up, 15 h down, 10 h up
        sun = FakeSun(local_frame(g, 1, 1), [(10 * h, 2.0), (15 * h, -2.0), (35 * h, 2.0),
                                             (50 * h, -2.0), (1e12, 2.0)])
        r = illumination_dated(g, 1, 1, prof, sun, 0.0, 60 * h, h)
        self.assertEqual(r["steps"], 60)
        self.assertAlmostEqual(r["fraction"], 40 / 60, places=9)
        self.assertAlmostEqual(r["lit_fraction"], 40 / 60, places=9)
        self.assertAlmostEqual(r["longest_dark_h"], 15.0)
        self.assertAlmostEqual(r["longest_light_h"], 20.0)
        self.assertEqual(r["dark_periods"][0], (35 * h, 50 * h))

    def test_partial_disk_counts_as_lit_by_default(self):
        g = TerrainGrid([0.0] * 9, 3, 3, 20.0, -20.0, 20.0)
        sun = FakeSun(local_frame(g, 1, 1), [(1e12, 0.1)])     # disk centre 0.1 deg up: part visible
        r = illumination_dated(g, 1, 1, [0.0] * 720, sun, 0.0, 10 * 3600.0, 3600.0)
        self.assertEqual(r["lit_fraction"], 1.0)
        self.assertTrue(0.5 < r["fraction"] < 1.0)
        r = illumination_dated(g, 1, 1, [0.0] * 720, sun, 0.0, 10 * 3600.0, 3600.0, lit_threshold=0.99)
        self.assertEqual(r["lit_fraction"], 0.0)


if __name__ == "__main__":
    unittest.main()
