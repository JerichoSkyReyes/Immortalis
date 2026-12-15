"""T10 site layer checks on terrain whose answers are known exactly.

These test the method, not the Moon. The real-terrain check (LOLA tile vs
published illumination maps) is task T10a and needs the data download.
"""

import math
import os
import struct
import tempfile
import unittest

from worldsim.site import (
    MOON_OBLIQUITY_TO_ECLIPTIC_DEG,
    SYNODIC_MONTH_DAYS,
    TerrainGrid,
    horizon_profile,
    illumination_fraction,
    local_frame,
    read_pds3_img,
    slope_deg,
    sun_in_grid,
    visible_sun_fraction,
)

FLAT = TerrainGrid.from_function(lambda x, y: 0.0, 101, 100.0)
C = 50  # centre cell = the pole


class TestSlope(unittest.TestCase):
    def test_tilted_plane(self):
        for angle in (2.0, 10.0, 30.0):
            g = TerrainGrid.from_function(lambda x, y, a=angle: x * math.tan(math.radians(a)), 21, 5.0)
            self.assertAlmostEqual(slope_deg(g, 10, 10), angle, places=9)

    def test_diagonal_plane(self):
        k = math.tan(math.radians(15.0)) / math.sqrt(2.0)
        g = TerrainGrid.from_function(lambda x, y: k * (x + y), 21, 5.0)
        self.assertAlmostEqual(slope_deg(g, 10, 10), 15.0, places=9)

    def test_flat_is_zero(self):
        self.assertEqual(slope_deg(FLAT, C, C), 0.0)


class TestGeometry(unittest.TestCase):
    def test_pole_cell(self):
        lat, _lon = FLAT.latlon(C, C)
        self.assertAlmostEqual(lat, -90.0, places=9)

    def test_longitude_convention(self):
        # lon 0 toward +y (up the grid), lon 90E toward +x.
        self.assertAlmostEqual(FLAT.latlon(C - 10, C)[1], 0.0, places=6)
        self.assertAlmostEqual(FLAT.latlon(C, C + 10)[1], 90.0, places=6)

    def test_sun_at_pole_elevation_is_minus_declination(self):
        frame = local_frame(FLAT, C, C)
        t = SYNODIC_MONTH_DAYS * 2.3
        el, _ = sun_in_grid(frame, t)
        dec = MOON_OBLIQUITY_TO_ECLIPTIC_DEG * math.sin(2 * math.pi * t / 346.620)
        self.assertAlmostEqual(el, -dec, places=9)

    def test_sun_azimuth_follows_longitude(self):
        frame = local_frame(FLAT, C, C)
        self.assertAlmostEqual(sun_in_grid(frame, 0.0)[1], 0.0, places=6)          # subsolar lon 0 -> +y
        self.assertAlmostEqual(sun_in_grid(frame, SYNODIC_MONTH_DAYS / 4)[1], 270.0, places=6)  # lon 270 -> -x


class TestHorizon(unittest.TestCase):
    def test_flat_horizon_is_curvature_dip(self):
        prof = horizon_profile(FLAT, C, C, n_azimuths=8)
        expected = -math.degrees(math.atan2(100.0, 2 * FLAT.radius))   # first step dominates
        for v in prof:
            self.assertAlmostEqual(v, expected, places=6)

    def test_wall_blocks_one_direction(self):
        # 500 m wall 3 km toward +y only.
        g = TerrainGrid.from_function(lambda x, y: 500.0 if 2900 <= y <= 3100 else 0.0, 101, 100.0)
        prof = horizon_profile(g, C, C, n_azimuths=4)
        self.assertGreater(prof[0], 9.0)       # atan(500/3000) = 9.46 deg, minus curvature
        self.assertLess(prof[2], 0.0)          # nothing toward -y


class TestSunDisk(unittest.TestCase):
    def test_disk_fraction(self):
        self.assertEqual(visible_sun_fraction(1.0, 0.0), 1.0)
        self.assertEqual(visible_sun_fraction(-1.0, 0.0), 0.0)
        self.assertAlmostEqual(visible_sun_fraction(0.0, 0.0), 0.5, places=12)


class TestIllumination(unittest.TestCase):
    def test_flat_pole_is_lit_half_the_time(self):
        # Sun latitude is symmetric about 0, horizon dip is 0.0016 deg: expect 0.5 + tiny.
        f = illumination_fraction(FLAT, C, C, n_azimuths=72)
        self.assertAlmostEqual(f, 0.5, delta=0.003)

    def test_crater_floor_is_permanently_dark(self):
        # Bowl: walls rise 10 deg from 500 m out. The Sun never exceeds 1.81 deg (1.543 + disk).
        bowl = lambda x, y: max(0.0, math.hypot(x, y) - 500.0) * math.tan(math.radians(10.0))
        g = TerrainGrid.from_function(bowl, 101, 100.0)
        self.assertEqual(illumination_fraction(g, C, C, n_azimuths=72), 0.0)

    def test_high_peak_is_always_lit(self):
        # Point 1500 m above flat ground: horizon well below -1.81 deg everywhere.
        peak = lambda x, y: 1500.0 if math.hypot(x, y) < 1.0 else 0.0
        g = TerrainGrid.from_function(peak, 101, 100.0)
        self.assertEqual(illumination_fraction(g, C, C, n_azimuths=72), 1.0)

    def test_observer_height_helps(self):
        bowl = lambda x, y: max(0.0, math.hypot(x, y) - 1000.0) * math.tan(math.radians(1.0))
        g = TerrainGrid.from_function(bowl, 101, 100.0)
        low = illumination_fraction(g, C, C, n_azimuths=72)
        high = illumination_fraction(g, C, C, n_azimuths=72, observer_height_m=200.0)
        self.assertGreater(high, low)


class TestPds3Reader(unittest.TestCase):
    def test_round_trip(self):
        lines, samples = 3, 4
        vals = [float(k) for k in range(lines * samples)]
        label = (
            "PDS_VERSION_ID = PDS3\n"
            f"LINES = {lines}\nLINE_SAMPLES = {samples}\nSAMPLE_TYPE = PC_REAL\nSAMPLE_BITS = 32\n"
            "SCALING_FACTOR = 2.0\nOFFSET = 1737400.0\n"
            "MAP_SCALE = 5.0 <METERS/PIXEL>\nLINE_PROJECTION_OFFSET = 1.0\nSAMPLE_PROJECTION_OFFSET = 1.5\n"
            "A_AXIS_RADIUS = 1737.4 <KM>\nEND\n"
        )
        with tempfile.TemporaryDirectory() as d:
            img, lbl = os.path.join(d, "t.img"), os.path.join(d, "t.lbl")
            with open(img, "wb") as fh:
                fh.write(struct.pack(f"<{len(vals)}f", *vals))
            with open(lbl, "w") as fh:
                fh.write(label)
            g = read_pds3_img(img, lbl)
        self.assertEqual((g.n_rows, g.n_cols, g.cell), (3, 4, 5.0))
        # LOLA labels: OFFSET equal to the reference radius is NOT a height (HEIGHT = DN * SCALING_FACTOR).
        self.assertEqual(g.height(2, 3), 11 * 2.0)
        self.assertEqual(g.radius, 1737.4e3)


class TestT10aRealTerrainTools(unittest.TestCase):
    """Tools added for real LOLA grids (T10a). Exact cases only; real-data numbers are in outputs/site_cr1.json."""

    def _write_img(self, d, lines, samples, offset="1737400.", l0=None, s0=None):
        from array import array as _a
        vals = _a("h", range(lines * samples))
        img, lbl = os.path.join(d, "t.img"), os.path.join(d, "t.lbl")
        with open(img, "wb") as fh:
            fh.write(struct.pack(f"<{len(vals)}h", *vals))
        l0 = (lines - 1) / 2.0 if l0 is None else l0
        s0 = (samples - 1) / 2.0 if s0 is None else s0
        with open(lbl, "w") as fh:
            fh.write(
                "PDS_VERSION_ID = PDS3\n"
                f"LINES = {lines}\nLINE_SAMPLES = {samples}\nSAMPLE_TYPE = LSB_INTEGER\nSAMPLE_BITS = 16\n"
                f"UNIT = METER\nSCALING_FACTOR = 0.5\nOFFSET = {offset}\n"
                f"MAP_SCALE = 20 <m/pix>\nLINE_PROJECTION_OFFSET = {l0}\nSAMPLE_PROJECTION_OFFSET = {s0}\n"
                "A_AXIS_RADIUS = 1737.4 <km>\nEND\n")
        return img, lbl

    def test_window_matches_full_read(self):
        with tempfile.TemporaryDirectory() as d:
            img, lbl = self._write_img(d, 9, 11)
            full = read_pds3_img(img, lbl)
            win = read_pds3_img(img, lbl, (2, 4, 3, 5))
        self.assertEqual((win.n_rows, win.n_cols), (4, 5))
        for i in range(4):
            for j in range(5):
                self.assertEqual(win.height(i, j), full.height(i + 2, j + 3))
                self.assertEqual((win.x(j), win.y(i)), (full.x(j + 3), full.y(i + 2)))

    def test_int16_kept_with_scale(self):
        with tempfile.TemporaryDirectory() as d:
            img, lbl = self._write_img(d, 3, 3)
            g = read_pds3_img(img, lbl)
        self.assertEqual(g.h.typecode, "h")
        self.assertEqual(g.height(1, 2), 5 * 0.5)

    def test_offset_other_than_radius_is_added(self):
        with tempfile.TemporaryDirectory() as d:
            img, lbl = self._write_img(d, 3, 3, offset="100.0")
            g = read_pds3_img(img, lbl)
        self.assertEqual(g.height(1, 2), 5 * 0.5 + 100.0)

    def test_pole_is_at_grid_centre(self):
        # LOLA grids put the pole between the middle cells: x = (sample - s0 - 1) * cell.
        with tempfile.TemporaryDirectory() as d:
            img, lbl = self._write_img(d, 4, 4)
            g = read_pds3_img(img, lbl)
        self.assertAlmostEqual(g.x(0) + g.x(3), 0.0)
        self.assertAlmostEqual(g.y(0) + g.y(3), 0.0)

    def test_xy_round_trip_with_latlon(self):
        from worldsim.site import xy_south_polar
        g = TerrainGrid.from_function(lambda x, y: 0.0, 3, 20.0)
        for lat, lon in ((-89.4394, 222.8065), (-85.0, 10.0), (-87.5, 300.0)):
            x, y = xy_south_polar(lat, lon)
            g2 = TerrainGrid([0.0], 1, 1, 1.0, x, y)
            la, lo = g2.latlon(0, 0)
            self.assertAlmostEqual(la, lat, places=9)
            self.assertAlmostEqual(lo, lon, places=9)

    def test_xy_matches_lola_grid_edges(self):
        # LOLA grid sizes are rounded to a multiple of 16 px, so each edge sits within a few
        # pixels of its nominal latitude (labels of LDEM_80S_80M, LDEM_85S_20M, LDEM_875S_5M).
        from worldsim.site import xy_south_polar
        for lat, cell, half_px in ((-80.0, 80.0, 3800), (-85.0, 20.0, 7584), (-87.5, 5.0, 15168)):
            x, y = xy_south_polar(lat, 0.0)
            self.assertAlmostEqual(y / cell, half_px, delta=5.0)

    def test_multi_grid_falls_back_to_coarse(self):
        from worldsim.site import horizon_profile_multi
        # Fine grid: flat, 1 km across. Coarse grid: 20 km, with a 500 m wall at y = +5 km.
        fine = TerrainGrid.from_function(lambda x, y: 0.0, 51, 20.0)
        coarse = TerrainGrid.from_function(lambda x, y: 500.0 if y >= 5000.0 else 0.0, 201, 100.0)
        p_multi = horizon_profile_multi([fine, coarse], 0.0, 0.0, 8)
        p_fine = horizon_profile_multi([fine], 0.0, 0.0, 8)
        self.assertGreater(p_multi[0], 5.0)      # azimuth 0 looks along +y at the wall
        self.assertLess(p_fine[0], 0.0)          # fine grid alone cannot see it
        self.assertLess(p_multi[4], 0.0)         # azimuth 180: no wall

    def test_multi_grid_matches_single_grid(self):
        from worldsim.site import horizon_profile_multi
        bowl = lambda x, y: 0.002 * (x * x + y * y) ** 0.5 * 10
        g = TerrainGrid.from_function(bowl, 101, 50.0)
        c = 50
        a = horizon_profile(g, c, c, 36, 2.0)
        b = horizon_profile_multi([g], g.x(c), g.y(c), 36, 2.0)
        for u, v in zip(a, b):
            self.assertAlmostEqual(u, v, delta=0.05)


def _write_tiff(path, width, height, values, cell, tie_x, tie_y, pixel_is_point=False, tile=None):
    """Minimal little-endian float32 GeoTIFF writer for tests (strips, or tiles if tile=(tw, th))."""
    entries = []
    blobs = []

    def add(tag, typ, vals):
        entries.append((tag, typ, vals))

    data_chunks = []
    if tile:
        tw, th = tile
        across, down = (width + tw - 1) // tw, (height + th - 1) // th
        for ty in range(down):
            for tx in range(across):
                buf = []
                for r in range(th):
                    for c in range(tw):
                        row, col = ty * th + r, tx * tw + c
                        buf.append(values[row * width + col] if row < height and col < width else 0.0)
                data_chunks.append(struct.pack(f"<{len(buf)}f", *buf))
    else:
        data_chunks.append(struct.pack(f"<{width * height}f", *values))
    add(256, 4, [width]); add(257, 4, [height]); add(258, 3, [32]); add(259, 3, [1])
    add(262, 3, [1]); add(277, 3, [1]); add(339, 3, [3])
    if tile:
        add(322, 3, [tile[0]]); add(323, 3, [tile[1]])
        add(324, 4, [0] * len(data_chunks)); add(325, 4, [len(b) for b in data_chunks])
    else:
        add(273, 4, [0]); add(278, 4, [height]); add(279, 4, [len(data_chunks[0])])
    add(33550, 12, [cell, cell, 0.0])
    add(33922, 12, [0.0, 0.0, 0.0, tie_x, tie_y, 0.0])
    add(34735, 3, [1, 1, 0, 1, 1025, 0, 1, 2 if pixel_is_point else 1])
    entries.sort()
    size = {3: 2, 4: 4, 12: 8}
    code = {3: "H", 4: "I", 12: "d"}
    ifd_off = 8
    ifd_len = 2 + 12 * len(entries) + 4
    extra_off = ifd_off + ifd_len
    extra = b""
    packed = []
    data_start = None
    # first pass: place out-of-line values, then image data after them
    for tag, typ, vals in entries:
        nbytes = size[typ] * len(vals)
        if nbytes > 4:
            packed.append((tag, typ, len(vals), extra_off + len(extra)))
            extra += b"\0" * nbytes
        else:
            packed.append((tag, typ, len(vals), None))
    data_start = extra_off + len(extra)
    offsets, pos = [], data_start
    for b in data_chunks:
        offsets.append(pos); pos += len(b)
    out_entries, extra = b"", bytearray(extra)
    for (tag, typ, vals), (_, _, cnt, off) in zip(entries, packed):
        if tag in (273, 324):
            vals = offsets
        raw = struct.pack("<" + code[typ] * len(vals), *vals)
        if off is None:
            out_entries += struct.pack("<HHI", tag, typ, cnt) + raw.ljust(4, b"\0")
        else:
            extra[off - extra_off: off - extra_off + len(raw)] = raw
            out_entries += struct.pack("<HHII", tag, typ, cnt, off)
    with open(path, "wb") as fh:
        fh.write(b"II" + struct.pack("<HI", 42, ifd_off))
        fh.write(struct.pack("<H", len(entries)) + out_entries + struct.pack("<I", 0))
        fh.write(bytes(extra))
        for b in data_chunks:
            fh.write(b)


class TestGeoTiffReader(unittest.TestCase):
    def test_strips_pixel_is_area(self):
        from worldsim.site import read_geotiff
        vals = [float(k) for k in range(5 * 3)]
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "a.tif")
            _write_tiff(p, 5, 3, vals, 5.0, -1000.0, 2000.0)
            g = read_geotiff(p)
        self.assertEqual((g.n_rows, g.n_cols, g.cell), (3, 5, 5.0))
        self.assertEqual(g.height(2, 4), 14.0)
        # PixelIsArea: tie point is the corner, so the first cell centre is half a cell in.
        self.assertEqual((g.x(0), g.y(0)), (-997.5, 1997.5))

    def test_pixel_is_point(self):
        from worldsim.site import read_geotiff
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "b.tif")
            _write_tiff(p, 2, 2, [1.0, 2.0, 3.0, 4.0], 5.0, -1000.0, 2000.0, pixel_is_point=True)
            g = read_geotiff(p)
        self.assertEqual((g.x(0), g.y(0)), (-1000.0, 2000.0))

    def test_tiled_matches_strips(self):
        from worldsim.site import read_geotiff
        w, h = 7, 5
        vals = [float(3 * k + 1) for k in range(w * h)]
        with tempfile.TemporaryDirectory() as d:
            a, b = os.path.join(d, "s.tif"), os.path.join(d, "t.tif")
            _write_tiff(a, w, h, vals, 5.0, 0.0, 0.0)
            _write_tiff(b, w, h, vals, 5.0, 0.0, 0.0, tile=(4, 4))
            ga, gb = read_geotiff(a), read_geotiff(b)
        for i in range(h):
            for j in range(w):
                self.assertEqual(ga.height(i, j), gb.height(i, j))

    def test_nodata_becomes_nan(self):
        from worldsim.site import read_geotiff
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "n.tif")
            _write_tiff(p, 2, 1, [5.0, -3.4e38], 5.0, 0.0, 0.0)
            g = read_geotiff(p)
        self.assertTrue(math.isnan(g.height(0, 1)))
