"""Site layer (task T10): terrain grids, slope, horizons and sunlight at the lunar poles.

Standard library only. A terrain grid is a regular square grid of heights in a
polar stereographic projection (how LOLA polar maps are delivered):

    grid.height(i, j)   metres above the reference sphere, row i, column j
    grid.x(j), grid.y(i)  projected coordinates in metres, pole at (0, 0)

What this module does NOT do yet (honest limits):
  * The Sun model is a mean-motion model, not an ephemeris. It gets the long-run
    FRACTION of time a point is lit right, which is what published polar
    illumination maps report, but not the date of a given sunrise. Swap in
    JPL Horizons/SPICE vectors for dated work (task T10b).
  * Projection scale distortion is ignored (polar stereographic scale factor is
    1.0000 at the pole and 1.0015 at 85 deg latitude for a sphere; well under the
    5 m grid's own error for slope).
  * Earth visibility (for radio links) can reuse the horizon code; not wired up yet.
  * GeoTIFF: only uncompressed, single-band, strip or tile layout (what PGDA's LOLA site maps use).
"""

import math
import re
import struct
import sys
from array import array

R_MOON_REF_M = 1737.4e3        # LOLA polar DEMs use a 1737.4 km reference sphere (check each label)

# --- Sun model constants ----------------------------------------------------
# Moon's equator is tilted 1.543 deg to the ecliptic (Cassini state), so the Sun's
# latitude seen from the Moon swings +/-1.543 deg over one eclipse year
# (node to node, 346.62 d). The Sun goes once around the sky in one synodic month.
MOON_OBLIQUITY_TO_ECLIPTIC_DEG = 1.543   # about 1.54 deg in research sources (Cassini state); one textbook gives 1.59. T10b
SYNODIC_MONTH_DAYS = 29.530589           # S-LANG-1992 via S-NASA-LUNAR-LOD
ECLIPSE_YEAR_DAYS = 346.620              # general knowledge; T3b
SUN_ANGULAR_RADIUS_DEG = 0.2666          # mean, at 1 au; varies +/-1.7% over the year (general knowledge)


class TerrainGrid:
    """Heights on a square grid. Row 0 is the top (largest y), as in images."""

    def __init__(self, heights, n_rows, n_cols, cell_m, x0_m, y0_m, radius_m=R_MOON_REF_M, nodata=None,
                 h_scale=1.0):
        if len(heights) != n_rows * n_cols:
            raise ValueError("heights length does not match n_rows * n_cols")
        self.h = heights          # raw values; height = raw * h_scale (lets int16 LOLA grids stay small)
        self.h_scale = float(h_scale)
        self.n_rows, self.n_cols = n_rows, n_cols
        self.cell = float(cell_m)
        self.x0, self.y0 = float(x0_m), float(y0_m)   # centre of cell (0, 0)
        self.radius = radius_m
        self.nodata = nodata

    # coordinates
    def x(self, j):
        return self.x0 + j * self.cell

    def y(self, i):
        return self.y0 - i * self.cell

    def height(self, i, j):
        return self.h[i * self.n_cols + j] * self.h_scale

    def contains_xy(self, x, y):
        """True if bilinear interpolation is possible at (x, y)."""
        fj = (x - self.x0) / self.cell
        fi = (self.y0 - y) / self.cell
        return 0 <= fi < self.n_rows - 1 and 0 <= fj < self.n_cols - 1

    def cell_of_xy(self, x, y):
        """Nearest cell (i, j) to projected (x, y)."""
        return round((self.y0 - y) / self.cell), round((x - self.x0) / self.cell)

    def inside(self, i, j):
        return 0 <= i < self.n_rows and 0 <= j < self.n_cols

    def height_at_xy(self, x, y):
        """Bilinear height at projected (x, y); None outside the grid."""
        fj = (x - self.x0) / self.cell
        fi = (self.y0 - y) / self.cell
        i0, j0 = math.floor(fi), math.floor(fj)
        if not (0 <= i0 < self.n_rows - 1 and 0 <= j0 < self.n_cols - 1):
            return None
        di, dj = fi - i0, fj - j0
        h, n = self.h, self.n_cols
        k = i0 * n + j0
        h00, h01, h10, h11 = h[k], h[k + 1], h[k + n], h[k + n + 1]
        return (h00 * (1 - di) * (1 - dj) + h01 * (1 - di) * dj + h10 * di * (1 - dj) + h11 * di * dj) * self.h_scale

    def latlon(self, i, j):
        """Planetocentric latitude and east longitude (degrees) of a cell, south polar stereographic."""
        x, y = self.x(j), self.y(i)
        rho = math.hypot(x, y)
        colat = 2.0 * math.atan(rho / (2.0 * self.radius))
        lat = -(90.0 - math.degrees(colat))
        lon = math.degrees(math.atan2(x, y)) % 360.0   # south pole: lon 0 toward +y
        return lat, lon

    def xy_of_latlon(self, lat_deg, lon_deg):
        """South polar stereographic (x, y) in metres of a planetocentric lat / east lon."""
        return xy_south_polar(lat_deg, lon_deg, self.radius)

    @classmethod
    def from_function(cls, f, n, cell_m, radius_m=R_MOON_REF_M):
        """n x n grid centred on the pole with heights f(x, y). For tests and what-ifs."""
        x0 = -(n - 1) / 2.0 * cell_m
        y0 = (n - 1) / 2.0 * cell_m
        h = array("d", (f(x0 + j * cell_m, y0 - i * cell_m) for i in range(n) for j in range(n)))
        return cls(h, n, n, cell_m, x0, y0, radius_m)


def xy_south_polar(lat_deg, lon_deg, radius_m=R_MOON_REF_M):
    """Spherical south polar stereographic, true at the pole (LOLA DSMAP_POLAR, centre lon 0).

    rho = 2 R tan(colatitude / 2), x = rho sin(lon), y = rho cos(lon).
    """
    colat = math.radians(90.0 + lat_deg)
    rho = 2.0 * radius_m * math.tan(colat / 2.0)
    lon = math.radians(lon_deg)
    return rho * math.sin(lon), rho * math.cos(lon)


# --- Readers ------------------------------------------------------------------

def _pds3_label(text):
    """Flat key=value parse of a PDS3 label (enough for LOLA IMG products)."""
    out = {}
    for line in text.splitlines():
        m = re.match(r"\s*([A-Z0-9_^:]+)\s*=\s*(.+?)\s*$", line)
        if m and m.group(1) not in out:
            out[m.group(1)] = m.group(2).strip().strip('"')
    return out


def _num(value):
    return float(re.match(r"[-+0-9.eE]+", value).group(0))


def read_pds3_img(img_path, lbl_path=None, window=None):
    """Read a LOLA polar DEM in PDS3 IMG form (with a detached .LBL or attached label).

    Supports SAMPLE_TYPE PC_REAL/LSB_INTEGER/MSB_INTEGER, SAMPLE_BITS 16 or 32,
    SCALING_FACTOR and OFFSET, MAP_SCALE in km/pixel or m/pixel, and
    LINE/SAMPLE_PROJECTION_OFFSET. Heights are returned in metres above the
    reference sphere.

    OFFSET: LOLA labels put the reference radius (1737400 m) in OFFSET and say
    HEIGHT = DN * SCALING_FACTOR, PLANETARY_RADIUS = HEIGHT + OFFSET. So when OFFSET
    equals A_AXIS_RADIUS it is taken as the reference radius, not added to heights.
    Any other OFFSET is added.

    window = (row0, n_rows, col0, n_cols), 0-based, reads only that part of the
    file (the 5 m south-pole grid is 1.8 GB). Integer grids are kept as int16/int32
    with h_scale, so a full 20 m grid (230 M cells) fits in about 0.5 GB.
    """
    if lbl_path:
        with open(lbl_path, "r", errors="replace") as fh:
            lab = _pds3_label(fh.read())
        skip = 0
    else:
        with open(img_path, "rb") as fh:
            head = fh.read(65536)
        lab = _pds3_label(head.decode("latin-1"))
        rec = int(_num(lab.get("RECORD_BYTES", "0")))
        ptr = lab.get("^IMAGE", "1")
        skip = (int(_num(ptr)) - 1) * rec if "<BYTES>" not in ptr else int(_num(ptr)) - 1
    lines, samples = int(_num(lab["LINES"])), int(_num(lab["LINE_SAMPLES"]))
    bits = int(_num(lab["SAMPLE_BITS"]))
    stype = lab["SAMPLE_TYPE"].upper()
    big = stype.startswith("MSB") or stype in ("IEEE_REAL", "SUN_REAL")
    is_real = "REAL" in stype
    code = {(32, True): "f", (16, False): "h", (32, False): "i"}[(bits, is_real)]
    nbytes = bits // 8
    row0, n_rows, col0, n_cols = window if window else (0, lines, 0, samples)
    if not (0 <= row0 and row0 + n_rows <= lines and 0 <= col0 and col0 + n_cols <= samples):
        raise ValueError("window outside the image")
    vals = array(code)
    with open(img_path, "rb") as fh:
        for r in range(row0, row0 + n_rows):
            fh.seek(skip + (r * samples + col0) * nbytes)
            vals.frombytes(fh.read(n_cols * nbytes))
    if big != (sys.byteorder == "big"):
        vals.byteswap()
    unit = lab.get("UNIT", "METER").upper()
    if "METER" not in unit and unit != "M":
        raise ValueError(f"height UNIT {unit!r} is not metres")
    scale = _num(lab.get("SCALING_FACTOR", "1"))
    offset = _num(lab.get("OFFSET", "0"))
    radius = _num(lab.get("A_AXIS_RADIUS", "1737.4")) * 1000.0
    if abs(offset - radius) < 0.5:
        offset = 0.0     # OFFSET is the reference radius (LOLA convention), heights are DN * scale
    if offset == 0.0 and not is_real:
        h, h_scale = vals, scale
    else:
        h, h_scale = array("d", (v * scale + offset for v in vals)), 1.0
    ms = lab["MAP_SCALE"]
    cell = _num(ms) * (1000.0 if "KM" in ms.upper() else 1.0)
    l0 = _num(lab.get("LINE_PROJECTION_OFFSET", "0"))
    s0 = _num(lab.get("SAMPLE_PROJECTION_OFFSET", "0"))
    # PDS convention (1-based line/sample): x = (sample - s0 - 1) * cell, y = (1 - line + l0) * cell
    x0 = (col0 + 1 - s0 - 1) * cell
    y0 = (1 - (row0 + 1) + l0) * cell
    return TerrainGrid(h, n_rows, n_cols, cell, x0, y0, radius, h_scale=h_scale)


def read_pds3_around(img_path, lbl_path, x_m, y_m, half_size_m):
    """Read the square window of a polar IMG centred on projected (x, y), clipped to the file."""
    with open(lbl_path, "r", errors="replace") as fh:
        lab = _pds3_label(fh.read())
    lines, samples = int(_num(lab["LINES"])), int(_num(lab["LINE_SAMPLES"]))
    ms = lab["MAP_SCALE"]
    cell = _num(ms) * (1000.0 if "KM" in ms.upper() else 1.0)
    l0 = _num(lab.get("LINE_PROJECTION_OFFSET", "0"))
    s0 = _num(lab.get("SAMPLE_PROJECTION_OFFSET", "0"))
    col_c = x_m / cell + s0          # 0-based column of x
    row_c = l0 - y_m / cell          # 0-based row of y
    half = int(math.ceil(half_size_m / cell))
    r0 = max(0, int(row_c) - half)
    c0 = max(0, int(col_c) - half)
    r1 = min(lines, int(row_c) + half + 2)
    c1 = min(samples, int(col_c) + half + 2)
    return read_pds3_img(img_path, lbl_path, (r0, r1 - r0, c0, c1 - c0))


_TIFF_TYPES = {1: ("B", 1), 2: ("s", 1), 3: ("H", 2), 4: ("I", 4), 5: ("II", 8), 6: ("b", 1),
               8: ("h", 2), 9: ("i", 4), 11: ("f", 4), 12: ("d", 8), 16: ("Q", 8)}


def read_geotiff(path, radius_m=R_MOON_REF_M, nodata_below=-1e30):
    """Read an uncompressed single-band GeoTIFF (float32/64 or integer) as a TerrainGrid.

    Georeferencing from ModelPixelScale (33550) and ModelTiepoint (33922), assumed to be
    projected metres in the same south polar stereographic projection as LOLA. Pixel
    registration follows GTRasterTypeGeoKey: PixelIsArea (default) puts the tie point at
    the cell corner; PixelIsPoint at the cell centre. Values below nodata_below become
    NaN. Raises on compressed files rather than guessing.
    """
    with open(path, "rb") as fh:
        raw = fh.read()
    bo = {b"II": "<", b"MM": ">"}[raw[:2]]
    if struct.unpack_from(bo + "H", raw, 2)[0] != 42:
        raise ValueError("not a classic TIFF (BigTIFF is not supported)")
    ifd = struct.unpack_from(bo + "I", raw, 4)[0]
    n = struct.unpack_from(bo + "H", raw, ifd)[0]
    tags = {}
    for k in range(n):
        tag, typ, cnt, val = struct.unpack_from(bo + "HHI4s", raw, ifd + 2 + 12 * k)
        code, size = _TIFF_TYPES[typ]
        total = size * cnt
        src = val if total <= 4 else raw[struct.unpack(bo + "I", val)[0]:][:total]
        if typ == 2:
            tags[tag] = src[:cnt].rstrip(b"\0").decode("latin-1")
        else:
            m = len(code)
            tags[tag] = struct.unpack(bo + code[0] * (cnt * m), src[:total])
    width, height = tags[256][0], tags[257][0]
    bits = tags[258][0]
    if tags.get(259, (1,))[0] != 1:
        raise ValueError("compressed GeoTIFF not supported")
    if tags.get(277, (1,))[0] != 1:
        raise ValueError("only single-band GeoTIFF supported")
    fmt = tags.get(339, (1,))[0]                 # 1 uint, 2 int, 3 float
    code = {(3, 32): "f", (3, 64): "d", (2, 16): "h", (2, 32): "i", (1, 8): "B", (1, 16): "H",
            (1, 32): "I"}[(fmt, bits)]
    bps = bits // 8
    vals = array(code, bytes(width * height * bps))
    if 322 in tags:                              # tiled
        tw, th = tags[322][0], tags[323][0]
        offs, tiles_across = tags[324], (width + tw - 1) // tw
        for t, off in enumerate(offs):
            ty, tx = divmod(t, tiles_across)
            tile = array(code)
            tile.frombytes(raw[off:off + tw * th * bps])
            if bo != ("<" if sys.byteorder == "little" else ">"):
                tile.byteswap()
            for r in range(th):
                row = ty * th + r
                if row >= height:
                    break
                c0 = tx * tw
                ncol = min(tw, width - c0)
                vals[row * width + c0: row * width + c0 + ncol] = tile[r * tw: r * tw + ncol]
    else:                                        # strips
        data = bytearray()
        for off, cnt in zip(tags[273], tags[279]):
            data += raw[off:off + cnt]
        vals = array(code)
        vals.frombytes(bytes(data[:width * height * bps]))
        if bo != ("<" if sys.byteorder == "little" else ">"):
            vals.byteswap()
    if code in "fd":
        nan = float("nan")
        h = array("d", (v if v > nodata_below and v == v else nan for v in vals))
    else:
        h = array("d", vals)
    sx, sy = tags[33550][0], tags[33550][1]
    tp = tags[33922]                             # (i, j, k, X, Y, Z)
    pixel_is_point = False
    geokeys = tags.get(34735)
    if geokeys:
        for q in range(geokeys[3]):
            key, _loc, _cnt, value = geokeys[4 + 4 * q: 8 + 4 * q]
            if key == 1025:                      # GTRasterTypeGeoKey
                pixel_is_point = (value == 2)
    shift = 0.0 if pixel_is_point else 0.5
    x0 = tp[3] + (shift - tp[0]) * sx
    y0 = tp[4] - (shift - tp[1]) * sy
    if abs(sx - sy) > 1e-9 * sx:
        raise ValueError("non-square pixels")
    return TerrainGrid(h, height, width, sx, x0, y0, radius_m)


# --- Slope ------------------------------------------------------------------

def slope_deg(grid, i, j):
    """Slope in degrees from central differences (one-sided at edges)."""
    def d(a, b, step):
        return (a - b) / step
    i1, i2 = max(i - 1, 0), min(i + 1, grid.n_rows - 1)
    j1, j2 = max(j - 1, 0), min(j + 1, grid.n_cols - 1)
    dzdx = d(grid.height(i, j2), grid.height(i, j1), (j2 - j1) * grid.cell)
    dzdy = d(grid.height(i1, j), grid.height(i2, j), (i2 - i1) * grid.cell)
    return math.degrees(math.atan(math.hypot(dzdx, dzdy)))


def slope_map(grid):
    return array("d", (slope_deg(grid, i, j) for i in range(grid.n_rows) for j in range(grid.n_cols)))


# --- Horizon ----------------------------------------------------------------

def horizon_profile(grid, i, j, n_azimuths=360, observer_height_m=0.0, max_distance_m=None, step_cells=1.0):
    """Horizon elevation angle (degrees) for azimuths 0..360 (0 = grid +y, clockwise).

    Marches outward along each azimuth with bilinear heights and includes the
    curvature drop d^2 / (2R). Only terrain inside the grid can block; a grid that
    is too small makes the horizon too low (too much sun). Use a grid that reaches
    the far ridges (published work uses about 100+ km for pole sites).
    """
    x, y = grid.x(j), grid.y(i)
    h0 = grid.height(i, j) + observer_height_m
    step = step_cells * grid.cell
    if max_distance_m is None:
        max_distance_m = grid.cell * math.hypot(grid.n_rows, grid.n_cols)
    out = []
    for k in range(n_azimuths):
        az = 2.0 * math.pi * k / n_azimuths
        sx, sy = math.sin(az), math.cos(az)
        best = -math.pi / 2.0
        d = step
        while d <= max_distance_m:
            h = grid.height_at_xy(x + d * sx, y + d * sy)
            if h is None:
                break
            ang = math.atan2(h - h0 - d * d / (2.0 * grid.radius), d)
            if ang > best:
                best = ang
            d += step
        if best == -math.pi / 2.0:
            best = -math.atan2(max(step, 0.0), 2.0 * grid.radius)   # no terrain sampled: smooth sphere
        out.append(math.degrees(best))
    return out


def horizon_at(profile, azimuth_deg):
    n = len(profile)
    f = (azimuth_deg % 360.0) / 360.0 * n
    k = int(f) % n
    t = f - int(f)
    return profile[k] * (1 - t) + profile[(k + 1) % n] * t


def horizon_profile_multi(grids, x, y, n_azimuths=720, observer_height_m=0.0, max_distance_m=None):
    """Horizon elevation (deg) at projected (x, y) from several nested grids.

    grids: finest first (for example LOLA 20 m then 80 m). Along each azimuth the
    march uses the finest grid that covers the current point, stepping one cell of
    that grid, and stops when no grid covers it. Observer height comes from the
    finest grid. Curvature drop d^2 / 2R as in horizon_profile. All grids must share
    the projection and reference radius (LOLA polar products do).
    """
    base = grids[0]
    h_ground = base.height_at_xy(x, y)
    if h_ground is None:
        raise ValueError("observer outside the finest grid")
    h0 = h_ground + observer_height_m
    two_r = 2.0 * base.radius
    if max_distance_m is None:
        max_distance_m = max(g.cell * math.hypot(g.n_rows, g.n_cols) for g in grids)
    out = []
    for k in range(n_azimuths):
        az = 2.0 * math.pi * k / n_azimuths
        sx, sy = math.sin(az), math.cos(az)
        best = -1e9    # tangent of elevation
        d = 0.0
        gi = 0
        while True:
            g = grids[gi]
            d += g.cell
            if d > max_distance_m:
                break
            px, py = x + d * sx, y + d * sy
            h = g.height_at_xy(px, py)
            while h is None and gi + 1 < len(grids):
                gi += 1
                g = grids[gi]
                h = g.height_at_xy(px, py)
            if h is None:
                break
            t = (h - h0 - d * d / two_r) / d
            if t > best:
                best = t
        out.append(math.degrees(math.atan(best)) if best > -1e8 else 0.0)
    return out


# --- Sun --------------------------------------------------------------------

def sun_vector(t_days):
    """Unit vector to the Sun in the Moon body frame (X = lon 0, Y = lon 90E, Z = north).

    Mean-motion model: subsolar latitude = obliquity * sin(2 pi t / eclipse year),
    subsolar longitude = -360 deg * t / synodic month. Phase zero is arbitrary, so
    use it for long-run fractions, not dates (task T10b: ephemeris).
    """
    dec = math.radians(MOON_OBLIQUITY_TO_ECLIPTIC_DEG) * math.sin(2.0 * math.pi * t_days / ECLIPSE_YEAR_DAYS)
    lon = -2.0 * math.pi * t_days / SYNODIC_MONTH_DAYS
    return (math.cos(dec) * math.cos(lon), math.cos(dec) * math.sin(lon), math.sin(dec))


def _body_point(grid, x, y):
    """Inverse south polar stereographic: map (x, y) to a body-frame point on the sphere."""
    rho = math.hypot(x, y)
    colat = 2.0 * math.atan(rho / (2.0 * grid.radius))
    lon = math.atan2(x, y)
    s = math.sin(colat)
    return (s * math.cos(lon), s * math.sin(lon), -math.cos(colat))


def local_frame(grid, i, j):
    """(up, map_x_dir, map_y_dir) unit vectors in the body frame at cell (i, j)."""
    x, y = grid.x(j), grid.y(i)
    e = 0.5 * grid.cell
    up = _body_point(grid, x, y)
    def unit_diff(a, b):
        v = tuple(p - q for p, q in zip(a, b))
        n = math.sqrt(sum(c * c for c in v))
        return tuple(c / n for c in v)
    ex = unit_diff(_body_point(grid, x + e, y), _body_point(grid, x - e, y))
    ey = unit_diff(_body_point(grid, x, y + e), _body_point(grid, x, y - e))
    return up, ex, ey


def sun_in_grid(frame, t_days):
    """Sun elevation (deg above the local horizontal plane) and grid azimuth (deg from +y toward +x)."""
    up, ex, ey = frame
    s = sun_vector(t_days)
    dot = lambda a, b: a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
    el = math.degrees(math.asin(max(-1.0, min(1.0, dot(s, up)))))
    az = math.degrees(math.atan2(dot(s, ex), dot(s, ey))) % 360.0
    return el, az


def visible_sun_fraction(sun_el_deg, horizon_el_deg, radius_deg=SUN_ANGULAR_RADIUS_DEG):
    """Fraction of the solar disk above a locally flat horizon (circular-segment area)."""
    d = (sun_el_deg - horizon_el_deg) / radius_deg
    if d >= 1.0:
        return 1.0
    if d <= -1.0:
        return 0.0
    return (math.acos(-d) + d * math.sqrt(1.0 - d * d)) / math.pi   # area of segment / disk


def illumination_fraction(grid, i, j, days=ECLIPSE_YEAR_DAYS * 6, step_hours=6.0,
                          observer_height_m=0.0, n_azimuths=360, profile=None):
    """Long-run fraction of time the Sun's disk is visible (disk-area weighted).

    Default span: six eclipse years (about 5.7 years), long enough that the
    arbitrary phase of the mean Sun averages out.
    """
    frame = local_frame(grid, i, j)
    if profile is None:
        profile = horizon_profile(grid, i, j, n_azimuths, observer_height_m)
    n = int(days * 24.0 / step_hours)
    total = 0.0
    for k in range(n):
        el, az = sun_in_grid(frame, k * step_hours / 24.0)
        total += visible_sun_fraction(el, horizon_at(profile, az))
    return total / n


# --- Dated sunlight (task T10b) -------------------------------------------------

def sun_in_grid_vec(frame, s):
    """Like sun_in_grid but for a given unit Sun vector s in the body (MOON_ME) frame."""
    up, ex, ey = frame
    dot = lambda a, b: a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
    el = math.degrees(math.asin(max(-1.0, min(1.0, dot(s, up)))))
    az = math.degrees(math.atan2(dot(s, ex), dot(s, ey))) % 360.0
    return el, az


def illumination_dated(grid, i, j, profile, sun, et_start, et_end, step_s=3600.0, lit_threshold=0.0):
    """Sunlight at a cell over a real date range, with the Sun from worldsim.ephem.

    sun: a worldsim.ephem.SunInMoonFrame. Returns a dict with
      fraction          time-average of the visible solar-disk fraction (as published maps)
      lit_fraction      fraction of steps with MORE than lit_threshold of the disk visible
      longest_dark_h    longest run of steps not lit, in hours
      longest_light_h   longest run of lit steps, in hours
      dark_periods      list of (et_start, et_end) dark runs, longest first (top 10)
    Default lit_threshold 0.0 = "any part of the Sun visible", the definition used for
    the published longest-darkness numbers (S-MARCOFIGUERA-2014).
    Runs touching the ends of the range are cut there (they may be longer in reality).
    """
    frame = local_frame(grid, i, j)
    n = int((et_end - et_start) // step_s)
    total = 0.0
    lit_steps = 0
    runs = []
    cur_lit, run_start = None, et_start
    for k in range(n):
        et = et_start + k * step_s
        s, _ = sun.sun_vector(et)
        el, az = sun_in_grid_vec(frame, s)
        f = visible_sun_fraction(el, horizon_at(profile, az))
        total += f
        lit = f > lit_threshold
        lit_steps += lit
        if cur_lit is None:
            cur_lit = lit
        elif lit != cur_lit:
            runs.append((cur_lit, run_start, et))
            cur_lit, run_start = lit, et
    runs.append((cur_lit, run_start, et_start + n * step_s))
    dark = sorted(((b - a, a, b) for lit, a, b in runs if not lit), reverse=True)
    light = sorted(((b - a, a, b) for lit, a, b in runs if lit), reverse=True)
    return {
        "fraction": total / n,
        "lit_fraction": lit_steps / n,
        "longest_dark_h": dark[0][0] / 3600.0 if dark else 0.0,
        "longest_light_h": light[0][0] / 3600.0 if light else 0.0,
        "dark_periods": [(a, b) for _d, a, b in dark[:10]],
        "steps": n,
    }
