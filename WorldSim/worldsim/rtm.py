"""Gravity of terrain finer than GRAIL resolves: a residual terrain model (task T22b, standard library only).

GRAIL's GRGM1200L stops at spherical-harmonic degree 1199, a full wavelength of about 9 km. Hills,
ridges and crater walls smaller than that are missing from it. Following the residual terrain model
of Forsberg (1984), the missing part is the gravity of the rock between the real ground (NASA's LOLA
20 m and 80 m maps) and a smoothed copy of the ground that keeps only what the model resolves. Where
the ground stands above the smoothed copy there is extra rock; where it lies below, rock is missing.

Smoothing: a Gaussian whose response is one half at the wavelength 2 pi R / n of degree n, so
sigma = sqrt(2 ln 2) R / n (1.71 km for n = 1199). Density: 2550 kg/m^3, the GRAIL bulk density of
the highland crust (S-GRAIL-CRUST; lateral spread about +/-250).

Masses are vertical columns on a nested lattice in the LOLA south polar stereographic plane: 640 m
blocks everywhere, split into 320 m, 80 m and 20 m blocks and finally 5 m columns as they get close
to the point where gravity is wanted. A column closer than 12 times its width is an exact
rectangular prism (Nagy 1966 formulas); farther ones are vertical line masses (exact formulas for
their pull and potential). The Moon's curvature lowers distant columns by d^2 / 2R. 640 m and 320 m block
heights are means of the 80 m map; 80 m and 20 m ones come from the 20 m map.

Results are in the map plane: gx, gy (map x and y), g_up and the potential V. A point below the
smoothed surface also needs the harmonic correction +4 pi G rho (h_ref - h) on g_up, which
gravity.py applies (Forsberg 1984).
"""

import json
import math
import os
from array import array
from pathlib import Path

from .constants import G

RHO = 2550.0                    # kg/m^3, S-GRAIL-CRUST
RHO_RANGE = (2300.0, 2800.0)    # +/- the lateral spread of S-GRAIL-CRUST
R_PLANE = 1737.4e3              # LOLA reference sphere (m), for the curvature drop
SIZES = (20.0, 80.0, 320.0, 640.0)   # lattice levels 0..3
SPLIT = (None, 4, 4, 2)         # children per side when a block is split
# A block is split when the point is closer than this many metres to its centre.
NEAR = (40.0, 300.0, 1500.0, 5000.0)
SUB = 4                         # 5 m columns inside a 20 m cell next to the point
PRISM_NEAR = 12.0               # a column closer than this many widths is an exact prism
#   (line masses closer than that miss up to 0.5% of a flat slab's pull; at 12 widths 0.01%)


def sigma_for_degree(n, radius=1738.0e3):
    """Gaussian sigma (m) whose response is 1/2 at the wavelength of spherical-harmonic degree n."""
    return math.sqrt(2.0 * math.log(2.0)) * radius / n


def have_maps(data_dir):
    """True when the cached LOLA 80 m and 20 m windows (tools/fetch_maps.py) are both in data_dir."""
    return all((Path(data_dir) / f).is_file() and (Path(data_dir) / (f + ".json")).is_file()
               for f in ("m80.f32", "m20.f32"))


def read_f32_window(path, row0, nrows, col0, ncols):
    """Rows row0..row0+nrows-1, columns col0..col0+ncols-1 of a cached .f32 map, as array('f')."""
    with open(str(path) + ".json", encoding="utf-8") as fh:
        meta = json.load(fh)
    if row0 < 0 or col0 < 0 or row0 + nrows > meta["n_rows"] or col0 + ncols > meta["n_cols"]:
        raise ValueError("window outside the cached map")
    out = array("f")
    with open(path, "rb") as fh:
        for r in range(row0, row0 + nrows):
            fh.seek(4 * (r * meta["n_cols"] + col0))
            out.fromfile(fh, ncols)
    return out


def _meta(path):
    with open(str(path) + ".json", encoding="utf-8") as fh:
        return json.load(fh)


def _gaussian_rows(grid, n, sigma_cells):
    """Separable Gaussian smoothing of an n x n grid (list of floats, row-major), edges renormalised."""
    half = int(math.ceil(4.0 * sigma_cells))
    w = [math.exp(-0.5 * (k / sigma_cells) ** 2) for k in range(-half, half + 1)]
    tmp = [0.0] * (n * n)
    for i in range(n):
        row = grid[i * n:(i + 1) * n]
        for j in range(n):
            lo, hi = max(0, j - half), min(n - 1, j + half)
            s = ws = 0.0
            for jj in range(lo, hi + 1):
                wk = w[jj - j + half]
                s += wk * row[jj]
                ws += wk
            tmp[i * n + j] = s / ws
    out = [0.0] * (n * n)
    for j in range(n):
        col = tmp[j::n]
        for i in range(n):
            lo, hi = max(0, i - half), min(n - 1, i + half)
            s = ws = 0.0
            for ii in range(lo, hi + 1):
                wk = w[ii - i + half]
                s += wk * col[ii]
                ws += wk
            out[i * n + j] = s / ws
    return out


class Terrain:
    """Residual masses around a site, read from the cached LOLA maps in data/nasa.

    centre_xy: map point the mass domain is centred on; half: half-width of the mass domain (m);
    degrees: smoothing cutoffs to prepare (reference surfaces).
    """

    def __init__(self, data_dir, centre_xy, half=30720.0, degrees=(1199,), band_half=None):
        self.data_dir = Path(data_dir)
        self.cx, self.cy = centre_xy
        self.half = half
        self.band_half = band_half or half
        self.rho = RHO
        self.curvature = True
        self._cache = [dict(), dict(), dict(), dict()]
        # 80 m map: a window wide enough for the mass domain plus the smoothing margin
        p80 = self.data_dir / "m80.f32"
        m = _meta(p80)
        self.m80 = m
        margin = 4.0 * max(sigma_for_degree(n) for n in degrees) + 2 * SIZES[3]
        reach = max(half, self.band_half) + margin
        b = SIZES[3]
        self.j3_0 = int(math.floor((self.cx - reach) / b))
        self.i3_0 = int(math.floor((self.cy - reach) / b))
        self.n3 = int(math.ceil(2 * reach / b)) + 1
        k = int(b / m["cell_m"])                     # 80 m cells per 640 m block
        col0 = self._m80_col(self.j3_0 * b + m["cell_m"] / 2)
        row_top = self._m80_row((self.i3_0 + self.n3) * b - m["cell_m"] / 2)
        n80 = self.n3 * k
        raw = read_f32_window(p80, row_top, n80, col0, n80)
        self._raw80 = (raw, row_top, col0, n80)
        # 640 m block means (row-major, row 0 = southmost lattice row i3_0)
        means = [0.0] * (self.n3 * self.n3)
        for bi in range(self.n3):
            r_lo = (self.n3 - 1 - bi) * k              # raw rows run north to south
            for bj in range(self.n3):
                s = 0.0
                for r in range(r_lo, r_lo + k):
                    base = r * n80 + bj * k
                    s += sum(raw[base:base + k])
                means[bi * self.n3 + bj] = s / (k * k)
        self.means3 = means
        self.refs = {}
        for n in degrees:
            self.add_reference(n)
        self._m20data = None

    @classmethod
    def synthetic(cls, height_fn, ref_fn, half, centre_xy=(0.0, 0.0), curvature=False):
        """A terrain from functions instead of maps (for tests): height_fn(x, y, size) is the mean
        height of the block of that size centred at (x, y); ref_fn(x, y) the reference surface."""
        t = cls.__new__(cls)
        t.cx, t.cy = centre_xy
        t.half = t.band_half = half
        t.rho = RHO
        t.curvature = curvature
        t._cache = [dict(), dict(), dict(), dict()]
        t.height = lambda level, i, j: height_fn((j + 0.5) * SIZES[level], (i + 0.5) * SIZES[level], SIZES[level])
        t.ref_at = lambda n, x, y: ref_fn(x, y)
        return t

    # --- map lookups -----------------------------------------------------------
    def _m80_col(self, x):
        c = (x - self.m80["x0_m"]) / self.m80["cell_m"]
        if abs(c - round(c)) > 1e-6:
            raise ValueError("lattice not aligned with the 80 m map")
        return int(round(c))

    def _m80_row(self, y):
        r = (self.m80["y0_m"] - y) / self.m80["cell_m"]
        if abs(r - round(r)) > 1e-6:
            raise ValueError("lattice not aligned with the 80 m map")
        return int(round(r))

    def _m20(self):
        if self._m20data is None:
            p = self.data_dir / "m20.f32"
            m = _meta(p)
            vals = array("f")
            with open(p, "rb") as fh:
                vals.fromfile(fh, m["n_rows"] * m["n_cols"])
            self._m20data = (vals, m)
        return self._m20data

    def add_reference(self, n):
        """Smoothed ground keeping what degree n resolves, on the 640 m lattice."""
        self.refs[n] = _gaussian_rows(self.means3, self.n3, sigma_for_degree(n) / SIZES[3])

    def ref_at(self, n, x, y):
        """Bilinear value of reference surface n at map (x, y)."""
        g = self.refs[n]
        b = SIZES[3]
        fj = (x - (self.j3_0 + 0.5) * b) / b
        fi = (y - (self.i3_0 + 0.5) * b) / b
        j0, i0 = int(math.floor(fj)), int(math.floor(fi))
        if not (0 <= i0 < self.n3 - 1 and 0 <= j0 < self.n3 - 1):
            raise ValueError("point outside the smoothed surface")
        dj, di = fj - j0, fi - i0
        k = i0 * self.n3 + j0
        return (g[k] * (1 - di) * (1 - dj) + g[k + 1] * (1 - di) * dj
                + g[k + self.n3] * di * (1 - dj) + g[k + self.n3 + 1] * di * dj)

    def height(self, level, i, j):
        """Mean LOLA height of lattice block (level, i, j): i counts north, j east."""
        if level == 3:
            return self.means3[(i - self.i3_0) * self.n3 + (j - self.j3_0)]
        c = self._cache[level]
        key = (i, j)
        h = c.get(key)
        if h is not None:
            return h
        size = SIZES[level]
        if level == 2:
            raw, row_top, col0, n80 = self._raw80
            k = int(size / self.m80["cell_m"])
            r0 = self._m80_row((i + 1) * size - self.m80["cell_m"] / 2) - row_top
            c0 = self._m80_col(j * size + self.m80["cell_m"] / 2) - col0
            h = sum(sum(raw[(r0 + r) * n80 + c0:(r0 + r) * n80 + c0 + k]) for r in range(k)) / (k * k)
        else:
            vals, m = self._m20()
            cell = m["cell_m"]
            k = int(size / cell)
            col = (j * size + cell / 2 - m["x0_m"]) / cell
            row = (m["y0_m"] - ((i + 1) * size - cell / 2)) / cell
            if abs(col - round(col)) > 1e-6 or abs(row - round(row)) > 1e-6:
                raise ValueError("lattice not aligned with the 20 m map")
            r0, c0 = int(round(row)), int(round(col))
            if not (0 <= r0 and r0 + k <= m["n_rows"] and 0 <= c0 and c0 + k <= m["n_cols"]):
                raise ValueError("20 m map does not reach this block; keep points within it")
            nc = m["n_cols"]
            h = sum(sum(vals[(r0 + r) * nc + c0:(r0 + r) * nc + c0 + k]) for r in range(k)) / (k * k)
        c[key] = h
        return h

    # --- gravity -------------------------------------------------------------------
    def effect(self, x, y, z, n=1199, top="lola", half=None, finest=-1, potential=True):
        """Pull (gx, gy, g_up in m/s^2) and potential (m^2/s^2) at map (x, y), height z, of the masses
        between surface `top` ("lola", or another reference degree) and reference surface n.

        finest: smallest lattice level used near the point (-1: 5 m columns, 0: 20 m, 1: 80 m, ...)."""
        half = half or self.half
        b3 = SIZES[3]
        j_lo = int(math.floor((self.cx - half) / b3))
        i_lo = int(math.floor((self.cy - half) / b3))
        nb = int(round(2 * half / b3))
        acc = [0.0, 0.0, 0.0, 0.0]
        two_r = 2.0 * R_PLANE if self.curvature else float("inf")
        gr = G * self.rho
        ref_at = self.ref_at
        height = self.height
        top_ref = None if top == "lola" else top
        prism_near2 = PRISM_NEAR * PRISM_NEAR

        def column(xc, yc, area, h):
            hr = ref_at(n, xc, yc)
            if top_ref is not None:
                h = ref_at(top_ref, xc, yc)
            if h == hr:
                return
            dx, dy = xc - x, yc - y
            s2 = dx * dx + dy * dy
            drop = s2 / two_r
            if h > hr:
                lam, z1, z2 = gr * area, hr - drop - z, h - drop - z
            else:
                lam, z1, z2 = -gr * area, h - drop - z, hr - drop - z
            if s2 < prism_near2 * area:
                a = 0.5 * math.sqrt(area)
                px, py, pz, pv = prism(dx - a, dx + a, dy - a, dy + a, z1, z2)
                k = lam / area
                acc[0] += k * px
                acc[1] += k * py
                acc[2] += k * pz
                acc[3] += k * pv
                return
            r1 = math.sqrt(s2 + z1 * z1)
            r2 = math.sqrt(s2 + z2 * z2)
            acc[2] += lam * (1.0 / r1 - 1.0 / r2)
            if s2 > 0.0:
                f = lam * (z2 / r2 - z1 / r1) / s2
                acc[0] += f * dx
                acc[1] += f * dy
                if potential:
                    s = math.sqrt(s2)
                    acc[3] += lam * (math.asinh(z2 / s) - math.asinh(z1 / s))

        def block(level, i, j):
            size = SIZES[level]
            xc, yc = (j + 0.5) * size, (i + 0.5) * size
            dx, dy = xc - x, yc - y
            if level > finest and dx * dx + dy * dy < NEAR[level] ** 2:
                if level == 0:
                    a = size / SUB
                    h = height(0, i, j)
                    for si in range(SUB):
                        for sj in range(SUB):
                            column(j * size + (sj + 0.5) * a, i * size + (si + 0.5) * a, a * a, h)
                    return
                k = SPLIT[level]
                for ci in range(k):
                    for cj in range(k):
                        block(level - 1, i * k + ci, j * k + cj)
                return
            column(xc, yc, size * size, height(level, i, j) if top_ref is None else 0.0)

        for bi in range(i_lo, i_lo + nb):
            for bj in range(j_lo, j_lo + nb):
                block(3, bi, bj)
        return {"gx": acc[0], "gy": acc[1], "g_up": acc[2], "V": acc[3]}

    def harmonic_correction(self, x, y, z, n=1199):
        """+4 pi G rho (h_ref - z) on g_up for a point below the reference surface, else 0."""
        hr = self.ref_at(n, x, y)
        return 4.0 * math.pi * G * self.rho * (hr - z) if z < hr else 0.0


def _ln_plus_r(a, b, c):
    """ln(a + r) with r = |(a, b, c)|, without the cancellation of a + r when a < 0."""
    r = math.sqrt(a * a + b * b + c * c)
    if a >= 0.0:
        return math.log(a + r)
    q = b * b + c * c
    return math.log(q / (r - a)) if q > 0.0 else 0.0


def _kz(x, y, z):
    r = math.sqrt(x * x + y * y + z * z)
    t = 0.0
    if x != 0.0:
        t += x * _ln_plus_r(y, x, z)
    if y != 0.0:
        t += y * _ln_plus_r(x, y, z)
    if z != 0.0 and r > 0.0:
        t -= z * math.atan(x * y / (z * r))
    return -t


def _kv(x, y, z):
    r = math.sqrt(x * x + y * y + z * z)
    t = 0.0
    if x * y != 0.0:
        t += x * y * _ln_plus_r(z, x, y)
    if y * z != 0.0:
        t += y * z * _ln_plus_r(x, y, z)
    if z * x != 0.0:
        t += z * x * _ln_plus_r(y, z, x)
    if r > 0.0:
        if x != 0.0:
            t -= 0.5 * x * x * math.atan(y * z / (x * r))
        if y != 0.0:
            t -= 0.5 * y * y * math.atan(z * x / (y * r))
        if z != 0.0:
            t -= 0.5 * z * z * math.atan(x * y / (z * r))
    return t


def prism(x1, x2, y1, y2, z1, z2):
    """Integrals of x/r^3, y/r^3, z/r^3 and 1/r over the box x1..x2, y1..y2, z1..z2 (coordinates
    relative to the point; Nagy 1966, Nagy et al. 2000). Times G rho they are the pull towards
    +x, +y, +z and the potential of a uniform box; valid outside, on and inside it."""
    gx = gy = gz = v = 0.0
    for xx, sx in ((x2, 1.0), (x1, -1.0)):
        for yy, sy in ((y2, 1.0), (y1, -1.0)):
            for zz, sz in ((z2, 1.0), (z1, -1.0)):
                s = sx * sy * sz
                gz += s * _kz(xx, yy, zz)
                gx += s * _kz(yy, zz, xx)
                gy += s * _kz(zz, xx, yy)
                v += s * _kv(xx, yy, zz)
    return gx, gy, gz, v


def east_north(x, y, gx, gy):
    """Map-plane vector (gx, gy) at map point (x, y) as (east, north) components (south polar map)."""
    rho = math.hypot(x, y)
    nx, ny = x / rho, y / rho            # north points away from the south pole
    return gx * ny - gy * nx, gx * nx + gy * ny
