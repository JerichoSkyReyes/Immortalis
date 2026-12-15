"""Local gravity at Connecting Ridge (CR1) from NASA's GRAIL gravity models (task T22, standard library only).

What a designer gets: how strong gravity is at the site, which way "down" really points (the plumb
line is not exactly toward the Moon's centre), how far the true level surface departs from the
1737.4 km sphere that LOLA heights are measured from, how all of that changes across the base
footprint and the 20 x 20 km around it, and the small tides that Earth and the Sun add on top.

Sources (DATA_SOURCES.md):
  S-GOOSSENS-2021  GRGM1200L, NASA GSFC PGDA product 80: patched local GRAIL solutions expressed as
                   spherical harmonics to degree and order 1199 (about 4.5 km half-wavelength).
                   Main model. tools/fetch_maps.py caches it in data/nasa/grav (36 MB, SHA-256 checked).
                   Its free-air anomaly grid (the local solution itself) is used by --evidence as an
                   outside check of the sums done here.
  S-GOOSSENS-2020  GRGM1200B and its topography-constrained twin GRGM1200B RM1 (lambda = 1), both with
                   formal errors, PGDA product 75. Used only by --evidence for the model spread and the
                   formal errors; those results are kept in evidence/gravity_cr1.json.

Frames. The gravity models use the Moon's principal-axis (PA) frame; LOLA maps and the CR1
coordinates use the mean-Earth (ME) frame. Points are rotated ME -> PA with the DE421 angles of
NAIF's moon_080317.tf (the rotation ephem.py uses) and gravity vectors are rotated back, so north,
east and azimuths here are map (ME) directions. The two frames are about 0.6 km apart at the pole.

"Gravity" below is the Moon's attraction plus the tiny centrifugal term of its rotation. Earth and
Sun tides change with time and are listed separately.

    python -m worldsim.gravity                   CR1 results from the cached model (or the stored evidence)
    python -m worldsim.gravity --fetch           cache GRGM1200L in data/nasa/grav first
    python -m worldsim.gravity --evidence --fetch  rebuild evidence/gravity_cr1.json (about 0.2 GB download)
"""

import argparse
import datetime
import hashlib
import json
import math
import os
import struct
import sys
import time
import urllib.request
from array import array
from pathlib import Path

from .constants import GM_EARTH_M3_S2, GM_MOON_M3_S2, MOON_SIDEREAL_PERIOD_DAYS
from .ephem import _mm, _mv, _rot

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "nasa"
GRAV_DIR = "grav"
EVIDENCE = ROOT / "evidence" / "gravity_cr1.json"

PGDA = "https://pgda.gsfc.nasa.gov/data/"
MODELS = {
    "GRGM1200L": {"url": PGDA + "GRAIL_Local/sha.GRGM1200L", "size": 36270102,
                  "sha256": "9619b98d0536badf7ba8ad0281655de6425c9e3f2ab360b5fa8c30252ba3dea7",
                  "source": "S-GOOSSENS-2021", "note": "patched local solutions, degree 1199; main model"},
    "GRGM1200B": {"url": PGDA + "MoonRM1/sha.grgm1200b_sigma", "size": 83006841,
                  "sha256": "f08a988b43f3eaa5a2089045a9b7e41e02f16542c7912b87ea34366fafa39bc5",
                  "source": "S-GOOSSENS-2020", "note": "global solution, Kaula constraint, degree 1200"},
    "GRGM1200B_RM1": {"url": PGDA + "MoonRM1/sha.grgm1200b_rm1_1e0_sigma", "size": 83006841,
                      "sha256": "d42536cc716f5da8e067aa79a253c310e9d53d1d3b3ae7b43fa4517654d20d35",
                      "source": "S-GOOSSENS-2020", "note": "global solution, topography (RM1, lambda 1) constraint"},
}
MAIN = "GRGM1200L"
ANOMALY_GRID = {"name": "grgm1200l_anom.grd", "url": PGDA + "GRAIL_Local/grgm1200l_anom.grd", "size": 11559020,
                "sha256": "5d0f41fb2249fbb301d00ea80f92215932926821f96bced699e5e0b7a67fd3e8",
                "source": "S-GOOSSENS-2021"}

CR1 = (-89.4394, 222.8065)          # latitude, east longitude (deg, ME frame), S-MARCOFIGUERA-2014
R_LOLA_M = 1737.4e3                 # LOLA heights are above this sphere
ME_TO_PA_ARCSEC = (67.92, 78.56, 0.30)   # moon_080317.tf TKFRAME_31007_ANGLES (MOON_ME_DE421 rel. MOON_PA_DE421)
ME_TO_PA_AXES = (3, 2, 1)
OMEGA = 2.0 * math.pi / (MOON_SIDEREAL_PERIOD_DAYS * 86400.0)   # rad/s
GM_SUN_M3_S2 = 1.32712440041279419e20      # S-JPL-ASTRO-PAR (as orbit.py)
ARCSEC = math.pi / 648000.0
MGAL = 1e-5                          # m/s^2

BASE_GRID = (2000.0, 500.0)          # half-width and spacing (m): the base footprint
AREA_GRID = (10000.0, 2000.0)        # the 20 x 20 km around it
CONVERGENCE_DEGREES = (100, 300, 600, 900)
TIDE_YEARS = (2026, 2046)
TIDE_STEP_H = 6.0


# --- model files ---------------------------------------------------------------

def model_path(name, data_dir=DATA):
    url = MODELS[name]["url"] if name in MODELS else ANOMALY_GRID["url"]
    return Path(data_dir) / GRAV_DIR / url.rsplit("/", 1)[1]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def have(name, data_dir=DATA):
    info = MODELS.get(name, ANOMALY_GRID)
    path = model_path(name, data_dir)
    return path.is_file() and path.stat().st_size == info["size"]


def fetch(name, data_dir=DATA):
    """Download one NASA file into data/nasa/grav and check its size and SHA-256."""
    info = MODELS.get(name, ANOMALY_GRID)
    path = model_path(name, data_dir)
    if have(name, data_dir) and sha256(path) == info["sha256"]:
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.name + ".part")
    total = 0
    with urllib.request.urlopen(info["url"], timeout=300) as response, open(part, "wb") as dst:
        for block in iter(lambda: response.read(1 << 20), b""):
            total += len(block)
            if total > info["size"]:
                raise IOError(f"{path.name}: longer than the expected {info['size']} bytes")
            dst.write(block)
    got = sha256(part)
    if total != info["size"] or got != info["sha256"]:
        part.unlink()
        raise IOError(f"{path.name}: SHA-256 {got} does not match the expected {info['sha256']}")
    os.replace(part, path)
    return path


class Model:
    """Spherical-harmonic gravity model in the SHADR-style text form NASA GSFC uses.

    First line: GM (m^3/s^2), reference radius (m), maximum degree, maximum order. Then one line
    per (n, m): n, m, C, S and, in the files with formal errors, sigma C, sigma S. Fully
    normalised (4 pi) coefficients; degree 1 is zero (centre-of-mass origin).
    """

    def __init__(self, path, nmax=None, name=None, expect_sha256=None):
        path = Path(path)
        if expect_sha256 is not None and sha256(path) != expect_sha256:
            raise ValueError(f"{path.name} is not the expected NASA file (SHA-256 differs)")
        self.name = name or path.name
        with open(path, encoding="ascii") as fh:
            head = fh.readline().replace(",", " ").split()
            self.gm, self.r0 = float(head[0]), float(head[1])
            file_nmax = int(head[2])
            self.nmax = file_nmax if nmax is None else min(nmax, file_nmax)
            size = (self.nmax + 1) * (self.nmax + 2) // 2
            self.c, self.s = array("d", bytes(8 * size)), array("d", bytes(8 * size))
            self.sc = self.ss = None
            for line in fh:
                p = line.split()
                if not p:
                    continue
                n = int(p[0])
                if n > self.nmax:
                    break
                m = int(p[1])
                k = n * (n + 1) // 2 + m
                if len(p) >= 6 and self.sc is None:
                    self.sc, self.ss = array("d", bytes(8 * size)), array("d", bytes(8 * size))
                self.c[k], self.s[k] = float(p[2]), float(p[3])
                if self.sc is not None and len(p) >= 6:
                    self.sc[k], self.ss[k] = float(p[4]), float(p[5])
        self.c[0] = self.s[0] = 0.0      # the central term GM/r is added separately
        self._rec = {}

    def coefficient(self, n, m):
        k = n * (n + 1) // 2 + m
        return self.c[k], self.s[k]

    def recursion(self, m):
        """Recursion factors for order m, indexed by n - m (n = m .. nmax)."""
        rec = self._rec.get(m)
        if rec is None:
            a, b, f = array("d", [0.0]), array("d", [0.0]), array("d", [0.0])
            for n in range(m + 1, self.nmax + 1):
                nm, np_ = n - m, n + m
                a.append(math.sqrt((2 * n - 1) * (2 * n + 1) / (nm * np_)))
                b.append(0.0 if nm == 1 else math.sqrt((2 * n + 1) * (np_ - 1) * (nm - 1) / (nm * np_ * (2 * n - 3))))
                f.append(math.sqrt((n * n - m * m) * (2 * n + 1) / (2 * n - 1)))
            rec = self._rec[m] = (a, b, f)
        return rec


def synthesize(model, r, colat, lon, nmax=None, variance=False, all_orders=False, weights=None):
    """Potential and gravity of the model at spherical (r, colat, lon), all in the model's frame.

    Returns V (m^2/s^2), gr = dV/dr, gt = (1/r) dV/dcolat, gl = 1/(r sin colat) dV/dlon (m/s^2;
    gravity is grad V, so gr is about -1.6) and fa, the free-air anomaly with the (n - 1) factor
    the GRAIL team uses (m/s^2). With variance=True and a model with formal errors, also the
    diagonal (uncorrelated) formal variances of V, gr, gt and gl.

    Legendre functions are carried as P_nm / sin(colat)^m with the standard column recursion, so
    nothing underflows near the pole. Past order m = nmax sin(colat) every term decays faster than
    exponentially; the order loop stops there once a whole order adds less than 1e-17 of the
    central term (all_orders=True turns that off, for tests). weights, indexed by degree, scale each
    degree (a spectral filter); the central term is never scaled.
    """
    nmax = model.nmax if nmax is None else min(nmax, model.nmax)
    t, u = math.cos(colat), math.sin(colat)
    if u < 1e-9:
        raise ValueError("point on the polar axis; move it off the axis")
    q = model.r0 / r
    qn = [1.0] * (nmax + 1)
    for n in range(1, nmax + 1):
        qn[n] = qn[n - 1] * q
    if weights is not None:
        qn = [a * weights[n] for n, a in enumerate(qn)]
    C, S = model.c, model.s
    var = variance and model.sc is not None
    SC, SS = model.sc, model.ss
    sv = sr = st = sl = sf = 0.0
    vv = vr = vt = vl = 0.0
    xmm, um, quiet = 1.0, 1.0, 0
    turn = nmax * u + 10.0
    for m in range(0, nmax + 1):
        if m == 1:
            xmm = math.sqrt(3.0)
        elif m > 1:
            xmm *= math.sqrt((2 * m + 1) / (2 * m))
        if m:
            um *= u
        if um == 0.0:
            break
        a_r, b_r, f_r = model.recursion(m)
        a = b = ar = br = ad = bd = af = bf = 0.0
        ec = es = erc = ers = edc = eds = 0.0
        x, x1 = xmm, 0.0
        k = m * (m + 1) // 2 + m
        for n in range(m, nmax + 1):
            j = n - m
            if j:
                x, x1 = a_r[j] * t * x - b_r[j] * x1, x
                k += n
            if n < 2:
                continue
            cq = C[k] * qn[n]
            sq = S[k] * qn[n]
            d = n * t * x - f_r[j] * x1
            cx, sx = cq * x, sq * x
            a += cx
            b += sx
            ar += (n + 1) * cx
            br += (n + 1) * sx
            af += (n - 1) * cx
            bf += (n - 1) * sx
            ad += cq * d
            bd += sq * d
            if var:
                w = qn[n] * qn[n]
                c2, s2 = SC[k] * SC[k] * w, SS[k] * SS[k] * w
                ec += c2 * x * x
                es += s2 * x * x
                erc += (n + 1) ** 2 * c2 * x * x
                ers += (n + 1) ** 2 * s2 * x * x
                edc += c2 * d * d
                eds += s2 * d * d
        cm, sm = math.cos(m * lon), math.sin(m * lon)
        um1 = um / u
        dv = um * (a * cm + b * sm)
        dr = um * (ar * cm + br * sm)
        dt = um1 * (ad * cm + bd * sm)
        dl = um * m * (b * cm - a * sm)
        sv += dv
        sr += dr
        st += dt
        sl += dl
        sf += um * (af * cm + bf * sm)
        if var:
            vv += um * um * (cm * cm * ec + sm * sm * es)
            vr += um * um * (cm * cm * erc + sm * sm * ers)
            vt += um1 * um1 * (cm * cm * edc + sm * sm * eds)
            vl += um * um * m * m * (sm * sm * ec + cm * cm * es)
        if not all_orders and m > turn:
            quiet = quiet + 1 if max(abs(dv), abs(dr), abs(dt), abs(dl) / u) < 1e-17 else 0
            if quiet >= 3:
                break
    k0 = model.gm / r
    out = {"V": k0 * (1.0 + sv), "gr": -k0 / r * (1.0 + sr), "gt": k0 / r * st, "gl": k0 / r * sl / u,
           "fa": k0 / r * sf}
    if var:
        out.update(var_V=k0 * k0 * vv, var_gr=(k0 / r) ** 2 * vr, var_gt=(k0 / r) ** 2 * vt,
                   var_gl=(k0 / r) ** 2 * vl / (u * u))
    return out


# --- geometry -----------------------------------------------------------------

def me_to_pa(angles_arcsec=ME_TO_PA_ARCSEC, axes=ME_TO_PA_AXES):
    """Matrix taking ME vectors to PA vectors (SPICE TK-frame convention, as in ephem.py)."""
    a = [x * ARCSEC for x in angles_arcsec]
    return _mm(_mm(_rot(a[0], axes[0]), _rot(a[1], axes[1])), _rot(a[2], axes[2]))


def _transpose(m):
    return tuple(tuple(m[j][i] for j in range(3)) for i in range(3))


def _cart(r, lat_deg, lon_deg):
    la, lo = math.radians(lat_deg), math.radians(lon_deg)
    return (r * math.cos(la) * math.cos(lo), r * math.cos(la) * math.sin(lo), r * math.sin(la))


def _sph(v):
    x, y, z = v
    r = math.sqrt(x * x + y * y + z * z)
    return r, math.acos(z / r), math.atan2(y, x)


def enu(lat_deg, lon_deg):
    """East, north, up unit vectors at a planetocentric latitude / east longitude."""
    la, lo = math.radians(lat_deg), math.radians(lon_deg)
    e = (-math.sin(lo), math.cos(lo), 0.0)
    n = (-math.sin(la) * math.cos(lo), -math.sin(la) * math.sin(lo), math.cos(la))
    u = (math.cos(la) * math.cos(lo), math.cos(la) * math.sin(lo), math.sin(la))
    return e, n, u


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def latlon_of_xy(x, y, radius=R_LOLA_M):
    """Inverse of site.xy_south_polar (south polar stereographic, LOLA convention)."""
    rho = math.hypot(x, y)
    colat = 2.0 * math.atan(rho / (2.0 * radius))
    return -(90.0 - math.degrees(colat)), math.degrees(math.atan2(x, y)) % 360.0


def surface_distance_m(lat1, lon1, lat2, lon2, radius=R_LOLA_M):
    p1, p2 = _cart(1.0, lat1, lon1), _cart(1.0, lat2, lon2)
    return radius * math.atan2(math.sqrt(sum((a * b2 - b * a2) ** 2 for a, b, a2, b2 in
                                             ((p1[1], p1[2], p2[1], p2[2]), (p1[2], p1[0], p2[2], p2[0]),
                                              (p1[0], p1[1], p2[0], p2[1])))), _dot(p1, p2))


def gravity_at(model, lat, lon, height_m, nmax=None, variance=False, frame=True, weights=None):
    """Gravity at a point given in the ME frame (LOLA latitude, longitude, height above 1737.4 km).

    Returns g (magnitude, m/s^2), up/east/north components (ME directions), the plumb-line
    deflection from the radial direction and the azimuth (deg from north, east positive) of the
    horizontal pull, the potential W (gravitational plus centrifugal, m^2/s^2), the free-air
    anomaly and the gravity disturbance |g| - GM/r^2 (both m/s^2).
    """
    r = R_LOLA_M + height_m
    p_me = _cart(r, lat, lon)
    rot = me_to_pa() if frame else ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
    p_pa = _mv(rot, p_me)
    rr, colat, lam = _sph(p_pa)
    f = synthesize(model, rr, colat, lam, nmax=nmax, variance=variance, weights=weights)
    st, ct, sl, cl = math.sin(colat), math.cos(colat), math.sin(lam), math.cos(lam)
    rhat = (st * cl, st * sl, ct)
    that = (ct * cl, ct * sl, -st)
    lhat = (-sl, cl, 0.0)
    g_pa = tuple(f["gr"] * rhat[i] + f["gt"] * that[i] + f["gl"] * lhat[i] for i in range(3))
    g_pa = (g_pa[0] + OMEGA ** 2 * p_pa[0], g_pa[1] + OMEGA ** 2 * p_pa[1], g_pa[2])   # spin about PA z
    g_me = _mv(_transpose(rot), g_pa)
    e, n, u = enu(lat, lon)
    ge, gn, gu = _dot(g_me, e), _dot(g_me, n), _dot(g_me, u)
    g = math.sqrt(ge * ge + gn * gn + gu * gu)
    out = {"g": g, "g_up": gu, "g_east": ge, "g_north": gn,
           "deflection_arcsec": math.atan2(math.hypot(ge, gn), -gu) / ARCSEC,
           "pull_azimuth_deg": math.degrees(math.atan2(ge, gn)) % 360.0,
           "W": f["V"] + 0.5 * OMEGA ** 2 * (p_pa[0] ** 2 + p_pa[1] ** 2),
           "free_air_anomaly": f["fa"], "disturbance": g - model.gm / r ** 2,
           "centrifugal": OMEGA ** 2 * math.hypot(p_pa[0], p_pa[1]), "r_m": r}
    if variance and "var_gr" in f:
        out["sigma_g"] = math.sqrt(f["var_gr"])
        out["sigma_deflection_arcsec"] = math.sqrt(f["var_gt"] + f["var_gl"]) / abs(gu) / ARCSEC
        out["sigma_W"] = math.sqrt(f["var_V"])
    return out


def degree2_offdiagonal(model, rot=None):
    """max |C21|, |S21|, |S22| of the model as given, and as they would read in the ME frame.

    Uses the degree-2 tensor: Q = [[-a + b, s22, c21], [s22, -a - b, s21], [c21, s21, 2a]] with
    a = C20 sqrt5 / 2, b = C22 sqrt15 / 2 and the off-diagonal terms scaled by sqrt15 / 2. A
    principal-axis model has small C21, S21 and S22; the same field in a frame tilted by 100
    arcseconds shows C21 and S21 of order C20 times the tilt.
    """
    c20, _ = model.coefficient(2, 0)
    c21, s21 = model.coefficient(2, 1)
    c22, s22 = model.coefficient(2, 2)
    a, b, k = c20 * math.sqrt(5.0) / 2.0, c22 * math.sqrt(15.0) / 2.0, math.sqrt(15.0) / 2.0
    q = ((-a + b, k * s22, k * c21), (k * s22, -a - b, k * s21), (k * c21, k * s21, 2.0 * a))
    m = rot or me_to_pa()
    qme = _mm(_mm(_transpose(m), q), m)          # f_ME(n) = f_PA(M n)
    as_given = max(abs(c21), abs(s21), abs(s22))
    in_me = max(abs(qme[0][2]), abs(qme[1][2]), abs(qme[0][1])) / k
    return as_given, in_me


def level_height(model, lat, lon, w0, h_start, tol=1e-9, iterations=8):
    """Height (above 1737.4 km) where the potential equals w0 on the radial line at (lat, lon)."""
    h = h_start
    for _ in range(iterations):
        p = gravity_at(model, lat, lon, h)
        step = (p["W"] - w0) / (-p["g_up"])
        h += step
        if abs(step) * abs(p["g_up"]) < tol:
            return h, abs(step) * abs(p["g_up"])
    raise ArithmeticError("level-surface search did not converge")


# --- terrain ------------------------------------------------------------------

def terrain(data_dir=DATA):
    """The cached 20 m LOLA window around CR1 (tools/fetch_maps.py), or None."""
    path = Path(data_dir) / "m20.f32"
    if not (path.is_file() and Path(str(path) + ".json").is_file()):
        return None
    from .geotiff import load_window
    return load_window(str(path))


def grid_points(half_m, step_m, centre=CR1):
    from .site import xy_south_polar
    x0, y0 = xy_south_polar(*centre, R_LOLA_M)
    k = int(round(half_m / step_m))
    pts = []
    for iy in range(k, -k - 1, -1):
        for ix in range(-k, k + 1):
            x, y = x0 + ix * step_m, y0 + iy * step_m
            lat, lon = latlon_of_xy(x, y)
            pts.append({"dx_km": ix * step_m / 1000.0, "dy_km": iy * step_m / 1000.0,
                        "lat": lat, "lon_e": lon, "x_m": x, "y_m": y})
    return pts


def local_map(model, grid, half_m, step_m, w0, h0, raw=None):
    """Gravity on the ground and the CR1 level surface on a square map-grid around CR1.

    raw, if a list, receives the unrounded pieces the fine-terrain step needs."""
    rows = []
    worst = 0.0
    for p in grid_points(half_m, step_m):
        h = grid.height_at_xy(p["x_m"], p["y_m"])
        if h is None:
            continue
        gp = gravity_at(model, p["lat"], p["lon_e"], h)
        hl, res = level_height(model, p["lat"], p["lon_e"], w0, h0)
        worst = max(worst, res)
        if raw is not None:
            raw.append({"x": p["x_m"], "y": p["y_m"], "lat": p["lat"], "lon_e": p["lon_e"], "h": h, "hl": hl,
                        "ge": gp["g_east"], "gn": gp["g_north"], "gu": gp["g_up"]})
        rows.append({"dx_km": p["dx_km"], "dy_km": p["dy_km"], "lat": round(p["lat"], 6),
                     "lon_e": round(p["lon_e"], 6), "ground_m": round(h, 2), "g_m_s2": round(gp["g"], 8),
                     "deflection_arcsec": round(gp["deflection_arcsec"], 2),
                     "pull_azimuth_deg": round(gp["pull_azimuth_deg"], 1),
                     "level_rise_m": round(hl - h0, 4), "above_cr1_level_m": round(h - hl, 3)})
    return rows, worst


def _summary(rows, centre_g):
    gs = [r["g_m_s2"] for r in rows]
    return {"points": len(rows), "g_min": min(gs), "g_max": max(gs),
            "g_range_mgal": (max(gs) - min(gs)) / MGAL,
            "g_vs_cr1_mgal": [(min(gs) - centre_g) / MGAL, (max(gs) - centre_g) / MGAL],
            "deflection_max_arcsec": max(r["deflection_arcsec"] for r in rows),
            "deflection_min_arcsec": min(r["deflection_arcsec"] for r in rows),
            "level_rise_m": [min(r["level_rise_m"] for r in rows), max(r["level_rise_m"] for r in rows)],
            "ground_m": [min(r["ground_m"] for r in rows), max(r["ground_m"] for r in rows)]}


# --- tides --------------------------------------------------------------------

def tide_accel(site_m, body_m, gm):
    """First-order tidal acceleration at site_m (Moon-centred) from a body at body_m (same frame)."""
    d = math.sqrt(_dot(body_m, body_m))
    e = tuple(c / d for c in body_m)
    k = gm / d ** 3
    s = _dot(site_m, e)
    return tuple(k * (3.0 * s * e[i] - site_m[i]) for i in range(3))


def tides(height_m, g_ref, data_dir=DATA, years=TIDE_YEARS, step_h=TIDE_STEP_H):
    """Earth and Sun tides at CR1 from DE421 (2026-2045, 6-hour steps), or None without the kernels."""
    sys.path.insert(0, str(ROOT / "tools"))
    try:
        import fetch_maps
        paths = fetch_maps.kernel_paths(str(data_dir))
        if not fetch_maps.have_kernels(str(data_dir)):
            return None
    finally:
        sys.path.pop(0)
    from .ephem import SunInMoonFrame, utc_to_et
    eph = SunInMoonFrame(*paths)
    site = _cart(R_LOLA_M + height_m, *CR1)
    e, n, u = enu(*CR1)
    et0 = utc_to_et(datetime.datetime(years[0], 1, 1))
    et1 = utc_to_et(datetime.datetime(years[1], 1, 1))
    out = {"earth": {"up": [], "tilt": [], "dist": [], "elev": []}, "sun": {"up": [], "tilt": []}}
    et = et0
    while et < et1:
        rot = eph.j2000_to_me(et)
        moon = eph.spk.position(301, 3, et)
        earth = eph.spk.position(399, 3, et)
        to_earth = _mv(rot, [1000.0 * (a - b) for a, b in zip(earth, moon)])
        to_sun = _mv(rot, [1000.0 * c for c in eph.sun_j2000(et)])
        for key, vec, gm in (("earth", to_earth, GM_EARTH_M3_S2), ("sun", to_sun, GM_SUN_M3_S2)):
            a = tide_accel(site, vec, gm)
            out[key]["up"].append(_dot(a, u))
            out[key]["tilt"].append(math.hypot(_dot(a, e), _dot(a, n)) / g_ref / ARCSEC)
        dist = math.sqrt(_dot(to_earth, to_earth))
        out["earth"]["dist"].append(dist)
        out["earth"]["elev"].append(math.degrees(math.asin(_dot(to_earth, u) / dist)))
        et += step_h * 3600.0
    res = {"years": list(years), "step_hours": step_h, "samples": len(out["earth"]["up"])}
    for key in ("earth", "sun"):
        up, tilt = out[key]["up"], out[key]["tilt"]
        res[key] = {"up_min_m_s2": min(up), "up_max_m_s2": max(up), "up_mean_m_s2": sum(up) / len(up),
                    "tilt_min_arcsec": min(tilt), "tilt_max_arcsec": max(tilt),
                    "tilt_mean_arcsec": sum(tilt) / len(tilt)}
    res["earth"]["distance_km"] = [min(out["earth"]["dist"]) / 1000.0, max(out["earth"]["dist"]) / 1000.0]
    res["earth"]["elevation_deg"] = [min(out["earth"]["elev"]), max(out["earth"]["elev"])]
    return res


# --- the CR1 run --------------------------------------------------------------

def _round(v, nd):
    return None if v is None else round(v, nd)


def point_summary(p):
    return {"g_m_s2": round(p["g"], 9), "deflection_arcsec": round(p["deflection_arcsec"], 3),
            "pull_azimuth_deg": round(p["pull_azimuth_deg"], 2),
            "pull_north_arcsec": round(math.atan2(p["g_north"], -p["g_up"]) / ARCSEC, 3),
            "pull_east_arcsec": round(math.atan2(p["g_east"], -p["g_up"]) / ARCSEC, 3),
            "disturbance_mgal": round(p["disturbance"] / MGAL, 3),
            "free_air_anomaly_mgal": round(p["free_air_anomaly"] / MGAL, 3)}


def run_model(model, data_dir=DATA, grids=True, progress=None, fine_terrain=False):
    """Everything this task computes from one gravity model (fine_terrain adds task T22b)."""
    grid = terrain(data_dir)
    if grid is None:
        raise FileNotFoundError("the 20 m LOLA window m20.f32 is not in data/nasa; run tools/fetch_maps.py")
    from .site import xy_south_polar
    h0 = grid.height_at_xy(*xy_south_polar(*CR1, R_LOLA_M))
    p = gravity_at(model, *CR1, h0)
    up, dn = gravity_at(model, *CR1, h0 + 5.0), gravity_at(model, *CR1, h0 - 5.0)
    res = {"model": model.name, "nmax": model.nmax, "gm_m3_s2": model.gm, "r0_m": model.r0,
           "cr1": {"lat": CR1[0], "lon_e": CR1[1], "ground_m": round(h0, 3), "r_m": round(p["r_m"], 3),
                   **point_summary(p),
                   "point_mass_g_m_s2": round(model.gm / p["r_m"] ** 2, 9),
                   "vertical_gradient_mgal_per_m": round((up["g"] - dn["g"]) / 10.0 / MGAL, 5),
                   "centrifugal_m_s2": p["centrifugal"]}}
    res["cr1_W"] = p["W"]
    pa, me = degree2_offdiagonal(model)
    res["frame_test"] = {"max_c21_s21_s22": pa, "same_if_mean_earth": me}
    res["convergence"] = []
    for nm in CONVERGENCE_DEGREES + (model.nmax,):
        q = gravity_at(model, *CR1, h0, nmax=nm)
        res["convergence"].append({"nmax": nm, "g_m_s2": round(q["g"], 9),
                                   "deflection_arcsec": round(q["deflection_arcsec"], 3),
                                   "pull_azimuth_deg": round(q["pull_azimuth_deg"], 2)})
    q = gravity_at(model, *CR1, h0, frame=False)
    res["frame_check"] = {"g_change_mgal": round((q["g"] - p["g"]) / MGAL, 3),
                          "deflection_change_arcsec": round(q["deflection_arcsec"] - p["deflection_arcsec"], 3),
                          "note": "same point evaluated without the ME -> PA rotation (about 0.6 km away)"}
    if grids:
        res["maps"] = {}
        raws = {}
        worst = 0.0
        for key, (half, step) in (("base", BASE_GRID), ("area", AREA_GRID)):
            if progress:
                progress(f"{model.name}: {key} map ({2 * half / 1000:.0f} x {2 * half / 1000:.0f} km, {step:.0f} m spacing)")
            raws[key] = []
            rows, w = local_map(model, grid, half, step, p["W"], h0, raw=raws[key])
            worst = max(worst, w)
            res["maps"][key] = {"half_width_m": half, "spacing_m": step, "rows": rows,
                                "summary": _summary(rows, p["g"])}
        res["level_residual_m2_s2"] = worst
        if fine_terrain:
            if progress:
                progress(f"{model.name}: terrain finer than the model (residual terrain, T22b)")
            res["terrain"] = fine_terrain_effects(model, data_dir, p, h0, res, raws)
    return res


# --- terrain finer than the model (T22b) --------------------------------------------

TERRAIN_DEGREES = (300, 600, 900, 1199, 1500)
DENSITY_BAND = (300, 600)            # band where GRAIL is sharp: fits the local rock density
CHECK_BAND = (600, 1199)             # band next to the model's cutoff: checks the terrain model there
BAND_HALF = 40960.0                  # mass domain for the band comparisons (m)


def gaussian_band(n, lo, hi):
    """Weight of degree n in the band between Gaussian cutoffs lo and hi (see rtm.sigma_for_degree)."""
    return math.exp(-math.log(2.0) * (n / hi) ** 2) - math.exp(-math.log(2.0) * (n / lo) ** 2)


def band_fit(model, T, pts, lo, hi):
    """GRAIL and terrain (at rtm.RHO) horizontal gravity through the same spectral window lo..hi.

    Returns the least-squares slope of GRAIL on terrain (through zero), the correlation and both RMS
    values. Slope x rtm.RHO is the rock density that makes the terrain match GRAIL in that band."""
    from . import rtm
    w = [gaussian_band(n, lo, hi) for n in range(model.nmax + 1)]
    a, b = [], []
    rho = T.rho
    T.rho = rtm.RHO
    try:
        for p in pts:
            q = gravity_at(model, p["lat"], p["lon_e"], p["h"], weights=w)
            e = T.effect(p["x"], p["y"], p["h"], n=lo, top=hi, finest=2, half=BAND_HALF, potential=False)
            te, tn = rtm.east_north(p["x"], p["y"], e["gx"], e["gy"])
            a += [q["g_east"], q["g_north"]]
            b += [te, tn]
    finally:
        T.rho = rho
    k = sum(x * y for x, y in zip(a, b)) / sum(y * y for y in b)
    ma, mb = sum(a) / len(a), sum(b) / len(b)
    corr = sum((x - ma) * (y - mb) for x, y in zip(a, b)) / math.sqrt(
        sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))
    # rounded so that Windows and Linux write the same file (the sums differ in the 16th digit)
    return {"degrees": [lo, hi], "values": len(a), "slope": round(k, 9), "correlation": round(corr, 9),
            "density_kg_m3": round(k * rtm.RHO, 6),
            "grail_rms_mgal": round(math.sqrt(sum(x * x for x in a) / len(a)) / MGAL, 6),
            "terrain_rms_mgal": round(math.sqrt(sum(y * y for y in b) / len(b)) / MGAL, 6)}


def _combine(T, x, y, h, ge, gn, gu, n=1199):
    """GRAIL gravity (east, north, up) plus the residual terrain at map point (x, y), ground height h."""
    from . import rtm
    e = T.effect(x, y, h, n=n, potential=False)
    te, tn = rtm.east_north(x, y, e["gx"], e["gy"])
    tu = e["g_up"] + T.harmonic_correction(x, y, h, n)
    E, N, U = ge + te, gn + tn, gu + tu
    g = math.sqrt(E * E + N * N + U * U)
    return {"g": g, "deflection_arcsec": math.atan2(math.hypot(E, N), -U) / ARCSEC,
            "pull_azimuth_deg": math.degrees(math.atan2(E, N)) % 360.0,
            "terrain_up_mgal": -tu / MGAL, "terrain_east_mgal": te / MGAL, "terrain_north_mgal": tn / MGAL}


def fine_terrain_effects(model, data_dir, p, h0, res, raws):
    """Task T22b: add the gravity of terrain finer than the model, by the residual terrain method."""
    from . import rtm
    from .site import xy_south_polar
    x0, y0 = xy_south_polar(*CR1, R_LOLA_M)
    T = rtm.Terrain(data_dir, (x0, y0), degrees=TERRAIN_DEGREES, band_half=BAND_HALF)
    pts = raws["base"] + raws["area"]
    fit = band_fit(model, T, pts, *DENSITY_BAND)
    check = band_fit(model, T, pts, *CHECK_BAND)
    T.rho = fit["density_kg_m3"]
    out = {"method": "residual terrain model (Forsberg 1984): LOLA 20 m / 80 m ground minus a Gaussian-smoothed "
                     "copy with response 1/2 at degree 1199; exact prisms within 12 widths of the point and vertical "
                     "line masses beyond, on a nested 640/320/80/20/5 m lattice",
           "density_fit": fit, "band_check": check, "density_kg_m3": T.rho,
           "density_range_kg_m3": [T.rho, rtm.RHO]}
    ge, gn, gu = p["g_east"], p["g_north"], p["g_up"]
    c = _combine(T, x0, y0, h0, ge, gn, gu)
    q = gravity_at(model, *CR1, h0 + 10.0)
    c10 = _combine(T, x0, y0, h0 + 10.0, q["g_east"], q["g_north"], q["g_up"])
    e_fine, e_coarse = T.effect(x0, y0, h0, potential=False), T.effect(x0, y0, h0, finest=1, potential=False)
    out["cr1"] = {"g_m_s2": round(c["g"], 9), "deflection_arcsec": round(c["deflection_arcsec"], 3),
                  "pull_azimuth_deg": round(c["pull_azimuth_deg"], 2),
                  "terrain_adds_mgal": round((c["g"] - p["g"]) / MGAL, 3),
                  "terrain_pull_mgal": [round(c["terrain_east_mgal"], 3), round(c["terrain_north_mgal"], 3)],
                  "ground_above_smoothed_m": round(h0 - T.ref_at(1199, x0, y0), 1),
                  "vertical_gradient_first_10m_mgal_per_m": round((c10["g"] - c["g"]) / 10.0 / MGAL, 4),
                  "resolution_check_mgal": round((e_fine["g_up"] - e_coarse["g_up"]) / MGAL, 3)}
    out["sensitivity"] = []
    for n, rho in ((1199, rtm.RHO), (900, T.rho), (1500, T.rho)):
        keep = T.rho
        T.rho = rho
        try:
            q = _combine(T, x0, y0, h0, ge, gn, gu, n=n)
        finally:
            T.rho = keep
        out["sensitivity"].append({"cutoff_degree": n, "density_kg_m3": round(rho, 1), "g_m_s2": round(q["g"], 9),
                                   "deflection_arcsec": round(q["deflection_arcsec"], 3),
                                   "pull_azimuth_deg": round(q["pull_azimuth_deg"], 2)})
    g0 = p["g"]
    v0 = T.effect(x0, y0, h0, finest=1)["V"]
    out["maps"] = {}
    for key in ("base", "area"):
        rows = res["maps"][key]["rows"]
        for row, r in zip(rows, raws[key]):
            q = _combine(T, r["x"], r["y"], r["h"], r["ge"], r["gn"], r["gu"])
            dv = T.effect(r["x"], r["y"], r["hl"], finest=1)["V"] - v0
            row["g_terrain_m_s2"] = round(q["g"], 8)
            row["deflection_terrain_arcsec"] = round(q["deflection_arcsec"], 2)
            row["pull_azimuth_terrain_deg"] = round(q["pull_azimuth_deg"], 1)
            row["level_rise_terrain_m"] = round(row["level_rise_m"] + dv / g0, 4)
        gs = [r["g_terrain_m_s2"] for r in rows]
        out["maps"][key] = {"g_min": min(gs), "g_max": max(gs), "g_range_mgal": (max(gs) - min(gs)) / MGAL,
                            "deflection_min_arcsec": min(r["deflection_terrain_arcsec"] for r in rows),
                            "deflection_max_arcsec": max(r["deflection_terrain_arcsec"] for r in rows),
                            "level_rise_m": [min(r["level_rise_terrain_m"] for r in rows),
                                             max(r["level_rise_terrain_m"] for r in rows)]}
    return out


def model_summary(res):
    """The numbers compared between models (no per-point maps)."""
    out = {"cr1": {k: res["cr1"][k] for k in ("g_m_s2", "deflection_arcsec", "pull_azimuth_deg",
                                              "disturbance_mgal", "free_air_anomaly_mgal")}}
    if "maps" in res:
        out["maps"] = {k: v["summary"] for k, v in res["maps"].items()}
        out["level_rise_m"] = {k: {f"{r['dx_km']:g},{r['dy_km']:g}": r["level_rise_m"] for r in v["rows"]}
                               for k, v in res["maps"].items()}
    return out


# --- evidence (outside checks; run once, results stored) ------------------------

def read_anomaly_grid(path):
    """Header and a node reader for NASA's NetCDF-3 free-air anomaly grid (x = lon, y = lat)."""
    with open(path, "rb") as fh:
        b = fh.read(65536)
    if b[:4] not in (b"CDF\x01", b"CDF\x02"):
        raise ValueError("not a NetCDF-3 classic file")
    off = 8

    def i32():
        nonlocal off
        v = struct.unpack_from(">i", b, off)[0]
        off += 4
        return v

    def name():
        nonlocal off
        n = i32()
        s = b[off:off + n].decode()
        off += (n + 3) // 4 * 4
        return s
    size = {1: 1, 2: 1, 3: 2, 4: 4, 5: 4, 6: 8}

    def attrs():
        nonlocal off
        i32()
        for _ in range(i32()):
            name()
            t, cnt = i32(), i32()
            off += (cnt * size[t] + 3) // 4 * 4
    i32()
    dims = []
    for _ in range(i32()):
        dims.append((name(), i32()))
    attrs()
    i32()
    vars_ = {}
    for _ in range(i32()):
        vname = name()
        ids = [i32() for _ in range(i32())]
        attrs()
        t, _vsize = i32(), i32()
        begin = struct.unpack_from(">q" if b[3] == 2 else ">i", b, off)[0]
        off += 8 if b[3] == 2 else 4
        vars_[vname] = {"dims": [dims[i] for i in ids], "type": t, "begin": begin}
    z = vars_["z"]
    (_, ny), (_, nx) = z["dims"]
    if z["type"] != 5:
        raise ValueError("expected float32 anomalies")
    return {"nx": nx, "ny": ny, "begin": z["begin"], "path": str(path)}


def grid_node(info, fh, i, j):
    """Anomaly (mGal) at latitude row i (0 = 90 S) and longitude column j (0 = 0 E)."""
    fh.seek(info["begin"] + 4 * (i * info["nx"] + j))
    return struct.unpack(">f", fh.read(4))[0]


def anomaly_grid_check(model, path, rows=40, columns=(1484, 300, 900)):
    """Free-air anomaly at r0 from the model vs NASA's own grid, on grid nodes near the south pole."""
    info = read_anomaly_grid(path)
    step = 180.0 / (info["ny"] - 1)
    diffs, sig, pts = [], [], []
    with open(path, "rb") as fh:
        for j in columns:
            for i in range(1, rows + 1):
                lat, lon = -90.0 + step * i, step * j
                ours = synthesize(model, model.r0, math.radians(90.0 - lat), math.radians(lon))["fa"] / MGAL
                nasa = grid_node(info, fh, i, j)
                diffs.append(ours - nasa)
                sig.append(nasa)
                pts.append((lat, lon, nasa, ours))
    mean_s = sum(sig) / len(sig)
    sd_signal = math.sqrt(sum((s - mean_s) ** 2 for s in sig) / len(sig))
    rms = math.sqrt(sum(d * d for d in diffs) / len(diffs))
    mean_o = sum(p[3] for p in pts) / len(pts)
    cov = sum((p[2] - mean_s) * (p[3] - mean_o) for p in pts)
    corr = cov / math.sqrt(sum((p[2] - mean_s) ** 2 for p in pts) * sum((p[3] - mean_o) ** 2 for p in pts))
    near = min(pts, key=lambda p: surface_distance_m(p[0], p[1], *CR1))
    return {"nodes": len(pts), "latitudes": [pts[0][0], pts[rows - 1][0]],
            "longitudes": [step * j for j in columns], "rms_difference_mgal": rms, "signal_sd_mgal": sd_signal,
            "mean_difference_mgal": sum(diffs) / len(diffs), "max_difference_mgal": max(map(abs, diffs)),
            "correlation": corr, "node_nearest_cr1": {"lat": near[0], "lon_e": near[1], "nasa_mgal": near[2],
                                                      "model_mgal": near[3]}}


def pyshtools_check(path, points):
    """Optional: compare V and dV/dr with pyshtools (needs numpy and pyshtools; skipped otherwise)."""
    try:
        import numpy as np
        import pyshtools as pysh
    except ImportError:
        return None
    model = Model(path)
    clm = pysh.SHGravCoeffs.from_file(str(path), format="shtools", header=True, r0_index=1, gm_index=0)
    c = clm.coeffs.copy()
    c[0, 0, 0] = 1.0
    c[:, 1, :] = 0.0
    n = np.arange(model.nmax + 1)[None, :, None]
    worst_v = worst_g = 0.0
    for lat, lon, r in points:
        f = synthesize(model, r, math.radians(90.0 - lat), math.radians(lon))
        q = (model.r0 / r) ** n
        v = model.gm / r * pysh.expand.MakeGridPoint(c * q, lat, lon)
        gr = -model.gm / r ** 2 * pysh.expand.MakeGridPoint(c * q * (n + 1), lat, lon)
        worst_v = max(worst_v, abs(f["V"] - v) / abs(v))
        worst_g = max(worst_g, abs(f["gr"] - gr))
    return {"pyshtools": pysh.__version__, "points": len(points), "max_rel_diff_V": worst_v,
            "max_abs_diff_gr_m_s2": worst_g}


def build_evidence(data_dir=DATA, progress=print):
    """Run all three models and the outside checks; write evidence/gravity_cr1.json."""
    t0 = time.time()
    ev = {"task": "T22", "made": datetime.date.today().isoformat(), "files": {}, "models": {}}
    for name, info in MODELS.items():
        path = model_path(name, data_dir)
        ev["files"][name] = {"url": info["url"], "size": info["size"], "sha256": sha256(path)}
        if ev["files"][name]["sha256"] != info["sha256"]:
            raise ValueError(f"{name}: unexpected file")
        progress(f"{name}: loading")
        model = Model(path, name=name)
        res = run_model(model, data_dir, progress=progress, fine_terrain=(name == MAIN))
        if name == MAIN:
            ev["main"] = res
        ev["models"][name] = model_summary(res)
        if model.sc is not None:
            h0 = res["cr1"]["ground_m"]
            p = gravity_at(model, *CR1, h0, variance=True)
            ev["models"][name]["formal_sigma"] = {"g_mgal": p["sigma_g"] / MGAL,
                                                  "deflection_arcsec": p["sigma_deflection_arcsec"],
                                                  "W_m2_s2": p["sigma_W"],
                                                  "note": "diagonal formal errors of the coefficients; correlations ignored"}
        if name == MAIN:
            grid_path = model_path("anomaly_grid", data_dir)
            if sha256(grid_path) != ANOMALY_GRID["sha256"]:
                raise ValueError("unexpected anomaly grid")
            ev["files"]["anomaly_grid"] = {k: ANOMALY_GRID[k] for k in ("url", "size", "sha256")}
            progress("GRGM1200L vs NASA's anomaly grid near the pole")
            ev["anomaly_grid_check"] = anomaly_grid_check(model, grid_path)
            pts = [(CR1[0], CR1[1], R_LOLA_M + h0) for h0 in (res["cr1"]["ground_m"],)]
            pts += [(-89.42, 222.9, model.r0), (0.3, 10.7, 1736e3), (-45.0, 185.1, 1740e3), (33.0, 301.0, 1737.4e3)]
            chk = pyshtools_check(path, pts)
            if chk:
                ev["pyshtools_check"] = chk
            del model
    ev["seconds"] = round(time.time() - t0, 1)
    EVIDENCE.parent.mkdir(exist_ok=True)
    EVIDENCE.write_text(json.dumps(ev, indent=1) + "\n", encoding="utf-8", newline="\r\n")
    return ev


def load_evidence(path=EVIDENCE):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


# --- report ---------------------------------------------------------------------

def checks(live, ev):
    out = []

    def add(name, value, expected, ok, note=""):
        out.append({"check": name, "value": value, "expected": expected, "ok": bool(ok), "note": note})

    main = live or ev["main"]
    gm_rel = main["gm_m3_s2"] / GM_MOON_M3_S2 - 1.0
    add("GRGM1200L GM vs the DE440 Moon GM", f"{gm_rel:+.1e} relative", "within 1e-6", abs(gm_rel) < 1e-6)
    tr = main.get("terrain")
    if tr:
        f, b, c = tr["density_fit"], tr["band_check"], tr["cr1"]
        add(f"Terrain vs GRAIL, degrees {f['degrees'][0]}-{f['degrees'][1]}, where GRAIL is sharp ({f['values']} "
            "pull components around CR1)", f"correlation {f['correlation']:.2f}; matches at {f['density_kg_m3']:.0f} kg/m^3",
            "correlation above 0.8; density 1500-3000", f["correlation"] > 0.8 and 1500 < f["density_kg_m3"] < 3000,
            "the fitted density is used for the terrain finer than GRAIL; the GRAIL highland average is 2550")
        add(f"Terrain vs GRAIL, degrees {b['degrees'][0]}-{b['degrees'][1]}, next to GRAIL's cutoff",
            f"correlation {b['correlation']:.2f}; slope {b['slope']:.2f} at 2550 kg/m^3", "correlation above 0.7",
            b["correlation"] > 0.7, "same spectral window applied to both")
        add("Terrain at CR1: nearest blocks 5 m instead of 80 m", f"{c['resolution_check_mgal']:+.2f} mGal of "
            f"{c['terrain_adds_mgal']:+.1f}", "under 1 mGal", abs(c["resolution_check_mgal"]) < 1.0,
            "the 20 m map is the finest used; the 5 m columns share their 20 m cell's height")
    ft = main["frame_test"]
    add("GRGM1200L is in the principal-axis frame (degree-2 cross terms C21, S21, S22)",
        f"largest {ft['max_c21_s21_s22']:.1e}", f"well below the {ft['same_if_mean_earth']:.0e} a mean-Earth frame gives",
        ft["max_c21_s21_s22"] < 0.25 * ft["same_if_mean_earth"],
        "so the ME -> PA rotation applied to every point is needed")
    py = ev.get("pyshtools_check")
    if py:
        add(f"Potential and radial gravity vs pyshtools {py['pyshtools']} (independent code), {py['points']} points",
            f"V {py['max_rel_diff_V']:.0e} relative, g_r {py['max_abs_diff_gr_m_s2']:.0e} m/s^2",
            "rounding level", py["max_rel_diff_V"] < 1e-12 and py["max_abs_diff_gr_m_s2"] < 1e-10,
            "run once when the evidence was made; pyshtools is not needed to run WorldSim")
    ag = ev["anomaly_grid_check"]
    add(f"Free-air anomaly vs NASA's own GRGM1200L grid ({ag['nodes']} nodes within "
        f"{90 + ag['latitudes'][1]:.0f} deg of the south pole)",
        f"RMS difference {ag['rms_difference_mgal']:.1f} mGal on a {ag['signal_sd_mgal']:.0f} mGal signal "
        f"(correlation {ag['correlation']:.3f})",
        "RMS below 15% of the signal", ag["rms_difference_mgal"] < 0.15 * ag["signal_sd_mgal"],
        "the grid is the local solution before NASA turned it into coefficients; at the 0.15 deg grid "
        f"spacing that step is not exact. Nearest node to CR1: grid {ag['node_nearest_cr1']['nasa_mgal']:.0f}, "
        f"coefficients {ag['node_nearest_cr1']['model_mgal']:.0f} mGal")
    conv = main["convergence"]
    d900 = next(c for c in conv if c["nmax"] == 900)
    dfull = conv[-1]
    change = dfull["deflection_arcsec"] - d900["deflection_arcsec"]
    add("Degrees 901-1199 change the CR1 plumb line by", f"{change:+.1f} arcsec of {dfull['deflection_arcsec']:.1f}",
        "a small part of the total", abs(change) < 0.25 * dfull["deflection_arcsec"],
        "the finest 4.5-6 km of the model; anything smaller than that is not in it")
    spread_g = [m["cr1"]["g_m_s2"] for m in ev["models"].values()]
    spread_d = [m["cr1"]["deflection_arcsec"] for m in ev["models"].values()]
    add("Model spread at CR1 (GRGM1200L, 1200B, 1200B RM1)",
        f"g {(max(spread_g) - min(spread_g)) / MGAL:.1f} mGal, plumb line {max(spread_d) - min(spread_d):.1f} arcsec",
        "well below the local signal", (max(spread_g) - min(spread_g)) / MGAL < 50 and
        max(spread_d) - min(spread_d) < 0.5 * max(spread_d))
    if live and "level_residual_m2_s2" in live:
        add("Level-surface search, last correction", f"{live['level_residual_m2_s2']:.1e} m^2/s^2", "below 1e-6",
            live["level_residual_m2_s2"] < 1e-6, "1e-6 m^2/s^2 is under a micrometre of height")
    if live:
        ref = ev["main"]["cr1"]
        dg = abs(live["cr1"]["g_m_s2"] - ref["g_m_s2"])
        dd = abs(live["cr1"]["deflection_arcsec"] - ref["deflection_arcsec"])
        if live.get("terrain") and ev["main"].get("terrain"):
            dg = max(dg, abs(live["terrain"]["cr1"]["g_m_s2"] - ev["main"]["terrain"]["cr1"]["g_m_s2"]))
            dd = max(dd, abs(live["terrain"]["cr1"]["deflection_arcsec"] - ev["main"]["terrain"]["cr1"]["deflection_arcsec"]))
        add("This run reproduces the stored GRGM1200L evidence", f"g {dg:.1e} m/s^2, plumb line {dd:.1e} arcsec",
            "same to rounding", dg < 1e-8 and dd < 2e-3)
    return out


def report(data_dir=DATA, progress=None, live=True):
    """CR1 gravity: live from the cached GRGM1200L when it is there, else from the stored evidence."""
    ev = load_evidence()
    run = None
    if live and have(MAIN, data_dir) and terrain(data_dir) is not None:
        model = Model(model_path(MAIN, data_dir), name=MAIN, expect_sha256=MODELS[MAIN]["sha256"])
        from .rtm import have_maps
        run = run_model(model, data_dir, progress=progress, fine_terrain=have_maps(data_dir))
    live = run
    main = live or ev["main"]
    h0 = main["cr1"]["ground_m"]
    td = tides(h0, main["cr1"]["g_m_s2"], data_dir)
    cr1 = dict(main["cr1"])
    mean_g = GM_MOON_M3_S2 / R_LOLA_M ** 2
    cr1["vs_mean_surface_pct"] = round(100.0 * (cr1["g_m_s2"] / mean_g - 1.0), 4)
    cr1["tilt_mm_per_100m"] = round(100.0 * math.tan(cr1["deflection_arcsec"] * ARCSEC) * 1000.0, 2)
    cr1["pull_from_pole_direction_deg"] = round((cr1["pull_azimuth_deg"] - 180.0 + 180.0) % 360.0 - 180.0, 2)
    cr1["free_air_gradient_uniform_mgal_per_m"] = round(-2.0 * cr1["g_m_s2"] / cr1["r_m"] / MGAL, 5)
    maps = main.get("maps")
    if maps:
        for v in maps.values():
            low = [r for r in v["rows"] if R_LOLA_M + r["ground_m"] < main["r0_m"]]
            v["summary"]["below_reference_sphere"] = len(low)
            v["summary"]["max_amplification"] = round(max([1.0] + [(main["r0_m"] / (R_LOLA_M + r["ground_m"])) ** main["nmax"]
                                                                   for r in low]), 2)
    models = {}
    for name, m in ev["models"].items():
        row = {**m["cr1"], "source": MODELS[name]["source"], "note": MODELS[name]["note"]}
        if "formal_sigma" in m:
            row["formal_sigma"] = m["formal_sigma"]
        if "maps" in m:
            row["maps"] = m["maps"]
        models[name] = row
    spread = {}
    for key in ("base", "area"):
        names = [n for n in ev["models"] if "level_rise_m" in ev["models"][n]]
        pts = ev["models"][MAIN]["level_rise_m"][key]
        worst = 0.0
        for p in pts:
            vals = [ev["models"][n]["level_rise_m"][key][p] for n in names]
            worst = max(worst, max(vals) - min(vals))
        spread[key] = {"level_rise_spread_m": worst}
    return {
        "task": "T22",
        "basis": "NASA GRAIL gravity model GRGM1200L summed at CR1 (degree 1199, about 4.5 km resolution); "
                 "two GRGM1200B models for spread and formal errors; DE421 for tides",
        "computed": "this run" if live else "stored evidence (NASA files not in data/nasa)",
        "model": {"name": MAIN, "url": MODELS[MAIN]["url"], "sha256": MODELS[MAIN]["sha256"],
                  "nmax": main["nmax"], "gm_m3_s2": main["gm_m3_s2"], "r0_m": main["r0_m"]},
        "mean_surface_g_m_s2": mean_g,
        "cr1": cr1,
        "convergence": main["convergence"],
        "frame_check": main["frame_check"],
        "maps": maps,
        "terrain": main.get("terrain"),
        "models": models,
        "model_spread": spread,
        "anomaly_grid_check": ev["anomaly_grid_check"],
        "tides": td,
        "checks": checks(live, ev),
        "evidence": {"file": "evidence/gravity_cr1.json", "made": ev["made"]},
        "limits": [
            "Terrain finer than GRAIL's 4.5 km is added from the LOLA 20 m and 80 m maps as rock of one density, "
            "fitted to GRAIL at the site. Buried density changes, features under 20 m (boulders, the base itself) "
            "and the regolith's lower density near the surface are not in it. The smoothing cutoff and the density "
            "choice move CR1's gravity by up to about 10 mGal and its plumb line by about 2 arcsec "
            "(terrain.sensitivity).",
            "Formal errors ignore coefficient correlations. At CR1 they are far larger than the spread of the three "
            "models, which share the same GRAIL data, so they serve as the conservative band.",
            "The PA frame of the gravity models comes from a later JPL ephemeris than DE421; the difference is far "
            "smaller than the 0.6 km ME/PA offset applied here (T22c: confirm).",
            "Tides are the direct pull of Earth and Sun; the Moon's own tidal bulge changes them by a few "
            "per cent (Love numbers).",
            "Ground below +600 m on LOLA heights lies inside the model's 1738 km reference sphere, where the finest "
            "terms of the series are amplified (max_amplification in each map summary), so ground gravity there is "
            "less certain. CR1, the whole base footprint and the level surface through CR1 are outside it.",
        ],
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--data", default=str(DATA))
    ap.add_argument("--fetch", action="store_true", help="download missing NASA files first")
    ap.add_argument("--evidence", action="store_true", help="rebuild evidence/gravity_cr1.json (all three models)")
    ap.add_argument("--out", default=str(ROOT / "outputs" / "gravity.json"))
    a = ap.parse_args(argv)
    if a.fetch:
        for name in (list(MODELS) + ["anomaly_grid"]) if a.evidence else [MAIN]:
            print(f"fetching {name} ...", flush=True)
            fetch(name, a.data)
    if a.evidence:
        ev = build_evidence(a.data)
        print(f"evidence written ({ev['seconds']} s)")
    out = report(a.data, progress=lambda s: print("  " + s, flush=True))
    Path(a.out).parent.mkdir(exist_ok=True)
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8", newline="\r\n")
    c = out["cr1"]
    print(f"CR1 g = {c['g_m_s2']:.6f} m/s^2 ({c['vs_mean_surface_pct']:+.3f}% vs mean surface), plumb line "
          f"{c['deflection_arcsec']:.1f} arcsec toward azimuth {c['pull_azimuth_deg']:.0f} deg (GRAIL alone)")
    t = out.get("terrain")
    if t:
        c = t["cr1"]
        print(f"with the finer terrain ({t['density_kg_m3']:.0f} kg/m^3): g = {c['g_m_s2']:.6f} m/s^2, plumb line "
              f"{c['deflection_arcsec']:.1f} arcsec toward azimuth {c['pull_azimuth_deg']:.0f} deg")
    for ch in out["checks"]:
        print(f"[{'ok' if ch['ok'] else 'CHECK'}] {ch['check']}: {ch['value']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
