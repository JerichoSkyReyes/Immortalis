"""Build the zoomable Moon map: relief, named features, composition, polar light and sites.

`python -m worldsim.moonmap --prepare CACHE [--fetch]` reads the pinned NASA, USGS and PDS
inputs and rewrites the two evidence files. The normal build needs only those files and
data/moon_sites.csv, and runs offline:

    python -m worldsim.moonmap

Rasters are stored as whole numbers in a fixed unit. Height grids are coded as the
difference from a planar prediction (left + up - up-left), split into low and high bytes and
compressed with zlib. The page decodes them with the browser's DecompressionStream.
"""
import argparse
import base64
import csv
import hashlib
import json
import math
from array import array
from pathlib import Path
import sys
import time
import urllib.request
import zipfile
import zlib

from . import __version__
from .constants import R_MOON_M
from .lola_global import ROOT, analyze as lola_analyze, stream as lola_stream

RASTERS = ROOT/"evidence"/"moonmap_rasters.json"
PLACES = ROOT/"evidence"/"moonmap_places.json"
SITES = ROOT/"data"/"moon_sites.csv"
TEMPLATE = Path(__file__).with_name("moonmap.html.in")
R = R_MOON_M

PGDA = "https://pgda.gsfc.nasa.gov/data/"
# Pinned inputs: name -> (url, size in bytes, SHA-256 of the file as downloaded in December 2026).
INPUTS = {
    "ldem80": (PGDA+"LOLA_20mpp/LDEM_80S_80MPP_ADJ.TIF", 189158392,
               "82030dcbdd7c4bb0c7d858e9b4b293b9f2cda5a543ba31ec0f42784bd6beee5a"),
    "sun": (PGDA+"MoonIllumination/AVGVISIB_65S_240M_201608.TIF", 60394652,
            "822fbf4618852311d4f494012e74e9cfb0147807a54ecb3302293c4266d2068d"),
    "earth": (PGDA+"MoonIllumination/AVGVISIB_65S_240M_201608_EARTH.TIF", 22963503,
              "8a6d5fa8079c83e2159adf58ce33cd1cd9c09be6c19023bf5b6cc304f51568b7"),
    "psr": (PGDA+"MoonIllumination/LPSR_65S_240M_201608.TIF", 582074,
            "3a90c9716c2f586306d6096cadc9a5a2986b9b7f175687ffa8096cdc25a01537"),
    "lpgrs": ("https://pds-geosciences.wustl.edu/lunar/lp-l-grs-5-elem-abundance-v1/lp_9001/data/"
              "lpgrs_high1_elem_abundance_2deg.tab", 9949280,
              "e866953499813ec089067f1985dfb92fe7adc8957a2121bb115a3b27ea14e946"),
    # USGS rebuilds this file daily, so a later copy will not match: review it, then update the pin.
    "iau": ("https://asc-planetarynames-data.s3.us-west-2.amazonaws.com/MOON_nomenclature_center_pts.zip",
            23845070, "24a552c8d3471a4beed95d860884aab0329e26144a70059f8b9a7fefbf5f38e5"),
}
# The 20 m map is 3.7 GB, so only a window around CR1 is read, by HTTP range requests.
LDEM20 = PGDA+"LOLA_20mpp/LDEM_80S_20MPP_ADJ.TIF"
CR1 = (-89.4394, 222.8065)

# Grids. Polar grids are south polar stereographic on a 1737.4 km sphere, true at the pole,
# x = rho sin(lon), y = rho cos(lon), cell centres at (k + 0.5) * cell, rows from +y down.
GLOBAL_PPD = 8
GLOBAL_UNIT_M = 10.0
POLAR = {
    "p240": dict(cell_m=240.0, half=834, unit_m=2.0),     # +/- 200.16 km, about 83.4 S
    "p80": dict(cell_m=80.0, half=625, unit_m=0.5),       # +/- 50 km, about 88.35 S
}
NEST_CELLS = 600                                          # 20 m cells: a 12 x 12 km square on CR1
NEST_UNIT_M = 0.1
STEPS = {"sun": 50, "earth": 10, "psr": 1}             # sunlight in 2% steps, Earth view in 10% steps
OXIDES = ("MgO", "Al2O3", "SiO2", "CaO", "TiO2", "FeO", "K", "Th")


def xy_polar(lat, lon):
    rho = 2*R*math.tan(math.radians(90+lat)/2)
    return rho*math.sin(math.radians(lon)), rho*math.cos(math.radians(lon))


def latlon_polar(x, y):
    rho = math.hypot(x, y)
    return math.degrees(2*math.atan(rho/(2*R)))-90, math.degrees(math.atan2(x, y)) % 360


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def pinned(cache, name, online=False):
    url, size, digest = INPUTS[name]
    path = Path(cache)/"moonmap"/url.rsplit("/", 1)[1]
    if not path.exists():
        if not online:
            raise FileNotFoundError(f"{path} absent. Add --fetch to download it from {url}")
        path.parent.mkdir(parents=True, exist_ok=True)
        part = path.with_suffix(path.suffix+".partial")
        with urllib.request.urlopen(url, timeout=120) as r, open(part, "wb") as f:
            for block in iter(lambda: r.read(1 << 20), b""):
                f.write(block)
        part.replace(path)
    if path.stat().st_size != size or sha256(path) != digest:
        raise ValueError(f"{path.name} differs from the pinned copy. Review the new file, then update INPUTS.")
    return path


# --- compact integer coding --------------------------------------------------------------------

def _pack(raw):
    return base64.b64encode(zlib.compress(raw, 9)).decode("ascii")


def _unpack(text):
    return zlib.decompress(base64.b64decode(text, validate=True))


def encode_heights(q, cols):
    """q: whole numbers (array 'i'), row-major. Returns base64 of zlib(low bytes + high bytes)."""
    n = len(q)
    if n % cols:
        raise ValueError("Grid is not rectangular")
    res = array("h", bytes(2*n))
    for i in range(n):
        r, c = divmod(i, cols)
        if r and c:
            p = q[i-1] + q[i-cols] - q[i-cols-1]
        elif c:
            p = q[i-1]
        elif r:
            p = q[i-cols]
        else:
            p = 0
        d = (q[i] - p) & 0xFFFF
        res[i] = d - 0x10000 if d & 0x8000 else d
    if sys.byteorder != "little":
        res.byteswap()
    b = res.tobytes()
    return _pack(b[0::2] + b[1::2])


def decode_heights(text, rows, cols):
    raw = _unpack(text)
    n = rows*cols
    if len(raw) != 2*n:
        raise ValueError("Unexpected grid size")
    lo, hi = raw[:n], raw[n:]
    q = array("i", bytes(4*n))
    for i in range(n):
        d = lo[i] | hi[i] << 8
        r, c = divmod(i, cols)
        if r and c:
            p = q[i-1] + q[i-cols] - q[i-cols-1]
        elif c:
            p = q[i-1]
        elif r:
            p = q[i-cols]
        else:
            p = 0
        v = (p + d) & 0xFFFF
        q[i] = v - 0x10000 if v & 0x8000 else v
    return q


def encode_bytes(values, cols):
    """Byte grid coded as the difference from the left neighbour (modulo 256)."""
    out = bytearray(len(values))
    for i, v in enumerate(values):
        out[i] = (v - (values[i-1] if i % cols else 0)) & 255
    return _pack(bytes(out))


def decode_bytes(text, rows, cols):
    raw = _unpack(text)
    if len(raw) != rows*cols:
        raise ValueError("Unexpected grid size")
    out = bytearray(raw)
    for i in range(len(out)):
        if i % cols:
            out[i] = (out[i] + out[i-1]) & 255
    return out


def _quantize(values, unit, offset=0.0):
    q = array("i", (round((v - offset)/unit) for v in values))
    if min(q) < -32767 or max(q) > 32767:
        raise ValueError("Heights do not fit the chosen unit")
    return q


# --- prepare: read pinned inputs ---------------------------------------------------------------

def _global_relief(cache, online):
    folder = Path(cache)/"lola_global"
    label = lola_analyze(folder, 16, online)
    n = 16*180
    sums = None
    rows = []
    for r, row in enumerate(lola_stream(folder/label["raster"], n)):
        pairs = array("d", (row[2*c]+row[2*c+1] for c in range(n)))
        if r % 2 == 0:
            sums = pairs
        else:
            rows.append(array("d", ((a+b)*250 for a, b in zip(sums, pairs))))  # km -> m, mean of 4
    values = array("d")
    for row in rows:
        values.extend(row)
    q = _quantize(values, GLOBAL_UNIT_M)
    cols = 360*GLOBAL_PPD
    return dict(source=label["product"]+" "+label["version"], source_sha256=label["raster_sha256"],
                ppd=GLOBAL_PPD, rows=180*GLOBAL_PPD, cols=cols, unit_m=GLOBAL_UNIT_M, offset_m=0.0,
                datum_m=R, note="2 x 2 block means of the 16 pixel-per-degree grid; rows run north to south",
                min_m=min(q)*GLOBAL_UNIT_M, max_m=max(q)*GLOBAL_UNIT_M,
                sha256=hashlib.sha256(q.tobytes()).hexdigest(), heights=encode_heights(q, cols))


def _tiff(path):
    from .geotiff import TiffSource
    return TiffSource(str(path))


def _window(src, cell, half):
    """Rows and columns of src covering the centred grid of 2*half cells of size cell."""
    if (abs(src.cell - cell) > 1e-9 and cell % src.cell) or src.radius != R:
        raise ValueError("Grid mismatch")
    f = round(cell/src.cell)
    x_first = -(half - 0.5)*cell - (f - 1)/2*src.cell    # centre of the first fine cell
    col = round((x_first - src.x0)/src.cell)
    row = round((src.y0 - (half - 0.5)*cell - (f - 1)/2*src.cell) / src.cell)
    if abs(src.x0 + col*src.cell - x_first) > 1e-6 or abs(col - row) > 0:
        raise ValueError("Cells do not line up")
    return row, col, f


def _block_means(src, cell, half):
    row, col, f = _window(src, cell, half)
    n = 2*half
    g = src.read_window(row, n*f, col, n*f)
    if (g.n_rows, g.n_cols) != (n*f, n*f):
        raise ValueError("Window outside the map")
    h = g.h
    out = array("d", bytes(8*n*n))
    w = n*f
    for r in range(n):
        for c in range(n):
            s = 0.0
            for i in range(f):
                base = (r*f+i)*w + c*f
                for j in range(f):
                    s += h[base+j]
            out[r*n+c] = s/(f*f)
    if any(v != v for v in out):
        raise ValueError("Missing heights in the window")
    return out


def _polar(cache, online):
    src = _tiff(pinned(cache, "ldem80", online))
    out = {}
    for key, spec in POLAR.items():
        cell, half, unit = spec["cell_m"], spec["half"], spec["unit_m"]
        values = _block_means(src, cell, half)
        q = _quantize(values, unit)
        n = 2*half
        out[key] = dict(source="LDEM_80S_80MPP_ADJ (Barker et al. 2023)", source_sha256=INPUTS["ldem80"][2],
                        cell_m=cell, rows=n, cols=n, half_width_m=half*cell, unit_m=unit, offset_m=0.0,
                        datum_m=R, min_m=min(q)*unit, max_m=max(q)*unit,
                        note=("means of 3 x 3 cells of the 80 m map" if cell > 80 else "the 80 m map itself"),
                        sha256=hashlib.sha256(q.tobytes()).hexdigest(), heights=encode_heights(q, n))
    # Sunlight, Earth view and permanent shadow share the 240 m grid exactly.
    p = out["p240"]
    n = p["rows"]
    layers = {}
    for name in ("sun", "earth", "psr"):
        t = _tiff(pinned(cache, name, online))
        row, col, f = _window(t, 240.0, POLAR["p240"]["half"])
        if f != 1:
            raise ValueError("Illumination grid is not 240 m")
        g = t.read_window(row, n, col, n)
        scale, offset = {"sun": (4e-5, 0.0), "earth": (4e-5, 0.0), "psr": (2.5e-5, 0.5)}[name]
        frac = [v*scale + offset for v in g.h]
        if min(frac) < -1e-9 or max(frac) > 1+1e-9:
            raise ValueError(f"{name} outside 0-1")
        codes = bytes(round(v*STEPS[name]) for v in frac)
        layers[name] = dict(source_sha256=INPUTS[name][2], steps=STEPS[name],
                            sha256=hashlib.sha256(codes).hexdigest(), values=encode_bytes(codes, n))
    p["layers"] = layers
    return out


def _nest(cache, online):
    """20 m heights on a 12 x 12 km square around CR1, read from the remote map by range requests."""
    path = Path(cache)/"moonmap"/"ldem20_cr1.f32"
    x, y = xy_polar(*CR1)
    cell = 20.0
    k0 = round(x/cell) - NEST_CELLS//2
    j0 = round(y/cell) + NEST_CELLS//2           # top row index (y decreases downward)
    x_first, y_first = (k0+0.5)*cell, (j0-0.5)*cell
    if path.exists():
        meta = json.loads(path.with_suffix(".json").read_text(encoding="utf8"))
        values = array("f")
        with open(path, "rb") as f:
            values.fromfile(f, NEST_CELLS*NEST_CELLS)
        if meta != dict(url=LDEM20, x_first=x_first, y_first=y_first, n=NEST_CELLS):
            raise ValueError("Cached 20 m window does not match")
    else:
        if not online:
            raise FileNotFoundError(f"{path} absent. Add --fetch to read the window from {LDEM20}")
        t = _tiff(LDEM20)
        col = round((x_first - t.x0)/t.cell)
        row = round((t.y0 - y_first)/t.cell)
        if abs(t.x0 + col*t.cell - x_first) > 1e-6 or abs(t.y0 - row*t.cell - y_first) > 1e-6:
            raise ValueError("20 m cells do not line up")
        g = t.read_window(row, NEST_CELLS, col, NEST_CELLS)
        values = array("f", g.h)
        path.parent.mkdir(parents=True, exist_ok=True)
        with open(path, "wb") as f:
            values.tofile(f)
        path.with_suffix(".json").write_text(json.dumps(dict(url=LDEM20, x_first=x_first, y_first=y_first,
                                                             n=NEST_CELLS)), encoding="utf8", newline="\n")
    if any(v != v for v in values):
        raise ValueError("Missing heights in the 20 m window")
    offset = round(sum(values)/len(values))
    q = _quantize(values, NEST_UNIT_M, offset)
    raw = array("f", values)
    if sys.byteorder != "little":
        raw.byteswap()
    return dict(source="LDEM_80S_20MPP_ADJ (Barker et al. 2023)", source_window_sha256=hashlib.sha256(raw.tobytes()).hexdigest(),
                cell_m=cell, rows=NEST_CELLS, cols=NEST_CELLS, x_first_m=x_first, y_first_m=y_first,
                unit_m=NEST_UNIT_M, offset_m=float(offset), datum_m=R,
                min_m=offset+min(q)*NEST_UNIT_M, max_m=offset+max(q)*NEST_UNIT_M,
                note="12 x 12 km around CR1, read from the 20 m map by HTTP range requests",
                sha256=hashlib.sha256(q.tobytes()).hexdigest(), heights=encode_heights(q, NEST_CELLS))


def _composition(cache, online):
    """Lunar Prospector gamma-ray abundances on 2 degree equal-area pixels (Prettyman et al. 2006)."""
    path = pinned(cache, "lpgrs", online)
    bands, values, sigmas, bounds = [], [], [], []
    diag = [sum(9-k for k in range(i)) for i in range(9)]
    with open(path, encoding="ascii") as f:
        for index, line in enumerate(f):
            p = line.split()
            if int(p[0]) != index or len(p) != 61:
                raise ValueError("Unexpected Lunar Prospector row")
            lat0, lat1, lon0, lon1 = (float(v) for v in p[1:5])
            if not bands or bands[-1][:2] != [lat0, lat1]:
                bands.append([lat0, lat1, 0])
            bands[-1][2] += 1
            bounds.append((len(bands)-1, bands[-1][2]-1, lon0, lon1))
            w = [float(v) for v in p[7:15]]
            e = [float(p[16+diag[i]]) for i in range(8)]
            # oxides in 0.01 wt% (g/g x 1e4), K in ppm, Th in 0.01 ppm
            scale = [1e4]*6 + [1, 100]
            values.append([round(v*s) for v, s in zip(w, scale)])
            sigmas.append([round(math.sqrt(max(v, 0))*s) for v, s in zip(e, scale)])
    # The file prints cell edges to 0.1 degree; check that they are n equal cells from -180.
    for b, k, lon0, lon1 in bounds:
        n = bands[b][2]
        if abs(lon0 - (-180 + 360*k/n)) > 0.051 or abs(lon1 - (-180 + 360*(k+1)/n)) > 0.051:
            raise ValueError("Longitude cells are not regular")
    if bands[0][0] != -90 or bands[-1][1] != 90 or any(a[1] != b[0] for a, b in zip(bands, bands[1:])):
        raise ValueError("Latitude bands do not tile the sphere")
    flat = array("i", (v for row in values for v in row))
    flat_s = array("i", (v for row in sigmas for v in row))
    for arr in (flat, flat_s):
        if min(arr) < -32767 or max(arr) > 32767:
            raise ValueError("Composition out of range")
    cols = len(OXIDES)
    return dict(source="LPGRS_HIGH1_ELEM_ABUNDANCE_2DEG (Prettyman et al. 2006)", source_sha256=INPUTS["lpgrs"][2],
                fields=list(OXIDES), units=["0.01 wt%"]*6 + ["ppm", "0.01 ppm"],
                bands=bands, pixels=len(values),
                values=_pack(array("h", flat).tobytes() if sys.byteorder == "little" else _swap(flat)),
                sigma=_pack(array("h", flat_s).tobytes() if sys.byteorder == "little" else _swap(flat_s)),
                sha256=hashlib.sha256(array("h", flat).tobytes()).hexdigest())


def _swap(a):
    b = array("h", a)
    b.byteswap()
    return b.tobytes()


def _dbf(raw):
    """Read a dBASE III table (the attribute file of an Esri shapefile)."""
    import struct
    count, head, size = struct.unpack("<4xIHH", raw[:12])
    fields, p = [], 32
    while raw[p] != 0x0D:
        name = raw[p:p+11].split(b"\0")[0].decode("ascii")
        fields.append((name, raw[p+16]))
        p += 32
    rows = []
    for i in range(count):
        rec, o, row = raw[head+i*size:head+(i+1)*size], 1, {}
        if rec[:1] == b"*":
            continue
        for name, width in fields:
            row[name] = rec[o:o+width].decode("utf8").strip()
            o += width
        rows.append(row)
    return rows


TYPE_CODES = {"AA": "crater", "SF": "satellite", "LF": "astronaut", "ME": "mare", "LC": "lacus", "MO": "mons",
              "RI": "rima", "DO": "dorsum", "CA": "catena", "VA": "vallis", "SI": "sinus", "PR": "promontorium",
              "RU": "rupes", "ST": "statio", "PA": "palus", "AL": "albedo", "PL": "planitia", "OC": "oceanus"}


def _names(cache, online):
    path = pinned(cache, "iau", online)
    with zipfile.ZipFile(path) as z:
        raw = z.read("MOON_nomenclature_center_pts.dbf")
        stamp = max(i.date_time for i in z.infolist())
    rows = _dbf(raw)
    out = []
    for r in rows:
        code = r["code"]
        if code not in TYPE_CODES:
            raise ValueError(f"Unknown feature type {code}")
        fid = int(r["link"].rsplit("/", 1)[1])
        out.append([r["name"], round(float(r["center_lat"]), 4),
                    round(float(r["center_lon"]) % 360, 4), round(float(r["diameter"]), 3),
                    TYPE_CODES[code], r["origin"], fid])
    out.sort(key=lambda f: (-f[3], f[0]))
    return dict(source="IAU Gazetteer of Planetary Nomenclature, Moon centre points (USGS)",
                source_sha256=INPUTS["iau"][2], file_date="%04d-%02d-%02d" % stamp[:3],
                fields=["name", "lat", "lon_east", "diameter_km", "type", "origin", "gazetteer_id"],
                link="https://planetarynames.wr.usgs.gov/Feature/", features=out)


def prepare(cache, online=False, progress=print):
    t = time.time()
    progress("global relief (LDEM_16 V3.1, 8 pixels per degree) ...")
    rasters = dict(version=1, global_=_global_relief(cache, online))
    progress(f"  {time.time()-t:.0f} s; south polar relief, sunlight, Earth view, permanent shadow ...")
    rasters.update(_polar(cache, online))
    progress(f"  {time.time()-t:.0f} s; 20 m window around CR1 ...")
    rasters["cr1"] = _nest(cache, online)
    rasters["global"] = rasters.pop("global_")
    RASTERS.write_text(json.dumps(rasters, separators=(",", ":"), ensure_ascii=True)+"\n", encoding="ascii", newline="\n")
    progress(f"  {time.time()-t:.0f} s; names and composition ...")
    places = dict(version=1, names=_names(cache, online), composition=_composition(cache, online))
    PLACES.write_text(json.dumps(places, separators=(",", ":"), ensure_ascii=True)+"\n", encoding="ascii", newline="\n")
    progress(f"  {time.time()-t:.0f} s; wrote {RASTERS.name} ({RASTERS.stat().st_size:,} bytes) and "
             f"{PLACES.name} ({PLACES.stat().st_size:,} bytes)")


# --- sites and region statistics ---------------------------------------------------------------

def read_sites(path=SITES):
    with open(path, encoding="utf8", newline="") as f:
        rows = list(csv.DictReader(f))
    out = []
    for r in rows:
        s = dict(id=r["id"], name=r["name"], group=r["group"], status=r["status"], when=r["when"],
                 who=r["who"], summary=r["summary"], materials=r["materials"], sources=r["sources"].split(";"))
        if r["lat"]:
            s["lat"], s["lon"] = float(r["lat"]), float(r["lon"]) % 360
        if r["box_w_km"]:
            if r["box_x_km"]:
                x, y = float(r["box_x_km"])*1e3, float(r["box_y_km"])*1e3
            else:
                x, y = xy_polar(s["lat"], s["lon"])
            s["box"] = [round(x, 1), round(y, 1), float(r["box_w_km"])*1e3, float(r["box_h_km"])*1e3]
            if "lat" not in s:
                s["lat"], s["lon"] = (round(v, 5) for v in latlon_polar(x, y))
        if r["ring_feature"]:
            s["ring"] = r["ring_feature"]
        if "lat" not in s and "ring" not in s and not r["fly_feature"]:
            raise ValueError(f"Site {s['id']} has no place")
        if r["fly_feature"]:
            s["fly"] = r["fly_feature"]
        if r["spa_fraction"]:
            s["spa_fraction"] = [float(v) for v in r["spa_fraction"].split("-")]
        out.append(s)
    ids = [s["id"] for s in out]
    if len(set(ids)) != len(ids):
        raise ValueError("Duplicate site id")
    return out


class Grid:
    """Decoded polar grid with lookups in metres."""
    def __init__(self, rec):
        self.cell, self.n = rec["cell_m"], rec["rows"]
        self.unit, self.offset = rec["unit_m"], rec["offset_m"]
        self.q = decode_heights(rec["heights"], self.n, self.n)
        self.x0 = rec.get("x_first_m", -(self.n/2 - 0.5)*self.cell)
        self.y0 = rec.get("y_first_m", (self.n/2 - 0.5)*self.cell)
        self.layers = {k: decode_bytes(v["values"], self.n, self.n) for k, v in rec.get("layers", {}).items()}
        self.steps = {k: v["steps"] for k, v in rec.get("layers", {}).items()}
        if hashlib.sha256(self.q.tobytes()).hexdigest() != rec["sha256"]:
            raise ValueError("Grid digest mismatch")

    def index(self, x, y):
        c = round((x - self.x0)/self.cell)
        r = round((self.y0 - y)/self.cell)
        return r, c

    def height(self, r, c):
        return self.offset + self.unit*self.q[r*self.n+c]

    def slope_deg(self, r, c):
        if not (0 < r < self.n-1 and 0 < c < self.n-1):
            return None
        dx = (self.height(r, c+1) - self.height(r, c-1))/(2*self.cell)
        dy = (self.height(r-1, c) - self.height(r+1, c))/(2*self.cell)
        return math.degrees(math.atan(math.hypot(dx, dy)))


def region_stats(site, p240, p80):
    """Area shares inside a square region: sunlight, permanent shadow, Earth view and slope."""
    x, y, w, h = site["box"]
    out = {}
    for grid, key in ((p240, "240"), (p80, "80")):
        c0, c1 = math.ceil((x - w/2 - grid.x0)/grid.cell), math.floor((x + w/2 - grid.x0)/grid.cell)
        r0, r1 = math.ceil((grid.y0 - y - h/2)/grid.cell), math.floor((grid.y0 - y + h/2)/grid.cell)
        cells = [(r, c) for r in range(r0, r1+1) for c in range(c0, c1+1)]
        if not cells or any(not (0 < r < grid.n-1 and 0 < c < grid.n-1) for r, c in cells):
            continue
        slopes = sorted(grid.slope_deg(r, c) for r, c in cells)
        heights = [grid.height(r, c) for r, c in cells]
        s = dict(cells=len(cells), height_min_m=round(min(heights)), height_max_m=round(max(heights)),
                 slope_median_deg=round(slopes[len(slopes)//2], 1),
                 slope_under_8_pct=round(100*sum(v < 8 for v in slopes)/len(slopes), 1),
                 slope_under_15_pct=round(100*sum(v < 15 for v in slopes)/len(slopes), 1))
        if grid.layers:
            pct = {k: [100*grid.layers[k][r*grid.n+c]/grid.steps[k] for r, c in cells] for k in grid.layers}
            sun = pct["sun"]
            s.update(sunlight_mean_pct=round(sum(sun)/len(sun), 1), sunlight_max_pct=round(max(sun)),
                     sunlit_over_50_pct=round(100*sum(v > 50 for v in sun)/len(sun), 1),
                     permanent_shadow_pct=round(sum(pct["psr"])/len(sun), 1),
                     earth_mean_pct=round(sum(pct["earth"])/len(sun), 1))
        out["cell_"+key] = s
    return out


def site_payload(rasters, names):
    """Sites with region statistics; places given only by a feature name take its centre."""
    sites = read_sites()
    p240 = Grid(rasters["p240"])
    p80 = Grid(rasters["p80"])
    lookup = {f[0]: f for f in names["features"]}
    for s in sites:
        for key in ("ring", "fly"):
            if key in s and s[key] not in lookup:
                raise ValueError(f"Site {s['id']} names {s[key]!r}, which is not in the gazetteer")
        if "ring" in s:
            f = lookup[s["ring"]]
            s["ring_km"] = f[3]
        if "lat" not in s:
            f = lookup[s.get("ring") or s["fly"]]
            s["lat"], s["lon"] = f[1], f[2]
        if "box" in s:
            s["stats"] = region_stats(s, p240, p80)
    return sites


def ledger(path=ROOT/"DATA_SOURCES.md"):
    """Rows of the source ledger: source_id -> what it gave, how it was read, link."""
    out = {}
    for line in path.read_text(encoding="utf8").splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split(" | ")]
        if line.startswith("| S-") and len(cells) == 4:
            out[cells[0]] = dict(what=cells[1], read=cells[2], link=cells[3] if cells[3].startswith("https://") else "")
    return out


def site_sources(sites):
    rows = ledger()
    used = sorted({k for s in sites for k in s["sources"]})
    missing = [k for k in used if k not in rows]
    if missing:
        raise ValueError("Sources not in DATA_SOURCES.md: " + ", ".join(missing))
    return {k: rows[k] for k in used}


# --- build -------------------------------------------------------------------------------------

def _context():
    """Selected WorldSim results at CR1 shown on the site card (from the stored outputs)."""
    out = {}
    reg = json.loads((ROOT/"outputs"/"regolith.json").read_text(encoding="utf8"))
    out["regolith"] = [dict(depth_m=r["depth_m"], density_kg_m3=r["density_kg_m3"], cohesion_kpa=r["cohesion_kpa"],
                            friction_deg=r["friction_deg"]) for r in reg["column"] if r["depth_m"] in (0.0, 0.1, 0.3, 0.5, 1.0, 2.0, 3.0)]
    site = json.loads((ROOT/"outputs"/"site_cr1.json").read_text(encoding="utf8"))
    out["sunlight"] = [dict(observer_m=r["observer_m"], period=r["from_utc"][:4]+"-"+str(int(r["to_utc"][:4])-1),
                            sun_pct=r["sun_pct"], longest_dark_d=r["longest_dark_d"])
                       for r in site["dated_sun"]["rows"] if r["point"] == "p1"]
    return out


def has_evidence():
    """The two evidence files are left out of PROJECT_BUNDLE.txt, so a folder rebuilt from it has none."""
    return RASTERS.exists() and PLACES.exists()


def dataset():
    if not has_evidence():
        raise FileNotFoundError("The map evidence files are missing. Run python -m worldsim.moonmap --prepare data/nasa --fetch")
    rasters = json.loads(RASTERS.read_text(encoding="ascii"))
    places = json.loads(PLACES.read_text(encoding="ascii"))
    if rasters.get("version") != 1 or places.get("version") != 1:
        raise ValueError("Unexpected evidence version")
    sites = site_payload(rasters, places["names"])
    return dict(version=__version__, rasters=rasters, names=places["names"], composition=places["composition"],
                sites=sites, sources=site_sources(sites), context=_context(), cr1=list(CR1))


def build(out=ROOT/"outputs"):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    doc = TEMPLATE.read_text(encoding="utf8")
    doc = doc.replace("</body>", Path(__file__).with_name("viewer_links.html.in").read_text(encoding="utf8")+"</body>")
    if doc.count("__MOON_MAP__") != 1:
        raise ValueError("Missing map payload slot")
    payload = json.dumps(dataset(), allow_nan=False, ensure_ascii=True, separators=(",", ":"))
    dest = out/"Map.html"
    dest.write_text(doc.replace("__MOON_MAP__", payload.replace("<", r"\u003c")), encoding="utf8", newline="\n")
    return dest


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    cli.add_argument("--prepare", type=Path, metavar="CACHE", help="Rebuild the evidence files from the pinned inputs")
    cli.add_argument("--fetch", action="store_true", help="Download pinned inputs that are not in CACHE")
    cli.add_argument("--out", type=Path, default=ROOT/"outputs")
    args = cli.parse_args()
    if args.prepare:
        prepare(args.prepare, args.fetch)
    print(build(args.out))
