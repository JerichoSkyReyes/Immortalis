"""Fetch the NASA south-pole terrain the sunlight check needs (standard library only).

    python3 tools/fetch_maps.py DATA_DIR

Gets only the parts needed around Connecting Ridge from NASA's newest LOLA maps,
straight from the NASA PGDA server with HTTP range requests, and caches them as small
local files (about 0.26 GB on disk, about 0.2 GB of network). Re-running skips what is there.

  m80: LDEM_80S_80MPP_ADJ (80-90 S, 80 m, Barker et al. 2023), whole map
  m20: LDEM_80S_20MPP_ADJ (20 m, Barker et al. 2023), 40 x 40 km around the site
  m5 : ldem_87s_5mpp (87-90 S mosaic, 5 m, Barker et al. 2021), 8 x 8 km around the site
  sfs: shape-from-shading 5 m map of Connecting Ridge (Bertone et al. 2025): only the 21 MB
       elevation file is pulled out of the 2.2 GB Zenodo zip (optional; skipped on failure)
  eph: NASA JPL/NAIF files for real dated Sun positions (about 19 MB, into DATA_DIR/eph):
       de421.bsp (planet ephemeris DE421), moon_pa_de421_1900-2050.bpc (Moon orientation),
       moon_080317.tf (Moon frames). Taken from the PyPI packages skyfield-data 7.0.0 and
       lunarsky 1.0.1.post2, which carry unmodified NAIF copies, because naif.jpl.nasa.gov is
       not reachable from every network. Each file is checked against its SHA-256.
  grav: NASA's GRAIL gravity model GRGM1200L (Goossens et al. 2021, PGDA product 80), 36 MB, into
       DATA_DIR/grav, checked against its SHA-256 (used by the local-gravity step, task T22).
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from worldsim.geotiff import download_window  # noqa: E402
from worldsim.site import xy_south_polar  # noqa: E402

U = "https://pgda.gsfc.nasa.gov/data/"
SITE = (-89.4394, 222.8065)          # Connecting Ridge CR1 (S-MARCOFIGUERA-2014)
MAPS = [  # name, url, half-size of the window in metres (None = whole map)
    ("m80", U + "LOLA_20mpp/LDEM_80S_80MPP_ADJ.TIF", None),
    ("m20", U + "LOLA_20mpp/LDEM_80S_20MPP_ADJ.TIF", 20000.0),
    ("m5", U + "LOLA_5mpp/87S/ldem_87s_5mpp.tif", 4000.0),
]


SFS_ZIP = "https://zenodo.org/records/17954508/files/A3CLR22_6_Connecting_Ridge.zip?download=1"
SFS_MEMBER = "A3CLR22_6_Connecting_Ridge/A306_GLDELEV_005.tif"


class HttpFile:
    """Seekable read-only file over HTTP range requests (lets zipfile pull one member)."""

    def __init__(self, url):
        import urllib.request
        self.url, self.pos = url, 0
        with urllib.request.urlopen(urllib.request.Request(url, method="HEAD")) as r:
            self.url = r.geturl()
            self.size = int(r.headers["Content-Length"])

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else (self.pos + off if whence == 1 else self.size + off)
        return self.pos

    def read(self, n=-1):
        import urllib.request
        if n is None or n < 0:
            n = self.size - self.pos
        n = min(n, self.size - self.pos)
        if n <= 0:
            return b""
        req = urllib.request.Request(self.url, headers={"Range": f"bytes={self.pos}-{self.pos + n - 1}"})
        with urllib.request.urlopen(req, timeout=300) as r:
            data = r.read()
        if len(data) != n:
            raise IOError("server did not honour the byte range")
        self.pos += n
        return data


def fetch_sfs(d):
    """Shape-from-shading 5 m map of Connecting Ridge (Bertone et al. 2025): pulls only the
    21 MB elevation file out of the 2.2 GB Zenodo zip, then caches it as sfs_cr.f32."""
    import json
    import zipfile
    from array import array
    from worldsim.geotiff import TiffSource
    tif = os.path.join(d, "A306_GLDELEV_005.tif")
    if not os.path.exists(tif):
        with zipfile.ZipFile(HttpFile(SFS_ZIP)) as z, z.open(SFS_MEMBER) as src, open(tif + ".part", "wb") as dst:
            while True:
                block = src.read(1 << 20)
                if not block:
                    break
                dst.write(block)
        os.replace(tif + ".part", tif)
    g = TiffSource(tif).read_all()
    path = os.path.join(d, "sfs_cr.f32")
    with open(path, "wb") as fh:
        array("f", g.h).tofile(fh)
    with open(path + ".json", "w", newline="\r\n") as fh:
        json.dump({"source": SFS_ZIP + " :: " + SFS_MEMBER, "n_rows": g.n_rows, "n_cols": g.n_cols,
                   "cell_m": g.cell, "x0_m": g.x0, "y0_m": g.y0, "radius_m": g.radius}, fh, indent=1)


PYPI = "https://files.pythonhosted.org/packages/"
KERNELS = [  # file name, wheel url, member inside the wheel, SHA-256 of the file
    ("de421.bsp",
     PYPI + "bb/46/e815e37cfb1f1108d80e45ee100c8a6d9f1d5999ccf1cf14dab7be6858dc/skyfield_data-7.0.0-py2.py3-none-any.whl",
     "skyfield_data/data/de421.bsp",
     "a20a7139da04cbc462454634918e9a9ca69127044e2cc9d4f9c16e238d2deedc"),
    ("moon_pa_de421_1900-2050.bpc",
     PYPI + "b9/dc/d8a872ea19141f55b63fbaec8fa4dfb8108ec6143aae9c3b1ecddda98b89/lunarsky-1.0.1.post2-py3-none-any.whl",
     "lunarsky/data/pck/moon_pa_de421_1900-2050.bpc",
     "656f90616403d75a75f0cd6c8830fc5b44f8cb4facb5ccb8915e752b397520cf"),
    ("moon_080317.tf",
     PYPI + "b9/dc/d8a872ea19141f55b63fbaec8fa4dfb8108ec6143aae9c3b1ecddda98b89/lunarsky-1.0.1.post2-py3-none-any.whl",
     "lunarsky/data/fk/satellites/moon_080317.tf",
     "78732477b96f9863e7b0d65bcee3c22b8707ca5ed0db56d1173319cb2e8c7993"),
]


def _sha256(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def kernel_paths(d):
    """(bsp, bpc, tf) paths inside DATA_DIR/eph."""
    e = os.path.join(d, "eph")
    return tuple(os.path.join(e, k[0]) for k in KERNELS)


def fetch_kernels(d):
    """Download the three NAIF files (only the needed members of the wheels) and check SHA-256."""
    import zipfile
    e = os.path.join(d, "eph")
    os.makedirs(e, exist_ok=True)
    for name, url, member, sha in KERNELS:
        path = os.path.join(e, name)
        if os.path.exists(path) and _sha256(path) == sha:
            continue
        with zipfile.ZipFile(HttpFile(url)) as z, z.open(member) as src, open(path + ".part", "wb") as dst:
            while True:
                block = src.read(1 << 20)
                if not block:
                    break
                dst.write(block)
        got = _sha256(path + ".part")
        if got != sha:
            os.remove(path + ".part")
            raise IOError(f"{name}: SHA-256 {got} does not match the expected {sha}")
        os.replace(path + ".part", path)


def cached_map(d, name, source):
    """Check both the sidecar and the float raster before use."""
    import json
    path = os.path.join(d, name + ".f32")
    try:
        with open(path + ".json", encoding="utf8") as f:
            meta = json.load(f)
        if not isinstance(meta, dict):
            return False
        shape = meta["n_rows"], meta["n_cols"]
        return (all(type(v) is int and v > 0 for v in shape)
                and meta["source"] == source and meta["cell_m"] > 0
                and os.path.getsize(path) == 4*shape[0]*shape[1])
    except (OSError, ValueError, TypeError, KeyError):
        return False


def have_kernels(d):
    return all(os.path.isfile(path) and _sha256(path) == k[3]
               for path,k in zip(kernel_paths(d), KERNELS))


def have_gravity(d):
    from worldsim import gravity
    path = gravity.model_path(gravity.MAIN, d)
    return gravity.have(gravity.MAIN, d) and _sha256(path) == gravity.MODELS[gravity.MAIN]["sha256"]


def needed(d):
    miss = [n for n, u, _h in MAPS if not cached_map(d, n, u)]
    if not have_kernels(d):
        miss.append("eph")
    if not have_gravity(d):
        miss.append("grav")
    from worldsim import moon_love
    if not moon_love.have_table(d):
        miss.append("seis")
    return miss


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    d = argv[0]
    os.makedirs(d, exist_ok=True)
    x, y = xy_south_polar(*SITE)
    for name, url, half in MAPS:
        path = os.path.join(d, name + ".f32")
        if cached_map(d, name, url):
            print(f"{name}: present")
            continue
        print(f"{name}: fetching from NASA ({url.rsplit('/', 1)[1]}) ...", flush=True)
        if half is None:
            from worldsim.geotiff import TiffSource
            from array import array
            import json
            src = TiffSource(url)
            g = src.read_all()
            with open(path, "wb") as fh:
                array("f", g.h).tofile(fh)
            with open(path + ".json", "w", newline="\r\n") as fh:
                json.dump({"source": url, "n_rows": g.n_rows, "n_cols": g.n_cols, "cell_m": g.cell,
                           "x0_m": g.x0, "y0_m": g.y0, "radius_m": g.radius}, fh, indent=1)
        else:
            tmp = path + ".part"
            download_window(url, tmp, x, y, half)
            os.replace(tmp, path)
            os.replace(tmp + ".json", path + ".json")
        print(f"{name}: ok", flush=True)
    if not cached_map(d, "sfs_cr", SFS_ZIP + " :: " + SFS_MEMBER):
        print("sfs: fetching the 21 MB Connecting Ridge elevation file from Zenodo (Bertone et al. 2025) ...", flush=True)
        try:
            fetch_sfs(d)
            print("sfs: ok")
        except Exception as exc:   # optional extra; the main check does not need it
            print(f"sfs: skipped ({exc})")
    if not have_kernels(d):
        print("eph: fetching NASA JPL/NAIF Sun and Moon files (about 19 MB) ...", flush=True)
        fetch_kernels(d)
        print("eph: ok (SHA-256 checked)")
    if not have_gravity(d):
        from worldsim import gravity
        print("grav: fetching NASA's GRAIL gravity model GRGM1200L (36 MB) ...", flush=True)
        gravity.fetch(gravity.MAIN, d)
        print("grav: ok (SHA-256 checked)")
    from worldsim import moon_love
    if not moon_love.have_table(d):
        print("seis: fetching the VPREMOON seismic table (Garcia et al. 2011, 4 kB, from SPECFEM3D_GLOBE) ...", flush=True)
        moon_love.fetch_table(d)
        print("seis: ok (SHA-256 checked)")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
