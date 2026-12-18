"""Read windows of large tiled GeoTIFFs, including NASA's compressed cloud-optimized ones (stdlib only).

NASA PGDA's newer LOLA maps (Barker et al. 2021, 2023) are BigTIFF, 512x512 or 256x256
tiles, deflate-compressed with the floating-point predictor (TIFF predictor 3). Whole
files are 0.2-3.5 GB, but a site needs only the tiles around it, so this reader fetches
tiles on demand from a local file OR straight from an https URL using HTTP range
requests (nothing else is downloaded).

    src = TiffSource("https://pgda.gsfc.nasa.gov/data/LOLA_20mpp/LDEM_80S_80MPP_ADJ.TIF")
    grid = src.read_window_xy(x_m, y_m, half_size_m)        # -> site.TerrainGrid

Supported: classic TIFF and BigTIFF, little or big endian, strips or tiles, compression
1 (none), 5 (LZW) or 8/32946 (deflate), predictor 1, 2 (integer) or 3 (float), one band, 8-64 bit
int or float. Anything else raises ValueError instead of guessing.
"""

import math
import os
import struct
import sys
import urllib.request
import zlib
from array import array
from itertools import accumulate

_TYPES = {1: ("B", 1), 2: ("s", 1), 3: ("H", 2), 4: ("I", 4), 5: ("II", 8), 6: ("b", 1),
          7: ("B", 1), 8: ("h", 2), 9: ("i", 4), 10: ("ii", 8), 11: ("f", 4), 12: ("d", 8),
          16: ("Q", 8), 17: ("q", 8), 18: ("Q", 8)}


def lzw_decode(data):
    """TIFF LZW (MSB-first codes, 'early change' code-width switch). Returns bytes."""
    out = bytearray()
    table = [bytes([k]) for k in range(256)] + [b"", b""]
    width, bitbuf, nbits, prev = 9, 0, 0, None
    pos, n = 0, len(data)
    while True:
        while nbits < width and pos < n:
            bitbuf = (bitbuf << 8) | data[pos]
            pos += 1
            nbits += 8
        if nbits < width:
            break
        nbits -= width
        code = (bitbuf >> nbits) & ((1 << width) - 1)
        bitbuf &= (1 << nbits) - 1
        if code == 256:                      # clear
            table = table[:258]
            width, prev = 9, None
            continue
        if code == 257:                      # end of information
            break
        if prev is None:
            entry = table[code]
            out += entry
            prev = entry
            continue
        if code < len(table):
            entry = table[code]
            table.append(prev + entry[:1])
        else:                                # KwKwK case
            entry = prev + prev[:1]
            table.append(entry)
        out += entry
        prev = entry
        if len(table) + 1 >= (1 << width) and width < 12:
            width += 1
    return bytes(out)


class _Reader:
    """Byte-range access to a local file or an https URL."""

    def __init__(self, src):
        self.src = src
        self.remote = src.startswith(("http://", "https://"))
        self.fh = None if self.remote else open(src, "rb")

    def read(self, offset, length):
        if length <= 0:
            return b""
        if not self.remote:
            self.fh.seek(offset)
            return self.fh.read(length)
        req = urllib.request.Request(self.src, headers={"Range": f"bytes={offset}-{offset + length - 1}"})
        for attempt in range(4):
            try:
                with urllib.request.urlopen(req, timeout=120) as r:
                    data = r.read()
                if r.status == 200 and len(data) != length:   # server ignored Range
                    data = data[offset:offset + length]
                if len(data) == length:
                    return data
            except OSError:
                if attempt == 3:
                    raise
        raise IOError(f"short read from {self.src}")


class TiffSource:
    def __init__(self, src, radius_m=1737.4e3):
        self.r = _Reader(src)
        self.radius = radius_m
        try:
            self._parse()
        except Exception:
            self.close()      # do not leave the file open (Windows cannot delete open files)
            raise

    def _parse(self):
        head = self.r.read(0, 16)
        self.bo = {b"II": "<", b"MM": ">"}[head[:2]]
        magic = struct.unpack_from(self.bo + "H", head, 2)[0]
        if magic == 42:
            self.big = False
            ifd = struct.unpack_from(self.bo + "I", head, 4)[0]
        elif magic == 43:
            self.big = True
            ifd = struct.unpack_from(self.bo + "Q", head, 8)[0]
        else:
            raise ValueError("not a TIFF")
        self.tags = self._read_ifd(ifd)
        t = self.tags
        self.width, self.height = t[256][0], t[257][0]
        self.bits = t[258][0]
        self.compression = t.get(259, (1,))[0]
        if self.compression not in (1, 5, 8, 32946):
            raise ValueError(f"TIFF compression {self.compression} not supported (only none/LZW/deflate)")
        if t.get(277, (1,))[0] != 1:
            raise ValueError("only single-band TIFF supported")
        if t.get(284, (1,))[0] != 1 and t.get(277, (1,))[0] != 1:
            raise ValueError("planar configuration not supported")
        self.predictor = t.get(317, (1,))[0]
        fmt = t.get(339, (1,))[0]
        self.code = {(3, 32): "f", (3, 64): "d", (2, 8): "b", (2, 16): "h", (2, 32): "i",
                     (1, 8): "B", (1, 16): "H", (1, 32): "I"}[(fmt, self.bits)]
        self.bps = self.bits // 8
        if 322 in t:
            self.tw, self.th = t[322][0], t[323][0]
            self.offsets, self.counts = t[324], t[325]
        else:   # strips behave like full-width tiles
            self.tw = self.width
            self.th = t.get(278, (self.height,))[0]
            self.offsets, self.counts = t[273], t[279]
        self.across = (self.width + self.tw - 1) // self.tw
        sx, sy = t[33550][0], t[33550][1]
        if abs(sx - sy) > 1e-9 * sx:
            raise ValueError("non-square pixels")
        self.cell = sx
        tp = t[33922]
        pixel_is_point = False
        gk = t.get(34735)
        if gk:
            for q in range(gk[3]):
                key, _loc, _cnt, value = gk[4 + 4 * q: 8 + 4 * q]
                if key == 1025:
                    pixel_is_point = value == 2
        shift = 0.0 if pixel_is_point else 0.5
        # centre of pixel (0, 0)
        self.x0 = tp[3] + (shift - tp[0]) * sx
        self.y0 = tp[4] - (shift - tp[1]) * sy
        nod = t.get(42113)
        self.nodata = float(nod.strip("\0 ")) if isinstance(nod, str) and nod.strip("\0 ") else None
        self._cache = {}

    def _read_ifd(self, off):
        bo, big = self.bo, self.big
        nfmt, nsz = ("Q", 8) if big else ("H", 2)
        esz = 20 if big else 12
        n = struct.unpack(bo + nfmt, self.r.read(off, nsz))[0]
        block = self.r.read(off + nsz, n * esz)
        tags = {}
        for k in range(n):
            e = block[k * esz:(k + 1) * esz]
            if big:
                tag, typ, cnt = struct.unpack_from(bo + "HHQ", e, 0)
                val = e[12:20]
                inline = 8
            else:
                tag, typ, cnt = struct.unpack_from(bo + "HHI", e, 0)
                val = e[8:12]
                inline = 4
            if typ not in _TYPES:
                continue
            code, size = _TYPES[typ]
            total = size * cnt
            if total <= inline:
                data = val[:total]
            else:
                ptr = struct.unpack(bo + ("Q" if big else "I"), val)[0]
                data = self.r.read(ptr, total)
            if typ == 2:
                tags[tag] = data[:cnt].decode("latin-1")
            else:
                m = len(code)
                tags[tag] = struct.unpack(bo + code[0] * (cnt * m), data)
        return tags

    # --- tiles ---------------------------------------------------------------
    def _decode(self, raw, rows):
        tw, bps = self.tw, self.bps
        if self.compression in (8, 32946):
            raw = zlib.decompress(raw)
        elif self.compression == 5:
            raw = lzw_decode(raw)
        raw = raw[: tw * rows * bps]
        if self.predictor == 3:
            out = bytearray(len(raw))
            rowlen = tw * bps
            for r in range(rows):
                seg = bytes(accumulate(raw[r * rowlen:(r + 1) * rowlen], lambda a, b: (a + b) & 255))
                dst = bytearray(rowlen)
                for k in range(bps):           # byte planes, most significant first
                    dst[k::bps] = seg[k * tw:(k + 1) * tw]
                out[r * rowlen:(r + 1) * rowlen] = dst
            vals = array(self.code)
            vals.frombytes(bytes(out))
            if sys.byteorder == "little":      # planes were written big-endian
                vals.byteswap()
            return vals
        vals = array(self.code)
        vals.frombytes(raw)
        if (self.bo == ">") != (sys.byteorder == "big"):
            vals.byteswap()
        if self.predictor == 2:
            # Horizontal differences of integers wrap modulo 2**bits (TIFF 6.0, section 14).
            mask, half = (1 << self.bits) - 1, 1 << (self.bits - 1)
            signed = self.code in "bhi"
            for r in range(rows):
                s = r * tw
                run = accumulate(vals[s:s + tw], lambda a, b: (a + b) & mask)
                if signed:
                    run = (((v & mask) ^ half) - half for v in run)
                else:
                    run = (v & mask for v in run)
                vals[s:s + tw] = array(self.code, run)
        return vals

    def tile(self, ty, tx):
        key = (ty, tx)
        if key not in self._cache:
            idx = ty * self.across + tx
            rows = min(self.th, self.height - ty * self.th) if 322 not in self.tags else self.th
            raw = self.r.read(self.offsets[idx], self.counts[idx])
            self._cache[key] = self._decode(raw, rows)
        return self._cache[key]

    def read_window(self, row0, n_rows, col0, n_cols):
        """Rows/cols (0-based) clipped to the image; returns a site.TerrainGrid (NaN for nodata)."""
        from .site import TerrainGrid
        row0, col0 = max(0, row0), max(0, col0)
        n_rows = min(n_rows, self.height - row0)
        n_cols = min(n_cols, self.width - col0)
        out = array("d", bytes(8 * n_rows * n_cols))
        nan, nod = float("nan"), self.nodata
        for ty in range(row0 // self.th, (row0 + n_rows - 1) // self.th + 1):
            for tx in range(col0 // self.tw, (col0 + n_cols - 1) // self.tw + 1):
                t = self.tile(ty, tx)
                r_lo, r_hi = max(row0, ty * self.th), min(row0 + n_rows, (ty + 1) * self.th)
                c_lo, c_hi = max(col0, tx * self.tw), min(col0 + n_cols, (tx + 1) * self.tw)
                for r in range(r_lo, r_hi):
                    src = (r - ty * self.th) * self.tw + (c_lo - tx * self.tw)
                    dst = (r - row0) * n_cols + (c_lo - col0)
                    seg = t[src:src + (c_hi - c_lo)]
                    if self.code in "fd":
                        seg = array("d", (v if (v == v and v != nod and v > -1e30) else nan for v in seg))
                    else:
                        seg = array("d", seg)
                    out[dst:dst + (c_hi - c_lo)] = seg
        return TerrainGrid(out, n_rows, n_cols, self.cell, self.x0 + col0 * self.cell,
                           self.y0 - row0 * self.cell, self.radius)

    def read_window_xy(self, x_m, y_m, half_size_m):
        col = (x_m - self.x0) / self.cell
        row = (self.y0 - y_m) / self.cell
        half = int(math.ceil(half_size_m / self.cell))
        return self.read_window(int(row) - half, 2 * half + 2, int(col) - half, 2 * half + 2)

    def read_all(self):
        return self.read_window(0, self.height, 0, self.width)

    def close(self):
        if self.r.fh:
            self.r.fh.close()
            self.r.fh = None

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def __del__(self):
        try:
            self.close()
        except Exception:
            pass


def download_window(url, path, x_m, y_m, half_size_m):
    """Cache a window of a remote GeoTIFF as a small local float32 file (.f32 + .json header).

    Lets the one-click run fetch only the tiles it needs once, then work offline.
    """
    import json
    g = TiffSource(url).read_window_xy(x_m, y_m, half_size_m)
    with open(path, "wb") as fh:
        array("f", g.h).tofile(fh)
    meta = {"source": url, "n_rows": g.n_rows, "n_cols": g.n_cols, "cell_m": g.cell, "x0_m": g.x0,
            "y0_m": g.y0, "radius_m": g.radius, "centre_xy_m": [x_m, y_m], "half_size_m": half_size_m}
    with open(path + ".json", "w", newline="\r\n") as fh:
        json.dump(meta, fh, indent=1)
    return g


def load_window(path):
    """Read a window saved by download_window."""
    import json
    from .site import TerrainGrid
    with open(path + ".json") as fh:
        m = json.load(fh)
    vals = array("f")
    with open(path, "rb") as fh:
        vals.fromfile(fh, m["n_rows"] * m["n_cols"])
    return TerrainGrid(array("d", vals), m["n_rows"], m["n_cols"], m["cell_m"], m["x0_m"], m["y0_m"],
                       m["radius_m"])
