"""Tests for worldsim.geotiff: compressed / tiled / BigTIFF reading (T10, 2026-12-13).

Files are written by a small encoder below (the inverse of each decoding step), so
every case has an exact expected answer.
"""
import math
import os
import struct
import tempfile
import unittest
import zlib
from array import array

from worldsim.geotiff import TiffSource, lzw_decode, download_window, load_window


def lzw_encode(data):
    """TIFF LZW encoder (MSB-first, early change) for tests."""
    out, bitbuf, nbits = bytearray(), 0, 0
    width = 9

    def emit(code):
        nonlocal bitbuf, nbits
        bitbuf = (bitbuf << width) | code
        nbits += width
        while nbits >= 8:
            nbits -= 8
            out.append((bitbuf >> nbits) & 255)
        bitbuf &= (1 << nbits) - 1
    table = {bytes([k]): k for k in range(256)}
    nxt = 258
    emit(256)
    w = b""
    for c in data:
        wc = w + bytes([c])
        if wc in table:
            w = wc
            continue
        emit(table[w])
        table[wc] = nxt
        nxt += 1
        if nxt >= (1 << width) and width < 12:   # libtiff encoder: grow when free_ent > maxcode
            width += 1
        if nxt >= 4094:
            emit(256)
            table = {bytes([k]): k for k in range(256)}
            nxt, width = 258, 9
        w = bytes([c])
    if w:
        emit(table[w])
    emit(257)
    if nbits:
        out.append((bitbuf << (8 - nbits)) & 255)
    return bytes(out)


def encode_tile(vals, tw, th, predictor, compression):
    a = array("f", vals)
    if predictor == 3:
        be = array("f", a)
        if struct.pack("=f", 1.0) != struct.pack(">f", 1.0):
            be.byteswap()
        raw = be.tobytes()
        out = bytearray()
        for r in range(th):
            row = raw[r * tw * 4:(r + 1) * tw * 4]
            planes = b"".join(row[k::4] for k in range(4))
            diff = bytearray(len(planes))
            prev = 0
            for k, b in enumerate(planes):
                diff[k] = (b - prev) & 255
                prev = b
            out += diff
        raw = bytes(out)
    else:
        raw = a.tobytes()          # test machines are little-endian; header says II
    if compression == 8:
        return zlib.compress(raw)
    if compression == 5:
        return lzw_encode(raw)
    return raw


def write_tiff(path, w, h, vals, cell, tie_x, tie_y, tile=(4, 4), predictor=3, compression=8, big=False):
    tw, th = tile
    across, down = (w + tw - 1) // tw, (h + th - 1) // th
    chunks = []
    for ty in range(down):
        for tx in range(across):
            buf = []
            for r in range(th):
                for c in range(tw):
                    row, col = ty * th + r, tx * tw + c
                    buf.append(vals[row * w + col] if row < h and col < w else 0.0)
            chunks.append(encode_tile(buf, tw, th, predictor, compression))
    ent = [(256, 4, [w]), (257, 4, [h]), (258, 3, [32]), (259, 3, [compression]), (277, 3, [1]),
           (317, 3, [predictor]), (322, 3, [tw]), (323, 3, [th]), (324, 16 if big else 4, [0] * len(chunks)),
           (325, 16 if big else 4, [len(c) for c in chunks]), (339, 3, [3]),
           (33550, 12, [cell, cell, 0.0]), (33922, 12, [0.0, 0.0, 0.0, tie_x, tie_y, 0.0])]
    code = {3: "H", 4: "I", 12: "d", 16: "Q"}
    size = {3: 2, 4: 4, 12: 8, 16: 8}
    esz, inline = (20, 8) if big else (12, 4)
    hdr = 16 if big else 8
    ifd_len = (8 if big else 2) + esz * len(ent) + (8 if big else 4)
    extra_off = hdr + ifd_len
    extra = bytearray()
    places = []
    for tag, typ, v in ent:
        n = size[typ] * len(v)
        if n > inline:
            places.append(extra_off + len(extra))
            extra += b"\0" * n
        else:
            places.append(None)
    data_off = extra_off + len(extra)
    offs, pos = [], data_off
    for c in chunks:
        offs.append(pos)
        pos += len(c)
    body = bytearray()
    for (tag, typ, v), place in zip(ent, places):
        if tag == 324:
            v = offs
        raw = struct.pack("<" + code[typ] * len(v), *v)
        if place is None:
            body += struct.pack("<HHQ" if big else "<HHI", tag, typ, len(v)) + raw.ljust(inline, b"\0")
        else:
            extra[place - extra_off:place - extra_off + len(raw)] = raw
            body += struct.pack("<HHQQ" if big else "<HHII", tag, typ, len(v), place)
    with open(path, "wb") as fh:
        if big:
            fh.write(b"II" + struct.pack("<HHHQ", 43, 8, 0, hdr))
            fh.write(struct.pack("<Q", len(ent)) + body + struct.pack("<Q", 0))
        else:
            fh.write(b"II" + struct.pack("<HI", 42, hdr))
            fh.write(struct.pack("<H", len(ent)) + body + struct.pack("<I", 0))
        fh.write(bytes(extra))
        for c in chunks:
            fh.write(c)


W, H = 11, 9
VALS = [1950.0 + 0.37 * k - 0.001 * k * k for k in range(W * H)]


class TestTiffSource(unittest.TestCase):
    def _check(self, **kw):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "t.tif")
            write_tiff(p, W, H, VALS, 5.0, -100.0, 200.0, **kw)
            g = TiffSource(p).read_all()
        self.assertEqual((g.n_rows, g.n_cols, g.cell), (H, W, 5.0))
        self.assertEqual((g.x0, g.y0), (-97.5, 197.5))
        for k in range(W * H):
            self.assertAlmostEqual(g.h[k], VALS[k], places=3)

    def test_deflate_float_predictor(self):
        self._check(predictor=3, compression=8)

    def test_lzw_float_predictor(self):
        self._check(predictor=3, compression=5)

    def test_bigtiff_deflate(self):
        self._check(predictor=3, compression=8, big=True)

    def test_uncompressed_no_predictor(self):
        self._check(predictor=1, compression=1)

    def test_window_matches_full(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "t.tif")
            write_tiff(p, W, H, VALS, 5.0, -100.0, 200.0)
            # Close the file before the temp folder is removed: Windows refuses to delete open files.
            with TiffSource(p) as src:
                full = src.read_all()
                win = src.read_window(2, 5, 3, 6)
        for i in range(5):
            for j in range(6):
                self.assertEqual(win.height(i, j), full.height(i + 2, j + 3))
                self.assertEqual((win.x(j), win.y(i)), (full.x(j + 3), full.y(i + 2)))

    def test_window_cache_round_trip(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "t.tif")
            write_tiff(p, W, H, VALS, 5.0, -100.0, 200.0)
            g = download_window(p, os.path.join(d, "w.f32"), -70.0, 180.0, 10.0)
            g2 = load_window(os.path.join(d, "w.f32"))
        self.assertEqual((g.n_rows, g.n_cols, g.x0, g.y0), (g2.n_rows, g2.n_cols, g2.x0, g2.y0))
        for a, b in zip(g.h, g2.h):
            self.assertAlmostEqual(a, b, places=3)

    def test_lzw_round_trip_long(self):
        data = bytes((k * 7 + (k // 300)) & 255 for k in range(20000))
        self.assertEqual(lzw_decode(lzw_encode(data)), data)

    def test_rejects_unknown_compression(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "t.tif")
            write_tiff(p, W, H, VALS, 5.0, 0.0, 0.0, compression=1, predictor=1)
            with open(p, "rb") as fh:
                raw = bytearray(fh.read())
            # patch compression tag value 1 -> 50000 (Zstandard, not in the stdlib)
            i = raw.find(struct.pack("<HHI", 259, 3, 1))
            raw[i + 8:i + 10] = struct.pack("<H", 50000)
            with open(p, "wb") as fh:
                fh.write(raw)
            with self.assertRaises(ValueError):
                TiffSource(p)

    def test_integer_predictor_wraps(self):
        # NASA's illumination maps store int16 with horizontal differencing, whose sums wrap.
        for code, bits, row in (("h", 16, [-32767, 32000, -5, 0, 17000, -17000]),
                                ("B", 8, [250, 3, 255, 0, 128, 7])):
            mask = (1 << bits) - 1
            diffs = [row[0] & mask] + [(b - a) & mask for a, b in zip(row, row[1:])]
            raw = array(code.upper() if code == "h" else code, diffs).tobytes()
            src = TiffSource.__new__(TiffSource)
            src.tw, src.bps, src.bits, src.code = len(row), bits // 8, bits, code
            src.compression, src.predictor, src.bo = 8, 2, "<"
            self.assertEqual(list(src._decode(zlib.compress(raw), 1)), row)


if __name__ == "__main__":
    unittest.main()
