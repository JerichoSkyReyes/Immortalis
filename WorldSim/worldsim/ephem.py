"""Dated Sun direction in the Moon's own frame from JPL/NAIF kernels (standard library only).

Replaces the mean-motion Sun of site.py for dated work (task T10b).

Kernels (public NASA/JPL products; tools/fetch_maps.py gets them from PyPI packages that
ship them unchanged, because the JPL/NAIF hosts may be blocked):
  de421.bsp                   JPL planetary/lunar ephemeris DE421 (SPK, Chebyshev type 2)
  moon_pa_de421_1900-2050.bpc Moon principal-axis orientation consistent with DE421 (binary PCK)
  moon_080317.tf              fixed rotation MOON_PA_DE421 -> MOON_ME_DE421 (frames kernel)
LOLA maps use MOON_ME_DE421 (mean Earth / polar axis), so the Sun vector returned here is
in the same frame as the terrain.

Time: ephemeris time ET = TDB seconds past J2000 (2000-01-01 12:00 TDB). UTC differs from
TDB by 69.184 s since 2017 (37 leap seconds + 32.184 s); `utc_to_et` uses that fixed offset,
which is exact until a new leap second is announced and good to 0.002 s otherwise.

Corrections applied: one-way light time to the Sun (about 8.3 min). Not applied: stellar
aberration (at most about 20 arcsec, 1.7% of the Sun's radius).
"""

import datetime
import math
import re
import struct

AU_KM = 149597870.7
C_KM_S = 299792.458
J2000 = datetime.datetime(2000, 1, 1, 12, 0, 0)
TDB_MINUS_UTC_S = 69.184     # 37 leap seconds + 32.184 s (TT-TAI); valid since 2017-01-01


def utc_to_et(dt):
    return (dt - J2000).total_seconds() + TDB_MINUS_UTC_S


def et_to_utc(et):
    return J2000 + datetime.timedelta(seconds=et - TDB_MINUS_UTC_S)


class _DAF:
    """Minimal NAIF DAF reader (SPK and binary PCK share it)."""

    def __init__(self, path):
        with open(path, "rb") as fh:
            self.raw = fh.read()
        rec = self.raw[:1024]
        fmt = rec[88:96]
        self.bo = "<" if fmt == b"LTL-IEEE" else ">"
        self.nd, self.ni = struct.unpack_from(self.bo + "ii", rec, 8)
        fward = struct.unpack_from(self.bo + "i", rec, 76)[0]
        ss = self.nd + (self.ni + 1) // 2
        self.summaries = []
        r = fward
        while r:
            off = (r - 1) * 1024
            nxt, _prev, nsum = struct.unpack_from(self.bo + "ddd", self.raw, off)
            for k in range(int(nsum)):
                base = off + 24 + k * ss * 8
                dvals = struct.unpack_from(self.bo + "d" * self.nd, self.raw, base)
                ivals = struct.unpack_from(self.bo + "i" * self.ni, self.raw, base + self.nd * 8)
                self.summaries.append((dvals, ivals))
            r = int(nxt)

    def doubles(self, start_word, count):
        """Words are 1-based 8-byte addresses."""
        return struct.unpack_from(self.bo + "d" * count, self.raw, (start_word - 1) * 8)


class _ChebSegment:
    """SPK type 2/3 or PCK type 2: fixed-length records of Chebyshev coefficients."""

    def __init__(self, daf, begin, end, seg_type, ncomp):
        self.daf = daf
        init, intlen, rsize, n = daf.doubles(end - 3, 4)
        self.init, self.intlen, self.rsize, self.n = init, intlen, int(rsize), int(n)
        self.begin = begin
        self.ncoef = (self.rsize - 2) // (ncomp * (2 if seg_type == 3 else 1))
        self.ncomp = ncomp
        self._cache = {}

    def _record(self, k):
        if k not in self._cache:
            if len(self._cache) > 64:
                self._cache.clear()
            self._cache[k] = self.daf.doubles(self.begin + k * self.rsize, self.rsize)
        return self._cache[k]

    def evaluate(self, et):
        k = int((et - self.init) // self.intlen)
        k = min(max(k, 0), self.n - 1)
        rec = self._record(k)
        mid, radius = rec[0], rec[1]
        s = (et - mid) / radius
        nc = self.ncoef
        # Chebyshev polynomials T0..T(nc-1) at s
        t = [1.0, s]
        for m in range(2, nc):
            t.append(2.0 * s * t[-1] - t[-2])
        out = []
        for c in range(self.ncomp):
            co = rec[2 + c * nc: 2 + (c + 1) * nc]
            out.append(sum(a * b for a, b in zip(co, t)))
        return out


class SPK:
    def __init__(self, path):
        self.daf = _DAF(path)
        if self.daf.nd != 2 or self.daf.ni != 6:
            raise ValueError("not an SPK file")
        self.segments = {}
        for (et0, et1), (target, center, _frame, stype, begin, end) in self.daf.summaries:
            if stype not in (2, 3):
                continue
            self.segments.setdefault((target, center), []).append(
                (et0, et1, _ChebSegment(self.daf, begin, end, stype, 3)))

    def position(self, target, center, et):
        """km, J2000 frame, for a pair stored directly in the file."""
        for et0, et1, seg in self.segments[(target, center)]:
            if et0 <= et <= et1:
                return seg.evaluate(et)
        raise ValueError(f"time outside the ephemeris for {target} wrt {center}")


class MoonPCK:
    def __init__(self, path):
        self.daf = _DAF(path)
        if self.daf.nd != 2 or self.daf.ni != 5:
            raise ValueError("not a binary PCK file")
        self.segments = []
        for (et0, et1), (_body, _frame, ptype, begin, end) in self.daf.summaries:
            if ptype != 2:
                raise ValueError(f"PCK type {ptype} not supported")
            self.segments.append((et0, et1, _ChebSegment(self.daf, begin, end, 2, 3)))

    def euler(self, et):
        for et0, et1, seg in self.segments:
            if et0 <= et <= et1:
                return seg.evaluate(et)
        raise ValueError("time outside the Moon orientation file")


def _rot(angle, axis):
    """Frame-rotation matrix [angle]_axis (SPICE convention), as rows."""
    c, s = math.cos(angle), math.sin(angle)
    if axis == 1:
        return ((1, 0, 0), (0, c, s), (0, -s, c))
    if axis == 2:
        return ((c, 0, -s), (0, 1, 0), (s, 0, c))
    return ((c, s, 0), (-s, c, 0), (0, 0, 1))


def _mm(a, b):
    return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)) for i in range(3))


def _mv(a, v):
    return tuple(sum(a[i][k] * v[k] for k in range(3)) for i in range(3))


def _read_tk_angles(tf_path, frame_id):
    with open(tf_path, errors="replace") as fh:
        text = fh.read()

    def val(key):
        m = re.search(rf"{key}\s*=\s*\(([^)]*)\)", text)
        return [float(x) for x in m.group(1).replace(",", " ").split()]
    ang = val(f"TKFRAME_{frame_id}_ANGLES")
    axes = [int(a) for a in val(f"TKFRAME_{frame_id}_AXES")]
    units = re.search(rf"TKFRAME_{frame_id}_UNITS\s*=\s*'(\w+)'", text).group(1).upper()
    scale = {"ARCSECONDS": math.pi / 648000.0, "DEGREES": math.pi / 180.0, "RADIANS": 1.0}[units]
    return [a * scale for a in ang], axes


class SunInMoonFrame:
    """Unit vector from the Moon's centre to the Sun, in MOON_ME_DE421, at a given ET."""

    def __init__(self, bsp, bpc, tf):
        self.spk = SPK(bsp)
        self.pck = MoonPCK(bpc)
        ang, axes = _read_tk_angles(tf, 31007)
        # SPICE TK frames: [a1]_ax1 [a2]_ax2 [a3]_ax3 maps vectors from the TK frame (ME) to
        # its RELATIVE frame (PA); we need PA -> ME, its transpose. Checked against CSPICE
        # pxform (the untransposed matrix is off by 208 arcsec).
        m = _rot(ang[0], axes[0])
        m = _mm(m, _rot(ang[1], axes[1]))
        me_to_pa = _mm(m, _rot(ang[2], axes[2]))
        self.pa_to_me = tuple(tuple(me_to_pa[j][i] for j in range(3)) for i in range(3))

    def moon_ssb(self, et):
        emb = self.spk.position(3, 0, et)
        moon = self.spk.position(301, 3, et)
        return [a + b for a, b in zip(emb, moon)]

    def sun_j2000(self, et):
        """Moon-to-Sun vector (km, J2000), with one-way light-time correction."""
        moon = self.moon_ssb(et)
        lt = 0.0
        for _ in range(2):
            sun = self.spk.position(10, 0, et - lt)
            v = [s - m for s, m in zip(sun, moon)]
            lt = math.sqrt(sum(c * c for c in v)) / C_KM_S
        return v

    def j2000_to_me(self, et):
        phi, theta, psi = self.pck.euler(et)
        # SPICE PCK type 2 for the Moon: J2000 -> PA = [psi]_3 [theta]_1 [phi]_3
        to_pa = _mm(_mm(_rot(psi, 3), _rot(theta, 1)), _rot(phi, 3))
        return _mm(self.pa_to_me, to_pa)

    def sun_vector(self, et):
        v = _mv(self.j2000_to_me(et), self.sun_j2000(et))
        n = math.sqrt(sum(c * c for c in v))
        return tuple(c / n for c in v), n

    def subsolar_latlon(self, et):
        (x, y, z), _ = self.sun_vector(et)
        return math.degrees(math.asin(z)), math.degrees(math.atan2(y, x)) % 360.0
