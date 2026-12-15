"""Pull Diviner measured temperatures around one south-polar point (task T19).

    python3 tools/fetch_diviner_pcp.py OUT.json [LAT LON_E] [HALF_BINS]

NASA PDS product: LRO Diviner Polar Cumulative Products (S-WILLIAMS-2019-PCP), bolometric
brightness temperature in 240 m bins x 3.75 deg of subsolar longitude, split into southern
summer (subsolar latitude < 0) and winter, all nadir data 2009-07-05 to 2019-02-17.
192 files of 0.18-0.19 GB each; only the rows near the point are read, by HTTP range
requests (binary search on the sorted x column), about 1-2 MB in all.

Rows: x, y (polar stereographic, normalised by 1737.4 km, x = rho sin(lon), y = rho cos(lon),
same as LOLA), bin-centre longitude and latitude, Tbol (K). Empty bins are absent.
Default point: Connecting Ridge CR1 (89.4394 S, 222.8065 E), the 3 x 3 bins around it.
"""
import json
import math
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

BASE = ("https://pds-geosciences.wustl.edu/lro/urn-nasa-pds-lro_diviner_derived1/"
        "data_derived_pcp/diurnal/slon/pols/")
ROW_BYTES = 59
R_KM = 1737.4
BIN = 0.240 / R_KM                     # 240 m in normalised units
CR1 = (-89.4394, 222.8065)
SEASONS = ("sum", "win")


def file_names():
    return ["pcp_avg_tbol_pols_%s_slon%02d_240.tab" % (s, k) for s in SEASONS for k in range(1, 97)]


def _get(url, a=None, b=None, method="GET"):
    headers = {"Range": "bytes=%d-%d" % (a, b)} if a is not None else {}
    for attempt in range(8):
        try:
            req = urllib.request.Request(url, headers=headers, method=method)
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read() if method == "GET" else int(r.headers["Content-Length"])
        except Exception:
            time.sleep(2 + 2 * attempt)
    raise IOError("request failed: %s" % url)


def _rows(url, k, n):
    """Rows k..k+n-1 (0-based, after the one header row)."""
    raw = _get(url, (k + 1) * ROW_BYTES, (k + 1 + n) * ROW_BYTES - 1)
    out = []
    for i in range(len(raw) // ROW_BYTES):
        out.append(tuple(float(v) for v in raw[i * ROW_BYTES:(i + 1) * ROW_BYTES].decode("ascii").split(",")))
    return out


def _first_row_x_at_least(url, n_rows, x_min):
    lo, hi = 0, n_rows
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if _rows(url, mid, 1)[0][0] < x_min:
            lo = mid + 1
        else:
            hi = mid
    k = max(lo - 1, 0)
    while k > 0 and _rows(url, k, 1)[0][0] >= x_min:
        k -= 1
    while _rows(url, k, 1)[0][0] < x_min:
        k += 1
    return k


def extract(name, x, y, half):
    url = BASE + name
    n_rows = _get(url, method="HEAD") // ROW_BYTES - 1
    k = _first_row_x_at_least(url, n_rows, x - half)
    out = []
    while k < n_rows:
        rows = _rows(url, k, 3000)
        k += len(rows)
        if not rows:
            break
        done = False
        for r in rows:
            if r[0] > x + half:
                done = True
                break
            if abs(r[1] - y) <= half:
                out.append(r)
        if done:
            break
    return out


def target_xy(lat, lon):
    rho = 2.0 * math.tan(math.radians(90.0 + lat) / 2.0)
    return rho * math.sin(math.radians(lon)), rho * math.cos(math.radians(lon))


def run(out_path, lat=CR1[0], lon=CR1[1], half_bins=1, threads=4):
    x, y = target_xy(lat, lon)
    half = (half_bins + 0.6) * BIN
    names = file_names()
    t0 = time.time()
    with ThreadPoolExecutor(threads) as ex:
        rows = dict(zip(names, ex.map(lambda nm: extract(nm, x, y, half), names)))
    out = {"source": "S-WILLIAMS-2019-PCP", "base_url": BASE, "lat": lat, "lon_e": lon,
           "target_xy": [x, y], "bin": BIN, "half_bins": half_bins,
           "fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "seconds": round(time.time() - t0, 1), "rows": rows}
    with open(out_path, "w", newline="\r\n") as fh:
        json.dump(out, fh)
    return out


def bins_by_cell(pcp):
    """{(bx, by): {"sum": {slon: tbol}, "win": {...}}} with bin indices = round(x / BIN)."""
    cells = {}
    for name, rows in pcp["rows"].items():
        season = "sum" if "_sum_" in name else "win"
        slon = int(name.split("_slon")[1][:2])
        for r in rows:
            key = (round(r[0] / pcp["bin"]), round(r[1] / pcp["bin"]))
            cells.setdefault(key, {"sum": {}, "win": {}})[season][slon] = r[4]
    return cells


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(2)
    a = sys.argv[1:]
    lat, lon = (float(a[1]), float(a[2])) if len(a) >= 3 else CR1
    hb = int(a[3]) if len(a) >= 4 else 1
    res = run(a[0], lat, lon, hb)
    print("rows per file:", sorted({len(v) for v in res["rows"].values()}), "in", res["seconds"], "s")
