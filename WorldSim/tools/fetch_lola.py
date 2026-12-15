"""Download LOLA south-pole height grids from the PDS Geosciences Node (standard library only).

    python3 tools/fetch_lola.py DATA_DIR [ldem_85s_20m ldem_80s_80m ldem_875s_5m]

Default: the 20 m (0.46 GB, 85-90 S) and 80 m (0.12 GB, 80-90 S) LOLA grids plus NASA PGDA's
cleaned 5 m Connecting Ridge map (41 MB), which is what tools/site_validation.py needs. ldem_875s_5m is 1.84 GB. Files already present with the
size their label promises are skipped. Source: LRO-L-LOLA-4-GDR-V1.0, product V2.0 (2017).
"""
import os
import re
import sys
import urllib.request

BASE = "https://pds-geosciences.wustl.edu/lro/lro-l-lola-3-rdr-v1/lrolol_1xxx/data/lola_gdr/polar/img/"
DEFAULT = ["ldem_85s_20m", "ldem_80s_80m", "pgda_site01_surf"]
# NASA PGDA cleaned 5 m map of the Connecting Ridge site (Barker et al. 2021), 41 MB GeoTIFF.
PGDA = {"pgda_site01_surf": "https://pgda.gsfc.nasa.gov/data/LOLA_5mpp/Site01/Site01_final_adj_5mpp_surf.tif"}


def expected_bytes(lbl_text):
    rec = int(re.search(r"RECORD_BYTES\s*=\s*(\d+)", lbl_text).group(1))
    n = int(re.search(r"FILE_RECORDS\s*=\s*(\d+)", lbl_text).group(1))
    return rec * n


def fetch(url, path):
    tmp = path + ".part"
    with urllib.request.urlopen(url) as r, open(tmp, "wb") as fh:
        while True:
            block = r.read(1 << 20)
            if not block:
                break
            fh.write(block)
    os.replace(tmp, path)


def needed(out, names=None):
    """Names from the default set whose files are missing in folder out."""
    miss = []
    for name in names or DEFAULT:
        f = PGDA[name].rsplit("/", 1)[1] if name in PGDA else name + ".img"
        if not os.path.exists(os.path.join(out, f)):
            miss.append(name)
    return miss


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    out = argv[0]
    names = argv[1:] or DEFAULT
    os.makedirs(out, exist_ok=True)
    for name in names:
        if name in PGDA:
            path = os.path.join(out, PGDA[name].rsplit("/", 1)[1])
            with urllib.request.urlopen(urllib.request.Request(PGDA[name], method="HEAD")) as r:
                want = int(r.headers.get("Content-Length", "0"))
            if os.path.exists(path) and want and os.path.getsize(path) == want:
                print(f"{name}: present ({want} bytes)")
                continue
            print(f"{name}: downloading {want / 1e6:.0f} MB ...", flush=True)
            fetch(PGDA[name], path)
            if want and os.path.getsize(path) != want:
                raise SystemExit(f"{name}: got {os.path.getsize(path)} bytes, server says {want}")
            print(f"{name}: ok")
            continue
        lbl = os.path.join(out, name + ".lbl")
        img = os.path.join(out, name + ".img")
        if not os.path.exists(lbl):
            fetch(BASE + name + ".lbl", lbl)
        with open(lbl, errors="replace") as fh:
            want = expected_bytes(fh.read())
        if os.path.exists(img) and os.path.getsize(img) == want:
            print(f"{name}: present ({want} bytes)")
            continue
        print(f"{name}: downloading {want / 1e9:.2f} GB ...", flush=True)
        fetch(BASE + name + ".img", img)
        got = os.path.getsize(img)
        if got != want:
            raise SystemExit(f"{name}: got {got} bytes, label says {want}")
        print(f"{name}: ok")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
