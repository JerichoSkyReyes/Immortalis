"""Build the orthographic lunar surface explorer from numerical LOLA heights.

The optional --prepare step reads the original PDS grid and verifies hashes.
The normal offline build needs only the stored, metre-rounded scientific data.
"""
import argparse
import base64
from array import array
from pathlib import Path
import json
import hashlib
import math
import sys
from . import __version__
from .constants import R_MOON_M, R_MOON_LOLA_M
from .lola_global import ROOT, stream, analyze, SOURCES

RASTER=ROOT/"evidence"/"lola_heights.json"
GLOBAL=ROOT/"evidence"/"lola_global.json"
WIDTH=1440
HEIGHT=720


def prepare(cache):
    label=analyze(cache,4)
    values=array("h")
    error=0.
    for row in stream(cache/label["raster"],HEIGHT):
        for h in row:
            q=round(h*1000)
            values.append(q)
            error=max(error,abs(h*1000-q))
    if values.itemsize!=2 or len(values)!=WIDTH*HEIGHT or error>.5:
        raise ArithmeticError("Unexpected height encoding")
    if sys.byteorder!="little":
        values.byteswap()
    raw=values.tobytes()
    encoded=dict(source=label["raster_sha256"],type="int16le",unit="metre",width=WIDTH,height=HEIGHT,
                 datum_m=R_MOON_M,maximum_rounding_m=error,sha256=hashlib.sha256(raw).hexdigest(),
                 encoded=base64.b64encode(raw).decode("ascii"))
    RASTER.write_bytes((json.dumps(encoded,separators=(",",":"))+"\n").encode("ascii"))
    return error


def pixels(record):
    raw=base64.b64decode(record["encoded"],validate=True)
    if (record["type"]!="int16le" or record["unit"]!="metre" or record["datum_m"]!=R_MOON_M
        or record["source"]!=SOURCES[4][-1] or record["width"]!=WIDTH or record["height"]!=HEIGHT
        or len(raw)!=2*WIDTH*HEIGHT or hashlib.sha256(raw).hexdigest()!=record["sha256"]
        or not 0<=record["maximum_rounding_m"]<=.5):
        raise ValueError("Invalid display grid")
    heights=array("h")
    heights.frombytes(raw)
    if sys.byteorder!="little":
        heights.byteswap()
    return heights


def cell(latitude, east):
    """Global grid, north to south. Exact boundaries assigned south and east."""
    if not -90<=latitude<=90 or not math.isfinite(east):
        raise ValueError("Invalid planetocentric coordinates")
    r=min(HEIGHT-1,math.floor((90-latitude)*4))
    c=math.floor((east%360)*4)%WIDTH
    return r*WIDTH+c


def coordinates(i):
    if type(i) is not int or not 0<=i<WIDTH*HEIGHT:
        raise ValueError("Invalid pixel index")
    r,c=divmod(i,WIDTH)
    return 90-(r+.5)/4,(c+.5)/4


def dataset():
    record=json.loads(RASTER.read_text(encoding="ascii"))
    heights=pixels(record)
    ref=json.loads(GLOBAL.read_text(encoding="utf8"))
    grids=ref["products"]
    if (grids[0]["raster_sha256"]!=record["source"] or
        any(r["raster_sha256"]!=SOURCES[r["pixels_per_degree"]][-1] for r in grids)
        or [r["pixels_per_degree"] for r in grids]!=[4,8,16]
        or max(heights)!=round(grids[0]["maximum_km"]*1000)
        or min(heights)!=round(grids[0]["minimum_km"]*1000)):
        raise ValueError("Reference data do not match the map")
    sensitivity={r["surface"]:r for r in ref["relief"] if r["core"]=="weber2011"
                 and r["crust"]=="uniform_seismic_2760" and r["thickness_km"]==40}
    return dict(grid=record,version=__version__,table=grids,sensitivity=sensitivity,
                jpl=R_MOON_M,lola=R_MOON_LOLA_M,
                high=heights.index(max(heights)),low=heights.index(min(heights)))


def build(out):
    out=Path(out)
    out.mkdir(exist_ok=True,parents=True)
    doc=Path(__file__).with_suffix(".html.in").read_text(encoding="utf8")
    doc=doc.replace("</body>", Path(__file__).with_name("viewer_links.html.in").read_text(encoding="utf8")+"</body>")
    payload=json.dumps(dataset(),allow_nan=False,ensure_ascii=True,separators=(",",":"))
    if doc.count("__MEASURED_MOON__")!=1:
        raise ValueError("Missing surface payload slot")
    dest=out/"Surface.html"
    dest.write_text(doc.replace("__MEASURED_MOON__",payload.replace("<",r"\u003c")),encoding="utf8",newline="\n")
    return dest


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--prepare",type=Path,metavar="CACHE",help="Refresh display heights from LDEM_4_FLOAT")
    cli.add_argument("--out",type=Path,default=ROOT/"outputs")
    args=cli.parse_args()
    if args.prepare:
        print("Max rounding (m)",prepare(args.prepare))
    print(build(args.out))
