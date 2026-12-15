"""Generate the offline GRAIL viewer. All numerical fits use unrounded inputs."""
import argparse
from array import array
import base64
import hashlib
import json
import math
from pathlib import Path
import sys
from zipfile import ZipFile

from . import __version__
from .grail import ROOT, EVIDENCE, SHA256, ARCHIVE, verified, read_grid, rows, replay

PATH = ROOT/"evidence"/"grail_display.json"
W,H = 720,361
VARIABLES = {"LOLA_PA_310":1000,"grain_density_310":10,
             **{f"Model{j}_thick":200 for j in range(1,5)}}


def prepare(file):
    """Keep alternate source nodes and omit the repeated eastern meridian."""
    data = {}
    with ZipFile(verified(file)) as z:
        for key,scale in VARIABLES.items():
            grid,_ = read_grid(z,key)
            small = array("h")
            error = 0.
            for row in rows(grid,2):
                for v in row:
                    q = round(v*scale)
                    small.append(q)
                    error = max(error,abs(q/scale-v))
            if small.itemsize!=2 or len(small)!=W*H or error>.50000001/scale:
                raise ArithmeticError("Display grid conversion failed")
            if sys.byteorder!="little":
                small.byteswap()
            raw = small.tobytes()
            data[key]=dict(scale=scale,rounding_max=error,sha256=hashlib.sha256(raw).hexdigest(),
                           encoded=base64.b64encode(raw).decode("ascii"))
    record=dict(source=SHA256,dtype="int16le",width=W,height=H,data=data)
    PATH.write_bytes((json.dumps(record,separators=(",",":"),allow_nan=False)+"\n").encode("ascii"))
    return {k:d["rounding_max"] for k,d in data.items()}


def decode(record):
    if (record["source"]!=SHA256 or record["dtype"]!="int16le" or record["width"]!=W
        or record["height"]!=H or set(record["data"])!=set(VARIABLES)):
        raise ValueError("Incorrect display grid source or geometry")
    fields={}
    for key,scale in VARIABLES.items():
        data=record["data"][key]
        raw=base64.b64decode(data["encoded"],validate=True)
        if (len(raw)!=W*H*2 or data["scale"]!=scale or hashlib.sha256(raw).hexdigest()!=data["sha256"]
            or not 0<=data["rounding_max"]<=.50000001/scale):
            raise ValueError("Invalid model samples")
        v=array("h")
        v.frombytes(raw)
        if sys.byteorder!="little":
            v.byteswap()
        if (min(v[:W])!=max(v[:W]) or min(v[-W:])!=max(v[-W:])
            or (key!="LOLA_PA_310" and min(v)<=0)):
            raise ValueError("Bad GRAIL pole or nonpositive material")
        fields[key]=v
    return fields


def coordinates(index):
    if type(index) is not int or not 0<=index<W*H:
        raise ValueError("Invalid map index")
    row,col=divmod(index,W)
    return 90-row/2,col/2


def index_at(latitude,east):
    if not -90<=latitude<=90 or not math.isfinite(east):
        raise ValueError("Use a finite latitude and longitude")
    return math.floor(2*(90-latitude)+.5)*W+math.floor(2*(east%360)+.5)%W


def dataset():
    replay()
    report=json.loads(EVIDENCE.read_text(encoding="utf8"))
    record=json.loads(PATH.read_text(encoding="ascii"))
    fields=decode(record)
    for j,r in report["models"].items():
        key=f"Model{j}_thick"
        a=fields[key]
        row=r["extrema"]
        if (min(a)/VARIABLES[key] < row["min"]["value_km"]-.002501 or
            max(a)/VARIABLES[key] > row["max"]["value_km"]+.002501):
            raise ValueError("Quantized values outside full model")
        r["map_min"]=a.index(min(a))
        r["map_max"]=a.index(max(a))
    return dict(map=record,ref=report,version=__version__)


def build(out):
    out=Path(out)
    out.mkdir(exist_ok=True,parents=True)
    doc=Path(__file__).with_suffix(".html.in").read_text(encoding="utf8")
    doc=doc.replace("</body>", Path(__file__).with_name("viewer_links.html.in").read_text(encoding="utf8")+"</body>")
    payload=json.dumps(dataset(),ensure_ascii=True,allow_nan=False,separators=(",",":"))
    if doc.count("__GRAIL__")!=1 or doc.count("__ARCHIVE_NOTICE__")!=1:
        raise ValueError("Missing GRAIL data slots")
    notice=(ROOT/"GRAIL_NOTICE.md").read_text(encoding="utf8")
    import html
    doc=doc.replace("__ARCHIVE_NOTICE__",html.escape(notice))
    dest=out/"Crust.html"
    dest.write_text(doc.replace("__GRAIL__",payload.replace("<",r"\u003c")),encoding="utf8",newline="\n")
    return dest


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prepare",metavar="GRAIL_ZIP",type=Path)
    p.add_argument("--out",type=Path,default=ROOT/"outputs")
    a=p.parse_args()
    if a.prepare:
        print(prepare(a.prepare))
    print(build(a.out))
