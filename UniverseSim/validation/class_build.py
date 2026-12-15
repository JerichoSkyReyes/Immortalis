"""Build the optional CLASS command-line crosscheck with GNU C and C++.

Use an unmodified 3.4.5 tree at the pinned commit. Run the resulting
executable from the source root so the relative external data paths work.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from .upstream import verify
from pathlib import Path
import re
import subprocess
import sys

REV="9c8c7f6fa9db61d82859cd381b62ecfd360eb554"
REPO="https://github.com/lesgourg/class_public"


def build(root):
    root=Path(root).resolve()
    verify("class",root,REV)
    d=root/"cross_build"
    d.mkdir(exist_ok=True)
    make=(root/"Makefile").read_text(encoding="utf8")
    groups=re.findall(r"^(?:TOOLS|SOURCE|EXTERNAL|OUTPUT|CLASS)\s*\+?=\s*(.*)$",make,re.M)
    objects=[t for line in groups for t in line.split() if t.endswith((".o",".opp"))]
    dirs=["tools","source","main"]+["external/"+k for k in
           ("RecfastCLASS","heating","HyRec2020","Halofit","HMcode")]
    sources={f.stem:f.relative_to(root) for name in dirs for f in (root/name).glob("*.c")}
    flags=["-O2","-DHYREC","-Iinclude"]+["-I"+k for k in dirs[3:]]
    cxx=["-std=gnu++11","-D_USE_MATH_DEFINES","-fpermissive","-Wno-write-strings"]
    win=["-fno-use-linker-plugin","-Wl,--stack,67108864"] if sys.platform=="win32" else []
    def call(cmd):
        p=subprocess.run(cmd,cwd=root,capture_output=True,text=True,errors="replace")
        if p.returncode:
            raise RuntimeError(f"{cmd}\n{p.stderr[-2400:]}")
        return p.stdout
    def compile_one(obj):
        file=sources[Path(obj).stem]
        command=["g++",*cxx] if obj.endswith(".opp") else ["gcc","-std=gnu17"]
        call([*command,*flags,"-c",str(file),"-o",str(d/obj)])
        return str(d/obj)
    with ThreadPoolExecutor(max_workers=4) as pool:
        names=list(pool.map(compile_one,objects))
    exe=d/("class.exe" if sys.platform=="win32" else "class")
    call(["g++",*win,*names,"-o",str(exe),"-lm"])
    meta=dict(revision=REV,compiler=call(["g++","--version"]).splitlines()[0],
              cxx=cxx,flags=flags+win,sha256=hashlib.sha256(exe.read_bytes()).hexdigest(),
              sources={str(sources[Path(t).stem]):hashlib.sha256(
                  (root/sources[Path(t).stem]).read_bytes()).hexdigest() for t in objects})
    (d/"build.json").write_text(json.dumps(meta,indent=2),encoding="utf8")
    print("Built",exe.name,meta["sha256"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    build(p.parse_args().source)
