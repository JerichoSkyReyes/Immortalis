"""Build 3D RAMSES 2026.05 with GNU Fortran, without make.

Serial by default. --mpi builds it for several processes with the compiler wrapper mpif90,
which the run of one halo in validation/milky_way_check.py needs to finish in hours.

The Fortran solver sources are read from the upstream tree. Two textual
metadata writers normally generated with shell scripts are emitted here.
A fresh build directory is recommended for each revision or compiler.
"""
from pathlib import Path
import argparse
import re
import subprocess
import sys
import platform
import datetime
import hashlib
import json
from ..upstream import verify
from concurrent.futures import ThreadPoolExecutor

REV="7050a55b57a71ab85d7cae0710254c80aaaa403e"
REPO="https://github.com/ramses-organisation/ramses"
FLAGS="-O2 -ffree-line-length-none -fimplicit-none -cpp -DNVECTOR=32 -DNDIM=3 -DNPRE=8 -DNENER=0 -DNVAR=5 -DNHYDRO=5 -DSOLVERhydro -DWITHOUTMPI -fallow-argument-mismatch".split()
# keys of cells in 128 bits, for more than 18 levels of mesh
MPI=[f for f in FLAGS if f!="-DWITHOUTMPI"]+["-DQUADHILBERT"]

def run(cmd,cwd):
    proc=subprocess.run(cmd,cwd=cwd,capture_output=True,text=True,errors="replace")
    if proc.returncode:
        raise RuntimeError(f"{cmd}\n{proc.stdout}\n{proc.stderr}")
    return proc.stdout+proc.stderr

def build(root,out,mpi=False):
    fortran,flags=("mpif90",MPI) if mpi else ("gfortran",FLAGS)
    root,out=root.resolve(),out.resolve()
    verify("ramses",root,REV)
    out.mkdir(parents=True,exist_ok=True)
    mf=(root/"bin"/"Makefile").read_text(encoding="utf8")
    compiler=run([fortran,"--version"],out).splitlines()[0]
    for tag,text in (("makefile",mf),("patch","No physics patches")):
        s=f"subroutine output_{tag}(filename)\ncharacter(len=80)::filename\ninteger::lun\n"
        s+="open(newunit=lun,file=trim(filename),form='formatted')\n"
        s+=''.join("write(lun,'(A)') '"+line.replace("'","''")+"'\n" for line in text.splitlines())
        s+=f"close(lun)\nend subroutine output_{tag}\n"
        (out/f"write_{tag}.f90").write_text(s,encoding="utf8")
    objects={}
    for kind in ("MODOBJ","AMROBJ","HYDROOBJ","PMOBJ","POISSONOBJ"):
        rows=re.findall(r"^"+kind+r"\s*\+?=\s*(.*)$",mf.replace("\\\n"," "),re.M)
        objects[kind]=[name[:-2] for r in rows for name in r.split() if name.endswith('.o')]
    sources={p.stem:p for d in ['io','amr','poisson','pm','hydro'] for p in (root/d).glob('*.f90')}
    sources.update({f"write_{tag}":out/f"write_{tag}.f90" for tag in ["makefile","patch"]})
    def compile_one(name):
        f=sources[name]
        obj=out/(name+".o")
        opts=list(flags)
        if name=="write_gitinfo":
            info=dict(BUILDDATE=str(datetime.date.today()),BUILDCOMMAND=fortran+" "+" ".join(flags),
                      PATCH="",GITREPO=REPO,GITBRANCH="2026.05",GITHASH=REV)
            opts.extend([f"-D{k}='{v}'" for k,v in info.items()])
        # Rebuild even if a previous object has a newer mtime than its source.
        feedback=run([fortran,*opts,"-c",str(f),"-o",obj.name],out)
        if feedback: print(feedback,flush=True)
        return obj.name
    objs=[]
    for name in objects["MODOBJ"]:
        objs.append(compile_one(name))
    print(len(objs),"modules prepared",flush=True)
    rest=sum([objects[k] for k in ("AMROBJ","HYDROOBJ","PMOBJ","POISSONOBJ")],[])+["ramses"]
    with ThreadPoolExecutor(max_workers=4) as pool:
        objs.extend(pool.map(compile_one,rest))
    opt=["-fno-use-linker-plugin","-Wl,--stack,67108864"] if sys.platform=="win32" else []
    exe="ramses3d.exe" if sys.platform=="win32" else "ramses3d"
    print(run([fortran,*opt,*objs,"-o",exe],out))
    meta=dict(revision=REV,compiler=compiler,flags=flags+opt,platform=platform.platform(),
              sha256=hashlib.sha256((out/exe).read_bytes()).hexdigest(),
              sources={name[:-2]:hashlib.sha256(sources[name[:-2]].read_bytes()).hexdigest() for name in objs})
    (out/"build.json").write_text(json.dumps(meta,indent=2),encoding="utf8")
    print("Built",exe,compiler,meta["sha256"])

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--mpi",action="store_true",help="for several processes")
    args=p.parse_args()
    build(args.source,args.out,args.mpi)
