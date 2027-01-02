"""Optional CPU acceleration, used only when explicitly loaded.

Build with python -m immortalis.native PATH_TO_LIBRARY. Keep the same
compiler runtime on the search path when running simulations. The normal
NumPy implementation needs neither the library nor a C++ compiler.
"""
import argparse
import ctypes as ct
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import numpy as np
from scipy import fft
from .gas import primitive,StepLimit

DARRAY=np.ctypeslib.ndpointer(dtype=np.float64,flags=("C_CONTIGUOUS","ALIGNED"))
I,L,D=ct.c_int,ct.c_int64,ct.c_double


def build(file):
    file=Path(file).resolve()
    src=Path(__file__).with_name("accelerate.cpp")
    flags=["-std=c++17","-O3","-fopenmp","-ffp-contract=off","-shared"]
    flags+=(["-fno-use-linker-plugin"] if sys.platform=="win32" else ["-fPIC"])
    compiler=subprocess.check_output(["g++","--version"],text=True).splitlines()[0]
    subprocess.run(["g++",*flags,str(src),"-o",str(file)],check=True)
    meta=dict(compiler=compiler,flags=flags,source=hashlib.sha256(src.read_bytes()).hexdigest(),
              binary=hashlib.sha256(file.read_bytes()).hexdigest())
    file.with_suffix(".json").write_text(json.dumps(meta,indent=2),encoding="utf8")
    print(meta)


def load(file):
    """Open a library that g++ has built. Windows does not look on the search path
    for the runtime of the compiler, which the library needs."""
    file=Path(file).resolve(strict=True)
    if sys.platform=="win32" and shutil.which("g++"):
        with os.add_dll_directory(str(Path(shutil.which("g++")).parent)):
            return ct.CDLL(str(file))
    return ct.CDLL(str(file))


class Kernels:
    """C-contiguous double-precision wrappers for the optional native kernels."""
    def __init__(self,file,threads=4):
        if type(threads) is not int or not 1<=threads<=64:
            raise ValueError("Expected 1 to 64 threads")
        self.threads=threads
        file=Path(file).resolve(strict=True)
        meta=json.loads(file.with_suffix(".json").read_text(encoding="utf8"))
        if (hashlib.sha256(file.read_bytes()).hexdigest()!=meta["binary"] or
            hashlib.sha256(Path(__file__).with_name("accelerate.cpp").read_bytes()).hexdigest()!=meta["source"]):
            raise ValueError("Rebuild CPU kernels after a source or binary change")
        self.meta=meta
        self.lib=load(file)
        self.lib.imm_rhs.argtypes=[DARRAY,DARRAY,DARRAY,I,I,I,D,I,I]
        self.lib.imm_rhs.restype=D
        self.lib.imm_count.argtypes=[DARRAY,DARRAY,L,I,D]
        self.lib.imm_count.restype=None
        self.lib.imm_gather.argtypes=[DARRAY,DARRAY,DARRAY,L,I,D,I]
        self.lib.imm_gather.restype=None

    def rhs(self,q,dx,dt,limiter):
        if limiter not in ("minmod","mc"):
            raise ValueError("Use minmod or mc reconstruction")
        d,u,p=primitive(q)
        w=np.ascontiguousarray(np.concatenate([d[None],u,p[None]]),dtype=np.float64)
        out=np.zeros_like(w)
        speed=self.lib.imm_rhs(w,out,np.empty_like(w),*d.shape,dx,int(limiter=="mc"),self.threads)
        if speed<0 or not np.isfinite(speed):
            raise ValueError("Nonphysical reconstructed gas")
        cfl=dt/dx*speed
        if cfl>.45:
            raise StepLimit(f"Gas CFL {cfl:.4g} exceeds 0.45. Increase step count.")
        return out,cfl

    def gravity(self,x,q,mesh,frac):
        if q.shape!=(5,mesh.n,mesh.n,mesh.n):
            raise ValueError("Invalid gas state shape")
        return self.gravity_density(x,q[0],mesh,frac)

    def gravity_density(self,x,density,mesh,frac):
        n=mesh.n
        if (x.ndim!=2 or x.shape[0]!=3 or not x.shape[1] or not np.isrealobj(x)
            or not np.isfinite(x).all() or not np.isfinite(mesh.length) or mesh.length<=0
            or density.shape!=(n,n,n) or not 0<frac<1):
            raise ValueError("Invalid particle or mesh data")
        x=np.ascontiguousarray(x%mesh.length,dtype=np.float64)
        count=x.shape[1]
        scale=n/mesh.length
        if not np.isfinite(scale) or np.max(x)*scale>n+1:
            raise ValueError("Particle scale outside the mesh")
        dm=np.zeros((n,)*3)
        self.lib.imm_count(x,dm,count,n,scale)
        dm*=n**3/count
        dk=fft.rfftn((1-frac)*dm+frac*density-1,workers=self.threads)
        grid=np.empty((3,n,n,n))
        for i,k in enumerate(mesh.kernel):
            grid[i]=fft.irfftn(k[...,:n//2+1]*dk,s=dm.shape,workers=self.threads)
        result=np.empty_like(x)
        self.lib.imm_gather(x,grid,result,count,n,scale,self.threads)
        return result,grid


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("library",type=Path)
    build(p.parse_args().library)
