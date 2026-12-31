"""Matched GRAFIC inputs and single-CPU uniform-grid RAMSES output.

A RAMSES cell centre is at (i+1/2)*dx. Here gas cell i is at i*dx, so
the RAMSES coordinate system shifts every point by +dx/2. Particle
displacements are measured from their RAMSES GRAFIC lattice centres.
The translation is undone on output. All paths in the namelist are short
and relative because the upstream reader uses fixed-length fields.
"""
from pathlib import Path
import hashlib
import json
import math
import struct
import subprocess
import numpy as np
from immortalis.gas import GAMMA, primitive


def sha(file):
    with Path(file).open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def _record(f,buf):
    marker=struct.pack("<i",len(buf))
    f.write(marker)
    f.write(buf)
    f.write(marker)


def grafic(path,header,field):
    n=field.shape[0]
    if field.shape!=(n,n,n) or not np.isfinite(field).all():
        raise ValueError("GRAFIC fields must be finite and cubic")
    with open(path,"xb") as f:
        _record(f,header)
        for plane in field.transpose(2,1,0):
            _record(f,plane.astype("<f4").tobytes())


def prepare(folder,initial,targets,courant=.5,riemann="hllc",slope=1,pressure_fix=False,*,beta=.01,compact=False):
    """Write a fresh matched run. Supports flat matter + Lambda only."""
    pos,v,gas,mesh,bg,a0,a1=initial
    n,L=mesh.n,mesh.length
    level=int(math.log2(n))
    h0=bg.params.H0
    om=bg.Omega_b+bg.Omega_cdm
    fb=bg.Omega_b/om
    if (n!=2**level or pos.shape!=(3,n**3) or v.shape!=pos.shape
        or gas.shape!=(5,n,n,n) or not 0<fb<1 or not 0<om<=1 or
        not np.isclose(bg.E(a0)**2,om/a0**3+1-om,rtol=1.e-10,atol=0)):
        raise ValueError("Expected two components on a flat matter + Lambda grid")
    if not targets or not np.all(np.diff([a0]+list(targets))>0) or targets[-1]!=a1:
        raise ValueError("Require increasing targets through the common endpoint")
    if not 0<courant<=.8 or riemann not in ("hllc","llf","hll") or slope not in (1,2):
        raise ValueError("Unsupported hydro configuration")
    if not 0<beta<1 or (not pressure_fix and beta!=.01):
        raise ValueError("Use a positive beta < 1 for pressure_fix only")
    # Uniform oct trees need sum_j (2^j)^3 octs for j=0..level-1.
    # A single serial fixed-depth run has no moving AMR boundary or
    # distributed particle copies. Test compact allocations for parity.
    ng=(n**3-1)//7
    grids=(ng*6//5 if compact else n**3//4)+10000
    particles=(n**3 if compact else 2*n**3)+5000
    folder=Path(folder)
    folder.mkdir(exist_ok=False,parents=True)
    ic=folder/"ic"
    ic.mkdir()
    header=struct.pack("<3i8f",n,n,n,L/n,0,0,0,a0,om,1-om,h0)
    d,u,p=primitive(gas)
    grafic(ic/"ic_deltab",header,d-1)
    # upstream amr/units.f90 and hydro/init_flow_fine.f90, cooling disabled
    t_over_mu=(1.6605390e-24/1.3806490e-16)*1.e10*(h0/a0)**2*(p/d)
    grafic(ic/"ic_tempb",header,t_over_mu/(1.356e-2/a0**2)-1.)
    for j,label in enumerate("xyz"):
        grafic(ic/("ic_velb"+label),header,u[j]*h0/a0)
        grafic(ic/("ic_velc"+label),header,v[j].reshape(d.shape))
        q=np.arange(n).reshape(tuple(n if i==j else 1 for i in range(3)))*L/n
        disp=(pos[j].reshape(d.shape)-q+L/2)%L-L/2
        grafic(ic/("ic_posc"+label),header,disp*(h0/100.))
    fix_clause=f"\npressure_fix=.true.\nbeta_fix={beta:.12g}" if pressure_fix else ""
    parameters=f"""&RUN_PARAMS
cosmo=.true.
pic=.true.
poisson=.true.
hydro=.true.
nrestart=0
ncontrol=1
nsubcycle=1
nstepmax=20000
/
&OUTPUT_PARAMS
noutput={len(targets)}
aout={','.join(format(a,'.16g') for a in targets)}
exact_output_time=.true.
/
&INIT_PARAMS
filetype='grafic'
initfile(1)='ic'
omega_b={bg.Omega_b:.16g}
/
&AMR_PARAMS
levelmin={level}
levelmax={level}
ngridtot={grids}
nparttot={particles}
nexpand=1
/
&HYDRO_PARAMS
gamma={GAMMA:.16g}
courant_factor={courant}
riemann='{riemann}'
slope_type={slope}{fix_clause}
/
&POISSON_PARAMS
epsilon=1.d-8
/
&COOLING_PARAMS
cooling=.false.
/
"""
    (folder/"params.nml").write_text(parameters,encoding="ascii",newline="\n")
    manifest={p.relative_to(folder).as_posix():sha(p) for p in [folder/"params.nml",*sorted(ic.iterdir())]}
    (folder/"input.json").write_text(json.dumps(manifest,indent=2),encoding="utf8")


def execute(executable,folder,timeout=14400):
    folder=Path(folder)
    exe=Path(executable).resolve(strict=True)
    with (folder/"ramses.log").open("xb") as f:
        proc=subprocess.run([str(exe),"params.nml"],cwd=folder,stdout=f,
                            stderr=subprocess.STDOUT,timeout=timeout)
    log=(folder/"ramses.log").read_text(errors="replace")
    if proc.returncode or "Run completed" not in log:
        raise RuntimeError(f"RAMSES exit {proc.returncode}\n{log[-1500:]}")
    (folder/"exe.sha256").write_text(sha(exe),encoding="ascii")



def records(path):
    """Little-endian gfortran sequential records with 32-bit byte counts."""
    raw=memoryview(Path(path).read_bytes())
    index=0
    while index<len(raw):
        if len(raw)-index<8:
            raise ValueError(f"Truncated record in {path}")
        size=struct.unpack_from("<i",raw,index)[0]
        end=index+4+size
        if (size<0 or end+4>len(raw) or struct.unpack_from("<i",raw,end)[0]!=size):
            raise ValueError(f"Invalid record in {path}")
        yield raw[index+4:end]
        index=end+4


def _number(data):
    return struct.unpack("<i",data)[0]


def _real(data,n):
    values=np.frombuffer(data,dtype="<f8")
    if len(values)!=n or not np.isfinite(values).all():
        raise ValueError("Expected finite double precision RAMSES data")
    return values


def snapshot(folder,length,strict=True):
    """Read the compiled configuration only. Reject AMR, parallel, non-3D and, if strict,
    cells whose pressure is not positive."""
    folder=Path(folder)
    ID=folder.name.split("_")[-1]
    info={}
    for line in (folder/f"info_{ID}.txt").read_text(encoding="ascii").splitlines():
        if line.startswith("ordering"):
            break
        if "=" in line:
            k,v=line.split("=")
            info[k.strip()]=float(v.strip())
    level=int(info["levelmax"])
    n=2**level
    if (info["ncpu"]!=1 or info["ndim"]!=3 or info["levelmin"]!=level or
        info["boxlen"]!=1 or not 0<info["omega_b"]<info["omega_m"]):
        raise ValueError("Unsupported snapshot geometry or components")
    fb=info["omega_b"]/info["omega_m"]
    def load(prefix):
        return list(records(folder/f"{prefix}_{ID}.out00001"))
    amr=load("amr")
    # amr/output_amr.f90. Per level the final 37 records contain three
    # grid lists, three oct centres, father, six neighbours and 3x8 flags.
    ng=(n//2)**3
    if (len(amr)!=29+level*37 or _number(amr[0])!=1 or _number(amr[1])!=3
        or _number(amr[3])!=level or _number(amr[5])!=0):
        raise ValueError("Unexpected AMR header or record layout")
    header=_real(amr[16],7)
    if not np.isclose(header[6]*100/header[4],length,rtol=2e-7,atol=0):
        raise ValueError("Input and snapshot box sizes differ")
    grid=np.stack([_real(r,ng) for r in amr[-34:-31]])*n
    index=np.rint(grid).astype(np.int64)-1
    if (np.max(abs(grid-index-1))>1e-9 or np.any(index%2) or np.any(index<0)
        or np.any(index>=n) or np.unique(np.ravel_multi_index(index//2,(n//2,)*3)).size!=ng):
        raise ValueError("Uniform oct centres are missing or duplicated")
    del amr
    hydro=load("hydro")
    if (len(hydro)!=6+level*42 or [_number(x) for x in hydro[:5]]!=[1,5,3,level,0]
        or abs(_real(hydro[5],1)[0]-GAMMA)>1e-12 or _number(hydro[-42])!=level
        or _number(hydro[-41])!=ng):
        raise ValueError("Unsupported gas header or record layout")
    w=np.empty((5,n,n,n))
    for octant in range(8):
        ix=tuple(index[j]+((octant>>j)&1) for j in range(3))
        for v in range(5):
            w[(v,)+ix]=_real(hydro[-40+octant*5+v],ng)
    del hydro
    w[0]/=fb
    w[1:4]*=length
    w[4]*=length**2/fb
    part=load("part")
    if (len(part)!=19 or [_number(x) for x in part[:3]]!=[1,3,n**3] or
        not np.allclose(_real(part[14],n**3)*n**3,1-fb,rtol=2.e-7,atol=0)):
        raise ValueError("Expected a single equal-mass cold component")
    x=np.stack([_real(r,n**3) for r in part[8:11]])
    u=np.stack([_real(r,n**3) for r in part[11:14]])*length
    if np.min(w[0])<=0 or strict and np.min(w[4])<=0:
        raise ValueError("Nonphysical gas snapshot")
    return info,(x*length-.5*length/n)%length,u,w
