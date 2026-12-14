"""Compare independent CLASS species density transfers and growth with CAMB."""
import argparse
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import numpy as np
from scipy.interpolate import CubicSpline
from immortalis.components import redshifts,validate_table,transfer_table,sample_waves
from immortalis.parameters import get_parameters
from .qualification import write,read
from .class_build import REV
from .ramses.interface import sha


def configuration(tab):
    p=get_parameters()
    # Match the ultrarelativistic energy density split adopted by CAMB.
    temp=(4/11)**(1/3)*(p.N_eff-float(tab["n_massless"]))**.25
    return f"""output = dTk
root = cross_build/compare
overwrite_root = yes
gauge = synchronous
format = class
headers = yes
H0 = {p.H0}
T_cmb = {p.T_cmb_K}
omega_b = {p.omega_b}
omega_cdm = {p.omega_cdm}
N_ur = {float(tab["n_massless"])}
N_ncdm = 1
m_ncdm = {p.sum_m_nu_eV}
T_ncdm = {temp}
YHe = {float(tab["helium"])}
tau_reio = {p.tau_reio}
A_s = {math.exp(p.ln10As)/1.e10}
n_s = {p.n_s}
k_pivot = 0.05
P_k_max_1/Mpc = 0.7
k_per_decade_for_pk = 120
k_per_decade_for_bao = 180
z_pk = {','.join(str(t) for t in redshifts(tab["z"],float(tab["gap"])))}
"""


def execute(root,tab,out):
    root=Path(root).resolve()
    d=root/"cross_build"
    exe=d/("class.exe" if sys.platform=="win32" else "class")
    build=read(d/"build.json")
    if build["revision"]!=REV or sha(exe)!=build["sha256"]:
        raise ValueError("Wrong CLASS revision or executable")
    config=configuration(tab)
    ini=d/"compare.ini"
    ini.write_text(config,encoding="ascii")
    proc=subprocess.run([str(exe),"cross_build/compare.ini"],cwd=root,capture_output=True,
                         text=True,errors="replace",timeout=600)
    if proc.returncode or "Error" in proc.stdout:
        raise RuntimeError(proc.stdout[-1800:]+"\n"+proc.stderr[-1200:])
    out.mkdir(exist_ok=True,parents=True)
    shutil.copyfile(ini,out/"compare.ini")
    shutil.copyfile(d/"build.json",out/"build.json")
    (out/"class.log").write_text(proc.stdout+"\n"+proc.stderr,encoding="utf8")
    for i in range(1,len(redshifts(tab["z"],float(tab["gap"])))+1):
        shutil.copyfile(d/f"compare_z{i}_tk.dat",out/f"z{i}_tk.dat")



def check(tab,out):
    """Read CLASS text outputs, recover P from |T|² times primordial power."""
    p=get_parameters()
    if (out/"compare.ini").read_text(encoding="ascii")!=configuration(tab):
        raise ValueError("CLASS inputs differ from the transfer table")
    if read(out/"build.json")["revision"]!=REV:
        raise ValueError("Unexpected CLASS revision")
    zlist=tab["z"]
    gap=float(tab["gap"])
    k=tab["k"]
    primordial=2*np.pi**2/k**3*(math.exp(p.ln10As)/1e10)*(k/.05)**(p.n_s-1)
    samples={}
    for i,z in enumerate(redshifts(zlist,gap),1):
        f=out/f"z{i}_tk.dat"
        with f.open(encoding="ascii") as stream:
            header=[stream.readline() for _ in range(9)]
        if "3:d_b " not in header[-1] or "4:d_cdm " not in header[-1] or not np.isclose(
            float(header[0].split("z=")[-1]),z,rtol=1.e-5,atol=1.e-6):
            raise ValueError(f"Unexpected CLASS output {f}")
        x,db,dc=np.loadtxt(f,usecols=(0,2,3),unpack=True)
        logk=np.log(x*p.h)
        if np.any(db*dc<=0):
            raise ValueError("CLASS sign mismatch")
        samples[z]=dict()
        for name,transfer in (("delta_cdm",dc),("delta_baryon",db)):
            logt=CubicSpline(logk,np.log(abs(transfer)),extrapolate=False)(np.log(k))
            values=primordial*np.exp(2*logt)
            if not np.isfinite(values).all():
                raise ValueError("Nonfinite or out-of-range CLASS result")
            samples[z][name]=values
    result=dict(closure=validate_table(tab),by_z={})
    for i,z in enumerate(zlist):
        row={}
        for name in ("delta_cdm","delta_baryon"):
            power=samples[z][name]
            earlier=samples[(1+z)*math.exp(gap)-1][name]
            later=samples[(1+z)*math.exp(-gap)-1][name]
            growth=np.log(later/earlier)/(4*gap)
            relpower=tab[name][i]/power-1
            relgrowth=tab[name+"_growth"][i]/growth-1
            relative_gauge=tab[name+"_newtonian"][i]/tab[name+"_growth"][i]-1
            row[name]=dict(max_power=float(abs(relpower).max()),
                           max_growth=float(abs(relgrowth).max()),
                           rms_power=float(np.mean(relpower**2)**.5),
                           max_newtonian_difference=float(abs(relative_gauge).max()))
        result["by_z"][str(int(z))]=row
    result["agreement"]=all(
        s["max_power"]<.01 and s["max_growth"]<.01
        for row in result["by_z"].values() for s in row.values())
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--class-root",type=Path,help="Run CLASS, else use saved CLASS data")
    p.add_argument("--out",type=Path,default=Path("runs"))
    p.add_argument("--camb",action="store_true",help="Regenerate CAMB inputs")
    args=p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    if args.camb:
        np.savez_compressed(args.out/"transfers.npz",**transfer_table(sample_waves()))
    with np.load(args.out/"transfers.npz",allow_pickle=False) as saved:
        tab=dict(saved)
    folder=args.out/"class"
    if args.class_root:
        execute(args.class_root,tab,folder)
    result=check(tab,folder)
    write(args.out/"transfer_check.json",result)
    print(result["by_z"]["19"],"agreement",result["agreement"])
    if not result["agreement"]:
        raise SystemExit("Cross-code discrepancy outside the experiment bounds")
