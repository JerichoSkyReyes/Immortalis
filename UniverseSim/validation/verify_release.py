"""Offline replay of the reported decisions from the compact numerical data.

This verifies reduced measurements and their interpretation. Regenerating
initial conditions or integrating the equations again are separate checks.
The optional archive flag additionally reads six full density series.
"""
from pathlib import Path
import argparse
import hashlib
import math
import json
import numpy as np
from . import qualification, extended, volume_check, cold_volume, layer_check, refinement_split
from . import pancake_check, plane_controls, dual_check, class_check
from . import force_study, transport_isolation, recombination_check, bbn_check
from . import reionization_check
from . import igm_check
from . import ionizing_sources_check, jwst_sources, oblique, hyrec_check
from . import uv_background_check, early_view, source_fit_check, helium_fit_check
from . import early_cloud_check, early_path_check, gas_cloud_check, gas_mix_check, quasar_light_check, rate_shape_check
from . import helium_end_check, helium_spectra_check, island_size_check, photon_count_check, rate_gap_check, rate_temperature_check, small_cloud_check
from . import front_heat_check, milky_way_check, milky_way_view, satellites_check, today_check, today_view
from .ramses.interface import sha


def equivalent(a,b,where="record"):
    if isinstance(a,dict) and isinstance(b,dict):
        if a.keys()!=b.keys():
            raise ValueError(f"Keys changed at {where}")
        for name,x in a.items():
            equivalent(x,b[name],where+"/"+name)
    elif isinstance(a,list) and isinstance(b,(list,tuple)):
        if len(a)!=len(b):
            raise ValueError(f"Length changed at {where}")
        for i,(x,y) in enumerate(zip(a,b)):
            equivalent(x,y,where+"/"+str(i))
    elif isinstance(a,(int,float)) and not isinstance(a,bool):
        if (not isinstance(b,(int,float,np.number)) or isinstance(b,bool) or
            not math.isclose(a,b,abs_tol=2.e-12,rel_tol=2.e-8)):
            raise ValueError(f"Numerical mismatch at {where} ({a} vs {b})")
    elif a!=b or (type(a) is bool and type(b) not in (bool,np.bool_)):
        raise ValueError(f"Decision mismatch at {where}")


def compact(out):
    """Prove that the reduced RAMSES allocation preserved the test solution."""
    low,high=(out/"ramses"/f"{s}_32" for s in ("compact","volume"))
    a,b=(qualification.read(p.with_suffix(".json")) for p in (low,high))
    for key in ("settings","exe","times","steps","initial","transfer_sha256","diagnostics"):
        if a[key]!=b[key]:
            raise ValueError("Compact control changed "+key)
    def strip(s):
        return [line for line in s.splitlines() if not line.startswith(("ngridtot=","nparttot="))]
    if strip(a["namelist"])!=strip(b["namelist"]) or a["namelist"]==b["namelist"]:
        raise ValueError("Unexpected compact control configuration")
    if len(a["inputs"])!=12 or any(a["inputs"][k]!=v for k,v in b["inputs"].items() if k!="params.nml"):
        raise ValueError("Initial fields changed")
    fields=[k for k in b["outputs"] if "/part_" in k or "/hydro_" in k]
    if len(fields)!=10 or any(a["outputs"][k]!=b["outputs"][k] for k in fields):
        raise ValueError("Particle or hydro files changed")
    with np.load(low.with_suffix(".npz")) as x,np.load(high.with_suffix(".npz")) as y:
        if set(x.files)!=set(y.files):
            raise ValueError("Control columns changed")
        for k in x:
            np.testing.assert_array_equal(x[k],y[k])


def check(out,archives=False):
    def saved(name,value):
        equivalent(qualification.read(out/(name+".json")),value,name)
        print("Recomputed",name,flush=True)
    lab=qualification.read(out/"Immortalis.json")
    if sha(out/"Immortalis.html")!=lab["sha256"]:
        raise ValueError("Wrong replay")
    compact(out)
    with np.load(out/"transfers.npz") as f:
        saved("transfer_check",class_check.check(dict(f),out/"class"))
    saved("qualification",qualification.require_pilots(out))
    assessment=volume_check.assessment(out)
    assessment["spectral"]=volume_check.independent_solution(out)
    saved("volume_check",assessment)
    saved("extended_128",extended.assess(out,fine=False))
    saved("refinement_split",refinement_split.assess(out,out/"arrays" if archives else None))
    saved("force_study",force_study.assess(out))
    saved("transport_isolation",transport_isolation.assess())
    saved("oblique",oblique.assess())
    saved("pancake",pancake_check.assess(out))
    saved("plane_controls",plane_controls.assess(out))
    saved("layer_check",layer_check.assess(out))
    for key,expand,inc in (("dual_check",False,False),("expanding_check",True,False),
                           ("incoming_check",True,True)):
        saved(key,dual_check.summarize(out,expand,incoming=inc))
    saved("cold_volume_64",cold_volume.assess(out,levels=cold_volume.GRIDS))
    recombination_check.replay(out)
    print("Recomputed recombination_check",flush=True)
    hyrec_check.replay(out)
    print("Recomputed hyrec_check",flush=True)
    bbn_check.replay(out)
    print("Recomputed bbn_check",flush=True)
    reionization_check.replay(out)
    print("Recomputed reionization_check",flush=True)
    igm_check.replay(out)
    print("Recomputed igm_check",flush=True)
    ionizing_sources_check.replay(out)
    print("Recomputed ionizing_sources_check",flush=True)
    saved("jwst_sources",jwst_sources.assess(out))
    uv_background_check.replay(out)
    print("Recomputed uv_background_check",flush=True)
    source_fit_check.replay(out)
    print("Recomputed source_fit_check",flush=True)
    helium_fit_check.replay(out)
    print("Recomputed helium_fit_check",flush=True)
    quasar_light_check.replay(out)
    print("Recomputed quasar_light_check",flush=True)
    rate_shape_check.replay(out)
    print("Recomputed rate_shape_check",flush=True)
    gas_cloud_check.replay(out)
    print("Recomputed gas_cloud_check",flush=True)
    small_cloud_check.replay(out)
    print("Recomputed small_cloud_check",flush=True)
    early_cloud_check.replay(out)
    print("Recomputed early_cloud_check",flush=True)
    early_path_check.replay(out)
    print("Recomputed early_path_check",flush=True)
    photon_count_check.replay(out)
    print("Recomputed photon_count_check",flush=True)
    island_size_check.replay(out)
    print("Recomputed island_size_check",flush=True)
    rate_gap_check.replay(out)
    print("Recomputed rate_gap_check",flush=True)
    rate_temperature_check.replay(out)
    print("Recomputed rate_temperature_check",flush=True)
    gas_mix_check.replay(out)
    print("Recomputed gas_mix_check",flush=True)
    helium_end_check.replay(out)
    print("Recomputed helium_end_check",flush=True)
    helium_spectra_check.replay(out)
    print("Recomputed helium_spectra_check",flush=True)
    front_heat_check.replay(out)
    print("Recomputed front_heat_check",flush=True)
    early_view.replay(out)
    print("Rebuilt the early-universe files and viewer",flush=True)
    today_check.replay(out)
    print("Recomputed today_check",flush=True)
    today_view.replay(out)
    print("Rebuilt the files and viewer of the run to today",flush=True)
    milky_way_check.replay(out)
    print("Recomputed milky_way_check",flush=True)
    satellites_check.replay(out)
    print("Recomputed satellites_check",flush=True)
    milky_way_view.replay(out)
    print("Rebuilt the files and viewer of the halo up close",flush=True)
    if archives:
        for n in volume_check.GRIDS:
            for tag in ("matched","full"):
                volume_check.verify_archive(out,f"{tag}_{n}")
    print("Checks reproduced. The cold pressure experiment remains outside the validated scope.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=Path("runs"))
    cli.add_argument("--archives",action="store_true")
    args=cli.parse_args()
    check(args.out,args.archives)
