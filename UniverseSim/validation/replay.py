"""Validate and render a deterministic, fixed-ID subsample of the gravity run."""
import argparse
import base64
import json
from pathlib import Path
import numpy as np
from immortalis.particles import counts, Mesh, evolve
from immortalis.cosmology import Background
from .resolution import L,START,END,seed_fields,start_particles


def render(out, verify=False):
    bg = Background()
    info = json.loads((out/"lpt2_n64_s48.json").read_text())
    if info["parameter_hash"] != bg.params.parameter_hash():
        raise ValueError("Wrong fit")
    with np.load(out/"history.npz") as data:
        x,v = data["x"],data["v"]
    if x.shape != (25,3,64**3) or v.shape!=x.shape or len(info["frames"])!=25:
        raise ValueError("Wrong trajectory dimensions")
    if verify:
        x0,v0=start_particles(seed_fields(bg,info["seed"],2),64)
        for i,(a,y,w) in enumerate(evolve(x0,v0,Mesh(64,L),bg,START,END,48)):
            if i%2:
                continue
            j=i//2
            np.testing.assert_allclose(y,x[j],rtol=0,atol=1e-8)
            np.testing.assert_allclose(w,v[j],rtol=0,atol=1e-6)
            for key,expected in dict(a=a,step=i,age=bg.age_Gyr(a),z=1/a-1,
                    rms=counts(y,64,L).std(),speed=np.sqrt((w*w).sum(0).mean())).items():
                np.testing.assert_allclose(info["frames"][j][key],expected,rtol=1e-9)
        print("Replay matched all 25 saved states")
    ids=np.random.Generator(np.random.PCG64(84)).choice(64**3,32768,replace=False)
    preview=x[:,:,ids]
    packed=np.floor(preview*65536/L).astype("<u2")
    info["shown"]=len(ids)
    results=json.loads((out/"convergence.json").read_text())
    info["diagnostics"]=dict(mass_fraction_error_max=info["mass_error_saved"],
        mean_av_drift_kms=info["bulk_av_drift"],position_rms_24_48_Mpc=results["step_rms_Mpc_24_48"])
    bands=results["spatial_64_128"]
    limits=(f"At 96 time steps, doubling the mesh and particles per axis from 64 to 128 "
            f"changed the final Fourier modes by {bands[0]:.2%} at wavelengths 80–160 Mpc "
            f"and {bands[2]:.2%} at 20–40 Mpc. This viewer shows the 48-step run. "
            "Independent engine checks used smooth test waves in a separate matter-only cosmology.")
    html=Path(__file__).with_name("view84.html.in").read_text(encoding="utf8")
    html=html.replace("__RESOLUTION__",limits).replace("__RUN__",json.dumps(info,allow_nan=False))
    html=html.replace("__POSITIONS__",base64.b64encode(packed.tobytes()).decode("ascii"))
    (out/"Gravity.html").write_text(html,encoding="utf8")
    raw=base64.b64decode(html.split("bytes=atob('")[1].split("'")[0],validate=True)
    diff=abs(np.frombuffer(raw,dtype="<u2").reshape(preview.shape)*L/65536-preview).max()
    if diff>L/65536:
        raise ValueError("Viewer error outside quantization limit")
    print("Maximum coordinate quantization error in Mpc",diff)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=Path("runs"))
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    render(args.out,args.verify)
