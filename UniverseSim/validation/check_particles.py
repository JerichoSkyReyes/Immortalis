"""Replay gravity exports and verify the embedded timeline and position buffers."""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import numpy as np
from immortalis.cosmology import Background
from immortalis.particles import evolve, Mesh, counts


def verify(folder):
    info = json.loads((folder/"particles.json").read_text(encoding="utf8"))
    html = (folder/"Gravity.html").read_text(encoding="utf8")
    line = next(s for s in html.splitlines() if s.startswith("const run="))
    if json.JSONDecoder().raw_decode(line[10:])[0] != info:
        raise ValueError("Embedded run metadata mismatch")
    raw = base64.b64decode(line.split("atob('",1)[1].split("'")[0],validate=True)
    record = folder/"particles.npz"
    if hashlib.sha256(record.read_bytes()).hexdigest() != info["sha256"]:
        raise ValueError("Archive checksum mismatch")
    with np.load(record, allow_pickle=False) as data:
        x,v,a = data["positions_Mpc"], data["peculiar_kms"], data["a"]
    n,L = info["n"],info["length"]
    bg = Background()
    if info["parameter_hash"] != bg.params.parameter_hash() or info["component"]!="delta_nonu":
        raise ValueError("Unexpected model")
    shape = (info["steps"]//2+1,3,n**3)
    if x.shape != shape or v.shape != shape or len(info["frames"])!=len(x) or len(a)!=len(x):
        raise ValueError("Missing snapshots")
    if not (np.isfinite(v).all() and ((x>=0)&(x<L)).all()):
        raise ValueError("Positions or velocities out of range")
    preview = np.frombuffer(raw,dtype="<u2").reshape(shape)*L/65536
    if abs(preview-x).max() > L/65536:
        raise ValueError("Preview quantization mismatch")
    for step,(scale,pos,speed) in enumerate(evolve(x[0],v[0],Mesh(n,L),bg,.05,1/3,info["steps"])):
        if step%2:
            continue
        j=step//2
        row=info["frames"][j]
        np.testing.assert_allclose(pos,x[j],atol=1e-9,rtol=0)
        np.testing.assert_allclose(speed,v[j],atol=1e-7,rtol=0)
        np.testing.assert_allclose(a[j],scale,rtol=1e-12)
        for name, expected in dict(a=scale, step=step, z=1/scale-1, age=bg.age_Gyr(scale),
                rms=counts(pos,n,L).std(), speed=np.sqrt((speed*speed).sum(0).mean())).items():
            np.testing.assert_allclose(row[name],expected,rtol=1e-9)
    print(len(x),"snapshots checked against replay and viewer. Maximum position error in Mpc",
          abs(preview-x).max())


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path,nargs="?",default=Path("gravity"))
    verify(parser.parse_args().folder)
