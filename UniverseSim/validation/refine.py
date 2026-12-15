"""Matched-phase refinement. Double particles and mesh per side, keep the box and modes."""
import json
import argparse
from pathlib import Path
import numpy as np
from immortalis.cosmology import Background
from immortalis.field import wavenumbers, draw, linear_growth
from immortalis.particles import Mesh, initial, evolve, counts


def refine_grid(grid, length):
    """Spectral zero padding, including offset between the two cell centre grids."""
    n = len(grid)
    h = length/n
    q = 2*np.pi*np.fft.fftfreq(n,d=h)
    # Fine q_j=(j+1/2)h/2, coarse q_j=(j+1/2)h. Shift origin by -h/4.
    shift = np.exp(-.25j*h*(q[:,None,None]+q[None,:,None]+q[None,None,:]))
    modes = np.fft.fftn(grid)
    modes[n//2,:,:] = modes[:,n//2,:] = modes[:,:,n//2] = 0
    out = np.zeros((2*n,)*3,complex)
    idx = np.rint(np.fft.fftfreq(n)*n).astype(int)
    out[np.ix_(idx,idx,idx)] = 8*modes*shift
    return np.fft.ifftn(out).real


def compare(folder):
    info = json.loads((folder/"particles.json").read_text(encoding="utf8"))
    n, L = info["n"], info["length"]
    with np.load(folder/"particles.npz",allow_pickle=False) as data:
        a = data["a"]
        x = data["positions_Mpc"]
        v = data["peculiar_kms"]
    bg = Background()
    k = wavenumbers(n,L)
    _, power, growth = next(linear_growth(k,L,[19,9],component="delta_nonu"))
    delta = draw(power*(k<info["ic_cut_inverse_Mpc"]),L,info["seed"])
    x0, v0 = initial(delta,growth,L,bg,a[0])
    np.testing.assert_allclose(x0,x[0],atol=1e-9)
    np.testing.assert_allclose(v0,v[0],atol=1e-7)
    q = (np.indices((n,n,n))+.5)*L/n
    fine = (np.indices((2*n,)*3)+.5)*L/(2*n)
    psi = (x0.reshape(q.shape)-q+L/2)%L-L/2
    xf = ((fine+np.stack([refine_grid(c,L) for c in psi]))%L).reshape(3,-1)
    vf = np.stack([refine_grid(c,L) for c in v0.reshape(q.shape)]).reshape(3,-1)
    # Compare both using the identical coarse analysis grid (CIC assignment).
    def modes(pos):
        return np.fft.fftn(counts(pos,n,L)/pos.shape[1])
    out = {"run_sha256":info["sha256"]}
    for i,(_,pos,vel) in enumerate(evolve(xf,vf,Mesh(2*n,L),bg,a[0],a[-1],info["steps"])):
        if i not in (0,info["steps"]):
            continue
        coarse = modes(x[0 if i==0 else -1])
        fine_modes = modes(pos)
        errors = {}
        for lo,hi in [(0,2),(2,4),(4,8)]:
            select = (k>lo*2*np.pi/L)&(k<=hi*2*np.pi/L)
            errors[f"{lo}..{hi}"] = float(np.linalg.norm((coarse-fine_modes)[select]) /
                                          np.linalg.norm(fine_modes[select]))
        out[f"step_{i}"] = errors
    text = json.dumps(out,indent=2,allow_nan=False)
    print(text)
    (folder/"refinement.json").write_text(text, encoding="utf8")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=Path("gravity"))
    compare(parser.parse_args().folder)
