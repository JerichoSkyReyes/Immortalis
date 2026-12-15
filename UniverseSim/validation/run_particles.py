"""Build a small deterministic particle run and measured convergence diagnostics."""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import numpy as np
import camb
from immortalis.constants import value
from immortalis.cosmology import Background, SOLVER_VERSION
from immortalis.field import wavenumbers, linear_growth, draw
from immortalis.particles import Mesh, counts, evolve, initial
from tests.test_particles import plane


def export(out, seed):
    bg = Background()
    n, length, steps = 32, 160., 48
    mesh = Mesh(n,length)
    k = wavenumbers(n,length)
    (_,p,f), (_,p9,_) = linear_growth(k,length,[19,9],component="delta_nonu")
    # Keep the initial perturbations well below the mesh Nyquist frequency.
    mask = k < 0.5*np.pi*n/length
    delta = draw(p*mask,length,seed)
    a0, end = 1/20, 1/3
    x0,v0 = initial(delta,f,length,bg,a0)
    def trajectory(num, stop=end):
        return evolve(x0,v0,mesh,bg,a0,stop,num)
    def last(num, stop=end):
        for _,x,_ in trajectory(num,stop):
            pass
        return x
    def distance(x,y):
        d = (x-y+length/2)%length-length/2
        return float(np.sqrt((d*d).sum(0).mean()))
    frames, snapshots, velocities = [], [], []
    err_mass, err_momentum, jump = 0.,0.,0.
    previous = x0
    for i,(a,x,v) in enumerate(trajectory(steps)):
        rho = counts(x,n,length)
        err_mass = max(err_mass,abs(rho.mean()-1))
        err_momentum = max(err_momentum,np.linalg.norm(a*v.mean(1)-a0*v0.mean(1)))
        dx = (x-previous+length/2)%length-length/2
        jump = max(jump,np.linalg.norm(dx,axis=0).max()/(length/n))
        previous = x
        if not i%2:
            snapshots.append(x)
            velocities.append(v)
            frames.append(dict(step=i,a=float(a),z=float(1/a-1),
                               age=bg.age_Gyr(a), rms=float(rho.std()),
                               speed=float(np.sqrt((v*v).sum(0).mean()))))
    # Absolute spatial errors in comoving Mpc on identical IDs, at fixed grid.
    e1,e2 = distance(last(12),last(24)),distance(last(24),snapshots[-1])
    # Compare the longest resolved modes to the same phases linearly advanced.
    # Deposit both particle sets so the same sampling window acts on each.
    predicted,_ = initial(draw(p9*mask,length,seed),1.,length,bg,.1)
    reference = np.fft.fftn(counts(predicted,n,length)-1)
    measured = np.fft.fftn(counts(last(24,.1),n,length)-1)
    low = (k>0)&(k<2.01*2*np.pi/length)
    residual = np.linalg.norm((measured-reference)[low])/np.linalg.norm(reference[low])
    errors = {str(size):float(plane(size,32)) for size in (8,16,32)}
    check = dict(mass_fraction_error_max=float(err_mass), mean_av_drift_kms=float(err_momentum),
                 max_step_in_cells=float(jump), position_rms_12_24_Mpc=e1, position_rms_24_48_Mpc=e2,
                 eds_wave_relative_l2=errors, z9_low_mode_relative_l2=float(residual),
                 initial_aH_over_ck_min=a0*bg.H_km_s_Mpc(a0)/(value("c")/1000*(2*np.pi/length)))
    print(json.dumps(check,indent=2))
    if not (err_mass<1e-12 and err_momentum<1e-10 and jump<.5 and e2<e1 and
            errors["32"]<errors["16"]<errors["8"] and np.isfinite(velocities).all()):
        raise ArithmeticError("Particle diagnostics failed. Inspect run before exporting.")
    out.mkdir(exist_ok=True,parents=True)
    record = out/"particles.npz"
    np.savez_compressed(record, positions_Mpc=snapshots, peculiar_kms=velocities,
                        a=[r["a"] for r in frames])
    info = dict(n=n,length=length,seed=seed,fit=bg.params.name,parameter_hash=bg.params.parameter_hash(),
                solver=SOLVER_VERSION,camb=camb.__version__,numpy=np.__version__,
                component="delta_nonu",steps=steps,ic_cut_inverse_Mpc=np.pi*n/(2*length),
                diagnostics=check,frames=frames,sha256=hashlib.sha256(record.read_bytes()).hexdigest())
    (out/"particles.json").write_text(json.dumps(info,indent=2,allow_nan=False),encoding="utf8")
    render(out)


def render(out):
    info = json.loads((out/"particles.json").read_text(encoding="utf8"))
    record = out/"particles.npz"
    if hashlib.sha256(record.read_bytes()).hexdigest() != info["sha256"]:
        raise ValueError("Particle archive checksum mismatch")
    with np.load(record,allow_pickle=False) as data:
        pos = data["positions_Mpc"]
        packed = np.floor(pos*(65536/info["length"])).astype("<u2")
    comparison = out/"refinement.json"
    refinement = ""
    if comparison.exists():
        measured = json.loads(comparison.read_text(encoding="utf8"))
        if measured.get("run_sha256") == info["sha256"]:
            r = measured["step_48"]
            refinement = (f"At redshift 2, doubling the mesh and particle count per axis "
                          f"changed the density modes by {100*r['0..2']:.1f}% at wavelengths "
                          f"80–160 Mpc and {100*r['4..8']:.1f}% at 20–40 Mpc. "
                          "These relative differences measure sensitivity to resolution.")
    template = Path(__file__).with_name("particles.html.in").read_text(encoding="utf8")
    html = template.replace("__RESOLUTION__",refinement).replace("__RUN__",json.dumps(info)).replace(
        "__POSITIONS__",base64.b64encode(packed.tobytes()).decode("ascii"))
    (out/"Gravity.html").write_text(html,encoding="utf8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("gravity"))
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--render-only", action="store_true")
    args = parser.parse_args()
    if not 0 <= args.seed < 2**53:
        parser.error("Provide a nonnegative, JS-safe integer seed")
    if args.render_only:
        render(args.out)
    else:
        export(args.out,args.seed)
