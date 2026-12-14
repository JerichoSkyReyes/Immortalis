"""Matched lower-pressure control for the ideal gas pilot."""
import json
from pathlib import Path
import numpy as np
from .gas_run import experiment


def compare(root):
    run=json.loads((root/"gas.json").read_text())
    checks=json.loads((root/"convergence.json").read_text())
    if not checks["allow_smooth_gas"]:
        raise ValueError("Gravity did not pass pilot checks")
    control,q,x,u=experiment(64,24,40.)
    if control["background"]!=run["background"]:
        raise ValueError("Different backgrounds")
    for key in ("gas_slice","cold_slice"):
        np.testing.assert_array_equal(control["frames"][0][key],run["frames"][0][key])
    with np.load(root/"gas_end.npz") as data:
        diff=data["gas"][0]-q[0]
    diffs=np.array([np.array(h["gas_slice"])-c["gas_slice"]
                    for h,c in zip(run["frames"],control["frames"],strict=True)])
    result=dict(cs_kms=control["sound_input_kms"],diagnostics=control["diagnostics"],
                final_rms_density_difference=float(np.std(diff)),
                final_max_abs_density_difference=float(np.max(abs(diff))),
                peak_abs_slice=float(np.max(abs(diffs))),
                final_control_modes=control["frames"][-1]["gas"])
    print(result)
    (root/"pressure.json").write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf8")
    np.savez_compressed(root/"control.npz",gas=q,slice_diff=diffs)


if __name__=="__main__":
    compare(Path("runs"))
