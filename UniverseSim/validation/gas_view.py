"""Render the coupled gas data after checking the saved final snapshot."""
from pathlib import Path
import json
import numpy as np
from immortalis.particles import counts
from immortalis.gas import primitive


def build(root):
    info=json.loads((root/"gas.json").read_text())
    frames=info["frames"]
    if len(frames)!=25 or info["n"]!=64 or info["steps"]!=24:
        raise ValueError("Viewer expects the 64-cubed, 24-step pilot")
    with np.load(root/"gas_end.npz",allow_pickle=False) as data:
        gas,u,p=primitive(data["gas"])
        cold=counts(data["dm_x_Mpc"],64,info["length"])
    np.testing.assert_array_equal(gas[:,:,0],frames[-1]["gas_slice"])
    np.testing.assert_array_equal(cold[:,:,0],frames[-1]["cold_slice"])
    np.testing.assert_allclose(np.std(gas),frames[-1]["rms"],rtol=1e-12)
    with np.load(root/"control.npz",allow_pickle=False) as data:
        diff=data["slice_diff"]
        np.testing.assert_array_equal(diff[0],0)
        np.testing.assert_allclose(diff[-1],gas[:,:,0]-data["gas"][0,:,:,0],atol=1e-12)
        if np.max(abs(diff))>.006:
            raise ValueError("Review pressure color scale")
        for frame,values in zip(frames,diff,strict=True):
            frame["pressure"]=values.tolist()
    template=Path(__file__).with_name("gas_view.html.in").read_text(encoding="utf8")
    (root/"Gas.html").write_text(template.replace("__FRAMES__",json.dumps(frames,allow_nan=False)),encoding="utf8")


if __name__=="__main__":
    build(Path("runs"))
