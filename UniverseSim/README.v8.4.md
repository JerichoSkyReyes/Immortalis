# Immortalis 8.4 dev

Start with **runs/Gravity.html** or **runs/Gas.html** in a modern browser. Both work offline. See **RESULTS.md** for the measured limits and **CROSSCHECK.md** for the independent engine comparisons.

- Gravity follows 262,144 equal-mass particles from z = 19 to 2 in a 160 comoving Mpc box. Replay uses a fixed random subset of 32,768 particles from 25 saved states. The Slab control selects the central 40 Mpc along the box z-axis. All particles contribute to the displayed statistics.
- Gas is a separate, deliberately smooth matter-only test. Toggle Cold matter, Gas − cold and Pressure. Pressure compares two simulated gases initialized at different sound speeds. The two viewers do not share a cosmology or initial region.
- The core archive includes the viewers, source, tests, measured diagnostics and selected numerical outputs. The optional arrays archive supplies runs/history.npz and reference/*.npz. Extract both under the same parent directory to combine the two folders. Check SHA256SUMS and ARRAYS_SHA256SUMS separately.

## Reproduce the experiment

The tested environment was Windows AMD64, Python 3.15.2, NumPy 2.5.5, SciPy 1.18.1, CAMB 2.0.5. Run the commands below in a fresh copy of the project. Some commands overwrite outputs in runs. The array archive can replace the expensive matched-resolution generation step. For crosschecks, see requirements-crosscheck.txt. The pinned pmwd source tree must be available on PYTHONPATH.

    python -m pip install -r requirements-field.txt
    python -m unittest discover -s tests -t .

### Generate matched gravity runs

    python -m validation.resolution --n 32
    python -m validation.resolution --n 64 --save
    python -m validation.resolution --n 64 --order 1 --out reference
    python -m validation.resolution --n 64 --steps 24 --out reference
    python -m validation.resolution --n 32 --steps 96 --out reference
    python -m validation.resolution --n 64 --steps 96 --out reference
    python -m validation.resolution --n 128 --steps 96 --out reference

The 128³ run needs substantial RAM and CPU time. Only 64³ at 48 steps is used for the interactive replay. The finer grids sample the same finite initial band. No new primordial modes are added.

### Compare engines, verify convergence and build the viewer

    python -m pip install -r requirements-crosscheck.txt
    python -m validation.engines
    python -m validation.forces
    python -m validation.gates
    python -m validation.replay --verify

The checks use the software and run settings documented here. Do not carry their pass flags over to another model. Changes in solver, initial conditions, scales or resolution require new comparisons. The independent packages are optional for the regular engine tests.

### Rebuild the gas pilot and its pressure control

    python -m validation.gas_run
    python -m validation.pressure
    python -m validation.gas_view

The pilot reads the local convergence summary before it runs. The control repeats the 64³ case with one different input. The gas viewer verifies both initial and final comparison data before embedding the time series.

## Output conventions

- Gravity x is comoving Mpc and v is peculiar km/s. Each endpoint NPZ stores (3, particle count). The history has a leading time dimension. The final axis preserves particle IDs. Frame scale factors are in runs/lpt2_n64_s48.json.
- Gas is an array of shape (5, 64, 64, 64) containing density divided by mean gas density, three momentum-density components and total energy density in the supercomoving units described in immortalis/gas.py. Cold particle positions and a v/H₀ are in Mpc. See runs/gas_end.npz and runs/control.npz.
- The older background solver, v8.2 linear IC exporter and v8.3 gravity scripts remain available. Historical reports and README files describe earlier runs, whose large example data live in the original releases. The current gravity and gas reports take precedence for this build.
