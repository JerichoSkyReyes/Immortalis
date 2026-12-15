# Independent gravity checks

These are controlled numerical comparisons, not a validation of the entire cosmological model. The checks use the published [JaxPM](https://github.com/DifferentiableUniverseInitiative/JaxPM) 0.0.2 wheel and the unmodified [pmwd source](https://github.com/eelregit/pmwd/tree/0552bc0131755367574d8d51ae4fc08d6c29ecf1). The programs use double precision on the CPU. JaxPM internally constructs some wavevectors in single precision.

## Matched test problem

In validation/engines.py the initial density is a combination of four trigonometric modes in a periodic Einstein–de Sitter universe. Both 16³ and 32³ tests double a from 0.1 to 0.2. Positions are in grid units. Velocities are converted using canonical momentum a v/H₀. Each relative difference is the Euclidean norm of the vector difference divided by the external vector norm. Positions are compared as displacements from the starting lattice, removing whole-box shifts.

- pmwd independently integrates growth and computes second-order initial conditions. To isolate the quadratic displacement, the comparison subtracts Immortalis's linear term from the external total. The 32³ relative difference is 2.27 × 10⁻⁹. The full initial peculiar velocity vectors differ by 1.54 × 10⁻¹¹.
- The trajectory benchmark supplies the same full positions and momenta to both external engines. Immortalis uses 64 kick–drift–kick steps. pmwd runs its own nbody integrator with a maximum step of 0.0025 in a. For JaxPM the test drives its make_ode_fn with a separate classical RK4 loop of 32 steps. JaxPM 0.0.2 raised UnboundLocalError in dGf2a when its own order-2 initializer was tried. It is used for forces and trajectories only.
- At 32³, final relative displacement differences were 1.12 × 10⁻⁵ against pmwd and 9.66 × 10⁻⁷ against JaxPM. Final velocity differences were 3.26 × 10⁻⁶ and 3.83 × 10⁻⁵. Both programs and Immortalis are particle-mesh implementations. Errors shared by all three can survive this test.

## Full-box equal-time forces

validation/forces.py compares all 262,144 force vectors in three snapshots of the 64³ run. Positions are converted to cell units and the common cosmology-dependent prefactor is removed. These are instantaneous comparisons. The external packages did not independently evolve the full Planck-like box from z = 19.

| Step | pmwd | JaxPM as shipped | JaxPM with matched gradient in Immortalis |
|---:|---:|---:|---:|
| 0 | 2.93e-16 | 1.55e-3 | 6.15e-8 |
| 24 | 2.82e-16 | 4.59e-3 | 6.20e-8 |
| 48 | 2.79e-16 | 2.53e-2 | 6.10e-8 |

Immortalis and pmwd take a spectral gradient. JaxPM uses a fourth-order finite-difference symbol. The last column replaces the derivative on the Immortalis side for this diagnostic only. The trajectory calculations keep the original gradient. The residual difference after matching is small, but this test does not say which discrete force is closer to the continuum on a coarse grid.

See runs/engines.json and runs/forces.json for full values. To reproduce, set up the packages in requirements-crosscheck.txt and place the pinned pmwd source tree on PYTHONPATH. Run python -m validation.engines and python -m validation.forces from the project root after generating runs/history.npz. The older packages emitted deprecation and Python string escape warnings in this environment.
