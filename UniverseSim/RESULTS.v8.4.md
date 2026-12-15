# Immortalis 8.4 dev | What was measured

12 December 2026 · Windows AMD64

## Gravity resolution

The largest spatial scales are the most stable. On refinement from 64³ to 128³ the final density modes changed by **0.76%** at 80–160 Mpc and **4.51%** at 20–40 Mpc. The tests do not establish precision below 20 Mpc or a converged continuum limit.

| Comoving wavelengths | 32³ vs 64³ | 64³ vs 128³ |
|---|---:|---:|
| 80–160 Mpc | 2.409% | 0.760% |
| 40–80 Mpc | 5.064% | 1.473% |
| 20–40 Mpc | 17.505% | 4.507% |

The table uses the relative L² norm of complex Fourier coefficient differences divided by the finer-run norm. Both particle and mesh counts double per axis, with 96 logarithmic steps from a = 0.05 to 1/3. Positions are deposited on the same 32³ analysis mesh. The bands in units of the fundamental wavenumber are (0,2], (2,4] and (4,8]. The input band, seed 42 and box length stay fixed. The comparison includes differences in particle sampling and grid forces. The initial 128³ attempt at 48 steps failed the 0.6-cell movement guard at 0.722 cells. The accepted 96-step run peaked at 0.374 cells.

The replay moves from 32³ particles in v8.3 to 64³, from 5 to 2.5 Mpc mesh spacing. The separate reference calculation used 2,097,152 particles on a 1.25 Mpc mesh. At fixed 64³, the periodic RMS final position difference fell from 0.00599 Mpc between 24 and 48 steps to 0.00150 Mpc between 48 and 96. All 25 full replay snapshots were reintegrated and checked. The maximum rendered coordinate quantization error was below 0.002442 Mpc.

## Second-order initialization

The initializer adds the quadratic Hessian source Σᵢ<ⱼ(HᵢᵢHⱼⱼ − Hᵢⱼ²), where H is the Hessian of the inverse Laplacian of linear density contrast. It uses the growing-mode Einstein–de Sitter coefficient 3/7. Differentiating both factors with the supplied scale-dependent linear growth gives the corresponding velocity correction. See [Li et al., 2LPT growth equations](https://iopscience.iop.org/article/10.3847/1538-4365/ad0ce7) and [pmwd source](https://github.com/eelregit/pmwd).

This treatment is exact for the tested matter-dominated growing-mode kernel. In the Planck-like run it approximates second-order growth. Higher-order scale-dependent neutrino effects and relativistic gauge conversion remain open. The input constraint k < half the base-grid Nyquist frequency prevents the quadratic products from wrapping onto lower modes. Refinement prolongs both displacement and velocity with the appropriate cell-centre shift.

Changing just the initialization from first to second order shifted final positions by 0.09486 Mpc RMS on the 64³ grid. That measures sensitivity to initialization, not an error bound. The seven dedicated tests cover single-wave cancellation, crossed waves, scaling, velocity conversion, derivative consistency, aliasing and invalid inputs.

## External checks and decision to start gas work

The controlled matter-only comparison used [pmwd](https://github.com/eelregit/pmwd) and [JaxPM](https://github.com/DifferentiableUniverseInitiative/JaxPM). pmwd independently reproduced the isolated quadratic displacement within 2.28 × 10⁻⁹ relative L². The controlled 32³ final displacement differences were 1.12 × 10⁻⁵ and 9.66 × 10⁻⁷, respectively. JaxPM's own order-2 initialization raised an error, so its comparison used shared initial conditions. The external engines did not rerun the entire cosmology. For the full 64³ box, three instantaneous forces were checked. JaxPM differed by 2.53% at the final state. Matching its gradient operator for a separate diagnostic reduced that discrepancy to 6.10 × 10⁻⁸. Full details are in CROSSCHECK.md.

The project-specific checks in validation/gates.py require improving agreement in all three bands, less than 2% difference in the longest band, decreasing timestep differences, mass and momentum checks, maximum motion below half a cell in the 96-step runs, and external checks of 2LPT, trajectories and forces. They were set for a smooth-wave pilot. All passed. They do not establish a general validation standard for structure formation.

## Adiabatic gas experiment

A separate hypothetical matter-only background uses 16% gas and 84% cold matter. The three fundamental cosine modes have amplitudes 0.07, 0.05 and 0.035 in a 160 Mpc periodic box. Both components contribute to one gravitational potential from z = 19 to 9. The gas advances the 3D Euler equations with γ = 5/3, minmod reconstruction, Rusanov fluxes, two-stage Runge–Kutta integration and gravitational kicks. The implementation checks positive density and pressure and refuses steps above a summed Courant number of 0.45. See [Martel and Shapiro on supercomoving variables](https://adsabs.harvard.edu/pdf/1998MNRAS.297..467M) and [Clawpack’s Euler reference](https://www.clawpack.org/riemann_book/html/Euler.html).

The initial sound speed at mean density is a chosen 400 km/s. The volume-mean physical sound speed decreased from 399.81 to 199.70 km/s. Gas RMS contrast increased from 0.06638 to 0.13281. Peak gas mass discrepancy was 1.11 × 10⁻¹⁶ and the maximum change in combined mean a v was 3.17 × 10⁻¹⁵ km/s. The maximum Courant number was 0.133. These figures describe this idealized test only.

Final gas fundamental-mode amplitudes changed by 0.707% from 16³ to 32³ and 0.077% from 32³ to 64³. At 32³ the 24-to-48-step difference was 0.0061%. In a separate ideal-gas shock tube, mean absolute density error against the analytic solution in the central half fell from 0.02660 at 64 cells to 0.01550 at 128 and 0.00916 at 256. Other tests cover acoustic propagation, expansion cooling, conservative fluxes, momentum cancellation and invalid states.

A matched 40 km/s control changed the final gas field by 0.001107 RMS in mean-density units. The largest absolute local change was 0.00566. Sound speed changes numerical diffusion too. The cold-particle map also has grid-aligned sampling features. The gas-minus-cold map cannot by itself identify a pressure effect. Neither calculation includes radiation, cooling, magnetic fields, galaxies, stars, or feedback.

## Evidence and provenance

- Prior handoff verified against the supplied patch. All 46 manifest entries matched and all eight original backups matched the pre-patch release. PATCH_TESTS.txt records the previous 144-case Windows patch run.
- GRAVITY_TESTS.txt records 162 passing tests. GAS_TESTS.txt records eight additional passing tests. These are separate Windows runs. The initial uniform cooling test placed particles only in one corner by using grid indices as physical distances. Correcting the test lattice to span the full box restored the homogeneous solution without relaxing its equality check.
- Chrome checks covered replay, changing the time, slab selection, trails, gas and pressure views, and narrow layouts. Source arrays and viewer endpoints were checked separately.
- Further work should test finite volume, start redshift, grid sensitivity of the pressure control and an external coupled gas benchmark before using gas on the full cosmological spectrum.
