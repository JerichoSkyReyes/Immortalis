# Which part of refinement changes the answer?

At 20–40 comoving Mpc, **the larger change in final gas density came from refining the mesh** in all three matched seeds. Increasing the particle count alone also changed the result. Neither these controls nor the measurement corrections below change the original [acceptance decision](RESULTS.md). The short band still fails.

## Separating the two changes

The original 64³ → 128³ comparison increased both the number of particles and the number of grid cells by a factor of eight. An intermediate run for each seed lets us separate those changes along one path. All three runs for a seed share the 160 Mpc volume, phases, band limit, second-order initialization, matter-plus-Λ expansion, initial 400 km/s sound speed, duration and numerical method. The particle samples come from the same displacement and velocity fields. The denser sampling keeps the total cold mass fixed.

| Run | Cells | Cold particles | Cell width (comoving Mpc) |
|---|---:|---:|---:|
| A, original coarse | 64³ | 262,144 | 2.50 |
| B, added control | 64³ | 2,097,152 | 2.50 |
| C, original fine | 128³ | 2,097,152 | 1.25 |

Each run requested 192 steps and saved 25 frames of diagnostics. Adaptive bisection can raise the accepted count. The columns below give changes in **gas density at redshift 2** for the 20–40 Mpc band. They use the same norm of C as denominator.

| Seed | A to B, particles | B to C, mesh | A to C, both | Accepted steps A / B / C |
|---|---:|---:|---:|---|
| 42 | 2.210% | 7.547% | 8.131% | 192 / 192 / 196 |
| 43 | 2.374% | 6.802% | 7.561% | 192 / 192 / 192 |
| 44 | 2.301% | 7.230% | 7.982% | 192 / 192 / 192 |

For each field, let P = A − B and M = B − C in the complex Fourier coefficients. The total squared change is ‖P‖² + ‖M‖² + 2 Re⟨P,M⟩. The [report](runs/refinement_split.json) stores the two relative norms as `first` and `second`, the joint relative norm as `joint`, and the signed cross term divided by ‖C‖² as `cross`. Phase matters, so the percentages need not add. The [offline check](../tools/verify.py) compares the reconstructed totals with the earlier [three-seed measurements](runs/extended_128.json) for all five observables, all three bands and both comparison epochs.

## How much comes from the measurement?

**Gas.** Each density is a cell average. For a single spatial mode with integer index m along an axis, averaging over a cell of width L/N multiplies its coefficient by sin(πm/N)/(πm/N), with value one at zero. The three-dimensional factor is the product over axes. Multiplying the measured fine modes by the coarse-to-fine ratio of these factors matches their averaging widths. This diagnostic is exact for the resolved band-limited starting field. Evolved small-scale structure can alias into those modes.

At the start, the residual after matching cell averages is below 3 × 10⁻¹⁵ locally and 4 × 10⁻⁹ in RAMSES across the measured bands. The table shows the final gas density residual with the averaging widths matched. Each column uses its own original fine-grid norm.

| Seed | Local A vs C | Local B vs C | RAMSES 64³ vs 128³ |
|---|---:|---:|---:|
| 42 | 7.040% | 6.390% | 3.748% |
| 43 | 6.490% | 5.648% | 3.367% |
| 44 | 6.882% | 6.056% | 3.613% |

**Cold matter.** For seed 42, [the stored projection](runs/matched128_on64.npz) uses the final positions and velocities from C on a 64³ cloud-in-cell measurement grid. Comparing B with that projection changes the measured cold density by 3.559%. Projecting C itself on the two grids gives 2.391%. The original B-to-C cold density difference is 5.896%. The model particles are identical in the projection test. These numbers are for the short band at redshift 2. The projection test covers only seed 42.

## Limits and reproduction

Changing the mesh changes gravity, gas transport, force interpolation, cell averages and sometimes the accepted time steps. The experiment isolates the mesh change as a group. It cannot assign the remaining difference to any one solver. These measurements are numerical sensitivities and do not provide observational uncertainties. Cold pressure still lacks a reliable comparison.

Run `python -m validation.verify_release` from UniverseSim to replay the saved comparison and `python tools/verify.py` from the repository root to check the inventory and original totals. [REPRODUCE.md](REPRODUCE.md#separate-the-effects-of-particle-count-and-mesh-size) covers integration and reprojecting the optional endpoint. The [analysis code](validation/refinement_split.py) and [tests](tests/test_refinement_split.py) include the formula checks.
