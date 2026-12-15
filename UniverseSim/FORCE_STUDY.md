# Separating gravity resolution from gas transport

In three matched volumes, doubling the gravity grid and changing how the gas solver reconstructs flow between cells brought both densities closer to RAMSES. At redshift 2, differences in cold density fell below 0.85% on the 20–40 comoving Mpc band. Gas density differed by 1.68–2.22%. **Pressure perturbations still differed by 14–29%.** A separate [controlled gas experiment](TRANSPORT.md) shows how pressure can drift even when gravity is disabled.

These are comparisons between numerical solutions. The [original refinement test](RESULTS.md) still fails on this band. The default solver and saved HTML replay are unchanged.

## Matched runs against RAMSES

Each pair starts from the same phases and uses a 160 comoving Mpc box, 128³ cold particles, 64³ gas cells, second-order initial conditions and 192 requested steps from redshift 19 to 2. The matched expansion includes matter and a cosmological constant. The initial sound speed of 400 km/s is artificial.

Each entry gives the baseline → experimental difference from the same 128³ RAMSES run. The baseline uses a 64³ gravity grid and minmod reconstruction. The experiment uses a 128³ gravity grid, the original gas self-force and monotonized central (MC) reconstruction. Midpoint refers to the middle of the log-scale-factor interval. All values here use wavelengths of 20–40 comoving Mpc.

| Seed | Snapshot | Gas density | Cold density | Pressure perturbations |
|---|---|---:|---:|---:|
| 42 | Midpoint | 3.297% → 0.733% | 1.745% → 0.329% | 3.844% → 1.890% |
| 42 | Final | 7.922% → 2.224% | 4.016% → 0.789% | 39.690% → 28.785% |
| 43 | Midpoint | 3.018% → 0.642% | 1.707% → 0.315% | 3.740% → 1.738% |
| 43 | Final | 6.898% → 1.677% | 4.099% → 0.802% | 18.776% → 13.995% |
| 44 | Midpoint | 3.150% → 0.670% | 1.756% → 0.327% | 3.834% → 1.787% |
| 44 | Final | 7.453% → 1.895% | 4.266% → 0.842% | 35.821% → 24.974% |

The [complete measurements](runs/force_study.json) also cover gas velocity and cold momentum across three wavelength bands. The combined trial was closer to RAMSES in all 90 paired comparisons across three seeds, two epochs, three bands and five observables. These measurements share modes and initial conditions. They cannot be treated as 90 independent trials.

## Which change helped?

Seed 42 includes all six combinations at the final epoch. Changing the Poisson mesh alone mostly helps cold matter. Changing the gas limiter alone accounts for much of the improvement in gas density. The two changes interact. Subtracting percentages cannot assign a unique fraction of the remaining pressure difference to either cause.

| Run | Limiter | Force grid | Gas density | Cold density | Gas velocity | Cold momentum | Pressure |
|---|---|---|---:|---:|---:|---:|---:|
| `dense42` | minmod | 64³ | 7.922% | 4.016% | 6.732% | 5.152% | 39.690% |
| `force42` | minmod | 128³ | 7.626% | 1.082% | 6.039% | 1.543% | 34.348% |
| `retain42` | minmod | 128³ + self correction | 7.300% | 1.060% | 5.611% | 1.515% | 32.332% |
| `mcdense42` | MC | 64³ | 2.800% | 3.747% | 4.476% | 4.730% | 37.799% |
| `mcforce42` | MC | 128³ | 2.509% | 0.813% | 3.734% | 1.120% | 31.895% |
| `mcretain42` | MC | 128³ + self correction | 2.224% | 0.789% | 3.263% | 1.090% | 28.785% |

All six runs accepted 192 steps. A second comparison uses UniverseSim’s own 128³ matched run as reference. The combined variant differs from it by 0.722% in gas density, 0.398% in cold density and 27.319% in pressure perturbations. Both comparisons point to a substantial unresolved pressure difference.

## Testing the force before evolving the gas

The [plane-wave check](validation/force_waves.py) has a known instantaneous solution. In a periodic unit box, cold particles are displaced along one axis by a sine wave with amplitude 0.001. Before shell crossing the exact normalized acceleration at each particle is its displacement times the cold mass fraction. A separate cosine in gas density tests the acceleration from gas at particle positions and averaged over gas cells. Particle positions stay fixed across all three gravity treatments for each source.

The table gives relative L2 force errors for three wavelengths across the box. Each entry runs from **original → doubled → doubled with the gas self-force restored**. The particle lattice has twice the gas resolution along each axis. Here ≈0 means a relative error below 10⁻¹².

| Gas grid | Cold acting on particles | Gas acting on particles | Gas acting on gas |
|---|---:|---:|---:|
| 8³ | 63.513% → 21.595% → 21.595% | 56.544% → 55.511% → 55.511% | ≈0 → 57.921% → ≈0 |
| 16³ | 21.043% → 5.757% → 5.757% | 17.503% → 17.358% → 17.358% | ≈0 → 16.307% → ≈0 |
| 32³ | 5.721% → 1.717% → 1.717% | 4.616% → 4.605% → 4.605% | ≈0 → 4.264% → ≈0 |

The 16³ test shows why a finer gravity grid alone is insufficient. The cold-source error falls from 21.04% to 5.76%, while gas acting on particles still has about 17.36% error. The self-force correction removes the extra smoothing of the gas response in this wave. It leaves the force on particles unchanged.

The [coupled solver](immortalis/gas.py) linearly interpolates gas density to the finer periodic mesh. It returns accelerations to the gas with the volume-weighted transpose of the same operation, preserving the net impulse of the exchange. A cached impulse response supplies the difference between the original and interpolated gas self-forces. Particle drift is bounded in fine force cells. The gas Courant bound still uses the transport grid. [Tests](tests/test_force_mesh.py) cover translation, conservation, the correction, time stepping and native versus NumPy agreement.

## Reading and reproducing the measurements

The [comparison code](validation/force_study.py) divides the L2 norm of differences in complex Fourier coefficients by the reference norm in that band. It excludes the mean and preserves phase. The shortest band uses integer wavevectors with 4 < |k| ≤ 8. A pressure percentage here measures disagreement in spatial fluctuations. It cannot be read as a temperature error.

- Cold density and canonical momentum use the same 64³ cloud-in-cell readout. The [compact RAMSES projection](runs/ramses128_on64.npz) comes from the original particle dumps. The projection command checks their digests and reproduces the saved native spectra before changing the readout.
- Gas density uses the [cell-average window ratio](REFINEMENT.md) on retained modes. This cannot undo aliasing. Gas velocity and pressure remain at their native cell widths because averaging and primitive-variable reconstruction need not commute.
- The report also stores field differences and the interaction between gravity and reconstruction, normalized to the matched UniverseSim reference. Those quantities use differences of complex modes before taking norms.

From UniverseSim, run `python -m validation.verify_release` to replay the compact evidence, including the analytical force tests and controlled gas integrations. The [reproduction guide](REPRODUCE.md#test-force-resolution-and-gas-transport) covers the seven new volume integrations and optional raw projection. Repeating the six-way comparison on additional seeds and checking time and gas-grid refinement remain open.
