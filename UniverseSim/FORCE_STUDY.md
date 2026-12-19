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

## Separating the two changes on all three seeds

Four additional runs complete the comparison on seeds 43 and 44. Each accepted 192 steps without retries or bisections. Within each seed, all four configurations start with the same measured Fourier coefficients to an absolute tolerance of 2 × 10⁻¹⁴. The 128³ grids below restore the original gas self-force. The first four numerical columns give differences from RAMSES at redshift 2 on the 20–40 Mpc band.

| Seed | Field | 64³ minmod | 128³ minmod | 64³ MC | 128³ MC | Interaction |
|---|---|---:|---:|---:|---:|---:|
| 42 | Gas density | 7.922% | 7.300% | 2.800% | 2.224% | 0.088% |
| 42 | Cold density | 4.016% | 1.060% | 3.747% | 0.789% | 0.007% |
| 42 | Pressure | 39.690% | 32.332% | 37.799% | 28.785% | 1.560% |
| 43 | Gas density | 6.898% | 6.217% | 2.368% | 1.677% | 0.077% |
| 43 | Cold density | 4.099% | 1.047% | 3.855% | 0.802% | 0.004% |
| 43 | Pressure | 18.776% | 13.931% | 21.817% | 13.995% | 0.665% |
| 44 | Gas density | 7.453% | 6.751% | 2.608% | 1.895% | 0.084% |
| 44 | Cold density | 4.266% | 1.109% | 4.000% | 0.842% | 0.006% |
| 44 | Pressure | 35.821% | 27.190% | 35.346% | 24.974% | 1.555% |

- With either limiter, doubling the gravity grid and restoring the gas self-force reduces the cold density difference by 2.96–3.16 percentage points. Changing the limiter alone reduces it by 0.24–0.27 points.
- With either gravity treatment, changing minmod to MC reduces the gas density difference by 4.53–5.12 points. Changing gravity alone reduces it by 0.58–0.71 points.
- The pressure result depends on the seed. Switching to MC brings pressure closer to RAMSES on seeds 42 and 44. On seed 43 it increases the discrepancy on both grids, even though it improves gas density. The combined configuration still beats the original baseline on that seed.

The last column measures how much changing the limiter alters the response to finer gravity. For each field, subtract the 64³ solution from the corrected 128³ solution under MC, then subtract the same difference under minmod. Take the norm of this complex difference and divide by the RAMSES norm at that epoch. This retains phase changes even when two solutions are equally far from RAMSES. A zero interaction means the two changes add independently in that band.

The pressure interaction grows from 0.009–0.016% at the midpoint to 0.665–1.560% at the end. These values measure coupling between numerical choices. They cannot identify the source of the remaining pressure discrepancy. The [oblique shear tests](OBLIQUE.md) isolate one possible mechanism without gravity.

## Does the self-force correction matter?

Only seed 42 also has runs with the doubled gravity grid and no self-force correction. Restoring the original gas self-force on that grid reduces the pressure discrepancy by 2.02 percentage points with minmod and 3.11 points with MC. The corresponding reductions in the cold density discrepancy are both below 0.025 points.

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
- In [the report](runs/force_study.json), `ramses_repeats` holds the differences from RAMSES. `changes_relative_to_ramses_norm` holds the four individual changes and their interaction. The separate `changes_relative_to_matched_norm` table uses the matched UniverseSim norm for seed 42.

From UniverseSim, run `python -m validation.verify_release` to replay the compact evidence, including the analytical force tests and controlled gas integrations. The [reproduction guide](REPRODUCE.md#test-force-resolution-and-gas-transport) covers the eleven additional volume integrations and optional raw projection. The two 128³ variants without the gas self-force correction remain to be run on seeds 43 and 44. Time-step and gas-grid refinement also remain open.
