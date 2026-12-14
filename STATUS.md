# Research status · 14 December 2026

The saved results concern named numerical experiments. Passing a code test or reproducing a fitted constraint does not establish a physical model.

| Work | Evidence in this repository | Remaining limit |
|---|---|---|
| Gravity | Matched 32³, 64³ and 128³ coupled runs. Separate full-background 192³ refinement for seed 42. | Density and velocity still change too much in the shortest band. |
| Initial conditions | First-order and second-order controls, scalar growth integration and a pressureless pmwd test. | Mixed-species second-order growth uses a shared approximation. |
| Independent engines | RAMSES at 64³ and 128³ for three seeds, CLASS against CAMB, pmwd and JaxPM gravity checks. | Matched expansion omits the extra background components present in the full run. |
| Gas | Smooth tests, impact and shear controls, a cold plane collapse and 32³/64³ cold-volume sensitivity. | Cold pressure fails independent agreement. All entropy switches remain experimental. |
| Earth and Moon | Preserved legacy baseline, T15 reproduction, 84 spherical cases, eight mapped fits, dated illumination and regolith diagnostics. | Inertia discrepancy in the baseline, a source-grid pole mismatch, an unresolved Garcia table row and limited local soil data. |
| Future exchange | Verified units, epoch gap and source digests. | No shared spatial origin, solar-system evolution or feedback. |

## Interrupted work

A workspace transition ended a finer matched seed-42 trajectory, two late cold 128³ simulations and a 64³ energy control. The 64³ control was rerun to completion. No partial 128³ late cold result or matched 192³ ensemble is reported. A 192³ full-background run finished separately. The 128³ smooth volume and 128³ independent plane-collapse benchmark are also complete. The larger optional commands are recorded in [the reproduction guide](UniverseSim/REPRODUCE.md).

The compact 32³ RAMSES allocation experiment preserved all 11 input fields and all five gas and particle dumps byte for byte. This reduces allocation pressure in later uniform-mesh tests. It does not establish a result at 256³.
