# Research status · 15 December 2026

The saved results concern named numerical experiments. Passing a code test or reproducing a fitted constraint does not establish a physical model.

| Work | Evidence in this repository | Remaining limit |
|---|---|---|
| Gravity | Matched 32³, 64³ and 128³ coupled runs. [Sampling controls](UniverseSim/REFINEMENT.md) for seeds 42–44 and a separate full-background 192³ refinement for seed 42. | Density and velocity still change too much in the shortest band. |
| Force resolution | [Three paired runs](UniverseSim/FORCE_STUDY.md) with finer gravity and MC transport reduced the final 20–40 Mpc gas density difference from RAMSES to 1.68–2.22%. | The grid doubles along each axis for gravity only. The gas force on particles remains sensitive to gas resolution. |
| Initial conditions | First-order and second-order controls, scalar growth integration and a pressureless pmwd test. | Mixed-species second-order growth uses a shared approximation. |
| Independent engines | RAMSES at 64³ and 128³ for three seeds, CLASS against CAMB, pmwd and JaxPM gravity checks. | Matched expansion omits the extra background components present in the full run. |
| Gas | Smooth tests, impact and shear controls, a cold plane collapse and 32³/64³ cold-volume sensitivity. | [Controlled shear waves](UniverseSim/TRANSPORT.md) expose pressure drift even without gravity. Cold pressure fails independent agreement. All entropy switches remain experimental. |
| Earth and Moon | Preserved legacy baseline, T15 reproduction, 84 spherical cases, eight mapped fits, dated illumination and regolith diagnostics. | Inertia discrepancy in the baseline, a source-grid pole mismatch, an unresolved Garcia table row and limited local soil data. |
| Ground temperatures | A [regolith heat model](WorldSim/README.md#ground-temperatures) matches equatorial Diviner values within 2 K and buried Apollo heat-flow means within 3.2 K. A dated 2026–2045 run covers Connecting Ridge. | Apollo surface means come out 6–7 K too cold. At Connecting Ridge the model is 16–40 K colder than Diviner, depending on the area compared. |
| Radiation | [Published Geant4 doses](WorldSim/README.md#radiation-under-regolith-cover) converted to regolith cover thickness. The model agrees with the Chang'E 4 surface measurement. | No transport code in WorldSim. Recent models differ by 40–50% for cosmic rays, and no points exist beyond 180 g/cm². |
| Local gravity | [Gravity at the Connecting Ridge site](WorldSim/README.md#local-gravity) from NASA's GRAIL model GRGM1200L: strength, plumb line, level surface and tides, checked against pyshtools, NASA's own anomaly grid and two other NASA models. Hills and crater walls smaller than GRAIL resolves are added from the LOLA maps, with the rock density fitted to GRAIL. | The added terrain is rock of one density from 20 m maps: buried density changes, boulders and the looser regolith on top are not in it. All three models come from NASA Goddard; JPL's could not be fetched. |
| Interior tides | [Elastic k2 and h2](WorldSim/README.md#tidal-stretch-of-the-interior-models) of every interior model with VPREMOON stiffness, checked against exact solutions and TidalPy. All are 7–10% below GRAIL's monthly k2; h2 matches LOLA. | Creep over a month is not modelled, and the density models differ by only 2.4% in k2, so the tide does not yet rank them. VPREMOON was used from SPECFEM's copy; the paper was not read. |
| Moonquakes | [The Apollo shallow-moonquake record](WorldSim/README.md#moonquake-loads) with published moments, the published Apollo 17 site hazard and pseudo-static checks of equipment and regolith slopes at lunar gravity. | No ground-motion simulation. The only site hazard study uses Earth equations, and CR1 has no site calculation yet. The 2024 south-pole study could not be read in full. |
| Orbits | [Three-body propagation](WorldSim/README.md#lunar-orbit-check) checked against 112 daily DE421 samples across four windows in 2025. | The starts also use DE421. The model omits other planets, shape effects, tides and relativity. |
| Future exchange | Verified units, epoch gap and source digests. | No shared spatial origin, continuous history between epochs or feedback. |

## Interrupted work

A workspace transition ended a finer matched seed-42 trajectory, two late cold 128³ simulations and a 64³ energy control. The 64³ control was rerun to completion. No partial 128³ late cold result or matched 192³ ensemble is reported. A 192³ full-background run finished separately. The 128³ smooth volume and 128³ independent plane-collapse benchmark are also complete. The larger optional commands are recorded in [the reproduction guide](UniverseSim/REPRODUCE.md).

The compact 32³ RAMSES allocation experiment preserved all 11 input fields and all five gas and particle dumps byte for byte. This reduces allocation pressure in later uniform-mesh tests. It does not establish a result at 256³.
