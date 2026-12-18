# Verification by independent calculations

## Division of responsibility

| Calculation | Independent part | Shared inputs or limitations |
|---|---|---|
| [CAMB and CLASS](runs/transfer_check.json) | Linear spectra and growth for baryons and cold matter | Common parameters, selected wavenumbers and epochs. No relativistic gauge conversion in the evolved box. |
| [pmwd](runs/lpt_check.json) | Pressureless quadratic fields on an independent growth solution | One-fluid checks isolate the time coefficient. The mixed correction remains approximate. |
| [CAMB and CLASS recombination](runs/recombination_check.json) | Ionization and gas temperature histories from CAMB's Fortran RECFAST, CLASS's RecfastCLASS and CLASS's HyRec 2020 multilevel atom | CAMB and RecfastCLASS use the same RECFAST model and fudge factors, so they test the integration only. Planck 2018 also used RECFAST. See [RECOMBINATION.md](RECOMBINATION.md). |
| [Nucleosynthesis codes](runs/bbn_check.json) | PRIMAT's published weak rates, expansion and correction ladder; PRIMAT's nuclear rate tables run through this network against PRyMordial's published results; abundance tables of PArthENoPE 3.0 (fit and CLASS table), PRIMAT 2024 and PRyMordial (via CAMB and PRyMordial) | Published tables and figures only: PRIMAT, PArthENoPE and PRyMordial were not run here. The rate tables are read at run time and not stored. See [BBN.md](BBN.md). |
| [Earlier pmwd and JaxPM](history/8.4/runs/engines.json) | Particle trajectories on a controlled matter-only problem | The JaxPM order-two initial-condition attempt failed. It contributed forces and evolution, as detailed in [the earlier report](CROSSCHECK.v8.4.md). |
| [Reionization codes](runs/reionization_check.json) | CAMB 2.0.5's Fortran and CLASS's C implementations of the tanh history: z_re from τ, τ from z_re and x_e(z); Planck 2018's quoted z_re; measured neutral fractions from quasar spectra and galaxies | All three codes share the tanh shape, so they test the implementation, not the physics. The neutral fractions rest on the authors' own models. See [REIONIZATION.md](REIONIZATION.md). |
| [Intergalactic gas temperature](runs/igm_check.json) | Puchwein et al. 2019's one-cell temperature and ionized-fraction curves for the same background and rate network, read from their Fig. 5; scipy's Radau integrator; Lyman-alpha forest temperatures and slopes from five groups | The one-cell curves test the implementation, not the physics. The background is an input. The measured temperatures rest on each group's calibration simulations and disagree with each other. Grackle was not run. See [IGM.md](IGM.md). |
| [Ionizing sources](runs/ionizing_sources_check.json) | Madau & Haardt 2015's quoted quasar-only reionization (redshifts of full ionization, τ, helium's share); scipy's LSODA; measured ionizing emissivities from Becker & Bolton 2013, Becker et al. 2021 and Gaikwad et al. 2023 | Madau & Haardt's numbers test the equations, not the sources. The emissivities rest on each group's absorber models and an assumed source spectrum. See [IONIZING_SOURCES.md](IONIZING_SOURCES.md). |
| [RAMSES](runs/ramses) | Third-party Fortran evolution of both fluids under common gravity | Serial uniform mesh with no AMR, chemistry or cooling. Matched runs share initial phases and physical expansion. |
| [Spectral reference](runs/spectral.json) | A separately integrated smooth nonlinear line | Limited to the specified smooth flow. |
| [Moving layers](validation/moving_layers.py) | Independent mass-coordinate gas solver and sorted cold sheets without production gas or gravity imports | Locally written numerical reference in plane symmetry. The 1D Eulerian reduction shares the production flux. |
| [Native parity](runs/parity.json) | Optional compiled kernels versus the Python/NumPy implementation | Implementation consistency only. Both use the same discretization. |

## RAMSES conventions and rejection rules

The input adapter writes single-precision GRAFIC fields. The half-cell coordinate shift is undone when reading the output. The reducer checks the initial density, velocity, momentum and pressure after the Fortran read. It rejects nonpositive gas, unexpected output geometry, mismatched backgrounds and incomplete output sequences. Two closely spaced outputs near each comparison time limit the offset between gravity kicks and output velocities. Only the initial, central and final measurements enter the reported spectral errors.

The upstream revision, compile flags, source hashes and executable digest are in [the build record](runs/ramses/build.json). Per-run records retain the input digests, namelist, raw snapshot hashes, diagnostics and steps. The code compares the measured complex coefficients, including phase differences. Compact allocations only change the number of slots allocated to particles and octs. A separate 32³ control compares all gas and particle dumps and the reduced modes.

The smooth acceptance criteria in [criteria.py](validation/criteria.py) exclude the cold controls. The exploratory experiments vary the correction only for interpretation. No selection of the closest reference setting is used to turn pressure into a pass.

## How to recheck

Run `python -m validation.verify_release` to recompute the pilot decision, transfer comparisons, primary refinement, matched ensemble, plane controls, moving-layer estimates, entropy comparisons, cold-volume diagnostics, the recombination solution, the nucleosynthesis solution and the reionization history from the measurements in this repository. Use [REPRODUCE.md](REPRODUCE.md) for regeneration with the external codes. Earlier results retain their original version labels.
