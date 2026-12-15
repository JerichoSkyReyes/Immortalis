# Research and engineering roadmap

1. Constants registry: exact SI, measured CODATA with uncertainties, PDG data, correlated cosmological parameter sets. Audit primary references. Do not mix independently fitted parameters. Sources: https://physics.nist.gov/constants ; https://pdg.lbl.gov/ ; https://arxiv.org/abs/1807.06209 .
2. Background: FLRW, distances, redshift, neutrino transition, thermal history. Compare CLASS https://github.com/lesgourg/class_public and CAMB https://camb.info/ .
3. Early chemistry: import validated BBN and recombination results; track abundance uncertainties. Do not infer pre-inflation physics. Use PRIMAT, AlterBBN, HyRec.
4. Structure: initial density field from transfer functions, periodic comoving N-body, leapfrog, convergence and conservation diagnostics; then hydrodynamics. Study GADGET-4 https://wwwmpa.mpa-garching.mpg.de/gadget4/ and IllustrisTNG https://www.tng-project.org/ .
5. Stars: stellar evolution tracks, mass and metallicity, enrichment and feedback. MESA https://docs.mesastar.org/ .
6. Planets: accretion, orbital dynamics, interiors, atmospheres, climate, energy budgets. NASA Exoplanet Archive https://exoplanetarchive.ipac.caltech.edu/ ; JPL Horizons https://ssd.jpl.nasa.gov/horizons/ .
7. Chemistry: validated nonbiological reaction networks, elemental and charge balance, thermodynamics, equilibrium and kinetics. NIST Chemistry WebBook https://webbook.nist.gov/chemistry/ ; Cantera https://cantera.org/ ; KIDA https://kida.astrochem-tools.org/ .
8. Biology: abstract non-pathogenic cellular and ecological models, resource constraints and uncertainty. Origin of life is unresolved; no guaranteed emergence or human lifespan prediction. Keep longevity research isolated.
9. Time: physical seconds, adaptive subsystem steps, checkpoint + deterministic replay, branch IDs, seed and RNG state, solver version and parameter hash. No negative integration as universal rewind. Rendering independent of solver.
10. Visualization: adaptive spatial detail, real catalogs separate from synthetic predictions, provenance overlay. Benchmark scientific accuracy, performance and visual quality separately.

## v6 audit
Legacy code uses Math.random during evolution despite deterministic seed claim, frame-dependent time, invented element transmutation, downward gravity, asymmetric forces, in-place updates, toroidal wrapping without minimum-image distances, occupancy proxy for clusters, element Shannon entropy not thermodynamic entropy. Preserve UI as legacy toy, not a validated physics engine. Aging model has assumed transfer factors and invented physics-to-biology mapping; keep separate.

## Acceptance criteria
Every module documents units, validity domain, source and numerical tolerance. Check analytic limits, convergence, conserved quantities where appropriate, and independent reference outputs. Observational uncertainty is not the same as numerical error. Use model-specific tolerances rather than a universal 0.1% rule. External links listed as research starting points, not independently checked in this pass.
