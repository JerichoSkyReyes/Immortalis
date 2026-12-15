# WorldSim open questions

The earlier list and completion notes are in [history/TASKS.md](history/TASKS.md). This is a research backlog. The universe simulator has its own roadmap.

- [ ] T2 Find traceable lunar composition by layer and propagate the uncertainty into element counts.
- [ ] T3b Trace the Earth and Moon comparison moments and mean distance to original sources, keeping the different moment definitions separate.
- [ ] T3c Investigate the legacy discrepancies among rounded mass references without replacing the GM/G convention.
- [ ] T3d Resolve the historical JPL radius provenance. The LOLA volume and angular means alone do not account for the full difference.
- [ ] T15b Determine which mantle and core scenarios survive independent seismic and tidal constraints, including a physical model of k2. Retain the Garcia outlier and fluid fraction as unresolved.
- [ ] T4 Investigate the light element inventory of the derived Earth core.
- [ ] T13 Confirm the bulk Earth composition table caption and the source IDs.
- [ ] T5 Add sourced trace element data and monitor total untracked mass.
- [ ] T9 Consider isotope-resolved inventories with abundance uncertainty.
- [ ] T6 Introduce lateral Earth crust and ocean thickness after validating suitable external maps.
- [ ] T7 Compare layered temperatures and seismic speeds to published geotherms.
- [ ] T8 Compare the atmospheric column with the 1976 US Standard Atmosphere.
- [ ] T10d Validate near-surface illumination sensitivity across different terrain models at the same coordinates.
- [ ] T10e Compute an Earth visibility diagnostic with explicitly stated geometry and epochs.
- [x] T11 Compare four 28-day Earth–Moon–Sun trajectories with DE421. See [the orbit check](README.md#lunar-orbit-check).
- [ ] T11a Measure sensitivity to the choice of gravitational parameters and nonspherical gravity over additional epochs.
- [ ] T12 Extend the existing offline diagnostics to additional Earth profiles.
- [ ] T14 Review which site observables can inform the separate conceptual lunar base model.
- [ ] T16b Seek independent polar-soil data before drawing site-specific inferences.
- [ ] T16c Compare the reference soil curves with the original Apollo penetration records.
- [ ] T16e Find measured densities for loose soil under multiple packing histories.
- [ ] T16d Quantify the limitations of static soil estimates in changing conditions.
- [ ] T17 Verify the 90 S node against the original GRAIL release history and other principal-axis products.
- [ ] T18 Cross-check the GRAIL projection and test depth-dependent crust density under consistent porosity assumptions.
- [x] T19 Model ground temperatures through the lunar day and check them against measurements. See [ground temperatures](README.md#ground-temperatures).
- [ ] T19b Close the gap with Diviner at CR1, where the model runs colder. Use individual Diviner footprints with their own times and sizes, add light and heat from nearby slopes, add roughness below the 20 m map and check the 0.49 albedo factor at the pole.
- [ ] T19c Run Hayne's heat1d code on the equator and Apollo cases as an independent implementation check.
- [ ] T19d Compare with the Apollo 15 and 17 heat-flow records at many depths and times. Establish what depth the published surface means refer to.
- [ ] T19e Extend the model to permanently shadowed ground below 50 K with low-temperature heat capacity, scattered light, earthshine and crater-wall infrared.
- [ ] T19f Replace the global density scale height at CR1 with a local thermal inertia map from Diviner.
- [x] T20 Estimate cosmic-ray and solar-particle dose against regolith cover from published transport calculations and surface measurements. See [radiation](README.md#radiation-under-regolith-cover).
- [ ] T20b Extend the cosmic-ray curve beyond 180 g/cm² and resolve the 45–180 g/cm² shape. The published points are sparse there and neutrons dominate.
- [ ] T20c Reduce the model spread. Recent calculations differ by 40–50% at the same shielding. Read Dobynde and Guo 2024 and Naito et al. 2020 directly.
- [ ] T20d Digitise the October 1989 reference event curve, which is stated only approximately in the text.
- [ ] T20e Add the site geometry: terrain above the horizon, habitat walls and slant paths through a mound, instead of a uniform half dome.
- [ ] T20f Read NASA-STD-3001 directly for the career limit and the dose quantities it uses.
