# Open tasks

Pick ONE. Tick it only when tests are green and CHANGELOG.md has an entry. Format:
`- [ ] T# [priority] title: what done looks like`.

## Verify (highest value: these make the Moon trustworthy)
- [x] T1 [high] Moon crust thickness and density. DONE (2026-12-12, Claude Opus 5.5): 2550 kg/m3 and 38.5 km (middle of 34-43 km) from Wieczorek 2013 (S-GRAIL-CRUST). A single global thickness; lateral variation belongs to T6/T10.
- [ ] T2 [high] Moon composition: replace the `S-ASSUMED` rows for `moon_crust`, `moon_mantle`, `moon_core` in `data/composition_inputs.csv` with a published bulk model; add the citation to DATA_SOURCES.md.
- [x] T3 [high] Reference constants. DONE (2026-12-12, Claude Opus 5.5): Moon and Earth GM from JPL DE440 are primary; masses = GM/G with CODATA G; uncertainties carried; legacy 7.342e22 kept as a record. See CHANGELOG.
- [ ] T3b [medium] Remaining unsourced constants: Earth-Moon mean distance (3.844e8 m), sidereal period (27.3217 d), Earth and Moon C/MR2 references (0.3307, 0.393). Find a primary source for each and add a sigma.
- [ ] T3c [low] NASA "Moon By the Numbers" page shows 7.34767e22 kg, 0.03% above GM/G and outside the fact sheet's rounding. Find where that figure comes from; keep it as a separate record until explained.
- [x] T15 [high] Moon mass as an independent check. DONE (2026-12-12, Claude Opus 5.5): `build_moon_independent()` uses only published values; mass is 0.51% below GM/G, inside its own 95% band (-2.1% to +1.1%, `worldsim/interior_check.py`). GRAIL I/MR2 also inside the band.
- [ ] T15b [high] (2026-12-13: Briaud et al. 2023 core, 258 km / 7822 and 362 km / 5025, raises the independent mass from 0.99492 to 0.99632 of GM/G, still inside the band; Goossens 2024 k2 0.024053 is now in constants.py) Narrow the interior band: find a published mantle density profile (Garcia 2011 VPREMOON table, Weber 2011 Fig. 3, or a GRAIL-era model such as Matsuyama 2016) and a partial-melt density. Then fit mass AND I/MR2 together: the mass-only fit gives I/MR2 0.39371 vs GRAIL 0.39300 (60 measurement sigmas). Add the k2 Love number (0.02416) as a third check.
- [ ] T3d [medium] Moon radius: JPL 1737.4 +/- 0.1 km vs LOLA 1737.151 km (used by GRAIL) differ by 2.5 sigma. Find which definition each is (IAU vs LOLA mean) and pick one for the model surface; record the other.
- [ ] T4 [medium] Earth core light elements: replace the derived core with a published core model (Fischer and McDonough) including oxygen, silicon, sulfur, carbon, hydrogen.
- [ ] T13 [medium] Confirm the bulk Earth table caption: the arXiv 2505.02641 table was labelled "BSE" in its header but captioned bulk Earth. Read the paper and fix the `source_id` note if needed.

## Extend Earth
- [ ] T5 [medium] All elements: add the full periodic table and trace-element data; shrink the untracked mass reported in `outputs/summary.json`.
- [ ] T9 [medium] Go below atoms: isotope abundances, then proton, neutron and electron counts per zone (new `worldsim/isotopes.py`, new CSV).
- [ ] T6 [medium] 3D Earth: add crust thickness (CRUST1.0) and an ocean/land mask; implement `hemispheres.lateral_scale`; make ocean cover 71%, not 100%.
- [ ] T7 [medium] Temperature, seismic speeds and viscosity per layer; check pressure and temperature against published geotherms.
- [ ] T8 [low] Atmosphere: replace the exponential with the 1976 US Standard Atmosphere layers; add water vapour.

## Toward the moon base
- [~] T10 [high] Site layer. PARTLY DONE (2026-12-12, Claude Opus 5.5): `worldsim/site.py` has a terrain grid, PDS3 IMG reader, slope, horizon profiles with lunar curvature, a mean-motion Sun and long-run illumination fraction with the solar disk. 15 tests on exact shapes. NOT yet run on real terrain: the data host was blocked from the sandbox.
- [x] T10a [high] Real terrain. DONE (2026-12-12, Claude Opus 5.5): LOLA 20 m + 80 m south-pole grids, `tools/site_validation.py`. CR1 lit 85.70% (20 y, 2 m) vs 88.08% published, 85.19% vs 87.91% at the second point; 1-year runs the same (-2.5 points). Pass mark (a few percent) met; the model is consistently about 2.5 points LOW. Suspects, largest first: mean-motion Sun (T10b; obliquity 1.50 vs 1.59 alone moves CR1 by 1.0 point), pixel-scale DTM differences (neighbouring 20 m cells range 85-88%; the reference DTM is NAC-adjusted), our grid is the public LOLA product.
- [x] T10c [medium] 5 m near field. DONE (2026-12-12, Claude Opus 5.5): the ~18 m cone 50 m east of CR1 in LDEM_875S_5M is an ARTIFACT. The PDS shot-count map has one shot in that pixel; NASA PGDA's cleaned map (S-LOLA-PGDA-SITES) has 1957.97 +/- 0.27 m there (PDS: 1976.0), and all 11 cleaned shots within 40 m lie at 1956.5-1958.5 m. With the cleaned map as near field CR1 is 86.03% (2 m, 20 y). Over the 100 PGDA clones: 84.57 +/- 2.47% (95%: 77.1-88.3), so the published 88.08% is inside the terrain uncertainty band. At 10 m the spread is +/- 0.03 points. Use PGDA site maps (not LDEM_875S_5M) for 5 m work near the pole.
- [ ] T10d [medium] Ground-level (2 m) sunlight depends on metre-scale relief: at CR1 point 1 the shape-from-shading map (S-BERTONE-2025) gives 79.5% vs 87.9% on the 2023 20 m map, because the spot sits about 1 m below ground 100 m away in several directions. From 6 m up all maps agree within 0.3 points (10 m: 92.0-92.2%). Next: compare SfS-based 2 m values with a published SfS illumination study, and use SfS maps for rover/ground-level work.
- [x] T10b [medium] Real dated Sun. DONE (2026-12-13, Claude Opus 5.5): `worldsim/ephem.py` reads JPL DE421 + Moon orientation files (matches CSPICE to 0.005 arcsec). CR1 2026-2045: 87.84% (mean-motion 87.86%), longest darkness per year 4.50-4.71 d (published 4.58 d). Still open from the old text: Earth visibility for comms (new T10e); a 10 m published value at a known point.
- [ ] T10e [medium] Earth visibility from the site (comms windows): same horizon profiles, Earth direction from DE421 (Earth-Moon barycentre and Moon segments already read by ephem.py).
- [ ] T11 [medium] Earth-Moon dynamics: n-body integration (Sun, Earth, Moon) with RK4; check the period against 27.32 days with solar effects included.
- [ ] T12 [low] Dependency-free plots (SVG) of the density, gravity and pressure profiles; optional matplotlib if installed.
- [ ] T14 [medium] Connect `data/moon_base/` loads to the Moon model: thermal cycle, radiation (OLTARIS inputs), regolith excavation parameters for Project Chrono.
- [x] T16 [high] Regolith mechanics. DONE (2026-12-13, Claude Opus 5.5): `worldsim/regolith.py` + `tools/regolith_validation.py`. Density unbiased vs 47 Apollo core intervals (sd 0.2 g/cm3); reference strength (NASA 2022) above most measured values, so a low profile (0.425 kPa, 30 deg) was added; 1 m footing 7.2 MPa vs 6 MPa published.
- [ ] T16b [high] Polar regolith: the column is mature mare/highland regolith from Apollo latitudes. Check the south-pole site against polar data (LRO Diviner thermal inertia, Mini-RF, Chandrayaan-3 ChaSTE/Pragyan, Chang'e results), and ice-cemented soil in cold traps (much stronger; papers needed).
- [ ] T16c [medium] Reduce the raw Apollo 15/16 penetrometer records (PDS a15/a16 lsrp) ourselves: penetration-resistance gradient vs depth -> porosity and strength at known spots, as an independent check of the reference curves.
- [ ] T16e [medium] Density of excavated and piled regolith (habitat cover, berms): `moonbase.py` uses 1734 kg/m3 from a Project Chrono example; find a measured value for loosened, placed regolith.
- [ ] T16d [medium] Landing and excavation: dynamic footpad sinkage (touchdown impact), plume erosion of the top 10-15 cm, digging forces (Balovnev / Zeng models) for the base's excavators.
