# Changelog

## In development

- Added [T21 moonquake loads](README.md#moonquake-loads): NASA's table of the 28 Apollo shallow moonquakes kept verbatim, their published moments and recurrence, the published hazard at the Apollo 17 site and a habitat's response to it, the distance from CR1 to the south-polar N9 event, sliding thresholds at lunar gravity and pseudo-static regolith slope checks. Eight source checks; one finds the 1992 seismic-risk paper's equation and text disagree. The launcher now has nine steps.
- Outputs are now byte-identical on Windows and Linux apart from run times and float rounding. Every text file write names its line ending (CRLF for the result files made on Windows, as committed), and the Earth core rows follow the input order instead of a random set order. Two new tests guard both. A Windows run on 15 December found the problem; its temperature and radiation numbers matched Linux exactly. Five files made on Linux on 15 December were converted to CRLF; only their line endings changed.
- Added [T20 radiation under regolith cover](README.md#radiation-under-regolith-cover): published Geant4 doses for cosmic rays and two large solar particle events, converted to piled and natural regolith thickness, with source consistency checks against the Chang'E 4 measurements. The launcher now has eight steps.
- Added [T19 ground temperatures](README.md#ground-temperatures): the Hayne et al. 2017 regolith heat model, equator and Apollo heat-flow checks, a dated 2026–2045 run at Connecting Ridge and a comparison with Diviner polar measurements. The launcher now has seven steps. The model was first built on 14 December 2026 for a standalone 0.5 copy that never reached this repository; its task numbers T17b–T17f are now T19b–T19f. The default Moon, the site sunlight, the regolith results and the exchange are unchanged.
- Added [the T11 lunar orbit comparison](README.md#lunar-orbit-check), four sets of DE421 reference samples, a two-body control and time-step checks. The default simulation and exchange stay independent of this diagnostic.

## 0.5.0 · 14 December 2026

- Integrated the T15 model with the 0.4 baseline. Reproduced 15 supplied rows and kept the default Moon unchanged. Fixed the solid inertia comparison by removing the fluid contribution.
- Added 84 spherical alternatives, pressure compaction tests, a nonunique mantle example, an independent radial mesh check and a corrected Garcia benchmark.
- Derived global radii from LOLA and fitted eight lateral scenarios from the original GRAIL crust grids. Flagged the south-pole disagreement with the harmonic coefficients.
- Added three offline viewers, byte-preserving text interchange, source verification and an optional metadata export. The full local test run passed 183 checks with the optional data present.

## Historical entries

## 0.4.0 (2026-12-13) Claude (Opus 5.5), task T16: regolith (lunar soil) mechanics
Jericho: continue with the next physics step (code and maths first).
- NEW `worldsim/regolith.py` (standard library only), depth z in metres: bulk density, porosity, void ratio, overburden stress (closed-form integral), cohesion, friction angle, Mohr-Coulomb shear strength, bearing capacity of a footing (Vesic factors and shape factors, soil averaged over one width below the base), sinkage of a plate under a pressure (non-linear Winkler, with a soft-spot percentile), and the height a vertical trench wall stands. Lunar gravity from GM/R^2 (1.624 m/s^2).
- Reference column = NASA's engineering guide (S-CONNOLLY-CARRIER-2022): density 1920 (z+12.2)/(z+18) (z in cm), grain specific gravity 3.1, and the cohesion and frictional-strength curves of its Figs. 7 and 8. The curves were taken from the vector drawing inside the NASA PDF (89 points each, no hand digitising) and thinned to 24 points; interpolation stays within 0.04 kPa of the full curve. Friction angle is back-calculated from the frictional curve and our overburden: 49 deg at the surface, 55 deg at 12 cm, 56 deg from 20 to 80 cm (the paper's text says "approaches 55"). Below 0.8 m (end of the curves) values are held and flagged as extrapolated.
- Sinkage: q = k d^n with n = 1.86, k = 163 Pa/mm^1.86, log10 k sd 0.485 (S-CONNOLLY-CARRIER-2023, fitted to 776 Apollo bootprints and about 1000 Lunokhod cone tests).
- NEW `tools/regolith_validation.py`: downloads the open Lunar Regolith Database (S-LUNAR-REGOLITH-DB, 191 rows, pinned commit, SHA-256 checked, 68 kB into data/nasa) and checks the model; writes `outputs/regolith.json` and `outputs/regolith_column.csv`. `start.py` runs it as step 5 of 6 and adds a soil section to the results page.
- RESULTS:
  - Density vs 47 Apollo drive-tube and drill-stem intervals (model averaged over the same depths): median difference +0.005 g/cm3, mean -0.04, sd 0.20. The model is unbiased; sites differ from each other by about +/- 0.2 g/cm3.
  - Strength: the NASA reference is STRONGER than most measured values. Cohesion over 0-30 cm averages 1.95 kPa vs measured lower quartile / median / upper quartile 0.43 / 0.91 / 1.56 kPa (82 values). Friction 54 deg vs 30 / 35 / 40.5 deg (83 values; many older values were assumed or back-fitted). So a second, LOW strength profile was added: cohesion 0.425 kPa and friction 30 deg (the lower quartiles), constant with depth. Designs should pass with both.
  - 1 m footing on the surface: 7.2 MPa (reference) vs 6 MPa published (Lunar Sourcebook via S-CONNOLLY-CARRIER-2022); +/- 2 deg of friction moves it from 4.6 to 11.7 MPa. Low profile: 39 kPa. Bearing capacity is the most uncertain number here, by a factor of about 100 between profiles.
  - Bootprints (7 kPa): median 7.5 mm, soft spot 20 mm vs measured 0.3-3 cm (Apollo 11) and 0-10 cm (Apollo 16). Rover wheels (5 kPa): 6 mm vs 0-5 cm measured. Lander footpads sank 2-12 cm against a static model of 0.6-2.5 cm: expected, since touchdown is an impact.
  - Vertical trench: reference 7.0 m, low profile 0.55 m, published "about 3 m" (which needs about 1.3 kPa cohesion, below the same paper's own curve). Treat cut heights as unsure by a factor of 5.
- Cross-check with the older `moonbase.py` (constant 1734 kg/m3 from the Project Chrono example): overburden at 1 m 2.82 kPa vs 2.78 kPa from the new depth profile (1.5 % apart), at 3 m 8.45 vs 8.84 kPa. `moonbase.py` is unchanged; its constant is meant for piled-up cover, whose density is not sourced yet (T16e).
- Also checked: Vesic factors match the textbook table (phi 30 and 40 deg) to 1%; the Lunokhod cone formula from the abstract gives back k = 163 Pa/mm^1.86; closed-form overburden equals numerical integration to 1e-6.
- Network: this session's allowed hosts now include ntrs.nasa.gov, arxiv.org, ssd.jpl.nasa.gov, naif.jpl.nasa.gov and www.lpi.usra.edu (Jericho approved). LPI is behind a browser check, so the Lunar Sourcebook itself was not read; its tables are used only as quoted by the NASA paper.
- Tests: 12 new (tests/test_regolith.py). Full launcher run from a fresh folder: 105 run, 105 pass (Linux, Python 3). Also run with ResourceWarning as an error, to catch files left open (the Windows failure of 0.2.0): this found two leftovers, now closed: the frames-file read in ephem.py (0.3.0) and a test helper in test_geotiff.py. Neither affected results.
- Version 0.3.0 -> 0.4.0.

## 0.3.0 (2026-12-13) Claude (Opus 5.5), task T10b: real dated Sun
Jericho: "continue ... the code and maths come first".
- NEW `worldsim/ephem.py` (standard library only): reads NASA JPL/NAIF files directly: DE421 planet ephemeris (SPK, Chebyshev), Moon orientation consistent with DE421 (binary PCK) and the Moon frame file. Gives the Sun's direction in the same Moon frame as the LOLA maps (MOON_ME_DE421), with light time. Checked against NASA's own CSPICE toolkit (spiceypy 8.4.0, used only for the check): Sun distance identical to 0.000 km, direction within 0.0053 arcsec over 300 times 1950-2049. A transposed rotation found in this check (208 arcsec off) was fixed before anything used it. 35 microseconds per Sun position.
- NEW `site.illumination_dated` and `site.sun_in_grid_vec`: sunlight at a map cell over real dates: disk-weighted sunlight, share of time with any part of the Sun up, longest dark and longest sunlit stretches, and the dates of the darkest stretches.
- `tools/fetch_maps.py` also fetches the three NAIF files (19 MB) into `data/nasa/eph`. They come from the PyPI packages skyfield-data 7.0.0 and lunarsky 1.0.1.post2, which ship NAIF's files unchanged, because naif.jpl.nasa.gov is not reachable from every network; each file is checked against its SHA-256. `start.py` gets them with the maps.
- `tools/site_validation.py` adds a dated run (2026-01-01 to 2046-01-01, hourly) for both CR1 points at 2 m and 10 m, plus year-by-year numbers; `outputs/report.html` shows them.
- RESULTS, Connecting Ridge, 2026-2045, 2023 NASA maps:
  - Real Sun vs the mean-motion Sun: point 1, 2 m 87.84% vs 87.86%; 10 m 92.10% vs 92.17%. So the mean-motion Sun was not the cause of the remaining gap to the published 88.08%; that is terrain (T10d).
  - Longest darkness at point 1, 2 m (any part of the Sun up counts as light): per calendar year 4.50 to 4.71 days; published one-year value 4.58 days (S-MARCOFIGUERA-2014 sec. 5.4.1, year not stated). Inside. Longest sunlit stretch: 233.8 days in 20 years (published 231.8 d in its year). Longest dark stretches start 2037-10-18 and 2044-06-04 (4.71 d each).
  - Point 2 at 2 m: any part of the Sun up 92.27% of the time, the same number the Glaser et al. 2014 abstract gives for Connecting Ridge at 2 m (which point and which period it means was not read, so this is not counted as a pass). 10 m: 95.03% (abstract 95.65%).
  - Year to year, the 2 m sunlight at point 1 varies from 86.3% to 88.5%, so a one-year published value is only comparable for the same year.
  - At 10 m the longest darkness is 3.08 to 3.71 days per year.
- Tests: 6 new (tests/test_ephem.py): a small SPK file written in the test with known coefficients (exact values, segment change, out of range), the UTC/TDB offset, two Sun vectors against CSPICE values and the yearly range of the subsolar latitude (these two skip until the NAIF files are downloaded), and dated sunlight on a flat map with a made-up Sun (run lengths, fractions, partial disk). 93 run, 93 pass (Linux, Python 3), with the NAIF files present; 2 skipped without them.
- Time step 1 hour, so dark and sunlit stretch lengths are good to about +/- 1 hour (0.04 d). Stretches that run into the start or end of a year are cut there.
- Version 0.2.0 -> 0.3.0.

## 0.2.0 (2026-12-13) Claude (Opus 5.5): one-click start, newest NASA terrain, source re-check, audit
Jericho asked for: open without all the steps, keep all progress, update with every valid newer publication, check correctness.
- ONE CLICK: `START_HERE.bat` (Windows; `START_HERE.sh` elsewhere) runs `start.py`: all tests, the Earth/Moon model, fetches NASA terrain into `data/nasa/` if missing (asks once), the Connecting Ridge sunlight check, then writes and opens `outputs/report.html` (tests, Moon/Earth checks against references, sunlight vs mast height on every terrain map, open tasks). About 1-3 minutes after the first fetch.
- NEW `worldsim/geotiff.py`: stdlib reader for tiled/striped TIFF and BigTIFF with deflate or LZW compression and predictors 1/2/3. Fetches only the tiles it needs straight from NASA over HTTP range requests. Cross-checked against the tifffile library on four real NASA files: bit-identical (the only differences are cells a file declares as no-data, which we turn into NaN and tifffile does not).
- NEW `tools/fetch_maps.py`: NASA PGDA 2023 maps (S-BARKER-2023) 80 m whole + 20 m window, and the 2021 5 m mosaic window (S-BARKER-2021-MOSAIC). About 0.2 GB of network instead of 0.62 GB. `tools/fetch_lola.py` (2017 PDS grids) kept for comparison.
- RESULT, Connecting Ridge at 2 m, 20 years, on the 2023 maps: point 1 87.86% (published 88.08%, was 85.70% on the 2017 grids), point 2 88.06% (published 87.91%). One year: 88.29% vs 88.64%, 88.51% vs 88.51%. So most of the old 2.5-point gap was the old terrain, not the Sun model.
- RESULT, sharpest terrain (shape-from-shading 5 m, S-BERTONE-2025, 2.2 GB, read locally): 2 m drops to 79.5% (point 1) and 84.8% (point 2); 10 m gives 92.0%. Mast-height curve point 1: SfS 2/3/4/6/10/20 m = 79.5/86.4/89.4/91.3/92.0/92.8%; 2023 20 m map = 87.9/90.0/91.0/91.6/92.2/92.8%. From 6 m up all maps agree within 0.3 points (task T10d).
- Fine terrain matters only near the site: limiting the 20 m map to 10, 20, 40 or 80 km around CR1 changes the result by at most 0.01 points.
- SOURCES re-checked: CODATA 2022 G unchanged (no new input). Moon k2 updated to Goossens et al. 2024 monthly 0.024053 +/- 0.00022 (and yearly 0.025909 +/- 0.00070) in constants.py, Williams 2014 value kept as a record. Briaud et al. 2023 core recorded; with it the independent Moon mass is 0.99632 of GM/G (Weber 2011: 0.99492), I/MR2 0.39176 (0.39173): inside the existing band, layers.csv unchanged. Sidereal month 27.3217 -> 27.321661 d and synodic month now sourced (Lang 1992 via NASA). JPL GM, JPL radius, Earth-Moon distance could not be re-fetched (ssd.jpl.nasa.gov not reachable from the build machine).
- AUDIT (independent recomputations): sunlight by brute force (ray toward the Sun's exact azimuth, disk in 41 strips, 300 random times) 86.32% vs model 86.31%, worst horizon interpolation error 0.024 deg; Moon mass, I/MR2 and central pressure re-integrated with 200,000 shells: 7.345786e22 kg (model 7.345789e22), 0.39371 (0.39371), 5.588 GPa (5.589). Two-body period from GM sums 27.285 d (the 0.04 d to the real 27.32 is the Sun's pull, T11). Source-id cross-check found three ids in code with no DATA_SOURCES row (S-MOON-OBLIQUITY, S-FITZPATRICK, and the month lengths); fixed. No result changed from these.
- Version 0.1.0+t3 -> 0.2.0.
- FIX (same day, after Jericho's first Windows run): tests.test_geotiff test_window_matches_full failed on Windows only. The test kept the TIFF open while its temp folder was deleted; Windows refuses to delete open files, Linux allows it. Test now closes the file (`with TiffSource(...)`); TiffSource gained `with` support and closes its file if parsing fails. Checked on Linux with a hook that lists files still open when each temp folder is removed: old code 1, new code 0. 87 run, 87 pass.
- Tests: 8 new (tests/test_geotiff.py: deflate, LZW and BigTIFF with float predictor, uncompressed, window vs full, cache round trip, long LZW round trip, rejects Zstandard). 87 run, 87 pass (Linux, Python 3). One test helper I wrote was wrong (LZW encoder switched code width one entry early); fixed the test helper, not the reader, after the reader matched tifffile exactly on a real NASA LZW file.

## 0.1.0+t3+t1t15+t10c (2026-12-12) Claude (Opus 5.5), task T10c: is the 5 m bump near CR1 real?
- Answer: no. The ~18 m cone 50 m east of CR1 in LDEM_875S_5M rests on one laser shot (PDS shot-count map, 1 in that pixel). NASA PGDA's re-adjusted, cleaned 5 m site map (Barker et al. 2021, S-LOLA-PGDA-SITES) gives 1957.97 +/- 0.27 m there instead of 1976.0 m, and all 11 cleaned shots within 40 m are at 1956.5-1958.5 m.
- New `site.read_geotiff`: stdlib reader for uncompressed single-band GeoTIFF (strips or tiles, float or int, PixelIsArea/PixelIsPoint, nodata to NaN). Checked on the real PGDA file: CR1 height 1958.44 m vs 1958.50 m in the PDS 5 m grid.
- CR1 sunlight with the cleaned 5 m map as near field (then 20 m, then 80 m): point 1 86.03%, point 2 86.23% (2 m, 20 y) vs published 88.08% / 87.91%. 1 y: 86.53% / 86.77% vs 88.64% / 88.51%. 10 m: 92.13%.
- Terrain uncertainty from all 100 PGDA clones (`tools/site_clones.py`, `outputs/site_cr1_clones.json`): point 1 at 2 m 84.57 +/- 2.47% (95% 77.1-88.3), point 2 85.32 +/- 1.27% (95% 82.4-87.4); at 10 m both 92.1 +/- 0.03%. The published 2 m values sit inside (point 1) or just above (point 2) these bands, so at 2 m the remaining gap is the size of the terrain uncertainty. At 10 m terrain barely matters, so 10 m is where the Sun model (T10b) can be tested.
- `tools/site_validation.py --pgda SURF_TIF` adds the cleaned-map results and the bump height to outputs/site_cr1.json.
- Tests: 4 new (GeoTIFF strips, PixelIsPoint, tiles vs strips, nodata). 79 run, 79 pass (Linux, Python 3). No existing test changed.

## 0.1.0+t3+t1t15+t10a2 (2026-12-12) Claude (Opus 5.5), task T10a: sunlight on real LOLA terrain
- Downloaded LOLA south-pole grids LDEM_85S_20M, LDEM_80S_80M, LDEM_875S_5M from the PDS Geosciences Node (S-LOLA-GDR-POLAR). Data files are NOT in the project (2.4 GB); `tools/fetch_lola.py DATA_DIR` gets them (stdlib, checks sizes against labels).
- `site.py`: `read_pds3_img` now reads a window (`window=(row0, n_rows, col0, n_cols)`) and keeps int16 grids as int16 with `h_scale` (full 20 m grid loads in 0.5 s, 0.46 GB). New `read_pds3_around`, `xy_south_polar`, `TerrainGrid.xy_of_latlon/contains_xy/cell_of_xy`, and `horizon_profile_multi` (nested grids, finest first, falls back to coarser grids along each ray).
- BUG FIX: LOLA labels put the reference radius in OFFSET (HEIGHT = DN x SCALING_FACTOR). The reader added it, so heights were radii. Now OFFSET equal to A_AXIS_RADIUS is treated as the reference radius; any other OFFSET is still added. The existing round-trip test expectation changed from 11 x 2 + 1737400 to 11 x 2 (behaviour fix, not a loosened tolerance). Horizons were unaffected (a constant cancels).
- Sanity on the real grid: pole at +1290 m (Shackleton rim), Shackleton floor -2872 m about 10 km away, CR1 ridge +1958 m.
- New `tools/site_validation.py` writes `outputs/site_cr1.json`. Result (20 m + 80 m grids, 720 azimuths, mean-motion Sun, 2 m observer): CR1 point 1 85.70% (20 y) vs 88.08% published, 86.18% (1 y) vs 88.64%; point 2 85.19% vs 87.91%, 85.73% vs 88.51% (S-MARCOFIGUERA-2014). Difference -2.4 to -2.8 points (about 3% relative). CR1 at 10 m: 92.11%.
- Sensitivity: obliquity 1.50 / 1.543 / 1.59 deg gives 86.21 / 85.70 / 85.17%. Neighbouring 20 m cells within 100 m range 85.3-88.2%. 80 m grid beyond 85 S changes CR1 by under 0.01 point. 5 m near field gives 76.1% because of one cone (T10c).
- Tests: 8 new (window read, int16 scale, OFFSET rule, pole at grid centre, projection round trip, LOLA grid edges, nested-grid fallback, nested vs single grid). 75 run, 75 pass (Linux, Python 3). One test I wrote was wrong (assumed the 85 S edge falls exactly on a pixel; LOLA rounds grid sizes to 16 px), fixed the test.

## 0.1.0+t3+t1t15+t10a (2026-12-12) Claude (Opus 5.5), task T10 part 1: site terrain and sunlight method
- New `worldsim/site.py` (stdlib): `TerrainGrid` (polar stereographic heights), `read_pds3_img`, `slope_deg`/`slope_map`, `horizon_profile` (ray marching, bilinear heights, curvature drop d^2/2R), `sun_vector`/`sun_in_grid` (mean-motion Sun in the Moon body frame; local frame from the inverse projection), `visible_sun_fraction` (solar disk segment), `illumination_fraction` (long-run, six eclipse years).
- New `tests/test_site.py`: 15 tests on exact cases (tilted planes, flat pole lit 50%, crater floor always dark, high peak always lit, a wall blocks one azimuth, sun azimuth vs longitude, PDS3 round trip).
- Not done: no real LOLA terrain yet (download host blocked from this sandbox), no GeoTIFF reader, Sun is not an ephemeris. Tasks T10a, T10b.
- Tests: 67 run, 67 pass (Linux, Python 3). No existing tolerance changed.

## 0.1.0+t3+t1t15 (2026-12-12) Claude (Opus 5.5), tasks T1 and T15: GRAIL crust, independent Moon mass
- `data/layers.csv` moon rows: crust 2550 kg/m3, 38.5 km (S-GRAIL-CRUST; was 2550/40 km S-ASSUMED). Inner core 240 km at 8000 kg/m3 and outer core 330 km at 5100 kg/m3 (S-WEBER-2011; densities were 7500/5000 placeholder). Partial-melt layer 3360 kg/m3 (still S-ASSUMED, was 3400). Mantle still solved, now 3378.6 kg/m3 (was 3382.1).
- New body `moon_independent` in layers.csv and `bodies.build_moon_independent()`: same geometry, mantle fixed at the GRAIL mantle grain density 3360. Nothing fitted.
- New `worldsim/interior_check.py`: seeded Monte Carlo (4000 samples, stdlib) over published radii/densities. Spreads marked ASSUMED where no source gives one.
- Result: independent mass / (GM/G) = 0.99492; model 95% band 0.9791-1.0114, so the measured mass is inside. I/MR2 with measured mass 0.39173 vs GRAIL 0.39300 (at 1737.4 km), inside band 0.38560-0.39830.
- Finding: the mass-fitted Moon gives I/MR2 0.39371, 0.18% above GRAIL (about 60 sigma of the measurement). Old test tolerance 0.01 hid this; recorded as a pinned test and task T15b.
- Finding: JPL radius 1737.4 +/- 0.1 km vs LOLA 1737.151 km differ by 2.5 sigma (task T3d). Model surface unchanged.
- `constants.py`: R_MOON_LOLA_M, GRAIL I/MR2 with sigma and reference radius, `moon_i_mr2_grail_at()`, GRAIL mean density.
- Report and summary.json show the independent check. Moon outputs moved: central pressure 5.50 -> 5.59 GPa, C/MR2 0.39370 -> 0.39371. Surface gravity unchanged (1.62422).
- Tests: 11 new, 52 run, 52 pass (Linux, Python 3). No existing tolerance changed.

## 0.1.0+t3 (2026-12-12) Claude (Opus 5.5), task T3: reference constants
Built on the 0.1.0 copy (Jericho chose this; the master is v0.1.2/0.1.3). Use `patches/T3_reference_constants.diff` to apply to the master.
- `constants.py`: Moon GM (JPL DE440, 4902.800 +/- 0.001 km3/s2) and Earth GM (DE440, 398600.435507 km3/s2) are now the primary inputs. `M_MOON_KG` and `M_EARTH_KG` are derived as GM/G with CODATA G = 6.67430(15)e-11. Added sigmas for G, Moon GM, Moon radius, and JPL's Moon mean density.
- Added `mass_from_gm()` and `surface_gravity_from_gm()`, which carry standard uncertainties (independent inputs, quadrature).
- Moon mass 7.342e22 -> 7.345789e22 kg (+0.0516%). Old value kept as `M_MOON_LEGACY_KG`; NASA fact sheet 7.346e22 kept as `M_MOON_NASA_FACTSHEET_KG`. Neither is used by the model.
- Earth mass 5.9722e24 -> 5.97217e24 kg (GM/G). Earth model outputs unchanged (the Earth model is not tied to this constant).
- Moon outputs moved: surface gravity 1.62338 -> 1.62422 m/s2 (now equals GM/R2), solved mantle density 3380.21 -> 3382.11 kg/m3, central pressure 5.498 -> 5.503 GPa, C/MR2 0.39370 (unchanged to 5 digits), barycentre 4667.5 -> 4669.9 km.
- The mantle density is still SOLVED to close the mass, so the mass match is not a test of the interior (T15).
- Tests: 8 new (GM/G, mass sigma 1.65e18 kg, fact-sheet agreement, legacy offset, g = GM/R2 = 1.624219 +/- 0.000187, JPL density within 2 sigma, Earth mass, model g vs GM/R2). 41 run, 41 pass. No existing tolerance changed.
- Sources verified this session: JPL satellite physical parameters and astrodynamic parameters pages, NASA Moon and Earth fact sheets. CODATA G not re-fetched.
- New tasks T3b (remaining unsourced constants), T3c (NASA "By the Numbers" mass), T15 written out.

## 0.1.0 (2026-11-14) Claude (Sonnet 5.5), first build
- Built the layered body model, composition conversion, atom counting, hemispheres, Earth-Moon geometry and moon base hooks.
- Earth uses PREM density polynomials plus a 100 km exponential atmosphere. Moon is a placeholder scaffold with the mantle density solved to match the Moon's mass.
- Derived the Earth core composition by mass balance from the bulk and mantle tables (oxygen, magnesium, aluminium, calcium, sodium, potassium, titanium clamped to zero).
- Copied the earlier moon base master list and gravity-loads script into `data/moon_base/`.
- Tests: 33 run, 33 pass. One test I wrote was wrong (its inputs never produced a negative value); fixed the test, not the code.
- Portability check: bundled the project, rebuilt it in a fresh folder, 33 of 33 tests pass there and the results file matches. The unbundler refuses `..` paths and will not overwrite without `--force`. The bundler adds one trailing newline to files that lack one (`tests/__init__.py`, `outputs/summary.json`).
- Fixed during the check: the bundler wrongly refused `PROMPT_FOR_NEXT_AI.md` because its format example contained marker text; it now rejects only lines that START with a marker, and the example is indented.
- Open: see TASKS.md (T1-T14). Biggest gaps: verify Moon data (T1-T3), core light elements (T4).
