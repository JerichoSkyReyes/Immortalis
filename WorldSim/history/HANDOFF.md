# HANDOFF: read this first

You are one of several AIs working on the same project, passed hand to hand by a
human (Jericho). This file tells you what exists, what to trust, and how to return work.

## The goal
Simulate Earth first, layer by layer and element by element (core, mantle, crust,
ocean, atmosphere, hemispheres), then the Moon, then use both as the foundation for
the first Jericho moon base. Earth comes first because every Moon method (layers,
composition, gravity, pressure) is built and tested on Earth, where the reference data is best.

## Run it (Python 3.10+, standard library only, no installs)
Jericho: double-click `START_HERE.bat`. It does everything below and opens `outputs/report.html`.
```
python3 start.py                                 # same as START_HERE.bat (--yes, --no-download, --quick, --no-open)
python3 -m worldsim                              # full run, prints a report, writes outputs/
python3 -m unittest discover -s tests -t .       # 87 tests, must stay green
python3 tools/update_state.py                    # refresh project_state.json before handoff
python3 tools/make_bundle.py                     # one pasteable text file of the project
```

## Where things stand (v0.1.0 + T3 patch)
| Check | Model | Accepted value |
| --- | --- | --- |
| Earth mass | 5.9732e24 kg | 5.9722e24 kg |
| Earth surface gravity | 9.822 m/s2 | about 9.82 |
| Earth central pressure | 364.1 GPa | 363.85 GPa (PREM) |
| Earth C/MR2 | 0.3308 | 0.3307 |
| Earth atoms, tracked | 1.38e50 | order 1e50 |
| Moon mass | 7.3458e22 kg | = JPL GM / CODATA G; the main model is solved to match it |
| Moon mass, independent (T15) | 0.9949 x GM/G | inside the model's own 95% band 0.979-1.011 |
| Moon I/MR2 | 0.39371 fitted, 0.39173 independent | 0.39300 +/- 0.000012 GRAIL at 1737.4 km (fitted model is 60 sigma off: T15b) |
| Moon surface gravity | 1.6242 m/s2 | GM/R2 = 1.62422 +/- 0.00019 (JPL DE440) |
| Earth-Moon period | 27.28 days | 27.32 days sidereal |

Earth is solid. The Moon's crust (GRAIL) and core (Apollo seismic) are now sourced; the mantle
and partial-melt densities and all Moon compositions are still placeholders. Do not present
Moon composition as verified.

## Map
| Path | What it is |
| --- | --- |
| `data/layers.csv` | radial layers per body: radii, density model, zone, source, confidence |
| `data/composition_inputs.csv` | element/compound tables per zone, with source and confidence |
| `data/elements.csv` | the 19 elements tracked so far, with molar masses |
| `data/moon_base/` | the earlier moon base master list (58 rows) and gravity-loads script |
| `worldsim/body.py` | layered sphere: mass, gravity, pressure, moment of inertia |
| `worldsim/composition.py` | table to element mass fractions; derives the Earth core by mass balance |
| `worldsim/atoms.py` | atoms per element per zone |
| `worldsim/hemispheres.py` | lat/lon grid, hemisphere splits, `lateral_scale` hook for 3D data |
| `worldsim/earthmoon.py` | barycentre, orbital period, tides |
| `worldsim/site.py` | terrain grids, LOLA reader, slope, horizons (nested grids), sunlight and GeoTIFF reader (T10; real-terrain check T10a/T10c: CR1 within terrain uncertainty) |
| `worldsim/ephem.py` | JPL DE421 / Moon orientation reader: dated Sun direction in the LOLA map frame (T10b) |
| `worldsim/regolith.py`, `tools/regolith_validation.py` | lunar soil mechanics (T16) and its check against the open lunar regolith database |
| `start.py`, `START_HERE.bat` | one-click: tests, model, NASA terrain fetch, sunlight check, results page |
| `worldsim/geotiff.py` | reads NASA compressed GeoTIFFs, fetching only needed tiles over HTTP |
| `tools/fetch_maps.py`, `tools/site_validation.py` | fetch NASA 2023 terrain and the JPL Sun/Moon files (SHA-256 checked) and rerun the CR1 sunlight check (all terrain maps found) |
| `tools/fetch_lola.py`, `tools/site_clones.py` | old 2017 PDS grids, and the 100-clone terrain-uncertainty run |
| `worldsim/interior_check.py` | uncertainty band for the independent Moon interior (T15) |
| `worldsim/moonbase.py` | regolith cover, shielding depth, habitat loads from the Moon's own gravity |
| `tests/test_worldsim.py` | checks against accepted values |
| `TASKS.md` | open work, numbered T1... pick one |
| `DATA_SOURCES.md` | every source id used in the CSVs, with what it did and did not give us |
| `CHANGELOG.md` | add an entry every time you change anything |

## Rules for every AI
1. **No invented data.** Every number in a CSV has `source_id` and `confidence`
   (`high`, `medium`, `low`, `derived`). If you cannot verify a value, mark it `low`
   and add a task. Never raise a confidence level without reading the source.
2. **Tests stay green.** If a test fails, find out why before changing a tolerance and
   write the reason in CHANGELOG.md. Tolerances come from the reference value's precision.
3. **Standard library only** unless a task says otherwise. Any AI must be able to run this with no setup.
4. **SI units** in code. Unit suffixes in names (`_m`, `_kg`, `_km`, `_GPa`). CSV columns that are not SI say so in the name.
5. **Do not rename or move files** without recording it in CHANGELOG.md; other AIs hold copies.
6. **Handoff checklist:** tests green, `tools/update_state.py` run, CHANGELOG entry added, TASKS.md updated.

## Known limits (be honest about these)
- **"Every atom" means counted, not placed.** Earth has about 1e50 atoms. The model counts atoms per
  element per zone from composition tables; it does not place atoms. Only the 19 listed elements are
  tracked. Untracked mass is reported: about 0.2% of Earth overall (mantle 0.3%, crust 1.5%, core 0%).
- **The model is spherically symmetric.** Every hemisphere comes out as exactly half. 3D variation
  goes in `hemispheres.lateral_scale` (task T6).
- **The derived core has no oxygen.** Subtracting the mantle from bulk Earth gave negative oxygen
  (rounding noise in the published tables), clamped to zero. Real cores probably hold light elements.
  Result: Fe 86%, Ni 5%, S 3%, Si 3%. Task T4.
- **PREM models a global 3 km ocean.** The real ocean covers 71% of the surface. Mass is close (1.56e21 kg).
- **Reference constants.** Moon and Earth masses are derived from JPL DE440 GM divided by CODATA G (T3, verified 2026-12-12). The Earth-Moon distance, sidereal period and C/MR2 reference values are still from general knowledge (T3b).
- **Moon crust** is one global shell, 38.5 km, the middle of GRAIL's 34-43 km average. Real thickness varies by site.

## Passing the project to an AI that cannot read files
Use `tools/make_bundle.py`, paste `PROJECT_BUNDLE.txt` plus `PROMPT_FOR_NEXT_AI.md` into the chat.
Ask it to reply with only changed files in the same `=== BEGIN FILE ===` format. Rebuild with
`python3 tools/unbundle.py reply.txt --dest merged_folder`, review the diff yourself, run the tests,
and copy over what you accept. The unbundler refuses unsafe paths and will not overwrite without `--force`.
