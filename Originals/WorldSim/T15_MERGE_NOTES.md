# T15 merge notes (for the v0.1.3 master)

Written 2026-12-13 by Claude (Opus 5.5) on the 0.1.0+t3 copy. T15 part 1 adds only NEW files,
so it should not conflict with the master's code. Read this, then apply.

## 1. Drop in the new files
From the project root of the master (PowerShell or any shell):

    python tools/unbundle.py T15_REPLY.txt --dest .

`unbundle.py` refuses to overwrite, so if any of these already exist it stops and names them.
New files:
- `worldsim/moon_interior.py`
- `data/moon_interior_models.csv`
- `data/moon_crust_scenarios.csv` (part 2: crust density with depth)
- `tests/test_moon_interior.py`
- `T15_MERGE_NOTES.md` (this file)

Then run:

    python -m unittest discover -s tests -t .      # master had 44; expect 70, all passing
    python -m worldsim.moon_interior               # prints the comparison, writes 3 files to outputs/

## 2. Compatibility (already handled in the code)
- Moon GM: `moon_mass_target_kg()` accepts the master's `GM_MOON_KM3_S2` (km3/s2) or this copy's
  `GM_MOON_M3_S2` (m3/s2). A test covers the master's name.
- It also needs `G` and `R_MOON_M` from `constants.py`, and `bodies.build_moon()` for the scaffold
  comparison. The scaffold's fluid layer is found by the name containing `outer_core`.
- GRAIL reference values live at the top of `moon_interior.py` with their source ids, so
  `constants.py` does not have to change. Move them there later if you prefer.

## 3. Text to add to the master's docs (hand edit; I do not have the master's copies)
**TASKS.md:** mark T15 part 1 done and add T15b (approval gate: switch the default Moon to the
two-constraint mantle; choose crust density 2550 vs 2760 first), T15c (read Weber 2011 Table S2 and
Garcia 2011 Table 6; explain Garcia If/Im 7.9e-4 vs printed 7.7e-4), T15d (surface radius 1737.4 vs
LOLA 1737.151 km), T15e (E/M composition families need a phase-equilibrium model to become density).

**DATA_SOURCES.md:** the master already has `S-WILLIAMS-2014` and `S-WEBER-2011` rows. Extend
`S-WILLIAMS-2014` with what this task read (Is/MR2 = 0.392728 +/- 0.000012 at R = 1738 km, solid
Moon excludes the fluid outer core, Table 6 core fractions, Sect. 7 core densities 5100 and 5171,
40 km crust at about 2760). Add `S-GARCIA-2019`, `S-WEBER-2011-S2-RELAYED`,
`S-GARCIA-2011-T6-RELAYED` and `SOLVED-MASS-AND-MOI`; copy the rows from this copy's DATA_SOURCES.md.

**Weber inner core:** the master's DATA_SOURCES calls Weber's inner core density (7500) an assumed
placeholder. Williams 2014 Table 6 (Mi/M = 0.0063 for a 240 km inner core) implies about 8000 kg/m3,
matching what Perplexity relayed from Weber's Table S2. Worth correcting in `data/layers.csv`.

**CHANGELOG.md:** copy the `0.1.0+t3+t15` entry from this copy and retitle it for the master's version.

**tools/update_state.py (optional):** change the task pattern to `(T\d+[a-z]?)` so T15b and T15c
are listed separately instead of collapsing into T15.

## 4. What T15 found (short)
- Part 2 (crust): GRAIL's 2550 kg/m3 is the shattered top few km. Crust profiles whose porosity closes
  with depth (Han 2014, Besserer 2014) average 2740-2786 kg/m3 and keep the solved mantle in the ISSI
  range; uniform 2550 over a 40-43 km crust is the one choice that fails. Add S-HAN-2014,
  S-BESSERER-2014 to DATA_SOURCES.md and extend the existing S-WIECZOREK-2013 row
  with the details in this copy's row.
- The scaffold Moon matches the mass only because its mantle is solved to it. Its solid-Moon moment
  of inertia is 0.39331 against GRAIL's 0.392728 +/- 0.000012: 48 sigma too high.
- A straight-line mantle solved from mass AND moment (Weber core, 40 km crust at 2760 kg/m3) gives
  3320 kg/m3 under the crust and 3468 at the core. Garcia's relayed profile (3312 to 3442) was not an
  input and lands close.
- With a 2550 kg/m3 crust the solved uppermost mantle is 3369 to 3385, outside the ISSI 3150-3360 range.
- Correction: the 2026-11-16 spreadsheet's "seismic layers close the mass without fitting" is wrong.
  Both published models were tuned to the mass and moment (Williams 2014 Sect. 7).
