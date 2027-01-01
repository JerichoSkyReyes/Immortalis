# Data and reproducibility

A public checkout includes the sources, original project snapshots, reduced numerical results, recorded test outputs, plots and interactive HTML files. Start with the [status table](STATUS.md) for the scope of the evidence. The HTML files run locally without downloading the optional data.

## What is included

- [UniverseSim runs](UniverseSim/runs) hold the Fourier coefficients and diagnostics for comparing engines, initial conditions and resolution. Archive hashes identify individual inputs, snapshots and endpoints. Use [the reproduction guide](UniverseSim/REPRODUCE.md) to check the decisions from these measurements or regenerate experiments.
- [Early-universe data](UniverseSim/runs/early_universe/README.md) holds the curves, published measurements and comparisons behind [the early-universe viewer](UniverseSim/runs/EarlyUniverse.html) as 34 CSV files and one JSON file, with the unit and meaning of every column. The `*_check.json` records keep full precision.
- [The run to today](UniverseSim/runs/today/README.md) holds the tables behind [its viewer](UniverseSim/runs/Today.html) as 11 CSV files and one JSON file. The maps are inside the viewer. [today_check.json](UniverseSim/runs/today_check.json) keeps what every comparison needs, with a SHA-256 of the maps. The places and speeds of the 16.8 million particles today (400 MB) are not kept. They can be made again from the random numbers as [REPRODUCE.md](UniverseSim/REPRODUCE.md#run-the-box-on-to-today) says.
- [The halo up close](UniverseSim/runs/milky_way/README.md) holds the tables behind [its viewer](UniverseSim/runs/MilkyWay.html) as twenty CSV files and one JSON file. The maps are inside the viewer. [milky_way_check.json](UniverseSim/runs/milky_way_check.json) keeps the halo of every run, its growth, its profile and its small clumps, with a SHA-256 of the maps. The places and speeds of the particles at 63 dates (26 GB) are not kept. They can be made again as [REPRODUCE.md](UniverseSim/REPRODUCE.md#run-one-halo-again-in-fine-detail) says.
- [The small galaxies in it](UniverseSim/SATELLITES.md) have eight of these files and a record of their own. [satellites_check.json](UniverseSim/runs/satellites_check.json) keeps every small clump that came into each halo, with its largest mass, its place and its speed, and a SHA-256 of two more maps. The particles of these runs (9 GB) are not kept either. They can be made again from the ones above as [REPRODUCE.md](UniverseSim/REPRODUCE.md#give-the-halo-a-galaxy-and-its-clumps-stars) says. The 67 known satellites of the Milky Way are in [satellites.csv](UniverseSim/validation/satellites.csv), from the Local Volume Database.
- [WorldSim evidence](WorldSim/evidence) includes the input ledger, the supplied T15 table, global map statistics and reduced grids used by the explorers. [WorldSim outputs](WorldSim/outputs) include fitted profiles and the recorded site calculation. [Data sources](WorldSim/DATA_SOURCES.md) and [the Moon report](WorldSim/MOON_REPORT.md) describe the upstream models and acquisition procedures.
- [The Moon map](WorldSim/README.md#moon-map) is built from two evidence files: evidence/moonmap_rasters.json (10.5 MB of packed LOLA heights, NASA polar sunlight, Earth visibility and permanent shadow) and evidence/moonmap_places.json (1.3 MB of IAU feature names and Lunar Prospector composition). The 375 MB of NASA, USGS and PDS files they come from are pinned by SHA-256 in WorldSim/worldsim/moonmap.py and kept in WorldSim/data/nasa, outside Git.
- [Exchange](Exchange) holds two source-checked context records and their comparison. It exchanges no evolving state.

## Optional data outside Git

The [archive index](data_index.json) records exact lengths and SHA-256 digests of two local archives and all 261 members. The archives are retained separately from this public checkout. A reviewer can regenerate equivalent inputs from the linked instructions. Compiler versions, timestamps and floating-point differences can change byte-level hashes.

| Local archive | Files | Compressed bytes | Contents |
|---|---:|---:|---|
| Immortalis-8.5-arrays.zip | 156 | 1,209,088,741 | 25 frames and one endpoint per run for six primary runs at 32³, 64³ and 128³ |
| Immortalis-8.5-RAMSES.zip | 105 | 1,235,546,850 | Initial fields, namelists, logs and five sets of mesh, gas and particle measurements at each of the three resolutions |

Run the following from the repository root if you have the original archives together in a folder.

    python tools/verify.py --archives ../Immortalis-data

After validation, extract the arrays ZIP at the repository root and the RAMSES ZIP into a separate empty scratch directory. The resulting paths start with `UniverseSim/runs/arrays/` and `cases/` respectively. The optional command `python -m validation.verify_release --archives` from UniverseSim checks the arrays against the run records. To package newly regenerated arrays and primary reference cases, use `python tools/archive_runs.py ../new-data --cases ../scratch/cases` from the root. Keep the resulting index with those archives.

The [WorldSim cache inventory](world_cache_index.json) describes the files used by the full local site run. It contains file names relative to WorldSim/data/nasa, sizes and digests only. The large raw elevation maps, JPL kernels and external regolith database are omitted. The WorldSim launcher can request missing inputs. The offline suite skips 17 data-dependent tests without this cache.

## Check a development snapshot

The [refinement measurements](UniverseSim/REFINEMENT.md) and [lunar orbit reference samples](WorldSim/README.md#lunar-orbit-check) are included. The small matched128_on64.npz measurement comes from the seed-42 endpoint in the original arrays ZIP. The orbit reference file contains four short samples from DE421. The public checkout can replay both analyses offline.

For maintainers, stage the specific files you have reviewed before updating the inventory. From the root run the following steps in order. The index tool rejects unstaged changes to tracked files. It does not add new files automatically.

    python tools/checksums.py --write
    python tools/verify.py
    git add -- SHA256SUMS
    python tools/checksums.py

## How to check changes

Run `python tools/verify.py` in a fresh checkout with Python 3.11 or later. The file inventory covers the tracked snapshot except for SHA256SUMS itself. Rebuilding model outputs may change these files. Preserve a clean copy for comparisons. Checksums detect changes to the recorded bytes. Repeating a numerical experiment is a separate test.
