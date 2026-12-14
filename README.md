# Immortalis

**Work in progress** &middot; This project studies how gravity shapes matter at two scales. **UniverseSim** follows gravity, particles and gas in a cosmological volume. **Jericho WorldSim** models Earth, the Moon and lunar terrain. A small optional exchange compares their units and epochs. Both models retain their own state, coordinates, tests and source data.

The long-term goal is to connect these scales through a tested physical history. For now the cosmological calculation stops at redshift 2, about 10.51 billion model years before the present-day Moon used here. [The exchange report](Exchange/README.md) measures the gap and keeps the simulations independent.

## Start a review

| Question | Where to look |
|---|---|
| How well do two simulation engines agree? | [Three-seed comparison](UniverseSim/RESULTS.md) and [independent checks](UniverseSim/CROSSCHECK.md) |
| What did the Moon data constrain? | [Lunar models, fitted values and discrepancies](WorldSim/MOON_REPORT.md) |
| What still fails? | [Research status](STATUS.md), [universe priorities](UniverseSim/ROADMAP.md) and [WorldSim questions](WorldSim/TASKS.md) |
| Can I reproduce the checks? | [Data inventory](DATA.md), [UniverseSim commands](UniverseSim/REPRODUCE.md) and [WorldSim setup](WorldSim/README.md) |

## Open the simulations

Clone the repository or download and extract its ZIP. Open the following HTML files locally in a recent browser. The interactive views work offline. GitHub displays the HTML source.

| Simulation | Open locally | What you can inspect |
|---|---|---|
| [UniverseSim](UniverseSim/README.md) | [Immortalis](UniverseSim/runs/Immortalis.html) | Replay 25 stored epochs. Compare gas and cold density fields with RAMSES at three resolutions. |
| [WorldSim](WorldSim/README.md) | [Lunar crust](WorldSim/outputs/Crust.html) | Compare the near and far sides, switch among four crust maps and export a cross section. |
| WorldSim | [Lunar surface](WorldSim/outputs/Surface.html) | Inspect LOLA topography, radius conventions and profile samples. |
| WorldSim | [Lunar interior](WorldSim/outputs/Moon.html) | Explore 84 spherical models and compare gravity, density and pressure. |
| WorldSim | [Run report](WorldSim/outputs/report.html) | See the Earth and Moon model, sunlight calculations and soil checks. |

## What the evidence supports

**UniverseSim 8.5 development** passed the smooth two-component pilot checks. Across three matched seeds, density and velocity comparisons passed the project criteria at wavelengths of 40–160 comoving Mpc. The 20–40 Mpc band fails spatial refinement. Cold gas pressure is sensitive to numerical choices. The simulation cannot support temperature predictions. See [measured results](UniverseSim/RESULTS.md), [independent checks](UniverseSim/CROSSCHECK.md) and [reproduction commands](UniverseSim/REPRODUCE.md).

**WorldSim 0.5** reproduces the 15 supplied T15 results byte for byte. Eight additional fits use four [GRAIL crust maps](https://doi.org/10.5281/zenodo.997347). The far side averages 7.95–8.84 km thicker than the near side in those models. Mass and the solid moment of inertia constrain the fitted mantles. The [Moon report](WorldSim/MOON_REPORT.md) documents nonuniqueness, a south-pole data discrepancy and the unresolved radial benchmark.

**[Exchange](Exchange/README.md)** checks metadata and reports why the simulations cannot yet share live dynamics. The final cosmological sample is at redshift 2. No lunar site, orbit, temperature or position is inferred from that volume.

## Verify a clean checkout

From the repository root, with Python 3.11 or newer, run the following for the file inventory and the paired metadata. This needs only the standard library.

    python tools/verify.py

Each project can also be used separately. See [WorldSim setup](WorldSim/README.md) and [UniverseSim setup](UniverseSim/README.md) for their own environments and tests. The numerical comparisons read the stored spectra, so a fresh solver build is optional.

The [UniverseSim test log](UniverseSim/TESTS_85.txt) records 219 passing tests with the native kernels enabled. WorldSim passed 183 tests with the full site cache. An offline checkout passed 180 and skipped the three checks that require external data. These are software checks. Their scope is narrower than the physical questions above.

## Project records

- [Research status](STATUS.md) records completed and interrupted work. [Universe roadmap](UniverseSim/ROADMAP.md) and [WorldSim questions](WorldSim/TASKS.md) keep the plans separate.
- [Original inputs](Originals/README.md) retain the supplied files and prior source material for comparison. Historical instructions are documents of earlier work.
- [Data inventory](DATA.md) explains which measurements are in Git, how to check the optional large archives and how to reproduce external inputs.
- [Source and rights notes](SOURCES.md) record upstream dependencies, scientific references and data attribution.
