# Jericho WorldSim 0.5

WorldSim models a layered Earth, a family of lunar interiors and an Earth–Moon reference orbit. It can run offline on its own with Python 3.10 or newer using the standard library. Its separate [context export](worldsim/export_context.py) is optional.

## Explore the saved results

After cloning or extracting the repository, open the local HTML files in a modern browser. GitHub's source preview shows code.

| Page | What to explore |
|---|---|
| [Crust](outputs/Crust.html) | Compare four GRAIL models across both hemispheres. Select a location and save its latitude profile. |
| [Surface](outputs/Surface.html) | Inspect NASA LOLA elevations, rotate the globe and compare radius conventions. |
| [Interior](outputs/Moon.html) | Compare the same radius in 84 spherical models and export a radial profile. |
| [Run report](outputs/report.html) | Review Earth, the default Moon, the terrain, dated sunlight and regolith diagnostics. |
| [Numerical report](MOON_REPORT.md) | Check assumptions, constraints, sensitivities and discrepancies. |

## Reproduce

From this directory in a fresh checkout, run the following commands.

    python -m unittest discover -s tests -t .
    python -m worldsim
    python -m worldsim.export_context

The model rebuilds the Earth and Moon profiles, the lunar comparisons and all three explorers. Use `python start.py --quick --no-download --no-open` to regenerate the summary page without fetching files or running the site calculation. This replaces generated reports. An offline run without optional inputs skips cache-dependent checks and may show fewer site and soil results than the saved run.

For the optional full site calculation use `python start.py` or the Windows launcher [START_HERE.bat](START_HERE.bat). It requests any missing terrain and ephemeris files. The raw site maps, survey data and JPL kernels stay in the local cache. [Data sources](DATA_SOURCES.md) identifies provenance. [The Moon report](MOON_REPORT.md) has separate commands for raw GRAIL and global LOLA data.

## What the numbers mean

The default Earth uses radial PREM density layers and tracks zone-level element totals. Earth hemispheres are symmetric in the baseline. The reference Moon solves one mantle density to reproduce mass. The extra scenarios fit two constraints and remain separate from this baseline. The reference orbit uses a two-body formula. The site analysis uses a dated ephemeris.

Read the [handoff](HANDOFF.md) and [open questions](TASKS.md) for scope. Files under history record an older handoff. Their task lists and earlier claims describe that stage of the project. No construction, mission-safety or site-selection decisions should rely on these calculations.
