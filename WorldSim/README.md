# Jericho WorldSim 0.5

WorldSim models a layered Earth, a family of lunar interiors and an Earth–Moon reference orbit. It can run offline on its own with Python 3.10 or newer using the standard library. Its separate [context export](worldsim/export_context.py) is optional.

## Explore the saved results

[Open the website on a phone or computer](https://jerichoskyreyes.github.io/Immortalis/). For local use, open [START_HERE.html](../START_HERE.html) at the top of the full repository, or open the pages in [outputs](outputs) directly. These work offline after extraction. The source folder contains `.html.in` templates.

| Page | What to explore |
|---|---|
| [Crust](outputs/Crust.html) | Compare four GRAIL models across both hemispheres. Select a location and save its latitude profile. |
| [Surface](outputs/Surface.html) | Inspect NASA LOLA elevations, rotate the globe and compare radius conventions. |
| [Interior](outputs/Moon.html) | Compare the same radius in 84 spherical models and export a radial profile. |
| [Run report](outputs/report.html) | Review Earth, the default Moon, the terrain, dated sunlight and regolith diagnostics. |
| [Numerical report](MOON_REPORT.md) | Check assumptions, constraints, sensitivities and discrepancies. |

## Lunar orbit check

[T11](TASKS.md) compares the Moon's predicted position relative to Earth with [JPL DE421](DATA_SOURCES.md). Run `python -m worldsim.orbit` offline to replay all four 28-day windows from the [reference samples](evidence/orbit_de421.json). With the original kernel available, `python -m worldsim.orbit --kernel data/nasa/eph/de421.bsp` also checks the kernel digest and resamples the data. Both commands leave the default two-body report unchanged.

Each window starts at 12:00 TDB on the first day of the listed month in 2025. Both models start from the same positions and velocities estimated from the start and four earlier samples, 300 seconds apart. The [integrator](worldsim/orbit.py) evolves Newtonian point masses in kilometres and seconds on nonrotating J2000 axes, subtracting Earth's acceleration. No later DE421 data enter the integration. The table compares the 3D position difference at each of the next 28 daily epochs. RMS means the square root of the mean squared distance.

| Start | Two-body RMS (km) | Three-body RMS (km) | Three-body maximum (km) | Maximum 2 h to 1 h change (m) |
|---|---:|---:|---:|---:|
| January | 13,710 | 0.683 | 0.955 | 9.54 |
| April | 14,661 | 0.895 | 1.497 | 8.09 |
| July | 29,471 | 0.796 | 1.282 | 8.26 |
| October | 28,395 | 0.737 | 1.043 | 9.65 |

The one-hour Runge–Kutta solution includes the Sun's differential pull. The two-body control omits it. Halving the step from four to two hours, then two to one, reduced the RMS change by a factor of about 17. Reducing the step from one hour to 30 minutes changed daily positions by at most 0.581 m. The next reduction to 15 minutes changed them by at most 0.036 m. At 15 minutes the largest difference from DE421 was still about 1.497 km. Doubling the initial velocity sampling interval changed daily positions by at most 0.026 m.

DE421 supplies both the starting states and the comparison points. The test measures short-term propagation against that ephemeris. Other planets, nonspherical gravity, tides and relativity are omitted. Gravitational parameters use separate JPL DE440 values, with the rounded WorldSim lunar value. The residual includes those model choices. These windows cannot establish long-term accuracy.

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
