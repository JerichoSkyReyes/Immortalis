# Jericho WorldSim

Simulate Earth first, then the Moon, as the foundation for the first Jericho moon base.
Pure Python, no installs.

## Start here
**Windows: double-click `START_HERE.bat`.** (Mac/Linux: `./START_HERE.sh`.) It runs every test, the
Earth and Moon model, fetches NASA's south-pole terrain and JPL Sun/Moon files the first time (about 0.2 GB, asks first),
runs the Connecting Ridge sunlight check (including 20 years of real dated Sun) and opens `outputs/report.html` with all results.
Needs Python 3.10 or newer (python.org); the launcher tells you if it is missing.

Separate pieces, if you want them:
```
python3 -m worldsim                            # model only, writes outputs/
python3 -m unittest discover -s tests -t .     # 105 checks
python3 tools/site_validation.py data/nasa     # sunlight check only
```

## What it does now
- **Earth, core to sky:** inner core, outer core, five mantle bands, two crust layers, ocean and a 100 km atmosphere, using PREM density.
- **Every element:** 19 elements tracked per layer. Gives mass and atom counts, about 1.4e50 atoms in total.
- **Hemispheres:** north, south, east, west and any custom pole, on a 10 degree grid. Symmetric for now. If you meant "atmosphere" by hemisphere, that layer is also in.
- **South pole sunlight:** real NASA LOLA terrain (2023 maps, 5 m mosaic, 2025 shape-from-shading), horizons, Sun disk, sunlight fraction; matches the published Connecting Ridge value within 0.2 points.
- **Real dated Sun:** NASA JPL DE421 ephemeris read directly (matches NASA's CSPICE to 0.005 arcsec): sunrise/sunset, longest night per year at the site (Connecting Ridge 2 m: 4.5 to 4.7 days, published 4.58).
- **The ground:** lunar soil from the surface to 3 m: density, strength, how much a footing can carry, how far a pad or wheel sinks, how high a trench wall stands. Checked against 47 Apollo core samples and every published strength value; a low-strength profile is given for safe designs.
- **The Moon:** layered scaffold with gravity, pressure and composition, tied to Earth through orbit, barycentre and tides.
- **Moon base link:** regolith cover and shielding depth computed from the Moon's own gravity, plus the earlier 58-row master list in `data/moon_base/`.

## What to open
| File | Why |
| --- | --- |
| `outputs/earth_profile.csv`, `moon_profile.csv` | radius, density, gravity, pressure per step |
| `outputs/earth_atoms_by_zone_element.csv` | atoms of every element in every layer |
| `outputs/earth_grid_10deg.csv` | one row per 10 degree cell: mass and atoms in that column |
| `outputs/summary.json` | all headline numbers in one file |

## Passing it between AIs
Read `HANDOFF.md`. Run `python3 tools/make_bundle.py` to get one pasteable file, and give the next AI
`PROMPT_FOR_NEXT_AI.md` with it. The Moon numbers are placeholders until tasks T1 to T3 are done.
