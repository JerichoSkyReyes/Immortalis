# Optional simulation context exchange

This directory is a bridge for comparison. Neither project depends on the other. Both exporters use a copy of the same standard-library validator, with no file reads from the other project. The exports contain physical metadata, a SHA-256 of their exact source report and a canonical payload hash.

The UniverseSim source is [the run to today](../UniverseSim/TODAY.md): 256³ particles moved by gravity alone on a mesh of 512³ nodes, with 32 recorded snapshots from redshift 19 to 0. The WorldSim source describes the present-day mass-fitted reference Moon. A successful comparison requires the expected schema and project names, finite quantities, chronology, matching gravitational constants and consistent scales. Use the source arguments to check the reports as well as the envelopes. Hashes establish consistency of the bytes and cannot authenticate an author.

Run from this directory in an unmodified checkout.

    python sim_context.py universe.json world.json --universe-source ../UniverseSim/runs/today_run.json --world-source ../WorldSim/outputs/summary.json

[The stored result](pair.json) reports no time gap: the last snapshot and the reference Moon both describe today. Until 31 December 2026 the source was the 128³ run with gas, which stops at redshift 2, and the gap was about 10.51 billion years. What is left is a gap in size. A single final proper cell spans about 2.8 quadrillion reference Moon diameters. [One halo of the box](../UniverseSim/MILKY_WAY.md) was run again on its own and reaches down to 2,100 light-years, or 5.8 trillion Moons. This exchange still describes the box. No shared physical origin, host galaxy or planetary system is resolved. Dynamic coupling is disabled and no state changes occur.

To use fresh outputs, regenerate the individual exports in their project roots with `python -m validation.export_context` and `python -m worldsim.export_context`. Run this validator with the new files and their corresponding source reports. Keep these example files unchanged until the new pair passes. A future physical connection would require a resolved hierarchy of spatial scales from the cells of the box down to the Milky Way, the Sun and the Moon, an explicit coordinate transformation and independent solar-system dynamics.
