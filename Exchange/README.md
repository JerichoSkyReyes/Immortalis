# Optional simulation context exchange

This directory is a bridge for comparison. Neither project depends on the other. Both exporters use a copy of the same standard-library validator, with no file reads from the other project. The exports contain physical metadata, a SHA-256 of their exact source report and a canonical payload hash.

The UniverseSim source is the 128³ full-background run with 25 recorded snapshots. The WorldSim source describes the present-day mass-fitted reference Moon. A successful comparison requires the expected schema and project names, finite quantities, chronology, matching gravitational constants and consistent scales. Use the source arguments to check the reports as well as the envelopes. Hashes establish consistency of the bytes and cannot authenticate an author.

Run from this directory in an unmodified checkout.

    python sim_context.py universe.json world.json --universe-source ../UniverseSim/runs/volume/full_128.json --world-source ../WorldSim/outputs/summary.json

[The stored result](pair.json) reports a model time gap of about 10.51 billion years. A single final proper cell spans about 3.7 quadrillion reference Moon diameters. No shared physical origin, host galaxy or planetary system is resolved. Dynamic coupling is disabled and no state changes occur.

To use fresh outputs, regenerate the individual exports in their project roots with `python -m validation.export_context` and `python -m worldsim.export_context`. Run this validator with the new files and their corresponding source reports. Keep these example files unchanged until the new pair passes. A future physical connection would require a validated history across the missing epochs, a resolved hierarchy of spatial scales, an explicit coordinate transformation and independent solar-system dynamics.
