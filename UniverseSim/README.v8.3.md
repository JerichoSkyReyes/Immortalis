# Immortalis 8.3 dev

Open **gravity/Gravity.html** in a modern browser and press Replay. Turn Trails on to follow a subset of the particles. Drag to rotate. The timeline steps through saved positions, with no network requests or installation. The second viewer, **example/Immortalis.html**, explores the earlier linear total-matter model. These runs use different spatial scales and matter definitions. They do not show successive stages of the same region.

## What changed

The supplied changes.diff added first-order Lagrangian displacements, scale-dependent velocities and optional IC exports. The local continuation adds a periodic particle-mesh experiment, conservation checks, step and resolution comparisons, a replay viewer, and selected PDG checks. Invalid mean density contrasts, complex fields, asymmetric growth factors and stale IC archives now cause explicit errors.

The gravity run uses the supplied Planck 2018 + BAO inputs and seed 42. It evolves 32,768 equal-mass samples of combined cold dark matter and baryons from redshift 19 to 2. One comoving side spans 160 Mpc. The force mesh has 32³ nodes. The expansion calculation includes radiation, dark energy and neutrinos. Their perturbations are absent from the force. Baryons are collisionless here. The model does not identify galaxies or include gas, stars or life.

## Reproduce locally

The HTML files work offline. For numerical reproduction, use an isolated environment. The tested system was Windows AMD64, Python 3.15.2 with CAMB 2.0.5, NumPy 2.5.5 and SciPy 1.18.1. The background alone uses the standard library.

    python -m pip install -r requirements-field.txt
    python -m unittest discover -s tests -t .
    python -m validation.check_nist
    python -m validation.check_pdg
    python -m validation.check_field example
    python -m validation.check_particles gravity

Both source checkers support --live to compare primary data. To make a fresh run, use a new directory. The commands below use the shipped seed to reproduce the example. Other nonnegative JavaScript-safe integer seeds select different realizations.

    python -m validation.build_field --seed 42 --ics --out myfield
    python -m validation.check_field myfield
    python -m validation.run_particles --seed 42 --out myrun
    python -m validation.refine myrun
    python -m validation.run_particles --out myrun --render-only
    python -m validation.check_particles myrun

The refinement command performs a separate 64³ run with matched initial modes. Rendering again inserts its results only when they reference the current archive checksum. The smaller smoke tests include a uniform lattice, force cancellation, analytic free drift, and single-wave growth in Einstein–de Sitter. Stored hashes check file integrity, not bitwise reproducibility across platforms.

## Where to look

- GRAVITY_REPORT.md gives the equations, numerical findings, source links and open questions.
- gravity/particles.npz contains positions_Mpc and peculiar_kms, both shaped (25, 3, 32768). The a array contains scale factors. Particle IDs correspond to the last axis throughout.
- gravity/particles.json records the parameter hash, versions, diagnostics and every saved state summary. gravity/refinement.json records comparisons of the two grids.
- example/field.npz and example/ics.npz contain the linear fields and displacement, velocity and growth arrays for the separate 800 Mpc box. example/FIELD.json records hashes and summary statistics. H is in inverse seconds.
- PATCH_TESTS.txt and RECHECK.txt are the current Windows runs. SUITE.linux.txt and README.patch.md came from the supplied patch. Earlier documents, background reports, research and the v7 tree remain for provenance. Historical claims are not new validation results.
