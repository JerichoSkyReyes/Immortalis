# Project Immortalis v7 — scientific foundation

Goal: a multiscale, physically grounded evolving universe, with separate reality and hypothetical modes. The seed controls initial conditions, not constants in reality mode. No claim of superiority to SpaceEngine yet.

## Run
Python 3.10+; no external dependencies. From this folder:

    python engine/cosmology.py
    python -m unittest discover -s tests

Five tests passed in the creation environment. Age 13.785948 Gyr; reference 13.787 Gyr. The approximate model treats radiation and matter as fixed power laws, omits detailed neutrino transitions and early thermal history. Flat closure includes radiation. This is a homogeneous background, not a spatial universe.

## Claude / ChatGPT handoff
Read this README and ROADMAP.md first. Preserve original files in research/. Make small patches, document equations, units, assumptions, source versions, test results and unresolved issues. Never claim an unrun test passed. Next task: independently compare background age, H(z), distances and neutrino treatment with CLASS or CAMB, then implement checkpointable cosmic clock. Do not connect the legacy aging model to physical chemistry. No medical predictions.
