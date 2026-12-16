# WorldSim handoff

For the whole repository, start with [AGENTS.md](../AGENTS.md) and [HANDOFF.md](../HANDOFF.md) at the top level. They hold the shared rules, the checks and the current state.

WorldSim runs independently. Begin with [README.md](README.md) and [MOON_REPORT.md](MOON_REPORT.md). Keep published constants, original scenario results, exploratory inversions and sensitivity tests distinguishable. The source for the original rounded table is [T15_crust_supplied.csv](evidence/T15_crust_supplied.csv).

The [task list](TASKS.md) and [state file](project_state.json) track uncertainties. Historical notes describe the earlier version. Standard-library refresh commands are available for a fresh copy.

    python -m worldsim
    python -m worldsim.export_context
    python tools/update_state.py
    python tools/make_bundle.py
    python tools/unbundle.py PROJECT_BUNDLE.txt --dest ../WorldSim-copy

The text bundle is an optional interchange copy. It includes source, templates, small evidence and selected outputs. It omits external caches. The SHA-256 index checks byte recovery, including newline conventions. The original ZIP and text attachments remain historical inputs.

The optional export describes the present, mass-fitted reference Moon. It contains no assignment to cosmological coordinates. WorldSim never reads UniverseSim during model evolution.
