# Handoff

Where the work stands and a short log of recent sessions, newest first. The rules for every assistant are in [AGENTS.md](AGENTS.md). Update this file at the end of each session and keep the log to about ten entries; `git log` holds the rest.

## Where things stand · 17 December 2026

- **main** holds all finished work except the open pull request from branch `claude/project-thread-i6qo31` (17 December), which adds recombination and primordial nucleosynthesis to UniverseSim. Jericho's PC clone was clean on 16 December and one docs-only merge behind `main`.
- **WorldSim 0.5** plus the work of 15 December: ground temperatures (T19), radiation under regolith (T20), moonquake loads (T21), local gravity (T22, T22b), the tidal stretch of the interior models (T15c), creep and the tidal lag (T15d), a soft layer above the core for the lag over years (T15g), near side against far side for GRAIL's k3 (T15f), and a faster launcher. 301 tests passed on Linux with Python 3.13 on 16 December, with 17 skipped because the NASA cache was absent. On 15 December the PC passed the same 301 tests and the full launcher at `6969027`.
- **UniverseSim 8.5 development** last changed on 15 December from the PC: a doubled gravity grid and revised gas transport against RAMSES ([FORCE_STUDY.md](UniverseSim/FORCE_STUDY.md), [TRANSPORT.md](UniverseSim/TRANSPORT.md)). [TESTS_FORCE.txt](UniverseSim/TESTS_FORCE.txt) records 242 passing tests on Windows. Still failing: spatial refinement in the 20–40 Mpc band, pressure perturbations that differ by 14–29% in the shortest band, and cold-gas pressure against an independent code. Runs cut short by a workspace change are listed in [STATUS.md](STATUS.md#interrupted-work). On 17 December the engine gained [recombination](UniverseSim/RECOMBINATION.md): z\*, z_drag, θ\* and the starting gas temperature are now computed instead of taken from Planck and CAMB. Its tests have not yet run on Windows.
- **Exchange** is unchanged since 14 December.
- **Website.** Refreshed on 16 December from `main` at `78bb4d1`, so the hosted report now includes the WorldSim work of 15 December. AGENTS.md describes the refresh.

## Next steps

- **WorldSim tides.** T15i: find why these interiors move k3 about 1.6 times more per percent of near-far difference than Park et al. (2025). T15h: read Williams and Boggs (2015) directly, since the 3- and 6-year Q bounds that T15g meets come from that one laser-ranging analysis, and its yearly Q of 41 ± 9 is the hardest to fit. T15b: decide which interiors survive the seismic and tidal constraints together. T15e: read Garcia et al. (2011) Table 6 directly.
- **WorldSim site.** T19b (the model runs colder than Diviner at CR1), T21c (a site hazard calculation for CR1) and T22g (5 m maps and lighter regolith in local gravity). The full list is in [WorldSim/TASKS.md](WorldSim/TASKS.md).
- **UniverseSim early universe.** Recombination and nucleosynthesis are on the open pull request. Once it is merged, run `py -m unittest tests.test_recombination tests.test_bbn` and `py -m validation.verify_release` on the PC. Then item 5 of [ROADMAP.md](UniverseSim/ROADMAP.md): HyRec or CosmoRec run directly, a Monte Carlo over all nuclear rate uncertainties, QED plasma corrections, and reionization.
- **UniverseSim.** The first four items of [ROADMAP.md](UniverseSim/ROADMAP.md): extend the sampling test to 128³ → 192³ and repeat the force-study configurations on seeds 43 and 44 with smaller time steps; two-species second-order initial conditions; finer matched RAMSES runs; and the cold-gas discrepancy with shear tests in more than one dimension.

## Log

### 17 Dec 2026 · Claude (cloud), nucleosynthesis

Second item on the same branch and pull request as recombination. Added [immortalis/bbn.py](UniverseSim/immortalis/bbn.py), a standard-library Big Bang nucleosynthesis solver: exact e± thermodynamics with PArthENoPE's neutrino heating fit, n↔p weak rates with radiative, finite-mass and weak-magnetism corrections normalized to τ_n, and a 13-reaction network (Pisanti 2021 deuterium S-factors, Cyburt and Davids 2008, Serpico 2004 fits kept inside their fitted range). At ω_b = 0.02242 and τ_n = 878.4 s: Y_p = 0.24685 ± 0.00012 (+0.46 σ from Aver 2021), D/H = (2.497 ± 0.046) × 10⁻⁵ (−0.55 σ from Cooke 2018), ⁷Li/H 3.4 times the measured value (the known lithium problem). PRIMAT's weak rates, background and correction ladder match to 1 × 10⁻⁵; with PRIMAT's own rate tables Y_p is 0.24711 against 0.24710 and every abundance agrees with PRyMordial's published Monte Carlo. Unexplained: ³He and ⁷Li 3–4% below PRIMAT with PRIMAT's rates, D/H 0.5% below the PArthENoPE 3.0 fit, and a 1.2 × 10⁻⁴ gap between two PArthENoPE 3.0 products. Running PRyMordial's code was blocked in the cloud session, so its published figure and tables were used. See [BBN.md](UniverseSim/BBN.md). Also added `validation/bbn_check.py`, [runs/bbn_check.json](UniverseSim/runs/bbn_check.json), 23 tests and an offline replay in `verify_release`, and updated RECOMBINATION.md with the computed helium (Δ100 θ\* = −2.8 × 10⁻⁶). Checks on Linux (cloud container, Python 3.13.18, camb 2.0.5, numpy 2.5.5, scipy 1.18.1), from `UniverseSim`: `python -m unittest discover -s tests -t .` ran 281 tests, OK with 2 skipped, in 188 s; `python -m validation.verify_release` passed; `python -m validation.bbn_check --class-root ../scratch/class` took 203 s. Not yet run on Windows.

### 17 Dec 2026 · Claude (cloud), recombination

Jericho asked to keep adding what the universe simulation needs. Added [immortalis/recombination.py](UniverseSim/immortalis/recombination.py), a standard-library RECFAST 1.5.2 solver for hydrogen, helium and the gas temperature on the engine's own background, with the optical depth, z\*, z_drag, r\*, r_drag and θ\*. Report: [RECOMBINATION.md](UniverseSim/RECOMBINATION.md). At Planck 2018's mean parameters every derived scale is within 0.07 σ of Planck's table (θ\* −0.01 σ with BAO). CAMB 2.0.5 and CLASS (pinned commit, RecfastCLASS) running the same model agree to 0.002 in z\*; CLASS's HyRec differs by 0.030 in z\* and up to 0.58% in x_e. The stored starting gas temperature at z = 19 is reproduced to 1.8 × 10⁻⁶. Added Planck's 100 θ\* to the reference values (the parameter hash is unchanged), `validation/recombination_check.py`, `tests/test_recombination.py` (16 tests) and a stdlib replay in `verify_release`. CLASS was fetched file by file from raw.githubusercontent.com with the pinned SHA-256 list and built with `validation.class_build`. Checks ran on Linux with Python 3.13.18, camb 2.0.5, numpy 2.5.5 and scipy 1.18.1: the full UniverseSim suite, `verify_release`, the recombination tests with and without camb, and the root `verify.py` and `check_start.py`. Not yet run on Windows.

### 16 Dec 2026 · Claude (cloud), website

Jericho asked for the website to show the latest Moon work. Rebuilt `gh-pages` from `main` at `78bb4d1` (commit `f2a5a4c`): the report now covers ground temperatures, radiation, moonquakes, local gravity and the interior tide and creep fits, with their nine JSON downloads, and the launcher text matches `main`. Added `tools/build_site.py` and the steps in AGENTS.md. Before publishing, `check_start.py` passed on the built folder and the Playwright navigation tests passed at phone and desktop widths (Linux, Chromium, Python 3.13). GitHub reported the Pages deployment successful at 07:04 UTC. The live site could not be opened from the cloud sandbox.

### 16 Dec 2026 · Claude (cloud)

Added [AGENTS.md](AGENTS.md) with shared rules and checks for every assistant, [CLAUDE.md](CLAUDE.md), which loads it into Claude Code, and this file. The README links to them. Checked the PC clone through a remote session: it was clean and matched `main`, with nothing unpushed. Two older Immortalis copies in ChatGPT's working folder under `Documents\Codex` are snapshots of commits already in `main`, and AGENTS.md now says to work in `Documents\Codex\Immortalis`. Ran `python tools/verify.py`, `python tools/checksums.py` and the 301 WorldSim tests on Linux with Python 3.13. Pulled `ee00611` onto the PC, where `verify.py` and `checksums.py` also passed (Windows 11, Python 3.15.2). In a plain PowerShell window there, `python` and `git` are not found, so AGENTS.md now says to use `py` and to add GitHub Desktop's Git to PATH first.

### 15 Dec 2026 · Claude (cloud), pull requests #1–#14

WorldSim T19, T20, T21, T22, T22b, T15c, T15d, T15g and T15f. Identical outputs on Windows and Linux (#4), named download sources in the launcher (#9), regular file modes for the first upload (#11) and a faster launcher step 10 (#14). Each was merged after `verify.py` and the WorldSim tests passed. Windows runs on the PC matched the Linux outputs.

### 15 Dec 2026 · Jericho's PC (ChatGPT)

`28066e8` tested finer gravity and gas transport against RAMSES and added the offline viewer launcher. `502be1a` fixed viewer links on phones and computers. The `gh-pages` site was refreshed.

### 14 Dec 2026 · Jericho's PC

`8bb7534` made the first public snapshot of UniverseSim 8.5-dev, WorldSim 0.5 and Exchange. `bf281f9` separated mesh and particle effects across three seeds and checked lunar orbits against DE421.
