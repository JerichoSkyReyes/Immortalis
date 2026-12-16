# Handoff

Where the work stands and a short log of recent sessions, newest first. The rules for every assistant are in [AGENTS.md](AGENTS.md). Update this file at the end of each session and keep the log to about ten entries; `git log` holds the rest.

## Where things stand · 16 December 2026

- **main** holds all finished work. There are no open pull requests, and every feature branch on GitHub is already merged. Jericho's PC clone is clean and up to date with GitHub.
- **WorldSim 0.5** plus the work of 15 December: ground temperatures (T19), radiation under regolith (T20), moonquake loads (T21), local gravity (T22, T22b), the tidal stretch of the interior models (T15c), creep and the tidal lag (T15d), a soft layer above the core for the lag over years (T15g), near side against far side for GRAIL's k3 (T15f), and a faster launcher. 301 tests passed on Linux with Python 3.13 on 16 December, with 17 skipped because the NASA cache was absent. On 15 December the PC passed the same 301 tests and the full launcher at `6969027`.
- **UniverseSim 8.5 development** last changed on 15 December from the PC: a doubled gravity grid and revised gas transport against RAMSES ([FORCE_STUDY.md](UniverseSim/FORCE_STUDY.md), [TRANSPORT.md](UniverseSim/TRANSPORT.md)). [TESTS_FORCE.txt](UniverseSim/TESTS_FORCE.txt) records 242 passing tests on Windows. Still failing: spatial refinement in the 20–40 Mpc band, pressure perturbations that differ by 14–29% in the shortest band, and cold-gas pressure against an independent code. Runs cut short by a workspace change are listed in [STATUS.md](STATUS.md#interrupted-work).
- **Exchange** is unchanged since 14 December.
- **Website.** Refreshed on 16 December from `main` at `78bb4d1`, so the hosted report now includes the WorldSim work of 15 December. AGENTS.md describes the refresh.

## Next steps

- **WorldSim tides.** T15i: find why these interiors move k3 about 1.6 times more per percent of near-far difference than Park et al. (2025). T15h: read Williams and Boggs (2015) directly, since the 3- and 6-year Q bounds that T15g meets come from that one laser-ranging analysis, and its yearly Q of 41 ± 9 is the hardest to fit. T15b: decide which interiors survive the seismic and tidal constraints together. T15e: read Garcia et al. (2011) Table 6 directly.
- **WorldSim site.** T19b (the model runs colder than Diviner at CR1), T21c (a site hazard calculation for CR1) and T22g (5 m maps and lighter regolith in local gravity). The full list is in [WorldSim/TASKS.md](WorldSim/TASKS.md).
- **UniverseSim.** The four items of [ROADMAP.md](UniverseSim/ROADMAP.md): extend the sampling test to 128³ → 192³ and repeat the force-study configurations on seeds 43 and 44 with smaller time steps; two-species second-order initial conditions; finer matched RAMSES runs; and the cold-gas discrepancy with shear tests in more than one dimension.

## Log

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
