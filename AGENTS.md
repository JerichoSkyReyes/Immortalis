# Working on Immortalis

These are the shared instructions for every AI assistant that works on this repository, whether Claude, ChatGPT (Codex) or another one, and for people. Codex reads this file by itself, and by xAI's account so does Grok Build. Claude Code reads it through [CLAUDE.md](CLAUDE.md). With any other assistant, ask it to read this file first.

Work moves between assistants. Anything left only in a chat or in an uncommitted folder is lost to the next one, so the repository is the only shared memory. [HANDOFF.md](HANDOFF.md) says where the work stands and what the last sessions did.

## Switching assistants

Open the clone that tracks GitHub `main` and give the new assistant this message:

> Read AGENTS.md and HANDOFF.md, pull the latest main, then continue with the next step in HANDOFF.md.

For one particular job, name a task of [TODO.md](TODO.md) instead. That list is for an assistant that knows nothing else about the project. It has the messages to give to Grok.

On Jericho's Windows PC the clone is `Documents\Codex\Immortalis`. Older Immortalis copies elsewhere under `Documents\Codex` are snapshots of earlier commits. Do not work in them.

## Every session

**Start**

1. Get the latest `main` (`git pull --ff-only`, or a fresh clone). Another assistant may have pushed since you last looked.
2. Read [HANDOFF.md](HANDOFF.md), then the documents for the part you will touch (see the map below). Before you change a result, read how it was produced.
3. From the root run `python tools/verify.py`. It needs only the standard library. If it fails on a clean checkout, stop and report it.

**End**

1. Run the checks for what you changed (see [Checks](#checks)). Report only tests that actually ran, with the machine, operating system, Python version and command.
2. Rebuild the checksum inventory (see [Checksums](#checksums)).
3. Add a dated entry at the top of the log in [HANDOFF.md](HANDOFF.md) and update its "Where things stand" section. Tick or add tasks in [TODO.md](TODO.md), [WorldSim/TASKS.md](WorldSim/TASKS.md), [UniverseSim/ROADMAP.md](UniverseSim/ROADMAP.md) or [UniverseSim/OPEN_QUESTIONS.md](UniverseSim/OPEN_QUESTIONS.md).
4. Commit and push to GitHub. Do not end a session with unpushed commits or uncommitted files on any machine. If a long run is still going, say so in HANDOFF.md, with the command and where its output will land.

If the last session ended without a HANDOFF.md entry, rebuild it from `git log`, `git status` and the person's notes, and write it before you start new work.

## Map

| Path | What it is | Plans and open tasks |
|---|---|---|
| [README.md](README.md), [STATUS.md](STATUS.md) | Public overview and the research status table | The "Remaining limit" column of STATUS.md |
| [TODO.md](TODO.md) | The next tasks, each with commands, computer time and how to tell that it is done | Tick a task when its pull request is merged |
| [GUIDE.md](GUIDE.md) | Plain-language guide to every result, viewer and data file | Update it when a headline number, viewer or command changes |
| [UniverseSim](UniverseSim/README.md) | Cosmological gravity, particles and gas (8.5 development), checked against RAMSES, CLASS, CAMB, pmwd and JaxPM | [ROADMAP.md](UniverseSim/ROADMAP.md), [OPEN_QUESTIONS.md](UniverseSim/OPEN_QUESTIONS.md) |
| [WorldSim](WorldSim/README.md) | Earth, the Moon and the lunar south-pole site CR1 (Connecting Ridge). Standard library only. | [TASKS.md](WorldSim/TASKS.md), [project_state.json](WorldSim/project_state.json) |
| [Exchange](Exchange/README.md) | Compares the two models' units, epochs and source digests. Shares no dynamics. | Its README |
| [Originals](Originals/README.md) | Supplied inputs, kept byte for byte | None. Never edit. |
| [tools](tools) | Inventory, checksums, viewer packaging and page checks | |
| [DATA.md](DATA.md), [data_index.json](data_index.json), [world_cache_index.json](world_cache_index.json) | What lives outside Git and how to check it | |
| [SOURCES.md](SOURCES.md) | Upstream code, data rights and references | |

Read order for each part:

- **UniverseSim**: README.md, RESULTS.md, ROADMAP.md, OPEN_QUESTIONS.md, REPRODUCE.md and CHANGELOG.md, then REFINEMENT.md, FORCE_STUDY.md, TRANSPORT.md or CROSSCHECK.md as needed.
- **WorldSim**: README.md, MOON_REPORT.md, TASKS.md, HANDOFF.md, DATA_SOURCES.md and CHANGELOG.md.

## Rules

**Evidence**

- Never say that a test, run or comparison passed unless it ran in your session. Name where and how it ran.
- Keep fitted values, independent checks and sensitivity tests apart. Keep failing results in the reports, such as the 20–40 Mpc band and the cold-gas pressure.
- Give every number taken from a paper its source in [WorldSim/DATA_SOURCES.md](WorldSim/DATA_SOURCES.md) or the report that uses it. If a source could not be read, say so instead of guessing.
- Write documents in plain language with numbers and sources. Do not overstate. WorldSim results are not for construction, mission-safety or site-selection decisions, and UniverseSim does not support gas temperatures.

**Structure**

- UniverseSim and WorldSim stay independently runnable. Neither imports the other, and Exchange compares metadata only.
- Do not edit historical records: [Originals](Originals), [UniverseSim/history](UniverseSim/history) (which holds the 8.4 release), [WorldSim/history](WorldSim/history), and the files named `*.v8*.md`, `*.original.md` or `README.patch.md`. Add new files instead.
- WorldSim uses only the Python standard library. UniverseSim pins camb, numpy and scipy in [requirements-field.txt](UniverseSim/requirements-field.txt). The optional cross-check packages are in [requirements-crosscheck.txt](UniverseSim/requirements-crosscheck.txt).
- WorldSim task ids come from [WorldSim/TASKS.md](WorldSim/TASKS.md). Give new work the next free id there, and when it is done tick it `[x]` with a link to its README section.

**Files and data**

- Large files stay out of Git: UniverseSim arrays, RAMSES cases and the NASA and GRAIL caches. [.gitignore](.gitignore) lists them. Record new archives in data_index.json with `python tools/archive_runs.py` and describe them in DATA.md.
- [.gitattributes](.gitattributes) turns off line-ending conversion (`* -text`), so Git stores the bytes exactly as written. Keep each file's existing line endings. Documents and code use LF, and many WorldSim result files use CRLF. WorldSim code must pass `newline=` on every text write, which `WorldSim/tests/test_output_files.py` checks.
- Do not commit regenerated outputs that differ only in the last digits of floating-point numbers, which happens between Linux and Windows. [WorldSim/outputs/summary.json](WorldSim/outputs/summary.json) feeds [Exchange/pair.json](Exchange/pair.json). Restore such files with `git checkout -- <file>`.
- The repository is public. Do not commit secrets, tokens, email addresses or personal file paths.
- The [website](https://jerichoskyreyes.github.io/Immortalis/) is served from the `gh-pages` branch. It does not follow `main` by itself and is also public. Refresh it after merging changes to any viewer, the report or its downloads (see [Website](#website)).

**Out of scope**

- Longevity and medical research stay out of this repository. Make no medical predictions.

## Checks

**What GitHub runs.** [checks.yml](.github/workflows/checks.yml) starts for every pull request and every push to `main`, on Linux and on Windows with Python 3.13. Its twelve parts take about six minutes and appear at the bottom of the pull request. They cover the three root commands, the WorldSim tests and its offline launcher, `verify_release`, `early_view --check` and all UniverseSim tests with the native library. [tools/test_part.py](tools/test_part.py) splits those tests into four parts, and a new test file joins one of them by itself. Do not merge while a part is red. GitHub's result counts as a test that ran if you name the run.

**What still has to be run by hand.** GitHub has neither the NASA files nor RAMSES and CLASS. These remain:

- the 20 WorldSim tests that need the NASA files, and the full launcher (the PC has the files),
- `today_view` and `milky_way_view` after a change to their records,
- `tools/check_navigation.py` after a change to a page,
- every run that makes a stored record.

Run the tests of what you changed yourself before you push. The whole suite can be left to GitHub.

**Root.** Any operating system, Python 3.11 or newer, standard library only.

    python tools/verify.py
    python tools/check_start.py

`verify.py` checks the file inventory, the stored evidence, the Exchange pair and that the early-universe viewer, the page of the run to today and the page of the halo up close with its small galaxies still match their records. `check_start.py` checks START_HERE.html and its links offline.

**WorldSim.** Python 3.10 or newer, standard library only. From `WorldSim/`:

    python -m unittest discover -s tests -t .
    python start.py --quick --no-download --no-open
    python start.py

The tests finish in under a minute. Without the NASA cache 20 of them skip. The second command rebuilds the summary page offline. The third is the full launcher. It downloads NASA maps and JPL kernels into `WorldSim/data/nasa` (ignored by Git) and takes about 6 minutes on Linux and 12 on the PC. The launcher rewrites outputs, so afterwards run `python tools/update_state.py` and read `git diff` for changes that are only floating-point noise before committing.

**UniverseSim.** The recorded runs used CPython 3.15 on Windows. The offline checks also work on Linux. From `UniverseSim/`:

    python -m pip install -r requirements-field.txt
    python -m validation.verify_release
    python -m unittest discover -s tests -t .

The two native-kernel tests skip without that library. After any change to the early-universe solvers or their `runs/*_check.json`, run `python -m validation.early_view` (one minute). It rewrites [runs/early_universe](UniverseSim/runs/early_universe) and [runs/EarlyUniverse.html](UniverseSim/runs/EarlyUniverse.html), and `verify.py` fails until it has run whenever a check record changed. `--check` runs the solvers again and compares without writing, which also catches a solver change that no record shows. `python -m validation.today_view` rebuilds [runs/Today.html](UniverseSim/runs/Today.html) and [its files](UniverseSim/runs/today) in a second. `python -m validation.milky_way_view` does the same for [runs/MilkyWay.html](UniverseSim/runs/MilkyWay.html) and [its files](UniverseSim/runs/milky_way), from two records: `milky_way_check.json` for the halo and `satellites_check.json` for the small galaxies in it. The three pages share `view_style.css` and `view_charts.js`, so run all three commands after a change to either file. Building RAMSES, CLASS and the native kernels and running the large volumes are described in [UniverseSim/REPRODUCE.md](UniverseSim/REPRODUCE.md). Those runs use PowerShell and MSYS2 GCC and need much more CPU time, memory and disk than the offline checks. So far they have run on Jericho's PC.

**Windows.** In a PowerShell window on Jericho's PC, type `py` wherever this file says `python`. There `python` opens the Microsoft Store shortcut instead of Python 3.15. Git is not on PATH either, and `tools/checksums.py` calls `git`, so run this line first in each new window. It adds GitHub Desktop's bundled Git for that window only and changes nothing permanently.

    $env:PATH = (Get-Item "$env:LOCALAPPDATA\GitHubDesktop\app-*\resources\app\git\cmd" | Sort-Object LastWriteTime | Select-Object -Last 1).FullName + ";$env:PATH"

Committing and pushing from GitHub Desktop also works. The clone sets `core.autocrlf=false`. Keep it that way. Set `$env:PYTHONUTF8 = '1'` before the UniverseSim commands.

`g++` is not on PATH either. Without it the tests of the compiled libraries skip. The copy of the December builds (MSYS2, 16.2.0) is under `Documents\Codex\2026-12-12\github-plugin-github-openai-curated-remote\work\src85\ucrt64\bin`. Put that folder in front of `$env:PATH` for the window and leave the rest of `src85` alone.

## Checksums

Every added, changed or deleted tracked file needs a rebuilt [SHA256SUMS](SHA256SUMS). From the root, after your edits:

    git add -- <files you added, changed or deleted>
    python tools/checksums.py --write
    python tools/verify.py
    git add -- SHA256SUMS
    python tools/checksums.py

The last command must print "Checked N staged files and the inventory". `checksums.py` refuses unstaged changes to tracked files, so stage your edits first. It does not stage new files for you.

## Website

The `gh-pages` branch holds only the eleven viewers, the downloads of the report, of the early universe, of the run to today and of the halo up close, `index.html` (a copy of START_HERE.html) and `.nojekyll`. `tools/build_site.py` writes exactly that set from the current checkout into a gh-pages worktree and checks the pages and links. From the root of an up-to-date `main`:

    git fetch origin gh-pages
    git worktree add -B gh-pages ../Immortalis-site origin/gh-pages
    python tools/build_site.py ../Immortalis-site
    git -C ../Immortalis-site add -A
    git -C ../Immortalis-site commit -m "Refresh the website from main <short commit id>"
    git -C ../Immortalis-site push origin gh-pages
    git worktree remove ../Immortalis-site

The tool refuses any folder that is not the top of a gh-pages worktree. GitHub publishes the push within about a minute. Then note the refresh in HANDOFF.md.

## Where each assistant works

- **ChatGPT (Codex)** works in the PC clone and has committed straight to `main`. The RAMSES and native builds live on the PC.
- **Claude** works in a fresh cloud clone, on a branch with a pull request, and merges after the checks pass. It can also run commands on the PC through a remote session, which it uses for Windows test runs.
- **Grok** works like Claude, on a branch with a pull request. Grok Build runs in a clone and can run the checks there. A Grok chat only hands over files, so whoever puts them into a clone runs the checks.
- All of them pull before starting. If two changed the same file, merge the changes. Never force-push `main` or rewrite history that is already on GitHub.
