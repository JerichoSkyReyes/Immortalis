# To-do list

This is the hand-over list for the next assistant on this project. It was written for Grok and works for any other. Each task says why it matters, what to do, where to look, when it is done and how long the computer needs. It describes `main` at `9c67706` on 1 January 2027, with pull request 44 merged.

## What this project is

Immortalis is two simulations in one public repository, https://github.com/JerichoSkyReyes/Immortalis:

- **UniverseSim** follows a box of the universe 522 million light-years wide from 190 million years after the Big Bang to today. One halo of it, as heavy as the Milky Way's, was run again in fine detail, with a growing galaxy in the middle and the small galaxies around it. Separate calculations cover the first elements, the first atoms and the first light. It needs NumPy, SciPy, CAMB and a few small C++ libraries.
- **WorldSim** is about the Earth, the Moon and a base site near the lunar south pole. The site is called CR1 and lies on the ridge between the craters Shackleton and de Gerlache. It needs nothing but Python.

[GUIDE.md](GUIDE.md) explains every result in plain words, and [STATUS.md](STATUS.md) lists what is shown and what is not.

## How to hand a task over

**To Grok Build**, xAI's coding program, which works in a folder on a computer. xAI says that it reads [AGENTS.md](AGENTS.md) by itself ([its page](https://x.ai/cli), known here from a web search and not tried). Open it in the clone that follows GitHub's `main`, which is `Documents\Codex\Immortalis` on the Windows PC, and paste:

> Pull the latest main. Read AGENTS.md, HANDOFF.md and TODO.md. Then do task 1 of TODO.md on a new branch and open a pull request. Tell me in plain words what you ran, what passed and what failed.

**To Grok in the chat.** Attach this file and paste:

> This is the to-do list of a simulation project. Its code is public at https://github.com/JerichoSkyReyes/Immortalis. Read AGENTS.md there first. Then do task 13 of the list. Give me every file that you add or change in full, and say which checks you could not run.

For another task change the number. A chat without a computer behind it can prepare tasks 8, 12, 13 and 14. The others need a terminal.

## Rules that count most

[AGENTS.md](AGENTS.md) has all of them. In short:

1. Say that a check passed only if you ran it yourself, and name the machine, the system and the Python version. If you could not run something, say so.
2. Keep results that fail in the reports. Never change a stored result or a limit to make a test pass.
3. Every number from a paper needs its source. If you could not read the paper, write that down. Do not fill gaps from memory.
4. Old records stay as they are: [Originals](Originals), the two `history` folders, and files named `*.v8*.md`, `*.original.md` or `README.patch.md`. The same goes for five C++ files, because the stored results carry their checksums: `accelerate.cpp` in [UniverseSim/immortalis](UniverseSim/immortalis), and `halos.cpp`, `tree.cpp`, `clumps.cpp` and `galaxy.cpp` in [UniverseSim/validation](UniverseSim/validation). A change there means that runs of 3 to 8 hours each have to be made again. If you need something new, add a new file.
5. WorldSim uses Python's standard library only. The two simulations never import each other.
6. The repository is public: no passwords, no email addresses, no private paths. Medical topics stay out of it.
7. Large files stay out of Git. The folder `scratch/` in the clone is ignored by Git and is the place for them.
8. One task, one branch, one pull request, which Jericho merges. It ends with the checks, the changed reports, an entry in [HANDOFF.md](HANDOFF.md), a rebuilt `SHA256SUMS` ([how](AGENTS.md#checksums)) and a tick in the table below (☑ with a link to the report). If a page changed, [refresh the website](AGENTS.md#website) after the merge.

## The list at a glance

| | Task | What it brings | Computer time | Needs |
|---|---|---|---|---|
| ☑ | [1. Run all checks on Windows](#1-run-all-checks-on-windows) | Done on 2 January 2027, [what was found](HANDOFF.md#log) | 7 minutes with six files at a time | The Windows PC |
| ☑ | [2. Let GitHub run the checks](#2-let-github-run-the-checks) | Done on 2 January 2027, [what GitHub runs](AGENTS.md#checks) | None on your side | A GitHub login that may add workflows |
| ☐ | [3. A halo with a Large Magellanic Cloud](#3-a-halo-with-a-large-magellanic-cloud-in-the-finest-detail) | The next big step of the universe part | About 8 hours | Linux or WSL 2, 4 cores, 10 GB of memory, 20 GB of disk |
| ☐ | [4. The pressure of cold gas](#4-the-pressure-of-cold-gas) | Opens the way to temperatures, stars and explosions | Seconds to hours for each test | A terminal |
| ☐ | [5. Gas that cools, and stars](#5-gas-that-cools-and-stars) | A galaxy that forms by itself | Days | Task 4 |
| ☐ | [6. Our real neighborhood](#6-our-real-neighborhood) | The real clusters around us, and a place for the Milky Way | Open | Published starting fields |
| ☐ | [7. The last neutral islands and the missing light](#7-the-last-neutral-islands-and-the-missing-light) | A firmer date for the end of the first light's work | 1 to 2 hours for each run | A terminal |
| ☐ | [8. The first elements](#8-the-first-elements) | Error bars that include every rate, and the reason for a gap of 3 to 4% | Minutes | Python alone for the solver |
| ☐ | [9. Electrons at redshift 20](#9-electrons-at-redshift-20) | Settles which of two ways to run one program is right | Minutes | A C compiler |
| ☐ | [10. Ground temperature at the base](#10-ground-temperature-at-the-base) | The model is 16 to 40 K too cold there | 15 minutes for each comparison | The NASA files |
| ☐ | [11. Shaking at the base](#11-shaking-at-the-base) | A first estimate for this place instead of a borrowed one | Minutes, or hours for a wave calculation | Python alone to begin with |
| ☐ | [12. The Moon's near and far side](#12-the-moons-near-and-far-side) | Explains a factor of 1.6 against a study in Nature | Minutes | The NASA files, and MATLAB for the other code |
| ☐ | [13. Keep the Moon map current](#13-keep-the-moon-map-current) | Landing sites and launch dates change | Minutes | The web |
| ☐ | [14. Small ones](#14-small-ones) | Good first tasks | Minutes | Python alone |

1 and 2 are done, and GitHub now tests every pull request on both systems. 3 is the main line for the universe and 11 for the Moon. Task 5 waits for task 4. The others stand alone.

## 1. Run all checks on Windows

**Why.** The last full run on Windows was on 22 December 2026, for pull request 31. Everything since then, from pull request 32 on, was tested on Linux only.

**Do.** Open a new PowerShell window in the clone and run the line that puts Git on the path ([AGENTS.md](AGENTS.md#checks), under Windows). Then:

    $env:PYTHONUTF8 = '1'
    py tools/verify.py
    py tools/check_start.py
    py tools/checksums.py
    cd WorldSim
    py -m unittest discover -s tests -t .
    cd ../UniverseSim
    py -m pip install -r requirements-field.txt
    py -m validation.verify_release
    py -m unittest discover -s tests -t .

**Expect.** On Linux, on 1 January, WorldSim had 329 tests. All passed but 20, which were skipped because they need the NASA files. The PC has these files, so fewer should be skipped there. UniverseSim had 925 tests. All passed but two, which were skipped because they need the native library. `check_start.py` finds 11 pages and 146 links.

**Done when** the result stands in HANDOFF.md with the machine, the Windows and the Python version, and every failure is explained or mended.

**Watch out.** The four newest libraries (`halos`, `tree`, `clumps`, `galaxy`) have been built on Linux only. Without `g++` on the path the tests that build them are skipped. With `g++` from MSYS2 on the path they run on Windows for the first time and may fail for that reason alone. A difference in the last digits is a matter of the system. A larger one is a finding.

## 2. Let GitHub run the checks

**Why.** So far every assistant runs the checks by hand and reports them. GitHub can run them for every pull request. That is [free for public repositories](https://docs.github.com/en/billing/concepts/product-billing/github-actions) on its standard machines. This is a new proposal and not on the older lists.

**Do.** Add `.github/workflows/checks.yml`, which runs for pull requests and for pushes to `main`, on `ubuntu-latest` and `windows-latest`, with Python 3.13 and `permissions: contents: read`. It runs the commands of task 1. Split the UniverseSim tests into four parts that run side by side, because the whole suite is long: 375 tests took 7 minutes on the PC in December, and there are 925 now.

**Done when** a pull request shows all parts green on both systems, and [AGENTS.md](AGENTS.md#checks) says what GitHub runs and what still has to be run by hand.

**Watch out.** Line endings must stay as they are in Git. `.gitattributes` takes care of that, so add nothing that converts them.

## 3. A halo with a Large Magellanic Cloud, in the finest detail

**Why.** The Milky Way has a heavy neighbor, the Large Magellanic Cloud, 50 kpc away. It brought small galaxies of its own along, about 41 of the 220 that [Nadler et al. 2020](https://arxiv.org/abs/1912.03303) expect around us. The halo that was run in the finest detail has no such neighbor. Another one, number 5724 of the box, does: a clump that weighed 194 billion suns at its peak is just falling in and is 224 kpc from the middle today. This is the [proposed next step](UniverseSim/SATELLITES.md#what-would-come-next). It needs no new data.

**What is known already.** On 1 January the coarser run of this halo (19 million suns for each particle) was carried on beyond today as a trial. It took 90 seconds. The clump is nearest in 1.0 billion years, at 68 kpc, and is back at 108 kpc after 1.3 billion years. The estimate from its orbit had been 73 kpc.

**Do.**

1. Set up Linux, or WSL 2 on the PC. Then make the box and the coarser run again, since their particles are not kept. This takes about 55 minutes and 30 minutes with 4 cores. The second command was tried in a fresh clone, and every number came out as in [the stored record](UniverseSim/runs/milky_way_check.json). Both go on where they were if they are stopped. The options with `README.md` are stand-ins for programs that these parts do not use.

        git clone https://github.com/JerichoSkyReyes/Immortalis.git && cd Immortalis
        python3 -m venv .venv && . .venv/bin/activate
        python -m pip install -r UniverseSim/requirements-field.txt
        cd UniverseSim && mkdir -p ../scratch/bin
        python -m immortalis.native ../scratch/bin/imm.so
        for name in halos tree clumps galaxy; do python -m validation.$name ../scratch/bin/$name.so; done
        python -m validation.today_check --native ../scratch/bin/imm.so --halos ../scratch/bin/halos.so --ramses README.md --store ../scratch/today --threads 4 --only main
        python -m validation.milky_way_check --box ../scratch/today --halos ../scratch/bin/halos.so --tree ../scratch/bin/tree.so --clumps ../scratch/bin/clumps.so --ramses README.md --rockstar README.md --gizmo README.md --store ../scratch/milky_way --threads 4 --only "halo 5724"

2. Write a new driver, for example `validation/companion_check.py`, in the manner of [satellites_check.py](UniverseSim/validation/satellites_check.py). It gives halo 5724 a start with particles of 2.3 million suns. [milky_way_check.py](UniverseSim/validation/milky_way_check.py) does this for the first halo: inside its function `check`, `region(5724)` finds the matter and `w.start(name, region(5724), 10, high=12, low=7)` lays it out. The run to today without a galaxy took 2.1 hours for the first halo.
3. Carry it on with the galaxy from redshift 3 (epoch 21), as `march` in satellites_check.py does, 3.3 hours for the first halo. Add dates after today to `mc.scales(mc.Z_MAPS)`. The scale factor 1.0705 is 1.0 billion years after today and 1.0922 is 1.3.
4. Measure which small galaxies came in with the heavy clump, how flat the 14 brightest lie (0.24 is real, the four halos have 0.34 to 0.56), how many lie within 100 kpc (34% in the first halo, 42% expected), and how many are brighter than 130,000 suns (18 in the coarser run, 14 known), today and when the clump is nearest.

**Done when** there is a record in `runs`, a report, a section on [the page of the halo](UniverseSim/runs/MilkyWay.html), tests, and a replay in `verify_release`, as the last two steps have them.

**Watch out.**

- `Held` in [galaxy.py](UniverseSim/validation/galaxy.py) tabulates the galaxy's growth up to today: `np.linspace(math.log(a), 0.0, ROWS)`. A run that starts again exactly from today needs a longer table. The trial used `np.linspace(math.log(a) - 0.01, 0.2, ROWS)`. A run from redshift 3 keeps the galaxy's mass of today afterwards. That is small: it would grow by 0.6% in a billion years.
- Much of the code takes the last date of a run for today, `region` among others. Check this for every function that you use on a run that goes on.
- The heavy clump pulls the galaxy out of the middle. Measure distances from the galaxy, whose place is in `galaxy.json`.
- All times here are from a cloud machine with four cores (Xeon, 2.1 GHz) that has AVX-512. The PC's Ryzen 9 PRO 6950H does not have it, but it has eight cores (`--threads 8`). WSL 2 takes half of the PC's memory unless `.wslconfig` says otherwise, and the box needs 10 GB.

## 4. The pressure of cold gas

**Why.** Gas that moves fast and is cold gets wrong pressures, because small errors in its motion turn into heat. In the volumes the pressure differs from RAMSES by 14 to 29% at 20–40 Mpc, and RAMSES changes its own late pressure 63-fold when the number that sets its time step is halved. As long as this is open, no temperature, no cooling and no star can be trusted. [OBLIQUE.md](UniverseSim/OBLIQUE.md), [TRANSPORT.md](UniverseSim/TRANSPORT.md) and [FORCE_STUDY.md](UniverseSim/FORCE_STUDY.md) have what is known.

**Do.**

1. Begin with the slanted wave, which has an exact solution: `python -m validation.oblique --out ../scratch/oblique.json` takes 19 seconds. Its largest pressure error is 163% with the standard method (minmod), 25% with the sharper one (MC), and 20% with MC and steps half as long, all with 240 cells.
2. Extend it to three directions, with separate numbers of cells along and across the wave. Then take two waves that meet, and a shock that the cells resolve.
3. Write the limits that count as a pass into [criteria.py](UniverseSim/validation/criteria.py) before the run, not after it.
4. Then try a better method, and compare it with total energy, which stays the baseline. A new one can sit beside [gas.py](UniverseSim/immortalis/gas.py). The options `limiter="mc"` and the experimental `closure="dual"` and `"incoming"` are there already.

**Done when** the pressure error falls steadily with more cells and more steps in every test, shocks keep the right entropy, and the 20–40 Mpc band agrees with RAMSES on three seeds within the limit that was written down. If it does not, that is a result too, and the report says so.

**Watch out.** The methods that follow entropy can keep gas cold by construction. They then pass the cold tests and fail the shocks, so always test both. RAMSES is no judge of late cold pressure, as its own factor shows.

## 5. Gas that cools, and stars

**Why.** The galaxy in the middle of the halo is put in by hand, and the small ones get their stars by published rules. With gas that cools, stars that form and stars that explode they would grow by themselves.

**Do.** After task 4. Start small: gas that cools in the halo with particles of 150 million suns, without stars, in RAMSES, which has cooling built in. [validation/ramses/zoom.py](UniverseSim/validation/ramses/zoom.py) writes the start of this halo for it, but with dark matter only, so the gas needs its own fields first. Compare the mass of cold gas with published runs before you add stars. [VINTERGATAN](https://arxiv.org/abs/2006.06008) is the example to follow, with RAMSES too. It resolves about 20 parsecs in dense gas, far more than a PC can do. Aim for the mass and the rotation of the disk, not for its arms.

**Done when** a first report compares the stellar mass, the gas mass and the rotation at the place of the Sun with the Milky Way, and says what does not fit.

## 6. Our real neighborhood

**Why.** The box is a typical piece of the universe, not ours. A start that is chosen so that the real clusters around us form, such as Virgo and Coma, would tie it to the real sky.

**Do.** Find out first whether starting fields can be downloaded. [Manticore-Local](https://arxiv.org/abs/2505.10682) writes that its results will come out at [cosmictwin.org](https://www.cosmictwin.org/) and its starting fields "at a later stage". [SIBELIUS-DARK](https://arxiv.org/abs/2202.04099) is the other candidate. If a field is there, note its size, its license and its cosmology, and lay it on the 256³ particles of [today.py](UniverseSim/validation/today.py).

**Done when** the box has clusters within a few Mpc of the real places of Virgo and Coma, with masses beside the measured ones. If no field is public yet, write down where you looked and when, and stop there.

## 7. The last neutral islands and the missing light

**Why.** In the model the last neutral hydrogen goes at redshift 5.18. Two things keep this date loose. All halos above a billion suns shine in proportion to their mass, which real galaxies do not. And at redshifts 5.7 to 6.1 the model has 10 to 21% more light than the spectra say. [ISLAND_SIZES.md](UniverseSim/ISLAND_SIZES.md#limits) and [FRONT_HEAT.md](UniverseSim/FRONT_HEAT.md) have the details.

**Do.**

1. In [island_box.py](UniverseSim/validation/island_box.py) give each halo the light that the measured counts of galaxies imply, by matching the brightest galaxies to the heaviest halos. The counts of Bouwens et al. 2021 are in [ionizing_sources.py](UniverseSim/immortalis/ionizing_sources.py). `Matter.light` and `HALO_MASS` are the places to start.
2. Run `python -m validation.island_size_check --cache ../scratch/island_size.jsonl`, a little over an hour with four workers, and `python -m validation.front_heat_check` with a cache, under two hours with three.
3. Look for what takes the light: fewer faint galaxies, a softer spectrum, more clouds or less escape. Change one at a time and fit again.

**Done when** the fit to the same 121 points is given before and after (χ² is 101.9 now), with the new date for the end of hydrogen and the factor on the heat of the first light, which the fit would like at 0.68 (0.60 to 0.77).

**Watch out.** The fit has eleven free numbers. A better χ² with one more of them is no finding unless it falls by clearly more than one.

## 8. The first elements

**Why.** [bbn.py](UniverseSim/immortalis/bbn.py) calculates helium, deuterium, helium-3 and lithium-7 from the first minutes. Its error bars include only four of the reaction rates, most of its rates are fits from 2004, and its helium-3 and lithium-7 lie 3 to 4% below those of the code PRIMAT. The reason has not been found. [BBN.md](UniverseSim/BBN.md) has all numbers.

**Do.**

1. Draw all rates from their published errors, a few hundred times. One solution takes 2.7 seconds, and `BBN(..., rate_factors=...)` takes a factor for each rate. Report the spread of every element and which rate causes most of it.
2. Put in current fits for the rates from 2004, each with its source, and compare before and after.
3. Add the small corrections to the plasma (QED) that bring the effective number of neutrino kinds from 3.034 to 3.044.
4. Look for the gap. The code PRyMordial shows the same gap to PRIMAT, and fourteen more reactions explain next to nothing of it (−0.02% for helium-3, −0.9% for lithium-7). So compare rate by rate at the temperatures where these two form.

**Done when** `python -m validation.bbn_check` has the new comparisons and BBN.md gives the cause of the gap, or what has been ruled out.

**Watch out.** Helium and deuterium agree with the measurements now, within 0.6σ. Lithium-7 is 3.4 times the measured value, and the other codes have about as much. That is a known riddle and not a fault to mend.

## 9. Electrons at redshift 20

**Why.** How many electrons were left over at redshift 20 depends on whom you ask. The project's fit is 0.83% above the program HYREC-2 run by itself, and 0.58% above CLASS, which has HYREC-2 inside. So the same physics gives two answers that differ by 0.25%. [HYREC.md](UniverseSim/HYREC.md) has the comparison.

**Do.** Follow both ways of going down in redshift: [hyrec_check.py](UniverseSim/validation/hyrec_check.py) with HYREC-2 at the commit named there, and `external/HyRec2020/wrap_hyrec.c` in CLASS. Give both the same cosmology, temperature and steps, and find the step where they part. Then repeat with a second cosmology, and with the code CosmoRec.

**Done when** HYREC.md names the cause, and the [recombination fit](UniverseSim/RECOMBINATION.md) says which reference it should follow.

## 10. Ground temperature at the base

**Why.** At the base site the model is 39.9 K colder than NASA's Diviner instrument measured in the middle pixel, and 15.9 K colder on average over nine pixels. At the equator it agrees within 2 K, and under the ground at the two Apollo sites within 4 K. So something is missing that matters at the pole. This is T19b in [WorldSim/TASKS.md](WorldSim/TASKS.md), and [the README](WorldSim/README.md#ground-temperatures) has the results so far.

**Do.** In [thermal.py](WorldSim/worldsim/thermal.py) add, one at a time: sunlight that nearby slopes throw onto the site, heat that they give off, and roughness smaller than the 20 m map. Compare with single Diviner footprints at their own times and sizes. Then check whether the factor 0.49 between the reflection of laser light and of sunlight holds at the pole. Compare after each step with `python tools/thermal_validation.py data/nasa --diviner` (15 minutes with four processes). The measurements are in [diviner_pcp_cr1.json](WorldSim/data/diviner_pcp_cr1.json), and `python start.py` downloads the NASA files once.

**Done when** the README has a table with the difference to Diviner after every step, and the equator and the Apollo sites have not got worse. The mean at the surface of the Apollo sites is 6 to 7 K too cold already, outside the 5 K that count as agreement.

**Watch out.** Do not tune a number until the site fits. Each step needs its own source.

## 11. Shaking at the base

**Why.** WorldSim borrows its numbers on moonquakes from the Apollo 17 site. The base site has a fault of its own nearby, the de Gerlache scarp. The study on it, [Watters et al. 2024](https://doi.org/10.3847/PSJ/ad1332), could be read for the first time on 1 January 2027 and gives what is needed:

| The fault and its strongest quake | |
|---|---|
| Place of the largest scarp | 88.02° S, 300.95° E, which is 59 km from the base site CR1 |
| Length, height, dip, depth | 4,030 m, up to 80 m, 30°, 1,000 m |
| Slip, stiffness | 160 m in one event, 100 MPa |
| Moment and magnitude | 1.29 × 10¹⁷ N m, about 5.3 |
| Their model of the shaking | Quake 350 m deep, waves up to 1 Hz, 60 × 60 km around the fault |
| Result | Strong to moderate shaking out to at least 40 km, moderate to light beyond 50 km. 4.5 times lunar gravity close to the fault and 1.3 times over most of their area. They call this a feasible upper bound |
| Slopes | 1 m of soil with a cohesion of 0.1 kPa and a friction angle of 30° slides above 30° at about 2.3% of lunar gravity |

**Do.**

1. T21c: estimate the shaking at CR1 from this fault, for magnitudes 4 to 5.3, and how often. Show the range that different laws for the decay with distance give.
2. T21d: replace the laws made for Earth by lunar ones, with strong scattering, little damping and shaking that goes on for an hour. Start from Watters' layers and their Figure 7.
3. T21e: mark the slopes around CR1 in the NASA terrain that would slide at that shaking. [seismic.py](WorldSim/worldsim/seismic.py) has the formula, `slope_yield_k`.
4. T21b: read [Watters et al. 2019](https://doi.org/10.1038/s41561-019-0362-2) for the places where the quake of 1973 may have started. It has not been read yet.

**Done when** the section [Moonquake loads](WorldSim/README.md#moonquake-loads) has a table for CR1 with its range, and says what the estimate cannot know.

**Watch out.** One slip of 160 m is the most that the fault allows, and the authors call the magnitude an upper limit. They cite a study, Mishra and Kumar 2022, that expects only magnitudes 1 to 4 from such faults. For the quake of 1973 they print a first position of 134° E, where [NASA's table](WorldSim/data/nakamura_1979_sm_locations.csv) has 134° W. These results are not for building or safety decisions, and the report has to go on saying so.

## 12. The Moon's near and far side

**Why.** The near side's rock must be a little softer than the far side's to explain how the Moon's gravity answers Earth's pull. WorldSim needs a difference of 1.7% for the measured value. [Park et al. 2025](https://doi.org/10.1038/s41586-025-08949-5) find 2.74 ± 1.3%. For each percent WorldSim's Moon answers 1.6 times more strongly than theirs. This is T15i in [WorldSim/TASKS.md](WorldSim/TASKS.md).

**Do.** Run one simple Moon through both codes. Theirs, LOV3D, is public: https://github.com/mroviranavarro/LOV3D_multi (found by a web search and not opened yet), with its method in [Rovira-Navarro et al. 2024](https://arxiv.org/abs/2311.15710). Here [moon_lateral.py](WorldSim/worldsim/moon_lateral.py) does it in 5 seconds, with the NASA files. Check three suspects in this order: how the pattern of the difference is normalized, which layers it reaches, and how the GRAIL data are weighted.

**Done when** the [README](WorldSim/README.md#near-side-and-far-side-the-degree-3-tide) names the cause of the factor, with the numbers of both codes for the same Moon.

**Watch out.** LOV3D is written in MATLAB. Without MATLAB the first suspect can still be checked on paper, from the formulas in both.

## 13. Keep the Moon map current

**Why.** The [Moon map](WorldSim/README.md#moon-map) shows 41 places: past landings, planned ones and the regions that NASA has named. The plans were last checked on 19 December 2026. This is T23b, and a task for an assistant with live access to the web.

**Do.** Look up on the pages of NASA, CNSA and the companies themselves, and give the address and the date for each:

- Artemis IV: has NASA chosen one of the nine regions? The launch is planned for early 2028.
- Blue Origin's first Blue Moon lander, Endurance, planned for 2027 on the ridge where CR1 lies: has it flown, and where did it land?
- VIPER, planned for late 2027 on the second Blue Moon: is the flight confirmed, and is there a landing point on Mons Mouton?
- Chang'e 7: launch date and landing point. Chang'e 8: which of its four candidate areas?
- Any new lander that has come down since December 2026.

Put changes into [moon_sites.csv](WorldSim/data/moon_sites.csv) and their sources into [DATA_SOURCES.md](WorldSim/DATA_SOURCES.md). Then run `python -m worldsim.moonmap` and the tests in `tests/test_moonmap.py` from `WorldSim`.

**Done when** every changed line has an official source with its date, or the task notes that nothing has changed.

**Watch out.** NASA names regions, not points. Do not give a region the coordinates of a landing point.

## 14. Small ones

All are in [WorldSim/TASKS.md](WorldSim/TASKS.md) and need Python alone. T10e, T22g, T23c and T23d also need the NASA files:

- **T22f.** The tides at CR1 are those of a rigid Moon. Add the Moon's own answer. Its strength changes by the factor 1 + h₂ − 1.5 k₂ and its tilt by 1 + k₂ − h₂. With the measured h₂ of 0.0387 and k₂ of 0.0242 that is +0.2% and −1.5%. `tides()` is in [gravity.py](WorldSim/worldsim/gravity.py). Find a source for the two formulas and give the tilt as a series in time.
- **T8.** Compare the column of air with the 1976 US Standard Atmosphere.
- **T7.** Compare the temperatures and wave speeds inside the Earth with published ones.
- **T10e.** Work out when the Earth can be seen from CR1, with the geometry and dates written down.
- **T22g.** Use the 5 m maps of NASA right beside each point for gravity, and give the top meters of soil their lower density.
- **T23c, T23d.** Finer heights around the Apollo and Chang'e sites, and the north polar maps, without making the page too large for a phone.

## Waiting, or only for Jericho

- Opening the Moon map on a real iPhone (T23e), and merging pull requests.
- Better measurements that do not exist yet: gas temperatures at redshifts 5.4 to 6, counts of gas clouds of 10¹⁶ to 10^17.5 atoms per cm² at redshifts 3.5 to 5, and more helium spectra at redshifts 2.9 to 3.4. Look for new papers on these now and then.

Everything else that is open stands in [UniverseSim/ROADMAP.md](UniverseSim/ROADMAP.md), [UniverseSim/OPEN_QUESTIONS.md](UniverseSim/OPEN_QUESTIONS.md) and [WorldSim/TASKS.md](WorldSim/TASKS.md).
