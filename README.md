# Immortalis

**[Open all eleven viewers in your browser](https://jerichoskyreyes.github.io/Immortalis/)** · Works on phones and computers. No installation or ZIP required.

[Universe replay](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/Immortalis.html) · [The first three billion years](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/EarlyUniverse.html) · [The universe up to today](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/Today.html) · [A halo like the Milky Way's](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/MilkyWay.html) · [Moon map](https://jerichoskyreyes.github.io/Immortalis/WorldSim/outputs/Map.html) · [Moon surface](https://jerichoskyreyes.github.io/Immortalis/WorldSim/outputs/Surface.html) · [Lunar crust](https://jerichoskyreyes.github.io/Immortalis/WorldSim/outputs/Crust.html) · [Moon interior](https://jerichoskyreyes.github.io/Immortalis/WorldSim/outputs/Moon.html) · [Earth and Moon report](https://jerichoskyreyes.github.io/Immortalis/WorldSim/outputs/report.html)

**New here?** [GUIDE.md](GUIDE.md) explains in plain words what each result means and how to open every viewer and data file.

**Work in progress** &middot; This project studies how gravity shapes matter at two scales. **UniverseSim** follows gravity, particles and gas in a cosmological volume. **Jericho WorldSim** models Earth, the Moon and lunar terrain. A small optional exchange compares their units and epochs. Both models retain their own state, coordinates, tests and source data.

The long-term goal is to connect these scales through a tested physical history. Since 31 December 2026 the cosmological calculation [runs up to today](UniverseSim/TODAY.md). Before that it stopped at redshift 2, about 10.51 billion years before the present-day Moon used here. What still separates the two is size: the smallest cell is 1.0 million light-years wide. Since 1 January 2027 [one halo as heavy as the Milky Way's](UniverseSim/MILKY_WAY.md) is followed down to about 2,100 light-years in a run of its own, with gravity alone. [A galaxy pulls in its middle and its small clumps have stars](UniverseSim/SATELLITES.md), but both were put in by measurements and published rules. So there is no Milky Way, Sun or Moon in either. [The exchange report](Exchange/README.md) compares the two and keeps the simulations independent.

## Start a review

| Question | Where to look |
|---|---|
| What does each result mean, and how do I open it? | [The guide](GUIDE.md) |
| What happened in the 10.51 billion years between the simulated universe and today? | [The same box run on to today, against RAMSES, theory and telescopes](UniverseSim/TODAY.md) |
| What does a halo like the Milky Way's look like inside? | [One halo of that box run again with particles 4,096 times lighter, next to RAMSES, published halos and the Milky Way](UniverseSim/MILKY_WAY.md) |
| Does such a halo have as many small galaxies as the Milky Way? | [Four halos with a galaxy in the middle and stars by five published rules, next to the 67 known satellites](UniverseSim/SATELLITES.md) |
| Which early-universe results agree with measurements? | [All comparisons, with verdicts](UniverseSim/runs/EarlyUniverse.html#comparisons) and [their data files](UniverseSim/runs/early_universe/README.md) |
| What changes with new JWST galaxy measurements? | [Bright galaxies and uncertain faint light](UniverseSim/JWST_SOURCES.md) |
| How well does the early-universe model reproduce an independent calculation? | [Direct HYREC-2 comparison](UniverseSim/HYREC.md) |
| How well do two simulation engines agree? | [Three-seed comparison](UniverseSim/RESULTS.md) and [independent checks](UniverseSim/CROSSCHECK.md) |
| Why does the 20–40 Mpc comparison fail? | [Particle count, mesh size and measurement effects](UniverseSim/REFINEMENT.md) |
| How cold is the ground at the lunar south pole? | [Ground temperatures and the Diviner comparison](WorldSim/README.md#ground-temperatures) |
| How much regolith does a lunar habitat need against radiation? | [Doses under regolith cover](WorldSim/README.md#radiation-under-regolith-cover) |
| How hard can a moonquake shake a lunar base? | [Moonquake loads](WorldSim/README.md#moonquake-loads) |
| How strong is gravity at the base site, and which way is down? | [Local gravity](WorldSim/README.md#local-gravity) |
| Do the interior models stretch like the real Moon under Earth's tide? | [Tidal stretch](WorldSim/README.md#tidal-stretch-of-the-interior-models) |
| Does creep in the interior explain the monthly and yearly tidal lag? | [Creep and the tidal lag](WorldSim/README.md#creep-and-the-tidal-lag) |
| Can the tidal lag stay small over years? | [The soft layer](WorldSim/README.md#the-lag-over-years-a-soft-layer-above-the-core) and [the original laser-ranging limits](WorldSim/LUNAR_TIDES.md) |
| Is the Moon's near side softer than its far side? | [Near side and far side](WorldSim/README.md#near-side-and-far-side-the-degree-3-tide) |
| How closely does the simulated Moon follow JPL's orbit? | [Four 28-day comparisons](WorldSim/README.md#lunar-orbit-check) and [reference samples](WorldSim/evidence/orbit_de421.json) |
| When did the universe become transparent, and how warm was the gas? | [Recombination against Planck 2018, CAMB and CLASS](UniverseSim/RECOMBINATION.md) |
| How much helium and deuterium did the first minutes make? | [Nucleosynthesis against measured abundances and other codes](UniverseSim/BBN.md) |
| When did the first galaxies reionize the universe? | [Reionization against Planck 2018, CAMB, CLASS and quasar spectra](UniverseSim/REIONIZATION.md) |
| Were galaxies and quasars bright enough to reionize the universe? | [Reionization by measured galaxies and quasars](UniverseSim/IONIZING_SOURCES.md) |
| How strong was the ultraviolet light between galaxies? | [Ultraviolet background of measured galaxies and quasars](UniverseSim/UV_BACKGROUND.md) |
| How much of their light escaped galaxies, and how much came from quasars? | [Sources fitted to the measured ionization rate](UniverseSim/SOURCE_FIT.md) |
| How hard is the light of quasars, and when did helium lose its second electron? | [Sources fitted to the hydrogen and helium forests](UniverseSim/HELIUM_FIT.md) |
| Why does the gas between galaxies see so little quasar light? | [The measured escape of quasar light in the same fit](UniverseSim/QUASAR_LIGHT.md) |
| Why did the ionization of hydrogen change with time as it did? | [New gas measurements and three quasar counts in the same fit](UniverseSim/RATE_SHAPE.md) |
| How many gas clouds block the light between galaxies, and does the hydrogen rate fit then? | [Thin and thick clouds fitted to DESI and to counts](UniverseSim/GAS_CLOUDS.md) |
| How many of those clouds are small, and does the model predict counts it has not seen? | [Clouds of three sizes, tested on Hubble and DESI](UniverseSim/SMALL_CLOUDS.md) |
| Were middle-sized clouds rarer when the universe was younger? | [Six ways their number could change, and an older survey counted again](UniverseSim/EARLY_CLOUDS.md) |
| Why did ionizing light get less far when the universe was a billion years old? | [Newer measurements in the fit, and gas clouds that respond to weaker light](UniverseSim/EARLY_PATHS.md) |
| When did the last neutral hydrogen between galaxies disappear? | [Counting the photons that ionize it](UniverseSim/PHOTON_COUNT.md) |
| How do the last patches of neutral hydrogen disappear? | [A simulated box in which light eats into them](UniverseSim/ISLAND_SIZES.md) |
| Why did the model have too little ionizing light? | [The measured rates taken apart, and newer spectra in the fit](UniverseSim/RATE_GAP.md) |
| Why do two studies of the same quasars find different light? | [They assume different gas temperatures, and what that changes](UniverseSim/RATE_TEMPERATURE.md) |
| Does the model's own gas have the right temperature? | [Every patch of gas followed from the time it was ionized](UniverseSim/GAS_MIX.md) |
| When did quasars finish the helium, and how much did that heat the gas? | [The light that helium really gets, measured X-rays and a box of quasar bubbles](UniverseSim/HELIUM_END.md) |
| Does the helium run out abruptly, as a 2025 study reads from spectra? | [Mock spectra through a box of quasar bubbles, beside 185 measured ones](UniverseSim/HELIUM_SPECTRA.md) |
| How hot does the first light leave the gas that it ionizes? | [The heat calculated from the light at the edge, instead of assumed](UniverseSim/FRONT_HEAT.md) |
| How hot did reionization make the gas between galaxies? | [Gas temperature against Lyman-alpha forest measurements](UniverseSim/IGM.md) |
| How much does the gravity grid change the result? | [Force comparison against RAMSES](UniverseSim/FORCE_STUDY.md) |
| Does gas pressure drift without gravity? | [Controlled transport tests](UniverseSim/TRANSPORT.md) and [waves crossing two grid directions](UniverseSim/OBLIQUE.md) |
| What did the Moon data constrain? | [Lunar models, fitted values and discrepancies](WorldSim/MOON_REPORT.md) |
| What still fails? | [Research status](STATUS.md), [universe priorities](UniverseSim/ROADMAP.md) and [WorldSim questions](WorldSim/TASKS.md) |
| Can I reproduce the checks? | [Data inventory](DATA.md), [UniverseSim commands](UniverseSim/REPRODUCE.md) and [WorldSim setup](WorldSim/README.md) |

## Open the simulations

**Offline on a computer.** [Download the full project ZIP](https://github.com/JerichoSkyReyes/Immortalis/archive/refs/heads/main.zip), extract the entire archive and open [START_HERE.html](START_HERE.html). Keep both project folders beside it.

**On a phone.** Use [the website](https://jerichoskyreyes.github.io/Immortalis/) in a browser. File manager previews can block scripts or hide neighboring files. When a local link cannot reach its target, the launcher and the lunar viewers can open the corresponding hosted page. If you have an older copy that reports ERR_FILE_NOT_FOUND, reopen the website or download a fresh copy.

The complete pages end in `.html`. Files ending in `.html.in` are builder templates. [START_HERE.html](START_HERE.html) also includes the earlier [gravity](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/history/8.4/runs/Gravity.html) and [gas](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/history/8.4/runs/Gas.html) views. The saved UniverseSim replay covers the original runs with gas, which stop at redshift 2. The new force and transport experiments have their own numerical reports.

**Single-file mode.** Run `python tools/single_file.py ../Immortalis-Offline.html` with Python 3.11 or later. This creates a portable HTML file containing the eleven complete viewers, the 35 report downloads, the 35 early-universe data files, the 12 of the run to today and the 21 of the halo up close. Open it in a current browser with JavaScript and gzip decompression support. Only the selected viewer is decompressed. Use All simulations or the browser Back button to switch pages. The separate [early-universe page](UniverseSim/runs/EarlyUniverse.html), [the page of the run to today](UniverseSim/runs/Today.html) and [the page of the halo](UniverseSim/runs/MilkyWay.html) also carry their downloads when opened by themselves. External research references still need internet access.

For a smaller ZIP of the original files, run `python tools/package_viewers.py ../Immortalis-Viewers.zip`. Check the pages and their links with `python tools/check_start.py`. The optional [browser tests](tools/check_navigation.py) use Playwright with Chrome or `--webkit`. Pass `--standalone ../Immortalis-Offline.html` to include offline navigation and download checks.

| Simulation | Open online | What you can inspect |
|---|---|---|
| [UniverseSim](UniverseSim/README.md) | [Immortalis](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/Immortalis.html) | Replay 25 stored epochs. Compare gas and cold density fields with RAMSES at three resolutions. |
| UniverseSim | [The first three billion years](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/EarlyUniverse.html) | Read nucleosynthesis, recombination, reionization, the ultraviolet background and the gas temperature against measurements. Download each curve as CSV. |
| UniverseSim | [The universe up to today](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/Today.html) | Play gravity's work from 190 million years after the Big Bang to today. Look at galaxy clusters as they form, and compare them with telescopes. |
| UniverseSim | [A halo like the Milky Way's, up close](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/MilkyWay.html) | Fly from the whole box into one halo of dark matter and play its history. See its small galaxies next to the known ones around us, and compare its rotation with the Milky Way's. |
| [WorldSim](WorldSim/README.md) | [Moon map](https://jerichoskyreyes.github.io/Immortalis/WorldSim/outputs/Map.html) | Zoom to 20 m terrain at the south pole. See every named crater, the planned landing regions and bases, and past landings, with height, slope, sunlight and composition at any spot. |
| WorldSim | [Lunar crust](https://jerichoskyreyes.github.io/Immortalis/WorldSim/outputs/Crust.html) | Compare the near and far sides, switch among four crust maps and export a cross section. |
| WorldSim | [Lunar surface](https://jerichoskyreyes.github.io/Immortalis/WorldSim/outputs/Surface.html) | Inspect LOLA topography, radius conventions and profile samples. |
| WorldSim | [Lunar interior](https://jerichoskyreyes.github.io/Immortalis/WorldSim/outputs/Moon.html) | Explore 84 spherical models and compare gravity, density and pressure. |
| WorldSim | [Run report](https://jerichoskyreyes.github.io/Immortalis/WorldSim/outputs/report.html) | See the Earth and Moon model, sunlight calculations, soil checks, ground temperatures, radiation, moonquake loads, local gravity, and the tidal stretch and lag of the interior models. |

## What the evidence supports

**UniverseSim 8.5 development** passed the smooth two-component pilot checks. Across three matched seeds, density and velocity comparisons passed the project criteria at wavelengths of 40–160 comoving Mpc. The 20–40 Mpc band still fails spatial refinement. [The new measurements](UniverseSim/REFINEMENT.md) separate the effects of particle count, grid spacing and how the density is measured. A [doubled gravity grid and revised gas transport](UniverseSim/FORCE_STUDY.md) improved final density agreement with RAMSES on all three seeds. Pressure perturbations still differed by 14–29% in the shortest band. [Shear tests](UniverseSim/TRANSPORT.md) show pressure drift even without gravity. The simulation cannot support temperature predictions. A [recombination solver](UniverseSim/RECOMBINATION.md) now computes when the universe became transparent instead of taking it from Planck: at Planck 2018's mean parameters it gives the CMB acoustic angle 100θ\* = 1.041188 against the measured 1.04119 ± 0.00029, and it reproduces the gas temperature that starts the volume runs to 2 × 10⁻⁶. A [nucleosynthesis solver](UniverseSim/BBN.md) computes the primordial helium and deuterium from the baryon density and the neutron lifetime: Y_p = 0.24685 against the measured 0.2453 ± 0.0034 and D/H = 2.497 × 10⁻⁵ against (2.527 ± 0.030) × 10⁻⁵. Its lithium-7 is three times the measured value, as in other codes. A [reionization history](UniverseSim/REIONIZATION.md) turns Planck's optical depth into the redshift at which the universe was half ionized, z_re = 7.84, and compares it with neutral hydrogen measured in quasar spectra: those measurements alone imply an optical depth within 1.2 σ of Planck's, but at z ≈ 7 they find much more neutral gas than Planck's simple tanh shape. [The run to today](UniverseSim/TODAY.md) carries the box on to the present with gravity alone. Its long waves agree with RAMSES within 0.2%, structure grows as fast as three galaxy surveys measure, and the number of galaxy clusters agrees with one of four counts by telescopes. The centers of its halos are far too thin. [One halo as heavy as the Milky Way's](UniverseSim/MILKY_WAY.md) was therefore run again with particles of 2.3 million suns. Between the last two levels of detail its mass changes by 0.6% and its rotation by at most 3%. RAMSES, run beside a coarser version, agrees within 5%. With the Milky Way's measured stars and gas put into its middle the disk turns at 236 km/s at the place of the Sun, where 229 are measured. [In a second round](UniverseSim/SATELLITES.md) a growing galaxy pulls in its middle, and published rules give its small clumps stars. Four halos run like this have 8, 19, 16 and 18 small galaxies brighter than 130,000 suns. The Milky Way has 14. In the runs 41% of them sit in clumps that were lost there, because a clump of few particles falls apart too easily. A published formula says what should be left of each of these. See [measured results](UniverseSim/RESULTS.md), [independent checks](UniverseSim/CROSSCHECK.md) and [reproduction commands](UniverseSim/REPRODUCE.md).

**WorldSim 0.5** reproduces the 15 supplied T15 results byte for byte. Eight additional fits use four [GRAIL crust maps](https://doi.org/10.5281/zenodo.997347). The far side averages 7.95–8.84 km thicker than the near side in those models. Mass and the solid moment of inertia constrain the fitted mantles. The [Moon report](WorldSim/MOON_REPORT.md) documents nonuniqueness, a south-pole data discrepancy and the unresolved radial benchmark. In a separate [Earth–Moon–Sun test](WorldSim/README.md#lunar-orbit-check), daily lunar positions stayed within 1.50 km of JPL DE421 across four 28-day windows. Each window starts from DE421 data. Long-term orbital accuracy remains open. A [ground temperature model](WorldSim/README.md#ground-temperatures) reproduces equatorial and buried Apollo measurements within 5 K but runs colder than Diviner at Connecting Ridge. [Published radiation doses](WorldSim/README.md#radiation-under-regolith-cover) show that a few centimetres of regolith stop large solar particle events, while 1.2 m removes only 35% of the cosmic-ray dose. [Moonquake loads](WorldSim/README.md#moonquake-loads) collects the Apollo shallow-moonquake record and the only published lunar site hazard study, whose 475-year shaking is close to lunar gravity itself. [Local gravity](WorldSim/README.md#local-gravity) from NASA's GRAIL model puts the plumb line at the Connecting Ridge site 75 arcseconds off the direction to the Moon's centre, so the level surface departs from LOLA heights by metres within a few kilometres. Adding the hills too small for GRAIL, at a rock density fitted to GRAIL, raises gravity there by 30 mGal and moves the plumb line by 1.5 arcseconds. The [tidal stretch](WorldSim/README.md#tidal-stretch-of-the-interior-models) of every interior model, with stiffness from a seismic model, comes out 7–10% below GRAIL's monthly k2 before any creep, while the density models differ by only 2.4%. [Creep](WorldSim/README.md#creep-and-the-tidal-lag) fitted to the monthly tide predicts the yearly tide only when a soft layer of about 3–4 × 10^15 Pa s sits at the base of the mantle, as recent GRAIL studies also find; GRAIL's newest k3 needs a difference between the near and far side that a layered model cannot have.

**[Exchange](Exchange/README.md)** checks metadata and reports why the simulations cannot yet share live dynamics. The final cosmological sample is now today, as in WorldSim, but one of its cells is about 2.8 quadrillion Moons wide. No lunar site, orbit, temperature or position is inferred from that volume.

## Verify a clean checkout

From the repository root, with Python 3.11 or newer, run the following for the file inventory and the paired metadata. This needs only the standard library.

    python tools/verify.py

Each project can also be used separately. See [WorldSim setup](WorldSim/README.md) and [UniverseSim setup](UniverseSim/README.md) for their own environments and tests. The numerical comparisons read the stored spectra, so a fresh solver build is optional.

On 18 December UniverseSim passed [375 tests](UniverseSim/TESTS_EARLY.txt) on Windows with native kernels enabled, and WorldSim passed all 301 of its tests there with the full site cache. WorldSim also passed 301 tests on Linux with Python 3.13. The merged 15 December version passed all 216 of its tests on Windows with Python 3.15, and its ground temperature and radiation results matched Linux exactly. Without the NASA cache, 17 WorldSim tests skip. These are software checks. Their scope is narrower than the physical questions above.

Since 2 January 2027 [GitHub runs the tests of both projects](https://github.com/JerichoSkyReyes/Immortalis/actions/workflows/checks.yml) on Linux and on Windows for every change. [AGENTS.md](AGENTS.md#checks) says what that covers.

## Project records

- **Working on the project with an AI assistant?** Start with [AGENTS.md](AGENTS.md) for the shared rules and checks, then [HANDOFF.md](HANDOFF.md) for where the work stands. [TODO.md](TODO.md) is the list of next tasks, written so that Grok or any other assistant can take one without knowing the rest. Claude and ChatGPT follow the same files.
- [Research status](STATUS.md) records completed and interrupted work. [Universe roadmap](UniverseSim/ROADMAP.md) and [WorldSim questions](WorldSim/TASKS.md) keep the plans separate.
- [Original inputs](Originals/README.md) retain the supplied files and prior source material for comparison. Historical instructions are documents of earlier work.
- [Data inventory](DATA.md) explains which measurements are in Git, how to check the optional large archives and how to reproduce external inputs.
- [Source and rights notes](SOURCES.md) record upstream dependencies, scientific references and data attribution.
