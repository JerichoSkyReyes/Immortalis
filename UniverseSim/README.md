# Immortalis · UniverseSim 8.5 development

[Open the replay in your browser](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/Immortalis.html). For local use, open [START_HERE.html](../START_HERE.html) or [the complete offline replay](runs/Immortalis.html) after extracting the project. Files ending in `.html.in` are templates. The replay includes 25 simulated epochs of a 160 comoving Mpc box, from redshift 19 to 2. The highest resolution shown is 128³. The separate 192³ calculation contributes numerical comparisons only.

[The first three billion years](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/EarlyUniverse.html) ([offline page](runs/EarlyUniverse.html)) draws the early-universe solvers against measurements. Its curves are in [CSV files](runs/early_universe/README.md). [The universe up to today](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/Today.html) ([offline page](runs/Today.html)) plays a box of 256³ particles that gravity alone carries from redshift 19 to the present. [A halo like the Milky Way's, up close](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/MilkyWay.html) ([offline page](runs/MilkyWay.html)) flies into one halo of that box, run again with particles 4,096 times lighter, and compares its small galaxies with those around the Milky Way. [The guide](../GUIDE.md) explains each result in plain words.

The two components are collisionless cold particles and an adiabatic ideal gas. They source one gravitational potential. The full background includes additional smooth components. The common expansion used for RAMSES comparisons includes only matter and a cosmological constant. The initial 400 km/s sound speed in the main comparison is artificial. The run to today and the halo up close hold matter without gas. The galaxy in the middle of that halo and the stars in its small clumps are put in by measurements and published rules. The results do not establish a real gas temperature, form galaxies or track the Solar System.

## Start with the evidence

| Document | Purpose |
|---|---|
| [Measured results](RESULTS.md) | Scale limits, seed dependence, time control, pressure sensitivity and the finer reference |
| [Gravity and gas refinement](REFINEMENT.md) | Separate particle sampling, mesh spacing and density measurements |
| [Force resolution](FORCE_STUDY.md) | A doubled Poisson grid, gas self-gravity and comparison against RAMSES |
| [Gas transport](TRANSPORT.md) | Smooth shear waves and [angled waves crossing two grid directions](OBLIQUE.md) |
| [Direct HYREC-2](HYREC.md) | Two RECFAST fits against a separate multilevel recombination code |
| [JWST galaxy samples](JWST_SOURCES.md) | How assumptions about unseen galaxies affect reionization |
| [Recombination](RECOMBINATION.md) | Hydrogen and helium recombination, last scattering, the acoustic scale and the starting gas temperature, against Planck 2018, CAMB and CLASS |
| [Nucleosynthesis](BBN.md) | Primordial helium, deuterium, helium-3 and lithium-7 from the baryon density and neutron lifetime, against measured abundances, PRIMAT, PArthENoPE and PRyMordial |
| [Reionization](REIONIZATION.md) | The ionization history after recombination and the CMB optical depth, against Planck 2018, CAMB, CLASS and measured neutral fractions at z ≈ 6–7.5 |
| [Reionization by galaxies and quasars](IONIZING_SOURCES.md) | Ionized fractions of hydrogen and helium and the optical depth from measured galaxy and quasar light, against Madau & Haardt's own calculation, Planck 2018, measured neutral fractions and three sets of measured ionizing emissivity |
| [Ultraviolet background](UV_BACKGROUND.md) | The spectrum, photoionization and heating rates and mean free paths of the light from measured galaxies and quasars, against Puchwein et al.'s own calculation, measured H I photoionization rates and mean free paths, and the forest temperatures it gives |
| [Source fit](SOURCE_FIT.md) | The galaxy escape fraction, the quasar light and the size of the last neutral islands fitted to the measured H I photoionization rates and the mean free path at z = 6 with the ultraviolet background in the loop, checked against unfitted emissivities, mean free paths, forest temperatures, the escape fraction measured at z ≈ 3 and the end of helium reionization |
| [Helium fit](HELIUM_FIT.md) | The same sources fitted to the measured He II photoionization rates as well, with the quasar spectral index free, checked against quasar spectra, a second He II analysis, unfitted emissivities, mean free paths and forest temperatures |
| [Quasar light](QUASAR_LIGHT.md) | Why the forests want less than a third of the counted quasar light: the measured escape fraction of quasars, two published counts, broken spectra and other H I and He II rates put into the same fit |
| [Hydrogen rate with redshift](RATE_SHAPE.md) | Why the measured H I rate has another shape with redshift than the model: DESI's 2025 paths of ionizing light, absorbers that evolve differently, three quasar counts and a bend in the galaxies' escape fraction put into the same fit |
| [Small gas clouds](SMALL_CLOUDS.md) | Three groups of absorbing clouds fitted to clouds counted by size, DESI's paths, counts of Lyman-limit systems and the ionization rates, and tested on Hubble's half-opaque clouds and DESI's mean Lyman-alpha absorption |
| [Middle-sized gas clouds at early times](EARLY_CLOUDS.md) | Whether clouds of about 10¹⁷ cm⁻² become rarer toward higher redshift: six laws for their number fitted to the absorber data alone, surveys at z = 3–5 counted again on simulated sightlines, and the whole fit repeated with a steady number |
| [Paths of ionizing light at early times](EARLY_PATHS.md) | Why ionizing light got less far at z = 5–6 than in the model: Gaikwad et al. 2026's paths and newer limits on neutral gas in the fit, a later end of reionization, clouds that respond to the light and clouds that change freely |
| [End of hydrogen reionization](PHOTON_COUNT.md) | When the last neutral hydrogen goes if it is ionized only by the photons that it absorbs: the light that helium, gas clouds and the last neutral islands take, a new fit without an assumed clumping factor, and three definitions of that factor compared |
| [Sizes of the last neutral islands](ISLAND_SIZES.md) | A box of gas 300 Mpc wide in which the fitted galaxies and quasars ionize the last neutral hydrogen. It gives the sizes of the neutral islands, and with them a new fit in which no size is tuned |
| [Too little ionizing light](RATE_GAP.md) | Why the model's H I rate was 16% below the measured one: the absorption, gas temperature and simulation behind Becker & Bolton's rates tested one by one, rates of five other simulations, and a new fit with newer absorption above z = 4.5 |
| [Gas temperature behind the measured light](RATE_TEMPERATURE.md) | Why Gaikwad et al. 2023 and Bosman et al. 2022 find rates that differ by a factor of 1.3–1.5 from the same spectra: the gas temperature that each assumes. A new fit with one temperature behind every early rate, and what a cooler or warmer gas would change |
| [Gas ionized at different times](GAS_MIX.md) | The gas of the model's own reionization, patch by patch, in the fit: its temperature from z = 6 to 2, why it was estimated too hot before, and what is still too hot |
| [How quasars finish the helium](HELIUM_END.md) | Why helium reionization ended too early and left the gas 35% too hot: photons that gas clouds take, measured X-rays of quasars, a box of quasar bubbles 400 Mpc wide, He II rates for the model's own gas, and a new fit with 22 versions, checked against the helium that is left, other He II rates and other temperatures |
| [Does helium run out abruptly?](HELIUM_SPECTRA.md) | Why Gaikwad et al. 2025 read a sharper end from the He II forest than the model has: mock spectra through the box of quasar bubbles beside 185 measured depths, the share of helium that they allow, a stand-in for the study's kind of model tested on spectra with a known answer, and a new fit to the spectra themselves with 23 versions |
| [How hot does the first light make the gas?](FRONT_HEAT.md) | The heat behind the edges of ionized regions, assumed to be 20,000 K before, now calculated from the light that reaches the edges in the project's own box: a solver checked against D'Aloisio et al. 2019, boxes with cells down to 0.52 Mpc, a new fit with 26 versions, and why the measurements would still like a third less |
| [The universe up to today](TODAY.md) | The 10.51 billion years between redshift 2 and the present: 16.8 million particles under gravity, against RAMSES with a refining mesh, linear theory, HMCode2020, published counts and growth of halos, three galaxy surveys and four counts of clusters, and what is still missing between this box and the Moon |
| [A halo like the Milky Way's, up close](MILKY_WAY.md) | One halo of that box run again with three levels of detail, down to particles of 2.3 million suns: a tree code for it, checked against RAMSES, GIZMO and other steps, forces and starts, and the halo beside published growth, profiles and counts of small clumps, and beside the Milky Way's rotation, mass and satellites |
| [Small galaxies in the halo](SATELLITES.md) | That halo and three others run on with a growing galaxy in the middle. Five published rules give the small clumps stars, and the small galaxies stand beside the 67 known satellites of the Milky Way: their number, light, distances, orbits, speeds and how flat they lie |
| [Gas clouds](GAS_CLOUDS.md) | Thin and thick absorbing clouds that evolve separately, fitted to DESI's paths and to counts of Lyman-limit systems, and Becker & Bolton's H I rates worked out again with DESI's Lyman-alpha absorption and with the model's own gas temperature |
| [Gas temperature after reionization](IGM.md) | Hydrogen and helium reionization and the temperature of the gas between galaxies under a published ultraviolet background, against the authors' own calculation, five sets of Lyman-alpha forest temperatures, measured neutral fractions and Planck's optical depth |
| [Independent checks](CROSSCHECK.md) | Which code tested which quantity, plus rejected runs |
| [Reproduction](REPRODUCE.md) | Test environment, offline checks, optional raw archives and solver commands |
| [Roadmap](ROADMAP.md) | Priorities and open numerical questions |

The main Python package is [immortalis](immortalis). Its [validation utilities](validation) and [tests](tests) run independently of WorldSim. Windows was used for the measured volumes with gas, and Linux for the run to today and the halo up close. From this directory, in an environment with the pinned scientific packages, the following commands read the saved numerical evidence and run the unit tests.

    python -m pip install -r requirements-field.txt
    python -m validation.verify_release
    python -m unittest discover -s tests -t .

The numerical verifier uses the checked-in compact measurements. The optional full arrays are needed to regenerate the HTML viewer and recompute the energy budget. The C++ backend and external engines are separate build options. Native-only tests skip when that library is unavailable.

## History

[8.4 gravity and gas](RESULTS.v8.4.md), [8.4 external comparisons](CROSSCHECK.v8.4.md), [the earlier gravity report](GRAVITY_REPORT.md), and the older background and constant audits remain available. Historical scripts and reports use their original run names. [The legacy snapshots](history/8.4/runs) are separate from the current [8.5 evidence](runs). Original user-provided inputs are recorded in the parent repository.

The optional metadata exporter uses the run to today. It never reads a Moon or Earth model and cannot modify one.
