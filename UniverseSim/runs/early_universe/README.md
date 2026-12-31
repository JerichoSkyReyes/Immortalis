# Early-universe data files

Written by `python -m validation.early_view` from `UniverseSim`. Do not edit by hand. Each CSV has one header row and plain numbers with six significant digits. A blank cell means the quantity does not exist there. [data.json](data.json) holds the same tables with these descriptions, and [EarlyUniverse.html](../EarlyUniverse.html) draws them. [GUIDE.md](../../../GUIDE.md) explains the results.

## [thermal_history.csv](thermal_history.csv)

**Temperature of the light and the gas, one second to today**, 392 rows. Joined from the nucleosynthesis solver (to 1 keV), the expansion alone (to z = 10,000), the recombination solver (to z = 20) and the gas parcel in the published ultraviolet background. Report: [README.md](../../README.md).

| Column | Unit | Meaning |
|---|---|---|
| `time_s` | s | Age of the universe |
| `z` |  | Redshift; blank while electrons and positrons still annihilate |
| `light_temperature_K` | K | Temperature of the light |
| `gas_temperature_K` | K | Temperature of the ordinary matter, at average density |
| `electrons_per_hydrogen` |  | Free electrons per hydrogen nucleus; blank during nucleosynthesis |
| `from` |  | Solver that gave the row |

## [nucleosynthesis.csv](nucleosynthesis.csv)

**Nuclei in the first two weeks**, 371 rows. Number of each nucleus per baryon (proton or neutron, free or bound) as the universe cools from 10 MeV to 1 keV. Multiply by the mass number for the share of the mass. Tritium decays to helium-3 and beryllium-7 turns into lithium-7 later, so the quoted abundances add each pair. Report: [BBN.md](../../BBN.md).

| Column | Unit | Meaning |
|---|---|---|
| `time_s` | s | Time since the start of the expansion |
| `photon_temperature_MeV` | MeV | Temperature of the light and the plasma |
| `photon_temperature_K` | K | The same temperature in kelvin |
| `neutrino_temperature_MeV` | MeV | Effective neutrino temperature |
| `n` | per baryon | Number of neutrons |
| `p` | per baryon | Number of protons |
| `d` | per baryon | Number of deuterium |
| `t` | per baryon | Number of tritium |
| `he3` | per baryon | Number of helium-3 |
| `he4` | per baryon | Number of helium-4 |
| `li7` | per baryon | Number of lithium-7 |
| `be7` | per baryon | Number of beryllium-7 |

## [recombination.csv](recombination.csv)

**Recombination**, 387 rows. Hydrogen and helium capturing their electrons, for a universe that never forms stars. Below redshift 20 use gas_temperature.csv and reionization.csv instead. Report: [RECOMBINATION.md](../../RECOMBINATION.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift |
| `age_yr` | yr | Age of the universe |
| `ionized_hydrogen` | fraction | Share of hydrogen that is ionized |
| `ionized_helium` | fraction | Share of helium that has lost at least one electron |
| `electrons_per_hydrogen` |  | Free electrons per hydrogen nucleus, helium's included |
| `gas_temperature_K` | K | Temperature of the gas |
| `light_temperature_K` | K | Temperature of the cosmic microwave background |
| `optical_depth` |  | Thomson optical depth from today to z, without reionization; blank above z = 3000 |
| `last_scattering_per_z` | per unit redshift | Chance that a photon seen today last scattered at z; blank above z = 3000 |

## [reionization.csv](reionization.csv)

**Neutral hydrogen and ionized helium**, 321 rows. Share of hydrogen still neutral, and share of helium that has lost both electrons, in each model. The tanh and gas-parcel columns are fractions of the gas; the sources columns are fractions of the volume. Report: [REIONIZATION.md](../../REIONIZATION.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift |
| `age_gyr` | Gyr | Age of the universe in billions of years |
| `neutral_tanh` | fraction | Planck's tanh shape at Planck's optical depth 0.0561 |
| `neutral_tanh_tau_low` | fraction | The same at 0.0561 - 0.0071 |
| `neutral_tanh_tau_high` | fraction | The same at 0.0561 + 0.0071 |
| `neutral_published_uv` | fraction | Gas parcel in the published Puchwein et al. 2019 ultraviolet background |
| `neutral_sources` | fraction | Volume not yet ionized by the measured galaxies and quasars, escape fraction 0.2 |
| `neutral_sources_fit` | fraction | The same with an escape fraction fitted to Planck, two emissivity sets and neutral fractions |
| `neutral_sources_uv` | fraction | Gas parcel in the ultraviolet background computed from those sources (0.2) |
| `helium_published_uv` | fraction | Doubly ionized helium, gas parcel, published background |
| `helium_sources` | fraction | Doubly ionized helium by volume, measured sources (0.2) |
| `helium_sources_uv` | fraction | Doubly ionized helium, gas parcel, computed background (0.2) |

## [ionizing_photons.csv](ionizing_photons.csv)

**Ionizing photons from galaxies and quasars**, 301 rows. Photons above 13.6 eV that reach intergalactic space each second, per comoving cubic megaparsec. Report: [IONIZING_SOURCES.md](../../IONIZING_SOURCES.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift |
| `age_gyr` | Gyr | Age of the universe in billions of years |
| `galaxies` | 1e51 photons/s/Mpc^3 | Galaxies, escape fraction 0.2 |
| `quasars` | 1e51 photons/s/Mpc^3 | Quasars |
| `total` | 1e51 photons/s/Mpc^3 | Both |
| `total_fit` | 1e51 photons/s/Mpc^3 | Both, with the fitted escape fraction |
| `escape_fraction_fit` | fraction | The fitted escape fraction |

## [uv_background.csv](uv_background.csv)

**Ultraviolet background**, 301 rows. How fast the light between galaxies ionizes and heats an atom, and how far that light travels. Computed from the measured galaxies and quasars (escape fraction 0.2) unless the name says otherwise. Report: [UV_BACKGROUND.md](../../UV_BACKGROUND.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift |
| `age_gyr` | Gyr | Age of the universe in billions of years |
| `gamma_hi` | 1/s | Photoionizations per second per neutral hydrogen atom |
| `heat_hi` | eV/s | Heating per neutral hydrogen atom |
| `gamma_hei` | 1/s | Photoionizations per second per neutral helium atom |
| `heat_hei` | eV/s | Heating per neutral helium atom |
| `gamma_heii` | 1/s | Photoionizations per second per singly ionized helium ion |
| `heat_heii` | eV/s | Heating per singly ionized helium ion |
| `free_path_912_mpc` | proper Mpc | Mean free path of photons that just ionize hydrogen (912 A) |
| `free_path_228_mpc` | proper Mpc | Mean free path of photons that just ionize He II (228 A) |
| `gamma_hi_fit` | 1/s | gamma_hi with the fitted escape fraction |
| `gamma_heii_fit` | 1/s | gamma_heii with the fitted escape fraction |
| `free_path_912_fit_mpc` | proper Mpc | free_path_912_mpc with the fitted escape fraction |
| `gamma_hi_published` | 1/s | Puchwein et al. 2019, Table D1; blank above z = 15.1 |
| `gamma_heii_published` | 1/s | Puchwein et al. 2019, Table D1; blank above z = 15.1 |

## [forest_fit.csv](forest_fit.csv)

**Galaxies and quasars fitted to both forests**, 301 rows. The measured galaxies and quasars with less of their light escaping, fitted to 121 measurements of hydrogen, helium, the optical depth, quasars, the gas temperature and the clouds that absorb their light. Hydrogen and helium are ionized by the light that they absorb, in patches and bubbles with the sizes of simulated boxes. Report: [FRONT_HEAT.md](../../FRONT_HEAT.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift |
| `age_gyr` | Gyr | Age of the universe in billions of years |
| `gamma_hi` | 1/s | Photoionizations per second per neutral hydrogen atom |
| `gamma_heii` | 1/s | Photoionizations per second per singly ionized helium ion, on average in the bubbles that quasars have made |
| `gamma_heii_average` | 1/s | The same averaged over all space, with none where no quasar's light has reached; z = 2.2 to 4 |
| `gamma_heii_typical` | 1/s | The same for the light that a typical line of sight sees, from z = 2.2 on; blank where it meets none |
| `free_path_912_mpc` | proper Mpc | Mean free path of photons that just ionize hydrogen (912 A) |
| `free_path_228_mpc` | proper Mpc | Mean free path of photons that just ionize He II (228 A), in the bubbles |
| `light_path_mpc` | proper Mpc | How far light from a quasar gets before 1/e of it is left, at 912 A by then, with the last neutral gas in its way; z = 2 to 6 |
| `light_path_published_absorbers_mpc` | proper Mpc | The same with the absorbers of Puchwein et al. 2019, and without neutral gas |
| `clouds` | per unit redshift | Gas clouds on a line of sight that let less than 1/e^2 of the light at 912 A through; z = 2 to 6 |
| `clouds_published_absorbers` | per unit redshift | The same with the absorbers of Puchwein et al. 2019 |
| `half_opaque_clouds` | per unit redshift | Gas clouds that let between 1/e^2 and 1/e^0.5 of it through; z = 2 to 6 |
| `galaxies` | 1e51 photons/s/Mpc^3 | Ionizing photons that leave galaxies |
| `quasars` | 1e51 photons/s/Mpc^3 | Ionizing photons that leave quasars |
| `escape_fraction_galaxies` | fraction | Fitted share of galaxies' ionizing light that escapes |
| `neutral` | fraction | Volume not yet ionized |
| `neutral_before` | fraction | The same in the fit of PHOTON_COUNT.md, where all patches of neutral gas have one size |
| `helium_doubly_ionized` | fraction | Share of helium that has lost both electrons |
| `helium_before` | fraction | The same in the fit of GAS_MIX.md, which gave helium the light that gas clouds take |

## [cloud_sizes.csv](cloud_sizes.csv)

**Gas clouds by size at redshift 2.4**, 91 rows. Clouds on a line of sight per hydrogen column density and per absorption distance: the published distribution and the one of the fit. Report: [FRONT_HEAT.md](../../FRONT_HEAT.md).

| Column | Unit | Meaning |
|---|---|---|
| `log_atoms` | log10 of 1/cm2 | Neutral hydrogen atoms along the line of sight through a cloud |
| `light_blocked` |  | Share of the light at 912 A that one such cloud stops |
| `frequency_published` | cm2 | Puchwein et al. 2019 |
| `frequency` | cm2 | The fit |
| `times_published` |  | The fit over the published distribution |

## [gas_temperature.csv](gas_temperature.csv)

**Gas temperature after reionization**, 281 rows. Temperature of gas at the average density, and the slope gamma of temperature against density (T = T0 times density to the power gamma - 1). Report: [IGM.md](../../IGM.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift |
| `age_gyr` | Gyr | Age of the universe in billions of years |
| `t0_published_uv_K` | K | Temperature with the published Puchwein et al. 2019 background |
| `gamma_published_uv` |  | Slope with that background |
| `t0_sources_uv_K` | K | Temperature with the background computed from measured sources |
| `gamma_sources_uv` |  | Slope with that background |
| `t0_forest_fit_uv_K` | K | Temperature with the background of the sources fitted to both forests |
| `gamma_forest_fit_uv` |  | Slope with that background |
| `light_temperature_K` | K | Temperature of the cosmic microwave background |

## [comparisons.csv](comparisons.csv)

**Comparisons with measurements**, 103 rows. The page's calculations against the measurements on it that they were not fitted to, on one scale. A chi-squared over n points becomes the number of sigma with the same probability, treating the points as independent. Within 2 sigma counts as agreement, 2 to 3 as strained, above 3 as disagreement. The scales in planck_scales.csv are left out because they are computed at Planck's own fitted parameters. Report: [README.md](../../README.md).

| Column | Unit | Meaning |
|---|---|---|
| `topic` |  | Part of the history |
| `quantity` |  | What is compared |
| `model` |  | Which calculation |
| `against` |  | Measurement |
| `pull` | sigma | Difference in measured errors, where there is one number |
| `chi2` |  | Chi-squared, where there are several points |
| `points` |  | Number of points |
| `sigma` | sigma | Size of the disagreement on one scale |
| `verdict` |  | agrees, strained or disagrees |
| `detail` |  | Extra number |
| `report` |  | Report with the full comparison |

## [light_elements.csv](light_elements.csv)

**Light elements: computed and measured**, 4 rows. Primordial abundances at Planck's baryon density. Report: [BBN.md](../../BBN.md).

| Column | Unit | Meaning |
|---|---|---|
| `element` |  | Nucleus |
| `unit` |  | What the numbers count |
| `computed` |  | This project's value |
| `computed_error` |  | One sigma from the inputs varied |
| `measured` |  | Measured value |
| `error_up` |  | One sigma upward |
| `error_down` |  | One sigma downward |
| `upper_limit` |  | True where only an upper limit is measured |
| `source` |  | Paper |

## [planck_scales.csv](planck_scales.csv)

**Scales of the released light: computed and measured**, 5 rows. At Planck 2018's mean parameters (TT,TE,EE+lowE+lensing+BAO). Report: [RECOMBINATION.md](../../RECOMBINATION.md).

| Column | Unit | Meaning |
|---|---|---|
| `quantity` |  | Scale |
| `unit` |  | Unit of the numbers |
| `computed` |  | This project's value |
| `measured` |  | Planck 2018's value |
| `error` |  | One sigma |
| `pull` | sigma | Computed minus measured, in errors |
| `source` |  | Reference |

## [neutral_fraction_measured.csv](neutral_fraction_measured.csv)

**Measured neutral hydrogen**, 8 rows. Sets A and B analyse the same two quasars differently. They are alternatives and are never combined. Report: [REIONIZATION.md](../../REIONIZATION.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift |
| `neutral` | fraction | Neutral share of hydrogen |
| `error_up` | fraction | One sigma upward |
| `error_down` | fraction | One sigma downward; blank for limits |
| `upper_limit` |  | True for an upper limit |
| `set` |  | Set A, B or both |
| `paper` |  | Short name |
| `method` |  | How it was measured |
| `source` |  | Reference |

## [ionizing_photons_measured.csv](ionizing_photons_measured.csv)

**Measured ionizing photons**, 18 rows. Inferred from the Lyman-alpha forest and the mean free path. Report: [IONIZING_SOURCES.md](../../IONIZING_SOURCES.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift |
| `photons` | 1e51 photons/s/Mpc^3 | Ionizing photons per comoving volume |
| `error_up` | same | One sigma upward |
| `error_down` | same | One sigma downward |
| `paper` |  | Short name |
| `source` |  | Reference |

## [uv_background_measured.csv](uv_background_measured.csv)

**Measured photoionization rates**, 38 rows. From the Lyman-alpha forest. The seven rates of Becker & Bolton 2013 are given twice: as published, and worked out again here with newer absorption measurements. Those of Davies et al. 2024 and the last two of the seven are for the gas temperature of the fit, which the published ones are not. Report: [UV_BACKGROUND.md](../../UV_BACKGROUND.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift |
| `gamma_hi` | 1/s | Photoionizations per second per hydrogen atom |
| `error_up` | same | One sigma upward |
| `error_down` | same | One sigma downward |
| `paper` |  | Short name |
| `source` |  | Reference |

## [helium_rate_measured.csv](helium_rate_measured.csv)

**Measured helium photoionization rates**, 46 rows. From the helium Lyman-alpha forest. The errors are statistical. Worseck et al. 2019 put the error from the unknown gas temperature at +0.1 and -0.2 in the logarithm. Each study is given twice: as published, and for the gas temperature of the fit. Report: [HELIUM_FIT.md](../../HELIUM_FIT.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift, middle of the bin |
| `z_low` |  | Start of the bin |
| `z_high` |  | End of the bin |
| `gamma_heii` | 1/s | Photoionizations per second per singly ionized helium ion |
| `error_up` | 1/s | One sigma upward; blank for limits |
| `error_down` | 1/s | One sigma downward; blank for limits |
| `upper_limit` |  | True for an upper limit |
| `paper` |  | Short name |
| `source` |  | Reference |

## [helium_left_measured.csv](helium_left_measured.csv)

**Measured share of helium that quasars have not finished**, 14 rows. Share of helium that still has one electron, from the helium Lyman-alpha forest. The same spectra are read twice: by a published study, whose light comes from many steady sources, and by this project, whose light comes from few bright quasars in bubbles and is as strong as these give it. The study gives a share of space and this project a share of the atoms. Report: [HELIUM_SPECTRA.md](../../HELIUM_SPECTRA.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift |
| `left` | fraction | Helium with one electron left |
| `error_up` | fraction | One sigma upward; blank for limits |
| `error_down` | fraction | One sigma downward; blank for limits |
| `lower_limit` |  | True for a lower limit |
| `paper` |  | Short name |
| `source` |  | Reference |

## [free_path_measured.csv](free_path_measured.csv)

**Measured mean free paths**, 26 rows. Scaled to this project's expansion rate. Report: [UV_BACKGROUND.md](../../UV_BACKGROUND.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift |
| `free_path_912_mpc` | proper Mpc | Mean free path at 912 A |
| `error_up` | same | One sigma upward |
| `error_down` | same | One sigma downward |
| `paper` |  | Short name |
| `source` |  | Reference |

## [light_path_measured.csv](light_path_measured.csv)

**Measured paths of ionizing light**, 32 rows. How far light from quasars gets before 1/e of it is left, from the average of many quasar spectra. In the authors' cosmology: h = 0.7, matter 0.3, or for Gaikwad et al. 2026 h = 0.678, matter 0.308. They and Zhu et al. 2023 measured the same quasars, so only the newer values are in the fit. Report: [EARLY_PATHS.md](../../EARLY_PATHS.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift of the quasars |
| `light_path_mpc` | proper Mpc | Path at 912 A |
| `error_up` | same | One sigma upward |
| `error_down` | same | One sigma downward |
| `fitted` |  | True for the points the fit was tuned to |
| `paper` |  | Short name |
| `source` |  | Reference |

## [late_neutral_measured.csv](late_neutral_measured.csv)

**The last neutral gas**, 10 rows. Share of space that is still neutral near the end of hydrogen reionization, from dark stretches in the spectra of quasars and from the light missing next to them. The studies share many quasars. Report: [ISLAND_SIZES.md](../../ISLAND_SIZES.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift |
| `neutral` | fraction | Share of space that is neutral |
| `error_up` | fraction | One sigma upward; blank for a limit that has none |
| `error_down` | fraction | One sigma downward; blank for upper limits |
| `upper_limit` |  | True for an upper limit |
| `lower_limit` |  | True for a lower limit |
| `fitted` |  | True for the points the fit was tuned to |
| `paper` |  | Short name |
| `source` |  | Reference |

## [neutral_islands.csv](neutral_islands.csv)

**Where the last neutral gas is**, 5249 rows. One plane through a simulated box of 300 Mpc at four times. It is one cell thick, and a cell is 1.5625 Mpc wide. Each row is a run of neutral cells in it. An example with the fitted sources, not a map of the real sky. Report: [ISLAND_SIZES.md](../../ISLAND_SIZES.md).

| Column | Unit | Meaning |
|---|---|---|
| `neutral_percent` | % | Neutral share of space in the box |
| `z` |  | Redshift |
| `row` | cells | Row of the plane |
| `from_cell` | cells | Where the neutral gas starts |
| `to_cell` | cells | Where it ends |

## [quasar_bubbles.csv](quasar_bubbles.csv)

**Where helium still waits for a quasar**, 1635 rows. One plane through a simulated box of 400 Mpc at four times. It is one cell thick, and a cell is 4.17 Mpc wide. Each row is a run of cells in it that no quasar's light between 54.4 and 150 eV has reached. An example with the quasars of the fit before, not a map of the real sky. Report: [HELIUM_SPECTRA.md](../../HELIUM_SPECTRA.md).

| Column | Unit | Meaning |
|---|---|---|
| `waiting_percent` | % | Share of space in the box that this light has not reached |
| `z` |  | Redshift |
| `row` | cells | Row of the plane |
| `from_cell` | cells | Where the run starts |
| `to_cell` | cells | Where it ends |

## [gas_clouds_measured.csv](gas_clouds_measured.csv)

**Counted gas clouds**, 14 rows. Lyman-limit systems: clouds that let less than 1/e^2 of the light at 912 A through, counted in the spectra of quasars. The six points of 2010 share a further error of about 15%. Report: [GAS_CLOUDS.md](../../GAS_CLOUDS.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift of the clouds |
| `clouds` | per unit redshift | Number on a line of sight |
| `error_up` | same | One sigma upward |
| `error_down` | same | One sigma downward |
| `fitted` |  | True for the points the fit was tuned to |
| `paper` |  | Short name |
| `source` |  | Reference |

## [cloud_sizes_measured.csv](cloud_sizes_measured.csv)

**Clouds counted by size**, 16 rows. Lines counted one by one in the spectra of quasars at redshift 2.3 to 2.4, by their number of hydrogen atoms. The fit was tuned to these points. Report: [SMALL_CLOUDS.md](../../SMALL_CLOUDS.md).

| Column | Unit | Meaning |
|---|---|---|
| `log_atoms` | log10 of 1/cm2 | Middle of the bin |
| `log_atoms_low` | log10 of 1/cm2 | Start of the bin |
| `log_atoms_high` | log10 of 1/cm2 | End of the bin |
| `light_blocked` |  | Share of the light at 912 A that one such cloud stops |
| `z` |  | Mean redshift |
| `frequency` | cm2 | Clouds per column density and absorption distance |
| `times_published` |  | Number of clouds over that of the published distribution |
| `error_up` |  | One sigma upward, for times_published |
| `error_down` |  | One sigma downward, for times_published |
| `paper` |  | Short name |
| `source` |  | Reference |

## [forest_absorption.csv](forest_absorption.csv)

**Light absorbed in the forest**, 22 rows. Mean share of a quasar's light that hydrogen absorbs at its Lyman-alpha color. The number of clouds was not tuned to it. The computed values put clouds with a line width of 24 km/s at random places. Report: [SMALL_CLOUDS.md](../../SMALL_CLOUDS.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift of the hydrogen |
| `absorbed` | fraction | Measured share |
| `error_up` | fraction | One sigma upward |
| `error_down` | fraction | One sigma downward |
| `published_absorbers` | fraction | Computed with the absorbers of Puchwein et al. 2019 |
| `two_groups` | fraction | Computed with the clouds of the earlier fit in GAS_CLOUDS.md |
| `fitted` | fraction | Computed with the clouds of the fit |
| `paper` |  | Short name |
| `source` |  | Reference |

## [middle_clouds.csv](middle_clouds.csv)

**Half-opaque clouds through time, three laws**, 36 rows. Clouds with an optical depth between 0.5 and 2 at 912 A, which stop 39 to 86% of that light. Each law was fitted to the paths of light, the counts of thick clouds and the clouds counted by size at redshift 2 to 3.4. Report: [EARLY_CLOUDS.md](../../EARLY_CLOUDS.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift of the clouds |
| `growing` | per unit redshift | Growing in number like the published distribution |
| `steady` | per unit redshift | A steady number for each step of 1 in redshift |
| `free` | per unit redshift | A free power of 1 + z |

## [middle_clouds_measured.csv](middle_clouds_measured.csv)

**Half-opaque clouds through time**, 6 rows. Clouds with an optical depth between 0.5 and 2 at 912 A, which stop 39 to 86% of that light. One count, and five estimates from the paths of light and the other clouds. Report: [EARLY_CLOUDS.md](../../EARLY_CLOUDS.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift of the clouds |
| `clouds` | per unit redshift | Number on a line of sight |
| `error_up` | same | One sigma upward |
| `error_down` | same | One sigma downward |
| `estimate` |  | True for the estimates, false for the count |
| `paper` |  | Short name |
| `source` |  | Reference |

## [gas_temperature_measured.csv](gas_temperature_measured.csv)

**Measured gas temperatures**, 40 rows. From the Lyman-alpha forest, at average density. Report: [IGM.md](../../IGM.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift |
| `t0_K` | K | Temperature |
| `t0_error_up_K` | K | One sigma upward |
| `t0_error_down_K` | K | One sigma downward |
| `gamma` |  | Slope of temperature against density |
| `gamma_error_up` |  | One sigma upward |
| `gamma_error_down` |  | One sigma downward |
| `paper` |  | Short name |
| `method` |  | How it was measured |
| `source` |  | Reference |

## [front_heat.csv](front_heat.csv)

**How hot light leaves the gas**, 13 rows. Temperature of gas just after hydrogen has lost its electrons, for the light of the fit at each time. The light at the edges of ionized gas comes from simulated boxes. Two thirds of the gas lie between low and high. Report: [FRONT_HEAT.md](../../FRONT_HEAT.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift |
| `neutral` | fraction | Share of space that is still neutral |
| `light_mean_km_s` | km/s | Mean light in the ionized gas, as the speed with which it could move an edge |
| `light_edge_km_s` | km/s | The same light at the edges |
| `light_slope` |  | Slope of the light there between 13.6 and 54.4 eV: photons per unit of frequency fall as nu to minus this |
| `t_K` | K | Calculated temperature, the mean of its logarithm |
| `t_low_K` | K | 16% of the gas is cooler |
| `t_high_K` | K | 16% of the gas is hotter |
| `t_assumed_K` | K | Assumed in earlier fits |
| `t_preferred_K` | K | What the measurements would like, if the fit may multiply the calculated one |

## [gas_by_patch.csv](gas_by_patch.csv)

**Gas temperature, patch by patch**, 41 rows. Gas at average density in the fit. Every patch of space is heated when the fit ionizes it and cools from then on. In between only photons above 150 eV reach its helium, until a quasar's own bubble does. Report: [FRONT_HEAT.md](../../FRONT_HEAT.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift |
| `t0_K` | K | Temperature, the mean of its logarithm over space |
| `t0_low_K` | K | 16% of the gas is cooler |
| `t0_high_K` | K | 16% of the gas is hotter |
| `gamma` |  | Slope of temperature against density |

## [gas_map.csv](gas_map.csv)

**Where the gas is still warm**, 5521 rows. The middle plane of a simulated box of 300 Mpc. A cell is 3.125 Mpc wide. Each row is a run of cells whose gas, taken at average density, lies in the same range of temperature at two times. The ranges start at 0 and at 8000, 10000, 12000, 14000 and 16000 K. An example with the sources of an earlier fit, not a map of the real sky. Report: [GAS_MIX.md](../../GAS_MIX.md).

| Column | Unit | Meaning |
|---|---|---|
| `row` | cells | Row of the plane |
| `from_cell` | cells | Where the run starts |
| `to_cell` | cells | Where it ends |
| `above_z5_K` | K | Start of the range at redshift 5 |
| `above_z4p2_K` | K | Start of the range at redshift 4.2 |

## [helium_light_measured.csv](helium_light_measured.csv)

**Measured light that gets through the helium**, 185 rows. Share of a quasar's light that passes helium with one electron at 304 A, on average over steps of 0.04 in redshift, one by one from the spectra that Hubble took of 24 quasars. Report: [HELIUM_SPECTRA.md](../../HELIUM_SPECTRA.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift of the helium |
| `through` | fraction | Share of the light that gets through |
| `error_up` | fraction | One sigma upward; blank for limits |
| `error_down` | fraction | One sigma downward; blank for limits |
| `upper_limit` |  | True where the spectrum shows no light. The share is then one sigma of its noise |
| `quasar` |  | Name of the quasar |
| `paper` |  | Short name |
| `source` |  | Reference |

## [helium_light.csv](helium_light.csv)

**Light that gets through the helium in simulated boxes**, 24 rows. The same share for lines through boxes with the quasars of the fit before, whose numbers are nearly the same, before any noise. Two thirds of the lines lie between low and high. Report: [HELIUM_SPECTRA.md](../../HELIUM_SPECTRA.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift of the helium |
| `lowest` | fraction | 2.5% of the lines have less |
| `low` | fraction | 16% of the lines have less |
| `middle` | fraction | Half of the lines have less |
| `high` | fraction | 16% of the lines have more |
| `highest` | fraction | 2.5% of the lines have more |

## [helium_reading.csv](helium_reading.csv)

**What the published way to read the helium makes of spectra whose answer is known**, 7 rows. Mock spectra from the same simulated boxes, with the noise and the number of the measured ones, read by a stand-in for the model of Gaikwad et al. 2025. Its light comes from many steady sources. It reads them twice: with light that gets less far in dense gas (read), and with light that gets farther there, as the paper prints it (printed). Two thirds of the readings lie between low and high. Report: [HELIUM_SPECTRA.md](../../HELIUM_SPECTRA.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` |  | Redshift, middle of the bin |
| `left` | fraction | Helium with one electron left in the boxes |
| `read_low` | fraction | 16% of the readings are lower |
| `read_middle` | fraction | Half of the readings are lower |
| `read_high` | fraction | 16% of the readings are higher |
| `read_measured` | fraction | What it reads from the measured spectra |
| `printed_low` | fraction | 16% of the readings are lower |
| `printed_middle` | fraction | Half of the readings are lower |
| `printed_high` | fraction | 16% of the readings are higher |
| `printed_measured` | fraction | What it reads from the measured spectra |
| `published` | fraction | What Gaikwad et al. 2025 give, or their lower limit |
