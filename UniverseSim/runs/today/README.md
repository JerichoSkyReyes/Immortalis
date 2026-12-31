# Data files of the run to today

Written by `python -m validation.today_view` from `UniverseSim`. Do not edit by hand. Each CSV has one header row and plain numbers with six significant digits. A blank cell means the quantity does not exist there. [data.json](data.json) holds the same tables with these descriptions, and [Today.html](../Today.html) draws them. [TODAY.md](../../TODAY.md) explains the results.

## [epochs.csv](epochs.csv)

**The simulated box through time**, 32 rows. The epochs of the maps in the page. Report: [TODAY.md](../../TODAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` | 1 | Redshift |
| `age_gyr` | billion years | Time since the Big Bang |
| `ago_gyr` | billion years | Time before today |
| `scale` | 1 | Size of space over that of today |
| `box_mpc` | Mpc | Width of the box at that time |
| `halos` | 1 | Halos of at least 20 particles |
| `in_halos_percent` | % | Share of the matter in them |
| `heaviest_suns` | suns | Mass of the heaviest |
| `speed_km_s` | km/s | Typical speed of the matter against the expansion |

## [growth.csv](growth.csv)

**How fast structure grows**, 27 rows. The rate of growth times the size of the fluctuations in spheres of 8 Mpc/h, which surveys of galaxies measure as f sigma_8. Report: [TODAY.md](../../TODAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` | 1 | Redshift |
| `age_gyr` | billion years | Time since the Big Bang |
| `theory` | 1 | From linear theory |
| `boxes` | 1 | Mean of 6 boxes with 128^3 particles, each with its own random numbers, from the flow of their matter |
| `boxes_error` | 1 | What the scatter of these boxes leaves in the mean |
| `box` | 1 | In the box of the maps |
| `rate` | 1 | Rate of growth f in the box of the maps |

## [growth_measured.csv](growth_measured.csv)

**How fast structure grows, as measured**, 13 rows. One row per redshift of a survey of galaxies. The errors are one sigma. Report: [TODAY.md](../../TODAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` | 1 | Redshift |
| `age_gyr` | billion years | Time since the Big Bang |
| `survey` |  | Survey |
| `value` | 1 | f sigma_8 |
| `error_down` | 1 | Error downwards |
| `error_up` | 1 | Error upwards |
| `theory` | 1 | From linear theory |
| `boxes` | 1 | Mean of 6 boxes |
| `boxes_error` | 1 | Its error |
| `pull_theory` | sigma | Measurement minus theory over the error |
| `pull_boxes` | sigma | The same for the mean of the boxes, over both errors |
| `source` |  | Paper |

## [clusters.csv](clusters.csv)

**Clusters of galaxies today**, 22 rows. How many weigh more than a mass, in a volume as large as the box. Masses are those within 200 times the critical density. Report: [TODAY.md](../../TODAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `heavier_than_suns` | suns | Lightest mass that counts |
| `kind` |  | Calculation or telescope |
| `who` |  | Which one |
| `number` | 1 | Clusters per volume of the box |
| `low` | 1 | One sigma lower |
| `high` | 1 | One sigma higher |
| `source` |  | Paper |

## [halo_counts.csv](halo_counts.csv)

**Halos in the box by mass**, 126 rows. Groups of friends of particles, with the correction of Warren et al. 2006 for groups of few particles, beside the formula of Watson et al. 2013 (arXiv:1212.0095). Report: [TODAY.md](../../TODAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` | 1 | Redshift |
| `age_gyr` | billion years | Time since the Big Bang |
| `mass_from` | log10 suns | Lower end of the range of masses |
| `mass_to` | log10 suns | Upper end |
| `counted` | 1 | Halos in the box |
| `formula` | 1 | From the formula, for average waves |
| `formula_waves` | 1 | From the formula, for the waves of this box |

## [groups_measured.csv](groups_measured.csv)

**Groups of galaxies by mass, as counted by telescopes**, 36 rows. Number per cubic megaparsec and factor of ten in mass, at redshifts near 0.1. The masses come from the motions of the galaxies and are the least certain ones. Report: [TODAY.md](../../TODAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `survey` |  | Survey |
| `mass` | log10 suns | Middle of the range of masses |
| `measured` | log10 | Number, as measured |
| `error` | log10 | One sigma |
| `theory` | log10 | From the formula |
| `box` | log10 | In the box |
| `halos` | 1 | Halos of the box in the range |
| `pull_theory` | sigma | Measurement minus formula over the error |
| `pull_box` | sigma | Measurement minus box over both errors |
| `source` |  | Paper |

## [halo_growth.csv](halo_growth.csv)

**How halos of today grew**, 128 rows. Mass of the main ancestors over the mass today, for halos of four kinds, beside two published formulas. Report: [TODAY.md](../../TODAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `kind` |  | Kind of halo today |
| `halos` | 1 | How many of them the box has |
| `mass` | suns | Their mean mass today |
| `z` | 1 | Redshift |
| `age_gyr` | billion years | Time since the Big Bang |
| `middle` | 1 | Middle one, 0 while more than half of them have no ancestor of 20 particles |
| `low` | 1 | A quarter is below |
| `high` | 1 | A quarter is above |
| `fakhouri` | 1 | From Fakhouri et al. 2010 (arXiv:1001.2304), made for matter with a little more structure |
| `correa` | 1 | From Correa et al. 2015 (arXiv:1409.5228), for the matter of this project |

## [wave_growth.csv](wave_growth.csv)

**Growth of waves by length**, 140 rows. Power of the matter over that of the start grown by linear theory and by HMCode2020 (arXiv:2009.01858). Report: [TODAY.md](../../TODAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` | 1 | Redshift |
| `age_gyr` | billion years | Time since the Big Bang |
| `wavelength_mpc` | Mpc | Length of the waves |
| `box` | 1 | In the box of the maps |
| `boxes` | 1 | Mean of 6 boxes with 128^3 particles, as far as they hold the waves |
| `boxes_error` | 1 | What the scatter of these boxes leaves in the mean |

## [ramses.csv](ramses.csv)

**Difference to RAMSES**, 145 rows. The same start carried on by this project and by the public code RAMSES (Teyssier 2002): size of the difference of the waves over the size of the waves. Report: [TODAY.md](../../TODAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `run` |  | What the box holds |
| `particles` | 1 | Particles or cells along a side |
| `quantity` |  | Quantity compared |
| `z` | 1 | Redshift |
| `age_gyr` | billion years | Time since the Big Bang |
| `wavelength_from` | Mpc | Shortest waves compared |
| `wavelength_to` | Mpc | Longest waves compared |
| `difference_percent` | % | Difference |

## [halos_today.csv](halos_today.csv)

**Heavy halos of the box today**, 852 rows. Every halo of at least ten trillion suns, the heaviest first. Report: [TODAY.md](../../TODAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `mass_suns` | suns | Mass of the group of friends |
| `mass_200_suns` | suns | Mass within 200 times the critical density |
| `radius_mpc` | Mpc | Radius of that sphere |
| `x_mpc` | Mpc | Place in the box |
| `y_mpc` | Mpc | Place in the box |
| `z_mpc` | Mpc | Place in the box |
| `speed_km_s` | km/s | Speed against the expansion |

## [comparisons.csv](comparisons.csv)

**Comparisons with telescopes**, 14 rows. Every measurement on the page. Report: [TODAY.md](../../TODAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `quantity` |  | Quantity |
| `model` |  | Calculation |
| `against` |  | Survey |
| `chi2` | 1 | Sum of the squared pulls |
| `points` | 1 | Measured points |
| `probability` | 1 | Chance of a larger chi-squared |
| `sigma` | sigma | The same as sigmas of a Gaussian |
| `verdict` |  | agrees below two sigma, strained below three, disagrees above |
| `source` |  | Paper |
| `report` |  | Report |
