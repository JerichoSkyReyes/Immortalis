# Data files of the halo up close

Written by `python -m validation.milky_way_view` from `UniverseSim`. Do not edit by hand. Each CSV has one header row and plain numbers with six significant digits. A blank cell means the quantity does not exist there, or that a run has too few particles for it. [data.json](data.json) holds the same tables with these descriptions, and [MilkyWay.html](../MilkyWay.html) draws them. [MILKY_WAY.md](../../MILKY_WAY.md) explains the results.

## [growth.csv](growth.csv)

**The halo through time**, 60 rows. Its main ancestor in the run with the most detail. Report: [MILKY_WAY.md](../../MILKY_WAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` | 1 | Redshift |
| `age_gyr` | billion years | Time since the Big Bang |
| `ago_gyr` | billion years | Time before today |
| `mass_suns` | suns | Mass within 200 times the critical density of that time |
| `radius_kpc` | kpc | Radius of that sphere |
| `share` | 1 | Mass over the one today |
| `fakhouri` | 1 | Middle one of such halos, Fakhouri et al. 2010 (arXiv:1001.2304) |
| `correa` | 1 | Middle one of such halos, Correa et al. 2015 (arXiv:1409.5228), for the matter of this project |

## [rotation.csv](rotation.csv)

**Rotation speed by distance from the middle**, 756 rows. Speed of a circular orbit if all matter moves as dark matter does. Report: [MILKY_WAY.md](../../MILKY_WAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `run` |  | Run, where box is the run to today from which the halo was picked |
| `radius_kpc` | kpc | Distance from the middle |
| `mass_suns` | suns | Mass within it |
| `speed_km_s` | km/s | Speed of a circular orbit |
| `certain` |  | Whether enough particles are within it for the speed to be right to about 10% |

## [profile.csv](profile.csv)

**The halo in shells**, 65 rows. From the run with the most detail. Report: [MILKY_WAY.md](../../MILKY_WAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `from_kpc` | kpc | Inner radius of the shell |
| `to_kpc` | kpc | Outer radius |
| `density` | suns/kpc^3 | Density of the matter in it |
| `particles` | 1 | Particles of this halo in it |
| `along_km_s` | km/s | Spread of their speeds along the radius |
| `across_km_s` | km/s | Spread across it, in one direction |

## [sun.csv](sun.csv)

**Rotation with the Milky Way's stars and gas in the middle**, 38 rows. The measured curve is the one of Eilers et al. 2019 (arXiv:1810.09466, Table 3). As a whole it is uncertain by 2 to 5%. The masses of the stars and the gas are those of Cautun et al. 2020 (arXiv:1911.04557), who fitted them to this curve among others. Report: [MILKY_WAY.md](../../MILKY_WAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `radius_kpc` | kpc | Distance from the middle |
| `measured` | km/s | Rotation of the Milky Way |
| `error` | km/s | One sigma of each point alone |
| `model` | km/s | This halo with stars and gas, whose weight draws the dark matter in |
| `model_left` | km/s | The same if the dark matter stayed where it was |
| `dark` | km/s | Part of the dark matter, drawn in |
| `stars` | km/s | Part of the stars |
| `gas` | km/s | Part of the gas |

## [clumps_by_speed.csv](clumps_by_speed.csv)

**Small clumps by their speed of rotation**, 8 rows. Clumps inside the halo today. Empty for runs whose halo has fewer particles than it takes to find them all (table 1 of that paper). Report: [MILKY_WAY.md](../../MILKY_WAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `above` | 1 | Highest speed of rotation over that of the halo at its edge, at least |
| `counted_1` | 1 | Clumps in the run with particles of 150 million suns |
| `counted_2` | 1 | Clumps in the run with particles of 19 million suns |
| `counted_3` | 1 | Clumps in the run with particles of 2.3 million suns |
| `published` | 1 | Mean of published halos, Wang et al. 2012, arXiv:1203.4097 |
| `low` | 1 | One of six halos has this many or fewer |
| `high` | 1 | One of six has more |

## [clumps_by_mass.csv](clumps_by_mass.csv)

**Small clumps by their mass**, 11 rows. Clumps inside the halo today. Empty for runs where such a clump has fewer than 50 particles. Report: [MILKY_WAY.md](../../MILKY_WAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `above` | 1 | Mass over that of the halo, at least |
| `counted_1` | 1 | Clumps in the run with particles of 150 million suns |
| `counted_2` | 1 | Clumps in the run with particles of 19 million suns |
| `counted_3` | 1 | Clumps in the run with particles of 2.3 million suns |
| `published` | 1 | Mean of published halos, Boylan-Kolchin et al. 2010, arXiv:0911.4484 |
| `low` | 1 | One of six halos has this many or fewer |
| `high` | 1 | One of six has more |

## [published_halos.csv](published_halos.csv)

**Dense halos have fewer clumps**, 69 rows. 68 halos of 1.5 to 3 trillion suns in one published run (Ishiyama et al. 2009, arXiv:0812.0683, read off their Figure 4b), and this one measured and counted as those were. Report: [MILKY_WAY.md](../../MILKY_WAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `halo` |  | published, or this one |
| `concentration` | 1 | How dense the middle is: the virial radius over the core of the profile of Moore et al. 1999 |
| `clumps` | 1 | Clumps within the virial radius that turn faster than a tenth of the halo's own highest speed |

## [four_halos.csv](four_halos.csv)

**Small clumps in four halos**, 4 rows. The halos of the box that were tried, run with particles of 19 million suns, the one of this page first. Clumps of 20 particles or more are next to halos of Aquarius with as many particles (Springel et al. 2008, arXiv:0809.0898), and heavy ones next to Boylan-Kolchin et al. 2010 (arXiv:0911.4484). Report: [MILKY_WAY.md](../../MILKY_WAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `halo` | 1 | Number in the box |
| `mass_suns` | suns | Mass within 200 times the critical density |
| `concentration` | 1 | That radius over the one of the bend in the profile |
| `half_gyr` | billion years ago | When it first had half its mass |
| `particles` | 1 | Particles in it |
| `clumps` | 1 | Clumps of 20 particles or more within that radius |
| `clumps_published` | 1 | The same in published halos, on average |
| `clumps_r50` | 1 | The same out to where the mean density is 50 times the critical one |
| `clumps_r50_published` | 1 | The same in published halos, on average |
| `heavy` | 1 | Clumps of more than a thousandth of the halo's mass |
| `heavy_published` | 1 | The same in published halos, on average |

## [small_clumps.csv](small_clumps.csv)

**The small clumps one by one**, 121 rows. Those within 300 kpc of the middle that once weighed more than 100 million suns, in the run with the most detail. Report: [MILKY_WAY.md](../../MILKY_WAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `mass_suns` | suns | Mass today |
| `largest_suns` | suns | Largest mass it ever had |
| `top_km_s` | km/s | Highest speed of rotation today |
| `half_kpc` | kpc | Radius that holds half of its mass today |
| `sound` |  | Whether it has enough particles to be trusted by itself, after van den Bosch & Ogiya 2018 (arXiv:1801.05427) |
| `far_kpc` | kpc | Distance from the middle of the halo |
| `x_kpc` | kpc | Place beside the middle |
| `y_kpc` | kpc | Place beside the middle |
| `z_kpc` | kpc | Place beside the middle |
| `entered_gyr` | billion years ago | When it first came into the halo |
| `largest_gyr` | billion years ago | When it was heaviest |

## [runs.csv](runs.csv)

**All runs of this halo**, 15 rows. The runs with something changed have the light particles of the first main run and a coarser lattice around them, and so has the run with RAMSES. Each of these belongs beside the run called plain. The run with GIZMO and one with shorter steps have the light particles of the second main run. These two belong beside the run called beside GIZMO. Report: [MILKY_WAY.md](../../MILKY_WAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `run` |  | Run |
| `kind` |  | main, reference, changed, or the public code that made it |
| `particle_suns` | suns | Mass of the lightest particles |
| `particles` | 1 | All particles |
| `inside` | 1 | Particles in the halo today |
| `softening_kpc` | kpc | Below this distance gravity is weakened |
| `mass_suns` | suns | Mass within 200 times the critical density |
| `radius_kpc` | kpc | Radius of that sphere |
| `top_km_s` | km/s | Highest speed of rotation |
| `top_kpc` | kpc | Where it is |
| `concentration` | 1 | That radius over the one of the bend in the profile |
| `clumps` | 1 | Small clumps of at least 20 particles in it |
| `half_gyr` | billion years ago | When it first had half its mass |
| `hours` | h | Time the run took |
| `threads` | 1 | With so many threads |

## [ramses.csv](ramses.csv)

**Growth beside RAMSES**, 8 rows. The same start carried on by the public code RAMSES (Teyssier 2002) over the run called plain. Report: [MILKY_WAY.md](../../MILKY_WAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `z` | 1 | Redshift |
| `mass` | 1 | Mass over the one in the run of this project |
| `radius` | 1 | Radius over the one in that run |

## [comparisons.csv](comparisons.csv)

**Next to published halos and the Milky Way**, 14 rows. Every comparison on the page. Report: [MILKY_WAY.md](../../MILKY_WAY.md).

| Column | Unit | Meaning |
|---|---|---|
| `quantity` |  | Quantity |
| `unit` |  | Its unit |
| `with` |  | What it is compared with |
| `here` | 1 | In this halo |
| `there` | 1 | There |
| `low` | 1 | One sigma lower |
| `high` | 1 | One sigma higher |
| `sigma` | sigma | Distance in sigmas of a Gaussian |
| `verdict` |  | agrees below two sigma, strained below three, disagrees above |
| `note` |  | What to keep in mind |
| `source` |  | Paper |
