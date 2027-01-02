# The universe up to today

[See it move](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/Today.html) · [Offline page](runs/Today.html) · [Plain-language guide](../GUIDE.md#what-the-run-to-today-means) · [Data](runs/today/README.md) · [Record](runs/today_check.json)

The simulated universe stopped at redshift z = 2, 3.28 billion years after the Big Bang. The model of the Moon in WorldSim describes today, 13.79 billion years after it. The 10.51 billion years in between were missing. Since 31 December 2026 [validation/today_check.py](validation/today_check.py) carries the box through them and compares it with another code, with theory and with telescopes. The results are recorded in [runs/today_check.json](runs/today_check.json).

**In short.** The box now reaches today. 41% of its matter then sits in 28,099 halos, against 13% at z = 2. The heaviest weighs 1.9 × 10¹⁵ suns. The longest waves agree within 0.14% with RAMSES, an independent code, and the same halos form in the same places, 5% lighter. The mean of six smaller boxes follows published formulas for waves longer than 6 Mpc and, within about 10%, for the number of halos from 10¹³ to 3 × 10¹⁴ suns. Structure grows as fast as three galaxy surveys measure. The number of clusters agrees with the newest of four counts by telescopes. The four differ from each other by up to a factor of four. Not right yet: light halos are too few, and the centers of halos are far too thin. There is no gas in the run, so there are no galaxies in it. There is no Milky Way either: the radius of its whole halo is less than one cell. One halo of its mass has since been [run again in fine detail](MILKY_WAY.md).

## What was run

| | |
|---|---|
| Box | 160 comoving Mpc, 522 million light-years wide today. It wraps around: what leaves on one side comes in on the other |
| Matter | 256³ = 16.8 million particles of 9.6 billion suns. Dark matter and ordinary matter fall together, as one kind of particle |
| Gravity | On a mesh of 512³ nodes, 0.31 Mpc or 1.02 million light-years apart |
| Time | From z = 19, 192 million years after the Big Bang, to today, in 165 steps of 2% in the size of space |
| Start | The long waves of the box that [RESULTS.md](RESULTS.md) describes (random numbers 42), and the shorter waves that were left out there, down to the spacing of the particles |
| Left out | Gas pressure, cooling, stars, black holes, light |

The volumes that stop at z = 2 hold only waves longer than 20 comoving Mpc, so that the comparison of their gas with RAMSES stays resolved. Without shorter waves there are no halos the size of a galaxy's. The run to today has them. It therefore starts anew at z = 19 and does not continue the old files, but it is the same place: the same random numbers and the same long waves.

**Halos** are found by joining particles that lie closer together than a fifth of their average distance. A galaxy sits in such a halo. Halos count from 20 particles or 192 billion suns on, and from 100 on they get a center and a sphere.

| Redshift | Billion years after the Big Bang | Halos | Share of the matter in them | Heaviest halo (suns) |
|---|---|---|---|---|
| 19 | 0.19 | 0 | 0.0% | – |
| 9 | 0.54 | 9 | 0.0% | 3.5 × 10¹¹ |
| 6 | 0.93 | 1,269 | 0.3% | 2.5 × 10¹² |
| 3 | 2.14 | 16,671 | 6.5% | 4.9 × 10¹³ |
| 2 | 3.28 | 24,280 | 13.3% | 1.3 × 10¹⁴ |
| 1 | 5.85 | 29,051 | 24.7% | 4.0 × 10¹⁴ |
| 0.5 | 8.59 | 29,143 | 32.4% | 1.2 × 10¹⁵ |
| 0, today | 13.8 | 28,099 | 41.3% | 1.9 × 10¹⁵ |

**Smaller boxes** with 128³ particles show how much rests on the choices: steps half as long, a mesh twice as fine, a start at z = 49, and five other sets of random numbers. RAMSES moved 64³ particles, and carried two boxes with gas on to today.

## A flaw found on the way

The first try made the longest waves 3% too high today, compared with RAMSES. The cause was the way the force is taken from the mesh. With one node per particle, as in the volumes to z = 2, nothing is wrong. With two nodes per particle and side, the lattice on which the particles start is itself the shortest wave of the mesh. The exact derivative jumps to zero there, and every long wave gets 3% too much force until the lattice has dissolved. The run now takes the difference of four neighboring nodes, which goes to zero smoothly, and its particles start halfway between nodes. The longest waves then agree with RAMSES within 0.2%. The stored volumes to z = 2 are not affected, and a test keeps the flaw from coming back.

## Does an independent code get the same?

[RAMSES](https://github.com/ramses-organisation/ramses) is a public code of astronomers, written by others. Its mesh gets finer where matter gathers, here from 1.25 down to 0.04 Mpc. It got the same 64³ particles at the same places with the same speeds as this project's code on a mesh of 1.25 Mpc. The table gives the size of the difference of the two over the size of the waves themselves.

| Difference to RAMSES | z = 2 | 1 | 0.5 | 0.1 | today |
|---|---|---|---|---|---|
| Waves of 80–160 Mpc | 0.09% | 0.08% | 0.10% | 0.13% | 0.14% |
| 40–80 Mpc | 0.28% | 0.31% | 0.39% | 0.55% | 0.62% |
| 20–40 Mpc | 0.9% | 0.9% | 1.1% | 1.6% | 1.8% |
| 10–20 Mpc | 2.8% | 3.4% | 4.2% | 5.6% | 6.3% |
| 5–10 Mpc | 7.6% | 11% | 15% | 20% | 22% |

Long waves agree. Short ones do not, because this code's mesh cannot follow matter into the halos. The halos themselves are the same objects:

| Halos of the same particles | z = 2 | 1 | 0.5 | 0.1 | today |
|---|---|---|---|---|---|
| Number with at least 20 particles: here, in RAMSES, by formula | 120, 152, 173 | 347, 415, 524 | 485, 589, 699 | 579, 690, 785 | 589, 699, 797 |
| At least 50 | 28, 33, 26 | 104, 130, 140 | 162, 208, 226 | 233, 294, 282 | 242, 314, 292 |
| At least 100 | 11, 10, 5 | 47, 51, 45 | 74, 78, 90 | 104, 111, 126 | 107, 120, 133 |
| At least 200 | 3, 3, 1 | 21, 22, 12 | 35, 33, 32 | 44, 45, 53 | 55, 52, 57 |
| Of RAMSES' halos with 100 or more, found here within 1 Mpc | 10 of 10 | 50 of 51 | 72 of 78 | 105 of 111 | 109 of 120 |
| Distance between the two, middle one (Mpc) | 0.15 | 0.15 | 0.15 | 0.16 | 0.20 |
| Mass here over mass in RAMSES, middle one and middle two thirds | 1.00 (0.86–1.06) | 0.97 (0.89–1.03) | 0.99 (0.88–1.10) | 0.95 (0.85–1.04) | 0.95 (0.81–1.04) |
| The same for the mass within 200 times the critical density | 1.02 (0.79–1.08) | 0.67 (0.48–0.78) | 0.57 (0.40–0.76) | 0.42 (0.24–0.62) | 0.36 (0.08–0.58) |

- **Halos of 100 particles or more are nearly all there.** Nine out of ten of RAMSES' are here, in the same places and with about 5% less mass. For that reason a tenth fewer reach 100 particles here.
- **Light halos are too few.** Today 589 have at least 20 particles, where RAMSES finds 699 and the formula of [Watson et al. 2013](https://doi.org/10.1093/mnras/stt791) expects 797 for these waves. RAMSES stays within 12% of the formula in all four rows of today, and this code falls short by up to 26%. The coarse mesh cannot hold light halos together.
- **The centers of halos are far too thin.** Today the inner sphere holds a third of its mass in RAMSES. So no inner mass from the box is used anywhere. Where telescopes measure one, it is worked out from the mass of the whole halo with a published profile ([Dutton & Macciò 2014](https://doi.org/10.1093/mnras/stu742)).

The main run has 64 times as many particles and a mesh four times as fine, so the same limits hold there for halos of 1/64 of the mass.

### With gas

The volumes of [RESULTS.md](RESULTS.md) hold gas as well, on a fixed mesh in both codes and with waves of 20 Mpc and more alone. They were carried on to today too, with 64³ and with 128³ cells.

| Difference to RAMSES at z = 2, 1, 0.5 and today | 64³ | 128³ |
|---|---|---|
| Dark matter, waves of 80–160 Mpc | 0.12, 0.20, 0.24, 0.27% | 0.03, 0.06, 0.08, 0.11% |
| 40–80 Mpc | 0.37, 0.47, 0.54, 0.60% | 0.10, 0.14, 0.19, 0.25% |
| 20–40 Mpc | 1.4, 1.6, 1.6, 1.5% | 0.40, 0.47, 0.50, 0.61% |
| Gas, 80–160 Mpc | 0.94, 1.2, 1.5, 1.6% | 0.30, 0.49, 0.60, 0.68% |
| 40–80 Mpc | 1.8, 2.6, 3.2, 4.0% | 0.59, 1.0, 1.3, 1.7% |
| 20–40 Mpc | 5.5, 7.7, 9.0, 10% | 1.8, 2.8, 3.5, 4.4% |
| Pressure of the gas, 80–160 Mpc | 2.3, 6.0, 5.7, 3.6% | 1.6, 2.5, 2.4, 3.2% |
| 40–80 Mpc | 3.0, 8.1, 7.1, 4.9% | 1.6, 2.8, 3.0, 3.3% |
| 20–40 Mpc | 7.2, 15, 13, 11% | 3.0, 4.5, 3.9, 3.7% |

The dark matter of the two codes stays together. So does the gas, and with cells half as wide the difference falls by a factor of two to four. But this gas is not realistic. It is only squeezed and shocked, without starlight, cooling or stars. RAMSES also gets cells with a pressure of zero or less from z = 1 on, 8% of all cells today with 64³ and 3% with 128³. This project's code has none. The run to today therefore has no gas.

## Against theory

**The longest waves.** As long as a wave is small, theory says exactly how fast it grows. At z = 5.19 the waves of 53–160 Mpc are 2.5% higher than that in the large box, and 0.1% on average in the six smaller ones. Later the waves pull on each other and leave that line, up or down as chance has it: 15% higher today in the large box, −5% to +15% in the others, 2% on average.

**All waves.** HMCode2020 ([Mead et al. 2021](https://doi.org/10.1093/mnras/stab082)) is a published formula for matter that has gathered into halos. It was fitted to larger simulations. One box holds too few long waves to test it. The table therefore gives the mean of the six smaller boxes, each compared with the formula for its own starting waves, and what their scatter leaves in it.

| Power over that of HMCode2020 | 72 Mpc | 39 | 22 | 10 | 7.0 | 4.8 | 2.7 |
|---|---|---|---|---|---|---|---|
| z = 5.19 | 1.01 ± 0.03 | 1.01 ± 0.02 | 1.02 ± 0.02 | – | – | – | – |
| 3 | 1.03 ± 0.04 | 1.01 ± 0.03 | 1.03 ± 0.03 | 0.99 ± 0.03 | 0.96 ± 0.02 | – | – |
| 2 | 1.03 ± 0.06 | 1.01 ± 0.03 | 1.03 ± 0.04 | 1.00 ± 0.05 | 1.01 ± 0.04 | 0.95 ± 0.04 | – |
| 1 | 1.04 ± 0.09 | 1.00 ± 0.05 | 1.04 ± 0.07 | 1.01 ± 0.07 | 1.02 ± 0.07 | 0.95 ± 0.05 | 0.74 ± 0.02 |
| 0.5 | 1.05 ± 0.12 | 0.99 ± 0.07 | 1.05 ± 0.10 | 1.03 ± 0.09 | 1.02 ± 0.07 | 0.93 ± 0.05 | 0.69 ± 0.01 |
| today | 1.09 ± 0.17 | 0.99 ± 0.10 | 1.01 ± 0.10 | 1.04 ± 0.11 | 0.99 ± 0.08 | 0.88 ± 0.05 | 0.64 ± 0.02 |

The boxes agree with the formula within their scatter for all waves longer than 6 Mpc, at every date. Shorter waves are too weak, because the mesh is too coarse for them. The large box has a mesh twice as fine. From the same long waves it has 15% more power at 5 Mpc than the small box, and 35% more at 2.5 Mpc ([numerics](#numerics)). That is all of what the small boxes lack at 4.8 Mpc and more than half of it at 2.7 Mpc.

**The number of halos.** The formula of [Watson et al. 2013](https://doi.org/10.1093/mnras/stt791) comes from simulations with up to 216 billion particles. Its line for "waves of this box" takes into account that chance made some long waves of the large box higher than average.

| Mass of the halo today (suns) | Particles | In the large box | Formula | Box over formula | The same for the waves of this box | Smaller boxes over formula |
|---|---|---|---|---|---|---|
| 10¹¹·⁵–10¹¹·⁷⁵ | from 33 | 5,755 | 8,838 | 0.65 | 0.67 | – |
| 10¹¹·⁷⁵–10¹² | from 59 | 3,750 | 5,231 | 0.72 | 0.74 | – |
| 10¹²–10¹²·⁵ | from 100 | 4,039 | 4,939 | 0.82 | 0.85 | – |
| 10¹²·⁵–10¹³ | from 330 | 1,569 | 1,735 | 0.90 | 0.95 | 0.78 ± 0.01 |
| 10¹³–10¹³·⁵ | from 1,000 | 582 | 601 | 0.97 | 1.03 | 0.95 ± 0.03 |
| 10¹³·⁵–10¹⁴ | from 3,300 | 203 | 197 | 1.03 | 1.10 | 0.97 ± 0.02 |
| 10¹⁴–10¹⁴·⁵ | from 10,000 | 47 | 56 | 0.84 | 0.86 | 1.05 ± 0.06 |
| above 10¹⁴·⁵ | from 33,000 | 20 | 12 | 1.62 | 1.32 | 1.26 ± 0.08 |

From 10¹³ to 3 × 10¹⁴ suns the six boxes hold as many halos as the formula says, within 5%, and so does the large box from 10¹³ to 10¹⁴. The finer mesh of the large box adds 10–15% between 10¹³ and 10¹⁴ ([numerics](#numerics)), so the agreement of the small ones is good to about 10% and not better. Of the rarest and heaviest the six have more, 1.26 ± 0.08 times as many. Light halos are too few. The large box lacks a third of those below 10¹² suns and a sixth of those from 1 to 3 × 10¹². The comparison with RAMSES above shows why: from the same particles it makes nearly as many light halos as the formula says, because its mesh gets finer where they form.

**How halos grew.** For halos of each kind the table gives the time at which the middle one had half of the mass that it has today. [Fakhouri et al. 2010](https://doi.org/10.1111/j.1365-2966.2010.16859.x) fitted this in a universe with a little more structure than ours. [Correa et al. 2015](https://doi.org/10.1093/mnras/stv689) worked it out from theory for any kind of matter, here for that of this project.

| Halos of today | Number in the box | Mean mass (suns) | Had half of it, in the box | Fakhouri et al. | Correa et al. |
|---|---|---|---|---|---|
| Like the Milky Way's | 3,303 | 1.1 × 10¹² | 8.0 billion years ago (z = 1.02) | 8.1 (1.03) | 8.7 (1.20) |
| Small groups | 1,159 | 4.2 × 10¹² | 7.5 billion years ago (z = 0.91) | 7.5 (0.91) | 8.2 (1.08) |
| Groups of galaxies | 417 | 1.4 × 10¹³ | 7.4 billion years ago (z = 0.89) | 7.1 (0.81) | 7.8 (0.97) |
| Clusters | 47 | 1.6 × 10¹⁴ | 5.3 billion years ago (z = 0.51) | 6.1 (0.63) | 6.8 (0.75) |

Halos like the Milky Way's and small groups had half of their mass when Fakhouri et al. say, and groups of galaxies between the two formulas. The clusters of the large box came later than both. In the six smaller boxes that date for clusters lies between z = 0.52 and 0.67, with a mean of 0.59 ± 0.03, so chance explains part of it. From z = 1.5 back the main ancestors of all four kinds are lighter here than in both formulas. Light halos are what the mesh loses, and early on all halos were light.

## Against telescopes

Nothing in the run was fitted to these measurements.

**How fast structure grows.** The motions of galaxies show how fast matter gathers. The number that surveys give, fσ₈, is the rate of growth times the size of the differences in density. In a box it can be read from the flow of the matter.

| | z = 2 | 1 | 0.5 | today |
|---|---|---|---|---|
| Theory | 0.326 | 0.432 | 0.474 | 0.425 |
| Mean of the six smaller boxes | 0.330 ± 0.008 | 0.443 ± 0.014 | 0.491 ± 0.020 | 0.449 ± 0.026 |
| The large box | 0.363 | 0.508 | 0.585 | 0.575 |

| Survey | Points | χ² for theory | χ² for the boxes |
|---|---|---|---|
| 6dFGS ([Beutler et al. 2012](https://doi.org/10.1111/j.1365-2966.2012.21136.x)), z = 0.07 | 1 | 0.1 | 0.5 |
| SDSS ([Alam et al. 2021](https://doi.org/10.1103/PhysRevD.103.083533)), z = 0.15–1.48 | 6 | 6.3 | 6.2 |
| DESI ([DESI Collaboration 2024](https://doi.org/10.1088/1475-7516/2025/09/008)), z = 0.30–1.49 | 6 | 4.4 | 3.8 |

All three agree. The large box alone would not (χ² 52 for the 13 points). Chance gave its waves of 53–160 Mpc 36% more power than average at the start, and today structure grows 35% faster in it than in theory. That is why six boxes stand beside it.

**How many clusters there are.** The number of clusters of galaxies heavier than 1.03 × 10¹⁴ suns (within 200 times the critical density), in a volume as large as the box:

| | Clusters | Difference from the formula, from the boxes |
|---|---|---|
| Formula of Watson et al. 2013 | 42 | |
| Formula of [Tinker et al. 2008](https://doi.org/10.1086/591439) | 43 | |
| Mean of the six smaller boxes | 47.5 ± 1.9 | |
| The large box | 43 | |
| eROSITA, X-rays ([Ghirardini et al. 2024](https://doi.org/10.1051/0004-6361/202348852)) | 43 (41–45) | 0.5σ, 1.6σ |
| REFLEX II, X-rays ([Böhringer et al. 2017](https://doi.org/10.1051/0004-6361/201731205)) | 30 ± 3 | 4.0σ, 4.8σ |
| SDSS, motions of galaxies ([Driver et al. 2022](https://doi.org/10.1093/mnras/stac581)) | 57 ± 5 | counted by mass: χ² 341 for 22 points |
| GAMA, motions of galaxies ([Driver et al. 2022](https://doi.org/10.1093/mnras/stac581)) | 130 ± 16 | counted by mass: χ² 187 for 14 points |

One count of four agrees, the newest by X-rays. The telescopes differ from each other by up to a factor of four, so they cannot decide whether the box has the right number.

- The six boxes hold 12% more clusters than the formula, 2.6 times their scatter. The authors of the formula say that it is good to about 10%.
- The entries of the two X-ray telescopes are not plain counts. They are the numbers that follow from the model that fits the clusters of each telescope best. For eROSITA the range comes from the error that its 5,259 clusters leave on the clumpiness of matter.
- The authors of REFLEX II found the same disagreement. With the values of the Planck satellite, which this project uses, they expect about twice as many of the heaviest clusters as they see.
- The masses of SDSS and GAMA come from the speeds of a few galaxies in each group. Such masses scatter widely, and because light groups are far more common than heavy ones, scatter alone fills the range of the heavy ones. The authors corrected for this and name it as the first of their concerns. A new count from GAMA ([Lambert et al. 2026](https://arxiv.org/abs/2611.40539), a preprint) finds the expected shape and makes "no claims regarding the actual number density".
- The authors of the counts of SDSS and GAMA come to another verdict. They put both into one figure with REFLEX II and call it a "strong corroboration" of theory. In that figure (number 11 in the arXiv version, measured in the picture) the line of theory lies 1.8 to 2.3 times above the formula of Tinker et al. for the same masses, and the points of REFLEX II lie about four times above the function that the REFLEX II team gives. No reason was found in the paper. The table above takes the numbers as each team gives them.
- The two formulas were checked with another program. [Colossus](https://doi.org/10.3847/1538-4365/aaee8c) 1.4.2 gives 41.7 clusters with Tinker et al. and 42.1 with [Despali et al. 2016](https://doi.org/10.1093/mnras/stv2842), for the matter of this project.

## Numerics

| Run with 128³ particles, today | Power of waves of 80, 20, 10, 5 and 2.5 Mpc over that of the usual run | Halos above 10¹³ suns |
|---|---|---|
| Usual run | 1 | 776 |
| Steps half as long | 1.000, 1.000, 1.002, 1.006, 1.009 | 771 |
| Start at z = 49 | 1.001, 1.002, 1.002, 1.000, 0.999 | 774 |
| Mesh twice as fine | 1.000, 1.005, 1.024, 1.135, 1.330 | 854 |
| Eight times the particles, mesh twice as fine (the large box) | 1.000, 1.007, 1.032, 1.148, 1.350 | 852 |

- **The mesh decides, not the number of particles.** The small box with the finer mesh has nearly the same short waves and as many halos as the large box, which has eight times the particles. It holds 580 halos of 10¹³–10¹³·⁵ suns, the usual one 525 and the large box 582. From 10¹⁴ suns on, the mesh makes no difference (67, 71 and 67).
- **Energy.** What matter gains in speed it has to lose in potential energy, apart from what the expansion of space takes. In the large box the sum is off by 0.4% of today's potential energy, in the smaller boxes by 0.4–1.0%.
- **Stopped runs.** A run that is stopped goes on from its saved state and ends with the same numbers to the last digit. This was tested with a small box.

## What is still missing between this box and the Moon

The two halves of this project now describe the same date. They are still far apart in size.

| Step | What it needs | Who has done it |
|---|---|---|
| **Our neighborhood**, with the real Virgo and Coma clusters in their places | A start that is chosen so that the galaxies we see around us come out. This box starts from random waves | [McAlpine et al. 2022](https://doi.org/10.1093/mnras/stac295) for everything within 200 Mpc. A [2025 study](https://arxiv.org/abs/2505.10682) (a preprint) puts fourteen known clusters within one degree of where they are seen |
| **The Milky Way** | One halo with far smaller cells and lighter particles, with gas that cools, stars and supernovae. The radius of its whole halo, about 210 kpc, is less than one cell here | [Agertz et al. 2021](https://doi.org/10.1093/mnras/stab322) with RAMSES, [Grand et al. 2017](https://doi.org/10.1093/mnras/stx071) for thirty such galaxies, [Libeskind et al. 2020](https://doi.org/10.1093/mnras/staa2541) for the Milky Way together with Andromeda |
| **The Sun and its planets**, 4.57 billion years ago | A model of one cloud that collapses and of the disk around the young Sun | Not looked into yet |
| **The Moon** | How it formed, and how it cooled since. WorldSim describes the Moon of today | Not looked into yet |

From one cell of this box to the width of the Moon, sizes shrink by a factor of 2.8 quadrillion (2.8 × 10¹⁵). This project will not bridge that in one calculation. Each step would hand its result to the next. Until then the two halves compare only their units and dates ([Exchange](../Exchange/README.md)).

## Limits

- **Gravity alone.** Real gas is pushed by its pressure, cools, turns into stars and is blown out of galaxies again. None of that is here, so the box holds clumps of matter in which galaxies would sit, but no galaxies.
- **One kind of particle.** Dark matter and ordinary matter start with the average of their waves and then fall together. Neutrinos and radiation count in the expansion of space but do not clump.
- **Halos lighter than three trillion suns are too few,** by a sixth down to one trillion and by a third below. Early in the run, when all halos were light, more of them are missing.
- **The centers of halos are too thin** (see above). Do not read densities, speeds or shapes inside a halo from this run.
- **A halo is what the search calls one.** Two halos with a thin bridge of particles between them count as one.
- **One box, one draw of chance.** 160 Mpc is small for the heaviest clusters. For everything that chance decides the mean of the six smaller boxes is given beside the large one.
- **Not our sky.** No halo here is a known galaxy or cluster.
- **Dark energy is taken to be constant.** It takes over in just these 10.51 billion years. The distances that [DESI](https://doi.org/10.1103/tr6y-kpc6) published in 2025 would like it to change with time, by 2.8 to 4.2 times the error together with the cosmic microwave background and supernovae. This run does not test that.
- **Made on Linux.** All runs behind this page come from there. On Windows the tests and the replay of the stored record pass, and the runs were not made again.

## What would come next

1. **A finer run of one halo like the Milky Way's,** picked from this box, first with gravity alone. This was done on 1 January 2027: [the halo up close](MILKY_WAY.md).
2. **Gas, stars and supernovae in that halo.** This waits for the work on the pressure of cold gas in [the roadmap](ROADMAP.md).
3. **A start that holds our real neighborhood.** This needs a catalogue of galaxies or the starting fields that others have published.

## Reproduce

The run takes about three hours with four processor cores and 10 GB of memory. [REPRODUCE.md](REPRODUCE.md#run-the-box-on-to-today) has the commands, with the build of RAMSES. From `UniverseSim`, with the packages of [requirements-field.txt](requirements-field.txt):

    python -m validation.today_check --replay                # compare the stored runs once more, no RAMSES needed
    python -m validation.today_view                          # rebuild the page and its files from the record

`--replay` works out every comparison again from the stored runs and repeats a run of 32³ particles from start to end. [verify_release](validation/verify_release.py) does the same. The code:

| File | What it does |
|---|---|
| [validation/today.py](validation/today.py) | The start, the force and the steps |
| [validation/halos.py](validation/halos.py), [halos.cpp](validation/halos.cpp) | Finds halos, their centers and spheres |
| [validation/today_check.py](validation/today_check.py) | Runs everything and compares it |
| [validation/today_sky.py](validation/today_sky.py) | Published formulas and the measurements of telescopes |
| [validation/ramses/gravity.py](validation/ramses/gravity.py) | The same particles for RAMSES |
| [validation/today_view.py](validation/today_view.py) | [The page](runs/Today.html) and [its data files](runs/today/README.md) |
| [tests/test_today.py](tests/test_today.py) | Tests with known answers, and checks of the stored record |

## Sources

- Number of halos: [Watson et al. 2013](https://doi.org/10.1093/mnras/stt791), and [Tinker et al. 2008](https://doi.org/10.1086/591439) beside it. Their growth: [Fakhouri et al. 2010](https://doi.org/10.1111/j.1365-2966.2010.16859.x) and [Correa et al. 2015](https://doi.org/10.1093/mnras/stv689). Their profiles: [Dutton & Macciò 2014](https://doi.org/10.1093/mnras/stu742).
- Waves that have collapsed: HMCode2020 of [Mead et al. 2021](https://doi.org/10.1093/mnras/stab082) as built into CAMB 2.0.5.
- Speed of growth: 6dFGS ([Beutler et al. 2012](https://doi.org/10.1111/j.1365-2966.2012.21136.x)), SDSS ([Alam et al. 2021](https://doi.org/10.1103/PhysRevD.103.083533), Table 3), DESI ([DESI Collaboration 2024](https://doi.org/10.1088/1475-7516/2025/09/008), Tables 9 and 13).
- Clusters by their X-rays: REFLEX II ([Böhringer et al. 2017](https://doi.org/10.1051/0004-6361/201731205), Eq. 1 and Table 1) and eROSITA ([Ghirardini et al. 2024](https://doi.org/10.1051/0004-6361/202348852)).
- Groups by the motions of their galaxies: GAMA and SDSS in [Driver et al. 2022](https://doi.org/10.1093/mnras/stac581), Tables 2 and 3.
- RAMSES: [Teyssier 2002](https://doi.org/10.1051/0004-6361:20011817).

All were read in their arXiv versions.
