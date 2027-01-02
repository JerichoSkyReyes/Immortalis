# Small galaxies in the halo, and the satellites of the Milky Way

[See them](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/MilkyWay.html#galaxies) · [Offline page](runs/MilkyWay.html) · [Plain-language guide](../GUIDE.md#what-the-small-galaxies-mean) · [Data](runs/milky_way/README.md) · [Record](runs/satellites_check.json)

[The halo up close](MILKY_WAY.md) weighs as much as the Milky Way's, but its small clumps have no stars, and no galaxy pulls in its middle. On 1 January 2027 both were added. [validation/satellites_check.py](validation/satellites_check.py) carries the halo on from redshift 3, 11.7 billion years ago, with a galaxy in the middle that grows as measured. It follows every small clump, gives it stars by published rules, and compares these small galaxies with the ones known around the Milky Way. The results are recorded in [runs/satellites_check.json](runs/satellites_check.json).

**In short.** Four halos as heavy as the Milky Way's have 8, 19, 16 and 18 small galaxies brighter than 130,000 suns, if a rule gives them stars that was made from the satellites of 27 other galaxies. Around the Milky Way 14 are known. Four other rules give the first halo 11 to 23. The galaxy in the middle leaves 54% of the clumps within 100 kpc and 77% within 300 kpc, about as in published runs. It draws 80% more dark matter to inside the Sun's orbit, where a published formula gives 71%, and it makes the halo rounder.

Four things stay open. First, 36% of the bright small galaxies in the finest run sit in clumps that it has lost, because a clump of few particles falls apart too easily. A published formula says what the pull of the halo leaves of each of them on its own orbit. The same halo with heavier and with lighter particles then holds about the same number, 30 and 31 large clumps without a galaxy, but the masses are right only within a factor of two to three. Runs of such clumps one by one, in the pull of the halo and its disk as they grow, leave about half as much of them as the formula does in the middle case, and the number of bright small galaxies stays the same, 15.5 per halo on average. Second, the rules for the stars differ by a factor of 2.7. Third, the 14 brightest satellites of the Milky Way lie in a flatter layer than those of any of these four halos. Fourth, by a published limit only 99 clumps of the finest run were ever heavy enough for gas to fall together and light up, or 69 to 151 if the first light came earlier or later. About 265 satellites are expected around the Milky Way. So lighter clumps should hold some of the faintest ones, as others found before.

## What was run

| | |
|---|---|
| The halos | The one of the halo up close, number 5887, with particles of 2.3 million suns. The same one and three others with particles of 19 million suns |
| The galaxy | The stars and the gas of the Milky Way, 62.1 billion suns today. A body of fixed shape that pulls and is pulled, not made of particles |
| Time | From redshift 3, 11.7 billion years ago, to today, in 25,394 steps of the lightest particles counted from the start at redshift 99. Up to redshift 3 the runs are those of [the halo up close](MILKY_WAY.md#what-was-run) |
| The small galaxies | All clumps that once had at least 64 particles, with stars by one of five published rules. In the finest run 64 particles are 150 million suns |
| The real ones | 67 confirmed satellites within 300 kpc of the centre of the Milky Way, from the [Local Volume Database](https://github.com/apace7/local_volume_database), release 1.1.3 ([Pace 2025](https://arxiv.org/abs/2411.07424)) |
| Left out | Gas pressure, cooling, and everything that stars do besides pulling |

### The galaxy in the middle

[Cautun et al. 2020](https://arxiv.org/abs/1911.04557) fitted a bulge, two disks of stars and two disks of gas to what is measured of the Milky Way. Here four simple disks with a closed formula for their pull stand for all five, put together as [Smith et al. 2015](https://arxiv.org/abs/1502.00627) do it. One of them has a negative mass and thins out the rim. Together they pull within 1.0% like the model from 0.8 to 80 kpc.

| Mass (suns) | Width (kpc) | Height (kpc) |
|---|---|---|
| 1.33 × 10⁹ | 0.00 | 0.15 |
| 1.24 × 10¹⁰ | 0.15 | 1.01 |
| 6.71 × 10¹⁰ | 4.88 | 0.36 |
| −1.87 × 10¹⁰ (thins out the rim) | 17.84 | 1.60 |

The galaxy grows as the stars of galaxies did that weigh as much as the Milky Way today ([van Dokkum et al. 2013](https://arxiv.org/abs/1304.2391)). They measured this back to redshift 2.5. Here the formula is carried on to redshift 3.

| Billion years ago | Redshift | Its mass (billion suns) | Its size over that of today |
|---|---|---|---|
| 11.7 | 3.0 | 3.1 | 0.44 |
| 11.2 | 2.5 | 7.4 | 0.56 |
| 10.5 | 2.0 | 15.2 | 0.68 |
| 9.5 | 1.5 | 27.1 | 0.80 |
| 7.9 | 1.0 | 41.5 | 0.90 |
| 5.2 | 0.5 | 54.7 | 0.97 |
| 0.0 | 0.0 | 62.1 | 1.00 |

It begins in the densest place of the halo, with the mean speed of the matter within 1.5 kpc. From then on the particles pull it, and it pulls them. At 43 dates it was compared with the densest place of the halo: they were 0.05 kpc apart in the middle case and 0.29 kpc at most. The other runs are alike, but for one date of halo 5724, 9.3 billion years ago. Another halo was merging with it then ([see below](#what-the-galaxy-does-to-the-halo)), and the search took the middle of that one.

This is how [Garrison-Kimmel et al. 2017](https://arxiv.org/abs/1701.03792) and [Kelley et al. 2019](https://arxiv.org/abs/1811.12413) did it. The former compared it with runs in which the galaxy forms out of gas by itself. The number of small clumps then agrees within about 20%. As in their runs the galaxy comes on top of the matter of the halo, which makes the halo 5% heavier.

### Which clumps count

A clump counts if it once had at least 64 particles, came into the halo, and is now between 10 and 300 kpc from the middle. That is the range in which [Tan et al. 2025](https://arxiv.org/abs/2509.12313) count the satellites of the Milky Way. In the finest run 77 such clumps are still there, and 280 came in and were lost.

### What is left of them

A clump of few particles falls apart too easily. So a run loses clumps that a real halo would keep. Their most bound particle still shows where they would be and how they move. From that [validation/tides.py](validation/tides.py) works out for each clump what should be left of it, by published formulas:

- **The clump before.** Its largest mass, with the build that halos of this mass and time usually have ([Dutton & Macciò 2014](https://arxiv.org/abs/1402.7073)).
- **Its orbit.** How near to the middle it leads and how far out, in the pull of the halo and the galaxy as they are today, and how many orbits the clump has made since it came in.
- **What the pull takes from it.** [Errani & Navarro 2021](https://arxiv.org/abs/2011.07077) followed single clumps of ten million particles around a galaxy and put the result into a formula. The outer parts go first, and a dense middle always stays.
- **What is left of its stars.** They sit deep inside and go last ([Errani et al. 2022](https://arxiv.org/abs/2111.05866)). Before, half of them are taken to be as far from the middle of the clump as in real satellites of the same brightness.

This counts for the clumps that the run still has, too. Where the run has left more of a clump than the formula does, the run counts, because few particles make a clump lose too much and not too little. It is the count that is meant where nothing else is said. [Santos-Santos et al. 2024](https://arxiv.org/abs/2410.19475) put lost clumps back in the same way, by their most bound particle, and found that they make up about half of all satellites even in a run with particles of about 1,000 suns. They let all of them keep all their stars.

Three other counts are given for comparison:

- **Only the clumps that the run still has,** with all their stars. This is the lowest count.
- **By a published chance.** [Nadler et al. 2019](https://arxiv.org/abs/1809.05542) give a lost clump that came in when the universe had the share *a* of its present size the chance *a* to be there. They made this for clumps that a run of dark matter alone has lost, and it allows for the pull of the galaxy. A clump that is there without the galaxy and gone with it was torn apart by the galaxy, and counts as gone.
- **All lost ones,** as if none had lost a star. This is the highest count.

### Stars for the clumps

| Rule | Stars go as the mass to the power | Scatter (dex) | Made from | Stars in a clump of 10⁹ suns | of 10¹⁰ suns |
|---|---|---|---|---|---|
| [Nadler et al. 2020](https://arxiv.org/abs/1912.03303) | 2.0 | 0.05 | satellites of the Milky Way in two surveys, down to the faintest | 4.1 × 10⁴ | 4.1 × 10⁶ |
| [Manwadkar & Kravtsov 2022](https://arxiv.org/abs/2112.04511) | 1.6, less below 10¹⁰ suns | 0.2 to 0.6 | a model of how gas comes in, cools and is blown out, checked with satellites of the Milky Way | 3.9 × 10⁴ | 1.4 × 10⁷ |
| [Garrison-Kimmel et al. 2017](https://arxiv.org/abs/1603.04855) | 1.69 | 0.2 | satellites of the Milky Way and Andromeda brighter than about magnitude −8 | 1.4 × 10⁵ | 6.8 × 10⁶ |
| **[Danieli et al. 2023](https://arxiv.org/abs/2210.14233)** | 2.10 | 0.06 | satellites of 27 other galaxies brighter than magnitude −9 | 2.5 × 10⁴ | 3.1 × 10⁶ |
| [Moster et al. 2013](https://arxiv.org/abs/1205.5807) | 2.4 for clumps that come in today, 2.0 at redshift 1 | 0.15 | the numbers of all galaxies, large ones above all | 3.9 × 10⁴ | 3.6 × 10⁶ |

The rule of Danieli et al. is the one behind the text, the page and the comparisons. It was made from galaxies around others like ours, so it knows nothing of the ones it is compared with. It is carried on from magnitude −9 to fainter galaxies. Nadler et al. found almost the same one from the faintest satellites of the Milky Way.

The rules go by the largest mass that a clump ever had. They count all matter out to the virial density, and this code only the particles that are bound. Around clumps that stand alone the first is 1.02 times the second today, 1.08 times at redshift 1 and 1.08 times at redshift 2, and the masses are raised by that. The light follows from the stars as in [Manwadkar & Kravtsov 2022](https://arxiv.org/abs/2112.04511). The smaller the magnitude, the brighter: −8 is the light of 130,000 suns, and −2 that of 520.

## Does it hold?

**Tests with known answers** ([tests/test_satellites.py](tests/test_satellites.py)):

- **Pull.** In the code of the run the galaxy pulls on particles as its formula says, within a ten-thousandth of the strongest pull, whichever way it lies. The particles pull back on it just as strongly.
- **Orbits.** Particles on round orbits at 8, 20 and 50 kpc keep their distance within 0.6% and turn as fast as they should within 2%.
- **No mass.** A galaxy without mass changes no digit of a run.
- **What is left of a clump.** The formulas give the numbers that Errani & Navarro print for their runs, within a factor of about two in mass after twenty orbits and closer before that. The time of an orbit agrees with Kepler's law.
- **One clump by itself.** Its particles carry their weight, so it stays as it is when nothing pulls on it. On the orbits of Errani & Navarro it keeps as much as theirs after one and two turns, within 30%.
- **Stopped and resumed.** A run that was stopped goes on as if it had not been.

**Begun again.** The halo with particles of 19 million suns was also carried on from redshift 3 without a galaxy. Its mass differs by 0.06%, and its speeds of rotation by 1.0% at most from 8 kpc outwards. All 12 clumps that were once above 1.2 billion suns are there again. But of clumps with 20 particles or more today it has 14 within 300 kpc, and the first run 18. So a difference of 4 such clumps between two runs says nothing by itself. Only all pairs of runs together do.

**The lost clumps.** The same halo with particles eight times lighter shows how many of the lost ones are still there.

| Clumps once above 1.2 × 10⁹ suns | Particles of | Still there | Lost | Of these left by the formula | In all | Of these there by the published chance | In all |
|---|---|---|---|---|---|---|---|
| Without a galaxy | 19 million suns | 12 | 42 | 18 | **30** | 14 ± 3 | 26 |
| Without a galaxy | 2.3 million suns | 27 | 30 | 4 | **31** | 8 ± 2 | 35 |
| With a galaxy | 19 million suns | 9 | 52 | 17 | **26** | 15 ± 3 | 24 |
| With a galaxy | 2.3 million suns | 15 | 38 | 8 | **23** | 9 ± 2 | 24 |

The heavier particles lost 42 of these clumps without a galaxy. The formula leaves 18 of them with more than 47 million suns, the least that the lighter particles can show. The run with lighter particles still has nine of the 42, and all of these are among the 18. Together with the clumps that are still there the formula gives 30 for the heavier particles and 31 for the lighter ones. With a galaxy it gives 26 and 23. So this number hardly depends on the particles any more.

The masses agree less well. For the nine the formula leaves 2.9 times as much as they weigh in the finer run, in the middle case. For the 36 clumps that the finest run with a galaxy still has after at least one orbit it is 1.9 times, with two of three between 1.3 and 2.9. Part of that is the fault of the runs: Errani & Navarro find that a clump has to keep more than 3,000 particles within the radius of its highest speed to shrink as it should, and hardly one has so many here.

The published chance does worse without a galaxy, with 26 clumps for the heavier particles and 35 for the lighter ones. With one it does as well, with 24 and 24. But it does not know the orbit of a clump. Of the 42 lost clumps the half whose orbits lead nearest to the middle, closer than 15 kpc, should have six left, and the lighter particles have none. Of the other half eight should be left, and they have nine.

For the satellites brighter than 130,000 suns lighter particles give 9% fewer by the formula and 32% more by the chance without a galaxy, and 7% fewer and 17% more with one.

The formula needs the build of a clump before it came in, and takes the usual one. Real clumps of one mass differ by about a quarter in their concentration. If all were looser by that much, the finest run would have the same 8.4 such satellites, and 9.4 if all were denser.

**Each of them by itself.** Errani & Navarro made their formula from clumps on orbits around a round halo without a disk, and most of the lost ones here turn more slowly around themselves than those did. So [validation/single.py](validation/single.py) lets every lost clump that could hold a galaxy brighter than 130,000 suns go its way by itself, with 60,000 particles. It follows the orbit of today back to the date when the clump came in, and then the clump on it. It does so three times: in the steady pull of the halo and its galaxy today, in the same with the galaxy made round, and in a pull that grows, with the matter around the main halo as the run had it at 22 dates and with the galaxy of that time. The pull of the clump on its own particles is taken as round about its middle. Two runs of Errani & Navarro, made again in this way, come about as near to their numbers as the formula does:

| Orbit | Mass left (%) after so many orbits | 1 | 2 | 5 | 10 | 20 |
|---|---|---|---|---|---|---|
| Round | Errani & Navarro, 10 million particles | 16 | 7 | 2 | 1 | 0.5 |
|  | here, 60,000 particles | 19 | 7.1 | 1.7 | 0.66 | 0.31 |
|  | their formula | 16 | 5.7 | 1.2 | 0.50 | 0.27 |
| Five times as far out as in | Errani & Navarro, 10 million particles | 46 | 30 | 14 | 6 | 3 |
|  | here, 60,000 particles | 51 | 32 | 13 | 5.1 | 1.4 |
|  | their formula | 60 | 42 | 17 | 5.9 | 1.8 |

Then the lost clumps of the four halos:

| Halo | Lost clumps that could hold a bright galaxy | Of these, slower than the formula knows them | Bright galaxies in them by the formula | One by one, around a round galaxy | With its disk | While halo and galaxy grow | In the whole halo by the formula | With the runs in the growing pull |
|---|---|---|---|---|---|---|---|---|
| 5887, finest run | 15 | 12 | 3.0 | 3.0 | 3.0 | 3.0 | 8.4 | **8.4** |
| 6042 | 20 | 14 | 10 | 8.3 | 8.3 | 10 | 19 | **19** |
| 5820 | 14 | 11 | 2.9 | 1.8 | 1.9 | 3.1 | 16 | **17** |
| 5724 | 18 | 12 | 8.7 | 8.7 | 8.7 | 8.7 | 18 | **18** |

By themselves the clumps lose more than by the formula. It leaves more than a hundredth of 21 of the 67 clumps. In the pull of today the runs leave 0.48 times as much of these in the middle case, and between 0.3 and 0.8 times as much for two of three. In the pull that grows they leave 0.54 times as much, and between 0.4 and 0.9, since halo and galaxy were lighter when most of the clumps came in. The disk is not the reason. In the middle case the clumps keep just as much around a round galaxy of the same weight as around the disk. But around the round halo of the paper the formula leaves too much as well, if a clump turns two or three times as slowly as a round orbit at its nearest distance. After two long orbits it gives 13 and 3.2% of the mass, and the runs 7.0 and 2.2%. So the masses that the formula gives for the lost clumps are good to a factor of two to three, and rather too high.

The clumps that the four runs still have after at least one orbit are a test of both. 57 of them were sent on their way alone, too, in the pull that grows. In the middle case they keep 1.37 times the mass that they have in their run, and by the formula 1.75 times. Only two of them have 300 particles there, so the runs take too much from most of them. In these two the clump alone keeps 0.98 and 1.07 times as much as in the run, and by the formula it would be 1.17 and 1.27 times. So where a run has enough particles, the clump alone does what the run does, but two clumps are few.

The number of bright galaxies hardly changes, because the stars sit deep inside and go last. With the runs in the growing pull the four halos have 8, 19, 17 and 18 in place of 8, 19, 16 and 18, and 15.5 on average as before. In the pull of today it would be 14.8. Everywhere else the count stays with the formula, which treats all clumps alike, the small ones too. Of the 67 clumps 15 end with fewer than the 3,000 particles within the radius of their highest speed that Errani & Navarro ask for, and may keep more than they do here.

**On today's orbit from the start.** Both ways put a clump on its orbit of today from the day on which it came in. For most of them that is fair. The orbits of the 392 lost clumps that once weighed less than 30 billion suns lead 1.24 times as far out as the edge of the halo was when they came in, in the middle case, and between 0.5 and 2.0 times as far for two of three. Those of the 17 heavier ones lead out only 0.30 times as far. Friction with the matter of the halo lets heavy clumps sink. They came in on wider orbits, and both ways take too much from them.

**Another galaxy.** The halo with particles of 19 million suns was run with four changed galaxies.

| Galaxy | Mass of the halo (suns) | Highest speed of its matter (km/s) | Middle and short axis over the long one | Clumps of 20 particles within 100 kpc | within 300 kpc | Clumps once above 1.2 × 10⁹ suns that are there | of all that came in | Small galaxies brighter than 130,000 suns | by the published chance |
|---|---|---|---|---|---|---|---|---|---|
| The galaxy as above | 1.176 × 10¹² | 197 | 0.81, 0.78 | 1 | 14 | 9 | 61 | 9.0 | 8.2 |
| No galaxy | 1.137 × 10¹² | 181 | 0.62, 0.54 | 2 | 18 | 12 | 54 | 14 | 11 |
| No galaxy, begun again | 1.137 × 10¹² | 180 | 0.61, 0.53 | 1 | 14 | 12 | 52 | 14 | 10 |
| Twice as heavy | 1.221 × 10¹² | 214 | 0.89, 0.85 | 1 | 14 | 11 | 56 | 4.2 | 8.3 |
| Grown late | 1.179 × 10¹² | 199 | 0.78, 0.75 | 0 | 16 | 10 | 53 | 8.0 | 8.4 |
| Turned by 90° | 1.171 × 10¹² | 199 | 0.96, 0.83 | 1 | 15 | 10 | 59 | 8.7 | 8.9 |

How the galaxy is built makes less difference to the clumps than chance does. With one twice as heavy 14 clumps of 20 particles or more are left within 300 kpc. With one that grows late it is 16. It has 21% of its mass at redshift 1, as the disks in the two runs with gas of Garrison-Kimmel et al. 2017 did, where 67% is measured. Turned by 90° it leaves 15. With the galaxy as above it is 14, and the two runs without one have 18 and 14.

The bright small galaxies feel the weight of the large one more, because most of them are in clumps that the run has lost, and the formula takes more from these where the pull is stronger. A galaxy twice as heavy leaves 4.2 in place of 9.0. Grown late it leaves 8.0, and turned 8.7. Without a galaxy it is 14.

The matter of the halo reacts, too. Around a galaxy twice as heavy it turns at 214 km/s at most in place of 197, and the halo is 0.85 times as thick as it is long in place of 0.78.

## What the galaxy does to the halo

**It tears small clumps apart.** Clumps of 20 particles or more today, with the galaxy and without it:

| Clumps within | 25 kpc | 50 kpc | 100 kpc | 300 kpc |
|---|---|---|---|---|
| 5887, finest run | 0 of 1 | 1 of 9 | 13 of 23 | 109 of 139 |
| 5887 | 0 of 0 | 0 of 1 | 1 of 2 | 14 of 18 |
| 6042 | 0 of 0 | 0 of 1 | 0 of 5 | 22 of 26 |
| 5820 | 0 of 0 | 1 of 2 | 5 of 5 | 26 of 36 |
| 5724 | 0 of 0 | 0 of 0 | 1 of 2 | 20 of 29 |
| **All five pairs** | **0 of 1** | **2 of 13** | **20 of 37** | **191 of 248** |
| Share that is left | 0.00 | 0.15 ± 0.12 | 0.54 ± 0.15 | 0.77 ± 0.07 |
| [Kelley et al. 2019](https://arxiv.org/abs/1811.12413), mean of 12 halos and scatter | 0.11 ± 0.04 | 0.34 ± 0.04 | 0.51 ± 0.06 | 0.69 ± 0.04 |

In all five pairs together 20 of 37 clumps are left within 100 kpc and 191 of 248 within 300 kpc. That is a share of 0.54 and 0.77, where the 12 published halos keep 0.51 and 0.69. Within 50 kpc two of 13 are left, which says little by itself.

| Closest distance of the orbit to the middle | Clumps without a galaxy | Still there with one | Share |
|---|---|---|---|
| 0 to 20 kpc | 27 | 7 | 26% |
| 20 to 50 kpc | 44 | 25 | 57% |
| 50 to 100 kpc | 53 | 43 | 81% |
| 100 to 300 kpc | 61 | 58 | 95% |

What counts is how near to the middle the orbit leads. Of the clumps that come within 20 kpc 26% are left, and of those that never come closer than 100 kpc 95%. Kelley et al. 2019 find that clumps which stay outside 20 kpc hardly notice the galaxy. Here 68 of the 97 between 20 and 100 kpc are left. But these distances follow from the pull of today alone, and they are rough.

**It draws the dark matter in.** Its weight pulls the matter of the halo towards the middle. For this Cautun et al. 2020 give a formula, which [the halo up close](MILKY_WAY.md#next-to-the-milky-way) used. Now a run shows it directly.

| Halo, and its dark matter with a galaxy over that without one within | 5 kpc | 6.5 kpc | 8.12 kpc | 12 kpc | 20 kpc | 30 kpc | 50 kpc | 80 kpc | 120 kpc | 200 kpc |
|---|---|---|---|---|---|---|---|---|---|---|
| 5887, finest run | 2.17 | 1.97 | 1.80 | 1.56 | 1.36 | 1.23 | 1.11 | 1.08 | 1.06 | 1.03 |
| by the formula | 2.01 | 1.84 | 1.71 | 1.52 | 1.33 | 1.23 | 1.15 | 1.11 | 1.09 | 1.07 |
| 5887 | 2.23 | 1.95 | 1.79 | 1.55 | 1.34 | 1.21 | 1.12 | 1.08 | 1.05 | 1.03 |
| by the formula | 2.08 | 1.88 | 1.74 | 1.53 | 1.34 | 1.23 | 1.15 | 1.11 | 1.09 | 1.07 |
| 6042 | 2.98 | 2.46 | 2.11 | 1.72 | 1.44 | 1.26 | 1.16 | 1.08 | 1.01 | 1.01 |
| by the formula | 2.60 | 2.27 | 2.04 | 1.73 | 1.46 | 1.31 | 1.19 | 1.13 | 1.09 | 1.07 |
| 5820 | 1.66 | 1.54 | 1.43 | 1.29 | 1.20 | 1.12 | 1.09 | 1.08 | 1.06 | 1.02 |
| by the formula | 1.99 | 1.82 | 1.70 | 1.51 | 1.33 | 1.23 | 1.15 | 1.11 | 1.08 | 1.07 |
| 5724 | 1.88 | 1.63 | 1.50 | 1.31 | 1.17 | 1.12 | 1.11 | 1.10 | 1.06 | 1.07 |
| by the formula | 2.28 | 2.03 | 1.87 | 1.62 | 1.38 | 1.26 | 1.17 | 1.12 | 1.09 | 1.07 |

At the place of the Sun, 8.122 kpc from the middle, the finest run has 80% more matter with the galaxy than without it, and the formula 71%. With the galaxy itself everything turns at 231 km/s there, where [Eilers et al. 2019](https://arxiv.org/abs/1810.09466) measure 229 in the Milky Way. In the four other pairs the run has between 20% less and 4% more matter there than the formula says. Two of them fall behind, and the next table shows when.

| Halo | Heaviest clump that ended in its middle since redshift 3, over its own mass then | Largest lasting change of the matter there, billion years ago | Matter there since then over that before, without a galaxy | Run over formula before | Run over formula since | Expected if what came in were not drawn in |
|---|---|---|---|---|---|---|
| 5887, finest run | 0.16 | 7.3 | 0.96 | 1.00 (0.96 to 1.06) | 1.07 (1.03 to 1.09) | 1.00 |
| 5887 | 0.17 | 7.3 | 0.94 | 1.01 (0.97 to 1.07) | 1.06 (1.03 to 1.11) | 1.01 |
| 6042 | 0.44 | 8.1 | 1.07 | 1.02 (0.95 to 1.14) | 1.02 (0.97 to 1.05) | 0.99 |
| 5820 | 0.78 | 8.9 | 1.60 | 0.98 (0.91 to 1.10) | 0.84 (0.81 to 0.86) | 0.84 |
| 5724 | 1.40 | 8.4 | 1.73 | 0.97 (0.85 to 1.03) | 0.81 (0.78 to 0.82) | 0.79 |

Both fell behind at one blow, 8.9 and 8.4 billion years ago, when the matter in their middle rose by 60 and 73% in the runs without a galaxy. At that time each of them merged with another halo about as heavy as itself. Before that, the two runs agree with the formula within 3%. Since then they stay 16 and 19% below it.

This points to the way these runs are made. Only the large halo gets a galaxy, and the one that merges with it has none. A real one that heavy would have a galaxy as well, which would have drawn in the matter around it. If the matter that came in was not drawn in at all, the two runs should have 0.84 and 0.79 times what the formula says. They have 0.84 and 0.81. The halo in the finest detail took in nothing heavier than 0.16 of its own mass, and stays close to the formula all the time.

**It makes the halo rounder.**

| Halo | Mass (suns) | with a galaxy | Highest speed (km/s) | with a galaxy | Concentration | with a galaxy | Middle and short axis over the long one within 30 kpc | with a galaxy | the same of the whole halo | with a galaxy | Speed at the place of the Sun with everything (km/s) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 5887, finest run | 1.15 × 10¹² | 1.18 × 10¹² | 181 | 199 | 10.4 | 13.8 | 0.54, 0.48 | 0.82, 0.67 | 0.63, 0.55 | 0.81, 0.78 | 231 |
| 5887 | 1.14 × 10¹² | 1.18 × 10¹² | 181 | 197 | 10.5 | 11.3 | 0.53, 0.48 | 0.83, 0.66 | 0.62, 0.54 | 0.81, 0.78 | 228 |
| 6042 | 1.11 × 10¹² | 1.12 × 10¹² | 162 | 168 | 5.7 | 6.2 | 0.54, 0.44 | 0.84, 0.81 | 0.57, 0.51 | 0.89, 0.75 | 210 |
| 5820 | 1.27 × 10¹² | 1.30 × 10¹² | 182 | 191 | 8.6 | 9.5 | 0.60, 0.53 | 0.93, 0.69 | 0.75, 0.60 | 0.94, 0.73 | 219 |
| 5724 | 1.16 × 10¹² | 1.34 × 10¹² | 173 | 182 | 8.2 | 7.8 | 0.73, 0.48 | 0.90, 0.63 | 0.78, 0.47 | 0.81, 0.53 | 206 |

Halos of dark matter alone are stretched. With a galaxy in the middle the shortest axis of this one goes from 0.55 to 0.78 of the longest. [Kazantzidis et al. 2004](https://arxiv.org/abs/astro-ph/0405189) found the same in runs where gas cools and sinks to the middle. Their axes came closer to each other by 0.2 to 0.4 in the inner part, and they say that this is probably too much, because too much of their gas cooled.

Its pull also brings 3% more matter inside the edge of this halo, not counting the galaxy. In halo 5724 it is 15% more, because a clump of 194 billion suns is just falling into it. In the run with a galaxy it has come to 224 kpc from the middle, inside the edge of the halo at 233 kpc. In the run without one it is still outside, at 289 kpc.

## Next to the satellites of the Milky Way

| Quantity | Here | There (one sigma) | Difference | Source |
|---|---|---|---|---|
| Clumps that the galaxy leaves within 50 kpc, published runs | 0.15 | 0.34 (0.3 to 0.38) | 1.5σ | [Kelley et al. 2019](https://arxiv.org/abs/1811.12413) |
| Clumps that the galaxy leaves within 100 kpc, published runs | 0.54 | 0.51 (0.45 to 0.57) | 0.2σ | [Kelley et al. 2019](https://arxiv.org/abs/1811.12413) |
| Clumps that the galaxy leaves within 300 kpc, published runs | 0.77 | 0.69 (0.65 to 0.74) | 0.9σ | [Kelley et al. 2019](https://arxiv.org/abs/1811.12413) |
| Satellites brighter than 130,000 suns | 8.4 | 14 (10.3 to 17.7) | 1.5σ | [Pace 2025](https://arxiv.org/abs/2411.07424) |
| Satellites brighter than 130,000 suns, mean of four halos | 15.5 | 14 (10.3 to 17.7) | 0.1σ | [Pace 2025](https://arxiv.org/abs/2411.07424) |
| Satellites brighter than 8,300 suns | 43.2 | 41.9 (34.4 to 54.3) | 0.1σ | [Tan et al. 2025](https://arxiv.org/abs/2509.12313) |
| Satellites brighter than 520 suns | 163 | 127 (104 to 164) | 0.8σ | [Tan et al. 2025](https://arxiv.org/abs/2509.12313) |
| Share of the satellites within 100 kpc | 0.34 | 0.42 (0.37 to 0.47) | 1.1σ | [Tan et al. 2025](https://arxiv.org/abs/2509.12313) |
| Share of the satellites that come within 50 kpc | 0.71 | 0.43 (0.3 to 0.56) | 1.9σ | [Pace 2025](https://arxiv.org/abs/2411.07424) |
| Speed that holds their stars | 9.97 km/s | 12.8 (11.3 to 14.6) km/s | 1.1σ | [Pace 2025](https://arxiv.org/abs/2411.07424) |
| Flatness of the 14 brightest | 0.46 | 0.24 (0.23 to 0.24) | 1.5σ | [Pace 2025](https://arxiv.org/abs/2411.07424) |

**How many.** Within 300 kpc, and for this halo the finest run:

| Brighter than magnitude | −15 | −12 | −10 | −8 | −6 | −5 | −4 | −3 | −2 | 0 |
|---|---|---|---|---|---|---|---|---|---|---|
| Light (suns) | 83,000,000 | 5,200,000 | 830,000 | 130,000 | 21,000 | 8,300 | 3,300 | 1,300 | 520 | 83 |
| Milky Way, known | 2 | 4 | 6 | 14 | 15 | 22 | 35 | 45 | 58 | 66 |
| Milky Way, with those not found yet | 0.9 | 3.0 | 6.5 | 14 | 29 | 42 | 61 | 88 | 127 | 265 |
| This halo, Nadler et al. 2020 | 0.0 | 0.0 | 0.1 | 11 | 34 | 55 | 90 | 143 | 216 | 235 |
| This halo, Manwadkar & Kravtsov 2022 | 0.0 | 0.4 | 6.2 | 18 | 41 | 61 | 90 | 130 | 173 | 229 |
| This halo, Garrison-Kimmel et al. 2017 | 0.0 | 0.0 | 5.1 | 23 | 74 | 125 | 186 | 215 | 224 | 234 |
| **This halo, Danieli et al. 2023** | **0.0** | **0.0** | **0.0** | **8.4** | **26** | **43** | **66** | **106** | **163** | **235** |
| This halo, Moster et al. 2013 | 0.0 | 0.0 | 0.8 | 11 | 37 | 62 | 101 | 157 | 201 | 233 |
| Danieli et al. 2023, only clumps that the run still has | 0.0 | 0.0 | 0.0 | 5.4 | 15 | 19 | 26 | 39 | 56 | 77 |
| with the lost ones by the published chance | 0.5 | 1.4 | 2.1 | 9.6 | 23 | 33 | 48 | 71 | 106 | 149 |
| with all lost ones, as if none had lost a star | 1.0 | 3.6 | 6.2 | 20 | 49 | 76 | 115 | 164 | 238 | 325 |
| Share of them in clumps that were heavy enough to be counted | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 63% |

Brighter than 130,000 suns the halo has 8 small galaxies by the rule of Danieli et al. and 11 to 23 by the others. Around the Milky Way 14 are known, and the surveys should have missed none that bright. Of the bright ones here 36% are in clumps that the run has lost. Of fainter ones, brighter than 8,300 suns, it has 43, where 42 are expected around the Milky Way, and brighter than 520 suns 163, where 127 are. Down to there nearly all galaxies should sit in clumps that were heavy enough to be counted here.

Small galaxies brighter than magnitude −8 in all four halos:

| Halo | Mass (suns) | Nadler | Manwadkar | Garrison-Kimmel | Danieli | Moster | Danieli, only clumps that are still there | with the lost ones by the published chance | with all lost ones | by orbit, without a galaxy |
|---|---|---|---|---|---|---|---|---|---|---|
| 5887, finest run | 1.18 × 10¹² | 11 | 18 | 23 | 8.4 | 11 | 5.4 | 9.6 | 20 | 12 |
| 5887 | 1.18 × 10¹² | 14 | 19 | 26 | 9.0 | 13 | 2.0 | 8.2 | 22 | 14 |
| 6042 | 1.12 × 10¹² | 23 | 26 | 31 | 19 | 22 | 9.0 | 16 | 29 | 21 |
| 5820 | 1.30 × 10¹² | 21 | 28 | 36 | 16 | 20 | 13 | 18 | 27 | 22 |
| 5724 | 1.34 × 10¹² | 21 | 26 | 31 | 18 | 21 | 9.3 | 15 | 27 | 21 |
| **Milky Way** | 1.02 to 1.38 × 10¹² | **14** | **14** | **14** | **14** | **14** |  |  |  |  |

The four halos have 8 to 19, and 15 on average. The Milky Way with its 14 lies among them. Halo 5887 had fewer clumps than usual before it had a galaxy, and the three others the usual number ([the halo up close](MILKY_WAY.md#next-to-published-halos)). By the published chance the four have 10, 16, 18 and 15. If all clumps were looser or denser before they came in, by the quarter that they differ, they would have 8, 15, 15 and 18, or 9, 20, 19 and 19.

**Where they are.**

| Share of those within 300 kpc that are closer than | 20 kpc | 50 kpc | 100 kpc | 150 kpc | 200 kpc | 250 kpc |
|---|---|---|---|---|---|---|
| **This halo** | **0%** | **6%** | **34%** | **63%** | **77%** | **86%** |
| only clumps that the run still has | 0% | 0% | 29% | 42% | 56% | 75% |
| with the lost ones by the published chance | 5% | 16% | 47% | 65% | 74% | 85% |
| with all lost ones | 8% | 27% | 56% | 78% | 87% | 92% |
| Milky Way, the 14 brightest | 7% | 14% | 50% | 79% | 79% | 93% |
| Milky Way, with those not found yet | 4% | 19% | 42% | 61% | 76% | 89% |

The clumps that the run still has lie too far out: 29% of their galaxies are within 100 kpc. With what the formula leaves of the lost ones it is 34%. Around the Milky Way 42% of all are expected there, and of the 14 brightest 50% are. So the lost clumps make up for a part of what is missing near the middle, but not for all of it.

**How close they come.** The orbits follow from the places and speeds of today, in the pull of this halo and its galaxy as they are now.

| Share of those whose orbits lead closer to the middle than | 20 kpc | 50 kpc | 100 kpc | 150 kpc | 200 kpc | 250 kpc |
|---|---|---|---|---|---|---|
| **This halo** | **23%** | **71%** | **86%** | **94%** | **99%** | **100%** |
| only clumps that the run still has | 4% | 33% | 65% | 85% | 96% | 100% |
| with the lost ones by the published chance | 36% | 63% | 82% | 92% | 98% | 100% |
| with all lost ones | 56% | 83% | 92% | 97% | 99% | 100% |
| Milky Way, the 14 brightest | 7% | 43% | 93% | 100% | 100% | 100% |

The middle one of the known 14 comes within 53 kpc of the centre, and the middle one of this halo's bright galaxies within 43 kpc. 23% of the orbits here lead closer than 20 kpc, and 7% of the known ones.

The closest distances of the known satellites were worked out in the same pull. For nine of them they were compared with those of [Battaglia et al. 2022](https://arxiv.org/abs/2106.08819) in a light and a heavy Milky Way, and lie between the two or within 25% of them.

**How much matter holds them.** The stars of a satellite move as fast as the matter inside their orbits makes them. At the radius of half their light a circular orbit has 12.8 km/s on average in the 11 bright satellites where this is measured and settled, by the formula of [Wolf et al. 2010](https://arxiv.org/abs/0908.2995). In the clumps here that hold such galaxies it is 10.0 km/s. These are only the five that the run still has. The speeds allow for the matter that a clump lost with its gas, and for the softening of the run. In older runs of dark matter alone the heaviest clumps were too dense for the known satellites ([Boylan-Kolchin et al. 2011](https://arxiv.org/abs/1103.0007)).

**How flat they lie.**

| Shortest over longest axis of the places of the 14 brightest | Middle one (two of three) |
|---|---|
| Milky Way | 0.237 ± 0.004 |
| 5887, finest run | 0.56 (0.56 to 0.61) |
| 6042 | 0.53 (0.53 to 0.53) |
| 5820 | 0.34 (0.33 to 0.37) |
| 5724 | 0.43 (0.39 to 0.43) |
| Mean of the four halos, and the scatter between them | 0.46 ± 0.10 |
| The 14 of the Milky Way at their distances, but in random directions | 0.49 (0.39 to 0.61) |

The 14 brightest satellites lie in a rather flat layer. In random directions only 0.3% of such sets would be as flat. None of the four halos has its brightest ones in as flat a layer, and on average these lie hardly flatter than in random directions. If such halos differ from each other as much as these four do, 7% of them would be. Four halos are few for such a number. Others find the same: for the 11 brightest [Sawala et al. 2022](https://arxiv.org/abs/2205.02860) give 0.183 ± 0.004, and in their runs 5.5% of the systems are as flat if lost clumps are put back, and 1% if they are not. They find that the plane is short-lived and owes most to Leo I and Leo II, which are far out.

**Which clumps ever lit up.** Gas falls together and forms stars only in clumps that are heavy enough. [Benitez-Llambay & Frenk 2020](https://arxiv.org/abs/2004.06124) give this mass before and after the first light heated all gas. 25 of the 77 clumps that are there were once that heavy, before they came into the halo, and 74 of the 158 lost ones that would still shine with more than 83 suns by the rule of Danieli et al. That makes 99 that could have lit up.

This takes the first light to have come at redshift 7, when half of the hydrogen is ionized in [the model of this project](FRONT_HEAT.md). Other dates, with the share of the hydrogen that is ionized by then in that model:

| First light at redshift | Billion years ago | Hydrogen ionized by then | Brighter than 130,000 suns | Brighter than 8,300 suns | Brighter than 520 suns | Brighter than 83 suns |
|---|---|---|---|---|---|---|
| 10 | 13.34 | 6% | 8.4 | 37 | 65 | 69 |
| 8 | 13.17 | 26% | 8.4 | 37 | 76 | 86 |
| **7** | **13.05** | **50%** | **8.4** | **38** | **83** | **99** |
| 6.5 | 12.97 | 66% | 8.4 | 42 | 97 | 119 |
| 5.5 | 12.77 | 97% | 8.4 | 42 | 122 | 151 |
| No limit |  |  | 8.4 | 43 | 163 | 235 |
| Milky Way, with those not found yet |  |  | 14 | 42 | 127 | 265 |

For the satellites brighter than 130,000 suns the limit changes nothing, since all of them were heavy enough. For the faintest it leaves too few, unless the light came late. In a published run of our neighbourhood it came early, at redshift 8.25 to the Milky Way and Andromeda on average ([Sorce et al. 2022](https://arxiv.org/abs/2207.13102)). In all 265 satellites are expected (218 to 344). Clumps too light to be counted here would hardly fill the gap, because among the lightest counted ones, below 200 million suns, only 12% could have lit up with the light at redshift 7. The numbers are rough all the same: before the first light a clump at the limit has only about 20 particles here.

Others have met the same gap. [Graus et al. 2019](https://arxiv.org/abs/1808.03654) used 12 halos with a galaxy in the middle and looked within 50 kpc, and they conclude that much lighter clumps have to hold galaxies, too. They name clumps that a run loses by mistake as one way out. Here the lost clumps are put back, and it is still too few. Nadler et al. 2020 find from the satellites themselves, with 95% confidence, that the faintest known ones sit in clumps that never weighed more than 320 million suns.

## Limits

- **The stars are put in by rules.** The rules are fitted to numbers of galaxies, and below the light of their faintest ones they are carried on. The five differ by a factor of about 2.7 in the number of galaxies brighter than 130,000 suns.
- **The galaxy is given.** It does not form in the run, and it has no arms, no bar and no gas that comes and goes. Its mass comes on top of that of the halo.
- **Only the large halo has a galaxy.** One that merges with it brings none. This leaves two of the halos with 16 and 19% less dark matter near the middle than the formula says ([above](#what-the-galaxy-does-to-the-halo)).
- **Many of the small galaxies sit in lost clumps.** In the finest run that is 36% of those brighter than 130,000 suns, and 65% of those brighter than 520. What is left of these follows from a formula that was made for a round pull that never changes. Runs of single clumps in the pull of the halo and its disk as they grow leave about half as much in the middle case ([above](#does-it-hold)). These, too, take the halo as round. Both know no friction that lets heavy clumps sink and no push by other clumps, and all clumps start with the usual build of their mass. The authors of the formula say that it cannot predict the clumps of a growing halo by itself, but can be used together with a run of one.
- **No Large Magellanic Cloud.** About 41 of the 220 satellites that Nadler et al. 2020 expect around the Milky Way came with this heavy one, which is 50 kpc away. These four halos were picked to be calm. Only halo 5724 has something like it: a clump that once weighed 194 billion suns is just falling in, and it is still 224 kpc away.
- **One halo in the finest detail.** It had fewer small clumps than usual before any galaxy was added ([the halo up close](MILKY_WAY.md#next-to-published-halos)). The three others were run with particles of 19 million suns.
- **Clumps are found without the pull of the galaxy.** The search asks which particles hold each other. Near the middle the galaxy pulls, too, and a clump that is just being torn apart can count as whole.
- **Orbits in a steady pull.** The halo grew, and is not round. The closest distances are good to some ten percent for recent passages and say less about early ones.
- **Nothing here is a known object.** No clump stands for a known satellite.
- **Made on Linux.** All runs behind this page come from there. On Windows the tests and the replay of the stored record pass, and the runs were not made again.

## What would come next

1. **A halo with a Large Magellanic Cloud, in the finest detail.** A clump as heavy as the one of this satellite is just falling into halo 5724. Today it is 224 kpc from the middle. Its orbit leads to 73 kpc in about a billion years, and the real one is now at 50. With particles of 2.3 million suns, and carried on until then, this halo would show which small galaxies such a heavy one brings along. It would also say how much of the numbers here belongs to this one halo. It takes about six hours and no new data.
2. **Gas that cools, and stars that form and explode in the run itself.** Then the galaxy in the middle and the small ones would grow by themselves, and no rule would be needed. This waits for the work on the pressure of cold gas ([roadmap](ROADMAP.md)).
3. **The real galaxies around us.** A start that is chosen so that the real neighbours of the Milky Way form, as in [SIBELIUS-DARK](https://arxiv.org/abs/2202.04099).

## Reproduce

The runs need the store of [the halo up close](MILKY_WAY.md#reproduce) and then take about 7 hours with four processor cores. [REPRODUCE.md](REPRODUCE.md#give-the-halo-a-galaxy-and-its-clumps-stars) has the commands. From `UniverseSim`, with the packages of [requirements-field.txt](requirements-field.txt):

    python -m validation.satellites_check --replay           # compare the stored runs once more, no library needed
    python -m validation.milky_way_view                      # rebuild the page and its files from the records

[verify_release](validation/verify_release.py) does the same as `--replay`. The code:

| File | What it does |
|---|---|
| [validation/galaxy.py](validation/galaxy.py), [galaxy.cpp](validation/galaxy.cpp) | The galaxy: its pull, its growth, and its place in the gravity code |
| [validation/satellites.py](validation/satellites.py) | Follows the small clumps, finds them again in another run, and works out their stars, orbits and speeds |
| [validation/tides.py](validation/tides.py) | The published formulas for what the pull of a large halo leaves of a clump and of its stars |
| [validation/single.py](validation/single.py) | One clump by itself, with 60,000 particles, on its orbit around the halo and the disk |
| [validation/satellites_sky.py](validation/satellites_sky.py) | The published rules, and what is known of the real satellites |
| [validation/satellites.csv](validation/satellites.csv) | The 67 known satellites, from the Local Volume Database |
| [validation/satellites_check.py](validation/satellites_check.py) | Runs everything and compares it |
| [validation/satellites_view.py](validation/satellites_view.py) | Their part of [the page](runs/MilkyWay.html) and of [its data files](runs/milky_way/README.md) |
| [tests/test_satellites.py](tests/test_satellites.py) | Tests with known answers, and checks of the stored record |

## Sources

- The Milky Way: [Cautun et al. 2020](https://doi.org/10.1093/mnras/staa1017). Disks with a closed formula: [Smith et al. 2015](https://doi.org/10.1093/mnras/stv228), after [Miyamoto & Nagai 1975](https://doi.org/10.1093/pasj/27.4.533). Growth: [van Dokkum et al. 2013](https://doi.org/10.1088/2041-8205/771/2/L35).
- Runs with a galaxy put in: [Garrison-Kimmel et al. 2017](https://doi.org/10.1093/mnras/stx1710), [Kelley et al. 2019](https://doi.org/10.1093/mnras/stz1553). Lost clumps: [Errani & Navarro 2021](https://doi.org/10.1093/mnras/stab1215), [Errani et al. 2022](https://doi.org/10.1093/mnras/stac476), [Dutton & Macciò 2014](https://doi.org/10.1093/mnras/stu742), [Nadler et al. 2019](https://doi.org/10.3847/1538-4357/ab040e), [Santos-Santos et al. 2024](https://arxiv.org/abs/2410.19475) (not read in full). Shapes: [Kazantzidis et al. 2004](https://doi.org/10.1086/423992).
- Stars in clumps: [Nadler et al. 2020](https://doi.org/10.3847/1538-4357/ab846a), [Manwadkar & Kravtsov 2022](https://doi.org/10.1093/mnras/stac2452), [Garrison-Kimmel et al. 2017](https://doi.org/10.1093/mnras/stw2564) on top of [Behroozi et al. 2013](https://doi.org/10.1088/0004-637X/770/1/57), [Danieli et al. 2023](https://doi.org/10.3847/1538-4357/acefbd), [Moster et al. 2013](https://doi.org/10.1093/mnras/sts261). Which clumps light up: [Benitez-Llambay & Frenk 2020](https://doi.org/10.1093/mnras/staa2698).
- The satellites: [Pace 2025](https://doi.org/10.33232/001c.144859) and the papers that the database names for each of them, [Tan et al. 2025](https://arxiv.org/abs/2509.12313). Speeds and masses: [Wolf et al. 2010](https://doi.org/10.1111/j.1365-2966.2010.16753.x), [Boylan-Kolchin et al. 2011](https://doi.org/10.1111/j.1745-3933.2011.01074.x). Orbits: [Battaglia et al. 2022](https://doi.org/10.1051/0004-6361/202141528). Their plane: [Sawala et al. 2022](https://arxiv.org/abs/2205.02860).

They were read in their arXiv versions. Miyamoto & Nagai 1975 was not read. Its formula is the one that Smith et al. 2015 print.
