# A halo like the Milky Way's, up close

[See it move](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/MilkyWay.html) · [Offline page](runs/MilkyWay.html) · [Plain-language guide](../GUIDE.md#what-the-halo-up-close-means) · [Data](runs/milky_way/README.md) · [Record](runs/milky_way_check.json)

In [the box that runs to today](TODAY.md) a halo as heavy as the Milky Way's is a blur of about 120 particles, and its whole radius is less than one cell of the mesh. On 1 January 2027 one of these halos was run again. [validation/milky_way_check.py](validation/milky_way_check.py) follows its matter back to the start, fills it with particles up to 4,096 times lighter and lets gravity act until today once more. It compares the result with two other codes, with published halos and with what is measured for the Milky Way. The results are recorded in [runs/milky_way_check.json](runs/milky_way_check.json).

**In short.** The halo weighs 1.15 × 10¹² suns, has a radius of 221 kpc and holds 488,955 particles. With an eighth of the particles its mass differs by 0.6% and its rotation beyond 8 kpc by at most 2.8%. Two other codes, RAMSES and GIZMO, carried on two starts with fewer particles. They agree with this project's code within 1.3% in mass and 4.9% in rotation. With the Milky Way's measured stars and gas in its middle everything at the place of the Sun turns at 236 km/s, where 229 are measured. The run itself has no gas and no stars. [A second round](SATELLITES.md) puts a galaxy into its middle and gives its small clumps stars.

It has fewer small clumps than most published halos. Six of them turn faster than 15% of the speed at its edge, where 10 are usual. Neither the search nor the start nor the gravity code causes this, as tests with other programs show. As many clumps fell in as elsewhere, but the halo formed early and they had longer to dissolve. Other halos that are as dense in the middle have fewer clumps too, but only two of 68 published ones have as few. Three more halos of the box, run in the same way, have the usual number. 64 clumps that could hold a galaxy are left within 300 kpc, fewer than the 220 to 265 galaxies expected around the Milky Way.

## What was run

| | |
|---|---|
| The halo | One of the 7,073 halos of the box that have at least 100 particles, number 5887. It is an example and not our own halo |
| Matter | Particles of 2.3 million suns in and around it. Further out they get heavier in steps of eight, up to 77 billion suns in the rest of the box, which still pulls on the halo. 4.0 million particles in all, 488,955 of them in the halo today |
| Gravity | A tree code written for this. Gravity is weakened below 0.65 kpc, 2,123 light-years, where the box had cells of 1.02 million light-years |
| Time | From z = 99, 17 million years after the Big Bang, to today, in 11,965 steps of the lightest particles |
| Start | The waves of the box, and shorter ones that it could not hold, drawn by the same rule. Every version of the halo gets the same waves, and a finer one only adds shorter ones |
| Left out | Gas pressure, cooling, stars, black holes, light. Radiation is also left out of the expansion of space, as in RAMSES, so that today is 13.81 and not 13.79 billion years after the Big Bang |

### Picking the halo

| Condition | Halos left |
|---|---|
| At least 100 particles today | 7,073 |
| 1.03 to 1.20 × 10¹² suns in the box | 758 |
| Alone: nothing with half their mass within 3 Mpc, nothing above 10¹³ suns within 6 Mpc | 200 |
| At least 100 particles ever since z = 0.6, 5.9 billion years ago | 23 |
| Round, and never more than 1.25 times as heavy as in the record before | 7 |
| Nearest to 1.11 × 10¹² suns | 4 |

These four were run again with particles of 150 million suns. The one whose mass then came nearest to 1.12 × 10¹² suns, between two measurements of the Milky Way, was taken.

| Halo | In the box (suns) | Run again (suns) | Highest speed (km/s) | Half its mass (billion years ago) | |
|---|---|---|---|---|---|
| 5887 | 1.12 × 10¹² | 1.15 × 10¹² | 179 | 9.6 | **taken** |
| 6042 | 1.09 × 10¹² | 1.06 × 10¹² | 161 | 8.7 |  |
| 5820 | 1.13 × 10¹² | 1.27 × 10¹² | 179 | 9.5 |  |
| 5724 | 1.15 × 10¹² | 1.19 × 10¹² | 176 | 9.3 |  |

The conditions stand for what is known of the Milky Way: no cluster near it, and no collision with a galaxy of its size for a long time. They also mean that this halo is not an average one. It had to grow early.

### From the box to the halo

All matter that ends within 1 Mpc of the middle of the halo was followed back to the start. It comes from 25,854 cells of a lattice with 1,024 cells along the box. This region was filled with light particles, closed and widened by two cells on each side. It reaches far enough: today the nearest heavy particle is 1,174 kpc from the middle, 5.3 times the radius of the halo.

The waves that the box could not hold come from new random numbers. They decide about the small clumps, and a little about the halo itself. So the small clumps are one draw of chance, and so is the exact place of each.

### A code for it

RAMSES can follow such a halo and serves as the check below. For the finest version it would need days with four processor cores. So this project got a code of its own ([validation/tree.cpp](validation/tree.cpp), [tree.py](validation/tree.py)). Matter far away pulls through a mesh of 256³ nodes. Matter nearby pulls particle by particle, or as a whole cell of a tree where that cell is small for its distance. Each particle takes steps as long as its own acceleration allows. The finest version took 2.1 hours with four threads.

Tests with known answers ([tests/test_milky_way.py](tests/test_milky_way.py)):

- **Force.** Beside the exact sum over all particles and all their images in the repeating box, the error for the middle one of 100 particles is 0.05%, and 0.5% at most. With the strictest settings it is 0.03%.
- **Energy.** A small shift of all particles changes the energy by the work of the force, within 1%.
- **Growth.** A small plane wave grows from z = 19 to z = 4 as the formula says, within 2%.
- **Start.** The waves of second order agree with one large transform of the whole box to ten digits.
- **Small clumps.** They are found in two steps: particles that lie close together, and among these everything that is denser than its surroundings and holds itself together. Three clumps of 60 to 700 particles that were planted in a large sphere are found with at least 60% of their particles, in the right place, and with a rotation that is right to 12%. In a hot cloud nothing is found.

## Does it hold?

**More detail.** The halo was run three times, each time with eight times as many particles in it.

| | 150 million suns | 19 million suns | 2.3 million suns |
|---|---|---|---|
| Mass of a particle (suns) | 1.50 × 10⁸ | 1.88 × 10⁷ | 2.34 × 10⁶ |
| Particles in the run | 2.15 million | 2.38 million | 3.97 million |
| Particles in the halo today | 7,651 | 60,772 | 488,955 |
| Gravity weakened below (kpc) | 2.60 | 1.30 | 0.65 |
| Mass within 200 times the critical density (suns) | 1.148 × 10¹² | 1.140 × 10¹² | 1.147 × 10¹² |
| Radius of that sphere (kpc) | 221.0 | 220.4 | 220.8 |
| Highest speed of a circular orbit (km/s), at (kpc) | 178.2, 40 | 178.9, 42 | 181.1, 48 |
| Concentration (Navarro, Frenk & White) | 10.3 | 9.6 | 10.4 |
| Concentration and bend (Einasto) | 5.4, 0.30 | 10.9, 0.17 | 10.3, 0.19 |
| Middle and short axis over the long one | 0.58, 0.51 | 0.60, 0.54 | 0.63, 0.55 |
| Had half its mass (billion years ago) | 9.6 | 9.6 | 9.6 |
| Small clumps of 20 particles or more in it, their share of the mass | 0, 0.0% | 10, 0.8% | 80, 1.7% |
| Speeds right to about 10% from (kpc), to 2.5% from | 17.7, 48.6 | 7.3, 18.8 | 3.2, 7.6 |
| Time with four threads (hours) | 0.4 | 0.6 | 2.1 |

| Speed of a circular orbit over that of the reference | 3 kpc | 5 kpc | 8.1 kpc | 12 kpc | 20 kpc | 30 kpc | 50 kpc | 80 kpc | 120 kpc | 200 kpc |
|---|---|---|---|---|---|---|---|---|---|---|
| Particles of 150 million suns | 0.703 | 0.778 | 0.905 | 0.925 | **0.980** | **0.984** | **0.983** | **0.990** | **0.998** | **0.998** |
| Particles of 19 million suns | 0.883 | 0.941 | **0.972** | **0.976** | **0.988** | **0.992** | **0.988** | **0.988** | **0.994** | **0.996** |

Bold numbers are from where enough particles lie within the radius for a speed that is right to about 10% ([Power et al. 2003](https://arxiv.org/abs/astro-ph/0201544), [Navarro et al. 2010](https://arxiv.org/abs/0810.1522)). With an eighth of the particles the mass differs by 0.6%, the highest speed by 1.2%, and no speed beyond 8 kpc by more than 2.8%. So the halo itself no longer depends on the number of particles there. Its small clumps still do, as the numbers further down show.

**Two other codes.** RAMSES got the same start as a run of this code: particles of 150 million suns around the halo and a lattice of 64³ in the rest of the box. Its mesh gets finer where matter gathers, down to 2.4 kpc. GIZMO ([Hopkins 2015](https://arxiv.org/abs/1409.7395)), whose gravity descends from GADGET, got a start with particles of 19 million suns.

| Speed of a circular orbit over that of the reference | 3 kpc | 5 kpc | 8.1 kpc | 12 kpc | 20 kpc | 30 kpc | 50 kpc | 80 kpc | 120 kpc | 200 kpc |
|---|---|---|---|---|---|---|---|---|---|---|
| RAMSES | 1.236 | 1.256 | 1.163 | 1.132 | **1.049** | **1.012** | **1.005** | **1.010** | **1.004** | **1.002** |
| GIZMO | 1.001 | 0.977 | **0.979** | **0.997** | **0.994** | **0.990** | **0.994** | **0.997** | **0.999** | **0.993** |

In RAMSES the halo has 0.1% more mass, its highest speed is 0.5% higher, and its middle lies 93 kpc from where this code has it. The mesh of RAMSES has cells of 2.5 Mpc in the rest of the box and pulls too weakly there on short waves. By today it has moved the heavy matter 1.7% less far than this code, and 0.2% less in the middle of blocks of 10 Mpc. The halo is carried along with it, so its place differs more than its build. In GIZMO it has 1.3% less mass and its highest speed is 0.6% lower. It took 46 minutes with four processor cores, and this code 11 with the same ones.

**Other choices.** The first line has a coarser lattice in the rest of the box than the version with particles of 150 million suns above. Each of the others changes one more thing in that coarser version and is compared with it.

| Changed | Mass | Highest speed | Largest difference of the speed | Half the mass | Concentration |
|---|---|---|---|---|---|
| Lattice around the halo, 64³ and not 128³ | −0.3% | +0.2% | 2.5% from 20 kpc on | 0.00 billion years | +4% |
| Steps half as long | −0.9% | +1.4% | 4.6% from 20 kpc on | 0.00 billion years | −13% |
| Forces three times as exact | +0.5% | −0.5% | 1.7% from 20 kpc on | +0.03 billion years | +29% |
| Softening half as long | +1.1% | 0.0% | 4.5% from 20 kpc on | +0.01 billion years | −1% |
| Softening twice as long | +1.2% | −1.6% | 2.4% from 20 kpc on | +0.04 billion years | −25% |
| Mesh twice as fine | +0.8% | +0.3% | 1.3% from 20 kpc on | +0.02 billion years | +2% |
| Start at z = 49 | +1.0% | −0.8% | 1.1% from 20 kpc on | +0.04 billion years | +2% |
| Larger region | +1.2% | +0.8% | 2.3% from 20 kpc on | +0.04 billion years | −6% |

None of them moves the mass by more than 1.2% or a speed from 20 kpc on by more than 4.6%. The differences are largest at 20 kpc, where this version has only just enough particles. The concentration varies more, by up to 29%, because it is fitted to only 7,651 of them. So from 20 kpc on the steps, the forces, the softening, the mesh, the date of the start and the size of the region do not decide the results. The number of particles matters most.

**Steps.** In RAMSES and in the version with steps half as long the middle of the halo is denser than with the usual steps. At 12 kpc, closer in than the radius from which such a coarse halo counts, the speed is 13% and 12% higher, and no other change moves it there by more than 5%. So the usual steps are too long for the middle of a halo with so few particles. GIZMO cannot show this, because it sets its steps by the same rule. To see what is left of it with more particles, the start for GIZMO was run once more with steps half as long. Beyond 8 kpc no speed moves by more than 1.4%. At 5 kpc it rises by 2.2% and at 3 kpc by 7.5%. The halo weighs the same within 0.1%. The finest version has eight times as many particles again. So its speed at the place of the Sun should be too low by 1% at most. That is an estimate, because the finest version was not run with shorter steps.

| Speed of a circular orbit over that of the reference | 3 kpc | 5 kpc | 8.1 kpc | 12 kpc | 20 kpc | 30 kpc | 50 kpc | 80 kpc | 120 kpc | 200 kpc |
|---|---|---|---|---|---|---|---|---|---|---|
| 150 million suns: RAMSES | 1.236 | 1.256 | 1.163 | 1.132 | **1.049** | **1.012** | **1.005** | **1.010** | **1.004** | **1.002** |
| 150 million suns: steps half as long | 1.016 | 1.194 | 1.130 | 1.117 | **1.046** | **1.021** | **1.011** | **1.005** | **0.991** | **0.994** |
| 19 million suns: steps half as long | 1.075 | 1.022 | **1.014** | **1.007** | **1.013** | **0.999** | **1.000** | **1.000** | **1.000** | **1.000** |

**The box.** In the run to today only 56% of this mass is within the same radius. Beyond 500 kpc the box has the same mass around it within 5%. Further in it has too little: 50% within 200 kpc and 24% within 100 kpc. That is what [TODAY.md](TODAY.md#does-an-independent-code-get-the-same) found beside RAMSES: the coarse mesh cannot hold the middle together.

## Next to published halos

**How it grew.** Mass over the mass today, next to two formulas for the middle one of all halos of this mass. The last column compares RAMSES with this code for the version with 150 million suns.

| Billion years ago | Redshift | This halo | Fakhouri et al. 2010 | Correa et al. 2015 | RAMSES over this code |
|---|---|---|---|---|---|
| 0.0 | 0.00 | 100% | 100% | 100% | 1.00 |
| 2.7 | 0.22 | 99% | 86% | 89% | 1.01 |
| 5.2 | 0.50 | 88% | 71% | 76% | 1.00 |
| 7.9 | 1.00 | 87% | 51% | 56% | 1.03 |
| 9.5 | 1.50 | 52% | 37% | 41% | 0.98 |
| 10.5 | 2.00 | 34% | 27% | 30% | 1.03 |
| 11.7 | 3.00 | 29% | 14% | 15% | 1.00 |
| 12.7 | 5.19 | 3% | 4% | 3% | – |

It had half of its mass 9.6 billion years ago. [Fakhouri et al. 2010](https://arxiv.org/abs/1001.2304) put the middle one at 8.1 and [Correa et al. 2015](https://arxiv.org/abs/1409.5228) at 8.6. So it grew early. The choice asked for that: a halo that was already there 5.9 billion years ago and has been calm since.

**How it is built.** The density falls from the middle outwards as in published halos. The nearest profile of Navarro, Frenk and White has a concentration of 10.4. Relaxed halos of this mass have 8.2 on average with a scatter of 0.11 dex ([Dutton & Macciò 2014](https://arxiv.org/abs/1402.7073)), so this one is 0.9σ above. Halos that grow early are denser in the middle, so this fits its growth. The halo is not round: its middle axis is 0.63 and its short axis 0.55 times as long as the long one.

**Small clumps.** A halo is full of what is left of smaller ones that fell in. In the finest version 80 clumps of 20 particles or more hold 1.7% of its mass.

Number with a highest speed of rotation above a share of the speed at the edge of the halo, next to the mean of [Wang et al. 2012](https://arxiv.org/abs/1203.4097). The speeds are corrected for the weakened gravity (Springel et al. 2008, Eq. 10). Numbers in brackets are of runs whose halo has too few particles to keep all such clumps. By Table 1 of Wang et al. it takes a million for a share of 0.1, 250,000 for 0.15, 120,000 for 0.2 and 25,000 for 0.3. They also found that the small difference between the universe of their runs and the measured one does not matter for these numbers. Another group got the same mean numbers from 48 halos in a universe closer to the measured one ([Garrison-Kimmel et al. 2014](https://arxiv.org/abs/1310.6746), Sect. 3.1).

| Speed over that at the edge | 150 million suns | 19 million suns | 2.3 million suns | Published mean (two of three halos) | Difference |
|---|---|---|---|---|---|
| 0.1 | (0) | (7) | (29) | 36.0 (27–45) | 0.7σ |
| 0.125 | (0) | (3) | 13 | 18.0 (13–23) | 0.8σ |
| 0.15 | (0) | (2) | 6 | 10.2 (7–14) | 1.0σ |
| 0.175 | (0) | (2) | 3 | 6.3 (4–9) | 1.0σ |
| 0.2 | (0) | (0) | 3 | 4.2 (2–6) | 0.2σ |
| 0.25 | (0) | (0) | 0 | 2.1 (1–4) | 1.1σ |
| 0.3 | (0) | 0 | 0 | 1.2 (0–2) | 0.5σ |
| 0.35 | (0) | 0 | 0 | 0.7 (0–2) | 0.0σ |

Number above a share of the halo's mass, next to the mean of [Boylan-Kolchin et al. 2010](https://arxiv.org/abs/0911.4484). Numbers in brackets are of clumps with fewer than 50 particles. In both tables the halos differ by 18% more than chance alone would make them, as Boylan-Kolchin et al. found.

| Mass over that of the halo | 150 million suns | 19 million suns | 2.3 million suns | Published mean (two of three halos) | Difference |
|---|---|---|---|---|---|
| 0.0001 | (0) | (18) | 50 | 74.1 (58–90) | 1.6σ |
| 0.0002 | (0) | (18) | 22 | 38.8 (29–48) | 1.9σ |
| 0.0003 | (0) | (16) | 15 | 26.5 (20–34) | 1.7σ |
| 0.0005 | (0) | (8) | 11 | 16.4 (11–21) | 1.0σ |
| 0.001 | (0) | 3 | 3 | 8.6 (5–12) | 1.7σ |
| 0.002 | (0) | 0 | 0 | 4.5 (2–7) | 2.2σ |
| 0.003 | (0) | 0 | 0 | 3.0 (1–5) | 1.6σ |
| 0.005 | (0) | 0 | 0 | 1.9 (0–3) | 1.0σ |
| 0.01 | 0 | 0 | 0 | 0.9 (0–2) | 0.3σ |
| 0.02 | 0 | 0 | 0 | 0.5 (0–1) | 0.0σ |
| 0.03 | 0 | 0 | 0 | 0.3 (0–1) | 0.0σ |

This halo has fewer of them than the mean of published halos at every cut: 35 to 72% of it wherever that is 5 or more. Each of these numbers is 0.8 to 1.9σ low. They are not independent, because every row also counts the clumps of the rows below it. No clump within the radius of these counts has more than 0.2% of the halo's mass, where 4.5 would be usual, which is 2.2σ low. One with 1.3% of it is 296 kpc from the middle, 9 kpc outside. Eight things were looked at to find out why.

- **The search.** The public program Rockstar ([Behroozi et al. 2013](https://arxiv.org/abs/1110.4372)) looked for clumps in the same particles in its own way, by their places and their speeds together. The table below has both counts. Of this code's 98 clumps with at least 50 particles it finds 97, and of its 94 this code finds 93. The clumps that both have differ by 14% in their number of particles and by 3% in their speed, or less, in two of three cases. The halo itself has the same mass within 0.1%.
- **The start.** Small clumps grow from short waves. In the start of the finest version the waves of 75 to 194 kpc are 0.7% stronger than theory says for this time, and those of 110 to 334 kpc 1.0%. So nothing is missing.
- **The number of particles.** Clumps of few particles get lost too soon. The halos of Aquarius ([Springel et al. 2008](https://arxiv.org/abs/0809.0898)) were run with similar numbers. Scaled to as many particles as here they have 247 clumps of 20 particles or more (200–294) out to where the mean density is 50 times the critical one, here 379 kpc. This halo has 206. Within its edge it has 80, and 136 (109–163) would belong there. The clumps out to 379 kpc hold 4.4% of the mass there, and those of Aquarius 6.0 to 10.7% (their Table 2). So it has fewer even where the detail is the same.
- **What fell in.** As many clumps came in as into any halo of this mass, by the count of [Giocoli et al. 2008](https://arxiv.org/abs/0712.1563) (second table below).
- **Its age.** They came early, and had longer to dissolve. This halo had half of its mass at redshift 1.55, where the middle one of such halos had it at 1.03 to 1.19 by the two formulas above. Among 219 published halos of one mass the third that formed last has a quarter more small clumps than the third that formed first ([Gao et al. 2011](https://arxiv.org/abs/1006.2882), Sect. 3.3). So a halo that formed early has about 11% fewer than the mean. By the formula of [Mao et al. 2015](https://arxiv.org/abs/1503.02637) a halo with this highest speed has 13% fewer than a usual one. These two are one effect seen in two ways, because halos that form early are dense in the middle.
- **How much halos differ.** [Ishiyama et al. 2009](https://arxiv.org/abs/0812.0683) counted the clumps of 68 halos of 1.5 to 3 × 10¹² suns in one run with nearly as much detail as here (particles of 10⁶ suns, gravity weakened below 0.7 kpc). Clumps that turn faster than a tenth of the halo's own highest speed are 14 to 91 in number, 41 on average. Halos that are dense in the middle have fewer. The densest third has 29 on average (14–50). This halo, measured and counted their way, is denser than 56 of theirs and has 15. Two of all 68 have as few, and one of the 23 in the densest third. Their numbers are read off their Figure 4b.
- **The gravity code.** The halos of Aquarius were run with GADGET-3. The gravity of GIZMO descends from it. From the start with particles of 19 million suns, and with the same weakened gravity below 1.3 kpc, it keeps 28 clumps of 20 particles or more out to where the mean density is 50 times the critical one, and this code 25. Within the edge these are 12 and 8. Of this code's 7 clumps with at least 50 particles within 300 kpc GIZMO has 7, and of its 8 this code has 6. With steps half as long this code keeps 31 and 11, but what it has more are the lightest ones. Of 30 particles or more it has 15, and 18 with the usual steps. Halos of Aquarius with as many particles would have 38 and 21. So another code and shorter steps change the number by a few, no more than chance allows, and each time this halo has fewer than usual.
- **Other halos.** The three halos that had been tried and not taken were run on with particles of 19 million suns, like the start for GIZMO. The third table below has all four, with the numbers that are usual for their mass and detail in brackets. The other three together have 133 clumps out to 50 times the critical density, where 129 are usual, and 61 within their edges, where 69 are. So this method makes the usual number of clumps, and this halo has fewer than each of the others. Two of the three formed almost as early, so its age alone does not explain it.

| In the finest version | At least 20 particles | At least 50 | At least 100 |
|---|---|---|---|
| This code, within the edge | 80 | 43 | 18 |
| Rockstar, within the edge | 85 | 42 | 22 |
| This code, out to 379 kpc | 206 | 98 | 47 |
| Rockstar, out to 379 kpc | 206 | 94 | 50 |

| Once heavier than (suns) | 320 million | 640 million | 1,600 million | 3,200 million | 9,600 million | 32,000 million |
|---|---|---|---|---|---|---|
| Came into this halo | 173 | 96 | 39 | 22 | 8 | 5 |
| Giocoli et al. 2008, mean | 168 | 96 | 46 | 26 | 11 | 3.7 |
| Of them still within its edge | 47 | 30 | 14 | 8 | 2 | 1 |

| Halo | Half its mass (billion years ago) | Concentration | Clumps of 20 particles or more within its edge | The same out to 50 times the critical density | Clumps above a thousandth of its mass |
|---|---|---|---|---|---|
| 5887, this one | 9.6 | 10.5 | 8 (21) | 25 (38) | 3 (9) |
| 6042 | 8.7 | 5.7 | 18 (21) | 37 (38) | 9 (9) |
| 5820 | 9.6 | 8.6 | 28 (25) | 57 (46) | 12 (9) |
| 5724 | 9.4 | 8.2 | 15 (24) | 39 (46) | 11 (9) |
| All four | | | **69 (90)** | **158 (167)** | **35 (34)** |

So the search, the start, the infall and the gravity are right, and other halos of the same box have the usual number of clumps. This one has few for reasons of its own. It formed early and is dense in the middle. How much that explains depends on the study: 11% by Gao et al., 13% by Mao et al. and 28% by the halos of Ishiyama et al. The last number is partly due to how they count, because the highest speed of a dense halo is higher, and fewer clumps reach a tenth of it. It cannot be all, because halo 5820 formed just as early and has more clumps than usual. The rest is chance. Of halos that formed as early, two in ten have 6 or fewer clumps that turn faster than 15% of the speed at the edge, and 7% have 3 or fewer above a thousandth of the mass.

## Next to the Milky Way

| Quantity | This halo | There | Difference | Source |
|---|---|---|---|---|
| Mass, Milky Way | 1.15 × 10¹² suns | 1.02 × 10¹² to 1.38 × 10¹² suns | picked for it | [Callingham et al. 2019](https://arxiv.org/abs/1808.10456) |
| Mass, Milky Way | 1.15 × 10¹² suns | 9.40 × 10¹¹ to 1.28 × 10¹² suns | picked for it | [Cautun et al. 2020](https://arxiv.org/abs/1911.04557) |
| Concentration, published halos | 10.4 | 6.40 to 10.6 | 0.9σ | [Dutton & Macciò 2014](https://arxiv.org/abs/1402.7073) |
| Concentration, Milky Way | 10.4 | 8.90 to 13.5 | 0.3σ | [Callingham et al. 2019](https://arxiv.org/abs/1808.10456) |
| Concentration, Milky Way | 10.4 | 6.80 to 11.3 | 0.5σ | [Cautun et al. 2020](https://arxiv.org/abs/1911.04557) |
| Small clumps by speed, published halos | 6 | 7 to 14 | 1.0σ | [Wang et al. 2012](https://arxiv.org/abs/1203.4097) |
| Small clumps by mass, published halos | 3 | 5 to 12 | 1.7σ | [Boylan-Kolchin et al. 2010](https://arxiv.org/abs/0911.4484) |
| Small clumps of 20 particles or more, published halos | 206 | 200 to 294 | 0.8σ | [Springel et al. 2008](https://arxiv.org/abs/0809.0898) |
| Small clumps of 20 particles or more, published halos | 80 | 109 to 163 | 2.3σ | [Springel et al. 2008](https://arxiv.org/abs/0809.0898) |
| Rotation at the place of the Sun, Milky Way | 236 km/s | 217 to 241 km/s | 0.6σ | [Eilers et al. 2019](https://arxiv.org/abs/1810.09466) |
| Fall of the rotation with distance, Milky Way | −1.90 km/s per kpc | −2.17 to −1.23 km/s per kpc | 0.4σ | [Eilers et al. 2019](https://arxiv.org/abs/1810.09466) |
| Dark matter at the place of the Sun, Milky Way | 0.37 GeV/cm³ | 0.27 to 0.33 GeV/cm³ | 2.2σ | [Eilers et al. 2019](https://arxiv.org/abs/1810.09466) |
| Dark matter at the place of the Sun, Milky Way | 0.37 GeV/cm³ | 0.31 to 0.35 GeV/cm³ | 1.8σ | [Cautun et al. 2020](https://arxiv.org/abs/1911.04557) |
| Share of the satellites in the inner third, Milky Way | 0.30 | 0.37 to 0.47 | 1.6σ | [Tan et al. 2025](https://arxiv.org/abs/2509.12313) |

The mass does not test anything, because the halo was picked for it. Not all studies agree on that mass either. Two that use Gaia's third data release see the rotation fall faster beyond about 20 kpc. [Ou et al. 2024](https://arxiv.org/abs/2303.12838) find only 1.8 × 10¹¹ suns of dark matter and [Jiao et al. 2023](https://arxiv.org/abs/2309.00048) 2.1 × 10¹¹ suns in all. Ou et al. write themselves that so little does not fit globular clusters, dwarf galaxies and streams of stars.

Of the other twelve comparisons ten agree within 2σ, two are strained (2 to 3σ) and none is further off. The dark matter near the Sun is denser than Eilers et al. find but within the 0.3 to 0.6 GeV/cm³ of other studies ([de Salas & Widmark 2021](https://arxiv.org/abs/2012.11477)). The rows are not independent. The concentration, the rotation and the dark matter near the Sun all depend on how much mass sits in the inner part of the halo, and the small clumps are counted in four ways.

**The Milky Way's stars in this halo.** The halo has no stars, so its rotation cannot be compared directly. Therefore the measured disks, the bulge and the gas of the Milky Way ([Cautun et al. 2020](https://arxiv.org/abs/1911.04557)) are put into its middle. Their weight draws the dark matter in, by a formula from the same paper. At the place of the Sun everything then turns at 236 km/s. [Eilers et al. 2019](https://arxiv.org/abs/1810.09466) measured 229. Without the pull on the dark matter it would be 212. Over the whole curve from 5 to 25 kpc the difference is 3.0%. The measured curve is uncertain by 2 to 5% as a whole. So the stars and the gas of the Milky Way fit into this halo. This does not test the stars: Cautun et al. fitted their masses to the same curve, with a halo of about this mass.

**Galaxies around it.** The Milky Way has 220 ± 50 satellites ([Nadler et al. 2020](https://arxiv.org/abs/1912.03303)) or 265 (218 to 344) ([Tan et al. 2025](https://arxiv.org/abs/2509.12313)), counted from the known ones and the share of the sky that the surveys saw. The faintest of them sit in clumps that once weighed less than 3.2 × 10⁸ suns (95% sure, Nadler et al.). So every clump that was once heavier could hold a galaxy.

| Once heavier than (suns) | 320 million | 640 million | 1,600 million | 3,200 million | 9,600 million | 32,000 million |
|---|---|---|---|---|---|---|
| Within 300 kpc today, particles of 150 million suns | 0 | 0 | 0 | 0 | 0 | 0 |
| Within 300 kpc today, particles of 19 million suns | 19 | 15 | 8 | 3 | 0 | 0 |
| Within 300 kpc today, particles of 2.3 million suns | 64 | 38 | 18 | 10 | 3 | 1 |
| Dissolved in the halo, particles of 150 million suns | 19 | 19 | 19 | 19 | 10 | 5 |
| Dissolved in the halo, particles of 19 million suns | 122 | 84 | 33 | 19 | 9 | 5 |
| Dissolved in the halo, particles of 2.3 million suns | 126 | 66 | 25 | 14 | 6 | 4 |

In the finest version 64 clumps that could hold a galaxy are within 300 kpc today, and 126 have dissolved in the halo. That is fewer than the Milky Way has satellites, and it would be even if none had dissolved. An average halo would not have enough either. By the mean of 48 published ones (Garrison-Kimmel et al. 2014, Eq. 1), run with particles of 1.9 × 10⁵ suns, about 107 such clumps belong within the virial radius of 287 kpc, where this halo has 60. So the faintest satellites have to sit in clumps that were always lighter than 3.2 × 10⁸ suns, as Nadler et al. found as well. More particles keep more clumps alive. Of the clumps that were once above 1.6 × 10⁹ suns 37 fell into the second version and 39 into the finest, but only 8 and 18 are still within 300 kpc. So the numbers that are left are lower limits.

A clump of few particles loses them too easily, or too slowly. By the two conditions of [van den Bosch & Ogiya 2018](https://arxiv.org/abs/1801.05427) a clump can be trusted by itself as long as it has more than 80 times the fifth root of the number of particles that it came in with, and half of its mass lies beyond 6.9 softenings. In the finest version 10 of the 64 clumps meet both. The others are followed too roughly to say of a single one whether it would still be there.

Are they the same clumps with more particles? In both versions every particle has a place in the same start, so the clumps of one can be looked for in the other. The table gives the middle one and, in brackets, the range of two of three.

| Clumps with particles of 19 million suns, within 300 kpc | How many | Found with 2.3 million suns too | Mass there over here | Highest speed there over here | Distance between the two places (kpc) |
|---|---|---|---|---|---|
| At least 50 particles (9.4 × 10⁸ suns) | 9 | 7 | 1.02 (0.99 to 1.17) | 1.10 (1.04 to 1.16) | 25 (17 to 93) |
| At least 100 particles (1.9 × 10⁹ suns) | 1 | 1 | 0.99 (0.99 to 0.99) | 1.00 (1.00 to 1.00) | 109 (109 to 109) |
| At least 200 particles (3.8 × 10⁹ suns) | 0 | 0 | – | – | – |

Most of them are. Seven of the nine clumps with at least 50 particles are there again. They are as heavy as before and turn about 10% faster, because their middle is less blurred. They sit tens of kpc from their old places, because a small shift early on adds up over several orbits. So the clumps are right as a group, but the place of a single one is not.

This run has no galaxy in it, and its disk would tear at every clump that passes through. In two published halos that were run with and without gas and stars, 16% of the clumps within 25 kpc are left, 33% from 25 to 50, 56% from 50 to 100 and 72% from 100 to 300 kpc ([Garrison-Kimmel et al. 2017](https://arxiv.org/abs/1701.03792), Table 1). The same losses would leave about 41 of the 64 here. [Runs of this halo with a galaxy](SATELLITES.md#what-the-galaxy-does-to-the-halo) came later the same day. In five pairs of them 54% of the clumps within 100 kpc are left and 77% within 300 kpc.

| Of those between 10 and 300 kpc, closer than | 50 kpc | 100 kpc | 150 kpc | 200 kpc |
|---|---|---|---|---|
| This halo | 11% | 30% | 42% | 62% |
| This halo after the losses to a galaxy in it | 5% | 22% | 35% | 58% |
| Satellites of the Milky Way (Tan et al. 2025) | 19% (14–23) | 42% (37–47) | 61% (57–65) | 76% (73–79) |

The clumps sit further out than the satellites of the Milky Way. 30% of them are within 100 of 300 kpc, and 42% (37–47%) of the satellites are. With the losses to a galaxy it would be 22%. Clumps of few particles dissolve too soon, and most of all near the middle, so a run with more of them would have more there. Whether that closes the gap is open.

## What fell in

| Came in (billion years ago) | Largest mass it ever had (suns) | Share of the halo's mass then | Dissolved (billion years ago) |
|---|---|---|---|
| 7.9 | 1.0 × 10¹¹ | 10% | 5.2 |
| 9.8 | 3.4 × 10¹⁰ | 6% | 7.7 |
| 11.8 | 4.0 × 10¹⁰ | 14% | 11.1 |
| 12.0 | 3.8 × 10¹⁰ | 24% | 11.3 |
| 12.3 | 1.6 × 10¹⁰ | 21% | 11.8 |
| 13.0 | 7.6 × 10⁹ | 38% | 13.0 |

The last clump with at least a tenth of the halo's mass came in 7.9 billion years ago and had dissolved 5.2 billion years ago. The others came much earlier. In the Milky Way old stars tell of a collision about 10 billion years ago with a galaxy whose mass was about a quarter of its own ([Helmi et al. 2018](https://arxiv.org/abs/1806.06038)). This halo took in such a clump too, 24% as heavy as itself, 12.0 billion years ago. But none of these clumps stands for a known one.

## What is still missing

- **Gas and stars.** Gas has to cool, sink to the middle and form stars, and supernovae have to blow some of it out again. A published run of one such galaxy took 720,000 processor hours ([Wetzel et al. 2016](https://arxiv.org/abs/1602.05957)). This halo took 8.
- **Our neighborhood.** The start was drawn at random. Andromeda, as heavy as the Milky Way and 2.5 million light-years away, is missing, and so is the Large Magellanic Cloud, a heavy satellite that is falling in right now.
- **The Sun, its planets and the Moon.** The smallest distance that counts in this run is 2,123 light-years. From there to the width of the Moon is a factor of 5.8 trillion, where the box left 2.8 quadrillion.

## Limits

- **Gravity alone.** There is no gas, no star and no light in this run. What it says about the Milky Way rests on putting the measured stars into the finished halo.
- **Too many clumps near the middle for a real galaxy.** The disk of a galaxy tears clumps up that fly through it, and this run has none. The number that would be left is taken from two published halos.
- **Some clumps dissolve only because they have too few particles.** [van den Bosch & Ogiya 2018](https://arxiv.org/abs/1801.05427) hold this for the cause of most such losses in simulations. The three levels of detail show how much it matters here.
- **One halo, picked to be calm.** Halos of the same mass differ from each other. Its mass, its early growth and its dense middle were picked or follow from the choice, so they do not test anything.
- **The small waves are one draw of chance.** With other random numbers the small clumps would be others, in other places.
- **One kind of particle.** Ordinary matter falls together with dark matter from the start. Neutrinos and radiation do not clump, and radiation does not count in the expansion of space.
- **Nothing here is a known object.** No clump stands for a known satellite, and no merger for one that the Milky Way went through.
- **Made on Linux.** All runs behind this page come from there. On Windows the tests and the replay of the stored record pass, and the runs were not made again.

## What would come next

1. **Stars for the clumps, and the pull of a growing disk.** Done the same day: [small galaxies in the halo](SATELLITES.md). The plan was this. Published rules give every clump the stars that fit its history ([Behroozi et al. 2019](https://arxiv.org/abs/1806.07893), [Moster et al. 2018](https://arxiv.org/abs/1705.05373)). With the pull of the Milky Way's disk added to the run, it could be counted which clumps survive and shine, and compared with the known satellites. It would also show whether the galaxy in the middle comes out as heavy as the Milky Way's. This needs no new data.
2. **Gas, stars and supernovae.** This waits for the work on the pressure of cold gas in [the roadmap](ROADMAP.md).
3. **A start that holds our real neighborhood,** with Andromeda and the Large Magellanic Cloud. This needs a catalogue of galaxies or the starting fields that others have published.

## Reproduce

The run needs the particles of [the run to today](TODAY.md#reproduce) and then takes about 8 hours with four processor cores. [REPRODUCE.md](REPRODUCE.md#run-one-halo-again-in-fine-detail) has the commands, with the build of RAMSES. From `UniverseSim`, with the packages of [requirements-field.txt](requirements-field.txt):

    python -m validation.milky_way_check --replay            # compare the stored runs once more, no library needed
    python -m validation.milky_way_view                      # rebuild the page and its files from the record

[verify_release](validation/verify_release.py) does the same as `--replay`. The code:

| File | What it does |
|---|---|
| [validation/zoom.py](validation/zoom.py) | The start: the waves of the box, shorter ones, and lighter particles where they are wanted |
| [validation/tree.py](validation/tree.py), [tree.cpp](validation/tree.cpp) | Gravity and the steps |
| [validation/clumps.py](validation/clumps.py), [clumps.cpp](validation/clumps.cpp) | Finds the small clumps in a halo |
| [validation/milky_way.py](validation/milky_way.py) | Picks the halo, follows it through time and measures it |
| [validation/milky_way_sky.py](validation/milky_way_sky.py) | Published formulas and what is measured for the Milky Way |
| [validation/milky_way_check.py](validation/milky_way_check.py) | Runs everything and compares it |
| [validation/ramses/zoom.py](validation/ramses/zoom.py) | The same start for RAMSES |
| [validation/rockstar.py](validation/rockstar.py) | Builds and asks Rockstar |
| [validation/gizmo.py](validation/gizmo.py) | Builds GIZMO and lets it carry on a start of ours |
| [validation/milky_way_view.py](validation/milky_way_view.py) | [The page](runs/MilkyWay.html) and [its data files](runs/milky_way/README.md) |
| [tests/test_milky_way.py](tests/test_milky_way.py) | Tests with known answers, and checks of the stored record |

## Sources

- How much detail is enough: [Power et al. 2003](https://doi.org/10.1046/j.1365-8711.2003.05925.x), [Navarro et al. 2010](https://doi.org/10.1111/j.1365-2966.2009.15878.x). Lost clumps: [van den Bosch & Ogiya 2018](https://doi.org/10.1093/mnras/sty084), [Garrison-Kimmel et al. 2017](https://doi.org/10.1093/mnras/stx1710).
- Growth of halos: [Fakhouri et al. 2010](https://doi.org/10.1111/j.1365-2966.2010.16859.x), [Correa et al. 2015](https://doi.org/10.1093/mnras/stv689). Their profiles: [Dutton & Macciò 2014](https://doi.org/10.1093/mnras/stu742).
- Small clumps: [Wang et al. 2012](https://doi.org/10.1111/j.1365-2966.2012.21357.x), [Boylan-Kolchin et al. 2010](https://doi.org/10.1111/j.1365-2966.2010.16774.x), [Springel et al. 2008](https://doi.org/10.1111/j.1365-2966.2008.14066.x).
- Mass of the Milky Way, its stars and its gas: [Callingham et al. 2019](https://doi.org/10.1093/mnras/stz365), [Cautun et al. 2020](https://doi.org/10.1093/mnras/staa1017). Its rotation: [Eilers et al. 2019](https://doi.org/10.3847/1538-4357/aaf648). A much lighter Milky Way: [Ou et al. 2024](https://arxiv.org/abs/2303.12838), [Jiao et al. 2023](https://arxiv.org/abs/2309.00048). Its old collision: [Helmi et al. 2018](https://arxiv.org/abs/1806.06038). Dark matter near the Sun: [de Salas & Widmark 2021](https://doi.org/10.1088/1361-6633/ac24e7).
- Satellites of the Milky Way: [Nadler et al. 2020](https://doi.org/10.3847/1538-4357/ab846a), [Tan et al. 2025](https://arxiv.org/abs/2509.12313).
- Why halos differ in them: [Mao et al. 2015](https://doi.org/10.1088/0004-637X/810/1/21), [Giocoli et al. 2008](https://doi.org/10.1111/j.1365-2966.2008.13182.x), [Gao et al. 2011](https://doi.org/10.1111/j.1365-2966.2010.17601.x), [Ishiyama et al. 2009](https://doi.org/10.1088/0004-637X/696/2/2115), [Garrison-Kimmel et al. 2014](https://doi.org/10.1093/mnras/stt2377).
- Rockstar: [Behroozi et al. 2013](https://doi.org/10.1088/0004-637X/762/2/109). RAMSES: [Teyssier 2002](https://doi.org/10.1051/0004-6361:20011817). GIZMO: [Hopkins 2015](https://doi.org/10.1093/mnras/stv195), and GADGET, from which its gravity descends: [Springel 2005](https://doi.org/10.1111/j.1365-2966.2005.09655.x).

They were read in their arXiv versions. Of Helmi et al. 2018, Ou et al. 2024 and Jiao et al. 2023 only the abstracts were read.
