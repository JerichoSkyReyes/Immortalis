# Does helium run out abruptly?

[See it drawn](runs/EarlyUniverse.html#fit) · [Plain-language guide](../GUIDE.md#the-ultraviolet-background) · [Measured light](runs/early_universe/helium_light_measured.csv) · [The same in the model](runs/early_universe/helium_light.csv) · [The published way, tested](runs/early_universe/helium_reading.csv) · [Record](runs/helium_spectra_check.json)

[HELIUM_END.md](HELIUM_END.md) left one question. In the model the helium runs out gradually: 30% of it still has an electron at z = 3.16 and 9% at z = 2.88. Gaikwad et al. 2025 find 60% (42–72%) and 2% (1–8%), a much sharper end. But nobody sees this helium directly. Hubble sees how much of a quasar's light it takes, and a model turns that into a share of helium. So either this project's model is off, or that step is. Since 29 December 2026 [validation/helium_spectra_check.py](validation/helium_spectra_check.py) tests both. It draws the spectra that Hubble would take through this project's box of quasar bubbles and lays them beside every measured one, with no share of helium in between. And it gives mock spectra, whose helium is known, to a stand-in for the study's model. The results are recorded in [runs/helium_spectra_check.json](runs/helium_spectra_check.json).

> **Update, 31 December 2026.** [FRONT_HEAT.md](FRONT_HEAT.md) calculates the heat that is assumed here, 20,000 K behind the edges of ionized regions, from the light at those edges. It gives 18,100–20,700 K until half of space is ionized and 24,500 K near the end. Nothing else in this fit moves, and the measurements would still like about a third less.

**In short.** It is mostly that step. At z = 3.16 a spectrum is dark as soon as 3% of the helium has an electron, and it looks the same when all of it has. So what a model reads from a dark spectrum depends on the light and the gas that it assumes. The study's light comes from many steady sources. With few bright quasars and bubbles around them, the same spectra mean 33% (26–39%) at z = 3.16 instead of 60%, and that is where the model was. A stand-in for the study's kind of model reads 48% or 63% from the measured spectra, but up to 48% or 65% also from mock spectra with 30% left. One gradual history suits the spectra at all seven redshifts as well as chance allows (χ² 11.7 for 14 numbers).

At z = 2.88 both ways of reading find little, 2–4%, and there the model did have too much. With the spectra themselves in the fit, 7% is left there instead of 9%. That is still 2σ more than those 28 steps alone would like. 121 points now fit with χ² 99.7 and eleven parameters. The last helium goes at z = 2.63 (2.62 before, 2.46–2.79 in 23 versions) and the last neutral hydrogen at z = 5.19, as before. On the way a mistake in the boxes of HELIUM_END.md was put right: they lacked the light that helium gives off when it recombines.

## What Hubble sees

Helium with one electron absorbs light of 304 Å. Worseck et al. 2016 and 2019 measure how much of it is gone, in steps of 0.04 in redshift along the light of 24 quasars. Of their 202 steps, 185 lie in the seven redshift bins that Gaikwad et al. 2025 use. An optical depth of 5 means that 0.7% of the light is left. Fainter light is lost in the noise of most spectra.

| z | 2.60 | 2.70 | 2.78 | 2.88 | 3.16 | 3.42 | 3.60 |
|---|---|---|---|---|---|---|---|
| Steps (quasars) | 11 (4) | 24 (13) | 28 (15) | 28 (13) | 42 (13) | 23 (9) | 29 (6) |
| Median optical depth | 1.4 | 1.9 | 2.2 | 2.5 | 5.2 | 5.2 | 4.8 |
| Middle two thirds | 1.2–1.7 | 1.7–2.5 | 1.7–3.5 | 1.9–3.6 | 3.3–5.6 | 4.7–5.5 | 4.5–5.3 |
| Steps without any light | 0% | 4% | 7% | 0% | 57% | 74% | 93% |
| **Helium that is enough to hide the light** | **4.2%** | **3.9%** | **3.6%** | **3.5%** | **2.7%** | **2.1%** | **1.8%** |

The last row is why the question is hard. It gives how much helium is enough to hide the light if the light that ionizes it is even: with that share of the helium, half of the steps have an optical depth of 5. At z = 3.16 it is 2.7%. **A dark step looks the same with 3% of the helium and with all of it.** What tells the two apart is only how dark and bright steps mix, and that depends on where the ionizing light comes from and how warm the gas is.

## How the study reads the spectra, and what is different here

| | Gaikwad et al. 2025 | This check |
|---|---|---|
| Light | All halos above 10¹¹ solar masses shine all the time | The few quasars that are on at the moment, for 50 million years each |
| Helium | In balance with the light of its place. All of it waits where one atom would wait longer than the Hubble time for a photon | Remembers its past. Outside the bubbles it waits. Inside, it recombines after its quasar has gone out |
| Free in each bin | The mean rate and the mean free path | Nothing. One history for all bins |
| Test | Anderson-Darling test between the measured depths and mock ones | Likelihood of every measured depth |

The authors name both simplifications. They expect steady quasars to matter little, and plan to study quasars that switch on and off. Gas out of balance could matter at z > 3, they write, but a test of theirs hardly changes the depths.

**The mock spectra** come from [helium_spectra.py](validation/helium_spectra.py).

- 400 lines, each 200 comoving Mpc long, cross four boxes of quasar bubbles 400 Mpc wide. Every 4 Mpc a line keeps the light of all quasars at every step of the box.
- Where no light has been yet, all helium outside the bubbles waits and the line is dark. Behind the edge of a bubble the helium fades as in a slab under steady light. Then recombination makes new helium with one electron, and in the dark after a quasar it adds up.
- The gas between the points of the box comes from the matter power spectrum of CAMB, with the densities of Miralda-Escudé et al. 2000 and the temperature that the model has in the bubbles. Each step of 0.025 Mpc absorbs at its own speed.
- One number was tuned beforehand. In linear theory gas moves too fast at small scales. With 0.45 of those speeds, the mock depths in even light are those of the simulation of Worseck et al. 2019 within 12% at z = 2.6–3.6 (a test).
- Each mock step gets the noise of the measured one it stands for, and becomes a lower limit where the light is lost in it.

[helium_depths.py](validation/helium_depths.py) holds the 202 measured depths and the noise.

## What the spectra allow

The quasars of the last fit were given 0.25 to 2.2 times their light, in ten sets of boxes: four boxes for each strength, and eight for z > 3, where most of the helium is left and chance matters more. This is what Hubble would see in them, and what it did see:

| Light of the quasars over that of the last fit | 0.25 | 0.35 | 0.5 | 0.65 | 0.8 | 1 | 1.2 | 1.45 | 1.75 | 2.2 | Measured |
|---|---|---|---|---|---|---|---|---|---|---|---|
| z = 3.16: helium left, share of space | 69% | 62% | 51% | 45% | 39% | 30% | 24% | 18% | 12% | 8.9% |  |
| **Steps without any light** | **79%** | **77%** | **68%** | **65%** | **60%** | **50%** | **40%** | **30%** | **21%** | **15%** | **57%** |
| Chance of a worse match of all depths | < 1% | < 1% | 1% | 6% | 33% | 94% | 19% | 1% | < 1% | < 1% |  |
| z = 2.88: helium left, share of space | 54% | 43% | 30% | 22% | 17% | 9.0% | 5.1% | 2.6% | 1.3% | 0.5% |  |
| **Steps without any light** | **75%** | **65%** | **53%** | **40%** | **31%** | **16%** | **7%** | **3%** | **2%** | **0%** | **0%** |
| Chance of a worse match of all depths | < 1% | < 1% | < 1% | < 1% | < 1% | 8% | 97% | 5% | < 1% | < 1% |  |

The boxes with the light of the last fit or a little more look like the measured spectra at both redshifts. At z = 3.16 more than half of the steps are dark, and at z = 2.88 none is. That looks abrupt, but the helium needs no jump for it. Inside the bubbles, places with weak light are dark too, although only a few percent of their helium has an electron. (In one box at z = 3.16, a third of the steps that lie wholly inside bubbles are dark. This was a side calculation and is not in the record.) So more steps are dark than helium is left. When the bubbles meet, the light of more quasars reaches every place, and the dark steps soon go. With half of the helium left at z = 3.16, 68% of the steps would be dark, and with 62% left 77%. Hubble finds 57%.

In each set of boxes the light inside the bubbles was also made 0.6 to 1.7 times as strong. For each bin that gives a likelihood of the measured depths for every share of helium. Neighboring steps of one quasar resemble each other, so the steps count for 61–89% of their number.

| z | 2.60 | 2.70 | 2.78 | 2.88 | 3.16 | 3.42 | 3.60 |
|---|---|---|---|---|---|---|---|
| **Allowed, with the light that the boxes' quasars give** | **0.3% (0.3–0.4)** | **1.2% (0.7–1.9)** | **2.4% (1.6–3.8)** | **3.6% (2.5–5.3)** | **33% (26–39)** | **56% (44–72)** | **72% (62–81)** |
| Allowed at 95% | 0.2–0.4% | 0.4–2.9% | 1.0–5.3% | 1.7–7.2% | 21–46% | > 34% | > 49% |
| The same as shares of space | 0.4% (0.4–0.5) | 1.3% (0.9–2.1) | 2.7% (1.9–4.2) | 4.0% (2.9–5.6) | 33% (26–41) | 57% (45–74) | 73% (62–83) |
| Allowed, with any strength of the light | < 0.3% | 0.5% (0.4–0.5) | 3.2% (0.9–10) | 1.5% (0.8–2.8) | 20% (15–49) | > 34% | > 53% |
| Read by Gaikwad et al. 2025, share of space | 0.9% (0.3–2.6) | 1.5% (0.6–3.8) | 2.2% (0.8–6.6) | 2.3% (1.0–7.8) | 60% (42–72) | > 67% | > 67% |
| Last fit | 0.4% | 1.3% | 3.6% | 8.7% | 30% | 51% | 63% |
| New fit | 0.4% | 0.9% | 2.6% | 7.0% | 28% | 49% | 61% |

The first row takes the light inside the bubbles as the quasars of the boxes give it. In the fourth it may be weaker or stronger, and then the spectra allow more. Two counts of the same helium are given. The solver counts atoms, as in all earlier reports and on the page. The study gives a share of space.

**At z = 3.16 the spectra mean about half of what the study reads.** The 42 steps allow 26–39% (26–41% of space), around the 30% that the last fit had. With any strength of the light it is 15–49%. The study's 60% of space is a worse match either way: 2 ln(best / likelihood) is 12.5 there, or 3.5σ, and with any strength of the light 6.2, or 2.5σ.

**At z = 2.88 both readings find little.** The spectra want 3.6% (2.5–5.3%), and with any strength of the light 1.5% (0.8–2.8%). The study finds 2.3% (1.0–7.8%). The last fit had 9% there, 2.2σ too much.

So helium does run out fast, but from about a third and not from 60%. The model can follow that. With one number for all bins, the light of its quasars, the best value is 1.10 (1.05–1.16) times that of the last fit. Then 2 ln(best / likelihood) adds up to 11.7 for 14 numbers, where about 13 is expected. The largest pull is that of z = 2.88, 2.0σ. Among seven bins one that large turns up by chance in three of ten cases.

**How the gas is read moves the share a little.** With sharp edges of the bubbles the shares at z = 3.16 and 2.88 are 42% (35–50%) and 5.6% (3.8–7.7%). With helium in balance with the light of the moment, as in the study, they are 38% (32–45%) and 4.6% (3.2–6.3%). The study's 60% is then 2.3σ and 2.4σ off, and with any strength of the light 2.0σ and 1.9σ. The boxes of the new fit below, read with the study's rules for the gas, have 35% of space left at z = 3.16 and still look like the measured spectra there (a worse match turns up in 56% of the tries). At z = 2.78 and 2.88 they are too dark then (1% and less than 0.1%). In steady light the choices matter far more, as the next section shows.

**The likelihood was tested on mock depths**, 200 sets from each of two models of the scan. Two numbers are free in each bin, so 2 ln(best / likelihood) of the right model should be 2 on average, and below 2.3 in 68% of the sets. It is 1.3–2.3 on average in the seven bins, and below 2.3 in 60–83% of the sets.

## The study's kind of model, with answers that are known

[steady_light.py](validation/steady_light.py) is a stand-in for the study's model, **not their code**. In a box as wide as theirs, 160 Mpc/h, halos above 10¹¹ solar masses shine steadily, each in proportion to its mass to the power 1.41. Light fades along a path that depends on the density of the gas and is longer in strong light. The gas is as warm as Gaikwad et al. 2021 measure it, cold (6000 K) where the light is weak, and in balance. For 49 mean rates and 11 paths in each bin, their Anderson-Darling test compares the depths with 60 mock sets. As in the study, models with a median chance of 0.32 or more make up the 1σ range.

Their paper prints a path that is longer in dense gas (Δ^1.5). Their earlier paper on hydrogen has a shorter one there (Δ^−1). So the stand-in reads all depths twice, with Δ^1.5 as printed and with Δ^−1.5.

| z | 2.60 | 2.70 | 2.78 | 2.88 | 3.16 | 3.42 | 3.60 |
|---|---|---|---|---|---|---|---|
| Measured spectra, read by the study | 0.9% (0.3–2.6) | 1.5% (0.6–3.8) | 2.2% (0.8–6.6) | 2.3% (1.0–7.8) | 60% (42–72) | > 67% | > 67% |
| Measured spectra, read by the stand-in, paths as printed | 0.8% (0.8–0.8) | 1.2% (1.2–1.2) | 1.5% (1.3–18) | 1.6% (1.6–43) | 63% (2.8–71) | 19% (3.3–91) | 86% (3.8–91) |
| The same, paths shorter in dense gas | 0.5% (0.4–5.2) | 1.6% (0.7–1.7) | 3.8% (1.6–31) | 3.9% (1.5–32) | 48% (4.9–53) | 15% (2.6–87) | 82% (2.2–88) |
| **Mock spectra: true share in the boxes** | **0.5%** | **1.0%** | **3.3%** | **8.3%** | **30%** | **51%** | **62%** |
| **Mock spectra, read by the stand-in, paths as printed** | **0.9% (0.8–1.0)** | **1.1% (1.1–1.2)** | **1.5% (1.3–5.9)** | **3.8% (1.9–40)** | **50% (13–65)** | **48% (23–70)** | **58% (26–75)** |
| **The same, paths shorter in dense gas** | **0.6% (0.5–1.4)** | **2.1% (0.8–19)** | **8.3% (2.0–21)** | **6.8% (3.3–22)** | **24% (7.6–48)** | **16% (5.9–56)** | **27% (4.2–55)** |
| Tries whose 1σ range holds the truth, as printed and shorter | 0%, 69% | 25%, 83% | 60%, 75% | 81%, 96% | 100%, 98% | 100%, 100% | 100%, 98% |

**From the measured spectra the stand-in reads what the study does.** With the printed paths it has 63% left at z = 3.16 and 1.2–1.6% at z = 2.70–2.88, the study 60% and 1.5–2.3%. With the other sign it has 48% at z = 3.16.

**From mock spectra with 30% left it often reads the same.** The mock depths come from the four boxes of the new fit below, 48 sets with the numbers and the noise of the measured ones. At z = 3.16 two thirds of the readings lie between 13 and 65% with the printed paths, and between 8 and 48% with the other sign. With the printed paths 19 of the 48 sets are read as at least the 63% of the measured ones. So a reading of 60% does not show that 60% is left.

**Its own error bars say so too.** For the measured spectra the 1σ range at z = 3.16 goes from 3 to 71% with the printed paths and from 5 to 53% with the other sign. A dark step fits little helium in weak light as well as much helium in none. The study's range is narrower, 42–72%. Why it is cannot be told without its code.

At z = 2.60–2.88, where the spectra show light, most mock sets are read as a few percent, as they should be. But one try in six gives a fifth or more at z = 2.78 and 2.88 with the shorter paths. With the printed paths no model reaches the 1σ range at z = 2.60 and 2.70 (chances of 29% and 20%), and with the shorter ones some do in every bin. If the gas in weak light is not cold but as warm as the rest, the stand-in with the shorter paths reads 35% from the measured spectra at z = 3.16, and 40% (30–44%) from the mock ones. So in steady light the best share for the same spectra moves between 35 and 63% with choices about the gas.

Which way of reading comes closer to the truth depends on the sources and the gas. Quasars are few and bright, and they switch on and off. In that the boxes are closer to what is seen. The study's gas comes from a simulation, and that of the boxes is drawn from a distribution. In that the study is closer.

## What was put right in the boxes

HELIUM_END.md noted that its boxes ended a little later than the solver that used their paths, at z = 2.56–2.60 against 2.62. There were three reasons.

- **The boxes lacked light.** When helium catches an electron again, a third of the time it gives off a photon that can ionize another atom. The solver counted that light, the boxes did not. It adds 14% to the quasars' photons at z = 4 and 3% at z = 2.9.
- **Their quasars were too faint.** A few bright ones give most of the light, so chance matters. And those that are on at a moment had been drawn up to 50 million years earlier, when there were fewer. The boxes had 6–10% too little light. Now the quasars of a box together give off exactly the photons of the model at every step.
- **The solver counts atoms, and the boxes gave shares of space.** Dense gas takes more photons, so the gas that still waits is a little denser than average, by 3% when 30% of space waits and by about 20% when 1% does.

With all three put right, the four boxes of the new fit end at z = 2.64–2.67 and the solver at 2.63. The distances that light travels before it meets helium hardly change, so the results of HELIUM_END.md stand.

## The new fit

The data are the 116 points of HELIUM_END.md, but the nine helium rates of Worseck et al. 2019 are replaced by their spectra, as two numbers for each of the seven bins: one for the helium that still waits, one for the light in the bubbles. That makes 121 points. The eleven free numbers are the same.

| Parameter | Best fit | 68% range | Last fit |
|---|---|---|---|
| Escape fraction of galaxies at z = 6 | 0.150 | 0.140–0.160 | 0.151 (0.141–0.162) |
| Its evolution κ | 1.80 | 1.60–1.99 | 1.77 (1.55–1.94) |
| Share of quasar light that escapes, s_q | 0.38 | 0.34–0.44 | 0.38 (0.33–0.44) |
| Quasar index α, 13.6 to 54.4 eV | 1.10 | 1.00–1.20 | 1.12 (1.02–1.23) |
| Light at 2 keV over that at 13.6 eV, log10 | −3.44 | −3.50 to −3.38 | −3.46 (−3.51 to −3.39) |

Both starting points end at the same fit (χ² 99.65 and 99.66). The 14 numbers from the spectra add 11.9 to χ². The other 107 points give 87.7, and gave 86.1 in the last fit. The eleven numbers hardly move, because the rates that others worked out from the same spectra had said nearly the same.

| | Helium done at z | Left at z = 3.16 and 2.88 | Photons per helium atom | Hottest gas (K) | Last neutral hydrogen at z |
|---|---|---|---|---|---|
| Last fit | 2.62 | 30%, 9% | 2.7 | 14,030 | 5.19 |
| **New fit** | **2.63** | **28%, 7%** | **2.7** | **14,120** | **5.19** |

This is how the spectra look in four boxes of the new fit, beside the measured ones:

| z | 2.60 | 2.70 | 2.78 | 2.88 | 3.16 | 3.42 | 3.60 |
|---|---|---|---|---|---|---|---|
| Median optical depth, measured | 1.43 | 1.94 | 2.21 | 2.54 | 5.21 | 5.24 | 4.80 |
| In the boxes of the fit (spread of a set) | 1.56 (0.15) | 1.86 (0.14) | 2.29 (0.19) | 2.92 (0.27) | 5.00 (0.30) | 5.17 (0.10) | 4.77 (0.05) |
| Middle two thirds, measured | 1.2–1.7 | 1.7–2.5 | 1.7–3.5 | 1.9–3.6 | 3.3–5.6 | 4.7–5.5 | 4.5–5.3 |
| In the boxes | 1.2–2.0 | 1.4–2.5 | 1.6–3.3 | 2.0–4.2 | 3.2–5.6 | 4.7–5.5 | 4.5–5.3 |
| Steps without any light, measured | 0% | 4% | 7% | 0% | 57% | 74% | 93% |
| In the boxes | 0% | 2% | 6% | 15% | 48% | 73% | 77% |
| **Chance of a worse match** | **38%** | **22%** | **70%** | **14%** | **76%** | **97%** | **41%** |

The last row is the share of mock sets that lie farther from the average than the measured set does (Anderson-Darling). No bin stands out. What is missing at z = 2.88 are dark steps: 15% of the mock ones there show no light, and none of the 28 measured ones. In 2% of the mock sets none is dark.

**What is left of the question.** At z = 2.88 the fit keeps 7%, 2.1σ more than the 28 steps there would like. Among seven bins one pull that large turns up by chance in a fifth of all cases. The data that are not about helium pull the other way: without the spectra the fit would have 18% there. To end the helium in time, quasars need a harder spectrum than measured, with an index of 1.10 where 1.62 ± 0.19 is measured (2.7σ, where the last fit had 2.6σ).

## How it could change

Each row is one fit with one choice changed, at the resolution of the fits.

| Version | Helium done at z | Left at z = 3.16 and 2.88 | Hottest gas (K) | Index α | χ² (points, free) | Of it from the spectra |
|---|---|---|---|---|---|---|
| **Best fit** | **2.65** | **27%, 6%** | **13,900** | **1.10** | **99.7 (121, 11)** | **11.9** |
| No helium data | 2.46 | 41%, 18% | 13,980 | 1.30 | 81.9 (107, 11) | – |
| Spectra beyond z = 2.82 alone | 2.64 | 28%, 6% | 13,900 | 1.11 | 95.2 (115, 11) | 7.8 |
| Spectra below z = 2.82 alone | 2.64 | 28%, 7% | 13,920 | 1.12 | 91.9 (113, 11) | 4.9 |
| Every step counted in full | 2.65 | 27%, 6% | 13,900 | 1.10 | 103.0 (121, 11) | 15.0 |
| Bubbles with sharp edges | 2.61 | 30%, 8% | 14,000 | 1.14 | 101.4 (121, 11) | 15.3 |
| Helium in balance with the light of the moment | 2.63 | 29%, 7% | 13,950 | 1.12 | 99.4 (121, 11) | 12.7 |
| Quasars shine for 10 million years | 2.71 | 24%, 4% | 13,900 | 1.10 | 96.9 (121, 11) | 8.5 |
| Quasars shine for 150 million years | 2.60 | 30%, 9% | 14,030 | 1.08 | 103.0 (121, 11) | 14.9 |
| Quasars placed anywhere | 2.68 | 26%, 4% | 13,990 | 1.07 | 98.3 (121, 11) | 9.6 |
| A quarter as many, 4 times as bright | 2.60 | 29%, 8% | 13,960 | 1.13 | 102.3 (121, 11) | 15.4 |
| Bubbles keep light up to 100 eV, not 150 | 2.79 | 21%, 2% | 13,940 | 1.09 | 99.8 (121, 11) | 9.6 |
| Bubbles keep light up to 300 eV | 2.59 | 30%, 9% | 14,290 | 1.11 | 99.8 (121, 11) | 13.0 |
| One power law from 54.4 eV to 1 keV | 2.68 | 26%, 5% | 14,480 | 1.17 | 99.5 (121, 11) | 11.0 |
| One power law from 54.4 eV to 2 keV | 2.69 | 25%, 5% | 14,930 | 1.20 | 106.2 (121, 11) | 10.8 |
| X-rays that rise toward low energy, Laor et al. 1997 | 2.67 | 26%, 5% | 14,330 | 1.15 | 101.3 (121, 11) | 11.2 |
| X-ray light left free | 2.65 | 27%, 6% | 14,040 | 1.11 | 98.4 (121, 11) | 11.8 |
| Quasars counted to M1450 = −18 | 2.67 | 21%, 4% | 13,610 | 1.27 | 101.3 (121, 11) | 15.9 |
| Quasar counts of Shen et al. 2020 | 2.64 | 30%, 8% | 14,120 | 0.76 | 120.6 (121, 11) | 14.0 |
| Temperatures of Hiss et al. 2018 below z = 4 | 2.71 | 23%, 3% | 17,210 | 1.28 | 106.0 (119, 11) | 10.0 |
| Temperatures of Walther et al. 2019 below z = 4 | 2.60 | 29%, 8% | 11,160 | 0.88 | 124.2 (122, 11) | 13.2 |
| No temperatures below z = 4 | 2.67 | 26%, 5% | 14,920 | 1.16 | 95.6 (111, 11) | 11.2 |
| Heat of the passing light free: 14,790 K | 2.66 | 26%, 5% | 14,000 | 1.09 | 93.4 (121, 12) | 11.4 |

1. **The end stays put.** In every version that uses the spectra helium is done between z = 2.59 and 2.79. Without them the other data would have it at z = 2.46, with 41% left at z = 3.16.
2. **Both halves of the spectra say the same.** The steps beyond z = 2.82 alone give an end at z = 2.64, and those below it alone too.
3. **What the bubbles keep moves the end most**, as before: 100 eV instead of 150 brings it to z = 2.79. More light then goes on to the helium outside, so only 2% is left at z = 2.88. The spectra like that a little better (9.6 of χ² against 11.9), and the other data a little less.
4. **Quasars that shine for a shorter time or are placed anywhere** fit the spectra better too (8.5 and 9.6). Their bubbles are smaller and more even. The spectra cannot tell these versions apart.
5. **The heat of hydrogen's passing light is still open.** The fit assumes 20,000 K and would prefer 14,790 K, 2.5σ less.

## Against data that were not fitted

| Check | Last fit | New fit |
|---|---|---|
| Helium left at z = 2.60–3.16 as Gaikwad et al. 2025 read it (5) | χ² 5.2 | 5.3 |
| Helium rates, Makan et al. 2022 (5) | χ² 6.9 | 5.9 |
| Helium rates, Gaikwad et al. 2025 (5) | χ² 3.5 | 5.6 |
| Their two upper limits at z = 3.42 and 3.60, 0.29 and 0.30 (last fit: 0.29 and 0.30) | 0.96 and 0.79, too high | 1.12 and 0.90, too high |
| Helium rates, Worseck et al. 2019 (6), from the same spectra | χ² 3.2, fitted | 4.6 |
| Path of light at 54.4 eV at z = 3.16, Gaikwad et al. 2025: 5.2 (+4.3, −2.2) Mpc/h | 13.4 (+1.9σ) | 14.9 (+2.2σ) |
| The same at z = 2.60–2.88 (4) | χ² 0.5 | 1.0 |
| Temperatures, Hiss et al. 2018 (8) | 0.84 times, χ² 41.9 | 0.84 times, 40.3 |
| Temperatures, Walther et al. 2019 (16) | 1.28 times, χ² 98.1 | 1.29 times, 97.1 |
| Neutral hydrogen at z = 5.6, Spina et al. 2024: 19 ± 7% | 4.5% | 4.5% |

Taken at face value, the study's shares of helium do not contradict the fit. Four of the five lie within 1σ, and its 60% at z = 3.16 lies 1.8σ above the fit's 28%. Each bin alone says little, so its errors are wide.

What still disagrees are the study's two upper limits on the rate at z = 3.42 and 3.60, as before. The study has at least two thirds of the helium left there and hardly any light. The fit has 49% and 61% left, and there is much light in its bubbles. Hubble saw no light in 17 of 23 and 27 of 29 steps there. How much light such steps allow depends on where the light is, as it does for the helium.

The two sets of temperatures pull in opposite directions, as in [HELIUM_END.md](HELIUM_END.md#against-data-that-were-not-fitted). The other checks listed there hardly changed.

## Numerics

- Two starts end at χ² 99.65 and 99.66. No profile point is lower.
- With 70, 140 and 210 steps per factor of four in 1 + z and in photon energy, helium is done at z = 2.65, 2.63 and 2.63, hydrogen at 5.21, 5.19 and 5.18, T0 at z = 3 is 13,860, 13,940 and 13,960 K, and χ² is 99.7, 101.9 and 102.7. The fits use 70. The best fit is given at 140, apart from χ² and the table of versions.
- The paths of light in the fit come from boxes with the light of the last fit. A fit with the paths of its own boxes ends at z = 2.64 with χ² 100.4.
- Boxes with cells of 3.1 instead of 4.2 Mpc end at z = 2.65–2.68, and boxes 300 instead of 400 Mpc wide at 2.65–2.71. The share of space that is left at z = 3.16 and 2.88 is then 29% and 7%, and 27% and 7%, instead of 30% and 8%. The depths in them match the measured ones about as well.
- Without any one quarter of the boxes of the scan, the share allowed at z = 3.16 is 31–33% instead of 33%, and 3.1–3.8% instead of 3.6% at z = 2.88. With any strength of the light the best share at z = 3.16 jumps between 19 and 43%, since nearly all shares in between suit the spectra as well. The 68% range then ends at 46–48% instead of 49%.
- The likelihood of a bin is a smooth surface through the scan, a polynomial of fourth degree. The scan scatters around it by 0.1–0.6 in ln of the likelihood.
- The fits use four boxes for each strength of the light in all bins, with 0.5 to 2.2 times the light. With the eight boxes and the fainter light, the three bins beyond z = 3 would add 2.2 to the χ² of the best fit instead of 1.6.
- The neutral islands of hydrogen keep the sizes of [ISLAND_SIZES.md](ISLAND_SIZES.md)'s box. Run with the new sources, it gives a radius of 8.72 comoving Mpc at 10% neutral. The fit uses 8.62.
- `python -m validation.verify_release` recomputes the pulls at the stored best fit without the fast solver (relative tolerance 10⁻⁶), the shares that the depths allow from the stored likelihoods, and the paths from the stored runs. It does not run the fits, the boxes or the stand-in again.
- From scratch the run takes about 100 minutes with four workers on a four-core Linux container (Python 3.13.18, camb 2.0.5, numpy 2.5.5, scipy 1.18.1). That is the sum of its parts. It was stopped several times to add results, and went on from the file that `--cache FILE` keeps.

## Limits

- **The re-read shares are no independent test of the fit.** They come from the same spectra, and the boxes behind them have the quasars of this project's model.
- **The stand-in is not the study's model.** In light with the study's own rate and path it has 49% of the helium left at z = 3.16 with the printed sign and 27% with the other, where the study gives 60%. At z = 2.88 it has 19% and 5%, where the study gives 2.3%. Why the two differ cannot be told without their simulation and code. So this check shows how much such a reading scatters and what it depends on. It does not repeat the study.
- **The gas is drawn, not simulated.** Its density follows the power spectrum and a published distribution, and its speeds are weakened by one number tuned to a simulation in even light. Clouds that hide all light on their own, the wings of the lines and the width of the spectrograph's lines are left out.
- **Few quasars, few boxes.** 185 steps lie along 24 quasars, and a quasar's steps resemble each other. The likelihood counts them for less, but two or three unusual lines of sight can move a bin. Each strength of the light has four boxes, and eight beyond z = 3. The four of the new fit have between 7 and 10% of space left at z = 2.88.
- **All quasars shine evenly in all directions for 50 million years**, and their light crosses the box without delay. The versions with 10 and 150 million years show how much the first matters.
- **The noise** of a mock step is that of the measured one: the published limit and the light's own noise. An error that a whole spectrum shares, such as in its background, is left out.
- The other limits of [HELIUM_END.md](HELIUM_END.md#limits) apply.
- The check ran on Linux. Windows runs are listed in [HANDOFF.md](../HANDOFF.md).

## What would settle it

- **More light at z = 2.9–3.4.** Dark steps say little. Bright ones say how much of the helium is done, and there only 18 of 42 steps at z = 3.16 show any light. More quasars seen with Hubble, or longer looks at the same ones, would narrow the range.
- **The study's simulation with quasars that switch on and off.** The same test with the same gas, but with few bright sources, would show how much of the 60% rests on steady ones.
- **Fronts that heat gas by their speed**, from a box with finer cells, are the next step for this model. The fit would still like the light of hydrogen's end to heat less than assumed.

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt):

    python -m validation.helium_spectra_check --cache ../scratch/helium_spectra.jsonl
    python -m unittest tests.test_helium_spectra

## Sources

All were read on arXiv, in the parts named.

- Gaikwad, Davies & Haehnelt 2025, arXiv:2503.04893, the sections on simulations, method, results and discussion, and the table of measurements: their model, their test, and rates, paths and shares of helium.
- Worseck, Davies, Hennawi & Prochaska 2019, arXiv:1808.05247, the table of measured depths, Fig. 3 and Sect. 6: depths, medians, and their simulation in even light.
- Worseck, Prochaska, Hennawi & McQuinn 2016, arXiv:1405.7405, the table of measured depths: eight more quasars.
- Gaikwad et al. 2023, arXiv:2304.02038, the section on the mean free path: the same kind of model for hydrogen, with a path that is shorter in dense gas.
- Miralda-Escudé, Haehnelt & Rees 2000, arXiv:astro-ph/9812306: how dense gas is where.
- Not read, only their formulas used: Sheth & Tormen 1999 (how many halos there are), and Scholz & Stephens 1987 and Marsaglia & Marsaglia 2004 (the Anderson-Darling test, checked against SciPy and published quantiles).
- The other data are listed in [HELIUM_END.md](HELIUM_END.md#sources) and [GAS_MIX.md](GAS_MIX.md#sources).
