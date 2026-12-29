# Why the model has too little ionizing light

[See it drawn](runs/EarlyUniverse.html#fit) · [Plain-language guide](../GUIDE.md#the-ultraviolet-background) · [Rates through time](runs/early_universe/forest_fit.csv) · [Measured rates](runs/early_universe/uv_background_measured.csv) · [Record](runs/rate_gap_check.json)

In [ISLAND_SIZES.md](ISLAND_SIZES.md) the model ionizes a hydrogen atom 16% less often than Becker & Bolton 2013 (BB13) measure at z = 2.4–4.75, and 32% less often at z = 4.75. The gap grew in each of the last two fits. Since 29 December 2026 [validation/rate_gap_check.py](validation/rate_gap_check.py) looks for its cause, first in the measured rates and then in the model. The results are recorded in [runs/rate_gap_check.json](runs/rate_gap_check.json).

**In short.** Part of the gap was in the measurement. Above z = 4.5 the measured rates rested on older absorption data that make the gas look too clear. Two later sets of spectra agree with each other and lower the rate at z = 4.75 by 22%. With them the model fits better (χ² 58.1 for 91 points and ten free numbers, 60.6 before), and the gap falls from 16% to 10% on average and from 32% to 13% at z = 4.75. What is left is 0.4 times the error that all seven rates share, so the data do not demand more light. The search also found what holds the model down. It is fitted to a second set of rates, Gaikwad et al. 2023's at z = 4.9–6, and near z = 5 they lie about 28% below what other simulations give for the same spectra. With Bosman et al. 2022's rates at z = 5 in their place the gap shrinks to 1%, and the last neutral hydrogen goes at z = 5.22 instead of 5.12, closer to other studies. Which of the two is right is open, so the fit keeps Gaikwad et al.'s. Newer gas temperatures are not the cause. At z = 4.4 the model stays 17% low.

> **Later on 29 December 2026.** [RATE_TEMPERATURE.md](RATE_TEMPERATURE.md) finds why the two studies differ: they assume different gas temperatures. That also corrects two statements here. The temperature does matter for the gap, because the rates at z = 4.4 and 4.75 were worked out for cooler gas than Gaikwad et al.'s at z = 4.9–6, and this fit mixed the two. And the light that varies from place to place, which Gaikwad et al. include, is not the reason for their lower rates. With one gas temperature behind every rate, and measured temperatures in the fit, the model lies 9% above the rates at z = 2.4–4.75 instead of 10% below, and the last neutral hydrogen goes at z = 5.25. [GAS_MIX.md](GAS_MIX.md) then uses the gas of the model's own reionization, which brings the model within 1% of the rates on average. The page draws a later fit, now that of [HELIUM_SPECTRA.md](HELIUM_SPECTRA.md). The numbers below are those of the fit described here.

## How such a rate is measured

Nobody sees the rate directly. BB13 take three steps:

1. **Absorption.** How much of a quasar's light the thin hydrogen on the way absorbs at its own color, as an average over many quasars. The more is absorbed, the more neutral atoms there are.
2. **Temperature.** Warm gas recombines more slowly, so it holds fewer neutral atoms at the same rate.
3. **Simulation.** A simulated piece of universe shows which rate gives the measured absorption at that temperature.

BB13 publish how their rate changes with each input (their Appendix A), and [GAS_CLOUDS.md](GAS_CLOUDS.md#what-is-new-in-the-fit) already used that to put in DESI's absorption below z = 4.2. This check goes through all three.

## What was found

### The absorption at z > 4.5

BB13 use Becker et al. 2013's absorption, which rests on Sloan spectra. Two later sets of better spectra reach the same redshifts. The numbers are optical depths, so a larger one means more absorption and a lower rate.

| z | Becker et al. 2013 | Later | From |
|---|---|---|---|
| 4.20 | 1.00 | 1.02 ± 0.04 | Becker et al. 2015, 20 stretches of forest |
| 4.40 | 1.10 | 1.06 ± 0.06 | the same, 14 stretches |
| 4.58 | 1.21 | **1.35 ± 0.06** | the same, 12 stretches |
| 4.77 | 1.43 | **1.73 ± 0.08** | the same, 12 stretches |
| 4.80 | 1.46 | **1.64 ± 0.09** | Bosman et al. 2022 |
| 4.90, 5.00, 5.10 | | **1.77 ± 0.08, 1.85 ± 0.05, 1.95 ± 0.04** | Bosman et al. 2022 |

- **Below z = 4.5 the later spectra agree with the older set. Above it they show more absorption**, by 2.2 times their error at z = 4.58 and 3.7 times at z = 4.77.
- **There is a known reason.** Bosman et al. 2022 (Sect. 4.1) write that above z = 4.5 Becker et al. 2013 use the forest closest to the quasars. Their estimate of the light that the quasar itself gives off is too low there, which makes the gas look clearer than it is.
- **The two later sets share no quasar near z = 4.8** and lie on one smooth line, τ = 1.59 ((1 + z)/5.75)^3.54 (χ² 4.1 for six points and two parameters).
- **Other studies point the same way.** Boera et al. 2019's fit to the forest prefers 1.41 ± 0.09 at z = 4.6, where the older set has 1.22. Kamble et al. 2020 find 1.19 at z = 4.4, 8% more than the older set.

With that line above z = 4.5, BB13's rate falls by 7% at z = 4.4, whose bin reaches z = 4.6, and by 22% at z = 4.75. Nothing changes at lower redshifts. The errors are those of one of the two later sets alone, so that a mistake in either is covered.

### The temperature

BB13 use the temperatures of Becker et al. 2011 and assume how much hotter denser gas is. Gaikwad et al. 2021 and Boera et al. 2019 measured both later.

- **They change the rate by +5, −6, −6, 0, 0, −4 and 0%** from z = 2.4 to 4.75, 2% down on average. That is not the cause of the gap.
- **The shape then fits worse** (χ² 11.8 for the seven rates instead of 3.1). Their gas is hottest near z = 3, which puts a dip into the measured rates that the model does not have, and their smaller shared error makes the dip count. The main fit keeps BB13's temperatures and this is a variant.
- **Which temperature is right matters more than this suggests.** With the colder gas of Walther et al. 2019 the measured rates would be higher and the model of the last fit 30% too low instead of 13%. The temperature sets still disagree with one another.

### The simulation

Twelve rates from five other papers, each compared with what BB13's simulation gives for the same absorption. Above z = 4.85 that is an extrapolation.

| Study | z | Its rate over BB13's |
|---|---|---|
| Bolton et al. 2017, Sherwood | 3, 4, 5 | 1.09, 0.98, 1.03 |
| D'Aloisio et al. 2018 | 4.8, 5.0 | 0.96, 0.81 |
| Becker et al. 2021, Sherwood | 5.1 | 0.96 |
| Bosman et al. 2022, Sherwood | 5.0, 5.1 | 1.07, 1.02 |
| Bosman et al. 2022, Nyx | 5.0, 5.1 | 1.00, 0.93 |
| Gaikwad et al. 2023 | 5.0, 5.1 | 0.76, 0.68 |

- **Nine of the ten rates outside the last row agree with BB13's within 9%**, so nothing is changed here.
- **Gaikwad et al. 2023 find about 28% less light for the same spectra as Bosman et al. 2022.** They let the light vary from place to place, but [the reason is their warmer gas](RATE_TEMPERATURE.md). Their errors are −39 and +68%, so this is no contradiction. But the model is fitted to both studies, and it cannot sit on both where they meet.

BB13's rates are already corrected for the size of their box and for their cosmology. Light that varies from place to place would raise a measured rate by 5–10% at z = 4.8–5.8 (D'Aloisio et al. 2018), so leaving it out does not explain the gap either.

## The new fit

The data are the 91 points of [ISLAND_SIZES.md](ISLAND_SIZES.md) and the ten free numbers are the same. Only two of BB13's seven rates change, and the errors of those two.

| z | 2.4 | 2.8 | 3.2 | 3.6 | 4.0 | 4.4 | 4.75 | Average |
|---|---|---|---|---|---|---|---|---|
| Measured rate as before, 10⁻¹² per second | 0.97 | 0.93 | 0.92 | 0.93 | 0.92 | 0.96 | 0.94 | |
| **With newer absorption** | 0.97 | 0.93 | 0.92 | 0.93 | 0.92 | **0.89** | **0.73** | |
| Last fit over the rates as before | 0.89 | 0.93 | 0.92 | 0.88 | 0.85 | 0.76 | 0.68 | 0.84 |
| Last fit over the newer ones | 0.89 | 0.93 | 0.92 | 0.88 | 0.85 | 0.81 | 0.87 | 0.88 |
| **This fit over the newer ones** | **0.92** | **0.97** | **0.95** | **0.90** | **0.87** | **0.83** | **0.87** | **0.90** |

- **At z = 4.75 the measurement moved, not the model.** The model's rate there goes from 0.635 to 0.639. At z = 2.4–3.2 it rises by 4%, because the seven points no longer have to be moved down together to make room for the high one at z = 4.75.
- **The rates fit better.** Their χ² falls from 5.4 to 3.0 for seven points, the shared error included. That is 2.4 of the 2.5 by which the whole fit improves.
- **z = 4.4 is now the worst point**, 17% low. The other six lie 3–13% low.

| Parameter | Best fit | 68% range | Last fit |
|---|---|---|---|
| Escape fraction of galaxies at z = 6 | 0.140 | 0.129–0.152 | 0.139 (0.129–0.151) |
| Its evolution κ | 1.77 | 1.47–2.09 | 1.85 (1.54–2.16) |
| Share of quasar light that escapes, s_q | 0.34 | 0.30–0.38 | 0.33 (0.30–0.37) |
| Quasar index α | 1.30 | 1.18–1.41 | 1.28 (1.17–1.40) |
| Small clouds at z = 3.5, d and s | 0.10, 0.13 | ± 0.04, ± 0.35 | 0.10, 0.15 |
| Middle clouds at z = 3.5, d and s | 0.12, −4.23 | ± 0.17, ± 1.37 | 0.12, −4.25 |
| Thick clouds at z = 3.5, d and s | 0.11, −0.22 | ± 0.04, ± 0.31 | 0.11, −0.24 |

The range of κ comes from fits with κ held, the others from the curvature of χ² at the best fit. The sources and clouds barely move. Galaxies let out 5.2% of their ionizing light at z = 3 (4.9% before) and 31% at z = 10 (32%).

| | Half neutral | 5% | End (0.1%) | Neutral at z = 5.6 |
|---|---|---|---|---|
| Last fit | 6.88 | 5.54 | 5.11 | 6.5% |
| **This fit** | **6.84** | **5.51** | **5.10** | **7.2%** |

The neutral islands keep the sizes of ISLAND_SIZES.md's box. The same box, run with this fit's sources, gives a radius of 8.59 comoving Mpc at 10% neutral, where the fit uses 8.62, so nothing had to be repeated. It ends at z = 5.14.

## What holds the model down

Each row is one fit with one choice changed. The gap is the average over the seven redshifts, against the rates that the fit was given. All were made at the resolution of the fits, where the best fit has a gap of 9% and ends at z = 5.12.

| Variant | Gap | Gap at z = 4.75 | End | Escape of galaxies at z = 3 | χ² (points) |
|---|---|---|---|---|---|
| Best fit | 9% | 11% | 5.12 | 0.052 | 58.1 (91) |
| Gaikwad et al. 2021's and Boera et al. 2019's temperatures | 13% | 16% | 5.11 | 0.046 | 66.3 (91) |
| Boera et al. 2019's absorption above z = 4.2 | 13% | 21% | 5.12 | 0.049 | 58.4 (91) |
| Escape fraction with a bend (one parameter more) | 11% | 12% | 5.12 | 0.049 | 58.0 (91) |
| The seven rates share no error | 4% | 7% | 5.13 | 0.057 | 58.5 (91) |
| The same with the newer temperatures | 7% | 11% | 5.12 | 0.052 | 67.4 (91) |
| Without Gaikwad et al. 2023's rates at z = 4.9–6 | 7% | 8% | 5.16 | 0.053 | 56.7 (79) |
| **Bosman et al. 2022's rates at z = 5.0 and 5.1 in their place** | **1%** | **2%** | **5.22** | **0.059** | **57.8 (82)** |
| The same, and the seven rates share no error | 0% | 2% | 5.22 | 0.059 | 57.8 (82) |

- **The gap costs nothing.** If the seven rates may not all be off together, the model comes up to 4% and χ² rises by only 0.4. So the rest of the gap is a place where the fit is free to lie, not something that the data ask for.
- **The rates at z = 5 pull hardest.** The model has 0.54 at z = 5. Gaikwad et al. 2023 have 0.56, Bosman et al. 2022 have 0.79 with the Sherwood simulations and 0.73 with Nyx, from the same spectra. BB13's scale agrees with Bosman et al.'s. So the fit is torn between two scales, and the shared error of BB13's rates gives way first.
- **With Bosman et al.'s rates other things fit better too.** Hydrogen reionization ends at z = 5.22, where simulations fitted to the same kind of spectra have 5.2–5.4, and the galaxies let out 5.9% at z = 3, where 6% ± 1% is measured. The neutral share at z = 5.6 gets worse, 4% instead of 7% (Spina et al. 2024: 19 ± 7%). These are hints and no proof.
- **Why the main fit keeps Gaikwad et al. 2023.** They let the light and the neutral gas vary from place to place, which matters more and more after z = 5.3, and they reach z = 6. Nothing found here shows an error in their work.

## Against data that were not fitted

| Check | Last fit | This fit |
|---|---|---|
| Path, Worseck et al. 2014 (3, z = 4.56–5.16) | χ² 1.7 | 1.8 |
| Path at z = 6 from older analyses, Becker et al. 2021 and Satyavolu et al. 2024 | +2.2σ and +1.5σ | +2.1σ and +1.4σ |
| Mean free path that Gaikwad et al. 2023 infer from the forest (12, z = 4.9–6.0) | χ² 2.1 | 2.6 |
| Clouds with an optical depth above 1 at z = 2.7–5.7, Songaila & Cowie 2010 (5) | χ² 15.5 | 15.3 |
| Mean Lyman-α absorption at z = 2.05–4.15 over DESI's | 0.87–1.10 | 0.87–1.09 |
| Escape fraction of galaxies at z = 3, Pahl et al. 2021: 0.06 ± 0.01 | 0.049 (−1.1σ) | 0.052 (−0.8σ) |
| Emissivity, Becker & Bolton 2013 (4), Becker et al. 2021 (2), Gaikwad et al. 2023 (12) | χ² 0.6, 8.9, 1.8 | 0.5, 8.7, 1.7 |
| Neutral share, four limits from dark gaps, Zhu et al. 2022 and 2024 | all agree | all agree |
| Neutral share at z = 5.6, Spina et al. 2024: 19 ± 7% | 6.5% (−1.8σ) | 7.2% (−1.7σ) |
| Neutral share, the alternative set B of [IONIZING_SOURCES.md](IONIZING_SOURCES.md) (6) | χ² 12.8 | 14.1 |
| He II fraction at z = 3.16, Gaikwad et al. 2025: 0.60 (+0.12, −0.17) | 0.10 (−2.9σ) | 0.10 (−2.9σ) |
| Temperature at z = 4.2–5.0 of gas ionized with most of space, Boera et al. 2019 (3) | χ² 20.1 | 20.5 |

What is still wrong:

- **z = 4.4.** The model is 17% low there, more than anywhere else. The spectra of Becker et al. 2015 confirm the older absorption between z = 4.3 and 4.5, so the new data do not help there. Kamble et al. 2020 find more, which would lower the measured rate by 11% and leave a gap of 13%, like that of its neighbours. Their low-resolution spectra were not used in the fit.
- **The neutral share before z = 7.** Set B, an older alternative to the fitted measurements, goes from 2.0σ to 2.2σ. On the early-universe page its verdict changes from "agrees" to "strained".
- **The end** at z = 5.10 is as late as before.
- **Helium** ends its reionization at z = 3.10, too early, as before.
- **Gas that was ionized late** is 50% hotter at z = 4.2–5 than Boera et al. 2019 measure (3.8σ), as before.

## Numerics

- Three starts, with κ of 0.5, 1.85 and 3, end at χ² 58.11–58.12.
- With 70, 140 and 210 steps per factor of four in 1 + z and in photon energy, the end is z = 5.12, 5.10 and 5.09, and the rate at z = 4.5 is 0.723, 0.716 and 0.714. The fits use 70, the best fit is given at 140.
- Without the newer absorption the check gives the numbers of ISLAND_SIZES.md: 16.3% on average, 32.1% at z = 4.75.
- The scaling used to compare simulations gives back BB13's own rates at their own redshifts and absorption (a test).
- The 15 fits took 16 minutes and the boxes, the dates and the full-resolution model another 9, with four workers on a four-core Linux container (Python 3.13.18, camb 2.0.5, numpy 2.5.5, scipy 1.18.1). The run was stopped once after the fits, to keep slices of the box, and continued from the file that `--cache FILE` keeps.
- `python -m validation.verify_release` recomputes the absorption, the rates, the comparison of simulations and the residuals at the stored best fit (relative tolerance 10⁻⁶), and checks that no start or κ profile point has a lower χ². It does not run the fits or boxes again.

## Limits

- **Few spectra reach z = 4.5–4.9.** The new absorption rests on 24 stretches of forest from Becker et al. 2015 and on Bosman et al. 2022, who have fewer than 20 quasars per point at z < 5 and call z ≈ 4.8 the edge of where their data are good. A larger set of deep spectra of quasars at z = 5–5.5 would settle it, as they write themselves.
- **BB13's simulation is used beyond its last redshift** to compare with others at z ≥ 5, on a straight line through its last three points.
- **BB13's scaling relations** hold one input at a time, as in GAS_CLOUDS.md.
- **Temperature.** The sets of measured temperatures disagree. With Walther et al. 2019's the measured rates are up to 49% higher at z < 3, and the gap is 27%.
- **Only the shared error hides the rest of the gap.** BB13 give it as about 0.09 dex (23%).
- The other limits of [ISLAND_SIZES.md](ISLAND_SIZES.md#limits) apply.
- The fit ran on Linux. Windows runs are listed in [HANDOFF.md](../HANDOFF.md).

## What would settle it

- **The rate at z = 5.** Gaikwad et al. 2023 and Bosman et al. 2022 start from the same spectra and differ by a factor of 1.3–1.5. In this project it decides between a gap of 9% and one of 1%, and between an end of hydrogen reionization at z = 5.1 and 5.2. [RATE_TEMPERATURE.md](RATE_TEMPERATURE.md) has since found the reason in the gas temperatures that they assume.
- **The absorption between z = 4.3 and 5** from one larger set of deep spectra.
- **One temperature scale** for the gas between z = 2 and 5.

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt):

    python -m validation.rate_gap_check --cache ../scratch/rate_gap.jsonl
    python -m unittest tests.test_rate_gap

## Sources

All were read on arXiv, in the parts named.

- Becker & Bolton 2013, doi:10.1093/mnras/stt1610, arXiv:1307.2259, Tables 1 and 2 and Appendix A: the rates, their errors and how they change with each input.
- Becker, Hewett, Worseck & Prochaska 2013, doi:10.1093/mnras/stt031, arXiv:1208.2584, Table 2: the older absorption.
- Becker, Bolton, Madau et al. 2015, doi:10.1093/mnras/stu2646, arXiv:1407.4850, Table 2: absorption in single stretches of forest.
- Bosman, Davies, Becker et al. 2022, doi:10.1093/mnras/stac1046, arXiv:2108.03699, Sect. 4.1 and Tables 4 and 5: absorption, the remark on the older set, and rates from two simulations.
- Boera, Becker, Bolton & Nasir 2019, doi:10.3847/1538-4357/aafee4, arXiv:1809.06980, Table 5: temperature and absorption from the forest's power spectrum.
- Kamble et al. 2020, arXiv:1904.01110, Sect. 3.2: absorption from 40,035 Sloan spectra.
- Gaikwad, Srianand, Haehnelt & Choudhury 2021, doi:10.1093/mnras/stab2017, arXiv:2009.00016, Table 2: temperatures.
- Walther, Onorbe, Hennawi & Lukic 2019, doi:10.3847/1538-4357/aafad1, arXiv:1808.04367: temperatures.
- Bolton et al. 2017, doi:10.1093/mnras/stw2397, arXiv:1605.03462, Eq. 1 and Sect. 2.2; D'Aloisio et al. 2018, arXiv:1611.02711, Table 2 and the text on uneven light; Becker et al. 2021, doi:10.1093/mnras/stab2696, arXiv:2103.16610, Sect. 3.3; Gaikwad et al. 2023, arXiv:2304.02038, Table 3: rates from other simulations.
- The other data are listed in [ISLAND_SIZES.md](ISLAND_SIZES.md#sources) and [EARLY_PATHS.md](EARLY_PATHS.md#sources).
