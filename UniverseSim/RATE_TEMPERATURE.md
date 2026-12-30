# Why two studies of the same spectra find different ionizing light

[See it drawn](runs/EarlyUniverse.html#fit) · [Plain-language guide](../GUIDE.md#the-ultraviolet-background) · [Rates through time](runs/early_universe/forest_fit.csv) · [Measured rates](runs/early_universe/uv_background_measured.csv) · [Record](runs/rate_temperature_check.json)

Gaikwad et al. 2023 and Bosman et al. 2022 look at the same quasar spectra. At z = 5.0–5.2 the second finds 1.3–1.5 times as much ionizing light as the first. [RATE_GAP.md](RATE_GAP.md) left open which one is right, although the model's fit depends on it. Since 29 December 2026 [validation/rate_temperature_check.py](validation/rate_temperature_check.py) looks for the reason. The results are recorded in [runs/rate_temperature_check.json](runs/rate_temperature_check.json).

**In short.** The two studies agree on the hydrogen and disagree on the heat. Both find nearly the same number of neutral atoms. But Gaikwad et al. take gas of about 10,000 K, guided by measured temperatures, and Bosman et al. use the 6,900–7,500 K that came with their simulations. Hot gas recombines more slowly and needs less light to look the same. On one gas temperature the factor of 1.41–1.49 between the highest and the lowest of four rates from these spectra shrinks to 1.15–1.18, and a third study that ran one simulation with five temperatures finds the same effect. The model's fit had made this mistake too: it mixed rates for cool gas at z = 4.4–4.75 with rates for warm gas at z = 4.9–6. With one gas temperature behind all of them, and the measured temperatures as data, everything fits together (χ² 80.7 for 105 points and 11 free numbers). The gas then has 8,780 K at z = 5 (8,390–9,180), the model lies 9% above the rates at z = 2.4–4.75 instead of 10% below, 0.2 times their shared error, and the last neutral hydrogen goes at z = 5.25 instead of 5.10, where other studies put it. What could change this is the temperature: with 7,600 K the end moves to z = 5.4, with 12,100 K to 5.1. One conflict is left. The model ionizes hydrogen so late that its own gas would still have 10,800 K.

> **Later on 29 December 2026.** [GAS_MIX.md](GAS_MIX.md) follows gas that was ionized at different times and takes up that conflict. It also corrects the parcels used here. They saw the average light of all space, which stripped 15–45% of their helium at z = 5.0–4.2, where the model's quasars had reached only 3–15%. That made the gas too warm. With the helium counted right, the fit with one gas has χ² 76.7 instead of 80.7 and 8,580 K at z = 5.0 instead of 8,780 K, the model's own gas has 10,200–10,300 K instead of 10,800 K, and tying the two together costs 6.8 in χ² instead of 12.6. The coldest gas that the family can have at z = 5.0 is 6,900 K, not 7,500 K. The comparison of the two studies does not depend on this. The page draws a later fit, now that of [HELIUM_SPECTRA.md](HELIUM_SPECTRA.md). The numbers below are those of the fit described here.

## Why they differ

Nobody sees the ionization rate directly. The spectra show how much light the hydrogen absorbs, which gives the number of neutral atoms. How much light it takes to keep that number so low depends on the gas. Hot gas recombines more slowly, so it needs less light to look the same.

### The two studies agree on what they see

At z = 5.0, 5.1 and 5.2 they give nearly the same neutral share of hydrogen in ionized gas:

| z | Gaikwad et al. 2023 | Bosman et al. 2022, Nyx |
|---|---|---|
| 5.0 | 2.27 × 10⁻⁵ | 2.45 × 10⁻⁵ |
| 5.1 | 2.67 × 10⁻⁵ | 2.65 × 10⁻⁵ |
| 5.2 | 2.76 × 10⁻⁵ | 2.99 × 10⁻⁵ |

So the difference does not come from the spectra or from how they were measured.

### They assume different gas

Each study puts a gas temperature into its simulation. T0 is the temperature at average density, and γ says how much hotter denser gas is (T = T0 Δ^(γ−1)). The last column brings every rate to one gas, that of Davies et al. 2024 (9,304 K and 1.34), with the published scaling of Becker & Bolton 2013 (BB13). All rates are in 10⁻¹² per second, at z = 5.0.

| Study | Same spectra | T0 (K) | γ | Rate as published | Rate on one gas |
|---|---|---|---|---|---|
| Bosman et al. 2022, Sherwood simulation | yes | 7,500 | 1.52 | 0.785 | **0.62** |
| Bosman et al. 2022, Nyx simulation | yes | 6,909 | 1.55 | 0.734 | **0.54** |
| Davies et al. 2024, Nyx simulation | yes | 9,304 | 1.34 | 0.599 | **0.60** |
| Gaikwad et al. 2023 | yes | 10,000 | 1.33 | 0.557 | **0.58** |
| D'Aloisio et al. 2018 | no | 8,875 | 1.44 | 0.594 | **0.54** |
| BB13, carried on from z = 4.75 | no | 8,220 | 1.40 | 0.735 | **0.66** |

- **The highest of the four studies of the same spectra is 1.41 times the lowest as published, and 1.15 times on one gas.** At z = 5.1 the factor falls from 1.49 to 1.16 and at z = 5.2 from 1.47 to 1.18.
- **Against the Sherwood rates, the gas explains 81% of the difference at z = 5.0, 81% at 5.1 and 95% at 5.2** (counted in logarithms). Bosman et al. stay 2–8% above Gaikwad et al.
- **Against the Nyx rates it explains more than all of it.** Bosman et al. then lie 7–13% below Gaikwad et al. The rest therefore has no fixed sign. It is about as large as the difference between Bosman et al.'s own two simulations.
- **The cold gas was not a measurement.** Bosman et al. used the gas that came with their simulations, and they write that the unknown state of the gas leaves the rate uncertain by a factor of about 2. Davies et al., who share authors with both studies, use the same Nyx simulation. They write that it ionizes hydrogen at z ≈ 15 with little heat, in conflict with observations, so that its gas is colder than expected. They heat it afterwards, and their rates then agree with Gaikwad et al.'s, as they note themselves.
- **On one gas the two methods agree at every redshift from 5.0 to 6.0.** Gaikwad et al.'s rates are 0.89 times those of Davies et al. on average (0.84–0.98), with a scatter of 5% from one redshift to the next.

### Three tests of the temperature effect

The table rests on BB13's scaling, which they made for z ≤ 4.75. Two other ways of getting the same number do not use it. Each compares the cold Nyx gas (6,909 K) with the gas of Davies et al. (9,304 K) at z = 5.0.

| Way | Rate for the cold gas over the rate for the warm gas |
|---|---|
| Davies et al. 2024: one simulation, one set of spectra, two temperatures | 1.30 |
| BB13's scaling | 1.35 |
| Our own sum: a published distribution of gas densities, ionization against recombination, no gas motions | 1.42 |

- **Over all five temperatures that Davies et al. tried (6,900–12,350 K), BB13's scaling matches their rates within 4% at z = 5.0.** At z = 6.0 it does so for the four warmer ones, but the cold gas needs 2.0 times the light where the scaling gives 1.7. The fit therefore uses Davies et al.'s own five rates and not the scaling.
- **Our own sum gives a rate that falls as T0^−0.70**, as the recombination rate does. BB13 have T0^−0.57. The heat also broadens the absorption lines, which our sum leaves out.

### What else could it be?

| Possible reason | What it does | Verdict |
|---|---|---|
| Light that varies from place to place (Gaikwad et al. include it, Bosman et al. do not) | Raises the rate by 3% at z = 5.0 (Davies et al.) or 5–10% (D'Aloisio et al. 2018) | Wrong direction |
| The simulation | Sherwood and Nyx differ by 7–12% as published and 15–18% on one gas | Part of the rest |
| Gaikwad et al.'s coarser simulation | Tests by the authors of that simulation (Bolton et al. 2017) show about 15% more absorption at z = 5 at this resolution. That would make their rate about 1.3 times too high | Wrong direction, and open. Gaikwad et al. call it converged after tests of their own, and they agree with Davies et al.'s finer simulation |

**So the reason is the gas temperature that each study assumed, not a mistake in the spectra.** What is left is 15% or less, with no fixed sign, and comes from the simulations and methods.

## How warm was the gas?

Three sets of temperatures measured from the forest reach these redshifts: Boera et al. 2019 (z = 4.2–5.0), Becker et al. 2011 (z = 4.4 and 4.8) and Gaikwad et al. 2020 (z = 5.4–5.8). To join them, the check computes gas that light ionizes at once at a redshift z_gas and heats to 20,000 K, as Davies et al. 2024 assume, and that then cools as the universe expands, with this project's own [thermal solver](IGM.md). One number, z_gas, then fixes T0 and γ at every later time. Gas ionized later has had less time to cool and is hotter.

| Measurements used | z_gas | T0 at z = 5.0 (K) | χ² (points) | Rate at z = 5.0 from Davies et al.'s spectra |
|---|---|---|---|---|
| **All three sets** | **7.70 (7.42–8.06)** | **9,200 (8,740–9,680)** | **12.2 (14)** | **0.61** |
| Boera et al. 2019 alone | above 8.6 | 7,500–8,300 | 3.7 (6) | 0.68 for the 7,370 K they measure at z = 5.0 |
| Gaikwad et al. 2020 alone | 7.16 (6.90–7.46) | 10,220 (9,600–10,880) | 0.7 (6) | 0.55 |
| Walther et al. 2019 alone, not used | above 10 | 7,500–7,700 | 5.4 (8) | 0.86 for the 5,350 K they measure at z = 5.0 |

- **The three sets fit one history of the gas** (χ² 12.2 for 14 values and one free number), although one set taken alone wants colder gas and another warmer gas. The worst value is 1.8 times its error away.
- **The family cannot get colder than about 7,500 K at z = 5.0.** Once the first heat is lost, the light itself keeps the gas that warm. Walther et al.'s 5,350 K lies below that and is shown only as a range. Iršič et al. 2024 fit the same spectra as Boera et al. in a different way and find 7,800 K.
- **One percent more temperature means about one percent less light.** Along this family the rate at z = 5.0 goes as T0^−1.0, because hotter gas also has a smaller γ.

## The new fit

The fit of RATE_GAP.md is repeated with three changes:

- **One gas for every rate above z = 4.3.** BB13's rates at z = 4.4 and 4.75 and the early rates all move with z_gas, which is the eleventh free number. BB13's temperature errors leave those two points in return.
- **Davies et al. 2024's twelve rates at z = 5.0–6.1 replace Gaikwad et al. 2023's.** They come from the same spectra, and Davies et al. give them for five temperatures, so that the fit can read off the rate for any gas in between. Each has its published error plus the 5% scatter between the two methods. All share 0.03 dex (7%) for the smoothing by gas pressure, which Davies et al. state, and the 8% scatter that is left between the six studies on one gas. Like both studies, the comparison averages over all of space, neutral gas included.
- **The 14 measured temperatures and slopes of the table's first row are data.**

That makes 105 points. The seven rates of BB13, in 10⁻¹² per second:

| z | 2.4 | 2.8 | 3.2 | 3.6 | 4.0 | 4.4 | 4.75 | Average |
|---|---|---|---|---|---|---|---|---|
| Measured, last fit | 0.97 | 0.93 | 0.92 | 0.93 | 0.92 | 0.89 | 0.73 | |
| **Measured, for the fitted gas above z = 4.3** | 0.97 | 0.93 | 0.92 | 0.93 | 0.90 | **0.80** | **0.68** | |
| Last fit over measured | 0.92 | 0.97 | 0.95 | 0.90 | 0.87 | 0.83 | 0.87 | 0.90 |
| **This fit over measured** | **1.07** | **1.13** | **1.11** | **1.06** | **1.04** | **1.08** | **1.12** | **1.09** |

And the early rates, averaged over all of space:

| z | 5.0 | 5.2 | 5.4 | 5.6 | 5.8 | 6.0 |
|---|---|---|---|---|---|---|
| Measured, for the fitted gas | 0.64 | 0.62 | 0.55 | 0.44 | 0.28 | 0.24 |
| This fit | 0.66 | 0.57 | 0.46 | 0.36 | 0.29 | 0.24 |
| Ratio | 1.03 | 0.91 | 0.82 | 0.81 | 1.02 | 1.01 |

- **The two sides had been pulled apart by their temperatures.** For the fitted gas BB13's rates at z = 4.4 and 4.75 fall by 11% and 8% (and by 2% at z = 4.0, whose temperature is interpolated), and the early rate at z = 5.0 rises from 0.56 to 0.64.
- **The gap is gone.** The model now lies 9% above the seven rates, 0.2 times the error that they share. The point at z = 4.4, 17% low in the last fit, is 8% high, like its neighbours.
- **The early rates fit** (χ² 9.5 for 12), but not in every detail. The measured rate falls faster between z = 5.6 and 5.8 than the model's, which is up to 19% low before the drop.

| Parameter | Best fit | 68% range | Last fit |
|---|---|---|---|
| Redshift at which the gas was ionized, z_gas | 8.02 | 7.71–8.41 | |
| Temperature that follows at z = 5.0, T0 | 8,780 K | 8,390–9,180 | |
| Escape fraction of galaxies at z = 6 | 0.161 | 0.149–0.173 | 0.140 (0.129–0.152) |
| Its evolution κ | 1.63 | 1.43–1.85 | 1.77 (1.47–2.09) |
| Share of quasar light that escapes, s_q | 0.35 | 0.31–0.39 | 0.34 (0.30–0.38) |
| Quasar index α | 1.29 | 1.19–1.40 | 1.30 (1.18–1.41) |

The ranges of z_gas and κ come from fits with that number held, the others from the curvature of χ² at the best fit. The clouds hardly move. Galaxies let out 6.4% of their ionizing light at z = 3 (5.2% before), where 6% ± 1% is measured.

| | Half neutral | 5% | End (0.1%) | Neutral at z = 5.6 |
|---|---|---|---|---|
| Last fit | 6.84 | 5.51 | 5.10 | 7.2% |
| **This fit** | **6.99** | **5.68** | **5.25** | **3.4%** |

Simulations fitted to the same kind of spectra end at z = 5.2–5.4. The neutral islands keep the sizes of [ISLAND_SIZES.md](ISLAND_SIZES.md)'s box. The same box, run with this fit's sources, gives a radius of 8.63 comoving Mpc at 10% neutral, where the fit uses 8.62, so nothing had to be repeated.

## How it could change

Each row is one fit with one choice changed. The rate is the model's at z = 5.0 in 10⁻¹² per second, and the gap is the average over BB13's seven redshifts. All were made at the resolution of the fits, where the best fit ends at z = 5.27.

| Variant | T0 at z = 5.0 (K) | Rate | Gap | End | χ² (points) |
|---|---|---|---|---|---|
| **Best fit** | **8,780** | **0.68** | **+9%** | **5.27** | **80.7 (105)** |
| Gas held cool, z_gas = 11 | 7,570 | 0.74 | +8% | 5.43 | 93.7 (105) |
| Gas held at z_gas = 8.6 | 8,250 | 0.71 | +9% | 5.34 | 82.7 (105) |
| Gas held at z_gas = 7.2, as Davies et al. assume | 10,130 | 0.62 | +6% | 5.20 | 88.2 (105) |
| Gas held warm, z_gas = 6.5 | 12,150 | 0.54 | +1% | 5.09 | 121.8 (105) |
| Without Boera et al. 2019's temperatures | 9,150 | 0.65 | +7% | 5.24 | 74.0 (99) |
| Without Gaikwad et al. 2020's temperatures | 7,920 | 0.72 | +8% | 5.37 | 70.8 (99) |
| No measured temperatures at all | 8,080 | 0.71 | +8% | 5.36 | 66.2 (91) |
| Gaikwad et al. 2023's rates on the same gas | 8,910 | 0.63 | +2% | 5.22 | 86.2 (105) |
| Gas heated by the model's own reionization | 10,740 | 0.60 | −1% | 5.22 | 93.3 (105) |

1. **A better temperature would change it most.** Between the coolest and the warmest gas in the table the same spectra stand for a rate of 0.73 or 0.47 at z = 5.0, and the end of hydrogen reionization moves from z = 5.4 to 5.1. To know the rate to 5%, T0 has to be known to about 5%. The fit claims that now, but only by joining sets that single out 7,500 K and 10,200 K. If one of them turned out wrong, the row without it shows where the answer goes.
2. **The light itself favors cool gas.** Without any measured temperature the other 91 points choose 8,080 K, close to the measured ones. They prefer gas cooler than about 8,600 K (1σ). Gas of 10,130 K costs them 6.5 in χ², and 12,150 K costs 13.3. For warm gas the measured rate rises faster between z = 6 and 5 than the model's can, and BB13's rate at z = 4.75 comes out lower than the model's.
3. **The model does not agree with itself yet.** It is half neutral at z = 6.99, and gas ionized along that history would have 10,800 K at z = 5.0. The fit wants 8,780 K. Tied together, χ² rises by 12.6 with one free number fewer. Boera et al.'s temperatures then lie 2.0–2.6σ low, and the model lies 17% above BB13's rate at z = 4.75. Either most of the gas was ionized earlier than the model says, or it was heated less than to 20,000 K, or the measured temperatures are too low. D'Aloisio et al. 2019 calculate 17,000–22,000 K for the first half of reionization and 25,000–30,000 K near its end, which makes the conflict worse, not better.
4. **The choice of study matters less than before, but still counts.** With Gaikwad et al.'s rates on the same gas the gap is +2% and the end z = 5.22. In RATE_GAP.md the choice between the two studies moved the end by 0.10. Now it moves by 0.05.

## Against data that were not fitted

| Check | Last fit | This fit |
|---|---|---|
| Path, Worseck et al. 2014 (3, z = 4.56–5.16) | χ² 1.8 | 2.0 |
| Path at z = 6 from older analyses, Becker et al. 2021 and Satyavolu et al. 2024 | +2.1σ and +1.4σ | +2.4σ and +1.9σ |
| Mean free path that Gaikwad et al. 2023 infer from the forest (12, z = 4.9–6.0) | χ² 2.6 | 1.4 |
| Clouds with an optical depth above 1 at z = 2.7–5.7, Songaila & Cowie 2010 (5) | χ² 15.3 | 15.4 |
| Mean Lyman-α absorption at z = 2.05–4.15 over DESI's | 0.87–1.09 | 0.87–1.10 |
| Escape fraction of galaxies at z = 3, Pahl et al. 2021: 0.06 ± 0.01 | 0.052 (−0.8σ) | 0.064 (+0.4σ) |
| Emissivity, Becker & Bolton 2013 (4), Becker et al. 2021 (2), Gaikwad et al. 2023 (12) | χ² 0.5, 8.7, 1.7 | 0.3, 6.8, 0.5 |
| Neutral share, four limits from dark gaps, Zhu et al. 2022 and 2024 | all agree | all agree |
| **Neutral share at z = 5.6, Spina et al. 2024: 19 ± 7%** | 7.2% (−1.7σ) | **3.4% (−2.2σ)** |
| Neutral share, the alternative set B of [IONIZING_SOURCES.md](IONIZING_SOURCES.md) (6) | χ² 14.1 | 9.4 |
| He II fraction at z = 3.16, Gaikwad et al. 2025: 0.60 (+0.12, −0.17) | 0.10 (−2.9σ) | 0.06 (−3.1σ) |
| Walther et al. 2019's temperatures at z = 4.2–5.4 against the fitted gas (8) | | χ² 14.9 |

What is still wrong:

- **The neutral share at z = 5.6 gets worse.** More early light ends reionization sooner, and Spina et al.'s 19% are then harder to meet.
- **Helium** ends its reionization at z = 3.12, too early, as before.
- **The conflict between the gas and the model's own late reionization**, point 3 above.

## Numerics

- Three starts, with κ of 0.5, 1.77 and 3 and z_gas of 7.7 and 9.0, end at χ² 80.67–80.68.
- With 70, 140 and 210 steps per factor of four in 1 + z and in photon energy, the end is z = 5.27, 5.25 and 5.24, and the rate at z = 5.0 is 0.676, 0.661 and 0.657. The fits use 70, the best fit is given at 140.
- BB13's own gas gives back the rates of RATE_GAP.md, and each of Davies et al.'s five gases gives back their rate (two tests).
- The gas of one parcel ionized at z = 7.65 and that of patches which all switch at z = 7.65 agree within 1% (a test).
- The 13 fits with a free choice took 17 minutes, and the eight for the ranges, the box and the full-resolution model another 18, with four workers on a four-core Linux container (Python 3.13.18, camb 2.0.5, numpy 2.5.5, scipy 1.18.1). The run was stopped once after the 13 fits, to add the errors of the early rates to the record, and continued from the file that `--cache FILE` keeps.
- `python -m validation.verify_release` recomputes the comparison of the studies, the three tests, one of the gas histories, the rates and the residuals at the stored best fit (relative tolerance 10⁻⁶), and checks that no start, held gas or profile point has a lower χ². It does not run the fits or boxes again.

## Limits

- **Values read from figures.** Davies et al.'s temperatures and five sets of rates, Gaikwad et al.'s assumed gas and D'Aloisio et al. 2018's were read from the vector graphics of their figures, not from tables.
- **One history for all gas.** Real gas was ionized at different times, and its temperature stays patchy for a long time afterwards. Neither the studies nor this fit include that.
- **The gas was heated after the simulation.** Davies et al. change the temperature of finished gas. How the heat smooths the gas enters only as their error of 0.03 dex.
- **The two analyses share authors, spectra and part of their methods.** Their agreement is not fully independent.
- **A temperature measured from the forest also rests on simulations.** Walther et al. 2019 and Boera et al. 2019 find 5,350 K and 7,370 K at z = 5.0.
- The other limits of [RATE_GAP.md](RATE_GAP.md#limits) and [ISLAND_SIZES.md](ISLAND_SIZES.md#limits) apply.
- The fit ran on Linux. Windows runs are listed in [HANDOFF.md](../HANDOFF.md).

## What would settle it

- **The gas temperature at z = 5 to 5%**, from one method applied to one large set of deep spectra between z = 4.2 and 5.8. A result near 7,500 K would confirm the higher rates and an early start of reionization. One near 11,000 K would confirm the lower rates and fit the model's late one.
- **One analysis with all differences switched on and off**: the same mock spectra through both methods, with the same gas and at a finer resolution.
- **Gas ionized at different times** in this project's own model, instead of one parcel. [GAS_MIX.md](GAS_MIX.md) does this.

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt):

    python -m validation.rate_temperature_check --cache ../scratch/rate_temperature.jsonl
    python -m unittest tests.test_rate_temperature

## Sources

All were read on arXiv, in the parts named.

- Gaikwad, Haehnelt, Davies et al. 2023, arXiv:2304.02038, Table 3 and the figure of the assumed gas: rates, neutral hydrogen, convergence tests.
- Bosman, Davies, Becker et al. 2022, doi:10.1093/mnras/stac1046, arXiv:2108.03699, Tables 4 and 5 and Sect. 5: absorption, rates from two simulations and their remark on the uncertainty.
- Davies, Bosman, Gaikwad et al. 2024, doi:10.3847/1538-4357/ad1d5d, arXiv:2312.08464, Table 1, Figs. 1 and 6 and the sections on the thermal state: rates for five temperatures. Not the paper that [PHOTON_COUNT.md](PHOTON_COUNT.md) calls Davies et al. 2024.
- Becker & Bolton 2013, doi:10.1093/mnras/stt1610, arXiv:1307.2259, Tables 1 and 2 and Appendix A: rates and scaling.
- D'Aloisio, McQuinn, Davies & Furlanetto 2018, arXiv:1611.02711, Table 2, Fig. 13 and the appendix on the global rate: rate, gas and the effect of uneven light.
- Bolton et al. 2017, doi:10.1093/mnras/stw2397, arXiv:1605.03462, Fig. 1 and the appendix on convergence: the Sherwood simulations.
- Miralda-Escudé, Haehnelt & Rees 2000, arXiv:astro-ph/9812306, Eq. 5 and Table 1: the distribution of gas densities.
- D'Aloisio, McQuinn, Maupin et al. 2019, arXiv:1807.09282, abstract: how hot reionization makes the gas.
- Boera, Becker, Bolton & Nasir 2019, doi:10.3847/1538-4357/aafee4, arXiv:1809.06980; Becker, Bolton, Haehnelt & Sargent 2011, arXiv:1008.2622; Gaikwad, Rauch, Haehnelt et al. 2020, arXiv:2001.10018; Walther, Onorbe, Hennawi & Lukic 2019, doi:10.3847/1538-4357/aafad1, arXiv:1808.04367; Iršič et al. 2024, arXiv:2309.04533, Sect. 4: temperatures.
- The other data are listed in [RATE_GAP.md](RATE_GAP.md#sources).
