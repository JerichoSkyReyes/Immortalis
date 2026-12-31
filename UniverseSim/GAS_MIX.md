# Gas that was ionized at different times

[See it drawn](runs/EarlyUniverse.html#temperature) · [The fit](runs/EarlyUniverse.html#fit) · [Plain-language guide](../GUIDE.md#the-ultraviolet-background) · [Temperature through time](runs/early_universe/gas_by_patch.csv) · [Map of the warm gas](runs/early_universe/gas_map.csv) · [Record](runs/gas_mix_check.json)

[RATE_TEMPERATURE.md](RATE_TEMPERATURE.md) left a conflict. Its fit wanted gas of 8,780 K at z = 5, but the model ionizes hydrogen so late that its own gas would have had 10,800 K there. The fit used one parcel of gas with a free date instead. Since 29 December 2026 [validation/gas_mix_check.py](validation/gas_mix_check.py) follows gas patch by patch, each heated when the model ionizes it, and puts that gas into the fit. The results are recorded in [runs/gas_mix_check.json](runs/gas_mix_check.json).

> **Later on 29 December 2026.** [HELIUM_END.md](HELIUM_END.md) finds why the gas is too hot at z = 2–3.8 and why helium finishes too early here. They have two causes. The quasars of this fit gave off 2.3 times the X-rays that telescopes measure, and the helium got photons that gas clouds had already taken. With both put right the helium is done at z = 2.62 instead of 3.11, the gas is 2% above Gaikwad et al. 2021 instead of 35%, and at z = 5 it has 9,980 K instead of 10,280 K. The results for hydrogen stand. The page draws a fit after that, [HELIUM_SPECTRA.md](HELIUM_SPECTRA.md). The numbers below are those of the fit described here.

> **Update, 31 December 2026.** [FRONT_HEAT.md](FRONT_HEAT.md) calculates the heat that is assumed here, 20,000 K behind the edges of ionized regions, from the light at those edges. It gives 18,100–20,700 K until half of space is ionized and 24,500 K near the end. The measurements would still like about a third less.

**In short.** Counted in χ², about half of the conflict is gone, and what is left depends on how hot the passing light makes the gas. The last study had heated the helium with light that had not reached most of it yet. With that put right, the fit can use the model's own gas and needs one free number less: χ² 83.5 for 105 points and 10 free numbers. Tying the gas to the model's own history now costs 6.8 in χ², where it cost 12.6. The gas has 10,280 K at z = 5 on average, and two thirds of it lies between 7,500 and 13,700 K. With this gas the model agrees with the measured hydrogen rates at z = 2.4–4.75 within 1% on average (9% above before), and the last neutral hydrogen goes at z = 5.20 (5.25 before, 5.19–5.28 in 14 versions of the fit). The gas is still 1.7–2.1σ warmer than the coldest set of measurements. The fit assumes that light heats the gas to 20,000 K as it passes. At 17,500 K, inside the calculated range of 17,000–22,000 K, the model's own gas fits as well as gas with a free date. A new problem shows up later: at z = 2–3.8, where quasars heat the helium, the same gas is 35% hotter than Gaikwad et al. 2021 measure.

## What was wrong before

Light above 54.4 eV takes the last electron from helium and heats the gas. Early on this light comes from few quasars, and each has its own bubble. The model counts these photons, so it knows that 3% of the helium had lost both electrons at z = 5, 7% at z = 4.6 and 15% at z = 4.2.

RATE_TEMPERATURE.md's parcel saw the average light of all space instead, as if it were spread evenly. That light would have stripped 15%, 27% and 45% of its helium at those times, so the gas was heated too much. The parcels now get their helium light in the two ways that Upton Sanderbeck, D'Aloisio & McQuinn 2016 use:

- **Outside the bubbles only photons above 150 eV reach the helium.** They travel far and heat all gas a little.
- **In a bubble all helium loses its last electron at once.** The photons between 54.4 and 150 eV leave 30.1 eV per helium atom on average (for the fitted quasar index of 1.29), which warms the gas by about 8,500 K. They are 73% of all photons above 54.4 eV. The share of space in bubbles follows from the counted photons.

## Every patch with its own date

The check solves [the gas temperature](IGM.md) for parcels ionized at 14 redshifts from 5.2 to 15, heated to four temperatures by the passing light, with a helium bubble at one of six redshifts or none (188 parcels for the fit, 365 in all). Each patch of the model gets the parcel of its own date, and the mix has as much gas from each date as the model ionizes then.

**Gas remembers its date for a long time.** This is what gas outside the bubbles has left, after 20,000 K at the start:

| Ionized at z | 5.5 | 6 | 6.5 | 7 | 8 | 10 | 15 |
|---|---|---|---|---|---|---|---|
| T0 at z = 5.0 (K) | 16,440 | 13,620 | 11,510 | 9,990 | 8,190 | 7,090 | 6,920 |
| T0 at z = 4.2 (K) | 13,820 | 12,120 | 10,890 | 10,020 | 9,040 | 8,460 | 8,370 |

**Step by step from the last study**, with its sources, so that only the treatment of the gas changes. T0 is in K, and χ² is that of the 14 measured temperatures and slopes in the fit.

| Gas | z = 3.98 | 4.2 | 4.6 | 5.0 | 5.4 | χ² (14) |
|---|---|---|---|---|---|---|
| Last study: all light on the helium | 12,160 | 11,560 | 10,850 | 10,780 | 11,280 | 22.0 |
| Only hard light outside the bubbles, no bubbles | 10,930 | 10,210 | 9,790 | 10,120 | 10,900 | 10.8 |
| **Bubbles as counted** | **11,630** | **10,700** | **10,030** | **10,230** | **10,960** | **13.4** |
| And fronts as hot as their speed in the box suggests | 12,040 | 11,160 | 10,600 | 10,920 | 11,780 | 20.0 |

The gas is patchy. In the final fit 16% of it lies below 7,530 K at z = 5.0 and 16% above 13,740 K. By z = 4.2 this range has narrowed to 8,730–12,990 K.

## The new fit

The data are the 105 points of RATE_TEMPERATURE.md. The rates above z = 4.3 and the measured temperatures are now compared with the model's own mix, and the free date of the gas is gone.

| | Last study's gas | Helium counted right |
|---|---|---|
| One gas with a free date | χ² 80.7, 11 free | χ² 76.7, 11 free |
| **The model's own gas** | χ² 93.3, 10 free | **χ² 83.5, 10 free** |
| Price of using the model's own gas | 12.6 | **6.8** |

The measured temperatures account for 6.3 of it, and everything else together for the rest.

| Parameter | Best fit | 68% range | Last fit |
|---|---|---|---|
| Escape fraction of galaxies at z = 6 | 0.151 | 0.142–0.161 | 0.161 (0.149–0.173) |
| Its evolution κ | 1.82 | 1.61–2.01 | 1.63 (1.43–1.85) |
| Share of quasar light that escapes, s_q | 0.36 | 0.32–0.40 | 0.35 (0.31–0.39) |
| Quasar index α | 1.31 | 1.20–1.42 | 1.29 (1.19–1.40) |
| Temperature that follows at z = 5.0, T0 | 10,280 K | set by the assumed 20,000 K, see below | 8,780 K (8,390–9,180) |

The range of κ comes from fits with that number held, the others from the curvature of χ² at the best fit. Galaxies let out 5.5% of their ionizing light at z = 3, where 6% ± 1% is measured.

The seven rates of Becker & Bolton 2013 (BB13), worked out for this gas above z = 4.3, in 10⁻¹² per second:

| z | 2.4 | 2.8 | 3.2 | 3.6 | 4.0 | 4.4 | 4.75 | Average |
|---|---|---|---|---|---|---|---|---|
| Measured | 0.97 | 0.93 | 0.92 | 0.93 | 0.89 | 0.75 | 0.61 | |
| **This fit over measured** | 0.97 | 1.02 | 1.00 | 0.96 | 0.95 | 1.04 | 1.14 | **1.01** |
| Last fit over measured | 1.07 | 1.13 | 1.11 | 1.06 | 1.04 | 1.09 | 1.12 | 1.09 |

The twelve early rates of Davies et al. 2024 for the same gas fit with χ² 11.0 at full resolution (0.91–1.19 times the measured values).

| | Half neutral | 5% | End (0.1%) | Neutral at z = 5.6 |
|---|---|---|---|---|
| Last fit | 6.99 | 5.68 | 5.25 | 3.4% |
| **This fit** | **6.99** | **5.63** | **5.20** | **4.3%** |

The neutral islands keep the sizes of [ISLAND_SIZES.md](ISLAND_SIZES.md)'s box. Run with the new sources, the box gives a radius of 8.62 comoving Mpc at 10% neutral, the same as the fit uses.

## How it could change

Each row is one fit with one choice changed, at the resolution of the fits, where the best fit ends at z = 5.22. The rate is the model's at z = 5.0 in 10⁻¹² per second. The gap is the average over BB13's seven redshifts.

| Version | T0 at z = 5.0 (K) | Rate | Gap | End | χ² (points, free) |
|---|---|---|---|---|---|
| **Best fit, light heats the gas to 20,000 K** | **10,260** | **0.62** | **+1%** | **5.22** | **83.5 (105, 10)** |
| Heated to 12,000 K | 8,230 | 0.69 | +11% | 5.28 | 75.0 (105, 10) |
| Heated to 15,000 K | 9,020 | 0.65 | +7% | 5.24 | 74.6 (105, 10) |
| **Heated to 17,500 K** | **9,660** | **0.63** | **+3%** | **5.23** | **77.7 (105, 10)** |
| Heated to 22,500 K | 10,860 | 0.60 | −1% | 5.22 | 91.7 (105, 10) |
| Heated to 25,000 K | 11,380 | 0.59 | −4% | 5.22 | 101.9 (105, 10) |
| Heated to 30,000 K | 12,240 | 0.57 | −9% | 5.25 | 126.8 (105, 10) |
| This temperature free: 13,600 K | 8,650 | 0.67 | +9% | 5.26 | 74.0 (105, 11) |
| Fronts as hot as their speed in the box suggests | 10,830 | 0.61 | −1% | 5.24 | 91.6 (105, 10) |
| One gas with a free date, z = 7.78 | 8,580 | 0.68 | +12% | 5.26 | 76.7 (105, 11) |
| Without Boera et al. 2019's temperatures | 10,350 | 0.61 | +3% | 5.20 | 72.2 (99, 10) |
| No measured temperatures at all | 10,390 | 0.61 | +4% | 5.19 | 69.5 (91, 10) |
| Boera et al.'s temperatures and smoothing together | 10,270 | 0.62 | +1% | 5.22 | 91.5 (105, 10) |
| The same for one gas, z = 7.81 | 8,540 | 0.69 | +12% | 5.26 | 85.7 (105, 11) |

1. **The end of hydrogen reionization no longer depends much on the gas.** It stays between z = 5.19 and 5.28. In the last study a free choice of the gas moved it between 5.09 and 5.43. The cold end of that range needs gas ionized at z = 11, which would have 6,900 K at z = 6. In the model some gas has always been ionized just before, and the average at z = 6 stays at 8,700 K or more.
2. **The heat of the passing light decides the rest.** Left free, it comes out at 13,600 K (68% range 12,000–15,400). Between that and 20,000 K χ² rises by 9.5, about 3σ. Between that and 17,500 K it rises by 3.7, about 2σ. D'Aloisio et al. 2019 calculate 17,000–22,000 K for the first half of reionization, so 17,500 K is possible and 13,600 K is not expected.
3. **Faster fronts make it worse.** The same authors find 25,000–30,000 K near the end, when the light runs fastest. The speeds in this project's box, put into their formula, give about 20,400 K early and 26,900 K at the end, and χ² rises to 91.6. The box may overstate this: with cells twice as large its fronts run 1.4–1.7 times faster. Zeng & Hirata 2021 find that gas behind the fastest fronts ends up to 20% cooler than such calculations say, but only for speeds above about 30,000 km/s, which few cells reach.

These choices were changed without a new fit, for the sources of the best fit:

| Choice | T0 at z = 4.2, 4.6, 5.0 (K) | χ² of the temperatures (14) |
|---|---|---|
| **Main** | **10,730, 10,070, 10,280** | **13.8** |
| No helium bubbles at all | 10,240, 9,840, 10,170 | 11.2 |
| Bubbles take the photons up to 100 eV, not 150 | 11,450, 10,510, 10,530 | 19.0 |
| Bubbles take the photons up to 300 eV | 9,970, 9,700, 10,120 | 10.0 |
| Dates weighted by mass, not by volume | 10,310, 9,520, 9,550 | 10.3 |

The dates by mass would help, because dense gas is ionized first. But the temperatures are for gas at average density, and in the box that gas is ionized at z = 6.71 on average, close to the average over volume (6.82) and later than that over mass (7.16). So the volume is the right weight.

## Is the gas too hot, or the measurement too cold?

The largest conflict is with Boera et al. 2019, who find 8,130, 7,310 and 7,370 K at z = 4.2, 4.6 and 5.0 from the finest structure in quasar spectra. The model's gas lies 1.9, 2.1 and 1.7σ above them. It agrees with Becker et al. 2011 (1.0 and 0.8σ) and with Gaikwad et al. 2020 at z = 5.4–5.8 (within 0.4σ).

**Smoothing does not explain it.** Gas pressure also smooths the gas, and Boera et al. measure both effects together. The heat that the mix has taken up since it was ionized is 6.9, 6.2 and 4.4 eV per proton mass. Compared with their joint limits, the model lies 2.5–2.6σ away at all three redshifts (the square root of Δχ², where 2.45 is the edge of the 95% region for two numbers). One gas with a free date does little better (1.9–2.1).

**Patches do not explain it either.** Hot patches let more light through and count more in a spectrum. If each patch counts with the square of its transmission, a spectrum would show 11,210, 10,850 and 11,960 K instead of the averages above, which makes the difference larger. The rate that follows from the same absorption changes by 2% or less.

**Other groups' late reionization has the same conflict.** Their simulations are independent of this project:

- Molaro et al. 2022 ionize hydrogen in patches with an end at z = 5.3 and have 10,545 K at z = 4.6 (this fit: 10,070 K). They note a difference of 2–2.5σ to Boera et al.
- Wu et al. 2019 compare their simulations with Boera et al.'s spectra directly and not with the temperatures. There the models with a midpoint at z = 6.7–8 and 10,100–12,900 K at z = 5 fit as well as or better than those ionized at once at z = 8–12 with 9,400–10,500 K, and the authors put the midpoint at z ≤ 8 with 2.5σ. This fit has z = 6.99. Their comparison leaves out the smallest scales. With those included no model fits well.
- Garcia-Gallego et al. 2026 reanalyze Boera et al.'s spectra at z = 5.0 with other simulations. Their 95% region reaches up to 9,810 K for a smoothing of 4.5 eV per proton mass and up to 10,460 K for 4.0. This fit has 10,280 K and 4.4 eV, just outside. With 17,500 K behind the fronts it would have 9,660 K.

So the published step from the spectra to a temperature may be part of the problem. This check cannot decide it, because it does not simulate the spectra.

## After helium: gas that is too hot

The mix can be followed to later times that were not fitted. There quasars ionize the last helium, between z = 3.8 and 3.1 in this fit.

| z | 4.0 | 3.8 | 3.6 | 3.4 | 3.2 | 3.0 | 2.8 | 2.4 | 2.0 |
|---|---|---|---|---|---|---|---|---|---|
| Helium that has lost both electrons | 22% | 31% | 44% | 62% | 87% | 100% | 100% | 100% | 100% |
| T0 (K) | 11,560 | 12,810 | 14,650 | 16,950 | 19,450 | 19,330 | 17,980 | 15,510 | 13,330 |

| Measured temperatures, not fitted | Model over measured | χ² (points) | One parcel, last fit |
|---|---|---|---|
| Hiss et al. 2018, z = 2.0–3.4 | 1.11 | 22.0 (8) | 13.6 |
| Gaikwad et al. 2021, z = 2.0–3.8 | 1.35 | 126.7 (10) | 96.5 |
| Walther et al. 2019, z = 1.8–5.4 | 1.58 | 276.0 (16) | 246.9 |

**Following the patches makes this worse, not better.** The model ionizes most helium within a short time, late enough that the gas cannot cool before z = 3. Two things are known to be wrong with helium in this model: it finishes at z = 3.11, earlier than Gaikwad et al. 2025's 60% that is left at z = 3.16 allows, and its gas is too hot afterwards. They have two causes, as [HELIUM_END.md](HELIUM_END.md) shows.

## Against data that were not fitted

| Check | Last fit | This fit |
|---|---|---|
| Path, Worseck et al. 2014 (3, z = 4.56–5.16) | χ² 2.0 | 1.9 |
| Path at z = 6 from older analyses, Becker et al. 2021 and Satyavolu et al. 2024 | +2.4σ and +1.9σ | +2.4σ and +1.8σ |
| Mean free path that Gaikwad et al. 2023 infer from the forest (12, z = 4.9–6.0) | χ² 1.4 | 1.5 |
| Clouds with an optical depth above 1 at z = 2.7–5.7, Songaila & Cowie 2010 (5) | χ² 15.4 | 15.5 |
| Mean Lyman-α absorption at z = 2.05–4.15 over DESI's | 0.87–1.10 | 0.87–1.12 |
| Escape fraction of galaxies at z = 3, Pahl et al. 2021: 0.06 ± 0.01 | 0.064 (+0.4σ) | 0.055 (−0.5σ) |
| Emissivity, Becker & Bolton 2013 (4), Becker et al. 2021 (2), Gaikwad et al. 2023 (12) | χ² 0.3, 6.8, 0.5 | 0.4, 7.7, 0.6 |
| Neutral share, four limits from dark gaps, Zhu et al. 2022 and 2024 | all agree | all agree |
| **Neutral share at z = 5.6, Spina et al. 2024: 19 ± 7%** | 3.4% (−2.2σ) | 4.3% (−2.1σ) |
| Neutral share, the alternative set B of [IONIZING_SOURCES.md](IONIZING_SOURCES.md) (6) | χ² 9.4 | 9.8 |
| He II fraction at z = 3.16, Gaikwad et al. 2025: 0.60 (+0.12, −0.17) | 0.06 (−3.1σ) | 0.08 (−3.0σ) |

## Numerics

- Three starts, with κ of 0.5, 1.63 and 3, end at χ² 83.46.
- With 70, 140 and 210 steps per factor of four in 1 + z and in photon energy, the end is z = 5.22, 5.20 and 5.19, and the rate at z = 5.0 is 0.617, 0.602 and 0.597. The fits use 70, the best fit is given at 140.
- The parcels were solved in the light of the last fit. With the light of the new one the gas changes by 0.7% or less.
- A mix with all gas at one date gives back that parcel within 0.3% (a test, for 12 dates).
- The run took about 40 minutes with four workers on a four-core Linux container (Python 3.13.18, camb 2.0.5, numpy 2.5.5, scipy 1.18.1). It was stopped once by hand after 151 of the 365 parcels, to add temperatures at more redshifts to the record, and continued from the file that `--cache FILE` keeps.
- `python -m validation.verify_release` recomputes two of the parcels, the light split and the residuals at the stored best fit (relative tolerance 10⁻⁶), and checks that no start or profile point has a lower χ². It does not run the fits or boxes again.

## Limits

- **One temperature behind all fronts** in the main fit. It should depend on their speed and on the color of the light.
- **Helium bubbles are switched on at once** and are placed without regard to the density or to the date of the hydrogen. The division at 150 eV is a convention, and the second table above shows what it changes.
- **The dates come from the volume, not from each patch's own density.** In the box dense gas is ionized earlier (0.9 in redshift for each factor of 2.7 in density). That lowers γ and is left out.
- **No simulated spectra.** The comparison with Boera et al. uses their published temperatures and limits. The joint limits were read from the vector graphics of their figure.
- **The box of the dates used the sources of the last fit.** Its map is an example and not a map of the real sky.
- The other limits of [RATE_TEMPERATURE.md](RATE_TEMPERATURE.md#limits) and [ISLAND_SIZES.md](ISLAND_SIZES.md#limits) apply.
- The fit ran on Linux. Windows runs are listed in [HANDOFF.md](../HANDOFF.md).

## What would settle it

- **The heat of helium reionization**: what share of space the quasars' bubbles fill and how much heat each photon leaves, tested against the temperatures at z = 2–3.8. [HELIUM_END.md](HELIUM_END.md) does this.
- **Fronts that heat gas by their speed**, from a box with finer cells, instead of one number.
- **Simulated spectra of the patchy gas**, compared with Boera et al.'s power spectrum itself. That would tell whether the gas is too hot or the published temperatures are too low.

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt):

    python -m validation.gas_mix_check --cache ../scratch/gas_mix.jsonl
    python -m unittest tests.test_gas_mix

## Sources

All were read on arXiv, in the parts named.

- Upton Sanderbeck, D'Aloisio & McQuinn 2016, arXiv:1511.05992, the sections on photoheating and on He II reionization: gas parcels with their own dates, bubbles and hard photons.
- D'Aloisio, McQuinn, Maupin et al. 2019, arXiv:1807.09282, Eq. 4, Table 2 and the figures of the distributions: temperature behind a front of a given speed.
- Zeng & Hirata 2021, arXiv:2007.02940: fronts that are not in balance.
- Boera, Becker, Bolton & Nasir 2019, doi:10.3847/1538-4357/aafee4, arXiv:1809.06980: temperatures and their joint limits with the smoothing.
- Wu, McQuinn, Kannan et al. 2019, arXiv:1907.04860, Tables 1–3 and the sections on the power spectrum: simulations against the spectra.
- Molaro, Iršič, Bolton et al. 2022, arXiv:2109.06897, Table 1 and the section on the simulations: late reionization in patches.
- Garcia-Gallego, Iršič, Haehnelt et al. 2026, arXiv:2510.00107, the figure of temperature and smoothing at z = 5.0.
- Becker et al. 2011, Gaikwad et al. 2020 and 2021, Hiss et al. 2018, Walther et al. 2019: temperatures, as listed in [IGM.md](IGM.md) and [RATE_TEMPERATURE.md](RATE_TEMPERATURE.md#sources).
- The other data are listed in [RATE_TEMPERATURE.md](RATE_TEMPERATURE.md#sources) and [RATE_GAP.md](RATE_GAP.md#sources).
