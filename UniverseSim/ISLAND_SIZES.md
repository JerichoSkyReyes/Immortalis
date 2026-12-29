# How large the last patches of neutral gas are

[See it drawn](runs/EarlyUniverse.html#fit) · [Plain-language guide](../GUIDE.md#the-ultraviolet-background) · [Neutral share through time](runs/early_universe/forest_fit.csv) · [Slices of the box](runs/early_universe/neutral_islands.csv) · [Record](runs/island_size_check.json)

In [PHOTON_COUNT.md](PHOTON_COUNT.md) the last 0.1% of neutral hydrogen lasted until z = 4.96. That end was marked as the weak spot, because all islands of neutral gas had one radius, fitted to the data. Since 27 December 2026 [validation/island_box.py](validation/island_box.py) lets the light of the fitted galaxies and quasars eat into a box of gas, and [validation/island_size_check.py](validation/island_size_check.py) puts the sizes that come out into the model and fits the sources again. The results are recorded in [runs/island_size_check.json](runs/island_size_check.json).

> **Update, 29 December 2026.** [RATE_GAP.md](RATE_GAP.md) looks into the hydrogen rate, which this fit has 16% too low. Part of the gap was in the measurement. With newer absorption data the fit improves to χ² 58.1 and the gap falls to 10%. The sizes below stay the same, and the last neutral hydrogen goes at z = 5.10. [RATE_TEMPERATURE.md](RATE_TEMPERATURE.md) then puts all early rates on one gas temperature, and the end moves to z = 5.25. [GAS_MIX.md](GAS_MIX.md) follows the gas patch by patch, and the end is at z = 5.20. The page draws a later fit, now that of [HELIUM_SPECTRA.md](HELIUM_SPECTRA.md). The numbers below are those of 27 December.

**In short.** The neutral gas now has the sizes that a simulated box gives it, and the size of the hydrogen islands is not fitted any more. The end of hydrogen reionization moves from z = 4.96 to 5.11 (5.0–5.4 for islands of 1.4 to 0.5 times the size). Published simulations that fit the same kind of spectra end at z = 5.2–5.4, so it is closer but still late. The guess behind this check, that one size for all islands makes the end late, turned out to be only part of it. In the box the islands shrink from a radius of 11.7 comoving Mpc at 50% neutral to 6.4 at 1%, but most of the time they are larger than the 6.0 fitted before, which alone would make the end later. What brings it forward is that the last islands hold only 60% of the usual number of atoms, and that clouds in small closed bubbles take no light from afar. With unchanged galaxies the end would be at z = 5.30. But then there is too much light at z = 5–6, so the fit gives early galaxies less of it and takes back half of the change. The fit is as good as before (χ² 60.6 for 91 points) with ten free numbers instead of eleven. The largest open choice is which galaxies give the light: if only the larger ones did, the islands would be a third larger and the end at z = 4.96.

## What was assumed before

Light can only ionize neutral gas that it hits. How much it hits depends on how the neutral gas is cut up. One large island catches less light than many small ones with the same volume. The last report described this with spheres of one radius, 6.0 comoving Mpc (allowed: 3.2–9.0). Three things were left out:

1. Islands get smaller while light eats into them. A fixed radius keeps the last ones too large, so they catch too little light and last too long.
2. The gas that is ionized last holds fewer atoms than average, because galaxies form where there is much gas and their surroundings are ionized first. So the last islands need fewer photons for their volume.
3. While much of space is neutral, some of the ionized gas sits in small bubbles that light from far away does not reach.

## The box

The box holds gas in 192³ cells and is 300 comoving Mpc wide, so a cell is 1.6 Mpc.

- **Gas.** Its density is random, with the strength of the fluctuations that CAMB calculates for each size. It is made lognormal, so that no cell holds less than nothing, and is held at its state at z = 6.5. Four boxes with different random numbers are averaged.
- **Galaxies.** Light starts where matter has collapsed into halos of more than 10⁹ solar masses, counted cell by cell with the extended Press-Schechter formula. The total is set to the photons that the fitted model gives off at that time.
- **Clouds.** Ionized cells take up light like the fitted model's gas clouds. In a cell with less light they take more, by the same rule as in the model (Γ^−0.67).
- **Light.** It goes out along eight directions, turned at every step. A neutral cell takes all light that enters it until it has had one photon for each hydrogen and helium atom. After that the light passes.

The box then tells the model three numbers for every neutral share of space: the radius of spheres that would catch as much light, the share of atoms in the neutral gas and the share of the ionized gas that lies open to the light. The option is called `island_history` in [immortalis/uv_background.py](immortalis/uv_background.py). The size of the islands is then no longer fitted, which leaves ten free numbers.

The box needs the fitted sources, and the fit needs the box, so the check goes round. The box ran with the last fit, the model was fitted, the box ran with the new sources, everything was fitted again, and the box ran a third time with the final fit to see whether anything still moves.

The data are the 91 points of [PHOTON_COUNT.md](PHOTON_COUNT.md).

## Result

### What the box shows

These numbers go into the fit. Sizes are in today's units (comoving Mpc).

| Space still neutral | Radius of spheres that catch as much light | Density of the neutral gas, average = 1 | Ionized gas open to the light | Mean distance from inside an island to its edge |
|---|---|---|---|---|
| 50% | 11.7 | 0.76 | 67% | 16.9 |
| 30% | 10.8 | 0.70 | 80% | 11.8 |
| 10% | 8.6 | 0.65 | 93% | 8.3 |
| 5% | 7.7 | 0.64 | 97% | 7.4 |
| 1% | 6.4 | 0.61 | 99% | 6.4 |
| 0.1% | 4.9 | 0.59 | 100% | 5.4 |

- **The islands shrink, but slowly.** From 10% to 1% neutral their radius falls by a quarter. Xu et al. 2017 also find that the size of the islands "decreases very slowly".
- **The last neutral gas is thin.** It holds about 60% of the atoms that gas of average density would hold.
- **Gas beside an island gets 40–50% of the mean light.**
- **Published simulations have islands of similar size.** Giri et al. 2019 most often find 10 Mpc from inside to the edge at 5–10% neutral, where the box has 7–8 on average. Xu et al. 2017 give a scale of about 10 Mpc at 16%, 10% and 1.4%, where the box has 9, 8 and 7. Giri et al. 2024 find 3.2–3.6 Mpc on average at 0.01%, and the box still has 4.7 at 0.03%.

### What each part does to the end

The first table keeps the galaxies, quasars and clouds of the last fit and changes the neutral gas step by step. The dates are the redshifts at which 50%, 5% and 0.1% of space are still neutral, and 0.1% is called the end.

| Neutral gas | Half neutral | 5% | 0.1% (end) | Neutral at z = 5.6 | χ² |
|---|---|---|---|---|---|
| One radius of 6.0 Mpc, as fitted before | 7.27 | 5.56 | 4.99 | 5.8% | 59.8 |
| + sizes of the box | 7.04 | 5.35 | 4.85 | 10.8% | 62.8 |
| + thin gas | 6.76 | 5.49 | 5.11 | 8.1% | 59.9 |
| **+ closed bubbles** | **7.11** | **5.75** | **5.30** | **2.2%** | **65.1** |

- **Sizes alone make the end later, not sooner.** The islands shrink, but down to about 0.5% neutral they are larger than the 6.0 Mpc fitted before. So the guess behind this check, that one size for all is what makes the tail long, is wrong as it stood.
- **Thin gas** moves the end by 0.26. The last islands need fewer photons than their volume suggests.
- **Closed bubbles** move it by another 0.19. Clouds in small bubbles take no light that comes from far away, so more is left for the neutral gas.
- **Together the end moves from z = 4.99 to 5.30** with the same sources.

### The fits

| Fit | Half neutral | 5% | End | Neutral at z = 5.6 | Island radius at 10% neutral, comoving Mpc | χ² (points, parameters) |
|---|---|---|---|---|---|---|
| Last fit, one radius | 7.24 | 5.54 | 4.98 | 6% | 6.0 (fitted) | 59.5 (91, 11) |
| **Sizes of the box** | **6.88** | **5.56** | **5.14** | **6%** | **8.6 (from the box)** | **60.6 (91, 10)** |
| Sizes of the box times a free number | 6.91 | 5.67 | 5.29 | 3% | 6.0 | 60.2 (91, 11) |

- **The fit takes back half of the change.** With the old sources and the new islands there is too much light at z = 5–6. It gets too far (χ² of the early paths 3.8 instead of 1.1), and hydrogen is ionized too often (4.6 instead of 0.6 for Gaikwad et al. 2023's rates). So the fit gives less light early on, and the end comes back from z = 5.30 to 5.14.
- **The fit is as good as before with one number less.** χ² is 60.6 with ten free numbers. Chance alone gives that or more 96% of the time.
- **The data allow smaller islands, but not much larger ones.** With 0.5 and 0.7 times the size of the box χ² is 60.2, with 1.4 times 62.7 and with twice the size 68.4. The end goes from z = 5.42 to 5.30, 5.14, 4.99 and 4.83 along this row.
- **Box and fit agree with each other.** Run with the final fit, the box has the same radius as the one before it (8.62 Mpc both times). Its share of neutral gas stays within 1.1 points of the fit's at every redshift from 12 to 5.3. The end is z = 5.15 in the box and 5.11 in the fit.

These dates come from the resolution at which the models are fitted. At twice that resolution the best fit has 6.5% neutral at z = 5.6 and ends at z = 5.11.

### Against other studies

| | Half neutral | 5% | End | Neutral at z = 5.6 |
|---|---|---|---|---|
| Last fit | 7.24 | 5.52 | 4.96 | 6.6% |
| **This fit** (range for 0.5–1.4 times the size) | **6.88** (6.88–6.94) | **5.54** (5.5–5.8) | **5.11** (5.0–5.4) | **6.5%** (2–8%) |
| Hashemi et al. 2026, best of four simulations | 7.2 | | 5.3 | |
| Keating et al. 2019, one simulation | 6.7 | | 5.2 | |
| Maity et al. 2026, closest of six simulations | | | 5.4 | |
| Qin & Wyithe 2026, their models | 6.2–6.9 | 5.36–5.57 | | |
| Spina et al. 2024 | | | | 19 ± 7% |

- **The end is closer to these studies and still later than the simulations fitted to the same kind of spectra.** They end at z = 5.2–5.4. That is inside the range that smaller islands would give.
- **Less is left after z = 5.3.** The fit has 1.1% neutral at z = 5.3 and 0.4% at z = 5.2, where the last one had 1.8% and 0.9%. Bosman et al. 2022 need no islands at z ≤ 5.2.
- **Half of space is neutral later than in the last fit**, at z = 6.9 instead of 7.2. That now lies in Qin & Wyithe's range.

Limits from the dark gaps in quasar spectra, none of them fitted. They come from partly the same quasars as the fitted ones.

| z | Study | Measured | Last fit | This fit |
|---|---|---|---|---|
| 5.55 | Zhu et al. 2022 | at most 5% (+4) | 5.6% | 5.3% |
| 5.75 | Zhu et al. 2022 | at most 17% (+5) | 10.1% | 10.9% |
| 5.8 | Zhu et al. 2024 | at least 6.1% (−3.9) | 11.4% | 12.5% |
| 5.95 | Zhu et al. 2022 | at most 29% (+9) | 15.4% | 17.7% |
| 5.6 | Spina et al. 2024 | 19 ± 7% | 6.6% (−1.8σ) | 6.5% (−1.8σ) |

The fit agrees with all four limits. Spina et al.'s value and Zhu et al. 2022's limit at almost the same redshift pull in opposite directions, and the fit sits closer to the limit.

### Parameters

| Parameter | Best fit | 68% range | Last fit |
|---|---|---|---|
| Escape fraction of galaxies at z = 6 | 0.139 | 0.129–0.151 | 0.152 (0.140–0.164) |
| Its evolution κ | 1.85 | 1.54–2.16 | 2.00 (1.68–2.31) |
| Share of quasar light that escapes, s_q | 0.33 | 0.30–0.37 | 0.34 (0.31–0.38) |
| Quasar index α | 1.28 | 1.17–1.40 | 1.29 (1.18–1.41) |
| Radius of the hydrogen islands at 10% neutral (comoving Mpc) | 8.6 | from the box | 6.0 (3.2–9.0) |
| Small clouds at z = 3.5, d and s | 0.10, 0.15 | ± 0.04, ± 0.35 | 0.09, 0.09 |
| Middle clouds at z = 3.5, d and s | 0.12, −4.25 | ± 0.17, ± 1.38 | 0.13, −4.10 |
| Thick clouds at z = 3.5, d and s | 0.11, −0.24 | ± 0.04, ± 0.32 | 0.11, −0.25 |

The range of κ comes from fits with κ held. The others come from the curvature of χ² at the best fit and are less exact. Galaxies give a little less light early on, 14% escapes at z = 6 instead of 15% and 32% at z = 10 instead of 37%. At z = 3 it stays at 4.9%. The sources have given off 1.0 photons per baryon by z = 5.9 and 1.4 by the end, against 1.1 and 1.7 in the last fit. Quasars and gas clouds barely change.

### Variants of the box

How the box changes when one choice is changed. Each is compared with a box of the same random numbers.

| Choice | Radius at 10% neutral | Shift of the end in the box |
|---|---|---|
| Light only from halos above 10¹⁰ solar masses (10⁹ above) | 1.35 times | −0.29 |
| Light from halos above 10⁸ solar masses | 0.77 times | +0.21 |
| Clouds that do not answer to the light | 0.85 times | +0.04 |
| Box half as wide, same cells | 0.84 times | +0.07 |
| Cells half as wide, in the smaller box | 0.94 times | −0.02 |
| Cells twice as wide | 0.99 times | +0.06 |
| Gas held at its state at z = 9 | 1.01 times | −0.07 |
| Steps half as long | 0.98 times | 0.00 |
| 24 directions of light instead of 8 | 1.00 times | +0.01 |

**The galaxies matter most.** Large halos are rare and lie in groups, so they blow large bubbles and leave large islands. The cells, the steps and the directions change the radius by at most 6%. The mean distance to the edge depends more on the cells, 8.3 Mpc against 11.7 with cells twice as wide, so it is only a rough comparison with other simulations.

### Variants of the fit

Each is one fit from the best fit with one choice changed.

| Variant | Half neutral | 5% | End | Neutral at z = 5.6 | Escape of galaxies at z = 3 | χ² (points) |
|---|---|---|---|---|---|---|
| Best fit | 6.88 | 5.56 | 5.14 | 6% | 0.049 | 60.6 (91) |
| Islands of the box with halos above 10¹⁰ solar masses | 6.87 | 5.43 | 4.96 | 9% | 0.043 | 62.1 (91) |
| Islands of the box with cells half as wide | 6.88 | 5.57 | 5.17 | 6% | 0.049 | 60.1 (91) |
| All ionized gas open to the light | 6.83 | 5.53 | 5.13 | 7% | 0.045 | 59.4 (91) |
| Neutral gas as Spina et al. 2024 | 6.80 | 5.50 | 5.09 | 8% | 0.051 | 63.7 (88) |
| McGreer et al. 2015's limits on neutral gas | 7.00 | 5.64 | 5.20 | 4% | 0.048 | 62.9 (89) |
| Clouds answer with half the power (ξ = 0.33) | 6.71 | 5.51 | 5.12 | 8% | 0.050 | 65.7 (91) |
| Zhu et al. 2023's paths, same quasars | 6.78 | 5.50 | 5.09 | 8% | 0.054 | 66.2 (91) |
| Without the counts of thick clouds | 6.81 | 5.53 | 5.12 | 7% | 0.048 | 48.3 (80) |
| Shen et al. 2020's quasars | 6.86 | 5.54 | 5.12 | 6% | 0.049 | 68.0 (91) |
| Galaxy spectral index 1 | 6.94 | 5.67 | 5.27 | 3% | 0.063 | 62.2 (91) |
| Without Gaikwad et al. 2023's rates | 6.94 | 5.62 | 5.19 | 5% | 0.053 | 59.0 (79) |

In every variant the end lies between z = 4.96 and 5.27, and 3–9% of space is neutral at z = 5.6. In the last report the end ran from 4.7 to 5.2.

## Against data that were not fitted

| Check | Last fit | This fit |
|---|---|---|
| Path, Worseck et al. 2014 (3, z = 4.56–5.16): 22.6 ± 2.3, 15.3 ± 1.8, 10.5 ± 1.6 | χ² 1.8 | 1.7 (19.9, 14.5, 9.8) |
| Path at z = 6 from the older analyses of partly the same quasars: 0.76 (+0.66, −0.46), Becker et al. 2021, and 1.48 (+0.47, −0.52), Satyavolu et al. 2024 | 2.20 (+2.2σ and +1.5σ) | 2.21 (+2.2σ and +1.5σ) |
| Mean free path that Gaikwad et al. 2023 infer from the Lyman-α forest (12, z = 4.9–6.0) | χ² 2.9 | 2.1 |
| Clouds with an optical depth above 1 at z = 2.7–5.7, Songaila & Cowie 2010 (5) | χ² 15.2 | 15.5 |
| Clouds with an optical depth of 0.5–2 at z = 2.2, O'Meara et al. 2013: 1.01 (+0.28, −0.33) | 1.04 | 1.06 |
| Mean Lyman-α absorption at z = 2.05–4.15 over DESI's | 0.88–1.08 | 0.87–1.10 |
| Escape fraction of galaxies at z = 3, Pahl et al. 2021: 0.06 ± 0.01 | 0.050 (−1.0σ) | 0.049 (−1.1σ) |
| Emissivity, Becker & Bolton 2013 (4), Becker et al. 2021 (2), Gaikwad et al. 2023 (12) | χ² 0.5, 7.9, 0.6 | 0.6, 8.9, 1.8 |
| He II fraction at z = 3.16, Gaikwad et al. 2025: 0.60 (+0.12, −0.17) | 0.09 (−2.9σ) | 0.10 (−2.9σ) |

What is still wrong:

- **The end** is still 0.1–0.3 in redshift later than in the simulations named above.
- **The neutral share at z = 5.6** is a third of Spina et al.'s, as before.
- **The hydrogen rate** got worse. It lies 16% below Becker & Bolton 2013's on average (14% in the last fit) and 32% at z = 4.75 (29%).
- **The path at z = 6** is longer than the older measurements by 1.5–2.2σ.
- **Helium** ends its reionization at z = 3.10, too early, as before.
- **Clouds at z < 1.8** are 1.3–2.1 times as common as counted.
- **The gas** is slightly hotter at z = 4–5. Boera et al. 2019's temperatures go from 3.6σ to 3.8σ.

## Numerics

- Three starts, with κ of 0.5, 1.85 and 3, end at χ² 60.64–60.66.
- With `island_history` left out, every stored number of the earlier checks stays the same.
- The model with a history of islands conserves photons within 2% at a coarse resolution (a test), and the box finds 99.8–99.95% of the light that its galaxies give off.
- With 70, 140 and 210 steps per factor of four in 1 + z and in photon energy, the end is z = 5.14, 5.11 and 5.10, and the neutral share at z = 5.6 is 6.0, 6.5 and 6.8%. The fits use 70.
- Four boxes with different random numbers scatter by 7% in radius at 10% neutral and by 14% at 1%, and their ends lie between z = 5.12 and 5.21.
- The radius of the fit's first box, made with the last fit's sources, was 8.73 Mpc. The two boxes after it have 8.62.
- The 32 boxes, 24 fits, the dates and one full-resolution model take a little over an hour with four workers on a four-core Linux container (Python 3.13.18, numpy 2.5.5, scipy 1.18.1). The run was interrupted twice and continued from the file that `--cache FILE` keeps.
- `python -m validation.verify_release` recomputes the table of islands from the stored boxes and the residuals at the stored best fit (relative tolerance 10⁻⁶), and checks that no start or κ profile point has a lower χ². It does not run the boxes again.

## Limits

- **The box is simple.** It has no gas that moves, no hard photons that pass through a neutral cell, and light crosses it at once. Its cells of 1.6 Mpc are larger than most gas clouds and galaxies, which enter only as averages.
- **Which galaxies give the light** is the largest open choice. Halos of more than 10⁹ solar masses all shine in proportion to their mass here. Fewer and larger ones make larger islands and a later end, as the variants show.
- **The gas is held at its state at z = 6.5.** Otherwise neutral atoms would get lost between cells that do not move. With the state at z = 9 the radius changes by 1%.
- **One mean light for the clouds and the rates.** The box shows that gas next to an island gets about half of the mean light. The model keeps one light for all ionized gas and only takes over how much light the islands catch.
- **The very last islands are as small as the cells.** Below about 0.1% neutral the box says little, so the model keeps the radius it has at 0.1%.
- **Helium's islands** still have one radius, which matters at z ≈ 3–4.
- **The date still rests on few data after z = 5.3**, as in the last report.
- The other limits of [PHOTON_COUNT.md](PHOTON_COUNT.md#limits) apply.
- The fit ran on Linux. Windows runs are listed in [HANDOFF.md](../HANDOFF.md).

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt):

    python -m validation.island_size_check --cache ../scratch/island_size.jsonl
    python -m unittest tests.test_island_sizes

## Sources

All were read on arXiv, in the parts named.

- Giri, Bianco, Schaeffer et al. 2024, doi:10.1093/mnras/stae1999, arXiv:2403.04838, Sect. 3 and Fig. 5: sizes of the last neutral islands in a simulation 298 Mpc wide.
- Giri, Mellema, Aldheimer et al. 2019, doi:10.1093/mnras/stz2224, arXiv:1903.01294, Sect. 4 and Fig. 4: sizes when 5–10% of space is neutral.
- Xu, Yue & Chen 2017, doi:10.1017/S174392131701153X, arXiv:1801.04038: size of the islands while they shrink. A conference paper.
- Keating, Weinberger, Kulkarni et al. 2019, doi:10.1093/mnras/stz3083, arXiv:1905.12640, Sect. 3: dates in a simulation fitted to the forest, and that the last islands lie where there is little gas.
- Maity, Davies, Spina et al. 2026, doi:10.1051/0004-6361/202659243, arXiv:2602.00301, abstract and conclusions: dark gaps in the forest, compared with six simulations.
- Zhu, Becker, Bosman et al. 2022, doi:10.3847/1538-4357/ac6e60, arXiv:2205.04569, Sect. 3.3: upper limits on neutral gas from dark gaps in the Lyman-β forest.
- Zhu, Becker, Bosman et al. 2024, doi:10.1093/mnrasl/slae061, arXiv:2405.12275, abstract and Sect. 3: lower limit from the edges of dark gaps.
- Spina et al. 2024, Hashemi et al. 2026, Qin & Wyithe 2026, Bosman et al. 2022 and Davies et al. 2025: see [PHOTON_COUNT.md](PHOTON_COUNT.md#sources).
- The other data are listed in [EARLY_PATHS.md](EARLY_PATHS.md#sources) and [SMALL_CLOUDS.md](SMALL_CLOUDS.md#sources).
