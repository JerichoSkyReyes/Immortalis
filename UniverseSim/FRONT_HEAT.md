# How hot does the first light make the gas?

[See it drawn](runs/EarlyUniverse.html#temperature) · [Plain-language guide](../GUIDE.md#the-ultraviolet-background) · [The heat through time](runs/early_universe/front_heat.csv) · [Record](runs/front_heat_check.json)

Light that ionizes gas also heats it. The fits of this project had assumed that hydrogen has 20,000 K right after the edge of an ionized region has passed. With that number free, the measurements asked for about 15,000 K ([GAS_MIX.md](GAS_MIX.md), [HELIUM_SPECTRA.md](HELIUM_SPECTRA.md)). Since 31 December 2026 [validation/front_heat_check.py](validation/front_heat_check.py) calculates the heat instead, from the light that reaches the edges in the project's own box, and fits the model again with it. The results are recorded in [runs/front_heat_check.json](runs/front_heat_check.json).

**In short.** The assumption was about right, and the wish for less heat does not go away. The calculation gives 19,950 K at z = 9, 19,460 K at z = 7 and 24,470 K at z = 5.4, near the end. Nothing about it is tuned to the measured gas. The fit hardly moves: the same 121 points have χ² 101.9 (99.7 with 20,000 K), the last helium goes at z = 2.63 and the last neutral hydrogen at z = 5.18 (5.19 before). If the calculated heat may be multiplied by a free number, the measurements choose 0.68 (0.60–0.77), 3σ less than calculated.

Two thirds of that wish come from measured hydrogen rates and one third from measured temperatures. The rates depend on how warm the gas is, and the model has 10% too much light at z = 4.75 and 10–21% too much at z = 5.7–6.1. Cooler gas would bring the two together, but so would less light. Which of them is wrong cannot be told yet.

## What happens at the edge

At the edge of an ionized region light meets neutral gas. Each photon frees one electron, from hydrogen (13.6 eV) or from helium (24.6 eV), and leaves the rest of its energy as heat. Before the gas is fully ionized it loses part of that heat again: electrons hit the atoms that are left and make them shine. The brighter the light, the sooner the last atoms are gone and the hotter the gas stays.

[front_heat.py](validation/front_heat.py) follows a row of gas cells while such an edge passes. D'Aloisio et al. 2019 did this with their own code and published a formula. For light like theirs, a beam whose photons fall as ν^−1.5, the two agree within 0.4% between 300 and 10,000 km/s:

| Speed of the edge (km/s) | 100 | 300 | 1,000 | 3,000 | 10,000 | 30,000 |
|---|---|---|---|---|---|---|
| Their formula (K) | 14,250 | 15,730 | 18,360 | 21,770 | 26,410 | 30,690 |
| **This check (K)** | **13,780** | **15,670** | **18,410** | **21,770** | **26,410** | **30,350** |
| Harder light, ν^−0.5 | 13,940 | 15,930 | 18,820 | 22,460 | 28,220 | 35,290 |
| Softer light, ν^−2.5 | 13,650 | 15,420 | 17,820 | 20,150 | 22,050 | 22,920 |
| Light from half of the sky, equally bright | 13,660 | 15,500 | 18,130 | 21,310 | 25,790 | 29,840 |

At 10,000 km/s they find 1,600 K more for the harder light and 4,200 K less for the softer. This check gives 1,810 K more and 4,360 K less. Below 1,000 km/s the color matters little, because the shining atoms carry the extra heat away.

What counts is how bright the light is for each atom. For a beam that is the speed of the edge itself. Light that comes from half of the sky moves the edge half as fast, but at the same brightness it leaves gas that is only 1–2% cooler. So the tables that the fits use run over brightness, written as a speed: the photons that arrive from all sides per second and cm², for each atom per cm³.

## How much light reaches the edge

[ISLAND_SIZES.md](ISLAND_SIZES.md) has a box in which the light of the fitted galaxies and quasars ionizes gas cell by cell. For this check it was run with finer cells, 0.78 comoving Mpc in a box of 150 Mpc, with four sets of random numbers. Every time a cell is ionized, the light in front of it is noted.

| Space still neutral | 90% | 70% | 50% | 30% | 10% | 5% | 1% |
|---|---|---|---|---|---|---|---|
| Redshift | 8.95 | 7.84 | 6.94 | 6.32 | 5.83 | 5.68 | 5.47 |
| Mean light in the ionized gas (km/s) | 5,030 | 4,870 | 6,270 | 9,440 | 16,210 | 20,160 | 28,590 |
| **Light at the edges over that mean** | **0.21** | **0.22** | **0.23** | **0.24** | **0.27** | **0.28** | **0.29** |
| Two thirds of the cells lie within a factor of | 4.6 | 3.9 | 3.5 | 3.3 | 2.7 | 2.5 | 2.1 |
| Gas that is ionized by galaxies in its own cell | 32% | 22% | 13% | 7% | 3% | 2% | 1% |

**The edges see about a quarter of the mean light.** Most of the light is near bright sources, and the edge is where it runs out. With the mean light in its place, the gas would come out 14–25% hotter between z = 5.2 and 10, for example with 28,480 K instead of 24,470 K at z = 5.4.

The temperature follows the light only slowly, about as its power 0.15. So the choices in the box change the heat less than they change the light. The mean light in the ionized gas comes from the model that is being fitted, and the box gives the share of it that reaches the edges:

| Box, and what it is compared with | That share at 90%, 50% and 10% neutral | Heat of the fit at z = 9, 7 and 5.4 |
|---|---|---|
| Cells of 1.56 Mpc instead of 0.78 | 0.70, 1.04, 1.10 times | −4, +0.3, +2% |
| Cells of 0.52 Mpc instead of 0.78, both in a box of 100 Mpc | 1.22, 0.96, 0.96 times | +2, −1, −2% |
| 24 directions of light instead of 12 | 1.00, 0.99, 0.98 times | +0.2, −0.3, −0.4% |
| Steps half as long | 0.93, 0.95, 0.88 times | −1, −1, −1% |
| Light only from halos above 10¹⁰ solar masses instead of 10⁹ | 4.2, 1.9, 1.4 times | +17, +9, +3% |

Only the last one matters: which galaxies shine.

## The heat through time

Each trial model of the fit gives the heat from its own light at every date. In the best fit it is:

| z | 12 | 10 | 9 | 8 | 7 | 6.5 | 6 | 5.8 | 5.6 | 5.4 | 5.2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Space still neutral | 99% | 94% | 87% | 74% | 50% | 34% | 16% | 10% | 5% | 1% | 0.1% |
| Light at the edges (km/s) | 960 | 2,970 | 2,100 | 1,330 | 1,690 | 2,230 | 3,640 | 4,280 | 5,510 | 8,050 | 11,590 |
| **Heat (K)** | **18,070** | **20,740** | **19,950** | **18,830** | **19,460** | **20,260** | **21,740** | **22,270** | **23,120** | **24,470** | **25,750** |
| Two thirds of the gas (thousand K) | 14.7–22.3 | 16.9–25.4 | 16.6–24.0 | 15.8–22.4 | 16.7–22.7 | 17.9–22.9 | 18.8–25.1 | 19.7–25.2 | 20.3–26.3 | 22.8–26.2 | 24.4–27.2 |

The galaxies' photons fall as ν^−2, and the gas clouds between them take the soft ones first, so at the edges the light falls as ν^−1.98 (z = 12) to ν^−1.68 (z = 5.2). Denser gas ends up a little cooler, because there is less light for each atom: 8–9% at twice the density. The fit uses this too.

**Other groups find the same range.** D'Aloisio et al. 2019 expect 17,000–22,000 K in the first half of reionization and 25,000–30,000 K near the end if edges run as fast as 10,000 km/s. They also quote earlier results, 20,000–30,000 K (McQuinn 2012) and 14,000–19,000 K (Finlator et al. 2018). In the CROC simulations (Zhu & Gnedin 2025) the gas does not get hotter than about 20,000 K, however fast the edge.

## The new fit

The data are the 121 points of [HELIUM_SPECTRA.md](HELIUM_SPECTRA.md#the-new-fit), with the same eleven free numbers. Only the 20,000 K are gone.

| Parameter | Best fit | 68% range, from the curvature of χ² | Last fit |
|---|---|---|---|
| Escape fraction of galaxies at z = 6 | 0.149 | 0.140–0.159 | 0.150 (0.140–0.160) |
| Its evolution κ | 1.87 | 1.68–2.06 | 1.80 (1.60–1.99) |
| Share of quasar light that escapes, s_q | 0.39 | 0.34–0.44 | 0.38 (0.34–0.44) |
| Quasar index α, 13.6 to 54.4 eV | 1.11 | 1.01–1.21 | 1.10 (1.00–1.20) |
| Light at 2 keV over that at 13.6 eV, log10 | −3.45 | −3.51 to −3.39 | −3.44 (−3.50 to −3.38) |

| | Last neutral hydrogen at z | Helium done at z | Helium left at z = 3.16 and 2.88 | Gas at z = 5 (K) | Hottest gas (K) |
|---|---|---|---|---|---|
| Last fit | 5.19 | 2.63 | 28%, 7% | 9,990 | 14,120 |
| **New fit** | **5.18** | **2.63** | **29%, 7%** | **10,130** | **14,100** |

Nothing that the last study concluded changes. The χ² goes from 99.7 to 101.9, because the heat near the end is now above 20,000 K.

## Why the measurements want cooler gas

If the calculated heat may be multiplied by a free number, the fit chooses 0.68 (0.60–0.77) and χ² falls to 92.6. That is 9.3 less, or 3.0σ. This is where the 9.3 come from:

| Data | Change of χ² |
|---|---|
| Hydrogen rates at z = 2.4–4.75, Becker & Bolton 2013 | −3.1 |
| Hydrogen rates at z = 5.0–6.1, Davies et al. 2024 | −3.0 |
| Gas temperatures at z = 4.2–5.8 | −2.4 |
| Gas temperatures at z = 2–3.8 | −1.0 |
| Paths of light, DESI 2025 | −1.3 |
| Spectra of helium | −0.7 |
| Counts of thick gas clouds | +1.0 |
| X-rays of quasars, and their color | +1.3 |

A few dates do most of it:

| | z | Model over measured and pull in the fit | With 0.68 times the heat |
|---|---|---|---|
| Hydrogen rate | 4.75 | 1.10, +2.3σ | 1.08, +1.5σ |
| Hydrogen rate | 5.7, 5.8, 5.9 | 1.10, 1.18, 1.21, each about +1.5σ | 0.97, 1.03, 1.03, each about +1.1σ |
| Temperature, Boera et al. 2019 | 4.6, 5.0 | +1.6σ, +1.6σ | +0.8σ, +0.7σ |

Nobody measures a hydrogen rate directly. Spectra show how much hydrogen is neutral, and cool gas needs more light to keep it that low. (The ratios come from the full solver. The fits take coarser steps, which makes the light 1–5% stronger, and the pulls are theirs.) With 0.68 times the heat the gas at z = 5.7 has about 9,200 K instead of 11,400 K, and the same spectra then stand for 21% more light. So the model's light looks too strong if its gas is warm, and right if its gas is cool.

That leaves two readings:

1. **The gas is cooler.** Then edges leave 13,000–14,000 K for most of the time and 17,000 K at the end. Of the calculations above only Finlator et al. 2018 come near that. Softer light of the galaxies helps a little: with ν^−2.5, somewhat softer than the softest star models, the heat falls by 4–7% and χ² to 98.5.
2. **The light is weaker while the last neutral gas goes.** The model has 10–21% more light at z = 5.7–6.1 than the spectra say, 0.4–1.1 times the error of those rates. Something that the model lacks could take that light.

The temperatures alone cannot decide. Without Boera et al. 2019, the coldest set, the free number is 0.75 and the gain 4.2, or 2.1σ. Without any measured temperature above z = 4.2, the rates alone ask for 0.58.

## How it could change

Each row is one fit with one choice changed, at the resolution of the fits.

| Version | Heat at z = 9, 7 and 5.4 (K) | Gas at z = 5 (K) | Last neutral hydrogen at z | Helium done at z | χ² (points, free) |
|---|---|---|---|---|---|
| **Best fit, heat calculated** | **19,950, 19,470, 24,370** | **10,100** | **5.21** | **2.65** | **101.9 (121, 11)** |
| 20,000 K at all times | 20,000 | 9,960 | 5.21 | 2.65 | 99.7 (121, 11) |
| Calculated, times a free number: 0.68 | 13,670, 13,260, 16,830 | 8,550 | 5.24 | 2.67 | 92.6 (121, 12) |
| 20,000 K, times a free number: 0.72 | 14,450 | 8,600 | 5.25 | 2.66 | 93.4 (121, 12) |
| Dense gas heated as much as the rest | 19,990, 19,460, 24,430 | 10,150 | 5.21 | 2.65 | 101.0 (121, 11) |
| Light at the edges from cells of 1.56 Mpc | 19,180, 19,530, 24,750 | 10,190 | 5.19 | 2.65 | 102.2 (121, 11) |
| From cells of 0.52 Mpc | 20,440, 19,340, 23,990 | 10,140 | 5.19 | 2.65 | 101.8 (121, 11) |
| From 24 directions | 19,980, 19,400, 24,280 | 10,160 | 5.19 | 2.65 | 101.9 (121, 11) |
| From steps half as long | 19,820, 19,310, 24,030 | 10,110 | 5.19 | 2.65 | 101.4 (121, 11) |
| Light only from halos above 10¹⁰ solar masses | 23,310, 21,220, 25,130 | 10,490 | 5.20 | 2.64 | 106.8 (121, 11) |
| Galaxies' photons fall as ν^−1 | 21,020, 20,370, 27,230 | 10,990 | 5.30 | 2.62 | 113.0 (121, 11) |
| ν^−1.5 | 20,610, 19,920, 25,740 | 10,600 | 5.24 | 2.63 | 106.4 (121, 11) |
| ν^−2.5 | 19,020, 18,780, 22,610 | 9,680 | 5.17 | 2.66 | 98.5 (121, 11) |
| ν^−3 | 17,580, 17,640, 20,440 | 9,190 | 5.13 | 2.67 | 95.9 (121, 11) |
| ν^−3.5 | 15,720, 16,060, 18,020 | 8,540 | 5.12 | 2.68 | 94.1 (121, 11) |
| Without Boera et al. 2019 | 20,050, 19,380, 24,160 | 10,280 | 5.17 | 2.65 | 95.1 (115, 11) |
| The same, times a free number: 0.75 | 15,000, 14,540, 18,360 | 8,910 | 5.22 | 2.66 | 90.8 (115, 12) |
| No temperatures above z = 4.2, times a free number: 0.58 | 11,560, 11,290, 14,490 | 7,990 | 5.29 | 2.67 | 86.1 (107, 12) |

1. **The ends stay put.** The last neutral hydrogen goes between z = 5.12 and 5.30 and the last helium between z = 2.62 and 2.68 in every version, whatever the heat.
2. **Soft light helps, but not enough.** Star models give slopes between about 0.9 and 2.25 (as D'Aloisio et al. 2019 collect them). The fit would need more than 3.
3. **Fewer and larger galaxies make it worse.** If only halos above 10¹⁰ solar masses shine, each edge sees more light and the gas gets hotter (χ² 106.8).
4. **The other two sets of temperatures hardly matter.** Without Becker et al. 2011 or Gaikwad et al. 2020 χ² is 101.3 for 119 points and 101.1 for 115.

## Against data that were not fitted

| Check | Last fit | New fit |
|---|---|---|
| Temperatures, Hiss et al. 2018 (8) | 0.84 times, χ² 40.3 | 0.84 times, 40.6 |
| Temperatures, Walther et al. 2019 (16) | 1.29 times, χ² 97.1 | 1.29 times, 98.3 |
| Neutral hydrogen at z = 5.6, Spina et al. 2024: 19 ± 7% | 4.5% | 4.5% |
| Helium left at z = 2.60–3.16 as Gaikwad et al. 2025 read it (5) | χ² 5.3 | 5.3 |
| Helium rates, Makan et al. 2022 (5) | χ² 5.9 | 3.8 |
| Helium rates, Gaikwad et al. 2025 (5) | χ² 5.6 | 5.8 |

The heat that hydrogen's light leaves is mostly gone by z = 4, so these checks cannot test it. They show that nothing else broke.

## Numerics

- Two starts end at χ² 101.97 and 101.89. No other factor on the heat gives a χ² below the curve: 97.4, 93.7, 92.7, 94.4, 97.2 and 108.1 for factors of 0.5, 0.6, 0.7, 0.8, 0.9 and 1.1.
- With 70, 140 and 210 steps per factor of four in 1 + z and in photon energy, the heat at z = 5.4 is 24,370, 24,470 and 24,330 K, hydrogen is done at z = 5.20, 5.18 and 5.17, helium at 2.65, 2.63 and 2.63, and χ² is 101.9, 103.9 and 104.5. The fits use 70. The best fit is given at 140, apart from χ² and the table of versions.
- Behind the edge, cells and steps half as large change the temperature by 6 K at most, and 25 bins of the light instead of 12 by 10 K at most. 10% less or more light from the shining atoms changes it by 0.9–1.7%. Gas at 1,000 K instead of 100 K before the edge comes changes it by 0.3% up to 10,000 km/s.
- With the galaxies of the new fit the box of ISLAND_SIZES.md gives neutral islands of 8.72 comoving Mpc at 10% neutral, where the fit uses 8.62, and the same light at the edges as with the galaxies of the last fit (within 0.01 of the mean light).
- `python -m validation.verify_release` recomputes one row of the temperatures behind the edge, the light at the edges from the stored counts, and the pulls at the stored best fit without the fast solver (relative tolerance 10⁻⁶). It does not run the boxes or the fits again.
- From scratch the run takes 1 hour 51 minutes with three workers on a four-core Linux container that was busy with other work (Python 3.13.18, camb 2.0.5, numpy 2.5.5, scipy 1.18.1). `--cache FILE` keeps every finished box and fit.

## Limits

- **The light at the edges has the color of the average light.** Close to an edge it should be harder, since soft photons are caught first. Wilson et al. 2025 find that the light hardens by about 0.75 in slope over 15 Mpc/h of gas at z = 5.7. Harder light leaves more heat and not less.
- **The box has no moving gas and cells of 0.78 Mpc.** Smaller clumps inside a cell slow the edge down and shade each other. In the test above finer cells change the heat by 2% at most.
- **Which galaxies shine** is assumed: all halos above 10⁹ solar masses, in proportion to their mass. Fainter ones would give weaker light at the edges and cooler gas, brighter ones the opposite.
- **Electrons, atoms and helium share one temperature.** Zeng & Hirata 2021 find that this holds below 10,000 km/s. Beyond that the gas ends up to 20% cooler at 30,000 km/s. The edges here reach 10,000 km/s only at the very end.
- **The heat is an average.** At each date the fit gives all gas the mean of its logarithm. The spread between places, 6–23%, is recorded but not used.
- The other limits of [HELIUM_SPECTRA.md](HELIUM_SPECTRA.md#limits) and [GAS_MIX.md](GAS_MIX.md#limits) apply.
- The check ran on Linux. Windows runs are listed in [HANDOFF.md](../HANDOFF.md).

## What would settle it

- **The temperature of the gas at z = 5.4–6**, soon after the last edges passed. The two readings above differ there by 2,000 K. The coldest set of today, Boera et al. 2019, ends at z = 5.0 and rests on 15 quasars.
- **Which galaxies ionized the gas.** Give the galaxies of the box their measured brightness instead of light in proportion to mass. That sets the light at the edges and the sizes of the last islands together.
- **Where the light at z = 5.7–6.1 goes.** The model has 10–21% too much of it. Gas clouds that change in the wake of the last edges could take some.

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt):

    python -m validation.front_heat_check --cache ../scratch/front_heat.jsonl
    python -m unittest tests.test_front_heat

## Sources

All were read on arXiv, in the parts named.

- D'Aloisio, McQuinn, Maupin, Davies, Trac, Fuller & Upton Sanderbeck 2019, arXiv:1807.09282, the sections on the calculation and its results, Eq. 6 and the section on the spectrum: the formula, the effect of the color, the range that they expect, and what they quote from McQuinn 2012 and Finlator et al. 2018.
- Zeng & Hirata 2021, arXiv:2007.02940, abstract and results: electrons and atoms with different temperatures.
- Wilson et al. 2025, arXiv:2406.14625, and the companion paper arXiv:2406.14622: how light hardens on its way through ionized gas, and how fast edges run.
- Zhu & Gnedin 2025, arXiv:2504.20046, abstract and results: temperatures behind the edges in the CROC simulations.
- The other data are listed in [HELIUM_SPECTRA.md](HELIUM_SPECTRA.md#sources), [HELIUM_END.md](HELIUM_END.md#sources) and [GAS_MIX.md](GAS_MIX.md#sources).
