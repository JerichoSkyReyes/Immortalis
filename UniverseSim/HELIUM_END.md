# How quasars finish the helium

[See it drawn](runs/EarlyUniverse.html#fit) · [Gas temperature](runs/EarlyUniverse.html#temperature) · [Plain-language guide](../GUIDE.md#the-ultraviolet-background) · [Helium left, measured](runs/early_universe/helium_left_measured.csv) · [Slices of the bubbles](runs/early_universe/quasar_bubbles.csv) · [Record](runs/helium_end_check.json)

[GAS_MIX.md](GAS_MIX.md) left two problems with helium. It had lost its last electron by z = 3.11, although Gaikwad et al. 2025 still find 60% of it waiting at z = 3.16. And the gas afterwards was 35% hotter than measured. Both could have had one cause. Since 29 December 2026 [validation/helium_end_check.py](validation/helium_end_check.py) looks for it, changes how the model ionizes helium and fits the model again. The results are recorded in [runs/helium_end_check.json](runs/helium_end_check.json).

> **Later on 29 December 2026.** [HELIUM_SPECTRA.md](HELIUM_SPECTRA.md) takes up the one thing that is still off here, the helium that runs out too gradually. It is mostly the step from spectra to a share of helium. Read with quasar bubbles instead of steady sources, the spectra mean 33% (26–39%) of the helium at z = 3.16, not 60%. The boxes below also lacked the light that helium gives off when it recombines, up to 14%. With that put right and the spectra themselves in the fit, the last helium goes at z = 2.63 instead of 2.62, and 7% is left at z = 2.88 instead of 9%. The other results stand. The page draws that fit. The numbers below are those of the fit described here.

**In short.** There are two causes, not one. The gas was too hot because the model's quasars gave off 2.3 times the X-rays that telescopes measure, and X-rays heat gas everywhere. The helium finished too early because the model gave it nearly every photon above 54.4 eV. In a box of quasars the helium gets two thirds of them at z = 4 and one in seven at z = 2.8. Gas clouds inside the quasars' bubbles catch most of the others. With both put right, and with the measured helium rates worked out for the model's own gas, the last helium goes at z = 2.62 (2.44–2.76 in 22 versions of the fit). The gas peaks at 14,030 K, where 14,750 K is measured. χ² is 88.6 for 116 points and 11 free numbers, while the last study's sources give 211.7. One thing is still off: the helium runs out too gradually. The model has 30% left at z = 3.16, where Gaikwad et al. 2025 find 60% (42–72%), and 9% at z = 2.88, where they find 2% (1–8%). The last neutral hydrogen goes at z = 5.19 (5.20 before), so the earlier results for hydrogen stand.

## What was wrong before

**Too many X-rays.** The model's quasars had one power law from 13.6 eV to 1 keV. The fit set its slope by the light up to 54.4 eV and by the helium, and nothing checked where it ended. Gas absorbs the light of quasars between 54.4 eV and about 0.2 keV, so nobody sees them there. But X-ray telescopes see them again above. Two kinds of measurement give their light at 2 keV. The table has log10 of that light over the light at 13.6 eV that the fits scale.

| z | X-ray counts, Ueda et al. 2014 | Quasar counts, Kulkarni et al. 2019, their three models |
|---|---|---|
| 2.0 | −3.49 | −3.66, −3.65, −3.66 |
| 2.5 | −3.60 | −3.76, −3.48, −3.72 |
| 3.0 | −3.59 | −3.90, −3.39, −3.80 |
| 3.5 | −3.68 | −4.08, −3.48, −3.90 |
| 4.0 | −3.71 | −3.35, −3.64, −4.00 |

The X-ray counts leave out the quasars behind much gas, which let no light above 54.4 eV out either. The quasar counts are turned into X-rays with the relation of Lusso & Risaliti 2016. The fit uses −3.65 ± 0.2. The last fit's power law, continued to 2 keV, reaches −3.28, which is 2.3 times as much light. A quarter of its photons above 54.4 eV had more than 150 eV. Such photons cross the bubbles and heat gas everywhere, and the others brought 29.6 eV each to the gas. With the measured X-rays it is 11% and 23.1 eV.

**Photons that gas clouds take.** The last study let helium have every photon above 54.4 eV, apart from those that ionize recombined helium again. Then 1.6 photons for each helium atom finish the job. But the bubbles contain gas clouds. The model already counted what those take from the light in the bubbles, and yet it gave the same photons to the helium at the edge as well.

**Rates worked out for cooler gas.** Worseck et al. 2019 measure how much light the helium absorbs, and turn that into a rate with a simulation. Their own two tests place its gas at about 10,500 K with a slope of 1.55. In hotter gas helium recombines more slowly, so less light explains the same absorption. For the model's gas their rates fall by 0.12–0.22 dex, a quarter to two fifths.

## How helium is ionized now

[The solver](immortalis/uv_background.py) now splits space into the bubbles of quasars and the rest (option `count_helium`).

- **Light of 54.4 to 150 eV stays in the bubbles.** Gas clouds take a part of it. The rest reaches the edge, and each photon that helium absorbs there adds one atom to the bubbles.
- **Harder light crosses the bubbles** and ionizes the helium outside evenly.
- **How far light goes before it meets the edge** comes from a box.

[The box](validation/helium_box.py) is 400 comoving Mpc wide and has 96³ cells. Quasars are drawn from the counts of Kulkarni et al. 2019, down to M1450 = −21. They are placed more often where the gas is dense, shine for 50 million years each, and together give off the photons of the fitted model. Packets of light then fly straight until helium or the clouds take them. Every line of the table stands for four boxes: the range of their ends, and averages for the rest.

| Box | Helium done at z | Path of light (Mpc) with 60%, 30%, 7% and 1% of space outside | What a typical spectrum sees, with 60%, 30%, 12% and 3% outside |
|---|---|---|---|
| **Main** | **2.56–2.59** | **37, 73, 281, 1362** | **0.08, 0.30, 0.58, 0.75** |
| Smaller cells (128³) | 2.56–2.60 | 36, 73, 266, 1345 | 0.02, 0.41, 0.53, 0.77 |
| Smaller box (300 Mpc) | 2.54–2.57 | 38, 75, 262, 1196 | 0.03, 0.27, 0.57, 0.77 |
| With the sources of the best fit | 2.58–2.60 | 39, 77, 284, 1476 | 0.04, 0.33, 0.66, 0.75 |
| Quasars shine for 10 million years | 2.62–2.64 | 28, 60, 227, 1163 | 0.01, 0.34, 0.55, 0.72 |
| Quasars shine for 150 million years | 2.50–2.52 | 46, 97, 330, 1795 | 0.10, 0.41, 0.68, 0.82 |
| Quasars placed anywhere | 2.60–2.63 | 35, 53, 165, 782 | 0.02, 0.34, 0.56, 0.71 |
| A quarter as many, 4 times as bright | 2.52–2.56 | 51, 100, 334, 1547 | 0.01, 0.23, 0.45, 0.60 |
| Only those brighter than −23 | 2.52–2.54 | 47, 96, 313, 1527 | 0.01, 0.30, 0.57, 0.62 |

The last column matters for the comparison with spectra. Light is strong near a quasar and absent outside the bubbles. So a typical stretch of a spectrum lets through only as much as even light with this share of the mean would. (The column is for stretches with an optical depth of 2.5 in even light.) After the end the share is about 0.87. The rates of Worseck et al. 2019 and Makan et al. 2022 assume even light, so they are compared with this smaller light. Those of Gaikwad et al. 2025 let the light vary and give the mean over all space, so they are compared with that.

Of the photons above 54.4 eV that quasars give off, helium takes this share:

| z | 4.0 | 3.6 | 3.2 | 3.0 | 2.8 |
|---|---|---|---|---|---|
| Last study | 63% | 63% | 59% | done | done |
| **This fit** | **67%** | **60%** | **46%** | **32%** | **14%** |

In the last study only recombination takes the others. By the end quasars have now given off 2.7 photons for each helium atom.

## The new fit

The data are the 105 points of GAS_MIX.md, the ten temperatures of Gaikwad et al. 2021 at z = 2.0–3.8 and the X-ray light. All patches of gas are now heated by the fitted light itself. [patch_gas.py](validation/patch_gas.py) follows them together and fast enough for that. Each row is a fit of its own, apart from the first:

| Step | Helium done at z | Hottest gas (K) | Over Gaikwad et al. 2021 | Photons per helium atom | χ² (points, free) |
|---|---|---|---|---|---|
| Last study's sources, not fitted again | 3.11 | 19,090 | 1.33 | 1.6 | 211.7 (115) |
| Last study's model, with the temperatures in the fit | 3.06 | 16,930 | 1.18 | 1.6 | 139.4 (115, 10) |
| And the measured X-rays | 3.06 | 14,180 | 1.01 | 1.6 | 99.7 (116, 11) |
| Or the light counted, without the X-rays | 2.66 | 16,360 | 1.17 | 2.4 | 119.9 (115, 10) |
| **Both** | **2.63** | **13,900** | **1.02** | **2.6** | **88.6 (116, 11)** |

**The measured X-rays cure the heat and leave the early end. The counted light cures the end and leaves the heat.** So the two problems do not share a cause. In all rows the measured helium rates are worked out for the model's own gas. (GAS_MIX.md had 1.35 for the last study, from single parcels at a finer resolution.)

| Parameter | Best fit | 68% range | Last fit |
|---|---|---|---|
| Escape fraction of galaxies at z = 6 | 0.151 | 0.141–0.162 | 0.151 (0.142–0.161) |
| Its evolution κ | 1.77 | 1.55–1.94 | 1.82 (1.61–2.01) |
| Share of quasar light that escapes, s_q | 0.38 | 0.33–0.44 | 0.36 (0.32–0.40) |
| Quasar index α, 13.6 to 54.4 eV | 1.12 | 1.02–1.23 | 1.31 (1.20–1.42) |
| Light at 2 keV over that at 13.6 eV, log10 | −3.46 | −3.51 to −3.39 | −3.28 if continued |

From 54.4 to 248 eV the spectrum then falls with an index of 2.35, and above with 0.9 like the X-rays. The join at 248 eV is that of Hopkins et al. 2007. Galaxies let out 5.6% of their ionizing light at z = 3, where 6% ± 1% is measured.

**The index is now further from the measured one**, 1.62 ± 0.19: 2.6σ, where the last fit had 1.6σ. Above 54.4 eV the spectrum now falls faster and leaves fewer photons for the helium. The fit makes up for them with a harder spectrum below.

The helium rates of Worseck et al. 2019, which the fit uses, in 10⁻¹⁵ per second. A third upper limit, at z = 3.78, is far above the model.

| z | 2.42 | 2.60 | 2.70 | 2.78 | 2.88 | 3.16 | 3.42 | 3.60 |
|---|---|---|---|---|---|---|---|---|
| Published | 4.68 | 5.01 | 3.31 | 3.02 | 2.69 | 0.91 | < 0.91 | < 1.20 |
| For the model's gas | 3.52 | 3.52 | 2.20 | 1.97 | 1.73 | 0.55 | < 0.56 | < 0.74 |
| **This fit, for a typical spectrum** | **3.88** | **2.94** | **2.27** | **1.82** | **1.34** | **0.52** | **0.26** | **0.07** |

The temperature of gas at average density, over all patches:

| z | 2.0 | 2.4 | 2.8 | 3.0 | 3.2 | 3.4 | 3.6 | 3.8 | 5.0 |
|---|---|---|---|---|---|---|---|---|---|
| Space outside the bubbles | 0% | 0% | 6% | 20% | 38% | 53% | 66% | 76% | 97% |
| **This fit (K)** | **10,910** | **12,510** | **14,030** | **13,800** | **12,810** | **11,640** | **10,650** | **9,940** | **9,980** |
| Gaikwad et al. 2021 and, at z = 5, Boera et al. 2019 | 9,500 | 12,750 | 14,750 | 14,750 | 12,750 | 11,250 | 10,250 | 9,250 | 7,370 |
| Last fit | 13,330 | 15,510 | 17,980 | 19,330 | 19,450 | 16,950 | 14,650 | 12,810 | 10,280 |

The gas at z = 4.2–5.0 is a little cooler too. It now lies 0.9–1.6σ above Boera et al.'s temperatures, where it lay 1.7–2.1σ above them.

Hydrogen hardly notices. The model lies 4% above the seven rates of Becker & Bolton 2013 on average (1% before) and within 10% of each. The twelve rates of Davies et al. 2024 fit with χ² 10.9.

| | Half neutral | 5% | End (0.1%) | Neutral at z = 5.6 |
|---|---|---|---|---|
| Last fit | 6.99 | 5.63 | 5.20 | 4.3% |
| **This fit** | **6.96** | **5.62** | **5.19** | **4.5%** |

## How it could change

Each row is one fit with one choice changed, at the resolution of the fits. In all of them the last neutral hydrogen goes at z = 5.20–5.24.

| Version | Helium done at z | Left at z = 3.16 and 2.88 | Hottest gas (K) | Index α | χ² (points, free) |
|---|---|---|---|---|---|
| **Best fit** | **2.63** | **29%, 8%** | **13,900** | **1.12** | **88.6 (116, 11)** |
| One power law from 54.4 eV to 1 keV | 2.66 | 28%, 7% | 14,520 | 1.21 | 89.3 (116, 11) |
| One power law from 54.4 eV to 2 keV | 2.67 | 28%, 6% | 14,960 | 1.24 | 96.1 (116, 11) |
| X-rays that rise toward low energy, Laor et al. 1997 | 2.65 | 28%, 7% | 14,400 | 1.18 | 91.0 (116, 11) |
| X-ray light left free | 2.64 | 29%, 8% | 14,100 | 1.14 | 87.6 (116, 11) |
| Quasars counted to M1450 = −18 | 2.65 | 23%, 6% | 13,620 | 1.32 | 88.0 (116, 11) |
| Quasar counts of Shen et al. 2020 | 2.63 | 32%, 9% | 14,160 | 0.79 | 109.5 (116, 11) |
| Quasars shine for 10 million years | 2.68 | 27%, 5% | 13,880 | 1.14 | 89.2 (116, 11) |
| Quasars shine for 150 million years | 2.56 | 34%, 12% | 14,100 | 1.15 | 88.6 (116, 11) |
| Quasars placed anywhere | 2.73 | 30%, 5% | 14,050 | 1.15 | 87.8 (116, 11) |
| A quarter as many, 4 times as bright | 2.66 | 27%, 6% | 13,920 | 1.11 | 90.8 (116, 11) |
| Bubbles keep light up to 100 eV, not 150 | 2.76 | 24%, 3% | 13,920 | 1.13 | 91.0 (116, 11) |
| Bubbles keep light up to 300 eV | 2.59 | 32%, 10% | 14,270 | 1.13 | 88.5 (116, 11) |
| Light even inside the bubbles | 2.45 | 48%, 24% | 14,480 | 1.20 | 163.5 (116, 11) |
| Helium rates as published, for cooler gas | 2.53 | 38%, 15% | 14,210 | 1.27 | 109.8 (116, 11) |
| Helium rates of Makan et al. 2022 | 2.62 | 30%, 8% | 13,930 | 1.14 | 93.6 (114, 11) |
| Helium rates of Gaikwad et al. 2025 | 2.44 | 44%, 21% | 14,070 | 1.35 | 101.6 (114, 11) |
| No helium rates | 2.48 | 41%, 18% | 13,980 | 1.30 | 81.9 (107, 11) |
| Temperatures of Hiss et al. 2018 below z = 4 | 2.69 | 26%, 5% | 17,070 | 1.32 | 96.6 (114, 11) |
| Temperatures of Walther et al. 2019 below z = 4 | 2.60 | 30%, 9% | 11,150 | 0.89 | 113.3 (117, 11) |
| No temperatures below z = 4 | 2.65 | 29%, 7% | 14,620 | 1.18 | 85.1 (106, 11) |
| Heat of the passing light free: 14,750 K | 2.65 | 28%, 7% | 14,070 | 1.12 | 82.9 (116, 12) |

1. **The end stays late.** It lies between z = 2.44 and 2.76, and none of these choices brings back z = 3.
2. **The X-rays alone already set the temperature.** Without any temperature below z = 4 the fit still peaks at 14,620 K and lies 6% above Gaikwad et al. 2021. So the agreement with them is mostly a prediction.
3. **Which temperatures are right matters more than anything about the quasars.** The gas of Hiss et al. 2018 would need three times the measured X-rays (−3.15). That of Walther et al. 2019 would need half (−3.94) and an index of 0.89.
4. **No version ends as abruptly as measured.** The versions with more helium left at z = 3.16 also have more left at z = 2.88. None has both inside the ranges of Gaikwad et al. 2025.
5. **The heat of hydrogen's passing light is still open.** The fit assumes 20,000 K and would prefer 14,750 K, 2.4σ lower. Calculations give 17,000–22,000 K, as in [GAS_MIX.md](GAS_MIX.md#how-it-could-change).

## Against data that were not fitted

**The helium that is left** (share that still has one electron, averaged over space), Gaikwad et al. 2025:

| z | 2.60 | 2.70 | 2.78 | 2.88 | 3.16 | 3.42 | 3.60 |
|---|---|---|---|---|---|---|---|
| Measured | 0.9% (0.3–2.6) | 1.5% (0.6–3.8) | 2.2% (0.8–6.6) | 2.3% (1.0–7.8) | 60% (42–72) | > 67% | > 67% |
| **This fit** | **0.4%** | **1.3%** | **3.6%** | **8.7%** | **30%** | **51%** | **63%** |
| Last study | 0.3% | 0.4% | 0.5% | 0.6% | 9% | 43% | 59% |

The five values give χ² 5.2 (14.1 for the last study). But the measured drop from 60% to 2% takes 0.28 in redshift, and in the model it takes about 0.8. The authors call the end late and rapid. The model has it late, but not rapid. [HELIUM_SPECTRA.md](HELIUM_SPECTRA.md) finds that the spectra do not need it to be. Basu et al. 2024 name this as one possible reason why the gas in their simulation does not cool below z = 3.

**Other sets of helium rates and temperatures:**

| Check | Last study's sources | This fit |
|---|---|---|
| Helium rates, Makan et al. 2022 (5) | χ² 37.5 | **6.9** |
| Helium rates, Gaikwad et al. 2025 (5) | χ² 7.6 | **3.5** |
| Their two upper limits at z = 3.42 and 3.60, 0.29 and 0.30 | 0.17 and 0.09 | **0.96 and 0.79, too high** |
| Path of light at 54.4 eV at z = 3.16, Gaikwad et al. 2025: 5.2 (+4.3, −2.2) Mpc/h | 7.9 | **13.4 (+1.9σ)** |
| The same at z = 2.60–2.88 (4) | χ² 0.8 | 0.5 |
| Temperatures, Hiss et al. 2018 (8) | 1.09 times, χ² 17.6 | **0.84 times, 41.9** |
| Temperatures, Walther et al. 2019 (16) | 1.56 times, χ² 261 | **1.28 times, 98.1** |

The two temperature sets pull in opposite directions. At z = 2.8 one finds 20,000 K and the other 10,000 K, so no model can match both. The upper limits are missed for the same reason as above: at z = 3.4–3.6 the model has already done a third to half of the helium, and its bubbles hold too much light. The path is that inside the model's bubbles, while Gaikwad et al. mean all of space.

**The rest hardly changed:**

| Check | Last fit | This fit |
|---|---|---|
| Path, Worseck et al. 2014 (3, z = 4.56–5.16) | χ² 1.9 | 1.5 |
| Path at z = 6 from older analyses, Becker et al. 2021 and Satyavolu et al. 2024 | +2.4σ and +1.8σ | +2.4σ and +1.8σ |
| Mean free path that Gaikwad et al. 2023 infer from the forest (12, z = 4.9–6.0) | χ² 1.5 | 1.5 |
| Clouds with an optical depth above 1 at z = 2.7–5.7, Songaila & Cowie 2010 (5) | χ² 15.5 | 15.2 |
| Mean Lyman-α absorption at z = 2.05–4.15 over DESI's | 0.87–1.12 | 0.87–1.10 |
| Escape fraction of galaxies at z = 3, Pahl et al. 2021: 0.06 ± 0.01 | 0.055 | 0.056 |
| Emissivity, Becker & Bolton 2013 (4), Becker et al. 2021 (2), Gaikwad et al. 2023 (12) | χ² 0.4, 7.7, 0.6 | 0.3, 7.6, 0.5 |
| Neutral share, four limits from dark gaps, Zhu et al. 2022 and 2024 | all agree | all agree |
| **Neutral share at z = 5.6, Spina et al. 2024: 19 ± 7%** | 4.3% (−2.1σ) | 4.5% (−2.1σ) |
| Neutral share, the alternative set B of [IONIZING_SOURCES.md](IONIZING_SOURCES.md) (6) | χ² 9.8 | 10.2 |

## Numerics

- Two starts end at χ² 88.60 and 88.64. No profile point is lower.
- With 70, 140 and 210 steps per factor of four in 1 + z and in photon energy, helium is done at z = 2.63, 2.62 and 2.61, hydrogen at 5.21, 5.19 and 5.18, T0 at z = 3 is 13,730, 13,800 and 13,820 K, and χ² is 88.6, 90.7 and 91.4. The fits use 70. The best fit is given at 140, apart from χ² and the tables of steps and versions.
- The paths came from a box with the sources of an early trial. The box with the sources of the best fit gives paths within 10% of them. A fit with those ends at z = 2.62 with χ² 87.9.
- The boxes themselves end at z = 2.56–2.60, a little after the solver that uses their paths. [HELIUM_SPECTRA.md](HELIUM_SPECTRA.md#what-was-put-right-in-the-boxes) finds why.
- The neutral islands of hydrogen keep the sizes of [ISLAND_SIZES.md](ISLAND_SIZES.md)'s box. Run with the new sources, it gives a radius of 8.71 comoving Mpc at 10% neutral. The fit uses 8.62.
- The patches of gas agree with the parcels of [igm.py](immortalis/igm.py) within 2% (a test).
- The fits and the page solve the background with [a numpy version](validation/fast_solver.py) of its three costliest steps, which gives the same numbers to eight digits (a test). `python -m validation.verify_release` recomputes the pulls at the stored best fit without it (relative tolerance 10⁻⁶), the paths from the stored runs, and the X-ray light. It does not run the fits or boxes again.
- The run took 26 minutes with four workers on a four-core Linux container (Python 3.13.18, camb 2.0.5, numpy 2.5.5, scipy 1.18.1). Two versions, the results at full resolution and some comparisons were added in later runs from the file that `--cache FILE` keeps.

## Limits

- **Nobody has seen the light that does most of the work.** Between 54.4 eV and 0.2 keV the spectrum is a guess that joins what is measured on both sides. Four shapes give an end at z = 2.63–2.67.
- **The X-ray light** scatters by 0.19 dex among the four counts, and Ueda et al.'s numbers are for a Hubble constant of 70 (4% in the light). X-rays from galaxies are left out.
- **The box leaves out** the time that light needs to cross it, gas that moves, and helium that recombines between two quasars. All quasars shine for the same time and evenly in all directions. Khrykin et al. 2021 find a wide range of ages. The quasars follow the density a little more strongly than Eftekharzadeh et al. 2015 measure.
- **The division at 150 eV is a convention.** The table above shows what 100 and 300 eV do.
- **What a typical spectrum sees** is worked out for the middle of the measured absorption at each redshift. Below 3% of the mean it is held at 3%, which only touches z > 3.6.
- **Moving the rates to other gas** uses the spread of gas densities and leaves out the motion of the gas. Only differences between two gases are used. The measured rates were not derived again from the spectra.
- **The helium that is left is not seen directly.** Gaikwad et al. 2025 work it out from spectra with a model of light that varies from place to place. Another model could give other values.
- The other limits of [GAS_MIX.md](GAS_MIX.md#limits) apply.
- The fit ran on Linux. Windows runs are listed in [HANDOFF.md](../HANDOFF.md).

## What would settle it

- **Why helium runs out so abruptly in the spectra.** Mock spectra drawn through the box and measured as Gaikwad et al. 2025 do would tell whether the model or the step from spectra to helium is off. [HELIUM_SPECTRA.md](HELIUM_SPECTRA.md) does this.
- **Fronts that heat gas by their speed**, from a box with finer cells. The fit would like the light of hydrogen's end to heat less than assumed.
- **Quasar spectra between 54 and 200 eV**, from nearby quasars or from the average of many. They would replace the guess above.

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt):

    python -m validation.helium_end_check --cache ../scratch/helium_end.jsonl
    python -m unittest tests.test_helium_end

## Sources

All were read on arXiv, in the parts named.

- Gaikwad, Davies & Haehnelt 2025, arXiv:2503.04893, the table of measurements and the sections on data, method and the evolution of the helium: rates averaged over space, paths, and the helium that is left.
- Worseck, Davies, Hennawi & Prochaska 2019, arXiv:1808.05247, the table of medians and Sect. 6: absorption, rates, and tests with other gas.
- Makan, Worseck, Davies et al. 2022, arXiv:2112.07691: rates and long dark stretches at z > 3.
- Ueda, Akiyama, Hasinger et al. 2014, arXiv:1402.1836, Tables 2–4 and Sect. 6: counts of X-ray quasars and the gas in front of them.
- Kulkarni, Worseck & Hennawi 2019, arXiv:1807.09774, Table 3: counts of quasars.
- Shen, Hopkins, Faucher-Giguère et al. 2020, arXiv:2001.02696: other counts, and an X-ray template.
- Lusso & Risaliti 2016, arXiv:1602.01090: X-rays from ultraviolet light.
- Hopkins, Richards & Hernquist 2007, arXiv:astro-ph/0605678, and Marconi, Risaliti, Gilli et al. 2004, arXiv:astro-ph/0311619, the sections on the spectrum: where the unseen part joins the X-rays.
- Laor, Fiore, Elvis et al. 1997, arXiv:astro-ph/9609164: X-rays between 0.2 and 2 keV with an index of 1.72 ± 0.09.
- Upton Sanderbeck, D'Aloisio & McQuinn 2016, arXiv:1511.05992: light above 150 eV that leaves the bubbles.
- Davies, Furlanetto & Dixon 2017, arXiv:1703.10177, and Davies & Furlanetto 2014, arXiv:1209.4900: light that varies between quasars, their 50 million years, and clouds that answer to it.
- Khrykin, Hennawi, Worseck & Davies 2021, arXiv:2102.04477: how long quasars shine.
- Eftekharzadeh, Myers, White et al. 2015, arXiv:1507.08380: where quasars are.
- Basu, Garaldi & Ciardi 2024, arXiv:2404.06409, the sections on spectra and temperature: a simulation of the same time.
- Gaikwad et al. 2021, Hiss et al. 2018, Walther et al. 2019, Boera et al. 2019: temperatures, as listed in [IGM.md](IGM.md).
- The other data are listed in [GAS_MIX.md](GAS_MIX.md#sources) and [RATE_GAP.md](RATE_GAP.md#sources).
