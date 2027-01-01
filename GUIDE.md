# Guide: what the results mean and how to open everything

Immortalis has two separate models. **UniverseSim** computes the history of the universe's gas and dark matter. **WorldSim** computes Earth, the Moon and one site near the lunar south pole. This page explains each result in plain words and says where to find its viewer, its data and its full report.

- [Open it](#open-it)
- [What each viewer shows](#what-each-viewer-shows)
- [What the early-universe results mean](#what-the-early-universe-results-mean)
- [What the structure replay means](#what-the-structure-replay-means)
- [What the run to today means](#what-the-run-to-today-means)
- [What the Moon and Earth results mean](#what-the-moon-and-earth-results-mean)
- [Get the numbers](#get-the-numbers)
- [Run it yourself](#run-it-yourself)
- [What not to use these results for](#what-not-to-use-these-results-for)

## Open it

| You want to | Do this |
|---|---|
| Look at it now, on a phone or computer | Open **[the website](https://jerichoskyreyes.github.io/Immortalis/)**. Nothing to install. |
| Use it offline on a computer | [Download the ZIP](https://github.com/JerichoSkyReyes/Immortalis/archive/refs/heads/main.zip), extract all of it, then double-click `START_HERE.html`. |
| Carry everything in one file | From the project folder run `python tools/single_file.py ../Immortalis-Offline.html`. The result is one 85 MB page with every viewer and its data inside. |
| Open it on Jericho's PC | Double-click `START_HERE.html` in `Documents\Codex\Immortalis`. |
| Check or rerun the calculations | See [Run it yourself](#run-it-yourself). |

The website is a copy that is refreshed by hand after changes are merged, so it can lag behind this repository. [HANDOFF.md](HANDOFF.md) gives the date of the last refresh.

If a page opens blank from a phone's file manager, use the website. Previews often block scripts.

## What each viewer shows

| Viewer | Online | Offline file | What to try |
|---|---|---|---|
| **The first three billion years** | [open](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/EarlyUniverse.html) | [EarlyUniverse.html](UniverseSim/runs/EarlyUniverse.html) | Move along any chart to read values. Press "disagree" above the table of comparisons to see only what fails. |
| **Gas and cold matter** (40 MB) | [open](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/Immortalis.html) | [Immortalis.html](UniverseSim/runs/Immortalis.html) | Press Replay. Switch to Difference to see where gas and dark matter part. Solver check compares the same slice with RAMSES, an independent simulation code. |
| **The universe up to today** | [open](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/Today.html) | [Today.html](UniverseSim/runs/Today.html) | Press Play, or select an event in the list. Touch a circle to see how heavy that cluster of galaxies is. |
| **A halo like the Milky Way's** | [open](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/MilkyWay.html) | [MilkyWay.html](UniverseSim/runs/MilkyWay.html) | Press Fly in, then Play its history. Tick the box under the picture to mark the small clumps that could hold a galaxy. Further down its small galaxies stand next to those of the Milky Way. |
| **Moon map** | [open](https://jerichoskyreyes.github.io/Immortalis/WorldSim/outputs/Map.html) | [Map.html](WorldSim/outputs/Map.html) | Press South pole, then zoom in with the wheel or a pinch. Select a coloured square for a landing region, or any spot for its height, slope, sunlight and what the ground is made of. |
| **Lunar surface** | [open](https://jerichoskyreyes.github.io/Immortalis/WorldSim/outputs/Surface.html) | [Surface.html](WorldSim/outputs/Surface.html) | Drag the globe. Type a latitude and longitude for its height. |
| **Lunar crust** | [open](https://jerichoskyreyes.github.io/Immortalis/WorldSim/outputs/Crust.html) | [Crust.html](WorldSim/outputs/Crust.html) | Switch between the four models at one spot to see how uncertain the thickness is. |
| **Inside the Moon** | [open](https://jerichoskyreyes.github.io/Immortalis/WorldSim/outputs/Moon.html) | [Moon.html](WorldSim/outputs/Moon.html) | Change the crust or core. The mantle is refitted so that the Moon's mass stays right. |
| **Earth and Moon report** | [open](https://jerichoskyreyes.github.io/Immortalis/WorldSim/outputs/report.html) | [report.html](WorldSim/outputs/report.html) | Green marks a value inside its stated range, brown one that is outside it or uncertain. Some brown marks name the open task. |
| Earlier 8.4 viewers | [gravity](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/history/8.4/runs/Gravity.html), [gas](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/history/8.4/runs/Gas.html) | [Gravity.html](UniverseSim/history/8.4/runs/Gravity.html), [Gas.html](UniverseSim/history/8.4/runs/Gas.html) | Kept for comparison. |

## What the early-universe results mean

Six solvers follow ordinary matter from the first second to today. They are separate from the structure replay below. Each was checked against other codes and against measurements. The viewer compares the calculations with measurements they were not fitted to, 103 comparisons in all: 56 agree, 10 are strained and 37 disagree. Most of the 37 are the gas temperature, the ionization rates and the distance that ionizing light travels, explained below.

**Two terms.** *Redshift* (z) says how far back you are looking. Larger is earlier: z = 1090 is 372,000 years after the start, z = 6 is about 0.9 billion years and z = 0 is today. *Sigma* (σ) counts measurement errors. Up to 2 σ counts as agreement here and more than 3 σ as disagreement.

### The first minutes: nucleosynthesis

The universe was once hot enough to fuse nuclei everywhere. The solver starts from the measured neutron lifetime and the amount of ordinary matter, and works out which nuclei were left when it cooled.

| | Computed | Measured | |
|---|---:|---:|---|
| Helium, share of mass | 24.685% | 24.53 ± 0.34% | agrees (0.5 σ) |
| Deuterium per hydrogen | 2.497 × 10⁻⁵ | (2.527 ± 0.030) × 10⁻⁵ | agrees (0.6 σ) |
| Lithium-7 per hydrogen | 5.3 × 10⁻¹⁰ | 1.6 × 10⁻¹⁰ | 3.4 times too high |

**What it means.** Two amounts fixed in the first minutes come out right with nothing tuned to them. The lithium mismatch is the known lithium problem, which other codes show too.

[Report](UniverseSim/BBN.md) · [nucleosynthesis.csv](UniverseSim/runs/early_universe/nucleosynthesis.csv) · [light_elements.csv](UniverseSim/runs/early_universe/light_elements.csv)

### 372,000 years: recombination

Electrons settled into atoms and light could travel freely. That light is now the cosmic microwave background. The solver gives the redshift at which it was released, 1089.80, and the apparent size of the ripples in it, 100θ\* = 1.04119. The Planck satellite's analysis gives 1089.80 ± 0.21 and 1.04119 ± 0.00029.

**What it means.** The calculation is right. It is not a test of the physics: the amounts of matter and the expansion rate are Planck's own best values, fitted to this same light, and Planck used the same atomic model. For that reason these values are not counted among the 103 comparisons.

[Report](UniverseSim/RECOMBINATION.md) · [recombination.csv](UniverseSim/runs/early_universe/recombination.csv) · [planck_scales.csv](UniverseSim/runs/early_universe/planck_scales.csv)

### Under a billion years: reionization

Light from the first galaxies and quasars stripped the electrons off hydrogen again. *Optical depth* measures how much of the microwave background was scattered by the freed electrons on its way here. There are three versions of this history, so that they can be compared:

| Version | Hydrogen still neutral at z = 7 | Optical depth | Fits the measured neutral hydrogen? |
|---|---:|---:|---|
| Planck's smooth curve | 4% (up to 39% within Planck's error) | 0.0561 (its input) | Not at Planck's central value |
| Gas in a published ultraviolet background | 31% | 0.0627 | Yes |
| Counted galaxies and quasars, 20% of the light escaping | 53% | 0.0518 | Yes |
| Measured | 40–70% | 0.0561 ± 0.0071 | |

**What it means.** Galaxies and quasars can account for reionization. The main inputs are assumed, though: the 20% of light that escapes, how many ionizing photons each faint galaxy makes, and the light of galaxies too faint to count, which supplies about half the photons at z = 6.

[Planck's curve](UniverseSim/REIONIZATION.md) · [Galaxies and quasars](UniverseSim/IONIZING_SOURCES.md) · [reionization.csv](UniverseSim/runs/early_universe/reionization.csv) · [ionizing_photons.csv](UniverseSim/runs/early_universe/ionizing_photons.csv)

Two additional checks are available in the reports. [HYREC-2](UniverseSim/HYREC.md), run separately, places the release of light within 0.003% in redshift of the default calculation. [JWST galaxy counts](UniverseSim/JWST_SOURCES.md) give less ultraviolet light than the older fit in two samples. How much that delays reionization depends mainly on how many fainter galaxies there were. These checks leave the viewer’s original curves in place.

### The ultraviolet background

Light that escapes galaxies and quasars fills the space between them. The solver follows it through the gas and gives two things that can be measured: how far an ionizing photon travels, and how often a hydrogen atom is ionized.

**What it means.** From z = 2.4 to 5.2 the distance is within about 20% of all but one of the older measurements. Newer ones, compared more strictly further down, make it up to 1.45 times too long. The ionization rate is 3.2 times too high on average at z = 2.4–4.75 and 2.7 times at z = 4.9–5.9. So the same galaxies and quasars that fit reionization are too bright later, and which of the two is at fault is open. Near z = 6 the model fails in another way. The distance is 3 times too long at z = 5.9 and 10–23 times too short at z = 6, where the ionization rate is 12 times too low, because the last neutral gas is spread evenly instead of in clumps.

**A fit to these measurements.** Three changes remove the excess together: the share of light that escapes galaxies changes with time, the quasar light is scaled, and the last neutral gas sits in clumps instead of being spread evenly. The fit matches the 27 measurements it uses (χ² 8.4, against 192 before). It needs 13% of galaxy light escaping at z = 6, falling to 4% at z = 3, close to the 6% ± 1% measured directly at z ≈ 3. It needs a fifth of the counted quasar light (at most 37%), and clumps with a radius of about 1.2 megaparsecs in today's units. Measurements it was not fitted to mostly agree better than before, including the distance at z = 5–6. The catch is helium: with so few quasars, helium loses its second electron at z = 2.5, later than helium absorption in quasar spectra allows.

**Helium fits too, if quasar light is more energetic.** A second fit adds nine measurements of how often helium is ionized. The first fit missed them by factors of 5 to 28. Letting the color of quasar light vary solves this: with more of the light at high energy, the same small number of quasars ionizes helium on time, by z = 3.1 (2.0 billion years after the Big Bang). All 36 measurements then fit (χ² 9.05, against 232). The spectrum it needs is close to those measured in quasars directly. But this fit wants only 7–33% of the counted quasar light at the energy that ionizes hydrogen, and its best version heats the gas more than most temperature measurements allow.

**Where the quasar light went.** The usual count of quasar light assumes that all of it gets out. Astronomers who measured it directly in 38 quasars found that only about 30% does. The rest is presumably absorbed inside the quasar's own galaxy. Put that measurement into the fit, and everything above fits together (38 measurements, χ² 9.9): the hydrogen, the helium, and quasars with the ordinary colors astronomers see. The gas also cools to about the measured temperatures.

There is a second possibility. A newer count finds only a third as much quasar light to begin with, and with all of it escaping the fit is nearly as good. The gas between galaxies only shows how much light arrived, so it cannot say which is true. Three mismatches remain. Helium finishes ionizing somewhat too early (z = 3.0, when a 2025 study finds it still under way), the share of light escaping galaxies at z = 3 comes out at 3.7% where 6% ± 1% is measured, and the hydrogen rate changes with time a little differently than measured.

**More gas in the way, and fewer faint quasars.** The last of those mismatches was tested next. In 2025 the DESI survey used 12,595 quasars to measure how far ionizing light gets before a third of it (1/e) is left. The gas in the model let it get up to 1.45 times too far. With 56% more absorbing gas at z = 3 the model matches DESI. The mismatch in time is a separate problem, and most of the improvement there comes from leaving out the faintest quasars, whose number is extrapolated rather than counted. That fit matches 55 measurements overall (χ² 36.7). The hydrogen rate is closer (χ² 16 for seven points, from 25) but still not right: chance alone would do as badly about 1 time in 48. A galaxy escape that changes more abruptly does not solve it, because almost no light would then leave galaxies at z = 3, where 6% ± 1% is measured. Some measurements that were not used now agree better, such as distances at z = 2.4. Others agree worse, such as distances after z = 5 and the light leaving galaxies at z = 3 (2.7%).

**The mismatch was mostly in the old data.** The hydrogen rate is not measured directly. It is worked out from how much light the gas absorbs. The rates used so far rest on a measurement from 2013. In 2024 DESI measured that absorption again, and with its values the seven rates fit (χ² 5.4 for seven points, from 16). A third measurement, made with the Keck telescope and not used in the fit, agrees with DESI and not with the older one. So most of the mismatch came from the data and not from the model. This also takes back part of the last paragraph: the faintest quasars no longer need to be left out.

**Thin and thick clouds are not alike.** Light on its way through space crosses gas clouds. Most are thin and dim it a little. A few are thick and block it. The last fit changed the number of both together, and its thick clouds then became more common with redshift much too slowly. The new fit gives each kind its own amount and adds counts of thick clouds from four surveys. It matches 68 measurements (χ² 35.6). The share of light leaving galaxies at z = 3 rises to 4.2%, within two errors of the measured 6% ± 1%. Four things are still off. The hydrogen rate lies 23% below the measured one, which its common error allows. The very smallest clouds are 2.3 times too common at z = 2.1. Light still gets too far after z = 5. And helium still finishes too early (z = 3.1).

**Three sizes of clouds instead of two.** The number of small clouds was corrected next. Astronomers have counted clouds one by one, by how many hydrogen atoms light meets on its way through. Those counts show that two sizes are not enough. The published number of small clouds was nearly right (it needs about a fifth more). What was missing are clouds in the middle, which stop about half of the ionizing light: there are 4.3 times as many as published at z = 2.4. With a third size the model fits 86 measurements (χ² 62.4, against 103 with two sizes). At z = 2.1 it has 1.3 times the measured number of small clouds instead of 2.3 times.

Two tests that the fit had not seen came out well. Hubble counted 1.0 ± 0.3 half-opaque clouds for each step of 1 in redshift, and the model has 1.1. And the small clouds together absorb 0.88 to 1.06 times what DESI measured at hydrogen's own color, from z = 2 to 4. The numbers for galaxies, quasars and helium hardly moved, so they did not depend on the small clouds. One thing looks odd: the middle clouds become rarer toward earlier times while all others become more common. The next paragraph tests that. Light still gets too far after z = 5, though less so than before, and helium still finishes too early.

**Were the middle clouds really rarer early on?** Not necessarily. Six ways their number could change were compared with what is measured from redshift 2 to 5. One is ruled out as far as these data go: they did not multiply like the published count says (χ² 30 worse). But a steady number, about one half-opaque cloud on a line of sight for each step of 1 in redshift, fits almost as well as a falling one (χ² 3 worse). There is a hint of fewer clouds near redshift 4.5, too weak to rely on. An older survey counts more clouds beyond redshift 4 than the model. That looked like evidence against a drop, but the survey is higher than every version of the model. Its way of counting may explain that, since clouds that sit close together can pass for one bigger cloud. The numbers for galaxies, quasars and helium come out the same either way. What is missing is a survey that counts clouds of this size one by one beyond redshift 3. None was found.

**Why light got less far when the universe was a billion years old.** Ionizing light in the model still got up to twice as far as measured at 1.0 to 1.1 billion years after the Big Bang (z = 5.7–5.1). The newest measurements of that distance, from December 2026, are now part of the fit, and it matches them: 7.6 megaparsecs at z = 5.3, where 6.5 (+1.9, −1.7) is measured and the last fit had 11.4. For that, the gas clouds have to block about 1.5 times as much light at that time as their later trend would give. This has a natural cause. The further back one looks, the fewer ionizing photons there were, and in weaker light each cloud keeps more neutral atoms and blocks more. A published rule for this effect fits almost as well without anything new to tune (χ² 61.0 against 60.6, for 91 measurements). Neutral gas that survives longer does not explain it: it shortens the distance only at the very end, near z = 5.7. The numbers for galaxies, quasars and helium barely change. One thing was still off: in this fit the last neutral hydrogen was gone at z = 5.7, while other studies find some left later.

**When the last neutral hydrogen went.** The guess was that gas clouds use up more light than assumed, which leaves less to finish the job. That is right, but it is the smaller part. Until now the model followed the neutral gas with an equation that assumed how often ionized gas turns neutral again. The new fit counts photons instead: neutral gas is ionized only by the light that it absorbs. Counted this way, the job takes longer for three reasons. Helium takes some of the light. Gas clouds take more than assumed. And the last pieces of neutral gas are small targets, so much of the light passes them by. The last one matters most.

That fit had 7% of space neutral at z = 5.6 and 5% at z = 5.5, about a billion years after the Big Bang. A 2026 study puts the 5% mark at the same time, and a 2024 study finds 19% ± 7% at z = 5.6, within two errors. But its very last neutral gas lasted until z = 5.0, probably too late, because spectra show no need for any after z = 5.2. The model gave all pieces of neutral gas one size.

**How the last pieces disappear.** To see what size they really have, a box of gas 300 megaparsecs wide was simulated, in which the light of the fitted galaxies and quasars eats into the neutral gas. The pieces shrink as they go. What matters even more is that the last ones hold thin gas, with only about 60% of the usual number of atoms, so they need fewer photons. With the box in place of the tuned size, the last neutral gas goes at z = 5.1, about 40 million years sooner. Simulations by other groups that match the same kind of spectra end at z = 5.2 to 5.4, so the model is closer but still a little late. The fit matches the same 91 measurements about as well (χ² 60.6) with one number fewer to tune.

**Why there was too little light.** In that fit light ionized a hydrogen atom 16% less often than measured, and 32% less often at the earliest measured time (z = 4.75). Nobody sees this rate directly. Astronomers work it out from how much of a quasar's light the hydrogen absorbs. For the earliest times they had used spectra that make the gas look clearer than it is. Two later sets of spectra agree with each other, and with them the measured rate at z = 4.75 is 22% lower. The new fit matches the 91 measurements better (χ² 58.1), and the gap falls to 10% on average and 13% at z = 4.75. That is less than half of the error that all these rates share.

What keeps the model low is a second set of measured rates, from 2023, for a slightly earlier time. They are about 28% lower than what other simulations find for the same spectra. If a 2022 study's rates take their place, the gap shrinks to 1%, and the last neutral gas goes at z = 5.2, as in the simulations of other groups. That raised the question why two studies of the same quasars differ.

**Why two studies of the same quasars found different light.** Both see the same hydrogen, but they assume different heat. Hot gas stays ionized more easily, so it needs less light to look the same. The 2022 study used gas of 6,900 to 7,500 K, which came with its simulations. The 2023 study used about 10,000 K. Put on one temperature, their results agree within 15–18% instead of differing by up to one and a half times. A third study tried five temperatures on one simulation and finds the same effect.

The model had made this mistake too, by mixing measurements worked out for cool gas with others for warm gas. Now one gas temperature stands behind all of them, and measured temperatures help to fix it. The new fit matches 105 measurements (χ² 80.7). The gas then had about 8,800 K when the universe was 1.2 billion years old (z = 5). The model lies 9% above the measured rates instead of 10% below, well inside their error. The last neutral gas goes at z = 5.2, where the simulations of other groups put it.

But the model did not agree with itself. It ionizes hydrogen so late that its own gas should still have had 10,800 K at z = 5, not 8,800 K.

**Gas remembers when it was ionized.** Light heats gas to about 20,000 K as it ionizes it, and the gas then cools. So far the model had taken one date for all gas. Now each patch of space gets the date at which the model ionizes it. At z = 5, gas ionized at z = 6 still has 13,600 K, and gas ionized at z = 8 has 8,200 K. This also brought up a mistake: the earlier estimate let quasars heat helium in places that their light had not reached yet. With that put right the average is 10,300 K, and the model can use its own gas instead of a date picked to fit. It matches the 105 measurements with one number fewer to tune (χ² 83.5). It then agrees with the measured hydrogen rates within 1% on average, and the last neutral gas still goes at z = 5.2. In 14 versions of the fit that stays between z = 5.19 and 5.28. But helium still finished too early, at z = 3.1. And afterwards the gas was too hot: 35% hotter than a 2021 study measures at z = 2 to 3.8.

**Why the gas was too hot and the helium finished too early.** It looked like one mistake, but there were two.

The first was about X-rays. The model's quasars gave off 2.3 times the X-rays that telescopes measure. X-rays get through where other light is stopped, so they heated the gas everywhere. The second was about counting. The model let nearly every strong photon ionize a helium atom, although gas clouds catch many of them first. To see how far the light of quasars gets before it meets helium, a box of gas 400 megaparsecs wide was simulated, with quasars that switch on and off in it.

With both put right, the last helium goes at z = 2.6, 2.5 billion years after the Big Bang and about 400 million years later than before. The gas gets as hot as 14,000 K, where 14,800 K is measured. In the last fit it reached 19,500 K. The new fit matches 116 measurements (χ² 88.6, against 212 with the old sources), and the last neutral hydrogen still goes at z = 5.2. But then the helium seemed to run out too gradually.

**Does the helium run out abruptly?** A 2025 study says so. It finds 60% of it left at z = 3.16 (42% to 72%) and only 2% at z = 2.88 (at most 8%). The model went from 30% to 9% in that time. But nobody sees this helium directly. The Hubble telescope sees how much of a quasar's light it takes, and a model turns that into a share of helium. So this time the spectra themselves were compared. Mock spectra were drawn through the model's own box of quasars, as Hubble would see them, and laid beside the real ones: 185 places along the light of 24 quasars.

The spectra alone cannot tell. At z = 3.16 the light is gone as soon as 3% of the helium still has an electron, so a dark stretch looks the same with 3% and with all of it. What one reads from it depends on the model, above all on where its light comes from and how warm its gas is. The study's model has many steady sources. With few bright quasars and the bubbles around them, the same spectra mean 33% (26% to 39%), and that is where the model was. 50% of the places in its box are dark then, and Hubble sees 57%. If the light inside the bubbles may also be weaker or stronger than those quasars give it, 15% to 49% would do. The study's 60% fits worse either way. In a test, a stand-in for the study's model read 63% from the real spectra. But from mock spectra with 30% left it read 13% to 65%, in two thirds of 48 tries.

At z = 2.88 both ways find very little, 2% to 4%, and there the model did have too much. Now the spectra themselves are in the fit, and 7% is left there. The box also has the light that helium gives off when it catches an electron again, which it lacked before. The last helium goes at z = 2.6, still about 2.5 billion years after the Big Bang. The fit matches 121 measurements (χ² 99.7). [The viewer draws it](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/EarlyUniverse.html#fit) beside the measurements, with the light that Hubble saw, slices through both boxes and [a map of the gas that is still warm](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/EarlyUniverse.html#temperature).

**How much heat the first light leaves.** All these fits had assumed that light heats gas to 20,000 K as it ionizes it, and the measurements would have liked about 15,000 K. So that heat was calculated. Each photon frees one electron and leaves the rest of its energy as heat. Before the gas is fully ionized, the atoms that are left shine and carry some of the heat away again. The brighter the light, the sooner they are gone, and the hotter the gas stays. The calculation matches a published one within half a percent. How bright the light is where it meets neutral gas comes from the model's own box: about a quarter of the average, because most light is near its sources.

The result is about 20,000 K for most of the time and 24,500 K near the end. So the assumption was about right, and nothing else in the fit moves (χ² 101.9 for the same 121 measurements). But the wish for less heat does not go away. The measurements would like about a third less than calculated, by 3 times the error. Two thirds of that come from how often hydrogen is ionized. There the model has 10% more light than measured at z = 4.75 and 10% to 21% more at z = 5.7 to 6.1. What is measured is how much of the light the gas absorbs, and cool gas absorbs more. So either the gas was cooler than calculated or there was less light.

**What is still open.** At z = 2.88 the spectra would like even less helium than the fit has, by about 2 times the error. More quasars seen with Hubble would tell whether that is chance.

The gas at z = 5 is still a little warmer than the coldest set of measurements, by 1.0 to 1.6 times their error, and just before that the model seems to have a little too much light. A measured temperature from z = 5.4 to 6 would tell which of the two is wrong. At z = 2 to 4 two other sets of temperatures were not used. One finds the gas hotter than the model and the other finds it colder, so no model can match both. And the light of the model's quasars is bluer than measured, by 2.7 times the error.

Other things are open as well. How large the last pieces of neutral gas are depends on which galaxies give the light. In a test in which only the larger ones did, the pieces were a third larger and the end came later, at z = 5.0 instead of 5.1. At z = 5.6, just before the end, the model has 4.5% of space neutral, where a 2024 study finds 19% ± 7%.

[Report](UniverseSim/UV_BACKGROUND.md) · [Fit](UniverseSim/SOURCE_FIT.md) · [Helium fit](UniverseSim/HELIUM_FIT.md) · [Quasar light](UniverseSim/QUASAR_LIGHT.md) · [Hydrogen rate](UniverseSim/RATE_SHAPE.md) · [Gas clouds](UniverseSim/GAS_CLOUDS.md) · [Small clouds](UniverseSim/SMALL_CLOUDS.md) · [Clouds through time](UniverseSim/EARLY_CLOUDS.md) · [Early light](UniverseSim/EARLY_PATHS.md) · [Last neutral hydrogen](UniverseSim/PHOTON_COUNT.md) · [Its last pieces](UniverseSim/ISLAND_SIZES.md) · [Too little light](UniverseSim/RATE_GAP.md) · [Gas temperature](UniverseSim/RATE_TEMPERATURE.md) · [Gas patch by patch](UniverseSim/GAS_MIX.md) · [How helium ends](UniverseSim/HELIUM_END.md) · [The spectra of helium](UniverseSim/HELIUM_SPECTRA.md) · [The heat of the first light](UniverseSim/FRONT_HEAT.md) · [cloud_sizes.csv](UniverseSim/runs/early_universe/cloud_sizes.csv) · [uv_background.csv](UniverseSim/runs/early_universe/uv_background.csv) · [forest_fit.csv](UniverseSim/runs/early_universe/forest_fit.csv) · [late_neutral_measured.csv](UniverseSim/runs/early_universe/late_neutral_measured.csv) · [neutral_islands.csv](UniverseSim/runs/early_universe/neutral_islands.csv) · [helium_left_measured.csv](UniverseSim/runs/early_universe/helium_left_measured.csv) · [helium_light_measured.csv](UniverseSim/runs/early_universe/helium_light_measured.csv) · [helium_light.csv](UniverseSim/runs/early_universe/helium_light.csv) · [helium_reading.csv](UniverseSim/runs/early_universe/helium_reading.csv) · [quasar_bubbles.csv](UniverseSim/runs/early_universe/quasar_bubbles.csv)

### The gas temperature

Ionizing light also heats the gas between galaxies. With a published background it reaches 12,200 K as hydrogen finishes ionizing and 16,500 K at 2.2 billion years, when helium loses its second electron. It has cooled to 3,800 K today.

**What it means.** Two of five measured sets agree. The other three find gas that is cooler: the calculation is 20–44% hotter. The five sets also disagree with one another by up to a factor of two, so this comparison cannot yet say which is right. The result is for gas at average density. It is not a temperature for the structure replay.

This calculation follows one parcel of gas. [The fit described above](UniverseSim/FRONT_HEAT.md) follows every patch from the time it was ionized. The viewer shows both, with the spread between the patches.

[Report](UniverseSim/IGM.md) · [Patch by patch](UniverseSim/GAS_MIX.md) · [With the helium put right](UniverseSim/HELIUM_END.md) · [How hot light leaves it](UniverseSim/FRONT_HEAT.md) · [front_heat.csv](UniverseSim/runs/early_universe/front_heat.csv) · [gas_temperature.csv](UniverseSim/runs/early_universe/gas_temperature.csv) · [gas_by_patch.csv](UniverseSim/runs/early_universe/gas_by_patch.csv) · [gas_map.csv](UniverseSim/runs/early_universe/gas_map.csv)

## What the structure replay means

The replay shows gravity pulling slightly uneven matter into filaments inside a box 160 million parsecs (Mpc) wide, which is 520 million light-years, from redshift 19 to 2. Bright areas hold more matter than average. The distances grow with the expansion of space, so a filament that stays put on screen is still expanding with the universe.

| Size of the pattern | Can you trust it? |
|---|---|
| 40–160 Mpc | Yes, for density and speed. Immortalis and RAMSES, an independent code, agree within 0.6% in density, and finer grids change the answer by less than 2.4%. |
| 20–40 Mpc | Not yet. The codes agree within 1.8%, but finer grids still change the answer by up to 8%. |
| Gas pressure and temperature | No. Pressure still depends on the grid, and the starting temperature is artificial. |

Nothing in the box is a real galaxy or a real place. [Measured results](UniverseSim/RESULTS.md) · [Independent checks](UniverseSim/CROSSCHECK.md) · [Status of every part](STATUS.md)

The [three-seed comparison](UniverseSim/FORCE_STUDY.md) points to different causes for two errors. A finer gravity grid helps the dark matter most. The way gas moves between cells matters more for gas density. [A tilted wave](UniverseSim/OBLIQUE.md) should travel at constant pressure even with sideways motion. It still develops pressure errors. This is one reason to avoid reading gas temperatures from the structure replay.

## What the run to today means

The simulated universe used to stop 3.3 billion years after the Big Bang. The Moon in this project's other model is the Moon of today, 10.5 billion years later. Since 31 December 2026 the same box runs through that gap. Gravity moves 16.8 million particles of matter, each as heavy as 9.6 billion suns, in a box that is 522 million light-years wide today. [The page](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/Today.html) plays it.

**What happened in that time.** Matter kept falling together. At the start of the gap 13% of it sat in clumps of more than 190 billion suns, today 41% does. Astronomers call such clumps halos. Galaxies sit in them. The box has 28,099 of them today, and the heaviest weighs 1.9 quadrillion suns. For the last 6.1 billion years space has been growing faster and faster, which slows the gathering down.

| Question | Answer |
|---|---|
| Does another code get the same universe? | For the large things, yes. [RAMSES](UniverseSim/TODAY.md#does-an-independent-code-get-the-same) agrees within 0.2% for the longest waves, and halos of 100 particles or more sit in the same places with about 5% less mass. The centers of halos come out far too thin. |
| Does it match theory? | Yes, within about 10%, for halos of three trillion suns and more and for waves longer than about 20 million light-years. Lighter halos are too few, because the grid is too coarse for them. |
| Does it match telescopes? | The speed at which structure grows agrees with all three surveys. The number of heavy clusters agrees with one count of four, the newest by X-rays. The four differ from each other by up to a factor of four. |
| Can I find the Milky Way in it? | No. The box starts from random waves, so no halo in it is a known one. And one cell is a million light-years wide, more than the radius of the Milky Way's whole halo. One halo that weighs as much has been [run again in fine detail](#what-the-halo-up-close-means). |

**The gap in time is closed. The gap in size is not.** To get from this box to the Milky Way, the Sun and the Moon takes models of their own, each with far finer detail. The first step is [one halo up close](#what-the-halo-up-close-means). [The report](UniverseSim/TODAY.md#what-is-still-missing-between-this-box-and-the-moon) lists these steps and who has done them.

[Report](UniverseSim/TODAY.md) · [All data files](UniverseSim/runs/today/README.md) · [halos_today.csv](UniverseSim/runs/today/halos_today.csv) · [epochs.csv](UniverseSim/runs/today/epochs.csv) · [comparisons.csv](UniverseSim/runs/today/comparisons.csv)

## What the halo up close means

A galaxy like ours sits in a clump of dark matter about 1.4 million light-years across, its halo. In the run to today such a halo is a blur of about 119 particles. On 1 January 2027 one of them was run again with particles 4,096 times lighter, 488,955 of them in the halo today. [The page](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/MilkyWay.html) flies from the whole box into it and plays its history.

**What happened to it.** It had half of its mass 9.6 billion years ago, 1.0 to 1.6 billion years earlier than the usual halo that weighs as much. The last heavy clump, with 10% of its mass, fell in 7.9 billion years ago. Since then only lighter ones came. 126 clumps that were once heavy enough for a galaxy have dissolved in it, and 64 are still there.

| Question | Answer |
|---|---|
| Is it the Milky Way? | No. It was picked because it weighs as much, 1.15 trillion suns, and has been left alone for as long. Its small clumps come from random waves. |
| Does more detail change it? | Hardly. With particles eight times heavier its mass differs by 0.6% and its rotation by at most 3%. The number of small clumps does depend on the detail. |
| Do other codes get the same halo? | Yes, [two of them](UniverseSim/MILKY_WAY.md#does-it-hold). RAMSES gets its mass within 0.1% and its rotation within 5%, beyond 65,000 light-years from the middle. GIZMO gets them within 1.3% and 2%, beyond 26,000 light-years. Both ran it with heavier particles than the finest version. |
| Could the Milky Way sit in it? | By its rotation, yes. With the measured stars and gas in the middle the disk turns at 236 km/s at the place of the Sun. Measured are 229. |
| Does it have as many small clumps as other halos? | No, fewer. Tests with other programs show that the method is right, and three more halos of the box, run in the same way, have the usual number. This one formed early, so its clumps had longer to dissolve. The rest is chance. |
| Are there enough small clumps for the galaxies around the Milky Way? | Not among those that this run can follow. 64 clumps that once weighed more than 320 million suns are left, and 126 have dissolved. Around the Milky Way 220 to 265 galaxies are expected. So its faintest ones must sit in lighter clumps. [The next section](#what-the-small-galaxies-mean) gives the clumps stars and counts again. |

**What is missing.** Gas, stars that form by themselves, Andromeda beside it, and the Large Magellanic Cloud, which is falling into the real Milky Way right now. The smallest distance that counts in the run is 2,123 light-years, so there is no Sun in it either. [The report](UniverseSim/MILKY_WAY.md#what-is-still-missing) lists what each would take.

[Report](UniverseSim/MILKY_WAY.md) · [All data files](UniverseSim/runs/milky_way/README.md) · [small_clumps.csv](UniverseSim/runs/milky_way/small_clumps.csv) · [rotation.csv](UniverseSim/runs/milky_way/rotation.csv) · [comparisons.csv](UniverseSim/runs/milky_way/comparisons.csv)

## What the small galaxies mean

Small galaxies circle the Milky Way. 67 are known, and many faint ones have not been found yet. Each should sit in a small clump of dark matter. So the halo up close was run once more from 11.7 billion years ago to today, this time with a galaxy in its middle that is as heavy as ours and grows as ours did. Then published rules gave its small clumps stars. [Further down on the same page](https://jerichoskyreyes.github.io/Immortalis/UniverseSim/runs/MilkyWay.html#galaxies) they stand next to the real ones.

| Question | Answer |
|---|---|
| Are there as many as around the Milky Way? | About. Four halos as heavy as ours have 8, 19, 16 and 18 small galaxies brighter than 130,000 suns. The Milky Way has 14. |
| Do all rules say so? | They differ by a factor of about 3. For this halo five of them give 8 to 23. The main one was made from galaxies around 27 others like ours and knows nothing of our own. |
| What does the large galaxy do? | It tears small clumps apart that come close. Within 330,000 light-years 54% of them are left, as in published runs (51%). It also draws the dark matter in and makes the halo rounder. |
| Are they at the right distances? | Nearly. If the clumps that the run has lost count with what should be left of them, 34% are within 330,000 light-years, where 42% are expected around the Milky Way. Without them it would be 29%. |
| What does not fit? | The 14 brightest real ones lie near one plane. Those of the four simulated halos do so less, as in most other simulations. |
| What stays open? | Where the faintest ones sit. Gas falls together and forms stars only in clumps that are heavy enough. By a published limit 99 of the clumps here ever were, or up to 151 if the first light came late. About 265 small galaxies are expected around the Milky Way. So lighter clumps should hold some, too. |

**What to keep in mind.** The run has too few particles to keep small clumps whole near the middle. 36% of the bright small galaxies here sit in clumps that it has lost, and a published formula says what the pull of the halo has left of each of those on its orbit. Runs with heavier and with lighter particles then agree on the number of clumps, but the masses are right only within a factor of two to three. Nothing was fitted to the Milky Way here, but the halos were picked because they weigh as much. And no small galaxy here stands for a real one.

[Report](UniverseSim/SATELLITES.md) · [small_galaxies.csv](UniverseSim/runs/milky_way/small_galaxies.csv) · [known_satellites.csv](UniverseSim/runs/milky_way/known_satellites.csv) · [galaxies_by_brightness.csv](UniverseSim/runs/milky_way/galaxies_by_brightness.csv) · [satellite_comparisons.csv](UniverseSim/runs/milky_way/satellite_comparisons.csv)

## What the Moon and Earth results mean

The site is **CR1** on Connecting Ridge, 17 km from the south pole. Each heading in the [WorldSim README](WorldSim/README.md) has the method, the checks and the sources.

| Question | Answer | How far to trust it | Data |
|---|---|---|---|
| How thick is the crust? | The far side is 8.0–8.8 km thicker than the near side in all four maps made from NASA's GRAIL gravity mission. | The maps' average thickness runs from 34 to 43 km, so the difference between the sides is firmer than the thickness itself. | [grail_mantles.csv](WorldSim/outputs/grail_mantles.csv) |
| What is inside? | 84 models match the Moon's mass and its moment of inertia (how the mass is spread). | They match because the mantle is adjusted until they do, so those two numbers cannot say which is right. 76 also have a plausible upper mantle. [Moon report](WorldSim/MOON_REPORT.md) | [lunar_cases.csv](WorldSim/outputs/lunar_cases.csv) |
| Does the orbit match? | With the Sun's pull, within 1.5 km of JPL's DE421 orbit tables over four 28-day windows. | Short windows only, each started from JPL's own data. The simpler orbit in the report page leaves the Sun out and drifts by 14,000–29,000 km. | [orbit_de421.json](WorldSim/evidence/orbit_de421.json) |
| [How cold is the ground?](WorldSim/README.md#ground-temperatures) | 54–199 K at the surface, about 111 K one metre down. | The model is 16–40 K colder than the Diviner instrument at CR1. The real ground may be warmer. | [thermal.json](WorldSim/outputs/thermal.json) |
| [How much soil stops radiation?](WorldSim/README.md#radiation-under-regolith-cover) | 2.7 cm of piled soil brings NASA's October 1989 design storm down to the 30-day limit. 1.2 m removes only 35% of the cosmic-ray dose. Even a suit stays under NASA's 0.9 mSv a day for long stays on a surface, at 0.84. | Published doses, converted to thickness. Other recent models give cosmic-ray doses 40–50% higher, which would exceed that limit under less than about 0.9 m of soil, and NASA's 1988 solar-storm doses are 8–23 times higher. | [radiation.json](WorldSim/outputs/radiation.json) |
| [How hard do moonquakes shake?](WorldSim/README.md#moonquake-loads) | 0.94 of lunar gravity once in 475 years at the Apollo 17 site. | One published study that uses Earth equations. CR1 has no calculation of its own. | [seismic.json](WorldSim/outputs/seismic.json) |
| [Where are landings and bases planned?](WorldSim/README.md#moon-map) | Near the south pole: NASA's nine Artemis landing regions, Moon Base I on the Connecting Ridge where CR1 sits, Chang'e 7 on Shackleton's rim and four Chang'e 8 candidate areas. The VIPER marker uses the centre of Mons Mouton. | Plans change. NASA and China publish regions or place names, not landing points, and the Artemis III landing has moved to Artemis IV. | [moon_sites.csv](WorldSim/data/moon_sites.csv) |
| [How strong is gravity at CR1?](WorldSim/README.md#local-gravity) | 1.6230 m/s², with the plumb line 76 arcseconds off the direction to the Moon's centre. | Based on NASA's GRAIL model plus terrain. Level ground departs from map heights by metres over a few kilometres. | [gravity.json](WorldSim/outputs/gravity.json) |
| [Does the Moon stretch as measured?](WorldSim/README.md#tidal-stretch-of-the-interior-models) | 7–10% less than GRAIL measures over a month, before the rock is allowed to creep. | Creep and a soft layer above the core can close the gap. The layer is inferred, not seen. | [moon_love.json](WorldSim/outputs/moon_love.json), [moon_creep.json](WorldSim/outputs/moon_creep.json) |

In the [lunar tide follow-up](WorldSim/LUNAR_TIDES.md), 38 of the 39 candidate interiors meet the original approximate loss limits at both long periods. The last one lies just outside. A 1% increase in the limits would admit it. These data do not pick out a unique interior.

## Get the numbers

**Early universe.** Thirty-five files in [UniverseSim/runs/early_universe](UniverseSim/runs/early_universe): 34 CSV tables and `data.json`, which holds all of them. The [data dictionary](UniverseSim/runs/early_universe/README.md) gives the unit and meaning of every column. Files ending in `_measured` hold the published measurements with their errors and sources. `comparisons.csv` lists every comparison and its verdict.

In Excel or Google Sheets, open the CSV directly. In Python:

    import csv
    with open("UniverseSim/runs/early_universe/gas_temperature.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    print(rows[60]["z"], rows[60]["t0_published_uv_K"])      # 3.0 16478.1

**The run to today.** Twelve files in [UniverseSim/runs/today](UniverseSim/runs/today): 11 CSV tables and `data.json`, which holds all of them, with [their own data dictionary](UniverseSim/runs/today/README.md).

**The halo up close.** Twenty-one files in [UniverseSim/runs/milky_way](UniverseSim/runs/milky_way): twenty CSV tables and `data.json`, with [their data dictionary](UniverseSim/runs/milky_way/README.md). `small_clumps.csv` lists the small clumps one by one, `small_galaxies.csv` the galaxies in them, and `known_satellites.csv` the real ones.

**Check records.** Each early-universe report has a `UniverseSim/runs/*_check.json` with full precision, the comparison with other codes and the numerical tests.

**Moon and Earth.** CSV and JSON files are in [WorldSim/outputs](WorldSim/outputs), and the report page links each one.

**Large files.** The 3D fields and the NASA maps are not in Git. [DATA.md](DATA.md) says what they are and how to get or rebuild them.

## Run it yourself

You need [Python](https://www.python.org/downloads/) 3.12 or newer. Version 3.11 is enough for `tools/` and WorldSim. On Windows type `py` wherever this page says `python`. Run the commands in a terminal opened in the project folder. [AGENTS.md](AGENTS.md#checks) has the exact setup for Jericho's PC.

**Check that nothing is broken.** No packages needed, under a minute:

    python tools/verify.py

**Run the tests.**

    cd WorldSim
    python -m unittest discover -s tests -t .
    cd ../UniverseSim
    python -m pip install -r requirements-field.txt
    python -m validation.verify_release
    python -m unittest discover -s tests -t .

The WorldSim tests take under a minute, and 17 of them skip if the NASA maps are missing. The UniverseSim tests take 4–8 minutes. `verify_release` takes about two minutes and recomputes the stored decisions.

**Use one solver.** The early-universe solvers need only Python itself. From `UniverseSim`:

    from immortalis.igm import IntergalacticGas
    gas = IntergalacticGas()
    print(gas.T(3.0))                                        # temperature in K at redshift 3

**Rebuild a page after a change.** The two early-universe commands need the packages installed above.

| Page or file | Command | Time |
|---|---|---|
| Early-universe viewer and CSV files | From `UniverseSim`: `python -m validation.early_view` | 1 minute |
| The same, only checking | From `UniverseSim`: `python -m validation.early_view --check` | 1 minute |
| Page and files of the run to today | From `UniverseSim`: `python -m validation.today_view` | seconds |
| Page and files of the halo up close | From `UniverseSim`: `python -m validation.milky_way_view` | seconds |
| Earth and Moon report, offline | From `WorldSim`: `python start.py --quick --no-download --no-open`. Without the NASA maps it replaces the saved report with a shorter one, so use a copy of the folder. | under a minute |
| Earth and Moon report with the NASA maps | From `WorldSim`: `python start.py` | 6–12 minutes, 370 MB of downloads the first time |
| The run to today itself | Needs RAMSES and 10 GB of memory. See [REPRODUCE.md](UniverseSim/REPRODUCE.md#run-the-box-on-to-today). | 3 hours |
| The halo up close itself | Needs the run to today, RAMSES, Rockstar and GIZMO. See [REPRODUCE.md](UniverseSim/REPRODUCE.md#run-one-halo-again-in-fine-detail). | About 8 hours |
| The small galaxies themselves | Needs the runs of the halo up close. See [REPRODUCE.md](UniverseSim/REPRODUCE.md#give-the-halo-a-galaxy-and-its-clumps-stars). | About 7 hours |
| Structure replay | Needs the large arrays. See [REPRODUCE.md](UniverseSim/REPRODUCE.md). | hours |
| Website | Steps in [AGENTS.md](AGENTS.md#website), after merging | minutes |

Run `validation.early_view` again whenever one of the early-universe solvers or check records changes. `tools/verify.py` stops if the viewer no longer matches the check records. Only `--check` runs the solvers again, so use it after changing one.

## What not to use these results for

- **No construction, mission-safety or site-selection decisions.** The lunar numbers are for study and planning questions.
- **No temperatures from the structure replay.** It has no heating by light, no cooling and no stars.
- **No real places in the run to today.** Its clusters are not Virgo or Coma, and it has no Milky Way. Do not read anything from the inside of its halos.
- **No statements about our own galaxy from the halo up close.** It weighs as much as the Milky Way's halo and was picked for that. Its small galaxies are not the known satellites. Their stars and the galaxy in the middle were put in and did not form there, and there is no gas.
- **No claim that the two models are joined.** Both now reach today, but the smallest cell of the simulated universe is a million light-years wide, and the halo up close ends at 2,100 light-years. [Exchange](Exchange/README.md) compares only units and dates.

What still fails is listed in [STATUS.md](STATUS.md), and the open questions are in [UniverseSim/OPEN_QUESTIONS.md](UniverseSim/OPEN_QUESTIONS.md) and [WorldSim/TASKS.md](WorldSim/TASKS.md).
