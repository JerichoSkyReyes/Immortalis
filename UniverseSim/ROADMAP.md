# UniverseSim research roadmap

This development snapshot covers a periodic box from redshift 19 to 2. The immediate goal is to determine which spatial scales and gas quantities the numerical methods can resolve. [Measured results](RESULTS.md) describe the current limits. The steps below are proposed work.

## 1. Separate gravity resolution from particle sampling

The [64³ → 128³ sampling experiment](REFINEMENT.md) now covers all three matched seeds. Extend it to 128³ → 192³ with the same initial phases, bandwidth, volume and expansion history. [The force study](FORCE_STUDY.md) now varies the corrected gravity grid and gas reconstruction independently on all three seeds. Repeat the two uncorrected fine-grid controls on seeds 43 and 44, measure the effect of smaller time steps, then test the doubled force grid with a finer transport grid. Track mass drift, momentum, step rejection, particle displacement and complex Fourier errors.

Keep the 20–40 comoving Mpc band visible even when a test fails. The 64³ → 128³ comparison fails there in both codes. The single 192³ full-background result gives useful evidence for seed 42 only. Before attempting 256³, measure memory use and repeat the allocation check on a smaller grid.

## 2. Test second-order initial conditions for two species

Extend the pressureless growth checks to species with distinct initial transfer functions and velocities. Isolate the quadratic part by reversing the sign of the linear perturbation. Compare against an independent two-component calculation and test sensitivity to the starting epoch and the mapping from particle displacements to cell averages. Keep the present shared growth coefficient as a control.

## 3. Extend independent comparisons

Repeat matched runs at a finer resolution supported by both solvers. The current RAMSES input path requires a power-of-two mesh. For each engine, report changes under time and mesh refinement alongside the differences between engines. Retain the [existing criteria](validation/criteria.py) and explicitly document any new criteria before the run. Test the impact of additional background species separately.

## 4. Resolve the cold-gas discrepancy

Keep total energy as the baseline. The [oblique test](OBLIQUE.md) now activates both x and y fluxes. Test interacting waves and a resolved shock next, using [the single-wave controls](TRANSPORT.md) to separate pressure errors from physical heating. Measure pre-collapse entropy, shock width, pressure integrals, signed and absolute energy corrections, and the sensitivity to time step and pressure correction. Use the independent layer solver for plane symmetry and seek another three-dimensional comparison. Require pressure convergence and agreement on the controlled problems before interpreting temperatures or adding cooling, reionization and feedback.

## 5. Compute the early thermal history

[Recombination](RECOMBINATION.md) is now computed by the engine, with an effective three-level atom checked against Planck 2018, CAMB and CLASS. So are [the primordial abundances](BBN.md), with a nucleosynthesis network checked against PRIMAT, PArthENoPE, PRyMordial and the measured helium and deuterium, and [the reionization history](REIONIZATION.md) with its optical depth, checked against Planck 2018, CAMB, CLASS and measured neutral fractions. [The gas temperature after reionization](IGM.md) follows from a published ultraviolet background, checked against its authors' calculation and five sets of measured Lyman-alpha forest temperatures. [Reionization by measured galaxies and quasars](IONIZING_SOURCES.md) replaces the tanh shape with ionized fractions computed from the measured luminosity functions, checked against Madau & Haardt's calculation, Planck's τ, the neutral fractions and measured ionizing emissivities. [The ultraviolet background](UV_BACKGROUND.md) of those sources gives photoionization and heating rates, checked against Puchwein et al.'s own calculation, measured photoionization rates and mean free paths, and drives the gas temperature. [The source fit](SOURCE_FIT.md) fits the escape fraction, the quasar light and the size of the last neutral islands to the measured photoionization rates and the mean free path at z = 6, with that background in the loop. [The helium fit](HELIUM_FIT.md) adds the measured He II photoionization rates and frees the quasar spectral index. [The quasar light check](QUASAR_LIGHT.md) puts the measured escape fraction and spectrum of quasars into that fit and removes the shortage of quasar light it had found. [The hydrogen rate check](RATE_SHAPE.md) and [the gas cloud check](GAS_CLOUDS.md) add DESI's paths and absorption and counted clouds, and the shape of the hydrogen rate then fits. [The small cloud check](SMALL_CLOUDS.md) adds clouds counted by size, which need a third group of clouds of about 10¹⁷ cm⁻². [The early cloud check](EARLY_CLOUDS.md) finds that this group did not multiply like the others, and that a steady number of them is as good as a falling one. [The early path check](EARLY_PATHS.md) adds the paths at z = 5.1–5.9, which fit once the clouds respond to the fading light. The next steps, in order:

- Resolve why [direct HYREC-2](HYREC.md) and CLASS with HyRec give different residual electron fractions at z = 20. Test a second cosmology and run CosmoRec directly.
- Propagate all nuclear rate uncertainties in the nucleosynthesis network by Monte Carlo, as PRIMAT and PArthENoPE do, and replace the 2004 rate fits with current evaluations. Find why helium-3 and lithium-7 fall 3–4% below PRIMAT with PRIMAT's own rates.
- Add the QED corrections to the plasma (N_eff = 3.044) to the nucleosynthesis background.
- Repeat the [JWST sensitivity check](JWST_SOURCES.md) with other galaxy surveys, explicit selection functions and covariance for the fitted luminosity functions.
- Make the clouds and the reionization history agree. [The fit](EARLY_PATHS.md#against-data-that-were-not-fitted) sends 13 times as many photons into gas clouds at z = 5.3 as gas of average density recombines, while the reionization part assumes a clumping factor of 3. Let the clouds' recombinations set that factor, with clouds that respond to the light, and see whether hydrogen reionization then ends later than z = 5.69, as Spina et al. 2024 and Hashemi et al. 2026 find.
- Look at the hydrogen rate, which the model misses by 17% on average and by 35% at z = 4.75. [How the middle clouds change after z = 3.5](EARLY_CLOUDS.md#what-would-settle-it) waits for a survey that counts clouds of 10¹⁶–10^17.5 cm⁻² there.
- Tell a low escape fraction of quasars from a low count of them. Both [fit the forests](QUASAR_LIGHT.md#fewer-quasars-instead-of-less-escape). Use counts of faint quasars at z = 3–4, further direct measurements of their ionizing light, and Gaikwad et al. 2025's He II fractions, which prefer the lower count.
- Replace the single island radius of [the source fit](SOURCE_FIT.md#neutral-islands-before-overlap) with a size distribution and ionized shells, and compare with simulated island sizes at z = 5.5–6. Follow gas ionized at different times instead of one parcel, since the fit's two bounding temperature histories differ by a factor of 1.8 at z = 6.
- Find out whether the measured forest temperatures that lie below the Puchwein et al. background's (the model is 20–44% hotter) point to weaker heating or to a systematic in the methods. Add the spread of temperatures that patchy reionization leaves before z ≈ 5.
- Bring photoheating and cooling into the gas of the volume runs only after the cold-pressure work in item 4 passes, and compare their late gas temperatures with [IGM.md](IGM.md) first.

## Eventual link with WorldSim

Keep each project independently runnable. The [exchange](../Exchange/README.md) compares epochs, units and source identities. A physical link would require intervening evolution to the same epoch, a justified mapping across spatial scales and tests of the transferred quantities. There is no present-day Earth or Moon trajectory in this box.

See [current questions](OPEN_QUESTIONS.md), the [reproduction guide](REPRODUCE.md) and the [historical roadmap](history/8.4/ROADMAP.md).
