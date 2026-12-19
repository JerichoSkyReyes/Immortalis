# What two JWST galaxy samples change about reionization

The [baseline source model](IONIZING_SOURCES.md) predicts a Thomson optical depth of **0.05182**. Using the UV light inferred from two BEACON samples for the brighter galaxies brings it to **0.05018**. Extending the change to fainter galaxies gives **0.04614 or 0.04591**, depending on how their numbers are estimated. Most of that larger shift comes from assumptions about galaxies fainter than the published integration limit. The baseline and its fitted parameters stay unchanged.

## Survey inputs

[Kreilgaard et al. (2026), BEACON III, version 2](https://arxiv.org/html/2604.17963v2) give two Schechter fits in Table 3. Their UV luminosity densities are integrals of the fitted functions for absolute AB magnitudes brighter than −17 at 1500 Å. The bounds come from the 16th and 84th percentiles of those integrals. The last two columns below are calculations in this repository. All three density columns use 10²⁵ erg s⁻¹ Hz⁻¹ per comoving Mpc³. The normalization φ★ is in units of 10⁻⁵ in the convention of their Eq. 5.

| JWST selection | Nominal z | M★ | φ★ | Faint slope α | Published density | Integrated rounded fit | Baseline to −17 |
|---|---:|---:|---:|---:|---:|---:|---:|
| F090W dropouts | 7.5 | −21.27 | 3.55 | −2.18 | 2.48 (+0.42, −0.25) | 2.473 | 5.314 |
| F115W dropouts | 10 | −20.35 | 2.25 | −2.16 | 0.45 (+0.31, −0.07) | 0.447 | 0.797 |

The nominal redshifts stand in for broad selections. No survey selection function is folded into the model. BEACON's F150W upper limit supplies no additional point here. The authors report relatively low number densities compared with some other JWST surveys and constrain the F115W faint slope with a prior of −3 to −2.1 (Sections IV.3–IV.5). Both slopes here are below −2, so the total light depends strongly on the chosen faint limit.

## How the comparison works

The baseline uses the smooth fit of [Bouwens et al. (2021), Section 4.2](https://arxiv.org/pdf/2102.07775) at 1600 Å. Both surveys use a flat cosmology with Ωₘ = 0.3 and H₀ = 70 km s⁻¹ Mpc⁻¹. The calculation compares densities in that common cosmology. It maps the engine's −13 magnitude threshold into the survey frame by adding 5 log₁₀ of the engine-to-survey comoving distance ratio. The resulting cuts are −12.954 and −12.955. The common H(z) conversion cancels in density ratios.

The default UV spectrum is flat in luminosity per unit frequency. For a spectrum with Lλ proportional to λ raised to β, the 1600-to-1500 Å luminosity ratio is (1600/1500) raised to β + 2. The color tests below adjust the AB cuts as well as the luminosities.

At z = 7.5 and 10, galaxies brighter than −17 contribute 37.1% and 17.9% of the baseline galaxy light down to the engine limit. [The calculation](validation/jwst_sources.py) makes three alternative choices for the remaining light.

| Choice | Assumption | Galaxy rate factor at 7.5 | At 10 |
|---|---|---:|---:|
| `bright_only` | Replace only the brighter contribution, keeping the old faint contribution | 0.802 | 0.922 |
| `same_multiplier` | Apply the ratio of the two bright densities to every galaxy luminosity | 0.467 | 0.565 |
| `schechter_tail` | Normalize the BEACON fit to the published integral at −17 and extend its shape to the faint cut | 0.546 | 0.354 |

Each factor multiplies the rate of ionizing photons escaping from galaxies. The logarithm of the factor varies linearly between z = 6, 7.5, 10 and 12. The factor is one at both endpoints and outside this range. These endpoints are modeling choices. Quasars, the helium mass fraction (0.245415), clumping factor (3), escape fraction (0.2), and log₁₀ ionizing photon production efficiency (25.2 in Hz/erg) stay at the [fiducial settings](runs/ionizing_sources_check.json).

## Results and controls

The two redshifts record when ionized hydrogen first fills half and then all of the volume. Lower redshift means later. The last column is the fraction of the volume still neutral at z = 7.

| Calculation | Optical depth τ | Change in τ | Half | Full | Neutral at 7 |
|---|---:|---:|---:|---:|---:|
| Baseline | 0.051821 | 0 | 6.929 | 5.965 | 52.5% |
| Brighter contribution only | 0.050180 | −0.001641 | 6.709 | 5.841 | 59.9% |
| Same multiplier throughout | 0.046144 | −0.005678 | 6.284 | 5.629 | 75.1% |
| Extended BEACON fit | 0.045910 | −0.005911 | 6.324 | 5.651 | 74.7% |

Each pair below gives τ with one assumption varied at a time. The density test shifts both bins together to their published lower or upper values. It holds the shape of each fit fixed. The endpoint test changes the redshifts where the rate returns to baseline.

| Calculation | Both low / both high | β = −2.5 / −1.5 | Endpoints 7–11 / 5–14 |
|---|---:|---:|---:|
| Brighter contribution only | 0.04999 / 0.05064 | 0.05008 / 0.05028 | 0.05059 / 0.04995 |
| Same multiplier throughout | 0.04537 / 0.04823 | 0.04586 / 0.04644 | 0.04760 / 0.04505 |
| Extended BEACON fit | 0.04520 / 0.04770 | 0.04567 / 0.04616 | 0.04724 / 0.04491 |

Halving the solver's redshift step from 0.01 to 0.005 changes τ by less than 6.3 × 10⁻⁸ and either hydrogen milestone by less than 1.3 × 10⁻⁵ in redshift for each nominal alternative. The controls explore sensitivity. They omit the joint distribution of fit parameters, the survey selection uncertainties and any refit of escape or photon production efficiency.

## Other optical depth constraints

[Genesini et al. (2026)](https://arxiv.org/abs/2603.22454) infer τ = 0.0575 (+0.0048, −0.0058) at 68% confidence using large-scale Planck and WMAP E-mode polarization alone. The baseline lies just inside their interval of 0.0517–0.0623. All three nominal alternatives fall below it. The background parameters already use Planck data.

[Thornton et al. (2026), preprint](https://arxiv.org/abs/2612.07860) find a model-dependent 95% upper limit of 0.0686 from their baseline analysis of the kinetic Sunyaev–Zel'dovich effect and the Lyman-alpha forest. All four calculations lie below that limit. Neither comparison supplies a joint likelihood or selects a faint-end model.

## Reproduce

Run from `UniverseSim/` with the [saved baseline](runs/ionizing_sources_check.json) in place.

```sh
python -m unittest tests.test_jwst_sources
python -m validation.jwst_sources
```

The [tests](tests/test_jwst_sources.py) integrate both Schechter fits independently in magnitude bins and check the partition of light, color, redshift interpolation, unchanged quasar rates and invalid inputs. The second command checks the baseline optical depth and hydrogen milestones, then writes [runs/jwst_sources.json](runs/jwst_sources.json) with all scenarios and controls.
