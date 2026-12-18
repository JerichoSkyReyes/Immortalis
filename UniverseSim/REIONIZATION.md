# Reionization and the optical depth

[See it drawn](runs/EarlyUniverse.html) · [Plain-language guide](../GUIDE.md#what-the-early-universe-results-mean) · [Data files](runs/early_universe/README.md)

Until 17 December 2026 the engine kept Planck's reionization optical depth, τ = 0.0561, as a number in its parameter set and used it nowhere. [immortalis/reionization.py](immortalis/reionization.py) now turns it into an ionization history after recombination and computes the mapping between τ and the redshift at which the universe was half reionized, z_re, on the engine's own expansion. Like the recombination and nucleosynthesis solvers it uses only the Python standard library. The comparisons below are recorded in [runs/reionization_check.json](runs/reionization_check.json).

## What is computed

The model is the tanh history that Planck 2018 used to quote z_re ([Planck 2018 VI](https://arxiv.org/abs/1807.06209), footnote in Sect. 3.3) and that CAMB uses by default ([Lewis 2008](https://arxiv.org/abs/0804.3865), App. B):

- Hydrogen and the first electron of helium are ionized together. The ionized fraction is [1 + tanh((y_re − y)/Δy)]/2, with y = (1 + z)^3/2 and Δy = 1.5 (1 + z_re)^1/2 Δz. Planck fixed the width at Δz = 0.5.
- The second electron of helium comes free in a second tanh step at z = 3.5 with width 0.4, switched on below z = 5.5. The values are CAMB 2.0.5's defaults (`fortran/reionization.f90`, read on 17 December 2026). The code was written from the equations and copies none of CAMB.
- Above z_start = z_re + 8 Δz the history is that of [recombination](RECOMBINATION.md). Below it, the tanh rises from recombination's leftover electron fraction.
- τ is the Thomson optical depth from today to z_start, with the leftover electrons from recombination not counted, as in CAMB and Planck. The integral uses 8-point Gauss–Legendre panels placed around both steps. z_re is found from τ by bisection on 0 ≤ z_re ≤ 50.

The helium fraction and mean hydrogen mass are those of the recombination solver.

At Planck's τ = 0.0561 ± 0.0071 (TT,TE,EE+lowE+lensing+BAO), with the PArthENoPE helium fraction Planck used:

| Quantity | Value |
|---|---:|
| z_re (half of hydrogen ionized) | 7.841 |
| z_re for τ ± 1σ | 7.11 to 8.54 |
| 10% ionized | z = 8.38 |
| 90% ionized | z = 7.28 |
| Contribution of helium's second electron to τ | 0.00133 (2.4%) |

One solution takes about 0.03 s.

## Against Planck 2018

Planck quotes z_re as a derived parameter of its chains. At the published best-fit point (Table 1, TT,TE,EE+lowE: H₀ = 67.32, ω_b = 0.022383, ω_c = 0.12011, τ = 0.0543), the mapping is deterministic, and this solver gives z_re = 7.6795 against Planck's 7.68. The posterior means of Table 2 are not exactly the mapped values of the mean τ, but they agree just as closely:

| Planck 2018 column | τ | z_re, this solver | z_re, Planck | Difference |
|---|---:|---:|---:|---:|
| TT,TE,EE+lowE+lensing+BAO | 0.0561 ± 0.0071 | 7.841 | 7.82 ± 0.71 | +0.03 σ |
| TT,TE,EE+lowE+lensing | 0.0544 ± 0.0073 | 7.691 | 7.67 ± 0.73 | +0.03 σ |

This checks the expansion history, the electron density and the integral against the code Planck used. It is not an independent measurement: τ itself comes from Planck's large-angle polarization.

## Against other codes

**CAMB 2.0.5** ran the same model with the same parameters and helium fraction. For τ from 0.02 to 0.15, z_re differs by 3.5 × 10⁻⁶ to 1.2 × 10⁻⁵. The ionization histories agree to 5 × 10⁻⁹ below z = 6 and to 3 × 10⁻⁵ through the hydrogen step (z ≤ 9). Between z = 10 and 12 they differ by up to 4 × 10⁻⁴ of the small leftover fraction (about 2 × 10⁻⁴), because CAMB takes it from the last grid point before z_start and its recombination differs slightly from this one.

**CLASS** (pinned commit, `reio_camb`) is an independent C implementation of the same shape, run with CAMB's helium width of 0.4 instead of CLASS's default 0.5.

- CLASS counts the leftover electrons in its τ. Computed that way at the same z_re, this solver gives 0.0561082 and CLASS 0.056107. They differ by 1.2 × 10⁻⁶, about one unit in the last of the six decimals CLASS prints.
- For τ = 0.0561, CLASS gives z_re = 7.84057, 6.9 × 10⁻⁴ lower than here. The difference comes entirely from that definition: the leftover electrons add 8 × 10⁻⁶ to τ.
- The histories agree to 2.6 × 10⁻⁶ below z = 7 and 4.8 × 10⁻⁴ through the step. CLASS's tail between z = 9 and 11.5 is up to 1% lower, where x_e is about 3 × 10⁻⁴. CAMB agrees with this solver there, and the tail changes τ by less than 10⁻⁷. Its cause was not traced.

**Numerics.** In a universe with H ∝ (1 + z)^3/2, the optical depth of a tanh in y has a closed form. The solver matches it to 10⁻¹² (unit test). For the real expansion it matches a 400,001-point Simpson rule to 1 × 10⁻¹¹.

## Against measured neutral fractions

τ fixes one number about reionization. Quasar spectra and galaxies measure how much hydrogen was still neutral at particular redshifts. The table compares those measurements with the neutral fraction 1 − x_HII of the tanh history at Planck's τ. The last column gives the model's range for τ ± 1σ. All values were read from the arXiv abstracts on 17 December 2026.

| z | Measured x_HI | Method | Source | Model at τ = 0.0561 | Model, τ ± 1σ |
|---|---:|---|---|---:|---:|
| 5.6 | ≤ 0.04 + 0.05 | Dark pixels in quasar Lyα and Lyβ forests | [McGreer et al. 2015](https://arxiv.org/abs/1411.5375) | 0.0002 | 0.000–0.003 |
| 5.9 | ≤ 0.06 + 0.05 | Same | [McGreer et al. 2015](https://arxiv.org/abs/1411.5375) | 0.001 | 0.000–0.009 |
| 7.0 | 0.59 +0.11 −0.15 | Lyα emission of Lyman-break galaxies | [Mason et al. 2018](https://arxiv.org/abs/1709.05356) | 0.036 | 0.003–0.39 |
| 7.0 | 0.70 +0.20 −0.23 | Quasar damping wing, J0252−0503 | [Wang et al. 2020](https://arxiv.org/abs/2004.10877) | 0.036 | 0.003–0.39 |
| 7.09 | 0.48 ± 0.26 | Quasar damping wing, ULAS J1120+0641 | [Davies et al. 2018](https://arxiv.org/abs/1802.06066) | 0.050 | 0.004–0.48 |
| 7.08 | 0.40 +0.21 −0.19 | Same quasar, another analysis | [Greig et al. 2017](https://arxiv.org/abs/1606.00441) | 0.048 | 0.004–0.47 |
| 7.54 | 0.60 +0.20 −0.23 | Quasar damping wing, ULAS J1342+0928 | [Davies et al. 2018](https://arxiv.org/abs/1802.06066) | 0.23 | 0.02–0.85 |
| 7.54 | 0.21 +0.17 −0.19 | Same quasar, another analysis | [Greig et al. 2019](https://arxiv.org/abs/1807.01593) | 0.23 | 0.02–0.85 |

The model respects the dark-pixel limits that put the end of reionization near z ≈ 6. At z ≈ 7, however, the tanh at Planck's mean τ is 96% ionized, while every measurement there finds 40–70% of hydrogen still neutral. Against the data errors alone that is 3.7 σ for Mason et al. and 2.9 σ for Wang et al. At τ − 1σ the model reaches 0.39 at z = 7, inside every error bar. The tension is between a mid-point near 7.8, with Planck's narrow width, and the measured neutral gas at z = 7. A later or wider transition fits both, as the fits below show. Lyman-alpha forest measurements that find reionization still finishing at z ≈ 5.3 ([Bosman et al. 2022](https://arxiv.org/abs/2108.03699)) point the same way.

**What the measurements imply for τ on their own.** The same shape was fitted to the measurements alone, with flat priors on 5 ≤ z_re ≤ 12 and, where free, 0.1 ≤ Δz ≤ 3. The two analyses of each quasar are alternatives and were never combined: set A uses Davies et al., set B uses Greig et al., and both include McGreer, Mason and Wang.

| Set | Width | z_re | τ implied | Against Planck's 0.0561 ± 0.0071 | Best χ² (6 points) |
|---|---|---:|---:|---:|---:|
| A | Δz = 0.5 | 6.96 ± 0.12 | 0.0475 ± 0.0012 | −1.2 σ | 3.4 |
| A | free (0.88 ± 0.32) | 7.07 ± 0.25 | 0.0487 ± 0.0024 | −1.0 σ | 2.1 |
| B | Δz = 0.5 | 7.22 ± 0.45 | 0.050 ± 0.005 | −0.7 σ | 17.9 |
| B | free (1.6 ± 0.5) | 7.84 ± 0.60 | 0.056 ± 0.006 | +0.0 σ | 9.7 |

Astrophysical measurements of the neutral fraction alone give a CMB optical depth within 1.2 σ of Planck's. That is an independent check of τ, though it inherits the tanh shape. Set B fits badly with Δz = 0.5 because Greig et al. find little neutral gas at z = 7.54 while Mason and Wang find a lot at z = 7.0. No monotonic history fits both well.

## Limits

- The tanh is a convenient shape, not a model of how galaxies reionized the universe. Its width is fixed, so a history with the right τ can have the wrong neutral fraction at z ≈ 7, as shown above. [IONIZING_SOURCES.md](IONIZING_SOURCES.md) computes the history from measured galaxies and quasars instead.
- The tanh history carries no gas temperature. [IGM.md](IGM.md) computes the temperature, and a different ionization history, from a published ultraviolet background. That history ends reionization near z = 6 and fits the neutral fractions above better.
- The volume runs (z = 19 to 2) do not use this history and contain no reionization, cooling or feedback.
- The neutral-fraction measurements rest on models of quasar continua, galaxy emission and reionization topology. Their errors are those quoted by the authors.
- The validation ran on Linux. The Windows run is listed in [HANDOFF.md](../HANDOFF.md).

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt), and with CLASS built as in [REPRODUCE.md](REPRODUCE.md):

    python -m validation.reionization_check --class-root ../scratch/class
    python -m unittest tests.test_reionization

The check takes about half a minute. Without `--class-root` the CLASS rows are left out. `python -m validation.verify_release` recomputes the default solution and the Planck rows offline.
