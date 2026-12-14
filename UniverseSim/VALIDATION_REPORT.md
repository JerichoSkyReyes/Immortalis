# Immortalis v8.2 dev - background validation report

Generated 2026-12-12 19:48 UTC by `validation/run_validation.py`.

- solver: `immortalis.cosmology/2.0.0`
- parameter set: `planck18_TTTEEE_lowE_lensing_BAO`
- parameter hash: `846a489b561a73d29fc75f245e1668bcb5624a16795d489eb944e2ac437be598`
- Python 3.15.2 on Windows AMD64
- CAMB: version 2.0.5
- SciPy: available

Computed outputs are compared with stored reference inputs. Tolerances are stated per quantity; there is no universal tolerance.

## 1. Derived background quantities

| quantity | value |
|---|---|
| `Omega_b` | 0.04897468162 |
| `Omega_cdm` | 0.2606667599 |
| `Omega_gamma` | 5.402015137e-05 |
| `Omega_nu_massive_today` | 0.001409424829 |
| `Omega_nu_massless_today` | 2.491297342e-05 |
| `Omega_m_planck_convention` | 0.3110508664 |
| `Omega_r_today` | 7.90766348e-05 |
| `Omega_de` | 0.6888702005 |
| `closure_residual` | 0 |
| `rho_crit0_kg_m3` | 8.598814257e-27 |
| `T_nu0_K` | 1.952783587 |
| `age_Gyr` | 13.78718908 |
| `z_eq_planck_definition` | 3386.776208 |
| `q0` | -0.5332657624 |
| `sum_mnu_over_omega_nu_eV` | 92.99194803 |

## 2. Against published Planck 2018 TT,TE,EE+lowE+lensing+BAO

`numerical` = how well we reproduce the same model. `sigma` = offset in units of the published observational uncertainty. These are different questions and are reported separately.

| quantity | this engine | Planck | published 1-sigma | rel. diff | sigma |
|---|---|---|---|---|---|
| Omega_m | 0.311051 | 0.3111 | 0.0056 | -1.58e-04 | -0.009 |
| age_Gyr | 13.787189 | 13.787 | 0.02 | +1.37e-05 | +0.009 |
| z_eq | 3386.776208 | 3387.0 | 21.0 | -6.61e-05 | -0.011 |
| r_drag_Mpc | 147.213571 | 147.21 | 0.23 | +2.43e-05 | +0.016 |
| r_star_Mpc | 144.567162 | 144.57 | 0.22 | -1.96e-05 | -0.013 |

r_drag and r_star take z_drag / z_star as INPUTS from Planck; this engine does not solve recombination. They are nonetheless a sharp test of H(a) from the radiation era to last scattering.

## 3. Analytic limits (closed-form cosmologies)

Disagreement here would be a bug, so the target is machine precision.

| case | scale factor | relative error |
|---|---|---|
| Einstein-de Sitter, t = (2/3H0)a^(3/2) | 0.01 | 4.44e-16 |
| Einstein-de Sitter, t = (2/3H0)a^(3/2) | 0.1 | 2.22e-16 |
| Einstein-de Sitter, t = (2/3H0)a^(3/2) | 1.0 | 2.22e-16 |
| flat matter+Lambda, sinh^(2/3) solution | 0.1 | 2.22e-16 |
| flat matter+Lambda, sinh^(2/3) solution | 1.0 | 4.44e-16 |
| de Sitter, H = const | all | 0.00e+00 |

## 4. Identities and round trips

| check | worst relative error |
|---|---|
| closure sum(Omega_i) - 1 | 0.00e+00 |
| E(a=1) - 1 | 0.00e+00 |
| a -> t -> a round trip | 7.39e-13 |
| Etherington duality D_L = (1+z)^2 D_A | 2.22e-16 |
| neutrino species split sums to total | 0.00e+00 |

## 5. Quadrature convergence

| requested rtol | achieved rel. error vs rtol=1e-14 |
|---|---|
| 1e-06 | 4.79e-12 |
| 1e-08 | 8.82e-12 |
| 1e-10 | 4.02e-12 |
| 1e-12 | 2.10e-14 |

**IntegrationWarning** on ln(a) in [-10, -5]: The occurrence of roundoff error is detected, which prevents the requested tolerance from being achieved. The error may be underestimated.

**IntegrationWarning** on ln(a) in [-5, -2]: The occurrence of roundoff error is detected, which prevents the requested tolerance from being achieved. The error may be underestimated.

Independent check: integrating the identical H(a) with SciPy QUADPACK gives 13.7871890849 Gyr against this engine's 13.7871890849 Gyr, a relative difference of 1.74e-12. The two share H(a) but not the quadrature, so this isolates integration error.

## 6. Cross-validation against CAMB

CAMB 2.0.5, identical primary parameters (H0, omega_b, omega_cdm, Omega_k, N_eff, m_nu, T_cmb, w0, wa).

### 6a. Expansion rate H(z)

| z | this engine (km/s/Mpc) | CAMB | rel. diff |
|---|---|---|---|
| 0 | 67.66 | 67.66 | +0.00e+00 |
| 0.5 | 89.22573271 | 89.22569117 | +4.66e-07 |
| 1 | 120.6273969 | 120.6273069 | +7.46e-07 |
| 5 | 557.8512589 | 557.8506759 | +1.04e-06 |
| 10 | 1379.77418 | 1379.772701 | +1.07e-06 |
| 100 | 38823.51614 | 38823.41165 | +2.69e-06 |
| 1000 | 1357318.58 | 1357318.475 | +7.69e-08 |
| 3387 | 10500229.82 | 10500228.4 | +1.35e-07 |
| 10000 | 74855557.83 | 74855555.51 | +3.09e-08 |
| 100000 | 6576948271 | 6576948268 | +5.01e-10 |
| 1e+06 | 6.479116073e+11 | 6.479116072e+11 | +1.76e-10 |
| 1e+07 | 6.469251811e+13 | 6.46925181e+13 | +1.75e-10 |
| 1e+08 | 6.468264561e+15 | 6.46826456e+15 | +1.75e-10 |

Worst absolute relative difference over 0 <= z <= 1e8: **2.69e-06**.

### 6b. Distances and derived parameters

| quantity | this engine | CAMB | rel. diff |
|---|---|---|---|
| comoving distance z=0.5 (Mpc) | 1946.4326 | 1946.4331 | -2.34e-07 |
| comoving distance z=1.0 (Mpc) | 3395.6819 | 3395.6832 | -3.96e-07 |
| comoving distance z=1089.8 (Mpc) | 13884.827 | 13884.841 | -9.55e-07 |
| r_drag at CAMB z_drag (Mpc) | 147.21438 | 147.21413 | +1.68e-06 |
| r_star at CAMB z_star (Mpc) | 144.56824 | 144.56799 | +1.72e-06 |
| z_eq | 3386.7762 | 3387.147 | -1.09e-04 |
| age (Gyr) | 13.787189 | 13.786916 | +1.98e-05 |

### 6c. Comparing age estimates

The numerical integral of CAMB H(z) below runs from z=0 to z=3e7.

| source of age | Gyr | rel. diff vs integral of CAMB's H(z) |
|---|---|---|
| integral of CAMB's own H(z) | 13.7871975043 | - |
| this engine | 13.7871890849 | -6.11e-07 |
| CAMB `physical_time(0)` | 13.7869160895 | -2.04e-05 |

Compare the residuals for CAMB physical_time and integrated H(z) above. These results alone do not establish the internal cause of any discrepancy.

## 7. What the v7 approximation cost

v7 used a fixed `Omega_r = 9.1e-5` as a pure a^-4 fluid and took `Omega_m = 0.3111` from Planck, which already includes the massive neutrino. The neutrino was therefore counted twice and never left the radiation regime.

| z | v7 error vs CAMB | v8 error vs CAMB | improvement |
|---|---|---|---|
| 1 | 8.30e-05 | 7.46e-07 | 111x |
| 10 | 2.78e-04 | 1.07e-06 | 260x |
| 100 | 1.14e-03 | 2.69e-06 | 422x |
| 1000 | 1.19e-03 | 7.69e-08 | 15509x |
| 3387 | 8.46e-05 | 1.35e-07 | 626x |
| 100000 | 1.99e-03 | 5.01e-10 | 3962093x |
| 1e+07 | 2.13e-03 | 1.75e-10 | 12150891x |

- v7 age: 13.785948 Gyr (rel. diff vs CAMB -7.02e-05)
- v8 age: 13.787189 Gyr (rel. diff vs CAMB +1.98e-05)

## 8. Validity domain

- Background evaluation defaults to a >= 1e-09 (z <= 1e+09), an adopted cutoff. Integrals to earlier times use a model extrapolation. Below that g_*(T) changes and the photon temperature does not scale as 1/a; the solver raises `OutsideValidityDomain` unless explicitly overridden.
- This background report excludes recombination and spatial structure. See example/FIELD.json for the separate linear field.
- Reported agreement is with CAMB's **background**, not its perturbation output.

