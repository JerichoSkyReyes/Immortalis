# Direct recombination check against HYREC-2

On 18 December 2026, standalone HYREC-2 gave **z\* = 1089.773655** with the same expansion history and number densities as UniverseSim. The default `planck` fit gave a value **0.026559 higher**. The `cosmorec` fit reduced the difference to **0.003548**, while increasing the largest electron fraction difference during helium recombination. This comparison covers one flat ΛCDM cosmology. No production setting changed.

The [record](runs/hyrec_check.json) and [four sampled histories](runs/hyrec_samples.npz) preserve these results. [The original comparison](RECOMBINATION.md) includes CLASS, CAMB and the Planck data.

## What is independent

The [driver](validation/hyrec_driver.c) calls [HYREC-2 at fe23a4d](https://github.com/nanoomlee/HYREC-2/tree/fe23a4d18efac7dd18fd4b16d07256f0c986a2a4) directly, without CLASS or CAMB. The [10 December upstream fix](https://github.com/nanoomlee/HYREC-2/commit/fe23a4d18efac7dd18fd4b16d07256f0c986a2a4) concerns the temperature scaling of SWIFT. The authors report no effect at the standard 2.7255 K used here. [Ali-Haïmoud & Hirata](https://arxiv.org/abs/1011.3758) describe the radiative transfer calculation used by FULL. [Lee & Ali-Haïmoud](https://arxiv.org/abs/2007.14114) describe the faster SWIFT approximation.

UniverseSim integrates the [RECFAST equations](RECOMBINATION.md) with two sets of fitted coefficients. The `cosmorec` label denotes the CAMB 2.0.5 RECFAST refit discussed by [Lewis (2026)](https://arxiv.org/abs/2607.14854). A direct CosmoRec run remains open.

All runs use [the Planck TT,TE,EE+lowE+lensing+BAO set](immortalis/parameters.py), h = 0.6766, ω_b = 0.02242, ω_cdm = 0.11933, N_eff = 3.046, one 0.06 eV neutrino and the [same PArthENoPE value](runs/recombination_check.json) Y_He = 0.24541487035598883. Reionization and energy injection are off.

- **Native SWIFT and FULL** use HYREC-2's own H(z), n_H0 = 1.89882772 × 10⁻⁷ cm⁻³ and helium to hydrogen number ratio 0.08189074. The SWIFT driver agrees with upstream's standalone program to 4.87 × 10⁻¹¹ relative or better for x_e and T_m at all 2,900 integer redshifts from 1 through 2900.
- **Matched FULL** takes H(z) from UniverseSim on HYREC-2's external input grid (105,859 samples, spacing 8000/105859). It uses UniverseSim's n_H0 = 1.89877382 × 10⁻⁷ cm⁻³ and number ratio 0.08189289. UniverseSim counts deuterium as hydrogen. Matching those three inputs together moves z\* from 1089.777558 to 1089.773655.
- **Matched FULL with half the step** changes Δln(a) from 8.49 × 10⁻⁵ to 4.245 × 10⁻⁵ and increases the external H(z) grid to 211,717 points. Together these changes move z\* by +0.000040, z_drag by +0.000042 and x_e by at most 1.11 × 10⁻⁶ relative over 20 ≤ z ≤ 2900. The two effects are not separated.

## What changed in the comparison

[The comparison code](validation/hyrec_check.py) uses a common UniverseSim background to convert every electron history into acoustic scales. It integrates cubic splines of the Thomson and drag depth derivatives and locates the crossings at depth one. Sound horizons and distances also use UniverseSim. This isolates the effect of different electron histories on these quantities. An independent prediction of CMB spectra would require additional calculations.

| Quantity | Matched FULL | `planck` minus FULL | `cosmorec` minus FULL |
|---|---:|---:|---:|
| z\* | 1089.773655 | +0.026559 | +0.003548 |
| z_drag | 1059.988711 | +0.014040 | +0.004129 |
| r\* (Mpc) | 144.569457 | −0.002313 | −0.000309 |
| r_drag (Mpc) | 147.215500 | −0.001272 | −0.000374 |
| 100 θ\* | 1.041204943 | −0.000017044 | −0.000002277 |

Using every second integer redshift instead of every integer from 0 through 2900 shifts matched FULL z\* by +0.00000173. For both local fits, the sampled z\* agrees with the production optical depth integrator within 9 × 10⁻⁸. These are checks of the projection alone.

The table below lists the largest absolute difference per band, preserving the sign of 100 × (local x_e / matched FULL x_e − 1). Here x_e is the number of free electrons per hydrogen nucleus. Bands include both endpoints.

| Redshift | `planck` | `cosmorec` |
|---|---:|---:|
| 1700–2900 | −0.324% at 1805 | −0.450% at 1844 |
| 1300–1700 | −0.022% at 1300 | −0.017% at 1700 |
| 800–1300 | −0.115% at 1177 | −0.026% at 1208 |
| 200–800 | +0.271% at 567 | +0.244% at 559 |
| 20–200 | +0.832% at 20 | +0.825% at 20 |

The reference matters at low redshift. At z = 20 the same `planck` fit was 0.578% above [CLASS with HyRec](runs/recombination_check.json). CLASS uses a [different integration path](https://github.com/lesgourg/class_public/blob/9c8c7f6fa9db61d82859cd381b62ecfd360eb554/external/HyRec2020/wrap_hyrec.c). In standalone HYREC-2, switching from native FULL to native SWIFT changes x_e by at most 0.00725% across all five bands. That is too small to explain the gap by itself. A comparison of the integration paths at low redshift is still needed.

The largest temperature differences over those bands are −0.0303% at z = 85 for `planck` and −0.0328% at z = 84 for `cosmorec`. At z = 19 the matched FULL run gives x_e = 0.0002082103 and T_m = 8.45533 K. The [volume initial state](runs/thermal_start.json) used a different helium input (0.24570). These homogeneous histories leave the pressure error in the evolving gas unresolved.

## Reproduce

From `UniverseSim` with NumPy and SciPy from [requirements-field.txt](requirements-field.txt), replay the recorded histories and run the tests offline.

    python -m validation.hyrec_check
    python -m unittest tests.test_hyrec

To regenerate the reference histories, use GCC and a separate upstream checkout. These commands keep the new outputs outside the tracked run directory.

    git clone -c core.autocrlf=false https://github.com/nanoomlee/HYREC-2.git ../scratch/HYREC-2
    git -C ../scratch/HYREC-2 checkout --detach fe23a4d18efac7dd18fd4b16d07256f0c986a2a4
    python -m validation.hyrec_check --source ../scratch/HYREC-2 --out ../scratch/direct
    python -m validation.hyrec_check --out ../scratch/direct

The runner verifies [15 upstream file hashes](validation/hyrec_sources.json) before building in temporary directories. FULL selects the corresponding model in the temporary history.h. The half-step build also changes DLNA_HYREC in hydrogen.h. The upstream checkout remains unchanged. The recorded run used Windows, CPython 3.15.2 and MSYS2 GCC 16.2.0 with the default output directory `runs`. Compiler, platform, inputs, model settings and source digests are recorded alongside the samples. The offline replay checks these samples against their saved summary without compiling C or downloading files.
