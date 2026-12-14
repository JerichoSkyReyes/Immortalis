# Physics & Cosmology Reference Values for a Universe Simulation Engine (status as of December 2026)

The physics a universe simulator needs is well pinned down from about 1 second after the Big Bang to the present. Use **CODATA 2022** for constants, **PDG 2024/2025** for particle properties and **Planck 2018 ΛCDM** (cross-checked against DESI DR2) for cosmology, and each value has a citable source. Some parameters are genuinely contested: H0 (≈67–68 vs ≈73 km/s/Mpc), whether dark energy is constant, the spectral index n_s (Planck 0.965 vs ACT 0.974), the neutron lifetime (≈878 s vs ≈888 s) and primordial lithium. For these, the engine should expose parameters rather than hard-code one answer. Anything before inflation ends (t ≲ 10⁻³² s) is model-dependent or unknown.

## TL;DR
- **Hard-code the exact SI constants** (c, h, e, k_B, N_A). **Load the measured ones** (G, α, masses) from CODATA 2022 with their uncertainties. G is the worst-known constant (relative uncertainty 2.2×10⁻⁵).
- **Default cosmology:** Planck 2018 TT,TE,EE+lowE+lensing+BAO flat ΛCDM: H0 = 67.66 ± 0.42 km/s/Mpc, Ω_m = 0.3111 ± 0.0056, age 13.787 ± 0.020 Gyr.
  - Provide switchable alternatives: SH0ES H0 ≈ 73.2 ± 0.9, DESI DR2 w0waCDM, and ACT DR6 n_s ≈ 0.974.
- **Treat the epochs by confidence level.**
  - Firm (measured): BBN, recombination and later.
  - Lattice/theory-grounded: QCD crossover at 156.5 ± 1.5 MeV and the electroweak crossover.
  - Model-dependent: inflation and reheating.
  - Unknown: the Planck epoch and the reason the constants have their values.

---

## Key Findings
1. **Constants:** The 2019 SI redefinition made h, e, k_B, N_A and c exact, so ħ, σ_SB, R (gas constant) and the Faraday constant are also exact. Everything else (G, α, particle masses, R∞, a0) is measured.
2. **Cosmology:** Six-parameter flat ΛCDM fits the CMB extremely well. However:
   - **Hubble tension.** SH0ES's baseline H0 = 73.04 ± 1.04 km/s/Mpc (Riess et al., ApJL 934, L7, 2022) "exceeds the Planck+ΛCDM result by 5σ." The CCHP/TRGB team's best estimate is H0 = 70.39 ± 1.22 (stat) ± 1.33 (sys) ± 0.70 (σSN) (Freedman et al., ApJ 985, 203, 2025). They report that, once SN-calibration systematics are counted, "the tension is reduced to 3.0σ."
   - **Dark energy.** DESI DR2+CMB prefers evolving dark energy (w0 > −1, wa < 0) at 3.1σ, and at 2.8–4.2σ when supernovae are added.\[1\] The DES-Dovekie supernova recalibration (Popovic et al., arXiv:2511.07517) gives w0 = −0.803 ± 0.054 and wa = −0.72 ± 0.21 with CMB+DESI DR2. That is 3.2σ, "reduced from 4.2σ for DES-SN5YR," or "only a weak preference for evolving dark energy" (Bayesian odds about 5:1).
3. **Inflation:** r < 0.036 (BK18) or < 0.032 (Planck PR4+BK18) rules out V ∝ φ² inflation.\[2\] Starobinsky/plateau models were favoured by Planck, but ACT DR6 P-ACT-LB gives n_s = 0.9743 ± 0.0034 (Louis et al.; Calabrese et al., JCAP 11 (2025) 062/063). Drewes et al. (arXiv:2505.01129) say this "excludes the Starobinsky and Higgs inflationary models at 2σ level."
4. **BBN:** D and ⁴He agree with the CMB baryon density. Observed ⁷Li/H is below the prediction "by a factor of 3.3, corresponding to a 4.4σ discrepancy" (the "lithium problem"; PDG 2025 BBN review, Fields, Molaro & Sarkar). The review adds that "this strengthens the case for stellar depletion as the leading resolution."
5. **Particles:** PDG 2024/2025 gives m_H = 125.20 ± 0.11 GeV, m_t = 172.57 ± 0.29 GeV and α_s(M_Z) = 0.1180 ± 0.0009.\[3\]\[4\]\[5\]\[6\] Neutrino mass is limited to < 0.45 eV (KATRIN, direct) and Σm_ν < 0.064 eV (DESI+CMB, model-dependent).\[1\]\[7\]
6. **Dark matter:** Direct detection has found nothing; LZ (2025) excludes σ_SI > 2.2×10⁻⁴⁸ cm² at 40 GeV.\[8\]

---

## 1. Fundamental Constants (CODATA 2022)

Primary source: Mohr, Newell, Taylor & Tiesinga, "CODATA Recommended Values of the Fundamental Physical Constants: 2022", Rev. Mod. Phys. 97, 025002 (2025), arXiv:2409.03787; database at physics.nist.gov/constants.\[9\]

| Constant | Value | Rel. unc. | Status |
|---|---|---|---|
| Speed of light c | 299 792 458 m s⁻¹\[10\] | — | EXACT (defined) |
| Planck constant h | 6.626 070 15 × 10⁻³⁴ J Hz⁻¹\[9\] | — | EXACT |
| Reduced Planck ħ = h/2π | 1.054 571 817… × 10⁻³⁴ J s | — | EXACT (derived) |
| Elementary charge e | 1.602 176 634 × 10⁻¹⁹ C | — | EXACT |
| Boltzmann k_B | 1.380 649 × 10⁻²³ J K⁻¹ | — | EXACT |
| Avogadro N_A | 6.022 140 76 × 10²³ mol⁻¹ | — | EXACT |
| Newtonian G | 6.674 30(15) × 10⁻¹¹ m³ kg⁻¹ s⁻² | 2.2 × 10⁻⁵\[10\] | MEASURED |
| Fine-structure α | 7.297 352 5643(11) × 10⁻³ | 1.6 × 10⁻¹⁰\[10\] | MEASURED |
| α⁻¹ | 137.035 999 177(21) | 1.6 × 10⁻¹⁰\[9\] | MEASURED |
| Electron mass m_e | 9.109 383 7139(28) × 10⁻³¹ kg = 0.510 998 950 69(16) MeV/c² | 3.1 × 10⁻¹⁰ | MEASURED |
| Proton mass m_p | 1.672 621 925 95(52) × 10⁻²⁷ kg = 938.272 089 43(29) MeV/c² | 3.1 × 10⁻¹⁰ | MEASURED |
| Neutron mass m_n | 1.674 927 500 56(85) × 10⁻²⁷ kg = 939.565 421 94(48) MeV/c² | 5.1 × 10⁻¹⁰ | MEASURED |
| m_p/m_e | 1836.152 673 426(32) | 1.7 × 10⁻¹¹\[10\] | MEASURED |
| Rydberg R∞ = α² m_e c/2h | 10 973 731.568 157(12) m⁻¹ | 1.1 × 10⁻¹² | MEASURED |
| Rydberg energy hcR∞ | 13.605 693 122 990(15) eV | 1.1 × 10⁻¹² | MEASURED |
| Bohr radius a0 = ħ/(α m_e c) | 5.291 772 105 44(82) × 10⁻¹¹ m | 1.6 × 10⁻¹⁰ | MEASURED/DERIVED |
| Stefan–Boltzmann σ = 2π⁵k_B⁴/(15h³c²) | 5.670 374 419… × 10⁻⁸ W m⁻² K⁻⁴ | — | EXACT (derived) |
| Fermi constant G_F/(ħc)³ | 1.166 3787(6) × 10⁻⁵ GeV⁻² | 5.1 × 10⁻⁷ | MEASURED (muon lifetime) |

**Why G is uniquely poor.** G is measured with torsion balances and atom interferometers, and the individual experiments disagree by many of their own error bars. CODATA therefore inflates the uncertainty, leaving G at a relative uncertainty of 2.2 × 10⁻⁵.\[11\] That is about 10⁵ times worse than α and has not improved since 2018. For simulation purposes it is irrelevant: astronomical dynamics use GM products, which are known far better (e.g., GM_⊙ = 1.327 124 400 41 × 10²⁰ m³ s⁻², IAU nominal).

**Planck units** (DERIVED from CODATA G, ħ, c, k_B; uncertainty dominated by G, ≈1.1 × 10⁻⁵):

| Unit | Definition | Value |
|---|---|---|
| Planck length l_P | √(ħG/c³) | 1.616 255(18) × 10⁻³⁵ m |
| Planck time t_P | √(ħG/c⁵) = l_P/c | 5.391 247(60) × 10⁻⁴⁴ s |
| Planck mass m_P | √(ħc/G) | 2.176 434(24) × 10⁻⁸ kg |
| Planck energy E_P | m_P c² | 1.220 890(14) × 10¹⁹ GeV |
| Planck temperature T_P | E_P/k_B | 1.416 784(16) × 10³² K |
| Reduced Planck mass M̄_P | m_P/√(8π) | ≈ 2.435 × 10¹⁸ GeV (used in inflation formulas) |

---

## 2. Cosmological Parameters

### 2a. Planck 2018 base-ΛCDM
Source: Planck Collaboration VI, A&A 641, A6 (2020), arXiv:1807.06209, Table 2. All values are MODEL-DEPENDENT: they are inferred assuming flat ΛCDM with one massive neutrino of 0.06 eV.

| Parameter | TT,TE,EE+lowE+lensing | +BAO (recommended default) |
|---|---|---|
| H0 [km s⁻¹ Mpc⁻¹] | 67.36 ± 0.54 | 67.66 ± 0.42\[12\] |
| Ω_b h² | 0.02237 ± 0.00015 | 0.02242 ± 0.00014\[13\] |
| Ω_c h² | 0.1200 ± 0.0012 | 0.11933 ± 0.00091\[13\] |
| 100θ_MC | 1.04092 ± 0.00031 | 1.04101 ± 0.00029\[13\] |
| τ (reionization optical depth) | 0.0544 ± 0.0073 | 0.0561 ± 0.0071\[13\] |
| ln(10¹⁰ A_s) | 3.044 ± 0.014\[14\] | 3.047 ± 0.014 |
| A_s (k = 0.05 Mpc⁻¹) | ≈ 2.10 × 10⁻⁹ | ≈ 2.105 × 10⁻⁹ |
| n_s | 0.9649 ± 0.0042\[14\]\[15\] | 0.9665 ± 0.0038 |
| Ω_m | 0.3153 ± 0.0073 | 0.3111 ± 0.0056\[12\]\[14\] |
| Ω_Λ | 0.6847 ± 0.0073 | 0.6889 ± 0.0056 |
| σ8 | 0.8111 ± 0.0060\[14\] | 0.8102 ± 0.0060 |
| Age [Gyr] | 13.797 ± 0.023 | 13.787 ± 0.020 |
| z_eq | 3402 ± 26 | 3387 ± 21 |
| z_* (last scattering) | 1089.92 ± 0.25 | 1089.80 ± 0.21 |
| r_* (sound horizon at z_*) [Mpc] | 144.43 ± 0.26 | 144.57 ± 0.22 |
| z_drag | 1059.94 ± 0.30 | 1060.01 ± 0.29 |
| r_drag [Mpc] | 147.09 ± 0.26 | 147.21 ± 0.23 |

Extensions from the same paper:
- **Curvature:** Ω_K = −0.0106 ± 0.0065 (TT,TE,EE+lowE+lensing), tightening to Ω_K = 0.0007 ± 0.0019 with BAO. That is flat to 0.2%.\[13\]
- **Effective neutrino number:** N_eff = 2.99 ± 0.17. ΔN_eff < 0.30 (95%).\[16\]
- **Tensors:** r_0.002 < 0.056 (95%, with BK15).

**Other background quantities:**
- **CMB temperature:** T0 = 2.72548 ± 0.00057 K. MEASURED (COBE/FIRAS recalibrated; Fixsen 2009, ApJ 707, 916, arXiv:0911.1955).
- **Standard-Model N_eff:** 3.044. DERIVED (theory: Bennett et al. 2021, JCAP 04, 073; Froustey et al. 2020 give 3.0440 ± 0.0002). The value exceeds 3 because neutrinos decouple incompletely before e± annihilation.
- **Radiation density.** DERIVED from T0 and N_eff:
  - Ω_γ h² = 2.47 × 10⁻⁵.
  - Ω_r = Ω_γ[1 + (7/8)(4/11)^{4/3} N_eff] = Ω_γ(1 + 0.2271 N_eff).
  - That gives Ω_r h² ≈ 4.15 × 10⁻⁵, so Ω_r ≈ 9.1 × 10⁻⁵ for h = 0.674.
  - Massive neutrinos become non-relativistic at late times; CAMB/CLASS handle this exactly.
- **Critical density:** ρ_c = 3H0²/(8πG) = 1.878 × 10⁻²⁶ h² kg m⁻³. DERIVED.
- **Hubble time:** 1/H0 = 9.778 h⁻¹ Gyr.
- **Baryon-to-photon ratio:** η = n_b/n_γ ≈ 273.9 × 10⁻¹⁰ Ω_b h², i.e. 6.1 × 10⁻¹⁰. DERIVED.

### 2b. DESI BAO (2024–2025)
**DESI DR1** (arXiv:2404.03002, 2024). DESI+CMB+SNe preferred w0 > −1, wa < 0 at 2.5–3.9σ depending on the supernova sample.\[17\]

**DESI DR2** (Abdul Karim et al., arXiv:2503.14738; Phys. Rev. D 112, 083515, 2025): BAO from more than 14 million galaxies and quasars.\[17\]

| Quantity | Value | Status |
|---|---|---|
| ΛCDM, DESI+CMB: H0 | 68.17 ± 0.28 km/s/Mpc\[18\] | MODEL-DEPENDENT |
| ΛCDM, DESI+CMB: Ω_m | 0.3027 ± 0.0036\[18\] | MODEL-DEPENDENT |
| ΛCDM, DESI BAO alone: Ω_m | 0.2975 ± 0.0086 | MODEL-DEPENDENT |
| ΛCDM, DESI+BBN: H0 | 68.51 ± 0.58\[19\] | MODEL-DEPENDENT |
| Σm_ν (95%, DESI+CMB, ΛCDM) | < 0.064 eV | MODEL-DEPENDENT (< 0.16 eV in w0waCDM)\[17\] |
| w0waCDM preference, DESI+CMB | 3.1σ | DISPUTED |
| w0waCDM preference, +SNe | 2.8σ (Pantheon+) to 4.2σ (DES-SN5YR)\[1\] | DISPUTED |
| DESI BAO alone, w0wa preference | 1.7σ\[17\] | — |

**Has the dynamical dark energy hint survived?** Partly, but it is unresolved:
- The DES-Dovekie supernova recalibration (Popovic et al., arXiv:2511.07517) gives w0 = −0.803 ± 0.054 and wa = −0.72 ± 0.21 with CMB+DESI DR2. That is a significance of 3.2σ, "reduced from 4.2σ for DES-SN5YR," or "only a weak preference for evolving dark energy" (Bayesian odds about 5:1).
- Analyses adding DESI DR1 bispectrum full-shape information move w0 from −0.49 ± 0.25 to −0.64 ± 0.26 and wa from −1.52 ± 0.77 to −1.04 ± 0.82, toward ΛCDM. They leave a 2.8σ DESI+CMB preference (arXiv:2606.23936).\[20\]
- A 2026 MNRAS combined analysis (DESI DR2 + DES Y6 BAO) finds w0 = −0.740 ± 0.082 and wa = −0.893 ± 0.285: a ~3σ preference "without decisive Bayesian evidence."\[21\]
- **Recommendation:** default to Λ (w = −1) and offer w(a) = w0 + wa(1 − a) as an option.

### 2c. The Hubble tension

| Measurement | H0 [km/s/Mpc] | Method |
|---|---|---|
| Planck 2018 (ΛCDM) | 67.36 ± 0.54 | CMB, early universe |
| Planck + BAO | 67.66 ± 0.42 | CMB + BAO |
| DESI DR2 + CMB | 68.17 ± 0.28 | BAO + CMB |
| SH0ES (Riess et al. 2022, ApJL 934, L7) | 73.04 ± 1.04\[22\] (5σ above Planck+ΛCDM) | Cepheid–SN Ia ladder |
| SH0ES HST full set (AAS 246, 2025) | 73.17 ± 0.86\[23\] | Cepheid–SN Ia |
| SH0ES HST+JWST Cepheid+TRGB, 55 SNe (2025) | 73.18 ± 0.88\[24\] | Combined ladder |
| SH0ES JWST-only subsample (16 hosts) | 72.6 ± 2.0\[23\] | JWST Cepheids |
| CCHP (Freedman et al. 2025, ApJ 985, 203) | 70.39 ± 1.22 (stat) ± 1.33 (sys) ± 0.70 (σSN); tension reduced to 3.0σ | TRGB with HST+JWST, 24 SN Ia calibrators |
| CCHP 2021 | 69.8 ± 0.6 (stat) ± 1.6 (sys)\[25\] | TRGB |

**Interpretation.**
- JWST has ruled out Cepheid crowding as the cause of the tension: JWST and HST distances differ by a mean of 0.03 mag, against the 0.18 mag tension.\[23\]
- Freedman et al. argue that the local calibration "does not support a tension level of 5σ." With other error treatments they get ~2.6σ.\[25\]
- Most independent ladders cluster at 72–74, but the field has not converged.
- **For the engine:** H0 is a user parameter, defaulting to 67.66 (self-consistent with the Planck ΛCDM parameter set).

---

## 3. Friedmann Equations and Numerical Forms

Governing equations (GR with an FLRW metric). These are exact within the model.

- **First Friedmann equation:** H² = (ȧ/a)² = (8πG/3)ρ − kc²/a² + Λc²/3
- **Acceleration equation:** ä/a = −(4πG/3)(ρ + 3p/c²) + Λc²/3
- **Continuity:** ρ̇ + 3H(ρ + p/c²) = 0. For p = wρc², this gives ρ ∝ a^{−3(1+w)}.
- **Equations of state:**
  - Radiation and relativistic neutrinos: w = 1/3 (ρ ∝ a⁻⁴).
  - Matter (CDM + baryons): w = 0 (ρ ∝ a⁻³).
  - Curvature: effectively w = −1/3 (∝ a⁻²).
  - Λ: w = −1 (constant).
  - DESI-style option: w(a) = w0 + wa(1−a), with ρ_DE ∝ a^{−3(1+w0+wa)} exp[−3wa(1−a)].\[17\]

**Integration form** (a = 1/(1+z), a0 = 1):

H(a) = H0 √[Ω_r a⁻⁴ + Ω_m a⁻³ + Ω_k a⁻² + Ω_Λ], with Ω_k = 1 − Ω_r − Ω_m − Ω_Λ.

| Quantity | Expression |
|---|---|
| Cosmic time | t(a) = ∫₀^a da′ / [a′ H(a′)] |
| Age | t0 = ∫₀^∞ dz / [(1+z) H(z)] |
| Lookback time | t_L(z) = ∫₀^z dz′ / [(1+z′) H(z′)] |
| Conformal time | η = ∫ dt/a = ∫₀^a da′ / [a′² H(a′)] |
| Comoving distance | χ(z) = c ∫₀^z dz′ / H(z′) |
| Transverse comoving distance | D_M = χ (k=0); (c/H0)/√Ω_k · sinh(√Ω_k H0 χ/c) (Ω_k>0); sin form for Ω_k<0 |
| Luminosity / angular distances | D_L = (1+z) D_M; D_A = D_M/(1+z) |
| Deceleration | q = Ω_r(a) + Ω_m(a)/2 − Ω_Λ(a); q0 ≈ −0.53 (Planck+BAO) |

**Scale-factor solutions** (DERIVED):
- **Radiation era:** a ∝ t^{1/2}, H = 1/(2t).
- **Matter era:** a ∝ t^{2/3}, H = 2/(3t).
- **Λ era:** a ∝ exp(H_Λ t), with H_Λ = H0√Ω_Λ.
- **Exact flat matter+Λ solution:** a(t) = (Ω_m/Ω_Λ)^{1/3} sinh^{2/3}[(3/2)√Ω_Λ H0 t].
- **Exact radiation+matter solution (conformal time):** a(η) = a_eq[2(η/η_*) + (η/η_*)²], with η_* = η_eq/(√2 − 1).

**Derived transition redshifts** (Planck+BAO values):
- Matter–Λ equality: z = (Ω_Λ/Ω_m)^{1/3} − 1 ≈ 0.30.
- Onset of acceleration: z = (2Ω_Λ/Ω_m)^{1/3} − 1 ≈ 0.64.
- Matter–radiation equality: z_eq ≈ 3387, i.e. t_eq ≈ 5 × 10⁴ yr (from integrating H(a)).

**Implementation advice.** Integrate in ln a with an adaptive RK45 or Dormand–Prince solver, and tabulate t(a), η(a) and χ(a). Use CAMB/CLASS outputs as regression tests: an age to better than 10⁻⁴ relative accuracy against Planck's 13.787 Gyr is achievable.

---

## 4. Cosmic Inflation

**Formalism** (Baumann, TASI Lectures, arXiv:0907.5424; Planck 2018 X, arXiv:1807.06211). Use the reduced Planck mass M̄_P.

| Quantity | Expression |
|---|---|
| Potential slow-roll ε_V | (M̄_P²/2)(V′/V)² |
| η_V | M̄_P² V″/V |
| Hubble slow-roll ε_H | −Ḣ/H²; inflation requires ε_H < 1 |
| e-folds | N = ln(a_end/a_*) ≈ (1/M̄_P²) ∫_{φ_end}^{φ_*} V/V′ dφ |
| Scalar tilt | n_s − 1 ≈ 2η_V − 6ε_V |
| Tensor-to-scalar ratio | r ≈ 16ε_V |
| Tensor tilt (consistency relation) | n_t ≈ −r/8 = −2ε |
| Scalar amplitude | A_s = V/(24π² M̄_P⁴ ε_V) ≈ 2.1 × 10⁻⁹ |
| Primordial spectrum | P_ℛ(k) = A_s (k/k_*)^{n_s−1}, k_* = 0.05 Mpc⁻¹ |
| Energy scale | V^{1/4} ≈ 1.04 × 10¹⁶ GeV (r/0.01)^{1/4} |

**e-folds required:** N_* ≈ 50–60 for the CMB pivot scale. The precise value depends on reheating, so it is MODEL-DEPENDENT. Total inflation must be ≳ 60 e-folds to solve the horizon problem.

**Observational constraints:**

| Quantity | Value | Source |
|---|---|---|
| n_s (Planck 2018) | 0.9649 ± 0.0042 | arXiv:1807.06209 |
| n_s (ACT DR6 + Planck + lensing + DESI DR1 BAO, "P-ACT-LB") | 0.9743 ± 0.0034\[26\] | Louis et al.; Calabrese et al., JCAP 11 (2025) 062/063 (ACT DR6) |
| n_s (P-ACT + DESI DR2) | 0.9752 ± 0.0030\[15\] | ACT DR6 |
| r (BICEP/Keck BK18, ΛCDM fixed) | < 0.036 (95%)\[2\] | BICEP/Keck, PRL 127, 151301 (2021) |
| r (Planck PR4 + BK18 + BAO + lensing) | < 0.032 (95%)\[2\] | Tristram et al., PRD 105, 083524 (2022), arXiv:2112.07961 |
| r (profile likelihood, same data) | < 0.037\[27\] | Campeti & Komatsu 2022, arXiv:2205.05617 |
| r (SPT-3G 2-yr) | < 0.25\[28\] | arXiv:2505.02827 |

- **Energy scale of inflation** (DERIVED): r < 0.036 implies V^{1/4} < ~1.4 × 10¹⁶ GeV and H_inf ≲ 5 × 10¹³ GeV. There is no lower bound beyond ~MeV, so the scale is UNKNOWN within ~10¹⁶ GeV to ~10 MeV.
- **Timing:** if inflation happened near the GUT scale, it ended at t ~ 10⁻³⁶ to 10⁻³² s. Its start time, total duration and pre-inflationary state are UNKNOWN/SPECULATIVE. The commonly quoted "10⁻³⁶ → 10⁻³² s" is illustrative, not measured.
- **Reheating temperature:**
  - Lower bound T_RH ≳ 4–5 MeV (MEASURED-constrained, from BBN and N_eff).
  - Upper bound T_RH ≲ V^{1/4}.
  - In supersymmetric models the gravitino problem often requires T_RH ≲ 10⁹–10¹⁰ GeV (MODEL-DEPENDENT).

**Potentials:**

| Model | Predictions (N ≈ 55) | Status |
|---|---|---|
| Quadratic V ∝ φ² | n_s ≈ 1 − 2/N ≈ 0.964; r = 8/N ≈ 0.145 | RULED OUT by r < 0.036 |
| Starobinsky R² / Higgs inflation | n_s ≈ 1 − 2/N ≈ 0.964; r ≈ 12/N² ≈ 0.004 | Favoured by Planck; excluded "at 2σ level" by ACT DR6 P-ACT-LB n_s = 0.9743 ± 0.0034 (Drewes et al., arXiv:2505.01129) |
| α-attractors | Same n_s as Starobinsky, r ∝ α | Same ACT pressure\[29\] |
| Hilltop (quartic) | n_s ≈ 1 − 3/N; r very small | Viable for some parameter ranges |
| Natural inflation | Disfavoured at >95% by Planck+BK | Disfavoured |

**Problems inflation solves:**
- **Horizon problem:** the CMB is isotropic to 10⁻⁵ across ~10⁴ causally disconnected patches at z_*.
- **Flatness problem:** |Ω_k| < ~0.002 today requires fine-tuning of ~10⁻⁶⁰ at the Planck time without inflation.
- **Monopole/relic problem:** GUT relics are diluted.

Mechanism: the comoving Hubble radius (aH)⁻¹ *shrinks* during inflation (ä > 0) and grows afterwards. Quantum fluctuations of the inflaton (δφ ~ H/2π per Hubble time) exit the horizon, freeze, and re-enter later as adiabatic, nearly Gaussian curvature perturbations with P_ℛ ∝ k^{n_s−1}.

Inflation itself is MODEL-DEPENDENT: it is strongly supported by n_s < 1 (detected at >8σ), adiabaticity and Gaussianity (f_NL^local = −0.9 ± 5.1, Planck 2018 IX). Primordial B-modes have not been detected.

---

## 5. Thermal History and Cosmic Timeline

Radiation-era time–temperature relation (DERIVED; Kolb & Turner): t ≈ 2.42 s · g_*^{−1/2} (T / 1 MeV)⁻². Here g_* is the effective number of relativistic degrees of freedom (106.75 above the EW scale in the SM; 10.75 between ~100 MeV and 1 MeV; 3.36 today).

| Epoch | T (energy) | Time | Status / source |
|---|---|---|---|
| Planck epoch | ~10¹⁹ GeV (10³² K) | ≲ 5.4 × 10⁻⁴⁴ s | UNKNOWN (no quantum gravity theory) |
| GUT scale (if unification) | ~10¹⁶ GeV | ~10⁻³⁸–10⁻³⁶ s | SPECULATIVE (no proton decay seen) |
| Inflation | V^{1/4} < 1.4 × 10¹⁶ GeV | Ends ~10⁻³⁶–10⁻³² s (if GUT-scale) | MODEL-DEPENDENT; ≥50–60 e-folds |
| Reheating | T_RH: 4 MeV ≲ T_RH ≲ 10¹⁶ GeV | — | MODEL-DEPENDENT |
| Baryogenesis | Unknown | Unknown | UNKNOWN (SM CP violation insufficient) |
| Electroweak crossover | T_c ≈ 159.5 ± 1.5 GeV | ~10⁻¹¹ s | THEORY (lattice; D'Onofrio & Rummukainen, PRD 93, 025003, 2016). A crossover, not a 1st-order transition, for m_H = 125 GeV |
| QCD crossover (hadronization) | T_c = 156.5 ± 1.5 MeV\[30\] | ~2 × 10⁻⁵ s | THEORY (lattice; HotQCD, PLB 795, 15 (2019), arXiv:1812.08235). Wuppertal–Budapest give 158.0 ± 0.6 MeV; ALICE freeze-out 156 ± 2 MeV\[31\] |
| Neutrino decoupling | ~1–2 MeV (~10¹⁰ K) | ~0.1–1 s | DERIVED |
| n/p freeze-out | T_f ≈ 0.7–0.8 MeV | ~1 s | DERIVED |
| e± annihilation | ~0.5 → 0.02 MeV | ~1–100 s; T_ν/T_γ → (4/11)^{1/3} | DERIVED |
| BBN (D bottleneck breaks) | ~0.07–0.08 MeV (~8 × 10⁸ K) | ~3–4 min; ends ~20 min | MEASURED-consistent |
| Matter–radiation equality | ~0.8 eV (T ≈ 9,200 K) | z = 3387 ± 21; ~5 × 10⁴ yr | DERIVED (Planck) |
| Recombination / last scattering | T = T0(1+z_*) ≈ 2970 K (~0.26 eV) | z_* = 1089.80 ± 0.21; ~3.8 × 10⁵ yr | MEASURED (Planck) |
| Baryon drag | — | z_drag = 1060.01 ± 0.29 | MEASURED (Planck) |
| Dark ages | 2970 K → ~60 K | ~0.38–100 Myr | DERIVED |
| Cosmic dawn / Pop III stars | — | z ~ 20–30 (~100–200 Myr) | MODEL-DEPENDENT (no Pop III star directly observed) |
| Earliest confirmed galaxies | — | z ≈ 14.3–14.4 (~290 Myr), JWST | MEASURED (spectroscopic) |
| Reionization | — | Midpoint z_re ≈ 7.7 ± 0.7; ends z ≈ 5.3–6 | MEASURED (Planck τ; quasar Lyα forest) |
| First heavy elements | — | With the first supernovae, z ~ 20 | MODEL-DEPENDENT |
| Solar System formation | — | CAIs at 4567.30 ± 0.16 Myr ago (Connelly et al., Science 338, 651, 2012) | MEASURED (Pb–Pb dating) |
| Today | T0 = 2.72548 K | 13.787 ± 0.020 Gyr | MEASURED |

---

## 6. Big Bang Nucleosynthesis

Primary sources: PDG 2024/2025 BBN review (Fields, Molaro, Sarkar), pdg.lbl.gov/2025/reviews/rpp2025-rev-bbang-nucleosynthesis.pdf; Fields, Olive, Yeh & Young, JCAP 03 (2020) 010; Pitrou et al. (PRIMAT), Phys. Rep. 754, 1 (2018).

| Species | SBBN prediction (η from CMB) | Observed primordial (PDG 2024) | Agreement |
|---|---|---|---|
| Y_p (⁴He mass fraction) | 0.24709 ± 0.00017 (PRIMAT); 0.2470 (Fields+ 2020) | 0.245 ± 0.003\[32\] | ✓ |
| D/H | (2.46 ± 0.04) × 10⁻⁵ (PRIMAT); (2.51 ± 0.08) × 10⁻⁵ (Fields+ 2020) | (2.547 ± 0.029) × 10⁻⁵\[33\] | ✓ (~1–2σ, reaction-rate dependent) |
| ³He/H | ≈ (1.0–1.1) × 10⁻⁵ | Only Galactic upper bounds, ~(1.1 ± 0.2) × 10⁻⁵ | ✓ (weak test) |
| ⁷Li/H | (4.7–5.6) × 10⁻¹⁰ | (1.6 ± 0.3) × 10⁻¹⁰\[32\] | ✗ factor 3.3, a 4.4σ discrepancy (PDG 2025): the lithium problem |

- **Baryon-to-photon ratio:** η10 ≈ 6.10 ± 0.06 (CMB, Fields et al. 2020). D/H alone gives a consistent value.
- **Lithium problem:** not solved by nuclear-rate changes. The PDG 2025 BBN review puts observed Li/H below the prediction "by a factor of 3.3, corresponding to a 4.4σ discrepancy." It concludes that this "strengthens the case for stellar depletion as the leading resolution to the lithium problem." New physics remains possible but is constrained by precise D/H.

**n/p freeze-out** (DERIVED):
- Q = m_n − m_p = 1.293 332 MeV (CODATA).
- In equilibrium, n/p = exp(−Q/T).
- Weak rates (n + ν_e ↔ p + e⁻, n + e⁺ ↔ p + ν̄_e) scale as Γ ∝ G_F² T⁵, while H ∝ T²/M_P. They freeze out when Γ ≈ H at T_f ≈ 0.7–0.8 MeV, giving n/p ≈ 1/6.
- Free neutron decay until nucleosynthesis starts (t ≈ 200 s) lowers this to n/p ≈ 1/7.
- Nearly all neutrons end in ⁴He: Y_p ≈ 2(n/p)/(1 + n/p) ≈ 0.25.
- Y_p is sensitive to N_eff (via H) and to τ_n (via the weak rates).

**Deuterium bottleneck:**
- D binding energy B_D = 2.224 MeV.
- Because η ~ 6 × 10⁻¹⁰, the photon high-energy tail photodisintegrates D until T ≈ B_D / ln(1/η) ≈ 0.07–0.08 MeV.
- **Key network:** p(n,γ)D → D(p,γ)³He, D(d,n)³He, D(d,p)³H → ³H(d,n)⁴He, ³He(d,p)⁴He. Mass-7: ³He(α,γ)⁷Be (later decays to ⁷Li), ³H(α,γ)⁷Li, ⁷Be(n,p)⁷Li, ⁷Li(p,α)⁴He.
- There are no stable A = 5 or 8 nuclei, so BBN essentially stops at ⁷Li.
- **Rate uncertainties that matter most:** D(p,γ)³He (LUNA 2020, Nature 587, 210), D(d,n) and D(d,p).

**Neutron lifetime puzzle** (MEASURED, DISPUTED):

| Method | τ_n [s] | Source |
|---|---|---|
| Bottle (UCNτ magneto-gravitational trap) | 877.75 ± 0.28 (stat) +0.22/−0.16 (sys)\[34\] | Gonzalez et al., PRL 127, 162501 (2021) |
| Bottle (UCNτ, 5-year final combination) | 877.82 ± 0.22 (stat) +0.20/−0.17 (sys)\[35\] | UCNτ collaboration, 2025 |
| Beam (NIST BL1, proton counting) | 887.7 ± 1.2 (stat) ± 1.9 (sys)\[34\] | Yue et al., PRL 111, 222501 (2013) |
| Beam (J-PARC, electron counting, 2024) | 877.2 ± 1.7 (stat) +4.0/−3.6 (sys)\[36\] | J-PARC 2024\[37\] |
| PDG recommended (UCN storage only) | 878.4 ± 0.5\[38\] | PDG |

The beam and bottle averages differ by 9.8 ± 2.1 s (>4σ).\[38\] The 2024 J-PARC beam result agrees with the bottle value, which hints at a beam-method systematic, but this is unresolved.\[36\]\[37\] **Engine default:** 878.4 s. The ~10 s difference shifts Y_p by ~0.002.

---

## 7. The Standard Model (PDG 2024/2025)

Source: S. Navas et al. (Particle Data Group), Phys. Rev. D 110, 030001 (2024) and the 2025 update (pdg.lbl.gov).\[39\]

**Quarks** (spin 1/2, colour triplet). Light-quark masses are MS-bar at 2 GeV;\[5\] they are MODEL/SCHEME-DEPENDENT because quarks are confined.

| Quark | Charge | Mass | Gen. |
|---|---|---|---|
| u | +2/3 | 2.16 ± 0.07 MeV\[5\] | 1 |
| d | −1/3 | 4.70 ± 0.07 MeV\[5\] | 1 |
| s | −1/3 | 93.5 ± 0.8 MeV\[5\] | 2 |
| c | +2/3 | m_c(m_c) = 1.2730 ± 0.0046 GeV\[5\] | 2 |
| b | −1/3 | m_b(m_b) = 4.183 ± 0.007 GeV\[5\] | 3 |
| t | +2/3 | 172.57 ± 0.29 GeV (direct); Γ_t = 1.42 +0.19/−0.15 GeV\[5\]\[40\] | 3 |

The top "mass" carries an intrinsic ambiguity of ~Λ_QCD (~0.3–0.5 GeV) between the pole and Monte-Carlo mass definitions.\[40\] The PDG 2025 Higgs–top analyses use m_t = 172.52 ± 0.33 GeV (ATLAS+CMS combination).\[3\]

**Leptons** (spin 1/2, colourless):

| Lepton | Charge | Mass |
|---|---|---|
| e | −1 | 0.510 998 950 69(16) MeV (CODATA 2022)\[41\] |
| μ | −1 | 105.658 3755 ± 0.000 0023 MeV\[42\] |
| τ | −1 | 1776.93 ± 0.09 MeV\[42\] |
| ν_e, ν_μ, ν_τ | 0 | Nonzero (oscillations); see below |

**Bosons:**

| Boson | Spin | Mass | Width / note |
|---|---|---|---|
| γ | 1 | < 1 × 10⁻¹⁸ eV | Mediates electromagnetism |
| g (8 gluons) | 1 | 0 (theory) | Mediate strong force; colour octet |
| W± | 1 | 80.3692 ± 0.0133 GeV | Γ_W = 2.085 ± 0.042 GeV\[4\]\[43\] |
| Z | 1 | 91.1880 ± 0.0020 GeV | Γ_Z = 2.4955 ± 0.0023 GeV\[39\]\[43\] |
| H | 0 | 125.20 ± 0.11 GeV | Γ_H ≈ 4.1 MeV (SM); measured 3.7 +1.9/−1.4 MeV\[39\]\[44\]\[45\] |
| Graviton (hypothetical) | 2 | < 1.76 × 10⁻²³ eV\[39\] | Not part of the SM\[4\] |

**The four forces:**

| Force | Mediator | Range | Strength at ~1 GeV (dimensionless) |
|---|---|---|---|
| Strong | Gluons | ~1 fm (confinement) | α_s ~ 0.5 at 1 GeV; 0.1180 ± 0.0009 at M_Z\[3\]\[46\] |
| Electromagnetic | Photon | ∞ | α = 1/137.036 (q→0); α(M_Z)⁻¹ ≈ 127.95 |
| Weak | W, Z | ~10⁻³ fm (ħ/M_W c ≈ 2.5 × 10⁻¹⁸ m) | G_F m_p² ≈ 1.0 × 10⁻⁵ |
| Gravity | (graviton?) | ∞ | G m_p²/(ħc) ≈ 5.9 × 10⁻³⁹ |

- **Running couplings:** α_s decreases with energy (asymptotic freedom) and α increases. sin²θ_W(M_Z) in MS-bar ≈ 0.2313.
- **Higgs mechanism:** the Higgs doublet acquires a vacuum expectation value v = (√2 G_F)^{−1/2} = 246.22 GeV.
  - M_W = g v/2 and M_Z = M_W / cos θ_W.
  - Fermions get mass through Yukawa couplings, m_f = y_f v/√2. The top Yukawa is ≈ 0.99 and the electron's ≈ 2.9 × 10⁻⁶.
  - The Yukawa values are free parameters. The SM has 19 free parameters, plus ~7–9 more for neutrino masses and mixing.
- **Mass of ordinary matter:** most of the proton mass (≈ 938 MeV, versus ≈ 9 MeV from valence-quark masses) comes from QCD binding energy, not from the Higgs.

**Neutrinos** (MEASURED). NuFIT 6.0 (Esteban et al., JHEP 12 (2024) 216, arXiv:2410.05380), normal ordering, "IC24 with SK-atm" variant:

| Parameter | Best fit ±1σ | 3σ range |
|---|---|---|
| sin²θ12 | 0.308 +0.012/−0.011 | 0.275–0.345\[47\] |
| sin²θ13 | 0.02215 +0.00056/−0.00058 | 0.02030–0.02388\[47\] |
| sin²θ23 | 0.470 +0.017/−0.013 | 0.435–0.585\[47\] |
| δ_CP | 212 +26/−41° | 124–364°\[47\] |
| Δm²21 | (7.49 ± 0.19) × 10⁻⁵ eV² | 6.92–8.05\[47\] |
| Δm²31 | +2.513 +0.021/−0.019 × 10⁻³ eV² | 2.451–2.578\[47\] |

These results are not fully stable across data choices:
- The θ23 octant and δ_CP depend on whether Super-K atmospheric data are included. Without them, sin²θ23 = 0.561 and δ_CP = 177°.\[47\]
- Normal ordering is favoured by Δχ² = 6.1 in one variant but only 0.6 in another.\[47\] Treat the mass ordering as UNKNOWN.

**Absolute neutrino mass:**
- KATRIN direct limit: m_ν < 0.45 eV (90% CL), Science 388, 180 (2025).\[48\]\[49\]
- Cosmological limit: Σm_ν < 0.064 eV (DESI DR2+CMB, ΛCDM).\[17\] This sits close to the oscillation minimum of ≈ 0.059 eV (normal ordering) and is mildly in tension with the inverted-ordering minimum of ≈ 0.10 eV.

**What the SM does not explain:**
- Dark matter (~85% of matter).
- Dark energy.
- Baryon asymmetry: η ~ 6 × 10⁻¹⁰, while SM CP violation is too small by ~10¹⁰ and the EW crossover is not first-order.
- Neutrino masses (absent in the minimal SM).
- Quantum gravity.
- The strong-CP problem (θ̄ < 10⁻¹⁰).
- The hierarchy and fermion-mass patterns.
- The origin of three generations.

---

## 8. Nuclear Physics and Stellar Nucleosynthesis

**Binding-energy peak** (MEASURED; AME2020; Fewell, Am. J. Phys. 63, 653, 1995):
- **⁶²Ni is the most tightly bound nucleus:** B/A = 8.794 55 MeV. Next are ⁵⁸Fe (8.7922 MeV) and ⁵⁶Fe (8.7903 MeV).\[50\]\[51\]
- The "iron-56 is most stable" claim is a misconception. ⁵⁶Fe has the lowest *mass per nucleon*, because its proton fraction (26/56) is higher than ⁶²Ni's and protons are lighter than neutrons.\[52\]\[53\]
- Stellar burning ends at ⁵⁶Ni (→ ⁵⁶Co → ⁵⁶Fe) because alpha-capture chains in silicon burning follow N = Z, not because of the binding peak.

**Semi-empirical (Bethe–Weizsäcker) mass formula** (MODEL; coefficients are fit-dependent):

B(A,Z) = a_V A − a_S A^{2/3} − a_C Z(Z−1)/A^{1/3} − a_A (A−2Z)²/A ± δ(A,Z)

Typical fitted values: a_V ≈ 15.8, a_S ≈ 17.8–18.3, a_C ≈ 0.71, a_A ≈ 23.2–23.7 MeV, and δ ≈ 11–12 MeV/√A (+ for even-even, − for odd-odd, 0 for odd A). RMS error is ~2–3 MeV, with larger deviations at magic numbers (2, 8, 20, 28, 50, 82, 126). **For simulation, use AME2020 tabulated masses** (Wang et al., Chinese Phys. C 45, 030003, 2021) rather than the formula.

**Hydrogen burning:**
- **pp chain:** dominates below ~17 MK; ε_pp ∝ T⁴ near 15 MK. Solar core: T_c ≈ 15.7 MK.
- **CNO cycle:** ε ∝ T^{16–20}.
  - It overtakes the pp chain at T ≈ 17–18 MK, i.e. in stars of ~1.2–1.3 M_⊙ (MODEL-DEPENDENT on metallicity).
  - Borexino detected solar CNO neutrinos in 2020 (Nature 587, 577), confirming that CNO contributes ~1% of solar energy.

**Helium burning (triple-alpha):**
- ⁴He + ⁴He ⇌ ⁸Be (Q = −91.8 keV; ⁸Be lifetime ~10⁻¹⁶ s).
- ⁸Be + ⁴He → ¹²C*, the **Hoyle state**: E_x = 7.654 MeV, J^π = 0⁺, Γ = 8.5 eV. It lies 287.7 keV above the ⁸Be+α threshold and 379 keV above the 3α threshold.\[54\]\[55\]\[56\]
- The triple-alpha Q-value is 7.275 MeV.\[57\]\[58\] It operates at T ≈ 10⁸ K with ε ∝ T^{~40}.
- ¹²C(α,γ)¹⁶O sets the C/O ratio. It is a famous ~10–20% rate uncertainty.

**Advanced burning** (representative 25 M_⊙ star; Woosley, Heger & Weaver, Rev. Mod. Phys. 74, 1015, 2002; MODEL-DEPENDENT):

| Stage | Core T | Duration |
|---|---|---|
| H | ~0.04 GK | ~7 Myr |
| He | ~0.2 GK | ~0.8 Myr |
| C | ~0.8 GK | ~500 yr |
| Ne | ~1.6 GK | ~1 yr |
| O | ~2 GK | ~0.5 yr |
| Si (→ Fe-group, NSE) | ~3.5 GK | ~1 day |

**Neutron-capture processes:**
- **s-process:** neutron densities ~10⁷–10¹¹ cm⁻³, mostly in AGB stars of 1–3 M_⊙. Neutron sources are ¹³C(α,n) and ²²Ne(α,n). It follows the valley of stability up to Pb/Bi.
- **r-process:** neutron densities > 10²⁰ cm⁻³. GW170817 (2017) showed a kilonova with lanthanide-rich ejecta of ~0.05 M_⊙, and strontium was identified spectroscopically (Watson et al., Nature 574, 497, 2019). That makes neutron-star mergers a confirmed r-process site. Whether they are the *dominant* site (versus collapsars or magnetorotational supernovae) is DISPUTED, given delay-time problems at low metallicity.

**Origin of the elements** (standard breakdown; Johnson, "Populating the periodic table," Science 363, 474, 2019):

| Source | Elements |
|---|---|
| Big Bang | H, He, most ⁷Li (D, ³He) |
| Cosmic-ray spallation | Li-6, Be, B |
| Low-mass stars (AGB) | Much C, N; s-process (Sr–Ba–Pb peaks) |
| Massive stars / core-collapse SNe | O, Ne, Mg, Si, S, Ar, Ca, Ti; some Fe |
| Type Ia (white dwarf) SNe | Most Fe, Mn, Ni (Fe-peak) |
| Neutron-star mergers (and possibly collapsars) | r-process: Eu, Au, Pt, U, Th |
| Human-made | Tc (mostly), Pm, transuranics beyond Pu |

**Stellar scaling relations:**
- **Main-sequence lifetime:** t_MS ≈ 10 Gyr (M/M_⊙)^{−2.5}, since L ∝ M^{3–4} (approximate, DERIVED; valid ~0.5–10 M_⊙).
- **Chandrasekhar limit:** M_Ch = 5.83 μ_e⁻² M_⊙ ≈ 1.44 M_⊙ for μ_e = 2 (DERIVED; Chandrasekhar 1931). Real WDs collapse at ~1.38 M_⊙ (GR and electron capture).
- **Tolman–Oppenheimer–Volkoff limit:** M_TOV ≈ 2.2–2.3 M_⊙. It is equation-of-state-dependent and MODEL-DEPENDENT. Observational lower bounds:
  - PSR J0740+6620: 2.08 ± 0.07 M_⊙.
  - PSR J0952−0607: 2.35 ± 0.17 M_⊙.
  - GW170817 remnant arguments give M_TOV ≲ 2.3 M_⊙.

---

## 9. Atomic and Chemical Structure from First Principles

**Foundations** (ESTABLISHED THEORY):
- The Schrödinger equation (non-relativistic) and Dirac equation (relativistic) with Coulomb potential give hydrogenic levels E_n = −hcR∞ Z²/n² (13.606 eV × Z²/n²).
- **Quantum numbers:** n ≥ 1; l = 0…n−1; m_l = −l…l; m_s = ±½. Shell capacity is 2n².
- The **Pauli exclusion principle** (fermion antisymmetry) plus electron–electron screening gives the shell structure.
- For heavy atoms (Z ≳ 50), relativistic effects matter, e.g. gold's colour and mercury being liquid. Use Dirac–Fock or DFT methods.

**Aufbau / Madelung (n+l) rule:** subshells fill in order of increasing n+l, and for equal n+l, increasing n. It is EMPIRICAL and approximate. **About 20 ground-state exceptions** (NIST ASD) include:
- Cr [Ar]3d⁵4s¹ and Cu [Ar]3d¹⁰4s¹.
- Nb, Mo, Ru, Rh, Ag, and Pd [Kr]4d¹⁰ (no 5s).
- Pt, Au.
- La, Ce, Gd, Ac, Th, Pa, U, Np, Cm.

**Slater's rules** (EMPIRICAL screening): Z_eff = Z − S. For an ns/np electron:
- 0.35 for each other electron in the same group (0.30 for 1s).
- 0.85 for each electron in shell n−1.
- 1.00 for each electron in deeper shells.
- d/f electrons are fully screened by all inner electrons (1.00).

**Periodic trends** (MEASURED; NIST Atomic Spectra Database; CRC Handbook):
- **First ionization energy:** He 24.587 eV (maximum), H 13.598 eV, Cs 3.894 eV (lowest stable element).
- **Electron affinity:** Cl 3.613 eV (largest), F 3.401 eV. Noble gases have negative EA.
- **Pauling electronegativity:** F 3.98, O 3.44, N 3.04, Cl 3.16, C 2.55, S 2.58, H 2.20, P 2.19, Si 1.90, Na 0.93, Cs 0.79.
- **Atomic radius:** decreases across a period (Z_eff rises) and increases down a group.

**Bonding** (typical ranges):

| Type | Energy | Example |
|---|---|---|
| Ionic (lattice) | ~600–4000 kJ/mol | NaCl lattice 787 kJ/mol |
| Covalent | ~150–1000 kJ/mol | N≡N 945 kJ/mol |
| Metallic (cohesive) | ~100–800 kJ/mol | Fe ~413 kJ/mol |
| Hydrogen bond | ~4–40 kJ/mol | Water ~20–23 kJ/mol |
| van der Waals | ~0.4–4 kJ/mol | Ar–Ar ~1 kJ/mol |

**Average bond enthalpies and lengths** (MEASURED averages, context-dependent by ~±5–10%; CRC Handbook / standard tables):

| Bond | Energy (kJ/mol) | Length (pm) |
|---|---|---|
| C–C | 346–348 | 154 |
| C=C | 614 | 134 |
| C≡C | 839 | 120 |
| C–H | 411–413 | 109 |
| C–O | 358 | 143 |
| C=O | 745–799 (805 in CO₂) | 120–123 |
| C–N | 305 | 147 |
| Si–Si | 222–226 | 233 |
| Si–O | 452–460 | 163 |
| Si–H | 318 | 148 |
| O–H | 463 | 96 |
| H–H | 436 | 74 |

**VSEPR:** electron-pair repulsion gives the geometries — linear (2 domains), trigonal planar (3), tetrahedral (4: 109.5°; CH₄), trigonal bipyramidal (5) and octahedral (6). Lone pairs compress angles (H₂O 104.5°, NH₃ 107°).

**Why carbon is special:**
- It is tetravalent through sp³/sp²/sp hybrids.
- C–C (≈347 kJ/mol) is comparable to C–O and C–H. Catenated chains are therefore not thermodynamically sunk by oxidation and can be kinetically stable.
- Carbon forms strong π bonds (C=C, C=O, C≡N).
- Silicon differs: Si–Si (≈224) is much weaker than Si–O (≈452), so Si chains oxidize to silicates. Si also forms poor π bonds, and SiO₂ is a solid, not a gas like CO₂.
- Carbon is the 4th most abundant element cosmically.

---

## 10. Conditions for Chemistry and Biochemistry

**Habitable zone** (MODEL; Kopparapu et al. 2013, ApJ 765, 131, arXiv:1301.6674, with erratum ApJ 770, 82; updated Kopparapu et al. 2014):

S_eff = S_eff⊙ + aT⋆ + bT⋆² + cT⋆³ + dT⋆⁴, with T⋆ = T_eff − 5780 K (valid 2600–7200 K), and d = (L/L_⊙ / S_eff)^{1/2} AU.

| Limit | S_eff⊙ (erratum) | Solar distance |
|---|---|---|
| Recent Venus | 1.7763 | 0.75 AU\[59\] |
| Runaway greenhouse | 1.0385 | 0.97–0.98 AU\[59\]\[60\] |
| Moist greenhouse | 1.0146 | 0.99 AU\[59\]\[61\] |
| Maximum greenhouse | 0.3507 | 1.67–1.70 AU\[59\]\[62\] |
| Early Mars | 0.3207 | 1.77 AU\[59\] |

Erratum coefficients:
- Runaway greenhouse: a = 1.2456e−4, b = 1.4612e−8, c = −7.6345e−12, d = −1.7511e−15.\[59\]
- Maximum greenhouse: a = 5.9578e−5, b = 1.6707e−9, c = −3.0058e−12, d = −5.1925e−16.\[59\]

Earth sits close to the moist-greenhouse edge.\[60\] 3D models with cloud feedback shift the inner edge (MODEL-DEPENDENT).

**Water's anomalous properties** (MEASURED; IAPWS / CRC):
- Density maximum: 999.97 kg/m³ at 3.98 °C. Ice Ih is ~9% less dense (916.7 kg/m³), so ice floats.
- Specific heat: 4.18 J g⁻¹ K⁻¹.
- Heat of vaporization: 40.65 kJ/mol at 100 °C (2257 kJ/kg). Heat of fusion: 6.01 kJ/mol.
- Dielectric constant: 78.4 at 25 °C, making water an excellent ionic solvent.
- Surface tension: 72.0 mN/m at 25 °C.
- Triple point: 273.16 K, 611.657 Pa. Critical point: 647.096 K, 22.064 MPa.
- Liquid over a ~100 K range at 1 bar thanks to hydrogen bonding.

**CHNOPS solar abundances** (MEASURED; Asplund, Amarsi & Grevesse 2021, A&A 653, A141). Values are log ε (H = 12): C 8.46, N 7.83, O 8.69, P 5.41, S 7.12. Mass fractions: X = 0.7438, Y = 0.2423, Z = 0.0139. O, C and N are the 3rd, 4th and ~6th most abundant elements.

**Prebiotic chemistry evidence:**
- **Miller–Urey (1953):** produced amino acids by spark discharge in reducing gas. A reanalysis of archived vials found 22 amino acids in the volcanic-spark set (Johnson et al., Science 322, 404, 2008). Caveat: the early atmosphere was probably only weakly reducing (CO₂/N₂), which lowers yields.
- **Murchison meteorite (CM2):** >90 amino acids, most non-proteinogenic, some with small L-excesses. Also nucleobases and sugars (ribose in carbonaceous chondrites, Furukawa et al., PNAS 2019).
- **Bennu samples (OSIRIS-REx; Glavin et al., Nature Astronomy, Jan 2025; doi:10.1038/s41550-024-02472-9):**\[63\]
  - 33 amino acids, including 14 of the 20 proteinogenic ones (the rest non-protein).\[64\]
  - All 5 nucleobases.\[65\]
  - Abundant ammonia and formaldehyde.\[65\]
  - Racemic (~equal L/D) mixtures.\[64\]\[66\]
  - The companion Nature paper reports evaporite brines (including trona and phosphates).\[67\]
  - This is contamination-controlled confirmation that life's building blocks form abiotically in space.
- **Formose reaction** (Butlerov 1861): formaldehyde → sugars, including ribose. It is non-selective unless borate or minerals stabilize ribose.

**Origin-of-life hypotheses:**
- **RNA world:** ribozymes catalyse; RNA polymerase ribozymes exist. Strongest support: the ribosome's catalytic core is RNA.
- **Metabolism-first / alkaline hydrothermal vents** (Russell, Martin, Lane): natural proton gradients and Fe–Ni–S catalysis; Lost City is a modern analogue.
- **Cyanosulfidic surface chemistry** (Sutherland): UV-driven synthesis of nucleotide, amino-acid and lipid precursors from HCN; favours surface ponds over vents.

Phylogenetic estimates place LUCA at ~4.2 Ga (Moody et al., Nature Ecology & Evolution, 2024), with a complex metabolism. That is MODEL-DEPENDENT on molecular-clock calibration.

**Established vs speculative:**
- *Established:* monomers form abiotically (lab and meteorites); ribozymes exist; life was present by ≥3.5 Ga (≥3.7 Ga contested).
- *Speculative / unknown:* the pathway from chemistry to the first replicator; the origin of homochirality; the setting (vent vs pond). **No laboratory has produced life from non-living chemistry.**

**Interstellar molecules:** the Cologne Database for Molecular Spectroscopy (CDMS) lists **349 molecules** detected in the ISM or circumstellar shells as of October 2026. It recommends saying "about 350," plus 74 in external galaxies.\[68\] About half are complex organic molecules (≥6\[69\]\[70\] atoms).
- Earlier counts: 334 as of February 2025; McGuire's 2021 census listed 241 (ApJS 259, 30, 2022).
- The largest molecules are fullerenes (C₆₀, C₇₀) and PAHs such as cyanonaphthalenes and cyanopyrenes detected by GOTHAM.
- Most abundant: H₂, then CO (CO/H₂ ~10⁻⁴), H₂O and other ices.

**Minimal cell:**
- **JCVI-syn3.0** (Hutchison et al., Science 351, aad6253, 2016): 531 kb genome with 473 genes (438 proteins, 35 RNAs), the smallest genome of any self-replicating organism grown in lab media.
  - **149 genes (~32%) have unknown function.**
  - Doubling time is ~180 min.
- **JCVI-syn3A** adds 19 genes, which restore normal division (Pelletier et al., Cell 184, 2430, 2021).
- What this establishes: a top-down lower bound of roughly ~450–500 genes for a free-living cell in rich media. It says little about the *first* life, which was far simpler and probably not protein-based.

---

## 11. Open Problems and Limits of Knowledge

| Problem | Status (December 2026) |
|---|---|
| Before/at the Planck time | UNKNOWN. GR predicts a singularity, which signals the theory's breakdown, not physical reality. Candidate pictures: string cosmology, loop quantum cosmology bounce, Hartle–Hawking no-boundary, eternal inflation. None are tested. |
| Dark matter | Gravitationally MEASURED (Ω_c h² = 0.1193); identity UNKNOWN. LZ (4.2 tonne-yr, PRL 135, 011802, 2025): σ_SI < 2.2 × 10⁻⁴⁸ cm² at 40 GeV. Xenon detectors now approach the solar-neutrino "fog" (⁸B CEνNS seen by XENONnT/PandaX-4T, 2024). Axion haloscopes, sub-GeV searches and primordial black holes remain open. MOND-type alternatives fail on the CMB and clusters. |
| Dark energy | Λ fits; DESI suggests evolving w at ~3σ (Section 2b). Theory predicts ρ_vac ~10⁶⁰–10¹²⁰ times larger than observed (the cosmological-constant problem). DESI DR3+ and Euclid/Rubin should decide by ~2027–2029. |
| Hubble tension | Unresolved: systematics vs new physics (early dark energy, extra N_eff, etc.). No proposed model is preferred. |
| Quantum gravity | String theory, loop quantum gravity, asymptotic safety, causal sets: no experimental confirmation. |
| Measurement problem | Interpretations (Copenhagen, many-worlds, Bohmian, objective collapse) are empirically equivalent so far. Collapse models (GRW/CSL) are being constrained. |
| Baryon asymmetry | Mechanism UNKNOWN (leptogenesis, EW baryogenesis with new physics, Affleck–Dine). |
| Constants' values / fine-tuning | Unexplained. Examples: the Hoyle state's position, the cosmological constant, m_n − m_p. Anthropic/multiverse vs future theory vs "no explanation needed" is a philosophical debate; nothing is testable yet. |
| Extrapolation to t → 0 | Tested physics reaches ~TeV (LHC; t ~ 10⁻¹² s). The gap above that is a factor of ~10¹⁶ in energy. CMB fluctuations probe inflation indirectly only. |

**For the engine:** begin deterministic physics at T ~ 10 MeV–1 TeV. Seed earlier epochs with the *measured* primordial spectrum (A_s, n_s) rather than simulating inflation microphysics.

---

## 12. Computational Implementation References

**Boltzmann/perturbation solvers** (gold standard for CMB, P(k) and background):
- CAMB (Lewis, Challinor & Lasenby, ApJ 538, 473, 2000).
- CLASS (Lesgourgues, arXiv:1104.2932; Blas et al., JCAP 07, 034, 2011). Uses RECFAST, HyRec or CosmoRec for recombination.

**Parameter inference:** CosmoMC (Lewis & Bridle, PRD 66, 103511, 2002) and Cobaya (Torrado & Lewis, JCAP 05, 057, 2021).

**BBN codes:**
- AlterBBN (Arbey, CPC 183, 1822, 2012; v2 2020).
- PArthENoPE (Pisanti et al. 2008; v3.0 2022).
- PRIMAT (Pitrou et al. 2018), which includes a ~400-reaction network.
- PRyMordial (2023).

**Structure formation:**

| Code | Gravity | Hydro | Reference |
|---|---|---|---|
| GADGET-2 / GADGET-4 | TreePM (Barnes–Hut + PM FFT); FMM in v4 | SPH | Springel, MNRAS 364, 1105 (2005); MNRAS 506, 2871 (2021) |
| AREPO | TreePM | Moving Voronoi mesh (Godunov) | Springel, MNRAS 401, 791 (2010); IllustrisTNG |
| RAMSES | PM on AMR | AMR Godunov | Teyssier, A&A 385, 337 (2002) |
| Enzo | PM/AMR | AMR (PPM) | Bryan et al., ApJS 211, 19 (2014) |
| SWIFT | FMM | SPH variants | Schaller et al. 2024 |

**Core algorithms:**
- **Time integration:** kick-drift-kick leapfrog, which is symplectic and second-order, with hierarchical time-steps. Use comoving coordinates with the scale factor from Section 3.
- **Gravity solvers:** direct sum O(N²) for small N; Barnes–Hut tree O(N log N) with opening angle θ ≈ 0.5–0.7; particle-mesh with FFT O(N log N); TreePM or FMM hybrids.
- **Softening:** gravitational softening ~1/30 of the mean inter-particle spacing.
- **Hydro methods compared:** SPH is Lagrangian and conserves well but handles mixing and instabilities poorly. AMR captures shocks well but is not Galilean-invariant. Moving mesh combines the strengths of both.
- **Initial conditions:** 2LPT/3LPT (MUSIC, monofonIC) from a CAMB/CLASS P(k) at z ~ 50–127.
- **Subgrid physics** (star formation, feedback, cooling via Grackle): EMPIRICAL and calibrated, not first-principles. Flag it as such in the engine.

**Existing simulators** (based on public product descriptions; not peer-reviewed):
- **Universe Sandbox:** real-time Newtonian N-body gravity with approximate collision, temperature and material models.
- **SpaceEngine:** a procedurally generated universe using real catalogs, with physically motivated but not evolution-simulated stars, planets and galaxies.
- **Celestia:** catalog-driven 3D visualization with analytic ephemerides (e.g., VSOP87) and no cosmological evolution.
- None of them simulate the Big Bang through chemistry. That gap is the niche your engine would fill.

**Standard textbooks:**
- Dodelson & Schmidt, *Modern Cosmology* (2nd ed., 2020).
- Peebles, *Principles of Physical Cosmology* (1993).
- Weinberg, *Cosmology* (2008).
- Kolb & Turner, *The Early Universe* (1990), for thermal history.
- Mukhanov, *Physical Foundations of Cosmology* (2005).
- Baumann, *TASI Lectures on Inflation* (arXiv:0907.5424) and *Cosmology* (CUP, 2022).
- Clayton, *Principles of Stellar Evolution and Nucleosynthesis* (1968/1983).
- Iliadis, *Nuclear Physics of Stars* (2nd ed., 2015).
- Kippenhahn, Weigert & Weiss, *Stellar Structure and Evolution*.
- Pauling, *The Nature of the Chemical Bond*.
- Szabo & Ostlund, *Modern Quantum Chemistry*, for ab initio chemistry.

---

## Recommendations
1. **Use a layered parameter file.**
   - Layer 0: exact SI constants.
   - Layer 1: CODATA 2022 measured constants with uncertainties.
   - Layer 2: PDG particle data.
   - Layer 3: cosmological parameter sets (Planck 2018+BAO default; DESI DR2 ΛCDM; SH0ES-H0 variant; w0wa variant).
2. **Do not simulate pre-BBN microphysics.** Start the thermal solver at T ≈ 10 MeV with N_eff = 3.044, run a BBN network (port PRIMAT or AlterBBN), then hand off to CLASS-style recombination (HyRec) and N-body/hydro.
3. **Validate against published numbers:** age 13.787 Gyr, z_* = 1089.8, r_drag = 147.2 Mpc, Y_p = 0.247, D/H = 2.5 × 10⁻⁵. Any deviation over ~0.1% signals a bug.
4. **Label every output** with its status tag (measured / derived / model / speculative), especially subgrid star-formation, Pop III and abiogenesis modules.

## Caveats
- A few values come from standard references rather than pages fetched for this report and should be verified directly at physics.nist.gov/constants before hard-coding:
  - CODATA masses beyond G and α.
  - Planck units.
  - WHW burning timescales.
  - Bond enthalpies.
  - SEMF coefficients.
- PDG 2026 drafts already shift some values (e.g., m_s = 92.9 ± 0.7 MeV, M_W = 80.3625 ± 0.0077 GeV; unverified).
- Planck 2018 remains the reference CMB analysis, but ACT DR6 and SPT-3G now give competitive, slightly different values (notably higher n_s). The Planck PR4 reanalysis shifts parameters by ≲0.5σ.
- Times quoted for pre-BBN epochs depend on g_*(T) and on the unknown inflation/reheating history. Treat them as order-of-magnitude.

## Sources

1. [DESI DR2 results. II. Measurements of baryon acoustic oscillations and cosmological constraints - ADS](https://ui.adsabs.harvard.edu/abs/2025PhRvD.112h3515A/abstract)
2. [Improved limits on the tensor-to-scalar ratio using BICEP and Planck M.](https://arxiv.org/pdf/2112.07961)
3. [The Higgs–top–𝑍 mass coincidence relation after NNLO matching](https://arxiv.org/html/2605.21721)
4. [GAUGE AND HIGGS BOSONS](https://pdgprod.lbl.gov/~gtest/2026/download/rpp-2025/tables/rpp2025-sum-gauge-higgs-bosons.pdf)
5. <https://pdg.lbl.gov/2024/tables/rpp2024-sum-quarks.pdf>
6. [1/27 Extracting alpha\_s at EIC/Future, May’25](https://indico.cfnssbu.physics.sunysb.edu/event/342/contributions/1405/attachments/717/1164/dde_alphas_EIC_may2025.pdf)
7. [KATRIN experiment sets most precise upper limit on neutrino mass: 0.45 eV](https://www.eurekalert.org/news-releases/1079556)
8. [Dark Matter Search Results from 4.2 Tonne−Years of Exposure of the LUX-ZEPLIN (LZ) Experiment (Journal Article)](https://www.osti.gov/biblio/3015187)
9. <https://arxiv.org/pdf/2409.03787>
10. [CODATA recommended values of the fundamental physical constants: 2022\*](https://physics.nist.gov/cuu/pdf/JPCRD2022CODATA.pdf)
11. [CODATA recommended values of the fundamental physical constants: 2022\*](https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf)
12. [Astronomy & Astrophysics manuscript no. ms](https://arxiv.org/pdf/1807.06209)
13. [Planck 2018 results. VI. Cosmological parameters](https://www.cosmos.esa.int/documents/387566/387653/Planck_2018_results_L06.pdf/38659860-210c-ffac-3921-e5eac3ae4101)
14. [Planck 2018 results. X. Constraints on inflation](https://arxiv.org/pdf/1807.06211)
15. [Starobinsky inflation and the latest CMB data: a subtle tension?](https://link.springer.com/content/pdf/10.1140/epjc/s10052-026-15686-0.pdf)
16. [(PDF) Planck 2018 results. VI. Cosmological parameters](https://www.researchgate.net/publication/326459178_Planck_2018_results_VI_Cosmological_parameters)
17. <https://arxiv.org/pdf/2503.14738>
18. [DESI DR2 Results II: Measurements of Baryon Acoustic Oscillations and Cosmological Constraints](https://arxiv.org/html/2503.14738v3)
19. [DESI DR2 Results II: Measurements of Baryon Acoustic Oscillations and](https://air.unimi.it/retrieve/00b2335f-93a3-4dcc-a767-924a9c2b6001/2503.14738v3_redu.pdf)
20. [Cosmological constraints from the DESI DR1 Bispectrum Full-Shape and DR2 BAO](https://arxiv.org/pdf/2606.23936)
21. [Dynamical dark energy from DESI DR2 and DES Year 6 BAO, supernovae, and cosmic chronometers: a 3σ preference without decisive Bayesian evidence - Science Explorer Abstract](https://ui.adsabs.harvard.edu/abs/2026MNRAS.551g1607L/abstract)
22. [The Chicago Carnegie Hubble Program: Improving the Calibration of SNe Ia with JWST Measurements of the Tip of the Red Giant Branch](https://arxiv.org/pdf/2503.11769)
23. [Latest updates on the Hubble Tension from JWST by the SH0ES Team · Vol. 57, Issue 4 (AAS246 Abstracts)](https://baas.aas.org/pub/2025n4i310p02/release/1)
24. [The Hubble tension: A decade review](https://arxiv.org/html/2606.20434)
25. [Status Report on the Chicago-Carnegie Hubble Program (CCHP): Measurement of the Hubble Constant Using the Hubble and James Webb Space Telescopes](https://iopscience.iop.org/article/10.3847/1538-4357/adce78/pdf)
26. [Minimal Extensions of the \$α\$-Starobinsky Model: Reconciling ACT DR6 and Reheating Constraints](https://www.alphaxiv.org/abs/2606.24131)
27. [New constraint on the tensor-to-scalar ratio from the \$Planck\$ and BICEP/Keck Array data using the profile likelihood](https://arxiv.org/pdf/2205.05617)
28. [Constraints on Inflationary Gravitational Waves with Two Years of SPT-3G Data](https://arxiv.org/html/2505.02827v1)
29. [Is Starobinsky Inflation Dead? ACT DR6 & the CMB Crisis](https://zendaruniverse.com/research/cmb-anisotropy-project/starobinsky-inflation-dead-act-dr6-crisis/)
30. [Chiral crossover in QCD at zero and non-zero chemical potentials - ScienceDirect](https://www.sciencedirect.com/science/article/pii/S0370269319303223)
31. [(PDF) The QCD crossover at zero and non-zero baryon densities from Lattice QCD](https://www.researchgate.net/publication/330803031_The_QCD_crossover_at_zero_and_non-zero_baryon_densities_from_Lattice_QCD)
32. [Probing Unification Scenarios with Big Bang Nucleosynthesis](https://arxiv.org/pdf/2604.04870)
33. [Early-universe constraints on the electron mass](https://arxiv.org/pdf/2602.05720)
34. [Possible explanation for the neutron lifetime puzzle](https://www.degruyterbrill.com/document/doi/10.1515/phys-2024-0113/html?lang=en)
35. [Overview of Neutron Lifetime Measurements Chen-Yu Liu](https://indico.psi.ch/event/16492/contributions/58448/attachments/31473/62852/2025_09_PSI_Neutronlifetime%20Liu2.pdf)
36. [Fundamental Nuclear and Particle Physics At Neutron Sources](https://arxiv.org/pdf/2506.22682)
37. [The Neutron Lifetime Puzzle and a Tube Test for Velocity-dependent and Geometry-dependent Contributions, American Journal of Modern Physics, Science Publishing Group](https://www.sciencepublishinggroup.com/article/10.11648/j.ajmp.20261503.11)
38. [The Neutron Lifetime Discrepancy and Its Implications for Cosmology and Dark Matter](https://www.mdpi.com/2073-8994/16/8/956)
39. [Citation: S. Navas et al. (Particle Data Group), Phys. Rev. D 110, 030001](https://pdg.lbl.gov/2025/tables/rpp2025-sum-gauge-higgs-bosons.pdf)
40. [A Brief History of Mass](https://arxiv.org/pdf/2503.07866)
41. [Charged-Lepton Koide Geometry from a Green-Dressed Compact Family Cycle](https://arxiv.org/pdf/2605.10245)
42. [LEPTONS](https://pdg.lbl.gov/2024/tables/rpp2024-sum-leptons.pdf)
43. [W and Z bosons](https://en.wikipedia.org/wiki/W_and_Z_bosons)
44. [1 11. Status of Higgs Boson Physics 11. Status of Higgs Boson Physics](https://ccwww.kek.jp/pdg/2025/reviews/rpp2025-rev-higgs-boson.pdf)
45. [Gauge and Higgs Bosons - PDG](https://pdg.lbl.gov/2024/tables/rpp2024-sum-gauge-higgs-bosons.pdf)
46. [Overview of αS extractions Oleksandr Zenaiev (Hamburg University)](https://indico.cern.ch/event/1527657/contributions/6627847/attachments/3125884/5544230/Zenaiev-alphas.pdf)
47. <https://arxiv.org/pdf/2410.05380>
48. [Closing the gap in the neutrino mass](https://www.science.org/doi/10.1126/science.adw9435)
49. [Astroparticle physics: Neutrinos weigh less than 0.45 electronvolts - precision scale KATRIN sets new record: Max-Planck-Institut für Kernphysik](https://www.mpi-hd.mpg.de/mpi/en/public-relations/news/news-item/katrin-sets-new-limit-for-neutrino-mass)
50. [Buy Nickel-62 (EVT-1188152)](https://www.evitachem.com/product/evt-1188152)
51. [Binding Energy Curve: 23 Nuclides and a Clear Plateau](https://physicsfundamentalsinfo.com/blog/nuclear-physics/binding-energy/)
52. [Nickel-62](https://en.wikipedia.org/wiki/Nickel-62)
53. [Nuclear Binding Energy Calculator](https://nrtechstudio.com/tools/nuclear-binding-energy-calculator/)
54. [This is the accepted manuscript made available via CHORUS. The article has been](https://www.osti.gov/pages/servlets/purl/1610249)
55. [Structure and rotations of the Hoyle state](https://arxiv.org/pdf/1208.1328)
56. [Helium Burning and the Triple-Alpha Process — Astrophysics · Fermi](https://fermi.ai/wiki/aq-astro-triple-alpha-helium-burning)
57. [xxiv — Core Helium Burning 1 The Triple Alpha Reaction 0.0 0.5 1.0 B −V 13 14](http://ftp.astro.wisc.edu/~townsend/resource/teaching/astro-310-F19/handouts/handout-24.pdf)
58. [3/5/2020 PHYS490 : Advanced Nuclear Physics : E.S. Paul 1](https://ns.ph.liv.ac.uk/PHYS490/Chapter14.pdf)
59. [ERRATUM: “HABITABLE ZONES AROUND MAIN-SEQUENCE STARS: NEW ESTIMATES” (2013, ApJ, 765, 131) - IOPscience](https://iopscience.iop.org/article/10.1088/0004-637X/770/1/82)
60. [HABITABLE ZONES AROUND MAIN-SEQUENCE STARS: NEW ESTIMATES - IOPscience](https://iopscience.iop.org/article/10.1088/0004-637X/765/2/131)
61. [\[1301.6674\] Habitable Zones Around Main-Sequence Stars: New Estimates](https://ar5iv.labs.arxiv.org/html/1301.6674v2)
62. [HABITABLE ZONES AROUND MAIN-SEQUENCE STARS](https://iopscience.iop.org/article/10.1088/0004-637X/765/2/131/pdf)
63. [Scientists Find Amino Acids, Salts and Other Compounds in Samples from Asteroid Bennu](https://www.sci.news/space/amino-acids-salts-asteroid-bennu-samples-13624.html)
64. [Life's Building Blocks Found in Bennu Samples - Eos.org](https://eos.org/articles/lifes-building-blocks-found-in-bennu-samples)
65. [Suggested Searches](https://www.nasa.gov/?p=814400)
66. [Historic asteroid samples collected by OSIRIS-REx contain ingredients crucial for life](https://www.cnn.com/2025/01/29/science/asteroid-bennu-building-blocks-of-life)
67. [Ingredients for life found in OSIRIS-REx Bennu sample](https://www.skyatnightmagazine.com/space-science/news/ingredients-for-life-osiris-rex-bennu-sample)
68. [molecules \[CDMS classic documentation\]](https://cdms.astro.uni-koeln.de/classic/molecules)
69. [Observations of complex organic molecules in the gas phase of the interstellar medium](https://arxiv.org/pdf/2503.17104)
70. [Introduction - the need for this review](https://www.frontiersin.org/journals/astronomy-and-space-sciences/articles/10.3389/fspas.2025.1673021/xml)
