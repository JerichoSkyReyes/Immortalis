# Independent audit of Immortalis v7

Auditor: Claude (Opus 5), 12 December 2026.
Scope: `engine/cosmology.py`, `tests/test_cosmology.py`, `README.md`,
`ROADMAP.md`, and the research document
`research/Physics and Cosmology Reference Values... (December 2026).md`.

Every number quoted here was computed during this audit, not recalled. The
code that produced them is `validation/run_validation.py` and the test suite;
both can be re-run. Where I could not verify something, the finding says so.

---

## 0. What v7 got right

Worth stating first, because the list of defects below is longer than the
list of merits and that would otherwise mislead.

- **The README's central claim is true.** I ran the shipped suite unmodified:
  5 tests, 5 pass, and `engine/cosmology.py` prints `Age: 13.785948 Gyr`.
  The README's "Five tests passed in the creation environment. Age
  13.785948 Gyr" is accurate. That is not a given in handed-over code.
- The README is honest about its own limits: it says the model "treats
  radiation and matter as fixed power laws, omits detailed neutrino
  transitions and early thermal history" and that it "is a homogeneous
  background, not a spatial universe". All three statements are correct.
- Simpson's rule is implemented correctly (the 4/2 alternation and endpoint
  weights are right).
- Integrating in `ln a` rather than `a` is the right choice, and truncating
  the lower limit at `ln(a) - 35` is harmless: the integrand falls as `a^2`
  in the radiation era, so the neglected tail is of order 1e-21 s.
- `age()` validates its arguments and `H()` rejects non-positive `a`.
- The ROADMAP's self-audit already identified several real problems,
  including the observational-vs-numerical tolerance confusion, which is
  the single most important methodological point in the project.

---

## 1. Physics defects

### F1. The massive neutrino is counted twice (significant)

**Severity: high.** This is the substantive physics error in v7.

v7 uses `matter = 0.3111` and `radiation = 9.1e-5`.

Planck's `Omega_m = 0.3111` is **not** baryons plus cold dark matter. It is
`(omega_b + omega_cdm + omega_nu)/h^2`, including the massive neutrino.
Verified numerically:

| construction | value |
|---|---|
| `(omega_b + omega_cdm)/h^2` | 0.309641 |
| `(omega_b + omega_cdm + omega_nu)/h^2` | 0.311051 |
| Planck 2018 published `Omega_m` | 0.3111 |

The published value matches the with-neutrino sum to 4.9e-5 and differs
from the without-neutrino sum by 1.5e-3. Planck's baseline assumes one
massive neutrino of 0.06 eV, so this is expected — but it means
`Omega_m = 0.3111` already contains `Omega_nu = 1.409e-3`, which is 0.453%
of the matter budget.

Meanwhile `Omega_r = 9.1e-5` is the standard figure for **three massless
neutrinos plus photons**. So in v7 the same neutrino energy appears:

- inside `Omega_m`, scaling as `a^-3` at **all** epochs, including the
  radiation era where the neutrino is ultra-relativistic and must scale as
  `a^-4`; and
- inside `Omega_r`, scaling as `a^-4` at **all** epochs, including today
  where it is non-relativistic and must scale as `a^-3`.

Neither species ever changes regime. The consequence is a redshift-dependent
error in `H(z)`:

| z | v7 H(z) / v8 H(z) - 1 |
|---|---|
| 0 | 0 (closure forces agreement today) |
| 1 | +8.2e-05 |
| 100 | +1.13e-03 |
| 1000 | +1.19e-03 |
| 10 000 | -1.00e-03 |
| 1e6 | -2.12e-03 |
| 1e8 | -2.13e-03 |

The sign flips because the two errors dominate in different regimes. Worst
case over 0 <= z <= 1e8 is -2.13e-03.

**Against CAMB** (independent check, CAMB 2.0.5, identical inputs), v7's
H(z) errors are 8.3e-5 to 2.1e-3 while the rebuilt solver is 1.8e-10 to
2.7e-6 — between 100x and 1.2e7 times better depending on redshift.

**Honest qualification.** The effect on the one background observable that
is routinely quoted, the sound horizon, is *small*: the errors partly cancel
in the integral, and v7's `r_drag` comes out about 0.004 Mpc low, well
inside Planck's 0.23 Mpc uncertainty. The defect is real and worth fixing,
but it would be an overstatement to say v7 would have failed a BAO test.

### F2. The radiation density is a magic number with no derivation

`Omega_r = 9.1e-5` appears as a literal with no `T_cmb`, no `N_eff`, and no
way to propagate a change in either. Three consequences:

1. **Unit inconsistency.** The research document gives 9.1e-5 "for h = 0.674",
   but v7 pairs it with `H0 = 67.66` (h = 0.6766). The correct value at that
   h is 9.1386e-05, so v7's radiation density is 0.42% low. Small, but
   avoidable, and it is exactly the kind of error a derived quantity cannot
   make.
2. Changing `H0_km_s_Mpc` silently leaves `Omega_r` wrong, because it does
   not track h.
3. `T_cmb = 2.7255 K` and `N_eff = 3.044` — the two measured inputs that
   *determine* the radiation density — appear nowhere in the codebase.

### F3. No curvature, no evolving dark energy

`dark_energy = 1 - matter - radiation` hard-codes `Omega_k = 0`, and `w = -1`
is implicit. Planck+BAO gives `Omega_k = 0.0007 +/- 0.0019`, so flatness is
an excellent approximation — but the project's own research document
recommends exposing `w(a) = w0 + wa(1-a)` as a switchable option because of
the DESI results, and v7 cannot represent it at all.

### F4. No stated validity domain

`H(a)` will happily evaluate at `a = 1e-30` and return a number. That number
is meaningless: below `a ~ 1e-9` (T > ~0.5 MeV) the effective relativistic
degrees of freedom `g_*(T)` change from 10.75 to 106.75, and the photon
temperature does not scale as `1/a` across e+e- annihilation. A constant-
`Omega_r` fluid model is simply not valid there, and nothing in v7 says so.

---

## 2. Numerical defects

### F5. `scale_at_age` is quadratically wasteful

```python
while self.age(exp(hi)) < t: hi += 1        # unbounded
for _ in range(55):                          # 55 bisections
    ... self.age(exp(mid)) ...               # each = 4096-point Simpson
```

Each inversion costs roughly 2.3e5 evaluations of `H`, and the bracketing
loop is unbounded. Bisection also converges linearly when the derivative is
known analytically: `dt/d(ln a) = 1/H(a)`, so Newton converges quadratically
for free.

### F6. `scale_at_age` silently extrapolates into the future

`hi` starts at 0 (a = 1) and increments, so for `t` greater than the present
age the function integrates `a > 1`, extrapolating the dark-energy equation
of state beyond any data that constrains it, and returns a confident-looking
answer with no warning.

### F7. Convergence is asserted but never established

`test_convergence` compares `n=2048` against `n=4096`. Both are far past
convergence for this integrand, so the test cannot fail for any plausible
bug. It establishes neither the convergence order nor agreement with an
independent integrator.

---

## 3. Test-design defects

### F8. A dimensional absolute tolerance masquerading as a tight test

```python
self.assertAlmostEqual(u.H(1), u.H0, places=30)
```

`places=30` is an **absolute** tolerance of 5e-31 applied to a quantity of
order 2.19e-18 s^-1. The equivalent relative tolerance, 2.3e-13, is an
accident of the unit chosen: express `H0` in km/s/Mpc and the identical test
becomes unsatisfiable. A dimensionless relative comparison is the correct
form.

### F9. Observational uncertainty used as a numerical tolerance

```python
self.assertLess(abs(Cosmology().age()/GYR - 13.787), .03)
```

0.03 Gyr is 1.5x Planck's **observational** uncertainty of 0.020 Gyr. The
question a unit test should ask is "does the solver reproduce this model
correctly", whose answer is at the 1e-5 relative level. As written, the test
would pass if the age were wrong by 2.2e-3 relative, about 159x its actual
error. The project's own ROADMAP flags this confusion; the test embodies it.

### F10. No test of any analytic limit

There is no check against Einstein-de Sitter, de Sitter, or the exact flat
matter+Lambda solution, all of which have closed forms and all of which
would have caught a sign or factor error immediately.

---

## 4. Audit of the research document

The research document is, on the whole, careful: it separates measured from
derived from model-dependent, flags the Hubble tension, the DESI dark-energy
hint, the neutron-lifetime split and the lithium problem as genuinely
contested, and carries its own caveat that several values were taken from
standard references rather than fetched. That caveat is honest and I have
propagated it rather than quietly dropping it.

Specific issues found:

### R1. Internal inconsistency in the radiation density

The document states `Omega_gamma h^2 = 2.47e-5` and the relation
`Omega_r = Omega_gamma (1 + 0.2271 N_eff)`. Both are correct — I compute
`Omega_gamma h^2 = 2.4730e-05` from `T = 2.7255 K`, and
`(7/8)(4/11)^(4/3) = 0.227107`. But applying its own formula gives
`Omega_r h^2 = 4.1835e-05`, whereas the document states `4.15e-5`, a 0.8%
discrepancy with itself. I did not determine the cause; it may be a rounding
or a different `T_cmb`. The derived value should be used, not the stated one.

### R2. T_cmb: measured value vs adopted value

The document gives `T0 = 2.72548 +/- 0.00057 K` (Fixsen 2009), which is the
measurement. Planck 2018 and CAMB both **adopt** `2.7255 K` as a fixed input
to the fit. The two differ by far less than the error bar, but a parameter
set must record which one the fit used, or it is not reproducing that fit.
v8 records both.

### R3. N_eff: 3.044 vs 3.046

The document gives the modern Standard-Model value `N_eff = 3.044` (Bennett
et al. 2021). Planck 2018's baseline used the older `3.046`. Using the
Planck parameter posterior with `N_eff = 3.044` is a (very small)
inconsistency. v8 stores `N_eff` per parameter set, with Planck sets keeping
3.046 and DESI sets using 3.044, and records the discrepancy.

### R4. The DESI and SH0ES "parameter sets" are not complete fits

The document recommends offering switchable DESI DR2 and SH0ES alternatives.
It gives `H0` and `Omega_m` for DESI and `H0` for SH0ES, but not the full
correlated posterior (`omega_b`, `omega_cdm`). Building a cosmology by
grafting one analysis's `H0` onto another's densities violates the
document's own rule against mixing independently fitted parameters. v8
implements these sets but marks them `INCOMPLETE` / `USER_MODIFIED` and
refuses to attach published derived values to them.

### R5. Unverified transcriptions

The document's own caveat lists CODATA masses, Planck units, stellar burning
timescales, bond enthalpies and SEMF coefficients as taken from standard
references rather than checked pages. I have **not** independently fetched
`physics.nist.gov` or `pdg.lbl.gov` in this pass either. What I did instead
was build the constants registry so that it is over-determined and test the
algebraic relations between entries — `alpha` against `a_0` and `R_inf`,
the kg and MeV/c^2 entries of each particle against each other, `Q_np`
against the neutron and proton masses, the Higgs vev against `G_F`, Planck
units against `hbar, G, c`. Those 20 tests pass, which catches a mistyped
digit in any single entry but cannot catch an error consistent across
several. See OPEN_QUESTIONS Q1.

---

## 5. On the CAMB comparison (brief item 3)

CAMB 2.0.5 was installed and run; this is a real computation, not a
literature comparison. Full tables are in `VALIDATION_REPORT.md`. Summary
for the rebuilt solver against CAMB with identical inputs:

| quantity | worst relative difference |
|---|---|
| H(z), 0 <= z <= 1e8 | 2.7e-06 |
| comoving distance, z <= 1090 | 9.6e-07 |
| r_drag, r_star (at CAMB's own z) | 1.7e-06 |
| z_eq | 1.1e-04 |
| age | 2.0e-05 |

**The age difference is CAMB's, not ours.** It stands out against the ~1e-6
agreement everywhere else, so I checked rather than assumed. Integrating
CAMB's own published `hubble_parameter(z)` with an independent QUADPACK call
gives 13.7871975 Gyr. This solver gives 13.7871891 Gyr (6.1e-7 away);
CAMB's own `physical_time(0)` gives 13.7869161 Gyr (2.0e-5 away). So the
offset lies in CAMB's cached age spline. This is recorded in a test
(`test_age_matches_integral_of_cambs_own_Hz`) that will fail if the fault
ever moves to our side, so that nobody "fixes" a non-bug.

CLASS was **not** run. `classy` was not available and I did not build it.
The comparison is therefore against one Boltzmann code, not two.

---

## 6. Summary table

| ID | Area | Severity | Status in v8 |
|---|---|---|---|
| F1 | Neutrino counted twice | High | Fixed: separate species, exact FD integral |
| F2 | Radiation density hard-coded | Medium | Fixed: derived from T_cmb, N_eff, h |
| F3 | No curvature or w(a) | Medium | Fixed: both supported |
| F4 | No validity domain | Medium | Fixed: raises below a = 1e-9 |
| F5 | `scale_at_age` wasteful | Low | Fixed: table + Newton |
| F6 | Silent extrapolation to the future | Medium | Fixed: raises |
| F7 | Convergence not established | Medium | Fixed: tolerance sweep + QUADPACK cross-check |
| F8 | Dimensional absolute tolerance | Medium | Fixed: relative test |
| F9 | Observational tolerance used as numerical | High (method) | Fixed: reported separately |
| F10 | No analytic-limit tests | High | Fixed: EdS, de Sitter, matter+Lambda |
| R1 | Doc's Omega_r internally inconsistent | Low | Documented; derived value used |
| R2 | T_cmb measured vs adopted | Low | Both recorded per parameter set |
| R3 | N_eff 3.044 vs 3.046 | Low | Recorded per parameter set |
| R4 | DESI/SH0ES sets incomplete | Medium | Marked INCOMPLETE, derived values withheld |
| R5 | Values not fetched from primary DBs | Medium | Open; see OPEN_QUESTIONS Q1 |

---

## 7. What this audit did NOT do

- Did not fetch `physics.nist.gov` or `pdg.lbl.gov` programmatically (Q1).
- Did not run CLASS (Q3).
- Did not audit `research/universe-generator-v6.jsx`. The ROADMAP's existing
  v6 audit of it stands and I have not re-verified it; it remains, correctly,
  labelled a legacy toy and is not wired into the engine.
- Did not touch the longevity material. It is unrelated to physical
  chemistry and the project's own instruction is to keep it isolated; it is
  preserved untouched in `research/`.
- Did not implement perturbations, recombination, BBN, or structure
  formation. Those are roadmap items 3-7 and nothing here pretends otherwise.
- Did not build the 3D inflationary viewer discussed earlier in the
  conversation. The instruction "do not prioritise graphics over scientific
  accuracy" takes precedence, and the honest position is that inflation
  cannot be *simulated* from measured inputs — only seeded from the measured
  primordial spectrum. See OPEN_QUESTIONS Q7.
