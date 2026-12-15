# 8.4 development build

Added band-limited 2LPT, matched gravity refinement, external checks, adiabatic gas and two offline viewers. See RESULTS.md.

---

# 8.3 development build

Integrated the supplied displacement patch, added periodic particle gravity and offline replay, validated IC exports and checked selected PDG data.

---

# 8.2 development build, continued: displacement and velocity

Added `displacement`, `peculiar_velocity`, `wavevectors` and `linear_growth`
to `immortalis/field.py`; `linear_power` is unchanged in behaviour (its CAMB
setup moved into a shared helper). Added `tests/test_displacement.py`
(14 tests) and an optional `--ics` export in `validation/build_field.py`,
verified by `validation/check_field.py`. Added OPEN_QUESTIONS Q11 and
SUITE.linux.txt (144 tests, Linux). The example folder and viewer were not
regenerated. Updated README, ROADMAP and SHA256SUMS.

---

# 8.2 development build

Added optional linear matter realization, offline explorer, export checks and tests.
Added a NIST snapshot and live checker. Corrected nominal solar GM, reduced Planck
mass uncertainty and variant provenance. Preserved the original validation output.
The fresh report records numerical warnings and omits uncomputed comparisons.

---

# Changelog

## v8.0.0-dev — 12 December 2026

Audit and rebuild of the cosmological background. Audit findings are in
`AUDIT.md` (IDs F1-F10, R1-R5); unresolved science is in `OPEN_QUESTIONS.md`.

### Nothing was deleted

`engine/cosmology.py` and `tests/test_cosmology.py` from v7 are preserved
**byte-for-byte** under `legacy_v7/`. The original `README.md` and
`ROADMAP.md` are preserved as `README.original.md` and
`ROADMAP.original.md`. The whole `research/` directory, including the
longevity material and `universe-generator-v6.jsx`, is untouched.

The v7 solver is retained rather than deleted because it is the reference
the improvement is measured against, and because the README's claim about it
("five tests passed, age 13.785948 Gyr") is true and should remain
reproducible. It is *superseded*, not wrong-and-discarded.

### Added

**`immortalis/constants.py`** — layered constants registry (ROADMAP item 1).
63 entries, each with value, unit, standard uncertainty, provenance status
(`EXACT` / `EXACT_DERIVED` / `MEASURED` / `DERIVED` / `CONVENTION` /
`DISPUTED`) and a citable source. Covers the SI defining constants, CODATA
2022 measured constants, Planck units with their G-dominated uncertainty,
PDG 2024/25 particle data, and IAU conventional values. The neutron lifetime
is stored as `DISPUTED` carrying all three competing measurements.

**`immortalis/parameters.py`** — frozen cosmological parameter sets. Each
records the `T_cmb` and `N_eff` the original fit *assumed*, because those
are inputs, not outputs, and reusing a posterior with different ones is not
reproducing that fit. `parameter_hash()` is a SHA-256 over the primary
physics parameters only. `variant()` renames and re-flags any modified set
and clears its published derived values, so a modified fit can never be
quoted as if it were still the published one.

**`immortalis/cosmology.py`** — rebuilt background solver, `SOLVER_VERSION
= immortalis.cosmology/2.0.0`.

**`immortalis/clock.py`** — deterministic checkpointable cosmic time
controller (ROADMAP item 9).

**`tests/`** — 118 tests (see "Test results" below).

**`validation/run_validation.py`** — regenerates `VALIDATION_REPORT.md` from
live computation. No number in that report is typed by hand.

### Changed — physics

- **Neutrinos are a species, not a fudge (fixes F1).** Massive neutrinos now
  use the exact relativistic Fermi-Dirac energy integral
  `F(y) = int x^2 sqrt(x^2+y^2)/(e^x+1) dx`, with the momentum-frozen
  distribution appropriate to decoupling while relativistic. Density
  interpolates correctly between `a^-4` and `a^-3`. Verified against both
  analytic limits (`F(0) = 7 pi^4/120` to 1.5e-15; `F -> 3 zeta(3) y/2` to
  6.5e-10 at y = 1e5) and against the textbook rule
  `sum(m_nu)/(Omega_nu h^2)`, which comes out 92.99 eV against the usual
  93.14 eV — a 0.16% difference attributable to how non-instantaneous
  decoupling is modelled.
- **Radiation density is derived, not hard-coded (fixes F2).** From `T_cmb`,
  `N_eff` and `h`. `Omega_gamma = a_rad T^4 / (c^2 rho_crit)`.
- **Dark energy follows from closure.** `Omega_de = 1 - Omega_k - Omega_b -
  Omega_cdm - Omega_gamma - Omega_nu(1)`. Flatness is now an identity
  (residual exactly 0.0) rather than something to test.
- **Curvature and CPL dark energy added (fixes F3).** `Omega_k` and
  `w(a) = w0 + wa(1-a)`; transverse comoving distance uses the correct
  `sinh`/`sin` form.
- **Validity domain enforced (fixes F4).** `OutsideValidityDomain` is raised
  below `a = 1e-9`, where constant `g_*` fails. Overridable explicitly.
- **Extrapolation into the future refused (fixes F6).**

### Changed — numerics

- `scale_at_age`: incremental t(a) table plus Newton on `ln a` using the
  analytic derivative `dt/d(ln a) = 1/H`, replacing 55 bisections each
  costing a 4096-point Simpson integral (fixes F5). Round-trip
  `a -> t -> a` is accurate to 7.4e-13.
- Quadrature: composite Gauss-Legendre with panel doubling until the
  estimate stops moving, over a domain pre-split on physical scales. A
  single composite rule over 46 e-folds of `ln a` stalled near 1e-10
  relative; splitting reaches 2.1e-14. Cross-checked against SciPy QUADPACK
  on the identical `H(a)`: agreement 1.7e-12.
- `F(y)` is tabulated once per process rather than per `Background`
  instance. It is a pure mathematical function with no cosmology in it;
  rebuilding it per instance cost ~1e5 quadrature evaluations each and
  dominated the test suite runtime.

### Changed — tests

- `test_normalization` replaced by a **relative** comparison (fixes F8).
- Age tolerance split into two separate assertions: a numerical one (1e-4
  relative, how well we reproduce the model) and an observational one
  (inside Planck's published 1-sigma). Conflating them was F9 and is the
  methodological point the v7 ROADMAP already raised.
- Added analytic-limit tests: Einstein-de Sitter, de Sitter, flat
  matter+Lambda (fixes F10). All agree to <= 5.6e-16.
- Added convergence tests that sweep the requested tolerance and check the
  reported error estimate actually bounds the true error (fixes F7).

### Changed — the Einstein-de Sitter test case itself

The first draft of the EdS parameter set used `omega_cdm = 0.3111 h^2`,
which with closure-determined dark energy silently produced a LambdaCDM
model, not EdS; the "analytic limit" test then failed by 79%. Corrected to
`omega_cdm = h^2` so `Omega_m = 1` and `Omega_de = 0` exactly. Recorded
because it is exactly the trap that closure-by-construction sets.

### Dependencies

The v7 README promised "Python 3.10+; no external dependencies". **That
property is preserved**: `immortalis/` imports only the standard library.
NumPy, SciPy and CAMB are used solely by the optional validation layer, and
`tests/test_camb_comparison.py` skips itself cleanly when CAMB is absent.

### Test results

All figures below are from an actual run on 12 December 2026, Python
3.13.18, Linux x86_64, CAMB 2.0.5:

```
Ran 118 tests in 161.761s
OK
```

118 passed, 0 failed, 0 skipped (CAMB was installed, so the 13 CAMB
cross-validation tests ran rather than skipping). The v7 suite also still
passes unmodified: 5 tests, 5 pass, age 13.785948 Gyr.

Six tests failed on the first full run and all six were fixed before this
release: four were a one-ulp boundary bug in `scale_at_age` at `t = age(1)`,
one was an over-tight tolerance on `alpha * alpha_inverse` (CODATA rounds
the two independently, so their product departs from 1 by ~4e-12), and one
was a wrong claim in my own test that G is the worst-known of *all*
constants — PDG particle masses are far less precise, so the assertion was
narrowed to CODATA entries and a second test now records the contrast.

### Not done

- CLASS comparison (only CAMB was run).
- Primary-database verification of constants.
- Perturbations, recombination, BBN, structure formation, stars, planets,
  chemistry — ROADMAP items 3-8, untouched.
- The 3D inflationary viewer discussed earlier in the conversation was
  deliberately **not** built; see `AUDIT.md` section 7 and
  `OPEN_QUESTIONS.md` Q7.
