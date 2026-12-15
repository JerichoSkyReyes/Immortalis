# Project Immortalis v8 — scientific foundation

A multiscale, physically grounded universe simulation engine, with real-universe
and hypothetical modes kept separate. In reality mode the seed controls initial
conditions, never the constants.

**What this is today: a validated FLRW background solver, a provenance-tracked
constants registry, and a deterministic checkpointable cosmic clock.** That is
roughly ROADMAP items 1, 2 and 9. Items 3-8 (BBN, recombination, structure,
stars, planets, chemistry, biology) are not started. No claim of superiority to
SpaceEngine, and none is possible yet — SpaceEngine renders a galaxy and this
renders nothing.

---

## Run it

Python 3.10+. The engine itself has **no external dependencies**.

```bash
python -m immortalis.cosmology          # background summary as JSON
python -m immortalis.constants          # the constants registry
python -m immortalis.parameters         # available cosmological fits
python -m immortalis.clock              # cosmic clock demo

python -m unittest discover -s tests -t .      # full suite
python validation/run_validation.py            # regenerate VALIDATION_REPORT.md
```

Optional, for cross-validation only:

```bash
pip install camb scipy        # enables tests/test_camb_comparison.py
```

Without CAMB those 13 tests skip cleanly and the validation report says so
rather than quoting remembered numbers.

## Test results

Actually executed on 12 December 2026, Python 3.13.18, Linux x86_64, CAMB 2.0.5:

```
Ran 118 tests in 161.761s
OK
```

The preserved v7 suite also still passes unmodified (5 tests, age 13.785948 Gyr).
**Do not quote these as current unless you have re-run them.**

## How well does it agree with CAMB?

Identical inputs, CAMB 2.0.5, full tables in `VALIDATION_REPORT.md`:

| quantity | worst relative difference |
|---|---|
| H(z), 0 ≤ z ≤ 10⁸ | 2.7 × 10⁻⁶ |
| comoving distance, z ≤ 1090 | 9.6 × 10⁻⁷ |
| sound horizon r_drag, r_star | 1.7 × 10⁻⁶ |
| z_eq | 1.1 × 10⁻⁴ |
| age | 2.0 × 10⁻⁵ — and that one is CAMB's, see below |

Against published Planck 2018 TT,TE,EE+lowE+lensing+BAO values, every derived
quantity lands within 0.02σ of the published figure.

The age discrepancy was investigated rather than accepted. Integrating CAMB's
*own* `hubble_parameter(z)` with QUADPACK gives 13.7871975 Gyr; this engine
gives 13.7871891 (6 × 10⁻⁷ away), CAMB's `physical_time(0)` gives 13.7869161
(2 × 10⁻⁵ away). The offset is in CAMB's cached age spline. A regression test
pins this down so nobody later "fixes" a non-bug.

## Layout

```
immortalis/
  constants.py     63 constants: value, unit, uncertainty, provenance, source
  parameters.py    frozen cosmological fits, hashed, refusing to be mixed
  cosmology.py     FLRW background: species-resolved, validity-bounded
  clock.py         deterministic checkpointable cosmic time controller
tests/             118 tests
validation/        regenerates VALIDATION_REPORT.md from live computation
legacy_v7/         v7 engine and tests, preserved byte-for-byte
research/          original research documents, untouched
AUDIT.md           findings F1-F10, R1-R5, with the numbers behind each
CHANGELOG.md       every modification and why
OPEN_QUESTIONS.md  Q1-Q10, what is unresolved and what would close it
VALIDATION_REPORT.md   generated, not hand-written
```

## Design commitments

**Provenance on everything.** Each constant carries `EXACT`, `MEASURED`,
`DERIVED`, `CONVENTION`, `DISPUTED` or `MODEL`, a standard uncertainty and a
source. The neutron lifetime is stored `DISPUTED` with all three competing
measurements rather than a single number that hides a 4σ disagreement.

**Numerical error and observational uncertainty are different things.** Every
validated quantity reports both: how well the solver reproduces the model, and
where it sits relative to the published error bar. The v7 suite conflated them
(its age tolerance was 1.5× Planck's observational σ, used as a numerical
tolerance, and would have passed with an error 159× the real one). This is the
single most important methodological point in the project and it comes from the
v7 ROADMAP's own self-audit.

**Parameter sets are not mixed.** A fit is a correlated posterior.
`variant()` renames any modified set, flags it `USER_MODIFIED` and clears its
published derived values, so a grafted cosmology can never be quoted as if it
were still Planck's. The SH0ES-H₀ set exists precisely to show what the Hubble
tension does to the background, and says in its own note that it is not a
viable cosmology.

**The solver states where it is not valid.** Below a = 10⁻⁹ (T ≳ 0.5 MeV) the
constant-g_* perfect fluid fails, and `H(a)` raises `OutsideValidityDomain`
rather than returning a confident wrong number. Overriding it is explicit.

**Rewind means replay, not reverse integration.** Running an integrator
backwards is not time reversal for a dissipative or stochastic system. The
clock rewinds by restoring a checkpoint and replaying forward.

**Time is a pure function of an integer step index**, never an accumulation, so
a run that is paused and resumed is bit-identical to one that ran straight
through. Tested through eight serialise/restore cycles.

## What it does not do

No perturbations, no transfer function, no recombination, no BBN, no spatial
structure, no rendering. This is a(t) and H(a).

`z_star` and `z_drag` are **inputs** taken from Planck; the sound horizon is
computed given them, which is a sharp test of the expansion history but not a
prediction of recombination.

Inflation is not simulated, and `OPEN_QUESTIONS.md` Q7 explains why: the
primordial spectrum is measured, the potential and energy scale are not, so
animating an inflationary epoch would display a choice of model, not a
consequence of data. The honest route is to seed initial conditions from the
measured P(k).

The longevity research in `research/` is unrelated to physical chemistry, is
kept isolated per the project's own instruction, and is wired into nothing.

## Handoff

Read `AUDIT.md`, then `OPEN_QUESTIONS.md`, then `CHANGELOG.md`.

Next tasks, in order: verify the constants against NIST and PDG
programmatically (Q1); build CLASS and add a second cross-validation (Q3);
tabulate g_*(T) and lower the validity floor (Q6); then ROADMAP item 4 —
initial conditions from a CAMB/CLASS transfer function.

Never claim a test passed unless it was executed. Never connect the legacy
aging model to physical chemistry. No medical predictions.
