# F2 Code Quality Review - New POKE Vector Encryption Tests

Date: 2026-03-08
Reviewer: OpenCode
Scope:
- `src/poke/ref/pokex/test/poke-encrypt-vec-fixtures.h`
- `src/poke/ref/pokex/test/poke-encrypt-vec-layout-test.c`
- `src/poke/ref/pokex/test/poke-encrypt-vec-tail-test.c`
- `src/poke/ref/pokex/test/poke-encrypt-vec-diag-test.c`

## Overall Assessment

- `poke-encrypt-vec-layout-test.c`: good structure and deterministic scalar-vs-vector validation.
- `poke-encrypt-vec-tail-test.c`: strong end-to-end tail replay and mapping checks; deterministic and mostly aligned with project patterns.
- `poke-encrypt-vec-fixtures.h`: useful shared utilities, but includes template/stub content and minor hygiene issues.
- `poke-encrypt-vec-diag-test.c`: poor test quality for normal CI quality gates; acts as a deliberate stub that always passes.

## File-by-File Findings

### 1) `src/poke/ref/pokex/test/poke-encrypt-vec-fixtures.h`

Quality: **Medium**

What is good:
- Uses projective equality (`X1*Z2 == X2*Z1`) rather than limb-by-limb checks.
- Provides RADIX conversion helpers (`mp_64to52`/`mp_52to64`) and avoids direct limb comparisons.
- Provides deterministic helper flow for scalar tail replay and slot mapping checks.

Issues / smells:
- Duplicate include: `#include <curve.h>` appears twice.
- Hard-coded scalar width (`[7]`) in fixture and helper arrays reduces portability vs `NWORDS_ORDER` usage.
- `init_poke_encrypt_vec_fixture_template()` is a template stub with placeholders and zeroed data; if used accidentally, it can give false confidence.
- `scalar_tail_replay()` currently has no failure path but returns `int`; return value suggests error handling that is not implemented.

Recommendations:
- Remove duplicate include and normalize include ordering.
- Replace hard-coded `7` with `NWORDS_ORDER` in fixture and local arrays.
- Guard template fixture init behind compile-time flag or move it to explicit test scaffolding file.
- Either implement real failure checks in `scalar_tail_replay()` or change signature to `void`.

### 2) `src/poke/ref/pokex/test/poke-encrypt-vec-layout-test.c`

Quality: **Good**

What is good:
- Deterministic test design (no RNG/keygen/randombytes).
- Clear pass/fail criteria with scalar oracle (`scalar_tail_replay`) and per-lane failure output.
- Correct RADIX handling: converts 52-bit outputs back to 64-bit before equality checks.
- Uses projective equality helper, consistent with vector-vs-scalar test conventions.

Issues / smells:
- Uses synthetic fixture initialization rather than frozen legal fixture capture; this validates lane/layout mechanics more than protocol-faithful encrypted state.
- Some includes appear broader than needed (minor maintainability concern).

Recommendations:
- Keep as layout-focused unit test, but document explicitly that it is a synthetic-layout test.
- Pair with one legal-fixture-driven KAT test for stronger protocol-path coverage.

### 3) `src/poke/ref/pokex/test/poke-encrypt-vec-tail-test.c`

Quality: **Good (with minor cleanup needed)**

What is good:
- Deterministic by construction (fixed scalars and fixed basis inputs).
- Compares vector result and scalar oracle in projective form via `basis_equal_local()`.
- Validates slot-to-ciphertext mapping explicitly (`validate_slot_mapping`).
- Correct cross-domain handling through `ec64to52`/`ec52to64`; no direct limb equality across RADIX domains.

Issues / smells:
- Duplicate include: `#include <curve.h>` appears twice.
- `build_frozen_tail_fixture()` always returns success (`1`), so caller-side error handling is currently not meaningful.
- Function name says "frozen" but fixture is assembled algorithmically at runtime from deterministic constants; naming can mislead.

Recommendations:
- Remove duplicate include.
- Either add real error checks/failure conditions in fixture builder or make it `void`.
- Rename fixture builder to reflect deterministic/generated fixture behavior, or replace with true frozen KAT constants.

### 4) `src/poke/ref/pokex/test/poke-encrypt-vec-diag-test.c`

Quality: **Poor (for standard quality gate usage)**

What is good:
- Deterministic and minimal.

Issues / smells:
- Stub test always reports pass by construction (`degradation_signal_present()` always returns `1`, main returns success path).
- Does not exercise vector/scalar crypto logic, fixture usage, conversion logic, or mapping semantics.
- Not aligned with existing comparison-test patterns (`vec-ec-test.c`, `biscalar-8x-test.c`) that validate real functional equivalence.
- Encourages false positives in CI if treated as a normal regression test.

Recommendations:
- Convert to a real diagnostic assertion tied to observable behavior, or mark it explicitly as a temporary sentinel test excluded from default green suites.
- If this is intended as a canary for a known regression, encode expected failing condition with strict gating semantics and explicit test naming/category.

## Required Criteria Check

- Consistency with existing test patterns: **Partial pass** (layout/tail mostly aligned; diag diverges strongly).
- RADIX-52 vs RADIX-64 handling: **Pass** in layout/tail/fixtures (proper conversion before compare).
- Correct fixture usage: **Partial pass** (deterministic generated fixtures; not fully frozen legal KAT fixtures).
- Deterministic design (no randomness in green tests): **Pass** for all four reviewed files.
- Clear pass/fail criteria: **Pass** for layout/tail; **Fail-quality** for diag (pass path is unconditional by design).

## Priority Fix List

1. Replace or quarantine `poke-encrypt-vec-diag-test.c` as non-standard diagnostic sentinel.
2. Remove duplicate `#include <curve.h>` in fixtures and tail test.
3. Replace hard-coded scalar word count `7` with `NWORDS_ORDER`.
4. Resolve misleading `int` success signatures that currently cannot fail.
5. Add at least one true frozen legal encryption fixture KAT to complement synthetic deterministic fixtures.
