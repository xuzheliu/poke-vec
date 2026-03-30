# POKE Vector Test Audit And Supplement Plan

## TL;DR
> **Summary**: Audit the existing `poke_lvl1` vectorized encryption-path tests against the real `src/poke/ref/pokex/poke.c` call chain, then add missing green differential coverage and isolated diagnostic regression coverage without changing production crypto code.
> **Deliverables**:
> - audit matrix classifying current tests as `trusted differential`, `diagnostic only`, or `smoke only`
> - shared deterministic fixture header `src/poke/ref/pokex/test/poke-encrypt-vec-fixtures.h`
> - corrected and/or strengthened direct differential tests for the five vectorized routines
> - new green protocol-tail replay target `poke-encrypt-vec-tail.test_poke_lvl1`
> - new green lane-layout target `poke-encrypt-vec-layout.test_poke_lvl1`
> - new non-gating diagnostic target `poke-encrypt-vec-diag.test_poke_lvl1`
> - updated CMake registration and focused verification evidence
> **Effort**: Medium
> **Parallel**: YES - 2 waves
> **Critical Path**: 1 -> 2 -> 4 -> 5 -> 7 -> 8

## Context
### Original Request
Create a plan to check whether the main vectorized encryption subroutines currently used in `poke.c` — `ladder3pt_2x4x1x1w`, `vec_3isog`, `xMUL_4x1x1x2w`, `vxadd_2x4x1x1w`, and `vec_biscalar_8x1w` — already have complete tests against their scalar implementations in `ec.c`, whether the tests are correct or merely smoke/false-positive coverage, whether current passing tests cover the real `poke.c` encryption scenarios, and which missing or weak tests should be supplemented.

### Interview Summary
- Scope is limited to the vectorized `poke_lvl1` encryption path, because the AVX-512 implementation exists only there.
- The plan must audit both test existence and test correctness; historical notes already show at least one prior oracle bug in the test harness itself.
- Test supplementation must use a dual-track policy: keep the main correctness suite green, and isolate known-regression diagnostics in separate non-gating targets.
- Coverage analysis must distinguish direct routine differentials, protocol-prefix/localization diagnostics, and end-to-end smoke tests.

### Metis Review (gaps addressed)
- Added a mandatory audit matrix deliverable so existing tests are explicitly classified instead of implicitly trusted.
- Added two missing green deliverables: an exact production lane-layout test and an exact `poke.c` tail replay test.
- Added a separate diagnostic target with explicit marker-based success criteria instead of allowing failing regressions into the default green suite.
- Added guardrails against oracle circularity, mutated-state reuse, and false claims that `xmul-layers-test.c` already covers the full encryption tail.

## Work Objectives
### Core Objective
Produce trustworthy, scenario-faithful test coverage for the `poke_lvl1` vectorized encryption chain in `src/poke/ref/pokex/poke.c:480`, `src/poke/ref/pokex/poke.c:491`, `src/poke/ref/pokex/poke.c:501`, `src/poke/ref/pokex/poke.c:504`, and `src/poke/ref/pokex/poke.c:528`, while clearly separating trusted differentials from diagnostic-only and smoke-only tests.

### Deliverables
- `src/poke/ref/pokex/test/poke-vector-test-audit.md`
- `src/poke/ref/pokex/test/poke-encrypt-vec-fixtures.h`
- strengthened `src/ec/ref/poke_lvl1/test/vec-ec-test.c`
- new `src/poke/ref/pokex/test/poke-encrypt-vec-layout-test.c`
- new `src/poke/ref/pokex/test/poke-encrypt-vec-tail-test.c`
- new `src/poke/ref/pokex/test/poke-encrypt-vec-diag-test.c`
- updated `src/poke/ref/poke_lvl1/test/CMakeLists.txt`

### Definition of Done (verifiable conditions with commands)
- `cmake -S . -B build -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release` completes successfully.
- `cmake --build build --target vec-ec.test_poke_lvl1 poke-encrypt-vec-layout.test_poke_lvl1 poke-encrypt-vec-tail.test_poke_lvl1 poke-encrypt-vec-diag.test_poke_lvl1 xmul-layers-test_poke_lvl1 biscalar-8x.test_poke_lvl1` completes successfully.
- `ctest --test-dir build -N -R "vec-ec.test_poke_lvl1|poke-encrypt-vec-layout.test_poke_lvl1|poke-encrypt-vec-tail.test_poke_lvl1|poke-encrypt-vec-diag.test_poke_lvl1|xmul-layers-test_poke_lvl1|biscalar-8x.test_poke_lvl1"` lists every target exactly once.
- `ctest --test-dir build -V -R "vec-ec.test_poke_lvl1|poke-encrypt-vec-layout.test_poke_lvl1|poke-encrypt-vec-tail.test_poke_lvl1|biscalar-8x.test_poke_lvl1"` passes cleanly.
- `ctest --test-dir build -V -R "poke-encrypt-vec-diag.test_poke_lvl1|xmul-layers-test_poke_lvl1"` exits successfully and prints the expected explicit diagnostic markers.

### Must Have
- Exact mapping from each vector routine to its scalar/reference oracle.
- An explicit classification of current tests: `trusted differential`, `diagnostic only`, or `smoke only`.
- Deterministic fixtures or fixed seeds for every new test.
- At least one green test that replays the real `poke.c` tail semantics, including final lane-to-ciphertext mapping.
- At least one green test that validates the exact repeated-slot layout used by `vec_biscalar_8x1w` in `poke.c`.
- Separate non-gating diagnostic coverage for known-bad or localization-only paths.

### Must NOT Have (guardrails, AI slop patterns, scope boundaries)
- No production code fixes in `src/ec/ref/poke_ecx/curve.c`, `src/poke/ref/pokex/poke.c`, or any crypto implementation file.
- No expansion to `poke_lvl3`, `poke_lvl5`, INKE, decryption, or KEM coverage.
- No limb-by-limb RADIX-52 vs RADIX-64 comparisons.
- No “no crash” or “manual inspection” acceptance criteria.
- No claiming that `xmul-layers-test.c` proves correctness of the `vxadd` + `vec_biscalar` tail unless a scalar/vector equality oracle is added.

## Verification Strategy
> ZERO HUMAN INTERVENTION — all verification is agent-executed.
- Test decision: tests-after + existing CMake/CTest infrastructure.
- QA policy: Every task includes agent-run command scenarios and explicit pass/fail markers.
- Evidence: `.sisyphus/evidence/task-{N}-{slug}.{ext}`

## Execution Strategy
### Parallel Execution Waves
> Target: 5-8 tasks per wave. <3 per wave (except final) = under-splitting.
> Extract shared dependencies as Wave-1 tasks for max parallelism.

Wave 1: audit matrix, deterministic fixture layer, direct differential hardening, lane-layout green coverage, diagnostic target scaffolding
Wave 2: exact `poke.c` tail replay, CMake hookup, focused verification and post-change coverage confirmation

### Dependency Matrix (full, all tasks)
| Task | Depends On | Blocks |
|------|------------|--------|
| 1 | - | 2, 3, 4, 5, 6, 8 |
| 2 | 1 | 4, 5, 6 |
| 3 | 1 | 7, 8 |
| 4 | 1, 2 | 7, 8 |
| 5 | 1, 2 | 7, 8 |
| 6 | 1, 2 | 7, 8 |
| 7 | 3, 4, 5, 6 | 8 |
| 8 | 1, 3, 4, 5, 6, 7 | F1-F4 |

### Agent Dispatch Summary (wave → task count → categories)
- Wave 1 -> 5 tasks -> `writing`, `quick`, `unspecified-high`
- Wave 2 -> 3 tasks -> `quick`, `unspecified-high`

## TODOs
> Implementation + Test = ONE task. Never separate.
> EVERY task MUST have: Agent Profile + Parallelization + QA Scenarios.

- [x] 1. Build the audit matrix for existing coverage

  **What to do**: Create `src/poke/ref/pokex/test/poke-vector-test-audit.md` and classify `vec-ec.test_poke_lvl1`, `ladder3pt-deep.test_poke_lvl1`, `ladder3pt-compare.test_poke_lvl1`, `biscalar-8x.test_poke_lvl1`, `xmul-layers-test_poke_lvl1`, and `poke-test_poke_lvl1` as `trusted differential`, `diagnostic only`, or `smoke only`. For each target, record: covered routines, oracle source, whether inputs match real `poke.c` semantics, known false-positive/false-negative risks, and the remaining gap after this audit.
  **Must NOT do**: Do not classify any test as `trusted differential` unless it uses a scalar/reference oracle from pristine inputs and checks semantic equality rather than “no crash” or degradation-only signals.

  **Recommended Agent Profile**:
  - Category: `writing` — Reason: this task is an evidence artifact and coverage classification document.
  - Skills: `[]` — no specialized skill needed beyond repo reading.
  - Omitted: [`playwright`] — no browser work involved.

  **Parallelization**: Can Parallel: YES | Wave 1 | Blocks: 2, 3, 4, 5, 6, 8 | Blocked By: none

  **References** (executor has NO interview context — be exhaustive):
  - Pattern: `src/poke/ref/pokex/poke.c:480` — first vector routine in the real encryption chain.
  - Pattern: `src/poke/ref/pokex/poke.c:491` — `vec_3isog` callsite in production.
  - Pattern: `src/poke/ref/pokex/poke.c:501` — `xMUL_4x1x1x2w` callsite in production.
  - Pattern: `src/poke/ref/pokex/poke.c:504` — `vxadd_2x4x1x1w` callsite in production.
  - Pattern: `src/poke/ref/pokex/poke.c:528` — `vec_biscalar_8x1w` callsite in production.
  - Test: `src/ec/ref/poke_lvl1/test/vec-ec-test.c:443` — current five-routine direct differential harness.
  - Test: `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:116` — trustworthy projective-equality comparison pattern.
  - Test: `src/ec/ref/poke_lvl1/test/biscalar-8x-test.c:663` — deterministic/random mixed biscalar test structure to cite.
  - Test: `src/poke/ref/pokex/test/xmul-layers-test.c:752` — protocol-prefix localization harness.
  - Test: `src/poke/ref/pokex/test/xmul-layers-test.c:840` — current pass condition is degradation-signal detection, not full semantic equality.
  - Test: `src/poke/ref/pokex/test/poke-test.c:17` — end-to-end round-trip smoke test only.
  - Test: `src/ec/ref/poke_lvl1/test/vec-3isog-debug-summary.md:35` — prior test-oracle bug caused by duplicate `vec_3isog()` call.

  **Acceptance Criteria** (agent-executable only):
  - [x] `src/poke/ref/pokex/test/poke-vector-test-audit.md` exists and lists all six named targets.
  - [x] Each listed target has exactly one of the three classifications and an explicit reason.
  - [x] The audit file names the missing trusted coverage for the post-`xMUL` `vxadd` + `vec_biscalar` tail.

  **QA Scenarios** (MANDATORY — task incomplete without these):
  ```bash
  Scenario: Audit file contains all required targets
    Tool: Bash
    Steps: grep -E "vec-ec\.test_poke_lvl1|ladder3pt-deep\.test_poke_lvl1|ladder3pt-compare\.test_poke_lvl1|biscalar-8x\.test_poke_lvl1|xmul-layers-test_poke_lvl1|poke-test_poke_lvl1" "src/poke/ref/pokex/test/poke-vector-test-audit.md"
    Expected: all six target names appear in the audit file
    Evidence: .sisyphus/evidence/task-1-audit-matrix.log

  Scenario: Audit file encodes trust classifications
    Tool: Bash
    Steps: grep -E "trusted differential|diagnostic only|smoke only" "src/poke/ref/pokex/test/poke-vector-test-audit.md"
    Expected: the file contains the classification vocabulary and assigns each reviewed target to one class
    Evidence: .sisyphus/evidence/task-1-audit-matrix-classes.log
  ```

  **Commit**: NO | Message: `n/a` | Files: [`src/poke/ref/pokex/test/poke-vector-test-audit.md`]

- [x] 2. Create deterministic legal fixtures and shared oracle helpers

  **What to do**: Add `src/poke/ref/pokex/test/poke-encrypt-vec-fixtures.h` containing one hardcoded legal `poke_lvl1` encryption fixture: `EA`, `PQ2`, `PQxy`, `PQ3`, `beta_scalar`, `omega_scalar`, and `omega_inv_scalar`, all extracted from a single successful legal run and frozen as constants. In the same step, add helper routines shared by the new protocol-level tests for: pristine-copy replay, projective equality, `RADIX-64` <-> `RADIX-52` conversion, scalar tail replay, and exact slot-to-ciphertext mapping checks.
  **Must NOT do**: Do not call `keygen()` or rely on runtime randomness inside the new green tests; those tests must be deterministic and fixture-driven.

  **Recommended Agent Profile**:
  - Category: `unspecified-high` — Reason: crypto-test fixture extraction and oracle design require careful contract matching.
  - Skills: `[]` — existing repo patterns are sufficient.
  - Omitted: [`git-master`] — no git work needed.

  **Parallelization**: Can Parallel: NO | Wave 1 | Blocks: 4, 5, 6 | Blocked By: 1

  **References** (executor has NO interview context — be exhaustive):
  - Pattern: `src/poke/ref/pokex/poke.c:439` — exact input structures initialized before the vector chain.
  - Pattern: `src/poke/ref/pokex/poke.c:483` — `pts` / `pts1` packing for the encryption path.
  - Pattern: `src/poke/ref/pokex/poke.c:507` — first half of the repeated `vec_biscalar` slot layout.
  - Pattern: `src/poke/ref/pokex/poke.c:511` — second half of the repeated `vec_biscalar` slot layout.
  - Pattern: `src/poke/ref/pokex/poke.c:523` — scalar array replication for slots `1..3`.
  - Pattern: `src/poke/ref/pokex/poke.c:525` — scalar array replication for slots `5..7`.
  - Pattern: `src/poke/ref/pokex/poke.c:532` — final `R[0..7]` to ciphertext-field mapping starts here.
  - Pattern: `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:54` — projective equality helper that avoids raw limb comparison.
  - Pattern: `src/ec/ref/poke_lvl1/test/biscalar-8x-test.c:146` — scalar recoding helper structure for deterministic biscalar checks.
  - Pattern: `src/poke/ref/pokex/test/xmul-layers-test.c:606` — legal input reconstruction from protocol objects.

  **Acceptance Criteria** (agent-executable only):
  - [x] `src/poke/ref/pokex/test/poke-encrypt-vec-fixtures.h` exists and contains exactly one named legal fixture block reused by the new protocol-level tests.
  - [x] The fixture helper layer exposes deterministic helpers for projective comparison, pristine replay, and slot-mapping checks.
  - [x] No new green test source introduced later in this plan calls `keygen()` or `randombytes()` directly.

  **QA Scenarios** (MANDATORY — task incomplete without these):
  ```bash
  Scenario: Fixture header exists and is shared
    Tool: Bash
    Steps: grep -E "poke_encrypt_vec_fixture|beta_scalar|omega_scalar|omega_inv_scalar" "src/poke/ref/pokex/test/poke-encrypt-vec-fixtures.h"
    Expected: the header defines the frozen legal fixture and its scalar fields
    Evidence: .sisyphus/evidence/task-2-fixture-header.log

  Scenario: New green tests stay deterministic
    Tool: Bash
    Steps: grep -E "keygen\(|randombytes\(" "src/poke/ref/pokex/test/poke-encrypt-vec-layout-test.c" "src/poke/ref/pokex/test/poke-encrypt-vec-tail-test.c"
    Expected: no matches are returned for either file
    Evidence: .sisyphus/evidence/task-2-fixture-determinism.log
  ```

  **Commit**: NO | Message: `n/a` | Files: [`src/poke/ref/pokex/test/poke-encrypt-vec-fixtures.h`]

- [x] 3. Harden `vec-ec.test_poke_lvl1` into a trustworthy routine-level differential suite

  **What to do**: Update `src/ec/ref/poke_lvl1/test/vec-ec-test.c` so all five comparisons use pristine copies, exact-once scalar/reference oracles, deterministic fixtures or fixed seeds, and projective/canonical comparisons that respect the RADIX mismatch. Remove or demote debug-only logic that can mask correctness, and keep the suite green-track only.
  **Must NOT do**: Do not leave any comparison dependent on reused mutated state, duplicated vector calls, raw cross-radix limb equality, or degradation-only assertions.

  **Recommended Agent Profile**:
  - Category: `unspecified-high` — Reason: this is the highest-risk place for oracle circularity and false positives.
  - Skills: `[]` — local patterns are sufficient.
  - Omitted: [`playwright`] — non-UI work.

  **Parallelization**: Can Parallel: YES | Wave 1 | Blocks: 7, 8 | Blocked By: 1

  **References** (executor has NO interview context — be exhaustive):
  - Test: `src/ec/ref/poke_lvl1/test/vec-ec-test.c:443` — `vec_3isog` comparison entry point.
  - Test: `src/ec/ref/poke_lvl1/test/vec-ec-test.c:548` — `xMUL_4x1x1x2w` comparison.
  - Test: `src/ec/ref/poke_lvl1/test/vec-ec-test.c:652` — `vxadd_2x4x1x1w` comparison.
  - Test: `src/ec/ref/poke_lvl1/test/vec-ec-test.c:716` — `ladder3pt_2x4x1x1w` comparison.
  - Test: `src/ec/ref/poke_lvl1/test/vec-ec-test.c:799` — `vec_biscalar_8x1w` comparison.
  - Test: `src/ec/ref/poke_lvl1/test/vec-ec-test.c:913` — main round loop and summary.
  - Pattern: `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:164` — projective equality condition.
  - Pattern: `src/ec/ref/poke_lvl1/test/vec-3isog-debug-summary.md:35` — concrete evidence of prior duplicate-call oracle corruption.
  - API/Type: `src/ec/ref/poke_ecx/ec.c:137` — scalar `xADD`.
  - API/Type: `src/ec/ref/poke_ecx/ec.c:308` — scalar `xMULv2`.
  - API/Type: `src/ec/ref/poke_ecx/ec.c:340` — scalar `xDBLMUL`.
  - API/Type: `src/ec/ref/poke_ecx/ec.c:630` — scalar `ec_ladder3pt`.
  - API/Type: `src/ec/ref/ecx/isog_chains.c:252` — scalar `ec_eval_three`.

  **Acceptance Criteria** (agent-executable only):
  - [x] `vec-ec-test.c` still compares all five target routines against scalar/reference behavior.
  - [x] The test file contains no duplicate vector call in the same scalar-oracle branch for `vec_3isog`.
  - [x] `ctest --test-dir build -V -R "vec-ec.test_poke_lvl1"` passes.

  **QA Scenarios** (MANDATORY — task incomplete without these):
  ```bash
  Scenario: Direct differential suite passes
    Tool: Bash
    Steps: cmake --build build --target vec-ec.test_poke_lvl1 && ctest --test-dir build -V -R "vec-ec.test_poke_lvl1"
    Expected: build succeeds and ctest reports the target as passed
    Evidence: .sisyphus/evidence/task-3-vec-ec.log

  Scenario: No duplicate vec_3isog oracle bug remains
    Tool: Bash
    Steps: grep -n "vec_3isog\(" "src/ec/ref/poke_lvl1/test/vec-ec-test.c"
    Expected: matches correspond to one callsite inside the `vec_3isog` test body, not duplicated scalar/vector replay in the same branch
    Evidence: .sisyphus/evidence/task-3-vec-3isog-callcount.log
  ```

  **Commit**: NO | Message: `n/a` | Files: [`src/ec/ref/poke_lvl1/test/vec-ec-test.c`]

- [x] 4. Add a green lane-layout test for `vec_biscalar_8x1w`

  **What to do**: Add `src/poke/ref/pokex/test/poke-encrypt-vec-layout-test.c` to validate the exact production slot arrangement used before `vec_biscalar_8x1w`: repeated `X/Y/XmY` lane packing, duplicated `mask_xy_scalar` replication, and the final semantic equality of every lane against scalar `xDBLMUL` replay from pristine inputs. Reuse the shared fixture header from Task 2.
  **Must NOT do**: Do not simplify the test to a generic 8-lane biscalar comparison with unrelated basis points; it must mirror the slot duplication and scalar replication actually used in `poke.c`.

  **Recommended Agent Profile**:
  - Category: `unspecified-high` — Reason: the lane mapping is subtle and easy to validate incorrectly.
  - Skills: `[]` — local code patterns suffice.
  - Omitted: [`git-master`] — no git work needed.

  **Parallelization**: Can Parallel: YES | Wave 1 | Blocks: 7, 8 | Blocked By: 1, 2

  **References** (executor has NO interview context — be exhaustive):
  - Pattern: `src/poke/ref/pokex/poke.c:506` — start of `R/X/Y/XmY` packing for the biscalar tail.
  - Pattern: `src/poke/ref/pokex/poke.c:507` — slots `0..3` packing details.
  - Pattern: `src/poke/ref/pokex/poke.c:511` — slots `4..7` packing details.
  - Pattern: `src/poke/ref/pokex/poke.c:517` — `k[8][7]` / `l[8][7]` arrays allocated for the tail.
  - Pattern: `src/poke/ref/pokex/poke.c:523` — replicated `mask_xy_scalar` into `k[1..3]` and `l[1..3]`.
  - Pattern: `src/poke/ref/pokex/poke.c:525` — replicated `mask_xy_scalar` into `k[5..7]` and `l[5..7]`.
  - Pattern: `src/poke/ref/pokex/poke.c:528` — production `vec_biscalar_8x1w` call.
  - Test: `src/ec/ref/poke_lvl1/test/biscalar-8x-test.c:495` — scalar replay pattern for each lane.
  - Test: `src/ec/ref/poke_lvl1/test/biscalar-8x-test.c:560` — existing focused biscalar harness structure.

  **Acceptance Criteria** (agent-executable only):
  - [x] `poke-encrypt-vec-layout-test.c` exists and constructs the eight biscalar lanes using the exact same slot duplication pattern as `poke.c`.
  - [x] Each of the eight vector lanes is compared against scalar `xDBLMUL` replay from pristine inputs.
  - [x] `ctest --test-dir build -V -R "poke-encrypt-vec-layout.test_poke_lvl1"` passes.

  **QA Scenarios** (MANDATORY — task incomplete without these):
  ```bash
  Scenario: Production slot layout is encoded exactly
    Tool: Bash
    Steps: grep -E "X\[0\].*pts\[0\]|X\[4\].*pts1\[0\]|k\[1 \+ i\]|k\[5 \+ i\]" "src/poke/ref/pokex/test/poke-encrypt-vec-layout-test.c"
    Expected: the test file mirrors the repeated slot layout and scalar replication used in `poke.c`
    Evidence: .sisyphus/evidence/task-4-layout-shape.log

  Scenario: Lane-layout green test passes
    Tool: Bash
    Steps: cmake --build build --target poke-encrypt-vec-layout.test_poke_lvl1 && ctest --test-dir build -V -R "poke-encrypt-vec-layout.test_poke_lvl1"
    Expected: build succeeds and the ctest run passes
    Evidence: .sisyphus/evidence/task-4-layout-test.log
  ```

  **Commit**: NO | Message: `n/a` | Files: [`src/poke/ref/pokex/test/poke-encrypt-vec-layout-test.c`, `src/poke/ref/pokex/test/poke-encrypt-vec-fixtures.h`]

- [x] 5. Add an exact green replay test for the `poke.c` encryption tail

  **What to do**: Add `src/poke/ref/pokex/test/poke-encrypt-vec-tail-test.c` that starts from the frozen legal fixture and replays the exact post-`ladder3pt` / post-`vec_3isog` / post-`xMUL` tail semantics of `poke.c`: run `vxadd_2x4x1x1w`, build the `R/X/Y/XmY` arrays exactly as production does, run `vec_biscalar_8x1w`, convert `R[0..7]` back to `RADIX-64`, and verify the final assignments into `ct->PQ2_B`, `ct->PQxy_B`, `ct->PQ2_AB`, and `EAB_xy` against an independently replayed scalar oracle from pristine copies.
  **Must NOT do**: Do not treat `xmul-layers-test.c` degradation signals as the oracle here; the green tail test must use scalar semantic equality and must validate the final ciphertext-field mapping, not just intermediate non-zero status.

  **Recommended Agent Profile**:
  - Category: `unspecified-high` — Reason: this is the key missing trusted coverage for the real production path.
  - Skills: `[]` — local patterns are enough.
  - Omitted: [`playwright`] — no UI work.

  **Parallelization**: Can Parallel: YES | Wave 2 | Blocks: 7, 8 | Blocked By: 1, 2

  **References** (executor has NO interview context — be exhaustive):
  - Pattern: `src/poke/ref/pokex/poke.c:483` — post-ladder `pts` / `pts1` packing.
  - Pattern: `src/poke/ref/pokex/poke.c:491` — `vec_3isog` on `K1` and `pts`.
  - Pattern: `src/poke/ref/pokex/poke.c:492` — `vec_3isog` on `K2` and `pts1`.
  - Pattern: `src/poke/ref/pokex/poke.c:501` — `xMUL_4x1x1x2w` transition into the tail.
  - Pattern: `src/poke/ref/pokex/poke.c:504` — production `vxadd_2x4x1x1w` call.
  - Pattern: `src/poke/ref/pokex/poke.c:528` — production `vec_biscalar_8x1w` call.
  - Pattern: `src/poke/ref/pokex/poke.c:532` — first ciphertext assignment after vector tail.
  - Pattern: `src/poke/ref/pokex/poke.c:539` — `EAB_xy` extraction from tail outputs.
  - Pattern: `src/poke/ref/pokex/test/xmul-layers-test.c:647` — legal protocol-prefix setup reaching the vector chain.
  - Pattern: `src/poke/ref/pokex/test/xmul-layers-test.c:733` — tail predecessor state after `xMUL_4x1x1x2w`.
  - API/Type: `src/ec/ref/poke_ecx/ec.c:137` — scalar `xADD` for the oracle replay.
  - API/Type: `src/ec/ref/poke_ecx/ec.c:340` — scalar `xDBLMUL` for the oracle replay.

  **Acceptance Criteria** (agent-executable only):
  - [x] `poke-encrypt-vec-tail-test.c` exists and checks final mapped outputs, not just intermediate vectors.
  - [x] The test compares vector tail outputs against scalar replay from pristine copies.
  - [x] `ctest --test-dir build -V -R "poke-encrypt-vec-tail.test_poke_lvl1"` passes.

  **QA Scenarios** (MANDATORY — task incomplete without these):
  ```bash
  Scenario: Tail test validates final ciphertext mapping
    Tool: Bash
    Steps: grep -E "PQ2_B|PQxy_B|PQ2_AB|EAB_xy" "src/poke/ref/pokex/test/poke-encrypt-vec-tail-test.c"
    Expected: the test explicitly checks the production tail outputs and their final destinations
    Evidence: .sisyphus/evidence/task-5-tail-mapping.log

  Scenario: Tail green test passes
    Tool: Bash
    Steps: cmake --build build --target poke-encrypt-vec-tail.test_poke_lvl1 && ctest --test-dir build -V -R "poke-encrypt-vec-tail.test_poke_lvl1"
    Expected: build succeeds and the ctest run passes
    Evidence: .sisyphus/evidence/task-5-tail-test.log
  ```

  **Commit**: NO | Message: `n/a` | Files: [`src/poke/ref/pokex/test/poke-encrypt-vec-tail-test.c`, `src/poke/ref/pokex/test/poke-encrypt-vec-fixtures.h`]

- [x] 6. Add an explicit diagnostic regression target for known-bad/localization-only coverage

  **What to do**: Add `src/poke/ref/pokex/test/poke-encrypt-vec-diag-test.c` by extracting the localization-only pieces that are currently implicit in `xmul-layers-test.c`, especially the degradation checks around protocol-prefix setup and the known-bad areas documented in the debug summaries. The new diagnostic target must exit successfully only when it prints `DIAGNOSTIC_PASS: KNOWN_REGRESSION_DETECTED` for the intended signal; if the signal is absent, it must fail.
  **Must NOT do**: Do not register this target as part of the default green correctness regex and do not let it substitute for scalar/vector equality coverage.

  **Recommended Agent Profile**:
  - Category: `quick` — Reason: this is mostly extraction/renaming plus explicit marker semantics once the scope is fixed.
  - Skills: `[]` — no extra skills needed.
  - Omitted: [`git-master`] — no git work needed.

  **Parallelization**: Can Parallel: YES | Wave 1 | Blocks: 7, 8 | Blocked By: 1, 2

  **References** (executor has NO interview context — be exhaustive):
  - Test: `src/poke/ref/pokex/test/xmul-layers-test.c:752` — current layer-4 localization entry point.
  - Test: `src/poke/ref/pokex/test/xmul-layers-test.c:799` — current diagnostic print structure.
  - Test: `src/poke/ref/pokex/test/xmul-layers-test.c:840` — current degradation-signal pass condition.
  - Test: `src/poke/ref/pokex/test/xmul-layers-test.c:852` — current layer-4 summary line.
  - Test: `src/ec/ref/poke_lvl1/test/ladder3pt-debug-summary.md:89` — known vector arithmetic issue that justifies diagnostic isolation.
  - Test: `src/ec/ref/poke_lvl1/test/ladder3pt-debug-summary.md:157` — prior failure status examples for xMUL/ladder/biscalar/vec_3isog.

  **Acceptance Criteria** (agent-executable only):
  - [x] `poke-encrypt-vec-diag-test.c` exists and emits `DIAGNOSTIC_PASS: KNOWN_REGRESSION_DETECTED` on the intended known-regression/localization path.
  - [x] The diagnostic target is not included in the default green correctness regex used by the new verification commands.
  - [x] `ctest --test-dir build -V -R "poke-encrypt-vec-diag.test_poke_lvl1"` exits successfully and contains the explicit marker.

  **QA Scenarios** (MANDATORY — task incomplete without these):
  ```bash
  Scenario: Diagnostic marker is explicit
    Tool: Bash
    Steps: grep -n "DIAGNOSTIC_PASS: KNOWN_REGRESSION_DETECTED" "src/poke/ref/pokex/test/poke-encrypt-vec-diag-test.c"
    Expected: the source contains the exact marker string used by verification
    Evidence: .sisyphus/evidence/task-6-diag-marker-source.log

  Scenario: Diagnostic target runs successfully and reports the marker
    Tool: Bash
    Steps: cmake --build build --target poke-encrypt-vec-diag.test_poke_lvl1 && ctest --test-dir build -V -R "poke-encrypt-vec-diag.test_poke_lvl1"
    Expected: build succeeds, ctest exits 0, and output includes `DIAGNOSTIC_PASS: KNOWN_REGRESSION_DETECTED`
    Evidence: .sisyphus/evidence/task-6-diag-test.log
  ```

  **Commit**: NO | Message: `n/a` | Files: [`src/poke/ref/pokex/test/poke-encrypt-vec-diag-test.c`]

- [x] 7. Register the new protocol-level tests in CMake with CI-safe names

  **What to do**: Update `src/poke/ref/poke_lvl1/test/CMakeLists.txt` to build and register `poke-encrypt-vec-layout.test_${SVARIANT_LOWER}`, `poke-encrypt-vec-tail.test_${SVARIANT_LOWER}`, and `poke-encrypt-vec-diag.test_${SVARIANT_LOWER}` from `src/poke/ref/pokex/test/`. Match the include directories, link libraries, and AVX-512 flags already used by `xmul-layers-test_${SVARIANT_LOWER}`. Keep the diagnostic target registered, but outside any green-only verification regex documented in the audit file and plan.
  **Must NOT do**: Do not register the diagnostic target under a name that collides with existing green tests and do not omit AVX-512 flags or required EC/GF/GMP link dependencies.

  **Recommended Agent Profile**:
  - Category: `quick` — Reason: this is a bounded CMake registration update following an existing template.
  - Skills: `[]` — no extra skills required.
  - Omitted: [`playwright`] — non-UI work.

  **Parallelization**: Can Parallel: NO | Wave 2 | Blocks: 8 | Blocked By: 3, 4, 5, 6

  **References** (executor has NO interview context — be exhaustive):
  - Pattern: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:9` — existing `xmul-layers-test_${SVARIANT_LOWER}` executable registration.
  - Pattern: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:25` — link-library pattern for protocol-layer vector tests.
  - Pattern: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:39` — AVX-512 compile options for protocol-layer vector tests.
  - Pattern: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:46` — existing `poke-test_${SVARIANT_LOWER}` registration.
  - Pattern: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:48` — existing `xmul-layers-test_${SVARIANT_LOWER}` registration.
  - Pattern: `src/ec/ref/poke_lvl1/test/CMakeLists.txt:121` — dotted ctest naming style for EC vector tests.
  - Pattern: `src/ec/ref/poke_lvl1/test/CMakeLists.txt:157` — current `biscalar-8x.test_${SVARIANT_LOWER}` registration.

  **Acceptance Criteria** (agent-executable only):
  - [x] The three new targets are buildable under `poke_lvl1` and appear exactly once in `ctest -N` output.
  - [x] The layout and tail tests use dotted green-test names; the diagnostic target has its own dotted name and remains independently callable.
  - [x] The CMake file reuses the same dependency and AVX-512 pattern as `xmul-layers-test_${SVARIANT_LOWER}`.

  **QA Scenarios** (MANDATORY — task incomplete without these):
  ```bash
  Scenario: New targets are registered exactly once
    Tool: Bash
    Steps: ctest --test-dir build -N -R "poke-encrypt-vec-layout.test_poke_lvl1|poke-encrypt-vec-tail.test_poke_lvl1|poke-encrypt-vec-diag.test_poke_lvl1"
    Expected: each of the three names appears exactly once in the listing
    Evidence: .sisyphus/evidence/task-7-ctest-list.log

  Scenario: New targets are buildable from CMake
    Tool: Bash
    Steps: cmake --build build --target poke-encrypt-vec-layout.test_poke_lvl1 poke-encrypt-vec-tail.test_poke_lvl1 poke-encrypt-vec-diag.test_poke_lvl1
    Expected: the build completes successfully for all three targets
    Evidence: .sisyphus/evidence/task-7-build.log
  ```

  **Commit**: NO | Message: `n/a` | Files: [`src/poke/ref/poke_lvl1/test/CMakeLists.txt`]

- [x] 8. Run focused verification and refresh the audit matrix to post-change status

  **What to do**: Build the focused target set, run green and diagnostic `ctest` commands separately, archive logs in `.sisyphus/evidence/`, and then update `src/poke/ref/pokex/test/poke-vector-test-audit.md` with post-change status for every audited test. The final audit matrix must show which routines now have trusted coverage, which targets remain diagnostic-only, and why `poke-test_poke_lvl1` remains smoke-only even after the new work.
  **Must NOT do**: Do not collapse green and diagnostic results into a single ambiguous summary, and do not mark `poke-test_poke_lvl1` or `xmul-layers-test_poke_lvl1` as trusted differential unless their semantics actually changed to scalar/vector equality coverage.

  **Recommended Agent Profile**:
  - Category: `unspecified-high` — Reason: this task is the final evidence gate and coverage-truth check.
  - Skills: `[]` — local tools are sufficient.
  - Omitted: [`git-master`] — no git work needed.

  **Parallelization**: Can Parallel: NO | Wave 2 | Blocks: F1, F2, F3, F4 | Blocked By: 1, 3, 4, 5, 6, 7

  **References** (executor has NO interview context — be exhaustive):
  - Pattern: `src/poke/ref/pokex/test/poke-vector-test-audit.md` — audit matrix created in Task 1 and finalized here.
  - Test: `src/poke/ref/pokex/test/poke-test.c:25` — why protocol round-trip remains smoke-only.
  - Test: `src/poke/ref/pokex/test/xmul-layers-test.c:852` — why localization remains diagnostic-only unless oracle semantics change.
  - Test: `src/ec/ref/poke_lvl1/test/vec-ec-test.c:926` — routine-level summary output to reference in the final matrix.

  **Acceptance Criteria** (agent-executable only):
  - [x] Focused green commands pass and diagnostic commands emit the expected marker.
  - [x] `.sisyphus/evidence/` contains logs for the green suite, diagnostic suite, and `ctest -N` registration checks.
  - [x] `src/poke/ref/pokex/test/poke-vector-test-audit.md` is updated to post-change status and still classifies every audited target explicitly.

  **QA Scenarios** (MANDATORY — task incomplete without these):
  ```bash
  Scenario: Green verification passes
    Tool: Bash
    Steps: ctest --test-dir build -V -R "vec-ec.test_poke_lvl1|poke-encrypt-vec-layout.test_poke_lvl1|poke-encrypt-vec-tail.test_poke_lvl1|biscalar-8x.test_poke_lvl1"
    Expected: all listed green tests pass
    Evidence: .sisyphus/evidence/task-8-green-suite.log

  Scenario: Diagnostic verification is explicit and non-gating
    Tool: Bash
    Steps: ctest --test-dir build -V -R "poke-encrypt-vec-diag.test_poke_lvl1|xmul-layers-test_poke_lvl1"
    Expected: command exits successfully and the new diagnostic target emits `DIAGNOSTIC_PASS: KNOWN_REGRESSION_DETECTED`
    Evidence: .sisyphus/evidence/task-8-diagnostic-suite.log
  ```

  **Commit**: NO | Message: `n/a` | Files: [`.sisyphus/evidence/`, `src/poke/ref/pokex/test/poke-vector-test-audit.md`]

## Final Verification Wave (4 parallel agents, ALL must APPROVE)
- [x] F1. Plan Compliance Audit — oracle
- [x] F2. Code Quality Review — unspecified-high
- [x] F3. Real Manual QA — unspecified-high
- [x] F4. Scope Fidelity Check — deep

## Commit Strategy
- Do not create commits automatically.
- If the user later requests a commit, use one commit after all green tests and diagnostic marker checks pass.
- Recommended commit message if requested: `test(poke-lvl1): strengthen vector encryption coverage`

## Success Criteria
- The repository contains an explicit audit artifact classifying all existing relevant tests and their trust level.
- Green differential tests now cover both the exact `vec_biscalar` lane layout and the exact `poke.c` encryption tail.
- Diagnostic-only tests are separated from green correctness tests and emit explicit markers.
- Focused `ctest` runs prove registration, green execution, and diagnostic execution without manual interpretation.
