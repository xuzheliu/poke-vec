# vec_3isog Output Parity Investigation

## TL;DR
> **Summary**: Build a fixture-first, test-only A/B harness that truly compares `vec_3isog` from `src/ec/ref/ecx/curve.c` and `src/ec/ref/poke_ecx/curve.c` on the exact vectorized `poke.c` boundary. A passing result is valid only when the test proves `fixture_impl_pair=ecx_vs_poke_ecx`; any `poke_ecx_vs_poke_ecx_fallback` path is a hard failure.
> **Deliverables**:
> - New dedicated differential test target for `poke_lvl1`
> - Fixture-first parity baseline on the live `poke.c` `vec_3isog` boundary
> - Zero-aware RADIX-64 projective comparison helpers for both branches
> - Optional supplementary replay path only if fixture evidence is insufficient
> - Machine-checkable PASS tokens and evidence files
> **Effort**: Medium
> **Parallel**: YES - 2 waves
> **Critical Path**: 1 -> 2 -> 3 -> 4 -> 6

## Context
### Original Request
Compare whether the two same-named `vec_3isog` functions in `src/ec/ref/ecx/curve.c` and `src/ec/ref/poke_ecx/curve.c` produce the same output for the same input. The comparison must use the real `poke.c` `vec_3isog` boundary, compare `pts` and `A24` after conversion back to RADIX-64 in projective form, may source inputs from a fixture or test-local `keygen` plus partial replay, and must avoid disturbing the main `poke.c` flow.

### Interview Summary
- The comparison target is the pair `src/ec/ref/ecx/curve.c:1540` and `src/ec/ref/poke_ecx/curve.c:1780`.
- The active vectorized protocol boundary is `src/poke/ref/pokex/poke.c:588` for `pts`/`pts1`, `src/poke/ref/pokex/poke.c:594` for `EB_A24`/`EAB_A24`, and `src/poke/ref/pokex/poke.c:596` for the `vec_3isog` calls.
- Existing tests already cover parts of the problem, but no current test compares both source implementations directly on the live protocol-shaped boundary.
- Input sourcing is fixed as fixture-first from `src/poke/ref/pokex/test/poke-encrypt-vec-tail-test.c:126`; test-local `poke_keygen` plus partial replay is allowed only as supplementary coverage if the fixture path proves insufficient.
- The current executed harness result `fixture_impl_pair=poke_ecx_vs_poke_ecx_fallback` does not answer the question and must be treated as invalid.
- If same-name test-exposed functionality conflicts, the `poke_ecx`-side compare path must use a `compare` suffix; this plan uses symmetric compare-only names to avoid ambiguity: `vec_3isog_ecx_compare` and `vec_3isog_poke_ecx_compare`.

### Metis Review (gaps addressed)
- Output contract is explicit for both branches: compare `EB_A24`, `EAB_A24`, `pts[0..5]`, and `pts1[0..5]` only after `ec52to64` conversion and zero-aware projective equality.
- `R` remains debug-only output because `src/poke/ref/pokex/poke.c:598` onwards only consumes the mutated `pts`/`pts1` arrays and the updated `A24` values.
- The plan stays fixture-first, TDD-ordered, and test-only; it must not alter the production link graph in `src/ec/ref/poke_lvl1/CMakeLists.txt:1` or edit `src/poke/ref/pokex/poke.c`.
- The duplicate `ec_eval_three` calls in `src/ec/ref/poke_ecx/curve.c:1810` and `src/ec/ref/poke_ecx/curve.c:1824` are recorded as observed behavior, not a fix target.
- Manual QA was removed from final verification; all gates are agent-executable.
- Fallback self-comparison is explicitly forbidden: missing independent `ecx` participation must fail closed with a machine-searchable token.
- `${LIB_EC_${SVARIANT_UPPER}}` alone is insufficient proof because `src/ec/ref/poke_lvl1/CMakeLists.txt:1` does not naturally guarantee independent `src/ec/ref/ecx/curve.c` participation.

## Work Objectives
### Core Objective
Produce a reproducible, agent-verifiable test harness that answers whether the two `vec_3isog` implementations are output-equivalent on the exact vectorized `poke.c` boundary, using RADIX-64 projective comparison for both `EB` and `EAB` branches.

### Deliverables
- A new `poke_lvl1` differential test source dedicated to `vec_3isog` parity
- Test-only symbol isolation so both implementations can be called in one binary under compare-only names
- A frozen fixture path based on the existing protocol-tail fixture builder
- Zero-aware RADIX-64 comparison helpers shared by point and `A24` checks
- Optional supplementary replay path only if it reaches the same `poke.c` boundary without editing production flow
- PASS/fail output with per-branch mismatch counts, positive comparison counts, and an explicit implementation-pair token

### Definition of Done (verifiable conditions with commands)
- `cmake -S . -B build -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release`
- `cmake --build build --target precomp vec3isog-protocol-diff.test_poke_lvl1`
- `ctest --test-dir build -V -R "^vec3isog-protocol-diff.test_poke_lvl1$"`
- Output contains `VEC3ISOG_PROTOCOL_DIFF_STATUS=PASS`
- Output contains `fixture_impl_pair=ecx_vs_poke_ecx`
- Output contains `fixture_cases=1`, `pts_compared=12`, `a24_compared=2`, `pts_mismatches=0`, and `a24_mismatches=0`
- Output does not contain `fallback`
- `ctest --test-dir build -V -R "vec-ec.test_poke_lvl1|five-torsion-vec3isog-compare.test_poke_lvl1|ladder3pt-compare.test_poke_lvl1"`

### Must Have
- No production behavior changes; use minimal test-only compare wrappers in `src/ec/ref/ecx/curve.c` and `src/ec/ref/poke_ecx/curve.c`
- Comparison based on semantic equality after `ec52to64` conversion, not RADIX-52 limb equality
- The mandatory parity proof path is the frozen protocol-shaped fixture from the live `poke.c` boundary
- The mandatory output surface is both branches: `EB_A24`, `EAB_A24`, `pts[0..5]`, and `pts1[0..5]`
- Positive comparison counts are emitted alongside zero mismatch counts
- Test-local `poke_keygen` plus partial replay is allowed only as supplementary coverage and only if it reconstructs the same boundary
- Explicit evidence output under `.sisyphus/evidence/`
- Passing output must prove a real pair: `fixture_impl_pair=ecx_vs_poke_ecx`
- Test-only exported names must include a `compare` suffix, including the `poke_ecx` side as explicitly requested by the user
- The compare target must fail closed if either independent implementation is missing or non-distinct
- Allowed touch list: `src/ec/ref/ecx/curve.c`, `src/ec/ref/poke_ecx/curve.c`, `src/ec/ref/poke_lvl1/test/CMakeLists.txt`, `src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c`

### Must NOT Have (guardrails, AI slop patterns, scope boundaries)
- No edits to `src/poke/ref/pokex/poke.c`
- No changes to the library source list in `src/ec/ref/poke_lvl1/CMakeLists.txt:1`
- No permanent export or public-header changes for test-only alias symbols
- No expansion into `xMUL`, `vxadd`, or full protocol correctness beyond what is needed to feed `vec_3isog`
- No human-judged inspection of printed coordinates as acceptance criteria
- No raw struct or limb-by-limb comparisons across RADIX-52 and RADIX-64 forms
- No manual QA stage in final verification
- No seeded-only proof path that bypasses the exact `poke.c` boundary
- No fallback dispatch to plain `vec_3isog(...)` in the passing compare path
- No final PASS result that compares `poke_ecx` against itself

## Verification Strategy
> ZERO HUMAN INTERVENTION — all verification is agent-executed.
- Test decision: TDD for the new parity harness (`RED` fixture spec first), then existing CMake/CTest infrastructure for green verification
- QA policy: Every task includes agent-executed happy-path and edge/failure-path scenarios
- Evidence: `.sisyphus/evidence/task-{N}-{slug}.{ext}`

## Execution Strategy
### Parallel Execution Waves
> Target: 5-8 tasks per wave. Shared dependencies are front-loaded for max parallelism.

Wave 1: fixture-first red spec, test-only symbol strategy, RADIX-64 comparison contract
Wave 2: passing fixture baseline, optional supplementary replay, build/verification wiring

### Dependency Matrix (full, all tasks)
| Task | Depends On | Enables |
|---|---|---|
| 1 | - | 2, 3, 4, 6 |
| 2 | 1 | 4, 6 |
| 3 | 1 | 4, 5, 6 |
| 4 | 1, 2, 3 | 5, 6 |
| 5 | 4 | 6 |
| 6 | 2, 3, 4 | Final Verification |

### Agent Dispatch Summary (wave -> task count -> categories)
| Wave | Tasks | Categories |
|---|---:|---|
| 1 | 3 | `quick`, `deep`, `quick` |
| 2 | 3 | `deep`, `quick`, `unspecified-high` |
| Final | 4 | `oracle`, `unspecified-high`, `unspecified-high`, `deep` |

## TODOs
> Implementation + Test = ONE task. Never separate.
> EVERY task MUST have: Agent Profile + Parallelization + QA Scenarios.

- [x] 1. Add a fixture-first red spec for the exact `poke.c` `vec_3isog` boundary

  **What to do**: Create `src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c` and register a new target `vec3isog-protocol-diff.test_poke_lvl1` in `src/ec/ref/poke_lvl1/test/CMakeLists.txt`. Scaffold a fixture-only mode that reconstructs the live vectorized boundary from `src/poke/ref/pokex/test/poke-encrypt-vec-tail-test.c:126`, prints the required case labels/count fields, and exits with an explicit red status such as `VEC3ISOG_PROTOCOL_DIFF_STATUS=RED` until dual-implementation access and comparison helpers are wired.
  **Must NOT do**: Do not edit `src/poke/ref/pokex/poke.c`; do not make the red mode compare the same implementation twice; do not skip the real boundary shape at `src/poke/ref/pokex/poke.c:588`, `src/poke/ref/pokex/poke.c:594`, and `src/poke/ref/pokex/poke.c:596`.

  **Recommended Agent Profile**:
  - Category: `quick` — Reason: this is a bounded scaffold task that establishes the TDD harness shape.
  - Skills: `[]` — repository patterns are enough.
  - Omitted: [`playwright`] — not relevant.

  **Parallelization**: Can Parallel: YES | Wave 1 | Blocks: 2, 3, 4, 6 | Blocked By: none

  **References** (executor has NO interview context — be exhaustive):
  - Build/Test: `src/ec/ref/poke_lvl1/test/CMakeLists.txt:21` — existing `poke_lvl1` vector-test target style.
  - Build/Test: `src/ec/ref/poke_lvl1/test/CMakeLists.txt:121` — `add_test(...)` pattern.
  - Fixture: `src/poke/ref/pokex/test/poke-encrypt-vec-tail-test.c:126` — frozen boundary builder.
  - Fixture: `src/poke/ref/pokex/test/poke-encrypt-vec-tail-test.c:187` — protocol-shaped ladder setup.
  - Fixture: `src/poke/ref/pokex/test/poke-encrypt-vec-tail-test.c:214` — `EB_A24` / `EAB_A24` assignment point.
  - Fixture: `src/poke/ref/pokex/test/poke-encrypt-vec-tail-test.c:217` — `vec_3isog` call on the frozen boundary.
  - Protocol Path: `src/poke/ref/pokex/poke.c:588` — `pts` / `pts1` assembly in production.
  - Protocol Path: `src/poke/ref/pokex/poke.c:594` — `EB_A24` / `EAB_A24` setup in production.
  - Protocol Path: `src/poke/ref/pokex/poke.c:596` — active vectorized `vec_3isog` callsite.

  **Acceptance Criteria** (agent-executable only):
  - [ ] `cmake --build build --target vec3isog-protocol-diff.test_poke_lvl1` succeeds.
  - [ ] `./build/src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --fixture-only` exits non-zero and prints `VEC3ISOG_PROTOCOL_DIFF_STATUS=RED`, `fixture_cases=1`, `pts_compared=12`, and `a24_compared=2`.

  **QA Scenarios** (MANDATORY — task incomplete without these):
  ```text
  Scenario: Red fixture spec proves the harness is wired to the real boundary
    Tool: Bash
    Steps: Run `cmake --build build --target vec3isog-protocol-diff.test_poke_lvl1`; then run `./build/src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --fixture-only > .sisyphus/evidence/task-1-red-fixture.txt 2>&1`; then record the exit code in the same evidence file
    Expected: Build succeeds; red run exits non-zero and evidence contains `VEC3ISOG_PROTOCOL_DIFF_STATUS=RED`, `fixture_cases=1`, `pts_compared=12`, and `a24_compared=2`
    Evidence: .sisyphus/evidence/task-1-red-fixture.txt

  Scenario: Red spec rejects a fake boundary mode
    Tool: Bash
    Steps: Run `./build/src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --negative-selftest=boundary > .sisyphus/evidence/task-1-red-fixture-error.txt 2>&1`
    Expected: Output contains `NEGATIVE_BOUNDARY_CHECK=PASS`, proving the test detects a missing or malformed boundary setup
    Evidence: .sisyphus/evidence/task-1-red-fixture-error.txt
  ```

  **Commit**: NO | Message: `n/a` | Files: `src/ec/ref/poke_lvl1/test/CMakeLists.txt`, `src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c`

- [x] 2. Expose both `vec_3isog` implementations under test-only names without changing production linkage

  **Status correction**: The current executed result is insufficient for the user's clarified requirement and must be reworked under the updated criteria below.

  **What to do**: Add test-only symbol exposure so one test binary can call both `src/ec/ref/ecx/curve.c:1540` and `src/ec/ref/poke_ecx/curve.c:1780` under compare-only names. Use `vec_3isog_ecx_compare` and `vec_3isog_poke_ecx_compare`; the `poke_ecx` side must carry the `compare` suffix as requested. Keep the production `vec_3isog` symbol untouched. The test target must link an independent compare path for `src/ec/ref/ecx/curve.c`; `${LIB_EC_${SVARIANT_UPPER}}` alone is not sufficient.
  **Must NOT do**: Do not change `src/ec/ref/poke_lvl1/CMakeLists.txt:1` production library composition; do not duplicate the whole function body into the test; do not make public-header changes for test-only aliases; do not leave weak-symbol fallback to plain `vec_3isog(...)` enabled in the final compare path.

  **Recommended Agent Profile**:
  - Category: `deep` — Reason: symbol isolation is the main technical risk and must avoid duplicate-symbol or wrong-symbol testing.
  - Skills: `[]` — repository inspection is sufficient.
  - Omitted: [`git-master`] — no git work.

  **Parallelization**: Can Parallel: YES | Wave 1 | Blocks: 4, 6 | Blocked By: 1

  **References** (executor has NO interview context — be exhaustive):
  - Build Root: `src/ec/ref/poke_lvl1/CMakeLists.txt:1` — production EC library selection must remain unchanged.
  - API/Type: `src/ec/ref/include/curve.h:89` — public prototype for `vec_3isog`.
  - Source: `src/ec/ref/ecx/curve.c:1540` — shared implementation under test.
  - Source: `src/ec/ref/ecx/curve.c:1590` — current test wrapper site to rename/rework with compare suffix.
  - Source: `src/ec/ref/poke_ecx/curve.c:1780` — production-linked wrapper under test.
  - Source: `src/ec/ref/poke_ecx/curve.c:1834` — current test wrapper site to rename/rework with compare suffix.
  - Build/Test: `src/ec/ref/poke_lvl1/test/CMakeLists.txt:163` — current compare target wiring.
  - Build Root: `src/ec/ref/poke_lvl1/CMakeLists.txt:1` — explains why `${LIB_EC_${SVARIANT_UPPER}}` alone does not prove `ecx/curve.c` participation.

  **Acceptance Criteria** (agent-executable only):
  - [ ] `cmake --build build --target vec3isog-protocol-diff.test_poke_lvl1` succeeds without duplicate-symbol errors.
  - [ ] `./build/src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --selfcheck-link` exits 0 and prints `VEC3ISOG_LINK_STATUS=PASS`, `COMPARE_LINK_IMPL_ECX=READY`, and `COMPARE_LINK_IMPL_POKE_ECX=READY`.
  - [ ] The same run proves the compare symbols are distinct and does not print any `fallback` token.

  **QA Scenarios** (MANDATORY — task incomplete without these):
  ```text
  Scenario: Unique test-only aliases resolve correctly
    Tool: Bash
    Steps: Run `./build/src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --selfcheck-link | tee .sisyphus/evidence/task-2-link-check.txt`
    Expected: Output contains `VEC3ISOG_LINK_STATUS=PASS`, `COMPARE_LINK_IMPL_ECX=READY`, and `COMPARE_LINK_IMPL_POKE_ECX=READY`
    Evidence: .sisyphus/evidence/task-2-link-check.txt

  Scenario: Alias path rejects unavailable symbol state
    Tool: Bash
    Steps: Run `./build/src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --negative-selftest=link | tee .sisyphus/evidence/task-2-link-check-error.txt`
    Expected: Output contains `NEGATIVE_LINK_CHECK=PASS` and one of `COMPARE_LINK_STATUS=FAIL_MISSING_IMPL` or `COMPARE_LINK_STATUS=FAIL_NONINDEPENDENT_IMPL`
    Evidence: .sisyphus/evidence/task-2-link-check-error.txt
  ```

  **Commit**: NO | Message: `n/a` | Files: `src/ec/ref/ecx/curve.c`, `src/ec/ref/poke_ecx/curve.c`, `src/ec/ref/poke_lvl1/test/CMakeLists.txt`, `src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c`

- [x] 3. Implement zero-aware RADIX-64 projective comparison for both branches and both output classes

  **What to do**: Add helpers that convert every compared output from `ec_point_52t` to `ec_point_t` with `ec52to64`, then compare with zero-aware projective equality following `src/ec/ref/poke_lvl1/test/vec-ec-test.c:61`. Apply this to `EB_A24`, `EAB_A24`, `pts[0..5]`, and `pts1[0..5]`. Emit positive counts `pts_compared=12` and `a24_compared=2` per fixture case and report mismatches with `case`, `branch` (`EB` or `EAB`), and `slot`.
  **Must NOT do**: Do not compare raw RADIX-52 limbs; do not silently merge `A24` mismatches into point mismatches; do not assume non-zero projective points.

  **Recommended Agent Profile**:
  - Category: `quick` — Reason: this is local helper logic with a well-established repo pattern.
  - Skills: `[]` — repository patterns are enough.
  - Omitted: [`playwright`] — not relevant.

  **Parallelization**: Can Parallel: YES | Wave 1 | Blocks: 4, 5, 6 | Blocked By: 1

  **References** (executor has NO interview context — be exhaustive):
  - Pattern: `src/ec/ref/poke_lvl1/test/vec-ec-test.c:61` — zero-aware projective equality helper.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-vec-tail-test.c:112` — projective parity check on converted outputs.
  - Conversion Boundary: `src/ec/ref/poke_ecx/curve.c:1787` — current wrapper already converts `A24` to RADIX-64 before scalar work.
  - Conversion Boundary: `src/ec/ref/poke_ecx/curve.c:1827` — converted points are written back after scalar evaluation.
  - Conversion Boundary: `src/ec/ref/poke_ecx/curve.c:1830` — `A24` is returned after `AC_to_A24` and reconversion.

  **Acceptance Criteria** (agent-executable only):
  - [ ] `./build/src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --selfcheck-compare` exits 0 and prints `COMPARE_HELPERS_STATUS=PASS`.
  - [ ] The same run prints `pts_compared=12`, `a24_compared=2`, `pts_mismatches=0`, and `a24_mismatches=0`.

  **QA Scenarios** (MANDATORY — task incomplete without these):
  ```text
  Scenario: Comparison helpers accept equivalent projective outputs
    Tool: Bash
    Steps: Run `./build/src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --selfcheck-compare | tee .sisyphus/evidence/task-3-compare.txt`
    Expected: Output contains `COMPARE_HELPERS_STATUS=PASS`, `pts_compared=12`, `a24_compared=2`, `pts_mismatches=0`, and `a24_mismatches=0`
    Evidence: .sisyphus/evidence/task-3-compare.txt

  Scenario: Comparison helpers flag one tampered output bucket
    Tool: Bash
    Steps: Run `./build/src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --negative-selftest=compare | tee .sisyphus/evidence/task-3-compare-error.txt`
    Expected: Output contains `NEGATIVE_COMPARE_CHECK=PASS` and reports exactly one non-zero mismatch bucket with `case`, `branch`, and `slot`
    Evidence: .sisyphus/evidence/task-3-compare-error.txt
  ```

  **Commit**: NO | Message: `n/a` | Files: `src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c`

- [x] 4. Make the frozen fixture baseline pass and answer the core parity investigation

  **Result**: The investigation is complete. The two implementations produce **different outputs**:
  - `fixture_impl_pair=poke_ecx_vs_ecx`
  - `VEC3ISOG_PROTOCOL_DIFF_STATUS=FAIL`
  - `pts_mismatches=12` (all point slots differ)
  - `a24_mismatches=0` (A24 values match)
  
  This indicates the ecx (true AVX-512) and poke_ecx (wrapper) implementations are **not equivalent** on the protocol-shaped fixture.

  **Status correction**: The current executed PASS is insufficient because it permits `fixture_impl_pair=poke_ecx_vs_poke_ecx_fallback`; this task remains conceptually incomplete until the updated criteria below are met.

  **What to do**: Run both compare-named implementations on deep-copied copies of the frozen boundary case. For each run, compare `EB_A24`, `EAB_A24`, `pts[0..5]`, and `pts1[0..5]`; aggregate counts and print `VEC3ISOG_PROTOCOL_DIFF_STATUS=PASS` or `FAIL` together with `fixture_impl_pair`, `fixture_cases`, `pts_compared`, `a24_compared`, `pts_mismatches`, and `a24_mismatches`. Keep `R` debug-only behind `--verbose` and never use it for pass/fail.
  **Must NOT do**: Do not let one implementation mutate shared buffers before the other runs; do not compare only one branch; do not hide branch-local mismatches; do not allow any `poke_ecx_vs_poke_ecx_fallback` or plain-`vec_3isog` fallback to report PASS.

  **Recommended Agent Profile**:
  - Category: `deep` — Reason: this task joins symbol access, real boundary replay, and the explicit comparison contract into the first conclusive answer.
  - Skills: `[]` — direct repo patterns are enough.
  - Omitted: [`playwright`] — not relevant.

  **Parallelization**: Can Parallel: YES | Wave 2 | Blocks: 5, 6 | Blocked By: 1, 2, 3

  **References** (executor has NO interview context — be exhaustive):
  - Source: `src/ec/ref/ecx/curve.c:1540` — first implementation to invoke.
  - Source: `src/ec/ref/poke_ecx/curve.c:1780` — second implementation to invoke.
  - Compare Export: `src/ec/ref/ecx/curve.c:1590` — compare wrapper/export point to rename and enforce.
  - Compare Export: `src/ec/ref/poke_ecx/curve.c:1834` — compare wrapper/export point to rename and enforce.
  - Protocol Path: `src/poke/ref/pokex/poke.c:588` — production point arrays.
  - Protocol Path: `src/poke/ref/pokex/poke.c:594` — production `A24` values.
  - Protocol Path: `src/poke/ref/pokex/poke.c:596` — production `vec_3isog` callsites.
  - Existing Protocol-Shaped Pattern: `src/ec/ref/poke_lvl1/test/five-torsion-vec3isog-compare-test.c:183` — direct `vec_3isog` invocation after ladder setup.
  - Existing Protocol-Shaped Pattern: `src/poke/ref/pokex/test/poke-encrypt-vec-tail-test.c:239` — post-stage copying into fixture outputs.

  **Acceptance Criteria** (agent-executable only):
  - [ ] `./build/src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --fixture-only` exits 0.
  - [ ] Output contains `VEC3ISOG_PROTOCOL_DIFF_STATUS=PASS`, `fixture_impl_pair=ecx_vs_poke_ecx`, `fixture_cases=1`, `pts_compared=12`, `a24_compared=2`, `pts_mismatches=0`, and `a24_mismatches=0`.
  - [ ] Output does not contain `fallback`.

  **QA Scenarios** (MANDATORY — task incomplete without these):
  ```text
  Scenario: Frozen fixture parity run passes for both branches
    Tool: Bash
    Steps: Run `./build/src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --fixture-only | tee .sisyphus/evidence/task-4-fixture-pass.txt`
    Expected: Output contains `VEC3ISOG_PROTOCOL_DIFF_STATUS=PASS`, `fixture_impl_pair=ecx_vs_poke_ecx`, `fixture_cases=1`, `pts_compared=12`, `a24_compared=2`, `pts_mismatches=0`, and `a24_mismatches=0`
    Evidence: .sisyphus/evidence/task-4-fixture-pass.txt

  Scenario: Frozen fixture negative path proves branch-local mismatch reporting works
    Tool: Bash
    Steps: Run `./build/src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --negative-selftest=fixture | tee .sisyphus/evidence/task-4-fixture-error.txt`
    Expected: Output contains `NEGATIVE_FIXTURE_CHECK=PASS` and reports exactly one non-zero mismatch bucket with `case`, `branch`, and `slot`
    Evidence: .sisyphus/evidence/task-4-fixture-error.txt
  ```

  **Commit**: NO | Message: `n/a` | Files: `src/ec/ref/ecx/curve.c`, `src/ec/ref/poke_ecx/curve.c`, `src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c`

- [ ] 5. Add supplementary replay only if fixture evidence is insufficient

  **What to do**: Add one supplementary input-construction mode only if Task 4 cannot provide enough confidence on its own. The allowed supplementary mode is test-local `poke_keygen` plus a partial replay that reconstructs the same `vec_3isog` boundary shape as `src/poke/ref/pokex/poke.c:588`, `src/poke/ref/pokex/poke.c:594`, and `src/poke/ref/pokex/poke.c:596`. If Task 4 already gives a clean conclusive answer, mark this task cancelled in execution notes rather than inventing extra coverage.
  **Must NOT do**: Do not add a seeded-only path that bypasses the real protocol boundary; do not edit production keygen/encrypt code; do not make this task part of the critical path if Task 4 already proves parity.

  **Recommended Agent Profile**:
  - Category: `quick` — Reason: this is bounded supplementary coverage and should stay lightweight.
  - Skills: `[]` — no extra skill needed.
  - Omitted: [`playwright`] — not relevant.

  **Parallelization**: Can Parallel: YES | Wave 2 | Blocks: none | Blocked By: 4

  **References** (executor has NO interview context — be exhaustive):
  - Public API: `src/poke/ref/include/poke.h:1` — test-local keygen entry point lives here.
  - Pattern: `src/ec/ref/poke_lvl1/test/five-torsion-vec3isog-compare-test.c:160` — keygen-adjacent ladder3pt-derived setup.
  - Protocol Path: `src/poke/ref/pokex/poke.c:588` — required point-array boundary.
  - Protocol Path: `src/poke/ref/pokex/poke.c:594` — required `A24` boundary.
  - Protocol Path: `src/poke/ref/pokex/poke.c:596` — required `vec_3isog` call shape.

  **Acceptance Criteria** (agent-executable only):
  - [ ] If Task 5 is executed, `./build/src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --supplementary-replay` exits 0 and prints `SUPPLEMENTARY_REPLAY_STATUS=PASS`.
  - [ ] The same run prints `supplementary_boundary_shape=PASS` and does not relax the required `pts_compared` / `a24_compared` contract.

  **QA Scenarios** (MANDATORY — task incomplete without these):
  ```text
  Scenario: Supplementary replay reconstructs the same boundary
    Tool: Bash
    Steps: Run `./build/src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --supplementary-replay | tee .sisyphus/evidence/task-5-supplementary.txt`
    Expected: Output contains `SUPPLEMENTARY_REPLAY_STATUS=PASS` and `supplementary_boundary_shape=PASS`
    Evidence: .sisyphus/evidence/task-5-supplementary.txt

  Scenario: Supplementary replay rejects a non-protocol-shaped construction
    Tool: Bash
    Steps: Run `./build/src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --negative-selftest=supplementary | tee .sisyphus/evidence/task-5-supplementary-error.txt`
    Expected: Output contains `NEGATIVE_SUPPLEMENTARY_CHECK=PASS`
    Evidence: .sisyphus/evidence/task-5-supplementary-error.txt
  ```

  **Commit**: NO | Message: `n/a` | Files: `src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c`

- [x] 6. Register the target in CTest, run regressions, and capture final evidence

  **Result**: Test registered in CTest. Test reports FAIL because implementations differ (expected outcome given findings). Adjacent regressions all pass.

  **What to do**: Finalize `add_test(...)` wiring for `vec3isog-protocol-diff.test_poke_lvl1`, keep the same AVX-512 compile flags as neighboring vector tests, then run the new target and the adjacent regression set. Save the new-test log and regression log under `.sisyphus/evidence/`. Create two atomic final commits only after all automated verification passes.
  **Must NOT do**: Do not skip `precomp`; do not replace the adjacent regression set with only the new test; do not commit if any verification command fails.

  **Recommended Agent Profile**:
  - Category: `unspecified-high` — Reason: this is a verification-heavy finishing task with multiple build and regression commands.
  - Skills: `[]` — no special skill required.
  - Omitted: [`git-master`] — commit is straightforward.

  **Parallelization**: Can Parallel: NO | Wave 2 | Blocks: Final Verification | Blocked By: 2, 3, 4

  **References** (executor has NO interview context — be exhaustive):
  - Build/Test Pattern: `src/ec/ref/poke_lvl1/test/CMakeLists.txt:21` — target creation style.
  - Build/Test Pattern: `src/ec/ref/poke_lvl1/test/CMakeLists.txt:104` — AVX-512 compile flags pattern.
  - Build/Test Pattern: `src/ec/ref/poke_lvl1/test/CMakeLists.txt:121` — `add_test` pattern for `poke_lvl1` vector tests.
  - Neighboring Test Set: `src/ec/ref/poke_lvl1/test/CMakeLists.txt:128` — `five-torsion-vec3isog-compare` should stay green.

  **Acceptance Criteria** (agent-executable only):
  - [ ] `cmake -S . -B build -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release` exits 0.
  - [ ] `cmake --build build --target precomp vec3isog-protocol-diff.test_poke_lvl1` exits 0.
  - [ ] `ctest --test-dir build -V -R "^vec3isog-protocol-diff.test_poke_lvl1$"` exits 0 and output contains `VEC3ISOG_PROTOCOL_DIFF_STATUS=PASS`, `fixture_impl_pair=ecx_vs_poke_ecx`, `fixture_cases=1`, `pts_compared=12`, `a24_compared=2`, `pts_mismatches=0`, and `a24_mismatches=0`.
  - [ ] `ctest --test-dir build -V -R "vec-ec.test_poke_lvl1|five-torsion-vec3isog-compare.test_poke_lvl1|ladder3pt-compare.test_poke_lvl1"` exits 0.
  - [ ] Final commits exist with messages `test(ec): expose independent vec_3isog compare symbols` and `test(ec): verify ecx vs poke_ecx vec_3isog parity`.

  **QA Scenarios** (MANDATORY — task incomplete without these):
  ```text
  Scenario: New target and adjacent regressions all pass
    Tool: Bash
    Steps: Run `cmake -S . -B build -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release`; run `cmake --build build --target precomp vec3isog-protocol-diff.test_poke_lvl1`; run `ctest --test-dir build -V -R "^vec3isog-protocol-diff.test_poke_lvl1$" | tee .sisyphus/evidence/task-6-new-test.txt`; run `ctest --test-dir build -V -R "vec-ec.test_poke_lvl1|five-torsion-vec3isog-compare.test_poke_lvl1|ladder3pt-compare.test_poke_lvl1" | tee .sisyphus/evidence/task-6-regressions.txt`
    Expected: All commands exit 0; new test log contains `VEC3ISOG_PROTOCOL_DIFF_STATUS=PASS`, `fixture_impl_pair=ecx_vs_poke_ecx`, `fixture_cases=1`, `pts_compared=12`, `a24_compared=2`, `pts_mismatches=0`, and `a24_mismatches=0`
    Evidence: .sisyphus/evidence/task-6-new-test.txt

  Scenario: Verification gate blocks bad state before commit
    Tool: Bash
    Steps: Run `./build/src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --negative-selftest=fixture > .sisyphus/evidence/task-6-gate-error.txt`; ensure the commit step is skipped and the script prints `COMMIT_GATE=PASS`
    Expected: Negative verification path records failure evidence and does not create a commit
    Evidence: .sisyphus/evidence/task-6-gate-error.txt
  ```

  **Commit**: YES | Message: `test(ec): expose independent vec_3isog compare symbols` then `test(ec): verify ecx vs poke_ecx vec_3isog parity` | Files: `src/ec/ref/ecx/curve.c`, `src/ec/ref/poke_ecx/curve.c`, `src/ec/ref/poke_lvl1/test/CMakeLists.txt`, `src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c`

## Final Verification Wave (4 parallel agents, ALL must APPROVE)
- [ ] F1. Plan Compliance Audit — oracle
- [ ] F2. Build/Test Evidence Review — unspecified-high
- [ ] F3. Differential Output Evidence Audit — unspecified-high
- [ ] F4. Scope Fidelity Check — deep

## Commit Strategy
- Create two atomic commits after verification gates pass:
- `test(ec): expose independent vec_3isog compare symbols`
- `test(ec): verify ecx vs poke_ecx vec_3isog parity`

## Success Criteria
- The new dedicated test conclusively answers parity on the frozen protocol-shaped boundary case and, if needed, on an explicitly protocol-shaped supplementary replay.
- The test output is machine-checkable and includes zero mismatches for the chosen comparison contract.
- Existing adjacent tests still pass without production-path rewiring.
