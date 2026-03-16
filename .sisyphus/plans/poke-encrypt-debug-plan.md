# POKE Encrypt Differential Debug

## TL;DR
> **Summary**: Build a deterministic scalar-vs-vector differential harness for `poke` encryption, then use staged canonical comparisons and falsification tests to prove the earliest bad stage and separate `ct->EB` / `ct->EAB` assignment bugs from upstream arithmetic or sequencing bugs.
> **Deliverables**:
> - Deterministic fixed-fixture encrypt oracle for scalar replay
> - Stage-by-stage RADIX-64 comparison harnesses for `poke.c` vs scalar replay
> - Dedicated `ct->EB` / `ct->EAB` graft test and decrypt-correlation test
> - Updated lvl1 test targets and evidence artifacts for each stage
> **Effort**: Large
> **Parallel**: YES - 3 waves
> **Critical Path**: T1 -> T2 -> T3 -> T4/T5 -> T6 -> T7 -> T8

## Context
### Original Request
Design a phased, executable debug plan for why the vectorized encryption path in `src/poke/ref/pokex/poke.c` fails `poke-test.c` while the scalar-equivalent flow in `src/poke/ref/pokex/poke_1way.c` succeeds, with emphasis on `EB` / `EAB` 2-torsion errors, `(2,2)`-kernel failure, full process-level comparison, RADIX unification, and fixed encryption randomness.

### Interview Summary
- Treat `src/poke/ref/pokex/poke_1way.c:388` as the scalar process oracle, but do not rely on the production build to expose it; create a test-local scalar replay from that file's exact encrypt sequence.
- Treat `src/poke/ref/pokex/poke.c:395` as the implementation under diagnosis; compare it against the scalar replay at named checkpoints, not only at the final ciphertext.
- Normalize every vector/scalar comparison into RADIX-64 canonical/projective form before asserting equality; use `mp_52to64`, `ec52to64`, `ec_normalize_point`, projective cross-product equality, and `A24_to_AC` when reconstructing curves.
- Use fixed encryption inputs: one frozen legal keypair fixture, one fixed 32-byte message, and one fixed non-NULL encrypt seed. Do not use `encrypt(..., NULL, 0)` for primary diagnosis.
- Preserve current trusted differential tests as routine-level guards, but do not accept them as proof of full encrypt correctness.

### Metis Review (gaps addressed)
- Explicitly prove or falsify the `ct->EB` / `ct->EAB` hypothesis before editing vector arithmetic.
- Do not assume `poke_1way.c` is already callable from the lvl1 build; the plan uses a test-local scalar replay to avoid linker/symbol ambiguity.
- Distinguish four fault classes with targeted tests: missing curve-field assignment, upstream kernel/isogeny mismatch, post-isogeny mask/tail mapping bug, and decrypt-only failure.
- Require deterministic reruns that report the same first failing stage twice in a row.

## Work Objectives
### Core Objective
Produce a deterministic, stage-resolved diagnosis for the current `poke` encrypt failure such that the executor can answer, with evidence, whether the first bad state is:
- missing or incorrect `ct->EB` / `ct->EAB` assignment,
- incorrect kernel generation (`P + beta * Q`) in the vector path,
- incorrect isogeny or post-isogeny masking state,
- incorrect ciphertext field mapping, or
- a decrypt-side `(2,2)`-kernel failure caused by already-corrupted encrypt outputs.

### Deliverables
- New fixed-fixture debug tests under `src/poke/ref/pokex/test/`
- New lvl1 test registrations in `src/poke/ref/poke_lvl1/test/CMakeLists.txt`
- Canonical comparison helpers shared by the new harnesses
- Evidence files under `.sisyphus/evidence/` capturing first mismatch stage and falsification results

### Definition of Done (verifiable conditions with commands)
- `ctest --test-dir build -V -R "poke-encrypt-fixture.test_poke_lvl1|poke-encrypt-ct-fields.test_poke_lvl1|poke-encrypt-stage-kernel.test_poke_lvl1|poke-encrypt-stage-isog.test_poke_lvl1|poke-encrypt-stage-mask.test_poke_lvl1|poke-encrypt-full-diff.test_poke_lvl1|poke-encrypt-decrypt-correlation.test_poke_lvl1"` completes with deterministic, stage-named output.
- Two consecutive runs of `ctest --test-dir build -V -R "poke-encrypt-full-diff.test_poke_lvl1"` report the same first mismatch stage.
- Existing trusted tail guards still pass: `ctest --test-dir build -V -R "poke-encrypt-vec-layout.test_poke_lvl1|poke-encrypt-vec-tail.test_poke_lvl1|vec-ec.test_poke_lvl1|ladder3pt-compare.test_poke_lvl1|biscalar-8x.test_poke_lvl1"`.
- The new decrypt-correlation test proves whether fixing only `ct->EB` / `ct->EAB` removes the `(2,2)`-kernel failure or not.

### Must Have
- Deterministic fixed seed, fixed message, fixed key fixture
- Named stage manifest shared by all new tests
- Canonical RADIX-64 comparison for points and reconstructed curves
- One test that isolates ciphertext-curve assignment from all upstream work
- One end-to-end differential harness that prints the earliest failing stage

### Must NOT Have (guardrails, AI slop patterns, scope boundaries)
- No raw RADIX-52 limb comparison against RADIX-64 values
- No primary diagnosis using `encrypt(..., NULL, 0)` from `src/poke/ref/pokex/test/poke-test.c:25`
- No speculative routine fixes before the earliest failing full-encrypt checkpoint is proven
- No expansion into KEM or serialization except where needed to correlate the decrypt symptom
- No “add logs everywhere” work without a stage schema and oracle comparison

## Verification Strategy
> ZERO HUMAN INTERVENTION - all verification is agent-executed.
- Test decision: tests-after with existing `ctest` infrastructure in `src/ec/ref/poke_lvl1/test/CMakeLists.txt:121` and `src/poke/ref/poke_lvl1/test/CMakeLists.txt:82`
- QA policy: every task adds or uses executable differential tests with named stage outputs
- Evidence: `.sisyphus/evidence/task-{N}-{slug}.txt`

## Execution Strategy
### Parallel Execution Waves
> Target: 5-8 tasks per wave. Extract deterministic fixture/oracle first; all stage tests depend on it.

Wave 1: deterministic oracle + canonical helpers + `ct->EB` / `ct->EAB` falsification foundation

Wave 2: kernel/isogeny/mask/full-diff harnesses

Wave 3: decrypt correlation + matrix execution + evidence synthesis

### Dependency Matrix (full, all tasks)
- T1 blocks T2-T8
- T2 blocks T3-T8
- T3 informs T7-T8 but does not block T4-T6 implementation
- T4 and T5 can run in parallel after T2
- T6 depends on T4 and T5
- T7 depends on T3-T6
- T8 depends on T3 and T7
- T9 depends on T3-T8

### Agent Dispatch Summary (wave -> task count -> categories)
- Wave 1 -> 3 tasks -> `unspecified-high`, `deep`
- Wave 2 -> 4 tasks -> `deep`, `unspecified-high`
- Wave 3 -> 2 tasks -> `unspecified-high`, `writing`

## TODOs
> Implementation + Test = ONE task. Never separate.
> EVERY task MUST have: Agent Profile + Parallelization + QA Scenarios.

- [x] 1. Build a deterministic encrypt fixture and scalar replay oracle

  **What to do**: Create a new test-local fixture header/source pair under `src/poke/ref/pokex/test/` that contains one frozen legal `poke_pk_t`, one matching `poke_sk_t`, one fixed 32-byte message, and one fixed non-NULL encrypt seed. Implement `scalar_encrypt_replay()` by copying the exact stage order from `src/poke/ref/pokex/poke_1way.c:388` into the test harness instead of trying to link production `poke_1way.c`. The replay must expose named checkpoints and final `poke_ct_t` outputs.
  **Must NOT do**: Do not call live `keygen()` or `encrypt(..., NULL, 0)` inside the primary differential harness. Do not compare vector output against an ad-hoc scalar rewrite that changes step order.

  **Recommended Agent Profile**:
  - Category: `deep` - Reason: must create a trustworthy oracle without symbol-collision or build-graph ambiguity.
  - Skills: `[]` - No special skill required beyond careful codebase grounding.
  - Omitted: `git-master` - No git work is needed.

  **Parallelization**: Can Parallel: NO | Wave 1 | Blocks: T2-T8 | Blocked By: none

  **References** (executor has NO interview context - be exhaustive):
  - Pattern: `src/poke/ref/pokex/poke_1way.c:388` - scalar encrypt entry and stage order to replay exactly
  - Pattern: `src/poke/ref/pokex/poke_1way.c:457` - scalar kernel generation for `EB`
  - Pattern: `src/poke/ref/pokex/poke_1way.c:485` - scalar kernel generation for `EAB`
  - Pattern: `src/poke/ref/include/poke.h:41` - ciphertext/public-key/secret-key layout
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-vec-fixtures.h:46` - existing fixture style and helper placement
  - Test registration: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:163` - existing pattern for new lvl1 debug tests

  **Acceptance Criteria** (agent-executable only):
  - [ ] `ctest --test-dir build -V -R "poke-encrypt-fixture.test_poke_lvl1"` passes and prints the fixed fixture ID, fixed seed hex, and `SCALAR_REPLAY_READY`.
  - [ ] The same test run twice prints byte-identical fixture metadata and byte-identical scalar final ciphertext digest.

  **QA Scenarios** (MANDATORY - task incomplete without these):
  ```text
  Scenario: Scalar replay is deterministic
    Tool: Bash
    Steps: Run `ctest --test-dir build -V -R "poke-encrypt-fixture.test_poke_lvl1"` twice and save stdout.
    Expected: Both runs print the same fixture fingerprint, same seed, and same scalar ciphertext digest.
    Evidence: .sisyphus/evidence/task-1-fixture.txt

  Scenario: Fixture is legal enough for decrypt-side use
    Tool: Bash
    Steps: Run the new fixture test in self-check mode that replays scalar encrypt and scalar decrypt prep.
    Expected: Output includes `FIXTURE_LEGAL_FOR_DECRYPT_PREP` and no zero/uninitialized curve-field warnings.
    Evidence: .sisyphus/evidence/task-1-fixture-legal.txt
  ```

  **Commit**: NO | Message: `test(poke-lvl1): add deterministic encrypt fixture` | Files: `src/poke/ref/pokex/test/*`, `src/poke/ref/poke_lvl1/test/CMakeLists.txt`

- [x] 2. Add canonical comparison helpers and a shared stage manifest

  **What to do**: Extend the existing test helper layer with a single shared stage enum/string table covering: `RAND_INPUTS`, `CONVERSION_ROUNDTRIP`, `KERNEL_E0`, `KERNEL_EA`, `ISOG_EB_CURVE`, `ISOG_EAB_CURVE`, `ISOG_EB_POINTS`, `ISOG_EAB_POINTS`, `XMUL_EB_PQ2`, `XMUL_EAB_PQ2`, `PAQ_EB`, `PAQ_EAB`, `TAIL_R0`-`TAIL_R7`, `CT_FIELD_EB`, `CT_FIELD_EAB`, `HASH_INPUT`, `DECRYPT_PREP`, `DIM2_EVAL`. Add helpers to convert 52-bit points/curves into 64-bit canonical form, reconstruct `ec_curve_t` from A24 via `A24_to_AC`, and compare projective points or curve coefficients without raw limb comparisons.
  **Must NOT do**: Do not duplicate comparison code across each new test. Do not treat `A24` equality as full `ec_curve_t` equality unless reconstructed into `A/C/A24` first.

  **Recommended Agent Profile**:
  - Category: `unspecified-high` - Reason: localized helper work with correctness-critical comparison semantics.
  - Skills: `[]` - No special skill required.
  - Omitted: `frontend-ui-ux` - Not relevant.

  **Parallelization**: Can Parallel: NO | Wave 1 | Blocks: T3-T8 | Blocked By: T1

  **References**:
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-vec-fixtures.h:87` - existing projective equality helper
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-vec-fixtures.h:106` - 64->52 helper
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-vec-fixtures.h:115` - 52->64 helper
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-vec-fixtures.h:199` - slot mapping helper pattern
  - API/Type: `src/ec/ref/include/ec.h:674` - `A24_to_AC` for curve reconstruction
  - Pattern: `src/ec/ref/poke_lvl1/test/vec-ec-test.c:238` - test-local exposure of `A24_to_AC`

  **Acceptance Criteria**:
  - [ ] All new differential tests use the same stage names from one shared header/source pair.
  - [ ] A helper self-test confirms that a 64->52->64 roundtrip followed by projective comparison reports equality for legal points and inequality for intentionally altered points.

  **QA Scenarios**:
  ```text
  Scenario: Canonical comparison removes representation false positives
    Tool: Bash
    Steps: Run the helper self-test target created for the shared comparison utilities.
    Expected: Output includes `CANONICAL_COMPARE_PASS` and rejects one deliberately perturbed comparison.
    Evidence: .sisyphus/evidence/task-2-canonical.txt

  Scenario: Curve reconstruction from A24 is valid
    Tool: Bash
    Steps: Run the same helper self-test in curve mode using reconstructed `ec_curve_t` from fixed A24 values.
    Expected: Output includes `A24_TO_AC_PASS` and reconstructed curves retain normalized `A24` consistency.
    Evidence: .sisyphus/evidence/task-2-curve.txt
  ```

  **Commit**: NO | Message: `test(poke-lvl1): add canonical debug helpers` | Files: `src/poke/ref/pokex/test/*`

- [x] 3. Prove or falsify the `ct->EB` / `ct->EAB` hypothesis in isolation

  **What to do**: Add `poke-encrypt-ct-fields.test_poke_lvl1`. Run the vector encrypt path on the fixed fixture/seed, then evaluate three modes: (A) untouched vector ciphertext, (B) vector ciphertext with only scalar-oracle `EB`/`EAB` grafted in, and (C) vector ciphertext with only post-isogeny basis fields grafted in. Reuse decrypt-prep logic from `src/poke/ref/pokex/poke.c:576` through the `eval_dimtwo_isog` call to determine whether the `(2,2)`-kernel failure is cured by curve-field replacement alone.
  **Must NOT do**: Do not skip the mixed-mode grafts. Do not classify the bug as “missing assignment” unless mode B fixes the failure while modes A and C do not.

  **Recommended Agent Profile**:
  - Category: `deep` - Reason: this is the main falsification task that splits root-cause classes.
  - Skills: `[]`
  - Omitted: `git-master` - Not needed.

  **Parallelization**: Can Parallel: YES | Wave 1 | Blocks: T7-T8 | Blocked By: T2

  **References**:
  - Pattern: `src/poke/ref/pokex/poke.c:532` - current vector ciphertext field assignments present in `encrypt()`
  - Pattern: `src/poke/ref/pokex/poke.c:576` - decrypt entry that consumes `ct->EB` and `ct->EAB`
  - Pattern: `src/poke/ref/pokex/poke.c:599` - `EBAB` construction from ciphertext curves
  - Pattern: `src/poke/ref/pokex/poke.c:618` - first downstream failure surface in `eval_dimtwo_isog`
  - Pattern: `src/poke/ref/pokex/poke_1way.c:465` - scalar `ct->EB` assignment
  - Pattern: `src/poke/ref/pokex/poke_1way.c:493` - scalar `ct->EAB` assignment

  **Acceptance Criteria**:
  - [ ] `ctest --test-dir build -V -R "poke-encrypt-ct-fields.test_poke_lvl1"` prints exactly one root-cause classification line from: `ROOT_CAUSE=CT_CURVES_ONLY`, `ROOT_CAUSE=UPSTREAM_STATE`, `ROOT_CAUSE=POST_ISOG_FIELDS`, `ROOT_CAUSE=MULTIPLE_FACTORS`.
  - [ ] The classification is stable across two identical runs.

  **QA Scenarios**:
  ```text
  Scenario: Curve-field graft discrimination works
    Tool: Bash
    Steps: Run `ctest --test-dir build -V -R "poke-encrypt-ct-fields.test_poke_lvl1"`.
    Expected: Output reports the result for modes A/B/C and emits one final `ROOT_CAUSE=` classification.
    Evidence: .sisyphus/evidence/task-3-ct-fields.txt

  Scenario: Classification is deterministic
    Tool: Bash
    Steps: Run the same test twice and compare the final `ROOT_CAUSE=` line.
    Expected: The final classification is identical across runs.
    Evidence: .sisyphus/evidence/task-3-ct-fields-rerun.txt
  ```

  **Commit**: NO | Message: `test(poke-lvl1): isolate ciphertext curve-field failures` | Files: `src/poke/ref/pokex/test/*`, `src/poke/ref/poke_lvl1/test/CMakeLists.txt`

- [x] 4. Add a kernel-stage differential harness for `P + beta * Q`

  **What to do**: Add `poke-encrypt-stage-kernel.test_poke_lvl1`. Using the fixed fixture and shared seed-derived scalars, compute scalar `K1`/`K2` via the scalar replay sequence and vector `K1`/`K2` via `ladder3pt_2x4x1x1w`, then compare both in canonical RADIX-64 projective form. Record per-kernel stage status and lane-specific mismatch metadata. If kernel stage already fails, mark all later stages as `SKIPPED_DUE_TO_EARLIER_FAILURE` in the full-flow harness.
  **Must NOT do**: Do not compare raw vector lanes. Do not move on to `vec_3isog` debugging unless kernel stage is either proven equal or explicitly classified as the first mismatch.

  **Recommended Agent Profile**:
  - Category: `unspecified-high` - Reason: focused routine-level differential work integrated into the process harness.
  - Skills: `[]`
  - Omitted: `artistry` - Conventional debugging problem.

  **Parallelization**: Can Parallel: YES | Wave 2 | Blocks: T6-T7 | Blocked By: T2

  **References**:
  - Pattern: `src/poke/ref/pokex/poke.c:480` - vector kernel generation call site
  - Pattern: `src/poke/ref/pokex/poke_1way.c:457` - scalar `EB` kernel generation
  - Pattern: `src/poke/ref/pokex/poke_1way.c:485` - scalar `EAB` kernel generation
  - Test: `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:148` - existing differential pattern for `ladder3pt_2x4x1x1w`
  - Test: `src/ec/ref/poke_lvl1/test/ladder3pt-debug-summary.md:97` - current ladder-specific risk notes

  **Acceptance Criteria**:
  - [ ] `ctest --test-dir build -V -R "poke-encrypt-stage-kernel.test_poke_lvl1"` prints `FIRST_MISMATCH_STAGE=KERNEL_E0`, `KERNEL_EA`, or `NONE`.
  - [ ] If mismatch occurs, the evidence file includes both scalar and vector canonical point encodings for the failing kernel only.

  **QA Scenarios**:
  ```text
  Scenario: Kernel comparison identifies earliest kernel failure
    Tool: Bash
    Steps: Run `ctest --test-dir build -V -R "poke-encrypt-stage-kernel.test_poke_lvl1"`.
    Expected: Output names `KERNEL_E0`, `KERNEL_EA`, or `NONE` and includes no later-stage conclusions.
    Evidence: .sisyphus/evidence/task-4-kernel.txt

  Scenario: Lane metadata is captured for a failing vector kernel
    Tool: Bash
    Steps: Re-run the kernel test with verbose mode enabled by default in the harness.
    Expected: If mismatch exists, output identifies which vector result (`K1` or `K2`) diverged and records canonical encodings only.
    Evidence: .sisyphus/evidence/task-4-kernel-lanes.txt
  ```

  **Commit**: NO | Message: `test(poke-lvl1): compare encrypt kernel stage` | Files: `src/poke/ref/pokex/test/*`, `src/poke/ref/poke_lvl1/test/CMakeLists.txt`

- [x] 5. Add an isogeny and post-isogeny mask differential harness

  **What to do**: Add `poke-encrypt-stage-isog.test_poke_lvl1` and `poke-encrypt-stage-mask.test_poke_lvl1`. The isogeny harness must compare reconstructed `EB`/`EAB` curves plus evaluated basis points immediately after `vec_3isog` vs `ec_eval_three`. The mask harness must compare post-`xMUL_4x1x1x2w` results and `PaQ1`/`PaQ2` against the scalar equivalents used in `poke_1way.c`. Reuse the exact slot packing pattern already audited by the layout/tail tests.
  **Must NOT do**: Do not collapse isogeny and mask mismatches into a single failure bucket. Do not trust `vec_3isog` or `xMUL_4x1x1x2w` routine-level green history without stage-local comparison on the fixed encrypt fixture.

  **Recommended Agent Profile**:
  - Category: `deep` - Reason: combines curve reconstruction, point-set comparison, and the most likely mid-pipeline divergence.
  - Skills: `[]`
  - Omitted: `playwright` - No browser work.

  **Parallelization**: Can Parallel: YES | Wave 2 | Blocks: T6-T7 | Blocked By: T2

  **References**:
  - Pattern: `src/poke/ref/pokex/poke.c:491` - vector `EB` isogeny
  - Pattern: `src/poke/ref/pokex/poke.c:492` - vector `EAB` isogeny
  - Pattern: `src/poke/ref/pokex/poke.c:501` - vector post-isogeny xMUL stage
  - Pattern: `src/poke/ref/pokex/poke.c:504` - vector `vxadd_2x4x1x1w` stage
  - Pattern: `src/poke/ref/pokex/poke_1way.c:461` - scalar `EB` evaluation via `ec_eval_three`
  - Pattern: `src/poke/ref/pokex/poke_1way.c:489` - scalar `EAB` evaluation via `ec_eval_three`
  - Test: `src/poke/ref/pokex/test/poke-encrypt-vec-tail-test.c:94` - fixed tail fixture sequence including ladder/isog/xMUL
  - Test: `src/poke/ref/pokex/test/xmul-layers-test.c:647` - existing production-order localization pattern

  **Acceptance Criteria**:
  - [ ] `ctest --test-dir build -V -R "poke-encrypt-stage-isog.test_poke_lvl1"` reports the earliest mismatch among `ISOG_EB_CURVE`, `ISOG_EAB_CURVE`, `ISOG_EB_POINTS`, `ISOG_EAB_POINTS`, or `NONE`.
  - [ ] `ctest --test-dir build -V -R "poke-encrypt-stage-mask.test_poke_lvl1"` reports the earliest mismatch among `XMUL_EB_PQ2`, `XMUL_EAB_PQ2`, `PAQ_EB`, `PAQ_EAB`, or `NONE`.

  **QA Scenarios**:
  ```text
  Scenario: Isogeny stage mismatch is isolated
    Tool: Bash
    Steps: Run `ctest --test-dir build -V -R "poke-encrypt-stage-isog.test_poke_lvl1"`.
    Expected: Output names one first mismatch stage or `NONE`, plus scalar/vector canonical digests for that stage only.
    Evidence: .sisyphus/evidence/task-5-isog.txt

  Scenario: Post-isogeny mask mismatch is isolated
    Tool: Bash
    Steps: Run `ctest --test-dir build -V -R "poke-encrypt-stage-mask.test_poke_lvl1"`.
    Expected: Output names one first mismatch stage or `NONE`; if mismatch exists, `PaQ` and xMUL outputs are distinguished rather than combined.
    Evidence: .sisyphus/evidence/task-5-mask.txt
  ```

  **Commit**: NO | Message: `test(poke-lvl1): isolate isogeny and mask stages` | Files: `src/poke/ref/pokex/test/*`, `src/poke/ref/poke_lvl1/test/CMakeLists.txt`

- [x] 6. Extend tail comparison to full production slot semantics

  **What to do**: Reuse the slot layout already codified in the existing layout and tail tests, but add one new harness path that starts from the fixed fixture's post-`xMUL` state and emits canonical comparisons for `R[0]` through `R[7]`, final `ct->PQ2_B`, `ct->PQxy_B`, `ct->PQ2_AB`, and `EAB_xy`. The harness must assert the exact production mapping used in `src/poke/ref/pokex/poke.c:532` through `src/poke/ref/pokex/poke.c:541`.
  **Must NOT do**: Do not re-validate only lane layout while skipping the final `ct` field mapping. Do not allow a pass if slot mapping is right but `ct->PQ2_B` / `ct->PQxy_B` / `ct->PQ2_AB` assignments are wrong.

  **Recommended Agent Profile**:
  - Category: `unspecified-high` - Reason: narrow extension of existing trusted tail coverage.
  - Skills: `[]`
  - Omitted: `deep` - broader reasoning already handled in earlier tasks.

  **Parallelization**: Can Parallel: YES | Wave 2 | Blocks: T7 | Blocked By: T4, T5

  **References**:
  - Pattern: `src/poke/ref/pokex/poke.c:507` - production slot packing for `X/Y/XmY`
  - Pattern: `src/poke/ref/pokex/poke.c:528` - `vec_biscalar_8x1w` call site
  - Pattern: `src/poke/ref/pokex/poke.c:532` - post-vector ciphertext mapping back into `ct`
  - Test: `src/poke/ref/pokex/test/poke-encrypt-vec-layout-test.c:113` - layout comparison with scalar replay
  - Test: `src/poke/ref/pokex/test/poke-encrypt-vec-tail-test.c:234` - existing tail slot-to-ciphertext mapping logic
  - Helper: `src/poke/ref/pokex/test/poke-encrypt-vec-fixtures.h:199` - slot mapping validation pattern

  **Acceptance Criteria**:
  - [ ] `ctest --test-dir build -V -R "poke-encrypt-vec-layout.test_poke_lvl1|poke-encrypt-vec-tail.test_poke_lvl1|poke-encrypt-stage-mask.test_poke_lvl1"` all pass together on the fixed fixture.
  - [ ] The extended tail harness prints `TAIL_MAPPING_CONFIRMED` only if `R[0..7]` and all mapped ciphertext fields match the scalar oracle.

  **QA Scenarios**:
  ```text
  Scenario: Tail slot mapping remains correct after full-flow instrumentation
    Tool: Bash
    Steps: Run `ctest --test-dir build -V -R "poke-encrypt-vec-layout.test_poke_lvl1|poke-encrypt-vec-tail.test_poke_lvl1"`.
    Expected: Both tests pass with no new regressions.
    Evidence: .sisyphus/evidence/task-6-tail-guards.txt

  Scenario: Full production mapping is asserted, not only lane layout
    Tool: Bash
    Steps: Run the extended tail harness in verbose mode.
    Expected: Output includes `TAIL_MAPPING_CONFIRMED` only after `ct->PQ2_B`, `ct->PQxy_B`, `ct->PQ2_AB`, and `EAB_xy` all match.
    Evidence: .sisyphus/evidence/task-6-tail-full.txt
  ```

  **Commit**: NO | Message: `test(poke-lvl1): extend tail mapping assertions` | Files: `src/poke/ref/pokex/test/*`

- [x] 7. Add the full encrypt earliest-mismatch harness

  **What to do**: Add `poke-encrypt-full-diff.test_poke_lvl1`. This harness must run the scalar replay and the vector encrypt flow side by side on the same fixed fixture and seed, execute the entire named stage manifest in order, stop at the first mismatch, and print exactly one `FIRST_MISMATCH_STAGE=<name>` line. If no mismatch exists, print `FIRST_MISMATCH_STAGE=NONE` and compare final hash input plus final ciphertext fields.
  **Must NOT do**: Do not emit multiple “possible” first stages. Do not continue collecting later mismatches after the first divergent stage is found.

  **Recommended Agent Profile**:
  - Category: `deep` - Reason: central orchestration task that turns all prior work into a single decision-complete oracle.
  - Skills: `[]`
  - Omitted: `writing` - output formatting is secondary to correctness.

  **Parallelization**: Can Parallel: NO | Wave 2 | Blocks: T8-T9 | Blocked By: T3-T6

  **References**:
  - Pattern: `src/poke/ref/pokex/poke.c:395` - vector encrypt entry
  - Pattern: `src/poke/ref/pokex/poke.c:546` - final hash-input normalization path
  - Pattern: `src/poke/ref/pokex/poke_1way.c:388` - scalar encrypt entry
  - Pattern: `src/poke/ref/pokex/poke_1way.c:509` - scalar final hash-input normalization path
  - Audit: `src/poke/ref/pokex/test/poke-vector-test-audit.md:87` - critical gap: no full encrypt trusted differential test today

  **Acceptance Criteria**:
  - [ ] `ctest --test-dir build -V -R "poke-encrypt-full-diff.test_poke_lvl1"` prints one and only one `FIRST_MISMATCH_STAGE=` line.
  - [ ] Two consecutive runs print the same `FIRST_MISMATCH_STAGE=` line.
  - [ ] If `FIRST_MISMATCH_STAGE=NONE`, the harness also prints `FULL_ENCRYPT_MATCH=YES`.

  **QA Scenarios**:
  ```text
  Scenario: Full diff identifies earliest divergence once
    Tool: Bash
    Steps: Run `ctest --test-dir build -V -R "poke-encrypt-full-diff.test_poke_lvl1"`.
    Expected: Output contains exactly one `FIRST_MISMATCH_STAGE=` line and no ambiguous fallback wording.
    Evidence: .sisyphus/evidence/task-7-full-diff.txt

  Scenario: Earliest divergence is reproducible
    Tool: Bash
    Steps: Run the same test twice back-to-back.
    Expected: Both runs report the same `FIRST_MISMATCH_STAGE=` value.
    Evidence: .sisyphus/evidence/task-7-full-diff-rerun.txt
  ```

  **Commit**: NO | Message: `test(poke-lvl1): add full encrypt differential harness` | Files: `src/poke/ref/pokex/test/*`, `src/poke/ref/poke_lvl1/test/CMakeLists.txt`

- [x] 8. Correlate encrypt-stage failure with the decrypt-side `(2,2)`-kernel symptom

  **What to do**: Add `poke-encrypt-decrypt-correlation.test_poke_lvl1`. Feed the vector ciphertext, the scalar replay ciphertext, and the grafted variants from T3 into the decrypt-side preparation path up to and including the `eval_dimtwo_isog` boundary. Report whether the first encrypt mismatch already predicts the `(2,2)`-kernel failure, or whether the failure appears only after decrypt-side processing. Include explicit status for `DECRYPT_PREP` and `DIM2_EVAL` stages.
  **Must NOT do**: Do not stop at `m != dec_m`. Do not treat smoke-test failure as explanatory if the correlation harness shows the first mismatch much earlier.

  **Recommended Agent Profile**:
  - Category: `unspecified-high` - Reason: focused correlation work once the full diff exists.
  - Skills: `[]`
  - Omitted: `oracle` - strategic reasoning already captured in this plan.

  **Parallelization**: Can Parallel: NO | Wave 3 | Blocks: T9 | Blocked By: T3, T7

  **References**:
  - Pattern: `src/poke/ref/pokex/poke.c:602` - decrypt-side `T1/T2` prep from ciphertext points
  - Pattern: `src/poke/ref/pokex/poke.c:612` - `theta_chain_comput_strategy` boundary
  - Pattern: `src/poke/ref/pokex/poke.c:618` - `eval_dimtwo_isog` failure surface
  - Pattern: `src/poke/ref/pokex/test/poke-test.c:29` - current smoke symptom source

  **Acceptance Criteria**:
  - [ ] `ctest --test-dir build -V -R "poke-encrypt-decrypt-correlation.test_poke_lvl1"` prints one of: `CORRELATION=ENCRYPT_STAGE_CAUSES_DECRYPT_FAIL`, `CORRELATION=DECRYPT_ONLY`, or `CORRELATION=NO_FAIL`.
  - [ ] The printed correlation is consistent with the `FIRST_MISMATCH_STAGE` reported by T7.

  **QA Scenarios**:
  ```text
  Scenario: Decrypt-side correlation is explicit
    Tool: Bash
    Steps: Run `ctest --test-dir build -V -R "poke-encrypt-decrypt-correlation.test_poke_lvl1"`.
    Expected: Output includes stage statuses for `DECRYPT_PREP` and `DIM2_EVAL` plus one `CORRELATION=` summary line.
    Evidence: .sisyphus/evidence/task-8-correlation.txt

  Scenario: Correlation matches full diff story
    Tool: Bash
    Steps: Run T7 then T8 and compare reported story.
    Expected: If T7 finds an encrypt-stage mismatch, T8 does not classify the issue as `DECRYPT_ONLY`.
    Evidence: .sisyphus/evidence/task-8-correlation-crosscheck.txt
  ```

  **Commit**: NO | Message: `test(poke-lvl1): correlate encrypt mismatch with decrypt failure` | Files: `src/poke/ref/pokex/test/*`

- [x] 9. Wire all new tests into the lvl1 matrix and capture the evidence summary

  **What to do**: Register all new test executables in `src/poke/ref/poke_lvl1/test/CMakeLists.txt`, then run the trusted routine guards, the new differential harnesses, and the existing `poke-test_poke_lvl1` smoke test. Write a concise evidence summary into `.sisyphus/evidence/task-9-summary.txt` stating: fixed fixture used, earliest mismatch stage, `ct->EB` / `ct->EAB` falsification outcome, decrypt correlation outcome, and which existing guard tests still pass.
  **Must NOT do**: Do not mark the work complete without the matrix run. Do not interpret a smoke-test pass/fail without tying it back to the differential evidence.

  **Recommended Agent Profile**:
  - Category: `writing` - Reason: test execution plus concise evidence synthesis.
  - Skills: `[]`
  - Omitted: `deep` - reasoning already encoded in prior tasks.

  **Parallelization**: Can Parallel: NO | Wave 3 | Blocks: none | Blocked By: T8

  **References**:
  - Pattern: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:46` - existing debug-target registration pattern
  - Pattern: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:82` - add_test pattern for tail harness
  - Pattern: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:120` - add_test pattern for diagnostic harness
  - Pattern: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:200` - add_test pattern for layout harness
  - Audit: `src/poke/ref/pokex/test/poke-vector-test-audit.md:108` - trusted vs diagnostic vs smoke split

  **Acceptance Criteria**:
  - [ ] `ctest --test-dir build -V -R "vec-ec.test_poke_lvl1|ladder3pt-compare.test_poke_lvl1|biscalar-8x.test_poke_lvl1|poke-encrypt-vec-layout.test_poke_lvl1|poke-encrypt-vec-tail.test_poke_lvl1|poke-encrypt-fixture.test_poke_lvl1|poke-encrypt-ct-fields.test_poke_lvl1|poke-encrypt-stage-kernel.test_poke_lvl1|poke-encrypt-stage-isog.test_poke_lvl1|poke-encrypt-stage-mask.test_poke_lvl1|poke-encrypt-full-diff.test_poke_lvl1|poke-encrypt-decrypt-correlation.test_poke_lvl1|poke-test_poke_lvl1"` completes.
  - [ ] `.sisyphus/evidence/task-9-summary.txt` exists and contains the exact lines `FIRST_MISMATCH_STAGE=`, `ROOT_CAUSE=`, and `CORRELATION=`.

  **QA Scenarios**:
  ```text
  Scenario: Full lvl1 debug matrix executes
    Tool: Bash
    Steps: Run the single combined `ctest` expression listed in acceptance criteria.
    Expected: All trusted guards plus the new debug tests run; any failing debug test reports named stage output rather than generic failure.
    Evidence: .sisyphus/evidence/task-9-matrix.txt

  Scenario: Final summary is machine-checkable
    Tool: Bash
    Steps: Read `.sisyphus/evidence/task-9-summary.txt` after the matrix run.
    Expected: The file contains `FIRST_MISMATCH_STAGE=`, `ROOT_CAUSE=`, and `CORRELATION=` lines with non-empty values.
    Evidence: .sisyphus/evidence/task-9-summary.txt
  ```

  **Commit**: YES | Message: `test(poke-lvl1): add deterministic encrypt differential debug harnesses` | Files: `src/poke/ref/pokex/test/*`, `src/poke/ref/poke_lvl1/test/CMakeLists.txt`, `.sisyphus/evidence/*`

## Final Verification Wave (4 parallel agents, ALL must APPROVE)
- [x] F1. Plan Compliance Audit - oracle
- [x] F2. Code Quality Review - unspecified-high  
- [x] F3. Real Manual QA - unspecified-high (+ playwright if UI)
- [x] F4. Scope Fidelity Check - deep

## Commit Strategy
- Single final commit after T9: `test(poke-lvl1): add deterministic encrypt differential debug harnesses`
- No intermediate commits; keep the debug harness set atomic so the fixed fixture, stage manifest, and test registrations land together.

## Success Criteria
- The executor can point to one earliest failing named stage, not a list of suspicions.
- The executor can state whether replacing only `ct->EB` / `ct->EAB` fixes the downstream `(2,2)`-kernel failure.
- Every scalar/vector comparison is canonicalized into RADIX-64 form before assertion.
- Existing trusted routine guards still pass after the new full-flow instrumentation is added.
- The resulting evidence file gives a decision-complete answer for whether to fix curve assignment, kernel generation, isogeny state, or tail mapping first.
