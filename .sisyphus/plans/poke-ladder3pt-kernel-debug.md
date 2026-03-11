# POKE Ladder3pt Kernel Debug

## TL;DR
> **Summary**: Prove why protocol-level POKE encrypt replay fails first at `KERNEL_EA` even though `ladder3pt-compare.test_poke_lvl1` passes, by reproducing the exact heterogeneous-lane call shape from `poke.c` and falsifying three competing explanations: lane order, EA-side input class, and cross-lane coupling.
> **Deliverables**:
> - Protocol-shaped ladder differential harnesses that classify root cause without modifying production code
> - Evidence showing whether mismatch follows lane index, EA-side data, or lane coupling
> - Permanent regression coverage that distinguishes standalone same-curve sanity from protocol-shaped mixed-lane correctness
> **Effort**: Medium
> **Parallel**: YES - 2 waves
> **Critical Path**: T1 -> T2 -> T3/T4/T5 -> T6 -> T7

## Context
### Original Request
Explain why `ladder3pt_2x4x1x1w` and `xDBLMUL` diverge immediately in `poke.c` / `poke_1way` encryption-stage comparison, while `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c` passes, and produce a debug plan that determines whether the issue is call order in `poke.c` or a problem in test setup.

### Interview Summary
- Existing protocol-shaped evidence already isolates the first mismatch to `KERNEL_EA`, not `KERNEL_E0`, via `.sisyphus/evidence/task-4-kernel.txt:19`, `.sisyphus/evidence/task-4-kernel.txt:20`, `.sisyphus/evidence/task-4-kernel.txt:23`, and `.sisyphus/evidence/task-7-full-diff.txt:19`.
- `poke-encrypt-ct-fields` already falsifies the hypothesis that missing `ct->EB` / `ct->EAB` assignment alone explains the symptom; it reports `ROOT_CAUSE=UPSTREAM_STATE` in `.sisyphus/evidence/task-3-ct-fields.txt:46`.
- The failing protocol call is heterogeneous: `src/poke/ref/pokex/poke.c:480` passes lane 0 on `BASIS_THREE` / `CURVE_E0` and lane 1 on `pk->PQ3` / `pk->EA`.
- The passing standalone guard is homogeneous: `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:180`, `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:181`, `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:183`, and `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:188` use one curve for both lanes and only a swapped-operand variant for lane 2.
- Oracle review: highest-probability explanation is missing heterogeneous-lane coverage in the standalone EC guard test, not a generic call-order bug, but the plan must still explicitly falsify lane-order and lane-coupling hypotheses before that conclusion is accepted.

### Metis Review (gaps addressed)
- Do not over-trust `ladder3pt-compare.test_poke_lvl1`; treat it as same-curve sanity coverage only.
- Do not assume `ROOT_CAUSE=UPSTREAM_STATE` means “not the ladder”; it only proves ciphertext field assignment is not the first root cause.
- Reuse existing harness families in `src/poke/ref/pokex/test/` and `src/ec/ref/poke_lvl1/test/` rather than inventing a new debug subsystem.
- Require one fixed-fixture baseline plus at least one scalar/basis permutation so the diagnosis is not fixture-only.

## Work Objectives
### Core Objective
Produce agent-executable evidence that answers, without ambiguity, which of the following explains the observed discrepancy:
- `poke.c` packs or orders the ladder call incorrectly,
- `ladder3pt-compare.test_poke_lvl1` is under-covering the protocol-shaped failing case,
- `ladder3pt_2x4x1x1w` fails only for EA-side inputs, or
- `ladder3pt_2x4x1x1w` has cross-lane coupling where one lane corrupts the other.

### Deliverables
- A baseline evidence matrix confirming current `KERNEL_EA` failure and the limits of the standalone compare test
- A protocol-shaped heterogeneous-lane ladder harness
- Lane-swap and lane-decoupling falsification harnesses with explicit root-cause-class outputs
- A scalar-shape/oracle-equivalence harness for exact 260-bit protocol inputs
- A permanent regression update so future passes distinguish same-curve sanity from protocol-shaped correctness
- A final synthesis artifact that states whether the problem is call order, test-coverage gap, EA-input-class failure, or lane coupling

### Definition of Done (verifiable conditions with commands)
- `ctest --test-dir build -V -R "poke-encrypt-stage-kernel.test_poke_lvl1|poke-encrypt-full-diff.test_poke_lvl1|ladder3pt-compare.test_poke_lvl1"` reproduces the current baseline and the plan documents why the third test pass does not contradict the first two results.
- New planned harnesses emit stable result tokens: `PROTOCOL_SHAPE_RESULT=...`, `LANE_SWAP_RESULT=...`, `LANE_DECOUPLE_RESULT=...`, `SCALAR_ORACLE_STATUS=...`, and `STANDALONE_SHAPE_STATUS=...`.
- Two consecutive runs of each new classification harness report the same result token.
- The final synthesis command reports one final verdict line beginning with `FINAL_VERDICT=` that explicitly answers “call order bug or test setup gap?” with evidence-backed rationale.

### Must Have
- Exact reproduction of the `src/poke/ref/pokex/poke.c:480` mixed-lane call shape
- Canonical RADIX-64 or projective comparisons only; never raw RADIX-52 vs RADIX-64 limb equality
- Explicit lane-swap and lane-decoupling experiments
- Exact-260-bit scalar replay using the same fixture checkpoints as `src/poke/ref/pokex/test/poke-encrypt-stage-kernel.c:39`
- One permanent regression path that keeps `ladder3pt-compare` but labels it same-curve coverage, not protocol-shaped coverage

### Must NOT Have (guardrails, AI slop patterns, scope boundaries)
- No production-code edits to `src/poke/ref/pokex/poke.c` or `src/ec/ref/poke_ecx/curve.c` before the hypothesis matrix is resolved
- No downstream `vec_3isog`, `xMUL`, mask, or decrypt debugging unless a ladder-only experiment fails to classify the cause
- No raw Montgomery or limb-level equality across RADIX formats
- No claims that `poke.c` call order is wrong unless a lane-swap harness proves the mismatch follows lane index rather than EA-side data
- No acceptance criteria that require a human to inspect traces manually

## Verification Strategy
> ZERO HUMAN INTERVENTION - all verification is agent-executed.
- Test decision: tests-after with existing `ctest` infrastructure in `src/ec/ref/poke_lvl1/test/CMakeLists.txt:121` and `src/poke/ref/poke_lvl1/test/CMakeLists.txt:289`
- QA policy: every task includes a binary classification or pass/fail command, plus deterministic rerun
- Evidence: `.sisyphus/evidence/task-{N}-{slug}.txt`

## Execution Strategy
### Parallel Execution Waves
> Target: use the existing protocol replay harness as the foundation, then branch into falsification experiments.

Wave 1: baseline confirmation + protocol-shaped reproduction + lane-order and lane-coupling falsification setup

Wave 2: scalar-shape validation + regression coverage update + final verdict synthesis

### Dependency Matrix (full, all tasks)
- T1 blocks T2-T7
- T2 blocks T3-T6
- T3, T4, and T5 can run in parallel after T2
- T6 depends on T1-T5
- T7 depends on T6

### Agent Dispatch Summary (wave -> task count -> categories)
- Wave 1 -> 4 tasks -> `unspecified-high`, `deep`
- Wave 2 -> 3 tasks -> `unspecified-high`, `writing`

## TODOs
> Implementation + Test = ONE task. Never separate.
> EVERY task MUST have: Agent Profile + Parallelization + QA Scenarios.

- [x] 1. Freeze the current baseline and document the trust boundary of existing tests

  **What to do**: Run the existing kernel, full-diff, and standalone EC ladder tests and capture one baseline evidence bundle that states: `KERNEL_E0=PASS`, `KERNEL_EA=FAIL`, `FIRST_MISMATCH_STAGE=KERNEL_EA`, and `ladder3pt-compare` still passes. Write a short audit note in `.sisyphus/evidence/task-1-baseline.txt` explaining that the EC test is same-curve sanity coverage only and does not reproduce the heterogeneous `E0`/`EA` protocol call shape.
  **Must NOT do**: Do not change any production or test code in this task. Do not interpret the passing standalone test as proof that the mixed-lane protocol call is correct.

  **Recommended Agent Profile**:
  - Category: `unspecified-high` - Reason: evidence capture and scope framing with zero implementation risk.
  - Skills: `[]` - Existing harnesses are already present.
  - Omitted: `git-master` - No git work is required.

  **Parallelization**: Can Parallel: NO | Wave 1 | Blocks: T2-T7 | Blocked By: none

  **References** (executor has NO interview context - be exhaustive):
  - Evidence: `.sisyphus/evidence/task-4-kernel.txt:19` - `KERNEL_E0` currently passes.
  - Evidence: `.sisyphus/evidence/task-4-kernel.txt:20` - `KERNEL_EA` currently fails.
  - Evidence: `.sisyphus/evidence/task-7-full-diff.txt:19` - first full-flow mismatch is already `KERNEL_EA`.
  - Evidence: `.sisyphus/evidence/task-3-ct-fields.txt:46` - ciphertext field grafting already classified the issue as upstream of `ct->EB` / `ct->EAB` assignment.
  - Test registration: `src/ec/ref/poke_lvl1/test/CMakeLists.txt:121` - `vec-ec` registration.
  - Test registration: `src/ec/ref/poke_lvl1/test/CMakeLists.txt:123` - `ladder3pt-compare` registration.
  - Test registration: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:289` - `poke-encrypt-stage-kernel` registration.
  - Test registration: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:449` - `poke-encrypt-full-diff` registration.

  **Acceptance Criteria** (agent-executable only):
  - [ ] `ctest --test-dir build -V -R "poke-encrypt-stage-kernel.test_poke_lvl1|poke-encrypt-full-diff.test_poke_lvl1|ladder3pt-compare.test_poke_lvl1"` completes and the captured evidence contains `KERNEL_STAGE_STATUS stage=KERNEL_E0 status=PASS`, `KERNEL_STAGE_STATUS stage=KERNEL_EA status=FAIL`, `FIRST_MISMATCH_STAGE=KERNEL_EA`, and the standalone compare pass line.
  - [ ] `.sisyphus/evidence/task-1-baseline.txt` contains one explicit sentence saying the standalone test does not cover heterogeneous `E0`/`EA` lanes.

  **QA Scenarios** (MANDATORY - task incomplete without these):
  ```text
  Scenario: Baseline mismatch is reproducible
    Tool: Bash
    Steps: Run `ctest --test-dir build -V -R "poke-encrypt-stage-kernel.test_poke_lvl1|poke-encrypt-full-diff.test_poke_lvl1"` and save stdout.
    Expected: Output includes `KERNEL_STAGE_STATUS stage=KERNEL_E0 status=PASS`, `KERNEL_STAGE_STATUS stage=KERNEL_EA status=FAIL`, and `FIRST_MISMATCH_STAGE=KERNEL_EA`.
    Evidence: .sisyphus/evidence/task-1-baseline.txt

  Scenario: Standalone guard still passes
    Tool: Bash
    Steps: Run `ctest --test-dir build -V -R "ladder3pt-compare.test_poke_lvl1"` and append the result to the same evidence file.
    Expected: Test passes and the evidence note states why that pass is insufficient for protocol-shaped coverage.
    Evidence: .sisyphus/evidence/task-1-baseline.txt
  ```

  **Commit**: NO | Message: `test(poke-lvl1): capture ladder kernel baseline` | Files: `.sisyphus/evidence/task-1-baseline.txt`

- [x] 2. Add a protocol-shaped heterogeneous-lane ladder harness

  **What to do**: Create a new debug test under `src/poke/ref/pokex/test/` that reproduces only the ladder stage from `src/poke/ref/pokex/poke.c:480` using the fixed fixture and existing comparison helpers. The harness must print lane-specific input fingerprints immediately before the vector call, compute scalar oracles with `xDBLMUL` for both lanes, convert vector outputs canonically, and emit `PROTOCOL_SHAPE_RESULT=E0_PASS_EA_FAIL` or `PROTOCOL_SHAPE_RESULT=NO_MISMATCH`.
  **Must NOT do**: Do not proceed into `vec_3isog`, masking, or decrypt code. Do not use raw `ec52to64` equality without canonical/projective comparison helpers.

  **Recommended Agent Profile**:
  - Category: `deep` - Reason: this establishes the exact reproduction contract that all later hypotheses depend on.
  - Skills: `[]` - Reuse existing fixture/comparison helpers.
  - Omitted: `artistry` - Conventional diagnosis.

  **Parallelization**: Can Parallel: NO | Wave 1 | Blocks: T3-T7 | Blocked By: T1

  **References**:
  - Pattern: `src/poke/ref/pokex/poke.c:480` - exact failing mixed-lane vector call.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-stage-kernel.c:69` - scalar `K1` oracle.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-stage-kernel.c:76` - scalar `K2` oracle using `fixture->pk.PQ3` and `fixture->pk.EA`.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-stage-kernel.c:106` - existing vector replay for the same stage.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-stage-kernel.c:119` - canonical vector-to-scalar comparison helper usage.
  - Pattern: `src/poke/ref/pokex/test/xmul-layers-test.c:647` - mixed-lane snapshot style using `E0` and `EA` together.
  - Pattern: `src/poke/ref/pokex/test/xmul-layers-test.c:671` - exact-260-bit scalar replay against a scalar ladder oracle.
  - Test registration: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:251` - existing kernel-test registration pattern.

  **Acceptance Criteria**:
  - [ ] `ctest --test-dir build -V -R "poke-encrypt-ladder-protocol-shape.test_poke_lvl1"` emits the per-lane input fingerprints and one final line: `PROTOCOL_SHAPE_RESULT=E0_PASS_EA_FAIL`.
  - [ ] The same command run twice emits the same final result and the same input fingerprints for the fixed fixture.

  **QA Scenarios**:
  ```text
  Scenario: Exact protocol-shaped ladder mismatch is reproduced in isolation
    Tool: Bash
    Steps: Run `ctest --test-dir build -V -R "poke-encrypt-ladder-protocol-shape.test_poke_lvl1"`.
    Expected: Output shows lane 0 scalar/vector equality, lane 1 scalar/vector mismatch, and final `PROTOCOL_SHAPE_RESULT=E0_PASS_EA_FAIL`.
    Evidence: .sisyphus/evidence/task-2-protocol-shape.txt

  Scenario: Protocol-shaped harness is deterministic
    Tool: Bash
    Steps: Run the same test twice and compare the final result plus printed fingerprints.
    Expected: Both runs are identical.
    Evidence: .sisyphus/evidence/task-2-protocol-shape-rerun.txt
  ```

  **Commit**: NO | Message: `test(poke-lvl1): add protocol-shaped ladder harness` | Files: `src/poke/ref/pokex/test/*`, `src/poke/ref/poke_lvl1/test/CMakeLists.txt`

- [x] 3. Add a lane-swap falsification harness for call-order bugs

  **What to do**: Add a second protocol debug test that runs two modes using the same fixed fixture: mode A reproduces the original call order from `src/poke/ref/pokex/poke.c:480`, and mode B swaps the heterogeneous lane payloads while keeping the scalar oracles attached to the data rather than the lane index. The test must emit one final result line: `LANE_SWAP_RESULT=FOLLOWS_LANE_INDEX` or `LANE_SWAP_RESULT=FOLLOWS_EA_DATA`.
  **Must NOT do**: Do not change production `poke.c` for this experiment. Do not swap only scalar references; the vector inputs and scalar oracles must be swapped together so the experiment isolates lane index versus payload class.

  **Recommended Agent Profile**:
  - Category: `deep` - Reason: this is the decisive falsification step for the “poke.c call order is wrong” hypothesis.
  - Skills: `[]`
  - Omitted: `git-master` - Not relevant.

  **Parallelization**: Can Parallel: YES | Wave 1 | Blocks: T6-T7 | Blocked By: T2

  **References**:
  - Pattern: `src/poke/ref/pokex/poke.c:480` - original lane ordering to preserve in mode A.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-stage-kernel.c:98` - E0-side lane inputs.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-stage-kernel.c:102` - EA-side lane inputs.
  - Evidence: `.sisyphus/evidence/task-4-kernel.txt:21` - current mismatch is reported on lane 1 / `K2`.
  - Guide: `.sisyphus/evidence/task-9-summary.txt:15` - current narrative ties the mismatch to EA-side kernel generation.

  **Acceptance Criteria**:
  - [ ] `ctest --test-dir build -V -R "poke-encrypt-ladder-lane-swap.test_poke_lvl1"` prints both mode results and one final line: `LANE_SWAP_RESULT=FOLLOWS_LANE_INDEX` or `LANE_SWAP_RESULT=FOLLOWS_EA_DATA`.
  - [ ] If the mismatch follows lane index, the evidence explicitly names call-order/packing as still viable; if it follows EA-side data, the evidence explicitly downgrades the call-order hypothesis.

  **QA Scenarios**:
  ```text
  Scenario: Lane-swap distinguishes lane index from EA payload
    Tool: Bash
    Steps: Run `ctest --test-dir build -V -R "poke-encrypt-ladder-lane-swap.test_poke_lvl1"`.
    Expected: Output includes both mode A and mode B plus a final `LANE_SWAP_RESULT=` classification.
    Evidence: .sisyphus/evidence/task-3-lane-swap.txt

  Scenario: Lane-swap classification is deterministic
    Tool: Bash
    Steps: Run the same lane-swap test twice and compare the final classification line.
    Expected: Both runs report the same `LANE_SWAP_RESULT=` value.
    Evidence: .sisyphus/evidence/task-3-lane-swap-rerun.txt
  ```

  **Commit**: NO | Message: `test(poke-lvl1): classify ladder lane-order hypothesis` | Files: `src/poke/ref/pokex/test/*`, `src/poke/ref/poke_lvl1/test/CMakeLists.txt`

- [x] 4. Add a lane-decoupling harness for cross-lane-coupling bugs

  **What to do**: Add a third protocol debug test with three modes: duplicated `E0/E0`, duplicated `EA/EA`, and mixed `E0/EA`. Reuse the fixed fixture and the same 260-bit scalar. The test must classify whether the EA-side failure appears only in mixed-lane mode or also when both lanes carry EA data, and emit one final line: `LANE_DECOUPLE_RESULT=CROSS_LANE_COUPLING` or `LANE_DECOUPLE_RESULT=NO_CROSS_LANE_COUPLING`.
  **Must NOT do**: Do not change the scalar or point data between modes except for the lane payload duplication itself. Do not reuse the standalone compare harness because its homogeneous same-curve setup is exactly what this task is testing against.

  **Recommended Agent Profile**:
  - Category: `deep` - Reason: this isolates whether a healthy EA lane fails only when paired with a different lane.
  - Skills: `[]`
  - Omitted: `artistry` - Not needed.

  **Parallelization**: Can Parallel: YES | Wave 1 | Blocks: T6-T7 | Blocked By: T2

  **References**:
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-stage-kernel.c:106` - existing mixed-lane vector call to clone.
  - Pattern: `src/poke/ref/pokex/test/xmul-layers-test.c:643` - EA-side point preparation.
  - Pattern: `src/poke/ref/pokex/test/xmul-layers-test.c:660` - scalar `EA` curve prep for mixed-lane snapshots.
  - Evidence: `.sisyphus/evidence/task-4-kernel.txt:20` - only EA currently fails in the mixed-lane baseline.
  - Summary: `.sisyphus/evidence/task-9-summary.txt:34` - stage table showing only the EA branch diverges first.

  **Acceptance Criteria**:
  - [ ] `ctest --test-dir build -V -R "poke-encrypt-ladder-lane-decouple.test_poke_lvl1"` prints results for `E0_E0`, `EA_EA`, and `E0_EA` modes and one final `LANE_DECOUPLE_RESULT=` line.
  - [ ] The final classification clearly distinguishes “EA is intrinsically bad” from “EA only fails when mixed with another lane.”

  **QA Scenarios**:
  ```text
  Scenario: Decoupling distinguishes intrinsic EA failure from mixed-lane interference
    Tool: Bash
    Steps: Run `ctest --test-dir build -V -R "poke-encrypt-ladder-lane-decouple.test_poke_lvl1"`.
    Expected: Output includes three mode labels and a final `LANE_DECOUPLE_RESULT=` classification.
    Evidence: .sisyphus/evidence/task-4-lane-decouple.txt

  Scenario: Decoupling result is stable
    Tool: Bash
    Steps: Run the same test twice and compare the final classification line.
    Expected: Both runs report the same `LANE_DECOUPLE_RESULT=` value.
    Evidence: .sisyphus/evidence/task-4-lane-decouple-rerun.txt
  ```

  **Commit**: NO | Message: `test(poke-lvl1): classify ladder lane coupling` | Files: `src/poke/ref/pokex/test/*`, `src/poke/ref/poke_lvl1/test/CMakeLists.txt`

- [x] 5. Add an exact-260-bit scalar and oracle-equivalence harness

  **What to do**: Add a fourth debug test that compares three references on the exact same fixed protocol inputs: scalar `xDBLMUL`, scalar ladder replay using the local bit-ladder helper pattern from `xmul-layers-test.c`, and vector `ladder3pt_2x4x1x1w`. Run this for both the original protocol shape and a compare-test-like same-curve shape. Emit one final line: `SCALAR_ORACLE_STATUS=AGREE_260` or `SCALAR_ORACLE_STATUS=MISMATCH`, plus `STANDALONE_SHAPE_STATUS=UNDER_COVERS_PROTOCOL` or `MATCHES_PROTOCOL`.
  **Must NOT do**: Do not compare against full-width random scalars only; the exact protocol 260-bit shape is mandatory. Do not use this task to edit `ladder3pt-compare-test.c` yet; this task only proves oracle equivalence and coverage gap.

  **Recommended Agent Profile**:
  - Category: `unspecified-high` - Reason: localized but correctness-critical oracle validation.
  - Skills: `[]`
  - Omitted: `frontend-ui-ux` - Irrelevant.

  **Parallelization**: Can Parallel: YES | Wave 1 | Blocks: T6-T7 | Blocked By: T2

  **References**:
  - Pattern: `src/poke/ref/pokex/test/xmul-layers-test.c:671` - scalar bit-ladder helper usage.
  - Pattern: `src/poke/ref/pokex/test/xmul-layers-test.c:678` - EA-side scalar ladder replay.
  - Pattern: `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:153` - current 260-bit truncation setup.
  - Pattern: `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:164` - `xDBLMUL` oracle for same-curve lane A.
  - Pattern: `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:196` - current vector 260-bit compare call.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-stage-kernel.c:116` - exact protocol scalar width of `260`.

  **Acceptance Criteria**:
  - [ ] `ctest --test-dir build -V -R "poke-encrypt-ladder-scalar-shape.test_poke_lvl1"` prints both `SCALAR_ORACLE_STATUS=` and `STANDALONE_SHAPE_STATUS=` lines.
  - [ ] The test proves whether `xDBLMUL` and scalar ladder replay agree on exact protocol inputs before any vector comparison is interpreted.

  **QA Scenarios**:
  ```text
  Scenario: Scalar oracles agree on exact protocol inputs
    Tool: Bash
    Steps: Run `ctest --test-dir build -V -R "poke-encrypt-ladder-scalar-shape.test_poke_lvl1"`.
    Expected: Output includes `SCALAR_ORACLE_STATUS=AGREE_260` unless a true scalar-reference mismatch is found.
    Evidence: .sisyphus/evidence/task-5-scalar-shape.txt

  Scenario: Same-curve standalone shape is classified against protocol shape
    Tool: Bash
    Steps: Use the same test output and inspect the final coverage line.
    Expected: Output includes `STANDALONE_SHAPE_STATUS=UNDER_COVERS_PROTOCOL` if same-curve conditions remain insufficient.
    Evidence: .sisyphus/evidence/task-5-scalar-shape.txt
  ```

  **Commit**: NO | Message: `test(poke-lvl1): validate ladder scalar oracle and shape` | Files: `src/poke/ref/pokex/test/*`, `src/poke/ref/poke_lvl1/test/CMakeLists.txt`

- [x] 6. Add permanent regression coverage and label the old standalone test correctly

  **What to do**: Keep `ladder3pt-compare.test_poke_lvl1` as a same-curve sanity guard, but add one permanent protocol-shaped regression target that uses heterogeneous `E0`/`EA` inputs from the fixed fixture or a shared fixture helper. Update test names, comments, and/or output so future failures distinguish `SAME_CURVE_SANITY` from `PROTOCOL_SHAPED_MIXED_LANE`. Register the new target in the appropriate lvl1 CMake file and preserve AVX-512 compile flags.
  **Must NOT do**: Do not delete `ladder3pt-compare.test_poke_lvl1`. Do not keep ambiguous naming where a passing same-curve test can still be mistaken for proof of protocol correctness.

  **Recommended Agent Profile**:
  - Category: `unspecified-high` - Reason: limited code movement, but high value for future debugging accuracy.
  - Skills: `[]`
  - Omitted: `git-master` - No git-specific work.

  **Parallelization**: Can Parallel: NO | Wave 2 | Blocks: T7 | Blocked By: T3, T4, T5

  **References**:
  - Test registration: `src/ec/ref/poke_lvl1/test/CMakeLists.txt:29` - current standalone compare target.
  - Test registration: `src/ec/ref/poke_lvl1/test/CMakeLists.txt:112` - AVX-512 flags for the compare target.
  - Test registration: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:251` - current protocol-kernel debug target family.
  - Pattern: `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:277` - current same-curve basis coverage entry points.
  - Evidence summary: `.sisyphus/evidence/task-9-summary.txt:49` - old guard tests all pass despite protocol-shaped failure.

  **Acceptance Criteria**:
  - [ ] `ctest --test-dir build -N | grep "ladder3pt"` shows both the original same-curve target and the new protocol-shaped mixed-lane target.
  - [ ] Running both targets produces output that explicitly labels one as same-curve sanity and the other as protocol-shaped mixed-lane coverage.

  **QA Scenarios**:
  ```text
  Scenario: Both ladder coverage classes are visible in test registration
    Tool: Bash
    Steps: Run `ctest --test-dir build -N` and search for the ladder compare targets.
    Expected: Output lists both the old same-curve test and the new protocol-shaped regression target.
    Evidence: .sisyphus/evidence/task-6-regression-registration.txt

  Scenario: Coverage labels prevent future misinterpretation
    Tool: Bash
    Steps: Run both ladder-related tests and capture their stdout.
    Expected: One test prints `SAME_CURVE_SANITY`, the other prints `PROTOCOL_SHAPED_MIXED_LANE`.
    Evidence: .sisyphus/evidence/task-6-regression-output.txt
  ```

  **Commit**: NO | Message: `test(poke-lvl1): separate same-curve and protocol-shaped ladder coverage` | Files: `src/ec/ref/poke_lvl1/test/*`, `src/poke/ref/pokex/test/*`, `src/ec/ref/poke_lvl1/test/CMakeLists.txt`, `src/poke/ref/poke_lvl1/test/CMakeLists.txt`

- [x] 7. Produce the final verdict matrix and explicit answer to the user question

  **What to do**: Run the full experiment matrix from T1-T6 and write a final synthesis artifact to `.sisyphus/evidence/task-7-verdict.txt`. The artifact must answer, in one top-level verdict line, whether the observed discrepancy is primarily a `CALL_ORDER_BUG`, `STANDALONE_COVERAGE_GAP`, `EA_INPUT_CLASS_FAILURE`, or `CROSS_LANE_COUPLING`, and must explicitly state why `ladder3pt-compare` can pass while the protocol harness fails.
  **Must NOT do**: Do not leave the verdict as a prose paragraph without a machine-searchable final line. Do not cite downstream mask/isogeny failures as root cause if the first mismatch remains at `KERNEL_EA`.

  **Recommended Agent Profile**:
  - Category: `writing` - Reason: this is evidence synthesis over already-executed experiments.
  - Skills: `[]`
  - Omitted: `artistry` - Not needed.

  **Parallelization**: Can Parallel: NO | Wave 2 | Blocks: none | Blocked By: T6

  **References**:
  - Evidence: `.sisyphus/evidence/task-1-baseline.txt` - baseline trust boundary.
  - Evidence: `.sisyphus/evidence/task-2-protocol-shape.txt` - exact mixed-lane reproduction.
  - Evidence: `.sisyphus/evidence/task-3-lane-swap.txt` - call-order falsification.
  - Evidence: `.sisyphus/evidence/task-4-lane-decouple.txt` - lane-coupling falsification.
  - Evidence: `.sisyphus/evidence/task-5-scalar-shape.txt` - scalar oracle and coverage-shape verdict.
  - Evidence: `.sisyphus/evidence/task-6-regression-output.txt` - permanent coverage labeling.
  - Baseline summary: `.sisyphus/evidence/task-9-summary.txt:56` - current conclusion that protocol failure is rooted at EA-side kernel generation.

  **Acceptance Criteria**:
  - [ ] `.sisyphus/evidence/task-7-verdict.txt` contains exactly one final verdict line beginning with `FINAL_VERDICT=`.
  - [ ] The same file contains one sentence that explicitly answers: “This is / is not a `poke.c` call-order bug.”
  - [ ] The final verdict is consistent with the classification outputs from T3-T5.

  **QA Scenarios**:
  ```text
  Scenario: Final verdict is machine-searchable and evidence-backed
    Tool: Bash
    Steps: Run the T1-T6 commands, then generate `.sisyphus/evidence/task-7-verdict.txt`.
    Expected: File contains one `FINAL_VERDICT=` line plus a concise rationale tied to the earlier evidence files.
    Evidence: .sisyphus/evidence/task-7-verdict.txt

  Scenario: Final answer explicitly resolves the user's binary question
    Tool: Bash
    Steps: Search the verdict file for the phrase `call-order bug`.
    Expected: The verdict file explicitly says whether the mismatch is or is not caused by `poke.c` call order.
    Evidence: .sisyphus/evidence/task-7-verdict.txt
  ```

  **Commit**: NO | Message: `docs(poke-lvl1): summarize ladder kernel root cause` | Files: `.sisyphus/evidence/task-7-verdict.txt`

## Final Verification Wave (4 parallel agents, ALL must APPROVE)
- [x] F1. Plan Compliance Audit - oracle
- [x] F2. Code Quality Review - unspecified-high
- [x] F3. Real Manual QA - unspecified-high (+ playwright if UI)
- [x] F4. Scope Fidelity Check - deep

## Commit Strategy
- Commit only after the final synthesis harness and regression coverage both pass.
- Prefer one commit for harness additions and one commit for any follow-up documentation/regression labeling if the implementation agent chooses to separate concerns.
- Suggested style: `test(poke-lvl1): classify ladder3pt kernel mismatch`

## Success Criteria
- The executor can answer, with one command and one evidence file, whether the observed discrepancy is caused by lane order, EA-side input coverage gaps, or cross-lane coupling.
- `ladder3pt-compare.test_poke_lvl1` remains green but is no longer treated as proof of protocol-shaped correctness.
- No business-logic or arithmetic fix is attempted before the cause class is proven.
