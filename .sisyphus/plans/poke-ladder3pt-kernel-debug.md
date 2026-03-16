# POKE Ladder3pt Kernel Debug

## TL;DR
> **Summary**: Refactor the current ladder-kernel debug work so the executor first audits and normalizes the caller contract for `ladder3pt_2x4x1x1w` across the entire encrypt-debug harness family, then re-runs the EA-shaped scalar/vector matrix to decide whether the remaining mismatch is a bad test setup, an EA-domain precondition issue, or a real kernel bug.
> **Deliverables**:
> - Contract-audit evidence covering every current encrypt-ladder caller/harness
> - Rebased scalar-oracle and protocol-shaped kernel evidence under the normalized `A:C = (A/C:1)` contract
> - Updated lane-swap / lane-decouple interpretation after contract cleanup
> - A final problem-summary document with `PRE_NORMALIZATION_MISSET_TESTS=` and `POST_NORMALIZATION_VERDICT=`
> **Effort**: Medium
> **Parallel**: YES - 2 waves
> **Critical Path**: T1 -> T2/T3 -> T4 -> T5/T6 -> T7

## Context
### Original Request
Deeply debug why `poke.c` and `poke_1way.c` encryption-stage computation of `P + beta * Q` does not align between vector `ladder3pt_2x4x1x1w` and scalar `xDBLMUL`, first checking whether the current tests are set up correctly, and refactor the existing plan based on `.sisyphus/plans/poke-ladder3pt-kernel-debug.md`.

### Interview Summary
- Use fixed replay inputs: one fixed public key, fixed seed, and fixed integer randomness so scalar/vector comparison is deterministic.
- The user observed mismatch on `E0` and `EA` in the current protocol/debug tests, while dedicated `ladder3pt` compare coverage on `CURVE_E0` can still align.
- The user confirmed the algorithm contract: `ladder3pt_2x4x1x1w` needs normalized `A:C = (A/C:1)` input, not `A24`.
- The user clarified that `poke.c` `keygen()` already normalizes `EA` to `(A/C:1)`, so the debug plan must preserve that value and must not renormalize `EA` again in replay/debug code.
- Repo grounding shows the current test family is internally inconsistent: `src/poke/ref/pokex/poke.c:481` passes raw normalized `A`, but several debug harnesses still pass `A24.X`, while other harnesses already use raw `A`.
- `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:201` is explicitly same-curve-only sanity coverage, so it cannot answer the mixed-lane protocol question by itself.

### Metis Review (gaps addressed)
- Add one first-class caller inventory task for the whole encrypt-ladder replay family, not only `stage-kernel` and `protocol-shape`.
- Rewrite stale “add harness” work into “normalize and rebaseline existing harnesses,” because the harnesses already exist and are registered in `src/poke/ref/poke_lvl1/test/CMakeLists.txt:251`, `src/poke/ref/poke_lvl1/test/CMakeLists.txt:291`, `src/poke/ref/poke_lvl1/test/CMakeLists.txt:333`, `src/poke/ref/poke_lvl1/test/CMakeLists.txt:373`, and `src/poke/ref/poke_lvl1/test/CMakeLists.txt:413`.
- Surface the prior curve-convention suspicion already recorded in `src/ec/ref/poke_lvl1/test/ladder3pt-debug-summary.md:97` instead of rediscovering it indirectly.
- Require the final report to separate `PRE_NORMALIZATION_MISSET_TESTS=` from `POST_NORMALIZATION_VERDICT=`.

## Work Objectives
### Core Objective
Produce decision-complete evidence that answers all three questions without ambiguity:
- which current tests are mis-set before contract normalization,
- whether scalar oracles already disagree on EA-shaped protocol inputs even after contract normalization, and
- if scalar semantics are clean, whether the remaining mismatch is a true vector kernel issue or an EA-domain/precondition problem.

### Deliverables
- A full caller inventory for the encrypt-ladder replay family, classified by curve-parameter contract (`A` vs `A24.X`)
- A normalized-contract scalar-oracle matrix for `xDBLMUL` vs bounded scalar ladder on exact EA-shaped protocol inputs
- Rebased outputs for existing protocol-shaped harnesses (`stage-kernel`, `protocol-shape`, `full-diff`, `stage-mask`, `stage-isog`, `decrypt-correlation`, `lane-swap`, `lane-decouple`)
- A final problem-summary markdown artifact explaining why same-curve `E0` sanity can pass while protocol-shaped EA replay fails

### Definition of Done (verifiable conditions with commands)
- `ctest --test-dir build -V -R "poke-encrypt-stage-kernel.test_poke_lvl1|poke-encrypt-ladder-protocol-shape.test_poke_lvl1|poke-encrypt-ladder-lane-swap.test_poke_lvl1|poke-encrypt-ladder-lane-decouple.test_poke_lvl1|poke-encrypt-ladder-scalar-shape.test_poke_lvl1|poke-encrypt-full-diff.test_poke_lvl1|poke-encrypt-stage-isog.test_poke_lvl1|poke-encrypt-stage-mask.test_poke_lvl1|poke-encrypt-decrypt-correlation.test_poke_lvl1|ladder3pt-compare.test_poke_lvl1"` completes and every updated harness prints the expected classification tokens.
- One evidence artifact reports `PRE_NORMALIZATION_MISSET_TESTS=` with concrete test names and contract labels.
- One final summary artifact reports `POST_NORMALIZATION_VERDICT=` and explicitly states whether this is or is not a bad test setup after normalization.
- Two consecutive runs of the normalized kernel/protocol matrix report the same final classification lines.

### Must Have
- Fixed replay inputs from the existing fixture in `src/poke/ref/pokex/test/poke-encrypt-fixture.c:310`
- One frozen ladder contract: normalized `A:C = (A/C:1)` input for every rebased vector-ladder comparison
- Preserve the `EA` normalized by `src/poke/ref/pokex/poke.c:371` through `src/poke/ref/pokex/poke.c:377`; only verify caller preservation, do not recompute normalization in debug replay
- Canonical RADIX-64 / projective comparisons only; never raw RADIX-52 vs RADIX-64 limb equality
- Explicit classification of stale/mis-set tests before any kernel blame
- An EA-specific precondition audit for `pk->EA`, `pk->PQ3`, and differential-triple coherence

### Must NOT Have (guardrails, AI slop patterns, scope boundaries)
- No production arithmetic fixes in `src/poke/ref/pokex/poke.c` or `src/ec/ref/poke_ecx/curve.c` before the caller contract and scalar semantics are settled
- No mixed-contract test run where some harnesses use `A` and others use `A24.X` in the same evidence pass
- No redundant `(A:C) -> (A/C:1)` renormalization of `EA` in replay/debug code; `keygen()` is the normalization source of truth
- No claim that lane-index packing is the root cause until the rebased lane-swap and lane-decouple tests still support it
- No use of same-curve `ladder3pt-compare` as proof of protocol-shaped correctness
- No acceptance criteria that require a human to eyeball raw traces without a machine-searchable result token

## Verification Strategy
> ZERO HUMAN INTERVENTION — all verification is agent-executed.
- Test decision: tests-after with existing `ctest` infrastructure in `src/poke/ref/poke_lvl1/test/CMakeLists.txt:251` and `src/ec/ref/poke_lvl1/test/CMakeLists.txt:123`
- QA policy: every task emits machine-searchable tokens and deterministic rerun evidence
- Evidence: `.sisyphus/evidence/task-{N}-{slug}.txt` and one markdown summary `.sisyphus/evidence/task-7-problem-summary.md`

## Execution Strategy
### Parallel Execution Waves
> Target: first freeze the contract and scalar semantics, then branch into rebased protocol tests and summary synthesis.

Wave 1: contract inventory + scalar-oracle normalization + existing-harness rebasing

Wave 2: rebased protocol matrix + EA precondition audit + lane-mechanics revalidation + final summary

### Dependency Matrix (full, all tasks)
- T1 blocks T2-T7
- T2 and T3 can run in parallel after T1
- T4 depends on T2 and T3
- T5 and T6 can run in parallel after T4
- T7 depends on T1-T6

### Agent Dispatch Summary (wave -> task count -> categories)
- Wave 1 -> 3 tasks -> `unspecified-high`, `deep`
- Wave 2 -> 4 tasks -> `deep`, `unspecified-high`, `writing`

## TODOs
> Implementation + Test = ONE task. Never separate.
> EVERY task MUST have: Agent Profile + Parallelization + QA Scenarios.

- [x] 1. Audit every encrypt-ladder caller and freeze the comparison contract

  **What to do**: Inventory every current caller/harness that feeds `ladder3pt_2x4x1x1w` in the encryption-debug family, record whether it preserves the normalized `A` produced by `keygen()` or incorrectly derives/feeds `A24.X`, and write one baseline audit artifact listing all mismatched callers under `PRE_NORMALIZATION_MISSET_TESTS=`. The executor must also declare one frozen comparison contract for the rest of the plan: normalized `A:C = (A/C:1)` only.
  **Must NOT do**: Do not change any production code in this task. Do not jump to kernel conclusions before the inventory is complete. Do not treat two harnesses as equivalent if they use different curve-parameter conventions. Do not add a second `EA` normalization step anywhere in the replay path.

  **Recommended Agent Profile**:
  - Category: `unspecified-high` — Reason: this is a repository-wide audit and evidence-framing task.
  - Skills: `[]` — Existing code and tests already expose the relevant call sites.
  - Omitted: `artistry` — Conventional audit work.

  **Parallelization**: Can Parallel: NO | Wave 1 | Blocks: T2-T7 | Blocked By: none

  **References** (executor has NO interview context — be exhaustive):
  - Pattern: `src/poke/ref/pokex/poke.c:371` — `keygen()` stores `pk->EA` before normalization handoff.
  - Pattern: `src/poke/ref/pokex/poke.c:373` — `keygen()` inverts `C` for `EA` normalization.
  - Pattern: `src/poke/ref/pokex/poke.c:375` — `keygen()` writes normalized `EA.A`.
  - Pattern: `src/poke/ref/pokex/poke.c:376` — `keygen()` sets `EA.C = 1`.
  - Pattern: `src/poke/ref/pokex/poke.c:481` — production vector ladder call uses normalized `A`.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-stage-kernel.c:114` — existing diagnostic harness passes `A24.X`.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-ladder-protocol-shape.c:124` — protocol-shaped harness passes `A24.X`.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-full-diff.c:230` — full-diff harness passes `A24.X`.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-stage-mask.c:124` — stage-mask harness passes `A24.X`.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-stage-isog.c:118` — stage-isog harness passes `A24.X`.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-decrypt-correlation.c:238` — decrypt-correlation harness passes `A24.X`.
  - Pattern: `src/poke/ref/pokex/test/xmul-layers-test.c:721` — xmul-layers harness passes `A24.X`.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-ladder-lane-swap.c:77` — lane-swap harness already uses normalized `A`.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-ladder-lane-decouple.c:93` — lane-decouple harness already uses normalized `A`.
  - Pattern: `src/ec/ref/poke_ecx/curve.c:1176` — vector ladder comment names packed input as `z1x1_A`.
  - Pattern: `src/ec/ref/poke_ecx/curve.c:1028` — algebra comment uses `A`, not `A24.X`.
  - Summary: `src/ec/ref/poke_lvl1/test/ladder3pt-debug-summary.md:109` — prior suspicion already mentions curve constant convention mismatch.

  **Acceptance Criteria** (agent-executable only):
  - [ ] `.sisyphus/evidence/task-1-contract-audit.txt` exists and contains `PRE_NORMALIZATION_MISSET_TESTS=` plus every caller/harness classified as `A` or `A24_X`.
  - [ ] The same file contains one explicit line `FROZEN_LADDER_CONTRACT=NORMALIZED_A_OVER_C`.

  **QA Scenarios** (MANDATORY — task incomplete without these):
  ```text
  Scenario: Caller inventory is complete
    Tool: Bash
    Steps: Search the repo for `ladder3pt_2x4x1x1w(` and classify each encrypt-ladder caller by curve-parameter argument.
    Expected: Evidence file contains every current encrypt-ladder caller and no mixed/unknown contract remains unclassified.
    Evidence: .sisyphus/evidence/task-1-contract-audit.txt

  Scenario: Frozen contract is machine-searchable
    Tool: Bash
    Steps: Search the evidence file for `FROZEN_LADDER_CONTRACT=` and `PRE_NORMALIZATION_MISSET_TESTS=`.
    Expected: Both tokens exist with non-empty values.
    Evidence: .sisyphus/evidence/task-1-contract-audit.txt
  ```

  **Commit**: NO | Message: `docs(poke-lvl1): audit ladder caller contract` | Files: `.sisyphus/evidence/task-1-contract-audit.txt`

- [x] 2. Rebaseline scalar semantics on exact EA-shaped protocol inputs

  **What to do**: Using the fixed replay fixture and the frozen normalized-`A` contract, compare scalar `xDBLMUL` against the bounded scalar three-point ladder on exact 260-bit protocol inputs for both `E0` and `EA`. This task must decide whether scalar semantics already split on EA before any vector result is interpreted.
  **Must NOT do**: Do not compare vector outputs yet. Do not use same-curve-only inputs as the primary oracle. Do not widen the scalar past the protocol's 260-bit replay shape.

  **Recommended Agent Profile**:
  - Category: `deep` — Reason: this decides whether the scalar oracle is trustworthy on the failing EA-shaped inputs.
  - Skills: `[]`
  - Omitted: `git-master` — No git work.

  **Parallelization**: Can Parallel: YES | Wave 1 | Blocks: T4-T7 | Blocked By: T1

  **References**:
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-fixture.c:372` — fixed scalar replay entry.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-ladder-scalar-shape.c:92` — protocol-shape scalar matrix.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-ladder-scalar-shape.c:131` — EA-shaped `xDBLMUL` oracle.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-ladder-scalar-shape.c:153` — EA-shaped bounded scalar ladder.
  - Pattern: `src/poke/ref/pokex/poke_1way.c:457` — scalar `E0` kernel generation.
  - Pattern: `src/poke/ref/pokex/poke_1way.c:485` — scalar `EA` kernel generation.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-fixture.c:508` — replay captures `beta_scalar` checkpoints.
  - External: `https://www.rfc-editor.org/rfc/rfc7748` — compare only after using the correct curve/coordinate contract.

  **Acceptance Criteria**:
  - [ ] `ctest --test-dir build -V -R "poke-encrypt-ladder-scalar-shape.test_poke_lvl1"` prints `SCALAR_ORACLE_STATUS=` and the result is captured in `.sisyphus/evidence/task-2-scalar-semantics.txt`.
  - [ ] The evidence file explicitly states whether `EA` scalar semantics already disagree before vector comparison, using a line `EA_SCALAR_SEMANTICS=`.

  **QA Scenarios**:
  ```text
  Scenario: Scalar oracle matrix is reproducible
    Tool: Bash
    Steps: Run `ctest --test-dir build -V -R "poke-encrypt-ladder-scalar-shape.test_poke_lvl1"` twice.
    Expected: Both runs report the same `SCALAR_ORACLE_STATUS=` and `EA_SCALAR_SEMANTICS=` values.
    Evidence: .sisyphus/evidence/task-2-scalar-semantics.txt

  Scenario: EA semantics are explicitly classified
    Tool: Bash
    Steps: Search the evidence file for `EA_SCALAR_SEMANTICS=`.
    Expected: The token exists and is one of `AGREE`, `DISAGREE`, or `UNRESOLVED`.
    Evidence: .sisyphus/evidence/task-2-scalar-semantics.txt
  ```

  **Commit**: NO | Message: `test(poke-lvl1): classify EA scalar semantics` | Files: `.sisyphus/evidence/task-2-scalar-semantics.txt`

- [x] 3. Normalize the existing protocol harness family to the frozen contract

  **What to do**: Rework the existing protocol debug harnesses so they all use the frozen normalized-`A` contract, then label each harness output with `CONTRACT_STATUS=NORMALIZED_A_OVER_C`. This task covers the already-existing harnesses rather than creating new ones: `stage-kernel`, `protocol-shape`, `full-diff`, `stage-isog`, `stage-mask`, `decrypt-correlation`, and `xmul-layers` where relevant.
  **Must NOT do**: Do not create duplicate harnesses for work that existing targets already cover. Do not leave mixed `A` / `A24.X` usage anywhere in the rebased harness family.

  **Recommended Agent Profile**:
  - Category: `deep` — Reason: this is the key contract-rebase across the active debug surface.
  - Skills: `[]`
  - Omitted: `artistry` — Conventional normalization/refactor.

  **Parallelization**: Can Parallel: YES | Wave 1 | Blocks: T4-T7 | Blocked By: T1

  **References**:
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-stage-kernel.c:106` — existing vector call site to rebase.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-ladder-protocol-shape.c:116` — protocol-shaped vector call to rebase.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-full-diff.c:184` — full-diff vector call to rebase.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-stage-isog.c:120` — stage-isog vector call to rebase.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-stage-mask.c:126` — stage-mask vector call to rebase.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-decrypt-correlation.c:240` — decrypt-correlation vector call to rebase.
  - Pattern: `src/poke/ref/pokex/test/xmul-layers-test.c:713` — protocol-prefix vector call to rebase.
  - Registration: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:251` — `stage-kernel` target already exists.
  - Registration: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:291` — `protocol-shape` target already exists.
  - Registration: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:453` — `stage-isog` target already exists.
  - Registration: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:493` — `stage-mask` target already exists.
  - Registration: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:573` — `full-diff` target already exists.
  - Registration: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:613` — `decrypt-correlation` target already exists.

  **Acceptance Criteria**:
  - [ ] Every rebased harness prints `CONTRACT_STATUS=NORMALIZED_A_OVER_C` exactly once.
  - [ ] No rebased harness still passes `A24.X` into `ladder3pt_2x4x1x1w`.

  **QA Scenarios**:
  ```text
  Scenario: Rebased harnesses advertise one contract
    Tool: Bash
    Steps: Run the normalized harness family and capture stdout.
    Expected: Each updated test prints `CONTRACT_STATUS=NORMALIZED_A_OVER_C`.
    Evidence: .sisyphus/evidence/task-3-contract-rebase.txt

  Scenario: Mixed contract use is eliminated
    Tool: Bash
    Steps: Search the updated harness sources for `ladder3pt_2x4x1x1w(` call arguments.
    Expected: No rebased harness call passes `A24.X`.
    Evidence: .sisyphus/evidence/task-3-contract-rebase.txt
  ```

  **Commit**: NO | Message: `test(poke-lvl1): normalize ladder harness contract` | Files: `src/poke/ref/pokex/test/*`, `src/poke/ref/poke_lvl1/test/CMakeLists.txt`, `.sisyphus/evidence/task-3-contract-rebase.txt`

- [x] 4. Re-run the normalized protocol kernel matrix and classify the surviving mismatch

  **What to do**: After contract rebasing, run the normalized `stage-kernel`, `protocol-shape`, and `full-diff` matrix and classify the first surviving mismatch with both pre-normalization and post-normalization labels. This task must explicitly answer whether the earlier failures were caused by bad test setup alone or whether a real EA/protocol mismatch remains.
  **Must NOT do**: Do not cite pre-normalization failures as if they still represent current truth. Do not skip `full-diff`; kernel-only evidence is insufficient once the contract changes.

  **Recommended Agent Profile**:
  - Category: `unspecified-high` — Reason: focused matrix execution and evidence capture.
  - Skills: `[]`
  - Omitted: `oracle` — strategic framing already handled.

  **Parallelization**: Can Parallel: NO | Wave 2 | Blocks: T5-T7 | Blocked By: T2, T3

  **References**:
  - Test: `src/poke/ref/pokex/test/poke-encrypt-stage-kernel.c:125` — current kernel stage status token format.
  - Test: `src/poke/ref/pokex/test/poke-encrypt-ladder-protocol-shape.c:135` — current protocol-shape lane status format.
  - Test: `src/poke/ref/pokex/test/poke-encrypt-full-diff.c:179` — kernel comparison path inside full diff.
  - Baseline plan: `.sisyphus/plans/poke-ladder3pt-kernel-debug.md` — stale assumptions to replace.

  **Acceptance Criteria**:
  - [ ] `.sisyphus/evidence/task-4-rebased-matrix.txt` contains `PRE_NORMALIZATION_MISSET_TESTS=` and `POST_NORMALIZATION_KERNEL_STATUS=`.
  - [ ] The same file explicitly states one of `POST_NORMALIZATION_TEST_SETUP_ONLY`, `POST_NORMALIZATION_EA_PRECONDITION`, `POST_NORMALIZATION_SCALAR_SEMANTICS`, or `POST_NORMALIZATION_VECTOR_KERNEL`.

  **QA Scenarios**:
  ```text
  Scenario: Rebased matrix yields one post-normalization classification
    Tool: Bash
    Steps: Run `ctest --test-dir build -V -R "poke-encrypt-stage-kernel.test_poke_lvl1|poke-encrypt-ladder-protocol-shape.test_poke_lvl1|poke-encrypt-full-diff.test_poke_lvl1"`.
    Expected: Evidence file contains one `POST_NORMALIZATION_KERNEL_STATUS=` line and one final post-normalization class.
    Evidence: .sisyphus/evidence/task-4-rebased-matrix.txt

  Scenario: Rebased matrix is deterministic
    Tool: Bash
    Steps: Run the same matrix twice and compare final classification lines.
    Expected: Both runs report identical post-normalization classifications.
    Evidence: .sisyphus/evidence/task-4-rebased-matrix-rerun.txt
  ```

  **Commit**: NO | Message: `test(poke-lvl1): rebaseline protocol kernel matrix` | Files: `.sisyphus/evidence/task-4-rebased-matrix.txt`

- [x] 5. Audit EA-domain and differential-triple preconditions after normalization

  **What to do**: Validate that the `pk->EA` already normalized by `keygen()`, together with `pk->PQ3` and the replayed differential triple, stays coherent as `{P,Q,PmQ}` input for both scalar and vector paths. The task must determine whether EA failure is caused by invalid/coherently mismatched inputs rather than the kernel implementation itself, without recomputing `EA` normalization in the debug path.
  **Must NOT do**: Do not assume `pk->EA.is_A24_computed_and_normalized` alone proves correctness. Do not treat `PmQ` as trustworthy unless the triple is validated directly. Do not renormalize `EA` again from `(A:C)` during replay.

  **Recommended Agent Profile**:
  - Category: `deep` — Reason: this is the main non-SIMD alternative explanation after contract cleanup.
  - Skills: `[]`
  - Omitted: `frontend-ui-ux` — Irrelevant.

  **Parallelization**: Can Parallel: YES | Wave 2 | Blocks: T7 | Blocked By: T4

  **References**:
  - Pattern: `src/poke/ref/pokex/poke.c:371` — `pk->EA.is_A24_computed_and_normalized = false` despite stored field updates.
  - Pattern: `src/poke/ref/pokex/poke.c:472` — EA 3-torsion basis conversion into vector path.
  - Pattern: `src/poke/ref/pokex/poke_1way.c:478` — scalar EA isogeny curve usage.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-fixture.c:394` — replay already checks `EA.C == 1`.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-fixture.c:473` — scalar EA kernel oracle in replay fixture.
  - Pattern: `src/poke/ref/pokex/test/poke-encrypt-stage-kernel.c:76` — EA scalar comparison target.

  **Acceptance Criteria**:
  - [ ] `.sisyphus/evidence/task-5-ea-preconditions.txt` contains `EA_DOMAIN_STATUS=` and `EA_DIFF_TRIPLE_STATUS=`.
  - [ ] The file explicitly says whether EA inputs are valid/coherent under the normalized-curve contract.

  **QA Scenarios**:
  ```text
  Scenario: EA domain validity is classified
    Tool: Bash
    Steps: Run the dedicated EA precondition audit harness/commands.
    Expected: Evidence file contains `EA_DOMAIN_STATUS=` with `VALID`, `INVALID`, or `INCONSISTENT`.
    Evidence: .sisyphus/evidence/task-5-ea-preconditions.txt

  Scenario: Differential triple coherence is classified
    Tool: Bash
    Steps: Check the same evidence file for the differential-triple token.
    Expected: Evidence file contains `EA_DIFF_TRIPLE_STATUS=` with a non-empty classification.
    Evidence: .sisyphus/evidence/task-5-ea-preconditions.txt
  ```

  **Commit**: NO | Message: `test(poke-lvl1): audit EA ladder preconditions` | Files: `.sisyphus/evidence/task-5-ea-preconditions.txt`

- [x] 6. Re-interpret lane swap and lane decouple only after contract cleanup

  **What to do**: Re-run the existing `lane-swap` and `lane-decouple` harnesses under the normalized contract and classify whether any residual failure follows lane index, follows EA payload data, or disappears entirely after normalization. This task exists to confirm whether lane mechanics remain relevant after the caller contract is fixed.
  **Must NOT do**: Do not use pre-normalization lane results in the final verdict. Do not elevate lane-index hypotheses if EA payload data still dominates after rebasing.

  **Recommended Agent Profile**:
  - Category: `unspecified-high` — Reason: targeted post-normalization classification.
  - Skills: `[]`
  - Omitted: `artistry` — Not needed.

  **Parallelization**: Can Parallel: YES | Wave 2 | Blocks: T7 | Blocked By: T4

  **References**:
  - Test: `src/poke/ref/pokex/test/poke-encrypt-ladder-lane-swap.c:167` — existing mode-A/mode-B comparison.
  - Test: `src/poke/ref/pokex/test/poke-encrypt-ladder-lane-decouple.c:199` — existing E0_E0 / EA_EA / E0_EA comparison.
  - Registration: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:333` — lane-swap target already exists.
  - Registration: `src/poke/ref/poke_lvl1/test/CMakeLists.txt:373` — lane-decouple target already exists.
  - Evidence: `.sisyphus/evidence/task-4-rebased-matrix.txt` — rebased protocol result to compare against post-normalization lane behavior.

  **Acceptance Criteria**:
  - [ ] `.sisyphus/evidence/task-6-lane-recheck.txt` contains `POST_NORMALIZATION_LANE_SWAP_RESULT=` and `POST_NORMALIZATION_LANE_DECOUPLE_RESULT=`.
  - [ ] The evidence explicitly states whether lane-index mechanics still matter after normalization.

  **QA Scenarios**:
  ```text
  Scenario: Lane-swap result is rebased
    Tool: Bash
    Steps: Run `ctest --test-dir build -V -R "poke-encrypt-ladder-lane-swap.test_poke_lvl1"`.
    Expected: Evidence file contains `POST_NORMALIZATION_LANE_SWAP_RESULT=`.
    Evidence: .sisyphus/evidence/task-6-lane-recheck.txt

  Scenario: Lane-decouple result is rebased
    Tool: Bash
    Steps: Run `ctest --test-dir build -V -R "poke-encrypt-ladder-lane-decouple.test_poke_lvl1"`.
    Expected: Evidence file contains `POST_NORMALIZATION_LANE_DECOUPLE_RESULT=`.
    Evidence: .sisyphus/evidence/task-6-lane-recheck.txt
  ```

  **Commit**: NO | Message: `test(poke-lvl1): recheck lane hypotheses after contract cleanup` | Files: `.sisyphus/evidence/task-6-lane-recheck.txt`

- [x] 7. Write the final problem-summary document and explicit verdict

  **What to do**: Produce both a machine-searchable summary and a human-readable markdown summary that answer the user's actual question: which tests were set incorrectly, why same-curve `E0` coverage can pass, and what the remaining post-normalization verdict is. The markdown summary must be concise, evidence-backed, and suitable to hand off directly to the executor.
  **Must NOT do**: Do not leave the answer as scattered evidence files. Do not state “kernel bug” unless T2, T5, and T6 no longer offer a non-kernel explanation.

  **Recommended Agent Profile**:
  - Category: `writing` — Reason: evidence synthesis and final explanation.
  - Skills: `[]`
  - Omitted: `git-master` — Not relevant.

  **Parallelization**: Can Parallel: NO | Wave 2 | Blocks: none | Blocked By: T4, T5, T6

  **References**:
  - Evidence: `.sisyphus/evidence/task-1-contract-audit.txt` — pre-normalization mis-set tests.
  - Evidence: `.sisyphus/evidence/task-2-scalar-semantics.txt` — scalar EA semantics.
  - Evidence: `.sisyphus/evidence/task-3-contract-rebase.txt` — normalized harness contract.
  - Evidence: `.sisyphus/evidence/task-4-rebased-matrix.txt` — post-normalization matrix result.
  - Evidence: `.sisyphus/evidence/task-5-ea-preconditions.txt` — EA-domain and triple status.
  - Evidence: `.sisyphus/evidence/task-6-lane-recheck.txt` — post-normalization lane interpretation.
  - Pattern: `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:201` — same-curve sanity label to explain scope.

  **Acceptance Criteria**:
  - [ ] `.sisyphus/evidence/task-7-problem-summary.txt` contains `PRE_NORMALIZATION_MISSET_TESTS=` and `POST_NORMALIZATION_VERDICT=`.
  - [ ] `.sisyphus/evidence/task-7-problem-summary.md` exists and includes one sentence explicitly answering whether the mismatch was caused by bad test setup, real kernel failure, or both in sequence.
  - [ ] The summary explicitly explains why `ladder3pt-compare` on `E0` can pass while protocol-shaped EA replay fails.

  **QA Scenarios**:
  ```text
  Scenario: Final summary is machine-searchable
    Tool: Bash
    Steps: Search `.sisyphus/evidence/task-7-problem-summary.txt` for the final tokens.
    Expected: Both `PRE_NORMALIZATION_MISSET_TESTS=` and `POST_NORMALIZATION_VERDICT=` exist with non-empty values.
    Evidence: .sisyphus/evidence/task-7-problem-summary.txt

  Scenario: Final markdown summary resolves the user's question
    Tool: Bash
    Steps: Read `.sisyphus/evidence/task-7-problem-summary.md`.
    Expected: The file explicitly states which tests were mis-set and what the remaining verdict is after normalization.
    Evidence: .sisyphus/evidence/task-7-problem-summary.md
  ```

  **Commit**: NO | Message: `docs(poke-lvl1): summarize ladder kernel test drift and verdict` | Files: `.sisyphus/evidence/task-7-problem-summary.txt`, `.sisyphus/evidence/task-7-problem-summary.md`

## Final Verification Wave (4 parallel agents, ALL must APPROVE)
- [ ] F1. Plan Compliance Audit — oracle
- [ ] F2. Code Quality Review — unspecified-high
- [ ] F3. Real Manual QA — unspecified-high
- [ ] F4. Scope Fidelity Check — deep

## Commit Strategy
- Do not commit until the normalized contract audit, scalar-semantics classification, and final summary all agree on the same post-normalization story.
- Prefer one commit for harness normalization and evidence generation, then one optional follow-up commit for summary-only cleanup if the executor wants separation.
- Suggested style: `test(poke-lvl1): rebaseline ladder kernel debug contract`

## Success Criteria
- The executor can say exactly which current tests were mis-set before normalization.
- The executor can prove whether EA scalar semantics already diverge on protocol-shaped inputs or not.
- No one can mistake same-curve `E0` sanity coverage for proof of mixed-lane protocol correctness.
- The final summary answers the user's test-setup question directly and leaves zero judgment calls for the implementation agent.
