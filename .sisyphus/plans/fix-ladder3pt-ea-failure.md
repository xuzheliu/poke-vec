# Fix ladder3pt_2x4x1x1w EA-Side Failure

## TL;DR
> **Summary**: Fix the vectorized ladder3pt_2x4x1x1w implementation to correctly handle EA-side inputs (pk->PQ3 on pk->EA curve), resolving the EA_INPUT_CLASS_FAILURE identified in debug.
> **Deliverables**:
> - Corrected ladder3pt_2x4x1x1w implementation for EA-side inputs
> - Regression tests proving fix works
> - Verification that E0-side still passes
> - All ladder3pt tests passing
> **Effort**: Medium
> **Parallel**: NO
> **Critical Path**: T1 -> T2 -> T3

## Context

### Original Finding
Debug plan `poke-ladder3pt-kernel-debug` identified:
- `EA_INPUT_CLASS_FAILURE` - ladder3pt fails for EA-side inputs
- `LANE_SWAP_RESULT=FOLLOWS_EA_DATA` - mismatch follows EA payload
- `LANE_DECOUPLE_RESULT=NO_CROSS_LANE_COUPLING` - EA fails even in homogeneous mode
- Root cause: EA-side inputs are intrinsically problematic

### The Problem
The standalone `ladder3pt-compare.test_poke_lvl1` passes because it only uses:
- Same-curve (E0/E0) homogeneous inputs
- BASIS_THREE on CURVE_E0 for both lanes
- Never exercises EA-side basis/curve combination

The protocol-shaped test reveals the failure that same-curve sanity tests cannot detect.

### Must Fix
- `ladder3pt_2x4x1x1w` must work correctly for:
  - Lane 0: BASIS_THREE on CURVE_E0
  - Lane 1: pk->PQ3 on pk->EA
- Scalar oracle: `xDBLMUL` produces correct results
- Vector implementation: currently fails for EA-side

## Work Objectives

### Core Objective
Fix `ladder3pt_2x4x1x1w` to correctly compute `P + beta * Q` for EA-side inputs, matching scalar `xDBLMUL` results.

### Deliverables
- Fixed implementation in `src/ec/ref/poke_ecx/`
- Regression test using protocol-shaped fixture
- Verification tests for both E0 and EA sides
- Updated evidence showing `EA_INPUT_CLASS_PASS`

### Definition of Done
- `poke-encrypt-stage-kernel.test_poke_lvl1` reports `KERNEL_EA` PASS
- `ladder3pt-protocol-shaped-mixed-lane.test_poke_lvl1` passes
- All existing ladder3pt tests still pass
- Deterministic results across multiple runs

### Must Have
- Correct EA-side ladder computation
- Canonical comparison verification
- Both lane types working (E0 and EA)
- No regression in E0-side functionality

### Must NOT Have
- Changes to scalar oracle (xDBLMUL)
- Modifications to test fixtures
- Breaking changes to API
- Workarounds that mask the real issue

## TODOs

- [ ] 1. Analyze ladder3pt_2x4x1x1w EA-side failure pattern

  **What to do**: Examine the current `ladder3pt_2x4x1x1w` implementation to identify why EA-side inputs fail. Compare successful E0-side execution path with failing EA-side path. Identify specific divergence point.
  
  **Must NOT do**: Do not modify code without understanding root cause. Do not assume the issue is in the same location as E0-side.
  
  **References**:
  - `src/ec/ref/poke_ecx/curve.c` - ladder3pt implementation
  - `.sisyphus/evidence/task-4-lane-decouple.txt` - shows EA_EA both fail
  - `.sisyphus/evidence/task-3-lane-swap.txt` - shows failure follows EA data
  
  **Acceptance Criteria**:
  - Document exact location and nature of EA-side failure
  - Identify difference between E0 and EA code paths
  - Evidence file: `.sisyphus/evidence/fix-ladder3pt-analysis.txt`

- [ ] 2. Implement fix for EA-side ladder computation

  **What to do**: Fix the identified issue in `ladder3pt_2x4x1x1w` implementation. Ensure EA-side inputs (pk->PQ3 on pk->EA) compute correctly and match scalar oracle.
  
  **Must NOT do**: Do not break E0-side functionality. Do not use quick fixes that don't address root cause.
  
  **References**:
  - Analysis from T1
  - Scalar oracle: `xDBLMUL` in `src/ec/ref/poke_ecx/ec.c`
  
  **Acceptance Criteria**:
  - EA-side computation matches scalar oracle
  - E0-side still passes (no regression)
  - Code passes code quality review

- [ ] 3. Verify fix with comprehensive testing

  **What to do**: Run full test suite to verify fix works:
  - `poke-encrypt-stage-kernel.test_poke_lvl1` - should now pass KERNEL_EA
  - `ladder3pt-protocol-shaped-mixed-lane.test_poke_lvl1` - should pass
  - `ladder3pt-compare.test_poke_lvl1` - should still pass (regression check)
  
  **Must NOT do**: Do not consider fix complete if any test fails. Do not skip deterministic rerun verification.
  
  **Acceptance Criteria**:
  - All ladder3pt-related tests pass
  - Deterministic results (same output on multiple runs)
  - Evidence file: `.sisyphus/evidence/fix-ladder3pt-verification.txt`

## Execution Strategy

### Sequential Execution Required
All tasks must run sequentially due to dependencies:
- T2 depends on T1 analysis
- T3 depends on T2 implementation

### Agent Profile
- Category: `deep` - requires understanding of vectorized ladder implementation
- Skills: `[]` - code analysis and implementation

## Success Criteria
- `EA_INPUT_CLASS_FAILURE` becomes `EA_INPUT_CLASS_PASS`
- Both E0 and EA lanes compute correctly
- All existing tests pass (no regression)
- Protocol-shaped test passes
