# Fix vec_biscalar_8x1w After xMUL Validation

## TL;DR
> **Summary**: Fix `vec_biscalar_8x1w` implementation, which was identified as the actual fault location after `xMUL_4x1x1x2w` was validated as correct.
> **Deliverables**:
> - Corrected vec_biscalar_8x1w implementation
> - Bisected and fixed first divergent step
> - All xMUL and vec_biscalar tests passing
> - Evidence of correctness vs scalar oracle
> **Effort**: Medium-High
> **Parallel**: NO
> **Critical Path**: T1 -> T2 -> T3

## Context

### Original Finding
Debug plan `xmul-4x1x1x2w-debug-plan` validated:
- `XMUL_BOUNDARY_PASS` - xMUL_4x1x1x2w is CORRECT
- `XMUL_VALIDATED_SHIFT_UPSTREAM` - fault is elsewhere
- `FIRST_NONXMUL_BOUNDARY: vec_biscalar_8x1w_vs_xDBLMUL`

### The Problem
xMUL itself works correctly (all 4 lanes pass: EB/w1, EB/w2, EAB/w1, EAB/w2).
The fault is in `vec_biscalar_8x1w` which is called after xMUL in the protocol:
```c
// From poke.c:528
vec_biscalar_8x1w(...);  // This is where failure occurs
```

### Must Fix
- `vec_biscalar_8x1w` must correctly compute scalar multiplication
- Must match scalar `xDBLMUL` oracle
- Used for post-xMUL tail processing

## Work Objectives

### Core Objective
Fix `vec_biscalar_8x1w` to correctly compute scalar multiplication, matching the scalar oracle and validating the xMUL boundary.

### Deliverables
- Fixed vec_biscalar_8x1w implementation
- Instrumented debug version to identify exact failure point
- Regression tests proving fix
- Updated evidence showing vec_biscalar tests pass

### Definition of Done
- `xmul-layers-test_poke_lvl1` reports all lanes PASS
- `vec-ec.test_poke_lvl1` vec_biscalar section passes
- `poke-encrypt-vec-tail.test_poke_lvl1` passes
- Deterministic results across runs

### Must Have
- Correct vec_biscalar_8x1w computation
- Match scalar oracle results
- All xMUL-dependent tests passing
- No regression in xMUL (already validated)

### Must NOT Have
- Changes to xMUL_4x1x1x2w (already validated)
- Breaking changes to API
- Workarounds that don't address root cause

## TODOs

- [ ] 1. Instrument vec_biscalar_8x1w to identify failure point

  **What to do**: Add diagnostic instrumentation to `vec_biscalar_8x1w` to compare vector state against scalar oracle at each step. Identify the first divergent bit position, lane, and operation.
  
  **Must NOT do**: Do not modify production code yet. Use test-only instrumentation.
  
  **References**:
  - `src/poke/ref/pokex/poke.c:528` - vec_biscalar call site
  - `src/ec/ref/poke_ecx/curve.c` - implementation location
  - `.sisyphus/evidence/task-4-xmul-boundary-classification.txt` - shows xMUL passes
  
  **Acceptance Criteria**:
  - Identify first divergent step (bit index, lane, operator)
  - Document failure pattern
  - Evidence file: `.sisyphus/evidence/fix-vec-biscalar-bisect.txt`

- [ ] 2. Implement fix for vec_biscalar_8x1w

  **What to do**: Fix the identified issue in `vec_biscalar_8x1w`. Ensure it correctly computes scalar multiplication and matches the scalar oracle.
  
  **Must NOT do**: Do not break xMUL (which is validated). Do not use quick fixes.
  
  **References**:
  - Bisection results from T1
  - Scalar oracle pattern from debug plan
  
  **Acceptance Criteria**:
  - Vector computation matches scalar oracle
  - xMUL boundary still validates
  - Code passes quality review

- [ ] 3. Verify fix with comprehensive testing

  **What to do**: Run full test suite:
  - `xmul-layers-test_poke_lvl1` - should show all lanes PASS
  - `vec-ec.test_poke_lvl1` - vec_biscalar section should pass
  - `poke-encrypt-vec-tail.test_poke_lvl1` - should pass
  
  **Must NOT do**: Do not consider fix complete if any test fails.
  
  **Acceptance Criteria**:
  - All vec_biscalar-related tests pass
  - xMUL validation still holds
  - Deterministic results
  - Evidence file: `.sisyphus/evidence/fix-vec-biscalar-verification.txt`

## Execution Strategy

### Sequential Execution Required
Tasks depend on previous findings:
- T2 depends on T1 bisection
- T3 depends on T2 implementation

### Agent Profile
- Category: `deep` - requires surgical precision in crypto code
- Skills: `[]` - debugging and implementation

## Success Criteria
- `vec_biscalar_8x1w` computes correctly
- All xMUL-dependent tests pass
- xMUL validation preserved
- Protocol encrypt path progresses past vec_biscalar stage
