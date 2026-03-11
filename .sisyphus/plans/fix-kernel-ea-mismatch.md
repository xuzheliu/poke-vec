# Fix KERNEL_EA Mismatch in Encrypt Path

## TL;DR
> **Summary**: Fix the earliest failing stage in POKE encryption path where `FIRST_MISMATCH_STAGE=KERNEL_EA` was identified, specifically the EA kernel generation.
> **Deliverables**:
> - Fixed EA kernel generation in encrypt path
> - Resolution of ROOT_CAUSE=MULTIPLE_FACTORS
> - All encrypt stage tests passing
> - End-to-end encrypt test passing
> **Effort**: Large
> **Parallel**: NO
> **Critical Path**: T1 -> T2 -> T3 -> T4

## Context

### Original Finding
Debug plan `poke-encrypt-debug-plan` identified:
- `FIRST_MISMATCH_STAGE=KERNEL_EA` - earliest failure at EA kernel
- `ROOT_CAUSE=MULTIPLE_FACTORS` - several issues contribute
- `CORRELATION=NO_FAIL` - decrypt can succeed despite encrypt mismatch
- Failure at: `ladder3pt_2x4x1x1w` for `pk->PQ3` on `pk->EA`

### The Problem
The encryption path fails at the EA kernel generation stage. The vector `ladder3pt_2x4x1x1w` produces incorrect results for EA-side inputs, while the scalar oracle `xDBLMUL` produces correct results.

Stages identified:
- KERNEL_E0: PASS
- KERNEL_EA: FAIL ← Earliest failure
- ISOG_EB_CURVE: Affected by upstream
- ISOG_EAB_CURVE: Affected by upstream
- etc.

### Must Fix
- EA kernel generation must match scalar oracle
- All downstream stages must then align
- Full encrypt path must work end-to-end

## Work Objectives

### Core Objective
Fix the EA kernel generation in POKE encrypt path so `FIRST_MISMATCH_STAGE=NONE` and all encrypt stages pass.

### Deliverables
- Fixed EA kernel generation
- All encrypt stage differential tests passing
- Full encrypt end-to-end test passing
- Deterministic, reproducible results

### Definition of Done
- `poke-encrypt-stage-kernel.test_poke_lvl1` shows `KERNEL_EA` PASS
- `poke-encrypt-full-diff.test_poke_lvl1` shows `FIRST_MISMATCH_STAGE=NONE`
- `poke-encrypt-decrypt-correlation.test_poke_lvl1` shows successful decrypt
- All existing tests still pass

### Must Have
- Correct EA kernel computation
- Matching scalar oracle results
- All encrypt stages aligned
- No regression in decrypt

### Must NOT Have
- Changes to decrypt side (unless necessary)
- Breaking API changes
- Workarounds that don't fix root cause

## TODOs

- [ ] 1. Verify ladder3pt fix resolves KERNEL_EA

  **What to do**: Check if the ladder3pt EA-side fix (from fix-ladder3pt-ea-failure plan) resolves the KERNEL_EA mismatch in encrypt path. Run encrypt tests to verify.
  
  **Must NOT do**: Do not proceed if ladder3pt fix alone doesn't resolve the issue.
  
  **References**:
  - `poke-encrypt-stage-kernel.test_poke_lvl1`
  - `.sisyphus/evidence/task-4-kernel.txt`
  
  **Acceptance Criteria**:
  - If ladder3pt fix resolves: document and verify
  - If not: identify remaining issues
  - Evidence file: `.sisyphus/evidence/fix-kernel-ea-analysis.txt`

- [ ] 2. Fix any remaining EA kernel issues

  **What to do**: If ladder3pt fix alone doesn't fully resolve KERNEL_EA, identify and fix remaining issues. May involve:
  - Input preparation for EA kernel
  - Scalar/coefficient handling
  - Output processing
  
  **Must NOT do**: Do not duplicate ladder3pt fix. Do not skip verification.
  
  **References**:
  - Analysis from T1
  - `src/poke/ref/pokex/poke.c:480` - kernel generation call site
  
  **Acceptance Criteria**:
  - EA kernel generates correctly
  - Matches scalar oracle
  - Evidence file: `.sisyphus/evidence/fix-kernel-ea-remaining.txt`

- [ ] 3. Verify all encrypt stages align

  **What to do**: After KERNEL_EA fix, verify all downstream encrypt stages:
  - ISOG_EB_CURVE, ISOG_EAB_CURVE
  - ISOG_EB_POINTS, ISOG_EAB_POINTS
  - XMUL_EB_PQ2, XMUL_EAB_PQ2
  - PAQ_EB, PAQ_EAB
  - TAIL stages
  - CT_FIELD stages
  
  **Must NOT do**: Do not assume fix propagates. Verify each stage.
  
  **Acceptance Criteria**:
  - All stage tests pass
  - `FIRST_MISMATCH_STAGE=NONE`
  - Full encrypt differential passes
  - Evidence file: `.sisyphus/evidence/fix-kernel-ea-stages.txt`

- [ ] 4. Verify end-to-end encrypt and decrypt

  **What to do**: Run full end-to-end test with correlation check:
  - `poke-encrypt-full-diff.test_poke_lvl1`
  - `poke-encrypt-decrypt-correlation.test_poke_lvl1`
  - Verify ciphertext decrypts successfully
  
  **Must NOT do**: Do not accept fix if decrypt fails.
  
  **Acceptance Criteria**:
  - Full encrypt path works
  - Decrypt succeeds
  - `CORRELATION` shows expected behavior
  - Evidence file: `.sisyphus/evidence/fix-kernel-ea-e2e.txt`

## Execution Strategy

### Sequential Execution Required
Tasks have dependencies:
- T2 depends on T1 results
- T3 depends on T2
- T4 depends on T3

### Agent Profile
- Category: `deep` - complex multi-stage crypto path
- Skills: `[]` - system-level debugging

## Success Criteria
- `FIRST_MISMATCH_STAGE=NONE`
- `ROOT_CAUSE` resolved
- Full encrypt path works
- Decrypt succeeds
- All tests pass
