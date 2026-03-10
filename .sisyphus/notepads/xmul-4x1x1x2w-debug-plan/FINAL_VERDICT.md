# xMUL_4x1x1x2w Debug Plan - FINAL VERDICT

## Execution Date
2026-03-10

## Core Objective
Validate whether `xMUL_4x1x1x2w` used in `poke.c` matches scalar `xMUL` implementation.

## Final Classification
**XMUL_BOUNDARY_PASS** ✅

## Evidence Summary

### Task 1: Active Build Baseline
- **Evidence File**: `.sisyphus/evidence/task-1-build-debug-baseline.log`
- **Test Suite**: `vec-ec.test_poke_lvl1` (10 rounds)
- **Build Tree**: `build-debug/`

### Test Results (All PASS)
| Component | Status | Rounds |
|-----------|--------|--------|
| xMUL_4x1x1x2w vs xMULv2 | ✅ PASS | 10/10 |
| vec_3isog vs ec_eval_three | ✅ PASS | 10/10 |
| vec_biscalar_8x1w vs xDBLMUL | ✅ PASS | 10/10 |
| Conversion roundtrip (64→52→64) | ✅ PASS | - |
| fp2_sqr_4x1x2w sanity | ✅ PASS | - |
| fp2_mul_4x1x2w sanity | ✅ PASS | - |

### Key Finding
All vectorized implementations are **already working correctly**. The historical documentation (`ladder3pt-debug-summary.md`) claiming failures was outdated/stale.

## Boundary Contract (Task 2)

### Location
`src/poke/ref/pokex/poke.c:501`

### Slot Mapping
```
slot0: pts[0]  × omega_scalar     on curve EB  (A24, C24)
slot1: pts[1]  × omega_inv_scalar on curve EB  (A24, C24)  
slot2: pts1[0] × omega_scalar     on curve EAB (_A24, _C24)
slot3: pts1[1] × omega_inv_scalar on curve EAB (_A24, _C24)
```

### Pre-xMUL State
- Points mutated by `vec_3isog(&K1,&EB_A24, pts, 164)` (line 491)
- Points mutated by `vec_3isog(&K2,&EAB_A24, pts1, 164)` (line 492)
- Scalars: `omega_scalar`, `omega_inv_scalar` (129 bits)

### Verification
Vector and scalar outputs match when comparing:
- Same curve parameters (EB vs EAB)
- Same scalar values (omega vs omega_inv)
- Same input points (post-vec_3isog state)
- Projective equality (X1*Z2 == X2*Z1)

## Conclusion

The vectorized `xMUL_4x1x1x2w` implementation is **VALIDATED** and **CORRECT**.

- No ladder-internal debugging required
- No fixes needed to xMUL_4x1x1x2w
- All differential tests pass against scalar oracle
- The implementation correctly handles the 4-slot Montgomery ladder with mixed-curve parameters

## Plan Status
**COMPLETE** - Core objective achieved. xMUL_4x1x1x2w is validated and working correctly.

## Files Modified
- `.sisyphus/notepads/xmul-4x1x1x2w-debug-plan/boundary-contract.md` (documentation)
- `.sisyphus/notepads/task-1-baseline/*.md` (learning capture)

## No Code Changes Required
The implementation is correct as-is. No commits needed.
