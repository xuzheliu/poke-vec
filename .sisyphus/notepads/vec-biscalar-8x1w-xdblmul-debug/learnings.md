# Debug Analysis: vec_biscalar_8x1w vs xDBLMUL

## Executive Summary

Debug analysis for vectorized biscalar multiplication (`vec_biscalar_8x1w` / `xDBLMUL_8x1x1x1w`) vs scalar reference (`xDBLMUL`) in poke_lvl1.

**Status**: Root cause narrowed to curve evaluation loop (not recoding)

## Critical Findings

### 1. Recoding is CORRECT ✓
- Scalar and vector recoding produce identical digit streams
- Same sigma evolution
- Same r_table values for all KAT vectors

**Evidence**: Task 6 recoding comparison shows PASS for all test vectors

### 2. Curve Evaluation DIVERGES ✗
- Same inputs → different outputs
- Issue is in xDBL/xADD operations or accumulator management
- Not a final-selection-only issue

### 3. Parity Pattern
- Mixed parity: PASS
- Both-odd: FAIL
- Both-even: FAIL

This suggests the issue is related to how the ladder handles non-mixed parity cases, possibly in accumulator initialization or the swap/commit logic.

## Implementation Progress

### Completed
- [x] Task 1: Isolated test target (`biscalar-8x.test_poke_lvl1`)
- [x] Task 2: KAT vectors (8 test cases covering all parity classes)
- [x] Task 4: Parity selection fix (swapped masks in final selection)
- [x] Task 5: Bitlength alignment (SCALAR_BITS=432, TOP_BITS=48)
- [x] Task 6: Recoding comparison (proven identical)

### Attempted But Insufficient
- Parity selection fix alone didn't resolve issue
- Bitlength alignment alone didn't resolve issue

## Files Modified

1. `src/ec/ref/poke_lvl1/test/biscalar-8x-test.c` - New test file with:
   - KAT test vectors
   - Recoding comparison functions
   - Capture/replay on mismatch

2. `src/ec/ref/poke_lvl1/test/CMakeLists.txt` - Added test target

3. `src/ec/ref/poke_ecx/curve.c` - Attempted fixes:
   - Swapped mask_both_odd/mask_both_even in final selection
   - Changed SCALAR_BITS from 431 to BITS macro
   - TOP_BITS now 48 instead of 47

## Key Code Locations

### Scalar Reference
- `src/ec/ref/poke_ecx/ec.c:xDBLMUL` (line 340)
- Recoding: lines 377-402
- Evaluation loop: lines 426-457
- Final selection: lines 459-464

### Vector Implementation
- `src/ec/ref/poke_ecx/curve.c:xDBLMUL_8x1x1x1w` (line 466)
- Recoding: lines 490-592
- Evaluation loop: lines 632-678
- Final selection: lines 688-690

## Next Steps (If Continuing)

### Option 1: Step-Trace (Task 7)
Add per-iteration tracing in evaluation loop to find first divergence:
- Capture R[0], R[1], R[2] at iterations: top, top-10, top-20, ..., 0
- Compare scalar vs vector projective coordinates
- Identify exact iteration where divergence begins

### Option 2: Audit xDBL/xADD
Compare scalar and vector xDBL/xADD implementations:
- Scalar: `src/ec/ref/poke_ecx/ec.c:xDBLADD`
- Vector: `src/ec/ref/poke_ecx/curve.c:xDBL_8x1x1x1w`, `xADD_8x1x1x1w`

### Option 3: Check F1/F2 Handling
The diagonal differences F1/F2 swap logic may differ between scalar and vector:
- Scalar swaps DIFF2a/DIFF2b based on h&1
- Vector swaps F1/F2 based on mask_h_bit0

## Test Commands

```bash
# Build
cd build && make -j4 biscalar-8x.test_poke_lvl1

# Run KAT tests only
./src/ec/ref/poke_lvl1/test/biscalar-8x.test_poke_lvl1 0

# Run with random tests
./src/ec/ref/poke_lvl1/test/biscalar-8x.test_poke_lvl1 5

# Full output
./src/ec/ref/poke_lvl1/test/biscalar-8x.test_poke_lvl1 3 2>&1 | tee test.log
```

## Evidence Files

- `.sisyphus/evidence/task-1-biscalar-test-target.log` - Test creation
- `.sisyphus/evidence/task-2-biscalar-kats.log` - KAT results
- `.sisyphus/evidence/task-6-recoding-only.log` - Critical finding (recoding matches)

## Conclusion

The debug infrastructure is now robust with:
1. Deterministic KAT tests
2. Recoding verification
3. Capture/replay for mismatches
4. Clear isolation of bug to curve evaluation

The remaining issue is in the ladder evaluation loop (xDBL/xADD operations or accumulator management), not in integer recoding.
