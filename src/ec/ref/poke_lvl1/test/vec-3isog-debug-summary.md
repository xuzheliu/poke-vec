# vec_3isog Debug Summary

**Date**: 2026-03-06  
**Status**: ✅ RESOLVED - vec_3isog passes 10/10 tests

---

## Problem Statement

The `vec_3isog` (vectorized 3-isogeny) function was outputting all zeros, causing test failures in `vec-ec.test_poke_lvl1`.

---

## Root Causes Identified

### 1. xTPL Z=0 Bug (Fixed)

**Location**: `src/ec/ref/poke_ecx/curve.c` - `xTPL_1x2x2x2w()` function

**Issue**: The vectorized xTPL function was using the wrong curve parameter format:
- Was using: `C24_A24plus = (A+2C, 4C)` directly
- Should use: `A3 = (A+2C, A-2C)` where `A-2C = (A+2C) - 4C`

**Fix**: Modified `xTPL_1x2x2x2w()` to correctly compute A3 from C24_A24plus:
```c
fp2_copy(&a3.x, &a24plus_c24_64.x);        // A+2C
fp2_sub(&a3.z, &a24plus_c24_64.x, &a24plus_c24_64.z);  // (A+2C) - 4C = A-2C
xTPL(&q64, &p64, &a3);  // Use scalar xTPL with correct A3
```

### 2. Test Bug - Duplicate Function Call (Fixed)

**Location**: `src/ec/ref/poke_lvl1/test/vec-ec-test.c` - `test_3isog()` function

**Issue**: The test was calling `vec_3isog()` **TWICE** (lines 511 and 521) but the scalar `ec_eval_three()` only **ONCE**.

The second call to `vec_3isog` used the already-modified outputs from the first call, causing a mismatch with the scalar reference.

**Fix**: Removed the duplicate `vec_3isog` call.

---

## Changes Made

### File 1: `src/ec/ref/poke_ecx/curve.c`

Modified `xTPL_1x2x2x2w()` function to correctly compute A3 parameters:
- Extracts 52-bit values to 64-bit
- Computes A3 = (A+2C, A-2C) from C24_A24plus = (A+2C, 4C)
- Calls scalar `xTPL()` for accurate computation
- Converts result back to 52-bit format

### File 2: `src/ec/ref/poke_lvl1/test/vec-ec-test.c`

Removed duplicate `vec_3isog` call in `test_3isog()` function.

---

## Test Results

### Before Fix
```
Test Summary:
  vec_3isog:           0/10 passed (all-zero outputs)
```

### After Fix
```
Test Summary:
  vxadd_2x4x1x1w:      10/10 passed ✓
  xMUL_4x1x1x2w:       10/10 passed ✓
  ladder3pt_2x4x1x1w:  10/10 passed ✓
  vec_3isog:           10/10 passed ✓
```

---

## Verification

Run the test to verify:
```bash
cd build-debug
./src/ec/ref/poke_lvl1/test/vec-ec.test_poke_lvl1 10
```

All tests should pass with `vec_3isog: 10/10 passed`.

---

## Related Tests

- `vec-ec.test_poke_lvl1`: Main test file
- `ladder3pt-deep.test_poke_lvl1`: Deep verification of ladder operations
- `poke-test_poke_lvl1`: Full protocol test

---

## Notes

- The Z coordinate is no longer all-zero (confirmed in traces)
- Both scalar and vector implementations now produce identical results
- The fix ensures correct A3 parameter computation for Montgomery curve operations
