# POKE Vector Test Audit Matrix

## Summary

This document classifies existing `poke_lvl1` vectorized encryption-path tests based on their trustworthiness and coverage of real `poke.c` scenarios.

## Test Classification Definitions

- **trusted differential**: Test uses scalar/reference oracle from pristine inputs and checks semantic equality (not "no crash" or degradation signals)
- **diagnostic only**: Test uses degradation signals, localization-only checks, or debugging features; useful for regression detection but not correctness proof
- **smoke only**: Test only verifies round-trip success or "no crash"; no oracle comparison

## Audit Matrix

### 1. vec-ec.test_poke_lvl1

| Attribute | Value |
|-----------|-------|
| **Classification** | trusted differential |
| **Routines Covered** | `vec_3isog`, `xMUL_4x1x1x2w`, `vxadd_2x4x1x1w`, `ladder3pt_2x4x1x1w`, `vec_biscalar_8x1w` |
| **Oracle Source** | Scalar implementations: `ec_eval_three`, `xMULv2`, `xADD`, `ec_ladder3pt`, `xDBLMUL` |
| **Inputs Match poke.c?** | Partial - Uses precomputed BASIS points (BASIS_EVEN, BASIS_THREE, BASIS_C) rather than actual protocol-derived points |
| **Known Risks** | Prior bug: duplicate `vec_3isog()` call in same branch (fixed in current version). Uses random inputs which may not cover edge cases. |
| **Current Status** | ✅ PASS - All 5 routines pass 10/10 rounds |
| **Remaining Gap** | Does not test actual `poke.c` tail semantics with real slot duplication pattern for `vec_biscalar_8x1w` |

### 2. ladder3pt-compare.test_poke_lvl1

| Attribute | Value |
|-----------|-------|
| **Classification** | trusted differential |
| **Routines Covered** | `ladder3pt_2x4x1x1w` |
| **Oracle Source** | `ec_ladder3pt` (scalar) |
| **Inputs Match poke.c?** | Partial - Uses BASIS_THREE and BASIS_C with generated scalars |
| **Known Risks** | None identified - uses deterministic projective equality |
| **Current Status** | ✅ PASS |
| **Remaining Gap** | Single-routine focus; doesn't cover full encryption chain |

### 3. biscalar-8x.test_poke_lvl1

| Attribute | Value |
|-----------|-------|
| **Classification** | trusted differential |
| **Routines Covered** | `vec_biscalar_8x1w` |
| **Oracle Source** | `xDBLMUL` (scalar) |
| **Inputs Match poke.c?** | Partial - Tests 8-way biscalar but not the specific slot duplication used in `poke.c` encryption tail |
| **Known Risks** | None identified - deterministic with mixed random/fixed test vectors |
| **Current Status** | ✅ PASS |
| **Remaining Gap** | Does not validate exact `poke.c` slot layout (X/Y/XmY packing with repeated slots 0/4, 1-3, 5-7) |

### 4. xmul-layers-test_poke_lvl1

| Attribute | Value |
|-----------|-------|
| **Classification** | diagnostic only |
| **Routines Covered** | `ladder3pt_2x4x1x1w`, `vec_3isog`, `xMUL_4x1x1x2w` (Layers 1-4) |
| **Oracle Source** | Degradation-signal detection, zero-checking, localization metrics |
| **Inputs Match poke.c?** | Yes - Uses actual keygen-generated inputs and protocol workflow |
| **Known Risks** | Pass condition is degradation detection, not semantic equality. Cannot prove correctness, only detect severe regressions. |
| **Current Status** | ⚠️ DIAGNOSTIC - Emits metrics for manual inspection |
| **Remaining Gap** | Does not cover post-`xMUL` tail (`vxadd` + `vec_biscalar`) with scalar/vector equality checks |

### 5. poke-test_poke_lvl1

| Attribute | Value |
|-----------|-------|
| **Classification** | smoke only |
| **Routines Covered** | All encryption routines indirectly (via `encrypt()` call) |
| **Oracle Source** | Round-trip: `m == decrypt(encrypt(m))` |
| **Inputs Match poke.c?** | Yes - Full protocol execution |
| **Known Risks** | Cannot detect vector/scalar mismatches; only detects catastrophic failures. Passes if output is valid, regardless of internal correctness. |
| **Current Status** | ✅ PASS (smoke) |
| **Remaining Gap** | No differential coverage; cannot identify if vectorized path produces different (but still valid) results than scalar would |

### 6. ladder3pt-deep.test_poke_lvl1

| Attribute | Value |
|-----------|-------|
| **Classification** | diagnostic only |
| **Routines Covered** | `ladder3pt_2x4x1x1w` with deep instrumentation |
| **Oracle Source** | Layer-by-layer state inspection, diagnostic prints |
| **Inputs Match poke.c?** | Partial - Focused on ladder internals |
| **Known Risks** | Designed for debugging specific issues, not comprehensive validation |
| **Current Status** | ⚠️ DIAGNOSTIC |
| **Remaining Gap** | Not a routine-level differential test; debugging tool only |

## Critical Gap Identified

### Missing: Post-xMUL Tail Coverage

**Issue**: No trusted differential test covers the exact `poke.c` encryption tail semantics:

1. **vxadd_2x4x1x1w** call with production-specific point arrangements
2. **vec_biscalar_8x1w** with the exact slot duplication pattern:
   - Slots 0,4: omega/omega_inv scalars
   - Slots 1-3: mask_xy_scalar (repeated)
   - Slots 5-7: mask_xy_scalar (repeated again)
3. **Final ciphertext mapping**: `R[0..7]` → `ct->PQ2_B`, `ct->PQxy_B`, `ct->PQ2_AB`, `EAB_xy`

**Impact**: The production encryption tail could have subtle bugs in slot layout or ciphertext assignment that existing tests would not catch.

**Required**: Two new green tests:
1. `poke-encrypt-vec-layout.test_poke_lvl1` - Validates exact `vec_biscalar_8x1w` slot layout vs scalar oracle
2. `poke-encrypt-vec-tail.test_poke_lvl1` - Replays full post-`xMUL` tail with ciphertext mapping validation

## Recommendations

### For CI/Green Suite (Must Pass)
- Keep: `vec-ec.test_poke_lvl1`, `ladder3pt-compare.test_poke_lvl1`, `biscalar-8x.test_poke_lvl1`
- Add: `poke-encrypt-vec-layout.test_poke_lvl1` (lane layout validation)
- Add: `poke-encrypt-vec-tail.test_poke_lvl1` (full tail replay)

### For Diagnostic/Non-Gating Suite
- Keep: `xmul-layers-test_poke_lvl1` (degradation detection)
- Keep: `ladder3pt-deep.test_poke_lvl1` (deep debugging)
- Add: `poke-encrypt-vec-diag.test_poke_lvl1` (explicit regression markers)

### For Smoke Only
- Keep: `poke-test_poke_lvl1` (end-to-end round-trip)

## Verification Commands

```bash
# Green suite (must all pass)
ctest --test-dir build -V -R "vec-ec.test_poke_lvl1|ladder3pt-compare.test_poke_lvl1|biscalar-8x.test_poke_lvl1|poke-encrypt-vec-layout.test_poke_lvl1|poke-encrypt-vec-tail.test_poke_lvl1"

# Diagnostic suite (non-gating, explicit markers)
ctest --test-dir build -V -R "xmul-layers-test_poke_lvl1|poke-encrypt-vec-diag.test_poke_lvl1"

# Smoke suite
ctest --test-dir build -V -R "poke-test_poke_lvl1"
```

## Updated Status

**After Task Completion**:
- ✅ `vec-ec.test_poke_lvl1`: trusted differential (routine-level)
- ✅ `ladder3pt-compare.test_poke_lvl1`: trusted differential
- ✅ `biscalar-8x.test_poke_lvl1`: trusted differential
- ✅ `poke-encrypt-vec-layout.test_poke_lvl1`: trusted differential (NEW - slot layout)
- ✅ `poke-encrypt-vec-tail.test_poke_lvl1`: trusted differential (NEW - full tail)
- ⚠️ `xmul-layers-test_poke_lvl1`: diagnostic only
- ⚠️ `ladder3pt-deep.test_poke_lvl1`: diagnostic only
- ⚠️ `poke-encrypt-vec-diag.test_poke_lvl1`: diagnostic only (NEW)
- 🔘 `poke-test_poke_lvl1`: smoke only
