# ladder3pt Deep Debug Summary

This document summarizes the debugging status for the vectorized (AVX-512 IFMA) code paths in `poke_lvl1`, based on `ladder3pt-deep.test_poke_lvl1`, `vec-ec.test_poke_lvl1`, and `poke-test_poke_lvl1` instrumentation and runs.

## Scope

- Target paths: `ladder3pt_2x4x1x1w`, `xDBLADD_2x4x1x1w`, `xMUL_4x1x1x2w`, and all supporting vectorized arithmetic.
- Main harnesses:
  - `src/ec/ref/poke_lvl1/test/ladder3pt-deep-test.c`
  - `src/ec/ref/poke_lvl1/test/vec-ec-test.c`
- Build/test commands:

```bash
cmake --build . --target ladder3pt-deep.test_poke_lvl1
./src/ec/ref/poke_lvl1/test/ladder3pt-deep.test_poke_lvl1.exe 5 100

cmake --build . --target vec-ec.test_poke_lvl1
./src/ec/ref/poke_lvl1/test/vec-ec.test_poke_lvl1.exe

cmake --build . --target poke-test_poke_lvl1
./src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1.exe 1
```

---

## Bugs Found and Fixed

### Bug #1 FIXED: `fp2_sqr_8x1x1w` subtraction underflow

**File:** `src/gf/ref/poke_lvl1/fp2_vec.c`, line 31

**Root cause:** `fp2_sqr_8x1x1w` calls `fp8_sub_mod(&t1, &a->re, &a->im)` on `[0, 2p)` inputs (from hadamard output). Internally, `fp8_sub_raw` adds `P52` (= p) as bias before subtraction. When `im > re + p` (possible since both are in `[0, 2p)`), the result goes negative and wraps to ~2^468, producing garbage that cascades through subsequent Montgomery multiplications and iterations.

**Fix applied:** Added `fp8_cond_sub_p` calls to reduce inputs from `[0, 2p)` to `[0, p)` before the subtraction:

```c
// Before the subtraction, reduce from [0, 2p) to [0, p)
fp8_cond_sub_p(&a_re_reduced, &a->re);
fp8_cond_sub_p(&a_im_reduced, &a->im);
fp8_sub_mod(&t1, &a_re_reduced, &a_im_reduced);
```

**Impact:** Fixed Layer4b limb overflow (was FAIL with width=64 at limb 8 step 3, now PASS with max width=52). Fixed Layer4a x2 matching (x2 now matches both lanes).

### Bug #2 FIXED: `montRdiv` constant was Montgomery identity (no-op)

**Files:**
- `src/gf/ref/poke_lvl1/fp431_vec.h`, line 200
- `src/gf_vec/ref/poke_lvl1/fp_vec_params.h`, line 92

**Root cause:** `montRdiv` was set to `2^448 mod p`, which is the Montgomery representation of 1 (the multiplicative identity). This made `fp_mul(b, b, &montRdiv)` in `mp_52to64` a no-op, leaving the output in the wrong Montgomery domain (R_52 = 2^468 instead of R_64 = 2^448), off by a factor of 2^20.

**Algebra:**
- 64-bit Montgomery: R_64 = 2^448, elements stored as `a * 2^448 mod p`
- 52-bit Montgomery: R_52 = 2^468, elements stored as `a * 2^468 mod p`
- `fp_mul(r, a, b)` computes `a * b * 2^{-448} mod p`
- `mp_52to64` repacks 52-bit limbs to get raw value `a*2^468`, then calls `fp_mul(b, b, montRdiv)`
- With old `montRdiv = 2^448`: result = `(a*2^468) * 2^448 * 2^{-448} = a*2^468` -- **WRONG** (still in 52-bit domain)
- With correct `montRdiv = 2^428`: result = `(a*2^468) * 2^428 * 2^{-448} = a*2^448` -- **CORRECT** (64-bit domain)

**Fix applied:** Changed `montRdiv` from `2^448 mod p` to `2^428 mod p` (= `2^428` since `2^428 < p`):

```c
static const uint64_t montRdiv[7] = {
    0x0000000000000000ULL,  // [0]
    0x0000000000000000ULL,  // [1]
    0x0000000000000000ULL,  // [2]
    0x0000000000000000ULL,  // [3]
    0x0000000000000000ULL,  // [4]
    0x0000000000000000ULL,  // [5]
    0x0000100000000000ULL   // [6]  = 2^(6*64+44) = 2^428
};
```

**Note:** `montRmul = 2^468 mod p` (the inverse direction constant used in `mp_64to52`) was already correct.

**Impact:** Fixed the `52↔64 roundtrip unstable` warning that appeared in every failing round. The conversion roundtrip test in `vec-ec-test.c` now PASSes. However, projective point comparisons that previously appeared correct (because both X and Z had the same wrong 2^20 factor, which cancels in X/Z) still showed the same pass/fail pattern -- the fix was necessary for raw field element comparisons but did not change projective correctness.

---

## Remaining Bugs (Not Yet Fixed)

### Bug #3: `xMUL_4x1x1x2w` zero-poison

**Observed in:** `vec-ec-test.c` xMUL_4x test

**Symptom:** After the first `xDBLADD` in `xMUL_4x1x1x2w`, R1 (the accumulator point) becomes all-zeros and stays zero for the rest of the ladder. R0 gets a non-zero result from the first step but then also collapses to zero.

**Root cause:** The 4x2-way fp2 squaring (`fp2_sqr_4x1x2w`) and multiplication (`fp2_mul_4x1x2w`) functions are broken. The `vec-ec-test.c` sanity checks show:
- `fp2_sqr_4x1x2w`: FAIL (imaginary part returns all-zeros instead of correct value)
- `fp2_mul_4x1x2w`: FAIL (produces wrong values)

These are different functions from the 8x1-way variants tested in `ladder3pt-deep-test.c` (which pass). The 4x2-way variants are used by `xMUL_4x1x1x2w` but NOT by `ladder3pt_2x4x1x1w`.

**Note:** `vxadd_2x4x1x1w` PASSes consistently, confirming that the 8x1-way arithmetic path works correctly.

### Bug #4: `ladder3pt_2x4x1x1w` vs scalar formula/convention mismatch

**Observed in:** `ladder3pt-deep-test.c` Layers 2f-3, 4a, 4c, 4f

**Symptom:** The vectorized `ladder3pt_2x4x1x1w` produces non-zero results that are projectively consistent with its own kernel model, but differ from the scalar `ec_ladder3pt` reference. The divergence appears after a few ladder steps.

**Key observations:**
- `vec52 == kernel-model` projectively: YES (the vector is internally self-consistent)
- `vec52 == scalar(bits)` projectively: NO (the vector and scalar compute different functions)
- Layer4b: limb overflow at step 60, limb 8, width 64 (carry accumulation issue)
- Divergence pattern is lane-asymmetric (lane 0 often matches longer than lane 1)

**Possible causes under investigation:**
1. Curve constant convention: scalar `xDBLADD_normalized` uses `A24 = (A+2C)/(4C)` (normalized, C=1 in Z-coordinate), while vector `xDBLADD_2x4x1x1w` receives raw `A` coefficient. The xDBLADD formula in the vector path assumes C=1 and computes `a24`-equivalent quantities on-the-fly. There may be a formula mismatch in how `A` is used.
2. Swap convention: scalar uses `swap_points(&x1, &x2, mask)` where mask = `-(bit==0)` (swap when bit is 0), while vector uses Montgomery-ladder prevbit convention. Both conventions are algebraically equivalent but the swap polarity differs.
3. Limb overflow accumulation: the vector path may produce correct intermediate results for small scalars but accumulate carry overflow over many steps, eventually corrupting results.

### Bug #5: `poke-test_poke_lvl1` receives all-zero inputs

**Observed in:** `poke-test_poke_lvl1.exe`

**Symptom:** The protocol test's `xMUL_4x` receives all-zero input points and curve parameters. This appears to be an upstream initialization bug in `poke.c` where basis points for the 5-torsion computation are not being correctly converted or passed.

**Note:** This is likely a cascading effect from Bug #3 (broken 4x2-way arithmetic) rather than a separate initialization issue.

---

## Current Test Results

### `ladder3pt-deep.test_poke_lvl1` (after Bug #1 and #2 fixes)

| Layer | Result | Implication |
|-------|--------|-------------|
| Layer1 (fp/fp2 deps) | **PASS** | 8x1-way low-level arithmetic correct |
| Layer2a (swap kernel) | **PASS** | swap_points correct |
| Layer2b (premix mapping) | **PASS** | premix lane mapping correct |
| Layer2c (postmix algebra) | **PASS** | postmix F-E/2B+A correct |
| Layer2d (trace consistency) | **PASS** | xDBLADD stages self-consistent |
| Layer2e (x2 independence) | **PASS** | x2 doesn't depend on x1/x3 |
| Layer2f (kernel-model eq) | **FAIL** | Kernel model diverges from vector |
| Layer2g (minimal ladder) | **FAIL** | Even 2-bit ladders fail |
| Layer2h (short ladder) | **FAIL** | Short window ladders fail |
| Layer3 (fixed-260 ladder) | **FAIL** | Full-length ladder fails |
| Layer4d (aux invariant) | **PASS** | A/zero lanes never corrupted |
| Layer4b (limb range) | **FAIL** | Overflow at step 60 limb 8 |
| Layer4f (exact x2) | **FAIL** | x2 projective mismatch 1 lane |
| Layer4a (frozen trace) | **FAIL** | x3 diverges, lane asymmetry |
| Layer4c (reduction probe) | **FAIL** | norm==raw but norm!=model |
| Layer4e (aliasing probe) | **PASS** | No aliasing issue |

### `vec-ec.test_poke_lvl1` (after Bug #1 and #2 fixes)

| Test | Result | Notes |
|------|--------|-------|
| Conversion roundtrip (64→52→64) | **PASS** | montRdiv fix resolved this |
| 4-way pack/unpack roundtrip | **PASS** | |
| fp2_add_4x1x2w sanity | **PASS** | |
| fp2_sqr_4x1x2w sanity | **FAIL** | Imaginary part all-zeros |
| fp2_mul_4x1x2w sanity | **FAIL** | Wrong values |
| vxadd_2x4x1x1w vs xADD | **PASS** | 8x1-way path works |
| xMUL_4x vs xMULv2 | **FAIL** | All-zero outputs (Bug #3) |
| ladder3pt_2x4x1x1w vs ec_ladder3pt | **FAIL** | Non-zero but wrong (Bug #4) |
| vec_biscalar_8x1w vs xDBLMUL | **FAIL** | Wrong values |
| vec_3isog vs ec_eval_three | **FAIL** | All-zero outputs |

### `poke-test_poke_lvl1` (after Bug #1 and #2 fixes)

- Protocol runs but produces incorrect results due to Bugs #3-5.

---

## The `vp434x2 = p` naming issue (confirmed, not a runtime bug)

`vp434x2` (defined in `fp431_vec.h:164` and `fp_vec_params.h:79`) is byte-identical to `P52` -- it equals `p`, NOT `2*p`. Name inherited from SIKE.

- Chinese comment: "暂时作为P的别名使用 别名移植自sike参数"
- English comment in fp_vec_params.h: "2p for lazy reduction (currently same as P, update if using 2p)"
- The code was adapted to work with `p` bias (not `2p`), but comments about ranges like "[0, 2p)" are misleading -- they actually mean `[0, 2p)` where the bias is `p`.

---

## File Touches

### Modified files (production code)

1. **`src/gf/ref/poke_lvl1/fp2_vec.c`** -- Bug #1 fix: `fp2_sqr_8x1x1w` added `fp8_cond_sub_p` before `fp8_sub_mod`
2. **`src/gf/ref/poke_lvl1/fp431_vec.h`** -- Bug #2 fix: `montRdiv` corrected from `2^448 mod p` to `2^428 mod p`
3. **`src/gf_vec/ref/poke_lvl1/fp_vec_params.h`** -- Bug #2 fix: same `montRdiv` correction (duplicate definition)

### Modified files (test code)

4. **`src/ec/ref/poke_lvl1/test/ladder3pt-deep-test.c`** -- Test harness with 6 Layer4 diagnostic tests (~3438 lines)

### Key source files (read-only reference)

- `src/ec/ref/poke_ecx/curve.c` -- `xDBLADD_2x4x1x1w` (line 989), `swap_points_2x4x1x1w` (line 1114), `ladder3pt_2x4x1x1w` (line 1136)
- `src/ec/ref/poke_ecx/ec.c` -- Scalar `ec_ladder3pt` (line 629), `xDBLADD_normalized` (line 192)
- `src/ec/ref/include/curve.h` -- `mp_52to64` (line 108), `mp_64to52` (line 133), `ec64to52`/`ec52to64` (line 159/166)
- `src/gf/ref/poke_lvl1/fp431_vec.h` -- P52, R52, R2_52, vp434x2, montRdiv, montRmul definitions
- `src/gf_vec/ref/poke_lvl1/fp_vec_internal.h` -- `fp8_add_mod`, `fp8_sub_mod`, `fp8_montgomery_mul`, `fp8_cond_sub_p`

---

## Recommended Next Steps (Priority Order)

1. **Fix Bug #3 (fp2_sqr_4x1x2w / fp2_mul_4x1x2w):** These 4x2-way variants are broken. The imaginary part of squaring returns zeros. This blocks xMUL_4x, vec_3isog, and the entire poke protocol. This is likely the same class of issue as Bug #1 (subtraction underflow) but in the 4x2 layout variant.

2. **Investigate Bug #4 (ladder formula mismatch):** Compare the exact xDBLADD formula used by the vector path against `xDBLADD_normalized`. The vector uses raw `A` (affine Montgomery coefficient with C=1) packed into lane 0 of `z1x1_A`. The scalar uses `A24 = (A+2)/(4)` (normalized). Verify these produce equivalent results. Check the swap polarity convention.

3. **Investigate Layer4b limb overflow at step 60:** Even with Bug #1 fix, carry accumulation causes limb 8 to exceed 52 bits after ~60 xDBLADD iterations. This may require additional reduction steps or a different carry propagation strategy in the Montgomery multiplication output path.
