# POKE lvl1 Vector Cleanup Review

Updated: 2026-04-29

This note records cleanup findings for the POKE level-1 RADIX-52 / AVX-512
vector code. It is intentionally scoped to code organization, accidental ABI,
test-only helpers, and redundant implementation surfaces. It does not propose
algorithmic rewrites of the curve or field kernels.

## Current Curve Findings

Target: `src/ec/opt/vec_ecx/curve.c`

### Test-only trace code is compiled into the EC library

`src/poke/opt/poke_lvl1/test/CMakeLists.txt` previously defined `VEC3ISOG_TEST_DUAL=1`
on `${LIB_EC_${SVARIANT_UPPER}}`. As a result, trace and compare-only entry
points from `curve.c` are compiled into `libpoke_ec_poke_lvl1.a` whenever that
test CMake path is active.

Confirmed exported examples include:

- `eval3isog_trace`
- `get3isog_trace_prefix`
- `get3isog_trace_tail`
- `xtpl_stage1681_trace`
- `vec_3isog_poke_ecx_compare`

Proposed fix:

- Do not add `VEC3ISOG_TEST_DUAL=1` to the main EC library target.
- Keep `VEC3ISOG_TEST_DUAL=1` only on the dedicated comparison test target that
  recompiles `curve.c` with renamed symbols.
- If a test still needs trace functions from the normal EC library, move those
  helpers into a test-only source file or a test helper translation unit.

### Obsolete `eval_3isog` wrapper remains exported

`eval_3isog` is not declared in `curve.h` and repo search only finds it in
`curve.c` plus a test CMake rename list. The function also accepts `num` but
hard-codes seven points in the implementation.

Proposed fix:

- Remove `eval_3isog` if no external downstream consumer is required.
- Remove the corresponding CMake symbol rename entry.
- If it is kept temporarily for debug work, gate it behind a test/debug macro
  and make the unused `num` contract explicit.

### Internal helpers leak as global symbols

The following helpers are used inside `curve.c` but are not declared in
`curve.h` and have no current external caller in this repo:

- `vec_blend_4x2w`
- `mp_sub_p2_4x2w`

Proposed fix:

- Mark both helpers `static`.
- Remove their CMake symbol-renaming entries if no comparison test needs to
  call them as externally visible symbols.

### Test inspection API lives in production source

The `vec_3isog_strategy_check_*` and `vec_3isog_strategy_last_*` functions are
used by `vec-ec-test.c`, but they are always compiled from `curve.c`.

Proposed fix:

- Prefer moving strategy validation into the test source, because it validates
  a fixed strategy table rather than providing runtime protocol behavior.
- If the helpers must stay near the table, gate them behind a test macro and do
  not expose them in normal library builds.

## Curve Cleanup Order

Recommended low-risk order:

1. Stop applying `VEC3ISOG_TEST_DUAL=1` to the main EC library target.
2. Make internal helpers `static` and update test CMake renames accordingly.
3. Delete or test-gate `eval_3isog`.
4. Move or test-gate strategy validation helpers.
5. Re-run the focused vector regression set:

```bash
ctest --test-dir build --output-on-failure -R "(vec-ec.test_poke_lvl1|ladder3pt-compare.test_poke_lvl1|biscalar-8x.test_poke_lvl1|vec3isog-protocol-diff.test_poke_lvl1)"
```

Current baseline before cleanup:

- `vec-ec.test_poke_lvl1`: passed
- `ladder3pt-compare.test_poke_lvl1`: passed
- `biscalar-8x.test_poke_lvl1`: passed
- `vec3isog-protocol-diff.test_poke_lvl1`: passed

## Field Vectorization Review

Target: `src/gf/opt/poke_lvl1/fp431_vec.h`

The field vectorization code has a related cleanup problem, but it is not the
same shape as the curve helper leak. Most low-level helpers in `fp431_vec.h`
and `fp2_vec.c` are `static`, so they do not become global symbols by
themselves. The larger issue is that the public header and GF library expose
more vector entry points and implementation choices than current production
code appears to use.

### `fp431_vec.h` is both API and implementation detail

`curve.h` includes `fp431_vec.h` directly. That is currently needed for vector
types such as `vfp2_t` and `vfp2_4t`, but it also pulls AVX-512 intrinsics,
generic macros, constants, and static helper implementations into every
consumer of the EC public header.

Examples of leaked implementation surface include:

- generic macros such as `VADD`, `VSUB`, `VSET`, `VZERO`, `MASK_LO`, and
  `MASK_HI`
- layout and limb constants such as `FP52_LIMBS`, `FP52_RADIX`, `Nlimbs`, and
  `Radix`
- compile-time Montgomery implementation selectors such as `CIOS`, `FIOS`,
  `FIPS`, and `FP8_MONTGOMERY_MUL_IMPL`

Proposed fix:

- Split the current header into a narrow declaration/types header and a private
  implementation header.
- Keep only shared vector types and externally supported `fp2_*` prototypes in
  the narrow header.
- Include the private helper header from `fp2_vec.c` and `curve.c`, not from
  generic EC API consumers.
- If a full split is too large for the first cleanup, at least avoid including
  all helper macros through `curve.h`.

### Exported GF vector entry points are broader than current use

`libpoke_gf_poke_lvl1.a` currently exports all declared `fp2_*` vector layouts,
including:

- `fp2_mul_4x2x1w`
- `fp2_sqr_4x2x1w`
- `fp2_mul_2x4x1w`
- `fp2_mul_2x2x2w`
- `fp2_sqr_2x2x2w`

Repo search shows `fp2_mul_4x2x1w` and `fp2_sqr_4x2x1w` are only called from
`vec-ec-test.c` sanity checks. `fp2_mul_2x4x1w` has no current repo caller
outside its declaration and definition.

Proposed fix:

- Decide which vector layouts are supported API and which are experimental
  helpers.
- Remove `fp2_mul_2x4x1w` if it is not needed.
- If `fp2_mul_4x2x1w` and `fp2_sqr_4x2x1w` are test-only coverage helpers,
  move them behind a test-only build path or document them as supported debug
  kernels.
- Add explicit tests for any layout that remains exported.

### Dormant bug in the unused `2x4x1w` path

`fp2_mul_2x4x1w` calls `fp8_mixaddsub_2x4x1w`, but
`fp8_mixaddsub_2x4x1w` computes local `r0` through `r8` and never writes those
values back to `r->limb[...]` before returning. Because `fp2_mul_2x4x1w` has no
current caller, the bug is dormant.

Proposed fix:

- Prefer deleting `fp2_mul_2x4x1w` and its private permutation helpers if the
  layout is not part of the planned implementation.
- If the layout is intended to stay, add the missing `r->limb[...]` stores and
  add a scalar-comparison test before exposing or using it.

### Unused or untested Montgomery helper variants remain in the header

`fp8_montgomery_reduce` appears unused in the current repo. The CIOS and FIPS
Montgomery multiplication variants are buildable through existing benchmark
targets, but the FIOS variant is selectable in `fp431_vec.h` without a matching
CMake test or benchmark target.

Proposed fix:

- Remove `fp8_montgomery_reduce` if it is leftover scaffolding.
- Either add a FIOS benchmark/test target or remove/test-gate the FIOS variant
  until it is needed.
- Keep the default FIPS path unchanged unless benchmark data justifies a change.

### Stale `vp434x2` naming and comment

`vp434x2` is documented as a temporary SIKE-derived alias that should be P431
`2P`, but the stored limbs match the current P431 `P52` value. Current users
appear to treat it as a P constant/bounds helper, so this is primarily a
maintenance hazard rather than a proven runtime bug.

Proposed fix:

- Rename or re-comment this constant so the name and documented value match the
  actual limbs.
- Before changing the numeric value, verify every caller that expects P rather
  than 2P.

## Field Cleanup Order

Recommended low-risk order:

1. Delete or fix-and-test `fp2_mul_2x4x1w`.
2. Remove unused `fp8_montgomery_reduce`.
3. Decide whether `fp2_mul_4x2x1w` and `fp2_sqr_4x2x1w` are supported kernels
   or test-only helpers.
4. Add or remove FIOS coverage.
5. Rename/re-comment `vp434x2`.
6. Split `fp431_vec.h` into public declarations and private implementation
   helpers.

Focused regression command after field cleanup:

```bash
ctest --test-dir build --output-on-failure -R "(poke_test_gf_poke_lvl1_fp8_vec_scalar|poke_test_gf_poke_lvl1_fp8_vec_scalar_fips|vec-ec.test_poke_lvl1|ladder3pt-compare.test_poke_lvl1|biscalar-8x.test_poke_lvl1|vec3isog-protocol-diff.test_poke_lvl1)"
```

Current baseline before cleanup:

- `poke_test_gf_poke_lvl1_fp8_vec_scalar`: passed
- `poke_test_gf_poke_lvl1_fp8_vec_scalar_fips`: passed
- `vec-ec.test_poke_lvl1`: passed
- `ladder3pt-compare.test_poke_lvl1`: passed
- `biscalar-8x.test_poke_lvl1`: passed
- `vec3isog-protocol-diff.test_poke_lvl1`: passed
