# src/gf_vec — Vectorized Field Arithmetic (AVX-512)

## OVERVIEW

SIMD-accelerated finite-field arithmetic using RADIX-52 (non-saturated limbs). **lvl1 only** — other variant directories (`inke_lvl1/3/5`, `poke_lvl3/5`) are stubs. Requires CPU with AVX-512F + AVX-512IFMA.

## STRUCTURE

```
src/gf_vec/ref/
├── include/         # fp_vec.h  (public API)
├── poke_lvl1/       # fp2_vec.c, fp_vec_internal.h, fp_vec_params.h
│   └── test/        # gf_vec_test_poke_lvl1
└── {other variants}/ # CMakeLists.txt stubs only
```

## KEY DIFFERENCE FROM gf/

| | `gf/` (scalar) | `gf_vec/` (SIMD) |
|--|---|---|
| Radix | RADIX-64 (saturated) | RADIX-52 (non-saturated) |
| Type | `fp_t` / `fp2_t` | `fp2_vec_t` (4×2-way) |
| Coverage | all 6 variants | poke_lvl1 only |

## KNOWN BUGS ⚠️

See `src/ec/ref/poke_lvl1/test/ladder3pt-debug-summary.md`.

Current verification snapshot (2026-03-04):
- `gf_vec_test_poke_lvl1`: PASS
- `ladder3pt-compare.test_poke_lvl1`: PASS
- `vec-ec.test_poke_lvl1`: FAIL

Notes:
- The `gf_vec/ref/poke_lvl1` alignment added missing reduction helpers and fixed `fp2_mul_8x1x1w`/`fp2_sqr_8x1x1w` pre-reduction plus `fp8_mixaddsub_2x4x1w` final-mask behavior.
- Remaining failure is still visible in `vec-ec.test_poke_lvl1` (preliminary `fp2_sqr_4x1x2w`/`fp2_mul_4x1x2w` sanity mismatch and downstream all-zero xMUL outputs).

## PITFALLS

- Cannot compare `fp2_vec_t` limbs with `fp2_t` limbs — different radix
- Use `fp_frommont` → byte representation → then compare canonical values
- Only `poke_lvl1` variant is meaningfully implemented; others are empty stubs
- Compiler flags `-mavx512f -mavx512ifma` applied in `src/ec/ref/poke_lvl1/CMakeLists.txt`, NOT here

## TESTS

```bash
ctest -V -R "gf_vec_test_poke_lvl1"       # Standalone field tests
ctest -V -R "vec-ec.test_poke_lvl1"       # EC operations (scalar vs SIMD comparison)
ctest -V -R "ladder3pt-compare.test_poke_lvl1"  # Ladder correctness comparison
```
