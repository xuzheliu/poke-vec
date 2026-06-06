# src/gf/ref - Reference Field Arithmetic

**Updated:** 2026-06-06

## SCOPE

This directory owns scalar finite-field arithmetic for all POKE and INKE variants. The shared implementation is RADIX-64, Montgomery-form, and compiled once per variant, except that POKE lvl1 can switch its scalar backend to RADIX-52 through `POKE_LVL1_GF_BACKEND=modarith52`.

Vectorized RADIX-52 helpers are documented under `src/gf/opt/AGENTS.md`.

## STRUCTURE

```text
src/gf/ref/
|-- gfx/       # Shared scalar implementation: fp.c, fp2.c, mp.c
|-- include/   # fp.h, fp2.h, mp.h
`-- <variant>/ # Per-variant fp_p*.c, CMakeLists.txt, tests
```

## WHERE TO LOOK

| Task | File |
|------|------|
| Prime-field arithmetic | `gfx/fp.c` |
| Quadratic extension arithmetic | `gfx/fp2.c` |
| Multi-precision helpers | `gfx/mp.c` |
| Scalar public API | `include/fp.h`, `include/fp2.h`, `include/mp.h` |
| POKE lvl1 scalar field glue | `poke_lvl1/fp_p431.c` |
| POKE lvl1 RADIX-52 backend | `poke_lvl1/fp_p431_radix52.c` |
| POKE lvl3 scalar field glue | `poke_lvl3/fp_p653.c` |
| POKE lvl5 scalar field glue | `poke_lvl5/fp_p860.c` |
| INKE lvl1 scalar field glue | `inke_lvl1/fp_p392.c` |
| INKE lvl3 scalar field glue | `inke_lvl3/fp_p583.c` |
| INKE lvl5 scalar field glue | `inke_lvl5/fp_p777.c` |

## BUILD NOTES

- `ref/<variant>/CMakeLists.txt` builds `${LIB_GF_<VARIANT>}` from `gfx/fp.c`, `gfx/fp2.c`, `gfx/mp.c`, and the variant's `fp_p*.c`.
- `poke_lvl1` is special: its GF library also compiles `src/gf/opt/gfx/fp2_52.c` and `fp2_vec.c` so opt EC/HD/protocol code can link RADIX-52 helpers.
- With `POKE_LVL1_GF_BACKEND=modarith52`, `poke_lvl1/CMakeLists.txt` uses `fp_p431_radix52.c`, defines `POKE_GF_BACKEND_RADIX52=1`, and omits `gfx/fp.c`.
- Keep scalar source files free of AVX-512 intrinsics; vector intrinsics belong under `src/gf/opt/`.

## TESTS

```bash
ctest -V -R "fp-test_poke_lvl1"
ctest -V -R "fp2-test_poke_lvl1"
ctest -V -R "poke_test_gf_poke_lvl1_fp_backend"
ctest -V -R "poke_test_gf_poke_lvl1_fp2_52_scalar"
ctest -V -R "poke_test_gf_poke_lvl1_fp8_vec_scalar"
```

## PITFALLS

- `fp_t` is stored in Montgomery representation.
- `mp_*` conditionals still use plain boolean-style values in some paths; do not mix that convention with `fp_select()` masks unless you have checked the exact API contract.
- Use `NWORDS_FIELD`, `BITS`, and encoded-size constants from the selected precomp variant.
- Do not move RADIX-52 headers or `fp2_vec.c` into `ref/`; keep the boundary explicit even when `poke_lvl1` links the vector source.
- The `modarith52` backend is a GF benchmark/test path today; do not expect EC/HD/protocol targets in that build.
