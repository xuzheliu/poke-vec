# src/gf - Finite Field Arithmetic

## OVERVIEW

Prime-field (`fp_t`) and quadratic extension (`fp2_t`) arithmetic. The scalar/reference path is Montgomery-form RADIX-64 and shared by all six variants through `ref/gfx/`. The lvl1 RADIX-52/AVX-512 field helpers live under `opt/`.

Use the local AGENTS files for implementation-specific guidance:

- `src/gf/ref/AGENTS.md` - scalar RADIX-64 field code and per-variant wiring
- `src/gf/opt/AGENTS.md` - lvl1 RADIX-52/AVX-512 field helpers

## STRUCTURE

```text
src/gf/
|-- ref/
|   |-- gfx/       # Shared scalar implementation: fp.c, fp2.c, mp.c
|   |-- include/   # fp.h, fp2.h, mp.h
|   `-- <variant>/ # Per-variant scalar fp_p*.c and CMake wiring
`-- opt/
    |-- gfx/       # Shared vectorized fp2 implementation: fp2_vec.c
    |-- include/   # Shared opt helper headers: fp2_52.h
    |-- poke_lvl1/ # P431/RADIX-52 vector helpers: fp431_vec.h
    |-- poke_lvl3/ # Placeholder README, no compiled opt kernels
    `-- poke_lvl5/ # Placeholder README, no compiled opt kernels
```

## WHERE TO LOOK

| Task | Location |
|------|----------|
| Scalar prime-field ops | `ref/gfx/fp.c` |
| Scalar extension-field ops | `ref/gfx/fp2.c` |
| Scalar multi-precision helpers | `ref/gfx/mp.c` |
| Per-variant scalar field constants glue | `ref/<variant>/fp_p*.c` |
| Field sizes / `NWORDS_FIELD` | `src/precomp/ref/<variant>/include/fp_constants.h` |
| Scalar public API | `ref/include/fp.h`, `ref/include/fp2.h` |
| Vectorized lvl1 field ops | `opt/gfx/fp2_vec.c`, `opt/poke_lvl1/fp431_vec.h` |
| Scalar RADIX-52 fp2 helpers | `opt/gfx/fp2_52.c`, `opt/include/fp2_52.h` |

## VARIANT FIELD SIZES

| Variant | `NWORDS_FIELD` | `BITS` |
|---------|----------------|--------|
| `poke_lvl1` | 7 | 432 |
| `poke_lvl3` | 11 | 648 |
| `poke_lvl5` | 14 | 863 |
| `inke_lvl1` | 7 | 392 |
| `inke_lvl3` | 10 | 583 |
| `inke_lvl5` | 13 | 777 |

## PITFALLS

- `fp_t` is Montgomery-form internally; use `fp_tomont()` and `fp_frommont()` only at boundaries.
- Never hard-code field widths; use constants from `<fp_constants.h>`.
- Scalar `fp_t` limbs are RADIX-64; vector field limbs are RADIX-52. Do not compare them directly.
- `src/gf/opt/` currently has no standalone CMake entry; see `src/gf/opt/AGENTS.md` before changing that wiring.
