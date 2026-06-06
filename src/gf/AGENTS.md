# src/gf - Finite Field Arithmetic

**Updated:** 2026-06-06

## OVERVIEW

Prime-field (`fp_t`) and quadratic extension (`fp2_t`) arithmetic. The normal scalar/reference path is Montgomery-form RADIX-64 and shared by the selected variants through `ref/gfx/`. POKE lvl1 also has a selectable RADIX-52 scalar backend (`POKE_LVL1_GF_BACKEND=modarith52`) plus AVX-512 vector helpers under `opt/`.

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
| POKE lvl1 RADIX-52 scalar backend | `ref/poke_lvl1/fp_p431_radix52.c` |
| Field sizes / `NWORDS_FIELD` | `src/precomp/ref/<variant>/include/fp_constants.h` |
| Scalar public API | `ref/include/fp.h`, `ref/include/fp2.h` |
| Vectorized lvl1 field ops | `opt/gfx/fp2_vec.c`, `opt/poke_lvl1/fp431_vec.h` |
| Scalar RADIX-52 fp2 helpers | `opt/gfx/fp2_52.c`, `opt/include/fp2_52.h` |

## BACKENDS

- `POKE_LVL1_GF_BACKEND=fiat64` is the default and builds the full stack with `ref/poke_lvl1/fp_p431.c`.
- `POKE_LVL1_GF_BACKEND=modarith52` builds POKE lvl1 GF with `ref/poke_lvl1/fp_p431_radix52.c` and defines `POKE_GF_BACKEND_RADIX52=1`.
- The `modarith52` build is currently GF-only. `src/CMakeLists.txt` returns after `gf` and skips EC, id2iso, HD, and protocol targets.
- `opt/gfx/fp2_52.c` wraps `fp_p431_radix52.c` with renamed symbols for helper use even when the public lvl1 scalar backend remains `fiat64`.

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
- Do not assume `poke_lvl1` always builds the full protocol stack; check `POKE_LVL1_GF_BACKEND` first.
