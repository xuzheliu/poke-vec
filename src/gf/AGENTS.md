# src/gf — Finite Field Arithmetic

## OVERVIEW

Prime-field (`fp_t`) and quadratic extension (`fp2_t`) arithmetic. The scalar path is Montgomery-form RADIX-64 and shared by all six variants through `gfx/`. The lvl1 vectorized RADIX-52 AVX-512 implementation also lives here under `poke_lvl1/`.

## STRUCTURE

```
src/gf/ref/
├── gfx/           # Shared implementation: fp.c, fp2.c, mp.c
│   └── test/      # fp-test.c, fp2-test.c (mode: "test"|"bench" + count)
├── include/       # fp.h, fp2.h, mp.h  (public API)
└── <variant>/     # CMakeLists.txt; poke_lvl1 also has fp2_vec.c and fp431_vec.h
    └── test/      # Per-variant fp-test_<variant> binary
```

## WHERE TO LOOK

| Task | File |
|------|------|
| Prime-field ops | `gfx/fp.c` |
| Extension-field ops | `gfx/fp2.c` |
| lvl1 vectorized field ops | `poke_lvl1/fp2_vec.c`, `poke_lvl1/fp431_vec.h` |
| Multi-precision helpers | `gfx/mp.c` |
| Field sizes / NWORDS_FIELD | `src/precomp/ref/<variant>/include/fp_constants.h` |
| Public API | `include/fp.h`, `include/fp2.h` |

## KEY TYPES

- `fp_t` — Montgomery-form; `digit_t[NWORDS_FIELD]`
- `fp2_t` — `{fp_t re, im}`; no special init needed
- `fp8_52`, `vfp2_t` — lvl1-only RADIX-52 AVX-512 vector types from `poke_lvl1/fp431_vec.h`
- `NWORDS_FIELD` — 7 (lvl1), 11 (lvl3), 14 (lvl5)

## PITFALLS

- **Montgomery boundary** — `fp_t` always in Montgomery rep internally; call `fp_tomont()`/`fp_frommont()` only at module boundaries (encode/decode)
- **Radix incompatibility** — `fp_t` (RADIX-64) ≠ `fp2_vec_t` (RADIX-52); never compare limbs directly
- **mp.h API** — TODO in codebase: `mp_*` conditionals still use plain bool (not `0xFF..FF`); do not mix with `fp_select()` patterns
- **NWORDS_FIELD** — never hard-code; always use the macro from `<fp_constants.h>`

## ANTI-PATTERNS

- `fp_frommont` inside hot loops (expensive)
- Comparing `fp_t.limbs[]` from scalar vs vectorized paths without conversion
