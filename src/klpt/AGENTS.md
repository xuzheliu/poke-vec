# src/klpt — KLPT Algorithm

**Updated:** 2026-06-06

## OVERVIEW

Kani-Laska-Pizer-Tian algorithm: decomposes a quaternion ideal into an isogeny-friendly form. Per-variant `klpt.c` provides variant-specific constants; `klptx/` provides shared tools used by all variants.

## STRUCTURE

```
src/klpt/ref/
├── klptx/         # Shared: tools.c, tools.h
├── include/       # klpt.h  (public API)
└── <variant>/     # klpt.c + CMakeLists.txt (wires precomp constants)
```

## WHERE TO LOOK

| Task | File |
|------|------|
| KLPT entry point | `src/klpt/ref/<variant>/klpt.c` |
| Shared lattice tools | `klptx/tools.c` |
| KLPT bounds/constants | `src/precomp/ref/<variant>/include/klpt_constants.h` |
| Public API | `include/klpt.h` |

## KEY DEPENDENCY CHAIN

```
klpt.c
  ├── quaternion/  (ideal arithmetic, LLL)
  ├── intbig/      (ibz_t arithmetic)
  └── precomp/     (klpt_constants.h — iteration bounds per variant)
```

## PITFALLS

- KLPT constants (`klpt_constants.h`) differ per security level; never use lvl1 constants in lvl3 code
- All `ibz_t` temporaries must be `ibz_init()`/`ibz_finalize()`'d — KLPT uses many
- GMP must be linked (`${GMP}`) for any translation unit using `klptx/`
