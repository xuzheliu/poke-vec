# src/id2iso — Ideal-to-Isogeny Translation

**Updated:** 2026-06-06

## OVERVIEW

Converts a quaternion ideal (from KLPT) into a concrete isogeny over the elliptic curve. The core is `id2isox/id2iso.c`; per-variant dirs only wire CMake includes/libraries.

## STRUCTURE

```
src/id2iso/ref/
├── id2isox/       # id2iso.c  (single implementation file)
│   └── test/      # id2iso-test
├── include/       # id2iso.h  (public API)
└── <variant>/     # CMakeLists.txt only
    └── test/      # Per-variant test binary (poke_lvl1/3/5 have tests)
```

## KEY FUNCTION

`id2iso.c` translates KLPT output (ideal chain) into an isogeny chain using torsion basis points from `precomp/`. Invoked by the POKE/INKE protocol keygen.

## KNOWN BUG ⚠️

- **`id2iso.c:735`** — `scalars_minus = (0,0)` path is known-buggy (TODO comment). Avoid triggering this edge case until fixed.

## DEPENDENCIES

```
id2iso.c
  ├── ec/          (isog_chains, xisog, xeval)
  ├── hd/          (theta-based isogenies for large-degree steps)
  ├── klpt/        (ideal decomposition input)
  └── precomp/     (torsion_constants.h, endomorphism_action.h)
```

## PITFALLS

- `id2iso` assumes pre-computed torsion bases from `precomp/`; running without `make precomp` causes link errors or wrong constants
- Test binaries only exist for `poke_lvl1/3/5`; INKE variants tested indirectly via protocol tests
