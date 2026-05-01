# src/hd — Higher-Dimensional (Theta) Isogenies

## OVERVIEW

Theta-structure-based isogenies in dimension 2 (genus-2 Jacobians). Used by `id2iso` for large-degree isogeny steps. The scalar implementation lives in `ref/`. The `opt/` tree is a planning skeleton for future AVX-512IFMA `(2,2)` theta-chain work and currently falls back to `ref/` in CMake.

Use the implementation-specific notes:

- `src/hd/ref/hdx/` - scalar theta structure and isogenies
- `src/hd/opt/AGENTS.md` - planned vector layout, boundaries, and opt test placement
- `src/hd/opt/DESIGN.md` - detailed AVX-512IFMA TODO

## STRUCTURE

```
src/hd/
├── ref/
│   ├── hdx/               # Shared scalar impl: hd.c, theta_structure.c, theta_isogenies.c
│   │   ├── theta_structure.h
│   │   ├── theta_isogenies.h
│   │   └── test/          # hd_test (often under development)
│   ├── include/           # hd.h (public API)
│   └── <variant>/         # CMakeLists.txt + test binary
│       └── test/
└── opt/
    ├── include/           # Future optimized HD headers
    ├── hdx/               # Future shared AVX-512IFMA theta kernels
    │   └── test/
    ├── poke_lvl1/         # First intended optimized HD security level
    │   └── test/
    ├── poke_lvl3/         # Placeholder
    │   └── test/
    └── poke_lvl5/         # Placeholder
        └── test/
```

## WHERE TO LOOK

| Task | File |
|------|------|
| Theta structure operations | `ref/hdx/theta_structure.c` |
| HD isogeny computation | `ref/hdx/theta_isogenies.c` |
| High-level HD interface | `ref/hdx/hd.c` |
| Public API | `ref/include/hd.h` |
| HD opt TODO and theta layouts | `opt/DESIGN.md` |

## BUILD BOUNDARIES

- `POKE_BUILD_TYPE=ref` uses `src/hd/ref`.
- `POKE_BUILD_TYPE=opt` currently routes HD targets back to `src/hd/ref` through `src/hd/opt/CMakeLists.txt`.
- Do not add optimized HD kernels to the build until the lower-level vector `fp2` ABI is stable and scalar-vs-vector tests exist.

## KNOWN ISSUES ⚠️

- **`theta_isogenies.c:1400`** — `// TODO fix this!` — coordinate lifting has an open correctness issue
- Several other TODOs in `theta_isogenies.c` regarding proper copying and coordinate lifting; treat HD as partially stabilized code

## PITFALLS

- HD isogenies are mathematically complex; `theta_structure` must be properly initialized before any isogeny computation
- Internal coordinates use a non-standard normalized form; use only the public `hd.h` API, not `theta_structure.h` internals, from outside this module

## DEPENDENCIES

```
hd.c
  └── ec/        (curve, fp2 arithmetic)
  └── gf/        (fp2_t)
```
