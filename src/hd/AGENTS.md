# src/hd — Higher-Dimensional (Theta) Isogenies

**Updated:** 2026-05-22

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
| Scalar HD tests | `ref/hdx/test/`, `ref/<variant>/test/` |
| HD opt TODO and theta layouts | `opt/DESIGN.md` |
| HD opt local rules | `opt/AGENTS.md` |

## BUILD BOUNDARIES

- `POKE_BUILD_TYPE=ref` uses `src/hd/ref`.
- `POKE_BUILD_TYPE=opt` currently routes HD targets back to `src/hd/ref` through `src/hd/opt/CMakeLists.txt`.
- Do not add optimized HD kernels to the build until the lower-level vector `fp2` ABI is stable and scalar-vs-vector tests exist.
- Keep detailed AVX-512IFMA design notes and TODOs in `src/hd/opt/DESIGN.md`; keep this file as the HD navigation and boundary layer.
- Do not move scalar files from `ref/` to `opt/` to make an optimized build work. The current opt path is intentionally a fallback.

## TESTS

```bash
cd build
ctest -V -R "hd|theta"
ctest -V -R "poke-test_poke_lvl1"
```

Prefer direct scalar-vs-vector differential tests for any future HD opt kernel
before adding protocol-shaped tests. Keep non-constant-time instrumentation in
tests only.

## KNOWN ISSUES ⚠️

- **`theta_isogenies.c:1400`** — `// TODO fix this!` — coordinate lifting has an open correctness issue
- Several other TODOs in `theta_isogenies.c` regarding proper copying and coordinate lifting; treat HD as partially stabilized code

## PITFALLS

- HD isogenies are mathematically complex; `theta_structure` must be properly initialized before any isogeny computation
- Internal coordinates use a non-standard normalized form; use only the public `hd.h` API, not `theta_structure.h` internals, from outside this module
- Field elements may cross scalar RADIX-64 and vector RADIX-52 representations in future opt work; normalize to canonical form before comparison.
- Theta coordinates have four `fp2` components. Preserve component order and document any logical-to-physical lane mapping before implementing vector layouts.

## DEPENDENCIES

```
hd.c
  └── ec/        (curve, fp2 arithmetic)
  └── gf/        (fp2_t)
```
