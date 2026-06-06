# src/hd — Higher-Dimensional (Theta) Isogenies

**Updated:** 2026-06-06

## OVERVIEW

Theta-structure-based isogenies in dimension 2 (genus-2 Jacobians). Used by `id2iso` and POKE protocol code for large-degree isogeny steps. The scalar implementation lives in `ref/`. The `opt/` tree now contains lvl1 AVX-512IFMA packed theta-chain kernels and scalar-vs-vector tests; non-lvl1 variants still use the reference path.

Use the implementation-specific notes:

- `src/hd/ref/AGENTS.md` - scalar theta structure and reference isogenies
- `src/hd/opt/AGENTS.md` - packed vector layout, opt kernels, and opt tests
- `src/hd/opt/chain.md`, `gluing_step.md`, `GENERIC_STEP.md`, `spiliting_step.md` - detailed opt design notes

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
    ├── include/           # hd_opt.h packed theta-chain API
    ├── hdx/               # chain.c, gluing_step.c, generic_step.c, spiliting_step.c
    │   └── test/
    ├── poke_lvl1/         # README placeholder; opt CMake lives at opt root
    ├── poke_lvl3/         # Placeholder
    └── poke_lvl5/         # Placeholder
```

## WHERE TO LOOK

| Task | File |
|------|------|
| Theta structure operations | `ref/hdx/theta_structure.c` |
| HD isogeny computation | `ref/hdx/theta_isogenies.c` |
| High-level HD interface | `ref/hdx/hd.c` |
| Public API | `ref/include/hd.h` |
| Scalar HD tests | `ref/hdx/test/`, `ref/<variant>/test/` |
| HD opt public API | `opt/include/hd_opt.h` |
| Packed theta-chain boundary | `opt/hdx/chain.c`, `opt/chain.md` |
| Gluing prefix kernels | `opt/hdx/gluing_step.c`, `opt/gluing_step.md` |
| Generic theta-step kernels | `opt/hdx/generic_step.c`, `opt/GENERIC_STEP.md` |
| Splitting tail kernels | `opt/hdx/spiliting_step.c`, `opt/spiliting_step.md` |
| HD opt tests | `opt/hdx/test/gluing-step-test.c`, `generic-step-test.c` |
| HD opt historical TODO/design | `opt/DESIGN.md` |
| HD opt local rules | `opt/AGENTS.md` |

## BUILD BOUNDARIES

- `POKE_BUILD_TYPE=ref` uses `src/hd/ref`.
- `POKE_BUILD_TYPE=opt` creates HD variant targets from `src/hd/ref`, then adds lvl1 optimized sources from `src/hd/opt/hdx/` to `LIB_HD_POKE_LVL1`.
- Optimized HD code is currently POKE lvl1 only. INKE and higher-level POKE variants remain scalar/reference.
- Keep detailed AVX-512IFMA design notes in `src/hd/opt/*.md`; keep this file as the HD navigation and boundary layer.
- Do not move scalar files from `ref/` to `opt/` to make an optimized build work.

## TESTS

```bash
cd build
ctest -V -R "hd|theta"
ctest -V -R "hd-gluing-step.test_poke_lvl1"
ctest -V -R "hd-generic-step.test_poke_lvl1"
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
- Field elements cross scalar RADIX-64 and vector RADIX-52 representations in opt work; normalize to canonical form before comparison.
- Theta coordinates have four `fp2` components. Preserve component order and document any logical-to-physical lane mapping before implementing vector layouts.
- Keep the existing `spiliting_step` filename spelling when referencing or editing that opt component.

## DEPENDENCIES

```
hd.c
  └── ec/        (curve, fp2 arithmetic)
  └── gf/        (fp2_t)
```
