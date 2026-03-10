# src/hd — Higher-Dimensional (Theta) Isogenies

## OVERVIEW

Theta-structure-based isogenies in dimension 2 (genus-2 Jacobians). Used by `id2iso` for large-degree isogeny steps. All variants share `hdx/`; per-variant dirs are CMake-only stubs.

## STRUCTURE

```
src/hd/ref/
├── hdx/               # Shared impl: hd.c, theta_structure.c, theta_isogenies.c
│   ├── theta_structure.h
│   ├── theta_isogenies.h
│   └── test/          # hd_test (often under development)
├── include/           # hd.h  (public API)
└── <variant>/         # CMakeLists.txt + test binary
    └── test/
```

## WHERE TO LOOK

| Task | File |
|------|------|
| Theta structure operations | `hdx/theta_structure.c` |
| HD isogeny computation | `hdx/theta_isogenies.c` |
| High-level HD interface | `hdx/hd.c` |
| Public API | `include/hd.h` |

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
