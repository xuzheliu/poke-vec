# src/ec/ref - Reference Elliptic Curves

**Updated:** 2026-06-06

## SCOPE

This directory owns scalar Montgomery-curve arithmetic, scalar isogeny operations, biextension maps, basis generation, and reference CMake wiring for EC targets.

Vectorized curve code is out of scope here. The lvl1 RADIX-52/AVX-512 API and kernels live under `src/ec/opt/`.

## STRUCTURE

```text
src/ec/ref/
|-- ecx/           # Shared scalar EC implementation
|-- poke_ecx/      # POKE-specific scalar EC extensions
|-- include/       # Public/internal scalar EC headers
`-- <variant>/     # Per-variant CMake wiring and reference tests
```

## WHERE TO LOOK

| Task | File |
|------|------|
| Point doubling/addition | `ecx/ec.c` |
| x-only isogeny | `ecx/xisog.c`, `ecx/xeval.c` |
| Kernel-point set computation | `ecx/kps.c` |
| Isogeny chains | `ecx/isog_chains.c` |
| Basis generation | `ecx/basis.c` |
| Biextension | `ecx/biextension.c` |
| POKE scalar EC extensions | `poke_ecx/ec.c`, `poke_ecx/basis.c` |
| Scalar public headers | `include/ec.h`, `include/isog.h`, `include/biextension.h` |

## BUILD NOTES

- `ecx/` is shared by POKE and INKE variants.
- `poke_ecx/` is POKE-only; INKE variants do not link it.
- `ref/<variant>/CMakeLists.txt` should register scalar/reference EC sources only.
- `ref/poke_lvl1/test/` is reserved for non-vector reference EC tests such as biextension.

## TESTS

```bash
ctest -V -R "biextension.test_poke_lvl1"
ctest -V -R "biextension.test_poke_lvl3"
ctest -V -R "biextension.test_poke_lvl5"
```

## PITFALLS

- Biextension is intentionally non-constant-time and testing-only; do not use it in production paths.
- Keep scalar code in RADIX-64 field representation through `src/gf/ref`.
- Do not include `src/ec/opt/include/curve.h` from scalar reference sources.
- If a scalar-vs-vector comparison is needed, put the test in `src/ec/opt/poke_lvl1/test/`.
