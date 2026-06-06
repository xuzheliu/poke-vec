# src/ec - Elliptic Curves & Isogenies

**Updated:** 2026-06-06

## OVERVIEW

Montgomery-model elliptic curve arithmetic, isogeny computation, biextension maps, odd-Weil dlog helpers, and point basis generation. The scalar/reference implementation lives under `ref/`. The lvl1 RADIX-52/AVX-512 curve kernels, cubical ladders, parallel odd-Weil dlog front-end, and vector EC tests live under `opt/`.

Use the local AGENTS files for implementation-specific guidance:

- `src/ec/ref/AGENTS.md` - scalar EC, isogenies, biextension, reference tests
- `src/ec/opt/AGENTS.md` - lvl1 AVX-512 curve kernels, vector EC tests, scalar-vs-vector checks

## STRUCTURE

```text
src/ec/
|-- ref/
|   |-- ecx/           # Shared scalar EC: basis, biextension, ec, isogenies
|   |-- poke_ecx/      # POKE scalar EC extensions: basis.c, ec.c
|   |-- include/       # biextension.h, curve_extras.h, ec.h, isog.h
|   `-- <variant>/     # Reference CMake wiring and non-vector tests
`-- opt/
    |-- include/       # curve.h (lvl1 vector types/prototypes/helpers)
    |-- vec_ecx/       # curve.c, biextension_vec.c, dlog_weil_parallel.c
    `-- poke_lvl1/     # Optimized EC CMake wiring + vector EC tests
```

## WHERE TO LOOK

| Task | Location |
|------|----------|
| Scalar point doubling/addition | `ref/ecx/ec.c` |
| Scalar x-only isogeny | `ref/ecx/xisog.c`, `ref/ecx/xeval.c` |
| Scalar kernel-point set computation | `ref/ecx/kps.c` |
| Scalar isogeny chains | `ref/ecx/isog_chains.c` |
| Scalar basis generation | `ref/ecx/basis.c` |
| Biextension | `ref/ecx/biextension.c` |
| POKE scalar EC extensions | `ref/poke_ecx/ec.c`, `ref/poke_ecx/basis.c` |
| Vector curve API | `opt/include/curve.h` |
| Vector curve kernels | `opt/vec_ecx/curve.c` |
| Vector cubical ladder8x | `opt/vec_ecx/biextension_vec.c` |
| Parallel odd-Weil dlog | `opt/vec_ecx/dlog_weil_parallel.c`, `opt/dlog_weil_parallel_design.md` |
| Vector EC tests | `opt/poke_lvl1/test/` |

## BUILD BOUNDARIES

- `POKE_BUILD_TYPE=ref` uses `src/ec/ref` for EC targets.
- `POKE_BUILD_TYPE=opt` wires optimized `poke_lvl1` through `src/ec/opt`, while non-optimized variants keep using `src/ec/ref`.
- INKE variants use the shared scalar `ref/ecx/` code path only.
- POKE variants additionally compile `ref/poke_ecx/`.
- Optimized `poke_lvl1` links scalar POKE EC extensions plus vector EC files from `opt/vec_ecx/`.

## TEST INDEX

```bash
ctest -V -R "biextension.test_<variant>"       # Reference biextension test
ctest -V -R "vec-ec.test_poke_lvl1"            # Opt vector-vs-scalar EC
ctest -V -R "ladder3pt-compare.test_poke_lvl1"
ctest -V -R "biscalar-8x.test_poke_lvl1"
ctest -V -R "xdbmul-small|xdbmul-4x"
ctest -V -R "cubical-ladder8x|dlog-weil-parallel"
ctest -V -R "vec3isog-protocol-diff.test_poke_lvl1"
```

## PITFALLS

- `basis.c` x-coordinate selection rule: point `(0:0)` is always avoided; rely on the `ref/ecx/basis.c` convention.
- Biextension tests are non-constant-time and testing-only.
- Do not reintroduce vector curve files into `ref/`; `curve.h`, `curve.c`, and vector EC tests belong under `opt/`.
- Parallel dlog tests compare against scalar odd-Weil oracles; keep conversions through canonical RADIX-64/RADIX-52 boundaries.
