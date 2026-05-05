# src/ec/opt - Vectorized Elliptic Curves

## SCOPE

This directory owns the POKE level-1 AVX-512 curve implementation and pure EC vector regression tests. The code uses RADIX-52 field helpers from `src/gf/opt/` and compares against scalar EC oracles from `src/ec/ref/`.

Only `poke_lvl1` currently has optimized curve support.

## STRUCTURE

```text
src/ec/opt/
|-- include/       # curve.h: vector EC types, prototypes, helpers
|-- vec_ecx/       # curve.c: AVX-512 curve kernels
|-- cubical_ladder.md # S0/S1/T cubical ladder design note
|-- cubical_vecdesign.md # cladder2x vectorization design note
|-- cubical_hadamard_vecdesign.md # persistent-Hadamard cladder2x design note
`-- poke_lvl1/     # CMake wiring and vector EC tests
```

## KEY FILES

| Task | File |
|------|------|
| Vector curve API | `include/curve.h` |
| cubical_ladder algorithm principle | `cubical_ladder.md` |
| cladder2x cubical vectorization design | `cubical_vecdesign.md` |
| persistent-Hadamard cladder2x design | `cubical_hadamard_vecdesign.md` |
| AVX-512 curve kernels | `vec_ecx/curve.c` |
| Vector EC test registration | `poke_lvl1/test/CMakeLists.txt` |
| Vector-vs-scalar smoke test | `poke_lvl1/test/vec-ec-test.c` |
| Ladder comparison | `poke_lvl1/test/ladder3pt-compare-test.c` |
| Ladder diagnostic | `poke_lvl1/test/ladder3pt-deep-test.c` |
| 8-way biscalar test | `poke_lvl1/test/biscalar-8x-test.c` |
| cubical ladder2x Weil regression | `poke_lvl1/test/cubical-ladder2x-weil-test.c` |
| cubical ladder2x scalar/vector benchmark | `poke_lvl1/test/cubical-ladder2x-bench.c` |
| vec_3isog protocol diff fixture | `poke_lvl1/test/vec3isog-protocol-diff-test.c` |

## BUILD NOTES

- CMake enables AVX-512 with `-mavx512f -mavx512ifma -mavx512vl -mavx512dq` for EC opt tests.
- `curve.c` is compiled into the optimized `poke_lvl1` EC target through `src/ec/opt/poke_lvl1`.
- `vec3isog-protocol-diff.test_poke_lvl1` is registered from `src/poke/opt/poke_lvl1/test/CMakeLists.txt` because it links protocol-shaped fixtures.
- Keep vector headers before scalar EC headers in include order when both are needed.

## VECTOR FUNCTION MAP

| Vectorized function | Scalar oracle | Purpose |
|---------------------|---------------|---------|
| `ladder3pt_2x4x1x1w` | `ec_ladder3pt` | 2-way 3-point ladder |
| `cubical_ladder2x_svt_2x4x1x1w` | `biext_ladder` / `weil_odd` | 2-way cubical ladder, raw `S`/`vT` loop writeback |
| `cubical_ladder2x_m0_2x4x1x1w` | `biext_ladder` / `weil_odd` | 2-way cubical ladder, multiply-input loop writeback |
| `xDBLMUL_8x1x1x1w` | `xDBLMUL` | 8-way double scalar multiplication |
| `vec_biscalar_8x1w` | `xDBLMUL` | 8-way wrapper |
| `xMUL_4x1x1x2w` | `xMUL` / `xMULv2` | 4-way scalar multiplication |
| `xDBL_8x1x1x1w` | `xDBL` / `xDBL_A24` | Point doubling |
| `xADD_8x1x1x1w` | `xADD` | Differential point addition |
| `xADD_2x4x1x1w` | `xADD` | 2-way parallel point addition |
| `xDBLADD_4x1x1x2w` | `xDBLADD` | Combined double-and-add |
| `xDBLADD_2x4x1x1w` | `xDBLADD` | 2-way double-and-add |
| `get_3_isog_1x2x2x2w` | `get_3_isog` | 3-isogeny coefficients |
| `eval_3_isog_8x1x1x1w` | `eval_3_isog` | 3-isogeny point evaluation |
| `xTPL_1x2x2x2w` | `xTPL` | Point tripling |
| `vec_3isog` | `ec_eval_three` | Full 3-isogeny chain evaluation |

## TESTS

```bash
ctest -V -R "vec-ec.test_poke_lvl1"
ctest -V -R "ladder3pt-compare.test_poke_lvl1"
ctest -V -R "cubical-ladder2x-weil.test_poke_lvl1"
ctest -V -R "biscalar-8x.test_poke_lvl1"
ctest -V -R "ladder3pt-deep.test_poke_lvl1"
ctest -V -R "vec3isog-protocol-diff.test_poke_lvl1"
./src/ec/opt/poke_lvl1/test/cubical-ladder2x-bench_poke_lvl1 20 30
```

## PITFALLS

- Scalar field elements use RADIX-64; vector field elements use RADIX-52. Never compare limbs directly.
- Normalize through canonical byte/field representations before scalar-vs-vector comparisons.
- The cubical ladder2x tests intentionally convert scalar cubical inputs to RADIX-52 inside the test; do not add a production scalar-to-vector cladder wrapper unless the protocol caller needs it.
- Existing `_SET(...)` arguments map to physical channels `7..0`, even when a design note describes a logical lane order.
- The cubical ladder2x DBL writeback currently divides both DBL coordinates by 4 with a broadcast Montgomery `1/4` multiply so scalar `biext_ladder` outputs match exactly before the Weil ratio check.
- `xMUL_4x1x1x2w` callers must keep `kbits <= SCALAR_MAXBITS` (448); the local clamp is a safety guard.
- Read `src/ec/POKE_LVL1_VECTOR_STATUS.md` before changing `vec_3isog`, vector ladder, or vector field interactions.
