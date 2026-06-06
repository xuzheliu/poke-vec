# src/ec/opt - Vectorized Elliptic Curves

**Updated:** 2026-06-06

## SCOPE

This directory owns the POKE level-1 AVX-512 curve implementation, vector cubical ladders, parallel odd-Weil dlog front-end, and pure EC vector regression tests. The code uses RADIX-52 field helpers from `src/gf/opt/` and compares against scalar EC oracles from `src/ec/ref/`.

Only `poke_lvl1` currently has optimized curve support.

## STRUCTURE

```text
src/ec/opt/
|-- include/       # curve.h: vector EC types, prototypes, helpers
|-- vec_ecx/       # curve.c, biextension_vec.c, dlog_weil_parallel.c
|-- cubical_ladder.md # S0/S1/T cubical ladder design note
|-- cubical_vecdesign.md # cladder2x vectorization design note
|-- cubical_hadamard_vecdesign.md # persistent-Hadamard cladder2x design note
|-- dlog_weil_parallel_design.md # odd-Weil dlog parallelization design note
|-- xDBLMULdesign.md
|-- xDBLMUL2_schedule_design.md
`-- poke_lvl1/     # CMake wiring and vector EC tests
```

## KEY FILES

| Task | File |
|------|------|
| Vector curve API | `include/curve.h` |
| cubical_ladder algorithm principle | `cubical_ladder.md` |
| cladder2x cubical vectorization design | `cubical_vecdesign.md` |
| persistent-Hadamard cladder2x design | `cubical_hadamard_vecdesign.md` |
| odd-Weil dlog parallel design | `dlog_weil_parallel_design.md` |
| xDBLMUL packing/schedule design | `xDBLMULdesign.md`, `xDBLMUL2_schedule_design.md` |
| AVX-512 curve kernels | `vec_ecx/curve.c` |
| Vector cubical ladder8x | `vec_ecx/biextension_vec.c` |
| Parallel odd-Weil dlog | `vec_ecx/dlog_weil_parallel.c` |
| Vector EC test registration | `poke_lvl1/test/CMakeLists.txt` |
| Vector-vs-scalar smoke test | `poke_lvl1/test/vec-ec-test.c` |
| Ladder comparison | `poke_lvl1/test/ladder3pt-compare-test.c` |
| 8-way biscalar test | `poke_lvl1/test/biscalar-8x-test.c` |
| cubical ladder2x Weil regression | `poke_lvl1/test/cubical-ladder2x-weil-test.c` |
| cubical ladder8x regression | `poke_lvl1/test/cubical-ladder8x-test.c` |
| parallel odd-Weil dlog regression | `poke_lvl1/test/dlog-weil-parallel-test.c` |
| cubical ladder2x scalar/vector benchmark | `poke_lvl1/test/cubical-ladder2x-bench.c` |
| parallel odd-Weil dlog benchmark | `poke_lvl1/test/dlog-weil-parallel-bench.c` |
| vec_3isog protocol diff fixture | `poke_lvl1/test/vec3isog-protocol-diff-test.c` |
| xDBLMUL regressions | `poke_lvl1/test/xdbmul-small-test.c`, `xdbmul-4x-test.c` |
| xMUL/xDBLMUL benches | `poke_lvl1/test/xmul-vector-bench.c`, `xdbmul-vector-bench.c`, `xmulv3-4x-bench.c` |
| lift/recovery and sqrt benches | `poke_lvl1/test/lift-recovery-4x-bench.c`, `radix-sqrt-bench.c` |

## BUILD NOTES

- CMake enables AVX-512 with `-mavx512f -mavx512ifma -mavx512vl -mavx512dq` for EC opt tests.
- `curve.c`, `biextension_vec.c`, and `dlog_weil_parallel.c` are compiled into the optimized `poke_lvl1` EC target through `src/ec/opt/poke_lvl1`.
- `vec3isog-protocol-diff.test_poke_lvl1` is registered from `src/poke/opt/poke_lvl1/test/CMakeLists.txt` because it links protocol-shaped fixtures.
- Keep vector headers before scalar EC headers in include order when both are needed.

## VECTOR FUNCTION MAP

| Vectorized function | Scalar oracle | Purpose |
|---------------------|---------------|---------|
| `ladder3pt_2x4x1x1w` | `ec_ladder3pt` | 2-way 3-point ladder |
| `cubical_ladder2x_svt_2x4x1x1w` | `biext_ladder` / `weil_odd` | 2-way cubical ladder, raw `S`/`vT` loop writeback |
| `cubical_ladder2x_m0_2x4x1x1w` | `biext_ladder` / `weil_odd` | 2-way cubical ladder, multiply-input loop writeback |
| `cubical_ladder2x_direct_2x4x1w` | `biext_ladder` / `weil_odd` | comparison-only direct 2-way cubical ladder over `fp2_*_2x4x1w` |
| `cubical_ladder8x_8x1x1x1w` | `biext_ladder` / `weil_odd` | 8-way cubical ladder for odd-Weil pairing jobs |
| `ec_dlog_weil_5_pairing_parallel_52` | `ec_dlog_weil_5` | POKE lvl1 RADIX-52 parallel 5-power dlog front-end |
| `ec_dlog_weil_35_pairing_parallel_52` | `ec_dlog_weil_35` | POKE lvl1 RADIX-52 parallel 3/5-power dlog front-end |
| `xDBLMUL_8x1x1x1w` | `xDBLMUL` | 8-way double scalar multiplication |
| `vec_biscalar_8x1w` | `xDBLMUL` | 8-way wrapper |
| `xDBL_8x1x1x1w` | `xDBL` / `xDBL_A24` | Point doubling |
| `xADD_8x1x1x1w` | `xADD` | Differential point addition |
| `xADD_2x4x1x1w` | `xADD` | 2-way parallel point addition |
| `xDBLADD_2x4x1x1w` | `xDBLADD` | 2-way double-and-add |
| `get_3_isog_1x2x2x2w` | `get_3_isog` | 3-isogeny coefficients |
| `eval_3_isog_8x1x1x1w` | `eval_3_isog` | 3-isogeny point evaluation |
| `xTPL_1x2x2x2w` | `xTPL` | Point tripling |
| `vec_3isog` | `ec_eval_three` | Full 3-isogeny chain evaluation |

## CUBICAL LADDER2X SCOPE

The vector cubical ladder entry points inside `src/ec/opt` are:

| Function | Loop boundary style | Current caller status |
|----------|---------------------|-----------------------|
| `cubical_ladder2x_svt_2x4x1x1w` | raw `S` plus duplicated `vT` writeback | used by `cubical-ladder2x-weil.test` and `cubical-ladder2x-bench` |
| `cubical_ladder2x_m0_2x4x1x1w` | multiply-input `m0_l` / `m0_r` writeback | used by `cubical-ladder2x-weil.test` and `cubical-ladder2x-bench` |
| `cubical_ladder2x_direct_2x4x1w` | direct `S0`/`S1`/`T` loop over `fp2_*_2x4x1w` | comparison-only path in `biextension_vec.c`; used by `cubical-ladder2x-weil.test` and `cubical-ladder2x-bench` |

All three functions compute the odd-Weil-pairing pair of cubical ladders in one
vector call:

```text
cLADDER(n; P, Q, P - Q) -> Q + nP, nP
cLADDER(n; Q, P, Q - P) -> P + nQ, nQ
```

The optimized protocol does not call these cladder2x functions as public
protocol boundary functions. It reaches `cubical_ladder2x_m0_2x4x1x1w`
indirectly through `dlog_weil_parallel.c` for the tail odd-Weil pairing jobs
after the 8-way batch. Tests and benchmarks still normalize scalar cubical
inputs locally, convert them to RADIX-52, convert vector outputs back to scalar
form, and compare Weil `ratio` values against scalar oracles.

### Real Dependencies

Shared helpers required by the internally reordered `svt` and `m0` cladder2x functions:

- `vfp2_permute_8x1x1w`, `vfp2_blend_8x1x1w` for fixed lane movement.
- `fp2_52_set_zero_local`, `fp2_52_set_one_local`,
  `ec_point_52_set_zero_local` for the cubical zero initialization.
- `cubical_round_core_8x1x1w` for the common arithmetic body.
- `cubical_product_hadamard_8x1x1w`, `cubical_build_sq0_input_8x1x1w`,
  `cubical_sigma_eps_8x1x1w`, `cubical_build_sq1_input_8x1x1w`,
  `cubical_build_m1_l_8x1x1w`, and `cubical_build_m1_r_8x1x1w`, which are
  private pieces of the common arithmetic body.
- `cubical_dbl_postmix_terms_8x1x1w` for the final cubical DBL
  writeback; it intentionally leaves the DBL lanes in the natural `x4`
  representative used by the QQx4 scalar comparison reference.

Writeback-style-specific helpers:

- `svt` path: `cubical_pack_svt_8x1x1w`, `cubical_swap_s_8x1x1w`,
  `fp2hadamard_cubical_svt_8x1x1w`, `fp2postmix_cubical_svt_8x1x1w`.
- `m0` path: `cubical_pack_m0_8x1x1w`, `cubical_swap_m0_8x1x1w`,
  `fp2hadamard_cubical_m0_l_8x1x1w`, `fp2hadamard_cubical_m0_r_8x1x1w`,
  `fp2postmix_cubical_m0_8x1x1w`.

### Not Used By The Vector Cladder2x APIs

- The design notes `cubical_ladder.md`, `cubical_vecdesign.md`, and
  `cubical_hadamard_vecdesign.md` are documentation only; they are not compiled
  and are not runtime dependencies.
- No production scalar-to-vector cubical wrapper exists. Tests and benchmarks
  perform the scalar normalization/conversion locally.
- The current vector cladder2x APIs receive `PQ` for signature symmetry, but
  the implementation uses the inverse x-coordinate `ixPQ`; the point itself is
  not read because x-only cubical addition has the same x-coordinate for
  `P - Q` and `Q - P`.
- Existing scalar cubical functions in `src/ec/ref` are oracles and protocol
  callers for the reference path. They are not dependencies of the optimized
  vector cladder2x implementation, except through the tests.
- `cubical_ladder2x_direct_2x4x1w` is not a protocol integration boundary; it
  exists to compare the direct `biextension_vec.c` loop against the internally
  reordered `svt`/`m0` variants.
- All current `cubical_*` helpers in `vec_ecx/curve.c` are either common
  arithmetic pieces or writeback-specific dependencies of the internally
  reordered vector cladder2x entry points; no unused `cubical_*` implementation
  is retained there.

## TESTS

```bash
ctest -V -R "vec-ec.test_poke_lvl1"
ctest -V -R "ladder3pt-compare.test_poke_lvl1"
ctest -V -R "cubical-ladder2x-weil.test_poke_lvl1"
ctest -V -R "cubical-ladder8x.test_poke_lvl1"
ctest -V -R "dlog-weil-parallel.test_poke_lvl1"
ctest -V -R "biscalar-8x.test_poke_lvl1"
ctest -V -R "xdbmul-small.test_poke_lvl1"
ctest -V -R "xdbmul-4x.test_poke_lvl1"
ctest -V -R "vec3isog-protocol-diff.test_poke_lvl1"
./src/ec/opt/poke_lvl1/test/cubical-ladder2x-bench_poke_lvl1 20 30
./src/ec/opt/poke_lvl1/test/dlog-weil-parallel-bench_poke_lvl1 20 30
```

## PITFALLS

- Scalar field elements use RADIX-64; vector field elements use RADIX-52. Never compare limbs directly.
- Normalize through canonical byte/field representations before scalar-vs-vector comparisons.
- The cubical ladder2x tests intentionally convert scalar cubical inputs to RADIX-52 inside the test; do not add a production scalar-to-vector cladder wrapper unless the protocol caller needs it.
- Existing `_SET(...)` arguments map to physical channels `7..0`, even when a design note describes a logical lane order.
- Parallel dlog code uses fixed pairing job schedules; update `dlog_weil_parallel_design.md` when changing those schedules or lane assignments.
- The cubical ladder2x DBL writeback intentionally does not divide the DBL
  coordinates by 4. Raw exact comparisons should use the scalar
  `biext_ladder_qq4_reference`; production scalar ref still uses unscaled
  `cubicalDBL`, and the Weil ratio comparison remains the acceptance gate.
- Read `src/ec/POKE_LVL1_VECTOR_STATUS.md` before changing `vec_3isog`, vector ladder, or vector field interactions.
