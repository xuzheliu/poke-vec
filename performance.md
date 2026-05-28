# POKE Benchmark Results

Measured values use `BENCH_UNITS=cycles`. Layer-by-layer measurements were run with
`taskset -c 8` and `CMAKE_BUILD_TYPE=Release`. The 2026-05-06 lvl1 protocol-detail
refresh uses two 100-loop runs and reports their arithmetic mean. Protocol
scalar-vs-vector totals compare `build-ref` (`ref`) with `build` (`opt`) for
`poke_lvl1`.

When rows cover the same benchmark target, the local pinned-core results in this
file take precedence over older benchmark notes.

## Layer 1: finite field

### `fp` scalar vs vector interfaces

Command:
`taskset -c 8 ./build/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp_interfaces 100000 20`

| op | interface | lanes | call median | per-`fp` median | scalar baseline | speedup vs scalar |
|---|---|---:|---:|---:|---:|---:|
| add | `fp_add` | 1 | 32.02 | 32.02 | 32.02 | 1.00x |
| add | `fp8_add_mod` | 8 | 46.31 | 5.79 | 32.02 | 5.53x |
| add | `fp4_add_mod` | 4 | 77.64 | 19.41 | 32.02 | 1.65x |
| sub | `fp_sub` | 1 | 25.41 | 25.41 | 25.41 | 1.00x |
| sub | `fp8_sub_mod` | 8 | 51.38 | 6.42 | 25.41 | 3.96x |
| sub | `fp4_sub_mod` | 4 | 76.89 | 19.22 | 25.41 | 1.32x |
| mul | `fp_mul` | 1 | 139.39 | 139.39 | 139.39 | 1.00x |
| mul | `fp8_mont_mul` | 8 | 217.82 | 27.23 | 139.39 | 5.12x |
| mul | `fp4_mont_mul` | 4 | 301.29 | 75.32 | 139.39 | 1.85x |
| sqr | `fp_sqr` | 1 | 138.20 | 138.20 | 138.20 | 1.00x |
| sqr | `fp8_mont_sqr` | 8 | 225.56 | 28.20 | 138.20 | 4.90x |
| sqr | `fp4_mont_sqr` | 4 | 278.95 | 69.74 | 138.20 | 1.98x |

### `fp8_mont_sqr` dedicated square vs multiply-kernel square

Correctness check:
`ctest --test-dir build --output-on-failure -R poke_test_gf_poke_lvl1_fp8_vec_scalar_fips`

Command:
`taskset -c 8 ./build/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp_interfaces 1000000 20`

Measured on 2026-05-20 with `CMAKE_BUILD_TYPE=Release`. Results below are the
arithmetic mean of two pinned-core runs. `fp8_mont_mul_self` calls
`fp8_montgomery_mul(&r, &r, &r)`, so it measures the multiplication kernel used
as a square operation. `fp8_mont_sqr` uses the dedicated FIPS square product
plus the shared Montgomery reduction path. The two rows produced the same
checksum in both runs.

| interface | kernel path | call median | call average | per-`fp` median | speedup vs `fp8_mont_mul_self` |
|---|---|---:|---:|---:|---:|
| `fp8_mont_mul` | multiplication, `r * b` | 231.13 | 233.25 | 28.89 | n/a |
| `fp8_mont_mul_self` | multiplication, `r * r` | 235.77 | 236.51 | 29.47 | 1.000x |
| `fp8_mont_sqr` | dedicated square | 219.56 | 221.51 | 27.45 | 1.074x |

The dedicated square saves 16.22 cycles per `fp8` call versus computing the same
square through the multiplication kernel, a 6.88% median-cycle reduction.

### `fp2` scalar vs vector interfaces

Command:
`taskset -c 8 ./build/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_interfaces 100000 20`

The `2x4x1w` rows pack two `fp2` values into one `fp8_52` using active lanes
`0/2/4/6`. Add/sub are strict packed `fp8` add/sub on those active lanes; mul uses
one bottom-level `fp8_montgomery_mul`; sqr uses a dedicated square path computing
`re = x^2 - y^2` and `im = 2xy`.

| op | interface | logical `fp2` lanes | call median | per-`fp2` median | scalar baseline | speedup vs scalar |
|---|---|---:|---:|---:|---:|---:|
| add | `fp2_add` | 1 | 45.31 | 45.31 | 45.31 | 1.00x |
| add | `fp2_add_8x1x1w` | 8 | 62.55 | 7.82 | 45.31 | 5.79x |
| add | `fp2_add_4x1x2w` | 4 | 116.94 | 29.23 | 45.31 | 1.55x |
| add | `fp2_add_2x4x1w` | 2 | 54.83 | 27.41 | 45.31 | 1.65x |
| sub | `fp2_sub` | 1 | 45.36 | 45.36 | 45.36 | 1.00x |
| sub | `fp2_sub_8x1x1w` | 8 | 71.19 | 8.90 | 45.36 | 5.10x |
| sub | `fp2_sub_4x1x2w` | 4 | 75.54 | 18.88 | 45.36 | 2.40x |
| sub | `fp2_sub_2x4x1w` | 2 | 59.25 | 29.63 | 45.36 | 1.53x |
| mul | `fp2_mul` | 1 | 513.30 | 513.30 | 513.30 | 1.00x |
| mul | `fp2_mul_8x1x1w` | 8 | 847.99 | 106.00 | 513.30 | 4.84x |
| mul | `fp2_mul_4x1x2w` | 4 | 1056.56 | 264.14 | 513.30 | 1.94x |
| mul | `fp2_mul_4x2x1w` | 4 | 491.50 | 122.87 | 513.30 | 4.18x |
| mul | `fp2_mul_2x4x1w` | 2 | 313.03 | 156.52 | 513.30 | 3.28x |
| mul | `fp2_mul_2x2x2w` | 2 | 635.21 | 317.61 | 513.30 | 1.62x |
| sqr | `fp2_sqr` | 1 | 398.92 | 398.92 | 398.92 | 1.00x |
| sqr | `fp2_sqr_8x1x1w` | 8 | 548.07 | 68.51 | 398.92 | 5.82x |
| sqr | `fp2_sqr_4x1x2w` | 4 | 654.52 | 163.63 | 398.92 | 2.44x |
| sqr | `fp2_sqr_4x2x1w` | 4 | 486.77 | 121.69 | 398.92 | 3.28x |
| sqr | `fp2_sqr_2x4x1w` | 2 | 311.51 | 155.75 | 398.92 | 2.56x |
| sqr | `fp2_sqr_2x2x2w` | 2 | 361.92 | 180.96 | 398.92 | 2.20x |

## Layer 2: curve / cubical ladder

### Production dlog35 Weil-pair fixture

Correctness test:
`ctest -V -R cubical-ladder2x-weil.test_poke_lvl1`

Command:
`taskset -c 8 ./build/src/ec/opt/poke_lvl1/test/cubical-ladder2x-bench_poke_lvl1 30 50`

Measured on 2026-05-22 with `CMAKE_BUILD_TYPE=Release`.

One measured batch contains 5 production `ec_dlog_weil_35` Weil pairs, i.e. 10
logical `THREE_FIVE_pF` cubical ladders, with `THREE_FIVE_bitlen=299`.
`per_2x_bit` is one two-ladder Weil pair per scalar bit; `per_ladder_bit` is one
logical ladder per scalar bit.

Reference cladder: `ref_biext_2x`, scalar ref `biext_ladder` twice per Weil
pair. `cladder2x_direct` is the comparison-only direct `biextension_vec.c` loop
over `fp2_*_2x4x1w` and `A24.x`; `svt`/`m0` use the internally reordered
`curve.c` paths and `curve.A`.

| cladder path | batch median | per-2x bit | per-ladder bit | speedup vs refcladder | cycle reduction vs refcladder |
|---|---:|---:|---:|---:|---:|
| `ref_biext_2x` | 22476004.40 | 15034.12 | 7517.06 | 1.000x | 0.00% |
| `cladder2x_svt` | 5890320.72 | 3940.01 | 1970.01 | 3.816x | 73.79% |
| `cladder2x_m0` | 5833742.24 | 3902.17 | 1951.08 | 3.853x | 74.04% |
| `cladder2x_direct` | 7835521.38 | 5241.15 | 2620.58 | 2.868x | 65.14% |

### `curve.c` 3-isogeny chain evaluation

Command:
`taskset -c 8 ./build/src/ec/opt/poke_lvl1/test/vec3isog-bench_poke_lvl1 20 1`

Fixture: `E0` 3-isogeny chain with `POWER_OF_3=162` and six evaluated points.
The benchmark includes per-iteration input copies so every measured call starts
from the same kernel, curve, and evaluation-point snapshot.

| interface | implementation | median | average | per-point median | speedup vs scalar |
|---|---|---:|---:|---:|---:|
| `ec_eval_three` | scalar ref chain evaluation | 8399672.00 | 8432855.55 | 1399945.33 | 1.000x |
| `vec_3isog` | `curve.c` linear vector chain evaluation | 46082410.00 | 46390018.05 | 7680401.67 | 0.182x |
| `vec_3isog_strategy` | `curve.c` strategy-based vector chain evaluation | 3077164.00 | 3084596.80 | 512860.67 | 2.730x |

### x-only scalar multiplication vector interfaces

Correctness test:
`ctest -V -R "vec-ec.test_poke_lvl1"`

Command:
`taskset -c 8 ./build/src/ec/opt/poke_lvl1/test/xmul-vector-bench_poke_lvl1`

Measured on 2026-05-25 with `CMAKE_BUILD_TYPE=Release`. The benchmark fixture is
`E0`, `POWER_OF_2=128`, and `outer=20 inner=10`. Rows measure the native
interface call cost after benchmark-local input setup. The 4-way `xMUL_*`
interfaces expose the current two-scalar ABI: slots 0/2 use `w1`, slots 1/3 use
`w2`. `xMUL_8x1x1x1w` accepts one independent scalar per lane. The `xMULv3` row
also computes the successor `[s+1]P`, so it is only directly comparable when the
caller can use that ABI or can ignore the extra outputs.

| interface | logical points/call | median total | average total | median/point | average/point |
|---|---:|---:|---:|---:|---:|
| `scalar_xMULv2_1x` | 1 | 907063.80 | 930534.77 | 907063.80 | 930534.77 |
| `xMUL_2x4x1x1w` | 2 | 391939.60 | 428884.59 | 195969.80 | 214442.30 |
| `xMUL_4x1x1x2w` | 4 | 1664514.00 | 1729515.21 | 416128.50 | 432378.80 |
| `xMUL_4x2x1x1w` | 4 | 834290.60 | 882920.29 | 208572.65 | 220730.07 |
| `xMUL_8x1x1x1w` | 8 | 1204189.60 | 1209620.50 | 150523.70 | 151202.56 |
| `xMULv3_4x2x1x1w+succ` | 4 | 746377.00 | 772246.52 | 186594.25 | 193061.63 |

Partial-batch choice from these median totals:

| useful instances | preferred plain-`xMUL` composition | estimated total | estimated useful-point cost | note |
|---:|---|---:|---:|---|
| 3 | `2 * xMUL_2x4x1x1w` with one dummy lane | 783879.20 | 261293.07 | Best for three arbitrary scalars. One padded `xMUL_8x1x1x1w` costs 1204189.60. |
| 6 | `3 * xMUL_2x4x1x1w` | 1175818.80 | 195969.80 | Slightly cheaper than one padded `xMUL_8x1x1x1w` at 1204189.60; use 8x if a single packed call is simpler or input layout is already 8-lane. |

If the caller needs `[s+1]P` as well, or can use the `xMULv3` two-scalar ABI,
one padded `xMULv3_4x2x1x1w` call is the fastest measured 3-instance option
(746377.00 total, 248792.33 per useful point).

## Layer 2.5: HD theta opt microkernels

Current `src/hd/opt` still routes the full HD chain through the ref HD target for
buildability, but the lvl1 opt build compiles the `generic_step.c`, `gluing_step.c`, and
`spiliting_step.c` vector microkernels into `poke_hd_poke_lvl1`. The rows below are
kernel-local scalar-vs-vector measurements, not a full protocol-level HD chain
replacement.

Correctness check:
`ctest --test-dir build --output-on-failure -R "hd-generic-step|hd-gluing-step"`

Commands:

- Generic step: `taskset -c 8 ./build/src/hd/opt/hd-generic-step.test_poke_lvl1 1000`, 3 runs averaged
- Packed chain: `taskset -c 8 ./build/src/hd/opt/hd-generic-step.test_poke_lvl1 400 30`, 3 runs averaged
- Gluing step: `taskset -c 8 ./build/src/hd/opt/hd-gluing-step.test_poke_lvl1 200000`, 3 runs averaged

### Generic theta evaluation

| interface | logical points/batch | batch cycles | per-point cycles | speedup vs scalar |
|---|---:|---:|---:|---:|
| `theta_isogeny_eval` scalar ref | 1 | 4415.42 | 4415.42 | 1.00x |
| `theta_generic_eval_2x` | 2 | 2054.73 | 1027.37 | 4.30x |
| `theta_generic_eval_4x` | 4 | 3594.57 | 898.64 | 4.91x |
| `theta_generic_eval_8x` | 8 | 6487.04 | 810.88 | 5.45x |

### Theta doubling

| interface | logical points/batch | batch cycles | per-point cycles | speedup vs scalar |
|---|---:|---:|---:|---:|
| `double_point` scalar ref | 1 | 7877.00 | 7877.00 | 1.00x |
| `theta_dbl_2x` | 2 | 3549.38 | 1774.69 | 4.44x |

### Theta precomputation

| interface | cycles/call | speedup vs scalar |
|---|---:|---:|
| `theta_precomputation` scalar ref | 7932.06 | 1.00x |
| `theta_precomp_1x8x1x1w` | 2860.26 | 2.77x |
| `theta_precomp_1x4x2x1w_2s2m` | 2565.40 | 3.09x |
| `theta_precomp_1x4x2x1w_3m1s` | 2235.82 | 3.55x |


### Theta product structure to elliptic product

Command:
`taskset -c 8 ./build/src/hd/opt/hd-generic-step.test_poke_lvl1 1000`, 3 runs averaged

Measured on 2026-05-22 with `CMAKE_BUILD_TYPE=Release`. The benchmark compares
the scalar ref-side `theta_product_structure_to_elliptic_product()` against the
RADIX-52 `theta_to_product_1x4x2x1w()` kernel on the same theta-null input. The
test harness uses `reps=256000` internally for this sub-benchmark.

| interface | cycles/call | speedup vs scalar |
|---|---:|---:|
| `theta_product_structure_to_elliptic_product` scalar ref | 5489.25 | 1.00x |
| `theta_to_product_1x4x2x1w` | 901.78 | 6.09x |

### Generic codomain

| operation | scalar cycles | vector cycles | speedup |
|---|---:|---:|---:|
| `theta_isogeny_comput` direct codomain vs `theta_codomain_8torsion_1x8x1x1w` | 11115.31 | 2998.10 | 3.71x |
| cached codomain vs `theta_codomain_8torsion_1x8x1x1w` | 9566.91 | 3917.95 | 2.44x |

### Packed `(2,2)` chain compute

Command:
`taskset -c 8 ./build/src/hd/opt/hd-generic-step.test_poke_lvl1 400 30`

Measured on 2026-05-25 with `CMAKE_BUILD_TYPE=Release`. Results are the
arithmetic mean of three pinned-core runs. The test verifies
`theta_chain_compute1x()` against the protocol-shaped ref point-evaluation
path, then times the ref and opt boundaries separately. The stage rows are
separate microbenchmarks; the measured rows are timed end-to-end in one loop.

The ref comparison row is aligned to the four-stage flow around
`eval_dimtwo_isog`: `theta_chain_comput_strategy()`, the two `lift_basis()`
calls for `BASIS_THREE` and `BASIS_C`, the three Jacobian `ADD` operations
forming `P23x`, `Q23x`, and `PmQ23x`, and the six
`theta_chain_eval_special_case()` calls inside `eval_dimtwo_isog`. It excludes
`ec_curve_to_basis_35()` and other setup/copying inside `eval_dimtwo_isog`;
those are listed separately below.

The opt row measures `theta_chain_compute1x()` from packed RADIX-52 Montgomery
kernel/eval/curve inputs. This includes the three current opt stages: x-only
stack and gluing package, packed generic `(2,2)` chain, and final
splitting/product conversion for six special-eval points.

| path | cycles/op | speedup vs ref four-stage flow |
|---|---:|---:|
| ref `strategy + lift_basis + jacobian_add + 6 eval` | 20735016.79 | 1.00x |
| opt `theta_chain_compute1x` + writeback, packed inputs | 4300555.60 | 4.82x |
| opt prepare inputs + `theta_chain_compute1x` + writeback | 5551327.95 | 3.74x |

Opt stage split:

| opt stage | cycles/op |
|---|---:|
| prepare inputs feeding `theta_chain_compute1x` | 1249134.15 |
| `theta_chain_compute1x` only | 4334152.97 |
| `theta_chain_writeback_ec_point_52` only | 262.20 |
| separately timed staged total | 5583549.32 |
| measured compute + writeback | 4300555.60 |
| measured prepare + compute + writeback | 5551327.95 |

Vectorized `(2,2)` strategy comparison:

The opt chain now also checks the vector-cost-model schedule `stragey22` against
the same scalar oracle.  The model-estimated chain cost is slightly lower than
the ref-derived schedule (`3379382.71` vs `3383610.71` model units, `1.0013x`),
with a different initial gluing prefix (`56, 34, 22, 13` instead of
`49, 34, 21, 13, 8`).  The measured compute-only timing is noisy at this
granularity; the end-to-end compute+writeback row is more stable.

| strategy | avg `theta_chain_compute1x` | median `theta_chain_compute1x` | avg compute + writeback | median compute + writeback |
|---|---:|---:|---:|---:|
| ref `strategies[2]` | 4407174.92 | 4300919.87 | 4662669.23 | 4616589.40 |
| vector `stragey22` | 4600052.22 | 4235091.13 | 4356890.92 | 4351328.07 |
| speedup, old/new | 0.9581x | 1.0156x | 1.0702x | 1.0610x |

Raw `stragey22` pinned-core runs:

| run | `strategies[2]` compute | `stragey22` compute | compute speedup | `strategies[2]` compute+writeback | `stragey22` compute+writeback | compute+writeback speedup |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 4300919.87 | 4223797.53 | 1.0183x | 5056449.73 | 4176409.00 | 1.2107x |
| 2 | 4702047.57 | 5361268.00 | 0.8770x | 4314968.57 | 4351328.07 | 0.9916x |
| 3 | 4218557.33 | 4235091.13 | 0.9961x | 4616589.40 | 4542935.70 | 1.0162x |

Ref four-stage split:

| ref stage | cycles/op | share |
|---|---:|---:|
| `theta_chain_comput_strategy` | 16010626.11 | 77.22% |
| two `lift_basis` calls | 1314563.65 | 6.34% |
| three Jacobian `ADD` operations | 53533.29 | 0.26% |
| six `theta_chain_eval_special_case` calls | 3356293.74 | 16.19% |

Excluded ref-side setup diagnostics:

| excluded item | cycles/op | note |
|---|---:|---|
| `ec_curve_to_basis_35` for `RS` | 11439021.35 | `eval_dimtwo_isog` internal setup, not in the four-stage comparison total |
| other setup/copying | 6942.02 | not in the four-stage comparison total |

Raw pinned-core runs:

| run | ref four-stage flow | opt compute + writeback | opt full prepare + compute + writeback | speedup compute+writeback | speedup fullprep |
|---:|---:|---:|---:|---:|---:|
| 1 | 21202966.29 | 4412975.93 | 5624169.77 | 4.80x | 3.77x |
| 2 | 20247260.99 | 4248539.37 | 5500764.67 | 4.77x | 3.68x |
| 3 | 20754823.10 | 4240151.50 | 5529049.40 | 4.89x | 3.75x |

Input-preparation diagnostics:

| prepare sub-benchmark | cycles/op |
|---|---:|
| full prepare | 1346411.34 |
| kernel/eval RADIX-64 to RADIX-52 conversion | 9251.99 |
| precomputed point preparation after kernel/eval already RADIX-52 | 1239228.92 |
| 6-way RADIX-64 batch inversion | 121735.15 |
| 8-way RADIX-64 batch inversion | 117632.42 |
| 6-way RADIX-52 batch inversion | 82415.00 |
| RADIX-64 batch inversion plus affine curve coefficients | 110435.45 |
| x/y recovery in RADIX-64 fixture path | 2114954.28 |
| x/y RHS without sqrt | 8365.57 |
| four RADIX-64 square roots, old path | 2141505.86 |
| two RADIX-64 square roots | 1106239.63 |
| two `1/(2yP)` inversions | 104098.21 |
| 2-way RADIX-52 y recovery from `P` and `PmQ` | 1906.68 |
| final RADIX-52 output packing | 4459.33 |

### Gluing step interface comparisons

Correctness test and benchmark:
`taskset -c 8 ./build/src/hd/opt/hd-gluing-step.test_poke_lvl1 200000`

Measured on 2026-05-21 with `CMAKE_BUILD_TYPE=Release`. Results are the
arithmetic mean of three pinned-core runs. The test compares each candidate path
against the listed reference path used by the gluing step fixture.

| operation | reference path | candidate path | logical points/call | reference batch cycles | candidate batch cycles | reference point cycles | candidate point cycles | speedup vs reference |
|---|---|---|---:|---:|---:|---:|---:|---:|
| Jacobian add components | 4x scalar `jac_add_components` | `jac_addcomponents_4x2x1w` | 4 | 30600.39 | 7757.30 | 7650.10 | 1939.33 | 3.94x |
| gluing change of basis | scalar core fragment | `gluing_changeofbasis_1x8x1x1w` | n/a | 175699.80 | 115211.26 | n/a | n/a | 1.52x |
| gluing change of basis | scalar full-from-8 fragment | `gluing_changeofbasis_1x8x1x1w` | n/a | 186110.95 | 115211.26 | n/a | n/a | 1.62x |
| gluing codomain | 2x scalar `base_change` + codomain lanes | `gluing_codomain_lowlat_1x8x1x1w` | 2 | 28631.57 | 6612.74 | 14315.78 | 3306.37 | 4.33x |
| product-to-theta | 4x scalar `base_change` | 2x `gluing_product_to_theta_2x` calls | 4 | 48025.83 | 9305.62 | 12006.46 | 2326.41 | 5.16x |
| product-to-theta | 4x scalar `base_change` | `gluing_product_to_theta_4x` | 4 | 48025.83 | 9178.64 | 12006.46 | 2294.66 | 5.23x |
| product-to-theta | 2x vector calls | `gluing_product_to_theta_4x` | 4 | 9305.62 | 9178.64 | 2326.41 | 2294.66 | 1.01x |
| special gluing eval | 2x scalar `gluing_eval_point_special_case` | `gluing_eval_special_2x` | 2 | 28314.24 | 6584.29 | 14157.12 | 3292.14 | 4.30x |

The current gluing-step benchmark now covers the new fused change-of-basis,
low-latency codomain, 4-way product-to-theta, special eval, and Jacobian
add-component helpers. The 4x product-to-theta path is only slightly faster than
two 2x calls in this fixture, but both are about 5x faster than four scalar
`base_change` calls.

#### General gluing eval 2x wrapper

Correctness and benchmark command:
`taskset -c 8 ./build/src/hd/opt/hd-gluing-step.test_poke_lvl1 50000`

Measured on 2026-05-22 with `CMAKE_BUILD_TYPE=Release`. This is one pinned-core
run with 50000 repetitions. The `gluing_eval_2x` wrapper takes already-packed
`PX/PY/PZ/QX/QY/QZ/A`, packed `yyxx`, and packed `N`; it performs
`jac_addcomponents_4x2x1w` followed by `gluing_eval_components_2x` internally
without scalar input packing, output unpacking, or repacking. Correctness checks
confirm exact equality with the split vector path and projective equivalence with
the current legacy `gluing_eval_point` path on the same gluing fixture.

| operation | scalar reference | vector interface | logical points/call | scalar batch cycles | vector batch cycles | scalar point cycles | vector point cycles | speedup |
|---|---|---|---:|---:|---:|---:|---:|---:|
| general gluing eval core | scalar `ref_gluing_eval_components` | `gluing_eval_components_2x` | 2 | 58893.85 | 12093.84 | 29446.93 | 6046.92 | 4.87x |
| general gluing eval end-to-end oracle | scalar `jac_to_xz_add_components` + `ref_gluing_eval_components` | `gluing_eval_2x` | 2 | 87238.26 | 19624.05 | 43619.13 | 9812.02 | 4.45x |
| general gluing eval legacy comparison | legacy `gluing_eval_point` with internal Jacobian add | `gluing_eval_2x` | 2 | 131644.01 | 19624.05 | 65822.01 | 9812.02 | 6.71x |

Single-run measurements for this small wrapper fluctuate by roughly 5-10% across
local runs, so use repeated pinned-core median/min runs before treating small
deltas as meaningful.

### Gluing stack y-recovery

Correctness check:
`ctest --test-dir build --output-on-failure -R "vec-ec.test_poke_lvl1"`

Command:
`taskset -c 8 ./build/src/ec/opt/poke_lvl1/test/lift-recovery-4x-bench_poke_lvl1 50 10000`

Measured on 2026-05-20 with `CMAKE_BUILD_TYPE=Release`.  Two pinned-core runs
are recorded because this small EC kernel is sensitive to local scheduling
noise.  `vector_recovery_core` measures only
`lift_point_from_y_and_next_4x2x1w()` on already-packed `fp8_52 / 4x2x1w`
inputs.  `vector_pack_kernel_unpack` includes the current benchmark wrapper
that packs four separated `fp2_52t` inputs, calls the vector kernel, and unpacks
the result back to four scalar Jacobian points.

| interface | logical recoveries/call | run1 median | run2 median | per-lane median range | speedup vs 4 scalar calls |
|---|---:|---:|---:|---:|---:|
| 4x `lift_point_from_y_and_next` scalar | 4 | 30261.24 | 31235.69 | 7565.31-7808.92 | 1.000x |
| `lift_point_from_y_and_next_4x2x1w` core | 4 | 7828.08 | 7802.41 | 1950.60-1957.02 | 3.866x-4.003x |
| pack + vector core + unpack | 4 | 11428.49 | 12431.45 | 2857.12-3107.86 | 2.513x-2.648x |

Conclusion: if the gluing stack directly keeps the `fp8_52 / 4x2x1w` layout,
y-recovery is approximately a 4x win.  If every call temporarily packs and
unpacks four separated `fp2_52t` values, data movement eats a large part of the
gain, but the path is still clearly faster than four scalar recoveries.

## Layer 3: POKE protocol

### POKE lvl1 scalar vs vector totals

Commands:

- Scalar: `taskset -c 8 ./build-ref/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 100`
- Vector/opt: `taskset -c 8 ./build/src/poke/opt/poke_lvl1/test/poke-test_poke_lvl1 100`

Measured sequentially on 2026-05-28 with `CMAKE_BUILD_TYPE=Release`.  Do not
run the scalar and vector commands concurrently on the same pinned CPU; doing so
causes the two benchmark processes to contend for CPU 8 and inflates the cycle
counts.

| operation | scalar/ref cycles/op | vector/opt cycles/op | speedup |
|---|---:|---:|---:|
| keygen | 166392966.01 | 120578516.87 | 1.38x |
| encrypt | 38815754.90 | 10004157.48 | 3.88x |
| decrypt | 56558371.52 | 52571597.83 | 1.08x |
| keygen+encrypt+decrypt | 261767092.43 | 183154272.18 | 1.43x |

The current lvl1 optimized protocol path improves all three measured
`poke-test.c` stages in this run; `encrypt` remains the dominant win, and the
current optimized HD/keygen path moves `keygen` further ahead of the scalar
reference in this working tree.

### POKE lvl1 production dlog ladder front-end

Commands:

- Ref: `taskset -c 8 ./build-codex-ladder-ref/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 100`, run twice
- Opt: `taskset -c 8 ./build-codex-ladder-opt/src/poke/opt/poke_lvl1/test/poke-test_poke_lvl1 100`, run twice

Temporary instrumentation measured only the 10 cubical ladders inside one
production dlog call: ref wraps the 10 scalar `biext_ladder_impl` calls, while
opt wraps the one `cubical_ladder8x` plus one `cubical_ladder2x_m0` batch used
by `ec_dlog_weil_*_pairing_parallel`.

| operation | dlog routine | ref 10-ladder cycles/op | opt 10-ladder cycles/op | cycles reduced | reduction | speedup |
|---|---|---:|---:|---:|---:|---:|
| keygen | `ec_dlog_weil_35` | 22686034.09 | 4840123.85 | 17845910.24 | 78.66% | 4.69x |
| decrypt | `ec_dlog_weil_5` | 3167543.21 | 694772.63 | 2472770.58 | 78.07% | 4.56x |

### POKE lvl1 ref dlog tail and theta detail

Command:
`taskset -c 8 ./build-codex-ref-detail-profile/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 100`, run twice

Build flags: `POKE_BUILD_TYPE=ref`, `POKE_REF_PROFILE=ON`, temporary
`DLOG_TAIL_PROFILE=1`, and temporary `THETA_STEP_PROFILE=1`.

#### dlog tail: four `fp2_dlog_*` calls

| operation | full dlog stage | full dlog cycles/op | measured tail | tail cycles/op | tail share |
|---|---|---:|---|---:|---:|
| keygen | `ec_dlog_weil_35` | 40002088.37 | 4x `fp2_dlog_35` | 13518435.91 | 33.79% |
| decrypt | `ec_dlog_weil_5` | 8737501.66 | 4x `fp2_dlog_5e` | 1349790.98 | 15.45% |

#### theta strategy and eval aggregate

| operation | op total | `theta_chain_strategy` | 6x `theta_chain_eval_special_case` | strategy+eval | strategy+eval share |
|---|---:|---:|---:|---:|---:|
| keygen | 174511881.34 | 17118155.88 | 3304799.71 | 20422955.58 | 11.70% |
| decrypt | 59871378.55 | 17262461.22 | 3254615.58 | 20517076.79 | 34.27% |

#### theta eval step split

| operation | `eval_P` | `eval_Q` | `eval_PmQ` | `eval_R` | `eval_S` | `eval_RS` | total 6 eval |
|---|---:|---:|---:|---:|---:|---:|---:|
| keygen | 576617.78 | 539031.42 | 538459.51 | 566222.24 | 536214.65 | 547031.15 | 3303576.74 |
| decrypt | 561291.77 | 529630.37 | 530418.64 | 549607.11 | 540868.67 | 542392.32 | 3254208.88 |

### Ref profiling benchmark: three-stage totals

`poke_lvl1` was refreshed on 2026-05-06 with the detailed profiling build;
`poke_lvl3` and `poke_lvl5` rows are retained from the previous ref profiling
run.

| variant | loops/runs | keygen | enc | dec |
|---|---|---:|---:|---:|
| `poke_lvl1` | 2x100 | 174512582.28 | 40470921.61 | 59871798.97 |
| `poke_lvl3` | 5 | 600387988.00 | 144592233.40 | 218972428.20 |
| `poke_lvl5` | 5 | 1577327945.00 | 351474809.80 | 520616699.20 |

### Ref profiling benchmark: dlog vs theta strategy+eval

| variant | keygen_dlog35 | dec_dlog5 | dlog_total | keygen_theta | dec_theta | theta_total | dlog/theta |
|---|---:|---:|---:|---:|---:|---:|---:|
| `poke_lvl1` | 40002088.37 | 8737501.66 | 48739590.03 | 20422955.58 | 20517076.79 | 40940032.38 | 1.19x |
| `poke_lvl3` | 144808881.00 | 35269859.00 | 180078740.00 | 72276938.20 | 74014980.00 | 146291918.20 | 1.23x |
| `poke_lvl5` | 356097081.80 | 81969646.20 | 438066728.00 | 176441242.60 | 180058428.00 | 356499670.60 | 1.23x |

### Ref profiling benchmark: dlog vs theta share

| variant | keygen+dec_total | dlog_total_pct | theta_total_pct |
|---|---:|---:|---:|
| `poke_lvl1` | 234383259.89 | 20.79% | 17.47% |
| `poke_lvl3` | 819355864.60 | 21.98% | 17.85% |
| `poke_lvl5` | 2097939697.20 | 20.88% | 16.99% |

### Ref profiling benchmark: dlog internal priority

| routine | top_target | weil_odd_calls | monodromy_calls | biext_ladder_calls | fp2_dlog_calls |
|---|---|---:|---:|---:|---|
| `ec_dlog_weil_5` | `weil_odd/monodromy/biext_ladder` | 5 | 10 | 10 | 4 `fp2_dlog_5e` |
| `ec_dlog_weil_35` | `weil_odd/monodromy/biext_ladder` | 5 | 10 | 10 | 4 `fp2_dlog_35` |
