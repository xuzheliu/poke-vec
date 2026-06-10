# POKE Benchmark Results

Measured values use `BENCH_UNITS=cycles`. Unless a section says otherwise,
headline measurements use `CMAKE_BUILD_TYPE=Release`, `taskset -c 8`, and the
median of five sequential pinned-core runs. Protocol scalar-vs-vector totals
compare `build-ref` (`ref`) with `build` (`opt`) for `poke_lvl1`.

For repeated measurements of the same benchmark target, keep the latest local
pinned-core table as the authoritative result. Older same-target measurements
should be summarized only when they explain a change or benchmark-noise
diagnosis. Raw per-run samples should not be kept in this main artifact unless
the distribution itself is the result.

## Layer 1: finite field

### `fp` scalar vs vector interfaces

Command:
`taskset -c 8 ./build/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp_interfaces 100000 20`

Measured on 2026-06-01. The scalar and vector rows use the same fixed generated
field inputs, converted into each interface layout.

| op | interface | lanes | call median | per-`fp` median | scalar baseline | speedup vs scalar |
|---|---|---:|---:|---:|---:|---:|
| add | `fp_add` | 1 | 31.06 | 31.06 | 31.06 | 1.00x |
| add | `fp8_add_mod` | 8 | 86.31 | 10.79 | 31.06 | 2.88x |
| add | `fp4_add_mod` | 4 | 74.40 | 18.60 | 31.06 | 1.67x |
| sub | `fp_sub` | 1 | 25.48 | 25.48 | 25.48 | 1.00x |
| sub | `fp8_sub_mod` | 8 | 91.88 | 11.48 | 25.48 | 2.22x |
| sub | `fp4_sub_mod` | 4 | 55.18 | 13.79 | 25.48 | 1.85x |
| mul | `fp_mul` | 1 | 133.13 | 133.13 | 133.13 | 1.00x |
| mul | `fp8_mont_mul` | 8 | 188.42 | 23.55 | 133.13 | 5.65x |
| mul | `fp4_mont_mul` | 4 | 208.06 | 52.02 | 133.13 | 2.56x |
| sqr | `fp_sqr` | 1 | 134.73 | 134.73 | 134.73 | 1.00x |
| sqr | `fp8_mont_sqr` | 8 | 177.35 | 22.17 | 134.73 | 6.08x |
| sqr | `fp4_mont_sqr` | 4 | 198.26 | 49.56 | 134.73 | 2.72x |

### `fp8_mont_sqr` dedicated square vs multiply-kernel square

Correctness check:
`ctest --test-dir build --output-on-failure -R poke_test_gf_poke_lvl1_fp8_vec_scalar_fips`

Command:
`taskset -c 8 ./build/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp_interfaces 100000 20`

Measured on 2026-06-01 from the same five-run refresh as the `fp` interface
table. `fp8_mont_mul_self` calls
`fp8_montgomery_mul(&r, &r, &r)`, so it measures the multiplication kernel used
as a square operation. `fp8_mont_sqr` uses the dedicated FIPS square product
plus the shared Montgomery reduction path. The two rows produced the same
checksum in all five runs.

| interface | kernel path | call median | call average | per-`fp` median | speedup vs `fp8_mont_mul_self` |
|---|---|---:|---:|---:|---:|
| `fp8_mont_mul` | multiplication, `r * b` | 188.42 | n/a | 23.55 | n/a |
| `fp8_mont_mul_self` | multiplication, `r * r` | 195.22 | n/a | 24.40 | 1.000x |
| `fp8_mont_sqr` | dedicated square | 177.35 | n/a | 22.17 | 1.101x |

The dedicated square saves 17.87 cycles per `fp8` call versus computing the same
square through the multiplication kernel, a 9.15% median-cycle reduction.

### `fp2` scalar vs vector interfaces

Command:
`taskset -c 8 ./build/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_interfaces 100000 20`

Measured on 2026-06-01. The scalar and vector rows use the same fixed generated
`fp2` inputs, converted into each interface layout.

The `2x4x1w` rows pack two `fp2` values into one `fp8_52` using active lanes
`0/2/4/6`. Add/sub are strict packed `fp8` add/sub on those active lanes; mul uses
one bottom-level `fp8_montgomery_mul`; sqr uses a dedicated square path computing
`re = x^2 - y^2` and `im = 2xy`.

| op | interface | logical `fp2` lanes | call median | per-`fp2` median | scalar baseline | speedup vs scalar |
|---|---|---:|---:|---:|---:|---:|
| add | `fp2_add` | 1 | 43.32 | 43.32 | 43.32 | 1.00x |
| add | `fp2_add_8x1x1w` | 8 | 63.67 | 7.96 | 43.32 | 5.44x |
| add | `fp2_add_2x4x1w` | 2 | 54.20 | 27.10 | 43.32 | 1.60x |
| sub | `fp2_sub` | 1 | 39.04 | 39.04 | 39.04 | 1.00x |
| sub | `fp2_sub_8x1x1w` | 8 | 81.47 | 10.18 | 39.04 | 3.83x |
| sub | `fp2_sub_2x4x1w` | 2 | 58.06 | 29.03 | 39.04 | 1.34x |
| mul | `fp2_mul` | 1 | 497.16 | 497.16 | 497.16 | 1.00x |
| mul | `fp2_mul_8x1x1w` | 8 | 705.95 | 88.24 | 497.16 | 5.63x |
| mul | `fp2_mul_4x2x1w` | 4 | 453.64 | 113.41 | 497.16 | 4.38x |
| mul | `fp2_mul_2x4x1w` | 2 | 267.09 | 133.54 | 497.16 | 3.72x |
| mul | `fp2_mul_2x2x2w` | 2 | 358.67 | 179.34 | 497.16 | 2.77x |
| sqr | `fp2_sqr` | 1 | 332.12 | 332.12 | 332.12 | 1.00x |
| sqr | `fp2_sqr_8x1x1w` | 8 | 433.12 | 54.14 | 332.12 | 6.13x |
| sqr | `fp2_sqr_4x2x1w` | 4 | 273.30 | 68.33 | 332.12 | 4.86x |
| sqr | `fp2_sqr_2x4x1w` | 2 | 273.86 | 136.93 | 332.12 | 2.43x |
| sqr | `fp2_sqr_2x2x2w` | 2 | 334.51 | 167.25 | 332.12 | 1.99x |

## Layer 2: curve / cubical ladder

### Production dlog35 Weil-pair fixture

Correctness test:
`ctest -V -R cubical-ladder2x-weil.test_poke_lvl1`

Command:
`taskset -c 8 ./build-opt/src/ec/opt/poke_lvl1/test/cubical-ladder2x-bench_poke_lvl1 30 50`

Measured on 2026-06-10. Results are the median of five pinned-core runs. Scalar
and vector rows use the same production-shaped `ec_dlog_weil_35` fixture; the
comparison is at the cubical-ladder batch boundary, before final scalar dlog or
Weil-ratio assembly.

One measured batch contains 5 production `ec_dlog_weil_35` Weil pairs, i.e. 10
logical `THREE_FIVE_pF` cubical ladders, with `THREE_FIVE_bitlen=299`.
`per_2x_bit` is one two-ladder Weil pair per scalar bit; `per_ladder_bit` is one
logical ladder per scalar bit.

Reference cladder rows use scalar `biext_ladder` over the same directed jobs.
`cladder2x_direct` is the comparison-only direct `biextension_vec.c` loop over
`fp2_*_2x4x1w` and `A24.x`; `svt`/`m0` use the internally reordered `curve.c`
paths and `curve.A`. The 8x rows measure the production 8x front-end boundary
used for the first four Weil pairs inside `ec_dlog_weil_*_pairing_parallel`.

| cladder path | batch shape | batch median | per-2x bit | per-ladder bit | speedup vs matching ref | cycle reduction vs matching ref |
|---|---|---:|---:|---:|---:|---:|
| `ref_biext_2x` | 5 Weil pairs / 10 ladders | 21546247.28 | 14412.21 | 7206.10 | 1.000x | 0.00% |
| `cladder2x_svt` | 5 Weil pairs / 10 ladders | 4371225.12 | 2923.90 | 1461.95 | 4.929x | 79.71% |
| `cladder2x_m0` | 5 Weil pairs / 10 ladders | 4365547.92 | 2920.10 | 1460.05 | 4.936x | 79.74% |
| `cladder2x_direct` | 5 Weil pairs / 10 ladders | 6903988.48 | 4618.05 | 2309.03 | 3.121x | 67.96% |
| `ref_biext_8x` | 4 Weil pairs / 8 ladders | 17470198.02 | n/a | 7303.59 | 1.000x | 0.00% |
| `cladder8x` | 4 Weil pairs / 8 ladders | 2785120.32 | n/a | 1164.35 | 6.273x | 84.06% |

### `curve.c` 3-isogeny chain evaluation

Command:
`taskset -c 8 ./build/src/ec/opt/poke_lvl1/test/vec3isog-bench_poke_lvl1 20 1`

Fixture: `E0` 3-isogeny chain with `POWER_OF_3=162` and six evaluated points.
The benchmark includes per-iteration input copies so every measured call starts
from the same kernel, curve, and evaluation-point snapshot.

| interface | implementation | median | average | per-point median | speedup vs scalar |
|---|---|---:|---:|---:|---:|
| `ec_eval_three` | scalar ref chain evaluation | 7924026.00 | n/a | 1320671.00 | 1.000x |
| `vec_3isog` | `curve.c` linear vector chain evaluation | 31902786.00 | n/a | 5317131.00 | 0.248x |
| `vec_3isog_strategy` | `curve.c` strategy-based vector chain evaluation | 2324612.00 | n/a | 387435.33 | 3.409x |

### x-only scalar multiplication vector interfaces

Correctness test:
`ctest -V -R "vec-ec.test_poke_lvl1"`

Command:
`taskset -c 8 ./build/src/ec/opt/poke_lvl1/test/xmul-vector-bench_poke_lvl1`

Measured on 2026-06-01. The benchmark fixture is
`E0`, `POWER_OF_2=128`, and `outer=20 inner=10`. Rows measure the native
interface call cost after benchmark-local input setup. The current benchmark
rows expose the 2-way, 4-way, 8-way, and `xMULv3` interfaces that are actually
built in this tree. The `xMULv3` row also computes the successor `[s+1]P`, so it
is only directly comparable when the caller can use that ABI or can ignore the
extra outputs.

| interface | logical points/call | median total | average total | median/point | average/point |
|---|---:|---:|---:|---:|---:|
| `scalar_xMULv2_1x` | 1 | 706169.20 | n/a | 706169.20 | n/a |
| `xMUL_2x4x1x1w` | 2 | 263693.40 | n/a | 131846.70 | n/a |
| `xMUL_4x2x1x1w` | 4 | 584044.80 | n/a | 146011.20 | n/a |
| `xMUL_8x1x1x1w` | 8 | 999939.60 | n/a | 124992.45 | n/a |
| `xMULv3_4x2x1x1w+succ` | 4 | 587614.80 | n/a | 146903.70 | n/a |

Partial-batch choice from these median totals:

| useful instances | preferred plain-`xMUL` composition | estimated total | estimated useful-point cost | note |
|---:|---|---:|---:|---|
| 3 | `2 * xMUL_2x4x1x1w` with one dummy lane | 527386.80 | 175795.60 | Best for three arbitrary scalars. One padded `xMUL_8x1x1x1w` costs 999939.60. |
| 6 | `3 * xMUL_2x4x1x1w` | 791080.20 | 131846.70 | Cheaper than one padded `xMUL_8x1x1x1w` at 999939.60; use 8x if a single packed call is simpler or input layout is already 8-lane. |

If the caller needs `[s+1]P` as well, or can use the `xMULv3` two-scalar ABI,
one padded `xMULv3_4x2x1x1w` call is the fastest measured 3-instance option
(587614.80 total, 195871.60 per useful point).

### x-only double-scalar multiplication vector interfaces

Correctness check:
`xdbmul-vector-bench_poke_lvl1` validates each measured vector result against
`xDBLMUL_bounded()` before timing.

Command:
`taskset -c 8 ./build/src/ec/opt/poke_lvl1/test/xdbmul-vector-bench_poke_lvl1 20 10`

Measured on 2026-06-01. The benchmark fixture is
`E0`, `POWER_OF_2=128`, and `outer=20 inner=10`. Rows measure the native
interface call cost after benchmark-local input setup. For `xDBLMUL_2x4x1x1w`,
the batch inversion, point normalization, `P+Q`, and affine `A/C` preparation
are done by `xDBLMUL_2x4x1x1w_prepare` during setup, not inside the timed hot
kernel call. For `xDBLMUL_1x4x2x1w`, the benchmark setup also performs scalar
recoding and initial `M0_L/M0_R` packaging through `xDBLMUL_1x4x2x1w_prepare`;
the timed function receives only the package. `xDBLMUL_4x_active1` and
`xDBLMUL_4x_active2` still execute the same 4-way implementation, but the
reported useful-lane cost only charges one or two checked output lanes.

| interface | logical outputs/call | median total | average total | median/output | average/output |
|---|---:|---:|---:|---:|---:|
| `scalar_xDBLMUL_1x` | 1 | 1046182.00 | n/a | 1046182.00 | n/a |
| `scalar_xDBLMUL_2x` | 2 | 2134893.20 | n/a | 1067446.60 | n/a |
| `xDBLMUL_1x_4x2x1w` | 1 | 330763.40 | n/a | 330763.40 | n/a |
| `xDBLMUL_1x4x2x1w` | 1 | 231161.60 | n/a | 231161.60 | n/a |
| `xDBLMUL_2x_4x2x1w` | 2 | 609421.20 | n/a | 304710.60 | n/a |
| `xDBLMUL_2x4x1x1w` | 2 | 384233.20 | n/a | 192116.60 | n/a |
| `xDBLMUL_4x_active1` | 1 | 958572.80 | n/a | 958572.80 | n/a |
| `xDBLMUL_4x_active2` | 2 | 1006370.50 | n/a | 503185.25 | n/a |
| `xDBLMUL_4x` | 4 | 1005225.40 | n/a | 251306.35 | n/a |
| `vec_biscalar_8x1w` | 8 | 1582574.60 | n/a | 197821.83 | n/a |

In this run, the package-only hot `xDBLMUL_1x4x2x1w` schedule is `1.43x`
faster than the existing `xDBLMUL_1x_4x2x1w` one-output interface by median
total cycles (330763.40 / 231161.60), and `1.66x` lower latency than using one
normalized two-output `xDBLMUL_2x4x1x1w` call for a single useful instance
(384233.20 / 231161.60). For paired instances, `xDBLMUL_2x4x1x1w` remains the
better useful-output row at 192116.60 cycles/output. The normalized hot
`xDBLMUL_2x4x1x1w` schedule is `1.59x` faster than the existing
`xDBLMUL_2x_4x2x1w` two-output interface by median total cycles
(609421.20 / 384233.20).

Partial-batch choice from these median totals:

| useful instances | preferred composition | estimated total | estimated useful-output cost | scalar/ref baseline | speedup vs ref | note |
|---:|---|---:|---:|---:|---:|---|
| 3 | `xDBLMUL_2x4x1x1w + xDBLMUL_1x4x2x1w` | 615394.80 | 205131.60 | 3173630.60 | 5.16x | Faster than padding to one `xDBLMUL_4x` call at 1005225.40. |
| 5 | `2 * xDBLMUL_2x4x1x1w + xDBLMUL_1x4x2x1w` | 999628.00 | 199925.60 | 5308523.20 | 5.31x | Cheaper than `xDBLMUL_4x + xDBLMUL_1x4x2x1w` at 1236387.00 in this run. |
| 6 | `3 * xDBLMUL_2x4x1x1w` | 1152699.60 | 192116.60 | 6375970.20 | 5.53x | Cheaper than `xDBLMUL_4x + xDBLMUL_2x4x1x1w` at 1389458.60; also cheaper than one padded `vec_biscalar_8x1w` call. |

These choices are specific to the double-scalar `xDBLMUL` ABI. Do not reuse the
plain-`xMUL` partial-batch rule above for `xDBLMUL`; the measured `xDBLMUL_4x`
padding behavior is different.

## Layer 2.5: HD theta opt kernels and packed chain boundary

The lvl1 opt build compiles the `generic_step.c`, `gluing_step.c`, and
`spiliting_step.c` vector kernels into `poke_hd_poke_lvl1` and exposes the
packed chain boundary through `theta_chain_compute1x()`. The early rows below
are kernel-local scalar-vs-vector measurements. The "Packed `(2,2)` chain
compute" subsection is a protocol-shaped chain-boundary benchmark, and the
lvl1 optimized protocol calls the same prepare, compute, and writeback boundary
from `src/poke/opt/pokex/poke.c`.

Correctness check:
`ctest --test-dir build --output-on-failure -R "hd-generic-step|hd-gluing-step"`

Commands:

- Generic step and packed chain: `taskset -c 8 ./build/src/hd/opt/hd-generic-step.test_poke_lvl1 400 30`
- Gluing step: `taskset -c 8 ./build/src/hd/opt/hd-gluing-step.test_poke_lvl1 200000`

### Generic theta evaluation

| interface | logical points/batch | batch cycles | per-point cycles | speedup vs scalar |
|---|---:|---:|---:|---:|
| `theta_isogeny_eval` scalar ref | 1 | 4093.51 | 4093.51 | 1.00x |
| `theta_generic_eval_2x` | 2 | 1464.66 | 732.33 | 5.59x |
| `theta_generic_eval_4x` | 4 | 2599.06 | 649.76 | 6.30x |
| `theta_generic_eval_8x` | 8 | 4784.68 | 598.08 | 6.84x |

### Theta doubling

| interface | logical points/batch | batch cycles | per-point cycles | speedup vs scalar |
|---|---:|---:|---:|---:|
| `double_point` scalar ref | 1 | 7274.53 | 7274.53 | 1.00x |
| `theta_dbl_2x` | 2 | 2539.02 | 1269.51 | 5.73x |

### Theta precomputation

| interface | cycles/call | speedup vs scalar |
|---|---:|---:|
| `theta_precomputation` scalar ref | 7658.51 | 1.00x |
| `theta_precomp_1x8x1x1w` | 2167.95 | 3.53x |
| `theta_precomp_1x4x2x1w_2s2m` | 2009.44 | 3.81x |
| `theta_precomp_1x4x2x1w_3m1s` | 1899.03 | 4.03x |


### Theta product structure to elliptic product

Command:
`taskset -c 8 ./build/src/hd/opt/hd-generic-step.test_poke_lvl1 400 30`

Measured on 2026-06-01. The benchmark compares
the scalar ref-side `theta_product_structure_to_elliptic_product()` against the
RADIX-52 `theta_to_product_1x4x2x1w()` kernel on the same theta-null input. The
test harness uses a high-repetition internal loop for this sub-benchmark.

| interface | cycles/call | speedup vs scalar |
|---|---:|---:|
| `theta_product_structure_to_elliptic_product` scalar ref | 5185.21 | 1.00x |
| `theta_to_product_1x4x2x1w` | 704.28 | 7.36x |

### Generic codomain

Command:
`./build/src/hd/opt/hd-generic-step.test_poke_lvl1 400 10`

Measured on 2026-06-05. The `3m4` helper keeps the cached-domain interface so it
can be used by the full opt chain; the old `1x8x1x1w` helper remains as the
comparison baseline.

| operation | scalar cycles | vector cycles | speedup |
|---|---:|---:|---:|
| `theta_isogeny_comput` direct codomain vs `theta_codomain_8torsion_1x8x1x1w` | 10857.90 | 2518.51 | 4.31x |
| cached codomain vs `theta_codomain_8torsion_1x8x1x1w` | 9411.06 | 3046.92 | 3.09x |
| `theta_isogeny_comput` direct codomain vs `theta_codomain_8torsion_1x4x2x1w_3m4` | 10857.90 | 2241.47 | 4.84x |
| cached codomain vs `theta_codomain_8torsion_1x4x2x1w_3m4` | 9411.06 | 2286.55 | 4.12x |

### Packed `(2,2)` chain compute

Command:
`taskset -c 8 ./build/src/hd/opt/hd-generic-step.test_poke_lvl1 400 30`

Measured on 2026-06-01. Results are the median of five pinned-core runs. The test verifies
`theta_chain_compute1x()` against the protocol-shaped ref point-evaluation
path, then times the ref and opt boundaries separately. The stage rows are
separate microbenchmarks; the measured rows are timed end-to-end in one loop.

The ref comparison row is now aligned to the oracle boundary after the six
special-eval inputs have already been constructed. It measures
`theta_chain_comput_strategy()` plus six `theta_chain_eval_special_case()` calls
on the cached protocol-shaped inputs. The shared input construction around
`eval_dimtwo_isog` (`lift_basis`, Jacobian `ADD`, and `jac_to_xz`) is not charged
to the ref oracle.

The opt row measures `theta_chain_compute1x()` from packed RADIX-52 Montgomery
kernel/eval/curve inputs. This includes the three current opt stages: x-only
stack and gluing package, packed generic `(2,2)` chain, and final
splitting/product conversion for six special-eval points. The prepare row times
the production `theta_chain_prepare_compute1x_inputs_with_affine_A()` path
without benchmark-only affine-A self-checks.

| path | cycles/op | speedup vs ref oracle |
|---|---:|---:|
| ref `strategy + 6 eval`, cached eval inputs | 18516978.20 | 1.00x |
| opt `theta_chain_compute1x` + writeback, packed inputs | 3526716.67 | 5.25x |
| opt prepare inputs + `theta_chain_compute1x` + writeback | 4286783.77 | 4.32x |

Opt stage split:

| opt stage | cycles/op |
|---|---:|
| prepare inputs feeding `theta_chain_compute1x` | 859837.40 |
| `theta_chain_compute1x` only | 3473916.93 |
| `theta_chain_writeback_ec_point_52` only | 240.67 |
| separately timed staged total | 4333995.00 |
| measured compute + writeback | 3526716.67 |
| measured prepare + compute + writeback | 4286783.77 |

Vectorized `(2,2)` strategy comparison:

The opt chain now also checks the vector-cost-model schedule `stragey22` against
the same scalar oracle.  The model-estimated chain cost is slightly lower than
the ref-derived schedule (`3379382.71` vs `3383610.71` model units, `1.0013x`),
with a different initial gluing prefix (`56, 34, 22, 13` instead of
`49, 34, 21, 13, 8`).  The measured compute-only timing is noisy at this
granularity; the end-to-end compute+writeback row is more stable.

| strategy | avg `theta_chain_compute1x` | median `theta_chain_compute1x` | avg compute + writeback | median compute + writeback |
|---|---:|---:|---:|---:|
| ref `strategies[2]` | n/a | 3473916.93 | n/a | 3526716.67 |
| vector `stragey22` | n/a | 3460912.07 | n/a | 3407946.40 |
| speedup, old/new | n/a | 1.0038x | n/a | 1.0349x |

The five pinned-core samples used for this summary are not repeated here; the
summary table above is the result to compare against future strategy changes.

Ref oracle split:

| ref stage | cycles/op | share |
|---|---:|---:|
| `theta_chain_comput_strategy` | 15312885.33 | 82.70% |
| six `theta_chain_eval_special_case` calls | 3168140.10 | 17.11% |
| benchmark loop/copy overhead | 1054.20 | 0.01% |

The five pinned-core samples used for the headline medians are not repeated
here. Re-run the command above before treating a small delta as meaningful.

Input-preparation diagnostics:

| prepare sub-benchmark | cycles/op |
|---|---:|
| full prepare | 881740.79 |
| kernel/eval RADIX-64 to RADIX-52 conversion | 8665.24 |
| precomputed point preparation after kernel/eval already RADIX-52 | 917329.06 |
| 6-way RADIX-64 batch inversion | 113646.51 |
| 8-way RADIX-64 batch inversion | 115390.42 |
| 6-way RADIX-52 batch inversion | 82029.65 |
| RADIX-64 batch inversion plus affine curve coefficients | 112495.20 |
| x/y recovery in RADIX-64 fixture path | 2010412.07 |
| x/y RHS without sqrt | 7627.07 |
| four RADIX-64 square roots, old path | 2004748.48 |
| two RADIX-64 square roots | 977886.02 |
| two `1/(2yP)` inversions | 98599.55 |
| 2-way RADIX-52 y recovery from `P` and `PmQ` | 1473.64 |
| final RADIX-52 output packing | 4077.49 |

### Gluing step interface comparisons

Correctness test and benchmark:
`taskset -c 8 ./build/src/hd/opt/hd-gluing-step.test_poke_lvl1 200000`

Unless noted otherwise, results are from 2026-06-01 and are the median of five
pinned-core runs. The test compares each candidate path against the listed
reference path used by the gluing step fixture.

| operation | reference path | candidate path | logical points/call | reference batch cycles | candidate batch cycles | reference point cycles | candidate point cycles | speedup vs reference |
|---|---|---|---:|---:|---:|---:|---:|---:|
| Jacobian add components | 4x scalar `jac_add_components` | `jac_addcomponents_4x2x1w` | 4 | 30019.83 | 6547.41 | 7504.96 | 1636.85 | 4.59x |
| gluing change of basis | scalar full-from-8 fragment | `gluing_changeofbasis_packed_1x8x1x1w` | n/a | 180062.00 | 104853.60 | n/a | n/a | 1.72x |
| gluing codomain | 2x scalar `base_change` + codomain lanes | `gluing_codomain_lowlat_1x8x1x1w` | 2 | 27014.18 | 5148.28 | 13507.09 | 2574.14 | 5.25x |
| product-to-theta | 4x scalar `base_change` | 2x `gluing_product_to_theta_2x` calls | 4 | 41989.42 | 7461.87 | 10497.36 | 1865.47 | 5.63x |
| product-to-theta | 4x scalar `base_change` | `gluing_product_to_theta_4x` | 4 | 41989.42 | 7285.85 | 10497.36 | 1821.46 | 5.76x |
| product-to-theta | 2x vector calls | `gluing_product_to_theta_4x` | 4 | 7461.87 | 7285.85 | 1865.47 | 1821.46 | 1.02x |
| special gluing eval | 2x scalar `gluing_eval_point_special_case` | `gluing_eval_special_2x` | 2 | 27377.09 | 5401.99 | 13688.55 | 2700.99 | 5.07x |

The change-of-basis row was refreshed on 2026-06-06 with five pinned-core runs
and now compares the scalar full-from-8 fragment against the production packed
entry used by `theta_chain_compute1x`. The current gluing-step benchmark covers
the packed change-of-basis path, low-latency codomain, 4-way product-to-theta,
special eval, and Jacobian add-component helpers. The 4x product-to-theta path
is only slightly faster than two 2x calls in this fixture, but both are over 5x
faster than four scalar `base_change` calls.

#### General gluing eval 2x wrapper

Correctness and benchmark command:
`taskset -c 8 ./build/src/hd/opt/hd-gluing-step.test_poke_lvl1 200000`

Measured on 2026-06-01 from the same five pinned-core runs as the gluing-step
table. The `gluing_eval_2x` wrapper takes already-packed
`PX/PY/PZ/QX/QY/QZ/A`, packed `yyxx`, and packed `N`; it performs
`jac_addcomponents_4x2x1w` followed by `gluing_eval_components_2x` internally
without scalar input packing, output unpacking, or repacking. Correctness checks
confirm exact equality with the split vector path and projective equivalence with
the current legacy `gluing_eval_point` path on the same gluing fixture.

| operation | scalar reference | vector interface | logical points/call | scalar batch cycles | vector batch cycles | scalar point cycles | vector point cycles | speedup |
|---|---|---|---:|---:|---:|---:|---:|---:|
| general gluing eval core | scalar `ref_gluing_eval_components` | `gluing_eval_components_2x` | 2 | 51347.28 | 9647.10 | 25673.64 | 4823.55 | 5.32x |
| general gluing eval end-to-end oracle | scalar `jac_to_xz_add_components` + `ref_gluing_eval_components` | `gluing_eval_2x` | 2 | 82846.14 | 16132.55 | 41423.07 | 8066.28 | 5.14x |
| general gluing eval legacy comparison | legacy `gluing_eval_point` with internal Jacobian add | `gluing_eval_2x` | 2 | 127679.28 | 16132.55 | 63839.64 | 8066.28 | 7.91x |

This wrapper still has visible run-to-run noise, so use repeated pinned-core
medians before treating small deltas as meaningful.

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

#### Current workspace refresh (2026-06-02)

Correctness tests:

- Ref: `ctest --test-dir build-ref --output-on-failure -R "poke-test_poke_lvl1|poke-kem-test_poke_lvl1"`
- Opt: `ctest --test-dir build --output-on-failure -R "poke-test_poke_lvl1|poke-kem-test_poke_lvl1|xmul-4way-protocol.test_poke_lvl1|poke-vxadd-xadd.test_poke_lvl1|poke-encrypt-vec-layout.test_poke_lvl1|poke-encrypt-vec-tail.test_poke_lvl1|poke-encrypt-biscalar-tail.test_poke_lvl1|poke-encrypt-full-diff.test_poke_lvl1|poke-encrypt-comparison.test_poke_lvl1|xdbmul-protocol-input.test_poke_lvl1|cubical-postmix-protocol-input.test_poke_lvl1"`

Both builds were refreshed with `cmake --build`. The ref run passed 2/2 tests;
the opt run passed 15/15 tests in the correctness set above.

Benchmark commands:

- Scalar: `taskset -c 8 ./build-ref/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 100`
- Vector/opt: `taskset -c 8 ./build-opt-release-check/src/poke/opt/poke_lvl1/test/poke-test_poke_lvl1 100`

The scalar/ref column is the 2026-06-01 pinned median retained as the latest
available scalar baseline. The vector/opt column was refreshed on 2026-06-02
from `build-opt-release-check` with `CMAKE_BUILD_TYPE=Release` and
`POKE_BUILD_TYPE=opt`; results are the median of five sequential pinned-CPU
100-loop runs. Use these rows as the current headline protocol totals.

| operation | scalar/ref cycles/op | vector/opt cycles/op | speedup |
|---|---:|---:|---:|
| keygen | 159675430.96 | 42101483.67 | 3.79x |
| encrypt | 39645676.12 | 7755697.29 | 5.11x |
| decrypt | 57498540.60 | 14749660.14 | 3.90x |
| keygen+encrypt+decrypt | 256819647.68 | 64606841.10 | 3.98x |

The 2026-06-02 opt refresh improves the total vector/opt protocol sample from
`67174646.92` to `64606841.10` cycles/op against the previous 2026-06-01
headline row. The largest movement in this refresh is keygen, with encrypt and
decrypt close to the earlier opt sample.

Raw 2026-06-02 opt runs:

| run | keygen | encrypt | decrypt |
|---:|---:|---:|---:|
| 1 | 43765180.55 | 7841914.36 | 14785831.03 |
| 2 | 41203960.79 | 7842287.35 | 14901687.45 |
| 3 | 42753648.16 | 7755697.29 | 14749660.14 |
| 4 | 42101483.67 | 7692060.00 | 14290495.97 |
| 5 | 41522761.66 | 7647525.51 | 14743409.52 |

Superseded/diagnostic notes:

- 2026-06-01 pinned ref/opt headline row: scalar/ref was
  `159675430.96 / 39645676.12 / 57498540.60`; vector/opt was
  `44370376.14 / 7838768.87 / 14965501.91` for keygen/encrypt/decrypt.
- 2026-05-29 ten-run pinned ref/opt table: same benchmark target as the current
  workspace refresh above, so the full table is not kept here.
- 2026-05-30 `lazy-reduction` cross-check: unpinned 10-loop diagnostic used to
  distinguish scheduler noise from a ref-side regression. It confirmed the
  slower ref sample was best treated as noise, but it is not a stable headline
  benchmark.

### POKE lvl1 dlog Weil routines

Command:
`taskset -c 8 ./build-opt/src/ec/opt/poke_lvl1/test/dlog-weil-parallel-bench_poke_lvl1 20 30`

Measured on 2026-06-10 after refreshing the benchmark fixture. Results are the
median of five pinned-core runs. The benchmark constructs fixed
`ec_dlog_weil_5` and `ec_dlog_weil_35` fixtures with high nonzero dlog outputs
using deterministic `order - {7,17,103,409}` scalar offsets, runs the scalar
reference and pairing-parallel implementation on the same inputs, and checks
that all four output scalars match. These full-routine rows include both the
pairing front-end and the final `fp2_dlog_*` tail.

| routine | scalar ref cycles/op | pairing-parallel cycles/op | speedup |
|---|---:|---:|---:|
| `ec_dlog_weil_5` | 8332587.57 | 2420516.40 | 3.44x |
| `ec_dlog_weil_35` | 28865184.60 | 7713066.43 | 3.74x |

Tail split from the same refreshed fixture:

| routine | full opt cycles/op | measured tail | tail cycles/op | front-end estimate | tail share |
|---|---:|---|---:|---:|---:|
| `ec_dlog_weil_5_pairing_parallel` | 2420516.40 | `fp2_dlog_5e_4x` | 184191.07 | 2236325.33 | 7.61% |
| `ec_dlog_weil_35_pairing_parallel` | 7713066.43 | `fp2_dlog_35_4x` | 2324630.00 | 5388436.43 | 30.14% |

Opt front-end profile, before the final `fp2_dlog_*` tail:

| routine | front-end total | prepare | ladder batches | assemble | ladder share |
|---|---:|---:|---:|---:|---:|
| `ec_dlog_weil_5_pairing_parallel` | 2144994.87 | 1499221.60 | 515565.00 | 130208.27 | 24.0% |
| `ec_dlog_weil_35_pairing_parallel` | 5482816.07 | 1560581.47 | 3789538.60 | 132696.00 | 69.1% |

The previous 2026-06-01 row used a lower-digit fixture and is superseded by the
2026-06-10 refresh above. Older temporary instrumentation that wrapped only the
10 scalar/vector cubical ladder calls is superseded by the current dlog
benchmark above and by the standalone `cubical-ladder2x-bench` table, which has
a clearer fixture boundary.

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
