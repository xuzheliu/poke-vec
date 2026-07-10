# POKE Benchmark Results

| item | value |
|---|---|
| units | cycles |
| refreshed | 2026-07-08 |
| refresh scope | Layer 1 field, Layer 2 EC, Layer 2.5 HD, Layer 3 protocol, and profiling rerun |
| finite-field RADIX-52 build | `build-r52p431` |
| finite-field RADIX-51 / upper-layer builds | `build-r51p431`, `build-r51p648`, `build-r51p863` |
| scalar/ref protocol builds | `build-ref-lvl1`, `build-ref-lvl3`, `build-ref-lvl5` |
| pinned core | `taskset -c 7`; the current cpuset is `0-7`, so core 8 is invalid in this environment |

## Layer 1: Finite Field Vector Kernels

| backend | command | sample rule |
|---|---|---|
| RADIX-64 ref `fp` baseline | `taskset -c 7 ./build-ref-lvl1/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp_interfaces 100000 20` | scalar rows only |
| RADIX-64 ref `fp2` baseline | `taskset -c 7 ./build-ref-lvl1/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_interfaces 100000 32` | scalar rows only |
| RADIX-51 `fp`/`fp2` | `taskset -c 7 ./build-r51p431/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_51_vec 100000` | single 100000-loop run, cycles/call |
| RADIX-52 `fp` | `taskset -c 7 ./build-r52p431/src/gf/r52p431/ref-poke_lvl1/test/poke_bench_gf__fp_interfaces 100000 20` | benchmark median |
| RADIX-52 `fp2` | `taskset -c 7 ./build-r52p431/src/gf/r52p431/ref-poke_lvl1/test/poke_bench_gf__fp2_interfaces 100000 32` | benchmark median |

| field | ref op | interface shape | lanes | ref per op | RADIX-51 call | RADIX-51 per elem | speedup vs ref | RADIX-52 call | RADIX-52 per elem | speedup vs ref |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `fp` | `fp_mul` | `fp8` | 8 | 210.34 | 185.59 | 23.20 | 9.07x | 288.59 | 36.07 | 5.83x |
| `fp` | `fp_frommont` | `fp8_rdc` | 8 | 123.59 | 91.76 | 11.47 | 10.78x | 214.84 | 26.85 | 4.60x |
| `fp` | `fp_mul` | `fp4` | 4 | 210.34 | 305.66 | 76.42 | 2.75x | 322.46 | 80.61 | 2.61x |
| `fp` | `fp_frommont` | `fp4_rdc` | 4 | 123.59 | 117.51 | 29.38 | 4.21x | 213.68 | 53.42 | 2.31x |
| `fp2` | `fp2_mul` | `8x1x1w` | 8 | 808.76 | 596.64 | 74.58 | 10.84x | 850.48 | 106.31 | 7.61x |
| `fp2` | `fp2_mul` | `8x1x1w_2rdc` | 8 | 808.76 | 996.96 | 124.62 | 6.49x | 1345.69 | 168.21 | 4.81x |
| `fp2` | `fp2_sqr` | `8x1x1w` | 8 | 555.60 | 453.83 | 56.73 | 9.79x | 708.05 | 88.51 | 6.28x |
| `fp2` | `fp2_mul` | `4x2x1w` | 4 | 808.76 | 426.53 | 106.63 | 7.58x | 451.40 | 112.85 | 7.17x |
| `fp2` | `fp2_mul` | `4x2x1w_1rdc` | 4 | 808.76 | 718.30 | 179.57 | 4.50x | 822.57 | 205.64 | 3.93x |
| `fp2` | `fp2_sqr` | `4x2x1w` | 4 | 555.60 | 360.72 | 90.18 | 6.16x | 432.39 | 108.10 | 5.14x |
| `fp2` | `fp2_mul` | `2x2x2w` | 2 | 808.76 | 551.30 | 275.65 | 2.93x | 558.35 | 279.18 | 2.90x |
| `fp2` | `fp2_sqr` | `2x2x2w` | 2 | 555.60 | 483.95 | 241.97 | 2.30x | 523.81 | 261.90 | 2.12x |

## Layer 2: EC Vector Interfaces (RADIX-51)

| benchmark | command |
|---|---|
| cubical ladder | `taskset -c 7 ./build-r51p431/src/ec/r51p431/test/curve-bench_poke_lvl1 --case cubical 30 50` |
| 3-isogeny chain | `taskset -c 7 ./build-r51p431/src/ec/r51p431/test/curve-bench_poke_lvl1 --case vec3isog 30 50` |
| xMUL | `taskset -c 7 ./build-r51p431/src/ec/r51p431/test/curve-bench_poke_lvl1 --case xmul 20 10` |
| ladder3pt | `taskset -c 7 ./build-r51p431/src/ec/r51p431/test/curve-bench_poke_lvl1 --case ladder3pt 20 10` |
| xDBLMUL | `taskset -c 7 ./build-r51p431/src/ec/r51p431/test/curve-bench_poke_lvl1 --case xdbmul 20 10` |

### Cubical Ladder

Rows below use the median of three pinned runs of the listed command. Each run reports the median over 30 outer buckets with 50 inner repetitions.

| path | batch shape | batch median | per ladder | per ladder bit | speedup |
|---|---|---:|---:|---:|---:|
| `ref_biext_2x` | 5 Weil pairs / 10 ladders | 22883064.12 | 2288306.41 | 7653.20 | 1.000x |
| `cladder2x` (`2x4x1x1w`) | 5 Weil pairs / 10 ladders | 3347423.04 | 334742.30 | 1119.54 | 6.836x |
| `cladder2x_fused` (`2x4x1x1w`) | 5 Weil pairs / 10 ladders | 3928281.04 | 392828.10 | 1313.81 | 5.825x |
| `cladder2x_direct` (`2x1x4x1w`) | 5 Weil pairs / 10 ladders | 5981691.72 | 598169.17 | 2000.57 | 3.826x |
| `ref_biext_4x` | 2 Weil pairs / 4 ladders | 9159856.68 | 2289964.17 | 7658.74 | 1.000x |
| `cladder4x` (`4x1x2x1w`) | 2 Weil pairs / 4 ladders | 1473583.86 | 368395.97 | 1232.09 | 6.216x |
| `ref_biext_8x` | 4 Weil pairs / 8 ladders | 18301591.18 | 2287698.90 | 7651.17 | 1.000x |
| `cladder8x` (`8x1x1x1w`) | 4 Weil pairs / 8 ladders | 1854678.18 | 231834.77 | 775.37 | 9.868x |

### 3-Isogeny Chain

The benchmark fixture evaluates a full `3^e` chain with six points and includes
per-iteration input copies so every call starts from the same input.

| interface | eval points | median total | average total | median/point | average/point | speedup vs `ec_eval_three` |
|---|---:|---:|---:|---:|---:|---:|
| `ec_eval_three` | 6 | 12640863.52 | 12779761.61 | 2106810.59 | 2129960.27 | 1.000x |
| `vec_3isog` | 6 | 52864150.60 | 52160263.13 | 8810691.77 | 8693377.19 | 0.239x |
| `vec_3isog_strategy` | 6 | 3321823.30 | 3306006.66 | 553637.22 | 551001.11 | 3.805x |

### xMUL

| interface | logical points/call | median total | average total | median/point | average/point | speedup vs scalar 1x |
|---|---:|---:|---:|---:|---:|---:|
| `scalar_xMULv2_1x` | 1 | 1178315.40 | 1222368.99 | 1178315.40 | 1222368.99 | 1.00x |
| `xMUL_2x4x1x1w` | 2 | 253631.00 | 285874.19 | 126815.50 | 142937.10 | 9.29x |
| `xMUL_4x2x1x1w` | 4 | 530490.90 | 589126.38 | 132622.73 | 147281.60 | 8.88x |
| `xMUL_8x1x1x1w` | 8 | 880266.20 | 912532.54 | 110033.27 | 114066.57 | 10.71x |
| `xMULv3_4x2x1x1w+succ` | 4 | 521360.00 | 579807.04 | 130340.00 | 144951.76 | 9.04x |

### Three-Point Ladder

| interface | logical outputs/call | median total | average total | median/output | average/output | speedup vs scalar 1x |
|---|---:|---:|---:|---:|---:|---:|
| `ec_ladder3pt_1x` | 1 | 3720370.60 | 3694863.28 | 3720370.60 | 3694863.28 | 1.00x |
| `ec_ladder3pt_2calls` | 2 | 7586456.80 | 7506120.27 | 3793228.40 | 3753060.13 | 0.98x |
| `ladder3pt_2x4x1x1w` | 2 | 993126.60 | 1012356.29 | 496563.30 | 506178.14 | 7.49x |

### xDBLMUL

| interface | logical outputs/call | median total | average total | median/output | average/output | speedup vs scalar 1x |
|---|---:|---:|---:|---:|---:|---:|
| `scalar_xDBLMUL_1x` | 1 | 1650711.80 | 1647584.03 | 1650711.80 | 1647584.03 | 1.00x |
| `scalar_xDBLMUL_2x` | 2 | 3377998.60 | 3320102.02 | 1688999.30 | 1660051.01 | 0.98x |
| `xDBLMUL_1x_4x2x1w` | 1 | 336417.80 | 358494.44 | 336417.80 | 358494.44 | 4.91x |
| `xDBLMUL_1x4x2x1w` | 1 | 271464.40 | 281655.62 | 271464.40 | 281655.62 | 6.08x |
| `xDBLMUL_2x_4x2x1w` | 2 | 727111.00 | 719601.44 | 363555.50 | 359800.72 | 4.54x |
| `xDBLMUL_2x4x1x1w` | 2 | 402594.40 | 433888.59 | 201297.20 | 216944.30 | 8.20x |
| `xDBLMUL_4x_active1` | 1 | 888371.60 | 900324.69 | 888371.60 | 900324.69 | 1.86x |
| `xDBLMUL_4x_active2` | 2 | 943118.20 | 913854.56 | 471559.10 | 456927.28 | 3.50x |
| `xDBLMUL_4x` | 4 | 970512.80 | 977986.43 | 242628.20 | 244496.61 | 6.80x |
| `xDBLMUL_8x1x1x1w` (`vec_biscalar_8x1w`) | 8 | 1619681.60 | 1647211.46 | 202460.20 | 205901.43 | 8.15x |

## Layer 2.5: HD `(2,2)` Chain (RADIX-51)

| benchmark | command |
|---|---|
| theta-chain core | `taskset -c 7 ./build-r51p431/src/hd/r51p431/hd-bench_poke_lvl1 --case theta-chain-core 400 20` |
| theta-chain same-input | `taskset -c 7 ./build-r51p431/src/hd/r51p431/hd-bench_poke_lvl1 --case theta-chain-same-input 400 20` |

Five Release runs pinned to core 7 were collected for each row; the values
below are the median samples.

### Theta-Chain Core

This row times only packed `theta_chain_compute1x`; its inputs are already
prepared, so it is not compared to the scalar path.

| path | cycles/op |
|---|---:|
| vector `theta_chain_compute1x` | 3191595.30 |

### Theta-Chain Same-Input Boundary

Both paths start from the same curve, kernel, strategy, and six mathematical
evaluation inputs. The vector row includes vector-only conversion, packing,
normalization/recovery, `theta_chain_compute1x`, and production writeback;
common fixture construction is outside both timers.

| path | cycles/op | speedup vs ref |
|---|---:|---:|
| ref `strategy + 6 eval` | 27989443.40 | 1.00x |
| vector prepare + compute + writeback | 4378126.30 | 6.39x |

## Layer 3: POKE Protocol

| variant | ref command | vector command | loops | sample rule |
|---|---|---|---:|---|
| `poke_lvl1` | `taskset -c 7 ./build-ref-lvl1/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1` | `taskset -c 7 ./build-r51p431/src/poke/r51p431/test/poke-test_poke_lvl1` | 1000 | single run, source-default loops, binary-reported per-iteration median |
| `poke_lvl3` | `taskset -c 7 ./build-ref-lvl3/src/poke/ref/poke_lvl3/test/poke-test_poke_lvl3` | `taskset -c 7 ./build-r51p648/src/poke/r51p648/test/poke-test_poke_lvl3` | 200 | single run, source-default loops, binary-reported per-iteration median |
| `poke_lvl5` | `taskset -c 7 ./build-ref-lvl5/src/poke/ref/poke_lvl5/test/poke-test_poke_lvl5` | `taskset -c 7 ./build-r51p863/src/poke/r51p863/test/poke-test_poke_lvl5` | 100 | single run, source-default loops, binary-reported per-iteration median |

| variant | operation | scalar/ref cycles/op | vector backend | vector cycles/op | speedup vs scalar/ref |
|---|---|---:|---|---:|---:|
| `poke_lvl1` | keygen | 250376889.00 | `r51p431` | 49651692.50 | 5.04x |
| `poke_lvl1` | encrypt | 59976787.00 | `r51p431` | 8943737.00 | 6.71x |
| `poke_lvl1` | decrypt | 88352701.00 | `r51p431` | 18262906.50 | 4.84x |
| `poke_lvl1` | keygen+encrypt+decrypt | 400078155.00 | `r51p431` | 78148159.00 | 5.12x |
| `poke_lvl3` | keygen | 926573697.50 | `r51p648` | 183313215.50 | 5.05x |
| `poke_lvl3` | encrypt | 220536920.50 | `r51p648` | 38158771.50 | 5.78x |
| `poke_lvl3` | decrypt | 333157113.00 | `r51p648` | 65521745.50 | 5.08x |
| `poke_lvl3` | keygen+encrypt+decrypt | 1482739096.00 | `r51p648` | 291248359.00 | 5.09x |
| `poke_lvl5` | keygen | 1983372792.00 | `r51p863` | 433674087.00 | 4.57x |
| `poke_lvl5` | encrypt | 470988510.50 | `r51p863` | 92030367.00 | 5.12x |
| `poke_lvl5` | decrypt | 703968281.00 | `r51p863` | 146687107.50 | 4.80x |
| `poke_lvl5` | keygen+encrypt+decrypt | 3161562447.50 | `r51p863` | 682853144.00 | 4.63x |

## R51 lvl1 Vector Implementation Profiling

This is a profiling-only executable built from `src/poke/r51p431/pokex/poke_profiling.c`; it does not replace the normal `r51p431` POKE library. The executable compiles the same lvl1/r51 protocol source into an isolated profiling implementation and uses linker wrapping for scalar/ref helpers and vector primitives.

| item | value |
|---|---|
| build | `build-opt` |
| configure | `cmake -S . -B build-opt -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=opt -DPOKE_ACTIVE_VARIANTS=poke_lvl1 -DPOKE_OPT_LVL1_BACKEND=r51p431` |
| profiling target | `poke-r51-profile_poke_lvl1` |
| command | `taskset -c 7 ./build-opt/src/poke/r51p431/test/poke-r51-profile_poke_lvl1 100` |
| aggregation | one sample per protocol operation per round; reported values are medians of 100 samples |
| note | main-table rows time disjoint protocol-direct helpers; nested calls are suppressed by measured-stage depth |

### Phase Totals

| operation | median cycles/op | full protocol share |
|---|---:|---:|
| keygen | 48433890.50 | 64.30% |
| encrypt | 8615816.00 | 11.44% |
| decrypt | 18271217.00 | 24.26% |
| keygen+encrypt+decrypt | 75320923.50 | 100.00% |

### Level-1 R51 Baseline Profile

Percentages are relative to the corresponding operation-total median. The
covered subtotal is formed inside each sample and then reduced to a median, so
it is not the sum of the independently reduced category medians. The
`recover_y_from_p_and_pmQ_2x4x1w` helper, theta packing, and theta writeback are
not assigned to an additive category.

| phase | category | median cycles/op | share |
|---|---|---:|---:|
| **KeyGen** | integer representation | 10733290.00 | 22.16% |
|  | 3-isogeny chain | 2691122.00 | 5.56% |
|  | (2,2)-isogeny chain | 3192266.00 | 6.59% |
|  | torsion-basis generation | 9069612.00 | 18.73% |
|  | Weil-pairing discrete logarithms | 7431866.50 | 15.34% |
|  | double-scalar multiplication | 4248704.00 | 8.77% |
|  | scalar multiplication | 3836983.50 | 7.92% |
|  | lift-basis computation | 2512085.00 | 5.19% |
|  | point normalization/inversion | 707199.00 | 1.46% |
|  | integer modular inversion | 25973.00 | 0.05% |
|  | *Covered subtotal* | 47987466.50 | 99.08% |
|  | *Other/uninstrumented median* | 418038.00 | 0.86% |
| **Encrypt** | 3-isogeny chain | 5758368.00 | 66.83% |
|  | double-scalar multiplication | 1354263.00 | 15.72% |
|  | scalar multiplication | 497021.00 | 5.77% |
|  | point normalization/inversion | 282492.00 | 3.28% |
|  | integer modular inversion | 6004.00 | 0.07% |
|  | hash/XOF | 9557.00 | 0.11% |
|  | *Covered subtotal* | 7999140.00 | 92.84% |
|  | *Other/uninstrumented median* | 617937.00 | 7.17% |
| **Decrypt** | (2,2)-isogeny chain | 3149516.00 | 17.24% |
|  | torsion-basis generation | 9260393.50 | 50.68% |
|  | Weil-pairing discrete logarithms | 2101837.00 | 11.50% |
|  | double-scalar multiplication | 462137.00 | 2.53% |
|  | scalar multiplication | 806968.00 | 4.42% |
|  | lift-basis computation | 744952.00 | 4.08% |
|  | point normalization/inversion | 802598.00 | 4.39% |
|  | integer modular inversion | 15029.00 | 0.08% |
|  | hash/XOF | 6498.00 | 0.04% |
|  | *Covered subtotal* | 18161150.00 | 99.40% |
|  | *Other/uninstrumented median* | 105032.00 | 0.57% |

### Level-1 R51 EC Weil-DLog Internal Profile

This nested table is separate from the additive baseline table. The ten logical
biextension ladders combine the protocol's packed 8-way ladder and packed 2-way
ladder calls. The remaining lift, difference-point, pairing assembly, and
finite-field discrete-log work lives in the same EC object, so the portion that
cannot be isolated by the standalone link wrappers is reported as an explicit
residual rather than adding profiling hooks to production EC code.

| phase | component | median cycles/op |
|---|---|---:|
| **KeyGen** | `ec_dlog_weil_35_pairing_parallel_51` total | 7431866.50 |
|  | lift-basis sqrt/inversion helpers | 857451.00 |
|  | input normalization/inversion | 150385.00 |
|  | 10 biextension ladders | 3687938.00 |
|  | ratio/inversion | 114969.00 |
|  | other DLog work, including finite-field dlog | 2379541.00 |
| **Decrypt** | `ec_dlog_weil_5_pairing_parallel_51` total | 2101837.00 |
|  | lift-basis sqrt/inversion helpers | 856748.00 |
|  | input normalization/inversion | 150404.00 |
|  | 10 biextension ladders | 493715.00 |
|  | ratio/inversion | 107084.00 |
|  | other DLog work, including finite-field dlog | 438406.00 |

## Scalar Ref Profiling

The Level-1 profiler is a standalone implementation in
`src/poke/ref/pokex/poke_profile.c`. The normal
`src/poke/ref/pokex/poke.c` contains no profiling hooks, so the regular
`poke-test_poke_lvl1` benchmark is built from an uninstrumented protocol
translation unit. The profiler includes that same protocol source and times
only helper calls made directly by the protocol translation unit; helper
internals are not re-attributed to scalar or double-scalar multiplication.

| item | value |
|---|---|
| build | `build-ref-profile` |
| configure | `cmake -S . -B build-ref-profile -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=ref -DPOKE_ACTIVE_VARIANTS=poke_lvl1 -DPOKE_REF_PROFILE=ON` |
| profiling target | `poke-profile_poke_lvl1` |
| command | `taskset -c 7 ./build-ref-profile/src/poke/ref/poke_lvl1/test/poke-profile_poke_lvl1 100` |
| sample rule | one pinned run; 100 complete samples per operation; every reported row is a median |

### Level-1 Operation Totals

These are the medians recorded inside the standalone profiler. They exclude
the outer benchmark harness calls around each operation.

| operation | median cycles/op |
|---|---:|
| keygen | 254524608.00 |
| encrypt | 62012223.50 |
| decrypt | 89223724.50 |

### Level-1 Baseline Protocol Categories

Percentages are relative to the corresponding operation-total median.
`scalar multiplication` combines every protocol-direct `ec_mul_ibz`, `ec_mul`,
and `xMUL` call, including the public-key `PQxy/PQ3` projections and the
decrypt delta multiplications. `double-scalar multiplication` combines the
two endomorphism basis actions and every protocol-direct bounded biscalar
call. `(2,2)-isogeny chain` combines `theta_chain_comput_strategy` and the six
`theta_chain_eval_special_case` calls.

Each category is disjoint within an individual sample. Category medians are
not generally additive, so `Covered subtotal` is computed by first summing
the covered categories within each sample and then taking the median of those
100 per-sample subtotals.

| phase | category | median cycles/op | share |
|---|---|---:|---:|
| **KeyGen** | integer representation | 10861122.00 | 4.27% |
|  | 3-isogeny chain | 10755824.00 | 4.23% |
|  | (2,2)-isogeny chain | 30685985.50 | 12.06% |
|  | torsion-basis generation | 9593499.00 | 3.77% |
|  | Weil-pairing discrete logarithms | 60873570.50 | 23.92% |
|  | double-scalar multiplication | 45071926.00 | 17.71% |
|  | scalar multiplication | 82283103.00 | 32.33% |
|  | lift-basis computation | 1756569.00 | 0.69% |
|  | integer modular inversion | 41762.00 | 0.02% |
|  | *Covered subtotal* | 254343785.00 | 99.93% |
| **Encrypt** | 3-isogeny chain | 25514684.50 | 41.14% |
|  | double-scalar multiplication | 19943036.50 | 32.16% |
|  | scalar multiplication | 15314900.00 | 24.70% |
|  | point normalization/inversion | 281124.00 | 0.45% |
|  | integer modular inversion | 6954.00 | 0.01% |
|  | hash/XOF | 11571.00 | 0.02% |
|  | *Covered subtotal* | 61926153.50 | 99.86% |
| **Decrypt** | (2,2)-isogeny chain | 30972061.50 | 34.71% |
|  | torsion-basis generation | 9644552.00 | 10.81% |
|  | Weil-pairing discrete logarithms | 13001802.00 | 14.57% |
|  | double-scalar multiplication | 4225395.50 | 4.74% |
|  | scalar multiplication | 30602920.00 | 34.30% |
|  | point normalization/inversion | 282112.00 | 0.32% |
|  | integer modular inversion | 21071.00 | 0.02% |
|  | hash/XOF | 11058.00 | 0.01% |
|  | *Covered subtotal* | 89197276.50 | 99.97% |

### Level-1 EC Weil-DLog Internal Profile

This is a separate nested profile of the two protocol-direct
`ec_dlog_weil_*` calls. It is not part of the additive baseline-category
table above. Each call computes five `weil_odd` pairings containing ten
monodromy calls and ten scalar biextension ladders; final scalar extraction is
four finite-field discrete-log calls.

| phase | component | median cycles/op |
|---|---|---:|
| **KeyGen** | `ec_dlog_weil_35` total | 60873570.50 |
|  | lift basis | 1761034.00 |
|  | difference points | 96672.00 |
|  | 5 Weil pairings | 38002334.50 |
|  | 10 monodromy calls | 35373996.00 |
|  | 10 biextension ladders | 33699827.50 |
|  | ratio/inversion | 2253571.00 |
|  | finite-field dlog | 20212093.00 |
| **Decrypt** | `ec_dlog_weil_5` total | 13001802.00 |
|  | lift basis | 1718455.00 |
|  | difference points | 96900.00 |
|  | 5 Weil pairings | 8698224.00 |
|  | 10 monodromy calls | 6100178.00 |
|  | 10 biextension ladders | 4478639.50 |
|  | ratio/inversion | 2219656.00 |
|  | finite-field dlog | 1885066.00 |
