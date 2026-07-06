# POKE Benchmark Results

| item | value |
|---|---|
| units | cycles |
| refreshed | 2026-07-07 |
| refresh scope | Layer 3 LV5 protocol rerun after xDBLMUL fallback removal and endomorphism 2x alignment; LV1/LV3 protocol rows retained from 2026-07-06 |
| finite-field RADIX-52 build | `build-opt` |
| finite-field RADIX-51 / upper-layer builds | `build-radix51opt`, `build-r51p648`, `build-r51p863` |
| scalar/ref protocol builds | `build-ref`, `build-ref-lvl3`, `build-ref-lvl5` |
| pinned core | `taskset -c 8` |

## Layer 1: Finite Field Vector Kernels

| backend | command | sample rule |
|---|---|---|
| RADIX-64 ref `fp` baseline | `taskset -c 8 ./build-ref/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp_interfaces 100000 20` | scalar rows only |
| RADIX-64 ref `fp2` baseline | `taskset -c 8 ./build-ref/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_interfaces 100000 32` | scalar rows only |
| RADIX-51 `fp`/`fp2` | `taskset -c 8 ./build-radix51opt/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_51_vec 100000` | median of 5 runs |
| RADIX-52 `fp` | `taskset -c 8 ./build-opt/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp_interfaces 100000 20` | benchmark median |
| RADIX-52 `fp2` | `taskset -c 8 ./build-opt/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_interfaces 100000 32` | benchmark median |

| field | ref op | interface shape | lanes | ref per op | RADIX-51 call | RADIX-51 per elem | speedup vs ref | RADIX-52 call | RADIX-52 per elem | speedup vs ref |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `fp` | `fp_mul` | `fp8` | 8 | 131.66 | 119.44 | 14.93 | 8.82x | 184.21 | 23.03 | 5.72x |
| `fp` | `fp_frommont` | `fp8_rdc` | 8 | 83.85 | 61.66 | 7.71 | 10.88x | 135.78 | 16.97 | 4.94x |
| `fp` | `fp_mul` | `fp4` | 4 | 131.66 | 188.83 | 47.21 | 2.79x | 210.34 | 52.58 | 2.50x |
| `fp` | `fp_frommont` | `fp4_rdc` | 4 | 83.85 | 74.95 | 18.74 | 4.47x | 134.48 | 33.62 | 2.49x |
| `fp2` | `fp2_mul` | `8x1x1w` | 8 | 484.95 | 384.91 | 48.11 | 10.08x | 540.60 | 67.57 | 7.18x |
| `fp2` | `fp2_mul` | `8x1x1w_2rdc` | 8 | 484.95 | 688.23 | 86.03 | 5.64x | 866.89 | 108.36 | 4.48x |
| `fp2` | `fp2_sqr` | `8x1x1w` | 8 | 328.43 | 299.85 | 37.48 | 8.76x | 428.61 | 53.58 | 6.13x |
| `fp2` | `fp2_mul` | `4x2x1w` | 4 | 484.95 | 255.11 | 63.78 | 7.60x | 282.82 | 70.71 | 6.86x |
| `fp2` | `fp2_mul` | `4x2x1w_1rdc` | 4 | 484.95 | 447.40 | 111.85 | 4.34x | 539.33 | 134.83 | 3.60x |
| `fp2` | `fp2_sqr` | `4x2x1w` | 4 | 328.43 | 209.50 | 52.38 | 6.27x | 283.53 | 70.88 | 4.63x |
| `fp2` | `fp2_mul` | `2x2x2w` | 2 | 484.95 | 338.66 | 169.33 | 2.86x | 372.71 | 186.35 | 2.60x |
| `fp2` | `fp2_sqr` | `2x2x2w` | 2 | 328.43 | 318.16 | 159.08 | 2.06x | 342.13 | 171.06 | 1.92x |

## Layer 2: EC Vector Interfaces (RADIX-51)

| benchmark | command |
|---|---|
| cubical ladder | `taskset -c 8 ./build-radix51opt/src/ec/radix51opt/poke_lvl1/test/cubical-ladder2x-bench_poke_lvl1 30 50` |
| xMUL | `taskset -c 8 ./build-radix51opt/src/ec/radix51opt/poke_lvl1/test/xmul-vector-bench_poke_lvl1 20 10` |
| ladder3pt | `taskset -c 8 ./build-radix51opt/src/ec/radix51opt/poke_lvl1/test/ladder3pt-vector-bench_poke_lvl1 20 10` |
| xDBLMUL | `taskset -c 8 ./build-radix51opt/src/ec/radix51opt/poke_lvl1/test/xdbmul-vector-bench_poke_lvl1 20 10` |

### Cubical Ladder

| path | batch shape | batch median | per ladder | per ladder bit | speedup |
|---|---|---:|---:|---:|---:|
| `ref_biext_2x` | 5 Weil pairs / 10 ladders | 21664182.28 | 2166418.23 | 7245.55 | 1.000x |
| `cladder2x` | 5 Weil pairs / 10 ladders | 3030610.20 | 303061.02 | 1013.58 | 7.148x |
| `cladder2x_fused` | 5 Weil pairs / 10 ladders | 3030799.48 | 303079.95 | 1013.65 | 7.148x |
| `cladder2x_direct` | 5 Weil pairs / 10 ladders | 5615590.24 | 561559.02 | 1878.12 | 3.858x |
| `ref_biext_8x` | 4 Weil pairs / 8 ladders | 17143548.76 | 2142943.60 | 7167.04 | 1.000x |
| `cladder8x` | 4 Weil pairs / 8 ladders | 1721870.44 | 215233.80 | 719.85 | 9.956x |

### xMUL

| interface | logical points/call | median total | average total | median/point | average/point | speedup vs scalar 1x |
|---|---:|---:|---:|---:|---:|---:|
| `scalar_xMULv2_1x` | 1 | 708548.00 | 706892.73 | 708548.00 | 706892.73 | 1.00x |
| `xMUL_2x4x1x1w` | 2 | 165839.60 | 168091.86 | 82919.80 | 84045.93 | 8.54x |
| `xMUL_4x2x1x1w` | 4 | 371011.00 | 385166.26 | 92752.75 | 96291.56 | 7.64x |
| `xMUL_8x1x1x1w` | 8 | 675887.00 | 658429.23 | 84485.88 | 82303.65 | 8.39x |
| `xMULv3_4x2x1x1w+succ` | 4 | 400314.80 | 395241.80 | 100078.70 | 98810.45 | 7.08x |

### Three-Point Ladder

| interface | logical outputs/call | median total | average total | median/output | average/output | speedup vs scalar 1x |
|---|---:|---:|---:|---:|---:|---:|
| `ec_ladder3pt_1x` | 1 | 2284639.80 | 2334361.25 | 2284639.80 | 2334361.25 | 1.00x |
| `ec_ladder3pt_2calls` | 2 | 4923014.00 | 4907293.21 | 2461507.00 | 2453646.60 | 0.93x |
| `ladder3pt_2x4x1x1w` | 2 | 662176.60 | 656097.74 | 331088.30 | 328048.87 | 6.90x |

### xDBLMUL

| interface | logical outputs/call | median total | average total | median/output | average/output | speedup vs scalar 1x |
|---|---:|---:|---:|---:|---:|---:|
| `scalar_xDBLMUL_1x` | 1 | 1014854.60 | 1023196.71 | 1014854.60 | 1023196.71 | 1.00x |
| `scalar_xDBLMUL_2x` | 2 | 2203791.00 | 2167130.52 | 1101895.50 | 1083565.26 | 0.92x |
| `xDBLMUL_1x_4x2x1w` | 1 | 241087.20 | 250965.46 | 241087.20 | 250965.46 | 4.21x |
| `xDBLMUL_1x4x2x1w` | 1 | 162871.80 | 181731.39 | 162871.80 | 181731.39 | 6.23x |
| `xDBLMUL_2x_4x2x1w` | 2 | 468380.40 | 465994.95 | 234190.20 | 232997.48 | 4.33x |
| `xDBLMUL_2x4x1x1w` | 2 | 286573.20 | 305985.12 | 143286.60 | 152992.56 | 7.08x |
| `xDBLMUL_4x_active1` | 1 | 636496.20 | 634819.45 | 636496.20 | 634819.45 | 1.59x |
| `xDBLMUL_4x_active2` | 2 | 565519.80 | 580691.71 | 282759.90 | 290345.86 | 3.59x |
| `xDBLMUL_4x` | 4 | 566559.00 | 566137.67 | 141639.75 | 141534.42 | 7.17x |
| `xDBLMUL_8x1x1x1w` (`vec_biscalar_8x1w`) | 8 | 988494.00 | 1005268.15 | 123561.75 | 125658.52 | 8.21x |

## Layer 2.5: HD `(2,2)` Chain (RADIX-51)

| benchmark | command |
|---|---|
| packed chain and stages | `taskset -c 8 ./build-radix51opt/src/hd/radix51opt/hd-generic-step.test_poke_lvl1 400 100` |
| LV5 packed chain check | `taskset -c 8 ./build-r51p863/src/hd/r51p863/hd-generic-step.test_poke_lvl5 200 20` |

### Packed Chain Boundary

| path | cycles/op | speedup vs ref |
|---|---:|---:|
| ref `strategy + 6 eval` | 18210649.56 | 1.00x |
| opt `theta_chain_compute1x` + writeback | 2252721.32 | 8.08x |
| opt prepare51 + `theta_chain_compute1x` | 3032386.32 | 6.01x |
| opt kernel-normalize + chain + writeback | 2916518.24 | 6.24x |
| opt full prepare + chain + writeback | 3056786.88 | 5.96x |

### Strategy22 Comparison

| strategy | compute only | compute + writeback | speedup compute | speedup compute + writeback |
|---|---:|---:|---:|---:|
| ref-derived `strategies[2]` | 2168968.56 | 2252721.32 | 1.0000x | 1.0000x |
| vector-cost `stragey22` | 2199265.20 | 2247408.72 | 0.9862x | 1.0024x |

### Stage Split

| stage | cycles/op |
|---|---:|
| prepare64 full inputs | 707682.18 |
| prepare51 inputs | 782362.22 |
| `theta_chain_compute1x` | 2168968.56 |
| writeback | 214.70 |
| staged fullprep estimate | 2876865.44 |
| measured compute + writeback | 2252721.32 |
| measured fullprep + compute + writeback | 3056786.88 |
| staged vs measured delta | -5.89% |

### LV5 r51p863 Chain Check

| path | cycles/op | speedup vs ref |
|---|---:|---:|
| ref `strategy + 6 eval` | 157459922.00 | 1.00x |
| opt `theta_chain_compute1x` + writeback | 33472803.50 | 4.70x |
| opt prepare51 + `theta_chain_compute1x` | 38830399.15 | 4.06x |
| opt kernel-normalize + chain + writeback | 38319994.20 | 4.11x |
| opt full prepare + chain + writeback | 39743120.75 | 3.96x |

| stage | cycles/op |
|---|---:|
| prepare64 full inputs | 4466057.95 |
| prepare51 inputs | 5274131.69 |
| `theta_chain_compute1x` | 33819633.35 |
| writeback | 589.00 |
| staged fullprep estimate | 38286280.30 |
| measured compute + writeback | 33472803.50 |
| measured fullprep + compute + writeback | 39743120.75 |
| staged vs measured delta | -3.67% |

## Layer 3: POKE Protocol

| variant | ref command | vector command | loops | sample rule |
|---|---|---|---:|---|
| `poke_lvl1` | `taskset -c 8 ./build-ref/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 100` | `taskset -c 8 ./build-radix51opt/src/poke/radix51opt/poke_lvl1/test/poke-test_poke_lvl1 100` | 100 | median of 3 binary-reported medians |
| `poke_lvl3` | `taskset -c 8 ./build-ref-lvl3/src/poke/ref/poke_lvl3/test/poke-test_poke_lvl3 20` | `taskset -c 8 ./build-r51p648/src/poke/r51p648/poke_lvl3/test/poke-test_poke_lvl3 20` | 20 | median of 3 binary-reported medians |
| `poke_lvl5` | `taskset -c 8 ./build-ref-lvl5/src/poke/ref/poke_lvl5/test/poke-test_poke_lvl5 20` | `taskset -c 8 ./build-r51p863/src/poke/r51p863/poke_lvl5/test/poke-test_poke_lvl5 20` | 20 | median of 3 binary-reported medians |

| variant | operation | scalar/ref cycles/op | vector backend | vector cycles/op | speedup vs scalar/ref |
|---|---|---:|---|---:|---:|
| `poke_lvl1` | keygen | 161200293.50 | `radix51opt` | 30968100.00 | 5.21x |
| `poke_lvl1` | encrypt | 38384769.00 | `radix51opt` | 5647142.00 | 6.80x |
| `poke_lvl1` | decrypt | 56320066.00 | `radix51opt` | 11619051.00 | 4.85x |
| `poke_lvl1` | keygen+encrypt+decrypt | 258482818.50 | `radix51opt` | 49855218.00 | 5.18x |
| `poke_lvl3` | keygen | 589955738.00 | `r51p648` | 115551897.50 | 5.11x |
| `poke_lvl3` | encrypt | 141937562.00 | `r51p648` | 23011584.00 | 6.17x |
| `poke_lvl3` | decrypt | 210674274.50 | `r51p648` | 40728229.00 | 5.17x |
| `poke_lvl3` | keygen+encrypt+decrypt | 949175441.50 | `r51p648` | 180958837.00 | 5.25x |
| `poke_lvl5` | keygen | 1287526257.00 | `r51p863` | 290953744.50 | 4.43x |
| `poke_lvl5` | encrypt | 302403714.50 | `r51p863` | 61055226.00 | 4.95x |
| `poke_lvl5` | decrypt | 459903249.50 | `r51p863` | 101089215.00 | 4.55x |
| `poke_lvl5` | keygen+encrypt+decrypt | 2038074250.00 | `r51p863` | 457490230.00 | 4.45x |

## Retained Scalar Ref Profiling

The profiling rows below are retained from the earlier instrumented scalar/ref run; they were not rerun during the 2026-07-06 protocol refresh above.

### Three-Stage Totals

| variant | loops/runs | keygen | enc | dec |
|---|---|---:|---:|---:|
| `poke_lvl1` | 2x100 | 174512582.28 | 40470921.61 | 59871798.97 |
| `poke_lvl3` | 5 | 600387988.00 | 144592233.40 | 218972428.20 |
| `poke_lvl5` | 5 | 1577327945.00 | 351474809.80 | 520616699.20 |

### Dlog vs Theta Strategy+Eval

| variant | keygen_dlog35 | dec_dlog5 | dlog_total | keygen_theta | dec_theta | theta_total | dlog/theta |
|---|---:|---:|---:|---:|---:|---:|---:|
| `poke_lvl1` | 40002088.37 | 8737501.66 | 48739590.03 | 20422955.58 | 20517076.79 | 40940032.38 | 1.19x |
| `poke_lvl3` | 144808881.00 | 35269859.00 | 180078740.00 | 72276938.20 | 74014980.00 | 146291918.20 | 1.23x |
| `poke_lvl5` | 356097081.80 | 81969646.20 | 438066728.00 | 176441242.60 | 180058428.00 | 356499670.60 | 1.23x |

### Dlog vs Theta Share

| variant | keygen+dec_total | dlog_total_pct | theta_total_pct |
|---|---:|---:|---:|
| `poke_lvl1` | 234383259.89 | 20.79% | 17.47% |
| `poke_lvl3` | 819355864.60 | 21.98% | 17.85% |
| `poke_lvl5` | 2097939697.20 | 20.88% | 16.99% |

### Dlog Internal Priority

| routine | top_target | weil_odd_calls | monodromy_calls | biext_ladder_calls | fp2_dlog_calls |
|---|---|---:|---:|---:|---|
| `ec_dlog_weil_5` | `weil_odd/monodromy/biext_ladder` | 5 | 10 | 10 | 4 `fp2_dlog_5e` |
| `ec_dlog_weil_35` | `weil_odd/monodromy/biext_ladder` | 5 | 10 | 10 | 4 `fp2_dlog_35` |
