# POKE Benchmark Results

| item | value |
|---|---|
| units | cycles |
| refreshed | 2026-07-08 |
| refresh scope | Layer 1 field, Layer 2 EC, and Layer 2.5 HD rerun for `poke_lvl1`; Layer 3 protocol rerun for `poke_lvl1`, `poke_lvl3`, and `poke_lvl5` |
| finite-field RADIX-52 build | `build-r52p431` |
| finite-field RADIX-51 / upper-layer builds | `build-r51p431`, `build-r51p648`, `build-r51p863` |
| scalar/ref protocol builds | `build-ref-lvl1`, `build-ref-lvl3`, `build-ref-lvl5` |
| pinned core | `taskset -c 8` |

## Layer 1: Finite Field Vector Kernels

| backend | command | sample rule |
|---|---|---|
| RADIX-64 ref `fp` baseline | `taskset -c 8 ./build-ref-lvl1/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp_interfaces 100000 20` | scalar rows only |
| RADIX-64 ref `fp2` baseline | `taskset -c 8 ./build-ref-lvl1/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_interfaces 100000 32` | scalar rows only |
| RADIX-51 `fp`/`fp2` | `taskset -c 8 ./build-r51p431/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_51_vec 100000` | median of 5 runs |
| RADIX-52 `fp` | `taskset -c 8 ./build-r52p431/src/gf/r52p431/ref-poke_lvl1/test/poke_bench_gf__fp_interfaces 100000 20` | benchmark median |
| RADIX-52 `fp2` | `taskset -c 8 ./build-r52p431/src/gf/r52p431/ref-poke_lvl1/test/poke_bench_gf__fp2_interfaces 100000 32` | benchmark median |

| field | ref op | interface shape | lanes | ref per op | RADIX-51 call | RADIX-51 per elem | speedup vs ref | RADIX-52 call | RADIX-52 per elem | speedup vs ref |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `fp` | `fp_mul` | `fp8` | 8 | 135.49 | 120.65 | 15.08 | 8.98x | 182.80 | 22.85 | 5.93x |
| `fp` | `fp_frommont` | `fp8_rdc` | 8 | 82.41 | 60.72 | 7.59 | 10.86x | 132.80 | 16.60 | 4.96x |
| `fp` | `fp_mul` | `fp4` | 4 | 135.49 | 205.88 | 51.47 | 2.63x | 213.95 | 53.49 | 2.53x |
| `fp` | `fp_frommont` | `fp4_rdc` | 4 | 82.41 | 75.01 | 18.75 | 4.40x | 132.26 | 33.07 | 2.49x |
| `fp2` | `fp2_mul` | `8x1x1w` | 8 | 490.47 | 384.37 | 48.05 | 10.21x | 512.62 | 64.08 | 7.65x |
| `fp2` | `fp2_mul` | `8x1x1w_2rdc` | 8 | 490.47 | 691.82 | 86.48 | 5.67x | 807.46 | 100.93 | 4.86x |
| `fp2` | `fp2_sqr` | `8x1x1w` | 8 | 349.53 | 307.56 | 38.45 | 9.09x | 432.27 | 54.03 | 6.47x |
| `fp2` | `fp2_mul` | `4x2x1w` | 4 | 490.47 | 259.37 | 64.84 | 7.56x | 267.14 | 66.79 | 7.34x |
| `fp2` | `fp2_mul` | `4x2x1w_1rdc` | 4 | 490.47 | 441.71 | 110.43 | 4.44x | 507.49 | 126.87 | 3.87x |
| `fp2` | `fp2_sqr` | `4x2x1w` | 4 | 349.53 | 208.21 | 52.05 | 6.72x | 274.54 | 68.63 | 5.09x |
| `fp2` | `fp2_mul` | `2x2x2w` | 2 | 490.47 | 356.76 | 178.38 | 2.75x | 378.69 | 189.34 | 2.59x |
| `fp2` | `fp2_sqr` | `2x2x2w` | 2 | 349.53 | 324.08 | 162.04 | 2.16x | 372.07 | 186.03 | 1.88x |

## Layer 2: EC Vector Interfaces (RADIX-51)

| benchmark | command |
|---|---|
| cubical ladder | `taskset -c 8 ./build-r51p431/src/ec/r51p431/test/cubical-ladder2x-bench_poke_lvl1 30 50` |
| xMUL | `taskset -c 8 ./build-r51p431/src/ec/r51p431/test/xmul-vector-bench_poke_lvl1 20 10` |
| ladder3pt | `taskset -c 8 ./build-r51p431/src/ec/r51p431/test/ladder3pt-vector-bench_poke_lvl1 20 10` |
| xDBLMUL | `taskset -c 8 ./build-r51p431/src/ec/r51p431/test/xdbmul-vector-bench_poke_lvl1 20 10` |

### Cubical Ladder

| path | batch shape | batch median | per ladder | per ladder bit | speedup |
|---|---|---:|---:|---:|---:|
| `ref_biext_2x` | 5 Weil pairs / 10 ladders | 21811932.70 | 2181193.27 | 7294.96 | 1.000x |
| `cladder2x` | 5 Weil pairs / 10 ladders | 3057858.48 | 305785.85 | 1022.70 | 7.133x |
| `cladder2x_fused` | 5 Weil pairs / 10 ladders | 3128429.80 | 312842.98 | 1046.30 | 6.972x |
| `cladder2x_direct` | 5 Weil pairs / 10 ladders | 5519399.68 | 551939.97 | 1845.95 | 3.952x |
| `ref_biext_8x` | 4 Weil pairs / 8 ladders | 17406266.68 | 2175783.33 | 7276.87 | 1.000x |
| `cladder8x` | 4 Weil pairs / 8 ladders | 1807981.48 | 225997.68 | 755.85 | 9.627x |

### xMUL

| interface | logical points/call | median total | average total | median/point | average/point | speedup vs scalar 1x |
|---|---:|---:|---:|---:|---:|---:|
| `scalar_xMULv2_1x` | 1 | 786923.00 | 759943.79 | 786923.00 | 759943.79 | 1.00x |
| `xMUL_2x4x1x1w` | 2 | 166204.40 | 167481.20 | 83102.20 | 83740.60 | 9.47x |
| `xMUL_4x2x1x1w` | 4 | 347293.40 | 348660.26 | 86823.35 | 87165.07 | 9.06x |
| `xMUL_8x1x1x1w` | 8 | 603405.80 | 604630.16 | 75425.73 | 75578.77 | 10.43x |
| `xMULv3_4x2x1x1w+succ` | 4 | 352765.40 | 374854.21 | 88191.35 | 93713.55 | 8.92x |

### Three-Point Ladder

| interface | logical outputs/call | median total | average total | median/output | average/output | speedup vs scalar 1x |
|---|---:|---:|---:|---:|---:|---:|
| `ec_ladder3pt_1x` | 1 | 2262436.40 | 2347510.83 | 2262436.40 | 2347510.83 | 1.00x |
| `ec_ladder3pt_2calls` | 2 | 4903135.70 | 4823954.05 | 2451567.85 | 2411977.03 | 0.92x |
| `ladder3pt_2x4x1x1w` | 2 | 684532.00 | 662776.81 | 342266.00 | 331388.41 | 6.61x |

### xDBLMUL

| interface | logical outputs/call | median total | average total | median/output | average/output | speedup vs scalar 1x |
|---|---:|---:|---:|---:|---:|---:|
| `scalar_xDBLMUL_1x` | 1 | 1058851.00 | 1050770.32 | 1058851.00 | 1050770.32 | 1.00x |
| `scalar_xDBLMUL_2x` | 2 | 2167082.50 | 2136293.85 | 1083541.25 | 1068146.93 | 0.98x |
| `xDBLMUL_1x_4x2x1w` | 1 | 229660.60 | 248837.49 | 229660.60 | 248837.49 | 4.61x |
| `xDBLMUL_1x4x2x1w` | 1 | 165547.00 | 183279.13 | 165547.00 | 183279.13 | 6.40x |
| `xDBLMUL_2x_4x2x1w` | 2 | 459264.20 | 467074.72 | 229632.10 | 233537.36 | 4.61x |
| `xDBLMUL_2x4x1x1w` | 2 | 288138.80 | 309143.11 | 144069.40 | 154571.55 | 7.35x |
| `xDBLMUL_4x_active1` | 1 | 577277.00 | 595776.54 | 577277.00 | 595776.54 | 1.83x |
| `xDBLMUL_4x_active2` | 2 | 651753.20 | 638503.17 | 325876.60 | 319251.59 | 3.25x |
| `xDBLMUL_4x` | 4 | 599821.90 | 626504.42 | 149955.48 | 156626.11 | 7.06x |
| `xDBLMUL_8x1x1x1w` (`vec_biscalar_8x1w`) | 8 | 964094.20 | 963782.60 | 120511.77 | 120472.82 | 8.79x |

## Layer 2.5: HD `(2,2)` Chain (RADIX-51)

| benchmark | command |
|---|---|
| packed chain and stages | `taskset -c 8 ./build-r51p431/src/hd/r51p431/hd-generic-step.test_poke_lvl1 400 100` |

### Packed Chain Boundary

| path | cycles/op | speedup vs ref |
|---|---:|---:|
| ref `strategy + 6 eval` | 18049420.49 | 1.00x |
| opt `theta_chain_compute1x` + writeback | 2242205.20 | 8.05x |
| opt prepare51 + `theta_chain_compute1x` | 3086065.50 | 5.85x |
| opt kernel-normalize + chain + writeback | 2900831.64 | 6.22x |
| opt full prepare + chain + writeback | 3079845.86 | 5.86x |

### Strategy22 Comparison

| strategy | compute only | compute + writeback | speedup compute | speedup compute + writeback |
|---|---:|---:|---:|---:|
| ref-derived `strategies[2]` | 2246843.87 | 2242205.20 | 1.0000x | 1.0000x |
| vector-cost `stragey22` | 2249414.38 | 2256586.47 | 0.9989x | 0.9936x |

### Stage Split

| stage | cycles/op |
|---|---:|
| prepare64 full inputs | 712968.37 |
| prepare51 inputs | 760550.43 |
| `theta_chain_compute1x` | 2246843.87 |
| writeback | 212.42 |
| staged fullprep estimate | 2960024.66 |
| measured compute + writeback | 2242205.20 |
| measured fullprep + compute + writeback | 3079845.86 |
| staged vs measured delta | -3.89% |

## Layer 3: POKE Protocol

| variant | ref command | vector command | loops | sample rule |
|---|---|---|---:|---|
| `poke_lvl1` | `taskset -c 8 ./build-ref-lvl1/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 100` | `taskset -c 8 ./build-r51p431/src/poke/r51p431/test/poke-test_poke_lvl1 100` | 100 | median of 3 binary-reported medians |
| `poke_lvl3` | `taskset -c 8 ./build-ref-lvl3/src/poke/ref/poke_lvl3/test/poke-test_poke_lvl3 20` | `taskset -c 8 ./build-r51p648/src/poke/r51p648/test/poke-test_poke_lvl3 20` | 20 | median of 3 binary-reported medians |
| `poke_lvl5` | `taskset -c 8 ./build-ref-lvl5/src/poke/ref/poke_lvl5/test/poke-test_poke_lvl5 20` | `taskset -c 8 ./build-r51p863/src/poke/r51p863/test/poke-test_poke_lvl5 20` | 20 | median of 3 binary-reported medians |

| variant | operation | scalar/ref cycles/op | vector backend | vector cycles/op | speedup vs scalar/ref |
|---|---|---:|---|---:|---:|
| `poke_lvl1` | keygen | 165104281.00 | `r51p431` | 31374279.00 | 5.26x |
| `poke_lvl1` | encrypt | 38566039.00 | `r51p431` | 5726923.00 | 6.73x |
| `poke_lvl1` | decrypt | 56122551.00 | `r51p431` | 11800501.00 | 4.76x |
| `poke_lvl1` | keygen+encrypt+decrypt | 262207204.00 | `r51p431` | 49902664.00 | 5.25x |
| `poke_lvl3` | keygen | 596392946.50 | `r51p648` | 113368174.00 | 5.26x |
| `poke_lvl3` | encrypt | 141681091.50 | `r51p648` | 23810547.00 | 5.95x |
| `poke_lvl3` | decrypt | 211880886.00 | `r51p648` | 41789075.00 | 5.07x |
| `poke_lvl3` | keygen+encrypt+decrypt | 958181789.00 | `r51p648` | 183541007.00 | 5.22x |
| `poke_lvl5` | keygen | 1280433674.00 | `r51p863` | 279207670.00 | 4.59x |
| `poke_lvl5` | encrypt | 301891804.00 | `r51p863` | 58197028.00 | 5.19x |
| `poke_lvl5` | decrypt | 455198178.00 | `r51p863` | 95085595.00 | 4.79x |
| `poke_lvl5` | keygen+encrypt+decrypt | 2043123099.50 | `r51p863` | 438372861.50 | 4.66x |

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
