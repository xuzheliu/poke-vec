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
| cubical ladder | `taskset -c 7 ./build-r51p431/src/ec/r51p431/test/cubical-ladder2x-bench_poke_lvl1 30 50` |
| xMUL | `taskset -c 7 ./build-r51p431/src/ec/r51p431/test/xmul-vector-bench_poke_lvl1 20 10` |
| ladder3pt | `taskset -c 7 ./build-r51p431/src/ec/r51p431/test/ladder3pt-vector-bench_poke_lvl1 20 10` |
| xDBLMUL | `taskset -c 7 ./build-r51p431/src/ec/r51p431/test/xdbmul-vector-bench_poke_lvl1 20 10` |

### Cubical Ladder

| path | batch shape | batch median | per ladder | per ladder bit | speedup |
|---|---|---:|---:|---:|---:|
| `ref_biext_2x` | 5 Weil pairs / 10 ladders | 33925321.56 | 3392532.16 | 11346.26 | 1.000x |
| `cladder2x` | 5 Weil pairs / 10 ladders | 4988690.92 | 498869.09 | 1668.46 | 6.800x |
| `cladder2x_fused` | 5 Weil pairs / 10 ladders | 5029800.08 | 502980.01 | 1682.21 | 6.745x |
| `cladder2x_direct` | 5 Weil pairs / 10 ladders | 8578793.76 | 857879.38 | 2869.16 | 3.955x |
| `ref_biext_8x` | 4 Weil pairs / 8 ladders | 27211853.96 | 3401481.75 | 11376.19 | 1.000x |
| `cladder8x` | 4 Weil pairs / 8 ladders | 2752667.56 | 344083.45 | 1150.78 | 9.886x |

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
| packed chain and stages | `taskset -c 7 ./build-r51p431/src/hd/r51p431/hd-generic-step.test_poke_lvl1 400 100` |

### Packed Chain Boundary

| path | cycles/op | speedup vs ref |
|---|---:|---:|
| ref `strategy + 6 eval` | 27746509.40 | 1.00x |
| opt `theta_chain_compute1x` + writeback | 3489555.58 | 7.95x |
| opt prepare51 + `theta_chain_compute1x` | 4894901.92 | 5.67x |
| opt kernel-normalize + chain + writeback | 4847793.38 | 5.72x |
| opt full prepare + chain + writeback | 4940944.68 | 5.62x |

### Strategy22 Comparison

| strategy | compute only | compute + writeback | speedup compute | speedup compute + writeback |
|---|---:|---:|---:|---:|
| ref-derived `strategies[2]` | 3501813.24 | 3489555.58 | 1.0000x | 1.0000x |
| vector-cost `stragey22` | 3484980.76 | 3413988.40 | 1.0048x | 1.0221x |

### Stage Split

| stage | cycles/op |
|---|---:|
| prepare64 full inputs | 1130940.42 |
| prepare51 inputs | 1250999.74 |
| `theta_chain_compute1x` | 3501813.24 |
| writeback | 310.46 |
| staged fullprep estimate | 4633064.12 |
| measured compute + writeback | 3489555.58 |
| measured fullprep + compute + writeback | 4940944.68 |
| staged vs measured delta | -6.23% |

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
| build | `build-r51p431` |
| configure | `cmake -S . -B build-r51p431 -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=r51p431 -DPOKE_ACTIVE_VARIANTS=poke_lvl1` |
| profiling target | `poke-r51-profile_poke_lvl1` |
| command | `taskset -c 7 ./build-r51p431/src/poke/r51p431/test/poke-r51-profile_poke_lvl1 100` |
| note | `nonvector-stage` rows are outer scalar/ref stages; `nonvector-uncovered` rows are primitive costs not already included in a measured upper stage |

### Phase Totals

| operation | cycles/op | full protocol pct |
|---|---:|---:|
| keygen | 53219540.70 | 64.06% |
| encrypt | 9669099.78 | 11.64% |
| decrypt | 20191753.36 | 24.30% |
| keygen+encrypt+decrypt | 83080393.84 | 100.00% |

### Nonvector Total by Phase

The nonvector total is the disjoint sum of `nonvector-stage` rows and `nonvector-uncovered` rows for that phase. It excludes vector stages and excludes primitive work already covered by a measured upper stage.

| phase | nonvector cycles/op | phase pct |
|---|---:|---:|
| keygen | 29789208.17 | 55.97% |
| encrypt | 89928.14 | 0.93% |
| decrypt | 12521826.29 | 62.01% |

### Nonvector Work by Phase

`big_integer_total` excludes the internals of `represent_integer`, because `represent_integer` is timed as its own algorithmic bucket. `torsion_basis` and `lift_basis` are outer nonvector stages and include their internal radix64 square-root work, so there is no separate radix64 square-root row when all such calls are covered by those upper stages. The `*_uncovered` rows below only count inverse, square-root, and SHAKE/XOF calls that are not already inside a measured upper stage. In encryption, the measured nonvector work is only big-integer scalar/mask derivation plus SHAKE/XOF; EC and HD work in that phase is vectorized.

| phase | nonvector bucket | cycles/op | phase pct |
|---|---|---:|---:|
| keygen | big integer total | 175540.19 | 0.33% |
| keygen | big integer invmod uncovered | 29689.40 | 0.06% |
| keygen | represent_integer | 15305613.53 | 28.76% |
| keygen | torsion basis | 10741012.73 | 20.18% |
| keygen | lift_basis | 1991193.77 | 3.74% |
| keygen | fp2_51_sqrt uncovered | 888629.68 | 1.67% |
| keygen | fp2_51_batched_inv uncovered | 657528.87 | 1.24% |
| encrypt | big integer scalar/mask derivation | 58568.26 | 0.61% |
| encrypt | big integer invmod uncovered | 6112.30 | 0.06% |
| encrypt | SHAKE/XOF uncovered | 25247.58 | 0.26% |
| decrypt | big integer total | 28571.06 | 0.14% |
| decrypt | big integer invmod uncovered | 23998.52 | 0.12% |
| decrypt | torsion basis | 10994310.30 | 54.45% |
| decrypt | fp2_51_sqrt uncovered | 864782.32 | 4.28% |
| decrypt | fp2_51_batched_inv uncovered | 603075.19 | 2.99% |
| decrypt | SHAKE256 finalization uncovered | 7088.90 | 0.04% |

### Vector Primitive Context

These rows are the active vector stages in the same profiling run. Nested vector primitive calls that occur inside a measured upper stage are not counted again here.

| phase | vector bucket | cycles/op | phase pct |
|---|---|---:|---:|
| keygen | theta_chain_compute1x | 3516789.94 | 6.61% |
| keygen | ec_dlog_weil_35_pairing_parallel_51 | 7654655.52 | 14.38% |
| keygen | xDBLMUL_2x4x1x1w | 3785024.24 | 7.11% |
| keygen | xDBLMUL_1x4x2x1w package | 29247.85 | 0.05% |
| keygen | xDBLMUL_1x4x2x1w | 850754.67 | 1.60% |
| keygen | xMUL_2x4x1x1w | 822598.35 | 1.55% |
| keygen | xMUL_8x1x1x1w | 3299673.29 | 6.20% |
| encrypt | xMUL_4x2x1x1w | 576900.96 | 5.97% |
| encrypt | vec_biscalar_8x1w | 1614984.41 | 16.70% |
| decrypt | theta_chain_compute1x | 3496138.64 | 17.31% |
| decrypt | ec_dlog_weil_5_pairing_parallel_51 | 2286274.42 | 11.32% |
| decrypt | xDBLMUL_2x4x1x1w | 182838.76 | 0.91% |
| decrypt | xDBLMUL_1x4x2x1w package | 11035.20 | 0.05% |
| decrypt | xDBLMUL_1x4x2x1w | 345985.37 | 1.71% |
| decrypt | xMUL_2x4x1x1w | 944101.29 | 4.68% |

## Scalar Ref Profiling

| item | value |
|---|---|
| build | `build-ref-profile` |
| configure | `cmake -S . -B build-ref-profile -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=ref -DPOKE_ACTIVE_VARIANTS="poke_lvl1;poke_lvl3;poke_lvl5" -DPOKE_REF_PROFILE=ON` |
| note | primary buckets are disjoint at the protocol level; internal overlap buckets break down work inside those primary buckets and should not be summed with them |

| variant | profiling command |
|---|---|
| `poke_lvl1` | `taskset -c 7 ./build-ref-profile/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 100` |
| `poke_lvl3` | `taskset -c 7 ./build-ref-profile/src/poke/ref/poke_lvl3/test/poke-test_poke_lvl3 10` |
| `poke_lvl5` | `taskset -c 7 ./build-ref-profile/src/poke/ref/poke_lvl5/test/poke-test_poke_lvl5 5` |

### Three-Stage Totals

| variant | loops | keygen | keygen pct | encrypt | encrypt pct | decrypt | decrypt pct |
|---|---:|---:|---:|---:|---:|---:|---:|
| `poke_lvl1` | 100 | 257293139.10 | 62.98% | 61616078.07 | 15.08% | 89597660.34 | 21.93% |
| `poke_lvl3` | 10 | 898520000.30 | 62.79% | 216617326.90 | 15.14% | 315781875.60 | 22.07% |
| `poke_lvl5` | 5 | 1972281388.80 | 62.64% | 455067284.00 | 14.45% | 721334768.80 | 22.91% |

### Keygen and Decrypt Primary Buckets

The primary rows are disjoint function-stage buckets. `pubkey_PQxy_PQ3 scalar projections` is the keygen tail that derives public `PQxy` and `PQ3` from `imPQ23x`: it is six cofactor multiplications and six secret-scalar multiplications (`delta`/`gamma`) through the scalar-multiplication path, not a separate EC primitive. `scalar multiplication total` merges the old `scalar_mul_ibz` and `scalar_mul_digit` rows. `theta image bounded biscalar` and `2-torsion PmQ bounded biscalar` are both bounded double-scalar multiplications at different protocol sites. The two endomorphism rows are whole basis-action stages; their lower-level EC primitive work is attributed separately in the overlap table below.

| variant | op | bucket | cycles/op | op pct |
|---|---|---|---:|---:|
| `poke_lvl1` | keygen | represent_integer | 15298662.67 | 5.95% |
| `poke_lvl1` | keygen | endomorphism action on 3-basis | 24643603.74 | 9.58% |
| `poke_lvl1` | keygen | endomorphism action on 2-basis | 4870811.53 | 1.89% |
| `poke_lvl1` | keygen | 3_isog_chain | 10559701.85 | 4.10% |
| `poke_lvl1` | keygen | theta_chain_strategy | 25590178.00 | 9.95% |
| `poke_lvl1` | keygen | theta_eval_special_6calls | 4943804.57 | 1.92% |
| `poke_lvl1` | keygen | torsion_basis_35 | 11239623.16 | 4.37% |
| `poke_lvl1` | keygen | ec_dlog_weil_35 | 60669463.53 | 23.58% |
| `poke_lvl1` | keygen | theta image bounded biscalar | 13186011.60 | 5.12% |
| `poke_lvl1` | keygen | 2-torsion PmQ bounded biscalar | 2117858.42 | 0.82% |
| `poke_lvl1` | keygen | scalar multiplication total | 35847892.51 | 13.93% |
| `poke_lvl1` | keygen | lift_basis_23C | 1883847.59 | 0.73% |
| `poke_lvl1` | keygen | pubkey_PQxy_PQ3 scalar projections | 46193468.69 | 17.95% |
| `poke_lvl1` | decrypt | theta_chain_strategy | 25612564.08 | 28.59% |
| `poke_lvl1` | decrypt | theta_eval_special_6calls | 4933720.55 | 5.51% |
| `poke_lvl1` | decrypt | torsion_basis_5 | 9914620.05 | 11.07% |
| `poke_lvl1` | decrypt | ec_dlog_weil_5 | 13239797.96 | 14.78% |
| `poke_lvl1` | decrypt | theta image bounded biscalar | 2434728.99 | 2.72% |
| `poke_lvl1` | decrypt | 2-torsion PmQ bounded biscalar | 2085059.32 | 2.33% |
| `poke_lvl1` | decrypt | scalar multiplication total | 19382128.82 | 21.63% |
| `poke_lvl1` | decrypt | delta_hash_finalize | 11626756.40 | 12.98% |
| `poke_lvl3` | keygen | represent_integer | 40773670.10 | 4.54% |
| `poke_lvl3` | keygen | endomorphism action on 3-basis | 89198379.50 | 9.93% |
| `poke_lvl3` | keygen | endomorphism action on 2-basis | 17055155.50 | 1.90% |
| `poke_lvl3` | keygen | 3_isog_chain | 38938140.90 | 4.33% |
| `poke_lvl3` | keygen | theta_chain_strategy | 91047641.00 | 10.13% |
| `poke_lvl3` | keygen | theta_eval_special_6calls | 17158735.40 | 1.91% |
| `poke_lvl3` | keygen | torsion_basis_35 | 39588658.00 | 4.41% |
| `poke_lvl3` | keygen | ec_dlog_weil_35 | 215291626.00 | 23.96% |
| `poke_lvl3` | keygen | theta image bounded biscalar | 44970296.50 | 5.00% |
| `poke_lvl3` | keygen | 2-torsion PmQ bounded biscalar | 6591664.30 | 0.73% |
| `poke_lvl3` | keygen | scalar multiplication total | 126234140.90 | 14.05% |
| `poke_lvl3` | keygen | lift_basis_23C | 8042528.90 | 0.90% |
| `poke_lvl3` | keygen | pubkey_PQxy_PQ3 scalar projections | 163225493.50 | 18.17% |
| `poke_lvl3` | decrypt | theta_chain_strategy | 90193090.20 | 28.56% |
| `poke_lvl3` | decrypt | theta_eval_special_6calls | 16792711.30 | 5.32% |
| `poke_lvl3` | decrypt | torsion_basis_5 | 37277496.50 | 11.80% |
| `poke_lvl3` | decrypt | ec_dlog_weil_5 | 48886888.30 | 15.48% |
| `poke_lvl3` | decrypt | theta image bounded biscalar | 8455877.10 | 2.68% |
| `poke_lvl3` | decrypt | 2-torsion PmQ bounded biscalar | 7050861.10 | 2.23% |
| `poke_lvl3` | decrypt | scalar multiplication total | 65984490.90 | 20.90% |
| `poke_lvl3` | decrypt | delta_hash_finalize | 39806086.40 | 12.61% |
| `poke_lvl5` | keygen | represent_integer | 117693117.00 | 5.97% |
| `poke_lvl5` | keygen | endomorphism action on 3-basis | 196713874.20 | 9.97% |
| `poke_lvl5` | keygen | endomorphism action on 2-basis | 33414034.40 | 1.69% |
| `poke_lvl5` | keygen | 3_isog_chain | 79110126.40 | 4.01% |
| `poke_lvl5` | keygen | theta_chain_strategy | 205480395.80 | 10.42% |
| `poke_lvl5` | keygen | theta_eval_special_6calls | 34070385.20 | 1.73% |
| `poke_lvl5` | keygen | torsion_basis_35 | 109229541.00 | 5.54% |
| `poke_lvl5` | keygen | ec_dlog_weil_35 | 486807811.40 | 24.68% |
| `poke_lvl5` | keygen | theta image bounded biscalar | 96355242.00 | 4.89% |
| `poke_lvl5` | keygen | 2-torsion PmQ bounded biscalar | 15054717.80 | 0.76% |
| `poke_lvl5` | keygen | scalar multiplication total | 245263557.80 | 12.44% |
| `poke_lvl5` | keygen | lift_basis_23C | 25676797.40 | 1.30% |
| `poke_lvl5` | keygen | pubkey_PQxy_PQ3 scalar projections | 326848886.80 | 16.57% |
| `poke_lvl5` | decrypt | theta_chain_strategy | 207524475.00 | 28.77% |
| `poke_lvl5` | decrypt | theta_eval_special_6calls | 34627016.60 | 4.80% |
| `poke_lvl5` | decrypt | torsion_basis_5 | 82674941.60 | 11.46% |
| `poke_lvl5` | decrypt | ec_dlog_weil_5 | 138868654.00 | 19.25% |
| `poke_lvl5` | decrypt | theta image bounded biscalar | 19653121.60 | 2.72% |
| `poke_lvl5` | decrypt | 2-torsion PmQ bounded biscalar | 15844617.00 | 2.20% |
| `poke_lvl5` | decrypt | scalar multiplication total | 137383284.60 | 19.05% |
| `poke_lvl5` | decrypt | delta_hash_finalize | 80131699.40 | 11.11% |

### Scalar and Bounded-Biscalar Attribution

This table makes the scalar/biscalar split explicit. `ordinary scalar total` is `scalar_mul_ibz_ec_mul + scalar_mul_digit_xmul`. The two biscalar columns are protocol-site buckets. `bounded xDBLMUL primitive overlap` is the lower-level bounded-double-scalar primitive timer across its callers, including contributions from basis-action stages where applicable; it overlaps with the primary rows and is not additive.

| variant | op | ordinary scalar total | public-key scalar projections | theta image biscalar | 2-torsion PmQ biscalar | bounded xDBLMUL primitive overlap |
|---|---|---:|---:|---:|---:|---:|
| `poke_lvl1` | keygen | 35847892.51 | 46193468.69 | 13186011.60 | 2117858.42 | 19464843.11 |
| `poke_lvl1` | decrypt | 19382128.82 | - | 2434728.99 | 2085059.32 | 3895213.62 |
| `poke_lvl3` | keygen | 126234140.90 | 163225493.50 | 44970296.50 | 6591664.30 | 65966028.70 |
| `poke_lvl3` | decrypt | 65984490.90 | - | 8455877.10 | 7050861.10 | 12696470.00 |
| `poke_lvl5` | keygen | 245263557.80 | 326848886.80 | 96355242.00 | 15054717.80 | 136226610.00 |
| `poke_lvl5` | decrypt | 137383284.60 | - | 19653121.60 | 15844617.00 | 27189766.60 |

### Dlog and `(2,2)` Share

The theta row is the ref `(2,2)` isogeny boundary `theta_chain_strategy + 6 * theta_chain_eval_special_case`.

| variant | keygen+decrypt | keygen_dlog35 | decrypt_dlog5 | dlog pct | keygen theta | decrypt theta | theta pct | dlog/theta |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `poke_lvl1` | 346890799.44 | 60669463.53 | 13239797.96 | 21.31% | 30533982.57 | 30546284.63 | 17.61% | 1.21x |
| `poke_lvl3` | 1214301875.90 | 215291626.00 | 48886888.30 | 21.76% | 108206376.40 | 106985801.50 | 17.72% | 1.23x |
| `poke_lvl5` | 2693616157.60 | 486807811.40 | 138868654.00 | 23.23% | 239550781.00 | 242151491.60 | 17.88% | 1.30x |

### Dlog Internal Overlap

Each `ec_dlog_weil_*` call computes 5 `weil_odd` pairings; those contain 10 monodromy calls and 10 scalar biextension ladder calls. The final scalar extraction is 4 `fp2_dlog_5e` or 4 `fp2_dlog_35` calls.

| variant | op | dlog routine | dlog total | lift_basis | difference points | 5 weil_odd | 10 monodromy | 10 biext ladders | ratio/inv | fp2_dlog |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `poke_lvl1` | keygen | `ec_dlog_weil_35` | 60669463.53 | 1940740.90 | 100678.34 | 38127318.54 | 35613690.84 | 34008294.73 | 2357794.67 | 20351296.83 |
| `poke_lvl1` | decrypt | `ec_dlog_weil_5` | 13239797.96 | 2005910.00 | 103286.85 | 8875929.99 | 6333386.41 | 4782708.15 | 2313694.57 | 2089499.37 |
| `poke_lvl3` | keygen | `ec_dlog_weil_35` | 215291626.00 | 7774283.00 | 243295.00 | 131280355.20 | 121839345.80 | 115393137.70 | 9267524.70 | 75162406.30 |
| `poke_lvl3` | decrypt | `ec_dlog_weil_5` | 48886888.30 | 7881413.60 | 250127.40 | 32365088.30 | 22436106.60 | 15955883.90 | 9799841.50 | 7805300.30 |
| `poke_lvl5` | keygen | `ec_dlog_weil_35` | 486807811.40 | 24889068.00 | 369382.80 | 291004084.60 | 257719572.00 | 236394321.20 | 31839343.60 | 168575713.20 |
| `poke_lvl5` | decrypt | `ec_dlog_weil_5` | 138868654.00 | 25757542.60 | 405079.00 | 89531086.80 | 55700951.80 | 33898976.00 | 33816515.80 | 20845644.40 |

### EC Wrapper Overlap

These rows attribute protocol work to common EC wrappers. They overlap with primary buckets such as endomorphism action, public-key scalar projections, ordinary scalar multiplication, dlog setup, theta-image biscalar multiplication, and 2-torsion PmQ biscalar multiplication. In this ref POKE keygen/decrypt path, the active double-scalar primitive is bounded xDBLMUL; unbounded `ec_biscalar_mul` and `ec_ladder3pt` did not register nonzero protocol-profile time. Treat this as primitive attribution, not extra time to add to the primary buckets.

| variant | op | bounded xDBLMUL via biscalar | lift_basis wrapper | xMUL wrapper |
|---|---|---:|---:|---:|
| `poke_lvl1` | keygen | 19464843.11 | 8677641.62 | 82009635.00 |
| `poke_lvl1` | decrypt | 3895213.62 | 3954857.99 | 11673696.12 |
| `poke_lvl3` | keygen | 65966028.70 | 34896844.80 | 289409668.20 |
| `poke_lvl3` | decrypt | 12696470.00 | 15327777.90 | 39921226.30 |
| `poke_lvl5` | keygen | 136226610.00 | 116912842.80 | 572058378.20 |
| `poke_lvl5` | decrypt | 27189766.60 | 51536674.40 | 82086070.00 |
