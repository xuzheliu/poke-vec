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
| 3-isogeny chain | `taskset -c 7 ./build-r51p431/src/ec/r51p431/test/vec3isog-bench_poke_lvl1 30 50` |
| xMUL | `taskset -c 7 ./build-r51p431/src/ec/r51p431/test/xmul-vector-bench_poke_lvl1 20 10` |
| ladder3pt | `taskset -c 7 ./build-r51p431/src/ec/r51p431/test/ladder3pt-vector-bench_poke_lvl1 20 10` |
| xDBLMUL | `taskset -c 7 ./build-r51p431/src/ec/r51p431/test/xdbmul-vector-bench_poke_lvl1 20 10` |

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
| `poke_lvl1` | 100 | 264343959.83 | 63.23% | 62889859.45 | 15.04% | 90826777.50 | 21.73% |
| `poke_lvl3` | 10 | 949271687.50 | 61.79% | 230848161.90 | 15.03% | 356254088.00 | 23.19% |
| `poke_lvl5` | 5 | 1949495833.40 | 62.39% | 465718278.40 | 14.90% | 709604906.60 | 22.71% |

### Keygen, Encrypt, and Decrypt Primary Buckets

The primary rows are disjoint function-stage buckets. `pubkey_PQxy_PQ3 scalar multiplication projections` is the keygen tail that derives public `PQxy` and `PQ3` from `imPQ23x`: it is six cofactor multiplications and six secret-scalar multiplications (`delta`/`gamma`) through the scalar-multiplication path, not a separate EC primitive. `scalar multiplication total` merges the old `scalar_mul_ibz` and `scalar_mul_digit` rows, so total scalar-multiplication work in keygen is this row plus the public-key scalar-multiplication projection row. `theta image bounded biscalar`, `2-torsion PmQ bounded biscalar`, and `encrypt bounded biscalar` are bounded double-scalar multiplications at different protocol sites. The two endomorphism rows are whole basis-action stages; their lower-level EC primitive work is attributed separately in the overlap table below.

| variant | op | bucket | cycles/op | op pct |
|---|---|---|---:|---:|
| `poke_lvl1` | keygen | represent_integer | 17443517.55 | 6.60% |
| `poke_lvl1` | keygen | endomorphism action on 3-basis | 25360511.31 | 9.59% |
| `poke_lvl1` | keygen | endomorphism action on 2-basis | 4881065.05 | 1.85% |
| `poke_lvl1` | keygen | 3_isog_chain | 10759921.07 | 4.07% |
| `poke_lvl1` | keygen | theta_chain_strategy | 26307984.78 | 9.95% |
| `poke_lvl1` | keygen | theta_eval_special_6calls | 5000578.24 | 1.89% |
| `poke_lvl1` | keygen | torsion_basis_35 | 11326259.90 | 4.28% |
| `poke_lvl1` | keygen | ec_dlog_weil_35 | 61906554.52 | 23.42% |
| `poke_lvl1` | keygen | theta image bounded biscalar | 13394622.76 | 5.07% |
| `poke_lvl1` | keygen | 2-torsion PmQ bounded biscalar | 2101450.54 | 0.79% |
| `poke_lvl1` | keygen | scalar multiplication total | 36001056.08 | 13.62% |
| `poke_lvl1` | keygen | lift_basis_23C | 2015998.20 | 0.76% |
| `poke_lvl1` | keygen | pubkey_PQxy_PQ3 scalar multiplication projections | 47586789.37 | 18.00% |
| `poke_lvl1` | encrypt | 3_isog_chain | 26188750.97 | 41.64% |
| `poke_lvl1` | encrypt | 2-torsion PmQ bounded biscalar | 4269822.50 | 6.79% |
| `poke_lvl1` | encrypt | scalar multiplication total | 15759413.35 | 25.06% |
| `poke_lvl1` | encrypt | encrypt scalar/mask derivation | 80349.91 | 0.13% |
| `poke_lvl1` | encrypt | encrypt bounded biscalar | 16238701.12 | 25.82% |
| `poke_lvl1` | encrypt | encrypt hash finalize | 325320.62 | 0.52% |
| `poke_lvl1` | decrypt | theta_chain_strategy | 26089563.96 | 28.73% |
| `poke_lvl1` | decrypt | theta_eval_special_6calls | 5008555.42 | 5.51% |
| `poke_lvl1` | decrypt | torsion_basis_5 | 10106413.21 | 11.13% |
| `poke_lvl1` | decrypt | ec_dlog_weil_5 | 13415287.71 | 14.77% |
| `poke_lvl1` | decrypt | theta image bounded biscalar | 2547123.30 | 2.80% |
| `poke_lvl1` | decrypt | 2-torsion PmQ bounded biscalar | 2099901.77 | 2.31% |
| `poke_lvl1` | decrypt | scalar multiplication total | 19400686.70 | 21.36% |
| `poke_lvl1` | decrypt | delta_hash_finalize | 11749518.40 | 12.94% |
| `poke_lvl3` | keygen | represent_integer | 30841339.10 | 3.25% |
| `poke_lvl3` | keygen | endomorphism action on 3-basis | 98709574.40 | 10.40% |
| `poke_lvl3` | keygen | endomorphism action on 2-basis | 17590482.50 | 1.85% |
| `poke_lvl3` | keygen | 3_isog_chain | 40639722.30 | 4.28% |
| `poke_lvl3` | keygen | theta_chain_strategy | 98963126.70 | 10.43% |
| `poke_lvl3` | keygen | theta_eval_special_6calls | 18086420.30 | 1.91% |
| `poke_lvl3` | keygen | torsion_basis_35 | 39803436.60 | 4.19% |
| `poke_lvl3` | keygen | ec_dlog_weil_35 | 234092309.70 | 24.66% |
| `poke_lvl3` | keygen | theta image bounded biscalar | 49186868.40 | 5.18% |
| `poke_lvl3` | keygen | 2-torsion PmQ bounded biscalar | 7795290.00 | 0.82% |
| `poke_lvl3` | keygen | scalar multiplication total | 132805825.50 | 13.99% |
| `poke_lvl3` | keygen | lift_basis_23C | 11168202.70 | 1.18% |
| `poke_lvl3` | keygen | pubkey_PQxy_PQ3 scalar multiplication projections | 169123615.90 | 17.82% |
| `poke_lvl3` | encrypt | 3_isog_chain | 98433116.40 | 42.64% |
| `poke_lvl3` | encrypt | 2-torsion PmQ bounded biscalar | 16265918.50 | 7.05% |
| `poke_lvl3` | encrypt | scalar multiplication total | 54973972.60 | 23.81% |
| `poke_lvl3` | encrypt | encrypt scalar/mask derivation | 83729.20 | 0.04% |
| `poke_lvl3` | encrypt | encrypt bounded biscalar | 58958827.20 | 25.54% |
| `poke_lvl3` | encrypt | encrypt hash finalize | 2069012.50 | 0.90% |
| `poke_lvl3` | decrypt | theta_chain_strategy | 96217591.10 | 27.01% |
| `poke_lvl3` | decrypt | theta_eval_special_6calls | 16485802.90 | 4.63% |
| `poke_lvl3` | decrypt | torsion_basis_5 | 48141305.90 | 13.51% |
| `poke_lvl3` | decrypt | ec_dlog_weil_5 | 62855365.40 | 17.64% |
| `poke_lvl3` | decrypt | theta image bounded biscalar | 9565356.30 | 2.68% |
| `poke_lvl3` | decrypt | 2-torsion PmQ bounded biscalar | 7721162.10 | 2.17% |
| `poke_lvl3` | decrypt | scalar multiplication total | 69528673.00 | 19.52% |
| `poke_lvl3` | decrypt | delta_hash_finalize | 43733336.10 | 12.28% |
| `poke_lvl5` | keygen | represent_integer | 52733292.00 | 2.70% |
| `poke_lvl5` | keygen | endomorphism action on 3-basis | 199959608.20 | 10.26% |
| `poke_lvl5` | keygen | endomorphism action on 2-basis | 34915729.40 | 1.79% |
| `poke_lvl5` | keygen | 3_isog_chain | 81846906.40 | 4.20% |
| `poke_lvl5` | keygen | theta_chain_strategy | 207468101.80 | 10.64% |
| `poke_lvl5` | keygen | theta_eval_special_6calls | 37434576.60 | 1.92% |
| `poke_lvl5` | keygen | torsion_basis_35 | 87463494.00 | 4.49% |
| `poke_lvl5` | keygen | ec_dlog_weil_35 | 506559395.00 | 25.98% |
| `poke_lvl5` | keygen | theta image bounded biscalar | 96938022.60 | 4.97% |
| `poke_lvl5` | keygen | 2-torsion PmQ bounded biscalar | 15737585.60 | 0.81% |
| `poke_lvl5` | keygen | scalar multiplication total | 268050345.80 | 13.75% |
| `poke_lvl5` | keygen | lift_basis_23C | 25374201.80 | 1.30% |
| `poke_lvl5` | keygen | pubkey_PQxy_PQ3 scalar multiplication projections | 334344444.20 | 17.15% |
| `poke_lvl5` | encrypt | 3_isog_chain | 195941657.40 | 42.07% |
| `poke_lvl5` | encrypt | 2-torsion PmQ bounded biscalar | 31466975.40 | 6.76% |
| `poke_lvl5` | encrypt | scalar multiplication total | 114039278.40 | 24.49% |
| `poke_lvl5` | encrypt | encrypt scalar/mask derivation | 99339.60 | 0.02% |
| `poke_lvl5` | encrypt | encrypt bounded biscalar | 120156893.00 | 25.80% |
| `poke_lvl5` | encrypt | encrypt hash finalize | 3947361.00 | 0.85% |
| `poke_lvl5` | decrypt | theta_chain_strategy | 204350797.40 | 28.80% |
| `poke_lvl5` | decrypt | theta_eval_special_6calls | 38637518.20 | 5.44% |
| `poke_lvl5` | decrypt | torsion_basis_5 | 77692677.80 | 10.95% |
| `poke_lvl5` | decrypt | ec_dlog_weil_5 | 131464859.40 | 18.53% |
| `poke_lvl5` | decrypt | theta image bounded biscalar | 20338708.20 | 2.87% |
| `poke_lvl5` | decrypt | 2-torsion PmQ bounded biscalar | 15087498.20 | 2.13% |
| `poke_lvl5` | decrypt | scalar multiplication total | 134843946.20 | 19.00% |
| `poke_lvl5` | decrypt | delta_hash_finalize | 83423459.20 | 11.76% |

### Scalar and Bounded-Biscalar Attribution

This table makes the scalar/biscalar split explicit. `ordinary scalar total` is `scalar_mul_ibz_ec_mul + scalar_mul_digit_xmul`. The site-biscalar column is the protocol-site bucket: theta-image biscalar in keygen/decrypt and encrypt mask/kernel biscalar in encrypt. `bounded xDBLMUL primitive overlap` is the lower-level bounded-double-scalar primitive timer across its callers, including contributions from basis-action stages where applicable; it overlaps with the primary rows and is not additive.

| variant | op | ordinary scalar total | public-key scalar multiplication projections | site bounded biscalar | 2-torsion PmQ biscalar | bounded xDBLMUL primitive overlap |
|---|---|---:|---:|---:|---:|---:|
| `poke_lvl1` | keygen | 36001056.08 | 47586789.37 | 13394622.76 | 2101450.54 | 19674038.02 |
| `poke_lvl1` | encrypt | 15759413.35 | - | 16238701.12 | 4269822.50 | 18985234.65 |
| `poke_lvl1` | decrypt | 19400686.70 | - | 2547123.30 | 2099901.77 | 4017902.26 |
| `poke_lvl3` | keygen | 132805825.50 | 169123615.90 | 49186868.40 | 7795290.00 | 70765024.50 |
| `poke_lvl3` | encrypt | 54973972.60 | - | 58958827.20 | 16265918.50 | 66744484.90 |
| `poke_lvl3` | decrypt | 69528673.00 | - | 9565356.30 | 7721162.10 | 13286538.60 |
| `poke_lvl5` | keygen | 268050345.80 | 334344444.20 | 96938022.60 | 15737585.60 | 140453972.80 |
| `poke_lvl5` | encrypt | 114039278.40 | - | 120156893.00 | 31466975.40 | 133732822.60 |
| `poke_lvl5` | decrypt | 134843946.20 | - | 20338708.20 | 15087498.20 | 27704560.60 |

### Dlog and `(2,2)` Share

The theta row is the ref `(2,2)` isogeny boundary `theta_chain_strategy + 6 * theta_chain_eval_special_case`.

| variant | keygen+decrypt | keygen_dlog35 | decrypt_dlog5 | dlog pct | keygen theta | decrypt theta | theta pct | dlog/theta |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `poke_lvl1` | 355164793.75 | 61906554.52 | 13415287.71 | 21.21% | 31308563.02 | 31098119.38 | 17.57% | 1.21x |
| `poke_lvl3` | 1305518867.10 | 234092309.70 | 62855365.40 | 22.75% | 117049547.00 | 112703394.00 | 17.60% | 1.29x |
| `poke_lvl5` | 2659089530.00 | 506559395.00 | 131464859.40 | 23.99% | 244902678.40 | 242988315.60 | 18.35% | 1.31x |

### Dlog Internal Overlap

Each `ec_dlog_weil_*` call computes 5 `weil_odd` pairings; those contain 10 monodromy calls and 10 scalar biextension ladder calls. The final scalar extraction is 4 `fp2_dlog_5e` or 4 `fp2_dlog_35` calls.

| variant | op | dlog routine | dlog total | lift_basis | difference points | 5 weil_odd | 10 monodromy | 10 biext ladders | ratio/inv | fp2_dlog |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `poke_lvl1` | keygen | `ec_dlog_weil_35` | 61906554.52 | 1917162.78 | 112328.15 | 38864394.15 | 36119505.09 | 34435229.05 | 2626999.12 | 20850661.57 |
| `poke_lvl1` | decrypt | `ec_dlog_weil_5` | 13415287.71 | 1937388.04 | 123422.41 | 9099680.71 | 6493969.21 | 4839523.90 | 2435388.99 | 2087922.78 |
| `poke_lvl3` | keygen | `ec_dlog_weil_35` | 234092309.70 | 10639647.10 | 266604.20 | 142144784.50 | 128168572.20 | 119154791.40 | 13677188.50 | 80103283.80 |
| `poke_lvl3` | decrypt | `ec_dlog_weil_5` | 62855365.40 | 11917416.60 | 283362.20 | 40068412.00 | 25622745.30 | 16927094.00 | 13371389.90 | 9535094.10 |
| `poke_lvl5` | keygen | `ec_dlog_weil_35` | 506559395.00 | 23759614.00 | 540785.60 | 304634763.40 | 274215022.20 | 255171944.00 | 28893652.20 | 175817575.20 |
| `poke_lvl5` | decrypt | `ec_dlog_weil_5` | 131464859.40 | 24680984.20 | 441888.00 | 83641014.60 | 53487399.60 | 35002530.20 | 28281595.60 | 20019943.40 |

### EC Wrapper Overlap

These rows attribute protocol work to common EC wrappers. They overlap with primary buckets such as endomorphism action, public-key scalar multiplication projections, ordinary scalar multiplication, dlog setup, theta-image biscalar multiplication, encryption bounded-biscalar work, and 2-torsion PmQ biscalar multiplication. In this ref POKE keygen/encrypt/decrypt path, the active double-scalar primitive is bounded xDBLMUL; unbounded `ec_biscalar_mul` and `ec_ladder3pt` did not register nonzero protocol-profile time. Treat this as primitive attribution, not extra time to add to the primary buckets.

| variant | op | bounded xDBLMUL via biscalar | lift_basis wrapper | xMUL wrapper |
|---|---|---:|---:|---:|
| `poke_lvl1` | keygen | 19674038.02 | 8935401.01 | 83530438.21 |
| `poke_lvl1` | encrypt | 18985234.65 | - | - |
| `poke_lvl1` | decrypt | 4017902.26 | 3902774.12 | 11551714.01 |
| `poke_lvl3` | keygen | 70765024.50 | 48737098.10 | 301878662.00 |
| `poke_lvl3` | encrypt | 66744484.90 | - | - |
| `poke_lvl3` | decrypt | 13286538.60 | 22939339.20 | 41509153.50 |
| `poke_lvl5` | keygen | 140453972.80 | 107129231.60 | 602319071.20 |
| `poke_lvl5` | encrypt | 133732822.60 | - | - |
| `poke_lvl5` | decrypt | 27704560.60 | 48381366.60 | 81788719.40 |
