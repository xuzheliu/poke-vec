# POKE Benchmark Results

| item | value |
|---|---|
| units | cycles |
| refreshed | 2026-07-11 |
| refresh scope | Layer 1 field, Layer 2 EC, Layer 2.5 HD, Layer 3 protocol, and profiling rerun |
| finite-field RADIX-52 build | `build-r52p431` |
| finite-field RADIX-51 / upper-layer build | `build-opt` |
| scalar/ref protocol build | `build` |
| pinned core | `taskset -c 7`; the current cpuset is `0-7`, so core 8 is invalid in this environment |

## Layer 1: Finite Field Vector Kernels

| backend | command | sample rule |
|---|---|---|
| RADIX-64 ref `fp` baseline | `taskset -c 7 ./build/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp_interfaces 100000 20` | scalar rows only |
| RADIX-64 ref `fp2` baseline | `taskset -c 7 ./build/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_interfaces 100000 32` | scalar rows only |
| RADIX-51 `fp`/`fp2` | `taskset -c 7 ./build-opt/src/gf/ref-poke_lvl1/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_51_vec 100000` | single 100000-loop run, cycles/call |
| RADIX-52 `fp` | `taskset -c 7 ./build-r52p431/src/gf/r52p431/ref-poke_lvl1/test/poke_bench_gf__fp_interfaces 100000 20` | benchmark median |
| RADIX-52 `fp2` | `taskset -c 7 ./build-r52p431/src/gf/r52p431/ref-poke_lvl1/test/poke_bench_gf__fp2_interfaces 100000 32` | benchmark median |

| field | ref op | interface shape | lanes | ref per op | RADIX-51 call | RADIX-51 per elem | speedup vs ref | RADIX-52 call | RADIX-52 per elem | speedup vs ref |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `fp` | `fp_mul` | `fp8` | 8 | 207.49 | 187.59 | 23.45 | 8.85x | 294.07 | 36.76 | 5.64x |
| `fp` | `fp_frommont` | `fp8_rdc` | 8 | 127.68 | 122.55 | 15.32 | 8.33x | 213.61 | 26.70 | 4.78x |
| `fp` | `fp_mul` | `fp4` | 4 | 207.49 | 308.35 | 77.09 | 2.69x | 321.86 | 80.47 | 2.58x |
| `fp` | `fp_frommont` | `fp4_rdc` | 4 | 127.68 | 116.86 | 29.22 | 4.37x | 209.22 | 52.30 | 2.44x |
| `fp2` | `fp2_mul` | `8x1x1w` | 8 | 759.01 | 605.29 | 75.66 | 10.03x | 797.56 | 99.69 | 7.61x |
| `fp2` | `fp2_mul` | `8x1x1w_2rdc` | 8 | 759.01 | 1139.28 | 142.41 | 5.33x | 1283.84 | 160.48 | 4.73x |
| `fp2` | `fp2_sqr` | `8x1x1w` | 8 | 516.59 | 481.72 | 60.22 | 8.58x | 688.86 | 86.11 | 6.00x |
| `fp2` | `fp2_mul` | `4x2x1w` | 4 | 759.01 | 397.09 | 99.27 | 7.65x | 424.75 | 106.19 | 7.15x |
| `fp2` | `fp2_mul` | `4x2x1w_1rdc` | 4 | 759.01 | 736.68 | 184.17 | 4.12x | 778.39 | 194.60 | 3.90x |
| `fp2` | `fp2_sqr` | `4x2x1w` | 4 | 516.59 | 332.35 | 83.09 | 6.22x | 429.41 | 107.35 | 4.81x |
| `fp2` | `fp2_mul` | `2x2x2w` | 2 | 759.01 | 540.32 | 270.16 | 2.81x | 545.78 | 272.89 | 2.78x |
| `fp2` | `fp2_sqr` | `2x2x2w` | 2 | 516.59 | 499.86 | 249.93 | 2.07x | 539.06 | 269.53 | 1.92x |

## Layer 2: EC Vector Interfaces (RADIX-51)

| benchmark | command |
|---|---|
| cubical ladder | `taskset -c 7 ./build-opt/src/ec/r51p431/test/curve-bench_poke_lvl1 --case cubical 30 50` |
| 3-isogeny chain | `taskset -c 7 ./build-opt/src/ec/r51p431/test/curve-bench_poke_lvl1 --case vec3isog 30 50` |
| xMUL | `taskset -c 7 ./build-opt/src/ec/r51p431/test/curve-bench_poke_lvl1 --case xmul 20 10` |
| ladder3pt | `taskset -c 7 ./build-opt/src/ec/r51p431/test/curve-bench_poke_lvl1 --case ladder3pt 20 10` |
| xDBLMUL | `taskset -c 7 ./build-opt/src/ec/r51p431/test/curve-bench_poke_lvl1 --case xdbmul 20 10` |

### Cubical Ladder

Rows below use the median of three pinned runs of the listed command. Each run reports the median over 30 outer buckets with 50 inner repetitions.

| path | batch shape | batch median | per ladder | per ladder bit | speedup |
|---|---|---:|---:|---:|---:|
| `ref_biext_2x` | 5 Weil pairs / 10 ladders | 33673443.88 | 3367344.39 | 11262.02 | 1.000x |
| `cladder2x` (`2x4x1x1w`) | 5 Weil pairs / 10 ladders | 4775041.90 | 477504.19 | 1597.00 | 7.052x |
| `cladder2x_fused` (`2x4x1x1w`) | 5 Weil pairs / 10 ladders | 4879768.44 | 487976.84 | 1632.03 | 6.901x |
| `cladder2x_direct` (`2x1x4x1w`) | 5 Weil pairs / 10 ladders | 8696706.54 | 869670.65 | 2908.60 | 3.872x |
| `ref_biext_4x` | 2 Weil pairs / 4 ladders | 13522111.46 | 3380527.87 | 11306.11 | 1.000x |
| `cladder4x` (`4x1x2x1w`) | 2 Weil pairs / 4 ladders | 1691725.80 | 422931.45 | 1414.49 | 7.993x |
| `ref_biext_8x` | 4 Weil pairs / 8 ladders | 26871462.12 | 3358932.77 | 11233.89 | 1.000x |
| `cladder8x` (`8x1x1x1w`) | 4 Weil pairs / 8 ladders | 2662174.42 | 332771.80 | 1112.95 | 10.094x |

### 3-Isogeny Chain

The benchmark fixture evaluates a full `3^e` chain with six points and includes
per-iteration input copies so every call starts from the same input.

| interface | eval points | median total | average total | median/point | average/point | speedup vs `ec_eval_three` |
|---|---:|---:|---:|---:|---:|---:|
| `ec_eval_three` | 6 | 12511452.88 | 12502663.38 | 2085242.15 | 2083777.23 | 1.000x |
| `vec_3isog` | 6 | 50752668.52 | 50684866.08 | 8458778.09 | 8447477.68 | 0.247x |
| `vec_3isog_strategy` | 6 | 3036735.74 | 3041514.43 | 506122.62 | 506919.07 | 4.120x |

### xMUL

| interface | logical points/call | median total | average total | median/point | average/point | speedup vs scalar 1x |
|---|---:|---:|---:|---:|---:|---:|
| `scalar_xMULv2_1x` | 1 | 1124344.00 | 1112565.33 | 1124344.00 | 1112565.33 | 1.00x |
| `xMUL_2x4x1x1w` | 2 | 263279.20 | 269847.53 | 131639.60 | 134923.76 | 8.54x |
| `xMUL_4x2x1x1w` | 4 | 517318.80 | 551138.89 | 129329.70 | 137784.72 | 8.69x |
| `xMUL_8x1x1x1w` | 8 | 944722.30 | 937869.54 | 118090.29 | 117233.69 | 9.52x |
| `xMULv3_4x2x1x1w+succ` | 4 | 547864.80 | 580999.77 | 136966.20 | 145249.94 | 8.21x |

### Three-Point Ladder

| interface | logical outputs/call | median total | average total | median/output | average/output | speedup vs scalar 1x |
|---|---:|---:|---:|---:|---:|---:|
| `ec_ladder3pt_1x` | 1 | 3670104.60 | 3627859.98 | 3670104.60 | 3627859.98 | 1.00x |
| `ec_ladder3pt_2calls` | 2 | 7169725.50 | 7220311.33 | 3584862.75 | 3610155.67 | 1.02x |
| `ladder3pt_2x4x1x1w` | 2 | 900884.80 | 951508.60 | 450442.40 | 475754.30 | 8.15x |

### xDBLMUL

| interface | logical outputs/call | median total | average total | median/output | average/output | speedup vs scalar 1x |
|---|---:|---:|---:|---:|---:|---:|
| `scalar_xDBLMUL_1x` | 1 | 1586262.40 | 1603194.94 | 1586262.40 | 1603194.94 | 1.00x |
| `scalar_xDBLMUL_2x` | 2 | 3033961.80 | 3080194.69 | 1516980.90 | 1540097.34 | 1.05x |
| `xDBLMUL_1x_4x2x1w` | 1 | 340529.40 | 345036.59 | 340529.40 | 345036.59 | 4.66x |
| `xDBLMUL_1x4x2x1w` | 1 | 244875.80 | 262086.56 | 244875.80 | 262086.56 | 6.48x |
| `xDBLMUL_2x_4x2x1w` | 2 | 688214.20 | 709303.25 | 344107.10 | 354651.62 | 4.61x |
| `xDBLMUL_2x4x1x1w` | 2 | 409944.00 | 429445.41 | 204972.00 | 214722.70 | 7.74x |
| `xDBLMUL_4x_active1` | 1 | 939485.20 | 955859.22 | 939485.20 | 955859.22 | 1.69x |
| `xDBLMUL_4x_active2` | 2 | 923426.30 | 935776.60 | 461713.15 | 467888.30 | 3.44x |
| `xDBLMUL_4x` | 4 | 874927.20 | 905854.83 | 218731.80 | 226463.71 | 7.25x |
| `xDBLMUL_8x1x1x1w` (`vec_biscalar_8x1w`) | 8 | 1461156.80 | 1514279.08 | 182644.60 | 189284.89 | 8.69x |

## Layer 2.5: HD `(2,2)` Chain (RADIX-51)

| benchmark | command |
|---|---|
| theta-chain core | `taskset -c 7 ./build-opt/src/hd/r51p431/hd-bench_poke_lvl1 --case theta-chain-core 400 20` |
| theta-chain same-input | `taskset -c 7 ./build-opt/src/hd/r51p431/hd-bench_poke_lvl1 --case theta-chain-same-input 400 20` |

Five Release runs pinned to core 7 were collected for each row; the values
below are the median samples.

### Theta-Chain Core

This row times only packed `theta_chain_compute1x`; its inputs are already
prepared, so it is not compared to the scalar path.

| path | cycles/op |
|---|---:|
| vector `theta_chain_compute1x` | 3355586.20 |

### Theta-Chain Same-Input Boundary

Both paths start from the same curve, kernel, strategy, and six mathematical
evaluation inputs. The vector row includes vector-only conversion, packing,
normalization/recovery, `theta_chain_compute1x`, and production writeback;
common fixture construction is outside both timers.

| path | cycles/op | speedup vs ref |
|---|---:|---:|
| ref `strategy + 6 eval` | 28070860.30 | 1.00x |
| vector prepare + compute + writeback | 4470857.85 | 6.28x |

## Layer 3: POKE Protocol

| variant | ref command | vector command | loops | sample rule |
|---|---|---|---:|---|
| `poke_lvl1` | `taskset -c 7 ./build/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1` | `taskset -c 7 ./build-opt/src/poke/r51p431/test/poke-test_poke_lvl1` | 1000 | single run, source-default loops, binary-reported per-iteration median |
| `poke_lvl3` | `taskset -c 7 ./build/src/poke/ref/poke_lvl3/test/poke-test_poke_lvl3` | `taskset -c 7 ./build-opt/src/poke/r51p648/test/poke-test_poke_lvl3` | 200 | single run, source-default loops, binary-reported per-iteration median |
| `poke_lvl5` | `taskset -c 7 ./build/src/poke/ref/poke_lvl5/test/poke-test_poke_lvl5` | `taskset -c 7 ./build-opt/src/poke/r51p863/test/poke-test_poke_lvl5` | 100 | single run, source-default loops, binary-reported per-iteration median |

| variant | operation | scalar/ref cycles/op | vector backend | vector cycles/op | speedup vs scalar/ref |
|---|---|---:|---|---:|---:|
| `poke_lvl1` | keygen | 246301314.00 | `r51p431` | 48822287.00 | 5.05x |
| `poke_lvl1` | encrypt | 58747221.00 | `r51p431` | 8510880.50 | 6.90x |
| `poke_lvl1` | decrypt | 86165163.50 | `r51p431` | 18060507.00 | 4.77x |
| `poke_lvl1` | keygen+encrypt+decrypt | 392980932.50 | `r51p431` | 76800337.50 | 5.12x |
| `poke_lvl3` | keygen | 902283151.50 | `r51p648` | 168103706.00 | 5.37x |
| `poke_lvl3` | encrypt | 213244695.00 | `r51p648` | 37631001.00 | 5.67x |
| `poke_lvl3` | decrypt | 327038602.00 | `r51p648` | 64548355.50 | 5.07x |
| `poke_lvl3` | keygen+encrypt+decrypt | 1451606802.00 | `r51p648` | 273414973.00 | 5.31x |
| `poke_lvl5` | keygen | 1974742748.50 | `r51p863` | 455731036.50 | 4.33x |
| `poke_lvl5` | encrypt | 465817221.50 | `r51p863` | 95201097.50 | 4.89x |
| `poke_lvl5` | decrypt | 713787897.00 | `r51p863` | 157602948.00 | 4.53x |
| `poke_lvl5` | keygen+encrypt+decrypt | 3154742596.00 | `r51p863` | 711468433.00 | 4.43x |

## R51 lvl1 Vector Implementation Profiling

This is a profiling-only executable built from `src/poke/r51p431/pokex/poke_profiling.c`; it does not replace the normal `r51p431` POKE library. The executable compiles the same lvl1/r51 protocol source into an isolated profiling implementation and uses linker wrapping for scalar/ref helpers and vector primitives.

| item | value |
|---|---|
| build | `build-opt` |
| configure | `cmake -S . -B build-opt -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=opt -DPOKE_ACTIVE_VARIANTS='poke_lvl1;poke_lvl3;poke_lvl5' -DPOKE_OPT_LVL1_BACKEND=r51p431` |
| profiling target | `poke-r51-profile_poke_lvl1` |
| command | `taskset -c 7 ./build-opt/src/poke/r51p431/test/poke-r51-profile_poke_lvl1 100` |
| aggregation | one sample per protocol operation per round; select the 50th ordered real round by combined `keygen + encrypt + decrypt` cycles and report every value from that round |
| selected round | original sample 84/100; combined runtime 81657208 cycles |
| note | rows time only disjoint interfaces called directly by the protocol source; internal helper stages are not measured separately |

### Phase Totals

| operation | representative cycles/op | full protocol share |
|---|---:|---:|
| keygen | 49584415.00 | 60.72% |
| encrypt | 8478635.00 | 10.38% |
| decrypt | 23594158.00 | 28.89% |
| keygen+encrypt+decrypt | 81657208.00 | 100.00% |

### Level-1 R51 Optimized Protocol Profile

All cycle counts and shares below come from the same selected lower-median
protocol round. Each share uses the corresponding selected operation total,
and each covered subtotal is the exact sum of that operation's displayed
disjoint categories. `scalar multiplication` includes the encryption
kernel-generation call. Normalization, lifting, caller-side RADIX conversion,
point assembly, hash-buffer preparation, and profiler bookkeeping remain in
`Other/uninstrumented` because their REF and R51 implementations do not expose
stable, semantically matched protocol-level boundaries. The profiler rejects
any sample whose covered categories exceed its operation total; consequently,
`Covered subtotal + Other/uninstrumented` equals the operation total exactly.

| phase | category | representative cycles/op | share |
|---|---|---:|---:|
| **KeyGen** | big-integer scalar/mask derivation | 105564.00 | 0.21% |
|  | integer representation | 8453138.00 | 17.05% |
|  | 3-isogeny chain | 2560706.00 | 5.16% |
|  | (2,2)-isogeny chain | 4145914.00 | 8.36% |
|  | torsion-basis generation | 13217996.00 | 26.66% |
|  | Weil-pairing discrete logarithms | 8609162.00 | 17.36% |
|  | double-scalar multiplication | 4401160.00 | 8.88% |
|  | scalar multiplication | 5570349.00 | 11.23% |
|  | integer modular inversion | 25042.00 | 0.05% |
|  | *Covered subtotal* | 47089031.00 | 94.97% |
|  | *Other/uninstrumented* | 2495384.00 | 5.03% |
| **Encrypt** | big-integer scalar/mask derivation | 53542.00 | 0.63% |
|  | 3-isogeny chain | 5657477.00 | 66.73% |
|  | double-scalar multiplication | 1416640.00 | 16.71% |
|  | scalar multiplication, including ladder3pt | 1005822.00 | 11.86% |
|  | integer modular inversion | 6612.00 | 0.08% |
|  | hash/XOF | 10032.00 | 0.12% |
|  | *Covered subtotal* | 8150125.00 | 96.13% |
|  | *Other/uninstrumented* | 328510.00 | 3.87% |
| **Decrypt** | big-integer scalar/mask derivation | 4750.00 | 0.02% |
|  | (2,2)-isogeny chain | 4317028.00 | 18.30% |
|  | torsion-basis generation | 14627944.00 | 62.00% |
|  | Weil-pairing discrete logarithms | 2136018.00 | 9.05% |
|  | double-scalar multiplication | 770222.00 | 3.26% |
|  | scalar multiplication | 1042644.00 | 4.42% |
|  | integer modular inversion | 16188.00 | 0.07% |
|  | hash/XOF | 7144.00 | 0.03% |
|  | *Covered subtotal* | 22921938.00 | 97.15% |
|  | *Other/uninstrumented* | 672220.00 | 2.85% |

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
| sample rule | one pinned run with 100 complete protocol rounds; for each operation independently, select the 50th ordered real sample by that operation's total cycles and report its total and categories from that sample |
| selected keygen sample | original sample 63/100; 255450650 cycles |
| selected encrypt sample | original sample 26/100; 62174460 cycles |
| selected decrypt sample | original sample 37/100; 91521480 cycles |
| aggregate rule | arithmetic sum of the three independently selected operation totals; not one real protocol round |

### Level-1 Operation Totals

These values come from the three independently selected lower-median operation
samples recorded inside the standalone profiler. They exclude the outer
benchmark harness calls around each operation. The aggregate is the arithmetic
sum of those three representative operation totals, and each full-protocol
share uses that sum.

| operation | representative cycles/op | full protocol share |
|---|---:|---:|
| keygen | 255450650.00 | 62.43% |
| encrypt | 62174460.00 | 15.20% |
| decrypt | 91521480.00 | 22.37% |
| keygen+encrypt+decrypt | 409146590.00 | 100.00% |

### Level-1 Baseline Protocol Categories

The cycle counts and shares for each operation below come from that operation's
own selected lower-median sample. Each share uses the corresponding selected
operation total.
`scalar multiplication` combines every protocol-direct `ec_mul_ibz`, `ec_mul`,
and `xMUL` call, including the public-key `PQxy/PQ3` projections and the
decrypt delta multiplications. `double-scalar multiplication` combines the
two endomorphism basis actions and every protocol-direct bounded biscalar
call. `(2,2)-isogeny chain` combines `theta_chain_comput_strategy` and the six
`theta_chain_eval_special_case` calls.

Each category is disjoint within the selected sample. Normalization and lifting
remain in `Other/uninstrumented` because the REF and R51 implementations do not
expose stable, semantically matched protocol-level boundaries. The profiler
rejects any sample whose covered categories exceed its operation total;
`Covered subtotal + Other/uninstrumented` therefore equals the operation total
exactly.

| phase | category | representative cycles/op | share |
|---|---|---:|---:|
| **KeyGen** | integer representation | 7688084.00 | 3.01% |
|  | 3-isogeny chain | 11893372.00 | 4.66% |
|  | (2,2)-isogeny chain | 30904488.00 | 12.10% |
|  | torsion-basis generation | 10784324.00 | 4.22% |
|  | Weil-pairing discrete logarithms | 65905667.00 | 25.80% |
|  | double-scalar multiplication | 42121422.00 | 16.49% |
|  | scalar multiplication | 84138229.00 | 32.94% |
|  | integer modular inversion | 58786.00 | 0.02% |
|  | *Covered subtotal* | 253494372.00 | 99.23% |
|  | *Other/uninstrumented* | 1956278.00 | 0.77% |
| **Encrypt** | 3-isogeny chain | 25958446.00 | 41.75% |
|  | double-scalar multiplication | 19497268.00 | 31.36% |
|  | scalar multiplication | 16303254.00 | 26.22% |
|  | integer modular inversion | 6612.00 | 0.01% |
|  | hash/XOF | 8094.00 | 0.01% |
|  | *Covered subtotal* | 61773674.00 | 99.36% |
|  | *Other/uninstrumented* | 400786.00 | 0.64% |
| **Decrypt** | (2,2)-isogeny chain | 31393548.00 | 34.30% |
|  | torsion-basis generation | 9682742.00 | 10.58% |
|  | Weil-pairing discrete logarithms | 14241906.00 | 15.56% |
|  | double-scalar multiplication | 4142304.00 | 4.53% |
|  | scalar multiplication | 31651834.00 | 34.58% |
|  | integer modular inversion | 14706.00 | 0.02% |
|  | hash/XOF | 6954.00 | 0.01% |
|  | *Covered subtotal* | 91133994.00 | 99.58% |
|  | *Other/uninstrumented* | 387486.00 | 0.42% |
