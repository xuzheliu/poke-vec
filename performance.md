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
| aggregation | one sample per protocol operation per round; cycle columns are medians of 100 samples and shares are medians of 100 paired per-sample ratios |
| note | main-table rows time disjoint protocol-direct helpers; nested calls are suppressed by measured-stage depth |

### Phase Totals

| operation | median cycles/op | full protocol share |
|---|---:|---:|
| keygen | 51043985.50 | 64.48% |
| encrypt | 9083100.00 | 11.60% |
| decrypt | 19621347.00 | 23.14% |
| keygen+encrypt+decrypt | 81836421.50 | 100.00% |

### Level-1 R51 Optimized Protocol Profile

Each share is formed inside its sample against the corresponding operation
total and then reduced to a median. Category share medians are therefore not
generally additive. The covered subtotal is also formed and divided inside
each sample before reduction. `scalar multiplication` includes the encryption
`ladder3pt_2x4x1x1w` kernel-generation call. RADIX conversion, point assembly,
theta packing/writeback, hash-buffer preparation, and profiler bookkeeping
remain in `Other/uninstrumented`.

| phase | category | median cycles/op | share |
|---|---|---:|---:|
| **KeyGen** | big-integer scalar/mask derivation | 140429.00 | 0.28% |
|  | integer representation | 13265553.00 | 23.68% |
|  | 3-isogeny chain | 2661197.00 | 5.28% |
|  | (2,2)-isogeny chain | 3193557.00 | 6.57% |
|  | torsion-basis generation | 9926606.00 | 19.31% |
|  | Weil-pairing discrete logarithms | 7804060.00 | 15.17% |
|  | double-scalar multiplication | 4561441.50 | 8.94% |
|  | scalar multiplication | 3926178.00 | 8.05% |
|  | lift-basis computation | 2554987.00 | 5.15% |
|  | point normalization/inversion | 710942.00 | 1.44% |
|  | integer modular inversion | 30381.00 | 0.06% |
|  | *Covered subtotal* | 50187304.00 | 99.39% |
|  | *Other/uninstrumented median* | 305615.00 | 0.61% |
| **Encrypt** | big-integer scalar/mask derivation | 47044.00 | 0.52% |
|  | 3-isogeny chain | 5572016.00 | 65.52% |
|  | double-scalar multiplication | 1529310.00 | 17.69% |
|  | scalar multiplication, including ladder3pt | 1016120.00 | 12.00% |
|  | point normalization/inversion | 282587.00 | 3.31% |
|  | integer modular inversion | 5966.00 | 0.06% |
|  | hash/XOF | 10013.00 | 0.10% |
|  | *Covered subtotal* | 9022206.00 | 99.46% |
|  | *Other/uninstrumented median* | 47975.00 | 0.54% |
| **Decrypt** | big-integer scalar/mask derivation | 4788.00 | 0.02% |
|  | (2,2)-isogeny chain | 3294771.00 | 19.22% |
|  | torsion-basis generation | 9418662.00 | 49.45% |
|  | Weil-pairing discrete logarithms | 2100982.00 | 11.78% |
|  | double-scalar multiplication | 460959.00 | 2.55% |
|  | scalar multiplication | 854278.00 | 4.73% |
|  | lift-basis computation | 744401.00 | 4.28% |
|  | point normalization/inversion | 806265.00 | 4.73% |
|  | integer modular inversion | 16302.00 | 0.09% |
|  | hash/XOF | 7505.00 | 0.04% |
|  | *Covered subtotal* | 19504364.00 | 99.42% |
|  | *Other/uninstrumented median* | 107806.00 | 0.58% |

### Level-1 R51 EC Weil-DLog Internal Profile

This nested table is separate from the additive baseline table. The ten logical
biextension ladders combine the protocol's packed 8-way ladder and packed 2-way
ladder calls. The remaining lift, difference-point, pairing assembly, and
finite-field discrete-log work lives in the same EC object, so the portion that
cannot be isolated by the standalone link wrappers is reported as an explicit
residual rather than adding profiling hooks to production EC code.

| phase | component | median cycles/op |
|---|---|---:|
| **KeyGen** | `ec_dlog_weil_35_pairing_parallel_51` total | 7804060.00 |
|  | lift-basis sqrt/inversion helpers | 855437.00 |
|  | input normalization/inversion | 150062.00 |
|  | 10 biextension ladders | 3598572.00 |
|  | ratio/inversion | 115159.00 |
|  | other DLog work, including finite-field dlog | 2416667.00 |
| **Decrypt** | `ec_dlog_weil_5_pairing_parallel_51` total | 2100982.00 |
|  | lift-basis sqrt/inversion helpers | 855798.00 |
|  | input normalization/inversion | 150442.00 |
|  | 10 biextension ladders | 501448.00 |
|  | ratio/inversion | 106742.00 |
|  | other DLog work, including finite-field dlog | 436050.00 |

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
| sample rule | one pinned run; 100 complete samples per operation; cycle columns are medians and shares are medians of paired per-sample ratios |

### Level-1 Operation Totals

These are the medians recorded inside the standalone profiler. They exclude
the outer benchmark harness calls around each operation.

| operation | median cycles/op | full protocol share |
|---|---:|---:|
| keygen | 253810075.00 | 62.93% |
| encrypt | 61094121.50 | 15.06% |
| decrypt | 87536685.50 | 21.65% |
| keygen+encrypt+decrypt | 405321186.00 | 100.00% |

### Level-1 Baseline Protocol Categories

Each share is formed inside its sample against the corresponding operation
total and then reduced to a median.
`scalar multiplication` combines every protocol-direct `ec_mul_ibz`, `ec_mul`,
and `xMUL` call, including the public-key `PQxy/PQ3` projections and the
decrypt delta multiplications. `double-scalar multiplication` combines the
two endomorphism basis actions and every protocol-direct bounded biscalar
call. `(2,2)-isogeny chain` combines `theta_chain_comput_strategy` and the six
`theta_chain_eval_special_case` calls.

Each category is disjoint within an individual sample. Category cycle and
share medians are not generally additive. `Covered subtotal` is computed by
first summing the covered categories and dividing by the operation total
inside each sample, then taking the respective medians.

| phase | category | median cycles/op | share |
|---|---|---:|---:|
| **KeyGen** | integer representation | 10699224.00 | 4.34% |
|  | 3-isogeny chain | 10299691.00 | 4.05% |
|  | (2,2)-isogeny chain | 29569074.00 | 11.44% |
|  | torsion-basis generation | 9562984.00 | 3.81% |
|  | Weil-pairing discrete logarithms | 60473580.00 | 23.79% |
|  | double-scalar multiplication | 44587698.00 | 17.59% |
|  | scalar multiplication | 81205108.00 | 32.36% |
|  | lift-basis computation | 1746518.00 | 0.70% |
|  | integer modular inversion | 46303.00 | 0.02% |
|  | *Covered subtotal* | 253596325.00 | 99.93% |
|  | *Other/uninstrumented median* | 180120.00 | 0.07% |
| **Encrypt** | 3-isogeny chain | 25066598.50 | 41.25% |
|  | double-scalar multiplication | 20133732.00 | 33.14% |
|  | scalar multiplication | 15255215.00 | 25.08% |
|  | point normalization/inversion | 280250.00 | 0.46% |
|  | integer modular inversion | 7030.00 | 0.01% |
|  | hash/XOF | 12160.00 | 0.02% |
|  | *Covered subtotal* | 60988329.50 | 99.86% |
|  | *Other/uninstrumented median* | 89870.00 | 0.14% |
| **Decrypt** | (2,2)-isogeny chain | 29413385.50 | 33.00% |
|  | torsion-basis generation | 9501122.00 | 10.53% |
|  | Weil-pairing discrete logarithms | 13041465.50 | 14.76% |
|  | double-scalar multiplication | 4223076.50 | 4.93% |
|  | scalar multiplication | 30463299.00 | 34.56% |
|  | point normalization/inversion | 281580.00 | 0.33% |
|  | integer modular inversion | 21622.00 | 0.02% |
|  | hash/XOF | 11533.00 | 0.01% |
|  | *Covered subtotal* | 87510237.50 | 99.97% |
|  | *Other/uninstrumented median* | 29127.00 | 0.03% |

### Level-1 EC Weil-DLog Internal Profile

This is a separate nested profile of the two protocol-direct
`ec_dlog_weil_*` calls. It is not part of the additive baseline-category
table above. Each call computes five `weil_odd` pairings containing ten
monodromy calls and ten scalar biextension ladders; final scalar extraction is
four finite-field discrete-log calls.

| phase | component | median cycles/op |
|---|---|---:|
| **KeyGen** | `ec_dlog_weil_35` total | 60473580.00 |
|  | lift basis | 1747088.00 |
|  | difference points | 96292.00 |
|  | 5 Weil pairings | 38300932.00 |
|  | 10 monodromy calls | 35742318.50 |
|  | 10 biextension ladders | 33962018.50 |
|  | ratio/inversion | 2202651.00 |
|  | finite-field dlog | 20320701.00 |
| **Decrypt** | `ec_dlog_weil_5` total | 13041465.50 |
|  | lift basis | 1749235.00 |
|  | difference points | 96482.00 |
|  | 5 Weil pairings | 8916791.50 |
|  | 10 monodromy calls | 6350805.50 |
|  | 10 biextension ladders | 4650685.50 |
|  | ratio/inversion | 2226800.00 |
|  | finite-field dlog | 1872089.00 |
