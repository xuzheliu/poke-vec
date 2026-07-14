# POKE Benchmark Results

| item | value |
|---|---|
| units | cycles |
| refreshed | 2026-07-14 |
| refresh scope | Layer 1 field, Layer 2 EC, Layer 2.5 HD, Layer 3 protocol, and scalar/ref profiling rerun |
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
| `fp` | `fp_mul` | `fp8` | 8 | 210.56 | 175.46 | 21.93 | 9.60x | 294.21 | 36.78 | 5.72x |
| `fp` | `fp_frommont` | `fp8_rdc` | 8 | 119.88 | 89.70 | 11.21 | 10.69x | 195.58 | 24.45 | 4.90x |
| `fp` | `fp_mul` | `fp4` | 4 | 210.56 | 286.79 | 71.70 | 2.94x | 320.16 | 80.04 | 2.63x |
| `fp` | `fp_frommont` | `fp4_rdc` | 4 | 119.88 | 106.49 | 26.62 | 4.50x | 208.75 | 52.19 | 2.30x |
| `fp2` | `fp2_mul` | `8x1x1w` | 8 | 766.96 | 548.79 | 68.60 | 11.18x | 801.72 | 100.21 | 7.65x |
| `fp2` | `fp2_mul` | `8x1x1w_2rdc` | 8 | 766.96 | 1054.09 | 131.76 | 5.82x | 1292.98 | 161.62 | 4.75x |
| `fp2` | `fp2_sqr` | `8x1x1w` | 8 | 507.12 | 492.48 | 61.56 | 8.24x | 671.05 | 83.88 | 6.05x |
| `fp2` | `fp2_mul` | `4x2x1w` | 4 | 766.96 | 424.46 | 106.12 | 7.23x | 415.22 | 103.80 | 7.39x |
| `fp2` | `fp2_mul` | `4x2x1w_1rdc` | 4 | 766.96 | 711.79 | 177.95 | 4.31x | 763.65 | 190.91 | 4.02x |
| `fp2` | `fp2_sqr` | `4x2x1w` | 4 | 507.12 | 335.11 | 83.78 | 6.05x | 413.64 | 103.41 | 4.90x |
| `fp2` | `fp2_mul` | `2x2x2w` | 2 | 766.96 | 544.63 | 272.32 | 2.82x | 541.91 | 270.95 | 2.83x |
| `fp2` | `fp2_sqr` | `2x2x2w` | 2 | 507.12 | 493.66 | 246.83 | 2.05x | 531.63 | 265.82 | 1.91x |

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
| `ref_biext_2x` | 5 Weil pairs / 10 ladders | 34022112.02 | 3402211.20 | 11378.63 | 1.000x |
| `cladder2x` (`2x4x1x1w`) | 5 Weil pairs / 10 ladders | 4797927.88 | 479792.79 | 1604.66 | 7.091x |
| `cladder2x_fused` (`2x4x1x1w`) | 5 Weil pairs / 10 ladders | 4791408.70 | 479140.87 | 1602.48 | 7.101x |
| `cladder2x_direct` (`2x1x4x1w`) | 5 Weil pairs / 10 ladders | 8730278.08 | 873027.81 | 2919.83 | 3.897x |
| `ref_biext_4x` | 2 Weil pairs / 4 ladders | 13614308.14 | 3403577.04 | 11383.20 | 1.000x |
| `cladder4x` (`4x1x2x1w`) | 2 Weil pairs / 4 ladders | 1705213.52 | 426303.38 | 1425.76 | 7.984x |
| `ref_biext_8x` | 4 Weil pairs / 8 ladders | 26977241.20 | 3372155.15 | 11278.11 | 1.000x |
| `cladder8x` (`8x1x1x1w`) | 4 Weil pairs / 8 ladders | 2662760.32 | 332845.04 | 1113.19 | 10.131x |

### 3-Isogeny Chain

The benchmark fixture evaluates a full `3^e` chain with six points and includes
per-iteration input copies so every call starts from the same input.

| interface | eval points | median total | average total | median/point | average/point | speedup vs `ec_eval_three` |
|---|---:|---:|---:|---:|---:|---:|
| `ec_eval_three` | 6 | 12861625.06 | 12830993.38 | 2143604.18 | 2138498.90 | 1.000x |
| `vec_3isog` | 6 | 51525429.68 | 51505345.59 | 8587571.61 | 8584224.27 | 0.250x |
| `vec_3isog_strategy` | 6 | 3047569.60 | 3051781.07 | 507928.27 | 508630.18 | 4.220x |

### xMUL

| interface | logical points/call | median total | average total | median/point | average/point | speedup vs scalar 1x |
|---|---:|---:|---:|---:|---:|---:|
| `scalar_xMULv2_1x` | 1 | 1080218.40 | 1115529.71 | 1080218.40 | 1115529.71 | 1.00x |
| `xMUL_2x4x1x1w` | 2 | 253593.00 | 256443.38 | 126796.50 | 128221.69 | 8.52x |
| `xMUL_4x2x1x1w` | 4 | 522002.20 | 547279.80 | 130500.55 | 136819.95 | 8.28x |
| `xMUL_8x1x1x1w` | 8 | 959907.90 | 981645.43 | 119988.49 | 122705.68 | 9.00x |
| `xMULv3_4x2x1x1w+succ` | 4 | 566770.00 | 586337.18 | 141692.50 | 146584.29 | 7.62x |

### Three-Point Ladder

| interface | logical outputs/call | median total | average total | median/output | average/output | speedup vs scalar 1x |
|---|---:|---:|---:|---:|---:|---:|
| `ec_ladder3pt_1x` | 1 | 3559813.40 | 3577270.00 | 3559813.40 | 3577270.00 | 1.00x |
| `ec_ladder3pt_2calls` | 2 | 7179887.20 | 7192421.31 | 3589943.60 | 3596210.65 | 0.99x |
| `ladder3pt_2x4x1x1w` | 2 | 976022.90 | 984204.96 | 488011.45 | 492102.48 | 7.29x |

### xDBLMUL

| interface | logical outputs/call | median total | average total | median/output | average/output | speedup vs scalar 1x |
|---|---:|---:|---:|---:|---:|---:|
| `scalar_xDBLMUL_1x` | 1 | 1526501.30 | 1586089.98 | 1526501.30 | 1586089.98 | 1.00x |
| `scalar_xDBLMUL_2x` | 2 | 3125883.80 | 3153677.76 | 1562941.90 | 1576838.88 | 0.98x |
| `xDBLMUL_1x_4x2x1w` | 1 | 345997.60 | 363775.11 | 345997.60 | 363775.11 | 4.41x |
| `xDBLMUL_1x4x2x1w` | 1 | 240775.60 | 264075.71 | 240775.60 | 264075.71 | 6.34x |
| `xDBLMUL_2x_4x2x1w` | 2 | 663040.50 | 692949.57 | 331520.25 | 346474.78 | 4.60x |
| `xDBLMUL_2x4x1x1w` | 2 | 411737.60 | 428915.28 | 205868.80 | 214457.64 | 7.42x |
| `xDBLMUL_4x_active1` | 1 | 889542.00 | 916602.78 | 889542.00 | 916602.78 | 1.72x |
| `xDBLMUL_4x_active2` | 2 | 924093.60 | 910436.87 | 462046.80 | 455218.43 | 3.30x |
| `xDBLMUL_4x` | 4 | 902591.20 | 927853.32 | 225647.80 | 231963.33 | 6.76x |
| `xDBLMUL_8x1x1x1w` (`vec_biscalar_8x1w`) | 8 | 1510954.20 | 1820154.27 | 188869.27 | 227519.28 | 8.08x |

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
| vector `theta_chain_compute1x` | 3411480.40 |

### Theta-Chain Same-Input Boundary

Both paths start from the same curve, kernel, strategy, and six mathematical
evaluation inputs. The vector row includes vector-only conversion, packing,
normalization/recovery, `theta_chain_compute1x`, and production writeback;
common fixture construction is outside both timers.

| path | cycles/op | speedup vs ref |
|---|---:|---:|
| ref `strategy + 6 eval` | 28958490.90 | 1.00x |
| vector prepare + compute + writeback | 4556139.45 | 6.36x |

## Layer 3: POKE Protocol

| variant | ref command | vector command | loops | sample rule |
|---|---|---|---:|---|
| `poke_lvl1` | `taskset -c 7 ./build/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1` | `taskset -c 7 ./build-opt/src/poke/r51p431/test/poke-test_poke_lvl1` | 1000 | single run, source-default loops, binary-reported per-iteration median |
| `poke_lvl3` | `taskset -c 7 ./build/src/poke/ref/poke_lvl3/test/poke-test_poke_lvl3` | `taskset -c 7 ./build-opt/src/poke/r51p648/test/poke-test_poke_lvl3` | 200 | single run, source-default loops, binary-reported per-iteration median |
| `poke_lvl5` | `taskset -c 7 ./build/src/poke/ref/poke_lvl5/test/poke-test_poke_lvl5` | `taskset -c 7 ./build-opt/src/poke/r51p863/test/poke-test_poke_lvl5` | 100 | single run, source-default loops, binary-reported per-iteration median |

| variant | operation | scalar/ref cycles/op | vector backend | vector cycles/op | speedup vs scalar/ref |
|---|---|---:|---|---:|---:|
| `poke_lvl1` | keygen | 254167866.50 | `r51p431` | 50927087.00 | 4.99x |
| `poke_lvl1` | encrypt | 60872107.50 | `r51p431` | 9512416.00 | 6.40x |
| `poke_lvl1` | decrypt | 89260420.50 | `r51p431` | 18885829.00 | 4.73x |
| `poke_lvl1` | keygen+encrypt+decrypt | 405337616.00 | `r51p431` | 80939102.00 | 5.01x |
| `poke_lvl3` | keygen | 929973199.50 | `r51p648` | 179756028.50 | 5.17x |
| `poke_lvl3` | encrypt | 221745352.00 | `r51p648` | 38352697.00 | 5.78x |
| `poke_lvl3` | decrypt | 338664246.00 | `r51p648` | 66249694.00 | 5.11x |
| `poke_lvl3` | keygen+encrypt+decrypt | 1497307846.50 | `r51p648` | 290065502.50 | 5.16x |
| `poke_lvl5` | keygen | 1929327884.50 | `r51p863` | 477373663.50 | 4.04x |
| `poke_lvl5` | encrypt | 453376425.50 | `r51p863` | 106478674.00 | 4.26x |
| `poke_lvl5` | decrypt | 685473015.50 | `r51p863` | 159281258.50 | 4.30x |
| `poke_lvl5` | keygen+encrypt+decrypt | 3077456581.00 | `r51p863` | 770334041.50 | 4.00x |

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
| selected keygen sample | original sample 95/100; 254133137 cycles |
| selected encrypt sample | original sample 12/100; 60465833 cycles |
| selected decrypt sample | original sample 27/100; 87501156 cycles |
| aggregate rule | arithmetic sum of the three independently selected operation totals; not one real protocol round |

### Level-1 Operation Totals

These values come from the three independently selected lower-median operation
samples recorded inside the standalone profiler. They exclude the outer
benchmark harness calls around each operation. The aggregate is the arithmetic
sum of those three representative operation totals, and each full-protocol
share uses that sum.

| operation | representative cycles/op | full protocol share |
|---|---:|---:|
| keygen | 254133137.00 | 63.20% |
| encrypt | 60465833.00 | 15.04% |
| decrypt | 87501156.00 | 21.76% |
| keygen+encrypt+decrypt | 402100126.00 | 100.00% |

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
| **KeyGen** | integer representation | 9188501.00 | 3.62% |
|  | 3-isogeny chain | 9562244.00 | 3.76% |
|  | (2,2)-isogeny chain | 27188696.00 | 10.70% |
|  | torsion-basis generation | 15022692.00 | 5.91% |
|  | Weil-pairing discrete logarithms | 60691226.00 | 23.88% |
|  | double-scalar multiplication | 46185839.00 | 18.17% |
|  | scalar multiplication | 84277469.00 | 33.16% |
|  | integer modular inversion | 51414.00 | 0.02% |
|  | *Covered subtotal* | 252168081.00 | 99.23% |
|  | *Other/uninstrumented* | 1965056.00 | 0.77% |
| **Encrypt** | 3-isogeny chain | 25732080.00 | 42.56% |
|  | double-scalar multiplication | 19176743.00 | 31.72% |
|  | scalar multiplication | 15171690.00 | 25.09% |
|  | integer modular inversion | 7448.00 | 0.01% |
|  | hash/XOF | 12426.00 | 0.02% |
|  | *Covered subtotal* | 60100387.00 | 99.40% |
|  | *Other/uninstrumented* | 365446.00 | 0.60% |
| **Decrypt** | (2,2)-isogeny chain | 27350956.00 | 31.26% |
|  | torsion-basis generation | 12127396.00 | 13.86% |
|  | Weil-pairing discrete logarithms | 13750333.00 | 15.71% |
|  | double-scalar multiplication | 4245689.00 | 4.85% |
|  | scalar multiplication | 29625578.00 | 33.86% |
|  | integer modular inversion | 21470.00 | 0.02% |
|  | hash/XOF | 11780.00 | 0.01% |
|  | *Covered subtotal* | 87133202.00 | 99.58% |
|  | *Other/uninstrumented* | 367954.00 | 0.42% |
