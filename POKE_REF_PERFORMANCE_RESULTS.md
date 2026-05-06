# POKE Benchmark Results

Measured values use `BENCH_UNITS=cycles`. Layer-by-layer measurements were run with
`taskset -c 8` and `CMAKE_BUILD_TYPE=Release`. The 2026-05-06 Lv1 protocol-detail
refresh uses two 100-loop runs and reports their arithmetic mean. Protocol scalar-vs-vector
totals compare `build-ref` (`ref`) with `build` (`opt`) for `poke_lvl1`.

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

Command:
`taskset -c 8 ./build/src/ec/opt/poke_lvl1/test/cubical-ladder2x-bench_poke_lvl1 40 30`

One measured batch contains 5 production `ec_dlog_weil_35` Weil pairs, i.e. 10 logical `THREE_FIVE_pF` cubical ladders, with `THREE_FIVE_bitlen=299`. `per_2x_bit` is one two-ladder Weil pair per scalar bit; `per_ladder_bit` is one logical ladder per scalar bit.

The `cladder2x_svt` and `cladder2x_m0` rows are the internally reordered 2x ladders implemented in `src/ec/opt/vec_ecx/curve.c`. The `cladder2x_direct` row is the comparison-only direct `S0`/`S1`/`T` loop implemented in `src/ec/opt/vec_ecx/biextension_vec.c` over the bottom-level `fp2_*_2x4x1w` interface.

| interface | implementation | batch median | per-2x median | per-2x bit | per-ladder median | per-ladder bit | per-ladder average | speedup vs scalar | speedup vs direct |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `ref_biext_2x` | scalar ref `biext_ladder` twice per pair | 22953029.80 | 4590605.96 | 15353.20 | 2295302.98 | 7676.60 | 2282538.49 | 1.000x | 0.350x |
| `cladder2x_svt` | `curve.c` reordered raw `S`/duplicated `vT` writeback | 5733878.97 | 1146775.79 | 3835.37 | 573387.90 | 1917.69 | 579956.92 | 4.003x | 1.401x |
| `cladder2x_m0` | `curve.c` reordered multiply-input `m0_l`/`m0_r` writeback | 5707016.63 | 1141403.33 | 3817.40 | 570701.66 | 1908.70 | 575939.11 | 4.022x | 1.407x |
| `cladder2x_direct` | `biextension_vec.c` direct loop over `fp2_*_2x4x1w` | 8031555.37 | 1606311.07 | 5372.28 | 803155.54 | 2686.14 | 810137.61 | 2.858x | 1.000x |

On this run, the direct `fp2_*_2x4x1w` comparison path is about `1.40x` slower than both `curve.c` internally reordered 2x ladder variants, while still about `2.86x` faster than the scalar two-ladder reference.

### `curve.c` 3-isogeny chain evaluation

Command:
`taskset -c 8 ./build/src/ec/opt/poke_lvl1/test/vec3isog-bench_poke_lvl1 20 1`

Fixture: `E0` 3-isogeny chain with `POWER_OF_3=162` and six evaluated points. The
benchmark includes per-iteration input copies so every measured call starts from the same
kernel, curve, and evaluation-point snapshot.

| interface | implementation | median | average | per-point median | speedup vs scalar |
|---|---|---:|---:|---:|---:|
| `ec_eval_three` | scalar ref chain evaluation | 8399672.00 | 8432855.55 | 1399945.33 | 1.000x |
| `vec_3isog` | `curve.c` linear vector chain evaluation | 46082410.00 | 46390018.05 | 7680401.67 | 0.182x |
| `vec_3isog_strategy` | `curve.c` strategy-based vector chain evaluation | 3077164.00 | 3084596.80 | 512860.67 | 2.730x |

### Legacy cubical ladder2x comparison

Legacy test, kept for historical comparison only. This was measured before the current production `dlog35` fixture and before removing the `inv4`-related output; it uses a fixed non-production `THREEpF` input set.

Command:
`taskset -c 8 ./build/src/ec/opt/poke_lvl1/test/cubical-ladder2x-bench_poke_lvl1 20 30`

One measured batch contains 8 `THREEpF` cubical ladders, with `THREEpF_bitlen=257`.

| interface | batch median | per-ladder median | per-ladder average | speedup vs scalar |
|---|---:|---:|---:|---:|
| `scalar_8calls` | 15303234.80 | 1912904.35 | 1922975.19 | 1.000x |
| `cladder2x_svt` | 4059870.60 | 507483.83 | 512464.45 | 3.769x |
| `cladder2x_m0` | 4070724.67 | 508840.58 | 508107.81 | 3.759x |
| `cladder8x` | 3027981.17 | 378497.65 | 378870.16 | 5.054x |

## Layer 3: POKE protocol

### POKE Lv1 scalar vs vector totals

Commands:

- Scalar: `taskset -c 8 ./build-ref/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 10`
- Vector/opt: `taskset -c 8 ./build/src/poke/opt/poke_lvl1/test/poke-test_poke_lvl1 10`

| operation | scalar/ref cycles/op | vector/opt cycles/op | speedup |
|---|---:|---:|---:|
| keygen | 161495719.30 | 151637308.80 | 1.07x |
| encrypt | 38936836.50 | 10208061.30 | 3.81x |
| decrypt | 55908886.90 | 51570073.30 | 1.08x |
| keygen+encrypt+decrypt | 256341442.70 | 213415443.40 | 1.20x |

The current lvl1 optimized protocol path improves all three measured `poke-test.c` stages in this run; `encrypt` remains the dominant win, and the new dlog pairing front-end now also moves `keygen` and `decrypt` ahead of the scalar reference.

### POKE Lv1 production dlog ladder front-end

Commands:

- Ref: `taskset -c 8 ./build-codex-ladder-ref/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 100` run twice
- Opt: `taskset -c 8 ./build-codex-ladder-opt/src/poke/opt/poke_lvl1/test/poke-test_poke_lvl1 100` run twice

Temporary instrumentation measured only the 10 cubical ladders inside one production dlog call:
ref wraps the 10 scalar `biext_ladder_impl` calls, while opt wraps the one `cubical_ladder8x`
plus one `cubical_ladder2x_m0` batch used by `ec_dlog_weil_*_pairing_parallel`.

| operation | dlog routine | ref 10-ladder cycles/op | opt 10-ladder cycles/op | cycles reduced | reduction | speedup |
|---|---|---:|---:|---:|---:|---:|
| keygen | `ec_dlog_weil_35` | 22686034.09 | 4840123.85 | 17845910.24 | 78.66% | 4.69x |
| decrypt | `ec_dlog_weil_5` | 3167543.21 | 694772.63 | 2472770.58 | 78.07% | 4.56x |

### POKE Lv1 ref dlog tail and theta detail

Command:
`taskset -c 8 ./build-codex-ref-detail-profile/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 100` run twice

Build flags: `POKE_BUILD_TYPE=ref`, `POKE_REF_PROFILE=ON`, temporary `DLOG_TAIL_PROFILE=1`,
and temporary `THETA_STEP_PROFILE=1`.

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

`poke_lvl1` was refreshed on 2026-05-06 with the detailed profiling build; `poke_lvl3` and
`poke_lvl5` rows are retained from the previous ref profiling run.

| variant | loops/runs | keygen | enc | dec |
|---|---|---:|---:|---:|
| poke_lvl1 | 2x100 | 174512582.28 | 40470921.61 | 59871798.97 |
| poke_lvl3 | 5 | 600387988.00 | 144592233.40 | 218972428.20 |
| poke_lvl5 | 5 | 1577327945.00 | 351474809.80 | 520616699.20 |

### Ref profiling benchmark: dlog vs theta strategy+eval

| variant | keygen_dlog35 | dec_dlog5 | dlog_total | keygen_theta | dec_theta | theta_total | dlog/theta |
|---|---:|---:|---:|---:|---:|---:|---:|
| poke_lvl1 | 40002088.37 | 8737501.66 | 48739590.03 | 20422955.58 | 20517076.79 | 40940032.38 | 1.19x |
| poke_lvl3 | 144808881.00 | 35269859.00 | 180078740.00 | 72276938.20 | 74014980.00 | 146291918.20 | 1.23x |
| poke_lvl5 | 356097081.80 | 81969646.20 | 438066728.00 | 176441242.60 | 180058428.00 | 356499670.60 | 1.23x |

### Ref profiling benchmark: dlog vs theta share

| variant | keygen+dec_total | dlog_total_pct | theta_total_pct |
|---|---:|---:|---:|
| poke_lvl1 | 234383259.89 | 20.79% | 17.47% |
| poke_lvl3 | 819355864.60 | 21.98% | 17.85% |
| poke_lvl5 | 2097939697.20 | 20.88% | 16.99% |

### Ref profiling benchmark: dlog internal priority

| routine | top_target | weil_odd_calls | monodromy_calls | biext_ladder_calls | fp2_dlog_calls |
|---|---|---:|---:|---:|---:|
| `ec_dlog_weil_5` | `weil_odd/monodromy/biext_ladder` | 5 | 10 | 10 | 4 `fp2_dlog_5e` |
| `ec_dlog_weil_35` | `weil_odd/monodromy/biext_ladder` | 5 | 10 | 10 | 4 `fp2_dlog_35` |
