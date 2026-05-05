# POKE Benchmark Results

Measured values use `BENCH_UNITS=cycles`. New layer-by-layer measurements were run on
2026-05-05 with `taskset -c 8`, `CMAKE_BUILD_TYPE=Release`, and `POKE_BUILD_TYPE=opt`
for vector targets. Protocol scalar-vs-vector totals compare `build-ref` (`ref`) with
`build` (`opt`) for `poke_lvl1`.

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

| op | interface | logical `fp2` lanes | call median | per-`fp2` median | scalar baseline | speedup vs scalar |
|---|---|---:|---:|---:|---:|---:|
| add | `fp2_add` | 1 | 44.11 | 44.11 | 44.11 | 1.00x |
| add | `fp2_add_8x1x1w` | 8 | 54.88 | 6.86 | 44.11 | 6.43x |
| add | `fp2_add_4x1x2w` | 4 | 102.98 | 25.75 | 44.11 | 1.71x |
| sub | `fp2_sub` | 1 | 38.67 | 38.67 | 38.67 | 1.00x |
| sub | `fp2_sub_8x1x1w` | 8 | 75.38 | 9.42 | 38.67 | 4.10x |
| sub | `fp2_sub_4x1x2w` | 4 | 74.92 | 18.73 | 38.67 | 2.06x |
| mul | `fp2_mul` | 1 | 503.30 | 503.30 | 503.30 | 1.00x |
| mul | `fp2_mul_8x1x1w` | 8 | 816.86 | 102.11 | 503.30 | 4.93x |
| mul | `fp2_mul_4x1x2w` | 4 | 980.69 | 245.17 | 503.30 | 2.05x |
| mul | `fp2_mul_4x2x1w` | 4 | 503.14 | 125.78 | 503.30 | 4.00x |
| mul | `fp2_mul_2x2x2w` | 2 | 586.24 | 293.12 | 503.30 | 1.72x |
| sqr | `fp2_sqr` | 1 | 335.84 | 335.84 | 335.84 | 1.00x |
| sqr | `fp2_sqr_8x1x1w` | 8 | 535.21 | 66.90 | 335.84 | 5.02x |
| sqr | `fp2_sqr_4x1x2w` | 4 | 739.87 | 184.97 | 335.84 | 1.82x |
| sqr | `fp2_sqr_4x2x1w` | 4 | 485.29 | 121.32 | 335.84 | 2.77x |
| sqr | `fp2_sqr_2x2x2w` | 2 | 403.36 | 201.68 | 335.84 | 1.67x |

`fp2_mul_2x4x1w` is intentionally not used for the speedup table: the benchmark reports
an implausible 2.84 cycles per call / 1.42 cycles per logical `fp2`, matching the current
status that this helper is dormant and not a validated upper-layer path.

## Layer 2: curve / cubical ladder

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
| keygen | 172362143.40 | 167719024.90 | 1.03x |
| encrypt | 40414843.40 | 10844603.70 | 3.73x |
| decrypt | 56824443.30 | 58829463.40 | 0.97x |
| keygen+encrypt+decrypt | 269601430.10 | 237393092.00 | 1.14x |

The current lvl1 optimized protocol path mainly improves `encrypt`; `decrypt` is slightly
slower in this run.

### Retained ref profiling benchmark: three-stage totals

| variant | loops | keygen | enc | dec |
|---|---:|---:|---:|---:|
| poke_lvl1 | 10 | 164505336.40 | 39638816.40 | 56679566.40 |
| poke_lvl3 | 5 | 600387988.00 | 144592233.40 | 218972428.20 |
| poke_lvl5 | 5 | 1577327945.00 | 351474809.80 | 520616699.20 |

### Retained ref profiling benchmark: dlog vs theta strategy+eval

| variant | keygen_dlog35 | dec_dlog5 | dlog_total | keygen_theta | dec_theta | theta_total | dlog/theta |
|---|---:|---:|---:|---:|---:|---:|---:|
| poke_lvl1 | 38487234.00 | 8426940.80 | 46914174.80 | 19008441.80 | 18924193.80 | 37932635.60 | 1.24x |
| poke_lvl3 | 144808881.00 | 35269859.00 | 180078740.00 | 72276938.20 | 74014980.00 | 146291918.20 | 1.23x |
| poke_lvl5 | 356097081.80 | 81969646.20 | 438066728.00 | 176441242.60 | 180058428.00 | 356499670.60 | 1.23x |

### Retained ref profiling benchmark: dlog vs theta share

| variant | keygen+dec_total | dlog_total_pct | theta_total_pct |
|---|---:|---:|---:|
| poke_lvl1 | 221182475.00 | 21.21% | 17.15% |
| poke_lvl3 | 819355864.60 | 21.98% | 17.85% |
| poke_lvl5 | 2097939697.20 | 20.88% | 16.99% |

### Retained ref profiling benchmark: dlog internal priority

| routine | top_target | weil_odd_calls | monodromy_calls | biext_ladder_calls | fp2_dlog_calls |
|---|---|---:|---:|---:|---:|
| `ec_dlog_weil_5` | `weil_odd/monodromy/biext_ladder` | 5 | 10 | 10 | 4 `fp2_dlog_5e` |
| `ec_dlog_weil_35` | `weil_odd/monodromy/biext_ladder` | 5 | 10 | 10 | 4 `fp2_dlog_35` |
