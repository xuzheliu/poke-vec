# POKE Benchmark Results

Measured values use `BENCH_UNITS=cycles`.

## POKE lvl1 opt vectorized protocol

Build: `build` with `POKE_BUILD_TYPE=opt`, `CMAKE_BUILD_TYPE=Release`.

Commands:
- `taskset -c 8 ./build/src/poke/opt/poke_lvl1/test/poke-test_poke_lvl1 100`
- `taskset -c 8 ./build/src/poke/opt/poke_lvl1/test/poke-encrypt-profile_poke_lvl1 100`

### Protocol totals

| operation | average cycles |
|---|---:|
| keygen | 150310774.81 |
| encrypt | 10053794.44 |
| decrypt | 53835484.12 |

### Encrypt stage breakdown

Profile total: `10360309.15` cycles.

| stage | average cycles | share |
|---|---:|---:|
| pre_vector_setup | 64497.40 | 0.62% |
| vec_convert_inputs | 19887.30 | 0.19% |
| ladder3pt_2x4 | 751667.39 | 7.26% |
| vec_3isog_strategy_EB | 3207938.61 | 30.96% |
| vec_3isog_strategy_EAB | 3287989.63 | 31.74% |
| xMUL_4x2x1x1w | 792912.37 | 7.65% |
| vxadd_2x4 | 3960.36 | 0.04% |
| vec_biscalar_8x | 1975686.64 | 19.07% |
| to_scalar_ct | 12113.64 | 0.12% |
| hash_xor | 240404.15 | 2.32% |
| finalize | 3251.66 | 0.03% |

## GF lvl1 fp2 interface microbenchmark

Command:
`taskset -c 8 ./build/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_interfaces 100000 20`

| op | interface | logical `fp2` lanes | call median | call average | per-`fp2` median | per-`fp2` average | checksum |
|---|---|---:|---:|---:|---:|---:|---|
| sqr | `fp2_sqr_4x2x1w` | 4 | 342.73 | 348.51 | 85.68 | 87.13 | `f5b30f900c8b2ece` |
