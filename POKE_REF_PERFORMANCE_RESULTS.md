# POKE Benchmark Results

Measured values use `BENCH_UNITS=cycles`.

Command:
`taskset -c 8 ./build/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_interfaces 100000 20`

| op | interface | logical `fp2` lanes | call median | call average | per-`fp2` median | per-`fp2` average | checksum |
|---|---|---:|---:|---:|---:|---:|---|
| sqr | `fp2_sqr_4x2x1w` | 4 | 342.73 | 348.51 | 85.68 | 87.13 | `f5b30f900c8b2ece` |
