# poke-vec

C99 implementation work for vectorized POKE. Optimized implementations are
selected by explicit implementation-family build types:

```text
poke_lvl1 RADIX-52 -> r52p431
poke_lvl1 RADIX-51 -> r51p431
poke_lvl3 RADIX-51 -> r51p648
poke_lvl5 RADIX-51 -> r51p863
```

The reference implementation is kept in a separate build tree so protocol KATs
and benchmark comparisons are direct `ref` vs vector-family runs.

## Requirements

- CMake
- Clang
- GMP development headers and library
- Python 3 for helper scripts and constant checks
- AVX-512IFMA-capable x86-64 CPU for optimized binaries
- Linux `taskset` for pinned-core benchmark commands
- SageMath only when regenerating precomputed constants with the `precomp`
  target

The documented commands use Clang. A generic C99 compiler may build parts of the
reference implementation, but the optimized path is Clang-oriented and expects
the AVX-512 code generation flags configured by CMake.

## Build

Use separate build trees from the repository root.

RADIX-52 P431 vectorized POKE:

```bash
cmake -S . -B build-r52p431 \
  -DCMAKE_C_COMPILER=clang \
  -DCMAKE_BUILD_TYPE=Release \
  -DPOKE_BUILD_TYPE=r52p431 \
  -DPOKE_ACTIVE_VARIANTS=poke_lvl1

cmake --build build-r52p431
```

RADIX-51 P431 vectorized POKE:

```bash
cmake -S . -B build-r51p431 \
  -DCMAKE_C_COMPILER=clang \
  -DCMAKE_BUILD_TYPE=Release \
  -DPOKE_BUILD_TYPE=r51p431 \
  -DPOKE_ACTIVE_VARIANTS=poke_lvl1

cmake --build build-r51p431
```

Reference baseline:

```bash
cmake -S . -B build-ref \
  -DCMAKE_C_COMPILER=clang \
  -DCMAKE_BUILD_TYPE=Release \
  -DPOKE_BUILD_TYPE=ref \
  -DPOKE_ACTIVE_VARIANTS="poke_lvl1;poke_lvl3;poke_lvl5"

cmake --build build-ref
```

The generated precomputation sources are committed under
`src/precomp/ref/<variant>/`, so ordinary builds do not need SageMath. Regenerate
them only after changing parameters or generation scripts:

```bash
cmake --build build-ref --target precomp
```

For the current lvl1 RADIX-51 constants used by the optimized build, run the
registered CTest check:

```bash
ctest --test-dir build-r51p431 --output-on-failure -R radix51_constants
```

## KAT

The PKE KAT harness is shared by reference and optimized builds:

```text
src/kat/poke_pke_kat.c
src/kat/CMakeLists.txt
src/kat/vectors/poke_lvl1_pke_kat.h
src/kat/vectors/poke_lvl3_pke_kat.h
src/kat/vectors/poke_lvl5_pke_kat.h
```

Run the lvl1 RADIX-52 POKE PKE KAT:

```bash
ctest --test-dir build-r52p431 --output-on-failure -R "^poke-pke-kat_poke_lvl1$"
```

Direct optimized KAT entry point:

```bash
./build-r52p431/src/kat/poke-pke-kat_poke_lvl1
```

Reference KAT checks:

```bash
ctest --test-dir build-ref --output-on-failure -R "^poke-pke-kat_poke_lvl[135]$"
```

Reference builds also produce vector-generation binaries:

```bash
./build-ref/src/kat/poke-pke-kat-generate_poke_lvl1
./build-ref/src/kat/poke-pke-kat-generate_poke_lvl3
./build-ref/src/kat/poke-pke-kat-generate_poke_lvl5
```

Refresh the committed vector headers only intentionally, after reviewing the
generated output.

## Protocol Benchmarks

Use Release builds, pin to one CPU, and compare the median rows printed by
`poke-test_poke_lvl*`. The same benchmark harness source is used on both sides:

```text
src/poke/ref/pokex/test/poke-test.c
```

Level 1:

```bash
taskset -c 8 ./build-ref/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 100
taskset -c 8 ./build-r51p431/src/poke/r51p431/test/poke-test_poke_lvl1 100
```

Level 3:

```bash
taskset -c 8 ./build-ref/src/poke/ref/poke_lvl3/test/poke-test_poke_lvl3 20
taskset -c 8 ./build-r51p648/src/poke/r51p648/test/poke-test_poke_lvl3 20
```

Level 5:

```bash
taskset -c 8 ./build-ref/src/poke/ref/poke_lvl5/test/poke-test_poke_lvl5 20
taskset -c 8 ./build-r51p863/src/poke/r51p863/test/poke-test_poke_lvl5 20
```

For publishable numbers, record the date, CPU pinning, loop count, build type,
exact command, and median rows in [performance.md](performance.md).

## Optimized Correctness Tests

List registered tests:

```bash
ctest --test-dir build-r52p431 -N
ctest --test-dir build-r51p431 -N
ctest --test-dir build-ref -N
```

Run all lvl1 RADIX-52 tests:

```bash
ctest --test-dir build-r52p431 --output-on-failure
```

Run the main lvl1 RADIX-52 smoke set:

```bash
ctest --test-dir build-r52p431 --output-on-failure -R "^(poke-test_poke_lvl1|poke-pke-kat_poke_lvl1|vec-ec\.test_poke_lvl1|hd-generic-step\.test_poke_lvl1|hd-gluing-step\.test_poke_lvl1)$"
```

The reference tree currently also registers lower-level reference EC tests. If
you only need the protocol and KAT baseline surface, use:

```bash
ctest --test-dir build-ref --output-on-failure -R "^(poke-test_poke_lvl[135]|poke-kem-test_poke_lvl[135]|poke-pke-kat_poke_lvl[135])$"
```

## Optimized Kernel Entry Points

### Cubical Ladder And Pairing Dlog

These cover the vectorized cubical ladder and the pairing-based discrete-log
pipeline. The dlog benchmark includes the full odd-Weil pairing dlog path and
prints the relevant ref and opt rows.

Correctness:

```bash
ctest --test-dir build-r52p431 --output-on-failure -R "^(cubical-ladder2x-weil\.test_poke_lvl1|cubical-ladder8x\.test_poke_lvl1|dlog-weil-parallel\.test_poke_lvl1)$"
```

Benchmarks:

```bash
taskset -c 8 ./build-r51p431/src/ec/r51p431/test/cubical-ladder2x-bench_poke_lvl1 30 50
taskset -c 8 ./build-r51p648/src/ec/r51p648/test/cubical-ladder2x-bench_poke_lvl3 30 50
taskset -c 8 ./build-r51p863/src/ec/r51p863/test/cubical-ladder2x-bench_poke_lvl5 30 50

taskset -c 8 ./build-r51p431/src/ec/r51p431/test/dlog-weil-parallel-bench_poke_lvl1 20 30
taskset -c 8 ./build-r51p648/src/ec/r51p648/test/dlog-weil-parallel-bench_poke_lvl3 20 30
taskset -c 8 ./build-r51p863/src/ec/r51p863/test/dlog-weil-parallel-bench_poke_lvl5 20 30
```

Source:

```text
src/ec/r51p431/vec_ecx/cubical_ladder_vec.c
src/ec/r51p431/vec_ecx/dlog_weil_parallel.c
src/ec/r51p648/vec_ecx/
src/ec/r51p863/vec_ecx/
```

### HD `(2,2)` Isogeny Chain

`hd-generic-step.test_poke_lvl*` is both the correctness and benchmark-style
entry point for the packed `(2,2)` chain. It reports chain compute, staged
prepare/writeback, strategy comparison, and full-prepare timing rows.

Correctness:

```bash
ctest --test-dir build-r52p431 --output-on-failure -R "^hd-generic-step\.test_poke_lvl1$"
ctest --test-dir build-r52p431 --output-on-failure -R "^hd-gluing-step\.test_poke_lvl1$"
```

Benchmarks:

```bash
taskset -c 8 ./build-r51p431/src/hd/r51p431/hd-generic-step.test_poke_lvl1 400 100
taskset -c 8 ./build-r51p648/src/hd/r51p648/hd-generic-step.test_poke_lvl3 400 100
taskset -c 8 ./build-r51p863/src/hd/r51p863/hd-generic-step.test_poke_lvl5 200 20
```

Source:

```text
src/hd/r51p431/hdx/chain.c
src/hd/r51p431/hdx/generic_step.c
src/hd/r51p648/hdx/
src/hd/r51p863/hdx/
```

### x-only Scalar Multiplication

These cover the vectorized x-only scalar multiplication surfaces: `xMUL`,
three-point ladder, and `xDBLMUL` / biscalar variants.

Correctness:

```bash
ctest --test-dir build-r52p431 --output-on-failure -R "^(vec-ec\.test_poke_lvl1|ladder3pt-compare\.test_poke_lvl1|xdbmul-small\.test_poke_lvl1|xdbmul-4x\.test_poke_lvl1|biscalar-8x\.test_poke_lvl1)$"
```

Benchmarks:

```bash
taskset -c 8 ./build-r51p431/src/ec/r51p431/test/xmul-vector-bench_poke_lvl1 20 10
taskset -c 8 ./build-r51p431/src/ec/r51p431/test/ladder3pt-vector-bench_poke_lvl1 20 10
taskset -c 8 ./build-r51p431/src/ec/r51p431/test/xdbmul-vector-bench_poke_lvl1 20 10

taskset -c 8 ./build-r51p648/src/ec/r51p648/test/xmul-vector-bench_poke_lvl3 20 10
taskset -c 8 ./build-r51p648/src/ec/r51p648/test/ladder3pt-vector-bench_poke_lvl3 20 10
taskset -c 8 ./build-r51p648/src/ec/r51p648/test/xdbmul-vector-bench_poke_lvl3 20 10

taskset -c 8 ./build-r51p863/src/ec/r51p863/test/xmul-vector-bench_poke_lvl5 20 10
taskset -c 8 ./build-r51p863/src/ec/r51p863/test/ladder3pt-vector-bench_poke_lvl5 20 10
taskset -c 8 ./build-r51p863/src/ec/r51p863/test/xdbmul-vector-bench_poke_lvl5 20 10
```

Source:

```text
src/ec/r51p431/vec_ecx/curve.c
src/ec/r51p431/vec_ecx/vec3isog.c
src/ec/r51p648/vec_ecx/
src/ec/r51p863/vec_ecx/
```

### Finite-Field Vector Kernels

Correctness:

```bash
ctest --test-dir build-r52p431 --output-on-failure -R "^poke_test_gf"
```

Benchmarks:

```bash
taskset -c 8 ./build-r51p431/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_51_vec 100000
taskset -c 8 ./build-r51p648/src/gf/r51p648/poke_bench_gf_poke_lvl3_fp2_51_vec 100000
taskset -c 8 ./build-r51p863/src/gf/r51p863/poke_bench_gf_poke_lvl5_fp2_51_vec 100000
```

Source:

```text
src/gf/r51p431/
src/gf/r51p648/
src/gf/r51p863/
```

## Layout

```text
src/gf/ref/      Reference finite-field implementation
src/gf/r51p*/    RADIX-51 AVX-512 field backends
src/ec/ref/      Reference EC and biextension code
src/ec/r51p*/    Vector EC kernels and tests
src/hd/ref/      Reference theta/HD isogenies
src/hd/r51p*/    Packed `(2,2)` chain implementation and tests
src/poke/ref/    Reference POKE protocol
src/poke/r51p*/  Optimized POKE protocol paths
src/kat/         PKE KAT harness and frozen vectors
performance.md   Benchmark records
```
