# poke-vec

C99 implementation of POKE (point-based key exchange) and INKE
(intermediate-curve-based key exchange), two isogeny-based PKE/KEM protocol
families.

The repository uses CMake and Clang-oriented C99 builds. The default active
variant is `poke_lvl1`. The optimized implementation currently focuses on
POKE level 1 and uses RADIX-52/AVX-512 finite-field helpers, vector EC kernels,
parallel odd-Weil dlog routines, and packed HD theta-chain code.

## Dependencies

- Clang
- CMake
- GMP development headers/library
- SageMath for `precomp`
- Python 3 for helper scripts and constant checks
- AVX-512IFMA-capable hardware for optimized binaries

On Debian/Ubuntu-style systems, install the system packages for Clang, CMake,
GMP, Python 3, and SageMath. The repository also supports
`ENABLE_GMP_BUILD=ON` if CMake should download and build GMP.

## Build From The Repository Root

Use separate build trees for reference and optimized builds. This keeps test
paths and benchmark comparisons unambiguous.

### Reference POKE lvl1

```bash
cmake -S . -B build-ref \
  -DCMAKE_C_COMPILER=clang \
  -DCMAKE_BUILD_TYPE=Release \
  -DPOKE_BUILD_TYPE=ref \
  -DPOKE_ACTIVE_VARIANTS=poke_lvl1

cmake --build build-ref --target precomp
cmake --build build-ref
```

### Optimized POKE lvl1

```bash
cmake -S . -B build-opt \
  -DCMAKE_C_COMPILER=clang \
  -DCMAKE_BUILD_TYPE=Release \
  -DPOKE_BUILD_TYPE=opt \
  -DPOKE_ACTIVE_VARIANTS=poke_lvl1

cmake --build build-opt --target precomp
cmake --build build-opt
```

The optimized build requires AVX-512IFMA support. If the host CPU does not
support the enabled instruction set, optimized tests may fail with illegal
instruction errors.

### Other Variants

The supported variant list is:

```text
poke_lvl1;poke_lvl3;poke_lvl5;inke_lvl1;inke_lvl3;inke_lvl5
```

For a broader reference build:

```bash
cmake -S . -B build-ref-all \
  -DCMAKE_C_COMPILER=clang \
  -DCMAKE_BUILD_TYPE=Release \
  -DPOKE_BUILD_TYPE=ref \
  -DPOKE_ACTIVE_VARIANTS="poke_lvl1;poke_lvl3;poke_lvl5;inke_lvl1;inke_lvl3;inke_lvl5"

cmake --build build-ref-all --target precomp
cmake --build build-ref-all
```

Optimized non-lvl1 variants currently fall back to reference code paths or are
not the main supported opt target.

## Smoke Tests

List tests before running a large filter:

```bash
ctest --test-dir build-ref -N
ctest --test-dir build-opt -N
```

Run all reference tests for the active variants:

```bash
ctest --test-dir build-ref --output-on-failure
```

Run the main optimized lvl1 smoke set:

```bash
ctest --test-dir build-opt --output-on-failure -R "poke-test_poke_lvl1|poke-kem-test_poke_lvl1|vec-ec.test_poke_lvl1|dlog-weil-parallel.test_poke_lvl1|hd-generic-step.test_poke_lvl1|hd-gluing-step.test_poke_lvl1"
```

Run every registered optimized test:

```bash
ctest --test-dir build-opt --output-on-failure
```

Run whitespace checks before committing:

```bash
git diff --check
```

## Key Test And Benchmark Entry Points

### `poke-test.c` Protocol Test

This is the main POKE protocol smoke test and protocol benchmark harness. The
same source file is used by both reference and optimized builds.

Source and registration:

```text
src/poke/ref/pokex/test/poke-test.c
src/poke/ref/poke_lvl1/test/CMakeLists.txt
src/poke/opt/poke_lvl1/test/CMakeLists.txt
```

CTest:

```bash
ctest --test-dir build-ref --output-on-failure -R "^poke-test_poke_lvl1$"
ctest --test-dir build-opt --output-on-failure -R "^poke-test_poke_lvl1$"
```

Direct runs from the repository root:

```bash
./build-ref/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 100
./build-opt/src/poke/opt/poke_lvl1/test/poke-test_poke_lvl1 100
```

The argument is the loop count. The binary prints average cycle rows and median
cycle rows for `keygen`, `encrypt`, `decrypt`, and `total`.

### HD `(2,2)` Isogeny Chain

The optimized HD chain code is built into the opt HD target and tested through
`hd-generic-step.test_poke_lvl1`.

Source and registration:

```text
src/hd/opt/hdx/chain.c
src/hd/opt/hdx/generic_step.c
src/hd/opt/hdx/test/generic-step-test.c
src/hd/opt/CMakeLists.txt
```

CTest:

```bash
ctest --test-dir build-opt --output-on-failure -R "^hd-generic-step.test_poke_lvl1$"
```

Direct benchmark-style run:

```bash
taskset -c 0 ./build-opt/src/hd/opt/hd-generic-step.test_poke_lvl1 400 30
```

The first argument is the general repetition count. The second argument is the
theta-chain repetition count. For `(2,2)` chain comparisons, inspect output
lines such as:

```text
hd chain_compute
hd chain_ref_split
hd chain_compute_fixed52
hd chain_compute_kernel_normalized
hd chain_strategy22_compare
hd chain_compute_stages
hd chain_compute_fullprep
```

### `ec_dlog_weil_parallel`

The optimized odd-Weil dlog implementation is under `src/ec/opt/vec_ecx`.
There is both a correctness test and a direct ref-vs-opt benchmark.

Source and registration:

```text
src/ec/opt/vec_ecx/dlog_weil_parallel.c
src/ec/opt/poke_lvl1/test/dlog-weil-parallel-test.c
src/ec/opt/poke_lvl1/test/dlog-weil-parallel-bench.c
src/ec/opt/poke_lvl1/test/CMakeLists.txt
```

CTest:

```bash
ctest --test-dir build-opt --output-on-failure -R "^dlog-weil-parallel.test_poke_lvl1$"
```

Direct benchmark:

```bash
taskset -c 0 ./build-opt/src/ec/opt/poke_lvl1/test/dlog-weil-parallel-bench_poke_lvl1 20 30
```

The arguments are `outer_loops` and `inner_loops`. The benchmark prints rows
for `ref_ec_dlog_weil_5`, `opt_ec_dlog_weil_5_pairing_parallel`,
`ref_ec_dlog_weil_35`, and `opt_ec_dlog_weil_35_pairing_parallel`, plus
breakdown rows for the `fp2_dlog_*_4x_only` and `mp4_reconstruct_*` pieces.

### Finite Field And Vector Field Tests

The POKE lvl1 GF target includes the scalar reference backend plus the opt
RADIX-52/AVX-512 helper code used by EC/HD. Some GF tests live under
`src/gf/ref/poke_lvl1/test` even when they exercise optimized vector routines.

Source and registration:

```text
src/gf/ref/poke_lvl1/test/CMakeLists.txt
src/gf/ref/poke_lvl1/test/test_fp_backend.c
src/gf/ref/poke_lvl1/test/test_fp8_vec_scalar.c
src/gf/ref/poke_lvl1/test/test_fp2_2x4x1_vec_scalar.c
src/gf/ref/poke_lvl1/test/test_fp2_8x1x1w_mul_2rdc.c
src/gf/ref/poke_lvl1/test/test_fp2_4x2x1w_mul_1rdc.c
src/gf/ref/poke_lvl1/test/test_fp2_52_scalar.c
src/gf/ref/poke_lvl1/test/bench_fp_interfaces.c
src/gf/ref/poke_lvl1/test/bench_fp2_interfaces.c
src/gf/ref/poke_lvl1/test/bench_fp2_vec_mul_sqr.c
src/gf/opt/poke_lvl1/fp431_vec.c
src/gf/opt/gfx/fp2_52.c
src/gf/opt/gfx/fp2_vec.c
```

CTest:

```bash
ctest --test-dir build-opt --output-on-failure -R "poke_test_gf_poke_lvl1"
```

Focused finite-field benchmark:

```bash
taskset -c 0 ./build-opt/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_vec_mul_sqr 20 100000
```

The arguments are `outer_loops` and `inner_loops`. The output reports
`call_med`, `call_avg`, normalized `fp2_med`, `fp2_avg`, and `vs_ref` for the
scalar and vector `Fp2` multiply/square paths.

Other useful GF benchmark binaries:

```bash
taskset -c 0 ./build-opt/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp_backend
taskset -c 0 ./build-opt/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp_interfaces
taskset -c 0 ./build-opt/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_interfaces
taskset -c 0 ./build-opt/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp4_mont_fips
taskset -c 0 ./build-opt/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp8_mont_fips
```

## Ref-vs-Opt Benchmark Workflow

Use Release builds, pin to one CPU, keep loop counts identical, and compare
median rows. The examples below use CPU 0; choose another isolated core if that
is better on the host.

### Protocol Total Comparison

```bash
taskset -c 0 ./build-ref/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 1000
taskset -c 0 ./build-opt/src/poke/opt/poke_lvl1/test/poke-test_poke_lvl1 1000
```

Compare the `total median` rows. The same `poke-test.c` harness is used on both
sides, so this is the main protocol-level scalar/ref vs vector/opt comparison.

### Lower-Layer Comparisons

```bash
taskset -c 0 ./build-opt/src/ec/opt/poke_lvl1/test/dlog-weil-parallel-bench_poke_lvl1 20 30
taskset -c 0 ./build-opt/src/hd/opt/hd-generic-step.test_poke_lvl1 400 30
taskset -c 0 ./build-opt/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_vec_mul_sqr 20 100000
```

These lower-layer benchmarks already print ref-vs-opt or `vs_ref` rows inside
the optimized build. Use them when investigating EC dlog, HD `(2,2)` chain, or
finite-field vector kernel changes.

Record publishable numbers in [performance.md](performance.md), including the
date, CPU pinning, loop counts, build type, and exact command if the benchmark
boundary is not obvious.

## Project Layout

```text
include/              Public RNG header
design/               Design notes, cleanup notes, and opt implementation notes
scripts/              SageMath/Python constant-generation scripts
src/common/           AES, FIPS202, RNG, timing helpers
src/intbig/           GMP wrapper (`ibz_t`, `ibq_t`)
src/gf/ref/           Reference finite-field implementation and GF tests
src/gf/opt/           POKE lvl1 RADIX-52/AVX-512 field helpers
src/ec/ref/           Reference Montgomery curves, isogenies, biextension
src/ec/opt/           POKE lvl1 vector curve and odd-Weil dlog code
src/hd/ref/           Reference theta/HD isogenies
src/hd/opt/           POKE lvl1 packed theta-chain kernels and tests
src/quaternion/       Quaternion algebra, ideals, LLL
src/klpt/             KLPT ideal decomposition
src/id2iso/           Ideal-to-isogeny translation
src/poke/ref/         Reference POKE and INKE protocols
src/poke/opt/         Optimized POKE lvl1 protocol path
src/precomp/ref/      Generated per-variant constants
```

## Constant Generation

Generated constants are committed under `src/precomp/ref/<variant>/`.
Regenerate them after editing parameters or generation scripts:

```bash
cmake --build build-ref --target precomp
python3 verify_constants.py
```

Do not edit generated constant `.c` or `.h` files by hand.

## Implementation Notes

- Field elements are stored in Montgomery representation internally.
- Scalar field code generally uses RADIX-64; optimized lvl1 vector code uses
  RADIX-52. Do not compare limbs directly across those representations.
- Use canonical conversion before scalar-vs-vector equality checks.
- `ibz_t`, `ibq_t`, and quaternion objects require init/finalize pairs.
- Failable functions return `1` for success and `0` for failure.
- Constant-time masks use `0xFFFFFFFF` for true and `0x00000000` for false.

## References

- [POKE paper](https://eprint.iacr.org/2024/624)
- [INKE paper](https://eprint.iacr.org/2025/1458)
- [SQISign reference](https://github.com/SQISign/sqisign2d-west-ac24)
- [fiat-crypto](https://github.com/mit-plv/fiat-crypto)
