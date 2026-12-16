# Vectorizing POKÉ with AVX-512

This directory contains the Public, Modified C, ASM, and AVX-512
implementations used in the paper, for security levels I, III, and V.
The AVX-512 implementation uses RADIX-51 at all three levels, with an optional
RADIX-52 backend for level I.

## Requirements

- CMake 3.21 or newer and Clang with C99 support
- GMP development headers and library
- Linux x86-64 with BMI2 and ADX for ASM
- AVX-512F/DQ/BW/VL/IFMA for AVX-512
- Linux `taskset` for CPU affinity during benchmarks

On Debian/Ubuntu:

```sh
sudo apt install build-essential clang cmake libgmp-dev
```

Assembly kernels, exponentiation schedules, and precomputation constants are
included. Ordinary builds use these supplied files. Regenerating the protocol
precomputations requires SageMath 9.8 or newer, as required by the supplied
generators. Check the installation with `sage --version`.

## Build

Run these commands from this directory. Each configuration builds all three
POKÉ levels. Use separate build directories to retain each implementation.

```sh
# Public: original scalar protocol with portable C field arithmetic.
cmake -S . -B build-public -DCMAKE_C_COMPILER=clang \
  -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=ref \
  -DPOKE_MATCHED_BASELINE=OFF
cmake --build build-public -j 4

# Modified C: revised scalar protocol with portable C field arithmetic.
cmake -S . -B build-modified -DCMAKE_C_COMPILER=clang \
  -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=ref \
  -DPOKE_MATCHED_BASELINE=ON
cmake --build build-modified -j 4

# ASM: revised scalar protocol with BMI2/ADX field arithmetic.
cmake -S . -B build-asm -DCMAKE_C_COMPILER=clang \
  -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=asm \
  -DPOKE_MATCHED_BASELINE=ON
cmake --build build-asm -j 4

# AVX-512: RADIX-51 vector implementation.
cmake -S . -B build-opt -DCMAKE_C_COMPILER=clang \
  -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=opt \
  -DPOKE_OPT_LVL1_BACKEND=r51p431
cmake --build build-opt -j 4
```

To select a single level, add `-DPOKE_ACTIVE_VARIANTS=poke_lvl3` to the configure
command. For several levels, quote a semicolon-separated list, for example
`-DPOKE_ACTIVE_VARIANTS='poke_lvl1;poke_lvl5'`.

The AVX-512 implementation directories are `r51p431` (I), `r51p648` (III), and
`r51p863` (V). To use the restored level-I RADIX-52 backend (`r52p431`), configure
a separate build directory with `-DPOKE_OPT_LVL1_BACKEND=r52p431`. Its tests
are under `src/<module>/avx512/test/r52/`.
The paper's ASM configuration uses
`POKE_MATCHED_BASELINE=ON`. The build configurations above keep component
profiling disabled; the profiling commands below use separate directories.

Level-V ASM Fp2 multiplication reuses a two-round body over seven iterations
for each component. This keeps the code smaller than full unrolling at the
cost of loop control and accumulator remapping between iterations.

## Correctness checks

All tests and benchmarks use C executables. The Level-V ladder range proof
uses GMP exact rational arithmetic to check 45 inequalities. HD benchmarks
include the C kernels for the prepared basis and splitting boundaries.

GF, curve, and HD each have two executable purposes: `gf-correctness` /
`gf-bench`, `curve-correctness` / `curve-bench`, and `hd-correctness` /
`hd-bench`. Names end in `_poke_lvl1`, `_poke_lvl3`, or `_poke_lvl5`.
Their C implementations are shared under `src/<module>/avx512/test/`;
backend test directories contain CMake registration.

POKÉ uses these separate entries, shared with the scalar configurations:

| Entry | Purpose |
| --- | --- |
| `poke-test` | Simple KeyGen/Encrypt/Decrypt round trip and average timings, with no warm-up |
| `poke-warmup` | Complete protocol timings after warm-up, with means, medians, and optional raw samples |
| `poke-vecbenefit` | Complete-operation and excluded scalar-work timings used to study vector benefit |
| `poke-other` | Scalar comparisons on production double-scalar, cubical, and batching inputs |
| `poke-profile` | Protocol component timings; built with `POKE_COMPONENT_PROFILE=ON` |

The frozen-vector KAT harness remains independent under `src/kat/`.

```sh
ctest --test-dir build-opt -N
ctest --test-dir build-opt --output-on-failure -L correctness
ctest --test-dir build-opt --output-on-failure -R '^poke-pke-kat_poke_lvl[135]$'
```

| Suite | Correctness cases |
| --- | --- |
| GF | `fp`, `fp2`, `sparse` |
| Curve | `vec`, `ladder3pt`, `cubical`, `dlog`, `xdbmul`, `biscalar`, `packed-carry`, `xmul4`, `packed`, `dbladd`, `xmul8`, `tripling`; V also `range`, `proof` |
| HD | `generic`, `gluing`, `hadamard`, `schedule`; V also `boundary`; `dispatch` aliases the generic production-chain check |
| POKÉ other | `xdbmul`, `cubical`, `batch` |

The suites check scalar/GMP agreement, raw Montgomery representatives, ranges,
lane mappings, exact aliases, consumer contracts, and complete protocol outputs.
CTest uses short sample counts. HD uses `--all 1`, which runs every case with
one complete-chain fixture; direct HD invocation without arguments retains
eight chain fixtures at I/III and 128 at V. Select cases for focused checks:

```sh
./build-opt/src/ec/avx512/r51p431/test/curve-correctness_poke_lvl1 --case xmul4 --loops 1
./build-opt/src/ec/avx512/r51p863/test/curve-correctness_poke_lvl5 --case proof
./build-opt/src/hd/avx512/r51p863/test/hd-correctness_poke_lvl5 --all 1
./build-opt/src/poke/avx512/r51p431/test/poke-test_poke_lvl1 1
```

GF owns the Level-V 13-by-13 square and 11^4 multiplication boundary
combinations. `gf-correctness --case fp2 N` always checks those combinations;
N controls its random tail, with `POKE_TEST_SEED` selecting the seed. Benchmarks
check their actual inputs before timing. Even sample counts use the average
of the two middle observations; raw output records the actual warmup count.
HD benchmark `--all` includes the production DBLW schedule comparison.

The curve `--loops N` option controls repeated fixtures. Level-V range and HD
boundary checks remain active. POKÉ regressions share one entry point and compare captured production inputs
with the scalar routines. KAT and id2iso keep independent registrations.

Use `build-public`, `build-modified`, or `build-asm` for scalar suites. Focused ASM and frozen-vector checks are:

```sh
ctest --test-dir build-asm --output-on-failure -R '^poke_test_(gf_.*_asm|fp_exp_poke_lvl[135])$'
ctest --test-dir build-asm --output-on-failure -R '^poke-pke-kat_poke_lvl[135]$'
```

## Benchmarks

On x86-64, the counter reports `tsc_ticks`; legacy fields named cycles
use the same serialized TSC counter. Choose a CPU
from the current affinity mask and use the same CPU for scalar/vector runs:

```sh
taskset -pc $$
PIN=0  # Replace with a CPU listed in the affinity mask.
```

Record the compiler/options, CPU, pin, warm-up, sample counts, timing unit,
and measured boundary. Use the paper's platform and measurement settings
when reproducing its reported numbers.

### Complete protocol

`poke-test N` runs the simple complete protocol test. `poke-warmup N` accepts
a measured sample count and reports means and medians after warm-up for
KeyGen, Encrypt, and Decrypt. Set `POKE_BENCH_RAW=1` to print individual samples.
Use the same entry and sample count for scalar and vector measurements.

```sh
taskset -c "$PIN" ./build-asm/src/poke/ref/poke_lvl1/test/poke-warmup_poke_lvl1 100
taskset -c "$PIN" ./build-opt/src/poke/avx512/r51p431/test/poke-warmup_poke_lvl1 100

taskset -c "$PIN" ./build-asm/src/poke/ref/poke_lvl3/test/poke-warmup_poke_lvl3 50
taskset -c "$PIN" ./build-opt/src/poke/avx512/r51p648/test/poke-warmup_poke_lvl3 50

taskset -c "$PIN" ./build-asm/src/poke/ref/poke_lvl5/test/poke-warmup_poke_lvl5 20
taskset -c "$PIN" ./build-opt/src/poke/avx512/r51p863/test/poke-warmup_poke_lvl5 20
```

`poke-vecbenefit N` records the full operations and the measured work excluded
from the vector-benefit comparison. It uses the same paths and suffixes as
`poke-warmup` above.

For Public and Modified C, replace `build-asm` with `build-public` and
`build-modified`, respectively.

### Finite-field arithmetic

The argument sets the number of dependent calls:

```sh
taskset -c "$PIN" ./build-asm/src/gf/asm/poke_lvl1/poke_bench_gf_poke_lvl1_asm 100000
taskset -c "$PIN" ./build-opt/src/gf/avx512/r51p431/test/gf-bench_poke_lvl1 100000
taskset -c "$PIN" ./build-opt/src/gf/avx512/r51p648/test/gf-bench_poke_lvl3 100000
taskset -c "$PIN" ./build-opt/src/gf/avx512/r51p863/test/gf-bench_poke_lvl5 100000
```

### Elliptic-curve routines

`curve-bench` accepts `--case NAME [outer [inner]]`. Cases include the cubical
ladder, discrete logarithms, scalar multiplication, the three-point ladder,
and double-scalar multiplication. `--all` runs every case.

```sh
taskset -c "$PIN" ./build-opt/src/ec/avx512/r51p431/test/curve-bench_poke_lvl1 --case cubical 30 50
taskset -c "$PIN" ./build-opt/src/ec/avx512/r51p431/test/curve-bench_poke_lvl1 --case dlog 20 30
taskset -c "$PIN" ./build-opt/src/ec/avx512/r51p431/test/curve-bench_poke_lvl1 --case xmul 20 10
taskset -c "$PIN" ./build-opt/src/ec/avx512/r51p431/test/curve-bench_poke_lvl1 --case ladder3pt 20 10
taskset -c "$PIN" ./build-opt/src/ec/avx512/r51p431/test/curve-bench_poke_lvl1 --case xdbmul 20 10
```

For levels III/V, replace `r51p431` and `poke_lvl1` with
`r51p648`/`poke_lvl3` or `r51p863`/`poke_lvl5`.

### Theta and (2,2)-isogeny routines

```sh
taskset -c "$PIN" ./build-opt/src/hd/avx512/r51p431/test/hd-bench_poke_lvl1 --case theta-chain-same-input 100
taskset -c "$PIN" ./build-opt/src/hd/avx512/r51p431/test/hd-bench_poke_lvl1 --case fair-gluing 16 31 8
taskset -c "$PIN" ./build-opt/src/hd/avx512/r51p431/test/hd-bench_poke_lvl1 --case fair-generic 16 31 8
taskset -c "$PIN" ./build-opt/src/hd/avx512/r51p431/test/hd-bench_poke_lvl1 --case splitting-isogeny 16 31 8
taskset -c "$PIN" ./build-opt/src/hd/avx512/r51p431/test/hd-bench_poke_lvl1 --case changeofbasis 16 31 8
```

The chain case accepts `[reps]`; the other cases above accept
`[reps [samples [warmup]]]`. Replace the level/directory names for levels III/V
as in the curve examples.

To compare vector component routines against scalar archives from the matched
ASM protocol build, first build `build-asm`, then configure:

```sh
cmake -S . -B build-opt-asm -DCMAKE_C_COMPILER=clang \
  -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=opt \
  -DPOKE_OPT_LVL1_BACKEND=r51p431 \
  -DPOKE_BENCH_ASM_BUILD_DIR="$PWD/build-asm"
cmake --build build-opt-asm -j 4
```

Use the corresponding component benchmark executables under `build-opt-asm`.
This configuration imports ASM GF, EC, and HD archives into the component
benchmarks. Rebuild both configurations after changing sources.

### Protocol component profiling

```sh
cmake -S . -B build-asm-profile -DCMAKE_C_COMPILER=clang \
  -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=asm \
  -DPOKE_MATCHED_BASELINE=ON -DPOKE_COMPONENT_PROFILE=ON
cmake --build build-asm-profile -j 4

cmake -S . -B build-opt-profile -DCMAKE_C_COMPILER=clang \
  -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=opt \
  -DPOKE_OPT_LVL1_BACKEND=r51p431 -DPOKE_COMPONENT_PROFILE=ON
cmake --build build-opt-profile -j 4

./build-asm-profile/src/poke/ref/poke_lvl1/test/poke-profile_poke_lvl1 100
./build-opt-profile/src/poke/avx512/r51p431/test/poke-profile_poke_lvl1 100
```

The same profiler is available for levels III/V. Modified C can also be
profiled using `POKE_BUILD_TYPE=ref`, `POKE_MATCHED_BASELINE=ON`, and
`POKE_COMPONENT_PROFILE=ON`.

## Regenerate precomputation

`scripts/` contains the precomputation generators and their Python dependencies.
The inputs are `src/precomp/ref/poke_lvl{1,3,5}/poke_parameters.txt`. Each
per-level CMake target sets the working directory, runs the generators in
order, and writes C constants and headers into that level's precomputation
source directory. Make `sage` available on PATH before configuring this build.

To check regeneration, use a copy of this code directory so that the supplied
constants and frozen vectors remain available for comparison:

```sh
cp -a . ../code-precomp-check
cd ../code-precomp-check

cmake -S . -B build-regenerated-ref -DCMAKE_C_COMPILER=clang \
  -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=ref \
  -DPOKE_MATCHED_BASELINE=OFF

# Generate one level, or use target precomp for all enabled levels.
cmake --build build-regenerated-ref --target precomp_poke_lvl1
cmake --build build-regenerated-ref --target precomp_poke_lvl3
cmake --build build-regenerated-ref --target precomp_poke_lvl5

# Compile the regenerated constants and run short protocol checks.
cmake --build build-regenerated-ref -j 4
./build-regenerated-ref/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 1
./build-regenerated-ref/src/poke/ref/poke_lvl3/test/poke-test_poke_lvl3 1
./build-regenerated-ref/src/poke/ref/poke_lvl5/test/poke-test_poke_lvl5 1
```

The endomorphism-action generator samples torsion points and checks the
resulting basis and actions. A regenerated basis can differ from the supplied
basis. Frozen PKE vectors correspond to the supplied precomputations; when
checking a regenerated basis, generate matching vectors with the regenerated
reference implementation before testing ASM or AVX-512:

```sh
for LEVEL in 1 3 5; do
  ./build-regenerated-ref/src/kat/poke-pke-kat-generate_poke_lvl${LEVEL} \
    > src/kat/vectors/poke_lvl${LEVEL}_pke_kat.h
done
```

Then build ASM and AVX-512 in this regenerated copy using the commands above
and run their `poke-pke-kat` tests. The supplied copy retains its original
constants and vectors for testing the paper's implementation.

## Source layout

- `.cmake/`: required build configuration modules.
- `scripts/`: SageMath precomputation generators and their dependencies.
- `include/`: public interfaces.
- `src/common`, `intbig`, `quaternion`, `precomp`, `klpt`, `id2iso`: shared
  runtime and mathematical dependencies, including precomputed constants.
- `src/gf/ref`, `ec/ref`, `hd/ref`, `poke/ref`: scalar implementations.
- `src/gf/asm`: scalar BMI2/ADX field kernels and arithmetic checks.
- `src/{gf,ec,hd,poke}/avx512`: vector implementations, tests, and benchmarks.
- `src/kat`: PKE known-answer harness and frozen vectors.

## License and Acknowledgments

This repository is licensed under the Apache License,
Version 2.0. See [LICENSE](LICENSE) for details.

The scalar reference implementation of POKÉ is based on the
[POKÉ and INKE C implementation](https://github.com/gusgkr0117/poke)
by Hyeonhak Kim, which in turn builds on
[SQIsign](https://github.com/SQISign/sqisign2d-west-ac24).

We use the scalar reference implementation as the baseline
for evaluating our modified C, assembly, and AVX-512
implementations.

The original copyright and attribution notices are preserved
in [NOTICE](NOTICE). Third-party components retain their
respective license and copyright notices.
