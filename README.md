# Vectorizing POKÉ with AVX-512

This repository contains the Public, Modified C, ASM, and AVX-512
implementations of POKÉ evaluated in the paper at security levels I, III,
and V. The AVX-512 benchmarks use RADIX-51 at all three levels.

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

The repository includes the precomputed constants. Regenerating them
requires SageMath 9.8 or newer.

## Build

Run the following commands from the repository root. Each configuration
builds all three security levels by default.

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

To build one level, add `-DPOKE_ACTIVE_VARIANTS=poke_lvl3` to the CMake
configuration command. The RADIX-51 directories are `r51p431` (I),
`r51p648` (III), and `r51p863` (V).

## Correctness checks

Run the AVX-512 correctness tests and known-answer tests (KATs) at all
three security levels.

```sh
ctest --test-dir build-opt --output-on-failure -L correctness
ctest --test-dir build-opt --output-on-failure -R '^poke-pke-kat_poke_lvl[135]$'
```

The tests cover finite-field arithmetic, elliptic-curve operations,
(2,2)-isogeny chains, and the complete POKÉ protocol. To run the same
KATs on the ASM implementation, replace `build-opt` with `build-asm`
in the second command.

## Benchmarks

On x86-64, timings are in TSC ticks, including fields labeled `cycles`.
Pin all runs to the same available CPU.

```sh
taskset -pc $$
PIN=0  # Replace with a CPU listed in the affinity mask.
```

### Complete protocol

`poke-warmup N` reports the mean and median over N samples after warm-up
for KeyGen, Encrypt, and Decrypt. Set `POKE_BENCH_RAW=1` to print individual
samples.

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

The argument sets the number of dependent calls.

```sh
taskset -c "$PIN" ./build-asm/src/gf/asm/poke_lvl1/poke_bench_gf_poke_lvl1_asm 100000
taskset -c "$PIN" ./build-opt/src/gf/avx512/r51p431/test/gf-bench_poke_lvl1 100000
taskset -c "$PIN" ./build-opt/src/gf/avx512/r51p648/test/gf-bench_poke_lvl3 100000
taskset -c "$PIN" ./build-opt/src/gf/avx512/r51p863/test/gf-bench_poke_lvl5 100000
```

### Elliptic-curve routines

Use `curve-bench --case NAME [outer [inner]]` for one routine or `--all`
for all routines.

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

The chain case accepts `[reps]`. The other cases accept
`[reps [samples [warmup]]]`.

### Compare with ASM

To compare GF, EC, and HD routines against the matched ASM implementation,
build `build-asm` first, then run the component benchmarks from
`build-opt-asm` after configuring it as follows.

```sh
cmake -S . -B build-opt-asm -DCMAKE_C_COMPILER=clang \
  -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=opt \
  -DPOKE_OPT_LVL1_BACKEND=r51p431 \
  -DPOKE_BENCH_ASM_BUILD_DIR="$PWD/build-asm"
cmake --build build-opt-asm -j 4
```

### Protocol component profiling

Build the profilers in separate directories to keep instrumentation out
of the benchmark builds.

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

Run the SageMath generators in a separate copy. They read
`src/precomp/ref/poke_lvl{1,3,5}/poke_parameters.txt` and overwrite the
corresponding C constants and headers.

```sh
cp -a . ../code-precomp-check
cd ../code-precomp-check

cmake -S . -B build-regenerated-ref -DCMAKE_C_COMPILER=clang \
  -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=ref \
  -DPOKE_MATCHED_BASELINE=OFF

cmake --build build-regenerated-ref --target precomp
cmake --build build-regenerated-ref -j 4
```

Regeneration can change the torsion basis. Generate matching KAT vectors
in the same copy before testing ASM or AVX-512.

```sh
for LEVEL in 1 3 5; do
  ./build-regenerated-ref/src/kat/poke-pke-kat-generate_poke_lvl${LEVEL} \
    > src/kat/vectors/poke_lvl${LEVEL}_pke_kat.h
done
```

Build ASM and AVX-512 in this copy and run the KATs as described above.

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
