# POKÉ

C99 implementation of POKÉ and INKE, with scalar C, scalar BMI2/ADX assembly,
and AVX-512 implementations. This guide covers compilation, correctness tests,
protocol and component benchmarks, and the source layout.

Jump to [build instructions](#build), [correctness tests](#correctness-tests),
[benchmarks](#benchmarks), or [source layout](#source-layout).

## Requirements

- CMake 3.21 or newer, Clang, and GMP development headers and library
- Python 3 for build helpers and AVX-512 test generation
- Linux x86-64 with BMI2/ADX to run the assembly implementation
- AVX-512 F/DQ/BW/VL/IFMA support to run the vector implementation
- Linux `taskset` for benchmarks pinned to a CPU

On Debian/Ubuntu, install the build dependencies with:

```bash
sudo apt install build-essential clang cmake libgmp-dev python3
```

Ordinary builds use committed precomputation sources. SageMath is needed only
when regenerating them.

## Build

Run commands from the repository root. The presets use Clang in Release mode
and build POKÉ at security levels I, III, and V:

| Preset | Build directory | Implementation |
| --- | --- | --- |
| `ref` | `build-ref/` | Portable scalar C |
| `asm` | `build-asm/` | Scalar BMI2/ADX field arithmetic with C upper layers |
| `opt` | `build-opt/` | AVX-512 routines with scalar arithmetic at their boundaries |

```bash
cmake --preset ref
cmake --build --preset ref -j

cmake --preset asm -DPOKE_MATCHED_BASELINE=ON
cmake --build --preset asm -j

cmake --preset opt
cmake --build --preset opt -j
```

The paper's implementation names correspond to these configurations:

| Paper name | Preset | `POKE_MATCHED_BASELINE` | Protocol and arithmetic |
| --- | --- | --- | --- |
| Public | `ref` | `OFF` | Original scalar protocol and portable C field arithmetic |
| Modified C | `ref` | `ON` | Revised scalar protocol and portable C field arithmetic |
| ASM | `asm` | `ON` | Revised scalar protocol and BMI2/ADX field arithmetic |
| AVX-512 | `opt` | — | Vector protocol and arithmetic |

`POKE_MATCHED_BASELINE=ON` selects `poke_modified.c`, which removes redundant
protocol operations and uses the required scalar lengths. The commands above
build Public, ASM, and AVX-512. To build Modified C, configure
`cmake --preset ref -DPOKE_MATCHED_BASELINE=ON` and rebuild. The `asm` preset
alone defaults to the original scalar protocol; the explicit option above
selects the paper's ASM configuration. Running a preset again restores its
default levels and profiling options, including `POKE_MATCHED_BASELINE=OFF`.

The AVX-512 implementations use these directories throughout `gf`, `ec`, `hd`,
and `poke`:

| Security level | Prime bits | Radix | Directory |
| --- | ---: | ---: | --- |
| I | 431 | 51 | `r51p431` (default) |
| I | 431 | 52 | `r52p431` |
| III | 648 | 51 | `r51p648` |
| V | 863 | 51 | `r51p863` |

Select a single level or the Level-I RADIX-52 implementation with:

```bash
cmake --preset opt -DPOKE_ACTIVE_VARIANTS=poke_lvl3
cmake --build --preset opt -j

cmake --preset opt -DPOKE_ACTIVE_VARIANTS=poke_lvl1 -DPOKE_OPT_LVL1_BACKEND=r52p431
cmake --build --preset opt -j
```

Use a quoted semicolon-separated list for several levels, for example
`-DPOKE_ACTIVE_VARIANTS='poke_lvl1;poke_lvl5'`. The `ref` preset also supports
`inke_lvl1`, `inke_lvl3`, and `inke_lvl5`. Reconfigure and rebuild after changing
these options; use a fresh build directory when changing compilers.

The RADIX-51 implementations reuse the scalar assembly field kernels.
See [the assembly notes](src/gf/asm/README.md) for representation and arithmetic
contracts. ISA flags are explicit, and automatic loop and SLP vectorization are
disabled. For reproducing paper timings, also supply its compiler flags and
measurement settings.

## Correctness tests

List registered tests or run the full suite for a configured build:

```bash
ctest --preset opt -N
ctest --preset opt
```

Use `--preset ref` or `--preset asm` for the scalar suites. Protocol and KEM
tests perform repeated operations, so a full scalar suite can take longer than
the focused arithmetic checks below. The test presets enable failure output.

These commands select the main AVX-512 tests across all enabled POKÉ levels:

```bash
# Finite-field arithmetic, including scalar/vector comparisons.
ctest --preset opt -R '^poke_test_gf'

# Elliptic-curve routines, including ladders and scalar multiplication.
ctest --preset opt -R '^curve-correctness\.test_poke_lvl[135]$'

# Theta arithmetic and (2,2)-isogeny routines.
ctest --preset opt -R '^hd-correctness\.test_poke_lvl[135]$'

# Protocol known-answer tests against committed reference vectors.
ctest --preset opt -R '^poke-pke-kat_poke_lvl[135]$'

# POKÉ encrypt/decrypt and KEM integration tests.
ctest --preset opt -R '^poke-(test|kem-test)_poke_lvl[135]$'
```

For a single level, replace `[135]` with `1`, `3`, or `5`. Add `-N` to inspect
which tests a filter selects. The RADIX-51 builds also register SQIsign schedule
comparisons and checks for gluing, generic steps, splitting, and change of basis:

```bash
ctest --preset opt -R '^hd-sqisign-schedule\.test_poke_lvl[135]$'
ctest --preset opt -R '^hd-(fair-gluing|fair-generic|splitting-isogeny|changeofbasis)\.test_poke_lvl[135]$'
```

The scalar ASM field tests include GMP arithmetic checks, ABI checks, and
fixed-exponentiation checks. Its PKE tests use the same frozen vectors:

```bash
ctest --preset asm -R '^poke_test_(gf_.*_asm|fp_exp_poke_lvl[135])$'
ctest --preset asm -R '^poke-pke-kat_poke_lvl[135]$'
```

The KAT harness is [src/kat/poke_pke_kat.c](src/kat/poke_pke_kat.c), and frozen
vectors live in `src/kat/vectors/`. The reference build supplies generators for
intentional vector updates, for example:

```bash
./build-ref/src/kat/poke-pke-kat-generate_poke_lvl1 > src/kat/vectors/poke_lvl1_pke_kat.h
git diff -- src/kat/vectors
```

Use the corresponding `poke_lvl3` or `poke_lvl5` generator for the other levels.

## Benchmarks

The examples below use the default RADIX-51 `opt` build. On x86-64, the timing
counter measures serialized TSC ticks; interpret rows labelled cycles in that
unit. Record the source revision, configuration, compiler flags, CPU, pin,
sample counts, and timing boundary when comparing results.

### Complete protocol

`poke-test` checks encrypt/decrypt and reports separate KeyGen, Encrypt, and
Decrypt means and medians after warm-up. Its argument is the sample count.
ASM and AVX-512 use the same [harness](src/poke/ref/pokex/test/poke-test.c).

Pick a CPU from the current affinity mask, then run matched Release builds:

```bash
taskset -pc $$
PIN=0  # Set this to a CPU listed in the affinity mask.

taskset -c "$PIN" ./build-asm/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 100
taskset -c "$PIN" ./build-opt/src/poke/avx512/r51p431/test/poke-test_poke_lvl1 100

taskset -c "$PIN" ./build-asm/src/poke/ref/poke_lvl3/test/poke-test_poke_lvl3 50
taskset -c "$PIN" ./build-opt/src/poke/avx512/r51p648/test/poke-test_poke_lvl3 50

taskset -c "$PIN" ./build-asm/src/poke/ref/poke_lvl5/test/poke-test_poke_lvl5 20
taskset -c "$PIN" ./build-opt/src/poke/avx512/r51p863/test/poke-test_poke_lvl5 20
```

If `build-opt` selects `r52p431`, use
`build-opt/src/poke/avx512/r52p431/test/poke-test_poke_lvl1` for Level I.
For Public or Modified C, replace `build-asm` with the appropriately configured
`build-ref`. Set `POKE_BENCH_RAW=1` to print individual protocol samples.

### Finite-field arithmetic (GF)

The ASM executable covers scalar field operations; the RADIX-51 executable
covers vector Fp2 layouts. The argument sets the number of dependent calls:

```bash
taskset -c "$PIN" ./build-asm/src/gf/asm/poke_lvl1/poke_bench_gf_poke_lvl1_asm 100000
taskset -c "$PIN" ./build-opt/src/gf/avx512/r51p431/test/poke_bench_gf_poke_lvl1_fp2_51_vec 100000
taskset -c "$PIN" ./build-opt/src/gf/avx512/r51p648/test/poke_bench_gf_poke_lvl3_fp2_51_vec 100000
taskset -c "$PIN" ./build-opt/src/gf/avx512/r51p863/test/poke_bench_gf_poke_lvl5_fp2_51_vec 100000
```

For an `r52p431` Level-I build, the Fp2 benchmark is
`build-opt/src/gf/avx512/r52p431/test/poke_bench_gf_poke_lvl1_fp2_interfaces`,
which accepts `[inner [outer]]`.

### Elliptic-curve routines (EC)

`curve-bench` accepts `--case NAME [outer [inner]]`. Cases include the cubical
ladder, discrete logarithms, scalar multiplication, the three-point ladder,
and double-scalar multiplication. Use `--all` to run every case:

```bash
taskset -c "$PIN" \
  ./build-opt/src/ec/avx512/r51p431/test/curve-bench_poke_lvl1 --case cubical 30 50
taskset -c "$PIN" \
  ./build-opt/src/ec/avx512/r51p431/test/curve-bench_poke_lvl1 --case dlog 20 30
taskset -c "$PIN" \
  ./build-opt/src/ec/avx512/r51p431/test/curve-bench_poke_lvl1 --case xmul 20 10
taskset -c "$PIN" \
  ./build-opt/src/ec/avx512/r51p431/test/curve-bench_poke_lvl1 --case ladder3pt 20 10
taskset -c "$PIN" \
  ./build-opt/src/ec/avx512/r51p431/test/curve-bench_poke_lvl1 --case xdbmul 20 10
```

For levels III/V, replace `r51p431` and `poke_lvl1` with
`r51p648`/`poke_lvl3` or `r51p863`/`poke_lvl5`.
A Level-I RADIX-52 build uses `r52p431` in the executable path.

### Theta and (2,2)-isogeny routines (HD)

`hd-bench` includes complete-chain comparisons and individual isogeny routines:

```bash
taskset -c "$PIN" ./build-opt/src/hd/avx512/r51p431/test/hd-bench_poke_lvl1 --case theta-chain-core 400 100
taskset -c "$PIN" ./build-opt/src/hd/avx512/r51p431/test/hd-bench_poke_lvl1 --case theta-chain-same-input 400 100
taskset -c "$PIN" ./build-opt/src/hd/avx512/r51p431/test/hd-bench_poke_lvl1 --case fair-gluing 16 31 8
taskset -c "$PIN" ./build-opt/src/hd/avx512/r51p431/test/hd-bench_poke_lvl1 --case fair-generic 16 31 8
```

Chain cases accept `[reps [chain-reps]]`; the RADIX-51 `fair-gluing`,
`fair-generic`, `splitting-isogeny`, and `changeofbasis` cases accept
`[reps [samples [warmup]]]`. For levels III/V, replace `r51p431` and
`poke_lvl1` with `r51p648`/`poke_lvl3` or `r51p863`/`poke_lvl5`.
A Level-I RADIX-52 build uses `r52p431` in the executable path.

### Scalar baseline and profiling

To compare RADIX-51 component routines with scalar libraries from the ASM
protocol build, first build matched ASM, then import its archives:

```bash
cmake --preset asm -DPOKE_MATCHED_BASELINE=ON
cmake --build --preset asm -j
cmake --preset opt -DPOKE_BENCH_ASM_BUILD_DIR="$PWD/build-asm"
cmake --build --preset opt -j
```

This option links the ASM GF, EC, and HD archives into the field, curve, and HD
benchmark executables and writes linker maps in `build-opt/`. Rebuild ASM before
the component benchmarks after source changes. Use the same source revision,
compiler, and optimization settings for both builds. An empty
`POKE_BENCH_ASM_BUILD_DIR` uses the local scalar objects from `opt`; clear this
option explicitly when returning to that configuration.

`POKE_COMPONENT_PROFILE=ON` builds `poke-component-profile_poke_lvl*`; scalar
configurations require `POKE_MATCHED_BASELINE=ON`. `POKE_REF_PROFILE=ON` builds
the standalone `poke-profile_poke_lvl1` in a `ref` build. Keep instrumented
measurements in separate build directories when retaining ordinary binaries.

## Development tools

CMake exports a compilation database in each build directory. After configuring
the three presets, refresh the project-wide clangd database with:

```bash
python3 .cmake/update_compile_commands.py --all-backends
```

The repository `.clangd` uses the resulting root `compile_commands.json`.
The helper also configures metadata for RADIX-52, INKE, and profiling sources
under `.cache/clangd/`. Re-run it after adding sources or changing build options.
Build-selection checks run with `python3 .cmake/test_build_config.py`.

Regenerate precomputation sources with
`cmake --build build-ref --target precomp` after installing SageMath.
Public-basis validation is described in
[tests/validation/README.md](tests/validation/README.md).

## Source layout

Sources are organized by mathematical module, then implementation. In the tree
below, `<implementation>` is `r51p431`, `r52p431`, `r51p648`, or `r51p863`.

```text
src/
  gf/
    ref/                     scalar field sources and reference tests
    asm/                     scalar BMI2/ADX assembly kernels and C tests
    avx512/
      include/               shared vector intrinsics
      test/                  shared vector field tests and benchmarks
      r51p431/               level I, radix 2^51
        test/CMakeLists.txt  implementation test registration
      r52p431/               level I, radix 2^52
        test/CMakeLists.txt  implementation test registration
      r51p648/               level III, radix 2^51
        test/CMakeLists.txt  implementation test registration
      r51p863/               level V, radix 2^51
        test/CMakeLists.txt  implementation test registration
  ec/
    ref/                     scalar curve sources and tests
    avx512/
      vec_ecx/               shared vector curve kernels
      test/                  shared vector curve tests
      <implementation>/
        vec_ecx/             curve kernels
        include/             interfaces
        test/                implementation tests and registration
  hd/
    ref/                     scalar theta sources and tests
    avx512/
      hdx/                   shared vector theta kernels
      test/                  shared vector HD harnesses and benchmarks
      <implementation>/
        hdx/                 theta kernels
        include/             interfaces
        test/                implementation tests and registration
  poke/
    ref/                     scalar protocol sources and tests
    avx512/
      test/                  shared vector protocol tests and benchmarks
      <implementation>/
        pokex/               protocol implementation
        test/                implementation tests and registration
  kat/                       KAT harness, generators, and frozen vectors
  precomp/ref/               committed generated constants
  common/generic/            shared runtime support
scripts/                     precomputation scripts and dependencies
.cmake/                      build configuration and clangd tools
tests/validation/            public-basis validation tools
```

The `opt` build selects an AVX-512 implementation in each of `gf`, `ec`, `hd`,
and `poke`. The `asm` build combines `gf/asm` with scalar C in the upper modules.
The remaining mathematical modules use their `ref/` implementations.

Tests are registered in each implementation's `test/CMakeLists.txt`, included
from its `CMakeLists.txt`. Shared vector harnesses live in `avx512/test/`;
implementation-specific fixtures and contracts live in its own `test/`
directory. Local scalar field generators and their Python tests live in the
ignored `asm-generators/` directory when installed; see the assembly notes for
their generation workflow.
