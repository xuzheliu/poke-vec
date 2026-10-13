# poke-vec

C99 implementation of POKE and INKE, with scalar reference implementations and
AVX-512 vector backends. The optimized POKE backends are:

```text
poke_lvl1 RADIX-52 -> r52p431
poke_lvl1 RADIX-51 -> r51p431
poke_lvl3 RADIX-51 -> r51p648
poke_lvl5 RADIX-51 -> r51p863
```

This README is the entry point for building the project, running KATs and
protocol benchmarks, and locating the lower-level GF, EC, and HD kernels.

## Requirements

- CMake 3.21 or newer
- Clang
- GMP development headers and library
- Python 3 for helper scripts and constant checks
- AVX-512IFMA-capable x86-64 CPU for optimized binaries
- Linux `taskset` for pinned-core benchmarks
- SageMath only when regenerating committed precomputation sources

## Build

Run these commands from the repository root. The three presets build all three
POKE security levels with Clang in Release mode:

| Preset | Directory | Implementation | Runtime requirement |
| --- | --- | --- | --- |
| `ref` | `build-ref/` | Reference C and KAT generators | No AVX-512 requirement |
| `asm` | `build-asm/` | Scalar assembly with reference C upper layers | Linux x86-64, BMI2/ADX |
| `opt` | `build-opt/` | RADIX-51 vector backends, KATs and benchmarks | Linux x86-64, BMI2/ADX and AVX-512 F/DQ/BW/VL/IFMA |

```bash
cmake --preset ref
cmake --build --preset ref -j

cmake --preset asm
cmake --build --preset asm -j

cmake --preset opt
cmake --build --preset opt -j
```

Use `ctest --preset ref`, `ctest --preset asm`, or `ctest --preset opt` to run
registered tests; add `-N` to list them and `-R` to select a subset. Some scalar
protocol stress tests run 1,000 iterations, so use a focused selection during
routine development.

Only `ref`, `asm` and `opt` are public `POKE_BUILD_TYPE` values. The standalone
backend aliases (`r51p431`, `r52p431`, `r51p648`, `r51p863`, `broadwell`) and the
experimental GF-only `POKE_LVL1_GF_BACKEND` selector have been retired. Select a
level or the alternative lvl1 vector backend with:

```bash
cmake --preset opt -DPOKE_ACTIVE_VARIANTS=poke_lvl3
cmake --preset opt -DPOKE_OPT_LVL1_BACKEND=r52p431
```

`opt` defaults to `r51p431`, `r51p648`, and `r51p863`. The RADIX-51 backends share
scalar BMI2/ADX kernels with `asm`; conversion occurs at vector boundaries.
See [the assembly backend notes](src/gf/asm/README.md) for arithmetic contracts.
SQIsign schedule tests are ordinary targets of the RADIX-51 opt build, such as
`hd-sqisign-schedule_poke_lvl1`; they need no separate build directory.

The `ref` family also supports INKE, selected through `POKE_ACTIVE_VARIANTS`,
for example `cmake --preset ref -DPOKE_ACTIVE_VARIANTS=inke_lvl1`.
Presets restore the standard three-level settings when no override is supplied.
Rebuild after changing a selector. Use a fresh directory when changing compilers.

Instruction-set options are explicit: only `opt` enables AVX-512, while the asm
field target enables BMI2/ADX. No preset uses `-march=native`. Compiler support
is required to compile vector code; compatible CPU/OS support is required to run
it. On machines without AVX-512, use `ref` or `asm` as appropriate.

The generated sources under `src/precomp/ref/<variant>/` are committed, so an
ordinary build does not require SageMath. For intentional regeneration:

```bash
cmake --build build-ref --target precomp
```

### Optional performance configurations

These options still serve distinct experiments and default to OFF:

- `POKE_MATCHED_BASELINE=ON`: select `poke_modified.c` in ref/asm for a scalar
  workload matched to the vector protocol. It has no effect on opt.
- `POKE_COMPONENT_PROFILE=ON`: enable component timing; scalar configurations
  also require `POKE_MATCHED_BASELINE=ON`.
- `POKE_REF_PROFILE=ON`: enable the standalone lvl1 reference profiler; requires
  the ref family with `poke_lvl1` enabled.

Automatic loop and SLP vectorization are disabled in all three build families.
This preserves explicit vector intrinsics and the existing ISA permissions;
it does not prohibit AVX instructions in copies or other compiler-generated code.

For RADIX-51 component benchmarks, reuse the matched protocol ASM libraries:

```bash
cmake --preset asm -DPOKE_MATCHED_BASELINE=ON
cmake --build --preset asm -j
cmake --preset opt -DPOKE_BENCH_ASM_BUILD_DIR="$PWD/build-asm"
cmake --build --preset opt -j
```

Use the same source snapshot, compiler and optimization settings in both builds.
This option imports the built ASM EC, HD and GF archives into component
benchmarks and writes linker maps in `build-opt/`. Protocol and correctness
targets retain their normal libraries. Rebuild ASM before rebuilding benchmarks
after source changes. An empty option uses opt's local scalar objects; those
objects can differ from the protocol ASM build even when automatic vectorization
is disabled. Prepared benchmark routines still use their existing test code.

For a one-off run, enable the needed options in the corresponding standard build,
rebuild, then restore the preset and rebuild before ordinary measurements. If
uninstrumented and instrumented binaries must coexist, use a temporary directory
(e.g. `/tmp/poke-ref-profile`) and record its options with the measurements.

```bash
cmake --preset ref -DPOKE_REF_PROFILE=ON
cmake --build build-ref --target poke-profile_poke_lvl1
# Restore the ordinary reference build after profiling.
cmake --preset ref
cmake --build --preset ref -j
```

### Editor navigation

CMake exports a compilation database in each build directory. After configuring
the three presets, generate the project-wide database:

```bash
python3 .cmake/update_compile_commands.py --all-backends
```

The repository `.clangd` uses this root `compile_commands.json`. The command also
configures metadata under `.cache/clangd/` for RADIX-52, INKE and profiling sources;
it does not compile those configurations. Re-run it after adding sources or
changing build options, then restart the clangd language server if needed.
VS Code users opening the parent workspace can run the task
`POKE: refresh project index` to configure all three standard presets and refresh
this database.

Each source gets one command. Shared sources default to the opt configuration,
with lvl1 chosen before lvl3/lvl5 when all levels are enabled. Backend-specific
files retain their own headers and flags. To prioritize a different shared-source
configuration, supply database paths in the desired order, for example:

```bash
python3 .cmake/update_compile_commands.py --all-backends \
  build-ref/compile_commands.json build-opt/compile_commands.json build-asm/compile_commands.json
```

Inactive legacy sources without CMake targets are not added to the database;
clangd may infer their options. Assembly `.S` navigation depends on editor
assembly support and is not equivalent to C semantic navigation.

Build-selection regression checks can be run without compiling protocol code:

```bash
python3 .cmake/test_build_config.py
```

## KAT

The optimized PKE KAT harness compares the selected implementation against
committed vectors generated by the reference implementation.

```text
src/kat/poke_pke_kat.c              KAT harness
src/kat/CMakeLists.txt               target registration
src/kat/vectors/poke_lvl*_pke_kat.h frozen vectors
```

Run all optimized PKE KATs:

```bash
ctest --test-dir build-opt --output-on-failure \
  -R "^poke-pke-kat_poke_lvl[135]$"
```

The reference build contains the vector generators. Regenerate committed
vectors only intentionally, then inspect their diff:

```bash
./build-ref/src/kat/poke-pke-kat-generate_poke_lvl1 > src/kat/vectors/poke_lvl1_pke_kat.h
./build-ref/src/kat/poke-pke-kat-generate_poke_lvl3 > src/kat/vectors/poke_lvl3_pke_kat.h
./build-ref/src/kat/poke-pke-kat-generate_poke_lvl5 > src/kat/vectors/poke_lvl5_pke_kat.h
git diff -- src/kat/vectors
```

## Protocol Benchmarks

The reference and optimized protocol benchmarks use the same harness source:

```text
src/poke/ref/pokex/test/poke-test.c
```

The protocol implementations selected by that harness live under:

```text
src/poke/ref/       reference POKE
src/poke/avx512/r51p431/   RADIX-51 lvl1 POKE
src/poke/avx512/r52p431/   RADIX-52 lvl1 POKE
src/poke/avx512/r51p648/   RADIX-51 lvl3 POKE
src/poke/avx512/r51p863/   RADIX-51 lvl5 POKE
```

Pick a CPU from the current affinity mask, then run matched Release builds:

```bash
taskset -pc $$
export PIN=0

taskset -c "$PIN" ./build-ref/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 100
taskset -c "$PIN" ./build-opt/src/poke/avx512/r51p431/test/poke-test_poke_lvl1 100

taskset -c "$PIN" ./build-ref/src/poke/ref/poke_lvl3/test/poke-test_poke_lvl3 50
taskset -c "$PIN" ./build-opt/src/poke/avx512/r51p648/test/poke-test_poke_lvl3 50

taskset -c "$PIN" ./build-ref/src/poke/ref/poke_lvl5/test/poke-test_poke_lvl5 20
taskset -c "$PIN" ./build-opt/src/poke/avx512/r51p863/test/poke-test_poke_lvl5 20
```

If `build-opt` selects `r52p431`, use
`build-opt/src/poke/avx512/r52p431/test/poke-test_poke_lvl1` for lvl1. Record the
configuration, pin, loop count, command, and median rows in a local benchmark log
when publishing results.

## Kernel Tests and Benchmarks

Lower-level optimized work is grouped into GF, EC, and HD. Correctness tests
are registered with CTest; benchmark executables are run directly and are not
part of the correctness test suite.

List the complete current test surface with:

```bash
ctest --test-dir build-ref -N
ctest --test-dir build-opt -N
```

### GF kernels

```text
src/gf/ref/       scalar finite-field implementation and shared test harnesses
src/gf/avx512/r51p431/   RADIX-51/P431 vector field kernels
src/gf/avx512/r52p431/   RADIX-52/P431 vector field kernels
src/gf/avx512/r51p648/   RADIX-51/P648 vector field kernels
src/gf/avx512/r51p863/   RADIX-51/P863 vector field kernels
```

Run the registered scalar-versus-vector checks and the backend benchmarks:

```bash
ctest --test-dir build-opt --output-on-failure -R "^poke_test_gf"

taskset -c "$PIN" \
  ./build-opt/src/gf/avx512/r51p431/test/poke_bench_gf_poke_lvl1_fp2_51_vec 100000
taskset -c "$PIN" \
  ./build-opt/src/gf/avx512/r51p648/test/poke_bench_gf_poke_lvl3_fp2_51_vec 100000
taskset -c "$PIN" \
  ./build-opt/src/gf/avx512/r51p863/test/poke_bench_gf_poke_lvl5_fp2_51_vec 100000
```

For an `r52p431` lvl1 build, the FP2 benchmark is
`build-opt/src/gf/avx512/r52p431/test/poke_bench_gf_poke_lvl1_fp2_interfaces`.

### EC kernels

Vector EC kernels and their tests are under `src/ec/avx512/<backend>/vec_ecx/` and
`src/ec/avx512/<backend>/test/`. The consolidated `curve-bench` executable covers
`cubical`, `dlog`, `xmul`, `ladder3pt`, and `xdbmul` cases:

```bash
ctest --test-dir build-opt --output-on-failure \
  -R "^curve-correctness\.test_poke_lvl[135]$"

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

Lvl3/lvl5 use the same executable and cases under `src/ec/avx512/r51p648/test/` and
`src/ec/avx512/r51p863/test/`. An `r52p431` lvl1 build uses
`src/ec/avx512/r52p431/test/curve-bench_poke_lvl1` below the build directory.

### HD kernels

Packed `(2,2)`-isogeny-chain sources live under `src/hd/avx512/<backend>/hdx/`; each
backend provides one correctness executable and one benchmark executable:

```bash
ctest --test-dir build-opt --output-on-failure \
  -R "^hd-correctness\.test_poke_lvl[135]$"

taskset -c "$PIN" \
  ./build-opt/src/hd/avx512/r51p431/test/hd-bench_poke_lvl1 --case theta-chain-core 400 100
taskset -c "$PIN" \
  ./build-opt/src/hd/avx512/r51p431/test/hd-bench_poke_lvl1 --case theta-chain-same-input 400 100
```

Lvl3/lvl5 benchmarks are under `build-opt/src/hd/avx512/r51p648/test/` and
`build-opt/src/hd/avx512/r51p863/test/`. An `r52p431` lvl1 build uses
`build-opt/src/hd/avx512/r52p431/test/hd-bench_poke_lvl1`.

## Repository Layout

```text
src/common/      common utilities
src/gf/          ref, asm, and avx512 finite-field implementations
src/ec/          ref and avx512 elliptic-curve implementations
src/hd/          ref and avx512 theta/HD isogeny implementations
src/poke/        ref and avx512 POKE protocol implementations
src/kat/         KAT harness, generators, and frozen vectors
src/precomp/     committed generated precomputations
scripts/         precomputation scripts and their dependencies
.cmake/          build configuration and tooling
tests/validation/ public-basis validation tools and workflow
```

Vector backends live under each module's `avx512/` implementation. Shared
vector tests live in `avx512/test/`; backend-specific tests and their registration
live in `avx512/<backend>/test/`. See [src/README.md](src/README.md) for the source
layout and registration rules.
