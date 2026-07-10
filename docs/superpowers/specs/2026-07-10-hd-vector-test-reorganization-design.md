# HD Vector Test Reorganization Design

## Goal

Reorganize the vectorized HD tests for `r51p431`, `r52p431`, `r51p648`, and
`r51p863` so that correctness and performance have separate entry points,
duplicated correctness checks are consolidated into stronger differential
tests, and every published benchmark has an explicit production-backed timing
boundary.

## Scope

This design covers the vector HD implementation and tests under:

- `src/hd/r51p431/`
- `src/hd/r52p431/`
- `src/hd/r51p648/`
- `src/hd/r51p863/`

It also covers the corresponding CMake registrations and the HD commands and
rows in `README.md` and `performance.md`.

The scalar HD implementation is used as an oracle and benchmark baseline but
is not otherwise reorganized. EC, GF, and protocol tests are outside this
change.

## Current Problems

1. `generic-step-test.c` and `gluing-step-test.c` mix correctness checks,
   fixture construction, timing loops, and benchmark reporting in one `main`.
2. CTest therefore runs benchmark-style loops as part of correctness testing.
3. The chain report exposes several overlapping views (`fixed51`/`fixed52`,
   kernel-normalized, full-prepare, stage split, strategy comparison, and
   prepare breakdown), making it unclear which row is the fair ref comparison.
4. Some correctness paths validate the same functionality through multiple
   weak fixtures or wrapper-to-core comparisons instead of one strong scalar
   oracle.
5. The four backend trees duplicate test organization and CMake registration,
   while backend-specific arithmetic and representation details still require
   local test modules.

## Architecture

Each vector backend exposes exactly two top-level HD test programs:

- `hd-correctness.test_<variant>`: correctness only; registered with CTest.
- `hd-bench_<variant>`: benchmark only; built normally but never registered
  with CTest.

Both programs are modular internally. A shared driver contract supplies the
same command-line behavior and result format across all four backends, while
backend-local modules retain the arithmetic, packing, and range checks that
actually differ between RADIX-51 and RADIX-52 or between security levels.

The common driver layer lives under `src/hd/test/` and contains no field or
curve implementation. Each backend's existing `test/` directory supplies
generic-step, gluing-step, chain, and backend-specific boundary modules.

### Common driver contract

The common interface has these logical operations:

```c
typedef int (*hd_correctness_fn)(void);

typedef struct {
    const char *name;
    hd_correctness_fn run;
} hd_correctness_case_t;

typedef int (*hd_bench_fn)(int outer, int inner);

typedef struct {
    const char *name;
    hd_bench_fn run;
} hd_bench_case_t;
```

Each backend exports its correctness and benchmark case tables. The shared
drivers provide `--list`, `--all`, and `--case NAME`. The correctness driver
runs all cases by default and accumulates failures so that one weak failure
does not hide later domain failures. The benchmark driver requires either
`--case NAME` or `--all`; documentation uses explicit `--case` commands.

## Source Organization

Common files:

- `src/hd/test/hd-test-interface.h`: case-table contracts.
- `src/hd/test/hd-correctness-main.c`: shared correctness dispatcher.
- `src/hd/test/hd-bench-main.c`: shared benchmark argument parsing and
  dispatcher.
- `src/hd/test/HDVectorTests.cmake`: helper that builds the two programs and
  registers only the correctness program.

Backend-local files under each `src/hd/<backend>/test/`:

- `hd-test-support.c` and `hd-test-support.h`: deterministic fixtures,
  representation conversion, projective/canonical comparison, and range
  assertions used by more than one correctness domain.
- `generic-correctness.c`: generic evaluation, doubling, codomain,
  precomputation, theta-to-product, splitting-index, and conversion checks.
- `gluing-correctness.c`: gluing change-of-basis, codomain, ordinary/special
  evaluation, packed layout, and lazy-range checks.
- `chain-correctness.c`: production chain output checked against the scalar
  chain plus six evaluation outputs on the same mathematical fixture.
- `generic-bench.c`: retained production generic-step benchmarks.
- `gluing-bench.c`: retained production gluing-step benchmarks.
- `chain-bench.c`: the two allowed theta-chain benchmark cases.
- `hd-test-cases.c`: backend case tables and optional backend-only correctness
  modules.

For `r51p863`, the current runtime boundary checks and source-level reduction
contract check become correctness modules behind the same top-level
`hd-correctness.test_poke_lvl5` entry. Source paths needed by the contract
check are supplied by CMake compile definitions, not positional CTest
arguments.

The first implementation pass may move code mechanically from the existing
two large files, but the final files must follow these responsibility
boundaries. Test implementation files are compiled as separate translation
units; they are not concatenated with `#include` and macro-renamed symbols.

## Correctness Test Policy

### Strong-test rule

For each production operation, retain one strongest correctness test with:

1. A scalar/ref oracle or independently derived expected value.
2. The same mathematical input for scalar and vector paths.
3. All active vector lanes checked, not only a sink lane.
4. The correct equality relation: canonical equality where normalization is
   part of the contract, projective equality where scaling is permitted.
5. Range checks for lazy outputs before canonicalization when the production
   contract includes a lazy bound.
6. Multiple deterministic fixtures covering ordinary, zero-coordinate,
   special-slot, and backend boundary cases relevant to that operation.

If one existing test strictly covers another with the same oracle and input
class, delete the weaker test. If two weak tests cover different input classes
or output contracts, merge them into one table-driven strong test and retain
both classes as named cases.

Wrapper-to-core equality alone is not a sufficient oracle. It may remain as an
extra assertion inside a stronger scalar differential test, but it does not
justify a separate correctness case.

### Correctness execution

The default CTest command runs the complete correctness suite once with
deterministic fixtures and no cycle counter calls, repetitions, medians,
speedups, or benchmark output. Domain selection remains available for local
diagnosis:

```bash
./hd-correctness.test_poke_lvl1 --case chain
./hd-correctness.test_poke_lvl1 --case gluing
```

CTest registers only the default all-domain invocation and labels it with
`hd;<variant>;vector;correctness;opt`.

## Benchmark Policy

### Registration and execution

`hd-bench_<variant>` is built when tests/benchmarks are enabled but is not an
`add_test()` target. It is run explicitly in a Release build on a pinned core.
The benchmark executable performs fixture setup before timing and consumes
outputs through a volatile sink, but it does not duplicate the correctness
suite.

Benchmark output uses one row per named case and states:

- logical operations or points per timed batch;
- exact scalar/ref and vector functions timed;
- setup included and excluded;
- cycles per batch and per logical operation;
- speedup only when both sides implement the same semantic boundary.

The binary takes repeated outer samples, warms the case before sampling, and
reports the median. Published `performance.md` values come from repeated
pinned-core runs of the matching named case.

### Production-boundary manifest

Every retained generic or gluing benchmark must have a boundary record next
to its case registration containing:

| field | requirement |
|---|---|
| production caller | current caller proving the vector path is deployed |
| ref boundary | exact scalar functions implementing the same logical work |
| vector boundary | exact production vector entry point(s) |
| batch size | equal number of logical points/operations after normalization |
| included setup | work required only by that measured boundary |
| excluded setup | fixture generation and work equally reusable by both sides |
| output contract | same mathematical output relation used by correctness |

A case without a live production caller or an equal semantic boundary is
deleted from the formal benchmark suite. Legacy wrappers and exploratory
alternative kernels may retain correctness coverage when useful but do not
print speedups.

## Theta-Chain Benchmark Boundaries

The current overlapping chain timing rows are replaced by exactly two cases.

### `theta-chain-core`

Purpose: measure the vectorized chain body itself.

- Inputs: all packed/precomputed inputs required by `theta_chain_compute1x`
  are prepared before the timer.
- Timed vector boundary: exactly one `theta_chain_compute1x` invocation.
- Output consumption: enough sink work to prevent dead-code elimination;
  writeback is outside the timer.
- Reporting: vector cycles per chain only.
- No ref speedup is reported because a scalar `strategy + 6 eval` is not the
  same inner boundary.

### `theta-chain-same-input`

Purpose: provide the single fair ref-versus-vector chain comparison.

- Shared starting point: one deterministic fixture containing the same curve,
  kernel, chain length/strategy choice, and six evaluation inputs as
  mathematical objects.
- Timed ref boundary: scalar theta-chain strategy computation plus the six
  scalar special-case evaluations needed for the corresponding outputs.
- Timed vector boundary: all vector-only preparation needed to transform the
  shared mathematical inputs into the production packed inputs, followed by
  `theta_chain_compute1x` and the production writeback needed to reach the
  same output semantics as the ref side.
- Included on the vector side: radix conversion, packing, normalization,
  square-root/recovery, or precomputation work when that work is required only
  to create inputs consumed by the vector chain and is not already available
  in the shared fixture.
- Excluded from both sides: construction of the common mathematical fixture,
  random/deterministic data generation, and setup equally reusable before both
  paths.
- Correctness gate: the correctness suite must first prove that both timed
  paths produce equivalent chain and six evaluation outputs from this fixture.
- Reporting: ref cycles per chain, vector cycles per chain, and vector speedup
  versus ref.

The following former formal chain rows and their dedicated benchmark helpers
are removed unless a helper is still required by correctness code:

- `chain_ref_split`
- `chain_compute_fixed51` / `chain_compute_fixed52`
- `chain_compute_kernel_normalized`
- `chain_strategy22_compare`
- `chain_compute_stages`
- `chain_compute_fullprep`
- `chain_prepare_breakdown`

Strategy alternatives that are not selected by the production caller do not
remain benchmark cases. If they encode a useful invariant, that invariant is
folded into the production chain correctness module.

## CMake and Naming

`HDVectorTests.cmake` receives backend-local sources, include directories,
libraries, variant, and optional correctness-only definitions. It creates:

```text
hd-correctness.test_poke_lvl1
hd-bench_poke_lvl1
hd-correctness.test_poke_lvl3
hd-bench_poke_lvl3
hd-correctness.test_poke_lvl5
hd-bench_poke_lvl5
```

Only the correctness targets are passed to `add_test()`. The active backend
continues to determine the binary path, so `r51p431` and `r52p431` each expose
the lvl1 names in their own build tree without target collisions.

The four backend `CMakeLists.txt` files retain backend-specific include and
link sets but delegate target construction and labels to the shared helper.

## Documentation and Published Results

`README.md` is updated so that:

- correctness commands use `ctest -R '^hd-correctness\.test_'`;
- benchmarks use explicit `taskset -c "$PIN" .../hd-bench_<variant> --case
  <name>` commands;
- no text describes one executable as both correctness and benchmark.

`performance.md` is updated so that:

- obsolete HD executable names and removed chain rows disappear;
- the packed-chain section contains only `theta-chain-core` and
  `theta-chain-same-input`;
- the same-input row explicitly states included vector-only preparation and
  excluded common fixture construction;
- values are refreshed only after the new benchmark binaries pass correctness
  validation and repeated pinned-core measurement.

## Migration and Validation

Migration is done backend by backend while keeping the externally visible
contract identical:

1. Establish the shared drivers and CMake helper.
2. Migrate `r51p431` into the modular correctness and benchmark suites and
   audit every retained boundary against current production callers.
3. Apply the same structure to `r52p431`, preserving RADIX-52-specific types
   and range contracts.
4. Apply it to `r51p648` and `r51p863`; fold the lvl5 boundary and reduction
   contract checks into correctness.
5. Delete the old mixed targets only after the new correctness suite proves
   equivalent or stronger coverage and the new benchmark output is stable.
6. Update README and performance commands/rows.

Validation covers the explicit backend builds:

- `POKE_BUILD_TYPE=r51p431`, `POKE_ACTIVE_VARIANTS=poke_lvl1`
- `POKE_BUILD_TYPE=r52p431`, `POKE_ACTIVE_VARIANTS=poke_lvl1`
- `POKE_BUILD_TYPE=r51p648`, `POKE_ACTIVE_VARIANTS=poke_lvl3`
- `POKE_BUILD_TYPE=r51p863`, `POKE_ACTIVE_VARIANTS=poke_lvl5`

For every build, the new correctness target is built and run through CTest,
the benchmark target is built but confirmed absent from `ctest -N`, and each
documented benchmark case is run once as a smoke check. Final benchmark values
use Release builds, a fixed core, multiple samples, and medians.

## Success Criteria

1. Each backend exposes one HD correctness executable and one HD benchmark
   executable with the same CLI contract.
2. CTest lists and runs only the correctness executable; correctness execution
   contains no benchmark loops or timing output.
3. Every old correctness assertion is mapped to a retained strong test,
   deliberately merged into a stronger test, or explicitly removed as
   duplicate wrapper coverage.
4. Every formal benchmark case maps to a current production caller and an
   explicit timing boundary.
5. Chain benchmarking prints only `theta-chain-core` and
   `theta-chain-same-input`; only the latter reports ref speedup.
6. The same-input chain comparison includes vector-only input preparation and
   reaches the same output semantics as the ref chain plus six evaluations.
7. All four backend correctness suites pass, all benchmark smoke cases run,
   and `git diff --check` passes.
8. README commands and `performance.md` rows match the new binaries and exact
   benchmark boundaries.

## Non-Goals

- Changing HD production arithmetic or vector schedules.
- Retaining legacy or exploratory performance comparisons for historical
  interest.
- Unifying all backend arithmetic test code through a large conditional source
  file.
- Registering benchmarks as CTest performance gates.
- Treating benchmark noise as a correctness failure.
