# poke-vec

C99 implementation of POKE (point-based key exchange) and INKE
(intermediate-curve-based key exchange), two isogeny-based PKE/KEM protocol
families.

The codebase is Clang-oriented and uses GMP for big integers, CMake for build
orchestration, and SageMath/Python scripts for constant generation. It contains
six parameter variants:

- `poke_lvl1`, `poke_lvl3`, `poke_lvl5`
- `inke_lvl1`, `inke_lvl3`, `inke_lvl5`

The default build focuses on `poke_lvl1`. Additional POKE or INKE variants can
still be requested explicitly with `POKE_ACTIVE_VARIANTS`. The optimized build
currently targets POKE level 1 and includes RADIX-52/AVX-512 field helpers,
vectorized curve kernels, parallel odd-Weil dlog routines, and packed HD
theta-chain code.

## Status

| Area | Status |
|------|--------|
| Reference POKE/INKE | Explicitly selected variants build through `POKE_BUILD_TYPE=ref`. |
| Optimized POKE | `poke_lvl1` only, selected with `POKE_BUILD_TYPE=opt`. |
| Vector field/curve code | POKE lvl1 RADIX-52/AVX-512 path under `src/gf/opt`, `src/ec/opt`. |
| HD theta optimization | POKE lvl1 packed theta-chain kernels under `src/hd/opt`. |
| Other levels in opt build | Non-optimized variants remain on reference code paths. |

AVX-512 optimized targets require hardware and toolchain support for the
enabled instruction sets, including AVX-512IFMA.

## Dependencies

- Clang
- CMake
- GMP development headers/library
- SageMath for `precomp`
- Python 3 for helper scripts and constant checks

On Debian/Ubuntu-style systems, install the system packages for Clang, CMake,
GMP, Python 3, and SageMath. The repository also has
`ENABLE_GMP_BUILD=ON` for downloading/building GMP through CMake when needed.

## Build

Reference build, default POKE lvl1 variant:

```bash
cmake -S . -B build-ref -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=ref
cmake --build build-ref --target precomp
cmake --build build-ref
```

Reference build with all historical variants:

```bash
cmake -S . -B build-ref-all -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=ref -DPOKE_ACTIVE_VARIANTS="poke_lvl1;poke_lvl3;poke_lvl5;inke_lvl1;inke_lvl3;inke_lvl5"
cmake --build build-ref-all --target precomp
cmake --build build-ref-all
```

Optimized POKE lvl1 build:

```bash
cmake -S . -B build -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=opt
cmake --build build --target precomp
cmake --build build
```

POKE lvl1 GF-only RADIX-52 backend experiment:

```bash
cmake -S . -B build-gf52 -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release -DPOKE_LVL1_GF_BACKEND=modarith52
cmake --build build-gf52 --target precomp
cmake --build build-gf52
```

`POKE_LVL1_GF_BACKEND=modarith52` intentionally stops after GF targets and does
not build EC, id2iso, HD, or protocol targets.

`POKE_ACTIVE_VARIANTS` is a semicolon-separated subset of
`poke_lvl1;poke_lvl3;poke_lvl5;inke_lvl1;inke_lvl3;inke_lvl5`. The default is
`poke_lvl1`, so INKE is not built unless it is requested explicitly.

## Tests

Run all tests in a build directory:

```bash
ctest --test-dir build-ref --output-on-failure
```

Reference protocol smoke and KEM tests for the active variants:

```bash
ctest --test-dir build-ref --output-on-failure -R "poke-test|poke-kem-test"
```

The `poke-test` and `poke-kem-test` target names cover both POKE and INKE
variants, for example `poke-test_inke_lvl1`.

Optimized POKE lvl1 correctness set:

```bash
ctest --test-dir build --output-on-failure -R "poke-test_poke_lvl1|poke-kem-test_poke_lvl1|vec-ec.test_poke_lvl1|ladder3pt-compare.test_poke_lvl1|biscalar-8x.test_poke_lvl1|cubical-ladder2x-weil.test_poke_lvl1|cubical-ladder8x.test_poke_lvl1|dlog-weil-parallel.test_poke_lvl1|hd-gluing-step.test_poke_lvl1|hd-generic-step.test_poke_lvl1|xmul-4way-protocol.test_poke_lvl1|xdbmul-protocol-input.test_poke_lvl1|cubical-postmix-protocol-input.test_poke_lvl1|poke-vxadd-xadd.test_poke_lvl1|poke-encrypt-vec-layout.test_poke_lvl1|poke-encrypt-vec-tail.test_poke_lvl1|poke-encrypt-biscalar-tail.test_poke_lvl1|poke-encrypt-full-diff.test_poke_lvl1|poke-encrypt-comparison.test_poke_lvl1"
```

Common direct test commands:

```bash
./build-ref/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 100
./build/src/poke/opt/poke_lvl1/test/poke-test_poke_lvl1 100
./build/src/ec/opt/poke_lvl1/test/dlog-weil-parallel-bench_poke_lvl1 20 30
./build/src/hd/opt/hd-generic-step.test_poke_lvl1 400 30
```

## Performance

The authoritative benchmark record is [performance.md](performance.md). The
headline measurements there use `BENCH_UNITS=cycles`, `CMAKE_BUILD_TYPE=Release`,
and pinned-core runs with `taskset -c 8` unless a section says otherwise.

Benchmark quickstart from the repository root:

```bash
cmake -S . -B build -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=opt
cmake --build build --target precomp
cmake --build build

taskset -c 8 ./build/src/poke/opt/poke_lvl1/test/poke-test_poke_lvl1 100
taskset -c 8 ./build/src/ec/opt/poke_lvl1/test/dlog-weil-parallel-bench_poke_lvl1 20 30
taskset -c 8 ./build/src/hd/opt/hd-generic-step.test_poke_lvl1 400 30
```

Current POKE lvl1 protocol headline, from the 2026-06-02 refresh:

| Operation | scalar/ref cycles/op | vector/opt cycles/op | speedup |
|-----------|---------------------:|----------------------:|--------:|
| keygen | 159675430.96 | 42101483.67 | 3.79x |
| encrypt | 39645676.12 | 7755697.29 | 5.11x |
| decrypt | 57498540.60 | 14749660.14 | 3.90x |
| keygen+encrypt+decrypt | 256819647.68 | 64606841.10 | 3.98x |

Selected lower-layer results from the latest local performance notes:

| Component | Result |
|-----------|--------|
| `fp2_mul_8x1x1w` | 5.63x speedup vs scalar `fp2_mul`. |
| `fp2_sqr_8x1x1w` | 6.13x speedup vs scalar `fp2_sqr`. |
| `cladder2x_m0` | 4.98x speedup vs scalar two-ladder odd-Weil fixture. |
| `vec_3isog_strategy` | 3.41x speedup vs scalar `ec_eval_three` on the measured fixture. |
| `theta_chain_compute1x` + writeback | 5.25x speedup vs cached scalar HD oracle. |
| `ec_dlog_weil_5` pairing-parallel | 3.14x speedup vs scalar ref routine. |
| `ec_dlog_weil_35` pairing-parallel | 3.71x speedup vs scalar ref routine. |

Before publishing or comparing small deltas, rerun the relevant benchmark from
`performance.md`; several microbenchmarks are sensitive to scheduling noise.

## Project Layout

```text
include/              Public RNG header
design/               Design notes, cleanup notes, and opt implementation notes
scripts/              SageMath/Python constant-generation scripts
src/common/           AES, FIPS202, RNG, timing helpers
src/intbig/           GMP wrapper (`ibz_t`, `ibq_t`)
src/gf/ref/           Reference finite-field implementation
src/gf/opt/           POKE lvl1 RADIX-52/AVX-512 field helpers
src/ec/ref/           Reference Montgomery curves, isogenies, biextension
src/ec/opt/           POKE lvl1 vector curve and odd-Weil dlog code
src/hd/ref/           Reference theta/HD isogenies
src/hd/opt/           POKE lvl1 packed theta-chain kernels
src/quaternion/       Quaternion algebra, ideals, LLL
src/klpt/             KLPT ideal decomposition
src/id2iso/           Ideal-to-isogeny translation
src/poke/ref/         Reference POKE and INKE protocols
src/poke/opt/         Optimized POKE lvl1 protocol path
src/precomp/ref/      Generated per-variant constants
```

Detailed design notes for lazy reduction, EC opt, and HD opt live under
`design/`.

## Constant Generation

Generated constants are committed under `src/precomp/ref/<variant>/`. Regenerate
them after editing parameters or generation scripts:

```bash
cmake --build build-ref --target precomp
python3 verify_constants.py
```

Do not edit generated constant `.c` or `.h` files by hand.

## Important Implementation Notes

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
