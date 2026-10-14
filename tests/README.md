# Correctness tests

Run commands from the repository root. The build families and prerequisites are
described in [the main README](../README.md). Each backend registers its tests in
`src/<module>/avx512/<backend>/test/CMakeLists.txt`; shared test sources live in
`src/<module>/avx512/test/`. A shared source is compiled and run separately for
each selected level. Backend-specific contracts and layout checks stay with
their backend.

The RADIX-51 backends share the curve correctness and benchmark sources, the
three-isogeny differential tests, the generic/gluing theta tests, and the
xDBLMUL protocol-input tests. Their backend registrations define
`POKE_TEST_LEVEL` to select the original level-specific range checks, lane order
and call signatures at compile time. The encryption fixture source is shared by
all four backends: level I uses the frozen key pair, while levels III/V generate
their key pairs as before.

The level-V raw-range, exact ladder-bound and seed-1669 regressions retain
separate sources. RADIX-52 retains its distinct curve, theta and protocol-layout
sources.

## Test suites

| Layer | Main CTest entries | Coverage |
| --- | --- | --- |
| Scalar ASM field | `poke_test_gf_poke_lvl{1,3,5}_asm`, `poke_test_fp_exp_poke_lvl{1,3,5}` | Independent GMP arithmetic, canonical residues, full-width conversions, exact aliases, ABI and output guards; exponent-chain results and operation budgets |
| RADIX-51 vector field | `poke_test_gf_poke_lvl{1,3,5}_{fp8_51_vec_scalar,fp2_51_vec_scalar,fp2_sparse}` | Scalar comparisons, noncanonical inputs, raw Montgomery representatives, range and carry bounds, signed REDC, padding and aliases |
| RADIX-52 field | `poke_test_gf_poke_lvl1_fp2_sparse` | GMP checks of sparse and packed Fp2 representatives, ranges, carries, padding and aliases; broader curve and protocol suites also exercise this backend |
| Vector curves | `curve-correctness.test_poke_lvl{1,3,5}`, `xmul4.test`, `xmul4-packed.test`, `xmul8.test`, `xdbladd4.test` with level suffixes where supported | Scalar comparisons across curve operations and layouts; bit-width edges, projective outputs, range and alias contracts, absence of batch inversion in projective multiplication |
| Vector theta | `hd-correctness.test_poke_lvl{1,3,5}`, `hd-sqisign-schedule.test_poke_lvl{1,3,5}` | Generic and gluing kernels, complete chains, splitting and writeback; independent GMP boundary checks at level V; schedule comparison at all RADIX-51 levels |
| Protocol integration | `xdbmul-protocol-input.test`, `cubical-postmix-protocol-input.test`, `xmul8-protocol.test`, `xmul-batch.test` with level suffixes | Intercept actual production calls and compare their results with scalar oracles; check supported dispatch and output bindings |
| Encryption | `poke-encrypt-tail.test_poke_lvl{1,3,5}`, `poke-encrypt-full-diff.test_poke_lvl{1,3,5}` | Tail layout, every output-slot mapping, multiple scalar seeds, and complete scalar/vector encryption replay |
| Protocol and KAT | `poke-test_poke_lvl{1,3,5}`, `poke-kem-test_poke_lvl{1,3,5}`, `poke-pke-kat_poke_lvl{1,3,5}` | PKE/KEM roundtrips and comparison with frozen reference-generated vectors |

The tail suite links `poke-encrypt-tail-test.c` with
`poke-encrypt-tail-cases.c`. Together they retain the synthetic layout inputs,
the post-isogeny mapping inputs, and the scalar-derived tail cases. The separate
`poke-encrypt-comparison.test` exercises the comparison helper, including rejection
of deliberately perturbed points and curves.

Scalar reference and INKE tests register under their `ref/` directories.
`tests/validation/` contains the [alternative public-basis validation workflow](validation/README.md).

## Reviewer correctness evidence

The lazy-reduction tests support the manuscript's description of boundary and
noncanonical inputs `k*p + delta`, raw output bounds, and scalar/GMP comparisons:

| Claim | Source and execution |
| --- | --- |
| The scalar arithmetic oracle is checked independently | [ASM field test](../src/gf/asm/test/test_fp.c) and [exponent test](../src/gf/asm/test/test_fp_exp.c); configure the `asm` family and use filters `^poke_test_gf_.*_asm$` and `^poke_test_fp_exp_` |
| Vector residues and limb ranges are checked before conversion can hide a wrong reduction | [Fp test](../src/gf/avx512/test/test_fp8_51_vec_scalar.c), [Fp2 test](../src/gf/avx512/test/test_fp2_51_vec_scalar.c), and [sparse/packed GMP test](../src/gf/avx512/test/test_fp2_sparse.c); run `ctest --test-dir build-opt -R '^poke_test_gf_'` |
| Level-V wide values are safe for their actual next consumers | [HD boundary test](../src/hd/avx512/r51p863/test/boundary-test.c), including wide squares, symmetric/asymmetric products, lifted representatives and repeated consumer chains; included in `hd-correctness.test_poke_lvl5` |
| Ladder bounds survive repeated rounds | [GMP round test](../src/ec/avx512/r51p863/test/ladder-range-test.c) and [exact rational inequalities](../src/ec/avx512/r51p863/test/ladder-range-proof.py); run `ctest --test-dir build-opt -R '^ladder-range'` |
| Geometric chain preconditions detect bad inputs | Debug `hd-correctness.test_poke_lvl{1,3,5}` includes fault injection on supported RADIX-51 configurations; [the level-V guide](../src/hd/avx512/r51p863/test/README.md) describes the assertions and seed-1669 KeyGen regression |
| Three-isogeny lazy ranges and repeated tripling are checked | `vec3isog-lazy-contract.test_poke_lvl{1,3,5}` and `vec3isog-xtple-compare-extended.test_poke_lvl{1,3,5}`; available for both level-I backends |

The tripling oracle compares the vector result with repeated scalar `xTPL` and
repeated scalar multiplication by three. The latter oracle preserves infinity
after the point order is exhausted: the differential `xMULv2` formula degenerates
on an infinity input. The suite rejects `(0:0)` and tests exponents immediately
below, at, and above `POWER_OF_3` for each level. This corrects the historical
diagnostic's fixed exponent 163, which crossed the level-I order boundary.

Boundary tests supplement the mathematical input, carry and accumulator bounds.
They do not establish bounds for every possible input by sampling alone. The
manuscript checkout also contains `range-audit-2026-10-09.txt/.json`, a historical
per-call-site audit whose source hashes must be checked before reusing its bounds
for a different source revision.

## Running the suites

```sh
# Scalar ASM and RADIX-51 I/III/V, using the ordinary configured builds.
cmake --build build-asm -j 8
ctest --test-dir build-asm --output-on-failure -j 4
cmake --build build-opt -j 8
ctest --test-dir build-opt --output-on-failure -j 4

# Alternative level-I vector backend.
cmake -S . -B build-r52 -DCMAKE_C_COMPILER=clang \
  -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=opt \
  -DPOKE_OPT_LVL1_BACKEND=r52p431 -DPOKE_ACTIVE_VARIANTS=poke_lvl1
cmake --build build-r52 -j 8
ctest --test-dir build-r52 --output-on-failure -j 4

# Enable level-V chain assertions and their fault-injection checks.
cmake -S . -B build-p863-debug -DCMAKE_C_COMPILER=clang \
  -DCMAKE_BUILD_TYPE=Debug '-DCMAKE_C_FLAGS_DEBUG=-O1 -g' \
  -DPOKE_BUILD_TYPE=opt -DPOKE_ACTIVE_VARIANTS=poke_lvl5
cmake --build build-p863-debug -j 8
ctest --test-dir build-p863-debug --output-on-failure \
  -R '^(hd-correctness\.test|poke-keygen-range\.test)_poke_lvl5$'
```

The scalar level-III/V PKE entries each run 1,000 rounds and carry the `stress`
label. Use `ctest --test-dir build-asm -LE stress --output-on-failure` for a shorter
development run; the same executable accepts a round count for focused checks.
Vector PKE tests retain their ordinary round counts.

## Benchmark harness checks

Arithmetic tests and benchmarks have different purposes. The HD fair benchmark
entries check their prepared mathematical boundaries as well as running small
timing samples. Their Python tests check record collection, failure handling and
boundary metadata. See [the HD benchmark guide](../src/hd/avx512/test/FAIR-BENCHMARK.md).

```sh
python3 .cmake/test_build_config.py
python3 src/hd/avx512/test/test_hd_fair_bench.py
python3 src/hd/avx512/test/test_hd_boundary_kernels.py
HD_FAIR_BUILD_DIR="$PWD/build-opt" python3 src/hd/avx512/test/test_hd_fair_kernels.py
python3 src/poke/avx512/test/test_benchmark_samples.py \
  build-opt/src/poke/avx512/r51p431/test/poke-test_poke_lvl1
python3 tests/validation/test_validation_params.py
```
