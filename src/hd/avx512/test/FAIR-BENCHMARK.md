# RADIX-51 HD microkernel comparisons

These tests compare levels I/III/V at explicit mathematical boundaries. `asm`
means scalar mathematical schedules using the x86 `fp.S`/`fp2.S` field
backend, not an ARM executable. The vector side uses the current RADIX-51
implementation. Ratios include differences in formulas, range management,
representation and interface costs; they are **implementation speedups**, not
isolated SIMD speedups. R52 level I is outside this comparison.

## Build and correctness

An x86 machine with AVX-512 IFMA is required to execute the vector tests. A
successful compilation on another machine is not a functional test result.
For GCC (disable automatic vectorization of the scalar C schedules):

```sh
cmake -S . -B build-fair -DCMAKE_BUILD_TYPE=Release \
  -DPOKE_BUILD_TYPE=opt -DPOKE_OPT_LVL1_BACKEND=r51p431 \
  '-DPOKE_ACTIVE_VARIANTS=poke_lvl1;poke_lvl3;poke_lvl5' \
  -DENABLE_TESTS=ON -DCMAKE_EXPORT_COMPILE_COMMANDS=ON \
  '-DCMAKE_C_FLAGS=-fno-tree-vectorize -fno-tree-slp-vectorize'
cmake --build build-fair -j4 --target \
  hd-bench_poke_lvl1 hd-bench_poke_lvl3 hd-bench_poke_lvl5 \
  hd-correctness.test_poke_lvl1 hd-correctness.test_poke_lvl3 \
  hd-correctness.test_poke_lvl5 hd-sqisign-schedule_poke_lvl1 \
  hd-sqisign-schedule_poke_lvl3 hd-sqisign-schedule_poke_lvl5
ctest --test-dir build-fair --output-on-failure \
  -R 'hd-(correctness|fair-gluing|fair-generic|sqisign-schedule)\.test_'
python3 -m unittest discover -s src/hd/avx512/test -p test_hd_fair_bench.py -v
HD_FAIR_BUILD_DIR="$PWD/build-fair" python3 -m unittest discover \
  -s src/hd/avx512/test -p test_hd_fair_kernels.py -v
```

With Clang use its `-fno-vectorize -fno-slp-vectorize` flags instead. Inspect
`compile_commands.json`: all three scalar field targets must compile `fp.S`
and `fp2.S` with `POKE_GF_ASM=1`, `POKE_GF_EXP_CHAIN=1`. Verify the resulting
binaries with `nm`/`objdump`; selecting an `opt` build alone is insufficient
proof of the scalar backend. Preserve compiler version, flags and binary hashes.

The ordinary correctness tests retain algebraic, noncanonical representative,
lane, alias, projection, change-of-basis, ProductToTheta, ADDComponents, splitting
and final-conversion checks. These algebraic tests do not prove arbitrary random
coordinates define an isogeny. The new fair suites additionally validate genuine
curve/gluing and full-chain fixtures. L5 runs independently. Splitting now checks
all mask bits and times a complete mask on both sides, rather than a scalar
10-candidate search versus only the vector's first candidate.

## Boundaries

| Case | Scalar side | Vector side and output count |
| --- | --- | --- |
| `gluing-codomain-fixed-N` | Prepared N and two product points to the projective coefficients L | Native `gluing_codomain1x8x1x1w`; one L, without scalar export |
| `gluing-eval-general` | Four scalar ADDComponents calls plus the U+V/U-V formula with prepared N/J | `gluing_eval_2x`; two product-point images |
| `gluing-eval-special` | ProductToTheta, squared theta, prepared I multiplication and Hadamard, for two points | `gluing_eval_special_2x`; two images |
| `generic-codomain` | Two 8-torsion theta points to projective B and evaluation frame I | Direct `(NULL,T,NULL,0,1,I2,A4)`; one B/I state |
| `generic-eval-{2,4,8}x` | Exactly N scalar squared-theta/frame/Hadamard evaluations | Native prepared layout, N=2/4/8 where applicable |
| `generic-equal8-2x-vs-{4,8}x` | Four native 2x calls (`vector2`) | Two 4x or one 8x call, eight outputs, directly AB/BA paired |
| `generic-dispatch` | N in-place scalar evaluations with prepared I | Actual `generic_eval_hp`/`generic_eval_hp_no_h`, including internal layout pack/scatter; actual chain point counts; input reset outside clocks |
| `generic-precomp` | Prepared null point to N/D coordinate products | `theta_precomp_1x4x2x1w_3m1s`; one N/D precomputation |
| `generic-double` | Two scalar theta doublings with prepared N/D | `theta_dbl_2x`; two images on nonterminal domains |
| `splitting-isogeny` | Ten even-theta tests, fixed-order matrix selection, dense matrix application to the null and six points, two curve parameters and six x-only product points | Production splitting suffix plus native curve/point writeback; two `(A:C)` curves and six pairs of `(X:Z)` images |
| `changeofbasis` | Prepared four-/two-torsion coordinates to all sixteen matrix entries, reusing the four `uz` products | Production matrix construction after the two initial packed doublings; full native N output |

### Complete splitting and prepared change of basis

Run both comparisons with `--cases splitting-isogeny changeofbasis` in the
collector. Both accept the usual repetitions, samples and warm-up arguments.
Initial input packing and fixture generation are outside both timers. All
subsequent operations and native output writes are inside them. Splitting's
vector output is unpacked into fourteen native x-only records (two curves and
twelve component points); it does not stop at packed intermediate values.
No affine normalization or cross-backend output conversion is requested.

The splitting scalar schedule reuses four squares and six cross-products for
the ten zero tests, scans all ten matrices, and uses the same dense matrix
application as production. The coefficients `0,+/-1,+/-i` are public constants
on both sides. It does not recompute a square root of -1 on every invocation.
The scalar curve formula uses six squares, reusing the common fourth power.
Its multiplication/squaring cost is `142M+10S`: `6M+4S` for the index,
`7*16M` for null/point matrix applications, `6S` for the curves and `6*4M`
for x-only conversion. Matrix selection, additions, tests and writes are also
timed. The current production vector schedule is `19M8+2S8+2S4`; applying the
matrix to the null uses four M8 calls with only half the lanes live. Each of
the three two-point slots uses four further M8 calls and one conversion M8.
This counts the actual production schedule, not a hypothetical two-M8 null map.

`BatchInv8` denotes inversion of eight field elements, costing `21M+I`, where
`I` is one Fp2 inverse. Prepared change of basis therefore compares
`76M+BatchInv8` with `9M8+M4+BatchInv8`. The scalar schedule saves the same four
redundant products as the vector implementation; all four subsequent products
by inverse determinants remain on both sides. Both sides exclude the prepared
doublings. The vector's internal radix conversions, packing, scalar batch
inverse and full matrix output stay in its timed region.

`src/hd/avx512/test/hd_boundary_kernels.py` generates test-only headers from each backend's
current production source at build time. The basis extraction omits exactly
the two initial packed doublings; the splitting extraction retains the Release
chain suffix and the production output writeback. Production source and routing
are unchanged. Generated helpers are compiled in the benchmark translation
unit, so these are complete-boundary kernel measurements rather than timings
of the surrounding chain's machine-code layout. Keep the generated headers,
their hashes and the extraction tests with campaign evidence.

Splitting preflight captures a valid terminal chain and checks its rescaling,
plus all ten splitting classes obtained through invertible public matrices.
Every class checks the two curves and all six pairs of output points against
the scalar production oracle. For the first matrix class, the oracle's
arbitrary square root of -1 is aligned to the vector convention +i before
coordinate comparison. Raw vector outputs are checked for carried limbs and
the public `<2p` bound. Change-of-basis preflight checks all sixteen entries
and duplicated lanes against the original scalar formula, including rescaled
inputs and the row-specific `<3p`/`<2p` output bounds. Deterministic seeds and
coordinate hashes identify both timed fixtures in the JSONL metadata.

Each scalar schedule implements the vector entry's mathematical input/output
boundary using the ASM field backend. Both sides start with their prepared native
representations. Only the required mathematical outputs are generated inside
timing. Scalar production records, initial conversions, fixture generation and
oracle computations are outside clocks. The complete gluing-record composition
has been removed. Fixed-N codomain ends at the vector's native L output; batch
inversion, affine normalization and null/I/J materialization are outside its
timed boundary. Two kernel generators produce **one** codomain.

L5 uses a legal zero-3 gluing fixture obtained from the actual protocol-chain
fixture generator, lifted and doubled by the same exponent as the production
handoff. Its old E0 swap fixture is degenerate and is not used for these fair
rows. All three levels use native codomain L computation; L5's eta occupies a
different lane, and its scalar schedule follows that native output layout. No scalar
replacement of the native L products or arbitrary theta-coordinate permutation
is used. Preflight requires exactly one zero in each squared kernel tuple.

Generic codomain timing uses only the ordinary direct B/I path. The terminal
no-H codomain is checked against its scalar oracle outside timing. Prepared
point evaluation excludes initial scalar/radix conversion; inputs and outputs
have the respective native representations, not the same bytes. The dispatcher
row includes the actual production 2x/4x/8x pack/scatter. No invented common
serialized-point interface is timed. There is no public native 8x no-H entry;
terminal no-H coverage uses 2x, 4x and the actual dispatcher. The terminal
domain is decomposable and production performs no further doubling there;
no terminal doubling timing is reported. Prepared doubling uses the current
nonterminal domain and its valid torsion kernels, rejecting all-zero images. At a six-point
terminal state, the separate eight-output throughput case reuses two valid
points, explicitly, rather than counting inactive lanes as outputs.

`gluing-eval-general-sqisign` and `gluing-eval-core-sqisign` compare the existing
Alg.13 schedules on the **same x86 field backend**, for two outputs. Full includes
the common ADDComponents work; core begins with U/V/W ready. The ASM general
baseline computes the same ADDComponents and U+V/U-V mathematical pipeline.
The production scalar gluing API independently validates the resulting images
outside timing. Existing
`sqisign-schedule` correctness tests remain intact. The schedule provenance is
[LeeJ-art/the-sqisign-vectorization](https://github.com/LeeJ-art/the-sqisign-vectorization/tree/4585fdee33323c423b79f4d218253a74b170c0af),
commit `4585fdee33323c423b79f4d218253a74b170c0af`. This is not a full ARM port or a
ratio between ARM cycles and x86 ticks. No redundant prior precomputation was
invented for an already identical S4+3M4 schedule.

## Fixtures and validation

Only the benchmark targets link the existing deterministic test CTR-DRBG;
production and ordinary correctness targets retain their original RNG. Generic
fair tests reset a 48-byte seed: ASCII `poke-hd-fair-generic-v1` followed by zero
bytes. Fixture labels retain the seed version, round, count and FNV64 state hash.
The hash identifies the generated domain, kernels and evaluated points; source
and binary SHA256 hashes are separate provenance fields. Levels I/III gluing fixtures use `CURVE_E0` and `BASIS_EVEN`. L5 uses the
production-chain generator with 48-byte zero-padded ASCII seed
`poke-hd-fair-gluing-v1`, recorded in the fixture label. The second gluing fixture
rescales evaluation Jacobians with 37..40 and codomain kernel Jacobians with
71..74. Both timed evaluation paths consume the same lifted 8-torsion
Jacobians, N and J values. The scalar production API's 4-torsion record is
used only by the independent correctness oracle.

Raw vector carried-limb/range checks precede normalization on copies. Generic
I2, terminal BI, no-H images, precomputation and doubling are checked below 2p;
Hadamard outputs below 8p. Gluing validates carried outputs and its consumer
contracts. Comparisons check all coordinates (projectively where appropriate),
codomain/frame pairing and downstream consumers. Each scalar adapter is checked
against an independent production oracle before it becomes a timed baseline.
Fair legal-output
comparisons reject all-zero projective tuples even if both implementations
produce them; legacy synthetic algebra comparisons remain unchanged. A failed validation
returns nonzero. The collector rejects the entire run/campaign, including any
samples emitted before a later validation failure.

## Sampling and reproduction

```sh
python3 src/hd/avx512/test/hd_fair_bench.py --build-dir build-fair --output /tmp/hd-fair-run
python3 src/hd/avx512/test/hd_fair_bench.py --recompute /tmp/hd-fair-run > /tmp/recomputed.json
```

Defaults: levels 1/3/5, both fair suites, five independent processes per suite and
level, eight warm-up rounds, 31 alternating AB/BA pairs, 16 equal-work repetitions
per timestamp interval. The in-place dispatcher uses one clock interval per
repetition and sums the integer ticks, restoring inputs before each interval;
its internal pack/scatter stays inside timing. `--processes`, `--samples`, `--warmup`, `--reps`, `--levels`
are configurable. The executable accepts `--case fair-generic 16 31 8` or
`--case fair-gluing 16 31 8` and emits JSONL. A structural example (ticks shown
here are illustrative, not a measurement):

```json
{"kind":"hd_sample","level":1,"case":"gluing-eval-general","backend":"asm","frame":"theta-standard","cache":"prepared-native-N-and-frame","fixture":"real-basis","sample":0,"order":"AB","ticks":123456,"reps":16,"outputs":2,"unit":"tsc_ticks"}
```

Timers are fenced RDTSC **TSC ticks**, not core clock cycles. Legacy text fields
called `cycles` use the same TSC concept; do not mix them into the new tables.
Direct calls and compiler memory barriers keep all output objects observable;
there is no unequal volatile-sink traffic inside the new timed regions. Inspect
the optimized binary to verify calls/IFMA arithmetic remain within timed loops.

The collector saves raw stdout/stderr, integer ticks, divisors, output counts,
frame/cache/fixture keys, invocation metadata, source hashes/diff, build flags,
compiler versions, binary hashes and available CPU/affinity/governor information.
Missing/duplicate/mismatched pairs or process failure invalidate the campaign.
The principal statistic is
`median(all numerator ticks/reps) / median(all denominator ticks/reps)`.
`median_paired_ratio` is a separate statistic; per-process summaries and individual
ratios are retained. Equal-eight summaries use the direct layout pairs. Recompute
validates saved metadata/raw logs without running binaries or changing files.

For stable published measurements, use an otherwise idle supported machine,
choose/pin a physical core, control frequency policy and temperature, repeat and
inspect process-to-process variation. The script only records available settings;
it does not alter host policy. A VM smoke run is validation evidence, not a
Ryzen performance claim. No performance numbers belong in `performance.md`
unless obtained by the project's formal measurement procedure.

Keep the existing `--case theta-chain-same-input 1 1` small regression run for
each level; this change does not require a new protocol performance campaign.
