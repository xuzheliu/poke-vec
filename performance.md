# POKE Benchmark Results

Measured values use `BENCH_UNITS=cycles`. Unless a section says otherwise,
headline measurements use `CMAKE_BUILD_TYPE=Release`, `taskset -c 8`, and the
median of five sequential pinned-core runs. Protocol scalar-vs-vector totals
compare `build-ref` (`ref`) with `build` (`opt`) for `poke_lvl1`.

For repeated measurements of the same benchmark target, keep the latest local
pinned-core table as the authoritative result. Older same-target measurements
should be summarized only when they explain a change or benchmark-noise
diagnosis. Raw per-run samples should not be kept in this main artifact unless
the distribution itself is the result.

## Layer 1: finite field

### `fp` scalar vs vector interfaces

Command:
`taskset -c 8 ./build/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp_interfaces 100000 20`

Measured on 2026-06-01. The scalar and vector rows use the same fixed generated
field inputs, converted into each interface layout.

| op | interface | lanes | call median | per-`fp` median | scalar baseline | speedup vs scalar |
|---|---|---:|---:|---:|---:|---:|
| add | `fp_add` | 1 | 31.06 | 31.06 | 31.06 | 1.00x |
| add | `fp8_add_mod` | 8 | 86.31 | 10.79 | 31.06 | 2.88x |
| add | `fp4_add_mod` | 4 | 74.40 | 18.60 | 31.06 | 1.67x |
| sub | `fp_sub` | 1 | 25.48 | 25.48 | 25.48 | 1.00x |
| sub | `fp8_sub_mod` | 8 | 91.88 | 11.48 | 25.48 | 2.22x |
| sub | `fp4_sub_mod` | 4 | 55.18 | 13.79 | 25.48 | 1.85x |
| mul | `fp_mul` | 1 | 133.13 | 133.13 | 133.13 | 1.00x |
| mul | `fp8_mont_mul` | 8 | 188.42 | 23.55 | 133.13 | 5.65x |
| mul | `fp4_mont_mul` | 4 | 208.06 | 52.02 | 133.13 | 2.56x |
| sqr | `fp_sqr` | 1 | 134.73 | 134.73 | 134.73 | 1.00x |
| sqr | `fp8_mont_sqr` | 8 | 177.35 | 22.17 | 134.73 | 6.08x |
| sqr | `fp4_mont_sqr` | 4 | 198.26 | 49.56 | 134.73 | 2.72x |

### `fp8_mont_sqr` dedicated square vs multiply-kernel square

Correctness check:
`ctest --test-dir build --output-on-failure -R poke_test_gf_poke_lvl1_fp8_vec_scalar_fips`

Command:
`taskset -c 8 ./build/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp_interfaces 100000 20`

Measured on 2026-06-01 from the same five-run refresh as the `fp` interface
table. `fp8_mont_mul_self` calls
`fp8_montgomery_mul(&r, &r, &r)`, so it measures the multiplication kernel used
as a square operation. `fp8_mont_sqr` uses the dedicated FIPS square product
plus the shared Montgomery reduction path. The two rows produced the same
checksum in all five runs.

| interface | kernel path | call median | call average | per-`fp` median | speedup vs `fp8_mont_mul_self` |
|---|---|---:|---:|---:|---:|
| `fp8_mont_mul` | multiplication, `r * b` | 188.42 | n/a | 23.55 | n/a |
| `fp8_mont_mul_self` | multiplication, `r * r` | 195.22 | n/a | 24.40 | 1.000x |
| `fp8_mont_sqr` | dedicated square | 177.35 | n/a | 22.17 | 1.101x |

The dedicated square saves 17.87 cycles per `fp8` call versus computing the same
square through the multiplication kernel, a 9.15% median-cycle reduction.

### `fp2` scalar vs vector interfaces

Command:
`taskset -c 0 ./build-opt/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_interfaces 100000 32`

Measured on 2026-06-28. The scalar and vector rows use the same fixed generated
`fp2` inputs, converted into each interface layout. The public
`fp2_mul_8x1x1w` and `fp2_mul_4x2x1w` rows use the fused product/REDC kernels.

The `2x4x1w` rows pack two `fp2` values into one `fp8_52` using active lanes
`0/2/4/6`. Add/sub are strict packed `fp8` add/sub on those active lanes; mul uses
one bottom-level `fp8_montgomery_mul`; sqr uses a dedicated square path computing
`re = x^2 - y^2` and `im = 2xy`.

| op | interface | logical `fp2` lanes | call median | per-`fp2` median | scalar baseline | speedup vs scalar |
|---|---|---:|---:|---:|---:|---:|
| add | `fp2_add` | 1 | 49.27 | 49.27 | 49.27 | 1.00x |
| add | `fp2_add_8x1x1w` | 8 | 66.01 | 8.25 | 49.27 | 5.97x |
| add | `fp2_add_2x4x1w` | 2 | 55.11 | 27.55 | 49.27 | 1.79x |
| sub | `fp2_sub` | 1 | 43.20 | 43.20 | 43.20 | 1.00x |
| sub | `fp2_sub_8x1x1w` | 8 | 89.19 | 11.15 | 43.20 | 3.87x |
| sub | `fp2_sub_2x4x1w` | 2 | 58.63 | 29.31 | 43.20 | 1.47x |
| mul | `fp2_mul` | 1 | 566.62 | 566.62 | 566.62 | 1.00x |
| mul | `fp2_mul_8x1x1w` | 8 | 517.22 | 64.65 | 566.62 | 8.76x |
| mul | `fp2_mul_4x2x1w` | 4 | 278.03 | 69.51 | 566.62 | 8.15x |
| mul | `fp2_mul_2x4x1w` | 2 | 272.63 | 136.31 | 566.62 | 4.16x |
| mul | `fp2_mul_2x2x2w` | 2 | 361.55 | 180.78 | 566.62 | 3.13x |
| sqr | `fp2_sqr` | 1 | 352.25 | 352.25 | 352.25 | 1.00x |
| sqr | `fp2_sqr_8x1x1w` | 8 | 436.94 | 54.62 | 352.25 | 6.45x |
| sqr | `fp2_sqr_4x2x1w` | 4 | 273.60 | 68.40 | 352.25 | 5.15x |
| sqr | `fp2_sqr_2x4x1w` | 2 | 280.40 | 140.20 | 352.25 | 2.51x |
| sqr | `fp2_sqr_2x2x2w` | 2 | 341.56 | 170.78 | 352.25 | 2.06x |

#### RADIX-52 `fp2_mul_4x2x1w` windowing check

Command:
`taskset -c 8 build-opt/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_interfaces 100000 8`

Measured on 2026-07-01 from five sequential pinned-core runs on the
`radix51opt-gf` worktree after porting the RADIX-51 signed product/carry/fold
window to the RADIX-52 public `fp2_mul_4x2x1w` interface.  The kept change
pre-corrects diff lanes with `pR`, carries only the low limb about to be folded,
and leaves the public API unchanged.  The `fp2_mul_2x2x2w` `fp4_rdc_signed`
prototype reduced one call in the object but measured slower, so it was
reverted.

| candidate | baseline per-`fp2` median | final/prototype per-`fp2` median | object result | decision |
|---|---:|---:|---|---|
| `fp2_mul_4x2x1w` signed fold window | 72.49 | 69.95 | frame `0x8c8`, stack zmm stores 100 -> 48 | kept |
| `fp2_mul_2x2x2w` via `fp4_rdc_signed` | 179.09 | 180.07 | calls 4 -> 3, no stack-frame win | reverted |

### `fp2` 4x/8x multiplication and square focused benchmark

Command:
`taskset -c 0 ./build-opt/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_vec_mul_sqr`

Measured on 2026-06-28. This focused benchmark keeps only
`fp2_mul/sqr_4x2x1w` and `fp2_mul/sqr_8x1x1w` against the current ref scalar
`fp2_mul/fp2_sqr` baseline in the same binary. The vector rows divide each
packed call by the active logical `fp2` lanes.

| op | implementation | lanes | call median | call average | per-`fp2` median | per-`fp2` average | speedup vs ref scalar |
|---|---|---:|---:|---:|---:|---:|---:|
| mul | `fp2_mul` | 1 | 498.13 | 513.42 | 498.13 | 513.42 | 1.00x |
| mul | `fp2_mul_4x2x1w` | 4 | 277.17 | 275.49 | 69.29 | 68.87 | 7.19x |
| mul | `fp2_mul_8x1x1w` | 8 | 530.09 | 528.74 | 66.26 | 66.09 | 7.52x |
| sqr | `fp2_sqr` | 1 | 344.18 | 342.63 | 344.18 | 342.63 | 1.00x |
| sqr | `fp2_sqr_4x2x1w` | 4 | 276.82 | 280.30 | 69.20 | 70.07 | 4.97x |
| sqr | `fp2_sqr_8x1x1w` | 8 | 445.94 | 445.52 | 55.74 | 55.69 | 6.17x |

### Experimental RADIX-51 `fp2` vector kernels

Command:
`taskset -c 8 ./build-opt-r51/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_51_vec 100000`

Measured on 2026-07-01 from five sequential pinned-core runs on the
`radix51opt-gf` GF-only backend after adding bottom `fp8_51`/`fp4_51` benchmark
rows, routing `fp8_51_sqr` through the fused product/fold schedule, and inlining
the ordinary `fp4_51` square/reduction window where it improved measured
cycles.  `fp2_51_mul4x2x1` also uses a signed product/carry/fold window that
pre-corrects diff lanes with `pR` and carries only the low limb about to be
folded.  These rows do not affect the production RADIX-52 EC/HD/protocol path.
The RADIX-52 reference medians are the current published rows above; `2x2x2w`
uses the interface-table row because there is no matching focused RADIX-52 row
in this artifact.

| op | implementation | lanes | call median | per-`fp` median | RADIX-52 per-`fp` reference | r51/r52 |
|---|---|---:|---:|---:|---:|---:|
| mul | `fp8_51_mul` | 8 | 165.62 | 20.70 | 23.55 | 0.88x |
| sqr | `fp8_51_sqr` | 8 | 167.67 | 20.96 | 22.17 | 0.95x |
| mul | `fp4_51_mul` | 4 | 188.97 | 47.24 | 52.02 | 0.91x |
| sqr | `fp4_51_sqr` | 4 | 140.12 | 35.03 | 49.56 | 0.71x |

| op | implementation | lanes | call median | per-`fp2` median | RADIX-52 per-`fp2` reference | r51/r52 |
|---|---|---:|---:|---:|---:|---:|
| mul | `fp2_51_mul8x1x1` | 8 | 487.24 | 60.91 | 66.26 | 0.92x |
| mul | `fp2_51_mul4x2x1` | 4 | 263.51 | 65.88 | 69.29 | 0.95x |
| mul | `fp2_51_mul2x2x2` | 2 | 346.85 | 173.42 | 180.78 | 0.96x |
| sqr | `fp2_51_sqr8x1x1` | 8 | 396.14 | 49.52 | 55.74 | 0.89x |
| sqr | `fp2_51_sqr4x2x1` | 4 | 249.85 | 62.46 | 69.20 | 0.90x |
| sqr | `fp2_51_sqr2x2x2` | 2 | 320.55 | 160.27 | 170.78 | 0.94x |

#### `fp8_51_mul` AVXSIKE-style product/fold interleaving

Command:
`taskset -c 8 ./build-opt-r51/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_51_vec 100000`

Measured on 2026-07-02 from five sequential pinned-core runs before and after
moving the upper schoolbook product terms in `fp8_51_mul` into the Montgomery
fold window.  The baseline is the current dirty `radix51opt-gf` worktree before
this local `fp8_51_mul` schedule change; the patch leaves the public API and
the `Fp2` product-domain kernels unchanged.

| implementation | baseline median cycles/call | interleaved median cycles/call | change |
|---|---:|---:|---:|
| `fp8_51_mul` | 161.62 | 159.65 | -1.22% |
| `fp8_51_sqr` | 162.76 | 160.87 | -1.16% |
| `fp2_51_sqr8x1x1` | 388.73 | 379.87 | -2.28% |
| `fp2_51_sqr4x2x1` | 246.49 | 243.24 | -1.32% |

#### RADIX-51 `_1rdc` / `_2rdc` AVXSIKE product-combine helpers

Command:
`taskset -c 8 ./build-opt-r51/src/gf/ref/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_51_vec 100000`

Measured on 2026-07-02 on the same dirty `radix51opt-gf` worktree after the
`fp8_51_mul` interleaving experiment above.  The baseline rows used three
sequential pinned-core runs immediately before the helper change.  The
AVXSIKE-helper rows first used five sequential pinned-core runs while
`fp8_51_rdc` still shared the signed `fp8_51_rdcsgn` implementation, then five
more after splitting `fp8_51_rdc` into a plain low-half-normalize REDC and
leaving `fp8_51_rdc_signed` on the signed path.  This isolates the
product-domain combine and reducer-boundary contract:
`_2rdc` uses `mp_dblsubfast`/`mp_subaddfast`, and `_1rdc` uses `mp_mixaddsub`,
then both call `fp8_51_rdc`.

| implementation | simple signed baseline | helper + signed REDC | helper + plain REDC | change vs signed REDC | change vs baseline |
|---|---:|---:|---:|---:|---:|
| `fp2_51_mul8x1x1_2rdc` | 783.29 | 872.63 | 748.46 | -14.23% | -4.45% |
| `fp2_51_mul4x2x1_1rdc` | 507.34 | 539.91 | 473.78 | -12.25% | -6.62% |

The middle column shows why `fp8_51_rdc` and `fp8_51_rdc_signed` must stay
separate for this experiment: AVXSIKE-style `mp_subaddfast`/`mp_mixaddsub`
already performs signed carry and conditional `pR` correction, so routing it
through `fp8_51_rdcsgn` repeats that boundary work.  The plain REDC split
recovers the lost cycles and makes the AVXSIKE helper shape faster than the
earlier simple signed-difference baseline, though these `_1rdc`/`_2rdc`
baselines remain slower than the fully expanded production-style `fp2_51_mul`
kernels.

## Layer 2: curve / cubical ladder

### Production dlog35 Weil-pair fixture

Correctness test:
`ctest -V -R cubical-ladder2x-weil.test_poke_lvl1`

Command:
`taskset -c 0 ./build-opt/src/ec/opt/poke_lvl1/test/cubical-ladder2x-bench_poke_lvl1 30 50`

Measured on 2026-06-28. The binary reports the median across 30 pinned-core
outer runs. Scalar and vector rows use the same production-shaped
`ec_dlog_weil_35` fixture; the comparison is at the cubical-ladder batch
boundary, before final scalar dlog or Weil-ratio assembly.

One measured batch contains 5 production `ec_dlog_weil_35` Weil pairs, i.e. 10
logical `THREE_FIVE_pF` cubical ladders, with `THREE_FIVE_bitlen=299`.
`per_2x_bit` is one two-ladder Weil pair per scalar bit; `per_ladder_bit` is one
logical ladder per scalar bit.

Reference cladder rows use scalar `biext_ladder` over the same directed jobs.
`cladder2x_direct` is the comparison-only direct `biextension_vec.c` loop over
`fp2_*_2x4x1w` and `A24.x`; `cladder2x` uses the internally reordered `curve.c`
path and `curve.A`. The 8x rows measure the production 8x front-end boundary
used for the first four Weil pairs inside `ec_dlog_weil_*_pairing_parallel`.

| cladder path | batch shape | batch median | per-2x bit | per-ladder bit | speedup vs matching ref | cycle reduction vs matching ref |
|---|---|---:|---:|---:|---:|---:|
| `ref_biext_2x` | 5 Weil pairs / 10 ladders | 22580197.88 | 15103.81 | 7551.91 | 1.000x | 0.00% |
| `cladder2x` | 5 Weil pairs / 10 ladders | 3904455.16 | 2611.68 | 1305.84 | 5.783x | 82.71% |
| `cladder2x_fused` | 5 Weil pairs / 10 ladders | 3861811.04 | 2583.15 | 1291.58 | 5.847x | 82.90% |
| `cladder2x_direct` | 5 Weil pairs / 10 ladders | 6887817.24 | 4607.24 | 2303.62 | 3.278x | 69.50% |
| `ref_biext_8x` | 4 Weil pairs / 8 ladders | 17939260.40 | n/a | 7499.69 | 1.000x | 0.00% |
| `cladder8x` | 4 Weil pairs / 8 ladders | 2366690.54 | n/a | 989.42 | 7.580x | 86.81% |

### `curve.c` 3-isogeny chain evaluation

Command:
`taskset -c 8 ./build/src/ec/opt/poke_lvl1/test/vec3isog-bench_poke_lvl1 20 1`

Fixture: `E0` 3-isogeny chain with `POWER_OF_3=162` and six evaluated points.
The benchmark includes per-iteration input copies so every measured call starts
from the same kernel, curve, and evaluation-point snapshot.

| interface | implementation | median | average | per-point median | speedup vs scalar |
|---|---|---:|---:|---:|---:|
| `ec_eval_three` | scalar ref chain evaluation | 7924026.00 | n/a | 1320671.00 | 1.000x |
| `vec_3isog` | `curve.c` linear vector chain evaluation | 31902786.00 | n/a | 5317131.00 | 0.248x |
| `vec_3isog_strategy` | `curve.c` strategy-based vector chain evaluation | 2324612.00 | n/a | 387435.33 | 3.409x |

### x-only scalar multiplication vector interfaces

Correctness test:
`ctest -V -R "vec-ec.test_poke_lvl1"`

Command:
`taskset -c 0 ./build-opt/src/ec/opt/poke_lvl1/test/xmul-vector-bench_poke_lvl1 20 10`

Measured on 2026-06-28. The benchmark fixture is
`E0`, `POWER_OF_2=128`, and `outer=20 inner=10`. Rows measure the native
interface call cost after benchmark-local input setup. The current benchmark
rows expose the 2-way, 4-way, 8-way, and `xMULv3` interfaces that are actually
built in this tree. The `xMULv3` row also computes the successor `[s+1]P`, so it
is only directly comparable when the caller can use that ABI or can ignore the
extra outputs.

| interface | logical points/call | median total | average total | median/point | average/point | speedup vs scalar 1x |
|---|---:|---:|---:|---:|---:|---:|
| `scalar_xMULv2_1x` | 1 | 726347.20 | 765364.74 | 726347.20 | 765364.74 | 1.00x |
| `xMUL_2x4x1x1w` | 2 | 224382.40 | 224095.50 | 112191.20 | 112047.75 | 6.47x |
| `xMUL_4x2x1x1w` | 4 | 418980.40 | 423717.28 | 104745.10 | 105929.32 | 6.93x |
| `xMUL_8x1x1x1w` | 8 | 810635.00 | 817373.84 | 101329.38 | 102171.73 | 7.17x |
| `xMULv3_4x2x1x1w+succ` | 4 | 419307.20 | 422871.22 | 104826.80 | 105717.80 | 6.93x |

### Three-point ladder vector interface

Correctness check:
`ladder3pt-vector-bench_poke_lvl1` validates `ladder3pt_2x4x1x1w` against
two scalar `ec_ladder3pt` calls before timing.

Command:
`taskset -c 0 ./build-opt/src/ec/opt/poke_lvl1/test/ladder3pt-vector-bench_poke_lvl1 20 10`

Measured on 2026-06-28. The fixture uses `E0`, `BASIS_THREE`, and
`NWORDS_FIELD * RADIX = 448` scalar bits. The vector row computes two
three-point ladders with swapped `P`/`Q` inputs in one call.

| interface | logical outputs/call | median total | average total | median/output | average/output | speedup vs `ec_ladder3pt_1x` |
|---|---:|---:|---:|---:|---:|---:|
| `ec_ladder3pt_1x` | 1 | 2340412.40 | 2360991.43 | 2340412.40 | 2360991.43 | 1.00x |
| `ec_ladder3pt_2calls` | 2 | 4680773.20 | 4764694.21 | 2340386.60 | 2382347.10 | 1.00x |
| `ladder3pt_2x4x1x1w` | 2 | 795598.40 | 795806.06 | 397799.20 | 397903.03 | 5.88x |

### x-only double-scalar multiplication vector interfaces

Correctness check:
`xdbmul-vector-bench_poke_lvl1` validates each measured vector result against
`xDBLMUL_bounded()` before timing.

Command:
`taskset -c 0 ./build-opt/src/ec/opt/poke_lvl1/test/xdbmul-vector-bench_poke_lvl1 20 10`

Measured on 2026-06-28. The benchmark fixture is
`E0`, `POWER_OF_2=128`, and `outer=20 inner=10`. Rows measure the native
interface call cost after benchmark-local input setup. For `xDBLMUL_2x4x1x1w`,
the batch inversion, point normalization, `P+Q`, and affine `A/C` preparation
are done by `xDBLMUL_2x4x1x1w_prepare` during setup, not inside the timed hot
kernel call. For `xDBLMUL_1x4x2x1w`, the benchmark setup also performs scalar
recoding and initial `M0_L/M0_R` packaging through `xDBLMUL_1x4x2x1w_prepare`;
the timed function receives only the package. `xDBLMUL_4x_active1` and
`xDBLMUL_4x_active2` still execute the same 4-way implementation, but the
reported useful-lane cost only charges one or two checked output lanes.

| interface | logical outputs/call | median total | average total | median/output | average/output | speedup vs scalar 1x |
|---|---:|---:|---:|---:|---:|---:|
| `scalar_xDBLMUL_1x` | 1 | 1014936.20 | 1017396.90 | 1014936.20 | 1017396.90 | 1.00x |
| `scalar_xDBLMUL_2x` | 2 | 2202966.40 | 2227429.62 | 1101483.20 | 1113714.81 | 0.92x |
| `xDBLMUL_1x_4x2x1w` | 1 | 273980.00 | 294159.90 | 273980.00 | 294159.90 | 3.70x |
| `xDBLMUL_1x4x2x1w` | 1 | 181830.00 | 203193.79 | 181830.00 | 203193.79 | 5.58x |
| `xDBLMUL_2x_4x2x1w` | 2 | 540006.60 | 531768.77 | 270003.30 | 265884.39 | 3.76x |
| `xDBLMUL_2x4x1x1w` | 2 | 347449.20 | 370528.69 | 173724.60 | 185264.35 | 5.84x |
| `xDBLMUL_4x_active1` | 1 | 776815.00 | 774183.71 | 776815.00 | 774183.71 | 1.31x |
| `xDBLMUL_4x_active2` | 2 | 704022.20 | 706262.77 | 352011.10 | 353131.39 | 2.88x |
| `xDBLMUL_4x` | 4 | 702251.40 | 718893.39 | 175562.85 | 179723.35 | 5.78x |
| `vec_biscalar_8x1w` | 8 | 1423765.00 | 1430721.85 | 177970.62 | 178840.23 | 5.70x |

## Layer 2.5: HD theta opt kernels and packed chain boundary

The lvl1 opt build compiles the `generic_step.c`, `gluing_step.c`, and
`spiliting_step.c` vector kernels into `poke_hd_poke_lvl1` and exposes the
packed chain boundary through `theta_chain_compute1x()`. The early rows below
are kernel-local scalar-vs-vector measurements. The "Packed `(2,2)` chain
compute" subsection is a protocol-shaped chain-boundary benchmark, and the
lvl1 optimized protocol calls the same prepare, compute, and writeback boundary
from `src/poke/opt/pokex/poke.c`.

Correctness check:
`ctest --test-dir build-opt --output-on-failure -R "hd-generic-step|hd-gluing-step"`

Commands:

- Generic step kernel-local rows: `taskset -c 0 ./build-opt/src/hd/opt/hd-generic-step.test_poke_lvl1 400 30`
- Packed chain: see the refreshed subsection command below.
- Gluing step: `taskset -c 0 ./build-opt/src/hd/opt/hd-gluing-step.test_poke_lvl1 200000`

### Generic theta evaluation

| interface | logical points/batch | batch cycles | per-point cycles | speedup vs scalar |
|---|---:|---:|---:|---:|
| `theta_isogeny_eval` scalar ref | 1 | 4093.51 | 4093.51 | 1.00x |
| `theta_generic_eval_2x` | 2 | 1464.66 | 732.33 | 5.59x |
| `theta_generic_eval_4x` | 4 | 2599.06 | 649.76 | 6.30x |
| `theta_generic_eval_8x` | 8 | 4784.68 | 598.08 | 6.84x |

### Theta doubling

| interface | logical points/batch | batch cycles | per-point cycles | speedup vs scalar |
|---|---:|---:|---:|---:|
| `double_point` scalar ref | 1 | 7274.53 | 7274.53 | 1.00x |
| `theta_dbl_2x` | 2 | 2539.02 | 1269.51 | 5.73x |

### Theta precomputation

| interface | cycles/call | speedup vs scalar |
|---|---:|---:|
| `theta_precomputation` scalar ref | 7658.51 | 1.00x |
| `theta_precomp_1x8x1x1w` | 2167.95 | 3.53x |
| `theta_precomp_1x4x2x1w_2s2m` | 2009.44 | 3.81x |
| `theta_precomp_1x4x2x1w_3m1s` | 1899.03 | 4.03x |


### Theta product structure to elliptic product

Command:
`taskset -c 8 ./build/src/hd/opt/hd-generic-step.test_poke_lvl1 400 30`

Measured on 2026-06-01. The benchmark compares
the scalar ref-side `theta_product_structure_to_elliptic_product()` against the
RADIX-52 `theta_to_product_1x4x2x1w()` kernel on the same theta-null input. The
test harness uses a high-repetition internal loop for this sub-benchmark.

| interface | cycles/call | speedup vs scalar |
|---|---:|---:|
| `theta_product_structure_to_elliptic_product` scalar ref | 5185.21 | 1.00x |
| `theta_to_product_1x4x2x1w` | 704.28 | 7.36x |

### Generic codomain

Command:
`./build/src/hd/opt/hd-generic-step.test_poke_lvl1 400 10`

Measured on 2026-06-05. The `3m4` helper keeps the cached-domain interface so it
can be used by the full opt chain; the old `1x8x1x1w` helper remains as the
comparison baseline.

| operation | scalar cycles | vector cycles | speedup |
|---|---:|---:|---:|
| `theta_isogeny_comput` direct codomain vs `theta_codomain_8torsion_1x8x1x1w` | 10857.90 | 2518.51 | 4.31x |
| cached codomain vs `theta_codomain_8torsion_1x8x1x1w` | 9411.06 | 3046.92 | 3.09x |
| `theta_isogeny_comput` direct codomain vs `theta_codomain_8torsion_1x4x2x1w_3m4` | 10857.90 | 2241.47 | 4.84x |
| cached codomain vs `theta_codomain_8torsion_1x4x2x1w_3m4` | 9411.06 | 2286.55 | 4.12x |

### Packed `(2,2)` chain compute

Command:
`taskset -c 0 ./build-opt/src/hd/opt/hd-generic-step.test_poke_lvl1 400 100`

Measured on 2026-06-28. Results below are the median of three pinned-core runs;
each run reports averages over `chain_reps=100`. The test verifies
`theta_chain_compute1x()` against the protocol-shaped ref
point-evaluation path, then times the ref and opt boundaries separately. The
stage rows are separate microbenchmarks; the measured rows are timed end-to-end
in one loop.

The ref comparison row is now aligned to the oracle boundary after the six
special-eval inputs have already been constructed. It measures
`theta_chain_comput_strategy()` plus six `theta_chain_eval_special_case()` calls
on the cached protocol-shaped inputs. The shared input construction around
`eval_dimtwo_isog` (`lift_basis`, Jacobian `ADD`, and `jac_to_xz`) is not charged
to the ref oracle.

The opt row measures `theta_chain_compute1x()` from packed RADIX-52 Montgomery
kernel/eval/curve inputs. This includes the three current opt stages: x-only
stack and gluing package, packed generic `(2,2)` chain, and final
splitting/product conversion for six special-eval points. The prepare row times
the production `theta_chain_prepare_compute1x_inputs_with_affine_A()` path
without benchmark-only affine-A self-checks.

| path | cycles/op | speedup vs ref oracle |
|---|---:|---:|
| ref `strategy + 6 eval`, cached eval inputs | 19091788.08 | 1.00x |
| opt `theta_chain_compute1x` + writeback, packed inputs | 2895424.37 | 6.59x |
| opt prepare inputs + `theta_chain_compute1x` + writeback | 3679335.79 | 5.19x |

Opt stage split:

The share column is normalized to the measured opt prepare+compute+writeback
row. Since the stage rows are separate microbenchmarks, they are useful for
cost attribution but are not expected to sum exactly to the end-to-end measured
row.

| opt stage | cycles/op | share of measured opt full path |
|---|---:|---:|
| prepare inputs feeding `theta_chain_compute1x` | 952903.94 | 25.90% |
| `theta_chain_compute1x` only | 2805779.21 | 76.26% |
| `theta_chain_writeback_ec_point_52` only | 221.92 | 0.01% |
| separately timed staged total | 3682011.71 | 100.07% |
| measured compute + writeback | 2895424.37 | 78.69% |
| measured prepare + compute + writeback | 3679335.79 | 100.00% |

The HD/opt cost before entering `theta_chain_compute1x()` is the prepare-input
stage: 952903.94 cycles/op, or 25.90% of the measured full opt path. As a
measured end-to-end delta, fullprep over compute+writeback is 783911.42
cycles/op, or 21.31%.

Vectorized `(2,2)` strategy comparison:

The opt chain now also checks the vector-cost-model schedule `stragey22` against
the same scalar oracle.  The model-estimated chain cost is slightly lower than
the ref-derived schedule (`3379382.71` vs `3383610.71` model units, `1.0013x`),
with a different initial gluing prefix (`56, 34, 22, 13` instead of
`49, 34, 21, 13, 8`).  The measured compute-only timing is noisy at this
granularity; the end-to-end compute+writeback row is more stable.

| strategy | avg `theta_chain_compute1x` | avg compute + writeback |
|---|---:|---:|
| ref `strategies[2]` | 2805779.21 | 2895424.37 |
| vector `stragey22` | 2765017.18 | 2857047.98 |
| speedup, old/new | 1.0147x | 1.0134x |

The same three `chain_reps=100` runs as the headline packed-chain table above
were used for this summary, taking the median of each reported field.

Ref oracle split:

| ref stage | cycles/op | share |
|---|---:|---:|
| `theta_chain_comput_strategy` | 15337914.80 | 80.34% |
| six `theta_chain_eval_special_case` calls | 3124177.44 | 16.36% |
| separately timed split total | 18427359.23 | 96.52% |
| measured `strategy + 6 eval` | 19091788.08 | 100.00% |

The split total is 3.48% below the measured end-to-end ref oracle in the same
three-run refresh, so treat the split as cost attribution rather than a
replacement for the measured `strategy + 6 eval` row.

Input-preparation diagnostics:

These rows are refreshed from the same three pinned-core command runs, taking
the median of each reported field; this sub-benchmark uses the command's first
argument, `reps=400`.

| prepare sub-benchmark | cycles/op |
|---|---:|
| full prepare | 903622.17 |
| kernel/eval RADIX-64 to RADIX-52 conversion | 8800.42 |
| precomputed point preparation after kernel/eval already RADIX-52 | 952903.94 |
| 6-way RADIX-64 batch inversion | 108078.65 |
| 8-way RADIX-64 batch inversion | 109569.58 |
| 6-way RADIX-52 batch inversion | 83242.61 |
| RADIX-64 batch inversion plus affine curve coefficients | 108222.68 |
| x/y recovery in RADIX-64 fixture path | 2053350.65 |
| x/y RHS without sqrt | 7579.48 |
| four RADIX-64 square roots, old path | 1968646.91 |
| two RADIX-64 square roots | 1067831.82 |
| two `1/(2yP)` inversions | 105003.40 |
| 2-way RADIX-52 y recovery from `P` and `PmQ` | 1470.32 |
| final RADIX-52 output packing | 4107.42 |

### Gluing step interface comparisons

Correctness test and benchmark:
`taskset -c 8 ./build/src/hd/opt/hd-gluing-step.test_poke_lvl1 200000`

Unless noted otherwise, results are from 2026-06-01 and are the median of five
pinned-core runs. The test compares each candidate path against the listed
reference path used by the gluing step fixture.

| operation | reference path | candidate path | logical points/call | reference batch cycles | candidate batch cycles | reference point cycles | candidate point cycles | speedup vs reference |
|---|---|---|---:|---:|---:|---:|---:|---:|
| Jacobian add components | 4x scalar `jac_add_components` | `jac_addcomponents_4x2x1w` | 4 | 30019.83 | 6547.41 | 7504.96 | 1636.85 | 4.59x |
| gluing change of basis | scalar full-from-8 fragment | `gluing_changeofbasis_packed_1x8x1x1w` | n/a | 180062.00 | 104853.60 | n/a | n/a | 1.72x |
| gluing codomain | 2x scalar `base_change` + codomain lanes | `gluing_codomain_lowlat_1x8x1x1w` | 2 | 27014.18 | 5148.28 | 13507.09 | 2574.14 | 5.25x |
| product-to-theta | 4x scalar `base_change` | 2x `gluing_product_to_theta_2x` calls | 4 | 41989.42 | 7461.87 | 10497.36 | 1865.47 | 5.63x |
| product-to-theta | 4x scalar `base_change` | `gluing_product_to_theta_4x` | 4 | 41989.42 | 7285.85 | 10497.36 | 1821.46 | 5.76x |
| product-to-theta | 2x vector calls | `gluing_product_to_theta_4x` | 4 | 7461.87 | 7285.85 | 1865.47 | 1821.46 | 1.02x |
| special gluing eval | 2x scalar `gluing_eval_point_special_case` | `gluing_eval_special_2x` | 2 | 27377.09 | 5401.99 | 13688.55 | 2700.99 | 5.07x |

The change-of-basis row was refreshed on 2026-06-06 with five pinned-core runs
and now compares the scalar full-from-8 fragment against the production packed
entry used by `theta_chain_compute1x`. The current gluing-step benchmark covers
the packed change-of-basis path, low-latency codomain, 4-way product-to-theta,
special eval, and Jacobian add-component helpers. The 4x product-to-theta path
is only slightly faster than two 2x calls in this fixture, but both are over 5x
faster than four scalar `base_change` calls.

#### General gluing eval 2x wrapper

Correctness and benchmark command:
`taskset -c 8 ./build/src/hd/opt/hd-gluing-step.test_poke_lvl1 200000`

Measured on 2026-06-01 from the same five pinned-core runs as the gluing-step
table. The `gluing_eval_2x` wrapper takes already-packed
`PX/PY/PZ/QX/QY/QZ/A`, packed `yyxx`, and packed `N`; it performs
`jac_addcomponents_4x2x1w` followed by `gluing_eval_components_2x` internally
without scalar input packing, output unpacking, or repacking. Correctness checks
confirm exact equality with the split vector path and projective equivalence with
the current legacy `gluing_eval_point` path on the same gluing fixture.

| operation | scalar reference | vector interface | logical points/call | scalar batch cycles | vector batch cycles | scalar point cycles | vector point cycles | speedup |
|---|---|---|---:|---:|---:|---:|---:|---:|
| general gluing eval core | scalar `ref_gluing_eval_components` | `gluing_eval_components_2x` | 2 | 51347.28 | 9647.10 | 25673.64 | 4823.55 | 5.32x |
| general gluing eval end-to-end oracle | scalar `jac_to_xz_add_components` + `ref_gluing_eval_components` | `gluing_eval_2x` | 2 | 82846.14 | 16132.55 | 41423.07 | 8066.28 | 5.14x |
| general gluing eval legacy comparison | legacy `gluing_eval_point` with internal Jacobian add | `gluing_eval_2x` | 2 | 127679.28 | 16132.55 | 63839.64 | 8066.28 | 7.91x |

This wrapper still has visible run-to-run noise, so use repeated pinned-core
medians before treating small deltas as meaningful.

### Gluing stack y-recovery

Correctness check:
`ctest --test-dir build --output-on-failure -R "vec-ec.test_poke_lvl1"`

Command:
`taskset -c 8 ./build/src/ec/opt/poke_lvl1/test/lift-recovery-4x-bench_poke_lvl1 50 10000`

Measured on 2026-05-20 with `CMAKE_BUILD_TYPE=Release`.  Two pinned-core runs
are recorded because this small EC kernel is sensitive to local scheduling
noise.  `vector_recovery_core` measures only
`lift_point_from_y_and_next_4x2x1w()` on already-packed `fp8_52 / 4x2x1w`
inputs.  `vector_pack_kernel_unpack` includes the current benchmark wrapper
that packs four separated `fp2_52t` inputs, calls the vector kernel, and unpacks
the result back to four scalar Jacobian points.

| interface | logical recoveries/call | run1 median | run2 median | per-lane median range | speedup vs 4 scalar calls |
|---|---:|---:|---:|---:|---:|
| 4x `lift_point_from_y_and_next` scalar | 4 | 30261.24 | 31235.69 | 7565.31-7808.92 | 1.000x |
| `lift_point_from_y_and_next_4x2x1w` core | 4 | 7828.08 | 7802.41 | 1950.60-1957.02 | 3.866x-4.003x |
| pack + vector core + unpack | 4 | 11428.49 | 12431.45 | 2857.12-3107.86 | 2.513x-2.648x |

Conclusion: if the gluing stack directly keeps the `fp8_52 / 4x2x1w` layout,
y-recovery is approximately a 4x win.  If every call temporarily packs and
unpacks four separated `fp2_52t` values, data movement eats a large part of the
gain, but the path is still clearly faster than four scalar recoveries.

## Layer 3: POKE protocol

### POKE lvl1 scalar vs vector totals

#### Current workspace refresh (2026-06-26)

Validation for this refresh:

- Ref: `cmake --build build --target poke-test_poke_lvl1`
- Opt: `cmake --build build-opt --target poke-test_poke_lvl1`

Both benchmark binaries were refreshed with `cmake --build`. The benchmark
runs below completed successfully; `poke-test.c` checks ciphertext encoding and
decrypt correctness inside every measured loop.

Benchmark commands:

- Scalar: `taskset -c 0 ./build/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 1000`
- Vector/opt: `taskset -c 0 ./build-opt/src/poke/opt/poke_lvl1/test/poke-test_poke_lvl1 1000`

The table records the per-stage medians printed by the current `poke-test.c`.
The total row uses the benchmark's `total median`, computed per loop as
`keygen_i + encrypt_i + decrypt_i` before taking the median. Use these rows as
the current headline protocol totals for this workspace.

| operation | scalar/ref cycles/op | vector/opt cycles/op | speedup |
|---|---:|---:|---:|
| keygen | 165434874.00 | 37839747.50 | 4.37x |
| encrypt | 39068693.00 | 6749503.00 | 5.79x |
| decrypt | 57314780.00 | 12997634.00 | 4.41x |
| keygen+encrypt+decrypt | 262875162.00 | 58777716.00 | 4.47x |

The 2026-06-26 refresh uses a slower REF-side implementation aligned with the
upstream reference behavior, so the scalar/ref numbers are not directly
comparable to the earlier retained scalar baseline. The vector/opt total median
is `58777716.00` cycles/op, with a current total speedup of `4.47x` against this
REF baseline.

#### Radix-51 generated-scalar refresh (2026-07-02)

This experimental row records the current `radix51opt` workspace after replacing
the radix-51 scalar field core with the modarith-generated implementation and
addition chain. The global protocol ABI still keeps the existing 64-bit boundary;
the generated radix-51 code is used behind the radix51 scalar `fp2_51` path.

Validation for this refresh:

- `cmake --build build-radix51opt --target poke-test_poke_lvl1 poke-kem-test_poke_lvl1`
- `ctest --test-dir build-radix51opt --output-on-failure`
- `git diff --check`

Benchmark command:

- `taskset -c 0 ./build-radix51opt/src/poke/radix51opt/poke_lvl1/test/poke-test_poke_lvl1 1000`

The table records the median across five independent pinned-core runs of the
binary-reported per-stage `median` fields. The previous vector/opt column is the
2026-06-26 headline row above, retained here as the nearest published protocol
baseline.

| operation | 2026-06-26 vector/opt cycles/op | 2026-07-02 radix51opt cycles/op | change vs vector/opt | speedup vs scalar/ref |
|---|---:|---:|---:|---:|
| keygen | 37839747.50 | 33831096.00 | -10.59% | 4.89x |
| encrypt | 6749503.00 | 5751813.00 | -14.78% | 6.79x |
| decrypt | 12997634.00 | 12016797.00 | -7.55% | 4.77x |
| keygen+encrypt+decrypt | 58777716.00 | 52612615.00 | -10.49% | 5.00x |

Superseded/diagnostic notes:

- 2026-06-02 pinned ref/opt headline row is superseded by the current table
  above; its scalar/ref total was `256819647.68` cycles/op and its vector/opt
  total was `64606841.10` cycles/op.
- 2026-06-01 pinned ref/opt headline row is superseded by the current table; its
  vector/opt total was `67174646.92` cycles/op.
- 2026-05-29 ten-run pinned ref/opt table: same benchmark target as the current
  workspace refresh above, so the full table is not kept here.
- 2026-05-30 `lazy-reduction` cross-check: unpinned 10-loop diagnostic used to
  distinguish scheduler noise from a ref-side regression. It confirmed the
  slower ref sample was best treated as noise, but it is not a stable headline
  benchmark.

### POKE lvl1 dlog Weil routines

Command:
`taskset -c 0 ./build-opt/src/ec/opt/poke_lvl1/test/dlog-weil-parallel-bench_poke_lvl1 20 30`

Measured on 2026-06-28 after refreshing the benchmark fixture. Results are the
binary-reported medians across 20 pinned-core outer runs. The benchmark
constructs fixed `ec_dlog_weil_5` and `ec_dlog_weil_35` fixtures with high
nonzero dlog outputs using deterministic `order - {7,17,103,409}` scalar
offsets, runs the scalar reference and pairing-parallel implementation on the
same inputs, and checks that all four output scalars match. These full-routine
rows include both the pairing front-end and the final `fp2_dlog_*` tail.

| routine | scalar ref cycles/op | pairing-parallel cycles/op | speedup |
|---|---:|---:|---:|
| `ec_dlog_weil_5` | 8975964.63 | 2254562.17 | 3.98x |
| `ec_dlog_weil_35` | 29733372.33 | 6501225.57 | 4.57x |

Tail split from the same refreshed fixture:

| routine | full opt cycles/op | measured tail | tail cycles/op | front-end estimate | tail share |
|---|---:|---|---:|---:|---:|
| `ec_dlog_weil_5_pairing_parallel` | 2254562.17 | `fp2_dlog_5e_4x` | 143115.60 | 2111446.57 | 6.35% |
| `ec_dlog_weil_35_pairing_parallel` | 6501225.57 | `fp2_dlog_35_4x` | 1746666.77 | 4754558.80 | 26.87% |

The previous 2026-06-01 row used a lower-digit fixture and is superseded by the
2026-06-28 refresh above. Older temporary instrumentation that wrapped only the
10 scalar/vector cubical ladder calls is superseded by the current dlog
benchmark above and by the standalone `cubical-ladder2x-bench` table, which has
a clearer fixture boundary.

### Ref profiling benchmark: three-stage totals

`poke_lvl1` was refreshed on 2026-05-06 with the detailed profiling build;
`poke_lvl3` and `poke_lvl5` rows are retained from the previous ref profiling
run. These rows are profiling-only ref stage totals; use the POKE lvl1
scalar-vs-vector table above for current headline protocol totals.

| variant | loops/runs | keygen | enc | dec |
|---|---|---:|---:|---:|
| `poke_lvl1` | 2x100 | 174512582.28 | 40470921.61 | 59871798.97 |
| `poke_lvl3` | 5 | 600387988.00 | 144592233.40 | 218972428.20 |
| `poke_lvl5` | 5 | 1577327945.00 | 351474809.80 | 520616699.20 |

### Ref profiling benchmark: dlog vs theta strategy+eval

| variant | keygen_dlog35 | dec_dlog5 | dlog_total | keygen_theta | dec_theta | theta_total | dlog/theta |
|---|---:|---:|---:|---:|---:|---:|---:|
| `poke_lvl1` | 40002088.37 | 8737501.66 | 48739590.03 | 20422955.58 | 20517076.79 | 40940032.38 | 1.19x |
| `poke_lvl3` | 144808881.00 | 35269859.00 | 180078740.00 | 72276938.20 | 74014980.00 | 146291918.20 | 1.23x |
| `poke_lvl5` | 356097081.80 | 81969646.20 | 438066728.00 | 176441242.60 | 180058428.00 | 356499670.60 | 1.23x |

### Ref profiling benchmark: dlog vs theta share

| variant | keygen+dec_total | dlog_total_pct | theta_total_pct |
|---|---:|---:|---:|
| `poke_lvl1` | 234383259.89 | 20.79% | 17.47% |
| `poke_lvl3` | 819355864.60 | 21.98% | 17.85% |
| `poke_lvl5` | 2097939697.20 | 20.88% | 16.99% |

### Ref profiling benchmark: dlog internal priority

| routine | top_target | weil_odd_calls | monodromy_calls | biext_ladder_calls | fp2_dlog_calls |
|---|---|---:|---:|---:|---|
| `ec_dlog_weil_5` | `weil_odd/monodromy/biext_ladder` | 5 | 10 | 10 | 4 `fp2_dlog_5e` |
| `ec_dlog_weil_35` | `weil_odd/monodromy/biext_ladder` | 5 | 10 | 10 | 4 `fp2_dlog_35` |
