# P431 RADIX-51 GF Experiments

Current integration: the production radix-51 vector path uses the shared
`src/gf/asm/poke_lvl1` scalar kernels. Scalar calculation blocks operate on
`fp_t`/`fp2_t`; `fp2.c` retains the vector layout conversions and
boundary operations. The local scalar `fp2_51.c` and modarith sources were
removed. The experiment log below describes the earlier GF-only work.

The original experiment was GF-only and did not change the production
RADIX-51 EC, HD, or protocol paths at that time.

Current source organization is described in [the GF guide](../README.md).
The historical measurements below retain the symbol names used when recorded.

## Method

The optimization target is a RADIX-51 product/carry/fold window:

```text
low product limbs -> local carry -> fold consumed limb -> reuse temp
```

The goal is to reduce full 19-limb product materialization, stack spill, and
long live ranges while preserving the current strict kernel boundaries.  Fp and
Fp2 multiplication/squaring outputs remain at the current `[2p]` style boundary.
Signed product-domain reducers are not changed unless a separate dirty-input
differential test proves the new correction rule.

Rejected or deferred approaches:

- fixed pre-fold `pR` or `8pR` correction for signed products without proof;
- cross-TU `fp8_51_rdcsgn` inlining, which did not change the caller object;
- same-TU `fp2_51_mul8x1x1` signed reducer copy: it removed calls and shrank
  the stack frame, but increased stack loads and lost cycles;
- local-output `fp2_51_sqr8x1x1` rewrite: alias copies went away, but spill
  increased and the target row slowed down;
- global lazy carry outside the GF kernel boundary.

## Baseline

Environment:

- branch: `r51p431-gf`
- worktree: `.worktrees/r51p431-gf`
- date: 2026-07-01
- build: `build-opt` configured with `-DPOKE_BUILD_TYPE=opt
  -DPOKE_OPT_LVL1_BACKEND=r51p431`
- benchmark command:
  `taskset -c 8 build-opt/src/gf/ref-poke_lvl1/poke_lvl1/test/poke_bench_gf_poke_lvl1_fp2_51_vec 100000`

Correctness baseline:

```text
ctest --test-dir build-opt --output-on-failure -R "fp8_51|fp4_51|fp2_51|radix51"
6/6 tests passed
```

Object baseline:

| symbol | frame | zmm stack stores | zmm stack loads | calls |
| --- | ---: | ---: | ---: | ---: |
| `fp8_51_mul` | 0 | 1 | 1 | 0 |
| `fp8_51_sqr` | 0x500 | 0 | 0 | 2 |
| `fp4_51_mul` | 0x500 | 10 | 10 | 2 |
| `fp4_51_sqr` | 0x500 | 10 | 10 | 2 |
| `fp2_51_mul8x1x1` | 0x1780 | 106 | 68 | 2 |
| `fp2_51_sqr8x1x1` | 0x980 | 19 | 1 | 4 |
| `fp2_51_mul4x2x1` | 0x808 | 37 | 67 | 0 |
| `fp2_51_sqr4x2x1` | 0x780 | 22 | 13 | 1 |
| `fp2_51_mul2x2x2` | 0xd80 | 34 | 38 | 3 |
| `fp2_51_sqr2x2x2` | 0x2c0 | 10 | 0 | 1 |

Benchmark baseline, cycles/call for five pinned runs:

| symbol | run1 | run2 | run3 | run4 | run5 | median |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `fp8_51_mul` | 163.49 | 164.66 | 179.47 | 166.84 | 163.65 | 164.66 |
| `fp8_51_sqr` | 205.39 | 204.03 | 208.37 | 203.50 | 202.73 | 204.03 |
| `fp4_51_mul` | 227.38 | 201.32 | 224.08 | 202.26 | 216.04 | 216.04 |
| `fp4_51_sqr` | 174.08 | 164.57 | 172.17 | 165.95 | 166.47 | 166.47 |
| `fp2_51_mul8x1x1` | 484.47 | 492.64 | 501.57 | 491.54 | 574.70 | 492.64 |
| `fp2_51_sqr8x1x1` | 390.36 | 394.08 | 396.93 | 394.35 | 394.22 | 394.22 |
| `fp2_51_mul4x2x1` | 273.41 | 277.78 | 281.55 | 276.97 | 290.21 | 277.78 |
| `fp2_51_sqr4x2x1` | 265.76 | 282.93 | 263.47 | 250.72 | 258.29 | 263.47 |
| `fp2_51_mul2x2x2` | 345.18 | 349.57 | 351.83 | 353.52 | 340.22 | 349.57 |
| `fp2_51_sqr2x2x2` | 336.03 | 337.02 | 351.98 | 339.77 | 343.21 | 339.77 |

## Experiment Log

Each experiment records correctness, object shape, benchmark median, and verdict.

| experiment | target | correctness | object result | benchmark result | verdict |
| --- | --- | --- | --- | --- | --- |
| benchmark rows | bottom `fp8`/`fp4` rows | pass | no production change | baseline only | kept |
| fused mul square | `fp8_51_sqr` | pass | 0x500/2 calls -> 0 frame/0 calls | 204.03 -> 167.67 | kept |
| inline fold/redc | `fp4_51_mul` | pass | 2 calls -> 1 call | 216.04 -> 188.97 | kept |
| inline square product | `fp4_51_sqr` | pass | 0x500/2 calls -> 0 frame/0 calls | 166.47 -> 140.12 | kept |
| inline product | `fp4_51_mul` | pass | 0 calls but 0x5c8 frame and 28/28 stack refs | 190.09 -> 192.53 | reverted |
| inline signed reducer | `fp2_51_mul8x1x1` | pass, dirty 10000 | unchanged: 0x1780, 106/68, 2 calls | not benchmarked | reverted |
| local outputs | `fp2_51_sqr8x1x1` | pass | 0x980, 19/1, 4 calls -> 0x980, 28/10, 4 calls | 396.14 -> 412.55 single run | reverted |
| same-TU signed reducer | `fp2_51_mul8x1x1` | pass | 0x1780, 106/68, 2 calls -> 0xe88, 93/111, 0 calls | 487.24 -> 506.29 median | reverted |
| lane pR correction | `fp2_51_mul4x2x1` | pass, scalar 10000 | 0x808, 37/67, 0 calls -> 0x948, 42/72, 0 calls | 285.52 -> 294.23 median | reverted |
| carry/fold window | `fp2_51_mul4x2x1` | pass, scalar 10000 | 0x808, 37/67, 0 calls -> 0x8c8, 41/74, 0 calls | 285.52 -> 263.51 median | kept |

Final object shape:

| symbol | frame | zmm stack stores | zmm stack loads | calls |
| --- | ---: | ---: | ---: | ---: |
| `fp8_51_mul` | 0 | 1 | 1 | 0 |
| `fp8_51_sqr` | 0 | 0 | 0 | 0 |
| `fp4_51_mul` | 0x500 | 0 | 18 | 1 |
| `fp4_51_sqr` | 0 | 2 | 2 | 0 |
| `fp2_51_mul8x1x1` | 0x1780 | 106 | 68 | 2 |
| `fp2_51_sqr8x1x1` | 0x980 | 19 | 1 | 4 |
| `fp2_51_mul4x2x1` | 0x8c8 | 41 | 74 | 0 |
| `fp2_51_sqr4x2x1` | 0x780 | 22 | 13 | 1 |
| `fp2_51_mul2x2x2` | 0xd80 | 34 | 38 | 3 |
| `fp2_51_sqr2x2x2` | 0x2c0 | 10 | 0 | 1 |

Final benchmark medians, cycles/call for five pinned runs:

| symbol | run1 | run2 | run3 | run4 | run5 | median |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `fp8_51_mul` | 167.67 | 165.62 | 164.07 | 164.41 | 165.85 | 165.62 |
| `fp8_51_sqr` | 167.69 | 167.77 | 165.11 | 164.90 | 167.67 | 167.67 |
| `fp4_51_mul` | 188.97 | 187.55 | 192.07 | 187.96 | 191.54 | 188.97 |
| `fp4_51_sqr` | 140.12 | 137.56 | 137.83 | 140.30 | 140.76 | 140.12 |
| `fp2_51_mul8x1x1` | 490.39 | 480.76 | 485.84 | 487.24 | 493.80 | 487.24 |
| `fp2_51_sqr8x1x1` | 396.14 | 393.82 | 390.58 | 398.92 | 399.98 | 396.14 |
| `fp2_51_mul4x2x1` | 315.78 | 255.13 | 282.37 | 260.65 | 263.51 | 263.51 |
| `fp2_51_sqr4x2x1` | 259.31 | 252.69 | 246.00 | 249.85 | 248.10 | 249.85 |
| `fp2_51_mul2x2x2` | 391.29 | 336.11 | 365.74 | 341.09 | 346.85 | 346.85 |
| `fp2_51_sqr2x2x2` | 324.91 | 317.09 | 317.33 | 320.55 | 325.31 | 320.55 |

`fp2_51_mul4x2x1` now uses a signed carry/fold window.  Even lanes carry the
`diff=a0*b0-a1*b1` product, so they get a pre-fold `pR` correction; each low
limb is then signed-carried only when it is about to be folded.  The standalone
lane `pR` correction without windowing was correct but slower.  `fp2_51_sqr4x2x1`
is still dominated by one external `fp8_51_mul` call plus final lane selection.
The `8x1x1` multiply still materializes signed product arrays because the signed
reducer lives in a different translation unit and the safe pre-fold correction
has not been proven there.
