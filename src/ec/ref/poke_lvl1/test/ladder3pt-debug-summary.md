# ladder3pt Deep Debug Summary

This document summarizes the current debugging status for the `ladder3pt_2x4x1x1w` path, based on the latest `ladder3pt-deep.test_poke_lvl1` instrumentation and runs.

## Scope

- Target path: vector ladder around `swap_points_2x4x1x1w` + `xDBLADD_2x4x1x1w`.
- Main harness: `src/ec/ref/poke_lvl1/test/ladder3pt-deep-test.c`.
- Build/test command used repeatedly:

```bash
cmake --build . --target ladder3pt-deep.test_poke_lvl1
ctest -R "ladder3pt-deep.test_poke_lvl1" --output-on-failure
```

## High-Level Status

Current layered results remain:

- Layer1 (fp/fp2 deps): PASS
- Layer2a (swap kernel): PASS
- Layer2b (premix mapping): PASS
- Layer2c (postmix algebra): PASS
- Layer2d (trace consistency): PASS
- Layer2e (x2 independence): PASS
- Layer2f (kernel-model equivalence): FAIL
- Layer2g (minimal ladder): FAIL
- Layer2h (short ladder): FAIL
- Layer3 (fixed-260 ladder): FAIL

Interpretation: single-step/local kernels look self-consistent, but multi-step ladder evolution still diverges from scalar expectations.

## Important Persistent Warning

The test repeatedly prints:

- `[Layer2-DBG] final ladder output 52<->64 roundtrip unstable`

So exact 64-domain equality is still noisy/unreliable as the primary correctness signal. The debug process now prefers 52-domain and projective checks.

## Key Confirmed Findings

1. Fixed case behavior is stable:

- For `bits=2`, `pattern=0x2`, `CURVE_E0`, vector output is projectively equal to kernel-model scalar output (`vec52==kernel-model ... proj: YES`) but not exactly equal in representation (`exact: NO`).

2. Final lane extraction path is consistent with kernel-model result:

- `Plan-Step52 final default extraction ... YES`.
- Kernel-model result appears in `z1x1_A` at expected lane pairs (for latest run: lane0 `(6,7)`, lane1 `(2,3)`).

3. Divergence is not immediate in all random runs:

- First mismatch in `Layer2-KMODEL` can occur after several steps (examples seen at steps 3, 7, 9, 13).

4. Typical mismatch pattern in `Plan-Step52`:

- `x3` often still matches while `x2` diverges first.
- Example (latest run):
  - `bits=44`, `m[0]=0x0000053d73e85bad`
  - first mismatch at `step=13`, `bit=0`
  - lane0 `(x2/x3)=N/Y`, lane1 `(x2/x3)=Y/Y`

5. In failing steps, expected model `x2` is frequently not found in any lane pair of `state`/`aux` (`(-1,-1)`), while model `x3` is found at expected `state` lanes (e.g. `(7,6)` and `(3,2)`).

## Instrumentation/Model Updates Added

The following additions were made in `ladder3pt-deep-test.c` to improve signal quality:

- Added 52-domain scalar helpers:
  - `swap_points_52(...)`
  - `scalar_xdbladd_2x4_model_52(...)`
  - `scalar_ladder3pt_bits_prev_kernel_model_52(...)`
- `Layer2-KMODEL` now compares vector output against a 52-domain kernel-model ladder path.
- `debug_fixed_case_stepwise_prev_52(...)` now evolves expected points in 52-domain step-by-step.
- Added stronger mismatch localization for both `x2` and `x3` lane-pair search in `state` and `aux`.
- Extended `Layer2-X2IND` to test evolved states (random pre-steps) before mutation checks.

## Bug Fixes During Debug Harness Development

1. Fixed aliasing in the 52-model xDBL path:

- Previously `x2_dbl_model_52(x2, x2, A)` used in-place input/output and caused incorrect iterative state.
- Fixed by using a temporary point (`x2_new`) and then assigning to `x2`.

2. Hardened projective comparison against `(0,0)` degeneracy:

- `point52_projective_equal(...)` now treats `(0,0)` specially to avoid false positives from cross-product checks.

## What Looks Correct vs What Is Still Suspect

Looks correct:

- Local trace pipeline (`h2 -> sqr/premix -> mul2 -> postmix`) for one-step checks.
- Swap kernel behavior and lane plumbing at local level.
- Final extraction routing (for kernel-model-compatible state).

Still suspect:

- Multi-step scalar model alignment for `x2` evolution (especially across longer bit sequences).
- Either:
  - remaining mismatch in modeled `x2` recurrence/scaling/invariants, or
  - ladder process semantics mismatch not exposed by first-step local checks.

## Representative Failing Samples Seen Recently

- `bits=59`, `m[0]=0x04c49e059b710d8f`, mismatch at `step=9`, bit `0`.
- `bits=44`, `m[0]=0x0000053d73e85bad`, mismatch at `step=13`, bit `0`.
- `bits=21`, `m[0]=0x000000000005cc8e`, mismatch at `step=7`, bit `1`.

These are useful replay anchors for deterministic diagnostics.

## Current Working Hypothesis

The remaining issue is likely in ladder-level state evolution/model semantics (especially `x2` path over many rounds), not in the isolated arithmetic kernels themselves.

## Recommended Next Steps

1. Re-derive `x2` recurrence directly from trace lane algebra used by `xDBLADD_2x4x1x1w` (not from transformed 64-domain formulas).
2. Add per-step invariant checks on `x2` under strict 52-domain projective criteria only.
3. Keep 64-domain checks as secondary diagnostics, not pass/fail criteria.
4. Freeze one failing `(curve1, curve2, m, bits)` case and replay with full per-step dump for `h2/sqr/premix/mul2/postmix` plus lane search.

## File Touches in This Debug Phase

- Heavily modified:
  - `src/ec/ref/poke_lvl1/test/ladder3pt-deep-test.c`
- No functional fix was applied to vector implementation files during this phase:
  - `src/ec/ref/poke_ecx/curve.c`
  - `src/ec/ref/poke_ecx/ec.c`

The changes so far are diagnostic/model-side and intended to isolate the true divergence source.
