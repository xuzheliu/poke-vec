# POKE Ladder3pt EA Debug Summary

The current `poke` encryption-stage mismatch is **both a bad test-setup issue and a real remaining bug, but not in the place the original tests suggested**: the pre-normalization protocol debug tests were wrong because they mixed `A24.X` into `ladder3pt_2x4x1x1w`, and after fixing that contract the surviving EA failure points to the scalar `xDBLMUL` side rather than the vector ladder kernel.

## What was wrong in the tests

- `poke.c` production encrypt uses normalized `A` at `src/poke/ref/pokex/poke.c:481`.
- `keygen()` already normalizes `pk->EA` in `src/poke/ref/pokex/poke.c:371` through `src/poke/ref/pokex/poke.c:377`, so replay code must preserve that value instead of recomputing it.
- A large part of the protocol replay/debug family was still feeding `A24.X` into `ladder3pt_2x4x1x1w`:
  - `src/poke/ref/pokex/test/poke-encrypt-stage-kernel.c`
  - `src/poke/ref/pokex/test/poke-encrypt-ladder-protocol-shape.c`
  - `src/poke/ref/pokex/test/poke-encrypt-full-diff.c`
  - `src/poke/ref/pokex/test/poke-encrypt-stage-isog.c`
  - `src/poke/ref/pokex/test/poke-encrypt-stage-mask.c`
  - `src/poke/ref/pokex/test/poke-encrypt-decrypt-correlation.c`
  - `src/poke/ref/pokex/test/xmul-layers-test.c`
  - `src/poke/ref/pokex/test/poke-encrypt-ladder-scalar-shape.c`
  - `src/poke/ref/pokex/test/poke-encrypt-vec-tail-test.c`
- Two lane-focused harnesses were already aligned with production and therefore became useful post-fix controls:
  - `src/poke/ref/pokex/test/poke-encrypt-ladder-lane-swap.c`
  - `src/poke/ref/pokex/test/poke-encrypt-ladder-lane-decouple.c`

## What changed after normalizing the contract

- The rebased ladder harness family now passes normalized `A` and emits `CONTRACT_STATUS=NORMALIZED_A_OVER_C`.
- After that rebase, the focused matrix is stable:
  - `src/poke/ref/pokex/test/poke-encrypt-stage-kernel.c` reports `KERNEL_E0=PASS`, `KERNEL_EA=FAIL`, `FIRST_MISMATCH_STAGE=KERNEL_EA`.
  - `src/poke/ref/pokex/test/poke-encrypt-ladder-protocol-shape.c` still reports `E0_PASS_EA_FAIL`.
  - `src/poke/ref/pokex/test/poke-encrypt-full-diff.c` still reports `FIRST_MISMATCH_STAGE=KERNEL_EA`.

## Why the remaining failure is not the vector ladder kernel

- The strongest evidence comes from the rebased scalar-shape harness:
  - `src/poke/ref/pokex/test/poke-encrypt-ladder-scalar-shape.c` shows `SCALAR_ORACLE_SHAPE shape=PROTOCOL lane=1 status=FAIL`.
  - The same run shows `VECTOR_ORACLE_SHAPE shape=PROTOCOL lane=0 status=PASS` and `VECTOR_ORACLE_SHAPE shape=PROTOCOL lane=1 status=PASS`.
- So after the `A` contract fix:
  - scalar `xDBLMUL` and the bounded 260-bit scalar ladder disagree on EA protocol-shaped inputs,
  - but the vector ladder agrees with the bounded scalar ladder on both protocol lanes.
- That moves the remaining bug signal away from `ladder3pt_2x4x1x1w` and toward the EA-side scalar oracle/path used for comparison.

## Why `ladder3pt-compare` on E0 can still pass

- `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:201` is explicitly same-curve sanity only.
- It exercises `CURVE_E0`, not the protocol-shaped `EA` replay basis.
- It therefore cannot falsify or validate the EA-specific protocol failure.
- Its continued success is consistent with the current evidence: `E0` is fine; the surviving problem is EA-specific.

## EA input validity conclusion

- The dedicated EA precondition audit shows:
  - `EA_DOMAIN_STATUS=VALID`
  - `EA_DIFF_TRIPLE_STATUS=VALID`
- `pk->EA.C == 1`, `PQ3.P`, `PQ3.Q`, and `PQ3.PmQ` are on `EA`, non-zero, and the differential triple is coherent under both `xADD` and scalar `xDBLMUL`.
- So the remaining failure is not explained by broken EA fixture inputs.

## Lane-mechanics conclusion

- `lane-swap` still reports `LANE_SWAP_RESULT=FOLLOWS_EA_DATA`.
- `lane-decouple` still reports `LANE_DECOUPLE_RESULT=NO_CROSS_LANE_COUPLING`.
- This downgrades the lane-index hypothesis: the failure follows EA payload semantics, not lane position.

## Final Verdict

Pre-normalization, several protocol debug tests were indeed set up incorrectly because they passed `A24.X` into `ladder3pt_2x4x1x1w`; post-normalization, the remaining mismatch is **not** a vector ladder kernel mismatch but an **EA-side scalar `xDBLMUL` vs bounded-260-bit ladder semantics mismatch** that still surfaces first as `KERNEL_EA` in the protocol replay path.
