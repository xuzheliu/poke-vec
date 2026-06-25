# theta_chain_compute1x Debug Notes

Updated: 2026-05-27

## Current Failure

`hd-generic-step.test_poke_lvl1` currently fails in the full-chain oracle check:

```text
theta_chain_compute1x strategies[2] full fixture returned failure
```

The failure happens before writeback/oracle comparison because
`theta_chain_compute1x()` returns `0`.  Temporary diagnostics showed the return
point is the final splitting handoff:

```text
theta_chain_apply_final_splitting_2x52()
  -> get_index_splitting_1x(current_null) returns 0
```

So the immediate symptom is that the opt chain's final `current_null` has no
detected splitting index.

## Debug Already Done

### 1. Reproduced The Failure

Commands run:

```sh
cmake --build build --target hd-generic-step.test_poke_lvl1
ctest --test-dir build --output-on-failure -R hd-generic-step.test_poke_lvl1
./build/src/hd/opt/hd-generic-step.test_poke_lvl1 1
```

Result:

```text
theta_chain_compute1x strategies[2] full fixture returned failure
```

### 2. Tested Whether Splitting Index Failure Is A Strict-Reduction Artifact

The first hypothesis was that `get_index_splitting_1x()` was missing a zero
candidate because the candidate was represented as `p` or another lazily reduced
multiple of `p`, not as physical zero.

Temporary tests:

- Replaced the strict physical-zero mask with the existing `[0, 2p)` helper
  `fp8_zero_mod_p_mask_8x1x1w()`.
- Also tested several `fp8_cond_sub_p()` passes on the splitting candidates
  before applying the strict zero mask.

Result:

- The failure did not change.
- Temporary diagnostics reported no strict-zero candidates and no `[0,2p)`
  zero candidates.

Conclusion:

The current `theta_chain_compute1x()` failure is not explained by a simple
missing strict reduction at the final splitting zero test.

### 3. Checked The Same Splitting Kernel On The Ref Final Codomain

Temporary diagnostics packed
`ref_chain.steps[ref_chain.length - 2].codomain.null_point` into
`theta_point_2x52_t` and called the same `get_index_splitting_1x()`.

Result:

```text
ref final splitting found=1 i=3 j=0
```

Conclusion:

`get_index_splitting_1x()` can find the splitting index for the reference final
theta-null point.  The final splitting helper is therefore probably not the
primary source of the full-chain failure.

### 4. Checked Related Lower-Level Tests

Commands run:

```sh
ctest --test-dir build --output-on-failure -R hd-gluing-step.test_poke_lvl1
ctest --test-dir build --output-on-failure -R vec-ec.test_poke_lvl1
```

Results:

- `hd-gluing-step.test_poke_lvl1` passed.
- `vec-ec.test_poke_lvl1` passed.

Conclusion:

The existing standalone gluing tests and shared vector EC recovery tests still
pass.  The remaining bug is likely in the production-shaped handoff between the
gluing prefix and the generic theta chain, not in every isolated subkernel.

### 5. Checked The Gluing Zero-Index Assumption

Temporary diagnostics printed the reference first-step gluing zero index for the
current production fixture.

Result:

```text
ref first_step.zero_idx=3
```

Conclusion:

For the current fixture, the opt-side assumption in
`theta_chain_first_gluing_state_2x52()` that the first gluing codomain uses
`zero_idx = 3` matches the reference.  The mismatch is not caused by an obvious
wrong `zero_idx` branch in this fixture.

### 6. Tested Simple Y-Sign Flips In Input Preparation

Because the ordinary gluing eval path is sign-sensitive, temporary experiments
flipped the recovered `yP52` sign for lane 0, lane 1, and both lanes in
`theta_chain_prepare_compute1x_packed_inputs()`.

Result:

The full-chain failure did not change.

Conclusion:

A trivial global sign flip of the two seed y-coordinates is not sufficient to
explain or fix the current final splitting failure.

### 7. Added A Production-Shape Gluing Handoff Oracle

A diagnostic `theta_chain_debug_gluing_handoff()` was added to export the exact
state that `theta_chain_compute1x()` feeds into the generic loop before the loop
mutates it.  The test reconstructs the scalar reference first gluing step with
`gluing_comput()` and `gluing_eval_basis()` and compares by projective theta
equality.

Checked values:

- first `current_null` against `ref first_step.codomain`;
- first `current_dual_products/current_null_products` against scalar
  `theta_precomputation()` on the same codomain;
- `gluing_I` against `ref first_step.precomputation`;
- fixed special slots from `gluing_eval_special_2x()` against scalar
  `gluing_eval_point_special_case()`;
- every initial generic stack slot from `gluing_eval_2x()` against scalar
  `gluing_eval_basis()` for the same stack points.

Result:

The gluing handoff oracle passed.  The test then continued to the original
full-chain check and still failed at the final splitting handoff.

Conclusion:

The first gluing codomain package, the special-case gluing evals, and the
ordinary gluing-eval stack entries are not the first source of divergence for
the current production fixture.

### 8. Traced The Generic Loop Round By Round

The diagnostic was extended to mirror the scalar generic loop after gluing.  For
each round it compares:

- the selected kernel stack slot before `theta_codomain_8torsion_1x8x1x1w()`;
- the vector codomain/precomputation output from
  `theta_codomain_8torsion_1x8x1x1w()`;
- the fixed eval slots and remaining stack slots after `generic_eval_hp()`.

Command run:

```sh
cmake --build build --target hd-generic-step.test_poke_lvl1
ctest --test-dir build --output-on-failure -R hd-generic-step.test_poke_lvl1
```

Result:

```text
generic trace fixed round=123 slot=0 projective mismatch point=0 coord=1 base=0
```

For `poke_lvl1`, `POWER_OF_2 = 128`, so `theta_chain_compute1x()` uses
`n = POWER_OF_2 - 2 = 126`.  Round 123 is the first of the two final
non-middle generic rounds.  In the scalar reference this round uses
`bool1 = 0`, `bool2 = 0`.

Conclusion:

The first observed state divergence is not in gluing and not in the generic
kernel/codomain computation before the eval push.  It appears when pushing eval
points through a `bool2 = 0` generic step.  The current optimized chain still
uses `generic_eval_hp()`, whose `theta_generic_eval_*()` path always applies
the final Hadamard, matching the `bool2 = 1` formula:

```text
H(I * H(S(P)))
```

The scalar reference for `bool1 = 0`, `bool2 = 0` instead leaves the output in
the dual frame:

```text
I * H(S(P))
```

This frame mismatch is now the strongest root-cause hypothesis for the final
missing splitting index.

## Current Root-Cause Direction

The best-supported conclusion is now narrower:

`get_index_splitting_1x()` is receiving an opt `current_null` that is not
projectively equivalent to the reference final theta-null point because the
optimized generic eval push does not yet respect the scalar `bool1/bool2` frame
semantics in the final two rounds.

The gluing handoff has been checked and should no longer be treated as the
primary suspect for this fixture.  The first observed divergence is in the eval
push after round 123, where the scalar reference uses `bool1 = 0`, `bool2 = 0`
and therefore omits the final Hadamard.

Important current-code boundaries:

- `theta_chain_apply_final_splitting_2x52()` still fails because
  `get_index_splitting_1x(current_null)` sees the wrong final state.
- `theta_chain_compute1x()` currently calls `generic_eval_hp()` for every
  generic round.
- `generic_eval_hp()` routes to `theta_generic_eval_2x/4x()`, which implement
  the `bool2 = 1` output-frame formula with a final Hadamard.
- The scalar `theta_isogeny_eval()` uses three frame cases:
  `bool1=0,bool2=1`, `bool1=0,bool2=0`, and `bool1=1,bool2=0`.

## Next Debug Steps

### 1. Add A Frame-Aware 2x Generic Eval Path

Add a narrow helper, for example:

```c
theta_generic_eval_frame_2x(out, P, I, bool1, bool2)
```

It should reproduce scalar `theta_isogeny_eval()` frame semantics:

- `bool1 = 0`, `bool2 = 1`: current `theta_generic_eval_2x()` behavior;
- `bool1 = 0`, `bool2 = 0`: compute `I * H(S(P))` with no final Hadamard;
- `bool1 = 1`, `bool2 = 0`: compute `I * H(S(H(P)))` with no final Hadamard.

Keep this helper scoped to the final two chain rounds first.  The high-throughput
`generic_eval_hp()` path can stay unchanged for the middle rounds where
`bool2 = 1`.

### 2. Update `theta_chain_compute_glued_2x52()` Round Dispatch

In the generic loop, after `theta_codomain_8torsion_1x8x1x1w()`:

- if `bool2 == 1`, continue using `generic_eval_hp()`;
- if `bool2 == 0`, iterate over active 2x slots and call the new
  frame-aware helper.

This should align the optimized eval state with the scalar reference for rounds
123 and 124 without changing the middle-round packed HP path.

### 3. Re-run The Round Trace

Expected next diagnostic result after the frame fix:

- the round 123 fixed-slot mismatch should disappear;
- if another mismatch appears, use its first reported round/slot as the next
  root-cause boundary;
- if the trace reaches final splitting, confirm `get_index_splitting_1x()` finds
  the same reference index, expected `(i,j) = (3,0)` for the current fixture.

### 4. Then Re-run The Original Oracles

After the trace passes, run the original regression commands again:

```sh
cmake --build build --target hd-generic-step.test_poke_lvl1
ctest --test-dir build --output-on-failure -R hd-generic-step.test_poke_lvl1
ctest --test-dir build --output-on-failure -R hd-gluing-step.test_poke_lvl1
ctest --test-dir build --output-on-failure -R vec-ec.test_poke_lvl1
```

Do not change splitting zero-test semantics unless a final opt/ref theta-null
that is already projectively matched still fails the packed splitting search.

## Verification Commands To Keep Running

```sh
cmake --build build --target hd-generic-step.test_poke_lvl1
ctest --test-dir build --output-on-failure -R hd-generic-step.test_poke_lvl1
ctest --test-dir build --output-on-failure -R hd-gluing-step.test_poke_lvl1
ctest --test-dir build --output-on-failure -R vec-ec.test_poke_lvl1
```

## Ref Last-Two-Step Frame Experiment - 2026-05-27

Tested changing `theta_chain_comput_strategy()` only for the 8-torsion-rich path:

```text
penultimate step: (bool1, bool2) = (0, 1)
ultimate step:    (bool1, bool2) = (0, 0)
```

The accidental first edit to `theta_chain_comput_balanced()` was restored; the remaining experiment is only in `theta_chain_comput_strategy()`.

Verification run after rebuilding `poke-test_poke_lvl1`:

```sh
cmake --build build --target poke-test_poke_lvl1
./build/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 1
./build/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 5
```

Both protocol smoke runs passed. This supports the alternative frame schedule: keep the penultimate step as the ordinary `(0,1)` generic step, then make the ultimate step a `(0,0)` step. For the optimized chain this means the previous round-123 fixed-slot mismatch should disappear under the new oracle, but the last step still needs a frame-aware codomain/eval path: the final step must produce the `(0,0)` codomain null and evaluation multiplier and must evaluate fixed output slots without the final Hadamard before final splitting.

## KEM Verification Under Ref Frame Experiment - 2026-05-27

After the `(0,1)` penultimate and `(0,0)` ultimate experiment in `theta_chain_comput_strategy()`, rebuilt and ran the available KEM tests:

```sh
cmake --build build --target poke-kem-test_poke_lvl1 poke-kem-test_inke_lvl1 poke-kem-test_inke_lvl3 poke-kem-test_inke_lvl5
ctest --test-dir build --output-on-failure -R "poke-kem-test_(poke_lvl1|inke_lvl1|inke_lvl3|inke_lvl5)"
```

Result:

- `poke-kem-test_poke_lvl1`: failed immediately, including with one direct loop.
- `poke-kem-test_inke_lvl1`: passed.
- `poke-kem-test_inke_lvl3`: passed.
- `poke-kem-test_inke_lvl5`: passed.

Important interpretation: the passing direct ref `poke-test_poke_lvl1` run used the ref executable path, while ctest currently uses the opt `poke_lvl1` executable. Under this build, both opt `poke-test_poke_lvl1` and opt `poke-kem-test_poke_lvl1` still fail, so the `(0,1)->(0,0)` frame schedule is not yet consumed by the optimized lvl1 POKE path.

## Ref-Side POKE/KEM Verification - 2026-05-27

The earlier `build` ctest result was opt-side and is not the criterion for this ref-frame experiment.  Rebuilt the ref-side targets in `build-ref`:

```sh
cmake --build build-ref --target poke-test_poke_lvl1 poke-kem-test_poke_lvl1
ctest --test-dir build-ref --output-on-failure -R "^(poke-test_poke_lvl1|poke-kem-test_poke_lvl1)$"
```

Result:

```text
poke-test_poke_lvl1      Passed
poke-kem-test_poke_lvl1  Passed
```

So the ref-side frame schedule
`penultimate = (0,1)`, `ultimate = (0,0)` is validated by both POKE smoke and POKE KEM in `build-ref`.

## Current Modification Plan - 2026-05-27

Adopt the ref-validated last-two-step frame schedule as the oracle for the opt
debug path:

```text
middle rounds:     (bool1, bool2) = (0, 1)
penultimate round: (bool1, bool2) = (0, 1)
ultimate round:    (bool1, bool2) = (0, 0)
```

Equivalently, in the opt generic loop, `bool1` should stay `0` for the
8-torsion-rich chain, and `bool2` should stay `1` until the last generic round
only.  This differs from the old opt/ref schedule:

```text
penultimate round: (bool1, bool2) = (0, 0)
ultimate round:    (bool1, bool2) = (1, 0)
```

The existing `theta_codomain_8torsion_1x8x1x1w()` already has `bool1/bool2`
parameters.  Under the new schedule it can be called with `(0,0)` in the final
round to produce the final codomain in the no-H output frame:

```text
codomain/output high half = B, not H(B)
eval multiplier low half  = I
```

So the smallest opt-side codomain change is the round dispatch, not a separate
codomain interface.  Keep the branch public: it depends only on the round index,
not on secret data.

The eval side still needs a new no-final-H path for the final round.  Current
`generic_eval_hp()` always routes through `theta_generic_eval_2x/4x/8x()`, and
those helpers compute:

```text
H(I * H(S(P)))
```

The final `(0,0)` round needs:

```text
I * H(S(P))
```

Therefore the final round should not call the current `generic_eval_hp()`
directly.  Add a no-H eval helper for the final round, then dispatch like this:

```text
if (bool2 == 1):
    generic_eval_hp(slots, 2 * active_slots, I)
else:
    generic_eval_hp_no_h(slots, 2 * active_slots, I)
```

For the current final fixed-output boundary, `HD_OPT_CHAIN_FIXED_SLOTS = 3`.
Each `theta_point_2x52_t` slot contains two theta points, so the final fixed
eval has six logical points.  According to `performance.md`:

```text
3 * 2x     = 3 * 2054.73 = 6164.19 cycles
4x + 2x   = 3594.57 + 2054.73 = 5649.30 cycles
8x padded = 6487.04 cycles
```

Thus the performance-oriented final no-H eval path should mirror the current
`generic_eval_hp()` tail policy and use `4x + 2x` for six points.  A temporary
correctness-first patch may call a 2x no-H helper three times, but the intended
optimized path is `theta_generic_eval_4x_no_h` plus
`theta_generic_eval_2x_no_h`, wrapped by a `generic_eval_hp_no_h()` that follows
the same 8x/4x/2x batching rules as `generic_eval_hp()`.

Precomputation timing should remain unchanged:

- `current_dual_products/current_null_products` are the constants for the
  current round's domain and are available before that round starts.
- `theta_codomain_8torsion_1x8x1x1w()` computes the current round's codomain and
  eval multiplier `I`.
- After a non-final round, `theta_chain_precomp_from_high_null_2x52()` computes
  the next round's `current_dual_products/current_null_products` from the new
  codomain null.
- The final round does not need next-round theta precomputation; it only needs
  the final `(0,0)` codomain null and no-H fixed-slot eval before final
  splitting.

Expected verification order after implementing the opt dispatch/no-H eval:

```sh
cmake --build build --target hd-generic-step.test_poke_lvl1
ctest --test-dir build --output-on-failure -R hd-generic-step.test_poke_lvl1
ctest --test-dir build --output-on-failure -R hd-gluing-step.test_poke_lvl1
ctest --test-dir build --output-on-failure -R vec-ec.test_poke_lvl1
```

The first expected signal is that the previous round-123 fixed-slot mismatch
disappears under the new oracle.  If a new mismatch appears, use the first
reported round/slot as the next debug boundary.

## Opt Last-Round No-H Implementation - 2026-05-27

Implemented the current modification plan in the opt generic chain path:

- changed the opt generic loop frame schedule to keep the penultimate round on
  the ordinary `(bool1, bool2) = (0, 1)` path;
- changed only the ultimate round to `(bool1, bool2) = (0, 0)`;
- added `theta_generic_eval_2x_no_h()` and `theta_generic_eval_4x_no_h()`;
- added `generic_eval_hp_no_h()` so the ultimate fixed-output eval uses the
  intended `4x + 2x` shape for six logical fixed points, matching the current
  `generic_eval_hp()` packing/scatter style but omitting the final Hadamard;
- updated the round-trace diagnostic to use the same `(0,1) -> (0,0)` schedule
  and no-H ultimate eval as production.

Verification run:

```sh
cmake --build build --target hd-generic-step.test_poke_lvl1
ctest --test-dir build --output-on-failure -R hd-generic-step.test_poke_lvl1
ctest --test-dir build --output-on-failure -R hd-gluing-step.test_poke_lvl1
ctest --test-dir build --output-on-failure -R vec-ec.test_poke_lvl1
```

Results:

- `hd-generic-step.test_poke_lvl1`: passed.
- `hd-gluing-step.test_poke_lvl1`: passed.
- `vec-ec.test_poke_lvl1`: passed.

Conclusion:

The previous round-123 fixed-slot mismatch disappears under the ref-validated
last-two-step schedule, and the full `theta_chain_compute1x()` fixture now
passes the scalar oracle in `hd-generic-step.test_poke_lvl1`.


## Multi-Fixture Production-Shape Check - 2026-05-27

Extended `hd-generic-step.test_poke_lvl1` so the theta-chain full fixture check
runs multiple independently generated keygen-shaped inputs instead of a single
sample.

Current policy:

- `CHAIN_FULL_FIXTURE_CASES = 8`;
- each case regenerates the production-shaped `q`, `E12`, `T1/T2/T1m2`, and six
  protocol eval points;
- each case checks the gluing handoff trace;
- each case checks `theta_chain_compute1x()` against the scalar oracle for both
  `strategies[2]` and `stragey22`.

Verification run:

```sh
cmake --build build --target hd-generic-step.test_poke_lvl1
ctest --test-dir build --output-on-failure -R hd-generic-step.test_poke_lvl1
```

Result:

- `hd-generic-step.test_poke_lvl1`: passed with eight production-shaped
  fixtures.

Conclusion:

The current alignment is no longer a single-fixture result.  Within the current
HD generic-step regression, the gluing handoff and full chain oracle remain
consistent across eight independently generated keygen-shaped inputs.
