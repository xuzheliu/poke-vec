# R51P431 Theta-Chain Profile Boundary Design

## Scope

Change only the standalone Level-1 `r51p431` profiling classification and its
published `performance.md` values. Preserve the normal protocol behavior and
the scalar reference profiler. Existing unrelated worktree changes are out of
scope.

## Main-Table Boundary

The optimized main-table `(2,2)-isogeny chain` category must time one complete
production `thetachain(...)` call:

1. projective normalization and batched inversion;
2. two square roots and companion-point recovery;
3. packed theta input preparation;
4. `theta_chain_compute1x`;
5. curve and six-point writeback.

The caller-side 64-to-51 conversion remains outside this category, matching the
function boundary named above. While the full theta stage is active, nested
`fp2_51_sqrt` and `fp2_51_batched_inv` calls must not contribute to the
additive `lift-basis computation` or `point normalization/inversion` rows.
Consequently, those two rows retain only protocol work performed outside an
already measured semantic stage.

The scalar reference main table remains unchanged: its theta row continues to
contain `theta_chain_comput_strategy` and six special-case evaluations. This is
the closest semantic baseline for the optimized full production handoff.

## Nested Theta Diagnostic

Keep `theta_chain_compute1x` as a nested, non-additive diagnostic rather than an
additive main-table category. For each protocol sample, retain:

- complete `thetachain` cycles;
- nested `theta_chain_compute1x` core cycles;
- a derived `prepare + writeback residual`, saturated at zero.

Report the nested medians separately, using the same warning already used for
the EC Weil-DLog internal profile: these rows explain the main theta stage and
must not be added to the main-table covered subtotal.

No separate writeback timer is added because writeback is currently an inline
part of the production handoff and is negligible compared with preparation.
Splitting it would require a broader production refactor unrelated to fixing
the accounting boundary.

## Implementation Shape

Add a default identity macro around the two production `thetachain(...)` call
sites. The standalone profiler overrides that macro with a begin/end pair that
enters one measured semantic stage, records the full call, and returns the
original success value. The normal library expands the macro to the original
call and contains no clock reads or profiler state.

The existing linker wrapper for `theta_chain_compute1x` continues to measure
the core, but records it in the nested theta diagnostic even while the outer
theta stage is active. It no longer supplies the additive theta main-table
bucket.

## Validation and Publication

- Demonstrate the old output fails to provide a full theta main row and nested
  theta diagnostic before editing implementation code.
- Extend the profile statistics test for the saturated per-sample theta
  residual and verify a red-green cycle.
- Build the standalone profiler and run a one-sample classification smoke test.
- Run the regular `poke-test_poke_lvl1` test to prove profiling isolation.
- Collect 100 complete pinned-core samples on core 7.
- Refresh phase totals, optimized main-table medians and shares, nested theta
  diagnostics, EC Weil-DLog diagnostics, and explanatory prose in
  `performance.md` from that publication run.
- Finish with the focused CTest set, `git diff --check`, and inspection that
  profiler symbols remain absent from the normal protocol binary.
