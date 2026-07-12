# R51P431 Theta-Chain Profile Boundary Design

## Scope

Change the Level-1 `r51p431` theta handoff into a public HD boundary, use that
boundary in the standalone profiling classification, and refresh its published
`performance.md` values. Preserve normal protocol behavior and the scalar
reference profiler. Existing unrelated worktree changes are out of scope.

## Main-Table Boundary

The optimized main-table `(2,2)-isogeny chain` category must time one complete
production `theta_chain_run51(...)` call:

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

- complete `theta_chain_run51` cycles;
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

Move the former static protocol-local handoff into
`src/hd/r51p431/hdx/chain_run.c` as public `theta_chain_run51`, declared beside
the other theta-chain interfaces in `src/hd/r51p431/include/hd_opt.h`.
`poke.c` calls this production HD boundary directly and contains no profiling
macro, clock read, or profiler state.

The standalone profiler uses linker wrappers for both `theta_chain_run51` and
`theta_chain_compute1x`. Keeping them in separate HD objects makes both wrapper
boundaries reliable: the outer run supplies the additive theta main-table row,
while the inner compute supplies the nested core diagnostic.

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
