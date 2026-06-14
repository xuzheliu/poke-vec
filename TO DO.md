# TODO

1. [x] Inline selected HD/opt package steps into their caller bodies.
   - Scope: package/transpose/broadcast helpers that are only used once or only serve a single local call boundary.
   - Candidates:
     - `theta_chain_change_matrix_2x_from_4x()` into `theta_chain_compute1x()`.
     - `theta_chain_product_point_from_4x2x1w()` into `theta_chain_compute1x()`.
     - `theta_chain_duplicate_high_half_2x()` into final splitting inside `theta_chain_apply_final_splitting_2x52()`.
     - `gluing_pack_change_matrix_4x()` into `gluing_changeofbasis_from_k4k2_1x8x1x1w()`.
   - Optional: inline `gluing_broadcast_product_coord_2x()` into `gluing_product_to_theta_2x()` if the goal is fully visible AVXSIKE-style schedules.
   - Keep helpers that are reused heavily, such as `theta_chain_pack8_8x1x1w()`, `theta_chain_get_logical_channel_8x1x1w()`, `gluing_pack8_8x1x1w()`, and `gluing_get_logical_channel_8x1x1w()`.
   - Preserve comments at each package site documenting lane order and raw `vfp2_t`/`fp8_52` layout.

2. [ ] Investigate sharing y-preparation between `theta_chain_compute1x()` input setup and `dlog_weil_parallel.c`.
   - The dlog front-end now spends most of `prepare_pairing_input()` in `lift_two_bases()` / y recovery.
   - Check whether theta-chain input preparation already recovers compatible y/Jacobian data for the same source/target basis.
   - If lifetimes and sign conventions match, thread a prepared-y/cross-difference structure through both paths to avoid duplicate `recover_y()` / `fp2_sqrt()` work.
   - Keep the optimization local to shared call sites; do not widen the public x-only basis API unless repeated protocol use justifies it.

3. [ ] Add `gluing_eval_special_2x` support for `gluing_eval_special_case`.
   - Merged from the old root `TO DO.MD`; keep only this `TO DO.md` file at the repository root.

4. [ ] Prepare the current profile/benchmark cleanup for a formal commit.
   - Confirm whether deleting `src/ec/opt/cubical_hadamard_vecdesign.md` belongs in this change; otherwise restore it or commit it separately with a clear rationale.
   - Keep `TO DO.MD` deleted so the root has only this todo file.
   - Split the current work into focused commits if publishing: one for removing obsolete opt/profile instrumentation, one for refreshing HD benchmark documentation.
   - Before committing, run the touched opt validation surface: `poke-test_poke_lvl1`, `poke-kem-test_poke_lvl1`, `vec-ec.test_poke_lvl1`, `dlog-weil-parallel.test_poke_lvl1`, and `hd-generic-step.test_poke_lvl1`.

5. [ ] Reduce benchmark/documentation redundancy before the next benchmark-focused commit.
   - Keep the latest pinned-core benchmark rows as headline results and avoid retaining raw per-run samples in `performance.md` unless the distribution is the result.
   - Treat ref profiling rows as profiling-only data; do not use them as headline protocol totals.
   - Keep HD packed-chain split rows clearly labeled as attribution, not separate headline timings.

6. [ ] Separate HD correctness tests from manual benchmarks.
   - Keep `generic-step-test.c` as the CTest correctness target.
   - Move protocol-shaped HD benchmark/reporting code into a dedicated manual benchmark target such as `generic-step-bench.c` or `hd-generic-chain-bench.c`.
   - Do this first in `src/hd/opt`; broader `test/` versus `bench/` directory reshuffling across GF/EC/HD should be a separate repository-structure cleanup.
   - If refactoring CMake, add small local helpers for repeated include/link/AVX512 setup instead of changing every module at once.
