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
