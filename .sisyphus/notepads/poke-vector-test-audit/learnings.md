- 2026-03-08: For vec/scalar EC differential checks, compare X/Z projectively (cross-multiply in RADIX-64 domain after ec52to64) instead of relying on representation-sensitive limb equality.
- 2026-03-08: Build per-round deterministic scalars from fixed seeds to keep vector differential behavior reproducible while still covering varied inputs.

- 2026-03-08: Added poke-encrypt-vec-layout-test.c with exact poke.c lane packing (slots 0..7 for X/Y/XmY) and duplicated scalar replication loops (k[1 + i] and k[5 + i]) before vec_biscalar_8x1w; vector lanes are checked against scalar xDBLMUL replay from pristine copies via fixture helper.

- 2026-03-08: Added `poke-encrypt-vec-tail-test.c` replaying the exact tail layout from `poke.c` (vxadd -> R/X/Y/XmY packing -> vec_biscalar -> RADIX-64 ciphertext mapping) and validating `PQ2_B`, `PQxy_B`, `PQ2_AB`, and `EAB_xy` against scalar replay from pristine copies.
- 2026-03-08: Quality review confirms `poke-encrypt-vec-layout-test.c` and `poke-encrypt-vec-tail-test.c` follow deterministic vector-vs-scalar replay patterns with projective equality and explicit RADIX-52/64 conversion boundaries.
