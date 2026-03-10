## Task 8 learnings

- Implemented `poke-encrypt-decrypt-correlation.test_poke_lvl1` using the same decrypt-side boundary sequence as `poke.c` (`ec_mul_ibz`/`xMUL`/`xDBLMUL` -> `theta_chain_comput_strategy` -> `eval_dimtwo_isog`).
- Reused T3 graft modes with deterministic fixture ciphertexts: A vector-only, B curves graft, C post-isogeny fields graft, plus scalar replay baseline.
- Current run shows `FIRST_MISMATCH_STAGE=KERNEL_EA` (aligned with T7), while all decrypt boundary probes report `DECRYPT_PREP=PASS` and `DIM2_EVAL=PASS`, so correlation classification is `CORRELATION=NO_FAIL` in this workspace state.
