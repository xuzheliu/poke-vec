## Task 4 learnings (frozen fixture baseline + parity counters)

- Updated `src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c` to implement an actual frozen fixture flow instead of scaffold output:
  - Added `build_frozen_fixture(...)` mirroring the protocol boundary setup (E0/EA conversion, basis loading, dual ladder3pt kernel derivation, and pre-isogeny `EB_A24`/`EAB_A24` + `pts`/`pts1` setup).
  - Added deep-copy execution paths so each implementation runs on isolated copies of identical input state.
  - Added explicit branch coverage for both sides of protocol output:
    - `EB_A24`, `EAB_A24`
    - `pts[0..5]`, `pts1[0..5]`
  - Added aggregated counters and status line:
    - `VEC3ISOG_PROTOCOL_DIFF_STATUS=PASS|FAIL`
    - `fixture_cases`, `pts_compared`, `a24_compared`, `pts_mismatches`, `a24_mismatches`

- Added `run_negative_fixture_check()` and wired `--negative-selftest=fixture`:
  - Uses same frozen fixture baseline.
  - Intentionally corrupts one post-run vector point slot.
  - Confirms mismatch detection is active and reports `NEGATIVE_FIXTURE_CHECK=PASS` with mismatch counts.

- Implemented verbose-only kernel (`R`) debug behavior:
  - Added `--verbose` support.
  - Kernel debug printing now happens only in verbose mode and is never used for PASS/FAIL logic.

- Link-image parity caveat confirmed (from Task 2) and surfaced in fixture output:
  - Current target link image does not include `src/ec/ref/ecx/curve.c` symbols.
  - Fixture mode therefore runs fallback parity as `poke_ecx_vs_poke_ecx_fallback` and prints note:
    - `fixture_impl_note=ecx_curve_source_not_linked_in_this_target`

## Verification evidence

- Build succeeded:
  - `cmake --build build --target vec3isog-protocol-diff.test_poke_lvl1`

- Fixture-only run succeeded with required counters:
  - `./build/src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --fixture-only`
  - Output includes:
    - `VEC3ISOG_PROTOCOL_DIFF_STATUS=PASS`
    - `fixture_cases=1`
    - `pts_compared=12`
    - `a24_compared=2`
    - `pts_mismatches=0`
    - `a24_mismatches=0`
  - Evidence: `.sisyphus/evidence/task-4-fixture-pass.txt`

- Negative fixture self-test succeeded:
  - `./build/src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --negative-selftest=fixture`
  - Output includes:
    - mismatch detail line (`case=fixture-negative ... mismatch=1`)
    - `NEGATIVE_FIXTURE_CHECK=PASS`
  - Evidence: `.sisyphus/evidence/task-4-fixture-error.txt`

## Environment note

- `lsp_diagnostics` could not be executed because `clangd` is not installed in this environment.
