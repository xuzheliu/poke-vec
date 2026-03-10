## F3 QA Report - Real Manual QA

Date: 2026-03-08
Workspace: /home/luuuxuuz/work/poke

### Commands Executed

1. Green suite:
`ctest --test-dir build -V -R "vec-ec.test_poke_lvl1|poke-encrypt-vec-layout.test_poke_lvl1|poke-encrypt-vec-tail.test_poke_lvl1|biscalar-8x.test_poke_lvl1"`

2. Diagnostic suite:
`ctest --test-dir build -V -R "poke-encrypt-vec-diag.test_poke_lvl1"`

3. Registration check:
`ctest --test-dir build -N -R "poke-encrypt-vec"`

### Results

- Green suite status: PASS
  - `vec-ec.test_poke_lvl1`: Passed
  - `biscalar-8x.test_poke_lvl1`: Passed
  - `poke-encrypt-vec-tail.test_poke_lvl1`: Passed
  - `poke-encrypt-vec-layout.test_poke_lvl1`: Passed
  - Aggregate line observed: `100% tests passed, 0 tests failed out of 4`

- Diagnostic suite status: PASS
  - Marker observed exactly: `DIAGNOSTIC_PASS: KNOWN_REGRESSION_DETECTED`
  - Aggregate line observed: `100% tests passed, 0 tests failed out of 1`

- Registration check status: PASS
  - Listed tests:
    - `poke-encrypt-vec-tail.test_poke_lvl1`
    - `poke-encrypt-vec-diag.test_poke_lvl1`
    - `poke-encrypt-vec-layout.test_poke_lvl1`
  - Aggregate line observed: `Total Tests: 3`

### Expected Output Verification

- Green suite all PASS: Verified
- Diagnostic marker emitted: Verified
- Exactly 3 `poke-encrypt-vec*` tests registered: Verified

Conclusion: Real manual QA completed successfully with expected outputs matched.
