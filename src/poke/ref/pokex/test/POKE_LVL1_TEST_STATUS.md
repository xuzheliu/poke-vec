# POKE LVL1 Test Status

## Scope

- Source under test: `src/poke/ref/pokex/test/poke-test.c`
- Variant: `poke_lvl1` only
- Execution context: `src/poke/ref/pokex/test`

## Command Executed

```bash
ctest --test-dir "/home/luuuxuuz/work/poke/build" -V -R "poke-test_poke_lvl1"
```

## Result

- Test target: `poke-test_poke_lvl1`
- Outcome: `Passed`
- Summary: `100% tests passed, 0 tests failed out of 1`
- Runtime: `16.16 sec`

## Stage Diagnosis

- No runtime error observed.
- No plaintext-recovery mismatch observed at decrypt stage.
- No earlier-stage hang/block observed before decrypt.
- Keygen, encrypt, and decrypt timings were printed normally.

## Evidence

- ctest output includes:
  - `Test #20: poke-test_poke_lvl1 ..............   Passed`
  - `100% tests passed, 0 tests failed out of 1`
- Build test log location (ctest-managed):
  - `build/Testing/Temporary/LastTest.log`
