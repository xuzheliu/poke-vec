# POKE LV1 `poke-test.c` Test Summary

## Test Scope

- Source: `src/poke/ref/pokex/test/poke-test.c`
- Variant: `poke_lvl1` only
- Build target: `poke-test_poke_lvl1`

## Compile and Run Record

### 1) Build status under current project changes

- Full regenerate command `cmake -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release ..` currently fails because `src/ec/ref/ecx/curve.c` is missing in a test CMake path.
- Target-only build succeeded:

```bash
make poke-test_poke_lvl1 -j4
```

### 2) Execute `poke_lvl1` test

```bash
/home/luuuxuuz/work/poke/build/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 100
```

## Result (Current State)

- Test execution status: `PASS`
- No fatal error during runtime.
- No evidence of getting stuck before decrypt stage.
- No plaintext recovery mismatch observed at decrypt stage in this run.

## Three-stage cycle counts (current run)

- `keygen`: `449044292.090000 cycles`
- `encrypt`: `225649773.410000 cycles`
- `decrypt`: `52505069.670000 cycles`

## Failure message policy

- For this run, there is no test failure message from `poke-test_poke_lvl1`.
- If future run fails, record exact stderr/stdout failure line here and classify whether:
  - decrypt plaintext mismatch, or
  - failure/stall occurred before decrypt.
