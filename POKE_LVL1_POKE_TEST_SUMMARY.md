# POKE LV1 `poke-test.c` Test Summary

## Test Scope

- Source: `src/poke/ref/pokex/test/poke-test.c`
- Variant: `poke_lvl1`
- Build target: `poke-test_poke_lvl1`
- CTest case: `poke-test_poke_lvl1`

## How to Build and Run (`poke_lvl1`)

### Option A (recommended, no need to `cd`)

```bash
cmake -S . -B build -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release
cmake --build build --target poke-test_poke_lvl1 -j4
ctest --test-dir build -V -R "poke-test_poke_lvl1"
```

### Option B (with `cd build`)

```bash
mkdir -p build
cd build
cmake -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release ..
cmake --build . --target poke-test_poke_lvl1 -j4
ctest -V -R "poke-test_poke_lvl1"
```

## Notes on Current Repository State

- Full-project build (`cmake --build build`) is currently blocked by an existing unrelated target issue: missing `src/ec/ref/ecx/curve.c` referenced by `vec3isog-protocol-diff.test_poke_lvl1`.
- This does **not** block the target-only build and execution of `poke-test_poke_lvl1`.

## This Run's Result (latest)

- Status: `PASS`
- Summary: `100% tests passed, 0 tests failed out of 1`
- Real time: `19.89 sec`

### Cycle counts (`test loops : 100`)

- `keygen`: `448042303.380000 cycles`
- `encrypt`: `219438841.410000 cycles`
- `decrypt`: `51585536.440000 cycles`
