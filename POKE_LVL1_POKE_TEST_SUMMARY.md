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

## Current Output Status (latest)

- Status: `FAIL`
- Failure point: decryption plaintext mismatch on the first loop
- Representative line:

```text
mismatch at loop=0 byte=0 m=0x95 dec=0x5c m_len=32
```

- CTest summary:

```text
0% tests passed, 1 tests failed out of 1
The following tests FAILED:
  20 - poke-test_poke_lvl1 (Failed)
```

- Observed runtime for this failing run: `~0.23 sec`

## How to run and read `poke-test.c` results

### 1) Run via CTest (recommended for CI-style status)

```bash
ctest --test-dir build -V -R "poke-test_poke_lvl1"
```

Interpretation:

- If output contains `mismatch at loop=...` and CTest prints `***Failed`, the test failed due to decrypt mismatch.
- If output reaches `test loops : <N>` and prints timing lines (`keygen/encrypt/decrypt takes ...`), then all loops matched.

### 2) Run binary directly (fast local debug)

```bash
./build/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 100
```

Behavior in `src/poke/ref/pokex/test/poke-test.c`:

- Each loop does `keygen -> encrypt -> decrypt`.
- It compares all 32 message bytes.
- On first mismatch, it prints `mismatch at loop=...` and returns `1` immediately.
- Only when no mismatch occurs for all loops does it print:
  - `test loops : <N>`
  - average cycle lines for keygen/encrypt/decrypt.

### 3) Where to find full logs

- CTest full log: `build/Testing/Temporary/LastTest.log`
- Latest captured logs used for this summary:
  - `/tmp/poke_test_ctest_current.log`
  - `/tmp/poke_test_current.log`

## Verification commands used for this summary

```bash
./build/src/poke/ref/poke_lvl1/test/poke-test_poke_lvl1 100 > /tmp/poke_test_current.log 2>&1
ctest --test-dir build -V -R "poke-test_poke_lvl1" > /tmp/poke_test_ctest_current.log 2>&1
```
