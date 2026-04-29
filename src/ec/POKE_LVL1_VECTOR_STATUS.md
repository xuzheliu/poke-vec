# POKE lvl1 Vector Regression Status

Updated: 2026-04-29

This is the maintained status note for the POKE level-1 RADIX-52 / AVX-512 vector path. It supersedes the older one-off debug summaries that lived under older debug locations before the current `src/ec/opt/` and `src/poke/opt/` split.

## Test Ownership

Pure curve-kernel tests belong under `src/ec/opt/poke_lvl1/test/`:

- `vec-ec.test_poke_lvl1`: scalar/vector differential coverage for `xMUL_4x1x1x2w`, `vxadd_2x4x1x1w`, `ladder3pt_2x4x1x1w`, `vec_biscalar_8x1w`, and `vec_3isog`.
- `ladder3pt-compare.test_poke_lvl1`: focused `ladder3pt_2x4x1x1w` vs `ec_ladder3pt` differential test.
- `biscalar-8x.test_poke_lvl1`: focused `vec_biscalar_8x1w` vs `xDBLMUL` differential test.
- `vec3isog-protocol-diff-test.c`: protocol-shaped `vec_3isog` fixture check. The source lives in the EC opt test directory because the routine under test is an EC kernel; CMake registers the executable from `src/poke/opt/poke_lvl1/test/CMakeLists.txt` because it depends on POKE fixtures and the POKE target is created after EC.
- `ladder3pt-deep.test_poke_lvl1`: retained as diagnostic instrumentation and labeled `diagnostic`.

Protocol-shaped encryption tests stay under `src/poke/opt/pokex/test/` when they depend on `poke_encrypt_fixture.c`, scalar encryption replay, or ciphertext field layout:

- `poke-test_poke_lvl1`: end-to-end protocol smoke test.
- `xmul-4way-protocol.test_poke_lvl1`: protocol-boundary `xMUL_4x1x1x2w` scalar/vector comparison.
- `poke-vxadd-xadd.test_poke_lvl1`: protocol-derived `vxadd_2x4x1x1w` vs scalar `xADD`.
- `poke-encrypt-vec-layout.test_poke_lvl1`: production tail slot layout check.
- `poke-encrypt-vec-tail.test_poke_lvl1`: post-xMUL tail and ciphertext mapping check.
- `poke-encrypt-biscalar-tail.test_poke_lvl1`: tail `vec_biscalar_8x1w` scalar oracle cases.
- `poke-encrypt-full-diff.test_poke_lvl1`: full vector encryption replay against scalar checkpoints.
- `poke-encrypt-comparison.test_poke_lvl1`: helper conversion self-test used by the protocol-shaped checks.

This split is intentional: tests that validate EC semantics live with EC, while tests that need protocol fixtures remain with POKE even if they exercise curve kernels.

## Removed Or Unregistered Debug Tests

The cleanup removed tests whose signal is covered by the maintained differential suite or whose pass condition was diagnostic text rather than correctness:

- `xmul-layers-test.c`: replaced by `vec-ec`, `xmul-4way-protocol`, and `poke-encrypt-full-diff`.
- `poke-encrypt-vec-diag-test.c`: a stub that always reported a known-regression marker.
- `poke-encrypt-stage-{kernel,isog,mask}.c`: stage-local diagnostics superseded by `poke-encrypt-full-diff`.
- `poke-encrypt-ladder-protocol-shape.c` and `poke-encrypt-ladder-lane-{swap,decouple}.c`: ladder lane diagnostics superseded by direct scalar/vector comparisons.
- `poke-encrypt-ct-fields.c`, `poke-encrypt-decrypt-correlation.c`, `poke-encrypt-ea-preconditions.c`: root-cause probes, not gating correctness tests.
- `vec-ec-test-fixed.c`: stale partial debug fragment, not a registered standalone test.

## Recommended Commands

```bash
cmake -S . -B build -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release
cmake --build build --target \
  vec-ec.test_poke_lvl1 \
  ladder3pt-compare.test_poke_lvl1 \
  biscalar-8x.test_poke_lvl1 \
  vec3isog-protocol-diff.test_poke_lvl1 \
  poke-test_poke_lvl1 \
  xmul-4way-protocol.test_poke_lvl1 \
  poke-vxadd-xadd.test_poke_lvl1 \
  poke-encrypt-vec-layout.test_poke_lvl1 \
  poke-encrypt-vec-tail.test_poke_lvl1 \
  poke-encrypt-biscalar-tail.test_poke_lvl1 \
  poke-encrypt-full-diff.test_poke_lvl1

ctest --test-dir build --output-on-failure -R "(vec-ec.test_poke_lvl1|ladder3pt-compare.test_poke_lvl1|biscalar-8x.test_poke_lvl1|vec3isog-protocol-diff.test_poke_lvl1|poke-test_poke_lvl1|xmul-4way-protocol.test_poke_lvl1|poke-vxadd-xadd.test_poke_lvl1|poke-encrypt-vec-layout.test_poke_lvl1|poke-encrypt-vec-tail.test_poke_lvl1|poke-encrypt-biscalar-tail.test_poke_lvl1|poke-encrypt-full-diff.test_poke_lvl1)"
```

Use `ctest --test-dir build -L diagnostic --output-on-failure` only when actively changing low-level vector ladder code.
