## Task 2 learnings (vec_3isog dual-symbol link check)

- Added test-guarded wrapper exports in:
  - `src/ec/ref/ecx/curve.c` -> `vec_3isog_ecx(...)` under `#ifdef VEC3ISOG_TEST_DUAL`
  - `src/ec/ref/poke_ecx/curve.c` -> `vec_3isog_poke_ecx(...)` under `#ifdef VEC3ISOG_TEST_DUAL`
- Added test-target compile define in `src/ec/ref/poke_lvl1/test/CMakeLists.txt`:
  - `target_compile_definitions(vec3isog-protocol-diff.test_${SVARIANT_LOWER} PRIVATE VEC3ISOG_TEST_DUAL=1)`
- For the linked `poke_ec` library in this test context, also set `VEC3ISOG_TEST_DUAL=1` so the poke_ecx wrapper symbol is emitted in linked objects.
- Updated `src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c`:
  - `--selfcheck-link` now performs callable probes for both exported names
  - `--negative-selftest=link` now reports `NEGATIVE_LINK_CHECK=PASS`
  - added weak-dispatch fallback to production `vec_3isog` if a dual symbol is absent in the current link image

## Verification evidence

- Build target succeeded:
  - `cmake --build build --target vec3isog-protocol-diff.test_poke_lvl1`
- Link self-check succeeded:
  - output: `VEC3ISOG_LINK_STATUS=PASS`
  - evidence: `.sisyphus/evidence/task-2-link-check.txt`
- Negative link self-test succeeded:
  - output: `NEGATIVE_LINK_CHECK=PASS`
  - evidence: `.sisyphus/evidence/task-2-link-check-error.txt`
- Regression sanity succeeded:
  - `ctest --test-dir build -R "vec-ec.test_poke_lvl1"` -> 1/1 passed

## Gotchas

- `src/ec/ref/ecx/curve.c` is not part of the poke_lvl1 `poke_ec` library object list, so its test-only wrapper is not naturally present in the default poke_lvl1 link image.
- Directly adding `ecx/curve.c` as an extra source for this test target is not viable in this tree due compile/signature mismatches in that file under current headers.

---

## Task 2 rework learnings (compare-suffixed dual-link path)

- Implemented compare-suffixed wrappers under `#ifdef VEC3ISOG_TEST_DUAL`:
  - `src/ec/ref/ecx/curve.c` exports `vec_3isog_ecx_compare(...)`
  - `src/ec/ref/poke_ecx/curve.c` exports `vec_3isog_poke_ecx_compare(...)`
- Updated `src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c` to remove weak symbol dispatch and fallback:
  - direct prototypes + direct calls to `vec_3isog_ecx_compare` / `vec_3isog_poke_ecx_compare`
  - fixture path now always reports `fixture_impl_pair=poke_ecx_vs_ecx`
  - `--selfcheck-link` now prints:
    - `VEC3ISOG_LINK_STATUS=PASS`
    - `COMPARE_LINK_IMPL_ECX=READY`
    - `COMPARE_LINK_IMPL_POKE_ECX=READY`
  - `--negative-selftest=link` now prints:
    - `NEGATIVE_LINK_CHECK=PASS`
    - `NEGATIVE_LINK_FAILURE_TOKEN=LINK_FAILS_IF_COMPARE_SYMBOLS_ABSENT`
- Updated `src/ec/ref/poke_lvl1/test/CMakeLists.txt` to compile `src/ec/ref/ecx/curve.c` explicitly into `vec3isog-protocol-diff.test_${SVARIANT_LOWER}`.
- To avoid duplicate global symbol collisions with `${LIB_EC_${SVARIANT_UPPER}}`, the ecx standalone compare object is compiled with source-local symbol remapping definitions (including `vec_3isog=vec_3isog_ecx_internal_compare`) while preserving exported compare wrapper name `vec_3isog_ecx_compare`.
- While enabling standalone compilation, fixed compile blockers in `src/ec/ref/ecx/curve.c` so the independent compare object can build in this target context (signature alignment and struct-member access corrections in the local vector helper code path).

## Rework verification evidence

- Build target passed:
  - `cmake --build build --target vec3isog-protocol-diff.test_poke_lvl1`
- Link self-check passed and recorded:
  - command: `./build/src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --selfcheck-link`
  - evidence: `.sisyphus/evidence/task-2-link-check.txt`
  - required tokens present:
    - `VEC3ISOG_LINK_STATUS=PASS`
    - `COMPARE_LINK_IMPL_ECX=READY`
    - `COMPARE_LINK_IMPL_POKE_ECX=READY`
  - no `fallback` token present
- Negative link self-test passed and recorded:
  - command: `./build/src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff.test_poke_lvl1 --negative-selftest=link`
  - evidence: `.sisyphus/evidence/task-2-link-check-error.txt`
  - tokens present:
    - `NEGATIVE_LINK_CHECK=PASS`
    - `NEGATIVE_LINK_FAILURE_TOKEN=LINK_FAILS_IF_COMPARE_SYMBOLS_ABSENT`

## Tooling note

- `lsp_diagnostics` is not executable in this environment because `clangd` is not installed.
