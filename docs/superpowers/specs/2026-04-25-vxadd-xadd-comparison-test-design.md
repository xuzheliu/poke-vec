# vxadd vs xADD Comparison Test Design

## Context

`poke.c` uses `vxadd_2x4x1x1w` after `vec_3isog` and before the 5-torsion masking tail:

```c
vxadd_2x4x1x1w(&PaQ1, &PaQ2,
               &E0_two.P, &E0_two.Q, &E0_two.PmQ,
               &EA_two.P, &EA_two.Q, &EA_two.PmQ);
```

The function only needs two independent differential-addition triples: `xP`, `xQ`, and `x(P-Q)` for each two-lane call. It has no curve parameter, so correctness should be tested by comparing each vector output with scalar `xADD` on the same input triple.

This test does not cover pairing or biextension computations. It only checks the differential x-coordinate addition performed by `vxadd_2x4x1x1w` against scalar `xADD`.

Existing coverage:

- `src/ec/ref/poke_lvl1/test/vec-ec-test.c` has a trusted `vxadd_2x4x1x1w` vs `xADD` check.
- That check ignores `round`, tests only two fixed triples, and uses `BASIS_EVEN` / `BASIS_C` precomputed points, so coverage is too narrow and mostly `E0`-centric.
- `poke-encrypt-stage-mask` and `poke-encrypt-full-diff` compare `vxadd` against `xADD` for one fixed encryption fixture, but they are stage tests, not a focused multi-case unit test for `vxadd`.

## Selected Approach

Add a dedicated POKE lvl1 test target for `vxadd_2x4x1x1w` vs scalar `xADD`.

This is preferred over extending `vec-ec.test_poke_lvl1` because the new test can use the existing POKE encryption fixture and scalar replay checkpoints to cover protocol-shaped `EB` and `EAB` triples, not just `E0` precomputed bases. It is preferred over adding more checks to a stage test because failures will identify the exact routine and input case.

## Test Cases

The test will build a table of valid differential-addition triples:

- `E0_two`: `BASIS_EVEN`
- `E0_xy`: `BASIS_C`
- `EB_two`: `checkpoints.E0_two_after_eval`
- `EB_xy`: `checkpoints.E0_xy_after_eval`
- `EAB_two`: `checkpoints.EA_two_after_eval`
- `EAB_xy`: `checkpoints.EA_xy_after_eval`

The test will run `vxadd_2x4x1x1w` on multiple two-lane case combinations of those triples, including same-curve and mixed independent lanes:

- `E0_two` with `E0_xy`
- `EB_two` with `EAB_two`
- `EB_xy` with `EAB_xy`
- `E0_two` with `EB_two`
- `E0_xy` with `EAB_xy`

Each case combination exercises both output channels of `vxadd_2x4x1x1w`.

## Validation

For each triple:

1. Compute scalar output with `xADD(&scalar, &P, &Q, &PmQ)` in RADIX-64.
2. Convert `P`, `Q`, and `PmQ` to RADIX-52.
3. Compute vector outputs with `vxadd_2x4x1x1w`.
4. Convert vector outputs back to RADIX-64.
5. Compare scalar and vector outputs with projective equality, not limb equality.
6. Fail if any input triple is all-zero.
7. Fail if a vector output is all-zero unless the scalar output is also all-zero.

## Files

- Add `src/poke/ref/pokex/test/poke-vxadd-xadd-test.c`.
- Update `src/poke/ref/poke_lvl1/test/CMakeLists.txt` to build and register `poke-vxadd-xadd.test_poke_lvl1`.

## Verification

Run:

```bash
cmake --build build --target poke-vxadd-xadd.test_poke_lvl1
ctest --test-dir build -V -R "poke-vxadd-xadd.test_poke_lvl1|vec-ec.test_poke_lvl1|poke-encrypt-stage-mask.test_poke_lvl1|poke-encrypt-full-diff.test_poke_lvl1"
```

If the build tree lacks the new target because CMake has not regenerated, rerun the existing project CMake configure command for `build` first.
