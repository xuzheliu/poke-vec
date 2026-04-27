# xMUL_4x1x1x2w Protocol Boundary Test Design

Date: 2026-04-25

## Goal

Add a dedicated `poke_lvl1` test that verifies `xMUL_4x1x1x2w` against scalar `xMULv2` on the same two-curve boundary used by `src/poke/ref/pokex/poke.c`.

The test must catch lane mapping, curve-parameter selection, scalar selection, and false-positive exit-code errors.

## Current Gap

`src/ec/ref/poke_lvl1/test/vec-ec-test.c` has an `xMUL_4x1x1x2w` comparison, but its xMUL case uses `CURVE_E0` for all four slots and passes the same `A24/C24` pair as both curve-parameter inputs. That makes it useful as a low-level smoke test, but it does not validate the production contract where slot0/slot1 run on `EB` and slot2/slot3 run on `EAB`.

Existing protocol diagnostics also print useful mismatch information but some return success even when they print a mismatch. The new test must return nonzero on any failed check.

## Test Location

Create a new dedicated test under the POKE level-1 protocol test suite:

- Source: `src/poke/ref/pokex/test/xmul-4way-protocol-test.c`
- Target: `xmul-4way-protocol.test_poke_lvl1`
- CTest: `xmul-4way-protocol.test_poke_lvl1`

This keeps EC smoke tests separate from protocol-boundary validation.

## Boundary Construction

For each round, build the exact pre-xMUL boundary shape from `poke.c`:

1. Generate or reuse a legal POKE keypair with `keygen`.
2. Generate `beta` as a random unit modulo `TORSION_PLUS_3POWER`.
3. Generate `omega` as a random unit modulo `TORSION_PLUS_2POWER / 4`.
4. Compute `omega_inv = omega^-1 mod (TORSION_PLUS_2POWER / 4)`.
5. Convert `beta`, `omega`, and `omega_inv` to `digit_t[NWORDS_ORDER]` with `ibz_to_digits`.
6. Build `E0` from `CURVE_E0` and `EA` from the generated public key, converting both to RADIX-52.
7. Convert the actual basis points used by `poke.c`:
   - `E0_two = BASIS_EVEN`
   - `E0_xy = BASIS_C`
   - `E0_three = BASIS_THREE`
   - `EA_two = pk.PQ2`
   - `EA_xy = pk.PQxy`
   - `EA_three = pk.PQ3`
8. Run `ladder3pt_2x4x1x1w` with `beta_scalar` and `260` bits to compute `K1` and `K2`.
9. Initialize `EB_A24 = E0.A24` and `EAB_A24 = EA.A24`.
10. Run `vec_3isog(&K1, &EB_A24, pts, 164)` and `vec_3isog(&K2, &EAB_A24, pts1, 164)`.
11. Freeze the xMUL inputs as:
    - slot0: `pts[0]` on `EB`, scalar `w1`
    - slot1: `pts[1]` on `EB`, scalar `w2`
    - slot2: `pts1[0]` on `EAB`, scalar `w1`
    - slot3: `pts1[1]` on `EAB`, scalar `w2`

## Scalar Cases

Start with one scalar case that mirrors `poke.c`:

- `w1 = omega_scalar`
- `w2 = omega_inv_scalar`
- `kbits = 129`

In the same test, include additional scalar-shape cases:

- Fresh `omega/omega_inv` pair generated with the same modulus and inverse rule.
- `w1 = 1`, `w2 = omega_inv_scalar`, `kbits = 129`.
- `w1 = omega_scalar`, `w2 = 1`, `kbits = 129`.
- Top-bit-only shape inside the 129-bit window for both `w1` and `w2`.

All scalar arrays remain `digit_t[NWORDS_ORDER]` and all bits above the intended window are zero.

## Oracle And Comparison

For every scalar case, copy the four RADIX-52 input points before calling `xMUL_4x1x1x2w`.

Call the vectorized function exactly as production does:

```c
xMUL_4x1x1x2w(&slot0,
              &slot1,
              &slot2,
              &slot3,
              w1,
              w2,
              129,
              &EB_A24.X,
              &EAB_A24.X,
              &EB_A24.Z,
              &EAB_A24.Z);
```

Build scalar oracles lane by lane with the matching curve parameter:

```text
lane0 = xMULv2(input0, w1, 129, EB_A24)
lane1 = xMULv2(input1, w2, 129, EB_A24)
lane2 = xMULv2(input2, w1, 129, EAB_A24)
lane3 = xMULv2(input3, w2, 129, EAB_A24)
```

Convert vector outputs from RADIX-52 to RADIX-64 and compare by projective equality:

```text
scalar.X * vector.Z == vector.X * scalar.Z
```

Do not compare RADIX-52 and RADIX-64 limbs directly.

## Safety Checks

Before each vector call, assert the boundary is meaningful:

- `EB_A24.X/Z` and `EAB_A24.X/Z` are not all zero.
- `EB_A24` and `EAB_A24` are not the same projective A24 point.
- All four xMUL input points are not all-zero projective points.
- `w1` and `w2` are not both zero for normal cases.

After each vector call:

- Every lane must match its scalar oracle.
- A nonzero input must not produce both scalar and vector all-zero outputs unless explicitly testing a zero/infinity case.
- Any failed lane must print the case name, lane, curve id, scalar id, input-zero flag, scalar-output-zero flag, vector-output-zero flag, and projective equality result.

## Pass/Fail Semantics

The test must fail closed:

- Return `0` only if every round, scalar case, safety check, and lane comparison passes.
- Return nonzero immediately or after accumulating failures if any safety check or lane comparison fails.
- Do not rely on printed `FAIL` text while returning success.

Expected success output should include a compact summary such as:

```text
XMUL4_PROTOCOL_CASE case=real_omega round=0 status=PASS
XMUL4_PROTOCOL_CASE case=fresh_omega round=0 status=PASS
XMUL4_PROTOCOL_SUMMARY rounds=... cases=... lanes=... status=PASS
```

## Non-Goals

- Do not replace the existing `vec-ec.test_poke_lvl1` smoke test.
- Do not validate `vec_3isog`, `ladder3pt_2x4x1x1w`, `vxadd_2x4x1x1w`, or `vec_biscalar_8x1w` beyond using them to construct the production-shaped boundary.
- Do not add production logging or leave `xMUL_4x1x1x2w` trace output enabled as part of this test.

## Verification

After implementation, run:

```bash
cmake --build . --target xmul-4way-protocol.test_poke_lvl1
ctest -V -R "^xmul-4way-protocol.test_poke_lvl1$"
```

Optionally run the existing smoke test to ensure no regression:

```bash
ctest -V -R "^vec-ec.test_poke_lvl1$"
```
