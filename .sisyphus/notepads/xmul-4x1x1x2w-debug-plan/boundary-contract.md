# xMUL_4x1x1x2w Boundary Contract Analysis

## Analysis Date
2026-03-10

## Boundary Location
`src/poke/ref/pokex/poke.c:501`

## Pre-xMUL State (Post-vec_3isog)

### Input Arrays (mutated by vec_3isog)
- `pts[6]` - Points on curve EB (E0 side after 3-isogeny)
  - `pts[0]` = E0_two.P (input to slot0)
  - `pts[1]` = E0_two.Q (input to slot1)
  - `pts[2]` = E0_two.PmQ
  - `pts[3-5]` = E0_xy points
  
- `pts1[6]` - Points on curve EAB (EA side after 3-isogeny)
  - `pts1[0]` = EA_two.P (input to slot2)
  - `pts1[1]` = EA_two.Q (input to slot3)
  - `pts1[2]` = EA_two.PmQ
  - `pts1[3-5]` = EA_xy points

### Curve Parameters
- `EB_A24` - A24 for curve EB (slots 0,1)
  - `EB_A24.X` = A24 parameter
  - `EB_A24.Z` = C24 parameter
- `EAB_A24` - A24 for curve EAB (slots 2,3)
  - `EAB_A24.X` = _A24 parameter
  - `EAB_A24.Z` = _C24 parameter

### Scalars
- `omega_scalar` - scalar w1 (7 words, little-endian)
- `omega_inv_scalar` - scalar w2 (7 words, little-endian)
- `kbits = 129` - number of bits to process

## Slot-to-Curve-Scalar Mapping

The xMUL_4x1x1x2w function implements a 4-slot Montgomery ladder with:

```
slot0: pts[0]  × omega_scalar     on curve EB  (A24, C24)
slot1: pts[1]  × omega_inv_scalar on curve EB  (A24, C24)
slot2: pts1[0] × omega_scalar     on curve EAB (_A24, _C24)
slot3: pts1[1] × omega_inv_scalar on curve EAB (_A24, _C24)
```

This mapping is enforced by:
- `MASK_SLOT02 = 0x33` (lanes 0,1,4,5) for w1
- `MASK_SLOT13 = 0xCC` (lanes 2,3,6,7) for w2

## Post-xMUL State

After line 501 completes:
- `pts[0]` = omega × Φ(P) on EB
- `pts[1]` = omega_inv × Φ(Q) on EB
- `pts1[0]` = omega × φ(PAB) on EAB
- `pts1[1]` = omega_inv × φ(QAB) on EAB

## Distinction from vxadd Input

Line 504's `vxadd_2x4x1x1w` uses:
- `E0_two.P/Q/PmQ` and `EA_two.P/Q/PmQ` (copied from pts[0-2] and pts1[0-2] at lines 494-497)

These are the **pre-xMUL** point copies, not the post-xMUL results.

## Validation Status

**xMUL_4x1x1x2w: PASS** (10/10 rounds in vec-ec.test_poke_lvl1)

The vectorized implementation correctly matches scalar xMULv2 oracle across all test rounds when comparing the frozen boundary state described above.
