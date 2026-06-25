# xDBLMULdesign: 1x and 2x Double-Scalar Multiplication

This note records the intended lvl1 opt-side design for small-batch
double-scalar multiplication:

```text
S <- k*P + l*Q, with PmQ = P - Q
```

The scalar reference path is `ec_biscalar_mul_bounded() -> xDBLMUL_bounded()`
in `src/ec/ref/ecx/ec.c`.  The optimized implementation must stay under
`src/ec/opt`; scalar ref code remains the oracle and must not include vector
headers.

The main design choice is the field ABI.  For 1x and 2x, use the
`fp2_*_4x2x1w()` family over `fp8_52`.  Do not route these entry points through
the current `fp2_*_8x1x1w()` / `xDBLMUL_8x1x1x1w()` path unless the caller really
has eight independent double-scalar jobs.

## Current Scalar Shape

The ref `xDBLMUL_bounded()` algorithm first recodes the scalar pair, then keeps
three projective x-only states:

```text
R0, R1, R2
```

and two differential pairs:

```text
D1a, D1b
D2a, D2b
```

For each scalar bit, the arithmetic part is:

```text
h = r[2*i] + r[2*i + 1]

T0 = select(R0, R1, R2, h)
T0 = xDBL(T0)

T1 = select(R0, R1, r[2*i + 1])
T2 = select(R1, R2, r[2*i + 1])
D1 = select/swap(D1a, D1b, r[2*i + 1])
T1 = xADD(T1, T2, D1)

T2 = xADD(R0, R2, D2a)
D2a/D2b = select/swap(D2a, D2b, h & 1)

R0, R1, R2 = T0, T1, T2
```

Per bit this is exactly:

```text
1 xDBL + 2 xADD
```

Using the current Montgomery formulas:

```text
xDBL: 4M + 2S
xADD: 4M + 2S
per bit: 12M + 6S
```

The 1x lower bound is therefore three 4-lane multiplication rounds and two
4-lane square rounds.  The 2x lower bound is six multiplication rounds and
three square rounds.

## Public Opt Interfaces

Add narrow opt-only entry points after the design is implemented:

```c
int xDBLMUL_1x_4x2x1w(ec_point_52t *S,
                      const ec_point_52t *P,
                      const digit_t k[7],
                      const ec_point_52t *Q,
                      const digit_t l[7],
                      const ec_point_52t *PmQ,
                      unsigned kbits,
                      const fp2_52t *A24plus,
                      const fp2_52t *C24);

int xDBLMUL_2x_4x2x1w(ec_point_52t S[2],
                      const ec_point_52t P[2],
                      const digit_t k[2][7],
                      const ec_point_52t Q[2],
                      const digit_t l[2][7],
                      const ec_point_52t PmQ[2],
                      unsigned kbits[2],
                      const fp2_52t A24plus[2],
                      const fp2_52t C24[2]);
```

Both APIs consume and produce RADIX-52 projective x-only points.  The caller is
responsible for the RADIX-64/RADIX-52 boundary.  Do not unpack to scalar
RADIX-64 during the computation.

The 1x and 2x wrappers should share the scalar recoding code shape with the
current 8x implementation, but without forcing `POWER_OF_2` as the only scalar
length.  `kbits` is a public loop bound and must be clamped to the 7-word scalar
capacity.  Secret scalar bits are used only to build constant-time masks.

Handle the scalar ref `kbits == 1` special case at the wrapper level.  In that
case, direct mask-select among `O`, `P`, `Q`, and `PmQ`, matching
`ec_biscalar_mul_bounded()`.  For `kbits > 1`, if `PmQ` or any xADD denominator
precondition is invalid, return `0` just as the scalar bounded path does.

## Field ABI Choice

Use `fp2_*_4x2x1w()` for both 1x and 2x.

Reasons:

- One `fp8_52` value holds four `fp2` values, with each `fp2` stored as an
  adjacent real/imag lane pair.  This matches formula-level batching.
- `fp2_mul_4x2x1w()` computes four fp2 multiplications with two
  `fp8_montgomery_mul()` calls.
- `fp2_sqr_4x2x1w()` computes four fp2 squares with one
  `fp8_montgomery_mul()` call.
- The schedule below fills all multiplication rounds for 1x and all
  multiplication and square rounds for 2x, except for the unavoidable first 1x
  DBL square round.
- The existing 4x2 point-ladder helpers already use this ABI for
  `xDBL_4x2x1x1w()`, `xDBLADD_4x2x1x1w()`, and `xMULv3_4x2x1x1w()`.

Do not use `fp2_*_8x1x1w()` for these small-batch interfaces:

- A 1x call would leave seven independent-operation lanes as dummy lanes.
- A 2x call would leave six independent-operation lanes as dummy lanes.
- `fp2_mul_8x1x1w()` uses three `fp8_montgomery_mul()` calls for a full fp2
  multiply, while the 4x2 ABI needs two.
- `fp2_sqr_8x1x1w()` uses two `fp8_montgomery_mul()` calls, while the 4x2 ABI
  needs one.
- The existing 8x xDBLMUL path also has per-round point selects and swaps over
  `vpoint_proj_t`; padding it down to 1x/2x increases mask blend pressure
  without reducing arithmetic rounds.

Do not use `fp2_*_2x4x1w()` as the main interface.  It is useful for the current
cubical comparison path, but its active layout is only two fp2 values per
`fp8_52` with odd lanes zero-padded.  A 1x xDBLMUL step wants up to four useful
formula products per round; using 2x4 would require extra calls and extra
fixed permutes compared with 4x2.

## Common Formula Pieces

Use the same affine-normalized Montgomery constants as the current vector curve
helpers:

```text
A24plus = A + 2C
C24     = 4C
```

The xDBL formula is:

```text
a  = X + Z
b  = X - Z
aa = a^2
bb = b^2
e  = aa - bb
z0 = C24 * bb
x2 = aa * z0
t  = A24plus * e
z2 = (t + z0) * e
```

The xADD formula for `R = P + Q` with difference `D = P - Q` is:

```text
a  = XP + ZP
b  = XP - ZP
c  = XQ + ZQ
d  = XQ - ZQ
u  = a * d
v  = b * c
sx = (u + v)^2
sz = (u - v)^2
XR = ZD * sx
ZR = XD * sz
```

For both 1x and 2x, keep all current-round states in packed RADIX-52 form.  The
round output becomes the next round input directly.

## 1x Packed State

The 1x implementation is formula-level packed, not four independent 1x calls.
Do not call `xDBL_4x2x1x1w()` with three dummy point slots as the main loop
body.  Instead add a private fused step helper, for example:

```c
static int xDBLMUL_step_1x_4x2x1w(...);
```

The state is:

```text
R0, R1, R2
D1a, D1b
D2a, D2b
```

Each point is a pair of fp2 coordinates in RADIX-52.  The implementation may
store these as small point structs, but all arithmetic operand vectors must be
built from already-live packed registers by fixed duplicate, pair reverse, or
mask blend.  Do not store and reload scalar limbs every bit.

The only bit-dependent state movements are:

```text
T0 = R0/R1/R2 select by h
T1/T2 = adjacent pair select by r[2*i + 1]
D1a/D1b conditional swap by r[2*i + 1]
D2a/D2b conditional swap by h & 1
final output select by original parity
```

These use mask blends or xor-swap style masks.  No data-dependent branch, load,
or store is allowed inside the main loop.

### 1x Round Schedule

Logical slot order for every `fp8_52` operand is:

```text
slot0, slot1, slot2, slot3
```

Each slot is one fp2 value using the 4x2 real-even/imag-odd lane-pair ABI.
Physical `_SET(...)` order still follows the existing lane-7-to-lane-0 project
convention; helpers should hide that mapping.

For one bit, after point selection:

```text
D  = selected point for xDBL
A1 = first xADD left point
B1 = first xADD right point
E1 = first xADD difference point
A2 = second xADD left point
B2 = second xADD right point
E2 = second xADD difference point
```

The arithmetic schedule is:

```text
S0:
  slot0 = (D.X + D.Z)^2       -> dbl_aa
  slot1 = (D.X - D.Z)^2       -> dbl_bb
  slot2 = dummy
  slot3 = dummy

M0:
  slot0 = (A1.X + A1.Z) * (B1.X - B1.Z)   -> add1_u
  slot1 = (A1.X - A1.Z) * (B1.X + B1.Z)   -> add1_v
  slot2 = (A2.X + A2.Z) * (B2.X - B2.Z)   -> add2_u
  slot3 = (A2.X - A2.Z) * (B2.X + B2.Z)   -> add2_v

S1:
  slot0 = (add1_u + add1_v)^2             -> add1_sx
  slot1 = (add1_u - add1_v)^2             -> add1_sz
  slot2 = (add2_u + add2_v)^2             -> add2_sx
  slot3 = (add2_u - add2_v)^2             -> add2_sz

M1:
  slot0 = C24 * dbl_bb                    -> dbl_z0
  slot1 = A24plus * (dbl_aa - dbl_bb)     -> dbl_t
  slot2 = E1.Z * add1_sx                  -> T1.X
  slot3 = E1.X * add1_sz                  -> T1.Z

M2:
  slot0 = dbl_aa * dbl_z0                 -> T0.X
  slot1 = (dbl_t + dbl_z0) * (dbl_aa - dbl_bb) -> T0.Z
  slot2 = E2.Z * add2_sx                  -> T2.X
  slot3 = E2.X * add2_sz                  -> T2.Z
```

This gives:

```text
M rounds: 3, all full
S rounds: 2, only S0 has 2 unavoidable dummy slots
```

The S1 construction needs the pair transform:

```text
<u1, v1, u2, v2> -> <u1 + v1, u1 - v1, u2 + v2, u2 - v2>
```

Implement it with a fixed pair reverse plus add/sub and a fixed mask blend.
Avoid arbitrary `vpermt2q` / `vpermi2q`; this transform is a pair-block local
operation.

### 1x Register Ownership

The fused step should return three points:

```text
T0 = doubled selected state
T1 = first differential addition
T2 = second differential addition
```

Commit is a logical state rename:

```text
R0 <- T0
R1 <- T1
R2 <- T2
```

Do not keep references to older `R` values after the commit.  This preserves
the invariant that the current round output is the next round input.

## 2x Packed State

The 2x implementation runs two independent double-scalar jobs in one loop.  It
uses the same recoding and state machine per instance, but the arithmetic step
packs two instances at formula granularity.

Add a private fused step helper, for example:

```c
static int xDBLMUL_step_2x_4x2x1w(...);
```

Each instance has:

```text
R0[j], R1[j], R2[j]
D1a[j], D1b[j]
D2a[j], D2b[j]
```

for `j = 0, 1`.

The masks are two-lane logical masks widened to 4x2 slot masks.  Instance 0 and
instance 1 may have different recoding bits, so all state selects and swaps
must be lane-masked, not branch-selected.

### 2x Round Schedule

For two instances, one bit contains:

```text
2 xDBL + 4 xADD
```

The lower bound is:

```text
M: 24 fp2 multiplications / 4 lanes = 6 rounds
S: 12 fp2 squares          / 4 lanes = 3 rounds
```

Use this schedule:

```text
S0:
  slot0 = (D0.X + D0.Z)^2     -> dbl0_aa
  slot1 = (D0.X - D0.Z)^2     -> dbl0_bb
  slot2 = (D1.X + D1.Z)^2     -> dbl1_aa
  slot3 = (D1.X - D1.Z)^2     -> dbl1_bb

M0:
  slot0 = C24[0] * dbl0_bb                  -> dbl0_z0
  slot1 = A24plus[0] * (dbl0_aa - dbl0_bb)  -> dbl0_t
  slot2 = C24[1] * dbl1_bb                  -> dbl1_z0
  slot3 = A24plus[1] * (dbl1_aa - dbl1_bb)  -> dbl1_t

M1:
  slot0 = (A0a.X + A0a.Z) * (B0a.X - B0a.Z) -> add0a_u
  slot1 = (A0a.X - A0a.Z) * (B0a.X + B0a.Z) -> add0a_v
  slot2 = (A0b.X + A0b.Z) * (B0b.X - B0b.Z) -> add0b_u
  slot3 = (A0b.X - A0b.Z) * (B0b.X + B0b.Z) -> add0b_v

S1:
  slot0 = (add0a_u + add0a_v)^2
  slot1 = (add0a_u - add0a_v)^2
  slot2 = (add0b_u + add0b_v)^2
  slot3 = (add0b_u - add0b_v)^2

M2:
  slot0 = (A1a.X + A1a.Z) * (B1a.X - B1a.Z) -> add1a_u
  slot1 = (A1a.X - A1a.Z) * (B1a.X + B1a.Z) -> add1a_v
  slot2 = (A1b.X + A1b.Z) * (B1b.X - B1b.Z) -> add1b_u
  slot3 = (A1b.X - A1b.Z) * (B1b.X + B1b.Z) -> add1b_v

S2:
  slot0 = (add1a_u + add1a_v)^2
  slot1 = (add1a_u - add1a_v)^2
  slot2 = (add1b_u + add1b_v)^2
  slot3 = (add1b_u - add1b_v)^2

M3:
  slot0 = dbl0_aa * dbl0_z0
  slot1 = (dbl0_t + dbl0_z0) * (dbl0_aa - dbl0_bb)
  slot2 = dbl1_aa * dbl1_z0
  slot3 = (dbl1_t + dbl1_z0) * (dbl1_aa - dbl1_bb)

M4:
  slot0 = E0a.Z * add0a_sx                 -> add0a.X
  slot1 = E0a.X * add0a_sz                 -> add0a.Z
  slot2 = E0b.Z * add0b_sx                 -> add0b.X
  slot3 = E0b.X * add0b_sz                 -> add0b.Z

M5:
  slot0 = E1a.Z * add1a_sx                 -> add1a.X
  slot1 = E1a.X * add1a_sz                 -> add1a.Z
  slot2 = E1b.Z * add1b_sx                 -> add1b.X
  slot3 = E1b.X * add1b_sz                 -> add1b.Z
```

Here:

```text
instance 0:
  add0a = first xADD result
  add0b = second xADD result
  A0a/B0a/E0a = selected left/right/difference inputs for add0a
  A0b/B0b/E0b = selected left/right/difference inputs for add0b

instance 1:
  add1a = first xADD result
  add1b = second xADD result
  A1a/B1a/E1a = selected left/right/difference inputs for add1a
  A1b/B1b/E1b = selected left/right/difference inputs for add1b
```

All multiplication and square rounds are full.  The only non-arithmetic work is
fixed pair construction, state selection, and conditional state swaps.

### 2x Layout Rules

Keep each `u/v` pair adjacent:

```text
slot0 = u
slot1 = v
```

This lets the sum/difference square input be built with the same pair-block
reverse used by 1x:

```text
<u0, v0, u1, v1> -> <u0 + v0, u0 - v0, u1 + v1, u1 - v1>
```

The two instances do not need to be physically adjacent in every intermediate
round.  The important invariant is that every slot contains useful work and
that each writeback can be expressed as a fixed slot copy into the instance's
next `R0/R1/R2` state.

## Allowed and Forbidden Movement

Allowed:

- logical view changes that generate no instruction;
- pair-block copy, duplicate, or reverse;
- compile-time fixed shuffle;
- simple unpack/align-style rearrangement;
- mask blend for point select or conditional swap;
- broadcast from an already-live register.

Avoid:

- arbitrary `vpermt2q` / `vpermi2q`;
- gather/scatter;
- per-round mask load/store for tail handling;
- per-round AoS-to-SoA or SoA-to-AoS conversion;
- unpacking to scalar RADIX-64 and re-entering scalar code.

The initial API boundary may pack scalar arrays into the persistent internal
state once, and the final API boundary may unpack once.  The main bit loop must
stay packed.

## Reduction Policy

Use the same strict-output policy as the existing 4x2 curve helpers:

```text
fp2_mul_4x2x1w(...)
fp8_cond_sub_p(...)
fp2_sqr_4x2x1w(...)
fp8_cond_sub_p(...)
```

Do not assume a lazy output range unless a dedicated benchmark shows that the
range remains valid across the whole fused step and wins after carry pressure
is measured.

The first implementation should prefer correctness and comparable behavior to
the current `xDBL_4x2x1x1w()` / `xDBLADD_4x2x1x1w()` helpers.  A later
micro-optimization can remove redundant reductions only with tests and cycle
counts.

## Validation Plan

Add tests under `src/ec/opt/poke_lvl1/test/`:

```text
xdbmul-1x.test_poke_lvl1
xdbmul-2x.test_poke_lvl1
```

Each test should:

- generate scalar oracle inputs in RADIX-64;
- convert the same inputs to RADIX-52 once;
- call `ec_biscalar_mul_bounded()` or `xDBLMUL_bounded()` as the oracle;
- call the new packed 1x or 2x entry point;
- convert the packed result back to RADIX-64;
- compare projective Montgomery points with cross-products or `ec_is_equal()`;
- include edge cases for parity classes: even/even, even/odd, odd/even,
  odd/odd;
- include `kbits == 1` cases;
- include invalid-difference cases that must return `0`.

Do not compare RADIX-52 and RADIX-64 limbs directly.

## Benchmark Plan

Benchmark the following boundaries separately:

```text
scalar_1x_xDBLMUL_bounded
vector_1x_core_only
vector_1x_pack_core_unpack

scalar_2x_two_calls
vector_2x_core_only
vector_2x_pack_core_unpack
```

A result is useful only if it reports both:

- arithmetic-core speedup, showing whether the 4x2 schedule reduced M/S rounds;
- wrapper erosion, showing whether packing, blends, carries, and spills
  consumed the theoretical win.

Expected first-order outcome:

```text
1x: arithmetic rounds improve, but wrapper and state-movement cost must be measured.
2x: stronger candidate because all M and S rounds are full.
```

Keep only benchmark-backed changes.  If a clever layout reduces dummy lanes but
adds expensive cross-lane permutation or spills, reject it.

## Implementation Order

1. Add small local helpers for 4x2 slot duplicate, pair reverse, pair sum/diff,
   and point mask select.
2. Add the 1x recoding wrapper and 1x fused step.
3. Add 1x differential tests against scalar `xDBLMUL_bounded()`.
4. Add the 2x fused step using the same helpers.
5. Add 2x differential tests.
6. Add core-only and wrapper-included benchmarks.
7. Only after benchmarks, decide whether a protocol caller should use 1x/2x
   instead of the existing scalar or 8x path.
