# dlog_weil_parallel_design: Parallel Weil Pairing and fp2 Dlog

This note records the intended optimized path for `ec_dlog_weil_35()` and
`ec_dlog_weil_5()` in the lvl1 opt path. The first integration boundary is the
five-way odd-Weil pairing front-end. The next boundary is a four-lane fp2 dlog
back-end that consumes the five pairing outputs directly.

The design is for the POKE protocol cases reached from keygen and decrypt:

```text
keygen  -> ec_dlog_weil_35  -> 5 pairings over THREE_FIVE_pF
decrypt -> ec_dlog_weil_5   -> 5 pairings over FIVEpF
```

The pairing front-end produces one common generator and four target values. The
fp2 discrete-log step therefore needs exactly four target dlogs:

```text
g  = w0
x1 = dlog_g(w1) -> scalarQ1
x2 = dlog_g(w2) -> scalarP1
x3 = dlog_g(w3) -> scalarQ2
x4 = dlog_g(w4) -> scalarP2
```

There is no fifth target dlog for `w0`; `w0` is only the shared generator.

## Current Scalar Shape

Both scalar functions compute the same pairing pattern:

```text
w0 = e(P,  Q)
w1 = e(P,  P1)  -> scalarQ1
w2 = e(P1, Q)   -> scalarP1
w3 = e(P,  P2)  -> scalarQ2
w4 = e(P2, Q)   -> scalarP2
```

Each `weil_odd()` does two cubical ladders:

```text
cLADDER(n; P, Q, P - Q) -> Q + nP, nP
cLADDER(n; Q, P, Q - P) -> P + nQ, nQ
```

Therefore one `ec_dlog_weil_*` call needs ten cubical ladder executions. The
current ref-side `ec_dlog_weil_35_batched()` already removes repeated point
normalization by touching the nine unique points once. The opt design should
start from that point set and replace the scalar ladders with vector ladders.

## Target Front-End

Add separate opt-only comparison entry points first, for example:

```text
ec_dlog_weil_35_pairing_parallel(...)
ec_dlog_weil_5_pairing_parallel(...)
```

These should preserve the existing public scalar APIs until benchmarks justify
switching the protocol call sites. The first implementation may still call
`fp2_dlog_35()` / `fp2_dlog_5e()` after producing `w0..w4`; the intended second
step is to replace those four scalar calls with a four-lane fp2 dlog wrapper.

The five pairings create ten directed ladder jobs:

```text
0: P,  Q,  PmQ      1: Q,  P,  PmQ
2: P,  P1, PmP1     3: P1, P,  PmP1
4: P1, Q,  P1mQ     5: Q,  P1, P1mQ
6: P,  P2, PmP2     7: P2, P,  PmP2
8: P2, Q,  P2mQ     9: Q,  P2, P2mQ
```

Use one `cubical_ladder8x_8x1x1x1w()` call for jobs 0..7 and one
`cubical_ladder2x_*_2x4x1x1w()` call for jobs 8..9. This gives a natural
`8x + 2x` split without padding lanes or changing the existing ladder ABI.

## Input Preparation

The pairing front-end should prepare the same points as `ec_dlog_weil_35_batched()`:

```text
P, Q, P1, P2, PmQ, PmP1, P1mQ, PmP2, P2mQ
```

Normalize all nine cubical points together and cache `1/x` for each point:

```text
batch_inv(P.x, P.z, Q.x, Q.z, ..., P2mQ.x, P2mQ.z)
```

The output is:

```text
normalized X/Z points with Z = 1
ix[P] = 1 / x(P)
...
ix[P2mQ] = 1 / x(P2mQ)
```

This is the same arithmetic shape as `to_cubical_points_i()` in the ref batched
path, but the opt front-end then converts the normalized points and cached
inverses from RADIX-64 to RADIX-52.

## Curve Coefficient

The vector cubical ladder formulas need the affine Montgomery coefficient `A`,
not the projective `A24` point itself. Passing `(A + 2C) / 4C` directly where
`A/C` is expected is wrong.

If the caller has the curve in `(A:C)` form, compute:

```text
A_aff = A / C
```

This costs one `fp2_inv(C)` unless `C = 1` is already known. If only a projective
`A24 = (a:c)` is available, first rebuild a projective `(A:C)` pair from the
identity

```text
A24 = (A + 2C : 4C).
```

A convenient representative is:

```text
C = c
A = 4*a - 2*c
```

Then recover the affine coefficient with the same rule:

```text
A_aff = A / C = (4*a - 2*c) / c = 4 * a / c - 2
```

If `A24` was not normalized, this introduces one inversion of `c`. Treat that as
the curve-coefficient denominator `C` and append it to the same batch used for
cubical point normalization, for example:

```text
batch_inv(P.x, P.z, Q.x, Q.z, ..., P2mQ.x, P2mQ.z, C)
```

The returned inverse gives both the normalized point data and `C^{-1}` for
`A_aff = A * C^{-1}`. If the code has already normalized `A24` to `(a:1)`, then
the conversion is only `A_aff = 4*a - 2`; however the design must not silently
assume that normalization was free.

The prepared `A_aff` is then converted to RADIX-52 and broadcast to all vector
lanes used by the `8x` and `2x` ladder calls.

## Pairing Assembly Without Per-Ladder Division

Do not convert each ladder into an affine fp2 ratio first. Keep each ladder ratio
as a projective fp2 pair and do only one inversion per Weil pairing.

For one directed ladder output, scalar `ratio()` is equivalent to:

```text
ratio(PnQ, nQ, P) = PnQ.z / (nQ.x * P.z)
```

Represent this as:

```text
R = (num, den) = (PnQ.z, nQ.x * P.z)
```

For one Weil pairing, the two directed ladder ratios are:

```text
R0 = num0 / den0
R1 = num1 / den1
w  = R0 / R1
```

So assemble the final pairing as:

```text
N = num0 * den1
D = den0 * num1
w = N * D^{-1}
```

Across the five pairings, compute `N[5]` and `D[5]`, then call:

```text
fp2_batched_inv(D, 5)
for i in 0..4:
    w[i] = N[i] * D[i]
```

This avoids ten per-ladder ratio inversions and replaces the five final pairing
inversions with one batched inversion over five denominators.

## fp2 Dlog Inversion Rule

Only the inversions inside the `fp2_dlog_*` layer are covered by this rule. The
inputs to those routines are Weil pairing outputs and powers of those outputs,
so they lie in the odd-order root-of-unity subgroup of `Fp2`. For these values,
the inverse is the Frobenius conjugate:

```text
z^{-1} = z^p = conjugate(z)
```

In the current `Fp2 = Fp[i]` representation this is just:

```text
(a + b*i)^{-1} = a - b*i
```

Therefore the following dlog-layer inversions should be replaced by an explicit
root-of-unity inverse helper rather than by `fp2_inv()`:

```text
fp2_dlog_3e:  pows_g[0] = g^{-1}
fp2_dlog_5e:  pows_g[0] = g^{-1}
fp2_dlog_35:  t^{-1}, where t = g^a3
```

The helper should be named for the invariant, for example
`fp2_root_of_unity_inv()` or `fp2_mu_inv()`, and implemented as conjugation. Do
not apply this rule to cubical point normalization, projective coordinate
denominators, or pairing assembly denominators; those values are ordinary `Fp2`
elements and still need real inversion or batch inversion.

## Four-Lane fp2 Dlog Back-End

After the vector pairing front-end, the back-end consumes four target pairing
values and one shared generator:

```text
fp2_dlog_5e_4x(out[4], f[4] = w[1..4], g = w0, POWER_OF_5)
fp2_dlog_35_4x(out[4], f[4] = w[1..4], g = w0)
```

The output order is part of the ABI. It must match the scalar Weil dlog path:

```text
out[0] -> scalarQ1   from w1 = e(P,  P1)
out[1] -> scalarP1   from w2 = e(P1, Q)
out[2] -> scalarQ2   from w3 = e(P,  P2)
out[3] -> scalarP2   from w4 = e(P2, Q)
```

### Packed fp2 Layout

Use the existing `fp8_52` plus `fp2_*_4x2x1w()` arithmetic for four fp2
elements. Each physical field vector stores interleaved real/imaginary lanes.
With `_SET(a7, ..., a0)`, the logical packing is:

```text
physical lane: 7    6    5    4    3    2    1    0
value:         im0  re0  im1  re1  im2  re2  im3  re3
logical fp2:   f0        f1        f2        f3
```

All lane masks must be expressed in terms of logical fp2 lanes and expanded to
both physical lanes before blending or comparing:

```text
logical lane 0 -> physical mask 0xc0
logical lane 1 -> physical mask 0x30
logical lane 2 -> physical mask 0x0c
logical lane 3 -> physical mask 0x03
```

The pack/unpack helpers should be private to `dlog_weil_parallel.c` unless a
second caller appears. They convert only representation and lane layout:

```text
fp2_pack_4x(fp8_52 *r, const fp2_t f[4])
fp2_broadcast_4x(fp8_52 *r, const fp2_t *g)
```

`fp2_pack_4x()` converts each scalar RADIX-64 fp2 element to RADIX-52 and writes
the interleaved 4x layout above. `fp2_broadcast_4x()` writes the same generator
into all four logical lanes.

### Root-Of-Unity Helpers

The dlog layer only handles powers of pairing outputs, so inverses are
conjugates. The four-lane helper is:

```text
fp2_conj_4x(re + im*i) = re - im*i
```

This helper is used for:

```text
pows_g[0] = conjugate(g)
t_inv     = conjugate(t), where t[lane] = g^a3[lane]
```

It must not be reused for arbitrary cubical denominators or point
normalization. Those still require actual inversion or batched inversion.

### Recursive `p^e` Dlog Kernel

Implement one shared kernel parameterized by the small radix:

```text
fp2_dlog_pe_digits_4x(digits[e][4], f4, g4, e, radix)
```

where `radix` is `3` or `5`. The kernel follows the scalar divide-and-conquer
recursion exactly, but its fp2 state is four-lane:

```text
pows_f[k] = lane-dependent target state
pows_g[k] = inverse generator state, normally broadcast across lanes
```

At each recursive split:

```text
right = len / 2
left  = len - right
pows_f[stack] = pows_f[stack - 1]^(radix^left)
pows_g[stack] = pows_g[stack - 1]^(radix^left)
recurse right at the same output digit offset
recurse left  at offset + right
```

The base case extracts one digit per lane. It first checks whether
`pows_f[top] == 1`; lanes that match get digit `0`. For each candidate
`i = 1 .. radix-1`, multiply by one more `pows_g[top]` and select only the
lanes that become one:

```text
cur = pows_f[top]
found = is_one_4x(cur)
digit[lane] = 0 where found

for i in 1 .. radix-1:
    cur *= pows_g[top]
    newly_found = is_one_4x(cur) & ~found
    digit[lane] = i where newly_found
    found |= newly_found
```

All four lanes must be found. A missing lane is a correctness failure; do not
silently return zero. After a digit is known, update lower stack frames just as
the scalar code does:

```text
factor[lane] = pows_g[j][lane]^digit[lane]
pows_f[j]    = pows_f[j] * factor
pows_g[j]    = pows_g[j]^radix
```

`factor` is built with small fixed candidates and per-lane blends, not with
variable-time scalar exponentiation:

```text
factor = 1
pow    = pows_g[j]
for i in 1 .. radix-1:
    factor = select(factor, pow, digit == i)
    pow *= pows_g[j]
```

The kernel stores only small digits:

```text
uint8_t digits[POWER_OF_3][4]
uint8_t digits[POWER_OF_5][4]
```

The multi-precision scalar values are reconstructed after the fp2 recursion has
finished.

### Equality-To-One

`is_one_4x()` is a correctness-sensitive boundary. The vector arithmetic may
leave field limbs in a valid but non-canonical representative, so a raw limb
comparison against Montgomery one is only valid if the preceding operation is
known to produce canonical outputs. The robust rule is:

```text
reduce each physical field lane before comparison
compare real lane with R52
compare imaginary lane with zero
combine the two physical lanes into one logical fp2 result
```

If the vector field API later exposes a constant-time `fp8_is_equal_modp()`,
use that. Until then, the dlog helper should either canonicalize before the
raw compare or use a checked unpack-to-scalar comparison in diagnostic builds.

### `fp2_dlog_5e_4x`

The five-power entry point is the thin wrapper around the shared kernel:

```text
pack f[0..3] into f4
broadcast g into g4
digits5 = dlog_pe_digits_4x(f4, g4, POWER_OF_5, 5)
out     = sum_i digits5[i] * 5^i
```

The final reconstruction can still be vectorized at the limb level without
creating a public vector big-int API. Use an internal `mp4_64_t`:

```text
typedef struct {
    __m512i limb[NWORDS_ORDER];  // lanes 0..3 hold the four scalars
} mp4_64_t;
```

For each digit position, precompute scalar multiples of the current weight:

```text
multiple[d] = d * weight, d in 0..4
term[lane]  = multiple[digit[i][lane]]
acc        += term
weight     *= 5
```

`mp4_add()` must propagate carry independently in lanes 0..3. Lanes 4..7 are
unused and should remain zero.

### `fp2_dlog_35_4x`

The `35` entry point keeps the scalar Garner decomposition but executes the fp2
work in four lanes:

```text
f3[lane] = f[lane]^(5^POWER_OF_5)
g3       = g^(5^POWER_OF_5)
digits3  = dlog_pe_digits_4x(f3, g3, POWER_OF_3, 3)

t[lane]  = g^a3[lane]
f5[lane] = f[lane] * conjugate(t[lane])
g5       = g^(3^POWER_OF_3)
digits5  = dlog_pe_digits_4x(f5, g5, POWER_OF_5, 5)
```

`t = g^a3` should be computed directly from the base-3 digit table in four-lane
fp2 form:

```text
t    = 1
base = g
for i in 0 .. POWER_OF_3-1:
    factor[lane] = base^digits3[i][lane]
    t *= factor
    base = base^3
```

No inversion is needed for `f5`; `conjugate(t)` is valid because `t` is still a
root of unity.

The final scalar is:

```text
out[lane] = a3[lane] + THREEpF * a5[lane]
```

This can reuse the same `mp4_64_t` accumulation routine by changing only the
initial weight:

```text
acc = 0
add_weighted_digits(acc, digits3, radix = 3, start_weight = 1)
add_weighted_digits(acc, digits5, radix = 5, start_weight = THREEpF)
store acc lanes 0..3 into out[0..3]
```

The scalar reference finishes with a modular reduction by the full
`3^POWER_OF_3 * 5^POWER_OF_5` order. In this construction `a3` is already in
`[0, 3^POWER_OF_3)` and `a5` is in `[0, 5^POWER_OF_5)`, so the sum above is
strictly below the full order and does not require a reduction. Keep the
reduction in mind if a future CRT formula changes.

### Integration Boundary

`ec_dlog_weil_5_pairing_parallel()` and
`ec_dlog_weil_35_pairing_parallel()` should call the vector dlog wrappers after
assembling `w[0..4]`:

```text
targets = { w[1], w[2], w[3], w[4] }
outs    = { scalarQ1, scalarP1, scalarQ2, scalarP2 }

fp2_dlog_5e_4x(outs, targets, &w[0], POWER_OF_5)
fp2_dlog_35_4x(outs, targets, &w[0])
```

The wrappers should return `bool`. The pairing-parallel entry points may assert
success in debug builds, but test binaries should check the return value so
lane-local failures are visible.

### Known Traps

Do not use the 4x dlog functions as four scalar calls hidden behind a SIMD API.
The recursive fp2 state, digit search, and `35` decomposition should stay in
packed fp2 form through the final digit tables.

Do not assume `fp2_sqr_4x2x1w()` and `fp2_mul_4x2x1w(a, a)` are interchangeable
until both are covered by scalar/vector differential tests for this exact
layout. Repeated `pow3` and `pow5` chains amplify even a one-lane shuffle bug.

Do not wire the vector dlog wrappers into the protocol path until direct dlog
tests pass for independent exponents in all four lanes and the full
pairing-parallel comparison matches the scalar `ec_dlog_weil_5()` and
`ec_dlog_weil_35()` outputs.

## Correctness Requirements

The vector cubical ladder output must be validated by final Weil ratio, not only
by projective point equality. Cubical representatives may carry scale factors,
and the ratio consumer is sensitive to whether those scales cancel correctly.

Required ladder and pairing tests before protocol integration:

```text
ctest -V -R "cubical-ladder2x-weil.test_poke_lvl1"
ctest -V -R "cubical-ladder8x.test_poke_lvl1"
```

The `cubical-ladder8x` test must include Weil-ratio checks for:

```text
THREEpF
FIVEpF
THREE_FIVE_pF
```

The protocol comparison test should then check the new parallel entry point
against the scalar `ec_dlog_weil_35()` / `ec_dlog_weil_5()` outputs for the same
input basis and curve.

Required direct dlog coverage:

```text
fp2_dlog_5e_4x(f = g^a for four independent a values)
fp2_dlog_35_4x(f = g^a for four independent a values)
ec_dlog_weil_5_pairing_parallel()  == ec_dlog_weil_5()
ec_dlog_weil_35_pairing_parallel() == ec_dlog_weil_35()
```

The direct dlog exponents should not all be small. Include cases that exercise
nonzero higher base-3 and base-5 digits, because failures in recursive stack
updates often pass trivial low-digit tests.

## Non-Goals

This document does not propose a public parallel multi-precision integer
interface. The dlog back-end may use a private `mp4_64_t` accumulator for digit
reconstruction and CRT assembly, but it returns four ordinary scalar digit
arrays and does not expose vector integer arithmetic outside the opt dlog file.

This document also does not replace the scalar ref path. The optimized path
should be introduced as a separate comparison implementation first, then wired
into `src/poke/opt/pokex/poke.c` only after correctness and benchmark evidence
are available.
