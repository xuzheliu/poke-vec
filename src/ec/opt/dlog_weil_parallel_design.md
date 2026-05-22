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

After the vector pairing front-end, the natural back-end shape is:

```text
fp2_dlog_5e_4way(out[4], f[4] = w[1..4], g = w0, POWER_OF_5)
fp2_dlog_35_4way(out[4], f[4] = w[1..4], g = w0)
```

This is exactly four independent target dlogs sharing one generator. The output
ordering must match the scalar path:

```text
out[0] -> scalarQ1
out[1] -> scalarP1
out[2] -> scalarQ2
out[3] -> scalarP2
```

For `ec_dlog_weil_5`, keep the whole recursive dlog arithmetic in four-lane
fp2 form:

```text
pows_f[k][lane] = target lane state
pows_g[k]       = shared generator state, broadcast when used
```

The initial `g^{-1}` is a conjugate of `w0`, not an inversion. The recursive
updates are only fp2 squaring, multiplication, equality-to-one tests, and
small-digit selection in base 5. These operations can be mapped onto the
existing SIMD fp2 data flow with per-lane masks. The scalar multi-precision
result accumulation remains outside the fp2 SIMD core.

For `ec_dlog_weil_35`, split the four-lane work the same way as the scalar
Garner path:

```text
f3[lane] = f[lane]^(5^POWER_OF_5)
g3       = g^(5^POWER_OF_5)
a3[4]    = dlog_3e_4way(f3[4], g3)
t[lane]  = g^a3[lane]
f5[lane] = f[lane] * conjugate(t[lane])
g5       = g^(3^POWER_OF_3)
a5[4]    = dlog_5e_4way(f5[4], g5)
out[lane] = CRT/Garner(a3[lane], a5[lane])
```

The lane-dependent `t^{-1}` step is still inversion-free because each `t` is a
power of the same pairing generator. Use conjugation lane-wise instead of
batch-inverting the four `t` values.

This makes the dlog back-end suitable for a direct fp2 SIMD replacement: the
field work stays in fp2 lanes, while only the final digit arrays and CRT scalar
assembly remain scalar integer code.

## Correctness Requirements

The vector cubical ladder output must be validated by final Weil ratio, not only
by projective point equality. Cubical representatives may carry scale factors,
and the ratio consumer is sensitive to whether those scales cancel correctly.

Required tests before protocol integration:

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

## Non-Goals

This document does not propose a parallel multi-precision integer interface.
The integer work in `fp2_dlog_*` is exponent reconstruction and CRT-like scalar
assembly. The proposed dlog back-end parallelizes the fp2 data flow and returns
four ordinary scalar digit arrays.

This document also does not replace the scalar ref path. The optimized path
should be introduced as a separate comparison implementation first, then wired
into `src/poke/opt/pokex/poke.c` only after correctness and benchmark evidence
are available.
