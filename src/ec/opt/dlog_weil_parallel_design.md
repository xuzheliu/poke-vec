# dlog_weil_parallel_design: Parallel Weil Pairing Front-End

This note records the intended optimized front-end for `ec_dlog_weil_35()` and
`ec_dlog_weil_5()` in the lvl1 opt path. The scope is deliberately narrow: only
parallelize the five odd-Weil pairing evaluations that feed the existing
`fp2_dlog_35()` / `fp2_dlog_5e()` scalar recombination code.

The design is for the POKE protocol cases reached from keygen and decrypt:

```text
keygen  -> ec_dlog_weil_35  -> 5 pairings over THREE_FIVE_pF
decrypt -> ec_dlog_weil_5   -> 5 pairings over FIVEpF
```

The final fp2 discrete-log step can be optimized later, but it is not part of
this first integration boundary.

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
switching the protocol call sites. The first implementation should still call
`fp2_dlog_35()` / `fp2_dlog_5e()` after producing `w0..w4`.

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

## Optional Fusion With fp2 Dlog Inverses

The pairing assembly batch can optionally include one more value to help the
next stage:

```text
batch_inv(D[0..4], w0)
```

This gives `w0^{-1}` cheaply after the pairings are known. For `ec_dlog_weil_5`,
the four `fp2_dlog_5e()` calls share the same generator `w0`, so a four-way dlog
wrapper can reuse `w0^{-1}` instead of recomputing it per scalar dlog call.

For `ec_dlog_weil_35`, this only solves part of the inversion work. The later
`fp2_dlog_35()` step computes lane-dependent values `t = w0^a3`; those `t`
values are not known until after the 3-power dlogs finish. A future four-way
`fp2_dlog_35` wrapper should batch-invert those four `t` values in a second
batch.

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
assembly, not the dominant pairing arithmetic. Keep the first implementation
focused on vector fp2 cubical ladders and batched fp2 inversions.

This document also does not replace the scalar ref path. The optimized path
should be introduced as a separate comparison implementation first, then wired
into `src/poke/opt/pokex/poke.c` only after correctness and benchmark evidence
are available.
