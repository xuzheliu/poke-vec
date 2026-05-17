# Gluing Step Plan

Updated: 2026-05-17

This note records the planned optimized gluing step for the HD `(2,2)` chain.
Unlike the SQIsign specification presentation, this plan does not treat gluing
as one monolithic codomain routine plus one monolithic evaluation routine.  The
goal is to expose the substeps that are useful for AVX-512IFMA scheduling:

1. build the initial torsion and stack points with the existing strategy,
2. compute the theta change-of-basis matrix,
3. convert the 8-torsion kernel points with `ProductToTheta`,
4. compute only the low-latency first codomain data,
5. lift or recover the general points needed by evaluation,
6. run `ADDComponents`,
7. finish `GluingEval` with a 2x or 4x theta schedule.

The scalar reference implementation remains `src/hd/ref/hdx/theta_isogenies.c`.
The optimized path must preserve the same strategy indices and the same stack
semantics as `theta_chain_comput_strategy()`.

## Source Mapping

Use the following source boundaries when checking or implementing this note:

```text
SQIsign Round 2 spec:
    ADDComponents, ProductToTheta, ThetaChangeOfBasis,
    GluingCodomain, GluingEval, and GluingEvalSpecial.

DMPR:
    theta-model codomain/evaluation formulas, projective vs normalized
    precomputation choices, and coordinate-permutation equivalences.

ePrint 2024/971:
    x-only gluing setup, adjacent-point Okeya-Sakurai recovery, and the
    implementation reason for avoiding full Jacobian stack construction.

This repository:
    strategy indices, retained stack semantics, scalar oracle behavior, and
    current `theta_gluing_t` field names.
```

## Scope

The gluing step is the first step of the `(2,2)` chain.  For the current POKE
call pattern, `theta_chain_comput_strategy(..., n, ..., strategies[2], 1)` gets
two independent kernel generators

```text
T1 = (T1.P1, T1.P2)
T2 = (T2.P1, T2.P2)
```

of order `2^(n+2)`.  The existing strategy first constructs stack entries

```text
points1[i] = [2^level_sum_i] T1
points2[i] = [2^level_sum_i] T2
```

where `level_sum_i` is accumulated from the stored strategy.  The last stack
entry used by gluing has `level_sum = n - 1`, hence

```text
T1'' = [2^(n-1)] T1
T2'' = [2^(n-1)] T2
```

are 8-torsion points.  The optimized path must produce the same `T1''`, `T2''`,
and earlier stack entries as the scalar path.

## Strategy Stack

The strategy schedule should be reused exactly.  The optimized implementation
should replace the scalar Jacobian `double_couple_jac_point_iter()` work in the
initial gluing stack construction with an x-only path where possible.

For each elliptic component point `P0`, keep the x-only pair

```text
R  = [s]P0
Rp = [s+1]P0
diff = P0
```

and update it with repeated `xDBLADD`:

```text
xDBLADD(R, Rp, diff = P0)
    R  <- [2s]P0
    Rp <- [2s+1]P0
```

Thus each stack entry stores `x([s]P0)` and the adjacent `x([s+1]P0)`.  Storing
both `x([s+1]P0)` and `x([s-1]P0)` is not necessary for the main design; one
adjacent point is enough for later y-recovery.  The 2024/971 paper writes both
the `s + 1` and `s - 1` Okeya-Sakurai recovery variants.  The planned stack uses
the `s + 1` variant because it is exactly what repeated `xDBLADD(R, Rp, P0)`
keeps available.  If the implementation instead uses the scalar
`lift_basis(P, Q, PmQ)` at every stack level, it must also maintain
`[2^level](T1 - T2)`, which defeats part of the x-only stack benefit.

The natural 4-way grouping for the initial elliptic work is by curve parameter:

```text
lane0 = T1.P1 on E1
lane1 = T2.P1 on E1
lane2 = T1.P2 on E2
lane3 = T2.P2 on E2
```

This matches a 4x elliptic `xDBLADD` layout where lanes 0 and 1 share `E1`, and
lanes 2 and 3 share `E2`.

## Change Of Basis

After the strategy stack has produced the final 8-torsion pair, compute:

```text
T1' = [2]T1''
T2' = [2]T2''
N   = ThetaChangeOfBasis(T1', T2')
```

The matrix `N` is the only change-of-basis object used by both the codomain and
evaluation sides of gluing.  The optimized implementation should make this
boundary explicit:

```text
gluing_basis_t:
    theta_change_matrix N
    product kernel T1'', T2''
    product doubled kernel T1', T2'
```

The current scalar reference computes an equivalent base-change matrix inside
`gluing_comput()`.  The optimized path should prefer the SQIsign-style
`ThetaChangeOfBasis` boundary so that `ProductToTheta` and `GluingEval` can
share the same matrix representation.

## ProductToTheta

The first operation after `N` is available is `ProductToTheta` on the 8-torsion
kernel points:

```text
P1 = ProductToTheta(T1'', N)
P2 = ProductToTheta(T2'', N)
```

The output is two theta points.  The preferred packing is the existing 2x theta
layout:

```text
P1 = (x0, y0, z0, t0)
P2 = (x1, y1, z1, t1)

lanes = x0 | y0 | z0 | t0 | x1 | y1 | z1 | t1
```

This matches `theta_point_2x52_t` and the existing `fp2_*_8x1x1w` field
interface.  This step is part of gluing setup, not part of the generic
`theta_isogeny_eval` phase.

## Codomain

The codomain substep should be recorded and implemented as a low-latency 1x
operation, even when its internal field work uses vector lanes.  The reason is
that there is only one first gluing codomain in a chain; batching multiple
independent chains is not the immediate target.

The codomain input is:

```text
P1 = ProductToTheta(T1'', N)
P2 = ProductToTheta(T2'', N)
```

The codomain output should include the first theta-null point and the exact
evaluation data consumed by the selected gluing evaluator:

```text
gluing_codomain_t:
    dual theta-null D = (alpha, beta, gamma, 0)
    inverse dual theta-null I = (alpha^-1, beta^-1, gamma^-1, 0)
    theta null 0A = H(D)
    J = (x, x, y, y), the dual theta point Phi(T1'') used by GluingEval
    change-of-basis matrix N
    zero-coordinate convention / permutation metadata
```

This matches SQIsign `GluingCodomain`.  The general `GluingEval` path consumes
`J` and `N`.  The one-zero-coordinate special evaluator consumes `I` and `N`.
The current scalar reference stores an older `precomputation` field; in the
SQIsign-style design that field should be treated as an implementation cache,
not as a separate mathematical output.

The implementation should keep the zero-coordinate convention explicit.  The
SQIsign presentation above uses the fourth coordinate as zero.  DMPR and
2024/971 often present the same gluing case after a coordinate permutation, for
example `alpha = 0`.  These are not different algorithms, but any scalar oracle
comparison must either use the same convention or apply the documented
permutation.

The codomain substep should not absorb stack evaluation.  Its job ends after it
has produced the first gluing theta structure and the data consumed by
`GluingEval`.

## Eval Inputs

The points evaluated through gluing are the earlier strategy stack entries and
the protocol evaluation points.  General `GluingEval` requires the evaluated
product point `P` and the fixed helper `T1''` in Jacobian coordinates before
`ADDComponents`.

There are two possible sources:

1. Stack points built x-only:
   - store `x([s]P0)` and adjacent `x([s+1]P0)`,
   - use the original lifted `P0` and Okeya-Sakurai-style y-recovery to recover
     the Jacobian point for `[s]P0`,
   - avoid maintaining every `[s](T1 - T2)` unless debugging needs it.
2. Protocol evaluation points:
   - currently these are basis-like inputs,
   - when using the general `ADDComponents` path, use a parallel `lift_basis`
     design where possible,
   - when the point has the special form `(R1, 0)` or `(0, R2)`, the SQIsign
     `GluingEvalSpecial` path can avoid `ADDComponents` and does not require a
     full product Jacobian lift,
   - keep the scalar `lift_basis` and scalar special-eval paths as oracles until
     the parallel versions are tested.

The parallel degree for `lift_basis` is still open.  Candidate widths:

```text
2x lift_basis:
    lift two basis points on the same curve, matching P/Q recovery.

4x lift_basis:
    lift P and Q on two curves at once, matching one product basis.

8x lift_basis:
    useful only if the arithmetic can batch several independent products
    without excessive permutation cost.
```

The first implementation should test 2x and 4x.  An 8x `lift_basis` should wait
until the 4x data movement is understood.

## ADDComponents

`ADDComponents` should follow the SQIsign `GluingEval` structure.  For each
product point `P = (P1, P2)` in Jacobian coordinates and fixed
`T1'' = (T1, T2)`, compute the two elliptic component calls:

```text
u1, v1, w1 = ADDComponents(P1, T1, E1)
u2, v2, w2 = ADDComponents(P2, T2, E2)
```

`ADDComponents` does not return the theta vectors `U` and `V` directly, and it
does not require first materializing the full product point `P + T1''`.  Each
elliptic call returns the common-denominator representation of the two x-only
sums:

```text
P_i + T_i = (u_i - v_i : w_i)
P_i - T_i = (u_i + v_i : w_i)
```

The product-level vectors used by `GluingEval` are then assembled as:

```text
U = (u1*u2 + v1*v2, u1*w2, w1*u2, w1*w2)
V = (v1*u2 + u1*v2, v1*w2, w1*v2, 0)
```

This is the point at which cross-curve products enter the schedule.
The `v1*w2` term in `V[1]` follows from expanding the product theta coordinates
of `P + T1''` and `P - T1''`; using `v1*w1` there would mix denominators from
the same elliptic component and is not type-consistent.

This is also the main place where the planned SQIsign-style evaluator differs
from the current scalar reference internals.  The current C path recovers a
helper point by adding `phi->xyK1_4 = [2]T1''` and then uses the legacy
`precomputation` field to fill the missing coordinate.  The optimized
`ADDComponents` path should use `T1''` as in SQIsign `GluingEval`; use the
current scalar function as an output oracle, not as the internal schedule to
clone.

The main scheduling question is the parallel width:

```text
2x gluing eval:
    evaluate two product points together.
    ADDComponents sees four elliptic additions/components:
        eval0.P1, eval1.P1 on E1
        eval0.P2, eval1.P2 on E2
    This naturally maps to 4x ADDComponents.

4x gluing eval:
    evaluate four product points together.
    ADDComponents sees eight elliptic additions/components.
    This maps to 8x ADDComponents if the lane layout and curve constants are
    cheap enough to manage.
```

The 2x path is the safer first target because it matches the existing 2x theta
layout and the current chain stack has paired `Q1[i]`, `Q2[i]` evaluation
points.  The 4x path is a follow-up if the 2x path shows that ADDComponents and
the `N * U`, `N * V` transforms dominate.

## GluingEval Core

After `ADDComponents`, the remaining gluing evaluation should be organized
around the same width chosen above and must keep the SQIsign order of
operations:

```text
2x GluingEval:
    pack two theta points as
        x0 | y0 | z0 | t0 | x1 | y1 | z1 | t1
    assemble U0, V0, U1, V1 from ADDComponents
    compute N * U and N * V as matrix-vector products
    square both transformed vectors
    compute H(S(N*U) - S(N*V))
    multiply the first two coordinates by J.y and the last two by J.x
    finish with the final Hadamard layer

4x GluingEval:
    pack four theta points with a component-pair layout
    compute two 2x groups or a true 4x kernel depending on permutation cost
    use 8x ADDComponents only if it reduces total cycles after packing
```

`N * U` and `N * V` are matrix-vector products, not lane-wise scalar
multiplications.  A vector implementation can still use the existing
`fp2_*_8x1x1w` primitives for the row products, but it needs explicit lane
reductions for each output coordinate.

Do not force all gluing code into the generic `theta_generic_eval_2x/4x/8x`
shape.  `GluingEval` has extra `ADDComponents`, cross-curve products, `N`
multiplication, and `J` multiplication work before it reaches a generic-looking
Hadamard expression.

## Suggested Kernel Boundaries

The planned boundaries are:

```text
gluing_strategy_stack_xonly_4x(...)
    uses the existing strategy to build x-only stack entries and adjacent points

gluing_theta_change_of_basis_1x(...)
    computes N from T1', T2'

gluing_product_to_theta_2x(...)
    computes ProductToTheta(T1'', N) and ProductToTheta(T2'', N)

gluing_codomain_lowlat_1x(...)
    computes the first gluing codomain, J data, and eval precomputation

gluing_lift_or_recover_stack_2x_or_4x(...)
    recovers Jacobian coordinates for stack entries

gluing_lift_basis_2x_or_4x(...)
    lifts protocol evaluation bases for the general ADDComponents path

gluing_eval_special_2x_or_4x(...)
    handles protocol points of the form (R1, 0) or (0, R2) using I and N

gluing_addcomponents_4x_or_8x(...)
    produces elliptic u/v/w component data

gluing_eval_2x_or_4x(...)
    builds U/V, applies N, squares, applies J, and finishes theta transforms
```

## Validation Plan

Use the scalar reference as the oracle at each boundary:

1. Confirm the x-only strategy stack matches scalar
   `double_couple_jac_point_iter()` after canonical x/z conversion.
2. Confirm y-recovery or parallel `lift_basis` produces Jacobian points whose
   x/z coordinates match the stack entries and whose signs are compatible with
   the original basis relation.
3. Confirm `ThetaChangeOfBasis` plus `ProductToTheta` matches the scalar
   `gluing_comput()` theta kernel points up to the documented coordinate frame.
4. Confirm `gluing_codomain_lowlat_1x()` matches SQIsign `GluingCodomain` and
   the scalar gluing codomain, accounting for any zero-coordinate permutation.
5. Confirm `ADDComponents` matches SQIsign Algorithm 8.13 for each elliptic
   component and that the assembled `U`, `V` vectors match Algorithm 8.40.
6. Confirm the final `gluing_eval_2x` output matches `gluing_eval_basis()` for
   stack entries.
7. Confirm the special evaluator output matches `theta_chain_eval_special_case()`
   for protocol evaluation points of the form `(R1, 0)` or `(0, R2)`.

Only after these boundary checks pass should the optimized gluing step be wired
into the full `theta_chain_comput_strategy()` replacement.
