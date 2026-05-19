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

### Fused RADIX-52 Change-Of-Basis Schedule

The optimized `ThetaChangeOfBasis` implementation should keep the arithmetic in
the vector RADIX-52 representation except for the exact scalar batch-inversion
island.  The boundary is:

```text
RADIX-52 vector fp2_*_8x1x1w
    pre-inversion denominator and numerator DAG
        |
        | store/transpose eight denominator lanes
        v
RADIX-52 scalar fp2_t batch inverse through gf/ref backend
        |
        | repack eight inverse lanes
        v
RADIX-52 vector fp2_*_8x1x1w
    post-inversion matrix construction and ProductToTheta
```

The scalar reference builds four 2-by-2 matrices from the doubled kernel
components.  Write the four component records as:

```text
i in {11, 12, 21, 22}
K_i = (x_i : z_i)
[2]K_i = (u_i : w_i)

den_i = z_i
det_i = x_i*w_i - u_i*z_i
```

The actual batch-inversion set is exactly eight `fp2` values:

```text
D = z_11 | z_12 | z_21 | z_22 | det_11 | det_12 | det_21 | det_22
```

No dummy denominator is needed for the current gluing change-of-basis path.  If
a future variant has fewer than eight live denominators, every dummy lane must
be `1 + 0*i` in RADIX-52 Montgomery form; it must not be zero.

Before the inverse, compute all products that are independent of the inverse and
that will be reused afterwards:

```text
P0 = x_i*w_i | u_i*z_i        // 4 det products + 4 reusable M_i11 products
P1 = x_i*u_i | w_i*z_i        // 4 M_i10 products + 4 M_i01 products
det_i = x_i*w_i - u_i*z_i
```

This is two full `fp2_mul_8x1x1w` calls plus one fixed-lane subtraction and
permute/blend work to assemble `D`.  It avoids recomputing `u_i*z_i` after the
inverse.

At the inversion boundary, store/transpose `D` to a local scalar array.  This is
only a layout move between `vfp2_t` lanes and eight RADIX-52 scalar `fp2_t`
values; it is not a RADIX64/RADIX52 conversion.  The scalar island should call a
backend-aware helper compiled with the lvl1 RADIX-52 GF backend:

```text
gluing_batch_inv8_radix52(D)
    D[0..7] are fp2_t with FP_LIMBS == 9
    uses fp2_batched_inv-style fp2 arithmetic
    uses fp_inv from src/gf/ref/poke_lvl1/fp_p431_radix52.c
```

Do not duplicate the `fp52` add, sub, neg, mul, sqr, or inversion chain in the
HD opt code.  The required scalar operations already exist behind the
`src/gf/ref/include/fp.h` interface when `POKE_GF_BACKEND_RADIX52` is set:

```text
fp_add, fp_sub, fp_neg, fp_mul, fp_sqr, fp_inv
```

The `fp2` layer also already has the right formulas:

```text
fp2_mul, fp2_sqr, fp2_inv, fp2_batched_inv
```

For the first implementation, mirror the reference `fp2_batched_inv()` schedule
for `len = 8`: 21 scalar `fp2` multiplications plus one scalar `fp2_inv`.  Once
the boundary tests pass, the same helper can be replaced by a fixed eight-input
product tree.  The product tree has the same scalar multiplication count but
shorter dependency depth:

```text
d0 d1 d2 d3 d4 d5 d6 d7
 p01  p23  p45  p67
   q03      q47
       all
       all^-1
   q03^-1  q47^-1
 p01^-1 ... p67^-1
d0^-1 ... d7^-1
```

After repacking the eight inverse lanes:

```text
ZINV = z_11^-1 | z_12^-1 | z_21^-1 | z_22^-1
DINV = det_11^-1 | det_12^-1 | det_21^-1 | det_22^-1
```

finish the four small matrices in vector form:

```text
M_i10 = (x_i*u_i)*det_i^-1 - x_i*z_i^-1
M_i11 = (u_i*z_i)*det_i^-1
M_i00 = -M_i11
M_i01 = -(w_i*z_i)*det_i^-1
```

This post-inversion matrix-local stage is two full `fp2_mul_8x1x1w` calls:

```text
Q0 = (x_i*u_i)*det_i^-1 | (u_i*z_i)*det_i^-1
Q1 = x_i*z_i^-1        | (w_i*z_i)*det_i^-1
M_i10 = low(Q0) - low(Q1)
M_i11 = high(Q0)
M_i01 = -high(Q1)
M_i00 = -M_i11
```

The remaining 4-by-4 change matrix construction should also stay vectorized.
The useful `fp2` products are:

```text
temporary columns:      8 products  -> 1 full M8
first output row:      12 products  -> 2 M8, with 4 dummy/product-free lanes
second output row:      8 products  -> 1 full M8
third output row:       8 products  -> 1 full M8
fourth output row:      8 products  -> 1 full M8
```

Counting the fused change-of-basis matrix build outside the scalar inverse:

```text
pre-inversion products:       16 useful fp2 muls -> 2 M8
post-inversion local matrix:  16 useful fp2 muls -> 2 M8
matrix composition:           44 useful fp2 muls -> 6 M8
total outside inverse:        76 useful fp2 muls -> 10 M8 slots
```

Only the first output-row group leaves four multiplication lanes unused.  The
batch-inversion itself has eight real denominators, so it introduces no dummy
inverse lane.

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
interface.  The logical lanes are `fp2` lanes; internally the implementation
should keep the real and imaginary parts as two register groups:

```text
real lanes = Re(x0) | Re(y0) | Re(z0) | Re(t0) | Re(x1) | Re(y1) | Re(z1) | Re(t1)
imag lanes = Im(x0) | Im(y0) | Im(z0) | Im(t0) | Im(x1) | Im(y1) | Im(z1) | Im(t1)
```

For `Pi = (theta_0,i : theta_1,i)`, the product-coordinate stage is

```text
x = theta_0,1 * theta_0,2
y = theta_0,1 * theta_1,2
z = theta_1,1 * theta_0,2
t = theta_1,1 * theta_1,2
```

For two product points, this stage can be packed into one `fp2_mul_8x1x1w`:

```text
A = a0 | a0 | b0 | b0 | a1 | a1 | b1 | b1
B = c0 | d0 | c0 | d0 | c1 | d1 | c1 | d1

A * B = x0 | y0 | z0 | t0 | x1 | y1 | z1 | t1
```

Then apply the dense 4x4 change-of-basis matrix `N` while preserving the same
2x output layout.  To avoid horizontal lane reductions, broadcast one input
coordinate at a time and multiply by row-coefficient vectors:

```text
out = C0 * (x0 | x0 | x0 | x0 | x1 | x1 | x1 | x1)
    + C1 * (y0 | y0 | y0 | y0 | y1 | y1 | y1 | y1)
    + C2 * (z0 | z0 | z0 | z0 | z1 | z1 | z1 | z1)
    + C3 * (t0 | t0 | t0 | t0 | t1 | t1 | t1 | t1)

C0 = N00 | N10 | N20 | N30 | N00 | N10 | N20 | N30
```

For a dense `N`, the arithmetic count for one 2x `ProductToTheta` call is:

```text
product coordinates:      1 M8 + 0 S8
change-of-basis matrix:   4 M8 + 0 S8
total:                    5 M8 + 0 S8
```

The matrix accumulation also needs three vector additions after the four row
products.  These additions are not counted in the `M8`/`S8` total above.  The
count assumes no zero/small-coefficient special cases in `N`; such cases can be
treated as later strength reductions without changing the public 2x boundary.

This step is part of gluing setup, not part of the generic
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

The scalar reference helper is `jac_to_xz_add_components()` in
`src/ec/ref/ecx/ec.c`, with the public declaration in
`src/ec/ref/include/ec.h`.  The duplicated POKE-specific ref implementation is
in `src/ec/ref/poke_ecx/ec.c`.  Its dedicated oracle test is
`src/ec/ref/ecx/test/add-components-test.c`, wired as
`add-components.test_poke_lvl1` and `add-components.test_inke_lvl1` to cover both
ref EC implementations.  The curve argument must already be normalized to
affine Montgomery form: pass a curve with `C = 1`, so `AC->A` is the affine
coefficient `A/C` from the projective `(A:C)` model.  Do not pass an
unnormalized projective numerator as `AC->A`.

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
5. Confirm `ADDComponents` matches `jac_to_xz_add_components()` for each
   elliptic component using normalized affine curve parameters, and that the
   assembled `U`, `V` vectors match Algorithm 8.40.
6. Confirm the final `gluing_eval_2x` output matches `gluing_eval_basis()` for
   stack entries.
7. Confirm the special evaluator output matches `theta_chain_eval_special_case()`
   for protocol evaluation points of the form `(R1, 0)` or `(0, R2)`.

Only after these boundary checks pass should the optimized gluing step be wired
into the full `theta_chain_comput_strategy()` replacement.
