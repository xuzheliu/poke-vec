# Gluing Step Plan

Updated: 2026-05-21

This note records the planned optimized gluing step for the HD `(2,2)` chain.
Unlike the SQIsign specification presentation, this plan does not treat gluing
as one monolithic codomain routine plus one monolithic evaluation routine.  The
goal is to expose the substeps that are useful for AVX-512IFMA scheduling:

1. build the initial torsion and stack points with the existing strategy,
2. compute the theta change-of-basis matrix,
3. convert the 8-torsion kernel points with `ProductToTheta`,
4. compute only the low-latency first codomain data, calling
   `ProductToTheta2x` inside the codomain primitive before the suffix,
5. lift or recover the general points needed by evaluation,
6. run `ADDComponents`,
7. finish `GluingEval` with a 2x or 4x theta schedule.

The scalar reference implementation remains `src/hd/ref/hdx/theta_isogenies.c`.
The optimized path must preserve the same strategy indices and the same stack
semantics as `theta_chain_comput_strategy()`.

## Notation Policy

Use the SQIsign gluing names for mathematical objects.  The chain-level kernel
generators are `P, Q`; the 8-torsion lifts passed to `GluingCodomain` are
`T1''`, `T2''`; their doubles are `T1'`, `T2'`; `N` is the change-of-basis
matrix; `D = (alpha : beta : gamma : 0)` is the dual isogeneous theta-null
point; `I = (alpha^-1 : beta^-1 : gamma^-1 : 0)` is the inverse dual
theta-null multiplier; `0A` is the gluing codomain theta-null point; and `J` is
the gluing helper consumed by `GluingEval`.  Local names such as `K1_8`,
`K2_8`, `codomain`, `precomputation`, and `J'` are implementation aliases or
projectively equivalent storage choices, not a separate vector-side notation.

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

## Reference Algorithm Principle

SQIsign Round 2 presents gluing as `ThetaChangeOfBasis`, `ProductToTheta`,
`GluingCodomain`, `GluingEval`, and `GluingEvalSpecial`.  In that presentation,
`GluingCodomain(T1'', T2'')` first doubles the 8-torsion lifts to get
`T1' = [2]T1''` and `T2' = [2]T2''`, builds the change-of-basis matrix
`N = ThetaChangeOfBasis(T1', T2')`, then maps both original 8-torsion lifts into
theta coordinates:

```text
P1 = ProductToTheta(T1'', N)
P2 = ProductToTheta(T2'', N)
```

Writing `H(S(P1)) = (X1, Y1, Z1, 0)` and
`H(S(P2)) = (X2, Y2, Z2, 0)`, SQIsign `GluingCodomain` forms:

```text
alpha     = X1 * X2
beta      = Y1 * X2
gamma     = X1 * Z2
alpha_inv = Y1 * Z2
beta_inv  = gamma
gamma_inv = beta

D    = (alpha, beta, gamma, 0)
I    = (alpha_inv, beta_inv, gamma_inv, 0)
0A   = H(D)
```

The scalar reference in `src/hd/ref/hdx/theta_isogenies.c` implements the same
mathematical boundary, but it keeps older local names.  `base_change()` is the
reference `ProductToTheta` equivalent, `gluing_comput()` builds the matrix and
then calls `base_change()` on `K1_8` and `K2_8` (ref aliases for `T1''` and
`T2''`), `to_squared_theta()` implements `H(S(...))`, and the reference
`codomain` plus `precomputation` fields are older storage aliases for `0A` and
`I`.  The optimized design keeps `ThetaChangeOfBasis` and `ProductToTheta2x`
as explicit primitive boundaries.  The low-latency codomain kernel calls
`gluing_product_to_theta_2x()` internally, then immediately consumes its packed
2x theta output in the codomain suffix.  This keeps the SQIsign conceptual
decomposition available for testing and reuses the same standalone primitive
for codomain and evaluation paths.  The `ProductToTheta2x` output already has
the exact register shape needed by the codomain suffix:

```text
t1 = [x1, y1, z1, w1 | x2, y2, z2, w2]
```

It should stay live in a `vfp2_t` register and flow directly into `S8`,
`H4x2`, and the final product vector.

## Scope

The gluing step is the first step of the `(2,2)` chain.  For the current POKE
call pattern, `theta_chain_comput_strategy(..., n, ..., strategies[2], 1)` gets
two independent chain-level kernel generators

```text
P = (P.P1, P.P2)
Q = (Q.P1, Q.P2)
```

of order `2^(n+2)`.  The existing strategy first constructs stack entries

```text
strat_pts[i].P = [2^level_sum_i] P
strat_pts[i].Q = [2^level_sum_i] Q
```

where `level_sum_i` is accumulated from the stored strategy.  The last stack
entry used by gluing has `level_sum = n - 1`, hence

```text
T1'' = [2^(n-1)] P
T2'' = [2^(n-1)] Q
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
`[2^level](P - Q)`, which defeats part of the x-only stack benefit.

The natural 4-way grouping for the initial elliptic work is by curve parameter:

```text
lane0 = P.P1 on E1
lane1 = Q.P1 on E1
lane2 = P.P2 on E2
lane3 = Q.P2 on E2
```

This matches a 4x elliptic `xDBLADD` layout where lanes 0 and 1 share `E1`, and
lanes 2 and 3 share `E2`.

Status: the x-only stack/recovery primitive is complete enough for the gluing
plan. Reuse the existing `xMULv3_4x2x1x1w` style of storing the x-only result
and adjacent successor, then recover Jacobian stack entries with
`lift_point_from_y_and_next_4x2x1w`. The remaining work here is integration:
organize the gluing stack wrapper around those existing EC kernels and preserve
the scalar strategy schedule.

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

The optimized `gluing_changeofbasis_1x8x1x1w` implementation should keep the arithmetic in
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

Current limitation / TODO: this is one change-of-basis instance scheduled
across eight `fp2_*_8x1x1w` lanes.  It is not a batch of four or eight
independent change-of-basis matrices.  Performance expectations and benchmark
labels should therefore use the `1x8x1x1w` name: the vector win can only come
from independent `fp2` products inside this single matrix build.

The scalar reference builds four 2-by-2 matrices from the doubled kernel
components.  Write the four component records as:

```text
i in {11, 12, 21, 22}
K_i = (x_i : z_i)
[2]K_i = (u_i : w_i)

den_i = z_i
det_i = x_i*w_i - u_i*z_i
```

The optimized entry point accepts the original 8-torsion product points and
keeps the doubled setup in RADIX-52 vector form.  It packs the four elliptic
components into one `4x2x1w` register group, then calls `xDBL_4x2x1x1w` twice:

```text
K_i''      --xDBL_4x--> K_i = (x_i : z_i)
K_i        --xDBL_4x--> [2]K_i = (u_i : w_i)
```

The first vector doubling provides the 4-torsion components used by
`ThetaChangeOfBasis`; the second provides the 2-torsion components needed by
the local action-by-translation matrices.  The denominator/numerator DAG below
then consumes `x_i, z_i, u_i, w_i` in the existing `fp2_*_8x1x1w` schedule.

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

Current limitation / TODO: the batch-inversion island still contains one full
scalar `fp_inv` addition chain.  That makes it a serial latency anchor even
though all eight denominators are real and no dummy inverse lane is needed.
The fixed eight-input product tree should be treated as the first latency
cleanup inside this scalar island; replacing the `fp_inv` chain itself is a
separate backend-level task.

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

Current limitation / TODO: the current implementation keeps the matrix
composition vectorized, but the first output row is not yet the tight schedule
recorded above.  It uses three `M8` product groups for clarity while the design
target is two `M8` groups with four product-free lanes.  After correctness is
stable, compress this first-row schedule before looking for smaller
instruction-level cleanups.

Current benchmark limitation / TODO: the current microbenchmark enters from ref
scalar `fp2_t`, converts to RADIX-52, extracts/stores denominator lanes at the
inverse boundary, and finally packs the matrix for `ProductToTheta4x`.  The ref
fragment stays in scalar layout.  For a fairer end-to-end gluing benchmark,
move the RADIX-52 vector input boundary up to the action/gluing caller and keep
the matrix in packed form for the following `ProductToTheta`/`GluingEval`
steps.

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

The standalone `gluing_product_to_theta_2x()` interface is the shared primitive
for the codomain, evaluator, oracle, and microbenchmark paths.  The optimized
first-codomain kernel calls it directly, then keeps the remaining codomain
suffix visible as an AVXSIKE-style kernel island with explicit temporaries and
lane comments:

```text
gluing_product_to_theta_2x(&t1, P, N)
t1.c = [x1, y1, z1, w1 | x2, y2, z2, w2]       // ProductToTheta2x output
fp2_sqr_8x1x1w + H4x2 + fp2_mul_8x1x1w         // codomain suffix
```

Do not hide these broadcasts, blends, and additions behind new short helpers.
If the same transform is needed outside this fused kernel, use the existing
standalone helper at that outer boundary.

A 4x `ProductToTheta` interface should not force the implementation onto the
`fp2_*_4x2x1w` field family.  Four output theta points contain sixteen `fp2`
coordinates, so the natural `vfp2_t` implementation is two 8-lane register
groups matching the raw `vfp2_t out[HD_THETA_POINT_4X_WORDS]` view:

```text
xy = x0 | y0 | x1 | y1 | x2 | y2 | x3 | y3
zt = z0 | t0 | z1 | t1 | z2 | t2 | z3 | t3
```

The product-coordinate stage uses two `fp2_mul_8x1x1w` calls:

```text
Axy = a0 | a0 | a1 | a1 | a2 | a2 | a3 | a3
Bxy = c0 | d0 | c1 | d1 | c2 | d2 | c3 | d3
Azt = b0 | b0 | b1 | b1 | b2 | b2 | b3 | b3
Bzt = c0 | d0 | c1 | d1 | c2 | d2 | c3 | d3

Axy * Bxy = x0 | y0 | x1 | y1 | x2 | y2 | x3 | y3
Azt * Bzt = z0 | t0 | z1 | t1 | z2 | t2 | z3 | t3
```

The matrix step keeps two accumulators, one for output rows 0/1 and one for
rows 2/3.  For each input coordinate, duplicate it across the corresponding
output-coordinate pair and multiply by row-pair coefficient vectors:

```text
coord_x = x0 | x0 | x1 | x1 | x2 | x2 | x3 | x3
Nxy_x   = N00 | N10 | N00 | N10 | N00 | N10 | N00 | N10
Nzt_x   = N20 | N30 | N20 | N30 | N20 | N30 | N20 | N30

xy_acc += coord_x * Nxy_x
zt_acc += coord_x * Nzt_x
```

Repeat the same pattern for `y`, `z`, and `t`.  For a dense `N`, the 4x
count is:

```text
product coordinates:      2 M8 + 0 S8
change-of-basis matrix:   8 M8 + 0 S8
total:                   10 M8 + 0 S8
```

This is the dense lower bound for four points: four scalar calls are 80 useful
`fp2` multiplications and each `M8` covers eight `fp2` lanes.  The matrix
accumulation additionally needs three vector additions for `xy` and three for
`zt`.  The implementation should follow the AVXSIKE-style kernel-island rule:
keep the `VPERMV` broadcasts and the column multiply/add schedule visible in
`gluing_product_to_theta_4x()` rather than hiding them behind tiny one-off
helpers.

The `fp8_52` `4x2x1w` family remains useful for separate A/B experiments, but
it uses a different real/imag interleaved layout.  Do not conflate it with the
`vfp2_t` two-register `xy`/`zt` layout used by `ProductToTheta4x`.

This step is part of gluing setup, not part of the generic
`theta_isogeny_eval` phase.

## Codomain

The codomain substep should be recorded and implemented as a low-latency 1x
operation, even when its internal field work uses vector lanes.  The reason is
that there is only one first gluing codomain in a chain; batching multiple
independent chains is not the immediate target.

The mathematical codomain input is:

```text
P1 = ProductToTheta(T1'', N)
P2 = ProductToTheta(T2'', N)
```

The optimized function input should instead be the two packed product points
and the packed change-of-basis matrix:

```text
input product operands for T1'', T2''
input N
```

`ProductToTheta2x` is called inside the codomain kernel body.  Its output is the
existing 2x theta packing:

```text
t1 = P12 = [x1, y1, z1, w1 | x2, y2, z2, w2]
```

Because `ProductToTheta2x` already produces the exact coordinate order required
by the codomain suffix, the kernel should continue from `t1.c` without scalar
extraction or repacking.  The suffix is exactly one square vector plus one
multiply vector, with the Hadamard implemented by explicit lane arithmetic:

```text
t2 = S8(t1)                 // 1 S8
t3 = H4x2(t2)               // lane add/sub/permute only
t3 = [X1, Y1, Z1, 0 | X2, Y2, Z2, 0]
```

Here `H4x2` means two independent 4-point theta Hadamards over the lower and
upper halves.  In AVXSIKE style this should be visible inline as the
`VPERMV`/add/sub/blend schedule, not hidden behind a one-use helper:

```text
lower half: H(x1^2, y1^2, z1^2, w1^2)
upper half: H(x2^2, y2^2, z2^2, w2^2)
```

The projective `J` output should use the reduced representative

```text
J' = (X1*Z2 : X1*Z2 : Z1*X2 : Z1*X2)
```

instead of the SQIsign text's equivalent representative

```text
J = (X1*Y1*Z2 : X1*Y1*Z2 : Z1*Y1*X2 : Z1*Y1*X2).
```

This removes the common projective factor `Y1`.  The general evaluator only
uses `J` projectively, so `J'` is the preferred stored form for the optimized
path.

Build the final products with one `fp2_mul_8x1x1w` from the live Hadamard
register:

```text
A = [X1, Y1, X1, Z1 | Y1, X1, Y1, 0]
B = [X2, X2, Z2, X2 | Z2, Z2, X2, 0]
t4 = pack/permutation of t3 for A
t5 = pack/permutation of t3 for B
L  = M8(t4, t5)             // 1 M8

L = [
    alpha,   beta,   gamma,   eta |
    alpha_inv, gamma,  beta,    0
]

alpha   = X1 * X2
beta    = Y1 * X2
gamma   = X1 * Z2
eta     = Z1 * X2
alpha_inv = Y1 * Z2
```

Thus the codomain suffix after the `ProductToTheta2x` helper output is:

```text
suffix cost: 1 S8 + 1 M8
```

The full codomain kernel still pays the dense `ProductToTheta2x` cost to
construct `t1`; the optimization point here is that the following codomain work
needs no extra matrix call, no scalar extraction, and no intermediate
repacking boundary.

The required logical outputs can then be aliases or extracts from `L`:

```text
D    = [alpha, beta, gamma, 0]
I    = [alpha_inv, gamma, beta, 0]
J'   = [gamma, gamma, eta, eta]
```

The optimized implementation should keep the result in `L` as long as possible.
Input packing and output packaging belong to the caller/wrapper boundary, not
inside the low-latency codomain arithmetic kernel.  The function body should
look like the current AVXSIKE-derived kernels: explicit `t1..t5` temporaries,
layout comments above the function, and operation-by-operation comments beside
each multiply, square, permute, blend, and add/sub group.

The codomain output should include the first theta-null point and the exact
evaluation data consumed by the selected gluing evaluator:

```text
gluing_codomain_t:
    dual theta-null D = (alpha, beta, gamma, 0)
    inverse dual theta-null I = (alpha^-1, beta^-1, gamma^-1, 0)
    theta null 0A = H(D)
    J' = (gamma, gamma, eta, eta)
         reduced projective dual theta point used by GluingEval
    change-of-basis matrix N
    zero-coordinate convention / permutation metadata
```

This matches SQIsign `GluingCodomain` up to the projective replacement of `J`
by `J'`.  The general `GluingEval` path consumes `J'` and `N`.  The
one-zero-coordinate special evaluator consumes `I` and `N`.  The current scalar
reference stores `I` in an older `precomputation` field; in the SQIsign-style
design that field should be treated as an implementation alias, not as a
separate mathematical output.

Package the wrapper directly from the low-latency `L` register:

```text
L lanes = [alpha, beta, gamma, eta | alpha_inv, gamma, beta, 0]

D  = [L0, L1, L2, 0]      = [alpha, beta, gamma, 0]
I  = [L4, L5, L6, L7]     = [alpha_inv, gamma, beta, 0]
J' = [L2, L2, L3, L3]     = [gamma, gamma, eta, eta]
0A = H(D)
N  = copied or referenced from the change-of-basis object used by ProductToTheta
zero metadata = fixed `zero_idx = 3` for the SQIsign/opt convention, plus an
                identity permutation marker
```

If a future caller wants to accept scalar-reference frames where
`zero_idx != 3`, the wrapper boundary is the right place to apply the coordinate
permutation before packaging `D`, `I`, and `J'`. The low-latency arithmetic
kernel should stay in the fixed-last-coordinate-zero convention.

In C-level terms, keep `gluing_codomain_lowlat_1x8x1x1w()` as the fused arithmetic
kernel returning `L`; add a thin packaging helper above it, for example:

```text
gluing_codomain_package_1x(...):
    gluing_codomain_lowlat_1x8x1x1w(&L, packed_T, N)
    extract D from lanes 0,1,2 and an explicit zero lane
    extract I from lanes 4,5,6,7
    build J' from lanes 2,2,3,3
    compute 0A = H(D)
    store or alias N
    store zero_idx = 3 and permutation = identity
```

### Scalar Oracle Index For `gluing_codomain_1x`

Use these scalar reference slices only as correctness oracles for a future
`gluing_codomain_1x` implementation.  They are not the optimized schedule.

```text
ProductToTheta oracle:
    src/hd/ref/hdx/theta_isogenies.c:108-162
    base_change(out, phi, T)

ProductToTheta call sites for the first gluing codomain:
    src/hd/ref/hdx/theta_isogenies.c:395-397
    out->T1_8 = base_change(K1_8, N)   // ProductToTheta(T1'', N)
    out->T2_8 = base_change(K2_8, N)   // ProductToTheta(T2'', N)

H(S(.)) oracle:
    src/hd/ref/hdx/theta_structure.h:55-63
    to_squared_theta(out, in)

Scalar gluing codomain trace cut:
    src/hd/ref/hdx/theta_isogenies.c:399-468
    starts after out->T1_8/out->T2_8 are available
    ends after hadamard(&out->codomain, &out->codomain)
```

For a direct comparison, instrument or reproduce the trace cut after
`ProductToTheta2x` has produced the two theta points:

```text
TT1 = H(S(out->T1_8))
TT2 = H(S(out->T2_8))
zero_idx = index of the zero coordinate in TT1
assert TT2[zero_idx] is also zero

a = TT2[1 ^ zero_idx]
b = TT1[2 ^ zero_idx]
c = TT2[3 ^ zero_idx]
d = TT1[3 ^ zero_idx]

pre-hadamard scalar codomain:
    C[0 ^ zero_idx] = 0
    C[1 ^ zero_idx] = a / c
    C[2 ^ zero_idx] = b / d
    C[3 ^ zero_idx] = 1

scalar alias for I:
    I[0 ^ zero_idx] = 0
    I[1 ^ zero_idx] = c / a
    I[2 ^ zero_idx] = d / b
    I[3 ^ zero_idx] = 1

scalar theta null:
    out->codomain = H(C)
```

`gluing_codomain_1x` should compare its first theta-null output `0A` against
`out->codomain`, accounting for the same `zero_idx` permutation and any common
projective scale.  If the optimized routine exposes `I`, compare it against the
scalar `precomputation` alias in this convention, not against an unpermuted
SQIsign presentation.  If it exposes `J'`, derive
`J' = (gamma, gamma, eta, eta)` from the same post-`H(S(.))` trace; the current
scalar `theta_gluing_t` does not store a separate `J'` field.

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

The concrete stack-recovery kernel is now
`lift_point_from_y_and_next_4x2x1w()`, matching the `fp8_52 / 4x2x1w` layout used
by `xMULv3_4x2x1x1w`.  The benchmark record in
`performance.md` measures four scalar recoveries against one
4x vector recovery on the same `E0` fixture.  With already-packed stack inputs,
the vector core takes about `7802-7828` cycles for four recoveries versus
`30261-31236` cycles for four scalar calls, i.e. `3.87x-4.00x`.  If each call
temporarily packs four separated `fp2_52t` values and unpacks the result, the
wrapper takes `11428-12431` cycles, i.e. `2.51x-2.65x`.

Conclusion: if the gluing stack directly keeps the `fp8_52 / 4x2x1w` form,
y-recovery is approximately a 4x win.  If every recovery starts from four
separated `fp2_52t` values, pack/unpack data movement eats a large part of the
gain, but it remains clearly faster than four scalar recoveries.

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

The packed 4-way kernel interface is:

```text
jac_addcomponents_4x2x1w(U, V, W, PX, PY, PZ, QX, QY, QZ, A)
```

Inputs `PX/PY/PZ` and `QX/QY/QZ` are the four Jacobian component pairs
`P_i = (X_i:Y_i:Z_i)` and `Q_i = (X'_i:Y'_i:Z'_i)` packed as `fp8_52`
`4x2x1w`, with lanes `7..0 = < lane0.im | lane0.re | ... | lane3.im | lane3.re >`.
Input `A` is the normalized affine Montgomery coefficient for each lane.
Outputs `U`, `V`, and `W` are the lane-wise `add_components_t` fields satisfying
`P_i + Q_i = (U_i - V_i : W_i)` and `P_i - Q_i = (U_i + V_i : W_i)`.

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
`precomputation` alias for `I` to fill the missing coordinate.  The optimized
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
    multiply the first two coordinates by J'.z = eta
        and the last two by J'.x = gamma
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

### 2x General-Point Rewrite

For a general product point `P = (P1, P2)` and fixed gluing helper
`T1'' = (T1, T2)`, `ADDComponents(Pi, Ti, Ei)` returns `(ui, vi, wi)` such that
the x-only coordinates of `Pi + Ti` and `Pi - Ti` are:

```text
Pi + Ti = (ui - vi : wi)
Pi - Ti = (ui + vi : wi)
```

The product-theta inputs to `N` are:

```text
U = (u1*u2 + v1*v2, u1*w2, w1*u2, w1*w2)
V = (v1*u2 + u1*v2, v1*w2, w1*v2, 0)
```

The second coordinate uses `w2`, not `w1`: the first elliptic theta numerator is
paired with the second curve denominator, while the third coordinate uses the
first curve denominator with the second curve numerator. This is the same
product-coordinate convention used by the SQIsign source implementation.

The scalar middle block is:

```text
A = N * U
B = N * V
D = S(A) - S(B)
```

with `S(X) = X * X` coordinate-wise. The 2x vector path should use the exact
difference-of-squares identity:

```text
S(A) - S(B) = (A + B) * (A - B)
            = N*(U + V) * N*(U - V)

Up = N * (U + V)
Um = N * (U - V)
D  = Up * Um
```

This introduces no extra scale factor beyond the normal projective theta scale.
It avoids materializing and squaring both `N*U` and `N*V`.

For two evaluated points, the packed `U+V` product input is:

```text
PlusLeft =
[
  u1^0+v1^0, u1^0+v1^0, w1^0,      w1^0      |
  u1^1+v1^1, u1^1+v1^1, w1^1,      w1^1
]

PlusRight =
[
  u2^0+v2^0, w2^0,      u2^0+v2^0, w2^0      |
  u2^1+v2^1, w2^1,      u2^1+v2^1, w2^1
]
```

and the packed `U-V` product input is:

```text
MinusLeft =
[
  u1^0-v1^0, u1^0-v1^0, w1^0,      w1^0      |
  u1^1-v1^1, u1^1-v1^1, w1^1,      w1^1
]

MinusRight =
[
  u2^0-v2^0, w2^0,      u2^0-v2^0, w2^0      |
  u2^1-v2^1, w2^1,      u2^1-v2^1, w2^1
]
```

After applying `N` independently to both four-coordinate halves:

```text
Up8 = [ Up0^0, Up1^0, Up2^0, Up3^0 | Up0^1, Up1^1, Up2^1, Up3^1 ]
Um8 = [ Um0^0, Um1^0, Um2^0, Um3^0 | Um0^1, Um1^1, Um2^1, Um3^1 ]
D8  = Up8 * Um8
```

The remaining recovery is unchanged:

```text
T8   = H4x2(D8)
T8   = T8 * [eta, eta, gamma, gamma | eta, eta, gamma, gamma]
out8 = H4x2(T8)
```

Here `H4x2` means applying the theta Hadamard independently to the lower and
upper four-coordinate halves; it is not an eight-lane Hadamard. The multiplier
is the local reduced `J' = (gamma, gamma, eta, eta)` convention, so the first two
coordinates are multiplied by `eta` and the last two by `gamma`.

Implementation checks:

1. Keep `N` block-wise: the same 4-by-4 matrix is applied independently to point
   0 and point 1, with no cross-talk across the `point0 | point1` boundary.
2. Keep both Hadamards block-wise as `H4x2`.
3. Map logical lanes to the local physical vector ABI explicitly. Existing
   `_SET(...)` helpers map arguments to physical channels `7..0`.
4. Compare scalar and vector results as projective theta points after converting
   field representations to a common canonical form. Do not compare RADIX-52
   vector limbs directly with scalar RADIX-64 limbs.
5. Keep the rewrite branch-free with respect to secret data.

Do not force all gluing code into the generic `theta_generic_eval_2x/4x/8x`
shape.  `GluingEval` has extra `ADDComponents`, cross-curve products, `N`
multiplication, and `J'` multiplication work before it reaches a generic-looking
Hadamard expression.

## Suggested Kernel Boundaries

The planned boundaries are:

```text
gluing_strategy_stack_xonly_4x(...)
    completed primitive boundary: reuse xMULv3_4x2x1x1w-style x-only entries,
    adjacent successors, and lift_point_from_y_and_next_4x2x1w recovery

gluing_changeofbasis_1x8x1x1w(...)
    computes N from T1', T2'

gluing_product_to_theta_2x(...)
    shared ProductToTheta2x primitive for codomain, evaluator, oracle, and benchmarks

gluing_codomain_lowlat_1x(...)
    calls ProductToTheta2x internally, then computes the first gluing codomain,
    J' data, and I with a 1S8+1M8 codomain suffix
    packaging wrapper still needed: extract D, I, J', 0A, N, and zero metadata

gluing_lift_or_recover_stack_2x_or_4x(...)
    completed primitive boundary for stack recovery
    current concrete EC kernel: lift_point_from_y_and_next_4x2x1w(...)

gluing_lift_basis_2x_or_4x(...)
    lifts protocol evaluation bases for the general ADDComponents path

gluing_eval_special_2x_or_4x(...)
    handles protocol points of the form (R1, 0) or (0, R2) using I and N

gluing_addcomponents_4x_or_8x(...)
    produces elliptic u/v/w component data

gluing_eval_2x_or_4x(...)
    builds U/V, applies N, squares, applies J', and finishes theta transforms
```

## Validation Plan

Use the scalar reference as the oracle at each boundary:

1. Confirmed primitive direction: the x-only strategy stack uses the existing
   `xMULv3_4x2x1x1w` pattern plus `lift_point_from_y_and_next_4x2x1w`; the
   full wrapper should still compare against scalar `double_couple_jac_point_iter()`
   after canonical x/z conversion when it is wired into the chain.
2. Confirm y-recovery or parallel `lift_basis` produces Jacobian points whose
   x/z coordinates match the stack entries and whose signs are compatible with
   the original basis relation.
3. Confirm `ThetaChangeOfBasis` plus `ProductToTheta` matches the scalar
   `gluing_comput()` theta kernel points up to the documented coordinate frame,
   using the standalone helper or a trace cut in the fused kernel.
4. Confirm `gluing_codomain_lowlat_1x()` consumes the internal
   `ProductToTheta2x` output in the expected register order, then matches SQIsign
   `GluingCodomain` and the scalar gluing codomain while accounting for any
   zero-coordinate permutation and the projectively equivalent
   `J' = (gamma, gamma, eta, eta)` storage.
5. Confirm `ADDComponents` matches `jac_to_xz_add_components()` for each
   elliptic component using normalized affine curve parameters, and that the
   assembled `U`, `V` vectors match `GluingEval`.
6. Confirm the final `gluing_eval_2x` output matches `gluing_eval_basis()` for
   stack entries.
7. Confirm the special evaluator output matches `theta_chain_eval_special_case()`
   for protocol evaluation points of the form `(R1, 0)` or `(0, R2)`.

Only after these boundary checks pass should the optimized gluing step be wired
into the full `theta_chain_comput_strategy()` replacement.
