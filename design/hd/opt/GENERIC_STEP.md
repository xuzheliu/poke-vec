# Generic step notes

Updated: 2026-05-16

This note records the intended optimized boundaries for generic HD `(2,2)`
theta-chain steps. It separates the standard SQIsign/DMPR algorithmic path from
the current scalar reference path in `src/hd/ref`.  Mathematical names follow
the SQIsign specification: `0A` and `0B` are theta-null points, `consts` means
`ThetaPrecomp(0A)`, `I = (alpha^-1 : beta^-1 : gamma^-1 : delta^-1)` is the
inverse dual theta-null multiplier consumed by `GenericEval`, and
`T1''`, `T2''` are 8-torsion lifts above the kernel.  Ref fields such as
`A->null_point`, `A->precomputation`, `out->codomain`, and
`out->precomputation` are implementation aliases for these objects.

Current scope:

- `ThetaPrecomp(0A)` / `theta_precomputation`
- `ThetaDBL`
- `GenericEval`
- `GenericCodomainWith8Torsion(T1'', T2'')` / `theta_isogeny_comput`

Future additions should record the same standard-to-reference mapping for
`GenericCodomainWith4Torsion`, `GenericCodomain`, and the remaining
`0B`/`I` aliases used by `theta_isogeny_comput*`.

## ThetaDBL

### Standard path

SQIsign Section 8.5 computes theta doubling from a theta point
`P = (x, y, z, w)` and theta-null point `0A = (a, b, c, d)`.

The theta structure precomputation records eight products:

```text
c1 = a * b * c
c2 = a * b * d
c3 = a * c * d
c4 = b * c * d

(A, B, C, D) = H(S(0A))

c5 = A * B * C
c6 = A * B * D
c7 = A * C * D
c8 = B * C * D
```

The doubling itself is:

```text
U = H(S(P))
V = S(U)
V = (c8 * V0, c7 * V1, c6 * V2, c5 * V3)
W = H(V)
out = (c4 * W0, c3 * W1, c2 * W2, c1 * W3)
```

This is the direct `S -> H -> S -> multiply dual constants -> H -> multiply
theta-null constants` shape from the SQIsign `ThetaDBL` table.

### `ThetaPrecomp` / `theta_precomputation`

SQIsign Algorithm 8.28 names this precomputation `ThetaPrecomp(0A)`.
It is a per-theta-structure arithmetic precomputation, not a per-point
operation. `Isogeny22Chain` computes it after the gluing codomain has produced
the first theta-null point `0A`, and again after each generic codomain update
`0B` before more `ThetaDBL` calls on the new theta structure.

DMPR uses the same boundary: precompute constants once for the current
theta-null point, then reuse them for every doubling on that theta structure.
Their implementation discussion distinguishes a normalized path, which can
precompute fewer field elements with an inversion, from a projective path,
which precomputes eight product constants and avoids that inversion. The active
code in this project follows the projective eight-product shape. The older
commented ratio code in `theta_structure.c` is not part of the current
doubling path.

In the current scalar implementation:

```text
theta_precomputation(A):
    (X, Y, Z, T) = to_squared_theta(A->null_point)  // H(S(0A))

    A->XYZ0 = X * Y * Z
    A->XYT0 = X * Y * T
    A->XZT0 = X * Z * T
    A->YZT0 = Y * Z * T

    A->xyz0 = x * y * z
    A->xyt0 = x * y * t
    A->xzt0 = x * z * t
    A->yzt0 = y * z * t

    A->precomputation = 1
```

Here `A->null_point` is the ref alias for `0A = (x, y, z, t)`, the reference
coordinate `t` is SQIsign's `w`, and uppercase fields are products in the dual
coordinates `H(S(0A))`. The resulting field mapping is exactly the `c1..c8`
mapping below.

`double_point()` lazily calls `theta_precomputation(A)` if the ref cache flag
`A->precomputation == 0`; chain code may also force the same setup immediately
after recovering `0B` by setting the codomain cache flag to zero and calling
`theta_precomputation(&codomain)`. After that, `double_iter()` only reuses the
cached `consts`.

For optimized code, keep precomputation as a producer of packed constants, not
as work hidden inside the doubling kernel. The existing `theta_dbl_2x()` test
boundary packs:

```text
dual_products = (YZT0, XZT0, XYT0, XYZ0)
null_products = (yzt0, xzt0, xyt0, xyz0)
```

That order is the order consumed by the first and second multiplication stages
of `theta_dbl_2x()`.

### Preferred 1x `vfp2_t` / `8x1x1w` precomputation sketch

Use this path for the first low-latency 1x theta precomputation based on the
existing `fp2_*_8x1x1w` operators. The register type is the project `vfp2_t`:

```text
T = [x0, x1, x2, x3 | x4, x5, x6, x7]

T.re[j] = [x0.re[j], x1.re[j], x2.re[j], x3.re[j],
           x4.re[j], x5.re[j], x6.re[j], x7.re[j]]

T.im[j] = [x0.im[j], x1.im[j], x2.im[j], x3.im[j],
           x4.im[j], x5.im[j], x6.im[j], x7.im[j]]
```

For a single theta-null point, start with:

```text
P4 = [a, b, c, d | empty]
```

The high half is not allowed to stay uninitialized; overwrite it while building
`X0`:

```text
X0 = [a, b, c, d | a + b, a - b, c + d, c - d]
```

Then use one 8-way square:

```text
Y0 = S8(X0)
   = [a^2, b^2, c^2, d^2 |
      (a + b)^2, (a - b)^2, (c + d)^2, (c - d)^2]
```

The low half gives the dual theta-null coordinates after a vectorized
Hadamard:

```text
U = H4([a^2, b^2, c^2, d^2])
  = [A, B, C, D]
```

The high half gives the low-coordinate pair products:

```text
ab4 = Y0[4] - Y0[5] = 4ab
cd4 = Y0[6] - Y0[7] = 4cd
```

Build the second square input entirely with vectorized lane movement and
`fp2_add_8x1x1w` / `fp2_sub_8x1x1w`-style operations:

```text
X1 = [A + B, A - B, C + D, C - D |
      A + B, A - B, C + D, C - D]
```

The high half of `X1` is duplicated for lane utilization and later permutation
convenience; the pair-product information is already available from either
half. Then:

```text
Y1 = S8(X1)

AB4 = Y1[0] - Y1[1] = 4AB
CD4 = Y1[2] - Y1[3] = 4CD
```

Construct the multiplication operands:

```text
Seed  = [cd4, cd4, ab4, ab4, CD4, CD4, AB4, AB4]
Third = [b,   a,   d,   c,   B,   A,   D,   C]
```

Use one 8-way multiplication:

```text
Out = M8(Seed, Third)
    = [4bcd, 4acd, 4abd, 4abc,
       4BCD, 4ACD, 4ABD, 4ABC]
```

Correctness check:

```text
(a + b)^2 - (a - b)^2 = 4ab
(c + d)^2 - (c - d)^2 = 4cd
(A + B)^2 - (A - B)^2 = 4AB
(C + D)^2 - (C - D)^2 = 4CD
```

Therefore:

```text
Out[0..3] = [4*yzt0, 4*xzt0, 4*xyt0, 4*xyz0]
Out[4..7] = [4*YZT0, 4*XZT0, 4*XYT0, 4*XYZ0]
```

The order is correct for theta doubling: low half is the scaled
`null_products`, high half is the scaled `dual_products`. If this is connected
to the current `theta_dbl_2x()` ABI, split or permute `Out` into the existing
separate `null_products` and `dual_products` fields. A dedicated 1x kernel can
instead consume this packed `Out` directly.

As with the difference-of-squares `4x2x1w` alternative below, both product
groups are scaled by `4`. If both groups are fed directly into `ThetaDBL`, the
output theta point is globally scaled by `16` compared with the current scalar
`double_point()` output. This is projectively equivalent, but exact coordinate
tests need a projective comparison, an explicit scale removal, or an inverse
scale folded into one precomputation group.

All linear layers in this sketch are vector layers: `H4`, low/high-half
differences, `Seed`, and `Third` construction should be implemented with
permutation, blend, and 8-lane fp2 add/sub operations. Do not unpack to scalar
`fp2_t` values for the middle linear work.

### Unscaled 1x `4x2x1w` direct-product precomputation (`3m1s`)

This is the current design implemented by
`theta_precomp_1x4x2x1w_3m1s()`.  It is the chain-side default recorded in
`chain.md`: the wrapper packs the live theta-null point to `V(a,b,c,d)`, calls
this precomputation, then duplicates the four output products into the
raw `dual_products` and `null_products` `vfp2_t` inputs consumed by
`theta_dbl_2x()`.

The route is "direct product" because it obtains `cd`, `ab`, `CD`, and `AB`
with one `M4` instead of using difference-of-squares side paths.  The returned
products are unscaled; any common projective factor is left to later theta
coordinates rather than inserted at this precomputation boundary.

Use the logical `4x2x1w` packing:

```text
P = V(a, b, c, d)
S4(X) = fp2_sqr_4x2x1w(X)
M4(X, Y) = fp2_mul_4x2x1w(X, Y)
```

First compute the dual theta-null coordinates:

```text
R0:
    Q = S4(P)
      = V(a^2, b^2, c^2, d^2)

H0:
    U = H4(Q)
      = V(A, B, C, D)
```

Then compute the pair products directly with one 4-way multiplication:

```text
R1:
    Seed = M4(
        V(c, a, C, A),
        V(d, b, D, B)
    )
         = V(cd, ab, CD, AB)
```

Use the low half of `Seed` to build the theta-null products:

```text
R2:
    pre.lo = M4(
        V(cd, cd, ab, ab),
        V(b,  a,  d,  c)
    )
           = V(bcd, acd, abd, abc)
```

Use the high half of `Seed` to build the dual products:

```text
R3:
    pre.hi = M4(
        V(CD, CD, AB, AB),
        V(B,  A,  D,  C)
    )
           = V(BCD, ACD, ABD, ABC)
```

The result maps exactly to the reference fields:

```text
pre.lo = V(yzt0, xzt0, xyt0, xyz0)
pre.hi = V(YZT0, XZT0, XYT0, XYZ0)
```

Correctness check:

```text
Seed[0] = c*d = cd
Seed[1] = a*b = ab
Seed[2] = C*D = CD
Seed[3] = A*B = AB

pre.lo = (cd*b, cd*a, ab*d, ab*c)
       = (bcd, acd, abd, abc)

pre.hi = (CD*B, CD*A, AB*D, AB*C)
       = (BCD, ACD, ABD, ABC)
```

All `Seed`, `pre.lo`, and `pre.hi` operand construction should stay in the
packed `fp8_52` representation using lane permutation and blend operations.
The only multiplication kernels needed after `H4` are three
`fp2_mul_4x2x1w` calls.  Tests should compare this boundary against an
unscaled scalar oracle, or compare later theta outputs projectively.

### Scaled 1x `4x2x1w` difference-of-squares precomputation (`2s2m`)

This is the current design implemented by `theta_precomp_1x4x2x1w()`, which the
benchmark labels as `1x4x2x1w_2s2m`.  It produces the same scaled-by-4 semantic
output as the older packed precomputation paths, unlike the unscaled `3m1s`
direct-product path. It obtains `4ab`, `4cd`, `4AB`, and `4CD` through pair
sums/differences and squaring.

For a single theta structure, the low-latency vector path should pack the four
theta coordinates in one `fp8_52` value:

```text
V(x0, x1, x2, x3) =
    < x0.re : x0.im : x1.re : x1.im : x2.re : x2.im : x3.re : x3.im >

P = V(a, b, c, d)
```

This is the `fp8_52` `4x2x1w` family: real and imaginary parts of each `fp2`
coordinate remain adjacent. It is distinct from the existing `vfp2_t`
`8x1x1w` / `theta_point_2x52_t` path, which stores real and imaginary parts in
separate `fp8_52` registers.

The `V(...)` notation is logical. When mapping it to `_SET(...)` arguments or
physical channel numbers, follow the existing `4x2x1w` pack/unpack convention:
real parts live in even channels and imaginary parts live in odd channels.

Use the existing `4x2x1w` multiplication and squaring primitives as the
non-linear layer:

```text
S4(X) = fp2_sqr_4x2x1w(X)
M4(X, Y) = fp2_mul_4x2x1w(X, Y)
```

Use vectorized packed-register add/sub for every linear layer. In the current
field code this means `fp8_add_mod` / `fp8_sub_mod` over the whole `fp8_52`
register, or thin `fp2_add_4x2x1w` / `fp2_sub_4x2x1w` wrappers if the ABI is
made public. Do not extract lanes and call scalar `fp2_add` / `fp2_sub`.

Define two linear helpers:

```text
pair_pm4(V(x0, x1, x2, x3)) =
    V(x0 + x1, x0 - x1, x2 + x3, x2 - x3)

hadamard4(V(x0, x1, x2, x3)):
    T = pair_pm4(V(x0, x1, x2, x3))
      = V(t0, t1, t2, t3)
    return V(t0 + t2, t1 + t3, t0 - t2, t1 - t3)
```

Both helpers are lane permutations plus packed `ADD4` / `SUB4`. They should be
implemented with `VPERMV`/blend-style lane movement and vector field add/sub,
not scalar coordinate reconstruction.

The proposed precomputation schedule is:

```text
R0:
    Q = S4(P)
      = V(a^2, b^2, c^2, d^2)

H0:
    U = hadamard4(Q)
      = V(A, B, C, D)

Construct:
    Ppm = pair_pm4(P)
        = V(a + b, a - b, c + d, c - d)

R1:
    Ls = S4(Ppm)
       = V((a + b)^2, (a - b)^2, (c + d)^2, (c - d)^2)

    ab4 = Ls[0] - Ls[1] = 4ab
    cd4 = Ls[2] - Ls[3] = 4cd

Construct:
    Upm = pair_pm4(U)
        = V(A + B, A - B, C + D, C - D)

R2:
    Hs = S4(Upm)
       = V((A + B)^2, (A - B)^2, (C + D)^2, (C - D)^2)

    AB4 = Hs[0] - Hs[1] = 4AB
    CD4 = Hs[2] - Hs[3] = 4CD

R3:
    pre.lo = M4(
        V(cd4, cd4, ab4, ab4),
        V(b,   a,   d,   c)
    )
           = V(4bcd, 4acd, 4abd, 4abc)

R4:
    pre.hi = M4(
        V(CD4, CD4, AB4, AB4),
        V(B,   A,   D,   C)
    )
           = V(4BCD, 4ACD, 4ABD, 4ABC)
```

The names `ab4`, `cd4`, `AB4`, and `CD4` describe logical lane values. They
should remain inside packed registers. Build `V(cd4, cd4, ab4, ab4)`,
`V(CD4, CD4, AB4, AB4)`, `V(b, a, d, c)`, and `V(B, A, D, C)` with vector
permutation/replication/blend operations.

The product order matches the order consumed by the doubling kernel:

```text
pre.lo / null_products = V(yzt0, xzt0, xyt0, xyz0), scaled by 4
pre.hi / dual_products = V(YZT0, XZT0, XYT0, XYZ0), scaled by 4
```

Correctness check:

```text
(a + b)^2 - (a - b)^2 = 4ab
(c + d)^2 - (c - d)^2 = 4cd
(A + B)^2 - (A - B)^2 = 4AB
(C + D)^2 - (C - D)^2 = 4CD
```

Therefore `pre.lo` and `pre.hi` are the scalar reference products multiplied by
the same nonzero factor `4`. If both scaled groups are fed directly into
`ThetaDBL`, the final theta point is globally scaled by `16` relative to the
current scalar `double_point()` output. This is projectively equivalent in the
theta model, but it is not byte-for-byte equal to the scalar reference. A test
that uses the current exact `compare_theta()` helper must either compare
projectively, divide out the scale, or fold an inverse scale into one of the two
precomputation groups.

This schedule leaves the two square-product side paths mostly independent:
`R1/R3` can run from `P` and `Ppm`, while `R2/R4` waits for `H0` and `Upm`.
It is a useful comparison path for the scaled output contract, but the fused
chain currently uses the unscaled `3m1s` direct-product path because it consumes
the existing `V(a,b,c,d)` handoff directly and avoids building the two pair-sum
square inputs solely for precomputation.

### Scalar reference path

The current scalar implementation is:

```text
src/hd/ref/hdx/theta_structure.c: theta_precomputation
src/hd/ref/hdx/theta_structure.c: double_point
src/hd/ref/hdx/theta_structure.c: double_iter
src/hd/ref/hdx/theta_structure.h: to_squared_theta, hadamard
```

`to_squared_theta(out, in)` already computes `H(S(in))`. Therefore
`double_point()` implements the standard path as:

```text
to_squared_theta(out, P)       // U = H(S(P))
out = S(out)                   // V = S(U)
out *= (YZT0, XZT0, XYT0, XYZ0)
hadamard(out, out)
out *= (yzt0, xzt0, xyt0, xyz0)
```

The field names map to the standard constants as:

| Standard constant | Ref field | Meaning |
| --- | --- | --- |
| `c1` | `A->xyz0` | `a * b * c` |
| `c2` | `A->xyt0` | `a * b * d` |
| `c3` | `A->xzt0` | `a * c * d` |
| `c4` | `A->yzt0` | `b * c * d` |
| `c5` | `A->XYZ0` | `A * B * C` for `(A, B, C, D) = H(S(0A))` |
| `c6` | `A->XYT0` | `A * B * D` |
| `c7` | `A->XZT0` | `A * C * D` |
| `c8` | `A->YZT0` | `B * C * D` |

The reference coordinate name `t` is the same coordinate that SQIsign often
writes as `w`. The product order in `double_point()` is intentionally reversed
relative to the natural `c1..c8` listing because the SQIsign table multiplies
`S(H(S(P)))` by `(c8, c7, c6, c5)` before the final Hadamard transform, then by
`(c4, c3, c2, c1)` afterward.

### Optimized-kernel boundary

The first optimized theta-doubling kernel should preserve this scalar API
shape:

```text
theta_dbl_core(P, consts):
    U = H(S(P))
    V = S(U)
    V = V * consts.dual_products
    W = H(V)
    return W * consts.null_products
```

Use `double_point()` as the scalar oracle and `double_iter()` only as a chain
scheduling wrapper. The elliptic-product helpers in `src/hd/ref/hdx/hd.c`
(`double_couple_point*`, `double_couple_jac_point*`) are not `ThetaDBL`; they
only double points before or around the theta-model chain.

## GenericEval

### Standard path

The SQIsign and DMPR algorithmic path for a generic `(2,2)` isogeny evaluation
is independent of how the codomain was computed. Once the codomain phase has
produced the inverse dual theta-null point

```text
I = (alpha^-1, beta^-1, gamma^-1, delta^-1),
```

the point evaluation is:

```text
P = (x, y, z, w)
U = H(S(P))
V = U * I                  component-wise fp2 multiplication
out = H(V)
```

Here `S` is coordinate-wise squaring and `H` is the dimension-2 Hadamard
transform. The same `GenericEval(P, I)` formula applies after
`GenericCodomainWith8Torsion`, `GenericCodomainWith4Torsion`, and
`GenericCodomain`. The torsion information changes how `I` and the codomain
theta-null point are recovered; it does not change the evaluation formula once
`I` is available.

### Scalar reference path

The current scalar implementation is:

```text
src/hd/ref/hdx/theta_isogenies.c: theta_isogeny_eval
src/hd/ref/hdx/theta_structure.h: to_squared_theta, hadamard
```

`to_squared_theta(out, in)` already computes `H(S(in))`. Therefore the core
reference path is the same as the standard path:

```text
to_squared_theta(out, P)
out *= I                         // ref alias: phi->precomputation
hadamard(out, out)
```

The reference code packages `I`, the inverse-dual-theta-null factor, as
`phi->precomputation`. It may be projectively scaled compared with the
published specification notation, but it is the point-wise multiplier used by
evaluation.

The visible divergence from the standard boxed algorithm is the `bool1` /
`bool2` frame handling:

```c
if (phi->bool1) {
    hadamard(out, P);
    to_squared_theta(out, out);
} else {
    to_squared_theta(out, P);
}

out *= I;  // ref alias: phi->precomputation

if (phi->bool2) {
    hadamard(out, out);
}
```

Interpret these flags as theta-coordinate frame transitions, not as different
GenericEval formulas:

| Ref flags | Meaning | Formula shape |
| --- | --- | --- |
| `bool1 = 0`, `bool2 = 1` | Standard input and standard output frames. | `H(I * H(S(P)))` |
| `bool1 = 0`, `bool2 = 0` | Standard input, output left in the dual frame. | `I * H(S(P))` |
| `bool1 = 1`, `bool2 = 0` | Input is in the dual frame; apply `H` before the core path, output left in the dual frame. | `I * H(S(H(P)))` |

The current chain construction sets these flags while computing the individual
steps in `theta_chain_comput_strategy`:

```text
middle generic steps: theta_isogeny_comput(..., 0, 1)
late 8-torsion step:  theta_isogeny_comput(..., 0, 0)
last 8-torsion step:  theta_isogeny_comput(..., 1, 0)
no-eight-above tail:  theta_isogeny_comput4(..., 0, 0)
no-eight-above tail:  theta_isogeny_comput2(..., 1, 0)
```

The codomain routines differ because the available torsion information differs:

```text
8-torsion available:  theta_isogeny_comput
4-torsion available:  theta_isogeny_comput4
2-torsion/null only:  theta_isogeny_comput2
```

Those routines recover `I` and the codomain theta-null point `0B` with
different formulas. After that recovery, evaluation continues through the same
`theta_isogeny_eval` helper.

### Optimized-kernel boundary

The first optimized kernel should keep the standard formula as the core API:

```text
generic_eval_core(P, I) = H(I * H(S(P)))
```

Do not create separate vector kernels keyed by the order of the kernel lift.
That order belongs to codomain recovery, not to point evaluation.

If the reference flag behavior is still needed for chain scheduling, wrap the
core with explicit frame options:

```text
generic_eval_ref_frame(P, I, input_dual, output_dual):
    if input_dual:
        P = H(P)
    U = H(S(P))
    V = I * U
    if output_dual:
        return V
    return H(V)
```

For tests, compare the optimized core against the scalar reference in the
`bool1 = 0`, `bool2 = 1` case first. Then add frame-wrapper tests for the
`(0,0)` and `(1,0)` late-chain cases.

### Pure 8-way `GenericEval` design

The pure 8-way path uses a coordinate-major layout:

```text
vfp2_t P[THETA_COORDS]:
    x = x0 | x1 | x2 | x3 | x4 | x5 | x6 | x7
    y = y0 | y1 | y2 | y3 | y4 | y5 | y6 | y7
    z = z0 | z1 | z2 | z3 | z4 | z5 | z6 | z7
    t = t0 | t1 | t2 | t3 | t4 | t5 | t6 | t7
```

Each `vfp2_t` lane is one independent point's coordinate, so the kernel is just
four `fp2_sqr_8x1x1w`, one coordinate-register Hadamard, four
`fp2_mul_8x1x1w`, and a final coordinate-register Hadamard. This keeps the eval
path free of intra-register pair shuffles; packing/unpacking is a benchmark or
caller boundary cost, not part of the arithmetic kernel.

Benchmark it on the same eight scalar points: scalar runs eight evals, 2x runs
four batches, 4x runs two batches, and 8x runs one batch. Compare per-point
cycles for `8x_vs_scalar`, `8x_vs_2x`, and `8x_vs_4x`.

## GenericCodomainWith8Torsion

### Spec and DMPR arithmetic

SQIsign's `GenericCodomainWith8Torsion` is the 8-torsion case of DMPR's
generic `(2,2)` codomain computation. The input is a pair of theta points
`T1''`, `T2''` such that:

```text
ker(Phi) = <[4]T1''> + <[4]T2''>
```

with the usual isotropic/compatible-kernel assumptions. The arithmetic starts by
moving the two 8-torsion lifts into dual squared-theta coordinates:

```text
P = (xalpha, xbeta, ygamma, ydelta) = H(S(T1''))
Q = (zalpha, wbeta, zgamma, wdelta) = H(S(T2''))
```

The SQIsign spec then recovers a projective dual isogeneous theta-null point:

```text
xalpha_wbeta = xalpha * wbeta
zalpha_xbeta = zalpha * xbeta

alpha = zalpha * xalpha_wbeta
beta  = wbeta * zalpha_xbeta
gamma = zgamma * xalpha_wbeta
delta = wdelta * zalpha_xbeta
```

Equivalently:

```text
alpha = xalpha * zalpha * wbeta
beta  = xbeta  * zalpha * wbeta
gamma = xalpha * zgamma * wbeta
delta = xbeta  * zalpha * wdelta
```

It also recovers the projective inverse used by `GenericEval`:

```text
zgamma_wdelta = zgamma * wdelta

alpha_inv = xbeta  * zgamma_wdelta
beta_inv  = xalpha * zgamma_wdelta
gamma_inv = delta
delta_inv = gamma
```

This is projective: each product `alpha * alpha_inv`, `beta * beta_inv`,
`gamma * gamma_inv`, and `delta * delta_inv` has the same projective scale.
DMPR first gives a normalised codomain algorithm using batched inversions, then a
projective codomain variant which removes the inversion. The SQIsign schedule is
the no-inversion projective shape used by this repo.

The standard output theta-null point on the codomain is:

```text
0B = H(alpha, beta, gamma, delta)
```

For verification-oriented paths, the spec additionally checks that the relevant
coordinates are non-zero and that the images of the input 8-torsion points pass
the isotropy/compatibility check. The current ref C function records only the
arithmetic producer; it does not raise the spec-level verification exceptions.

### Origin reference implementation

The origin scalar implementation is:

```text
src/hd/ref/hdx/theta_isogenies.c: theta_isogeny_comput
```

It stores the frame flags and clears the implementation cache for
`ThetaPrecomp(0B)`:

```text
out->bool1 = bool1
out->bool2 = bool2
out->domain = A
out->T1_8 = T1''       // ref alias
out->T2_8 = T2''       // ref alias
out->codomain.precomputation = 0
```

Let `H` be the dimension-2 Hadamard transform and `S` coordinate-wise squaring.
The ref path first computes the two spec points `P` and `Q`, with optional
frame conversion:

```text
if bool1:
    TT1 = H(S(H(T1'')))
    TT2 = H(S(H(T2'')))
else:
    TT1 = H(S(T1''))
    TT2 = H(S(T2''))
```

Equivalently, `to_squared_theta(out, in)` is `H(S(in))`. With:

```text
TT1 = (a1, b1, c1, d1) = (xalpha, xbeta, ygamma, ydelta)
TT2 = (a2, b2, c2, d2) = (zalpha, wbeta, zgamma, wdelta)
```

both origin branches first compute the dual isogeneous theta-null point `D`:

```text
D.x = a2 * b2 * a1 = alpha
D.y = a2 * b2 * b1 = beta
D.z = c2 * a1 * b2 = gamma
D.t = d2 * a2 * b1 = delta
```

In the C code `D` is temporarily held in `out->codomain.null_point`. If `bool2`
is set, the ref path converts from the dual codomain frame to the standard
codomain theta-null point:

```text
out->codomain.null_point = H(alpha, beta, gamma, delta) = 0B
```

If `bool2` is clear, `out->codomain.null_point` is intentionally left in the dual
frame. The `bool2` Hadamard is applied only to `out->codomain.null_point`; it
does not rewrite `out->precomputation`.

### Evaluation Multiplier Recovery

`out->precomputation` is the ref alias for the projective
inverse-dual-theta-null multiplier `I` used later by `theta_isogeny_eval`.

In the direct branch, the origin code matches the SQIsign projective inverse:

```text
I.x = d2 * c2 * b1 = alpha_inv
I.y = d2 * c2 * a1 = beta_inv
I.z = a2 * b1 * d2 = gamma_inv = delta
I.t = c2 * b2 * a1 = delta_inv = gamma
```

The optimized live branch for a standard input frame with existing domain
`consts` uses cached dual-coordinate triple products instead:

```text
if !bool1 && A->precomputation:
    I.x = D.x * A->YZT0
    I.y = D.y * A->XZT0
    I.z = D.z * A->XYT0
    I.t = D.t * A->XYZ0
```

Here `A->XYZ0`, `A->XYT0`, `A->XZT0`, and `A->YZT0` are the dual-coordinate
triple products in `consts = ThetaPrecomp(0A)`, produced by
`theta_precomputation(A)` from the ref alias `A->null_point`.
This is the repo's projective origin shortcut for the `!bool1` precomputed-domain
case; it should be preserved as the scalar oracle unless an optimized codomain
port explicitly proves an equivalent projective scale.

The resulting `I` is consumed by `theta_isogeny_eval` as:

```text
P' = H(S(P))       or H(S(H(P))) when phi->bool1 is set
P' = P' * I
if phi->bool2:
    P' = H(P')
```

So `GenericCodomainWith8Torsion` is the producer of both `0B` and `I`;
`GenericEval` itself remains the same component-wise multiply plus optional
frame Hadamard recorded above.

### `8x1x1w` direct-product vector design

This design targets the `bool1 = 0` direct-product core using the existing
`fp2_*_8x1x1w` operators. It packs the two 8-torsion points into one `vfp2_t`:

```text
Tin = [ T1''.x, T1''.y, T1''.z, T1''.t | T2''.x, T2''.y, T2''.z, T2''.t ]
```

The notation is logical channels `7..0`, matching `theta_point_2x52_t`. If the
external notation uses `w`, read it as the ref code's `t` coordinate.

The first layer computes the two `to_squared_theta` results in parallel:

```text
U = SQR8(Tin)
V = H4x2(U)
  = [ xalpha, xbeta, ygamma, ydelta | zalpha, wbeta, zgamma, wdelta ]
```

Here `(xalpha, xbeta, ygamma, ydelta) = H(S(T1''))` and
`(zalpha, wbeta, zgamma, wdelta) = H(S(T2''))`, so these are exactly
`TT1` and `TT2` in the scalar `bool1 = 0` branch. The names follow the
SQIsign convention: `xalpha` means the product-style symbol `x alpha`, not an
`x` coordinate with an `alpha` subscript.

Use three compile-time constant lane permutations:

```text
idxA = VSET(7, 6, 7, 6, 1, 0, 6, 7)
idxB = VSET(2, 3, 2, 3, 0, 1, 3, 2)
idxK = VSET(3, 2, 1, 0, 6, 7, 0, 1)

A = perm(V, idxA)
  = [ xalpha, xbeta, xalpha, xbeta | zgamma, wdelta, xbeta, xalpha ]

B = perm(V, idxB)
  = [ wbeta, zalpha, wbeta, zalpha | wdelta, zgamma, zalpha, wbeta ]

K = perm(V, idxK)
  = [ zalpha, wbeta, zgamma, wdelta | xbeta, xalpha, wdelta, zgamma ]
```

Then two packed multiplications produce both the dual theta-null point `D` and
the direct-product evaluation multiplier `I`:

```text
L = MUL8(A, B)
  = [ t1, t2, t1, t2 | t3, t3, t2, t1 ]

where:
    t1 = xalpha * wbeta
    t2 = xbeta * zalpha
    t3 = zgamma * wdelta

M = MUL8(L, K)
  = [
        t1 * zalpha,
        t2 * wbeta,
        t1 * zgamma,
        t2 * wdelta |
        t3 * xbeta,
        t3 * xalpha,
        t2 * wdelta,
        t1 * zgamma
    ]
```

With `TT1 = (a1,b1,c1,d1) = (xalpha,xbeta,ygamma,ydelta)` and
`TT2 = (a2,b2,c2,d2) = (zalpha,wbeta,zgamma,wdelta)`, this is:

```text
M = [
        a2 * b2 * a1,
        a2 * b2 * b1,
        c2 * a1 * b2,
        d2 * a2 * b1 |
        d2 * c2 * b1,
        d2 * c2 * a1,
        a2 * b1 * d2,
        c2 * b2 * a1
    ]
```

Therefore:

```text
M = [ D.x, D.y, D.z, D.t | I.x, I.y, I.z, I.t ]
  = [ alpha, beta, gamma, delta | alpha_inv, beta_inv, gamma_inv, delta_inv ]
```

The `alpha_inv` names here mean the projective inverse-dual-theta-null multiplier
used by `theta_isogeny_eval`; they are not standalone field inversions.

### `4x2x1w` 3M4 direct-product design

The same direct-product tail can also be expressed with three
`fp2_mul_4x2x1w` calls after `V = H4x2(SQR8(Tin))` has produced
`[ xalpha, xbeta, ygamma, ydelta | zalpha, wbeta, zgamma, wdelta ]`. This is
the `3M4` candidate design for the tail multiplication graph; it trades the two
wide `MUL8` calls above for three narrower `M4` calls plus lane
permutation/blend work.

```text
R1:
    Seed = M4(
        V(xalpha, xbeta, zgamma, _),
        V(wbeta, zalpha, wdelta, _)
    )
         = V(t1, t2, t3, _)

where:
    t1 = xalpha * wbeta
    t2 = xbeta * zalpha
    t3 = zgamma * wdelta
```

Use `Seed` to recover the dual isogeneous theta-null point `D`:

```text
R2:
    D = M4(
        V(t1, t2, t1, t2),
        V(zalpha, wbeta, zgamma, wdelta)
    )
      = V(D.x, D.y, D.z, D.t)
      = V(t1*zalpha, t2*wbeta, t1*zgamma, t2*wdelta)
```

For the direct-product `I`, use the same seed values in the third `M4` call:

```text
R3 direct:
    I = M4(
        V(t3, t3, t2, t1),
        V(xbeta, xalpha, wdelta, zgamma)
    )
      = V(I.x, I.y, I.z, I.t)
      = V(t3*xbeta, t3*xalpha, t2*wdelta, t1*zgamma)
```

The result is the same logical package as the two-`MUL8` path:

```text
out = [ D | I ]
```

The optimized helper keeps the cached-domain parameter in its interface so it
can be used from the full chain without changing the production call boundary.
For exact scalar-compatible cached-domain reproduction, keep `R1` and `R2`, then
spend the third `M4` on the cached multiplier instead of `R3 direct`:

```text
R3 cached:
    I_cached = M4(
        V(D.x, D.y, D.z, D.t),
        V(A->YZT0, A->XZT0, A->XYT0, A->XYZ0)
    )
```

This keeps the arithmetic cost at `3M4` and avoids computing the direct `I`
before replacing it. The final pack is still `out = [ D | I_cached ]` for the
`!bool1 && A->precomputation` branch. Because the full opt chain currently
passes the cached `consts` object, this cached-compatible `3M4` helper is the
production chain codomain path.

This schedule is algebraically correct for the origin direct-product branch of
`theta_isogeny_comput`. It also gives the same low-half dual theta-null point
used by the cached-domain branch. For exact branch-by-branch reproduction
when `!bool1 && A->precomputation`, the high half must instead be:

```text
I = [ D.x * A->YZT0, D.y * A->XZT0, D.z * A->XYT0, D.t * A->XYZ0 ]
```

So an optimized implementation has two reasonable choices:

- use the two-`MUL8` direct-product core and validate the evaluation result
  projectively against the scalar origin path;
- or add a cached-domain variant that keeps the low half from `M` and computes
  the high half from `D` and the packed `A->*ZT0` / `A->XY*0` products.

The cached-domain variant is a compatibility path for the current scalar chain
semantics. It is useful for exact scalar/vector differential tests because it
matches the `!bool1 && A->precomputation` branch coordinate-by-coordinate.
However, it is not automatically the fastest vector schedule: the `8x1x1w`
implementation first computes the direct `D | I_direct` product and then spends
an additional packed multiply plus lane blend to replace `I` with
`D * consts`.

For a performance-first vector chain, also test the direct/projective-equivalent
schedule that keeps `I_direct`. That path can avoid the cached replacement work,
but it must be validated at chain scope, not just kernel scope, because the
projective scale of `I` is consumed by later `theta_isogeny_eval`,
`ThetaPrecomp(0B)`, and final splitting. The required acceptance test is a chain-level
projective scalar/vector differential test covering the middle
`theta_isogeny_comput(..., 0, 1)` steps, the late
`theta_isogeny_comput(..., 0, 0)` step, and the final
`theta_isogeny_comput(..., 1, 0)` step.

For `bool1 = 1`, the same schedule applies only after replacing `Tin` with
`H4x2(Tin)` before `SQR8`, matching the scalar `hadamard()` before
`to_squared_theta()`.

### Chain cases and test boundary

`theta_chain_comput_strategy` calls this helper in the three 8-torsion frame
cases:

```text
middle generic steps: theta_isogeny_comput(..., 0, 1)
late 8-torsion step:  theta_isogeny_comput(..., 0, 0)
last 8-torsion step:  theta_isogeny_comput(..., 1, 0)
```

An optimized codomain port should first reproduce the scalar
`theta_isogeny_comput` outputs for the ref aliases `out->codomain.null_point`
and `out->precomputation` in these three frame cases, using projective equality
rather than limb-wise equality across different representations.

## Future codomain notes

Use this file as the common place for generic step notes. The next sections
should cover:

```text
GenericCodomainWith4Torsion -> theta_isogeny_comput4
GenericCodomain            -> theta_isogeny_comput2
```

For each codomain note, record:

- the standard algorithm inputs and outputs;
- the ref function and relevant `bool1` / `bool2` frame case;
- how the ref alias `out->codomain.null_point` stores `D` or `0B`;
- how the ref alias `out->precomputation` maps to `I`, the inverse dual
  theta-null multiplier used by `theta_isogeny_eval`;
- the scalar-vs-vector test boundary.

## Sources

- SQIsign specification v2.0.1, Section 8.5, especially Algorithm 8.28
  `ThetaPrecomp`, Algorithm 8.29 `ThetaDBL`, Algorithm 8.30
  `GenericCodomainWith8Torsion`, Algorithm 8.34 `GenericEval`,
  `GenericCodomain*`, and `Isogeny22Chain`.
- DMPR, `An Algorithmic Approach to (2,2)-isogenies in the Theta Model and
  Applications to Isogeny-based Cryptography`, especially Section 4,
  Algorithms 5, 6, and 7 for normalised/projective codomain and evaluation,
  plus Section 4.2 on missing extra torsion information.
