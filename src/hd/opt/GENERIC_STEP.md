# Generic step notes

Updated: 2026-05-14

This note records the intended optimized boundaries for generic HD `(2,2)`
theta-chain steps. It separates the standard SQIsign/DMPR algorithmic path from
the current scalar reference path in `src/hd/ref`.

Current scope:

- `ThetaPrecomp` / `theta_precomputation`
- `ThetaDBL`
- `GenericEval`

Future additions should record the same standard-to-reference mapping for
`GenericCodomain*` and the codomain/precomputation fields used by
`theta_isogeny_comput*`.

## ThetaDBL

### Standard path

SQIsign Section 8.5 computes theta doubling from a theta point
`P = (x, y, z, w)` and theta-null point `A = (a, b, c, d)`.

The theta structure precomputation records eight products:

```text
c1 = a * b * c
c2 = a * b * d
c3 = a * c * d
c4 = b * c * d

(A, B, C, D) = H(S(A))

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
the first theta-null point, and again after each generic codomain update before
more `ThetaDBL` calls on the new theta structure.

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
    (X, Y, Z, T) = to_squared_theta(A->null_point)  // H(S(0_A))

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

Here `(x, y, z, t) = A->null_point`, the reference coordinate `t` is
SQIsign's `w`, and uppercase fields are products in the dual coordinates
`H(S(0_A))`. The resulting field mapping is exactly the `c1..c8` mapping below.

`double_point()` lazily calls `theta_precomputation(A)` if
`A->precomputation == 0`; chain code may also force the same setup immediately
after constructing a codomain by setting `codomain.precomputation = 0` and
calling `theta_precomputation(&codomain)`. After that, `double_iter()` only
reuses the cached constants.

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

### Unscaled 1x `4x2x1w` precomputation sketch

This is the preferred `4x2x1w` variant when exact agreement with the scalar
`theta_precomputation()` constants is useful. Unlike the difference-of-squares
sketch below, this schedule does not introduce a factor `4`.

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

The result maps directly to the reference fields:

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
The only arithmetic kernels needed after `H4` are three `fp2_mul_4x2x1w`
calls. Because this path is unscaled, it can be compared against the scalar
reference precomputation with exact coordinate equality after the usual
RADIX-52/RADIX-64 conversion.

### Alternative scaled 1x `4x2x1w` precomputation sketch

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
The intended implementation boundary is a precompute producer that returns the
packed `pre.hi` and `pre.lo`; the doubling kernel should only consume those
packed constants.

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
| `c5` | `A->XYZ0` | `A * B * C` for `(A, B, C, D) = H(S(A))` |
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
theta_dbl_core(P, precomp):
    U = H(S(P))
    V = S(U)
    V = V * precomp.dual_products
    W = H(V)
    return W * precomp.null_products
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
out *= phi->precomputation
hadamard(out, out)
```

The reference code packages the inverse-dual-theta-null factor as
`phi->precomputation`. It may be projectively scaled compared with the
paper/spec notation, but it is the point-wise multiplier used by evaluation.

The visible divergence from the standard boxed algorithm is the `bool1` /
`bool2` frame handling:

```c
if (phi->bool1) {
    hadamard(out, P);
    to_squared_theta(out, out);
} else {
    to_squared_theta(out, P);
}

out *= phi->precomputation;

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

Those routines recover `phi->precomputation` and the codomain theta-null point
with different formulas. After that recovery, evaluation continues through the
same `theta_isogeny_eval` helper.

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

## Future codomain notes

Use this file as the common place for generic step notes. The next sections
should cover:

```text
GenericCodomainWith8Torsion -> theta_isogeny_comput
GenericCodomainWith4Torsion -> theta_isogeny_comput4
GenericCodomain            -> theta_isogeny_comput2
```

For each codomain/precomputation note, record:

- the standard algorithm inputs and outputs;
- the ref function and relevant `bool1` / `bool2` frame case;
- how `out->codomain.null_point` is recovered;
- how `out->precomputation` maps to the inverse dual theta-null multiplier used
  by `theta_isogeny_eval`;
- the scalar-vs-vector test boundary.

## Sources

- SQIsign specification, Section 8.5, especially `ThetaPrecomp`,
  `ThetaDBL`, `GenericEval`, `GenericCodomain*`, and `Isogeny22Chain`.
- DMPR, `An Algorithmic Approach to (2,2)-isogenies in the Theta Model and
  Applications to Isogeny-based Cryptography`, especially the generic
  codomain/evaluation algorithms and Section 4.2 on missing extra torsion
  information.
