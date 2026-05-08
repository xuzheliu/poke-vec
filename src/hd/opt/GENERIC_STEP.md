# Generic step notes

Updated: 2026-05-07

This note records the intended optimized boundaries for generic HD `(2,2)`
theta-chain steps. It separates the standard SQIsign/DMPR algorithmic path from
the current scalar reference path in `src/hd/ref`.

Current scope:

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

- SQIsign specification, Section 8.5, especially `GenericCodomain*`,
  `ThetaDBL`, `GenericEval`, and `Isogeny22Chain`.
- DMPR, `An Algorithmic Approach to (2,2)-isogenies in the Theta Model and
  Applications to Isogeny-based Cryptography`, especially the generic
  codomain/evaluation algorithms and Section 4.2 on missing extra torsion
  information.
