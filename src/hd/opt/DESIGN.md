# HD opt TODO: AVX-512IFMA theta isogeny chains

Updated: 2026-05-01

## Goal

Optimize the HD `(2,2)`-isogeny-chain computation with AVX-512IFMA while
keeping the scalar reference implementation in `src/hd/ref` as the oracle.
This document records the planned layout and work items only; the current opt
tree still builds the reference HD implementation.

Use SQIsign notation for mathematical objects in newer design notes:
`ThetaPrecomp`, `ThetaDBL`, `GenericEval`, `GenericCodomain*`,
`GluingCodomain`, `SplittingIsomorphism`, `0A`/`0B`, `consts`, `I`, and `N`.
Reference names and vector packing names should be treated as implementation
aliases unless a local note explicitly marks a correctness-sensitive frame
choice, as in `spiliting_step.md`.

## Directory plan

```text
src/hd/opt/
|-- include/        # future optimized HD public/private headers
|-- hdx/            # shared optimized theta kernels
|   `-- test/       # kernel-local scalar-vs-vector tests
|-- poke_lvl1/      # first target for real AVX-512IFMA HD support
|   `-- test/
|-- poke_lvl3/      # placeholder until field kernels exist
|   `-- test/
`-- poke_lvl5/      # placeholder until field kernels exist
    `-- test/
```

## Field-interface dependencies

The HD vector path depends on lower-level vector `fp2` operations. Candidate
interfaces to confirm before HD kernel work:

- `fp2_mul` / `fp2_sqr` in 8-way form.
- `fp2_mul` / `fp2_sqr` in a `4x2x1w`-style form.
- Additional variants may be needed after auditing `ThetaDBL`, `GenericEval`,
  and the full `(2,2)` chain.

Do not freeze HD kernel signatures until the `src/gf/opt` vector field ABI is
settled.

## Theta coordinate layouts

A theta coordinate has four `fp2` components:

```text
P = (x, y, z, w)
```

### 2x layout

The planned 2-way layout stores two theta points with two `fp8_52` values:
one for real parts and one for imaginary parts.

```text
P0 = (x0, y0, z0, w0)
P1 = (x1, y1, z1, w1)

real lanes = (x0 | y0 | z0 | w0 | x1 | y1 | z1 | w1)
imag lanes = (x0'| y0'| z0'| w0'| x1'| y1'| z1'| w1')
```

This layout is the main candidate for batching two theta coordinates through
the `(2,2)` chain.

### 4x layout

The planned 4-way interface uses one register per point-component pair. For
four theta points, each register stores the `<x,y>` components for one point.
The real parts use two register groups and the imaginary parts use two register
groups:

```text
P0 = (x0, y0, z0, w0)
P1 = (x1, y1, z1, w1)
P2 = (x2, y2, z2, w2)
P3 = (x3, y3, z3, w3)

real group 0 = (x0 | y0 | x1 | y1)
real group 1 = (x2 | y2 | x3 | y3)
imag group 0 = (x0'| y0'| x1'| y1')
imag group 1 = (x2'| y2'| x3'| y3')
```

This layout is intended only for `GenericEval` and `ThetaDBL` until a broader
use case is proven. The `<z,w>` component pair should use the same register
grouping when those components are batched through the same kernel.

### 1x layout

A 1-way vector wrapper may be useful for cleanup or tail handling, but it is
not urgent. Add it only if it removes real complexity from tests or callers.

## Work items

1. Audit `src/hd/ref/hdx/theta_isogenies.c` and mark the batches of independent
   `fp2_mul` and `fp2_sqr` operations in `ThetaDBL`, `GenericEval`, and the
   full `(2,2)` chain. See `GENERIC_STEP.md` for the `ThetaDBL` and
   `GenericEval` boundaries and the differences between the standard formulas
   and the scalar ref frame handling.
2. Confirm the vector field ABI in `src/gf/opt`: 8-way, `4x2x1w`, and any
   additional required forms.
3. Add optimized HD vector types/prototypes under `src/hd/opt/include` only
   after the field ABI is stable.
4. Implement the smallest HD kernels first: `ThetaDBL` and `GenericEval`.
5. Add scalar-vs-vector differential tests under `src/hd/opt/hdx/test/`.
6. Wire `poke_lvl1` first. Keep `poke_lvl3` and `poke_lvl5` as placeholders
   until their field support exists.
7. Expand from kernel-local tests to protocol-shaped tests only after the HD
   kernel outputs match the scalar oracle at intermediate checkpoints.

## Testing notes

- Use scalar `src/hd/ref` as the correctness oracle.
- Normalize field elements before comparison; never compare vector RADIX-52
  limbs with scalar RADIX-64 limbs.
- Keep non-constant-time instrumentation in tests only.
- Gating tests should include both direct theta-kernel checks and one
  security-level wiring check for `poke_lvl1`.
