# cubical_ladder Algorithm Principle

This note records the cubical three-point ladder principle used by the
reference biextension ladder and intended as guidance for future `src/ec/opt`
implementations.

## State Variables

Use the paper-style ladder state names:

| This note | Meaning | Current scalar reference name |
|-----------|---------|-------------------------------|
| `S0` | current multiple `[m]P` | `nP` |
| `S1` | adjacent multiple `[m + 1]P` | `S1` |
| `T` | translated point `[m]P + Q` | `QnP` |
| `R` | temporary odd multiple `[2m + 1]P` | `R` |

The input is a `b`-bit integer `n` and normalized cubical points
`P`, `Q`, and `P - Q`, together with the cached inverse x-coordinates
`inv(P)`, `inv(Q)`, and `inv(P - Q)`.

The output is:

- `S0 = [n]P`
- `T = [n]P + Q`

## Invariant

Before processing a bit, the ladder state represents:

```text
S0 = [m]P
S1 = [m + 1]P
T = [m]P + Q
```

Initialization:

```text
S0 <- 0
S1 <- P
T <- Q
```

## Per-bit Update

For each bit `n_i`, scanned from most significant to least significant:

```text
R <- cADD(S0, S1; inv(P))

if n_i == 0:
    T <- cADD(T, S0; inv(Q))
    S0 <- cDBL(S0)
    S1 <- R
else:
    T <- cADD(T, S1; inv(P - Q))
    S1 <- cDBL(S1)
    S0 <- R
```

Why the two branches preserve the invariant:

- For `n_i = 0`, the new scalar is `2m`.
  - `S0 <- [2m]P`
  - `S1 <- [2m + 1]P`
  - `T <- [2m]P + Q`
- For `n_i = 1`, the new scalar is `2m + 1`.
  - `S0 <- [2m + 1]P`
  - `S1 <- [2m + 2]P`
  - `T <- [2m + 1]P + Q`

Each bit costs one `cDBL` and two `cADD` operations. In the scalar reference,
`biextDBL()` packages one translated `cADD` and one `cDBL`.

## Relation to the Current Scalar Reference

The current POKE reference path implements this recurrence in
`src/ec/ref/poke_ecx/biextension.c::biext_ladder`.

Important details for future optimized ports:

- The scalar reference uses an `if` branch on the current bit.
- The branch is acceptable in the existing dlog use because the ladder scalar is
  a fixed public torsion parameter such as `FIVEpF` or `THREE_FIVE_pF`.
- A version used with secret scalars should use masked swaps/selects instead of
  data-dependent branches.
- Some inherited parameter names use `PQ`; in the odd Weil-pairing calls this
  point is the fixed difference `P - Q` and supplies `inv(P - Q)` for the
  `n_i = 1` update above.
