# cubical_hadamard_vecdesign: cladder2x Persistent Hadamard Design

This note records an alternate AVX-512 design for computing the two cubical
ladders needed by the odd Weil pairing path in parallel:

```text
cLADDER(n, EA; P, Q, P - Q)
cLADDER(n, EA; Q, P, Q - P)
```

The design follows the same scalar recurrence as `cubical_ladder.md`, but
changes the vector loop invariant. Instead of keeping ordinary projective
coordinates and rebuilding Hadamard inputs every iteration, the loop keeps the
state in Hadamard form. The goal is to make each iteration's output directly
match the next iteration's input layout, following the same design principle as
`xDBLADD_2x4x1x1w`.

This is a planning document. It does not freeze the final C ABI or physical
lane numbers.

## Design Goal

For a projective cubical point `U = (U.X, U.Z)`, write:

```text
U+ = U.X + U.Z
U- = U.X - U.Z
```

The older `cubical_vecdesign.md` layout keeps ordinary coordinates:

```text
S  = < S0.X, S0.Z, S1.X, S1.Z | S0'.X, S0'.Z, S1'.X, S1'.Z >
vT = < T0.X, T0.Z, T0.X, T0.Z | T1.X, T1.Z, T1.X, T1.Z >
```

Each loop iteration then has to form a Hadamard view of both `S` and `vT`, build
several multiply inputs, and finally assemble ordinary coordinates again for
the next iteration.

This design instead keeps the loop state as:

```text
S_H = < D0-, D0+, A0-, A0+ | D1-, D1+, A1-, A1+ >
T_H = <  *,   *,   T0+, T0- |  *,   *,   T1+, T1- >
```

`D` is the point that will be doubled in the current orientation. `A` is the
adjacent point that will be added to `D`. The translated point `T` is not
swapped; it is only advanced by `cADD(T, D; invD_T)`.

The two halves are:

```text
half 0: cLADDER(n, EA; P, Q, P - Q)
half 1: cLADDER(n, EA; Q, P, Q - P)
```

## Scalar Recurrence

The scalar recurrence is:

```text
R <- cADD(S0, S1; inv(P))
if n_i == 0:
    T  <- cADD(T, S0; inv(Q))
    S0 <- cDBL(S0)
    S1 <- R
else:
    T  <- cADD(T, S1; inv(P - Q))
    S1 <- cDBL(S1)
    S0 <- R
```

The persistent-Hadamard form uses a Montgomery-ladder orientation:

```text
D = selected point to double
A = the adjacent point
```

Before the fixed kernel body, `D` is selected by:

```text
swap = n_i xor prevbit
prevbit = n_i
if swap:
    D <-> A
```

The fixed per-bit body is then:

```text
R     <- cADD(D, A; invBase)
T_new <- cADD(T, D; invT)
D_new <- cDBL(D)
A_new <- R
```

The next loop state is:

```text
S_H <- < D_new-, D_new+, A_new-, A_new+ | ... >
T_H <- < *, *, T_new+, T_new- | ... >
```

This is the key invariant: the loop boundary is Hadamard-domain state. This
does not make the output Hadamard transform disappear algebraically; it moves
that transform to the previous iteration's postmix. The design is only useful
if that postmix is fused with the existing final linear operations and avoids
materializing a full ordinary-coordinate loop state.

## Correct Inverse Selection

Do not select the translated-point inverse from `swap`. The correct translated
inverse is determined by the current scalar bit and by the ladder orientation.

For half 0, the ladder is `P, Q, P - Q`:

```text
invBase0 = inv(P)
invT0    = select(n_i, inv(P - Q), inv(Q))
```

For half 1, the ladder is `Q, P, Q - P`. Since x-only cubical addition has
`x(Q - P) = x(P - Q)`, the same cached inverse can be reused:

```text
invBase1 = inv(Q)
invT1    = select(n_i, inv(P - Q), inv(P))
```

This differs from a `swap`-based selection. For example, consecutive one bits
have `swap = 0`, but `T` still advances through the `n_i = 1` branch and must
use `inv(P - Q)`.

## Initial State

The scalar initial state is:

```text
[S0, S1, T0 | S0', S1', T1] <- [0, P, Q | 0, Q, P]
```

The initial vector state is formed directly in Hadamard coordinates:

```text
D0 <- S0       A0 <- S1       T0 <- Q
D1 <- S0'      A1 <- S1'      T1 <- P

S_H = < D0-, D0+, A0-, A0+ | D1-, D1+, A1-, A1+ >
T_H = <  *,   *,   T0+, T0- |  *,   *,   T1+, T1- >
```

The cubical representative of the zero point must match the scalar reference
state used by `biext_ladder()`. Do not infer it only from projective curve
conventions; confirm it against the first scalar step.

The physical `_SET(...)` order should be documented at implementation time.
The logical order above is chosen so each ladder fits in one 256-bit half, which
should allow immediate permutes inside each half for most swaps and local
postmix operations.

## Per-bit Loop

For each bit index `i`, scanned in the same direction as the scalar oracle:

```text
bit  = n_i
swap = bit xor prevbit
prevbit = bit
```

### 1. Orientation Swap

If `swap = 1`, exchange `D` and `A` in each half:

```text
<D0-, D0+> <-> <A0-, A0+>
<D1-, D1+> <-> <A1-, A1+>
```

Implementation guidance:

- Build a permuted copy of `S_H` with `_mm512_permutex_epi64` where the final
  physical layout permits it.
- Use `_mm512_mask_blend_epi64` with a mask derived from `swap`.
- Avoid `_mm512_permutexvar_epi64` unless physical lanes cross a boundary that
  immediate permutes cannot express.
- Do not mutate `T_H` during the orientation swap.
- Do not mutate inverse constants; build selected inverse lanes separately.

After this step:

```text
S_H = < D0-, D0+, A0-, A0+ | D1-, D1+, A1-, A1+ >
```

with `D` selected for the current bit.

### 2. First Multiply: Two cADD Numerator Pairs

This multiply computes the product pairs needed for:

```text
cADD(D, A; invBase)
cADD(T, D; invT)
```

Construct:

```text
M0_L = < D0-, D0+, D0-, D0+ | D1-, D1+, D1-, D1+ >
M0_R = < A0+, A0-, T0+, T0- | A1+, A1-, T1+, T1- >
```

Then:

```text
C = fp2_mul_8x1x1w(M0_L, M0_R)
  = < r00, r01, u00, u01 | r10, r11, u10, u11 >
```

where:

```text
r00 = D0- * A0+      r01 = D0+ * A0-
u00 = D0- * T0+      u01 = D0+ * T0-

r10 = D1- * A1+      r11 = D1+ * A1-
u10 = D1- * T1+      u11 = D1+ * T1-
```

The sign of the later difference term is irrelevant after squaring. The order
above is therefore compatible with the cubical `cADD` formula.

### 3. Product Hadamard

Apply pairwise add/sub to the product pairs:

```text
rp0 = r00 + r01      rm0 = r00 - r01
up0 = u00 + u01      um0 = u00 - u01

rp1 = r10 + r11      rm1 = r10 - r11
up1 = u10 + u11      um1 = u10 - u11
```

The logical result should be arranged for the next two squaring groups. One
useful order is:

```text
H2 = < rp0, up0, rm0, um0 | rp1, up1, rm1, um1 >
```

An implementation can fuse this pairwise Hadamard with the construction of
`SQ0_IN` and `SQ1_IN` below to avoid a separate temporary if that reduces
spills.

### 4. First Squaring Group

Square the `cADD` sum terms and the `cDBL` Hadamard inputs:

```text
SQ0_IN = < rp0, up0, D0+, D0- | rp1, up1, D1+, D1- >
SQ0    = fp2_sqr_8x1x1w(SQ0_IN)
```

The result is:

```text
SQ0 = < rp0^2, up0^2, alpha0, beta0 |
        rp1^2, up1^2, alpha1, beta1 >

alpha0 = (D0+)^2      beta0 = (D0-)^2
alpha1 = (D1+)^2      beta1 = (D1-)^2
```

Then compute the double postmix inputs:

```text
sigma0 = alpha0 + beta0      eps0 = alpha0 - beta0
sigma1 = alpha1 + beta1      eps1 = alpha1 - beta1
```

### 5. Second Squaring Group

Square the `cADD` difference terms and the `cDBL` postmix terms:

```text
SQ1_IN = < rm0, um0, sigma0, eps0 | rm1, um1, sigma1, eps1 >
SQ1    = fp2_sqr_8x1x1w(SQ1_IN)
```

The result is:

```text
SQ1 = < rm0^2, um0^2, sigma0^2, eps0^2 |
        rm1^2, um1^2, sigma1^2, eps1^2 >
```

Use these aliases:

```text
rz0 = rm0^2           tz0 = um0^2
s20 = sigma0^2        e20 = eps0^2

rz1 = rm1^2           tz1 = um1^2
s21 = sigma1^2        e21 = eps1^2
```

### 6. Final Multiply

Construct selected inverse lanes:

```text
ixT0 = select(bit, inv(P - Q), inv(Q))
ixT1 = select(bit, inv(P - Q), inv(P))
```

Then:

```text
M1_L = < inv(P), ixT0, sigma0, A | inv(Q), ixT1, sigma1, A >
M1_R = < rp0^2, up0^2, eps0, e20 | rp1^2, up1^2, eps1, e21 >
```

where `A` is the affine Montgomery coefficient, not `A24`.

Compute:

```text
F = fp2_mul_8x1x1w(M1_L, M1_R)
  = < rx0, tx0, se0, ae20 | rx1, tx1, se1, ae21 >
```

with:

```text
rx0  = inv(P) * rp0^2      tx0  = ixT0 * up0^2
se0  = sigma0 * eps0       ae20 = A * e20

rx1  = inv(Q) * rp1^2      tx1  = ixT1 * up1^2
se1  = sigma1 * eps1       ae21 = A * e21
```

The remaining `cADD` Z coordinates come from `SQ1`:

```text
A0_new.Z = rz0             T0_new.Z = tz0
A1_new.Z = rz1             T1_new.Z = tz1
```

The `cADD` X coordinates come from `F`:

```text
A0_new.X = rx0             T0_new.X = tx0
A1_new.X = rx1             T1_new.X = tx1
```

### 7. Persistent Hadamard Postmix

The doubled point uses the scaled formula:

```text
D_new.X = sigma^2 - eps^2
D_new.Z = 2*sigma*eps + A*eps^2
```

Therefore:

```text
D_new.X0 = s20 - e20
D_new.Z0 = 2*se0 + ae20

D_new.X1 = s21 - e21
D_new.Z1 = 2*se1 + ae21
```

Do not assemble ordinary coordinates as the persistent loop state and then call
a separate Hadamard helper. That would be equivalent to the older design, just
with the Hadamard moved from the next loop head to the current loop tail.
Instead, fuse the next iteration's Hadamard inputs into the final postmix:

```text
D0_new+ = D_new.X0 + D_new.Z0
D0_new- = D_new.X0 - D_new.Z0

A0_new+ = rx0 + rz0
A0_new- = rx0 - rz0

T0_new+ = tx0 + tz0
T0_new- = tx0 - tz0
```

and similarly for half 1:

```text
D1_new+ = D_new.X1 + D_new.Z1
D1_new- = D_new.X1 - D_new.Z1

A1_new+ = rx1 + rz1
A1_new- = rx1 - rz1

T1_new+ = tx1 + tz1
T1_new- = tx1 - tz1
```

The output state is:

```text
S_H_out = < D0_new-, D0_new+, A0_new-, A0_new+ |
            D1_new-, D1_new+, A1_new-, A1_new+ >

T_H_out = < *, *, T0_new+, T0_new- |
            *, *, T1_new+, T1_new- >
```

The unused `T_H` lanes may be filled with zero, a duplicate of `T+ / T-`, or
other convenient values. The only requirement is that the next iteration's
`M0_R` builder reads `T+` and `T-` from fixed lanes.

Recommended implementation:

- Build a dedicated `cubical_hadamard_postmix_8x1x1w()` helper.
- Keep `(D_new.X, D_new.Z)` temporary lanes close to `(s2, e2, se, ae2)` to
  avoid expensive cross-half permutes.
- Use local add/sub with range discipline instead of generic normalized
  `fp2_add_8x1x1w` / `fp2_sub_8x1x1w` after every linear operation.
- Normalize only at boundaries required by the vector field helper ranges or by
  the final scalar comparison tests.

## Final Extraction

After the loop, undo the Montgomery-ladder orientation:

```text
if prevbit:
    D <-> A
```

The final wanted values are:

```text
S0 = D0
T0 = T0
S0' = D1
T1 = T1
```

If ordinary projective coordinates are required, recover them from Hadamard
coordinates:

```text
X = (U+ + U-) / 2
Z = (U+ - U-) / 2
```

For pairing-only consumers that tolerate a common projective scale, the division
by two can be omitted:

```text
X_scaled = U+ + U-
Z_scaled = U+ - U-
```

This omission is safe only if the scale bookkeeping below confirms that the
final ratio or pairing consumer cancels the resulting common factor.

## Scale Bookkeeping

The scalar reference notes that `cubicalDBL` and `cubicalADD` are both off by a
common factor of `x4` in the cubical arithmetic. Pairing consumers tolerate this
in the current code because the common factor cancels in the Weil quotient or
in the Tate final exponentiation.

This design may preserve scaled projective representatives, but the scale must
be tracked explicitly:

```text
D_new = lambda_D * cDBL(D)
A_new = lambda_A * cADD(D, A)
T_new = lambda_T * cADD(T, D)
```

The required conditions are:

- Each point must be scaled projectively: `(X, Z) -> (lambda X, lambda Z)`.
- Each `lambda` must be nonzero modulo `p`.
- The accumulated scales entering `ratio()` must either be equal in the paired
  numerator and denominator representatives, or differ only by a factor known
  to cancel in the Weil quotient or final exponentiation.
- Do not omit the `ix` multiplication in `cADD`. It affects only the X
  coordinate and is not a projective common scale.

Implementation should add a small symbolic scale trace for the first few bit
patterns before relying on scale cancellation:

```text
n bits: 0, 1, 00, 01, 10, 11
track:  scale(D), scale(A), scale(T)
check:  final ratio is unchanged against scalar reference
```

## Improvement Over `cubical_vecdesign.md`

The older layout is correct as a first plan, but each loop iteration tends to
reconstruct the inputs for the next arithmetic phase:

```text
ordinary S/T
  -> Hadamard S/T
  -> M0_L / M0_R
  -> SQ0_IN
  -> SQ1_IN
  -> M1_L / M1_R
  -> ordinary S_out
  -> duplicated ordinary T_out
```

The persistent-Hadamard design moves the loop boundary into the Hadamard domain:

```text
Hadamard S/T
  -> M0_L / M0_R
  -> SQ0_IN
  -> SQ1_IN
  -> M1_L / M1_R
  -> Hadamard S_out/T_out
```

Expected improvements, if the final postmix is fused:

- No separate per-iteration `S` ordinary-to-Hadamard helper call.
- No separate per-iteration `T` ordinary-to-duplicated-to-Hadamard helper call.
- No materialized ordinary `<X, Z>` loop state that is immediately consumed by
  a Hadamard conversion in the next iteration.
- `T` keeps only the lanes needed by the next multiply instead of maintaining a
  fully duplicated ordinary-coordinate register.
- The translated inverse selection is tied to `bit`, not `swap`, which makes
  the branch semantics explicit.
- The loop state is closer to `xDBLADD_2x4x1x1w`: a stable invariant plus a
  small number of fixed lane permutes, blends, and postmixes.

This is not an algebraic reduction in the number of add/sub operations needed
to obtain `X + Z` and `X - Z`. If an implementation first computes ordinary
`X/Z`, stores them as the next state, and then performs an explicit Hadamard to
re-enter this layout, it has the same essential work as the older design and
may be worse. The intended gain is from fusing the final `X/Z -> +/-` linear
work into the postmix, reducing temporary register construction, spills, and
range-normalization boundaries.

This does not eliminate all lane movement. The implementation still needs:

```text
orientation swap
M0 premix
SQ0/SQ1 input assembly
M1 input assembly
persistent Hadamard postmix
```

The difference is that these are fixed local lane operations inside one kernel
body, not repeated reconstruction of ordinary coordinate registers at every
loop boundary.

## Validation Plan

Before using this design in protocol code:

1. Implement a scalar model of the persistent-Hadamard recurrence and compare it
   against `biext_ladder()` for small bit patterns.
2. Add a vector trace helper like `xDBLADD_2x4x1x1w_trace()` that exposes
   `C`, `SQ0`, `SQ1`, `F`, and `S_H_out`.
3. Compare every lane against the scalar model after one step for `bit = 0` and
   `bit = 1`.
4. Compare two-step patterns `00`, `01`, `10`, and `11` to catch incorrect
   inverse selection and orientation handling.
5. Verify final ratio outputs against `weil_odd()` or the monodromy caller that
   will consume the optimized ladder.
