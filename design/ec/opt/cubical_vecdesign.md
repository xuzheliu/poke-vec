# cubical_vecdesign: cladder2x Parallel Design

This note records two AVX-512 loop-boundary designs for computing the two
cubical ladders needed by the odd Weil pairing path in parallel:

```text
cLADDER(n, EA; P, Q, P - Q)
cLADDER(n, EA; Q, P, Q - P)
```

The variable names intentionally follow `cubical_ladder.md`: `S0`, `S1`, `T`,
and their primed copies for the second ladder. Do not rename these variables
while comparing the two layouts; the only difference between the layouts is
what representation is written back at the end of each loop iteration.

## Design Check

No blocking algebra error was found under the corrections and assumptions below.
The intended recurrence matches the cubical ladder principle:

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

The branchless form uses `swap = n_i xor n_{i+1}` with `n_b = 0`, scanning from
the most significant public loop index down to zero. If the loop bound is larger
than the real bit length of `n`, the missing high bits are zero.

Points that must be kept straight:

- The second ladder uses `Q, P, Q - P`; in x-only cubical addition,
  `x(Q - P) = x(P - Q)`, so one cached `inv(P - Q)` can be reused.
- The `S` vector must store `S1'.Z` in the last lane of the second half, not
  `S1.Z`.
- The final double formula below uses the affine Montgomery coefficient `A`,
  derived from `A24`; using `A24` directly would be wrong.
- The `vfp2_t` / `fp2_mul_8x1x1w` layout is separate from the `fp8_52`
  `4x2x1w` layout. Do not import the real-even/imag-odd `4x2x1w` lane rule
  into this design.
- Both loop-boundary schemes compute the same algebra. The final linear layer is
  identical mathematically; only the destination layout differs.

## Notation

For a point `P`, write:

```text
P+ = P.X + P.Z
P- = P.X - P.Z
```

The first ladder starts from:

```text
[S0, S1, T] <- [0, P, Q]
```

The second ladder starts from:

```text
[S0', S1', T'] <- [0, Q, P]
```

The per-round inverse selection is:

```text
invD1 = select(swap, inv(P - Q), invQ)  // first ladder T with S0 or S1
invD2 = select(swap, inv(P - Q), invP)  // second ladder T' with S0' or S1'
```

`A` denotes the affine Montgomery coefficient used in the doubled-point
postmix.

The physical `_SET(...)` order is little-endian at the lane-extraction level in
the existing code, so implementation should document the mapping from this
logical order to actual lane numbers before coding. The logical lane order below
is the design contract.

## Common Round Core

Both schemes must enter the core multiply with the same logical Hadamard
products. The way those products are assembled differs by scheme, but once they
exist the arithmetic is shared.

### Core Input

The cADD numerator multiply consumes:

```text
M0_L_h = < S0-, S0+, S0-, S0+ | S0'-, S0'+, S0'-, S0'+ >
M0_R_h = < S1+, S1-, T0+, T0- | S1'+, S1'-, T1+, T1- >
```

Then:

```text
C = fp2_mul_8x1x1w(M0_L_h, M0_R_h)
  = < r00, r01, u00, u01 | r10, r11, u10, u11 >

r00 = S0- * S1+     r01 = S0+ * S1-
u00 = S0- * T0+     u01 = S0+ * T0-
r10 = S0'- * S1'+   r11 = S0'+ * S1'-
u10 = S0'- * T1+    u11 = S0'+ * T1'-
```

The sign of the later difference term is irrelevant after squaring, so this
ordering is compatible with the cubical `cADD` formula.

### Product Hadamard

Apply the pairwise Hadamard on the cADD products:

```text
H2 = < rp0, rm0, up0, um0 | rp1, rm1, up1, um1 >

rp0 = r00 + r01     rm0 = r00 - r01
up0 = u00 + u01     um0 = u00 - u01
rp1 = r10 + r11     rm1 = r10 - r11
up1 = u10 + u11     um1 = u10 - u11
```

### Shared Squaring

The cADD `X` terms and cDBL intermediate terms are squared together:

```text
Rin = < rp0, up0, S0+, S0- | rp1, up1, S0'+, S0'- >

Rout = fp2_sqr_8x1x1w(Rin)
     = < rp0^2, up0^2, alpha0, beta0 |
         rp1^2, up1^2, alpha1, beta1 >

alpha0 = (S0+)^2    beta0 = (S0-)^2
alpha1 = (S0'+)^2   beta1 = (S0'-)^2
```

Apply a pairwise Hadamard to the last two lanes in each half:

```text
sigma0 = alpha0 + beta0     eps0 = alpha0 - beta0
sigma1 = alpha1 + beta1     eps1 = alpha1 - beta1
```

Then square the cADD `Z` terms and double postmix terms:

```text
S4in = < rm0, um0, sigma0, eps0 | rm1, um1, sigma1, eps1 >

S4 = fp2_sqr_8x1x1w(S4in)
   = < rm0^2, um0^2, sigma0^2, eps0^2 |
       rm1^2, um1^2, sigma1^2, eps1^2 >
```

### Final Multiply

Construct:

```text
M1_L = < invP, invD1, sigma0, A | invQ, invD2, sigma1, A >
M1_R = < rp0^2, up0^2, eps0, eps0^2 | rp1^2, up1^2, eps1, eps1^2 >
```

Then:

```text
F = fp2_mul_8x1x1w(M1_L, M1_R)
  = < S1_new.X, T_new.X, se0, ae20 |
      S1'_new.X, T'_new.X, se1, ae21 >

se0  = sigma0 * eps0       ae20 = A * eps0^2
se1  = sigma1 * eps1       ae21 = A * eps1^2
```

The remaining cADD `Z` coordinates come from `S4`:

```text
S1_new.Z  = rm0^2
T_new.Z   = um0^2
S1'_new.Z = rm1^2
T'_new.Z  = um1^2
```

### Linear Layer Values

The doubled-point linear formulas are:

```text
S0_new.X  = sigma0^2 - eps0^2
S0_new.Z  = 2*se0 + ae20
S0'_new.X = sigma1^2 - eps1^2
S0'_new.Z = 2*se1 + ae21
```

The source lanes are:

```text
S4 = < rm0^2, um0^2, sigma0^2, eps0^2 |
       rm1^2, um1^2, sigma1^2, eps1^2 >

F  = < S1_new.X, T_new.X, se0, ae20 |
       S1'_new.X, T'_new.X, se1, ae21 >
```

So the complete raw point outputs are:

```text
S0_new  = (S4[2] - S4[3], 2*F[2] + F[3])
S1_new  = (F[0],           S4[0])
T_new   = (F[1],           S4[1])

S0'_new = (S4[6] - S4[7], 2*F[6] + F[7])
S1'_new = (F[4],           S4[4])
T'_new  = (F[5],           S4[5])
```

Recommended implementation for the linear layer:

- Build a dedicated postmix helper rather than calling generic
  `fp2_add_8x1x1w` / `fp2_sub_8x1x1w` several times.
- Compute `2*se + ae2` with `VADD(se, se)` followed by `VADD(..., ae2)`.
- Compute `sigma^2 - eps^2` as `sigma^2 + 2p - eps^2` or `sigma^2 + p -
  eps^2`, following the range expected by the local reduction helper.
- Use `VSHUF(..., 0x4E)` for adjacent 64-bit pair swaps when the physical
  layout keeps `(sigma^2, eps^2)` or `(se, ae2)` inside one 128-bit group.
- Use immediate `VPERM` for fixed 2-lane group moves inside each 256-bit half.
- Use `VMBLEND` masks to assemble the destination layout required by the chosen
  loop-boundary scheme.

This should be a fused `fp8`-limb postmix similar in style to the existing
`fppostmix_8x1w`, with a final carry/reduction step matching the chosen range.

## Scheme 1: Write Back Raw `S` and `vT`

This scheme stores the loop boundary in raw point-coordinate form. The Hadamard
state is not persistent; it is rebuilt inside every iteration.

### Scheme 1 Initial State

Construct once before the loop:

```text
S = < S0.X, S0.Z, S1.X, S1.Z | S0'.X, S0'.Z, S1'.X, S1'.Z >

vT = < T0.X, T0.Z, T0.X, T0.Z | T1.X, T1.Z, T1.X, T1.Z >
```

Here `T0 = T` and `T1 = T'`. `vT` is duplicated so the round can form the two
translated cADD channels without loading `T` twice.

### Scheme 1 Loop

For each bit index `i`, from high to low:

```text
swap = n_i xor n_{i+1}
```

1. Apply the state swap to raw `S`:

```text
if swap:
    <S0.X,  S0.Z>  <-> <S1.X,  S1.Z>
    <S0'.X, S0'.Z> <-> <S1'.X, S1'.Z>
```

`vT` is not swapped. The translated point stays in lanes `(T0.X,T0.Z)` and
`(T1.X,T1.Z)`; only `invD1` and `invD2` change according to `swap`.

2. Convert the swapped raw state into the round Hadamard view:

```text
R = HADAMARD_0(S)
  = < S0-, S0+, S1-, S1+ | S0'-, S0'+, S1'-, S1'+ >

vT_h = HADAMARD_1(vT)
     = < T0+, T0-, T0+, T0- | T1+, T1-, T1+, T1- >
```

The existing `mp2_hadamard_8x1x1w()` helper uses its own plus/minus order. If
that helper is reused, adjust the permute masks around it instead of changing
the logical ladder variables.

3. Construct the common-core multiply inputs from `R` and `vT_h`:

```text
M0_L_h = < R[0], R[1], R[0], R[1] | R[4], R[5], R[4], R[5] >

M0_R_h = < R[3], R[2], vT_h[0], vT_h[1] |
           R[7], R[6], vT_h[4], vT_h[5] >
```

Equivalently:

```text
M0_L_h = < S0-, S0+, S0-, S0+ | S0'-, S0'+, S0'-, S0'+ >
M0_R_h = < S1+, S1-, T0+, T0- | S1'+, S1'-, T1+, T1- >
```

4. Run the common round core:

```text
C, H2, Rout, S4, F <- Common Round Core(M0_L_h, M0_R_h, invD1, invD2)
```

5. Use the linear layer to write back the next raw `S`:

```text
S_next =
< S0_new.X,  S0_new.Z,  S1_new.X,  S1_new.Z |
  S0'_new.X, S0'_new.Z, S1'_new.X, S1'_new.Z >

S_next =
< S4[2] - S4[3], 2*F[2] + F[3], F[0], S4[0] |
  S4[6] - S4[7], 2*F[6] + F[7], F[4], S4[4] >
```

6. Use the same linear-layer outputs to write back the next duplicated `vT`:

```text
vT_next =
< T_new.X,  T_new.Z,  T_new.X,  T_new.Z |
  T'_new.X, T'_new.Z, T'_new.X, T'_new.Z >

vT_next =
< F[1], S4[1], F[1], S4[1] |
  F[5], S4[5], F[5], S4[5] >
```

7. Commit the loop state:

```text
S  <- S_next
vT <- vT_next
```

### Scheme 1 Notes

Scheme 1 has a simple `cswap`: it is an intra-register pair swap inside `S`.
The cost paid every round is rebuilding `R`, `vT_h`, `M0_L_h`, and `M0_R_h`
from raw `S/vT`. The postmix destination is easy to verify because it is the
same raw point layout as the scalar recurrence.

## Scheme 2: Write Back Raw `M0_L` and `M0_R`

This scheme stores the loop boundary in the raw, pre-Hadamard form closest to
the next round's first multiply. The first `M0_L` and `M0_R` are constructed
outside the loop; after that, they must come from the previous round's postmix.

### Scheme 2 Initial State

Construct once before the loop:

```text
M0_L =
< S0.X, S0.Z, S0.X, S0.Z | S0'.X, S0'.Z, S0'.X, S0'.Z >

M0_R =
< S1.X, S1.Z, T0.X, T0.Z | S1'.X, S1'.Z, T1.X, T1.Z >
```

The first half of `M0_R` contains the first ladder's `S1` pair and `T0` pair.
The second half contains the second ladder's `S1'` pair and `T1` pair.

### Scheme 2 Loop

For each bit index `i`, from high to low:

```text
swap = n_i xor n_{i+1}
```

1. Apply the state swap across the two raw register groups.

The goal is:

```text
if swap:
    M0_L S0 lanes       <- old M0_R S1 lanes, duplicated
    M0_R S1 lanes       <- old M0_L S0 lanes
    M0_R T lanes        <- old M0_R T lanes
else:
    M0_L and M0_R stay unchanged
```

Use the low-cost two-register sequence:

```text
S1dup = VPERM(M0_R)

M0_R_new = VMBLEND(first_pair_mask_if_swap, M0_R, M0_L)
M0_L_new = VMBLEND(all_S_lanes_if_swap, M0_L, S1dup)
```

with the logical meaning:

```text
S1dup =
< S1.X, S1.Z, S1.X, S1.Z | S1'.X, S1'.Z, S1'.X, S1'.Z >

M0_R_new =
< select(swap, S0.X,  S1.X),  select(swap, S0.Z,  S1.Z),
  T0.X,                       T0.Z |
  select(swap, S0'.X, S1'.X), select(swap, S0'.Z, S1'.Z),
  T1.X,                       T1.Z >

M0_L_new =
< select(swap, S1.X,  S0.X),  select(swap, S1.Z,  S0.Z),
  select(swap, S1.X,  S0.X),  select(swap, S1.Z,  S0.Z) |
  select(swap, S1'.X, S0'.X), select(swap, S1'.Z, S0'.Z),
  select(swap, S1'.X, S0'.X), select(swap, S1'.Z, S0'.Z) >
```

Here `first_pair_mask_if_swap` covers only the `S1` pair lanes in `M0_R`
(`0,1,4,5` in the logical order). The `T` lanes in `M0_R` are preserved.
`all_S_lanes_if_swap` covers all lanes in `M0_L`, because every lane there is a
duplicate of the current `S0` pair. This uses one permute temporary plus two
masked blends, so the cross-register swap should not be a dominant cost.

After the swap:

```text
M0_L <- M0_L_new
M0_R <- M0_R_new
```

2. Convert the raw `M0_L/M0_R` state into the common-core Hadamard inputs:

```text
M0_L_h = HADAMARD_RAW_L(M0_L)
       = < S0-, S0+, S0-, S0+ | S0'-, S0'+, S0'-, S0'+ >

M0_R_h = HADAMARD_RAW_R(M0_R)
       = < S1+, S1-, T0+, T0- | S1'+, S1'-, T1+, T1- >
```

`HADAMARD_RAW_L` computes `(X-Z, X+Z)` for the duplicated `S0` pairs.
`HADAMARD_RAW_R` computes `(X+Z, X-Z)` for the `S1` and `T` pairs, because the
first multiply wants `S1+`, `S1-`, `T+`, and `T-` in that order.

3. Run the common round core:

```text
C, H2, Rout, S4, F <- Common Round Core(M0_L_h, M0_R_h, invD1, invD2)
```

4. Use the linear layer to write back the next raw `M0_L` directly:

```text
M0_L_next =
< S0_new.X,  S0_new.Z,  S0_new.X,  S0_new.Z |
  S0'_new.X, S0'_new.Z, S0'_new.X, S0'_new.Z >

M0_L_next =
< S4[2] - S4[3], 2*F[2] + F[3],
  S4[2] - S4[3], 2*F[2] + F[3] |
  S4[6] - S4[7], 2*F[6] + F[7],
  S4[6] - S4[7], 2*F[6] + F[7] >
```

5. Use the same linear-layer outputs to write back the next raw `M0_R`
directly:

```text
M0_R_next =
< S1_new.X,  S1_new.Z,  T_new.X,  T_new.Z |
  S1'_new.X, S1'_new.Z, T'_new.X, T'_new.Z >

M0_R_next =
< F[0], S4[0], F[1], S4[1] |
  F[4], S4[4], F[5], S4[5] >
```

6. Commit the loop state:

```text
M0_L <- M0_L_next
M0_R <- M0_R_next
```

### Scheme 2 Notes

Scheme 2 should not reconstruct `S` and `vT` at the loop boundary. The point of
this layout is that the previous round's postmix writes the raw `M0_L/M0_R`
state directly. Reconstructing `S/vT` first would add unnecessary permutes and
would make this scheme collapse back into Scheme 1.

The final linear math is the same as Scheme 1, but the assembly target differs:

```text
Scheme 1 postmix target:
    S_next, vT_next

Scheme 2 postmix target:
    M0_L_next, M0_R_next
```

Scheme 2's swap is more involved than Scheme 1's raw `S` swap, but the proposed
`S1dup`, `M0_R_new`, `M0_L_new` sequence keeps it bounded to one fixed permute
and two blends on the two register groups.

## cDBL Scale Factor

Let:

```text
alpha = (X + Z)^2
beta  = (X - Z)^2
sigma = alpha + beta
eps   = alpha - beta
```

The design computes:

```text
X_design = sigma^2 - eps^2 = 4*alpha*beta
Z_design = 2*sigma*eps + A*eps^2
```

For normalized Montgomery `A24 = (A + 2)/4`, scalar `cDBL` has:

```text
X_cDBL = alpha*beta
Z_cDBL = ((A + 2)/4 * eps + beta) * eps
```

Therefore:

```text
X_design = 4*X_cDBL
Z_design = 4*Z_cDBL
```

This project already tolerates the common cubical `x4` scale in pairing
contexts: the common power cancels in the Weil ratio or in final
exponentiation. The design is valid only for those pairing uses unless a
consumer explicitly accepts the scaled cubical representative.
