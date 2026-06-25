# `xDBLMUL` 2x Schedule Design for LLM / Code Agent

This document specifies a unified naming convention, the original scalar scheduling, and a 2-way AVX-512-oriented vector schedule for the Bernstein-style Montgomery biladder on the Kummer line.

The target operation is ordinary x-only multiscalar multiplication:

```text
xDBLMUL(P, k, Q, l, PQ=P-Q) -> S = kP + lQ on the Kummer line
```

The vectorized design computes two independent instances in parallel:

```text
instance 0: xDBLMUL(P_0, k_0, Q_0, l_0, PQ_0)
instance 1: xDBLMUL(P_1, k_1, Q_1, l_1, PQ_1)
```

The design borrows the `M0_L / M0_R` raw loop-boundary style from the 2x cubical ladder design, but it is **not** cubical pairing arithmetic. It uses ordinary `xADD` with affine difference coordinates `xD`, not `cADD` with inverse difference coordinates `invD`.

---

## 1. Hard naming rules

Use the following names throughout. Do not rename variables between the scalar and vector schedules.

### 1.1 Instance index

```text
j ∈ {0,1}
```

`j=0` is the low half of the vector register. `j=1` is the high half.

Logical lane order is:

```text
lane 0,1,2,3 | lane 4,5,6,7
instance 0   | instance 1
```

Each lane is one `fp2` value. The physical `_SET(...)` order can be little-endian in the implementation; keep this document as the logical layout contract.

### 1.2 Kummer point notation

A Kummer point is:

```text
P = (P.X, P.Z)
```

Projective equivalence is allowed:

```text
(P.X, P.Z) ~ (λP.X, λP.Z)
```

For any point `P`, define:

```text
P+ = P.X + P.Z
P- = P.X - P.Z
```

### 1.3 Canonical scalar-state points

For each instance `j`, the scalar recurrence stores three canonical points:

```text
R0_j, R1_j, R2_j
```

Per bit, the canonical scalar update is:

```text
R0_next_j = DBL_j
R1_next_j = A1_j
R2_next_j = A2_j
```

where:

```text
DBL_j = xDBL(selected point)
A1_j  = first differential addition output
A2_j  = second differential addition output
```

### 1.4 Oriented vector-state points

The vector kernel does not directly store `R0_j, R1_j, R2_j` at the loop boundary. It stores an oriented state:

```text
S0_j, S1_j, T_j
```

They are derived from canonical state and current bit `b1_j[i]`:

```text
S0_j = sel(b1_j[i], R2_j, R0_j)
S1_j = R1_j
T_j  = sel(b1_j[i], R0_j, R2_j)
```

Here:

```text
sel(bit, A, B) = A if bit = 1, otherwise B
```

This convention makes both additions share the same left operand:

```text
A1_j = xADD(S0_j, S1_j; xD1_j)
A2_j = xADD(S0_j, T_j ; xD2_j)
```

The double input is:

```text
q_j = b0_j[i] xor b1_j[i]
U_j = sel(q_j, S1_j, S0_j)
DBL_j = xDBL(U_j)
```

### 1.5 Difference constants

The ordinary xADD uses affine difference coordinates, not inverse coordinates.

For each instance `j`, precompute:

```text
XD1_j[0] = x(B1_j)
XD1_j[1] = x(B2_j)

XD2_j[0] = x(P_j + Q_j)
XD2_j[1] = x(P_j - Q_j) = x(PQ_j)
```

Runtime state bits:

```text
sd1_j ∈ {0,1}
sd2_j ∈ {0,1}
```

Per bit:

```text
sd1_j ^= b1_j[i]
xD1_j = sel(sd1_j, XD1_j[1], XD1_j[0])

xD2_j = sel(sd2_j, XD2_j[1], XD2_j[0])
```

After the round:

```text
sd2_j ^= q_j
```

Important: `xD1_j` and `xD2_j` are affine x-coordinates of the difference points. They are **not** inverses.

---

## 2. Ordinary xADD and scaled xDBL formulas

### 2.1 Ordinary normalized-difference xADD

Given:

```text
A = (A.X, A.Z)
B = (B.X, B.Z)
D = A - B, normalized as D = (xD : 1)
```

Compute:

```text
a = (A.X - A.Z) * (B.X + B.Z)
b = (A.X + A.Z) * (B.X - B.Z)

p = a + b
m = a - b

xADD(A,B;xD).X = p^2
xADD(A,B;xD).Z = xD * m^2
```

This is the ordinary Kummer-line formula specialized to normalized difference point `(xD:1)`. It differs from cubical `cADD`, which multiplies inverse difference coordinates into the X/Z terms. Do not use `invD` in this ordinary `xDBLMUL` design.

### 2.2 Scaled xDBL used by the vector core

For a point `U = (U.X,U.Z)`, define:

```text
alpha = (U.X + U.Z)^2
beta  = (U.X - U.Z)^2
sigma = alpha + beta
eps   = alpha - beta
```

The vector core computes the doubled point as:

```text
DBL.X = sigma^2 - eps^2
DBL.Z = 2*sigma*eps + A*eps^2
```

`A` is the affine Montgomery coefficient in:

```text
y^2 = x^3 + A*x^2 + x
```

This output is a common projective multiple of the usual Montgomery `xDBL_A24` output. Since `xDBLMUL` only needs the final ratio `X/Z`, this scale is safe. Do not use this relaxed representative if the caller needs cubical/pairing projective factors.

If only normalized `A24 = (A+2)/4` is available, compute:

```text
A = 4*A24 - 2
```

If curve coefficients are projective `(A:C)`, either convert to affine `A/C` outside the loop or derive a projective-coefficient version of the postmix. Do not insert `A24` directly into `2*sigma*eps + A*eps^2`.

---

## 3. Original scalar version schedule

This section restates the scalar code scheduling using the unified variable names.

### 3.1 Inputs

For one instance `j`:

```text
P_j  = input point P
Q_j  = input point Q
PQ_j = P_j - Q_j
k_j, l_j = scalars
curve = Montgomery curve coefficient
kbits = fixed bit length
```

Reject if `P_j`, `Q_j`, or `PQ_j` has a zero coordinate that makes the differential formulas invalid.

### 3.2 Recoding

The scalar code derives:

```text
b0_j[i] = r_j[2*i]
b1_j[i] = r_j[2*i+1]
```

for:

```text
i = 0, ..., kbits-1
```

The vector field arithmetic does not need to vectorize this recoding. Recoding remains a constant-time scalar/control-layer step.

The scalar code also derives a final basis-order bit:

```text
sig_j = final sigma[0]
```

and the final output selector determined from original parity of `k_j,l_j`:

```text
out_j = 0 if k_j,l_j are both even
out_j = 1 if exactly one of k_j,l_j is even
out_j = 2 if k_j,l_j are both odd
```

### 3.3 Scalar initialization

Define the ordered basis:

```text
B1_j = sel(sig_j, Q_j, P_j)
B2_j = sel(sig_j, P_j, Q_j)
```

Initialize canonical points:

```text
R0_j = O = (1:0)
R1_j = B1_j
R2_j = xADD(B1_j, B2_j; PQ_j)     // x(P_j + Q_j)
```

The original scalar code starts with `R[2]` as the other basis point, then overwrites it by:

```text
R2_j <- xADD(R1_j, B2_j; PQ_j)
```

After this line, `R2_j` means `P+Q`, not the second basis point.

Initialize difference constants conceptually as:

```text
D1a_j = B1_j
D1b_j = B2_j
D2a_j = R2_j        // P+Q
D2b_j = PQ_j        // P-Q
```

For the vectorized ordinary schedule, store affine x-coordinates instead:

```text
XD1_j[0] = affine_x(D1a_j)
XD1_j[1] = affine_x(D1b_j)
XD2_j[0] = affine_x(D2a_j)
XD2_j[1] = affine_x(D2b_j)

sd1_j = 0
sd2_j = 0
```

If inputs are not already normalized, use batch inversion before the main loop to compute these affine x-coordinates.

### 3.4 Original scalar per-bit recurrence

For:

```text
i = kbits-1 down to 0
```

load:

```text
b0 = b0_j[i]
b1 = b1_j[i]
h  = b0 + b1
q  = b0 xor b1     // same as h & 1
```

The scalar schedule is:

```text
T0_j = xDBL(Rh_j)
```

where:

```text
Rh_j = R0_j if h=0
Rh_j = R1_j if h=1
Rh_j = R2_j if h=2
```

Then:

```text
if b1 = 0:
    A1_j = xADD(R0_j, R1_j; D1a_j)
else:
    swap(D1a_j, D1b_j)
    A1_j = xADD(R1_j, R2_j; D1a_j)

A2_j = xADD(R0_j, R2_j; D2a_j)

if q = 1:
    swap(D2a_j, D2b_j)
```

Commit:

```text
R0_j <- T0_j
R1_j <- A1_j
R2_j <- A2_j
```

### 3.5 Equivalent oriented scalar recurrence

The vector schedule uses this algebraically equivalent form:

```text
S0_j = sel(b1, R2_j, R0_j)
S1_j = R1_j
T_j  = sel(b1, R0_j, R2_j)
q_j  = b0 xor b1
U_j  = sel(q_j, S1_j, S0_j)

A1_j  = xADD(S0_j, S1_j; xD1_j)
A2_j  = xADD(S0_j, T_j ; xD2_j)
DBL_j = xDBL(U_j)

R0_next_j = DBL_j
R1_next_j = A1_j
R2_next_j = A2_j
```

This is the key rewrite that makes two ADDs share the same left operand `S0_j`.

### 3.6 Scalar final output

After all bits:

```text
if out_j = 0: S_j = R0_j
if out_j = 1: S_j = R1_j
if out_j = 2: S_j = R2_j
```

---

## 4. 2x vectorized design overview

The vectorized loop stores oriented states in two raw vectors:

```text
M0_L = duplicated S0 points
M0_R = S1 and T points
```

Logical layout:

```text
M0_L =
< S0_0.X, S0_0.Z, S0_0.X, S0_0.Z |
  S0_1.X, S0_1.Z, S0_1.X, S0_1.Z >

M0_R =
< S1_0.X, S1_0.Z, T_0.X,  T_0.Z  |
  S1_1.X, S1_1.Z, T_1.X,  T_1.Z  >
```

This state is not Hadamard-transformed persistently. Each round forms `M0_L_h` and `M0_R_h`, executes the arithmetic core, and writes the next raw `M0_L/M0_R` directly.

Primary target cost per bit for two instances:

```text
2M8 + 2S8 + linear/blend/postmix
```

where:

```text
M8 = fp2_mul_8x1x1w
S8 = fp2_sqr_8x1x1w
```

---

## 5. Vectorized initialization

### 5.1 Run scalar recoding for each instance

For `j=0,1`, compute:

```text
b0_j[i], b1_j[i]
sig_j
out_j
```

### 5.2 Construct canonical initial points

For `j=0,1`:

```text
B1_j = sel(sig_j, Q_j, P_j)
B2_j = sel(sig_j, P_j, Q_j)

R0_j = O = (1:0)
R1_j = B1_j
R2_j = xADD(B1_j, B2_j; PQ_j)
```

Reject if `R2_j` has a zero coordinate that invalidates later formulas.

### 5.3 Precompute normalized difference constants

For `j=0,1`:

```text
XD1_j[0] = affine_x(B1_j)
XD1_j[1] = affine_x(B2_j)
XD2_j[0] = affine_x(R2_j)
XD2_j[1] = affine_x(PQ_j)

sd1_j = 0
sd2_j = 0
```

`affine_x(X:Z) = X/Z`. If all points are already `(x:1)`, this is free. Otherwise, batch the inversions across both instances.

### 5.4 Build initial oriented state

Let:

```text
i0 = kbits - 1
```

For `j=0,1`:

```text
S0_j = sel(b1_j[i0], R2_j, R0_j)
S1_j = R1_j
T_j  = sel(b1_j[i0], R0_j, R2_j)
```

Pack:

```text
M0_L =
< S0_0.X, S0_0.Z, S0_0.X, S0_0.Z |
  S0_1.X, S0_1.Z, S0_1.X, S0_1.Z >

M0_R =
< S1_0.X, S1_0.Z, T_0.X,  T_0.Z  |
  S1_1.X, S1_1.Z, T_1.X,  T_1.Z  >
```

---

## 6. Vectorized per-bit schedule

For:

```text
i = kbits-1 down to 0
```

execute the following schedule.

### 6.1 Select control bits and difference constants

For `j=0,1`:

```text
b0_j = b0_j[i]
b1_j = b1_j[i]
q_j  = b0_j xor b1_j

sd1_j ^= b1_j
xD1_j = sel(sd1_j, XD1_j[1], XD1_j[0])

xD2_j = sel(sd2_j, XD2_j[1], XD2_j[0])
```

Do not update `sd2_j` yet. `xD2_j` must be selected before the `D2` state toggle, matching the original scalar order.

### 6.2 Build Hadamard views

From raw state:

```text
M0_L = < S0_0.X, S0_0.Z, S0_0.X, S0_0.Z |
         S0_1.X, S0_1.Z, S0_1.X, S0_1.Z >

M0_R = < S1_0.X, S1_0.Z, T_0.X, T_0.Z |
         S1_1.X, S1_1.Z, T_1.X, T_1.Z >
```

compute:

```text
M0_L_h =
< S0_0-, S0_0+, S0_0-, S0_0+ |
  S0_1-, S0_1+, S0_1-, S0_1+ >

M0_R_h =
< S1_0+, S1_0-, T_0+, T_0- |
  S1_1+, S1_1-, T_1+, T_1- >
```

`M0_L_h` uses `(X-Z, X+Z)`. `M0_R_h` uses `(X+Z, X-Z)`.

### 6.3 Round M8-0: ADD pre-products

Compute:

```text
C = fp2_mul_8x1x1w(M0_L_h, M0_R_h)
```

Logical result:

```text
C = < r00, r01, u00, u01 | r10, r11, u10, u11 >
```

where:

```text
r00 = S0_0- * S1_0+
r01 = S0_0+ * S1_0-
u00 = S0_0- * T_0+
u01 = S0_0+ * T_0-

r10 = S0_1- * S1_1+
r11 = S0_1+ * S1_1-
u10 = S0_1- * T_1+
u11 = S0_1+ * T_1-
```

### 6.4 Product Hadamard

Compute:

```text
rp0 = r00 + r01
rm0 = r00 - r01
up0 = u00 + u01
um0 = u00 - u01

rp1 = r10 + r11
rm1 = r10 - r11
up1 = u10 + u11
um1 = u10 - u11
```

Pack the logical view:

```text
H2 = < rp0, rm0, up0, um0 | rp1, rm1, up1, um1 >
```

### 6.5 Select double input in Hadamard domain

For `j=0,1`:

```text
Uplus_j  = sel(q_j, S1_j+, S0_j+)
Uminus_j = sel(q_j, S1_j-, S0_j-)
```

The needed values are already in the Hadamard views:

```text
S0_j+ and S0_j- come from M0_L_h
S1_j+ and S1_j- come from M0_R_h
```

Use mask blend, not table lookup.

### 6.6 Round S8-0: ADD X squares and DBL alpha/beta

Construct:

```text
Rin = < rp0, up0, Uplus_0, Uminus_0 |
        rp1, up1, Uplus_1, Uminus_1 >
```

Compute:

```text
Rout = fp2_sqr_8x1x1w(Rin)
```

Logical result:

```text
Rout =
< rp0^2, up0^2, alpha0, beta0 |
  rp1^2, up1^2, alpha1, beta1 >
```

where:

```text
alpha_j = Uplus_j^2
beta_j  = Uminus_j^2
```

Then compute:

```text
sigma0 = alpha0 + beta0
eps0   = alpha0 - beta0

sigma1 = alpha1 + beta1
eps1   = alpha1 - beta1
```

### 6.7 Round S8-1: ADD Z squares and DBL postmix squares

Construct:

```text
Sin = < rm0, um0, sigma0, eps0 |
        rm1, um1, sigma1, eps1 >
```

Compute:

```text
S4 = fp2_sqr_8x1x1w(Sin)
```

Logical result:

```text
S4 =
< rm0^2, um0^2, sigma0^2, eps0^2 |
  rm1^2, um1^2, sigma1^2, eps1^2 >
```

### 6.8 Round M8-1: ordinary xADD difference multiplications and DBL postmix multiplications

Construct:

```text
M1_L =
< xD1_0, xD2_0, sigma0, A |
  xD1_1, xD2_1, sigma1, A >

M1_R =
< rm0^2, um0^2, eps0, eps0^2 |
  rm1^2, um1^2, eps1, eps1^2 >
```

Compute:

```text
F = fp2_mul_8x1x1w(M1_L, M1_R)
```

Logical result:

```text
F =
< A1_0.Z, A2_0.Z, se0, ae20 |
  A1_1.Z, A2_1.Z, se1, ae21 >
```

where:

```text
A1_0.Z = xD1_0 * rm0^2
A2_0.Z = xD2_0 * um0^2
se0    = sigma0 * eps0
ae20   = A * eps0^2

A1_1.Z = xD1_1 * rm1^2
A2_1.Z = xD2_1 * um1^2
se1    = sigma1 * eps1
ae21   = A * eps1^2
```

The ADD X coordinates come from `Rout`:

```text
A1_0.X = Rout[0] = rp0^2
A2_0.X = Rout[1] = up0^2

A1_1.X = Rout[4] = rp1^2
A2_1.X = Rout[5] = up1^2
```

### 6.9 Construct canonical round outputs

For instance 0:

```text
DBL_0.X = S4[2] - S4[3]
DBL_0.Z = 2*F[2] + F[3]

A1_0 = (Rout[0], F[0])
A2_0 = (Rout[1], F[1])
```

For instance 1:

```text
DBL_1.X = S4[6] - S4[7]
DBL_1.Z = 2*F[6] + F[7]

A1_1 = (Rout[4], F[4])
A2_1 = (Rout[5], F[5])
```

Canonical next states are:

```text
R0_next_j = DBL_j
R1_next_j = A1_j
R2_next_j = A2_j
```

### 6.10 Update D2 states

After using `xD2_j`, update:

```text
sd2_j ^= q_j
```

### 6.11 Orient next loop state

Let:

```text
next_b1_j = b1_j[i-1] if i > 0, otherwise 0
```

The final `otherwise 0` forces the loop boundary after the last bit to be canonical, which simplifies extraction.

For `j=0,1`:

```text
S0_next_j = sel(next_b1_j, R2_next_j, R0_next_j)
S1_next_j = R1_next_j
T_next_j  = sel(next_b1_j, R0_next_j, R2_next_j)
```

### 6.12 Write next raw loop boundary directly

Pack directly into next raw vectors:

```text
M0_L_next =
< S0_next_0.X, S0_next_0.Z, S0_next_0.X, S0_next_0.Z |
  S0_next_1.X, S0_next_1.Z, S0_next_1.X, S0_next_1.Z >

M0_R_next =
< S1_next_0.X, S1_next_0.Z, T_next_0.X, T_next_0.Z |
  S1_next_1.X, S1_next_1.Z, T_next_1.X, T_next_1.Z >
```

Then commit:

```text
M0_L <- M0_L_next
M0_R <- M0_R_next
```

Do not reconstruct a separate persistent `S/vT` state. The point of this layout is that the postmix writes exactly the next round's raw `M0_L/M0_R` state.

---

## 7. Final extraction

Because the last round uses:

```text
next_b1_j = 0
```

final loop state is canonical:

```text
M0_L =
< R0_0.X, R0_0.Z, R0_0.X, R0_0.Z |
  R0_1.X, R0_1.Z, R0_1.X, R0_1.Z >

M0_R =
< R1_0.X, R1_0.Z, R2_0.X, R2_0.Z |
  R1_1.X, R1_1.Z, R2_1.X, R2_1.Z >
```

Extract:

```text
R0_0 = (M0_L[0], M0_L[1])
R1_0 = (M0_R[0], M0_R[1])
R2_0 = (M0_R[2], M0_R[3])

R0_1 = (M0_L[4], M0_L[5])
R1_1 = (M0_R[4], M0_R[5])
R2_1 = (M0_R[6], M0_R[7])
```

Then:

```text
S_j = R0_j if out_j = 0
S_j = R1_j if out_j = 1
S_j = R2_j if out_j = 2
```

---

## 8. Pseudocode summary

```text
xDBLMUL2_vec(P[2], Q[2], PQ[2], k[2], l[2], curve, kbits):

    for j in {0,1}:
        reject invalid zero-coordinate inputs

        recode(k[j], l[j]) -> b0_j[], b1_j[], sig_j, out_j

        B1_j = sel(sig_j, Q[j], P[j])
        B2_j = sel(sig_j, P[j], Q[j])

        R0_j = O
        R1_j = B1_j
        R2_j = xADD(B1_j, B2_j; PQ[j])
        reject invalid R2_j

        XD1_j[0] = affine_x(B1_j)
        XD1_j[1] = affine_x(B2_j)
        XD2_j[0] = affine_x(R2_j)
        XD2_j[1] = affine_x(PQ[j])

        sd1_j = 0
        sd2_j = 0

    i0 = kbits - 1

    for j in {0,1}:
        S0_j = sel(b1_j[i0], R2_j, R0_j)
        S1_j = R1_j
        T_j  = sel(b1_j[i0], R0_j, R2_j)

    M0_L = pack_dup(S0_0, S0_1)
    M0_R = pack(S1_0, T_0, S1_1, T_1)

    for i = kbits-1 down to 0:

        for j in {0,1}:
            b0_j = b0_j[i]
            b1_j = b1_j[i]
            q_j  = b0_j xor b1_j

            sd1_j ^= b1_j
            xD1_j = sel(sd1_j, XD1_j[1], XD1_j[0])
            xD2_j = sel(sd2_j, XD2_j[1], XD2_j[0])

        M0_L_h = HADAMARD_RAW_L(M0_L)
        M0_R_h = HADAMARD_RAW_R(M0_R)

        C = MUL8(M0_L_h, M0_R_h)
        H2 = PRODUCT_HADAMARD(C)

        Uplus_0  = sel(q_0, S1_0+, S0_0+)
        Uminus_0 = sel(q_0, S1_0-, S0_0-)
        Uplus_1  = sel(q_1, S1_1+, S0_1+)
        Uminus_1 = sel(q_1, S1_1-, S0_1-)

        Rout = SQR8(<rp0, up0, Uplus_0, Uminus_0 |
                     rp1, up1, Uplus_1, Uminus_1>)

        sigma0 = Rout[2] + Rout[3]
        eps0   = Rout[2] - Rout[3]
        sigma1 = Rout[6] + Rout[7]
        eps1   = Rout[6] - Rout[7]

        S4 = SQR8(<rm0, um0, sigma0, eps0 |
                   rm1, um1, sigma1, eps1>)

        F = MUL8(<xD1_0, xD2_0, sigma0, A |
                  xD1_1, xD2_1, sigma1, A>,
                 <S4[0], S4[1], eps0, S4[3] |
                  S4[4], S4[5], eps1, S4[7]>)

        DBL_0 = (S4[2] - S4[3], 2*F[2] + F[3])
        A1_0  = (Rout[0], F[0])
        A2_0  = (Rout[1], F[1])

        DBL_1 = (S4[6] - S4[7], 2*F[6] + F[7])
        A1_1  = (Rout[4], F[4])
        A2_1  = (Rout[5], F[5])

        for j in {0,1}:
            sd2_j ^= q_j

            next_b1_j = b1_j[i-1] if i > 0 else 0

            R0_next_j = DBL_j
            R1_next_j = A1_j
            R2_next_j = A2_j

            S0_next_j = sel(next_b1_j, R2_next_j, R0_next_j)
            S1_next_j = R1_next_j
            T_next_j  = sel(next_b1_j, R0_next_j, R2_next_j)

        M0_L = pack_dup(S0_next_0, S0_next_1)
        M0_R = pack(S1_next_0, T_next_0, S1_next_1, T_next_1)

    extract final R0_j,R1_j,R2_j from M0_L,M0_R

    for j in {0,1}:
        S[j] = final_select(R0_j,R1_j,R2_j,out_j)

    return S[0], S[1]
```

---

## 9. Implementation constraints

### 9.1 Do not use cubical inverse constants

Do not construct:

```text
M1_L = < invD1, invD2, sigma, A | ... >
M1_R = < rp^2,  up^2,  eps,   eps^2 | ... >
```

That is the cubical `cADD` schedule.

For ordinary `xDBLMUL`, use:

```text
M1_L = < xD1, xD2, sigma, A | ... >
M1_R = < rm^2, um^2, eps,   eps^2 | ... >
```

and take ADD X coordinates from the previous square:

```text
A1.X = rp^2
A2.X = up^2
```

### 9.2 Avoid secret-dependent memory accesses

`XD1_j[sd1_j]` and `XD2_j[sd2_j]` must be implemented as constant-time selects:

```text
xD = ct_select(mask, XD[1], XD[0])
```

not as secret-dependent array indexing.

### 9.3 Keep raw loop boundary

The recommended persistent state is:

```text
M0_L, M0_R
```

Do not persist a separate `S/vT` and rebuild `M0_L/M0_R` from it every round. The postmix should assemble the next `M0_L/M0_R` directly.

### 9.4 Fuse the linear postmix

Make a dedicated postmix helper for:

```text
DBL.X = sigma^2 - eps^2
DBL.Z = 2*se + ae2
```

and for packing:

```text
M0_L_next, M0_R_next
```

Avoid multiple generic add/sub/permute passes. Use fixed shuffles, pair-block duplicates, and mask blends only where needed.

### 9.5 Cost target

For two instances per bit:

```text
M8-0: ADD pre-products
S8-0: ADD X squares + DBL alpha/beta
S8-1: ADD Z squares + DBL sigma/eps squares
M8-1: ADD Z difference multiplications + DBL postmix multiplications
```

Target:

```text
2M8 + 2S8 + low-cost linear/blend/postmix
```

### 9.6 4x fallback

If using `fp2_*_4x2x1w` instead of `fp2_*_8x1x1w`, the scaled-DBL schedule splits naturally into:

```text
4M4 + 4S4 per two xDBLMUL bits
```

A standard `A24`-based DBL variant may reduce one S4:

```text
4M4 + 3S4 + 2Mc
```

but introduces a more serial `A24*e` and `e*(...)` dependency. Benchmark before replacing the scaled DBL schedule.

---

## 10. Validation checklist

Use this checklist when implementing or asking an LLM/code agent to implement the design.

1. Recoding agrees with scalar `xDBLMUL_bounded`.
2. `B1_j/B2_j` selection uses final `sig_j` exactly as scalar code.
3. `R2_j` after initialization is `x(P+Q)`, not the second basis point.
4. `XD1/XD2` store affine `xD`, not `xD^{-1}`.
5. `sd1_j` toggles before selecting `xD1_j`.
6. `sd2_j` toggles after using `xD2_j`.
7. `S0/S1/T` orientation uses the current `b1_j[i]`.
8. `U_j = sel(q_j, S1_j, S0_j)` with `q_j=b0_j xor b1_j`.
9. ADD X coordinates come from `rp^2/up^2`.
10. ADD Z coordinates are `xD1*rm^2` and `xD2*um^2`.
11. DBL uses affine `A`, not `A24`.
12. Final round forces `next_b1_j=0` to make extraction canonical.
13. Final output selector matches original scalar parity cases.
14. No per-round AoS/SoA conversion.
15. No secret-dependent table lookup for difference constants.
16. No use of cubical `invD` unless intentionally switching to pairing/cubical arithmetic.

---

## 11. Minimal prompt for another LLM

Use the following prompt fragment to instruct another LLM/code agent:

```text
Implement the 2-way ordinary xDBLMUL vector schedule exactly as specified.
Use persistent raw loop-boundary vectors M0_L and M0_R.
Do not implement cubical cADD; use ordinary normalized-difference xADD.
Therefore the final multiply lanes for ADD must be xD1*rm^2 and xD2*um^2,
not invD1*rp^2 and invD2*up^2.
Keep variable names R0,R1,R2,S0,S1,T,U,A1,A2,DBL,b0,b1,q,sd1,sd2,XD1,XD2.
The round target is 2M8+2S8 per two xDBLMUL instances.
Use affine Montgomery A in scaled DBL postmix: DBL=(sigma^2-eps^2, 2*sigma*eps + A*eps^2).
Force next_b1=0 in the last round so final M0_L/M0_R extraction is canonical.
```
