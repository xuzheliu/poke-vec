# Splitting Step Plan

Updated: 2026-05-22

This note records a candidate AVX-512IFMA schedule for the
`GetIndexSplitting` part of the final HD splitting step.  The filename keeps
the requested local spelling.  The scalar oracle remains
`src/hd/ref/hdx/theta_isogenies.c:splitting_comput()`.

The scope here is only the zero-index search:

```text
U_{i,j} = sum_t chi_i(t) * A_t * A_{j xor t}
```

for the ten even indices used by the SQIsign splitting test.  The later matrix
selection and application can stay as a separate step.

## Algebraic Shape

Let the final theta-null point be:

```text
A = (a, b, c, d)
```

The ten candidates tested by `GetIndexSplitting` are:

```text
U00 = a^2 + b^2 + c^2 + d^2
U01 = 2(ab + cd)
U02 = 2(ac + bd)
U03 = 2(ad + bc)

U10 = a^2 - b^2 + c^2 - d^2
U12 = 2(ac - bd)

U20 = a^2 + b^2 - c^2 - d^2
U21 = 2(ab - cd)

U30 = a^2 - b^2 - c^2 + d^2
U33 = 2(ad - bc)
```

The multiplication information is only:

```text
a^2, b^2, c^2, d^2, ab, ac, ad, bc, bd, cd
```

There are six unique cross products, so a direct `fp2_mul_8x1x1w` cross-product
schedule cannot fill all eight lanes without repeating work.  A better 1x
schedule uses two full `fp2_sqr_8x1x1w` calls and recovers the cross products
by pair differences.

## Two Full S8 Inputs

Use logical channels 7..0 consistently with the existing `vfp2_t` notes.  The
exact physical `_SET(...)` order should be chosen at implementation time to
minimize permutations around the existing helpers.

First square:

```text
X0 = [a, b, c, d, a+b, a-b, c+d, c-d]
Y0 = S8(X0)
   = [a2, b2, c2, d2, apb2, amb2, cpd2, cmd2]
```

Second square:

```text
X1 = [a+c, a-c, b+d, b-d, a+d, a-d, b+c, b-c]
Y1 = S8(X1)
   = [apc2, amc2, bpd2, bmd2, apd2, amd2, bpc2, bmc2]
```

Both `S8` calls are fully occupied.  No dummy lane is required in the expensive
field-square layer.

## Register-Resident Combination

The combination layer can stay in `vfp2_t` registers.  It only needs lane
permutations, `fp2_add_8x1x1w`, `fp2_sub_8x1x1w`, and blends.  It should not
unpack to scalar just to add and subtract.

### Candidates From Y0

From the low half of `Y0`:

```text
p0 = a2 + b2
p1 = a2 - b2
p2 = c2 + d2
p3 = c2 - d2

U00 = p0 + p2
U10 = p1 + p3
U20 = p0 - p2
U30 = p1 - p3
```

From the high half of `Y0`:

```text
ab4 = apb2 - amb2 = 4ab
cd4 = cpd2 - cmd2 = 4cd

V01 = ab4 + cd4 = 4(ab + cd) = 2 * U01
V21 = ab4 - cd4 = 4(ab - cd) = 2 * U21
```

`V01` and `V21` are scaled versions of `U01` and `U21`.  This is fine for
`GetIndexSplitting`, because only zero/nonzero status is used and the field has
odd characteristic.

A practical lane target for the first result vector is:

```text
C0 = [U00, U10, U20, U30, V01, V21, scratch, scratch]
```

The `scratch` lanes can be overwritten by the `Y1` combination before the final
zero-mask check.

### Candidates From Y1

Pair differences give the remaining cross terms:

```text
ac4 = apc2 - amc2 = 4ac
bd4 = bpd2 - bmd2 = 4bd
ad4 = apd2 - amd2 = 4ad
bc4 = bpc2 - bmc2 = 4bc
```

Then:

```text
V02 = ac4 + bd4 = 4(ac + bd) = 2 * U02
V12 = ac4 - bd4 = 4(ac - bd) = 2 * U12
V03 = ad4 + bc4 = 4(ad + bc) = 2 * U03
V33 = ad4 - bc4 = 4(ad - bc) = 2 * U33
```

The final candidate packing can be:

```text
C0 = [U00, U10, U20, U30, V01, V21, V02, V12]
C1 = [V03, V33, unused, unused, unused, unused, unused, unused]
```

Only the first two lanes of `C1` are logically live.  This is not expensive:
the expensive multiplication/square work was already fully occupied, and the
tail only affects add/sub/permutation and zero-mask handling.

### Butterfly Sketch

The shape mirrors existing helpers such as `theta_pair_hadamard_8x1x1w()`:

1. use `VPERMV` to align paired lanes;
2. compute pair sums and differences with `fp2_add_8x1x1w` and
   `fp2_sub_8x1x1w`;
3. use a second pair alignment for the 4-point low-half Hadamard and the
   two cross-term butterflies;
4. use `VMBLEND` or a final `VPERMV` to place the candidates into `C0` and
   `C1`.

A reasonable post-square cost target is:

```text
Y0 combination: about 4 vector fp2 add/sub ops plus lane permutations/blends
Y1 combination: about 3 vector fp2 add/sub ops plus lane permutations/blends
Total:          about 7 vector fp2 add/sub ops after the two S8 calls
```

The exact permutation count depends on the chosen channel order for `X0`,
`X1`, `C0`, and `C1`, but no scalar extraction is required before the final
zero-mask stage.

## Scalar-Side Combination Cost Estimate

For comparison, suppose the two `S8` results are converted back to scalar-side
values and all ten `U_{i,j}` are formed by scalar additions/subtractions.

The shared arithmetic work is still:

```text
2 * fp2_sqr_8x1x1w
```

The scalar-side path then adds data movement and scalar arithmetic:

```text
Extract Y0 and Y1:
    16 fp2 lanes
    each fp2 lane has re/im and 9 RADIX-52 limbs
    about 16 * 2 * 9 = 288 lane extracts or stores

If converted all the way to ref fp2_t:
    16 RADIX-52 -> RADIX-64 fp2 conversions before combining
    plus any conversions needed for zero tests or later consumers

Scalar combination:
    8 fp2 add/sub for U00, U10, U20, U30
    4 fp2 add/sub for V01, V21
    8 fp2 add/sub for V02, V12, V03, V33
    about 20 scalar fp2 add/sub total

Zero tests:
    10 scalar fp2 zero checks
```

If the scalar side stays in temporary `fp2_52t` values, the conversion cost is
lower than full ref `fp2_t` conversion, but the extraction cost and the 20
scalar `fp2` add/sub operations remain.  If it converts to ref `fp2_t`, the
conversion overhead likely dominates the whole splitting-index search.

The register-resident path avoids extracting the 16 squared lanes before the
combination layer.  It pays roughly seven vector `fp2` add/sub operations and
per-limb permutations/blends instead.  This is the better default when the
surrounding HD optimized chain already keeps the theta-null point in RADIX-52
vector form.

## Register-Side Zero Selection

After packing the ten candidates into `C0` and `C1`, the zero search can also
stay register-side.  For each candidate vector, OR together all real and
imaginary RADIX-52 limb registers:

```text
acc = C.re[0] | C.im[0]
for k = 1..8:
    acc |= C.re[k] | C.im[k]
zero_mask = cmpeq_epi64_mask(acc, 0)
```

The resulting AVX-512 lane mask has one bit per `fp2` lane.  Because `C1` has
unused zero lanes, mask it with `0xc0` before interpreting it.

The candidate packing is not the reference enumeration order, so build a small
10-bit scalar mask in the `splitting_comput()` order:

```text
bit 0 = C0 lane 7 = U00
bit 1 = C0 lane 3 = U01
bit 2 = C0 lane 1 = U02
bit 3 = C1 lane 7 = U03
bit 4 = C0 lane 6 = U10
bit 5 = C0 lane 0 = U12
bit 6 = C0 lane 5 = U20
bit 7 = C0 lane 2 = U21
bit 8 = C0 lane 4 = U30
bit 9 = C1 lane 6 = U33
```

Then `ctz(mask)` returns the same first-zero index as the reference loop.  This
adds only 18 vector ORs, 2 vector compares, a few scalar bit operations, and no
RADIX-52 to RADIX-64 conversion.  If a future SQIsign-style unique-zero rule is
needed, replace `ctz(mask)` with a popcount check plus `ctz(mask)`.

## Suggested Acceptance Checks

1. Compare `C0` and `C1` zero flags against scalar `splitting_comput()` for
   the same theta-null point.
2. Check both current first-hit behavior and the newer unique-zero-index rule:
   current ref semantics return the first zero candidate, while newer SQIsign
   text requires exactly one zero candidate.
3. Keep scaled cross candidates as zero-test-only values.  Do not feed `V01`,
   `V21`, `V02`, `V12`, `V03`, or `V33` to later code as exact unscaled
   `U_{i,j}` values unless they are explicitly rescaled.

## Applying The Splitting Matrix To One Theta Point

After `GetIndexSplitting` returns `(i, j)`, the chain wrapper must select the
same splitting matrix `M` as the scalar oracle and apply it before any
theta-product conversion:

```text
B0        = M * current_null_point
P_product = M * P
```

This note deliberately does not define a standalone `apply_M` kernel.  For the
first optimized chain, the matrix application should be an inline wrapper
schedule at the final splitting boundary.  The selected matrix coefficients can
be materialized as packed fp2 constants, and the same schedule can be reused for
the final null point and for each of the six evaluated theta points.

For one logical theta point

```text
P = (x, y, z, t)
Q = M * P = (q0, q1, q2, q3)
```

use two `fp2_mul_8x1x1w` calls.  The first packed multiply covers rows 0 and 1
of the 4-by-4 matrix:

```text
L01  channels 7..0 = m00, m01, m02, m03, m10, m11, m12, m13
R01  channels 7..0 = x,   y,   z,   t,   x,   y,   z,   t
P01 = L01 * R01
     channels 7..0 = m00*x, m01*y, m02*z, m03*t,
                     m10*x, m11*y, m12*z, m13*t

q0 = P01[7] + P01[6] + P01[5] + P01[4]
q1 = P01[3] + P01[2] + P01[1] + P01[0]
```

The second packed multiply covers rows 2 and 3:

```text
L23  channels 7..0 = m20, m21, m22, m23, m30, m31, m32, m33
R23  channels 7..0 = x,   y,   z,   t,   x,   y,   z,   t
P23 = L23 * R23
     channels 7..0 = m20*x, m21*y, m22*z, m23*t,
                     m30*x, m31*y, m32*z, m33*t

q2 = P23[7] + P23[6] + P23[5] + P23[4]
q3 = P23[3] + P23[2] + P23[1] + P23[0]
```

The add tree can use vector fp2 add/sub operations after lane alignment.  No
RADIX-52 to scalar `theta_point_t` conversion is needed between matrix
application and `theta_to_product_1x4x2x1w()` /
`theta_product_point_to_montgomery_*()`.

For a `theta_point_2x52_t` slot, repeat this same two-multiply schedule for
each logical point in the slot.  This keeps the final chain boundary simple:
one logical point costs two `fp2_mul_8x1x1w` calls, one 2x slot costs four
calls, and the six final evaluated points cost twelve calls total.  The final
null point adds two more calls before `theta_to_product_1x4x2x1w()`.

## Theta Product Structure To Elliptic Product

The final splitting step also needs the inverse direction from the product
theta structure back to the two elliptic curves.  The scalar oracle is
`src/hd/ref/hdx/theta_isogenies.c:theta_product_structure_to_elliptic_product()`.
For a theta-null point

```text
0_A = (x, y, z, t)
```

the reference only uses the coordinate pairs `(x, y)` and `(y, t)`:

```text
C1 = (x^2 + y^2)(x^2 - y^2)
A1 = -((x^2 + y^2)^2 + (x^2 - y^2)^2)

C2 = (y^2 + t^2)(y^2 - t^2)
A2 = -((y^2 + t^2)^2 + (y^2 - t^2)^2)
```

Use the equivalent fourth-power form for the optimized low-latency path:

```text
C1 = x^4 - y^4
A1 = -2(x^4 + y^4)

C2 = y^4 - t^4
A2 = -2(y^4 + t^4)
```

This shape has exactly four live `fp2` values.  The preferred kernel should
therefore use the existing `fp2_*_4x2x1w` interface instead of `8x1x1w` with
four dummy lanes.

```text
INPUT  A   : V(x, y, z, t) in 4x2x1w layout
OUTPUT out : V(A1, C1, A2, C2) in 4x2x1w layout
```

A candidate C interface is:

```text
void theta_to_product_1x4x2x1w(fp8_52 *out, const fp8_52 *A);
```

The arithmetic schedule is:

```text
Q = S4(A)                  // x2 | y2 | z2 | t2
R = S4(Q)                  // x4 | y4 | z4 | t4

L = x4 | x4 | y4 | y4
M = y4 | y4 | t4 | t4

sum  = L + M               // x4+y4 | x4+y4 | y4+t4 | y4+t4
diff = L - M               // x4-y4 | x4-y4 | y4-t4 | y4-t4

out = -2*sum_xy | diff_xy | -2*sum_yt | diff_yt
    = A1       | C1      | A2        | C2
```

The expensive part is only:

```text
2 * fp2_sqr_4x2x1w
0 * fp2_mul_4x2x1w
0 inversions
```

The rest is lane permutation, blend, and `fp2_add_4x2x1w` /
`fp2_sub_4x2x1w`.  Keep the kernel in RADIX-52 form.  If a caller starts from
`theta_point_2x52_t` or needs scalar `theta_couple_curve_t` output, do the
layout conversion at the wrapper boundary:

```text
wrapper: pack V(x, y, z, t)
kernel : theta_to_product_1x4x2x1w()
wrapper: unpack A1, C1, A2, C2 only if scalar curves are required
```

Do not hide 8x1x1w-to-4x2x1w repacking or RADIX-52-to-RADIX-64 conversion
inside the low-latency arithmetic kernel.  Compare against the scalar oracle
only after canonical field conversion.


## Theta Product Point To Montgomery Point

The final point-conversion kernel must use the same product-frame convention as
`theta_to_product_1x4x2x1w()` above and the scalar reference
`theta_point_to_montgomery_point()`.  For the product theta point

```text
P = (x, y, z, t)
```

and the product theta-null point

```text
0_A = (a, b, c, d)
```

do not introduce new names for the same coordinates just for readability.  The
comments at each packing site should state which coordinates are paired.  In
the current repo convention, the two Montgomery factors are extracted from the
coordinate pairs `(a,b)` with `(x,y)` and `(b,d)` with `(y,t)`:

```text
X1 = b*x + a*y
Z1 = a*y - b*x

X2 = d*y + b*t
Z2 = b*t - d*y
```

This intentionally matches `theta_product_structure_to_elliptic_product()`,
where the first Montgomery curve is built from `(a,b)` and the second from
`(b,d)`.  Do not use the SQIsign presentation that pairs `(a,c)` with `(z,x)`
and `(a,b)` with `(y,x)` unless the whole splitting/product frame is converted
at the wrapper boundary.

### Scalar Oracle

The scalar oracle is:

```text
src/hd/ref/hdx/theta_isogenies.c:theta_point_to_montgomery_point()
```

It computes:

```text
P12->P1.x = A.null_point.y * P.x + A.null_point.x * P.y
P12->P1.z = A.null_point.x * P.y - A.null_point.y * P.x

P12->P2.x = A.null_point.t * P.y + A.null_point.y * P.t
P12->P2.z = A.null_point.y * P.t - A.null_point.t * P.y
```

A vector test should pack the same scalar `P` and `A`, run the vector kernel,
unpack `X1,Z1,X2,Z2`, convert RADIX-52 outputs back to the scalar field
representation, and compare projective Montgomery points with cross-products.
Do not compare RADIX-52 and RADIX-64 limbs directly.

### 2x Layout

`2x` should follow the same one-register-group shape as
`theta_generic_eval_2x()`.  One `vfp2_t` has exactly enough lanes for two
points:

```text
P.c channels 7..0 = x0, y0, z0, t0, x1, y1, z1, t1
A.c channels 7..0 = a0, b0, c0, d0, a1, b1, c1, d1
```

Only `x`, `y`, `t`, `a`, `b`, and `d` are live for this conversion; `z` and
`c` are carried as normal theta coordinates but are not consumed by the current
product-frame formula.

The packed multiplication operands should produce:

```text
left  = b0, a0, d0, b0, b1, a1, d1, b1
right = x0, y0, y0, t0, x1, y1, y1, t1
prod  = bx0, ay0, dy0, bt0, bx1, ay1, dy1, bt1
```

Then each point uses pairwise butterfly operations:

```text
X1 = bx + ay
Z1 = ay - bx
X2 = dy + bt
Z2 = bt - dy
```

The natural output layout is:

```text
out.c channels 7..0 = X1_0, Z1_0, X2_0, Z2_0, X1_1, Z1_1, X2_1, Z2_1
```

### 4x Layout

`4x` should follow the `theta_generic_eval_4x()` layout style and use
`fp2_*_8x1x1w`, not the `fp2_*_4x2x1w` data flow used by
`theta_to_product_1x4x2x1w()`.  The point-conversion formula needs four
products per point, so two `vfp2_t` multiplication groups are the direct fit:

```text
P.xy channels 7..0 = x0, y0, x1, y1, x2, y2, x3, y3
P.zt channels 7..0 = z0, t0, z1, t1, z2, t2, z3, t3

A.xy channels 7..0 = a0, b0, a1, b1, a2, b2, a3, b3
A.zt channels 7..0 = c0, d0, c1, d1, c2, d2, c3, d3
```

The first multiplication group computes `bx` and `ay` for all four points:

```text
left_x1z1  = b0, a0, b1, a1, b2, a2, b3, a3
right_x1z1 = x0, y0, x1, y1, x2, y2, x3, y3
prod_x1z1  = bx0, ay0, bx1, ay1, bx2, ay2, bx3, ay3
```

The second multiplication group computes `dy` and `bt` for all four points:

```text
left_x2z2  = d0, b0, d1, b1, d2, b2, d3, b3
right_x2z2 = y0, t0, y1, t1, y2, t2, y3, t3
prod_x2z2  = dy0, bt0, dy1, bt1, dy2, bt2, dy3, bt3
```

Then apply the same pairwise butterfly:

```text
out.p1_xz channels 7..0 = X1_0, Z1_0, X1_1, Z1_1, X1_2, Z1_2, X1_3, Z1_3
out.p2_xz channels 7..0 = X2_0, Z2_0, X2_1, Z2_1, X2_2, Z2_2, X2_3, Z2_3
```

This keeps `4x` in the same `vfp2_t` family as generic eval.  It also avoids a
layout detour through `fp8_52` unless the caller already starts from a
`4x2x1w` curve-side path.

A direct `4x2x1w` comparison kernel is useful for that second case:

```text
theta_product_point_to_montgomery_4x2x1w(out, P, A)

P.x, P.y, P.z, P.t each store four fp2 lanes as
p0.im, p0.re, p1.im, p1.re, p2.im, p2.re, p3.im, p3.re.

out.x1 = A.y * P.x + A.x * P.y
out.z1 = A.x * P.y - A.y * P.x
out.x2 = A.t * P.y + A.y * P.t
out.z2 = A.y * P.t - A.t * P.y
```

This variant uses four `fp2_mul_4x2x1w` calls and four `fp2_add/sub_4x2x1w`
calls.  It removes the `vfp2_t` pairwise shuffle/blend output schedule, but it
is not a free replacement for a `theta_generic_eval_4x()` caller unless the
caller already keeps theta coordinates in direct `fp8_52` coordinate registers.
Keep both benchmark lines until the surrounding caller layout is fixed.

### 8x Layout

`8x` is the direct SIMD replacement.  Store each theta coordinate in one
`vfp2_t`, with channels 7..0 holding points 0 through 7:

```text
P.x, P.y, P.z, P.t
A.x, A.y, A.z, A.t
```

The arithmetic schedule is:

```text
bx = A.y * P.x
ay = A.x * P.y
dy = A.t * P.y
bt = A.y * P.t

out.X1 = bx + ay
out.Z1 = ay - bx
out.X2 = dy + bt
out.Z2 = bt - dy
```

The 8x output can be four `vfp2_t` values, one each for `X1`, `Z1`, `X2`, and
`Z2`.  No theta coordinate permutation is hidden inside the kernel; any
SQIsign-frame permutation belongs in a wrapper before packing `P` and `0_A`.

