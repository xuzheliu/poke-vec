# HD/opt fused `(2,2)` chain dataflow

This note records the intended low-latency dataflow for the opt `(2,2)` theta
chain.  It starts at the gluing prefix and continues through the generic
strategy loop.  The goal is to keep chain-side storage in packed RADIX-52
representations and avoid repeated lane extraction to `ec_point_52t` or ref
theta structures.

The design below is deliberately written as function-interface dataflow first.
Temporary grouping structs can be introduced later only if they remove real
implementation complexity.

## Public Chain Boundary

The fused 1x entry owns the first package step and the x-only strategy stack:

```c
int theta_chain_compute1x(theta_product_montgomery_2x52_t out[3],
                          fp8_52 *out_curve,
                          const ec_point_52t kernel[4],
                          const theta_chain_eval_point_52t eval[6],
                          const ec_curve_52t curve[2],
                          int e,
                          const int *strategy);
```

`kernel[4]` is the four initial Kummer-line x-only generators in 4x2x1w
logical order:

```text
kernel[0] = T1.P1 on E1
kernel[1] = T1.P2 on E2
kernel[2] = T2.P1 on E1
kernel[3] = T2.P2 on E2
```

The order convention is fixed by the caller contract: the kernel generators
have order `e + 2`, so generic chain steps always use 8-torsion kernels and the
entry does not take a separate order argument.  `eval[6]` holds the six special
product points that are written back after splitting.  The final conversion out
of `theta_product_montgomery_2x52_t` remains outside the fused chain entry.

## Gluing Storage Convention

The x-only strategy stack should be represented by parallel `fp8_52` arrays:

```c
fp8_52 stack_X[MAX_CHAIN];
fp8_52 stack_Z[MAX_CHAIN];
fp8_52 stack_Xp[MAX_CHAIN];
fp8_52 stack_Zp[MAX_CHAIN];
uint16_t stack_level[MAX_CHAIN];
size_t stack_len;
```

Each logical entry stores `x([s]P)` and the adjacent `x([s+1]P)`:

```text
stack_X[i],  stack_Z[i]   = x([s_i]P)
stack_Xp[i], stack_Zp[i]  = x([s_i + 1]P)
stack_level[i]            = strategy level for this pushed entry
```

This is a memory stack in packed vector representation.  It is not a promise
that every entry remains resident in zmm registers.  The important boundary is
that entries are not unpacked into `ec_point_52t[]` and then packed again for
the HD kernels.

## 1. Build the x-only strategy stack

The gluing prefix starts from packed kernel generators and walks the same
strategy schedule as the ref code:

```text
while len_count != n - 1 - adjusting:
    d = strategy[idx]
    compute x([2^d] current) and adjacent x([2^d] current + P)
    push into stack_X/Z/Xp/Zp
    push d into stack_level
```

Implementation-wise this should use a packed-output variant of the
`xMULv3_4x2x1x1w` ladder logic.  The current public `xMULv3_4x2x1x1w` endpoint
extracts lanes into `ec_point_52t`; that endpoint is useful for tests and
compatibility, but it is the wrong boundary for this fused gluing prefix.

## 2. Use the stack top as 8-torsion input

The stack top supplies the 8-torsion points for gluing.  These points do not go
through Jacobian lift:

```c
const fp8_52 *K8X = &stack_X[stack_len - 1];
const fp8_52 *K8Z = &stack_Z[stack_len - 1];
```

The change-of-basis computation needs the 4-torsion and 2-torsion descendants:

```text
K4X, K4Z = xDBL(K8X, K8Z)
K2X, K2Z = xDBL(K4X, K4Z)
```

`gluing_changeofbasis_packed_1x8x1x1w` accepts `K8X/K8Z/A24v/C24v`, performs
these two packed x-only doublings inside the packed path, and then computes the
matrix from packed `K4/K2` data.
The old `gluing_changeofbasis_1x8x1x1w` ref-object interface remains only as a
compatibility wrapper that packs scalar inputs and forwards to the packed entry.

## 3. Compute change of basis and gluing codomain

After the top 8-torsion is available:

```text
gluing_changeofbasis_packed_1x8x1x1w:
    input  K8X,K8Z,A24v,C24v
    internal K4/K2 via packed xDBL
    output packed change-of-basis data N

gluing_codomain_lowlat_1x8x1x1w:
    input  N and packed torsion/codomain inputs
    output packed L
```

`gluing_codomain_lowlat_1x8x1x1w` should remain an arithmetic kernel.  The
chain wrapper interprets its packed `L` output into the views needed by
subsequent gluing evaluation, such as `D`, `I`, `J'`, zero/permutation metadata,
and any product-to-theta constants.  Those views should remain packed
RADIX-52 data.

## 4. Ordinary gluing eval for stack images

All non-top strategy stack entries that need to survive into the generic theta
chain are processed after the gluing codomain data is available.  They start
from the packed x-only adjacent stack entry:

```c
const fp8_52 *xS  = &stack_X[i];
const fp8_52 *zS  = &stack_Z[i];
const fp8_52 *xSp = &stack_Xp[i];
const fp8_52 *zSp = &stack_Zp[i];
```

The lift step should keep the result packed:

```c
fp8_52 SX, SY, SZ;

lift_point_from_y_and_next_4x2x1w(&SX, &SY, &SZ,
                                  xP, yP,
                                  xS, zS,
                                  xSp, zSp,
                                  A);
```

Here `xP/yP` are the packed original affine points used for y-recovery, and
`A` is the packed affine Montgomery coefficient expected by the lift helper.
In `theta_chain_compute1x`, `xP/yP` are derived once during the entry package
from the four x-only inputs and the initial curves; stack entries themselves do
not round-trip through `ec_point_52t`.

The lifted points are then converted to ADDComponents and evaluated:

```c
fp8_52 U, V, W;

jac_addcomponents_4x2x1w(&U, &V, &W,
                         PX, PY, PZ,
                         QX, QY, QZ,
                         A);

gluing_eval_components_2x(out, &U, &V, &W, ... packed gluing context ...);
```

The two ordinary gluing evaluations for the chain should be scheduled as packed
operations over the stack images, producing packed theta points for the generic
step.  If latency after codomain computation becomes the bottleneck, the same
storage rule still allows an alternate schedule that precomputes packed
`U/V/W` arrays before codomain and runs only `gluing_eval_components_2x` after
the codomain data is ready.

## 5. Special-case gluing eval

The special-case evaluation path is different from the ordinary stack-image
path.  It does not use the Jacobian lift/addcomponents pipeline, but the current
opt kernel also does not accept two loose `fp8_52 evalX/evalZ` arguments.

The actual interface is:

```c
void gluing_eval_special_2x(theta_point_2x52_t *out,
                            const theta_product_point_2x52_t *P,
                            const theta_point_2x52_t *I,
                            const theta_change_matrix_2x52_t *N);
```

The point argument is named `P` and has the packed ProductToTheta layout:

```c
theta_product_point_2x52_t P;
P.left;
P.right;
```

`P.left` and `P.right` carry the two product-point operands for the two batched
special evaluations.  In `hd_opt.h`, their channels are documented as:

```text
left  = p0.x1, p0.x1, p0.z1, p0.z1, p1.x1, p1.x1, p1.z1, p1.z1
right = p0.x2, p0.z2, p0.x2, p0.z2, p1.x2, p1.z2, p1.x2, p1.z2
```

So the chain wrapper may start from x-only evaluation coordinates, but it must
pack them into `theta_product_point_2x52_t P` before calling
`gluing_eval_special_2x`.  The inverse theta products and change-of-basis data
are passed as the existing `I` and `N` arguments.

The special-case flow is:

```text
packed x-only product coordinates
    -> build theta_product_point_2x52_t P
    -> gluing_eval_special_2x(out, &P, I, N)
    -> packed theta output for later theta-chain evaluation
```

As with the ordinary path, `ec_point_52t` should only appear in tests,
scalar-oracle comparison code, or temporary compatibility wrappers.

## 6. Handoff to the generic chain

After gluing:

```text
fp8_52 x-only stack entries
    -> packed gluing eval
    -> theta_point_2x52_t stack entries
    -> generic theta strategy walk
```

The gluing prefix should therefore have only two durable representations:

```text
before gluing eval:  fp8_52 stack_X/Z/Xp/Zp arrays
after gluing eval:   packed theta-point arrays for generic eval
```

The fused implementation should avoid any hidden round trip:

```text
fp8_52 -> ec_point_52t -> fp8_52
```

inside the production chain path.

## 7. First theta precomputation after gluing

The gluing step does not finish the chain handoff after it has produced the
first theta-null point.  The reference chain immediately installs that point as
the current theta structure and runs `theta_precomputation()` before the first
generic `double_iter()` calls:

```text
codomain.null_point = first_gluing_codomain
codomain.precomputation = 0
theta_precomputation(&codomain)
```

The optimized chain needs the same boundary.  In packed form, the gluing wrapper
must extract the first theta-null point `0_A` from the gluing codomain package
and compute the packed doubling constants for the generic stage:

```c
theta_point_2x52_t A0;              // high half holds 0_A; low half can be scratch
fp8_52 A0_4x;                       // V(a, b, c, d) in 1x4x2x1w layout
fp8_52 A0_null, A0_dual;            // V(yzt0, xzt0, xyt0, xyz0) and V(YZT0, XZT0, XYT0, XYZ0)
theta_dbl_precomp_2x52_t A0_pre;    // duplicated layout consumed by theta_dbl_2x

pack_theta_point_high_half_to_1x4x2x1w(&A0_4x, &A0);
theta_precomp_1x4x2x1w_3m1s(&A0_null, &A0_dual, &A0_4x);
pack_theta_dbl_precomp_2x_from_1x4x2x1w(&A0_pre, &A0_null, &A0_dual);
```

`theta_precomp_1x4x2x1w_3m1s()` is the default chain-side replacement for
scalar `theta_precomputation()`.  The older `theta_precomp_1x8x1x1w()` shape is
still useful as a direct `vfp2_t` comparison path, but the current pinned-core
measurement is slower for the same semantic output:

```text
theta_precomp_1x8x1x1w      3065.34 cycles/call
theta_precomp_1x4x2x1w_3m1s 2261.89 cycles/call
```

The semantic output must still be the same data consumed by `theta_dbl_2x()`:

```text
A0_dual = V(YZT0, XZT0, XYT0, XYZ0)
A0_null = V(yzt0, xzt0, xyt0, xyz0)

A0_pre.dual_products = YZT0 | XZT0 | XYT0 | XYZ0 | YZT0 | XZT0 | XYT0 | XYZ0
A0_pre.null_products = yzt0 | xzt0 | xyt0 | xyz0 | yzt0 | xzt0 | xyt0 | xyz0
```

The `pack_theta_dbl_precomp_2x_from_1x4x2x1w()` name above is a chain-wrapper
layout step, not a scalar conversion or a new arithmetic kernel.  It duplicates
the one theta-structure precomputation so the two points inside a
`theta_point_2x52_t` slot see the same current codomain.

This precomputation is not part of gluing evaluation.  It is the state producer
for the first generic `theta_dbl_2x()` calls on the gluing codomain.

## Generic Persistent Storage

After gluing, chain points are theta points, not elliptic x-only points.  The
generic stage should therefore use `theta_point_2x52_t` as the persistent
storage unit:

```c
#define HD_GENERIC_EVAL_PAIR_SLOTS 3   // six protocol image points

typedef struct {
    /*
     * slots[0..2] are fixed protocol image points.
     * slots[3..3 + stack_len - 1] are the active kernel strategy stack.
     *
     * Every slot stores Q1 | Q2 in theta_point_2x52_t layout:
     * channels 7..0 = Q1.x, Q1.y, Q1.z, Q1.t, Q2.x, Q2.y, Q2.z, Q2.t.
     */
    theta_point_2x52_t slots[HD_GENERIC_EVAL_PAIR_SLOTS + MAX_GENERIC_STACK];
    uint16_t level[MAX_GENERIC_STACK];
    size_t stack_len;
} hd_generic_targets_t;
```

This is one physical array with two logical regions:

```text
slots[0..2]              fixed evaluation points
slots[3..3+stack_len-1]  generic kernel stack entries
level[0..stack_len-1]    strategy metadata for the stack region only
```

The gluing handoff initializes those regions as follows:

```text
slots[0] = special/gluing eval images of external points 0 and 1
slots[1] = special/gluing eval images of external points 2 and 3
slots[2] = special/gluing eval images of external points 4 and 5

for i in 0 .. gluing_stack_len - 2:
    slots[3 + i] = ordinary gluing eval image of x-only stack entry i
    level[i] = stack_level[i]

stack_len = gluing_stack_len - 1
```

The `-1` accounts for the x-only stack top that was consumed as the gluing
8-torsion kernel.  It is not evaluated into the generic stack.

There is no need for a separate point array for the kernel stack if the chain
wrapper keeps `stack_len` and `level[]`.  The top kernel is:

```c
theta_point_2x52_t *top = &targets.slots[3 + targets.stack_len - 1];
```

The six fixed evaluation points stay in the first three slots for the whole
chain.  The active evaluation range each round is contiguous:

```text
active_slots = 3 + stack_len
active points = 6 + 2 * stack_len
```

Because every slot contains two theta points, the active point count is always
even.  There is no one-point tail in the generic stage.

## Generic Strategy Walk

The generic loop follows the same scalar strategy semantics as
`theta_chain_comput_strategy`, but with packed 2-way slots:

```text
while len_count != n - i - 2 - adjusting:
    d = strategy[idx]
    slots[3 + stack_len] = [2^d] slots[3 + stack_len - 1]
    level[stack_len] = d
    len_count += d
    idx++
    stack_len++
```

A packed implementation should realize the `[2^d]` assignment with repeated
`theta_dbl_2x()` calls or a small `theta_dbl_iter_2x()` wrapper.  The loop must
consume the current theta-structure precomputation for the current codomain.  It
must not call scalar `theta_precomputation()` implicitly.

The stack top then supplies the two 8-torsion lifts for the next generic
codomain computation:

```c
theta_point_2x52_t T8 = targets.slots[3 + targets.stack_len - 1];
```

The top slot is removed after the codomain has been computed:

```text
stack_len--
```

## Generic Codomain, Evaluation, And Next Precomp

For each middle generic step, the order is:

```text
1. Use the top stack slot T8 to compute the next codomain and eval multiplier.
2. Pop the top stack slot.
3. Evaluate every active slot in place:
       fixed eval slots plus remaining stack slots.
4. Extract the new codomain theta-null point 0_B.
5. Compute ThetaPrecomp(0_B) for the next round of theta_dbl_2x().
```

In current packed-kernel terms:

```c
theta_point_2x52_t BI;

theta_codomain_8torsion_1x8x1x1w(&BI,
                                  &T8,
                                  current_domain_dual_products,
                                  bool1,
                                  bool2);
```

`BI` is a packed package:

```text
high half = 0_B or the bool2-selected codomain frame
low half  = I, the multiplier consumed by GenericEval
```

`current_domain_dual_products` is a packed view of the current
`ThetaPrecomp(0_A)` dual products.  For the cached scalar-compatible branch it
needs channels `7..4 = YZT0 | XZT0 | XYT0 | XYZ0`; the low half may be scratch
because `theta_codomain_8torsion_1x8x1x1w()` duplicates the high half before
using it.

The generic evaluator uses only the `I` half.  A chain wrapper should build the
temporary `I2`, `I4`, or `I8` broadcast layouts from `BI` once per round, then
evaluate the active range in place.  The next precomputation uses the codomain
half of `BI`:

```text
BI.high -> current_null_point
pack to 1x4x2x1w
theta_precomp_1x4x2x1w_3m1s(current_null_point) -> current_precomp for later theta_dbl_2x
```

This is the same default as the first post-gluing precomputation: use the
`1x4x2x1w_3m1s` precomp path, then duplicate its four-product outputs into the
`theta_dbl_precomp_2x52_t` layout consumed by `theta_dbl_2x()`.

The late 8-torsion cases must preserve the reference frame flags:

```text
middle generic steps: bool1 = 0, bool2 = 1
late 8-torsion step:  bool1 = 0, bool2 = 0
last 8-torsion step:  bool1 = 1, bool2 = 0
```

These flags are frame transitions around the same generic evaluation core.  They
should not produce separate long-lived storage formats.

## Generic Eval Batching

Persistent storage stays in `theta_point_2x52_t slots[]`.  The 8x and 4x
formats are temporary batch views used only while evaluating a contiguous active
range:

```text
4 slots -> pack to theta_point_8x52_t -> theta_generic_eval_8x -> scatter back
2 slots -> pack to theta_point_4x52_t -> theta_generic_eval_4x -> scatter back
1 slot  -> theta_generic_eval_2x in place
```

The batching loop is:

```text
slot = 0
while slot + 4 <= active_slots:
    eval slots[slot .. slot+3] with theta_generic_eval_8x
    slot += 4
if slot + 2 <= active_slots:
    eval slots[slot .. slot+1] with theta_generic_eval_4x
    slot += 2
if slot < active_slots:
    eval slots[slot] with theta_generic_eval_2x
```

This gives the natural combinations:

```text
8x
8x + 2x
8x + 4x
8x + 4x + 2x
4x
4x + 2x
2x
```

Do not permanently reorder the fixed evaluation points or stack entries to make
8x batches look denser.  Permanent order is part of the chain state:

```text
eval0/eval1, eval2/eval3, eval4/eval5, stack0, stack1, ..., stack_top
```

Only the temporary batch view is transposed.

## Repack And Range Rules

The chain may store packed objects in memory; it should not try to keep the
whole strategy stack resident in zmm registers.  Long-lived arrays should store
complete kernel outputs only:

```text
gluing x-only stack entries: fp8_52 X/Z/Xp/Zp
generic slots:              theta_point_2x52_t
generic precomputation:     theta_dbl_precomp_2x52_t or equivalent packed view
```

Do not store lazy intermediate values such as "after first Hadamard but before
the multiplier" in long-lived chain arrays.  That creates range and frame
ambiguity across kernel boundaries.

The expected repack costs are:

```text
allowed:
    theta_point_2x52_t slots[] -> temporary theta_point_8x52_t/4x52_t batch
    BI low half -> I2/I4/I8 broadcast once per round

avoid in production chain:
    theta_point_2x52_t -> scalar theta_point_t/fp2_52t -> theta_point_2x52_t
    fp8_52 -> ec_point_52t -> fp8_52
```

The packed-to-packed transpose for 8x/4x eval batching is a real cost, but it is
controlled and local to the eval wrapper.  It is much smaller and more
predictable than leaving the packed chain, unpacking into scalar point structs,
and repacking every round.

## Splitting Handoff

After the final `GenericCodomainWith8Torsion` step has been computed and the
six fixed evaluation points have been evaluated by the final generic isogeny,
the chain leaves the generic loop and enters the splitting step.

At this point the live packed state is:

```text
current_null_point  = final theta-null point of the codomain
slots[0..2]         = six evaluated theta points, still in the final theta frame
stack_len           = 0
```

No further `ThetaPrecomp` is needed for doubling.  The next task is to find the
product-theta coordinate change and apply it to both the final theta-null point
and every evaluated point.

The required splitting order is:

```text
1. GetIndexSplitting(current_null_point) -> (i, j)
2. Select the splitting matrix M for (i, j)
3. B0 = M * current_null_point
4. for every evaluated theta point P in slots[0..2]:
       P_product = M * P
5. ThetaToProduct(B0) -> product Montgomery curves
6. ThetaProductPointToMontgomery(P_product, B0) -> final product points
```

This mirrors the scalar reference boundary: `splitting_comput()` selects `M` and
calls `apply_isomorphism()` on the codomain theta-null point, while every eval
path calls `apply_isomorphism()` on the evaluated theta point before
`theta_point_to_montgomery_point()`.

## Splitting Matrix Selection

The current opt implementation already covers the first part:

```c
int get_index_splitting_1x(int *out_i,
                           int *out_j,
                           const theta_point_2x52_t *A);
```

It implements the same ten-index zero search as the ref `splitting_comput()`
and SQIsign `GetIndexSplitting`.  The chain wrapper still needs a matrix
selection layer that maps `(i, j)` to the same ten matrices used by the scalar
reference and SQIsign `SplittingIsomorphism`.

Those matrices contain only:

```text
0, 1, -1, sqrt(-1), -sqrt(-1)
```

The selected matrix should be represented as packed constants or as a compact
constant-coefficient transform descriptor.  It should not force the evaluated
points back to scalar `theta_point_t` just to reuse ref `apply_isomorphism()`.

## Applying M To The Final Null Point And Six Points

The missing chain operation is a packed equivalent of:

```text
out.x = M00*x + M01*y + M02*z + M03*t
out.y = M10*x + M11*y + M12*z + M13*t
out.z = M20*x + M21*y + M22*z + M23*t
out.t = M30*x + M31*y + M32*z + M33*t
```

It must run on:

```text
current_null_point
slots[0]
slots[1]
slots[2]
```

For a simple uniform implementation, treat `M` as a dense 4-by-4 fp2 matrix.
Do not introduce a separate `apply_M` microkernel for the first chain wrapper:
materialize the selected matrix coefficients as packed constants and inline the
following single-point schedule at the splitting boundary.

For one logical theta point

```text
P = (x, y, z, t)
Q = M * P = (q0, q1, q2, q3)
```

use two `fp2_mul_8x1x1w` calls.  The first call computes the eight products for
rows 0 and 1 of `M`:

```text
L01  channels 7..0 = m00, m01, m02, m03, m10, m11, m12, m13
R01  channels 7..0 = x,   y,   z,   t,   x,   y,   z,   t
P01 = L01 * R01
     channels 7..0 = m00*x, m01*y, m02*z, m03*t,
                     m10*x, m11*y, m12*z, m13*t

q0 = P01[7] + P01[6] + P01[5] + P01[4]
q1 = P01[3] + P01[2] + P01[1] + P01[0]
```

The second call computes rows 2 and 3:

```text
L23  channels 7..0 = m20, m21, m22, m23, m30, m31, m32, m33
R23  channels 7..0 = x,   y,   z,   t,   x,   y,   z,   t
P23 = L23 * R23
     channels 7..0 = m20*x, m21*y, m22*z, m23*t,
                     m30*x, m31*y, m32*z, m33*t

q2 = P23[7] + P23[6] + P23[5] + P23[4]
q3 = P23[3] + P23[2] + P23[1] + P23[0]
```

Store or forward the packed result as `Q = (q0, q1, q2, q3)`.  A
`theta_point_2x52_t` slot contains two logical points, so the wrapper repeats
this same two-multiply schedule for each half of the slot.  The dense baseline
therefore costs four `fp2_mul_8x1x1w` calls per slot.  The final six evaluated
points are three slots, so the dense point side costs twelve
`fp2_mul_8x1x1w` calls; the final null point adds two more if handled as one
logical point.

This is acceptable as the first fused-chain boundary because it is one final
chain step, not work repeated at every generic round.  It is also regular:
there is one schedule for every `(i, j)` after a constant-time matrix selection
has materialized the packed matrix constants.

## Sparse And Butterfly Optimization

There is a faster arithmetic shape.  The splitting matrices are not arbitrary
fp2 matrices:

- sparse cases are signed permutations;
- dense `+/-1` cases are 4-coordinate Hadamard-style butterflies;
- the `(0,0)` case adds multiplication by the fixed constant `sqrt(-1)`.
  If that constant is represented by the fp2 basis element, it is just a
  real/imag swap plus sign changes; otherwise it can still be handled as a
  fixed constant multiply rather than a general matrix entry.

So a hand-written constant-coefficient transform can avoid general
`fp2_mul_8x1x1w` entirely, replacing it with lane permutations, sign changes,
and vector fp2 additions/subtractions.

That optimization should not be the first production boundary unless it is kept
constant-time.  Branching on `(i, j)` to call a different sparse kernel can leak
which splitting matrix was selected.  SQIsign explicitly includes a randomized
product step for signing after `SplittingIsomorphism`, which is a useful warning
that the matrix/orientation is leakage-sensitive in at least some contexts.

The recommended staging is therefore:

```text
first implementation:
    branchless matrix selection + uniform dense packed M * P schedule

later optimization, after timing and side-channel review:
    branchless constant-coefficient transform using sign/permutation/butterfly
    operations, or compute-and-select candidate transforms without secret
    control flow

avoid in production:
    if (i,j) branch dispatch to ten different sparse matrix kernels
```

## Product Conversion After Matrix Application

After `B0 = M * current_null_point`, use the existing opt product conversion
convention recorded in `spiliting_step.md`:

```text
B0 -> theta_to_product_1x4x2x1w() -> product Montgomery curve constants
P_product slots[0..2] -> theta_product_point_to_montgomery_2x() -> final product points
```

The chain tail should default to the 2x Montgomery-point interface because the
persistent evaluated-point storage is exactly three `theta_point_2x52_t` slots:

```c
theta_product_point_to_montgomery_2x(&out01, &slots[0], &B0_slot);
theta_product_point_to_montgomery_2x(&out23, &slots[1], &B0_slot);
theta_product_point_to_montgomery_2x(&out45, &slots[2], &B0_slot);
```

`theta_product_point_to_montgomery_4x()` and
`theta_product_point_to_montgomery_8x()` remain benchmark/comparison interfaces
or temporary batch views for a future wrapper that deliberately repacks the
three slots.  They are not the default chain-tail boundary.

This repo currently uses the product-frame convention from
`theta_product_structure_to_elliptic_product()` and
`theta_point_to_montgomery_point()`: the first Montgomery factor is built from
`(a,b)` with `(x,y)`, and the second from `(b,d)` with `(y,t)`.  Do not switch
to a different SQIsign presentation frame inside the chain unless the whole
splitting/product frame is converted at the wrapper boundary.

## Splitting Sources

Reference code boundaries:

```text
src/hd/ref/hdx/theta_isogenies.c: apply_isomorphism
src/hd/ref/hdx/theta_isogenies.c: splitting_comput
src/hd/ref/hdx/theta_isogenies.c: theta_product_structure_to_elliptic_product
src/hd/ref/hdx/theta_isogenies.c: theta_point_to_montgomery_point
```

SQIsign Round 2 spec boundaries:

```text
Algorithm 8.42: GetIndexSplitting
Algorithm 8.43: SplittingIsomorphism
Algorithm 8.44: RandomizedProduct, only done in signing
Algorithm 8.45: ThetaToProduct
Algorithm 8.46: ThetaProductPointToMontgomery
```
