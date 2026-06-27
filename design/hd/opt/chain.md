# HD/opt fused `(2,2)` chain dataflow

This note records the intended low-latency dataflow for the opt `(2,2)` theta
chain.  It starts at the gluing prefix and continues through the generic
strategy loop.  The goal is to keep chain-side storage in packed RADIX-52
representations and avoid repeated lane extraction to `ec_point_52t` or ref
theta structures.

The design below is deliberately written as function-interface dataflow first.
Temporary grouping structs can be introduced later only if they remove real
implementation complexity.

## Notation Policy

The mathematical notation in this note follows the SQIsign specification first.
At the chain boundary, the two product-kernel generators are `P, Q`, the points
to be evaluated are `pts`, the strategy stack is `strat_pts`/`orders`, the
current theta-null point is `0A`, the next theta-null point is `0B`, and
`consts = ThetaPrecomp(0A)` are the doubling constants.  Gluing descendants use
the specification names `T1''`, `T2''` for 8-torsion lifts, `T1'`, `T2'` for
their doubles, `N` for the change-of-basis matrix, `I` for the inverse dual
theta-null multiplier, and `J` for the gluing helper.

Names such as `T1`, `T2`, `BI`, `current_null_point`, `precomputation`,
`bool1`, and `bool2` are implementation aliases or packed ABI names.  They may
appear in code blocks, but prose should translate them back to the SQIsign
object being stored.  The final splitting/product-conversion section is the
exception: it follows the product-frame convention recorded in
`spiliting_step.md`, because that frame is correctness-sensitive in this repo.

## Public Chain Boundary

The fused 1x entry owns the x-only strategy stack but receives the entry
package in explicit packed variables.  Do not hide these inputs behind a new
grouping struct unless repeated callers prove that abstraction useful.

```c
int theta_chain_compute1x(vfp2_t out[HD_OPT_CHAIN_FIXED_SLOTS],
                          fp8_52 *out_curve,
                          const fp8_52 *kernel_X,
                          const fp8_52 *kernel_Z,
                          const fp8_52 *A24,
                          const fp8_52 *C24,
                          const fp8_52 *A_lift,
                          const fp8_52 *xP,
                          const fp8_52 *yP,
                          const theta_chain_eval_point_52t eval[6],
                          int e,
                          const int *strategy);
```

`kernel_X/kernel_Z` store the four elliptic components of the two chain
generators `P, Q` from `Isogeny22ChainWithTorsion`, in 4x2x1w logical order:

```text
logical 0 = P.P1 on E1
logical 1 = P.P2 on E2
logical 2 = Q.P1 on E1
logical 3 = Q.P2 on E2
```

The caller prepares `A24 = A + 2C`, `C24 = 4C`, affine `A_lift = A/C`, and the
packed affine seed `xP/yP`.  Any RADIX-64 work needed for `C^-1`, `Z^-1`, and
affine `x = X/Z` happens before this entry and can share one scalar-side batch
inversion.  The caller should not recover all four seed `y` coordinates with
independent square roots.  It should take square roots only for `P.P1` and
`P.P2`, then use `P - Q` and Okeya-Sakurai recovery to derive
`Q.P1.y` and `Q.P2.y`.

The order convention is fixed by the caller contract: the kernel generators have
order `e + 2`, so generic chain steps always use 8-torsion kernels and the entry
does not take a separate order argument.  `eval[6]` remains unpacked at the
interface; the function body packs it into the three `fixed_eval` slots before
`gluing_eval_special_2x`.  The final conversion out of
`vfp2_t product_point[HD_OPT_CHAIN_FIXED_SLOTS]` remains outside the fused
chain entry.

## Production Call Order

The production wrapper should call the three stages in this order:

```text
1. theta_chain_prepare_compute1x_inputs_with_affine_A
2. theta_chain_compute1x
3. theta_chain_writeback_ec_point_52
```

`theta_chain_prepare_compute1x_inputs_with_affine_A` owns the RADIX-64 entry
normalization, radix conversion, y recovery, and packed-index construction.
`theta_chain_prepare_compute1x_inputs_52_with_precomputed_affine_A` is the
RADIX-52/precomputed-affine boundary used when the caller has already prepared
`A/C`.  `theta_chain_compute1x` then consumes only packed RADIX-52 inputs and
returns packed Montgomery product outputs.  `theta_chain_writeback_ec_point_52`
converts the chain result back to the two output curves and six evaluated
product points.

## Prepared Chain Inputs

The current prepared-input boundary is:

```text
RADIX-64:
  batch invert:
      inv[0] = C1
      inv[1] = C2
      inv[2] = P.P1.z
      inv[3] = P.P2.z
      inv[4] = Q.P1.z
      inv[5] = Q.P2.z
      inv[6] = (P - Q).P1.z
      inv[7] = (P - Q).P2.z
  A1 = E1.A / E1.C, A2 = E2.A / E2.C
  xP52[0] = x(P.P1)
  xP52[1] = x(P.P2)
  xP52[2] = x(Q.P1)
  xP52[3] = x(Q.P2)
  xPmQ52[0] = x((P - Q).P1)
  xPmQ52[1] = x((P - Q).P2)
  y(P.P1) = sqrt(x^3 + A1*x^2 + x)
  y(P.P2) = sqrt(x^3 + A2*x^2 + x)
  inv_2yP = 1 / (2*y(P.P1)), 1 / (2*y(P.P2))

RADIX-52:
  recover_y_from_p_and_pmQ_2x4x1w(...)
      lane 0: P = P.P1, Q = Q.P1, PmQ = (P - Q).P1, A = A1
      lane 1: P = P.P2, Q = Q.P2, PmQ = (P - Q).P2, A = A2
      output lane 0 = y(Q.P1)
      output lane 1 = y(Q.P2)

  pack kernel_X/kernel_Z, xP/yP, A24/C24/A_lift in 4x2x1w logical order:
      logical 0 = P.P1 on E1, A index = A1
      logical 1 = P.P2 on E2, A index = A2
      logical 2 = Q.P1 on E1, A index = A1
      logical 3 = Q.P2 on E2, A index = A2

  copy eval[0..5] as theta_chain_eval_point_52t:
      eval[0] = pts[0]
      eval[1] = pts[1]
      eval[2] = pts[2]
      eval[3] = pts[3]
      eval[4] = pts[4]
      eval[5] = pts[5]
```

This keeps the chain entry unchanged while reducing entry seed square roots from
four `fp2_sqrt` calls to two.  The extra `1/(2*yP)` inversion is over two
elements and is separate from the initial normalization batch because it depends
on the two square-root outputs.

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
They are passed directly into `theta_chain_compute1x`; the function body must
not derive them by normalizing `kernel_X/kernel_Z` or by converting through
RADIX-64.  Stack entries themselves do not round-trip through `ec_point_52t`.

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
                            const vfp2_t P[THETA_PRODUCT_2X_WORDS],
                            const theta_point_2x52_t *I,
                            const vfp2_t N[THETA_MATRIX_COLUMNS]);
```

The point argument is named `P` and has the packed ProductToTheta layout:

```c
vfp2_t P[THETA_PRODUCT_2X_WORDS];
P[THETA_PRODUCT_LEFT];
P[THETA_PRODUCT_RIGHT];
```

`P[THETA_PRODUCT_LEFT]` and `P[THETA_PRODUCT_RIGHT]` carry the two
product-point operands for the two batched special evaluations.  In `hd_opt.h`,
their channels are documented as:

```text
left  = p0.x1, p0.x1, p0.z1, p0.z1, p1.x1, p1.x1, p1.z1, p1.z1
right = p0.x2, p0.z2, p0.x2, p0.z2, p1.x2, p1.z2, p1.x2, p1.z2
```

So the chain wrapper may start from x-only evaluation coordinates, but it must
pack them into `vfp2_t P[THETA_PRODUCT_2X_WORDS]` before calling
`gluing_eval_special_2x`.  The inverse theta products and change-of-basis data
are passed as the existing `I` and `N` arguments.

The special-case flow is:

```text
packed x-only product coordinates
    -> build vfp2_t P[THETA_PRODUCT_2X_WORDS]
    -> gluing_eval_special_2x(out, P, I, N)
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
first theta-null point `0A`.  The SQIsign chain immediately computes
`consts = ThetaPrecomp(0A)` before the first generic `ThetaDBL` calls.  The
scalar reference implements the same boundary with `theta_precomputation()`:

```text
0A = first GluingCodomain theta-null output
consts = ThetaPrecomp(0A)

ref alias:
    codomain.null_point = 0A
    codomain.precomputation = 0
    theta_precomputation(&codomain)
```

The optimized chain needs the same boundary.  In packed form, the gluing wrapper
must extract the first theta-null point `0A` from the gluing codomain package
and compute the packed doubling constants for the generic stage:

```c
theta_point_2x52_t null0;           // high half holds 0A; low half can be scratch
fp8_52 null0_4x;                    // V(a, b, c, d) in 1x4x2x1w layout
fp8_52 consts_null, consts_dual;     // V(bcd, acd, abd, abc) and V(BCD, ACD, ABD, ABC)
vfp2_t consts_dual_products;         // duplicated layout consumed by theta_dbl_2x
vfp2_t consts_null_products;

pack_theta_point_high_half_to_1x4x2x1w(&null0_4x, &null0);
theta_precomp_1x4x2x1w_3m1s(&consts_null, &consts_dual, &null0_4x);
pack_theta_dbl_precomp_2x_from_1x4x2x1w(&consts_dual_products, &consts_null_products, &consts_null, &consts_dual);
```

`theta_precomp_1x4x2x1w_3m1s()` is the default chain-side replacement for
`ThetaPrecomp(0A)`.  The older `theta_precomp_1x8x1x1w()` shape is still useful
as a direct `vfp2_t` comparison path, but the current pinned-core measurement is
slower for the same semantic output:

```text
theta_precomp_1x8x1x1w      3065.34 cycles/call
theta_precomp_1x4x2x1w_3m1s 2261.89 cycles/call
```

The semantic output must still be the same data consumed by `theta_dbl_2x()`:

```text
consts_dual = V(BCD, ACD, ABD, ABC)
consts_null = V(bcd, acd, abd, abc)

consts.dual_products = BCD | ACD | ABD | ABC | BCD | ACD | ABD | ABC
consts.null_products = bcd | acd | abd | abc | bcd | acd | abd | abc
```

The `pack_theta_dbl_precomp_2x_from_1x4x2x1w()` name above is a chain-wrapper
layout step, not a scalar conversion or a new arithmetic kernel.  It duplicates
the one theta-structure precomputation so the two points inside a
`theta_point_2x52_t` slot see the same current codomain.

This precomputation is not part of gluing evaluation.  It is the `consts`
producer for the first generic `theta_dbl_2x()` calls on the gluing codomain.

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

## Generic Codomain, Evaluation, And Next ThetaPrecomp

For each middle generic step, the order is:

```text
1. Use the top stack slot T8 to compute the next codomain `0B` and multiplier `I`.
2. Pop the top stack slot.
3. Evaluate every active slot in place:
       fixed eval slots plus remaining stack slots.
4. Extract the new codomain theta-null point `0B`.
5. Set `0A <- 0B` and compute `consts = ThetaPrecomp(0A)` for the next
   round of `theta_dbl_2x()`.
```

In current packed-kernel terms:

```c
theta_point_2x52_t BI;

theta_codomain_8torsion_1x4x2x1w_3m4(&BI,
                                      &T8,
                                      current_domain_dual_products,
                                      bool1,
                                      bool2);
```

`BI` is an implementation package for the SQIsign outputs `0B` and `I`:

```text
high half = 0B, or the public frame variant selected by bool2
low half  = I, the multiplier consumed by GenericEval
```

`current_domain_dual_products` is a packed view of the current
`ThetaPrecomp(0A)` dual products.  For the cached scalar-compatible branch it
needs channels `7..4 = YZT0 | XZT0 | XYT0 | XYZ0`; the low half may be scratch
because the codomain helper reads the high-half dual-product frame before
packing the cached `I` half.

The generic evaluator uses only the `I` half.  A chain wrapper should build the
temporary `I2`, `I4`, or `I8` broadcast layouts from `BI` once per round, then
evaluate the active range in place.  The next precomputation uses the codomain
half of `BI`:

```text
BI.high -> 0B
pack to 1x4x2x1w
theta_precomp_1x4x2x1w_3m1s(0B) -> consts for later theta_dbl_2x
```

This is the same default as the first post-gluing precomputation: use the
`1x4x2x1w_3m1s` precomp path, then duplicate its four-product outputs into the
raw `dual_products` and `null_products` `vfp2_t` inputs consumed by
`theta_dbl_2x()`.

The late 8-torsion cases must preserve the reference frame flags:

```text
middle generic steps: bool1 = 0, bool2 = 1
late 8-torsion step:  bool1 = 0, bool2 = 0
last 8-torsion step:  bool1 = 1, bool2 = 0
```

These flags are frame transitions around the same generic evaluation core.  They
should not produce separate long-lived storage formats.

## Generic Eval Batching

Persistent storage stays in `theta_point_2x52_t slots[]`.  The helper
`generic_eval_hp(slots, point_count, I)` owns the temporary 8x/4x views and
scatters results back into the same 2x slots:

```text
4 slots -> pack to vfp2_t[THETA_COORDS] -> theta_generic_eval_8x -> scatter back
2 slots -> pack to vfp2_t[THETA_POINT_4X_WORDS] -> theta_generic_eval_4x -> scatter back
1 slot  -> theta_generic_eval_2x in place
```

The chain passes `point_count = 2 * active_slots`, so current production calls
are even-sized.  The helper still implements the padded odd-count cases because
the interface is point-count based.  First consume as many full eight-point
blocks as possible, then handle `r = point_count % 8` as follows:

```text
r = 0 -> no tail
r = 1 -> 2x padded
r = 2 -> 2x
r = 3 -> 4x padded
r = 4 -> 4x
r = 5 -> 4x + 2x padded
r = 6 -> 4x + 2x
r = 7 -> 8x padded
```

For mixed tails such as `8x + 2x`, `4x + 2x`, or `8x + 4x + 2x`, the trailing
2x evaluation is deliberately delayed until after every available 8x/4x batch.

Do not permanently reorder the fixed evaluation points or stack entries to make
8x batches look denser.  Permanent order is part of the chain state:

```text
eval0/eval1, eval2/eval3, eval4/eval5, stack0, stack1, ..., stack_top
```

Only the temporary batch view is transposed.

## Vectorized Strategy Cost Model

The current caller can pass any `const int *strategy` into
`theta_chain_compute1x`.  The ref-side `strategies[2]` table is therefore only
the current schedule source, not a required ABI.  A vector-specific schedule
should be generated as a separate one-dimensional table named `stragey22`:

```c
static int stragey22[POWER_OF_2 - 1] = { ... };
```

A two-dimensional table is not needed for the first lvl1 opt target because the
fused chain only consumes the fixed POKE lvl1 length `e = POWER_OF_2 - 2`.
If later opt code supports several levels or several chain lengths, each level
can get its own one-dimensional table or the generator can be generalized at
that point.  For now, avoiding a new 2D table keeps the benchmark and call site
unambiguous: compare `theta_chain_compute1x(..., strategies[2])` against
`theta_chain_compute1x(..., stragey22)` with the same packed inputs.

The generator should not reuse the scalar `M/S/I` model as the final objective.
Those symbolic counts are useful only as initial weights.  The optimized chain
has costs that are invisible to a scalar field-operation model:

- `generic_eval_hp` has step-function costs from 8x/4x/2x batching.
- every generic round evaluates `active_points = 6 + 2 * stack_len`, so the
  strategy controls whether the round is near a full 8-point batch or pays a
  4x/2x tail;
- packed-to-packed transposes and scatters are real costs;
- the first gluing prefix uses x-only 4x2x1w ladder work, then ordinary gluing
  eval for every stored non-top stack entry;
- generic codomain, next `ThetaPrecomp`, and the late frame flags have fixed
  per-round costs that are not captured by only counting doublings and images.

The model should therefore be cycle-calibrated against the current vector
kernels.  The cost constants can be measured by the existing HD opt benchmark
binary or by small kernel-local benches, then written into the generator as
named parameters:

```text
C_xdbladd          cost of one xDBLADD_4x2x1x1w during gluing stack growth
C_theta_dbl2x      cost of one theta_dbl_2x during generic stack growth
C_glue_fixed       change-of-basis, gluing codomain, and three fixed eval slots
C_glue_stack_slot  one lift_point_from_y_and_next_4x2x1w + gluing_eval_2x slot
C_codomain_mid     theta_codomain_8torsion_1x4x2x1w_3m4 with bool1=0,bool2=1
C_codomain_late    theta_codomain_8torsion_1x4x2x1w_3m4 with bool1=0,bool2=0
C_codomain_last    theta_codomain_8torsion_1x4x2x1w_3m4 with bool1=1,bool2=0
C_theta_precomp    theta_precomp_1x4x2x1w_3m1s plus duplication to 2x consts
C_eval2            theta_generic_eval_2x in-place cost
C_eval4            pack-to-4x + theta_generic_eval_4x + scatter cost
C_eval8            pack-to-8x + theta_generic_eval_8x + scatter cost
```

The strategy generator should evaluate candidates by simulating the same
state transitions as `theta_chain_compute1x`, not by using a separate abstract
tree shape.  For a candidate schedule, the simulator walks the two phases below.

```text
gluing prefix:
    stack_len = 1
    len_count = 0
    idx = 0
    while len_count != e - 1:
        d = strategy[idx]
        cost += d * C_xdbladd
        len_count += d
        idx += 1
        stack_len += 1

    generic_stack_len = stack_len - 1
    cost += C_glue_fixed
    cost += generic_stack_len * C_glue_stack_slot

generic chain:
    stack = generic_stack_len
    levels = levels kept by the gluing prefix, excluding the consumed top
    for round in 0 .. e - 2:
        target = e - round - 2
        len_count = sum(levels[0 .. stack - 1])
        while len_count != target:
            d = strategy[idx]
            cost += d * C_theta_dbl2x
            push d into levels
            len_count += d
            idx += 1
            stack += 1

        cost += C_codomain_mid, C_codomain_late, or C_codomain_last
        stack -= 1
        active_points = 6 + 2 * stack
        cost += eval_hp_cost(active_points)
        if round + 1 < e - 1:
            cost += C_theta_precomp
```

`eval_hp_cost(points)` must match the current `generic_eval_hp` policy exactly.
For production calls `points` is even, so only these cases matter:

```text
points % 8 = 0 -> (points / 8) * C_eval8
points % 8 = 2 -> floor(points / 8) * C_eval8 + C_eval2
points % 8 = 4 -> floor(points / 8) * C_eval8 + C_eval4
points % 8 = 6 -> floor(points / 8) * C_eval8 + C_eval4 + C_eval2
```

This makes the model prefer schedules that reduce the number of expensive
under-filled eval tails, even if their scalar doubling/image count is slightly
worse.  It also exposes a real tradeoff in the gluing prefix: more stored stack
entries can reduce later generic doublings but immediately add ordinary gluing
eval slots and may change the active-point histogram.

The dynamic-programming search should optimize the simulated cycle cost subject
to the same validity constraints enforced by the C code:

- every consumed `d` is positive;
- prefix sums never overshoot their target;
- stack depth stays below `HD_OPT_CHAIN_MAX_STACK`;
- the schedule is public and precomputed, so choosing it has no secret-data
  dependency;
- ties prefer the smaller maximum stack depth, then the smaller number of 2x
  generic eval tails, then lexical stability.

The first implementation should emit only `stragey22` and a generator-side cost
report:

```text
total estimated cycles
max stack depth
gluing stack entries
theta_dbl_2x count
generic eval histogram by points % 8
codomain/ThetaPrecomp counts
```

The table should become the default only after a direct benchmark shows it beats
`strategies[2]` under the same boundary: packed `theta_chain_compute1x` input,
packed writeback outside or inside the benchmark according to the row being
updated, and scalar comparison only through canonical/projective equality.

## Repack And Range Rules

The chain may store packed objects in memory; it should not try to keep the
whole strategy stack resident in zmm registers.  Long-lived arrays should store
complete kernel outputs only:

```text
gluing x-only stack entries: fp8_52 X/Z/Xp/Zp
generic slots:              theta_point_2x52_t
generic consts:             vfp2_t dual_products/null_products packed view
```

Do not store lazy intermediate values such as "after first Hadamard but before
the multiplier" in long-lived chain arrays.  That creates range and frame
ambiguity across kernel boundaries.

The expected repack costs are:

```text
allowed:
    theta_point_2x52_t slots[] -> temporary vfp2_t[THETA_COORDS] or vfp2_t[THETA_POINT_4X_WORDS] batch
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
0A          = final theta-null point of the codomain
slots[0..2] = six evaluated theta points, still in the final theta frame
stack_len   = 0
```

No further `ThetaPrecomp` is needed for doubling.  The next task is to find the
product-theta coordinate change and apply it to both the final theta-null point
and every evaluated point.

The required splitting order is:

```text
1. GetIndexSplitting(0A) -> (i, j)
2. Select the splitting matrix M for (i, j)
3. 0A_product = M * 0A
4. for every evaluated theta point P in slots[0..2]:
       P_product = M * P
5. ThetaToProduct(0A_product) -> product Montgomery curves
6. ThetaProductPointToMontgomery(P_product, 0A_product) -> final product points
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
0A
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

After `0A_product = M * 0A`, use the existing opt product-conversion convention
recorded in `spiliting_step.md`.  This is the splitting/product-frame exception
to the otherwise SQIsign-first notation policy:

```text
0A_product -> theta_to_product_1x4x2x1w() -> product Montgomery curve constants
P_product slots[0..2] -> theta_product_point_to_montgomery_2x() -> final product points
```

The chain tail should default to the 2x Montgomery-point interface because the
persistent evaluated-point storage is exactly three `theta_point_2x52_t` slots:

```c
theta_product_point_to_montgomery_2x(&out01, &slots[0], &product_null_slot);
theta_product_point_to_montgomery_2x(&out23, &slots[1], &product_null_slot);
theta_product_point_to_montgomery_2x(&out45, &slots[2], &product_null_slot);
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
Algorithm 8.41: GetIndexSplitting
Algorithm 8.42: SplittingIsomorphism
Algorithm 8.43: RandomizedProduct, only done in signing
Algorithm 8.44: ThetaToProduct
Algorithm 8.45: ThetaProductPointToMontgomery
```
