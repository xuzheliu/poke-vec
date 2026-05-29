# Lazy Reduction Plan

This note records the current audit and the intended implementation path for
lazy reduction in the optimized POKE lvl1 vector code.  The target is not to
change the scalar reference implementation or the public strict field API first.
The first useful result should be a set of opt-only lazy helpers and a migrated
kernel whose range contract is documented and tested.

## Scope and Goal

The final target is:

- `fp2` addition stays as the original raw addition plus carry propagation.
- `fp2` subtraction becomes kernel-aware: each upper kernel chooses the
  constant-time conditional add amount needed for its actual input range before
  subtracting.
- Low-level field operations stop forcing strict reduction after every step in
  migrated opt kernels.
- Multiplication and squaring use the existing `fp` Montgomery REDC boundary as
  the natural reset point.  They should accept any locally proven lazy input
  whose internal `fp` pre-add/pre-sub values still fit the REDC/IFMA safety
  window, and return to the `< 2p` window.
- Linear layers may stay wider than `< 2p` when a nearby multiplication or
  squaring will reset them.  Do not tighten a value only because it is above
  `< 2p`; tighten only when the next operation or a real boundary requires it.
- Kernel exits normalize before crossing ABI or comparison boundaries such as
  scalar conversion, byte encoding, hash input, dlog output, or protocol checks.

This should be done for the opt side first, especially kernels called from
`src/poke/opt/pokex/poke.c`.  The scalar `check_ct()` path, scalar decode and
encode paths, inversion, square-root code, and generic ref arithmetic are not
part of the first migration.

## Current Audit

The strict reductions currently live in the low-level vector field wrappers:

- `src/gf/opt/poke_lvl1/fp431_vec.h`
  - `fp8_add_mod` is raw add followed by one `fp8_cond_sub_p`.
  - `fp8_sub_mod` is raw subtract followed by one correction step.
  - `fp8_montgomery_mul` and `fp8_montgomery_sqr` end with strict reduction to
    the usual output window.
- `src/gf/opt/gfx/fp2_vec.c`
  - Public `fp2_add_*`, `fp2_sub_*`, `fp2_mul_*`, and `fp2_sqr_*` wrappers call
    the strict `fp8` or `fp4` helpers.

The current lazy-range experiment shows that the `fp8` Montgomery REDC path can
accept operands up to `407297p` and return an output below `2p`.  Because `fp2`
multiplication and squaring contain pre-add layers such as `a0 + a1`, the
conservative component bound for a direct `fp2` lazy input is:

```text
floor(407297 / 2) = 203648p
```

That number is the current safety ceiling for direct `fp2` component inputs when
we rely on multiplication or squaring to reduce back to `< 2p`.  It is not the
target working range.  The target working range should be chosen per kernel:
keep linear values as wide as the local schedule can cheaply support, then let
the next real multiplication or squaring reset them.  In practice, common
Hadamard or add/sub layers often reach `< 4p` or `< 8p`; some theta precompute
layers can conservatively reach `< 16p` before the next square or multiply.  A
migrated kernel should document the actual maximum it uses instead of imposing a
global `< 2p` pre-mul/sqr rule.

The protocol-critical opt callers include:

- `xMUL_2x4x1x1w`, `xMUL_4x2x1x1w`, and `xMUL_8x1x1x1w`
- `xDBLMUL_2x4x1x1w`, `xDBLMUL_1x4x2x1w_package`, and
  `xDBLMUL_1x4x2x1w`
- `ladder3pt_2x4x1x1w`, `vxadd_2x4x1x1w`, `vec_biscalar_8x1w`
- `vec_3isog_strategy`
- `theta_chain_compute1x` and its prepare/writeback helpers
- `ec_dlog_weil_35_pairing_parallel_52` and
  `ec_dlog_weil_5_pairing_parallel_52`

The current first-scope exclusions are:

- `cubical_ladder2x_direct_2x4x1w`, which is still comparison/test oriented.
- Scalar `check_ct()`.
- Scalar RADIX-64 conversion, inversion, square-root, and canonical comparison
  paths.

## Range Model

Track each vector field component as an interval `[0, Bp)`.

- Raw addition: `B_out = B_a + B_b`.
- Subtraction: compute `a + C*p - b` with a constant-time selected add.  The
  chosen `C` must cover the local upper bound for `b`; a single `+p` is not
  valid once the input may exceed `p`.
- Montgomery multiplication and squaring: do not require inputs to be tightened
  to `< 2p` or `< p` before the call.  The only required precondition is that
  every internal `fp` value consumed by REDC stays inside the established REDC
  input window.  Current test coverage supports `< 407297p` for `fp8`; direct
  `fp2` component inputs stay safely below `< 203648p` when the largest
  internal pre-add is a two-term sum.
- Multiplication and squaring outputs return to `< 2p`.
- Hadamard and other linear layers can grow by powers of two and may stay wider
  than `< 16p` if the next multiplication or squaring can legally consume the
  resulting operands.  The useful bound is local: record the widest value that
  actually appears before the next REDC reset or boundary normalization.
- Purely linear tails are different.  If a kernel finishes with only linear
  operations and no following REDC reset, normalize or tighten at the final
  linear boundary according to the consumer's contract.

Use `[0, 2p)` consistently in code comments and tests.  The user's wording
`(0, 2p)` should be treated as the non-negative reduced lazy window; zero remains
a valid field element.

## Reduction Strategy

Keep three operations separate in the design:

1. Subtraction correction.
   - This is not a reduction step.  It computes `a + C*p - b` so the result is
     a non-negative representative of `a - b`.
   - Choose `C` from the local bound of `b`, not from a global rule.
   - If `b < 2p`, use `+2p`; if `b < 4p`, use `+4p`; if `b < 8p`, use `+8p`
     when the surrounding schedule has a real `< 8p` value.  Larger fixed
     constants are valid only with a local proof and a range test.
   - A subtraction is also an opportunity to fold in range tightening.  For
     example, if a value is represented as `a + 4p - b`, the chosen correction
     can both make the subtraction non-negative and avoid a separate
     conditional subtraction before the next multiplication.
   - Do not build a generic "add huge Cp" helper for the theoretical
     `203648p` fp2 limit.  That limit is a REDC safety ceiling, not a useful
     linear-layer correction constant.

2. Linear range tightening.
   - Use conditional subtraction by powers of two only when the next operation
     or boundary contract requires a smaller bound.  Do not tighten merely
     because a value exceeds `< 2p`.
   - If `x < 4p` and the next contract needs `< 2p`, use `cond_sub_2p`.
   - If `x < 8p` and the next contract needs `< 4p`, use `cond_sub_4p`.
   - If `x < 8p` and the next contract needs `< 2p`, use `cond_sub_4p` followed
     by `cond_sub_2p`, or reduce earlier if that gives a shorter schedule.
   - If the next operation is multiplication or squaring and its internal
     pre-add/pre-sub values remain inside the REDC window, skip these
     tightening steps and let REDC reset the value to `< 2p`.
   - If a boundary needs strict `< p`, first bring the value to `< 2p`, then use
     the existing strict conditional subtraction by `p`.

3. Montgomery REDC reset.
   - Prefer this as the natural reset when the schedule already has a
     multiplication or squaring.
   - Do not insert a dummy multiplication by one or a dummy square just to
     reduce a linear value; conditional subtraction is cheaper and clearer.
   - Before each `fp2` multiplication or squaring, check both the component
     bound and the internal pre-add/pre-sub bound.  This check is a safety
     proof, not an instruction to pre-reduce.  Values such as `< 4p`, `< 8p`,
     `< 16p`, or wider local linear results may enter `fp2_mul_*` or
     `fp2_sqr_*` directly when the resulting REDC inputs are still inside the
     tested window and the subtraction correction constant is chosen correctly.

Do not add a parallel lazy multiplication or squaring interface.  In the
lazy-reduction branch, the existing `fp2_mul_*` and `fp2_sqr_*` interfaces should
become the lazy `< 2p` operations by removing the strict final `fp8_cond_sub_p`
from the underlying `fp8` Montgomery multiplication and squaring path.  Callers
that need strict `< p` at a boundary should request normalization explicitly
after the existing call.

For the existing `fp2_mul_*` schedule, REDC only reduces the three product terms.
The final linear recombination still needs explicit range control:

```text
t0 = (a0 + a1) * (b0 + b1)  -> < 2p after REDC
t1 = a0 * b0                -> < 2p after REDC
t2 = a1 * b1                -> < 2p after REDC
re = t1 - t2
im = t0 - t1 - t2
```

For `re`, compute `t1 + 2p - t2`, giving `< 4p`, then use `cond_sub_2p` if the
operation contract is `< 2p`.  For `im`, either reduce after each corrected
subtraction, or let the two subtractions grow to `< 6p` and finish with
`cond_sub_4p` then `cond_sub_2p`.  Both schedules are valid candidates; the
chosen kernel should document the bound and benchmark the instruction sequence.

For the existing `fp2_sqr_*` under this lazy contract, the pre-subtraction
`(a0 - a1)` is the limiting step.  If the operands are only known below `Ap`,
the correction constant must satisfy `C >= A`, and the resulting input to REDC
must still be below the tested REDC window.  Do not automatically apply
`cond_sub_2p` before the final REDC multiplication; if `a0 + a1` and
`a0 + C*p - a1` are legal REDC inputs, the square should consume them directly.

## What Can Be Done

The feasible implementation path is:

1. Add opt-only raw and lazy helper names instead of redefining existing strict
   helper families globally.
2. Keep the existing `fp2_mul_*` and `fp2_sqr_*` names; their lazy behavior
   comes from the changed `fp8` Montgomery output contract.
3. Add only the missing layout-specific add/sub correction helpers for
   `8x1x1w` and `4x2x1w`, because the protocol and theta paths use both
   layouts.  Add `+8p` or larger fixed-correction variants only when a migrated
   kernel proves that bound is actually needed.
4. Migrate one upper kernel at a time with visible correction and normalization
   calls.
5. Remove explicit `fp8_cond_sub_p`, `fp8_cond_sub_2p`, or `fp8_cond_sub_4p`
   calls when they are only pre-mul/sqr tightening and the local REDC input
   proof plus regression test show they are unnecessary.
6. Normalize only at real boundaries: protocol comparisons, conversion to scalar
   representation, byte encoding, hash input, or dlog/Weil-pairing handoff.

Candidate helper names:

- `fp8_add_raw_carry`
- `fp8_sub_add2p`
- `fp8_sub_add4p`
- `fp8_cond_sub_2p`
- `fp8_cond_sub_4p`
- `fp2_add_8x1x1w_raw`
- `fp2_sub_8x1x1w_add2p`
- `fp2_sub_8x1x1w_add4p`
- `fp2_add_4x2x1w_raw`
- `fp2_sub_4x2x1w_add2p`
- `fp2_sub_4x2x1w_add4p`

The exact names can change to match local style, but the important constraint is
that correction and boundary normalization stay visible at call sites.  Do not
create a second multiplication or squaring API just to spell out the lazy output
contract.

## AVXSIKE Kernel Style

New kernel helpers must follow the repo-local AVXSIKE vector-kernel style from
`.opencode/skills/avxsike-vector-kernel-style/SKILL.md`.

- Keep the algebraic schedule visible in the owning kernel body.  Do not hide
  one-off shuffles, blends, carry chains, or correction steps behind tiny
  wrappers.
- Add a helper only when it is a reusable field primitive, a stable packing or
  unpacking boundary, a canonical conversion boundary, or a test/profiling hook.
- Prefer fixed-contract helper names such as `sub_add2p`, `sub_add4p`,
  `cond_sub_2p`, and `cond_sub_4p` over a runtime `C` parameter that hides the
  range proof.
- Put lane layout, algebraic value, and range comments at the operation that
  establishes the value, for example:

```c
fp8_add_raw_carry(&t0, &a0, &a1);   // t0 = a0 + a1 [4p], inputs [2p]
fp8_sub_add2p(&t1, &a0, &a1);       // t1 = a0 - a1 [4p], inputs [2p]
fp8_montgomery_mul(&t2, &t0, &t1);  // t2 = (a0+a1)(a0-a1) [2p], REDC reset
```

If a later consumer really needs `< 2p` before multiplication, show the
tightening explicitly and explain the consumer:

```c
fp8_cond_sub_2p(&t1, &t1);          // t1 [2p], required by the next linear tail
```

- Preserve layout-bearing suffixes such as `8x1x1w`, `4x2x1w`, and `2x4x1w`.
- Use explicit temporaries and visible AVX operations in low-level kernels.  The
  lazy range comments are part of the schedule audit trail.
- Do not silently introduce lazy semantics into an existing strict path.  Lazy
  helper calls should be visible in migrated kernels and backed by differential
  tests.

## Suggested Implementation Order

1. Extend GF range tests.
   - Keep the existing Montgomery lazy-range test.
   - Add tests for raw add, `+2p`/`+4p` subtraction correction,
     `cond_sub_2p`/`cond_sub_4p`, wider fixed-correction cases when introduced,
     and the `fp2` pre-add/pre-sub bound.
   - Compare canonical bytes or scalar field values, not raw RADIX-52 limbs.

2. Add low-level opt helpers.
   - Implement raw-add, fixed-constant subtraction correction, and power-of-two
     conditional subtraction helpers in
     `src/gf/opt/poke_lvl1/fp431_vec.h`.
   - Update existing `fp2_mul_*` and `fp2_sqr_*` schedules in
     `src/gf/opt/gfx/fp2_vec.c` to rely on the lazy `fp8` Montgomery output
     contract instead of calling a second lazy API.
   - Keep strict normalization as explicit boundary code, not as duplicate
     multiplication or squaring wrappers.

3. Migrate a theta-chain slice first.
   - Good first targets are linear/hadamard and generic-eval layers in
     `src/hd/opt/hdx/generic_step.c`.
   - These paths are protocol-relevant through keygen and decrypt, and their
     range growth is easier to model than a full ladder.
   - Before tightening a Hadamard output, check whether the next operation is a
     square or multiplication.  Typical generic-eval chains can carry `< 4p` or
     `< 8p` directly into the next REDC reset, and theta precompute can
     conservatively reach `< 16p` before a reset.

4. Migrate 4x2 `xDBLADD` and `xDBLMUL` schedules.
   - These contain many explicit `fp8_cond_sub_p` calls after `fp2` mul/sqr.
   - Each subtraction needs a local `C` rather than a global rule.

5. Migrate protocol `xMUL`, `ladder3pt`, `vxadd`, `vec_3isog`, and
   `vec_biscalar` paths.
   - These are the visible opt protocol kernels called from
     `src/poke/opt/pokex/poke.c`.
   - Migrate only after the helper contracts and first kernel test are stable.

6. Add protocol-level smoke tests and benchmarks.
   - Run field, vector EC, encrypt/decrypt, KEM, and profile tests after each
     protocol-critical migration.
   - Keep only rewrites that are correctness-neutral and benchmark-neutral or
     faster.

## What Can Be Better Than A Naive Implementation

- Do not add a duplicate `fp2_mul` or `fp2_sqr` family.  The branch target is to
  change the existing opt multiplication and squaring contract after the bottom
  `fp` strict reduction is removed, while making boundary normalization explicit.
- Put the local range bound near every migrated subtraction and before every
  multiplication or squaring reset point.
- Use per-kernel constants for subtraction correction.  A single global
  conditional add value will either be wrong for some schedules or too expensive
  everywhere.
- Fuse linear layers when a later multiplication or squaring will reset the
  range anyway.
- Do not make `< 2p` the default precondition for multiplication or squaring.
  The default precondition is "all internal REDC inputs fit the tested window".
- Prefer one canonicalization at a kernel boundary over many strict reductions
  inside the kernel body.
- If a kernel is a pure linear tail, delay normalization to the last linear
  operation and fold correction into existing subtractions where possible.
- Keep layout-specific helpers separate.  `8x1x1w`, `4x2x1w`, and `2x4x1w`
  packing have different lane meaning and should not share opaque range comments.
- Measure before keeping a rewrite.  Removing reductions may expose more
  instruction-level parallelism, but extra correction constants or larger carry
  chains can erase the win.

## Test Plan

Baseline tests before and during migration:

```bash
ctest -V -R "poke_test_gf_poke_lvl1_fp8_mont_lazy_range"
ctest -V -R "poke_test_gf_poke_lvl1_fp8_vec_scalar"
ctest -V -R "vec-ec.test_poke_lvl1|ladder3pt-compare.test_poke_lvl1|biscalar-8x.test_poke_lvl1"
ctest -V -R "xmul-4way-protocol.test_poke_lvl1|poke-vxadd-xadd.test_poke_lvl1|poke-encrypt-comparison.test_poke_lvl1"
ctest -V -R "poke-test_poke_lvl1|poke-kem-test_poke_lvl1"
```

Add new tests with each migrated helper or kernel:

- Randomized range tests for inputs at the claimed bound.
- Edge tests near `0`, `p`, `2p`, the selected subtraction constant, and the
  REDC input limit.
- Scalar-oracle comparisons after canonicalization.
- Protocol-shaped tests for every migrated upper kernel.

Benchmarks should include the directly touched helper and the nearest protocol
profile.  For protocol-level changes, include `poke-encrypt-profile_poke_lvl1`
when the touched path affects encryption.

## Open Risks

- Constant-time correction masks must remain `0x00000000` or `0xFFFFFFFF`.
- One `+p` correction is invalid for lazy values above `p`.
- Larger lazy values must still fit the 9x52 representation and the IFMA
  accumulator assumptions used by the current assembly-style intrinsics.
- Boundary conversion code can compare or encode different representatives if
  normalization is skipped at the wrong point.
- A range proof for one lane layout does not automatically transfer to another.
- The experimental `407297p` REDC window is strong guidance for this tree, but
  each migrated schedule still needs a local proof and test.

## Initial Acceptance Criteria

- Strict helpers and existing tests still pass when strict wrappers are used.
- New lazy helper tests prove both correctness and output range.
- The first migrated upper kernel passes its scalar oracle and records its input
  and output range contract.
- Protocol smoke tests pass after each protocol-critical migration.
- Benchmarks are neutral or faster for the migrated path; otherwise the local
  lazy rewrite should be reverted or narrowed.
