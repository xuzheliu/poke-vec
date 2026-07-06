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

## Current `fp2` Multiplication and Squaring Contracts

The current optimized `poke_lvl1` vector `fp2` multiplication interfaces use
`< 4p>` as the normal caller contract and return components below `< 2p>`.
The `8x1x1w` and `4x2x1w` layouts also have dirty-input coverage for the
`< 8p>` loop-boundary cases needed by future `xDBLMUL` work.

| Interface | Input contract | Output contract | Current implementation note |
|-----------|----------------|-----------------|-----------------------------|
| `fp2_mul_8x1x1w` | `< 8p` for the tested loop-boundary case; `< 4p` is the normal caller contract | `< 2p` | Pre-adds reach `< 16p` in the widened test case; REDC resets products, and the final imaginary recombination is tightened with `cond_sub_4p` then `cond_sub_2p`. |
| `fp2_mul_4x2x1w` | `< 8p` for the tested loop-boundary case; `< 4p` is the normal caller contract | `< 2p` | Direct component products enter REDC; the final mixed add/sub only sees product outputs below `< 2p`. |
| `fp2_mul_2x4x1w` | `< 4p` | `< 2p` | Direct component products enter REDC; the selector helper only sees product outputs below `< 2p`. |
| `fp2_mul_2x2x2w` | `< 4p` | `< 2p` | Direct component products enter REDC. There is no entry reduction before the multiplication. |

The current optimized `poke_lvl1` vector `fp2` squaring interfaces also use
`< 4p>` as the normal caller contract and return components below `< 2p`, but
the amount of internal tightening differs by layout.  The `8x1x1w` and
`4x2x1w` layouts now have dirty-input coverage for the `< 8p>` loop-boundary
square cases.

| Interface | Input contract | Output contract | Current implementation note |
|-----------|----------------|-----------------|-----------------------------|
| `fp2_sqr_8x1x1w` | `< 8p` for the tested loop-boundary case; `< 4p` is the normal caller contract | `< 2p` | Pre-add and pre-sub values can reach `< 16p`; the pre-sub correction now uses `+8p` so dirty inputs with `im > re + 4p` remain valid. |
| `fp2_sqr_4x2x1w` | `< 8p` for the tested loop-boundary case; `< 4p` is the normal caller contract | `< 2p` | Pre-add and pre-sub values can reach `< 16p`; the pre-sub correction now uses `+8p` so dirty inputs with `im > re + 4p` remain valid. |
| `fp2_sqr_2x4x1w` | `< 4p` | `< 2p` | Direct component products enter REDC; the selector helper only sees product outputs below `< 2p`. |
| `fp2_sqr_2x2x2w` | `< 4p` | `< 2p` | Uses the direct lazy mixed-layout square: raw `a0+a1`, `+4p`-corrected `a0-a1`, then the Montgomery REDC boundary. The production `vec_3isog` path accepts this after the fixed `2x2x2w` add/sub layers use real `2p` correction and the internal get/xTPL doublings reduce with `cond_sub_2p`. |

These contracts are for the optimized vector implementation in
`src/gf/opt/gfx/fp2_vec.c`.  They do not change the scalar reference field API.

## Current Upper-Kernel Migration Notes

The `8x1x1w` Hadamard helper in `src/ec/opt/vec_ecx/curve.c` now keeps its
natural lazy output range.  `mp2_hadamard_8x1x1w` assumes input components below
`< 2p>` and returns pairwise sum/difference components below `< 4p>`; it no
longer applies an unconditional `cond_sub_2p` to both real and imaginary parts.
Current production callers consume that `< 4p>` value through an existing REDC
reset:

- `xDBLADD_2x4x1x1w`: Hadamard output feeds `fp2_mul_8x1x1w` or
  `fp2_sqr_8x1x1w`.
- `vxadd_2x4x1x1w`: Hadamard output feeds `fp2_mul_8x1x1w` or
  `fp2_sqr_8x1x1w`.
- `eval_3_isog_4x2x1x1w`: Hadamard output feeds `fp2_mul_8x1x1w` or
  `fp2_sqr_8x1x1w`.
- Cubical ladder2x preparation: Hadamard output is packed into the next
  `fp2_mul_8x1x1w` or square-building layer, both of which accept `< 4p>`.

The loop-boundary double outputs in `xDBLMUL_1x4x2x1w` and
`xDBLMUL_2x4x1x1w` now use a complete `< 4p>` loop-state schedule.  The
first next-round Hadamard after a widened `M0` state uses `+4p` subtraction
correction, so its sum/difference outputs may be below `< 8p>` and feed the
`fp2_mul_4x2x1w` or `fp2_mul_8x1x1w` REDC boundary directly.  The double
writeback leaves `DBL_X_pair` and `F_twice` below `< 4p>`, forms `DBL_Z_pair`
below `< 6p>`, then tightens only that value back below `< 4p>` before storing
the next `M0` state.  Both exported interfaces normalize the selected final
point before returning, which is the missing boundary step from the earlier
protocol-input experiment.  The focused `xdbmul-protocol-input.test_poke_lvl1`
regression wraps the production `xDBLMUL_1x4x2x1w_package` and
`xDBLMUL_2x4x1x1w` symbols while running `keygen/encrypt/decrypt`, so it
validates actual intermediate-curve inputs against the scalar oracle instead
of only `E0`/basis inputs.

The retired `4x1x2w` field family and its `xMUL_4x1x1x2w` wrapper have
been removed from the optimized tree. The protocol-facing 4-way xMUL path
uses the `4x2x1x1w` layout, so the lazy-reduction audit and tests now track
that production layout instead of carrying the old comparison-only interface.

The `2x2x2w` three-isogeny and tripling kernels no longer apply standalone
`fp4_cond_sub_p` calls immediately before `fp2_sqr_2x2x2w` or
`fp2_mul_2x2x2w`.  The relevant values are produced below `< 4p>`, and the
current multiplication/squaring interfaces accept that range and return `< 2p>`.
`fp2_sqr_2x2x2w` now uses this contract directly instead of first reducing the
packed input to `< p>`.

The `recover_y_from_p_and_pmQ_2x4x1w` numerator path keeps `xQ + xP` as a raw
`< 4p>` value and forms `xQ + xP + 2A` below `< 6p>` before the next
`fp2_mul_2x4x1w` REDC reset.  Its final numerator subtraction uses `+4p`
correction, so the raw numerator may stay below `< 6p>` and is reduced by the
following `fp2_mul_2x4x1w`.  This is a local direct-product use of the 2x4
layout; it does not widen the global pre-add-heavy `fp2` contract.
The `2A` term itself remains strict `< 2p>`.  An audit of the alternative
schedule showed that keeping `2A` raw would push `xQ + xP + 2A` to `< 8p>`,
requiring an extra `cond_sub_4p` before the multiply and wider correction when
subtracting `2A` later.  That is not a useful local simplification under the
current `< 4p>` `fp2_mul_2x4x1w` contract.

The vector EC regression now includes a nonzero-`A` recovery lane using the
test curve `y^2 = x^3 + 6*x^2 + x`.  A deliberate mutation of `2A` into
`A-A` still passed the old `CURVE_E0` lane but fails this new lane, so the
test now covers the term that prevents the raw-`2A` shortcut above from being
silently miscompiled.

The HD theta precomputation path now keeps the pre-square pairwise sums and
differences lazy when they are immediately consumed by a vector square:

- `theta_precomp_1x8x1x1w` forms `X0 = a | b | c | d | a+b | a-b | c+d | c-d`
  with raw `+` and `+2p` subtraction correction.  The `a±b` and `c±d` lanes are
  below `< 4p>` and feed directly into `fp2_sqr_8x1x1w`.
- The same function forms `X1 = A+B | A-B | C+D | C-D | ...` from the lazy
  `< 4p>` `U` coordinates using raw `+` and `+4p` subtraction correction;
  these lanes are below `< 8p>` and feed directly into `fp2_sqr_8x1x1w`.
- `theta_precomp_1x4x2x1w` keeps `Ppm` below `< 4p>` from the original theta
  coordinates, and keeps `Upm` below `< 8p>` from the lazy `< 4p>` `U`; both
  pre-square layers feed `fp2_sqr_4x2x1w`.

The inner Hadamard layers that construct `U` now use a bounded lazy schedule
instead of forcing both layers back to `< 2p>`.  The pair layer is kept below
`< 4p>` with raw add and `+2p` subtraction correction.  The cross-pair layer
then uses raw add and `+4p` subtraction correction followed by `cond_sub_4p`,
so `U` itself is below `< 4p>`.  This lets the following `U +/- pair`
pre-square layer stay below `< 8p>` and feed the current `fp2_sqr_8x1x1w` or
`fp2_sqr_4x2x1w` REDC boundary.  Do not leave `U` fully below `< 8p>` here: the
next `U +/- pair` layer would reach `< 16p>`, beyond the current square input
contract.

The generic theta-evaluation Hadamards now have explicit `lazy_Hadamard`
variants for call sites whose output is immediately squared or multiplied, or
whose chain-internal slot output is consumed by the next round's square/multiply
schedule:

- `theta_pair_hadamard_8x1x1w` keeps its natural pair-layer output below
  `< 4p>`.  Strict callers use `theta_pair_hadamard_strict_8x1x1w` to preserve
  the old `< 2p>` Hadamard contract.
- `theta_lazy_hadamard_2x` and `theta_lazy_hadamard_4x` now keep both Hadamard
  layers lazy.  Their final layer uses `+4p` subtraction correction and returns
  values below `< 8p>` for the next `fp2_sqr_8x1x1w` or `fp2_mul_8x1x1w`.
- `theta_lazy_hadamard_8x` applies the same `< 8p>` rule to the direct
  8-point generic eval layout: the first coordinate layer stays below `< 4p>`,
  and the second layer uses raw add plus `+4p` subtraction correction.
- `theta_lazy_hadamard_high_8x1x1w` applies the same rule only to the high half
  of the codomain `H(B) | I` value.  The `I` half is copied unchanged, while the
  high `H(B)` half stays below `< 8p>` and is consumed by
  `theta_precomp_1x4x2x1w_3m1s` through its first square/multiply reset.
- `theta_codomain_8torsion_1x8x1x1w`, `theta_dbl_2x`,
  `theta_generic_eval_2x`, `theta_generic_eval_2x_no_h`,
  `theta_generic_eval_4x`, `theta_generic_eval_4x_no_h`, and
  `theta_generic_eval_8x` use the `lazy_Hadamard` helpers at every local
  Hadamard whose output either feeds an immediate REDC reset or remains inside
  the chain-internal slot array for a following square/multiply consumer.  The
  `_no_h` variants still omit the final Hadamard entirely.

The HD gluing `jac_addcomponents_4x2x1w` path now leaves two local `< 4p>`
values for their immediate REDC consumers:

- `lambda = x1*z2^2 - z1^2*x2` is produced with `+2p` correction below `< 4p>`
  and is consumed directly by `fp2_sqr_4x2x1w`.
- `gamma = A*(z1*z2)^2 + x1*z2^2 + z1^2*x2` is produced below `< 4p>` and is
  consumed directly by `fp2_mul_4x2x1w`.

The `U`, `V`, and `W` outputs remain in the strict `< 2p>` window.  Other sums
inside `jac_addcomponents_4x2x1w`, such as the `t4`/`t5` values feeding later
subtractions or output components, still need their existing tightening unless
the downstream correction constants and output contracts are migrated together.

The gluing ProductToTheta linear tails now accumulate the four matrix-column
products lazily and normalize once at the output boundary:

- `gluing_product_to_theta_2x` keeps the partial sum below `< 4p>`, then
  `< 6p>`, then `< 8p>`, and finishes with `cond_sub_4p` plus `cond_sub_2p`
  on both components so the public output remains below `< 2p>`.
- `gluing_product_to_theta_4x` uses the same schedule independently for the
  `xy` and `zt` output registers.

This is a pure linear-tail migration rather than a REDC-input migration: the
normalization is delayed to the ProductToTheta output boundary because callers
include comparison and unpacking tests as well as later multiplication/squaring
consumers.

The production special gluing evaluation path now uses an internal
`gluing_product_to_theta_2x_lazy` helper instead of the public strict
`gluing_product_to_theta_2x` wrapper:

- `gluing_eval_special_2x` consumes the ProductToTheta output immediately with
  `fp2_sqr_8x1x1w`, so the internal `< 8p>` result can be left unnormalized and
  reset by the square.
- The public `gluing_product_to_theta_2x` API still normalizes to `< 2p>`; this
  keeps the existing direct ProductToTheta tests and external callers on the
  strict contract.
- A broader experiment that also used the lazy ProductToTheta output in
  `gluing_codomain_lowlat_1x8x1x1w` and `gluing_eval_components_2x` passed
  correctness but benchmarked noisy-to-regressive on pinned `hd-gluing-step`
  samples, so only the special-eval lazy consumer is kept.

A fresh pinned-core sample of the kept tree measured `gluing_eval_special_2x`
at `5889.95` cycles/batch, versus the root `performance.md` row at `6584.29`.
That is a local improvement in this sample, but the neighboring
`hd-gluing-step` rows still move by comparable single-run noise, so this should
not be treated as a stable chain-level gain without repeated median runs.

The `gluing_codomain_lowlat_1x8x1x1w` Hadamard tree keeps only its second layer
lazy:

- The first `H4x2` layer after `fp2_sqr_8x1x1w` remains strict, so the next
  Hadamard starts from `< 2p>` inputs.
- The second layer now forms the `xy+zw` and `xy-zw` contributions with raw
  addition and `+2p` subtraction correction.  These values are below `< 4p>`
  and are immediately packed into the operands of the final `fp2_mul_8x1x1w`,
  which resets them to `< 2p>`.
- Both Hadamard layers must not be made raw under the current contract: doing
  so would let the second layer reach `< 8p>` in a theta schedule that has not
  been range-tested or benchmarked as a loop-boundary case.

The same two-layer rule is used in the gluing evaluation paths before their
frame multiplications:

- `gluing_eval_components_2x` keeps the first Hadamard after
  `fp2_mul_8x1x1w(&T.c, &Up.c, &Um.c)` strict, then forms the second-layer
  `xy+zt` and `xy-zt` contributions lazily below `< 4p>`.  The following
  `fp2_mul_8x1x1w(&T.c, &T.c, yyxx)` resets those values to `< 2p>`.
- `gluing_eval_special_2x` keeps the first Hadamard after
  `fp2_sqr_8x1x1w(&t1.c, &t1.c)` strict, then forms the second-layer
  `xy+zt` and `xy-zt` contributions lazily below `< 4p>`.  The following
  frame multiplication by `I->c` resets them to `< 2p>`.
- The final output Hadamards in both functions remain strict because they cross
  a theta-point output boundary rather than feeding an immediate REDC reset.

The HD splitting-index candidate producer now keeps only the pre-square
sum/difference layers lazy:

- `get_index_splitting_candidates_1x` forms the `a±b`, `c±d`, `a±c`,
  `b±d`, `a±d`, and `b±c` inputs with raw addition and `+2p` subtraction
  correction.  These lanes are below `< 4p>` and are immediately consumed by
  `fp2_sqr_8x1x1w`.
- The later Hadamard layers that produce the candidate zero-test values remain
  strict for now.  They are a pure linear tail into a splitting selection
  boundary; `get_index_splitting_1x` canonicalizes for the zero mask, but the
  intermediate candidate range and tests should be migrated separately before
  removing those reductions.

The first theta-chain gluing handoff keeps the second Hadamard layer lazy:

- `theta_chain_hadamard_2x52` still tightens its first pairwise Hadamard layer
  to `< 2p>`, because making both Hadamard layers fully lazy would produce an
  output wider than the current `< 4p>` input contract for the following theta
  precompute square.
- Its second layer now uses raw addition and `+2p` subtraction correction, so
  the high-half `current_null` lanes passed to `theta_precomp_1x4x2x1w` are
  below `< 4p>` and are reset by the first `fp2_sqr_4x2x1w`.
- This is local to the initial chain/gluing handoff.  Later `current_null`
  values coming from `theta_codomain_8torsion_1x8x1x1w` still use their
  existing strict boundaries.

The final theta-chain splitting matrix application also delays one linear
tightening point:

- `theta_chain_apply_splitting_slot_2x52` keeps its first adjacent-pair sum
  strict, then forms the final `row_sum = sum + cross` with raw addition.  The
  selected output coordinates are therefore below `< 4p>`.
- In `theta_chain_apply_final_splitting_2x52`, the `B0` row-sum output feeds
  `theta_to_product_1x4x2x1w`, whose first operation is `fp2_sqr_4x2x1w`.
  Product slots feed `theta_product_point_to_montgomery_2x`, whose first
  operations are `fp2_mul_8x1x1w`.
- The first sum is intentionally not made raw here: doing so would make the
  second raw row sum reach `< 8p>`.  The low-level 4x2 square now has a dirty
  `<8p>` regression, but this theta handoff still needs its own range test and
  benchmark before changing the schedule.

The `fp2postmix_8x1x1w` final `< p>` tightening has now been removed from
the `xDBLADD_2x4x1x1w` postmix.  The underlying `fppostmix_8x1w` still returns
components below `< 2p>`, so the loop-carried state contract for the next
Hadamard remains unchanged; only the unnecessary strict canonicalization is
skipped.  This was rechecked with the 2x4 xMUL/ladder tests, `poke-test`,
`poke-kem-test`, and wrapped xDBLMUL protocol-input coverage.

The 8-way cubical ladder used by the optimized dlog/Weil front-end is a real
protocol path, unlike `cubical_ladder2x_direct_2x4x1w` which remains
comparison-only.  `src/poke/opt/pokex/poke.c` calls
`ec_dlog_weil_35_pairing_parallel_52` in keygen and
`ec_dlog_weil_5_pairing_parallel_52` in decrypt; those `_52` front-ends call
`cubical_ladder8x_8x1x1x1w` from `src/ec/opt/vec_ecx/biextension_vec.c`.
They also call `cubical_ladder2x_2x4x1x1w` for the last two pairing jobs, so
the packed ladder2x path is production-relevant in the dlog `_52` front-end even though
the standalone cubical ladder2x harnesses are still test/benchmark integration
points.

The private 8x1 cubical `cadd`/`cdbl` kernels now keep their local pre-REDC
linear layers lazy:

- In `cubical_cadd_8x1x1x1w`, `XP+ZP`, `XP-ZP`, `XQ+ZQ`, and `XQ-ZQ` are
  produced below `< 4p>` and immediately consumed by `fp2_mul_8x1x1w`.
  The later `u+v` and `u-v` values are also left below `< 4p>` for the
  following `fp2_sqr_8x1x1w`.
- In `cubical_cdbl_8x1x1x1w`, `X+Z`, `X-Z`,
  `(X+Z)^2-(X-Z)^2`, and `A24*t2+(X-Z)^2` are left below `< 4p>` for their
  immediate square or multiply consumers.
- A deliberate red-test mutation in the first 8x1 cubical add made
  `dlog-weil-parallel.test_poke_lvl1` fail in
  `ec_dlog_weil_5_pairing_parallel`, so the existing dlog regression covers
  this production ladder arithmetic.
- With `dlog-weil-parallel-bench_poke_lvl1 10 3`, a strict-local comparison
  measured `opt_ec_dlog_weil_5_pairing_parallel` at `2404399.33` median cycles
  and `opt_ec_dlog_weil_35_pairing_parallel` at `7954869.33` median cycles.
  The restored lazy version measured `2312629.33` and `7614288.00` median
  cycles respectively in the fresh sample.  The result is a local benchmark
  improvement, with the exact margin still subject to cycle-counter noise.

The `cubical_ladder2x_2x4x1x1w` postmix still keeps its `dX` and `dZ`
writeback strict.  These values are loop-carried into the next fused
`CDBL2CADD_2x4x1x1w` step, which performs the entry Hadamards internally.  The new
`cubical-postmix-protocol-input.test_poke_lvl1` regression wraps the production
`cubical_ladder2x_2x4x1x1w` symbol during `keygen/encrypt/decrypt` and
checks the actual intermediate-curve inputs against the scalar
`biext_ladder_qq4_reference` oracle.  A complete `< 4p>` postmix experiment
with `+4p` cubical Hadamards passed that protocol wrapper, the cubical Weil
test, the dlog `_52` regression, and protocol/KEM smoke tests, but it regressed
the local pinned-core `cubical-ladder2x-bench_poke_lvl1 10 10` samples:
`cladder2x` moved from about `4.30M/4.37M` strict median cycles to
`4.80M/4.82M` lazy median cycles.  The writeback therefore remains strict for
performance, not correctness.

The previous strict `get_3_isog_1x2x2x2w` and `xTPL_1x2x2x2w` internal
`fp4_add_mod` doublings are now migrated to alias-safe raw add plus
`cond_sub_2p`: this keeps their outputs below `< 2p>` while allowing
`fp2_sqr_2x2x2w` to return lazy `< 2p>` values.  The necessary companion change
is that the fixed `2x2x2w` add/sub helpers now use real `P52_X2` correction,
not the legacy `vp434x2` alias that represented only `p` in this tree.  Verified
with `poke_test_gf_poke_lvl1_fp8_lazy_helpers`, `vec-ec.test_poke_lvl1`,
`vec3isog-protocol-diff.test_poke_lvl1`, `ladder3pt-compare.test_poke_lvl1`,
`biscalar-8x.test_poke_lvl1`, and `poke-test_poke_lvl1`.

The remaining strict `ec/opt` additions, subtractions, and conditional
reductions after this audit are intentional boundaries rather than obvious
pre-REDC tightening points:

| Site | Production status | Why it stays strict for now |
|------|-------------------|-----------------------------|
| `biextension_vec.c`: private `cubical_cadd_2x4x1w` / `cubical_cdbl_2x4x1w` | Not a protocol path; only the comparison-oriented `cubical_ladder2x_direct_2x4x1w` calls these direct 2x4 helpers. | The optimized dlog `_52` path uses the migrated 8-way cubical helpers plus `cubical_ladder2x_2x4x1x1w` for the final two jobs. Migrating the direct 2x4 comparison ladder can still be done for benchmark symmetry, but it is outside the current production-path target. |
| `curve.c`: `recover_y_from_p_and_pmQ_2x4x1w` strict `2A` | Test/vector recovery helper; the current nonzero-`A` regression covers the term. | Keeping `2A` raw would make `xQ+xP+2A` reach `< 8p>`, which exceeds the documented `< 4p>` input contract of the current 2x4 `fp2_mul` interface and would require an extra tightening step before the multiply. |
| `curve.c`: `xDBLMUL_1x4x2x1w` and `xDBLMUL_2x4x1x1w` double-state writebacks | Production path; called from optimized keygen/decrypt. | A complete `<4p>` loop-state schedule passes local xDBLMUL tests and benchmark samples but fails both `poke-test_poke_lvl1 100` and the wrapped `xdbmul-protocol-input.test_poke_lvl1` decrypt path; keep the writeback strict. |
| `curve.c`: `fp2postmix_8x1x1w` final `cond_sub_p` | Migrated in the 2x4 `xDBLADD_2x4x1x1w` production path. | `fppostmix_8x1w` already tightens the mixed lanes back below `< 2p>`, which is the next-round Hadamard input contract. Removing the final strict `< p>` canonicalization keeps the loop boundary unchanged and passes the protocol-shaped checks listed above. |
| `curve.c`: `cubical_dbl_postmix_terms_8x1x1w` `dX`/`dZ` writeback | Production-relevant through `cubical_ladder2x_2x4x1x1w` in dlog `_52`. | A `<4p>` postmix schedule with wider cubical Hadamards passes protocol-shaped wrapper coverage but regresses the pinned-core cubical ladder benchmark, so the strict writeback stays. |
| `dlog_weil_parallel.c`: `fp2_is_one_mask_4x_packed` `cond_sub_p` | Dlog comparison/output helper. | This is a canonical comparison boundary, not a pre-multiply or pre-square tightening point. |

After this scan and the `fp2postmix_8x1x1w` cleanup, there is no remaining
strict add/sub or conditional-reduction site in the optimized production
`ec/opt` path that can be removed solely by relying on the existing `< 4p>`
`fp2_mul_*`/`fp2_sqr_*` contracts.  The next real optimization frontier is no
longer an obvious loop writeback in xDBLMUL or cubical postmix; both have
protocol-shaped coverage and both currently stay strict for correctness or
performance reasons.  Future work should target a different production boundary
or a lower-overhead fused Hadamard/postmix schedule before revisiting these
loop-carried states.

A mechanical rescan using

```text
rg -n "fp2_(add|sub)_(8x1x1w|4x2x1w|4x1x2w|2x4x1w|2x2x2w)\(|fp4_(add|sub)_mod\(|fp[48]_cond_sub_(p|2p|4p)|fp2postmix|mp_sub_p2_4x2w" src/ec/opt/vec_ecx src/ec/opt/include src/poke/opt/pokex
```

matches the table above: the only remaining strict `ec/opt` hits are the
non-production direct `2x4` cubical helpers, the `recover_y` `2A` term, the
xDBLMUL double-state writebacks, the cubical postmix/writeback boundaries, the
documented `get_3_isog`/`xTPL` `2x2x2w` fixed-range layers, and the dlog
comparison reduction.  The duplicate `get3isog_trace_*` and
`xtpl_stage1681_trace` hits are test-trace copies of the same production
instructions.

The remaining strict `hd/opt` linear layers in the production
`theta_chain_compute1x` path were also re-scanned after the `2x2x2w` audit:

| Site | Production status | Why it stays strict for now |
|------|-------------------|-----------------------------|
| `generic_step.c`: first-layer pair Hadamards inside the `lazy_Hadamard` helpers | Production path through `theta_dbl_2x`, `generic_eval_hp`, and `theta_chain_compute1x`. | Immediate-REDC call sites, the generic-eval chain-internal final Hadamards, and the high-half codomain `H(B)` handoff now use the `lazy_Hadamard` helpers. The remaining strict first layer keeps the lazy output below `<4p>` instead of widening the whole theta schedule to `<8p>`. |
| `generic_step.c`: theta precomp inner `U` Hadamards | Production path through `theta_precomp_1x8x1x1w` and `theta_precomp_1x4x2x1w(_3m1s)`. | The later `A±B` and `C±D` pre-square layers are already lazy. Making the inner `U` Hadamards lazy would widen the following pre-square layer beyond the documented normal `<4p>` contract and needs a separate range test plus benchmark. |
| `gluing_step.c`: change-of-basis determinant, matrix extraction, codomain/components ProductToTheta outputs, and final eval Hadamards | Production path through the first gluing handoff and subsequent generic/gluing evals. | These values cross scalar inversion, matrix extraction, theta-point output, or final writeback boundaries. The local second Hadamard layers that feed frame multiplications are already lazy, and `gluing_eval_special_2x` now uses the internal lazy ProductToTheta output before its immediate square. A broader lazy ProductToTheta rewrite for codomain/components passed correctness but benchmarked noisy-to-regressive, so those remaining strict calls are not kept. |
| `spiliting_step.c`: candidate zero-test Hadamards and product-to-Montgomery outputs | Production path at final splitting/writeback. | Candidate selection uses canonical zero masks, and product-to-Montgomery outputs feed the chain writeback rather than a following REDC reset. The final splitting row sums that do feed `theta_to_product_1x4x2x1w` or `theta_product_point_to_montgomery_2x` are already kept below `<4p>`. |

Fresh pinned-core `hd-generic-step 400 30` sampling showed that the earlier
`4632830.20` single run was a small-`chain_reps=10` noise sample rather than a
stable regression.  Before the first `lazy_Hadamard` change, three
`chain_reps=30` runs measured `theta_chain_compute1x` at roughly `3.72M`,
`3.77M`, and `3.69M` cycles.  With the one-layer `lazy_Hadamard` helpers, the
same benchmark measured about `3.61M`, `3.53M`, and `3.60M` cycles.

A follow-up `hd-generic-step 400 100` A/B check re-tested the two noisier
candidates: the high-half codomain `H(B)` Hadamard and the final Hadamards in
`theta_generic_eval_2x`, `theta_generic_eval_4x`, and
`theta_generic_eval_8x`.  An initial candidate run had a noisy staged median of
about `3.787M` cycles, close to the strict-final baseline median of about
`3.735M`.  Repeating after the baseline check gave a candidate staged median of
about `3.566M`, and a same-window strict-final baseline spot-check gave about
`3.712M`.  The final kept tree rechecked at about `3.576M` over a shorter
four-run sample.  The mixed compute+writeback row still fluctuates more, but
the staged `theta_chain_compute1x` sub-benchmark supports keeping these two
additional lazy Hadamard sites.

## LV3 8P Experiment Track

Keep the "8P producer / 8P consumer" work as a separate experiment track until
LV5 has the same low-level field shape as `radix51opt` and `r51p648`.  In the
committed LV3-style shape, `fp2_mul_8x1x1w`, `fp2_sqr_8x1x1w`,
`fp2_mul_4x2x1w`, and `fp2_sqr_4x2x1w` consume dirty `< 8p>` inputs directly:
the multiply pre-adds can reach `< 16p>`, the square pre-subtraction uses
`sub_add8p`, and the Montgomery REDC reset brings the actual products back to
the normal lazy field range.  The existing `poke_lvl1` dirty-input tests check
this for both `8x1x1w` and `4x2x1w`.

The current LV5 `r51p863` implementation is intentionally not yet treated as
equivalent to that shape.  Its default `fp2_51_mul8x1x1`,
`fp2_51_sqr8x1x1`, `fp2_51_mul4x2x1`, and `fp2_51_sqr4x2x1` entry paths still
perform `cond_sub4p` followed by `cond_sub2p` on their inputs before the main
schedule.  That makes them correctness-tolerant of `< 8p>` inputs, but it is
not the same contract as LV3/radix51opt because the caller-visible lazy range is
hidden by an eager entry tightening.  Before deleting more HD/EC strict wrappers
in LV5, first remove or replace those entry reductions with the LV3/radix51opt
schedule and keep the boundary tests below green.

The useful "8P output" candidates are the upper linear producers, not a new
public `fp2_mul` or `fp2_sqr` API:

- ProductToTheta 2x and 4x linear tails can accumulate four `< 2p>` product
  terms with raw additions: `< 2p>`, then `< 4p>`, then `< 6p>`, then `< 8p>`.
  The method is simply to omit the final `lt8p_to_lt2p` wrapper when the next
  consumer is an immediate `fp2_sqr_8x1x1w` or `fp2_sqr_4x2x1w`; keep the
  public ProductToTheta wrappers strict.
- Generic/theta Hadamard layers can expose `< 8p>` only when both layers are
  intentionally lazy.  The first layer uses raw add and `sub_add2p`, producing
  `< 4p>`; the second layer then uses raw add and `sub_add4p`, producing
  `< 8p>`.  This is the "just missing `cond_sub2p`" case.  It must stay local
  to call sites whose next operation is a tested REDC reset.
- The first chain/gluing handoff and the final splitting row sums are candidates
  for the same treatment, but they should be tested as handoff shapes rather
  than inferred only from the low-level field tests.  Current LV5 failures when
  deleting `theta_reduce_lt8p_to_lt2p` show that these boundaries are still
  coupled to surrounding schedule details.
- `jac_addcomponents_4x2x1w` is a smaller `< 4p>` version of the same idea:
  `lambda` and `gamma` can feed the following `fp2_sqr_4x2x1w` or
  `fp2_mul_4x2x1w` directly, while the public `U/V/W` outputs remain strict.

The LV5 boundary regression now records the experiment without changing the
production boundary contract:

- dirty `< 8p>` inputs are consumed by `fp2_mul_8x1x1w` /
  `fp2_sqr_8x1x1w` and by `fp2_mul_4x2x1w` / `fp2_sqr_4x2x1w`;
- four-term raw sums that actually exercise the high `< 8p>` range are consumed
  by both the `8x1x1w` and `4x2x1w` square paths; and
- the ProductToTheta 2x lazy shape is compared against the public strict wrapper
  before its immediate square.

This track is an optimization target, not the current LV5 rule.  If a later
change removes a strict HD/EC wrapper, it should state which producer above
created the `< 8p>` value, which `fp2_*` REDC consumer immediately resets it,
and which regression proves both the high-range bound and the scalar-oracle
equivalence.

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

New kernel helpers must follow the repo-local AVXSIKE vector-kernel style
documented in the global Codex skill `avxsike-vector-kernel-style`.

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
   - Run field, vector EC, encrypt/decrypt, KEM, and protocol-shaped regression
     tests after each protocol-critical migration.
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
smoke or vector regression test when the touched path affects encryption.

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
