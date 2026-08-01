# Mixed Cubical DBLADD Design

## Goal

Add a compare-only two-way cubical ladder whose round kernel follows the
`xDBLADD_2x4x1x1w` mixed DBL/ADD schedule and executes exactly
`2M8 + 1S8 + 1M4 + 1S4` per scalar bit.  Compare it in the same benchmark
batch with the existing `cladder2x` and `cladder2x_fused` paths without
changing the production caller.

## Scope

- Implement only the RADIX-51 P431 path under `src/ec/r51p431`.
- Keep `cubical_ladder2x_2x4x1x1w` as the production implementation.
- Keep `cubical_ladder2x_fused_2x4x1x1w` unchanged as the existing grouped
  comparison implementation.
- Add one new public compare-only wrapper named
  `cubical_ladder2x_mixed_2x4x1x1w`.
- Do not update `performance.md`; report experimental measurements separately.

## Round Data Flow

Each packed round operates on two independent cubical ladders.  In each
ladder, `S0` is doubled, one cADD combines `S0` with `S1`, and the other cADD
combines `S0` with `T`.

The new static round kernel, `CDBL2CADD_mixed_2x4x1x1w`, keeps these roles
visible in one AVXSIKE-style kernel body:

1. Pack the two `S0,T` cADDs in `4x2x1w` form.  One `M4` computes their four
   cross-products and one `S4` computes their four sum/difference squares.
   Preserve both Z results and the two X-square results.
2. Pack `S0,S1` for two simultaneous mixed cDBL/cADD operations in the same
   lane order used by `xDBLADD_2x4x1x1w`.  The antinormalized cubical
   difference is represented as `z1 = ix`, `x1 = 1`; the doubling coefficient
   is the affine `A` already used by the cubical path.
3. Follow the `xDBLADD_2x4x1x1w` Hadamard, first `M8`, Hadamard, and `S8`
   schedule directly.  The first `M8` jointly computes the two cADD
   cross-products and two cDBL square-type products for each ladder.
4. Customize the final premix and `M8`.  For each ladder its four multiplication
   slots contain the primary cADD X coefficient product, the remaining cADD X
   coefficient product, and the two independent cDBL products.  The cADD Z
   coordinates bypass multiplication by one and are restored from the saved
   square results in the final postmix.
5. Write the next packed `state_l/state_r` layout expected by the existing
   constant-time swap and extraction code.

The required arithmetic-call count in the round kernel is therefore exactly:

```text
2 * fp2_mul_8x1x1w
1 * fp2_sqr_8x1x1w
1 * fp2_mul_4x2x1w
1 * fp2_sqr_4x2x1w
```

No hidden extra field multiplication or square is permitted in packing,
postmix, or the wrapper.

## Reuse Boundary

The existing `xDBLADD_2x4x1x1w` function is not called directly.  A direct call
would retain the two cubical cADD Z multiplications by one, forcing the second
cADD pair's final coefficient products into another `M4` and producing
`2M8 + 1S8 + 2M4 + 1S4`.

Instead, the new kernel follows its visible schedule and lane conventions
inside `cubical_ladder_vec.c`.  One-off permutes, blends, and pack/postmix
operations stay inline; no family of short adapter helpers is introduced.

## Interfaces and Production Boundary

Declare `cubical_ladder2x_mixed_2x4x1x1w` beside the two existing 2x cubical
interfaces in `src/ec/r51p431/include/curve.h`.  Its signature matches the
existing wrappers so the correctness and benchmark harnesses can pass it
through their current function-pointer interface.

The production loop and `dlog_weil_parallel.c` remain unchanged.  Only tests
and `curve-bench --case cubical` call the new symbol.

## Correctness Strategy

Use a red-green test cycle:

1. Register the new wrapper in the existing cubical Weil comparison test before
   defining it and confirm the target fails because the symbol is absent.
2. Implement the wrapper and round kernel, then require the existing scalar
   Weil oracle comparison to pass for the original, grouped-fused, and mixed
   paths.
3. Run the focused cubical correctness case and the protocol differential test
   surface that exercises the optimized cubical path.
4. Confirm all three vector paths return projectively equivalent results; raw
   limb equality is not used as the correctness contract.

## Benchmark Strategy

Extend the existing cubical benchmark arrays and output with a
`cladder2x_mixed` row.  All three optimized 2x paths must use the same prepared
production Weil fixture, scalar bit length, outer buckets, inner repetitions,
core pinning, and timing batch.

After a Release/Clang rebuild, run at least three pinned batches:

```text
taskset -c 7 ./build-opt/src/ec/r51p431/test/curve-bench_poke_lvl1 --case cubical 30 50
```

Report each run and the median comparison in cycles per logical ladder-bit.
Do not promote the mixed path to production regardless of the first benchmark
result; production selection is a separate decision.

## Success Criteria

- The mixed round contains exactly `2M8 + 1S8 + 1M4 + 1S4`.
- Focused cubical and relevant protocol differential tests pass.
- The benchmark reports `cladder2x`, `cladder2x_fused`, and
  `cladder2x_mixed` from the same measured batch.
- Existing production call sites and current implementations remain unchanged.
- The final report separates arithmetic-call count from measured end-to-end
  performance.
