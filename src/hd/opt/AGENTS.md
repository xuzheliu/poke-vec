# src/hd/opt - Planned Vectorized HD Theta Isogenies

**Updated:** 2026-05-22

## SCOPE

This directory is the staging area for future AVX-512IFMA acceleration of
HD theta operations, especially the `(2,2)`-isogeny chain. It is not a compiled
optimized implementation yet. `POKE_BUILD_TYPE=opt` currently falls back to
`src/hd/ref` for all HD targets.

Detailed planning notes live in `DESIGN.md`.

## STRUCTURE

```text
src/hd/opt/
|-- CMakeLists.txt  # opt-build fallback to src/hd/ref until kernels exist
|-- DESIGN.md       # AVX-512IFMA TODO and theta coordinate layout plan
|-- include/        # future optimized HD headers
|-- hdx/            # future shared optimized theta kernels
|   `-- test/       # future kernel-local differential tests
|-- poke_lvl1/      # first intended optimized security level
|   `-- test/
|-- poke_lvl3/      # placeholder only
|   `-- test/
`-- poke_lvl5/      # placeholder only
    `-- test/
```

## BOUNDARIES

- Do not move the scalar HD implementation out of `src/hd/ref/`.
- Keep the first real optimized implementation scoped to `poke_lvl1` unless
  lower-level vector field support is added for other levels.
- Keep detailed algorithm TODOs, candidate lane layouts, and work ordering in
  `DESIGN.md`. Keep this file limited to local navigation and coding rules.
- Compare scalar and vector results only through canonical field conversion;
  never compare RADIX-64 and RADIX-52 limbs directly.
- Add tests under `hdx/test/` for kernel-local checks and under the relevant
  `poke_lvl*/test/` directory for security-level wiring checks.

## IMPLEMENTATION ORDER

1. Audit scalar `src/hd/ref/hdx/theta_isogenies.c` for independent `fp2_mul`
   and `fp2_sqr` batches in `thetaDBL`, `GenericEval`, and the full `(2,2)`
   chain.
2. Confirm the `src/gf/opt` vector field ABI before freezing any HD vector
   type or function signature.
3. Add optimized HD declarations under `include/` only after the ABI is stable.
4. Implement and test the smallest kernels first: `thetaDBL` and `GenericEval`.
5. Use scalar `src/hd/ref` outputs as the oracle at intermediate checkpoints
   before wiring protocol-level tests.

## VECTOR LAYOUT NOTES

- A theta coordinate has four `fp2` components: `(x, y, z, w)`.
- The planned 2-way layout packs two theta points across real and imaginary
  `fp8_52` values; see `DESIGN.md` for the exact lane order.
- The planned 4-way layout is only justified for `GenericEval` and `thetaDBL`
  unless a broader caller proves useful.
- A 1-way vector wrapper is optional cleanup, not a first milestone.

## TESTS

```bash
cd build
ctest -V -R "hd|theta"
ctest -V -R "poke-test_poke_lvl1"
```

Do not add a production scalar-to-vector wrapper just to simplify tests. Build
small conversion helpers inside tests when needed, normalize outputs, and keep
the scalar implementation as the oracle.
