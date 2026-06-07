# src/hd/opt - Vectorized HD Theta Isogenies

**Updated:** 2026-06-06

## SCOPE

This directory owns the POKE lvl1 AVX-512IFMA packed HD theta-chain kernels,
their design notes, and scalar-vs-vector tests. `POKE_BUILD_TYPE=opt` still
creates HD targets through `src/hd/ref`, then adds the opt sources to
`LIB_HD_POKE_LVL1`. Other variants remain reference-only.

Detailed design notes live in `chain.md`, `gluing_step.md`, `GENERIC_STEP.md`,
`spiliting_step.md`, and the older umbrella `DESIGN.md`.

## STRUCTURE

```text
src/hd/opt/
|-- CMakeLists.txt  # creates ref HD targets, then appends lvl1 opt sources/tests
|-- include/
|   `-- hd_opt.h    # packed theta-chain API and layout constants
|-- hdx/
|   |-- chain.c
|   |-- gluing_step.c
|   |-- generic_step.c
|   |-- spiliting_step.c
|   `-- test/
|       |-- gluing-step-test.c
|       `-- generic-step-test.c
|-- chain.md
|-- gluing_step.md
|-- GENERIC_STEP.md
|-- spiliting_step.md
|-- DESIGN.md
|-- debug.md
|-- poke_lvl1/      # README placeholder; build wiring is in this directory's CMake
|-- poke_lvl3/      # placeholder only
`-- poke_lvl5/      # placeholder only
```

## BOUNDARIES

- Do not move the scalar HD implementation out of `src/hd/ref/`.
- Keep the optimized implementation scoped to `poke_lvl1` unless
  lower-level vector field support is added for other levels.
- Keep detailed algorithm notes, lane layouts, and work ordering in the local
  design `.md` files. Keep this file limited to navigation and coding rules.
- In Markdown design notes, use SQIsign specification notation as the primary
  mathematical notation.  In particular, use `0A`/`0B` for theta-null points,
  `P`, `Q`, `pts`, `strat_pts`, and `orders` for chain state, `T1''`/`T2''`
  for 8-torsion lifts, `T1'`/`T2'` for their 4-torsion doubles, `N` for the
  change-of-basis matrix, `I = (alpha^-1 : beta^-1 : gamma^-1 : delta^-1)`
  for the inverse dual theta-null multiplier, `J` for the gluing helper, and
  `consts = ThetaPrecomp(0A)` for doubling constants.
- Splitting/product-conversion notation is a correctness-sensitive exception:
  keep the product-frame convention documented in `spiliting_step.md` as the
  primary convention for that file, and describe SQIsign presentation variants
  only as frame conversions at wrapper boundaries.
- Treat scalar-ref names such as `codomain.null_point`, `precomputation`,
  `T1_8`, `T2_8`, `bool1`, and `bool2` as implementation aliases only.  Do not
  introduce a separate vector-side mathematical notation just because the
  packed implementation has a different layout.
- Compare scalar and vector results only through canonical field conversion;
  never compare RADIX-64 and RADIX-52 limbs directly.
- Add tests under `hdx/test/` for kernel-local checks. The current opt root
  CMake registers `hd-gluing-step.test_poke_lvl1` and
  `hd-generic-step.test_poke_lvl1`.
- Preserve the existing `spiliting_step` spelling unless a deliberate rename
  updates every source, design note, and citation.

## EXTENSION ORDER

1. Read the matching design note (`chain.md`, `gluing_step.md`,
   `GENERIC_STEP.md`, or `spiliting_step.md`) before changing a kernel.
2. Confirm the `src/gf/opt` vector field ABI and lane layout in `hd_opt.h`.
3. Add or update scalar-vs-vector tests in `hdx/test/` before changing protocol
   call sites.
4. Use scalar `src/hd/ref` outputs as the oracle at intermediate checkpoints.
5. Only then update `src/poke/opt/pokex/poke.c` protocol integration.

## VECTOR LAYOUT NOTES

- A theta coordinate has four `fp2` components: `(x, y, z, w)`.
- The 2-way layout packs two theta points across real and imaginary
  `fp8_52` values; see `hd_opt.h` and `chain.md` for exact lane order.
- The 4-way/8-way temporary views are used by gluing, generic eval, theta DBL,
  and product-to-Montgomery conversion helpers.
- A 1-way vector wrapper is optional cleanup, not a first milestone.

## TESTS

```bash
cd build
ctest -V -R "hd|theta"
ctest -V -R "hd-gluing-step.test_poke_lvl1"
ctest -V -R "hd-generic-step.test_poke_lvl1"
ctest -V -R "poke-test_poke_lvl1"
```

Do not add a production scalar-to-vector wrapper just to simplify tests. Build
small conversion helpers inside tests when needed, normalize outputs, and keep
the scalar implementation as the oracle.
