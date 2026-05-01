# src/hd/opt - Planned Vectorized HD Theta Isogenies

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
- Compare scalar and vector results only through canonical field conversion;
  never compare RADIX-64 and RADIX-52 limbs directly.
- Add tests under `hdx/test/` for kernel-local checks and under the relevant
  `poke_lvl*/test/` directory for security-level wiring checks.
