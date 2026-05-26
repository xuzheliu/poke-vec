# src/gf/opt - Vectorized Field Arithmetic

## SCOPE

This directory owns lvl1 RADIX-52/AVX-512 finite-field helpers used by the optimized POKE path. The scalar RADIX-64 implementation remains under `src/gf/ref/`.

Only `poke_lvl1` currently has compiled vector field support.

## STRUCTURE

```text
src/gf/opt/
|-- gfx/       # fp2_vec.c: shared AVX-512 fp2 implementation
|-- include/   # Shared opt helper headers, including fp2_52.h
|-- poke_lvl1/ # fp431_vec.h: P431 RADIX-52 types/macros/helpers
|-- poke_lvl3/ # Placeholder README
`-- poke_lvl5/ # Placeholder README
```

## KEY FILES

| Task | File |
|------|------|
| Vector fp2 operations | `gfx/fp2_vec.c` |
| Scalar RADIX-52 fp2 helpers | `gfx/fp2_52.c`, `include/fp2_52.h` |
| RADIX-52 P431 types/helpers | `poke_lvl1/fp431_vec.h` |
| Opt EC users | `src/ec/opt/include/curve.h`, `src/ec/opt/vec_ecx/curve.c` |
| Opt protocol users | `src/poke/opt/pokex/poke.c` |

## BUILD NOTES

- There is no standalone `src/gf/opt/CMakeLists.txt` yet.
- `src/gf/ref/poke_lvl1/CMakeLists.txt` compiles `gfx/fp2_vec.c` into the `poke_lvl1` GF library and adds AVX-512 flags to GF opt sources that include `fp431_vec.h`.
- `src/gf/ref/poke_lvl1/CMakeLists.txt` also compiles `gfx/fp2_52.c` into the `poke_lvl1` GF library for shared scalar RADIX-52 helpers used by EC/HD opt code.
- Consumers must include `src/gf/opt/poke_lvl1` for `fp431_vec.h`.
- Consumers must include `src/gf/opt/include` for `fp2_52.h`.
- Keep lvl3/lvl5 opt directories as placeholders unless real kernels are added.

## TESTS

```bash
ctest -V -R "poke_test_gf_poke_lvl1_fp8_vec_scalar"
ctest -V -R "vec-ec.test_poke_lvl1"
ctest -V -R "poke-encrypt"
```

## PITFALLS

- RADIX-52 vector field values are not layout-compatible with scalar `fp_t`.
- Compare scalar and vector values only after conversion/normalization.
- AVX-512 IFMA is required for the current lvl1 vector field path.
- Keep vector headers self-contained enough for EC and protocol opt tests, but do not expose them as generic scalar GF API.
