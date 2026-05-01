# AVXSIKE Porting Guide

## Source And Target Map

Use this guide when translating AVXSIKE/SIKEp434 snippets into the current POKE level-1 vector path.

Main source snapshot:
- `src/ec/ref/extracted_3_isogeny_chain_ll_p434.c`
- This file is a local extracted reference, not a build target. It may be ignored by git and should not be treated as production code.

Main production targets:
- `src/ec/opt/vec_ecx/curve.c` for curve-side AVX-512 kernels.
- `src/ec/opt/include/curve.h` for public vector prototypes.
- `src/gf/opt/gfx/fp2_vec.c` for shared vector fp2 operations.
- `src/gf/opt/poke_lvl1/fp431_vec.h` for RADIX-52 P431 field types, constants, and inline fp4/fp8 helpers.

## Naming And Type Translation

Keep AVXSIKE suffixes for layout-bearing functions. They are part of the implementation contract:

| AVXSIKE reference | poke-vec target | Notes |
|---|---|---|
| `vgelm_t` | `fp4_52` | Use pointer signatures, e.g. `const fp4_52 *P`. |
| `vg2elm_t`, `vfelm_t` | Usually `fp4_52` or `vfp2_t` | Choose based on whether lanes hold packed fp or fp2 values. |
| `felm_r51_t` | `fp52_t` | Do not preserve RADIX-51 assumptions. |
| `point_proj_r51_t` | `ec_point_52t *` | Map `X[0]/X[1]` to `X.re/X.im`, same for `Z`. |
| `fp2mul_mont_2x2x2w` | `fp2_mul_2x2x2w` | Project helper uses current RADIX-52 Montgomery code. |
| `fp2sqr_mont_2x2x2w` | `fp2_sqr_2x2x2w` | Same layout, project arithmetic. |
| `fpadd_4x2w` | `fp4_add_mod` by default | Use raw add only inside a documented bounded region. |
| `mp_sub_p2_4x2w` | local `mp_sub_p2_4x2w` plus `fp4_cond_sub_p` when needed | Existing curve code casts through `__m512i *`. |
| `get_channel_4x2w` | `get_channel_4x2w` | Existing helper extracts channels 0, 2, 4, 6. |
| `xTPLe_1x2x2x2w` | `xTPLe` | Current project wrapper extracts to `ec_point_52t`. |

Preserve temporary names such as `t1`, `t2`, `t3`, `t4`, `t5`, `C24_A24plus`, and `coeff1_0` in imported algebraic kernels. They make correspondence with AVXSIKE comments and differential traces much clearer than project-wide renaming would.

Use project style outside these kernel islands: normal include ordering, test ownership, CMake target names, and focused helper names.

## Constants And Field Parameter Changes

Never copy these source-side assumptions into production POKE code:
- `NBITS_FIELD 434`
- `VBRADIX 51`
- `VNWORDS`, `VGWORDS`, and `NWORDS_FIELD` values from SIKEp434
- `vp434`, `vp434p1`, `vp434x2`, `vp434x4` arrays from the extracted reference

Use the current P431/RADIX-52 project definitions instead:
- `FP52_LIMBS`
- `FP52_RADIX`
- `ONE_52`
- `R2_52`
- the existing P431 constants and helpers in `fp431_vec.h`

The name `vp434x2` may still appear in current project code as a legacy alias for a P431-related value. Do not introduce new `p434` or `vp434` names. If adding new constants, choose names that describe the current field, then verify generated/scalar equivalence before using them in AVX-512 code.

## Reduction Policy

AVXSIKE uses delayed reduction heavily. Comments such as `[2p]` and `[4p]` describe bounds that later code can tolerate in that implementation. The current poke-vec vector path generally expects stricter normalization at helper boundaries.

Default policy for direct ports:
- Keep multiplication and squaring on project helpers: `fp2_mul_2x2x2w`, `fp2_sqr_2x2x2w`, `fp4_mont_mul`, `fp4_mont_sqr`.
- Prefer `fp4_add_mod` / `fp4_sub_mod` over raw add/sub when the result leaves a tiny local block.
- Add `fp4_cond_sub_p` after `mp2_hadamard_2x2x2w`, `mp2_addsub_2x2x2w`, or `mp_sub_p2_4x2w` when the next operation is a project helper that assumes normalized or tightly bounded inputs.
- Keep the algebraic comments from AVXSIKE only if they still describe the post-normalization value; otherwise update them.
- Do not remove existing `fp4_cond_sub_p` calls to match AVXSIKE unless a differential test proves the weaker bound is accepted by every downstream helper.

If implementing delayed reduction later, isolate it deliberately:
- Add explicitly named raw helpers, such as `*_raw` or `*_lazy`, rather than silently changing existing strict helpers.
- Document accepted input/output bounds in comments.
- Add scalar/vector and strict/lazy differential tests before replacing a strict path.

## Lane Layout Rules

The `1x2x2x2w` functions pack one projective point into an `fp4_52` layout that mirrors the AVXSIKE reference comments:

```text
P            = < XP1prime | XP1 | XP0prime | XP0 | ZP1prime | ZP1 | ZP0prime | ZP0 >
C24_A24plus  = <  C1prime |  C1 |  C0prime |  C0 |  A1prime |  A1 |  A0prime |  A0 >
coeff1_0     = < cf11prime| cf11| cf10prime| cf10| cf01prime| cf01| cf00prime| cf00 >
```

Current extraction convention:
- `X.re` comes from channel `4`.
- `X.im` comes from channel `6`.
- `Z.re` comes from channel `0`.
- `Z.im` comes from channel `2`.

Before editing packing code, inspect the current `vec_3isog`, `xTPLe`, and local test pack/unpack helpers. Most regressions in this area are lane swaps, not algebra mistakes.

## Porting Checklist

Before editing:
- Identify the scalar oracle: usually `xTPL`, `get_3_isog`, `eval_3_isog`, or `ec_eval_three`.
- Identify the current vector target and whether an equivalent already exists.
- Decide whether the port belongs in `src/ec/opt/vec_ecx/curve.c` or `src/gf/opt/gfx/fp2_vec.c`.

During editing:
- Keep AVXSIKE layout suffixes and algebraic temporary names inside the imported kernel.
- Replace P434/RADIX-51 constants with P431/RADIX-52 helpers.
- Convert array typedef calls into pointer-struct calls.
- Normalize at project helper boundaries unless a bounded raw region is explicitly proven.
- Avoid limb-by-limb scalar/vector comparison; convert through canonical field representation.

After editing:
- Build the affected vector targets.
- Run the EC differential tests first.
- Run protocol-shaped POKE opt tests if the change affects encryption packing, tail handling, or `vec_3isog`.
- If a test fails, first inspect lane extraction and reduction assumptions before changing the algebra.
