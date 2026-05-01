---
name: avxsike-poke-porting
description: Use when porting, auditing, or adapting AVXSIKE/SIKEp434 AVX-512 vector snippets into poke-vec POKE level-1 optimized code. Trigger on tasks involving src/ec/ref/extracted_3_isogeny_chain_ll_p434.c, xTPL_1x2x2x2w, get_3_isog_1x2x2x2w, eval_3_isog, 2x2x2w, 4x2w, RADIX-51/RADIX-52 conversion, P434-to-P431 constants, lane-layout comments, delayed versus strict field reduction, or preserving AVXSIKE kernel style inside src/ec/opt/vec_ecx/curve.c.
---

# AVXSIKE to poke-vec Porting

## Overview

Use this skill to move AVXSIKE/SIKEp434 vector code into poke-vec without losing the AVXSIKE kernel structure. Keep the imported kernel style where it improves traceability, but adapt types, constants, field arithmetic, reduction boundaries, and tests to the current POKE level-1 RADIX-52 implementation.

## First Steps

1. Read the current project guidance: `AGENTS.md`, `src/ec/opt/AGENTS.md`, and `src/ec/POKE_LVL1_VECTOR_STATUS.md`.
2. Locate the source and target files. The usual source is `src/ec/ref/extracted_3_isogeny_chain_ll_p434.c`; the usual targets are `src/ec/opt/vec_ecx/curve.c`, `src/ec/opt/include/curve.h`, `src/gf/opt/gfx/fp2_vec.c`, and `src/gf/opt/poke_lvl1/fp431_vec.h`.
3. Load `references/porting-guide.md` before editing code that touches field operations, P constants, lane layout, `xTPL`, `get_3_isog`, `eval_3_isog`, or reduction behavior.
4. Identify whether the change is a curve schedule port, field primitive port, packing/layout change, or test-only oracle. Keep edits inside the smallest owning module.

## Porting Rules

- Preserve AVXSIKE suffix names for vector kernels and helpers: `*_1x2x2x2w`, `*_2x2x2w`, `*_4x2w`, `t1`, `t2`, `C24_A24plus`, `coeff1_0`. These names encode layout and make diffs against the reference useful.
- Adapt function signatures to poke-vec pointer structs: prefer `const fp4_52 *` / `fp4_52 *` and `ec_point_52t *` over AVXSIKE array typedefs such as `vgelm_t` and `point_proj_r51_t`.
- Do not copy SIKE P434 constants or `VBRADIX=51` assumptions into production code. Use the project RADIX-52 P431 constants and helpers from `fp431_vec.h`.
- Treat AVXSIKE reduction comments like `[2p]` and `[4p]` as source-side invariants, not as proof that the poke-vec helper can accept the value. The current project path favors strict or normalized outputs at helper boundaries.
- Keep AVXSIKE-style algebra comments when they explain lane contents, but update comments when P431/RADIX-52 or strict normalization changes the invariant.

## Verification

After code changes, build the affected targets and run scalar/vector differential tests. For EC vector changes, prefer:

```bash
cmake --build build --target \
  vec-ec.test_poke_lvl1 \
  ladder3pt-compare.test_poke_lvl1 \
  biscalar-8x.test_poke_lvl1 \
  vec3isog-protocol-diff.test_poke_lvl1

ctest --test-dir build --output-on-failure -R \
  "(vec-ec.test_poke_lvl1|ladder3pt-compare.test_poke_lvl1|biscalar-8x.test_poke_lvl1|vec3isog-protocol-diff.test_poke_lvl1)"
```

If the change crosses into protocol-shaped encryption code, also run the POKE opt tests listed in `src/ec/POKE_LVL1_VECTOR_STATUS.md`.

## References

- `references/porting-guide.md`: detailed naming map, reduction policy, P434-to-P431 adaptation rules, lane layout notes, and review checklist.
