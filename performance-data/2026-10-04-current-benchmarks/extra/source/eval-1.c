#include "eval.h"
/* Starting inputs are identical packed ADDComponents outputs, yyxx and N.
 * The callback covers all formula-specific packing, arithmetic and fixes.
 * Both methods then execute this same compiled continuation. */
__attribute__((noinline, aligned(64))) void
gluing_eval(theta_point_2x51_t *out, const fp8_t *add_u,
    const fp8_t *add_v, const fp8_t *add_w, const vfp2_t *yyxx,
    const vfp2_t N[THETA_MATRIX_COLUMNS], gluing_core_fn core)
{
    theta_point_2x51_t T;
    vfp2_t op0, op1, p0, p1;
    const __m512i swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i pair_diff_idx = VSET(7, 7, 5, 5, 3, 3, 1, 1);
    const __m512i cdab = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i coord_diff_idx = VSET(7, 6, 7, 6, 3, 2, 3, 2);
    core(&T, add_u, add_v, add_w, yyxx, N);
    // T = H4x2(T), without cross-talk between the evaluated points.
    for (int i = 0; i < FP51_LIMBS; i++) {
        op0.re.limb[i] = VPERMV(swap, T.c.re.limb[i]);
        op0.im.limb[i] = VPERMV(swap, T.c.im.limb[i]);
    }
    mp2_add_8x1x1w(&op1, &T.c, &op0);
    mp2_subadd2p_8x1x1w(&p0, &T.c, &op0);
    for (int i = 0; i < FP51_LIMBS; i++) {
        p1.re.limb[i] = VPERMV(pair_diff_idx, p0.re.limb[i]);
        p1.im.limb[i] = VPERMV(pair_diff_idx, p0.im.limb[i]);
        T.c.re.limb[i] = VMBLEND(0x55, op1.re.limb[i], p1.re.limb[i]);
        T.c.im.limb[i] = VMBLEND(0x55, op1.im.limb[i], p1.im.limb[i]);
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        op0.re.limb[i] = VPERMV(cdab, T.c.re.limb[i]);
        op0.im.limb[i] = VPERMV(cdab, T.c.im.limb[i]);
    }
    mp2_add_8x1x1w(&op1, &T.c, &op0);
    mp2_subadd4p_8x1x1w(&p0, &T.c, &op0);
    for (int i = 0; i < FP51_LIMBS; i++) {
        p1.re.limb[i] = VPERMV(coord_diff_idx, p0.re.limb[i]);
        p1.im.limb[i] = VPERMV(coord_diff_idx, p0.im.limb[i]);
        T.c.re.limb[i] = VMBLEND(0x33, op1.re.limb[i], p1.re.limb[i]);
        T.c.im.limb[i] = VMBLEND(0x33, op1.im.limb[i], p1.im.limb[i]);
    }

    fp2_mul_8x1x1w(&T.c, &T.c, yyxx);

    // out = H4x2(T), retaining the packed two-point output boundary.
    for (int i = 0; i < FP51_LIMBS; i++) {
        op0.re.limb[i] = VPERMV(swap, T.c.re.limb[i]);
        op0.im.limb[i] = VPERMV(swap, T.c.im.limb[i]);
    }
    mp2_add_8x1x1w(&op1, &T.c, &op0);
    mp2_subadd2p_8x1x1w(&p0, &T.c, &op0);
    for (int i = 0; i < FP51_LIMBS; i++) {
        p1.re.limb[i] = VPERMV(pair_diff_idx, p0.re.limb[i]);
        p1.im.limb[i] = VPERMV(pair_diff_idx, p0.im.limb[i]);
        T.c.re.limb[i] = VMBLEND(0x55, op1.re.limb[i], p1.re.limb[i]);
        T.c.im.limb[i] = VMBLEND(0x55, op1.im.limb[i], p1.im.limb[i]);
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        op0.re.limb[i] = VPERMV(cdab, T.c.re.limb[i]);
        op0.im.limb[i] = VPERMV(cdab, T.c.im.limb[i]);
    }
    mp2_add_8x1x1w(&op1, &T.c, &op0);
    mp2_subadd4p_8x1x1w(&p0, &T.c, &op0);
    for (int i = 0; i < FP51_LIMBS; i++) {
        p1.re.limb[i] = VPERMV(coord_diff_idx, p0.re.limb[i]);
        p1.im.limb[i] = VPERMV(coord_diff_idx, p0.im.limb[i]);
        out->c.re.limb[i] = VMBLEND(0x33, op1.re.limb[i], p1.re.limb[i]);
        out->c.im.limb[i] = VMBLEND(0x33, op1.im.limb[i], p1.im.limb[i]);
    }

    // H4: [2p] -> [4p] -> [8p]; preserve the [2p] output boundary.
    fp_condsub_8x1w(&out->c.re, &out->c.re, P51_X4);
    fp_condsub_8x1w(&out->c.re, &out->c.re, P51_X2);
    fp_condsub_8x1w(&out->c.im, &out->c.im, P51_X4);
    fp_condsub_8x1w(&out->c.im, &out->c.im, P51_X2);
}
