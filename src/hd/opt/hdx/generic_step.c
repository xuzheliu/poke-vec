#include "hd_opt.h"

static void
theta_pair_hadamard_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
    vfp2_t pair, sum, diff, diff_aligned;
    const __m512i swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i diff_idx = VSET(7, 7, 5, 5, 3, 3, 1, 1);

    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(swap, a->re.limb[i]);
        pair.im.limb[i] = VPERMV(swap, a->im.limb[i]);
    }
    fp2_add_8x1x1w(&sum, a, &pair);
    fp2_sub_8x1x1w(&diff, a, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        diff_aligned.re.limb[i] = VPERMV(diff_idx, diff.re.limb[i]);
        diff_aligned.im.limb[i] = VPERMV(diff_idx, diff.im.limb[i]);
        r->re.limb[i] = VMBLEND(0x55, sum.re.limb[i], diff_aligned.re.limb[i]);
        r->im.limb[i] = VMBLEND(0x55, sum.im.limb[i], diff_aligned.im.limb[i]);
    }
}

static void
theta_hadamard_2x(theta_point_2x52_t *r, const theta_point_2x52_t *a)
{
    vfp2_t h, pair, sum, diff, diff_aligned;
    const __m512i cdab = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i diff_idx = VSET(7, 6, 7, 6, 3, 2, 3, 2);

    theta_pair_hadamard_8x1x1w(&h, &a->c);
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(cdab, h.re.limb[i]);
        pair.im.limb[i] = VPERMV(cdab, h.im.limb[i]);
    }
    fp2_add_8x1x1w(&sum, &h, &pair);
    fp2_sub_8x1x1w(&diff, &h, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        diff_aligned.re.limb[i] = VPERMV(diff_idx, diff.re.limb[i]);
        diff_aligned.im.limb[i] = VPERMV(diff_idx, diff.im.limb[i]);
        r->c.re.limb[i] = VMBLEND(0x33, sum.re.limb[i], diff_aligned.re.limb[i]);
        r->c.im.limb[i] = VMBLEND(0x33, sum.im.limb[i], diff_aligned.im.limb[i]);
    }
}

static void
theta_hadamard_4x(theta_point_4x52_t *r, const theta_point_4x52_t *a)
{
    vfp2_t xy, zt;

    theta_pair_hadamard_8x1x1w(&xy, &a->xy);
    theta_pair_hadamard_8x1x1w(&zt, &a->zt);
    fp2_add_8x1x1w(&r->xy, &xy, &zt);
    fp2_sub_8x1x1w(&r->zt, &xy, &zt);
}

// INPUT  P : < x0 | y0 | z0 | t0 | x1 | y1 | z1 | t1 >
// INPUT  A.dual_products :
//   < YZT0_0 | XZT0_0 | XYT0_0 | XYZ0_0 | YZT0_1 | XZT0_1 | XYT0_1 | XYZ0_1 >
// INPUT  A.null_products :
//   < yzt0_0 | xzt0_0 | xyt0_0 | xyz0_0 | yzt0_1 | xzt0_1 | xyt0_1 | xyz0_1 >
// OUTPUT out : < [2]x0 | [2]y0 | [2]z0 | [2]t0 | [2]x1 | [2]y1 | [2]z1 | [2]t1 >
void
theta_dbl_2x(theta_point_2x52_t *out,
             const theta_point_2x52_t *P,
             const theta_dbl_precomp_2x52_t *A)
{
    theta_point_2x52_t t1, t2;

    fp2_sqr_8x1x1w(&t1.c, &P->c);                         // t1 = S(P)
    theta_hadamard_2x(&t1, &t1);                           // t1 = H(S(P))
    fp2_sqr_8x1x1w(&t1.c, &t1.c);                          // t1 = S(H(S(P)))
    fp2_mul_8x1x1w(&t1.c, &t1.c, &A->dual_products);       // t1 *= YZT0|XZT0|XYT0|XYZ0
    theta_hadamard_2x(&t2, &t1);                           // t2 = H(t1)
    fp2_mul_8x1x1w(&out->c, &t2.c, &A->null_products);     // out *= yzt0|xzt0|xyt0|xyz0
}

void
theta_generic_eval_2x(theta_point_2x52_t *out,
                      const theta_point_2x52_t *P,
                      const theta_point_2x52_t *I)
{
    theta_point_2x52_t t;

    fp2_sqr_8x1x1w(&t.c, &P->c);
    theta_hadamard_2x(&t, &t);
    fp2_mul_8x1x1w(&t.c, &t.c, &I->c);
    theta_hadamard_2x(out, &t);
}

void
theta_generic_eval_4x(theta_point_4x52_t *out,
                      const theta_point_4x52_t *P,
                      const theta_point_4x52_t *I)
{
    theta_point_4x52_t t;

    fp2_sqr_8x1x1w(&t.xy, &P->xy);
    fp2_sqr_8x1x1w(&t.zt, &P->zt);
    theta_hadamard_4x(&t, &t);
    fp2_mul_8x1x1w(&t.xy, &t.xy, &I->xy);
    fp2_mul_8x1x1w(&t.zt, &t.zt, &I->zt);
    theta_hadamard_4x(out, &t);
}
