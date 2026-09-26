#include "fpx.h"

void
fp2_add_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b)
{
    mp_add8x1w(&r->re, &a->re, &b->re);
    mp_add8x1w(&r->im, &a->im, &b->im);
    fp_condsub_8x1w(&r->re, &r->re, P51_X2);
    fp_condsub_8x1w(&r->im, &r->im, P51_X2);
}

void
fp2_sub_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b)
{
    mp_subadd8x1w(&r->re, &a->re, &b->re, P51_X2);
    mp_subadd8x1w(&r->im, &a->im, &b->im, P51_X2);
    fp_condsub_8x1w(&r->re, &r->re, P51_X2);
    fp_condsub_8x1w(&r->im, &r->im, P51_X2);
}

void
mp2_add_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b)
{
    mp_add8x1w(&r->re, &a->re, &b->re);
    mp_add8x1w(&r->im, &a->im, &b->im);
}

void
mp2_subadd2p_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b)
{
    mp_subadd8x1w(&r->re, &a->re, &b->re, P51_X2);
    mp_subadd8x1w(&r->im, &a->im, &b->im, P51_X2);
}

void
mp2_subadd4p_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b)
{
    mp_subadd8x1w(&r->re, &a->re, &b->re, P51_X4);
    mp_subadd8x1w(&r->im, &a->im, &b->im, P51_X4);
}

void
fp2_mullazy_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b)
{
    fp8_t a_sum, b_sum;
    __m512i ps, p0, p1, hs, h0, h1;
    __m512i zr[FP51_PRODUCT_LIMBS], zi[FP51_PRODUCT_LIMBS];

    mp_add8x1w(&a_sum, &a->re, &a->im);
    mp_add8x1w(&b_sum, &b->re, &b->im);

    const __m512i ar_0 = a->re.limb[0], ar_1 = a->re.limb[1], ar_2 = a->re.limb[2];
    const __m512i ar_3 = a->re.limb[3], ar_4 = a->re.limb[4], ar_5 = a->re.limb[5];
    const __m512i ar_6 = a->re.limb[6], ar_7 = a->re.limb[7], ar_8 = a->re.limb[8];
    const __m512i ar_9 = a->re.limb[9], ar_10 = a->re.limb[10], ar_11 = a->re.limb[11];
    const __m512i ar_12 = a->re.limb[12], ar_13 = a->re.limb[13], ar_14 = a->re.limb[14];
    const __m512i ar_15 = a->re.limb[15], ar_16 = a->re.limb[16];
    const __m512i ai_0 = a->im.limb[0], ai_1 = a->im.limb[1], ai_2 = a->im.limb[2];
    const __m512i ai_3 = a->im.limb[3], ai_4 = a->im.limb[4], ai_5 = a->im.limb[5];
    const __m512i ai_6 = a->im.limb[6], ai_7 = a->im.limb[7], ai_8 = a->im.limb[8];
    const __m512i ai_9 = a->im.limb[9], ai_10 = a->im.limb[10], ai_11 = a->im.limb[11];
    const __m512i ai_12 = a->im.limb[12], ai_13 = a->im.limb[13], ai_14 = a->im.limb[14];
    const __m512i ai_15 = a->im.limb[15], ai_16 = a->im.limb[16];
    const __m512i br_0 = b->re.limb[0], br_1 = b->re.limb[1], br_2 = b->re.limb[2];
    const __m512i br_3 = b->re.limb[3], br_4 = b->re.limb[4], br_5 = b->re.limb[5];
    const __m512i br_6 = b->re.limb[6], br_7 = b->re.limb[7], br_8 = b->re.limb[8];
    const __m512i br_9 = b->re.limb[9], br_10 = b->re.limb[10], br_11 = b->re.limb[11];
    const __m512i br_12 = b->re.limb[12], br_13 = b->re.limb[13], br_14 = b->re.limb[14];
    const __m512i br_15 = b->re.limb[15], br_16 = b->re.limb[16];
    const __m512i bi_0 = b->im.limb[0], bi_1 = b->im.limb[1], bi_2 = b->im.limb[2];
    const __m512i bi_3 = b->im.limb[3], bi_4 = b->im.limb[4], bi_5 = b->im.limb[5];
    const __m512i bi_6 = b->im.limb[6], bi_7 = b->im.limb[7], bi_8 = b->im.limb[8];
    const __m512i bi_9 = b->im.limb[9], bi_10 = b->im.limb[10], bi_11 = b->im.limb[11];
    const __m512i bi_12 = b->im.limb[12], bi_13 = b->im.limb[13], bi_14 = b->im.limb[14];
    const __m512i bi_15 = b->im.limb[15], bi_16 = b->im.limb[16];
    const __m512i as_0 = a_sum.limb[0], as_1 = a_sum.limb[1], as_2 = a_sum.limb[2];
    const __m512i as_3 = a_sum.limb[3], as_4 = a_sum.limb[4], as_5 = a_sum.limb[5];
    const __m512i as_6 = a_sum.limb[6], as_7 = a_sum.limb[7], as_8 = a_sum.limb[8];
    const __m512i as_9 = a_sum.limb[9], as_10 = a_sum.limb[10], as_11 = a_sum.limb[11];
    const __m512i as_12 = a_sum.limb[12], as_13 = a_sum.limb[13], as_14 = a_sum.limb[14];
    const __m512i as_15 = a_sum.limb[15], as_16 = a_sum.limb[16];
    const __m512i bs_0 = b_sum.limb[0], bs_1 = b_sum.limb[1], bs_2 = b_sum.limb[2];
    const __m512i bs_3 = b_sum.limb[3], bs_4 = b_sum.limb[4], bs_5 = b_sum.limb[5];
    const __m512i bs_6 = b_sum.limb[6], bs_7 = b_sum.limb[7], bs_8 = b_sum.limb[8];
    const __m512i bs_9 = b_sum.limb[9], bs_10 = b_sum.limb[10], bs_11 = b_sum.limb[11];
    const __m512i bs_12 = b_sum.limb[12], bs_13 = b_sum.limb[13], bs_14 = b_sum.limb[14];
    const __m512i bs_15 = b_sum.limb[15], bs_16 = b_sum.limb[16];

    ps = VZERO; p0 = VZERO; p1 = VZERO; hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_0, bs_0); hs = VMACHI(hs, as_0, bs_0);
    p0 = VMACLO(p0, ar_0, br_0); h0 = VMACHI(h0, ar_0, br_0);
    p1 = VMACLO(p1, ai_0, bi_0); h1 = VMACHI(h1, ai_0, bi_0);
    zr[0] = VSUB(p0, p1);
    zi[0] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_0, bs_1); hs = VMACHI(hs, as_0, bs_1);
    p0 = VMACLO(p0, ar_0, br_1); h0 = VMACHI(h0, ar_0, br_1);
    p1 = VMACLO(p1, ai_0, bi_1); h1 = VMACHI(h1, ai_0, bi_1);
    ps = VMACLO(ps, as_1, bs_0); hs = VMACHI(hs, as_1, bs_0);
    p0 = VMACLO(p0, ar_1, br_0); h0 = VMACHI(h0, ar_1, br_0);
    p1 = VMACLO(p1, ai_1, bi_0); h1 = VMACHI(h1, ai_1, bi_0);
    zr[1] = VSUB(p0, p1);
    zi[1] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_0, bs_2); hs = VMACHI(hs, as_0, bs_2);
    p0 = VMACLO(p0, ar_0, br_2); h0 = VMACHI(h0, ar_0, br_2);
    p1 = VMACLO(p1, ai_0, bi_2); h1 = VMACHI(h1, ai_0, bi_2);
    ps = VMACLO(ps, as_1, bs_1); hs = VMACHI(hs, as_1, bs_1);
    p0 = VMACLO(p0, ar_1, br_1); h0 = VMACHI(h0, ar_1, br_1);
    p1 = VMACLO(p1, ai_1, bi_1); h1 = VMACHI(h1, ai_1, bi_1);
    ps = VMACLO(ps, as_2, bs_0); hs = VMACHI(hs, as_2, bs_0);
    p0 = VMACLO(p0, ar_2, br_0); h0 = VMACHI(h0, ar_2, br_0);
    p1 = VMACLO(p1, ai_2, bi_0); h1 = VMACHI(h1, ai_2, bi_0);
    zr[2] = VSUB(p0, p1);
    zi[2] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_0, bs_3); hs = VMACHI(hs, as_0, bs_3);
    p0 = VMACLO(p0, ar_0, br_3); h0 = VMACHI(h0, ar_0, br_3);
    p1 = VMACLO(p1, ai_0, bi_3); h1 = VMACHI(h1, ai_0, bi_3);
    ps = VMACLO(ps, as_1, bs_2); hs = VMACHI(hs, as_1, bs_2);
    p0 = VMACLO(p0, ar_1, br_2); h0 = VMACHI(h0, ar_1, br_2);
    p1 = VMACLO(p1, ai_1, bi_2); h1 = VMACHI(h1, ai_1, bi_2);
    ps = VMACLO(ps, as_2, bs_1); hs = VMACHI(hs, as_2, bs_1);
    p0 = VMACLO(p0, ar_2, br_1); h0 = VMACHI(h0, ar_2, br_1);
    p1 = VMACLO(p1, ai_2, bi_1); h1 = VMACHI(h1, ai_2, bi_1);
    ps = VMACLO(ps, as_3, bs_0); hs = VMACHI(hs, as_3, bs_0);
    p0 = VMACLO(p0, ar_3, br_0); h0 = VMACHI(h0, ar_3, br_0);
    p1 = VMACLO(p1, ai_3, bi_0); h1 = VMACHI(h1, ai_3, bi_0);
    zr[3] = VSUB(p0, p1);
    zi[3] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_0, bs_4); hs = VMACHI(hs, as_0, bs_4);
    p0 = VMACLO(p0, ar_0, br_4); h0 = VMACHI(h0, ar_0, br_4);
    p1 = VMACLO(p1, ai_0, bi_4); h1 = VMACHI(h1, ai_0, bi_4);
    ps = VMACLO(ps, as_1, bs_3); hs = VMACHI(hs, as_1, bs_3);
    p0 = VMACLO(p0, ar_1, br_3); h0 = VMACHI(h0, ar_1, br_3);
    p1 = VMACLO(p1, ai_1, bi_3); h1 = VMACHI(h1, ai_1, bi_3);
    ps = VMACLO(ps, as_2, bs_2); hs = VMACHI(hs, as_2, bs_2);
    p0 = VMACLO(p0, ar_2, br_2); h0 = VMACHI(h0, ar_2, br_2);
    p1 = VMACLO(p1, ai_2, bi_2); h1 = VMACHI(h1, ai_2, bi_2);
    ps = VMACLO(ps, as_3, bs_1); hs = VMACHI(hs, as_3, bs_1);
    p0 = VMACLO(p0, ar_3, br_1); h0 = VMACHI(h0, ar_3, br_1);
    p1 = VMACLO(p1, ai_3, bi_1); h1 = VMACHI(h1, ai_3, bi_1);
    ps = VMACLO(ps, as_4, bs_0); hs = VMACHI(hs, as_4, bs_0);
    p0 = VMACLO(p0, ar_4, br_0); h0 = VMACHI(h0, ar_4, br_0);
    p1 = VMACLO(p1, ai_4, bi_0); h1 = VMACHI(h1, ai_4, bi_0);
    zr[4] = VSUB(p0, p1);
    zi[4] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_0, bs_5); hs = VMACHI(hs, as_0, bs_5);
    p0 = VMACLO(p0, ar_0, br_5); h0 = VMACHI(h0, ar_0, br_5);
    p1 = VMACLO(p1, ai_0, bi_5); h1 = VMACHI(h1, ai_0, bi_5);
    ps = VMACLO(ps, as_1, bs_4); hs = VMACHI(hs, as_1, bs_4);
    p0 = VMACLO(p0, ar_1, br_4); h0 = VMACHI(h0, ar_1, br_4);
    p1 = VMACLO(p1, ai_1, bi_4); h1 = VMACHI(h1, ai_1, bi_4);
    ps = VMACLO(ps, as_2, bs_3); hs = VMACHI(hs, as_2, bs_3);
    p0 = VMACLO(p0, ar_2, br_3); h0 = VMACHI(h0, ar_2, br_3);
    p1 = VMACLO(p1, ai_2, bi_3); h1 = VMACHI(h1, ai_2, bi_3);
    ps = VMACLO(ps, as_3, bs_2); hs = VMACHI(hs, as_3, bs_2);
    p0 = VMACLO(p0, ar_3, br_2); h0 = VMACHI(h0, ar_3, br_2);
    p1 = VMACLO(p1, ai_3, bi_2); h1 = VMACHI(h1, ai_3, bi_2);
    ps = VMACLO(ps, as_4, bs_1); hs = VMACHI(hs, as_4, bs_1);
    p0 = VMACLO(p0, ar_4, br_1); h0 = VMACHI(h0, ar_4, br_1);
    p1 = VMACLO(p1, ai_4, bi_1); h1 = VMACHI(h1, ai_4, bi_1);
    ps = VMACLO(ps, as_5, bs_0); hs = VMACHI(hs, as_5, bs_0);
    p0 = VMACLO(p0, ar_5, br_0); h0 = VMACHI(h0, ar_5, br_0);
    p1 = VMACLO(p1, ai_5, bi_0); h1 = VMACHI(h1, ai_5, bi_0);
    zr[5] = VSUB(p0, p1);
    zi[5] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_0, bs_6); hs = VMACHI(hs, as_0, bs_6);
    p0 = VMACLO(p0, ar_0, br_6); h0 = VMACHI(h0, ar_0, br_6);
    p1 = VMACLO(p1, ai_0, bi_6); h1 = VMACHI(h1, ai_0, bi_6);
    ps = VMACLO(ps, as_1, bs_5); hs = VMACHI(hs, as_1, bs_5);
    p0 = VMACLO(p0, ar_1, br_5); h0 = VMACHI(h0, ar_1, br_5);
    p1 = VMACLO(p1, ai_1, bi_5); h1 = VMACHI(h1, ai_1, bi_5);
    ps = VMACLO(ps, as_2, bs_4); hs = VMACHI(hs, as_2, bs_4);
    p0 = VMACLO(p0, ar_2, br_4); h0 = VMACHI(h0, ar_2, br_4);
    p1 = VMACLO(p1, ai_2, bi_4); h1 = VMACHI(h1, ai_2, bi_4);
    ps = VMACLO(ps, as_3, bs_3); hs = VMACHI(hs, as_3, bs_3);
    p0 = VMACLO(p0, ar_3, br_3); h0 = VMACHI(h0, ar_3, br_3);
    p1 = VMACLO(p1, ai_3, bi_3); h1 = VMACHI(h1, ai_3, bi_3);
    ps = VMACLO(ps, as_4, bs_2); hs = VMACHI(hs, as_4, bs_2);
    p0 = VMACLO(p0, ar_4, br_2); h0 = VMACHI(h0, ar_4, br_2);
    p1 = VMACLO(p1, ai_4, bi_2); h1 = VMACHI(h1, ai_4, bi_2);
    ps = VMACLO(ps, as_5, bs_1); hs = VMACHI(hs, as_5, bs_1);
    p0 = VMACLO(p0, ar_5, br_1); h0 = VMACHI(h0, ar_5, br_1);
    p1 = VMACLO(p1, ai_5, bi_1); h1 = VMACHI(h1, ai_5, bi_1);
    ps = VMACLO(ps, as_6, bs_0); hs = VMACHI(hs, as_6, bs_0);
    p0 = VMACLO(p0, ar_6, br_0); h0 = VMACHI(h0, ar_6, br_0);
    p1 = VMACLO(p1, ai_6, bi_0); h1 = VMACHI(h1, ai_6, bi_0);
    zr[6] = VSUB(p0, p1);
    zi[6] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_0, bs_7); hs = VMACHI(hs, as_0, bs_7);
    p0 = VMACLO(p0, ar_0, br_7); h0 = VMACHI(h0, ar_0, br_7);
    p1 = VMACLO(p1, ai_0, bi_7); h1 = VMACHI(h1, ai_0, bi_7);
    ps = VMACLO(ps, as_1, bs_6); hs = VMACHI(hs, as_1, bs_6);
    p0 = VMACLO(p0, ar_1, br_6); h0 = VMACHI(h0, ar_1, br_6);
    p1 = VMACLO(p1, ai_1, bi_6); h1 = VMACHI(h1, ai_1, bi_6);
    ps = VMACLO(ps, as_2, bs_5); hs = VMACHI(hs, as_2, bs_5);
    p0 = VMACLO(p0, ar_2, br_5); h0 = VMACHI(h0, ar_2, br_5);
    p1 = VMACLO(p1, ai_2, bi_5); h1 = VMACHI(h1, ai_2, bi_5);
    ps = VMACLO(ps, as_3, bs_4); hs = VMACHI(hs, as_3, bs_4);
    p0 = VMACLO(p0, ar_3, br_4); h0 = VMACHI(h0, ar_3, br_4);
    p1 = VMACLO(p1, ai_3, bi_4); h1 = VMACHI(h1, ai_3, bi_4);
    ps = VMACLO(ps, as_4, bs_3); hs = VMACHI(hs, as_4, bs_3);
    p0 = VMACLO(p0, ar_4, br_3); h0 = VMACHI(h0, ar_4, br_3);
    p1 = VMACLO(p1, ai_4, bi_3); h1 = VMACHI(h1, ai_4, bi_3);
    ps = VMACLO(ps, as_5, bs_2); hs = VMACHI(hs, as_5, bs_2);
    p0 = VMACLO(p0, ar_5, br_2); h0 = VMACHI(h0, ar_5, br_2);
    p1 = VMACLO(p1, ai_5, bi_2); h1 = VMACHI(h1, ai_5, bi_2);
    ps = VMACLO(ps, as_6, bs_1); hs = VMACHI(hs, as_6, bs_1);
    p0 = VMACLO(p0, ar_6, br_1); h0 = VMACHI(h0, ar_6, br_1);
    p1 = VMACLO(p1, ai_6, bi_1); h1 = VMACHI(h1, ai_6, bi_1);
    ps = VMACLO(ps, as_7, bs_0); hs = VMACHI(hs, as_7, bs_0);
    p0 = VMACLO(p0, ar_7, br_0); h0 = VMACHI(h0, ar_7, br_0);
    p1 = VMACLO(p1, ai_7, bi_0); h1 = VMACHI(h1, ai_7, bi_0);
    zr[7] = VSUB(p0, p1);
    zi[7] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_0, bs_8); hs = VMACHI(hs, as_0, bs_8);
    p0 = VMACLO(p0, ar_0, br_8); h0 = VMACHI(h0, ar_0, br_8);
    p1 = VMACLO(p1, ai_0, bi_8); h1 = VMACHI(h1, ai_0, bi_8);
    ps = VMACLO(ps, as_1, bs_7); hs = VMACHI(hs, as_1, bs_7);
    p0 = VMACLO(p0, ar_1, br_7); h0 = VMACHI(h0, ar_1, br_7);
    p1 = VMACLO(p1, ai_1, bi_7); h1 = VMACHI(h1, ai_1, bi_7);
    ps = VMACLO(ps, as_2, bs_6); hs = VMACHI(hs, as_2, bs_6);
    p0 = VMACLO(p0, ar_2, br_6); h0 = VMACHI(h0, ar_2, br_6);
    p1 = VMACLO(p1, ai_2, bi_6); h1 = VMACHI(h1, ai_2, bi_6);
    ps = VMACLO(ps, as_3, bs_5); hs = VMACHI(hs, as_3, bs_5);
    p0 = VMACLO(p0, ar_3, br_5); h0 = VMACHI(h0, ar_3, br_5);
    p1 = VMACLO(p1, ai_3, bi_5); h1 = VMACHI(h1, ai_3, bi_5);
    ps = VMACLO(ps, as_4, bs_4); hs = VMACHI(hs, as_4, bs_4);
    p0 = VMACLO(p0, ar_4, br_4); h0 = VMACHI(h0, ar_4, br_4);
    p1 = VMACLO(p1, ai_4, bi_4); h1 = VMACHI(h1, ai_4, bi_4);
    ps = VMACLO(ps, as_5, bs_3); hs = VMACHI(hs, as_5, bs_3);
    p0 = VMACLO(p0, ar_5, br_3); h0 = VMACHI(h0, ar_5, br_3);
    p1 = VMACLO(p1, ai_5, bi_3); h1 = VMACHI(h1, ai_5, bi_3);
    ps = VMACLO(ps, as_6, bs_2); hs = VMACHI(hs, as_6, bs_2);
    p0 = VMACLO(p0, ar_6, br_2); h0 = VMACHI(h0, ar_6, br_2);
    p1 = VMACLO(p1, ai_6, bi_2); h1 = VMACHI(h1, ai_6, bi_2);
    ps = VMACLO(ps, as_7, bs_1); hs = VMACHI(hs, as_7, bs_1);
    p0 = VMACLO(p0, ar_7, br_1); h0 = VMACHI(h0, ar_7, br_1);
    p1 = VMACLO(p1, ai_7, bi_1); h1 = VMACHI(h1, ai_7, bi_1);
    ps = VMACLO(ps, as_8, bs_0); hs = VMACHI(hs, as_8, bs_0);
    p0 = VMACLO(p0, ar_8, br_0); h0 = VMACHI(h0, ar_8, br_0);
    p1 = VMACLO(p1, ai_8, bi_0); h1 = VMACHI(h1, ai_8, bi_0);
    zr[8] = VSUB(p0, p1);
    zi[8] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_0, bs_9); hs = VMACHI(hs, as_0, bs_9);
    p0 = VMACLO(p0, ar_0, br_9); h0 = VMACHI(h0, ar_0, br_9);
    p1 = VMACLO(p1, ai_0, bi_9); h1 = VMACHI(h1, ai_0, bi_9);
    ps = VMACLO(ps, as_1, bs_8); hs = VMACHI(hs, as_1, bs_8);
    p0 = VMACLO(p0, ar_1, br_8); h0 = VMACHI(h0, ar_1, br_8);
    p1 = VMACLO(p1, ai_1, bi_8); h1 = VMACHI(h1, ai_1, bi_8);
    ps = VMACLO(ps, as_2, bs_7); hs = VMACHI(hs, as_2, bs_7);
    p0 = VMACLO(p0, ar_2, br_7); h0 = VMACHI(h0, ar_2, br_7);
    p1 = VMACLO(p1, ai_2, bi_7); h1 = VMACHI(h1, ai_2, bi_7);
    ps = VMACLO(ps, as_3, bs_6); hs = VMACHI(hs, as_3, bs_6);
    p0 = VMACLO(p0, ar_3, br_6); h0 = VMACHI(h0, ar_3, br_6);
    p1 = VMACLO(p1, ai_3, bi_6); h1 = VMACHI(h1, ai_3, bi_6);
    ps = VMACLO(ps, as_4, bs_5); hs = VMACHI(hs, as_4, bs_5);
    p0 = VMACLO(p0, ar_4, br_5); h0 = VMACHI(h0, ar_4, br_5);
    p1 = VMACLO(p1, ai_4, bi_5); h1 = VMACHI(h1, ai_4, bi_5);
    ps = VMACLO(ps, as_5, bs_4); hs = VMACHI(hs, as_5, bs_4);
    p0 = VMACLO(p0, ar_5, br_4); h0 = VMACHI(h0, ar_5, br_4);
    p1 = VMACLO(p1, ai_5, bi_4); h1 = VMACHI(h1, ai_5, bi_4);
    ps = VMACLO(ps, as_6, bs_3); hs = VMACHI(hs, as_6, bs_3);
    p0 = VMACLO(p0, ar_6, br_3); h0 = VMACHI(h0, ar_6, br_3);
    p1 = VMACLO(p1, ai_6, bi_3); h1 = VMACHI(h1, ai_6, bi_3);
    ps = VMACLO(ps, as_7, bs_2); hs = VMACHI(hs, as_7, bs_2);
    p0 = VMACLO(p0, ar_7, br_2); h0 = VMACHI(h0, ar_7, br_2);
    p1 = VMACLO(p1, ai_7, bi_2); h1 = VMACHI(h1, ai_7, bi_2);
    ps = VMACLO(ps, as_8, bs_1); hs = VMACHI(hs, as_8, bs_1);
    p0 = VMACLO(p0, ar_8, br_1); h0 = VMACHI(h0, ar_8, br_1);
    p1 = VMACLO(p1, ai_8, bi_1); h1 = VMACHI(h1, ai_8, bi_1);
    ps = VMACLO(ps, as_9, bs_0); hs = VMACHI(hs, as_9, bs_0);
    p0 = VMACLO(p0, ar_9, br_0); h0 = VMACHI(h0, ar_9, br_0);
    p1 = VMACLO(p1, ai_9, bi_0); h1 = VMACHI(h1, ai_9, bi_0);
    zr[9] = VSUB(p0, p1);
    zi[9] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_0, bs_10); hs = VMACHI(hs, as_0, bs_10);
    p0 = VMACLO(p0, ar_0, br_10); h0 = VMACHI(h0, ar_0, br_10);
    p1 = VMACLO(p1, ai_0, bi_10); h1 = VMACHI(h1, ai_0, bi_10);
    ps = VMACLO(ps, as_1, bs_9); hs = VMACHI(hs, as_1, bs_9);
    p0 = VMACLO(p0, ar_1, br_9); h0 = VMACHI(h0, ar_1, br_9);
    p1 = VMACLO(p1, ai_1, bi_9); h1 = VMACHI(h1, ai_1, bi_9);
    ps = VMACLO(ps, as_2, bs_8); hs = VMACHI(hs, as_2, bs_8);
    p0 = VMACLO(p0, ar_2, br_8); h0 = VMACHI(h0, ar_2, br_8);
    p1 = VMACLO(p1, ai_2, bi_8); h1 = VMACHI(h1, ai_2, bi_8);
    ps = VMACLO(ps, as_3, bs_7); hs = VMACHI(hs, as_3, bs_7);
    p0 = VMACLO(p0, ar_3, br_7); h0 = VMACHI(h0, ar_3, br_7);
    p1 = VMACLO(p1, ai_3, bi_7); h1 = VMACHI(h1, ai_3, bi_7);
    ps = VMACLO(ps, as_4, bs_6); hs = VMACHI(hs, as_4, bs_6);
    p0 = VMACLO(p0, ar_4, br_6); h0 = VMACHI(h0, ar_4, br_6);
    p1 = VMACLO(p1, ai_4, bi_6); h1 = VMACHI(h1, ai_4, bi_6);
    ps = VMACLO(ps, as_5, bs_5); hs = VMACHI(hs, as_5, bs_5);
    p0 = VMACLO(p0, ar_5, br_5); h0 = VMACHI(h0, ar_5, br_5);
    p1 = VMACLO(p1, ai_5, bi_5); h1 = VMACHI(h1, ai_5, bi_5);
    ps = VMACLO(ps, as_6, bs_4); hs = VMACHI(hs, as_6, bs_4);
    p0 = VMACLO(p0, ar_6, br_4); h0 = VMACHI(h0, ar_6, br_4);
    p1 = VMACLO(p1, ai_6, bi_4); h1 = VMACHI(h1, ai_6, bi_4);
    ps = VMACLO(ps, as_7, bs_3); hs = VMACHI(hs, as_7, bs_3);
    p0 = VMACLO(p0, ar_7, br_3); h0 = VMACHI(h0, ar_7, br_3);
    p1 = VMACLO(p1, ai_7, bi_3); h1 = VMACHI(h1, ai_7, bi_3);
    ps = VMACLO(ps, as_8, bs_2); hs = VMACHI(hs, as_8, bs_2);
    p0 = VMACLO(p0, ar_8, br_2); h0 = VMACHI(h0, ar_8, br_2);
    p1 = VMACLO(p1, ai_8, bi_2); h1 = VMACHI(h1, ai_8, bi_2);
    ps = VMACLO(ps, as_9, bs_1); hs = VMACHI(hs, as_9, bs_1);
    p0 = VMACLO(p0, ar_9, br_1); h0 = VMACHI(h0, ar_9, br_1);
    p1 = VMACLO(p1, ai_9, bi_1); h1 = VMACHI(h1, ai_9, bi_1);
    ps = VMACLO(ps, as_10, bs_0); hs = VMACHI(hs, as_10, bs_0);
    p0 = VMACLO(p0, ar_10, br_0); h0 = VMACHI(h0, ar_10, br_0);
    p1 = VMACLO(p1, ai_10, bi_0); h1 = VMACHI(h1, ai_10, bi_0);
    zr[10] = VSUB(p0, p1);
    zi[10] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_0, bs_11); hs = VMACHI(hs, as_0, bs_11);
    p0 = VMACLO(p0, ar_0, br_11); h0 = VMACHI(h0, ar_0, br_11);
    p1 = VMACLO(p1, ai_0, bi_11); h1 = VMACHI(h1, ai_0, bi_11);
    ps = VMACLO(ps, as_1, bs_10); hs = VMACHI(hs, as_1, bs_10);
    p0 = VMACLO(p0, ar_1, br_10); h0 = VMACHI(h0, ar_1, br_10);
    p1 = VMACLO(p1, ai_1, bi_10); h1 = VMACHI(h1, ai_1, bi_10);
    ps = VMACLO(ps, as_2, bs_9); hs = VMACHI(hs, as_2, bs_9);
    p0 = VMACLO(p0, ar_2, br_9); h0 = VMACHI(h0, ar_2, br_9);
    p1 = VMACLO(p1, ai_2, bi_9); h1 = VMACHI(h1, ai_2, bi_9);
    ps = VMACLO(ps, as_3, bs_8); hs = VMACHI(hs, as_3, bs_8);
    p0 = VMACLO(p0, ar_3, br_8); h0 = VMACHI(h0, ar_3, br_8);
    p1 = VMACLO(p1, ai_3, bi_8); h1 = VMACHI(h1, ai_3, bi_8);
    ps = VMACLO(ps, as_4, bs_7); hs = VMACHI(hs, as_4, bs_7);
    p0 = VMACLO(p0, ar_4, br_7); h0 = VMACHI(h0, ar_4, br_7);
    p1 = VMACLO(p1, ai_4, bi_7); h1 = VMACHI(h1, ai_4, bi_7);
    ps = VMACLO(ps, as_5, bs_6); hs = VMACHI(hs, as_5, bs_6);
    p0 = VMACLO(p0, ar_5, br_6); h0 = VMACHI(h0, ar_5, br_6);
    p1 = VMACLO(p1, ai_5, bi_6); h1 = VMACHI(h1, ai_5, bi_6);
    ps = VMACLO(ps, as_6, bs_5); hs = VMACHI(hs, as_6, bs_5);
    p0 = VMACLO(p0, ar_6, br_5); h0 = VMACHI(h0, ar_6, br_5);
    p1 = VMACLO(p1, ai_6, bi_5); h1 = VMACHI(h1, ai_6, bi_5);
    ps = VMACLO(ps, as_7, bs_4); hs = VMACHI(hs, as_7, bs_4);
    p0 = VMACLO(p0, ar_7, br_4); h0 = VMACHI(h0, ar_7, br_4);
    p1 = VMACLO(p1, ai_7, bi_4); h1 = VMACHI(h1, ai_7, bi_4);
    ps = VMACLO(ps, as_8, bs_3); hs = VMACHI(hs, as_8, bs_3);
    p0 = VMACLO(p0, ar_8, br_3); h0 = VMACHI(h0, ar_8, br_3);
    p1 = VMACLO(p1, ai_8, bi_3); h1 = VMACHI(h1, ai_8, bi_3);
    ps = VMACLO(ps, as_9, bs_2); hs = VMACHI(hs, as_9, bs_2);
    p0 = VMACLO(p0, ar_9, br_2); h0 = VMACHI(h0, ar_9, br_2);
    p1 = VMACLO(p1, ai_9, bi_2); h1 = VMACHI(h1, ai_9, bi_2);
    ps = VMACLO(ps, as_10, bs_1); hs = VMACHI(hs, as_10, bs_1);
    p0 = VMACLO(p0, ar_10, br_1); h0 = VMACHI(h0, ar_10, br_1);
    p1 = VMACLO(p1, ai_10, bi_1); h1 = VMACHI(h1, ai_10, bi_1);
    ps = VMACLO(ps, as_11, bs_0); hs = VMACHI(hs, as_11, bs_0);
    p0 = VMACLO(p0, ar_11, br_0); h0 = VMACHI(h0, ar_11, br_0);
    p1 = VMACLO(p1, ai_11, bi_0); h1 = VMACHI(h1, ai_11, bi_0);
    zr[11] = VSUB(p0, p1);
    zi[11] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_0, bs_12); hs = VMACHI(hs, as_0, bs_12);
    p0 = VMACLO(p0, ar_0, br_12); h0 = VMACHI(h0, ar_0, br_12);
    p1 = VMACLO(p1, ai_0, bi_12); h1 = VMACHI(h1, ai_0, bi_12);
    ps = VMACLO(ps, as_1, bs_11); hs = VMACHI(hs, as_1, bs_11);
    p0 = VMACLO(p0, ar_1, br_11); h0 = VMACHI(h0, ar_1, br_11);
    p1 = VMACLO(p1, ai_1, bi_11); h1 = VMACHI(h1, ai_1, bi_11);
    ps = VMACLO(ps, as_2, bs_10); hs = VMACHI(hs, as_2, bs_10);
    p0 = VMACLO(p0, ar_2, br_10); h0 = VMACHI(h0, ar_2, br_10);
    p1 = VMACLO(p1, ai_2, bi_10); h1 = VMACHI(h1, ai_2, bi_10);
    ps = VMACLO(ps, as_3, bs_9); hs = VMACHI(hs, as_3, bs_9);
    p0 = VMACLO(p0, ar_3, br_9); h0 = VMACHI(h0, ar_3, br_9);
    p1 = VMACLO(p1, ai_3, bi_9); h1 = VMACHI(h1, ai_3, bi_9);
    ps = VMACLO(ps, as_4, bs_8); hs = VMACHI(hs, as_4, bs_8);
    p0 = VMACLO(p0, ar_4, br_8); h0 = VMACHI(h0, ar_4, br_8);
    p1 = VMACLO(p1, ai_4, bi_8); h1 = VMACHI(h1, ai_4, bi_8);
    ps = VMACLO(ps, as_5, bs_7); hs = VMACHI(hs, as_5, bs_7);
    p0 = VMACLO(p0, ar_5, br_7); h0 = VMACHI(h0, ar_5, br_7);
    p1 = VMACLO(p1, ai_5, bi_7); h1 = VMACHI(h1, ai_5, bi_7);
    ps = VMACLO(ps, as_6, bs_6); hs = VMACHI(hs, as_6, bs_6);
    p0 = VMACLO(p0, ar_6, br_6); h0 = VMACHI(h0, ar_6, br_6);
    p1 = VMACLO(p1, ai_6, bi_6); h1 = VMACHI(h1, ai_6, bi_6);
    ps = VMACLO(ps, as_7, bs_5); hs = VMACHI(hs, as_7, bs_5);
    p0 = VMACLO(p0, ar_7, br_5); h0 = VMACHI(h0, ar_7, br_5);
    p1 = VMACLO(p1, ai_7, bi_5); h1 = VMACHI(h1, ai_7, bi_5);
    ps = VMACLO(ps, as_8, bs_4); hs = VMACHI(hs, as_8, bs_4);
    p0 = VMACLO(p0, ar_8, br_4); h0 = VMACHI(h0, ar_8, br_4);
    p1 = VMACLO(p1, ai_8, bi_4); h1 = VMACHI(h1, ai_8, bi_4);
    ps = VMACLO(ps, as_9, bs_3); hs = VMACHI(hs, as_9, bs_3);
    p0 = VMACLO(p0, ar_9, br_3); h0 = VMACHI(h0, ar_9, br_3);
    p1 = VMACLO(p1, ai_9, bi_3); h1 = VMACHI(h1, ai_9, bi_3);
    ps = VMACLO(ps, as_10, bs_2); hs = VMACHI(hs, as_10, bs_2);
    p0 = VMACLO(p0, ar_10, br_2); h0 = VMACHI(h0, ar_10, br_2);
    p1 = VMACLO(p1, ai_10, bi_2); h1 = VMACHI(h1, ai_10, bi_2);
    ps = VMACLO(ps, as_11, bs_1); hs = VMACHI(hs, as_11, bs_1);
    p0 = VMACLO(p0, ar_11, br_1); h0 = VMACHI(h0, ar_11, br_1);
    p1 = VMACLO(p1, ai_11, bi_1); h1 = VMACHI(h1, ai_11, bi_1);
    ps = VMACLO(ps, as_12, bs_0); hs = VMACHI(hs, as_12, bs_0);
    p0 = VMACLO(p0, ar_12, br_0); h0 = VMACHI(h0, ar_12, br_0);
    p1 = VMACLO(p1, ai_12, bi_0); h1 = VMACHI(h1, ai_12, bi_0);
    zr[12] = VSUB(p0, p1);
    zi[12] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_0, bs_13); hs = VMACHI(hs, as_0, bs_13);
    p0 = VMACLO(p0, ar_0, br_13); h0 = VMACHI(h0, ar_0, br_13);
    p1 = VMACLO(p1, ai_0, bi_13); h1 = VMACHI(h1, ai_0, bi_13);
    ps = VMACLO(ps, as_1, bs_12); hs = VMACHI(hs, as_1, bs_12);
    p0 = VMACLO(p0, ar_1, br_12); h0 = VMACHI(h0, ar_1, br_12);
    p1 = VMACLO(p1, ai_1, bi_12); h1 = VMACHI(h1, ai_1, bi_12);
    ps = VMACLO(ps, as_2, bs_11); hs = VMACHI(hs, as_2, bs_11);
    p0 = VMACLO(p0, ar_2, br_11); h0 = VMACHI(h0, ar_2, br_11);
    p1 = VMACLO(p1, ai_2, bi_11); h1 = VMACHI(h1, ai_2, bi_11);
    ps = VMACLO(ps, as_3, bs_10); hs = VMACHI(hs, as_3, bs_10);
    p0 = VMACLO(p0, ar_3, br_10); h0 = VMACHI(h0, ar_3, br_10);
    p1 = VMACLO(p1, ai_3, bi_10); h1 = VMACHI(h1, ai_3, bi_10);
    ps = VMACLO(ps, as_4, bs_9); hs = VMACHI(hs, as_4, bs_9);
    p0 = VMACLO(p0, ar_4, br_9); h0 = VMACHI(h0, ar_4, br_9);
    p1 = VMACLO(p1, ai_4, bi_9); h1 = VMACHI(h1, ai_4, bi_9);
    ps = VMACLO(ps, as_5, bs_8); hs = VMACHI(hs, as_5, bs_8);
    p0 = VMACLO(p0, ar_5, br_8); h0 = VMACHI(h0, ar_5, br_8);
    p1 = VMACLO(p1, ai_5, bi_8); h1 = VMACHI(h1, ai_5, bi_8);
    ps = VMACLO(ps, as_6, bs_7); hs = VMACHI(hs, as_6, bs_7);
    p0 = VMACLO(p0, ar_6, br_7); h0 = VMACHI(h0, ar_6, br_7);
    p1 = VMACLO(p1, ai_6, bi_7); h1 = VMACHI(h1, ai_6, bi_7);
    ps = VMACLO(ps, as_7, bs_6); hs = VMACHI(hs, as_7, bs_6);
    p0 = VMACLO(p0, ar_7, br_6); h0 = VMACHI(h0, ar_7, br_6);
    p1 = VMACLO(p1, ai_7, bi_6); h1 = VMACHI(h1, ai_7, bi_6);
    ps = VMACLO(ps, as_8, bs_5); hs = VMACHI(hs, as_8, bs_5);
    p0 = VMACLO(p0, ar_8, br_5); h0 = VMACHI(h0, ar_8, br_5);
    p1 = VMACLO(p1, ai_8, bi_5); h1 = VMACHI(h1, ai_8, bi_5);
    ps = VMACLO(ps, as_9, bs_4); hs = VMACHI(hs, as_9, bs_4);
    p0 = VMACLO(p0, ar_9, br_4); h0 = VMACHI(h0, ar_9, br_4);
    p1 = VMACLO(p1, ai_9, bi_4); h1 = VMACHI(h1, ai_9, bi_4);
    ps = VMACLO(ps, as_10, bs_3); hs = VMACHI(hs, as_10, bs_3);
    p0 = VMACLO(p0, ar_10, br_3); h0 = VMACHI(h0, ar_10, br_3);
    p1 = VMACLO(p1, ai_10, bi_3); h1 = VMACHI(h1, ai_10, bi_3);
    ps = VMACLO(ps, as_11, bs_2); hs = VMACHI(hs, as_11, bs_2);
    p0 = VMACLO(p0, ar_11, br_2); h0 = VMACHI(h0, ar_11, br_2);
    p1 = VMACLO(p1, ai_11, bi_2); h1 = VMACHI(h1, ai_11, bi_2);
    ps = VMACLO(ps, as_12, bs_1); hs = VMACHI(hs, as_12, bs_1);
    p0 = VMACLO(p0, ar_12, br_1); h0 = VMACHI(h0, ar_12, br_1);
    p1 = VMACLO(p1, ai_12, bi_1); h1 = VMACHI(h1, ai_12, bi_1);
    ps = VMACLO(ps, as_13, bs_0); hs = VMACHI(hs, as_13, bs_0);
    p0 = VMACLO(p0, ar_13, br_0); h0 = VMACHI(h0, ar_13, br_0);
    p1 = VMACLO(p1, ai_13, bi_0); h1 = VMACHI(h1, ai_13, bi_0);
    zr[13] = VSUB(p0, p1);
    zi[13] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_0, bs_14); hs = VMACHI(hs, as_0, bs_14);
    p0 = VMACLO(p0, ar_0, br_14); h0 = VMACHI(h0, ar_0, br_14);
    p1 = VMACLO(p1, ai_0, bi_14); h1 = VMACHI(h1, ai_0, bi_14);
    ps = VMACLO(ps, as_1, bs_13); hs = VMACHI(hs, as_1, bs_13);
    p0 = VMACLO(p0, ar_1, br_13); h0 = VMACHI(h0, ar_1, br_13);
    p1 = VMACLO(p1, ai_1, bi_13); h1 = VMACHI(h1, ai_1, bi_13);
    ps = VMACLO(ps, as_2, bs_12); hs = VMACHI(hs, as_2, bs_12);
    p0 = VMACLO(p0, ar_2, br_12); h0 = VMACHI(h0, ar_2, br_12);
    p1 = VMACLO(p1, ai_2, bi_12); h1 = VMACHI(h1, ai_2, bi_12);
    ps = VMACLO(ps, as_3, bs_11); hs = VMACHI(hs, as_3, bs_11);
    p0 = VMACLO(p0, ar_3, br_11); h0 = VMACHI(h0, ar_3, br_11);
    p1 = VMACLO(p1, ai_3, bi_11); h1 = VMACHI(h1, ai_3, bi_11);
    ps = VMACLO(ps, as_4, bs_10); hs = VMACHI(hs, as_4, bs_10);
    p0 = VMACLO(p0, ar_4, br_10); h0 = VMACHI(h0, ar_4, br_10);
    p1 = VMACLO(p1, ai_4, bi_10); h1 = VMACHI(h1, ai_4, bi_10);
    ps = VMACLO(ps, as_5, bs_9); hs = VMACHI(hs, as_5, bs_9);
    p0 = VMACLO(p0, ar_5, br_9); h0 = VMACHI(h0, ar_5, br_9);
    p1 = VMACLO(p1, ai_5, bi_9); h1 = VMACHI(h1, ai_5, bi_9);
    ps = VMACLO(ps, as_6, bs_8); hs = VMACHI(hs, as_6, bs_8);
    p0 = VMACLO(p0, ar_6, br_8); h0 = VMACHI(h0, ar_6, br_8);
    p1 = VMACLO(p1, ai_6, bi_8); h1 = VMACHI(h1, ai_6, bi_8);
    ps = VMACLO(ps, as_7, bs_7); hs = VMACHI(hs, as_7, bs_7);
    p0 = VMACLO(p0, ar_7, br_7); h0 = VMACHI(h0, ar_7, br_7);
    p1 = VMACLO(p1, ai_7, bi_7); h1 = VMACHI(h1, ai_7, bi_7);
    ps = VMACLO(ps, as_8, bs_6); hs = VMACHI(hs, as_8, bs_6);
    p0 = VMACLO(p0, ar_8, br_6); h0 = VMACHI(h0, ar_8, br_6);
    p1 = VMACLO(p1, ai_8, bi_6); h1 = VMACHI(h1, ai_8, bi_6);
    ps = VMACLO(ps, as_9, bs_5); hs = VMACHI(hs, as_9, bs_5);
    p0 = VMACLO(p0, ar_9, br_5); h0 = VMACHI(h0, ar_9, br_5);
    p1 = VMACLO(p1, ai_9, bi_5); h1 = VMACHI(h1, ai_9, bi_5);
    ps = VMACLO(ps, as_10, bs_4); hs = VMACHI(hs, as_10, bs_4);
    p0 = VMACLO(p0, ar_10, br_4); h0 = VMACHI(h0, ar_10, br_4);
    p1 = VMACLO(p1, ai_10, bi_4); h1 = VMACHI(h1, ai_10, bi_4);
    ps = VMACLO(ps, as_11, bs_3); hs = VMACHI(hs, as_11, bs_3);
    p0 = VMACLO(p0, ar_11, br_3); h0 = VMACHI(h0, ar_11, br_3);
    p1 = VMACLO(p1, ai_11, bi_3); h1 = VMACHI(h1, ai_11, bi_3);
    ps = VMACLO(ps, as_12, bs_2); hs = VMACHI(hs, as_12, bs_2);
    p0 = VMACLO(p0, ar_12, br_2); h0 = VMACHI(h0, ar_12, br_2);
    p1 = VMACLO(p1, ai_12, bi_2); h1 = VMACHI(h1, ai_12, bi_2);
    ps = VMACLO(ps, as_13, bs_1); hs = VMACHI(hs, as_13, bs_1);
    p0 = VMACLO(p0, ar_13, br_1); h0 = VMACHI(h0, ar_13, br_1);
    p1 = VMACLO(p1, ai_13, bi_1); h1 = VMACHI(h1, ai_13, bi_1);
    ps = VMACLO(ps, as_14, bs_0); hs = VMACHI(hs, as_14, bs_0);
    p0 = VMACLO(p0, ar_14, br_0); h0 = VMACHI(h0, ar_14, br_0);
    p1 = VMACLO(p1, ai_14, bi_0); h1 = VMACHI(h1, ai_14, bi_0);
    zr[14] = VSUB(p0, p1);
    zi[14] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_0, bs_15); hs = VMACHI(hs, as_0, bs_15);
    p0 = VMACLO(p0, ar_0, br_15); h0 = VMACHI(h0, ar_0, br_15);
    p1 = VMACLO(p1, ai_0, bi_15); h1 = VMACHI(h1, ai_0, bi_15);
    ps = VMACLO(ps, as_1, bs_14); hs = VMACHI(hs, as_1, bs_14);
    p0 = VMACLO(p0, ar_1, br_14); h0 = VMACHI(h0, ar_1, br_14);
    p1 = VMACLO(p1, ai_1, bi_14); h1 = VMACHI(h1, ai_1, bi_14);
    ps = VMACLO(ps, as_2, bs_13); hs = VMACHI(hs, as_2, bs_13);
    p0 = VMACLO(p0, ar_2, br_13); h0 = VMACHI(h0, ar_2, br_13);
    p1 = VMACLO(p1, ai_2, bi_13); h1 = VMACHI(h1, ai_2, bi_13);
    ps = VMACLO(ps, as_3, bs_12); hs = VMACHI(hs, as_3, bs_12);
    p0 = VMACLO(p0, ar_3, br_12); h0 = VMACHI(h0, ar_3, br_12);
    p1 = VMACLO(p1, ai_3, bi_12); h1 = VMACHI(h1, ai_3, bi_12);
    ps = VMACLO(ps, as_4, bs_11); hs = VMACHI(hs, as_4, bs_11);
    p0 = VMACLO(p0, ar_4, br_11); h0 = VMACHI(h0, ar_4, br_11);
    p1 = VMACLO(p1, ai_4, bi_11); h1 = VMACHI(h1, ai_4, bi_11);
    ps = VMACLO(ps, as_5, bs_10); hs = VMACHI(hs, as_5, bs_10);
    p0 = VMACLO(p0, ar_5, br_10); h0 = VMACHI(h0, ar_5, br_10);
    p1 = VMACLO(p1, ai_5, bi_10); h1 = VMACHI(h1, ai_5, bi_10);
    ps = VMACLO(ps, as_6, bs_9); hs = VMACHI(hs, as_6, bs_9);
    p0 = VMACLO(p0, ar_6, br_9); h0 = VMACHI(h0, ar_6, br_9);
    p1 = VMACLO(p1, ai_6, bi_9); h1 = VMACHI(h1, ai_6, bi_9);
    ps = VMACLO(ps, as_7, bs_8); hs = VMACHI(hs, as_7, bs_8);
    p0 = VMACLO(p0, ar_7, br_8); h0 = VMACHI(h0, ar_7, br_8);
    p1 = VMACLO(p1, ai_7, bi_8); h1 = VMACHI(h1, ai_7, bi_8);
    ps = VMACLO(ps, as_8, bs_7); hs = VMACHI(hs, as_8, bs_7);
    p0 = VMACLO(p0, ar_8, br_7); h0 = VMACHI(h0, ar_8, br_7);
    p1 = VMACLO(p1, ai_8, bi_7); h1 = VMACHI(h1, ai_8, bi_7);
    ps = VMACLO(ps, as_9, bs_6); hs = VMACHI(hs, as_9, bs_6);
    p0 = VMACLO(p0, ar_9, br_6); h0 = VMACHI(h0, ar_9, br_6);
    p1 = VMACLO(p1, ai_9, bi_6); h1 = VMACHI(h1, ai_9, bi_6);
    ps = VMACLO(ps, as_10, bs_5); hs = VMACHI(hs, as_10, bs_5);
    p0 = VMACLO(p0, ar_10, br_5); h0 = VMACHI(h0, ar_10, br_5);
    p1 = VMACLO(p1, ai_10, bi_5); h1 = VMACHI(h1, ai_10, bi_5);
    ps = VMACLO(ps, as_11, bs_4); hs = VMACHI(hs, as_11, bs_4);
    p0 = VMACLO(p0, ar_11, br_4); h0 = VMACHI(h0, ar_11, br_4);
    p1 = VMACLO(p1, ai_11, bi_4); h1 = VMACHI(h1, ai_11, bi_4);
    ps = VMACLO(ps, as_12, bs_3); hs = VMACHI(hs, as_12, bs_3);
    p0 = VMACLO(p0, ar_12, br_3); h0 = VMACHI(h0, ar_12, br_3);
    p1 = VMACLO(p1, ai_12, bi_3); h1 = VMACHI(h1, ai_12, bi_3);
    ps = VMACLO(ps, as_13, bs_2); hs = VMACHI(hs, as_13, bs_2);
    p0 = VMACLO(p0, ar_13, br_2); h0 = VMACHI(h0, ar_13, br_2);
    p1 = VMACLO(p1, ai_13, bi_2); h1 = VMACHI(h1, ai_13, bi_2);
    ps = VMACLO(ps, as_14, bs_1); hs = VMACHI(hs, as_14, bs_1);
    p0 = VMACLO(p0, ar_14, br_1); h0 = VMACHI(h0, ar_14, br_1);
    p1 = VMACLO(p1, ai_14, bi_1); h1 = VMACHI(h1, ai_14, bi_1);
    ps = VMACLO(ps, as_15, bs_0); hs = VMACHI(hs, as_15, bs_0);
    p0 = VMACLO(p0, ar_15, br_0); h0 = VMACHI(h0, ar_15, br_0);
    p1 = VMACLO(p1, ai_15, bi_0); h1 = VMACHI(h1, ai_15, bi_0);
    zr[15] = VSUB(p0, p1);
    zi[15] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_0, bs_16); hs = VMACHI(hs, as_0, bs_16);
    p0 = VMACLO(p0, ar_0, br_16); h0 = VMACHI(h0, ar_0, br_16);
    p1 = VMACLO(p1, ai_0, bi_16); h1 = VMACHI(h1, ai_0, bi_16);
    ps = VMACLO(ps, as_1, bs_15); hs = VMACHI(hs, as_1, bs_15);
    p0 = VMACLO(p0, ar_1, br_15); h0 = VMACHI(h0, ar_1, br_15);
    p1 = VMACLO(p1, ai_1, bi_15); h1 = VMACHI(h1, ai_1, bi_15);
    ps = VMACLO(ps, as_2, bs_14); hs = VMACHI(hs, as_2, bs_14);
    p0 = VMACLO(p0, ar_2, br_14); h0 = VMACHI(h0, ar_2, br_14);
    p1 = VMACLO(p1, ai_2, bi_14); h1 = VMACHI(h1, ai_2, bi_14);
    ps = VMACLO(ps, as_3, bs_13); hs = VMACHI(hs, as_3, bs_13);
    p0 = VMACLO(p0, ar_3, br_13); h0 = VMACHI(h0, ar_3, br_13);
    p1 = VMACLO(p1, ai_3, bi_13); h1 = VMACHI(h1, ai_3, bi_13);
    ps = VMACLO(ps, as_4, bs_12); hs = VMACHI(hs, as_4, bs_12);
    p0 = VMACLO(p0, ar_4, br_12); h0 = VMACHI(h0, ar_4, br_12);
    p1 = VMACLO(p1, ai_4, bi_12); h1 = VMACHI(h1, ai_4, bi_12);
    ps = VMACLO(ps, as_5, bs_11); hs = VMACHI(hs, as_5, bs_11);
    p0 = VMACLO(p0, ar_5, br_11); h0 = VMACHI(h0, ar_5, br_11);
    p1 = VMACLO(p1, ai_5, bi_11); h1 = VMACHI(h1, ai_5, bi_11);
    ps = VMACLO(ps, as_6, bs_10); hs = VMACHI(hs, as_6, bs_10);
    p0 = VMACLO(p0, ar_6, br_10); h0 = VMACHI(h0, ar_6, br_10);
    p1 = VMACLO(p1, ai_6, bi_10); h1 = VMACHI(h1, ai_6, bi_10);
    ps = VMACLO(ps, as_7, bs_9); hs = VMACHI(hs, as_7, bs_9);
    p0 = VMACLO(p0, ar_7, br_9); h0 = VMACHI(h0, ar_7, br_9);
    p1 = VMACLO(p1, ai_7, bi_9); h1 = VMACHI(h1, ai_7, bi_9);
    ps = VMACLO(ps, as_8, bs_8); hs = VMACHI(hs, as_8, bs_8);
    p0 = VMACLO(p0, ar_8, br_8); h0 = VMACHI(h0, ar_8, br_8);
    p1 = VMACLO(p1, ai_8, bi_8); h1 = VMACHI(h1, ai_8, bi_8);
    ps = VMACLO(ps, as_9, bs_7); hs = VMACHI(hs, as_9, bs_7);
    p0 = VMACLO(p0, ar_9, br_7); h0 = VMACHI(h0, ar_9, br_7);
    p1 = VMACLO(p1, ai_9, bi_7); h1 = VMACHI(h1, ai_9, bi_7);
    ps = VMACLO(ps, as_10, bs_6); hs = VMACHI(hs, as_10, bs_6);
    p0 = VMACLO(p0, ar_10, br_6); h0 = VMACHI(h0, ar_10, br_6);
    p1 = VMACLO(p1, ai_10, bi_6); h1 = VMACHI(h1, ai_10, bi_6);
    ps = VMACLO(ps, as_11, bs_5); hs = VMACHI(hs, as_11, bs_5);
    p0 = VMACLO(p0, ar_11, br_5); h0 = VMACHI(h0, ar_11, br_5);
    p1 = VMACLO(p1, ai_11, bi_5); h1 = VMACHI(h1, ai_11, bi_5);
    ps = VMACLO(ps, as_12, bs_4); hs = VMACHI(hs, as_12, bs_4);
    p0 = VMACLO(p0, ar_12, br_4); h0 = VMACHI(h0, ar_12, br_4);
    p1 = VMACLO(p1, ai_12, bi_4); h1 = VMACHI(h1, ai_12, bi_4);
    ps = VMACLO(ps, as_13, bs_3); hs = VMACHI(hs, as_13, bs_3);
    p0 = VMACLO(p0, ar_13, br_3); h0 = VMACHI(h0, ar_13, br_3);
    p1 = VMACLO(p1, ai_13, bi_3); h1 = VMACHI(h1, ai_13, bi_3);
    ps = VMACLO(ps, as_14, bs_2); hs = VMACHI(hs, as_14, bs_2);
    p0 = VMACLO(p0, ar_14, br_2); h0 = VMACHI(h0, ar_14, br_2);
    p1 = VMACLO(p1, ai_14, bi_2); h1 = VMACHI(h1, ai_14, bi_2);
    ps = VMACLO(ps, as_15, bs_1); hs = VMACHI(hs, as_15, bs_1);
    p0 = VMACLO(p0, ar_15, br_1); h0 = VMACHI(h0, ar_15, br_1);
    p1 = VMACLO(p1, ai_15, bi_1); h1 = VMACHI(h1, ai_15, bi_1);
    ps = VMACLO(ps, as_16, bs_0); hs = VMACHI(hs, as_16, bs_0);
    p0 = VMACLO(p0, ar_16, br_0); h0 = VMACHI(h0, ar_16, br_0);
    p1 = VMACLO(p1, ai_16, bi_0); h1 = VMACHI(h1, ai_16, bi_0);
    zr[16] = VSUB(p0, p1);
    zi[16] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_1, bs_16); hs = VMACHI(hs, as_1, bs_16);
    p0 = VMACLO(p0, ar_1, br_16); h0 = VMACHI(h0, ar_1, br_16);
    p1 = VMACLO(p1, ai_1, bi_16); h1 = VMACHI(h1, ai_1, bi_16);
    ps = VMACLO(ps, as_2, bs_15); hs = VMACHI(hs, as_2, bs_15);
    p0 = VMACLO(p0, ar_2, br_15); h0 = VMACHI(h0, ar_2, br_15);
    p1 = VMACLO(p1, ai_2, bi_15); h1 = VMACHI(h1, ai_2, bi_15);
    ps = VMACLO(ps, as_3, bs_14); hs = VMACHI(hs, as_3, bs_14);
    p0 = VMACLO(p0, ar_3, br_14); h0 = VMACHI(h0, ar_3, br_14);
    p1 = VMACLO(p1, ai_3, bi_14); h1 = VMACHI(h1, ai_3, bi_14);
    ps = VMACLO(ps, as_4, bs_13); hs = VMACHI(hs, as_4, bs_13);
    p0 = VMACLO(p0, ar_4, br_13); h0 = VMACHI(h0, ar_4, br_13);
    p1 = VMACLO(p1, ai_4, bi_13); h1 = VMACHI(h1, ai_4, bi_13);
    ps = VMACLO(ps, as_5, bs_12); hs = VMACHI(hs, as_5, bs_12);
    p0 = VMACLO(p0, ar_5, br_12); h0 = VMACHI(h0, ar_5, br_12);
    p1 = VMACLO(p1, ai_5, bi_12); h1 = VMACHI(h1, ai_5, bi_12);
    ps = VMACLO(ps, as_6, bs_11); hs = VMACHI(hs, as_6, bs_11);
    p0 = VMACLO(p0, ar_6, br_11); h0 = VMACHI(h0, ar_6, br_11);
    p1 = VMACLO(p1, ai_6, bi_11); h1 = VMACHI(h1, ai_6, bi_11);
    ps = VMACLO(ps, as_7, bs_10); hs = VMACHI(hs, as_7, bs_10);
    p0 = VMACLO(p0, ar_7, br_10); h0 = VMACHI(h0, ar_7, br_10);
    p1 = VMACLO(p1, ai_7, bi_10); h1 = VMACHI(h1, ai_7, bi_10);
    ps = VMACLO(ps, as_8, bs_9); hs = VMACHI(hs, as_8, bs_9);
    p0 = VMACLO(p0, ar_8, br_9); h0 = VMACHI(h0, ar_8, br_9);
    p1 = VMACLO(p1, ai_8, bi_9); h1 = VMACHI(h1, ai_8, bi_9);
    ps = VMACLO(ps, as_9, bs_8); hs = VMACHI(hs, as_9, bs_8);
    p0 = VMACLO(p0, ar_9, br_8); h0 = VMACHI(h0, ar_9, br_8);
    p1 = VMACLO(p1, ai_9, bi_8); h1 = VMACHI(h1, ai_9, bi_8);
    ps = VMACLO(ps, as_10, bs_7); hs = VMACHI(hs, as_10, bs_7);
    p0 = VMACLO(p0, ar_10, br_7); h0 = VMACHI(h0, ar_10, br_7);
    p1 = VMACLO(p1, ai_10, bi_7); h1 = VMACHI(h1, ai_10, bi_7);
    ps = VMACLO(ps, as_11, bs_6); hs = VMACHI(hs, as_11, bs_6);
    p0 = VMACLO(p0, ar_11, br_6); h0 = VMACHI(h0, ar_11, br_6);
    p1 = VMACLO(p1, ai_11, bi_6); h1 = VMACHI(h1, ai_11, bi_6);
    ps = VMACLO(ps, as_12, bs_5); hs = VMACHI(hs, as_12, bs_5);
    p0 = VMACLO(p0, ar_12, br_5); h0 = VMACHI(h0, ar_12, br_5);
    p1 = VMACLO(p1, ai_12, bi_5); h1 = VMACHI(h1, ai_12, bi_5);
    ps = VMACLO(ps, as_13, bs_4); hs = VMACHI(hs, as_13, bs_4);
    p0 = VMACLO(p0, ar_13, br_4); h0 = VMACHI(h0, ar_13, br_4);
    p1 = VMACLO(p1, ai_13, bi_4); h1 = VMACHI(h1, ai_13, bi_4);
    ps = VMACLO(ps, as_14, bs_3); hs = VMACHI(hs, as_14, bs_3);
    p0 = VMACLO(p0, ar_14, br_3); h0 = VMACHI(h0, ar_14, br_3);
    p1 = VMACLO(p1, ai_14, bi_3); h1 = VMACHI(h1, ai_14, bi_3);
    ps = VMACLO(ps, as_15, bs_2); hs = VMACHI(hs, as_15, bs_2);
    p0 = VMACLO(p0, ar_15, br_2); h0 = VMACHI(h0, ar_15, br_2);
    p1 = VMACLO(p1, ai_15, bi_2); h1 = VMACHI(h1, ai_15, bi_2);
    ps = VMACLO(ps, as_16, bs_1); hs = VMACHI(hs, as_16, bs_1);
    p0 = VMACLO(p0, ar_16, br_1); h0 = VMACHI(h0, ar_16, br_1);
    p1 = VMACLO(p1, ai_16, bi_1); h1 = VMACHI(h1, ai_16, bi_1);
    zr[17] = VSUB(p0, p1);
    zi[17] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_2, bs_16); hs = VMACHI(hs, as_2, bs_16);
    p0 = VMACLO(p0, ar_2, br_16); h0 = VMACHI(h0, ar_2, br_16);
    p1 = VMACLO(p1, ai_2, bi_16); h1 = VMACHI(h1, ai_2, bi_16);
    ps = VMACLO(ps, as_3, bs_15); hs = VMACHI(hs, as_3, bs_15);
    p0 = VMACLO(p0, ar_3, br_15); h0 = VMACHI(h0, ar_3, br_15);
    p1 = VMACLO(p1, ai_3, bi_15); h1 = VMACHI(h1, ai_3, bi_15);
    ps = VMACLO(ps, as_4, bs_14); hs = VMACHI(hs, as_4, bs_14);
    p0 = VMACLO(p0, ar_4, br_14); h0 = VMACHI(h0, ar_4, br_14);
    p1 = VMACLO(p1, ai_4, bi_14); h1 = VMACHI(h1, ai_4, bi_14);
    ps = VMACLO(ps, as_5, bs_13); hs = VMACHI(hs, as_5, bs_13);
    p0 = VMACLO(p0, ar_5, br_13); h0 = VMACHI(h0, ar_5, br_13);
    p1 = VMACLO(p1, ai_5, bi_13); h1 = VMACHI(h1, ai_5, bi_13);
    ps = VMACLO(ps, as_6, bs_12); hs = VMACHI(hs, as_6, bs_12);
    p0 = VMACLO(p0, ar_6, br_12); h0 = VMACHI(h0, ar_6, br_12);
    p1 = VMACLO(p1, ai_6, bi_12); h1 = VMACHI(h1, ai_6, bi_12);
    ps = VMACLO(ps, as_7, bs_11); hs = VMACHI(hs, as_7, bs_11);
    p0 = VMACLO(p0, ar_7, br_11); h0 = VMACHI(h0, ar_7, br_11);
    p1 = VMACLO(p1, ai_7, bi_11); h1 = VMACHI(h1, ai_7, bi_11);
    ps = VMACLO(ps, as_8, bs_10); hs = VMACHI(hs, as_8, bs_10);
    p0 = VMACLO(p0, ar_8, br_10); h0 = VMACHI(h0, ar_8, br_10);
    p1 = VMACLO(p1, ai_8, bi_10); h1 = VMACHI(h1, ai_8, bi_10);
    ps = VMACLO(ps, as_9, bs_9); hs = VMACHI(hs, as_9, bs_9);
    p0 = VMACLO(p0, ar_9, br_9); h0 = VMACHI(h0, ar_9, br_9);
    p1 = VMACLO(p1, ai_9, bi_9); h1 = VMACHI(h1, ai_9, bi_9);
    ps = VMACLO(ps, as_10, bs_8); hs = VMACHI(hs, as_10, bs_8);
    p0 = VMACLO(p0, ar_10, br_8); h0 = VMACHI(h0, ar_10, br_8);
    p1 = VMACLO(p1, ai_10, bi_8); h1 = VMACHI(h1, ai_10, bi_8);
    ps = VMACLO(ps, as_11, bs_7); hs = VMACHI(hs, as_11, bs_7);
    p0 = VMACLO(p0, ar_11, br_7); h0 = VMACHI(h0, ar_11, br_7);
    p1 = VMACLO(p1, ai_11, bi_7); h1 = VMACHI(h1, ai_11, bi_7);
    ps = VMACLO(ps, as_12, bs_6); hs = VMACHI(hs, as_12, bs_6);
    p0 = VMACLO(p0, ar_12, br_6); h0 = VMACHI(h0, ar_12, br_6);
    p1 = VMACLO(p1, ai_12, bi_6); h1 = VMACHI(h1, ai_12, bi_6);
    ps = VMACLO(ps, as_13, bs_5); hs = VMACHI(hs, as_13, bs_5);
    p0 = VMACLO(p0, ar_13, br_5); h0 = VMACHI(h0, ar_13, br_5);
    p1 = VMACLO(p1, ai_13, bi_5); h1 = VMACHI(h1, ai_13, bi_5);
    ps = VMACLO(ps, as_14, bs_4); hs = VMACHI(hs, as_14, bs_4);
    p0 = VMACLO(p0, ar_14, br_4); h0 = VMACHI(h0, ar_14, br_4);
    p1 = VMACLO(p1, ai_14, bi_4); h1 = VMACHI(h1, ai_14, bi_4);
    ps = VMACLO(ps, as_15, bs_3); hs = VMACHI(hs, as_15, bs_3);
    p0 = VMACLO(p0, ar_15, br_3); h0 = VMACHI(h0, ar_15, br_3);
    p1 = VMACLO(p1, ai_15, bi_3); h1 = VMACHI(h1, ai_15, bi_3);
    ps = VMACLO(ps, as_16, bs_2); hs = VMACHI(hs, as_16, bs_2);
    p0 = VMACLO(p0, ar_16, br_2); h0 = VMACHI(h0, ar_16, br_2);
    p1 = VMACLO(p1, ai_16, bi_2); h1 = VMACHI(h1, ai_16, bi_2);
    zr[18] = VSUB(p0, p1);
    zi[18] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_3, bs_16); hs = VMACHI(hs, as_3, bs_16);
    p0 = VMACLO(p0, ar_3, br_16); h0 = VMACHI(h0, ar_3, br_16);
    p1 = VMACLO(p1, ai_3, bi_16); h1 = VMACHI(h1, ai_3, bi_16);
    ps = VMACLO(ps, as_4, bs_15); hs = VMACHI(hs, as_4, bs_15);
    p0 = VMACLO(p0, ar_4, br_15); h0 = VMACHI(h0, ar_4, br_15);
    p1 = VMACLO(p1, ai_4, bi_15); h1 = VMACHI(h1, ai_4, bi_15);
    ps = VMACLO(ps, as_5, bs_14); hs = VMACHI(hs, as_5, bs_14);
    p0 = VMACLO(p0, ar_5, br_14); h0 = VMACHI(h0, ar_5, br_14);
    p1 = VMACLO(p1, ai_5, bi_14); h1 = VMACHI(h1, ai_5, bi_14);
    ps = VMACLO(ps, as_6, bs_13); hs = VMACHI(hs, as_6, bs_13);
    p0 = VMACLO(p0, ar_6, br_13); h0 = VMACHI(h0, ar_6, br_13);
    p1 = VMACLO(p1, ai_6, bi_13); h1 = VMACHI(h1, ai_6, bi_13);
    ps = VMACLO(ps, as_7, bs_12); hs = VMACHI(hs, as_7, bs_12);
    p0 = VMACLO(p0, ar_7, br_12); h0 = VMACHI(h0, ar_7, br_12);
    p1 = VMACLO(p1, ai_7, bi_12); h1 = VMACHI(h1, ai_7, bi_12);
    ps = VMACLO(ps, as_8, bs_11); hs = VMACHI(hs, as_8, bs_11);
    p0 = VMACLO(p0, ar_8, br_11); h0 = VMACHI(h0, ar_8, br_11);
    p1 = VMACLO(p1, ai_8, bi_11); h1 = VMACHI(h1, ai_8, bi_11);
    ps = VMACLO(ps, as_9, bs_10); hs = VMACHI(hs, as_9, bs_10);
    p0 = VMACLO(p0, ar_9, br_10); h0 = VMACHI(h0, ar_9, br_10);
    p1 = VMACLO(p1, ai_9, bi_10); h1 = VMACHI(h1, ai_9, bi_10);
    ps = VMACLO(ps, as_10, bs_9); hs = VMACHI(hs, as_10, bs_9);
    p0 = VMACLO(p0, ar_10, br_9); h0 = VMACHI(h0, ar_10, br_9);
    p1 = VMACLO(p1, ai_10, bi_9); h1 = VMACHI(h1, ai_10, bi_9);
    ps = VMACLO(ps, as_11, bs_8); hs = VMACHI(hs, as_11, bs_8);
    p0 = VMACLO(p0, ar_11, br_8); h0 = VMACHI(h0, ar_11, br_8);
    p1 = VMACLO(p1, ai_11, bi_8); h1 = VMACHI(h1, ai_11, bi_8);
    ps = VMACLO(ps, as_12, bs_7); hs = VMACHI(hs, as_12, bs_7);
    p0 = VMACLO(p0, ar_12, br_7); h0 = VMACHI(h0, ar_12, br_7);
    p1 = VMACLO(p1, ai_12, bi_7); h1 = VMACHI(h1, ai_12, bi_7);
    ps = VMACLO(ps, as_13, bs_6); hs = VMACHI(hs, as_13, bs_6);
    p0 = VMACLO(p0, ar_13, br_6); h0 = VMACHI(h0, ar_13, br_6);
    p1 = VMACLO(p1, ai_13, bi_6); h1 = VMACHI(h1, ai_13, bi_6);
    ps = VMACLO(ps, as_14, bs_5); hs = VMACHI(hs, as_14, bs_5);
    p0 = VMACLO(p0, ar_14, br_5); h0 = VMACHI(h0, ar_14, br_5);
    p1 = VMACLO(p1, ai_14, bi_5); h1 = VMACHI(h1, ai_14, bi_5);
    ps = VMACLO(ps, as_15, bs_4); hs = VMACHI(hs, as_15, bs_4);
    p0 = VMACLO(p0, ar_15, br_4); h0 = VMACHI(h0, ar_15, br_4);
    p1 = VMACLO(p1, ai_15, bi_4); h1 = VMACHI(h1, ai_15, bi_4);
    ps = VMACLO(ps, as_16, bs_3); hs = VMACHI(hs, as_16, bs_3);
    p0 = VMACLO(p0, ar_16, br_3); h0 = VMACHI(h0, ar_16, br_3);
    p1 = VMACLO(p1, ai_16, bi_3); h1 = VMACHI(h1, ai_16, bi_3);
    zr[19] = VSUB(p0, p1);
    zi[19] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_4, bs_16); hs = VMACHI(hs, as_4, bs_16);
    p0 = VMACLO(p0, ar_4, br_16); h0 = VMACHI(h0, ar_4, br_16);
    p1 = VMACLO(p1, ai_4, bi_16); h1 = VMACHI(h1, ai_4, bi_16);
    ps = VMACLO(ps, as_5, bs_15); hs = VMACHI(hs, as_5, bs_15);
    p0 = VMACLO(p0, ar_5, br_15); h0 = VMACHI(h0, ar_5, br_15);
    p1 = VMACLO(p1, ai_5, bi_15); h1 = VMACHI(h1, ai_5, bi_15);
    ps = VMACLO(ps, as_6, bs_14); hs = VMACHI(hs, as_6, bs_14);
    p0 = VMACLO(p0, ar_6, br_14); h0 = VMACHI(h0, ar_6, br_14);
    p1 = VMACLO(p1, ai_6, bi_14); h1 = VMACHI(h1, ai_6, bi_14);
    ps = VMACLO(ps, as_7, bs_13); hs = VMACHI(hs, as_7, bs_13);
    p0 = VMACLO(p0, ar_7, br_13); h0 = VMACHI(h0, ar_7, br_13);
    p1 = VMACLO(p1, ai_7, bi_13); h1 = VMACHI(h1, ai_7, bi_13);
    ps = VMACLO(ps, as_8, bs_12); hs = VMACHI(hs, as_8, bs_12);
    p0 = VMACLO(p0, ar_8, br_12); h0 = VMACHI(h0, ar_8, br_12);
    p1 = VMACLO(p1, ai_8, bi_12); h1 = VMACHI(h1, ai_8, bi_12);
    ps = VMACLO(ps, as_9, bs_11); hs = VMACHI(hs, as_9, bs_11);
    p0 = VMACLO(p0, ar_9, br_11); h0 = VMACHI(h0, ar_9, br_11);
    p1 = VMACLO(p1, ai_9, bi_11); h1 = VMACHI(h1, ai_9, bi_11);
    ps = VMACLO(ps, as_10, bs_10); hs = VMACHI(hs, as_10, bs_10);
    p0 = VMACLO(p0, ar_10, br_10); h0 = VMACHI(h0, ar_10, br_10);
    p1 = VMACLO(p1, ai_10, bi_10); h1 = VMACHI(h1, ai_10, bi_10);
    ps = VMACLO(ps, as_11, bs_9); hs = VMACHI(hs, as_11, bs_9);
    p0 = VMACLO(p0, ar_11, br_9); h0 = VMACHI(h0, ar_11, br_9);
    p1 = VMACLO(p1, ai_11, bi_9); h1 = VMACHI(h1, ai_11, bi_9);
    ps = VMACLO(ps, as_12, bs_8); hs = VMACHI(hs, as_12, bs_8);
    p0 = VMACLO(p0, ar_12, br_8); h0 = VMACHI(h0, ar_12, br_8);
    p1 = VMACLO(p1, ai_12, bi_8); h1 = VMACHI(h1, ai_12, bi_8);
    ps = VMACLO(ps, as_13, bs_7); hs = VMACHI(hs, as_13, bs_7);
    p0 = VMACLO(p0, ar_13, br_7); h0 = VMACHI(h0, ar_13, br_7);
    p1 = VMACLO(p1, ai_13, bi_7); h1 = VMACHI(h1, ai_13, bi_7);
    ps = VMACLO(ps, as_14, bs_6); hs = VMACHI(hs, as_14, bs_6);
    p0 = VMACLO(p0, ar_14, br_6); h0 = VMACHI(h0, ar_14, br_6);
    p1 = VMACLO(p1, ai_14, bi_6); h1 = VMACHI(h1, ai_14, bi_6);
    ps = VMACLO(ps, as_15, bs_5); hs = VMACHI(hs, as_15, bs_5);
    p0 = VMACLO(p0, ar_15, br_5); h0 = VMACHI(h0, ar_15, br_5);
    p1 = VMACLO(p1, ai_15, bi_5); h1 = VMACHI(h1, ai_15, bi_5);
    ps = VMACLO(ps, as_16, bs_4); hs = VMACHI(hs, as_16, bs_4);
    p0 = VMACLO(p0, ar_16, br_4); h0 = VMACHI(h0, ar_16, br_4);
    p1 = VMACLO(p1, ai_16, bi_4); h1 = VMACHI(h1, ai_16, bi_4);
    zr[20] = VSUB(p0, p1);
    zi[20] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_5, bs_16); hs = VMACHI(hs, as_5, bs_16);
    p0 = VMACLO(p0, ar_5, br_16); h0 = VMACHI(h0, ar_5, br_16);
    p1 = VMACLO(p1, ai_5, bi_16); h1 = VMACHI(h1, ai_5, bi_16);
    ps = VMACLO(ps, as_6, bs_15); hs = VMACHI(hs, as_6, bs_15);
    p0 = VMACLO(p0, ar_6, br_15); h0 = VMACHI(h0, ar_6, br_15);
    p1 = VMACLO(p1, ai_6, bi_15); h1 = VMACHI(h1, ai_6, bi_15);
    ps = VMACLO(ps, as_7, bs_14); hs = VMACHI(hs, as_7, bs_14);
    p0 = VMACLO(p0, ar_7, br_14); h0 = VMACHI(h0, ar_7, br_14);
    p1 = VMACLO(p1, ai_7, bi_14); h1 = VMACHI(h1, ai_7, bi_14);
    ps = VMACLO(ps, as_8, bs_13); hs = VMACHI(hs, as_8, bs_13);
    p0 = VMACLO(p0, ar_8, br_13); h0 = VMACHI(h0, ar_8, br_13);
    p1 = VMACLO(p1, ai_8, bi_13); h1 = VMACHI(h1, ai_8, bi_13);
    ps = VMACLO(ps, as_9, bs_12); hs = VMACHI(hs, as_9, bs_12);
    p0 = VMACLO(p0, ar_9, br_12); h0 = VMACHI(h0, ar_9, br_12);
    p1 = VMACLO(p1, ai_9, bi_12); h1 = VMACHI(h1, ai_9, bi_12);
    ps = VMACLO(ps, as_10, bs_11); hs = VMACHI(hs, as_10, bs_11);
    p0 = VMACLO(p0, ar_10, br_11); h0 = VMACHI(h0, ar_10, br_11);
    p1 = VMACLO(p1, ai_10, bi_11); h1 = VMACHI(h1, ai_10, bi_11);
    ps = VMACLO(ps, as_11, bs_10); hs = VMACHI(hs, as_11, bs_10);
    p0 = VMACLO(p0, ar_11, br_10); h0 = VMACHI(h0, ar_11, br_10);
    p1 = VMACLO(p1, ai_11, bi_10); h1 = VMACHI(h1, ai_11, bi_10);
    ps = VMACLO(ps, as_12, bs_9); hs = VMACHI(hs, as_12, bs_9);
    p0 = VMACLO(p0, ar_12, br_9); h0 = VMACHI(h0, ar_12, br_9);
    p1 = VMACLO(p1, ai_12, bi_9); h1 = VMACHI(h1, ai_12, bi_9);
    ps = VMACLO(ps, as_13, bs_8); hs = VMACHI(hs, as_13, bs_8);
    p0 = VMACLO(p0, ar_13, br_8); h0 = VMACHI(h0, ar_13, br_8);
    p1 = VMACLO(p1, ai_13, bi_8); h1 = VMACHI(h1, ai_13, bi_8);
    ps = VMACLO(ps, as_14, bs_7); hs = VMACHI(hs, as_14, bs_7);
    p0 = VMACLO(p0, ar_14, br_7); h0 = VMACHI(h0, ar_14, br_7);
    p1 = VMACLO(p1, ai_14, bi_7); h1 = VMACHI(h1, ai_14, bi_7);
    ps = VMACLO(ps, as_15, bs_6); hs = VMACHI(hs, as_15, bs_6);
    p0 = VMACLO(p0, ar_15, br_6); h0 = VMACHI(h0, ar_15, br_6);
    p1 = VMACLO(p1, ai_15, bi_6); h1 = VMACHI(h1, ai_15, bi_6);
    ps = VMACLO(ps, as_16, bs_5); hs = VMACHI(hs, as_16, bs_5);
    p0 = VMACLO(p0, ar_16, br_5); h0 = VMACHI(h0, ar_16, br_5);
    p1 = VMACLO(p1, ai_16, bi_5); h1 = VMACHI(h1, ai_16, bi_5);
    zr[21] = VSUB(p0, p1);
    zi[21] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_6, bs_16); hs = VMACHI(hs, as_6, bs_16);
    p0 = VMACLO(p0, ar_6, br_16); h0 = VMACHI(h0, ar_6, br_16);
    p1 = VMACLO(p1, ai_6, bi_16); h1 = VMACHI(h1, ai_6, bi_16);
    ps = VMACLO(ps, as_7, bs_15); hs = VMACHI(hs, as_7, bs_15);
    p0 = VMACLO(p0, ar_7, br_15); h0 = VMACHI(h0, ar_7, br_15);
    p1 = VMACLO(p1, ai_7, bi_15); h1 = VMACHI(h1, ai_7, bi_15);
    ps = VMACLO(ps, as_8, bs_14); hs = VMACHI(hs, as_8, bs_14);
    p0 = VMACLO(p0, ar_8, br_14); h0 = VMACHI(h0, ar_8, br_14);
    p1 = VMACLO(p1, ai_8, bi_14); h1 = VMACHI(h1, ai_8, bi_14);
    ps = VMACLO(ps, as_9, bs_13); hs = VMACHI(hs, as_9, bs_13);
    p0 = VMACLO(p0, ar_9, br_13); h0 = VMACHI(h0, ar_9, br_13);
    p1 = VMACLO(p1, ai_9, bi_13); h1 = VMACHI(h1, ai_9, bi_13);
    ps = VMACLO(ps, as_10, bs_12); hs = VMACHI(hs, as_10, bs_12);
    p0 = VMACLO(p0, ar_10, br_12); h0 = VMACHI(h0, ar_10, br_12);
    p1 = VMACLO(p1, ai_10, bi_12); h1 = VMACHI(h1, ai_10, bi_12);
    ps = VMACLO(ps, as_11, bs_11); hs = VMACHI(hs, as_11, bs_11);
    p0 = VMACLO(p0, ar_11, br_11); h0 = VMACHI(h0, ar_11, br_11);
    p1 = VMACLO(p1, ai_11, bi_11); h1 = VMACHI(h1, ai_11, bi_11);
    ps = VMACLO(ps, as_12, bs_10); hs = VMACHI(hs, as_12, bs_10);
    p0 = VMACLO(p0, ar_12, br_10); h0 = VMACHI(h0, ar_12, br_10);
    p1 = VMACLO(p1, ai_12, bi_10); h1 = VMACHI(h1, ai_12, bi_10);
    ps = VMACLO(ps, as_13, bs_9); hs = VMACHI(hs, as_13, bs_9);
    p0 = VMACLO(p0, ar_13, br_9); h0 = VMACHI(h0, ar_13, br_9);
    p1 = VMACLO(p1, ai_13, bi_9); h1 = VMACHI(h1, ai_13, bi_9);
    ps = VMACLO(ps, as_14, bs_8); hs = VMACHI(hs, as_14, bs_8);
    p0 = VMACLO(p0, ar_14, br_8); h0 = VMACHI(h0, ar_14, br_8);
    p1 = VMACLO(p1, ai_14, bi_8); h1 = VMACHI(h1, ai_14, bi_8);
    ps = VMACLO(ps, as_15, bs_7); hs = VMACHI(hs, as_15, bs_7);
    p0 = VMACLO(p0, ar_15, br_7); h0 = VMACHI(h0, ar_15, br_7);
    p1 = VMACLO(p1, ai_15, bi_7); h1 = VMACHI(h1, ai_15, bi_7);
    ps = VMACLO(ps, as_16, bs_6); hs = VMACHI(hs, as_16, bs_6);
    p0 = VMACLO(p0, ar_16, br_6); h0 = VMACHI(h0, ar_16, br_6);
    p1 = VMACLO(p1, ai_16, bi_6); h1 = VMACHI(h1, ai_16, bi_6);
    zr[22] = VSUB(p0, p1);
    zi[22] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_7, bs_16); hs = VMACHI(hs, as_7, bs_16);
    p0 = VMACLO(p0, ar_7, br_16); h0 = VMACHI(h0, ar_7, br_16);
    p1 = VMACLO(p1, ai_7, bi_16); h1 = VMACHI(h1, ai_7, bi_16);
    ps = VMACLO(ps, as_8, bs_15); hs = VMACHI(hs, as_8, bs_15);
    p0 = VMACLO(p0, ar_8, br_15); h0 = VMACHI(h0, ar_8, br_15);
    p1 = VMACLO(p1, ai_8, bi_15); h1 = VMACHI(h1, ai_8, bi_15);
    ps = VMACLO(ps, as_9, bs_14); hs = VMACHI(hs, as_9, bs_14);
    p0 = VMACLO(p0, ar_9, br_14); h0 = VMACHI(h0, ar_9, br_14);
    p1 = VMACLO(p1, ai_9, bi_14); h1 = VMACHI(h1, ai_9, bi_14);
    ps = VMACLO(ps, as_10, bs_13); hs = VMACHI(hs, as_10, bs_13);
    p0 = VMACLO(p0, ar_10, br_13); h0 = VMACHI(h0, ar_10, br_13);
    p1 = VMACLO(p1, ai_10, bi_13); h1 = VMACHI(h1, ai_10, bi_13);
    ps = VMACLO(ps, as_11, bs_12); hs = VMACHI(hs, as_11, bs_12);
    p0 = VMACLO(p0, ar_11, br_12); h0 = VMACHI(h0, ar_11, br_12);
    p1 = VMACLO(p1, ai_11, bi_12); h1 = VMACHI(h1, ai_11, bi_12);
    ps = VMACLO(ps, as_12, bs_11); hs = VMACHI(hs, as_12, bs_11);
    p0 = VMACLO(p0, ar_12, br_11); h0 = VMACHI(h0, ar_12, br_11);
    p1 = VMACLO(p1, ai_12, bi_11); h1 = VMACHI(h1, ai_12, bi_11);
    ps = VMACLO(ps, as_13, bs_10); hs = VMACHI(hs, as_13, bs_10);
    p0 = VMACLO(p0, ar_13, br_10); h0 = VMACHI(h0, ar_13, br_10);
    p1 = VMACLO(p1, ai_13, bi_10); h1 = VMACHI(h1, ai_13, bi_10);
    ps = VMACLO(ps, as_14, bs_9); hs = VMACHI(hs, as_14, bs_9);
    p0 = VMACLO(p0, ar_14, br_9); h0 = VMACHI(h0, ar_14, br_9);
    p1 = VMACLO(p1, ai_14, bi_9); h1 = VMACHI(h1, ai_14, bi_9);
    ps = VMACLO(ps, as_15, bs_8); hs = VMACHI(hs, as_15, bs_8);
    p0 = VMACLO(p0, ar_15, br_8); h0 = VMACHI(h0, ar_15, br_8);
    p1 = VMACLO(p1, ai_15, bi_8); h1 = VMACHI(h1, ai_15, bi_8);
    ps = VMACLO(ps, as_16, bs_7); hs = VMACHI(hs, as_16, bs_7);
    p0 = VMACLO(p0, ar_16, br_7); h0 = VMACHI(h0, ar_16, br_7);
    p1 = VMACLO(p1, ai_16, bi_7); h1 = VMACHI(h1, ai_16, bi_7);
    zr[23] = VSUB(p0, p1);
    zi[23] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_8, bs_16); hs = VMACHI(hs, as_8, bs_16);
    p0 = VMACLO(p0, ar_8, br_16); h0 = VMACHI(h0, ar_8, br_16);
    p1 = VMACLO(p1, ai_8, bi_16); h1 = VMACHI(h1, ai_8, bi_16);
    ps = VMACLO(ps, as_9, bs_15); hs = VMACHI(hs, as_9, bs_15);
    p0 = VMACLO(p0, ar_9, br_15); h0 = VMACHI(h0, ar_9, br_15);
    p1 = VMACLO(p1, ai_9, bi_15); h1 = VMACHI(h1, ai_9, bi_15);
    ps = VMACLO(ps, as_10, bs_14); hs = VMACHI(hs, as_10, bs_14);
    p0 = VMACLO(p0, ar_10, br_14); h0 = VMACHI(h0, ar_10, br_14);
    p1 = VMACLO(p1, ai_10, bi_14); h1 = VMACHI(h1, ai_10, bi_14);
    ps = VMACLO(ps, as_11, bs_13); hs = VMACHI(hs, as_11, bs_13);
    p0 = VMACLO(p0, ar_11, br_13); h0 = VMACHI(h0, ar_11, br_13);
    p1 = VMACLO(p1, ai_11, bi_13); h1 = VMACHI(h1, ai_11, bi_13);
    ps = VMACLO(ps, as_12, bs_12); hs = VMACHI(hs, as_12, bs_12);
    p0 = VMACLO(p0, ar_12, br_12); h0 = VMACHI(h0, ar_12, br_12);
    p1 = VMACLO(p1, ai_12, bi_12); h1 = VMACHI(h1, ai_12, bi_12);
    ps = VMACLO(ps, as_13, bs_11); hs = VMACHI(hs, as_13, bs_11);
    p0 = VMACLO(p0, ar_13, br_11); h0 = VMACHI(h0, ar_13, br_11);
    p1 = VMACLO(p1, ai_13, bi_11); h1 = VMACHI(h1, ai_13, bi_11);
    ps = VMACLO(ps, as_14, bs_10); hs = VMACHI(hs, as_14, bs_10);
    p0 = VMACLO(p0, ar_14, br_10); h0 = VMACHI(h0, ar_14, br_10);
    p1 = VMACLO(p1, ai_14, bi_10); h1 = VMACHI(h1, ai_14, bi_10);
    ps = VMACLO(ps, as_15, bs_9); hs = VMACHI(hs, as_15, bs_9);
    p0 = VMACLO(p0, ar_15, br_9); h0 = VMACHI(h0, ar_15, br_9);
    p1 = VMACLO(p1, ai_15, bi_9); h1 = VMACHI(h1, ai_15, bi_9);
    ps = VMACLO(ps, as_16, bs_8); hs = VMACHI(hs, as_16, bs_8);
    p0 = VMACLO(p0, ar_16, br_8); h0 = VMACHI(h0, ar_16, br_8);
    p1 = VMACLO(p1, ai_16, bi_8); h1 = VMACHI(h1, ai_16, bi_8);
    zr[24] = VSUB(p0, p1);
    zi[24] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_9, bs_16); hs = VMACHI(hs, as_9, bs_16);
    p0 = VMACLO(p0, ar_9, br_16); h0 = VMACHI(h0, ar_9, br_16);
    p1 = VMACLO(p1, ai_9, bi_16); h1 = VMACHI(h1, ai_9, bi_16);
    ps = VMACLO(ps, as_10, bs_15); hs = VMACHI(hs, as_10, bs_15);
    p0 = VMACLO(p0, ar_10, br_15); h0 = VMACHI(h0, ar_10, br_15);
    p1 = VMACLO(p1, ai_10, bi_15); h1 = VMACHI(h1, ai_10, bi_15);
    ps = VMACLO(ps, as_11, bs_14); hs = VMACHI(hs, as_11, bs_14);
    p0 = VMACLO(p0, ar_11, br_14); h0 = VMACHI(h0, ar_11, br_14);
    p1 = VMACLO(p1, ai_11, bi_14); h1 = VMACHI(h1, ai_11, bi_14);
    ps = VMACLO(ps, as_12, bs_13); hs = VMACHI(hs, as_12, bs_13);
    p0 = VMACLO(p0, ar_12, br_13); h0 = VMACHI(h0, ar_12, br_13);
    p1 = VMACLO(p1, ai_12, bi_13); h1 = VMACHI(h1, ai_12, bi_13);
    ps = VMACLO(ps, as_13, bs_12); hs = VMACHI(hs, as_13, bs_12);
    p0 = VMACLO(p0, ar_13, br_12); h0 = VMACHI(h0, ar_13, br_12);
    p1 = VMACLO(p1, ai_13, bi_12); h1 = VMACHI(h1, ai_13, bi_12);
    ps = VMACLO(ps, as_14, bs_11); hs = VMACHI(hs, as_14, bs_11);
    p0 = VMACLO(p0, ar_14, br_11); h0 = VMACHI(h0, ar_14, br_11);
    p1 = VMACLO(p1, ai_14, bi_11); h1 = VMACHI(h1, ai_14, bi_11);
    ps = VMACLO(ps, as_15, bs_10); hs = VMACHI(hs, as_15, bs_10);
    p0 = VMACLO(p0, ar_15, br_10); h0 = VMACHI(h0, ar_15, br_10);
    p1 = VMACLO(p1, ai_15, bi_10); h1 = VMACHI(h1, ai_15, bi_10);
    ps = VMACLO(ps, as_16, bs_9); hs = VMACHI(hs, as_16, bs_9);
    p0 = VMACLO(p0, ar_16, br_9); h0 = VMACHI(h0, ar_16, br_9);
    p1 = VMACLO(p1, ai_16, bi_9); h1 = VMACHI(h1, ai_16, bi_9);
    zr[25] = VSUB(p0, p1);
    zi[25] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_10, bs_16); hs = VMACHI(hs, as_10, bs_16);
    p0 = VMACLO(p0, ar_10, br_16); h0 = VMACHI(h0, ar_10, br_16);
    p1 = VMACLO(p1, ai_10, bi_16); h1 = VMACHI(h1, ai_10, bi_16);
    ps = VMACLO(ps, as_11, bs_15); hs = VMACHI(hs, as_11, bs_15);
    p0 = VMACLO(p0, ar_11, br_15); h0 = VMACHI(h0, ar_11, br_15);
    p1 = VMACLO(p1, ai_11, bi_15); h1 = VMACHI(h1, ai_11, bi_15);
    ps = VMACLO(ps, as_12, bs_14); hs = VMACHI(hs, as_12, bs_14);
    p0 = VMACLO(p0, ar_12, br_14); h0 = VMACHI(h0, ar_12, br_14);
    p1 = VMACLO(p1, ai_12, bi_14); h1 = VMACHI(h1, ai_12, bi_14);
    ps = VMACLO(ps, as_13, bs_13); hs = VMACHI(hs, as_13, bs_13);
    p0 = VMACLO(p0, ar_13, br_13); h0 = VMACHI(h0, ar_13, br_13);
    p1 = VMACLO(p1, ai_13, bi_13); h1 = VMACHI(h1, ai_13, bi_13);
    ps = VMACLO(ps, as_14, bs_12); hs = VMACHI(hs, as_14, bs_12);
    p0 = VMACLO(p0, ar_14, br_12); h0 = VMACHI(h0, ar_14, br_12);
    p1 = VMACLO(p1, ai_14, bi_12); h1 = VMACHI(h1, ai_14, bi_12);
    ps = VMACLO(ps, as_15, bs_11); hs = VMACHI(hs, as_15, bs_11);
    p0 = VMACLO(p0, ar_15, br_11); h0 = VMACHI(h0, ar_15, br_11);
    p1 = VMACLO(p1, ai_15, bi_11); h1 = VMACHI(h1, ai_15, bi_11);
    ps = VMACLO(ps, as_16, bs_10); hs = VMACHI(hs, as_16, bs_10);
    p0 = VMACLO(p0, ar_16, br_10); h0 = VMACHI(h0, ar_16, br_10);
    p1 = VMACLO(p1, ai_16, bi_10); h1 = VMACHI(h1, ai_16, bi_10);
    zr[26] = VSUB(p0, p1);
    zi[26] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_11, bs_16); hs = VMACHI(hs, as_11, bs_16);
    p0 = VMACLO(p0, ar_11, br_16); h0 = VMACHI(h0, ar_11, br_16);
    p1 = VMACLO(p1, ai_11, bi_16); h1 = VMACHI(h1, ai_11, bi_16);
    ps = VMACLO(ps, as_12, bs_15); hs = VMACHI(hs, as_12, bs_15);
    p0 = VMACLO(p0, ar_12, br_15); h0 = VMACHI(h0, ar_12, br_15);
    p1 = VMACLO(p1, ai_12, bi_15); h1 = VMACHI(h1, ai_12, bi_15);
    ps = VMACLO(ps, as_13, bs_14); hs = VMACHI(hs, as_13, bs_14);
    p0 = VMACLO(p0, ar_13, br_14); h0 = VMACHI(h0, ar_13, br_14);
    p1 = VMACLO(p1, ai_13, bi_14); h1 = VMACHI(h1, ai_13, bi_14);
    ps = VMACLO(ps, as_14, bs_13); hs = VMACHI(hs, as_14, bs_13);
    p0 = VMACLO(p0, ar_14, br_13); h0 = VMACHI(h0, ar_14, br_13);
    p1 = VMACLO(p1, ai_14, bi_13); h1 = VMACHI(h1, ai_14, bi_13);
    ps = VMACLO(ps, as_15, bs_12); hs = VMACHI(hs, as_15, bs_12);
    p0 = VMACLO(p0, ar_15, br_12); h0 = VMACHI(h0, ar_15, br_12);
    p1 = VMACLO(p1, ai_15, bi_12); h1 = VMACHI(h1, ai_15, bi_12);
    ps = VMACLO(ps, as_16, bs_11); hs = VMACHI(hs, as_16, bs_11);
    p0 = VMACLO(p0, ar_16, br_11); h0 = VMACHI(h0, ar_16, br_11);
    p1 = VMACLO(p1, ai_16, bi_11); h1 = VMACHI(h1, ai_16, bi_11);
    zr[27] = VSUB(p0, p1);
    zi[27] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_12, bs_16); hs = VMACHI(hs, as_12, bs_16);
    p0 = VMACLO(p0, ar_12, br_16); h0 = VMACHI(h0, ar_12, br_16);
    p1 = VMACLO(p1, ai_12, bi_16); h1 = VMACHI(h1, ai_12, bi_16);
    ps = VMACLO(ps, as_13, bs_15); hs = VMACHI(hs, as_13, bs_15);
    p0 = VMACLO(p0, ar_13, br_15); h0 = VMACHI(h0, ar_13, br_15);
    p1 = VMACLO(p1, ai_13, bi_15); h1 = VMACHI(h1, ai_13, bi_15);
    ps = VMACLO(ps, as_14, bs_14); hs = VMACHI(hs, as_14, bs_14);
    p0 = VMACLO(p0, ar_14, br_14); h0 = VMACHI(h0, ar_14, br_14);
    p1 = VMACLO(p1, ai_14, bi_14); h1 = VMACHI(h1, ai_14, bi_14);
    ps = VMACLO(ps, as_15, bs_13); hs = VMACHI(hs, as_15, bs_13);
    p0 = VMACLO(p0, ar_15, br_13); h0 = VMACHI(h0, ar_15, br_13);
    p1 = VMACLO(p1, ai_15, bi_13); h1 = VMACHI(h1, ai_15, bi_13);
    ps = VMACLO(ps, as_16, bs_12); hs = VMACHI(hs, as_16, bs_12);
    p0 = VMACLO(p0, ar_16, br_12); h0 = VMACHI(h0, ar_16, br_12);
    p1 = VMACLO(p1, ai_16, bi_12); h1 = VMACHI(h1, ai_16, bi_12);
    zr[28] = VSUB(p0, p1);
    zi[28] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_13, bs_16); hs = VMACHI(hs, as_13, bs_16);
    p0 = VMACLO(p0, ar_13, br_16); h0 = VMACHI(h0, ar_13, br_16);
    p1 = VMACLO(p1, ai_13, bi_16); h1 = VMACHI(h1, ai_13, bi_16);
    ps = VMACLO(ps, as_14, bs_15); hs = VMACHI(hs, as_14, bs_15);
    p0 = VMACLO(p0, ar_14, br_15); h0 = VMACHI(h0, ar_14, br_15);
    p1 = VMACLO(p1, ai_14, bi_15); h1 = VMACHI(h1, ai_14, bi_15);
    ps = VMACLO(ps, as_15, bs_14); hs = VMACHI(hs, as_15, bs_14);
    p0 = VMACLO(p0, ar_15, br_14); h0 = VMACHI(h0, ar_15, br_14);
    p1 = VMACLO(p1, ai_15, bi_14); h1 = VMACHI(h1, ai_15, bi_14);
    ps = VMACLO(ps, as_16, bs_13); hs = VMACHI(hs, as_16, bs_13);
    p0 = VMACLO(p0, ar_16, br_13); h0 = VMACHI(h0, ar_16, br_13);
    p1 = VMACLO(p1, ai_16, bi_13); h1 = VMACHI(h1, ai_16, bi_13);
    zr[29] = VSUB(p0, p1);
    zi[29] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_14, bs_16); hs = VMACHI(hs, as_14, bs_16);
    p0 = VMACLO(p0, ar_14, br_16); h0 = VMACHI(h0, ar_14, br_16);
    p1 = VMACLO(p1, ai_14, bi_16); h1 = VMACHI(h1, ai_14, bi_16);
    ps = VMACLO(ps, as_15, bs_15); hs = VMACHI(hs, as_15, bs_15);
    p0 = VMACLO(p0, ar_15, br_15); h0 = VMACHI(h0, ar_15, br_15);
    p1 = VMACLO(p1, ai_15, bi_15); h1 = VMACHI(h1, ai_15, bi_15);
    ps = VMACLO(ps, as_16, bs_14); hs = VMACHI(hs, as_16, bs_14);
    p0 = VMACLO(p0, ar_16, br_14); h0 = VMACHI(h0, ar_16, br_14);
    p1 = VMACLO(p1, ai_16, bi_14); h1 = VMACHI(h1, ai_16, bi_14);
    zr[30] = VSUB(p0, p1);
    zi[30] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_15, bs_16); hs = VMACHI(hs, as_15, bs_16);
    p0 = VMACLO(p0, ar_15, br_16); h0 = VMACHI(h0, ar_15, br_16);
    p1 = VMACLO(p1, ai_15, bi_16); h1 = VMACHI(h1, ai_15, bi_16);
    ps = VMACLO(ps, as_16, bs_15); hs = VMACHI(hs, as_16, bs_15);
    p0 = VMACLO(p0, ar_16, br_15); h0 = VMACHI(h0, ar_16, br_15);
    p1 = VMACLO(p1, ai_16, bi_15); h1 = VMACHI(h1, ai_16, bi_15);
    zr[31] = VSUB(p0, p1);
    zi[31] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_16, bs_16); hs = VMACHI(hs, as_16, bs_16);
    p0 = VMACLO(p0, ar_16, br_16); h0 = VMACHI(h0, ar_16, br_16);
    p1 = VMACLO(p1, ai_16, bi_16); h1 = VMACHI(h1, ai_16, bi_16);
    zr[32] = VSUB(p0, p1);
    zi[32] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    zr[33] = VSUB(p0, p1);
    zi[33] = VSUB(VSUB(ps, p0), p1);
    zr[34] = VZERO;
    zi[34] = VZERO;

    fp8_rdcsgn(&r->re, zr);
    /* ad+bc is nonnegative; its columns still need signed carries. */
    fp8_rdc(&r->im, zi);
}

void
fp2_mul_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b)
{
    fp2_mullazy_8x1x1w(r, a, b);
    /* AB<=24: the imaginary sum reduces below 3p. */
    fp_condsub_8x1w(&r->im, &r->im, P51_X2);
}

void
fp2_sqr_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
    fp8_t sum, diff, twice_re;
    mp_add8x1w(&sum, &a->re, &a->im);
    mp_subadd8x1w(&diff, &a->re, &a->im, P51_X8);
    mp_add8x1w(&twice_re, &a->re, &a->re);
    fpmul_lazy_8x1w(&r->im, &twice_re, &a->im);
    fpmul_lazy_8x1w(&r->re, &sum, &diff);
    fp_condsub_8x1w(&r->re, &r->re, P51_X4);
    fp_condsub_8x1w(&r->im, &r->im, P51_X4);
    fp_condsub_8x1w(&r->re, &r->re, P51_X2);
    fp_condsub_8x1w(&r->im, &r->im, P51_X2);
}

void
fp2_sqr4p_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
    fp8_t sum, diff, twice_re;
    mp_add8x1w(&sum, &a->re, &a->im);
    mp_subadd8x1w(&diff, &a->re, &a->im, P51_X4);
    mp_add8x1w(&twice_re, &a->re, &a->re);
    fpmul_lazy_8x1w(&r->im, &twice_re, &a->im);
    fpmul_lazy_8x1w(&r->re, &sum, &diff);
    fp_condsub_8x1w(&r->re, &r->re, P51_X2);
    fp_condsub_8x1w(&r->im, &r->im, P51_X2);
}

void
fp2_sqr2p_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
    fp8_t sum, diff, twice_re;
    mp_add8x1w(&sum, &a->re, &a->im);
    mp_subadd8x1w(&diff, &a->re, &a->im, P51_X2);
    mp_add8x1w(&twice_re, &a->re, &a->re);
    fpmul_lazy_8x1w(&r->im, &twice_re, &a->im);
    fpmul_lazy_8x1w(&r->re, &sum, &diff);
}

void
fp2_add_4x2x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    mp_add8x1w(r, a, b);
    fp_condsub_8x1w(r, r, P51_X2);
}

void
fp2_sub_4x2x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    mp_subadd8x1w(r, a, b, P51_X2);
    fp_condsub_8x1w(r, r, P51_X2);
}

void
fp2_mullazy_4x2x1w(fp8_t *r, const fp8_t *x, const fp8_t *y)
{
    /* x=a+bi, y=c+di: xy=(ac-bd)+(ad+bc)i.
     * Within each lane pair (low to high): x=(a,b), y=(c,d).
     * aa=(a,a), bb=(b,b), dc=(d,c); t0 stores (ac,ad),
     * t1 stores (bd,bc). Finish each product before combining the columns.
     * h0/h1 retain IFMA high halves until the next radix-51 column. */

    fp8_t aa, bb, dc;
    __m512i p0, p1, h0, h1, diff, sum;
    __m512i z0, z1, z2, z3, z4;
    __m512i z5, z6, z7, z8, z9;
    __m512i z10, z11, z12, z13, z14;
    __m512i z15, z16, z17, z18, z19;
    __m512i z20, z21, z22, z23, z24;
    __m512i z25, z26, z27, z28, z29;
    __m512i z30, z31, z32, z33, z34;

    /* Broadcast a and b, then swap (c,d) to (d,c). */
    aa.limb[0] = VSHUF(x->limb[0], 0x44);  aa.limb[1] = VSHUF(x->limb[1], 0x44);
    aa.limb[2] = VSHUF(x->limb[2], 0x44);  aa.limb[3] = VSHUF(x->limb[3], 0x44);
    aa.limb[4] = VSHUF(x->limb[4], 0x44);  aa.limb[5] = VSHUF(x->limb[5], 0x44);
    aa.limb[6] = VSHUF(x->limb[6], 0x44);  aa.limb[7] = VSHUF(x->limb[7], 0x44);
    aa.limb[8] = VSHUF(x->limb[8], 0x44);  aa.limb[9] = VSHUF(x->limb[9], 0x44);
    aa.limb[10] = VSHUF(x->limb[10], 0x44);  aa.limb[11] = VSHUF(x->limb[11], 0x44);
    aa.limb[12] = VSHUF(x->limb[12], 0x44);  aa.limb[13] = VSHUF(x->limb[13], 0x44);
    aa.limb[14] = VSHUF(x->limb[14], 0x44);  aa.limb[15] = VSHUF(x->limb[15], 0x44);
    aa.limb[16] = VSHUF(x->limb[16], 0x44);

    bb.limb[0] = VSHUF(x->limb[0], 0xEE);  bb.limb[1] = VSHUF(x->limb[1], 0xEE);
    bb.limb[2] = VSHUF(x->limb[2], 0xEE);  bb.limb[3] = VSHUF(x->limb[3], 0xEE);
    bb.limb[4] = VSHUF(x->limb[4], 0xEE);  bb.limb[5] = VSHUF(x->limb[5], 0xEE);
    bb.limb[6] = VSHUF(x->limb[6], 0xEE);  bb.limb[7] = VSHUF(x->limb[7], 0xEE);
    bb.limb[8] = VSHUF(x->limb[8], 0xEE);  bb.limb[9] = VSHUF(x->limb[9], 0xEE);
    bb.limb[10] = VSHUF(x->limb[10], 0xEE);  bb.limb[11] = VSHUF(x->limb[11], 0xEE);
    bb.limb[12] = VSHUF(x->limb[12], 0xEE);  bb.limb[13] = VSHUF(x->limb[13], 0xEE);
    bb.limb[14] = VSHUF(x->limb[14], 0xEE);  bb.limb[15] = VSHUF(x->limb[15], 0xEE);
    bb.limb[16] = VSHUF(x->limb[16], 0xEE);

    dc.limb[0] = VSHUF(y->limb[0], 0x4E);  dc.limb[1] = VSHUF(y->limb[1], 0x4E);
    dc.limb[2] = VSHUF(y->limb[2], 0x4E);  dc.limb[3] = VSHUF(y->limb[3], 0x4E);
    dc.limb[4] = VSHUF(y->limb[4], 0x4E);  dc.limb[5] = VSHUF(y->limb[5], 0x4E);
    dc.limb[6] = VSHUF(y->limb[6], 0x4E);  dc.limb[7] = VSHUF(y->limb[7], 0x4E);
    dc.limb[8] = VSHUF(y->limb[8], 0x4E);  dc.limb[9] = VSHUF(y->limb[9], 0x4E);
    dc.limb[10] = VSHUF(y->limb[10], 0x4E);  dc.limb[11] = VSHUF(y->limb[11], 0x4E);
    dc.limb[12] = VSHUF(y->limb[12], 0x4E);  dc.limb[13] = VSHUF(y->limb[13], 0x4E);
    dc.limb[14] = VSHUF(y->limb[14], 0x4E);  dc.limb[15] = VSHUF(y->limb[15], 0x4E);
    dc.limb[16] = VSHUF(y->limb[16], 0x4E);

    const __m512i a0 = aa.limb[0], a1 = aa.limb[1], a2 = aa.limb[2];
    const __m512i a3 = aa.limb[3], a4 = aa.limb[4], a5 = aa.limb[5];
    const __m512i a6 = aa.limb[6], a7 = aa.limb[7], a8 = aa.limb[8];
    const __m512i a9 = aa.limb[9], a10 = aa.limb[10], a11 = aa.limb[11];
    const __m512i a12 = aa.limb[12], a13 = aa.limb[13], a14 = aa.limb[14];
    const __m512i a15 = aa.limb[15], a16 = aa.limb[16];
    const __m512i b0 = bb.limb[0], b1 = bb.limb[1], b2 = bb.limb[2];
    const __m512i b3 = bb.limb[3], b4 = bb.limb[4], b5 = bb.limb[5];
    const __m512i b6 = bb.limb[6], b7 = bb.limb[7], b8 = bb.limb[8];
    const __m512i b9 = bb.limb[9], b10 = bb.limb[10], b11 = bb.limb[11];
    const __m512i b12 = bb.limb[12], b13 = bb.limb[13], b14 = bb.limb[14];
    const __m512i b15 = bb.limb[15], b16 = bb.limb[16];
    const __m512i cd0 = y->limb[0], cd1 = y->limb[1], cd2 = y->limb[2];
    const __m512i cd3 = y->limb[3], cd4 = y->limb[4], cd5 = y->limb[5];
    const __m512i cd6 = y->limb[6], cd7 = y->limb[7], cd8 = y->limb[8];
    const __m512i cd9 = y->limb[9], cd10 = y->limb[10], cd11 = y->limb[11];
    const __m512i cd12 = y->limb[12], cd13 = y->limb[13], cd14 = y->limb[14];
    const __m512i cd15 = y->limb[15], cd16 = y->limb[16];
    const __m512i dc0 = dc.limb[0], dc1 = dc.limb[1], dc2 = dc.limb[2];
    const __m512i dc3 = dc.limb[3], dc4 = dc.limb[4], dc5 = dc.limb[5];
    const __m512i dc6 = dc.limb[6], dc7 = dc.limb[7], dc8 = dc.limb[8];
    const __m512i dc9 = dc.limb[9], dc10 = dc.limb[10], dc11 = dc.limb[11];
    const __m512i dc12 = dc.limb[12], dc13 = dc.limb[13], dc14 = dc.limb[14];
    const __m512i dc15 = dc.limb[15], dc16 = dc.limb[16];

    __m512i t0[34], t1[34];
    p0 = VZERO; h0 = VZERO;
    p0 = VMACLO(p0, a0, cd0); h0 = VMACHI(h0, a0, cd0);
    t0[0] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a0, cd1); h0 = VMACHI(h0, a0, cd1);
    p0 = VMACLO(p0, a1, cd0); h0 = VMACHI(h0, a1, cd0);
    t0[1] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a0, cd2); h0 = VMACHI(h0, a0, cd2);
    p0 = VMACLO(p0, a1, cd1); h0 = VMACHI(h0, a1, cd1);
    p0 = VMACLO(p0, a2, cd0); h0 = VMACHI(h0, a2, cd0);
    t0[2] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a0, cd3); h0 = VMACHI(h0, a0, cd3);
    p0 = VMACLO(p0, a1, cd2); h0 = VMACHI(h0, a1, cd2);
    p0 = VMACLO(p0, a2, cd1); h0 = VMACHI(h0, a2, cd1);
    p0 = VMACLO(p0, a3, cd0); h0 = VMACHI(h0, a3, cd0);
    t0[3] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a0, cd4); h0 = VMACHI(h0, a0, cd4);
    p0 = VMACLO(p0, a1, cd3); h0 = VMACHI(h0, a1, cd3);
    p0 = VMACLO(p0, a2, cd2); h0 = VMACHI(h0, a2, cd2);
    p0 = VMACLO(p0, a3, cd1); h0 = VMACHI(h0, a3, cd1);
    p0 = VMACLO(p0, a4, cd0); h0 = VMACHI(h0, a4, cd0);
    t0[4] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a0, cd5); h0 = VMACHI(h0, a0, cd5);
    p0 = VMACLO(p0, a1, cd4); h0 = VMACHI(h0, a1, cd4);
    p0 = VMACLO(p0, a2, cd3); h0 = VMACHI(h0, a2, cd3);
    p0 = VMACLO(p0, a3, cd2); h0 = VMACHI(h0, a3, cd2);
    p0 = VMACLO(p0, a4, cd1); h0 = VMACHI(h0, a4, cd1);
    p0 = VMACLO(p0, a5, cd0); h0 = VMACHI(h0, a5, cd0);
    t0[5] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a0, cd6); h0 = VMACHI(h0, a0, cd6);
    p0 = VMACLO(p0, a1, cd5); h0 = VMACHI(h0, a1, cd5);
    p0 = VMACLO(p0, a2, cd4); h0 = VMACHI(h0, a2, cd4);
    p0 = VMACLO(p0, a3, cd3); h0 = VMACHI(h0, a3, cd3);
    p0 = VMACLO(p0, a4, cd2); h0 = VMACHI(h0, a4, cd2);
    p0 = VMACLO(p0, a5, cd1); h0 = VMACHI(h0, a5, cd1);
    p0 = VMACLO(p0, a6, cd0); h0 = VMACHI(h0, a6, cd0);
    t0[6] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a0, cd7); h0 = VMACHI(h0, a0, cd7);
    p0 = VMACLO(p0, a1, cd6); h0 = VMACHI(h0, a1, cd6);
    p0 = VMACLO(p0, a2, cd5); h0 = VMACHI(h0, a2, cd5);
    p0 = VMACLO(p0, a3, cd4); h0 = VMACHI(h0, a3, cd4);
    p0 = VMACLO(p0, a4, cd3); h0 = VMACHI(h0, a4, cd3);
    p0 = VMACLO(p0, a5, cd2); h0 = VMACHI(h0, a5, cd2);
    p0 = VMACLO(p0, a6, cd1); h0 = VMACHI(h0, a6, cd1);
    p0 = VMACLO(p0, a7, cd0); h0 = VMACHI(h0, a7, cd0);
    t0[7] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a0, cd8); h0 = VMACHI(h0, a0, cd8);
    p0 = VMACLO(p0, a1, cd7); h0 = VMACHI(h0, a1, cd7);
    p0 = VMACLO(p0, a2, cd6); h0 = VMACHI(h0, a2, cd6);
    p0 = VMACLO(p0, a3, cd5); h0 = VMACHI(h0, a3, cd5);
    p0 = VMACLO(p0, a4, cd4); h0 = VMACHI(h0, a4, cd4);
    p0 = VMACLO(p0, a5, cd3); h0 = VMACHI(h0, a5, cd3);
    p0 = VMACLO(p0, a6, cd2); h0 = VMACHI(h0, a6, cd2);
    p0 = VMACLO(p0, a7, cd1); h0 = VMACHI(h0, a7, cd1);
    p0 = VMACLO(p0, a8, cd0); h0 = VMACHI(h0, a8, cd0);
    t0[8] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a0, cd9); h0 = VMACHI(h0, a0, cd9);
    p0 = VMACLO(p0, a1, cd8); h0 = VMACHI(h0, a1, cd8);
    p0 = VMACLO(p0, a2, cd7); h0 = VMACHI(h0, a2, cd7);
    p0 = VMACLO(p0, a3, cd6); h0 = VMACHI(h0, a3, cd6);
    p0 = VMACLO(p0, a4, cd5); h0 = VMACHI(h0, a4, cd5);
    p0 = VMACLO(p0, a5, cd4); h0 = VMACHI(h0, a5, cd4);
    p0 = VMACLO(p0, a6, cd3); h0 = VMACHI(h0, a6, cd3);
    p0 = VMACLO(p0, a7, cd2); h0 = VMACHI(h0, a7, cd2);
    p0 = VMACLO(p0, a8, cd1); h0 = VMACHI(h0, a8, cd1);
    p0 = VMACLO(p0, a9, cd0); h0 = VMACHI(h0, a9, cd0);
    t0[9] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a0, cd10); h0 = VMACHI(h0, a0, cd10);
    p0 = VMACLO(p0, a1, cd9); h0 = VMACHI(h0, a1, cd9);
    p0 = VMACLO(p0, a2, cd8); h0 = VMACHI(h0, a2, cd8);
    p0 = VMACLO(p0, a3, cd7); h0 = VMACHI(h0, a3, cd7);
    p0 = VMACLO(p0, a4, cd6); h0 = VMACHI(h0, a4, cd6);
    p0 = VMACLO(p0, a5, cd5); h0 = VMACHI(h0, a5, cd5);
    p0 = VMACLO(p0, a6, cd4); h0 = VMACHI(h0, a6, cd4);
    p0 = VMACLO(p0, a7, cd3); h0 = VMACHI(h0, a7, cd3);
    p0 = VMACLO(p0, a8, cd2); h0 = VMACHI(h0, a8, cd2);
    p0 = VMACLO(p0, a9, cd1); h0 = VMACHI(h0, a9, cd1);
    p0 = VMACLO(p0, a10, cd0); h0 = VMACHI(h0, a10, cd0);
    t0[10] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a0, cd11); h0 = VMACHI(h0, a0, cd11);
    p0 = VMACLO(p0, a1, cd10); h0 = VMACHI(h0, a1, cd10);
    p0 = VMACLO(p0, a2, cd9); h0 = VMACHI(h0, a2, cd9);
    p0 = VMACLO(p0, a3, cd8); h0 = VMACHI(h0, a3, cd8);
    p0 = VMACLO(p0, a4, cd7); h0 = VMACHI(h0, a4, cd7);
    p0 = VMACLO(p0, a5, cd6); h0 = VMACHI(h0, a5, cd6);
    p0 = VMACLO(p0, a6, cd5); h0 = VMACHI(h0, a6, cd5);
    p0 = VMACLO(p0, a7, cd4); h0 = VMACHI(h0, a7, cd4);
    p0 = VMACLO(p0, a8, cd3); h0 = VMACHI(h0, a8, cd3);
    p0 = VMACLO(p0, a9, cd2); h0 = VMACHI(h0, a9, cd2);
    p0 = VMACLO(p0, a10, cd1); h0 = VMACHI(h0, a10, cd1);
    p0 = VMACLO(p0, a11, cd0); h0 = VMACHI(h0, a11, cd0);
    t0[11] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a0, cd12); h0 = VMACHI(h0, a0, cd12);
    p0 = VMACLO(p0, a1, cd11); h0 = VMACHI(h0, a1, cd11);
    p0 = VMACLO(p0, a2, cd10); h0 = VMACHI(h0, a2, cd10);
    p0 = VMACLO(p0, a3, cd9); h0 = VMACHI(h0, a3, cd9);
    p0 = VMACLO(p0, a4, cd8); h0 = VMACHI(h0, a4, cd8);
    p0 = VMACLO(p0, a5, cd7); h0 = VMACHI(h0, a5, cd7);
    p0 = VMACLO(p0, a6, cd6); h0 = VMACHI(h0, a6, cd6);
    p0 = VMACLO(p0, a7, cd5); h0 = VMACHI(h0, a7, cd5);
    p0 = VMACLO(p0, a8, cd4); h0 = VMACHI(h0, a8, cd4);
    p0 = VMACLO(p0, a9, cd3); h0 = VMACHI(h0, a9, cd3);
    p0 = VMACLO(p0, a10, cd2); h0 = VMACHI(h0, a10, cd2);
    p0 = VMACLO(p0, a11, cd1); h0 = VMACHI(h0, a11, cd1);
    p0 = VMACLO(p0, a12, cd0); h0 = VMACHI(h0, a12, cd0);
    t0[12] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a0, cd13); h0 = VMACHI(h0, a0, cd13);
    p0 = VMACLO(p0, a1, cd12); h0 = VMACHI(h0, a1, cd12);
    p0 = VMACLO(p0, a2, cd11); h0 = VMACHI(h0, a2, cd11);
    p0 = VMACLO(p0, a3, cd10); h0 = VMACHI(h0, a3, cd10);
    p0 = VMACLO(p0, a4, cd9); h0 = VMACHI(h0, a4, cd9);
    p0 = VMACLO(p0, a5, cd8); h0 = VMACHI(h0, a5, cd8);
    p0 = VMACLO(p0, a6, cd7); h0 = VMACHI(h0, a6, cd7);
    p0 = VMACLO(p0, a7, cd6); h0 = VMACHI(h0, a7, cd6);
    p0 = VMACLO(p0, a8, cd5); h0 = VMACHI(h0, a8, cd5);
    p0 = VMACLO(p0, a9, cd4); h0 = VMACHI(h0, a9, cd4);
    p0 = VMACLO(p0, a10, cd3); h0 = VMACHI(h0, a10, cd3);
    p0 = VMACLO(p0, a11, cd2); h0 = VMACHI(h0, a11, cd2);
    p0 = VMACLO(p0, a12, cd1); h0 = VMACHI(h0, a12, cd1);
    p0 = VMACLO(p0, a13, cd0); h0 = VMACHI(h0, a13, cd0);
    t0[13] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a0, cd14); h0 = VMACHI(h0, a0, cd14);
    p0 = VMACLO(p0, a1, cd13); h0 = VMACHI(h0, a1, cd13);
    p0 = VMACLO(p0, a2, cd12); h0 = VMACHI(h0, a2, cd12);
    p0 = VMACLO(p0, a3, cd11); h0 = VMACHI(h0, a3, cd11);
    p0 = VMACLO(p0, a4, cd10); h0 = VMACHI(h0, a4, cd10);
    p0 = VMACLO(p0, a5, cd9); h0 = VMACHI(h0, a5, cd9);
    p0 = VMACLO(p0, a6, cd8); h0 = VMACHI(h0, a6, cd8);
    p0 = VMACLO(p0, a7, cd7); h0 = VMACHI(h0, a7, cd7);
    p0 = VMACLO(p0, a8, cd6); h0 = VMACHI(h0, a8, cd6);
    p0 = VMACLO(p0, a9, cd5); h0 = VMACHI(h0, a9, cd5);
    p0 = VMACLO(p0, a10, cd4); h0 = VMACHI(h0, a10, cd4);
    p0 = VMACLO(p0, a11, cd3); h0 = VMACHI(h0, a11, cd3);
    p0 = VMACLO(p0, a12, cd2); h0 = VMACHI(h0, a12, cd2);
    p0 = VMACLO(p0, a13, cd1); h0 = VMACHI(h0, a13, cd1);
    p0 = VMACLO(p0, a14, cd0); h0 = VMACHI(h0, a14, cd0);
    t0[14] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a0, cd15); h0 = VMACHI(h0, a0, cd15);
    p0 = VMACLO(p0, a1, cd14); h0 = VMACHI(h0, a1, cd14);
    p0 = VMACLO(p0, a2, cd13); h0 = VMACHI(h0, a2, cd13);
    p0 = VMACLO(p0, a3, cd12); h0 = VMACHI(h0, a3, cd12);
    p0 = VMACLO(p0, a4, cd11); h0 = VMACHI(h0, a4, cd11);
    p0 = VMACLO(p0, a5, cd10); h0 = VMACHI(h0, a5, cd10);
    p0 = VMACLO(p0, a6, cd9); h0 = VMACHI(h0, a6, cd9);
    p0 = VMACLO(p0, a7, cd8); h0 = VMACHI(h0, a7, cd8);
    p0 = VMACLO(p0, a8, cd7); h0 = VMACHI(h0, a8, cd7);
    p0 = VMACLO(p0, a9, cd6); h0 = VMACHI(h0, a9, cd6);
    p0 = VMACLO(p0, a10, cd5); h0 = VMACHI(h0, a10, cd5);
    p0 = VMACLO(p0, a11, cd4); h0 = VMACHI(h0, a11, cd4);
    p0 = VMACLO(p0, a12, cd3); h0 = VMACHI(h0, a12, cd3);
    p0 = VMACLO(p0, a13, cd2); h0 = VMACHI(h0, a13, cd2);
    p0 = VMACLO(p0, a14, cd1); h0 = VMACHI(h0, a14, cd1);
    p0 = VMACLO(p0, a15, cd0); h0 = VMACHI(h0, a15, cd0);
    t0[15] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a0, cd16); h0 = VMACHI(h0, a0, cd16);
    p0 = VMACLO(p0, a1, cd15); h0 = VMACHI(h0, a1, cd15);
    p0 = VMACLO(p0, a2, cd14); h0 = VMACHI(h0, a2, cd14);
    p0 = VMACLO(p0, a3, cd13); h0 = VMACHI(h0, a3, cd13);
    p0 = VMACLO(p0, a4, cd12); h0 = VMACHI(h0, a4, cd12);
    p0 = VMACLO(p0, a5, cd11); h0 = VMACHI(h0, a5, cd11);
    p0 = VMACLO(p0, a6, cd10); h0 = VMACHI(h0, a6, cd10);
    p0 = VMACLO(p0, a7, cd9); h0 = VMACHI(h0, a7, cd9);
    p0 = VMACLO(p0, a8, cd8); h0 = VMACHI(h0, a8, cd8);
    p0 = VMACLO(p0, a9, cd7); h0 = VMACHI(h0, a9, cd7);
    p0 = VMACLO(p0, a10, cd6); h0 = VMACHI(h0, a10, cd6);
    p0 = VMACLO(p0, a11, cd5); h0 = VMACHI(h0, a11, cd5);
    p0 = VMACLO(p0, a12, cd4); h0 = VMACHI(h0, a12, cd4);
    p0 = VMACLO(p0, a13, cd3); h0 = VMACHI(h0, a13, cd3);
    p0 = VMACLO(p0, a14, cd2); h0 = VMACHI(h0, a14, cd2);
    p0 = VMACLO(p0, a15, cd1); h0 = VMACHI(h0, a15, cd1);
    p0 = VMACLO(p0, a16, cd0); h0 = VMACHI(h0, a16, cd0);
    t0[16] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a1, cd16); h0 = VMACHI(h0, a1, cd16);
    p0 = VMACLO(p0, a2, cd15); h0 = VMACHI(h0, a2, cd15);
    p0 = VMACLO(p0, a3, cd14); h0 = VMACHI(h0, a3, cd14);
    p0 = VMACLO(p0, a4, cd13); h0 = VMACHI(h0, a4, cd13);
    p0 = VMACLO(p0, a5, cd12); h0 = VMACHI(h0, a5, cd12);
    p0 = VMACLO(p0, a6, cd11); h0 = VMACHI(h0, a6, cd11);
    p0 = VMACLO(p0, a7, cd10); h0 = VMACHI(h0, a7, cd10);
    p0 = VMACLO(p0, a8, cd9); h0 = VMACHI(h0, a8, cd9);
    p0 = VMACLO(p0, a9, cd8); h0 = VMACHI(h0, a9, cd8);
    p0 = VMACLO(p0, a10, cd7); h0 = VMACHI(h0, a10, cd7);
    p0 = VMACLO(p0, a11, cd6); h0 = VMACHI(h0, a11, cd6);
    p0 = VMACLO(p0, a12, cd5); h0 = VMACHI(h0, a12, cd5);
    p0 = VMACLO(p0, a13, cd4); h0 = VMACHI(h0, a13, cd4);
    p0 = VMACLO(p0, a14, cd3); h0 = VMACHI(h0, a14, cd3);
    p0 = VMACLO(p0, a15, cd2); h0 = VMACHI(h0, a15, cd2);
    p0 = VMACLO(p0, a16, cd1); h0 = VMACHI(h0, a16, cd1);
    t0[17] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a2, cd16); h0 = VMACHI(h0, a2, cd16);
    p0 = VMACLO(p0, a3, cd15); h0 = VMACHI(h0, a3, cd15);
    p0 = VMACLO(p0, a4, cd14); h0 = VMACHI(h0, a4, cd14);
    p0 = VMACLO(p0, a5, cd13); h0 = VMACHI(h0, a5, cd13);
    p0 = VMACLO(p0, a6, cd12); h0 = VMACHI(h0, a6, cd12);
    p0 = VMACLO(p0, a7, cd11); h0 = VMACHI(h0, a7, cd11);
    p0 = VMACLO(p0, a8, cd10); h0 = VMACHI(h0, a8, cd10);
    p0 = VMACLO(p0, a9, cd9); h0 = VMACHI(h0, a9, cd9);
    p0 = VMACLO(p0, a10, cd8); h0 = VMACHI(h0, a10, cd8);
    p0 = VMACLO(p0, a11, cd7); h0 = VMACHI(h0, a11, cd7);
    p0 = VMACLO(p0, a12, cd6); h0 = VMACHI(h0, a12, cd6);
    p0 = VMACLO(p0, a13, cd5); h0 = VMACHI(h0, a13, cd5);
    p0 = VMACLO(p0, a14, cd4); h0 = VMACHI(h0, a14, cd4);
    p0 = VMACLO(p0, a15, cd3); h0 = VMACHI(h0, a15, cd3);
    p0 = VMACLO(p0, a16, cd2); h0 = VMACHI(h0, a16, cd2);
    t0[18] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a3, cd16); h0 = VMACHI(h0, a3, cd16);
    p0 = VMACLO(p0, a4, cd15); h0 = VMACHI(h0, a4, cd15);
    p0 = VMACLO(p0, a5, cd14); h0 = VMACHI(h0, a5, cd14);
    p0 = VMACLO(p0, a6, cd13); h0 = VMACHI(h0, a6, cd13);
    p0 = VMACLO(p0, a7, cd12); h0 = VMACHI(h0, a7, cd12);
    p0 = VMACLO(p0, a8, cd11); h0 = VMACHI(h0, a8, cd11);
    p0 = VMACLO(p0, a9, cd10); h0 = VMACHI(h0, a9, cd10);
    p0 = VMACLO(p0, a10, cd9); h0 = VMACHI(h0, a10, cd9);
    p0 = VMACLO(p0, a11, cd8); h0 = VMACHI(h0, a11, cd8);
    p0 = VMACLO(p0, a12, cd7); h0 = VMACHI(h0, a12, cd7);
    p0 = VMACLO(p0, a13, cd6); h0 = VMACHI(h0, a13, cd6);
    p0 = VMACLO(p0, a14, cd5); h0 = VMACHI(h0, a14, cd5);
    p0 = VMACLO(p0, a15, cd4); h0 = VMACHI(h0, a15, cd4);
    p0 = VMACLO(p0, a16, cd3); h0 = VMACHI(h0, a16, cd3);
    t0[19] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a4, cd16); h0 = VMACHI(h0, a4, cd16);
    p0 = VMACLO(p0, a5, cd15); h0 = VMACHI(h0, a5, cd15);
    p0 = VMACLO(p0, a6, cd14); h0 = VMACHI(h0, a6, cd14);
    p0 = VMACLO(p0, a7, cd13); h0 = VMACHI(h0, a7, cd13);
    p0 = VMACLO(p0, a8, cd12); h0 = VMACHI(h0, a8, cd12);
    p0 = VMACLO(p0, a9, cd11); h0 = VMACHI(h0, a9, cd11);
    p0 = VMACLO(p0, a10, cd10); h0 = VMACHI(h0, a10, cd10);
    p0 = VMACLO(p0, a11, cd9); h0 = VMACHI(h0, a11, cd9);
    p0 = VMACLO(p0, a12, cd8); h0 = VMACHI(h0, a12, cd8);
    p0 = VMACLO(p0, a13, cd7); h0 = VMACHI(h0, a13, cd7);
    p0 = VMACLO(p0, a14, cd6); h0 = VMACHI(h0, a14, cd6);
    p0 = VMACLO(p0, a15, cd5); h0 = VMACHI(h0, a15, cd5);
    p0 = VMACLO(p0, a16, cd4); h0 = VMACHI(h0, a16, cd4);
    t0[20] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a5, cd16); h0 = VMACHI(h0, a5, cd16);
    p0 = VMACLO(p0, a6, cd15); h0 = VMACHI(h0, a6, cd15);
    p0 = VMACLO(p0, a7, cd14); h0 = VMACHI(h0, a7, cd14);
    p0 = VMACLO(p0, a8, cd13); h0 = VMACHI(h0, a8, cd13);
    p0 = VMACLO(p0, a9, cd12); h0 = VMACHI(h0, a9, cd12);
    p0 = VMACLO(p0, a10, cd11); h0 = VMACHI(h0, a10, cd11);
    p0 = VMACLO(p0, a11, cd10); h0 = VMACHI(h0, a11, cd10);
    p0 = VMACLO(p0, a12, cd9); h0 = VMACHI(h0, a12, cd9);
    p0 = VMACLO(p0, a13, cd8); h0 = VMACHI(h0, a13, cd8);
    p0 = VMACLO(p0, a14, cd7); h0 = VMACHI(h0, a14, cd7);
    p0 = VMACLO(p0, a15, cd6); h0 = VMACHI(h0, a15, cd6);
    p0 = VMACLO(p0, a16, cd5); h0 = VMACHI(h0, a16, cd5);
    t0[21] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a6, cd16); h0 = VMACHI(h0, a6, cd16);
    p0 = VMACLO(p0, a7, cd15); h0 = VMACHI(h0, a7, cd15);
    p0 = VMACLO(p0, a8, cd14); h0 = VMACHI(h0, a8, cd14);
    p0 = VMACLO(p0, a9, cd13); h0 = VMACHI(h0, a9, cd13);
    p0 = VMACLO(p0, a10, cd12); h0 = VMACHI(h0, a10, cd12);
    p0 = VMACLO(p0, a11, cd11); h0 = VMACHI(h0, a11, cd11);
    p0 = VMACLO(p0, a12, cd10); h0 = VMACHI(h0, a12, cd10);
    p0 = VMACLO(p0, a13, cd9); h0 = VMACHI(h0, a13, cd9);
    p0 = VMACLO(p0, a14, cd8); h0 = VMACHI(h0, a14, cd8);
    p0 = VMACLO(p0, a15, cd7); h0 = VMACHI(h0, a15, cd7);
    p0 = VMACLO(p0, a16, cd6); h0 = VMACHI(h0, a16, cd6);
    t0[22] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a7, cd16); h0 = VMACHI(h0, a7, cd16);
    p0 = VMACLO(p0, a8, cd15); h0 = VMACHI(h0, a8, cd15);
    p0 = VMACLO(p0, a9, cd14); h0 = VMACHI(h0, a9, cd14);
    p0 = VMACLO(p0, a10, cd13); h0 = VMACHI(h0, a10, cd13);
    p0 = VMACLO(p0, a11, cd12); h0 = VMACHI(h0, a11, cd12);
    p0 = VMACLO(p0, a12, cd11); h0 = VMACHI(h0, a12, cd11);
    p0 = VMACLO(p0, a13, cd10); h0 = VMACHI(h0, a13, cd10);
    p0 = VMACLO(p0, a14, cd9); h0 = VMACHI(h0, a14, cd9);
    p0 = VMACLO(p0, a15, cd8); h0 = VMACHI(h0, a15, cd8);
    p0 = VMACLO(p0, a16, cd7); h0 = VMACHI(h0, a16, cd7);
    t0[23] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a8, cd16); h0 = VMACHI(h0, a8, cd16);
    p0 = VMACLO(p0, a9, cd15); h0 = VMACHI(h0, a9, cd15);
    p0 = VMACLO(p0, a10, cd14); h0 = VMACHI(h0, a10, cd14);
    p0 = VMACLO(p0, a11, cd13); h0 = VMACHI(h0, a11, cd13);
    p0 = VMACLO(p0, a12, cd12); h0 = VMACHI(h0, a12, cd12);
    p0 = VMACLO(p0, a13, cd11); h0 = VMACHI(h0, a13, cd11);
    p0 = VMACLO(p0, a14, cd10); h0 = VMACHI(h0, a14, cd10);
    p0 = VMACLO(p0, a15, cd9); h0 = VMACHI(h0, a15, cd9);
    p0 = VMACLO(p0, a16, cd8); h0 = VMACHI(h0, a16, cd8);
    t0[24] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a9, cd16); h0 = VMACHI(h0, a9, cd16);
    p0 = VMACLO(p0, a10, cd15); h0 = VMACHI(h0, a10, cd15);
    p0 = VMACLO(p0, a11, cd14); h0 = VMACHI(h0, a11, cd14);
    p0 = VMACLO(p0, a12, cd13); h0 = VMACHI(h0, a12, cd13);
    p0 = VMACLO(p0, a13, cd12); h0 = VMACHI(h0, a13, cd12);
    p0 = VMACLO(p0, a14, cd11); h0 = VMACHI(h0, a14, cd11);
    p0 = VMACLO(p0, a15, cd10); h0 = VMACHI(h0, a15, cd10);
    p0 = VMACLO(p0, a16, cd9); h0 = VMACHI(h0, a16, cd9);
    t0[25] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a10, cd16); h0 = VMACHI(h0, a10, cd16);
    p0 = VMACLO(p0, a11, cd15); h0 = VMACHI(h0, a11, cd15);
    p0 = VMACLO(p0, a12, cd14); h0 = VMACHI(h0, a12, cd14);
    p0 = VMACLO(p0, a13, cd13); h0 = VMACHI(h0, a13, cd13);
    p0 = VMACLO(p0, a14, cd12); h0 = VMACHI(h0, a14, cd12);
    p0 = VMACLO(p0, a15, cd11); h0 = VMACHI(h0, a15, cd11);
    p0 = VMACLO(p0, a16, cd10); h0 = VMACHI(h0, a16, cd10);
    t0[26] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a11, cd16); h0 = VMACHI(h0, a11, cd16);
    p0 = VMACLO(p0, a12, cd15); h0 = VMACHI(h0, a12, cd15);
    p0 = VMACLO(p0, a13, cd14); h0 = VMACHI(h0, a13, cd14);
    p0 = VMACLO(p0, a14, cd13); h0 = VMACHI(h0, a14, cd13);
    p0 = VMACLO(p0, a15, cd12); h0 = VMACHI(h0, a15, cd12);
    p0 = VMACLO(p0, a16, cd11); h0 = VMACHI(h0, a16, cd11);
    t0[27] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a12, cd16); h0 = VMACHI(h0, a12, cd16);
    p0 = VMACLO(p0, a13, cd15); h0 = VMACHI(h0, a13, cd15);
    p0 = VMACLO(p0, a14, cd14); h0 = VMACHI(h0, a14, cd14);
    p0 = VMACLO(p0, a15, cd13); h0 = VMACHI(h0, a15, cd13);
    p0 = VMACLO(p0, a16, cd12); h0 = VMACHI(h0, a16, cd12);
    t0[28] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a13, cd16); h0 = VMACHI(h0, a13, cd16);
    p0 = VMACLO(p0, a14, cd15); h0 = VMACHI(h0, a14, cd15);
    p0 = VMACLO(p0, a15, cd14); h0 = VMACHI(h0, a15, cd14);
    p0 = VMACLO(p0, a16, cd13); h0 = VMACHI(h0, a16, cd13);
    t0[29] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a14, cd16); h0 = VMACHI(h0, a14, cd16);
    p0 = VMACLO(p0, a15, cd15); h0 = VMACHI(h0, a15, cd15);
    p0 = VMACLO(p0, a16, cd14); h0 = VMACHI(h0, a16, cd14);
    t0[30] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a15, cd16); h0 = VMACHI(h0, a15, cd16);
    p0 = VMACLO(p0, a16, cd15); h0 = VMACHI(h0, a16, cd15);
    t0[31] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a16, cd16); h0 = VMACHI(h0, a16, cd16);
    t0[32] = p0;
    t0[33] = VADD(h0, h0);
    p1 = VZERO; h1 = VZERO;
    p1 = VMACLO(p1, b0, dc0); h1 = VMACHI(h1, b0, dc0);
    t1[0] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b0, dc1); h1 = VMACHI(h1, b0, dc1);
    p1 = VMACLO(p1, b1, dc0); h1 = VMACHI(h1, b1, dc0);
    t1[1] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b0, dc2); h1 = VMACHI(h1, b0, dc2);
    p1 = VMACLO(p1, b1, dc1); h1 = VMACHI(h1, b1, dc1);
    p1 = VMACLO(p1, b2, dc0); h1 = VMACHI(h1, b2, dc0);
    t1[2] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b0, dc3); h1 = VMACHI(h1, b0, dc3);
    p1 = VMACLO(p1, b1, dc2); h1 = VMACHI(h1, b1, dc2);
    p1 = VMACLO(p1, b2, dc1); h1 = VMACHI(h1, b2, dc1);
    p1 = VMACLO(p1, b3, dc0); h1 = VMACHI(h1, b3, dc0);
    t1[3] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b0, dc4); h1 = VMACHI(h1, b0, dc4);
    p1 = VMACLO(p1, b1, dc3); h1 = VMACHI(h1, b1, dc3);
    p1 = VMACLO(p1, b2, dc2); h1 = VMACHI(h1, b2, dc2);
    p1 = VMACLO(p1, b3, dc1); h1 = VMACHI(h1, b3, dc1);
    p1 = VMACLO(p1, b4, dc0); h1 = VMACHI(h1, b4, dc0);
    t1[4] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b0, dc5); h1 = VMACHI(h1, b0, dc5);
    p1 = VMACLO(p1, b1, dc4); h1 = VMACHI(h1, b1, dc4);
    p1 = VMACLO(p1, b2, dc3); h1 = VMACHI(h1, b2, dc3);
    p1 = VMACLO(p1, b3, dc2); h1 = VMACHI(h1, b3, dc2);
    p1 = VMACLO(p1, b4, dc1); h1 = VMACHI(h1, b4, dc1);
    p1 = VMACLO(p1, b5, dc0); h1 = VMACHI(h1, b5, dc0);
    t1[5] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b0, dc6); h1 = VMACHI(h1, b0, dc6);
    p1 = VMACLO(p1, b1, dc5); h1 = VMACHI(h1, b1, dc5);
    p1 = VMACLO(p1, b2, dc4); h1 = VMACHI(h1, b2, dc4);
    p1 = VMACLO(p1, b3, dc3); h1 = VMACHI(h1, b3, dc3);
    p1 = VMACLO(p1, b4, dc2); h1 = VMACHI(h1, b4, dc2);
    p1 = VMACLO(p1, b5, dc1); h1 = VMACHI(h1, b5, dc1);
    p1 = VMACLO(p1, b6, dc0); h1 = VMACHI(h1, b6, dc0);
    t1[6] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b0, dc7); h1 = VMACHI(h1, b0, dc7);
    p1 = VMACLO(p1, b1, dc6); h1 = VMACHI(h1, b1, dc6);
    p1 = VMACLO(p1, b2, dc5); h1 = VMACHI(h1, b2, dc5);
    p1 = VMACLO(p1, b3, dc4); h1 = VMACHI(h1, b3, dc4);
    p1 = VMACLO(p1, b4, dc3); h1 = VMACHI(h1, b4, dc3);
    p1 = VMACLO(p1, b5, dc2); h1 = VMACHI(h1, b5, dc2);
    p1 = VMACLO(p1, b6, dc1); h1 = VMACHI(h1, b6, dc1);
    p1 = VMACLO(p1, b7, dc0); h1 = VMACHI(h1, b7, dc0);
    t1[7] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b0, dc8); h1 = VMACHI(h1, b0, dc8);
    p1 = VMACLO(p1, b1, dc7); h1 = VMACHI(h1, b1, dc7);
    p1 = VMACLO(p1, b2, dc6); h1 = VMACHI(h1, b2, dc6);
    p1 = VMACLO(p1, b3, dc5); h1 = VMACHI(h1, b3, dc5);
    p1 = VMACLO(p1, b4, dc4); h1 = VMACHI(h1, b4, dc4);
    p1 = VMACLO(p1, b5, dc3); h1 = VMACHI(h1, b5, dc3);
    p1 = VMACLO(p1, b6, dc2); h1 = VMACHI(h1, b6, dc2);
    p1 = VMACLO(p1, b7, dc1); h1 = VMACHI(h1, b7, dc1);
    p1 = VMACLO(p1, b8, dc0); h1 = VMACHI(h1, b8, dc0);
    t1[8] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b0, dc9); h1 = VMACHI(h1, b0, dc9);
    p1 = VMACLO(p1, b1, dc8); h1 = VMACHI(h1, b1, dc8);
    p1 = VMACLO(p1, b2, dc7); h1 = VMACHI(h1, b2, dc7);
    p1 = VMACLO(p1, b3, dc6); h1 = VMACHI(h1, b3, dc6);
    p1 = VMACLO(p1, b4, dc5); h1 = VMACHI(h1, b4, dc5);
    p1 = VMACLO(p1, b5, dc4); h1 = VMACHI(h1, b5, dc4);
    p1 = VMACLO(p1, b6, dc3); h1 = VMACHI(h1, b6, dc3);
    p1 = VMACLO(p1, b7, dc2); h1 = VMACHI(h1, b7, dc2);
    p1 = VMACLO(p1, b8, dc1); h1 = VMACHI(h1, b8, dc1);
    p1 = VMACLO(p1, b9, dc0); h1 = VMACHI(h1, b9, dc0);
    t1[9] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b0, dc10); h1 = VMACHI(h1, b0, dc10);
    p1 = VMACLO(p1, b1, dc9); h1 = VMACHI(h1, b1, dc9);
    p1 = VMACLO(p1, b2, dc8); h1 = VMACHI(h1, b2, dc8);
    p1 = VMACLO(p1, b3, dc7); h1 = VMACHI(h1, b3, dc7);
    p1 = VMACLO(p1, b4, dc6); h1 = VMACHI(h1, b4, dc6);
    p1 = VMACLO(p1, b5, dc5); h1 = VMACHI(h1, b5, dc5);
    p1 = VMACLO(p1, b6, dc4); h1 = VMACHI(h1, b6, dc4);
    p1 = VMACLO(p1, b7, dc3); h1 = VMACHI(h1, b7, dc3);
    p1 = VMACLO(p1, b8, dc2); h1 = VMACHI(h1, b8, dc2);
    p1 = VMACLO(p1, b9, dc1); h1 = VMACHI(h1, b9, dc1);
    p1 = VMACLO(p1, b10, dc0); h1 = VMACHI(h1, b10, dc0);
    t1[10] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b0, dc11); h1 = VMACHI(h1, b0, dc11);
    p1 = VMACLO(p1, b1, dc10); h1 = VMACHI(h1, b1, dc10);
    p1 = VMACLO(p1, b2, dc9); h1 = VMACHI(h1, b2, dc9);
    p1 = VMACLO(p1, b3, dc8); h1 = VMACHI(h1, b3, dc8);
    p1 = VMACLO(p1, b4, dc7); h1 = VMACHI(h1, b4, dc7);
    p1 = VMACLO(p1, b5, dc6); h1 = VMACHI(h1, b5, dc6);
    p1 = VMACLO(p1, b6, dc5); h1 = VMACHI(h1, b6, dc5);
    p1 = VMACLO(p1, b7, dc4); h1 = VMACHI(h1, b7, dc4);
    p1 = VMACLO(p1, b8, dc3); h1 = VMACHI(h1, b8, dc3);
    p1 = VMACLO(p1, b9, dc2); h1 = VMACHI(h1, b9, dc2);
    p1 = VMACLO(p1, b10, dc1); h1 = VMACHI(h1, b10, dc1);
    p1 = VMACLO(p1, b11, dc0); h1 = VMACHI(h1, b11, dc0);
    t1[11] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b0, dc12); h1 = VMACHI(h1, b0, dc12);
    p1 = VMACLO(p1, b1, dc11); h1 = VMACHI(h1, b1, dc11);
    p1 = VMACLO(p1, b2, dc10); h1 = VMACHI(h1, b2, dc10);
    p1 = VMACLO(p1, b3, dc9); h1 = VMACHI(h1, b3, dc9);
    p1 = VMACLO(p1, b4, dc8); h1 = VMACHI(h1, b4, dc8);
    p1 = VMACLO(p1, b5, dc7); h1 = VMACHI(h1, b5, dc7);
    p1 = VMACLO(p1, b6, dc6); h1 = VMACHI(h1, b6, dc6);
    p1 = VMACLO(p1, b7, dc5); h1 = VMACHI(h1, b7, dc5);
    p1 = VMACLO(p1, b8, dc4); h1 = VMACHI(h1, b8, dc4);
    p1 = VMACLO(p1, b9, dc3); h1 = VMACHI(h1, b9, dc3);
    p1 = VMACLO(p1, b10, dc2); h1 = VMACHI(h1, b10, dc2);
    p1 = VMACLO(p1, b11, dc1); h1 = VMACHI(h1, b11, dc1);
    p1 = VMACLO(p1, b12, dc0); h1 = VMACHI(h1, b12, dc0);
    t1[12] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b0, dc13); h1 = VMACHI(h1, b0, dc13);
    p1 = VMACLO(p1, b1, dc12); h1 = VMACHI(h1, b1, dc12);
    p1 = VMACLO(p1, b2, dc11); h1 = VMACHI(h1, b2, dc11);
    p1 = VMACLO(p1, b3, dc10); h1 = VMACHI(h1, b3, dc10);
    p1 = VMACLO(p1, b4, dc9); h1 = VMACHI(h1, b4, dc9);
    p1 = VMACLO(p1, b5, dc8); h1 = VMACHI(h1, b5, dc8);
    p1 = VMACLO(p1, b6, dc7); h1 = VMACHI(h1, b6, dc7);
    p1 = VMACLO(p1, b7, dc6); h1 = VMACHI(h1, b7, dc6);
    p1 = VMACLO(p1, b8, dc5); h1 = VMACHI(h1, b8, dc5);
    p1 = VMACLO(p1, b9, dc4); h1 = VMACHI(h1, b9, dc4);
    p1 = VMACLO(p1, b10, dc3); h1 = VMACHI(h1, b10, dc3);
    p1 = VMACLO(p1, b11, dc2); h1 = VMACHI(h1, b11, dc2);
    p1 = VMACLO(p1, b12, dc1); h1 = VMACHI(h1, b12, dc1);
    p1 = VMACLO(p1, b13, dc0); h1 = VMACHI(h1, b13, dc0);
    t1[13] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b0, dc14); h1 = VMACHI(h1, b0, dc14);
    p1 = VMACLO(p1, b1, dc13); h1 = VMACHI(h1, b1, dc13);
    p1 = VMACLO(p1, b2, dc12); h1 = VMACHI(h1, b2, dc12);
    p1 = VMACLO(p1, b3, dc11); h1 = VMACHI(h1, b3, dc11);
    p1 = VMACLO(p1, b4, dc10); h1 = VMACHI(h1, b4, dc10);
    p1 = VMACLO(p1, b5, dc9); h1 = VMACHI(h1, b5, dc9);
    p1 = VMACLO(p1, b6, dc8); h1 = VMACHI(h1, b6, dc8);
    p1 = VMACLO(p1, b7, dc7); h1 = VMACHI(h1, b7, dc7);
    p1 = VMACLO(p1, b8, dc6); h1 = VMACHI(h1, b8, dc6);
    p1 = VMACLO(p1, b9, dc5); h1 = VMACHI(h1, b9, dc5);
    p1 = VMACLO(p1, b10, dc4); h1 = VMACHI(h1, b10, dc4);
    p1 = VMACLO(p1, b11, dc3); h1 = VMACHI(h1, b11, dc3);
    p1 = VMACLO(p1, b12, dc2); h1 = VMACHI(h1, b12, dc2);
    p1 = VMACLO(p1, b13, dc1); h1 = VMACHI(h1, b13, dc1);
    p1 = VMACLO(p1, b14, dc0); h1 = VMACHI(h1, b14, dc0);
    t1[14] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b0, dc15); h1 = VMACHI(h1, b0, dc15);
    p1 = VMACLO(p1, b1, dc14); h1 = VMACHI(h1, b1, dc14);
    p1 = VMACLO(p1, b2, dc13); h1 = VMACHI(h1, b2, dc13);
    p1 = VMACLO(p1, b3, dc12); h1 = VMACHI(h1, b3, dc12);
    p1 = VMACLO(p1, b4, dc11); h1 = VMACHI(h1, b4, dc11);
    p1 = VMACLO(p1, b5, dc10); h1 = VMACHI(h1, b5, dc10);
    p1 = VMACLO(p1, b6, dc9); h1 = VMACHI(h1, b6, dc9);
    p1 = VMACLO(p1, b7, dc8); h1 = VMACHI(h1, b7, dc8);
    p1 = VMACLO(p1, b8, dc7); h1 = VMACHI(h1, b8, dc7);
    p1 = VMACLO(p1, b9, dc6); h1 = VMACHI(h1, b9, dc6);
    p1 = VMACLO(p1, b10, dc5); h1 = VMACHI(h1, b10, dc5);
    p1 = VMACLO(p1, b11, dc4); h1 = VMACHI(h1, b11, dc4);
    p1 = VMACLO(p1, b12, dc3); h1 = VMACHI(h1, b12, dc3);
    p1 = VMACLO(p1, b13, dc2); h1 = VMACHI(h1, b13, dc2);
    p1 = VMACLO(p1, b14, dc1); h1 = VMACHI(h1, b14, dc1);
    p1 = VMACLO(p1, b15, dc0); h1 = VMACHI(h1, b15, dc0);
    t1[15] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b0, dc16); h1 = VMACHI(h1, b0, dc16);
    p1 = VMACLO(p1, b1, dc15); h1 = VMACHI(h1, b1, dc15);
    p1 = VMACLO(p1, b2, dc14); h1 = VMACHI(h1, b2, dc14);
    p1 = VMACLO(p1, b3, dc13); h1 = VMACHI(h1, b3, dc13);
    p1 = VMACLO(p1, b4, dc12); h1 = VMACHI(h1, b4, dc12);
    p1 = VMACLO(p1, b5, dc11); h1 = VMACHI(h1, b5, dc11);
    p1 = VMACLO(p1, b6, dc10); h1 = VMACHI(h1, b6, dc10);
    p1 = VMACLO(p1, b7, dc9); h1 = VMACHI(h1, b7, dc9);
    p1 = VMACLO(p1, b8, dc8); h1 = VMACHI(h1, b8, dc8);
    p1 = VMACLO(p1, b9, dc7); h1 = VMACHI(h1, b9, dc7);
    p1 = VMACLO(p1, b10, dc6); h1 = VMACHI(h1, b10, dc6);
    p1 = VMACLO(p1, b11, dc5); h1 = VMACHI(h1, b11, dc5);
    p1 = VMACLO(p1, b12, dc4); h1 = VMACHI(h1, b12, dc4);
    p1 = VMACLO(p1, b13, dc3); h1 = VMACHI(h1, b13, dc3);
    p1 = VMACLO(p1, b14, dc2); h1 = VMACHI(h1, b14, dc2);
    p1 = VMACLO(p1, b15, dc1); h1 = VMACHI(h1, b15, dc1);
    p1 = VMACLO(p1, b16, dc0); h1 = VMACHI(h1, b16, dc0);
    t1[16] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b1, dc16); h1 = VMACHI(h1, b1, dc16);
    p1 = VMACLO(p1, b2, dc15); h1 = VMACHI(h1, b2, dc15);
    p1 = VMACLO(p1, b3, dc14); h1 = VMACHI(h1, b3, dc14);
    p1 = VMACLO(p1, b4, dc13); h1 = VMACHI(h1, b4, dc13);
    p1 = VMACLO(p1, b5, dc12); h1 = VMACHI(h1, b5, dc12);
    p1 = VMACLO(p1, b6, dc11); h1 = VMACHI(h1, b6, dc11);
    p1 = VMACLO(p1, b7, dc10); h1 = VMACHI(h1, b7, dc10);
    p1 = VMACLO(p1, b8, dc9); h1 = VMACHI(h1, b8, dc9);
    p1 = VMACLO(p1, b9, dc8); h1 = VMACHI(h1, b9, dc8);
    p1 = VMACLO(p1, b10, dc7); h1 = VMACHI(h1, b10, dc7);
    p1 = VMACLO(p1, b11, dc6); h1 = VMACHI(h1, b11, dc6);
    p1 = VMACLO(p1, b12, dc5); h1 = VMACHI(h1, b12, dc5);
    p1 = VMACLO(p1, b13, dc4); h1 = VMACHI(h1, b13, dc4);
    p1 = VMACLO(p1, b14, dc3); h1 = VMACHI(h1, b14, dc3);
    p1 = VMACLO(p1, b15, dc2); h1 = VMACHI(h1, b15, dc2);
    p1 = VMACLO(p1, b16, dc1); h1 = VMACHI(h1, b16, dc1);
    t1[17] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b2, dc16); h1 = VMACHI(h1, b2, dc16);
    p1 = VMACLO(p1, b3, dc15); h1 = VMACHI(h1, b3, dc15);
    p1 = VMACLO(p1, b4, dc14); h1 = VMACHI(h1, b4, dc14);
    p1 = VMACLO(p1, b5, dc13); h1 = VMACHI(h1, b5, dc13);
    p1 = VMACLO(p1, b6, dc12); h1 = VMACHI(h1, b6, dc12);
    p1 = VMACLO(p1, b7, dc11); h1 = VMACHI(h1, b7, dc11);
    p1 = VMACLO(p1, b8, dc10); h1 = VMACHI(h1, b8, dc10);
    p1 = VMACLO(p1, b9, dc9); h1 = VMACHI(h1, b9, dc9);
    p1 = VMACLO(p1, b10, dc8); h1 = VMACHI(h1, b10, dc8);
    p1 = VMACLO(p1, b11, dc7); h1 = VMACHI(h1, b11, dc7);
    p1 = VMACLO(p1, b12, dc6); h1 = VMACHI(h1, b12, dc6);
    p1 = VMACLO(p1, b13, dc5); h1 = VMACHI(h1, b13, dc5);
    p1 = VMACLO(p1, b14, dc4); h1 = VMACHI(h1, b14, dc4);
    p1 = VMACLO(p1, b15, dc3); h1 = VMACHI(h1, b15, dc3);
    p1 = VMACLO(p1, b16, dc2); h1 = VMACHI(h1, b16, dc2);
    t1[18] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b3, dc16); h1 = VMACHI(h1, b3, dc16);
    p1 = VMACLO(p1, b4, dc15); h1 = VMACHI(h1, b4, dc15);
    p1 = VMACLO(p1, b5, dc14); h1 = VMACHI(h1, b5, dc14);
    p1 = VMACLO(p1, b6, dc13); h1 = VMACHI(h1, b6, dc13);
    p1 = VMACLO(p1, b7, dc12); h1 = VMACHI(h1, b7, dc12);
    p1 = VMACLO(p1, b8, dc11); h1 = VMACHI(h1, b8, dc11);
    p1 = VMACLO(p1, b9, dc10); h1 = VMACHI(h1, b9, dc10);
    p1 = VMACLO(p1, b10, dc9); h1 = VMACHI(h1, b10, dc9);
    p1 = VMACLO(p1, b11, dc8); h1 = VMACHI(h1, b11, dc8);
    p1 = VMACLO(p1, b12, dc7); h1 = VMACHI(h1, b12, dc7);
    p1 = VMACLO(p1, b13, dc6); h1 = VMACHI(h1, b13, dc6);
    p1 = VMACLO(p1, b14, dc5); h1 = VMACHI(h1, b14, dc5);
    p1 = VMACLO(p1, b15, dc4); h1 = VMACHI(h1, b15, dc4);
    p1 = VMACLO(p1, b16, dc3); h1 = VMACHI(h1, b16, dc3);
    t1[19] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b4, dc16); h1 = VMACHI(h1, b4, dc16);
    p1 = VMACLO(p1, b5, dc15); h1 = VMACHI(h1, b5, dc15);
    p1 = VMACLO(p1, b6, dc14); h1 = VMACHI(h1, b6, dc14);
    p1 = VMACLO(p1, b7, dc13); h1 = VMACHI(h1, b7, dc13);
    p1 = VMACLO(p1, b8, dc12); h1 = VMACHI(h1, b8, dc12);
    p1 = VMACLO(p1, b9, dc11); h1 = VMACHI(h1, b9, dc11);
    p1 = VMACLO(p1, b10, dc10); h1 = VMACHI(h1, b10, dc10);
    p1 = VMACLO(p1, b11, dc9); h1 = VMACHI(h1, b11, dc9);
    p1 = VMACLO(p1, b12, dc8); h1 = VMACHI(h1, b12, dc8);
    p1 = VMACLO(p1, b13, dc7); h1 = VMACHI(h1, b13, dc7);
    p1 = VMACLO(p1, b14, dc6); h1 = VMACHI(h1, b14, dc6);
    p1 = VMACLO(p1, b15, dc5); h1 = VMACHI(h1, b15, dc5);
    p1 = VMACLO(p1, b16, dc4); h1 = VMACHI(h1, b16, dc4);
    t1[20] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b5, dc16); h1 = VMACHI(h1, b5, dc16);
    p1 = VMACLO(p1, b6, dc15); h1 = VMACHI(h1, b6, dc15);
    p1 = VMACLO(p1, b7, dc14); h1 = VMACHI(h1, b7, dc14);
    p1 = VMACLO(p1, b8, dc13); h1 = VMACHI(h1, b8, dc13);
    p1 = VMACLO(p1, b9, dc12); h1 = VMACHI(h1, b9, dc12);
    p1 = VMACLO(p1, b10, dc11); h1 = VMACHI(h1, b10, dc11);
    p1 = VMACLO(p1, b11, dc10); h1 = VMACHI(h1, b11, dc10);
    p1 = VMACLO(p1, b12, dc9); h1 = VMACHI(h1, b12, dc9);
    p1 = VMACLO(p1, b13, dc8); h1 = VMACHI(h1, b13, dc8);
    p1 = VMACLO(p1, b14, dc7); h1 = VMACHI(h1, b14, dc7);
    p1 = VMACLO(p1, b15, dc6); h1 = VMACHI(h1, b15, dc6);
    p1 = VMACLO(p1, b16, dc5); h1 = VMACHI(h1, b16, dc5);
    t1[21] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b6, dc16); h1 = VMACHI(h1, b6, dc16);
    p1 = VMACLO(p1, b7, dc15); h1 = VMACHI(h1, b7, dc15);
    p1 = VMACLO(p1, b8, dc14); h1 = VMACHI(h1, b8, dc14);
    p1 = VMACLO(p1, b9, dc13); h1 = VMACHI(h1, b9, dc13);
    p1 = VMACLO(p1, b10, dc12); h1 = VMACHI(h1, b10, dc12);
    p1 = VMACLO(p1, b11, dc11); h1 = VMACHI(h1, b11, dc11);
    p1 = VMACLO(p1, b12, dc10); h1 = VMACHI(h1, b12, dc10);
    p1 = VMACLO(p1, b13, dc9); h1 = VMACHI(h1, b13, dc9);
    p1 = VMACLO(p1, b14, dc8); h1 = VMACHI(h1, b14, dc8);
    p1 = VMACLO(p1, b15, dc7); h1 = VMACHI(h1, b15, dc7);
    p1 = VMACLO(p1, b16, dc6); h1 = VMACHI(h1, b16, dc6);
    t1[22] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b7, dc16); h1 = VMACHI(h1, b7, dc16);
    p1 = VMACLO(p1, b8, dc15); h1 = VMACHI(h1, b8, dc15);
    p1 = VMACLO(p1, b9, dc14); h1 = VMACHI(h1, b9, dc14);
    p1 = VMACLO(p1, b10, dc13); h1 = VMACHI(h1, b10, dc13);
    p1 = VMACLO(p1, b11, dc12); h1 = VMACHI(h1, b11, dc12);
    p1 = VMACLO(p1, b12, dc11); h1 = VMACHI(h1, b12, dc11);
    p1 = VMACLO(p1, b13, dc10); h1 = VMACHI(h1, b13, dc10);
    p1 = VMACLO(p1, b14, dc9); h1 = VMACHI(h1, b14, dc9);
    p1 = VMACLO(p1, b15, dc8); h1 = VMACHI(h1, b15, dc8);
    p1 = VMACLO(p1, b16, dc7); h1 = VMACHI(h1, b16, dc7);
    t1[23] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b8, dc16); h1 = VMACHI(h1, b8, dc16);
    p1 = VMACLO(p1, b9, dc15); h1 = VMACHI(h1, b9, dc15);
    p1 = VMACLO(p1, b10, dc14); h1 = VMACHI(h1, b10, dc14);
    p1 = VMACLO(p1, b11, dc13); h1 = VMACHI(h1, b11, dc13);
    p1 = VMACLO(p1, b12, dc12); h1 = VMACHI(h1, b12, dc12);
    p1 = VMACLO(p1, b13, dc11); h1 = VMACHI(h1, b13, dc11);
    p1 = VMACLO(p1, b14, dc10); h1 = VMACHI(h1, b14, dc10);
    p1 = VMACLO(p1, b15, dc9); h1 = VMACHI(h1, b15, dc9);
    p1 = VMACLO(p1, b16, dc8); h1 = VMACHI(h1, b16, dc8);
    t1[24] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b9, dc16); h1 = VMACHI(h1, b9, dc16);
    p1 = VMACLO(p1, b10, dc15); h1 = VMACHI(h1, b10, dc15);
    p1 = VMACLO(p1, b11, dc14); h1 = VMACHI(h1, b11, dc14);
    p1 = VMACLO(p1, b12, dc13); h1 = VMACHI(h1, b12, dc13);
    p1 = VMACLO(p1, b13, dc12); h1 = VMACHI(h1, b13, dc12);
    p1 = VMACLO(p1, b14, dc11); h1 = VMACHI(h1, b14, dc11);
    p1 = VMACLO(p1, b15, dc10); h1 = VMACHI(h1, b15, dc10);
    p1 = VMACLO(p1, b16, dc9); h1 = VMACHI(h1, b16, dc9);
    t1[25] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b10, dc16); h1 = VMACHI(h1, b10, dc16);
    p1 = VMACLO(p1, b11, dc15); h1 = VMACHI(h1, b11, dc15);
    p1 = VMACLO(p1, b12, dc14); h1 = VMACHI(h1, b12, dc14);
    p1 = VMACLO(p1, b13, dc13); h1 = VMACHI(h1, b13, dc13);
    p1 = VMACLO(p1, b14, dc12); h1 = VMACHI(h1, b14, dc12);
    p1 = VMACLO(p1, b15, dc11); h1 = VMACHI(h1, b15, dc11);
    p1 = VMACLO(p1, b16, dc10); h1 = VMACHI(h1, b16, dc10);
    t1[26] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b11, dc16); h1 = VMACHI(h1, b11, dc16);
    p1 = VMACLO(p1, b12, dc15); h1 = VMACHI(h1, b12, dc15);
    p1 = VMACLO(p1, b13, dc14); h1 = VMACHI(h1, b13, dc14);
    p1 = VMACLO(p1, b14, dc13); h1 = VMACHI(h1, b14, dc13);
    p1 = VMACLO(p1, b15, dc12); h1 = VMACHI(h1, b15, dc12);
    p1 = VMACLO(p1, b16, dc11); h1 = VMACHI(h1, b16, dc11);
    t1[27] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b12, dc16); h1 = VMACHI(h1, b12, dc16);
    p1 = VMACLO(p1, b13, dc15); h1 = VMACHI(h1, b13, dc15);
    p1 = VMACLO(p1, b14, dc14); h1 = VMACHI(h1, b14, dc14);
    p1 = VMACLO(p1, b15, dc13); h1 = VMACHI(h1, b15, dc13);
    p1 = VMACLO(p1, b16, dc12); h1 = VMACHI(h1, b16, dc12);
    t1[28] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b13, dc16); h1 = VMACHI(h1, b13, dc16);
    p1 = VMACLO(p1, b14, dc15); h1 = VMACHI(h1, b14, dc15);
    p1 = VMACLO(p1, b15, dc14); h1 = VMACHI(h1, b15, dc14);
    p1 = VMACLO(p1, b16, dc13); h1 = VMACHI(h1, b16, dc13);
    t1[29] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b14, dc16); h1 = VMACHI(h1, b14, dc16);
    p1 = VMACLO(p1, b15, dc15); h1 = VMACHI(h1, b15, dc15);
    p1 = VMACLO(p1, b16, dc14); h1 = VMACHI(h1, b16, dc14);
    t1[30] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b15, dc16); h1 = VMACHI(h1, b15, dc16);
    p1 = VMACLO(p1, b16, dc15); h1 = VMACHI(h1, b16, dc15);
    t1[31] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b16, dc16); h1 = VMACHI(h1, b16, dc16);
    t1[32] = p1;
    t1[33] = VADD(h1, h1);
    diff = VSUB(t0[0], t1[0]); sum = VADD(t0[0], t1[0]);
    z0 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[1], t1[1]); sum = VADD(t0[1], t1[1]);
    z1 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[2], t1[2]); sum = VADD(t0[2], t1[2]);
    z2 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[3], t1[3]); sum = VADD(t0[3], t1[3]);
    z3 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[4], t1[4]); sum = VADD(t0[4], t1[4]);
    z4 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[5], t1[5]); sum = VADD(t0[5], t1[5]);
    z5 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[6], t1[6]); sum = VADD(t0[6], t1[6]);
    z6 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[7], t1[7]); sum = VADD(t0[7], t1[7]);
    z7 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[8], t1[8]); sum = VADD(t0[8], t1[8]);
    z8 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[9], t1[9]); sum = VADD(t0[9], t1[9]);
    z9 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[10], t1[10]); sum = VADD(t0[10], t1[10]);
    z10 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[11], t1[11]); sum = VADD(t0[11], t1[11]);
    z11 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[12], t1[12]); sum = VADD(t0[12], t1[12]);
    z12 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[13], t1[13]); sum = VADD(t0[13], t1[13]);
    z13 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[14], t1[14]); sum = VADD(t0[14], t1[14]);
    z14 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[15], t1[15]); sum = VADD(t0[15], t1[15]);
    z15 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[16], t1[16]); sum = VADD(t0[16], t1[16]);
    z16 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[17], t1[17]); sum = VADD(t0[17], t1[17]);
    z17 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[18], t1[18]); sum = VADD(t0[18], t1[18]);
    z18 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[19], t1[19]); sum = VADD(t0[19], t1[19]);
    z19 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[20], t1[20]); sum = VADD(t0[20], t1[20]);
    z20 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[21], t1[21]); sum = VADD(t0[21], t1[21]);
    z21 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[22], t1[22]); sum = VADD(t0[22], t1[22]);
    z22 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[23], t1[23]); sum = VADD(t0[23], t1[23]);
    z23 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[24], t1[24]); sum = VADD(t0[24], t1[24]);
    z24 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[25], t1[25]); sum = VADD(t0[25], t1[25]);
    z25 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[26], t1[26]); sum = VADD(t0[26], t1[26]);
    z26 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[27], t1[27]); sum = VADD(t0[27], t1[27]);
    z27 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[28], t1[28]); sum = VADD(t0[28], t1[28]);
    z28 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[29], t1[29]); sum = VADD(t0[29], t1[29]);
    z29 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[30], t1[30]); sum = VADD(t0[30], t1[30]);
    z30 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[31], t1[31]); sum = VADD(t0[31], t1[31]);
    z31 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[32], t1[32]); sum = VADD(t0[32], t1[32]);
    z32 = VMBLEND(MASK_HI, diff, sum);
    diff = VSUB(t0[33], t1[33]); sum = VADD(t0[33], t1[33]);
    z33 = VMBLEND(MASK_HI, diff, sum);

    z34 = VZERO;
    {
        __m512i z[FP51_PRODUCT_LIMBS] = { z0, z1, z2, z3, z4, z5, z6, z7, z8, z9, z10, z11, z12, z13, z14, z15, z16, z17, z18, z19, z20, z21, z22, z23, z24, z25, z26, z27, z28, z29, z30, z31, z32, z33, z34 };
        fp8_rdcsgn(r, z);
    }
}

void
fp2_mul_4x2x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    fp2_mullazy_4x2x1w(r, a, b);
    /* AB<=24: the imaginary sum reduces below 3p. */
    fp_condsub_8x1w(r, r, P51_X2);
}

void
fp2_sqr_4x2x1w(fp8_t *r, const fp8_t *x)
{
    /* x=a+bi: x^2=(a+b)(a-b)+2ab*i.
     * In low-to-high lane order, multiply the factors t0=(a+b,2a),
     * t1=(a-b+8p,b). The bias preserves the value modulo p.
     * Carry the factors and form 2ab before Montgomery reduction. */

    fp8_t aa, bb, t0, t1, t2;
    /* aa=(a,a), bb=(b,b), in low-to-high lane order. */
    aa.limb[0] = VSHUF(x->limb[0], 0x44);  aa.limb[1] = VSHUF(x->limb[1], 0x44);
    aa.limb[2] = VSHUF(x->limb[2], 0x44);  aa.limb[3] = VSHUF(x->limb[3], 0x44);
    aa.limb[4] = VSHUF(x->limb[4], 0x44);  aa.limb[5] = VSHUF(x->limb[5], 0x44);
    aa.limb[6] = VSHUF(x->limb[6], 0x44);  aa.limb[7] = VSHUF(x->limb[7], 0x44);
    aa.limb[8] = VSHUF(x->limb[8], 0x44);  aa.limb[9] = VSHUF(x->limb[9], 0x44);
    aa.limb[10] = VSHUF(x->limb[10], 0x44);  aa.limb[11] = VSHUF(x->limb[11], 0x44);
    aa.limb[12] = VSHUF(x->limb[12], 0x44);  aa.limb[13] = VSHUF(x->limb[13], 0x44);
    aa.limb[14] = VSHUF(x->limb[14], 0x44);  aa.limb[15] = VSHUF(x->limb[15], 0x44);
    aa.limb[16] = VSHUF(x->limb[16], 0x44);

    bb.limb[0] = VSHUF(x->limb[0], 0xEE);  bb.limb[1] = VSHUF(x->limb[1], 0xEE);
    bb.limb[2] = VSHUF(x->limb[2], 0xEE);  bb.limb[3] = VSHUF(x->limb[3], 0xEE);
    bb.limb[4] = VSHUF(x->limb[4], 0xEE);  bb.limb[5] = VSHUF(x->limb[5], 0xEE);
    bb.limb[6] = VSHUF(x->limb[6], 0xEE);  bb.limb[7] = VSHUF(x->limb[7], 0xEE);
    bb.limb[8] = VSHUF(x->limb[8], 0xEE);  bb.limb[9] = VSHUF(x->limb[9], 0xEE);
    bb.limb[10] = VSHUF(x->limb[10], 0xEE);  bb.limb[11] = VSHUF(x->limb[11], 0xEE);
    bb.limb[12] = VSHUF(x->limb[12], 0xEE);  bb.limb[13] = VSHUF(x->limb[13], 0xEE);
    bb.limb[14] = VSHUF(x->limb[14], 0xEE);  bb.limb[15] = VSHUF(x->limb[15], 0xEE);
    bb.limb[16] = VSHUF(x->limb[16], 0xEE);

    mp_add8x1w(&t0, &aa, &bb);
    mp_subadd8x1w(&t1, &aa, &bb, P51_X8);
    mp_add8x1w(&t2, &aa, &aa);
    for (int i = 0; i < FP51_LIMBS; i++) {
        t0.limb[i] = VMBLEND(MASK_HI, t0.limb[i], t2.limb[i]);
        t1.limb[i] = VMBLEND(MASK_HI, t1.limb[i], bb.limb[i]);
    }

    fpmul_lazy_8x1w(r, &t0, &t1);
    fp_condsub_8x1w(r, r, P51_X4);
    fp_condsub_8x1w(r, r, P51_X2);
}

void
fp2_sqr4p_4x2x1w(fp8_t *r, const fp8_t *x)
{
    /* x=a+bi: x^2=(a+b)(a-b)+2ab*i.
     * In low-to-high lane order, multiply the factors t0=(a+b,2a),
     * t1=(a-b+4p,b). The bias preserves the value modulo p.
     * Carry the factors and form 2ab before Montgomery reduction. */

    fp8_t aa, bb, t0, t1, t2;
    /* aa=(a,a), bb=(b,b), in low-to-high lane order. */
    aa.limb[0] = VSHUF(x->limb[0], 0x44);  aa.limb[1] = VSHUF(x->limb[1], 0x44);
    aa.limb[2] = VSHUF(x->limb[2], 0x44);  aa.limb[3] = VSHUF(x->limb[3], 0x44);
    aa.limb[4] = VSHUF(x->limb[4], 0x44);  aa.limb[5] = VSHUF(x->limb[5], 0x44);
    aa.limb[6] = VSHUF(x->limb[6], 0x44);  aa.limb[7] = VSHUF(x->limb[7], 0x44);
    aa.limb[8] = VSHUF(x->limb[8], 0x44);  aa.limb[9] = VSHUF(x->limb[9], 0x44);
    aa.limb[10] = VSHUF(x->limb[10], 0x44);  aa.limb[11] = VSHUF(x->limb[11], 0x44);
    aa.limb[12] = VSHUF(x->limb[12], 0x44);  aa.limb[13] = VSHUF(x->limb[13], 0x44);
    aa.limb[14] = VSHUF(x->limb[14], 0x44);  aa.limb[15] = VSHUF(x->limb[15], 0x44);
    aa.limb[16] = VSHUF(x->limb[16], 0x44);

    bb.limb[0] = VSHUF(x->limb[0], 0xEE);  bb.limb[1] = VSHUF(x->limb[1], 0xEE);
    bb.limb[2] = VSHUF(x->limb[2], 0xEE);  bb.limb[3] = VSHUF(x->limb[3], 0xEE);
    bb.limb[4] = VSHUF(x->limb[4], 0xEE);  bb.limb[5] = VSHUF(x->limb[5], 0xEE);
    bb.limb[6] = VSHUF(x->limb[6], 0xEE);  bb.limb[7] = VSHUF(x->limb[7], 0xEE);
    bb.limb[8] = VSHUF(x->limb[8], 0xEE);  bb.limb[9] = VSHUF(x->limb[9], 0xEE);
    bb.limb[10] = VSHUF(x->limb[10], 0xEE);  bb.limb[11] = VSHUF(x->limb[11], 0xEE);
    bb.limb[12] = VSHUF(x->limb[12], 0xEE);  bb.limb[13] = VSHUF(x->limb[13], 0xEE);
    bb.limb[14] = VSHUF(x->limb[14], 0xEE);  bb.limb[15] = VSHUF(x->limb[15], 0xEE);
    bb.limb[16] = VSHUF(x->limb[16], 0xEE);

    mp_add8x1w(&t0, &aa, &bb);
    mp_subadd8x1w(&t1, &aa, &bb, P51_X4);
    mp_add8x1w(&t2, &aa, &aa);
    for (int i = 0; i < FP51_LIMBS; i++) {
        t0.limb[i] = VMBLEND(MASK_HI, t0.limb[i], t2.limb[i]);
        t1.limb[i] = VMBLEND(MASK_HI, t1.limb[i], bb.limb[i]);
    }

    fpmul_lazy_8x1w(r, &t0, &t1);
    fp_condsub_8x1w(r, r, P51_X2);
}

void
fp2_sqr2p_4x2x1w(fp8_t *r, const fp8_t *x)
{
    /* x=a+bi: x^2=(a+b)(a-b)+2ab*i.
     * In low-to-high lane order, multiply the factors t0=(a+b,2a),
     * t1=(a-b+2p,b). The bias preserves the value modulo p.
     * Carry the factors and form 2ab before Montgomery reduction. */

    fp8_t aa, bb, t0, t1, t2;
    /* aa=(a,a), bb=(b,b), in low-to-high lane order. */
    aa.limb[0] = VSHUF(x->limb[0], 0x44);  aa.limb[1] = VSHUF(x->limb[1], 0x44);
    aa.limb[2] = VSHUF(x->limb[2], 0x44);  aa.limb[3] = VSHUF(x->limb[3], 0x44);
    aa.limb[4] = VSHUF(x->limb[4], 0x44);  aa.limb[5] = VSHUF(x->limb[5], 0x44);
    aa.limb[6] = VSHUF(x->limb[6], 0x44);  aa.limb[7] = VSHUF(x->limb[7], 0x44);
    aa.limb[8] = VSHUF(x->limb[8], 0x44);  aa.limb[9] = VSHUF(x->limb[9], 0x44);
    aa.limb[10] = VSHUF(x->limb[10], 0x44);  aa.limb[11] = VSHUF(x->limb[11], 0x44);
    aa.limb[12] = VSHUF(x->limb[12], 0x44);  aa.limb[13] = VSHUF(x->limb[13], 0x44);
    aa.limb[14] = VSHUF(x->limb[14], 0x44);  aa.limb[15] = VSHUF(x->limb[15], 0x44);
    aa.limb[16] = VSHUF(x->limb[16], 0x44);

    bb.limb[0] = VSHUF(x->limb[0], 0xEE);  bb.limb[1] = VSHUF(x->limb[1], 0xEE);
    bb.limb[2] = VSHUF(x->limb[2], 0xEE);  bb.limb[3] = VSHUF(x->limb[3], 0xEE);
    bb.limb[4] = VSHUF(x->limb[4], 0xEE);  bb.limb[5] = VSHUF(x->limb[5], 0xEE);
    bb.limb[6] = VSHUF(x->limb[6], 0xEE);  bb.limb[7] = VSHUF(x->limb[7], 0xEE);
    bb.limb[8] = VSHUF(x->limb[8], 0xEE);  bb.limb[9] = VSHUF(x->limb[9], 0xEE);
    bb.limb[10] = VSHUF(x->limb[10], 0xEE);  bb.limb[11] = VSHUF(x->limb[11], 0xEE);
    bb.limb[12] = VSHUF(x->limb[12], 0xEE);  bb.limb[13] = VSHUF(x->limb[13], 0xEE);
    bb.limb[14] = VSHUF(x->limb[14], 0xEE);  bb.limb[15] = VSHUF(x->limb[15], 0xEE);
    bb.limb[16] = VSHUF(x->limb[16], 0xEE);

    mp_add8x1w(&t0, &aa, &bb);
    mp_subadd8x1w(&t1, &aa, &bb, P51_X2);
    mp_add8x1w(&t2, &aa, &aa);
    for (int i = 0; i < FP51_LIMBS; i++) {
        t0.limb[i] = VMBLEND(MASK_HI, t0.limb[i], t2.limb[i]);
        t1.limb[i] = VMBLEND(MASK_HI, t1.limb[i], bb.limb[i]);
    }

    fpmul_lazy_8x1w(r, &t0, &t1);
}

#define FP2_2X4X1W_IM_MASK 0x44

void
fp2_add_2x4x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    mp_add8x1w(r, a, b);
    fp_condsub_8x1w(r, r, P51_X2);
}

void
fp2_sub_2x4x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    mp_subadd8x1w(r, a, b, P51_X2);
    fp_condsub_8x1w(r, r, P51_X2);
}

/* AVXSIKE mixed finish: real lanes subtract, imaginary lanes add, modulo 2p.
 * Inputs/output are <2p in lanes 0,2,4,6; odd lanes remain zero. */
static void
fp_mixaddsub_8x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    __m512i t[FP51_LIMBS], smask;
    const __m512i mask = VSET1(FP51_MASK);

    t[0] = VSUB(a->limb[0], b->limb[0]);
    t[0] = VMADD(t[0], FP2_2X4X1W_IM_MASK, a->limb[0], b->limb[0]);
    t[0] = VMSUB(t[0], FP2_2X4X1W_IM_MASK, t[0], VSET1(P51_X2[0]));
    t[1] = VSUB(a->limb[1], b->limb[1]);
    t[1] = VMADD(t[1], FP2_2X4X1W_IM_MASK, a->limb[1], b->limb[1]);
    t[1] = VMSUB(t[1], FP2_2X4X1W_IM_MASK, t[1], VSET1(P51_X2[1]));
    t[2] = VSUB(a->limb[2], b->limb[2]);
    t[2] = VMADD(t[2], FP2_2X4X1W_IM_MASK, a->limb[2], b->limb[2]);
    t[2] = VMSUB(t[2], FP2_2X4X1W_IM_MASK, t[2], VSET1(P51_X2[2]));
    t[3] = VSUB(a->limb[3], b->limb[3]);
    t[3] = VMADD(t[3], FP2_2X4X1W_IM_MASK, a->limb[3], b->limb[3]);
    t[3] = VMSUB(t[3], FP2_2X4X1W_IM_MASK, t[3], VSET1(P51_X2[3]));
    t[4] = VSUB(a->limb[4], b->limb[4]);
    t[4] = VMADD(t[4], FP2_2X4X1W_IM_MASK, a->limb[4], b->limb[4]);
    t[4] = VMSUB(t[4], FP2_2X4X1W_IM_MASK, t[4], VSET1(P51_X2[4]));
    t[5] = VSUB(a->limb[5], b->limb[5]);
    t[5] = VMADD(t[5], FP2_2X4X1W_IM_MASK, a->limb[5], b->limb[5]);
    t[5] = VMSUB(t[5], FP2_2X4X1W_IM_MASK, t[5], VSET1(P51_X2[5]));
    t[6] = VSUB(a->limb[6], b->limb[6]);
    t[6] = VMADD(t[6], FP2_2X4X1W_IM_MASK, a->limb[6], b->limb[6]);
    t[6] = VMSUB(t[6], FP2_2X4X1W_IM_MASK, t[6], VSET1(P51_X2[6]));
    t[7] = VSUB(a->limb[7], b->limb[7]);
    t[7] = VMADD(t[7], FP2_2X4X1W_IM_MASK, a->limb[7], b->limb[7]);
    t[7] = VMSUB(t[7], FP2_2X4X1W_IM_MASK, t[7], VSET1(P51_X2[7]));
    t[8] = VSUB(a->limb[8], b->limb[8]);
    t[8] = VMADD(t[8], FP2_2X4X1W_IM_MASK, a->limb[8], b->limb[8]);
    t[8] = VMSUB(t[8], FP2_2X4X1W_IM_MASK, t[8], VSET1(P51_X2[8]));
    t[9] = VSUB(a->limb[9], b->limb[9]);
    t[9] = VMADD(t[9], FP2_2X4X1W_IM_MASK, a->limb[9], b->limb[9]);
    t[9] = VMSUB(t[9], FP2_2X4X1W_IM_MASK, t[9], VSET1(P51_X2[9]));
    t[10] = VSUB(a->limb[10], b->limb[10]);
    t[10] = VMADD(t[10], FP2_2X4X1W_IM_MASK, a->limb[10], b->limb[10]);
    t[10] = VMSUB(t[10], FP2_2X4X1W_IM_MASK, t[10], VSET1(P51_X2[10]));
    t[11] = VSUB(a->limb[11], b->limb[11]);
    t[11] = VMADD(t[11], FP2_2X4X1W_IM_MASK, a->limb[11], b->limb[11]);
    t[11] = VMSUB(t[11], FP2_2X4X1W_IM_MASK, t[11], VSET1(P51_X2[11]));
    t[12] = VSUB(a->limb[12], b->limb[12]);
    t[12] = VMADD(t[12], FP2_2X4X1W_IM_MASK, a->limb[12], b->limb[12]);
    t[12] = VMSUB(t[12], FP2_2X4X1W_IM_MASK, t[12], VSET1(P51_X2[12]));
    t[13] = VSUB(a->limb[13], b->limb[13]);
    t[13] = VMADD(t[13], FP2_2X4X1W_IM_MASK, a->limb[13], b->limb[13]);
    t[13] = VMSUB(t[13], FP2_2X4X1W_IM_MASK, t[13], VSET1(P51_X2[13]));
    t[14] = VSUB(a->limb[14], b->limb[14]);
    t[14] = VMADD(t[14], FP2_2X4X1W_IM_MASK, a->limb[14], b->limb[14]);
    t[14] = VMSUB(t[14], FP2_2X4X1W_IM_MASK, t[14], VSET1(P51_X2[14]));
    t[15] = VSUB(a->limb[15], b->limb[15]);
    t[15] = VMADD(t[15], FP2_2X4X1W_IM_MASK, a->limb[15], b->limb[15]);
    t[15] = VMSUB(t[15], FP2_2X4X1W_IM_MASK, t[15], VSET1(P51_X2[15]));
    t[16] = VSUB(a->limb[16], b->limb[16]);
    t[16] = VMADD(t[16], FP2_2X4X1W_IM_MASK, a->limb[16], b->limb[16]);
    t[16] = VMSUB(t[16], FP2_2X4X1W_IM_MASK, t[16], VSET1(P51_X2[16]));
    /* Carry before testing the sign, including near-zero differences. */
    t[1] = VADD(t[1], VSRA(t[0], FP51_RADIX));
    t[0] = VAND(t[0], mask);
    t[2] = VADD(t[2], VSRA(t[1], FP51_RADIX));
    t[1] = VAND(t[1], mask);
    t[3] = VADD(t[3], VSRA(t[2], FP51_RADIX));
    t[2] = VAND(t[2], mask);
    t[4] = VADD(t[4], VSRA(t[3], FP51_RADIX));
    t[3] = VAND(t[3], mask);
    t[5] = VADD(t[5], VSRA(t[4], FP51_RADIX));
    t[4] = VAND(t[4], mask);
    t[6] = VADD(t[6], VSRA(t[5], FP51_RADIX));
    t[5] = VAND(t[5], mask);
    t[7] = VADD(t[7], VSRA(t[6], FP51_RADIX));
    t[6] = VAND(t[6], mask);
    t[8] = VADD(t[8], VSRA(t[7], FP51_RADIX));
    t[7] = VAND(t[7], mask);
    t[9] = VADD(t[9], VSRA(t[8], FP51_RADIX));
    t[8] = VAND(t[8], mask);
    t[10] = VADD(t[10], VSRA(t[9], FP51_RADIX));
    t[9] = VAND(t[9], mask);
    t[11] = VADD(t[11], VSRA(t[10], FP51_RADIX));
    t[10] = VAND(t[10], mask);
    t[12] = VADD(t[12], VSRA(t[11], FP51_RADIX));
    t[11] = VAND(t[11], mask);
    t[13] = VADD(t[13], VSRA(t[12], FP51_RADIX));
    t[12] = VAND(t[12], mask);
    t[14] = VADD(t[14], VSRA(t[13], FP51_RADIX));
    t[13] = VAND(t[13], mask);
    t[15] = VADD(t[15], VSRA(t[14], FP51_RADIX));
    t[14] = VAND(t[14], mask);
    t[16] = VADD(t[16], VSRA(t[15], FP51_RADIX));
    t[15] = VAND(t[15], mask);
    smask = VSRA(t[FP51_LIMBS - 1], 63);
    t[0] = VADD(t[0], VAND(VSET1(P51_X2[0]), smask));
    t[1] = VADD(t[1], VAND(VSET1(P51_X2[1]), smask));
    t[2] = VADD(t[2], VAND(VSET1(P51_X2[2]), smask));
    t[3] = VADD(t[3], VAND(VSET1(P51_X2[3]), smask));
    t[4] = VADD(t[4], VAND(VSET1(P51_X2[4]), smask));
    t[5] = VADD(t[5], VAND(VSET1(P51_X2[5]), smask));
    t[6] = VADD(t[6], VAND(VSET1(P51_X2[6]), smask));
    t[7] = VADD(t[7], VAND(VSET1(P51_X2[7]), smask));
    t[8] = VADD(t[8], VAND(VSET1(P51_X2[8]), smask));
    t[9] = VADD(t[9], VAND(VSET1(P51_X2[9]), smask));
    t[10] = VADD(t[10], VAND(VSET1(P51_X2[10]), smask));
    t[11] = VADD(t[11], VAND(VSET1(P51_X2[11]), smask));
    t[12] = VADD(t[12], VAND(VSET1(P51_X2[12]), smask));
    t[13] = VADD(t[13], VAND(VSET1(P51_X2[13]), smask));
    t[14] = VADD(t[14], VAND(VSET1(P51_X2[14]), smask));
    t[15] = VADD(t[15], VAND(VSET1(P51_X2[15]), smask));
    t[16] = VADD(t[16], VAND(VSET1(P51_X2[16]), smask));
    t[1] = VADD(t[1], VSRA(t[0], FP51_RADIX));
    t[0] = VAND(t[0], mask);
    t[2] = VADD(t[2], VSRA(t[1], FP51_RADIX));
    t[1] = VAND(t[1], mask);
    t[3] = VADD(t[3], VSRA(t[2], FP51_RADIX));
    t[2] = VAND(t[2], mask);
    t[4] = VADD(t[4], VSRA(t[3], FP51_RADIX));
    t[3] = VAND(t[3], mask);
    t[5] = VADD(t[5], VSRA(t[4], FP51_RADIX));
    t[4] = VAND(t[4], mask);
    t[6] = VADD(t[6], VSRA(t[5], FP51_RADIX));
    t[5] = VAND(t[5], mask);
    t[7] = VADD(t[7], VSRA(t[6], FP51_RADIX));
    t[6] = VAND(t[6], mask);
    t[8] = VADD(t[8], VSRA(t[7], FP51_RADIX));
    t[7] = VAND(t[7], mask);
    t[9] = VADD(t[9], VSRA(t[8], FP51_RADIX));
    t[8] = VAND(t[8], mask);
    t[10] = VADD(t[10], VSRA(t[9], FP51_RADIX));
    t[9] = VAND(t[9], mask);
    t[11] = VADD(t[11], VSRA(t[10], FP51_RADIX));
    t[10] = VAND(t[10], mask);
    t[12] = VADD(t[12], VSRA(t[11], FP51_RADIX));
    t[11] = VAND(t[11], mask);
    t[13] = VADD(t[13], VSRA(t[12], FP51_RADIX));
    t[12] = VAND(t[12], mask);
    t[14] = VADD(t[14], VSRA(t[13], FP51_RADIX));
    t[13] = VAND(t[13], mask);
    t[15] = VADD(t[15], VSRA(t[14], FP51_RADIX));
    t[14] = VAND(t[14], mask);
    t[16] = VADD(t[16], VSRA(t[15], FP51_RADIX));
    t[15] = VAND(t[15], mask);
    r->limb[0] = t[0];
    r->limb[1] = t[1];
    r->limb[2] = t[2];
    r->limb[3] = t[3];
    r->limb[4] = t[4];
    r->limb[5] = t[5];
    r->limb[6] = t[6];
    r->limb[7] = t[7];
    r->limb[8] = t[8];
    r->limb[9] = t[9];
    r->limb[10] = t[10];
    r->limb[11] = t[11];
    r->limb[12] = t[12];
    r->limb[13] = t[13];
    r->limb[14] = t[14];
    r->limb[15] = t[15];
    r->limb[16] = t[16];
}

void
fp2_mul_2x4x1w(fp8_t *r, const fp8_t *x, const fp8_t *y)
{
    /* x=a+bi, y=c+di: xy=(ac-bd)+(ad+bc)i.
     * Within each four-lane group (low to high), x=(a,0,b,0).
     * Multiply (a,a,b,b) by (c,d,d,c), giving (ac,ad,bd,bc).
     * Extract (ac,0,ad,0) and (bd,0,bc,0), then subtract/add. */

    fp8_t t0, t1, t2;

    /* Prepare the four component products. */
    t0.limb[0] = VSHUF(x->limb[0], 0x44);  t0.limb[1] = VSHUF(x->limb[1], 0x44);
    t0.limb[2] = VSHUF(x->limb[2], 0x44);  t0.limb[3] = VSHUF(x->limb[3], 0x44);
    t0.limb[4] = VSHUF(x->limb[4], 0x44);  t0.limb[5] = VSHUF(x->limb[5], 0x44);
    t0.limb[6] = VSHUF(x->limb[6], 0x44);  t0.limb[7] = VSHUF(x->limb[7], 0x44);
    t0.limb[8] = VSHUF(x->limb[8], 0x44);  t0.limb[9] = VSHUF(x->limb[9], 0x44);
    t0.limb[10] = VSHUF(x->limb[10], 0x44);  t0.limb[11] = VSHUF(x->limb[11], 0x44);
    t0.limb[12] = VSHUF(x->limb[12], 0x44);  t0.limb[13] = VSHUF(x->limb[13], 0x44);
    t0.limb[14] = VSHUF(x->limb[14], 0x44);  t0.limb[15] = VSHUF(x->limb[15], 0x44);
    t0.limb[16] = VSHUF(x->limb[16], 0x44);
    t2.limb[0] = VPERM(y->limb[0], 0x28);  t2.limb[1] = VPERM(y->limb[1], 0x28);
    t2.limb[2] = VPERM(y->limb[2], 0x28);  t2.limb[3] = VPERM(y->limb[3], 0x28);
    t2.limb[4] = VPERM(y->limb[4], 0x28);  t2.limb[5] = VPERM(y->limb[5], 0x28);
    t2.limb[6] = VPERM(y->limb[6], 0x28);  t2.limb[7] = VPERM(y->limb[7], 0x28);
    t2.limb[8] = VPERM(y->limb[8], 0x28);  t2.limb[9] = VPERM(y->limb[9], 0x28);
    t2.limb[10] = VPERM(y->limb[10], 0x28);  t2.limb[11] = VPERM(y->limb[11], 0x28);
    t2.limb[12] = VPERM(y->limb[12], 0x28);  t2.limb[13] = VPERM(y->limb[13], 0x28);
    t2.limb[14] = VPERM(y->limb[14], 0x28);  t2.limb[15] = VPERM(y->limb[15], 0x28);
    t2.limb[16] = VPERM(y->limb[16], 0x28);

    fpmul_mont_8x1w(&t0, &t0, &t2);
    /* Separate the first and second terms of each output component. */
    t1.limb[0] = VZPERM(0x55, t0.limb[0], 0x50);  t1.limb[1] = VZPERM(0x55, t0.limb[1], 0x50);
    t1.limb[2] = VZPERM(0x55, t0.limb[2], 0x50);  t1.limb[3] = VZPERM(0x55, t0.limb[3], 0x50);
    t1.limb[4] = VZPERM(0x55, t0.limb[4], 0x50);  t1.limb[5] = VZPERM(0x55, t0.limb[5], 0x50);
    t1.limb[6] = VZPERM(0x55, t0.limb[6], 0x50);  t1.limb[7] = VZPERM(0x55, t0.limb[7], 0x50);
    t1.limb[8] = VZPERM(0x55, t0.limb[8], 0x50);  t1.limb[9] = VZPERM(0x55, t0.limb[9], 0x50);
    t1.limb[10] = VZPERM(0x55, t0.limb[10], 0x50);  t1.limb[11] = VZPERM(0x55, t0.limb[11], 0x50);
    t1.limb[12] = VZPERM(0x55, t0.limb[12], 0x50);  t1.limb[13] = VZPERM(0x55, t0.limb[13], 0x50);
    t1.limb[14] = VZPERM(0x55, t0.limb[14], 0x50);  t1.limb[15] = VZPERM(0x55, t0.limb[15], 0x50);
    t1.limb[16] = VZPERM(0x55, t0.limb[16], 0x50);
    t2.limb[0] = VZPERM(0x55, t0.limb[0], 0xFA);  t2.limb[1] = VZPERM(0x55, t0.limb[1], 0xFA);
    t2.limb[2] = VZPERM(0x55, t0.limb[2], 0xFA);  t2.limb[3] = VZPERM(0x55, t0.limb[3], 0xFA);
    t2.limb[4] = VZPERM(0x55, t0.limb[4], 0xFA);  t2.limb[5] = VZPERM(0x55, t0.limb[5], 0xFA);
    t2.limb[6] = VZPERM(0x55, t0.limb[6], 0xFA);  t2.limb[7] = VZPERM(0x55, t0.limb[7], 0xFA);
    t2.limb[8] = VZPERM(0x55, t0.limb[8], 0xFA);  t2.limb[9] = VZPERM(0x55, t0.limb[9], 0xFA);
    t2.limb[10] = VZPERM(0x55, t0.limb[10], 0xFA);  t2.limb[11] = VZPERM(0x55, t0.limb[11], 0xFA);
    t2.limb[12] = VZPERM(0x55, t0.limb[12], 0xFA);  t2.limb[13] = VZPERM(0x55, t0.limb[13], 0xFA);
    t2.limb[14] = VZPERM(0x55, t0.limb[14], 0xFA);  t2.limb[15] = VZPERM(0x55, t0.limb[15], 0xFA);
    t2.limb[16] = VZPERM(0x55, t0.limb[16], 0xFA);

    fp_mixaddsub_8x1w(r, &t1, &t2);
}

void
fp2_sqr_2x4x1w(fp8_t *r, const fp8_t *x)
{
    /* x=a+bi: x^2=(a^2-b^2)+2ab*i.
     * Within each four-lane group (low to high), x=(a,0,b,0).
     * Multiply (a,a,b,b) by (a,b,b,a), giving (a^2,ab,b^2,ab).
     * Extract (a^2,0,ab,0) and (b^2,0,ab,0), then subtract/add. */

    fp8_t t0, t1, t2;

    /* Prepare the four component products. */
    t0.limb[0] = VSHUF(x->limb[0], 0x44);  t0.limb[1] = VSHUF(x->limb[1], 0x44);
    t0.limb[2] = VSHUF(x->limb[2], 0x44);  t0.limb[3] = VSHUF(x->limb[3], 0x44);
    t0.limb[4] = VSHUF(x->limb[4], 0x44);  t0.limb[5] = VSHUF(x->limb[5], 0x44);
    t0.limb[6] = VSHUF(x->limb[6], 0x44);  t0.limb[7] = VSHUF(x->limb[7], 0x44);
    t0.limb[8] = VSHUF(x->limb[8], 0x44);  t0.limb[9] = VSHUF(x->limb[9], 0x44);
    t0.limb[10] = VSHUF(x->limb[10], 0x44);  t0.limb[11] = VSHUF(x->limb[11], 0x44);
    t0.limb[12] = VSHUF(x->limb[12], 0x44);  t0.limb[13] = VSHUF(x->limb[13], 0x44);
    t0.limb[14] = VSHUF(x->limb[14], 0x44);  t0.limb[15] = VSHUF(x->limb[15], 0x44);
    t0.limb[16] = VSHUF(x->limb[16], 0x44);
    t2.limb[0] = VPERM(x->limb[0], 0x28);  t2.limb[1] = VPERM(x->limb[1], 0x28);
    t2.limb[2] = VPERM(x->limb[2], 0x28);  t2.limb[3] = VPERM(x->limb[3], 0x28);
    t2.limb[4] = VPERM(x->limb[4], 0x28);  t2.limb[5] = VPERM(x->limb[5], 0x28);
    t2.limb[6] = VPERM(x->limb[6], 0x28);  t2.limb[7] = VPERM(x->limb[7], 0x28);
    t2.limb[8] = VPERM(x->limb[8], 0x28);  t2.limb[9] = VPERM(x->limb[9], 0x28);
    t2.limb[10] = VPERM(x->limb[10], 0x28);  t2.limb[11] = VPERM(x->limb[11], 0x28);
    t2.limb[12] = VPERM(x->limb[12], 0x28);  t2.limb[13] = VPERM(x->limb[13], 0x28);
    t2.limb[14] = VPERM(x->limb[14], 0x28);  t2.limb[15] = VPERM(x->limb[15], 0x28);
    t2.limb[16] = VPERM(x->limb[16], 0x28);

    fpmul_mont_8x1w(&t0, &t0, &t2);
    /* Separate the first and second terms of each output component. */
    t1.limb[0] = VZPERM(0x55, t0.limb[0], 0x50);  t1.limb[1] = VZPERM(0x55, t0.limb[1], 0x50);
    t1.limb[2] = VZPERM(0x55, t0.limb[2], 0x50);  t1.limb[3] = VZPERM(0x55, t0.limb[3], 0x50);
    t1.limb[4] = VZPERM(0x55, t0.limb[4], 0x50);  t1.limb[5] = VZPERM(0x55, t0.limb[5], 0x50);
    t1.limb[6] = VZPERM(0x55, t0.limb[6], 0x50);  t1.limb[7] = VZPERM(0x55, t0.limb[7], 0x50);
    t1.limb[8] = VZPERM(0x55, t0.limb[8], 0x50);  t1.limb[9] = VZPERM(0x55, t0.limb[9], 0x50);
    t1.limb[10] = VZPERM(0x55, t0.limb[10], 0x50);  t1.limb[11] = VZPERM(0x55, t0.limb[11], 0x50);
    t1.limb[12] = VZPERM(0x55, t0.limb[12], 0x50);  t1.limb[13] = VZPERM(0x55, t0.limb[13], 0x50);
    t1.limb[14] = VZPERM(0x55, t0.limb[14], 0x50);  t1.limb[15] = VZPERM(0x55, t0.limb[15], 0x50);
    t1.limb[16] = VZPERM(0x55, t0.limb[16], 0x50);
    t2.limb[0] = VZPERM(0x55, t0.limb[0], 0xFA);  t2.limb[1] = VZPERM(0x55, t0.limb[1], 0xFA);
    t2.limb[2] = VZPERM(0x55, t0.limb[2], 0xFA);  t2.limb[3] = VZPERM(0x55, t0.limb[3], 0xFA);
    t2.limb[4] = VZPERM(0x55, t0.limb[4], 0xFA);  t2.limb[5] = VZPERM(0x55, t0.limb[5], 0xFA);
    t2.limb[6] = VZPERM(0x55, t0.limb[6], 0xFA);  t2.limb[7] = VZPERM(0x55, t0.limb[7], 0xFA);
    t2.limb[8] = VZPERM(0x55, t0.limb[8], 0xFA);  t2.limb[9] = VZPERM(0x55, t0.limb[9], 0xFA);
    t2.limb[10] = VZPERM(0x55, t0.limb[10], 0xFA);  t2.limb[11] = VZPERM(0x55, t0.limb[11], 0xFA);
    t2.limb[12] = VZPERM(0x55, t0.limb[12], 0xFA);  t2.limb[13] = VZPERM(0x55, t0.limb[13], 0xFA);
    t2.limb[14] = VZPERM(0x55, t0.limb[14], 0xFA);  t2.limb[15] = VZPERM(0x55, t0.limb[15], 0xFA);
    t2.limb[16] = VZPERM(0x55, t0.limb[16], 0xFA);

    fp_mixaddsub_8x1w(r, &t1, &t2);
}

#undef FP2_2X4X1W_IM_MASK

/* Branchless reduction from [0,4p) to [0,2p), with fully carried limbs. */
static void
fp4_cond_sub_2p(fp4_t *r)
{
    fp4_t diff;
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        const int hi = i + FP51_PACKED_WORDS;
        const uint64_t p_hi = hi < FP51_LIMBS ? P51_X2[hi] : 0;
        const __m512i two_p = VSET(p_hi, P51_X2[i], p_hi, P51_X2[i],
                                  p_hi, P51_X2[i], p_hi, P51_X2[i]);
        diff.zmm[i] = VSUB(r->zmm[i], two_p);
    }
    const __mmask8 keep = mp_carry4x2w(&diff);
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        r->zmm[i] = VMBLEND(keep, diff.zmm[i], r->zmm[i]);
    }
}

void
fp2_mul2p_2x2x2w(fp4_t *r, const fp4_t *x, const fp4_t *y)
{
    /* x=a+bi, y=c+di: xy=(ac-bd)+(ad+bc)i.
     * Each component spans a low/high limb lane pair. In component order,
     * aa=(a,a), bb=(b,b), dc=(d,c); p0=(ac,ad), p1=(bd,bc).
     * M_SUM selects the ad+bc component; the other component is ac-bd.
     * Combine product limbs and IFMA high halves before signed REDC. */

    __m512i r0;
    __m512i r1;

    /* x<2p, y<4p: each signed term <8p^2, imaginary sum <16p^2<pR. */
    fp4_t aa, bb, dc;
    __m512i p0[FP51_PRODUCT_LIMBS], p1[FP51_PRODUCT_LIMBS];
    __m512i h0[FP51_PRODUCT_HIGH_LIMBS], h1[FP51_PRODUCT_HIGH_LIMBS];
    const __mmask8 M_SUM = 0xCC;

    /* Replicate a and b and exchange the c/d component pairs. */
    aa.zmm[0] = VPERM(x->zmm[0], 0x44);  aa.zmm[1] = VPERM(x->zmm[1], 0x44);
    aa.zmm[2] = VPERM(x->zmm[2], 0x44);  aa.zmm[3] = VPERM(x->zmm[3], 0x44);
    aa.zmm[4] = VPERM(x->zmm[4], 0x44);  aa.zmm[5] = VPERM(x->zmm[5], 0x44);
    aa.zmm[6] = VPERM(x->zmm[6], 0x44);  aa.zmm[7] = VPERM(x->zmm[7], 0x44);
    aa.zmm[8] = VPERM(x->zmm[8], 0x44);

    bb.zmm[0] = VPERM(x->zmm[0], 0xEE);  bb.zmm[1] = VPERM(x->zmm[1], 0xEE);
    bb.zmm[2] = VPERM(x->zmm[2], 0xEE);  bb.zmm[3] = VPERM(x->zmm[3], 0xEE);
    bb.zmm[4] = VPERM(x->zmm[4], 0xEE);  bb.zmm[5] = VPERM(x->zmm[5], 0xEE);
    bb.zmm[6] = VPERM(x->zmm[6], 0xEE);  bb.zmm[7] = VPERM(x->zmm[7], 0xEE);
    bb.zmm[8] = VPERM(x->zmm[8], 0xEE);

    dc.zmm[0] = VPERM(y->zmm[0], 0x4E);  dc.zmm[1] = VPERM(y->zmm[1], 0x4E);
    dc.zmm[2] = VPERM(y->zmm[2], 0x4E);  dc.zmm[3] = VPERM(y->zmm[3], 0x4E);
    dc.zmm[4] = VPERM(y->zmm[4], 0x4E);  dc.zmm[5] = VPERM(y->zmm[5], 0x4E);
    dc.zmm[6] = VPERM(y->zmm[6], 0x4E);  dc.zmm[7] = VPERM(y->zmm[7], 0x4E);
    dc.zmm[8] = VPERM(y->zmm[8], 0x4E);

    fp4_product_raw(p0, h0, &aa, y);
    fp4_product_raw(p1, h1, &bb, &dc);

    /* p0 <- (ac-bd,ad+bc), preserving the product-domain representation. */
    r0 = VSUB(p0[0], p1[0]);  r1 = VADD(p0[0], p1[0]);  p0[0] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[1], p1[1]);  r1 = VADD(p0[1], p1[1]);  p0[1] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[2], p1[2]);  r1 = VADD(p0[2], p1[2]);  p0[2] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[3], p1[3]);  r1 = VADD(p0[3], p1[3]);  p0[3] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[4], p1[4]);  r1 = VADD(p0[4], p1[4]);  p0[4] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[5], p1[5]);  r1 = VADD(p0[5], p1[5]);  p0[5] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[6], p1[6]);  r1 = VADD(p0[6], p1[6]);  p0[6] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[7], p1[7]);  r1 = VADD(p0[7], p1[7]);  p0[7] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[8], p1[8]);  r1 = VADD(p0[8], p1[8]);  p0[8] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[9], p1[9]);  r1 = VADD(p0[9], p1[9]);  p0[9] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[10], p1[10]);  r1 = VADD(p0[10], p1[10]);  p0[10] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[11], p1[11]);  r1 = VADD(p0[11], p1[11]);  p0[11] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[12], p1[12]);  r1 = VADD(p0[12], p1[12]);  p0[12] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[13], p1[13]);  r1 = VADD(p0[13], p1[13]);  p0[13] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[14], p1[14]);  r1 = VADD(p0[14], p1[14]);  p0[14] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[15], p1[15]);  r1 = VADD(p0[15], p1[15]);  p0[15] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[16], p1[16]);  r1 = VADD(p0[16], p1[16]);  p0[16] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[17], p1[17]);  r1 = VADD(p0[17], p1[17]);  p0[17] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[18], p1[18]);  r1 = VADD(p0[18], p1[18]);  p0[18] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[19], p1[19]);  r1 = VADD(p0[19], p1[19]);  p0[19] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[20], p1[20]);  r1 = VADD(p0[20], p1[20]);  p0[20] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[21], p1[21]);  r1 = VADD(p0[21], p1[21]);  p0[21] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[22], p1[22]);  r1 = VADD(p0[22], p1[22]);  p0[22] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[23], p1[23]);  r1 = VADD(p0[23], p1[23]);  p0[23] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[24], p1[24]);  r1 = VADD(p0[24], p1[24]);  p0[24] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[25], p1[25]);  r1 = VADD(p0[25], p1[25]);  p0[25] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[26], p1[26]);  r1 = VADD(p0[26], p1[26]);  p0[26] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[27], p1[27]);  r1 = VADD(p0[27], p1[27]);  p0[27] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[28], p1[28]);  r1 = VADD(p0[28], p1[28]);  p0[28] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[29], p1[29]);  r1 = VADD(p0[29], p1[29]);  p0[29] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[30], p1[30]);  r1 = VADD(p0[30], p1[30]);  p0[30] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[31], p1[31]);  r1 = VADD(p0[31], p1[31]);  p0[31] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[32], p1[32]);  r1 = VADD(p0[32], p1[32]);  p0[32] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[33], p1[33]);  r1 = VADD(p0[33], p1[33]);  p0[33] = VMBLEND(M_SUM, r0, r1);
    r0 = VSUB(p0[34], p1[34]);  r1 = VADD(p0[34], p1[34]);  p0[34] = VMBLEND(M_SUM, r0, r1);
    /* Fold the matching high halves into the next product limbs. */
    r0 = VSUB(h0[0], h1[0]);  r1 = VADD(h0[0], h1[0]);
    h0[0] = VMBLEND(M_SUM, r0, r1);  p0[1] = VADD(p0[1], h0[0]);
    r0 = VSUB(h0[1], h1[1]);  r1 = VADD(h0[1], h1[1]);
    h0[1] = VMBLEND(M_SUM, r0, r1);  p0[2] = VADD(p0[2], h0[1]);
    r0 = VSUB(h0[2], h1[2]);  r1 = VADD(h0[2], h1[2]);
    h0[2] = VMBLEND(M_SUM, r0, r1);  p0[3] = VADD(p0[3], h0[2]);
    r0 = VSUB(h0[3], h1[3]);  r1 = VADD(h0[3], h1[3]);
    h0[3] = VMBLEND(M_SUM, r0, r1);  p0[4] = VADD(p0[4], h0[3]);
    r0 = VSUB(h0[4], h1[4]);  r1 = VADD(h0[4], h1[4]);
    h0[4] = VMBLEND(M_SUM, r0, r1);  p0[5] = VADD(p0[5], h0[4]);
    r0 = VSUB(h0[5], h1[5]);  r1 = VADD(h0[5], h1[5]);
    h0[5] = VMBLEND(M_SUM, r0, r1);  p0[6] = VADD(p0[6], h0[5]);
    r0 = VSUB(h0[6], h1[6]);  r1 = VADD(h0[6], h1[6]);
    h0[6] = VMBLEND(M_SUM, r0, r1);  p0[7] = VADD(p0[7], h0[6]);
    r0 = VSUB(h0[7], h1[7]);  r1 = VADD(h0[7], h1[7]);
    h0[7] = VMBLEND(M_SUM, r0, r1);  p0[8] = VADD(p0[8], h0[7]);
    r0 = VSUB(h0[8], h1[8]);  r1 = VADD(h0[8], h1[8]);
    h0[8] = VMBLEND(M_SUM, r0, r1);  p0[9] = VADD(p0[9], h0[8]);
    r0 = VSUB(h0[9], h1[9]);  r1 = VADD(h0[9], h1[9]);
    h0[9] = VMBLEND(M_SUM, r0, r1);  p0[10] = VADD(p0[10], h0[9]);
    r0 = VSUB(h0[10], h1[10]);  r1 = VADD(h0[10], h1[10]);
    h0[10] = VMBLEND(M_SUM, r0, r1);  p0[11] = VADD(p0[11], h0[10]);
    r0 = VSUB(h0[11], h1[11]);  r1 = VADD(h0[11], h1[11]);
    h0[11] = VMBLEND(M_SUM, r0, r1);  p0[12] = VADD(p0[12], h0[11]);
    r0 = VSUB(h0[12], h1[12]);  r1 = VADD(h0[12], h1[12]);
    h0[12] = VMBLEND(M_SUM, r0, r1);  p0[13] = VADD(p0[13], h0[12]);
    r0 = VSUB(h0[13], h1[13]);  r1 = VADD(h0[13], h1[13]);
    h0[13] = VMBLEND(M_SUM, r0, r1);  p0[14] = VADD(p0[14], h0[13]);
    r0 = VSUB(h0[14], h1[14]);  r1 = VADD(h0[14], h1[14]);
    h0[14] = VMBLEND(M_SUM, r0, r1);  p0[15] = VADD(p0[15], h0[14]);
    r0 = VSUB(h0[15], h1[15]);  r1 = VADD(h0[15], h1[15]);
    h0[15] = VMBLEND(M_SUM, r0, r1);  p0[16] = VADD(p0[16], h0[15]);
    r0 = VSUB(h0[16], h1[16]);  r1 = VADD(h0[16], h1[16]);
    h0[16] = VMBLEND(M_SUM, r0, r1);  p0[17] = VADD(p0[17], h0[16]);
    r0 = VSUB(h0[17], h1[17]);  r1 = VADD(h0[17], h1[17]);
    h0[17] = VMBLEND(M_SUM, r0, r1);  p0[18] = VADD(p0[18], h0[17]);
    r0 = VSUB(h0[18], h1[18]);  r1 = VADD(h0[18], h1[18]);
    h0[18] = VMBLEND(M_SUM, r0, r1);  p0[19] = VADD(p0[19], h0[18]);
    r0 = VSUB(h0[19], h1[19]);  r1 = VADD(h0[19], h1[19]);
    h0[19] = VMBLEND(M_SUM, r0, r1);  p0[20] = VADD(p0[20], h0[19]);
    r0 = VSUB(h0[20], h1[20]);  r1 = VADD(h0[20], h1[20]);
    h0[20] = VMBLEND(M_SUM, r0, r1);  p0[21] = VADD(p0[21], h0[20]);
    r0 = VSUB(h0[21], h1[21]);  r1 = VADD(h0[21], h1[21]);
    h0[21] = VMBLEND(M_SUM, r0, r1);  p0[22] = VADD(p0[22], h0[21]);
    r0 = VSUB(h0[22], h1[22]);  r1 = VADD(h0[22], h1[22]);
    h0[22] = VMBLEND(M_SUM, r0, r1);  p0[23] = VADD(p0[23], h0[22]);
    r0 = VSUB(h0[23], h1[23]);  r1 = VADD(h0[23], h1[23]);
    h0[23] = VMBLEND(M_SUM, r0, r1);  p0[24] = VADD(p0[24], h0[23]);
    r0 = VSUB(h0[24], h1[24]);  r1 = VADD(h0[24], h1[24]);
    h0[24] = VMBLEND(M_SUM, r0, r1);  p0[25] = VADD(p0[25], h0[24]);
    r0 = VSUB(h0[25], h1[25]);  r1 = VADD(h0[25], h1[25]);
    h0[25] = VMBLEND(M_SUM, r0, r1);  p0[26] = VADD(p0[26], h0[25]);
    r0 = VSUB(h0[26], h1[26]);  r1 = VADD(h0[26], h1[26]);
    h0[26] = VMBLEND(M_SUM, r0, r1);  p0[27] = VADD(p0[27], h0[26]);
    r0 = VSUB(h0[27], h1[27]);  r1 = VADD(h0[27], h1[27]);
    h0[27] = VMBLEND(M_SUM, r0, r1);  p0[28] = VADD(p0[28], h0[27]);
    r0 = VSUB(h0[28], h1[28]);  r1 = VADD(h0[28], h1[28]);
    h0[28] = VMBLEND(M_SUM, r0, r1);  p0[29] = VADD(p0[29], h0[28]);
    r0 = VSUB(h0[29], h1[29]);  r1 = VADD(h0[29], h1[29]);
    h0[29] = VMBLEND(M_SUM, r0, r1);  p0[30] = VADD(p0[30], h0[29]);
    r0 = VSUB(h0[30], h1[30]);  r1 = VADD(h0[30], h1[30]);
    h0[30] = VMBLEND(M_SUM, r0, r1);  p0[31] = VADD(p0[31], h0[30]);
    r0 = VSUB(h0[31], h1[31]);  r1 = VADD(h0[31], h1[31]);
    h0[31] = VMBLEND(M_SUM, r0, r1);  p0[32] = VADD(p0[32], h0[31]);
    r0 = VSUB(h0[32], h1[32]);  r1 = VADD(h0[32], h1[32]);
    h0[32] = VMBLEND(M_SUM, r0, r1);  p0[33] = VADD(p0[33], h0[32]);
    fp4_rdcsgn(r, p0);
}

void
fp2_mul_2x2x2w(fp4_t *r, const fp4_t *a, const fp4_t *b)
{
    fp4_t bounded = *a;
    fp4_cond_sub_2p(&bounded);
    fp2_mul2p_2x2x2w(r, &bounded, b);
}

void
fp2_sqr_2x2x2w(fp4_t *r, const fp4_t *a)
{
    fp4_t sum, diff;

    /* AVXSIKE square: (a0+a1)(a0-a1+4p) | (2a0)*a1.
     * Bias only the real-product lanes. Inputs <4p give operands <8p;
     * signed carry handles the per-limb subtraction without scalar borrows.
     */
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        const int hi = i + FP51_PACKED_WORDS;
        const uint64_t p_hi = hi < FP51_LIMBS ? P51_X4[hi] : 0;
        const __m512i four_p = VSET(0, 0, p_hi, P51_X4[i], 0, 0, p_hi, P51_X4[i]);
        const __m512i real = VPERM(a->zmm[i], 0x44);
        const __m512i swap = VPERM(a->zmm[i], 0x4E);
        const __m512i imag = VZPERM(0x33, a->zmm[i], 0xEE);
        sum.zmm[i] = VADD(real, swap);
        diff.zmm[i] = VADD(VSUB(a->zmm[i], imag), four_p);
    }
    (void)mp_carry4x2w(&sum);
    (void)mp_carry4x2w(&diff);
    fp4_mont_mul(r, &sum, &diff);
    /* The biased numerator is <64p^2. Since R/p >27, REDC is <4p;
     * one subtraction of 2p establishes the packed Fp2 output contract. */
    fp4_cond_sub_2p(r);
}

/* Vector layout boundaries. Scalar arithmetic uses fp_t/fp2_t and ASM. */
static uint64_t
fp51_sub_limbs(fp_vec_t *x, const fp_vec_t *y, const uint64_t z[FP51_LIMBS])
{
    uint64_t borrow = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        const uint64_t yi = (*y)[i];
        const uint64_t zi = z[i] + borrow;
        const uint64_t next_borrow = (yi < zi) | ((zi == 0) & borrow);

        (*x)[i] = (yi - zi) & FP51_MASK;
        borrow = next_borrow;
    }
    return borrow;
}

static void
fp51_cond_sub_p(fp_vec_t *x)
{
    fp_vec_t t;
    const uint64_t borrow = fp51_sub_limbs(&t, x, P51);
    const uint64_t use_diff = (uint64_t)0 - (borrow ^ 1u);

    for (int i = 0; i < FP51_LIMBS; i++) {
        (*x)[i] = (t[i] & use_diff) | ((*x)[i] & ~use_diff);
    }
}

static void
fp51_carry(fp_vec_t *x)
{
    __uint128_t carry = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        carry += (*x)[i];
        (*x)[i] = (uint64_t)carry & FP51_MASK;
        carry >>= FP51_RADIX;
    }
}

void
mp_51to64(fp_t *dst, const fp_vec_t *src)
{
    fp_vec_t t;
    memcpy(t, *src, sizeof(t));
    fp51_carry(&t);
    __uint128_t acc = 0;
    unsigned acc_bits = 0;
    unsigned out = 0;

    for (unsigned i = 0; i < FP51_LIMBS; i++) {
        acc |= ((__uint128_t)t[i]) << acc_bits;
        acc_bits += FP51_RADIX;

        while (acc_bits >= 64 && out < NWORDS_FIELD) {
            (*dst)[out++] = (uint64_t)acc;
            acc >>= 64;
            acc_bits -= 64;
        }
    }

    while (out < NWORDS_FIELD) {
        (*dst)[out++] = (uint64_t)acc;
        acc >>= 64;
    }
    // Scan the possibly lazy full-width value, with a canonical multiplicand.
    fp_mul(dst, (const fp_t *)&montRdiv51, dst);
}

void
mp_64to51(fp_vec_t *dst, const fp_t *src)
{
    fp_t tmp;
    __uint128_t acc = 0;
    unsigned acc_bits = 0;
    unsigned out = 0;

    fp_mul(&tmp, src, (const fp_t *)&montRmul51);
    for (unsigned i = 0; i < NWORDS_FIELD; i++) {
        acc |= ((__uint128_t)tmp[i]) << acc_bits;
        acc_bits += 64;

        while (acc_bits >= FP51_RADIX && out < FP51_LIMBS) {
            (*dst)[out++] = (uint64_t)acc & FP51_MASK;
            acc >>= FP51_RADIX;
            acc_bits -= FP51_RADIX;
        }
    }

    while (out < FP51_LIMBS) {
        (*dst)[out++] = (uint64_t)acc & FP51_MASK;
        acc >>= FP51_RADIX;
    }
}

void
fp2_51to64(fp2_t *dst, const fp2_vec_t *src)
{
    mp_51to64(&dst->re, &src->re);
    mp_51to64(&dst->im, &src->im);
}

void
fp2_64to51(fp2_vec_t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

void
fp2_vec_select(fp2_vec_t *x, const fp2_vec_t *a, const fp2_vec_t *b, uint32_t ctl)
{
    const uint64_t mask = (uint64_t)0 - (uint64_t)(ctl & 1u);

    for (size_t i = 0; i < FP51_LIMBS; i++) {
        x->re[i] = a->re[i] ^ ((a->re[i] ^ b->re[i]) & mask);
        x->im[i] = a->im[i] ^ ((a->im[i] ^ b->im[i]) & mask);
    }
}

void
fp2_vec_normalize(fp2_vec_t *x)
{
    /* Canonicalize components below 3p after carrying. */
    fp51_carry(&x->re);
    fp51_cond_sub_p(&x->re);
    fp51_cond_sub_p(&x->re);
    fp51_carry(&x->im);
    fp51_cond_sub_p(&x->im);
    fp51_cond_sub_p(&x->im);
}

uint32_t
fp2_vec_is_zero(const fp2_vec_t *x)
{
    fp2_t a;
    fp2_51to64(&a, x);
    return fp2_is_zero(&a);
}

// ============================================================================
// Alternative multiplication paths: no production callers; just used for comparison.
// These implementations and their private helpers are exercised by benchmarks/tests.
// ============================================================================

__attribute__((always_inline)) static inline void
fp8_mp_dblsubfast_8x1w(__m512i r[FP51_PRODUCT_LIMBS], const __m512i a[FP51_PRODUCT_LIMBS], const __m512i b[FP51_PRODUCT_LIMBS])
{
    r[0] = VSUB(r[0], VADD(a[0], b[0]));  r[1] = VSUB(r[1], VADD(a[1], b[1]));
    r[2] = VSUB(r[2], VADD(a[2], b[2]));  r[3] = VSUB(r[3], VADD(a[3], b[3]));
    r[4] = VSUB(r[4], VADD(a[4], b[4]));  r[5] = VSUB(r[5], VADD(a[5], b[5]));
    r[6] = VSUB(r[6], VADD(a[6], b[6]));  r[7] = VSUB(r[7], VADD(a[7], b[7]));
    r[8] = VSUB(r[8], VADD(a[8], b[8]));  r[9] = VSUB(r[9], VADD(a[9], b[9]));
    r[10] = VSUB(r[10], VADD(a[10], b[10]));  r[11] = VSUB(r[11], VADD(a[11], b[11]));
    r[12] = VSUB(r[12], VADD(a[12], b[12]));  r[13] = VSUB(r[13], VADD(a[13], b[13]));
    r[14] = VSUB(r[14], VADD(a[14], b[14]));  r[15] = VSUB(r[15], VADD(a[15], b[15]));
    r[16] = VSUB(r[16], VADD(a[16], b[16]));  r[17] = VSUB(r[17], VADD(a[17], b[17]));
    r[18] = VSUB(r[18], VADD(a[18], b[18]));  r[19] = VSUB(r[19], VADD(a[19], b[19]));
    r[20] = VSUB(r[20], VADD(a[20], b[20]));  r[21] = VSUB(r[21], VADD(a[21], b[21]));
    r[22] = VSUB(r[22], VADD(a[22], b[22]));  r[23] = VSUB(r[23], VADD(a[23], b[23]));
    r[24] = VSUB(r[24], VADD(a[24], b[24]));  r[25] = VSUB(r[25], VADD(a[25], b[25]));
    r[26] = VSUB(r[26], VADD(a[26], b[26]));  r[27] = VSUB(r[27], VADD(a[27], b[27]));
    r[28] = VSUB(r[28], VADD(a[28], b[28]));  r[29] = VSUB(r[29], VADD(a[29], b[29]));
    r[30] = VSUB(r[30], VADD(a[30], b[30]));  r[31] = VSUB(r[31], VADD(a[31], b[31]));
    r[32] = VSUB(r[32], VADD(a[32], b[32]));  r[33] = VSUB(r[33], VADD(a[33], b[33]));
    r[34] = VZERO;
}

__attribute__((always_inline)) static inline void
fp8_mp_subaddfast_8x1w(__m512i r[FP51_PRODUCT_LIMBS], const __m512i a[FP51_PRODUCT_LIMBS], const __m512i b[FP51_PRODUCT_LIMBS])
{
    __m512i r0, r1, r2, r3, r4;
    __m512i r5, r6, r7, r8, r9;
    __m512i r10, r11, r12, r13, r14;
    __m512i r15, r16, r17, r18, r19;
    __m512i r20, r21, r22, r23, r24;
    __m512i r25, r26, r27, r28, r29;
    __m512i r30, r31, r32, r33, smask;

    r0 = VSUB(a[0], b[0]);  r1 = VSUB(a[1], b[1]);  r2 = VSUB(a[2], b[2]);
    r3 = VSUB(a[3], b[3]);  r4 = VSUB(a[4], b[4]);  r5 = VSUB(a[5], b[5]);
    r6 = VSUB(a[6], b[6]);  r7 = VSUB(a[7], b[7]);  r8 = VSUB(a[8], b[8]);
    r9 = VSUB(a[9], b[9]);  r10 = VSUB(a[10], b[10]);  r11 = VSUB(a[11], b[11]);
    r12 = VSUB(a[12], b[12]);  r13 = VSUB(a[13], b[13]);  r14 = VSUB(a[14], b[14]);
    r15 = VSUB(a[15], b[15]);  r16 = VSUB(a[16], b[16]);  r17 = VSUB(a[17], b[17]);
    r18 = VSUB(a[18], b[18]);  r19 = VSUB(a[19], b[19]);  r20 = VSUB(a[20], b[20]);
    r21 = VSUB(a[21], b[21]);  r22 = VSUB(a[22], b[22]);  r23 = VSUB(a[23], b[23]);
    r24 = VSUB(a[24], b[24]);  r25 = VSUB(a[25], b[25]);  r26 = VSUB(a[26], b[26]);
    r27 = VSUB(a[27], b[27]);  r28 = VSUB(a[28], b[28]);  r29 = VSUB(a[29], b[29]);
    r30 = VSUB(a[30], b[30]);  r31 = VSUB(a[31], b[31]);  r32 = VSUB(a[32], b[32]);
    r33 = VSUB(a[33], b[33]);

    r1 = VADD(r1, VSRA(r0, FP51_RADIX));  r0 = VAND(r0, FP51_VEC_MASK);
    r2 = VADD(r2, VSRA(r1, FP51_RADIX));  r1 = VAND(r1, FP51_VEC_MASK);
    r3 = VADD(r3, VSRA(r2, FP51_RADIX));  r2 = VAND(r2, FP51_VEC_MASK);
    r4 = VADD(r4, VSRA(r3, FP51_RADIX));  r3 = VAND(r3, FP51_VEC_MASK);
    r5 = VADD(r5, VSRA(r4, FP51_RADIX));  r4 = VAND(r4, FP51_VEC_MASK);
    r6 = VADD(r6, VSRA(r5, FP51_RADIX));  r5 = VAND(r5, FP51_VEC_MASK);
    r7 = VADD(r7, VSRA(r6, FP51_RADIX));  r6 = VAND(r6, FP51_VEC_MASK);
    r8 = VADD(r8, VSRA(r7, FP51_RADIX));  r7 = VAND(r7, FP51_VEC_MASK);
    r9 = VADD(r9, VSRA(r8, FP51_RADIX));  r8 = VAND(r8, FP51_VEC_MASK);
    r10 = VADD(r10, VSRA(r9, FP51_RADIX));  r9 = VAND(r9, FP51_VEC_MASK);
    r11 = VADD(r11, VSRA(r10, FP51_RADIX));  r10 = VAND(r10, FP51_VEC_MASK);
    r12 = VADD(r12, VSRA(r11, FP51_RADIX));  r11 = VAND(r11, FP51_VEC_MASK);
    r13 = VADD(r13, VSRA(r12, FP51_RADIX));  r12 = VAND(r12, FP51_VEC_MASK);
    r14 = VADD(r14, VSRA(r13, FP51_RADIX));  r13 = VAND(r13, FP51_VEC_MASK);
    r15 = VADD(r15, VSRA(r14, FP51_RADIX));  r14 = VAND(r14, FP51_VEC_MASK);
    r16 = VADD(r16, VSRA(r15, FP51_RADIX));  r15 = VAND(r15, FP51_VEC_MASK);
    r17 = VADD(r17, VSRA(r16, FP51_RADIX));  r16 = VAND(r16, FP51_VEC_MASK);
    r18 = VADD(r18, VSRA(r17, FP51_RADIX));  r17 = VAND(r17, FP51_VEC_MASK);
    r19 = VADD(r19, VSRA(r18, FP51_RADIX));  r18 = VAND(r18, FP51_VEC_MASK);
    r20 = VADD(r20, VSRA(r19, FP51_RADIX));  r19 = VAND(r19, FP51_VEC_MASK);
    r21 = VADD(r21, VSRA(r20, FP51_RADIX));  r20 = VAND(r20, FP51_VEC_MASK);
    r22 = VADD(r22, VSRA(r21, FP51_RADIX));  r21 = VAND(r21, FP51_VEC_MASK);
    r23 = VADD(r23, VSRA(r22, FP51_RADIX));  r22 = VAND(r22, FP51_VEC_MASK);
    r24 = VADD(r24, VSRA(r23, FP51_RADIX));  r23 = VAND(r23, FP51_VEC_MASK);
    r25 = VADD(r25, VSRA(r24, FP51_RADIX));  r24 = VAND(r24, FP51_VEC_MASK);
    r26 = VADD(r26, VSRA(r25, FP51_RADIX));  r25 = VAND(r25, FP51_VEC_MASK);
    r27 = VADD(r27, VSRA(r26, FP51_RADIX));  r26 = VAND(r26, FP51_VEC_MASK);
    r28 = VADD(r28, VSRA(r27, FP51_RADIX));  r27 = VAND(r27, FP51_VEC_MASK);
    r29 = VADD(r29, VSRA(r28, FP51_RADIX));  r28 = VAND(r28, FP51_VEC_MASK);
    r30 = VADD(r30, VSRA(r29, FP51_RADIX));  r29 = VAND(r29, FP51_VEC_MASK);
    r31 = VADD(r31, VSRA(r30, FP51_RADIX));  r30 = VAND(r30, FP51_VEC_MASK);
    r32 = VADD(r32, VSRA(r31, FP51_RADIX));  r31 = VAND(r31, FP51_VEC_MASK);
    r33 = VADD(r33, VSRA(r32, FP51_RADIX));  r32 = VAND(r32, FP51_VEC_MASK);
    smask = VSRA(r33, 63);
    r17 = VADD(r17, VAND(VSET1(P51[0]), smask));
    r18 = VADD(r18, VAND(VSET1(P51[1]), smask));
    r19 = VADD(r19, VAND(VSET1(P51[2]), smask));
    r20 = VADD(r20, VAND(VSET1(P51[3]), smask));
    r21 = VADD(r21, VAND(VSET1(P51[4]), smask));
    r22 = VADD(r22, VAND(VSET1(P51[5]), smask));
    r23 = VADD(r23, VAND(VSET1(P51[6]), smask));
    r24 = VADD(r24, VAND(VSET1(P51[7]), smask));
    r25 = VADD(r25, VAND(VSET1(P51[8]), smask));
    r26 = VADD(r26, VAND(VSET1(P51[9]), smask));
    r27 = VADD(r27, VAND(VSET1(P51[10]), smask));
    r28 = VADD(r28, VAND(VSET1(P51[11]), smask));
    r29 = VADD(r29, VAND(VSET1(P51[12]), smask));
    r30 = VADD(r30, VAND(VSET1(P51[13]), smask));
    r31 = VADD(r31, VAND(VSET1(P51[14]), smask));
    r32 = VADD(r32, VAND(VSET1(P51[15]), smask));
    r33 = VADD(r33, VAND(VSET1(P51[16]), smask));

    r[0] = r0;  r[1] = r1;  r[2] = r2;  r[3] = r3;  r[4] = r4;
    r[5] = r5;  r[6] = r6;  r[7] = r7;  r[8] = r8;  r[9] = r9;
    r[10] = r10;  r[11] = r11;  r[12] = r12;  r[13] = r13;  r[14] = r14;
    r[15] = r15;  r[16] = r16;  r[17] = r17;  r[18] = r18;  r[19] = r19;
    r[20] = r20;  r[21] = r21;  r[22] = r22;  r[23] = r23;  r[24] = r24;
    r[25] = r25;  r[26] = r26;  r[27] = r27;  r[28] = r28;  r[29] = r29;
    r[30] = r30;  r[31] = r31;  r[32] = r32;  r[33] = r33;
    r[34] = VZERO;
}

__attribute__((always_inline)) static inline void
fp8_mp_mixaddsub_8x1w(__m512i r[FP51_PRODUCT_LIMBS], const __m512i a[FP51_PRODUCT_LIMBS], const __m512i b[FP51_PRODUCT_LIMBS])
{
    __m512i r0, r1, r2, r3, r4;
    __m512i r5, r6, r7, r8, r9;
    __m512i r10, r11, r12, r13, r14;
    __m512i r15, r16, r17, r18, r19;
    __m512i r20, r21, r22, r23, r24;
    __m512i r25, r26, r27, r28, r29;
    __m512i r30, r31, r32, r33, smask;
    __m512i t0, t1, t2, t3, t4;
    __m512i t5, t6, t7, t8, t9;
    __m512i t10, t11, t12, t13, t14;
    __m512i t15, t16, t17, t18, t19;
    __m512i t20, t21, t22, t23, t24;
    __m512i t25, t26, t27, t28, t29;
    __m512i t30, t31, t32, t33;

    r0 = VMSUB(a[0], MASK_LO, a[0], b[0]);  r1 = VMSUB(a[1], MASK_LO, a[1], b[1]);
    r2 = VMSUB(a[2], MASK_LO, a[2], b[2]);  r3 = VMSUB(a[3], MASK_LO, a[3], b[3]);
    r4 = VMSUB(a[4], MASK_LO, a[4], b[4]);  r5 = VMSUB(a[5], MASK_LO, a[5], b[5]);
    r6 = VMSUB(a[6], MASK_LO, a[6], b[6]);  r7 = VMSUB(a[7], MASK_LO, a[7], b[7]);
    r8 = VMSUB(a[8], MASK_LO, a[8], b[8]);  r9 = VMSUB(a[9], MASK_LO, a[9], b[9]);
    r10 = VMSUB(a[10], MASK_LO, a[10], b[10]);  r11 = VMSUB(a[11], MASK_LO, a[11], b[11]);
    r12 = VMSUB(a[12], MASK_LO, a[12], b[12]);  r13 = VMSUB(a[13], MASK_LO, a[13], b[13]);
    r14 = VMSUB(a[14], MASK_LO, a[14], b[14]);  r15 = VMSUB(a[15], MASK_LO, a[15], b[15]);
    r16 = VMSUB(a[16], MASK_LO, a[16], b[16]);  r17 = VMSUB(a[17], MASK_LO, a[17], b[17]);
    r18 = VMSUB(a[18], MASK_LO, a[18], b[18]);  r19 = VMSUB(a[19], MASK_LO, a[19], b[19]);
    r20 = VMSUB(a[20], MASK_LO, a[20], b[20]);  r21 = VMSUB(a[21], MASK_LO, a[21], b[21]);
    r22 = VMSUB(a[22], MASK_LO, a[22], b[22]);  r23 = VMSUB(a[23], MASK_LO, a[23], b[23]);
    r24 = VMSUB(a[24], MASK_LO, a[24], b[24]);  r25 = VMSUB(a[25], MASK_LO, a[25], b[25]);
    r26 = VMSUB(a[26], MASK_LO, a[26], b[26]);  r27 = VMSUB(a[27], MASK_LO, a[27], b[27]);
    r28 = VMSUB(a[28], MASK_LO, a[28], b[28]);  r29 = VMSUB(a[29], MASK_LO, a[29], b[29]);
    r30 = VMSUB(a[30], MASK_LO, a[30], b[30]);  r31 = VMSUB(a[31], MASK_LO, a[31], b[31]);
    r32 = VMSUB(a[32], MASK_LO, a[32], b[32]);  r33 = VMSUB(a[33], MASK_LO, a[33], b[33]);

    r1 = VADD(r1, VSRA(r0, FP51_RADIX));  r0 = VAND(r0, FP51_VEC_MASK);
    r2 = VADD(r2, VSRA(r1, FP51_RADIX));  r1 = VAND(r1, FP51_VEC_MASK);
    r3 = VADD(r3, VSRA(r2, FP51_RADIX));  r2 = VAND(r2, FP51_VEC_MASK);
    r4 = VADD(r4, VSRA(r3, FP51_RADIX));  r3 = VAND(r3, FP51_VEC_MASK);
    r5 = VADD(r5, VSRA(r4, FP51_RADIX));  r4 = VAND(r4, FP51_VEC_MASK);
    r6 = VADD(r6, VSRA(r5, FP51_RADIX));  r5 = VAND(r5, FP51_VEC_MASK);
    r7 = VADD(r7, VSRA(r6, FP51_RADIX));  r6 = VAND(r6, FP51_VEC_MASK);
    r8 = VADD(r8, VSRA(r7, FP51_RADIX));  r7 = VAND(r7, FP51_VEC_MASK);
    r9 = VADD(r9, VSRA(r8, FP51_RADIX));  r8 = VAND(r8, FP51_VEC_MASK);
    r10 = VADD(r10, VSRA(r9, FP51_RADIX));  r9 = VAND(r9, FP51_VEC_MASK);
    r11 = VADD(r11, VSRA(r10, FP51_RADIX));  r10 = VAND(r10, FP51_VEC_MASK);
    r12 = VADD(r12, VSRA(r11, FP51_RADIX));  r11 = VAND(r11, FP51_VEC_MASK);
    r13 = VADD(r13, VSRA(r12, FP51_RADIX));  r12 = VAND(r12, FP51_VEC_MASK);
    r14 = VADD(r14, VSRA(r13, FP51_RADIX));  r13 = VAND(r13, FP51_VEC_MASK);
    r15 = VADD(r15, VSRA(r14, FP51_RADIX));  r14 = VAND(r14, FP51_VEC_MASK);
    r16 = VADD(r16, VSRA(r15, FP51_RADIX));  r15 = VAND(r15, FP51_VEC_MASK);
    r17 = VADD(r17, VSRA(r16, FP51_RADIX));  r16 = VAND(r16, FP51_VEC_MASK);
    r18 = VADD(r18, VSRA(r17, FP51_RADIX));  r17 = VAND(r17, FP51_VEC_MASK);
    r19 = VADD(r19, VSRA(r18, FP51_RADIX));  r18 = VAND(r18, FP51_VEC_MASK);
    r20 = VADD(r20, VSRA(r19, FP51_RADIX));  r19 = VAND(r19, FP51_VEC_MASK);
    r21 = VADD(r21, VSRA(r20, FP51_RADIX));  r20 = VAND(r20, FP51_VEC_MASK);
    r22 = VADD(r22, VSRA(r21, FP51_RADIX));  r21 = VAND(r21, FP51_VEC_MASK);
    r23 = VADD(r23, VSRA(r22, FP51_RADIX));  r22 = VAND(r22, FP51_VEC_MASK);
    r24 = VADD(r24, VSRA(r23, FP51_RADIX));  r23 = VAND(r23, FP51_VEC_MASK);
    r25 = VADD(r25, VSRA(r24, FP51_RADIX));  r24 = VAND(r24, FP51_VEC_MASK);
    r26 = VADD(r26, VSRA(r25, FP51_RADIX));  r25 = VAND(r25, FP51_VEC_MASK);
    r27 = VADD(r27, VSRA(r26, FP51_RADIX));  r26 = VAND(r26, FP51_VEC_MASK);
    r28 = VADD(r28, VSRA(r27, FP51_RADIX));  r27 = VAND(r27, FP51_VEC_MASK);
    r29 = VADD(r29, VSRA(r28, FP51_RADIX));  r28 = VAND(r28, FP51_VEC_MASK);
    r30 = VADD(r30, VSRA(r29, FP51_RADIX));  r29 = VAND(r29, FP51_VEC_MASK);
    r31 = VADD(r31, VSRA(r30, FP51_RADIX));  r30 = VAND(r30, FP51_VEC_MASK);
    r32 = VADD(r32, VSRA(r31, FP51_RADIX));  r31 = VAND(r31, FP51_VEC_MASK);
    r33 = VADD(r33, VSRA(r32, FP51_RADIX));  r32 = VAND(r32, FP51_VEC_MASK);
    smask = VSRA(r33, 63);

    t0 = VMBLEND(MASK_LO, b[0], VZERO);
    t1 = VMBLEND(MASK_LO, b[1], VZERO);
    t2 = VMBLEND(MASK_LO, b[2], VZERO);
    t3 = VMBLEND(MASK_LO, b[3], VZERO);
    t4 = VMBLEND(MASK_LO, b[4], VZERO);
    t5 = VMBLEND(MASK_LO, b[5], VZERO);
    t6 = VMBLEND(MASK_LO, b[6], VZERO);
    t7 = VMBLEND(MASK_LO, b[7], VZERO);
    t8 = VMBLEND(MASK_LO, b[8], VZERO);
    t9 = VMBLEND(MASK_LO, b[9], VZERO);
    t10 = VMBLEND(MASK_LO, b[10], VZERO);
    t11 = VMBLEND(MASK_LO, b[11], VZERO);
    t12 = VMBLEND(MASK_LO, b[12], VZERO);
    t13 = VMBLEND(MASK_LO, b[13], VZERO);
    t14 = VMBLEND(MASK_LO, b[14], VZERO);
    t15 = VMBLEND(MASK_LO, b[15], VZERO);
    t16 = VMBLEND(MASK_LO, b[16], VZERO);
    t17 = VMBLEND(MASK_LO, b[17], VAND(VSET1(P51[0]), smask));
    t18 = VMBLEND(MASK_LO, b[18], VAND(VSET1(P51[1]), smask));
    t19 = VMBLEND(MASK_LO, b[19], VAND(VSET1(P51[2]), smask));
    t20 = VMBLEND(MASK_LO, b[20], VAND(VSET1(P51[3]), smask));
    t21 = VMBLEND(MASK_LO, b[21], VAND(VSET1(P51[4]), smask));
    t22 = VMBLEND(MASK_LO, b[22], VAND(VSET1(P51[5]), smask));
    t23 = VMBLEND(MASK_LO, b[23], VAND(VSET1(P51[6]), smask));
    t24 = VMBLEND(MASK_LO, b[24], VAND(VSET1(P51[7]), smask));
    t25 = VMBLEND(MASK_LO, b[25], VAND(VSET1(P51[8]), smask));
    t26 = VMBLEND(MASK_LO, b[26], VAND(VSET1(P51[9]), smask));
    t27 = VMBLEND(MASK_LO, b[27], VAND(VSET1(P51[10]), smask));
    t28 = VMBLEND(MASK_LO, b[28], VAND(VSET1(P51[11]), smask));
    t29 = VMBLEND(MASK_LO, b[29], VAND(VSET1(P51[12]), smask));
    t30 = VMBLEND(MASK_LO, b[30], VAND(VSET1(P51[13]), smask));
    t31 = VMBLEND(MASK_LO, b[31], VAND(VSET1(P51[14]), smask));
    t32 = VMBLEND(MASK_LO, b[32], VAND(VSET1(P51[15]), smask));
    t33 = VMBLEND(MASK_LO, b[33], VAND(VSET1(P51[16]), smask));

    r0 = VADD(r0, t0);  r1 = VADD(r1, t1);  r2 = VADD(r2, t2);
    r3 = VADD(r3, t3);  r4 = VADD(r4, t4);  r5 = VADD(r5, t5);
    r6 = VADD(r6, t6);  r7 = VADD(r7, t7);  r8 = VADD(r8, t8);
    r9 = VADD(r9, t9);  r10 = VADD(r10, t10);  r11 = VADD(r11, t11);
    r12 = VADD(r12, t12);  r13 = VADD(r13, t13);  r14 = VADD(r14, t14);
    r15 = VADD(r15, t15);  r16 = VADD(r16, t16);  r17 = VADD(r17, t17);
    r18 = VADD(r18, t18);  r19 = VADD(r19, t19);  r20 = VADD(r20, t20);
    r21 = VADD(r21, t21);  r22 = VADD(r22, t22);  r23 = VADD(r23, t23);
    r24 = VADD(r24, t24);  r25 = VADD(r25, t25);  r26 = VADD(r26, t26);
    r27 = VADD(r27, t27);  r28 = VADD(r28, t28);  r29 = VADD(r29, t29);
    r30 = VADD(r30, t30);  r31 = VADD(r31, t31);  r32 = VADD(r32, t32);
    r33 = VADD(r33, t33);

    r[0] = r0;  r[1] = r1;  r[2] = r2;  r[3] = r3;  r[4] = r4;
    r[5] = r5;  r[6] = r6;  r[7] = r7;  r[8] = r8;  r[9] = r9;
    r[10] = r10;  r[11] = r11;  r[12] = r12;  r[13] = r13;  r[14] = r14;
    r[15] = r15;  r[16] = r16;  r[17] = r17;  r[18] = r18;  r[19] = r19;
    r[20] = r20;  r[21] = r21;  r[22] = r22;  r[23] = r23;  r[24] = r24;
    r[25] = r25;  r[26] = r26;  r[27] = r27;  r[28] = r28;  r[29] = r29;
    r[30] = r30;  r[31] = r31;  r[32] = r32;  r[33] = r33;
    r[34] = VZERO;
}

void
fp2_mul_8x1x1w_2rdc(vfp2_t *r, const vfp2_t *a, const vfp2_t *b)
{
    fp8_t t1, t2;
    __m512i tt1[FP51_PRODUCT_LIMBS], tt2[FP51_PRODUCT_LIMBS], tt3[FP51_PRODUCT_LIMBS];

    mp_add8x1w(&t1, &a->re, &a->im);
    mp_add8x1w(&t2, &b->re, &b->im);
    fp8_mul_product(tt1, &a->re, &b->re);
    fp8_mul_product(tt2, &a->im, &b->im);
    fp8_mul_product(tt3, &t1, &t2);

    fp8_mp_dblsubfast_8x1w(tt3, tt1, tt2);
    fp8_mp_subaddfast_8x1w(tt1, tt1, tt2);

    // Karatsuba subtraction leaves signed limbs, even though the sum is positive.
    fp8_rdcsgn(&r->im, tt3);
    fp8_rdc(&r->re, tt1);
    fp_condsub_8x1w(&r->im, &r->im, P51_X2);
}

void
fp2_mul_4x2x1w_1rdc(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    fp8_t t1, t2, t3;
    __m512i tt1[FP51_PRODUCT_LIMBS], tt2[FP51_PRODUCT_LIMBS];

    t1.limb[0] = VSHUF(a->limb[0], 0x44);
    t1.limb[1] = VSHUF(a->limb[1], 0x44);
    t1.limb[2] = VSHUF(a->limb[2], 0x44);
    t1.limb[3] = VSHUF(a->limb[3], 0x44);
    t1.limb[4] = VSHUF(a->limb[4], 0x44);
    t1.limb[5] = VSHUF(a->limb[5], 0x44);
    t1.limb[6] = VSHUF(a->limb[6], 0x44);
    t1.limb[7] = VSHUF(a->limb[7], 0x44);
    t1.limb[8] = VSHUF(a->limb[8], 0x44);
    t1.limb[9] = VSHUF(a->limb[9], 0x44);
    t1.limb[10] = VSHUF(a->limb[10], 0x44);
    t1.limb[11] = VSHUF(a->limb[11], 0x44);
    t1.limb[12] = VSHUF(a->limb[12], 0x44);
    t1.limb[13] = VSHUF(a->limb[13], 0x44);
    t1.limb[14] = VSHUF(a->limb[14], 0x44);
    t1.limb[15] = VSHUF(a->limb[15], 0x44);
    t1.limb[16] = VSHUF(a->limb[16], 0x44);
    t2.limb[0] = VSHUF(a->limb[0], 0xEE);
    t2.limb[1] = VSHUF(a->limb[1], 0xEE);
    t2.limb[2] = VSHUF(a->limb[2], 0xEE);
    t2.limb[3] = VSHUF(a->limb[3], 0xEE);
    t2.limb[4] = VSHUF(a->limb[4], 0xEE);
    t2.limb[5] = VSHUF(a->limb[5], 0xEE);
    t2.limb[6] = VSHUF(a->limb[6], 0xEE);
    t2.limb[7] = VSHUF(a->limb[7], 0xEE);
    t2.limb[8] = VSHUF(a->limb[8], 0xEE);
    t2.limb[9] = VSHUF(a->limb[9], 0xEE);
    t2.limb[10] = VSHUF(a->limb[10], 0xEE);
    t2.limb[11] = VSHUF(a->limb[11], 0xEE);
    t2.limb[12] = VSHUF(a->limb[12], 0xEE);
    t2.limb[13] = VSHUF(a->limb[13], 0xEE);
    t2.limb[14] = VSHUF(a->limb[14], 0xEE);
    t2.limb[15] = VSHUF(a->limb[15], 0xEE);
    t2.limb[16] = VSHUF(a->limb[16], 0xEE);
    t3.limb[0] = VSHUF(b->limb[0], 0x4E);
    t3.limb[1] = VSHUF(b->limb[1], 0x4E);
    t3.limb[2] = VSHUF(b->limb[2], 0x4E);
    t3.limb[3] = VSHUF(b->limb[3], 0x4E);
    t3.limb[4] = VSHUF(b->limb[4], 0x4E);
    t3.limb[5] = VSHUF(b->limb[5], 0x4E);
    t3.limb[6] = VSHUF(b->limb[6], 0x4E);
    t3.limb[7] = VSHUF(b->limb[7], 0x4E);
    t3.limb[8] = VSHUF(b->limb[8], 0x4E);
    t3.limb[9] = VSHUF(b->limb[9], 0x4E);
    t3.limb[10] = VSHUF(b->limb[10], 0x4E);
    t3.limb[11] = VSHUF(b->limb[11], 0x4E);
    t3.limb[12] = VSHUF(b->limb[12], 0x4E);
    t3.limb[13] = VSHUF(b->limb[13], 0x4E);
    t3.limb[14] = VSHUF(b->limb[14], 0x4E);
    t3.limb[15] = VSHUF(b->limb[15], 0x4E);
    t3.limb[16] = VSHUF(b->limb[16], 0x4E);

    fp8_mul_product(tt1, &t1, b);
    fp8_mul_product(tt2, &t2, &t3);
    fp8_mp_mixaddsub_8x1w(tt1, tt1, tt2);

    fp8_rdc(r, tt1);
    fp_condsub_8x1w(r, r, P51_X2);
}
