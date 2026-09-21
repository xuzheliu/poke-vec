#include "fpx.h"

void
fp2_add_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b)
{
    mp8_add(&r->re, &a->re, &b->re);
    mp8_add(&r->im, &a->im, &b->im);
    fp8_cond_sub_const(&r->re, &r->re, P51_X2);
    fp8_cond_sub_const(&r->im, &r->im, P51_X2);
}

void
fp2_sub_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b)
{
    fp8_sub_add2p(&r->re, &a->re, &b->re);
    fp8_sub_add2p(&r->im, &a->im, &b->im);
    fp8_cond_sub_const(&r->re, &r->re, P51_X2);
    fp8_cond_sub_const(&r->im, &r->im, P51_X2);
}

void
fp2_add_8x1x1w_raw(vfp2_t *r, const vfp2_t *a, const vfp2_t *b)
{
    mp8_add(&r->re, &a->re, &b->re);
    mp8_add(&r->im, &a->im, &b->im);
}

void
fp2_sub_8x1x1w_add2p(vfp2_t *r, const vfp2_t *a, const vfp2_t *b)
{
    fp8_sub_add2p(&r->re, &a->re, &b->re);
    fp8_sub_add2p(&r->im, &a->im, &b->im);
}

void
fp2_sub_8x1x1w_add4p(vfp2_t *r, const vfp2_t *a, const vfp2_t *b)
{
    {
        fp8_t biased_a;
        mp8_add_const(&biased_a, &a->re, P51_X4);
        mp8_sub_noborrow(&r->re, &biased_a, &b->re);
    }
    {
        fp8_t biased_a;
        mp8_add_const(&biased_a, &a->im, P51_X4);
        mp8_sub_noborrow(&r->im, &biased_a, &b->im);
    }
}

void
fp2_mul_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b)
{
    fp8_t a_sum, b_sum;
    __m512i ps, p0, p1, hs, h0, h1;
    __m512i zr[FP51_PRODUCT_LIMBS], zi[FP51_PRODUCT_LIMBS];

    mp8_add(&a_sum, &a->re, &a->im);
    mp8_add(&b_sum, &b->re, &b->im);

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
    fp8_rdcsgn(&r->im, zi);
    // For components <4p, zi<32p^2 and REDC(zi)<3p since R=2^867>27p.
    // Only the imaginary sum can exceed 2p; the signed real difference is <2p.
    fp8_cond_sub_const(&r->im, &r->im, P51_X2);
}

void
fp2_sqr_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
    fp8_t t0, t1;
    const fp8_t *a_re = &a->re;
    const fp8_t *a_im = &a->im;

    mp8_add(&t0, a_re, a_im);
    {
        fp8_t biased_a;
        mp8_add_const(&biased_a, a_re, P51_X8);
        mp8_sub_noborrow(&t1, &biased_a, a_im);
    }
    fp8_montgomery_mul(&r->im, a_re, a_im);
    mp8_add(&r->im, &r->im, &r->im);
    fp8_montgomery_mul(&r->re, &t0, &t1);
}


static void
fp8_swap_pair_halves_4x2x1w(fp8_t *r, const fp8_t *a)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = VSHUF(a->limb[i], 0x4E);
    }
}

static void
fp8_broadcast_low_half_4x2x1w(fp8_t *r, const fp8_t *a)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = VSHUF(a->limb[i], 0x44);
    }
}

static void
fp8_broadcast_high_half_4x2x1w(fp8_t *r, const fp8_t *a)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = VSHUF(a->limb[i], 0xEE);
    }
}

void
fp2_add_4x2x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    mp8_add(r, a, b);
    fp8_cond_sub_const(r, r, P51_X2);
}

void
fp2_sub_4x2x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    fp8_sub_add2p(r, a, b);
    fp8_cond_sub_const(r, r, P51_X2);
}

void
fp2_sub_4x2x1w_add4p(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    {
        fp8_t biased_a;
        mp8_add_const(&biased_a, a, P51_X4);
        mp8_sub_noborrow(r, &biased_a, b);
    }
}

void
fp2_mul_4x2x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    fp8_t a0_both, a1_both, b_swapped;
    __m512i p0, p1, h0, h1, diff, sum;
    __m512i z0, z1, z2, z3, z4;
    __m512i z5, z6, z7, z8, z9;
    __m512i z10, z11, z12, z13, z14;
    __m512i z15, z16, z17, z18, z19;
    __m512i z20, z21, z22, z23, z24;
    __m512i z25, z26, z27, z28, z29;
    __m512i z30, z31, z32, z33, z34;

    fp8_broadcast_low_half_4x2x1w(&a0_both, a);
    fp8_broadcast_high_half_4x2x1w(&a1_both, a);
    fp8_swap_pair_halves_4x2x1w(&b_swapped, b);

    const __m512i a0_0 = a0_both.limb[0], a0_1 = a0_both.limb[1], a0_2 = a0_both.limb[2];
    const __m512i a0_3 = a0_both.limb[3], a0_4 = a0_both.limb[4], a0_5 = a0_both.limb[5];
    const __m512i a0_6 = a0_both.limb[6], a0_7 = a0_both.limb[7], a0_8 = a0_both.limb[8];
    const __m512i a0_9 = a0_both.limb[9], a0_10 = a0_both.limb[10], a0_11 = a0_both.limb[11];
    const __m512i a0_12 = a0_both.limb[12], a0_13 = a0_both.limb[13], a0_14 = a0_both.limb[14];
    const __m512i a0_15 = a0_both.limb[15], a0_16 = a0_both.limb[16];
    const __m512i a1_0 = a1_both.limb[0], a1_1 = a1_both.limb[1], a1_2 = a1_both.limb[2];
    const __m512i a1_3 = a1_both.limb[3], a1_4 = a1_both.limb[4], a1_5 = a1_both.limb[5];
    const __m512i a1_6 = a1_both.limb[6], a1_7 = a1_both.limb[7], a1_8 = a1_both.limb[8];
    const __m512i a1_9 = a1_both.limb[9], a1_10 = a1_both.limb[10], a1_11 = a1_both.limb[11];
    const __m512i a1_12 = a1_both.limb[12], a1_13 = a1_both.limb[13], a1_14 = a1_both.limb[14];
    const __m512i a1_15 = a1_both.limb[15], a1_16 = a1_both.limb[16];
    const __m512i b_0 = b->limb[0], b_1 = b->limb[1], b_2 = b->limb[2];
    const __m512i b_3 = b->limb[3], b_4 = b->limb[4], b_5 = b->limb[5];
    const __m512i b_6 = b->limb[6], b_7 = b->limb[7], b_8 = b->limb[8];
    const __m512i b_9 = b->limb[9], b_10 = b->limb[10], b_11 = b->limb[11];
    const __m512i b_12 = b->limb[12], b_13 = b->limb[13], b_14 = b->limb[14];
    const __m512i b_15 = b->limb[15], b_16 = b->limb[16];
    const __m512i bs_0 = b_swapped.limb[0], bs_1 = b_swapped.limb[1], bs_2 = b_swapped.limb[2];
    const __m512i bs_3 = b_swapped.limb[3], bs_4 = b_swapped.limb[4], bs_5 = b_swapped.limb[5];
    const __m512i bs_6 = b_swapped.limb[6], bs_7 = b_swapped.limb[7], bs_8 = b_swapped.limb[8];
    const __m512i bs_9 = b_swapped.limb[9], bs_10 = b_swapped.limb[10], bs_11 = b_swapped.limb[11];
    const __m512i bs_12 = b_swapped.limb[12], bs_13 = b_swapped.limb[13], bs_14 = b_swapped.limb[14];
    const __m512i bs_15 = b_swapped.limb[15], bs_16 = b_swapped.limb[16];

    p0 = VZERO; p1 = VZERO; h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_0, b_0); h0 = VMACHI(h0, a0_0, b_0);
    p1 = VMACLO(p1, a1_0, bs_0); h1 = VMACHI(h1, a1_0, bs_0);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z0 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_0, b_1); h0 = VMACHI(h0, a0_0, b_1);
    p1 = VMACLO(p1, a1_0, bs_1); h1 = VMACHI(h1, a1_0, bs_1);
    p0 = VMACLO(p0, a0_1, b_0); h0 = VMACHI(h0, a0_1, b_0);
    p1 = VMACLO(p1, a1_1, bs_0); h1 = VMACHI(h1, a1_1, bs_0);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z1 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_0, b_2); h0 = VMACHI(h0, a0_0, b_2);
    p1 = VMACLO(p1, a1_0, bs_2); h1 = VMACHI(h1, a1_0, bs_2);
    p0 = VMACLO(p0, a0_1, b_1); h0 = VMACHI(h0, a0_1, b_1);
    p1 = VMACLO(p1, a1_1, bs_1); h1 = VMACHI(h1, a1_1, bs_1);
    p0 = VMACLO(p0, a0_2, b_0); h0 = VMACHI(h0, a0_2, b_0);
    p1 = VMACLO(p1, a1_2, bs_0); h1 = VMACHI(h1, a1_2, bs_0);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z2 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_0, b_3); h0 = VMACHI(h0, a0_0, b_3);
    p1 = VMACLO(p1, a1_0, bs_3); h1 = VMACHI(h1, a1_0, bs_3);
    p0 = VMACLO(p0, a0_1, b_2); h0 = VMACHI(h0, a0_1, b_2);
    p1 = VMACLO(p1, a1_1, bs_2); h1 = VMACHI(h1, a1_1, bs_2);
    p0 = VMACLO(p0, a0_2, b_1); h0 = VMACHI(h0, a0_2, b_1);
    p1 = VMACLO(p1, a1_2, bs_1); h1 = VMACHI(h1, a1_2, bs_1);
    p0 = VMACLO(p0, a0_3, b_0); h0 = VMACHI(h0, a0_3, b_0);
    p1 = VMACLO(p1, a1_3, bs_0); h1 = VMACHI(h1, a1_3, bs_0);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z3 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_0, b_4); h0 = VMACHI(h0, a0_0, b_4);
    p1 = VMACLO(p1, a1_0, bs_4); h1 = VMACHI(h1, a1_0, bs_4);
    p0 = VMACLO(p0, a0_1, b_3); h0 = VMACHI(h0, a0_1, b_3);
    p1 = VMACLO(p1, a1_1, bs_3); h1 = VMACHI(h1, a1_1, bs_3);
    p0 = VMACLO(p0, a0_2, b_2); h0 = VMACHI(h0, a0_2, b_2);
    p1 = VMACLO(p1, a1_2, bs_2); h1 = VMACHI(h1, a1_2, bs_2);
    p0 = VMACLO(p0, a0_3, b_1); h0 = VMACHI(h0, a0_3, b_1);
    p1 = VMACLO(p1, a1_3, bs_1); h1 = VMACHI(h1, a1_3, bs_1);
    p0 = VMACLO(p0, a0_4, b_0); h0 = VMACHI(h0, a0_4, b_0);
    p1 = VMACLO(p1, a1_4, bs_0); h1 = VMACHI(h1, a1_4, bs_0);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z4 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_0, b_5); h0 = VMACHI(h0, a0_0, b_5);
    p1 = VMACLO(p1, a1_0, bs_5); h1 = VMACHI(h1, a1_0, bs_5);
    p0 = VMACLO(p0, a0_1, b_4); h0 = VMACHI(h0, a0_1, b_4);
    p1 = VMACLO(p1, a1_1, bs_4); h1 = VMACHI(h1, a1_1, bs_4);
    p0 = VMACLO(p0, a0_2, b_3); h0 = VMACHI(h0, a0_2, b_3);
    p1 = VMACLO(p1, a1_2, bs_3); h1 = VMACHI(h1, a1_2, bs_3);
    p0 = VMACLO(p0, a0_3, b_2); h0 = VMACHI(h0, a0_3, b_2);
    p1 = VMACLO(p1, a1_3, bs_2); h1 = VMACHI(h1, a1_3, bs_2);
    p0 = VMACLO(p0, a0_4, b_1); h0 = VMACHI(h0, a0_4, b_1);
    p1 = VMACLO(p1, a1_4, bs_1); h1 = VMACHI(h1, a1_4, bs_1);
    p0 = VMACLO(p0, a0_5, b_0); h0 = VMACHI(h0, a0_5, b_0);
    p1 = VMACLO(p1, a1_5, bs_0); h1 = VMACHI(h1, a1_5, bs_0);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z5 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_0, b_6); h0 = VMACHI(h0, a0_0, b_6);
    p1 = VMACLO(p1, a1_0, bs_6); h1 = VMACHI(h1, a1_0, bs_6);
    p0 = VMACLO(p0, a0_1, b_5); h0 = VMACHI(h0, a0_1, b_5);
    p1 = VMACLO(p1, a1_1, bs_5); h1 = VMACHI(h1, a1_1, bs_5);
    p0 = VMACLO(p0, a0_2, b_4); h0 = VMACHI(h0, a0_2, b_4);
    p1 = VMACLO(p1, a1_2, bs_4); h1 = VMACHI(h1, a1_2, bs_4);
    p0 = VMACLO(p0, a0_3, b_3); h0 = VMACHI(h0, a0_3, b_3);
    p1 = VMACLO(p1, a1_3, bs_3); h1 = VMACHI(h1, a1_3, bs_3);
    p0 = VMACLO(p0, a0_4, b_2); h0 = VMACHI(h0, a0_4, b_2);
    p1 = VMACLO(p1, a1_4, bs_2); h1 = VMACHI(h1, a1_4, bs_2);
    p0 = VMACLO(p0, a0_5, b_1); h0 = VMACHI(h0, a0_5, b_1);
    p1 = VMACLO(p1, a1_5, bs_1); h1 = VMACHI(h1, a1_5, bs_1);
    p0 = VMACLO(p0, a0_6, b_0); h0 = VMACHI(h0, a0_6, b_0);
    p1 = VMACLO(p1, a1_6, bs_0); h1 = VMACHI(h1, a1_6, bs_0);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z6 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_0, b_7); h0 = VMACHI(h0, a0_0, b_7);
    p1 = VMACLO(p1, a1_0, bs_7); h1 = VMACHI(h1, a1_0, bs_7);
    p0 = VMACLO(p0, a0_1, b_6); h0 = VMACHI(h0, a0_1, b_6);
    p1 = VMACLO(p1, a1_1, bs_6); h1 = VMACHI(h1, a1_1, bs_6);
    p0 = VMACLO(p0, a0_2, b_5); h0 = VMACHI(h0, a0_2, b_5);
    p1 = VMACLO(p1, a1_2, bs_5); h1 = VMACHI(h1, a1_2, bs_5);
    p0 = VMACLO(p0, a0_3, b_4); h0 = VMACHI(h0, a0_3, b_4);
    p1 = VMACLO(p1, a1_3, bs_4); h1 = VMACHI(h1, a1_3, bs_4);
    p0 = VMACLO(p0, a0_4, b_3); h0 = VMACHI(h0, a0_4, b_3);
    p1 = VMACLO(p1, a1_4, bs_3); h1 = VMACHI(h1, a1_4, bs_3);
    p0 = VMACLO(p0, a0_5, b_2); h0 = VMACHI(h0, a0_5, b_2);
    p1 = VMACLO(p1, a1_5, bs_2); h1 = VMACHI(h1, a1_5, bs_2);
    p0 = VMACLO(p0, a0_6, b_1); h0 = VMACHI(h0, a0_6, b_1);
    p1 = VMACLO(p1, a1_6, bs_1); h1 = VMACHI(h1, a1_6, bs_1);
    p0 = VMACLO(p0, a0_7, b_0); h0 = VMACHI(h0, a0_7, b_0);
    p1 = VMACLO(p1, a1_7, bs_0); h1 = VMACHI(h1, a1_7, bs_0);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z7 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_0, b_8); h0 = VMACHI(h0, a0_0, b_8);
    p1 = VMACLO(p1, a1_0, bs_8); h1 = VMACHI(h1, a1_0, bs_8);
    p0 = VMACLO(p0, a0_1, b_7); h0 = VMACHI(h0, a0_1, b_7);
    p1 = VMACLO(p1, a1_1, bs_7); h1 = VMACHI(h1, a1_1, bs_7);
    p0 = VMACLO(p0, a0_2, b_6); h0 = VMACHI(h0, a0_2, b_6);
    p1 = VMACLO(p1, a1_2, bs_6); h1 = VMACHI(h1, a1_2, bs_6);
    p0 = VMACLO(p0, a0_3, b_5); h0 = VMACHI(h0, a0_3, b_5);
    p1 = VMACLO(p1, a1_3, bs_5); h1 = VMACHI(h1, a1_3, bs_5);
    p0 = VMACLO(p0, a0_4, b_4); h0 = VMACHI(h0, a0_4, b_4);
    p1 = VMACLO(p1, a1_4, bs_4); h1 = VMACHI(h1, a1_4, bs_4);
    p0 = VMACLO(p0, a0_5, b_3); h0 = VMACHI(h0, a0_5, b_3);
    p1 = VMACLO(p1, a1_5, bs_3); h1 = VMACHI(h1, a1_5, bs_3);
    p0 = VMACLO(p0, a0_6, b_2); h0 = VMACHI(h0, a0_6, b_2);
    p1 = VMACLO(p1, a1_6, bs_2); h1 = VMACHI(h1, a1_6, bs_2);
    p0 = VMACLO(p0, a0_7, b_1); h0 = VMACHI(h0, a0_7, b_1);
    p1 = VMACLO(p1, a1_7, bs_1); h1 = VMACHI(h1, a1_7, bs_1);
    p0 = VMACLO(p0, a0_8, b_0); h0 = VMACHI(h0, a0_8, b_0);
    p1 = VMACLO(p1, a1_8, bs_0); h1 = VMACHI(h1, a1_8, bs_0);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z8 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_0, b_9); h0 = VMACHI(h0, a0_0, b_9);
    p1 = VMACLO(p1, a1_0, bs_9); h1 = VMACHI(h1, a1_0, bs_9);
    p0 = VMACLO(p0, a0_1, b_8); h0 = VMACHI(h0, a0_1, b_8);
    p1 = VMACLO(p1, a1_1, bs_8); h1 = VMACHI(h1, a1_1, bs_8);
    p0 = VMACLO(p0, a0_2, b_7); h0 = VMACHI(h0, a0_2, b_7);
    p1 = VMACLO(p1, a1_2, bs_7); h1 = VMACHI(h1, a1_2, bs_7);
    p0 = VMACLO(p0, a0_3, b_6); h0 = VMACHI(h0, a0_3, b_6);
    p1 = VMACLO(p1, a1_3, bs_6); h1 = VMACHI(h1, a1_3, bs_6);
    p0 = VMACLO(p0, a0_4, b_5); h0 = VMACHI(h0, a0_4, b_5);
    p1 = VMACLO(p1, a1_4, bs_5); h1 = VMACHI(h1, a1_4, bs_5);
    p0 = VMACLO(p0, a0_5, b_4); h0 = VMACHI(h0, a0_5, b_4);
    p1 = VMACLO(p1, a1_5, bs_4); h1 = VMACHI(h1, a1_5, bs_4);
    p0 = VMACLO(p0, a0_6, b_3); h0 = VMACHI(h0, a0_6, b_3);
    p1 = VMACLO(p1, a1_6, bs_3); h1 = VMACHI(h1, a1_6, bs_3);
    p0 = VMACLO(p0, a0_7, b_2); h0 = VMACHI(h0, a0_7, b_2);
    p1 = VMACLO(p1, a1_7, bs_2); h1 = VMACHI(h1, a1_7, bs_2);
    p0 = VMACLO(p0, a0_8, b_1); h0 = VMACHI(h0, a0_8, b_1);
    p1 = VMACLO(p1, a1_8, bs_1); h1 = VMACHI(h1, a1_8, bs_1);
    p0 = VMACLO(p0, a0_9, b_0); h0 = VMACHI(h0, a0_9, b_0);
    p1 = VMACLO(p1, a1_9, bs_0); h1 = VMACHI(h1, a1_9, bs_0);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z9 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_0, b_10); h0 = VMACHI(h0, a0_0, b_10);
    p1 = VMACLO(p1, a1_0, bs_10); h1 = VMACHI(h1, a1_0, bs_10);
    p0 = VMACLO(p0, a0_1, b_9); h0 = VMACHI(h0, a0_1, b_9);
    p1 = VMACLO(p1, a1_1, bs_9); h1 = VMACHI(h1, a1_1, bs_9);
    p0 = VMACLO(p0, a0_2, b_8); h0 = VMACHI(h0, a0_2, b_8);
    p1 = VMACLO(p1, a1_2, bs_8); h1 = VMACHI(h1, a1_2, bs_8);
    p0 = VMACLO(p0, a0_3, b_7); h0 = VMACHI(h0, a0_3, b_7);
    p1 = VMACLO(p1, a1_3, bs_7); h1 = VMACHI(h1, a1_3, bs_7);
    p0 = VMACLO(p0, a0_4, b_6); h0 = VMACHI(h0, a0_4, b_6);
    p1 = VMACLO(p1, a1_4, bs_6); h1 = VMACHI(h1, a1_4, bs_6);
    p0 = VMACLO(p0, a0_5, b_5); h0 = VMACHI(h0, a0_5, b_5);
    p1 = VMACLO(p1, a1_5, bs_5); h1 = VMACHI(h1, a1_5, bs_5);
    p0 = VMACLO(p0, a0_6, b_4); h0 = VMACHI(h0, a0_6, b_4);
    p1 = VMACLO(p1, a1_6, bs_4); h1 = VMACHI(h1, a1_6, bs_4);
    p0 = VMACLO(p0, a0_7, b_3); h0 = VMACHI(h0, a0_7, b_3);
    p1 = VMACLO(p1, a1_7, bs_3); h1 = VMACHI(h1, a1_7, bs_3);
    p0 = VMACLO(p0, a0_8, b_2); h0 = VMACHI(h0, a0_8, b_2);
    p1 = VMACLO(p1, a1_8, bs_2); h1 = VMACHI(h1, a1_8, bs_2);
    p0 = VMACLO(p0, a0_9, b_1); h0 = VMACHI(h0, a0_9, b_1);
    p1 = VMACLO(p1, a1_9, bs_1); h1 = VMACHI(h1, a1_9, bs_1);
    p0 = VMACLO(p0, a0_10, b_0); h0 = VMACHI(h0, a0_10, b_0);
    p1 = VMACLO(p1, a1_10, bs_0); h1 = VMACHI(h1, a1_10, bs_0);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z10 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_0, b_11); h0 = VMACHI(h0, a0_0, b_11);
    p1 = VMACLO(p1, a1_0, bs_11); h1 = VMACHI(h1, a1_0, bs_11);
    p0 = VMACLO(p0, a0_1, b_10); h0 = VMACHI(h0, a0_1, b_10);
    p1 = VMACLO(p1, a1_1, bs_10); h1 = VMACHI(h1, a1_1, bs_10);
    p0 = VMACLO(p0, a0_2, b_9); h0 = VMACHI(h0, a0_2, b_9);
    p1 = VMACLO(p1, a1_2, bs_9); h1 = VMACHI(h1, a1_2, bs_9);
    p0 = VMACLO(p0, a0_3, b_8); h0 = VMACHI(h0, a0_3, b_8);
    p1 = VMACLO(p1, a1_3, bs_8); h1 = VMACHI(h1, a1_3, bs_8);
    p0 = VMACLO(p0, a0_4, b_7); h0 = VMACHI(h0, a0_4, b_7);
    p1 = VMACLO(p1, a1_4, bs_7); h1 = VMACHI(h1, a1_4, bs_7);
    p0 = VMACLO(p0, a0_5, b_6); h0 = VMACHI(h0, a0_5, b_6);
    p1 = VMACLO(p1, a1_5, bs_6); h1 = VMACHI(h1, a1_5, bs_6);
    p0 = VMACLO(p0, a0_6, b_5); h0 = VMACHI(h0, a0_6, b_5);
    p1 = VMACLO(p1, a1_6, bs_5); h1 = VMACHI(h1, a1_6, bs_5);
    p0 = VMACLO(p0, a0_7, b_4); h0 = VMACHI(h0, a0_7, b_4);
    p1 = VMACLO(p1, a1_7, bs_4); h1 = VMACHI(h1, a1_7, bs_4);
    p0 = VMACLO(p0, a0_8, b_3); h0 = VMACHI(h0, a0_8, b_3);
    p1 = VMACLO(p1, a1_8, bs_3); h1 = VMACHI(h1, a1_8, bs_3);
    p0 = VMACLO(p0, a0_9, b_2); h0 = VMACHI(h0, a0_9, b_2);
    p1 = VMACLO(p1, a1_9, bs_2); h1 = VMACHI(h1, a1_9, bs_2);
    p0 = VMACLO(p0, a0_10, b_1); h0 = VMACHI(h0, a0_10, b_1);
    p1 = VMACLO(p1, a1_10, bs_1); h1 = VMACHI(h1, a1_10, bs_1);
    p0 = VMACLO(p0, a0_11, b_0); h0 = VMACHI(h0, a0_11, b_0);
    p1 = VMACLO(p1, a1_11, bs_0); h1 = VMACHI(h1, a1_11, bs_0);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z11 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_0, b_12); h0 = VMACHI(h0, a0_0, b_12);
    p1 = VMACLO(p1, a1_0, bs_12); h1 = VMACHI(h1, a1_0, bs_12);
    p0 = VMACLO(p0, a0_1, b_11); h0 = VMACHI(h0, a0_1, b_11);
    p1 = VMACLO(p1, a1_1, bs_11); h1 = VMACHI(h1, a1_1, bs_11);
    p0 = VMACLO(p0, a0_2, b_10); h0 = VMACHI(h0, a0_2, b_10);
    p1 = VMACLO(p1, a1_2, bs_10); h1 = VMACHI(h1, a1_2, bs_10);
    p0 = VMACLO(p0, a0_3, b_9); h0 = VMACHI(h0, a0_3, b_9);
    p1 = VMACLO(p1, a1_3, bs_9); h1 = VMACHI(h1, a1_3, bs_9);
    p0 = VMACLO(p0, a0_4, b_8); h0 = VMACHI(h0, a0_4, b_8);
    p1 = VMACLO(p1, a1_4, bs_8); h1 = VMACHI(h1, a1_4, bs_8);
    p0 = VMACLO(p0, a0_5, b_7); h0 = VMACHI(h0, a0_5, b_7);
    p1 = VMACLO(p1, a1_5, bs_7); h1 = VMACHI(h1, a1_5, bs_7);
    p0 = VMACLO(p0, a0_6, b_6); h0 = VMACHI(h0, a0_6, b_6);
    p1 = VMACLO(p1, a1_6, bs_6); h1 = VMACHI(h1, a1_6, bs_6);
    p0 = VMACLO(p0, a0_7, b_5); h0 = VMACHI(h0, a0_7, b_5);
    p1 = VMACLO(p1, a1_7, bs_5); h1 = VMACHI(h1, a1_7, bs_5);
    p0 = VMACLO(p0, a0_8, b_4); h0 = VMACHI(h0, a0_8, b_4);
    p1 = VMACLO(p1, a1_8, bs_4); h1 = VMACHI(h1, a1_8, bs_4);
    p0 = VMACLO(p0, a0_9, b_3); h0 = VMACHI(h0, a0_9, b_3);
    p1 = VMACLO(p1, a1_9, bs_3); h1 = VMACHI(h1, a1_9, bs_3);
    p0 = VMACLO(p0, a0_10, b_2); h0 = VMACHI(h0, a0_10, b_2);
    p1 = VMACLO(p1, a1_10, bs_2); h1 = VMACHI(h1, a1_10, bs_2);
    p0 = VMACLO(p0, a0_11, b_1); h0 = VMACHI(h0, a0_11, b_1);
    p1 = VMACLO(p1, a1_11, bs_1); h1 = VMACHI(h1, a1_11, bs_1);
    p0 = VMACLO(p0, a0_12, b_0); h0 = VMACHI(h0, a0_12, b_0);
    p1 = VMACLO(p1, a1_12, bs_0); h1 = VMACHI(h1, a1_12, bs_0);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z12 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_0, b_13); h0 = VMACHI(h0, a0_0, b_13);
    p1 = VMACLO(p1, a1_0, bs_13); h1 = VMACHI(h1, a1_0, bs_13);
    p0 = VMACLO(p0, a0_1, b_12); h0 = VMACHI(h0, a0_1, b_12);
    p1 = VMACLO(p1, a1_1, bs_12); h1 = VMACHI(h1, a1_1, bs_12);
    p0 = VMACLO(p0, a0_2, b_11); h0 = VMACHI(h0, a0_2, b_11);
    p1 = VMACLO(p1, a1_2, bs_11); h1 = VMACHI(h1, a1_2, bs_11);
    p0 = VMACLO(p0, a0_3, b_10); h0 = VMACHI(h0, a0_3, b_10);
    p1 = VMACLO(p1, a1_3, bs_10); h1 = VMACHI(h1, a1_3, bs_10);
    p0 = VMACLO(p0, a0_4, b_9); h0 = VMACHI(h0, a0_4, b_9);
    p1 = VMACLO(p1, a1_4, bs_9); h1 = VMACHI(h1, a1_4, bs_9);
    p0 = VMACLO(p0, a0_5, b_8); h0 = VMACHI(h0, a0_5, b_8);
    p1 = VMACLO(p1, a1_5, bs_8); h1 = VMACHI(h1, a1_5, bs_8);
    p0 = VMACLO(p0, a0_6, b_7); h0 = VMACHI(h0, a0_6, b_7);
    p1 = VMACLO(p1, a1_6, bs_7); h1 = VMACHI(h1, a1_6, bs_7);
    p0 = VMACLO(p0, a0_7, b_6); h0 = VMACHI(h0, a0_7, b_6);
    p1 = VMACLO(p1, a1_7, bs_6); h1 = VMACHI(h1, a1_7, bs_6);
    p0 = VMACLO(p0, a0_8, b_5); h0 = VMACHI(h0, a0_8, b_5);
    p1 = VMACLO(p1, a1_8, bs_5); h1 = VMACHI(h1, a1_8, bs_5);
    p0 = VMACLO(p0, a0_9, b_4); h0 = VMACHI(h0, a0_9, b_4);
    p1 = VMACLO(p1, a1_9, bs_4); h1 = VMACHI(h1, a1_9, bs_4);
    p0 = VMACLO(p0, a0_10, b_3); h0 = VMACHI(h0, a0_10, b_3);
    p1 = VMACLO(p1, a1_10, bs_3); h1 = VMACHI(h1, a1_10, bs_3);
    p0 = VMACLO(p0, a0_11, b_2); h0 = VMACHI(h0, a0_11, b_2);
    p1 = VMACLO(p1, a1_11, bs_2); h1 = VMACHI(h1, a1_11, bs_2);
    p0 = VMACLO(p0, a0_12, b_1); h0 = VMACHI(h0, a0_12, b_1);
    p1 = VMACLO(p1, a1_12, bs_1); h1 = VMACHI(h1, a1_12, bs_1);
    p0 = VMACLO(p0, a0_13, b_0); h0 = VMACHI(h0, a0_13, b_0);
    p1 = VMACLO(p1, a1_13, bs_0); h1 = VMACHI(h1, a1_13, bs_0);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z13 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_0, b_14); h0 = VMACHI(h0, a0_0, b_14);
    p1 = VMACLO(p1, a1_0, bs_14); h1 = VMACHI(h1, a1_0, bs_14);
    p0 = VMACLO(p0, a0_1, b_13); h0 = VMACHI(h0, a0_1, b_13);
    p1 = VMACLO(p1, a1_1, bs_13); h1 = VMACHI(h1, a1_1, bs_13);
    p0 = VMACLO(p0, a0_2, b_12); h0 = VMACHI(h0, a0_2, b_12);
    p1 = VMACLO(p1, a1_2, bs_12); h1 = VMACHI(h1, a1_2, bs_12);
    p0 = VMACLO(p0, a0_3, b_11); h0 = VMACHI(h0, a0_3, b_11);
    p1 = VMACLO(p1, a1_3, bs_11); h1 = VMACHI(h1, a1_3, bs_11);
    p0 = VMACLO(p0, a0_4, b_10); h0 = VMACHI(h0, a0_4, b_10);
    p1 = VMACLO(p1, a1_4, bs_10); h1 = VMACHI(h1, a1_4, bs_10);
    p0 = VMACLO(p0, a0_5, b_9); h0 = VMACHI(h0, a0_5, b_9);
    p1 = VMACLO(p1, a1_5, bs_9); h1 = VMACHI(h1, a1_5, bs_9);
    p0 = VMACLO(p0, a0_6, b_8); h0 = VMACHI(h0, a0_6, b_8);
    p1 = VMACLO(p1, a1_6, bs_8); h1 = VMACHI(h1, a1_6, bs_8);
    p0 = VMACLO(p0, a0_7, b_7); h0 = VMACHI(h0, a0_7, b_7);
    p1 = VMACLO(p1, a1_7, bs_7); h1 = VMACHI(h1, a1_7, bs_7);
    p0 = VMACLO(p0, a0_8, b_6); h0 = VMACHI(h0, a0_8, b_6);
    p1 = VMACLO(p1, a1_8, bs_6); h1 = VMACHI(h1, a1_8, bs_6);
    p0 = VMACLO(p0, a0_9, b_5); h0 = VMACHI(h0, a0_9, b_5);
    p1 = VMACLO(p1, a1_9, bs_5); h1 = VMACHI(h1, a1_9, bs_5);
    p0 = VMACLO(p0, a0_10, b_4); h0 = VMACHI(h0, a0_10, b_4);
    p1 = VMACLO(p1, a1_10, bs_4); h1 = VMACHI(h1, a1_10, bs_4);
    p0 = VMACLO(p0, a0_11, b_3); h0 = VMACHI(h0, a0_11, b_3);
    p1 = VMACLO(p1, a1_11, bs_3); h1 = VMACHI(h1, a1_11, bs_3);
    p0 = VMACLO(p0, a0_12, b_2); h0 = VMACHI(h0, a0_12, b_2);
    p1 = VMACLO(p1, a1_12, bs_2); h1 = VMACHI(h1, a1_12, bs_2);
    p0 = VMACLO(p0, a0_13, b_1); h0 = VMACHI(h0, a0_13, b_1);
    p1 = VMACLO(p1, a1_13, bs_1); h1 = VMACHI(h1, a1_13, bs_1);
    p0 = VMACLO(p0, a0_14, b_0); h0 = VMACHI(h0, a0_14, b_0);
    p1 = VMACLO(p1, a1_14, bs_0); h1 = VMACHI(h1, a1_14, bs_0);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z14 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_0, b_15); h0 = VMACHI(h0, a0_0, b_15);
    p1 = VMACLO(p1, a1_0, bs_15); h1 = VMACHI(h1, a1_0, bs_15);
    p0 = VMACLO(p0, a0_1, b_14); h0 = VMACHI(h0, a0_1, b_14);
    p1 = VMACLO(p1, a1_1, bs_14); h1 = VMACHI(h1, a1_1, bs_14);
    p0 = VMACLO(p0, a0_2, b_13); h0 = VMACHI(h0, a0_2, b_13);
    p1 = VMACLO(p1, a1_2, bs_13); h1 = VMACHI(h1, a1_2, bs_13);
    p0 = VMACLO(p0, a0_3, b_12); h0 = VMACHI(h0, a0_3, b_12);
    p1 = VMACLO(p1, a1_3, bs_12); h1 = VMACHI(h1, a1_3, bs_12);
    p0 = VMACLO(p0, a0_4, b_11); h0 = VMACHI(h0, a0_4, b_11);
    p1 = VMACLO(p1, a1_4, bs_11); h1 = VMACHI(h1, a1_4, bs_11);
    p0 = VMACLO(p0, a0_5, b_10); h0 = VMACHI(h0, a0_5, b_10);
    p1 = VMACLO(p1, a1_5, bs_10); h1 = VMACHI(h1, a1_5, bs_10);
    p0 = VMACLO(p0, a0_6, b_9); h0 = VMACHI(h0, a0_6, b_9);
    p1 = VMACLO(p1, a1_6, bs_9); h1 = VMACHI(h1, a1_6, bs_9);
    p0 = VMACLO(p0, a0_7, b_8); h0 = VMACHI(h0, a0_7, b_8);
    p1 = VMACLO(p1, a1_7, bs_8); h1 = VMACHI(h1, a1_7, bs_8);
    p0 = VMACLO(p0, a0_8, b_7); h0 = VMACHI(h0, a0_8, b_7);
    p1 = VMACLO(p1, a1_8, bs_7); h1 = VMACHI(h1, a1_8, bs_7);
    p0 = VMACLO(p0, a0_9, b_6); h0 = VMACHI(h0, a0_9, b_6);
    p1 = VMACLO(p1, a1_9, bs_6); h1 = VMACHI(h1, a1_9, bs_6);
    p0 = VMACLO(p0, a0_10, b_5); h0 = VMACHI(h0, a0_10, b_5);
    p1 = VMACLO(p1, a1_10, bs_5); h1 = VMACHI(h1, a1_10, bs_5);
    p0 = VMACLO(p0, a0_11, b_4); h0 = VMACHI(h0, a0_11, b_4);
    p1 = VMACLO(p1, a1_11, bs_4); h1 = VMACHI(h1, a1_11, bs_4);
    p0 = VMACLO(p0, a0_12, b_3); h0 = VMACHI(h0, a0_12, b_3);
    p1 = VMACLO(p1, a1_12, bs_3); h1 = VMACHI(h1, a1_12, bs_3);
    p0 = VMACLO(p0, a0_13, b_2); h0 = VMACHI(h0, a0_13, b_2);
    p1 = VMACLO(p1, a1_13, bs_2); h1 = VMACHI(h1, a1_13, bs_2);
    p0 = VMACLO(p0, a0_14, b_1); h0 = VMACHI(h0, a0_14, b_1);
    p1 = VMACLO(p1, a1_14, bs_1); h1 = VMACHI(h1, a1_14, bs_1);
    p0 = VMACLO(p0, a0_15, b_0); h0 = VMACHI(h0, a0_15, b_0);
    p1 = VMACLO(p1, a1_15, bs_0); h1 = VMACHI(h1, a1_15, bs_0);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z15 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_0, b_16); h0 = VMACHI(h0, a0_0, b_16);
    p1 = VMACLO(p1, a1_0, bs_16); h1 = VMACHI(h1, a1_0, bs_16);
    p0 = VMACLO(p0, a0_1, b_15); h0 = VMACHI(h0, a0_1, b_15);
    p1 = VMACLO(p1, a1_1, bs_15); h1 = VMACHI(h1, a1_1, bs_15);
    p0 = VMACLO(p0, a0_2, b_14); h0 = VMACHI(h0, a0_2, b_14);
    p1 = VMACLO(p1, a1_2, bs_14); h1 = VMACHI(h1, a1_2, bs_14);
    p0 = VMACLO(p0, a0_3, b_13); h0 = VMACHI(h0, a0_3, b_13);
    p1 = VMACLO(p1, a1_3, bs_13); h1 = VMACHI(h1, a1_3, bs_13);
    p0 = VMACLO(p0, a0_4, b_12); h0 = VMACHI(h0, a0_4, b_12);
    p1 = VMACLO(p1, a1_4, bs_12); h1 = VMACHI(h1, a1_4, bs_12);
    p0 = VMACLO(p0, a0_5, b_11); h0 = VMACHI(h0, a0_5, b_11);
    p1 = VMACLO(p1, a1_5, bs_11); h1 = VMACHI(h1, a1_5, bs_11);
    p0 = VMACLO(p0, a0_6, b_10); h0 = VMACHI(h0, a0_6, b_10);
    p1 = VMACLO(p1, a1_6, bs_10); h1 = VMACHI(h1, a1_6, bs_10);
    p0 = VMACLO(p0, a0_7, b_9); h0 = VMACHI(h0, a0_7, b_9);
    p1 = VMACLO(p1, a1_7, bs_9); h1 = VMACHI(h1, a1_7, bs_9);
    p0 = VMACLO(p0, a0_8, b_8); h0 = VMACHI(h0, a0_8, b_8);
    p1 = VMACLO(p1, a1_8, bs_8); h1 = VMACHI(h1, a1_8, bs_8);
    p0 = VMACLO(p0, a0_9, b_7); h0 = VMACHI(h0, a0_9, b_7);
    p1 = VMACLO(p1, a1_9, bs_7); h1 = VMACHI(h1, a1_9, bs_7);
    p0 = VMACLO(p0, a0_10, b_6); h0 = VMACHI(h0, a0_10, b_6);
    p1 = VMACLO(p1, a1_10, bs_6); h1 = VMACHI(h1, a1_10, bs_6);
    p0 = VMACLO(p0, a0_11, b_5); h0 = VMACHI(h0, a0_11, b_5);
    p1 = VMACLO(p1, a1_11, bs_5); h1 = VMACHI(h1, a1_11, bs_5);
    p0 = VMACLO(p0, a0_12, b_4); h0 = VMACHI(h0, a0_12, b_4);
    p1 = VMACLO(p1, a1_12, bs_4); h1 = VMACHI(h1, a1_12, bs_4);
    p0 = VMACLO(p0, a0_13, b_3); h0 = VMACHI(h0, a0_13, b_3);
    p1 = VMACLO(p1, a1_13, bs_3); h1 = VMACHI(h1, a1_13, bs_3);
    p0 = VMACLO(p0, a0_14, b_2); h0 = VMACHI(h0, a0_14, b_2);
    p1 = VMACLO(p1, a1_14, bs_2); h1 = VMACHI(h1, a1_14, bs_2);
    p0 = VMACLO(p0, a0_15, b_1); h0 = VMACHI(h0, a0_15, b_1);
    p1 = VMACLO(p1, a1_15, bs_1); h1 = VMACHI(h1, a1_15, bs_1);
    p0 = VMACLO(p0, a0_16, b_0); h0 = VMACHI(h0, a0_16, b_0);
    p1 = VMACLO(p1, a1_16, bs_0); h1 = VMACHI(h1, a1_16, bs_0);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z16 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_1, b_16); h0 = VMACHI(h0, a0_1, b_16);
    p1 = VMACLO(p1, a1_1, bs_16); h1 = VMACHI(h1, a1_1, bs_16);
    p0 = VMACLO(p0, a0_2, b_15); h0 = VMACHI(h0, a0_2, b_15);
    p1 = VMACLO(p1, a1_2, bs_15); h1 = VMACHI(h1, a1_2, bs_15);
    p0 = VMACLO(p0, a0_3, b_14); h0 = VMACHI(h0, a0_3, b_14);
    p1 = VMACLO(p1, a1_3, bs_14); h1 = VMACHI(h1, a1_3, bs_14);
    p0 = VMACLO(p0, a0_4, b_13); h0 = VMACHI(h0, a0_4, b_13);
    p1 = VMACLO(p1, a1_4, bs_13); h1 = VMACHI(h1, a1_4, bs_13);
    p0 = VMACLO(p0, a0_5, b_12); h0 = VMACHI(h0, a0_5, b_12);
    p1 = VMACLO(p1, a1_5, bs_12); h1 = VMACHI(h1, a1_5, bs_12);
    p0 = VMACLO(p0, a0_6, b_11); h0 = VMACHI(h0, a0_6, b_11);
    p1 = VMACLO(p1, a1_6, bs_11); h1 = VMACHI(h1, a1_6, bs_11);
    p0 = VMACLO(p0, a0_7, b_10); h0 = VMACHI(h0, a0_7, b_10);
    p1 = VMACLO(p1, a1_7, bs_10); h1 = VMACHI(h1, a1_7, bs_10);
    p0 = VMACLO(p0, a0_8, b_9); h0 = VMACHI(h0, a0_8, b_9);
    p1 = VMACLO(p1, a1_8, bs_9); h1 = VMACHI(h1, a1_8, bs_9);
    p0 = VMACLO(p0, a0_9, b_8); h0 = VMACHI(h0, a0_9, b_8);
    p1 = VMACLO(p1, a1_9, bs_8); h1 = VMACHI(h1, a1_9, bs_8);
    p0 = VMACLO(p0, a0_10, b_7); h0 = VMACHI(h0, a0_10, b_7);
    p1 = VMACLO(p1, a1_10, bs_7); h1 = VMACHI(h1, a1_10, bs_7);
    p0 = VMACLO(p0, a0_11, b_6); h0 = VMACHI(h0, a0_11, b_6);
    p1 = VMACLO(p1, a1_11, bs_6); h1 = VMACHI(h1, a1_11, bs_6);
    p0 = VMACLO(p0, a0_12, b_5); h0 = VMACHI(h0, a0_12, b_5);
    p1 = VMACLO(p1, a1_12, bs_5); h1 = VMACHI(h1, a1_12, bs_5);
    p0 = VMACLO(p0, a0_13, b_4); h0 = VMACHI(h0, a0_13, b_4);
    p1 = VMACLO(p1, a1_13, bs_4); h1 = VMACHI(h1, a1_13, bs_4);
    p0 = VMACLO(p0, a0_14, b_3); h0 = VMACHI(h0, a0_14, b_3);
    p1 = VMACLO(p1, a1_14, bs_3); h1 = VMACHI(h1, a1_14, bs_3);
    p0 = VMACLO(p0, a0_15, b_2); h0 = VMACHI(h0, a0_15, b_2);
    p1 = VMACLO(p1, a1_15, bs_2); h1 = VMACHI(h1, a1_15, bs_2);
    p0 = VMACLO(p0, a0_16, b_1); h0 = VMACHI(h0, a0_16, b_1);
    p1 = VMACLO(p1, a1_16, bs_1); h1 = VMACHI(h1, a1_16, bs_1);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z17 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_2, b_16); h0 = VMACHI(h0, a0_2, b_16);
    p1 = VMACLO(p1, a1_2, bs_16); h1 = VMACHI(h1, a1_2, bs_16);
    p0 = VMACLO(p0, a0_3, b_15); h0 = VMACHI(h0, a0_3, b_15);
    p1 = VMACLO(p1, a1_3, bs_15); h1 = VMACHI(h1, a1_3, bs_15);
    p0 = VMACLO(p0, a0_4, b_14); h0 = VMACHI(h0, a0_4, b_14);
    p1 = VMACLO(p1, a1_4, bs_14); h1 = VMACHI(h1, a1_4, bs_14);
    p0 = VMACLO(p0, a0_5, b_13); h0 = VMACHI(h0, a0_5, b_13);
    p1 = VMACLO(p1, a1_5, bs_13); h1 = VMACHI(h1, a1_5, bs_13);
    p0 = VMACLO(p0, a0_6, b_12); h0 = VMACHI(h0, a0_6, b_12);
    p1 = VMACLO(p1, a1_6, bs_12); h1 = VMACHI(h1, a1_6, bs_12);
    p0 = VMACLO(p0, a0_7, b_11); h0 = VMACHI(h0, a0_7, b_11);
    p1 = VMACLO(p1, a1_7, bs_11); h1 = VMACHI(h1, a1_7, bs_11);
    p0 = VMACLO(p0, a0_8, b_10); h0 = VMACHI(h0, a0_8, b_10);
    p1 = VMACLO(p1, a1_8, bs_10); h1 = VMACHI(h1, a1_8, bs_10);
    p0 = VMACLO(p0, a0_9, b_9); h0 = VMACHI(h0, a0_9, b_9);
    p1 = VMACLO(p1, a1_9, bs_9); h1 = VMACHI(h1, a1_9, bs_9);
    p0 = VMACLO(p0, a0_10, b_8); h0 = VMACHI(h0, a0_10, b_8);
    p1 = VMACLO(p1, a1_10, bs_8); h1 = VMACHI(h1, a1_10, bs_8);
    p0 = VMACLO(p0, a0_11, b_7); h0 = VMACHI(h0, a0_11, b_7);
    p1 = VMACLO(p1, a1_11, bs_7); h1 = VMACHI(h1, a1_11, bs_7);
    p0 = VMACLO(p0, a0_12, b_6); h0 = VMACHI(h0, a0_12, b_6);
    p1 = VMACLO(p1, a1_12, bs_6); h1 = VMACHI(h1, a1_12, bs_6);
    p0 = VMACLO(p0, a0_13, b_5); h0 = VMACHI(h0, a0_13, b_5);
    p1 = VMACLO(p1, a1_13, bs_5); h1 = VMACHI(h1, a1_13, bs_5);
    p0 = VMACLO(p0, a0_14, b_4); h0 = VMACHI(h0, a0_14, b_4);
    p1 = VMACLO(p1, a1_14, bs_4); h1 = VMACHI(h1, a1_14, bs_4);
    p0 = VMACLO(p0, a0_15, b_3); h0 = VMACHI(h0, a0_15, b_3);
    p1 = VMACLO(p1, a1_15, bs_3); h1 = VMACHI(h1, a1_15, bs_3);
    p0 = VMACLO(p0, a0_16, b_2); h0 = VMACHI(h0, a0_16, b_2);
    p1 = VMACLO(p1, a1_16, bs_2); h1 = VMACHI(h1, a1_16, bs_2);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z18 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_3, b_16); h0 = VMACHI(h0, a0_3, b_16);
    p1 = VMACLO(p1, a1_3, bs_16); h1 = VMACHI(h1, a1_3, bs_16);
    p0 = VMACLO(p0, a0_4, b_15); h0 = VMACHI(h0, a0_4, b_15);
    p1 = VMACLO(p1, a1_4, bs_15); h1 = VMACHI(h1, a1_4, bs_15);
    p0 = VMACLO(p0, a0_5, b_14); h0 = VMACHI(h0, a0_5, b_14);
    p1 = VMACLO(p1, a1_5, bs_14); h1 = VMACHI(h1, a1_5, bs_14);
    p0 = VMACLO(p0, a0_6, b_13); h0 = VMACHI(h0, a0_6, b_13);
    p1 = VMACLO(p1, a1_6, bs_13); h1 = VMACHI(h1, a1_6, bs_13);
    p0 = VMACLO(p0, a0_7, b_12); h0 = VMACHI(h0, a0_7, b_12);
    p1 = VMACLO(p1, a1_7, bs_12); h1 = VMACHI(h1, a1_7, bs_12);
    p0 = VMACLO(p0, a0_8, b_11); h0 = VMACHI(h0, a0_8, b_11);
    p1 = VMACLO(p1, a1_8, bs_11); h1 = VMACHI(h1, a1_8, bs_11);
    p0 = VMACLO(p0, a0_9, b_10); h0 = VMACHI(h0, a0_9, b_10);
    p1 = VMACLO(p1, a1_9, bs_10); h1 = VMACHI(h1, a1_9, bs_10);
    p0 = VMACLO(p0, a0_10, b_9); h0 = VMACHI(h0, a0_10, b_9);
    p1 = VMACLO(p1, a1_10, bs_9); h1 = VMACHI(h1, a1_10, bs_9);
    p0 = VMACLO(p0, a0_11, b_8); h0 = VMACHI(h0, a0_11, b_8);
    p1 = VMACLO(p1, a1_11, bs_8); h1 = VMACHI(h1, a1_11, bs_8);
    p0 = VMACLO(p0, a0_12, b_7); h0 = VMACHI(h0, a0_12, b_7);
    p1 = VMACLO(p1, a1_12, bs_7); h1 = VMACHI(h1, a1_12, bs_7);
    p0 = VMACLO(p0, a0_13, b_6); h0 = VMACHI(h0, a0_13, b_6);
    p1 = VMACLO(p1, a1_13, bs_6); h1 = VMACHI(h1, a1_13, bs_6);
    p0 = VMACLO(p0, a0_14, b_5); h0 = VMACHI(h0, a0_14, b_5);
    p1 = VMACLO(p1, a1_14, bs_5); h1 = VMACHI(h1, a1_14, bs_5);
    p0 = VMACLO(p0, a0_15, b_4); h0 = VMACHI(h0, a0_15, b_4);
    p1 = VMACLO(p1, a1_15, bs_4); h1 = VMACHI(h1, a1_15, bs_4);
    p0 = VMACLO(p0, a0_16, b_3); h0 = VMACHI(h0, a0_16, b_3);
    p1 = VMACLO(p1, a1_16, bs_3); h1 = VMACHI(h1, a1_16, bs_3);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z19 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_4, b_16); h0 = VMACHI(h0, a0_4, b_16);
    p1 = VMACLO(p1, a1_4, bs_16); h1 = VMACHI(h1, a1_4, bs_16);
    p0 = VMACLO(p0, a0_5, b_15); h0 = VMACHI(h0, a0_5, b_15);
    p1 = VMACLO(p1, a1_5, bs_15); h1 = VMACHI(h1, a1_5, bs_15);
    p0 = VMACLO(p0, a0_6, b_14); h0 = VMACHI(h0, a0_6, b_14);
    p1 = VMACLO(p1, a1_6, bs_14); h1 = VMACHI(h1, a1_6, bs_14);
    p0 = VMACLO(p0, a0_7, b_13); h0 = VMACHI(h0, a0_7, b_13);
    p1 = VMACLO(p1, a1_7, bs_13); h1 = VMACHI(h1, a1_7, bs_13);
    p0 = VMACLO(p0, a0_8, b_12); h0 = VMACHI(h0, a0_8, b_12);
    p1 = VMACLO(p1, a1_8, bs_12); h1 = VMACHI(h1, a1_8, bs_12);
    p0 = VMACLO(p0, a0_9, b_11); h0 = VMACHI(h0, a0_9, b_11);
    p1 = VMACLO(p1, a1_9, bs_11); h1 = VMACHI(h1, a1_9, bs_11);
    p0 = VMACLO(p0, a0_10, b_10); h0 = VMACHI(h0, a0_10, b_10);
    p1 = VMACLO(p1, a1_10, bs_10); h1 = VMACHI(h1, a1_10, bs_10);
    p0 = VMACLO(p0, a0_11, b_9); h0 = VMACHI(h0, a0_11, b_9);
    p1 = VMACLO(p1, a1_11, bs_9); h1 = VMACHI(h1, a1_11, bs_9);
    p0 = VMACLO(p0, a0_12, b_8); h0 = VMACHI(h0, a0_12, b_8);
    p1 = VMACLO(p1, a1_12, bs_8); h1 = VMACHI(h1, a1_12, bs_8);
    p0 = VMACLO(p0, a0_13, b_7); h0 = VMACHI(h0, a0_13, b_7);
    p1 = VMACLO(p1, a1_13, bs_7); h1 = VMACHI(h1, a1_13, bs_7);
    p0 = VMACLO(p0, a0_14, b_6); h0 = VMACHI(h0, a0_14, b_6);
    p1 = VMACLO(p1, a1_14, bs_6); h1 = VMACHI(h1, a1_14, bs_6);
    p0 = VMACLO(p0, a0_15, b_5); h0 = VMACHI(h0, a0_15, b_5);
    p1 = VMACLO(p1, a1_15, bs_5); h1 = VMACHI(h1, a1_15, bs_5);
    p0 = VMACLO(p0, a0_16, b_4); h0 = VMACHI(h0, a0_16, b_4);
    p1 = VMACLO(p1, a1_16, bs_4); h1 = VMACHI(h1, a1_16, bs_4);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z20 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_5, b_16); h0 = VMACHI(h0, a0_5, b_16);
    p1 = VMACLO(p1, a1_5, bs_16); h1 = VMACHI(h1, a1_5, bs_16);
    p0 = VMACLO(p0, a0_6, b_15); h0 = VMACHI(h0, a0_6, b_15);
    p1 = VMACLO(p1, a1_6, bs_15); h1 = VMACHI(h1, a1_6, bs_15);
    p0 = VMACLO(p0, a0_7, b_14); h0 = VMACHI(h0, a0_7, b_14);
    p1 = VMACLO(p1, a1_7, bs_14); h1 = VMACHI(h1, a1_7, bs_14);
    p0 = VMACLO(p0, a0_8, b_13); h0 = VMACHI(h0, a0_8, b_13);
    p1 = VMACLO(p1, a1_8, bs_13); h1 = VMACHI(h1, a1_8, bs_13);
    p0 = VMACLO(p0, a0_9, b_12); h0 = VMACHI(h0, a0_9, b_12);
    p1 = VMACLO(p1, a1_9, bs_12); h1 = VMACHI(h1, a1_9, bs_12);
    p0 = VMACLO(p0, a0_10, b_11); h0 = VMACHI(h0, a0_10, b_11);
    p1 = VMACLO(p1, a1_10, bs_11); h1 = VMACHI(h1, a1_10, bs_11);
    p0 = VMACLO(p0, a0_11, b_10); h0 = VMACHI(h0, a0_11, b_10);
    p1 = VMACLO(p1, a1_11, bs_10); h1 = VMACHI(h1, a1_11, bs_10);
    p0 = VMACLO(p0, a0_12, b_9); h0 = VMACHI(h0, a0_12, b_9);
    p1 = VMACLO(p1, a1_12, bs_9); h1 = VMACHI(h1, a1_12, bs_9);
    p0 = VMACLO(p0, a0_13, b_8); h0 = VMACHI(h0, a0_13, b_8);
    p1 = VMACLO(p1, a1_13, bs_8); h1 = VMACHI(h1, a1_13, bs_8);
    p0 = VMACLO(p0, a0_14, b_7); h0 = VMACHI(h0, a0_14, b_7);
    p1 = VMACLO(p1, a1_14, bs_7); h1 = VMACHI(h1, a1_14, bs_7);
    p0 = VMACLO(p0, a0_15, b_6); h0 = VMACHI(h0, a0_15, b_6);
    p1 = VMACLO(p1, a1_15, bs_6); h1 = VMACHI(h1, a1_15, bs_6);
    p0 = VMACLO(p0, a0_16, b_5); h0 = VMACHI(h0, a0_16, b_5);
    p1 = VMACLO(p1, a1_16, bs_5); h1 = VMACHI(h1, a1_16, bs_5);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z21 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_6, b_16); h0 = VMACHI(h0, a0_6, b_16);
    p1 = VMACLO(p1, a1_6, bs_16); h1 = VMACHI(h1, a1_6, bs_16);
    p0 = VMACLO(p0, a0_7, b_15); h0 = VMACHI(h0, a0_7, b_15);
    p1 = VMACLO(p1, a1_7, bs_15); h1 = VMACHI(h1, a1_7, bs_15);
    p0 = VMACLO(p0, a0_8, b_14); h0 = VMACHI(h0, a0_8, b_14);
    p1 = VMACLO(p1, a1_8, bs_14); h1 = VMACHI(h1, a1_8, bs_14);
    p0 = VMACLO(p0, a0_9, b_13); h0 = VMACHI(h0, a0_9, b_13);
    p1 = VMACLO(p1, a1_9, bs_13); h1 = VMACHI(h1, a1_9, bs_13);
    p0 = VMACLO(p0, a0_10, b_12); h0 = VMACHI(h0, a0_10, b_12);
    p1 = VMACLO(p1, a1_10, bs_12); h1 = VMACHI(h1, a1_10, bs_12);
    p0 = VMACLO(p0, a0_11, b_11); h0 = VMACHI(h0, a0_11, b_11);
    p1 = VMACLO(p1, a1_11, bs_11); h1 = VMACHI(h1, a1_11, bs_11);
    p0 = VMACLO(p0, a0_12, b_10); h0 = VMACHI(h0, a0_12, b_10);
    p1 = VMACLO(p1, a1_12, bs_10); h1 = VMACHI(h1, a1_12, bs_10);
    p0 = VMACLO(p0, a0_13, b_9); h0 = VMACHI(h0, a0_13, b_9);
    p1 = VMACLO(p1, a1_13, bs_9); h1 = VMACHI(h1, a1_13, bs_9);
    p0 = VMACLO(p0, a0_14, b_8); h0 = VMACHI(h0, a0_14, b_8);
    p1 = VMACLO(p1, a1_14, bs_8); h1 = VMACHI(h1, a1_14, bs_8);
    p0 = VMACLO(p0, a0_15, b_7); h0 = VMACHI(h0, a0_15, b_7);
    p1 = VMACLO(p1, a1_15, bs_7); h1 = VMACHI(h1, a1_15, bs_7);
    p0 = VMACLO(p0, a0_16, b_6); h0 = VMACHI(h0, a0_16, b_6);
    p1 = VMACLO(p1, a1_16, bs_6); h1 = VMACHI(h1, a1_16, bs_6);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z22 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_7, b_16); h0 = VMACHI(h0, a0_7, b_16);
    p1 = VMACLO(p1, a1_7, bs_16); h1 = VMACHI(h1, a1_7, bs_16);
    p0 = VMACLO(p0, a0_8, b_15); h0 = VMACHI(h0, a0_8, b_15);
    p1 = VMACLO(p1, a1_8, bs_15); h1 = VMACHI(h1, a1_8, bs_15);
    p0 = VMACLO(p0, a0_9, b_14); h0 = VMACHI(h0, a0_9, b_14);
    p1 = VMACLO(p1, a1_9, bs_14); h1 = VMACHI(h1, a1_9, bs_14);
    p0 = VMACLO(p0, a0_10, b_13); h0 = VMACHI(h0, a0_10, b_13);
    p1 = VMACLO(p1, a1_10, bs_13); h1 = VMACHI(h1, a1_10, bs_13);
    p0 = VMACLO(p0, a0_11, b_12); h0 = VMACHI(h0, a0_11, b_12);
    p1 = VMACLO(p1, a1_11, bs_12); h1 = VMACHI(h1, a1_11, bs_12);
    p0 = VMACLO(p0, a0_12, b_11); h0 = VMACHI(h0, a0_12, b_11);
    p1 = VMACLO(p1, a1_12, bs_11); h1 = VMACHI(h1, a1_12, bs_11);
    p0 = VMACLO(p0, a0_13, b_10); h0 = VMACHI(h0, a0_13, b_10);
    p1 = VMACLO(p1, a1_13, bs_10); h1 = VMACHI(h1, a1_13, bs_10);
    p0 = VMACLO(p0, a0_14, b_9); h0 = VMACHI(h0, a0_14, b_9);
    p1 = VMACLO(p1, a1_14, bs_9); h1 = VMACHI(h1, a1_14, bs_9);
    p0 = VMACLO(p0, a0_15, b_8); h0 = VMACHI(h0, a0_15, b_8);
    p1 = VMACLO(p1, a1_15, bs_8); h1 = VMACHI(h1, a1_15, bs_8);
    p0 = VMACLO(p0, a0_16, b_7); h0 = VMACHI(h0, a0_16, b_7);
    p1 = VMACLO(p1, a1_16, bs_7); h1 = VMACHI(h1, a1_16, bs_7);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z23 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_8, b_16); h0 = VMACHI(h0, a0_8, b_16);
    p1 = VMACLO(p1, a1_8, bs_16); h1 = VMACHI(h1, a1_8, bs_16);
    p0 = VMACLO(p0, a0_9, b_15); h0 = VMACHI(h0, a0_9, b_15);
    p1 = VMACLO(p1, a1_9, bs_15); h1 = VMACHI(h1, a1_9, bs_15);
    p0 = VMACLO(p0, a0_10, b_14); h0 = VMACHI(h0, a0_10, b_14);
    p1 = VMACLO(p1, a1_10, bs_14); h1 = VMACHI(h1, a1_10, bs_14);
    p0 = VMACLO(p0, a0_11, b_13); h0 = VMACHI(h0, a0_11, b_13);
    p1 = VMACLO(p1, a1_11, bs_13); h1 = VMACHI(h1, a1_11, bs_13);
    p0 = VMACLO(p0, a0_12, b_12); h0 = VMACHI(h0, a0_12, b_12);
    p1 = VMACLO(p1, a1_12, bs_12); h1 = VMACHI(h1, a1_12, bs_12);
    p0 = VMACLO(p0, a0_13, b_11); h0 = VMACHI(h0, a0_13, b_11);
    p1 = VMACLO(p1, a1_13, bs_11); h1 = VMACHI(h1, a1_13, bs_11);
    p0 = VMACLO(p0, a0_14, b_10); h0 = VMACHI(h0, a0_14, b_10);
    p1 = VMACLO(p1, a1_14, bs_10); h1 = VMACHI(h1, a1_14, bs_10);
    p0 = VMACLO(p0, a0_15, b_9); h0 = VMACHI(h0, a0_15, b_9);
    p1 = VMACLO(p1, a1_15, bs_9); h1 = VMACHI(h1, a1_15, bs_9);
    p0 = VMACLO(p0, a0_16, b_8); h0 = VMACHI(h0, a0_16, b_8);
    p1 = VMACLO(p1, a1_16, bs_8); h1 = VMACHI(h1, a1_16, bs_8);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z24 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_9, b_16); h0 = VMACHI(h0, a0_9, b_16);
    p1 = VMACLO(p1, a1_9, bs_16); h1 = VMACHI(h1, a1_9, bs_16);
    p0 = VMACLO(p0, a0_10, b_15); h0 = VMACHI(h0, a0_10, b_15);
    p1 = VMACLO(p1, a1_10, bs_15); h1 = VMACHI(h1, a1_10, bs_15);
    p0 = VMACLO(p0, a0_11, b_14); h0 = VMACHI(h0, a0_11, b_14);
    p1 = VMACLO(p1, a1_11, bs_14); h1 = VMACHI(h1, a1_11, bs_14);
    p0 = VMACLO(p0, a0_12, b_13); h0 = VMACHI(h0, a0_12, b_13);
    p1 = VMACLO(p1, a1_12, bs_13); h1 = VMACHI(h1, a1_12, bs_13);
    p0 = VMACLO(p0, a0_13, b_12); h0 = VMACHI(h0, a0_13, b_12);
    p1 = VMACLO(p1, a1_13, bs_12); h1 = VMACHI(h1, a1_13, bs_12);
    p0 = VMACLO(p0, a0_14, b_11); h0 = VMACHI(h0, a0_14, b_11);
    p1 = VMACLO(p1, a1_14, bs_11); h1 = VMACHI(h1, a1_14, bs_11);
    p0 = VMACLO(p0, a0_15, b_10); h0 = VMACHI(h0, a0_15, b_10);
    p1 = VMACLO(p1, a1_15, bs_10); h1 = VMACHI(h1, a1_15, bs_10);
    p0 = VMACLO(p0, a0_16, b_9); h0 = VMACHI(h0, a0_16, b_9);
    p1 = VMACLO(p1, a1_16, bs_9); h1 = VMACHI(h1, a1_16, bs_9);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z25 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_10, b_16); h0 = VMACHI(h0, a0_10, b_16);
    p1 = VMACLO(p1, a1_10, bs_16); h1 = VMACHI(h1, a1_10, bs_16);
    p0 = VMACLO(p0, a0_11, b_15); h0 = VMACHI(h0, a0_11, b_15);
    p1 = VMACLO(p1, a1_11, bs_15); h1 = VMACHI(h1, a1_11, bs_15);
    p0 = VMACLO(p0, a0_12, b_14); h0 = VMACHI(h0, a0_12, b_14);
    p1 = VMACLO(p1, a1_12, bs_14); h1 = VMACHI(h1, a1_12, bs_14);
    p0 = VMACLO(p0, a0_13, b_13); h0 = VMACHI(h0, a0_13, b_13);
    p1 = VMACLO(p1, a1_13, bs_13); h1 = VMACHI(h1, a1_13, bs_13);
    p0 = VMACLO(p0, a0_14, b_12); h0 = VMACHI(h0, a0_14, b_12);
    p1 = VMACLO(p1, a1_14, bs_12); h1 = VMACHI(h1, a1_14, bs_12);
    p0 = VMACLO(p0, a0_15, b_11); h0 = VMACHI(h0, a0_15, b_11);
    p1 = VMACLO(p1, a1_15, bs_11); h1 = VMACHI(h1, a1_15, bs_11);
    p0 = VMACLO(p0, a0_16, b_10); h0 = VMACHI(h0, a0_16, b_10);
    p1 = VMACLO(p1, a1_16, bs_10); h1 = VMACHI(h1, a1_16, bs_10);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z26 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_11, b_16); h0 = VMACHI(h0, a0_11, b_16);
    p1 = VMACLO(p1, a1_11, bs_16); h1 = VMACHI(h1, a1_11, bs_16);
    p0 = VMACLO(p0, a0_12, b_15); h0 = VMACHI(h0, a0_12, b_15);
    p1 = VMACLO(p1, a1_12, bs_15); h1 = VMACHI(h1, a1_12, bs_15);
    p0 = VMACLO(p0, a0_13, b_14); h0 = VMACHI(h0, a0_13, b_14);
    p1 = VMACLO(p1, a1_13, bs_14); h1 = VMACHI(h1, a1_13, bs_14);
    p0 = VMACLO(p0, a0_14, b_13); h0 = VMACHI(h0, a0_14, b_13);
    p1 = VMACLO(p1, a1_14, bs_13); h1 = VMACHI(h1, a1_14, bs_13);
    p0 = VMACLO(p0, a0_15, b_12); h0 = VMACHI(h0, a0_15, b_12);
    p1 = VMACLO(p1, a1_15, bs_12); h1 = VMACHI(h1, a1_15, bs_12);
    p0 = VMACLO(p0, a0_16, b_11); h0 = VMACHI(h0, a0_16, b_11);
    p1 = VMACLO(p1, a1_16, bs_11); h1 = VMACHI(h1, a1_16, bs_11);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z27 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_12, b_16); h0 = VMACHI(h0, a0_12, b_16);
    p1 = VMACLO(p1, a1_12, bs_16); h1 = VMACHI(h1, a1_12, bs_16);
    p0 = VMACLO(p0, a0_13, b_15); h0 = VMACHI(h0, a0_13, b_15);
    p1 = VMACLO(p1, a1_13, bs_15); h1 = VMACHI(h1, a1_13, bs_15);
    p0 = VMACLO(p0, a0_14, b_14); h0 = VMACHI(h0, a0_14, b_14);
    p1 = VMACLO(p1, a1_14, bs_14); h1 = VMACHI(h1, a1_14, bs_14);
    p0 = VMACLO(p0, a0_15, b_13); h0 = VMACHI(h0, a0_15, b_13);
    p1 = VMACLO(p1, a1_15, bs_13); h1 = VMACHI(h1, a1_15, bs_13);
    p0 = VMACLO(p0, a0_16, b_12); h0 = VMACHI(h0, a0_16, b_12);
    p1 = VMACLO(p1, a1_16, bs_12); h1 = VMACHI(h1, a1_16, bs_12);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z28 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_13, b_16); h0 = VMACHI(h0, a0_13, b_16);
    p1 = VMACLO(p1, a1_13, bs_16); h1 = VMACHI(h1, a1_13, bs_16);
    p0 = VMACLO(p0, a0_14, b_15); h0 = VMACHI(h0, a0_14, b_15);
    p1 = VMACLO(p1, a1_14, bs_15); h1 = VMACHI(h1, a1_14, bs_15);
    p0 = VMACLO(p0, a0_15, b_14); h0 = VMACHI(h0, a0_15, b_14);
    p1 = VMACLO(p1, a1_15, bs_14); h1 = VMACHI(h1, a1_15, bs_14);
    p0 = VMACLO(p0, a0_16, b_13); h0 = VMACHI(h0, a0_16, b_13);
    p1 = VMACLO(p1, a1_16, bs_13); h1 = VMACHI(h1, a1_16, bs_13);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z29 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_14, b_16); h0 = VMACHI(h0, a0_14, b_16);
    p1 = VMACLO(p1, a1_14, bs_16); h1 = VMACHI(h1, a1_14, bs_16);
    p0 = VMACLO(p0, a0_15, b_15); h0 = VMACHI(h0, a0_15, b_15);
    p1 = VMACLO(p1, a1_15, bs_15); h1 = VMACHI(h1, a1_15, bs_15);
    p0 = VMACLO(p0, a0_16, b_14); h0 = VMACHI(h0, a0_16, b_14);
    p1 = VMACLO(p1, a1_16, bs_14); h1 = VMACHI(h1, a1_16, bs_14);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z30 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_15, b_16); h0 = VMACHI(h0, a0_15, b_16);
    p1 = VMACLO(p1, a1_15, bs_16); h1 = VMACHI(h1, a1_15, bs_16);
    p0 = VMACLO(p0, a0_16, b_15); h0 = VMACHI(h0, a0_16, b_15);
    p1 = VMACLO(p1, a1_16, bs_15); h1 = VMACHI(h1, a1_16, bs_15);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z31 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_16, b_16); h0 = VMACHI(h0, a0_16, b_16);
    p1 = VMACLO(p1, a1_16, bs_16); h1 = VMACHI(h1, a1_16, bs_16);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z32 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z33 = VMBLEND(MASK_HI, diff, sum);

    z34 = VZERO;
    {
        __m512i z[FP51_PRODUCT_LIMBS] = { z0, z1, z2, z3, z4, z5, z6, z7, z8, z9, z10, z11, z12, z13, z14, z15, z16, z17, z18, z19, z20, z21, z22, z23, z24, z25, z26, z27, z28, z29, z30, z31, z32, z33, z34 };
        fp8_rdcsgn(r, z);
        // Imaginary lanes can exceed 2p but stay <3p. Real lanes stay <2p.
        fp8_cond_sub_const(r, r, P51_X2);
    }
}

void
fp2_sqr_4x2x1w(fp8_t *r, const fp8_t *a)
{
    fp8_t re_both, im_both, sum_mix, diff_mix, product, product_double;

    fp8_broadcast_low_half_4x2x1w(&re_both, a);
    fp8_broadcast_high_half_4x2x1w(&im_both, a);
    mp8_add(&sum_mix, &re_both, &im_both);
    {
        fp8_t biased_a;
        mp8_add_const(&biased_a, &re_both, P51_X8);
        mp8_sub_noborrow(&diff_mix, &biased_a, &im_both);
    }

    for (int i = 0; i < FP51_LIMBS; i++) {
        sum_mix.limb[i] = VMBLEND(MASK_HI, sum_mix.limb[i], re_both.limb[i]);
        diff_mix.limb[i] = VMBLEND(MASK_HI, diff_mix.limb[i], im_both.limb[i]);
    }

    fp8_montgomery_mul(&product, &sum_mix, &diff_mix);
    mp8_add(&product_double, &product, &product);

    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = VMBLEND(MASK_HI, product.limb[i], product_double.limb[i]);
    }
}

#define FP2_2X4X1W_IM_MASK 0x44

static void
fp8_perm0220(fp8_t *r, const fp8_t *a)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = _mm512_permutex_epi64(a->limb[i], 0x28);
    }
}

static void
fp8_permz3z2(fp8_t *r, const fp8_t *a)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = _mm512_maskz_permutex_epi64(0x55, a->limb[i], 0xFA);
    }
}

static void
fp8_permz1z0(fp8_t *r, const fp8_t *a)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = _mm512_maskz_permutex_epi64(0x55, a->limb[i], 0x50);
    }
}

void
fp2_add_2x4x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    mp8_add(r, a, b);
    fp8_cond_sub_const(r, r, P51_X2);
}

void
fp2_sub_2x4x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    fp8_sub_add2p(r, a, b);
    fp8_cond_sub_const(r, r, P51_X2);
}

void
fp2_sub_2x4x1w_add4p(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    {
        fp8_t biased_a;
        mp8_add_const(&biased_a, a, P51_X4);
        mp8_sub_noborrow(r, &biased_a, b);
    }
}

void
fp2_mul_2x4x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    fp8_t products, real_terms, imag_terms;

    fp8_broadcast_low_half_4x2x1w(&products, a);
    fp8_perm0220(&imag_terms, b);
    fp8_montgomery_mul(&products, &products, &imag_terms);
    fp8_permz1z0(&real_terms, &products);
    fp8_permz3z2(&imag_terms, &products);
    fp8_t diff, sum;

    fp8_sub_add2p(&diff, &real_terms, &imag_terms);
    fp8_cond_sub_const(&diff, &diff, P51_X2);
    mp8_add(&sum, &real_terms, &imag_terms);
    fp8_cond_sub_const(&sum, &sum, P51_X2);

    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = _mm512_mask_blend_epi64(FP2_2X4X1W_IM_MASK, diff.limb[i], sum.limb[i]);
    }

}

void
fp2_sqr_2x4x1w(fp8_t *r, const fp8_t *a)
{
    fp8_t products, square_terms, cross_terms;

    fp8_broadcast_low_half_4x2x1w(&products, a);
    fp8_perm0220(&cross_terms, a);
    fp8_montgomery_mul(&products, &products, &cross_terms);
    fp8_permz1z0(&square_terms, &products);
    fp8_permz3z2(&cross_terms, &products);
    fp8_t diff, dbl;

    fp8_sub_add2p(&diff, &square_terms, &cross_terms);
    fp8_cond_sub_const(&diff, &diff, P51_X2);
    mp8_add(&dbl, &square_terms, &square_terms);
    fp8_cond_sub_const(&dbl, &dbl, P51_X2);

    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = _mm512_mask_blend_epi64(FP2_2X4X1W_IM_MASK, diff.limb[i], dbl.limb[i]);
    }

}

#undef FP2_2X4X1W_IM_MASK

static void
fp4_repeat_low_pair_2x2x2w(fp4_t *r, const fp4_t *a)
{
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        r->zmm[i] = _mm512_permutex_epi64(a->zmm[i], 0x44);
    }
}

static void
fp4_swap_pairs_2x2x2w(fp4_t *r, const fp4_t *a)
{
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        r->zmm[i] = _mm512_permutex_epi64(a->zmm[i], 0x4E);
    }
}

static void
fp4_cond_add4p(fp4_t *r, __mmask8 add_mask_pair)
{
    fp_vec_t lane[4];

    {
        uint64_t words[8];
        for (int i = 0; i < FP51_PACKED_WORDS; i++) {
            const int hi = i + FP51_PACKED_WORDS;
            _mm512_storeu_si512((void *)words, r->zmm[i]);
            for (int j = 0; j < 4; j++) {
                lane[j][i] = words[2 * j] & FP51_MASK;
                if (hi < FP51_LIMBS) {
                    lane[j][hi] = words[2 * j + 1] & FP51_MASK;
                }
            }
        }
    }
    for (int i = 0; i < 4; i++) {
        if ((add_mask_pair & (0x3u << (2 * i))) != 0) {
            __uint128_t carry = 0;
            for (int j = 0; j < FP51_LIMBS; j++) {
                carry += (__uint128_t)lane[i][j] + P51_X4[j];
                lane[i][j] = (uint64_t)carry & FP51_MASK;
                carry >>= FP51_RADIX;
            }
        }
    }
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        const int hi = i + FP51_PACKED_WORDS;
        r->zmm[i] = VSET((hi < FP51_LIMBS) ? (long long)(lane[3][hi] & FP51_MASK) : 0,
                         (long long)(lane[3][i] & FP51_MASK),
                         (hi < FP51_LIMBS) ? (long long)(lane[2][hi] & FP51_MASK) : 0,
                         (long long)(lane[2][i] & FP51_MASK),
                         (hi < FP51_LIMBS) ? (long long)(lane[1][hi] & FP51_MASK) : 0,
                         (long long)(lane[1][i] & FP51_MASK),
                         (hi < FP51_LIMBS) ? (long long)(lane[0][hi] & FP51_MASK) : 0,
                         (long long)(lane[0][i] & FP51_MASK));
    }
}

static void
fp4_sub_add4p_local(fp4_t *r, const fp4_t *a, const fp4_t *b)
{
    fp4_t a_copy, b_copy;
    __mmask8 borrow_pair;

    if (r == a || r == b) {
        a_copy = *a;
        b_copy = *b;
        borrow_pair = fp4_sub_raw(r, &a_copy, &b_copy);
    } else {
        borrow_pair = fp4_sub_raw(r, a, b);
    }
    fp4_cond_add4p(r, borrow_pair);
}

void
fp2_mul_2x2x2w(fp4_t *r, const fp4_t *a, const fp4_t *b)
{
    fp4_t t1, t2, t3;
    __m512i tt1[FP51_PRODUCT_LIMBS], tt2[FP51_PRODUCT_LIMBS];
    __m512i hh1[FP51_PRODUCT_HIGH_LIMBS], hh2[FP51_PRODUCT_HIGH_LIMBS];
    const __mmask8 M_SUM = 0xCC;

    fp4_repeat_low_pair_2x2x2w(&t1, a);
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        t2.zmm[i] = _mm512_permutex_epi64(a->zmm[i], 0xEE);
    }

    fp4_swap_pairs_2x2x2w(&t3, b);
    fp4_product_raw(tt1, hh1, &t1, b);
    fp4_product_raw(tt2, hh2, &t2, &t3);

    for (int i = 0; i < FP51_PRODUCT_LIMBS; i++) {
        const __m512i r0 = VSUB(tt1[i], tt2[i]);
        const __m512i r1 = VADD(tt1[i], tt2[i]);
        tt1[i] = VMBLEND(M_SUM, r0, r1);
    }
    for (int i = 0; i < FP51_PRODUCT_HIGH_LIMBS; i++) {
        const __m512i r0 = VSUB(hh1[i], hh2[i]);
        const __m512i r1 = VADD(hh1[i], hh2[i]);
        hh1[i] = VMBLEND(M_SUM, r0, r1);
        tt1[i + 1] = VADD(tt1[i + 1], hh1[i]);
    }
    fp4_rdcsgn(r, tt1);
}

void
fp2_sqr_2x2x2w(fp4_t *r, const fp4_t *a)
{
    fp4_t t0, t1, t2;

    fp4_repeat_low_pair_2x2x2w(&t1, a);
    fp4_swap_pairs_2x2x2w(&t2, a);
    t0 = t1;
    fp4_add_raw(&t1, &t0, &t2);
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        t2.zmm[i] = _mm512_maskz_permutex_epi64(0x33, a->zmm[i], 0xEE);
    }

    fp4_sub_add4p_local(&t2, a, &t2);
    fp4_mont_mul(r, &t1, &t2);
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

    mp8_add(&t1, &a->re, &a->im);
    mp8_add(&t2, &b->re, &b->im);
    fp8_mul_product(tt1, &a->re, &b->re);
    fp8_mul_product(tt2, &a->im, &b->im);
    fp8_mul_product(tt3, &t1, &t2);

    fp8_mp_dblsubfast_8x1w(tt3, tt1, tt2);
    fp8_mp_subaddfast_8x1w(tt1, tt1, tt2);

    // Karatsuba subtraction leaves signed limbs, even though the sum is positive.
    fp8_rdcsgn(&r->im, tt3);
    fp8_rdc(&r->re, tt1);
    fp8_cond_sub_const(&r->im, &r->im, P51_X2);
}

void
fp2_mul_4x2x1w_1rdc(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    fp8_t t1, t2, t3;
    __m512i tt1[FP51_PRODUCT_LIMBS], tt2[FP51_PRODUCT_LIMBS];

    fp8_broadcast_low_half_4x2x1w(&t1, a);
    fp8_broadcast_high_half_4x2x1w(&t2, a);
    fp8_swap_pair_halves_4x2x1w(&t3, b);

    fp8_mul_product(tt1, &t1, b);
    fp8_mul_product(tt2, &t2, &t3);
    fp8_mp_mixaddsub_8x1w(tt1, tt1, tt2);

    fp8_rdc(r, tt1);
    fp8_cond_sub_const(r, r, P51_X2);
}
