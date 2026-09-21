#include <string.h>
#include "fpx.h"

// 8x1x1 way fp2 add/sub/mul/sqr
void fp2_add_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b) {
    mp8_add(&r->re, &a->re, &b->re);
    mp8_add(&r->im, &a->im, &b->im);
    fp8_cond_sub_const(&r->re, &r->re, P51_X2);
    fp8_cond_sub_const(&r->im, &r->im, P51_X2);
}
void fp2_sub_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b) {
    fp8_sub_add2p(&r->re, &a->re, &b->re);
    fp8_sub_add2p(&r->im, &a->im, &b->im);
    fp8_cond_sub_const(&r->re, &r->re, P51_X2);
    fp8_cond_sub_const(&r->im, &r->im, P51_X2);
}
void fp2_add_8x1x1w_raw(vfp2_t *r, const vfp2_t *a, const vfp2_t *b) {
    mp8_add(&r->re, &a->re, &b->re);
    mp8_add(&r->im, &a->im, &b->im);
}
void fp2_sub_8x1x1w_add2p(vfp2_t *r, const vfp2_t *a, const vfp2_t *b) {
    fp8_sub_add2p(&r->re, &a->re, &b->re);
    fp8_sub_add2p(&r->im, &a->im, &b->im);
}
void fp2_sub_8x1x1w_add4p(vfp2_t *r, const vfp2_t *a, const vfp2_t *b) {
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

__attribute__((always_inline)) static inline void
fp8_rdc_addp_carrylight(fp8_t *r, __m512i z[19])
{
    __m512i u;
    __m512i h3 = VZERO, h4 = VZERO, h5 = VZERO, h6 = VZERO, h7 = VZERO;
    __m512i h8 = VZERO, h9 = VZERO, h10 = VZERO, h11 = VZERO;
    __m512i h12 = VZERO, h13 = VZERO, h14 = VZERO, h15 = VZERO;
    __m512i h16 = VZERO, h17 = VZERO;
    const __m512i pc0 = VSET1(P51[2] + 1);
    const __m512i pc1 = VSET1(P51[3]);
    const __m512i pc2 = VSET1(P51[4]);
    const __m512i pc3 = VSET1(P51[5]);
    const __m512i pc4 = VSET1(P51[6]);
    const __m512i pc5 = VSET1(P51[7]);
    const __m512i pc6 = VSET1(P51[8]);

    /*
     * Signed product-domain REDC without the old full pre-carry scan.
     * Only the low Montgomery half is normalized before its u_i limbs are
     * consumed.  One unconditional pR add makes signed differences positive
     * modulo pR; the final cond_subp removes the resulting +p residue shift.
     */
    z[1] = VADD(z[1], VSRA(z[0], FP51_RADIX));  z[0] = VAND(z[0], FP51_VEC_MASK);
    z[2] = VADD(z[2], VSRA(z[1], FP51_RADIX));  z[1] = VAND(z[1], FP51_VEC_MASK);
    z[3] = VADD(z[3], VSRA(z[2], FP51_RADIX));  z[2] = VAND(z[2], FP51_VEC_MASK);
    z[4] = VADD(z[4], VSRA(z[3], FP51_RADIX));  z[3] = VAND(z[3], FP51_VEC_MASK);
    z[5] = VADD(z[5], VSRA(z[4], FP51_RADIX));  z[4] = VAND(z[4], FP51_VEC_MASK);
    z[6] = VADD(z[6], VSRA(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[7] = VADD(z[7], VSRA(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSRA(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSRA(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);

    z[9] = VADD(z[9], VSET1(P51[0]));
    z[10] = VADD(z[10], VSET1(P51[1]));
    z[11] = VADD(z[11], VSET1(P51[2]));
    z[12] = VADD(z[12], VSET1(P51[3]));
    z[13] = VADD(z[13], VSET1(P51[4]));
    z[14] = VADD(z[14], VSET1(P51[5]));
    z[15] = VADD(z[15], VSET1(P51[6]));
    z[16] = VADD(z[16], VSET1(P51[7]));
    z[17] = VADD(z[17], VSET1(P51[8]));

    u = z[0];
    z[2] = VMACLO(z[2], u, pc0);  h3 = VMACHI(h3, u, pc0);
    z[3] = VMACLO(z[3], u, pc1);  h4 = VMACHI(h4, u, pc1);
    z[4] = VMACLO(z[4], u, pc2);  h5 = VMACHI(h5, u, pc2);
    z[5] = VMACLO(z[5], u, pc3);  h6 = VMACHI(h6, u, pc3);
    z[6] = VMACLO(z[6], u, pc4);  h7 = VMACHI(h7, u, pc4);
    z[7] = VMACLO(z[7], u, pc5);  h8 = VMACHI(h8, u, pc5);
    z[8] = VMACLO(z[8], u, pc6);  h9 = VMACHI(h9, u, pc6);
    z[3] = VADD(z[3], VSRA(z[2], FP51_RADIX));  z[2] = VAND(z[2], FP51_VEC_MASK);
    z[3] = VADD(z[3], VADD(h3, h3));

    u = z[1];
    z[3] = VMACLO(z[3], u, pc0);  h4 = VMACHI(h4, u, pc0);
    z[4] = VMACLO(z[4], u, pc1);  h5 = VMACHI(h5, u, pc1);
    z[5] = VMACLO(z[5], u, pc2);  h6 = VMACHI(h6, u, pc2);
    z[6] = VMACLO(z[6], u, pc3);  h7 = VMACHI(h7, u, pc3);
    z[7] = VMACLO(z[7], u, pc4);  h8 = VMACHI(h8, u, pc4);
    z[8] = VMACLO(z[8], u, pc5);  h9 = VMACHI(h9, u, pc5);
    z[9] = VMACLO(z[9], u, pc6);  h10 = VMACHI(h10, u, pc6);
    z[4] = VADD(z[4], VSRA(z[3], FP51_RADIX));  z[3] = VAND(z[3], FP51_VEC_MASK);
    z[4] = VADD(z[4], VADD(h4, h4));

    u = z[2];
    z[4] = VMACLO(z[4], u, pc0);  h5 = VMACHI(h5, u, pc0);
    z[5] = VMACLO(z[5], u, pc1);  h6 = VMACHI(h6, u, pc1);
    z[6] = VMACLO(z[6], u, pc2);  h7 = VMACHI(h7, u, pc2);
    z[7] = VMACLO(z[7], u, pc3);  h8 = VMACHI(h8, u, pc3);
    z[8] = VMACLO(z[8], u, pc4);  h9 = VMACHI(h9, u, pc4);
    z[9] = VMACLO(z[9], u, pc5);  h10 = VMACHI(h10, u, pc5);
    z[10] = VMACLO(z[10], u, pc6);  h11 = VMACHI(h11, u, pc6);
    z[5] = VADD(z[5], VSRA(z[4], FP51_RADIX));  z[4] = VAND(z[4], FP51_VEC_MASK);
    z[5] = VADD(z[5], VADD(h5, h5));

    u = z[3];
    z[5] = VMACLO(z[5], u, pc0);  h6 = VMACHI(h6, u, pc0);
    z[6] = VMACLO(z[6], u, pc1);  h7 = VMACHI(h7, u, pc1);
    z[7] = VMACLO(z[7], u, pc2);  h8 = VMACHI(h8, u, pc2);
    z[8] = VMACLO(z[8], u, pc3);  h9 = VMACHI(h9, u, pc3);
    z[9] = VMACLO(z[9], u, pc4);  h10 = VMACHI(h10, u, pc4);
    z[10] = VMACLO(z[10], u, pc5);  h11 = VMACHI(h11, u, pc5);
    z[11] = VMACLO(z[11], u, pc6);  h12 = VMACHI(h12, u, pc6);
    z[6] = VADD(z[6], VSRA(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[6] = VADD(z[6], VADD(h6, h6));

    u = z[4];
    z[6] = VMACLO(z[6], u, pc0);  h7 = VMACHI(h7, u, pc0);
    z[7] = VMACLO(z[7], u, pc1);  h8 = VMACHI(h8, u, pc1);
    z[8] = VMACLO(z[8], u, pc2);  h9 = VMACHI(h9, u, pc2);
    z[9] = VMACLO(z[9], u, pc3);  h10 = VMACHI(h10, u, pc3);
    z[10] = VMACLO(z[10], u, pc4);  h11 = VMACHI(h11, u, pc4);
    z[11] = VMACLO(z[11], u, pc5);  h12 = VMACHI(h12, u, pc5);
    z[12] = VMACLO(z[12], u, pc6);  h13 = VMACHI(h13, u, pc6);
    z[7] = VADD(z[7], VSRA(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[7] = VADD(z[7], VADD(h7, h7));

    u = z[5];
    z[7] = VMACLO(z[7], u, pc0);  h8 = VMACHI(h8, u, pc0);
    z[8] = VMACLO(z[8], u, pc1);  h9 = VMACHI(h9, u, pc1);
    z[9] = VMACLO(z[9], u, pc2);  h10 = VMACHI(h10, u, pc2);
    z[10] = VMACLO(z[10], u, pc3);  h11 = VMACHI(h11, u, pc3);
    z[11] = VMACLO(z[11], u, pc4);  h12 = VMACHI(h12, u, pc4);
    z[12] = VMACLO(z[12], u, pc5);  h13 = VMACHI(h13, u, pc5);
    z[13] = VMACLO(z[13], u, pc6);  h14 = VMACHI(h14, u, pc6);
    z[8] = VADD(z[8], VSRA(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[8] = VADD(z[8], VADD(h8, h8));

    u = z[6];
    z[8] = VMACLO(z[8], u, pc0);  h9 = VMACHI(h9, u, pc0);
    z[9] = VMACLO(z[9], u, pc1);  h10 = VMACHI(h10, u, pc1);
    z[10] = VMACLO(z[10], u, pc2);  h11 = VMACHI(h11, u, pc2);
    z[11] = VMACLO(z[11], u, pc3);  h12 = VMACHI(h12, u, pc3);
    z[12] = VMACLO(z[12], u, pc4);  h13 = VMACHI(h13, u, pc4);
    z[13] = VMACLO(z[13], u, pc5);  h14 = VMACHI(h14, u, pc5);
    z[14] = VMACLO(z[14], u, pc6);  h15 = VMACHI(h15, u, pc6);
    z[9] = VADD(z[9], VSRA(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[9] = VADD(z[9], VADD(h9, h9));

    u = z[7];
    z[9] = VMACLO(z[9], u, pc0);  h10 = VMACHI(h10, u, pc0);
    z[10] = VMACLO(z[10], u, pc1);  h11 = VMACHI(h11, u, pc1);
    z[11] = VMACLO(z[11], u, pc2);  h12 = VMACHI(h12, u, pc2);
    z[12] = VMACLO(z[12], u, pc3);  h13 = VMACHI(h13, u, pc3);
    z[13] = VMACLO(z[13], u, pc4);  h14 = VMACHI(h14, u, pc4);
    z[14] = VMACLO(z[14], u, pc5);  h15 = VMACHI(h15, u, pc5);
    z[15] = VMACLO(z[15], u, pc6);  h16 = VMACHI(h16, u, pc6);
    z[10] = VADD(z[10], VSRA(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[10] = VADD(z[10], VADD(h10, h10));

    u = z[8];
    z[10] = VMACLO(z[10], u, pc0);  h11 = VMACHI(h11, u, pc0);
    z[11] = VMACLO(z[11], u, pc1);  h12 = VMACHI(h12, u, pc1);
    z[12] = VMACLO(z[12], u, pc2);  h13 = VMACHI(h13, u, pc2);
    z[13] = VMACLO(z[13], u, pc3);  h14 = VMACHI(h14, u, pc3);
    z[14] = VMACLO(z[14], u, pc4);  h15 = VMACHI(h15, u, pc4);
    z[15] = VMACLO(z[15], u, pc5);  h16 = VMACHI(h16, u, pc5);
    z[16] = VMACLO(z[16], u, pc6);  h17 = VMACHI(h17, u, pc6);
    z[11] = VADD(z[11], VSRA(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[11] = VADD(z[11], VADD(h11, h11));

    z[12] = VADD(z[12], VSRA(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[12] = VADD(z[12], VADD(h12, h12));
    z[13] = VADD(z[13], VSRA(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[13] = VADD(z[13], VADD(h13, h13));
    z[14] = VADD(z[14], VSRA(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[14] = VADD(z[14], VADD(h14, h14));
    z[15] = VADD(z[15], VSRA(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[15] = VADD(z[15], VADD(h15, h15));
    z[16] = VADD(z[16], VSRA(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[16] = VADD(z[16], VADD(h16, h16));
    z[17] = VADD(z[17], VSRA(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[17] = VADD(z[17], VADD(h17, h17));
    z[18] = VADD(z[18], VSRA(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[18] = VAND(z[18], FP51_VEC_MASK);

    r->limb[0] = z[9];   r->limb[1] = z[10];  r->limb[2] = z[11];
    r->limb[3] = z[12];  r->limb[4] = z[13];  r->limb[5] = z[14];
    r->limb[6] = z[15];  r->limb[7] = z[16];  r->limb[8] = z[17];
    fp8_cond_sub_const(r, r, P51);
}

void fp2_mul_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b) {
    fp8_t a_sum, b_sum;
    __m512i ps, p0, p1, hs, h0, h1;
    __m512i zr[19], zi[19];

    mp8_add(&a_sum, &a->re, &a->im);
    mp8_add(&b_sum, &b->re, &b->im);

    const __m512i ar_0 = a->re.limb[0], ar_1 = a->re.limb[1], ar_2 = a->re.limb[2];
    const __m512i ar_3 = a->re.limb[3], ar_4 = a->re.limb[4], ar_5 = a->re.limb[5];
    const __m512i ar_6 = a->re.limb[6], ar_7 = a->re.limb[7], ar_8 = a->re.limb[8];
    const __m512i ai_0 = a->im.limb[0], ai_1 = a->im.limb[1], ai_2 = a->im.limb[2];
    const __m512i ai_3 = a->im.limb[3], ai_4 = a->im.limb[4], ai_5 = a->im.limb[5];
    const __m512i ai_6 = a->im.limb[6], ai_7 = a->im.limb[7], ai_8 = a->im.limb[8];
    const __m512i br_0 = b->re.limb[0], br_1 = b->re.limb[1], br_2 = b->re.limb[2];
    const __m512i br_3 = b->re.limb[3], br_4 = b->re.limb[4], br_5 = b->re.limb[5];
    const __m512i br_6 = b->re.limb[6], br_7 = b->re.limb[7], br_8 = b->re.limb[8];
    const __m512i bi_0 = b->im.limb[0], bi_1 = b->im.limb[1], bi_2 = b->im.limb[2];
    const __m512i bi_3 = b->im.limb[3], bi_4 = b->im.limb[4], bi_5 = b->im.limb[5];
    const __m512i bi_6 = b->im.limb[6], bi_7 = b->im.limb[7], bi_8 = b->im.limb[8];
    const __m512i as_0 = a_sum.limb[0], as_1 = a_sum.limb[1], as_2 = a_sum.limb[2];
    const __m512i as_3 = a_sum.limb[3], as_4 = a_sum.limb[4], as_5 = a_sum.limb[5];
    const __m512i as_6 = a_sum.limb[6], as_7 = a_sum.limb[7], as_8 = a_sum.limb[8];
    const __m512i bs_0 = b_sum.limb[0], bs_1 = b_sum.limb[1], bs_2 = b_sum.limb[2];
    const __m512i bs_3 = b_sum.limb[3], bs_4 = b_sum.limb[4], bs_5 = b_sum.limb[5];
    const __m512i bs_6 = b_sum.limb[6], bs_7 = b_sum.limb[7], bs_8 = b_sum.limb[8];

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
    zr[9] = VSUB(p0, p1);
    zi[9] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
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
    zr[10] = VSUB(p0, p1);
    zi[10] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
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
    zr[11] = VSUB(p0, p1);
    zi[11] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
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
    zr[12] = VSUB(p0, p1);
    zi[12] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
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
    zr[13] = VSUB(p0, p1);
    zi[13] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_6, bs_8); hs = VMACHI(hs, as_6, bs_8);
    p0 = VMACLO(p0, ar_6, br_8); h0 = VMACHI(h0, ar_6, br_8);
    p1 = VMACLO(p1, ai_6, bi_8); h1 = VMACHI(h1, ai_6, bi_8);
    ps = VMACLO(ps, as_7, bs_7); hs = VMACHI(hs, as_7, bs_7);
    p0 = VMACLO(p0, ar_7, br_7); h0 = VMACHI(h0, ar_7, br_7);
    p1 = VMACLO(p1, ai_7, bi_7); h1 = VMACHI(h1, ai_7, bi_7);
    ps = VMACLO(ps, as_8, bs_6); hs = VMACHI(hs, as_8, bs_6);
    p0 = VMACLO(p0, ar_8, br_6); h0 = VMACHI(h0, ar_8, br_6);
    p1 = VMACLO(p1, ai_8, bi_6); h1 = VMACHI(h1, ai_8, bi_6);
    zr[14] = VSUB(p0, p1);
    zi[14] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_7, bs_8); hs = VMACHI(hs, as_7, bs_8);
    p0 = VMACLO(p0, ar_7, br_8); h0 = VMACHI(h0, ar_7, br_8);
    p1 = VMACLO(p1, ai_7, bi_8); h1 = VMACHI(h1, ai_7, bi_8);
    ps = VMACLO(ps, as_8, bs_7); hs = VMACHI(hs, as_8, bs_7);
    p0 = VMACLO(p0, ar_8, br_7); h0 = VMACHI(h0, ar_8, br_7);
    p1 = VMACLO(p1, ai_8, bi_7); h1 = VMACHI(h1, ai_8, bi_7);
    zr[15] = VSUB(p0, p1);
    zi[15] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    ps = VMACLO(ps, as_8, bs_8); hs = VMACHI(hs, as_8, bs_8);
    p0 = VMACLO(p0, ar_8, br_8); h0 = VMACHI(h0, ar_8, br_8);
    p1 = VMACLO(p1, ai_8, bi_8); h1 = VMACHI(h1, ai_8, bi_8);
    zr[16] = VSUB(p0, p1);
    zi[16] = VSUB(VSUB(ps, p0), p1);

    ps = VADD(hs, hs); p0 = VADD(h0, h0); p1 = VADD(h1, h1);
    hs = VZERO; h0 = VZERO; h1 = VZERO;
    zr[17] = VSUB(p0, p1);
    zi[17] = VSUB(VSUB(ps, p0), p1);
    zr[18] = VZERO;
    zi[18] = VZERO;

    fp8_rdc_addp_carrylight(&r->re, zr);
    fp8_rdc_addp_carrylight(&r->im, zi);
}

void fp2_sqr_8x1x1w(vfp2_t *r, const vfp2_t *a) {
    fp8_t t0, t1;
    fp8_t a_re_copy, a_im_copy;
    const fp8_t *a_re = &a->re;
    const fp8_t *a_im = &a->im;

    if (r == a) {
        a_re_copy = a->re;
        a_im_copy = a->im;
        a_re = &a_re_copy;
        a_im = &a_im_copy;
    }

    /* r = (a0 + a1)(a0 - a1) + 2*a0*a1*i. */
    mp8_add(&t0, a_re, a_im);        // t0 = a0 + a1 [16p], inputs [8p]
    {
        fp8_t biased_a;
        mp8_add_const(&biased_a, a_re, P51_X8);
        mp8_sub_noborrow(&t1, &biased_a, a_im);
    }            // t1 = a0 - a1 [16p], inputs [8p]
    fp8_montgomery_mul(&r->im, a_re, a_im);    // r1 = a0*a1 [2p]
    mp8_add(&r->im, &r->im, &r->im); // r1 = 2*a0*a1 [4p]
    fp8_cond_sub_const(&r->im, &r->im, P51_X2);           // r1 [2p]
    fp8_montgomery_mul(&r->re, &t0, &t1);      // r0 = (a0 + a1)(a0 - a1) [2p]
}
//4x1x2 way fp2 add/sub/mul/sqr
static void
fp4_cond_add4p(fp4_t *r, __mmask8 add_mask_pair)
{
    fp4_t p;
    const __mmask8 k_lo = add_mask_pair & MASK_LO;
    const __mmask8 k_hi = add_mask_pair & MASK_HI;
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i t, c = VZERO;

    p.zmm[0] = VSET(P51_X4[5], P51_X4[0], P51_X4[5], P51_X4[0],
                    P51_X4[5], P51_X4[0], P51_X4[5], P51_X4[0]);
    p.zmm[1] = VSET(P51_X4[6], P51_X4[1], P51_X4[6], P51_X4[1],
                    P51_X4[6], P51_X4[1], P51_X4[6], P51_X4[1]);
    p.zmm[2] = VSET(P51_X4[7], P51_X4[2], P51_X4[7], P51_X4[2],
                    P51_X4[7], P51_X4[2], P51_X4[7], P51_X4[2]);
    p.zmm[3] = VSET(P51_X4[8], P51_X4[3], P51_X4[8], P51_X4[3],
                    P51_X4[8], P51_X4[3], P51_X4[8], P51_X4[3]);
    p.zmm[4] = VSET(0, P51_X4[4], 0, P51_X4[4],
                    0, P51_X4[4], 0, P51_X4[4]);

    // Add 4p over limbs 0..4 in even lanes selected by k_lo.
    t = VMADD(r->zmm[0], k_lo, r->zmm[0], p.zmm[0]);
    t = VMADD(t, k_lo, t, c);
    r->zmm[0] = VMAND(r->zmm[0], k_lo, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_lo, VSHR(t, FP51_RADIX));
    t = VMADD(r->zmm[1], k_lo, r->zmm[1], p.zmm[1]);
    t = VMADD(t, k_lo, t, c);
    r->zmm[1] = VMAND(r->zmm[1], k_lo, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_lo, VSHR(t, FP51_RADIX));
    t = VMADD(r->zmm[2], k_lo, r->zmm[2], p.zmm[2]);
    t = VMADD(t, k_lo, t, c);
    r->zmm[2] = VMAND(r->zmm[2], k_lo, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_lo, VSHR(t, FP51_RADIX));
    t = VMADD(r->zmm[3], k_lo, r->zmm[3], p.zmm[3]);
    t = VMADD(t, k_lo, t, c);
    r->zmm[3] = VMAND(r->zmm[3], k_lo, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_lo, VSHR(t, FP51_RADIX));
    t = VMADD(r->zmm[4], k_lo, r->zmm[4], p.zmm[4]);
    t = VMADD(t, k_lo, t, c);
    r->zmm[4] = VMAND(r->zmm[4], k_lo, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_lo, VSHR(t, FP51_RADIX));

    // Carry from limb4 to limb5 inside each selected 4x2 pair.
    c = VPERMV(pair_idx, c);

    // Add 4p over limbs 5..8 in odd lanes selected by k_hi.
    t = VMADD(r->zmm[0], k_hi, r->zmm[0], p.zmm[0]);
    t = VMADD(t, k_hi, t, c);
    r->zmm[0] = VMAND(r->zmm[0], k_hi, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_hi, VSHR(t, FP51_RADIX));
    t = VMADD(r->zmm[1], k_hi, r->zmm[1], p.zmm[1]);
    t = VMADD(t, k_hi, t, c);
    r->zmm[1] = VMAND(r->zmm[1], k_hi, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_hi, VSHR(t, FP51_RADIX));
    t = VMADD(r->zmm[2], k_hi, r->zmm[2], p.zmm[2]);
    t = VMADD(t, k_hi, t, c);
    r->zmm[2] = VMAND(r->zmm[2], k_hi, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_hi, VSHR(t, FP51_RADIX));
    t = VMADD(r->zmm[3], k_hi, r->zmm[3], p.zmm[3]);
    t = VMADD(t, k_hi, t, c);
    r->zmm[3] = VMAND(r->zmm[3], k_hi, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_hi, VSHR(t, FP51_RADIX));

    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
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

// 4x2x1 way fp2 add/sub/mul/sqr
// |a1|a0|b1|b0|...| 4 elements packed in 2 lanes using fp8_t
// a1|a0 -> a0|a1
static void fp8_swap_pair_halves_4x2x1w(fp8_t *r, const fp8_t *a)
{
    r->limb[0] = VSHUF(a->limb[0], 0x4E);
    r->limb[1] = VSHUF(a->limb[1], 0x4E);
    r->limb[2] = VSHUF(a->limb[2], 0x4E);
    r->limb[3] = VSHUF(a->limb[3], 0x4E);
    r->limb[4] = VSHUF(a->limb[4], 0x4E);
    r->limb[5] = VSHUF(a->limb[5], 0x4E);
    r->limb[6] = VSHUF(a->limb[6], 0x4E);
    r->limb[7] = VSHUF(a->limb[7], 0x4E);
    r->limb[8] = VSHUF(a->limb[8], 0x4E);
}
// a1|a0 -> a0|a0
static void fp8_broadcast_low_half_4x2x1w(fp8_t *r, const fp8_t *a)
{
    r->limb[0] = VSHUF(a->limb[0], 0x44);
    r->limb[1] = VSHUF(a->limb[1], 0x44);
    r->limb[2] = VSHUF(a->limb[2], 0x44);
    r->limb[3] = VSHUF(a->limb[3], 0x44);
    r->limb[4] = VSHUF(a->limb[4], 0x44);
    r->limb[5] = VSHUF(a->limb[5], 0x44);
    r->limb[6] = VSHUF(a->limb[6], 0x44);
    r->limb[7] = VSHUF(a->limb[7], 0x44);
    r->limb[8] = VSHUF(a->limb[8], 0x44);
}
// a1|a0 -> a1|a1
static void fp8_broadcast_high_half_4x2x1w(fp8_t *r, const fp8_t *a)
{
    r->limb[0] = VSHUF(a->limb[0], 0xEE);
    r->limb[1] = VSHUF(a->limb[1], 0xEE);
    r->limb[2] = VSHUF(a->limb[2], 0xEE);
    r->limb[3] = VSHUF(a->limb[3], 0xEE);
    r->limb[4] = VSHUF(a->limb[4], 0xEE);
    r->limb[5] = VSHUF(a->limb[5], 0xEE);
    r->limb[6] = VSHUF(a->limb[6], 0xEE);
    r->limb[7] = VSHUF(a->limb[7], 0xEE);
    r->limb[8] = VSHUF(a->limb[8], 0xEE);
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
    if (r == b) {
        fp8_t b_copy = *b;
        fp8_sub_add2p(r, a, &b_copy);
        fp8_cond_sub_const(r, r, P51_X2);
        return;
    }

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

// a = a1|a0|a3|a2....., b = b1|b0|....
void fp2_mul_4x2x1w(fp8_t *r, const fp8_t *a, const fp8_t *b) {
    fp8_t a0_both, a1_both, b_swapped;
    __m512i p0, p1, h0, h1, diff, sum;
    __m512i z0, z1, z2, z3, z4, z5, z6, z7, z8, z9;
    __m512i z10, z11, z12, z13, z14, z15, z16, z17, z18;

    fp8_broadcast_low_half_4x2x1w(&a0_both, a);
    fp8_broadcast_high_half_4x2x1w(&a1_both, a);
    fp8_swap_pair_halves_4x2x1w(&b_swapped, b);

    const __m512i a0_0 = a0_both.limb[0], a0_1 = a0_both.limb[1], a0_2 = a0_both.limb[2];
    const __m512i a0_3 = a0_both.limb[3], a0_4 = a0_both.limb[4], a0_5 = a0_both.limb[5];
    const __m512i a0_6 = a0_both.limb[6], a0_7 = a0_both.limb[7], a0_8 = a0_both.limb[8];
    const __m512i a1_0 = a1_both.limb[0], a1_1 = a1_both.limb[1], a1_2 = a1_both.limb[2];
    const __m512i a1_3 = a1_both.limb[3], a1_4 = a1_both.limb[4], a1_5 = a1_both.limb[5];
    const __m512i a1_6 = a1_both.limb[6], a1_7 = a1_both.limb[7], a1_8 = a1_both.limb[8];
    const __m512i b_0 = b->limb[0], b_1 = b->limb[1], b_2 = b->limb[2];
    const __m512i b_3 = b->limb[3], b_4 = b->limb[4], b_5 = b->limb[5];
    const __m512i b_6 = b->limb[6], b_7 = b->limb[7], b_8 = b->limb[8];
    const __m512i bs_0 = b_swapped.limb[0], bs_1 = b_swapped.limb[1], bs_2 = b_swapped.limb[2];
    const __m512i bs_3 = b_swapped.limb[3], bs_4 = b_swapped.limb[4], bs_5 = b_swapped.limb[5];
    const __m512i bs_6 = b_swapped.limb[6], bs_7 = b_swapped.limb[7], bs_8 = b_swapped.limb[8];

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
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z9 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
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
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z10 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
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
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z11 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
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
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z12 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_5, b_8); h0 = VMACHI(h0, a0_5, b_8);
    p1 = VMACLO(p1, a1_5, bs_8); h1 = VMACHI(h1, a1_5, bs_8);
    p0 = VMACLO(p0, a0_6, b_7); h0 = VMACHI(h0, a0_6, b_7);
    p1 = VMACLO(p1, a1_6, bs_7); h1 = VMACHI(h1, a1_6, bs_7);
    p0 = VMACLO(p0, a0_7, b_6); h0 = VMACHI(h0, a0_7, b_6);
    p1 = VMACLO(p1, a1_7, bs_6); h1 = VMACHI(h1, a1_7, bs_6);
    p0 = VMACLO(p0, a0_8, b_5); h0 = VMACHI(h0, a0_8, b_5);
    p1 = VMACLO(p1, a1_8, bs_5); h1 = VMACHI(h1, a1_8, bs_5);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z13 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_6, b_8); h0 = VMACHI(h0, a0_6, b_8);
    p1 = VMACLO(p1, a1_6, bs_8); h1 = VMACHI(h1, a1_6, bs_8);
    p0 = VMACLO(p0, a0_7, b_7); h0 = VMACHI(h0, a0_7, b_7);
    p1 = VMACLO(p1, a1_7, bs_7); h1 = VMACHI(h1, a1_7, bs_7);
    p0 = VMACLO(p0, a0_8, b_6); h0 = VMACHI(h0, a0_8, b_6);
    p1 = VMACLO(p1, a1_8, bs_6); h1 = VMACHI(h1, a1_8, bs_6);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z14 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_7, b_8); h0 = VMACHI(h0, a0_7, b_8);
    p1 = VMACLO(p1, a1_7, bs_8); h1 = VMACHI(h1, a1_7, bs_8);
    p0 = VMACLO(p0, a0_8, b_7); h0 = VMACHI(h0, a0_8, b_7);
    p1 = VMACLO(p1, a1_8, bs_7); h1 = VMACHI(h1, a1_8, bs_7);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z15 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    p0 = VMACLO(p0, a0_8, b_8); h0 = VMACHI(h0, a0_8, b_8);
    p1 = VMACLO(p1, a1_8, bs_8); h1 = VMACHI(h1, a1_8, bs_8);
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z16 = VMBLEND(MASK_HI, diff, sum);

    p0 = VADD(h0, h0); p1 = VADD(h1, h1); h0 = VZERO; h1 = VZERO;
    diff = VSUB(p0, p1); sum = VADD(p0, p1);
    z17 = VMBLEND(MASK_HI, diff, sum);

    z18 = VZERO;
    {
        __m512i z[19] = { z0, z1, z2, z3, z4, z5, z6, z7, z8, z9,
                          z10, z11, z12, z13, z14, z15, z16, z17, z18 };
        fp8_rdc_addp_carrylight(r, z);
    }
}

void fp2_sqr_4x2x1w(fp8_t *r, const fp8_t *a) {
    fp8_t re_both, im_both, sum_mix, diff_mix, product, product_double;

    // INPUT  a  : im | re | im | re | im | re | im | re
    // OUTPUT r  : 2*re*im | re^2-im^2 | ... with re in even lanes and im in odd lanes
    fp8_broadcast_low_half_4x2x1w(&re_both, a);  // re | re
    fp8_broadcast_high_half_4x2x1w(&im_both, a); // im | im
    mp8_add(&sum_mix, &re_both, &im_both); // re+im | re+im [16p], inputs [8p]
    {
        fp8_t biased_a;
        mp8_add_const(&biased_a, &re_both, P51_X8);
        mp8_sub_noborrow(&diff_mix, &biased_a, &im_both);
    }    // re-im | re-im [16p], inputs [8p]

    for (int i = 0; i < FP51_LIMBS; i++) {
        sum_mix.limb[i] = VMBLEND(MASK_HI, sum_mix.limb[i], re_both.limb[i]); // re | re+im
        diff_mix.limb[i] = VMBLEND(MASK_HI, diff_mix.limb[i], im_both.limb[i]); // im | re-im
    }

    fp8_montgomery_mul(&product, &sum_mix, &diff_mix); // re*im | (re+im)(re-im) [2p], REDC reset
    mp8_add(&product_double, &product, &product); // 2*re*im | 2*(re^2-im^2) [4p]
    fp8_cond_sub_const(&product_double, &product_double, P51_X2);      // product_double [2p]

    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = VMBLEND(MASK_HI, product.limb[i], product_double.limb[i]);
    }
}

// 2x4x1 way fp2 add/sub/mul/sqr
// Layout per limb: lane0=re0, lane2=im0, lane4=re1, lane6=im1; odd lanes are zero.
#define FP2_2X4X1W_IM_MASK 0x44

// a = a3 | a2 | a1 | a0 -> a0 | a2 | a2 | a0
static void fp8_perm0220(fp8_t *r, const fp8_t *a)
{   //_MM_SHUFFLE(2, 0, 2, 0)
    r->limb[0] = _mm512_permutex_epi64(a->limb[0],0x28 );
    r->limb[1] = _mm512_permutex_epi64(a->limb[1],0x28 );
    r->limb[2] = _mm512_permutex_epi64(a->limb[2],0x28 );
    r->limb[3] = _mm512_permutex_epi64(a->limb[3],0x28 );
    r->limb[4] = _mm512_permutex_epi64(a->limb[4],0x28 );
    r->limb[5] = _mm512_permutex_epi64(a->limb[5],0x28 );
    r->limb[6] = _mm512_permutex_epi64(a->limb[6],0x28 );
    r->limb[7] = _mm512_permutex_epi64(a->limb[7],0x28 );
    r->limb[8] = _mm512_permutex_epi64(a->limb[8],0x28 );
}
// a = a3 | a2 | a1 | a0 -> 0 | a3 | 0 | a2
static void fp8_permz3z2(fp8_t *r ,const fp8_t *a)
{
    r->limb[0] = _mm512_maskz_permutex_epi64(0x55, a->limb[0] ,0xFA);
    r->limb[1] = _mm512_maskz_permutex_epi64(0x55, a->limb[1] ,0xFA);
    r->limb[2] = _mm512_maskz_permutex_epi64(0x55, a->limb[2] ,0xFA);
    r->limb[3] = _mm512_maskz_permutex_epi64(0x55, a->limb[3] ,0xFA);
    r->limb[4] = _mm512_maskz_permutex_epi64(0x55, a->limb[4] ,0xFA);
    r->limb[5] = _mm512_maskz_permutex_epi64(0x55, a->limb[5] ,0xFA);
    r->limb[6] = _mm512_maskz_permutex_epi64(0x55, a->limb[6] ,0xFA);
    r->limb[7] = _mm512_maskz_permutex_epi64(0x55, a->limb[7] ,0xFA);
    r->limb[8] = _mm512_maskz_permutex_epi64(0x55, a->limb[8] ,0xFA);
}
// a = a3 | a2 | a1 | a0 -> 0 | a1 | 0 | a0
static void fp8_permz1z0(fp8_t *r ,const fp8_t *a)
{
    r->limb[0] = _mm512_maskz_permutex_epi64(0x55, a->limb[0] ,0x50);
    r->limb[1] = _mm512_maskz_permutex_epi64(0x55, a->limb[1] ,0x50);
    r->limb[2] = _mm512_maskz_permutex_epi64(0x55, a->limb[2] ,0x50);
    r->limb[3] = _mm512_maskz_permutex_epi64(0x55, a->limb[3] ,0x50);
    r->limb[4] = _mm512_maskz_permutex_epi64(0x55, a->limb[4] ,0x50);
    r->limb[5] = _mm512_maskz_permutex_epi64(0x55, a->limb[5] ,0x50);
    r->limb[6] = _mm512_maskz_permutex_epi64(0x55, a->limb[6] ,0x50);
    r->limb[7] = _mm512_maskz_permutex_epi64(0x55, a->limb[7] ,0x50);
    r->limb[8] = _mm512_maskz_permutex_epi64(0x55, a->limb[8] ,0x50);
}

void
fp2_add_2x4x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    /* Active 2x4x1 lanes are independent field elements, so fp2 add is packed fp add. */
    mp8_add(r, a, b);
    fp8_cond_sub_const(r, r, P51_X2);
}

void
fp2_sub_2x4x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    if (r == b) {
        fp8_t b_copy = *b;
        fp8_sub_add2p(r, a, &b_copy);
        fp8_cond_sub_const(r, r, P51_X2);
        return;
    }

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

// Inputs are lane-packed as lane0=re0, lane2=im0, lane4=re1, lane6=im1.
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

    fp8_sub_add2p(&diff, &real_terms, &imag_terms);    // diff = rr - ii [4p], inputs [2p]
    fp8_cond_sub_const(&diff, &diff, P51_X2);                   // diff [2p]
    mp8_add(&sum, &real_terms, &imag_terms); // sum = ri + ir [4p], inputs [2p]
    fp8_cond_sub_const(&sum, &sum, P51_X2);                     // sum [2p]

    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = _mm512_mask_blend_epi64(FP2_2X4X1W_IM_MASK,
                                             diff.limb[i],
                                             sum.limb[i]);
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

    fp8_sub_add2p(&diff, &square_terms, &cross_terms);     // diff = rr - yy [4p], inputs [2p]
    fp8_cond_sub_const(&diff, &diff, P51_X2);                       // diff [2p]
    mp8_add(&dbl, &square_terms, &square_terms); // dbl = 2xy [4p], inputs [2p]
    fp8_cond_sub_const(&dbl, &dbl, P51_X2);                         // dbl [2p]

    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = _mm512_mask_blend_epi64(FP2_2X4X1W_IM_MASK,
                                             diff.limb[i],
                                             dbl.limb[i]);
    }

}

#undef FP2_2X4X1W_IM_MASK

// 2x2x2 way fp2 mul/sqr
// helper functions for 2x2x2 way fp2 mul/sqr
// a = a3 | a2 | a1 | a0 -> a1 | a0 | a1 | a0
static void fp4_repeat_low_pair_2x2x2w(fp4_t *r, const fp4_t *a)
{   //_MM_SHUFFLE(1, 0, 1, 0)
    r->zmm[0] = _mm512_permutex_epi64(a->zmm[0],0x44 );
    r->zmm[1] = _mm512_permutex_epi64(a->zmm[1],0x44 );
    r->zmm[2] = _mm512_permutex_epi64(a->zmm[2],0x44 );
    r->zmm[3] = _mm512_permutex_epi64(a->zmm[3],0x44 );
    r->zmm[4] = _mm512_permutex_epi64(a->zmm[4],0x44 );
}
// a = a3 | a2 | a1 | a0 -> a1 | a0 | a3 | a2
static void fp4_swap_pairs_2x2x2w(fp4_t *r, const fp4_t *a)
{   //_MM_SHUFFLE(1, 0, 3, 2)
    r->zmm[0] = _mm512_permutex_epi64(a->zmm[0],0x4E );
    r->zmm[1] = _mm512_permutex_epi64(a->zmm[1],0x4E );
    r->zmm[2] = _mm512_permutex_epi64(a->zmm[2],0x4E );
    r->zmm[3] = _mm512_permutex_epi64(a->zmm[3],0x4E );
    r->zmm[4] = _mm512_permutex_epi64(a->zmm[4],0x4E );
}
// Assume inputs a and b are in the format of <a1 | a0> and <b1 | b0>.
void fp2_mul_2x2x2w(fp4_t *r, const fp4_t *a, const fp4_t *b){
    fp4_t t1, t2, t3;
    __m512i tt1[FP51_PRODUCT_LIMBS], tt2[FP51_PRODUCT_LIMBS];
    __m512i hh1[FP51_PRODUCT_HIGH_LIMBS], hh2[FP51_PRODUCT_HIGH_LIMBS];
    const __mmask8 M_SUM = 0xCC; // lanes 2,3,6,7 -> fp2 imaginary elements 1 and 3

    fp4_repeat_low_pair_2x2x2w(&t1, a);   // t1 = a0 | a0, inputs [4p]
    t2.zmm[0] = _mm512_permutex_epi64(a->zmm[0],0xEE );
    t2.zmm[1] = _mm512_permutex_epi64(a->zmm[1],0xEE );
    t2.zmm[2] = _mm512_permutex_epi64(a->zmm[2],0xEE );
    t2.zmm[3] = _mm512_permutex_epi64(a->zmm[3],0xEE );
    t2.zmm[4] = _mm512_permutex_epi64(a->zmm[4],0xEE );
  // t2 = a1 | a1, inputs [4p]
    fp4_swap_pairs_2x2x2w(&t3, b);        // t3 = b0 | b1, inputs [4p]
    fp4_product_raw(tt1, hh1, &t1, b);     // tt1 = a0*b1 | a0*b0
    fp4_product_raw(tt2, hh2, &t2, &t3);   // tt2 = a1*b0 | a1*b1

    // tt1/hh1 = a0b1 + a1b0 | a0b0 - a1b1, product-domain [4p] expression.
    for (int i = 0; i < FP51_PRODUCT_LIMBS; i++) {
        __m512i r0 = VSUB(tt1[i], tt2[i]);
        __m512i r1 = VADD(tt1[i], tt2[i]);
        tt1[i] = VMBLEND(M_SUM, r0, r1);
    }
    for (int i = 0; i < FP51_PRODUCT_HIGH_LIMBS; i++) {
        __m512i r0 = VSUB(hh1[i], hh2[i]);
        __m512i r1 = VADD(hh1[i], hh2[i]);
        hh1[i] = VMBLEND(M_SUM, r0, r1);
        tt1[i + 1] = VADD(tt1[i + 1], hh1[i]);
    }
    fp4_rdcsgn(r, tt1); // r = r1 | r0 in the lazy REDC range below 2p
}

void fp2_sqr_2x2x2w(fp4_t *r, const fp4_t *a){
    fp4_t t0, t1, t2;

    fp4_repeat_low_pair_2x2x2w(&t1, a);   // t1 = a0 | a0, inputs [4p]
    fp4_swap_pairs_2x2x2w(&t2, a);        // t2 = a0 | a1, inputs [4p]
    t0 = t1;
    fp4_add_raw(&t1, &t0, &t2);           // t1 = 2a0 | a0+a1 [8p], fp4 REDC input
    t2.zmm[0] = _mm512_maskz_permutex_epi64(0x33, a->zmm[0] ,0xEE);
    t2.zmm[1] = _mm512_maskz_permutex_epi64(0x33, a->zmm[1] ,0xEE);
    t2.zmm[2] = _mm512_maskz_permutex_epi64(0x33, a->zmm[2] ,0xEE);
    t2.zmm[3] = _mm512_maskz_permutex_epi64(0x33, a->zmm[3] ,0xEE);
    t2.zmm[4] = _mm512_maskz_permutex_epi64(0x33, a->zmm[4] ,0xEE);
 // t2 = 0 | a1, inputs [4p]
    fp4_sub_add4p_local(&t2, a, &t2);     // t2 = a1 | a0-a1 [4p], fp4 REDC input
    fp4_mont_mul(r, &t1, &t2);            // r = 2a0*a1 | (a0+a1)(a0-a1) in the lazy REDC range below 2p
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
fp8_mp_dblsubfast_8x1w(__m512i r[19], const __m512i a[19], const __m512i b[19])
{
    // r = r - a - b; carry propagation is intentionally left to REDC.
    r[0]  = VSUB(r[0],  VADD(a[0],  b[0]));   r[1]  = VSUB(r[1],  VADD(a[1],  b[1]));
    r[2]  = VSUB(r[2],  VADD(a[2],  b[2]));   r[3]  = VSUB(r[3],  VADD(a[3],  b[3]));
    r[4]  = VSUB(r[4],  VADD(a[4],  b[4]));   r[5]  = VSUB(r[5],  VADD(a[5],  b[5]));
    r[6]  = VSUB(r[6],  VADD(a[6],  b[6]));   r[7]  = VSUB(r[7],  VADD(a[7],  b[7]));
    r[8]  = VSUB(r[8],  VADD(a[8],  b[8]));   r[9]  = VSUB(r[9],  VADD(a[9],  b[9]));
    r[10] = VSUB(r[10], VADD(a[10], b[10]));  r[11] = VSUB(r[11], VADD(a[11], b[11]));
    r[12] = VSUB(r[12], VADD(a[12], b[12]));  r[13] = VSUB(r[13], VADD(a[13], b[13]));
    r[14] = VSUB(r[14], VADD(a[14], b[14]));  r[15] = VSUB(r[15], VADD(a[15], b[15]));
    r[16] = VSUB(r[16], VADD(a[16], b[16]));  r[17] = VSUB(r[17], VADD(a[17], b[17]));
    r[18] = VZERO;
}

__attribute__((always_inline)) static inline void
fp8_mp_subaddfast_8x1w(__m512i r[19], const __m512i a[19], const __m512i b[19])
{
    __m512i r0, r1,  r2,  r3,  r4,  r5,  r6,  r7,  r8;
    __m512i r9, r10, r11, r12, r13, r14, r15, r16, r17, smask;

    // r = a - b.
    r0  = VSUB(a[0],  b[0]);   r1  = VSUB(a[1],  b[1]);   r2  = VSUB(a[2],  b[2]);
    r3  = VSUB(a[3],  b[3]);   r4  = VSUB(a[4],  b[4]);   r5  = VSUB(a[5],  b[5]);
    r6  = VSUB(a[6],  b[6]);   r7  = VSUB(a[7],  b[7]);   r8  = VSUB(a[8],  b[8]);
    r9  = VSUB(a[9],  b[9]);   r10 = VSUB(a[10], b[10]);  r11 = VSUB(a[11], b[11]);
    r12 = VSUB(a[12], b[12]);  r13 = VSUB(a[13], b[13]);  r14 = VSUB(a[14], b[14]);
    r15 = VSUB(a[15], b[15]);  r16 = VSUB(a[16], b[16]);  r17 = VSUB(a[17], b[17]);

    // Signed carry propagation to expose the product-domain sign.
    r1  = VADD(r1,  VSRA(r0,  FP51_RADIX));  r0  = VAND(r0,  FP51_VEC_MASK);
    r2  = VADD(r2,  VSRA(r1,  FP51_RADIX));  r1  = VAND(r1,  FP51_VEC_MASK);
    r3  = VADD(r3,  VSRA(r2,  FP51_RADIX));  r2  = VAND(r2,  FP51_VEC_MASK);
    r4  = VADD(r4,  VSRA(r3,  FP51_RADIX));  r3  = VAND(r3,  FP51_VEC_MASK);
    r5  = VADD(r5,  VSRA(r4,  FP51_RADIX));  r4  = VAND(r4,  FP51_VEC_MASK);
    r6  = VADD(r6,  VSRA(r5,  FP51_RADIX));  r5  = VAND(r5,  FP51_VEC_MASK);
    r7  = VADD(r7,  VSRA(r6,  FP51_RADIX));  r6  = VAND(r6,  FP51_VEC_MASK);
    r8  = VADD(r8,  VSRA(r7,  FP51_RADIX));  r7  = VAND(r7,  FP51_VEC_MASK);
    r9  = VADD(r9,  VSRA(r8,  FP51_RADIX));  r8  = VAND(r8,  FP51_VEC_MASK);
    r10 = VADD(r10, VSRA(r9,  FP51_RADIX));  r9  = VAND(r9,  FP51_VEC_MASK);
    r11 = VADD(r11, VSRA(r10, FP51_RADIX));  r10 = VAND(r10, FP51_VEC_MASK);
    r12 = VADD(r12, VSRA(r11, FP51_RADIX));  r11 = VAND(r11, FP51_VEC_MASK);
    r13 = VADD(r13, VSRA(r12, FP51_RADIX));  r12 = VAND(r12, FP51_VEC_MASK);
    r14 = VADD(r14, VSRA(r13, FP51_RADIX));  r13 = VAND(r13, FP51_VEC_MASK);
    r15 = VADD(r15, VSRA(r14, FP51_RADIX));  r14 = VAND(r14, FP51_VEC_MASK);
    r16 = VADD(r16, VSRA(r15, FP51_RADIX));  r15 = VAND(r15, FP51_VEC_MASK);
    r17 = VADD(r17, VSRA(r16, FP51_RADIX));  r16 = VAND(r16, FP51_VEC_MASK);

    // r = r + ((p*R) & smask), where smask is all-1 on negative lanes.
    smask = VSRA(r17, 63);
    r9  = VADD(r9,  VAND(VSET1(P51[0]), smask));  r10 = VADD(r10, VAND(VSET1(P51[1]), smask));
    r11 = VADD(r11, VAND(VSET1(P51[2]), smask));  r12 = VADD(r12, VAND(VSET1(P51[3]), smask));
    r13 = VADD(r13, VAND(VSET1(P51[4]), smask));  r14 = VADD(r14, VAND(VSET1(P51[5]), smask));
    r15 = VADD(r15, VAND(VSET1(P51[6]), smask));  r16 = VADD(r16, VAND(VSET1(P51[7]), smask));
    r17 = VADD(r17, VAND(VSET1(P51[8]), smask));

    r[0]  = r0;   r[1]  = r1;   r[2]  = r2;   r[3]  = r3;   r[4]  = r4;
    r[5]  = r5;   r[6]  = r6;   r[7]  = r7;   r[8]  = r8;   r[9]  = r9;
    r[10] = r10;  r[11] = r11;  r[12] = r12;  r[13] = r13;  r[14] = r14;
    r[15] = r15;  r[16] = r16;  r[17] = r17;  r[18] = VZERO;
}

__attribute__((always_inline)) static inline void
fp8_mp_mixaddsub_8x1w(__m512i r[19], const __m512i a[19], const __m512i b[19])
{
    __m512i r0,  r1,  r2,  r3,  r4,  r5,  r6,  r7,  r8,  r9;
    __m512i r10, r11, r12, r13, r14, r15, r16, r17, smask;
    __m512i t0,  t1,  t2,  t3,  t4,  t5,  t6,  t7,  t8,  t9;
    __m512i t10, t11, t12, t13, t14, t15, t16, t17;

    // r = a1 - 0 | a0 - b0.
    r0  = VMSUB(a[0],  MASK_LO, a[0],  b[0]);   r1  = VMSUB(a[1],  MASK_LO, a[1],  b[1]);
    r2  = VMSUB(a[2],  MASK_LO, a[2],  b[2]);   r3  = VMSUB(a[3],  MASK_LO, a[3],  b[3]);
    r4  = VMSUB(a[4],  MASK_LO, a[4],  b[4]);   r5  = VMSUB(a[5],  MASK_LO, a[5],  b[5]);
    r6  = VMSUB(a[6],  MASK_LO, a[6],  b[6]);   r7  = VMSUB(a[7],  MASK_LO, a[7],  b[7]);
    r8  = VMSUB(a[8],  MASK_LO, a[8],  b[8]);   r9  = VMSUB(a[9],  MASK_LO, a[9],  b[9]);
    r10 = VMSUB(a[10], MASK_LO, a[10], b[10]);  r11 = VMSUB(a[11], MASK_LO, a[11], b[11]);
    r12 = VMSUB(a[12], MASK_LO, a[12], b[12]);  r13 = VMSUB(a[13], MASK_LO, a[13], b[13]);
    r14 = VMSUB(a[14], MASK_LO, a[14], b[14]);  r15 = VMSUB(a[15], MASK_LO, a[15], b[15]);
    r16 = VMSUB(a[16], MASK_LO, a[16], b[16]);  r17 = VMSUB(a[17], MASK_LO, a[17], b[17]);

    // Signed carry propagation to expose the low-lane sign.
    r1  = VADD(r1,  VSRA(r0,  FP51_RADIX));  r0  = VAND(r0,  FP51_VEC_MASK);
    r2  = VADD(r2,  VSRA(r1,  FP51_RADIX));  r1  = VAND(r1,  FP51_VEC_MASK);
    r3  = VADD(r3,  VSRA(r2,  FP51_RADIX));  r2  = VAND(r2,  FP51_VEC_MASK);
    r4  = VADD(r4,  VSRA(r3,  FP51_RADIX));  r3  = VAND(r3,  FP51_VEC_MASK);
    r5  = VADD(r5,  VSRA(r4,  FP51_RADIX));  r4  = VAND(r4,  FP51_VEC_MASK);
    r6  = VADD(r6,  VSRA(r5,  FP51_RADIX));  r5  = VAND(r5,  FP51_VEC_MASK);
    r7  = VADD(r7,  VSRA(r6,  FP51_RADIX));  r6  = VAND(r6,  FP51_VEC_MASK);
    r8  = VADD(r8,  VSRA(r7,  FP51_RADIX));  r7  = VAND(r7,  FP51_VEC_MASK);
    r9  = VADD(r9,  VSRA(r8,  FP51_RADIX));  r8  = VAND(r8,  FP51_VEC_MASK);
    r10 = VADD(r10, VSRA(r9,  FP51_RADIX));  r9  = VAND(r9,  FP51_VEC_MASK);
    r11 = VADD(r11, VSRA(r10, FP51_RADIX));  r10 = VAND(r10, FP51_VEC_MASK);
    r12 = VADD(r12, VSRA(r11, FP51_RADIX));  r11 = VAND(r11, FP51_VEC_MASK);
    r13 = VADD(r13, VSRA(r12, FP51_RADIX));  r12 = VAND(r12, FP51_VEC_MASK);
    r14 = VADD(r14, VSRA(r13, FP51_RADIX));  r13 = VAND(r13, FP51_VEC_MASK);
    r15 = VADD(r15, VSRA(r14, FP51_RADIX));  r14 = VAND(r14, FP51_VEC_MASK);
    r16 = VADD(r16, VSRA(r15, FP51_RADIX));  r15 = VAND(r15, FP51_VEC_MASK);
    r17 = VADD(r17, VSRA(r16, FP51_RADIX));  r16 = VAND(r16, FP51_VEC_MASK);

    // t = b1 | ((p*R) & smask), then r = a1+b1 | a0-b0+(pR if negative).
    smask = VSRA(r17, 63);
    t0  = VMBLEND(MASK_LO, b[0],  VZERO);                         t1  = VMBLEND(MASK_LO, b[1],  VZERO);
    t2  = VMBLEND(MASK_LO, b[2],  VZERO);                         t3  = VMBLEND(MASK_LO, b[3],  VZERO);
    t4  = VMBLEND(MASK_LO, b[4],  VZERO);                         t5  = VMBLEND(MASK_LO, b[5],  VZERO);
    t6  = VMBLEND(MASK_LO, b[6],  VZERO);                         t7  = VMBLEND(MASK_LO, b[7],  VZERO);
    t8  = VMBLEND(MASK_LO, b[8],  VZERO);
    t9  = VMBLEND(MASK_LO, b[9],  VAND(VSET1(P51[0]), smask));    t10 = VMBLEND(MASK_LO, b[10], VAND(VSET1(P51[1]), smask));
    t11 = VMBLEND(MASK_LO, b[11], VAND(VSET1(P51[2]), smask));    t12 = VMBLEND(MASK_LO, b[12], VAND(VSET1(P51[3]), smask));
    t13 = VMBLEND(MASK_LO, b[13], VAND(VSET1(P51[4]), smask));    t14 = VMBLEND(MASK_LO, b[14], VAND(VSET1(P51[5]), smask));
    t15 = VMBLEND(MASK_LO, b[15], VAND(VSET1(P51[6]), smask));    t16 = VMBLEND(MASK_LO, b[16], VAND(VSET1(P51[7]), smask));
    t17 = VMBLEND(MASK_LO, b[17], VAND(VSET1(P51[8]), smask));

    r0  = VADD(r0,  t0);   r1  = VADD(r1,  t1);   r2  = VADD(r2,  t2);
    r3  = VADD(r3,  t3);   r4  = VADD(r4,  t4);   r5  = VADD(r5,  t5);
    r6  = VADD(r6,  t6);   r7  = VADD(r7,  t7);   r8  = VADD(r8,  t8);
    r9  = VADD(r9,  t9);   r10 = VADD(r10, t10);  r11 = VADD(r11, t11);
    r12 = VADD(r12, t12);  r13 = VADD(r13, t13);  r14 = VADD(r14, t14);
    r15 = VADD(r15, t15);  r16 = VADD(r16, t16);  r17 = VADD(r17, t17);

    r[0]  = r0;   r[1]  = r1;   r[2]  = r2;   r[3]  = r3;   r[4]  = r4;
    r[5]  = r5;   r[6]  = r6;   r[7]  = r7;   r[8]  = r8;   r[9]  = r9;
    r[10] = r10;  r[11] = r11;  r[12] = r12;  r[13] = r13;  r[14] = r14;
    r[15] = r15;  r[16] = r16;  r[17] = r17;  r[18] = VZERO;
}

void fp2_mul_8x1x1w_2rdc(vfp2_t *r, const vfp2_t *a, const vfp2_t *b) {
    fp8_t t1, t2;
    __m512i tt1[19], tt2[19], tt3[19];

    // AVXSIKE fp2mul_mont_8x1x1w shape, adapted to P431/RADIX-51.
    mp8_add(&t1, &a->re, &a->im); // t1 = a0 + a1 [16p], inputs [8p]
    mp8_add(&t2, &b->re, &b->im); // t2 = b0 + b1 [16p], inputs [8p]
    fp8_mul_product(tt1, &a->re, &b->re); // tt1 = a0*b0
    fp8_mul_product(tt2, &a->im, &b->im); // tt2 = a1*b1
    fp8_mul_product(tt3, &t1, &t2);       // tt3 = (a0+a1)(b0+b1)

    fp8_mp_dblsubfast_8x1w(tt3, tt1, tt2); // tt3 = a0*b1 + a1*b0
    fp8_mp_subaddfast_8x1w(tt1, tt1, tt2); // tt1 = a0*b0 - a1*b1 mod pR

    fp8_rdc(&r->im, tt3); // r1 = a0*b1 + a1*b0 [2p]
    fp8_rdc(&r->re, tt1); // r0 = a0*b0 - a1*b1 [2p]
}

void fp2_mul_4x2x1w_1rdc(fp8_t *r, const fp8_t *a, const fp8_t *b) {
    fp8_t t1, t2, t3;
    __m512i tt1[FP51_PRODUCT_LIMBS], tt2[FP51_PRODUCT_LIMBS];

    // AVXSIKE fp2mul_mont_4x2x1w shape, adapted to P431/RADIX-51.
    fp8_broadcast_low_half_4x2x1w(&t1, a);  // t1 = a0 | a0, inputs [8p]
    fp8_broadcast_high_half_4x2x1w(&t2, a); // t2 = a1 | a1, inputs [8p]
    fp8_swap_pair_halves_4x2x1w(&t3, b);    // t3 = b0 | b1, inputs [8p]

    fp8_mul_product(tt1, &t1, b);  // tt1 = a0*b1 | a0*b0
    fp8_mul_product(tt2, &t2, &t3); // tt2 = a1*b0 | a1*b1
    fp8_mp_mixaddsub_8x1w(tt1, tt1, tt2);

    fp8_rdc(r, tt1); // r = a0*b1+a1*b0 | a0*b0-a1*b1 [2p]
}
