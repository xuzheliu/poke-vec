#include <string.h>
#include "fpx.h"

// 8x1x1 way fp2 add/sub/mul/sqr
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

__attribute__((always_inline)) static inline void
fp8_rdcaddp(fp8_t *r, __m512i z[19])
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
    fp_condsub_8x1w(r, r, P51);
}

void fp2_mul_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b) {
    fp8_t a_sum, b_sum;
    __m512i ps, p0, p1, hs, h0, h1;
    __m512i zr[19], zi[19];

    mp_add8x1w(&a_sum, &a->re, &a->im);
    mp_add8x1w(&b_sum, &b->re, &b->im);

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

    fp8_rdcaddp(&r->re, zr);
    /* ad+bc is nonnegative; its columns still need signed carries. */
    fp8_rdc(&r->im, zi);
}

void fp2_sqr_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
    fp8_t t0, t1, twice_re;

    /* Inputs <8p. Both numerators are <144p^2 < pR, so REDC
     * returns <2p directly. Prepare real factors before an aliased write. */
    mp_add8x1w(&t0, &a->re, &a->im);
    mp_subadd8x1w(&t1, &a->re, &a->im, P51_X12);
    mp_add8x1w(&twice_re, &a->re, &a->re);
    fpmul_mont_8x1w(&r->im, &twice_re, &a->im);
    fpmul_mont_8x1w(&r->re, &t0, &t1);
}
//4x1x2 way fp2 add/sub/mul/sqr

// 4x2x1 way fp2 add/sub/mul/sqr
// |a1|a0|b1|b0|...| 4 elements packed in 2 lanes using fp8_t
// a1|a0 -> a0|a1

// a1|a0 -> a0|a0

// a1|a0 -> a1|a1


void
fp2_add_4x2x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    mp_add8x1w(r, a, b);
    fp_condsub_8x1w(r, r, P51_X2);
}

void
fp2_sub_4x2x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    if (r == b) {
        fp8_t b_copy = *b;
        mp_subadd8x1w(r, a, &b_copy, P51_X2);
        fp_condsub_8x1w(r, r, P51_X2);
        return;
    }

    mp_subadd8x1w(r, a, b, P51_X2);
    fp_condsub_8x1w(r, r, P51_X2);
}

// a = a1|a0|a3|a2....., b = b1|b0|....
void
fp2_mul_4x2x1w(fp8_t *r, const fp8_t *x, const fp8_t *y)
{
    /* x=a+bi, y=c+di: xy=(ac-bd)+(ad+bc)i.
     * Within each lane pair (low to high): x=(a,b), y=(c,d).
     * aa=(a,a), bb=(b,b), dc=(d,c); t0 stores (ac,ad),
     * t1 stores (bd,bc). Finish each product before combining the columns.
     * h0/h1 retain IFMA high halves until the next radix-51 column. */

    fp8_t aa, bb, dc;
    __m512i p0, p1, h0, h1, diff, sum;
    __m512i z0, z1, z2, z3, z4, z5, z6, z7, z8, z9;
    __m512i z10, z11, z12, z13, z14, z15, z16, z17, z18;

    /* Broadcast a and b, then swap (c,d) to (d,c). */
    aa.limb[0] = VSHUF(x->limb[0], 0x44);  aa.limb[1] = VSHUF(x->limb[1], 0x44);
    aa.limb[2] = VSHUF(x->limb[2], 0x44);  aa.limb[3] = VSHUF(x->limb[3], 0x44);
    aa.limb[4] = VSHUF(x->limb[4], 0x44);  aa.limb[5] = VSHUF(x->limb[5], 0x44);
    aa.limb[6] = VSHUF(x->limb[6], 0x44);  aa.limb[7] = VSHUF(x->limb[7], 0x44);
    aa.limb[8] = VSHUF(x->limb[8], 0x44);

    bb.limb[0] = VSHUF(x->limb[0], 0xEE);  bb.limb[1] = VSHUF(x->limb[1], 0xEE);
    bb.limb[2] = VSHUF(x->limb[2], 0xEE);  bb.limb[3] = VSHUF(x->limb[3], 0xEE);
    bb.limb[4] = VSHUF(x->limb[4], 0xEE);  bb.limb[5] = VSHUF(x->limb[5], 0xEE);
    bb.limb[6] = VSHUF(x->limb[6], 0xEE);  bb.limb[7] = VSHUF(x->limb[7], 0xEE);
    bb.limb[8] = VSHUF(x->limb[8], 0xEE);

    dc.limb[0] = VSHUF(y->limb[0], 0x4E);  dc.limb[1] = VSHUF(y->limb[1], 0x4E);
    dc.limb[2] = VSHUF(y->limb[2], 0x4E);  dc.limb[3] = VSHUF(y->limb[3], 0x4E);
    dc.limb[4] = VSHUF(y->limb[4], 0x4E);  dc.limb[5] = VSHUF(y->limb[5], 0x4E);
    dc.limb[6] = VSHUF(y->limb[6], 0x4E);  dc.limb[7] = VSHUF(y->limb[7], 0x4E);
    dc.limb[8] = VSHUF(y->limb[8], 0x4E);

    const __m512i a0 = aa.limb[0], a1 = aa.limb[1], a2 = aa.limb[2];
    const __m512i a3 = aa.limb[3], a4 = aa.limb[4], a5 = aa.limb[5];
    const __m512i a6 = aa.limb[6], a7 = aa.limb[7], a8 = aa.limb[8];
    const __m512i b0 = bb.limb[0], b1 = bb.limb[1], b2 = bb.limb[2];
    const __m512i b3 = bb.limb[3], b4 = bb.limb[4], b5 = bb.limb[5];
    const __m512i b6 = bb.limb[6], b7 = bb.limb[7], b8 = bb.limb[8];
    const __m512i cd0 = y->limb[0], cd1 = y->limb[1], cd2 = y->limb[2];
    const __m512i cd3 = y->limb[3], cd4 = y->limb[4], cd5 = y->limb[5];
    const __m512i cd6 = y->limb[6], cd7 = y->limb[7], cd8 = y->limb[8];
    const __m512i dc0 = dc.limb[0], dc1 = dc.limb[1], dc2 = dc.limb[2];
    const __m512i dc3 = dc.limb[3], dc4 = dc.limb[4], dc5 = dc.limb[5];
    const __m512i dc6 = dc.limb[6], dc7 = dc.limb[7], dc8 = dc.limb[8];

    __m512i t0[18], t1[18];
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
    p0 = VMACLO(p0, a1, cd8); h0 = VMACHI(h0, a1, cd8);
    p0 = VMACLO(p0, a2, cd7); h0 = VMACHI(h0, a2, cd7);
    p0 = VMACLO(p0, a3, cd6); h0 = VMACHI(h0, a3, cd6);
    p0 = VMACLO(p0, a4, cd5); h0 = VMACHI(h0, a4, cd5);
    p0 = VMACLO(p0, a5, cd4); h0 = VMACHI(h0, a5, cd4);
    p0 = VMACLO(p0, a6, cd3); h0 = VMACHI(h0, a6, cd3);
    p0 = VMACLO(p0, a7, cd2); h0 = VMACHI(h0, a7, cd2);
    p0 = VMACLO(p0, a8, cd1); h0 = VMACHI(h0, a8, cd1);
    t0[9] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a2, cd8); h0 = VMACHI(h0, a2, cd8);
    p0 = VMACLO(p0, a3, cd7); h0 = VMACHI(h0, a3, cd7);
    p0 = VMACLO(p0, a4, cd6); h0 = VMACHI(h0, a4, cd6);
    p0 = VMACLO(p0, a5, cd5); h0 = VMACHI(h0, a5, cd5);
    p0 = VMACLO(p0, a6, cd4); h0 = VMACHI(h0, a6, cd4);
    p0 = VMACLO(p0, a7, cd3); h0 = VMACHI(h0, a7, cd3);
    p0 = VMACLO(p0, a8, cd2); h0 = VMACHI(h0, a8, cd2);
    t0[10] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a3, cd8); h0 = VMACHI(h0, a3, cd8);
    p0 = VMACLO(p0, a4, cd7); h0 = VMACHI(h0, a4, cd7);
    p0 = VMACLO(p0, a5, cd6); h0 = VMACHI(h0, a5, cd6);
    p0 = VMACLO(p0, a6, cd5); h0 = VMACHI(h0, a6, cd5);
    p0 = VMACLO(p0, a7, cd4); h0 = VMACHI(h0, a7, cd4);
    p0 = VMACLO(p0, a8, cd3); h0 = VMACHI(h0, a8, cd3);
    t0[11] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a4, cd8); h0 = VMACHI(h0, a4, cd8);
    p0 = VMACLO(p0, a5, cd7); h0 = VMACHI(h0, a5, cd7);
    p0 = VMACLO(p0, a6, cd6); h0 = VMACHI(h0, a6, cd6);
    p0 = VMACLO(p0, a7, cd5); h0 = VMACHI(h0, a7, cd5);
    p0 = VMACLO(p0, a8, cd4); h0 = VMACHI(h0, a8, cd4);
    t0[12] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a5, cd8); h0 = VMACHI(h0, a5, cd8);
    p0 = VMACLO(p0, a6, cd7); h0 = VMACHI(h0, a6, cd7);
    p0 = VMACLO(p0, a7, cd6); h0 = VMACHI(h0, a7, cd6);
    p0 = VMACLO(p0, a8, cd5); h0 = VMACHI(h0, a8, cd5);
    t0[13] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a6, cd8); h0 = VMACHI(h0, a6, cd8);
    p0 = VMACLO(p0, a7, cd7); h0 = VMACHI(h0, a7, cd7);
    p0 = VMACLO(p0, a8, cd6); h0 = VMACHI(h0, a8, cd6);
    t0[14] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a7, cd8); h0 = VMACHI(h0, a7, cd8);
    p0 = VMACLO(p0, a8, cd7); h0 = VMACHI(h0, a8, cd7);
    t0[15] = p0;
    p0 = VADD(h0, h0); h0 = VZERO;
    p0 = VMACLO(p0, a8, cd8); h0 = VMACHI(h0, a8, cd8);
    t0[16] = p0;
    t0[17] = VADD(h0, h0);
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
    p1 = VMACLO(p1, b1, dc8); h1 = VMACHI(h1, b1, dc8);
    p1 = VMACLO(p1, b2, dc7); h1 = VMACHI(h1, b2, dc7);
    p1 = VMACLO(p1, b3, dc6); h1 = VMACHI(h1, b3, dc6);
    p1 = VMACLO(p1, b4, dc5); h1 = VMACHI(h1, b4, dc5);
    p1 = VMACLO(p1, b5, dc4); h1 = VMACHI(h1, b5, dc4);
    p1 = VMACLO(p1, b6, dc3); h1 = VMACHI(h1, b6, dc3);
    p1 = VMACLO(p1, b7, dc2); h1 = VMACHI(h1, b7, dc2);
    p1 = VMACLO(p1, b8, dc1); h1 = VMACHI(h1, b8, dc1);
    t1[9] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b2, dc8); h1 = VMACHI(h1, b2, dc8);
    p1 = VMACLO(p1, b3, dc7); h1 = VMACHI(h1, b3, dc7);
    p1 = VMACLO(p1, b4, dc6); h1 = VMACHI(h1, b4, dc6);
    p1 = VMACLO(p1, b5, dc5); h1 = VMACHI(h1, b5, dc5);
    p1 = VMACLO(p1, b6, dc4); h1 = VMACHI(h1, b6, dc4);
    p1 = VMACLO(p1, b7, dc3); h1 = VMACHI(h1, b7, dc3);
    p1 = VMACLO(p1, b8, dc2); h1 = VMACHI(h1, b8, dc2);
    t1[10] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b3, dc8); h1 = VMACHI(h1, b3, dc8);
    p1 = VMACLO(p1, b4, dc7); h1 = VMACHI(h1, b4, dc7);
    p1 = VMACLO(p1, b5, dc6); h1 = VMACHI(h1, b5, dc6);
    p1 = VMACLO(p1, b6, dc5); h1 = VMACHI(h1, b6, dc5);
    p1 = VMACLO(p1, b7, dc4); h1 = VMACHI(h1, b7, dc4);
    p1 = VMACLO(p1, b8, dc3); h1 = VMACHI(h1, b8, dc3);
    t1[11] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b4, dc8); h1 = VMACHI(h1, b4, dc8);
    p1 = VMACLO(p1, b5, dc7); h1 = VMACHI(h1, b5, dc7);
    p1 = VMACLO(p1, b6, dc6); h1 = VMACHI(h1, b6, dc6);
    p1 = VMACLO(p1, b7, dc5); h1 = VMACHI(h1, b7, dc5);
    p1 = VMACLO(p1, b8, dc4); h1 = VMACHI(h1, b8, dc4);
    t1[12] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b5, dc8); h1 = VMACHI(h1, b5, dc8);
    p1 = VMACLO(p1, b6, dc7); h1 = VMACHI(h1, b6, dc7);
    p1 = VMACLO(p1, b7, dc6); h1 = VMACHI(h1, b7, dc6);
    p1 = VMACLO(p1, b8, dc5); h1 = VMACHI(h1, b8, dc5);
    t1[13] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b6, dc8); h1 = VMACHI(h1, b6, dc8);
    p1 = VMACLO(p1, b7, dc7); h1 = VMACHI(h1, b7, dc7);
    p1 = VMACLO(p1, b8, dc6); h1 = VMACHI(h1, b8, dc6);
    t1[14] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b7, dc8); h1 = VMACHI(h1, b7, dc8);
    p1 = VMACLO(p1, b8, dc7); h1 = VMACHI(h1, b8, dc7);
    t1[15] = p1;
    p1 = VADD(h1, h1); h1 = VZERO;
    p1 = VMACLO(p1, b8, dc8); h1 = VMACHI(h1, b8, dc8);
    t1[16] = p1;
    t1[17] = VADD(h1, h1);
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

    z18 = VZERO;
    {
        __m512i z[19] = { z0, z1, z2, z3, z4, z5, z6, z7, z8, z9,
                          z10, z11, z12, z13, z14, z15, z16, z17, z18 };
        fp8_rdcaddp(r, z);
    }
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
    aa.limb[8] = VSHUF(x->limb[8], 0x44);

    bb.limb[0] = VSHUF(x->limb[0], 0xEE);  bb.limb[1] = VSHUF(x->limb[1], 0xEE);
    bb.limb[2] = VSHUF(x->limb[2], 0xEE);  bb.limb[3] = VSHUF(x->limb[3], 0xEE);
    bb.limb[4] = VSHUF(x->limb[4], 0xEE);  bb.limb[5] = VSHUF(x->limb[5], 0xEE);
    bb.limb[6] = VSHUF(x->limb[6], 0xEE);  bb.limb[7] = VSHUF(x->limb[7], 0xEE);
    bb.limb[8] = VSHUF(x->limb[8], 0xEE);

    mp_add8x1w(&t0, &aa, &bb);
    mp_subadd8x1w(&t1, &aa, &bb, P51_X12);
    mp_add8x1w(&t2, &aa, &aa);
    for (int i = 0; i < FP51_LIMBS; i++) {
        t0.limb[i] = VMBLEND(MASK_HI, t0.limb[i], t2.limb[i]);
        t1.limb[i] = VMBLEND(MASK_HI, t1.limb[i], bb.limb[i]);
    }

    fpmul_mont_8x1w(r, &t0, &t1);
}

// 2x4x1 way fp2 add/sub/mul/sqr
// Layout per limb: lane0=re0, lane2=im0, lane4=re1, lane6=im1; odd lanes are zero.
#define FP2_2X4X1W_IM_MASK 0x44

void
fp2_add_2x4x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    /* Active 2x4x1 lanes are independent field elements, so fp2 add is packed fp add. */
    mp_add8x1w(r, a, b);
    fp_condsub_8x1w(r, r, P51_X2);
}

void
fp2_sub_2x4x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    if (r == b) {
        fp8_t b_copy = *b;
        mp_subadd8x1w(r, a, &b_copy, P51_X2);
        fp_condsub_8x1w(r, r, P51_X2);
        return;
    }

    mp_subadd8x1w(r, a, b, P51_X2);
    fp_condsub_8x1w(r, r, P51_X2);
}

// Inputs are lane-packed as lane0=re0, lane2=im0, lane4=re1, lane6=im1.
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
    r->limb[0] = t[0];
    r->limb[1] = t[1];
    r->limb[2] = t[2];
    r->limb[3] = t[3];
    r->limb[4] = t[4];
    r->limb[5] = t[5];
    r->limb[6] = t[6];
    r->limb[7] = t[7];
    r->limb[8] = t[8];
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
    t0.limb[8] = VSHUF(x->limb[8], 0x44);
    t2.limb[0] = VPERM(y->limb[0], 0x28);  t2.limb[1] = VPERM(y->limb[1], 0x28);
    t2.limb[2] = VPERM(y->limb[2], 0x28);  t2.limb[3] = VPERM(y->limb[3], 0x28);
    t2.limb[4] = VPERM(y->limb[4], 0x28);  t2.limb[5] = VPERM(y->limb[5], 0x28);
    t2.limb[6] = VPERM(y->limb[6], 0x28);  t2.limb[7] = VPERM(y->limb[7], 0x28);
    t2.limb[8] = VPERM(y->limb[8], 0x28);

    fpmul_mont_8x1w(&t0, &t0, &t2);
    /* Separate the first and second terms of each output component. */
    t1.limb[0] = VZPERM(0x55, t0.limb[0], 0x50);  t1.limb[1] = VZPERM(0x55, t0.limb[1], 0x50);
    t1.limb[2] = VZPERM(0x55, t0.limb[2], 0x50);  t1.limb[3] = VZPERM(0x55, t0.limb[3], 0x50);
    t1.limb[4] = VZPERM(0x55, t0.limb[4], 0x50);  t1.limb[5] = VZPERM(0x55, t0.limb[5], 0x50);
    t1.limb[6] = VZPERM(0x55, t0.limb[6], 0x50);  t1.limb[7] = VZPERM(0x55, t0.limb[7], 0x50);
    t1.limb[8] = VZPERM(0x55, t0.limb[8], 0x50);
    t2.limb[0] = VZPERM(0x55, t0.limb[0], 0xFA);  t2.limb[1] = VZPERM(0x55, t0.limb[1], 0xFA);
    t2.limb[2] = VZPERM(0x55, t0.limb[2], 0xFA);  t2.limb[3] = VZPERM(0x55, t0.limb[3], 0xFA);
    t2.limb[4] = VZPERM(0x55, t0.limb[4], 0xFA);  t2.limb[5] = VZPERM(0x55, t0.limb[5], 0xFA);
    t2.limb[6] = VZPERM(0x55, t0.limb[6], 0xFA);  t2.limb[7] = VZPERM(0x55, t0.limb[7], 0xFA);
    t2.limb[8] = VZPERM(0x55, t0.limb[8], 0xFA);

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
    t0.limb[8] = VSHUF(x->limb[8], 0x44);
    t2.limb[0] = VPERM(x->limb[0], 0x28);  t2.limb[1] = VPERM(x->limb[1], 0x28);
    t2.limb[2] = VPERM(x->limb[2], 0x28);  t2.limb[3] = VPERM(x->limb[3], 0x28);
    t2.limb[4] = VPERM(x->limb[4], 0x28);  t2.limb[5] = VPERM(x->limb[5], 0x28);
    t2.limb[6] = VPERM(x->limb[6], 0x28);  t2.limb[7] = VPERM(x->limb[7], 0x28);
    t2.limb[8] = VPERM(x->limb[8], 0x28);

    fpmul_mont_8x1w(&t0, &t0, &t2);
    /* Separate the first and second terms of each output component. */
    t1.limb[0] = VZPERM(0x55, t0.limb[0], 0x50);  t1.limb[1] = VZPERM(0x55, t0.limb[1], 0x50);
    t1.limb[2] = VZPERM(0x55, t0.limb[2], 0x50);  t1.limb[3] = VZPERM(0x55, t0.limb[3], 0x50);
    t1.limb[4] = VZPERM(0x55, t0.limb[4], 0x50);  t1.limb[5] = VZPERM(0x55, t0.limb[5], 0x50);
    t1.limb[6] = VZPERM(0x55, t0.limb[6], 0x50);  t1.limb[7] = VZPERM(0x55, t0.limb[7], 0x50);
    t1.limb[8] = VZPERM(0x55, t0.limb[8], 0x50);
    t2.limb[0] = VZPERM(0x55, t0.limb[0], 0xFA);  t2.limb[1] = VZPERM(0x55, t0.limb[1], 0xFA);
    t2.limb[2] = VZPERM(0x55, t0.limb[2], 0xFA);  t2.limb[3] = VZPERM(0x55, t0.limb[3], 0xFA);
    t2.limb[4] = VZPERM(0x55, t0.limb[4], 0xFA);  t2.limb[5] = VZPERM(0x55, t0.limb[5], 0xFA);
    t2.limb[6] = VZPERM(0x55, t0.limb[6], 0xFA);  t2.limb[7] = VZPERM(0x55, t0.limb[7], 0xFA);
    t2.limb[8] = VZPERM(0x55, t0.limb[8], 0xFA);

    fp_mixaddsub_8x1w(r, &t1, &t2);
}

#undef FP2_2X4X1W_IM_MASK

// 2x2x2 way fp2 mul/sqr


void
fp2_mul_2x2x2w(fp4_t *r, const fp4_t *x, const fp4_t *y)
{
    /* x=a+bi, y=c+di: xy=(ac-bd)+(ad+bc)i.
     * Each component spans a low/high limb lane pair. In component order,
     * aa=(a,a), bb=(b,b), dc=(d,c); p0=(ac,ad), p1=(bd,bc).
     * M_SUM selects the ad+bc component; the other component is ac-bd.
     * Combine product limbs and IFMA high halves before signed REDC. */

    __m512i r0;
    __m512i r1;

    fp4_t aa, bb, dc;
    __m512i p0[FP51_PRODUCT_LIMBS], p1[FP51_PRODUCT_LIMBS];
    __m512i h0[FP51_PRODUCT_HIGH_LIMBS], h1[FP51_PRODUCT_HIGH_LIMBS];
    const __mmask8 M_SUM = 0xCC;

    /* Replicate a and b and exchange the c/d component pairs. */
    aa.zmm[0] = VPERM(x->zmm[0], 0x44);  aa.zmm[1] = VPERM(x->zmm[1], 0x44);
    aa.zmm[2] = VPERM(x->zmm[2], 0x44);  aa.zmm[3] = VPERM(x->zmm[3], 0x44);
    aa.zmm[4] = VPERM(x->zmm[4], 0x44);

    bb.zmm[0] = VPERM(x->zmm[0], 0xEE);  bb.zmm[1] = VPERM(x->zmm[1], 0xEE);
    bb.zmm[2] = VPERM(x->zmm[2], 0xEE);  bb.zmm[3] = VPERM(x->zmm[3], 0xEE);
    bb.zmm[4] = VPERM(x->zmm[4], 0xEE);

    dc.zmm[0] = VPERM(y->zmm[0], 0x4E);  dc.zmm[1] = VPERM(y->zmm[1], 0x4E);
    dc.zmm[2] = VPERM(y->zmm[2], 0x4E);  dc.zmm[3] = VPERM(y->zmm[3], 0x4E);
    dc.zmm[4] = VPERM(y->zmm[4], 0x4E);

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
    fp4_rdcsgn(r, p0);
}

void
fp2_sqr_2x2x2w(fp4_t *r, const fp4_t *a)
{
    fp4_t sum, diff;

    /* AVXSIKE square: (a0+a1)(a0-a1+12p) | (2a0)*a1.
     * Bias only the real-product lanes. Inputs <12p give operands <24p;
     * signed carry handles the per-limb subtraction without scalar borrows.
     */
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        const int hi = i + FP51_PACKED_WORDS;
        const uint64_t p_hi = hi < FP51_LIMBS ? P51_X12[hi] : 0;
        const __m512i twelve_p = VSET(0, 0, p_hi, P51_X12[i], 0, 0, p_hi, P51_X12[i]);
        const __m512i real = VPERM(a->zmm[i], 0x44);
        const __m512i swap = VPERM(a->zmm[i], 0x4E);
        const __m512i imag = VZPERM(0x33, a->zmm[i], 0xEE);
        sum.zmm[i] = VADD(real, swap);
        diff.zmm[i] = VADD(VSUB(a->zmm[i], imag), twelve_p);
    }
    (void)mp_carry4x2w(&sum);
    (void)mp_carry4x2w(&diff);
    fp4_mont_mul(r, &sum, &diff);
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
    mp_add8x1w(&t1, &a->re, &a->im); // t1 = a0 + a1 [16p], inputs [8p]
    mp_add8x1w(&t2, &b->re, &b->im); // t2 = b0 + b1 [16p], inputs [8p]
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
    // t1 = a0 | a0, inputs [8p]
    t1.limb[0] = VSHUF(a->limb[0], 0x44);
    t1.limb[1] = VSHUF(a->limb[1], 0x44);
    t1.limb[2] = VSHUF(a->limb[2], 0x44);
    t1.limb[3] = VSHUF(a->limb[3], 0x44);
    t1.limb[4] = VSHUF(a->limb[4], 0x44);
    t1.limb[5] = VSHUF(a->limb[5], 0x44);
    t1.limb[6] = VSHUF(a->limb[6], 0x44);
    t1.limb[7] = VSHUF(a->limb[7], 0x44);
    t1.limb[8] = VSHUF(a->limb[8], 0x44);
    // t2 = a1 | a1, inputs [8p]
    t2.limb[0] = VSHUF(a->limb[0], 0xEE);
    t2.limb[1] = VSHUF(a->limb[1], 0xEE);
    t2.limb[2] = VSHUF(a->limb[2], 0xEE);
    t2.limb[3] = VSHUF(a->limb[3], 0xEE);
    t2.limb[4] = VSHUF(a->limb[4], 0xEE);
    t2.limb[5] = VSHUF(a->limb[5], 0xEE);
    t2.limb[6] = VSHUF(a->limb[6], 0xEE);
    t2.limb[7] = VSHUF(a->limb[7], 0xEE);
    t2.limb[8] = VSHUF(a->limb[8], 0xEE);
    // t3 = b0 | b1, inputs [8p]
    t3.limb[0] = VSHUF(b->limb[0], 0x4E);
    t3.limb[1] = VSHUF(b->limb[1], 0x4E);
    t3.limb[2] = VSHUF(b->limb[2], 0x4E);
    t3.limb[3] = VSHUF(b->limb[3], 0x4E);
    t3.limb[4] = VSHUF(b->limb[4], 0x4E);
    t3.limb[5] = VSHUF(b->limb[5], 0x4E);
    t3.limb[6] = VSHUF(b->limb[6], 0x4E);
    t3.limb[7] = VSHUF(b->limb[7], 0x4E);
    t3.limb[8] = VSHUF(b->limb[8], 0x4E);

    fp8_mul_product(tt1, &t1, b);  // tt1 = a0*b1 | a0*b0
    fp8_mul_product(tt2, &t2, &t3); // tt2 = a1*b0 | a1*b1
    fp8_mp_mixaddsub_8x1w(tt1, tt1, tt2);

    fp8_rdc(r, tt1); // r = a0*b1+a1*b0 | a0*b0-a1*b1 [2p]
}
