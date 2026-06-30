#include "fp.h"
#include "fp2.h"
#include "fp2_r51_vec.h"
#include <immintrin.h>
#include <stdint.h>
#include <string.h>

// 8x1x1 way fp2 add/sub/mul/sqr
static inline void
fp51_carry(fp51_t a)
{
    for (int i = 0; i < FP51_LIMBS - 1; i++) {
        uint64_t carry = a[i] >> FP51_RADIX;
        a[i] &= FP51_MASK;
        a[i + 1] += carry;
    }
}

static inline int
fp51_ge_p(const fp51_t a)
{
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        if (a[i] > P51[i]) {
            return 1;
        }
        if (a[i] < P51[i]) {
            return 0;
        }
    }
    return 1;
}

static inline void
fp51_sub_p(fp51_t a)
{
    uint64_t borrow = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        uint64_t bi = P51[i] + borrow;
        if (a[i] >= bi) {
            a[i] -= bi;
            borrow = 0;
        } else {
            a[i] = (a[i] + (1ULL << FP51_RADIX)) - bi;
            borrow = 1;
        }
    }
}

static inline void
fp51_norm(fp51_t a)
{
    for (int i = 0; i < 24; i++) {
        fp51_carry(a);
        if (!fp51_ge_p(a)) {
            break;
        }
        fp51_sub_p(a);
    }

    fp51_carry(a);
    a[FP51_LIMBS - 1] &= FP51_MASK;
}

static inline void
fp8_51_norm(fp8_51 *r, const fp8_51 *a)
{
    fp51_t lanes[8];

    fp8_51_unpack(lanes, a);
    for (int i = 0; i < 8; i++) {
        fp51_norm(lanes[i]);
    }
    fp8_51_pack(r, lanes);
}

static inline void
fp8_reduce_upto_4p_to_p(fp8_51 *r, const fp8_51 *a)
{
    fp8_51_norm(r, a);
}

void fp2_51_add8x1x1(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b) {
    fp8_51_add_raw(&r->re, &a->re, &b->re);
    fp8_51_add_raw(&r->im, &a->im, &b->im);
    fp8_51_cond_sub2p(&r->re, &r->re);
    fp8_51_cond_sub2p(&r->im, &r->im);
}
void fp2_51_sub8x1x1(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b) {
    fp8_51_sub_add2p(&r->re, &a->re, &b->re);
    fp8_51_sub_add2p(&r->im, &a->im, &b->im);
    fp8_51_cond_sub2p(&r->re, &r->re);
    fp8_51_cond_sub2p(&r->im, &r->im);
}
void fp2_51_add8x1x1_raw(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b) {
    fp8_51_add_raw(&r->re, &a->re, &b->re);
    fp8_51_add_raw(&r->im, &a->im, &b->im);
}
void fp2_51_sub8x1x1_add2p(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b) {
    fp8_51_sub_add2p(&r->re, &a->re, &b->re);
    fp8_51_sub_add2p(&r->im, &a->im, &b->im);
}
void fp2_51_sub8x1x1_add4p(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b) {
    fp8_51_sub_add4p(&r->re, &a->re, &b->re);
    fp8_51_sub_add4p(&r->im, &a->im, &b->im);
}
void fp2_51_mul8x1x1_2rdc(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b) {
    fp8_51 t0, t1;
    __m512i z0[19], z1[19], z2[19];

    /*
     * Product-domain Karatsuba for 8 independent Fp2 values.
     * Inputs match fp2_51_mul8x1x1: a0,a1,b0,b1 may be lazy below 8p.
     */
    fp8_51_add_raw(&t0, &a->re, &a->im);  // t0 = a0 + a1 [16p], inputs [8p]
    fp8_51_add_raw(&t1, &b->re, &b->im);  // t1 = b0 + b1 [16p], inputs [8p]
    fp8_51_product(z0, &t0, &t1);           // z0 = (a0 + a1)(b0 + b1)
    fp8_51_product(z1, &a->re, &b->re);     // z1 = a0*b0
    fp8_51_product(z2, &a->im, &b->im);     // z2 = a1*b1

    /*
     * z0 = imag product = (a0+a1)(b0+b1) - a0b0 - a1b1.
     * z1 = real product = a0b0 - a1b1.
     * fp8_51_rdc_signed accepts signed product-domain differences and normalizes
     * them modulo pR before the Montgomery fold.
     */
    for (int i = 0; i < 19; i++) {
        z0[i] = VSUB(VSUB(z0[i], z1[i]), z2[i]);
        z1[i] = VSUB(z1[i], z2[i]);
    }

    fp8_51_rdc_signed(&r->re, z1); // r0 = a0*b0 - a1*b1 [2p]

    fp8_51_rdc_signed(&r->im, z0); // r1 = a0*b1 + a1*b0 [2p]
}
void fp2_51_mul8x1x1(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b) {
    fp8_51 a_sum, b_sum;
    __m512i ps, p0, p1;
    __m512i zr[19], zi[19];

    fp8_51_add_raw(&a_sum, &a->re, &a->im);
    fp8_51_add_raw(&b_sum, &b->re, &b->im);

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

    ps = VZERO; p0 = VZERO; p1 = VZERO;
    ps = VMACLO(ps, as_0, bs_0);  p0 = VMACLO(p0, ar_0, br_0);  p1 = VMACLO(p1, ai_0, bi_0);
    zr[0] = VSUB(p0, p1);
    zi[0] = VSUB(VSUB(ps, p0), p1);

    ps = VZERO; p0 = VZERO; p1 = VZERO;
    ps = VMACHI51(ps, as_0, bs_0);  p0 = VMACHI51(p0, ar_0, br_0);  p1 = VMACHI51(p1, ai_0, bi_0);
    ps = VMACLO(ps, as_0, bs_1);  p0 = VMACLO(p0, ar_0, br_1);  p1 = VMACLO(p1, ai_0, bi_1);
    ps = VMACLO(ps, as_1, bs_0);  p0 = VMACLO(p0, ar_1, br_0);  p1 = VMACLO(p1, ai_1, bi_0);
    zr[1] = VSUB(p0, p1);
    zi[1] = VSUB(VSUB(ps, p0), p1);

    ps = VZERO; p0 = VZERO; p1 = VZERO;
    ps = VMACHI51(ps, as_0, bs_1);  p0 = VMACHI51(p0, ar_0, br_1);  p1 = VMACHI51(p1, ai_0, bi_1);
    ps = VMACHI51(ps, as_1, bs_0);  p0 = VMACHI51(p0, ar_1, br_0);  p1 = VMACHI51(p1, ai_1, bi_0);
    ps = VMACLO(ps, as_0, bs_2);  p0 = VMACLO(p0, ar_0, br_2);  p1 = VMACLO(p1, ai_0, bi_2);
    ps = VMACLO(ps, as_1, bs_1);  p0 = VMACLO(p0, ar_1, br_1);  p1 = VMACLO(p1, ai_1, bi_1);
    ps = VMACLO(ps, as_2, bs_0);  p0 = VMACLO(p0, ar_2, br_0);  p1 = VMACLO(p1, ai_2, bi_0);
    zr[2] = VSUB(p0, p1);
    zi[2] = VSUB(VSUB(ps, p0), p1);

    ps = VZERO; p0 = VZERO; p1 = VZERO;
    ps = VMACHI51(ps, as_0, bs_2);  p0 = VMACHI51(p0, ar_0, br_2);  p1 = VMACHI51(p1, ai_0, bi_2);
    ps = VMACHI51(ps, as_1, bs_1);  p0 = VMACHI51(p0, ar_1, br_1);  p1 = VMACHI51(p1, ai_1, bi_1);
    ps = VMACHI51(ps, as_2, bs_0);  p0 = VMACHI51(p0, ar_2, br_0);  p1 = VMACHI51(p1, ai_2, bi_0);
    ps = VMACLO(ps, as_0, bs_3);  p0 = VMACLO(p0, ar_0, br_3);  p1 = VMACLO(p1, ai_0, bi_3);
    ps = VMACLO(ps, as_1, bs_2);  p0 = VMACLO(p0, ar_1, br_2);  p1 = VMACLO(p1, ai_1, bi_2);
    ps = VMACLO(ps, as_2, bs_1);  p0 = VMACLO(p0, ar_2, br_1);  p1 = VMACLO(p1, ai_2, bi_1);
    ps = VMACLO(ps, as_3, bs_0);  p0 = VMACLO(p0, ar_3, br_0);  p1 = VMACLO(p1, ai_3, bi_0);
    zr[3] = VSUB(p0, p1);
    zi[3] = VSUB(VSUB(ps, p0), p1);

    ps = VZERO; p0 = VZERO; p1 = VZERO;
    ps = VMACHI51(ps, as_0, bs_3);  p0 = VMACHI51(p0, ar_0, br_3);  p1 = VMACHI51(p1, ai_0, bi_3);
    ps = VMACHI51(ps, as_1, bs_2);  p0 = VMACHI51(p0, ar_1, br_2);  p1 = VMACHI51(p1, ai_1, bi_2);
    ps = VMACHI51(ps, as_2, bs_1);  p0 = VMACHI51(p0, ar_2, br_1);  p1 = VMACHI51(p1, ai_2, bi_1);
    ps = VMACHI51(ps, as_3, bs_0);  p0 = VMACHI51(p0, ar_3, br_0);  p1 = VMACHI51(p1, ai_3, bi_0);
    ps = VMACLO(ps, as_0, bs_4);  p0 = VMACLO(p0, ar_0, br_4);  p1 = VMACLO(p1, ai_0, bi_4);
    ps = VMACLO(ps, as_1, bs_3);  p0 = VMACLO(p0, ar_1, br_3);  p1 = VMACLO(p1, ai_1, bi_3);
    ps = VMACLO(ps, as_2, bs_2);  p0 = VMACLO(p0, ar_2, br_2);  p1 = VMACLO(p1, ai_2, bi_2);
    ps = VMACLO(ps, as_3, bs_1);  p0 = VMACLO(p0, ar_3, br_1);  p1 = VMACLO(p1, ai_3, bi_1);
    ps = VMACLO(ps, as_4, bs_0);  p0 = VMACLO(p0, ar_4, br_0);  p1 = VMACLO(p1, ai_4, bi_0);
    zr[4] = VSUB(p0, p1);
    zi[4] = VSUB(VSUB(ps, p0), p1);

    ps = VZERO; p0 = VZERO; p1 = VZERO;
    ps = VMACHI51(ps, as_0, bs_4);  p0 = VMACHI51(p0, ar_0, br_4);  p1 = VMACHI51(p1, ai_0, bi_4);
    ps = VMACHI51(ps, as_1, bs_3);  p0 = VMACHI51(p0, ar_1, br_3);  p1 = VMACHI51(p1, ai_1, bi_3);
    ps = VMACHI51(ps, as_2, bs_2);  p0 = VMACHI51(p0, ar_2, br_2);  p1 = VMACHI51(p1, ai_2, bi_2);
    ps = VMACHI51(ps, as_3, bs_1);  p0 = VMACHI51(p0, ar_3, br_1);  p1 = VMACHI51(p1, ai_3, bi_1);
    ps = VMACHI51(ps, as_4, bs_0);  p0 = VMACHI51(p0, ar_4, br_0);  p1 = VMACHI51(p1, ai_4, bi_0);
    ps = VMACLO(ps, as_0, bs_5);  p0 = VMACLO(p0, ar_0, br_5);  p1 = VMACLO(p1, ai_0, bi_5);
    ps = VMACLO(ps, as_1, bs_4);  p0 = VMACLO(p0, ar_1, br_4);  p1 = VMACLO(p1, ai_1, bi_4);
    ps = VMACLO(ps, as_2, bs_3);  p0 = VMACLO(p0, ar_2, br_3);  p1 = VMACLO(p1, ai_2, bi_3);
    ps = VMACLO(ps, as_3, bs_2);  p0 = VMACLO(p0, ar_3, br_2);  p1 = VMACLO(p1, ai_3, bi_2);
    ps = VMACLO(ps, as_4, bs_1);  p0 = VMACLO(p0, ar_4, br_1);  p1 = VMACLO(p1, ai_4, bi_1);
    ps = VMACLO(ps, as_5, bs_0);  p0 = VMACLO(p0, ar_5, br_0);  p1 = VMACLO(p1, ai_5, bi_0);
    zr[5] = VSUB(p0, p1);
    zi[5] = VSUB(VSUB(ps, p0), p1);

    ps = VZERO; p0 = VZERO; p1 = VZERO;
    ps = VMACHI51(ps, as_0, bs_5);  p0 = VMACHI51(p0, ar_0, br_5);  p1 = VMACHI51(p1, ai_0, bi_5);
    ps = VMACHI51(ps, as_1, bs_4);  p0 = VMACHI51(p0, ar_1, br_4);  p1 = VMACHI51(p1, ai_1, bi_4);
    ps = VMACHI51(ps, as_2, bs_3);  p0 = VMACHI51(p0, ar_2, br_3);  p1 = VMACHI51(p1, ai_2, bi_3);
    ps = VMACHI51(ps, as_3, bs_2);  p0 = VMACHI51(p0, ar_3, br_2);  p1 = VMACHI51(p1, ai_3, bi_2);
    ps = VMACHI51(ps, as_4, bs_1);  p0 = VMACHI51(p0, ar_4, br_1);  p1 = VMACHI51(p1, ai_4, bi_1);
    ps = VMACHI51(ps, as_5, bs_0);  p0 = VMACHI51(p0, ar_5, br_0);  p1 = VMACHI51(p1, ai_5, bi_0);
    ps = VMACLO(ps, as_0, bs_6);  p0 = VMACLO(p0, ar_0, br_6);  p1 = VMACLO(p1, ai_0, bi_6);
    ps = VMACLO(ps, as_1, bs_5);  p0 = VMACLO(p0, ar_1, br_5);  p1 = VMACLO(p1, ai_1, bi_5);
    ps = VMACLO(ps, as_2, bs_4);  p0 = VMACLO(p0, ar_2, br_4);  p1 = VMACLO(p1, ai_2, bi_4);
    ps = VMACLO(ps, as_3, bs_3);  p0 = VMACLO(p0, ar_3, br_3);  p1 = VMACLO(p1, ai_3, bi_3);
    ps = VMACLO(ps, as_4, bs_2);  p0 = VMACLO(p0, ar_4, br_2);  p1 = VMACLO(p1, ai_4, bi_2);
    ps = VMACLO(ps, as_5, bs_1);  p0 = VMACLO(p0, ar_5, br_1);  p1 = VMACLO(p1, ai_5, bi_1);
    ps = VMACLO(ps, as_6, bs_0);  p0 = VMACLO(p0, ar_6, br_0);  p1 = VMACLO(p1, ai_6, bi_0);
    zr[6] = VSUB(p0, p1);
    zi[6] = VSUB(VSUB(ps, p0), p1);

    ps = VZERO; p0 = VZERO; p1 = VZERO;
    ps = VMACHI51(ps, as_0, bs_6);  p0 = VMACHI51(p0, ar_0, br_6);  p1 = VMACHI51(p1, ai_0, bi_6);
    ps = VMACHI51(ps, as_1, bs_5);  p0 = VMACHI51(p0, ar_1, br_5);  p1 = VMACHI51(p1, ai_1, bi_5);
    ps = VMACHI51(ps, as_2, bs_4);  p0 = VMACHI51(p0, ar_2, br_4);  p1 = VMACHI51(p1, ai_2, bi_4);
    ps = VMACHI51(ps, as_3, bs_3);  p0 = VMACHI51(p0, ar_3, br_3);  p1 = VMACHI51(p1, ai_3, bi_3);
    ps = VMACHI51(ps, as_4, bs_2);  p0 = VMACHI51(p0, ar_4, br_2);  p1 = VMACHI51(p1, ai_4, bi_2);
    ps = VMACHI51(ps, as_5, bs_1);  p0 = VMACHI51(p0, ar_5, br_1);  p1 = VMACHI51(p1, ai_5, bi_1);
    ps = VMACHI51(ps, as_6, bs_0);  p0 = VMACHI51(p0, ar_6, br_0);  p1 = VMACHI51(p1, ai_6, bi_0);
    ps = VMACLO(ps, as_0, bs_7);  p0 = VMACLO(p0, ar_0, br_7);  p1 = VMACLO(p1, ai_0, bi_7);
    ps = VMACLO(ps, as_1, bs_6);  p0 = VMACLO(p0, ar_1, br_6);  p1 = VMACLO(p1, ai_1, bi_6);
    ps = VMACLO(ps, as_2, bs_5);  p0 = VMACLO(p0, ar_2, br_5);  p1 = VMACLO(p1, ai_2, bi_5);
    ps = VMACLO(ps, as_3, bs_4);  p0 = VMACLO(p0, ar_3, br_4);  p1 = VMACLO(p1, ai_3, bi_4);
    ps = VMACLO(ps, as_4, bs_3);  p0 = VMACLO(p0, ar_4, br_3);  p1 = VMACLO(p1, ai_4, bi_3);
    ps = VMACLO(ps, as_5, bs_2);  p0 = VMACLO(p0, ar_5, br_2);  p1 = VMACLO(p1, ai_5, bi_2);
    ps = VMACLO(ps, as_6, bs_1);  p0 = VMACLO(p0, ar_6, br_1);  p1 = VMACLO(p1, ai_6, bi_1);
    ps = VMACLO(ps, as_7, bs_0);  p0 = VMACLO(p0, ar_7, br_0);  p1 = VMACLO(p1, ai_7, bi_0);
    zr[7] = VSUB(p0, p1);
    zi[7] = VSUB(VSUB(ps, p0), p1);

    ps = VZERO; p0 = VZERO; p1 = VZERO;
    ps = VMACHI51(ps, as_0, bs_7);  p0 = VMACHI51(p0, ar_0, br_7);  p1 = VMACHI51(p1, ai_0, bi_7);
    ps = VMACHI51(ps, as_1, bs_6);  p0 = VMACHI51(p0, ar_1, br_6);  p1 = VMACHI51(p1, ai_1, bi_6);
    ps = VMACHI51(ps, as_2, bs_5);  p0 = VMACHI51(p0, ar_2, br_5);  p1 = VMACHI51(p1, ai_2, bi_5);
    ps = VMACHI51(ps, as_3, bs_4);  p0 = VMACHI51(p0, ar_3, br_4);  p1 = VMACHI51(p1, ai_3, bi_4);
    ps = VMACHI51(ps, as_4, bs_3);  p0 = VMACHI51(p0, ar_4, br_3);  p1 = VMACHI51(p1, ai_4, bi_3);
    ps = VMACHI51(ps, as_5, bs_2);  p0 = VMACHI51(p0, ar_5, br_2);  p1 = VMACHI51(p1, ai_5, bi_2);
    ps = VMACHI51(ps, as_6, bs_1);  p0 = VMACHI51(p0, ar_6, br_1);  p1 = VMACHI51(p1, ai_6, bi_1);
    ps = VMACHI51(ps, as_7, bs_0);  p0 = VMACHI51(p0, ar_7, br_0);  p1 = VMACHI51(p1, ai_7, bi_0);
    ps = VMACLO(ps, as_0, bs_8);  p0 = VMACLO(p0, ar_0, br_8);  p1 = VMACLO(p1, ai_0, bi_8);
    ps = VMACLO(ps, as_1, bs_7);  p0 = VMACLO(p0, ar_1, br_7);  p1 = VMACLO(p1, ai_1, bi_7);
    ps = VMACLO(ps, as_2, bs_6);  p0 = VMACLO(p0, ar_2, br_6);  p1 = VMACLO(p1, ai_2, bi_6);
    ps = VMACLO(ps, as_3, bs_5);  p0 = VMACLO(p0, ar_3, br_5);  p1 = VMACLO(p1, ai_3, bi_5);
    ps = VMACLO(ps, as_4, bs_4);  p0 = VMACLO(p0, ar_4, br_4);  p1 = VMACLO(p1, ai_4, bi_4);
    ps = VMACLO(ps, as_5, bs_3);  p0 = VMACLO(p0, ar_5, br_3);  p1 = VMACLO(p1, ai_5, bi_3);
    ps = VMACLO(ps, as_6, bs_2);  p0 = VMACLO(p0, ar_6, br_2);  p1 = VMACLO(p1, ai_6, bi_2);
    ps = VMACLO(ps, as_7, bs_1);  p0 = VMACLO(p0, ar_7, br_1);  p1 = VMACLO(p1, ai_7, bi_1);
    ps = VMACLO(ps, as_8, bs_0);  p0 = VMACLO(p0, ar_8, br_0);  p1 = VMACLO(p1, ai_8, bi_0);
    zr[8] = VSUB(p0, p1);
    zi[8] = VSUB(VSUB(ps, p0), p1);

    ps = VZERO; p0 = VZERO; p1 = VZERO;
    ps = VMACHI51(ps, as_0, bs_8);  p0 = VMACHI51(p0, ar_0, br_8);  p1 = VMACHI51(p1, ai_0, bi_8);
    ps = VMACHI51(ps, as_1, bs_7);  p0 = VMACHI51(p0, ar_1, br_7);  p1 = VMACHI51(p1, ai_1, bi_7);
    ps = VMACHI51(ps, as_2, bs_6);  p0 = VMACHI51(p0, ar_2, br_6);  p1 = VMACHI51(p1, ai_2, bi_6);
    ps = VMACHI51(ps, as_3, bs_5);  p0 = VMACHI51(p0, ar_3, br_5);  p1 = VMACHI51(p1, ai_3, bi_5);
    ps = VMACHI51(ps, as_4, bs_4);  p0 = VMACHI51(p0, ar_4, br_4);  p1 = VMACHI51(p1, ai_4, bi_4);
    ps = VMACHI51(ps, as_5, bs_3);  p0 = VMACHI51(p0, ar_5, br_3);  p1 = VMACHI51(p1, ai_5, bi_3);
    ps = VMACHI51(ps, as_6, bs_2);  p0 = VMACHI51(p0, ar_6, br_2);  p1 = VMACHI51(p1, ai_6, bi_2);
    ps = VMACHI51(ps, as_7, bs_1);  p0 = VMACHI51(p0, ar_7, br_1);  p1 = VMACHI51(p1, ai_7, bi_1);
    ps = VMACHI51(ps, as_8, bs_0);  p0 = VMACHI51(p0, ar_8, br_0);  p1 = VMACHI51(p1, ai_8, bi_0);
    ps = VMACLO(ps, as_1, bs_8);  p0 = VMACLO(p0, ar_1, br_8);  p1 = VMACLO(p1, ai_1, bi_8);
    ps = VMACLO(ps, as_2, bs_7);  p0 = VMACLO(p0, ar_2, br_7);  p1 = VMACLO(p1, ai_2, bi_7);
    ps = VMACLO(ps, as_3, bs_6);  p0 = VMACLO(p0, ar_3, br_6);  p1 = VMACLO(p1, ai_3, bi_6);
    ps = VMACLO(ps, as_4, bs_5);  p0 = VMACLO(p0, ar_4, br_5);  p1 = VMACLO(p1, ai_4, bi_5);
    ps = VMACLO(ps, as_5, bs_4);  p0 = VMACLO(p0, ar_5, br_4);  p1 = VMACLO(p1, ai_5, bi_4);
    ps = VMACLO(ps, as_6, bs_3);  p0 = VMACLO(p0, ar_6, br_3);  p1 = VMACLO(p1, ai_6, bi_3);
    ps = VMACLO(ps, as_7, bs_2);  p0 = VMACLO(p0, ar_7, br_2);  p1 = VMACLO(p1, ai_7, bi_2);
    ps = VMACLO(ps, as_8, bs_1);  p0 = VMACLO(p0, ar_8, br_1);  p1 = VMACLO(p1, ai_8, bi_1);
    zr[9] = VSUB(p0, p1);
    zi[9] = VSUB(VSUB(ps, p0), p1);

    ps = VZERO; p0 = VZERO; p1 = VZERO;
    ps = VMACHI51(ps, as_1, bs_8);  p0 = VMACHI51(p0, ar_1, br_8);  p1 = VMACHI51(p1, ai_1, bi_8);
    ps = VMACHI51(ps, as_2, bs_7);  p0 = VMACHI51(p0, ar_2, br_7);  p1 = VMACHI51(p1, ai_2, bi_7);
    ps = VMACHI51(ps, as_3, bs_6);  p0 = VMACHI51(p0, ar_3, br_6);  p1 = VMACHI51(p1, ai_3, bi_6);
    ps = VMACHI51(ps, as_4, bs_5);  p0 = VMACHI51(p0, ar_4, br_5);  p1 = VMACHI51(p1, ai_4, bi_5);
    ps = VMACHI51(ps, as_5, bs_4);  p0 = VMACHI51(p0, ar_5, br_4);  p1 = VMACHI51(p1, ai_5, bi_4);
    ps = VMACHI51(ps, as_6, bs_3);  p0 = VMACHI51(p0, ar_6, br_3);  p1 = VMACHI51(p1, ai_6, bi_3);
    ps = VMACHI51(ps, as_7, bs_2);  p0 = VMACHI51(p0, ar_7, br_2);  p1 = VMACHI51(p1, ai_7, bi_2);
    ps = VMACHI51(ps, as_8, bs_1);  p0 = VMACHI51(p0, ar_8, br_1);  p1 = VMACHI51(p1, ai_8, bi_1);
    ps = VMACLO(ps, as_2, bs_8);  p0 = VMACLO(p0, ar_2, br_8);  p1 = VMACLO(p1, ai_2, bi_8);
    ps = VMACLO(ps, as_3, bs_7);  p0 = VMACLO(p0, ar_3, br_7);  p1 = VMACLO(p1, ai_3, bi_7);
    ps = VMACLO(ps, as_4, bs_6);  p0 = VMACLO(p0, ar_4, br_6);  p1 = VMACLO(p1, ai_4, bi_6);
    ps = VMACLO(ps, as_5, bs_5);  p0 = VMACLO(p0, ar_5, br_5);  p1 = VMACLO(p1, ai_5, bi_5);
    ps = VMACLO(ps, as_6, bs_4);  p0 = VMACLO(p0, ar_6, br_4);  p1 = VMACLO(p1, ai_6, bi_4);
    ps = VMACLO(ps, as_7, bs_3);  p0 = VMACLO(p0, ar_7, br_3);  p1 = VMACLO(p1, ai_7, bi_3);
    ps = VMACLO(ps, as_8, bs_2);  p0 = VMACLO(p0, ar_8, br_2);  p1 = VMACLO(p1, ai_8, bi_2);
    zr[10] = VSUB(p0, p1);
    zi[10] = VSUB(VSUB(ps, p0), p1);

    ps = VZERO; p0 = VZERO; p1 = VZERO;
    ps = VMACHI51(ps, as_2, bs_8);  p0 = VMACHI51(p0, ar_2, br_8);  p1 = VMACHI51(p1, ai_2, bi_8);
    ps = VMACHI51(ps, as_3, bs_7);  p0 = VMACHI51(p0, ar_3, br_7);  p1 = VMACHI51(p1, ai_3, bi_7);
    ps = VMACHI51(ps, as_4, bs_6);  p0 = VMACHI51(p0, ar_4, br_6);  p1 = VMACHI51(p1, ai_4, bi_6);
    ps = VMACHI51(ps, as_5, bs_5);  p0 = VMACHI51(p0, ar_5, br_5);  p1 = VMACHI51(p1, ai_5, bi_5);
    ps = VMACHI51(ps, as_6, bs_4);  p0 = VMACHI51(p0, ar_6, br_4);  p1 = VMACHI51(p1, ai_6, bi_4);
    ps = VMACHI51(ps, as_7, bs_3);  p0 = VMACHI51(p0, ar_7, br_3);  p1 = VMACHI51(p1, ai_7, bi_3);
    ps = VMACHI51(ps, as_8, bs_2);  p0 = VMACHI51(p0, ar_8, br_2);  p1 = VMACHI51(p1, ai_8, bi_2);
    ps = VMACLO(ps, as_3, bs_8);  p0 = VMACLO(p0, ar_3, br_8);  p1 = VMACLO(p1, ai_3, bi_8);
    ps = VMACLO(ps, as_4, bs_7);  p0 = VMACLO(p0, ar_4, br_7);  p1 = VMACLO(p1, ai_4, bi_7);
    ps = VMACLO(ps, as_5, bs_6);  p0 = VMACLO(p0, ar_5, br_6);  p1 = VMACLO(p1, ai_5, bi_6);
    ps = VMACLO(ps, as_6, bs_5);  p0 = VMACLO(p0, ar_6, br_5);  p1 = VMACLO(p1, ai_6, bi_5);
    ps = VMACLO(ps, as_7, bs_4);  p0 = VMACLO(p0, ar_7, br_4);  p1 = VMACLO(p1, ai_7, bi_4);
    ps = VMACLO(ps, as_8, bs_3);  p0 = VMACLO(p0, ar_8, br_3);  p1 = VMACLO(p1, ai_8, bi_3);
    zr[11] = VSUB(p0, p1);
    zi[11] = VSUB(VSUB(ps, p0), p1);

    ps = VZERO; p0 = VZERO; p1 = VZERO;
    ps = VMACHI51(ps, as_3, bs_8);  p0 = VMACHI51(p0, ar_3, br_8);  p1 = VMACHI51(p1, ai_3, bi_8);
    ps = VMACHI51(ps, as_4, bs_7);  p0 = VMACHI51(p0, ar_4, br_7);  p1 = VMACHI51(p1, ai_4, bi_7);
    ps = VMACHI51(ps, as_5, bs_6);  p0 = VMACHI51(p0, ar_5, br_6);  p1 = VMACHI51(p1, ai_5, bi_6);
    ps = VMACHI51(ps, as_6, bs_5);  p0 = VMACHI51(p0, ar_6, br_5);  p1 = VMACHI51(p1, ai_6, bi_5);
    ps = VMACHI51(ps, as_7, bs_4);  p0 = VMACHI51(p0, ar_7, br_4);  p1 = VMACHI51(p1, ai_7, bi_4);
    ps = VMACHI51(ps, as_8, bs_3);  p0 = VMACHI51(p0, ar_8, br_3);  p1 = VMACHI51(p1, ai_8, bi_3);
    ps = VMACLO(ps, as_4, bs_8);  p0 = VMACLO(p0, ar_4, br_8);  p1 = VMACLO(p1, ai_4, bi_8);
    ps = VMACLO(ps, as_5, bs_7);  p0 = VMACLO(p0, ar_5, br_7);  p1 = VMACLO(p1, ai_5, bi_7);
    ps = VMACLO(ps, as_6, bs_6);  p0 = VMACLO(p0, ar_6, br_6);  p1 = VMACLO(p1, ai_6, bi_6);
    ps = VMACLO(ps, as_7, bs_5);  p0 = VMACLO(p0, ar_7, br_5);  p1 = VMACLO(p1, ai_7, bi_5);
    ps = VMACLO(ps, as_8, bs_4);  p0 = VMACLO(p0, ar_8, br_4);  p1 = VMACLO(p1, ai_8, bi_4);
    zr[12] = VSUB(p0, p1);
    zi[12] = VSUB(VSUB(ps, p0), p1);

    ps = VZERO; p0 = VZERO; p1 = VZERO;
    ps = VMACHI51(ps, as_4, bs_8);  p0 = VMACHI51(p0, ar_4, br_8);  p1 = VMACHI51(p1, ai_4, bi_8);
    ps = VMACHI51(ps, as_5, bs_7);  p0 = VMACHI51(p0, ar_5, br_7);  p1 = VMACHI51(p1, ai_5, bi_7);
    ps = VMACHI51(ps, as_6, bs_6);  p0 = VMACHI51(p0, ar_6, br_6);  p1 = VMACHI51(p1, ai_6, bi_6);
    ps = VMACHI51(ps, as_7, bs_5);  p0 = VMACHI51(p0, ar_7, br_5);  p1 = VMACHI51(p1, ai_7, bi_5);
    ps = VMACHI51(ps, as_8, bs_4);  p0 = VMACHI51(p0, ar_8, br_4);  p1 = VMACHI51(p1, ai_8, bi_4);
    ps = VMACLO(ps, as_5, bs_8);  p0 = VMACLO(p0, ar_5, br_8);  p1 = VMACLO(p1, ai_5, bi_8);
    ps = VMACLO(ps, as_6, bs_7);  p0 = VMACLO(p0, ar_6, br_7);  p1 = VMACLO(p1, ai_6, bi_7);
    ps = VMACLO(ps, as_7, bs_6);  p0 = VMACLO(p0, ar_7, br_6);  p1 = VMACLO(p1, ai_7, bi_6);
    ps = VMACLO(ps, as_8, bs_5);  p0 = VMACLO(p0, ar_8, br_5);  p1 = VMACLO(p1, ai_8, bi_5);
    zr[13] = VSUB(p0, p1);
    zi[13] = VSUB(VSUB(ps, p0), p1);

    ps = VZERO; p0 = VZERO; p1 = VZERO;
    ps = VMACHI51(ps, as_5, bs_8);  p0 = VMACHI51(p0, ar_5, br_8);  p1 = VMACHI51(p1, ai_5, bi_8);
    ps = VMACHI51(ps, as_6, bs_7);  p0 = VMACHI51(p0, ar_6, br_7);  p1 = VMACHI51(p1, ai_6, bi_7);
    ps = VMACHI51(ps, as_7, bs_6);  p0 = VMACHI51(p0, ar_7, br_6);  p1 = VMACHI51(p1, ai_7, bi_6);
    ps = VMACHI51(ps, as_8, bs_5);  p0 = VMACHI51(p0, ar_8, br_5);  p1 = VMACHI51(p1, ai_8, bi_5);
    ps = VMACLO(ps, as_6, bs_8);  p0 = VMACLO(p0, ar_6, br_8);  p1 = VMACLO(p1, ai_6, bi_8);
    ps = VMACLO(ps, as_7, bs_7);  p0 = VMACLO(p0, ar_7, br_7);  p1 = VMACLO(p1, ai_7, bi_7);
    ps = VMACLO(ps, as_8, bs_6);  p0 = VMACLO(p0, ar_8, br_6);  p1 = VMACLO(p1, ai_8, bi_6);
    zr[14] = VSUB(p0, p1);
    zi[14] = VSUB(VSUB(ps, p0), p1);

    ps = VZERO; p0 = VZERO; p1 = VZERO;
    ps = VMACHI51(ps, as_6, bs_8);  p0 = VMACHI51(p0, ar_6, br_8);  p1 = VMACHI51(p1, ai_6, bi_8);
    ps = VMACHI51(ps, as_7, bs_7);  p0 = VMACHI51(p0, ar_7, br_7);  p1 = VMACHI51(p1, ai_7, bi_7);
    ps = VMACHI51(ps, as_8, bs_6);  p0 = VMACHI51(p0, ar_8, br_6);  p1 = VMACHI51(p1, ai_8, bi_6);
    ps = VMACLO(ps, as_7, bs_8);  p0 = VMACLO(p0, ar_7, br_8);  p1 = VMACLO(p1, ai_7, bi_8);
    ps = VMACLO(ps, as_8, bs_7);  p0 = VMACLO(p0, ar_8, br_7);  p1 = VMACLO(p1, ai_8, bi_7);
    zr[15] = VSUB(p0, p1);
    zi[15] = VSUB(VSUB(ps, p0), p1);

    ps = VZERO; p0 = VZERO; p1 = VZERO;
    ps = VMACHI51(ps, as_7, bs_8);  p0 = VMACHI51(p0, ar_7, br_8);  p1 = VMACHI51(p1, ai_7, bi_8);
    ps = VMACHI51(ps, as_8, bs_7);  p0 = VMACHI51(p0, ar_8, br_7);  p1 = VMACHI51(p1, ai_8, bi_7);
    ps = VMACLO(ps, as_8, bs_8);  p0 = VMACLO(p0, ar_8, br_8);  p1 = VMACLO(p1, ai_8, bi_8);
    zr[16] = VSUB(p0, p1);
    zi[16] = VSUB(VSUB(ps, p0), p1);

    ps = VZERO; p0 = VZERO; p1 = VZERO;
    ps = VMACHI51(ps, as_8, bs_8);  p0 = VMACHI51(p0, ar_8, br_8);  p1 = VMACHI51(p1, ai_8, bi_8);
    zr[17] = VSUB(p0, p1);
    zi[17] = VSUB(VSUB(ps, p0), p1);

    ps = VZERO; p0 = VZERO; p1 = VZERO;
    ps = VMACHI51(ps, as_8, bs_8);  p0 = VMACHI51(p0, ar_8, br_8);  p1 = VMACHI51(p1, ai_8, bi_8);
    zr[18] = VSUB(p0, p1);
    zi[18] = VSUB(VSUB(ps, p0), p1);

    fp8_51_rdc_signed(&r->re, zr);
    fp8_51_rdc_signed(&r->im, zi);
}

void fp2_51_sqr8x1x1(vfp2_51 *r, const vfp2_51 *a) {
    fp8_51 t0, t1;
    fp8_51 a_re_copy, a_im_copy;
    const fp8_51 *a_re = &a->re;
    const fp8_51 *a_im = &a->im;

    if (r == a) {
        a_re_copy = a->re;
        a_im_copy = a->im;
        a_re = &a_re_copy;
        a_im = &a_im_copy;
    }

    /* r = (a0 + a1)(a0 - a1) + 2*a0*a1*i. */
    fp8_51_add_raw(&t0, a_re, a_im);        // t0 = a0 + a1 [16p], inputs [8p]
    fp8_51_sub_add8p(&t1, a_re, a_im);            // t1 = a0 - a1 [16p], inputs [8p]
    fp8_51_mul(&r->im, a_re, a_im);    // r1 = a0*a1 [2p]
    fp8_51_add_raw(&r->im, &r->im, &r->im); // r1 = 2*a0*a1 [4p]
    fp8_51_cond_sub2p(&r->im, &r->im);           // r1 [2p]
    fp8_51_mul(&r->re, &t0, &t1);      // r0 = (a0 + a1)(a0 - a1) [2p]
}
//4x1x2 way fp2 add/sub/mul/sqr
static void
fp4_sub_add2p_local(fp4_51 *r, const fp4_51 *a, const fp4_51 *b)
{
    fp4_51 b_copy;
    fp4_51 two_p, t;
    const fp4_51 *b_ptr = b;

    if (r == b) {
        b_copy = *b;
        b_ptr = &b_copy;
    }

    fp4_51_load(&two_p, P51_X2);
    fp4_51_add_raw(&t, a, &two_p);
    (void)fp4_51_sub_raw(r, &t, b_ptr);
}

static void
fp4_sub_add4p_local(fp4_51 *r, const fp4_51 *a, const fp4_51 *b)
{
    fp4_51 a_copy, b_copy;
    __mmask8 borrow_pair;

    if (r == a || r == b) {
        a_copy = *a;
        b_copy = *b;
        borrow_pair = fp4_51_sub_raw(r, &a_copy, &b_copy);
    } else {
        borrow_pair = fp4_51_sub_raw(r, a, b);
    }
    for (int i = 0; i < 4; i++) {
        fp4_51_cond_addp(r, borrow_pair);
    }
}

static void
fp4_cond_sub_4p_local(fp4_51 *r, const fp4_51 *a)
{
    fp4_51 four_p, diff;
    __mmask8 borrow_pair, sub_mask;

    fp4_51_load(&four_p, P51_X4);
    borrow_pair = fp4_51_sub_raw(&diff, a, &four_p);
    sub_mask = (uint8_t)(~borrow_pair);
    for (int i = 0; i < 5; i++) {
        r->zmm[i] = VMBLEND(sub_mask, a->zmm[i], diff.zmm[i]);
    }
    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
}

// 4x2x1 way fp2 add/sub/mul/sqr
// |a1|a0|b1|b0|...| 4 elements packed in 2 lanes using fp8_51
#define VZSHUF(X, Y, Z)       _mm512_maskz_shuffle_epi32(X, Y, Z)
#define VSHUF32(X, IMM)       _mm512_shuffle_epi32((X), (IMM))
// a1|a0 -> a0|a1
static void fp8_swap_pair_halves_4x2x1w(fp8_51 *r, const fp8_51 *a)
{
    r->limb[0] = VSHUF32(a->limb[0], 0x4E);
    r->limb[1] = VSHUF32(a->limb[1], 0x4E);
    r->limb[2] = VSHUF32(a->limb[2], 0x4E);
    r->limb[3] = VSHUF32(a->limb[3], 0x4E);
    r->limb[4] = VSHUF32(a->limb[4], 0x4E);
    r->limb[5] = VSHUF32(a->limb[5], 0x4E);
    r->limb[6] = VSHUF32(a->limb[6], 0x4E);
    r->limb[7] = VSHUF32(a->limb[7], 0x4E);
    r->limb[8] = VSHUF32(a->limb[8], 0x4E);
}
// a1|a0 -> a0|a0
static void fp8_broadcast_low_half_4x2x1w(fp8_51 *r, const fp8_51 *a)
{
    r->limb[0] = VSHUF32(a->limb[0], 0x44);
    r->limb[1] = VSHUF32(a->limb[1], 0x44);
    r->limb[2] = VSHUF32(a->limb[2], 0x44);
    r->limb[3] = VSHUF32(a->limb[3], 0x44);
    r->limb[4] = VSHUF32(a->limb[4], 0x44);
    r->limb[5] = VSHUF32(a->limb[5], 0x44);
    r->limb[6] = VSHUF32(a->limb[6], 0x44);
    r->limb[7] = VSHUF32(a->limb[7], 0x44);
    r->limb[8] = VSHUF32(a->limb[8], 0x44);
}
// a1|a0 -> a1|a1
static void fp8_broadcast_high_half_4x2x1w(fp8_51 *r, const fp8_51 *a)
{
    r->limb[0] = VSHUF32(a->limb[0], 0xEE);
    r->limb[1] = VSHUF32(a->limb[1], 0xEE);
    r->limb[2] = VSHUF32(a->limb[2], 0xEE);
    r->limb[3] = VSHUF32(a->limb[3], 0xEE);
    r->limb[4] = VSHUF32(a->limb[4], 0xEE);
    r->limb[5] = VSHUF32(a->limb[5], 0xEE);
    r->limb[6] = VSHUF32(a->limb[6], 0xEE);
    r->limb[7] = VSHUF32(a->limb[7], 0xEE);
    r->limb[8] = VSHUF32(a->limb[8], 0xEE);
}

void
fp2_51_add4x2x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    fp8_51_add_raw(r, a, b);
    fp8_51_cond_sub2p(r, r);
}

void
fp2_51_sub4x2x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    if (r == b) {
        fp8_51 b_copy = *b;
        fp8_51_sub_add2p(r, a, &b_copy);
        fp8_51_cond_sub2p(r, r);
        return;
    }

    fp8_51_sub_add2p(r, a, b);
    fp8_51_cond_sub2p(r, r);
}

void
fp2_51_add4x2x1_raw(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    fp8_51_add_raw(r, a, b);
}

void
fp2_51_sub4x2x1_add2p(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    fp8_51_sub_add2p(r, a, b);
}

void
fp2_51_sub4x2x1_add4p(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    fp8_51_sub_add4p(r, a, b);
}

void fp2_51_mul4x2x1_1rdc(fp8_51 *r, const fp8_51 *a, const fp8_51 *b) {
    fp8_51 a0_both, a1_both, b_swapped;
    __m512i z0[19], z1[19];

    fp8_broadcast_low_half_4x2x1w(&a0_both, a);  // a0|a0, inputs [8p]
    fp8_broadcast_high_half_4x2x1w(&a1_both, a); // a1|a1, inputs [8p]
    fp8_swap_pair_halves_4x2x1w(&b_swapped, b);  // b0|b1, inputs [8p]

    fp8_51_product(z0, &a0_both, b);          // z0 = a0*b1 | a0*b0
    fp8_51_product(z1, &a1_both, &b_swapped); // z1 = a1*b0 | a1*b1

    for (int i = 0; i < 19; i++) {
        const __m512i diff = VSUB(z0[i], z1[i]);
        const __m512i sum = VADD(z0[i], z1[i]);

        z0[i] = VMBLEND(MASK_HI, diff, sum);
    }

    fp8_51_rdc_signed(r, z0);
}

// a = a1|a0|a3|a2....., b = b1|b0|....
void fp2_51_mul4x2x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b) {
    fp8_51 a0_both, a1_both, b_swapped;
    __m512i p0, p1, diff, sum, u, fp8_h, smask;
    __m512i z0, z1, z2, z3, z4, z5, z6, z7, z8, z9;
    __m512i z10, z11, z12, z13, z14, z15, z16, z17, z18;
    const __m512i pc0 = VSET1(P51[2] + 1);
    const __m512i pc1 = VSET1(P51[3]);
    const __m512i pc2 = VSET1(P51[4]);
    const __m512i pc3 = VSET1(P51[5]);
    const __m512i pc4 = VSET1(P51[6]);
    const __m512i pc5 = VSET1(P51[7]);
    const __m512i pc6 = VSET1(P51[8]);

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

    p0 = VZERO; p1 = VZERO;
    p0 = VMACLO(p0, a0_0, b_0);  p1 = VMACLO(p1, a1_0, bs_0);
    diff = VSUB(p0, p1);  sum = VADD(p0, p1);
    z0 = VMBLEND(MASK_HI, diff, sum);

    p0 = VZERO; p1 = VZERO;
    p0 = VMACHI51(p0, a0_0, b_0);  p1 = VMACHI51(p1, a1_0, bs_0);
    p0 = VMACLO(p0, a0_0, b_1);  p1 = VMACLO(p1, a1_0, bs_1);
    p0 = VMACLO(p0, a0_1, b_0);  p1 = VMACLO(p1, a1_1, bs_0);
    diff = VSUB(p0, p1);  sum = VADD(p0, p1);
    z1 = VMBLEND(MASK_HI, diff, sum);

    p0 = VZERO; p1 = VZERO;
    p0 = VMACHI51(p0, a0_0, b_1);  p1 = VMACHI51(p1, a1_0, bs_1);
    p0 = VMACHI51(p0, a0_1, b_0);  p1 = VMACHI51(p1, a1_1, bs_0);
    p0 = VMACLO(p0, a0_0, b_2);  p1 = VMACLO(p1, a1_0, bs_2);
    p0 = VMACLO(p0, a0_1, b_1);  p1 = VMACLO(p1, a1_1, bs_1);
    p0 = VMACLO(p0, a0_2, b_0);  p1 = VMACLO(p1, a1_2, bs_0);
    diff = VSUB(p0, p1);  sum = VADD(p0, p1);
    z2 = VMBLEND(MASK_HI, diff, sum);

    p0 = VZERO; p1 = VZERO;
    p0 = VMACHI51(p0, a0_0, b_2);  p1 = VMACHI51(p1, a1_0, bs_2);
    p0 = VMACHI51(p0, a0_1, b_1);  p1 = VMACHI51(p1, a1_1, bs_1);
    p0 = VMACHI51(p0, a0_2, b_0);  p1 = VMACHI51(p1, a1_2, bs_0);
    p0 = VMACLO(p0, a0_0, b_3);  p1 = VMACLO(p1, a1_0, bs_3);
    p0 = VMACLO(p0, a0_1, b_2);  p1 = VMACLO(p1, a1_1, bs_2);
    p0 = VMACLO(p0, a0_2, b_1);  p1 = VMACLO(p1, a1_2, bs_1);
    p0 = VMACLO(p0, a0_3, b_0);  p1 = VMACLO(p1, a1_3, bs_0);
    diff = VSUB(p0, p1);  sum = VADD(p0, p1);
    z3 = VMBLEND(MASK_HI, diff, sum);

    p0 = VZERO; p1 = VZERO;
    p0 = VMACHI51(p0, a0_0, b_3);  p1 = VMACHI51(p1, a1_0, bs_3);
    p0 = VMACHI51(p0, a0_1, b_2);  p1 = VMACHI51(p1, a1_1, bs_2);
    p0 = VMACHI51(p0, a0_2, b_1);  p1 = VMACHI51(p1, a1_2, bs_1);
    p0 = VMACHI51(p0, a0_3, b_0);  p1 = VMACHI51(p1, a1_3, bs_0);
    p0 = VMACLO(p0, a0_0, b_4);  p1 = VMACLO(p1, a1_0, bs_4);
    p0 = VMACLO(p0, a0_1, b_3);  p1 = VMACLO(p1, a1_1, bs_3);
    p0 = VMACLO(p0, a0_2, b_2);  p1 = VMACLO(p1, a1_2, bs_2);
    p0 = VMACLO(p0, a0_3, b_1);  p1 = VMACLO(p1, a1_3, bs_1);
    p0 = VMACLO(p0, a0_4, b_0);  p1 = VMACLO(p1, a1_4, bs_0);
    diff = VSUB(p0, p1);  sum = VADD(p0, p1);
    z4 = VMBLEND(MASK_HI, diff, sum);

    p0 = VZERO; p1 = VZERO;
    p0 = VMACHI51(p0, a0_0, b_4);  p1 = VMACHI51(p1, a1_0, bs_4);
    p0 = VMACHI51(p0, a0_1, b_3);  p1 = VMACHI51(p1, a1_1, bs_3);
    p0 = VMACHI51(p0, a0_2, b_2);  p1 = VMACHI51(p1, a1_2, bs_2);
    p0 = VMACHI51(p0, a0_3, b_1);  p1 = VMACHI51(p1, a1_3, bs_1);
    p0 = VMACHI51(p0, a0_4, b_0);  p1 = VMACHI51(p1, a1_4, bs_0);
    p0 = VMACLO(p0, a0_0, b_5);  p1 = VMACLO(p1, a1_0, bs_5);
    p0 = VMACLO(p0, a0_1, b_4);  p1 = VMACLO(p1, a1_1, bs_4);
    p0 = VMACLO(p0, a0_2, b_3);  p1 = VMACLO(p1, a1_2, bs_3);
    p0 = VMACLO(p0, a0_3, b_2);  p1 = VMACLO(p1, a1_3, bs_2);
    p0 = VMACLO(p0, a0_4, b_1);  p1 = VMACLO(p1, a1_4, bs_1);
    p0 = VMACLO(p0, a0_5, b_0);  p1 = VMACLO(p1, a1_5, bs_0);
    diff = VSUB(p0, p1);  sum = VADD(p0, p1);
    z5 = VMBLEND(MASK_HI, diff, sum);

    p0 = VZERO; p1 = VZERO;
    p0 = VMACHI51(p0, a0_0, b_5);  p1 = VMACHI51(p1, a1_0, bs_5);
    p0 = VMACHI51(p0, a0_1, b_4);  p1 = VMACHI51(p1, a1_1, bs_4);
    p0 = VMACHI51(p0, a0_2, b_3);  p1 = VMACHI51(p1, a1_2, bs_3);
    p0 = VMACHI51(p0, a0_3, b_2);  p1 = VMACHI51(p1, a1_3, bs_2);
    p0 = VMACHI51(p0, a0_4, b_1);  p1 = VMACHI51(p1, a1_4, bs_1);
    p0 = VMACHI51(p0, a0_5, b_0);  p1 = VMACHI51(p1, a1_5, bs_0);
    p0 = VMACLO(p0, a0_0, b_6);  p1 = VMACLO(p1, a1_0, bs_6);
    p0 = VMACLO(p0, a0_1, b_5);  p1 = VMACLO(p1, a1_1, bs_5);
    p0 = VMACLO(p0, a0_2, b_4);  p1 = VMACLO(p1, a1_2, bs_4);
    p0 = VMACLO(p0, a0_3, b_3);  p1 = VMACLO(p1, a1_3, bs_3);
    p0 = VMACLO(p0, a0_4, b_2);  p1 = VMACLO(p1, a1_4, bs_2);
    p0 = VMACLO(p0, a0_5, b_1);  p1 = VMACLO(p1, a1_5, bs_1);
    p0 = VMACLO(p0, a0_6, b_0);  p1 = VMACLO(p1, a1_6, bs_0);
    diff = VSUB(p0, p1);  sum = VADD(p0, p1);
    z6 = VMBLEND(MASK_HI, diff, sum);

    p0 = VZERO; p1 = VZERO;
    p0 = VMACHI51(p0, a0_0, b_6);  p1 = VMACHI51(p1, a1_0, bs_6);
    p0 = VMACHI51(p0, a0_1, b_5);  p1 = VMACHI51(p1, a1_1, bs_5);
    p0 = VMACHI51(p0, a0_2, b_4);  p1 = VMACHI51(p1, a1_2, bs_4);
    p0 = VMACHI51(p0, a0_3, b_3);  p1 = VMACHI51(p1, a1_3, bs_3);
    p0 = VMACHI51(p0, a0_4, b_2);  p1 = VMACHI51(p1, a1_4, bs_2);
    p0 = VMACHI51(p0, a0_5, b_1);  p1 = VMACHI51(p1, a1_5, bs_1);
    p0 = VMACHI51(p0, a0_6, b_0);  p1 = VMACHI51(p1, a1_6, bs_0);
    p0 = VMACLO(p0, a0_0, b_7);  p1 = VMACLO(p1, a1_0, bs_7);
    p0 = VMACLO(p0, a0_1, b_6);  p1 = VMACLO(p1, a1_1, bs_6);
    p0 = VMACLO(p0, a0_2, b_5);  p1 = VMACLO(p1, a1_2, bs_5);
    p0 = VMACLO(p0, a0_3, b_4);  p1 = VMACLO(p1, a1_3, bs_4);
    p0 = VMACLO(p0, a0_4, b_3);  p1 = VMACLO(p1, a1_4, bs_3);
    p0 = VMACLO(p0, a0_5, b_2);  p1 = VMACLO(p1, a1_5, bs_2);
    p0 = VMACLO(p0, a0_6, b_1);  p1 = VMACLO(p1, a1_6, bs_1);
    p0 = VMACLO(p0, a0_7, b_0);  p1 = VMACLO(p1, a1_7, bs_0);
    diff = VSUB(p0, p1);  sum = VADD(p0, p1);
    z7 = VMBLEND(MASK_HI, diff, sum);

    p0 = VZERO; p1 = VZERO;
    p0 = VMACHI51(p0, a0_0, b_7);  p1 = VMACHI51(p1, a1_0, bs_7);
    p0 = VMACHI51(p0, a0_1, b_6);  p1 = VMACHI51(p1, a1_1, bs_6);
    p0 = VMACHI51(p0, a0_2, b_5);  p1 = VMACHI51(p1, a1_2, bs_5);
    p0 = VMACHI51(p0, a0_3, b_4);  p1 = VMACHI51(p1, a1_3, bs_4);
    p0 = VMACHI51(p0, a0_4, b_3);  p1 = VMACHI51(p1, a1_4, bs_3);
    p0 = VMACHI51(p0, a0_5, b_2);  p1 = VMACHI51(p1, a1_5, bs_2);
    p0 = VMACHI51(p0, a0_6, b_1);  p1 = VMACHI51(p1, a1_6, bs_1);
    p0 = VMACHI51(p0, a0_7, b_0);  p1 = VMACHI51(p1, a1_7, bs_0);
    p0 = VMACLO(p0, a0_0, b_8);  p1 = VMACLO(p1, a1_0, bs_8);
    p0 = VMACLO(p0, a0_1, b_7);  p1 = VMACLO(p1, a1_1, bs_7);
    p0 = VMACLO(p0, a0_2, b_6);  p1 = VMACLO(p1, a1_2, bs_6);
    p0 = VMACLO(p0, a0_3, b_5);  p1 = VMACLO(p1, a1_3, bs_5);
    p0 = VMACLO(p0, a0_4, b_4);  p1 = VMACLO(p1, a1_4, bs_4);
    p0 = VMACLO(p0, a0_5, b_3);  p1 = VMACLO(p1, a1_5, bs_3);
    p0 = VMACLO(p0, a0_6, b_2);  p1 = VMACLO(p1, a1_6, bs_2);
    p0 = VMACLO(p0, a0_7, b_1);  p1 = VMACLO(p1, a1_7, bs_1);
    p0 = VMACLO(p0, a0_8, b_0);  p1 = VMACLO(p1, a1_8, bs_0);
    diff = VSUB(p0, p1);  sum = VADD(p0, p1);
    z8 = VMBLEND(MASK_HI, diff, sum);

    p0 = VZERO; p1 = VZERO;
    p0 = VMACHI51(p0, a0_0, b_8);  p1 = VMACHI51(p1, a1_0, bs_8);
    p0 = VMACHI51(p0, a0_1, b_7);  p1 = VMACHI51(p1, a1_1, bs_7);
    p0 = VMACHI51(p0, a0_2, b_6);  p1 = VMACHI51(p1, a1_2, bs_6);
    p0 = VMACHI51(p0, a0_3, b_5);  p1 = VMACHI51(p1, a1_3, bs_5);
    p0 = VMACHI51(p0, a0_4, b_4);  p1 = VMACHI51(p1, a1_4, bs_4);
    p0 = VMACHI51(p0, a0_5, b_3);  p1 = VMACHI51(p1, a1_5, bs_3);
    p0 = VMACHI51(p0, a0_6, b_2);  p1 = VMACHI51(p1, a1_6, bs_2);
    p0 = VMACHI51(p0, a0_7, b_1);  p1 = VMACHI51(p1, a1_7, bs_1);
    p0 = VMACHI51(p0, a0_8, b_0);  p1 = VMACHI51(p1, a1_8, bs_0);
    p0 = VMACLO(p0, a0_1, b_8);  p1 = VMACLO(p1, a1_1, bs_8);
    p0 = VMACLO(p0, a0_2, b_7);  p1 = VMACLO(p1, a1_2, bs_7);
    p0 = VMACLO(p0, a0_3, b_6);  p1 = VMACLO(p1, a1_3, bs_6);
    p0 = VMACLO(p0, a0_4, b_5);  p1 = VMACLO(p1, a1_4, bs_5);
    p0 = VMACLO(p0, a0_5, b_4);  p1 = VMACLO(p1, a1_5, bs_4);
    p0 = VMACLO(p0, a0_6, b_3);  p1 = VMACLO(p1, a1_6, bs_3);
    p0 = VMACLO(p0, a0_7, b_2);  p1 = VMACLO(p1, a1_7, bs_2);
    p0 = VMACLO(p0, a0_8, b_1);  p1 = VMACLO(p1, a1_8, bs_1);
    diff = VSUB(p0, p1);  sum = VADD(p0, p1);
    z9 = VMBLEND(MASK_HI, diff, sum);

    p0 = VZERO; p1 = VZERO;
    p0 = VMACHI51(p0, a0_1, b_8);  p1 = VMACHI51(p1, a1_1, bs_8);
    p0 = VMACHI51(p0, a0_2, b_7);  p1 = VMACHI51(p1, a1_2, bs_7);
    p0 = VMACHI51(p0, a0_3, b_6);  p1 = VMACHI51(p1, a1_3, bs_6);
    p0 = VMACHI51(p0, a0_4, b_5);  p1 = VMACHI51(p1, a1_4, bs_5);
    p0 = VMACHI51(p0, a0_5, b_4);  p1 = VMACHI51(p1, a1_5, bs_4);
    p0 = VMACHI51(p0, a0_6, b_3);  p1 = VMACHI51(p1, a1_6, bs_3);
    p0 = VMACHI51(p0, a0_7, b_2);  p1 = VMACHI51(p1, a1_7, bs_2);
    p0 = VMACHI51(p0, a0_8, b_1);  p1 = VMACHI51(p1, a1_8, bs_1);
    p0 = VMACLO(p0, a0_2, b_8);  p1 = VMACLO(p1, a1_2, bs_8);
    p0 = VMACLO(p0, a0_3, b_7);  p1 = VMACLO(p1, a1_3, bs_7);
    p0 = VMACLO(p0, a0_4, b_6);  p1 = VMACLO(p1, a1_4, bs_6);
    p0 = VMACLO(p0, a0_5, b_5);  p1 = VMACLO(p1, a1_5, bs_5);
    p0 = VMACLO(p0, a0_6, b_4);  p1 = VMACLO(p1, a1_6, bs_4);
    p0 = VMACLO(p0, a0_7, b_3);  p1 = VMACLO(p1, a1_7, bs_3);
    p0 = VMACLO(p0, a0_8, b_2);  p1 = VMACLO(p1, a1_8, bs_2);
    diff = VSUB(p0, p1);  sum = VADD(p0, p1);
    z10 = VMBLEND(MASK_HI, diff, sum);

    p0 = VZERO; p1 = VZERO;
    p0 = VMACHI51(p0, a0_2, b_8);  p1 = VMACHI51(p1, a1_2, bs_8);
    p0 = VMACHI51(p0, a0_3, b_7);  p1 = VMACHI51(p1, a1_3, bs_7);
    p0 = VMACHI51(p0, a0_4, b_6);  p1 = VMACHI51(p1, a1_4, bs_6);
    p0 = VMACHI51(p0, a0_5, b_5);  p1 = VMACHI51(p1, a1_5, bs_5);
    p0 = VMACHI51(p0, a0_6, b_4);  p1 = VMACHI51(p1, a1_6, bs_4);
    p0 = VMACHI51(p0, a0_7, b_3);  p1 = VMACHI51(p1, a1_7, bs_3);
    p0 = VMACHI51(p0, a0_8, b_2);  p1 = VMACHI51(p1, a1_8, bs_2);
    p0 = VMACLO(p0, a0_3, b_8);  p1 = VMACLO(p1, a1_3, bs_8);
    p0 = VMACLO(p0, a0_4, b_7);  p1 = VMACLO(p1, a1_4, bs_7);
    p0 = VMACLO(p0, a0_5, b_6);  p1 = VMACLO(p1, a1_5, bs_6);
    p0 = VMACLO(p0, a0_6, b_5);  p1 = VMACLO(p1, a1_6, bs_5);
    p0 = VMACLO(p0, a0_7, b_4);  p1 = VMACLO(p1, a1_7, bs_4);
    p0 = VMACLO(p0, a0_8, b_3);  p1 = VMACLO(p1, a1_8, bs_3);
    diff = VSUB(p0, p1);  sum = VADD(p0, p1);
    z11 = VMBLEND(MASK_HI, diff, sum);

    p0 = VZERO; p1 = VZERO;
    p0 = VMACHI51(p0, a0_3, b_8);  p1 = VMACHI51(p1, a1_3, bs_8);
    p0 = VMACHI51(p0, a0_4, b_7);  p1 = VMACHI51(p1, a1_4, bs_7);
    p0 = VMACHI51(p0, a0_5, b_6);  p1 = VMACHI51(p1, a1_5, bs_6);
    p0 = VMACHI51(p0, a0_6, b_5);  p1 = VMACHI51(p1, a1_6, bs_5);
    p0 = VMACHI51(p0, a0_7, b_4);  p1 = VMACHI51(p1, a1_7, bs_4);
    p0 = VMACHI51(p0, a0_8, b_3);  p1 = VMACHI51(p1, a1_8, bs_3);
    p0 = VMACLO(p0, a0_4, b_8);  p1 = VMACLO(p1, a1_4, bs_8);
    p0 = VMACLO(p0, a0_5, b_7);  p1 = VMACLO(p1, a1_5, bs_7);
    p0 = VMACLO(p0, a0_6, b_6);  p1 = VMACLO(p1, a1_6, bs_6);
    p0 = VMACLO(p0, a0_7, b_5);  p1 = VMACLO(p1, a1_7, bs_5);
    p0 = VMACLO(p0, a0_8, b_4);  p1 = VMACLO(p1, a1_8, bs_4);
    diff = VSUB(p0, p1);  sum = VADD(p0, p1);
    z12 = VMBLEND(MASK_HI, diff, sum);

    p0 = VZERO; p1 = VZERO;
    p0 = VMACHI51(p0, a0_4, b_8);  p1 = VMACHI51(p1, a1_4, bs_8);
    p0 = VMACHI51(p0, a0_5, b_7);  p1 = VMACHI51(p1, a1_5, bs_7);
    p0 = VMACHI51(p0, a0_6, b_6);  p1 = VMACHI51(p1, a1_6, bs_6);
    p0 = VMACHI51(p0, a0_7, b_5);  p1 = VMACHI51(p1, a1_7, bs_5);
    p0 = VMACHI51(p0, a0_8, b_4);  p1 = VMACHI51(p1, a1_8, bs_4);
    p0 = VMACLO(p0, a0_5, b_8);  p1 = VMACLO(p1, a1_5, bs_8);
    p0 = VMACLO(p0, a0_6, b_7);  p1 = VMACLO(p1, a1_6, bs_7);
    p0 = VMACLO(p0, a0_7, b_6);  p1 = VMACLO(p1, a1_7, bs_6);
    p0 = VMACLO(p0, a0_8, b_5);  p1 = VMACLO(p1, a1_8, bs_5);
    diff = VSUB(p0, p1);  sum = VADD(p0, p1);
    z13 = VMBLEND(MASK_HI, diff, sum);

    p0 = VZERO; p1 = VZERO;
    p0 = VMACHI51(p0, a0_5, b_8);  p1 = VMACHI51(p1, a1_5, bs_8);
    p0 = VMACHI51(p0, a0_6, b_7);  p1 = VMACHI51(p1, a1_6, bs_7);
    p0 = VMACHI51(p0, a0_7, b_6);  p1 = VMACHI51(p1, a1_7, bs_6);
    p0 = VMACHI51(p0, a0_8, b_5);  p1 = VMACHI51(p1, a1_8, bs_5);
    p0 = VMACLO(p0, a0_6, b_8);  p1 = VMACLO(p1, a1_6, bs_8);
    p0 = VMACLO(p0, a0_7, b_7);  p1 = VMACLO(p1, a1_7, bs_7);
    p0 = VMACLO(p0, a0_8, b_6);  p1 = VMACLO(p1, a1_8, bs_6);
    diff = VSUB(p0, p1);  sum = VADD(p0, p1);
    z14 = VMBLEND(MASK_HI, diff, sum);

    p0 = VZERO; p1 = VZERO;
    p0 = VMACHI51(p0, a0_6, b_8);  p1 = VMACHI51(p1, a1_6, bs_8);
    p0 = VMACHI51(p0, a0_7, b_7);  p1 = VMACHI51(p1, a1_7, bs_7);
    p0 = VMACHI51(p0, a0_8, b_6);  p1 = VMACHI51(p1, a1_8, bs_6);
    p0 = VMACLO(p0, a0_7, b_8);  p1 = VMACLO(p1, a1_7, bs_8);
    p0 = VMACLO(p0, a0_8, b_7);  p1 = VMACLO(p1, a1_8, bs_7);
    diff = VSUB(p0, p1);  sum = VADD(p0, p1);
    z15 = VMBLEND(MASK_HI, diff, sum);

    p0 = VZERO; p1 = VZERO;
    p0 = VMACHI51(p0, a0_7, b_8);  p1 = VMACHI51(p1, a1_7, bs_8);
    p0 = VMACHI51(p0, a0_8, b_7);  p1 = VMACHI51(p1, a1_8, bs_7);
    p0 = VMACLO(p0, a0_8, b_8);  p1 = VMACLO(p1, a1_8, bs_8);
    diff = VSUB(p0, p1);  sum = VADD(p0, p1);
    z16 = VMBLEND(MASK_HI, diff, sum);

    p0 = VZERO; p1 = VZERO;
    p0 = VMACHI51(p0, a0_8, b_8);  p1 = VMACHI51(p1, a1_8, bs_8);
    diff = VSUB(p0, p1);  sum = VADD(p0, p1);
    z17 = VMBLEND(MASK_HI, diff, sum);

    z18 = VZERO;

    z1 = VADD(z1, VSRA(z0, FP51_RADIX));  z0 = VAND(z0, FP51_VEC_MASK);
    z2 = VADD(z2, VSRA(z1, FP51_RADIX));  z1 = VAND(z1, FP51_VEC_MASK);
    z3 = VADD(z3, VSRA(z2, FP51_RADIX));  z2 = VAND(z2, FP51_VEC_MASK);
    z4 = VADD(z4, VSRA(z3, FP51_RADIX));  z3 = VAND(z3, FP51_VEC_MASK);
    z5 = VADD(z5, VSRA(z4, FP51_RADIX));  z4 = VAND(z4, FP51_VEC_MASK);
    z6 = VADD(z6, VSRA(z5, FP51_RADIX));  z5 = VAND(z5, FP51_VEC_MASK);
    z7 = VADD(z7, VSRA(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z8 = VADD(z8, VSRA(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z9 = VADD(z9, VSRA(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z10 = VADD(z10, VSRA(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSRA(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSRA(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSRA(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSRA(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSRA(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSRA(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSRA(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSRA(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);

    smask = VSRA(z18, 63);
    z9 = VADD(z9, VAND(VSET1(P51[0]), smask));
    z10 = VADD(z10, VAND(VSET1(P51[1]), smask));
    z11 = VADD(z11, VAND(VSET1(P51[2]), smask));
    z12 = VADD(z12, VAND(VSET1(P51[3]), smask));
    z13 = VADD(z13, VAND(VSET1(P51[4]), smask));
    z14 = VADD(z14, VAND(VSET1(P51[5]), smask));
    z15 = VADD(z15, VAND(VSET1(P51[6]), smask));
    z16 = VADD(z16, VAND(VSET1(P51[7]), smask));
    z17 = VADD(z17, VAND(VSET1(P51[8]), smask));

    u = VAND(z0, FP51_VEC_MASK);
    z2 = VMACLO(z2, u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z3 = VADD(z3, fp8_h);
    z3 = VMACLO(z3, u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z4 = VADD(z4, fp8_h);
    z4 = VMACLO(z4, u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z5 = VADD(z5, fp8_h);
    z5 = VMACLO(z5, u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z6 = VADD(z6, fp8_h);
    z6 = VMACLO(z6, u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z7 = VADD(z7, fp8_h);
    z7 = VMACLO(z7, u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z8 = VADD(z8, fp8_h);
    z8 = VMACLO(z8, u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z9 = VADD(z9, fp8_h);
    z3 = VADD(z3, VSHR(z2, FP51_RADIX));  z2 = VAND(z2, FP51_VEC_MASK);
    z4 = VADD(z4, VSHR(z3, FP51_RADIX));  z3 = VAND(z3, FP51_VEC_MASK);
    z5 = VADD(z5, VSHR(z4, FP51_RADIX));  z4 = VAND(z4, FP51_VEC_MASK);
    z6 = VADD(z6, VSHR(z5, FP51_RADIX));  z5 = VAND(z5, FP51_VEC_MASK);
    z7 = VADD(z7, VSHR(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z8 = VADD(z8, VSHR(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);
    z18 = VAND(z18, FP51_VEC_MASK);

    u = VAND(z1, FP51_VEC_MASK);
    z3 = VMACLO(z3, u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z4 = VADD(z4, fp8_h);
    z4 = VMACLO(z4, u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z5 = VADD(z5, fp8_h);
    z5 = VMACLO(z5, u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z6 = VADD(z6, fp8_h);
    z6 = VMACLO(z6, u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z7 = VADD(z7, fp8_h);
    z7 = VMACLO(z7, u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z8 = VADD(z8, fp8_h);
    z8 = VMACLO(z8, u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z9 = VADD(z9, fp8_h);
    z9 = VMACLO(z9, u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z10 = VADD(z10, fp8_h);
    z4 = VADD(z4, VSHR(z3, FP51_RADIX));  z3 = VAND(z3, FP51_VEC_MASK);
    z5 = VADD(z5, VSHR(z4, FP51_RADIX));  z4 = VAND(z4, FP51_VEC_MASK);
    z6 = VADD(z6, VSHR(z5, FP51_RADIX));  z5 = VAND(z5, FP51_VEC_MASK);
    z7 = VADD(z7, VSHR(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z8 = VADD(z8, VSHR(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);
    z18 = VAND(z18, FP51_VEC_MASK);

    u = VAND(z2, FP51_VEC_MASK);
    z4 = VMACLO(z4, u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z5 = VADD(z5, fp8_h);
    z5 = VMACLO(z5, u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z6 = VADD(z6, fp8_h);
    z6 = VMACLO(z6, u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z7 = VADD(z7, fp8_h);
    z7 = VMACLO(z7, u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z8 = VADD(z8, fp8_h);
    z8 = VMACLO(z8, u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z9 = VADD(z9, fp8_h);
    z9 = VMACLO(z9, u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z10 = VADD(z10, fp8_h);
    z10 = VMACLO(z10, u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z11 = VADD(z11, fp8_h);
    z5 = VADD(z5, VSHR(z4, FP51_RADIX));  z4 = VAND(z4, FP51_VEC_MASK);
    z6 = VADD(z6, VSHR(z5, FP51_RADIX));  z5 = VAND(z5, FP51_VEC_MASK);
    z7 = VADD(z7, VSHR(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z8 = VADD(z8, VSHR(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);
    z18 = VAND(z18, FP51_VEC_MASK);

    u = VAND(z3, FP51_VEC_MASK);
    z5 = VMACLO(z5, u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z6 = VADD(z6, fp8_h);
    z6 = VMACLO(z6, u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z7 = VADD(z7, fp8_h);
    z7 = VMACLO(z7, u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z8 = VADD(z8, fp8_h);
    z8 = VMACLO(z8, u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z9 = VADD(z9, fp8_h);
    z9 = VMACLO(z9, u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z10 = VADD(z10, fp8_h);
    z10 = VMACLO(z10, u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z11 = VADD(z11, fp8_h);
    z11 = VMACLO(z11, u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z12 = VADD(z12, fp8_h);
    z6 = VADD(z6, VSHR(z5, FP51_RADIX));  z5 = VAND(z5, FP51_VEC_MASK);
    z7 = VADD(z7, VSHR(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z8 = VADD(z8, VSHR(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);
    z18 = VAND(z18, FP51_VEC_MASK);

    u = VAND(z4, FP51_VEC_MASK);
    z6 = VMACLO(z6, u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z7 = VADD(z7, fp8_h);
    z7 = VMACLO(z7, u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z8 = VADD(z8, fp8_h);
    z8 = VMACLO(z8, u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z9 = VADD(z9, fp8_h);
    z9 = VMACLO(z9, u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z10 = VADD(z10, fp8_h);
    z10 = VMACLO(z10, u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z11 = VADD(z11, fp8_h);
    z11 = VMACLO(z11, u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z12 = VADD(z12, fp8_h);
    z12 = VMACLO(z12, u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z13 = VADD(z13, fp8_h);
    z7 = VADD(z7, VSHR(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z8 = VADD(z8, VSHR(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);
    z18 = VAND(z18, FP51_VEC_MASK);

    u = VAND(z5, FP51_VEC_MASK);
    z7 = VMACLO(z7, u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z8 = VADD(z8, fp8_h);
    z8 = VMACLO(z8, u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z9 = VADD(z9, fp8_h);
    z9 = VMACLO(z9, u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z10 = VADD(z10, fp8_h);
    z10 = VMACLO(z10, u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z11 = VADD(z11, fp8_h);
    z11 = VMACLO(z11, u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z12 = VADD(z12, fp8_h);
    z12 = VMACLO(z12, u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z13 = VADD(z13, fp8_h);
    z13 = VMACLO(z13, u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z14 = VADD(z14, fp8_h);
    z8 = VADD(z8, VSHR(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);
    z18 = VAND(z18, FP51_VEC_MASK);

    u = VAND(z6, FP51_VEC_MASK);
    z8 = VMACLO(z8, u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z9 = VADD(z9, fp8_h);
    z9 = VMACLO(z9, u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z10 = VADD(z10, fp8_h);
    z10 = VMACLO(z10, u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z11 = VADD(z11, fp8_h);
    z11 = VMACLO(z11, u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z12 = VADD(z12, fp8_h);
    z12 = VMACLO(z12, u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z13 = VADD(z13, fp8_h);
    z13 = VMACLO(z13, u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z14 = VADD(z14, fp8_h);
    z14 = VMACLO(z14, u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z15 = VADD(z15, fp8_h);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);
    z18 = VAND(z18, FP51_VEC_MASK);

    u = VAND(z7, FP51_VEC_MASK);
    z9 = VMACLO(z9, u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z10 = VADD(z10, fp8_h);
    z10 = VMACLO(z10, u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z11 = VADD(z11, fp8_h);
    z11 = VMACLO(z11, u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z12 = VADD(z12, fp8_h);
    z12 = VMACLO(z12, u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z13 = VADD(z13, fp8_h);
    z13 = VMACLO(z13, u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z14 = VADD(z14, fp8_h);
    z14 = VMACLO(z14, u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z15 = VADD(z15, fp8_h);
    z15 = VMACLO(z15, u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z16 = VADD(z16, fp8_h);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);
    z18 = VAND(z18, FP51_VEC_MASK);

    u = VAND(z8, FP51_VEC_MASK);
    z10 = VMACLO(z10, u, pc0);  fp8_h = VMACHI51(VZERO, u, pc0);  z11 = VADD(z11, fp8_h);
    z11 = VMACLO(z11, u, pc1);  fp8_h = VMACHI51(VZERO, u, pc1);  z12 = VADD(z12, fp8_h);
    z12 = VMACLO(z12, u, pc2);  fp8_h = VMACHI51(VZERO, u, pc2);  z13 = VADD(z13, fp8_h);
    z13 = VMACLO(z13, u, pc3);  fp8_h = VMACHI51(VZERO, u, pc3);  z14 = VADD(z14, fp8_h);
    z14 = VMACLO(z14, u, pc4);  fp8_h = VMACHI51(VZERO, u, pc4);  z15 = VADD(z15, fp8_h);
    z15 = VMACLO(z15, u, pc5);  fp8_h = VMACHI51(VZERO, u, pc5);  z16 = VADD(z16, fp8_h);
    z16 = VMACLO(z16, u, pc6);  fp8_h = VMACHI51(VZERO, u, pc6);  z17 = VADD(z17, fp8_h);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);
    z18 = VAND(z18, FP51_VEC_MASK);

    r->limb[0] = z9;   r->limb[1] = z10;  r->limb[2] = z11;
    r->limb[3] = z12;  r->limb[4] = z13;  r->limb[5] = z14;
    r->limb[6] = z15;  r->limb[7] = z16;  r->limb[8] = z17;
}

void fp2_51_sqr4x2x1(fp8_51 *r, const fp8_51 *a) {
    fp8_51 re_both, im_both, sum_mix, diff_mix, product, product_double;

    // INPUT  a  : im | re | im | re | im | re | im | re
    // OUTPUT r  : 2*re*im | re^2-im^2 | ... with re in even lanes and im in odd lanes
    fp8_broadcast_low_half_4x2x1w(&re_both, a);  // re | re
    fp8_broadcast_high_half_4x2x1w(&im_both, a); // im | im
    fp8_51_add_raw(&sum_mix, &re_both, &im_both); // re+im | re+im [16p], inputs [8p]
    fp8_51_sub_add8p(&diff_mix, &re_both, &im_both);    // re-im | re-im [16p], inputs [8p]

    for (int i = 0; i < FP51_LIMBS; i++) {
        sum_mix.limb[i] = VMBLEND(MASK_HI, sum_mix.limb[i], re_both.limb[i]); // re | re+im
        diff_mix.limb[i] = VMBLEND(MASK_HI, diff_mix.limb[i], im_both.limb[i]); // im | re-im
    }

    fp8_51_mul(&product, &sum_mix, &diff_mix); // re*im | (re+im)(re-im) [2p], REDC reset
    fp8_51_add_raw(&product_double, &product, &product); // 2*re*im | 2*(re^2-im^2) [4p]
    fp8_51_cond_sub2p(&product_double, &product_double);      // product_double [2p]

    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = VMBLEND(MASK_HI, product.limb[i], product_double.limb[i]);
    }
}

// 2x4x1 way fp2 add/sub/mul/sqr
// Layout per limb: lane0=re0, lane2=im0, lane4=re1, lane6=im1; odd lanes are zero.
#define FP2_2X4X1W_IM_MASK 0x44

// a = a3 | a2 | a1 | a0 -> a0 | a2 | a2 | a0
static void fp8_perm0220(fp8_51 *r, const fp8_51 *a)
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
static void fp8_permz3z2(fp8_51 *r ,const fp8_51 *a)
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
static void fp8_permz1z0(fp8_51 *r ,const fp8_51 *a)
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

static void
fp8_finish_complex_mul_2x4x1w(fp8_51 *r, const fp8_51 *real_terms, const fp8_51 *imag_terms)
{
    fp8_51 diff, sum;

    fp8_51_sub_add2p(&diff, real_terms, imag_terms);    // diff = rr - ii [4p], inputs [2p]
    fp8_51_cond_sub2p(&diff, &diff);                   // diff [2p]
    fp8_51_add_raw(&sum, real_terms, imag_terms); // sum = ri + ir [4p], inputs [2p]
    fp8_51_cond_sub2p(&sum, &sum);                     // sum [2p]

    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = _mm512_mask_blend_epi64(FP2_2X4X1W_IM_MASK,
                                             diff.limb[i],
                                             sum.limb[i]);
    }
}

static void
fp8_finish_complex_sqr_2x4x1w(fp8_51 *r, const fp8_51 *square_terms, const fp8_51 *cross_terms)
{
    fp8_51 diff, dbl;

    fp8_51_sub_add2p(&diff, square_terms, cross_terms);     // diff = rr - yy [4p], inputs [2p]
    fp8_51_cond_sub2p(&diff, &diff);                       // diff [2p]
    fp8_51_add_raw(&dbl, square_terms, square_terms); // dbl = 2xy [4p], inputs [2p]
    fp8_51_cond_sub2p(&dbl, &dbl);                         // dbl [2p]

    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = _mm512_mask_blend_epi64(FP2_2X4X1W_IM_MASK,
                                             diff.limb[i],
                                             dbl.limb[i]);
    }
}

void
fp2_51_add2x4x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    /* Active 2x4x1 lanes are independent field elements, so fp2 add is packed fp add. */
    fp8_51_add_raw(r, a, b);
    fp8_51_cond_sub2p(r, r);
}

void
fp2_51_sub2x4x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    if (r == b) {
        fp8_51 b_copy = *b;
        fp8_51_sub_add2p(r, a, &b_copy);
        fp8_51_cond_sub2p(r, r);
        return;
    }

    fp8_51_sub_add2p(r, a, b);
    fp8_51_cond_sub2p(r, r);
}

void
fp2_51_add2x4x1_raw(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    /* Active 2x4x1 lanes are independent field elements, so fp2 add is packed fp add. */
    fp8_51_add_raw(r, a, b);
}

void
fp2_51_sub2x4x1_add2p(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    fp8_51_sub_add2p(r, a, b);
}

void
fp2_51_sub2x4x1_add4p(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    fp8_51_sub_add4p(r, a, b);
}

// Inputs are lane-packed as lane0=re0, lane2=im0, lane4=re1, lane6=im1.
void
fp2_51_mul2x4x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    fp8_51 products, real_terms, imag_terms;

    fp8_broadcast_low_half_4x2x1w(&products, a);
    fp8_perm0220(&imag_terms, b);
    fp8_51_mul(&products, &products, &imag_terms);
    fp8_permz1z0(&real_terms, &products);
    fp8_permz3z2(&imag_terms, &products);
    fp8_finish_complex_mul_2x4x1w(r, &real_terms, &imag_terms);
}

void
fp2_51_sqr2x4x1(fp8_51 *r, const fp8_51 *a)
{
    fp8_51 products, square_terms, cross_terms;

    fp8_broadcast_low_half_4x2x1w(&products, a);
    fp8_perm0220(&cross_terms, a);
    fp8_51_mul(&products, &products, &cross_terms);
    fp8_permz1z0(&square_terms, &products);
    fp8_permz3z2(&cross_terms, &products);
    fp8_finish_complex_sqr_2x4x1w(r, &square_terms, &cross_terms);
}

#undef FP2_2X4X1W_IM_MASK

// 2x2x2 way fp2 mul/sqr
// helper functions for 2x2x2 way fp2 mul/sqr
// a = a3 | a2 | a1 | a0 -> a1 | a0 | a1 | a0
static void fp4_repeat_low_pair_2x2x2w(fp4_51 *r, const fp4_51 *a)
{   //_MM_SHUFFLE(1, 0, 1, 0)
    r->zmm[0] = _mm512_permutex_epi64(a->zmm[0],0x44 );
    r->zmm[1] = _mm512_permutex_epi64(a->zmm[1],0x44 );
    r->zmm[2] = _mm512_permutex_epi64(a->zmm[2],0x44 );
    r->zmm[3] = _mm512_permutex_epi64(a->zmm[3],0x44 );
    r->zmm[4] = _mm512_permutex_epi64(a->zmm[4],0x44 );
}
// a = a3 | a2 | a1 | a0 -> a3 | a2 | a3 | a2
static void fp4_repeat_high_pair_2x2x2w(fp4_51 *r, const fp4_51 *a)
{   //_MM_SHUFFLE(3, 2, 3, 2)
    r->zmm[0] = _mm512_permutex_epi64(a->zmm[0],0xEE );
    r->zmm[1] = _mm512_permutex_epi64(a->zmm[1],0xEE );
    r->zmm[2] = _mm512_permutex_epi64(a->zmm[2],0xEE );
    r->zmm[3] = _mm512_permutex_epi64(a->zmm[3],0xEE );
    r->zmm[4] = _mm512_permutex_epi64(a->zmm[4],0xEE );
}

// a = a3 | a2 | a1 | a0 -> a1 | a0 | a3 | a2
static void fp4_swap_pairs_2x2x2w(fp4_51 *r, const fp4_51 *a)
{   //_MM_SHUFFLE(1, 0, 3, 2)
    r->zmm[0] = _mm512_permutex_epi64(a->zmm[0],0x4E );
    r->zmm[1] = _mm512_permutex_epi64(a->zmm[1],0x4E );
    r->zmm[2] = _mm512_permutex_epi64(a->zmm[2],0x4E );
    r->zmm[3] = _mm512_permutex_epi64(a->zmm[3],0x4E );
    r->zmm[4] = _mm512_permutex_epi64(a->zmm[4],0x4E );
}
// a = a3 | a2 | a1 | a0 -> 0 | 0 | a3 | a2
static void fp4_move_high_pair_to_low_2x2x2w(fp4_51 *r ,const fp4_51 *a)
{
    r->zmm[0] = _mm512_maskz_permutex_epi64(0x33, a->zmm[0] ,0xEE);
    r->zmm[1] = _mm512_maskz_permutex_epi64(0x33, a->zmm[1] ,0xEE);
    r->zmm[2] = _mm512_maskz_permutex_epi64(0x33, a->zmm[2] ,0xEE);
    r->zmm[3] = _mm512_maskz_permutex_epi64(0x33, a->zmm[3] ,0xEE);
    r->zmm[4] = _mm512_maskz_permutex_epi64(0x33, a->zmm[4] ,0xEE);
}
// Assume inputs a and b are in the format of <a1 | a0> and <b1 | b0>.
void fp2_51_mul2x2x2(fp4_51 *r, const fp4_51 *a, const fp4_51 *b){
    fp4_51 t1, t2, t3;
    __m512i tt1[19], tt2[19];
    const __mmask8 M_SUM = 0xCC; // lanes 2,3,6,7 -> fp2 imaginary elements 1 and 3

    fp4_repeat_low_pair_2x2x2w(&t1, a);   // t1 = a0 | a0, inputs [4p]
    fp4_repeat_high_pair_2x2x2w(&t2, a);  // t2 = a1 | a1, inputs [4p]
    fp4_swap_pairs_2x2x2w(&t3, b);        // t3 = b0 | b1, inputs [4p]
    fp4_51_product(tt1, &t1, b);     // tt1 = a0*b1 | a0*b0
    fp4_51_product(tt2, &t2, &t3);   // tt2 = a1*b0 | a1*b1

    // tt1 = a0b1 + a1b0 | a0b0 - a1b1, product-domain [4p] expression.
    for (int i = 0; i < 19; i++) {
        __m512i r0 = VSUB(tt1[i], tt2[i]);
        __m512i r1 = VADD(tt1[i], tt2[i]);
        tt1[i] = VMBLEND(M_SUM, r0, r1);
    }
    fp8_51_prod_norm(tt1);
    fp4_51_rdc(r, tt1); // r = r1 | r0 in the lazy REDC range below 2p
}

void fp2_51_sqr2x2x2(fp4_51 *r, const fp4_51 *a){
    fp4_51 t0, t1, t2;

    fp4_repeat_low_pair_2x2x2w(&t1, a);   // t1 = a0 | a0, inputs [4p]
    fp4_swap_pairs_2x2x2w(&t2, a);        // t2 = a0 | a1, inputs [4p]
    t0 = t1;
    fp4_51_add_raw(&t1, &t0, &t2);           // t1 = 2a0 | a0+a1 [8p], fp4 REDC input
    fp4_move_high_pair_to_low_2x2x2w(&t2, a); // t2 = 0 | a1, inputs [4p]
    fp4_sub_add4p_local(&t2, a, &t2);     // t2 = a1 | a0-a1 [4p], fp4 REDC input
    fp4_51_mul(r, &t1, &t2);            // r = 2a0*a1 | (a0+a1)(a0-a1) in the lazy REDC range below 2p
}
