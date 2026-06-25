#include "fp.h"
#include "fp2.h" 
#include "fp431_vec.h"
#include <immintrin.h>
#include <stdint.h>
#include <string.h>

// 8x1x1 way fp2 add/sub/mul/sqr
static inline void
fp52_carry_propagate_52(fp52_t a)
{
    for (int i = 0; i < FP52_LIMBS - 1; i++) {
        uint64_t carry = a[i] >> FP52_RADIX;
        a[i] &= FP52_MASK;
        a[i + 1] += carry;
    }
}

static inline int
fp52_ge_mod_p_52(const fp52_t a)
{
    for (int i = FP52_LIMBS - 1; i >= 0; i--) {
        if (a[i] > P52[i]) {
            return 1;
        }
        if (a[i] < P52[i]) {
            return 0;
        }
    }
    return 1;
}

static inline void
fp52_sub_mod_p_once_52(fp52_t a)
{
    uint64_t borrow = 0;

    for (int i = 0; i < FP52_LIMBS; i++) {
        uint64_t bi = P52[i] + borrow;
        if (a[i] >= bi) {
            a[i] -= bi;
            borrow = 0;
        } else {
            a[i] = (a[i] + (1ULL << FP52_RADIX)) - bi;
            borrow = 1;
        }
    }
}

static inline void
fp52_canonical_modp_52(fp52_t a)
{
    for (int i = 0; i < 24; i++) {
        fp52_carry_propagate_52(a);
        if (!fp52_ge_mod_p_52(a)) {
            break;
        }
        fp52_sub_mod_p_once_52(a);
    }

    fp52_carry_propagate_52(a);
    a[FP52_LIMBS - 1] &= FP52_MASK;
}

static inline void
fp8_canonical_modp_52(fp8_52 *r, const fp8_52 *a)
{
    fp52_t lanes[8];

    fp8_unpack_8elements(lanes, a);
    for (int i = 0; i < 8; i++) {
        fp52_canonical_modp_52(lanes[i]);
    }
    fp8_pack_8elements(r, lanes);
}

static inline void
fp8_reduce_upto_4p_to_p(fp8_52 *r, const fp8_52 *a)
{
    fp8_canonical_modp_52(r, a);
}

void fp2_add_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b) {
    fp8_add_raw_carry(&r->re, &a->re, &b->re);
    fp8_add_raw_carry(&r->im, &a->im, &b->im);
    fp8_cond_sub_2p(&r->re, &r->re);
    fp8_cond_sub_2p(&r->im, &r->im);
}
void fp2_sub_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b) {
    fp8_sub_add2p(&r->re, &a->re, &b->re);
    fp8_sub_add2p(&r->im, &a->im, &b->im);
    fp8_cond_sub_2p(&r->re, &r->re);
    fp8_cond_sub_2p(&r->im, &r->im);
}
void fp2_add_8x1x1w_raw(vfp2_t *r, const vfp2_t *a, const vfp2_t *b) {
    fp8_add_raw_carry(&r->re, &a->re, &b->re);
    fp8_add_raw_carry(&r->im, &a->im, &b->im);
}
void fp2_sub_8x1x1w_add2p(vfp2_t *r, const vfp2_t *a, const vfp2_t *b) {
    fp8_sub_add2p(&r->re, &a->re, &b->re);
    fp8_sub_add2p(&r->im, &a->im, &b->im);
}
void fp2_sub_8x1x1w_add4p(vfp2_t *r, const vfp2_t *a, const vfp2_t *b) {
    fp8_sub_add4p(&r->re, &a->re, &b->re);
    fp8_sub_add4p(&r->im, &a->im, &b->im);
}
// zmm spill
void fp2_mul_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b) {
    fp8_52 t0, t1, t2;
    fp8_52 a_re_copy, a_im_copy;
    fp8_52 b_re_copy, b_im_copy;
    const fp8_52 *a_re = &a->re;
    const fp8_52 *a_im = &a->im;
    const fp8_52 *b_re = &b->re;
    const fp8_52 *b_im = &b->im;

    if (r == a) {
        a_re_copy = a->re;
        a_im_copy = a->im;
        a_re = &a_re_copy;
        a_im = &a_im_copy;
    }
    if (r == b) {
        b_re_copy = b->re;
        b_im_copy = b->im;
        b_re = &b_re_copy;
        b_im = &b_im_copy;
    }

    /* t0 = (a0 + a1)(b0 + b1), t1 = a0*b0, t2 = a1*b1. */
    fp8_add_raw_carry(&t0, a_re, a_im);  // t0 = a0 + a1 [16p], inputs [8p]
    fp8_add_raw_carry(&t1, b_re, b_im);  // t1 = b0 + b1 [16p], inputs [8p]
    fp8_montgomery_mul(&t0, &t0, &t1);   // t0 = (a0 + a1)(b0 + b1) [2p]
    fp8_montgomery_mul(&t1, a_re, b_re); // t1 = a0*b0 [2p]
    fp8_montgomery_mul(&t2, a_im, b_im); // t2 = a1*b1 [2p]

    /* r = (t1 - t2) + ((t0 - t1) - t2)i. */
    fp8_sub_add2p(&r->re, &t1, &t2);     // r0 = t1 - t2 [4p]
    fp8_cond_sub_2p(&r->re, &r->re);     // r0 [2p]
    fp8_sub_add2p(&t0, &t0, &t1);        // t0 = t0 - t1 [4p]
    fp8_sub_add2p(&r->im, &t0, &t2);     // r1 = t0 - t1 - t2 [6p]
    fp8_cond_sub_4p(&r->im, &r->im);     // r1 [4p]
    fp8_cond_sub_2p(&r->im, &r->im);     // r1 [2p]
}

void fp2_mul_8x1x1w_2rdc(vfp2_t *r, const vfp2_t *a, const vfp2_t *b) {
    fp8_52 t0, t1;
    __m512i z0[19], z1[19], z2[19];

    /*
     * Product-domain Karatsuba for 8 independent Fp2 values.
     * Inputs match fp2_mul_8x1x1w: a0,a1,b0,b1 may be lazy below 8p.
     */
    fp8_add_raw_carry(&t0, &a->re, &a->im);  // t0 = a0 + a1 [16p], inputs [8p]
    fp8_add_raw_carry(&t1, &b->re, &b->im);  // t1 = b0 + b1 [16p], inputs [8p]
    fp8_mul_product(z0, &t0, &t1);           // z0 = (a0 + a1)(b0 + b1)
    fp8_mul_product(z1, &a->re, &b->re);     // z1 = a0*b0
    fp8_mul_product(z2, &a->im, &b->im);     // z2 = a1*b1

    /*
     * z0 = imag product = (a0+a1)(b0+b1) - a0b0 - a1b1.
     * z1 = real product = a0b0 - a1b1.
     * fp8_rdc_signed accepts signed product-domain differences and normalizes
     * them modulo pR before the Montgomery fold.
     */
    for (int i = 0; i < 19; i++) {
        z0[i] = VSUB(VSUB(z0[i], z1[i]), z2[i]);
        z1[i] = VSUB(z1[i], z2[i]);
    }

    fp8_rdc_signed(&r->re, z1); // r0 = a0*b0 - a1*b1 [2p]

    fp8_rdc_signed(&r->im, z0); // r1 = a0*b1 + a1*b0 [2p]
}

void fp2_sqr_8x1x1w(vfp2_t *r, const vfp2_t *a) {
    fp8_52 t0, t1;
    fp8_52 a_re_copy, a_im_copy;
    const fp8_52 *a_re = &a->re;
    const fp8_52 *a_im = &a->im;

    if (r == a) {
        a_re_copy = a->re;
        a_im_copy = a->im;
        a_re = &a_re_copy;
        a_im = &a_im_copy;
    }

    /* r = (a0 + a1)(a0 - a1) + 2*a0*a1*i. */
    fp8_add_raw_carry(&t0, a_re, a_im);        // t0 = a0 + a1 [16p], inputs [8p]
    fp8_sub_add8p(&t1, a_re, a_im);            // t1 = a0 - a1 [16p], inputs [8p]
    fp8_montgomery_mul(&r->im, a_re, a_im);    // r1 = a0*a1 [2p]
    fp8_add_raw_carry(&r->im, &r->im, &r->im); // r1 = 2*a0*a1 [4p]
    fp8_cond_sub_2p(&r->im, &r->im);           // r1 [2p]
    fp8_montgomery_mul(&r->re, &t0, &t1);      // r0 = (a0 + a1)(a0 - a1) [2p]
}
//4x1x2 way fp2 add/sub/mul/sqr
static void
fp4_sub_add2p_local(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
    fp4_52 b_copy;
    fp4_52 two_p, t;
    const fp4_52 *b_ptr = b;

    if (r == b) {
        b_copy = *b;
        b_ptr = &b_copy;
    }

    fp4_load_scalar(&two_p, P52_X2);
    fp4_add_raw(&t, a, &two_p);
    (void)fp4_sub_raw(r, &t, b_ptr);
}

static void
fp4_sub_add4p_local(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
    fp4_52 a_copy, b_copy;
    __mmask8 borrow_pair;

    if (r == a || r == b) {
        a_copy = *a;
        b_copy = *b;
        borrow_pair = fp4_sub_raw(r, &a_copy, &b_copy);
    } else {
        borrow_pair = fp4_sub_raw(r, a, b);
    }
    for (int i = 0; i < 4; i++) {
        fp4_cond_add_p(r, borrow_pair);
    }
}

static void
fp4_cond_sub_4p_local(fp4_52 *r, const fp4_52 *a)
{
    fp4_52 four_p, diff;
    __mmask8 borrow_pair, sub_mask;

    fp4_load_scalar(&four_p, P52_X4);
    borrow_pair = fp4_sub_raw(&diff, a, &four_p);
    sub_mask = (uint8_t)(~borrow_pair);
    for (int i = 0; i < 5; i++) {
        r->zmm[i] = VMBLEND(sub_mask, a->zmm[i], diff.zmm[i]);
    }
    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
}

// 4x2x1 way fp2 add/sub/mul/sqr
// |a1|a0|b1|b0|...| 4 elements packed in 2 lanes using fp8_52
#define VZSHUF(X, Y, Z)       _mm512_maskz_shuffle_epi32(X, Y, Z)
#define VSHUF32(X, IMM)       _mm512_shuffle_epi32((X), (IMM))
// a1|a0 -> a0|a1
static void fp8_swap_pair_halves_4x2x1w(fp8_52 *r, const fp8_52 *a)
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
static void fp8_broadcast_low_half_4x2x1w(fp8_52 *r, const fp8_52 *a)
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
static void fp8_broadcast_high_half_4x2x1w(fp8_52 *r, const fp8_52 *a)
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

// mixed integer addition and subtration r = <a1+b1 | a0-b0>
static void fp8_mixaddsub_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    fp8_52 sum, diff;

    fp8_add_raw_carry(&sum, a, b);    // sum = a + b [4p], inputs [2p]
    fp8_cond_sub_2p(&sum, &sum);      // sum [2p]
    fp8_sub_add2p(&diff, a, b);       // diff = a - b [4p], inputs [2p]
    fp8_cond_sub_2p(&diff, &diff);    // diff [2p]

    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = VMBLEND(MASK_HI, diff.limb[i], sum.limb[i]);
    }
}
void
fp2_add_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    fp8_add_raw_carry(r, a, b);
    fp8_cond_sub_2p(r, r);
}

void
fp2_sub_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    if (r == b) {
        fp8_52 b_copy = *b;
        fp8_sub_add2p(r, a, &b_copy);
        fp8_cond_sub_2p(r, r);
        return;
    }

    fp8_sub_add2p(r, a, b);
    fp8_cond_sub_2p(r, r);
}

void
fp2_add_4x2x1w_raw(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    fp8_add_raw_carry(r, a, b);
}

void
fp2_sub_4x2x1w_add2p(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    fp8_sub_add2p(r, a, b);
}

void
fp2_sub_4x2x1w_add4p(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    fp8_sub_add4p(r, a, b);
}

// a = a1|a0|a3|a2....., b = b1|b0|....
void fp2_mul_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b) {
    fp8_52 a0_both, a1_both, b_swapped;
    fp8_broadcast_low_half_4x2x1w(&a0_both, a);  // a0|a0, inputs [8p]
    fp8_broadcast_high_half_4x2x1w(&a1_both, a); // a1|a1, inputs [8p]
    fp8_swap_pair_halves_4x2x1w(&b_swapped, b);  // b0|b1, inputs [8p]
    fp8_montgomery_mul(&a0_both, &a0_both, b);          // a0*b1|a0*b0
    fp8_montgomery_mul(&a1_both, &a1_both, &b_swapped); // a1*b0|a1*b1
    fp8_mixaddsub_4x2x1w(r, &a0_both, &a1_both);        // r = a0*b1 + a1*b0 | a0*b0 - a1*b1
}

void fp2_mul_4x2x1w_1rdc(fp8_52 *r, const fp8_52 *a, const fp8_52 *b) {
    fp8_52 a0_both, a1_both, b_swapped;
    __m512i z0[19], z1[19];

    fp8_broadcast_low_half_4x2x1w(&a0_both, a);  // a0|a0, inputs [8p]
    fp8_broadcast_high_half_4x2x1w(&a1_both, a); // a1|a1, inputs [8p]
    fp8_swap_pair_halves_4x2x1w(&b_swapped, b);  // b0|b1, inputs [8p]

    fp8_mul_product(z0, &a0_both, b);          // z0 = a0*b1 | a0*b0
    fp8_mul_product(z1, &a1_both, &b_swapped); // z1 = a1*b0 | a1*b1

    for (int i = 0; i < 19; i++) {
        const __m512i diff = VSUB(z0[i], z1[i]);
        const __m512i sum = VADD(z0[i], z1[i]);

        z0[i] = VMBLEND(MASK_HI, diff, sum);
    }

    fp8_rdc_signed(r, z0);
}

void fp2_mul_4x2x1w_1rdc_fused(fp8_52 *r, const fp8_52 *a, const fp8_52 *b) {
    fp8_52 a0_both, a1_both, b_swapped;
    __m512i p0, p1, u, fp8_h, smask;
    __m512i z0, z1, z2, z3, z4, z5, z6, z7, z8, z9;
    __m512i z10, z11, z12, z13, z14, z15, z16, z17, z18;
    const __m512i pc0 = VSET1(P52[2] + 1);
    const __m512i pc1 = VSET1(P52[3]);
    const __m512i pc2 = VSET1(P52[4]);
    const __m512i pc3 = VSET1(P52[5]);
    const __m512i pc4 = VSET1(P52[6]);
    const __m512i pc5 = VSET1(P52[7]);
    const __m512i pc6 = VSET1(P52[8]);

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

#define ACC_LO(I, J) do { \
    p0 = VMACLO(p0, a0_##I, b_##J); \
    p1 = VMACLO(p1, a1_##I, bs_##J); \
} while (0)
#define ACC_HI(I, J) do { \
    p0 = VMACHI(p0, a0_##I, b_##J); \
    p1 = VMACHI(p1, a1_##I, bs_##J); \
} while (0)
#define MIX_LIMB(Z) do { \
    const __m512i diff = VSUB(p0, p1); \
    const __m512i sum = VADD(p0, p1); \
    Z = VMBLEND(MASK_HI, diff, sum); \
} while (0)
#define RESET_PRODUCT() do { p0 = VZERO; p1 = VZERO; } while (0)

    RESET_PRODUCT(); ACC_LO(0, 0); MIX_LIMB(z0);
    RESET_PRODUCT(); ACC_HI(0, 0); ACC_LO(0, 1); ACC_LO(1, 0); MIX_LIMB(z1);
    RESET_PRODUCT(); ACC_HI(0, 1); ACC_HI(1, 0); ACC_LO(0, 2); ACC_LO(1, 1); ACC_LO(2, 0); MIX_LIMB(z2);
    RESET_PRODUCT(); ACC_HI(0, 2); ACC_HI(1, 1); ACC_HI(2, 0); ACC_LO(0, 3); ACC_LO(1, 2); ACC_LO(2, 1); ACC_LO(3, 0); MIX_LIMB(z3);
    RESET_PRODUCT(); ACC_HI(0, 3); ACC_HI(1, 2); ACC_HI(2, 1); ACC_HI(3, 0); ACC_LO(0, 4); ACC_LO(1, 3); ACC_LO(2, 2); ACC_LO(3, 1); ACC_LO(4, 0); MIX_LIMB(z4);
    RESET_PRODUCT(); ACC_HI(0, 4); ACC_HI(1, 3); ACC_HI(2, 2); ACC_HI(3, 1); ACC_HI(4, 0); ACC_LO(0, 5); ACC_LO(1, 4); ACC_LO(2, 3); ACC_LO(3, 2); ACC_LO(4, 1); ACC_LO(5, 0); MIX_LIMB(z5);
    RESET_PRODUCT(); ACC_HI(0, 5); ACC_HI(1, 4); ACC_HI(2, 3); ACC_HI(3, 2); ACC_HI(4, 1); ACC_HI(5, 0); ACC_LO(0, 6); ACC_LO(1, 5); ACC_LO(2, 4); ACC_LO(3, 3); ACC_LO(4, 2); ACC_LO(5, 1); ACC_LO(6, 0); MIX_LIMB(z6);
    RESET_PRODUCT(); ACC_HI(0, 6); ACC_HI(1, 5); ACC_HI(2, 4); ACC_HI(3, 3); ACC_HI(4, 2); ACC_HI(5, 1); ACC_HI(6, 0); ACC_LO(0, 7); ACC_LO(1, 6); ACC_LO(2, 5); ACC_LO(3, 4); ACC_LO(4, 3); ACC_LO(5, 2); ACC_LO(6, 1); ACC_LO(7, 0); MIX_LIMB(z7);
    RESET_PRODUCT(); ACC_HI(0, 7); ACC_HI(1, 6); ACC_HI(2, 5); ACC_HI(3, 4); ACC_HI(4, 3); ACC_HI(5, 2); ACC_HI(6, 1); ACC_HI(7, 0); ACC_LO(0, 8); ACC_LO(1, 7); ACC_LO(2, 6); ACC_LO(3, 5); ACC_LO(4, 4); ACC_LO(5, 3); ACC_LO(6, 2); ACC_LO(7, 1); ACC_LO(8, 0); MIX_LIMB(z8);
    RESET_PRODUCT(); ACC_HI(0, 8); ACC_HI(1, 7); ACC_HI(2, 6); ACC_HI(3, 5); ACC_HI(4, 4); ACC_HI(5, 3); ACC_HI(6, 2); ACC_HI(7, 1); ACC_HI(8, 0); ACC_LO(1, 8); ACC_LO(2, 7); ACC_LO(3, 6); ACC_LO(4, 5); ACC_LO(5, 4); ACC_LO(6, 3); ACC_LO(7, 2); ACC_LO(8, 1); MIX_LIMB(z9);
    RESET_PRODUCT(); ACC_HI(1, 8); ACC_HI(2, 7); ACC_HI(3, 6); ACC_HI(4, 5); ACC_HI(5, 4); ACC_HI(6, 3); ACC_HI(7, 2); ACC_HI(8, 1); ACC_LO(2, 8); ACC_LO(3, 7); ACC_LO(4, 6); ACC_LO(5, 5); ACC_LO(6, 4); ACC_LO(7, 3); ACC_LO(8, 2); MIX_LIMB(z10);
    RESET_PRODUCT(); ACC_HI(2, 8); ACC_HI(3, 7); ACC_HI(4, 6); ACC_HI(5, 5); ACC_HI(6, 4); ACC_HI(7, 3); ACC_HI(8, 2); ACC_LO(3, 8); ACC_LO(4, 7); ACC_LO(5, 6); ACC_LO(6, 5); ACC_LO(7, 4); ACC_LO(8, 3); MIX_LIMB(z11);
    RESET_PRODUCT(); ACC_HI(3, 8); ACC_HI(4, 7); ACC_HI(5, 6); ACC_HI(6, 5); ACC_HI(7, 4); ACC_HI(8, 3); ACC_LO(4, 8); ACC_LO(5, 7); ACC_LO(6, 6); ACC_LO(7, 5); ACC_LO(8, 4); MIX_LIMB(z12);
    RESET_PRODUCT(); ACC_HI(4, 8); ACC_HI(5, 7); ACC_HI(6, 6); ACC_HI(7, 5); ACC_HI(8, 4); ACC_LO(5, 8); ACC_LO(6, 7); ACC_LO(7, 6); ACC_LO(8, 5); MIX_LIMB(z13);
    RESET_PRODUCT(); ACC_HI(5, 8); ACC_HI(6, 7); ACC_HI(7, 6); ACC_HI(8, 5); ACC_LO(6, 8); ACC_LO(7, 7); ACC_LO(8, 6); MIX_LIMB(z14);
    RESET_PRODUCT(); ACC_HI(6, 8); ACC_HI(7, 7); ACC_HI(8, 6); ACC_LO(7, 8); ACC_LO(8, 7); MIX_LIMB(z15);
    RESET_PRODUCT(); ACC_HI(7, 8); ACC_HI(8, 7); ACC_LO(8, 8); MIX_LIMB(z16);
    RESET_PRODUCT(); ACC_HI(8, 8); MIX_LIMB(z17);
    z18 = VZERO;

#undef RESET_PRODUCT
#undef MIX_LIMB
#undef ACC_HI
#undef ACC_LO

#define CARRY_SIGNED(A, B) do { \
    B = VADD(B, VSRA(A, FP52_RADIX)); \
    A = VAND(A, FP52_VEC_MASK); \
} while (0)
#define CARRY_UNSIGNED(A, B) do { \
    B = VADD(B, VSHR(A, FP52_RADIX)); \
    A = VAND(A, FP52_VEC_MASK); \
} while (0)
#define CARRY_UNSIGNED_LAST(A, B) do { \
    B = VADD(B, VSHR(A, FP52_RADIX)); \
    A = VAND(A, FP52_VEC_MASK); \
    B = VAND(B, FP52_VEC_MASK); \
} while (0)
#define CARRY_FROM_17() CARRY_UNSIGNED_LAST(z17, z18)
#define CARRY_FROM_16() CARRY_UNSIGNED(z16, z17); CARRY_FROM_17()
#define CARRY_FROM_15() CARRY_UNSIGNED(z15, z16); CARRY_FROM_16()
#define CARRY_FROM_14() CARRY_UNSIGNED(z14, z15); CARRY_FROM_15()
#define CARRY_FROM_13() CARRY_UNSIGNED(z13, z14); CARRY_FROM_14()
#define CARRY_FROM_12() CARRY_UNSIGNED(z12, z13); CARRY_FROM_13()
#define CARRY_FROM_11() CARRY_UNSIGNED(z11, z12); CARRY_FROM_12()
#define CARRY_FROM_10() CARRY_UNSIGNED(z10, z11); CARRY_FROM_11()
#define CARRY_FROM_9()  CARRY_UNSIGNED(z9, z10); CARRY_FROM_10()
#define CARRY_FROM_8()  CARRY_UNSIGNED(z8, z9); CARRY_FROM_9()
#define CARRY_FROM_7()  CARRY_UNSIGNED(z7, z8); CARRY_FROM_8()
#define CARRY_FROM_6()  CARRY_UNSIGNED(z6, z7); CARRY_FROM_7()
#define CARRY_FROM_5()  CARRY_UNSIGNED(z5, z6); CARRY_FROM_6()
#define CARRY_FROM_4()  CARRY_UNSIGNED(z4, z5); CARRY_FROM_5()
#define CARRY_FROM_3()  CARRY_UNSIGNED(z3, z4); CARRY_FROM_4()
#define CARRY_FROM_2()  CARRY_UNSIGNED(z2, z3); CARRY_FROM_3()
#define REDC_ROW(U, A0, A1, A2, A3, A4, A5, A6, A7) do { \
    A0 = VMACLO(A0, U, pc0);  fp8_h = VMACHI(VZERO, U, pc0);  A1 = VADD(A1, fp8_h); \
    A1 = VMACLO(A1, U, pc1);  fp8_h = VMACHI(VZERO, U, pc1);  A2 = VADD(A2, fp8_h); \
    A2 = VMACLO(A2, U, pc2);  fp8_h = VMACHI(VZERO, U, pc2);  A3 = VADD(A3, fp8_h); \
    A3 = VMACLO(A3, U, pc3);  fp8_h = VMACHI(VZERO, U, pc3);  A4 = VADD(A4, fp8_h); \
    A4 = VMACLO(A4, U, pc4);  fp8_h = VMACHI(VZERO, U, pc4);  A5 = VADD(A5, fp8_h); \
    A5 = VMACLO(A5, U, pc5);  fp8_h = VMACHI(VZERO, U, pc5);  A6 = VADD(A6, fp8_h); \
    A6 = VMACLO(A6, U, pc6);  fp8_h = VMACHI(VZERO, U, pc6);  A7 = VADD(A7, fp8_h); \
} while (0)

    CARRY_SIGNED(z0, z1);    CARRY_SIGNED(z1, z2);    CARRY_SIGNED(z2, z3);
    CARRY_SIGNED(z3, z4);    CARRY_SIGNED(z4, z5);    CARRY_SIGNED(z5, z6);
    CARRY_SIGNED(z6, z7);    CARRY_SIGNED(z7, z8);    CARRY_SIGNED(z8, z9);
    CARRY_SIGNED(z9, z10);   CARRY_SIGNED(z10, z11);  CARRY_SIGNED(z11, z12);
    CARRY_SIGNED(z12, z13);  CARRY_SIGNED(z13, z14);  CARRY_SIGNED(z14, z15);
    CARRY_SIGNED(z15, z16);  CARRY_SIGNED(z16, z17);  CARRY_SIGNED(z17, z18);

    smask = VSRA(z18, 63);
    z9 = VADD(z9, VAND(VSET1(P52[0]), smask));
    z10 = VADD(z10, VAND(VSET1(P52[1]), smask));
    z11 = VADD(z11, VAND(VSET1(P52[2]), smask));
    z12 = VADD(z12, VAND(VSET1(P52[3]), smask));
    z13 = VADD(z13, VAND(VSET1(P52[4]), smask));
    z14 = VADD(z14, VAND(VSET1(P52[5]), smask));
    z15 = VADD(z15, VAND(VSET1(P52[6]), smask));
    z16 = VADD(z16, VAND(VSET1(P52[7]), smask));
    z17 = VADD(z17, VAND(VSET1(P52[8]), smask));

    u = VAND(z0, FP52_VEC_MASK);  REDC_ROW(u, z2, z3, z4, z5, z6, z7, z8, z9);    CARRY_FROM_2();
    u = VAND(z1, FP52_VEC_MASK);  REDC_ROW(u, z3, z4, z5, z6, z7, z8, z9, z10);   CARRY_FROM_3();
    u = VAND(z2, FP52_VEC_MASK);  REDC_ROW(u, z4, z5, z6, z7, z8, z9, z10, z11);  CARRY_FROM_4();
    u = VAND(z3, FP52_VEC_MASK);  REDC_ROW(u, z5, z6, z7, z8, z9, z10, z11, z12); CARRY_FROM_5();
    u = VAND(z4, FP52_VEC_MASK);  REDC_ROW(u, z6, z7, z8, z9, z10, z11, z12, z13); CARRY_FROM_6();
    u = VAND(z5, FP52_VEC_MASK);  REDC_ROW(u, z7, z8, z9, z10, z11, z12, z13, z14); CARRY_FROM_7();
    u = VAND(z6, FP52_VEC_MASK);  REDC_ROW(u, z8, z9, z10, z11, z12, z13, z14, z15); CARRY_FROM_8();
    u = VAND(z7, FP52_VEC_MASK);  REDC_ROW(u, z9, z10, z11, z12, z13, z14, z15, z16); CARRY_FROM_9();
    u = VAND(z8, FP52_VEC_MASK);  REDC_ROW(u, z10, z11, z12, z13, z14, z15, z16, z17); CARRY_FROM_10();

    r->limb[0] = z9;   r->limb[1] = z10;  r->limb[2] = z11;
    r->limb[3] = z12;  r->limb[4] = z13;  r->limb[5] = z14;
    r->limb[6] = z15;  r->limb[7] = z16;  r->limb[8] = z17;

#undef REDC_ROW
#undef CARRY_FROM_2
#undef CARRY_FROM_3
#undef CARRY_FROM_4
#undef CARRY_FROM_5
#undef CARRY_FROM_6
#undef CARRY_FROM_7
#undef CARRY_FROM_8
#undef CARRY_FROM_9
#undef CARRY_FROM_10
#undef CARRY_FROM_11
#undef CARRY_FROM_12
#undef CARRY_FROM_13
#undef CARRY_FROM_14
#undef CARRY_FROM_15
#undef CARRY_FROM_16
#undef CARRY_FROM_17
#undef CARRY_UNSIGNED_LAST
#undef CARRY_UNSIGNED
#undef CARRY_SIGNED
}

void fp2_sqr_4x2x1w(fp8_52 *r, const fp8_52 *a) {
    fp8_52 re_both, im_both, sum_mix, diff_mix, product, product_double;

    // INPUT  a  : im | re | im | re | im | re | im | re
    // OUTPUT r  : 2*re*im | re^2-im^2 | ... with re in even lanes and im in odd lanes
    fp8_broadcast_low_half_4x2x1w(&re_both, a);  // re | re
    fp8_broadcast_high_half_4x2x1w(&im_both, a); // im | im
    fp8_add_raw_carry(&sum_mix, &re_both, &im_both); // re+im | re+im [16p], inputs [8p]
    fp8_sub_add8p(&diff_mix, &re_both, &im_both);    // re-im | re-im [16p], inputs [8p]

    for (int i = 0; i < FP52_LIMBS; i++) {
        sum_mix.limb[i] = VMBLEND(MASK_HI, sum_mix.limb[i], re_both.limb[i]); // re | re+im
        diff_mix.limb[i] = VMBLEND(MASK_HI, diff_mix.limb[i], im_both.limb[i]); // im | re-im
    }

    fp8_montgomery_mul(&product, &sum_mix, &diff_mix); // re*im | (re+im)(re-im) [2p], REDC reset
    fp8_add_raw_carry(&product_double, &product, &product); // 2*re*im | 2*(re^2-im^2) [4p]
    fp8_cond_sub_2p(&product_double, &product_double);      // product_double [2p]

    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = VMBLEND(MASK_HI, product.limb[i], product_double.limb[i]);
    }
}

// 2x4x1 way fp2 add/sub/mul/sqr
// Layout per limb: lane0=re0, lane2=im0, lane4=re1, lane6=im1; odd lanes are zero.
#define FP2_2X4X1W_IM_MASK 0x44

// a = a3 | a2 | a1 | a0 -> a0 | a2 | a2 | a0
static void fp8_perm0220(fp8_52 *r, const fp8_52 *a)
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
static void fp8_permz3z2(fp8_52 *r ,const fp8_52 *a)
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
static void fp8_permz1z0(fp8_52 *r ,const fp8_52 *a)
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
fp8_finish_complex_mul_2x4x1w(fp8_52 *r, const fp8_52 *real_terms, const fp8_52 *imag_terms)
{
    fp8_52 diff, sum;

    fp8_sub_add2p(&diff, real_terms, imag_terms);    // diff = rr - ii [4p], inputs [2p]
    fp8_cond_sub_2p(&diff, &diff);                   // diff [2p]
    fp8_add_raw_carry(&sum, real_terms, imag_terms); // sum = ri + ir [4p], inputs [2p]
    fp8_cond_sub_2p(&sum, &sum);                     // sum [2p]

    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = _mm512_mask_blend_epi64(FP2_2X4X1W_IM_MASK,
                                             diff.limb[i],
                                             sum.limb[i]);
    }
}

static void
fp8_finish_complex_sqr_2x4x1w(fp8_52 *r, const fp8_52 *square_terms, const fp8_52 *cross_terms)
{
    fp8_52 diff, dbl;

    fp8_sub_add2p(&diff, square_terms, cross_terms);     // diff = rr - yy [4p], inputs [2p]
    fp8_cond_sub_2p(&diff, &diff);                       // diff [2p]
    fp8_add_raw_carry(&dbl, square_terms, square_terms); // dbl = 2xy [4p], inputs [2p]
    fp8_cond_sub_2p(&dbl, &dbl);                         // dbl [2p]

    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = _mm512_mask_blend_epi64(FP2_2X4X1W_IM_MASK,
                                             diff.limb[i],
                                             dbl.limb[i]);
    }
}

void
fp2_add_2x4x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    /* Active 2x4x1 lanes are independent field elements, so fp2 add is packed fp add. */
    fp8_add_raw_carry(r, a, b);
    fp8_cond_sub_2p(r, r);
}

void
fp2_sub_2x4x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    if (r == b) {
        fp8_52 b_copy = *b;
        fp8_sub_add2p(r, a, &b_copy);
        fp8_cond_sub_2p(r, r);
        return;
    }

    fp8_sub_add2p(r, a, b);
    fp8_cond_sub_2p(r, r);
}

void
fp2_add_2x4x1w_raw(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    /* Active 2x4x1 lanes are independent field elements, so fp2 add is packed fp add. */
    fp8_add_raw_carry(r, a, b);
}

void
fp2_sub_2x4x1w_add2p(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    fp8_sub_add2p(r, a, b);
}

void
fp2_sub_2x4x1w_add4p(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    fp8_sub_add4p(r, a, b);
}

// Inputs are lane-packed as lane0=re0, lane2=im0, lane4=re1, lane6=im1.
void
fp2_mul_2x4x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    fp8_52 products, real_terms, imag_terms;

    fp8_broadcast_low_half_4x2x1w(&products, a);
    fp8_perm0220(&imag_terms, b);
    fp8_montgomery_mul(&products, &products, &imag_terms);
    fp8_permz1z0(&real_terms, &products);
    fp8_permz3z2(&imag_terms, &products);
    fp8_finish_complex_mul_2x4x1w(r, &real_terms, &imag_terms);
}

void
fp2_sqr_2x4x1w(fp8_52 *r, const fp8_52 *a)
{
    fp8_52 products, square_terms, cross_terms;

    fp8_broadcast_low_half_4x2x1w(&products, a);
    fp8_perm0220(&cross_terms, a);
    fp8_montgomery_mul(&products, &products, &cross_terms);
    fp8_permz1z0(&square_terms, &products);
    fp8_permz3z2(&cross_terms, &products);
    fp8_finish_complex_sqr_2x4x1w(r, &square_terms, &cross_terms);
}

#undef FP2_2X4X1W_IM_MASK

// 2x2x2 way fp2 mul/sqr
// helper functions for 2x2x2 way fp2 mul/sqr
// a = a3 | a2 | a1 | a0 -> a1 | a0 | a1 | a0
static void fp4_repeat_low_pair_2x2x2w(fp4_52 *r, const fp4_52 *a)
{   //_MM_SHUFFLE(1, 0, 1, 0)
    r->zmm[0] = _mm512_permutex_epi64(a->zmm[0],0x44 );
    r->zmm[1] = _mm512_permutex_epi64(a->zmm[1],0x44 );
    r->zmm[2] = _mm512_permutex_epi64(a->zmm[2],0x44 );
    r->zmm[3] = _mm512_permutex_epi64(a->zmm[3],0x44 );
    r->zmm[4] = _mm512_permutex_epi64(a->zmm[4],0x44 );
}
// a = a3 | a2 | a1 | a0 -> a3 | a2 | a3 | a2
static void fp4_repeat_high_pair_2x2x2w(fp4_52 *r, const fp4_52 *a)
{   //_MM_SHUFFLE(3, 2, 3, 2)
    r->zmm[0] = _mm512_permutex_epi64(a->zmm[0],0xEE );
    r->zmm[1] = _mm512_permutex_epi64(a->zmm[1],0xEE );
    r->zmm[2] = _mm512_permutex_epi64(a->zmm[2],0xEE );
    r->zmm[3] = _mm512_permutex_epi64(a->zmm[3],0xEE );
    r->zmm[4] = _mm512_permutex_epi64(a->zmm[4],0xEE );
}

// a = a3 | a2 | a1 | a0 -> a1 | a0 | a3 | a2
static void fp4_swap_pairs_2x2x2w(fp4_52 *r, const fp4_52 *a)
{   //_MM_SHUFFLE(1, 0, 3, 2)
    r->zmm[0] = _mm512_permutex_epi64(a->zmm[0],0x4E );
    r->zmm[1] = _mm512_permutex_epi64(a->zmm[1],0x4E );
    r->zmm[2] = _mm512_permutex_epi64(a->zmm[2],0x4E );
    r->zmm[3] = _mm512_permutex_epi64(a->zmm[3],0x4E );
    r->zmm[4] = _mm512_permutex_epi64(a->zmm[4],0x4E );
}
// a = a3 | a2 | a1 | a0 -> 0 | 0 | a3 | a2
static void fp4_move_high_pair_to_low_2x2x2w(fp4_52 *r ,const fp4_52 *a)
{
    r->zmm[0] = _mm512_maskz_permutex_epi64(0x33, a->zmm[0] ,0xEE);
    r->zmm[1] = _mm512_maskz_permutex_epi64(0x33, a->zmm[1] ,0xEE);
    r->zmm[2] = _mm512_maskz_permutex_epi64(0x33, a->zmm[2] ,0xEE);
    r->zmm[3] = _mm512_maskz_permutex_epi64(0x33, a->zmm[3] ,0xEE);
    r->zmm[4] = _mm512_maskz_permutex_epi64(0x33, a->zmm[4] ,0xEE);
}
// Assume inputs a and b are in the format of <a1 | a0> and <b1 | b0>.
void fp2_mul_2x2x2w(fp4_52 *r, const fp4_52 *a, const fp4_52 *b){
    fp4_52 t1, t2, t3;
    __m512i tt1[19], tt2[19];
    const __mmask8 M_SUM = 0xCC; // lanes 2,3,6,7 -> fp2 imaginary elements 1 and 3

    fp4_repeat_low_pair_2x2x2w(&t1, a);   // t1 = a0 | a0, inputs [4p]
    fp4_repeat_high_pair_2x2x2w(&t2, a);  // t2 = a1 | a1, inputs [4p]
    fp4_swap_pairs_2x2x2w(&t3, b);        // t3 = b0 | b1, inputs [4p]
    fp4_mul_product(tt1, &t1, b);     // tt1 = a0*b1 | a0*b0
    fp4_mul_product(tt2, &t2, &t3);   // tt2 = a1*b0 | a1*b1

    // tt1 = a0b1 + a1b0 | a0b0 - a1b1, product-domain [4p] expression.
    for (int i = 0; i < 19; i++) {
        __m512i r0 = VSUB(tt1[i], tt2[i]);
        __m512i r1 = VADD(tt1[i], tt2[i]);
        tt1[i] = VMBLEND(M_SUM, r0, r1);
    }
    fp8_product_normalize_mod_pR(tt1);
    fp4_rdc(r, tt1); // r = r1 | r0 in the lazy REDC range below 2p
}

void fp2_sqr_2x2x2w(fp4_52 *r, const fp4_52 *a){
    fp4_52 t0, t1, t2;

    fp4_repeat_low_pair_2x2x2w(&t1, a);   // t1 = a0 | a0, inputs [4p]
    fp4_swap_pairs_2x2x2w(&t2, a);        // t2 = a0 | a1, inputs [4p]
    t0 = t1;
    fp4_add_raw(&t1, &t0, &t2);           // t1 = 2a0 | a0+a1 [8p], fp4 REDC input
    fp4_move_high_pair_to_low_2x2x2w(&t2, a); // t2 = 0 | a1, inputs [4p]
    fp4_sub_add4p_local(&t2, a, &t2);     // t2 = a1 | a0-a1 [4p], fp4 REDC input
    fp4_mont_mul(r, &t1, &t2);            // r = 2a0*a1 | (a0+a1)(a0-a1) in the lazy REDC range below 2p
}
