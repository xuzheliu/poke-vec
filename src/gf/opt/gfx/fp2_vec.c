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
    fp8_add_raw_carry(&t0, a_re, a_im);  // t0 = a0 + a1 [8p], inputs [4p]
    fp8_add_raw_carry(&t1, b_re, b_im);  // t1 = b0 + b1 [8p], inputs [4p]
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

static void
fp4_reduce_lt4p_to_p_local(fp4_52 *r, const fp4_52 *a)
{
    fp4_cond_sub_p(r, a);
    fp4_cond_sub_p(r, r);
    fp4_cond_sub_p(r, r);
}

void fp2_add_4x1x2w(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b) {
    fp4_add_mod(&r->re, &a->re, &b->re);
    fp4_add_mod(&r->im, &a->im, &b->im);
}
void fp2_sub_4x1x2w(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b) {
    fp4_sub_mod(&r->re, &a->re, &b->re);
    fp4_sub_mod(&r->im, &a->im, &b->im);
}
void fp2_add_4x1x2w_raw(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b) {
    if (r == a || r == b) {
        vfp2_4t a_copy = *a;
        vfp2_4t b_copy = *b;

        fp4_add_raw(&r->re, &a_copy.re, &b_copy.re);
        fp4_add_raw(&r->im, &a_copy.im, &b_copy.im);
        return;
    }
    fp4_add_raw(&r->re, &a->re, &b->re);
    fp4_add_raw(&r->im, &a->im, &b->im);
}
void fp2_sub_4x1x2w_add2p(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b) {
    fp4_sub_add2p_local(&r->re, &a->re, &b->re);
    fp4_sub_add2p_local(&r->im, &a->im, &b->im);
}
void fp2_mul_4x1x2w(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b) {
    fp4_52 t0, t1, t2;

    fp4_add_raw(&t0, &a->re, &a->im); // t0 = a0 + a1 [8p], inputs [4p]
    fp4_cond_sub_4p_local(&t0, &t0);   // t0 [4p], fp4 REDC input
    fp4_add_raw(&t1, &b->re, &b->im); // t1 = b0 + b1 [8p], inputs [4p]
    fp4_cond_sub_4p_local(&t1, &t1);   // t1 [4p], fp4 REDC input
    fp4_mont_mul(&t0, &t0, &t1);     // t0 = (a0 + a1)(b0 + b1)
    fp4_mont_mul(&t1, &a->re, &b->re); // t1 = a0*b0
    fp4_mont_mul(&t2, &a->im, &b->im); // t2 = a1*b1

    fp4_sub_mod(&t0, &t0, &t1);         // t0 = t0 - t1
    fp4_sub_mod(&r->im, &t0, &t2);      // r1 = t0 - t1 - t2
    fp4_sub_mod(&r->re, &t1, &t2);      // r0 = t1 - t2
}
void fp2_sqr_4x1x2w(vfp2_4t *r, const vfp2_4t *a) {
    fp4_52 t0, t1;

    fp4_add_raw(&t0, &a->re, &a->im);      // t0 = a0 + a1 [8p], inputs [4p]
    fp4_cond_sub_4p_local(&t0, &t0);        // t0 [4p], fp4 REDC input
    fp4_sub_add4p_local(&t1, &a->re, &a->im); // t1 = a0 - a1 [4p], inputs [4p]
    fp4_mont_mul(&r->im, &a->re, &a->im); // r1 = a0*a1
    fp4_add_mod(&r->im, &r->im, &r->im);         // r1 = 2*a0*a1
    fp4_mont_mul(&r->re, &t0, &t1);       // r0 = (a0 + a1)(a0 - a1)
}
// 4x2x1 way fp2 add/sub/mul/sqr
// |a1|a0|b1|b0|...| 4 elements packed in 2 lanes using fp8_52
#define VZSHUF(X, Y, Z)       _mm512_maskz_shuffle_epi32(X, Y, Z)
#define VSHUF32(X, IMM)       _mm512_shuffle_epi32((X), (IMM))
// a1|a0 -> a0|a1
static void fp8_shuflh(fp8_52 *r, const fp8_52 *a)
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
static void fp8_shufll(fp8_52 *r, const fp8_52 *a)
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
static void fp8_shufhh(fp8_52 *r, const fp8_52 *a)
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
    fp8_52 t1, t2, t3;
    fp8_shufll(&t1,a); // a0|a0
    fp8_shufhh(&t2,a); // a1|a1
    fp8_shuflh(&t3,b); // b0|b1
    fp8_montgomery_mul(&t1, &t1, b);      // t1 = a0*b1|a0*b0
    fp8_montgomery_mul(&t2, &t2, &t3);      // t2 = a1*b0|a1*b1
    fp8_mixaddsub_4x2x1w(r, &t1, &t2);      // r = a0*b1 + a1*b0 | a0*b0 - a1*b1
}
void fp2_sqr_4x2x1w(fp8_52 *r, const fp8_52 *a) {
    fp8_52 t1, t2, t3, t4, t5, t6;

    // INPUT  a  : im | re | im | re | im | re | im | re
    // OUTPUT r  : 2*re*im | re^2-im^2 | ... with re in even lanes and im in odd lanes
    fp8_shufll(&t1, a);                  // t1 = re | re
    fp8_shufhh(&t2, a);                  // t2 = im | im
    fp8_add_raw_carry(&t3, &t1, &t2);    // t3 = re+im | re+im [16p], inputs [8p]
    fp8_sub_add8p(&t4, &t1, &t2);        // t4 = re-im | re-im [16p], inputs [8p]

    for (int i = 0; i < FP52_LIMBS; i++) {
        t3.limb[i] = VMBLEND(MASK_HI, t3.limb[i], t1.limb[i]); // t3 = re | re+im
        t4.limb[i] = VMBLEND(MASK_HI, t4.limb[i], t2.limb[i]); // t4 = im | re-im
    }

    fp8_montgomery_mul(&t5, &t3, &t4);   // t5 = re*im | (re+im)(re-im) [2p], REDC reset
    fp8_add_raw_carry(&t6, &t5, &t5);    // t6 = 2*re*im | 2*(re^2-im^2) [4p]
    fp8_cond_sub_2p(&t6, &t6);           // t6 [2p]

    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = VMBLEND(MASK_HI, t5.limb[i], t6.limb[i]);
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
fp8_select_im_sum_re_diff_2x4x1w(fp8_52 *r, const fp8_52 *rr_ri, const fp8_52 *ii_ir)
{
    fp8_52 diff, sum;

    fp8_sub_add2p(&diff, rr_ri, ii_ir);  // diff = rr - ii [4p], inputs [2p]
    fp8_cond_sub_2p(&diff, &diff);       // diff [2p]
    fp8_add_raw_carry(&sum, rr_ri, ii_ir); // sum = ri + ir [4p], inputs [2p]
    fp8_cond_sub_2p(&sum, &sum);         // sum [2p]

    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = _mm512_mask_blend_epi64(FP2_2X4X1W_IM_MASK,
                                             diff.limb[i],
                                             sum.limb[i]);
    }
}

static void
fp8_select_im_double_re_diff_2x4x1w(fp8_52 *r, const fp8_52 *rr_xy, const fp8_52 *yy_xy)
{
    fp8_52 diff, dbl;

    fp8_sub_add2p(&diff, rr_xy, yy_xy);  // diff = rr - yy [4p], inputs [2p]
    fp8_cond_sub_2p(&diff, &diff);       // diff [2p]
    fp8_add_raw_carry(&dbl, rr_xy, rr_xy); // dbl = 2xy [4p], inputs [2p]
    fp8_cond_sub_2p(&dbl, &dbl);         // dbl [2p]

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
    fp8_52 prod, rr_ri, ii_ir;

    fp8_shufll(&prod, a);
    fp8_perm0220(&ii_ir, b);
    fp8_montgomery_mul(&prod, &prod, &ii_ir);
    fp8_permz1z0(&rr_ri, &prod);
    fp8_permz3z2(&ii_ir, &prod);
    fp8_select_im_sum_re_diff_2x4x1w(r, &rr_ri, &ii_ir);
}

void
fp2_sqr_2x4x1w(fp8_52 *r, const fp8_52 *a)
{
    fp8_52 prod, rr_xy, yy_xy;

    fp8_shufll(&prod, a);
    fp8_perm0220(&yy_xy, a);
    fp8_montgomery_mul(&prod, &prod, &yy_xy);
    fp8_permz1z0(&rr_xy, &prod);
    fp8_permz3z2(&yy_xy, &prod);
    fp8_select_im_double_re_diff_2x4x1w(r, &rr_xy, &yy_xy);
}

#undef FP2_2X4X1W_IM_MASK

// 2x2x2 way fp2 mul/sqr
// helper functions for 2x2x2 way fp2 mul/sqr
// a = a3 | a2 | a1 | a0 -> a1 | a0 | a1 | a0
static void fp4_perm1010(fp4_52 *r, const fp4_52 *a) 
{   //_MM_SHUFFLE(1, 0, 1, 0)
    r->zmm[0] = _mm512_permutex_epi64(a->zmm[0],0x44 );
    r->zmm[1] = _mm512_permutex_epi64(a->zmm[1],0x44 );
    r->zmm[2] = _mm512_permutex_epi64(a->zmm[2],0x44 );
    r->zmm[3] = _mm512_permutex_epi64(a->zmm[3],0x44 );
    r->zmm[4] = _mm512_permutex_epi64(a->zmm[4],0x44 );
}
// a = a3 | a2 | a1 | a0 -> a3 | a2 | a3 | a2
static void fp4_perm3232(fp4_52 *r, const fp4_52 *a) 
{   //_MM_SHUFFLE(3, 2, 3, 2)
    r->zmm[0] = _mm512_permutex_epi64(a->zmm[0],0xEE );
    r->zmm[1] = _mm512_permutex_epi64(a->zmm[1],0xEE );
    r->zmm[2] = _mm512_permutex_epi64(a->zmm[2],0xEE );
    r->zmm[3] = _mm512_permutex_epi64(a->zmm[3],0xEE );
    r->zmm[4] = _mm512_permutex_epi64(a->zmm[4],0xEE );
}

// a = a3 | a2 | a1 | a0 -> a1 | a0 | a3 | a2
static void fp4_perm1032(fp4_52 *r, const fp4_52 *a) 
{   //_MM_SHUFFLE(1, 0, 3, 2)
    r->zmm[0] = _mm512_permutex_epi64(a->zmm[0],0x4E );
    r->zmm[1] = _mm512_permutex_epi64(a->zmm[1],0x4E );
    r->zmm[2] = _mm512_permutex_epi64(a->zmm[2],0x4E );
    r->zmm[3] = _mm512_permutex_epi64(a->zmm[3],0x4E );
    r->zmm[4] = _mm512_permutex_epi64(a->zmm[4],0x4E );
}
// a = a3 | a2 | a1 | a0 -> 0 | 0 | a3 | a2
static void fp4_permzz32(fp4_52 *r ,const fp4_52 *a)
{
    r->zmm[0] = _mm512_maskz_permutex_epi64(0x33, a->zmm[0] ,0xEE);
    r->zmm[1] = _mm512_maskz_permutex_epi64(0x33, a->zmm[1] ,0xEE);
    r->zmm[2] = _mm512_maskz_permutex_epi64(0x33, a->zmm[2] ,0xEE);
    r->zmm[3] = _mm512_maskz_permutex_epi64(0x33, a->zmm[3] ,0xEE);
    r->zmm[4] = _mm512_maskz_permutex_epi64(0x33, a->zmm[4] ,0xEE);
}
// mixed integer addition and subtration r = <a1+b1 | a0-b0>
static void fp4_mixaddsub_2x2x2w(fp4_52 *r, const fp4_52 *a, const fp4_52 *b){
    fp4_52 sum, diff;
    fp4_sub_mod(&diff, a, b);
    fp4_add_mod(&sum, a, b);
     const __mmask8 M_SUM = 0xCC; // lanes 2,3,6,7 -> elements 1 and 3
    r->zmm[0] = _mm512_mask_blend_epi64(M_SUM, diff.zmm[0], sum.zmm[0]);
    r->zmm[1] = _mm512_mask_blend_epi64(M_SUM, diff.zmm[1], sum.zmm[1]);
    r->zmm[2] = _mm512_mask_blend_epi64(M_SUM, diff.zmm[2], sum.zmm[2]);
    r->zmm[3] = _mm512_mask_blend_epi64(M_SUM, diff.zmm[3], sum.zmm[3]);
    r->zmm[4] = _mm512_mask_blend_epi64(M_SUM, diff.zmm[4], sum.zmm[4]);
    // keep padding odd lanes of zmm[4] cleared to zero
    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
}
// Assume inputs a and b are in the format of <a1 | a0> and <b1 | b0>. 
void fp2_mul_2x2x2w(fp4_52 *r, const fp4_52 *a, const fp4_52 *b){   
    fp4_52 t1, t2,t3;

    fp4_perm1010(&t1,a); // t1 = a0 | a0, inputs [4p]
    fp4_perm3232(&t2,a); // t2 = a1 | a1, inputs [4p]
    fp4_perm1032(&t3,b); // t3 = b0 | b1, inputs [4p]
    fp4_mont_mul(&t1, &t1, b);      // t1 = a0*b1 | a0*b0
    fp4_mont_mul(&t2, &t2, &t3);      // t2 = a1*b0 | a1*b1
    fp4_mixaddsub_2x2x2w(r, &t1, &t2);         // r = a1*b0 - a0*b1 | a0*b0 + a1*b1

}
void fp2_sqr_2x2x2w(fp4_52 *r, const fp4_52 *a){
    fp4_52 ar;
    fp4_52 t1, t2;
    fp4_reduce_lt4p_to_p_local(&ar, a);
    fp4_perm1010(&t1,&ar); // t1 = a0 | a0
    fp4_perm1032(&t2,&ar); // t2 = a0 | a1
    fp4_add_mod(&t1,&t1,&t2);  // t1 = 2a0 | a0 + a1
    fp4_permzz32(&t2,&ar);  //t2=0 | a1
    fp4_sub_mod(&t2,&ar,&t2); // t2 = a1 | a0 - a1
    fp4_mont_mul(r,&t1,&t2); // r1 = a0*a1
}
