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
    fp8_add_mod(&r->re, &a->re, &b->re);
    fp8_add_mod(&r->im, &a->im, &b->im);
}
void fp2_sub_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b) {
    fp8_sub_mod(&r->re, &a->re, &b->re);
    fp8_sub_mod(&r->im, &a->im, &b->im);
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
    fp8_add_mod(&t0, a_re, a_im);        // t0 = a0 + a1
    fp8_add_mod(&t1, b_re, b_im);        // t1 = b0 + b1
    fp8_montgomery_mul(&t0, &t0, &t1);   // t0 = (a0 + a1)(b0 + b1)
    fp8_montgomery_mul(&t1, a_re, b_re); // t1 = a0*b0
    fp8_montgomery_mul(&t2, a_im, b_im); // t2 = a1*b1

    /* r = (t1 - t2) + ((t0 - t1) - t2)i. */
    fp8_sub_mod(&t0, &t0, &t1);
    fp8_sub_mod(&r->im, &t0, &t2);       // r1 = t0 - t1 - t2
    fp8_sub_mod(&r->re, &t1, &t2);       // r0 = t1 - t2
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
    fp8_add_mod(&t0, a_re, a_im);              // t0 = a0 + a1
    fp8_sub_mod(&t1, a_re, a_im);              // t1 = a0 - a1
    fp8_montgomery_mul(&r->im, a_re, a_im);    // r1 = a0*a1
    fp8_add_mod(&r->im, &r->im, &r->im);       // r1 = 2*a0*a1
    fp8_montgomery_mul(&r->re, &t0, &t1);      // r0 = (a0 + a1)(a0 - a1)
}
//4x1x2 way fp2 add/sub/mul/sqr
void fp2_add_4x1x2w(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b) {
    fp4_add_mod(&r->re, &a->re, &b->re);
    fp4_add_mod(&r->im, &a->im, &b->im);
}
void fp2_sub_4x1x2w(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b) {
    fp4_sub_mod(&r->re, &a->re, &b->re);
    fp4_sub_mod(&r->im, &a->im, &b->im);
}
void fp2_mul_4x1x2w(vfp2_4t *r, const vfp2_4t *a, const vfp2_4t *b) {
    fp4_52 t0, t1, t2;

    fp4_add_mod(&t0, &a->re, &a->im);      // t0 = a0 + a1
    fp4_add_mod(&t1, &b->re, &b->im);      // t1 = b0 + b1
    fp4_mont_mul(&t0, &t0, &t1);     // t0 = (a0 + a1)(b0 + b1)
    fp4_mont_mul(&t1, &a->re, &b->re); // t1 = a0*b0
    fp4_mont_mul(&t2, &a->im, &b->im); // t2 = a1*b1

    fp4_sub_mod(&t0, &t0, &t1);         // t0 = t0 - t1
    fp4_sub_mod(&r->im, &t0, &t2);      // r1 = t0 - t1 - t2
    fp4_sub_mod(&r->re, &t1, &t2);      // r0 = t1 - t2
}
void fp2_sqr_4x1x2w(vfp2_4t *r, const vfp2_4t *a) {
    fp4_52 t0, t1;

    fp4_add_mod(&t0, &a->re, &a->im);      // t0 = a0 + a1
    fp4_sub_mod(&t1, &a->re, &a->im);      // t1 = a0 - a1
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
    // 偶 lane (0,2,4,6) 做减法；奇 lane (1,3,5,7) 做加法
    const __m512i vp0 = _mm512_set1_epi64((long long)P52[0]);
    const __m512i vp1 = _mm512_set1_epi64((long long)P52[1]);
    const __m512i vp2 = _mm512_set1_epi64((long long)P52[2]);
    const __m512i vp3 = _mm512_set1_epi64((long long)P52[3]);
    const __m512i vp4 = _mm512_set1_epi64((long long)P52[4]);
    const __m512i vp5 = _mm512_set1_epi64((long long)P52[5]);
    const __m512i vp6 = _mm512_set1_epi64((long long)P52[6]);
    const __m512i vp7 = _mm512_set1_epi64((long long)P52[7]);
    const __m512i vp8 = _mm512_set1_epi64((long long)P52[8]);

    __m512i r0,r1,r2,r3,r4,r5,r6,r7,r8;
    __m512i t0,t1,t2,t3,t4,t5,t6,t7,t8;
    __m512i smask;

    // ------------------------------------------------------------
    // Step 1: r = a1 - 0 | a0 - b0
    // 实现方法：先 r = a；再在偶 lane 做 r = a - b（奇 lane 保持 a）
    // ------------------------------------------------------------
    r0 = _mm512_mask_sub_epi64(a->limb[0], MASK_LO, a->limb[0], b->limb[0]);
    r1 = _mm512_mask_sub_epi64(a->limb[1], MASK_LO, a->limb[1], b->limb[1]);
    r2 = _mm512_mask_sub_epi64(a->limb[2], MASK_LO, a->limb[2], b->limb[2]);
    r3 = _mm512_mask_sub_epi64(a->limb[3], MASK_LO, a->limb[3], b->limb[3]);
    r4 = _mm512_mask_sub_epi64(a->limb[4], MASK_LO, a->limb[4], b->limb[4]);
    r5 = _mm512_mask_sub_epi64(a->limb[5], MASK_LO, a->limb[5], b->limb[5]);
    r6 = _mm512_mask_sub_epi64(a->limb[6], MASK_LO, a->limb[6], b->limb[6]);
    r7 = _mm512_mask_sub_epi64(a->limb[7], MASK_LO, a->limb[7], b->limb[7]);
    r8 = _mm512_mask_sub_epi64(a->limb[8], MASK_LO, a->limb[8], b->limb[8]);

    // ------------------------------------------------------------
    // Step 2: signed carry/borrow propagation (radix 52)
    // 让偶 lane 的负数借位用算术右移传播；并把 limb 掩码到 52 位
    // ------------------------------------------------------------
    r1 = _mm512_add_epi64(r1, _mm512_srai_epi64(r0, FP52_RADIX)); r0 = _mm512_and_si512(r0, FP52_VEC_MASK);
    r2 = _mm512_add_epi64(r2, _mm512_srai_epi64(r1, FP52_RADIX)); r1 = _mm512_and_si512(r1, FP52_VEC_MASK);
    r3 = _mm512_add_epi64(r3, _mm512_srai_epi64(r2, FP52_RADIX)); r2 = _mm512_and_si512(r2, FP52_VEC_MASK);
    r4 = _mm512_add_epi64(r4, _mm512_srai_epi64(r3, FP52_RADIX)); r3 = _mm512_and_si512(r3, FP52_VEC_MASK);
    r5 = _mm512_add_epi64(r5, _mm512_srai_epi64(r4, FP52_RADIX)); r4 = _mm512_and_si512(r4, FP52_VEC_MASK);
    r6 = _mm512_add_epi64(r6, _mm512_srai_epi64(r5, FP52_RADIX)); r5 = _mm512_and_si512(r5, FP52_VEC_MASK);
    r7 = _mm512_add_epi64(r7, _mm512_srai_epi64(r6, FP52_RADIX)); r6 = _mm512_and_si512(r6, FP52_VEC_MASK);
    r8 = _mm512_add_epi64(r8, _mm512_srai_epi64(r7, FP52_RADIX)); r7 = _mm512_and_si512(r7, FP52_VEC_MASK);
    // r8 暂不掩码：要用它的符号位判负

    // smask: lane-wise 0 或 -1（偶 lane 若 a0-b0 负则为 -1）
    smask = _mm512_srai_epi64(r8, 63);

    // ------------------------------------------------------------
    // Step 3: t = b1 | (p & smask)
    //  - 奇 lane 取 b（即 b1）
    //  - 偶 lane 若负则加 p，否则加 0
    // ------------------------------------------------------------
    t0 = _mm512_mask_blend_epi64(MASK_HI, _mm512_and_si512(vp0, smask), b->limb[0]);
    t1 = _mm512_mask_blend_epi64(MASK_HI, _mm512_and_si512(vp1, smask), b->limb[1]);
    t2 = _mm512_mask_blend_epi64(MASK_HI, _mm512_and_si512(vp2, smask), b->limb[2]);
    t3 = _mm512_mask_blend_epi64(MASK_HI, _mm512_and_si512(vp3, smask), b->limb[3]);
    t4 = _mm512_mask_blend_epi64(MASK_HI, _mm512_and_si512(vp4, smask), b->limb[4]);
    t5 = _mm512_mask_blend_epi64(MASK_HI, _mm512_and_si512(vp5, smask), b->limb[5]);
    t6 = _mm512_mask_blend_epi64(MASK_HI, _mm512_and_si512(vp6, smask), b->limb[6]);
    t7 = _mm512_mask_blend_epi64(MASK_HI, _mm512_and_si512(vp7, smask), b->limb[7]);
    t8 = _mm512_mask_blend_epi64(MASK_HI, _mm512_and_si512(vp8, smask), b->limb[8]);

    // r = r + t  => 奇 lane: a1+b1；偶 lane: (a0-b0)+p(if negative)
    r0 = _mm512_add_epi64(r0, t0);
    r1 = _mm512_add_epi64(r1, t1);
    r2 = _mm512_add_epi64(r2, t2);
    r3 = _mm512_add_epi64(r3, t3);
    r4 = _mm512_add_epi64(r4, t4);
    r5 = _mm512_add_epi64(r5, t5);
    r6 = _mm512_add_epi64(r6, t6);
    r7 = _mm512_add_epi64(r7, t7);
    r8 = _mm512_add_epi64(r8, t8);

    // ------------------------------------------------------------
    // Step 4: unsigned carry propagation + mask to 52 bits
    // 否则后续 madd52 只看低 52 位会丢信息
    // ------------------------------------------------------------
    r1 = _mm512_add_epi64(r1, _mm512_srli_epi64(r0, FP52_RADIX)); r0 = _mm512_and_si512(r0, FP52_VEC_MASK);
    r2 = _mm512_add_epi64(r2, _mm512_srli_epi64(r1, FP52_RADIX)); r1 = _mm512_and_si512(r1, FP52_VEC_MASK);
    r3 = _mm512_add_epi64(r3, _mm512_srli_epi64(r2, FP52_RADIX)); r2 = _mm512_and_si512(r2, FP52_VEC_MASK);
    r4 = _mm512_add_epi64(r4, _mm512_srli_epi64(r3, FP52_RADIX)); r3 = _mm512_and_si512(r3, FP52_VEC_MASK);
    r5 = _mm512_add_epi64(r5, _mm512_srli_epi64(r4, FP52_RADIX)); r4 = _mm512_and_si512(r4, FP52_VEC_MASK);
    r6 = _mm512_add_epi64(r6, _mm512_srli_epi64(r5, FP52_RADIX)); r5 = _mm512_and_si512(r5, FP52_VEC_MASK);
    r7 = _mm512_add_epi64(r7, _mm512_srli_epi64(r6, FP52_RADIX)); r6 = _mm512_and_si512(r6, FP52_VEC_MASK);
    r8 = _mm512_add_epi64(r8, _mm512_srli_epi64(r7, FP52_RADIX)); r7 = _mm512_and_si512(r7, FP52_VEC_MASK);
    r8 = _mm512_and_si512(r8, FP52_VEC_MASK);

    r->limb[0]=r0; r->limb[1]=r1; r->limb[2]=r2; r->limb[3]=r3; r->limb[4]=r4;
    r->limb[5]=r5; r->limb[6]=r6; r->limb[7]=r7; r->limb[8]=r8;
}
void
fp2_add_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    fp8_add_mod(r, a, b);
}

void
fp2_sub_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    if (r == b) {
        fp8_52 b_copy = *b;
        fp8_sub_mod(r, a, &b_copy);
        return;
    }

    fp8_sub_mod(r, a, b);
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
    fp8_add_mod(&t3, &t1, &t2);          // t3 = re+im | re+im
    fp8_sub_mod(&t4, &t1, &t2);          // t4 = re-im | re-im

    for (int i = 0; i < FP52_LIMBS; i++) {
        t3.limb[i] = VMBLEND(MASK_HI, t3.limb[i], t1.limb[i]); // t3 = re | re+im
        t4.limb[i] = VMBLEND(MASK_HI, t4.limb[i], t2.limb[i]); // t4 = im | re-im
    }

    fp8_montgomery_mul(&t5, &t3, &t4);   // t5 = re*im | (re+im)(re-im)
    fp8_add_mod(&t6, &t5, &t5);          // t6 = 2*re*im | 2*(re^2-im^2)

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

    fp8_sub_mod(&diff, rr_ri, ii_ir);
    fp8_add_mod(&sum, rr_ri, ii_ir);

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

    fp8_sub_mod(&diff, rr_xy, yy_xy);
    fp8_add_mod(&dbl, rr_xy, rr_xy);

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
    fp8_add_mod(r, a, b);
}

void
fp2_sub_2x4x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    if (r == b) {
        fp8_52 b_copy = *b;
        fp8_sub_mod(r, a, &b_copy);
        return;
    }

    fp8_sub_mod(r, a, b);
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
    fp4_perm1010(&t1,a); // t1 = a0 | a0 
    fp4_perm3232(&t2,a); // t2 = a1 | a1
    fp4_perm1032(&t3,b); // t3 = b0 | b1
    fp4_mont_mul(&t1, &t1, b);      // t1 = a0*b1 | a0*b0
    fp4_mont_mul(&t2, &t2, &t3);      // t2 = a1*b0 | a1*b1
    fp4_mixaddsub_2x2x2w(r, &t1, &t2);         // r = a1*b0 - a0*b1 | a0*b0 + a1*b1

}
void fp2_sqr_2x2x2w(fp4_52 *r, const fp4_52 *a){
    fp4_52 t1, t2;
    fp4_perm1010(&t1,a); // t1 = a0 | a0
    fp4_perm1032(&t2,a); // t2 = a0 | a1
    fp4_add_mod(&t1,&t1,&t2);  // t1 = 2a0 | a0 + a1
    fp4_permzz32(&t2,a);  //t2=0 | a1
    fp4_sub_mod(&t2,a,&t2); // t2 = a1 | a0 - a1
    fp4_mont_mul(r,&t1,&t2); // r1 = a0*a1
}
