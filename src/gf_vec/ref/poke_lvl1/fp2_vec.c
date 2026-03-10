/**
 * @file fp2_vec.c
 * @brief Vectorized GF(p^2) arithmetic implementation
 */

#include "fp_vec_params.h"
#include "fp_vec_internal.h"

/* Forward declaration of vfp2_t and vfp2_4t */
typedef struct vfp2_t {
    fp8_52 re;
    fp8_52 im;
} vfp2_t;

typedef struct vfp2_4t {
    fp4_52 re;
    fp4_52 im;
} vfp2_4t;

/* ============================================================================
 * 8x1x1 way fp2 add/sub/mul/sqr
 * ============================================================================ */

void fp2_add_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b) {
    fp8_add_mod(&r->re, &a->re, &b->re);
    fp8_add_mod(&r->im, &a->im, &b->im);
}

void fp2_sub_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b) {
    fp8_sub_mod(&r->re, &a->re, &b->re);
    fp8_sub_mod(&r->im, &a->im, &b->im);
}

void fp2_mul_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b) {
    fp8_52 t0, t1, t2;
    fp8_52 a_re, a_im;
    fp8_52 b_re, b_im;

    /* xDBLADD kernels can feed inputs up to ~4p; fully reduce before fp8_sub_mod */
    fp8_reduce_upto_4p_to_p(&a_re, &a->re);
    fp8_reduce_upto_4p_to_p(&a_im, &a->im);
    fp8_reduce_upto_4p_to_p(&b_re, &b->re);
    fp8_reduce_upto_4p_to_p(&b_im, &b->im);

    fp8_add_mod(&t0, &a_re, &a_im);       /* t0 = a0 + a1 */
    fp8_add_mod(&t1, &b_re, &b_im);       /* t1 = b0 + b1 */
    fp8_montgomery_mul(&t0, &t0, &t1);    /* t0 = (a0 + a1)(b0 + b1) */
    fp8_montgomery_mul(&t1, &a_re, &b_re); /* t1 = a0*b0 */
    fp8_montgomery_mul(&t2, &a_im, &b_im); /* t2 = a1*b1 */

    fp8_sub_mod(&t0, &t0, &t1);
    fp8_sub_mod(&r->im, &t0, &t2);         /* r1 = t0 - t1 - t2 */
    fp8_sub_mod(&r->re, &t1, &t2);         /* r0 = t1 - t2 */
}

void fp2_sqr_8x1x1w(vfp2_t *r, const vfp2_t *a) {
    fp8_52 t0, t1;
    fp8_52 a_re, a_im;

    /* xDBLADD kernels can feed this with values up to ~4p.
     * fp8_sub_mod assumes inputs are reduced, so fully fold to [0, p). */
    fp8_reduce_upto_4p_to_p(&a_re, &a->re);
    fp8_reduce_upto_4p_to_p(&a_im, &a->im);

    fp8_add_mod(&t0, &a_re, &a_im);               /* t0 = a0 + a1 */
    fp8_sub_mod(&t1, &a_re, &a_im);               /* t1 = a0 - a1 */
    fp8_montgomery_mul(&r->im, &a_re, &a_im);     /* r1 = a0*a1 */
    fp8_add_mod(&r->im, &r->im, &r->im);          /* r1 = 2*a0*a1 */
    fp8_montgomery_mul(&r->re, &t0, &t1);         /* r0 = (a0 + a1)(a0 - a1) */
}

/* ============================================================================
 * 4x1x2 way fp2 add/sub/mul/sqr
 * ============================================================================ */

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

    fp4_add_mod(&t0, &a->re, &a->im);      /* t0 = a0 + a1 */
    fp4_add_mod(&t1, &b->re, &b->im);      /* t1 = b0 + b1 */
    fp4_mont_mul(&t0, &t0, &t1);           /* t0 = (a0 + a1)(b0 + b1) */
    fp4_mont_mul(&t1, &a->re, &b->re);     /* t1 = a0*b0 */
    fp4_mont_mul(&t2, &a->im, &b->im);     /* t2 = a1*b1 */

    fp4_sub_mod(&t0, &t0, &t1);            /* t0 = t0 - t1 */
    fp4_sub_mod(&r->im, &t0, &t2);         /* r1 = t0 - t1 - t2 */
    fp4_sub_mod(&r->re, &t1, &t2);         /* r0 = t1 - t2 */
}

void fp2_sqr_4x1x2w(vfp2_4t *r, const vfp2_4t *a) {
    fp4_52 t0, t1;

    fp4_add_mod(&t0, &a->re, &a->im);      /* t0 = a0 + a1 */
    fp4_sub_mod(&t1, &a->re, &a->im);      /* t1 = a0 - a1 */
    fp4_mont_mul(&r->im, &a->re, &a->im);  /* r1 = a0*a1 */
    fp4_add_mod(&r->im, &r->im, &r->im);   /* r1 = 2*a0*a1 */
    fp4_mont_mul(&r->re, &t0, &t1);        /* r0 = (a0 + a1)(a0 - a1) */
}

/* ============================================================================
 * 4x2x1 way fp2 mul/sqr
 * ============================================================================ */

#define VSHUF32(X, IMM) _mm512_shuffle_epi32((X), (IMM))

/* a1|a0 -> a0|a1 */
static void fp8_shuflh(fp8_52 *r, const fp8_52 *a) {
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = VSHUF32(a->limb[i], 0x4E);
    }
}

/* a1|a0 -> a0|a0 */
static void fp8_shufll(fp8_52 *r, const fp8_52 *a) {
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = VSHUF32(a->limb[i], 0x44);
    }
}

/* a1|a0 -> a1|a1 */
static void fp8_shufhh(fp8_52 *r, const fp8_52 *a) {
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = VSHUF32(a->limb[i], 0xEE);
    }
}

/* a1|a0 -> 0|a1 */
static void fp8_shufzh(fp8_52 *r, const fp8_52 *a) {
    const __mmask8 keep_hi64_each_128 = 0xAA;
    for (int i = 0; i < FP52_LIMBS; i++) {
        __m512i hi = VSHUF32(a->limb[i], 0xEE);
        r->limb[i] = _mm512_maskz_mov_epi64(keep_hi64_each_128, hi);
    }
}

/* Mixed integer addition and subtraction: r = <a1+b1 | a0-b0> */
static void fp8_mixaddsub_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b) {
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

    /* Step 1: r = a1 - 0 | a0 - b0 */
    r0 = _mm512_mask_sub_epi64(a->limb[0], MASK_LO, a->limb[0], b->limb[0]);
    r1 = _mm512_mask_sub_epi64(a->limb[1], MASK_LO, a->limb[1], b->limb[1]);
    r2 = _mm512_mask_sub_epi64(a->limb[2], MASK_LO, a->limb[2], b->limb[2]);
    r3 = _mm512_mask_sub_epi64(a->limb[3], MASK_LO, a->limb[3], b->limb[3]);
    r4 = _mm512_mask_sub_epi64(a->limb[4], MASK_LO, a->limb[4], b->limb[4]);
    r5 = _mm512_mask_sub_epi64(a->limb[5], MASK_LO, a->limb[5], b->limb[5]);
    r6 = _mm512_mask_sub_epi64(a->limb[6], MASK_LO, a->limb[6], b->limb[6]);
    r7 = _mm512_mask_sub_epi64(a->limb[7], MASK_LO, a->limb[7], b->limb[7]);
    r8 = _mm512_mask_sub_epi64(a->limb[8], MASK_LO, a->limb[8], b->limb[8]);

    /* Step 2: signed carry/borrow propagation */
    r1 = _mm512_add_epi64(r1, _mm512_srai_epi64(r0, FP52_RADIX)); r0 = _mm512_and_si512(r0, FP52_VEC_MASK);
    r2 = _mm512_add_epi64(r2, _mm512_srai_epi64(r1, FP52_RADIX)); r1 = _mm512_and_si512(r1, FP52_VEC_MASK);
    r3 = _mm512_add_epi64(r3, _mm512_srai_epi64(r2, FP52_RADIX)); r2 = _mm512_and_si512(r2, FP52_VEC_MASK);
    r4 = _mm512_add_epi64(r4, _mm512_srai_epi64(r3, FP52_RADIX)); r3 = _mm512_and_si512(r3, FP52_VEC_MASK);
    r5 = _mm512_add_epi64(r5, _mm512_srai_epi64(r4, FP52_RADIX)); r4 = _mm512_and_si512(r4, FP52_VEC_MASK);
    r6 = _mm512_add_epi64(r6, _mm512_srai_epi64(r5, FP52_RADIX)); r5 = _mm512_and_si512(r5, FP52_VEC_MASK);
    r7 = _mm512_add_epi64(r7, _mm512_srai_epi64(r6, FP52_RADIX)); r6 = _mm512_and_si512(r6, FP52_VEC_MASK);
    r8 = _mm512_add_epi64(r8, _mm512_srai_epi64(r7, FP52_RADIX)); r7 = _mm512_and_si512(r7, FP52_VEC_MASK);

    smask = _mm512_srai_epi64(r8, 63);

    /* Step 3: t = b1 | (p & smask) */
    t0 = _mm512_mask_blend_epi64(MASK_HI, _mm512_and_si512(vp0, smask), b->limb[0]);
    t1 = _mm512_mask_blend_epi64(MASK_HI, _mm512_and_si512(vp1, smask), b->limb[1]);
    t2 = _mm512_mask_blend_epi64(MASK_HI, _mm512_and_si512(vp2, smask), b->limb[2]);
    t3 = _mm512_mask_blend_epi64(MASK_HI, _mm512_and_si512(vp3, smask), b->limb[3]);
    t4 = _mm512_mask_blend_epi64(MASK_HI, _mm512_and_si512(vp4, smask), b->limb[4]);
    t5 = _mm512_mask_blend_epi64(MASK_HI, _mm512_and_si512(vp5, smask), b->limb[5]);
    t6 = _mm512_mask_blend_epi64(MASK_HI, _mm512_and_si512(vp6, smask), b->limb[6]);
    t7 = _mm512_mask_blend_epi64(MASK_HI, _mm512_and_si512(vp7, smask), b->limb[7]);
    t8 = _mm512_mask_blend_epi64(MASK_HI, _mm512_and_si512(vp8, smask), b->limb[8]);

    /* r = r + t */
    r0 = _mm512_add_epi64(r0, t0);
    r1 = _mm512_add_epi64(r1, t1);
    r2 = _mm512_add_epi64(r2, t2);
    r3 = _mm512_add_epi64(r3, t3);
    r4 = _mm512_add_epi64(r4, t4);
    r5 = _mm512_add_epi64(r5, t5);
    r6 = _mm512_add_epi64(r6, t6);
    r7 = _mm512_add_epi64(r7, t7);
    r8 = _mm512_add_epi64(r8, t8);

    /* Step 4: unsigned carry propagation */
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

/* a = a1|a0|a3|a2....., b = b1|b0|.... */
void fp2_mul_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b) {
    fp8_52 t1, t2, t3;
    fp8_shufll(&t1, a);                    /* a0|a0 */
    fp8_shufhh(&t2, a);                    /* a1|a1 */
    fp8_shuflh(&t3, b);                    /* b0|b1 */
    fp8_montgomery_mul(&t1, &t1, b);       /* t1 = a0*b1|a0*b0 */
    fp8_montgomery_mul(&t2, &t2, &t3);     /* t2 = a1*b0|a1*b1 */
    fp8_mixaddsub_4x2x1w(r, &t2, &t1);     /* r = a1*b0 - a0*b1 | a0*b0 + a1*b1 */
}

void fp2_sqr_4x2x1w(fp8_52 *r, const fp8_52 *a) {
    fp8_52 t1, t2;
    fp8_shufll(&t1, a);                    /* t1=a0|a0 */
    fp8_shuflh(&t2, a);                    /* t2=a0|a1 */
    mp8_add(&t1, &t1, &t2);                /* t1 = 2a0 | a0 + a1 */
    fp8_shufzh(&t2, a);                    /* t2=0|a1 */
    fp8_sub_mod(&t2, a, &t2);              /* t2 = a1 | a0 - a1 */
    fp8_montgomery_mul(r, &t1, &t2);       /* r = 2*a0*a1 | (a0+a1)(a0-a1) */
}

/* ============================================================================
 * 2x4x1 way fp2 mul
 * ============================================================================ */

/* a = a3 | a2 | a1 | a0 -> a0 | a2 | a2 | a0 */
static void fp8_perm0220(fp8_52 *r, const fp8_52 *a) {
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = _mm512_permutex_epi64(a->limb[i], 0x28);
    }
}

/* a = a3 | a2 | a1 | a0 -> 0 | a3 | 0 | a2 */
static void fp8_permz3z2(fp8_52 *r, const fp8_52 *a) {
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = _mm512_maskz_permutex_epi64(0x55, a->limb[i], 0xFA);
    }
}

/* a = a3 | a2 | a1 | a0 -> 0 | a1 | 0 | a0 */
static void fp8_permz1z0(fp8_52 *r, const fp8_52 *a) {
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = _mm512_maskz_permutex_epi64(0x55, a->limb[i], 0x50);
    }
}

/* Mixed field addition and subtraction: r = <0 | a2+b2 | 0 | a0-b0> */
static void fp8_mixaddsub_2x4x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b) {
    __m512i a0 = a->limb[0], a1 = a->limb[1], a2 = a->limb[2], a3 = a->limb[3], a4 = a->limb[4];
    __m512i a5 = a->limb[5], a6 = a->limb[6], a7 = a->limb[7], a8 = a->limb[8];
    __m512i b0 = b->limb[0], b1 = b->limb[1], b2 = b->limb[2], b3 = b->limb[3], b4 = b->limb[4];
    __m512i b5 = b->limb[5], b6 = b->limb[6], b7 = b->limb[7], b8 = b->limb[8];
    __m512i r0, r1, r2, r3, r4, r5, r6, r7, r8, smask;
    
    const __m512i vp0 = _mm512_set_epi64(0, P52[0], 0, P52[0], 0, P52[0], 0, P52[0]); 
    const __m512i vp1 = _mm512_set_epi64(0, P52[1], 0, P52[1], 0, P52[1], 0, P52[1]); 
    const __m512i vp2 = _mm512_set_epi64(0, P52[2], 0, P52[2], 0, P52[2], 0, P52[2]); 
    const __m512i vp3 = _mm512_set_epi64(0, P52[3], 0, P52[3], 0, P52[3], 0, P52[3]);
    const __m512i vp4 = _mm512_set_epi64(0, P52[4], 0, P52[4], 0, P52[4], 0, P52[4]); 
    const __m512i vp5 = _mm512_set_epi64(0, P52[5], 0, P52[5], 0, P52[5], 0, P52[5]);
    const __m512i vp6 = _mm512_set_epi64(0, P52[6], 0, P52[6], 0, P52[6], 0, P52[6]); 
    const __m512i vp7 = _mm512_set_epi64(0, P52[7], 0, P52[7], 0, P52[7], 0, P52[7]);
    const __m512i vp8 = _mm512_set_epi64(0, P52[8], 0, P52[8], 0, P52[8], 0, P52[8]); 
    __m512i t0, t1, t2, t3, t4, t5, t6, t7, t8;
    const __m512i vbmask = _mm512_set1_epi64(FP52_MASK);

    /* r = 0+0 | a2+b2 | 0+0 | a0+0 */
    r0 = _mm512_mask_add_epi64(a0, 0x44, a0, b0); r1 = _mm512_mask_add_epi64(a1, 0x44, a1, b1);
    r2 = _mm512_mask_add_epi64(a2, 0x44, a2, b2); r3 = _mm512_mask_add_epi64(a3, 0x44, a3, b3);
    r4 = _mm512_mask_add_epi64(a4, 0x44, a4, b4); r5 = _mm512_mask_add_epi64(a5, 0x44, a5, b5);
    r6 = _mm512_mask_add_epi64(a6, 0x44, a6, b6); r7 = _mm512_mask_add_epi64(a7, 0x44, a7, b7);
    r8 = _mm512_mask_add_epi64(a8, 0x44, a8, b8); 

    /* t = 0 | 2p | 0 | b0 */
    t0 = _mm512_mask_blend_epi64(0x33, vp0, b0); t1 = _mm512_mask_blend_epi64(0x33, vp1, b1); 
    t2 = _mm512_mask_blend_epi64(0x33, vp2, b2); t3 = _mm512_mask_blend_epi64(0x33, vp3, b3); 
    t4 = _mm512_mask_blend_epi64(0x33, vp4, b4); t5 = _mm512_mask_blend_epi64(0x33, vp5, b5); 
    t6 = _mm512_mask_blend_epi64(0x33, vp6, b6); t7 = _mm512_mask_blend_epi64(0x33, vp7, b7); 
    t8 = _mm512_mask_blend_epi64(0x33, vp8, b8);  

    /* r = r - t */
    r0 = _mm512_sub_epi64(r0, t0); r1 = _mm512_sub_epi64(r1, t1);
    r2 = _mm512_sub_epi64(r2, t2); r3 = _mm512_sub_epi64(r3, t3);
    r4 = _mm512_sub_epi64(r4, t4); r5 = _mm512_sub_epi64(r5, t5);
    r6 = _mm512_sub_epi64(r6, t6); r7 = _mm512_sub_epi64(r7, t7);
    r8 = _mm512_sub_epi64(r8, t8); 

    smask = _mm512_srai_epi64(r8, 63);
    
    /* r = r + (2p & smask) */
    r0 = _mm512_add_epi64(r0, _mm512_and_si512(vp0, smask)); 
    r1 = _mm512_add_epi64(r1, _mm512_and_si512(vp1, smask)); 
    r2 = _mm512_add_epi64(r2, _mm512_and_si512(vp2, smask)); 
    r3 = _mm512_add_epi64(r3, _mm512_and_si512(vp3, smask)); 
    r4 = _mm512_add_epi64(r4, _mm512_and_si512(vp4, smask)); 
    r5 = _mm512_add_epi64(r5, _mm512_and_si512(vp5, smask)); 
    r6 = _mm512_add_epi64(r6, _mm512_and_si512(vp6, smask)); 
    r7 = _mm512_add_epi64(r7, _mm512_and_si512(vp7, smask)); 
    r8 = _mm512_add_epi64(r8, _mm512_and_si512(vp8, smask)); 

    /* carry propagation */
    r1 = _mm512_add_epi64(r1, _mm512_srai_epi64(r0, FP52_RADIX)); r0 = _mm512_and_si512(r0, vbmask);
    r2 = _mm512_add_epi64(r2, _mm512_srai_epi64(r1, FP52_RADIX)); r1 = _mm512_and_si512(r1, vbmask);
    r3 = _mm512_add_epi64(r3, _mm512_srai_epi64(r2, FP52_RADIX)); r2 = _mm512_and_si512(r2, vbmask);
    r4 = _mm512_add_epi64(r4, _mm512_srai_epi64(r3, FP52_RADIX)); r3 = _mm512_and_si512(r3, vbmask);
    r5 = _mm512_add_epi64(r5, _mm512_srai_epi64(r4, FP52_RADIX)); r4 = _mm512_and_si512(r4, vbmask);
    r6 = _mm512_add_epi64(r6, _mm512_srai_epi64(r5, FP52_RADIX)); r5 = _mm512_and_si512(r5, vbmask);
    r7 = _mm512_add_epi64(r7, _mm512_srai_epi64(r6, FP52_RADIX)); r6 = _mm512_and_si512(r6, vbmask);
    r8 = _mm512_add_epi64(r8, _mm512_srai_epi64(r7, FP52_RADIX)); r7 = _mm512_and_si512(r7, vbmask);
    r8 = _mm512_and_si512(r8, vbmask);

    r->limb[0]=r0; r->limb[1]=r1; r->limb[2]=r2; r->limb[3]=r3; r->limb[4]=r4;
    r->limb[5]=r5; r->limb[6]=r6; r->limb[7]=r7; r->limb[8]=r8;
}

/* Input format: <0 | a1 | 0 | a0> and <0 | b1 | 0 | b0> */
void fp2_mul_2x4x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b) {
    fp8_52 t1, t2;
    fp8_shufll(&t1, a);                    /* t1 = a1 | a1 | a0 | a0 */
    fp8_perm0220(&t2, b);                  /* t2 = b0 | b1 | b1 | b0 */
    fp8_montgomery_mul(&t1, &t1, &t2);     /* t1 = a1*b0 | a1*b1 | a0*b1 | a0*b0 */
    fp8_permz3z2(&t2, &t1);                /* t2 = 0 | a1b0 | 0 | a1b1 */
    fp8_permz1z0(&t1, &t1);                /* t1 = 0 | a0b1 | 0 | a0b0 */
    fp8_mixaddsub_2x4x1w(r, &t2, &t1);     /* r = a1*b0 - a0*b1 | a0*b0 + a1*b1 */
}

/* ============================================================================
 * 2x2x2 way fp2 mul/sqr
 * ============================================================================ */

/* a = a3 | a2 | a1 | a0 -> a1 | a0 | a1 | a0 */
static void fp4_perm1010(fp4_52 *r, const fp4_52 *a) {
    for (int i = 0; i < 5; i++) {
        r->zmm[i] = _mm512_permutex_epi64(a->zmm[i], 0x44);
    }
}

/* a = a3 | a2 | a1 | a0 -> a3 | a2 | a3 | a2 */
static void fp4_perm3232(fp4_52 *r, const fp4_52 *a) {
    for (int i = 0; i < 5; i++) {
        r->zmm[i] = _mm512_permutex_epi64(a->zmm[i], 0xEE);
    }
}

/* a = a3 | a2 | a1 | a0 -> a1 | a0 | a3 | a2 */
static void fp4_perm1032(fp4_52 *r, const fp4_52 *a) {
    for (int i = 0; i < 5; i++) {
        r->zmm[i] = _mm512_permutex_epi64(a->zmm[i], 0x4E);
    }
}

/* a = a3 | a2 | a1 | a0 -> 0 | 0 | a3 | a2 */
static void fp4_permzz32(fp4_52 *r, const fp4_52 *a) {
    for (int i = 0; i < 5; i++) {
        r->zmm[i] = _mm512_maskz_permutex_epi64(0x33, a->zmm[i], 0xEE);
    }
}

/* Mixed integer addition and subtraction: r = <a1+b1 | a0-b0> */
static void fp4_mixaddsub_2x2x2w(fp4_52 *r, const fp4_52 *a, const fp4_52 *b) {
    fp4_52 sum, diff;
    fp4_sub_mod(&diff, a, b);
    fp4_add_mod(&sum, a, b);
    const __mmask8 M_SUM = 0xCC;  /* lanes 2,3,6,7 -> elements 1 and 3 */
    for (int i = 0; i < 5; i++) {
        r->zmm[i] = _mm512_mask_blend_epi64(M_SUM, diff.zmm[i], sum.zmm[i]);
    }
    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
}

/* Input format: <a1 | a0> and <b1 | b0> */
void fp2_mul_2x2x2w(fp4_52 *r, const fp4_52 *a, const fp4_52 *b) {
    fp4_52 t1, t2, t3;
    fp4_perm1010(&t1, a);                  /* t1 = a0 | a0 */
    fp4_perm3232(&t2, a);                  /* t2 = a1 | a1 */
    fp4_perm1032(&t3, b);                  /* t3 = b0 | b1 */
    fp4_mont_mul(&t1, &t1, b);             /* t1 = a0*b1 | a0*b0 */
    fp4_mont_mul(&t2, &t2, &t3);           /* t2 = a1*b0 | a1*b1 */
    fp4_mixaddsub_2x2x2w(r, &t1, &t2);     /* r = a1*b0 - a0*b1 | a0*b0 + a1*b1 */
}

void fp2_sqr_2x2x2w(fp4_52 *r, const fp4_52 *a) {
    fp4_52 t1, t2;
    fp4_perm1010(&t1, a);                  /* t1 = a0 | a0 */
    fp4_perm1032(&t2, a);                  /* t2 = a0 | a1 */
    fp4_add_mod(&t1, &t1, &t2);            /* t1 = 2a0 | a0 + a1 */
    fp4_permzz32(&t2, a);                  /* t2 = 0 | a1 */
    fp4_sub_mod(&t2, a, &t2);              /* t2 = a1 | a0 - a1 */
    fp4_mont_mul(r, &t1, &t2);             /* r = 2*a0*a1 | (a0+a1)(a0-a1) */
}
