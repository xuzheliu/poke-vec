#ifndef POKE_GF_R51P431_FPX_H
#define POKE_GF_R51P431_FPX_H

#include "fp2.h"
#include "intrinsics.h"
#include <stdbool.h>
#include <stddef.h>

/* Alternating lanes in the packed 4x2 layout. */
static const __mmask8 MASK_LO = 0x55;
static const __mmask8 MASK_HI = 0xAA;

#define FP51_LIMBS   9
#define FP51_RADIX   51
#define FP51_MASK    ((uint64_t)((1ULL << FP51_RADIX) - 1))
#define FP51_VEC_MASK _mm512_set1_epi64((long long)FP51_MASK)
#define FP51_PACKED_WORDS ((FP51_LIMBS + 1) / 2)
#define FP51_PRODUCT_LIMBS (2 * FP51_LIMBS + 1)
#define FP51_4Wlimbs 4

typedef struct {
    __m512i limb[FP51_LIMBS];
} fp8_t;

typedef struct {
    __m512i zmm[5];
} fp4_t;

typedef struct vfp2_t
{
    fp8_t re;
    fp8_t im;
} vfp2_t;

#define sspint int64_t
#define spint uint64_t
#define dpint __uint128_t
#define sdpint __int128_t
#define Wordlength 64
#define Nlimbs 9
#define Radix 51
#define Nbits 431
#define Nbytes 54

typedef uint64_t digit_t;
typedef digit_t fp_vec_t[Nlimbs];

typedef struct fp2_vec_t
{
    fp_vec_t re, im;
} fp2_vec_t;

/* p = 2^129*3^164*5^18-1, little-endian RADIX-51 limbs. */
static const uint64_t P51[9] = {
    0x0007ffffffffffffULL,
    0x0007ffffffffffffULL,
    0x0007da5147ffffffULL,
    0x0004e81e9a359f32ULL,
    0x0007ef3ecff19309ULL,
    0x000727f5d5b228eeULL,
    0x0004f14345e955bfULL,
    0x0000c03486309233ULL,
    0x00000000006a0bf4ULL
};

static const uint64_t P51_X2[9] = {
    0x0007fffffffffffeULL,
    0x0007ffffffffffffULL,
    0x0007b4a28fffffffULL,
    0x0001d03d346b3e65ULL,
    0x0007de7d9fe32613ULL,
    0x00064febab6451ddULL,
    0x0001e2868bd2ab7fULL,
    0x000180690c612467ULL,
    0x0000000000d417e8ULL
};

static const uint64_t P51_X4[9] = {
    0x0007fffffffffffcULL,
    0x0007ffffffffffffULL,
    0x000769451fffffffULL,
    0x0003a07a68d67ccbULL,
    0x0007bcfb3fc64c26ULL,
    0x00049fd756c8a3bbULL,
    0x0003c50d17a556ffULL,
    0x000300d218c248ceULL,
    0x0000000001a82fd0ULL
};

static const uint64_t P51_X8[9] = {
    0x0007fffffffffff8ULL,
    0x0007ffffffffffffULL,
    0x0006d28a3fffffffULL,
    0x000740f4d1acf997ULL,
    0x000779f67f8c984cULL,
    0x00013faead914777ULL,
    0x00078a1a2f4aadffULL,
    0x000601a43184919cULL,
    0x0000000003505fa0ULL
};

/* R_51 = 2^(51*9) mod p. */
static const uint64_t R51[9] = {
    0x000000000134fef75ULL,
    0x00000000000000000ULL,
    0x00021ea218000000ULL,
    0x0001c6ae8c7b982bULL,
    0x0002eab257b31628ULL,
    0x00030f1fa2c39c00ULL,
    0x0005099d8117160bULL,
    0x00041ae060a42f82ULL,
    0x000000000043c03dULL
};

static const uint64_t ONE_51[9] = {
    0x000000000134fef75ULL,
    0x00000000000000000ULL,
    0x00021ea218000000ULL,
    0x0001c6ae8c7b982bULL,
    0x0002eab257b31628ULL,
    0x00030f1fa2c39c00ULL,
    0x0005099d8117160bULL,
    0x00041ae060a42f82ULL,
    0x000000000043c03dULL
};

/* R_51^2 = 2^(2*51*9) mod p. */
static const uint64_t R2_51[9] = {
    0x00071cbdd92e8806ULL,
    0x000223c69f9831f8ULL,
    0x00042b0df86c1ecbULL,
    0x00010a23471ef3f8ULL,
    0x00028c25e24f1de2ULL,
    0x00035458e6eb15ceULL,
    0x00006a373b89d9fbULL,
    0x0006cefa1fcf4fe7ULL,
    0x00000000005e95ceULL
};

/* 2^437: converts R_51=2^459 Montgomery values to scalar R_64=2^448 via fp_mul. */
static const uint64_t montRdiv51[7] = {
    0x000000000000004dULL,
    0x0000000000000000ULL,
    0x973bbe3b54d56356ULL,
    0xd0a1b7456c61bc5dULL,
    0xd5207d875cb4d80eULL,
    0x6c80cf2dbb0fe344ULL,
    0x00001a6794c60674ULL
};

/* 2^459 mod p: converts scalar R_64=2^448 values to RADIX-51 Montgomery limbs. */
static const uint64_t montRmul51[7] = {
    0x00000000134fef75ULL,
    0x0000000000000000ULL,
    0x5d18f7305687a886ULL,
    0x2eab257b3162838dULL,
    0x582d878fd161ce00ULL,
    0x1485f0542676045cULL,
    0x000043c03d835c0cULL
};

#define FP51_PRODUCT_HIGH_LIMBS (FP51_PRODUCT_LIMBS - 2)

/*
 * AVX-512IFMA splits products at bit 52.  RADIX-51 high halves therefore carry
 * one extra factor of two when they are added into the next 51-bit limb.
 */
#define VMACHI51(X, Y, Z) VADD(VMACHI((X), (Y), (Z)), VMACHI(VZERO, (Y), (Z)))

/* P431 vector field arithmetic. Implementations: fp431.c and fp2.c. */

/* Carry both halves together, then propagate the low-to-high carry.
 * Return the final borrow in both lanes of each field element.  All active
 * output limbs are normalized; the unused high lane of the last word is zero.
 * The signed accumulators must fit int64_t and the input value lies in (-R,R).
 */
static inline __mmask8
fp4_carry_complete(fp4_t *r)
{
    const int last = FP51_PACKED_WORDS - 1;
    r->zmm[last] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[last]);
    for (int i = 0; i < last; i++) {
        const __m512i carry = VSRA(r->zmm[i], FP51_RADIX);
        r->zmm[i] = VAND(r->zmm[i], FP51_VEC_MASK);
        r->zmm[i + 1] = VADD(r->zmm[i + 1], carry);
    }
    const __m512i cross = VSHUF(VSRA(r->zmm[last], FP51_RADIX), 0x4E);
    r->zmm[last] = VMAND(r->zmm[last], MASK_LO, r->zmm[last], FP51_VEC_MASK);
    r->zmm[0] = VMADD(r->zmm[0], MASK_HI, r->zmm[0], cross);
    for (int i = 0; i < last; i++) {
        const __m512i carry = VSRA(r->zmm[i], FP51_RADIX);
        r->zmm[i] = VMAND(r->zmm[i], MASK_HI, r->zmm[i], FP51_VEC_MASK);
        r->zmm[i + 1] = VMADD(r->zmm[i + 1], MASK_HI, r->zmm[i + 1], carry);
    }
    const __mmask8 borrow = _mm512_cmp_epi64_mask(r->zmm[last], VZERO, _MM_CMPINT_LT) & MASK_HI;
    r->zmm[last] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[last]);
    return borrow | (borrow >> 1);
}

void
fp8_mul_product(__m512i z[FP51_PRODUCT_LIMBS], const fp8_t *a, const fp8_t *b);
void
fp8_montgomery_mul(fp8_t *r, const fp8_t *a, const fp8_t *b);
void
fp8_rdc(fp8_t *r, const __m512i in[FP51_PRODUCT_LIMBS]);
void
fp8_rdcsgn(fp8_t *r, __m512i z[FP51_PRODUCT_LIMBS]);
void
fp4_product_raw(__m512i z[FP51_PRODUCT_LIMBS],
                  __m512i h[FP51_PRODUCT_HIGH_LIMBS],
                  const fp4_t *a, const fp4_t *b);
void
fp4_redc(fp4_t *r, __m512i z[FP51_PRODUCT_LIMBS]);
void
fp4_rdcsgn(fp4_t *r, __m512i z[FP51_PRODUCT_LIMBS]);
void
fp4_mont_mul(fp4_t *r, const fp4_t *a, const fp4_t *b);

static inline void
fp8_cond_sub_const(fp8_t *r, const fp8_t *a, const uint64_t cst[FP51_LIMBS])
{
    __m512i c = VZERO;
    __m512i t[FP51_LIMBS];

    for (int i = 0; i < FP51_LIMBS; i++) {
        t[i] = VSUB(VSUB(a->limb[i], VSET1(cst[i])), c);
        c = VSHR(t[i], 63);
    }

    const __mmask8 smask = _mm512_cmpeq_epi64_mask(c, VZERO);
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = VAND(VMBLEND(smask, a->limb[i], t[i]), FP51_VEC_MASK);
    }
}

static inline void
mp8_add(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    const __m512i mask = FP51_VEC_MASK;
    __m512i c = VZERO;

    for (int i = 0; i < FP51_LIMBS; i++) {
        __m512i t = VADD(a->limb[i], b->limb[i]);  // t = ai + bi + c
        t = VADD(t, c);
        r->limb[i] = VAND(t, mask);                // r_i = t mod 2^51
        c = VSHR(t, FP51_RADIX);                   // c = t / 2^51
    }
}

static inline void
mp8_add_const(fp8_t *r, const fp8_t *a, const uint64_t cst[FP51_LIMBS])
{
    __m512i c = VZERO;

    for (int i = 0; i < FP51_LIMBS; i++) {
        __m512i t = VADD(a->limb[i], VSET1(cst[i]));
        t = VADD(t, c);
        r->limb[i] = VAND(t, FP51_VEC_MASK);
        c = VSHR(t, FP51_RADIX);
    }
}

static inline void
mp8_sub_noborrow(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    __m512i c = VZERO;

    for (int i = 0; i < FP51_LIMBS; i++) {
        const __m512i t = VSUB(VSUB(a->limb[i], b->limb[i]), c);
        c = VSHR(t, 63);
        r->limb[i] = VAND(t, FP51_VEC_MASK);
    }
}

/* Carried inputs and bias C with 0 <= a + C - b < R. Each signed
 * accumulator is in [-2^51, 2^52), so arithmetic shift propagates both
 * carry and borrow in one pass. Fully carried output; r may alias a/b. */
static inline void
fp8_sub_add_const(fp8_t *r, const fp8_t *a, const fp8_t *b,
                  const uint64_t bias[FP51_LIMBS])
{
    __m512i carry = VZERO;

    for (int i = 0; i < FP51_LIMBS; i++) {
        const __m512i t = VADD(VSUB(VADD(a->limb[i], VSET1(bias[i])),
                                    b->limb[i]), carry);
        carry = VSRA(t, FP51_RADIX);
        r->limb[i] = VAND(t, FP51_VEC_MASK);
    }
}

static inline void
fp8_sub_add2p(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    fp8_sub_add_const(r, a, b, P51_X2);
}

static inline void
fp4_add_raw(fp4_t *r, const fp4_t *a, const fp4_t *b)
{
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        r->zmm[i] = VADD(a->zmm[i], b->zmm[i]);
    }
    (void)fp4_carry_complete(r);
}

static inline __mmask8
fp4_sub_raw(fp4_t *r, const fp4_t *a, const fp4_t *b)
{
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        r->zmm[i] = VSUB(a->zmm[i], b->zmm[i]);
    }
    return fp4_carry_complete(r);
}

void fp2_add_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_sub_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_mul_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_mul_8x1x1w_2rdc(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_sqr_8x1x1w(vfp2_t *r, const vfp2_t *a);
void fp2_add_8x1x1w_raw(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_sub_8x1x1w_add2p(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_sub_8x1x1w_add4p(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);

void fp2_add_4x2x1w(fp8_t *r, const fp8_t *a, const fp8_t *b);
void fp2_sub_4x2x1w(fp8_t *r, const fp8_t *a, const fp8_t *b);
void fp2_mul_4x2x1w(fp8_t *r, const fp8_t *a, const fp8_t *b);
void fp2_mul_4x2x1w_1rdc(fp8_t *r, const fp8_t *a, const fp8_t *b);
void fp2_sqr_4x2x1w(fp8_t *r, const fp8_t *a);
void fp2_sub_4x2x1w_add4p(fp8_t *r, const fp8_t *a, const fp8_t *b);

void fp2_add_2x4x1w(fp8_t *r, const fp8_t *a, const fp8_t *b);
void fp2_sub_2x4x1w(fp8_t *r, const fp8_t *a, const fp8_t *b);
void fp2_mul_2x4x1w(fp8_t *r, const fp8_t *a, const fp8_t *b);
void fp2_sqr_2x4x1w(fp8_t *r, const fp8_t *a);
void fp2_sub_2x4x1w_add4p(fp8_t *r, const fp8_t *a, const fp8_t *b);

/* Components <4p with limbs <2^52, including the curve's partial carries.
 * Output components are fully carried and <2p, with zero padding. Both
 * operations support output/input aliasing. P863 reduces one multiplication
 * input modulo 2p, or corrects the square output, to establish this range.
 */
void fp2_mul_2x2x2w(fp4_t *r, const fp4_t *a, const fp4_t *b);
void fp2_sqr_2x2x2w(fp4_t *r, const fp4_t *a);

/* Vector layout boundaries only. Scalar arithmetic uses fp_t/fp2_t. */

void mp_51to64(fp_t *dst, const fp_vec_t *src);
void mp_64to51(fp_vec_t *dst, const fp_t *src);
void fp2_51to64(fp2_t *dst, const fp2_vec_t *src);
void fp2_64to51(fp2_vec_t *dst, const fp2_t *src);

uint32_t fp2_vec_is_zero(const fp2_vec_t *x);
void fp2_vec_select(fp2_vec_t *x, const fp2_vec_t *a, const fp2_vec_t *b, uint32_t ctl);
/* Carry and canonicalize components whose carried value is below 3p. */
void fp2_vec_normalize(fp2_vec_t *x);

#endif /* POKE_GF_R51P431_FPX_H */
