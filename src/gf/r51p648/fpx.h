#ifndef POKE_GF_R51P648_FPX_H
#define POKE_GF_R51P648_FPX_H

#include "fp2.h"
#include "intrinsics.h"
#include <stdbool.h>
#include <stddef.h>

/* Alternating lanes in the packed 4x2 layout. */
static const __mmask8 MASK_LO = 0x55;
static const __mmask8 MASK_HI = 0xAA;

#define FP51_LIMBS          13
#define FP51_RADIX          51
#define FP51_MASK           ((uint64_t)((1ULL << FP51_RADIX) - 1))
#define FP51_VEC_MASK       _mm512_set1_epi64((long long)FP51_MASK)
#define FP51_PACKED_WORDS   ((FP51_LIMBS + 1) / 2)
#define FP51_PRODUCT_LIMBS  (2 * FP51_LIMBS + 1)
#define FP51_FOLD_SHIFT     3
#define FP51_SCALAR_WORDS   11
#define FP51_4Wlimbs        FP51_PACKED_WORDS

typedef struct {
    __m512i limb[FP51_LIMBS];
} fp8_t;

typedef struct {
    __m512i zmm[FP51_PACKED_WORDS];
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
#define Nlimbs 13
#define Radix 51
#define Nbits 648
#define Nbytes 81

typedef uint64_t digit_t;
typedef digit_t fp_vec_t[Nlimbs];

typedef struct fp2_vec_t
{
    fp_vec_t re, im;
} fp2_vec_t;

/* p = 2^192*3^243*5^28*7^2-1, little-endian RADIX-51 limbs. */
static const uint64_t P51[FP51_LIMBS] = {
    0x0007ffffffffffffULL, 0x0007ffffffffffffULL, 0x0007ffffffffffffULL,
    0x00010d7fffffffffULL, 0x0002b4c1ec4e9a44ULL, 0x0006a3c1fe060c95ULL,
    0x0002090caddee869ULL, 0x00051b3b9ae29c0dULL, 0x0004d474f54cc513ULL,
    0x0002a5de1803eeb9ULL, 0x00015188a81d1430ULL, 0x00037e9fc5a6d298ULL,
    0x0000000daf81dcb4ULL
};

static const uint64_t P51_X2[FP51_LIMBS] = {
    0x0007fffffffffffeULL, 0x0007ffffffffffffULL, 0x0007ffffffffffffULL,
    0x00021affffffffffULL, 0x00056983d89d3488ULL, 0x00054783fc0c192aULL,
    0x000412195bbdd0d3ULL, 0x0002367735c5381aULL, 0x0001a8e9ea998a27ULL,
    0x00054bbc3007dd73ULL, 0x0002a311503a2860ULL, 0x0006fd3f8b4da530ULL,
    0x0000001b5f03b968ULL
};

static const uint64_t P51_X4[FP51_LIMBS] = {
    0x0007fffffffffffcULL, 0x0007ffffffffffffULL, 0x0007ffffffffffffULL,
    0x000435ffffffffffULL, 0x0002d307b13a6910ULL, 0x00028f07f8183255ULL,
    0x00002432b77ba1a7ULL, 0x00046cee6b8a7035ULL, 0x000351d3d533144eULL,
    0x00029778600fbae6ULL, 0x00054622a07450c1ULL, 0x0005fa7f169b4a60ULL,
    0x00000036be0772d1ULL
};

static const uint64_t P51_X8[FP51_LIMBS] = {
    0x0007fffffffffff8ULL, 0x0007ffffffffffffULL, 0x0007ffffffffffffULL,
    0x00006bffffffffffULL, 0x0005a60f6274d221ULL, 0x00051e0ff03064aaULL,
    0x000048656ef7434eULL, 0x0000d9dcd714e06aULL, 0x0006a3a7aa66289dULL,
    0x00052ef0c01f75ccULL, 0x00028c4540e8a182ULL, 0x0003f4fe2d3694c1ULL,
    0x0000006d7c0ee5a3ULL
};

/* R_51 = 2^(51*13) mod p. */
static const uint64_t R51[FP51_LIMBS] = {
    0x00000000000095a5ULL, 0x0000000000000000ULL, 0x0000000000000000ULL,
    0x0006cc8000000000ULL, 0x0004a078f18cea7aULL, 0x00008b1dc0c6f858ULL,
    0x0003c9a1320e9b20ULL, 0x0003c16f471db48cULL, 0x0002fdd836d08c3cULL,
    0x0000d3e03b851b6aULL, 0x0001e912b881db88ULL, 0x000464fb82e7b35eULL,
    0x000000074bd7ba9dULL
};

static const uint64_t ONE_51[FP51_LIMBS] = {
    0x00000000000095a5ULL, 0x0000000000000000ULL, 0x0000000000000000ULL,
    0x0006cc8000000000ULL, 0x0004a078f18cea7aULL, 0x00008b1dc0c6f858ULL,
    0x0003c9a1320e9b20ULL, 0x0003c16f471db48cULL, 0x0002fdd836d08c3cULL,
    0x0000d3e03b851b6aULL, 0x0001e912b881db88ULL, 0x000464fb82e7b35eULL,
    0x000000074bd7ba9dULL
};

/* R_51^2 = 2^(2*51*13) mod p. */
static const uint64_t R2_51[FP51_LIMBS] = {
    0x000304e9ff1e4a6aULL, 0x00011e12441f2be2ULL, 0x0004aad801cf677dULL,
    0x000607c10157780bULL, 0x0004badb4421563bULL, 0x000779ba04e11028ULL,
    0x00049fbfc2677c6cULL, 0x0006b2a315449f26ULL, 0x0003a0a3d3e88f78ULL,
    0x00048166dd9ac25aULL, 0x0002de4ba552569cULL, 0x0003e67f1271796cULL,
    0x000000026c0d71c2ULL
};

/* 2^(2*64*11 - 51*13) mod p: converts R_51 values to scalar R_64 values. */
static const uint64_t montRdiv51[FP51_SCALAR_WORDS] = {
    0x2abc7d076958f2c7ULL, 0x00000002569621eeULL, 0x0000000000000000ULL,
    0xf9a042c04e8b1703ULL, 0x599e41ef2cadf632ULL, 0x90f2dc3f652fc715ULL,
    0x6aacb27fcacbe876ULL, 0x3f3ca59a8a245a93ULL, 0xa6aef05635883251ULL,
    0x6d06161774be998bULL, 0x0000000000000097ULL
};

/* 2^(51*13) mod p: converts scalar R_64 values to RADIX-51 Montgomery limbs. */
static const uint64_t montRmul51[FP51_SCALAR_WORDS] = {
    0x00000000000095a5ULL, 0x0000000000000000ULL, 0x0000000000000000ULL,
    0x4a078f18cea7ad99ULL, 0x6c80458ee0637c2cULL, 0xe3b6918f2684c83aULL,
    0xd836d08c3c782de8ULL, 0x069f01dc28db52fdULL, 0x66bc7a44ae2076e2ULL,
    0xbd7ba9d8c9f705cfULL, 0x0000000000000074ULL
};

#define FP51_PRODUCT_HIGH_LIMBS (FP51_PRODUCT_LIMBS - 2)

#define VMACHI51(X, Y, Z) VADD(VMACHI((X), (Y), (Z)), VMACHI(VZERO, (Y), (Z)))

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

void fp8_mul_product(__m512i z[FP51_PRODUCT_LIMBS], const fp8_t *a, const fp8_t *b);
void fp8_montgomery_mul(fp8_t *r, const fp8_t *a, const fp8_t *b);
void fp8_rdc(fp8_t *r, const __m512i in[FP51_PRODUCT_LIMBS]);
void fp8_rdcsgn(fp8_t *r, __m512i z[FP51_PRODUCT_LIMBS]);
void fp4_product_raw(__m512i z[FP51_PRODUCT_LIMBS],
                        __m512i h[FP51_PRODUCT_HIGH_LIMBS],
                        const fp4_t *a, const fp4_t *b);
void fp4_redc(fp4_t *r, const __m512i in[FP51_PRODUCT_LIMBS]);
void fp4_rdcsgn(fp4_t *r, __m512i z[FP51_PRODUCT_LIMBS]);
void fp4_mont_mul(fp4_t *r, const fp4_t *a, const fp4_t *b);
void fp4_add_raw(fp4_t *r, const fp4_t *a, const fp4_t *b);
__mmask8 fp4_sub_raw(fp4_t *r, const fp4_t *a, const fp4_t *b);

static inline void
mp8_add(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    __m512i c = VZERO;

    for (int i = 0; i < FP51_LIMBS; i++) {
        __m512i t = VADD(VADD(a->limb[i], b->limb[i]), c);
        r->limb[i] = VAND(t, FP51_VEC_MASK);
        c = VSHR(t, FP51_RADIX);
    }
}

static inline void
mp8_add_const(fp8_t *r, const fp8_t *a, const uint64_t cst[FP51_LIMBS])
{
    __m512i c = VZERO;

    for (int i = 0; i < FP51_LIMBS; i++) {
        __m512i t = VADD(VADD(a->limb[i], VSET1(cst[i])), c);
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

#endif /* POKE_GF_R51P648_FPX_H */
