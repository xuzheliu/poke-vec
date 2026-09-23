#ifndef POKE_GF_R51P863_FPX_H
#define POKE_GF_R51P863_FPX_H

#include "fp2.h"
#include "intrinsics.h"
#include <stdbool.h>
#include <stddef.h>

/* Alternating lanes in the packed 4x2 layout. */
static const __mmask8 MASK_LO = 0x55;
static const __mmask8 MASK_HI = 0xAA;

#define FP51_LIMBS          17
#define FP51_RADIX          51
#define FP51_MASK           ((uint64_t)((1ULL << FP51_RADIX) - 1))
#define FP51_VEC_MASK       _mm512_set1_epi64((long long)FP51_MASK)
#define FP51_PACKED_WORDS   ((FP51_LIMBS + 1) / 2)
#define FP51_PRODUCT_LIMBS  (2 * FP51_LIMBS + 1)
#define FP51_FOLD_SHIFT     5
#define FP51_SCALAR_WORDS   14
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
#define Nlimbs 17
#define Radix 51
#define Nbits 863
#define Nbytes 108

typedef uint64_t digit_t;
typedef digit_t fp_vec_t[Nlimbs];

typedef struct fp2_vec_t
{
    fp_vec_t re, im;
} fp2_vec_t;

/* p = 2^256*3^324*5^36*547-1, little-endian RADIX-51 limbs. */
static const uint64_t P51[FP51_LIMBS] = {
    0x0007ffffffffffffULL, 0x0007ffffffffffffULL, 0x0007ffffffffffffULL,
    0x0007ffffffffffffULL, 0x0007ffffffffffffULL, 0x000696d5ae4139c5ULL,
    0x0006b85a234e7a0cULL, 0x0000ee95f0489108ULL, 0x00013d926e7814ccULL,
    0x0006e1a75fa68efaULL, 0x0003f17f1470d1fcULL, 0x0000205802c0952fULL,
    0x00021904444282a1ULL, 0x0001eec3a91a8626ULL, 0x00018bde2bec052cULL,
    0x0000a2464109c2baULL, 0x00004a2a22b7507cULL
};

static const uint64_t P51_X2[FP51_LIMBS] = {
    0x0007fffffffffffeULL, 0x0007ffffffffffffULL, 0x0007ffffffffffffULL,
    0x0007ffffffffffffULL, 0x0007ffffffffffffULL, 0x00052dab5c82738bULL,
    0x000570b4469cf419ULL, 0x0001dd2be0912211ULL, 0x00027b24dcf02998ULL,
    0x0005c34ebf4d1df4ULL, 0x0007e2fe28e1a3f9ULL, 0x000040b005812a5eULL,
    0x0004320888850542ULL, 0x0003dd8752350c4cULL, 0x000317bc57d80a58ULL,
    0x0001448c82138574ULL, 0x00009454456ea0f8ULL
};

static const uint64_t P51_X4[FP51_LIMBS] = {
    0x0007fffffffffffcULL, 0x0007ffffffffffffULL, 0x0007ffffffffffffULL,
    0x0007ffffffffffffULL, 0x0007ffffffffffffULL, 0x00025b56b904e717ULL,
    0x0002e1688d39e833ULL, 0x0003ba57c1224423ULL, 0x0004f649b9e05330ULL,
    0x0003869d7e9a3be8ULL, 0x0007c5fc51c347f3ULL, 0x000081600b0254bdULL,
    0x00006411110a0a84ULL, 0x0007bb0ea46a1899ULL, 0x00062f78afb014b0ULL,
    0x0002891904270ae8ULL, 0x000128a88add41f0ULL
};

static const uint64_t P51_X8[FP51_LIMBS] = {
    0x0007fffffffffff8ULL, 0x0007ffffffffffffULL, 0x0007ffffffffffffULL,
    0x0007ffffffffffffULL, 0x0007ffffffffffffULL, 0x0004b6ad7209ce2fULL,
    0x0005c2d11a73d066ULL, 0x000774af82448846ULL, 0x0001ec9373c0a660ULL,
    0x00070d3afd3477d1ULL, 0x00078bf8a3868fe6ULL, 0x000102c01604a97bULL,
    0x0000c82222141508ULL, 0x0007761d48d43132ULL, 0x00045ef15f602961ULL,
    0x00051232084e15d1ULL, 0x0002515115ba83e0ULL
};

/* R_51 = 2^(51*17) mod p. */
static const uint64_t R51[FP51_LIMBS] = {
    0x000000000000001bULL, 0x0000000000000000ULL, 0x0000000000000000ULL,
    0x0000000000000000ULL, 0x0000000000000000ULL, 0x000617769f1ee81eULL,
    0x00028e7e46b920a5ULL, 0x0006d62fa858b411ULL, 0x0006818e5955ce78ULL,
    0x00063358e96eeb9dULL, 0x00058798d819da54ULL, 0x000496b7b5b043fdULL,
    0x00075c8cccfc3904ULL, 0x0003d15d2a33d9f6ULL, 0x00063f915e1b7455ULL,
    0x0006e29723f8765cULL, 0x00002d8e56aa82e9ULL
};

static const uint64_t ONE_51[FP51_LIMBS] = {
    0x000000000000001bULL, 0x0000000000000000ULL, 0x0000000000000000ULL,
    0x0000000000000000ULL, 0x0000000000000000ULL, 0x000617769f1ee81eULL,
    0x00028e7e46b920a5ULL, 0x0006d62fa858b411ULL, 0x0006818e5955ce78ULL,
    0x00063358e96eeb9dULL, 0x00058798d819da54ULL, 0x000496b7b5b043fdULL,
    0x00075c8cccfc3904ULL, 0x0003d15d2a33d9f6ULL, 0x00063f915e1b7455ULL,
    0x0006e29723f8765cULL, 0x00002d8e56aa82e9ULL
};

/* R_51^2 = 2^(2*51*17) mod p. */
static const uint64_t R2_51[FP51_LIMBS] = {
    0x00018567c6c72b26ULL, 0x0004eeb7c5dba60eULL, 0x0000df427ecb4c2aULL,
    0x000597255cb26430ULL, 0x00077ef855151cb5ULL, 0x000481fee4686994ULL,
    0x0001534302a7a12dULL, 0x00030dc417e2fe83ULL, 0x0001613debbbd5b1ULL,
    0x000078ce084cc1c3ULL, 0x0007cfadcf4061dbULL, 0x00019ba0af87b383ULL,
    0x00029bc2bb0b51b6ULL, 0x000422d0676bc4e8ULL, 0x00034a5e3b1b8594ULL,
    0x000226d7346650c7ULL, 0x00003a2ba9b79d91ULL
};

/* 2^(2*64*14 - 51*17) mod p: converts R_51 values to scalar R_64 values. */
static const uint64_t montRdiv51[FP51_SCALAR_WORDS] = {
    0x6e74ff65eeaf2b1bULL, 0x0000000000000000ULL, 0x0000000000000000ULL,
    0x0000000000000000ULL, 0x05e2b5e38c08530fULL, 0x6da80cbf80954a15ULL,
    0x31813ec289f3e612ULL, 0xed50493de7aa642aULL, 0xb5274555e3ce6a16ULL,
    0x59c91f53ecde0d3cULL, 0x5f0d7e8c514aa7d1ULL, 0x395a432ad7d9aa21ULL,
    0x0fc394e881e8fe3bULL, 0x000000002174b725ULL
};

/* 2^(51*17) mod p: converts scalar R_64 values to RADIX-51 Montgomery limbs. */
static const uint64_t montRmul51[FP51_SCALAR_WORDS] = {
    0x000000000000001bULL, 0x0000000000000000ULL, 0x0000000000000000ULL,
    0x0000000000000000ULL, 0x82970bbb4f8f740fULL, 0x0b16822a39f91ae4ULL,
    0x8e5955ce78dac5f5ULL, 0x319ac74b775cee81ULL, 0x87fb61e636067695ULL,
    0xcfc390492d6f6b60ULL, 0xae9519ecfb75c8ccULL, 0x98fe45786dd155e8ULL,
    0x82e9dc52e47f0ecbULL, 0x000000002d8e56aaULL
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
/* Both multiplication implementations accept normalized components <4p and
 * return components <2p. r==a and r==b are supported.
 * The signed real product lies in (-16p^2,16p^2), while the imaginary sum
 * is <32p^2. With R=2^867>27p, the latter needs a final 2p subtraction.
 * Asymmetric <6p times <2p inputs satisfy the same output bound. */
void fp2_mul_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_mul_8x1x1w_2rdc(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
/* Squaring accepts normalized components <8p, returning re<p and im<2p.
 * R=2^867>27p: (x+y)(x-y+8p)<144p^2, so REDC<7p. The 4p,2p,p
 * corrections in fp8_montgomery_mul are required for this wider input range.
 * r==a is supported. This bound does not extend to general Fp2 multiplication. */
void fp2_sqr_8x1x1w(vfp2_t *r, const vfp2_t *a);
void fp2_add_8x1x1w_raw(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_sub_8x1x1w_add2p(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_sub_8x1x1w_add4p(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);

void fp2_add_4x2x1w(fp8_t *r, const fp8_t *a, const fp8_t *b);
void fp2_sub_4x2x1w(fp8_t *r, const fp8_t *a, const fp8_t *b);
/* Same multiplication ranges and aliasing guarantees as fp2_mul_8x1x1w. */
void fp2_mul_4x2x1w(fp8_t *r, const fp8_t *a, const fp8_t *b);
void fp2_mul_4x2x1w_1rdc(fp8_t *r, const fp8_t *a, const fp8_t *b);
/* Same component ranges and aliasing guarantee as fp2_sqr_8x1x1w. */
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

#endif /* POKE_GF_R51P863_FPX_H */
