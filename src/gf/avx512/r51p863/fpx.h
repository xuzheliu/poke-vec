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

static const uint64_t P51_X3[FP51_LIMBS] = {
    0x0007fffffffffffdULL, 0x0007ffffffffffffULL, 0x0007ffffffffffffULL,
    0x0007ffffffffffffULL, 0x0007ffffffffffffULL, 0x0003c4810ac3ad51ULL,
    0x0004290e69eb6e26ULL, 0x0002cbc1d0d9b31aULL, 0x0003b8b74b683e64ULL,
    0x0004a4f61ef3aceeULL, 0x0003d47d3d5275f6ULL, 0x000061080841bf8eULL,
    0x00064b0cccc787e3ULL, 0x0005cc4afb4f9272ULL, 0x0004a39a83c40f84ULL,
    0x0001e6d2c31d482eULL, 0x0000de7e6825f174ULL
};

static const uint64_t P51_X6[FP51_LIMBS] = {
    0x0007fffffffffffaULL, 0x0007ffffffffffffULL, 0x0007ffffffffffffULL,
    0x0007ffffffffffffULL, 0x0007ffffffffffffULL, 0x0007890215875aa3ULL,
    0x0000521cd3d6dc4cULL, 0x00059783a1b36635ULL, 0x0007716e96d07cc8ULL,
    0x000149ec3de759dcULL, 0x0007a8fa7aa4ebedULL, 0x0000c21010837f1cULL,
    0x00049619998f0fc6ULL, 0x00039895f69f24e5ULL, 0x0001473507881f09ULL,
    0x0003cda5863a905dULL, 0x0001bcfcd04be2e8ULL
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


void fp8_mul_product(__m512i z[FP51_PRODUCT_LIMBS], const fp8_t *a, const fp8_t *b);
/* Nonnegative product <=144p^2, carried operands <R; output <7p.
 * No conditional subtraction. Exact input/output aliasing is supported.
 * If the product <pR (in particular, both inputs <2p), output <2p.
 * Fp2/curve callers establish any narrower range they require. */
void fpmul_mont_8x1w(fp8_t *r, const fp8_t *a, const fp8_t *b);
/* REDC of a nonnegative integer represented by product/subtraction columns.
 * Columns may be signed: arithmetic carries must be preserved throughout.
 * Require T/R+p<R and columns without int64 overflow. Output <T/R+p;
 * callers enforce their required final range. */
void fp8_rdc(fp8_t *r, const __m512i in[FP51_PRODUCT_LIMBS]);
/* Signed REDC: T>=-pR. Add pR exactly when T<0; let U be that
 * nonnegative integer. Require U/R+p<R and signed columns without int64
 * overflow. Output is carried and <U/R+p; in particular |T|<pR gives <2p. */
void fp8_rdcsgn(fp8_t *r, __m512i z[FP51_PRODUCT_LIMBS]);
void fp4_product_raw(__m512i z[FP51_PRODUCT_LIMBS],
                        __m512i h[FP51_PRODUCT_HIGH_LIMBS],
                        const fp4_t *a, const fp4_t *b);
/* Same integer bounds as fp8_rdc; nonnegative raw product columns.
 * Packed outputs are fully carried, with zero padding. */
void fp4_redc(fp4_t *r, const __m512i in[FP51_PRODUCT_LIMBS]);
/* Same signed integer bounds as fp8_rdcsgn, with zero packed padding. */
void fp4_rdcsgn(fp4_t *r, __m512i z[FP51_PRODUCT_LIMBS]);
void fp4_mont_mul(fp4_t *r, const fp4_t *a, const fp4_t *b);
void mp_add4x2w(fp4_t *r, const fp4_t *a, const fp4_t *b);
__mmask8 mp_sub4x2w(fp4_t *r, const fp4_t *a, const fp4_t *b);


/* Carried components a<Ap,b<Bp, A,B<=12 and AB<=24; no conditional
 * output subtraction. R=2^867, rho=R/p=27.6142555167. Output re<2p and
 * im<(1+2AB/rho)p<3p. Either input may alias output.
 * For separate component bounds (Ar,Ai)p and (Br,Bi)p, re<2p follows
 * from max(Ar*Br,Ai*Bi)<rho and im<2p from Ar*Bi+Ai*Br<rho.
 * The 8x1 layout also needs (Ar+Ai)p<R and (Br+Bi)p<R for Karatsuba.
 * Callers carry these natural bounds to the next operation or reduce there.
 * Correlated curve operands may exceed AB=24: carried component sums must
 * remain <R, every component product <=144p^2, and ac-bd>=-pR. For such
 * callers the signed/unsigned REDC bounds above replace the <2p/<3p bounds;
 * the caller must prove its output range and the subsequent loop invariant. */
void fp2_mul_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
/* Comparison implementation with carried a<Ap,b<Bp, A,B<=4.
 * No output subtraction: re<2p, im<(1+2AB/rho)p<3p.
 * Outputs are fully carried; either input may alias output. */
void fp2_mul_8x1x1w_2rdc(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
/* Carried components <=Kp, K=8/4/2 for the respective entries below.
 * Bias Kp gives real numerator <=9K^2*p^2/4 and imaginary <=2K^2*p^2.
 * No conditional subtraction: output re<(1+9K^2/(4rho))p,
 * im<(1+2K^2/rho)p, rho=R/p. Thus K=8 gives re<6.215p,im<5.636p;
 * K=4 gives re<2.304p,im<2.159p; K=2 gives both <2p.
 * Output limbs are carried. Exact input/output aliasing is supported. */
void fp2_sqr_8x1x1w(vfp2_t *r, const vfp2_t *a);
void fp2_sqr4p_8x1x1w(vfp2_t *r, const vfp2_t *a);
void fp2_sqr2p_8x1x1w(vfp2_t *r, const vfp2_t *a);
/* Carried components <=6p; real bias 6p. The unsigned numerators are
 * (ar+ai)(ar-ai+6p) and 2ar*ai, giving re<(1+81/rho)p, im<(1+72/rho)p.
 * With ar<=5p, ai<=5p, output bounds are
 * re<(1+64/rho)p and im<(1+50/rho)p. No conditional subtraction. */
void fp2_sqr6p_8x1x1w(vfp2_t *r, const vfp2_t *a);
/* Integer component sums and fixed-bias differences, without reduction.
 * Inputs are carried and each result must lie in [0,R). Subtract requires
 * 0<=a-b+kp<R for its stated k. Outputs are carried; exact aliases work.
 * Packed 4x2/2x4 callers use mp_add8x1w/mp_subadd8x1w directly. */
void mp2_add_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void mp2_subadd2p_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
/* Separate fixed biases for the two components; each integer result must
 * lie in [0,R). Outputs are carried; exact input/output aliases are allowed. */
void mp2_subadd_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b,
                       const uint64_t real_bias[FP51_LIMBS],
                       const uint64_t imag_bias[FP51_LIMBS]);
void mp2_subadd4p_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);

/* Same multiplication ranges and aliasing guarantees as fp2_mul_8x1x1w. */
void fp2_mul_4x2x1w(fp8_t *r, const fp8_t *a, const fp8_t *b);
/* Same <4p inputs, natural component bounds and aliasing contract as
 * fp2_mul_8x1x1w_2rdc; no output subtraction. */
void fp2_mul_4x2x1w_1rdc(fp8_t *r, const fp8_t *a, const fp8_t *b);
/* Same component ranges and aliasing guarantee as fp2_sqr_8x1x1w. */
void fp2_sqr_4x2x1w(fp8_t *r, const fp8_t *a);
void fp2_sqr4p_4x2x1w(fp8_t *r, const fp8_t *a);
void fp2_sqr2p_4x2x1w(fp8_t *r, const fp8_t *a);

/* Carried components a<Ap,b<Bp, A,B<=12 and AB<=24; square inputs <4p.
 * Each component product is <pR, so REDC is <2p before mixed add/sub.
 * Output re=REDC(ac)-REDC(bd)+2p, im=REDC(ad)+REDC(bc), both <4p.
 * More tightly, re<(3+AB/rho)p and im<(2+2AB/rho)p. No conditional
 * subtraction; outputs are carried with zero inactive lanes.
 * Either input may exactly alias output. */
void fp2_mul_2x4x1w(fp8_t *r, const fp8_t *a, const fp8_t *b);
void fp2_sqr_2x4x1w(fp8_t *r, const fp8_t *a);

/* Multiply: components a<Ap,b<Bp, A,B<=12, AB<=24; limbs <2^52,
 * including partial carries. No input/output contraction: re<2p and
 * im<(1+2AB/rho)p<3p. Component bounds obey the main M contract above.
 * Square: components <4p, bias 4p; re<(1+36/rho)p, im<(1+32/rho)p.
 * Outputs are fully carried with zero padding; either input may alias. */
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

/* Inline arithmetic kernels. */

/* Carry both halves together, then propagate the low-to-high carry.
 * Return the final borrow in both lanes of each field element.  All active
 * output limbs are normalized; the unused high lane of the last word is zero.
 * The signed accumulators must fit int64_t and the input value lies in (-R,R).
 */
/* Normalize an existing signed packed accumulator; no new operands
 * are added and no reduction modulo p is performed. Cross-half carry and
 * final borrow are shared by packed add/sub and formula-local accumulators. */
static inline __mmask8
mp_carry4x2w(fp4_t *r)
{
    __m512i carry;

    const int last = FP51_PACKED_WORDS - 1;
    r->zmm[last] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[last]);
    carry = VSRA(r->zmm[0], FP51_RADIX);
    r->zmm[0] = VAND(r->zmm[0], FP51_VEC_MASK);
    r->zmm[1] = VADD(r->zmm[1], carry);
    carry = VSRA(r->zmm[1], FP51_RADIX);
    r->zmm[1] = VAND(r->zmm[1], FP51_VEC_MASK);
    r->zmm[2] = VADD(r->zmm[2], carry);
    carry = VSRA(r->zmm[2], FP51_RADIX);
    r->zmm[2] = VAND(r->zmm[2], FP51_VEC_MASK);
    r->zmm[3] = VADD(r->zmm[3], carry);
    carry = VSRA(r->zmm[3], FP51_RADIX);
    r->zmm[3] = VAND(r->zmm[3], FP51_VEC_MASK);
    r->zmm[4] = VADD(r->zmm[4], carry);
    carry = VSRA(r->zmm[4], FP51_RADIX);
    r->zmm[4] = VAND(r->zmm[4], FP51_VEC_MASK);
    r->zmm[5] = VADD(r->zmm[5], carry);
    carry = VSRA(r->zmm[5], FP51_RADIX);
    r->zmm[5] = VAND(r->zmm[5], FP51_VEC_MASK);
    r->zmm[6] = VADD(r->zmm[6], carry);
    carry = VSRA(r->zmm[6], FP51_RADIX);
    r->zmm[6] = VAND(r->zmm[6], FP51_VEC_MASK);
    r->zmm[7] = VADD(r->zmm[7], carry);
    carry = VSRA(r->zmm[7], FP51_RADIX);
    r->zmm[7] = VAND(r->zmm[7], FP51_VEC_MASK);
    r->zmm[8] = VADD(r->zmm[8], carry);
    const __m512i cross = VSHUF(VSRA(r->zmm[last], FP51_RADIX), 0x4E);
    r->zmm[last] = VMAND(r->zmm[last], MASK_LO, r->zmm[last], FP51_VEC_MASK);
    r->zmm[0] = VMADD(r->zmm[0], MASK_HI, r->zmm[0], cross);
    carry = VSRA(r->zmm[0], FP51_RADIX);
    r->zmm[0] = VMAND(r->zmm[0], MASK_HI, r->zmm[0], FP51_VEC_MASK);
    r->zmm[1] = VMADD(r->zmm[1], MASK_HI, r->zmm[1], carry);
    carry = VSRA(r->zmm[1], FP51_RADIX);
    r->zmm[1] = VMAND(r->zmm[1], MASK_HI, r->zmm[1], FP51_VEC_MASK);
    r->zmm[2] = VMADD(r->zmm[2], MASK_HI, r->zmm[2], carry);
    carry = VSRA(r->zmm[2], FP51_RADIX);
    r->zmm[2] = VMAND(r->zmm[2], MASK_HI, r->zmm[2], FP51_VEC_MASK);
    r->zmm[3] = VMADD(r->zmm[3], MASK_HI, r->zmm[3], carry);
    carry = VSRA(r->zmm[3], FP51_RADIX);
    r->zmm[3] = VMAND(r->zmm[3], MASK_HI, r->zmm[3], FP51_VEC_MASK);
    r->zmm[4] = VMADD(r->zmm[4], MASK_HI, r->zmm[4], carry);
    carry = VSRA(r->zmm[4], FP51_RADIX);
    r->zmm[4] = VMAND(r->zmm[4], MASK_HI, r->zmm[4], FP51_VEC_MASK);
    r->zmm[5] = VMADD(r->zmm[5], MASK_HI, r->zmm[5], carry);
    carry = VSRA(r->zmm[5], FP51_RADIX);
    r->zmm[5] = VMAND(r->zmm[5], MASK_HI, r->zmm[5], FP51_VEC_MASK);
    r->zmm[6] = VMADD(r->zmm[6], MASK_HI, r->zmm[6], carry);
    carry = VSRA(r->zmm[6], FP51_RADIX);
    r->zmm[6] = VMAND(r->zmm[6], MASK_HI, r->zmm[6], FP51_VEC_MASK);
    r->zmm[7] = VMADD(r->zmm[7], MASK_HI, r->zmm[7], carry);
    carry = VSRA(r->zmm[7], FP51_RADIX);
    r->zmm[7] = VMAND(r->zmm[7], MASK_HI, r->zmm[7], FP51_VEC_MASK);
    r->zmm[8] = VMADD(r->zmm[8], MASK_HI, r->zmm[8], carry);
    const __mmask8 borrow = _mm512_cmp_epi64_mask(r->zmm[last], VZERO, _MM_CMPINT_LT) & MASK_HI;
    r->zmm[last] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[last]);
    return borrow | (borrow >> 1);
}

/* Per packed field element: r=a-C if a>=C, otherwise r=a. Require
 * 0<=a<R, 0<C<R, a limbs <2^52, and C carried radix-51 limbs. Input
 * partial carries are completed first; output is fully carried with zero
 * padding. A single subtraction gives r<C only when a<2C. C must be a
 * multiple of p to preserve residues; r may alias a. */
static inline void
fp_condsub_4x2w(fp4_t *r, const fp4_t *a, const uint64_t subtrahend[FP51_LIMBS])
{
    fp4_t carried = *a, diff;
    (void)mp_carry4x2w(&carried);
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        const int hi = i + FP51_PACKED_WORDS;
        const uint64_t high = hi < FP51_LIMBS ? subtrahend[hi] : 0;
        const __m512i c = VSET(high, subtrahend[i], high, subtrahend[i],
                              high, subtrahend[i], high, subtrahend[i]);
        diff.zmm[i] = VSUB(carried.zmm[i], c);
    }
    const __mmask8 keep = mp_carry4x2w(&diff);
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        r->zmm[i] = VMBLEND(keep, diff.zmm[i], carried.zmm[i]);
    }
}

/* Integer sum r=a+b, fully carried, without reduction modulo p.
 * Carried inputs and a+b<R; r may alias either input. */
static inline void
mp_add8x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    __m512i c = VZERO, t;

    t = VADD(VADD(a->limb[0], b->limb[0]), c);
    r->limb[0] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[1], b->limb[1]), c);
    r->limb[1] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[2], b->limb[2]), c);
    r->limb[2] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[3], b->limb[3]), c);
    r->limb[3] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[4], b->limb[4]), c);
    r->limb[4] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[5], b->limb[5]), c);
    r->limb[5] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[6], b->limb[6]), c);
    r->limb[6] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[7], b->limb[7]), c);
    r->limb[7] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[8], b->limb[8]), c);
    r->limb[8] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[9], b->limb[9]), c);
    r->limb[9] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[10], b->limb[10]), c);
    r->limb[10] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[11], b->limb[11]), c);
    r->limb[11] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[12], b->limb[12]), c);
    r->limb[12] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[13], b->limb[13]), c);
    r->limb[13] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[14], b->limb[14]), c);
    r->limb[14] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[15], b->limb[15]), c);
    r->limb[15] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[16], b->limb[16]), c);
    r->limb[16] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
}

/* Integer addition r=a+C. The c in addc means constant, not carry-in.
 * addend holds C in 51-bit limbs, shared by all eight lanes. Inputs are
 * carried and 0<=a+C<R; carry starts at zero and is propagated internally.
 * No reduction modulo p; r may alias a. */
static inline void
mp_addc8x1w(fp8_t *r, const fp8_t *a, const uint64_t addend[FP51_LIMBS])
{
    __m512i c = VZERO, t;

    t = VADD(VADD(a->limb[0], VSET1(addend[0])), c);
    r->limb[0] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[1], VSET1(addend[1])), c);
    r->limb[1] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[2], VSET1(addend[2])), c);
    r->limb[2] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[3], VSET1(addend[3])), c);
    r->limb[3] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[4], VSET1(addend[4])), c);
    r->limb[4] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[5], VSET1(addend[5])), c);
    r->limb[5] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[6], VSET1(addend[6])), c);
    r->limb[6] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[7], VSET1(addend[7])), c);
    r->limb[7] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[8], VSET1(addend[8])), c);
    r->limb[8] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[9], VSET1(addend[9])), c);
    r->limb[9] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[10], VSET1(addend[10])), c);
    r->limb[10] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[11], VSET1(addend[11])), c);
    r->limb[11] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[12], VSET1(addend[12])), c);
    r->limb[12] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[13], VSET1(addend[13])), c);
    r->limb[13] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[14], VSET1(addend[14])), c);
    r->limb[14] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[15], VSET1(addend[15])), c);
    r->limb[15] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(VADD(a->limb[16], VSET1(addend[16])), c);
    r->limb[16] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
}

/* Integer difference r=(a-b) mod R, with carried inputs a,b<R.
 * The final borrow is discarded; require a>=b for a nonnegative integer
 * difference without wraparound. No reduction modulo p; r may alias a/b. */
static inline void
mp_sub8x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    __m512i c = VZERO, t;

    t = VSUB(VSUB(a->limb[0], b->limb[0]), c);
    c = VSHR(t, 63);
    r->limb[0] = VAND(t, FP51_VEC_MASK);
    t = VSUB(VSUB(a->limb[1], b->limb[1]), c);
    c = VSHR(t, 63);
    r->limb[1] = VAND(t, FP51_VEC_MASK);
    t = VSUB(VSUB(a->limb[2], b->limb[2]), c);
    c = VSHR(t, 63);
    r->limb[2] = VAND(t, FP51_VEC_MASK);
    t = VSUB(VSUB(a->limb[3], b->limb[3]), c);
    c = VSHR(t, 63);
    r->limb[3] = VAND(t, FP51_VEC_MASK);
    t = VSUB(VSUB(a->limb[4], b->limb[4]), c);
    c = VSHR(t, 63);
    r->limb[4] = VAND(t, FP51_VEC_MASK);
    t = VSUB(VSUB(a->limb[5], b->limb[5]), c);
    c = VSHR(t, 63);
    r->limb[5] = VAND(t, FP51_VEC_MASK);
    t = VSUB(VSUB(a->limb[6], b->limb[6]), c);
    c = VSHR(t, 63);
    r->limb[6] = VAND(t, FP51_VEC_MASK);
    t = VSUB(VSUB(a->limb[7], b->limb[7]), c);
    c = VSHR(t, 63);
    r->limb[7] = VAND(t, FP51_VEC_MASK);
    t = VSUB(VSUB(a->limb[8], b->limb[8]), c);
    c = VSHR(t, 63);
    r->limb[8] = VAND(t, FP51_VEC_MASK);
    t = VSUB(VSUB(a->limb[9], b->limb[9]), c);
    c = VSHR(t, 63);
    r->limb[9] = VAND(t, FP51_VEC_MASK);
    t = VSUB(VSUB(a->limb[10], b->limb[10]), c);
    c = VSHR(t, 63);
    r->limb[10] = VAND(t, FP51_VEC_MASK);
    t = VSUB(VSUB(a->limb[11], b->limb[11]), c);
    c = VSHR(t, 63);
    r->limb[11] = VAND(t, FP51_VEC_MASK);
    t = VSUB(VSUB(a->limb[12], b->limb[12]), c);
    c = VSHR(t, 63);
    r->limb[12] = VAND(t, FP51_VEC_MASK);
    t = VSUB(VSUB(a->limb[13], b->limb[13]), c);
    c = VSHR(t, 63);
    r->limb[13] = VAND(t, FP51_VEC_MASK);
    t = VSUB(VSUB(a->limb[14], b->limb[14]), c);
    c = VSHR(t, 63);
    r->limb[14] = VAND(t, FP51_VEC_MASK);
    t = VSUB(VSUB(a->limb[15], b->limb[15]), c);
    c = VSHR(t, 63);
    r->limb[15] = VAND(t, FP51_VEC_MASK);
    t = VSUB(VSUB(a->limb[16], b->limb[16]), c);
    c = VSHR(t, 63);
    r->limb[16] = VAND(t, FP51_VEC_MASK);
}

/* Carried inputs and bias C with 0 <= a + C - b < R. Each signed
 * accumulator is in [-2^51, 2^52), so arithmetic shift propagates both
 * carry and borrow in one pass. Fully carried output; r may alias a/b. */
static inline void
mp_subadd8x1w(fp8_t *r, const fp8_t *a, const fp8_t *b,
                  const uint64_t bias[FP51_LIMBS])
{
    __m512i carry = VZERO, t;

    t = VADD(VSUB(VADD(a->limb[0], VSET1(bias[0])),
                                b->limb[0]), carry);
    carry = VSRA(t, FP51_RADIX);
    r->limb[0] = VAND(t, FP51_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[1], VSET1(bias[1])),
                                b->limb[1]), carry);
    carry = VSRA(t, FP51_RADIX);
    r->limb[1] = VAND(t, FP51_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[2], VSET1(bias[2])),
                                b->limb[2]), carry);
    carry = VSRA(t, FP51_RADIX);
    r->limb[2] = VAND(t, FP51_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[3], VSET1(bias[3])),
                                b->limb[3]), carry);
    carry = VSRA(t, FP51_RADIX);
    r->limb[3] = VAND(t, FP51_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[4], VSET1(bias[4])),
                                b->limb[4]), carry);
    carry = VSRA(t, FP51_RADIX);
    r->limb[4] = VAND(t, FP51_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[5], VSET1(bias[5])),
                                b->limb[5]), carry);
    carry = VSRA(t, FP51_RADIX);
    r->limb[5] = VAND(t, FP51_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[6], VSET1(bias[6])),
                                b->limb[6]), carry);
    carry = VSRA(t, FP51_RADIX);
    r->limb[6] = VAND(t, FP51_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[7], VSET1(bias[7])),
                                b->limb[7]), carry);
    carry = VSRA(t, FP51_RADIX);
    r->limb[7] = VAND(t, FP51_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[8], VSET1(bias[8])),
                                b->limb[8]), carry);
    carry = VSRA(t, FP51_RADIX);
    r->limb[8] = VAND(t, FP51_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[9], VSET1(bias[9])),
                                b->limb[9]), carry);
    carry = VSRA(t, FP51_RADIX);
    r->limb[9] = VAND(t, FP51_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[10], VSET1(bias[10])),
                                b->limb[10]), carry);
    carry = VSRA(t, FP51_RADIX);
    r->limb[10] = VAND(t, FP51_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[11], VSET1(bias[11])),
                                b->limb[11]), carry);
    carry = VSRA(t, FP51_RADIX);
    r->limb[11] = VAND(t, FP51_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[12], VSET1(bias[12])),
                                b->limb[12]), carry);
    carry = VSRA(t, FP51_RADIX);
    r->limb[12] = VAND(t, FP51_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[13], VSET1(bias[13])),
                                b->limb[13]), carry);
    carry = VSRA(t, FP51_RADIX);
    r->limb[13] = VAND(t, FP51_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[14], VSET1(bias[14])),
                                b->limb[14]), carry);
    carry = VSRA(t, FP51_RADIX);
    r->limb[14] = VAND(t, FP51_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[15], VSET1(bias[15])),
                                b->limb[15]), carry);
    carry = VSRA(t, FP51_RADIX);
    r->limb[15] = VAND(t, FP51_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[16], VSET1(bias[16])),
                                b->limb[16]), carry);
    carry = VSRA(t, FP51_RADIX);
    r->limb[16] = VAND(t, FP51_VEC_MASK);
}

/* Per lane: r = a-C if a>=C, otherwise r=a (one subtraction).
 * subtrahend is the integer C to subtract, encoded as FP51_LIMBS carried
 * radix-51 limbs, least significant first, and shared by all eight lanes.
 * Require 0<C<R=2^(51*FP51_LIMBS), 0<=a<R, and every input/constant limb
 * <=FP51_MASK. Callers specify C explicitly: P51, P51_X2 or P51_X4.
 * This is not general reduction: r<C requires a<2C. To preserve residues
 * modulo p, C must be a multiple of p. Output is carried; r may alias a. */
static inline void
fp_condsub_8x1w(fp8_t *r, const fp8_t *a, const uint64_t subtrahend[FP51_LIMBS])
{
    __m512i c = VZERO;
    __m512i t[FP51_LIMBS];

    t[0] = VSUB(VSUB(a->limb[0], VSET1(subtrahend[0])), c);
    c = VSHR(t[0], 63);
    t[1] = VSUB(VSUB(a->limb[1], VSET1(subtrahend[1])), c);
    c = VSHR(t[1], 63);
    t[2] = VSUB(VSUB(a->limb[2], VSET1(subtrahend[2])), c);
    c = VSHR(t[2], 63);
    t[3] = VSUB(VSUB(a->limb[3], VSET1(subtrahend[3])), c);
    c = VSHR(t[3], 63);
    t[4] = VSUB(VSUB(a->limb[4], VSET1(subtrahend[4])), c);
    c = VSHR(t[4], 63);
    t[5] = VSUB(VSUB(a->limb[5], VSET1(subtrahend[5])), c);
    c = VSHR(t[5], 63);
    t[6] = VSUB(VSUB(a->limb[6], VSET1(subtrahend[6])), c);
    c = VSHR(t[6], 63);
    t[7] = VSUB(VSUB(a->limb[7], VSET1(subtrahend[7])), c);
    c = VSHR(t[7], 63);
    t[8] = VSUB(VSUB(a->limb[8], VSET1(subtrahend[8])), c);
    c = VSHR(t[8], 63);
    t[9] = VSUB(VSUB(a->limb[9], VSET1(subtrahend[9])), c);
    c = VSHR(t[9], 63);
    t[10] = VSUB(VSUB(a->limb[10], VSET1(subtrahend[10])), c);
    c = VSHR(t[10], 63);
    t[11] = VSUB(VSUB(a->limb[11], VSET1(subtrahend[11])), c);
    c = VSHR(t[11], 63);
    t[12] = VSUB(VSUB(a->limb[12], VSET1(subtrahend[12])), c);
    c = VSHR(t[12], 63);
    t[13] = VSUB(VSUB(a->limb[13], VSET1(subtrahend[13])), c);
    c = VSHR(t[13], 63);
    t[14] = VSUB(VSUB(a->limb[14], VSET1(subtrahend[14])), c);
    c = VSHR(t[14], 63);
    t[15] = VSUB(VSUB(a->limb[15], VSET1(subtrahend[15])), c);
    c = VSHR(t[15], 63);
    t[16] = VSUB(VSUB(a->limb[16], VSET1(subtrahend[16])), c);
    c = VSHR(t[16], 63);

    const __mmask8 smask = _mm512_cmpeq_epi64_mask(c, VZERO);
    r->limb[0] = VAND(VMBLEND(smask, a->limb[0], t[0]), FP51_VEC_MASK);
    r->limb[1] = VAND(VMBLEND(smask, a->limb[1], t[1]), FP51_VEC_MASK);
    r->limb[2] = VAND(VMBLEND(smask, a->limb[2], t[2]), FP51_VEC_MASK);
    r->limb[3] = VAND(VMBLEND(smask, a->limb[3], t[3]), FP51_VEC_MASK);
    r->limb[4] = VAND(VMBLEND(smask, a->limb[4], t[4]), FP51_VEC_MASK);
    r->limb[5] = VAND(VMBLEND(smask, a->limb[5], t[5]), FP51_VEC_MASK);
    r->limb[6] = VAND(VMBLEND(smask, a->limb[6], t[6]), FP51_VEC_MASK);
    r->limb[7] = VAND(VMBLEND(smask, a->limb[7], t[7]), FP51_VEC_MASK);
    r->limb[8] = VAND(VMBLEND(smask, a->limb[8], t[8]), FP51_VEC_MASK);
    r->limb[9] = VAND(VMBLEND(smask, a->limb[9], t[9]), FP51_VEC_MASK);
    r->limb[10] = VAND(VMBLEND(smask, a->limb[10], t[10]), FP51_VEC_MASK);
    r->limb[11] = VAND(VMBLEND(smask, a->limb[11], t[11]), FP51_VEC_MASK);
    r->limb[12] = VAND(VMBLEND(smask, a->limb[12], t[12]), FP51_VEC_MASK);
    r->limb[13] = VAND(VMBLEND(smask, a->limb[13], t[13]), FP51_VEC_MASK);
    r->limb[14] = VAND(VMBLEND(smask, a->limb[14], t[14]), FP51_VEC_MASK);
    r->limb[15] = VAND(VMBLEND(smask, a->limb[15], t[15]), FP51_VEC_MASK);
    r->limb[16] = VAND(VMBLEND(smask, a->limb[16], t[16]), FP51_VEC_MASK);
}

#endif /* POKE_GF_R51P863_FPX_H */
