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

/* 12p: one fixed subtraction bias for the wide square interface. */
static const uint64_t P51_X12[FP51_LIMBS] = {
    0x0007fffffffffff4ULL,
    0x0007ffffffffffffULL,
    0x0007ffffffffffffULL,
    0x0004a1ffffffffffULL,
    0x0000791713af3b31ULL,
    0x0007ad17e8489700ULL,
    0x00006c982672e4f5ULL,
    0x000546cb429f509fULL,
    0x0001f57b7f993cebULL,
    0x0007c669202f30b3ULL,
    0x0007d267e15cf243ULL,
    0x0001ef7d43d1df21ULL,
    0x000000a43a165875ULL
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


void fp8_mul_product(__m512i z[FP51_PRODUCT_LIMBS], const fp8_t *a, const fp8_t *b);
/* Carried nonnegative operands <24p: product <576p^2<pR, output <2p.
 * This includes the wide Fp2 square factors. */
void fpmul_mont_8x1w(fp8_t *r, const fp8_t *a, const fp8_t *b);
/* REDC of a nonnegative integer represented by product/subtraction columns.
 * Columns may be signed: arithmetic carries must be preserved throughout.
 * Output < T/R+p; callers enforce their required final range. */
void fp8_rdc(fp8_t *r, const __m512i in[FP51_PRODUCT_LIMBS]);
void fp8_rdcsgn(fp8_t *r, __m512i z[FP51_PRODUCT_LIMBS]);
void fp4_product_raw(__m512i z[FP51_PRODUCT_LIMBS],
                        __m512i h[FP51_PRODUCT_HIGH_LIMBS],
                        const fp4_t *a, const fp4_t *b);
void fp4_redc(fp4_t *r, const __m512i in[FP51_PRODUCT_LIMBS]);
void fp4_rdcsgn(fp4_t *r, __m512i z[FP51_PRODUCT_LIMBS]);
void fp4_mont_mul(fp4_t *r, const fp4_t *a, const fp4_t *b);
void mp_add4x2w(fp4_t *r, const fp4_t *a, const fp4_t *b);
__mmask8 mp_sub4x2w(fp4_t *r, const fp4_t *a, const fp4_t *b);


/* Main M/S interfaces: carried components <12p; output components <2p.
 * M: |real product|<144p^2, imaginary product<288p^2.
 * S: bias 12p, real product<324p^2, imaginary product<288p^2.
 * Both bounds fit pR. Exact output/input aliasing is supported.
 * The comparison-only _2rdc/_1rdc entries retain their original contracts. */
void fp2_mul_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_mul_8x1x1w_2rdc(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_sqr_8x1x1w(vfp2_t *r, const vfp2_t *a);
/* Integer component sums and fixed-bias differences, without reduction.
 * Inputs are carried and each result must lie in [0,R). Subtract requires
 * 0<=a-b+kp<R for its stated k. Outputs are carried; exact aliases work.
 * Packed 4x2/2x4 callers use mp_add8x1w/mp_subadd8x1w directly. */
void mp2_add_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void mp2_subadd2p_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void mp2_subadd4p_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);

void fp2_mul_4x2x1w(fp8_t *r, const fp8_t *a, const fp8_t *b);
void fp2_mul_4x2x1w_1rdc(fp8_t *r, const fp8_t *a, const fp8_t *b);
void fp2_sqr_4x2x1w(fp8_t *r, const fp8_t *a);

/* Carried components <12p for multiply and square: component products
 * are <144p^2<pR and each REDC returns <2p. Output is the integer
 * re=REDC(ac)-REDC(bd)+2p, im=REDC(ad)+REDC(bc), both <4p, carried
 * with zero inactive lanes. No conditional subtraction; exact aliases work. */
void fp2_mul_2x4x1w(fp8_t *r, const fp8_t *a, const fp8_t *b);
void fp2_sqr_2x4x1w(fp8_t *r, const fp8_t *a);

/* Components <12p with limbs <2^52, including the curve's partial carries.
 * Output components are fully carried and <2p, with zero padding. Both
 * operations support output/input aliasing. The square uses a single +12p
 * bias; no input range contraction is required.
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
    const __mmask8 borrow = _mm512_cmp_epi64_mask(r->zmm[last], VZERO, _MM_CMPINT_LT) & MASK_HI;
    r->zmm[last] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[last]);
    return borrow | (borrow >> 1);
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
}

#endif /* POKE_GF_R51P648_FPX_H */
