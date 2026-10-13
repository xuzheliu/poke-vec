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

/* 12p: one fixed subtraction bias for the wide square interface. */
static const uint64_t P51_X12[FP51_LIMBS] = {
    0x0007fffffffffff4ULL,
    0x0007ffffffffffffULL,
    0x00063bcf5fffffffULL,
    0x0002e16f3a837663ULL,
    0x000736f1bf52e473ULL,
    0x0005df860459eb33ULL,
    0x00034f2746f004feULL,
    0x000102764a46da6bULL,
    0x0000000004f88f71ULL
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


void
fp8_mul_product(__m512i z[FP51_PRODUCT_LIMBS], const fp8_t *a, const fp8_t *b);
/* Carried nonnegative operands <24p: product <576p^2<pR, output <2p.
 * This includes the wide Fp2 square factors. */
void
fpmul_mont_8x1w(fp8_t *r, const fp8_t *a, const fp8_t *b);
/* REDC of a nonnegative integer represented by product/subtraction columns.
 * Columns may be signed: arithmetic carries must be preserved throughout.
 * Output < T/R+p; callers enforce their required final range. */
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

/* P431 vector field arithmetic. Implementations: fp431.c and fp2.c. */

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
    const __mmask8 borrow = _mm512_cmp_epi64_mask(r->zmm[last], VZERO, _MM_CMPINT_LT) & MASK_HI;
    r->zmm[last] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[last]);
    return borrow | (borrow >> 1);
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
}

/* Integer sum r=a+b, fully carried, without reduction modulo p.
 * Carried inputs and a+b<R; r may alias either input. */
static inline void
mp_add8x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    __m512i t;

    const __m512i mask = FP51_VEC_MASK;
    __m512i c = VZERO;

    t = VADD(a->limb[0], b->limb[0]);
    t = VADD(t, c);
    r->limb[0] = VAND(t, mask);
    c = VSHR(t, FP51_RADIX);
    t = VADD(a->limb[1], b->limb[1]);
    t = VADD(t, c);
    r->limb[1] = VAND(t, mask);
    c = VSHR(t, FP51_RADIX);
    t = VADD(a->limb[2], b->limb[2]);
    t = VADD(t, c);
    r->limb[2] = VAND(t, mask);
    c = VSHR(t, FP51_RADIX);
    t = VADD(a->limb[3], b->limb[3]);
    t = VADD(t, c);
    r->limb[3] = VAND(t, mask);
    c = VSHR(t, FP51_RADIX);
    t = VADD(a->limb[4], b->limb[4]);
    t = VADD(t, c);
    r->limb[4] = VAND(t, mask);
    c = VSHR(t, FP51_RADIX);
    t = VADD(a->limb[5], b->limb[5]);
    t = VADD(t, c);
    r->limb[5] = VAND(t, mask);
    c = VSHR(t, FP51_RADIX);
    t = VADD(a->limb[6], b->limb[6]);
    t = VADD(t, c);
    r->limb[6] = VAND(t, mask);
    c = VSHR(t, FP51_RADIX);
    t = VADD(a->limb[7], b->limb[7]);
    t = VADD(t, c);
    r->limb[7] = VAND(t, mask);
    c = VSHR(t, FP51_RADIX);
    t = VADD(a->limb[8], b->limb[8]);
    t = VADD(t, c);
    r->limb[8] = VAND(t, mask);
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

    t = VADD(a->limb[0], VSET1(addend[0]));
    t = VADD(t, c);
    r->limb[0] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(a->limb[1], VSET1(addend[1]));
    t = VADD(t, c);
    r->limb[1] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(a->limb[2], VSET1(addend[2]));
    t = VADD(t, c);
    r->limb[2] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(a->limb[3], VSET1(addend[3]));
    t = VADD(t, c);
    r->limb[3] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(a->limb[4], VSET1(addend[4]));
    t = VADD(t, c);
    r->limb[4] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(a->limb[5], VSET1(addend[5]));
    t = VADD(t, c);
    r->limb[5] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(a->limb[6], VSET1(addend[6]));
    t = VADD(t, c);
    r->limb[6] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(a->limb[7], VSET1(addend[7]));
    t = VADD(t, c);
    r->limb[7] = VAND(t, FP51_VEC_MASK);
    c = VSHR(t, FP51_RADIX);
    t = VADD(a->limb[8], VSET1(addend[8]));
    t = VADD(t, c);
    r->limb[8] = VAND(t, FP51_VEC_MASK);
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
}

static inline void
mp_add4x2w(fp4_t *r, const fp4_t *a, const fp4_t *b)
{
    r->zmm[0] = VADD(a->zmm[0], b->zmm[0]);
    r->zmm[1] = VADD(a->zmm[1], b->zmm[1]);
    r->zmm[2] = VADD(a->zmm[2], b->zmm[2]);
    r->zmm[3] = VADD(a->zmm[3], b->zmm[3]);
    r->zmm[4] = VADD(a->zmm[4], b->zmm[4]);
    (void)mp_carry4x2w(r);
}

static inline __mmask8
mp_sub4x2w(fp4_t *r, const fp4_t *a, const fp4_t *b)
{
    r->zmm[0] = VSUB(a->zmm[0], b->zmm[0]);
    r->zmm[1] = VSUB(a->zmm[1], b->zmm[1]);
    r->zmm[2] = VSUB(a->zmm[2], b->zmm[2]);
    r->zmm[3] = VSUB(a->zmm[3], b->zmm[3]);
    r->zmm[4] = VSUB(a->zmm[4], b->zmm[4]);
    return mp_carry4x2w(r);
}

#endif /* POKE_GF_R51P431_FPX_H */
