#ifndef FP431_VEC_H
#define FP431_VEC_H

#include "include/fp2_vec.h"
#include "fp431_vec_params.h"
#include "intrinsics.h"

/* Alternating lanes in the 4x2 layout. */
static const __mmask8 MASK_LO = 0x55;
static const __mmask8 MASK_HI = 0xAA;
#define FP52_ZERO VZERO

#include <stdint.h>

/*
 * lvl1 P431/RADIX-52 vector field helpers.
 *
 * The exposed constants, limb count, and fp4/fp8 layouts are tied to P431.
 * Multiplication, squaring, packing, and REDC implementations live in
 * fp431_vec.c; only the add/sub correction helpers remain inline for
 * low-level schedule use.
 */

void
fp8_pack_8elements(fp8_52 *r, const fp52_t arr[8]);
void
fp8_unpack_8elements(fp52_t arr[8], const fp8_52 *a);
void
fp8_mul_product(__m512i z[19], const fp8_52 *a, const fp8_52 *b);
void
fp8_product_normalize_mod_pR(__m512i z[19]);
void
fpmul_mont_8x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void
fp8_sqr_product(__m512i z[19], const fp8_52 *a);
void
fp8_rdc(fp8_52 *r, const __m512i in[19]);
void
fp8_rdc_signed(fp8_52 *r, const __m512i in[19]);
void
fp8_montgomery_sqr(fp8_52 *r, const fp8_52 *a);
void
fp4_pack_4elements(fp4_52 *r, const fp52_t arr[4]);
void
fp4_unpack_4elements(fp52_t arr[4], const fp4_52 *a);
void
fp4_mul_product(__m512i z[19], const fp4_52 *a, const fp4_52 *b);
void
fp4_sqr_product(__m512i z[19], const fp4_52 *a);
void
fp4_rdc(fp4_52 *r, const __m512i in[19]);
void
fp4_mont_mul(fp4_52 *r, const fp4_52 *a, const fp4_52 *b);
void
fp4_montgomery_sqr(fp4_52 *r, const fp4_52 *a);

/* Inline arithmetic kernels. */

/* Integer sum r=a+b, fully carried, without reduction modulo p.
 * Carried inputs and a+b<R; r may alias either input. */
static inline void
mp_add8x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    __m512i t;

    const __m512i mask = FP52_VEC_MASK;
    __m512i c = VZERO;

    t = VADD(a->limb[0], b->limb[0]);
    t = VADD(t, c);
    r->limb[0] = VAND(t, mask);
    c = VSHR(t, FP52_RADIX);
    t = VADD(a->limb[1], b->limb[1]);
    t = VADD(t, c);
    r->limb[1] = VAND(t, mask);
    c = VSHR(t, FP52_RADIX);
    t = VADD(a->limb[2], b->limb[2]);
    t = VADD(t, c);
    r->limb[2] = VAND(t, mask);
    c = VSHR(t, FP52_RADIX);
    t = VADD(a->limb[3], b->limb[3]);
    t = VADD(t, c);
    r->limb[3] = VAND(t, mask);
    c = VSHR(t, FP52_RADIX);
    t = VADD(a->limb[4], b->limb[4]);
    t = VADD(t, c);
    r->limb[4] = VAND(t, mask);
    c = VSHR(t, FP52_RADIX);
    t = VADD(a->limb[5], b->limb[5]);
    t = VADD(t, c);
    r->limb[5] = VAND(t, mask);
    c = VSHR(t, FP52_RADIX);
    t = VADD(a->limb[6], b->limb[6]);
    t = VADD(t, c);
    r->limb[6] = VAND(t, mask);
    c = VSHR(t, FP52_RADIX);
    t = VADD(a->limb[7], b->limb[7]);
    t = VADD(t, c);
    r->limb[7] = VAND(t, mask);
    c = VSHR(t, FP52_RADIX);
    t = VADD(a->limb[8], b->limb[8]);
    t = VADD(t, c);
    r->limb[8] = VAND(t, mask);
    c = VSHR(t, FP52_RADIX);
}

/* Integer addition r=a+C. The c in addc means constant, not carry-in.
 * addend holds C in 52-bit limbs, shared by all eight lanes. Inputs are
 * carried and 0<=a+C<R; carry starts at zero and is propagated internally.
 * No reduction modulo p; r may alias a. */
static inline void
mp_addc8x1w(fp8_52 *r, const fp8_52 *a, const uint64_t addend[FP52_LIMBS])
{
    __m512i t;

    __m512i c = VZERO;

    t = VADD(a->limb[0], VSET1(addend[0]));
    t = VADD(t, c);
    r->limb[0] = VAND(t, FP52_VEC_MASK);
    c = VSHR(t, FP52_RADIX);
    t = VADD(a->limb[1], VSET1(addend[1]));
    t = VADD(t, c);
    r->limb[1] = VAND(t, FP52_VEC_MASK);
    c = VSHR(t, FP52_RADIX);
    t = VADD(a->limb[2], VSET1(addend[2]));
    t = VADD(t, c);
    r->limb[2] = VAND(t, FP52_VEC_MASK);
    c = VSHR(t, FP52_RADIX);
    t = VADD(a->limb[3], VSET1(addend[3]));
    t = VADD(t, c);
    r->limb[3] = VAND(t, FP52_VEC_MASK);
    c = VSHR(t, FP52_RADIX);
    t = VADD(a->limb[4], VSET1(addend[4]));
    t = VADD(t, c);
    r->limb[4] = VAND(t, FP52_VEC_MASK);
    c = VSHR(t, FP52_RADIX);
    t = VADD(a->limb[5], VSET1(addend[5]));
    t = VADD(t, c);
    r->limb[5] = VAND(t, FP52_VEC_MASK);
    c = VSHR(t, FP52_RADIX);
    t = VADD(a->limb[6], VSET1(addend[6]));
    t = VADD(t, c);
    r->limb[6] = VAND(t, FP52_VEC_MASK);
    c = VSHR(t, FP52_RADIX);
    t = VADD(a->limb[7], VSET1(addend[7]));
    t = VADD(t, c);
    r->limb[7] = VAND(t, FP52_VEC_MASK);
    c = VSHR(t, FP52_RADIX);
    t = VADD(a->limb[8], VSET1(addend[8]));
    t = VADD(t, c);
    r->limb[8] = VAND(t, FP52_VEC_MASK);
    c = VSHR(t, FP52_RADIX);
}

/* Integer difference r=(a-b) mod R, with carried inputs a,b<R.
 * The final borrow is discarded; require a>=b for a nonnegative integer
 * difference without wraparound. No reduction modulo p; r may alias a/b. */
static inline void
mp_sub8x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    __m512i t;

    __m512i c = VZERO;

    t = VSUB(VSUB(a->limb[0], b->limb[0]), c);
    c = VSHR(t, 63);
    r->limb[0] = VAND(t, FP52_VEC_MASK);
    t = VSUB(VSUB(a->limb[1], b->limb[1]), c);
    c = VSHR(t, 63);
    r->limb[1] = VAND(t, FP52_VEC_MASK);
    t = VSUB(VSUB(a->limb[2], b->limb[2]), c);
    c = VSHR(t, 63);
    r->limb[2] = VAND(t, FP52_VEC_MASK);
    t = VSUB(VSUB(a->limb[3], b->limb[3]), c);
    c = VSHR(t, 63);
    r->limb[3] = VAND(t, FP52_VEC_MASK);
    t = VSUB(VSUB(a->limb[4], b->limb[4]), c);
    c = VSHR(t, 63);
    r->limb[4] = VAND(t, FP52_VEC_MASK);
    t = VSUB(VSUB(a->limb[5], b->limb[5]), c);
    c = VSHR(t, 63);
    r->limb[5] = VAND(t, FP52_VEC_MASK);
    t = VSUB(VSUB(a->limb[6], b->limb[6]), c);
    c = VSHR(t, 63);
    r->limb[6] = VAND(t, FP52_VEC_MASK);
    t = VSUB(VSUB(a->limb[7], b->limb[7]), c);
    c = VSHR(t, 63);
    r->limb[7] = VAND(t, FP52_VEC_MASK);
    t = VSUB(VSUB(a->limb[8], b->limb[8]), c);
    c = VSHR(t, 63);
    r->limb[8] = VAND(t, FP52_VEC_MASK);
}

/* 0 <= a + bias - b < R, with carried radix-52 input limbs.
 * The signed accumulator fits in 54 bits; finish every limb before IFMA. */
static inline void
mp_subadd8x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b,
                  const uint64_t bias[FP52_LIMBS])
{
    __m512i t;

    __m512i carry = VZERO;

    t = VADD(VSUB(VADD(a->limb[0], VSET1(bias[0])),
                                b->limb[0]), carry);
    carry = VSRA(t, FP52_RADIX);
    r->limb[0] = VAND(t, FP52_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[1], VSET1(bias[1])),
                                b->limb[1]), carry);
    carry = VSRA(t, FP52_RADIX);
    r->limb[1] = VAND(t, FP52_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[2], VSET1(bias[2])),
                                b->limb[2]), carry);
    carry = VSRA(t, FP52_RADIX);
    r->limb[2] = VAND(t, FP52_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[3], VSET1(bias[3])),
                                b->limb[3]), carry);
    carry = VSRA(t, FP52_RADIX);
    r->limb[3] = VAND(t, FP52_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[4], VSET1(bias[4])),
                                b->limb[4]), carry);
    carry = VSRA(t, FP52_RADIX);
    r->limb[4] = VAND(t, FP52_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[5], VSET1(bias[5])),
                                b->limb[5]), carry);
    carry = VSRA(t, FP52_RADIX);
    r->limb[5] = VAND(t, FP52_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[6], VSET1(bias[6])),
                                b->limb[6]), carry);
    carry = VSRA(t, FP52_RADIX);
    r->limb[6] = VAND(t, FP52_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[7], VSET1(bias[7])),
                                b->limb[7]), carry);
    carry = VSRA(t, FP52_RADIX);
    r->limb[7] = VAND(t, FP52_VEC_MASK);
    t = VADD(VSUB(VADD(a->limb[8], VSET1(bias[8])),
                                b->limb[8]), carry);
    carry = VSRA(t, FP52_RADIX);
    r->limb[8] = VAND(t, FP52_VEC_MASK);
}

/* Fixed-bias integer difference r=a+4p-b, with carried operands and
 * 0<=a+4p-b<R. Production Fp2 callers use this range-specific entry. */
static inline void
fp_subadd4p_8x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    mp_subadd8x1w(r, a, b, P52_X4);
}

/* Fixed-bias integer difference r=a+8p-b, with carried operands and
 * 0<=a+8p-b<R. Production Fp2 callers use this range-specific entry. */
static inline void
fp_subadd8p_8x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    mp_subadd8x1w(r, a, b, P52_X8);
}

/* One conditional subtraction of C=1p (P52), shared by all lanes.
 * Carried input 0<=a<R=2^(52*FP52_LIMBS); output is a-C if a>=C,
 * else a. The output bound r<C requires a<2C. Exact r==a is supported. */
static inline void
fp_condsubp_8x1w(fp8_52 *r, const fp8_52 *a)
{
    __m512i p;
    __m512i sel;

    __m512i c = VZERO;
    __m512i t[FP52_LIMBS];

    p = VSET1(P52[0]);

    t[0] = VSUB(VSUB(a->limb[0], p), c);   // t = a - p - c
    c = VSHR(t[0], 63);                    // c = borrow bit per lane
    p = VSET1(P52[1]);

    t[1] = VSUB(VSUB(a->limb[1], p), c);   // t = a - p - c
    c = VSHR(t[1], 63);                    // c = borrow bit per lane
    p = VSET1(P52[2]);

    t[2] = VSUB(VSUB(a->limb[2], p), c);   // t = a - p - c
    c = VSHR(t[2], 63);                    // c = borrow bit per lane
    p = VSET1(P52[3]);

    t[3] = VSUB(VSUB(a->limb[3], p), c);   // t = a - p - c
    c = VSHR(t[3], 63);                    // c = borrow bit per lane
    p = VSET1(P52[4]);

    t[4] = VSUB(VSUB(a->limb[4], p), c);   // t = a - p - c
    c = VSHR(t[4], 63);                    // c = borrow bit per lane
    p = VSET1(P52[5]);

    t[5] = VSUB(VSUB(a->limb[5], p), c);   // t = a - p - c
    c = VSHR(t[5], 63);                    // c = borrow bit per lane
    p = VSET1(P52[6]);

    t[6] = VSUB(VSUB(a->limb[6], p), c);   // t = a - p - c
    c = VSHR(t[6], 63);                    // c = borrow bit per lane
    p = VSET1(P52[7]);

    t[7] = VSUB(VSUB(a->limb[7], p), c);   // t = a - p - c
    c = VSHR(t[7], 63);                    // c = borrow bit per lane
    p = VSET1(P52[8]);

    t[8] = VSUB(VSUB(a->limb[8], p), c);   // t = a - p - c
    c = VSHR(t[8], 63);                    // c = borrow bit per lane

    const __mmask8 smask = _mm512_cmpeq_epi64_mask(c, VZERO);
    sel = VMBLEND(smask, a->limb[0], t[0]);
    r->limb[0] = VAND(sel, FP52_VEC_MASK);
    sel = VMBLEND(smask, a->limb[1], t[1]);
    r->limb[1] = VAND(sel, FP52_VEC_MASK);
    sel = VMBLEND(smask, a->limb[2], t[2]);
    r->limb[2] = VAND(sel, FP52_VEC_MASK);
    sel = VMBLEND(smask, a->limb[3], t[3]);
    r->limb[3] = VAND(sel, FP52_VEC_MASK);
    sel = VMBLEND(smask, a->limb[4], t[4]);
    r->limb[4] = VAND(sel, FP52_VEC_MASK);
    sel = VMBLEND(smask, a->limb[5], t[5]);
    r->limb[5] = VAND(sel, FP52_VEC_MASK);
    sel = VMBLEND(smask, a->limb[6], t[6]);
    r->limb[6] = VAND(sel, FP52_VEC_MASK);
    sel = VMBLEND(smask, a->limb[7], t[7]);
    r->limb[7] = VAND(sel, FP52_VEC_MASK);
    sel = VMBLEND(smask, a->limb[8], t[8]);
    r->limb[8] = VAND(sel, FP52_VEC_MASK);
}

/* One conditional subtraction of C=2p (P52_X2), shared by all lanes.
 * Carried input 0<=a<R=2^(52*FP52_LIMBS); output is a-C if a>=C,
 * else a. The output bound r<C requires a<2C. Exact r==a is supported. */
static inline void
fp_condsub2p_8x1w(fp8_52 *r, const fp8_52 *a)
{
    __m512i c = VZERO;
    __m512i t[FP52_LIMBS];

    t[0] = VSUB(VSUB(a->limb[0], VSET1(P52_X2[0])), c);
    c = VSHR(t[0], 63);
    t[1] = VSUB(VSUB(a->limb[1], VSET1(P52_X2[1])), c);
    c = VSHR(t[1], 63);
    t[2] = VSUB(VSUB(a->limb[2], VSET1(P52_X2[2])), c);
    c = VSHR(t[2], 63);
    t[3] = VSUB(VSUB(a->limb[3], VSET1(P52_X2[3])), c);
    c = VSHR(t[3], 63);
    t[4] = VSUB(VSUB(a->limb[4], VSET1(P52_X2[4])), c);
    c = VSHR(t[4], 63);
    t[5] = VSUB(VSUB(a->limb[5], VSET1(P52_X2[5])), c);
    c = VSHR(t[5], 63);
    t[6] = VSUB(VSUB(a->limb[6], VSET1(P52_X2[6])), c);
    c = VSHR(t[6], 63);
    t[7] = VSUB(VSUB(a->limb[7], VSET1(P52_X2[7])), c);
    c = VSHR(t[7], 63);
    t[8] = VSUB(VSUB(a->limb[8], VSET1(P52_X2[8])), c);
    c = VSHR(t[8], 63);

    const __mmask8 smask = _mm512_cmpeq_epi64_mask(c, VZERO);
    r->limb[0] = VAND(VMBLEND(smask, a->limb[0], t[0]), FP52_VEC_MASK);
    r->limb[1] = VAND(VMBLEND(smask, a->limb[1], t[1]), FP52_VEC_MASK);
    r->limb[2] = VAND(VMBLEND(smask, a->limb[2], t[2]), FP52_VEC_MASK);
    r->limb[3] = VAND(VMBLEND(smask, a->limb[3], t[3]), FP52_VEC_MASK);
    r->limb[4] = VAND(VMBLEND(smask, a->limb[4], t[4]), FP52_VEC_MASK);
    r->limb[5] = VAND(VMBLEND(smask, a->limb[5], t[5]), FP52_VEC_MASK);
    r->limb[6] = VAND(VMBLEND(smask, a->limb[6], t[6]), FP52_VEC_MASK);
    r->limb[7] = VAND(VMBLEND(smask, a->limb[7], t[7]), FP52_VEC_MASK);
    r->limb[8] = VAND(VMBLEND(smask, a->limb[8], t[8]), FP52_VEC_MASK);
}

/* One conditional subtraction of C=4p (P52_X4), shared by all lanes.
 * Carried input 0<=a<R=2^(52*FP52_LIMBS); output is a-C if a>=C,
 * else a. The output bound r<C requires a<2C. Exact r==a is supported. */
static inline void
fp_condsub4p_8x1w(fp8_52 *r, const fp8_52 *a)
{
    __m512i c = VZERO;
    __m512i t[FP52_LIMBS];

    t[0] = VSUB(VSUB(a->limb[0], VSET1(P52_X4[0])), c);
    c = VSHR(t[0], 63);
    t[1] = VSUB(VSUB(a->limb[1], VSET1(P52_X4[1])), c);
    c = VSHR(t[1], 63);
    t[2] = VSUB(VSUB(a->limb[2], VSET1(P52_X4[2])), c);
    c = VSHR(t[2], 63);
    t[3] = VSUB(VSUB(a->limb[3], VSET1(P52_X4[3])), c);
    c = VSHR(t[3], 63);
    t[4] = VSUB(VSUB(a->limb[4], VSET1(P52_X4[4])), c);
    c = VSHR(t[4], 63);
    t[5] = VSUB(VSUB(a->limb[5], VSET1(P52_X4[5])), c);
    c = VSHR(t[5], 63);
    t[6] = VSUB(VSUB(a->limb[6], VSET1(P52_X4[6])), c);
    c = VSHR(t[6], 63);
    t[7] = VSUB(VSUB(a->limb[7], VSET1(P52_X4[7])), c);
    c = VSHR(t[7], 63);
    t[8] = VSUB(VSUB(a->limb[8], VSET1(P52_X4[8])), c);
    c = VSHR(t[8], 63);

    const __mmask8 smask = _mm512_cmpeq_epi64_mask(c, VZERO);
    r->limb[0] = VAND(VMBLEND(smask, a->limb[0], t[0]), FP52_VEC_MASK);
    r->limb[1] = VAND(VMBLEND(smask, a->limb[1], t[1]), FP52_VEC_MASK);
    r->limb[2] = VAND(VMBLEND(smask, a->limb[2], t[2]), FP52_VEC_MASK);
    r->limb[3] = VAND(VMBLEND(smask, a->limb[3], t[3]), FP52_VEC_MASK);
    r->limb[4] = VAND(VMBLEND(smask, a->limb[4], t[4]), FP52_VEC_MASK);
    r->limb[5] = VAND(VMBLEND(smask, a->limb[5], t[5]), FP52_VEC_MASK);
    r->limb[6] = VAND(VMBLEND(smask, a->limb[6], t[6]), FP52_VEC_MASK);
    r->limb[7] = VAND(VMBLEND(smask, a->limb[7], t[7]), FP52_VEC_MASK);
    r->limb[8] = VAND(VMBLEND(smask, a->limb[8], t[8]), FP52_VEC_MASK);
}

/* Carry both halves together, then propagate the low-to-high carry.
 * Return the final borrow in both lanes of each field element.  All active
 * output limbs are normalized; the unused high lane of the last word is zero.
 * The signed accumulators must fit int64_t and the input value lies in (-R,R).
 */
/* Normalize an existing signed packed accumulator; no new operands
 * are added and no reduction modulo p is performed. Cross-half carry and
 * final borrow are shared by packed add/sub and formula-local accumulators. */
static inline __mmask8
mp_carry4x2w(fp4_52 *r)
{
    __m512i carry;

    const int last = ((FP52_LIMBS + 1) / 2) - 1;
    r->zmm[last] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[last]);
    carry = VSRA(r->zmm[0], FP52_RADIX);
    r->zmm[0] = VAND(r->zmm[0], FP52_VEC_MASK);
    r->zmm[1] = VADD(r->zmm[1], carry);
    carry = VSRA(r->zmm[1], FP52_RADIX);
    r->zmm[1] = VAND(r->zmm[1], FP52_VEC_MASK);
    r->zmm[2] = VADD(r->zmm[2], carry);
    carry = VSRA(r->zmm[2], FP52_RADIX);
    r->zmm[2] = VAND(r->zmm[2], FP52_VEC_MASK);
    r->zmm[3] = VADD(r->zmm[3], carry);
    carry = VSRA(r->zmm[3], FP52_RADIX);
    r->zmm[3] = VAND(r->zmm[3], FP52_VEC_MASK);
    r->zmm[4] = VADD(r->zmm[4], carry);
    const __m512i cross = VSHUF(VSRA(r->zmm[last], FP52_RADIX), 0x4E);
    r->zmm[last] = VMAND(r->zmm[last], MASK_LO, r->zmm[last], FP52_VEC_MASK);
    r->zmm[0] = VMADD(r->zmm[0], MASK_HI, r->zmm[0], cross);
    carry = VSRA(r->zmm[0], FP52_RADIX);
    r->zmm[0] = VMAND(r->zmm[0], MASK_HI, r->zmm[0], FP52_VEC_MASK);
    r->zmm[1] = VMADD(r->zmm[1], MASK_HI, r->zmm[1], carry);
    carry = VSRA(r->zmm[1], FP52_RADIX);
    r->zmm[1] = VMAND(r->zmm[1], MASK_HI, r->zmm[1], FP52_VEC_MASK);
    r->zmm[2] = VMADD(r->zmm[2], MASK_HI, r->zmm[2], carry);
    carry = VSRA(r->zmm[2], FP52_RADIX);
    r->zmm[2] = VMAND(r->zmm[2], MASK_HI, r->zmm[2], FP52_VEC_MASK);
    r->zmm[3] = VMADD(r->zmm[3], MASK_HI, r->zmm[3], carry);
    carry = VSRA(r->zmm[3], FP52_RADIX);
    r->zmm[3] = VMAND(r->zmm[3], MASK_HI, r->zmm[3], FP52_VEC_MASK);
    r->zmm[4] = VMADD(r->zmm[4], MASK_HI, r->zmm[4], carry);
    const __mmask8 borrow = _mm512_cmp_epi64_mask(r->zmm[last], VZERO, _MM_CMPINT_LT) & MASK_HI;
    r->zmm[last] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[last]);
    return borrow | (borrow >> 1);
}

static inline void
mp_add4x2w(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
    r->zmm[0] = VADD(a->zmm[0], b->zmm[0]);
    r->zmm[1] = VADD(a->zmm[1], b->zmm[1]);
    r->zmm[2] = VADD(a->zmm[2], b->zmm[2]);
    r->zmm[3] = VADD(a->zmm[3], b->zmm[3]);
    r->zmm[4] = VADD(a->zmm[4], b->zmm[4]);
    (void)mp_carry4x2w(r);
}

static inline __mmask8
mp_sub4x2w(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
    r->zmm[0] = VSUB(a->zmm[0], b->zmm[0]);
    r->zmm[1] = VSUB(a->zmm[1], b->zmm[1]);
    r->zmm[2] = VSUB(a->zmm[2], b->zmm[2]);
    r->zmm[3] = VSUB(a->zmm[3], b->zmm[3]);
    r->zmm[4] = VSUB(a->zmm[4], b->zmm[4]);
    return mp_carry4x2w(r);
}

#endif // FP431_VEC_H
