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
fp8_load_scalar(fp8_52 *r, const uint64_t a[FP52_LIMBS]);
void
fp8_pack_8elements(fp8_52 *r, const fp52_t arr[8]);
void
fp8_unpack_8elements(fp52_t arr[8], const fp8_52 *a);
void
fp8_mul_product(__m512i z[19], const fp8_52 *a, const fp8_52 *b);
void
fp8_product_normalize_mod_pR(__m512i z[19]);
void
fp8_montgomery_mul(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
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

static inline void
mp8_add(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    const __m512i mask = FP52_VEC_MASK;
    __m512i c = VZERO;

    for (int i = 0; i < FP52_LIMBS; i++) {
        __m512i t = VADD(a->limb[i], b->limb[i]);  // t = ai + bi + c
        t = VADD(t, c);
        r->limb[i] = VAND(t, mask);                // r_i = t mod 2^52
        c = VSHR(t, FP52_RADIX);                   // c = t / 2^52
    }
}

static inline void
fp8_add_raw_carry(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    mp8_add(r, a, b);
}

static inline void
mp8_add_const(fp8_52 *r, const fp8_52 *a, const uint64_t cst[FP52_LIMBS])
{
    __m512i c = VZERO;

    for (int i = 0; i < FP52_LIMBS; i++) {
        __m512i t = VADD(a->limb[i], VSET1(cst[i]));
        t = VADD(t, c);
        r->limb[i] = VAND(t, FP52_VEC_MASK);
        c = VSHR(t, FP52_RADIX);
    }
}

static inline void
mp8_sub_noborrow(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    __m512i c = VZERO;

    for (int i = 0; i < FP52_LIMBS; i++) {
        const __m512i t = VSUB(VSUB(a->limb[i], b->limb[i]), c);
        c = VSHR(t, 63);
        r->limb[i] = VAND(t, FP52_VEC_MASK);
    }
}

static inline void
fp8_sub_add2p(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    fp8_52 t;

    mp8_add_const(&t, a, P52_X2);
    mp8_sub_noborrow(r, &t, b);
}

static inline void
fp8_sub_add4p(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    fp8_52 t;

    mp8_add_const(&t, a, P52_X4);
    mp8_sub_noborrow(r, &t, b);
}

static inline void
fp8_sub_add8p(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    fp8_52 t;

    mp8_add_const(&t, a, P52_X8);
    mp8_sub_noborrow(r, &t, b);
}

static inline void
fp8_cond_sub_p(fp8_52 *r, const fp8_52 *a)
{
    __m512i c = VZERO;
    __m512i t[FP52_LIMBS];

    for (int i = 0; i < FP52_LIMBS; i++) {
        const __m512i p = VSET1(P52[i]);

        t[i] = VSUB(VSUB(a->limb[i], p), c);   // t = a - p - c
        c = VSHR(t[i], 63);                    // c = borrow bit per lane
    }

    const __mmask8 smask = _mm512_cmpeq_epi64_mask(c, VZERO);
    for (int i = 0; i < FP52_LIMBS; i++) {
        const __m512i sel = VMBLEND(smask, a->limb[i], t[i]);
        r->limb[i] = VAND(sel, FP52_VEC_MASK);
    }
}

static inline void
fp8_cond_sub_2p(fp8_52 *r, const fp8_52 *a)
{
    __m512i c = VZERO;
    __m512i t[FP52_LIMBS];

    for (int i = 0; i < FP52_LIMBS; i++) {
        t[i] = VSUB(VSUB(a->limb[i], VSET1(P52_X2[i])), c);
        c = VSHR(t[i], 63);
    }

    const __mmask8 smask = _mm512_cmpeq_epi64_mask(c, VZERO);
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = VAND(VMBLEND(smask, a->limb[i], t[i]), FP52_VEC_MASK);
    }
}

static inline void
fp8_cond_sub_4p(fp8_52 *r, const fp8_52 *a)
{
    __m512i c = VZERO;
    __m512i t[FP52_LIMBS];

    for (int i = 0; i < FP52_LIMBS; i++) {
        t[i] = VSUB(VSUB(a->limb[i], VSET1(P52_X4[i])), c);
        c = VSHR(t[i], 63);
    }

    const __mmask8 smask = _mm512_cmpeq_epi64_mask(c, VZERO);
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = VAND(VMBLEND(smask, a->limb[i], t[i]), FP52_VEC_MASK);
    }
}

static inline void
fp8_add_mod(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    fp8_add_raw_carry(r, a, b);
    fp8_cond_sub_2p(r, r);
    fp8_cond_sub_p(r, r);
}

static inline void
fp8_sub_raw(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    const __m512i one = VSET1(1);
    __m512i c = VZERO;

    for (int i = 0; i < FP52_LIMBS; i++) {
        const __m512i p = VSET1(P52[i]);
        const __m512i t = VADD(VADD(a->limb[i], p), c);  // t = a + p + c
        r->limb[i] = VAND(t, FP52_VEC_MASK);
        c = VSHR(t, FP52_RADIX);
    }

    c = VZERO;
    for (int i = 0; i < FP52_LIMBS; i++) {
        const __m512i t = VSUB(VSUB(r->limb[i], b->limb[i]), c);
        const __m512i s = VSRA(t, 63);
        c = VAND(s, one);                             // c = borrow bit per lane
        r->limb[i] = VAND(t, FP52_VEC_MASK);
    }
}

static inline void
fp8_sub_mod(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    fp8_sub_add2p(r, a, b);
    fp8_cond_sub_2p(r, r);
    fp8_cond_sub_p(r, r);
}

static inline void
fp4_load_scalar(fp4_52 *vec, const uint64_t scalar[9])
{
    vec->zmm[0] = VSET(scalar[5], scalar[0], scalar[5], scalar[0],
                       scalar[5], scalar[0], scalar[5], scalar[0]);
    vec->zmm[1] = VSET(scalar[6], scalar[1], scalar[6], scalar[1],
                       scalar[6], scalar[1], scalar[6], scalar[1]);
    vec->zmm[2] = VSET(scalar[7], scalar[2], scalar[7], scalar[2],
                       scalar[7], scalar[2], scalar[7], scalar[2]);
    vec->zmm[3] = VSET(scalar[8], scalar[3], scalar[8], scalar[3],
                       scalar[8], scalar[3], scalar[8], scalar[3]);
    vec->zmm[4] = VSET(0, scalar[4], 0, scalar[4], 0, scalar[4], 0, scalar[4]);
}

static inline void
fp4_cond_sub_p(fp4_52 *r, const fp4_52 *a)
{
    fp4_52 p;
    fp4_52 diff;
    const __m512i one = VSET1(1);
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i t, s, c = VZERO;

    fp4_load_scalar(&p, P52);

    diff.zmm[0] = VZERO;  diff.zmm[1] = VZERO;  diff.zmm[2] = VZERO;
    diff.zmm[3] = VZERO;  diff.zmm[4] = VZERO;

    // Subtract p over limbs 0..4 in even lanes.
    t = VMSUB(VZERO, MASK_LO, a->zmm[0], p.zmm[0]);
    t = VMSUB(t, MASK_LO, t, c);
    diff.zmm[0] = VMAND(diff.zmm[0], MASK_LO, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[1], p.zmm[1]);
    t = VMSUB(t, MASK_LO, t, c);
    diff.zmm[1] = VMAND(diff.zmm[1], MASK_LO, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[2], p.zmm[2]);
    t = VMSUB(t, MASK_LO, t, c);
    diff.zmm[2] = VMAND(diff.zmm[2], MASK_LO, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[3], p.zmm[3]);
    t = VMSUB(t, MASK_LO, t, c);
    diff.zmm[3] = VMAND(diff.zmm[3], MASK_LO, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[4], p.zmm[4]);
    t = VMSUB(t, MASK_LO, t, c);
    diff.zmm[4] = VMAND(diff.zmm[4], MASK_LO, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);

    // Carry the borrow from limb4 to limb5 by swapping each 4x2 pair.
    c = VPERMV(pair_idx, c);

    // Continue over limbs 5..8 in odd lanes.
    t = VMSUB(diff.zmm[0], MASK_HI, a->zmm[0], p.zmm[0]);
    t = VMSUB(t, MASK_HI, t, c);
    diff.zmm[0] = VMAND(diff.zmm[0], MASK_HI, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);
    t = VMSUB(diff.zmm[1], MASK_HI, a->zmm[1], p.zmm[1]);
    t = VMSUB(t, MASK_HI, t, c);
    diff.zmm[1] = VMAND(diff.zmm[1], MASK_HI, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);
    t = VMSUB(diff.zmm[2], MASK_HI, a->zmm[2], p.zmm[2]);
    t = VMSUB(t, MASK_HI, t, c);
    diff.zmm[2] = VMAND(diff.zmm[2], MASK_HI, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);
    t = VMSUB(diff.zmm[3], MASK_HI, a->zmm[3], p.zmm[3]);
    t = VMSUB(t, MASK_HI, t, c);
    diff.zmm[3] = VMAND(diff.zmm[3], MASK_HI, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);

    const __mmask8 m_hi = _mm512_test_epi64_mask(c, one);
    const __mmask8 m_pair = (m_hi | (m_hi >> 1));

    r->zmm[0] = VMBLEND(m_pair, diff.zmm[0], a->zmm[0]);
    r->zmm[1] = VMBLEND(m_pair, diff.zmm[1], a->zmm[1]);
    r->zmm[2] = VMBLEND(m_pair, diff.zmm[2], a->zmm[2]);
    r->zmm[3] = VMBLEND(m_pair, diff.zmm[3], a->zmm[3]);
    r->zmm[4] = VMBLEND(m_pair, diff.zmm[4], a->zmm[4]);
    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
}

static inline void
fp4_add_raw(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i t, c = VZERO;

    r->zmm[0] = VZERO;  r->zmm[1] = VZERO;  r->zmm[2] = VZERO;
    r->zmm[3] = VZERO;  r->zmm[4] = VZERO;

    // Add limbs 0..4 in even lanes.
    t = VMADD(VZERO, MASK_LO, a->zmm[0], b->zmm[0]);
    t = VMADD(t, MASK_LO, t, c);
    r->zmm[0] = VMAND(r->zmm[0], MASK_LO, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_LO, VSHR(t, FP52_RADIX));
    t = VMADD(VZERO, MASK_LO, a->zmm[1], b->zmm[1]);
    t = VMADD(t, MASK_LO, t, c);
    r->zmm[1] = VMAND(r->zmm[1], MASK_LO, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_LO, VSHR(t, FP52_RADIX));
    t = VMADD(VZERO, MASK_LO, a->zmm[2], b->zmm[2]);
    t = VMADD(t, MASK_LO, t, c);
    r->zmm[2] = VMAND(r->zmm[2], MASK_LO, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_LO, VSHR(t, FP52_RADIX));
    t = VMADD(VZERO, MASK_LO, a->zmm[3], b->zmm[3]);
    t = VMADD(t, MASK_LO, t, c);
    r->zmm[3] = VMAND(r->zmm[3], MASK_LO, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_LO, VSHR(t, FP52_RADIX));
    t = VMADD(VZERO, MASK_LO, a->zmm[4], b->zmm[4]);
    t = VMADD(t, MASK_LO, t, c);
    r->zmm[4] = VMAND(r->zmm[4], MASK_LO, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_LO, VSHR(t, FP52_RADIX));

    // Carry from limb4 to limb5 inside each 4x2 pair.
    c = VPERMV(pair_idx, c);

    // Add limbs 5..8 in odd lanes.
    t = VMADD(r->zmm[0], MASK_HI, a->zmm[0], b->zmm[0]);
    t = VMADD(t, MASK_HI, t, c);
    r->zmm[0] = VMAND(r->zmm[0], MASK_HI, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_HI, VSHR(t, FP52_RADIX));
    t = VMADD(r->zmm[1], MASK_HI, a->zmm[1], b->zmm[1]);
    t = VMADD(t, MASK_HI, t, c);
    r->zmm[1] = VMAND(r->zmm[1], MASK_HI, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_HI, VSHR(t, FP52_RADIX));
    t = VMADD(r->zmm[2], MASK_HI, a->zmm[2], b->zmm[2]);
    t = VMADD(t, MASK_HI, t, c);
    r->zmm[2] = VMAND(r->zmm[2], MASK_HI, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_HI, VSHR(t, FP52_RADIX));
    t = VMADD(r->zmm[3], MASK_HI, a->zmm[3], b->zmm[3]);
    t = VMADD(t, MASK_HI, t, c);
    r->zmm[3] = VMAND(r->zmm[3], MASK_HI, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_HI, VSHR(t, FP52_RADIX));

    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
}

static inline void
fp4_add_mod(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
    if (r == a || r == b) {
        fp4_52 a_copy = *a;
        fp4_52 b_copy = *b;
        fp4_add_raw(r, &a_copy, &b_copy);
    } else {
        fp4_add_raw(r, a, b);
    }
    fp4_cond_sub_p(r, r);
}

static inline __mmask8
fp4_sub_raw(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
    const __m512i one = VSET1(1);
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i t, s, c = VZERO;

    r->zmm[0] = VZERO;  r->zmm[1] = VZERO;  r->zmm[2] = VZERO;
    r->zmm[3] = VZERO;  r->zmm[4] = VZERO;

    // Subtract limbs 0..4 in even lanes.
    t = VMSUB(VZERO, MASK_LO, a->zmm[0], b->zmm[0]);
    t = VMSUB(t, MASK_LO, t, c);
    r->zmm[0] = VMAND(r->zmm[0], MASK_LO, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[1], b->zmm[1]);
    t = VMSUB(t, MASK_LO, t, c);
    r->zmm[1] = VMAND(r->zmm[1], MASK_LO, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[2], b->zmm[2]);
    t = VMSUB(t, MASK_LO, t, c);
    r->zmm[2] = VMAND(r->zmm[2], MASK_LO, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[3], b->zmm[3]);
    t = VMSUB(t, MASK_LO, t, c);
    r->zmm[3] = VMAND(r->zmm[3], MASK_LO, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[4], b->zmm[4]);
    t = VMSUB(t, MASK_LO, t, c);
    r->zmm[4] = VMAND(r->zmm[4], MASK_LO, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);

    // Carry the borrow from limb4 to limb5 inside each 4x2 pair.
    c = VPERMV(pair_idx, c);

    // Subtract limbs 5..8 in odd lanes.
    t = VMSUB(r->zmm[0], MASK_HI, a->zmm[0], b->zmm[0]);
    t = VMSUB(t, MASK_HI, t, c);
    r->zmm[0] = VMAND(r->zmm[0], MASK_HI, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);
    t = VMSUB(r->zmm[1], MASK_HI, a->zmm[1], b->zmm[1]);
    t = VMSUB(t, MASK_HI, t, c);
    r->zmm[1] = VMAND(r->zmm[1], MASK_HI, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);
    t = VMSUB(r->zmm[2], MASK_HI, a->zmm[2], b->zmm[2]);
    t = VMSUB(t, MASK_HI, t, c);
    r->zmm[2] = VMAND(r->zmm[2], MASK_HI, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);
    t = VMSUB(r->zmm[3], MASK_HI, a->zmm[3], b->zmm[3]);
    t = VMSUB(t, MASK_HI, t, c);
    r->zmm[3] = VMAND(r->zmm[3], MASK_HI, t, FP52_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);

    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);

    const __mmask8 m_hi = _mm512_test_epi64_mask(c, one);
    return (m_hi | (m_hi >> 1));
}

static inline void
fp4_cond_add_p(fp4_52 *r, __mmask8 add_mask_pair)
{
    fp4_52 p;
    const __mmask8 k_lo = add_mask_pair & MASK_LO;
    const __mmask8 k_hi = add_mask_pair & MASK_HI;
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i t, c = VZERO;

    fp4_load_scalar(&p, P52);

    // Add p over limbs 0..4 in even lanes selected by k_lo.
    t = VMADD(r->zmm[0], k_lo, r->zmm[0], p.zmm[0]);
    t = VMADD(t, k_lo, t, c);
    r->zmm[0] = VMAND(r->zmm[0], k_lo, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_lo, VSHR(t, FP52_RADIX));
    t = VMADD(r->zmm[1], k_lo, r->zmm[1], p.zmm[1]);
    t = VMADD(t, k_lo, t, c);
    r->zmm[1] = VMAND(r->zmm[1], k_lo, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_lo, VSHR(t, FP52_RADIX));
    t = VMADD(r->zmm[2], k_lo, r->zmm[2], p.zmm[2]);
    t = VMADD(t, k_lo, t, c);
    r->zmm[2] = VMAND(r->zmm[2], k_lo, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_lo, VSHR(t, FP52_RADIX));
    t = VMADD(r->zmm[3], k_lo, r->zmm[3], p.zmm[3]);
    t = VMADD(t, k_lo, t, c);
    r->zmm[3] = VMAND(r->zmm[3], k_lo, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_lo, VSHR(t, FP52_RADIX));
    t = VMADD(r->zmm[4], k_lo, r->zmm[4], p.zmm[4]);
    t = VMADD(t, k_lo, t, c);
    r->zmm[4] = VMAND(r->zmm[4], k_lo, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_lo, VSHR(t, FP52_RADIX));

    // Carry from limb4 to limb5 inside each selected 4x2 pair.
    c = VPERMV(pair_idx, c);

    // Add p over limbs 5..8 in odd lanes selected by k_hi.
    t = VMADD(r->zmm[0], k_hi, r->zmm[0], p.zmm[0]);
    t = VMADD(t, k_hi, t, c);
    r->zmm[0] = VMAND(r->zmm[0], k_hi, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_hi, VSHR(t, FP52_RADIX));
    t = VMADD(r->zmm[1], k_hi, r->zmm[1], p.zmm[1]);
    t = VMADD(t, k_hi, t, c);
    r->zmm[1] = VMAND(r->zmm[1], k_hi, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_hi, VSHR(t, FP52_RADIX));
    t = VMADD(r->zmm[2], k_hi, r->zmm[2], p.zmm[2]);
    t = VMADD(t, k_hi, t, c);
    r->zmm[2] = VMAND(r->zmm[2], k_hi, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_hi, VSHR(t, FP52_RADIX));
    t = VMADD(r->zmm[3], k_hi, r->zmm[3], p.zmm[3]);
    t = VMADD(t, k_hi, t, c);
    r->zmm[3] = VMAND(r->zmm[3], k_hi, t, FP52_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_hi, VSHR(t, FP52_RADIX));

    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
}

static inline void
fp4_sub_mod(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
    if (r == a || r == b) {
        fp4_52 a_copy = *a;
        fp4_52 b_copy = *b;
        __mmask8 borrow_pair = fp4_sub_raw(r, &a_copy, &b_copy);
        fp4_cond_add_p(r, borrow_pair);
        return;
    }

    __mmask8 borrow_pair = fp4_sub_raw(r, a, b);  // borrow_pair==1 on (lo,hi) if a<b
    fp4_cond_add_p(r, borrow_pair);               // if a<b, add p
}


#endif // FP431_VEC_H
