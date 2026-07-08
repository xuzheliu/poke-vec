#ifndef FP431_R51_VEC_H
#define FP431_R51_VEC_H

#include "fp431_r51_vec_params.h"
#include "../r52p431/include/internal.h"

#include <stdint.h>

#define FP51_PRODUCT_HIGH_LIMBS (FP51_PRODUCT_LIMBS - 2)

/*
 * AVX-512IFMA splits products at bit 52.  RADIX-51 high halves therefore carry
 * one extra factor of two when they are added into the next 51-bit limb.
 */
#define VMACHI51(X, Y, Z) VADD(VMACHI((X), (Y), (Z)), VMACHI(VZERO, (Y), (Z)))

/*
 * lvl1 P431/RADIX-51 vector field helpers.
 *
 * This header is intentionally kept under poke_lvl1 because the exposed
 * constants, limb count, and fp4/fp8 layouts are tied to P431.  Multiplication,
 * squaring, packing, and REDC implementations live in fp431_r51_vec.c; only the
 * add/sub correction helpers remain inline for low-level schedule use.
 */

void
fp8_51_load(fp8_51 *r, const uint64_t a[FP51_LIMBS]);
void
fp8_51_pack(fp8_51 *r, const fp51_t arr[8]);
void
fp8_51_unpack(fp51_t arr[8], const fp8_51 *a);
void
fp8_51_product(__m512i z[FP51_PRODUCT_LIMBS], const fp8_51 *a, const fp8_51 *b);
void
fp8_51_prod_norm(__m512i z[FP51_PRODUCT_LIMBS]);
void
fp8_51_mul(fp8_51 *r, const fp8_51 *a, const fp8_51 *b);
void
fp8_51_sqr_product(__m512i z[FP51_PRODUCT_LIMBS], const fp8_51 *a);
void
fp8_51_rdc(fp8_51 *r, const __m512i in[FP51_PRODUCT_LIMBS]);
void
fp8_51_rdc_signed(fp8_51 *r, const __m512i in[FP51_PRODUCT_LIMBS]);
void
fp8_51_rdcsgn(fp8_51 *r, __m512i z[FP51_PRODUCT_LIMBS]);
void
fp8_51_sqr(fp8_51 *r, const fp8_51 *a);
void
fp4_51_pack(fp4_51 *r, const fp51_t arr[4]);
void
fp4_51_unpack(fp51_t arr[4], const fp4_51 *a);
void
fp4_51_product_raw(__m512i z[FP51_PRODUCT_LIMBS],
                  __m512i h[FP51_PRODUCT_HIGH_LIMBS],
                  const fp4_51 *a, const fp4_51 *b);
void
fp4_51_product(__m512i z[FP51_PRODUCT_LIMBS], const fp4_51 *a, const fp4_51 *b);
void
fp4_51_sqr_product_raw(__m512i z[FP51_PRODUCT_LIMBS],
                      __m512i h[FP51_PRODUCT_HIGH_LIMBS],
                      const fp4_51 *a);
void
fp4_51_sqr_product(__m512i z[FP51_PRODUCT_LIMBS], const fp4_51 *a);
void
fp4_51_redc(fp4_51 *r, __m512i z[FP51_PRODUCT_LIMBS]);
void
fp4_51_rdc(fp4_51 *r, const __m512i in[FP51_PRODUCT_LIMBS]);
void
fp4_51_rdcsgn(fp4_51 *r, __m512i z[FP51_PRODUCT_LIMBS]);
void
fp4_51_mul(fp4_51 *r, const fp4_51 *a, const fp4_51 *b);
void
fp4_51_sqr(fp4_51 *r, const fp4_51 *a);

static inline void
mp8_51_add(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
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
fp8_51_add_raw(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    mp8_51_add(r, a, b);
}

static inline void
mp8_51_add_const(fp8_51 *r, const fp8_51 *a, const uint64_t cst[FP51_LIMBS])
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
mp8_51_sub_noborrow(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    __m512i c = VZERO;

    for (int i = 0; i < FP51_LIMBS; i++) {
        const __m512i t = VSUB(VSUB(a->limb[i], b->limb[i]), c);
        c = VSHR(t, 63);
        r->limb[i] = VAND(t, FP51_VEC_MASK);
    }
}

static inline void
fp8_51_sub_add2p(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    fp8_51 t;

    mp8_51_add_const(&t, a, P51_X2);
    mp8_51_sub_noborrow(r, &t, b);
}

static inline void
fp8_51_sub_add4p(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    fp8_51 t;

    mp8_51_add_const(&t, a, P51_X4);
    mp8_51_sub_noborrow(r, &t, b);
}

static inline void
fp8_51_sub_add8p(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    fp8_51 t;

    mp8_51_add_const(&t, a, P51_X8);
    mp8_51_sub_noborrow(r, &t, b);
}

static inline void
fp8_51_cond_subp(fp8_51 *r, const fp8_51 *a)
{
    __m512i c = VZERO;
    __m512i t[FP51_LIMBS];

    for (int i = 0; i < FP51_LIMBS; i++) {
        const __m512i p = VSET1(P51[i]);

        t[i] = VSUB(VSUB(a->limb[i], p), c);   // t = a - p - c
        c = VSHR(t[i], 63);                    // c = borrow bit per lane
    }

    const __mmask8 smask = _mm512_cmpeq_epi64_mask(c, VZERO);
    for (int i = 0; i < FP51_LIMBS; i++) {
        const __m512i sel = VMBLEND(smask, a->limb[i], t[i]);
        r->limb[i] = VAND(sel, FP51_VEC_MASK);
    }
}

static inline void
fp8_51_cond_sub2p(fp8_51 *r, const fp8_51 *a)
{
    __m512i c = VZERO;
    __m512i t[FP51_LIMBS];

    for (int i = 0; i < FP51_LIMBS; i++) {
        t[i] = VSUB(VSUB(a->limb[i], VSET1(P51_X2[i])), c);
        c = VSHR(t[i], 63);
    }

    const __mmask8 smask = _mm512_cmpeq_epi64_mask(c, VZERO);
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = VAND(VMBLEND(smask, a->limb[i], t[i]), FP51_VEC_MASK);
    }
}

static inline void
fp8_51_cond_sub4p(fp8_51 *r, const fp8_51 *a)
{
    __m512i c = VZERO;
    __m512i t[FP51_LIMBS];

    for (int i = 0; i < FP51_LIMBS; i++) {
        t[i] = VSUB(VSUB(a->limb[i], VSET1(P51_X4[i])), c);
        c = VSHR(t[i], 63);
    }

    const __mmask8 smask = _mm512_cmpeq_epi64_mask(c, VZERO);
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = VAND(VMBLEND(smask, a->limb[i], t[i]), FP51_VEC_MASK);
    }
}

static inline void
fp8_51_add(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    fp8_51_add_raw(r, a, b);
    fp8_51_cond_sub2p(r, r);
    fp8_51_cond_subp(r, r);
}

static inline void
fp8_51_sub_raw(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    const __m512i one = VSET1(1);
    __m512i c = VZERO;

    for (int i = 0; i < FP51_LIMBS; i++) {
        const __m512i p = VSET1(P51[i]);
        const __m512i t = VADD(VADD(a->limb[i], p), c);  // t = a + p + c
        r->limb[i] = VAND(t, FP51_VEC_MASK);
        c = VSHR(t, FP51_RADIX);
    }

    c = VZERO;
    for (int i = 0; i < FP51_LIMBS; i++) {
        const __m512i t = VSUB(VSUB(r->limb[i], b->limb[i]), c);
        const __m512i s = VSRA(t, 63);
        c = VAND(s, one);                             // c = borrow bit per lane
        r->limb[i] = VAND(t, FP51_VEC_MASK);
    }
}

static inline void
fp8_51_sub(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    fp8_51_sub_add2p(r, a, b);
    fp8_51_cond_sub2p(r, r);
    fp8_51_cond_subp(r, r);
}

static inline void
fp4_51_load(fp4_51 *vec, const uint64_t scalar[9])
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
fp4_51_cond_subp(fp4_51 *r, const fp4_51 *a)
{
    fp4_51 p;
    fp4_51 diff;
    const __m512i one = VSET1(1);
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i t, s, c = VZERO;

    fp4_51_load(&p, P51);

    diff.zmm[0] = VZERO;  diff.zmm[1] = VZERO;  diff.zmm[2] = VZERO;
    diff.zmm[3] = VZERO;  diff.zmm[4] = VZERO;

    // Subtract p over limbs 0..4 in even lanes.
    t = VMSUB(VZERO, MASK_LO, a->zmm[0], p.zmm[0]);
    t = VMSUB(t, MASK_LO, t, c);
    diff.zmm[0] = VMAND(diff.zmm[0], MASK_LO, t, FP51_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[1], p.zmm[1]);
    t = VMSUB(t, MASK_LO, t, c);
    diff.zmm[1] = VMAND(diff.zmm[1], MASK_LO, t, FP51_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[2], p.zmm[2]);
    t = VMSUB(t, MASK_LO, t, c);
    diff.zmm[2] = VMAND(diff.zmm[2], MASK_LO, t, FP51_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[3], p.zmm[3]);
    t = VMSUB(t, MASK_LO, t, c);
    diff.zmm[3] = VMAND(diff.zmm[3], MASK_LO, t, FP51_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[4], p.zmm[4]);
    t = VMSUB(t, MASK_LO, t, c);
    diff.zmm[4] = VMAND(diff.zmm[4], MASK_LO, t, FP51_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);

    // Carry the borrow from limb4 to limb5 by swapping each 4x2 pair.
    c = VPERMV(pair_idx, c);

    // Continue over limbs 5..8 in odd lanes.
    t = VMSUB(diff.zmm[0], MASK_HI, a->zmm[0], p.zmm[0]);
    t = VMSUB(t, MASK_HI, t, c);
    diff.zmm[0] = VMAND(diff.zmm[0], MASK_HI, t, FP51_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);
    t = VMSUB(diff.zmm[1], MASK_HI, a->zmm[1], p.zmm[1]);
    t = VMSUB(t, MASK_HI, t, c);
    diff.zmm[1] = VMAND(diff.zmm[1], MASK_HI, t, FP51_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);
    t = VMSUB(diff.zmm[2], MASK_HI, a->zmm[2], p.zmm[2]);
    t = VMSUB(t, MASK_HI, t, c);
    diff.zmm[2] = VMAND(diff.zmm[2], MASK_HI, t, FP51_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);
    t = VMSUB(diff.zmm[3], MASK_HI, a->zmm[3], p.zmm[3]);
    t = VMSUB(t, MASK_HI, t, c);
    diff.zmm[3] = VMAND(diff.zmm[3], MASK_HI, t, FP51_VEC_MASK);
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
fp4_51_add_raw(fp4_51 *r, const fp4_51 *a, const fp4_51 *b)
{
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i t, c = VZERO;

    r->zmm[0] = VZERO;  r->zmm[1] = VZERO;  r->zmm[2] = VZERO;
    r->zmm[3] = VZERO;  r->zmm[4] = VZERO;

    // Add limbs 0..4 in even lanes.
    t = VMADD(VZERO, MASK_LO, a->zmm[0], b->zmm[0]);
    t = VMADD(t, MASK_LO, t, c);
    r->zmm[0] = VMAND(r->zmm[0], MASK_LO, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_LO, VSHR(t, FP51_RADIX));
    t = VMADD(VZERO, MASK_LO, a->zmm[1], b->zmm[1]);
    t = VMADD(t, MASK_LO, t, c);
    r->zmm[1] = VMAND(r->zmm[1], MASK_LO, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_LO, VSHR(t, FP51_RADIX));
    t = VMADD(VZERO, MASK_LO, a->zmm[2], b->zmm[2]);
    t = VMADD(t, MASK_LO, t, c);
    r->zmm[2] = VMAND(r->zmm[2], MASK_LO, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_LO, VSHR(t, FP51_RADIX));
    t = VMADD(VZERO, MASK_LO, a->zmm[3], b->zmm[3]);
    t = VMADD(t, MASK_LO, t, c);
    r->zmm[3] = VMAND(r->zmm[3], MASK_LO, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_LO, VSHR(t, FP51_RADIX));
    t = VMADD(VZERO, MASK_LO, a->zmm[4], b->zmm[4]);
    t = VMADD(t, MASK_LO, t, c);
    r->zmm[4] = VMAND(r->zmm[4], MASK_LO, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_LO, VSHR(t, FP51_RADIX));

    // Carry from limb4 to limb5 inside each 4x2 pair.
    c = VPERMV(pair_idx, c);

    // Add limbs 5..8 in odd lanes.
    t = VMADD(r->zmm[0], MASK_HI, a->zmm[0], b->zmm[0]);
    t = VMADD(t, MASK_HI, t, c);
    r->zmm[0] = VMAND(r->zmm[0], MASK_HI, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_HI, VSHR(t, FP51_RADIX));
    t = VMADD(r->zmm[1], MASK_HI, a->zmm[1], b->zmm[1]);
    t = VMADD(t, MASK_HI, t, c);
    r->zmm[1] = VMAND(r->zmm[1], MASK_HI, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_HI, VSHR(t, FP51_RADIX));
    t = VMADD(r->zmm[2], MASK_HI, a->zmm[2], b->zmm[2]);
    t = VMADD(t, MASK_HI, t, c);
    r->zmm[2] = VMAND(r->zmm[2], MASK_HI, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_HI, VSHR(t, FP51_RADIX));
    t = VMADD(r->zmm[3], MASK_HI, a->zmm[3], b->zmm[3]);
    t = VMADD(t, MASK_HI, t, c);
    r->zmm[3] = VMAND(r->zmm[3], MASK_HI, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(MASK_HI, VSHR(t, FP51_RADIX));

    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
}

static inline void
fp4_51_add(fp4_51 *r, const fp4_51 *a, const fp4_51 *b)
{
    if (r == a || r == b) {
        fp4_51 a_copy = *a;
        fp4_51 b_copy = *b;
        fp4_51_add_raw(r, &a_copy, &b_copy);
    } else {
        fp4_51_add_raw(r, a, b);
    }
    fp4_51_cond_subp(r, r);
}

static inline __mmask8
fp4_51_sub_raw(fp4_51 *r, const fp4_51 *a, const fp4_51 *b)
{
    const __m512i one = VSET1(1);
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i t, s, c = VZERO;

    r->zmm[0] = VZERO;  r->zmm[1] = VZERO;  r->zmm[2] = VZERO;
    r->zmm[3] = VZERO;  r->zmm[4] = VZERO;

    // Subtract limbs 0..4 in even lanes.
    t = VMSUB(VZERO, MASK_LO, a->zmm[0], b->zmm[0]);
    t = VMSUB(t, MASK_LO, t, c);
    r->zmm[0] = VMAND(r->zmm[0], MASK_LO, t, FP51_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[1], b->zmm[1]);
    t = VMSUB(t, MASK_LO, t, c);
    r->zmm[1] = VMAND(r->zmm[1], MASK_LO, t, FP51_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[2], b->zmm[2]);
    t = VMSUB(t, MASK_LO, t, c);
    r->zmm[2] = VMAND(r->zmm[2], MASK_LO, t, FP51_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[3], b->zmm[3]);
    t = VMSUB(t, MASK_LO, t, c);
    r->zmm[3] = VMAND(r->zmm[3], MASK_LO, t, FP51_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);
    t = VMSUB(VZERO, MASK_LO, a->zmm[4], b->zmm[4]);
    t = VMSUB(t, MASK_LO, t, c);
    r->zmm[4] = VMAND(r->zmm[4], MASK_LO, t, FP51_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_LO, c);

    // Carry the borrow from limb4 to limb5 inside each 4x2 pair.
    c = VPERMV(pair_idx, c);

    // Subtract limbs 5..8 in odd lanes.
    t = VMSUB(r->zmm[0], MASK_HI, a->zmm[0], b->zmm[0]);
    t = VMSUB(t, MASK_HI, t, c);
    r->zmm[0] = VMAND(r->zmm[0], MASK_HI, t, FP51_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);
    t = VMSUB(r->zmm[1], MASK_HI, a->zmm[1], b->zmm[1]);
    t = VMSUB(t, MASK_HI, t, c);
    r->zmm[1] = VMAND(r->zmm[1], MASK_HI, t, FP51_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);
    t = VMSUB(r->zmm[2], MASK_HI, a->zmm[2], b->zmm[2]);
    t = VMSUB(t, MASK_HI, t, c);
    r->zmm[2] = VMAND(r->zmm[2], MASK_HI, t, FP51_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);
    t = VMSUB(r->zmm[3], MASK_HI, a->zmm[3], b->zmm[3]);
    t = VMSUB(t, MASK_HI, t, c);
    r->zmm[3] = VMAND(r->zmm[3], MASK_HI, t, FP51_VEC_MASK);
    s = VSRA(t, 63);
    c = VAND(s, one);
    c = _mm512_maskz_mov_epi64(MASK_HI, c);

    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);

    const __mmask8 m_hi = _mm512_test_epi64_mask(c, one);
    return (m_hi | (m_hi >> 1));
}

static inline void
fp4_51_cond_addp(fp4_51 *r, __mmask8 add_mask_pair)
{
    fp4_51 p;
    const __mmask8 k_lo = add_mask_pair & MASK_LO;
    const __mmask8 k_hi = add_mask_pair & MASK_HI;
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i t, c = VZERO;

    fp4_51_load(&p, P51);

    // Add p over limbs 0..4 in even lanes selected by k_lo.
    t = VMADD(r->zmm[0], k_lo, r->zmm[0], p.zmm[0]);
    t = VMADD(t, k_lo, t, c);
    r->zmm[0] = VMAND(r->zmm[0], k_lo, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_lo, VSHR(t, FP51_RADIX));
    t = VMADD(r->zmm[1], k_lo, r->zmm[1], p.zmm[1]);
    t = VMADD(t, k_lo, t, c);
    r->zmm[1] = VMAND(r->zmm[1], k_lo, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_lo, VSHR(t, FP51_RADIX));
    t = VMADD(r->zmm[2], k_lo, r->zmm[2], p.zmm[2]);
    t = VMADD(t, k_lo, t, c);
    r->zmm[2] = VMAND(r->zmm[2], k_lo, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_lo, VSHR(t, FP51_RADIX));
    t = VMADD(r->zmm[3], k_lo, r->zmm[3], p.zmm[3]);
    t = VMADD(t, k_lo, t, c);
    r->zmm[3] = VMAND(r->zmm[3], k_lo, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_lo, VSHR(t, FP51_RADIX));
    t = VMADD(r->zmm[4], k_lo, r->zmm[4], p.zmm[4]);
    t = VMADD(t, k_lo, t, c);
    r->zmm[4] = VMAND(r->zmm[4], k_lo, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_lo, VSHR(t, FP51_RADIX));

    // Carry from limb4 to limb5 inside each selected 4x2 pair.
    c = VPERMV(pair_idx, c);

    // Add p over limbs 5..8 in odd lanes selected by k_hi.
    t = VMADD(r->zmm[0], k_hi, r->zmm[0], p.zmm[0]);
    t = VMADD(t, k_hi, t, c);
    r->zmm[0] = VMAND(r->zmm[0], k_hi, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_hi, VSHR(t, FP51_RADIX));
    t = VMADD(r->zmm[1], k_hi, r->zmm[1], p.zmm[1]);
    t = VMADD(t, k_hi, t, c);
    r->zmm[1] = VMAND(r->zmm[1], k_hi, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_hi, VSHR(t, FP51_RADIX));
    t = VMADD(r->zmm[2], k_hi, r->zmm[2], p.zmm[2]);
    t = VMADD(t, k_hi, t, c);
    r->zmm[2] = VMAND(r->zmm[2], k_hi, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_hi, VSHR(t, FP51_RADIX));
    t = VMADD(r->zmm[3], k_hi, r->zmm[3], p.zmm[3]);
    t = VMADD(t, k_hi, t, c);
    r->zmm[3] = VMAND(r->zmm[3], k_hi, t, FP51_VEC_MASK);
    c = _mm512_maskz_mov_epi64(k_hi, VSHR(t, FP51_RADIX));

    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
}

static inline void
fp4_51_sub(fp4_51 *r, const fp4_51 *a, const fp4_51 *b)
{
    if (r == a || r == b) {
        fp4_51 a_copy = *a;
        fp4_51 b_copy = *b;
        __mmask8 borrow_pair = fp4_51_sub_raw(r, &a_copy, &b_copy);
        fp4_51_cond_addp(r, borrow_pair);
        return;
    }

    __mmask8 borrow_pair = fp4_51_sub_raw(r, a, b);  // borrow_pair==1 on (lo,hi) if a<b
    fp4_51_cond_addp(r, borrow_pair);               // if a<b, add p
}


#endif // FP431_R51_VEC_H
