#ifndef POKE_TEST_FP52_ARITH_H
#define POKE_TEST_FP52_ARITH_H

#include "../r52p431/fp431_vec.h"

/* Test/benchmark-only modular compositions. The 4x1w name denotes four
 * field elements; storage splits each element across two physical lanes.
 * Packed add/sub take canonical a,b<p and return r<p. Exact aliasing is
 * supported. On borrow, a-b is held modulo R=2^(52*9); adding p modulo R
 * recovers a-b+p. Discarding the final carry is intentional. */

static inline void
fp_add_8x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    mp_add8x1w(r, a, b);
    fp_condsub2p_8x1w(r, r);
    fp_condsubp_8x1w(r, r);
}

static inline void
fp_sub_8x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b)
{
    mp_subadd8x1w(r, a, b, P52_X2);
    fp_condsub2p_8x1w(r, r);
    fp_condsubp_8x1w(r, r);
}

static inline void
mp_condsubp_4x1w(fp4_52 *r, const fp4_52 *a)
{
    fp4_52 p;
    fp4_52 diff;
    const __m512i one = VSET1(1);
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i t, s, c = VZERO;

    p.zmm[0] = VSET(P52[5], P52[0], P52[5], P52[0], P52[5], P52[0], P52[5], P52[0]);
    p.zmm[1] = VSET(P52[6], P52[1], P52[6], P52[1], P52[6], P52[1], P52[6], P52[1]);
    p.zmm[2] = VSET(P52[7], P52[2], P52[7], P52[2], P52[7], P52[2], P52[7], P52[2]);
    p.zmm[3] = VSET(P52[8], P52[3], P52[8], P52[3], P52[8], P52[3], P52[8], P52[3]);
    p.zmm[4] = VSET(0, P52[4], 0, P52[4], 0, P52[4], 0, P52[4]);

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
fp_add_4x1w(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
    if (r == a || r == b) {
        fp4_52 a_copy = *a;
        fp4_52 b_copy = *b;
        mp_add4x2w(r, &a_copy, &b_copy);
    } else {
        mp_add4x2w(r, a, b);
    }
    mp_condsubp_4x1w(r, r);
}

static inline void
mp_condaddp_4x1w(fp4_52 *r, __mmask8 add_mask_pair)
{
    fp4_52 p;
    const __mmask8 k_lo = add_mask_pair & MASK_LO;
    const __mmask8 k_hi = add_mask_pair & MASK_HI;
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i t, c = VZERO;

    p.zmm[0] = VSET(P52[5], P52[0], P52[5], P52[0], P52[5], P52[0], P52[5], P52[0]);
    p.zmm[1] = VSET(P52[6], P52[1], P52[6], P52[1], P52[6], P52[1], P52[6], P52[1]);
    p.zmm[2] = VSET(P52[7], P52[2], P52[7], P52[2], P52[7], P52[2], P52[7], P52[2]);
    p.zmm[3] = VSET(P52[8], P52[3], P52[8], P52[3], P52[8], P52[3], P52[8], P52[3]);
    p.zmm[4] = VSET(0, P52[4], 0, P52[4], 0, P52[4], 0, P52[4]);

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
fp_sub_4x1w(fp4_52 *r, const fp4_52 *a, const fp4_52 *b)
{
    if (r == a || r == b) {
        fp4_52 a_copy = *a;
        fp4_52 b_copy = *b;
        __mmask8 borrow_pair = mp_sub4x2w(r, &a_copy, &b_copy);
        mp_condaddp_4x1w(r, borrow_pair);
        return;
    }

    __mmask8 borrow_pair = mp_sub4x2w(r, a, b);  // borrow_pair==1 on (lo,hi) if a<b
    mp_condaddp_4x1w(r, borrow_pair);               // if a<b, add p
}

#endif
