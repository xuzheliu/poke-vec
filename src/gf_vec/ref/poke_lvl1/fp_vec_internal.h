/**
 * @file fp_vec_internal.h
 * @brief Internal implementation of vectorized finite field arithmetic
 * 
 * This header contains the actual implementation of 8-way and 4-way
 * vectorized field operations. It should be included after fp_vec_params.h.
 */

#ifndef FP_VEC_INTERNAL_H
#define FP_VEC_INTERNAL_H

#include <immintrin.h>
#include <stdint.h>
#include "fp_vec_params.h"

/* Forward declaration of types from fp_vec.h */
typedef struct {
    __m512i limb[FP52_LIMBS];
} fp8_52;

typedef struct {
    __m512i zmm[5];
} fp4_52;

typedef uint64_t fp52_t[FP52_LIMBS];

/* ============================================================================
 * Helper Functions
 * ============================================================================ */

/* Broadcast a 64-bit integer to all 8 lanes */
static inline __m512i fp_broadcast_u64(uint64_t c) {
    return _mm512_set1_epi64((long long)c);
}

/* Load a scalar field element into all lanes of fp8_52 */
static inline void fp8_load_scalar(fp8_52 *r, const uint64_t a[FP52_LIMBS]) {
    for (int i = 0; i < FP52_LIMBS; i++)
        r->limb[i] = _mm512_set1_epi64((long long)a[i]);
}

/* Pack 8 independent field elements into fp8_52 (AoS -> SoA) */
static inline void fp8_pack_8elements(fp8_52 *r, const fp52_t arr[8]) {
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = _mm512_setr_epi64(
            (long long)(arr[0][i] & FP52_MASK),
            (long long)(arr[1][i] & FP52_MASK),
            (long long)(arr[2][i] & FP52_MASK),
            (long long)(arr[3][i] & FP52_MASK),
            (long long)(arr[4][i] & FP52_MASK),
            (long long)(arr[5][i] & FP52_MASK),
            (long long)(arr[6][i] & FP52_MASK),
            (long long)(arr[7][i] & FP52_MASK)
        );
    }
}

/* Unpack fp8_52 to 8 independent field elements (SoA -> AoS) */
static inline void fp8_unpack_8elements(fp52_t arr[8], const fp8_52 *a) {
    uint64_t temp[8];
    for (int i = 0; i < FP52_LIMBS; i++) {
        _mm512_storeu_si512((__m512i*)temp, a->limb[i]);
        for (int j = 0; j < 8; j++) {
            arr[j][i] = temp[j];
        }
    }
}

/* ============================================================================
 * 8-way Fp Arithmetic
 * ============================================================================ */

/* r = a + b (result in [0, 2p)) */
static inline void mp8_add(fp8_52 *r, const fp8_52 *a, const fp8_52 *b) {
    __m512i mask = _mm512_set1_epi64((long long)FP52_MASK);
    __m512i carry = _mm512_setzero_si512();

    for (int i = 0; i < FP52_LIMBS; i++) {
        __m512i t = _mm512_add_epi64(a->limb[i], b->limb[i]);
        t = _mm512_add_epi64(t, carry);
        r->limb[i] = _mm512_and_si512(t, mask);
        carry = _mm512_srli_epi64(t, FP52_RADIX);
    }
}

/* r = a - p if a >= p (constant-time conditional subtraction) */
static inline void fp8_cond_sub_p(fp8_52 *r, const fp8_52 *a) {
    __m512i borrow = FP52_ZERO, tmp[FP52_LIMBS];
    
    for (int i = 0; i < FP52_LIMBS; i++) {
        __m512i pi = fp_broadcast_u64(P52[i]);
        __m512i t = _mm512_sub_epi64(_mm512_sub_epi64(a->limb[i], pi), borrow);
        __m512i sign = _mm512_srai_epi64(t, 63);
        borrow = _mm512_and_si512(sign, _mm512_set1_epi64(1));
        tmp[i] = t;
    }
    
    __mmask8 no_borrow = _mm512_cmpeq_epi64_mask(borrow, FP52_ZERO);
    for (int i = 0; i < FP52_LIMBS; i++) {
        __m512i sel = _mm512_mask_blend_epi64(no_borrow, a->limb[i], tmp[i]);
        r->limb[i] = _mm512_and_si512(sel, FP52_VEC_MASK);
    }
}

/* r = a + b mod p */
static inline void fp8_add_mod(fp8_52 *r, const fp8_52 *a, const fp8_52 *b) {
    mp8_add(r, a, b);
    fp8_cond_sub_p(r, r);
}

/* r = a - b (result in [0, 2p)) */
static inline void fp8_sub_raw(fp8_52 *r, const fp8_52 *a, const fp8_52 *b) {
    /* First compute a + p */
    __m512i carry = FP52_ZERO;
    for (int i = 0; i < FP52_LIMBS; i++) {
        __m512i pi = fp_broadcast_u64(P52[i]);
        __m512i t = _mm512_add_epi64(_mm512_add_epi64(a->limb[i], pi), carry);
        r->limb[i] = _mm512_and_si512(t, FP52_VEC_MASK);
        carry = _mm512_srli_epi64(t, FP52_RADIX);
    }
    
    /* Then subtract b */
    __m512i borrow = FP52_ZERO;
    for (int i = 0; i < FP52_LIMBS; i++) {
        __m512i t = _mm512_sub_epi64(_mm512_sub_epi64(r->limb[i], b->limb[i]), borrow);
        __m512i sign = _mm512_srai_epi64(t, 63);
        borrow = _mm512_and_si512(sign, _mm512_set1_epi64(1));
        r->limb[i] = _mm512_and_si512(t, FP52_VEC_MASK);
    }
}

/* r = a - b mod p */
static inline void fp8_sub_mod(fp8_52 *r, const fp8_52 *a, const fp8_52 *b) {
    fp8_sub_raw(r, a, b);
    fp8_cond_sub_p(r, r);
}

/* Montgomery multiplication: r = a * b * R^{-1} mod p */
static inline void fp8_montgomery_mul(fp8_52 *r, const fp8_52 *a, const fp8_52 *b) {
    __m512i t[FP52_LIMBS + 1];
    
    #pragma unroll
    for (int k = 0; k < FP52_LIMBS + 1; k++) t[k] = FP52_ZERO;

    for (int i = 0; i < FP52_LIMBS; i++) {
        __m512i carry = FP52_ZERO;
        
        for (int j = 0; j < FP52_LIMBS; j++) {
            __m512i acc = _mm512_madd52lo_epu64(t[j], a->limb[j], b->limb[i]);
            __m512i hi = _mm512_madd52hi_epu64(FP52_ZERO, a->limb[j], b->limb[i]);
            acc = _mm512_add_epi64(acc, carry);
            t[j] = _mm512_and_si512(acc, FP52_VEC_MASK);
            carry = _mm512_add_epi64(hi, _mm512_srli_epi64(acc, FP52_RADIX));
        }
        t[FP52_LIMBS] = _mm512_add_epi64(t[FP52_LIMBS], carry);

        /* Montgomery step: m = t0 mod B (since p0 = 2^52-1, ninv = 1) */
        __m512i m = _mm512_and_si512(t[0], FP52_VEC_MASK);
        carry = FP52_ZERO;
        
        for (int j = 0; j < FP52_LIMBS; j++) {
            __m512i acc = _mm512_madd52lo_epu64(t[j], m, fp_broadcast_u64(P52[j]));
            __m512i hi = _mm512_madd52hi_epu64(FP52_ZERO, m, fp_broadcast_u64(P52[j]));
            acc = _mm512_add_epi64(acc, carry);
            t[j] = _mm512_and_si512(acc, FP52_VEC_MASK);
            carry = _mm512_add_epi64(hi, _mm512_srli_epi64(acc, FP52_RADIX));
        }
        t[FP52_LIMBS] = _mm512_add_epi64(t[FP52_LIMBS], carry);

        /* Shift right by one limb */
        for (int k = 0; k < FP52_LIMBS; k++) t[k] = t[k + 1];
        t[FP52_LIMBS] = FP52_ZERO;
    }
    
    for (int i = 0; i < FP52_LIMBS; i++) r->limb[i] = t[i];
    fp8_cond_sub_p(r, r);
}

/* Montgomery squaring */
static inline void fp8_montgomery_sqr(fp8_52 *r, const fp8_52 *a) {
    fp8_montgomery_mul(r, a, a);
}

/* Convert from Montgomery form */
static inline void fp8_from_mont(fp8_52 *r, const fp8_52 *a) {
    fp8_52 one;
    fp8_load_scalar(&one, ONE_52);
    fp8_montgomery_mul(r, a, &one);
}

/* Convert to Montgomery form */
static inline void fp8_to_mont(fp8_52 *r, const fp8_52 *a) {
    fp8_52 r2;
    fp8_load_scalar(&r2, R2_52);
    fp8_montgomery_mul(r, a, &r2);
}

/* ============================================================================
 * Scalar reduction helpers (used to normalize inputs up to ~4p before mul/sqr)
 * ============================================================================ */

/* Propagate carries in a scalar fp52_t */
static inline void fp52_carry_propagate_52(fp52_t a) {
    for (int i = 0; i < FP52_LIMBS - 1; i++) {
        uint64_t carry = a[i] >> FP52_RADIX;
        a[i] &= FP52_MASK;
        a[i + 1] += carry;
    }
}

/* Return 1 if a >= p, 0 if a < p */
static inline int fp52_ge_mod_p_52(const fp52_t a) {
    for (int i = FP52_LIMBS - 1; i >= 0; i--) {
        if (a[i] > P52[i]) return 1;
        if (a[i] < P52[i]) return 0;
    }
    return 1;
}

/* Subtract p once from a (assumes a >= p after carry propagation) */
static inline void fp52_sub_mod_p_once_52(fp52_t a) {
    uint64_t borrow = 0;
    for (int i = 0; i < FP52_LIMBS; i++) {
        uint64_t bi = P52[i] + borrow;
        if (a[i] >= bi) {
            a[i] -= bi;
            borrow = 0;
        } else {
            a[i] = (a[i] + (1ULL << FP52_RADIX)) - bi;
            borrow = 1;
        }
    }
}

/* Reduce a scalar fp52_t to canonical form in [0, p) */
static inline void fp52_canonical_modp_52(fp52_t a) {
    for (int i = 0; i < 24; i++) {
        fp52_carry_propagate_52(a);
        if (!fp52_ge_mod_p_52(a)) break;
        fp52_sub_mod_p_once_52(a);
    }
    fp52_carry_propagate_52(a);
    a[FP52_LIMBS - 1] &= FP52_MASK;
}

/* Reduce all 8 lanes of an fp8_52 to canonical form in [0, p) */
static inline void fp8_canonical_modp_52(fp8_52 *r, const fp8_52 *a) {
    fp52_t lanes[8];
    fp8_unpack_8elements(lanes, a);
    for (int i = 0; i < 8; i++)
        fp52_canonical_modp_52(lanes[i]);
    fp8_pack_8elements(r, lanes);
}

/* Normalize fp8_52 from range [0, ~4p) down to [0, p)
 * Called before fp8_sub_mod when inputs may come from lazy-reduced paths
 * (e.g. xDBLADD outputs accumulating up to ~4p). */
static inline void fp8_reduce_upto_4p_to_p(fp8_52 *r, const fp8_52 *a) {
    fp8_canonical_modp_52(r, a);
}

/* ============================================================================
 * 4x2 Layout Helper Functions
 * ============================================================================ */

/* Swap pairs: lane0<->1, 2<->3, 4<->5, 6<->7 */
static inline __m512i zmm_swap_pairs(__m512i x) {
    const __m512i idx = _mm512_setr_epi64(1,0,3,2,5,4,7,6);
    return _mm512_permutexvar_epi64(idx, x);
}

/* Duplicate value from one lane per pair to both lanes */
static inline __m512i zmm_dup_pair(__m512i x_one_lane_per_pair) {
    return _mm512_or_si512(x_one_lane_per_pair, zmm_swap_pairs(x_one_lane_per_pair));
}

/* Load scalar into 4x2 layout */
static inline void fp4_load_scalar(fp4_52 *vec, const uint64_t scalar[9]) {
    uint64_t tmp[10];
    for (int i = 0; i < 9; i++) tmp[i] = scalar[i];
    tmp[9] = 0;
    
    for (int i = 0; i < 5; i++) {
        uint64_t lo = tmp[i];
        uint64_t hi = tmp[i + 5];
        vec->zmm[i] = _mm512_setr_epi64(
            (long long)lo, (long long)hi,
            (long long)lo, (long long)hi,
            (long long)lo, (long long)hi,
            (long long)lo, (long long)hi
        );
    }
}

/* Pack 4 elements into 4x2 layout */
static inline void fp4_pack_4elements(fp4_52 *r, const fp52_t arr[4]) {
    for (int i = 0; i < 4; i++) {
        r->zmm[i] = _mm512_setr_epi64(
            (long long)(arr[0][i] & FP52_MASK),
            (long long)(arr[0][i+5] & FP52_MASK),
            (long long)(arr[1][i] & FP52_MASK),
            (long long)(arr[1][i+5] & FP52_MASK),
            (long long)(arr[2][i] & FP52_MASK),
            (long long)(arr[2][i+5] & FP52_MASK),
            (long long)(arr[3][i] & FP52_MASK),
            (long long)(arr[3][i+5] & FP52_MASK)
        );
    }
    r->zmm[4] = _mm512_setr_epi64(
        (long long)(arr[0][4] & FP52_MASK), 0,
        (long long)(arr[1][4] & FP52_MASK), 0,
        (long long)(arr[2][4] & FP52_MASK), 0,
        (long long)(arr[3][4] & FP52_MASK), 0
    );
}

/* Unpack 4x2 layout to 4 elements */
static inline void fp4_unpack_4elements(fp52_t arr[4], const fp4_52 *a) {
    for (int i = 0; i < 5; i++) {
        for (int j = 0; j < 4; j++) {
            arr[j][i] = a->zmm[i][2*j];
            if (i + 5 < 9)
                arr[j][i+5] = a->zmm[i][2*j+1];
        }
    }
}

/* Get b[i] duplicated to pair lanes */
static inline __m512i fp4_get_bi_dup(const fp4_52 *b, int i) {
    __m512i x;
    if (i < 5) {
        x = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[i]);
    } else {
        x = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[i - 5]);
    }
    return zmm_dup_pair(x);
}

/* Shift right by 1 limb in 4x2 layout */
static inline void fp4_shift1(__m512i t[5]) {
    __m512i old0 = t[0], old1 = t[1], old2 = t[2], old3 = t[3], old4 = t[4];
    t[0] = old1;
    t[1] = old2;
    t[2] = old3;
    t[3] = old4;
    __m512i v4 = zmm_swap_pairs(old0);
    v4 = _mm512_maskz_mov_epi64(MASK_LO, v4);
    t[4] = v4;
}

/* Multiply-add for 9-limb CIOS in 4x2 layout */
static inline void fp4_os_muladd_9(__m512i t[5], const __m512i x[5], __m512i k_dup) {
    /* Low half: digits 0..4 (even lanes) */
    __m512i carry = FP52_ZERO;
    for (int j = 0; j < 5; j++) {
        __m512i xlo = _mm512_maskz_mov_epi64(MASK_LO, x[j]);
        __m512i acc = _mm512_madd52lo_epu64(t[j], xlo, k_dup);
        __m512i hi = _mm512_madd52hi_epu64(FP52_ZERO, xlo, k_dup);
        acc = _mm512_add_epi64(acc, carry);
        __m512i out = _mm512_and_si512(acc, FP52_VEC_MASK);
        t[j] = _mm512_mask_mov_epi64(t[j], MASK_LO, out);
        carry = _mm512_add_epi64(hi, _mm512_srli_epi64(acc, FP52_RADIX));
        carry = _mm512_maskz_mov_epi64(MASK_LO, carry);
    }

    carry = zmm_swap_pairs(carry);

    /* High half: digits 5..8 (odd lanes) */
    for (int j = 0; j < 4; j++) {
        __m512i xhi = _mm512_maskz_mov_epi64(MASK_HI, x[j]);
        __m512i acc = _mm512_madd52lo_epu64(t[j], xhi, k_dup);
        __m512i hi = _mm512_madd52hi_epu64(FP52_ZERO, xhi, k_dup);
        acc = _mm512_add_epi64(acc, carry);
        __m512i out = _mm512_and_si512(acc, FP52_VEC_MASK);
        t[j] = _mm512_mask_mov_epi64(t[j], MASK_HI, out);
        carry = _mm512_add_epi64(hi, _mm512_srli_epi64(acc, FP52_RADIX));
        carry = _mm512_maskz_mov_epi64(MASK_HI, carry);
    }

    t[4] = _mm512_mask_add_epi64(t[4], MASK_HI, t[4], carry);
}

/* Conditional subtract p in 4x2 layout */
static inline void fp4_cond_sub_p(fp4_52 *r, const fp4_52 *a) {
    fp4_52 p;
    fp4_load_scalar(&p, P52);
    fp4_52 diff;
    for (int i = 0; i < 5; i++) diff.zmm[i] = FP52_ZERO;

    const __m512i ONE = _mm512_set1_epi64(1);
    __m512i t, borrow = FP52_ZERO;

    /* Phase 1: limbs 0..4 in even lanes */
    for (int i = 0; i < 5; i++) {
        t = _mm512_mask_sub_epi64(FP52_ZERO, MASK_LO, a->zmm[i], p.zmm[i]);
        t = _mm512_mask_sub_epi64(t, MASK_LO, t, borrow);
        diff.zmm[i] = _mm512_mask_and_epi64(diff.zmm[i], MASK_LO, t, FP52_VEC_MASK);
        __m512i s = _mm512_srai_epi64(t, 63);
        borrow = _mm512_and_si512(s, ONE);
        borrow = _mm512_maskz_mov_epi64(MASK_LO, borrow);
    }

    borrow = zmm_swap_pairs(borrow);

    /* Phase 2: limbs 5..8 in odd lanes */
    for (int i = 0; i < 4; i++) {
        t = _mm512_mask_sub_epi64(diff.zmm[i], MASK_HI, a->zmm[i], p.zmm[i]);
        t = _mm512_mask_sub_epi64(t, MASK_HI, t, borrow);
        diff.zmm[i] = _mm512_mask_and_epi64(diff.zmm[i], MASK_HI, t, FP52_VEC_MASK);
        __m512i s = _mm512_srai_epi64(t, 63);
        borrow = _mm512_and_si512(s, ONE);
        borrow = _mm512_maskz_mov_epi64(MASK_HI, borrow);
    }

    __mmask8 m_hi = _mm512_test_epi64_mask(borrow, ONE);
    __mmask8 m_pair = (m_hi | (m_hi >> 1));

    for (int i = 0; i < 5; i++) {
        r->zmm[i] = _mm512_mask_blend_epi64(m_pair, diff.zmm[i], a->zmm[i]);
    }
    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
}

/* 4x2 Montgomery multiplication */
static inline void fp4_mont_mul(fp4_52 *r, const fp4_52 *a, const fp4_52 *b) {
    __m512i pvec[5];
    for (int i = 0; i < 5; i++) {
        const uint64_t lo = P52[i];
        const uint64_t hi = (i + 5 < 9) ? P52[i + 5] : 0;
        pvec[i] = _mm512_setr_epi64(lo, hi, lo, hi, lo, hi, lo, hi);
    }

    __m512i t[5] = { FP52_ZERO, FP52_ZERO, FP52_ZERO, FP52_ZERO, FP52_ZERO };

    for (int i = 0; i < 9; i++) {
        __m512i bi = fp4_get_bi_dup(b, i);
        fp4_os_muladd_9(t, a->zmm, bi);

        __m512i m = _mm512_maskz_mov_epi64(MASK_LO, t[0]);
        m = _mm512_and_si512(m, FP52_VEC_MASK);
        m = zmm_dup_pair(m);

        fp4_os_muladd_9(t, pvec, m);
        fp4_shift1(t);
    }

    r->zmm[0] = t[0];
    r->zmm[1] = t[1];
    r->zmm[2] = t[2];
    r->zmm[3] = t[3];
    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, t[4]);

    fp4_cond_sub_p(r, r);
}

/* 4x2 addition */
static inline void fp4_add_raw(fp4_52 *r, const fp4_52 *a, const fp4_52 *b) {
    __m512i t, carry = FP52_ZERO;
    for (int i = 0; i < 5; i++) r->zmm[i] = FP52_ZERO;

    /* Phase 1: even lanes */
    for (int i = 0; i < 5; i++) {
        t = _mm512_mask_add_epi64(FP52_ZERO, MASK_LO, a->zmm[i], b->zmm[i]);
        t = _mm512_mask_add_epi64(t, MASK_LO, t, carry);
        r->zmm[i] = _mm512_mask_and_epi64(r->zmm[i], MASK_LO, t, FP52_VEC_MASK);
        carry = _mm512_maskz_mov_epi64(MASK_LO, _mm512_srli_epi64(t, 52));
    }

    carry = zmm_swap_pairs(carry);

    /* Phase 2: odd lanes */
    for (int i = 0; i < 4; i++) {
        t = _mm512_mask_add_epi64(r->zmm[i], MASK_HI, a->zmm[i], b->zmm[i]);
        t = _mm512_mask_add_epi64(t, MASK_HI, t, carry);
        r->zmm[i] = _mm512_mask_and_epi64(r->zmm[i], MASK_HI, t, FP52_VEC_MASK);
        carry = _mm512_maskz_mov_epi64(MASK_HI, _mm512_srli_epi64(t, 52));
    }

    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
}

static inline void fp4_add_mod(fp4_52 *r, const fp4_52 *a, const fp4_52 *b) {
    if (r == a || r == b) {
        fp4_52 a_copy = *a;
        fp4_52 b_copy = *b;
        fp4_add_raw(r, &a_copy, &b_copy);
    } else {
        fp4_add_raw(r, a, b);
    }
    fp4_cond_sub_p(r, r);
}

/* 4x2 subtraction */
static inline __mmask8 fp4_sub_raw(fp4_52 *r, const fp4_52 *a, const fp4_52 *b) {
    __m512i t, borrow = FP52_ZERO;
    const __m512i ONE = _mm512_set1_epi64(1);
    for (int i = 0; i < 5; i++) r->zmm[i] = FP52_ZERO;

    for (int i = 0; i < 5; i++) {
        t = _mm512_mask_sub_epi64(FP52_ZERO, MASK_LO, a->zmm[i], b->zmm[i]);
        t = _mm512_mask_sub_epi64(t, MASK_LO, t, borrow);
        r->zmm[i] = _mm512_mask_and_epi64(r->zmm[i], MASK_LO, t, FP52_VEC_MASK);
        __m512i s = _mm512_srai_epi64(t, 63);
        borrow = _mm512_and_si512(s, ONE);
        borrow = _mm512_maskz_mov_epi64(MASK_LO, borrow);
    }

    borrow = zmm_swap_pairs(borrow);

    for (int i = 0; i < 4; i++) {
        t = _mm512_mask_sub_epi64(r->zmm[i], MASK_HI, a->zmm[i], b->zmm[i]);
        t = _mm512_mask_sub_epi64(t, MASK_HI, t, borrow);
        r->zmm[i] = _mm512_mask_and_epi64(r->zmm[i], MASK_HI, t, FP52_VEC_MASK);
        __m512i s = _mm512_srai_epi64(t, 63);
        borrow = _mm512_and_si512(s, ONE);
        borrow = _mm512_maskz_mov_epi64(MASK_HI, borrow);
    }

    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);

    __mmask8 m_hi = _mm512_test_epi64_mask(borrow, ONE);
    __mmask8 m_pair = (m_hi | (m_hi >> 1));
    return m_pair;
}

static inline void fp4_cond_add_p(fp4_52 *r, __mmask8 add_mask_pair) {
    fp4_52 p;
    fp4_load_scalar(&p, P52);
    __mmask8 k_lo = add_mask_pair & MASK_LO;
    __mmask8 k_hi = add_mask_pair & MASK_HI;
    __m512i t, carry = FP52_ZERO;

    for (int i = 0; i < 5; i++) {
        t = _mm512_mask_add_epi64(r->zmm[i], k_lo, r->zmm[i], p.zmm[i]);
        t = _mm512_mask_add_epi64(t, k_lo, t, carry);
        r->zmm[i] = _mm512_mask_and_epi64(r->zmm[i], k_lo, t, FP52_VEC_MASK);
        carry = _mm512_maskz_mov_epi64(k_lo, _mm512_srli_epi64(t, 52));
    }

    carry = zmm_swap_pairs(carry);

    for (int i = 0; i < 4; i++) {
        t = _mm512_mask_add_epi64(r->zmm[i], k_hi, r->zmm[i], p.zmm[i]);
        t = _mm512_mask_add_epi64(t, k_hi, t, carry);
        r->zmm[i] = _mm512_mask_and_epi64(r->zmm[i], k_hi, t, FP52_VEC_MASK);
        carry = _mm512_maskz_mov_epi64(k_hi, _mm512_srli_epi64(t, 52));
    }

    r->zmm[4] = _mm512_maskz_mov_epi64(MASK_LO, r->zmm[4]);
}

static inline void fp4_sub_mod(fp4_52 *r, const fp4_52 *a, const fp4_52 *b) {
    if (r == a || r == b) {
        fp4_52 a_copy = *a;
        fp4_52 b_copy = *b;
        __mmask8 borrow_pair = fp4_sub_raw(r, &a_copy, &b_copy);
        fp4_cond_add_p(r, borrow_pair);
        return;
    }

    __mmask8 borrow_pair = fp4_sub_raw(r, a, b);
    fp4_cond_add_p(r, borrow_pair);
}

static inline void fp4_montgomery_sqr(fp4_52 *r, const fp4_52 *a) {
    fp4_mont_mul(r, a, a);
}

static inline void fp4_to_mont(fp4_52 *r, const fp4_52 *a) {
    fp4_52 r2;
    fp4_load_scalar(&r2, R2_52);
    fp4_mont_mul(r, a, &r2);
}

static inline void fp4_from_mont(fp4_52 *r, const fp4_52 *a) {
    fp4_52 one;
    fp4_load_scalar(&one, ONE_52);
    fp4_mont_mul(r, a, &one);
}

#endif /* FP_VEC_INTERNAL_H */
