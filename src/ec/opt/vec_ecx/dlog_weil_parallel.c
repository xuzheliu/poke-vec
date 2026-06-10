#include "curve.h"
#include "curve_extras.h"
#include "fp2_52.h"

#include <assert.h>
#include <bench.h>
#include <biextension.h>
#include <ec_params.h>
#include <stdbool.h>
#include <string.h>

void recover_y(fp2_t *y, fp2_t const *Px, ec_curve_t const *curve);

enum {
    DLOG_POINT_P = 0,
    DLOG_POINT_Q,
    DLOG_POINT_P1,
    DLOG_POINT_P2,
    DLOG_POINT_PMQ,
    DLOG_POINT_PMP1,
    DLOG_POINT_P1MQ,
    DLOG_POINT_PMP2,
    DLOG_POINT_P2MQ,
    DLOG_POINT_COUNT
};

typedef struct dlog_pairing_job_t
{
    int p_idx;
    int q_idx;
    int pmq_idx;
} dlog_pairing_job_t;

typedef struct dlog_pairing_input_t
{
    ec_point_t *point[DLOG_POINT_COUNT];
    ec_point_52t point52[DLOG_POINT_COUNT];
    fp2_52t ix52[DLOG_POINT_COUNT];
    fp2_52t A52;
    fp2_52t A2452;
    ec_point_t PmP1;
    ec_point_t P1mQ;
    ec_point_t PmP2;
    ec_point_t P2mQ;
} dlog_pairing_input_t;

typedef struct jac_point_52t
{
    fp2_52t x;
    fp2_52t y;
    fp2_52t z;
} jac_point_52t;

static const dlog_pairing_job_t dlog_jobs[10] = {
    // Five Weil ratios are evaluated as ten directed cubical ladder jobs:
    //   (P,Q), (P,P1), (P1,Q), (P,P2), (P2,Q),
    // with both directions present so each ratio gets numerator and denominator.
    { DLOG_POINT_P, DLOG_POINT_Q, DLOG_POINT_PMQ },
    { DLOG_POINT_Q, DLOG_POINT_P, DLOG_POINT_PMQ },
    { DLOG_POINT_P, DLOG_POINT_P1, DLOG_POINT_PMP1 },
    { DLOG_POINT_P1, DLOG_POINT_P, DLOG_POINT_PMP1 },
    { DLOG_POINT_P1, DLOG_POINT_Q, DLOG_POINT_P1MQ },
    { DLOG_POINT_Q, DLOG_POINT_P1, DLOG_POINT_P1MQ },
    { DLOG_POINT_P, DLOG_POINT_P2, DLOG_POINT_PMP2 },
    { DLOG_POINT_P2, DLOG_POINT_P, DLOG_POINT_PMP2 },
    { DLOG_POINT_P2, DLOG_POINT_Q, DLOG_POINT_P2MQ },
    { DLOG_POINT_Q, DLOG_POINT_P2, DLOG_POINT_P2MQ },
};

static const int dlog_pair_p[5] = {
    DLOG_POINT_P,
    DLOG_POINT_P,
    DLOG_POINT_P1,
    DLOG_POINT_P,
    DLOG_POINT_P2,
};

static const int dlog_pair_q[5] = {
    DLOG_POINT_Q,
    DLOG_POINT_P1,
    DLOG_POINT_Q,
    DLOG_POINT_P2,
    DLOG_POINT_Q,
};

static void
fp2_64to52_local(fp2_52t *dst, const fp2_t *src)
{
    mp_64to52(&dst->re, &src->re);
    mp_64to52(&dst->im, &src->im);
}

static void
fp2_52to64_local(fp2_t *dst, const fp2_52t *src)
{
    mp_52to64(&dst->re, &src->re);
    mp_52to64(&dst->im, &src->im);
}

typedef struct mp4_64_t
{
    __m512i limb[NWORDS_ORDER];
} mp4_64_t;

/*
 * fp2 dlog uses the existing fp8_52 / fp2_*_4x2x1w layout.
 *
 *   physical lane:  7    6    5    4    3    2    1    0
 *   value:         im0  re0  im1  re1  im2  re2  im3  re3
 *   logical fp2:    f0        f1        f2        f3
 *
 * A logical lane mask is expanded to both physical lanes before blends.
 */
enum {
    DLOG_FP2_LANE0_MASK = 0xc0,
    DLOG_FP2_LANE1_MASK = 0x30,
    DLOG_FP2_LANE2_MASK = 0x0c,
    DLOG_FP2_LANE3_MASK = 0x03,
    DLOG_FP2_LOGICAL_ALL = 0x0f,
    DLOG_MP4_LOGICAL_ALL = 0x0f
};

// R52 + P52 in radix-52 representation, used only by the [0, 2p) is-one check.
static const uint64_t R_PLUS_P52[FP52_LIMBS] = {
    0x000000269fdeeb46ULL,
    0x0000000000000000ULL,
    0x0007502b94000000ULL,
    0x0003b8c412dcf373ULL,
    0x0001abab2988b123ULL,
    0x00098ae1bb32bf03ULL,
    0x0000dffd5c9c2391ULL,
    0x000301fbbccd09afULL,
    0x0000000000007542ULL
};

static unsigned
dlog_ct_eq_u8(uint8_t a, unsigned b)
{
    unsigned x = (unsigned)a ^ b;

    x |= 0u - x;
    return 1u ^ (x >> 31);
}

static uint8_t
dlog_select_u8(uint8_t a, uint8_t b, unsigned bit)
{
    uint8_t mask = (uint8_t)(0u - (bit & 1u));

    return (uint8_t)((a & (uint8_t)~mask) | (b & mask));
}

static __mmask8
dlog_fp2_lane_mask(unsigned mask4)
{
    unsigned mask8 = 0;

    mask8 |= (0u - ((mask4 >> 0) & 1u)) & DLOG_FP2_LANE0_MASK;
    mask8 |= (0u - ((mask4 >> 1) & 1u)) & DLOG_FP2_LANE1_MASK;
    mask8 |= (0u - ((mask4 >> 2) & 1u)) & DLOG_FP2_LANE2_MASK;
    mask8 |= (0u - ((mask4 >> 3) & 1u)) & DLOG_FP2_LANE3_MASK;

    return (__mmask8)mask8;
}

static unsigned
dlog_fp2_lane_mask_from_eq(__mmask8 eq)
{
    unsigned mask4 = 0;

    mask4 |= dlog_ct_eq_u8((uint8_t)(eq & DLOG_FP2_LANE0_MASK), DLOG_FP2_LANE0_MASK) << 0;
    mask4 |= dlog_ct_eq_u8((uint8_t)(eq & DLOG_FP2_LANE1_MASK), DLOG_FP2_LANE1_MASK) << 1;
    mask4 |= dlog_ct_eq_u8((uint8_t)(eq & DLOG_FP2_LANE2_MASK), DLOG_FP2_LANE2_MASK) << 2;
    mask4 |= dlog_ct_eq_u8((uint8_t)(eq & DLOG_FP2_LANE3_MASK), DLOG_FP2_LANE3_MASK) << 3;

    return mask4;
}

static unsigned
dlog_digit_mask_4x(const uint8_t digit[4], unsigned value)
{
    unsigned mask = 0;

    for (int i = 0; i < 4; i++) {
        mask |= dlog_ct_eq_u8(digit[i], value) << i;
    }

    return mask;
}

static void
fp2_set_one_4x2x1w(fp8_52 *r)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = _SET(0, R52[i], 0, R52[i], 0, R52[i], 0, R52[i]); // r = 1 in all four fp2 lanes
    }
}

static void
fp2_pack_4x2x1w(fp8_52 *r, const fp2_t a[4])
{
    fp2_52t a52[4];

    for (int i = 0; i < 4; i++) {
        fp2_64to52_local(&a52[i], &a[i]);
    }

    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = _SET(a52[0].im[i],
                          a52[0].re[i],
                          a52[1].im[i],
                          a52[1].re[i],
                          a52[2].im[i],
                          a52[2].re[i],
                          a52[3].im[i],
                          a52[3].re[i]); // r = im0|re0|im1|re1|im2|re2|im3|re3
    }
}

static void
fp2_broadcast_4x2x1w(fp8_52 *r, const fp2_t *a)
{
    fp2_52t a52;

    fp2_64to52_local(&a52, a);
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = _SET(a52.im[i],
                          a52.re[i],
                          a52.im[i],
                          a52.re[i],
                          a52.im[i],
                          a52.re[i],
                          a52.im[i],
                          a52.re[i]); // r = a|a|a|a in 4x2x1w fp2 layout
    }
}

static void
fp2_conj_4x2x1w(fp8_52 *r, const fp8_52 *a)
{
    fp8_52 zero;
    fp8_52 neg;

    memset(&zero, 0, sizeof(zero));
    fp8_sub_add2p(&neg, &zero, a); // neg [4p], consumed by the next dlog multiplication

    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = VMBLEND(MASK_HI, a->limb[i], neg.limb[i]); // r = re - im*i
    }
}

static void
fp2_select_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b, unsigned mask4)
{
    __mmask8 mask8 = dlog_fp2_lane_mask(mask4);

    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = VMBLEND(mask8, a->limb[i], b->limb[i]); // r = mask ? b : a, per logical fp2 lane
    }
}

unsigned
fp2_is_one_mask_4x_packed(const fp8_52 *a)
{
    fp8_52 reduced = *a;
    fp8_52 one;
    __mmask8 eq = 0xff;

    fp8_cond_sub_p(&reduced, &reduced);
    fp2_set_one_4x2x1w(&one);
    for (int i = 0; i < FP52_LIMBS; i++) {
        eq &= _mm512_cmpeq_epi64_mask(reduced.limb[i], one.limb[i]); // both re and im lanes must match
    }

    return dlog_fp2_lane_mask_from_eq(eq);
}

// INPUT  a : 4x2x1w fp2 lanes, each physical field lane in [0, 2p).
// OUTPUT logical lane bit set iff the fp2 lane equals Montgomery one modulo p.
unsigned
fp2_is_one_mask_4x_packed_2p(const fp8_52 *a)
{
    __mmask8 eq = 0xff;

    for (int i = 0; i < FP52_LIMBS; i++) {
        __m512i one;
        __m512i one_p;
        __mmask8 eq_one;
        __mmask8 eq_one_p;

        one = _SET(0, R52[i], 0, R52[i], 0, R52[i], 0, R52[i]);
        one_p = _SET(P52[i],
                     R_PLUS_P52[i],
                     P52[i],
                     R_PLUS_P52[i],
                     P52[i],
                     R_PLUS_P52[i],
                     P52[i],
                     R_PLUS_P52[i]);
        eq_one = _mm512_cmpeq_epi64_mask(a->limb[i], one);     // a == 1
        eq_one_p = _mm512_cmpeq_epi64_mask(a->limb[i], one_p); // a == 1+p
        eq &= (eq_one | eq_one_p);
    }

    return dlog_fp2_lane_mask_from_eq(eq);
}

static unsigned
fp2_is_one_mask_4x2x1w(const fp8_52 *a)
{
    return fp2_is_one_mask_4x_packed_2p(a);
}

static void
fp2_pow3_4x2x1w(fp8_52 *r, const fp8_52 *a)
{
    fp8_52 t1;

    fp2_sqr_4x2x1w(&t1, a);         // t1 = a^2 [2p]
    fp2_mul_4x2x1w(r, &t1, a);      // r  = a^3 [2p]
}

static void
fp2_pow5_4x2x1w(fp8_52 *r, const fp8_52 *a)
{
    fp8_52 t1;

    fp2_sqr_4x2x1w(&t1, a);           // t1 = a^2 [2p]
    fp2_sqr_4x2x1w(&t1, &t1);         // t1 = a^4 [2p]
    fp2_mul_4x2x1w(r, &t1, a);        // r  = a^5 [2p]
}

static void
fp2_pow_radix_4x2x1w(fp8_52 *r, const fp8_52 *a, int radix)
{
    if (radix == 3) {
        fp2_pow3_4x2x1w(r, a);
    } else {
        fp2_pow5_4x2x1w(r, a);
    }
}

static void
fp2_power_by_digit_4x2x1w(fp8_52 *r, const fp8_52 *base, const uint8_t digit[4], int radix)
{
    fp8_52 pow;

    fp2_set_one_4x2x1w(r); // r = base^0
    pow = *base;           // pow = base^1

    for (int i = 1; i < radix; i++) {
        fp8_52 next;
        unsigned mask = dlog_digit_mask_4x(digit, (unsigned)i);

        fp2_select_4x2x1w(r, r, &pow, mask); // r[lane] = base^digit[lane] when digit == i
        if (i + 1 < radix) {
            fp2_mul_4x2x1w(&next, &pow, base); // next = base^(i+1) [2p]
            pow = next;
        }
    }
}

// INPUT  base   : 4x2x1w fp2 lanes in the current dlog stack frame.
// INPUT  digit  : four secret digits, each in [0, radix).
// OUTPUT factor : base^digit in each logical fp2 lane.
// OUTPUT next   : base^radix in each logical fp2 lane.
static void
fp2_factor_and_pow_radix_4x2x1w(fp8_52 *factor,
                                fp8_52 *next,
                                const fp8_52 *base,
                                const uint8_t digit[4],
                                int radix)
{
    fp8_52 t1, t2, t3, t4;

    fp2_set_one_4x2x1w(factor); // factor = base^0
    fp2_sqr_4x2x1w(&t1, base);  // t1 = base^2 [2p]
    fp2_select_4x2x1w(factor, factor, base, dlog_digit_mask_4x(digit, 1));
    fp2_select_4x2x1w(factor, factor, &t1, dlog_digit_mask_4x(digit, 2));

    if (radix == 3) {
        fp2_mul_4x2x1w(next, &t1, base); // next = base^3 [2p]
        return;
    }

    fp2_mul_4x2x1w(&t2, &t1, base); // t2 = base^3 [2p]
    fp2_sqr_4x2x1w(&t3, &t1);       // t3 = base^4 [2p]
    fp2_mul_4x2x1w(&t4, &t3, base); // t4 = base^5 [2p]

    fp2_select_4x2x1w(factor, factor, &t2, dlog_digit_mask_4x(digit, 3));
    fp2_select_4x2x1w(factor, factor, &t3, dlog_digit_mask_4x(digit, 4));
    *next = t4;
}

static bool
fp2_dlog_pe_rec_4x2x1w(uint8_t digits[][4],
                       long offset,
                       long len,
                       fp8_52 *pows_f,
                       fp8_52 *pows_g,
                       long stacklen,
                       int radix)
{
    if (len == 0) {
        return true;
    } else if (len == 1) {
        fp8_52 cur = pows_f[stacklen - 1]; // cur = f * g^(-digit), advanced below
        unsigned found = fp2_is_one_mask_4x2x1w(&cur);
        uint8_t digit[4] = { 0 };

        for (int i = 1; i < radix; i++) {
            unsigned mask;

            fp2_mul_4x2x1w(&cur, &cur, &pows_g[stacklen - 1]); // cur = f * g^(-i) [2p]
            mask = fp2_is_one_mask_4x2x1w(&cur) & ~found;
            for (int lane = 0; lane < 4; lane++) {
                digit[lane] = dlog_select_u8(digit[lane], (uint8_t)i, (mask >> lane) & 1u);
            }
            found |= mask;
        }

        for (int j = 0; j < stacklen - 1; j++) {
            fp8_52 factor;
            fp8_52 next_g;

            fp2_factor_and_pow_radix_4x2x1w(&factor, &next_g, &pows_g[j], digit, radix);
            fp2_mul_4x2x1w(&pows_f[j], &pows_f[j], &factor);   // pows_f[j] *= pows_g[j]^digit [2p]
            pows_g[j] = next_g;                                  // pows_g[j] ^= radix
        }

        for (int lane = 0; lane < 4; lane++) {
            digits[offset][lane] = digit[lane];
        }

        return (found & DLOG_FP2_LOGICAL_ALL) == DLOG_FP2_LOGICAL_ALL;
    } else {
        long right = len / 2;
        long left = len - right;
        bool ok;

        pows_f[stacklen] = pows_f[stacklen - 1];
        pows_g[stacklen] = pows_g[stacklen - 1];
        for (int i = 0; i < left; i++) {
            fp2_pow_radix_4x2x1w(&pows_f[stacklen], &pows_f[stacklen], radix); // f^(radix^left)
            fp2_pow_radix_4x2x1w(&pows_g[stacklen], &pows_g[stacklen], radix); // g^(radix^left)
        }

        ok = fp2_dlog_pe_rec_4x2x1w(digits, offset, right, pows_f, pows_g, stacklen + 1, radix);
        ok &= fp2_dlog_pe_rec_4x2x1w(digits, offset + right, left, pows_f, pows_g, stacklen, radix);
        return ok;
    }
}

static bool
fp2_dlog_pe_digits_4x2x1w(uint8_t digits[][4], const fp8_52 *f, const fp8_52 *g, int e, int radix)
{
    fp8_52 pows_f[16];
    fp8_52 pows_g[16];

    memset(digits, 0, (size_t)e * 4 * sizeof(uint8_t));
    pows_f[0] = *f;
    fp2_conj_4x2x1w(&pows_g[0], g); // pows_g[0] = g^-1 for root-of-unity dlogs

    return fp2_dlog_pe_rec_4x2x1w(digits, 0, e, pows_f, pows_g, 1, radix);
}

static void
mp4_zero(mp4_64_t *r)
{
    for (int i = 0; i < NWORDS_ORDER; i++) {
        r->limb[i] = VZERO;
    }
}

static void
mp4_add(mp4_64_t *r, const mp4_64_t *a, const mp4_64_t *b)
{
    const __m512i one = VSET1(1);
    __m512i carry = VZERO;

    for (int i = 0; i < NWORDS_ORDER; i++) {
        __m512i sum_ab = VADD(a->limb[i], b->limb[i]);
        __mmask8 carry_ab = _mm512_cmplt_epu64_mask(sum_ab, a->limb[i]);
        __m512i sum = VADD(sum_ab, carry);
        __mmask8 carry_c = _mm512_cmplt_epu64_mask(sum, sum_ab);
        __mmask8 carry_mask = (carry_ab | carry_c) & 0x0f;

        r->limb[i] = sum; // lanes 0..3 are four reconstructed scalar accumulators
        carry = _mm512_maskz_mov_epi64(carry_mask, one);
    }
}

static void
mp4_term_from_digit_multiples(mp4_64_t *term,
                              const digit_t multiples[5][NWORDS_ORDER],
                              const uint8_t digit[4],
                              int radix)
{
    for (int i = 0; i < NWORDS_ORDER; i++) {
        term->limb[i] = VZERO;
        for (int d = 0; d < radix; d++) {
            const __m512i candidate = VSET(0,
                                           0,
                                           0,
                                           0,
                                           multiples[d][i],
                                           multiples[d][i],
                                           multiples[d][i],
                                           multiples[d][i]);
            const __mmask8 mask = (__mmask8)(dlog_digit_mask_4x(digit, (unsigned)d) & DLOG_MP4_LOGICAL_ALL);

            term->limb[i] = VMBLEND(mask, term->limb[i], candidate);
        }
    }
}

static void
mp_multiples_for_weight(digit_t multiples[5][NWORDS_ORDER], const digit_t weight[NWORDS_ORDER], int radix)
{
    memset(multiples, 0, 5 * NWORDS_ORDER * sizeof(digit_t));
    for (int i = 1; i < radix; i++) {
        mp_add(multiples[i], multiples[i - 1], weight, NWORDS_ORDER);
    }
}

static void
mp4_add_weighted_digits(mp4_64_t *acc,
                        uint8_t digits[][4],
                        int len,
                        int radix,
                        const digit_t start_weight[NWORDS_ORDER])
{
    digit_t weight[NWORDS_ORDER];

    memcpy(weight, start_weight, NWORDS_ORDER * sizeof(digit_t));
    for (int i = 0; i < len; i++) {
        digit_t multiples[5][NWORDS_ORDER];
        mp4_64_t term;

        mp_multiples_for_weight(multiples, weight, radix);
        mp4_term_from_digit_multiples(&term, multiples, digits[i], radix);
        mp4_add(acc, acc, &term);

        if (i + 1 < len) {
            if (radix == 3) {
                mp_mul3(weight, weight, NWORDS_ORDER);
            } else {
                mp_mul5(weight, weight, NWORDS_ORDER);
            }
        }
    }
}

static void
mp4_store(digit_t *out[4], const mp4_64_t *a)
{
    for (int i = 0; i < NWORDS_ORDER; i++) {
        digit_t lane[8];

        _mm512_storeu_si512((__m512i *)lane, a->limb[i]);
        for (int j = 0; j < 4; j++) {
            out[j][i] = lane[j];
        }
    }
}

static void
mp4_write_radix_digits(digit_t *out[4], uint8_t digits[][4], int len, int radix)
{
    static const digit_t one[NWORDS_ORDER] = { 1 };
    mp4_64_t acc;

    mp4_zero(&acc);
    mp4_add_weighted_digits(&acc, digits, len, radix, one);
    mp4_store(out, &acc);
}

static void
mp4_accumulate_base3_digits_and_pow_4x2x1w(mp4_64_t *acc,
                                           fp8_52 *pow_out,
                                           const fp2_t *base_g,
                                           uint8_t base3_digits[][4])
{
    static const digit_t one[NWORDS_ORDER] = { 1 };
    digit_t weight[NWORDS_ORDER];
    fp8_52 base;

    memcpy(weight, one, NWORDS_ORDER * sizeof(digit_t));
    fp2_set_one_4x2x1w(pow_out);
    fp2_broadcast_4x2x1w(&base, base_g);

    for (int i = 0; i < POWER_OF_3; i++) {
        digit_t multiples[5][NWORDS_ORDER];
        mp4_64_t term;
        fp8_52 factor;

        mp_multiples_for_weight(multiples, weight, 3);
        mp4_term_from_digit_multiples(&term, multiples, base3_digits[i], 3);
        mp4_add(acc, acc, &term);

        fp2_power_by_digit_4x2x1w(&factor, &base, base3_digits[i], 3); // factor = base^base3_digits[i]
        fp2_mul_4x2x1w(pow_out, pow_out, &factor);                     // pow_out *= factor [2p]

        if (i + 1 < POWER_OF_3) {
            mp_mul3(weight, weight, NWORDS_ORDER);
            fp2_pow3_4x2x1w(&base, &base); // base = g^(3^(i+1))
        }
    }
}

bool
fp2_dlog_5e_4x(digit_t *scal[4], const fp2_t f[4], const fp2_t *g, int e)
{
    fp8_52 f4;
    fp8_52 g4;
    uint8_t digits[POWER_OF_5][4];
    bool ok;

    assert(e <= POWER_OF_5);
    fp2_pack_4x2x1w(&f4, f);     // f4 = f0|f1|f2|f3
    fp2_broadcast_4x2x1w(&g4, g); // g4 = g|g|g|g

    ok = fp2_dlog_pe_digits_4x2x1w(digits, &f4, &g4, e, 5); // digits[lane] in base 5
    mp4_write_radix_digits(scal, digits, e, 5);
    return ok;
}

bool
fp2_dlog_35_4x(digit_t *scal[4], const fp2_t f[4], const fp2_t *g)
{
    fp8_52 f4;
    fp8_52 g4;
    fp8_52 f3;
    fp8_52 g3;
    fp8_52 f5;
    fp8_52 g5;
    fp8_52 g_to_a3;
    fp8_52 g_to_minus_a3;
    uint8_t base3_digits[POWER_OF_3][4];
    uint8_t base5_digits[POWER_OF_5][4];
    mp4_64_t acc;
    bool ok3;
    bool ok5;

    fp2_pack_4x2x1w(&f4, f);     // f4 = f0|f1|f2|f3
    fp2_broadcast_4x2x1w(&g4, g); // g4 = g|g|g|g

    f3 = f4;
    for (int i = 0; i < POWER_OF_5; i++) {
        fp2_pow5_4x2x1w(&f3, &f3); // f3 = f^(5^POWER_OF_5)
    }

    g3 = g4;
    for (int i = 0; i < POWER_OF_5; i++) {
        fp2_pow5_4x2x1w(&g3, &g3); // g3 = g^(5^POWER_OF_5)
    }

    g5 = g4;
    for (int i = 0; i < POWER_OF_3; i++) {
        fp2_pow3_4x2x1w(&g5, &g5); // g5 = g^(3^POWER_OF_3)
    }

    ok3 = fp2_dlog_pe_digits_4x2x1w(base3_digits, &f3, &g3, POWER_OF_3, 3);
    mp4_zero(&acc);
    mp4_accumulate_base3_digits_and_pow_4x2x1w(&acc, &g_to_a3, g, base3_digits); // acc += a3, g_to_a3 = g^a3
    fp2_conj_4x2x1w(&g_to_minus_a3, &g_to_a3);                                  // g_to_minus_a3 = g^-a3
    fp2_mul_4x2x1w(&f5, &f4, &g_to_minus_a3);                                    // f5 = f * g^-a3 [2p]

    ok5 = fp2_dlog_pe_digits_4x2x1w(base5_digits, &f5, &g5, POWER_OF_5, 5);
    mp4_add_weighted_digits(&acc, base5_digits, POWER_OF_5, 5, THREEpF);
    mp4_store(scal, &acc);

    return ok3 & ok5;
}

static void
normalize_points_i(ec_point_t **points, fp2_t *ix, int len)
{
    fp2_t t[2 * len];

    for (int i = 0; i < len; i++) {
        fp2_copy(&t[2 * i], &points[i]->x);
        fp2_copy(&t[2 * i + 1], &points[i]->z);
    }
    fp2_batched_inv(t, 2 * len);

    for (int i = 0; i < len; i++) {
        fp2_mul(&ix[i], &points[i]->z, &t[2 * i]);
        fp2_mul(&points[i]->x, &points[i]->x, &t[2 * i + 1]);
        fp2_set_one(&points[i]->z);
    }
}

static void
normalize_curve_A(fp2_t *A, const ec_curve_t *curve)
{
    fp2_copy(A, &curve->A);
    if (!fp2_is_one(&curve->C)) {
        fp2_t C_inv;

        fp2_copy(&C_inv, &curve->C);
        fp2_inv(&C_inv);
        fp2_mul(A, A, &C_inv);
    }
}

static void
lift_two_bases(jac_point_t *P,
               jac_point_t *Q,
               jac_point_t *P1,
               jac_point_t *P2,
               ec_basis_t *PQ,
               ec_basis_t *basis,
               ec_curve_t *curve)
{
    fp2_t inverses[3];
    fp2_t v1, v2, v3, v4;

    fp2_copy(&inverses[0], &PQ->P.z);
    fp2_copy(&inverses[1], &basis->P.z);
    fp2_copy(&inverses[2], &curve->C);
    fp2_batched_inv(inverses, 3);

    fp2_set_one(&PQ->P.z);
    fp2_set_one(&basis->P.z);
    fp2_set_one(&curve->C);
    fp2_mul(&PQ->P.x, &PQ->P.x, &inverses[0]);
    fp2_mul(&basis->P.x, &basis->P.x, &inverses[1]);
    fp2_mul(&curve->A, &curve->A, &inverses[2]);

    fp2_copy(&P->x, &PQ->P.x);
    fp2_copy(&Q->x, &PQ->Q.x);
    fp2_copy(&Q->z, &PQ->Q.z);
    fp2_set_one(&P->z);
    recover_y(&P->y, &P->x, curve);

    fp2_mul(&v1, &P->x, &Q->z);
    fp2_add(&v2, &Q->x, &v1);
    fp2_sub(&v3, &Q->x, &v1);
    fp2_sqr(&v3, &v3);
    fp2_mul(&v3, &v3, &PQ->PmQ.x);
    fp2_add(&v1, &curve->A, &curve->A);
    fp2_mul(&v1, &v1, &Q->z);
    fp2_add(&v2, &v2, &v1);
    fp2_mul(&v4, &P->x, &Q->x);
    fp2_add(&v4, &v4, &Q->z);
    fp2_mul(&v2, &v2, &v4);
    fp2_mul(&v1, &v1, &Q->z);
    fp2_sub(&v2, &v2, &v1);
    fp2_mul(&v2, &v2, &PQ->PmQ.z);
    fp2_sub(&Q->y, &v3, &v2);
    fp2_add(&v1, &P->y, &P->y);
    fp2_mul(&v1, &v1, &Q->z);
    fp2_mul(&v1, &v1, &PQ->PmQ.z);
    fp2_mul(&Q->x, &Q->x, &v1);
    fp2_mul(&Q->z, &Q->z, &v1);

    fp2_sqr(&v1, &Q->z);
    fp2_mul(&Q->y, &Q->y, &v1);
    fp2_mul(&Q->x, &Q->x, &Q->z);

    fp2_copy(&P1->x, &basis->P.x);
    fp2_copy(&P2->x, &basis->Q.x);
    fp2_copy(&P2->z, &basis->Q.z);
    fp2_set_one(&P1->z);
    recover_y(&P1->y, &P1->x, curve);

    fp2_mul(&v1, &P1->x, &P2->z);
    fp2_add(&v2, &P2->x, &v1);
    fp2_sub(&v3, &P2->x, &v1);
    fp2_sqr(&v3, &v3);
    fp2_mul(&v3, &v3, &basis->PmQ.x);
    fp2_add(&v1, &curve->A, &curve->A);
    fp2_mul(&v1, &v1, &P2->z);
    fp2_add(&v2, &v2, &v1);
    fp2_mul(&v4, &P1->x, &P2->x);
    fp2_add(&v4, &v4, &P2->z);
    fp2_mul(&v2, &v2, &v4);
    fp2_mul(&v1, &v1, &P2->z);
    fp2_sub(&v2, &v2, &v1);
    fp2_mul(&v2, &v2, &basis->PmQ.z);
    fp2_sub(&P2->y, &v3, &v2);
    fp2_add(&v1, &P1->y, &P1->y);
    fp2_mul(&v1, &v1, &P2->z);
    fp2_mul(&v1, &v1, &basis->PmQ.z);
    fp2_mul(&P2->x, &P2->x, &v1);
    fp2_mul(&P2->z, &P2->z, &v1);

    fp2_sqr(&v1, &P2->z);
    fp2_mul(&P2->y, &P2->y, &v1);
    fp2_mul(&P2->x, &P2->x, &P2->z);
}

static void
normalize_points_i_52(ec_point_52t *points, fp2_52t *ix, int len)
{
    fp2_52t t[2 * len];

    for (int i = 0; i < len; i++) {
        fp2_52_copy(&t[2 * i], &points[i].X);
        fp2_52_copy(&t[2 * i + 1], &points[i].Z);
    }
    fp2_52_batched_inv(t, 2 * len);

    for (int i = 0; i < len; i++) {
        fp2_52_mul(&ix[i], &points[i].Z, &t[2 * i]);
        fp2_52_mul(&points[i].X, &points[i].X, &t[2 * i + 1]);
        fp2_52_normalize(&ix[i]);
        fp2_52_normalize(&points[i].X);
        fp2_52_set_one(&points[i].Z);
    }
}

static void
recover_y52(fp2_52t *y, const fp2_52t *x, const fp2_52t *A)
{
    fp2_52t t0;

    fp2_52_sqr(&t0, x);
    fp2_52_mul(y, &t0, A);
    fp2_52_add(y, y, x);
    fp2_52_mul(&t0, &t0, x);
    fp2_52_add(y, y, &t0);
    fp2_52_sqrt(y);
}

static void
jac_init_52(jac_point_52t *P)
{
    fp2_52_set_zero(&P->x);
    fp2_52_set_one(&P->y);
    fp2_52_set_zero(&P->z);
}

static void
copy_jac_point_52(jac_point_52t *P, const jac_point_52t *Q)
{
    fp2_52_copy(&P->x, &Q->x);
    fp2_52_copy(&P->y, &Q->y);
    fp2_52_copy(&P->z, &Q->z);
}

static void
jac_neg_52(jac_point_52t *Q, const jac_point_52t *P)
{
    fp2_52_copy(&Q->x, &P->x);
    fp2_52_neg(&Q->y, &P->y);
    fp2_52_copy(&Q->z, &P->z);
}

static bool
is_jac_equal_52(const jac_point_52t *P, const jac_point_52t *Q)
{
    fp2_52t t0, t1, t2, t3;

    fp2_52_sqr(&t0, &Q->z);
    fp2_52_mul(&t2, &P->x, &t0);
    fp2_52_sqr(&t1, &P->z);
    fp2_52_mul(&t3, &Q->x, &t1);
    fp2_52_sub(&t2, &t2, &t3);

    fp2_52_mul(&t0, &t0, &Q->z);
    fp2_52_mul(&t0, &P->y, &t0);
    fp2_52_mul(&t1, &t1, &P->z);
    fp2_52_mul(&t1, &Q->y, &t1);
    fp2_52_sub(&t0, &t0, &t1);

    return fp2_52_is_zero(&t0) && fp2_52_is_zero(&t2);
}

static void
DBL_52(jac_point_52t *Q, const jac_point_52t *P, const fp2_52t *A)
{
    fp2_52t t0, t1, t2, t3;

    if (fp2_52_is_zero(&P->x) && fp2_52_is_zero(&P->z)) {
        jac_init_52(Q);
        return;
    }

    fp2_52_sqr(&t0, &P->x);
    fp2_52_add(&t1, &t0, &t0);
    fp2_52_add(&t0, &t0, &t1);
    fp2_52_sqr(&t1, &P->z);
    fp2_52_mul(&t2, &P->x, A);
    fp2_52_add(&t2, &t2, &t2);
    fp2_52_add(&t2, &t1, &t2);
    fp2_52_mul(&t2, &t1, &t2);
    fp2_52_add(&t2, &t0, &t2);
    fp2_52_mul(&Q->z, &P->y, &P->z);
    fp2_52_add(&Q->z, &Q->z, &Q->z);
    fp2_52_sqr(&t0, &Q->z);
    fp2_52_mul(&t0, &t0, A);
    fp2_52_sqr(&t1, &P->y);
    fp2_52_add(&t1, &t1, &t1);
    fp2_52_add(&t3, &P->x, &P->x);
    fp2_52_mul(&t3, &t1, &t3);
    fp2_52_sqr(&Q->x, &t2);
    fp2_52_sub(&Q->x, &Q->x, &t0);
    fp2_52_sub(&Q->x, &Q->x, &t3);
    fp2_52_sub(&Q->x, &Q->x, &t3);
    fp2_52_sub(&Q->y, &t3, &Q->x);
    fp2_52_mul(&Q->y, &Q->y, &t2);
    fp2_52_sqr(&t1, &t1);
    fp2_52_sub(&Q->y, &Q->y, &t1);
    fp2_52_sub(&Q->y, &Q->y, &t1);
}

static void
ADD_52(jac_point_52t *R, const jac_point_52t *P, const jac_point_52t *Q, const fp2_52t *A)
{
    fp2_52t t0, t1, t2, t3, t4, t5, t6;
    jac_point_52t T;

    if (is_jac_equal_52(P, Q)) {
        DBL_52(R, P, A);
        return;
    }
    jac_neg_52(&T, P);
    if (is_jac_equal_52(&T, Q)) {
        jac_init_52(R);
        return;
    }
    if (fp2_52_is_zero(&P->x) && fp2_52_is_zero(&P->z)) {
        copy_jac_point_52(R, Q);
        return;
    } else if (fp2_52_is_zero(&Q->x) && fp2_52_is_zero(&Q->z)) {
        copy_jac_point_52(R, P);
        return;
    }

    fp2_52_sqr(&t0, &P->z);
    fp2_52_mul(&t1, &t0, &P->z);
    fp2_52_sqr(&t2, &Q->z);
    fp2_52_mul(&t3, &t2, &Q->z);
    fp2_52_mul(&t1, &t1, &Q->y);
    fp2_52_mul(&t3, &t3, &P->y);
    fp2_52_sub(&t1, &t1, &t3);
    fp2_52_mul(&t0, &t0, &Q->x);
    fp2_52_mul(&t2, &t2, &P->x);
    fp2_52_sub(&t4, &t0, &t2);
    fp2_52_add(&t0, &t0, &t2);
    fp2_52_mul(&t5, &P->z, &Q->z);
    fp2_52_mul(&R->z, &t4, &t5);
    fp2_52_sqr(&t5, &t5);
    fp2_52_mul(&t5, A, &t5);
    fp2_52_add(&t0, &t0, &t5);
    fp2_52_sqr(&t6, &t4);
    fp2_52_mul(&t5, &t0, &t6);
    fp2_52_sqr(&R->x, &t1);
    fp2_52_sub(&R->x, &R->x, &t5);
    fp2_52_mul(&t3, &t3, &t4);
    fp2_52_mul(&t3, &t3, &t6);
    fp2_52_mul(&t2, &t2, &t6);
    fp2_52_sub(&R->y, &t2, &R->x);
    fp2_52_mul(&R->y, &R->y, &t1);
    fp2_52_sub(&R->y, &R->y, &t3);
}

static void
jac_to_xz_52(ec_point_52t *P, const jac_point_52t *xyP)
{
    fp2_52_copy(&P->X, &xyP->x);
    fp2_52_copy(&P->Z, &xyP->z);
    fp2_52_sqr(&P->Z, &P->Z);
}

static void
lift_second_point_52(jac_point_52t *Q,
                     const jac_point_52t *P,
                     const ec_point_52t *PmQ,
                     const fp2_52t *A)
{
    fp2_52t v1, v2, v3, v4;

    fp2_52_mul(&v1, &P->x, &Q->z);
    fp2_52_add(&v2, &Q->x, &v1);
    fp2_52_sub(&v3, &Q->x, &v1);
    fp2_52_sqr(&v3, &v3);
    fp2_52_mul(&v3, &v3, &PmQ->X);
    fp2_52_add(&v1, A, A);
    fp2_52_mul(&v1, &v1, &Q->z);
    fp2_52_add(&v2, &v2, &v1);
    fp2_52_mul(&v4, &P->x, &Q->x);
    fp2_52_add(&v4, &v4, &Q->z);
    fp2_52_mul(&v2, &v2, &v4);
    fp2_52_mul(&v1, &v1, &Q->z);
    fp2_52_sub(&v2, &v2, &v1);
    fp2_52_mul(&v2, &v2, &PmQ->Z);
    fp2_52_sub(&Q->y, &v3, &v2);
    fp2_52_add(&v1, &P->y, &P->y);
    fp2_52_mul(&v1, &v1, &Q->z);
    fp2_52_mul(&v1, &v1, &PmQ->Z);
    fp2_52_mul(&Q->x, &Q->x, &v1);
    fp2_52_mul(&Q->z, &Q->z, &v1);

    fp2_52_sqr(&v1, &Q->z);
    fp2_52_mul(&Q->y, &Q->y, &v1);
    fp2_52_mul(&Q->x, &Q->x, &Q->z);
}

static void
lift_two_bases_52(jac_point_52t *P,
                  jac_point_52t *Q,
                  jac_point_52t *P1,
                  jac_point_52t *P2,
                  ec_basis_52t *PQ,
                  ec_basis_52t *basis,
                  const ec_point_52t *curve,
                  fp2_52t *A,
                  fp2_52t *A24)
{
    fp2_52t inverses[4];
    fp2_52t twoC;

    fp2_52_copy(&inverses[0], &PQ->P.Z);
    fp2_52_copy(&inverses[1], &basis->P.Z);
    fp2_52_copy(&inverses[2], &curve->Z);
    fp2_52_add(&twoC, &curve->Z, &curve->Z);
    fp2_52_add(A24, &curve->X, &twoC);
    fp2_52_add(&inverses[3], &twoC, &twoC);
    fp2_52_batched_inv(inverses, 4);

    fp2_52_set_one(&PQ->P.Z);
    fp2_52_set_one(&basis->P.Z);
    fp2_52_mul(&PQ->P.X, &PQ->P.X, &inverses[0]);
    fp2_52_mul(&basis->P.X, &basis->P.X, &inverses[1]);
    fp2_52_mul(A, &curve->X, &inverses[2]);
    fp2_52_mul(A24, A24, &inverses[3]);
    fp2_52_normalize(A);
    fp2_52_normalize(A24);

    fp2_52_copy(&P->x, &PQ->P.X);
    fp2_52_copy(&Q->x, &PQ->Q.X);
    fp2_52_copy(&Q->z, &PQ->Q.Z);
    fp2_52_set_one(&P->z);
    recover_y52(&P->y, &P->x, A);
    lift_second_point_52(Q, P, &PQ->PmQ, A);

    fp2_52_copy(&P1->x, &basis->P.X);
    fp2_52_copy(&P2->x, &basis->Q.X);
    fp2_52_copy(&P2->z, &basis->Q.Z);
    fp2_52_set_one(&P1->z);
    recover_y52(&P1->y, &P1->x, A);
    lift_second_point_52(P2, P1, &basis->PmQ, A);
}

static void
prepare_pairing_input_52(dlog_pairing_input_t *in,
                         ec_basis_52t *PQ,
                         ec_basis_52t *basis,
                         ec_point_52t *curve)
{
    jac_point_52t xyP;
    jac_point_52t xyQ;
    jac_point_52t xyP1;
    jac_point_52t xyP2;
    jac_point_52t temp;

    lift_two_bases_52(&xyP, &xyQ, &xyP1, &xyP2, PQ, basis, curve, &in->A52, &in->A2452);

    // Build the nine x-only points consumed by dlog_jobs:
    // P,Q,P1,P2, P-Q, P-P1, P1-Q, P-P2, P2-Q.
    jac_neg_52(&temp, &xyP1);
    ADD_52(&temp, &temp, &xyP, &in->A52);
    jac_to_xz_52(&in->point52[DLOG_POINT_PMP1], &temp);
    jac_neg_52(&temp, &xyP2);
    ADD_52(&temp, &temp, &xyP, &in->A52);
    jac_to_xz_52(&in->point52[DLOG_POINT_PMP2], &temp);
    jac_neg_52(&temp, &xyQ);
    ADD_52(&temp, &temp, &xyP1, &in->A52);
    jac_to_xz_52(&in->point52[DLOG_POINT_P1MQ], &temp);
    jac_neg_52(&temp, &xyQ);
    ADD_52(&temp, &temp, &xyP2, &in->A52);
    jac_to_xz_52(&in->point52[DLOG_POINT_P2MQ], &temp);

    in->point52[DLOG_POINT_P] = PQ->P;
    in->point52[DLOG_POINT_Q] = PQ->Q;
    in->point52[DLOG_POINT_P1] = basis->P;
    in->point52[DLOG_POINT_P2] = basis->Q;
    in->point52[DLOG_POINT_PMQ] = PQ->PmQ;

    // Normalize all x-only inputs and store ix = Z/X for cubical_ladder*_m0.
    normalize_points_i_52(in->point52, in->ix52, DLOG_POINT_COUNT);
}

static void
prepare_pairing_input(dlog_pairing_input_t *in,
                      ec_basis_t *PQ,
                      ec_basis_t *basis,
                      ec_curve_t *curve)
{
    fp2_t ix[DLOG_POINT_COUNT];
    fp2_t A;
    ec_point_t AC;
    ec_point_t A24;
    jac_point_t xyP;
    jac_point_t xyQ;
    jac_point_t xyP1;
    jac_point_t xyP2;
    jac_point_t temp;

    normalize_curve_A(&A, curve);
    fp2_64to52_local(&in->A52, &A);

    fp2_copy(&AC.x, &curve->A);
    fp2_copy(&AC.z, &curve->C);
    A24_from_AC(&A24, &AC);
    fp2_64to52_local(&in->A2452, &A24.x);

    lift_two_bases(&xyP, &xyQ, &xyP1, &xyP2, PQ, basis, curve);

    // Build the nine x-only points consumed by dlog_jobs:
    // P,Q,P1,P2, P-Q, P-P1, P1-Q, P-P2, P2-Q.
    jac_neg(&temp, &xyP1);
    ADD(&temp, &temp, &xyP, curve);
    jac_to_xz(&in->PmP1, &temp);
    jac_neg(&temp, &xyP2);
    ADD(&temp, &temp, &xyP, curve);
    jac_to_xz(&in->PmP2, &temp);
    jac_neg(&temp, &xyQ);
    ADD(&temp, &temp, &xyP1, curve);
    jac_to_xz(&in->P1mQ, &temp);
    jac_neg(&temp, &xyQ);
    ADD(&temp, &temp, &xyP2, curve);
    jac_to_xz(&in->P2mQ, &temp);

    in->point[DLOG_POINT_P] = &PQ->P;
    in->point[DLOG_POINT_Q] = &PQ->Q;
    in->point[DLOG_POINT_P1] = &basis->P;
    in->point[DLOG_POINT_P2] = &basis->Q;
    in->point[DLOG_POINT_PMQ] = &PQ->PmQ;
    in->point[DLOG_POINT_PMP1] = &in->PmP1;
    in->point[DLOG_POINT_P1MQ] = &in->P1mQ;
    in->point[DLOG_POINT_PMP2] = &in->PmP2;
    in->point[DLOG_POINT_P2MQ] = &in->P2mQ;

    normalize_points_i(in->point, ix, DLOG_POINT_COUNT);

    // Convert normalized scalar RADIX-64 points and ix values to RADIX-52.
    for (int i = 0; i < DLOG_POINT_COUNT; i++) {
        ec64to52(&in->point52[i], in->point[i]);
        fp2_64to52_local(&in->ix52[i], &ix[i]);
    }
}

static void
run_vector_ladders(ec_point_52t QnP[5],
                   ec_point_52t nP[5],
                   ec_point_52t PnQ[5],
                   ec_point_52t nQ[5],
                   const dlog_pairing_input_t *in,
                   const digit_t *n,
                   int n_bitlen)
{
    ec_point_52t P8[8];
    ec_point_52t Q8[8];
    ec_point_52t PQ8[8];
    ec_point_52t QnP8[8];
    ec_point_52t nP8[8];
    fp2_52t ixP8[8];
    fp2_52t ixQ8[8];
    fp2_52t ixPQ8[8];
    fp2_52t A248[8];

    // Jobs 0..7 fill the 8x cubical ladder; each adjacent pair in the output
    // corresponds to one Weil ratio numerator/denominator direction.
    for (int i = 0; i < 8; i++) {
        P8[i] = in->point52[dlog_jobs[i].p_idx];
        Q8[i] = in->point52[dlog_jobs[i].q_idx];
        PQ8[i] = in->point52[dlog_jobs[i].pmq_idx];
        ixP8[i] = in->ix52[dlog_jobs[i].p_idx];
        ixQ8[i] = in->ix52[dlog_jobs[i].q_idx];
        ixPQ8[i] = in->ix52[dlog_jobs[i].pmq_idx];
        A248[i] = in->A2452;
    }

    cubical_ladder8x_8x1x1x1w(QnP8, nP8, P8, Q8, PQ8, ixP8, ixQ8, ixPQ8, A248, n, n_bitlen);

    for (int i = 0; i < 4; i++) {
        QnP[i] = QnP8[2 * i];
        nP[i] = nP8[2 * i];
        PnQ[i] = QnP8[2 * i + 1];
        nQ[i] = nP8[2 * i + 1];
    }

    // Jobs 8 and 9 form the fifth ratio and run through the production 2x M0 path.
    cubical_ladder2x_m0_2x4x1x1w(&QnP[4],
                                  &nP[4],
                                  &PnQ[4],
                                  &nQ[4],
                                  &in->point52[dlog_jobs[8].p_idx],
                                  &in->point52[dlog_jobs[8].q_idx],
                                  &in->point52[dlog_jobs[8].pmq_idx],
                                  &in->ix52[dlog_jobs[8].p_idx],
                                  &in->ix52[dlog_jobs[8].q_idx],
                                  &in->ix52[dlog_jobs[8].pmq_idx],
                                  &in->A52,
                                  n,
                                  n_bitlen);
}

static void
assemble_pairings(fp2_t w[5],
                  const ec_point_52t QnP52[5],
                  const ec_point_52t nP52[5],
                  const ec_point_52t PnQ52[5],
                  const ec_point_52t nQ52[5],
                  const dlog_pairing_input_t *in)
{
    fp2_t num[5];
    fp2_t den[5];

    for (int i = 0; i < 5; i++) {
        ec_point_t QnP;
        ec_point_t nP;
        ec_point_t PnQ;
        ec_point_t nQ;
        fp2_t den0;
        fp2_t den1;

        ec52to64(&QnP, &QnP52[i]);
        ec52to64(&nP, &nP52[i]);
        ec52to64(&PnQ, &PnQ52[i]);
        ec52to64(&nQ, &nQ52[i]);

        fp2_mul(&den0, &nP.x, &in->point[dlog_pair_q[i]]->z);
        fp2_mul(&den1, &nQ.x, &in->point[dlog_pair_p[i]]->z);
        fp2_mul(&num[i], &QnP.z, &den1); // N = num0 * den1
        fp2_mul(&den[i], &den0, &PnQ.z); // D = den0 * num1
    }

    // One batch inversion completes the five Weil ratios w[i] = N_i / D_i.
    fp2_batched_inv(den, 5);
    for (int i = 0; i < 5; i++) {
        fp2_mul(&w[i], &num[i], &den[i]);
    }
}

static void
assemble_pairings_52(fp2_t w[5],
                     const ec_point_52t QnP[5],
                     const ec_point_52t nP[5],
                     const ec_point_52t PnQ[5],
                     const ec_point_52t nQ[5],
                     const dlog_pairing_input_t *in)
{
    fp2_52t num[5];
    fp2_52t den[5];

    for (int i = 0; i < 5; i++) {
        fp2_52t den0;
        fp2_52t den1;

        fp2_52_mul(&den0, &nP[i].X, &in->point52[dlog_pair_q[i]].Z);
        fp2_52_mul(&den1, &nQ[i].X, &in->point52[dlog_pair_p[i]].Z);
        fp2_52_mul(&num[i], &QnP[i].Z, &den1); // N = num0 * den1
        fp2_52_mul(&den[i], &den0, &PnQ[i].Z); // D = den0 * num1
    }

    // One batch inversion completes the five Weil ratios w[i] = N_i / D_i.
    fp2_52_batched_inv(den, 5);
    for (int i = 0; i < 5; i++) {
        fp2_52t value;

        fp2_52_mul(&value, &num[i], &den[i]);
        fp2_52to64_local(&w[i], &value);
    }
}

static void
dlog_pairing_parallel(fp2_t w[5],
                      ec_basis_t *PQ,
                      ec_basis_t *basis,
                      ec_curve_t *curve,
                      const digit_t *n,
                      int n_bitlen)
{
    dlog_pairing_input_t input;
    ec_point_52t QnP[5];
    ec_point_52t nP[5];
    ec_point_52t PnQ[5];
    ec_point_52t nQ[5];

    prepare_pairing_input(&input, PQ, basis, curve);
    run_vector_ladders(QnP, nP, PnQ, nQ, &input, n, n_bitlen);
    assemble_pairings(w, QnP, nP, PnQ, nQ, &input);
}

static void
dlog_pairing_parallel_52(fp2_t w[5],
                         ec_basis_52t *PQ,
                         ec_basis_52t *basis,
                         ec_point_52t *curve,
                         const digit_t *n,
                         int n_bitlen)
{
    dlog_pairing_input_t input;
    ec_point_52t QnP[5];
    ec_point_52t nP[5];
    ec_point_52t PnQ[5];
    ec_point_52t nQ[5];

    prepare_pairing_input_52(&input, PQ, basis, curve);
    run_vector_ladders(QnP, nP, PnQ, nQ, &input, n, n_bitlen);
    assemble_pairings_52(w, QnP, nP, PnQ, nQ, &input);
}

void
dlog_pairing_parallel_profile(fp2_t w[5],
                              ec_basis_t *PQ,
                              ec_basis_t *basis,
                              ec_curve_t *curve,
                              const digit_t *n,
                              int n_bitlen,
                              uint64_t cycles[3])
{
    dlog_pairing_input_t input;
    ec_point_52t QnP[5];
    ec_point_52t nP[5];
    ec_point_52t PnQ[5];
    ec_point_52t nQ[5];
    uint64_t t0;
    uint64_t t1;
    uint64_t t2;
    uint64_t t3;

    t0 = (uint64_t)cpucycles();
    prepare_pairing_input(&input, PQ, basis, curve);
    t1 = (uint64_t)cpucycles();
    run_vector_ladders(QnP, nP, PnQ, nQ, &input, n, n_bitlen);
    t2 = (uint64_t)cpucycles();
    assemble_pairings(w, QnP, nP, PnQ, nQ, &input);
    t3 = (uint64_t)cpucycles();

    cycles[0] = t1 - t0;
    cycles[1] = t2 - t1;
    cycles[2] = t3 - t2;
}

void
dlog_prepare_pairing_input_profile(ec_basis_t *PQ,
                                   ec_basis_t *basis,
                                   ec_curve_t *curve,
                                   uint64_t cycles[5])
{
    dlog_pairing_input_t in;
    fp2_t ix[DLOG_POINT_COUNT];
    fp2_t A;
    ec_point_t AC;
    ec_point_t A24;
    jac_point_t xyP;
    jac_point_t xyQ;
    jac_point_t xyP1;
    jac_point_t xyP2;
    jac_point_t temp;
    uint64_t t0;
    uint64_t t1;
    uint64_t t2;
    uint64_t t3;
    uint64_t t4;
    uint64_t t5;

    t0 = (uint64_t)cpucycles();
    normalize_curve_A(&A, curve);
    fp2_64to52_local(&in.A52, &A);

    fp2_copy(&AC.x, &curve->A);
    fp2_copy(&AC.z, &curve->C);
    A24_from_AC(&A24, &AC);
    fp2_64to52_local(&in.A2452, &A24.x);
    t1 = (uint64_t)cpucycles();

    lift_two_bases(&xyP, &xyQ, &xyP1, &xyP2, PQ, basis, curve);
    t2 = (uint64_t)cpucycles();

    jac_neg(&temp, &xyP1);
    ADD(&temp, &temp, &xyP, curve);
    jac_to_xz(&in.PmP1, &temp);
    jac_neg(&temp, &xyP2);
    ADD(&temp, &temp, &xyP, curve);
    jac_to_xz(&in.PmP2, &temp);
    jac_neg(&temp, &xyQ);
    ADD(&temp, &temp, &xyP1, curve);
    jac_to_xz(&in.P1mQ, &temp);
    jac_neg(&temp, &xyQ);
    ADD(&temp, &temp, &xyP2, curve);
    jac_to_xz(&in.P2mQ, &temp);

    in.point[DLOG_POINT_P] = &PQ->P;
    in.point[DLOG_POINT_Q] = &PQ->Q;
    in.point[DLOG_POINT_P1] = &basis->P;
    in.point[DLOG_POINT_P2] = &basis->Q;
    in.point[DLOG_POINT_PMQ] = &PQ->PmQ;
    in.point[DLOG_POINT_PMP1] = &in.PmP1;
    in.point[DLOG_POINT_P1MQ] = &in.P1mQ;
    in.point[DLOG_POINT_PMP2] = &in.PmP2;
    in.point[DLOG_POINT_P2MQ] = &in.P2mQ;
    t3 = (uint64_t)cpucycles();

    normalize_points_i(in.point, ix, DLOG_POINT_COUNT);
    t4 = (uint64_t)cpucycles();

    for (int i = 0; i < DLOG_POINT_COUNT; i++) {
        ec64to52(&in.point52[i], in.point[i]);
        fp2_64to52_local(&in.ix52[i], &ix[i]);
    }
    t5 = (uint64_t)cpucycles();

    cycles[0] = t1 - t0;
    cycles[1] = t2 - t1;
    cycles[2] = t3 - t2;
    cycles[3] = t4 - t3;
    cycles[4] = t5 - t4;
}

void
ec_dlog_weil_5_pairing_parallel(digit_t *scalarP1,
                                digit_t *scalarQ1,
                                digit_t *scalarP2,
                                digit_t *scalarQ2,
                                ec_basis_t *PQ5,
                                ec_basis_t *basis,
                                ec_curve_t *curve)
{
    fp2_t w[5];
    fp2_t targets[4];
    digit_t *scalars[4] = { scalarQ1, scalarP1, scalarQ2, scalarP2 };
    bool ok;

    dlog_pairing_parallel(w, PQ5, basis, curve, FIVEpF, FIVEpF_bitlen);
    targets[0] = w[1];
    targets[1] = w[2];
    targets[2] = w[3];
    targets[3] = w[4];
    ok = fp2_dlog_5e_4x(scalars, targets, &w[0], POWER_OF_5);
    assert(ok);
    (void)ok;

#ifndef NDEBUG
    ec_point_t test_comput;
    ec_biscalar_mul(&test_comput, curve, scalarP1, scalarQ1, PQ5);
    assert(ec_is_equal(&test_comput, &basis->P));
    ec_biscalar_mul(&test_comput, curve, scalarP2, scalarQ2, PQ5);
    assert(ec_is_equal(&test_comput, &basis->Q));
#endif
}

void
ec_dlog_weil_35_pairing_parallel(digit_t *scalarP1,
                                 digit_t *scalarQ1,
                                 digit_t *scalarP2,
                                 digit_t *scalarQ2,
                                 ec_basis_t *PQ35,
                                 ec_basis_t *basis,
                                 ec_curve_t *curve)
{
    fp2_t w[5];
    fp2_t targets[4];
    digit_t *scalars[4] = { scalarQ1, scalarP1, scalarQ2, scalarP2 };
    bool ok;

    dlog_pairing_parallel(w, PQ35, basis, curve, THREE_FIVE_pF, THREE_FIVE_bitlen);
    targets[0] = w[1];
    targets[1] = w[2];
    targets[2] = w[3];
    targets[3] = w[4];
    ok = fp2_dlog_35_4x(scalars, targets, &w[0]);
    assert(ok);
    (void)ok;

#ifndef NDEBUG
    ec_point_t test_comput;
    ec_biscalar_mul(&test_comput, curve, scalarP1, scalarQ1, PQ35);
    assert(ec_is_equal(&test_comput, &basis->P));
    ec_biscalar_mul(&test_comput, curve, scalarP2, scalarQ2, PQ35);
    assert(ec_is_equal(&test_comput, &basis->Q));
#endif
}

void
ec_dlog_weil_5_pairing_parallel_52(digit_t *scalarP1,
                                   digit_t *scalarQ1,
                                   digit_t *scalarP2,
                                   digit_t *scalarQ2,
                                   ec_basis_52t *PQ5,
                                   ec_basis_52t *basis,
                                   ec_point_52t *curve)
{
    fp2_t w[5];
    fp2_t targets[4];
    digit_t *scalars[4] = { scalarQ1, scalarP1, scalarQ2, scalarP2 };
    bool ok;

    dlog_pairing_parallel_52(w, PQ5, basis, curve, FIVEpF, FIVEpF_bitlen);
    targets[0] = w[1];
    targets[1] = w[2];
    targets[2] = w[3];
    targets[3] = w[4];
    ok = fp2_dlog_5e_4x(scalars, targets, &w[0], POWER_OF_5);
    assert(ok);
    (void)ok;
}

void
ec_dlog_weil_35_pairing_parallel_52(digit_t *scalarP1,
                                    digit_t *scalarQ1,
                                    digit_t *scalarP2,
                                    digit_t *scalarQ2,
                                    ec_basis_52t *PQ35,
                                    ec_basis_52t *basis,
                                    ec_point_52t *curve)
{
    fp2_t w[5];
    fp2_t targets[4];
    digit_t *scalars[4] = { scalarQ1, scalarP1, scalarQ2, scalarP2 };
    bool ok;

    dlog_pairing_parallel_52(w, PQ35, basis, curve, THREE_FIVE_pF, THREE_FIVE_bitlen);
    targets[0] = w[1];
    targets[1] = w[2];
    targets[2] = w[3];
    targets[3] = w[4];
    ok = fp2_dlog_35_4x(scalars, targets, &w[0]);
    assert(ok);
    (void)ok;
}
