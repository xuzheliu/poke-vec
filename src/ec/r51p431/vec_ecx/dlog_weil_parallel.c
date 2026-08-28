#include "curve.h"
#include "curve_extras.h"
#include "fp431_vec.h"
#include "fp2_51.h"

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

typedef struct jac_point_51t
{
    fp2_51t x;
    fp2_51t y;
    fp2_51t z;
} jac_point_51t;

typedef struct dlog_pairing_job_t
{
    int p_idx;
    int q_idx;
    int pmq_idx;
} dlog_pairing_job_t;

typedef struct dlog_pairing_input_t
{
    ec_point_t *point[DLOG_POINT_COUNT];
    ec_point_51t point51[DLOG_POINT_COUNT];
    fp2_51t ix51[DLOG_POINT_COUNT];
    fp2_51t A51;
    fp2_51t A2451;
    jac_point_51t source_xy[2];
    jac_point_51t target_xy[2];
    ec_point_t PmP1;
    ec_point_t P1mQ;
    ec_point_t PmP2;
    ec_point_t P2mQ;
} dlog_pairing_input_t;

typedef struct tate_dlog_params_t
{
    const digit_t *order;
    int order_bits;
    int five_exponent;
    bool five_only;
    int recovery_order;
} tate_dlog_params_t;

enum {
    TATE_TWO_EXPONENT = 128,
    TATE_5_EXPONENT = POWER_OF_5,
    TATE_35_EXPONENT_3 = POWER_OF_3 - 2,
    TATE_35_EXPONENT_5 = POWER_OF_5,
    TATE_35_RECOVERY_ORDER = 9,
    TATE_35_RECOVERY_BITS = 4
};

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

static const dlog_pairing_job_t tate_jobs[5] = {
    // A reduced Tate DLOG needs one reference value and four target values.
    // When the reference value loses a small prime-power factor, recovery is
    // handled separately on the curve.
    { DLOG_POINT_P, DLOG_POINT_Q, DLOG_POINT_PMQ },
    { DLOG_POINT_P, DLOG_POINT_P1, DLOG_POINT_PMP1 },
    { DLOG_POINT_P1, DLOG_POINT_Q, DLOG_POINT_P1MQ },
    { DLOG_POINT_P, DLOG_POINT_P2, DLOG_POINT_PMP2 },
    { DLOG_POINT_P2, DLOG_POINT_Q, DLOG_POINT_P2MQ },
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
fp2_64to51_local(fp2_51t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

static void
pack_fp2_8x51(vfp2_t *packed, const fp2_51t values[8])
{
    fp51_t re[8];
    fp51_t im[8];

    for (int lane = 0; lane < 8; lane++) {
        memcpy(re[lane], values[lane].re, sizeof(fp51_t));
        memcpy(im[lane], values[lane].im, sizeof(fp51_t));
    }
    fp8_pack_8elements(&packed->re, re);
    fp8_pack_8elements(&packed->im, im);
}

static void
unpack_fp2_8x51(fp2_51t values[8], const vfp2_t *packed)
{
    fp51_t re[8];
    fp51_t im[8];

    fp8_unpack_8elements(re, &packed->re);
    fp8_unpack_8elements(im, &packed->im);
    for (int lane = 0; lane < 8; lane++) {
        memcpy(values[lane].re, re[lane], sizeof(fp51_t));
        memcpy(values[lane].im, im[lane], sizeof(fp51_t));
    }
}

static bool
divide_order_by_small(digit_t quotient[NWORDS_ORDER],
                      const digit_t value[NWORDS_ORDER],
                      digit_t divisor)
{
    digit_t remainder = 0;

    for (int word = NWORDS_ORDER - 1; word >= 0; word--) {
        const __uint128_t numerator = ((__uint128_t)remainder << 64) | value[word];

        quotient[word] = (digit_t)(numerator / divisor);
        remainder = (digit_t)(numerator % divisor);
    }
    return remainder == 0;
}

typedef struct mp4_64_t
{
    __m512i limb[NWORDS_ORDER];
} mp4_64_t;

/*
 * fp2 dlog uses the existing fp8_51 / fp2_*_4x2x1w layout.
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

// R51 + P51 in radix-51 representation, used only by the [0, 2p) is-one check.
static const uint64_t R_PLUS_P51[FP51_LIMBS] = {
    0x00000000134fef74ULL,
    0x0000000000000000ULL,
    0x0001f8f360000000ULL,
    0x0006aecd26b1375eULL,
    0x0002d9f127a4a931ULL,
    0x000237157875c4efULL,
    0x0001fae0c7006bcbULL,
    0x0004db14e6d4c1b6ULL,
    0x0000000000adcc31ULL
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
fp2_set_one_4x2x1w(fp8_51 *r)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = _SET(0, R51[i], 0, R51[i], 0, R51[i], 0, R51[i]); // r = 1 in all four fp2 lanes
    }
}

static void
fp2_pack_4x2x1w_51(fp8_51 *r, const fp2_51t a[4])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = _SET(a[0].im[i],
                          a[0].re[i],
                          a[1].im[i],
                          a[1].re[i],
                          a[2].im[i],
                          a[2].re[i],
                          a[3].im[i],
                          a[3].re[i]); // r = im0|re0|im1|re1|im2|re2|im3|re3
    }
}

static void
fp2_unpack_4x2x1w_51(fp2_51t a[4], const fp8_51 *r)
{
    for (int lane = 0; lane < 4; lane++) {
        const int re_lane = 6 - 2 * lane;
        const int im_lane = re_lane + 1;

        get_channel_8x1w(a[lane].re, r, re_lane);
        get_channel_8x1w(a[lane].im, r, im_lane);
    }
}

static void
fp2_broadcast_4x2x1w_51(fp8_51 *r, const fp2_51t *a)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = _SET(a->im[i],
                          a->re[i],
                          a->im[i],
                          a->re[i],
                          a->im[i],
                          a->re[i],
                          a->im[i],
                          a->re[i]); // r = a|a|a|a in 4x2x1w fp2 layout
    }
}

static void
fp2_conj_4x2x1w(fp8_51 *r, const fp8_51 *a)
{
    fp8_51 zero;
    fp8_51 neg;

    memset(&zero, 0, sizeof(zero));
    fp8_sub_add2p(&neg, &zero, a); // neg [4p], consumed by the next dlog multiplication

    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = VMBLEND(MASK_HI, a->limb[i], neg.limb[i]); // r = re - im*i
    }
}

static void
fp2_select_4x2x1w(fp8_51 *r, const fp8_51 *a, const fp8_51 *b, unsigned mask4)
{
    __mmask8 mask8 = dlog_fp2_lane_mask(mask4);

    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = VMBLEND(mask8, a->limb[i], b->limb[i]); // r = mask ? b : a, per logical fp2 lane
    }
}

unsigned
fp2_is_one_mask_4x_packed(const fp8_51 *a)
{
    fp8_51 reduced = *a;
    fp8_51 one;
    __mmask8 eq = 0xff;

    fp8_cond_sub_p(&reduced, &reduced);
    fp2_set_one_4x2x1w(&one);
    for (int i = 0; i < FP51_LIMBS; i++) {
        eq &= _mm512_cmpeq_epi64_mask(reduced.limb[i], one.limb[i]); // both re and im lanes must match
    }

    return dlog_fp2_lane_mask_from_eq(eq);
}

// INPUT  a : 4x2x1w fp2 lanes, each physical field lane in [0, 2p).
// OUTPUT logical lane bit set iff the fp2 lane equals Montgomery one modulo p.
unsigned
fp2_is_one_mask_4x_packed_2p(const fp8_51 *a)
{
    __mmask8 eq = 0xff;

    for (int i = 0; i < FP51_LIMBS; i++) {
        __m512i one;
        __m512i one_p;
        __mmask8 eq_one;
        __mmask8 eq_one_p;

        one = _SET(0, R51[i], 0, R51[i], 0, R51[i], 0, R51[i]);
        one_p = _SET(P51[i],
                     R_PLUS_P51[i],
                     P51[i],
                     R_PLUS_P51[i],
                     P51[i],
                     R_PLUS_P51[i],
                     P51[i],
                     R_PLUS_P51[i]);
        eq_one = _mm512_cmpeq_epi64_mask(a->limb[i], one);     // a == 1
        eq_one_p = _mm512_cmpeq_epi64_mask(a->limb[i], one_p); // a == 1+p
        eq &= (eq_one | eq_one_p);
    }

    return dlog_fp2_lane_mask_from_eq(eq);
}

static unsigned
fp2_is_one_mask_4x2x1w(const fp8_51 *a)
{
    return fp2_is_one_mask_4x_packed_2p(a);
}

static void
fp2_pow3_4x2x1w(fp8_51 *r, const fp8_51 *a)
{
    fp8_51 t1;

    fp2_sqr_4x2x1w(&t1, a);         // t1 = a^2 [2p]
    fp2_mul_4x2x1w(r, &t1, a);      // r  = a^3 [2p]
}

static void
fp2_pow5_4x2x1w(fp8_51 *r, const fp8_51 *a)
{
    fp8_51 t1;

    fp2_sqr_4x2x1w(&t1, a);           // t1 = a^2 [2p]
    fp2_sqr_4x2x1w(&t1, &t1);         // t1 = a^4 [2p]
    fp2_mul_4x2x1w(r, &t1, a);        // r  = a^5 [2p]
}

static void
fp2_pow_radix_4x2x1w(fp8_51 *r, const fp8_51 *a, int radix)
{
    if (radix == 3) {
        fp2_pow3_4x2x1w(r, a);
    } else {
        fp2_pow5_4x2x1w(r, a);
    }
}

static void
fp2_power_by_digit_4x2x1w(fp8_51 *r, const fp8_51 *base, const uint8_t digit[4], int radix)
{
    fp8_51 pow;

    fp2_set_one_4x2x1w(r); // r = base^0
    pow = *base;           // pow = base^1

    for (int i = 1; i < radix; i++) {
        fp8_51 next;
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
fp2_factor_and_pow_radix_4x2x1w(fp8_51 *factor,
                                fp8_51 *next,
                                const fp8_51 *base,
                                const uint8_t digit[4],
                                int radix)
{
    fp8_51 t1, t2, t3, t4;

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
                       fp8_51 *pows_f,
                       fp8_51 *pows_g,
                       long stacklen,
                       int radix)
{
    if (len == 0) {
        return true;
    } else if (len == 1) {
        fp8_51 cur = pows_f[stacklen - 1]; // cur = f * g^(-digit), advanced below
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
            fp8_51 factor;
            fp8_51 next_g;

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
fp2_dlog_pe_digits_4x2x1w(uint8_t digits[][4], const fp8_51 *f, const fp8_51 *g, int e, int radix)
{
    fp8_51 pows_f[16];
    fp8_51 pows_g[16];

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
                                           fp8_51 *pow_out,
                                           const fp8_51 *base_g,
                                           uint8_t base3_digits[][4],
                                           int exponent_3)
{
    static const digit_t one[NWORDS_ORDER] = { 1 };
    digit_t weight[NWORDS_ORDER];
    fp8_51 base;

    memcpy(weight, one, NWORDS_ORDER * sizeof(digit_t));
    fp2_set_one_4x2x1w(pow_out);
    base = *base_g;

    for (int i = 0; i < exponent_3; i++) {
        digit_t multiples[5][NWORDS_ORDER];
        mp4_64_t term;
        fp8_51 factor;

        mp_multiples_for_weight(multiples, weight, 3);
        mp4_term_from_digit_multiples(&term, multiples, base3_digits[i], 3);
        mp4_add(acc, acc, &term);

        fp2_power_by_digit_4x2x1w(&factor, &base, base3_digits[i], 3); // factor = base^base3_digits[i]
        fp2_mul_4x2x1w(pow_out, pow_out, &factor);                     // pow_out *= factor [2p]

        if (i + 1 < exponent_3) {
            mp_mul3(weight, weight, NWORDS_ORDER);
            fp2_pow3_4x2x1w(&base, &base); // base = g^(3^(i+1))
        }
    }
}

static inline __attribute__((always_inline)) bool
fp2_dlog_35e_4x51(digit_t *scal[4],
                   const fp2_51t f[4],
                   const fp2_51t *g,
                   int exponent_3,
                   int exponent_5,
                   const digit_t *order_3)
{
    fp8_51 f4;
    fp8_51 g4;
    fp8_51 f3;
    fp8_51 g3;
    fp8_51 f5;
    fp8_51 g5;
    fp8_51 g_to_a3;
    fp8_51 g_to_minus_a3;
    uint8_t base3_digits[POWER_OF_3][4];
    uint8_t base5_digits[POWER_OF_5][4];
    mp4_64_t acc;
    bool ok3;
    bool ok5;

    assert(exponent_3 <= POWER_OF_3);
    assert(exponent_5 <= POWER_OF_5);
    fp2_pack_4x2x1w_51(&f4, f);     // f4 = f0|f1|f2|f3
    fp2_broadcast_4x2x1w_51(&g4, g); // g4 = g|g|g|g

    f3 = f4;
    g3 = g4;
    for (int i = 0; i < exponent_5; i++) {
        fp2_pow5_4x2x1w(&f3, &f3);
        fp2_pow5_4x2x1w(&g3, &g3);
    }

    g5 = g4;
    for (int i = 0; i < exponent_3; i++) {
        fp2_pow3_4x2x1w(&g5, &g5);
    }

    ok3 = fp2_dlog_pe_digits_4x2x1w(base3_digits, &f3, &g3, exponent_3, 3);
    mp4_zero(&acc);
    mp4_accumulate_base3_digits_and_pow_4x2x1w(&acc,
                                                &g_to_a3,
                                                &g4,
                                                base3_digits,
                                                exponent_3);
    fp2_conj_4x2x1w(&g_to_minus_a3, &g_to_a3);
    fp2_mul_4x2x1w(&f5, &f4, &g_to_minus_a3);

    ok5 = fp2_dlog_pe_digits_4x2x1w(base5_digits, &f5, &g5, exponent_5, 5);
    mp4_add_weighted_digits(&acc, base5_digits, exponent_5, 5, order_3);
    mp4_store(scal, &acc);
    return ok3 & ok5;
}

static bool
fp2_dlog_tate_35_4x51(digit_t *scal[4],
                       const fp2_51t f[4],
                       const fp2_51t *g)
{
    digit_t reduced_order_3[NWORDS_ORDER];

    if (!divide_order_by_small(reduced_order_3,
                               THREEpF,
                               TATE_35_RECOVERY_ORDER)) {
        return false;
    }
    return fp2_dlog_35e_4x51(scal,
                             f,
                             g,
                             TATE_35_EXPONENT_3,
                             TATE_35_EXPONENT_5,
                             reduced_order_3);
}

bool
fp2_dlog_5e_4x51(digit_t *scal[4], const fp2_51t f[4], const fp2_51t *g, int e)
{
    fp8_51 f4;
    fp8_51 g4;
    uint8_t digits[POWER_OF_5][4];
    bool ok;

    assert(e <= POWER_OF_5);
    fp2_pack_4x2x1w_51(&f4, f);     // f4 = f0|f1|f2|f3
    fp2_broadcast_4x2x1w_51(&g4, g); // g4 = g|g|g|g

    ok = fp2_dlog_pe_digits_4x2x1w(digits, &f4, &g4, e, 5); // digits[lane] in base 5
    mp4_write_radix_digits(scal, digits, e, 5);
    return ok;
}

bool
fp2_dlog_5e_4x(digit_t *scal[4], const fp2_t f[4], const fp2_t *g, int e)
{
    fp2_51t f51[4];
    fp2_51t g51;

    for (int i = 0; i < 4; i++) {
        fp2_64to51_local(&f51[i], &f[i]);
    }
    fp2_64to51_local(&g51, g);
    return fp2_dlog_5e_4x51(scal, f51, &g51, e);
}

bool
fp2_dlog_35_4x51(digit_t *scal[4], const fp2_51t f[4], const fp2_51t *g)
{
    return fp2_dlog_35e_4x51(scal,
                             f,
                             g,
                             POWER_OF_3,
                             POWER_OF_5,
                             THREEpF);
}

bool
fp2_dlog_35_4x(digit_t *scal[4], const fp2_t f[4], const fp2_t *g)
{
    fp2_51t f51[4];
    fp2_51t g51;

    for (int i = 0; i < 4; i++) {
        fp2_64to51_local(&f51[i], &f[i]);
    }
    fp2_64to51_local(&g51, g);
    return fp2_dlog_35_4x51(scal, f51, &g51);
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
normalize_points_i_51(ec_point_51t *points, fp2_51t *ix, int len)
{
    fp2_51t t[2 * len];

    for (int i = 0; i < len; i++) {
        fp2_51_copy(&t[2 * i], &points[i].X);
        fp2_51_copy(&t[2 * i + 1], &points[i].Z);
    }
    fp2_51_batched_inv(t, 2 * len);

    for (int i = 0; i < len; i++) {
        fp2_51_mul(&ix[i], &points[i].Z, &t[2 * i]);
        fp2_51_mul(&points[i].X, &points[i].X, &t[2 * i + 1]);
        fp2_51_normalize(&ix[i]);
        fp2_51_normalize(&points[i].X);
        fp2_51_set_one(&points[i].Z);
    }
}

static void
recover_y51(fp2_51t *y, const fp2_51t *x, const fp2_51t *A)
{
    fp2_51t t0;

    fp2_51_sqr(&t0, x);
    fp2_51_mul(y, &t0, A);
    fp2_51_add(y, y, x);
    fp2_51_mul(&t0, &t0, x);
    fp2_51_add(y, y, &t0);
    fp2_51_sqrt(y);
}

static void
jac_init_51(jac_point_51t *P)
{
    fp2_51_set_zero(&P->x);
    fp2_51_set_one(&P->y);
    fp2_51_set_zero(&P->z);
}

static void
copy_jac_point_51(jac_point_51t *P, const jac_point_51t *Q)
{
    fp2_51_copy(&P->x, &Q->x);
    fp2_51_copy(&P->y, &Q->y);
    fp2_51_copy(&P->z, &Q->z);
}

static void
jac_neg_51(jac_point_51t *Q, const jac_point_51t *P)
{
    fp2_51_copy(&Q->x, &P->x);
    fp2_51_neg(&Q->y, &P->y);
    fp2_51_copy(&Q->z, &P->z);
}

static bool
is_jac_equal_51(const jac_point_51t *P, const jac_point_51t *Q)
{
    fp2_51t t0, t1, t2, t3;

    fp2_51_sqr(&t0, &Q->z);
    fp2_51_mul(&t2, &P->x, &t0);
    fp2_51_sqr(&t1, &P->z);
    fp2_51_mul(&t3, &Q->x, &t1);
    fp2_51_sub(&t2, &t2, &t3);

    fp2_51_mul(&t0, &t0, &Q->z);
    fp2_51_mul(&t0, &P->y, &t0);
    fp2_51_mul(&t1, &t1, &P->z);
    fp2_51_mul(&t1, &Q->y, &t1);
    fp2_51_sub(&t0, &t0, &t1);

    return fp2_51_is_zero(&t0) && fp2_51_is_zero(&t2);
}

static void
DBL_51(jac_point_51t *Q, const jac_point_51t *P, const fp2_51t *A)
{
    fp2_51t t0, t1, t2, t3;

    if (fp2_51_is_zero(&P->x) && fp2_51_is_zero(&P->z)) {
        jac_init_51(Q);
        return;
    }

    fp2_51_sqr(&t0, &P->x);
    fp2_51_add(&t1, &t0, &t0);
    fp2_51_add(&t0, &t0, &t1);
    fp2_51_sqr(&t1, &P->z);
    fp2_51_mul(&t2, &P->x, A);
    fp2_51_add(&t2, &t2, &t2);
    fp2_51_add(&t2, &t1, &t2);
    fp2_51_mul(&t2, &t1, &t2);
    fp2_51_add(&t2, &t0, &t2);
    fp2_51_mul(&Q->z, &P->y, &P->z);
    fp2_51_add(&Q->z, &Q->z, &Q->z);
    fp2_51_sqr(&t0, &Q->z);
    fp2_51_mul(&t0, &t0, A);
    fp2_51_sqr(&t1, &P->y);
    fp2_51_add(&t1, &t1, &t1);
    fp2_51_add(&t3, &P->x, &P->x);
    fp2_51_mul(&t3, &t1, &t3);
    fp2_51_sqr(&Q->x, &t2);
    fp2_51_sub(&Q->x, &Q->x, &t0);
    fp2_51_sub(&Q->x, &Q->x, &t3);
    fp2_51_sub(&Q->x, &Q->x, &t3);
    fp2_51_sub(&Q->y, &t3, &Q->x);
    fp2_51_mul(&Q->y, &Q->y, &t2);
    fp2_51_sqr(&t1, &t1);
    fp2_51_sub(&Q->y, &Q->y, &t1);
    fp2_51_sub(&Q->y, &Q->y, &t1);
}

static void
ADD_51(jac_point_51t *R, const jac_point_51t *P, const jac_point_51t *Q, const fp2_51t *A)
{
    fp2_51t t0, t1, t2, t3, t4, t5, t6;
    jac_point_51t T;

    if (is_jac_equal_51(P, Q)) {
        DBL_51(R, P, A);
        return;
    }
    jac_neg_51(&T, P);
    if (is_jac_equal_51(&T, Q)) {
        jac_init_51(R);
        return;
    }
    if (fp2_51_is_zero(&P->x) && fp2_51_is_zero(&P->z)) {
        copy_jac_point_51(R, Q);
        return;
    } else if (fp2_51_is_zero(&Q->x) && fp2_51_is_zero(&Q->z)) {
        copy_jac_point_51(R, P);
        return;
    }

    fp2_51_sqr(&t0, &P->z);
    fp2_51_mul(&t1, &t0, &P->z);
    fp2_51_sqr(&t2, &Q->z);
    fp2_51_mul(&t3, &t2, &Q->z);
    fp2_51_mul(&t1, &t1, &Q->y);
    fp2_51_mul(&t3, &t3, &P->y);
    fp2_51_sub(&t1, &t1, &t3);
    fp2_51_mul(&t0, &t0, &Q->x);
    fp2_51_mul(&t2, &t2, &P->x);
    fp2_51_sub(&t4, &t0, &t2);
    fp2_51_add(&t0, &t0, &t2);
    fp2_51_mul(&t5, &P->z, &Q->z);
    fp2_51_mul(&R->z, &t4, &t5);
    fp2_51_sqr(&t5, &t5);
    fp2_51_mul(&t5, A, &t5);
    fp2_51_add(&t0, &t0, &t5);
    fp2_51_sqr(&t6, &t4);
    fp2_51_mul(&t5, &t0, &t6);
    fp2_51_sqr(&R->x, &t1);
    fp2_51_sub(&R->x, &R->x, &t5);
    fp2_51_mul(&t3, &t3, &t4);
    fp2_51_mul(&t3, &t3, &t6);
    fp2_51_mul(&t2, &t2, &t6);
    fp2_51_sub(&R->y, &t2, &R->x);
    fp2_51_mul(&R->y, &R->y, &t1);
    fp2_51_sub(&R->y, &R->y, &t3);
}

static void
jac_to_xz_51(ec_point_51t *P, const jac_point_51t *xyP)
{
    fp2_51_copy(&P->X, &xyP->x);
    fp2_51_copy(&P->Z, &xyP->z);
    fp2_51_sqr(&P->Z, &P->Z);
}

static void
lift_second_point_51(jac_point_51t *Q,
                     const jac_point_51t *P,
                     const ec_point_51t *PmQ,
                     const fp2_51t *A)
{
    fp2_51t v1, v2, v3, v4;

    fp2_51_mul(&v1, &P->x, &Q->z);
    fp2_51_add(&v2, &Q->x, &v1);
    fp2_51_sub(&v3, &Q->x, &v1);
    fp2_51_sqr(&v3, &v3);
    fp2_51_mul(&v3, &v3, &PmQ->X);
    fp2_51_add(&v1, A, A);
    fp2_51_mul(&v1, &v1, &Q->z);
    fp2_51_add(&v2, &v2, &v1);
    fp2_51_mul(&v4, &P->x, &Q->x);
    fp2_51_add(&v4, &v4, &Q->z);
    fp2_51_mul(&v2, &v2, &v4);
    fp2_51_mul(&v1, &v1, &Q->z);
    fp2_51_sub(&v2, &v2, &v1);
    fp2_51_mul(&v2, &v2, &PmQ->Z);
    fp2_51_sub(&Q->y, &v3, &v2);
    fp2_51_add(&v1, &P->y, &P->y);
    fp2_51_mul(&v1, &v1, &Q->z);
    fp2_51_mul(&v1, &v1, &PmQ->Z);
    fp2_51_mul(&Q->x, &Q->x, &v1);
    fp2_51_mul(&Q->z, &Q->z, &v1);

    fp2_51_sqr(&v1, &Q->z);
    fp2_51_mul(&Q->y, &Q->y, &v1);
    fp2_51_mul(&Q->x, &Q->x, &Q->z);
}

static void
lift_two_bases_51(jac_point_51t *P,
                  jac_point_51t *Q,
                  jac_point_51t *P1,
                  jac_point_51t *P2,
                  ec_basis_51t *PQ,
                  ec_basis_51t *basis,
                  const ec_point_51t *curve,
                  fp2_51t *A,
                  fp2_51t *A24)
{
    fp2_51t inverses[4];
    fp2_51t twoC;

    fp2_51_copy(&inverses[0], &PQ->P.Z);
    fp2_51_copy(&inverses[1], &basis->P.Z);
    fp2_51_copy(&inverses[2], &curve->Z);
    fp2_51_add(&twoC, &curve->Z, &curve->Z);
    fp2_51_add(A24, &curve->X, &twoC);
    fp2_51_add(&inverses[3], &twoC, &twoC);
    fp2_51_batched_inv(inverses, 4);

    fp2_51_set_one(&PQ->P.Z);
    fp2_51_set_one(&basis->P.Z);
    fp2_51_mul(&PQ->P.X, &PQ->P.X, &inverses[0]);
    fp2_51_mul(&basis->P.X, &basis->P.X, &inverses[1]);
    fp2_51_mul(A, &curve->X, &inverses[2]);
    fp2_51_mul(A24, A24, &inverses[3]);
    fp2_51_normalize(A);
    fp2_51_normalize(A24);

    fp2_51_copy(&P->x, &PQ->P.X);
    fp2_51_copy(&Q->x, &PQ->Q.X);
    fp2_51_copy(&Q->z, &PQ->Q.Z);
    fp2_51_set_one(&P->z);
    recover_y51(&P->y, &P->x, A);
    lift_second_point_51(Q, P, &PQ->PmQ, A);

    fp2_51_copy(&P1->x, &basis->P.X);
    fp2_51_copy(&P2->x, &basis->Q.X);
    fp2_51_copy(&P2->z, &basis->Q.Z);
    fp2_51_set_one(&P1->z);
    recover_y51(&P1->y, &P1->x, A);
    lift_second_point_51(P2, P1, &basis->PmQ, A);
}

static void
prepare_pairing_input_51(dlog_pairing_input_t *in,
                         ec_basis_51t *PQ,
                         ec_basis_51t *basis,
                         ec_point_51t *curve)
{
    jac_point_51t temp;

    lift_two_bases_51(&in->source_xy[0],
                      &in->source_xy[1],
                      &in->target_xy[0],
                      &in->target_xy[1],
                      PQ,
                      basis,
                      curve,
                      &in->A51,
                      &in->A2451);

    // Build the nine x-only points consumed by dlog_jobs:
    // P,Q,P1,P2, P-Q, P-P1, P1-Q, P-P2, P2-Q.
    jac_neg_51(&temp, &in->target_xy[0]);
    ADD_51(&temp, &temp, &in->source_xy[0], &in->A51);
    jac_to_xz_51(&in->point51[DLOG_POINT_PMP1], &temp);
    jac_neg_51(&temp, &in->target_xy[1]);
    ADD_51(&temp, &temp, &in->source_xy[0], &in->A51);
    jac_to_xz_51(&in->point51[DLOG_POINT_PMP2], &temp);
    jac_neg_51(&temp, &in->source_xy[1]);
    ADD_51(&temp, &temp, &in->target_xy[0], &in->A51);
    jac_to_xz_51(&in->point51[DLOG_POINT_P1MQ], &temp);
    jac_neg_51(&temp, &in->source_xy[1]);
    ADD_51(&temp, &temp, &in->target_xy[1], &in->A51);
    jac_to_xz_51(&in->point51[DLOG_POINT_P2MQ], &temp);

    in->point51[DLOG_POINT_P] = PQ->P;
    in->point51[DLOG_POINT_Q] = PQ->Q;
    in->point51[DLOG_POINT_P1] = basis->P;
    in->point51[DLOG_POINT_P2] = basis->Q;
    in->point51[DLOG_POINT_PMQ] = PQ->PmQ;

    // Normalize all x-only inputs and store ix = Z/X for cubical_ladder*_m0.
    normalize_points_i_51(in->point51, in->ix51, DLOG_POINT_COUNT);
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
    fp2_64to51_local(&in->A51, &A);

    fp2_copy(&AC.x, &curve->A);
    fp2_copy(&AC.z, &curve->C);
    A24_from_AC(&A24, &AC);
    fp2_64to51_local(&in->A2451, &A24.x);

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

    // Convert normalized scalar RADIX-64 points and ix values to RADIX-51.
    for (int i = 0; i < DLOG_POINT_COUNT; i++) {
        ec64to51(&in->point51[i], in->point[i]);
        fp2_64to51_local(&in->ix51[i], &ix[i]);
    }
}

static void
run_vector_ladders(ec_point_51t QnP[5],
                   ec_point_51t nP[5],
                   ec_point_51t PnQ[5],
                   ec_point_51t nQ[5],
                   const dlog_pairing_input_t *in,
                   const digit_t *n,
                   int n_bitlen)
{
    ec_point_51t P8[8];
    ec_point_51t Q8[8];
    ec_point_51t PQ8[8];
    ec_point_51t QnP8[8];
    ec_point_51t nP8[8];
    fp2_51t ixP8[8];
    fp2_51t ixQ8[8];
    fp2_51t ixPQ8[8];
    fp2_51t A248[8];

    // Jobs 0..7 fill the 8x cubical ladder; each adjacent pair in the output
    // corresponds to one Weil ratio numerator/denominator direction.
    for (int i = 0; i < 8; i++) {
        P8[i] = in->point51[dlog_jobs[i].p_idx];
        Q8[i] = in->point51[dlog_jobs[i].q_idx];
        PQ8[i] = in->point51[dlog_jobs[i].pmq_idx];
        ixP8[i] = in->ix51[dlog_jobs[i].p_idx];
        ixQ8[i] = in->ix51[dlog_jobs[i].q_idx];
        ixPQ8[i] = in->ix51[dlog_jobs[i].pmq_idx];
        A248[i] = in->A2451;
    }

    ladder_8x1x1x1w(QnP8, nP8, P8, Q8, PQ8, ixP8, ixQ8, ixPQ8, A248, n, n_bitlen);

    for (int i = 0; i < 4; i++) {
        QnP[i] = QnP8[2 * i];
        nP[i] = nP8[2 * i];
        PnQ[i] = QnP8[2 * i + 1];
        nQ[i] = nP8[2 * i + 1];
    }

    // Jobs 8 and 9 form the fifth ratio and run through the production 2x M0 path.
    cubical_ladder2x_2x4x1x1w(&QnP[4],
                                  &nP[4],
                                  &PnQ[4],
                                  &nQ[4],
                                  &in->point51[dlog_jobs[8].p_idx],
                                  &in->point51[dlog_jobs[8].q_idx],
                                  &in->point51[dlog_jobs[8].pmq_idx],
                                  &in->ix51[dlog_jobs[8].p_idx],
                                  &in->ix51[dlog_jobs[8].q_idx],
                                  &in->ix51[dlog_jobs[8].pmq_idx],
                                  &in->A51,
                                  n,
                                  n_bitlen);
}

static void
run_tate_ladders(ec_point_51t QnP[5],
                 ec_point_51t nP[5],
                 const dlog_pairing_input_t *in,
                 const digit_t *n,
                 int n_bitlen,
                 tate_ladder_layout_t layout)
{
    if (layout == TATE_LADDER_8X) {
        ec_point_51t P8[8];
        ec_point_51t Q8[8];
        ec_point_51t PmQ8[8];
        ec_point_51t QnP8[8];
        ec_point_51t nP8[8];
        fp2_51t ixP8[8];
        fp2_51t ixQ8[8];
        fp2_51t ixPmQ8[8];
        fp2_51t A248[8];

        for (int lane = 0; lane < 8; lane++) {
            const int job = lane < 5 ? lane : 0;

            P8[lane] = in->point51[tate_jobs[job].p_idx];
            Q8[lane] = in->point51[tate_jobs[job].q_idx];
            PmQ8[lane] = in->point51[tate_jobs[job].pmq_idx];
            ixP8[lane] = in->ix51[tate_jobs[job].p_idx];
            ixQ8[lane] = in->ix51[tate_jobs[job].q_idx];
            ixPmQ8[lane] = in->ix51[tate_jobs[job].pmq_idx];
            A248[lane] = in->A2451;
        }

        ladder_8x1x1x1w(QnP8, nP8,
                        P8, Q8, PmQ8,
                        ixP8, ixQ8, ixPmQ8, A248,
                        n, n_bitlen);
        for (int lane = 0; lane < 5; lane++) {
            QnP[lane] = QnP8[lane];
            nP[lane] = nP8[lane];
        }
        return;
    }

    assert(layout == TATE_LADDER_4X2X);
    {
        ec_point_51t P4[4];
        ec_point_51t Q4[4];
        ec_point_51t PmQ4[4];
        fp2_51t ixP4[4];
        fp2_51t ixQ4[4];
        fp2_51t ixPmQ4[4];
        fp2_51t A244[4];
        ec_point_51t unused_QnP;
        ec_point_51t unused_nP;

        for (int lane = 0; lane < 4; lane++) {
            const int job = lane;

            P4[lane] = in->point51[tate_jobs[job].p_idx];
            Q4[lane] = in->point51[tate_jobs[job].q_idx];
            PmQ4[lane] = in->point51[tate_jobs[job].pmq_idx];
            ixP4[lane] = in->ix51[tate_jobs[job].p_idx];
            ixQ4[lane] = in->ix51[tate_jobs[job].q_idx];
            ixPmQ4[lane] = in->ix51[tate_jobs[job].pmq_idx];
            A244[lane] = in->A2451;
        }
        cladder_4x1x2x1w(QnP, nP,
                         P4, Q4, PmQ4,
                         ixP4, ixQ4, ixPmQ4, A244,
                         n, n_bitlen);

        // Only the forward direction is needed from the fastest measured
        // level-I two-direction kernel.
        cubical_ladder2x_2x4x1x1w(&QnP[4],
                                  &nP[4],
                                  &unused_QnP,
                                  &unused_nP,
                                  &in->point51[tate_jobs[4].p_idx],
                                  &in->point51[tate_jobs[4].q_idx],
                                  &in->point51[tate_jobs[4].pmq_idx],
                                  &in->ix51[tate_jobs[4].p_idx],
                                  &in->ix51[tate_jobs[4].q_idx],
                                  &in->ix51[tate_jobs[4].pmq_idx],
                                  &in->A51,
                                  n,
                                  n_bitlen);
    }
}

static void
apply_tate_cofactor(vfp2_t *value, bool five_only)
{
    vfp2_t base;
    vfp2_t square;

    for (int i = 0; i < TATE_TWO_EXPONENT; i++) {
        fp2_sqr_8x1x1w(value, value);
    }
    if (five_only) {
        // The level-I prime contains 3^(POWER_OF_3+2), while the protocol
        // 3-primary subgroup intentionally stops at 3^POWER_OF_3.
        for (int i = 0; i < POWER_OF_3 + 2; i++) {
            base = *value;
            fp2_sqr_8x1x1w(&square, &base);
            fp2_mul_8x1x1w(value, &square, &base);
        }

        // (p + 1) / 5^18 = 2^129 * 3^164.
        fp2_sqr_8x1x1w(value, value);
        return;
    }

    // (p + 1) / (3^162 * 5^18) = 2^128 * 18.
    // The common 2^128 part is above; finish with 18 = 2 * 3^2.
    base = *value;
    fp2_sqr_8x1x1w(&square, &base);
    fp2_mul_8x1x1w(value, &square, &base); // x^3
    base = *value;
    fp2_sqr_8x1x1w(&square, &base);
    fp2_mul_8x1x1w(value, &square, &base); // x^9
    fp2_sqr_8x1x1w(value, value);          // x^18
}

static void
finish_tate_pairings(fp2_51t pairings[5],
                     const ec_point_51t QnP[5],
                     const ec_point_51t nP[5],
                     const dlog_pairing_input_t *in,
                     bool five_only)
{
    fp2_51t numerator[5];
    fp2_51t denominator[5];
    fp2_51t lanes[8];
    vfp2_t packed;

    for (int i = 0; i < 5; i++) {
        fp2_51t monodromy_denominator;
        fp2_51t conjugate_numerator;
        fp2_51t conjugate_denominator;
        fp2_51t negative;

        fp2_51_mul(&monodromy_denominator,
                   &nP[i].X,
                   &in->point51[tate_jobs[i].q_idx].Z);

        conjugate_numerator = QnP[i].Z;
        fp2_51_neg(&negative, &QnP[i].Z);
        memcpy(conjugate_numerator.im, negative.im, sizeof(fp51_t));

        conjugate_denominator = monodromy_denominator;
        fp2_51_neg(&negative, &monodromy_denominator);
        memcpy(conjugate_denominator.im, negative.im, sizeof(fp51_t));

        // For f=N/D, f^(p-1)=conj(N)*D/(conj(D)*N).
        fp2_51_mul(&numerator[i],
                   &conjugate_numerator,
                   &monodromy_denominator);
        fp2_51_mul(&denominator[i],
                   &conjugate_denominator,
                   &QnP[i].Z);
    }

    fp2_51_batched_inv(denominator, 5);
    for (int i = 0; i < 5; i++) {
        fp2_51_mul(&lanes[i], &numerator[i], &denominator[i]);
    }
    for (int i = 5; i < 8; i++) {
        fp2_51_set_one(&lanes[i]);
    }

    pack_fp2_8x51(&packed, lanes);
    apply_tate_cofactor(&packed, five_only);
    unpack_fp2_8x51(lanes, &packed);

    for (int i = 0; i < 5; i++) {
        pairings[i] = lanes[i];
        fp2_51_normalize(&pairings[i]);
    }
}

static void
assemble_pairings(fp2_t w[5],
                  const ec_point_51t QnP51[5],
                  const ec_point_51t nP51[5],
                  const ec_point_51t PnQ51[5],
                  const ec_point_51t nQ51[5],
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

        ec51to64(&QnP, &QnP51[i]);
        ec51to64(&nP, &nP51[i]);
        ec51to64(&PnQ, &PnQ51[i]);
        ec51to64(&nQ, &nQ51[i]);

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
assemble_pairings_51(fp2_51t w[5],
                     const ec_point_51t QnP[5],
                     const ec_point_51t nP[5],
                     const ec_point_51t PnQ[5],
                     const ec_point_51t nQ[5],
                     const dlog_pairing_input_t *in)
{
    fp2_51t num[5];
    fp2_51t den[5];

    for (int i = 0; i < 5; i++) {
        fp2_51t den0;
        fp2_51t den1;

        fp2_51_mul(&den0, &nP[i].X, &in->point51[dlog_pair_q[i]].Z);
        fp2_51_mul(&den1, &nQ[i].X, &in->point51[dlog_pair_p[i]].Z);
        fp2_51_mul(&num[i], &QnP[i].Z, &den1); // N = num0 * den1
        fp2_51_mul(&den[i], &den0, &PnQ[i].Z); // D = den0 * num1
    }

    // One batch inversion completes the five Weil ratios w[i] = N_i / D_i.
    fp2_51_batched_inv(den, 5);
    for (int i = 0; i < 5; i++) {
        fp2_51_mul(&w[i], &num[i], &den[i]);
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
    ec_point_51t QnP[5];
    ec_point_51t nP[5];
    ec_point_51t PnQ[5];
    ec_point_51t nQ[5];

    prepare_pairing_input(&input, PQ, basis, curve);
    run_vector_ladders(QnP, nP, PnQ, nQ, &input, n, n_bitlen);
    assemble_pairings(w, QnP, nP, PnQ, nQ, &input);
}

static void
dlog_pairing_parallel_51(fp2_51t w[5],
                         ec_basis_51t *PQ,
                         ec_basis_51t *basis,
                         ec_point_51t *curve,
                         const digit_t *n,
                         int n_bitlen)
{
    dlog_pairing_input_t input;
    ec_point_51t QnP[5];
    ec_point_51t nP[5];
    ec_point_51t PnQ[5];
    ec_point_51t nQ[5];

    prepare_pairing_input_51(&input, PQ, basis, curve);
    run_vector_ladders(QnP, nP, PnQ, nQ, &input, n, n_bitlen);
    assemble_pairings_51(w, QnP, nP, PnQ, nQ, &input);
}

static void
normalize_jacobian_points_51(jac_point_51t points[2])
{
    fp2_51t inverse_z[2];

    inverse_z[0] = points[0].z;
    inverse_z[1] = points[1].z;
    fp2_51_batched_inv(inverse_z, 2);

    for (int point = 0; point < 2; point++) {
        fp2_51t inverse_z2;
        fp2_51t inverse_z3;

        fp2_51_sqr(&inverse_z2, &inverse_z[point]);
        fp2_51_mul(&inverse_z3, &inverse_z2, &inverse_z[point]);
        fp2_51_mul(&points[point].x, &points[point].x, &inverse_z2);
        fp2_51_mul(&points[point].y, &points[point].y, &inverse_z3);
        fp2_51_set_one(&points[point].z);
    }
}

static bool
recover_tate_coordinates(digit_t *scalarP1,
                         digit_t *scalarQ1,
                         digit_t *scalarP2,
                         digit_t *scalarQ2,
                         const dlog_pairing_input_t *input,
                         const tate_dlog_params_t *params,
                         tate_dlog_profile_t *profile)
{
    static const digit_t one[NWORDS_ORDER] = { 1 };
    digit_t reduced_order[NWORDS_ORDER];
    digit_t anchor_k[4][NWORDS_ORDER] = {{ 0 }};
    digit_t anchor_l[4][NWORDS_ORDER] = {{ 0 }};
    digit_t *p_scalar[2] = { scalarP1, scalarP2 };
    digit_t *q_scalar[2] = { scalarQ1, scalarQ2 };
    ec_point_51t anchor_input_p[4];
    ec_point_51t anchor_input_q[4];
    ec_point_51t anchor_input_pmq[4];
    ec_point_51t anchor_x[4];
    ec_point_51t step_input[4];
    ec_point_51t step_x[4];
    ec_point_51t step_next_x[4];
    fp2_51t A24plus[4];
    fp2_51t C24[4];
    fp2_51t packed_value[4];
    fp8_51 packed_base_x;
    fp8_51 packed_base_y;
    fp8_51 packed_x;
    fp8_51 packed_z;
    fp8_51 packed_next_x;
    fp8_51 packed_next_z;
    fp8_51 packed_A;
    fp8_51 lifted_x;
    fp8_51 lifted_y;
    fp8_51 lifted_z;
    jac_point_51t source_affine[2] = {
        input->source_xy[0],
        input->source_xy[1]
    };
    jac_point_51t anchor[2];
    jac_point_51t step[2];
    jac_point_51t delta[2];
    uint64_t stage_start;

    if (params->recovery_order <= 1) {
        return true;
    }
    if (params->recovery_order != TATE_35_RECOVERY_ORDER) {
        return false;
    }
    if (!divide_order_by_small(reduced_order,
                               params->order,
                               (digit_t)params->recovery_order)) {
        return false;
    }

    stage_start = profile != NULL ? (uint64_t)cpucycles() : 0;
    normalize_jacobian_points_51(source_affine);

    // Compute each reduced-coordinate anchor and its +P neighbour in one
    // four-way xDBLMUL.  The neighbouring x-coordinate fixes the y sign when
    // the two anchors are lifted below.
    memcpy(anchor_k[0], scalarP1, sizeof(anchor_k[0]));
    memcpy(anchor_l[0], scalarQ1, sizeof(anchor_l[0]));
    mp_add(anchor_k[1], anchor_k[0], one, NWORDS_ORDER);
    memcpy(anchor_l[1], scalarQ1, sizeof(anchor_l[1]));
    memcpy(anchor_k[2], scalarP2, sizeof(anchor_k[2]));
    memcpy(anchor_l[2], scalarQ2, sizeof(anchor_l[2]));
    mp_add(anchor_k[3], anchor_k[2], one, NWORDS_ORDER);
    memcpy(anchor_l[3], scalarQ2, sizeof(anchor_l[3]));

    for (int lane = 0; lane < 4; lane++) {
        anchor_input_p[lane] = input->point51[DLOG_POINT_P];
        anchor_input_q[lane] = input->point51[DLOG_POINT_Q];
        anchor_input_pmq[lane] = input->point51[DLOG_POINT_PMQ];
        A24plus[lane] = input->A2451;
        fp2_51_set_one(&C24[lane]);
    }
    if (!xDBLMUL_4x_4x2x1w(anchor_x,
                           anchor_input_p,
                           anchor_k,
                           anchor_input_q,
                           anchor_l,
                           anchor_input_pmq,
                           (unsigned)params->order_bits,
                           A24plus,
                           C24)) {
        return false;
    }

    for (int lane = 0; lane < 4; lane++) {
        packed_value[lane] = source_affine[0].x;
    }
    fp2_pack_4x2x1w_51(&packed_base_x, packed_value);
    for (int lane = 0; lane < 4; lane++) {
        packed_value[lane] = source_affine[0].y;
    }
    fp2_pack_4x2x1w_51(&packed_base_y, packed_value);
    packed_value[0] = anchor_x[0].X;
    packed_value[1] = anchor_x[0].X;
    packed_value[2] = anchor_x[2].X;
    packed_value[3] = anchor_x[2].X;
    fp2_pack_4x2x1w_51(&packed_x, packed_value);
    packed_value[0] = anchor_x[0].Z;
    packed_value[1] = anchor_x[0].Z;
    packed_value[2] = anchor_x[2].Z;
    packed_value[3] = anchor_x[2].Z;
    fp2_pack_4x2x1w_51(&packed_z, packed_value);
    packed_value[0] = anchor_x[1].X;
    packed_value[1] = anchor_x[1].X;
    packed_value[2] = anchor_x[3].X;
    packed_value[3] = anchor_x[3].X;
    fp2_pack_4x2x1w_51(&packed_next_x, packed_value);
    packed_value[0] = anchor_x[1].Z;
    packed_value[1] = anchor_x[1].Z;
    packed_value[2] = anchor_x[3].Z;
    packed_value[3] = anchor_x[3].Z;
    fp2_pack_4x2x1w_51(&packed_next_z, packed_value);
    for (int lane = 0; lane < 4; lane++) {
        packed_value[lane] = input->A51;
    }
    fp2_pack_4x2x1w_51(&packed_A, packed_value);
    lift_point_from_y_and_next_4x2x1w(&lifted_x,
                                      &lifted_y,
                                      &lifted_z,
                                      &packed_base_x,
                                      &packed_base_y,
                                      &packed_x,
                                      &packed_z,
                                      &packed_next_x,
                                      &packed_next_z,
                                      &packed_A);
    fp2_unpack_4x2x1w_51(packed_value, &lifted_x);
    anchor[0].x = packed_value[0];
    anchor[1].x = packed_value[2];
    fp2_unpack_4x2x1w_51(packed_value, &lifted_y);
    anchor[0].y = packed_value[0];
    anchor[1].y = packed_value[2];
    fp2_unpack_4x2x1w_51(packed_value, &lifted_z);
    anchor[0].z = packed_value[0];
    anchor[1].z = packed_value[2];
    if (profile != NULL) {
        profile->recovery_anchor = (uint64_t)cpucycles() - stage_start;
        stage_start = (uint64_t)cpucycles();
    }

    // Compute [m]P and [m]Q, where m=n/recovery_order, together with their
    // successors.  The vector lift preserves their signs relative to the
    // full source basis, so table indices map directly back to scalars.
    step_input[0] = input->point51[DLOG_POINT_P];
    step_input[1] = input->point51[DLOG_POINT_Q];
    step_input[2] = step_input[0];
    step_input[3] = step_input[1];
    xMULv3_4x2x1x1w(&step_x[0],
                     &step_x[1],
                     &step_x[2],
                     &step_x[3],
                     &step_next_x[0],
                     &step_next_x[1],
                     &step_next_x[2],
                     &step_next_x[3],
                     &step_input[0],
                     &step_input[1],
                     &step_input[2],
                     &step_input[3],
                     reduced_order,
                     reduced_order,
                     (unsigned)params->order_bits,
                     &input->A2451,
                     &input->A2451,
                     &C24[0],
                     &C24[0]);

    packed_value[0] = source_affine[0].x;
    packed_value[1] = source_affine[1].x;
    packed_value[2] = source_affine[0].x;
    packed_value[3] = source_affine[1].x;
    fp2_pack_4x2x1w_51(&packed_base_x, packed_value);
    packed_value[0] = source_affine[0].y;
    packed_value[1] = source_affine[1].y;
    packed_value[2] = source_affine[0].y;
    packed_value[3] = source_affine[1].y;
    fp2_pack_4x2x1w_51(&packed_base_y, packed_value);
    for (int lane = 0; lane < 4; lane++) {
        packed_value[lane] = step_x[lane].X;
    }
    fp2_pack_4x2x1w_51(&packed_x, packed_value);
    for (int lane = 0; lane < 4; lane++) {
        packed_value[lane] = step_x[lane].Z;
    }
    fp2_pack_4x2x1w_51(&packed_z, packed_value);
    for (int lane = 0; lane < 4; lane++) {
        packed_value[lane] = step_next_x[lane].X;
    }
    fp2_pack_4x2x1w_51(&packed_next_x, packed_value);
    for (int lane = 0; lane < 4; lane++) {
        packed_value[lane] = step_next_x[lane].Z;
    }
    fp2_pack_4x2x1w_51(&packed_next_z, packed_value);
    lift_point_from_y_and_next_4x2x1w(&lifted_x,
                                      &lifted_y,
                                      &lifted_z,
                                      &packed_base_x,
                                      &packed_base_y,
                                      &packed_x,
                                      &packed_z,
                                      &packed_next_x,
                                      &packed_next_z,
                                      &packed_A);
    fp2_unpack_4x2x1w_51(packed_value, &lifted_x);
    step[0].x = packed_value[0];
    step[1].x = packed_value[1];
    fp2_unpack_4x2x1w_51(packed_value, &lifted_y);
    step[0].y = packed_value[0];
    step[1].y = packed_value[1];
    fp2_unpack_4x2x1w_51(packed_value, &lifted_z);
    step[0].z = packed_value[0];
    step[1].z = packed_value[1];
    if (profile != NULL) {
        profile->recovery_steps = (uint64_t)cpucycles() - stage_start;
        stage_start = (uint64_t)cpucycles();
    }

    {
        jac_point_51t positive_target[2] = {
            input->target_xy[0],
            input->target_xy[1]
        };
        jac_point_51t negative_target[2];
        bool orientation_found = false;

        jac_neg_51(&negative_target[0], &positive_target[0]);
        jac_neg_51(&negative_target[1], &positive_target[1]);
        for (int sign = 0; sign < 2 && !orientation_found; sign++) {
            bool valid = true;

            for (int target = 0; target < 2; target++) {
                const jac_point_51t *oriented_target =
                    sign == 0 ? &positive_target[target] : &negative_target[target];
                jac_point_51t negative_anchor;
                jac_point_51t multiple;

                jac_neg_51(&negative_anchor, &anchor[target]);
                ADD_51(&delta[target], oriented_target, &negative_anchor, &input->A51);
                jac_point_51t triple;

                DBL_51(&multiple, &delta[target], &input->A51);
                ADD_51(&triple, &multiple, &delta[target], &input->A51);
                DBL_51(&multiple, &triple, &input->A51);
                ADD_51(&multiple, &multiple, &triple, &input->A51);
                valid &= fp2_51_is_zero(&multiple.x) &&
                         fp2_51_is_zero(&multiple.z);
            }
            orientation_found = valid;
        }
        if (!orientation_found) {
            return false;
        }
    }

    {
        dlog_pairing_input_t recovery_input;
        jac_point_51t temp;
        ec_point_51t recovery_QnP[5];
        ec_point_51t recovery_nP[5];
        ec_point_51t recovery_PnQ[5];
        ec_point_51t recovery_nQ[5];
        fp2_51t recovery_pairings[5];
        fp2_51t recovery_targets[4];
        digit_t correction_p[2][NWORDS_ORDER] = {{ 0 }};
        digit_t correction_q[2][NWORDS_ORDER] = {{ 0 }};
        digit_t *corrections[4] = {
            correction_q[0],
            correction_p[0],
            correction_q[1],
            correction_p[1]
        };
        digit_t small_order[NWORDS_ORDER] = { 0 };
        const int small_order_bits = TATE_35_RECOVERY_BITS;

        recovery_input.A51 = input->A51;
        recovery_input.A2451 = input->A2451;
        jac_to_xz_51(&recovery_input.point51[DLOG_POINT_P], &step[0]);
        jac_to_xz_51(&recovery_input.point51[DLOG_POINT_Q], &step[1]);
        jac_to_xz_51(&recovery_input.point51[DLOG_POINT_P1], &delta[0]);
        jac_to_xz_51(&recovery_input.point51[DLOG_POINT_P2], &delta[1]);

        jac_neg_51(&temp, &step[1]);
        ADD_51(&temp, &temp, &step[0], &input->A51);
        jac_to_xz_51(&recovery_input.point51[DLOG_POINT_PMQ], &temp);
        jac_neg_51(&temp, &delta[0]);
        ADD_51(&temp, &temp, &step[0], &input->A51);
        jac_to_xz_51(&recovery_input.point51[DLOG_POINT_PMP1], &temp);
        jac_neg_51(&temp, &step[1]);
        ADD_51(&temp, &temp, &delta[0], &input->A51);
        jac_to_xz_51(&recovery_input.point51[DLOG_POINT_P1MQ], &temp);
        jac_neg_51(&temp, &delta[1]);
        ADD_51(&temp, &temp, &step[0], &input->A51);
        jac_to_xz_51(&recovery_input.point51[DLOG_POINT_PMP2], &temp);
        jac_neg_51(&temp, &step[1]);
        ADD_51(&temp, &temp, &delta[1], &input->A51);
        jac_to_xz_51(&recovery_input.point51[DLOG_POINT_P2MQ], &temp);

        normalize_points_i_51(recovery_input.point51,
                              recovery_input.ix51,
                              DLOG_POINT_COUNT);
        small_order[0] = (digit_t)params->recovery_order;
        run_vector_ladders(recovery_QnP,
                           recovery_nP,
                           recovery_PnQ,
                           recovery_nQ,
                           &recovery_input,
                           small_order,
                           small_order_bits);
        assemble_pairings_51(recovery_pairings,
                             recovery_QnP,
                             recovery_nP,
                             recovery_PnQ,
                             recovery_nQ,
                             &recovery_input);
        recovery_targets[0] = recovery_pairings[1];
        recovery_targets[1] = recovery_pairings[2];
        recovery_targets[2] = recovery_pairings[3];
        recovery_targets[3] = recovery_pairings[4];
        {
            fp8_51 packed_targets;
            fp8_51 packed_generator;
            fp8_51 power;
            uint8_t logarithm[4] = { 0 };
            unsigned found = 0;

            fp2_pack_4x2x1w_51(&packed_targets, recovery_targets);
            fp2_broadcast_4x2x1w_51(&packed_generator,
                                    &recovery_pairings[0]);
            fp2_set_one_4x2x1w(&power);
            for (int value = 0; value < params->recovery_order; value++) {
                fp8_51 reduced_power = power;
                fp8_51 reduced_target = packed_targets;
                __mmask8 equal = 0xff;

                fp8_cond_sub_p(&reduced_power, &reduced_power);
                fp8_cond_sub_p(&reduced_target, &reduced_target);
                for (int limb = 0; limb < FP51_LIMBS; limb++) {
                    equal &= _mm512_cmpeq_epi64_mask(reduced_power.limb[limb],
                                                     reduced_target.limb[limb]);
                }
                {
                    const unsigned match =
                        dlog_fp2_lane_mask_from_eq(equal) & ~found;

                    for (int lane = 0; lane < 4; lane++) {
                        logarithm[lane] =
                            dlog_select_u8(logarithm[lane],
                                           (uint8_t)value,
                                           (match >> lane) & 1u);
                    }
                    found |= match;
                }
                if (value + 1 < params->recovery_order) {
                    fp2_mul_4x2x1w(&power, &power, &packed_generator);
                }
            }
            if ((found & DLOG_FP2_LOGICAL_ALL) != DLOG_FP2_LOGICAL_ALL) {
                return false;
            }
            for (int lane = 0; lane < 4; lane++) {
                corrections[lane][0] = logarithm[lane];
            }
        }

        for (int target = 0; target < 2; target++) {
            digit_t multiple[NWORDS_ORDER] = { 0 };
            digit_t selected[NWORDS_ORDER] = { 0 };

            for (int value = 0; value < params->recovery_order; value++) {
                if ((digit_t)value == correction_p[target][0]) {
                    memcpy(selected, multiple, sizeof(selected));
                }
                mp_add(multiple, multiple, reduced_order, NWORDS_ORDER);
            }
            mp_add(p_scalar[target], p_scalar[target], selected, NWORDS_ORDER);

            memset(multiple, 0, sizeof(multiple));
            memset(selected, 0, sizeof(selected));
            for (int value = 0; value < params->recovery_order; value++) {
                if ((digit_t)value == correction_q[target][0]) {
                    memcpy(selected, multiple, sizeof(selected));
                }
                mp_add(multiple, multiple, reduced_order, NWORDS_ORDER);
            }
            mp_add(q_scalar[target], q_scalar[target], selected, NWORDS_ORDER);
        }
    }
    if (profile != NULL) {
        profile->recovery_solve = (uint64_t)cpucycles() - stage_start;
    }
    return true;
}

static bool
dlog_tate_51(digit_t *scalarP1,
             digit_t *scalarQ1,
             digit_t *scalarP2,
             digit_t *scalarQ2,
             ec_basis_51t *PQ,
             ec_basis_51t *basis,
             ec_point_51t *curve,
             tate_ladder_layout_t layout,
             tate_dlog_profile_t *profile,
             const tate_dlog_params_t *params)
{
    dlog_pairing_input_t input;
    ec_point_51t QnP[5];
    ec_point_51t nP[5];
    fp2_51t pairings[5];
    fp2_51t targets[4];
    digit_t *scalars[4] = { scalarQ1, scalarP1, scalarQ2, scalarP2 };
    uint64_t start;
    bool ok;

    if (layout != TATE_LADDER_8X && layout != TATE_LADDER_4X2X) {
        return false;
    }
    if (profile != NULL) {
        memset(profile, 0, sizeof(*profile));
    }

    start = (uint64_t)cpucycles();
    prepare_pairing_input_51(&input, PQ, basis, curve);
    if (profile != NULL) {
        profile->prepare = (uint64_t)cpucycles() - start;
    }

    start = (uint64_t)cpucycles();
    run_tate_ladders(QnP, nP, &input,
                     params->order, params->order_bits, layout);
    if (profile != NULL) {
        profile->ladder = (uint64_t)cpucycles() - start;
    }

    start = (uint64_t)cpucycles();
    finish_tate_pairings(pairings, QnP, nP, &input,
                         params->five_only);
    if (profile != NULL) {
        profile->final_exponent = (uint64_t)cpucycles() - start;
    }

    start = (uint64_t)cpucycles();
    targets[0] = pairings[1];
    targets[1] = pairings[2];
    targets[2] = pairings[3];
    targets[3] = pairings[4];
    if (params->five_only) {
        ok = fp2_dlog_5e_4x51(scalars,
                               targets,
                               &pairings[0],
                               params->five_exponent);
    } else {
        ok = fp2_dlog_tate_35_4x51(scalars,
                                    targets,
                                    &pairings[0]);
    }
    if (profile != NULL) {
        profile->field_dlog = (uint64_t)cpucycles() - start;
    }
    if (!ok) {
        return false;
    }

    start = (uint64_t)cpucycles();
    ok = recover_tate_coordinates(scalarP1,
                                  scalarQ1,
                                  scalarP2,
                                  scalarQ2,
                                  &input,
                                  params,
                                  profile);
    if (profile != NULL) {
        profile->recovery = (uint64_t)cpucycles() - start;
    }
    return ok;
}

bool
ec_dlog_tate_5_51(digit_t *scalarP1,
                  digit_t *scalarQ1,
                  digit_t *scalarP2,
                  digit_t *scalarQ2,
                  ec_basis_51t *PQ,
                  ec_basis_51t *basis,
                  ec_point_51t *curve,
                  tate_ladder_layout_t layout,
                  tate_dlog_profile_t *profile)
{
    const tate_dlog_params_t params = {
        FIVEpF,
        FIVEpF_bitlen,
        TATE_5_EXPONENT,
        true,
        1
    };

    return dlog_tate_51(scalarP1, scalarQ1, scalarP2, scalarQ2,
                        PQ, basis, curve, layout, profile, &params);
}

bool
ec_dlog_tate_35_51(digit_t *scalarP1,
                   digit_t *scalarQ1,
                   digit_t *scalarP2,
                   digit_t *scalarQ2,
                   ec_basis_51t *PQ,
                   ec_basis_51t *basis,
                   ec_point_51t *curve,
                   tate_ladder_layout_t layout,
                   tate_dlog_profile_t *profile)
{
    const tate_dlog_params_t params = {
        THREE_FIVE_pF,
        THREE_FIVE_bitlen,
        0,
        false,
        TATE_35_RECOVERY_ORDER
    };

    return dlog_tate_51(scalarP1, scalarQ1, scalarP2, scalarQ2,
                        PQ, basis, curve, layout, profile, &params);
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
ec_dlog_weil_5_pairing_parallel_51(digit_t *scalarP1,
                                   digit_t *scalarQ1,
                                   digit_t *scalarP2,
                                   digit_t *scalarQ2,
                                   ec_basis_51t *PQ5,
                                   ec_basis_51t *basis,
                                   ec_point_51t *curve)
{
    fp2_51t w[5];
    fp2_51t targets[4];
    digit_t *scalars[4] = { scalarQ1, scalarP1, scalarQ2, scalarP2 };
    bool ok;

    dlog_pairing_parallel_51(w, PQ5, basis, curve, FIVEpF, FIVEpF_bitlen);
    targets[0] = w[1];
    targets[1] = w[2];
    targets[2] = w[3];
    targets[3] = w[4];
    ok = fp2_dlog_5e_4x51(scalars, targets, &w[0], POWER_OF_5);
    assert(ok);
    (void)ok;
}

void
ec_dlog_weil_35_pairing_parallel_51(digit_t *scalarP1,
                                    digit_t *scalarQ1,
                                    digit_t *scalarP2,
                                    digit_t *scalarQ2,
                                    ec_basis_51t *PQ35,
                                    ec_basis_51t *basis,
                                    ec_point_51t *curve)
{
    fp2_51t w[5];
    fp2_51t targets[4];
    digit_t *scalars[4] = { scalarQ1, scalarP1, scalarQ2, scalarP2 };
    bool ok;

    dlog_pairing_parallel_51(w, PQ35, basis, curve, THREE_FIVE_pF, THREE_FIVE_bitlen);
    targets[0] = w[1];
    targets[1] = w[2];
    targets[2] = w[3];
    targets[3] = w[4];
    ok = fp2_dlog_35_4x51(scalars, targets, &w[0]);
    assert(ok);
    (void)ok;
}
