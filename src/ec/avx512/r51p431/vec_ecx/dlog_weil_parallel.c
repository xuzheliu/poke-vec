#include "curve.h"
#include "curve_extras.h"
#include "fpx.h"

#include <assert.h>
#include <bench.h>
#include <biextension.h>
#include <ec_params.h>
#include <stdbool.h>
#include <string.h>

void recover_y(fp2_t *y, fp2_t const *Px, ec_curve_t const *curve);

// Point arrays [0..8]: P,Q,P1,P2,P-Q,P-P1,P1-Q,P-P2,P2-Q.

static bool
mp_div_small(digit_t quotient[NWORDS_ORDER],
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

/*
 * fp2 dlog uses the existing fp8_t / fp2_*_4x2x1w layout.
 *
 *   physical lane:  7    6    5    4    3    2    1    0
 *   value:         im0  re0  im1  re1  im2  re2  im3  re3
 *   logical fp2:    f0        f1        f2        f3
 *
 * A logical lane mask is expanded to both physical lanes before blends.
 */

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
dlog_mask4(const uint8_t digit[4], unsigned value)
{
    unsigned mask = 0;

    for (int i = 0; i < 4; i++) {
        unsigned equal = (unsigned)digit[i] ^ value;
        equal |= 0u - equal;
        mask |= (1u ^ (equal >> 31)) << i;
    }

    return mask;
}

static void
fp2_conj_4x(fp8_t *r, const fp8_t *a)
{
    fp8_t zero;
    fp8_t neg;

    memset(&zero, 0, sizeof(zero));
    mp_subadd8x1w(&neg, &zero, a, P51_X2); // neg [4p], consumed by the next dlog multiplication

    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = VMBLEND(MASK_HI, a->limb[i], neg.limb[i]); // r = re - im*i
    }
}

unsigned
fp2_is_one_mask_4x_packed(const fp8_t *a)
{
    fp8_t reduced = *a;
    fp8_t one;
    __mmask8 eq = 0xff;

    fp_condsub_8x1w(&reduced, &reduced, P51);
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        one.limb[limb] = VSET(0, R51[limb], 0, R51[limb], 0, R51[limb], 0, R51[limb]);
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        eq &= VCMPEQM(reduced.limb[i], one.limb[i]); // both re and im lanes must match
    }

    const unsigned pairs = eq & (eq >> 1);
    return ((pairs >> 6) & 1u) | ((pairs >> 3) & 2u) | (pairs & 4u) | ((pairs << 3) & 8u);
}

// INPUT  a : 4x2x1w fp2 lanes, each physical field lane in [0, 2p).
// OUTPUT logical lane bit set iff the fp2 lane equals Montgomery one modulo p.
unsigned
fp2_is_one_mask_4x_packed_2p(const fp8_t *a)
{
    __mmask8 eq_one = 0xff, eq_one_p = 0xff;

    for (int i = 0; i < FP51_LIMBS; i++) {
        __m512i one;
        __m512i one_p;

        one = _SET(0, R51[i], 0, R51[i], 0, R51[i], 0, R51[i]);
        one_p = _SET(P51[i],
                     R_PLUS_P51[i],
                     P51[i],
                     R_PLUS_P51[i],
                     P51[i],
                     R_PLUS_P51[i],
                     P51[i],
                     R_PLUS_P51[i]);
        eq_one &= VCMPEQM(a->limb[i], one);     // a == 1
        eq_one_p &= VCMPEQM(a->limb[i], one_p); // a == 1+p
    }

    const unsigned eq = eq_one | eq_one_p;
    const unsigned pairs = eq & (eq >> 1);
    return ((pairs >> 6) & 1u) | ((pairs >> 3) & 2u) | (pairs & 4u) | ((pairs << 3) & 8u);
}

static void
fp2_pow3_4x(fp8_t *r, const fp8_t *a)
{
    fp8_t t1;

    fp2_sqr_4x2x1w(&t1, a);         // t1 = a^2 [2p]
    fp2_mul_4x2x1w(r, &t1, a);      // r  = a^3 [2p]
}

static void
fp2_pow5_4x(fp8_t *r, const fp8_t *a)
{
    fp8_t t1;

    fp2_sqr_4x2x1w(&t1, a);           // t1 = a^2 [2p]
    fp2_sqr_4x2x1w(&t1, &t1);         // t1 = a^4 [2p]
    fp2_mul_4x2x1w(r, &t1, a);        // r  = a^5 [2p]
}

// INPUT  base   : 4x2x1w fp2 lanes in the current dlog stack frame.
// INPUT  digit  : four secret digits, each in [0, radix).
// OUTPUT factor : base^digit in each logical fp2 lane.
// OUTPUT next   : base^radix in each logical fp2 lane.
static void
fp2_digitpow_4x(fp8_t *factor,
                fp8_t *next,
                const fp8_t *base,
                const uint8_t digit[4],
                int radix)
{
    fp8_t t1, t2, t3, t4;
    __mmask8 masks[4];

    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        factor->limb[limb] = VSET(0, R51[limb], 0, R51[limb], 0, R51[limb], 0, R51[limb]);
    }
    fp2_sqr_4x2x1w(&t1, base); // base^2

    // Each secret digit selects one power; both physical lanes use the same bit.
    for (int value = 1; value < radix; value++) {
        const unsigned select = dlog_mask4(digit, (unsigned)value);
        masks[value - 1] = ((select & 1u) * 0xc0u) | ((select & 2u) * 0x18u) |
                           ((select & 4u) * 3u) | (((select >> 3) & 1u) * 3u);
    }
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        factor->limb[limb] = VMBLEND(masks[0], factor->limb[limb], base->limb[limb]);
        factor->limb[limb] = VMBLEND(masks[1], factor->limb[limb], t1.limb[limb]);
    }
    if (radix == 3) {
        fp2_mul_4x2x1w(next, &t1, base); // base^3
        return;
    }

    fp2_mul_4x2x1w(&t2, &t1, base); // base^3
    fp2_sqr_4x2x1w(&t3, &t1);      // base^4
    fp2_mul_4x2x1w(&t4, &t3, base); // base^5
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        factor->limb[limb] = VMBLEND(masks[2], factor->limb[limb], t2.limb[limb]);
        factor->limb[limb] = VMBLEND(masks[3], factor->limb[limb], t3.limb[limb]);
    }
    *next = t4;
}

static bool
fp2_dlog_rec4x(uint8_t digits[][4],
               long offset,
               long len,
               fp8_t *pows_f,
               fp8_t *pows_g,
               long stacklen,
               int radix)
{
    if (len == 0) {
        return true;
    } else if (len == 1) {
        fp8_t cur = pows_f[stacklen - 1]; // cur = f * g^(-digit), advanced below
        unsigned found = fp2_is_one_mask_4x_packed_2p(&cur);
        uint8_t digit[4] = { 0 };

        for (int i = 1; i < radix; i++) {
            unsigned mask;

            fp2_mul_4x2x1w(&cur, &cur, &pows_g[stacklen - 1]); // cur = f * g^(-i) [2p]
            mask = fp2_is_one_mask_4x_packed_2p(&cur) & ~found;
            for (int lane = 0; lane < 4; lane++) {
                const uint8_t select = (uint8_t)(0u - ((mask >> lane) & 1u));
                digit[lane] = (uint8_t)((digit[lane] & (uint8_t)~select) | ((uint8_t)i & select));
            }
            found |= mask;
        }

        for (int j = 0; j < stacklen - 1; j++) {
            fp8_t factor;
            fp8_t next_g;

            fp2_digitpow_4x(&factor, &next_g, &pows_g[j], digit, radix);
            fp2_mul_4x2x1w(&pows_f[j], &pows_f[j], &factor);   // pows_f[j] *= pows_g[j]^digit [2p]
            pows_g[j] = next_g;                                  // pows_g[j] ^= radix
        }

        for (int lane = 0; lane < 4; lane++) {
            digits[offset][lane] = digit[lane];
        }

        return (found & 0x0f) == 0x0f;
    } else {
        long right = len / 2;
        long left = len - right;
        bool ok;

        pows_f[stacklen] = pows_f[stacklen - 1];
        pows_g[stacklen] = pows_g[stacklen - 1];
        for (int i = 0; i < left; i++) {
            if (radix == 3) {
                fp2_pow3_4x(&pows_f[stacklen], &pows_f[stacklen]);
                fp2_pow3_4x(&pows_g[stacklen], &pows_g[stacklen]);
            } else {
                fp2_pow5_4x(&pows_f[stacklen], &pows_f[stacklen]);
                fp2_pow5_4x(&pows_g[stacklen], &pows_g[stacklen]);
            }
        }

        ok = fp2_dlog_rec4x(digits, offset, right, pows_f, pows_g, stacklen + 1, radix);
        ok &= fp2_dlog_rec4x(digits, offset + right, left, pows_f, pows_g, stacklen, radix);
        return ok;
    }
}

static bool
fp2_dlog_digits4x(uint8_t digits[][4], const fp8_t *f, const fp8_t *g, int e, int radix)
{
    fp8_t pows_f[16];
    fp8_t pows_g[16];

    memset(digits, 0, (size_t)e * 4 * sizeof(uint8_t));
    pows_f[0] = *f;
    fp2_conj_4x(&pows_g[0], g); // pows_g[0] = g^-1 for root-of-unity dlogs

    return fp2_dlog_rec4x(digits, 0, e, pows_f, pows_g, 1, radix);
}

static void
mp4_add(__m512i r[NWORDS_ORDER], const __m512i a[NWORDS_ORDER], const __m512i b[NWORDS_ORDER])
{
    const __m512i one = VSET1(1);
    __m512i carry = VZERO;

    for (int i = 0; i < NWORDS_ORDER; i++) {
        __m512i sum_ab = VADD(a[i], b[i]);
        __mmask8 carry_ab = VCMPLTUM(sum_ab, a[i]);
        __m512i sum = VADD(sum_ab, carry);
        __mmask8 carry_c = VCMPLTUM(sum, sum_ab);
        __mmask8 carry_mask = (carry_ab | carry_c) & 0x0f;

        r[i] = sum; // lanes 0..3 are four reconstructed scalar accumulators
        carry = VZMOV(carry_mask, one);
    }
}

static void
mp4_digit(__m512i term[NWORDS_ORDER],
          const digit_t multiples[5][NWORDS_ORDER],
          const uint8_t digit[4],
          int radix)
{
    for (int i = 0; i < NWORDS_ORDER; i++) {
        term[i] = VZERO;
        for (int d = 0; d < radix; d++) {
            const __m512i candidate = VSET(0,
                                           0,
                                           0,
                                           0,
                                           multiples[d][i],
                                           multiples[d][i],
                                           multiples[d][i],
                                           multiples[d][i]);
            const __mmask8 mask = (__mmask8)(dlog_mask4(digit, (unsigned)d) & 0x0f);

            term[i] = VMBLEND(mask, term[i], candidate);
        }
    }
}

static void
mp4_add_digits(__m512i acc[NWORDS_ORDER],
               uint8_t digits[][4],
               int len,
               int radix,
               const digit_t start_weight[NWORDS_ORDER])
{
    digit_t weight[NWORDS_ORDER];

    memcpy(weight, start_weight, NWORDS_ORDER * sizeof(digit_t));
    for (int i = 0; i < len; i++) {
        digit_t multiples[5][NWORDS_ORDER];
        __m512i term[NWORDS_ORDER];

        {
            memset(multiples, 0, 5 * NWORDS_ORDER * sizeof(digit_t));
            for (int multiple = 1; multiple < radix; multiple++) {
                mp_add(multiples[multiple], multiples[multiple - 1], weight, NWORDS_ORDER);
            }
        }
        mp4_digit(term, multiples, digits[i], radix);
        mp4_add(acc, acc, term);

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
mp4_base3pow(__m512i acc[NWORDS_ORDER],
             fp8_t *pow_out,
             const fp8_t *base_g,
             uint8_t base3_digits[][4],
             int exponent_3)
{
    static const digit_t one[NWORDS_ORDER] = { 1 };
    digit_t weight[NWORDS_ORDER];
    fp8_t base;

    memcpy(weight, one, NWORDS_ORDER * sizeof(digit_t));
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        pow_out->limb[limb] = VSET(0, R51[limb], 0, R51[limb], 0, R51[limb], 0, R51[limb]);
    }
    base = *base_g;

    for (int i = 0; i < exponent_3; i++) {
        digit_t multiples[5][NWORDS_ORDER];
        __m512i term[NWORDS_ORDER];
        fp8_t factor;

        {
            memset(multiples, 0, 5 * NWORDS_ORDER * sizeof(digit_t));
            for (int multiple = 1; multiple < 3; multiple++) {
                mp_add(multiples[multiple], multiples[multiple - 1], weight, NWORDS_ORDER);
            }
        }
        mp4_digit(term, multiples, base3_digits[i], 3);
        mp4_add(acc, acc, term);

        {
            fp8_t pow;

            for (int limb = 0; limb < FP51_LIMBS; limb++) {
                factor.limb[limb] = VSET(0, R51[limb], 0, R51[limb], 0, R51[limb], 0, R51[limb]);
            }
            pow = base;           // pow = base^1

            for (int digit_index = 1; digit_index < 3; digit_index++) {
                fp8_t next;
                unsigned mask = dlog_mask4(base3_digits[i], (unsigned)digit_index);

                {
                    // Expand each logical bit to its two physical Fp2 lanes.
                    const unsigned select = mask;
                    const __mmask8 lanes = ((select & 1u) * 0xc0u) | ((select & 2u) * 0x18u) |
                                           ((select & 4u) * 3u) | (((select >> 3) & 1u) * 3u);
                    for (int limb = 0; limb < FP51_LIMBS; limb++) {
                        factor.limb[limb] = VMBLEND(lanes, factor.limb[limb], pow.limb[limb]);
                    }
                }
                if (digit_index + 1 < 3) {
                    fp2_mul_4x2x1w(&next, &pow, &base); // next = base^(digit_index+1) [2p]
                    pow = next;
                }
            }
        }
        fp2_mul_4x2x1w(pow_out, pow_out, &factor);                     // pow_out *= factor [2p]

        if (i + 1 < exponent_3) {
            mp_mul3(weight, weight, NWORDS_ORDER);
            fp2_pow3_4x(&base, &base); // base = g^(3^(i+1))
        }
    }
}

static inline __attribute__((always_inline)) bool
fp2_dlog35e_4x(digit_t *scal[4],
               const fp2_vec_t f[4],
               const fp2_vec_t *g,
               int exponent_3,
               int exponent_5,
               const digit_t *order_3)
{
    fp8_t f4;
    fp8_t g4;
    fp8_t f3;
    fp8_t g3;
    fp8_t f5;
    fp8_t g5;
    fp8_t g_to_a3;
    fp8_t g_to_minus_a3;
    uint8_t base3_digits[POWER_OF_3][4];
    uint8_t base5_digits[POWER_OF_5][4];
    __m512i acc[NWORDS_ORDER];
    bool ok3;
    bool ok5;

    assert(exponent_3 <= POWER_OF_3);
    assert(exponent_5 <= POWER_OF_5);
    // Lanes 7..0 = im0,re0,im1,re1,im2,re2,im3,re3.
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        f4.limb[limb] = VSET(f[0].im[limb], f[0].re[limb], f[1].im[limb], f[1].re[limb],
                                      f[2].im[limb], f[2].re[limb], f[3].im[limb], f[3].re[limb]);
    }
    // Broadcast one Fp2 value as four im|re pairs.
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        g4.limb[limb] = VSET(g->im[limb], g->re[limb], g->im[limb], g->re[limb],
                                      g->im[limb], g->re[limb], g->im[limb], g->re[limb]);
    }

    f3 = f4;
    g3 = g4;
    for (int i = 0; i < exponent_5; i++) {
        fp2_pow5_4x(&f3, &f3);
        fp2_pow5_4x(&g3, &g3);
    }

    g5 = g4;
    for (int i = 0; i < exponent_3; i++) {
        fp2_pow3_4x(&g5, &g5);
    }

    ok3 = fp2_dlog_digits4x(base3_digits, &f3, &g3, exponent_3, 3);
    for (int word = 0; word < NWORDS_ORDER; word++) {
        acc[word] = VZERO;
    }
    mp4_base3pow(acc,
                                                &g_to_a3,
                                                &g4,
                                                base3_digits,
                                                exponent_3);
    fp2_conj_4x(&g_to_minus_a3, &g_to_a3);
    fp2_mul_4x2x1w(&f5, &f4, &g_to_minus_a3);

    ok5 = fp2_dlog_digits4x(base5_digits, &f5, &g5, exponent_5, 5);
    mp4_add_digits(acc, base5_digits, exponent_5, 5, order_3);
    for (int word = 0; word < NWORDS_ORDER; word++) {
        digit_t lane[8];
        VSTOREU((__m512i *)lane, acc[word]);
        for (int j = 0; j < 4; j++) {
            scal[j][word] = lane[j];
        }
    }
    return ok3 & ok5;
}

static bool
fp2_dlog35_tate(digit_t *scal[4],
                const fp2_vec_t f[4],
                const fp2_vec_t *g)
{
    digit_t reduced_order_3[NWORDS_ORDER];

    if (!mp_div_small(reduced_order_3,
                               THREEpF,
                               9)) {
        return false;
    }
    return fp2_dlog35e_4x(scal,
                             f,
                             g,
                             POWER_OF_3 - 2,
                             POWER_OF_5,
                             reduced_order_3);
}

bool
fp2_dlog_5e_4x51(digit_t *scal[4], const fp2_vec_t f[4], const fp2_vec_t *g, int e)
{
    fp8_t f4;
    fp8_t g4;
    uint8_t digits[POWER_OF_5][4];
    bool ok;

    assert(e <= POWER_OF_5);
    // Lanes 7..0 = im0,re0,im1,re1,im2,re2,im3,re3.
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        f4.limb[limb] = VSET(f[0].im[limb], f[0].re[limb], f[1].im[limb], f[1].re[limb],
                                      f[2].im[limb], f[2].re[limb], f[3].im[limb], f[3].re[limb]);
    }
    // Broadcast one Fp2 value as four im|re pairs.
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        g4.limb[limb] = VSET(g->im[limb], g->re[limb], g->im[limb], g->re[limb],
                                      g->im[limb], g->re[limb], g->im[limb], g->re[limb]);
    }

    ok = fp2_dlog_digits4x(digits, &f4, &g4, e, 5); // digits[lane] in base 5
    {
        static const digit_t one[NWORDS_ORDER] = { 1 };
        __m512i acc[NWORDS_ORDER];
        for (int word = 0; word < NWORDS_ORDER; word++) {
            acc[word] = VZERO;
        }
        mp4_add_digits(acc, digits, e, 5, one);
        for (int word = 0; word < NWORDS_ORDER; word++) {
            digit_t lane[8];
            VSTOREU((__m512i *)lane, acc[word]);
            for (int j = 0; j < 4; j++) {
                scal[j][word] = lane[j];
            }
        }
    }
    return ok;
}

bool
fp2_dlog_5e_4x(digit_t *scal[4], const fp2_t f[4], const fp2_t *g, int e)
{
    fp2_vec_t f51[4];
    fp2_vec_t g51;

    for (int i = 0; i < 4; i++) {
        fp2_64to51(&f51[i], &f[i]);
    }
    fp2_64to51(&g51, g);
    return fp2_dlog_5e_4x51(scal, f51, &g51, e);
}

bool
fp2_dlog_35_4x51(digit_t *scal[4], const fp2_vec_t f[4], const fp2_vec_t *g)
{
    return fp2_dlog35e_4x(scal,
                             f,
                             g,
                             POWER_OF_3,
                             POWER_OF_5,
                             THREEpF);
}

bool
fp2_dlog_35_4x(digit_t *scal[4], const fp2_t f[4], const fp2_t *g)
{
    fp2_vec_t f51[4];
    fp2_vec_t g51;

    for (int i = 0; i < 4; i++) {
        fp2_64to51(&f51[i], &f[i]);
    }
    fp2_64to51(&g51, g);
    return fp2_dlog_35_4x51(scal, f51, &g51);
}

static void
points_normalize(ec_point_t **points, fp2_t *ix, int len)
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
basis_lift(jac_point_t *P,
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
points_normalize51(ec_point_51t *points, fp2_vec_t *ix, int len)
{
    fp2_t t[2 * len], x, z, inverse_x;

    // Keep the whole normalization in the scalar ASM domain.
    for (int i = 0; i < len; i++) {
        fp2_51to64(&t[2 * i], &points[i].X);
        fp2_51to64(&t[2 * i + 1], &points[i].Z);
    }
    fp2_batched_inv(t, 2 * len);
    for (int i = 0; i < len; i++) {
        fp2_51to64(&x, &points[i].X);
        fp2_51to64(&z, &points[i].Z);
        fp2_mul(&inverse_x, &z, &t[2 * i]);
        fp2_mul(&x, &x, &t[2 * i + 1]);
        fp2_64to51(&ix[i], &inverse_x);
        fp2_64to51(&points[i].X, &x);
        memcpy(points[i].Z.re, ONE_51, sizeof(points[i].Z.re));
        memset(points[i].Z.im, 0, sizeof(points[i].Z.im));
    }
}

static void
fp2_recover_y(fp2_t *y, const fp2_t *x, const fp2_t *A)
{
    fp2_t t0;

    fp2_sqr(&t0, x);
    fp2_mul(y, &t0, A);
    fp2_add(y, y, x);
    fp2_mul(&t0, &t0, x);
    fp2_add(y, y, &t0);
    fp2_sqrt(y);
}

static void
jac_to_ec51(ec_point_51t *P, const jac_point_t *xyP)
{
    fp2_t z;

    fp2_sqr(&z, &xyP->z);
    fp2_64to51(&P->X, &xyP->x);
    fp2_64to51(&P->Z, &z);
}

static void
jac_lift51(jac_point_t *Q,
           const jac_point_t *P,
           const ec_point_51t *PmQ,
           const fp2_t *A)
{
    fp2_t v1, v2, v3, v4, dx, dz;

    fp2_51to64(&dx, &PmQ->X);
    fp2_51to64(&dz, &PmQ->Z);

    fp2_mul(&v1, &P->x, &Q->z);
    fp2_add(&v2, &Q->x, &v1);
    fp2_sub(&v3, &Q->x, &v1);
    fp2_sqr(&v3, &v3);
    fp2_mul(&v3, &v3, &dx);
    fp2_add(&v1, A, A);
    fp2_mul(&v1, &v1, &Q->z);
    fp2_add(&v2, &v2, &v1);
    fp2_mul(&v4, &P->x, &Q->x);
    fp2_add(&v4, &v4, &Q->z);
    fp2_mul(&v2, &v2, &v4);
    fp2_mul(&v1, &v1, &Q->z);
    fp2_sub(&v2, &v2, &v1);
    fp2_mul(&v2, &v2, &dz);
    fp2_sub(&Q->y, &v3, &v2);
    fp2_add(&v1, &P->y, &P->y);
    fp2_mul(&v1, &v1, &Q->z);
    fp2_mul(&v1, &v1, &dz);
    fp2_mul(&Q->x, &Q->x, &v1);
    fp2_mul(&Q->z, &Q->z, &v1);

    fp2_sqr(&v1, &Q->z);
    fp2_mul(&Q->y, &Q->y, &v1);
    fp2_mul(&Q->x, &Q->x, &Q->z);
}

static void
basis_lift51(jac_point_t *P,
             jac_point_t *Q,
             jac_point_t *P1,
             jac_point_t *P2,
             ec_basis_51t *PQ,
             ec_basis_51t *basis,
             const ec_point_51t *curve,
             fp2_vec_t *A,
             fp2_vec_t *A24)
{
    fp2_t inverses[4], twoC, a, a24;

    fp2_51to64(&inverses[0], &PQ->P.Z);
    fp2_51to64(&inverses[1], &basis->P.Z);
    fp2_51to64(&inverses[2], &curve->Z);
    fp2_51to64(&a, &curve->X);
    fp2_add(&twoC, &inverses[2], &inverses[2]);
    fp2_add(&a24, &a, &twoC);
    fp2_add(&inverses[3], &twoC, &twoC);
    fp2_batched_inv(inverses, 4);

    fp2_51to64(&P->x, &PQ->P.X);
    fp2_51to64(&P1->x, &basis->P.X);
    fp2_mul(&P->x, &P->x, &inverses[0]);
    fp2_mul(&P1->x, &P1->x, &inverses[1]);
    fp2_mul(&a, &a, &inverses[2]);
    fp2_mul(&a24, &a24, &inverses[3]);
    fp2_64to51(A, &a);
    fp2_64to51(A24, &a24);
    fp2_64to51(&PQ->P.X, &P->x);
    fp2_64to51(&basis->P.X, &P1->x);
    memcpy(PQ->P.Z.re, ONE_51, sizeof(PQ->P.Z.re));
    memset(PQ->P.Z.im, 0, sizeof(PQ->P.Z.im));
    memcpy(basis->P.Z.re, ONE_51, sizeof(basis->P.Z.re));
    memset(basis->P.Z.im, 0, sizeof(basis->P.Z.im));

    fp2_51to64(&Q->x, &PQ->Q.X);
    fp2_51to64(&Q->z, &PQ->Q.Z);
    fp2_set_one(&P->z);
    fp2_recover_y(&P->y, &P->x, &a);
    jac_lift51(Q, P, &PQ->PmQ, &a);
    fp2_51to64(&P2->x, &basis->Q.X);
    fp2_51to64(&P2->z, &basis->Q.Z);
    fp2_set_one(&P1->z);
    fp2_recover_y(&P1->y, &P1->x, &a);
    jac_lift51(P2, P1, &basis->PmQ, &a);
}

static void
pairing_prepare51(ec_point_51t point51[9],
                  fp2_vec_t ix51[9],
                  fp2_vec_t *A51,
                  fp2_vec_t *A2451,
                  jac_point_t source_xy[2],
                  jac_point_t target_xy[2],
                  ec_basis_51t *PQ,
                  ec_basis_51t *basis,
                  ec_point_51t *curve)
{
    jac_point_t temp;
    ec_curve_t curve64 = {0};

    basis_lift51(&source_xy[0],
                      &source_xy[1],
                      &target_xy[0],
                      &target_xy[1],
                      PQ,
                      basis,
                      curve,
                      A51,
                      A2451);

    fp2_51to64(&curve64.A, A51);
    fp2_set_one(&curve64.C);

    // Build the nine x-only points consumed by the pairing ladders:
    // P,Q,P1,P2, P-Q, P-P1, P1-Q, P-P2, P2-Q.
    jac_neg(&temp, &target_xy[0]);
    ADD(&temp, &temp, &source_xy[0], &curve64);
    jac_to_ec51(&point51[5], &temp);
    jac_neg(&temp, &target_xy[1]);
    ADD(&temp, &temp, &source_xy[0], &curve64);
    jac_to_ec51(&point51[7], &temp);
    jac_neg(&temp, &source_xy[1]);
    ADD(&temp, &temp, &target_xy[0], &curve64);
    jac_to_ec51(&point51[6], &temp);
    jac_neg(&temp, &source_xy[1]);
    ADD(&temp, &temp, &target_xy[1], &curve64);
    jac_to_ec51(&point51[8], &temp);

    point51[0] = PQ->P;
    point51[1] = PQ->Q;
    point51[2] = basis->P;
    point51[3] = basis->Q;
    point51[4] = PQ->PmQ;

    // Normalize all x-only inputs and store ix = Z/X for cubical_ladder*_m0.
    points_normalize51(point51, ix51, 9);
}

static void
pairing_prepare(ec_point_t *points[9],
                ec_point_t differences[4],
                ec_point_51t point51[9],
                fp2_vec_t ix51[9],
                fp2_vec_t *A51,
                fp2_vec_t *A2451,
                ec_basis_t *PQ,
                ec_basis_t *basis,
                ec_curve_t *curve)
{
    fp2_t ix[9];
    fp2_t A;
    ec_point_t AC;
    ec_point_t A24;
    jac_point_t xyP;
    jac_point_t xyQ;
    jac_point_t xyP1;
    jac_point_t xyP2;
    jac_point_t temp;

    fp2_copy(&A, &curve->A);
    if (!fp2_is_one(&curve->C)) {
        fp2_t C_inv = curve->C;
        fp2_inv(&C_inv);
        fp2_mul(&A, &A, &C_inv);
    }
    fp2_64to51(A51, &A);

    fp2_copy(&AC.x, &curve->A);
    fp2_copy(&AC.z, &curve->C);
    A24_from_AC(&A24, &AC);
    fp2_64to51(A2451, &A24.x);

    basis_lift(&xyP, &xyQ, &xyP1, &xyP2, PQ, basis, curve);

    // Build the nine x-only points consumed by the pairing ladders:
    // P,Q,P1,P2, P-Q, P-P1, P1-Q, P-P2, P2-Q.
    jac_neg(&temp, &xyP1);
    ADD(&temp, &temp, &xyP, curve);
    jac_to_xz(&differences[0], &temp);
    jac_neg(&temp, &xyP2);
    ADD(&temp, &temp, &xyP, curve);
    jac_to_xz(&differences[2], &temp);
    jac_neg(&temp, &xyQ);
    ADD(&temp, &temp, &xyP1, curve);
    jac_to_xz(&differences[1], &temp);
    jac_neg(&temp, &xyQ);
    ADD(&temp, &temp, &xyP2, curve);
    jac_to_xz(&differences[3], &temp);

    points[0] = &PQ->P;
    points[1] = &PQ->Q;
    points[2] = &basis->P;
    points[3] = &basis->Q;
    points[4] = &PQ->PmQ;
    points[5] = &differences[0];
    points[6] = &differences[1];
    points[7] = &differences[2];
    points[8] = &differences[3];

    points_normalize(points, ix, 9);

    // Convert normalized scalar RADIX-64 points and ix values to RADIX-51.
    for (int i = 0; i < 9; i++) {
        ec64to51(&point51[i], points[i]);
        fp2_64to51(&ix51[i], &ix[i]);
    }
}

static void
weil_ladders(ec_point_51t QnP[5],
             ec_point_51t nP[5],
             ec_point_51t PnQ[5],
             ec_point_51t nQ[5],
             const ec_point_51t point51[9],
             const fp2_vec_t ix51[9],
             const fp2_vec_t *A51,
             const fp2_vec_t *A2451,
             const digit_t *n,
             int n_bitlen)
{
    // (P,Q), (Q,P), (P,P1), (P1,P), (P1,Q), (Q,P1), (P,P2), (P2,P).
    ec_point_51t P8[8] = {
        point51[0], point51[1], point51[0], point51[2],
        point51[2], point51[1], point51[0], point51[3]
    };
    ec_point_51t Q8[8] = {
        point51[1], point51[0], point51[2], point51[0],
        point51[1], point51[2], point51[3], point51[0]
    };
    ec_point_51t PQ8[8] = {
        point51[4], point51[4], point51[5], point51[5],
        point51[6], point51[6], point51[7], point51[7]
    };
    ec_point_51t QnP8[8];
    ec_point_51t nP8[8];
    fp2_vec_t ixP8[8] = {
        ix51[0], ix51[1], ix51[0], ix51[2],
        ix51[2], ix51[1], ix51[0], ix51[3]
    };
    fp2_vec_t ixQ8[8] = {
        ix51[1], ix51[0], ix51[2], ix51[0],
        ix51[1], ix51[2], ix51[3], ix51[0]
    };
    fp2_vec_t ixPQ8[8] = {
        ix51[4], ix51[4], ix51[5], ix51[5],
        ix51[6], ix51[6], ix51[7], ix51[7]
    };
    fp2_vec_t A248[8];

    for (int i = 0; i < 8; i++) {
        A248[i] = *A2451;
    }

    ladder_8x1x1x1w(QnP8, nP8, P8, Q8, PQ8, ixP8, ixQ8, ixPQ8, A248, n, n_bitlen);

    for (int i = 0; i < 4; i++) {
        QnP[i] = QnP8[2 * i];
        nP[i] = nP8[2 * i];
        PnQ[i] = QnP8[2 * i + 1];
        nQ[i] = nP8[2 * i + 1];
    }

    // The fifth ratio uses the two-direction cubical ladder.
    cubical_ladder2x4x1x1w(&QnP[4],
                                  &nP[4],
                                  &PnQ[4],
                                  &nQ[4],
                                  &point51[3],
                                  &point51[1],
                                  &point51[8],
                                  &ix51[3],
                                  &ix51[1],
                                  &ix51[8],
                                  A51,
                                  n,
                                  n_bitlen);
}

static void
tate_ladders(ec_point_51t QnP[5],
             ec_point_51t nP[5],
             const ec_point_51t point51[9],
             const fp2_vec_t ix51[9],
             const fp2_vec_t *A51,
             const fp2_vec_t *A2451,
             const digit_t *n,
             int n_bitlen,
             tate_ladder_layout_t layout)
{
    if (layout == TATE_LADDER_8X) {
        // (P,Q), (P,P1), (P1,Q), (P,P2), (P2,Q); repeat (P,Q) in lanes 5..7.
        ec_point_51t P8[8] = {
            point51[0], point51[0], point51[2], point51[0],
            point51[3], point51[0], point51[0], point51[0]
        };
        ec_point_51t Q8[8] = {
            point51[1], point51[2], point51[1], point51[3],
            point51[1], point51[1], point51[1], point51[1]
        };
        ec_point_51t PmQ8[8] = {
            point51[4], point51[5], point51[6], point51[7],
            point51[8], point51[4], point51[4], point51[4]
        };
        ec_point_51t QnP8[8];
        ec_point_51t nP8[8];
        fp2_vec_t ixP8[8] = {
            ix51[0], ix51[0], ix51[2], ix51[0],
            ix51[3], ix51[0], ix51[0], ix51[0]
        };
        fp2_vec_t ixQ8[8] = {
            ix51[1], ix51[2], ix51[1], ix51[3],
            ix51[1], ix51[1], ix51[1], ix51[1]
        };
        fp2_vec_t ixPmQ8[8] = {
            ix51[4], ix51[5], ix51[6], ix51[7],
            ix51[8], ix51[4], ix51[4], ix51[4]
        };
        fp2_vec_t A248[8];

        for (int lane = 0; lane < 8; lane++) {
            A248[lane] = *A2451;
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
        // (P,Q), (P,P1), (P1,Q), (P,P2).
        ec_point_51t P4[4] = { point51[0], point51[0], point51[2], point51[0] };
        ec_point_51t Q4[4] = { point51[1], point51[2], point51[1], point51[3] };
        ec_point_51t PmQ4[4] = { point51[4], point51[5], point51[6], point51[7] };
        fp2_vec_t ixP4[4] = { ix51[0], ix51[0], ix51[2], ix51[0] };
        fp2_vec_t ixQ4[4] = { ix51[1], ix51[2], ix51[1], ix51[3] };
        fp2_vec_t ixPmQ4[4] = { ix51[4], ix51[5], ix51[6], ix51[7] };
        fp2_vec_t A244[4];
        ec_point_51t unused_QnP;
        ec_point_51t unused_nP;

        for (int lane = 0; lane < 4; lane++) {
            A244[lane] = *A2451;
        }
        cladder_4x1x2x1w(QnP, nP,
                         P4, Q4, PmQ4,
                         ixP4, ixQ4, ixPmQ4, A244,
                         n, n_bitlen);

        // Only the forward direction is needed from the fastest measured
        // level-I two-direction kernel.
        cubical_ladder2x4x1x1w(&QnP[4],
                                  &nP[4],
                                  &unused_QnP,
                                  &unused_nP,
                                  &point51[3],
                                  &point51[1],
                                  &point51[8],
                                  &ix51[3],
                                  &ix51[1],
                                  &ix51[8],
                                  A51,
                                  n,
                                  n_bitlen);
    }
}

static void
tate_cofactor(vfp2_t *value, bool five_only)
{
    vfp2_t base;
    vfp2_t square;

    for (int i = 0; i < 128; i++) {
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
tate_finish(fp2_vec_t pairings[5],
            const ec_point_51t QnP[5],
            const ec_point_51t nP[5],
            const ec_point_51t point51[9],
            bool five_only)
{
    fp2_t numerator[5], denominator[5], n, d, x, z, cn, cd;
    fp2_vec_t lanes[8];
    vfp2_t packed;

    // Denominator coordinates for (P,Q), (P,P1), (P1,Q), (P,P2), (P2,Q).
    const fp2_vec_t *const ZQ[5] = { &point51[1].Z, &point51[2].Z, &point51[1].Z, &point51[3].Z, &point51[1].Z };

    for (int i = 0; i < 5; i++) {
        fp2_51to64(&x, &nP[i].X);
        fp2_51to64(&z, ZQ[i]);
        fp2_mul(&d, &x, &z);
        fp2_51to64(&n, &QnP[i].Z);
        cn = n;
        cd = d;
        fp_neg(&cn.im, &cn.im);
        fp_neg(&cd.im, &cd.im);
        // For f=N/D, f^(p-1)=conj(N)*D/(conj(D)*N).
        fp2_mul(&numerator[i], &cn, &d);
        fp2_mul(&denominator[i], &cd, &n);
    }
    fp2_batched_inv(denominator, 5);
    for (int i = 0; i < 5; i++) {
        fp2_mul(&numerator[i], &numerator[i], &denominator[i]);
        fp2_64to51(&lanes[i], &numerator[i]);
    }
    for (int i = 5; i < 8; i++) {
        memcpy(lanes[i].re, ONE_51, sizeof(lanes[i].re));
        memset(lanes[i].im, 0, sizeof(lanes[i].im));
    }

    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        packed.re.limb[limb] = VSET(
            (long long)(lanes[7].re[limb] & FP51_MASK),
            (long long)(lanes[6].re[limb] & FP51_MASK),
            (long long)(lanes[5].re[limb] & FP51_MASK),
            (long long)(lanes[4].re[limb] & FP51_MASK),
            (long long)(lanes[3].re[limb] & FP51_MASK),
            (long long)(lanes[2].re[limb] & FP51_MASK),
            (long long)(lanes[1].re[limb] & FP51_MASK),
            (long long)(lanes[0].re[limb] & FP51_MASK));
        packed.im.limb[limb] = VSET(
            (long long)(lanes[7].im[limb] & FP51_MASK),
            (long long)(lanes[6].im[limb] & FP51_MASK),
            (long long)(lanes[5].im[limb] & FP51_MASK),
            (long long)(lanes[4].im[limb] & FP51_MASK),
            (long long)(lanes[3].im[limb] & FP51_MASK),
            (long long)(lanes[2].im[limb] & FP51_MASK),
            (long long)(lanes[1].im[limb] & FP51_MASK),
            (long long)(lanes[0].im[limb] & FP51_MASK));
    }
    tate_cofactor(&packed, five_only);
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        uint64_t words[8];
        _mm512_storeu_si512((void *)words, packed.re.limb[limb]);
        for (int lane = 0; lane < 5; lane++) {
            pairings[lane].re[limb] = words[lane];
        }
        _mm512_storeu_si512((void *)words, packed.im.limb[limb]);
        for (int lane = 0; lane < 5; lane++) {
            pairings[lane].im[limb] = words[lane];
        }
    }

    for (int i = 0; i < 5; i++) {
        fp2_vec_normalize(&pairings[i]);
    }
}

static void
weil_finish(fp2_t w[5],
            const ec_point_51t QnP51[5],
            const ec_point_51t nP51[5],
            const ec_point_51t PnQ51[5],
            const ec_point_51t nQ51[5],
            ec_point_t *const points[9])
{
    fp2_t num[5];
    fp2_t den[5];

    // Denominator coordinates for (P,Q), (P,P1), (P1,Q), (P,P2), (P2,Q).
    const fp2_t *const ZP[5] = { &points[0]->z, &points[0]->z, &points[2]->z, &points[0]->z, &points[3]->z };
    const fp2_t *const ZQ[5] = { &points[1]->z, &points[2]->z, &points[1]->z, &points[3]->z, &points[1]->z };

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

        fp2_mul(&den0, &nP.x, ZQ[i]);
        fp2_mul(&den1, &nQ.x, ZP[i]);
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
weil_finish51(fp2_vec_t w[5],
              const ec_point_51t QnP[5],
              const ec_point_51t nP[5],
              const ec_point_51t PnQ[5],
              const ec_point_51t nQ[5],
              const ec_point_51t point51[9])
{
    fp2_t num[5], den[5], x, z, den0, den1;

    // Denominator coordinates for (P,Q), (P,P1), (P1,Q), (P,P2), (P2,Q).
    const fp2_vec_t *const ZP[5] = { &point51[0].Z, &point51[0].Z, &point51[2].Z, &point51[0].Z, &point51[3].Z };
    const fp2_vec_t *const ZQ[5] = { &point51[1].Z, &point51[2].Z, &point51[1].Z, &point51[3].Z, &point51[1].Z };

    for (int i = 0; i < 5; i++) {
        fp2_51to64(&x, &nP[i].X);
        fp2_51to64(&z, ZQ[i]);
        fp2_mul(&den0, &x, &z);
        fp2_51to64(&x, &nQ[i].X);
        fp2_51to64(&z, ZP[i]);
        fp2_mul(&den1, &x, &z);
        fp2_51to64(&z, &QnP[i].Z);
        fp2_mul(&num[i], &z, &den1);
        fp2_51to64(&z, &PnQ[i].Z);
        fp2_mul(&den[i], &den0, &z);
    }
    fp2_batched_inv(den, 5);
    for (int i = 0; i < 5; i++) {
        fp2_mul(&num[i], &num[i], &den[i]);
        fp2_64to51(&w[i], &num[i]);
    }
}

static void
weil_pairings(fp2_t w[5],
              ec_basis_t *PQ,
              ec_basis_t *basis,
              ec_curve_t *curve,
              const digit_t *n,
              int n_bitlen)
{
    ec_point_t differences[4], *points[9];
    ec_point_51t point51[9];
    fp2_vec_t ix51[9], A51, A2451;
    ec_point_51t QnP[5];
    ec_point_51t nP[5];
    ec_point_51t PnQ[5];
    ec_point_51t nQ[5];

    pairing_prepare(points, differences, point51, ix51, &A51, &A2451, PQ, basis, curve);
    weil_ladders(QnP, nP, PnQ, nQ, point51, ix51, &A51, &A2451, n, n_bitlen);
    weil_finish(w, QnP, nP, PnQ, nQ, points);
}

static void
weil_pairings51(fp2_vec_t w[5],
                ec_basis_51t *PQ,
                ec_basis_51t *basis,
                ec_point_51t *curve,
                const digit_t *n,
                int n_bitlen)
{
    ec_point_51t point51[9];
    fp2_vec_t ix51[9], A51, A2451;
    jac_point_t source_xy[2], target_xy[2];
    ec_point_51t QnP[5];
    ec_point_51t nP[5];
    ec_point_51t PnQ[5];
    ec_point_51t nQ[5];

    pairing_prepare51(point51, ix51, &A51, &A2451, source_xy, target_xy, PQ, basis, curve);
    weil_ladders(QnP, nP, PnQ, nQ, point51, ix51, &A51, &A2451, n, n_bitlen);
    weil_finish51(w, QnP, nP, PnQ, nQ, point51);
}

static void
jac_normalize(jac_point_t points[2])
{
    fp2_t inverse_z[2];

    inverse_z[0] = points[0].z;
    inverse_z[1] = points[1].z;
    fp2_batched_inv(inverse_z, 2);

    for (int point = 0; point < 2; point++) {
        fp2_t inverse_z2;
        fp2_t inverse_z3;

        fp2_sqr(&inverse_z2, &inverse_z[point]);
        fp2_mul(&inverse_z3, &inverse_z2, &inverse_z[point]);
        fp2_mul(&points[point].x, &points[point].x, &inverse_z2);
        fp2_mul(&points[point].y, &points[point].y, &inverse_z3);
        fp2_set_one(&points[point].z);
    }
}

static bool
tate_recover(digit_t *scalarP1,
             digit_t *scalarQ1,
             digit_t *scalarP2,
             digit_t *scalarQ2,
             const ec_point_51t point51[9],
             const fp2_vec_t *A51,
             const fp2_vec_t *A2451,
             const jac_point_t source_xy[2],
             const jac_point_t target_xy[2],
             bool five_only,
             tate_dlog_profile_t *profile)
{
    const digit_t *order = five_only ? FIVEpF : THREE_FIVE_pF;
    const int order_bits = five_only ? FIVEpF_bitlen : THREE_FIVE_bitlen;
    const int recovery_order = five_only ? 1 : 9;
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
    fp2_vec_t A24plus[4];
    fp2_vec_t C24[4];
    fp2_vec_t packed_value[4];
    fp8_t packed_base_x;
    fp8_t packed_base_y;
    fp8_t packed_x;
    fp8_t packed_z;
    fp8_t packed_next_x;
    fp8_t packed_next_z;
    fp8_t packed_A;
    fp8_t lifted_x;
    fp8_t lifted_y;
    fp8_t lifted_z;
    jac_point_t source_affine[2] = {
        source_xy[0],
        source_xy[1]
    };
    jac_point_t anchor[2];
    jac_point_t step[2];
    jac_point_t delta[2];
    uint64_t stage_start;
    ec_curve_t curve64 = {0};

    fp2_51to64(&curve64.A, A51);
    fp2_set_one(&curve64.C);

    if (recovery_order <= 1) {
        return true;
    }
    if (!mp_div_small(reduced_order,
                               order,
                               (digit_t)recovery_order)) {
        return false;
    }

    stage_start = profile != NULL ? (uint64_t)cpucycles() : 0;
    jac_normalize(source_affine);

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
        anchor_input_p[lane] = point51[0];
        anchor_input_q[lane] = point51[1];
        anchor_input_pmq[lane] = point51[4];
        A24plus[lane] = (*A2451);
        memcpy(C24[lane].re, ONE_51, sizeof(C24[lane].re));
        memset(C24[lane].im, 0, sizeof(C24[lane].im));
    }
    if (!xDBLMUL_4x1x2x1w(anchor_x,
                           anchor_input_p,
                           anchor_k,
                           anchor_input_q,
                           anchor_l,
                           anchor_input_pmq,
                           (unsigned)order_bits,
                           A24plus,
                           C24)) {
        return false;
    }

    for (int lane = 0; lane < 4; lane++) {
        fp2_64to51(&packed_value[lane], &source_affine[0].x);
    }
    // Lanes 7..0 = im0,re0,im1,re1,im2,re2,im3,re3.
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        packed_base_x.limb[limb] = VSET(packed_value[0].im[limb], packed_value[0].re[limb], packed_value[1].im[limb], packed_value[1].re[limb],
                                      packed_value[2].im[limb], packed_value[2].re[limb], packed_value[3].im[limb], packed_value[3].re[limb]);
    }
    for (int lane = 0; lane < 4; lane++) {
        fp2_64to51(&packed_value[lane], &source_affine[0].y);
    }
    // Lanes 7..0 = im0,re0,im1,re1,im2,re2,im3,re3.
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        packed_base_y.limb[limb] = VSET(packed_value[0].im[limb], packed_value[0].re[limb], packed_value[1].im[limb], packed_value[1].re[limb],
                                      packed_value[2].im[limb], packed_value[2].re[limb], packed_value[3].im[limb], packed_value[3].re[limb]);
    }
    packed_value[0] = anchor_x[0].X;
    packed_value[1] = anchor_x[0].X;
    packed_value[2] = anchor_x[2].X;
    packed_value[3] = anchor_x[2].X;
    // Lanes 7..0 = im0,re0,im1,re1,im2,re2,im3,re3.
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        packed_x.limb[limb] = VSET(packed_value[0].im[limb], packed_value[0].re[limb], packed_value[1].im[limb], packed_value[1].re[limb],
                                      packed_value[2].im[limb], packed_value[2].re[limb], packed_value[3].im[limb], packed_value[3].re[limb]);
    }
    packed_value[0] = anchor_x[0].Z;
    packed_value[1] = anchor_x[0].Z;
    packed_value[2] = anchor_x[2].Z;
    packed_value[3] = anchor_x[2].Z;
    // Lanes 7..0 = im0,re0,im1,re1,im2,re2,im3,re3.
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        packed_z.limb[limb] = VSET(packed_value[0].im[limb], packed_value[0].re[limb], packed_value[1].im[limb], packed_value[1].re[limb],
                                      packed_value[2].im[limb], packed_value[2].re[limb], packed_value[3].im[limb], packed_value[3].re[limb]);
    }
    packed_value[0] = anchor_x[1].X;
    packed_value[1] = anchor_x[1].X;
    packed_value[2] = anchor_x[3].X;
    packed_value[3] = anchor_x[3].X;
    // Lanes 7..0 = im0,re0,im1,re1,im2,re2,im3,re3.
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        packed_next_x.limb[limb] = VSET(packed_value[0].im[limb], packed_value[0].re[limb], packed_value[1].im[limb], packed_value[1].re[limb],
                                      packed_value[2].im[limb], packed_value[2].re[limb], packed_value[3].im[limb], packed_value[3].re[limb]);
    }
    packed_value[0] = anchor_x[1].Z;
    packed_value[1] = anchor_x[1].Z;
    packed_value[2] = anchor_x[3].Z;
    packed_value[3] = anchor_x[3].Z;
    // Lanes 7..0 = im0,re0,im1,re1,im2,re2,im3,re3.
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        packed_next_z.limb[limb] = VSET(packed_value[0].im[limb], packed_value[0].re[limb], packed_value[1].im[limb], packed_value[1].re[limb],
                                      packed_value[2].im[limb], packed_value[2].re[limb], packed_value[3].im[limb], packed_value[3].re[limb]);
    }
    for (int lane = 0; lane < 4; lane++) {
        packed_value[lane] = (*A51);
    }
    // Lanes 7..0 = im0,re0,im1,re1,im2,re2,im3,re3.
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        packed_A.limb[limb] = VSET(packed_value[0].im[limb], packed_value[0].re[limb], packed_value[1].im[limb], packed_value[1].re[limb],
                                      packed_value[2].im[limb], packed_value[2].re[limb], packed_value[3].im[limb], packed_value[3].re[limb]);
    }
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
    for (int lane = 0; lane < 4; lane++) {
        get_channel_8x1w(packed_value[lane].re, &lifted_x, 6 - 2 * lane);
        get_channel_8x1w(packed_value[lane].im, &lifted_x, 7 - 2 * lane);
    }
    fp2_51to64(&anchor[0].x, &packed_value[0]);
    fp2_51to64(&anchor[1].x, &packed_value[2]);
    for (int lane = 0; lane < 4; lane++) {
        get_channel_8x1w(packed_value[lane].re, &lifted_y, 6 - 2 * lane);
        get_channel_8x1w(packed_value[lane].im, &lifted_y, 7 - 2 * lane);
    }
    fp2_51to64(&anchor[0].y, &packed_value[0]);
    fp2_51to64(&anchor[1].y, &packed_value[2]);
    for (int lane = 0; lane < 4; lane++) {
        get_channel_8x1w(packed_value[lane].re, &lifted_z, 6 - 2 * lane);
        get_channel_8x1w(packed_value[lane].im, &lifted_z, 7 - 2 * lane);
    }
    fp2_51to64(&anchor[0].z, &packed_value[0]);
    fp2_51to64(&anchor[1].z, &packed_value[2]);
    if (profile != NULL) {
        profile->recovery_anchor = (uint64_t)cpucycles() - stage_start;
        stage_start = (uint64_t)cpucycles();
    }

    // Compute [m]P and [m]Q, where m=n/recovery_order, together with their
    // successors.  The vector lift preserves their signs relative to the
    // full source basis, so table indices map directly back to scalars.
    step_input[0] = point51[0];
    step_input[1] = point51[1];
    step_input[2] = step_input[0];
    step_input[3] = step_input[1];
    xMULv3_4x1x2x1w(&step_x[0],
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
                     (unsigned)order_bits,
                     A2451,
                     A2451,
                     &C24[0],
                     &C24[0]);

    fp2_64to51(&packed_value[0], &source_affine[0].x);
    fp2_64to51(&packed_value[1], &source_affine[1].x);
    fp2_64to51(&packed_value[2], &source_affine[0].x);
    fp2_64to51(&packed_value[3], &source_affine[1].x);
    // Lanes 7..0 = im0,re0,im1,re1,im2,re2,im3,re3.
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        packed_base_x.limb[limb] = VSET(packed_value[0].im[limb], packed_value[0].re[limb], packed_value[1].im[limb], packed_value[1].re[limb],
                                      packed_value[2].im[limb], packed_value[2].re[limb], packed_value[3].im[limb], packed_value[3].re[limb]);
    }
    fp2_64to51(&packed_value[0], &source_affine[0].y);
    fp2_64to51(&packed_value[1], &source_affine[1].y);
    fp2_64to51(&packed_value[2], &source_affine[0].y);
    fp2_64to51(&packed_value[3], &source_affine[1].y);
    // Lanes 7..0 = im0,re0,im1,re1,im2,re2,im3,re3.
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        packed_base_y.limb[limb] = VSET(packed_value[0].im[limb], packed_value[0].re[limb], packed_value[1].im[limb], packed_value[1].re[limb],
                                      packed_value[2].im[limb], packed_value[2].re[limb], packed_value[3].im[limb], packed_value[3].re[limb]);
    }
    for (int lane = 0; lane < 4; lane++) {
        packed_value[lane] = step_x[lane].X;
    }
    // Lanes 7..0 = im0,re0,im1,re1,im2,re2,im3,re3.
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        packed_x.limb[limb] = VSET(packed_value[0].im[limb], packed_value[0].re[limb], packed_value[1].im[limb], packed_value[1].re[limb],
                                      packed_value[2].im[limb], packed_value[2].re[limb], packed_value[3].im[limb], packed_value[3].re[limb]);
    }
    for (int lane = 0; lane < 4; lane++) {
        packed_value[lane] = step_x[lane].Z;
    }
    // Lanes 7..0 = im0,re0,im1,re1,im2,re2,im3,re3.
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        packed_z.limb[limb] = VSET(packed_value[0].im[limb], packed_value[0].re[limb], packed_value[1].im[limb], packed_value[1].re[limb],
                                      packed_value[2].im[limb], packed_value[2].re[limb], packed_value[3].im[limb], packed_value[3].re[limb]);
    }
    for (int lane = 0; lane < 4; lane++) {
        packed_value[lane] = step_next_x[lane].X;
    }
    // Lanes 7..0 = im0,re0,im1,re1,im2,re2,im3,re3.
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        packed_next_x.limb[limb] = VSET(packed_value[0].im[limb], packed_value[0].re[limb], packed_value[1].im[limb], packed_value[1].re[limb],
                                      packed_value[2].im[limb], packed_value[2].re[limb], packed_value[3].im[limb], packed_value[3].re[limb]);
    }
    for (int lane = 0; lane < 4; lane++) {
        packed_value[lane] = step_next_x[lane].Z;
    }
    // Lanes 7..0 = im0,re0,im1,re1,im2,re2,im3,re3.
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        packed_next_z.limb[limb] = VSET(packed_value[0].im[limb], packed_value[0].re[limb], packed_value[1].im[limb], packed_value[1].re[limb],
                                      packed_value[2].im[limb], packed_value[2].re[limb], packed_value[3].im[limb], packed_value[3].re[limb]);
    }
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
    for (int lane = 0; lane < 4; lane++) {
        get_channel_8x1w(packed_value[lane].re, &lifted_x, 6 - 2 * lane);
        get_channel_8x1w(packed_value[lane].im, &lifted_x, 7 - 2 * lane);
    }
    fp2_51to64(&step[0].x, &packed_value[0]);
    fp2_51to64(&step[1].x, &packed_value[1]);
    for (int lane = 0; lane < 4; lane++) {
        get_channel_8x1w(packed_value[lane].re, &lifted_y, 6 - 2 * lane);
        get_channel_8x1w(packed_value[lane].im, &lifted_y, 7 - 2 * lane);
    }
    fp2_51to64(&step[0].y, &packed_value[0]);
    fp2_51to64(&step[1].y, &packed_value[1]);
    for (int lane = 0; lane < 4; lane++) {
        get_channel_8x1w(packed_value[lane].re, &lifted_z, 6 - 2 * lane);
        get_channel_8x1w(packed_value[lane].im, &lifted_z, 7 - 2 * lane);
    }
    fp2_51to64(&step[0].z, &packed_value[0]);
    fp2_51to64(&step[1].z, &packed_value[1]);
    if (profile != NULL) {
        profile->recovery_steps = (uint64_t)cpucycles() - stage_start;
        stage_start = (uint64_t)cpucycles();
    }

    {
        jac_point_t positive_target[2] = {
            target_xy[0],
            target_xy[1]
        };
        jac_point_t negative_target[2];
        bool orientation_found = false;

        jac_neg(&negative_target[0], &positive_target[0]);
        jac_neg(&negative_target[1], &positive_target[1]);
        for (int sign = 0; sign < 2 && !orientation_found; sign++) {
            bool valid = true;

            for (int target = 0; target < 2; target++) {
                const jac_point_t *oriented_target =
                    sign == 0 ? &positive_target[target] : &negative_target[target];
                jac_point_t negative_anchor;
                jac_point_t multiple;

                jac_neg(&negative_anchor, &anchor[target]);
                ADD(&delta[target], oriented_target, &negative_anchor, &curve64);
                jac_point_t triple;

                DBL(&multiple, &delta[target], &curve64);
                ADD(&triple, &multiple, &delta[target], &curve64);
                DBL(&multiple, &triple, &curve64);
                ADD(&multiple, &multiple, &triple, &curve64);
                valid &= fp2_is_zero(&multiple.x) &&
                         fp2_is_zero(&multiple.z);
            }
            orientation_found = valid;
        }
        if (!orientation_found) {
            return false;
        }
    }

    {
        ec_point_51t recovery_points[9];
        fp2_vec_t recovery_ix[9];
        jac_point_t temp;
        ec_point_51t recovery_QnP[5];
        ec_point_51t recovery_nP[5];
        ec_point_51t recovery_PnQ[5];
        ec_point_51t recovery_nQ[5];
        fp2_vec_t recovery_pairings[5];
        fp2_vec_t recovery_targets[4];
        digit_t correction_p[2][NWORDS_ORDER] = {{ 0 }};
        digit_t correction_q[2][NWORDS_ORDER] = {{ 0 }};
        digit_t *corrections[4] = {
            correction_q[0],
            correction_p[0],
            correction_q[1],
            correction_p[1]
        };
        digit_t small_order[NWORDS_ORDER] = { 0 };

        jac_to_ec51(&recovery_points[0], &step[0]);
        jac_to_ec51(&recovery_points[1], &step[1]);
        jac_to_ec51(&recovery_points[2], &delta[0]);
        jac_to_ec51(&recovery_points[3], &delta[1]);

        jac_neg(&temp, &step[1]);
        ADD(&temp, &temp, &step[0], &curve64);
        jac_to_ec51(&recovery_points[4], &temp);
        jac_neg(&temp, &delta[0]);
        ADD(&temp, &temp, &step[0], &curve64);
        jac_to_ec51(&recovery_points[5], &temp);
        jac_neg(&temp, &step[1]);
        ADD(&temp, &temp, &delta[0], &curve64);
        jac_to_ec51(&recovery_points[6], &temp);
        jac_neg(&temp, &delta[1]);
        ADD(&temp, &temp, &step[0], &curve64);
        jac_to_ec51(&recovery_points[7], &temp);
        jac_neg(&temp, &step[1]);
        ADD(&temp, &temp, &delta[1], &curve64);
        jac_to_ec51(&recovery_points[8], &temp);

        points_normalize51(recovery_points,
                              recovery_ix,
                              9);
        small_order[0] = (digit_t)recovery_order;
        weil_ladders(recovery_QnP,
                     recovery_nP,
                     recovery_PnQ,
                     recovery_nQ,
                     recovery_points,
                     recovery_ix,
                     A51,
                     A2451,
                     small_order,
                     4);
        weil_finish51(recovery_pairings,
                      recovery_QnP,
                      recovery_nP,
                      recovery_PnQ,
                      recovery_nQ,
                      recovery_points);
        recovery_targets[0] = recovery_pairings[1];
        recovery_targets[1] = recovery_pairings[2];
        recovery_targets[2] = recovery_pairings[3];
        recovery_targets[3] = recovery_pairings[4];
        {
            fp8_t packed_targets;
            fp8_t packed_generator;
            fp8_t power;
            uint8_t logarithm[4] = { 0 };
            unsigned found = 0;

            // Lanes 7..0 = im0,re0,im1,re1,im2,re2,im3,re3.
            for (int limb = 0; limb < FP51_LIMBS; limb++) {
                packed_targets.limb[limb] = VSET(recovery_targets[0].im[limb], recovery_targets[0].re[limb], recovery_targets[1].im[limb], recovery_targets[1].re[limb],
                                              recovery_targets[2].im[limb], recovery_targets[2].re[limb], recovery_targets[3].im[limb], recovery_targets[3].re[limb]);
            }
            // Broadcast one Fp2 value as four im|re pairs.
            for (int limb = 0; limb < FP51_LIMBS; limb++) {
                packed_generator.limb[limb] = VSET(recovery_pairings[0].im[limb], recovery_pairings[0].re[limb], recovery_pairings[0].im[limb], recovery_pairings[0].re[limb],
                                              recovery_pairings[0].im[limb], recovery_pairings[0].re[limb], recovery_pairings[0].im[limb], recovery_pairings[0].re[limb]);
            }
            for (int limb = 0; limb < FP51_LIMBS; limb++) {
                power.limb[limb] = VSET(0, R51[limb], 0, R51[limb], 0, R51[limb], 0, R51[limb]);
            }
            for (int value = 0; value < recovery_order; value++) {
                fp8_t reduced_power = power;
                fp8_t reduced_target = packed_targets;
                __mmask8 equal = 0xff;

                fp_condsub_8x1w(&reduced_power, &reduced_power, P51);
                fp_condsub_8x1w(&reduced_target, &reduced_target, P51);
                for (int limb = 0; limb < FP51_LIMBS; limb++) {
                    equal &= VCMPEQM(reduced_power.limb[limb],
                                                     reduced_target.limb[limb]);
                }
                {
                    const unsigned pairs = equal & (equal >> 1);
                    const unsigned match = (((pairs >> 6) & 1u) | ((pairs >> 3) & 2u) | (pairs & 4u) | ((pairs << 3) & 8u)) & ~found;

                    for (int lane = 0; lane < 4; lane++) {
                        const uint8_t select = (uint8_t)(0u - ((match >> lane) & 1u));
                        logarithm[lane] = (uint8_t)((logarithm[lane] & (uint8_t)~select) | ((uint8_t)value & select));
                    }
                    found |= match;
                }
                if (value + 1 < recovery_order) {
                    fp2_mul_4x2x1w(&power, &power, &packed_generator);
                }
            }
            if ((found & 0x0f) != 0x0f) {
                return false;
            }
            for (int lane = 0; lane < 4; lane++) {
                corrections[lane][0] = logarithm[lane];
            }
        }

        for (int target = 0; target < 2; target++) {
            digit_t multiple[NWORDS_ORDER] = { 0 };
            digit_t selected[NWORDS_ORDER] = { 0 };

            for (int value = 0; value < recovery_order; value++) {
                if ((digit_t)value == correction_p[target][0]) {
                    memcpy(selected, multiple, sizeof(selected));
                }
                mp_add(multiple, multiple, reduced_order, NWORDS_ORDER);
            }
            mp_add(p_scalar[target], p_scalar[target], selected, NWORDS_ORDER);

            memset(multiple, 0, sizeof(multiple));
            memset(selected, 0, sizeof(selected));
            for (int value = 0; value < recovery_order; value++) {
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
tate_dlog51(digit_t *scalarP1,
            digit_t *scalarQ1,
            digit_t *scalarP2,
            digit_t *scalarQ2,
            ec_basis_51t *PQ,
            ec_basis_51t *basis,
            ec_point_51t *curve,
            tate_ladder_layout_t layout,
            tate_dlog_profile_t *profile,
            bool five_only)
{
    const digit_t *order = five_only ? FIVEpF : THREE_FIVE_pF;
    const int order_bits = five_only ? FIVEpF_bitlen : THREE_FIVE_bitlen;
    ec_point_51t point51[9];
    fp2_vec_t ix51[9], A51, A2451;
    jac_point_t source_xy[2], target_xy[2];
    ec_point_51t QnP[5];
    ec_point_51t nP[5];
    fp2_vec_t pairings[5];
    fp2_vec_t targets[4];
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
    pairing_prepare51(point51, ix51, &A51, &A2451, source_xy, target_xy, PQ, basis, curve);
    if (profile != NULL) {
        profile->prepare = (uint64_t)cpucycles() - start;
    }

    start = (uint64_t)cpucycles();
    tate_ladders(QnP, nP, point51, ix51, &A51, &A2451, order, order_bits, layout);
    if (profile != NULL) {
        profile->ladder = (uint64_t)cpucycles() - start;
    }

    start = (uint64_t)cpucycles();
    tate_finish(pairings, QnP, nP, point51, five_only);
    if (profile != NULL) {
        profile->final_exponent = (uint64_t)cpucycles() - start;
    }

    start = (uint64_t)cpucycles();
    targets[0] = pairings[1];
    targets[1] = pairings[2];
    targets[2] = pairings[3];
    targets[3] = pairings[4];
    if (five_only) {
        ok = fp2_dlog_5e_4x51(scalars,
                               targets,
                               &pairings[0],
                               POWER_OF_5);
    } else {
        ok = fp2_dlog35_tate(scalars,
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
    ok = tate_recover(scalarP1,
                 scalarQ1,
                 scalarP2,
                 scalarQ2,
                 point51,
                 &A51,
                 &A2451,
                 source_xy,
                 target_xy,
                 five_only,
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
    return tate_dlog51(scalarP1, scalarQ1, scalarP2, scalarQ2,
                        PQ, basis, curve, layout, profile, true);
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
    return tate_dlog51(scalarP1, scalarQ1, scalarP2, scalarQ2,
                        PQ, basis, curve, layout, profile, false);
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

    weil_pairings(w, PQ5, basis, curve, FIVEpF, FIVEpF_bitlen);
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

    weil_pairings(w, PQ35, basis, curve, THREE_FIVE_pF, THREE_FIVE_bitlen);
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
    fp2_vec_t w[5];
    fp2_vec_t targets[4];
    digit_t *scalars[4] = { scalarQ1, scalarP1, scalarQ2, scalarP2 };
    bool ok;

    weil_pairings51(w, PQ5, basis, curve, FIVEpF, FIVEpF_bitlen);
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
    fp2_vec_t w[5];
    fp2_vec_t targets[4];
    digit_t *scalars[4] = { scalarQ1, scalarP1, scalarQ2, scalarP2 };
    bool ok;

    weil_pairings51(w, PQ35, basis, curve, THREE_FIVE_pF, THREE_FIVE_bitlen);
    targets[0] = w[1];
    targets[1] = w[2];
    targets[2] = w[3];
    targets[3] = w[4];
    ok = fp2_dlog_35_4x51(scalars, targets, &w[0]);
    assert(ok);
    (void)ok;
}
