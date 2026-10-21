#include "curve.h"
#include "curve_extras.h"
#include "fp.h"
#include "fpx.h"
#include <immintrin.h>
#include <assert.h>
#include <stdio.h>
#include <string.h>
#include "fp2.h"
#include "fpx.h"

/* E0 has A=0, hence 2*A24plus == C24 in the field. */
static int
ec_is_e0(const fp2_vec_t *A24plus, const fp2_vec_t *C24)
{
    fp2_t a, c;

    fp2_51to64(&a, A24plus);
    fp2_51to64(&c, C24);
    fp2_add(&a, &a, &a);
    return fp2_is_equal(&a, &c) == 0xffffffffu;
}

// xDBL_4x1x2x1w: 4-way projective point doubling over fp8_t.

// Each projective coordinate is one fp8_t holding four fp2 values, matching
// pack_fp2_4x2x1_local: lanes 7..0 = < P0.im | P0.re | P1.im | P1.re | P2.im | P2.re | P3.im | P3.re >.
// This path intentionally uses the fp2_*_4x2x1w primitive family, whose fp8_t
// ABI stores real parts in even lanes and imaginary parts in odd lanes.
// The projective formula covers A=0 too; no scalar E0 rescaling is needed.
// Inputs are carried and below 2p; outputs remain below 2p.
void xDBL_4x1x2x1w(fp8_t *QX, fp8_t *QZ,
                   const fp8_t *PX, const fp8_t *PZ,
                   const fp8_t *A24, const fp8_t *C24)
{
    fp8_t t0, t1, t2, t3;
    const fp8_t inX = *PX;
    const fp8_t inZ = *PZ;

    mp_add8x1w(&t0, &inX, &inZ);   // t0 = X+Z [4p], consumed by sqr
    mp_subadd8x1w(&t1, &inX, &inZ, P51_X2); // t1 = X-Z [4p], consumed by sqr
    fp2_sqr4p_4x2x1w(QX, &t0);             // QX = (X+Z)^2 [3p]
    fp2_sqr4p_4x2x1w(QZ, &t1);             // QZ = (X-Z)^2 [3p]
    /* QZ is the subtrahend of the +2p difference below. */
    fp_condsub_8x1w(QZ, QZ, P51_X2);
    mp_subadd8x1w(&t2, QX, QZ, P51_X2);   // t2 = (X+Z)^2-(X-Z)^2+2p [5p], consumed by mul
    fp2_mul_4x2x1w(QZ, QZ, C24);         // QZ = C24*(X-Z)^2 [2p]
    fp2_mul_4x2x1w(QX, QX, QZ);          // QX = C24*(X+Z)^2*(X-Z)^2 [2p]
    fp2_mul_4x2x1w(&t3, A24, &t2);       // t3 = A24*[(X+Z)^2-(X-Z)^2] [2p]
    mp_add8x1w(&t3, &t3, QZ);    // t3 = A24*t2 + C24*(X-Z)^2 [4p], consumed by mul
    /* For raw u=(X+Z)^2, u.im<ip and u.re+u.im<2ip, i=1+32/(R/p).
     * With d=u-v+2p and v<2p, the last imaginary numerator is bounded by
     * (i+2)*(6+2*(2i+4)/(R/p))*p^2 <27.459p^2<pR. */
    fp2_mul_4x2x1w(QZ, &t3, &t2); // QZ = (A24*d+C24*v)*d, naturally <2p.
}

// xDBLADD_4x1x2x1w: 4-way combined double-and-add over fp8_t.

// Each projective coordinate is one fp8_t holding four fp2 values, matching
// pack_fp2_4x2x1_local: lanes 7..0 = < P0.im | P0.re | P1.im | P1.re | P2.im | P2.re | P3.im | P3.re >.
// This path intentionally uses the fp2_*_4x2x1w primitive family, whose fp8_t
// ABI stores real parts in even lanes and imaginary parts in odd lanes.
// The projective formula covers A=0 too; no scalar E0 rescaling is needed.
// Inputs are carried and below 2p; outputs remain below 2p.
void xDBLADD_4x1x2x1w(fp8_t *R0X, fp8_t *R0Z,
                       fp8_t *R1X, fp8_t *R1Z,
                       const fp8_t *XPQ, const fp8_t *ZPQ,
                       const fp8_t *A24, const fp8_t *C24)
{
    fp8_t t0, t1, t2;

    mp_add8x1w(&t0, R0X, R0Z);    // t0 = X0+Z0 [4p], consumed by sqr/mul
    mp_subadd8x1w(&t1, R0X, R0Z, P51_X2);  // t1 = X0-Z0 [4p], consumed by sqr/mul
    fp2_sqr4p_4x2x1w(R0X, &t0);             // R0X = (X0+Z0)^2 [3p]
    mp_subadd8x1w(&t2, R1X, R1Z, P51_X2);  // t2 = X1-Z1 [4p], consumed by mul
    mp_add8x1w(R1X, R1X, R1Z);    // R1X = X1+Z1 [4p], consumed by mul
    fp2_mul_4x2x1w(&t0, &t0, &t2);        // t0 = (X0+Z0)(X1-Z1) [3p]
    fp2_sqr4p_4x2x1w(R0Z, &t1);             // R0Z = (X0-Z0)^2 [3p]
    /* R0Z is the subtrahend of the +2p difference forming t2. */
    fp_condsub_8x1w(R0Z, R0Z, P51_X2);
    fp2_mul_4x2x1w(&t1, &t1, R1X);        // t1 = (X0-Z0)(X1+Z1) [3p]
    mp_subadd8x1w(&t2, R0X, R0Z, P51_X2);  // t2 = (X0+Z0)^2-(X0-Z0)^2+2p [5p], consumed by mul
    fp2_mul_4x2x1w(R0Z, R0Z, C24);        // R0Z = C24*(X0-Z0)^2 [2p]
    fp2_mul_4x2x1w(R0X, R0X, R0Z);        // R0X = C24*(X0+Z0)^2*(X0-Z0)^2 [2p]
    fp2_mul_4x2x1w(R1X, A24, &t2);        // R1X = A24*t2 [2p]
    mp_subadd8x1w(R1Z, &t0, &t1, P51_X4);  // R1.Z = u-v+4p [7p], consumed by sqr
    mp_add8x1w(R0Z, R1X, R0Z);    // R0Z = A24*t2 + C24*(X0-Z0)^2 [4p], consumed by mul
    mp_add8x1w(R1X, &t0, &t1);    // R1X = u+v [6p], consumed by sqr
    /* The raw plus-square obeys u.im<ip and u.re+u.im<2ip,
     * i=1+32/(R/p). As in xDBL, the final imaginary numerator is
     * <(i+2)*(6+2*(2i+4)/(R/p))*p^2<27.459p^2<pR. */
    fp2_mul_4x2x1w(R0Z, R0Z, &t2); // R0Z = (A24*d+C24*v)*d, naturally <2p.
    fp2_sqr_4x2x1w(R1Z, R1Z);             // R1Z = (u-v)^2, components <6.215p
    fp2_sqr_4x2x1w(R1X, R1X);             // R1X = (u+v)^2, components <6.215p
    fp2_mul_4x2x1w(R1Z, R1Z, XPQ);        // R1Z = XPQ*(u-v)^2 [2p]
    fp2_mul_4x2x1w(R1X, R1X, ZPQ);        // R1X = ZPQ*(u+v)^2 [2p]
}

// xADD_4x1x2x1w: 4-way differential addition over fp8_t.

// INPUT  P,Q,D : four projective x-only points in 4x2x1w fp2 layout.
// OUTPUT R     : R = P + Q, using D = P - Q.
//   lanes 7..0 = < P0.im | P0.re | P1.im | P1.re | P2.im | P2.re | P3.im | P3.re >.
void
xADD_4x1x2x1w(fp8_t *RX, fp8_t *RZ,
              const fp8_t *PX, const fp8_t *PZ,
              const fp8_t *QX, const fp8_t *QZ,
              const fp8_t *XD, const fp8_t *ZD)
{
    fp8_t t0, t1, t2, t3;

    mp_add8x1w(&t0, PX, PZ);  // t0 = XP+ZP [4p], consumed by mul
    mp_subadd8x1w(&t1, QX, QZ, P51_X2); // t1 = XQ-ZQ [4p], consumed by mul
    fp2_mul_4x2x1w(&t0, &t0, &t1);    // t0 = (XP+ZP)(XQ-ZQ), re<2p and im<3p
    mp_subadd8x1w(&t1, PX, PZ, P51_X2); // t1 = XP-ZP [4p], consumed by mul
    mp_add8x1w(&t2, QX, QZ);  // t2 = XQ+ZQ [4p], consumed by mul
    fp2_mul_4x2x1w(&t1, &t1, &t2);    // t1 = (XP-ZP)(XQ+ZQ), re<2p and im<3p
    mp_add8x1w(&t2, &t0, &t1); // t2 = u+v [6p], consumed by the 8p square
    mp_subadd8x1w(&t3, &t0, &t1, P51_X4); // t3 = u-v+4p [7p], consumed by the 8p square
    fp2_sqr_4x2x1w(&t2, &t2);         // t2 = (u+v)^2, components <6.215p
    fp2_sqr_4x2x1w(&t3, &t3);         // t3 = (u-v)^2, components <6.215p
    /* 4*(1+144/(R/p)) < R/p: both final products return below 2p. */
    fp2_mul_4x2x1w(RX, ZD, &t2);      // RX = ZD*(u+v)^2 [2p]
    fp2_mul_4x2x1w(RZ, XD, &t3);      // RZ = XD*(u-v)^2 [2p]
}

/* Test the stored RADIX-51 limbs for zero, without reduction modulo p. */
static int
fp2_iszero_raw(const fp2_vec_t *a)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        if (a->re[i] != 0 || a->im[i] != 0) {
            return 0;
        }
    }

    return 1;
}

static void
scalar_recode(uint8_t r_table[2 * (64 * NWORDS_ORDER)],
              uint8_t sigma[2], uint8_t *k0, uint8_t *l0,
              const digit_t k[NWORDS_ORDER],
              const digit_t l[NWORDS_ORDER], unsigned kbits)
{
    digit_t k_t[NWORDS_ORDER], l_t[NWORDS_ORDER];
    const unsigned used_words = (kbits + 63u) / 64u;
    const unsigned top_bits = kbits - 64u * (used_words - 1u);
    const digit_t top_mask = top_bits == 64u ? ~(digit_t)0 :
                            (((digit_t)1 << top_bits) - 1u);
    uint8_t pre_sigma0 = 0;

    /* Callers handle kbits=0; ignore words and bits above kbits. */
    memcpy(k_t, k, sizeof(k_t));  memcpy(l_t, l, sizeof(l_t));
    k_t[used_words - 1u] &= top_mask;
    l_t[used_words - 1u] &= top_mask;
    for (unsigned w = used_words; w < NWORDS_ORDER; w++) {
        k_t[w] = 0;  l_t[w] = 0;
    }

    *k0 = (uint8_t)(k_t[0] & 1u);
    *l0 = (uint8_t)(l_t[0] & 1u);
    sigma[0] = (uint8_t)((*k0 ^ 1u) & *l0);
    sigma[1] = (uint8_t)(sigma[0] ^ 1u);

    /* Make even inputs odd by subtracting one modulo 2^kbits. */
    digit_t borrow_k = (digit_t)(*k0 ^ 1u);
    digit_t borrow_l = (digit_t)(*l0 ^ 1u);
    for (unsigned w = 0; w < NWORDS_ORDER; w++) {
        const digit_t x = k_t[w], y = l_t[w];
        k_t[w] = x - borrow_k;  l_t[w] = y - borrow_l;
        borrow_k &= (digit_t)(x == 0);
        borrow_l &= (digit_t)(y == 0);
    }
    k_t[used_words - 1u] &= top_mask;
    l_t[used_words - 1u] &= top_mask;
    for (unsigned w = used_words; w < NWORDS_ORDER; w++) {
        k_t[w] = 0;  l_t[w] = 0;
    }

    /* Algorithm 8.8: emit the adjacent-bit changes and running sigma. */
    for (unsigned bit = 0; bit < kbits; bit++) {
        /* Swap k_t and l_t if sigma0 changed, by mask (secret bit). */
        const digit_t swap = (digit_t)0 - (digit_t)((sigma[0] ^ pre_sigma0) & 1u);
        for (int w = 0; w < NWORDS_ORDER; w++) {
            const digit_t t = (k_t[w] ^ l_t[w]) & swap;
            k_t[w] ^= t;  l_t[w] ^= t;
        }

        const uint8_t bs1_i = (uint8_t)(k_t[0] & 1u);
        const uint8_t bs2_i = (uint8_t)(l_t[0] & 1u);
        uint8_t bs1_ip1 = 0, bs2_ip1 = 0;
        if (bit != kbits - 1u) {
            digit_t carry_k = 0, carry_l = 0;
            for (int w = NWORDS_ORDER - 1; w >= 0; w--) {
                const digit_t x = k_t[w], y = l_t[w];
                k_t[w] = (x >> 1) | (carry_k << 63);
                l_t[w] = (y >> 1) | (carry_l << 63);
                carry_k = x & 1u;  carry_l = y & 1u;
            }
            bs1_ip1 = (uint8_t)(k_t[0] & 1u);
            bs2_ip1 = (uint8_t)(l_t[0] & 1u);
        }

        r_table[2 * bit] = (uint8_t)(bs1_i ^ bs1_ip1);
        r_table[2 * bit + 1] = (uint8_t)(bs2_i ^ bs2_ip1);

        /* r_{2i+1} = 1 swaps sigma0 and sigma1, by mask. */
        const uint8_t t = (uint8_t)((sigma[0] ^ sigma[1]) & (0u - r_table[2 * bit + 1]));
        pre_sigma0 = sigma[0];
        sigma[0] ^= t;  sigma[1] ^= t;
    }
}

// INPUT  E0,E1: affine/projective xADD differences for the two pairs.
// OUTPUT R0,R1: two xADD results in scalar fp2_51 point form.
/* Return 0 if either result has a zero coordinate. On success, coordinates
 * remain carried and <2p for the subsequent 51-to-64 conversion. */
static int
xADD_2x2x2x1w(ec_point_51t *R0,
                ec_point_51t *R1,
                const ec_point_51t *A0,
                const ec_point_51t *B0,
                const ec_point_51t *E0,
                const ec_point_51t *A1,
                const ec_point_51t *B1,
                const ec_point_51t *E1)
{
    fp8_t ax, az, bx, bz, a_plus, a_minus, b_plus, b_minus;
    fp8_t uv_left, uv_right, uv, rev, sum, diff, sq_in, sq, left, out;

    /* Fp2 slots 0..3: A0,A0,A1,A1 and B0,B0,B1,B1; each is im:re. */
    for (int i = 0; i < FP51_LIMBS; i++) {
        ax.limb[i] = VSET(A0->X.im[i], A0->X.re[i],
                          A0->X.im[i], A0->X.re[i],
                          A1->X.im[i], A1->X.re[i],
                          A1->X.im[i], A1->X.re[i]);
        az.limb[i] = VSET(A0->Z.im[i], A0->Z.re[i],
                          A0->Z.im[i], A0->Z.re[i],
                          A1->Z.im[i], A1->Z.re[i],
                          A1->Z.im[i], A1->Z.re[i]);
        bx.limb[i] = VSET(B0->X.im[i], B0->X.re[i],
                          B0->X.im[i], B0->X.re[i],
                          B1->X.im[i], B1->X.re[i],
                          B1->X.im[i], B1->X.re[i]);
        bz.limb[i] = VSET(B0->Z.im[i], B0->Z.re[i],
                          B0->Z.im[i], B0->Z.re[i],
                          B1->Z.im[i], B1->Z.re[i],
                          B1->Z.im[i], B1->Z.re[i]);
    }
    mp_add8x1w(&a_plus, &ax, &az);       // a_plus [4p], consumed by mul
    mp_subadd8x1w(&a_minus, &ax, &az, P51_X2);    // a_minus [4p], consumed by mul
    mp_add8x1w(&b_plus, &bx, &bz);       // b_plus [4p], consumed by mul
    mp_subadd8x1w(&b_minus, &bx, &bz, P51_X2);    // b_minus [4p], consumed by mul
    for (int i = 0; i < FP51_LIMBS; i++) {
        uv_left.limb[i] = VMBLEND(0x30 | 0x03,
                                  a_plus.limb[i], a_minus.limb[i]);
        uv_right.limb[i] = VMBLEND(0xc0 | 0x0c,
                                   b_plus.limb[i], b_minus.limb[i]);
    }
    fp2_mul_4x2x1w(&uv, &uv_left, &uv_right);    // uv = u | v for both additions [3p]

    /* uv slots: u0,v0,u1,v1; square inputs: u0+v0,u0-v0,u1+v1,u1-v1. */
    for (int i = 0; i < FP51_LIMBS; i++) {
        rev.limb[i] = VPERM(uv.limb[i], 0x4e);
    }
    mp_add8x1w(&sum, &uv, &rev);       // sum [6p], consumed by sqr after packing
    mp_subadd8x1w(&diff, &uv, &rev, P51_X4);    // diff [7p], consumed by sqr after packing
    for (int i = 0; i < FP51_LIMBS; i++) {
        sq_in.limb[i] = VMBLEND(0x33, sum.limb[i], VPERM(diff.limb[i], 0x4e));
    }
    fp2_sqr_4x2x1w(&sq, &sq_in);            // sq = (u+v)^2 | (u-v)^2, components <6.215p

    /* Difference slots: E0.Z,E0.X,E1.Z,E1.X. */
    for (int i = 0; i < FP51_LIMBS; i++) {
        left.limb[i] = VSET(E0->Z.im[i], E0->Z.re[i],
                            E0->X.im[i], E0->X.re[i],
                            E1->Z.im[i], E1->Z.re[i],
                            E1->X.im[i], E1->X.re[i]);
    }
    fp2_mul_4x2x1w(&out, &left, &sq); // E.Z*(u+v)^2 | E.X*(u-v)^2 [2p]
    // Carried components are <2p: field zero is represented by 0 or p.
    // Each adjacent lane pair contains one Fp2 coordinate (im:re).
    {
        __m512i a = VZERO, b = VZERO;
        for (int i = 0; i < FP51_LIMBS; i++) {
            a = VOR(a, out.limb[i]);
            b = VOR(b, VXOR(out.limb[i], VSET1(P51[i])));
        }
        const __mmask8 zero = _mm512_cmpeq_epi64_mask(a, VZERO) |
                              _mm512_cmpeq_epi64_mask(b, VZERO);
        if (zero & (zero >> 1) & 0x55) {
            return 0;
        }
    }

    /* Output slots: R0.X,R0.Z,R1.X,R1.Z, each in adjacent im:re lanes. */
    get_channel_8x1w(R0->X.re, &out, 6);  get_channel_8x1w(R0->X.im, &out, 7);
    get_channel_8x1w(R0->Z.re, &out, 4);  get_channel_8x1w(R0->Z.im, &out, 5);
    get_channel_8x1w(R1->X.re, &out, 2);  get_channel_8x1w(R1->X.im, &out, 3);
    get_channel_8x1w(R1->Z.re, &out, 0);  get_channel_8x1w(R1->Z.im, &out, 1);
    return 1;
}

int
xDBLMUL_4x1x2x1w(ec_point_51t S[4],
                  const ec_point_51t P[4],
                  const digit_t k[4][NWORDS_ORDER],
                  const ec_point_51t Q[4],
                  const digit_t l[4][NWORDS_ORDER],
                  const ec_point_51t PmQ[4],
                  unsigned kbits,
                  const fp2_vec_t A24plus[4],
                  const fp2_vec_t C24[4])
{
    uint8_t r_table[4][2 * (64 * NWORDS_ORDER)] = {{ 0 }};
    uint8_t sigma[4][2] = {{ 0 }};
    uint8_t k0[4] = { 0 };
    uint8_t l0[4] = { 0 };
    fp8_t vPX, vPZ, vQX, vQZ, vPmQX, vPmQZ;
    fp8_t RX[3], RZ[3], TX[3], TZ[3];
    fp8_t DIFF1aX, DIFF1aZ, DIFF1bX, DIFF1bZ, DIFF2aX, DIFF2aZ, DIFF2bX, DIFF2bZ;
    fp8_t vA24plus, vC24;
    __mmask8 smask = 0;

    if (kbits > (64 * NWORDS_ORDER)) {
        kbits = (64 * NWORDS_ORDER);
    }
    if (kbits == 0) {
        fp8_t OX, OZ;

        for (int i = 0; i < FP51_LIMBS; i++) {
            OX.limb[i] = _SET(0, ONE_51[i], 0, ONE_51[i],
                              0, ONE_51[i], 0, ONE_51[i]); // X = 1 in all four fp2 lanes
            OZ.limb[i] = VZERO;                            // Z = 0 in all four fp2 lanes
        }
        // Logical slot i reads physical lanes 6-2i
        // for re and 7-2i for im.
        for (int lane = 0; lane < 4; lane++) {
            const int re_lane = 6 - 2 * lane;
            const int im_lane = re_lane + 1;

            get_channel_8x1w(S[lane].X.re, &OX, re_lane);
            get_channel_8x1w(S[lane].X.im, &OX, im_lane);
            get_channel_8x1w(S[lane].Z.re, &OZ, re_lane);
            get_channel_8x1w(S[lane].Z.im, &OZ, im_lane);
        }
        return 1;
    }

    for (int lane = 0; lane < 4; lane++) {
        if (fp2_iszero_raw(&P[lane].X) || fp2_iszero_raw(&P[lane].Z) ||
            fp2_iszero_raw(&Q[lane].X) || fp2_iszero_raw(&Q[lane].Z) ||
            fp2_iszero_raw(&PmQ[lane].X) || fp2_iszero_raw(&PmQ[lane].Z)) {
            return 0;
        }
    }

    for (int lane = 0; lane < 4; lane++) {
        scalar_recode(r_table[lane], sigma[lane], &k0[lane], &l0[lane],
                      k[lane], l[lane], kbits);
    }
    // Vector state after recoding:
    //   R0 = O, R1/R2 = P,Q ordered per slot by sigma0.
    // DIFF1 follows the adjacent R1-R2 edge; DIFF2 alternates P+Q/P-Q.
    for (int i = 0; i < FP51_LIMBS; i++) {
        vPX.limb[i] = _SET(P[0].X.im[i], P[0].X.re[i],
                           P[1].X.im[i], P[1].X.re[i],
                           P[2].X.im[i], P[2].X.re[i],
                           P[3].X.im[i], P[3].X.re[i]);
        vPZ.limb[i] = _SET(P[0].Z.im[i], P[0].Z.re[i],
                           P[1].Z.im[i], P[1].Z.re[i],
                           P[2].Z.im[i], P[2].Z.re[i],
                           P[3].Z.im[i], P[3].Z.re[i]);
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        vQX.limb[i] = _SET(Q[0].X.im[i], Q[0].X.re[i],
                           Q[1].X.im[i], Q[1].X.re[i],
                           Q[2].X.im[i], Q[2].X.re[i],
                           Q[3].X.im[i], Q[3].X.re[i]);
        vQZ.limb[i] = _SET(Q[0].Z.im[i], Q[0].Z.re[i],
                           Q[1].Z.im[i], Q[1].Z.re[i],
                           Q[2].Z.im[i], Q[2].Z.re[i],
                           Q[3].Z.im[i], Q[3].Z.re[i]);
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        vPmQX.limb[i] = _SET(PmQ[0].X.im[i], PmQ[0].X.re[i],
                             PmQ[1].X.im[i], PmQ[1].X.re[i],
                             PmQ[2].X.im[i], PmQ[2].X.re[i],
                             PmQ[3].X.im[i], PmQ[3].X.re[i]);
        vPmQZ.limb[i] = _SET(PmQ[0].Z.im[i], PmQ[0].Z.re[i],
                             PmQ[1].Z.im[i], PmQ[1].Z.re[i],
                             PmQ[2].Z.im[i], PmQ[2].Z.re[i],
                             PmQ[3].Z.im[i], PmQ[3].Z.re[i]);
    }
    // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
    for (int i = 0; i < FP51_LIMBS; i++) {
        vA24plus.limb[i] = VSET(A24plus[0].im[i], A24plus[0].re[i],
                                A24plus[1].im[i], A24plus[1].re[i],
                                A24plus[2].im[i], A24plus[2].re[i],
                                A24plus[3].im[i], A24plus[3].re[i]);
    }
    // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
    for (int i = 0; i < FP51_LIMBS; i++) {
        vC24.limb[i] = VSET(C24[0].im[i], C24[0].re[i],
                            C24[1].im[i], C24[1].re[i],
                            C24[2].im[i], C24[2].re[i],
                            C24[3].im[i], C24[3].re[i]);
    }

    for (int i = 0; i < FP51_LIMBS; i++) {
        RX[0].limb[i] = _SET(0, ONE_51[i], 0, ONE_51[i],
                             0, ONE_51[i], 0, ONE_51[i]); // X = 1 in all four fp2 lanes
        RZ[0].limb[i] = VZERO;                            // Z = 0 in all four fp2 lanes
    }                    // R0 = O
    /* Slot lane occupies physical lanes 7-2*lane and 6-2*lane. */
    for (int lane = 0; lane < 4; lane++) {
        smask |= (__mmask8)((sigma[lane][0] & 1u) * 3u << (6 - 2 * lane));
    }
    {
        // Per point: bit 0 selects vP, bit 1 selects vQ.
        for (int i = 0; i < FP51_LIMBS; i++) {
            RX[1].limb[i] = VMBLEND(smask, vPX.limb[i], vQX.limb[i]);
            RZ[1].limb[i] = VMBLEND(smask, vPZ.limb[i], vQZ.limb[i]);
        }
    } // R1 = sigma0 ? Q : P
    {
        // Per point: bit 0 selects vQ, bit 1 selects vP.
        for (int i = 0; i < FP51_LIMBS; i++) {
            RX[2].limb[i] = VMBLEND(smask, vQX.limb[i], vPX.limb[i]);
            RZ[2].limb[i] = VMBLEND(smask, vQZ.limb[i], vPZ.limb[i]);
        }
    } // R2 = sigma0 ? P : Q

    DIFF1aX = RX[1]; DIFF1aZ = RZ[1];
    DIFF1bX = RX[2]; DIFF1bZ = RZ[2];
    xADD_4x1x2x1w(&RX[2], &RZ[2], &RX[2], &RZ[2],
                  &RX[1], &RZ[1], &vPmQX, &vPmQZ); // R2 = R1+R2 using P-Q
    // Carried X/Z components are <2p; test 0 or p without reducing them.
    {
        __m512i x0 = VZERO, xp = VZERO, z0 = VZERO, zp = VZERO;
        for (int i = 0; i < FP51_LIMBS; i++) {
            const __m512i p = VSET1(P51[i]);
            x0 = VOR(x0, RX[2].limb[i]);
            xp = VOR(xp, VXOR(RX[2].limb[i], p));
            z0 = VOR(z0, RZ[2].limb[i]);
            zp = VOR(zp, VXOR(RZ[2].limb[i], p));
        }
        const __mmask8 xzero = _mm512_cmpeq_epi64_mask(x0, VZERO) |
                               _mm512_cmpeq_epi64_mask(xp, VZERO);
        const __mmask8 zzero = _mm512_cmpeq_epi64_mask(z0, VZERO) |
                               _mm512_cmpeq_epi64_mask(zp, VZERO);
        // Adjacent im:re lanes must both be zero in the same coordinate.
        if (((xzero & (xzero >> 1)) | (zzero & (zzero >> 1))) & 0x55) {
            return 0;
        }
    }
    DIFF2aX = RX[2]; DIFF2aZ = RZ[2];                               // DIFF2a = P+Q
    DIFF2bX = vPmQX; DIFF2bZ = vPmQZ;                               // DIFF2b = P-Q

    for (int bit_index = (int)kbits - 1; bit_index >= 0; bit_index--) {
        __mmask8 h0mask = 0;
        __mmask8 h1mask = 0;
        __mmask8 rmask = 0;

        for (int lane = 0; lane < 4; lane++) {
            const uint8_t r0 = r_table[lane][2 * (unsigned)bit_index];
            const uint8_t r1 = r_table[lane][2 * (unsigned)bit_index + 1];
            const uint8_t h = (uint8_t)(r0 + r1);

            // h chooses the doubled node; r1 chooses the adjacent xADD edge.
            h0mask |= (__mmask8)((h & 1u) * 3u << (6 - 2 * lane));
            h1mask |= (__mmask8)((h >> 1) * 3u << (6 - 2 * lane));
            rmask |= (__mmask8)((r1 & 1u) * 3u << (6 - 2 * lane));
        }

        {
            // Per point: bit 0 selects R[0], bit 1 selects R[1].
            for (int i = 0; i < FP51_LIMBS; i++) {
                TX[0].limb[i] = VMBLEND(h0mask, RX[0].limb[i], RX[1].limb[i]);
                TZ[0].limb[i] = VMBLEND(h0mask, RZ[0].limb[i], RZ[1].limb[i]);
            }
        }
        {
            // Per point: bit 0 selects T[0], bit 1 selects R[2].
            for (int i = 0; i < FP51_LIMBS; i++) {
                TX[0].limb[i] = VMBLEND(h1mask, TX[0].limb[i], RX[2].limb[i]);
                TZ[0].limb[i] = VMBLEND(h1mask, TZ[0].limb[i], RZ[2].limb[i]);
            }
        }
        xDBL_4x1x2x1w(&TX[0], &TZ[0], &TX[0], &TZ[0], &vA24plus, &vC24);

        {
            // Per point: bit 0 selects R[0], bit 1 selects R[1].
            for (int i = 0; i < FP51_LIMBS; i++) {
                TX[1].limb[i] = VMBLEND(rmask, RX[0].limb[i], RX[1].limb[i]);
                TZ[1].limb[i] = VMBLEND(rmask, RZ[0].limb[i], RZ[1].limb[i]);
            }
        }
        {
            // Per point: bit 0 selects R[1], bit 1 selects R[2].
            for (int i = 0; i < FP51_LIMBS; i++) {
                TX[2].limb[i] = VMBLEND(rmask, RX[1].limb[i], RX[2].limb[i]);
                TZ[2].limb[i] = VMBLEND(rmask, RZ[1].limb[i], RZ[2].limb[i]);
            }
        }

        {
            // Swap both coordinates under the same Fp2 lane mask.
            for (int i = 0; i < FP51_LIMBS; i++) {
                __m512i c;

                c = VMXOR(VZERO, rmask, DIFF1aX.limb[i], DIFF1bX.limb[i]);
                DIFF1aX.limb[i] = VXOR(DIFF1aX.limb[i], c);
                DIFF1bX.limb[i] = VXOR(DIFF1bX.limb[i], c);
                c = VMXOR(VZERO, rmask, DIFF1aZ.limb[i], DIFF1bZ.limb[i]);
                DIFF1aZ.limb[i] = VXOR(DIFF1aZ.limb[i], c);
                DIFF1bZ.limb[i] = VXOR(DIFF1bZ.limb[i], c);
            }
        }
        xADD_4x1x2x1w(&TX[1], &TZ[1], &TX[1], &TZ[1],
                      &TX[2], &TZ[2], &DIFF1aX, &DIFF1aZ);
        xADD_4x1x2x1w(&TX[2], &TZ[2], &RX[0], &RZ[0],
                      &RX[2], &RZ[2], &DIFF2aX, &DIFF2aZ);
        {
            // Swap both coordinates under the same Fp2 lane mask.
            for (int i = 0; i < FP51_LIMBS; i++) {
                __m512i c;

                c = VMXOR(VZERO, h0mask, DIFF2aX.limb[i], DIFF2bX.limb[i]);
                DIFF2aX.limb[i] = VXOR(DIFF2aX.limb[i], c);
                DIFF2bX.limb[i] = VXOR(DIFF2bX.limb[i], c);
                c = VMXOR(VZERO, h0mask, DIFF2aZ.limb[i], DIFF2bZ.limb[i]);
                DIFF2aZ.limb[i] = VXOR(DIFF2aZ.limb[i], c);
                DIFF2bZ.limb[i] = VXOR(DIFF2bZ.limb[i], c);
            }
        }

        RX[0] = TX[0]; RZ[0] = TZ[0];
        RX[1] = TX[1]; RZ[1] = TZ[1];
        RX[2] = TX[2]; RZ[2] = TZ[2];
    }

    {
        __mmask8 evenmask = 0;
        __mmask8 oddmask = 0;
        fp8_t outX = RX[1], outZ = RZ[1];

        for (int lane = 0; lane < 4; lane++) {
            evenmask |= (__mmask8)(((k0[lane] ^ 1u) & (l0[lane] ^ 1u)) * 3u << (6 - 2 * lane));
            oddmask |= (__mmask8)((k0[lane] & l0[lane]) * 3u << (6 - 2 * lane));
        }

        // Default output is R1; parity-correct to R0 or R2 when both scalars
        // were shifted by the recoding.
        {
            // Per point: bit 0 selects out, bit 1 selects R[0].
            for (int i = 0; i < FP51_LIMBS; i++) {
                outX.limb[i] = VMBLEND(evenmask, outX.limb[i], RX[0].limb[i]);
                outZ.limb[i] = VMBLEND(evenmask, outZ.limb[i], RZ[0].limb[i]);
            }
        }
        {
            // Per point: bit 0 selects out, bit 1 selects R[2].
            for (int i = 0; i < FP51_LIMBS; i++) {
                outX.limb[i] = VMBLEND(oddmask, outX.limb[i], RX[2].limb[i]);
                outZ.limb[i] = VMBLEND(oddmask, outZ.limb[i], RZ[2].limb[i]);
            }
        }
        // Logical slot i reads physical lanes 6-2i
        // for re and 7-2i for im.
        for (int lane = 0; lane < 4; lane++) {
            const int re_lane = 6 - 2 * lane;
            const int im_lane = re_lane + 1;

            get_channel_8x1w(S[lane].X.re, &outX, re_lane);
            get_channel_8x1w(S[lane].X.im, &outX, im_lane);
            get_channel_8x1w(S[lane].Z.re, &outZ, re_lane);
            get_channel_8x1w(S[lane].Z.im, &outZ, im_lane);
        }
    }

    return 1;
}

// xMUL_4x1x2x1w: independent 4-way scalar multiplication over fp8_t.

// Four independent scalars and projective curve constants. Each scalar points
// to NWORDS_ORDER words. The public kbits bounds all four ladders.
// Each instance occupies one real/imaginary lane pair; swaps select both lanes.
void xMUL_4x1x2x1w(ec_point_51t *P1, ec_point_51t *P2,
                   ec_point_51t *P3, ec_point_51t *P4,
                   const digit_t *const k[4], unsigned kbits,
                   const fp2_vec_t *const A24[4],
                   const fp2_vec_t *const C24[4])
{
    enum { SCALAR_MAXBITS = 64 * NWORDS_ORDER };
    fp8_t R0X, R0Z, R1X, R1Z;
    fp8_t XPQ, ZPQ, A24v, C24v;
    digit_t prev[4] = {0};

    if (kbits > SCALAR_MAXBITS) kbits = SCALAR_MAXBITS;

    for (int i = 0; i < FP51_LIMBS; i++) {
        // R0 = O; R1 = input points.  Each slot is < im | re > in lane pairs.
        R0X.limb[i] = _SET(0, ONE_51[i], 0, ONE_51[i],
                           0, ONE_51[i], 0, ONE_51[i]);
        R0Z.limb[i] = VZERO;

        R1X.limb[i] = _SET(P1->X.im[i], P1->X.re[i],
                           P2->X.im[i], P2->X.re[i],
                           P3->X.im[i], P3->X.re[i],
                           P4->X.im[i], P4->X.re[i]);
        R1Z.limb[i] = _SET(P1->Z.im[i], P1->Z.re[i],
                           P2->Z.im[i], P2->Z.re[i],
                           P3->Z.im[i], P3->Z.re[i],
                           P4->Z.im[i], P4->Z.re[i]);

        A24v.limb[i] = _SET(A24[0]->im[i], A24[0]->re[i],
                            A24[1]->im[i], A24[1]->re[i],
                            A24[2]->im[i], A24[2]->re[i],
                            A24[3]->im[i], A24[3]->re[i]);
        C24v.limb[i] = _SET(C24[0]->im[i], C24[0]->re[i],
                            C24[1]->im[i], C24[1]->re[i],
                            C24[2]->im[i], C24[2]->re[i],
                            C24[3]->im[i], C24[3]->re[i]);
    }

    XPQ = R1X;
    ZPQ = R1Z;

    for (int bit_index = (int)kbits - 1; bit_index >= 0; bit_index--) {
        __mmask8 smask = 0;
        for (int lane = 0; lane < 4; lane++) {
            digit_t bit = (k[lane][bit_index >> 6] >> (bit_index & 63)) & 1;
            smask |= (__mmask8)((bit ^ prev[lane]) * 3u << (6 - 2*lane));
            prev[lane] = bit;
        }

        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i c;

            c = VMXOR(VZERO, smask, R0X.limb[i], R1X.limb[i]);
            R0X.limb[i] = VXOR(R0X.limb[i], c);
            R1X.limb[i] = VXOR(R1X.limb[i], c);
            c = VMXOR(VZERO, smask, R0Z.limb[i], R1Z.limb[i]);
            R0Z.limb[i] = VXOR(R0Z.limb[i], c);
            R1Z.limb[i] = VXOR(R1Z.limb[i], c);
        }

        xDBLADD_4x1x2x1w(&R0X, &R0Z, &R1X, &R1Z, &XPQ, &ZPQ, &A24v, &C24v);

    }

    {
        __mmask8 smask = 0;
        for (int lane = 0; lane < 4; lane++) {
            smask |= (__mmask8)(prev[lane] * 3u << (6 - 2*lane));
        }

        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i c;

            c = VMXOR(VZERO, smask, R0X.limb[i], R1X.limb[i]);
            R0X.limb[i] = VXOR(R0X.limb[i], c);
            R1X.limb[i] = VXOR(R1X.limb[i], c);
            c = VMXOR(VZERO, smask, R0Z.limb[i], R1Z.limb[i]);
            R0Z.limb[i] = VXOR(R0Z.limb[i], c);
            R1Z.limb[i] = VXOR(R1Z.limb[i], c);
        }
    }

    get_channel_8x1w(P1->X.re, &R0X, 6);
    get_channel_8x1w(P1->X.im, &R0X, 7);
    get_channel_8x1w(P1->Z.re, &R0Z, 6);
    get_channel_8x1w(P1->Z.im, &R0Z, 7);
    get_channel_8x1w(P2->X.re, &R0X, 4);
    get_channel_8x1w(P2->X.im, &R0X, 5);
    get_channel_8x1w(P2->Z.re, &R0Z, 4);
    get_channel_8x1w(P2->Z.im, &R0Z, 5);
    get_channel_8x1w(P3->X.re, &R0X, 2);
    get_channel_8x1w(P3->X.im, &R0X, 3);
    get_channel_8x1w(P3->Z.re, &R0Z, 2);
    get_channel_8x1w(P3->Z.im, &R0Z, 3);
    get_channel_8x1w(P4->X.re, &R0X, 0);
    get_channel_8x1w(P4->X.im, &R0X, 1);
    get_channel_8x1w(P4->Z.re, &R0Z, 0);
    get_channel_8x1w(P4->Z.im, &R0Z, 1);
}

// xMULv3_4x1x2x1w: compute 4 x-only ladder outputs and their successors.

// Slots 0/1 use (A24,C24), slots 2/3 use (_A24,_C24); slots 0/2 use w1,
// slots 1/3 use w2.  R0 holds x([s]P), and R1 holds x([s+1]P).
// Coordinates use the fp8_t 4x2x1w layout:
//   lanes 7..0 = < P0.im | P0.re | P1.im | P1.re | P2.im | P2.re | P3.im | P3.re >.
void xMULv3_4x1x2x1w(ec_point_51t *Q1, ec_point_51t *Q2,
                     ec_point_51t *Q3, ec_point_51t *Q4,
                     ec_point_51t *Q1p, ec_point_51t *Q2p,
                     ec_point_51t *Q3p, ec_point_51t *Q4p,
                     const ec_point_51t *P1, const ec_point_51t *P2,
                     const ec_point_51t *P3, const ec_point_51t *P4,
                     const digit_t w1[NWORDS_ORDER], const digit_t w2[NWORDS_ORDER],
                     unsigned kbits,
                     const fp2_vec_t *A24, const fp2_vec_t *_A24,
                     const fp2_vec_t *C24, const fp2_vec_t *_C24)
{
    enum { SCALAR_MAXBITS = 64 * NWORDS_ORDER };
    fp8_t R0X, R0Z, R1X, R1Z;
    fp8_t XPQ, ZPQ, A24v, C24v;
    digit_t prev1 = 0, prev2 = 0;

    if (kbits > SCALAR_MAXBITS) kbits = SCALAR_MAXBITS;

    for (int i = 0; i < FP51_LIMBS; i++) {
        // R0 = O; R1 = input points.  Each slot is < im | re > in lane pairs.
        R0X.limb[i] = _SET(0, ONE_51[i], 0, ONE_51[i],
                           0, ONE_51[i], 0, ONE_51[i]);
        R0Z.limb[i] = VZERO;

        R1X.limb[i] = _SET(P1->X.im[i], P1->X.re[i],
                           P2->X.im[i], P2->X.re[i],
                           P3->X.im[i], P3->X.re[i],
                           P4->X.im[i], P4->X.re[i]);
        R1Z.limb[i] = _SET(P1->Z.im[i], P1->Z.re[i],
                           P2->Z.im[i], P2->Z.re[i],
                           P3->Z.im[i], P3->Z.re[i],
                           P4->Z.im[i], P4->Z.re[i]);

        A24v.limb[i] = _SET(A24->im[i], A24->re[i],
                            A24->im[i], A24->re[i],
                            _A24->im[i], _A24->re[i],
                            _A24->im[i], _A24->re[i]);
        C24v.limb[i] = _SET(C24->im[i], C24->re[i],
                            C24->im[i], C24->re[i],
                            _C24->im[i], _C24->re[i],
                            _C24->im[i], _C24->re[i]);
    }

    XPQ = R1X;
    ZPQ = R1Z;

    for (int bit_index = (int)kbits - 1; bit_index >= 0; bit_index--) {
        digit_t bit1 = ((w1[bit_index >> 6] >> (bit_index & 63)) & 1u);
        digit_t bit2 = ((w2[bit_index >> 6] >> (bit_index & 63)) & 1u);
        digit_t swap1 = bit1 ^ prev1;
        digit_t swap2 = bit2 ^ prev2;
        const __mmask8 m1 = ((__mmask8)(0 - (swap1 & 1))) & 0xCC;
        const __mmask8 m2 = ((__mmask8)(0 - (swap2 & 1))) & 0x33;
        const __mmask8 smask = m1 | m2;

        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i c;

            c = VMXOR(VZERO, smask, R0X.limb[i], R1X.limb[i]);
            R0X.limb[i] = VXOR(R0X.limb[i], c);
            R1X.limb[i] = VXOR(R1X.limb[i], c);
            c = VMXOR(VZERO, smask, R0Z.limb[i], R1Z.limb[i]);
            R0Z.limb[i] = VXOR(R0Z.limb[i], c);
            R1Z.limb[i] = VXOR(R1Z.limb[i], c);
        }

        xDBLADD_4x1x2x1w(&R0X, &R0Z, &R1X, &R1Z, &XPQ, &ZPQ, &A24v, &C24v);

        prev1 = bit1;
        prev2 = bit2;
    }

    {
        const __mmask8 m1 = ((__mmask8)(0 - (prev1 & 1))) & 0xCC;
        const __mmask8 m2 = ((__mmask8)(0 - (prev2 & 1))) & 0x33;
        const __mmask8 smask = m1 | m2;

        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i c;

            c = VMXOR(VZERO, smask, R0X.limb[i], R1X.limb[i]);
            R0X.limb[i] = VXOR(R0X.limb[i], c);
            R1X.limb[i] = VXOR(R1X.limb[i], c);
            c = VMXOR(VZERO, smask, R0Z.limb[i], R1Z.limb[i]);
            R0Z.limb[i] = VXOR(R0Z.limb[i], c);
            R1Z.limb[i] = VXOR(R1Z.limb[i], c);
        }
    }

    get_channel_8x1w(Q1->X.re, &R0X, 6);
    get_channel_8x1w(Q1->X.im, &R0X, 7);
    get_channel_8x1w(Q1->Z.re, &R0Z, 6);
    get_channel_8x1w(Q1->Z.im, &R0Z, 7);
    get_channel_8x1w(Q2->X.re, &R0X, 4);
    get_channel_8x1w(Q2->X.im, &R0X, 5);
    get_channel_8x1w(Q2->Z.re, &R0Z, 4);
    get_channel_8x1w(Q2->Z.im, &R0Z, 5);
    get_channel_8x1w(Q3->X.re, &R0X, 2);
    get_channel_8x1w(Q3->X.im, &R0X, 3);
    get_channel_8x1w(Q3->Z.re, &R0Z, 2);
    get_channel_8x1w(Q3->Z.im, &R0Z, 3);
    get_channel_8x1w(Q4->X.re, &R0X, 0);
    get_channel_8x1w(Q4->X.im, &R0X, 1);
    get_channel_8x1w(Q4->Z.re, &R0Z, 0);
    get_channel_8x1w(Q4->Z.im, &R0Z, 1);

    get_channel_8x1w(Q1p->X.re, &R1X, 6);
    get_channel_8x1w(Q1p->X.im, &R1X, 7);
    get_channel_8x1w(Q1p->Z.re, &R1Z, 6);
    get_channel_8x1w(Q1p->Z.im, &R1Z, 7);
    get_channel_8x1w(Q2p->X.re, &R1X, 4);
    get_channel_8x1w(Q2p->X.im, &R1X, 5);
    get_channel_8x1w(Q2p->Z.re, &R1Z, 4);
    get_channel_8x1w(Q2p->Z.im, &R1Z, 5);
    get_channel_8x1w(Q3p->X.re, &R1X, 2);
    get_channel_8x1w(Q3p->X.im, &R1X, 3);
    get_channel_8x1w(Q3p->Z.re, &R1Z, 2);
    get_channel_8x1w(Q3p->Z.im, &R1Z, 3);
    get_channel_8x1w(Q4p->X.re, &R1X, 0);
    get_channel_8x1w(Q4p->X.im, &R1X, 1);
    get_channel_8x1w(Q4p->Z.re, &R1Z, 0);
    get_channel_8x1w(Q4p->Z.im, &R1Z, 1);
}

// lift_point_from_y_and_next_4x2x1w: Okeya-Sakurai y-recovery for four lanes.

// INPUT  xP/yP/xS/zS/xSp/zSp/A:
//   lanes 7..0 = < P0.im | P0.re | P1.im | P1.re | P2.im | P2.re | P3.im | P3.re >.
//   xS/zS is x([s]P), xSp/zSp is x([s+1]P), and A is the affine Montgomery A
//   coefficient.  Each lane must have nonzero zS and zSp.
// OUTPUT SX/SY/SZ:
//   Jacobian coordinates for [s]P in the same 4x2x1w layout.
void
lift_point_from_y_and_next_4x2x1w(fp8_t *SX,
                                  fp8_t *SY,
                                  fp8_t *SZ,
                                  const fp8_t *xP,
                                  const fp8_t *yP,
                                  const fp8_t *xS,
                                  const fp8_t *zS,
                                  const fp8_t *xSp,
                                  const fp8_t *zSp,
                                  const fp8_t *A)
{
    fp8_t t1, t2, t3, t4;

    fp2_mul_4x2x1w(&t1, xP, zS);          // t1 = xP*zS [2p]
    mp_add8x1w(&t2, xS, &t1);     // t2 = xS + xP*zS [4p], consumed by later mul
    mp_subadd8x1w(&t3, xS, &t1, P51_X2);   // t3 = xS - xP*zS [4p], consumed by sqr
    fp2_sqr4p_4x2x1w(&t3, &t3);             // t3 = (xS - xP*zS)^2 [3p], followed by a 3p x 2p product
    fp2_mul_4x2x1w(&t3, &t3, xSp);        // t3 = xSp*(xS - xP*zS)^2 [2p]

    mp_add8x1w(&t1, A, A);        // t1 = 2A [4p], consumed by mul
    fp2_mul_4x2x1w(&t1, &t1, zS);         // t1 = 2A*zS [2p]
    mp_add8x1w(&t2, &t2, &t1);    // t2 = xS + xP*zS + 2A*zS [6p], consumed by mul
    fp2_mul_4x2x1w(&t4, xP, xS);          // t4 = xP*xS [2p]
    mp_add8x1w(&t4, &t4, zS);     // t4 = xP*xS + zS [4p], consumed by mul
    fp2_mul_4x2x1w(&t2, &t2, &t4);        // t2 = (xS + xP*zS + 2A*zS)*(xP*xS + zS) [3p]
    fp2_mul_4x2x1w(&t1, &t1, zS);         // t1 = 2A*zS^2 [2p]
    mp_subadd8x1w(&t2, &t2, &t1, P51_X2);  // t2 = t2 - 2A*zS^2+2p [5p], consumed by mul
    fp2_mul_4x2x1w(&t2, &t2, zSp);        // t2 = zSp*(t2 - 2A*zS^2) [2p]
    mp_subadd8x1w(SY, &t2, &t3, P51_X2);   // SY = raw recovered y numerator [4p], consumed by mul

    mp_add8x1w(&t1, yP, yP);      // t1 = 2*yP [4p], consumed by mul
    fp2_mul_4x2x1w(&t1, &t1, zS);         // t1 = 2*yP*zS [2p]
    fp2_mul_4x2x1w(&t1, &t1, zSp);        // t1 = 2*yP*zS*zSp [2p]
    fp2_mul_4x2x1w(SX, xS, &t1);          // SX = xS*(2*yP*zS*zSp) [2p]
    fp2_mul_4x2x1w(SZ, zS, &t1);          // SZ = zS*(2*yP*zS*zSp) [2p]

    fp2_sqr2p_4x2x1w(&t1, SZ);              // t1 = SZ^2 [2p]
    fp2_mul_4x2x1w(SY, SY, &t1);          // SY = SY*SZ^2 [2p]
    fp2_mul_4x2x1w(SX, SX, SZ);           // SX = SX*SZ [2p]
}

// recover_y_from_p_and_pmQ_2x4x1w: Okeya-Sakurai basis y-recovery for two lanes.

// INPUT xP/inv_2yP/xQ/xPmQ/A:
//   2x4x1w active lanes are lane0=re0, lane2=im0, lane4=re1, lane6=im1.
//   xP/yP is affine P, xQ is affine Q, xPmQ is affine x(P-Q), A is affine
//   Montgomery A, and inv_2yP is 1/(2*yP).
// OUTPUT yQ:
//   affine y-coordinate of Q in the same 2x4x1w layout.
void
recover_y_from_p_and_pmQ_2x4x1w(fp8_t *yQ,
                                const fp8_t *xP,
                                const fp8_t *inv_2yP,
                                const fp8_t *xQ,
                                const fp8_t *xPmQ,
                                const fp8_t *A)
{
    fp8_t v1, v2, v3, v4, one;

    for (int i = 0; i < FP51_LIMBS; i++) {
        one.limb[i] = _SET(0, 0, 0, ONE_51[i],
                           0, 0, 0, ONE_51[i]);
    }

    mp_add8x1w(&v2, xQ, xP);                  // xQ+xP <4p.
    mp_subadd8x1w(&v3, xQ, xP, P51_X2);     // xQ-xP+2p <4p.
    fp2_sqr_2x4x1w(&v3, &v3);               // Raw square <4p.
    fp2_mul_2x4x1w(&v3, &v3, xPmQ);         // Raw product <4p; 4p-by-2p factors.

    mp_add8x1w(&v1, A, A);                   // 2A <4p, reused in the difference.
    mp_add8x1w(&v2, &v2, &v1);              // xQ+xP+2A <8p.
    fp2_mul_2x4x1w(&v4, xP, xQ);
    /* The next product needs 8p-by-3p factors, so contract before adding one. */
    fp_condsub_8x1w(&v4, &v4, P51_X2);
    mp_add8x1w(&v4, &v4, &one);             // xP*xQ+1 <3p.
    fp2_mul_2x4x1w(&v2, &v2, &v4);          // Raw product <4p; 24p^2 < pR.
    mp_subadd8x1w(&v2, &v2, &v1, P51_X4); // v2-2A+4p <8p.
    mp_subadd8x1w(&v2, &v3, &v2, P51_X8);  // Numerator <12p.
    fp2_mul_2x4x1w(yQ, &v2, inv_2yP);        // 12p-by-2p factors; raw result <4p.
    /* The affine output joins curve coordinates with the public 2p bound. */
    fp_condsub_8x1w(yQ, yQ, P51_X2);
}

// 8x1x1x1-way curve/isogeny arithmetic.
// NOTE: 8x1x1x1-way means each function performs 8 point/isogeny operations
// 8x1x1x1-way 3-isogeny
void xADD_8x1x1x1w(vpoint_proj_t *P,const vpoint_proj_t *Q,const vfp2_t *XPQ, const vfp2_t *ZPQ){
  vfp2_t t0,t1,t2;
  mp2_add_8x1x1w(&t0,&P->X,&P->Z);      // t0 = XP + ZP [4p], consumed by mul
  mp2_subadd2p_8x1x1w(&t1,&Q->X,&Q->Z);    // t1 = XQ - ZQ [4p], consumed by mul
  fp2_mul_8x1x1w(&t0,&t0,&t1);          // t0 = (XP + ZP)*(XQ - ZQ)
  mp2_subadd2p_8x1x1w(&t1,&P->X,&P->Z);    // t1 = XP - ZP [4p], consumed by mul
  mp2_add_8x1x1w(&t2,&Q->X,&Q->Z);      // t2 = XQ + ZQ [4p], consumed by mul
  fp2_mul_8x1x1w(&t1,&t1,&t2);          // t1 = (XP - ZP)*(XQ + ZQ)
  mp2_add_8x1x1w(&P->X,&t0,&t1);        // X(P+Q) pre-square [6p]
  mp2_subadd4p_8x1x1w(&P->Z,&t0,&t1);      // Z(P+Q) pre-square [7p], +4p keeps the difference nonnegative
  fp2_sqr_8x1x1w(&P->X,&P->X);              // X(P+Q) = [ (XP + ZP)*(XQ - ZQ) + (XP - ZP)*(XQ + ZQ) ]^2
  fp2_sqr_8x1x1w(&P->Z,&P->Z);              // Z(P+Q) = [ (XP + ZP)*(XQ - ZQ) - (XP - ZP)*(XQ + ZQ) ]^2
  /* Raw S8 is <(1+144/(R/p))p; multiplying by <2p returns below 2p. */
  fp2_mul_8x1x1w(&P->X,&P->X, ZPQ);     // X(P+Q) = [ ... ]^2 * ZPQ
  fp2_mul_8x1x1w(&P->Z,&P->Z, XPQ);     // Z(P+Q) = [ ... ]^2 * XPQ
}
void xDBL_8x1x1x1w(const vpoint_proj_t *P, vpoint_proj_t *Q, const vfp2_t *A24plus, const vfp2_t *C24)
{
  vfp2_t t0, t1;
  mp2_subadd2p_8x1x1w(&t0, &P->X, &P->Z); // t0 = X1-Z1 [4p], consumed by sqr
  mp2_add_8x1x1w(&t1, &P->X, &P->Z);   // t1 = X1+Z1 [4p], consumed by sqr
  fp2_sqr4p_8x1x1w(&t0, &t0);                  // t0 = (X1-Z1)^2
  /* The later +2p difference subtracts t0, so t0 must be below 2p. */
  fp_condsub_8x1w(&t0.re, &t0.re, P51_X2);
  fp_condsub_8x1w(&t0.im, &t0.im, P51_X2);
  fp2_sqr4p_8x1x1w(&t1, &t1);                  // t1 = (X1+Z1)^2 [3p]
  fp2_mul_8x1x1w(&Q->Z, C24, &t0);           // Z2 = C24*(X1-Z1)^2
  fp2_mul_8x1x1w(&Q->X, &t1, &Q->Z);          // X2 = C24*(X1-Z1)^2*(X1+Z1)^2
  mp2_subadd2p_8x1x1w(&t1, &t1, &t0);     // t1 = (X1+Z1)^2 [3p]-(X1-Z1)^2 [4p], consumed by mul
  fp2_mul_8x1x1w(&t0, A24plus, &t1);         // t0 = A24plus*[(X1+Z1)^2-(X1-Z1)^2]
  mp2_add_8x1x1w(&Q->Z, &Q->Z, &t0);    // Z2 pre-mul [4p]
  /* The raw plus-square u has u.im<ip and u.re+u.im<2ip,
   * i=1+32/(R/p). With v<2p and d=u-v+2p, the final imaginary numerator
   * is <(i+2)*(6+2*(2i+4)/(R/p))*p^2<27.459p^2<pR. */
  fp2_mul_8x1x1w(&Q->Z, &Q->Z, &t1); // Z2 = (A24plus*d+C24*v)*d, naturally <2p.
}

void
xDBL_E0_8x1x1x1w(const vpoint_proj_t *P, vpoint_proj_t *Q)
{
    vfp2_t u, v, d, sum, twice;

    /* X,Z<2p; the raw plus-square u<(1+36/(R/p))p<2.304p. */
    mp2_add_8x1x1w(&u, &P->X, &P->Z);
    mp2_subadd2p_8x1x1w(&v, &P->X, &P->Z);
    fp2_sqr4p_8x1x1w(&u, &u);
    fp2_sqr4p_8x1x1w(&v, &v);
    /* Retain raw v; +4p makes d nonnegative. Recover only Q.Z.im. */
    mp2_subadd4p_8x1x1w(&d, &u, &v);
    mp2_add_8x1x1w(&sum, &u, &v);
    mp2_add_8x1x1w(&twice, &v, &v);

    /* Put r=1+36/rho, i=1+32/rho. Q.X is naturally <2p.
     * In Q.Z, each signed real product is <=(r+2)^2p^2<pR;
     * the imaginary numerator is <[2ri+4(r+i)+4r]p^2<2pR.
     * Q.Z.im<3p therefore needs only one subtraction of p. */
    fp2_mul_8x1x1w(&Q->X, &u, &twice);
    fp2_mul_8x1x1w(&Q->Z, &d, &sum);
    fp_condsub_8x1w(&Q->Z.im, &Q->Z.im, P51);
}

// Vectorized Helpers for xDBLMUL

static void vec_select_point_8x1x1x1w(vpoint_proj_t *out, const vpoint_proj_t *in1, const vpoint_proj_t *in2, __mmask8 mask)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        out->X.re.limb[i] = VMBLEND(mask, in1->X.re.limb[i], in2->X.re.limb[i]);
        out->X.im.limb[i] = VMBLEND(mask, in1->X.im.limb[i], in2->X.im.limb[i]);
        out->Z.re.limb[i] = VMBLEND(mask, in1->Z.re.limb[i], in2->Z.re.limb[i]);
        out->Z.im.limb[i] = VMBLEND(mask, in1->Z.im.limb[i], in2->Z.im.limb[i]);
    }
}

static void vec_swap_points_8x1x1x1w(vpoint_proj_t *P, vpoint_proj_t *Q, __mmask8 mask)
{
    __m512i tmp;
    for (int i = 0; i < FP51_LIMBS; i++) {
        // Swap X.re
        tmp = P->X.re.limb[i];
        P->X.re.limb[i] = VMBLEND(mask, tmp, Q->X.re.limb[i]);
        Q->X.re.limb[i] = VMBLEND(mask, Q->X.re.limb[i], tmp);
        // Swap X.im
        tmp = P->X.im.limb[i];
        P->X.im.limb[i] = VMBLEND(mask, tmp, Q->X.im.limb[i]);
        Q->X.im.limb[i] = VMBLEND(mask, Q->X.im.limb[i], tmp);
        // Swap Z.re
        tmp = P->Z.re.limb[i];
        P->Z.re.limb[i] = VMBLEND(mask, tmp, Q->Z.re.limb[i]);
        Q->Z.re.limb[i] = VMBLEND(mask, Q->Z.re.limb[i], tmp);
        // Swap Z.im
        tmp = P->Z.im.limb[i];
        P->Z.im.limb[i] = VMBLEND(mask, tmp, Q->Z.im.limb[i]);
        Q->Z.im.limb[i] = VMBLEND(mask, Q->Z.im.limb[i], tmp);
    }
}

int
xDBLMUL_2x4x1x1w_prepare(ec_point_51t P_norm[2],
                         ec_point_51t Q_norm[2],
                         ec_point_51t PpQ_norm[2],
                         ec_point_51t PmQ_norm[2],
                         fp2_vec_t A_affine[2],
                         const ec_point_51t P[2],
                         const ec_point_51t Q[2],
                         const ec_point_51t PmQ[2],
                         const fp2_vec_t A24plus[2],
                         const fp2_vec_t C24[2])
{
    ec_point_51t PpQ[2];
    fp2_t inv[10], two, a;

    for (int lane = 0; lane < 2; lane++) {
        if (fp2_iszero_raw(&P[lane].X) || fp2_iszero_raw(&P[lane].Z) ||
            fp2_iszero_raw(&Q[lane].X) || fp2_iszero_raw(&Q[lane].Z) ||
            fp2_iszero_raw(&PmQ[lane].X) || fp2_iszero_raw(&PmQ[lane].Z) ||
            fp2_iszero_raw(&C24[lane])) {
            return 0;
        }
    }

    if (!xADD_2x2x2x1w(&PpQ[0], &PpQ[1],
                          &P[0], &Q[0], &PmQ[0],
                              &P[1], &Q[1], &PmQ[1])) {
        return 0;
    }

    for (int lane = 0; lane < 2; lane++) {
        fp2_51to64(&inv[5 * lane + 0], &P[lane].Z);
        fp2_51to64(&inv[5 * lane + 1], &Q[lane].Z);
        fp2_51to64(&inv[5 * lane + 2], &PpQ[lane].Z);
        fp2_51to64(&inv[5 * lane + 3], &PmQ[lane].Z);
        fp2_51to64(&inv[5 * lane + 4], &C24[lane]);
    }

    fp2_batched_inv(inv, 10);
    fp2_set_one(&two);
    fp2_add(&two, &two, &two);

    for (int lane = 0; lane < 2; lane++) {
        {
            fp2_t x;
            fp2_51to64(&x, &P[lane].X);
            fp2_mul(&x, &x, &inv[5 * lane + 0]);
            fp2_64to51(&P_norm[lane].X, &x);
            memcpy(P_norm[lane].Z.re, ONE_51, sizeof(P_norm[lane].Z.re));
            memset(P_norm[lane].Z.im, 0, sizeof(P_norm[lane].Z.im));
        }
        {
            fp2_t x;
            fp2_51to64(&x, &Q[lane].X);
            fp2_mul(&x, &x, &inv[5 * lane + 1]);
            fp2_64to51(&Q_norm[lane].X, &x);
            memcpy(Q_norm[lane].Z.re, ONE_51, sizeof(Q_norm[lane].Z.re));
            memset(Q_norm[lane].Z.im, 0, sizeof(Q_norm[lane].Z.im));
        }
        {
            fp2_t x;
            fp2_51to64(&x, &PpQ[lane].X);
            fp2_mul(&x, &x, &inv[5 * lane + 2]);
            fp2_64to51(&PpQ_norm[lane].X, &x);
            memcpy(PpQ_norm[lane].Z.re, ONE_51, sizeof(PpQ_norm[lane].Z.re));
            memset(PpQ_norm[lane].Z.im, 0, sizeof(PpQ_norm[lane].Z.im));
        }
        {
            fp2_t x;
            fp2_51to64(&x, &PmQ[lane].X);
            fp2_mul(&x, &x, &inv[5 * lane + 3]);
            fp2_64to51(&PmQ_norm[lane].X, &x);
            memcpy(PmQ_norm[lane].Z.re, ONE_51, sizeof(PmQ_norm[lane].Z.re));
            memset(PmQ_norm[lane].Z.im, 0, sizeof(PmQ_norm[lane].Z.im));
        }
        fp2_51to64(&a, &A24plus[lane]);
        fp2_mul(&a, &a, &inv[5 * lane + 4]);
        fp2_add(&a, &a, &a);
        fp2_add(&a, &a, &a);
        fp2_sub(&a, &a, &two);
        fp2_64to51(&A_affine[lane], &a);
    }

    return 1;
}

int
xDBLMUL_1x4x2x1w_package(xdbmul_1x4x2x1w_package_t *pack,
                         const ec_point_51t *P_norm,
                         const digit_t k[NWORDS_ORDER],
                         const ec_point_51t *Q_norm,
                         const digit_t l[NWORDS_ORDER],
                         const ec_point_51t *PpQ_norm,
                         const ec_point_51t *PmQ_norm,
                         unsigned kbits,
                         const fp2_vec_t *A_affine)
{
    uint8_t sigma[2] = { 0 };
    ec_point_51t __attribute__((aligned(64))) R0, R1, B2, S0, T;

    memset(pack, 0, sizeof(*pack));
    if (kbits > (64 * NWORDS_ORDER)) {
        kbits = (64 * NWORDS_ORDER);
    }
    pack->bits = kbits;
    if (kbits == 0) {
        {
            memcpy(pack->small_output.X.re, ONE_51, sizeof(pack->small_output.X.re));
            memset(pack->small_output.X.im, 0, sizeof(pack->small_output.X.im));
            pack->small_output.Z = (fp2_vec_t){0};
        }
        return 1;
    }
    if (kbits == 1) {
        if (fp2_iszero_raw(&PmQ_norm->Z)) {
            return 0;
        }
        const unsigned bitk = (unsigned)(k[0] & 1u);
        const unsigned bitl = (unsigned)(l[0] & 1u);
        uint32_t ctl;

        memcpy(pack->small_output.X.re, ONE_51, sizeof(pack->small_output.X.re));
        memset(pack->small_output.X.im, 0, sizeof(pack->small_output.X.im));
        pack->small_output.Z = (fp2_vec_t){0};
        /* Select O, P, Q or P-Q with the original one-bit masks. */
        ctl = (uint32_t)0 - bitk;
        fp2_vec_select(&pack->small_output.X, &pack->small_output.X, &P_norm->X, ctl);
        fp2_vec_select(&pack->small_output.Z, &pack->small_output.Z, &P_norm->Z, ctl);
        ctl = (uint32_t)0 - ((bitk ^ 1u) & bitl);
        fp2_vec_select(&pack->small_output.X, &pack->small_output.X, &Q_norm->X, ctl);
        fp2_vec_select(&pack->small_output.Z, &pack->small_output.Z, &Q_norm->Z, ctl);
        ctl = (uint32_t)0 - (bitk & bitl);
        fp2_vec_select(&pack->small_output.X, &pack->small_output.X, &PmQ_norm->X, ctl);
        fp2_vec_select(&pack->small_output.Z, &pack->small_output.Z, &PmQ_norm->Z, ctl);
        return 1;
    }
    if (fp2_iszero_raw(&P_norm->X) || fp2_iszero_raw(&P_norm->Z) ||
        fp2_iszero_raw(&Q_norm->X) || fp2_iszero_raw(&Q_norm->Z) ||
        fp2_iszero_raw(&PpQ_norm->X) || fp2_iszero_raw(&PpQ_norm->Z) ||
        fp2_iszero_raw(&PmQ_norm->X) || fp2_iszero_raw(&PmQ_norm->Z)) {
        return 0;
    }

    scalar_recode(pack->r_table, sigma, &pack->k0, &pack->l0, k, l, kbits);
    // Package the first M0 boundary for the fused schedule:
    //   R0 = O, R1/R2 = P,Q ordered by sigma0, R2 is represented by P+Q.
    // XD1 toggles between the R1/R2 x-differences; XD2 toggles P+Q/P-Q.
    {
        memcpy(R0.X.re, ONE_51, sizeof(R0.X.re));
        memset(R0.X.im, 0, sizeof(R0.X.im));
        R0.Z = (fp2_vec_t){0};
    }
    {
        const uint32_t ctl = (uint32_t)0 - (uint32_t)((sigma[0]) & 1u);

        // (sigma[0]) = 0 selects (P_norm); (sigma[0]) = 1 selects (Q_norm).
        fp2_vec_select(&R1.X, &P_norm->X, &Q_norm->X, ctl);
        fp2_vec_select(&R1.Z, &P_norm->Z, &Q_norm->Z, ctl);
    }
    {
        const uint32_t ctl = (uint32_t)0 - (uint32_t)((sigma[0]) & 1u);

        // (sigma[0]) = 0 selects (Q_norm); (sigma[0]) = 1 selects (P_norm).
        fp2_vec_select(&B2.X, &Q_norm->X, &P_norm->X, ctl);
        fp2_vec_select(&B2.Z, &Q_norm->Z, &P_norm->Z, ctl);
    }

    pack->XD1[0] = R1.X;
    pack->XD1[1] = B2.X;
    pack->XD2[0] = PpQ_norm->X;
    pack->XD2[1] = PmQ_norm->X;
    pack->A_affine = *A_affine;
    pack->P_norm = *P_norm;
    pack->Q_norm = *Q_norm;
    pack->PmQ_norm = *PmQ_norm;
    memcpy(pack->k, k, sizeof(pack->k));
    memcpy(pack->l, l, sizeof(pack->l));

    {
        const uint8_t b1 = pack->r_table[2 * (kbits - 1u) + 1];

        {
            const uint32_t ctl = (uint32_t)0 - (uint32_t)((b1) & 1u);

            // (b1) = 0 selects &R0; (b1) = 1 selects (PpQ_norm).
            fp2_vec_select(&S0.X, &R0.X, &PpQ_norm->X, ctl);
            fp2_vec_select(&S0.Z, &R0.Z, &PpQ_norm->Z, ctl);
        }
        {
            const uint32_t ctl = (uint32_t)0 - (uint32_t)((b1) & 1u);

            // (b1) = 0 selects (PpQ_norm); (b1) = 1 selects &R0.
            fp2_vec_select(&T.X, &PpQ_norm->X, &R0.X, ctl);
            fp2_vec_select(&T.Z, &PpQ_norm->Z, &R0.Z, ctl);
        }
    }
    // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
    for (int i = 0; i < FP51_LIMBS; i++) {
        pack->M0_L.limb[i] = VSET(S0.X.im[i], S0.X.re[i],
                                  S0.Z.im[i], S0.Z.re[i],
                                  S0.X.im[i], S0.X.re[i],
                                  S0.Z.im[i], S0.Z.re[i]);
    }
    // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
    for (int i = 0; i < FP51_LIMBS; i++) {
        pack->M0_R.limb[i] = VSET(R1.X.im[i], R1.X.re[i],
                                  R1.Z.im[i], R1.Z.re[i],
                                  T.X.im[i], T.X.re[i],
                                  T.Z.im[i], T.Z.re[i]);
    }

    return 1;
}

int
xDBLMUL_1x4x2x1w_prepare(xdbmul_1x4x2x1w_package_t *pack,
                         const ec_point_51t *P,
                         const digit_t k[NWORDS_ORDER],
                         const ec_point_51t *Q,
                         const digit_t l[NWORDS_ORDER],
                         const ec_point_51t *PmQ,
                         unsigned kbits,
                         const fp2_vec_t *A24plus,
                         const fp2_vec_t *C24)
{
    ec_point_51t PpQ, PpQ_dummy, P_norm, Q_norm, PpQ_norm, PmQ_norm;
    fp2_vec_t A_affine;
    fp2_t inv[5], two, a;

    if (fp2_iszero_raw(&P->X) || fp2_iszero_raw(&P->Z) ||
        fp2_iszero_raw(&Q->X) || fp2_iszero_raw(&Q->Z) ||
        fp2_iszero_raw(&PmQ->X) || fp2_iszero_raw(&PmQ->Z) ||
        fp2_iszero_raw(C24)) {
        return 0;
    }

    if (!xADD_2x2x2x1w(&PpQ, &PpQ_dummy, P, Q, PmQ, P, Q, PmQ)) {
        return 0;
    }

    fp2_51to64(&inv[0], &P->Z);
    fp2_51to64(&inv[1], &Q->Z);
    fp2_51to64(&inv[2], &PpQ.Z);
    fp2_51to64(&inv[3], &PmQ->Z);
    fp2_51to64(&inv[4], C24);
    fp2_batched_inv(inv, 5);

    {
        fp2_t x;
        fp2_51to64(&x, &P->X);
        fp2_mul(&x, &x, &inv[0]);
        fp2_64to51(&P_norm.X, &x);
        memcpy(P_norm.Z.re, ONE_51, sizeof(P_norm.Z.re));
        memset(P_norm.Z.im, 0, sizeof(P_norm.Z.im));
    }
    {
        fp2_t x;
        fp2_51to64(&x, &Q->X);
        fp2_mul(&x, &x, &inv[1]);
        fp2_64to51(&Q_norm.X, &x);
        memcpy(Q_norm.Z.re, ONE_51, sizeof(Q_norm.Z.re));
        memset(Q_norm.Z.im, 0, sizeof(Q_norm.Z.im));
    }
    {
        fp2_t x;
        fp2_51to64(&x, &PpQ.X);
        fp2_mul(&x, &x, &inv[2]);
        fp2_64to51(&PpQ_norm.X, &x);
        memcpy(PpQ_norm.Z.re, ONE_51, sizeof(PpQ_norm.Z.re));
        memset(PpQ_norm.Z.im, 0, sizeof(PpQ_norm.Z.im));
    }
    {
        fp2_t x;
        fp2_51to64(&x, &PmQ->X);
        fp2_mul(&x, &x, &inv[3]);
        fp2_64to51(&PmQ_norm.X, &x);
        memcpy(PmQ_norm.Z.re, ONE_51, sizeof(PmQ_norm.Z.re));
        memset(PmQ_norm.Z.im, 0, sizeof(PmQ_norm.Z.im));
    }

    fp2_set_one(&two);
    fp2_add(&two, &two, &two);
    fp2_51to64(&a, A24plus);
    fp2_mul(&a, &a, &inv[4]);
    fp2_add(&a, &a, &a);
    fp2_add(&a, &a, &a);
    fp2_sub(&a, &a, &two);
    fp2_64to51(&A_affine, &a);

    return xDBLMUL_1x4x2x1w_package(pack, &P_norm, k, &Q_norm, l,
                                    &PpQ_norm, &PmQ_norm, kbits, &A_affine);
}

// INPUT  M0_L slots 0..3: < S0.X | S0.Z | S0.X | S0.Z >.
// INPUT  M0_R slots 0..3: < S1.X | S1.Z | T.X  | T.Z  >.
// INPUT  pack: recoded bits, affine x-differences XD1/XD2, and affine A/C.
// OUTPUT S: final parity-corrected xDBLMUL result in RADIX-51 form.
int
xDBLMUL_1x4x2x1w(ec_point_51t *S,
                 const xdbmul_1x4x2x1w_package_t *pack)
{
    fp8_t m1_base[2];
    fp8_t M0_L = pack->M0_L;
    fp8_t M0_R = pack->M0_R;
    uint8_t sd1 = 0;
    uint8_t sd2 = 0;

    if (pack->bits <= 1) {
        *S = pack->small_output;
        return 1;
    }

    /* Fp2 slots 0..3 occupy lane pairs 7:6, 5:4, 3:2, 1:0. */
    for (int k = 0; k < 2; k++) {
        for (int i = 0; i < FP51_LIMBS; i++) {
            m1_base[k].limb[i] = VSET(pack->XD1[k].im[i], pack->XD1[k].re[i],
                                     pack->XD2[k].im[i], pack->XD2[k].re[i], 0, 0,
                                     pack->A_affine.im[i], pack->A_affine.re[i]);
        }
    }

    for (int bit_index = (int)pack->bits - 1; bit_index >= 0; bit_index--) {
        const __m512i mask = VSET1(FP51_MASK);
        const __m512i idx0 = VSET(7, 6, 5, 4, 5, 4, 7, 6);
        const __m512i idx1 = VSET(7, 6, 5, 4, 15, 14, 13, 12);
        const __m512i idxr = VSET(13, 12, 9, 8, 3, 2, 1, 0);
        const __m512i idxs = VSET(15, 14, 11, 10, 3, 2, 1, 0);
        const __m512i idxm = VSET(7, 6, 5, 4, 1, 0, 9, 8);
        const __m512i idxp = VSET(3, 2, 11, 10, 3, 2, 11, 10);
        const __m512i idxq = VSET(1, 0, 9, 8, 1, 0, 9, 8);
        const __m512i idxa = VSET(7, 6, 15, 14, 5, 4, 13, 12);
        fp8_t left, right, c, h, u, sq0_in, sq0, sq1_in, sq1, m1_l, m1_r, F, D, A12;
        const uint8_t b0 = pack->r_table[2 * (unsigned)bit_index];
        const uint8_t b1 = pack->r_table[2 * (unsigned)bit_index + 1];
        const uint8_t q = b0 ^ b1;
        const uint8_t next_b1 = bit_index > 0 ? pack->r_table[2 * ((unsigned)bit_index - 1u) + 1] : 0;
        const __mmask8 qmask = (__mmask8)((0u - (q & 1u)) & 0x0f);
        const __mmask8 next_mask = (__mmask8)(0u - (next_b1 & 1u));

        sd1 ^= b1;
        const __mmask8 dmask = (__mmask8)(((0u - (sd1 & 1u)) & 0xc0) |
                                         ((0u - (sd2 & 1u)) & 0x30));
        const __m512i idxu = VMBLEND(qmask, idx0, idx1);

        /* X,Z<2p; +2p keeps both Hadamard outputs <4p. */
        /* left = [S0-, S0+, S0-, S0+]. */
        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i a = M0_L.limb[i], t = VPERM(a, 0x4e);
            __m512i z = VMADD(a, 0x33, a, t);
            z = VMADD(z, 0xcc, a, VSET1(P51_X2[i]));
            left.limb[i] = VMSUB(z, 0xcc, z, t);
        }
        for (int i = 0; i < FP51_LIMBS - 1; i++) {
            left.limb[i + 1] = VADD(left.limb[i + 1], VSRA(left.limb[i], FP51_RADIX));
            left.limb[i] = VAND(left.limb[i], mask);
        }

        /* right = [S1+, S1-, T+, T-]. */
        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i a = M0_R.limb[i], t = VPERM(a, 0x4e);
            __m512i z = VMADD(a, 0xcc, a, t);
            z = VMADD(z, 0x33, t, VSET1(P51_X2[i]));
            right.limb[i] = VMSUB(z, 0x33, z, a);
        }
        for (int i = 0; i < FP51_LIMBS - 1; i++) {
            right.limb[i + 1] = VADD(right.limb[i + 1], VSRA(right.limb[i], FP51_RADIX));
            right.limb[i] = VAND(right.limb[i], mask);
        }

        fp2_mul_4x2x1w(&c, &left, &right);
        /* The following Hadamard uses +2p differences of the products. */
        fp_condsub_8x1w(&c, &c, P51_X2);

        /* h = [rp, rm, up, um], both addition sums/differences <4p. */
        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i a = c.limb[i], t = VPERM(a, 0x4e);
            __m512i z = VMADD(a, 0xcc, a, t);
            z = VMADD(z, 0x33, t, VSET1(P51_X2[i]));
            h.limb[i] = VMSUB(z, 0x33, z, a);
        }
        for (int i = 0; i < FP51_LIMBS - 1; i++) {
            h.limb[i + 1] = VADD(h.limb[i + 1], VSRA(h.limb[i], FP51_RADIX));
            h.limb[i] = VAND(h.limb[i], mask);
        }

        /* q selects S0 or S1 for doubling; square the addition differences first. */
        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i t = _mm512_permutex2var_epi64(left.limb[i], idxu, right.limb[i]);
            sq0_in.limb[i] = _mm512_permutex2var_epi64(t, idxr, h.limb[i]);
        }
        fp2_sqr4p_4x2x1w(&sq0, &sq0_in);
        /* The sigma/epsilon Hadamard below uses a +2p difference of these squares. */
        fp_condsub_8x1w(&sq0, &sq0, P51_X2);

        /* u = [rm^2, um^2, sigma, epsilon]. Preserve both addition results.
         * sigma/epsilon are <4p; the difference adds 2p. */
        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i a = sq0.limb[i], t = VPERM(a, 0x4e);
            __m512i z = VMADD(a, 0x0c, a, t);
            z = VMADD(z, 0x03, t, VSET1(P51_X2[i]));
            u.limb[i] = VMSUB(z, 0x03, z, a);
        }
        for (int i = 0; i < FP51_LIMBS - 1; i++) {
            u.limb[i + 1] = VADD(u.limb[i + 1], VSRA(u.limb[i], FP51_RADIX));
            u.limb[i] = VAND(u.limb[i], mask);
        }

        for (int i = 0; i < FP51_LIMBS; i++) {
            sq1_in.limb[i] = _mm512_permutex2var_epi64(u.limb[i], idxs, h.limb[i]);
        }
        fp2_sqr4p_4x2x1w(&sq1, &sq1_in); // [rp^2, up^2, sigma^2, epsilon^2], <3p.
        /* These squares feed the +2p postmix difference and the next loop state. */
        fp_condsub_8x1w(&sq1, &sq1, P51_X2);

        /* Final products: [xD1*rm^2, xD2*um^2, sigma*epsilon, A*epsilon^2]. */
        for (int i = 0; i < FP51_LIMBS; i++) {
            m1_l.limb[i] = VMBLEND(dmask, m1_base[0].limb[i], m1_base[1].limb[i]);
            m1_l.limb[i] = VMMOV(m1_l.limb[i], 0x0c, u.limb[i]);
            m1_r.limb[i] = _mm512_permutex2var_epi64(u.limb[i], idxm, sq1.limb[i]);
        }
        /* The sigma*epsilon slot can reach 3p; the other products are <2p.
         * Its doubled contribution is contracted with D below. */
        fp2_mul_4x2x1w(&F, &m1_l, &m1_r);
        sd2 ^= q;

        /* D = [sigma^2-epsilon^2+2p, 2*sigma*epsilon+A*epsilon^2] repeated.
         * X<4p, Z<8p; A12 = [A1.X, A1.Z, A2.X, A2.Z], each <2p. */
        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i p = _mm512_permutex2var_epi64(sq1.limb[i], idxp, F.limb[i]);
            __m512i q = _mm512_permutex2var_epi64(sq1.limb[i], idxq, F.limb[i]);
            __m512i t = VMADD(p, 0x33, p, p);
            t = VMADD(t, 0xcc, t, VSET1(P51_X2[i]));
            __m512i z = VADD(t, q);
            D.limb[i] = VMSUB(z, 0xcc, t, q);
            A12.limb[i] = _mm512_permutex2var_epi64(sq1.limb[i], idxa, F.limb[i]);
        }
        for (int i = 0; i < FP51_LIMBS - 1; i++) {
            D.limb[i + 1] = VADD(D.limb[i + 1], VSRA(D.limb[i], FP51_RADIX));
            D.limb[i] = VAND(D.limb[i], mask);
        }
        /* Contract both doubled coordinates to <2p before routing the next state. */
        fp_condsub_8x1w(&D, &D, P51_X4);
        fp_condsub_8x1w(&D, &D, P51_X2);

        /* next_b1 chooses the common node independently in each instance. */
        for (int i = 0; i < FP51_LIMBS; i++) {
            M0_L.limb[i] = _mm512_mask_permutexvar_epi64(D.limb[i], next_mask,
                                                               VSET(3, 2, 1, 0, 3, 2, 1, 0), A12.limb[i]);
            M0_R.limb[i] = VMMOV(A12.limb[i], next_mask & 0x0f, D.limb[i]);
        }
    }

    {
        ec_point_51t R0, R1, R2;

        {
            const int re_lane = 6 - 2 * (int)(0);
            const int im_lane = re_lane + 1;
            get_channel_8x1w(R0.X.re, &M0_L, re_lane);
            get_channel_8x1w(R0.X.im, &M0_L, im_lane);
        }
        {
            const int re_lane = 6 - 2 * (int)(1);
            const int im_lane = re_lane + 1;
            get_channel_8x1w(R0.Z.re, &M0_L, re_lane);
            get_channel_8x1w(R0.Z.im, &M0_L, im_lane);
        }
        {
            const int re_lane = 6 - 2 * (int)(0);
            const int im_lane = re_lane + 1;
            get_channel_8x1w(R1.X.re, &M0_R, re_lane);
            get_channel_8x1w(R1.X.im, &M0_R, im_lane);
        }
        {
            const int re_lane = 6 - 2 * (int)(1);
            const int im_lane = re_lane + 1;
            get_channel_8x1w(R1.Z.re, &M0_R, re_lane);
            get_channel_8x1w(R1.Z.im, &M0_R, im_lane);
        }
        {
            const int re_lane = 6 - 2 * (int)(2);
            const int im_lane = re_lane + 1;
            get_channel_8x1w(R2.X.re, &M0_R, re_lane);
            get_channel_8x1w(R2.X.im, &M0_R, im_lane);
        }
        {
            const int re_lane = 6 - 2 * (int)(3);
            const int im_lane = re_lane + 1;
            get_channel_8x1w(R2.Z.re, &M0_R, re_lane);
            get_channel_8x1w(R2.Z.im, &M0_R, im_lane);
        }

        *S = R1;
        // Default output is R1; parity-correct to R0/R2 for recoded endpoints.
        {
            const uint32_t ctl = (uint32_t)0 - (uint32_t)(((unsigned)((pack->k0 ^ 1u) & (pack->l0 ^ 1u))) & 1u);

            // ((unsigned)((pack->k0 ^ 1u) & (pack->l0 ^ 1u))) = 0 selects (S); ((unsigned)((pack->k0 ^ 1u) & (pack->l0 ^ 1u))) = 1 selects &R0.
            fp2_vec_select(&S->X, &S->X, &R0.X, ctl);
            fp2_vec_select(&S->Z, &S->Z, &R0.Z, ctl);
        }
        {
            const uint32_t ctl = (uint32_t)0 - (uint32_t)(((unsigned)(pack->k0 & pack->l0)) & 1u);

            // ((unsigned)(pack->k0 & pack->l0)) = 0 selects (S); ((unsigned)(pack->k0 & pack->l0)) = 1 selects &R2.
            fp2_vec_select(&S->X, &S->X, &R2.X, ctl);
            fp2_vec_select(&S->Z, &S->Z, &R2.Z, ctl);
        }
    }

    /* Every round routes D<2p and A12<2p into both states; selection preserves
     * that bound, so the scalar export only needs canonicalization modulo p. */
    {
        fp8_t out;
        for (int i = 0; i < FP51_LIMBS; i++) {
            out.limb[i] = VSET(0, 0, 0, 0, S->Z.im[i], S->Z.re[i], S->X.im[i], S->X.re[i]);
        }
        fp_condsub_8x1w(&out, &out, P51);
        get_channel_8x1w(S->X.re, &out, 0);
        get_channel_8x1w(S->X.im, &out, 1);
        get_channel_8x1w(S->Z.re, &out, 2);
        get_channel_8x1w(S->Z.im, &out, 3);
    }

    return 1;
}

// INPUT  M0_L lanes 7..0:
//   < S0_0.X | S0_0.Z | S0_0.X | S0_0.Z | S0_1.X | S0_1.Z | S0_1.X | S0_1.Z >
// INPUT  M0_R lanes 7..0:
//   < S1_0.X | S1_0.Z | T_0.X  | T_0.Z  | S1_1.X | S1_1.Z | T_1.X  | T_1.Z  >
// INPUT  P_norm,Q_norm,PpQ_norm,PmQ_norm: affine x-only points (Z = 1).
// INPUT  A_affine: affine Montgomery parameter A/C.
int
xDBLMUL_2x4x1x1w(ec_point_51t S[2],
                 const ec_point_51t P_norm[2],
                 const digit_t k[2][NWORDS_ORDER],
                 const ec_point_51t Q_norm[2],
                 const digit_t l[2][NWORDS_ORDER],
                 const ec_point_51t PpQ_norm[2],
                 const ec_point_51t PmQ_norm[2],
                 const unsigned kbits[2],
                 const fp2_vec_t A_affine[2])
{
    uint8_t r_table[2][2 * (64 * NWORDS_ORDER)] = {{ 0 }};
    uint8_t sigma[2][2] = {{ 0 }};
    uint8_t k0[2] = { 0 }, l0[2] = { 0 };
    uint8_t sd1[2] = { 0 }, sd2[2] = { 0 };
    ec_point_51t R[2][3], B2[2];
    fp2_vec_t XD1[2][2], XD2[2][2];
    vfp2_t M0_L, M0_R, m1_base[2];
    unsigned bits0 = kbits[0];
    unsigned bits1 = kbits[1];
    unsigned bits;

    if (bits0 > (64 * NWORDS_ORDER)) {
        bits0 = (64 * NWORDS_ORDER);
    }
    if (bits1 > (64 * NWORDS_ORDER)) {
        bits1 = (64 * NWORDS_ORDER);
    }
    if (bits0 != bits1) {
        return 0;
    }
    bits = bits0;
    if (bits == 0) {
        {
            memcpy(S[0].X.re, ONE_51, sizeof(S[0].X.re));
            memset(S[0].X.im, 0, sizeof(S[0].X.im));
            S[0].Z = (fp2_vec_t){0};
        }
        {
            memcpy(S[1].X.re, ONE_51, sizeof(S[1].X.re));
            memset(S[1].X.im, 0, sizeof(S[1].X.im));
            S[1].Z = (fp2_vec_t){0};
        }
        return 1;
    }
    if (bits == 1) {
        for (int lane = 0; lane < 2; lane++) {
            if (fp2_iszero_raw(&PmQ_norm[lane].Z)) {
                return 0;
            }
            const unsigned bitk = (unsigned)(k[lane][0] & 1u);
            const unsigned bitl = (unsigned)(l[lane][0] & 1u);
            uint32_t ctl;

            memcpy(S[lane].X.re, ONE_51, sizeof(S[lane].X.re));
            memset(S[lane].X.im, 0, sizeof(S[lane].X.im));
            S[lane].Z = (fp2_vec_t){0};
            /* Select O, P, Q or P-Q with the original one-bit masks. */
            ctl = (uint32_t)0 - bitk;
            fp2_vec_select(&S[lane].X, &S[lane].X, &P_norm[lane].X, ctl);
            fp2_vec_select(&S[lane].Z, &S[lane].Z, &P_norm[lane].Z, ctl);
            ctl = (uint32_t)0 - ((bitk ^ 1u) & bitl);
            fp2_vec_select(&S[lane].X, &S[lane].X, &Q_norm[lane].X, ctl);
            fp2_vec_select(&S[lane].Z, &S[lane].Z, &Q_norm[lane].Z, ctl);
            ctl = (uint32_t)0 - (bitk & bitl);
            fp2_vec_select(&S[lane].X, &S[lane].X, &PmQ_norm[lane].X, ctl);
            fp2_vec_select(&S[lane].Z, &S[lane].Z, &PmQ_norm[lane].Z, ctl);
        }
        return 1;
    }
    for (int lane = 0; lane < 2; lane++) {
        if (fp2_iszero_raw(&P_norm[lane].X) || fp2_iszero_raw(&P_norm[lane].Z) ||
            fp2_iszero_raw(&Q_norm[lane].X) || fp2_iszero_raw(&Q_norm[lane].Z) ||
            fp2_iszero_raw(&PpQ_norm[lane].X) || fp2_iszero_raw(&PpQ_norm[lane].Z) ||
            fp2_iszero_raw(&PmQ_norm[lane].X) || fp2_iszero_raw(&PmQ_norm[lane].Z)) {
            return 0;
        }
    }

    for (int lane = 0; lane < 2; lane++) {
        scalar_recode(r_table[lane], sigma[lane], &k0[lane], &l0[lane],
                      k[lane], l[lane], bits);
        // Build the per-instance normalized state before packing M0_L/M0_R.
        {
            memcpy(R[lane][0].X.re, ONE_51, sizeof(R[lane][0].X.re));
            memset(R[lane][0].X.im, 0, sizeof(R[lane][0].X.im));
            R[lane][0].Z = (fp2_vec_t){0};
        }
        {
            const uint32_t ctl = (uint32_t)0 - (uint32_t)((sigma[lane][0]) & 1u);

            // (sigma[lane][0]) = 0 selects &P_norm[lane]; (sigma[lane][0]) = 1 selects &Q_norm[lane].
            fp2_vec_select(&R[lane][1].X, &P_norm[lane].X, &Q_norm[lane].X, ctl);
            fp2_vec_select(&R[lane][1].Z, &P_norm[lane].Z, &Q_norm[lane].Z, ctl);
        }
        {
            const uint32_t ctl = (uint32_t)0 - (uint32_t)((sigma[lane][0]) & 1u);

            // (sigma[lane][0]) = 0 selects &Q_norm[lane]; (sigma[lane][0]) = 1 selects &P_norm[lane].
            fp2_vec_select(&B2[lane].X, &Q_norm[lane].X, &P_norm[lane].X, ctl);
            fp2_vec_select(&B2[lane].Z, &Q_norm[lane].Z, &P_norm[lane].Z, ctl);
        }
        R[lane][2] = PpQ_norm[lane];
        XD1[lane][0] = R[lane][1].X;
        XD1[lane][1] = B2[lane].X;
        XD2[lane][0] = PpQ_norm[lane].X;
        XD2[lane][1] = PmQ_norm[lane].X;
    }

    {
        ec_point_51t S0[2], T[2];
        fp2_vec_t m0_l_init[8], m0_r_init[8];

        for (int lane = 0; lane < 2; lane++) {
            const uint8_t b1 = r_table[lane][2 * (bits - 1u) + 1];

            {
                const uint32_t ctl = (uint32_t)0 - (uint32_t)((b1) & 1u);

                // (b1) = 0 selects &R[lane][0]; (b1) = 1 selects &R[lane][2].
                fp2_vec_select(&S0[lane].X, &R[lane][0].X, &R[lane][2].X, ctl);
                fp2_vec_select(&S0[lane].Z, &R[lane][0].Z, &R[lane][2].Z, ctl);
            }
            {
                const uint32_t ctl = (uint32_t)0 - (uint32_t)((b1) & 1u);

                // (b1) = 0 selects &R[lane][2]; (b1) = 1 selects &R[lane][0].
                fp2_vec_select(&T[lane].X, &R[lane][2].X, &R[lane][0].X, ctl);
                fp2_vec_select(&T[lane].Z, &R[lane][2].Z, &R[lane][0].Z, ctl);
            }
        }
        m0_l_init[7] = S0[0].X; m0_l_init[6] = S0[0].Z;
        m0_l_init[5] = S0[0].X; m0_l_init[4] = S0[0].Z;
        m0_l_init[3] = S0[1].X; m0_l_init[2] = S0[1].Z;
        m0_l_init[1] = S0[1].X; m0_l_init[0] = S0[1].Z;
        m0_r_init[7] = R[0][1].X; m0_r_init[6] = R[0][1].Z;
        m0_r_init[5] = T[0].X;    m0_r_init[4] = T[0].Z;
        m0_r_init[3] = R[1][1].X; m0_r_init[2] = R[1][1].Z;
        m0_r_init[1] = T[1].X;    m0_r_init[0] = T[1].Z;
        // M0_L/M0_R lanes 7..0 carry the two 4-slot instances.
        // lanes 7..0 = in[7] | in[6] | ... | in[0].
        for (int i = 0; i < FP51_LIMBS; i++) {
            M0_L.re.limb[i] = VSET(m0_l_init[7].re[i], m0_l_init[6].re[i], m0_l_init[5].re[i], m0_l_init[4].re[i],
                                   m0_l_init[3].re[i], m0_l_init[2].re[i], m0_l_init[1].re[i], m0_l_init[0].re[i]);
            M0_L.im.limb[i] = VSET(m0_l_init[7].im[i], m0_l_init[6].im[i], m0_l_init[5].im[i], m0_l_init[4].im[i],
                                   m0_l_init[3].im[i], m0_l_init[2].im[i], m0_l_init[1].im[i], m0_l_init[0].im[i]);
        }
        // lanes 7..0 = in[7] | in[6] | ... | in[0].
        for (int i = 0; i < FP51_LIMBS; i++) {
            M0_R.re.limb[i] = VSET(m0_r_init[7].re[i], m0_r_init[6].re[i], m0_r_init[5].re[i], m0_r_init[4].re[i],
                                   m0_r_init[3].re[i], m0_r_init[2].re[i], m0_r_init[1].re[i], m0_r_init[0].re[i]);
            M0_R.im.limb[i] = VSET(m0_r_init[7].im[i], m0_r_init[6].im[i], m0_r_init[5].im[i], m0_r_init[4].im[i],
                                   m0_r_init[3].im[i], m0_r_init[2].im[i], m0_r_init[1].im[i], m0_r_init[0].im[i]);
        }
    }

    /* lanes 7..0: XD1[0] | XD2[0] | sigma | A[0] |
     *             XD1[1] | XD2[1] | sigma | A[1]. */
    for (int k = 0; k < 2; k++) {
        for (int i = 0; i < FP51_LIMBS; i++) {
            m1_base[k].re.limb[i] = VSET(XD1[0][k].re[i], XD2[0][k].re[i], 0, A_affine[0].re[i],
                                        XD1[1][k].re[i], XD2[1][k].re[i], 0, A_affine[1].re[i]);
            m1_base[k].im.limb[i] = VSET(XD1[0][k].im[i], XD2[0][k].im[i], 0, A_affine[0].im[i],
                                        XD1[1][k].im[i], XD2[1][k].im[i], 0, A_affine[1].im[i]);
        }
    }

    for (int bit_index = (int)bits - 1; bit_index >= 0; bit_index--) {
        const __m512i mask = VSET1(FP51_MASK);
        const __m512i idx0 = VSET(7, 6, 6, 7, 3, 2, 2, 3);
        const __m512i idx1 = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        const __m512i idxr = VSET(14, 12, 5, 4, 10, 8, 1, 0);
        const __m512i idxs = VSET(15, 13, 5, 4, 11, 9, 1, 0);
        const __m512i idxm = VSET(7, 6, 4, 12, 3, 2, 0, 8);
        const __m512i idxp = VSET(5, 13, 5, 13, 1, 9, 1, 9);
        const __m512i idxq = VSET(4, 12, 4, 12, 0, 8, 0, 8);
        const __m512i idxa = VSET(7, 15, 6, 14, 3, 11, 2, 10);
        vfp2_t left, right, c, h, u, sq0_in, sq0, sq1_in, sq1, m1_l, m1_r, F, D, A12;
        uint8_t q[2], next_b1[2];
        __mmask8 qmask, next_mask, dmask;

        for (int lane = 0; lane < 2; lane++) {
            const uint8_t b0 = r_table[lane][2 * (unsigned)bit_index];
            const uint8_t b1 = r_table[lane][2 * (unsigned)bit_index + 1];

            q[lane] = b0 ^ b1;
            sd1[lane] ^= b1;
            next_b1[lane] = bit_index > 0 ? r_table[lane][2 * ((unsigned)bit_index - 1u) + 1] : 0;
        }
        qmask = (__mmask8)(((0u - (q[0] & 1u)) & 0x30) | ((0u - (q[1] & 1u)) & 0x03));
        next_mask = (__mmask8)(((0u - (next_b1[0] & 1u)) & 0xf0) |
                               ((0u - (next_b1[1] & 1u)) & 0x0f));
        dmask = (__mmask8)(((sd1[0] & 1u) << 7) | ((sd2[0] & 1u) << 6) |
                           ((sd1[1] & 1u) << 3) | ((sd2[1] & 1u) << 2));
        const __m512i idxu = VMBLEND(qmask, idx0, idx1);

        /* Loop invariant X<2p, Z<3p; +3p gives linear forms <5p. */
        /* left = [S0-, S0+, S0-, S0+]. */
        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i ar = M0_L.re.limb[i], tr = VPERM(ar, 0xb1);
            __m512i zr = VMADD(ar, 0x55, ar, tr);
            zr = VMADD(zr, 0xaa, ar, VSET1(P51_X3[i]));
            left.re.limb[i] = VMSUB(zr, 0xaa, zr, tr);
            __m512i ai = M0_L.im.limb[i], ti = VPERM(ai, 0xb1);
            __m512i zi = VMADD(ai, 0x55, ai, ti);
            zi = VMADD(zi, 0xaa, ai, VSET1(P51_X3[i]));
            left.im.limb[i] = VMSUB(zi, 0xaa, zi, ti);
        }
        for (int i = 0; i < FP51_LIMBS - 1; i++) {
            left.re.limb[i + 1] = VADD(left.re.limb[i + 1], VSRA(left.re.limb[i], FP51_RADIX));
            left.re.limb[i] = VAND(left.re.limb[i], mask);
            left.im.limb[i + 1] = VADD(left.im.limb[i + 1], VSRA(left.im.limb[i], FP51_RADIX));
            left.im.limb[i] = VAND(left.im.limb[i], mask);
        }

        /* right = [S1+, S1-, T+, T-]. */
        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i ar = M0_R.re.limb[i], tr = VPERM(ar, 0xb1);
            __m512i zr = VMADD(ar, 0xaa, ar, tr);
            zr = VMADD(zr, 0x55, tr, VSET1(P51_X3[i]));
            right.re.limb[i] = VMSUB(zr, 0x55, zr, ar);
            __m512i ai = M0_R.im.limb[i], ti = VPERM(ai, 0xb1);
            __m512i zi = VMADD(ai, 0xaa, ai, ti);
            zi = VMADD(zi, 0x55, ti, VSET1(P51_X3[i]));
            right.im.limb[i] = VMSUB(zi, 0x55, zi, ai);
        }
        for (int i = 0; i < FP51_LIMBS - 1; i++) {
            right.re.limb[i + 1] = VADD(right.re.limb[i + 1], VSRA(right.re.limb[i], FP51_RADIX));
            right.re.limb[i] = VAND(right.re.limb[i], mask);
            right.im.limb[i + 1] = VADD(right.im.limb[i + 1], VSRA(right.im.limb[i], FP51_RADIX));
            right.im.limb[i] = VAND(right.im.limb[i], mask);
        }

        fp2_mul_8x1x1w(&c, &left, &right);
        /* Raw c.re<2p, c.im<2.811p; use separate real/imaginary biases. */

        /* h = [rp, rm, up, um], re<4p, im<5.812p. */
        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i ar = c.re.limb[i], tr = VPERM(ar, 0xb1);
            __m512i zr = VMADD(ar, 0xaa, ar, tr);
            zr = VMADD(zr, 0x55, tr, VSET1(P51_X2[i]));
            h.re.limb[i] = VMSUB(zr, 0x55, zr, ar);
            __m512i ai = c.im.limb[i], ti = VPERM(ai, 0xb1);
            __m512i zi = VMADD(ai, 0xaa, ai, ti);
            zi = VMADD(zi, 0x55, ti, VSET1(P51_X3[i]));
            h.im.limb[i] = VMSUB(zi, 0x55, zi, ai);
        }
        for (int i = 0; i < FP51_LIMBS - 1; i++) {
            h.re.limb[i + 1] = VADD(h.re.limb[i + 1], VSRA(h.re.limb[i], FP51_RADIX));
            h.re.limb[i] = VAND(h.re.limb[i], mask);
            h.im.limb[i + 1] = VADD(h.im.limb[i + 1], VSRA(h.im.limb[i], FP51_RADIX));
            h.im.limb[i] = VAND(h.im.limb[i], mask);
        }

        /* q selects S0 or S1 for doubling; square the addition differences first. */
        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i tr = _mm512_permutex2var_epi64(left.re.limb[i], idxu, right.re.limb[i]);
            sq0_in.re.limb[i] = _mm512_permutex2var_epi64(tr, idxr, h.re.limb[i]);
            __m512i ti = _mm512_permutex2var_epi64(left.im.limb[i], idxu, right.im.limb[i]);
            sq0_in.im.limb[i] = _mm512_permutex2var_epi64(ti, idxr, h.im.limb[i]);
        }
        fp2_sqr6p_8x1x1w(&sq0, &sq0_in);
        /* Raw doubling squares have re<3.318p, im<2.811p. Only re
         * needs contraction; addition Z slots retain re<2p, im<3p. */
        fp_condsub_8x1w(&sq0.re, &sq0.re, P51_X2);

        /* u = [rm^2, um^2, sigma, epsilon]. Preserve both addition results.
         * sigma/epsilon have re<4p, im<5.812p; biases are (2p,3p). */
        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i ar = sq0.re.limb[i], tr = VPERM(ar, 0xb1);
            __m512i zr = VMADD(ar, 0x22, ar, tr);
            zr = VMADD(zr, 0x11, tr, VSET1(P51_X2[i]));
            u.re.limb[i] = VMSUB(zr, 0x11, zr, ar);
            __m512i ai = sq0.im.limb[i], ti = VPERM(ai, 0xb1);
            __m512i zi = VMADD(ai, 0x22, ai, ti);
            zi = VMADD(zi, 0x11, ti, VSET1(P51_X3[i]));
            u.im.limb[i] = VMSUB(zi, 0x11, zi, ai);
        }
        for (int i = 0; i < FP51_LIMBS - 1; i++) {
            u.re.limb[i + 1] = VADD(u.re.limb[i + 1], VSRA(u.re.limb[i], FP51_RADIX));
            u.re.limb[i] = VAND(u.re.limb[i], mask);
            u.im.limb[i + 1] = VADD(u.im.limb[i + 1], VSRA(u.im.limb[i], FP51_RADIX));
            u.im.limb[i] = VAND(u.im.limb[i], mask);
        }

        for (int i = 0; i < FP51_LIMBS; i++) {
            sq1_in.re.limb[i] = _mm512_permutex2var_epi64(u.re.limb[i], idxs, h.re.limb[i]);
            sq1_in.im.limb[i] = _mm512_permutex2var_epi64(u.im.limb[i], idxs, h.im.limb[i]);
        }
        fp2_sqr6p_8x1x1w(&sq1, &sq1_in); // [rp^2, up^2, sigma^2, epsilon^2], <3p.
        /* sq1.re<2.775p, sq1.im<2.684p; keep both raw components. */

        /* Final products: [xD1*rm^2, xD2*um^2, sigma*epsilon, A*epsilon^2]. */
        for (int i = 0; i < FP51_LIMBS; i++) {
            m1_l.re.limb[i] = VMBLEND(dmask, m1_base[0].re.limb[i], m1_base[1].re.limb[i]);
            m1_l.re.limb[i] = VMMOV(m1_l.re.limb[i], 0x22, u.re.limb[i]);
            m1_r.re.limb[i] = _mm512_permutex2var_epi64(u.re.limb[i], idxm, sq1.re.limb[i]);
            m1_l.im.limb[i] = VMBLEND(dmask, m1_base[0].im.limb[i], m1_base[1].im.limb[i]);
            m1_l.im.limb[i] = VMMOV(m1_l.im.limb[i], 0x22, u.im.limb[i]);
            m1_r.im.limb[i] = _mm512_permutex2var_epi64(u.im.limb[i], idxm, sq1.im.limb[i]);
        }
        /* Correlated sigma*epsilon has re<2p, im<2.046p; all fixed-factor
         * products are <2p. See ladder-range-proof.c for signed bounds. */
        fp2_mul_8x1x1w(&F, &m1_l, &m1_r);
        sd2[0] ^= q[0]; sd2[1] ^= q[1];

        /* D = [sigma^2-epsilon^2+3p, 2*sigma*epsilon+A*epsilon^2].
         * D.X<5.775p, D.Z<6p; A12 has X<2p, Z<3p. */
        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i pr = _mm512_permutex2var_epi64(sq1.re.limb[i], idxp, F.re.limb[i]);
            __m512i qr = _mm512_permutex2var_epi64(sq1.re.limb[i], idxq, F.re.limb[i]);
            __m512i tr = VMADD(pr, 0x55, pr, pr);
            tr = VMADD(tr, 0xaa, tr, VSET1(P51_X3[i]));
            __m512i zr = VADD(tr, qr);
            D.re.limb[i] = VMSUB(zr, 0xaa, tr, qr);
            A12.re.limb[i] = _mm512_permutex2var_epi64(sq1.re.limb[i], idxa, F.re.limb[i]);
            __m512i pi = _mm512_permutex2var_epi64(sq1.im.limb[i], idxp, F.im.limb[i]);
            __m512i qi = _mm512_permutex2var_epi64(sq1.im.limb[i], idxq, F.im.limb[i]);
            __m512i ti = VMADD(pi, 0x55, pi, pi);
            ti = VMADD(ti, 0xaa, ti, VSET1(P51_X3[i]));
            __m512i zi = VADD(ti, qi);
            D.im.limb[i] = VMSUB(zi, 0xaa, ti, qi);
            A12.im.limb[i] = _mm512_permutex2var_epi64(sq1.im.limb[i], idxa, F.im.limb[i]);
        }
        for (int i = 0; i < FP51_LIMBS - 1; i++) {
            D.re.limb[i + 1] = VADD(D.re.limb[i + 1], VSRA(D.re.limb[i], FP51_RADIX));
            D.re.limb[i] = VAND(D.re.limb[i], mask);
            D.im.limb[i + 1] = VADD(D.im.limb[i + 1], VSRA(D.im.limb[i], FP51_RADIX));
            D.im.limb[i] = VAND(D.im.limb[i], mask);
        }
        /* Contract both doubled coordinates to <2p before routing the next state. */
        fp_condsub_8x1w(&D.re, &D.re, P51_X3);
        fp_condsub_8x1w(&D.re, &D.re, P51_X2);
        fp_condsub_8x1w(&D.im, &D.im, P51_X3);
        fp_condsub_8x1w(&D.im, &D.im, P51_X2);

        /* next_b1 chooses the common node independently in each instance. */
        for (int i = 0; i < FP51_LIMBS; i++) {
            M0_L.re.limb[i] = VMPERM(D.re.limb[i], next_mask, A12.re.limb[i], 0x44);
            M0_R.re.limb[i] = VMMOV(A12.re.limb[i], next_mask & 0x33, D.re.limb[i]);
            M0_L.im.limb[i] = VMPERM(D.im.limb[i], next_mask, A12.im.limb[i], 0x44);
            M0_R.im.limb[i] = VMMOV(A12.im.limb[i], next_mask & 0x33, D.im.limb[i]);
        }
    }

    for (int lane = 0; lane < 2; lane++) {
        ec_point_51t R0, R1, R2;
        const int base_lane = (lane == 0) ? 7 : 3;

        get_channel_8x1w(R0.X.re, &M0_L.re, base_lane);
        get_channel_8x1w(R0.X.im, &M0_L.im, base_lane);
        get_channel_8x1w(R0.Z.re, &M0_L.re, base_lane - 1);
        get_channel_8x1w(R0.Z.im, &M0_L.im, base_lane - 1);
        get_channel_8x1w(R1.X.re, &M0_R.re, base_lane);
        get_channel_8x1w(R1.X.im, &M0_R.im, base_lane);
        get_channel_8x1w(R1.Z.re, &M0_R.re, base_lane - 1);
        get_channel_8x1w(R1.Z.im, &M0_R.im, base_lane - 1);
        get_channel_8x1w(R2.X.re, &M0_R.re, base_lane - 2);
        get_channel_8x1w(R2.X.im, &M0_R.im, base_lane - 2);
        get_channel_8x1w(R2.Z.re, &M0_R.re, base_lane - 3);
        get_channel_8x1w(R2.Z.im, &M0_R.im, base_lane - 3);

        S[lane] = R1;
        // Default output is R1; parity-correct to R0/R2 for recoded endpoints.
        {
            const uint32_t ctl = (uint32_t)0 - (uint32_t)(((unsigned)((k0[lane] ^ 1u) & (l0[lane] ^ 1u))) & 1u);

            // ((unsigned)((k0[lane] ^ 1u) & (l0[lane] ^ 1u))) = 0 selects &S[lane]; ((unsigned)((k0[lane] ^ 1u) & (l0[lane] ^ 1u))) = 1 selects &R0.
            fp2_vec_select(&S[lane].X, &S[lane].X, &R0.X, ctl);
            fp2_vec_select(&S[lane].Z, &S[lane].Z, &R0.Z, ctl);
        }
        {
            const uint32_t ctl = (uint32_t)0 - (uint32_t)(((unsigned)(k0[lane] & l0[lane])) & 1u);

            // ((unsigned)(k0[lane] & l0[lane])) = 0 selects &S[lane]; ((unsigned)(k0[lane] & l0[lane])) = 1 selects &R2.
            fp2_vec_select(&S[lane].X, &S[lane].X, &R2.X, ctl);
            fp2_vec_select(&S[lane].Z, &S[lane].Z, &R2.Z, ctl);
        }
    }

    /* Every round preserves X<2p, Z<3p, including all selected nodes.
     * Canonicalize only at export, after the last lazy loop state. */
    {
        fp8_t out;
        for (int i = 0; i < FP51_LIMBS; i++) {
            out.limb[i] = VSET(S[1].Z.im[i], S[1].Z.re[i], S[1].X.im[i], S[1].X.re[i],
                               S[0].Z.im[i], S[0].Z.re[i], S[0].X.im[i], S[0].X.re[i]);
        }
        fp_condsub_8x1w(&out, &out, P51_X2);
        fp_condsub_8x1w(&out, &out, P51);
        get_channel_8x1w(S[0].X.re, &out, 0);
        get_channel_8x1w(S[0].X.im, &out, 1);
        get_channel_8x1w(S[0].Z.re, &out, 2);
        get_channel_8x1w(S[0].Z.im, &out, 3);
        get_channel_8x1w(S[1].X.re, &out, 4);
        get_channel_8x1w(S[1].X.im, &out, 5);
        get_channel_8x1w(S[1].Z.re, &out, 6);
        get_channel_8x1w(S[1].Z.im, &out, 7);
    }

    return 1;
}

/* Eight independent Montgomery ladders, lane i = instance i.
 * Coordinates/constants are carried <2p. xADD/xDBL sums are <4p;
 * products have AB<=16 and squares take <4p, returning <2p each bit.
 * Curve constants stay projective: no inversion or scalar field conversion.
 * Pack all inputs before output stores, including when Q == P. */
void
xMUL_8x1x1x1w(ec_point_51t Q[8],
              const ec_point_51t P[8],
              const digit_t k[8][NWORDS_ORDER],
              unsigned kbits,
              const fp2_vec_t A24plus[8],
              const fp2_vec_t C24[8])
{
    enum { SCALAR_WORDS = NWORDS_ORDER, SCALAR_MAXBITS = 64 * SCALAR_WORDS };
    vpoint_proj_t R0, R1;
    vpoint_proj_t doubled_R0, added_R1;
    vfp2_t XPQ, ZPQ, A24plusv, C24v;
    digit_t prev[8] = { 0 };

    if (kbits > SCALAR_MAXBITS) {
        kbits = SCALAR_MAXBITS;
    }

    for (int i = 0; i < FP51_LIMBS; i++) {
        R0.X.re.limb[i] = VSET1(ONE_51[i]);
        R0.X.im.limb[i] = VZERO;
        R0.Z.re.limb[i] = VZERO;
        R0.Z.im.limb[i] = VZERO;
    }
    // Pack eight projective points in physical lane order for the vector kernel:
    // lanes 7..0 = in[7] | in[6] | ... | in[0].
    for (int i = 0; i < FP51_LIMBS; i++) {
        R1.X.re.limb[i] = VSET(P[7].X.re[i], P[6].X.re[i], P[5].X.re[i], P[4].X.re[i],
                               P[3].X.re[i], P[2].X.re[i], P[1].X.re[i], P[0].X.re[i]);
        R1.X.im.limb[i] = VSET(P[7].X.im[i], P[6].X.im[i], P[5].X.im[i], P[4].X.im[i],
                               P[3].X.im[i], P[2].X.im[i], P[1].X.im[i], P[0].X.im[i]);
        R1.Z.re.limb[i] = VSET(P[7].Z.re[i], P[6].Z.re[i], P[5].Z.re[i], P[4].Z.re[i],
                               P[3].Z.re[i], P[2].Z.re[i], P[1].Z.re[i], P[0].Z.re[i]);
        R1.Z.im.limb[i] = VSET(P[7].Z.im[i], P[6].Z.im[i], P[5].Z.im[i], P[4].Z.im[i],
                               P[3].Z.im[i], P[2].Z.im[i], P[1].Z.im[i], P[0].Z.im[i]);
    }
    XPQ = R1.X;
    ZPQ = R1.Z;
    // lanes 7..0 = in[7] | in[6] | ... | in[0].
    for (int i = 0; i < FP51_LIMBS; i++) {
        A24plusv.re.limb[i] = VSET(A24plus[7].re[i], A24plus[6].re[i], A24plus[5].re[i], A24plus[4].re[i],
                                   A24plus[3].re[i], A24plus[2].re[i], A24plus[1].re[i], A24plus[0].re[i]);
        A24plusv.im.limb[i] = VSET(A24plus[7].im[i], A24plus[6].im[i], A24plus[5].im[i], A24plus[4].im[i],
                                   A24plus[3].im[i], A24plus[2].im[i], A24plus[1].im[i], A24plus[0].im[i]);
    }
    // lanes 7..0 = in[7] | in[6] | ... | in[0].
    for (int i = 0; i < FP51_LIMBS; i++) {
        C24v.re.limb[i] = VSET(C24[7].re[i], C24[6].re[i], C24[5].re[i], C24[4].re[i],
                               C24[3].re[i], C24[2].re[i], C24[1].re[i], C24[0].re[i]);
        C24v.im.limb[i] = VSET(C24[7].im[i], C24[6].im[i], C24[5].im[i], C24[4].im[i],
                               C24[3].im[i], C24[2].im[i], C24[1].im[i], C24[0].im[i]);
    }

    for (int bit_index = (int)kbits - 1; bit_index >= 0; bit_index--) {
        const unsigned ubit_index = (unsigned)bit_index;
        __mmask8 smask = 0;
        for (int lane = 0; lane < 8; lane++) {
            digit_t bit = ((k[lane][ubit_index >> 6] >> (ubit_index & 63)) & 1u);
            smask |= (__mmask8)((bit ^ prev[lane]) << lane);
            prev[lane] = bit;
        }

        vec_swap_points_8x1x1x1w(&R0, &R1, smask);

        added_R1 = R1;
        xADD_8x1x1x1w(&added_R1, &R0, &XPQ, &ZPQ);
        xDBL_8x1x1x1w(&R0, &doubled_R0, &A24plusv, &C24v);
        R0 = doubled_R0;
        R1 = added_R1;

    }

    {
        __mmask8 smask = 0;

        for (int lane = 0; lane < 8; lane++) {
            smask |= (__mmask8)((uint8_t)(0 - (uint8_t)(prev[lane] & 1)) &
                                (uint8_t)(1u << lane));
        }
        vec_swap_points_8x1x1x1w(&R0, &R1, smask);
    }

    // Extract physical lanes 0..7 from the vector result into scalar projective points.
    for (int lane = 0; lane < 8; lane++) {
        get_channel_8x1w(Q[lane].X.re, &R0.X.re, lane);
        get_channel_8x1w(Q[lane].X.im, &R0.X.im, lane);
        get_channel_8x1w(Q[lane].Z.re, &R0.Z.re, lane);
        get_channel_8x1w(Q[lane].Z.im, &R0.Z.im, lane);
    }
}

// Double Scalar Multiplication k*P + l*Q
// Using 8x1x1x1-way parallelism (8 independent instances)
// k and l are arrays of 8 scalars (flattened, stride NWORDS_ORDER).
// This optimized path is only used for the current lvl1 encrypt tail, where all
// scalars are publicly bounded by POWER_OF_2 bits.

enum {
    VEC_BISCALAR_SCALAR_BITS = POWER_OF_2
};

/* Private biscalar rounds carry X<2p, Z<3p between bits. Public xADD/xDBL
 * retain their <2p output contracts; the biscalar export recovers Z once. */
static void
xADD_lazy_8x1x1x1w(vpoint_proj_t *P, const vpoint_proj_t *Q,
                   const vfp2_t *XPQ, const vfp2_t *ZPQ)
{
    vfp2_t a, b, c, d;

    mp2_add_8x1x1w(&a, &P->X, &P->Z);
    mp2_subadd_8x1x1w(&b, &Q->X, &Q->Z, P51_X3, P51_X3);
    fp2_mul_8x1x1w(&a, &a, &b);
    mp2_subadd_8x1x1w(&b, &P->X, &P->Z, P51_X3, P51_X3);
    mp2_add_8x1x1w(&c, &Q->X, &Q->Z);
    fp2_mul_8x1x1w(&b, &b, &c);
    /* Products: re<2p, im<(1+50/rho)p. S6 inputs: re<4p, im<5.812p. */
    mp2_add_8x1x1w(&c, &a, &b);
    mp2_subadd_8x1x1w(&d, &a, &b, P51_X2, P51_X3);
    fp2_sqr6p_8x1x1w(&c, &c);
    fp2_sqr6p_8x1x1w(&d, &d);
    /* Both squares have re<2.775p, im<2.684p. Factors XPQ,ZPQ<2p
     * make both final signed/imaginary numerators smaller than pR. */
    fp2_mul_8x1x1w(&P->X, &c, ZPQ);
    fp2_mul_8x1x1w(&P->Z, &d, XPQ);
}

static void
xDBL_lazy_8x1x1x1w(vpoint_proj_t *Q, const vpoint_proj_t *P,
                   const vfp2_t *A24plus, const vfp2_t *C24)
{
    vfp2_t u, v, d, t;

    mp2_add_8x1x1w(&u, &P->X, &P->Z);
    mp2_subadd_8x1x1w(&v, &P->X, &P->Z, P51_X3, P51_X3);
    fp2_sqr6p_8x1x1w(&u, &u);
    fp2_sqr6p_8x1x1w(&v, &v);
    /* Raw u,v<(r,i)p, r=1+64/rho, i=1+50/rho. */
    mp2_subadd4p_8x1x1w(&d, &u, &v);
    fp2_mul_8x1x1w(&Q->Z, C24, &v);
    fp2_mul_8x1x1w(&Q->X, &u, &Q->Z);
    fp2_mul_8x1x1w(&t, A24plus, &d);
    mp2_add_8x1x1w(&t, &t, &Q->Z);
    /* Final signed numerator lies in (-23.614,29.271)p^2, imaginary
     * numerator <52.614p^2. Thus X<2p, Z<3p without a subtraction. */
    fp2_mul_8x1x1w(&Q->Z, &t, &d);
}

static void
xDBLMUL_8x1x1x1w_masked(vpoint_proj_t *S,
                        const vpoint_proj_t *P, const uint64_t *k,
                        const vpoint_proj_t *Q, const uint64_t *l,
                        const vpoint_proj_t *PQ, const vpoint_proj_t *PpQ,
                        unsigned kbits,
                        const vfp2_t *A24plus, const vfp2_t *C24,
                        __mmask8 e0_dbl_mask)
{
    if (kbits > VEC_BISCALAR_SCALAR_BITS) {
        kbits = VEC_BISCALAR_SCALAR_BITS;
    }
    assert(kbits > 0);
    const int SCALAR_BITS = (int)kbits;

    uint8_t r_table[8][2 * (64 * NWORDS_ORDER)];
    uint8_t sigma[8][2], k0[8], l0[8];

    // 1) Scalar recoding stage (per lane, constant-time scalar_recode)

    for (int lane = 0; lane < 8; lane++) {
        scalar_recode(r_table[lane], sigma[lane], &k0[lane], &l0[lane],
                      k + lane * NWORDS_ORDER, l + lane * NWORDS_ORDER, kbits);
    }

    // 2) Vectorized evaluation stage (8 lanes in parallel)

    vpoint_proj_t R[3], T[3];
    vpoint_proj_t D1, D2;   // "edge differences" encoded as points
    vpoint_proj_t F1, F2;   // "diagonal differences": F1 and F2 are swapped depending on h mod 2

    // mask for selecting initial (R1,R2) based on final sigma0 after recoding
    __mmask8 mask_sigma0 = 0;
    for (int j = 0; j < 8; j++) {
        mask_sigma0 |= (__mmask8)((sigma[j][0] & 1u) << j);
    }

    // R0 <- (1:0) : point at infinity in Montgomery x-only projective coords
    // Use Montgomery representation of 1: R51[]

    for (int i = 0; i < FP51_LIMBS; i++) {
        R[0].X.re.limb[i] = VSET1(R51[i]);
        R[0].X.im.limb[i] = VSET1(0);
        R[0].Z.re.limb[i] = VSET1(0);
        R[0].Z.im.limb[i] = VSET1(0);
    }

    // T <- (P,Q); R1 <- T_{sigma0}; R2 <- T_{sigma0+1 mod2}
    vec_select_point_8x1x1x1w(&R[1], P, Q, mask_sigma0);
    vec_select_point_8x1x1x1w(&R[2], Q, P, mask_sigma0);

    // D1 <- R1; D2 <- R2  (these are used as "differences" per Algorithm 8.8)
    D1 = R[1];
    D2 = R[2];

    // R2 <- xADD(R1, R2, P-Q)  (in-place: R2 = R2 + R1 using diff P-Q)
    if (PpQ != NULL) {
        R[2] = *PpQ;
    } else {
        xADD_lazy_8x1x1x1w(&R[2], &R[1], &PQ->X, &PQ->Z);
    }

    // F1 <- R2 (= P+Q); F2 <- P-Q
    F1 = R[2];
    F2 = *PQ;

    // Main loop: for i from k-1 down to 0
    for (int i = SCALAR_BITS - 1; i >= 0; i--) {

        __mmask8 mask_h_bit0 = 0;  // h mod 2  (h odd)
        __mmask8 mask_h_bit1 = 0;  // (h >> 1) (h==2)
        __mmask8 mask_r_odd  = 0;  // r_{2i+1}

        for (int j = 0; j < 8; j++) {
            uint8_t r0 = r_table[j][2 * i];
            uint8_t r1 = r_table[j][2 * i + 1];
            uint8_t h  = (uint8_t)(r0 + r1); // h in {0,1,2}

            mask_h_bit0 |= (__mmask8)((h & 1u) << j);   // h==1
            mask_h_bit1 |= (__mmask8)((h >> 1) << j);   // h==2
            mask_r_odd  |= (__mmask8)((r1 & 1u) << j);
        }

        // T0 <- R_{h mod 2}; then if h==2 select R2
        vec_select_point_8x1x1x1w(&T[0], &R[0], &R[1], mask_h_bit0);
        vec_select_point_8x1x1x1w(&T[0], &T[0], &R[2], mask_h_bit1);

        // T0 <- xDBL(T0)
        if (e0_dbl_mask == 0xff) {
            xDBL_E0_8x1x1x1w(&T[0], &T[0]);
        } else if (e0_dbl_mask == 0) {
            xDBL_lazy_8x1x1x1w(&T[0], &T[0], A24plus, C24);
        } else {
            vpoint_proj_t T0_generic, T0_e0;

            xDBL_lazy_8x1x1x1w(&T0_generic, &T[0], A24plus, C24);
            /* E0 lanes preserve <2p inductively. Zero inactive lanes so the
             * strict E0 kernel never consumes another curve's lazy Z. */
            for (int j = 0; j < FP51_LIMBS; j++) {
                T0_e0.X.re.limb[j] = VMBLEND(e0_dbl_mask, VZERO, T[0].X.re.limb[j]);
                T0_e0.X.im.limb[j] = VMBLEND(e0_dbl_mask, VZERO, T[0].X.im.limb[j]);
                T0_e0.Z.re.limb[j] = VMBLEND(e0_dbl_mask, VZERO, T[0].Z.re.limb[j]);
                T0_e0.Z.im.limb[j] = VMBLEND(e0_dbl_mask, VZERO, T[0].Z.im.limb[j]);
            }
            xDBL_E0_8x1x1x1w(&T0_e0, &T0_e0);
            vec_select_point_8x1x1x1w(&T[0], &T0_generic, &T0_e0, e0_dbl_mask);
        }

        // T1 <- R_{r_{2i+1}}; T2 <- R_{r_{2i+1}+1}
        vec_select_point_8x1x1x1w(&T[1], &R[0], &R[1], mask_r_odd); // r=0 -> R0, r=1 -> R1
        vec_select_point_8x1x1x1w(&T[2], &R[1], &R[2], mask_r_odd); // r=0 -> R1, r=1 -> R2

        // if r_{2i+1}=1 then swap D1,D2
        vec_swap_points_8x1x1x1w(&D1, &D2, mask_r_odd);

        // T1 <- xADD(T1,T2,D1)
        xADD_lazy_8x1x1x1w(&T[1], &T[2], &D1.X, &D1.Z);

        // *** CRITICAL FIX (Algorithm 8.8 line 41):
        // T2 <- xADD(R0, R2, F1)  (independent of r_{2i+1})
        T[2] = R[2];
        xADD_lazy_8x1x1x1w(&T[2], &R[0], &F1.X, &F1.Z);

        // if h mod 2 == 1 then swap F1,F2
        vec_swap_points_8x1x1x1w(&F1, &F2, mask_h_bit0);

        // Commit
        R[0] = T[0];
        R[1] = T[1];
        R[2] = T[2];
    }

    __mmask8 mask_both_odd  = 0;
    __mmask8 mask_both_even = 0;

    for (int j = 0; j < 8; j++) {
        mask_both_odd  |= (__mmask8)((k0[j] & l0[j]) << j);
        mask_both_even |= (__mmask8)(((k0[j] ^ 1u) & (l0[j] ^ 1u)) << j);
    }

    *S = R[1]; // default: mixed parity -> R1
    // For both-even, select R[0]; for both-odd, select R[2]
    // This matches scalar xDBLMUL logic (ec.c:459-463)
    vec_select_point_8x1x1x1w(S, S, &R[0], mask_both_even);  // both-even -> R[0]
    vec_select_point_8x1x1x1w(S, S, &R[2], mask_both_odd);   // both-odd -> R[2]
    /* Public output <2p, independently of which final node was selected. */
    fp_condsub_8x1w(&S->Z.re, &S->Z.re, P51);
    fp_condsub_8x1w(&S->Z.im, &S->Z.im, P51);
}

void xDBLMUL_8x1x1x1w(vpoint_proj_t *S,
                      const vpoint_proj_t *P, const uint64_t *k,
                      const vpoint_proj_t *Q, const uint64_t *l,
                      const vpoint_proj_t *PQ,
                      unsigned kbits,
                      const vfp2_t *A24plus, const vfp2_t *C24)
{
    xDBLMUL_8x1x1x1w_masked(S, P, k, Q, l, PQ, NULL, kbits, A24plus, C24, 0);
}

void vec_biscalar_8x1w_precomputed(ec_point_51t *S, const ec_point_51t *P, const ec_point_51t *Q, const ec_point_51t *PmQ, const ec_point_51t *PpQ, const uint64_t *k,const uint64_t *l,const fp2_vec_t *A24plus, const fp2_vec_t *C24,
                                        unsigned kbits,
                                        const fp2_vec_t *_A24plus, const fp2_vec_t *_C24)
{
    int i;
    vpoint_proj_t R,vP,vQ,vPmQ,vPpQ;
    vfp2_t vA24,vC24;
    __mmask8 e0_dbl_mask = 0;

    if (ec_is_e0(A24plus, C24)) {
        e0_dbl_mask |= 0x0f;
    }
    if (ec_is_e0(_A24plus, _C24)) {
        e0_dbl_mask |= 0xf0;
    }

    // Pack eight RADIX-51 projective points.  _SET arguments map P[7]..P[0]
    // onto physical channels 7..0.
    for (i=0;i<FP51_LIMBS;i++){
        vP.X.re.limb[i]=_SET(P[7].X.re[i],P[6].X.re[i],P[5].X.re[i],P[4].X.re[i],P[3].X.re[i],P[2].X.re[i],P[1].X.re[i],P[0].X.re[i]);
        vP.X.im.limb[i]=_SET(P[7].X.im[i],P[6].X.im[i],P[5].X.im[i],P[4].X.im[i],P[3].X.im[i],P[2].X.im[i],P[1].X.im[i],P[0].X.im[i]);
        vP.Z.re.limb[i]=_SET(P[7].Z.re[i],P[6].Z.re[i],P[5].Z.re[i],P[4].Z.re[i],P[3].Z.re[i],P[2].Z.re[i],P[1].Z.re[i],P[0].Z.re[i]);
        vP.Z.im.limb[i]=_SET(P[7].Z.im[i],P[6].Z.im[i],P[5].Z.im[i],P[4].Z.im[i],P[3].Z.im[i],P[2].Z.im[i],P[1].Z.im[i],P[0].Z.im[i]);
        vQ.X.re.limb[i]=_SET(Q[7].X.re[i],Q[6].X.re[i],Q[5].X.re[i],Q[4].X.re[i],Q[3].X.re[i],Q[2].X.re[i],Q[1].X.re[i],Q[0].X.re[i]);
        vQ.X.im.limb[i]=_SET(Q[7].X.im[i],Q[6].X.im[i],Q[5].X.im[i],Q[4].X.im[i],Q[3].X.im[i],Q[2].X.im[i],Q[1].X.im[i],Q[0].X.im[i]);
        vQ.Z.re.limb[i]=_SET(Q[7].Z.re[i],Q[6].Z.re[i],Q[5].Z.re[i],Q[4].Z.re[i],Q[3].Z.re[i],Q[2].Z.re[i],Q[1].Z.re[i],Q[0].Z.re[i]);
        vQ.Z.im.limb[i]=_SET(Q[7].Z.im[i],Q[6].Z.im[i],Q[5].Z.im[i],Q[4].Z.im[i],Q[3].Z.im[i],Q[2].Z.im[i],Q[1].Z.im[i],Q[0].Z.im[i]);
        vPmQ.X.re.limb[i]=_SET(PmQ[7].X.re[i],PmQ[6].X.re[i],PmQ[5].X.re[i],PmQ[4].X.re[i],PmQ[3].X.re[i],PmQ[2].X.re[i],PmQ[1].X.re[i],PmQ[0].X.re[i]);
        vPmQ.X.im.limb[i]=_SET(PmQ[7].X.im[i],PmQ[6].X.im[i],PmQ[5].X.im[i],PmQ[4].X.im[i],PmQ[3].X.im[i],PmQ[2].X.im[i],PmQ[1].X.im[i],PmQ[0].X.im[i]);
        vPmQ.Z.re.limb[i]=_SET(PmQ[7].Z.re[i],PmQ[6].Z.re[i],PmQ[5].Z.re[i],PmQ[4].Z.re[i],PmQ[3].Z.re[i],PmQ[2].Z.re[i],PmQ[1].Z.re[i],PmQ[0].Z.re[i]);
        vPmQ.Z.im.limb[i]=_SET(PmQ[7].Z.im[i],PmQ[6].Z.im[i],PmQ[5].Z.im[i],PmQ[4].Z.im[i],PmQ[3].Z.im[i],PmQ[2].Z.im[i],PmQ[1].Z.im[i],PmQ[0].Z.im[i]);
        vA24.re.limb[i]=_SET(_A24plus->re[i],_A24plus->re[i],_A24plus->re[i],_A24plus->re[i],A24plus->re[i],A24plus->re[i],A24plus->re[i],A24plus->re[i]);
        vA24.im.limb[i]=_SET(_A24plus->im[i],_A24plus->im[i],_A24plus->im[i],_A24plus->im[i],A24plus->im[i],A24plus->im[i],A24plus->im[i],A24plus->im[i]);
        vC24.re.limb[i]=_SET(_C24->re[i],_C24->re[i],_C24->re[i],_C24->re[i],C24->re[i],C24->re[i],C24->re[i],C24->re[i]);
        vC24.im.limb[i]=_SET(_C24->im[i],_C24->im[i],_C24->im[i],_C24->im[i],C24->im[i],C24->im[i],C24->im[i],C24->im[i]);
    }
    if (PpQ != NULL) {
        for (i = 0; i < FP51_LIMBS; i++) {
            vPpQ.X.re.limb[i] = _SET(PpQ[7].X.re[i],PpQ[6].X.re[i],PpQ[5].X.re[i],PpQ[4].X.re[i],PpQ[3].X.re[i],PpQ[2].X.re[i],PpQ[1].X.re[i],PpQ[0].X.re[i]);
            vPpQ.X.im.limb[i] = _SET(PpQ[7].X.im[i],PpQ[6].X.im[i],PpQ[5].X.im[i],PpQ[4].X.im[i],PpQ[3].X.im[i],PpQ[2].X.im[i],PpQ[1].X.im[i],PpQ[0].X.im[i]);
            vPpQ.Z.re.limb[i] = _SET(PpQ[7].Z.re[i],PpQ[6].Z.re[i],PpQ[5].Z.re[i],PpQ[4].Z.re[i],PpQ[3].Z.re[i],PpQ[2].Z.re[i],PpQ[1].Z.re[i],PpQ[0].Z.re[i]);
            vPpQ.Z.im.limb[i] = _SET(PpQ[7].Z.im[i],PpQ[6].Z.im[i],PpQ[5].Z.im[i],PpQ[4].Z.im[i],PpQ[3].Z.im[i],PpQ[2].Z.im[i],PpQ[1].Z.im[i],PpQ[0].Z.im[i]);
        }
    }
    xDBLMUL_8x1x1x1w_masked(&R,&vP,k,&vQ,l,&vPmQ,PpQ ? &vPpQ : NULL,kbits,&vA24,&vC24,e0_dbl_mask);
    for (i=0;i<8;i++){
    get_channel_8x1w(S[i].X.re,&R.X.re,i);
    get_channel_8x1w(S[i].X.im,&R.X.im,i);
    get_channel_8x1w(S[i].Z.re,&R.Z.re,i);
    get_channel_8x1w(S[i].Z.im,&R.Z.im,i);
    }
}

void vec_biscalar_8x1w(ec_point_51t *S, const ec_point_51t *P,
                       const ec_point_51t *Q, const ec_point_51t *PmQ,
                       const uint64_t *k, const uint64_t *l,
                       const fp2_vec_t *A24plus, const fp2_vec_t *C24,
                       unsigned kbits,
                       const fp2_vec_t *_A24plus, const fp2_vec_t *_C24)
{
    vec_biscalar_8x1w_precomputed(S, P, Q, PmQ, NULL, k, l,
                                  A24plus, C24, kbits, _A24plus, _C24);
}

// (2x4x1x1)-way curve/isogeny arithmetic (based on (8x1x1)-way Fp2 arithmetic).
// NOTE: (2x4x1x1)-way means each function performs 2 curve/isogeny operation,
// where each curve/isogeny operation performs 4 Fp2 operations, and each Fp2
// operation performs 1 Fp operations and each Fp operation uses 1 lane.

// Adjacent pairs become sum/difference with the supplied nonnegative bias.
// Inputs <2p with bias=2p give outputs <4p; inputs <3p with bias=4p give <7p.
static void mp_hadamard_8x1w(fp8_t *r, const fp8_t *a, const uint64_t bias[FP51_LIMBS])
{
  const __m512i fp51_mask = VSET1(FP51_MASK);

  for (int i = 0; i < FP51_LIMBS; i++) {
    __m512i t = VSHUF(a->limb[i], 0x4E);
    __m512i ri = VMBLEND(0x55, a->limb[i], VSET1(bias[i]));

    ri = VADD(ri, t);
    r->limb[i] = VMSUB(ri, 0x55, ri, a->limb[i]);
  }

  for (int i = 0; i < FP51_LIMBS - 1; i++) {
    r->limb[i + 1] = VADD(r->limb[i + 1], VSRA(r->limb[i], FP51_RADIX));
    r->limb[i] = VAND(r->limb[i], fp51_mask);
  }
}

static void mp2_hadamard_8x1x1w(vfp2_t *r, const vfp2_t *a, const uint64_t bias[FP51_LIMBS])
{
  mp_hadamard_8x1w(&r->re, &a->re, bias);
  mp_hadamard_8x1w(&r->im, &a->im, bias);
}

// [Kp] means each carried real/imaginary component is in [0,Kp).
// Point coordinates and curve constants enter and leave in [2p].
// Level V: R=2^867, 24p<R; M/S results are contracted only at consumers.
// Fp2 multiplication retains its natural imaginary [3p] result.
// Hadamard callers select +2p or +4p from the incoming range.
// 4-way xADD with 2-way Fp2 parallelism inside each point operation.

// INPUT  P,Q,xPQ lanes 7..0 =
//   < XP0 | ZP0 | XP1 | ZP1 | XP2 | ZP2 | XP3 | ZP3 >,
//   < XQ0 | ZQ0 | XQ1 | ZQ1 | XQ2 | ZQ2 | XQ3 | ZQ3 >,
//   < XD0 | ZD0 | XD1 | ZD1 | XD2 | ZD2 | XD3 | ZD3 >.
// OUTPUT R lanes 7..0 =
//   < XR0 | ZR0 | XR1 | ZR1 | XR2 | ZR2 | XR3 | ZR3 >.
void
xADD_4x2x1x1w(vfp2_t *R,
               const vfp2_t *P,
               const vfp2_t *Q,
               const vfp2_t *xPQ)
{
  vfp2_t t1, t2;

  mp2_hadamard_8x1x1w(&t1, P, P51_X2); // t1 = < a0 | b0 | ... | a3 | b3 > [4p]
  mp2_hadamard_8x1x1w(&t2, Q, P51_X2); // t2 = < c0 | d0 | ... | c3 | d3 > [4p]

  // t2 = < d0 | c0 | ... | d3 | c3 > [4p]
  for (int i = 0; i < FP51_LIMBS; i++) {
    t2.re.limb[i] = VSHUF(t2.re.limb[i], 0x4E);
    t2.im.limb[i] = VSHUF(t2.im.limb[i], 0x4E);
  }
  fp2_mul_8x1x1w(&t1, &t1, &t2); // t1 = < u | v > [3p], [4p]*[4p], AB=16

  mp2_hadamard_8x1x1w(&t1, &t1, P51_X4); // t1 = < u0+v0 | u0-v0+4p | ... > [7p]
  fp2_sqr_8x1x1w(&t1, &t1);      // t1 = < r0 | s0 | ... | r3 | s3 > [7p]

  // t2 = < ZD0 | XD0 | ... | ZD3 | XD3 > [2p]
  for (int i = 0; i < FP51_LIMBS; i++) {
    t2.re.limb[i] = VSHUF(xPQ->re.limb[i], 0x4E);
    t2.im.limb[i] = VSHUF(xPQ->im.limb[i], 0x4E);
  }
  fp2_mul_8x1x1w(R, &t1, &t2); // R = < ZD*r | XD*s > [2p], raw S8 times [2p], naturally <2p
}

// 4-way xDBL with 2-way Fp2 parallelism inside each point operation.
// A24plus is A+2C and C24 is 4C; neither coordinate is affine-normalized here.

// INPUT  P lanes 7..0 =
//   < XP0 | ZP0 | XP1 | ZP1 | XP2 | ZP2 | XP3 | ZP3 >.
// INPUT  A24plus_C24 lanes 7..0 =
//   < A24plus0 | C24_0 | ... | A24plus3 | C24_3 >.
// OUTPUT Q lanes 7..0 =
//   < XQ0 | ZQ0 | XQ1 | ZQ1 | XQ2 | ZQ2 | XQ3 | ZQ3 >.
void
xDBL_4x2x1x1w(vfp2_t *Q,
               const vfp2_t *P,
               const vfp2_t *A24plus_C24)
{
  vfp2_t t1, t2, t3, t4;

  mp2_hadamard_8x1x1w(&t1, P, P51_X2); // t1 = < X+Z | X-Z+2p > [4p]
  fp2_sqr4p_8x1x1w(&t1, &t1);    // t1 = < a=(X+Z)^2 | b=(X-Z)^2 > [3p], input [4p]
  /* Retain both raw S4 representatives: |a_j-b_j|<(1+24/(R/p))p<2p.
   * This is the same correlated-square bound as xDBLADD_4x2x1x1w. */

  mp2_hadamard_8x1x1w(&t2, &t1, P51_X2); // t2 = < a+b [5p] | d=a-b+2p [4p] >

  // t3 = < b [3p] | d [4p] >; t4 = < C24 | A24plus > [2p].
  for (int i = 0; i < FP51_LIMBS; i++) {
    t3.re.limb[i] = VSHUF(t1.re.limb[i], 0x4E);
    t3.im.limb[i] = VSHUF(t1.im.limb[i], 0x4E);
    t3.re.limb[i] = VMBLEND(0x55, t3.re.limb[i], t2.re.limb[i]);
    t3.im.limb[i] = VMBLEND(0x55, t3.im.limb[i], t2.im.limb[i]);
    t4.re.limb[i] = VSHUF(A24plus_C24->re.limb[i], 0x4E);
    t4.im.limb[i] = VSHUF(A24plus_C24->im.limb[i], 0x4E);
  }
  fp2_mul_8x1x1w(&t3, &t3, &t4); // t3 = < u=C24*b | v=A24plus*d > [2p], AB<=8

  mp2_hadamard_8x1x1w(&t4, &t3, P51_X2); // t4 = < u+v | u-v+2p > [4p]

  // t4 = < u [2p] | u+v [4p] >; Q = < a [3p] | d [4p] >.
  for (int i = 0; i < FP51_LIMBS; i++) {
    t4.re.limb[i] = VSHUF(t4.re.limb[i], 0x4E);
    t4.im.limb[i] = VSHUF(t4.im.limb[i], 0x4E);
    t4.re.limb[i] = VMBLEND(0x55, t3.re.limb[i], t4.re.limb[i]);
    t4.im.limb[i] = VMBLEND(0x55, t3.im.limb[i], t4.im.limb[i]);
    Q->re.limb[i] = VMBLEND(0x55, t1.re.limb[i], t2.re.limb[i]);
    Q->im.limb[i] = VMBLEND(0x55, t1.im.limb[i], t2.im.limb[i]);
  }
  /* b+d=a+2p bounds (u+v).im<2.603p. The final imaginary
   * numerator is <25.546p^2<pR, so both outputs are naturally <2p. */
  fp2_mul_8x1x1w(Q, &t4, Q); // Q = < u*a | (u+v)*d > [2p], AB<=16
}

// Four doubles and differential adds; lanes 7..0 = X0,Z0,...,X3,Z3.
// Curve lanes hold A+2C,4C. Carried inputs/outputs <2p; D and curve may
// alias either distinct output P or Q.
void
xDBLADD_4x2x1x1w(vfp2_t *P, vfp2_t *Q, const vfp2_t *D,
                  const vfp2_t *A24plus_C24)
{
    vfp2_t ab, cd, uv, squares, delta, factors, products, next, diff;
    mp2_hadamard_8x1x1w(&ab, P, P51_X2);                /* <a,b> */
    mp2_hadamard_8x1x1w(&cd, Q, P51_X2);                /* <c,d> */
    for (int i = 0; i < FP51_LIMBS; i++) {
        cd.re.limb[i] = VSHUF(cd.re.limb[i], 0x4e);
        cd.im.limb[i] = VSHUF(cd.im.limb[i], 0x4e);
        diff.re.limb[i] = VSHUF(D->re.limb[i], 0x4e);
        diff.im.limb[i] = VSHUF(D->im.limb[i], 0x4e);
        factors.re.limb[i] = VSHUF(A24plus_C24->re.limb[i], 0x4e);
        factors.im.limb[i] = VSHUF(A24plus_C24->im.limb[i], 0x4e);
    }
    fp2_mul_8x1x1w(&uv, &ab, &cd);           /* <ad,bc> */
    fp2_sqr4p_8x1x1w(&squares, &ab);         /* raw <U,V>; no condp */
    /* Level V, rho=R/p>27.61: the correlated raw S4 results satisfy
     * |U_j-V_j| < (1+24/rho)p < 2p. Keep BOTH representatives unchanged. */
    mp2_hadamard_8x1x1w(&delta, &squares, P51_X2);      /* <U+V,e=U-V+2p> */
    for (int i = 0; i < FP51_LIMBS; i++) {
        next.re.limb[i] = VMBLEND(0x55, VSHUF(squares.re.limb[i], 0x4e), delta.re.limb[i]);
        next.im.limb[i] = VMBLEND(0x55, VSHUF(squares.im.limb[i], 0x4e), delta.im.limb[i]);
    }
    fp2_mul_8x1x1w(&products, &next, &factors); /* <f=C24*V,g=A24plus*e>, <2p */
    mp2_hadamard_8x1x1w(&uv, &uv, P51_X4);
    fp2_sqr_8x1x1w(&uv, &uv);               /* raw S8 <(ad+bc)^2,(ad-bc)^2> */
    for (int i = 0; i < FP51_LIMBS; i++) {
        next.re.limb[i] = VMBLEND(0x55, squares.re.limb[i], delta.re.limb[i]);
        next.im.limb[i] = VMBLEND(0x55, squares.im.limb[i], delta.im.limb[i]);
        /* Compute only f+g; the discarded difference needs no bias. */
        factors.re.limb[i] = VMBLEND(0x55, products.re.limb[i],
            VADD(products.re.limb[i], VSHUF(products.re.limb[i], 0x4e)));
        factors.im.limb[i] = VMBLEND(0x55, products.im.limb[i],
            VADD(products.im.limb[i], VSHUF(products.im.limb[i], 0x4e)));
    }
    for (int i = 0; i < FP51_LIMBS-1; i++) {
        factors.re.limb[i+1] = VADD(factors.re.limb[i+1], VSHR(factors.re.limb[i], 51));
        factors.im.limb[i+1] = VADD(factors.im.limb[i+1], VSHR(factors.im.limb[i], 51));
        factors.re.limb[i] = VAND(factors.re.limb[i], VSET1(FP51_MASK));
        factors.im.limb[i] = VAND(factors.im.limb[i], VSET1(FP51_MASK));
    }
    /* V+e=U+2p bounds (f+g).im <2.603p. The final imaginary
     * numerators are <25.546p^2 (double) and <23.700p^2 (add), below pR.
     * Signed REDC and carries remain; all four coordinates naturally <2p. */
    fp2_mul_8x1x1w(P, &next, &factors);
    fp2_mul_8x1x1w(Q, &uv, &diff);
}

// Four independent in-place Montgomery ladders in the same X/Z layout.
void
xMUL_4x2x1x1w(ec_point_51t *P1, ec_point_51t *P2,
                ec_point_51t *P3, ec_point_51t *P4,
                const digit_t *const k[4], unsigned kbits,
                const fp2_vec_t *const A24[4], const fp2_vec_t *const C24[4])
{
    ec_point_51t *out[4] = {P1,P2,P3,P4};
    vfp2_t P, Q, D, curve;
    digit_t prev[4] = {0};
    if (kbits > 64*NWORDS_ORDER) kbits = 64*NWORDS_ORDER;
    for (int i = 0; i < FP51_LIMBS; i++) {
        P.re.limb[i] = VSET(ONE_51[i],0,ONE_51[i],0,ONE_51[i],0,ONE_51[i],0);
        P.im.limb[i] = VZERO;
        Q.re.limb[i] = VSET(P1->X.re[i],P1->Z.re[i],P2->X.re[i],P2->Z.re[i],
                           P3->X.re[i],P3->Z.re[i],P4->X.re[i],P4->Z.re[i]);
        Q.im.limb[i] = VSET(P1->X.im[i],P1->Z.im[i],P2->X.im[i],P2->Z.im[i],
                           P3->X.im[i],P3->Z.im[i],P4->X.im[i],P4->Z.im[i]);
        curve.re.limb[i] = VSET(A24[0]->re[i],C24[0]->re[i],A24[1]->re[i],C24[1]->re[i],
                               A24[2]->re[i],C24[2]->re[i],A24[3]->re[i],C24[3]->re[i]);
        curve.im.limb[i] = VSET(A24[0]->im[i],C24[0]->im[i],A24[1]->im[i],C24[1]->im[i],
                               A24[2]->im[i],C24[2]->im[i],A24[3]->im[i],C24[3]->im[i]);
    }
    D = Q;
    for (int b = (int)kbits-1; b >= -1; b--) {
        __mmask8 mask = 0;
        for (int lane = 0; lane < 4; lane++) {
            digit_t bit = b < 0 ? 0 : (k[lane][b>>6] >> (b&63)) & 1;
            mask |= (__mmask8)((bit^prev[lane])*3u << (6-2*lane));
            prev[lane] = bit;
        }
        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i re = VMXOR(VZERO,mask,P.re.limb[i],Q.re.limb[i]);
            __m512i im = VMXOR(VZERO,mask,P.im.limb[i],Q.im.limb[i]);
            P.re.limb[i] = VXOR(P.re.limb[i],re); Q.re.limb[i] = VXOR(Q.re.limb[i],re);
            P.im.limb[i] = VXOR(P.im.limb[i],im); Q.im.limb[i] = VXOR(Q.im.limb[i],im);
        }
        if (b >= 0) xDBLADD_4x2x1x1w(&P,&Q,&D,&curve);
    }
    for (int lane = 0; lane < 4; lane++) {
        get_channel_8x1w(out[lane]->X.re,&P.re,7-2*lane);
        get_channel_8x1w(out[lane]->X.im,&P.im,7-2*lane);
        get_channel_8x1w(out[lane]->Z.re,&P.re,6-2*lane);
        get_channel_8x1w(out[lane]->Z.im,&P.im,6-2*lane);
    }
}

// E0: A=0. With a=(X+Z)^2 and b=(X-Z)^2, common scaling cancels C:
// (X2:Z2) = (2ab : (a+b)(a-b)). All components enter/leave in [2p].
static void
xDBL_E0_4x2x1x1w(vfp2_t *Q, const vfp2_t *P)
{
  vfp2_t t1, t2, t3, t4;

  mp2_hadamard_8x1x1w(&t1, P, P51_X2); // < X+Z | X-Z+2p > [4p]
  fp2_sqr4p_8x1x1w(&t1, &t1); // < a | b > [3p], square input [4p]
  /* The following a/b Hadamard uses a +2p difference of these squares. */
  fp_condsub_8x1w(&t1.re, &t1.re, P51_X2);
  fp_condsub_8x1w(&t1.im, &t1.im, P51_X2);
  mp2_hadamard_8x1x1w(&t2, &t1, P51_X2); // < a+b | d=a-b+2p > [4p]
  mp2_add_8x1x1w(&t3, &t1, &t1); // < 2a | 2b > [4p], carried
  for (int i = 0; i < FP51_LIMBS; i++) {
    t3.re.limb[i] = VSHUF(t3.re.limb[i], 0x4E);
    t3.im.limb[i] = VSHUF(t3.im.limb[i], 0x4E);
    t4.re.limb[i] = VSHUF(t2.re.limb[i], 0x4E);
    t4.im.limb[i] = VSHUF(t2.im.limb[i], 0x4E);
    t3.re.limb[i] = VMBLEND(0x55, t3.re.limb[i], t4.re.limb[i]);
    t3.im.limb[i] = VMBLEND(0x55, t3.im.limb[i], t4.im.limb[i]);
    Q->re.limb[i] = VMBLEND(0x55, t1.re.limb[i], t2.re.limb[i]);
    Q->im.limb[i] = VMBLEND(0x55, t1.im.limb[i], t2.im.limb[i]);
  }
  // t3 = < 2b [4p] | a+b [4p] >; Q = < a [2p] | d [4p] >.
  /* The Z imaginary numerator is 2ar*ai-2br*bi+2p*(ar+ai+br+bi)
   * <20p^2<pR; the X numerator is <16p^2. Both outputs are naturally <2p. */
  fp2_mul_8x1x1w(Q, &t3, Q); // < 2ab | (a+b)d > [2p], AB<=16
}

// Four independent double-scalar multiplications S_i = [k_i]P_i + [l_i]Q_i.
// INPUT/OUTPUT point lanes 7..0 =
//   < X0 | Z0 | X1 | Z1 | X2 | Z2 | X3 | Z3 >.
// A24plus_C24 lanes 7..0 =
//   < A24plus0 | C24_0 | ... | A24plus3 | C24_3 >,
// where A24plus = A+2C and C24 = 4C.
void
xDBLMUL_4x2x1x1w(vfp2_t *S,
                  const vfp2_t *P,
                  const digit_t k[4][NWORDS_ORDER],
                  const vfp2_t *Q,
                  const digit_t l[4][NWORDS_ORDER],
                  const vfp2_t *xPQ,
                  unsigned kbits,
                  const vfp2_t *A24plus_C24)
{
  uint8_t r_table[4][2 * (64 * NWORDS_ORDER)];
  uint8_t sigma[4][2];
  uint8_t k0[4];
  uint8_t l0[4];
  vfp2_t state[2][3], D1, D2, F1, F2;
  vfp2_t *R = state[0], *T = state[1], *W;
  __mmask8 smask = 0;
  int all_e0 = 1;

  if (kbits > (64 * NWORDS_ORDER)) {
    kbits = (64 * NWORDS_ORDER);
  }
  assert(kbits > 0);

  // Curve coefficients are public. Select the E0 formula once per batch;
  // mixtures containing a non-E0 curve use the generic four-lane formula.
  for (int lane = 0; lane < 4; lane++) {
    fp2_vec_t a, c;
    get_channel_8x1w(a.re, &A24plus_C24->re, 7 - 2*lane);
    get_channel_8x1w(a.im, &A24plus_C24->im, 7 - 2*lane);
    get_channel_8x1w(c.re, &A24plus_C24->re, 6 - 2*lane);
    get_channel_8x1w(c.im, &A24plus_C24->im, 6 - 2*lane);
    all_e0 &= ec_is_e0(&a, &c);
  }

  for (int lane = 0; lane < 4; lane++) {
    scalar_recode(r_table[lane], sigma[lane], &k0[lane], &l0[lane],
                  k[lane], l[lane], kbits);
  }

  // R0 = (1:0) [2p]; R1/R2, D1/D2, F1/F2 remain [2p].
  for (int i = 0; i < FP51_LIMBS; i++) {
    R[0].re.limb[i] = VSET(ONE_51[i], 0, ONE_51[i], 0,
                           ONE_51[i], 0, ONE_51[i], 0);
    R[0].im.limb[i] = VZERO;
  }

  /* Slot lane occupies physical lanes 7-2*lane and 6-2*lane. */
  for (int lane = 0; lane < 4; lane++) {
    smask |= (__mmask8)((sigma[lane][0] & 1u) * 3u << (6 - 2 * lane));
  }
  {
    // R1 = sigma0 ? Q : P; R2 = sigma0 ? P : Q; D1/D2/F2 [2p].
    for (int i = 0; i < FP51_LIMBS; i++) {
      R[1].re.limb[i] = VMBLEND(smask, P->re.limb[i], Q->re.limb[i]);
      R[1].im.limb[i] = VMBLEND(smask, P->im.limb[i], Q->im.limb[i]);
      R[2].re.limb[i] = VMBLEND(smask, Q->re.limb[i], P->re.limb[i]);
      R[2].im.limb[i] = VMBLEND(smask, Q->im.limb[i], P->im.limb[i]);
      D1.re.limb[i] = R[1].re.limb[i];
      D1.im.limb[i] = R[1].im.limb[i];
      D2.re.limb[i] = R[2].re.limb[i];
      D2.im.limb[i] = R[2].im.limb[i];
      F2.re.limb[i] = xPQ->re.limb[i];
      F2.im.limb[i] = xPQ->im.limb[i];
    }
  }

  xADD_4x2x1x1w(&R[2], &R[1], &R[2], xPQ); // R2 = P+Q [2p]
  F1 = R[2]; // P+Q [2p], including all FP51_LIMBS.

  for (int bit_index = (int)kbits - 1; bit_index >= 0; bit_index--) {
    __mmask8 h0mask = 0;
    __mmask8 h1mask = 0;
    __mmask8 rmask = 0;

    for (int lane = 0; lane < 4; lane++) {
      const uint8_t r0 = r_table[lane][2 * (unsigned)bit_index];
      const uint8_t r1 = r_table[lane][2 * (unsigned)bit_index + 1];
      const uint8_t h = (uint8_t)(r0 + r1);

      h0mask |= (__mmask8)((h & 1u) * 3u << (6 - 2 * lane));
      h1mask |= (__mmask8)((h >> 1) * 3u << (6 - 2 * lane));
      rmask |= (__mmask8)((r1 & 1u) * 3u << (6 - 2 * lane));
    }

    {
      // T0 = R[h] [2p], with h in {0,1,2}.
      for (int i = 0; i < FP51_LIMBS; i++) {
        T[0].re.limb[i] = VMBLEND(h0mask, R[0].re.limb[i], R[1].re.limb[i]);
        T[0].im.limb[i] = VMBLEND(h0mask, R[0].im.limb[i], R[1].im.limb[i]);
        T[0].re.limb[i] = VMBLEND(h1mask, T[0].re.limb[i], R[2].re.limb[i]);
        T[0].im.limb[i] = VMBLEND(h1mask, T[0].im.limb[i], R[2].im.limb[i]);
      }
    }
    if (all_e0) {
      xDBL_E0_4x2x1x1w(&T[0], &T[0]); // T0 [2p] -> [2p], one product
    } else {
      xDBL_4x2x1x1w(&T[0], &T[0], A24plus_C24); // T0 [2p] -> [2p]
    }

    {
      // T1/T2 are the adjacent state pair selected by r_{2i+1}.
      for (int i = 0; i < FP51_LIMBS; i++) {
        T[1].re.limb[i] = VMBLEND(rmask, R[0].re.limb[i], R[1].re.limb[i]);
        T[1].im.limb[i] = VMBLEND(rmask, R[0].im.limb[i], R[1].im.limb[i]);
        T[2].re.limb[i] = VMBLEND(rmask, R[1].re.limb[i], R[2].re.limb[i]);
        T[2].im.limb[i] = VMBLEND(rmask, R[1].im.limb[i], R[2].im.limb[i]);
      }

      // Swap the adjacent edge differences for instances with r_{2i+1}=1.
      for (int i = 0; i < FP51_LIMBS; i++) {
        __m512i c;

        c = VMXOR(VZERO, rmask, D1.re.limb[i], D2.re.limb[i]);
        D1.re.limb[i] = VXOR(D1.re.limb[i], c);
        D2.re.limb[i] = VXOR(D2.re.limb[i], c);
        c = VMXOR(VZERO, rmask, D1.im.limb[i], D2.im.limb[i]);
        D1.im.limb[i] = VXOR(D1.im.limb[i], c);
        D2.im.limb[i] = VXOR(D2.im.limb[i], c);
      }
    }

    xADD_4x2x1x1w(&T[1], &T[1], &T[2], &D1); // T1 [2p]
    xADD_4x2x1x1w(&T[2], &R[0], &R[2], &F1); // T2 [2p]

    {
      // Swap P+Q/P-Q diagonal differences for instances with h odd.
      for (int i = 0; i < FP51_LIMBS; i++) {
        __m512i c;

        c = VMXOR(VZERO, h0mask, F1.re.limb[i], F2.re.limb[i]);
        F1.re.limb[i] = VXOR(F1.re.limb[i], c);
        F2.re.limb[i] = VXOR(F2.re.limb[i], c);
        c = VMXOR(VZERO, h0mask, F1.im.limb[i], F2.im.limb[i]);
        F1.im.limb[i] = VXOR(F1.im.limb[i], c);
        F2.im.limb[i] = VXOR(F2.im.limb[i], c);
      }
    }

    W = R;
    R = T;
    T = W;
  }

  {
    __mmask8 evenmask = 0;
    __mmask8 oddmask = 0;

    for (int lane = 0; lane < 4; lane++) {
      evenmask |= (__mmask8)(((k0[lane] ^ 1u) & (l0[lane] ^ 1u)) * 3u << (6 - 2 * lane));
      oddmask |= (__mmask8)((k0[lane] & l0[lane]) * 3u << (6 - 2 * lane));
    }

    {
      // S [2p]: select R0/R1/R2 by scalar parity, preserving carried limbs.
      for (int i = 0; i < FP51_LIMBS; i++) {
        S->re.limb[i] = VMBLEND(evenmask, R[1].re.limb[i], R[0].re.limb[i]);
        S->im.limb[i] = VMBLEND(evenmask, R[1].im.limb[i], R[0].im.limb[i]);
        S->re.limb[i] = VMBLEND(oddmask, S->re.limb[i], R[2].re.limb[i]);
        S->im.limb[i] = VMBLEND(oddmask, S->im.limb[i], R[2].im.limb[i]);
      }
    }
  }
}

// INPUT  a = < H | G | F | E | D | C | B | A >
// OUTPUT r = < D | E | E | D | A | B | B | A >
static void fp2align2_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->re.limb[i] = VPERM(a->re.limb[i], 0x14);
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->im.limb[i] = VPERM(a->im.limb[i], 0x14);
    }
}

// INPUT  a = < D | C | B | A >
//        b = < H | G | F | E >
//        c = < L | K | J | I >
// OUTPUT r = < D | C | F | A >
//        s = < L | K | E | I >
static void fp2premix_8x1x1w(vfp2_t *r, vfp2_t *s, const vfp2_t *a, const vfp2_t *b, const vfp2_t *c)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        const __m512i bi = VSHUF(b->re.limb[i], 0x4E);

        r->re.limb[i] = VMBLEND(0x22, a->re.limb[i], b->re.limb[i]);
        s->re.limb[i] = VMBLEND(0x22, c->re.limb[i], bi);
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        const __m512i bi = VSHUF(b->im.limb[i], 0x4E);

        r->im.limb[i] = VMBLEND(0x22, a->im.limb[i], b->im.limb[i]);
        s->im.limb[i] = VMBLEND(0x22, c->im.limb[i], bi);
    }
}

// INPUT  a = < D | C | B | A >: D,C,A<2p and B<3p.
//        b = < H | G | F | E >: all components <2p.
// OUTPUT r = < D | C | F-E | 2B+A >: carried components <2p.
static void fppostmix_8x1w(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
  __m512i smask;
  const __m512i fp51_mask = VSET1(FP51_MASK);

  for (int i = 0; i < FP51_LIMBS; i++) {
    __m512i t = VSHUF(VADD(a->limb[i], a->limb[i]), 0x4E);
    __m512i s = VSHUF(b->limb[i], 0x4E);

    t = VADD(t, a->limb[i]);
    s = VSUB(VADD(b->limb[i], VSET1(P51_X2[i])), s);
    r->limb[i] = VMBLEND(0x22, a->limb[i], s);
    r->limb[i] = VMBLEND(0x11, r->limb[i], t);
  }

  // Normalize the mixed postmix output with three carry-propagation passes.

  // r = r - 4p
  for (int i = 0; i < FP51_LIMBS; i++) {
    r->limb[i] = VSUB(r->limb[i], VSET1(P51_X4[i]));
  }

  // carry propagation
  for (int i = 0; i < FP51_LIMBS - 1; i++) {
    r->limb[i + 1] = VADD(r->limb[i + 1], VSRA(r->limb[i], FP51_RADIX));
    r->limb[i] = VAND(r->limb[i], fp51_mask);
  }

  // if r is non-negative, smask = all-0
  // if r is     negative, smask = all-1
  smask = VSRA(r->limb[FP51_LIMBS - 1], 63);
  // r = r + (4p & smask)
  for (int i = 0; i < FP51_LIMBS; i++) {
    r->limb[i] = VADD(r->limb[i], VAND(VSET1(P51_X4[i]), smask));
  }
  // Mixed output was <8p; the first correction leaves every lane <4p.

  // r = r - 2p
  for (int i = 0; i < FP51_LIMBS; i++) {
    r->limb[i] = VSUB(r->limb[i], VSET1(P51_X2[i]));
  }

  // carry propagation
  for (int i = 0; i < FP51_LIMBS - 1; i++) {
    r->limb[i + 1] = VADD(r->limb[i + 1], VSRA(r->limb[i], FP51_RADIX));
    r->limb[i] = VAND(r->limb[i], fp51_mask);
  }

  // if r is non-negative, smask = all-0
  // if r is     negative, smask = all-1
  smask = VSRA(r->limb[FP51_LIMBS - 1], 63);
  // r = r + (2p & smask)
  for (int i = 0; i < FP51_LIMBS; i++) {
    r->limb[i] = VADD(r->limb[i], VAND(VSET1(P51_X2[i]), smask));
  }
  // r =  < D  | C  | F-E | 2B+A >
  //        2p | 2p | 2p  | 2p

  // carry propagation
  for (int i = 0; i < FP51_LIMBS - 1; i++) {
    r->limb[i + 1] = VADD(r->limb[i + 1], VSRA(r->limb[i], FP51_RADIX));
    r->limb[i] = VAND(r->limb[i], fp51_mask);
  }
}

static void fp2postmix_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b)
{
  fppostmix_8x1w(&r->re, &a->re, &b->re);
  fppostmix_8x1w(&r->im, &a->im, &b->im);
}

// Here we use the algorithm presented in [HEY20] and try to keep our implementation
// as same as [HEY20] implementation.
void xDBLADD_2x4x1x1w(vfp2_t *x3z3x2z2, const vfp2_t *z1x1_A)
{
  vfp2_t z2x2x2z2, x5z5x4z4, z1x1x2A, x5z5z2z4, x7z7x6z6;

  mp2_hadamard_8x1x1w(x3z3x2z2, x3z3x2z2, P51_X2);            // x3z3x2z2 = x3+z3 | x3-z3 | x2+z2 | x2-z2
  fp2align2_8x1x1w(&z2x2x2z2, x3z3x2z2);               // z2x2x2z2 = x2-z2 | x2+z2 | x2+z2 | x2-z2
  fp2_mul_8x1x1w(x3z3x2z2, x3z3x2z2, &z2x2x2z2);   // x3z3x2z2 = (x3+z3)(x2-z2) | (x3-z3)(x2+z2) | (x2+z2)^2 | (x2-z2)^2
  /* The next Hadamard uses a +2p difference of these products. */
  fp_condsub_8x1w(&x3z3x2z2->im, &x3z3x2z2->im, P51_X2);
  mp2_hadamard_8x1x1w(x3z3x2z2, x3z3x2z2, P51_X2);            // x3z3x2z2 = 2(x2x3-z2z3) | 2(x2z3-x3z2) | 2(x2^2+z2^2) | 4x2z2
  fp2_sqr4p_8x1x1w(&x5z5x4z4, x3z3x2z2);             // x5z5x4z4 = 4(x2x3-z2z3)^2 | 4(x2z3-x3z2)^2 | 4(x2^2+z2^2)^2 | 16 x2^2 z2^2
  /* The later postmix forms a +2p difference of these squares. */
  fp_condsub_8x1w(&x5z5x4z4.re, &x5z5x4z4.re, P51_X2);
  fp_condsub_8x1w(&x5z5x4z4.im, &x5z5x4z4.im, P51_X2);
  fp2premix_8x1x1w(&z1x1x2A, &x5z5z2z4, z1x1_A, x3z3x2z2, &x5z5x4z4); // z1x1x2A = z1 | x1 | 2(x2^2+z2^2) | A, x5z5z2z4 = 4(x2x3-z2z3)^2 | 4(x2z3-x3z2)^2 | 4x2z2 | 16 x2^2 z2^2
  fp2_mul_8x1x1w(&x7z7x6z6, &z1x1x2A, &x5z5z2z4);    // x7z7x6z6 = z1(x2x3-z2z3)^2 | x1(x2z3-x3z2)^2 | 2x2z2(x2^2+z2^2) | 4A x2^2 z2^2
  /* Only sigma*epsilon can reach 3p. Postmix accepts 2B+A<8p and
   * restores the next loop's <2p bound with one 4p and one 2p correction. */
  fp2postmix_8x1x1w(x3z3x2z2, &x7z7x6z6, &x5z5x4z4);    // x3z3x2z2 = z1(x2x3-z2z3)^2 | x1(x2z3-x3z2)^2 | 4(x2^2-z2^2)^2 | 4x2z2(x2^2+z2^2+A x2^2 z2^2)
}

// xMUL_2x4x1x1w: two independent Montgomery ladders over the HEY20
// xDBLADD_2x4x1x1w schedule.

// INPUT  state x3z3x2z2 lanes 7..0 after packing:
//   < R1_0.X | R1_0.Z | R0_0.X | R0_0.Z | R1_1.X | R1_1.Z | R0_1.X | R0_1.Z >
// INPUT  diff z1x1_A lanes 7..0:
//   < P0.Z | P0.X | 0 | A0 | P1.Z | P1.X | 0 | A1 >
// OUTPUT Q0,Q1 are the final R0 lanes, i.e. [k0]P0 and [k1]P1.
void
xMUL_2x4x1x1w(ec_point_51t *Q0, ec_point_51t *Q1,
              const ec_point_51t *P0, const ec_point_51t *P1,
              const digit_t k0[NWORDS_ORDER], const digit_t k1[NWORDS_ORDER],
              unsigned kbits,
              const fp2_vec_t *A0, const fp2_vec_t *A1)
{
  enum { SCALAR_WORDS = NWORDS_ORDER, SCALAR_MAXBITS = 64 * SCALAR_WORDS };
  vfp2_t x3z3x2z2, z1x1_A;
  const __m512i swap_idx = VSET(5, 4, 7, 6, 1, 0, 3, 2);
  digit_t prev0 = 0, prev1 = 0;
  int i;

  if (kbits > SCALAR_MAXBITS) kbits = SCALAR_MAXBITS;

  for (i = 0; i < FP51_LIMBS; i++) {
    // R0_i = (1:0), R1_i = P_i.
    x3z3x2z2.re.limb[i] = _SET(P0->X.re[i], P0->Z.re[i], ONE_51[i], 0,
                               P1->X.re[i], P1->Z.re[i], ONE_51[i], 0);
    x3z3x2z2.im.limb[i] = _SET(P0->X.im[i], P0->Z.im[i], 0, 0,
                               P1->X.im[i], P1->Z.im[i], 0, 0);

    // Fixed difference point for each ladder, plus affine Montgomery A.
    z1x1_A.re.limb[i] = _SET(P0->Z.re[i], P0->X.re[i], 0, A0->re[i],
                             P1->Z.re[i], P1->X.re[i], 0, A1->re[i]);
    z1x1_A.im.limb[i] = _SET(P0->Z.im[i], P0->X.im[i], 0, A0->im[i],
                             P1->Z.im[i], P1->X.im[i], 0, A1->im[i]);
  }

  for (int bit_index = (int)kbits - 1; bit_index >= 0; bit_index--) {
    digit_t bit0 = ((k0[bit_index >> 6] >> (bit_index & 63)) & 1u);
    digit_t bit1 = ((k1[bit_index >> 6] >> (bit_index & 63)) & 1u);
    digit_t swap0 = bit0 ^ prev0;
    digit_t swap1 = bit1 ^ prev1;
    const __mmask8 m0 = ((__mmask8)(0 - (swap0 & 1))) & 0xF0;
    const __mmask8 m1 = ((__mmask8)(0 - (swap1 & 1))) & 0x0F;
    const __mmask8 smask = m0 | m1;

    // Conditional R0/R1 swap inside each 4-lane slot.  diff stays fixed.
    for (i = 0; i < FP51_LIMBS; i++) {
      __m512i t0, t1;

      t0 = VPERMV(swap_idx, x3z3x2z2.re.limb[i]);
      t1 = VPERMV(swap_idx, x3z3x2z2.im.limb[i]);
      x3z3x2z2.re.limb[i] = VMBLEND(smask, x3z3x2z2.re.limb[i], t0);
      x3z3x2z2.im.limb[i] = VMBLEND(smask, x3z3x2z2.im.limb[i], t1);
    }

    xDBLADD_2x4x1x1w(&x3z3x2z2, &z1x1_A);

    prev0 = bit0;
    prev1 = bit1;
  }

  {
    const __mmask8 m0 = ((__mmask8)(0 - (prev0 & 1))) & 0xF0;
    const __mmask8 m1 = ((__mmask8)(0 - (prev1 & 1))) & 0x0F;
    const __mmask8 smask = m0 | m1;

    // Final Montgomery-ladder cleanup swap.  R0 remains in lanes 5/4 and 1/0.
    for (i = 0; i < FP51_LIMBS; i++) {
      __m512i t0, t1;

      t0 = VPERMV(swap_idx, x3z3x2z2.re.limb[i]);
      t1 = VPERMV(swap_idx, x3z3x2z2.im.limb[i]);
      x3z3x2z2.re.limb[i] = VMBLEND(smask, x3z3x2z2.re.limb[i], t0);
      x3z3x2z2.im.limb[i] = VMBLEND(smask, x3z3x2z2.im.limb[i], t1);
    }
  }

  get_channel_8x1w(Q0->X.re, &x3z3x2z2.re, 5);
  get_channel_8x1w(Q0->X.im, &x3z3x2z2.im, 5);
  get_channel_8x1w(Q0->Z.re, &x3z3x2z2.re, 4);
  get_channel_8x1w(Q0->Z.im, &x3z3x2z2.im, 4);
  get_channel_8x1w(Q1->X.re, &x3z3x2z2.re, 1);
  get_channel_8x1w(Q1->X.im, &x3z3x2z2.im, 1);
  get_channel_8x1w(Q1->Z.re, &x3z3x2z2.re, 0);
  get_channel_8x1w(Q1->Z.im, &x3z3x2z2.im, 0);
}

// In each 4-lane group, map [0,1,2,3] -> [3,2,2,3] for xADD alignment.
static void fp2align_xadd_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
    const __m512i idx = VSET(4,5,5,4,0,1,1,0); // lanes7..0

    for (int i = 0; i < FP51_LIMBS; i++) {
        r->re.limb[i] = VPERMV(idx, a->re.limb[i]);
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->im.limb[i] = VPERMV(idx, a->im.limb[i]);
    }
}
// INPUT/INOUT xQzQxPzP lanes 7..0 =
//   < XQ1 | ZQ1 | XP1 | ZP1 | XQ0 | ZQ0 | XP0 | ZP0 >
// INPUT zPQxPQ lanes 7..0 =
//   < ZPQ1 | XPQ1 | 0 | 0 | ZPQ0 | XPQ0 | 0 | 0 >
// OUTPUT xQzQxPzP lanes 7,6 and 3,2 contain X/Z(P+Q) for the two groups.
void xADD_2x4x1x1w(vfp2_t *xQzQxPzP, const vfp2_t *zPQxPQ)
{
    vfp2_t a;

    // t = [XQ+ZQ, XQ-ZQ, XP+ZP, XP-ZP]
    // reuse xQzQxPzP as t
    mp2_hadamard_8x1x1w(xQzQxPzP, xQzQxPzP, P51_X2);

    // a = [XP-ZP, XP+ZP, XP+ZP, XP-ZP]
    fp2align_xadd_8x1x1w(&a, xQzQxPzP);

    // m = [ (XQ+ZQ)(XP-ZP), (XQ-ZQ)(XP+ZP), (XP+ZP)^2, (XP-ZP)^2 ]
    // reuse xQzQxPzP as m
    fp2_mul_8x1x1w(xQzQxPzP, xQzQxPzP, &a);

    // h = [ u+v, u-v, *, * ], where u=(XQ+ZQ)(XP-ZP), v=(XQ-ZQ)(XP+ZP).
    // reuse xQzQxPzP as h
    mp2_hadamard_8x1x1w(xQzQxPzP, xQzQxPzP, P51_X4);

    // s = [ (u+v)^2, (u-v)^2, *, * ]
    // reuse xQzQxPzP as s
    fp2_sqr_8x1x1w(xQzQxPzP, xQzQxPzP);
    //   X(P+Q) = ZPQ*(u+v)^2
    //   Z(P+Q) = XPQ*(u-v)^2
    fp2_mul_8x1x1w(xQzQxPzP, xQzQxPzP, zPQxPQ);
}
void vxadd_2x4x1x1w(ec_point_51t *R, ec_point_51t *_R, const ec_point_51t *P, const ec_point_51t *Q, const ec_point_51t *PQ,
                                         const ec_point_51t *_P, const ec_point_51t *_Q,const ec_point_51t *_PQ)
{
    vfp2_t xQzQxPzP, zPQxPQ;

    for (int i= 0; i<FP51_LIMBS;i++){
        // xQzQxPzP layout: < XQ1 | ZQ1 | XP1 | ZP1 | XQ0 | ZQ0 | XP0 | ZP0 >
        // zPQxPQ   : < ZPQ1| XPQ1|0    |0    | ZPQ0| XPQ0| 0    |0   >
        xQzQxPzP.re.limb[i]=_SET(Q->X.re[i],Q->Z.re[i],P->X.re[i],P->Z.re[i],
                                 _Q->X.re[i],_Q->Z.re[i],_P->X.re[i],_P->Z.re[i]);
        xQzQxPzP.im.limb[i]=_SET(Q->X.im[i],Q->Z.im[i],P->X.im[i],P->Z.im[i],
                                 _Q->X.im[i],_Q->Z.im[i],_P->X.im[i],_P->Z.im[i]);

        zPQxPQ.re.limb[i]=_SET(PQ->Z.re[i],PQ->X.re[i],0,0,
                               _PQ->Z.re[i],_PQ->X.re[i],0,0);
        zPQxPQ.im.limb[i]=_SET(PQ->Z.im[i],PQ->X.im[i],0,0,
                               _PQ->Z.im[i],_PQ->X.im[i],0,0);
    }
    xADD_2x4x1x1w(&xQzQxPzP, &zPQxPQ);

    get_channel_8x1w(R->X.re, &xQzQxPzP.re, 7);
    get_channel_8x1w(R->X.im, &xQzQxPzP.im, 7);
    get_channel_8x1w(R->Z.re, &xQzQxPzP.re, 6);
    get_channel_8x1w(R->Z.im, &xQzQxPzP.im, 6);
    get_channel_8x1w(_R->X.re, &xQzQxPzP.re, 3);
    get_channel_8x1w(_R->X.im, &xQzQxPzP.im, 3);
    get_channel_8x1w(_R->Z.re, &xQzQxPzP.re, 2);
    get_channel_8x1w(_R->Z.im, &xQzQxPzP.im, 2);
}

// if swap == 0, then x3z3x2z2, z1x1_A -> x3z3x2z2, z1x1_A
// if swap == 1, then x3z3x2z2, z1x1_A -> x1z1x2z2, z3x3_A
void swap_points_2x4x1x1w(vfp2_t *x3z3x2z2, vfp2_t *z1x1_A ,int swap)
{
  vfp2_t x1z1_A, z3x3x2z2;
  uint8_t mask = ((uint8_t)(-swap)) & 0xCC; // mask = 0x00 or 0xCC
  int i;

  for (i = 0; i < FP51_LIMBS; i++) {
    z3x3x2z2.re.limb[i] = VPERM(x3z3x2z2->re.limb[i], 0xB4);
    z3x3x2z2.im.limb[i] = VPERM(x3z3x2z2->im.limb[i], 0xB4);
    x1z1_A.re.limb[i]   = VPERM(z1x1_A->re.limb[i], 0xB4);
    x1z1_A.im.limb[i]   = VPERM(z1x1_A->im.limb[i], 0xB4);
  }

  for (i = 0; i < FP51_LIMBS; i++) {
    x3z3x2z2->re.limb[i] = VMBLEND(mask, x3z3x2z2->re.limb[i], x1z1_A.re.limb[i]);
    x3z3x2z2->im.limb[i] = VMBLEND(mask, x3z3x2z2->im.limb[i], x1z1_A.im.limb[i]);
    z1x1_A->re.limb[i]   = VMBLEND(mask, z1x1_A->re.limb[i], z3x3x2z2.re.limb[i]);
    z1x1_A->im.limb[i]   = VMBLEND(mask, z1x1_A->im.limb[i], z3x3x2z2.im.limb[i]);
  }
}

// INPUT x3z3x2z2 lanes 7..0 =
//   < X3 | Z3 | X2 | Z2 | X3' | Z3' | X2' | Z2' >
// INPUT z1x1_A lanes 7..0 =
//   < Z1 | X1 | 0 | A | Z1' | X1' | 0 | A' >
void ladder3pt_2x4x1x1w(ec_point_51t *R, ec_point_51t *_R, const ec_point_51t *P, const ec_point_51t *Q, const ec_point_51t *PQ,
                                         const ec_point_51t *_P, const ec_point_51t *_Q,const ec_point_51t *_PQ,
                                         fp2_vec_t *A,fp2_vec_t *_A,
                        const digit_t *m, size_t mbitlen)
{
    // Two simultaneous Montgomery ladders using the HEY20 xDBLADD layout.
    vfp2_t x3z3x2z2, z1x1_A;
    int i,bit,swap,prevbit=0;
    // Initialize lanes 7..0:
    //   x3z3x2z2 = < X3 | Z3 | X2 | Z2 | X3' | Z3' | X2' | Z2' >
    //   z1x1_A   = < Z1 | X1 | 0  | A  | Z1' | X1' | 0   | A'  >
    for (i=0; i<FP51_LIMBS; i++){
        x3z3x2z2.re.limb[i]=_SET(PQ->X.re[i], PQ->Z.re[i], Q->X.re[i], Q->Z.re[i],
                                 _PQ->X.re[i], _PQ->Z.re[i], _Q->X.re[i], _Q->Z.re[i]);
        x3z3x2z2.im.limb[i]=_SET(PQ->X.im[i], PQ->Z.im[i], Q->X.im[i], Q->Z.im[i],
                                 _PQ->X.im[i], _PQ->Z.im[i], _Q->X.im[i], _Q->Z.im[i]);
        z1x1_A.re.limb[i]=_SET(P->Z.re[i], P->X.re[i], 0, A->re[i],
                               _P->Z.re[i], _P->X.re[i], 0, _A->re[i]);
        z1x1_A.im.limb[i]=_SET(P->Z.im[i], P->X.im[i], 0, A->im[i],
                               _P->Z.im[i], _P->X.im[i], 0, _A->im[i]);
    }
    // main loop
    for (i=0;i<mbitlen;i++){
        bit = (m[i >> 6] >> (i & (64-1))) & 1;
        swap = bit ^ prevbit;
        prevbit = bit;
        swap_points_2x4x1x1w(&x3z3x2z2, &z1x1_A, swap);
        xDBLADD_2x4x1x1w(&x3z3x2z2, &z1x1_A);
    }
    swap_points_2x4x1x1w(&x3z3x2z2, &z1x1_A, prevbit);
    // After the final cleanup swap, R is stored in z1x1_A lanes 6/7 and 2/3.
    get_channel_8x1w(R->X.re, &z1x1_A.re, 6);
    get_channel_8x1w(R->X.im, &z1x1_A.im, 6);
    get_channel_8x1w(R->Z.re, &z1x1_A.re, 7);
    get_channel_8x1w(R->Z.im, &z1x1_A.im, 7);
    get_channel_8x1w(_R->X.re, &z1x1_A.re, 2);
    get_channel_8x1w(_R->X.im, &z1x1_A.im, 2);
    get_channel_8x1w(_R->Z.re, &z1x1_A.re, 3);
    get_channel_8x1w(_R->Z.im, &z1x1_A.im, 3);
}
