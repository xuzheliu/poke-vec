#include "curve.h"
#include "fpx.h"

#include <string.h>

static void
cadd_4x2x1w(fp8_t *RX, fp8_t *RZ,
            const fp8_t *PX, const fp8_t *PZ,
            const fp8_t *QX, const fp8_t *QZ,
            const fp8_t *ixPQ)
{
    fp8_t t0, t1, t2, t3;

    mp_add8x1w(&t0, PX, PZ);   // t0 = XP+ZP [4p], consumed by mul
    mp_subadd8x1w(&t1, PX, PZ, P51_X2); // t1 = XP-ZP [4p], consumed by mul
    mp_add8x1w(&t2, QX, QZ);   // t2 = XQ+ZQ [4p], consumed by mul
    mp_subadd8x1w(&t3, QX, QZ, P51_X2); // t3 = XQ-ZQ [4p], consumed by mul
    fp2_mul_4x2x1w(&t0, &t0, &t3);
    fp2_mul_4x2x1w(&t1, &t1, &t2);
    /* Raw products have re<2p and im<ip, i=1+32/(R/p).
     * Bias real differences by 2p and imaginary differences by 4p. */
    mp_add8x1w(&t2, &t0, &t1); // Sum: re<4p, im<2ip.
    for (int i = 0; i < FP51_LIMBS; i++) {
        const __m512i bias = VSET(P51_X4[i], P51_X2[i], P51_X4[i], P51_X2[i],
                                  P51_X4[i], P51_X2[i], P51_X4[i], P51_X2[i]);
        t3.limb[i] = VADD(VSUB(t0.limb[i], t1.limb[i]), bias);
    }
    for (int i = 0; i < FP51_LIMBS - 1; i++) {
        t3.limb[i + 1] = VADD(t3.limb[i + 1], VSRA(t3.limb[i], FP51_RADIX));
        t3.limb[i] = VAND(t3.limb[i], VSET1(FP51_MASK));
    } // Difference: re<4p, im<(4+i)p.
    /* S8 real numerator <64p^2, imaginary <8(4+i)p^2: both outputs <4p. */
    fp2_sqr_4x2x1w(RZ, &t3);
    /* RZ feeds the next ladder iteration without another multiplication. */
    fp_condsub_8x1w(RZ, RZ, P51_X2);
    fp2_sqr_4x2x1w(&t2, &t2);
    fp2_mul_4x2x1w(RX, ixPQ, &t2);
}

static void
cdbl_4x2x1w(fp8_t *QX, fp8_t *QZ,
            const fp8_t *PX, const fp8_t *PZ,
            const fp8_t *A24)
{
    fp8_t t0, t1, t2;

    mp_add8x1w(&t0, PX, PZ);   // t0 = X+Z [4p], consumed by sqr
    fp2_sqr4p_4x2x1w(&t0, &t0);
    mp_subadd8x1w(&t1, PX, PZ, P51_X2); // t1 = X-Z [4p], consumed by sqr
    fp2_sqr4p_4x2x1w(&t1, &t1);
    /* The +2p difference subtracts t1, so t1 must be below 2p. */
    fp_condsub_8x1w(&t1, &t1, P51_X2);
    mp_subadd8x1w(&t2, &t0, &t1, P51_X2);     // t2 = (X+Z)^2-(X-Z)^2+2p [5p], consumed by mul
    fp2_mul_4x2x1w(QX, &t0, &t1);
    fp2_mul_4x2x1w(&t0, &t2, A24);
    mp_add8x1w(&t0, &t0, &t1);       // t0 = A24*t2+(X-Z)^2 [4p], consumed by mul
    /* For u=(X+Z)^2<(r,i)p, v<2p and d=u-v+2p, the mixed term
     * d.re*v.im+d.im*v.re is at most 2(r+i)p^2 (the four v corners).
     * With r=1+36/(R/p), i=1+32/(R/p), the full imaginary numerator
     * is <[2(r+i)+(r+2)*(1+2*(r+i+4)/(R/p))+2(i+2)]p^2<24.185p^2<pR. */
    fp2_mul_4x2x1w(QZ, &t0, &t2); // d*(A24*d+v), naturally <2p.
}

static void
cadd_2x4x1w(fp8_t *RX, fp8_t *RZ,
            const fp8_t *PX, const fp8_t *PZ,
            const fp8_t *QX, const fp8_t *QZ,
            const fp8_t *ixPQ)
{
    fp8_t t0, t1, t2, t3;

    // The input linear forms are <4p; raw 2x4 products and squares are <4p.

    mp_add8x1w(&t0, PX, PZ); // t0 = XP+ZP
    mp_subadd8x1w(&t1, PX, PZ, P51_X2); // t1 = XP-ZP
    mp_add8x1w(&t2, QX, QZ); // t2 = XQ+ZQ
    mp_subadd8x1w(&t3, QX, QZ, P51_X2); // t3 = XQ-ZQ
    fp2_mul_2x4x1w(&t0, &t0, &t3);     // t0 = (XP+ZP)(XQ-ZQ)
    fp2_mul_2x4x1w(&t1, &t1, &t2);     // t1 = (XP-ZP)(XQ+ZQ)
    /* The next squares require factors below sqrt(pR), so form <4p linear terms. */
    fp_condsub_8x1w(&t0, &t0, P51_X2);
    fp_condsub_8x1w(&t1, &t1, P51_X2);
    mp_add8x1w(&t2, &t0, &t1);     // t2 = u+v
    mp_subadd8x1w(&t3, &t0, &t1, P51_X2);     // t3 = u-v
    fp2_sqr_2x4x1w(RZ, &t3);        // Z = (u-v)^2
    fp2_sqr_2x4x1w(&t2, &t2);          // t2 = (u+v)^2
    fp2_mul_2x4x1w(RX, ixPQ, &t2);  // X = ix(P-Q)*(u+v)^2
    /* Both outputs become subtrahends in the next ladder iteration. */
    fp_condsub_8x1w(RX, RX, P51_X2);
    fp_condsub_8x1w(RZ, RZ, P51_X2);
}

static void
cdbl_2x4x1w(fp8_t *QX, fp8_t *QZ,
            const fp8_t *PX, const fp8_t *PZ,
            const fp8_t *A24)
{
    fp8_t t0, t1, t2;

    // The input linear forms are <4p; raw 2x4 products and squares are <4p.

    mp_add8x1w(&t0, PX, PZ);
    fp2_sqr_2x4x1w(&t0, &t0);
    mp_subadd8x1w(&t1, PX, PZ, P51_X2);
    fp2_sqr_2x4x1w(&t1, &t1);
    /* t1 is the subtrahend of a +2p difference; t2 then remains <6p. */
    fp_condsub_8x1w(&t1, &t1, P51_X2);
    mp_subadd8x1w(&t2, &t0, &t1, P51_X2);
    fp2_mul_2x4x1w(QX, &t0, &t1);
    fp2_mul_2x4x1w(&t0, &t2, A24);
    /* Keep the final factors below 4p and 6p, with product <24p^2<pR. */
    fp_condsub_8x1w(&t0, &t0, P51_X2);
    mp_add8x1w(&t0, &t0, &t1);
    fp2_mul_2x4x1w(QZ, &t0, &t2);
    /* Both outputs become subtrahends in the next ladder iteration. */
    fp_condsub_8x1w(QX, QX, P51_X2);
    fp_condsub_8x1w(QZ, QZ, P51_X2);
}

static void
cadd_8x1x1x1w(vpoint_proj_t *R, const vpoint_proj_t *P, const vpoint_proj_t *Q, const vfp2_t *ixPQ)
{
    vfp2_t t0, t1, t2, t3;

    mp2_add_8x1x1w(&t0, &P->X, &P->Z);   // t0 = XP+ZP [4p], consumed by mul
    mp2_subadd2p_8x1x1w(&t1, &P->X, &P->Z); // t1 = XP-ZP [4p], consumed by mul
    mp2_add_8x1x1w(&t2, &Q->X, &Q->Z);   // t2 = XQ+ZQ [4p], consumed by mul
    mp2_subadd2p_8x1x1w(&t3, &Q->X, &Q->Z); // t3 = XQ-ZQ [4p], consumed by mul
    fp2_mul_8x1x1w(&t0, &t0, &t3);
    fp2_mul_8x1x1w(&t1, &t1, &t2);
    /* Raw products have re<2p and im<ip, i=1+32/(R/p).
     * Different component biases keep the real S8 input below 4p. */
    mp2_add_8x1x1w(&t2, &t0, &t1); // Sum: re<4p, im<2ip.
    mp_subadd8x1w(&t3.re, &t0.re, &t1.re, P51_X2);
    mp_subadd8x1w(&t3.im, &t0.im, &t1.im, P51_X4); // Diff: re<4p, im<(4+i)p.
    /* S8 real numerator <64p^2, imaginary <8(4+i)p^2: both outputs <4p. */
    fp2_sqr_8x1x1w(&R->Z, &t3);
    /* R.Z feeds the next ladder iteration without another multiplication. */
    fp_condsub_8x1w(&R->Z.re, &R->Z.re, P51_X2);
    fp_condsub_8x1w(&R->Z.im, &R->Z.im, P51_X2);
    fp2_sqr_8x1x1w(&t2, &t2);
    fp2_mul_8x1x1w(&R->X, ixPQ, &t2);
}

static void
cdbl_8x1x1x1w(vpoint_proj_t *Q, const vpoint_proj_t *P, const vfp2_t *A24)
{
    vfp2_t t0, t1, t2;

    mp2_add_8x1x1w(&t0, &P->X, &P->Z);   // t0 = X+Z [4p], consumed by sqr
    fp2_sqr4p_8x1x1w(&t0, &t0);
    mp2_subadd2p_8x1x1w(&t1, &P->X, &P->Z); // t1 = X-Z [4p], consumed by sqr
    fp2_sqr4p_8x1x1w(&t1, &t1);
    /* The +2p difference subtracts t1, so t1 must be below 2p. */
    fp_condsub_8x1w(&t1.re, &t1.re, P51_X2);
    fp_condsub_8x1w(&t1.im, &t1.im, P51_X2);
    mp2_subadd2p_8x1x1w(&t2, &t0, &t1);     // t2 = (X+Z)^2-(X-Z)^2+2p [5p], consumed by mul
    fp2_mul_8x1x1w(&Q->X, &t0, &t1);
    fp2_mul_8x1x1w(&t0, &t2, A24);
    mp2_add_8x1x1w(&t0, &t0, &t1);       // t0 = A24*t2+(X-Z)^2 [4p], consumed by mul
    /* For u<(r,i)p, v<2p and d=u-v+2p, the four v corners give
     * d.re*v.im+d.im*v.re<=2(r+i)p^2. With r=1+36/(R/p), i=1+32/(R/p),
     * the full imaginary numerator is <24.185p^2<pR, as in cdbl_4x2x1w. */
    fp2_mul_8x1x1w(&Q->Z, &t0, &t2); // d*(A24*d+v), naturally <2p.
}

void
ladder_8x1x1x1w(ec_point_51t QnP[8],
                          ec_point_51t nP[8],
                          const ec_point_51t P[8],
                          const ec_point_51t Q[8],
                          const ec_point_51t PQ[8],
                          const fp2_vec_t ixP[8],
                          const fp2_vec_t ixQ[8],
                          const fp2_vec_t ixPQ[8],
                          const fp2_vec_t A24[8],
                          const digit_t *m,
                          size_t mbitlen)
{
    vpoint_proj_t S0, S1, T, R;
    vfp2_t vixP, vixQ, vixPQ, vA24;

    (void)PQ;

    {
        for (int i = 0; i < FP51_LIMBS; i++) {
            S0.X.re.limb[i] = VSET1(R51[i]);
            S0.X.im.limb[i] = VZERO;
        }
        {
            memset(&S0.Z, 0, sizeof(*&S0.Z));
        }
    }
    // Pack eight projective points in physical lane order for the vector kernel:
    // lanes 7..0 = in[7] | in[6] | ... | in[0].
    for (int i = 0; i < FP51_LIMBS; i++) {
        S1.X.re.limb[i] = VSET(P[7].X.re[i], P[6].X.re[i], P[5].X.re[i], P[4].X.re[i],
                               P[3].X.re[i], P[2].X.re[i], P[1].X.re[i], P[0].X.re[i]);
        S1.X.im.limb[i] = VSET(P[7].X.im[i], P[6].X.im[i], P[5].X.im[i], P[4].X.im[i],
                               P[3].X.im[i], P[2].X.im[i], P[1].X.im[i], P[0].X.im[i]);
        S1.Z.re.limb[i] = VSET(P[7].Z.re[i], P[6].Z.re[i], P[5].Z.re[i], P[4].Z.re[i],
                               P[3].Z.re[i], P[2].Z.re[i], P[1].Z.re[i], P[0].Z.re[i]);
        S1.Z.im.limb[i] = VSET(P[7].Z.im[i], P[6].Z.im[i], P[5].Z.im[i], P[4].Z.im[i],
                               P[3].Z.im[i], P[2].Z.im[i], P[1].Z.im[i], P[0].Z.im[i]);
    }
    // Pack eight projective points in physical lane order for the vector kernel:
    // lanes 7..0 = in[7] | in[6] | ... | in[0].
    for (int i = 0; i < FP51_LIMBS; i++) {
        T.X.re.limb[i] = VSET(Q[7].X.re[i], Q[6].X.re[i], Q[5].X.re[i], Q[4].X.re[i],
                              Q[3].X.re[i], Q[2].X.re[i], Q[1].X.re[i], Q[0].X.re[i]);
        T.X.im.limb[i] = VSET(Q[7].X.im[i], Q[6].X.im[i], Q[5].X.im[i], Q[4].X.im[i],
                              Q[3].X.im[i], Q[2].X.im[i], Q[1].X.im[i], Q[0].X.im[i]);
        T.Z.re.limb[i] = VSET(Q[7].Z.re[i], Q[6].Z.re[i], Q[5].Z.re[i], Q[4].Z.re[i],
                              Q[3].Z.re[i], Q[2].Z.re[i], Q[1].Z.re[i], Q[0].Z.re[i]);
        T.Z.im.limb[i] = VSET(Q[7].Z.im[i], Q[6].Z.im[i], Q[5].Z.im[i], Q[4].Z.im[i],
                              Q[3].Z.im[i], Q[2].Z.im[i], Q[1].Z.im[i], Q[0].Z.im[i]);
    }
    // lanes 7..0 = in[7] | in[6] | ... | in[0].
    for (int i = 0; i < FP51_LIMBS; i++) {
        vixP.re.limb[i] = VSET(ixP[7].re[i], ixP[6].re[i], ixP[5].re[i], ixP[4].re[i],
                               ixP[3].re[i], ixP[2].re[i], ixP[1].re[i], ixP[0].re[i]);
        vixP.im.limb[i] = VSET(ixP[7].im[i], ixP[6].im[i], ixP[5].im[i], ixP[4].im[i],
                               ixP[3].im[i], ixP[2].im[i], ixP[1].im[i], ixP[0].im[i]);
    }
    // lanes 7..0 = in[7] | in[6] | ... | in[0].
    for (int i = 0; i < FP51_LIMBS; i++) {
        vixQ.re.limb[i] = VSET(ixQ[7].re[i], ixQ[6].re[i], ixQ[5].re[i], ixQ[4].re[i],
                               ixQ[3].re[i], ixQ[2].re[i], ixQ[1].re[i], ixQ[0].re[i]);
        vixQ.im.limb[i] = VSET(ixQ[7].im[i], ixQ[6].im[i], ixQ[5].im[i], ixQ[4].im[i],
                               ixQ[3].im[i], ixQ[2].im[i], ixQ[1].im[i], ixQ[0].im[i]);
    }
    // lanes 7..0 = in[7] | in[6] | ... | in[0].
    for (int i = 0; i < FP51_LIMBS; i++) {
        vixPQ.re.limb[i] = VSET(ixPQ[7].re[i], ixPQ[6].re[i], ixPQ[5].re[i], ixPQ[4].re[i],
                                ixPQ[3].re[i], ixPQ[2].re[i], ixPQ[1].re[i], ixPQ[0].re[i]);
        vixPQ.im.limb[i] = VSET(ixPQ[7].im[i], ixPQ[6].im[i], ixPQ[5].im[i], ixPQ[4].im[i],
                                ixPQ[3].im[i], ixPQ[2].im[i], ixPQ[1].im[i], ixPQ[0].im[i]);
    }
    // lanes 7..0 = in[7] | in[6] | ... | in[0].
    for (int i = 0; i < FP51_LIMBS; i++) {
        vA24.re.limb[i] = VSET(A24[7].re[i], A24[6].re[i], A24[5].re[i], A24[4].re[i],
                               A24[3].re[i], A24[2].re[i], A24[1].re[i], A24[0].re[i]);
        vA24.im.limb[i] = VSET(A24[7].im[i], A24[6].im[i], A24[5].im[i], A24[4].im[i],
                               A24[3].im[i], A24[2].im[i], A24[1].im[i], A24[0].im[i]);
    }

    // Direct 8x cubical ladder recurrence:
    // S0=nP, S1=(n+1)P, T=Q+nP.  Each bit updates T and doubles the selected S.
    for (size_t i = mbitlen; i > 0; i--) {
        const size_t bitpos = i - 1;
        const int bit = (int)((m[bitpos / RADIX] >> (bitpos % RADIX)) & 1);

        cadd_8x1x1x1w(&R, &S0, &S1, &vixP);
        if (bit == 0) {
            cadd_8x1x1x1w(&T, &T, &S0, &vixQ);
            cdbl_8x1x1x1w(&S0, &S0, &vA24);
            S1 = R;
        } else {
            cadd_8x1x1x1w(&T, &T, &S1, &vixPQ);
            cdbl_8x1x1x1w(&S1, &S1, &vA24);
            S0 = R;
        }
    }

    // Extract physical lanes 0..7 from the vector result into scalar projective points.
    for (int lane = 0; lane < 8; lane++) {
        get_channel_8x1w(QnP[lane].X.re, &T.X.re, lane);
        get_channel_8x1w(QnP[lane].X.im, &T.X.im, lane);
        get_channel_8x1w(QnP[lane].Z.re, &T.Z.re, lane);
        get_channel_8x1w(QnP[lane].Z.im, &T.Z.im, lane);
    }
    // Extract physical lanes 0..7 from the vector result into scalar projective points.
    for (int lane = 0; lane < 8; lane++) {
        get_channel_8x1w(nP[lane].X.re, &S0.X.re, lane);
        get_channel_8x1w(nP[lane].X.im, &S0.X.im, lane);
        get_channel_8x1w(nP[lane].Z.re, &S0.Z.re, lane);
        get_channel_8x1w(nP[lane].Z.im, &S0.Z.im, lane);
    }
}

void
cladder_4x1x2x1w(ec_point_51t QnP[4],
                 ec_point_51t nP[4],
                 const ec_point_51t P[4],
                 const ec_point_51t Q[4],
                 const ec_point_51t PQ[4],
                 const fp2_vec_t ixP[4],
                 const fp2_vec_t ixQ[4],
                 const fp2_vec_t ixPQ[4],
                 const fp2_vec_t A24[4],
                 const digit_t *m,
                 size_t mbitlen)
{
    fp8_t S0X, S0Z, S1X, S1Z, TX, TZ, RX, RZ;
    fp8_t vixP, vixQ, vixPQ, vA24;

    (void)PQ;

    /* S0 = infinity, (X:Z) = (1:0) in Montgomery form. */
    for (int i = 0; i < FP51_LIMBS; i++) {
        S0X.limb[i] = VSET(0, ONE_51[i], 0, ONE_51[i], 0, ONE_51[i], 0, ONE_51[i]);
        S0Z.limb[i] = VZERO;
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            S1X.limb[i] = VSET(P[0].X.im[i], P[0].X.re[i],
                               P[1].X.im[i], P[1].X.re[i],
                               P[2].X.im[i], P[2].X.re[i],
                               P[3].X.im[i], P[3].X.re[i]);
        }
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            S1Z.limb[i] = VSET(P[0].Z.im[i], P[0].Z.re[i],
                               P[1].Z.im[i], P[1].Z.re[i],
                               P[2].Z.im[i], P[2].Z.re[i],
                               P[3].Z.im[i], P[3].Z.re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            TX.limb[i] = VSET(Q[0].X.im[i], Q[0].X.re[i],
                              Q[1].X.im[i], Q[1].X.re[i],
                              Q[2].X.im[i], Q[2].X.re[i],
                              Q[3].X.im[i], Q[3].X.re[i]);
        }
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            TZ.limb[i] = VSET(Q[0].Z.im[i], Q[0].Z.re[i],
                              Q[1].Z.im[i], Q[1].Z.re[i],
                              Q[2].Z.im[i], Q[2].Z.re[i],
                              Q[3].Z.im[i], Q[3].Z.re[i]);
        }
    }
    // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
    for (int i = 0; i < FP51_LIMBS; i++) {
        vixP.limb[i] = VSET(ixP[0].im[i], ixP[0].re[i],
                            ixP[1].im[i], ixP[1].re[i],
                            ixP[2].im[i], ixP[2].re[i],
                            ixP[3].im[i], ixP[3].re[i]);
    }
    // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
    for (int i = 0; i < FP51_LIMBS; i++) {
        vixQ.limb[i] = VSET(ixQ[0].im[i], ixQ[0].re[i],
                            ixQ[1].im[i], ixQ[1].re[i],
                            ixQ[2].im[i], ixQ[2].re[i],
                            ixQ[3].im[i], ixQ[3].re[i]);
    }
    // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
    for (int i = 0; i < FP51_LIMBS; i++) {
        vixPQ.limb[i] = VSET(ixPQ[0].im[i], ixPQ[0].re[i],
                             ixPQ[1].im[i], ixPQ[1].re[i],
                             ixPQ[2].im[i], ixPQ[2].re[i],
                             ixPQ[3].im[i], ixPQ[3].re[i]);
    }
    // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
    for (int i = 0; i < FP51_LIMBS; i++) {
        vA24.limb[i] = VSET(A24[0].im[i], A24[0].re[i],
                            A24[1].im[i], A24[1].re[i],
                            A24[2].im[i], A24[2].re[i],
                            A24[3].im[i], A24[3].re[i]);
    }

    // Direct 4x cubical ladder recurrence over fp2_*_4x2x1w slots.
    for (size_t i = mbitlen; i > 0; i--) {
        const size_t bitpos = i - 1;
        const int bit = (int)((m[bitpos / RADIX] >> (bitpos % RADIX)) & 1);

        cadd_4x2x1w(&RX, &RZ, &S0X, &S0Z, &S1X, &S1Z, &vixP);
        if (bit == 0) {
            cadd_4x2x1w(&TX, &TZ, &TX, &TZ, &S0X, &S0Z, &vixQ);
            cdbl_4x2x1w(&S0X, &S0Z, &S0X, &S0Z, &vA24);
            S1X = RX; S1Z = RZ;
        } else {
            cadd_4x2x1w(&TX, &TZ, &TX, &TZ, &S1X, &S1Z, &vixPQ);
            cdbl_4x2x1w(&S1X, &S1Z, &S1X, &S1Z, &vA24);
            S0X = RX; S0Z = RZ;
        }
    }

    for (unsigned i = 0; i < 4; i++) {
        {
            const int re_lane = 6 - 2 * (int)(i);
            const int im_lane = re_lane + 1;
            get_channel_8x1w(QnP[i].X.re, &TX, re_lane);
            get_channel_8x1w(QnP[i].X.im, &TX, im_lane);
        }
        {
            const int re_lane = 6 - 2 * (int)(i);
            const int im_lane = re_lane + 1;
            get_channel_8x1w(QnP[i].Z.re, &TZ, re_lane);
            get_channel_8x1w(QnP[i].Z.im, &TZ, im_lane);
        }
    }
    for (unsigned i = 0; i < 4; i++) {
        {
            const int re_lane = 6 - 2 * (int)(i);
            const int im_lane = re_lane + 1;
            get_channel_8x1w(nP[i].X.re, &S0X, re_lane);
            get_channel_8x1w(nP[i].X.im, &S0X, im_lane);
        }
        {
            const int re_lane = 6 - 2 * (int)(i);
            const int im_lane = re_lane + 1;
            get_channel_8x1w(nP[i].Z.re, &S0Z, re_lane);
            get_channel_8x1w(nP[i].Z.im, &S0Z, im_lane);
        }
    }
}

void
ladder2x_direct_2x1x4x1w(ec_point_51t *QnP,
                                  ec_point_51t *nP,
                                  ec_point_51t *PnQ,
                                  ec_point_51t *nQ,
                                  const ec_point_51t *P,
                                  const ec_point_51t *Q,
                                  const ec_point_51t *PQ,
                                  const fp2_vec_t *ixP,
                                  const fp2_vec_t *ixQ,
                                  const fp2_vec_t *ixPQ,
                                  const fp2_vec_t *A24,
                                  const digit_t *m,
                                  size_t mbitlen)
{
    fp8_t S0X, S0Z, S1X, S1Z, TX, TZ, RX, RZ;
    fp8_t vixP, vixQ, vixPQ, vA24;

    (void)PQ;

    /* S0 = infinity, (X:Z) = (1:0) in Montgomery form. */
    for (int i = 0; i < FP51_LIMBS; i++) {
        S0X.limb[i] = VSET(0, 0, 0, ONE_51[i], 0, 0, 0, ONE_51[i]);
        S0Z.limb[i] = VZERO;
    }
    {
        // lanes 7..0 = 0 | (Q).im | 0 | (Q).re | 0 | (P).im | 0 | (P).re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            S1X.limb[i] = VSET(0, Q->X.im[i], 0, Q->X.re[i],
                               0, P->X.im[i], 0, P->X.re[i]);
        }
        // lanes 7..0 = 0 | (Q).im | 0 | (Q).re | 0 | (P).im | 0 | (P).re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            S1Z.limb[i] = VSET(0, Q->Z.im[i], 0, Q->Z.re[i],
                               0, P->Z.im[i], 0, P->Z.re[i]);
        }
    }
    {
        // lanes 7..0 = 0 | (P).im | 0 | (P).re | 0 | (Q).im | 0 | (Q).re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            TX.limb[i] = VSET(0, P->X.im[i], 0, P->X.re[i],
                              0, Q->X.im[i], 0, Q->X.re[i]);
        }
        // lanes 7..0 = 0 | (P).im | 0 | (P).re | 0 | (Q).im | 0 | (Q).re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            TZ.limb[i] = VSET(0, P->Z.im[i], 0, P->Z.re[i],
                              0, Q->Z.im[i], 0, Q->Z.re[i]);
        }
    }
    // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
    for (int i = 0; i < FP51_LIMBS; i++) {
        vixP.limb[i] = VSET(0, ixQ->im[i], 0, ixQ->re[i],
                            0, ixP->im[i], 0, ixP->re[i]);
    }
    // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
    for (int i = 0; i < FP51_LIMBS; i++) {
        vixQ.limb[i] = VSET(0, ixP->im[i], 0, ixP->re[i],
                            0, ixQ->im[i], 0, ixQ->re[i]);
    }
    // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
    for (int i = 0; i < FP51_LIMBS; i++) {
        vixPQ.limb[i] = VSET(0, ixPQ->im[i], 0, ixPQ->re[i],
                             0, ixPQ->im[i], 0, ixPQ->re[i]);
    }
    // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
    for (int i = 0; i < FP51_LIMBS; i++) {
        vA24.limb[i] = VSET(0, A24->im[i], 0, A24->re[i],
                            0, A24->im[i], 0, A24->re[i]);
    }

    // Direct 2x comparison path.  Low half computes (P,Q), high half computes
    // the reverse direction (Q,P) for the same Weil ratio.
    for (size_t i = mbitlen; i > 0; i--) {
        const size_t bitpos = i - 1;
        const int bit = (int)((m[bitpos / RADIX] >> (bitpos % RADIX)) & 1);

        cadd_2x4x1w(&RX, &RZ, &S0X, &S0Z, &S1X, &S1Z, &vixP);
        if (bit == 0) {
            cadd_2x4x1w(&TX, &TZ, &TX, &TZ, &S0X, &S0Z, &vixQ);
            cdbl_2x4x1w(&S0X, &S0Z, &S0X, &S0Z, &vA24);
            S1X = RX; S1Z = RZ;
        } else {
            cadd_2x4x1w(&TX, &TZ, &TX, &TZ, &S1X, &S1Z, &vixPQ);
            cdbl_2x4x1w(&S1X, &S1Z, &S1X, &S1Z, &vA24);
            S0X = RX; S0Z = RZ;
        }
    }

    {
        {
            // Extract the (QnP)/(PnQ) fp2 pair from 2x4x1w lanes 0/2 and 4/6.
            get_channel_8x1w(QnP->X.re, &TX, 0);
            get_channel_8x1w(QnP->X.im, &TX, 2);
            get_channel_8x1w(PnQ->X.re, &TX, 4);
            get_channel_8x1w(PnQ->X.im, &TX, 6);
        }
        {
            // Extract the (QnP)/(PnQ) fp2 pair from 2x4x1w lanes 0/2 and 4/6.
            get_channel_8x1w(QnP->Z.re, &TZ, 0);
            get_channel_8x1w(QnP->Z.im, &TZ, 2);
            get_channel_8x1w(PnQ->Z.re, &TZ, 4);
            get_channel_8x1w(PnQ->Z.im, &TZ, 6);
        }
    }
    {
        {
            // Extract the (nP)/(nQ) fp2 pair from 2x4x1w lanes 0/2 and 4/6.
            get_channel_8x1w(nP->X.re, &S0X, 0);
            get_channel_8x1w(nP->X.im, &S0X, 2);
            get_channel_8x1w(nQ->X.re, &S0X, 4);
            get_channel_8x1w(nQ->X.im, &S0X, 6);
        }
        {
            // Extract the (nP)/(nQ) fp2 pair from 2x4x1w lanes 0/2 and 4/6.
            get_channel_8x1w(nP->Z.re, &S0Z, 0);
            get_channel_8x1w(nP->Z.im, &S0Z, 2);
            get_channel_8x1w(nQ->Z.re, &S0Z, 4);
            get_channel_8x1w(nQ->Z.im, &S0Z, 6);
        }
    }
}
