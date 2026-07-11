#include "curve.h"
#include "fp648_vec.h"
#include "fp2_51.h"

#include <string.h>

static void
vfp2_set_zero_8x1x1x1w(vfp2_t *r)
{
    memset(r, 0, sizeof(*r));
}

static void
vfp2_set_one_8x1x1x1w(vfp2_t *r)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->re.limb[i] = VSET1(R51[i]);
        r->im.limb[i] = VZERO;
    }
}

static void
vpoint_set_zero_8x1x1x1w(vpoint_proj_t *P)
{
    vfp2_set_one_8x1x1x1w(&P->X);
    vfp2_set_zero_8x1x1x1w(&P->Z);
}

typedef struct point2x_2x4x1w_t
{
    fp8_51 X;
    fp8_51 Z;
} point2x_2x4x1w_t;

typedef struct point4x_4x2x1w_t
{
    fp8_51 X;
    fp8_51 Z;
} point4x_4x2x1w_t;

static void
point_pack_4x2x1w(point4x_4x2x1w_t *r, const ec_point_51t P[4])
{
    {
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&r->X)->limb[i] = VSET((&P[0].X)->im[i], (&P[0].X)->re[i],
                                      (&P[1].X)->im[i], (&P[1].X)->re[i],
                                      (&P[2].X)->im[i], (&P[2].X)->re[i],
                                      (&P[3].X)->im[i], (&P[3].X)->re[i]);
        }
    }
    {
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&r->Z)->limb[i] = VSET((&P[0].Z)->im[i], (&P[0].Z)->re[i],
                                      (&P[1].Z)->im[i], (&P[1].Z)->re[i],
                                      (&P[2].Z)->im[i], (&P[2].Z)->re[i],
                                      (&P[3].Z)->im[i], (&P[3].Z)->re[i]);
        }
    }
}

static void
point_unpack_4x2x1w(ec_point_51t out[4], const point4x_4x2x1w_t *packed)
{
    for (unsigned i = 0; i < 4; i++) {
        {
            // Extract fp2 slot i from the preceding 4x2x1w result (im | re per slot).
            const int re_lane = 6 - 2 * (int)(i);
            const int im_lane = re_lane + 1;
            get_channel_8x1w((&out[i].X)->re, (&packed->X), re_lane);
            get_channel_8x1w((&out[i].X)->im, (&packed->X), im_lane);
        }
        {
            // Extract fp2 slot i from the preceding 4x2x1w result (im | re per slot).
            const int re_lane = 6 - 2 * (int)(i);
            const int im_lane = re_lane + 1;
            get_channel_8x1w((&out[i].Z)->re, (&packed->Z), re_lane);
            get_channel_8x1w((&out[i].Z)->im, (&packed->Z), im_lane);
        }
    }
}

static void
point_set_zero_4x2x1w(point4x_4x2x1w_t *P)
{
    fp2_51t one, zero;

    fp2_51_set_one(&one);
    fp2_51_set_zero(&zero);
    {
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&P->X)->limb[i] = VSET((&one)->im[i], (&one)->re[i],
                                      (&one)->im[i], (&one)->re[i],
                                      (&one)->im[i], (&one)->re[i],
                                      (&one)->im[i], (&one)->re[i]);
        }
    }
    {
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&P->Z)->limb[i] = VSET((&zero)->im[i], (&zero)->re[i],
                                      (&zero)->im[i], (&zero)->re[i],
                                      (&zero)->im[i], (&zero)->re[i],
                                      (&zero)->im[i], (&zero)->re[i]);
        }
    }
}

static void
point_pack_2x4x1w(point2x_2x4x1w_t *r, const ec_point_51t *low, const ec_point_51t *high)
{
    {
        // Pack the low/high fp2 pair for the next 2x4x1w kernel:
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&r->X)->limb[i] = VSET(0, (&high->X)->im[i], 0, (&high->X)->re[i],
                                      0, (&low->X)->im[i], 0, (&low->X)->re[i]);
        }
    }
    {
        // Pack the low/high fp2 pair for the next 2x4x1w kernel:
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&r->Z)->limb[i] = VSET(0, (&high->Z)->im[i], 0, (&high->Z)->re[i],
                                      0, (&low->Z)->im[i], 0, (&low->Z)->re[i]);
        }
    }
}

static void
point_unpack_2x4x1w(ec_point_51t *low, ec_point_51t *high, const point2x_2x4x1w_t *packed)
{
    {
        // Extract the low/high fp2 pair from 2x4x1w lanes 0/2 and 4/6.
        get_channel_8x1w((&low->X)->re, (&packed->X), 0);
        get_channel_8x1w((&low->X)->im, (&packed->X), 2);
        get_channel_8x1w((&high->X)->re, (&packed->X), 4);
        get_channel_8x1w((&high->X)->im, (&packed->X), 6);
    }
    {
        // Extract the low/high fp2 pair from 2x4x1w lanes 0/2 and 4/6.
        get_channel_8x1w((&low->Z)->re, (&packed->Z), 0);
        get_channel_8x1w((&low->Z)->im, (&packed->Z), 2);
        get_channel_8x1w((&high->Z)->re, (&packed->Z), 4);
        get_channel_8x1w((&high->Z)->im, (&packed->Z), 6);
    }
}

static void
point_set_zero_2x4x1w(point2x_2x4x1w_t *P)
{
    fp2_51t one, zero;

    fp2_51_set_one(&one);
    fp2_51_set_zero(&zero);
    {
        // Pack the low/high fp2 pair for the next 2x4x1w kernel:
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&P->X)->limb[i] = VSET(0, (&one)->im[i], 0, (&one)->re[i],
                                      0, (&one)->im[i], 0, (&one)->re[i]);
        }
    }
    {
        // Pack the low/high fp2 pair for the next 2x4x1w kernel:
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&P->Z)->limb[i] = VSET(0, (&zero)->im[i], 0, (&zero)->re[i],
                                      0, (&zero)->im[i], 0, (&zero)->re[i]);
        }
    }
}

static void
cadd_4x1x2x1w(point4x_4x2x1w_t *R, const point4x_4x2x1w_t *P, const point4x_4x2x1w_t *Q, const fp8_51 *ixPQ)
{
    fp8_51 t0, t1, t2, t3;

    fp2_add_4x2x1w_raw(&t0, &P->X, &P->Z);   // t0 = XP+ZP [4p], consumed by mul
    fp2_sub_4x2x1w_add2p(&t1, &P->X, &P->Z); // t1 = XP-ZP [4p], consumed by mul
    fp2_add_4x2x1w_raw(&t2, &Q->X, &Q->Z);   // t2 = XQ+ZQ [4p], consumed by mul
    fp2_sub_4x2x1w_add2p(&t3, &Q->X, &Q->Z); // t3 = XQ-ZQ [4p], consumed by mul
    fp2_mul_4x2x1w(&t0, &t0, &t3);
    fp2_mul_4x2x1w(&t1, &t1, &t2);
    fp2_add_4x2x1w_raw(&t2, &t0, &t1);       // t2 = u+v [4p], consumed by sqr
    fp2_sub_4x2x1w_add2p(&t3, &t0, &t1);     // t3 = u-v [4p], consumed by sqr
    fp2_sqr_4x2x1w(&R->Z, &t3);
    fp2_sqr_4x2x1w(&t2, &t2);
    fp2_mul_4x2x1w(&R->X, ixPQ, &t2);
}

static void
cdbl_4x1x2x1w(point4x_4x2x1w_t *Q, const point4x_4x2x1w_t *P, const fp8_51 *A24)
{
    fp8_51 t0, t1, t2;

    fp2_add_4x2x1w_raw(&t0, &P->X, &P->Z);   // t0 = X+Z [4p], consumed by sqr
    fp2_sqr_4x2x1w(&t0, &t0);
    fp2_sub_4x2x1w_add2p(&t1, &P->X, &P->Z); // t1 = X-Z [4p], consumed by sqr
    fp2_sqr_4x2x1w(&t1, &t1);
    fp2_sub_4x2x1w_add2p(&t2, &t0, &t1);     // t2 = (X+Z)^2-(X-Z)^2 [4p], consumed by mul
    fp2_mul_4x2x1w(&Q->X, &t0, &t1);
    fp2_mul_4x2x1w(&t0, &t2, A24);
    fp2_add_4x2x1w_raw(&t0, &t0, &t1);       // t0 = A24*t2+(X-Z)^2 [4p], consumed by mul
    fp2_mul_4x2x1w(&Q->Z, &t0, &t2);
}

static void
cadd_2x1x4x1w(point2x_2x4x1w_t *R,
                    const point2x_2x4x1w_t *P,
                    const point2x_2x4x1w_t *Q,
                    const fp8_51 *ixPQ)
{
    fp8_51 t0, t1, t2, t3;

    fp2_add_2x4x1w(&t0, &P->X, &P->Z); // t0 = XP+ZP
    fp2_sub_2x4x1w(&t1, &P->X, &P->Z); // t1 = XP-ZP
    fp2_add_2x4x1w(&t2, &Q->X, &Q->Z); // t2 = XQ+ZQ
    fp2_sub_2x4x1w(&t3, &Q->X, &Q->Z); // t3 = XQ-ZQ
    fp2_mul_2x4x1w(&t0, &t0, &t3);     // t0 = (XP+ZP)(XQ-ZQ)
    fp2_mul_2x4x1w(&t1, &t1, &t2);     // t1 = (XP-ZP)(XQ+ZQ)
    fp2_add_2x4x1w(&t2, &t0, &t1);     // t2 = u+v
    fp2_sub_2x4x1w(&t3, &t0, &t1);     // t3 = u-v
    fp2_sqr_2x4x1w(&R->Z, &t3);        // Z = (u-v)^2
    fp2_sqr_2x4x1w(&t2, &t2);          // t2 = (u+v)^2
    fp2_mul_2x4x1w(&R->X, ixPQ, &t2);  // X = ix(P-Q)*(u+v)^2
}

static void
cdbl_2x1x4x1w(point2x_2x4x1w_t *Q, const point2x_2x4x1w_t *P, const fp8_51 *A24)
{
    fp8_51 t0, t1, t2;

    fp2_add_2x4x1w(&t0, &P->X, &P->Z);
    fp2_sqr_2x4x1w(&t0, &t0);
    fp2_sub_2x4x1w(&t1, &P->X, &P->Z);
    fp2_sqr_2x4x1w(&t1, &t1);
    fp2_sub_2x4x1w(&t2, &t0, &t1);
    fp2_mul_2x4x1w(&Q->X, &t0, &t1);
    fp2_mul_2x4x1w(&t0, &t2, A24);
    fp2_add_2x4x1w(&t0, &t0, &t1);
    fp2_mul_2x4x1w(&Q->Z, &t0, &t2);
}

static void
cadd_8x1x1x1w(vpoint_proj_t *R, const vpoint_proj_t *P, const vpoint_proj_t *Q, const vfp2_t *ixPQ)
{
    vfp2_t t0, t1, t2, t3;

    fp2_add_8x1x1w_raw(&t0, &P->X, &P->Z);   // t0 = XP+ZP [4p], consumed by mul
    fp2_sub_8x1x1w_add2p(&t1, &P->X, &P->Z); // t1 = XP-ZP [4p], consumed by mul
    fp2_add_8x1x1w_raw(&t2, &Q->X, &Q->Z);   // t2 = XQ+ZQ [4p], consumed by mul
    fp2_sub_8x1x1w_add2p(&t3, &Q->X, &Q->Z); // t3 = XQ-ZQ [4p], consumed by mul
    fp2_mul_8x1x1w(&t0, &t0, &t3);
    fp2_mul_8x1x1w(&t1, &t1, &t2);
    fp2_add_8x1x1w_raw(&t2, &t0, &t1);       // t2 = u+v [4p], consumed by sqr
    fp2_sub_8x1x1w_add2p(&t3, &t0, &t1);     // t3 = u-v [4p], consumed by sqr
    fp2_sqr_8x1x1w(&R->Z, &t3);
    fp2_sqr_8x1x1w(&t2, &t2);
    fp2_mul_8x1x1w(&R->X, ixPQ, &t2);
}

static void
cdbl_8x1x1x1w(vpoint_proj_t *Q, const vpoint_proj_t *P, const vfp2_t *A24)
{
    vfp2_t t0, t1, t2;

    fp2_add_8x1x1w_raw(&t0, &P->X, &P->Z);   // t0 = X+Z [4p], consumed by sqr
    fp2_sqr_8x1x1w(&t0, &t0);
    fp2_sub_8x1x1w_add2p(&t1, &P->X, &P->Z); // t1 = X-Z [4p], consumed by sqr
    fp2_sqr_8x1x1w(&t1, &t1);
    fp2_sub_8x1x1w_add2p(&t2, &t0, &t1);     // t2 = (X+Z)^2-(X-Z)^2 [4p], consumed by mul
    fp2_mul_8x1x1w(&Q->X, &t0, &t1);
    fp2_mul_8x1x1w(&t0, &t2, A24);
    fp2_add_8x1x1w_raw(&t0, &t0, &t1);       // t0 = A24*t2+(X-Z)^2 [4p], consumed by mul
    fp2_mul_8x1x1w(&Q->Z, &t0, &t2);
}

void
ladder_8x1x1x1w(ec_point_51t QnP[8],
                          ec_point_51t nP[8],
                          const ec_point_51t P[8],
                          const ec_point_51t Q[8],
                          const ec_point_51t PQ[8],
                          const fp2_51t ixP[8],
                          const fp2_51t ixQ[8],
                          const fp2_51t ixPQ[8],
                          const fp2_51t A24[8],
                          const digit_t *m,
                          size_t mbitlen)
{
    vpoint_proj_t S0, S1, T, R;
    vfp2_t vixP, vixQ, vixPQ, vA24;

    (void)PQ;

    vpoint_set_zero_8x1x1x1w(&S0);
    {
        // Pack eight projective points in physical lane order for the vector kernel:
        // lanes 7..0 = in[7] | in[6] | ... | in[0].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&S1)->X.re.limb[i] = VSET((P)[7].X.re[i], (P)[6].X.re[i], (P)[5].X.re[i], (P)[4].X.re[i],
                                               (P)[3].X.re[i], (P)[2].X.re[i], (P)[1].X.re[i], (P)[0].X.re[i]);
            (&S1)->X.im.limb[i] = VSET((P)[7].X.im[i], (P)[6].X.im[i], (P)[5].X.im[i], (P)[4].X.im[i],
                                               (P)[3].X.im[i], (P)[2].X.im[i], (P)[1].X.im[i], (P)[0].X.im[i]);
            (&S1)->Z.re.limb[i] = VSET((P)[7].Z.re[i], (P)[6].Z.re[i], (P)[5].Z.re[i], (P)[4].Z.re[i],
                                               (P)[3].Z.re[i], (P)[2].Z.re[i], (P)[1].Z.re[i], (P)[0].Z.re[i]);
            (&S1)->Z.im.limb[i] = VSET((P)[7].Z.im[i], (P)[6].Z.im[i], (P)[5].Z.im[i], (P)[4].Z.im[i],
                                               (P)[3].Z.im[i], (P)[2].Z.im[i], (P)[1].Z.im[i], (P)[0].Z.im[i]);
        }
    }
    {
        // Pack eight projective points in physical lane order for the vector kernel:
        // lanes 7..0 = in[7] | in[6] | ... | in[0].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&T)->X.re.limb[i] = VSET((Q)[7].X.re[i], (Q)[6].X.re[i], (Q)[5].X.re[i], (Q)[4].X.re[i],
                                               (Q)[3].X.re[i], (Q)[2].X.re[i], (Q)[1].X.re[i], (Q)[0].X.re[i]);
            (&T)->X.im.limb[i] = VSET((Q)[7].X.im[i], (Q)[6].X.im[i], (Q)[5].X.im[i], (Q)[4].X.im[i],
                                               (Q)[3].X.im[i], (Q)[2].X.im[i], (Q)[1].X.im[i], (Q)[0].X.im[i]);
            (&T)->Z.re.limb[i] = VSET((Q)[7].Z.re[i], (Q)[6].Z.re[i], (Q)[5].Z.re[i], (Q)[4].Z.re[i],
                                               (Q)[3].Z.re[i], (Q)[2].Z.re[i], (Q)[1].Z.re[i], (Q)[0].Z.re[i]);
            (&T)->Z.im.limb[i] = VSET((Q)[7].Z.im[i], (Q)[6].Z.im[i], (Q)[5].Z.im[i], (Q)[4].Z.im[i],
                                               (Q)[3].Z.im[i], (Q)[2].Z.im[i], (Q)[1].Z.im[i], (Q)[0].Z.im[i]);
        }
    }
    {
        // Pack eight fp2 values in physical lane order for the next 8x1x1x1w kernel:
        // lanes 7..0 = in[7] | in[6] | ... | in[0].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&vixP)->re.limb[i] = VSET((ixP)[7].re[i], (ixP)[6].re[i], (ixP)[5].re[i], (ixP)[4].re[i],
                                          (ixP)[3].re[i], (ixP)[2].re[i], (ixP)[1].re[i], (ixP)[0].re[i]);
            (&vixP)->im.limb[i] = VSET((ixP)[7].im[i], (ixP)[6].im[i], (ixP)[5].im[i], (ixP)[4].im[i],
                                          (ixP)[3].im[i], (ixP)[2].im[i], (ixP)[1].im[i], (ixP)[0].im[i]);
        }
    }
    {
        // Pack eight fp2 values in physical lane order for the next 8x1x1x1w kernel:
        // lanes 7..0 = in[7] | in[6] | ... | in[0].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&vixQ)->re.limb[i] = VSET((ixQ)[7].re[i], (ixQ)[6].re[i], (ixQ)[5].re[i], (ixQ)[4].re[i],
                                          (ixQ)[3].re[i], (ixQ)[2].re[i], (ixQ)[1].re[i], (ixQ)[0].re[i]);
            (&vixQ)->im.limb[i] = VSET((ixQ)[7].im[i], (ixQ)[6].im[i], (ixQ)[5].im[i], (ixQ)[4].im[i],
                                          (ixQ)[3].im[i], (ixQ)[2].im[i], (ixQ)[1].im[i], (ixQ)[0].im[i]);
        }
    }
    {
        // Pack eight fp2 values in physical lane order for the next 8x1x1x1w kernel:
        // lanes 7..0 = in[7] | in[6] | ... | in[0].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&vixPQ)->re.limb[i] = VSET((ixPQ)[7].re[i], (ixPQ)[6].re[i], (ixPQ)[5].re[i], (ixPQ)[4].re[i],
                                          (ixPQ)[3].re[i], (ixPQ)[2].re[i], (ixPQ)[1].re[i], (ixPQ)[0].re[i]);
            (&vixPQ)->im.limb[i] = VSET((ixPQ)[7].im[i], (ixPQ)[6].im[i], (ixPQ)[5].im[i], (ixPQ)[4].im[i],
                                          (ixPQ)[3].im[i], (ixPQ)[2].im[i], (ixPQ)[1].im[i], (ixPQ)[0].im[i]);
        }
    }
    {
        // Pack eight fp2 values in physical lane order for the next 8x1x1x1w kernel:
        // lanes 7..0 = in[7] | in[6] | ... | in[0].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&vA24)->re.limb[i] = VSET((A24)[7].re[i], (A24)[6].re[i], (A24)[5].re[i], (A24)[4].re[i],
                                          (A24)[3].re[i], (A24)[2].re[i], (A24)[1].re[i], (A24)[0].re[i]);
            (&vA24)->im.limb[i] = VSET((A24)[7].im[i], (A24)[6].im[i], (A24)[5].im[i], (A24)[4].im[i],
                                          (A24)[3].im[i], (A24)[2].im[i], (A24)[1].im[i], (A24)[0].im[i]);
        }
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

    {
        // Extract physical lanes 0..7 from the vector result into scalar projective points.
        for (int lane = 0; lane < 8; lane++) {
            get_channel_8x1w((QnP)[lane].X.re, &(&T)->X.re, lane);
            get_channel_8x1w((QnP)[lane].X.im, &(&T)->X.im, lane);
            get_channel_8x1w((QnP)[lane].Z.re, &(&T)->Z.re, lane);
            get_channel_8x1w((QnP)[lane].Z.im, &(&T)->Z.im, lane);
        }
    }
    {
        // Extract physical lanes 0..7 from the vector result into scalar projective points.
        for (int lane = 0; lane < 8; lane++) {
            get_channel_8x1w((nP)[lane].X.re, &(&S0)->X.re, lane);
            get_channel_8x1w((nP)[lane].X.im, &(&S0)->X.im, lane);
            get_channel_8x1w((nP)[lane].Z.re, &(&S0)->Z.re, lane);
            get_channel_8x1w((nP)[lane].Z.im, &(&S0)->Z.im, lane);
        }
    }
}

void
cladder_4x1x2x1w(ec_point_51t QnP[4],
                 ec_point_51t nP[4],
                 const ec_point_51t P[4],
                 const ec_point_51t Q[4],
                 const ec_point_51t PQ[4],
                 const fp2_51t ixP[4],
                 const fp2_51t ixQ[4],
                 const fp2_51t ixPQ[4],
                 const fp2_51t A24[4],
                 const digit_t *m,
                 size_t mbitlen)
{
    point4x_4x2x1w_t S0, S1, T, R;
    fp8_51 vixP, vixQ, vixPQ, vA24;

    (void)PQ;

    point_set_zero_4x2x1w(&S0);
    point_pack_4x2x1w(&S1, P);
    point_pack_4x2x1w(&T, Q);
    {
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&vixP)->limb[i] = VSET((&ixP[0])->im[i], (&ixP[0])->re[i],
                                      (&ixP[1])->im[i], (&ixP[1])->re[i],
                                      (&ixP[2])->im[i], (&ixP[2])->re[i],
                                      (&ixP[3])->im[i], (&ixP[3])->re[i]);
        }
    }
    {
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&vixQ)->limb[i] = VSET((&ixQ[0])->im[i], (&ixQ[0])->re[i],
                                      (&ixQ[1])->im[i], (&ixQ[1])->re[i],
                                      (&ixQ[2])->im[i], (&ixQ[2])->re[i],
                                      (&ixQ[3])->im[i], (&ixQ[3])->re[i]);
        }
    }
    {
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&vixPQ)->limb[i] = VSET((&ixPQ[0])->im[i], (&ixPQ[0])->re[i],
                                      (&ixPQ[1])->im[i], (&ixPQ[1])->re[i],
                                      (&ixPQ[2])->im[i], (&ixPQ[2])->re[i],
                                      (&ixPQ[3])->im[i], (&ixPQ[3])->re[i]);
        }
    }
    {
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&vA24)->limb[i] = VSET((&A24[0])->im[i], (&A24[0])->re[i],
                                      (&A24[1])->im[i], (&A24[1])->re[i],
                                      (&A24[2])->im[i], (&A24[2])->re[i],
                                      (&A24[3])->im[i], (&A24[3])->re[i]);
        }
    }

    // Direct 4x cubical ladder recurrence over fp2_*_4x2x1w slots.
    for (size_t i = mbitlen; i > 0; i--) {
        const size_t bitpos = i - 1;
        const int bit = (int)((m[bitpos / RADIX] >> (bitpos % RADIX)) & 1);

        cadd_4x1x2x1w(&R, &S0, &S1, &vixP);
        if (bit == 0) {
            cadd_4x1x2x1w(&T, &T, &S0, &vixQ);
            cdbl_4x1x2x1w(&S0, &S0, &vA24);
            S1 = R;
        } else {
            cadd_4x1x2x1w(&T, &T, &S1, &vixPQ);
            cdbl_4x1x2x1w(&S1, &S1, &vA24);
            S0 = R;
        }
    }

    point_unpack_4x2x1w(QnP, &T);
    point_unpack_4x2x1w(nP, &S0);
}

void
ladder2x_direct_2x1x4x1w(ec_point_51t *QnP,
                                  ec_point_51t *nP,
                                  ec_point_51t *PnQ,
                                  ec_point_51t *nQ,
                                  const ec_point_51t *P,
                                  const ec_point_51t *Q,
                                  const ec_point_51t *PQ,
                                  const fp2_51t *ixP,
                                  const fp2_51t *ixQ,
                                  const fp2_51t *ixPQ,
                                  const fp2_51t *A24,
                                  const digit_t *m,
                                  size_t mbitlen)
{
    point2x_2x4x1w_t S0, S1, T, R;
    fp8_51 vixP, vixQ, vixPQ, vA24;

    (void)PQ;

    point_set_zero_2x4x1w(&S0);
    point_pack_2x4x1w(&S1, P, Q);
    point_pack_2x4x1w(&T, Q, P);
    {
        // Pack the low/high fp2 pair for the next 2x4x1w kernel:
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&vixP)->limb[i] = VSET(0, (ixQ)->im[i], 0, (ixQ)->re[i],
                                      0, (ixP)->im[i], 0, (ixP)->re[i]);
        }
    }
    {
        // Pack the low/high fp2 pair for the next 2x4x1w kernel:
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&vixQ)->limb[i] = VSET(0, (ixP)->im[i], 0, (ixP)->re[i],
                                      0, (ixQ)->im[i], 0, (ixQ)->re[i]);
        }
    }
    {
        // Pack the low/high fp2 pair for the next 2x4x1w kernel:
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&vixPQ)->limb[i] = VSET(0, (ixPQ)->im[i], 0, (ixPQ)->re[i],
                                      0, (ixPQ)->im[i], 0, (ixPQ)->re[i]);
        }
    }
    {
        // Pack the low/high fp2 pair for the next 2x4x1w kernel:
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&vA24)->limb[i] = VSET(0, (A24)->im[i], 0, (A24)->re[i],
                                      0, (A24)->im[i], 0, (A24)->re[i]);
        }
    }

    // Direct 2x comparison path.  Low half computes (P,Q), high half computes
    // the reverse direction (Q,P) for the same Weil ratio.
    for (size_t i = mbitlen; i > 0; i--) {
        const size_t bitpos = i - 1;
        const int bit = (int)((m[bitpos / RADIX] >> (bitpos % RADIX)) & 1);

        cadd_2x1x4x1w(&R, &S0, &S1, &vixP);
        if (bit == 0) {
            cadd_2x1x4x1w(&T, &T, &S0, &vixQ);
            cdbl_2x1x4x1w(&S0, &S0, &vA24);
            S1 = R;
        } else {
            cadd_2x1x4x1w(&T, &T, &S1, &vixPQ);
            cdbl_2x1x4x1w(&S1, &S1, &vA24);
            S0 = R;
        }
    }

    point_unpack_2x4x1w(QnP, PnQ, &T);
    point_unpack_2x4x1w(nP, nQ, &S0);
}
