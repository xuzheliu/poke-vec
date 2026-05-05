#include "curve.h"
#include "fp431_vec.h"

#include <string.h>

static void
vfp2_set_zero_8x1x1x1w(vfp2_t *r)
{
    memset(r, 0, sizeof(*r));
}

static void
vfp2_set_one_8x1x1x1w(vfp2_t *r)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->re.limb[i] = VSET1(R52[i]);
        r->im.limb[i] = VZERO;
    }
}

static void
vpoint_set_zero_8x1x1x1w(vpoint_proj_t *P)
{
    vfp2_set_one_8x1x1x1w(&P->X);
    vfp2_set_zero_8x1x1x1w(&P->Z);
}

static void
vfp2_pack_8x1x1x1w(vfp2_t *r, const fp2_52t a[8])
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->re.limb[i] = _SET(a[7].re[i], a[6].re[i], a[5].re[i], a[4].re[i],
                             a[3].re[i], a[2].re[i], a[1].re[i], a[0].re[i]);
        r->im.limb[i] = _SET(a[7].im[i], a[6].im[i], a[5].im[i], a[4].im[i],
                             a[3].im[i], a[2].im[i], a[1].im[i], a[0].im[i]);
    }
}

static void
vpoint_pack_8x1x1x1w(vpoint_proj_t *r, const ec_point_52t P[8])
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->X.re.limb[i] = _SET(P[7].X.re[i], P[6].X.re[i], P[5].X.re[i], P[4].X.re[i],
                               P[3].X.re[i], P[2].X.re[i], P[1].X.re[i], P[0].X.re[i]);
        r->X.im.limb[i] = _SET(P[7].X.im[i], P[6].X.im[i], P[5].X.im[i], P[4].X.im[i],
                               P[3].X.im[i], P[2].X.im[i], P[1].X.im[i], P[0].X.im[i]);
        r->Z.re.limb[i] = _SET(P[7].Z.re[i], P[6].Z.re[i], P[5].Z.re[i], P[4].Z.re[i],
                               P[3].Z.re[i], P[2].Z.re[i], P[1].Z.re[i], P[0].Z.re[i]);
        r->Z.im.limb[i] = _SET(P[7].Z.im[i], P[6].Z.im[i], P[5].Z.im[i], P[4].Z.im[i],
                               P[3].Z.im[i], P[2].Z.im[i], P[1].Z.im[i], P[0].Z.im[i]);
    }
}

static void
vpoint_unpack_8x1x1x1w(ec_point_52t P[8], const vpoint_proj_t *vP)
{
    for (int i = 0; i < 8; i++) {
        get_channel_8x1w(P[i].X.re, &vP->X.re, i);
        get_channel_8x1w(P[i].X.im, &vP->X.im, i);
        get_channel_8x1w(P[i].Z.re, &vP->Z.re, i);
        get_channel_8x1w(P[i].Z.im, &vP->Z.im, i);
    }
}

static void
cubical_cadd_8x1x1x1w(vpoint_proj_t *R, const vpoint_proj_t *P, const vpoint_proj_t *Q, const vfp2_t *ixPQ)
{
    vfp2_t t0, t1, t2, t3;

    fp2_add_8x1x1w(&t0, &P->X, &P->Z);
    fp2_sub_8x1x1w(&t1, &P->X, &P->Z);
    fp2_add_8x1x1w(&t2, &Q->X, &Q->Z);
    fp2_sub_8x1x1w(&t3, &Q->X, &Q->Z);
    fp2_mul_8x1x1w(&t0, &t0, &t3);
    fp2_mul_8x1x1w(&t1, &t1, &t2);
    fp2_add_8x1x1w(&t2, &t0, &t1);
    fp2_sub_8x1x1w(&t3, &t0, &t1);
    fp2_sqr_8x1x1w(&R->Z, &t3);
    fp2_sqr_8x1x1w(&t2, &t2);
    fp2_mul_8x1x1w(&R->X, ixPQ, &t2);
}

static void
cubical_cdbl_8x1x1x1w(vpoint_proj_t *Q, const vpoint_proj_t *P, const vfp2_t *A24)
{
    vfp2_t t0, t1, t2;

    fp2_add_8x1x1w(&t0, &P->X, &P->Z);
    fp2_sqr_8x1x1w(&t0, &t0);
    fp2_sub_8x1x1w(&t1, &P->X, &P->Z);
    fp2_sqr_8x1x1w(&t1, &t1);
    fp2_sub_8x1x1w(&t2, &t0, &t1);
    fp2_mul_8x1x1w(&Q->X, &t0, &t1);
    fp2_mul_8x1x1w(&t0, &t2, A24);
    fp2_add_8x1x1w(&t0, &t0, &t1);
    fp2_mul_8x1x1w(&Q->Z, &t0, &t2);
}

void
cubical_ladder8x_8x1x1x1w(ec_point_52t QnP[8],
                          ec_point_52t nP[8],
                          const ec_point_52t P[8],
                          const ec_point_52t Q[8],
                          const ec_point_52t PQ[8],
                          const fp2_52t ixP[8],
                          const fp2_52t ixQ[8],
                          const fp2_52t ixPQ[8],
                          const fp2_52t A24[8],
                          const digit_t *m,
                          size_t mbitlen)
{
    vpoint_proj_t S0, S1, T, R;
    vfp2_t vixP, vixQ, vixPQ, vA24;

    (void)PQ;

    vpoint_set_zero_8x1x1x1w(&S0);
    vpoint_pack_8x1x1x1w(&S1, P);
    vpoint_pack_8x1x1x1w(&T, Q);
    vfp2_pack_8x1x1x1w(&vixP, ixP);
    vfp2_pack_8x1x1x1w(&vixQ, ixQ);
    vfp2_pack_8x1x1x1w(&vixPQ, ixPQ);
    vfp2_pack_8x1x1x1w(&vA24, A24);

    for (size_t i = mbitlen; i > 0; i--) {
        const size_t bitpos = i - 1;
        const int bit = (int)((m[bitpos / RADIX] >> (bitpos % RADIX)) & 1);

        cubical_cadd_8x1x1x1w(&R, &S0, &S1, &vixP);
        if (bit == 0) {
            cubical_cadd_8x1x1x1w(&T, &T, &S0, &vixQ);
            cubical_cdbl_8x1x1x1w(&S0, &S0, &vA24);
            S1 = R;
        } else {
            cubical_cadd_8x1x1x1w(&T, &T, &S1, &vixPQ);
            cubical_cdbl_8x1x1x1w(&S1, &S1, &vA24);
            S0 = R;
        }
    }

    vpoint_unpack_8x1x1x1w(QnP, &T);
    vpoint_unpack_8x1x1x1w(nP, &S0);
}
