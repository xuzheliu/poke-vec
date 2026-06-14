#include "curve.h"
#include "fp431_vec_impl.h"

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
    // OUTPUT channels 7..0 = a[7]..a[0].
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

typedef struct point2x_2x4x1w_t
{
    fp8_52 X;
    fp8_52 Z;
} point2x_2x4x1w_t;

static void
fp2_set_zero_2x4x1w_local(fp2_52t *r)
{
    memset(r, 0, sizeof(*r));
}

static void
fp2_set_one_2x4x1w_local(fp2_52t *r)
{
    memset(r, 0, sizeof(*r));
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->re[i] = R52[i];
    }
}

static void
fp2_pack_pair_2x4x1w(fp8_52 *r, const fp2_52t *low, const fp2_52t *high)
{
    // Pair layout in fp8_52 lanes 7..0 = < 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re >.
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->limb[i] = _SET(0, high->im[i], 0, high->re[i],
                          0, low->im[i], 0, low->re[i]);
    }
}

static void
fp2_unpack_pair_2x4x1w(fp2_52t *low, fp2_52t *high, const fp8_52 *packed)
{
    get_channel_8x1w(low->re, packed, 0);
    get_channel_8x1w(low->im, packed, 2);
    get_channel_8x1w(high->re, packed, 4);
    get_channel_8x1w(high->im, packed, 6);
}

static void
point_pack_2x4x1w(point2x_2x4x1w_t *r, const ec_point_52t *low, const ec_point_52t *high)
{
    fp2_pack_pair_2x4x1w(&r->X, &low->X, &high->X);
    fp2_pack_pair_2x4x1w(&r->Z, &low->Z, &high->Z);
}

static void
point_unpack_2x4x1w(ec_point_52t *low, ec_point_52t *high, const point2x_2x4x1w_t *packed)
{
    fp2_unpack_pair_2x4x1w(&low->X, &high->X, &packed->X);
    fp2_unpack_pair_2x4x1w(&low->Z, &high->Z, &packed->Z);
}

static void
point_set_zero_2x4x1w(point2x_2x4x1w_t *P)
{
    fp2_52t one, zero;

    fp2_set_one_2x4x1w_local(&one);
    fp2_set_zero_2x4x1w_local(&zero);
    fp2_pack_pair_2x4x1w(&P->X, &one, &one);
    fp2_pack_pair_2x4x1w(&P->Z, &zero, &zero);
}

static void
cubical_cadd_2x4x1w(point2x_2x4x1w_t *R,
                    const point2x_2x4x1w_t *P,
                    const point2x_2x4x1w_t *Q,
                    const fp8_52 *ixPQ)
{
    fp8_52 t0, t1, t2, t3;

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
cubical_cdbl_2x4x1w(point2x_2x4x1w_t *Q, const point2x_2x4x1w_t *P, const fp8_52 *A24)
{
    fp8_52 t0, t1, t2;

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
cubical_cadd_8x1x1x1w(vpoint_proj_t *R, const vpoint_proj_t *P, const vpoint_proj_t *Q, const vfp2_t *ixPQ)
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
cubical_cdbl_8x1x1x1w(vpoint_proj_t *Q, const vpoint_proj_t *P, const vfp2_t *A24)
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

    // Direct 8x cubical ladder recurrence:
    // S0=nP, S1=(n+1)P, T=Q+nP.  Each bit updates T and doubles the selected S.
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

void
cubical_ladder2x_direct_2x4x1w(ec_point_52t *QnP,
                                  ec_point_52t *nP,
                                  ec_point_52t *PnQ,
                                  ec_point_52t *nQ,
                                  const ec_point_52t *P,
                                  const ec_point_52t *Q,
                                  const ec_point_52t *PQ,
                                  const fp2_52t *ixP,
                                  const fp2_52t *ixQ,
                                  const fp2_52t *ixPQ,
                                  const fp2_52t *A24,
                                  const digit_t *m,
                                  size_t mbitlen)
{
    point2x_2x4x1w_t S0, S1, T, R;
    fp8_52 vixP, vixQ, vixPQ, vA24;

    (void)PQ;

    point_set_zero_2x4x1w(&S0);
    point_pack_2x4x1w(&S1, P, Q);
    point_pack_2x4x1w(&T, Q, P);
    fp2_pack_pair_2x4x1w(&vixP, ixP, ixQ);
    fp2_pack_pair_2x4x1w(&vixQ, ixQ, ixP);
    fp2_pack_pair_2x4x1w(&vixPQ, ixPQ, ixPQ);
    fp2_pack_pair_2x4x1w(&vA24, A24, A24);

    // Direct 2x comparison path.  Low half computes (P,Q), high half computes
    // the reverse direction (Q,P) for the same Weil ratio.
    for (size_t i = mbitlen; i > 0; i--) {
        const size_t bitpos = i - 1;
        const int bit = (int)((m[bitpos / RADIX] >> (bitpos % RADIX)) & 1);

        cubical_cadd_2x4x1w(&R, &S0, &S1, &vixP);
        if (bit == 0) {
            cubical_cadd_2x4x1w(&T, &T, &S0, &vixQ);
            cubical_cdbl_2x4x1w(&S0, &S0, &vA24);
            S1 = R;
        } else {
            cubical_cadd_2x4x1w(&T, &T, &S1, &vixPQ);
            cubical_cdbl_2x4x1w(&S1, &S1, &vA24);
            S0 = R;
        }
    }

    point_unpack_2x4x1w(QnP, PnQ, &T);
    point_unpack_2x4x1w(nP, nQ, &S0);
}
