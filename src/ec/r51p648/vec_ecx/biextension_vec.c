#include "curve.h"
#include "vec_layout.h"
#include "fp648_vec.h"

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
    fp8_pack_fp2_4x2x1w(&r->X, &P[0].X, &P[1].X, &P[2].X, &P[3].X);
    fp8_pack_fp2_4x2x1w(&r->Z, &P[0].Z, &P[1].Z, &P[2].Z, &P[3].Z);
}

static void
point_unpack_4x2x1w(ec_point_51t out[4], const point4x_4x2x1w_t *packed)
{
    for (unsigned i = 0; i < 4; i++) {
        fp8_unpack_fp2_slot_4x2x1w(&out[i].X, &packed->X, i);
        fp8_unpack_fp2_slot_4x2x1w(&out[i].Z, &packed->Z, i);
    }
}

static void
point_set_zero_4x2x1w(point4x_4x2x1w_t *P)
{
    fp2_51t one, zero;

    fp2_51_set_one(&one);
    fp2_51_set_zero(&zero);
    fp8_pack_fp2_4x2x1w(&P->X, &one, &one, &one, &one);
    fp8_pack_fp2_4x2x1w(&P->Z, &zero, &zero, &zero, &zero);
}

static void
point_pack_2x4x1w(point2x_2x4x1w_t *r, const ec_point_51t *low, const ec_point_51t *high)
{
    fp8_pack_fp2_pair_2x4x1w(&r->X, &low->X, &high->X);
    fp8_pack_fp2_pair_2x4x1w(&r->Z, &low->Z, &high->Z);
}

static void
point_unpack_2x4x1w(ec_point_51t *low, ec_point_51t *high, const point2x_2x4x1w_t *packed)
{
    fp8_unpack_fp2_pair_2x4x1w(&low->X, &high->X, &packed->X);
    fp8_unpack_fp2_pair_2x4x1w(&low->Z, &high->Z, &packed->Z);
}

static void
point_set_zero_2x4x1w(point2x_2x4x1w_t *P)
{
    fp2_51t one, zero;

    fp2_51_set_one(&one);
    fp2_51_set_zero(&zero);
    fp8_pack_fp2_pair_2x4x1w(&P->X, &one, &one);
    fp8_pack_fp2_pair_2x4x1w(&P->Z, &zero, &zero);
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
    vpoint_pack_physical_8x1x1x1w(&S1, P);
    vpoint_pack_physical_8x1x1x1w(&T, Q);
    vfp2_pack_physical_8x1x1x1w(&vixP, ixP);
    vfp2_pack_physical_8x1x1x1w(&vixQ, ixQ);
    vfp2_pack_physical_8x1x1x1w(&vixPQ, ixPQ);
    vfp2_pack_physical_8x1x1x1w(&vA24, A24);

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

    vpoint_unpack_physical_8x1x1x1w(QnP, &T);
    vpoint_unpack_physical_8x1x1x1w(nP, &S0);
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
    fp8_pack_fp2_4x2x1w(&vixP, &ixP[0], &ixP[1], &ixP[2], &ixP[3]);
    fp8_pack_fp2_4x2x1w(&vixQ, &ixQ[0], &ixQ[1], &ixQ[2], &ixQ[3]);
    fp8_pack_fp2_4x2x1w(&vixPQ, &ixPQ[0], &ixPQ[1], &ixPQ[2], &ixPQ[3]);
    fp8_pack_fp2_4x2x1w(&vA24, &A24[0], &A24[1], &A24[2], &A24[3]);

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
    fp8_pack_fp2_pair_2x4x1w(&vixP, ixP, ixQ);
    fp8_pack_fp2_pair_2x4x1w(&vixQ, ixQ, ixP);
    fp8_pack_fp2_pair_2x4x1w(&vixPQ, ixPQ, ixPQ);
    fp8_pack_fp2_pair_2x4x1w(&vA24, A24, A24);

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
