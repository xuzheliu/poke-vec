#include "curve_extras.h"
#include <biextension.h>
#include <ec_params.h>

void monodromy(fp2_t *r,
               const digit_t *n,
               const int n_bitlen,
               ec_point_t const *PQ,
               ec_point_t const *Q,
               ec_point_t const *P,
               fp2_t const *ixP,
               fp2_t const *ixQ,
               fp2_t const *ixPQ,
               ec_point_t const *A24);
bool fp2_dlog_35(digit_t *scal, const fp2_t *f, const fp2_t *g);

enum {
    DLOG35_P = 0,
    DLOG35_Q,
    DLOG35_P1,
    DLOG35_P2,
    DLOG35_PMQ,
    DLOG35_PMP1,
    DLOG35_P1MQ,
    DLOG35_PMP2,
    DLOG35_P2MQ,
    DLOG35_NPOINTS
};

static void
to_cubical_points_i(ec_point_t **points, fp2_t *ix, int len)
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
weil_odd_precomputed(fp2_t *r,
                     const digit_t *n,
                     const int n_bitlen,
                     ec_point_t *P,
                     ec_point_t *Q,
                     ec_point_t *PQ,
                     const fp2_t *ixP,
                     const fp2_t *ixQ,
                     const fp2_t *ixPQ,
                     const ec_point_t *A24)
{
    fp2_t r1, r2;

    monodromy(&r1, n, n_bitlen, PQ, P, Q, ixQ, ixP, ixPQ, A24);
    monodromy(&r2, n, n_bitlen, PQ, Q, P, ixP, ixQ, ixPQ, A24);
    fp2_inv(&r2);
    fp2_mul(r, &r1, &r2);
}

void
ec_dlog_weil_35_batched(digit_t *scalarP1,
                        digit_t *scalarQ1,
                        digit_t *scalarP2,
                        digit_t *scalarQ2,
                        ec_basis_t *PQ35,
                        ec_basis_t *basis,
                        ec_curve_t *curve)
{
    fp2_t ix[DLOG35_NPOINTS];
    fp2_t w0, w;
    ec_point_t AC, A24;
    ec_point_t PmP1, P1mQ, PmP2, P2mQ;
    jac_point_t xyP, xyQ, xyP1, xyP2, temp;

    fp2_copy(&AC.x, &curve->A);
    fp2_copy(&AC.z, &curve->C);
    A24_from_AC(&A24, &AC);

    lift_basis(&xyP, &xyQ, PQ35, curve);
    lift_basis(&xyP1, &xyP2, basis, curve);

    jac_neg(&temp, &xyP1);
    ADD(&temp, &temp, &xyP, curve);
    jac_to_xz(&PmP1, &temp);
    jac_neg(&temp, &xyP2);
    ADD(&temp, &temp, &xyP, curve);
    jac_to_xz(&PmP2, &temp);
    jac_neg(&temp, &xyQ);
    ADD(&temp, &temp, &xyP1, curve);
    jac_to_xz(&P1mQ, &temp);
    jac_neg(&temp, &xyQ);
    ADD(&temp, &temp, &xyP2, curve);
    jac_to_xz(&P2mQ, &temp);

    ec_point_t *points[DLOG35_NPOINTS] = {
        &PQ35->P, &PQ35->Q, &basis->P, &basis->Q, &PQ35->PmQ,
        &PmP1,   &P1mQ,    &PmP2,     &P2mQ,
    };
    to_cubical_points_i(points, ix, DLOG35_NPOINTS);

    weil_odd_precomputed(&w0,
                         THREE_FIVE_pF,
                         THREE_FIVE_bitlen,
                         &PQ35->P,
                         &PQ35->Q,
                         &PQ35->PmQ,
                         &ix[DLOG35_P],
                         &ix[DLOG35_Q],
                         &ix[DLOG35_PMQ],
                         &A24);

    weil_odd_precomputed(&w,
                         THREE_FIVE_pF,
                         THREE_FIVE_bitlen,
                         &PQ35->P,
                         &basis->P,
                         &PmP1,
                         &ix[DLOG35_P],
                         &ix[DLOG35_P1],
                         &ix[DLOG35_PMP1],
                         &A24);
    fp2_dlog_35(scalarQ1, &w, &w0);

    weil_odd_precomputed(&w,
                         THREE_FIVE_pF,
                         THREE_FIVE_bitlen,
                         &basis->P,
                         &PQ35->Q,
                         &P1mQ,
                         &ix[DLOG35_P1],
                         &ix[DLOG35_Q],
                         &ix[DLOG35_P1MQ],
                         &A24);
    fp2_dlog_35(scalarP1, &w, &w0);

    weil_odd_precomputed(&w,
                         THREE_FIVE_pF,
                         THREE_FIVE_bitlen,
                         &PQ35->P,
                         &basis->Q,
                         &PmP2,
                         &ix[DLOG35_P],
                         &ix[DLOG35_P2],
                         &ix[DLOG35_PMP2],
                         &A24);
    fp2_dlog_35(scalarQ2, &w, &w0);

    weil_odd_precomputed(&w,
                         THREE_FIVE_pF,
                         THREE_FIVE_bitlen,
                         &basis->Q,
                         &PQ35->Q,
                         &P2mQ,
                         &ix[DLOG35_P2],
                         &ix[DLOG35_Q],
                         &ix[DLOG35_P2MQ],
                         &A24);
    fp2_dlog_35(scalarP2, &w, &w0);
}
