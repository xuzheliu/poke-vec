#include "curve.h"
#include "curve_extras.h"

#include <assert.h>
#include <biextension.h>
#include <ec_params.h>
#include <stdbool.h>

bool fp2_dlog_5e(digit_t *scal, const fp2_t *f, const fp2_t *g, int e);
bool fp2_dlog_35(digit_t *scal, const fp2_t *f, const fp2_t *g);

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
    int p;
    int q;
    int pq;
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

static const dlog_pairing_job_t dlog_jobs[10] = {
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

    lift_basis(&xyP, &xyQ, PQ, curve);
    lift_basis(&xyP1, &xyP2, basis, curve);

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

    for (int i = 0; i < 8; i++) {
        P8[i] = in->point52[dlog_jobs[i].p];
        Q8[i] = in->point52[dlog_jobs[i].q];
        PQ8[i] = in->point52[dlog_jobs[i].pq];
        ixP8[i] = in->ix52[dlog_jobs[i].p];
        ixQ8[i] = in->ix52[dlog_jobs[i].q];
        ixPQ8[i] = in->ix52[dlog_jobs[i].pq];
        A248[i] = in->A2452;
    }

    cubical_ladder8x_8x1x1x1w(QnP8, nP8, P8, Q8, PQ8, ixP8, ixQ8, ixPQ8, A248, n, n_bitlen);

    for (int i = 0; i < 4; i++) {
        QnP[i] = QnP8[2 * i];
        nP[i] = nP8[2 * i];
        PnQ[i] = QnP8[2 * i + 1];
        nQ[i] = nP8[2 * i + 1];
    }

    cubical_ladder2x_m0_2x4x1x1w(&QnP[4],
                                  &nP[4],
                                  &PnQ[4],
                                  &nQ[4],
                                  &in->point52[dlog_jobs[8].p],
                                  &in->point52[dlog_jobs[8].q],
                                  &in->point52[dlog_jobs[8].pq],
                                  &in->ix52[dlog_jobs[8].p],
                                  &in->ix52[dlog_jobs[8].q],
                                  &in->ix52[dlog_jobs[8].pq],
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
        fp2_mul(&num[i], &QnP.z, &den1);
        fp2_mul(&den[i], &den0, &PnQ.z);
    }

    fp2_batched_inv(den, 5);
    for (int i = 0; i < 5; i++) {
        fp2_mul(&w[i], &num[i], &den[i]);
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

    dlog_pairing_parallel(w, PQ5, basis, curve, FIVEpF, FIVEpF_bitlen);
    fp2_dlog_5e(scalarQ1, &w[1], &w[0], POWER_OF_5);
    fp2_dlog_5e(scalarP1, &w[2], &w[0], POWER_OF_5);
    fp2_dlog_5e(scalarQ2, &w[3], &w[0], POWER_OF_5);
    fp2_dlog_5e(scalarP2, &w[4], &w[0], POWER_OF_5);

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

    dlog_pairing_parallel(w, PQ35, basis, curve, THREE_FIVE_pF, THREE_FIVE_bitlen);
    fp2_dlog_35(scalarQ1, &w[1], &w[0]);
    fp2_dlog_35(scalarP1, &w[2], &w[0]);
    fp2_dlog_35(scalarQ2, &w[3], &w[0]);
    fp2_dlog_35(scalarP2, &w[4], &w[0]);

#ifndef NDEBUG
    ec_point_t test_comput;
    ec_biscalar_mul(&test_comput, curve, scalarP1, scalarQ1, PQ35);
    assert(ec_is_equal(&test_comput, &basis->P));
    ec_biscalar_mul(&test_comput, curve, scalarP2, scalarQ2, PQ35);
    assert(ec_is_equal(&test_comput, &basis->Q));
#endif
}
