#include <curve.h>
#include <curve_extras.h>
#include <endomorphism_action.h>
#include <fp2.h>
#include <torsion_constants.h>

#include <stdio.h>

void to_cubical_odd_i(ec_point_t *P, ec_point_t *Q, ec_point_t *PQ, fp2_t *ixP, fp2_t *ixQ, fp2_t *ixPQ);
void biext_ladder(const digit_t *n,
                  const int n_bitlen,
                  ec_point_t *QnP,
                  ec_point_t *nP,
                  ec_point_t const *P,
                  ec_point_t const *Q,
                  ec_point_t const *PQ,
                  fp2_t const *ixP,
                  fp2_t const *ixQ,
                  fp2_t const *ixPQ,
                  ec_point_t const *A24);
void ratio(fp2_t *r, ec_point_t const *PnQ, ec_point_t const *nQ, ec_point_t const *P);
void weil_odd(fp2_t *r, const digit_t *n, const int n_bitlen, ec_point_t *P, ec_point_t *Q, ec_point_t *PQ, const ec_point_t *A24);

static void
fp2_64to52_local(fp2_52t *dst, const fp2_t *src)
{
    mp_64to52(&dst->re, &src->re);
    mp_64to52(&dst->im, &src->im);
}

static int
xz_projective_equal(const ec_point_t *a, const ec_point_t *b)
{
    fp2_t lhs;
    fp2_t rhs;

    if (ec_is_zero(a) || ec_is_zero(b)) {
        return ec_is_zero(a) && ec_is_zero(b);
    }

    fp2_mul(&lhs, &a->x, &b->z);
    fp2_mul(&rhs, &b->x, &a->z);
    fp2_sub(&lhs, &lhs, &rhs);
    return fp2_is_zero(&lhs);
}

static void
prepare_lane(ec_point_52t *P52,
             ec_point_52t *Q52,
             ec_point_52t *PQ52,
             fp2_52t *ixP52,
             fp2_52t *ixQ52,
             fp2_52t *ixPQ52,
             fp2_52t *A2452,
             ec_point_t *ref_QnP,
             ec_point_t *ref_nP,
             const ec_basis_t *basis,
             int swap,
             const digit_t *n,
             int n_bitlen,
             const ec_point_t *A24)
{
    ec_point_t P = swap ? basis->Q : basis->P;
    ec_point_t Q = swap ? basis->P : basis->Q;
    ec_point_t PQ = basis->PmQ;
    fp2_t ixP;
    fp2_t ixQ;
    fp2_t ixPQ;

    to_cubical_odd_i(&P, &Q, &PQ, &ixP, &ixQ, &ixPQ);
    biext_ladder(n, n_bitlen, ref_QnP, ref_nP, &P, &Q, &PQ, &ixP, &ixQ, &ixPQ, A24);

    ec64to52(P52, &P);
    ec64to52(Q52, &Q);
    ec64to52(PQ52, &PQ);
    fp2_64to52_local(ixP52, &ixP);
    fp2_64to52_local(ixQ52, &ixQ);
    fp2_64to52_local(ixPQ52, &ixPQ);
    fp2_64to52_local(A2452, &A24->x);
}

static int
check_lane(int lane, const ec_point_52t *QnP52, const ec_point_52t *nP52, const ec_point_t *ref_QnP, const ec_point_t *ref_nP)
{
    ec_point_t QnP;
    ec_point_t nP;
    int ok;

    ec52to64(&QnP, QnP52);
    ec52to64(&nP, nP52);
    ok = xz_projective_equal(&QnP, ref_QnP) && xz_projective_equal(&nP, ref_nP);
    printf("ladder_8x1x1x1w lane=%d result=%s\n", lane, ok ? "PASS" : "FAIL");
    return ok;
}

static void
weil_from_ladder_pair(fp2_t *r,
                      const ec_point_52t *QnP52,
                      const ec_point_52t *nP52,
                      const ec_point_52t *PnQ52,
                      const ec_point_52t *nQ52,
                      const ec_point_t *P,
                      const ec_point_t *Q)
{
    fp2_t qnp_ratio;
    fp2_t pnq_ratio;
    ec_point_t QnP;
    ec_point_t nP;
    ec_point_t PnQ;
    ec_point_t nQ;

    ec52to64(&QnP, QnP52);
    ec52to64(&nP, nP52);
    ec52to64(&PnQ, PnQ52);
    ec52to64(&nQ, nQ52);

    ratio(&qnp_ratio, &QnP, &nP, Q);
    ratio(&pnq_ratio, &PnQ, &nQ, P);
    fp2_inv(&pnq_ratio);
    fp2_mul(r, &qnp_ratio, &pnq_ratio);
}

static int
run_weil_ratio_case(const char *label, const ec_basis_t *basis, const digit_t *n, int n_bitlen)
{
    ec_curve_t curve = CURVE_E0;
    ec_point_52t P[8];
    ec_point_52t Q[8];
    ec_point_52t PQ[8];
    ec_point_52t QnP[8];
    ec_point_52t nP[8];
    ec_point_t ref_QnP[8];
    ec_point_t ref_nP[8];
    fp2_52t ixP[8];
    fp2_52t ixQ[8];
    fp2_52t ixPQ[8];
    fp2_52t A24[8];
    int ok = 1;

    ec_curve_normalize_A24(&curve);
    for (int i = 0; i < 8; i++) {
        prepare_lane(&P[i],
                     &Q[i],
                     &PQ[i],
                     &ixP[i],
                     &ixQ[i],
                     &ixPQ[i],
                     &A24[i],
                     &ref_QnP[i],
                     &ref_nP[i],
                     basis,
                     i & 1,
                     n,
                     n_bitlen,
                     &curve.A24);
    }

    ladder_8x1x1x1w(QnP, nP, P, Q, PQ, ixP, ixQ, ixPQ, A24, n, n_bitlen);

    for (int i = 0; i < 4; i++) {
        fp2_t expected;
        fp2_t actual;
        ec_point_t expected_P = basis->P;
        ec_point_t expected_Q = basis->Q;
        ec_point_t expected_PQ = basis->PmQ;
        ec_point_t cubical_P;
        ec_point_t cubical_Q;

        ec52to64(&cubical_P, &P[2 * i]);
        ec52to64(&cubical_Q, &Q[2 * i]);
        weil_odd(&expected, n, n_bitlen, &expected_P, &expected_Q, &expected_PQ, &curve.A24);
        weil_from_ladder_pair(&actual,
                              &QnP[2 * i],
                              &nP[2 * i],
                              &QnP[2 * i + 1],
                              &nP[2 * i + 1],
                              &cubical_P,
                              &cubical_Q);
        if (!fp2_is_equal(&actual, &expected)) {
            printf("ladder_8x1x1x1w %s pair=%d weil-ratio=FAIL\n", label, i);
            ok = 0;
        } else {
            printf("ladder_8x1x1x1w %s pair=%d weil-ratio=PASS\n", label, i);
        }
    }

    return ok;
}

static int
run_cladder4x_case(const ec_basis_t *basis, const digit_t *n, int n_bitlen)
{
    ec_curve_t curve = CURVE_E0;
    ec_point_52t P[4];
    ec_point_52t Q[4];
    ec_point_52t PQ[4];
    ec_point_52t QnP[4];
    ec_point_52t nP[4];
    ec_point_t ref_QnP[4];
    ec_point_t ref_nP[4];
    fp2_52t ixP[4];
    fp2_52t ixQ[4];
    fp2_52t ixPQ[4];
    fp2_52t A24[4];
    int ok = 1;

    ec_curve_normalize_A24(&curve);
    for (int i = 0; i < 4; i++) {
        prepare_lane(&P[i],
                     &Q[i],
                     &PQ[i],
                     &ixP[i],
                     &ixQ[i],
                     &ixPQ[i],
                     &A24[i],
                     &ref_QnP[i],
                     &ref_nP[i],
                     basis,
                     i & 1,
                     n,
                     n_bitlen,
                     &curve.A24);
    }

    cladder_4x1x2x1w(QnP, nP, P, Q, PQ, ixP, ixQ, ixPQ, A24, n, n_bitlen);

    for (int i = 0; i < 4; i++) {
        ok &= check_lane(i, &QnP[i], &nP[i], &ref_QnP[i], &ref_nP[i]);
    }

    return ok;
}

int
main(void)
{
    const ec_basis_t *basis[4] = { &BASIS_THREE, &BASIS_C, &BASIS_EVEN, &BASIS_ODD_PLUS };
    ec_curve_t curve = CURVE_E0;
    ec_point_52t P[8];
    ec_point_52t Q[8];
    ec_point_52t PQ[8];
    ec_point_52t QnP[8];
    ec_point_52t nP[8];
    ec_point_t ref_QnP[8];
    ec_point_t ref_nP[8];
    fp2_52t ixP[8];
    fp2_52t ixQ[8];
    fp2_52t ixPQ[8];
    fp2_52t A24[8];
    int ok = 1;

    ec_curve_normalize_A24(&curve);
    for (int i = 0; i < 8; i++) {
        prepare_lane(&P[i],
                     &Q[i],
                     &PQ[i],
                     &ixP[i],
                     &ixQ[i],
                     &ixPQ[i],
                     &A24[i],
                     &ref_QnP[i],
                     &ref_nP[i],
                     basis[i >> 1],
                     i & 1,
                     THREEpF,
                     THREEpF_bitlen,
                     &curve.A24);
    }

    ladder_8x1x1x1w(QnP, nP, P, Q, PQ, ixP, ixQ, ixPQ, A24, THREEpF, THREEpF_bitlen);

    for (int i = 0; i < 8; i++) {
        ok &= check_lane(i, &QnP[i], &nP[i], &ref_QnP[i], &ref_nP[i]);
    }

    ok &= run_weil_ratio_case("THREEpF", &BASIS_THREE, THREEpF, THREEpF_bitlen);
    ok &= run_weil_ratio_case("FIVEpF", &BASIS_C, FIVEpF, FIVEpF_bitlen);
    ok &= run_weil_ratio_case("THREE_FIVE_pF", &BASIS_CHALLENGE, THREE_FIVE_pF, THREE_FIVE_bitlen);
    ok &= run_cladder4x_case(&BASIS_CHALLENGE, THREE_FIVE_pF, THREE_FIVE_bitlen);

    return ok ? 0 : 1;
}
