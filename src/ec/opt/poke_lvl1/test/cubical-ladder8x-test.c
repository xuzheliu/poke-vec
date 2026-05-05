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
             const ec_point_t *A24)
{
    ec_point_t P = swap ? basis->Q : basis->P;
    ec_point_t Q = swap ? basis->P : basis->Q;
    ec_point_t PQ = basis->PmQ;
    fp2_t ixP;
    fp2_t ixQ;
    fp2_t ixPQ;

    to_cubical_odd_i(&P, &Q, &PQ, &ixP, &ixQ, &ixPQ);
    biext_ladder(THREEpF, THREEpF_bitlen, ref_QnP, ref_nP, &P, &Q, &PQ, &ixP, &ixQ, &ixPQ, A24);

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
    printf("cubical_ladder8x lane=%d result=%s\n", lane, ok ? "PASS" : "FAIL");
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
                     &curve.A24);
    }

    cubical_ladder8x_8x1x1x1w(QnP, nP, P, Q, PQ, ixP, ixQ, ixPQ, A24, THREEpF, THREEpF_bitlen);

    for (int i = 0; i < 8; i++) {
        ok &= check_lane(i, &QnP[i], &nP[i], &ref_QnP[i], &ref_nP[i]);
    }

    return ok ? 0 : 1;
}
