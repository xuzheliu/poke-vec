#include <biextension.h>
#include <curve_extras.h>
#include <ec.h>
#include <ec_params.h>
#include <endomorphism_action.h>
#include <fp2.h>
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

void biext_ladder_qq4_reference(const digit_t *n,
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

void weil_odd(fp2_t *r,
              const digit_t *n,
              const int n_bitlen,
              ec_point_t *P,
              ec_point_t *Q,
              ec_point_t *PQ,
              const ec_point_t *A24);

void weil_odd_biextdbl_qq4_reference(fp2_t *r,
                                     const digit_t *n,
                                     const int n_bitlen,
                                     ec_point_t *P,
                                     ec_point_t *Q,
                                     ec_point_t *PQ,
                                     const ec_point_t *A24);

static void
make_e0_a24(ec_point_t *A24)
{
    ec_curve_t curve = CURVE_E0;
    ec_point_t AC;

    fp2_copy(&AC.x, &curve.A);
    fp2_copy(&AC.z, &curve.C);
    A24_from_AC(A24, &AC);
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

static int
xz_exact_equal(const ec_point_t *a, const ec_point_t *b)
{
    return fp2_is_equal(&a->x, &b->x) && fp2_is_equal(&a->z, &b->z);
}

static int
check_pairing_case(const char *label, const digit_t *n, int n_bitlen, const ec_basis_t *basis)
{
    ec_point_t A24;
    ec_point_t standard_P = basis->P;
    ec_point_t standard_Q = basis->Q;
    ec_point_t standard_PQ = basis->PmQ;
    ec_point_t qq4_P = basis->P;
    ec_point_t qq4_Q = basis->Q;
    ec_point_t qq4_PQ = basis->PmQ;
    fp2_t standard_r;
    fp2_t qq4_r;

    make_e0_a24(&A24);

    weil_odd(&standard_r, n, n_bitlen, &standard_P, &standard_Q, &standard_PQ, &A24);
    weil_odd_biextdbl_qq4_reference(&qq4_r, n, n_bitlen, &qq4_P, &qq4_Q, &qq4_PQ, &A24);

    if (!fp2_is_equal(&standard_r, &qq4_r)) {
        printf("%s: qq4 pairing reference mismatch\n", label);
        fp2_print("standard", &standard_r);
        fp2_print("qq4", &qq4_r);
        return 1;
    }

    printf("%s pairing: PASS\n", label);
    return 0;
}

static int
check_ladder_reference_case(const char *label, const digit_t *n, int n_bitlen, const ec_basis_t *basis)
{
    ec_point_t A24;
    ec_point_t standard_P = basis->P;
    ec_point_t standard_Q = basis->Q;
    ec_point_t standard_PQ = basis->PmQ;
    ec_point_t qq4_P = basis->P;
    ec_point_t qq4_Q = basis->Q;
    ec_point_t qq4_PQ = basis->PmQ;
    fp2_t standard_ixP, standard_ixQ, standard_ixPQ;
    fp2_t qq4_ixP, qq4_ixQ, qq4_ixPQ;
    ec_point_t standard_QnP, standard_nP;
    ec_point_t qq4_QnP, qq4_nP;
    int same_projective;
    int same_exact;

    make_e0_a24(&A24);
    to_cubical_odd_i(&standard_P, &standard_Q, &standard_PQ, &standard_ixP, &standard_ixQ, &standard_ixPQ);
    to_cubical_odd_i(&qq4_P, &qq4_Q, &qq4_PQ, &qq4_ixP, &qq4_ixQ, &qq4_ixPQ);

    biext_ladder(n,
                 n_bitlen,
                 &standard_QnP,
                 &standard_nP,
                 &standard_P,
                 &standard_Q,
                 &standard_PQ,
                 &standard_ixP,
                 &standard_ixQ,
                 &standard_ixPQ,
                 &A24);
    biext_ladder_qq4_reference(n,
                               n_bitlen,
                               &qq4_QnP,
                               &qq4_nP,
                               &qq4_P,
                               &qq4_Q,
                               &qq4_PQ,
                               &qq4_ixP,
                               &qq4_ixQ,
                               &qq4_ixPQ,
                               &A24);

    same_projective = xz_projective_equal(&standard_QnP, &qq4_QnP) &&
                      xz_projective_equal(&standard_nP, &qq4_nP);
    same_exact = xz_exact_equal(&standard_QnP, &qq4_QnP) && xz_exact_equal(&standard_nP, &qq4_nP);

    if (!same_projective || same_exact) {
        printf("%s ladder-reference: projective=%s exact=%s\n",
               label,
               same_projective ? "PASS" : "FAIL",
               same_exact ? "SAME" : "DIFFERENT");
        return 1;
    }

    printf("%s ladder-reference: PASS\n", label);
    return 0;
}

static int
run_case(const char *label, const digit_t *n, int n_bitlen, const ec_basis_t *basis)
{
    int failed = 0;

    failed |= check_pairing_case(label, n, n_bitlen, basis);
    failed |= check_ladder_reference_case(label, n, n_bitlen, basis);
    return failed;
}

int
main(void)
{
    int failed = 0;

    failed |= run_case("THREEpF", THREEpF, THREEpF_bitlen, &BASIS_THREE);
    failed |= run_case("FIVEpF", FIVEpF, FIVEpF_bitlen, &BASIS_C);
    failed |= run_case("THREE_FIVE_pF", THREE_FIVE_pF, THREE_FIVE_bitlen, &BASIS_CHALLENGE);

    return failed;
}
