#include <curve.h>
#include <curve_extras.h>
#include <endomorphism_action.h>
#include <fp2.h>
#include <torsion_constants.h>

#include <stdio.h>
#include <string.h>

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
void ratio(fp2_t *r, ec_point_t const *PnQ, ec_point_t const *nQ, ec_point_t const *P);
void weil_odd(fp2_t *r, const digit_t *n, const int n_bitlen, ec_point_t *P, ec_point_t *Q, ec_point_t *PQ, const ec_point_t *A24);

typedef void (*cubical_ladder2x_fn)(ec_point_52t *QnP,
                                    ec_point_52t *nP,
                                    ec_point_52t *PnQ,
                                    ec_point_52t *nQ,
                                    const ec_point_52t *P,
                                    const ec_point_52t *Q,
                                    const ec_point_52t *PQ,
                                    const fp2_52t *ixP,
                                    const fp2_52t *ixQ,
                                    const fp2_52t *ixPQ,
                                    const fp2_52t *A,
                                    const digit_t *m,
                                    size_t mbitlen);

static void
fp2_64to52_local(fp2_52t *dst, const fp2_t *src)
{
    mp_64to52(&dst->re, &src->re);
    mp_64to52(&dst->im, &src->im);
}

static void
print_fp2_equal_failure(const char *label, const fp2_t *expected, const fp2_t *actual)
{
    (void)expected;
    (void)actual;
    printf("%s result=FAIL\n", label);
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

static void
weil_from_ladder_outputs(fp2_t *r,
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

static void
check_ladder_points(const char *label,
                    const ec_point_52t *QnP52,
                    const ec_point_52t *nP52,
                    const ec_point_52t *PnQ52,
                    const ec_point_52t *nQ52,
                    const ec_point_t *ref_QnP,
                    const ec_point_t *ref_nP,
                    const ec_point_t *ref_PnQ,
                    const ec_point_t *ref_nQ)
{
    ec_point_t QnP;
    ec_point_t nP;
    ec_point_t PnQ;
    ec_point_t nQ;

    ec52to64(&QnP, QnP52);
    ec52to64(&nP, nP52);
    ec52to64(&PnQ, PnQ52);
    ec52to64(&nQ, nQ52);

    printf("%s projective QnP=%s nP=%s PnQ=%s nQ=%s\n",
           label,
           xz_projective_equal(&QnP, ref_QnP) ? "PASS" : "FAIL",
           xz_projective_equal(&nP, ref_nP) ? "PASS" : "FAIL",
           xz_projective_equal(&PnQ, ref_PnQ) ? "PASS" : "FAIL",
           xz_projective_equal(&nQ, ref_nQ) ? "PASS" : "FAIL");
    printf("%s exact QnP=%s nP=%s PnQ=%s nQ=%s\n",
           label,
           xz_exact_equal(&QnP, ref_QnP) ? "PASS" : "FAIL",
           xz_exact_equal(&nP, ref_nP) ? "PASS" : "FAIL",
           xz_exact_equal(&PnQ, ref_PnQ) ? "PASS" : "FAIL",
           xz_exact_equal(&nQ, ref_nQ) ? "PASS" : "FAIL");
}

static int
run_weil_case(const char *label, cubical_ladder2x_fn ladder, int qq4_reference, int use_a24)
{
    ec_curve_t curve = CURVE_E0;
    ec_point_t ref_P = BASIS_THREE.P;
    ec_point_t ref_Q = BASIS_THREE.Q;
    ec_point_t ref_PQ = BASIS_THREE.PmQ;
    ec_point_t P = BASIS_THREE.P;
    ec_point_t Q = BASIS_THREE.Q;
    ec_point_t PQ = BASIS_THREE.PmQ;
    fp2_t ixP;
    fp2_t ixQ;
    fp2_t ixPQ;
    fp2_t expected;
    fp2_t actual;
    ec_point_t ref_QnP;
    ec_point_t ref_nP;
    ec_point_t ref_PnQ;
    ec_point_t ref_nQ;
    ec_point_52t P52;
    ec_point_52t Q52;
    ec_point_52t PQ52;
    ec_point_52t QnP52;
    ec_point_52t nP52;
    ec_point_52t PnQ52;
    ec_point_52t nQ52;
    fp2_52t ixP52;
    fp2_52t ixQ52;
    fp2_52t ixPQ52;
    fp2_52t A52;

    ec_curve_normalize_A24(&curve);
    weil_odd(&expected, THREEpF, THREEpF_bitlen, &ref_P, &ref_Q, &ref_PQ, &curve.A24);

    to_cubical_odd_i(&P, &Q, &PQ, &ixP, &ixQ, &ixPQ);
    if (qq4_reference) {
        // The internally reordered 2x vector cladders keep cubical DBL outputs
        // in the QQx4 representative used by their pairing path.
        biext_ladder_qq4_reference(THREEpF, THREEpF_bitlen, &ref_QnP, &ref_nP, &P, &Q, &PQ, &ixP, &ixQ, &ixPQ, &curve.A24);
        biext_ladder_qq4_reference(THREEpF, THREEpF_bitlen, &ref_PnQ, &ref_nQ, &Q, &P, &PQ, &ixQ, &ixP, &ixPQ, &curve.A24);
    } else {
        biext_ladder(THREEpF, THREEpF_bitlen, &ref_QnP, &ref_nP, &P, &Q, &PQ, &ixP, &ixQ, &ixPQ, &curve.A24);
        biext_ladder(THREEpF, THREEpF_bitlen, &ref_PnQ, &ref_nQ, &Q, &P, &PQ, &ixQ, &ixP, &ixPQ, &curve.A24);
    }

    ec64to52(&P52, &P);
    ec64to52(&Q52, &Q);
    ec64to52(&PQ52, &PQ);
    fp2_64to52_local(&ixP52, &ixP);
    fp2_64to52_local(&ixQ52, &ixQ);
    fp2_64to52_local(&ixPQ52, &ixPQ);
    fp2_64to52_local(&A52, use_a24 ? &curve.A24.x : &curve.A);

    ladder(&QnP52,
           &nP52,
           &PnQ52,
           &nQ52,
           &P52,
           &Q52,
           &PQ52,
           &ixP52,
           &ixQ52,
           &ixPQ52,
           &A52,
           THREEpF,
           THREEpF_bitlen);

    weil_from_ladder_outputs(&actual, &QnP52, &nP52, &PnQ52, &nQ52, &P, &Q);
    check_ladder_points(label, &QnP52, &nP52, &PnQ52, &nQ52, &ref_QnP, &ref_nP, &ref_PnQ, &ref_nQ);

    if (fp2_is_equal(&actual, &expected)) {
        printf("%s result=PASS\n", label);
        return 1;
    }

    print_fp2_equal_failure(label, &expected, &actual);
    return 0;
}

int
main(void)
{
    int ok = 1;

    ok &= run_weil_case("cubical_ladder2x_svt_weil_odd", cubical_ladder2x_svt_2x4x1x1w, 1, 0);
    ok &= run_weil_case("cubical_ladder2x_m0_weil_odd", cubical_ladder2x_m0_2x4x1x1w, 1, 0);
    ok &= run_weil_case("cubical_ladder2x_direct_weil_odd", cubical_ladder2x_direct_2x4x1w, 0, 1);

    return ok ? 0 : 1;
}
