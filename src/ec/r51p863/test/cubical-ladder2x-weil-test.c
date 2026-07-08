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

typedef void (*cubical_ladder2x_fn)(ec_point_51t *QnP,
                                    ec_point_51t *nP,
                                    ec_point_51t *PnQ,
                                    ec_point_51t *nQ,
                                    const ec_point_51t *P,
                                    const ec_point_51t *Q,
                                    const ec_point_51t *PQ,
                                    const fp2_51t *ixP,
                                    const fp2_51t *ixQ,
                                    const fp2_51t *ixPQ,
                                    const fp2_51t *A,
                                    const digit_t *m,
                                    size_t mbitlen);

static void
fp2_64to51_local(fp2_51t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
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
                         const ec_point_51t *QnP51,
                         const ec_point_51t *nP51,
                         const ec_point_51t *PnQ51,
                         const ec_point_51t *nQ51,
                         const ec_point_t *P,
                         const ec_point_t *Q)
{
    fp2_t qnp_ratio;
    fp2_t pnq_ratio;
    ec_point_t QnP;
    ec_point_t nP;
    ec_point_t PnQ;
    ec_point_t nQ;

    ec51to64(&QnP, QnP51);
    ec51to64(&nP, nP51);
    ec51to64(&PnQ, PnQ51);
    ec51to64(&nQ, nQ51);

    ratio(&qnp_ratio, &QnP, &nP, Q);
    ratio(&pnq_ratio, &PnQ, &nQ, P);
    fp2_inv(&pnq_ratio);
    fp2_mul(r, &qnp_ratio, &pnq_ratio);
}

static void
check_ladder_points(const char *label,
                    const ec_point_51t *QnP51,
                    const ec_point_51t *nP51,
                    const ec_point_51t *PnQ51,
                    const ec_point_51t *nQ51,
                    const ec_point_t *ref_QnP,
                    const ec_point_t *ref_nP,
                    const ec_point_t *ref_PnQ,
                    const ec_point_t *ref_nQ)
{
    ec_point_t QnP;
    ec_point_t nP;
    ec_point_t PnQ;
    ec_point_t nQ;

    ec51to64(&QnP, QnP51);
    ec51to64(&nP, nP51);
    ec51to64(&PnQ, PnQ51);
    ec51to64(&nQ, nQ51);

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
run_weil_case(const char *label,
              cubical_ladder2x_fn ladder,
              int qq4_reference,
              int use_a24,
              const digit_t *m,
              int mbitlen)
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
    ec_point_51t P51;
    ec_point_51t Q51;
    ec_point_51t PQ51;
    ec_point_51t QnP51;
    ec_point_51t nP51;
    ec_point_51t PnQ51;
    ec_point_51t nQ51;
    fp2_51t ixP51;
    fp2_51t ixQ51;
    fp2_51t ixPQ51;
    fp2_51t A51;

    ec_curve_normalize_A24(&curve);
    weil_odd(&expected, m, mbitlen, &ref_P, &ref_Q, &ref_PQ, &curve.A24);

    to_cubical_odd_i(&P, &Q, &PQ, &ixP, &ixQ, &ixPQ);
    if (qq4_reference) {
        // The internally reordered 2x vector cladders keep cubical DBL outputs
        // in the QQx4 representative used by their pairing path.
        biext_ladder_qq4_reference(m, mbitlen, &ref_QnP, &ref_nP, &P, &Q, &PQ, &ixP, &ixQ, &ixPQ, &curve.A24);
        biext_ladder_qq4_reference(m, mbitlen, &ref_PnQ, &ref_nQ, &Q, &P, &PQ, &ixQ, &ixP, &ixPQ, &curve.A24);
    } else {
        biext_ladder(m, mbitlen, &ref_QnP, &ref_nP, &P, &Q, &PQ, &ixP, &ixQ, &ixPQ, &curve.A24);
        biext_ladder(m, mbitlen, &ref_PnQ, &ref_nQ, &Q, &P, &PQ, &ixQ, &ixP, &ixPQ, &curve.A24);
    }

    ec64to51(&P51, &P);
    ec64to51(&Q51, &Q);
    ec64to51(&PQ51, &PQ);
    fp2_64to51_local(&ixP51, &ixP);
    fp2_64to51_local(&ixQ51, &ixQ);
    fp2_64to51_local(&ixPQ51, &ixPQ);
    fp2_64to51_local(&A51, use_a24 ? &curve.A24.x : &curve.A);

    ladder(&QnP51,
           &nP51,
           &PnQ51,
           &nQ51,
           &P51,
           &Q51,
           &PQ51,
           &ixP51,
           &ixQ51,
           &ixPQ51,
           &A51,
           m,
           (size_t)mbitlen);

    weil_from_ladder_outputs(&actual, &QnP51, &nP51, &PnQ51, &nQ51, &P, &Q);
    check_ladder_points(label, &QnP51, &nP51, &PnQ51, &nQ51, &ref_QnP, &ref_nP, &ref_PnQ, &ref_nQ);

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
    const digit_t one[NWORDS_ORDER] = { 1 };
    const digit_t two[NWORDS_ORDER] = { 2 };
    const digit_t three[NWORDS_ORDER] = { 3 };
    int ok = 1;

    ok &= run_weil_case("cubical_ladder2x_weil_odd_m1", cubical_ladder2x_2x4x1x1w, 1, 0, one, 1);
    ok &= run_weil_case("cubical_ladder2x_fused_weil_odd_m1", cubical_ladder2x_fused_2x4x1x1w, 1, 0, one, 1);
    ok &= run_weil_case("cubical_ladder2x_weil_odd_m2", cubical_ladder2x_2x4x1x1w, 1, 0, two, 2);
    ok &= run_weil_case("cubical_ladder2x_fused_weil_odd_m2", cubical_ladder2x_fused_2x4x1x1w, 1, 0, two, 2);
    ok &= run_weil_case("cubical_ladder2x_weil_odd_m3", cubical_ladder2x_2x4x1x1w, 1, 0, three, 2);
    ok &= run_weil_case("cubical_ladder2x_fused_weil_odd_m3", cubical_ladder2x_fused_2x4x1x1w, 1, 0, three, 2);
    ok &= run_weil_case("cubical_ladder2x_weil_odd", cubical_ladder2x_2x4x1x1w, 1, 0, THREEpF, THREEpF_bitlen);
    ok &= run_weil_case("cubical_ladder2x_fused_weil_odd", cubical_ladder2x_fused_2x4x1x1w, 1, 0, THREEpF, THREEpF_bitlen);
    ok &= run_weil_case("cubical_ladder2x_direct_weil_odd", cubical_ladder2x_direct_2x4x1w, 0, 1, THREEpF, THREEpF_bitlen);

    return ok ? 0 : 1;
}
