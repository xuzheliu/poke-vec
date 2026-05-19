#include <curve_extras.h>
#include <ec_params.h>
#include <endomorphism_action.h>
#include <fp2.h>
#include <stdio.h>
#include <stdlib.h>

static int
jac_is_zero(const jac_point_t *P)
{
    return fp2_is_zero(&P->x) && fp2_is_zero(&P->z);
}

static int
jac_is_inverse(const jac_point_t *P, const jac_point_t *Q)
{
    jac_point_t negP;

    jac_neg(&negP, P);
    return is_jac_equal(&negP, Q);
}

static void
components_to_sum_diff(ec_point_t *sum, ec_point_t *diff, const add_components_t *comp)
{
    fp2_sub(&sum->x, &comp->u, &comp->v);
    fp2_copy(&sum->z, &comp->w);
    fp2_add(&diff->x, &comp->u, &comp->v);
    fp2_copy(&diff->z, &comp->w);
}

static int
check_components_case(const char *label, const jac_point_t *P, const jac_point_t *Q, const ec_curve_t *curve)
{
    add_components_t comp;
    ec_point_t got_sum, got_diff;
    ec_point_t expected_sum, expected_diff;
    jac_point_t sum_jac, diff_jac, negQ;

    if (jac_is_zero(P) || jac_is_zero(Q) || is_jac_equal(P, Q) || jac_is_inverse(P, Q)) {
        printf("%s: invalid test fixture for distinct non-opposite inputs\n", label);
        return 1;
    }

    jac_to_xz_add_components(&comp, P, Q, curve);
    components_to_sum_diff(&got_sum, &got_diff, &comp);

    ADD(&sum_jac, P, Q, curve);
    jac_to_xz(&expected_sum, &sum_jac);

    jac_neg(&negQ, Q);
    ADD(&diff_jac, P, &negQ, curve);
    jac_to_xz(&expected_diff, &diff_jac);

    if (!is_point_equal(&got_sum, &expected_sum)) {
        printf("%s: P+Q component mismatch\n", label);
        point_print("got P+Q", got_sum);
        point_print("expected P+Q", expected_sum);
        return 1;
    }

    if (!is_point_equal(&got_diff, &expected_diff)) {
        printf("%s: P-Q component mismatch\n", label);
        point_print("got P-Q", got_diff);
        point_print("expected P-Q", expected_diff);
        return 1;
    }

    return 0;
}

static int
check_basis_cases(const char *label, const ec_basis_t *basis_in)
{
    ec_curve_t curve = CURVE_E0;
    ec_basis_t basis = *basis_in;
    jac_point_t P, Q, P2, Q2, PpQ, PmQ, negQ;
    int failed = 0;

    lift_basis(&P, &Q, &basis, &curve);
    if (!fp2_is_one(&curve.C)) {
        printf("%s: lift_basis did not normalize curve C\n", label);
        return 1;
    }

    DBL(&P2, &P, &curve);
    DBL(&Q2, &Q, &curve);
    ADD(&PpQ, &P, &Q, &curve);
    jac_neg(&negQ, &Q);
    ADD(&PmQ, &P, &negQ, &curve);

    failed |= check_components_case("basis P,Q", &P, &Q, &curve);
    failed |= check_components_case("basis 2P,Q", &P2, &Q, &curve);
    failed |= check_components_case("basis P,2Q", &P, &Q2, &curve);
    failed |= check_components_case("basis P+Q,P-Q", &PpQ, &PmQ, &curve);

    if (failed != 0) {
        printf("%s: add-components checks failed\n", label);
    }

    return failed;
}

int
main(int argc, char *argv[])
{
    int loops = 1;
    int failed = 0;

    if (argc > 1) {
        loops = atoi(argv[1]);
    }

    for (int i = 0; i < loops; i++) {
        failed |= check_basis_cases("BASIS_EVEN", &BASIS_EVEN);
        failed |= check_basis_cases("BASIS_THREE", &BASIS_THREE);
    }

    if (failed == 0) {
        printf("add-components: PASS\n");
    }

    return failed;
}
