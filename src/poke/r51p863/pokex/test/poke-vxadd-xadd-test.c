#include <stdio.h>

#include <curve.h>
#include <curve_extras.h>
#include <endomorphism_action.h>

#define main poke_encrypt_fixture_embedded_main
#include "poke-encrypt-fixture.c"
#undef main

typedef struct vxadd_case_t {
    const char *name;
    const char *lane0_label;
    const ec_basis_t *lane0;
    const char *lane1_label;
    const ec_basis_t *lane1;
} vxadd_case_t;

static int
point64_all_zero_vxadd(const ec_point_t *p)
{
    return fp2_is_zero(&p->x) && fp2_is_zero(&p->z);
}

static int
basis_has_zero_point_vxadd(const ec_basis_t *basis)
{
    return point64_all_zero_vxadd(&basis->P)
        || point64_all_zero_vxadd(&basis->Q)
        || point64_all_zero_vxadd(&basis->PmQ);
}

static int
projective_point_equal_vxadd(const ec_point_t *a, const ec_point_t *b)
{
    int a_zero = point64_all_zero_vxadd(a);
    int b_zero = point64_all_zero_vxadd(b);
    fp2_t lhs;
    fp2_t rhs;

    if (a_zero || b_zero) {
        return a_zero && b_zero;
    }

    fp2_mul(&lhs, &a->x, &b->z);
    fp2_mul(&rhs, &b->x, &a->z);
    fp2_sub(&lhs, &lhs, &rhs);
    return fp2_is_zero(&lhs);
}

static int
check_lane_output(const char *case_name,
                  const char *lane_label,
                  int lane,
                  const ec_point_t *scalar_out,
                  const ec_point_t *vector_out)
{
    int scalar_zero = point64_all_zero_vxadd(scalar_out);
    int vector_zero = point64_all_zero_vxadd(vector_out);
    int equal = projective_point_equal_vxadd(scalar_out, vector_out);
    int ok = equal && (!vector_zero || scalar_zero);

    printf("VXADD_XADD_CASE name=%s lane=%d label=%s scalar_zero=%d vector_zero=%d eq=%s status=%s\n",
           case_name,
           lane,
           lane_label,
           scalar_zero,
           vector_zero,
           equal ? "PASS" : "FAIL",
           ok ? "PASS" : "FAIL");

    return ok;
}

static int
run_vxadd_case(const vxadd_case_t *test_case)
{
    ec_point_t scalar0 = { 0 };
    ec_point_t scalar1 = { 0 };
    ec_point_t vector0 = { 0 };
    ec_point_t vector1 = { 0 };
    ec_point_51t p0 = { 0 }, q0 = { 0 }, pmq0 = { 0 };
    ec_point_51t p1 = { 0 }, q1 = { 0 }, pmq1 = { 0 };
    ec_point_51t r0 = { 0 }, r1 = { 0 };
    int ok = 1;

    if (basis_has_zero_point_vxadd(test_case->lane0)) {
        printf("VXADD_XADD_CASE name=%s lane=0 label=%s check=INPUT_NONZERO status=FAIL\n",
               test_case->name,
               test_case->lane0_label);
        ok = 0;
    }
    if (basis_has_zero_point_vxadd(test_case->lane1)) {
        printf("VXADD_XADD_CASE name=%s lane=1 label=%s check=INPUT_NONZERO status=FAIL\n",
               test_case->name,
               test_case->lane1_label);
        ok = 0;
    }
    if (!ok) {
        return 0;
    }

    xADD(&scalar0,
         &test_case->lane0->P,
         &test_case->lane0->Q,
         &test_case->lane0->PmQ);
    xADD(&scalar1,
         &test_case->lane1->P,
         &test_case->lane1->Q,
         &test_case->lane1->PmQ);

    ec64to51(&p0, &test_case->lane0->P);
    ec64to51(&q0, &test_case->lane0->Q);
    ec64to51(&pmq0, &test_case->lane0->PmQ);
    ec64to51(&p1, &test_case->lane1->P);
    ec64to51(&q1, &test_case->lane1->Q);
    ec64to51(&pmq1, &test_case->lane1->PmQ);

    vxadd_2x4x1x1w(&r0, &r1, &p0, &q0, &pmq0, &p1, &q1, &pmq1);

    ec51to64(&vector0, &r0);
    ec51to64(&vector1, &r1);

    if (!check_lane_output(test_case->name,
                           test_case->lane0_label,
                           0,
                           &scalar0,
                           &vector0)) {
        ok = 0;
    }
    if (!check_lane_output(test_case->name,
                           test_case->lane1_label,
                           1,
                           &scalar1,
                           &vector1)) {
        ok = 0;
    }

    return ok;
}

int
main(void)
{
    scalar_encrypt_replay_checkpoints_t checkpoints = { 0 };
    poke_ct_t scalar_ct = { 0 };
    int ok = 1;
    int passed = 0;

    if (!scalar_encrypt_replay(&scalar_ct, &checkpoints)) {
        printf("VXADD_XADD_SETUP status=FAIL\n");
        return 1;
    }

    const vxadd_case_t cases[] = {
        { "e0_two_e0_xy", "E0_two", &BASIS_EVEN, "E0_xy", &BASIS_C },
        { "eb_two_eab_two", "EB_two", &checkpoints.E0_two_after_eval, "EAB_two", &checkpoints.EA_two_after_eval },
        { "eb_xy_eab_xy", "EB_xy", &checkpoints.E0_xy_after_eval, "EAB_xy", &checkpoints.EA_xy_after_eval },
        { "e0_two_eb_two", "E0_two", &BASIS_EVEN, "EB_two", &checkpoints.E0_two_after_eval },
        { "e0_xy_eab_xy", "E0_xy", &BASIS_C, "EAB_xy", &checkpoints.EA_xy_after_eval },
    };
    const int case_count = (int)(sizeof(cases) / sizeof(cases[0]));

    for (int i = 0; i < case_count; i++) {
        if (run_vxadd_case(&cases[i])) {
            passed++;
        } else {
            ok = 0;
        }
    }

    printf("VXADD_XADD_SUMMARY cases=%d lanes=%d passed=%d status=%s\n",
           case_count,
           2 * case_count,
           passed,
           ok ? "PASS" : "FAIL");

    return ok ? 0 : 1;
}
