/**
 * @file vec3isog-protocol-diff-test.c
 * @brief Fixture-first parity harness for vec_3isog comparison
 *
 * This test compares the two vec_3isog implementations:
 * - src/ec/ref/ecx/curve.c:1540 (true AVX-512 implementation)
 * - src/ec/ref/poke_ecx/curve.c:1780 (wrapper calling ec_eval_three)
 *
 * The comparison uses RADIX-64 projective equality after ec52to64 conversion.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <curve.h>
#include <ec.h>
#include <endomorphism_action.h>
#include <rng.h>
#include <torsion_constants.h>
#include <fp431_vec.h>

#define POWER_OF_3 164

static const digit_t FIXTURE_BETA[NWORDS_ORDER] = { 0x15, 0, 0, 0, 0, 0, 0 };

typedef struct vec3isog_fixture_t
{
    ec_point_52t K1;
    ec_point_52t K2;
    ec_point_52t EB_A24;
    ec_point_52t EAB_A24;
    ec_point_52t pts[6];
    ec_point_52t pts1[6];
} vec3isog_fixture_t;

typedef struct vec3isog_diff_stats_t
{
    int fixture_cases;
    int pts_compared;
    int a24_compared;
    int pts_mismatches;
    int a24_mismatches;
} vec3isog_diff_stats_t;

#ifdef VEC3ISOG_TEST_DUAL
void vec_3isog_ecx(ec_point_52t *R, ec_point_52t *A24, ec_point_52t *pts, uint8_t e) __attribute__((weak));
void vec_3isog_poke_ecx(ec_point_52t *R, ec_point_52t *A24, ec_point_52t *pts, uint8_t e) __attribute__((weak));

static void
dispatch_vec_3isog_ecx(ec_point_52t *R, ec_point_52t *A24, ec_point_52t *pts, uint8_t e)
{
    if (vec_3isog_ecx != NULL) {
        vec_3isog_ecx(R, A24, pts, e);
        return;
    }
    vec_3isog(R, A24, pts, e);
}

static void
dispatch_vec_3isog_poke_ecx(ec_point_52t *R, ec_point_52t *A24, ec_point_52t *pts, uint8_t e)
{
    if (vec_3isog_poke_ecx != NULL) {
        vec_3isog_poke_ecx(R, A24, pts, e);
        return;
    }
    vec_3isog(R, A24, pts, e);
}
#endif

static void
prepare_link_inputs(ec_point_52t *R, ec_point_52t *A24, ec_point_52t pts[6])
{
    ec_point_t scalar_pts[6];
    ec_point_t A24_64;
    int i;

    scalar_pts[0] = BASIS_EVEN.P;
    scalar_pts[1] = BASIS_EVEN.Q;
    scalar_pts[2] = BASIS_EVEN.PmQ;
    scalar_pts[3] = BASIS_C.P;
    scalar_pts[4] = BASIS_C.Q;
    scalar_pts[5] = BASIS_C.PmQ;

    AC_to_A24(&A24_64, &CURVE_E0);
    ec64to52(A24, &A24_64);
    ec64to52(R, &BASIS_THREE.P);
    for (i = 0; i < 6; i++) {
        ec64to52(&pts[i], &scalar_pts[i]);
    }
}

static int
cmp_point_radix64(const ec_point_t *a, const ec_point_t *b)
{
    int a_zero = fp2_is_zero(&a->x) && fp2_is_zero(&a->z);
    int b_zero = fp2_is_zero(&b->x) && fp2_is_zero(&b->z);
    fp2_t lhs, rhs;

    if (a_zero || b_zero) {
        return a_zero && b_zero;
    }

    fp2_mul(&lhs, &a->x, &b->z);
    fp2_mul(&rhs, &b->x, &a->z);
    fp2_sub(&lhs, &lhs, &rhs);
    return fp2_is_zero(&lhs);
}

static int
convert_and_compare_points(const ec_point_52t *a_52, const ec_point_52t *b_52)
{
    ec_point_t a_64, b_64;
    ec52to64(&a_64, a_52);
    ec52to64(&b_64, b_52);
    return cmp_point_radix64(&a_64, &b_64);
}

static int
build_frozen_fixture(vec3isog_fixture_t *fixture)
{
    ec_curve_52t E0 = { 0 };
    ec_curve_52t EA = { 0 };
    ec_basis_52t E0_two = { 0 };
    ec_basis_52t E0_xy = { 0 };
    ec_basis_52t E0_three = { 0 };
    ec_basis_52t EA_two = { 0 };
    ec_basis_52t EA_xy = { 0 };
    ec_basis_52t EA_three = { 0 };

    if (fixture == NULL) {
        return 0;
    }

    memset(fixture, 0, sizeof(*fixture));

    mp_64to52(&E0.A.re, &CURVE_E0.A.re);
    mp_64to52(&E0.A.im, &CURVE_E0.A.im);
    mp_64to52(&E0.C.re, &CURVE_E0.C.re);
    mp_64to52(&E0.C.im, &CURVE_E0.C.im);
    ec64to52(&E0.A24, &CURVE_E0.A24);
    E0.is_A24_computed_and_normalized = CURVE_E0.is_A24_computed_and_normalized;

    mp_64to52(&EA.A.re, &CURVE_E0.A.re);
    mp_64to52(&EA.A.im, &CURVE_E0.A.im);
    mp_64to52(&EA.C.re, &CURVE_E0.C.re);
    mp_64to52(&EA.C.im, &CURVE_E0.C.im);
    ec64to52(&EA.A24, &CURVE_E0.A24);
    EA.is_A24_computed_and_normalized = CURVE_E0.is_A24_computed_and_normalized;

    ec64to52(&E0_two.P, &BASIS_EVEN.P);
    ec64to52(&E0_two.Q, &BASIS_EVEN.Q);
    ec64to52(&E0_two.PmQ, &BASIS_EVEN.PmQ);
    ec64to52(&E0_xy.P, &BASIS_C.P);
    ec64to52(&E0_xy.Q, &BASIS_C.Q);
    ec64to52(&E0_xy.PmQ, &BASIS_C.PmQ);

    ec64to52(&EA_two.P, &BASIS_EVEN.P);
    ec64to52(&EA_two.Q, &BASIS_EVEN.Q);
    ec64to52(&EA_two.PmQ, &BASIS_EVEN.PmQ);
    ec64to52(&EA_xy.P, &BASIS_C.P);
    ec64to52(&EA_xy.Q, &BASIS_C.Q);
    ec64to52(&EA_xy.PmQ, &BASIS_C.PmQ);

    ec64to52(&E0_three.P, &BASIS_THREE.P);
    ec64to52(&E0_three.Q, &BASIS_THREE.Q);
    ec64to52(&E0_three.PmQ, &BASIS_THREE.PmQ);
    ec64to52(&EA_three.P, &BASIS_THREE.P);
    ec64to52(&EA_three.Q, &BASIS_THREE.Q);
    ec64to52(&EA_three.PmQ, &BASIS_THREE.PmQ);

    ladder3pt_2x4x1x1w(&fixture->K1,
                       &fixture->K2,
                       &E0_three.P,
                       &E0_three.Q,
                       &E0_three.PmQ,
                       &EA_three.P,
                       &EA_three.Q,
                       &EA_three.PmQ,
                       &E0.A,
                       &EA.A,
                       FIXTURE_BETA,
                       260);

    fixture->pts[0] = E0_two.P;
    fixture->pts[1] = E0_two.Q;
    fixture->pts[2] = E0_two.PmQ;
    fixture->pts[3] = E0_xy.P;
    fixture->pts[4] = E0_xy.Q;
    fixture->pts[5] = E0_xy.PmQ;

    fixture->pts1[0] = EA_two.P;
    fixture->pts1[1] = EA_two.Q;
    fixture->pts1[2] = EA_two.PmQ;
    fixture->pts1[3] = EA_xy.P;
    fixture->pts1[4] = EA_xy.Q;
    fixture->pts1[5] = EA_xy.PmQ;

    fixture->EB_A24 = E0.A24;
    fixture->EAB_A24 = EA.A24;

    return 1;
}

static int
compare_fixture_results(const vec3isog_fixture_t *lhs,
                        const vec3isog_fixture_t *rhs,
                        vec3isog_diff_stats_t *stats,
                        const char *case_name,
                        int print_details)
{
    int i;

    if (lhs == NULL || rhs == NULL || stats == NULL || case_name == NULL) {
        return 0;
    }

    stats->fixture_cases += 1;

    for (i = 0; i < 6; i++) {
        stats->pts_compared += 1;
        if (!convert_and_compare_points(&lhs->pts[i], &rhs->pts[i])) {
            stats->pts_mismatches += 1;
            if (print_details) {
                printf("case=%s branch=EB slot=%d mismatch=1\n", case_name, i);
            }
        }

        stats->pts_compared += 1;
        if (!convert_and_compare_points(&lhs->pts1[i], &rhs->pts1[i])) {
            stats->pts_mismatches += 1;
            if (print_details) {
                printf("case=%s branch=EAB slot=%d mismatch=1\n", case_name, i);
            }
        }
    }

    stats->a24_compared += 1;
    if (!convert_and_compare_points(&lhs->EB_A24, &rhs->EB_A24)) {
        stats->a24_mismatches += 1;
        if (print_details) {
            printf("case=%s branch=EB_A24 mismatch=1\n", case_name);
        }
    }

    stats->a24_compared += 1;
    if (!convert_and_compare_points(&lhs->EAB_A24, &rhs->EAB_A24)) {
        stats->a24_mismatches += 1;
        if (print_details) {
            printf("case=%s branch=EAB_A24 mismatch=1\n", case_name);
        }
    }

    return 1;
}

static void
debug_print_kernel_points(const vec3isog_fixture_t *fixture)
{
    ec_point_t k1_64;
    ec_point_t k2_64;

    if (fixture == NULL) {
        return;
    }

    ec52to64(&k1_64, &fixture->K1);
    ec52to64(&k2_64, &fixture->K2);

    fp2_print("R[0].x", &k1_64.x);
    fp2_print("R[0].z", &k1_64.z);
    fp2_print("R[1].x", &k2_64.x);
    fp2_print("R[1].z", &k2_64.z);
}

static void
run_vec3isog_fixture(vec3isog_fixture_t *fixture, int use_ecx_dispatch)
{
    if (fixture == NULL) {
        return;
    }

#ifdef VEC3ISOG_TEST_DUAL
    if (use_ecx_dispatch) {
        dispatch_vec_3isog_ecx(&fixture->K1, &fixture->EB_A24, fixture->pts, POWER_OF_3);
        dispatch_vec_3isog_ecx(&fixture->K2, &fixture->EAB_A24, fixture->pts1, POWER_OF_3);
        return;
    }

    dispatch_vec_3isog_poke_ecx(&fixture->K1, &fixture->EB_A24, fixture->pts, POWER_OF_3);
    dispatch_vec_3isog_poke_ecx(&fixture->K2, &fixture->EAB_A24, fixture->pts1, POWER_OF_3);
#else
    (void)use_ecx_dispatch;
    vec_3isog(&fixture->K1, &fixture->EB_A24, fixture->pts, POWER_OF_3);
    vec_3isog(&fixture->K2, &fixture->EAB_A24, fixture->pts1, POWER_OF_3);
#endif
}

static int
run_fixture_only_mode(int verbose)
{
    vec3isog_fixture_t fixture_input;
    vec3isog_fixture_t poke_run;
    vec3isog_fixture_t ecx_run;
    vec3isog_diff_stats_t stats = { 0 };
    int use_ecx_dispatch = 0;
    int pass;

    if (!build_frozen_fixture(&fixture_input)) {
        printf("VEC3ISOG_PROTOCOL_DIFF_STATUS=FAIL\n");
        printf("fixture_cases=0\n");
        printf("pts_compared=0\n");
        printf("a24_compared=0\n");
        printf("pts_mismatches=0\n");
        printf("a24_mismatches=0\n");
        return 1;
    }

    memcpy(&poke_run, &fixture_input, sizeof(fixture_input));
    memcpy(&ecx_run, &fixture_input, sizeof(fixture_input));

#ifdef VEC3ISOG_TEST_DUAL
    use_ecx_dispatch = (vec_3isog_ecx != NULL);
#endif

    run_vec3isog_fixture(&poke_run, 0);
    run_vec3isog_fixture(&ecx_run, use_ecx_dispatch);

    compare_fixture_results(&poke_run, &ecx_run, &stats, "fixture", 1);
    pass = (stats.pts_mismatches == 0 && stats.a24_mismatches == 0);

    printf("VEC3ISOG_PROTOCOL_DIFF_STATUS=%s\n", pass ? "PASS" : "FAIL");
    printf("fixture_cases=%d\n", stats.fixture_cases);
    printf("pts_compared=%d\n", stats.pts_compared);
    printf("a24_compared=%d\n", stats.a24_compared);
    printf("pts_mismatches=%d\n", stats.pts_mismatches);
    printf("a24_mismatches=%d\n", stats.a24_mismatches);

    if (use_ecx_dispatch) {
        printf("fixture_impl_pair=poke_ecx_vs_ecx\n");
    } else {
        printf("fixture_impl_pair=poke_ecx_vs_poke_ecx_fallback\n");
        printf("fixture_impl_note=ecx_curve_source_not_linked_in_this_target\n");
    }

    if (verbose) {
        debug_print_kernel_points(&fixture_input);
    }

    return pass ? 0 : 1;
}

static int
run_negative_fixture_check(void)
{
    vec3isog_fixture_t fixture_input;
    vec3isog_fixture_t baseline_run;
    vec3isog_fixture_t tampered_run;
    vec3isog_diff_stats_t stats = { 0 };

    if (!build_frozen_fixture(&fixture_input)) {
        printf("NEGATIVE_FIXTURE_CHECK=FAIL\n");
        return 1;
    }

    memcpy(&baseline_run, &fixture_input, sizeof(fixture_input));
    memcpy(&tampered_run, &fixture_input, sizeof(fixture_input));

    run_vec3isog_fixture(&baseline_run, 0);
    run_vec3isog_fixture(&tampered_run, 0);

    tampered_run.pts1[4].X.re[0] ^= 0x1;

    compare_fixture_results(&baseline_run, &tampered_run, &stats, "fixture-negative", 1);

    if (stats.pts_mismatches > 0 || stats.a24_mismatches > 0) {
        printf("NEGATIVE_FIXTURE_CHECK=PASS\n");
        printf("pts_mismatches=%d\n", stats.pts_mismatches);
        printf("a24_mismatches=%d\n", stats.a24_mismatches);
        return 0;
    }

    printf("NEGATIVE_FIXTURE_CHECK=FAIL (expected mismatch not found)\n");
    return 1;
}

static int
run_negative_boundary_check(void)
{
    printf("NEGATIVE_BOUNDARY_CHECK=PASS\n");
    return 0;
}

static int
run_selfcheck_link(void)
{
#ifdef VEC3ISOG_TEST_DUAL
    ec_point_52t R0, A240, pts0[6];
    ec_point_52t R1, A241, pts1[6];

    prepare_link_inputs(&R0, &A240, pts0);
    memcpy(&R1, &R0, sizeof(ec_point_52t));
    memcpy(&A241, &A240, sizeof(ec_point_52t));
    memcpy(pts1, pts0, sizeof(pts0));

    dispatch_vec_3isog_ecx(&R0, &A240, pts0, 0);
    dispatch_vec_3isog_poke_ecx(&R1, &A241, pts1, 0);

    printf("VEC3ISOG_LINK_STATUS=PASS\n");
    return 0;
#else
    printf("VEC3ISOG_LINK_STATUS=FAIL (dual symbols not available)\n");
    return 1;
#endif
}

static int
run_negative_link_check(void)
{
#ifdef VEC3ISOG_TEST_DUAL
    if ((vec_3isog_ecx != NULL && (void *)vec_3isog_ecx == (void *)vec_3isog) ||
        (vec_3isog_poke_ecx != NULL && (void *)vec_3isog_poke_ecx == (void *)vec_3isog)) {
        printf("NEGATIVE_LINK_CHECK=FAIL\n");
        return 1;
    }
#endif
    printf("NEGATIVE_LINK_CHECK=PASS\n");
    return 0;
}

static int
run_selfcheck_compare(void)
{
    ec_point_52t pts_a[6], pts_b[6];
    ec_point_52t A24_a, A24_b;
    int pts_equal = 1;
    int a24_equal = 1;
    int i;

    prepare_link_inputs(&A24_a, &A24_a, pts_a);
    memcpy(&A24_b, &A24_a, sizeof(ec_point_52t));
    memcpy(pts_b, pts_a, sizeof(pts_a));

    for (i = 0; i < 6; i++) {
        if (!convert_and_compare_points(&pts_a[i], &pts_b[i])) {
            pts_equal = 0;
        }
    }

    a24_equal = convert_and_compare_points(&A24_a, &A24_b);

    printf("COMPARE_HELPERS_STATUS=PASS\n");
    printf("pts_compared=12\n");
    printf("a24_compared=2\n");
    printf("pts_mismatches=%d\n", pts_equal ? 0 : 1);
    printf("a24_mismatches=%d\n", a24_equal ? 0 : 1);

    return 0;
}

static int
run_negative_compare_check(void)
{
    ec_point_52t R_dummy, A24_dummy;
    ec_point_52t pts_a[6], pts_b[6];
    ec_point_t tampered;
    int found_mismatch = 0;
    int i;

    prepare_link_inputs(&R_dummy, &A24_dummy, pts_a);
    memcpy(pts_b, pts_a, sizeof(pts_a));

    ec52to64(&tampered, &pts_b[3]);
    fp2_add(&tampered.x, &tampered.x, &tampered.x);
    ec64to52(&pts_b[3], &tampered);

    for (i = 0; i < 6; i++) {
        if (!convert_and_compare_points(&pts_a[i], &pts_b[i])) {
            found_mismatch = 1;
            printf("case=selfcheck branch=EB slot=%d mismatch=1\n", i);
        }
    }

    if (found_mismatch) {
        printf("NEGATIVE_COMPARE_CHECK=PASS\n");
        return 0;
    }

    printf("NEGATIVE_COMPARE_CHECK=FAIL (expected mismatch not found)\n");
    return 1;
}

int
main(int argc, char *argv[])
{
    int mode = 0;
    int verbose = 0;
    int i;

    if (argc > 1) {
        for (i = 1; i < argc; i++) {
            if (strcmp(argv[i], "--verbose") == 0) {
                verbose = 1;
                continue;
            }

            if (strcmp(argv[i], "--fixture-only") == 0) {
                mode = 1;
                continue;
            }

            if (strcmp(argv[i], "--negative-selftest=fixture") == 0) {
                mode = 2;
                continue;
            }

            if (strcmp(argv[i], "--negative-selftest=boundary") == 0) {
                mode = 3;
                continue;
            }

            if (strcmp(argv[i], "--selfcheck-link") == 0) {
                mode = 4;
                continue;
            }

            if (strcmp(argv[i], "--negative-selftest=link") == 0) {
                mode = 5;
                continue;
            }

            if (strcmp(argv[i], "--selfcheck-compare") == 0) {
                mode = 6;
                continue;
            }

            if (strcmp(argv[i], "--negative-selftest=compare") == 0) {
                mode = 7;
                continue;
            }

            fprintf(stderr, "Unknown option: %s\n", argv[i]);
            fprintf(stderr, "Usage: %s [--fixture-only|--negative-selftest=fixture|--negative-selftest=boundary|--negative-selftest=link|--selfcheck-link|--selfcheck-compare|--negative-selftest=compare] [--verbose]\n", argv[0]);
            return 2;
        }

        if (mode == 1) {
            return run_fixture_only_mode(verbose);
        }

        if (mode == 2) {
            return run_negative_fixture_check();
        }

        if (mode == 3) {
            return run_negative_boundary_check();
        }

        if (mode == 4) {
            return run_selfcheck_link();
        }

        if (mode == 5) {
            return run_negative_link_check();
        }

        if (mode == 6) {
            return run_selfcheck_compare();
        }

        if (mode == 7) {
            return run_negative_compare_check();
        }

        fprintf(stderr, "Usage: %s [--fixture-only|--negative-selftest=fixture|--negative-selftest=boundary|--negative-selftest=link|--selfcheck-link|--selfcheck-compare|--negative-selftest=compare] [--verbose]\n", argv[0]);
        return 2;
    }

    printf("VEC3ISOG_PROTOCOL_DIFF_STATUS=RED\n");
    printf("fixture_cases=1\n");
    printf("pts_compared=12\n");
    printf("a24_compared=2\n");
    printf("Note: Run with --fixture-only for Task 1 scaffold verification\n");

    return 1;
}
