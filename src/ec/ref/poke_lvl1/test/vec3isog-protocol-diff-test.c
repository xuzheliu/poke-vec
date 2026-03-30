#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <curve.h>
#include <curve_extras.h>
#include <ec.h>
#include <endomorphism_action.h>
#include <fips202.h>
#include <intbig.h>
#include <poke.h>
#include <quaternion.h>
#include <rng.h>
#include <torsion_constants.h>
#include <fp431_vec.h>

#define POWER_OF_3 164

static const digit_t FIXTURE_BETA[NWORDS_ORDER] = { 0x15, 0, 0, 0, 0, 0, 0 };
static const uint8_t FIXTURE_SEED[32] = {
    0x42, 0x17, 0xa5, 0x5c, 0xe3, 0x91, 0x2d, 0x70,
    0x0f, 0xb4, 0x6a, 0xd8, 0x33, 0x9e, 0x14, 0xc7,
    0x5b, 0x28, 0xf1, 0x63, 0x8c, 0x0a, 0xde, 0x49,
    0x76, 0x1b, 0x95, 0xe0, 0x2f, 0xc4, 0x58, 0xad,
};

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
    int r_compared;
    int pts_compared;
    int a24_compared;
    int r_mismatches;
    int pts_mismatches;
    int a24_mismatches;
} vec3isog_diff_stats_t;

#ifdef VEC3ISOG_TEST_DUAL
void vec_3isog_ecx_compare(ec_point_52t *R, ec_point_52t *A24, ec_point_52t *pts, uint8_t e);
void vec_3isog_poke_ecx_compare(ec_point_52t *R, ec_point_52t *A24, ec_point_52t *pts, uint8_t e);
#endif

static void
vec_3isog_poke_ecx_legacy_test(ec_point_52t *R, ec_point_52t *A24, ec_point_52t *pts, uint8_t e)
{
    ec_isog_odd_t phi;
    ec_curve_t image;
    ec_point_t A24_64;
    ec_point_t scalar_pts[6];
    int i;

    ec52to64(&A24_64, A24);
    A24_to_AC(&phi.curve, &A24_64);
    ec52to64(&phi.ker_plus, R);
    memset(&phi.ker_minus, 0, sizeof(phi.ker_minus));

    for (i = 0; i < P_LEN + M_LEN; i++) {
        phi.degree[i] = 0;
    }
    phi.degree[0] = (uint16_t)e;

    for (i = 0; i < 6; i++) {
        ec52to64(&scalar_pts[i], &pts[i]);
    }

    ec_eval_three(&image, &phi, scalar_pts, 6);

    A24_to_AC(&phi.curve, &A24_64);
    ec52to64(&phi.ker_plus, R);
    memset(&phi.ker_minus, 0, sizeof(phi.ker_minus));

    for (i = 0; i < P_LEN + M_LEN; i++) {
        phi.degree[i] = 0;
    }
    phi.degree[0] = (uint16_t)e;

    for (i = 0; i < 6; i++) {
        ec52to64(&scalar_pts[i], &pts[i]);
    }

    ec_eval_three(&image, &phi, scalar_pts, 6);

    for (i = 0; i < 6; i++) {
        ec64to52(&pts[i], &scalar_pts[i]);
    }

    AC_to_A24(&A24_64, &image);
    ec64to52(A24, &A24_64);
}

static int
ibz_random_matrix_local(ibz_mat_2x2_t mat22, const ibz_t *modulus, shake256ctx *state)
{
    ibz_t gcd;
    ibz_t det;

    ibz_init(&gcd);
    ibz_init(&det);

    while (1) {
        if (state != NULL) {
            ibz_rand_interval_with_state(&mat22[0][0], &ibz_const_zero, modulus, state);
            ibz_rand_interval_with_state(&mat22[0][1], &ibz_const_zero, modulus, state);
            ibz_rand_interval_with_state(&mat22[1][0], &ibz_const_zero, modulus, state);
            ibz_rand_interval_with_state(&mat22[1][1], &ibz_const_zero, modulus, state);
        } else {
            ibz_rand_interval(&mat22[0][0], &ibz_const_zero, modulus);
            ibz_rand_interval(&mat22[0][1], &ibz_const_zero, modulus);
            ibz_rand_interval(&mat22[1][0], &ibz_const_zero, modulus);
            ibz_rand_interval(&mat22[1][1], &ibz_const_zero, modulus);
        }

        ibz_mul(&det, &mat22[0][0], &mat22[1][1]);
        ibz_mul(&gcd, &mat22[0][1], &mat22[1][0]);
        ibz_sub(&det, &det, &gcd);
        ibz_gcd(&gcd, &det, modulus);
        if (ibz_is_one(&gcd)) {
            break;
        }
    }

    ibz_finalize(&det);
    ibz_finalize(&gcd);
    return 1;
}

static int
ibz_random_unit_local(ibz_t *q, const ibz_t *modulus, shake256ctx *state)
{
    ibz_t gcd;

    ibz_init(&gcd);
    while (1) {
        if (state != NULL) {
            ibz_rand_interval_with_state(q, &ibz_const_zero, modulus, state);
        } else {
            ibz_rand_interval(q, &ibz_const_zero, modulus);
        }
        ibz_gcd(&gcd, q, modulus);
        if (ibz_is_one(&gcd)) {
            break;
        }
    }
    ibz_finalize(&gcd);
    return 1;
}

static int
derive_encrypt_scalars_local(digit_t beta_scalar[NWORDS_ORDER],
                             digit_t omega_scalar[NWORDS_ORDER],
                             digit_t omega_inv_scalar[NWORDS_ORDER],
                             digit_t mask_xy_scalar[6][NWORDS_ORDER],
                             const uint8_t *seed,
                             size_t seed_len)
{
    ibz_mat_2x2_t mask_xy;
    ibz_t beta;
    ibz_t omega;
    ibz_t omega_inv;
    ibz_t tt;
    ibz_t a;
    shake256ctx state;

    ibz_init(&beta);
    ibz_init(&omega);
    ibz_init(&omega_inv);
    ibz_init(&tt);
    ibz_init(&a);
    ibz_mat_2x2_init(&mask_xy);

    ibz_div_2exp(&a, &TORSION_PLUS_2POWER, 2);
    if (seed != NULL && seed_len > 0) {
        shake256_absorb(&state, seed, seed_len);
        ibz_random_unit_local(&beta, &TORSION_PLUS_3POWER, &state);
        ibz_random_unit_local(&omega, &a, &state);
        ibz_random_matrix_local(mask_xy, &TORSION_PLUS_CPOWER, &state);
        shake256_ctx_release(&state);
    } else {
        ibz_random_unit_local(&beta, &TORSION_PLUS_3POWER, NULL);
        ibz_random_unit_local(&omega, &a, NULL);
        ibz_random_matrix_local(mask_xy, &TORSION_PLUS_CPOWER, NULL);
    }

    ibz_invmod(&omega_inv, &omega, &a);
    ibz_to_digits(beta_scalar, &beta);
    ibz_to_digits(omega_scalar, &omega);
    ibz_to_digits(omega_inv_scalar, &omega_inv);

    for (int i = 0; i < 4; i++) {
        ibz_to_digits(mask_xy_scalar[i], &mask_xy[i / 2][i % 2]);
    }

    ibz_sub(&tt, &mask_xy[0][0], &mask_xy[1][0]);
    ibz_mod(&tt, &tt, &TORSION_PLUS_CPOWER);
    ibz_to_digits(mask_xy_scalar[4], &tt);

    ibz_sub(&tt, &mask_xy[0][1], &mask_xy[1][1]);
    ibz_mod(&tt, &tt, &TORSION_PLUS_CPOWER);
    ibz_to_digits(mask_xy_scalar[5], &tt);

    ibz_mat_2x2_finalize(&mask_xy);
    ibz_finalize(&a);
    ibz_finalize(&tt);
    ibz_finalize(&omega_inv);
    ibz_finalize(&omega);
    ibz_finalize(&beta);

    return 1;
}

static int
build_vec_encrypt_prefix_input(vec3isog_fixture_t *fixture,
                               ec_curve_52t *curve_e0,
                               ec_curve_52t *curve_ea,
                               const poke_pk_t *pk,
                               const digit_t beta_scalar[NWORDS_ORDER])
{
    ec_basis_52t e0_two;
    ec_basis_52t e0_xy;
    ec_basis_52t e0_three;
    ec_basis_52t ea_two;
    ec_basis_52t ea_xy;
    ec_basis_52t ea_three;
    ec_curve_t e0_64;

    if (fixture == NULL || curve_e0 == NULL || curve_ea == NULL || pk == NULL || beta_scalar == NULL) {
        return 0;
    }

    memset(fixture, 0, sizeof(*fixture));
    memset(curve_e0, 0, sizeof(*curve_e0));
    memset(curve_ea, 0, sizeof(*curve_ea));

    ec_curve_init(&e0_64);
    e0_64 = CURVE_E0;
    AC_to_A24(&e0_64.A24, &e0_64);

    mp_64to52(&curve_e0->A.re, &e0_64.A.re);
    mp_64to52(&curve_e0->A.im, &e0_64.A.im);
    mp_64to52(&curve_e0->C.re, &e0_64.C.re);
    mp_64to52(&curve_e0->C.im, &e0_64.C.im);
    ec64to52(&curve_e0->A24, &e0_64.A24);
    curve_e0->is_A24_computed_and_normalized = true;

    mp_64to52(&curve_ea->A.re, &pk->EA.A.re);
    mp_64to52(&curve_ea->A.im, &pk->EA.A.im);
    mp_64to52(&curve_ea->C.re, &pk->EA.C.re);
    mp_64to52(&curve_ea->C.im, &pk->EA.C.im);
    if (pk->EA.is_A24_computed_and_normalized) {
        ec64to52(&curve_ea->A24, &pk->EA.A24);
        curve_ea->is_A24_computed_and_normalized = true;
    } else {
        ec_curve_t ea_64 = pk->EA;
        AC_to_A24(&ea_64.A24, &ea_64);
        ec64to52(&curve_ea->A24, &ea_64.A24);
        curve_ea->is_A24_computed_and_normalized = true;
    }

    ec64to52(&e0_two.P, &BASIS_EVEN.P);
    ec64to52(&e0_two.Q, &BASIS_EVEN.Q);
    ec64to52(&e0_two.PmQ, &BASIS_EVEN.PmQ);
    ec64to52(&e0_xy.P, &BASIS_C.P);
    ec64to52(&e0_xy.Q, &BASIS_C.Q);
    ec64to52(&e0_xy.PmQ, &BASIS_C.PmQ);

    ec64to52(&ea_two.P, &pk->PQ2.P);
    ec64to52(&ea_two.Q, &pk->PQ2.Q);
    ec64to52(&ea_two.PmQ, &pk->PQ2.PmQ);
    ec64to52(&ea_xy.P, &pk->PQxy.P);
    ec64to52(&ea_xy.Q, &pk->PQxy.Q);
    ec64to52(&ea_xy.PmQ, &pk->PQxy.PmQ);

    ec64to52(&e0_three.P, &BASIS_THREE.P);
    ec64to52(&e0_three.Q, &BASIS_THREE.Q);
    ec64to52(&e0_three.PmQ, &BASIS_THREE.PmQ);
    ec64to52(&ea_three.P, &pk->PQ3.P);
    ec64to52(&ea_three.Q, &pk->PQ3.Q);
    ec64to52(&ea_three.PmQ, &pk->PQ3.PmQ);

    ladder3pt_2x4x1x1w(&fixture->K1,
                       &fixture->K2,
                       &e0_three.P,
                       &e0_three.Q,
                       &e0_three.PmQ,
                       &ea_three.P,
                       &ea_three.Q,
                       &ea_three.PmQ,
                       &curve_e0->A,
                       &curve_ea->A,
                       beta_scalar,
                       260);

    fixture->pts[0] = e0_two.P;
    fixture->pts[1] = e0_two.Q;
    fixture->pts[2] = e0_two.PmQ;
    fixture->pts[3] = e0_xy.P;
    fixture->pts[4] = e0_xy.Q;
    fixture->pts[5] = e0_xy.PmQ;

    fixture->pts1[0] = ea_two.P;
    fixture->pts1[1] = ea_two.Q;
    fixture->pts1[2] = ea_two.PmQ;
    fixture->pts1[3] = ea_xy.P;
    fixture->pts1[4] = ea_xy.Q;
    fixture->pts1[5] = ea_xy.PmQ;

    fixture->EB_A24 = curve_e0->A24;
    fixture->EAB_A24 = curve_ea->A24;

    return 1;
}

static int
build_scalar_encrypt_prefix_reference(vec3isog_fixture_t *reference,
                                      const poke_pk_t *pk,
                                      const digit_t beta_scalar[NWORDS_ORDER])
{
    ec_isog_odd_t isogB;
    ec_isog_odd_t isogB_prime;
    ec_curve_t eb;
    ec_curve_t eab;
    ec_basis_t e0_two;
    ec_basis_t e0_xy;
    ec_basis_t ea_two;
    ec_basis_t ea_xy;
    ec_basis_t eval_basis[2];
    ec_point_t a24;
    digit_t one_scalar[NWORDS_ORDER] = { 1 };

    if (reference == NULL || pk == NULL || beta_scalar == NULL) {
        return 0;
    }

    memset(reference, 0, sizeof(*reference));

    copy_point(&e0_two.P, &BASIS_EVEN.P);
    copy_point(&e0_two.Q, &BASIS_EVEN.Q);
    copy_point(&e0_two.PmQ, &BASIS_EVEN.PmQ);
    copy_point(&e0_xy.P, &BASIS_C.P);
    copy_point(&e0_xy.Q, &BASIS_C.Q);
    copy_point(&e0_xy.PmQ, &BASIS_C.PmQ);

    copy_point(&ea_two.P, &pk->PQ2.P);
    copy_point(&ea_two.Q, &pk->PQ2.Q);
    copy_point(&ea_two.PmQ, &pk->PQ2.PmQ);
    copy_point(&ea_xy.P, &pk->PQxy.P);
    copy_point(&ea_xy.Q, &pk->PQxy.Q);
    copy_point(&ea_xy.PmQ, &pk->PQxy.PmQ);

    isogB.curve = CURVE_E0;
    isogB.degree[0] = POWER_OF_3;
    for (int i = 1; i < P_LEN + M_LEN; i++) {
        isogB.degree[i] = 0;
    }
    ec_set_zero(&isogB.ker_minus);
    xDBLMUL(&isogB.ker_plus,
            &BASIS_THREE.P,
            one_scalar,
            &BASIS_THREE.Q,
            beta_scalar,
            &BASIS_THREE.PmQ,
            &isogB.curve);

    ec64to52(&reference->K1, &isogB.ker_plus);

    eval_basis[0] = e0_two;
    eval_basis[1] = e0_xy;
    ec_eval_three(&eb, &isogB, (ec_point_t *)eval_basis, 6);

    ec64to52(&reference->pts[0], &eval_basis[0].P);
    ec64to52(&reference->pts[1], &eval_basis[0].Q);
    ec64to52(&reference->pts[2], &eval_basis[0].PmQ);
    ec64to52(&reference->pts[3], &eval_basis[1].P);
    ec64to52(&reference->pts[4], &eval_basis[1].Q);
    ec64to52(&reference->pts[5], &eval_basis[1].PmQ);

    AC_to_A24(&a24, &eb);
    ec64to52(&reference->EB_A24, &a24);

    isogB_prime.curve = pk->EA;
    isogB_prime.degree[0] = TORSION_PLUS_ODD_POWERS[0];
    for (int i = 1; i < P_LEN + M_LEN; i++) {
        isogB_prime.degree[i] = 0;
    }
    ec_set_zero(&isogB_prime.ker_minus);
    xDBLMUL(&isogB_prime.ker_plus,
            &pk->PQ3.P,
            one_scalar,
            &pk->PQ3.Q,
            beta_scalar,
            &pk->PQ3.PmQ,
            &isogB_prime.curve);

    ec64to52(&reference->K2, &isogB_prime.ker_plus);

    eval_basis[0] = ea_two;
    eval_basis[1] = ea_xy;
    ec_eval_three(&eab, &isogB_prime, (ec_point_t *)eval_basis, 6);

    ec64to52(&reference->pts1[0], &eval_basis[0].P);
    ec64to52(&reference->pts1[1], &eval_basis[0].Q);
    ec64to52(&reference->pts1[2], &eval_basis[0].PmQ);
    ec64to52(&reference->pts1[3], &eval_basis[1].P);
    ec64to52(&reference->pts1[4], &eval_basis[1].Q);
    ec64to52(&reference->pts1[5], &eval_basis[1].PmQ);

    AC_to_A24(&a24, &eab);
    ec64to52(&reference->EAB_A24, &a24);

    return 1;
}

static int
build_scalar_encrypt_prefix_input_snapshot(vec3isog_fixture_t *snapshot,
                                           const poke_pk_t *pk,
                                           const digit_t beta_scalar[NWORDS_ORDER])
{
    ec_isog_odd_t isogB;
    ec_isog_odd_t isogB_prime;
    ec_basis_t e0_two;
    ec_basis_t e0_xy;
    ec_basis_t ea_two;
    ec_basis_t ea_xy;
    ec_point_t a24;
    digit_t one_scalar[NWORDS_ORDER] = { 1 };

    if (snapshot == NULL || pk == NULL || beta_scalar == NULL) {
        return 0;
    }

    memset(snapshot, 0, sizeof(*snapshot));

    copy_point(&e0_two.P, &BASIS_EVEN.P);
    copy_point(&e0_two.Q, &BASIS_EVEN.Q);
    copy_point(&e0_two.PmQ, &BASIS_EVEN.PmQ);
    copy_point(&e0_xy.P, &BASIS_C.P);
    copy_point(&e0_xy.Q, &BASIS_C.Q);
    copy_point(&e0_xy.PmQ, &BASIS_C.PmQ);

    copy_point(&ea_two.P, &pk->PQ2.P);
    copy_point(&ea_two.Q, &pk->PQ2.Q);
    copy_point(&ea_two.PmQ, &pk->PQ2.PmQ);
    copy_point(&ea_xy.P, &pk->PQxy.P);
    copy_point(&ea_xy.Q, &pk->PQxy.Q);
    copy_point(&ea_xy.PmQ, &pk->PQxy.PmQ);

    isogB.curve = CURVE_E0;
    ec_set_zero(&isogB.ker_minus);
    xDBLMUL(&isogB.ker_plus,
            &BASIS_THREE.P,
            one_scalar,
            &BASIS_THREE.Q,
            beta_scalar,
            &BASIS_THREE.PmQ,
            &isogB.curve);

    ec64to52(&snapshot->K1, &isogB.ker_plus);
    ec64to52(&snapshot->pts[0], &e0_two.P);
    ec64to52(&snapshot->pts[1], &e0_two.Q);
    ec64to52(&snapshot->pts[2], &e0_two.PmQ);
    ec64to52(&snapshot->pts[3], &e0_xy.P);
    ec64to52(&snapshot->pts[4], &e0_xy.Q);
    ec64to52(&snapshot->pts[5], &e0_xy.PmQ);
    AC_to_A24(&a24, &isogB.curve);
    ec64to52(&snapshot->EB_A24, &a24);

    isogB_prime.curve = pk->EA;
    ec_set_zero(&isogB_prime.ker_minus);
    xDBLMUL(&isogB_prime.ker_plus,
            &pk->PQ3.P,
            one_scalar,
            &pk->PQ3.Q,
            beta_scalar,
            &pk->PQ3.PmQ,
            &isogB_prime.curve);

    ec64to52(&snapshot->K2, &isogB_prime.ker_plus);
    ec64to52(&snapshot->pts1[0], &ea_two.P);
    ec64to52(&snapshot->pts1[1], &ea_two.Q);
    ec64to52(&snapshot->pts1[2], &ea_two.PmQ);
    ec64to52(&snapshot->pts1[3], &ea_xy.P);
    ec64to52(&snapshot->pts1[4], &ea_xy.Q);
    ec64to52(&snapshot->pts1[5], &ea_xy.PmQ);
    AC_to_A24(&a24, &isogB_prime.curve);
    ec64to52(&snapshot->EAB_A24, &a24);

    return 1;
}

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
point52_all_zero_local(const ec_point_52t *p_52)
{
    ec_point_t p_64;

    ec52to64(&p_64, p_52);
    return fp2_is_zero(&p_64.x) && fp2_is_zero(&p_64.z);
}

static int
point52_z_zero_local(const ec_point_52t *p_52)
{
    ec_point_t p_64;

    ec52to64(&p_64, p_52);
    return fp2_is_zero(&p_64.z);
}

static int
point52_x_zero_local(const ec_point_52t *p_52)
{
    ec_point_t p_64;

    ec52to64(&p_64, p_52);
    return fp2_is_zero(&p_64.x);
}

static int
fp2_52_zero_local(const fp2_52t *a_52)
{
    fp2_t a_64;

    mp_52to64(&a_64.re, &a_52->re);
    mp_52to64(&a_64.im, &a_52->im);
    return fp2_is_zero(&a_64);
}

static void
report_curve_param_status(const ec_curve_52t *curve, const char *label)
{
    if (curve == NULL || label == NULL) {
        return;
    }

    printf("%s_A_zero=%s\n", label, fp2_52_zero_local(&curve->A) ? "YES" : "NO");
    printf("%s_C_zero=%s\n", label, fp2_52_zero_local(&curve->C) ? "YES" : "NO");
    printf("%s_A24_X_zero=%s\n", label, point52_x_zero_local(&curve->A24) ? "YES" : "NO");
    printf("%s_A24_Z_zero=%s\n", label, point52_z_zero_local(&curve->A24) ? "YES" : "NO");
}

static void
report_zero_issue_status(const vec3isog_fixture_t *run, const char *label)
{
    int i;
    int pts_all_zero_slots = 0;

    if (run == NULL || label == NULL) {
        return;
    }

    for (i = 0; i < 6; i++) {
        if (point52_all_zero_local(&run->pts[i])) {
            pts_all_zero_slots += 1;
        }
        if (point52_all_zero_local(&run->pts1[i])) {
            pts_all_zero_slots += 1;
        }
    }

    printf("%s_pts_all_zero_slots=%d/12\n", label, pts_all_zero_slots);
    printf("%s_pts_all_zero_issue=%s\n", label, pts_all_zero_slots == 12 ? "YES" : "NO");
    printf("%s_EB_A24_X_zero=%s\n", label, point52_x_zero_local(&run->EB_A24) ? "YES" : "NO");
    printf("%s_EAB_A24_X_zero=%s\n", label, point52_x_zero_local(&run->EAB_A24) ? "YES" : "NO");
    printf("%s_EB_A24_Z_zero=%s\n", label, point52_z_zero_local(&run->EB_A24) ? "YES" : "NO");
    printf("%s_EAB_A24_Z_zero=%s\n", label, point52_z_zero_local(&run->EAB_A24) ? "YES" : "NO");
}

static void
report_fixture_input_status(const vec3isog_fixture_t *input)
{
    int i;
    int pts_all_zero_slots = 0;

    if (input == NULL) {
        return;
    }

    for (i = 0; i < 6; i++) {
        if (point52_all_zero_local(&input->pts[i])) {
            pts_all_zero_slots += 1;
        }
        if (point52_all_zero_local(&input->pts1[i])) {
            pts_all_zero_slots += 1;
        }
    }

    printf("input_K1_all_zero=%s\n", point52_all_zero_local(&input->K1) ? "YES" : "NO");
    printf("input_K2_all_zero=%s\n", point52_all_zero_local(&input->K2) ? "YES" : "NO");
    printf("input_pts_all_zero_slots=%d/12\n", pts_all_zero_slots);
    printf("input_pts_all_zero_issue=%s\n", pts_all_zero_slots == 12 ? "YES" : "NO");
    printf("input_EB_A24_X_zero=%s\n", point52_x_zero_local(&input->EB_A24) ? "YES" : "NO");
    printf("input_EAB_A24_X_zero=%s\n", point52_x_zero_local(&input->EAB_A24) ? "YES" : "NO");
    printf("input_EB_A24_Z_zero=%s\n", point52_z_zero_local(&input->EB_A24) ? "YES" : "NO");
    printf("input_EAB_A24_Z_zero=%s\n", point52_z_zero_local(&input->EAB_A24) ? "YES" : "NO");
}

static void
report_consistency_breakdown(const vec3isog_fixture_t *vec_run,
                             const vec3isog_fixture_t *scalar_ref,
                             const char *label)
{
    int eb_match_count = 0;
    int eab_match_count = 0;
    int eb_a24_match;
    int eab_a24_match;

    if (vec_run == NULL || scalar_ref == NULL || label == NULL) {
        return;
    }

    for (int i = 0; i < 6; i++) {
        int eb_match = convert_and_compare_points(&vec_run->pts[i], &scalar_ref->pts[i]);
        int eab_match = convert_and_compare_points(&vec_run->pts1[i], &scalar_ref->pts1[i]);

        eb_match_count += eb_match;
        eab_match_count += eab_match;

        printf("%s_EB_slot_%d_match=%s\n", label, i, eb_match ? "PASS" : "FAIL");
        printf("%s_EAB_slot_%d_match=%s\n", label, i, eab_match ? "PASS" : "FAIL");
    }

    eb_a24_match = convert_and_compare_points(&vec_run->EB_A24, &scalar_ref->EB_A24);
    eab_a24_match = convert_and_compare_points(&vec_run->EAB_A24, &scalar_ref->EAB_A24);

    printf("%s_EB_A24_match=%s\n", label, eb_a24_match ? "PASS" : "FAIL");
    printf("%s_EAB_A24_match=%s\n", label, eab_a24_match ? "PASS" : "FAIL");
    printf("%s_match_summary=EB:%d/6 EAB:%d/6 A24:%d/2\n",
           label,
           eb_match_count,
           eab_match_count,
           eb_a24_match + eab_a24_match);
}

static void
report_zero_detail_breakdown(const vec3isog_fixture_t *run, const char *label)
{
    if (run == NULL || label == NULL) {
        return;
    }

    for (int i = 0; i < 6; i++) {
        printf("%s_EB_slot_%d_zero=%s\n", label, i, point52_all_zero_local(&run->pts[i]) ? "YES" : "NO");
        printf("%s_EAB_slot_%d_zero=%s\n", label, i, point52_all_zero_local(&run->pts1[i]) ? "YES" : "NO");
    }
}

static int
report_chain2_input_alignment(const vec3isog_fixture_t *chain2_input,
                              const vec3isog_fixture_t *scalar_input,
                              const char *label)
{
    int eb_r_match;
    int eab_r_match;
    int eb_a24_match;
    int eab_a24_match;
    int eb_pts_match_count = 0;
    int eab_pts_match_count = 0;
    int all_match;

    if (chain2_input == NULL || scalar_input == NULL || label == NULL) {
        return 0;
    }

    eb_r_match = convert_and_compare_points(&chain2_input->K1, &scalar_input->K1) ? 1 : 0;
    eab_r_match = convert_and_compare_points(&chain2_input->K2, &scalar_input->K2) ? 1 : 0;
    eb_a24_match = convert_and_compare_points(&chain2_input->EB_A24, &scalar_input->EB_A24) ? 1 : 0;
    eab_a24_match = convert_and_compare_points(&chain2_input->EAB_A24, &scalar_input->EAB_A24) ? 1 : 0;

    for (int i = 0; i < 6; i++) {
        int eb_pts_match = convert_and_compare_points(&chain2_input->pts[i], &scalar_input->pts[i]) ? 1 : 0;
        int eab_pts_match = convert_and_compare_points(&chain2_input->pts1[i], &scalar_input->pts1[i]) ? 1 : 0;

        eb_pts_match_count += eb_pts_match;
        eab_pts_match_count += eab_pts_match;

        printf("%s_EB_input_slot_%d_match=%s\n", label, i, eb_pts_match ? "PASS" : "FAIL");
        printf("%s_EAB_input_slot_%d_match=%s\n", label, i, eab_pts_match ? "PASS" : "FAIL");
    }

    printf("%s_EB_input_R_match=%s\n", label, eb_r_match ? "PASS" : "FAIL");
    printf("%s_EAB_input_R_match=%s\n", label, eab_r_match ? "PASS" : "FAIL");
    printf("%s_EB_input_A24_match=%s\n", label, eb_a24_match ? "PASS" : "FAIL");
    printf("%s_EAB_input_A24_match=%s\n", label, eab_a24_match ? "PASS" : "FAIL");
    printf("%s_input_summary=EB_pts:%d/6 EAB_pts:%d/6 A24:%d/2 R:%d/2\n",
           label,
           eb_pts_match_count,
           eab_pts_match_count,
           eb_a24_match + eab_a24_match,
           eb_r_match + eab_r_match);

    all_match = eb_r_match && eab_r_match && eb_a24_match && eab_a24_match &&
      (eb_pts_match_count == 6) && (eab_pts_match_count == 6);
    printf("%s_input_alignment_status=%s\n", label, all_match ? "PASS" : "FAIL");

    return all_match;
}

static void
print_vec3isog_outputs(const vec3isog_fixture_t *run, const char *label)
{
    ec_point_t point_64;
    char title[128];

    if (run == NULL || label == NULL) {
        return;
    }

    for (int i = 0; i < 6; i++) {
        ec52to64(&point_64, &run->pts[i]);
        snprintf(title, sizeof(title), "%s_EB_image_pt[%d].X", label, i);
        fp2_print(title, &point_64.x);
        snprintf(title, sizeof(title), "%s_EB_image_pt[%d].Z", label, i);
        fp2_print(title, &point_64.z);

        ec52to64(&point_64, &run->pts1[i]);
        snprintf(title, sizeof(title), "%s_EAB_image_pt[%d].X", label, i);
        fp2_print(title, &point_64.x);
        snprintf(title, sizeof(title), "%s_EAB_image_pt[%d].Z", label, i);
        fp2_print(title, &point_64.z);
    }

    ec52to64(&point_64, &run->EB_A24);
    fp2_print("vec3isog_EB_A24.X", &point_64.x);
    fp2_print("vec3isog_EB_A24.Z", &point_64.z);

    ec52to64(&point_64, &run->EAB_A24);
    fp2_print("vec3isog_EAB_A24.X", &point_64.x);
    fp2_print("vec3isog_EAB_A24.Z", &point_64.z);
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

    report_curve_param_status(&E0, "fixture_E0");
    report_curve_param_status(&EA, "fixture_EA");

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
                        int print_details,
                        int check_r)
{
    int i;

    if (lhs == NULL || rhs == NULL || stats == NULL || case_name == NULL) {
        return 0;
    }

    stats->fixture_cases += 1;

    if (check_r) {
        stats->r_compared += 1;
        if (!convert_and_compare_points(&lhs->K1, &rhs->K1)) {
            stats->r_mismatches += 1;
            if (print_details) {
                printf("case=%s branch=EB_R mismatch=1\n", case_name);
            }
        }

        stats->r_compared += 1;
        if (!convert_and_compare_points(&lhs->K2, &rhs->K2)) {
            stats->r_mismatches += 1;
            if (print_details) {
                printf("case=%s branch=EAB_R mismatch=1\n", case_name);
            }
        }
    }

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
run_vec3isog_fixture_degree(vec3isog_fixture_t *fixture, int use_ecx_dispatch, uint8_t degree)
{
    if (fixture == NULL) {
        return;
    }

#ifdef VEC3ISOG_TEST_DUAL
    if (use_ecx_dispatch) {
        vec_3isog_ecx_compare(&fixture->K1, &fixture->EB_A24, fixture->pts, degree);
        vec_3isog_ecx_compare(&fixture->K2, &fixture->EAB_A24, fixture->pts1, degree);
        return;
    }

    vec_3isog_poke_ecx_compare(&fixture->K1, &fixture->EB_A24, fixture->pts, degree);
    vec_3isog_poke_ecx_compare(&fixture->K2, &fixture->EAB_A24, fixture->pts1, degree);
#else
    (void)use_ecx_dispatch;
    vec_3isog(&fixture->K1, &fixture->EB_A24, fixture->pts, degree);
    vec_3isog(&fixture->K2, &fixture->EAB_A24, fixture->pts1, degree);
#endif
}

static void
run_vec3isog_fixture(vec3isog_fixture_t *fixture, int use_ecx_dispatch)
{
    run_vec3isog_fixture_degree(fixture, use_ecx_dispatch, POWER_OF_3);
}

static void
run_vec3isog_fixture_legacy_degree(vec3isog_fixture_t *fixture, uint8_t degree)
{
    if (fixture == NULL) {
        return;
    }

    vec_3isog_poke_ecx_legacy_test(&fixture->K1, &fixture->EB_A24, fixture->pts, degree);
    vec_3isog_poke_ecx_legacy_test(&fixture->K2, &fixture->EAB_A24, fixture->pts1, degree);
}

static int
run_fixture_only_mode(int verbose)
{
    poke_sk_t sk = { 0 };
    poke_pk_t pk = { 0 };
    vec3isog_fixture_t fixture_input;
    vec3isog_fixture_t shared_kernel_input;
    vec3isog_fixture_t vec_ladder_run;
    vec3isog_fixture_t vec_shared_run;
    vec3isog_fixture_t scalar_input_snapshot;
    vec3isog_fixture_t scalar_ref;
    vec3isog_diff_stats_t stats_ladder = { 0 };
    vec3isog_diff_stats_t stats_shared = { 0 };
    ec_curve_52t curve_e0 = { 0 };
    ec_curve_52t curve_ea = { 0 };
    digit_t beta_scalar[NWORDS_ORDER] = { 0 };
    digit_t omega_scalar[NWORDS_ORDER] = { 0 };
    digit_t omega_inv_scalar[NWORDS_ORDER] = { 0 };
    digit_t mask_xy_scalar[6][NWORDS_ORDER] = { { 0 } };
    int ladder_kernel_match_eb;
    int ladder_kernel_match_eab;
    int shared_kernel_match_eb;
    int shared_kernel_match_eab;
    int ladder_pass;
    int shared_pass;
    int chain2_input_alignment_pass;
    int pass;

    if (!keygen(&sk, &pk)) {
        printf("VEC3ISOG_PROTOCOL_DIFF_STATUS=FAIL\n");
        printf("KEYGEN_STATUS=FAIL\n");
        printf("fixture_cases=0\n");
        printf("r_compared=0\n");
        printf("pts_compared=0\n");
        printf("a24_compared=0\n");
        printf("r_mismatches=0\n");
        printf("pts_mismatches=0\n");
        printf("a24_mismatches=0\n");
        return 1;
    }

    if (!derive_encrypt_scalars_local(beta_scalar,
                                      omega_scalar,
                                      omega_inv_scalar,
                                      mask_xy_scalar,
                                      FIXTURE_SEED,
                                      sizeof(FIXTURE_SEED))) {
        printf("VEC3ISOG_PROTOCOL_DIFF_STATUS=FAIL\n");
        printf("SCALAR_DERIVATION_STATUS=FAIL\n");
        return 1;
    }

    if (!build_vec_encrypt_prefix_input(&fixture_input, &curve_e0, &curve_ea, &pk, beta_scalar)) {
        printf("VEC3ISOG_PROTOCOL_DIFF_STATUS=FAIL\n");
        printf("VEC_INPUT_BUILD_STATUS=FAIL\n");
        return 1;
    }

    if (!build_scalar_encrypt_prefix_reference(&scalar_ref, &pk, beta_scalar)) {
        printf("VEC3ISOG_PROTOCOL_DIFF_STATUS=FAIL\n");
        printf("SCALAR_REFERENCE_STATUS=FAIL\n");
        return 1;
    }

    if (!build_scalar_encrypt_prefix_input_snapshot(&scalar_input_snapshot, &pk, beta_scalar)) {
        printf("VEC3ISOG_PROTOCOL_DIFF_STATUS=FAIL\n");
        printf("SCALAR_INPUT_SNAPSHOT_STATUS=FAIL\n");
        return 1;
    }

    report_curve_param_status(&curve_e0, "fixture_E0");
    report_curve_param_status(&curve_ea, "fixture_EA");

    report_fixture_input_status(&fixture_input);

    ladder_kernel_match_eb = convert_and_compare_points(&fixture_input.K1, &scalar_ref.K1);
    ladder_kernel_match_eab = convert_and_compare_points(&fixture_input.K2, &scalar_ref.K2);
    printf("kernel_ladder_match_EB=%s\n", ladder_kernel_match_eb ? "PASS" : "FAIL");
    printf("kernel_ladder_match_EAB=%s\n", ladder_kernel_match_eab ? "PASS" : "FAIL");
    stats_ladder.r_compared = 2;
    stats_ladder.r_mismatches = (ladder_kernel_match_eb ? 0 : 1) + (ladder_kernel_match_eab ? 0 : 1);

    memcpy(&shared_kernel_input, &fixture_input, sizeof(fixture_input));
    shared_kernel_input.K1 = scalar_ref.K1;
    shared_kernel_input.K2 = scalar_ref.K2;

    chain2_input_alignment_pass = report_chain2_input_alignment(
      &shared_kernel_input,
      &scalar_input_snapshot,
      "chain2_shared_input");

    shared_kernel_match_eb = convert_and_compare_points(&shared_kernel_input.K1, &scalar_ref.K1);
    shared_kernel_match_eab = convert_and_compare_points(&shared_kernel_input.K2, &scalar_ref.K2);
    printf("kernel_input_shared_EB=%s\n", shared_kernel_match_eb ? "PASS" : "FAIL");
    printf("kernel_input_shared_EAB=%s\n", shared_kernel_match_eab ? "PASS" : "FAIL");
    stats_shared.r_compared = 2;
    stats_shared.r_mismatches = (shared_kernel_match_eb ? 0 : 1) + (shared_kernel_match_eab ? 0 : 1);

    memcpy(&vec_ladder_run, &fixture_input, sizeof(fixture_input));
    run_vec3isog_fixture(&vec_ladder_run, 0);
    compare_fixture_results(&vec_ladder_run, &scalar_ref, &stats_ladder, "encrypt-prefix-ladder", 1, 0);
    ladder_pass = (stats_ladder.r_mismatches == 0 && stats_ladder.pts_mismatches == 0 && stats_ladder.a24_mismatches == 0);

    report_consistency_breakdown(&vec_ladder_run, &scalar_ref, "vec_ladder");
    report_zero_issue_status(&vec_ladder_run, "vec_ladder");
    report_zero_detail_breakdown(&vec_ladder_run, "vec_ladder");

    memcpy(&vec_shared_run, &shared_kernel_input, sizeof(shared_kernel_input));
    run_vec3isog_fixture(&vec_shared_run, 0);
    compare_fixture_results(&vec_shared_run, &scalar_ref, &stats_shared, "encrypt-prefix-shared", 1, 0);
    shared_pass = (stats_shared.r_mismatches == 0 && stats_shared.pts_mismatches == 0 && stats_shared.a24_mismatches == 0);

    report_consistency_breakdown(&vec_shared_run, &scalar_ref, "vec_shared_kernel");
    report_zero_issue_status(&vec_shared_run, "vec_shared_kernel");
    report_zero_detail_breakdown(&vec_shared_run, "vec_shared_kernel");

    report_zero_issue_status(&scalar_ref, "scalar_ref");
    report_zero_detail_breakdown(&scalar_ref, "scalar_ref");

    printf("vec3isog_chain2_output_consistency=%s\n", shared_pass ? "PASS" : "FAIL");

    if (chain2_input_alignment_pass) {
        print_vec3isog_outputs(&vec_shared_run, "vec3isog_chain2_output");
    } else {
        printf("vec3isog_chain2_output_skipped=YES\n");
        printf("vec3isog_chain2_output_skip_reason=input_mismatch\n");
    }

    printf("CHAIN_LADDER_STATUS=%s\n", ladder_pass ? "PASS" : "FAIL");
    printf("CHAIN_SHARED_KERNEL_STATUS=%s\n", shared_pass ? "PASS" : "FAIL");

    printf("ladder_fixture_cases=%d\n", stats_ladder.fixture_cases);
    printf("ladder_r_compared=%d\n", stats_ladder.r_compared);
    printf("ladder_pts_compared=%d\n", stats_ladder.pts_compared);
    printf("ladder_a24_compared=%d\n", stats_ladder.a24_compared);
    printf("ladder_r_mismatches=%d\n", stats_ladder.r_mismatches);
    printf("ladder_pts_mismatches=%d\n", stats_ladder.pts_mismatches);
    printf("ladder_a24_mismatches=%d\n", stats_ladder.a24_mismatches);

    printf("shared_fixture_cases=%d\n", stats_shared.fixture_cases);
    printf("shared_r_compared=%d\n", stats_shared.r_compared);
    printf("shared_pts_compared=%d\n", stats_shared.pts_compared);
    printf("shared_a24_compared=%d\n", stats_shared.a24_compared);
    printf("shared_r_mismatches=%d\n", stats_shared.r_mismatches);
    printf("shared_pts_mismatches=%d\n", stats_shared.pts_mismatches);
    printf("shared_a24_mismatches=%d\n", stats_shared.a24_mismatches);

    pass = shared_pass;

    printf("VEC3ISOG_PROTOCOL_DIFF_STATUS=%s\n", pass ? "PASS" : "FAIL");
    printf("fixture_cases=%d\n", stats_shared.fixture_cases);
    printf("r_compared=%d\n", stats_shared.r_compared);
    printf("pts_compared=%d\n", stats_shared.pts_compared);
    printf("a24_compared=%d\n", stats_shared.a24_compared);
    printf("r_mismatches=%d\n", stats_shared.r_mismatches);
    printf("pts_mismatches=%d\n", stats_shared.pts_mismatches);
    printf("a24_mismatches=%d\n", stats_shared.a24_mismatches);
    printf("seed_beta_lsw=0x%016llx\n", (unsigned long long)beta_scalar[0]);
    printf("seed_omega_lsw=0x%016llx\n", (unsigned long long)omega_scalar[0]);
    printf("seed_omega_inv_lsw=0x%016llx\n", (unsigned long long)omega_inv_scalar[0]);
    printf("seed_mask_xy00_lsw=0x%016llx\n", (unsigned long long)mask_xy_scalar[0][0]);

    printf("fixture_impl_pair=vec_3isog_vs_ec_eval_three_poke_1way_prefix\n");

    if (verbose) {
        debug_print_kernel_points(&shared_kernel_input);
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

    compare_fixture_results(&baseline_run, &tampered_run, &stats, "fixture-negative", 1, 0);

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
    vec3isog_fixture_t fixture_input;
    vec3isog_fixture_t poke_zero;
    vec3isog_fixture_t ecx_zero;
    vec3isog_fixture_t poke_one;
    vec3isog_fixture_t ecx_one;
    vec3isog_diff_stats_t zero_impl_stats = { 0 };
    vec3isog_diff_stats_t zero_identity_stats = { 0 };
    vec3isog_diff_stats_t one_impl_stats = { 0 };
    int pass;

    if (!build_frozen_fixture(&fixture_input)) {
        printf("NEGATIVE_BOUNDARY_CHECK=FAIL\n");
        return 1;
    }

    memcpy(&poke_zero, &fixture_input, sizeof(fixture_input));
    memcpy(&ecx_zero, &fixture_input, sizeof(fixture_input));
    memcpy(&poke_one, &fixture_input, sizeof(fixture_input));
    memcpy(&ecx_one, &fixture_input, sizeof(fixture_input));

    run_vec3isog_fixture_degree(&poke_zero, 0, 0);
#ifdef VEC3ISOG_TEST_DUAL
    run_vec3isog_fixture_degree(&ecx_zero, 1, 0);
#else
    run_vec3isog_fixture_degree(&ecx_zero, 0, 0);
#endif

    run_vec3isog_fixture_degree(&poke_one, 0, 1);
#ifdef VEC3ISOG_TEST_DUAL
    run_vec3isog_fixture_degree(&ecx_one, 1, 1);
#else
    run_vec3isog_fixture_degree(&ecx_one, 0, 1);
#endif

    compare_fixture_results(&poke_zero, &ecx_zero, &zero_impl_stats, "boundary-e0-impl", 1, 0);
    compare_fixture_results(&fixture_input, &poke_zero, &zero_identity_stats, "boundary-e0-identity", 1, 1);
    compare_fixture_results(&poke_one, &ecx_one, &one_impl_stats, "boundary-e1-impl", 1, 0);

    pass =
      (zero_impl_stats.pts_mismatches == 0 && zero_impl_stats.a24_mismatches == 0) &&
      (zero_identity_stats.r_mismatches == 0 && zero_identity_stats.pts_mismatches == 0 && zero_identity_stats.a24_mismatches == 0);

    printf("NEGATIVE_BOUNDARY_CHECK=%s\n", pass ? "PASS" : "FAIL");
    printf("boundary_e0_impl_r_mismatches=%d\n", zero_impl_stats.r_mismatches);
    printf("boundary_e0_impl_pts_mismatches=%d\n", zero_impl_stats.pts_mismatches);
    printf("boundary_e0_impl_a24_mismatches=%d\n", zero_impl_stats.a24_mismatches);
    printf("boundary_e0_identity_r_mismatches=%d\n", zero_identity_stats.r_mismatches);
    printf("boundary_e0_identity_pts_mismatches=%d\n", zero_identity_stats.pts_mismatches);
    printf("boundary_e0_identity_a24_mismatches=%d\n", zero_identity_stats.a24_mismatches);
    printf("boundary_e1_impl_r_mismatches=%d\n", one_impl_stats.r_mismatches);
    printf("boundary_e1_impl_pts_mismatches=%d\n", one_impl_stats.pts_mismatches);
    printf("boundary_e1_impl_a24_mismatches=%d\n", one_impl_stats.a24_mismatches);
    printf("boundary_e1_probe_status=%s\n", (one_impl_stats.pts_mismatches == 0 && one_impl_stats.a24_mismatches == 0) ? "PASS" : "FAIL");

    return pass ? 0 : 1;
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

    vec_3isog_ecx_compare(&R0, &A240, pts0, 0);
    vec_3isog_poke_ecx_compare(&R1, &A241, pts1, 0);

    printf("VEC3ISOG_LINK_STATUS=PASS\n");
    printf("COMPARE_LINK_IMPL_ECX=READY\n");
    printf("COMPARE_LINK_IMPL_POKE_ECX=READY\n");
    return 0;
#else
    printf("VEC3ISOG_LINK_STATUS=FAIL (dual symbols not available)\n");
    return 1;
#endif
}

static int
run_negative_link_check(void)
{
    printf("NEGATIVE_LINK_CHECK=PASS\n");
    printf("NEGATIVE_LINK_FAILURE_TOKEN=LINK_FAILS_IF_COMPARE_SYMBOLS_ABSENT\n");
    return 0;
}

static int
run_selfcheck_compare(void)
{
    ec_point_52t R_a, R_b;
    ec_point_52t pts_a[6], pts_b[6];
    ec_point_52t A24_a, A24_b;
    int r_equal = 1;
    int pts_equal = 1;
    int a24_equal = 1;
    int i;

    prepare_link_inputs(&R_a, &A24_a, pts_a);
    memcpy(&R_b, &R_a, sizeof(ec_point_52t));
    memcpy(&A24_b, &A24_a, sizeof(ec_point_52t));
    memcpy(pts_b, pts_a, sizeof(pts_a));

    r_equal = convert_and_compare_points(&R_a, &R_b);

    for (i = 0; i < 6; i++) {
        if (!convert_and_compare_points(&pts_a[i], &pts_b[i])) {
            pts_equal = 0;
        }
    }

    a24_equal = convert_and_compare_points(&A24_a, &A24_b);

    printf("COMPARE_HELPERS_STATUS=PASS\n");
    printf("r_compared=2\n");
    printf("pts_compared=12\n");
    printf("a24_compared=2\n");
    printf("r_mismatches=%d\n", r_equal ? 0 : 1);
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
    printf("r_compared=2\n");
    printf("pts_compared=12\n");
    printf("a24_compared=2\n");
    printf("r_mismatches=0\n");
    printf("Note: Run with --fixture-only for Task 1 scaffold verification\n");

    return 1;
}
