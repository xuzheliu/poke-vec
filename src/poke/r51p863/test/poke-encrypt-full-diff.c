#include <stdio.h>
#include <string.h>

#include <curve.h>
#include <fips202.h>
#include <torsion_constants.h>

#include "poke-encrypt-comparison.h"

#define main poke_encrypt_fixture_embedded_main
#include "poke-encrypt-fixture.c"
#undef main

#define main poke_encrypt_comparison_embedded_main
#include "poke-encrypt-comparison.c"
#undef main

static int
compare_basis52_against_scalar(const ec_basis_t *scalar_basis, const ec_point_51t *vector_pts)
{
    ec_point_t vec_p = {0};
    ec_point_t vec_q = {0};
    ec_point_t vec_pmq = {0};

    poke_encrypt_point51_to64_canonical(&vec_p, &vector_pts[0]);
    poke_encrypt_point51_to64_canonical(&vec_q, &vector_pts[1]);
    poke_encrypt_point51_to64_canonical(&vec_pmq, &vector_pts[2]);

    return poke_encrypt_projective_point_equal(&scalar_basis->P, &vec_p)
        && poke_encrypt_projective_point_equal(&scalar_basis->Q, &vec_q)
        && poke_encrypt_projective_point_equal(&scalar_basis->PmQ, &vec_pmq);
}

static int
compare_basis64(const ec_basis_t *a, const ec_basis_t *b)
{
    return poke_encrypt_projective_point_equal(&a->P, &b->P)
        && poke_encrypt_projective_point_equal(&a->Q, &b->Q)
        && poke_encrypt_projective_point_equal(&a->PmQ, &b->PmQ);
}

static void
build_hash_input(unsigned char out[4 * NWORDS_FIELD * RADIX / 8], ec_basis_t basis)
{
    ec_normalize_point(&basis.P);
    ec_normalize_point(&basis.Q);
    memcpy(out, &basis.P.x.re[0], NWORDS_FIELD * RADIX / 8);
    memcpy(out + NWORDS_FIELD * RADIX / 8, &basis.P.x.im[0], NWORDS_FIELD * RADIX / 8);
    memcpy(out + 2 * NWORDS_FIELD * RADIX / 8, &basis.Q.x.re[0], NWORDS_FIELD * RADIX / 8);
    memcpy(out + 3 * NWORDS_FIELD * RADIX / 8, &basis.Q.x.im[0], NWORDS_FIELD * RADIX / 8);
}

static int
emit_mismatch_and_fail(poke_encrypt_stage_t stage)
{
    printf("FIRST_MISMATCH_STAGE=%s\n", poke_encrypt_stage_name(stage));
    return 1;
}

int
main(void)
{
    const poke_encrypt_fixture_t *fixture = poke_encrypt_fixture_get();
    scalar_encrypt_replay_checkpoints_t checkpoints = {0};
    poke_ct_t scalar_ct = {0};
    poke_ct_t vector_ct = {0};

    ibz_mat_2x2_t mask_xy;
    ibz_t beta;
    ibz_t omega;
    ibz_t omega_inv;
    ibz_t tt;
    ibz_t a_mod;
    shake256ctx state;

    digit_t beta_scalar[NWORDS_ORDER] = {0};
    digit_t omega_scalar[NWORDS_ORDER] = {0};
    digit_t omega_inv_scalar[NWORDS_ORDER] = {0};
    digit_t one_scalar[NWORDS_ORDER] = {1};
    digit_t mask_xy_scalar[6][NWORDS_ORDER] = {{0}};

    ec_curve_t e0_64 = CURVE_E0;
    ec_curve_51t e0 = {0};
    ec_curve_51t ea = {0};
    ec_basis_51t e0_two = {0};
    ec_basis_51t e0_xy = {0};
    ec_basis_51t e0_three = {0};
    ec_basis_51t ea_two = {0};
    ec_basis_51t ea_xy = {0};
    ec_basis_51t ea_three = {0};

    ec_point_t scalar_k1 = {0};
    ec_point_t scalar_k2 = {0};
    ec_point_51t vec_k1_51 = {0};
    ec_point_51t vec_k2_51 = {0};
    ec_point_t vector_k1 = {0};
    ec_point_t vector_k2 = {0};

    ec_point_51t pts[6] = {0};
    ec_point_51t pts1[6] = {0};
    ec_point_51t eb_a24 = {0};
    ec_point_51t eab_a24 = {0};
    ec_curve_t vector_eb_curve = {0};
    ec_curve_t vector_eab_curve = {0};

    ec_point_51t paq1 = {0};
    ec_point_51t paq2 = {0};
    ec_point_t paq1_64 = {0};
    ec_point_t paq2_64 = {0};
    ec_point_t scalar_paq_eb = {0};
    ec_point_t scalar_paq_eab = {0};
    ec_point_t scalar_xmul_eb_p = {0};
    ec_point_t scalar_xmul_eb_q = {0};
    ec_point_t scalar_xmul_eab_p = {0};
    ec_point_t scalar_xmul_eab_q = {0};

    ec_point_51t r_vec[8] = {0};
    ec_point_51t x_vec[8] = {0};
    ec_point_51t y_vec[8] = {0};
    ec_point_51t xmy_vec[8] = {0};
    digit_t k[8][NWORDS_ORDER] = {{0}};
    digit_t l[8][NWORDS_ORDER] = {{0}};

    ec_point_t scalar_tail_r[8] = {0};
    ec_point_t vector_tail_r_i = {0};
    ec_point_t point_t = {0};

    ec_basis_t eab_xy_vector = {0};
    unsigned char hash_input_scalar[4 * NWORDS_FIELD * RADIX / 8] = {0};
    unsigned char hash_input_vector[4 * NWORDS_FIELD * RADIX / 8] = {0};

    if (!scalar_encrypt_replay(&scalar_ct, &checkpoints)) {
        return emit_mismatch_and_fail(POKE_ENCRYPT_STAGE_RAND_INPUTS);
    }

    ibz_init(&beta);
    ibz_init(&omega);
    ibz_init(&omega_inv);
    ibz_init(&tt);
    ibz_init(&a_mod);
    ibz_mat_2x2_init(&mask_xy);

    ibz_div_2exp(&a_mod, &TORSION_PLUS_2POWER, 2);
    shake256_absorb(&state, fixture->seed, sizeof(fixture->seed));
    ibz_random_unit(&beta, &TORSION_PLUS_3POWER, &state);
    ibz_random_unit(&omega, &a_mod, &state);
    ibz_random_matrix(mask_xy, &TORSION_PLUS_CPOWER, &state);
    shake256_ctx_release(&state);
    ibz_invmod(&omega_inv, &omega, &a_mod);

    ibz_to_digits(beta_scalar, &beta);
    ibz_to_digits(omega_scalar, &omega);
    ibz_to_digits(omega_inv_scalar, &omega_inv);
    for (int i = 0; i < 4; ++i) {
        ibz_to_digits(mask_xy_scalar[i], &mask_xy[i / 2][i % 2]);
    }
    ibz_sub(&tt, &mask_xy[0][0], &mask_xy[1][0]);
    ibz_mod(&tt, &tt, &TORSION_PLUS_CPOWER);
    ibz_to_digits(mask_xy_scalar[4], &tt);
    ibz_sub(&tt, &mask_xy[0][1], &mask_xy[1][1]);
    ibz_mod(&tt, &tt, &TORSION_PLUS_CPOWER);
    ibz_to_digits(mask_xy_scalar[5], &tt);

    if (memcmp(beta_scalar, checkpoints.beta_scalar, sizeof(beta_scalar)) != 0
        || memcmp(omega_scalar, checkpoints.omega_scalar, sizeof(omega_scalar)) != 0
        || memcmp(omega_inv_scalar, checkpoints.omega_inv_scalar, sizeof(omega_inv_scalar)) != 0
        || memcmp(mask_xy_scalar, checkpoints.mask_xy_scalar, sizeof(mask_xy_scalar)) != 0) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return emit_mismatch_and_fail(POKE_ENCRYPT_STAGE_RAND_INPUTS);
    }

    AC_to_A24(&e0_64.A24, &e0_64);

    xDBLMUL(&scalar_k1, &BASIS_THREE.P, one_scalar, &BASIS_THREE.Q, beta_scalar, &BASIS_THREE.PmQ, &e0_64);
    xDBLMUL(&scalar_k2,
            &fixture->pk.PQ3.P,
            one_scalar,
            &fixture->pk.PQ3.Q,
            beta_scalar,
            &fixture->pk.PQ3.PmQ,
            &fixture->pk.EA);

    mp_64to51(&e0.A.re, &e0_64.A.re);
    mp_64to51(&e0.A.im, &e0_64.A.im);
    mp_64to51(&e0.C.re, &e0_64.C.re);
    mp_64to51(&e0.C.im, &e0_64.C.im);
    ec64to51(&e0.A24, &e0_64.A24);
    e0.is_A24_computed_and_normalized = true;

    mp_64to51(&ea.A.re, &fixture->pk.EA.A.re);
    mp_64to51(&ea.A.im, &fixture->pk.EA.A.im);
    mp_64to51(&ea.C.re, &fixture->pk.EA.C.re);
    mp_64to51(&ea.C.im, &fixture->pk.EA.C.im);
    ec64to51(&ea.A24, &fixture->pk.EA.A24);
    ea.is_A24_computed_and_normalized = fixture->pk.EA.is_A24_computed_and_normalized;

    ec64to51(&e0_two.P, &BASIS_EVEN.P);
    ec64to51(&e0_two.Q, &BASIS_EVEN.Q);
    ec64to51(&e0_two.PmQ, &BASIS_EVEN.PmQ);
    ec64to51(&e0_xy.P, &BASIS_C.P);
    ec64to51(&e0_xy.Q, &BASIS_C.Q);
    ec64to51(&e0_xy.PmQ, &BASIS_C.PmQ);
    ec64to51(&ea_two.P, &fixture->pk.PQ2.P);
    ec64to51(&ea_two.Q, &fixture->pk.PQ2.Q);
    ec64to51(&ea_two.PmQ, &fixture->pk.PQ2.PmQ);
    ec64to51(&ea_xy.P, &fixture->pk.PQxy.P);
    ec64to51(&ea_xy.Q, &fixture->pk.PQxy.Q);
    ec64to51(&ea_xy.PmQ, &fixture->pk.PQxy.PmQ);

    ec64to51(&e0_three.P, &BASIS_THREE.P);
    ec64to51(&e0_three.Q, &BASIS_THREE.Q);
    ec64to51(&e0_three.PmQ, &BASIS_THREE.PmQ);
    ec64to51(&ea_three.P, &fixture->pk.PQ3.P);
    ec64to51(&ea_three.Q, &fixture->pk.PQ3.Q);
    ec64to51(&ea_three.PmQ, &fixture->pk.PQ3.PmQ);

    ladder3pt_2x4x1x1w(&vec_k1_51,
                       &vec_k2_51,
                       &e0_three.P,
                       &e0_three.Q,
                       &e0_three.PmQ,
                       &ea_three.P,
                       &ea_three.Q,
                       &ea_three.PmQ,
                       &e0.A,
                       &ea.A,
                       beta_scalar,
                       THREEpF_bitlen);

    poke_encrypt_point51_to64_canonical(&vector_k1, &vec_k1_51);
    poke_encrypt_point51_to64_canonical(&vector_k2, &vec_k2_51);

    if (!poke_encrypt_projective_point_equal(&scalar_k1, &vector_k1)) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return emit_mismatch_and_fail(POKE_ENCRYPT_STAGE_KERNEL_E0);
    }
    if (!poke_encrypt_projective_point_equal(&scalar_k2, &vector_k2)) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return emit_mismatch_and_fail(POKE_ENCRYPT_STAGE_KERNEL_EA);
    }

    pts[0] = e0_two.P;
    pts[1] = e0_two.Q;
    pts[2] = e0_two.PmQ;
    pts[3] = e0_xy.P;
    pts[4] = e0_xy.Q;
    pts[5] = e0_xy.PmQ;
    pts1[0] = ea_two.P;
    pts1[1] = ea_two.Q;
    pts1[2] = ea_two.PmQ;
    pts1[3] = ea_xy.P;
    pts1[4] = ea_xy.Q;
    pts1[5] = ea_xy.PmQ;
    eb_a24 = e0.A24;
    eab_a24 = ea.A24;

    vec_3isog(&vec_k1_51, &eb_a24, pts, POWER_OF_3);
    vec_3isog(&vec_k2_51, &eab_a24, pts1, POWER_OF_3);

    poke_encrypt_curve_a24_51_to64_canonical(&vector_eb_curve, &eb_a24);
    poke_encrypt_curve_a24_51_to64_canonical(&vector_eab_curve, &eab_a24);
    if (!poke_encrypt_curve_equal(&checkpoints.EB, &vector_eb_curve)) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return emit_mismatch_and_fail(POKE_ENCRYPT_STAGE_ISOG_EB_CURVE);
    }
    if (!poke_encrypt_curve_equal(&checkpoints.EAB, &vector_eab_curve)) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return emit_mismatch_and_fail(POKE_ENCRYPT_STAGE_ISOG_EAB_CURVE);
    }
    if (!compare_basis52_against_scalar(&checkpoints.E0_two_after_eval, &pts[0])
        || !compare_basis52_against_scalar(&checkpoints.E0_xy_after_eval, &pts[3])) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return emit_mismatch_and_fail(POKE_ENCRYPT_STAGE_ISOG_EB_POINTS);
    }
    if (!compare_basis52_against_scalar(&checkpoints.EA_two_after_eval, &pts1[0])
        || !compare_basis52_against_scalar(&checkpoints.EA_xy_after_eval, &pts1[3])) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return emit_mismatch_and_fail(POKE_ENCRYPT_STAGE_ISOG_EAB_POINTS);
    }

    e0_two.P = pts[0];
    e0_two.Q = pts[1];
    e0_two.PmQ = pts[2];
    e0_xy.P = pts[3];
    e0_xy.Q = pts[4];
    e0_xy.PmQ = pts[5];
    ea_two.P = pts1[0];
    ea_two.Q = pts1[1];
    ea_two.PmQ = pts1[2];
    ea_xy.P = pts1[3];
    ea_xy.Q = pts1[4];
    ea_xy.PmQ = pts1[5];

    xMUL_4x1x2x1w(&pts[0], &pts[1], &pts1[0], &pts1[1],
        (const digit_t *const[]){omega_scalar, omega_inv_scalar, omega_scalar, omega_inv_scalar}, POWER_OF_2,
        (const fp2_vec_t *const[]){&eb_a24.X, &eb_a24.X, &eab_a24.X, &eab_a24.X},
        (const fp2_vec_t *const[]){&eb_a24.Z, &eb_a24.Z, &eab_a24.Z, &eab_a24.Z});
    xMUL(&scalar_xmul_eb_p, &checkpoints.E0_two_after_eval.P, omega_scalar, &checkpoints.EB);
    xMUL(&scalar_xmul_eb_q, &checkpoints.E0_two_after_eval.Q, omega_inv_scalar, &checkpoints.EB);
    xMUL(&scalar_xmul_eab_p, &checkpoints.EA_two_after_eval.P, omega_scalar, &checkpoints.EAB);
    xMUL(&scalar_xmul_eab_q, &checkpoints.EA_two_after_eval.Q, omega_inv_scalar, &checkpoints.EAB);
    poke_encrypt_point51_to64_canonical(&vector_k1, &pts[0]);
    poke_encrypt_point51_to64_canonical(&vector_k2, &pts[1]);
    if (!poke_encrypt_projective_point_equal(&scalar_xmul_eb_p, &vector_k1)
        || !poke_encrypt_projective_point_equal(&scalar_xmul_eb_q, &vector_k2)) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return emit_mismatch_and_fail(POKE_ENCRYPT_STAGE_XMUL_EB_PQ2);
    }
    poke_encrypt_point51_to64_canonical(&vector_k1, &pts1[0]);
    poke_encrypt_point51_to64_canonical(&vector_k2, &pts1[1]);
    if (!poke_encrypt_projective_point_equal(&scalar_xmul_eab_p, &vector_k1)
        || !poke_encrypt_projective_point_equal(&scalar_xmul_eab_q, &vector_k2)) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return emit_mismatch_and_fail(POKE_ENCRYPT_STAGE_XMUL_EAB_PQ2);
    }

    vxadd_2x4x1x1w(&paq1,
                   &paq2,
                   &e0_two.P,
                   &e0_two.Q,
                   &e0_two.PmQ,
                   &ea_two.P,
                   &ea_two.Q,
                   &ea_two.PmQ);
    xADD(&scalar_paq_eb,
         &checkpoints.E0_two_after_eval.P,
         &checkpoints.E0_two_after_eval.Q,
         &checkpoints.E0_two_after_eval.PmQ);
    xADD(&scalar_paq_eab,
         &checkpoints.EA_two_after_eval.P,
         &checkpoints.EA_two_after_eval.Q,
         &checkpoints.EA_two_after_eval.PmQ);
    poke_encrypt_point51_to64_canonical(&paq1_64, &paq1);
    poke_encrypt_point51_to64_canonical(&paq2_64, &paq2);
    if (!poke_encrypt_projective_point_equal(&scalar_paq_eb, &paq1_64)) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return emit_mismatch_and_fail(POKE_ENCRYPT_STAGE_PAQ_EB);
    }
    if (!poke_encrypt_projective_point_equal(&scalar_paq_eab, &paq2_64)) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return emit_mismatch_and_fail(POKE_ENCRYPT_STAGE_PAQ_EAB);
    }

    x_vec[0] = e0_two.P;
    y_vec[0] = e0_two.Q;
    xmy_vec[0] = paq1;
    x_vec[1] = pts[3];
    y_vec[1] = pts[4];
    xmy_vec[1] = pts[5];
    x_vec[2] = pts[3];
    y_vec[2] = pts[4];
    xmy_vec[2] = pts[5];
    x_vec[3] = pts[3];
    y_vec[3] = pts[4];
    xmy_vec[3] = pts[5];
    x_vec[4] = ea_two.P;
    y_vec[4] = ea_two.Q;
    xmy_vec[4] = paq2;
    x_vec[5] = pts1[3];
    y_vec[5] = pts1[4];
    xmy_vec[5] = pts1[5];
    x_vec[6] = pts1[3];
    y_vec[6] = pts1[4];
    xmy_vec[6] = pts1[5];
    x_vec[7] = pts1[3];
    y_vec[7] = pts1[4];
    xmy_vec[7] = pts1[5];

    memcpy(k[0], omega_scalar, sizeof(k[0]));
    memcpy(l[0], omega_inv_scalar, sizeof(l[0]));
    memcpy(k[4], omega_scalar, sizeof(k[4]));
    memcpy(l[4], omega_inv_scalar, sizeof(l[4]));
    for (int i = 0; i < 3; ++i) {
        memcpy(k[1 + i], mask_xy_scalar[2 * i], sizeof(k[1 + i]));
        memcpy(l[1 + i], mask_xy_scalar[2 * i + 1], sizeof(l[1 + i]));
        memcpy(k[5 + i], mask_xy_scalar[2 * i], sizeof(k[5 + i]));
        memcpy(l[5 + i], mask_xy_scalar[2 * i + 1], sizeof(l[5 + i]));
    }

    vec_biscalar_8x1w(r_vec,
                      x_vec,
                      y_vec,
                      xmy_vec,
                      (const uint64_t *)k,
                      (const uint64_t *)l,
                      &eb_a24.X,
                      &eb_a24.Z,
                      POWER_OF_2 - 2,
                      &eab_a24.X,
                      &eab_a24.Z);

    xADD(&point_t, &checkpoints.E0_two_after_eval.P, &checkpoints.E0_two_after_eval.Q, &checkpoints.E0_two_after_eval.PmQ);
    xDBLMUL(&scalar_tail_r[0],
            &checkpoints.E0_two_after_eval.P,
            omega_scalar,
            &checkpoints.E0_two_after_eval.Q,
            omega_inv_scalar,
            &point_t,
            &checkpoints.EB);
    xDBLMUL(&scalar_tail_r[1],
            &checkpoints.E0_xy_after_eval.P,
            mask_xy_scalar[0],
            &checkpoints.E0_xy_after_eval.Q,
            mask_xy_scalar[1],
            &checkpoints.E0_xy_after_eval.PmQ,
            &checkpoints.EB);
    xDBLMUL(&scalar_tail_r[2],
            &checkpoints.E0_xy_after_eval.P,
            mask_xy_scalar[2],
            &checkpoints.E0_xy_after_eval.Q,
            mask_xy_scalar[3],
            &checkpoints.E0_xy_after_eval.PmQ,
            &checkpoints.EB);
    xDBLMUL(&scalar_tail_r[3],
            &checkpoints.E0_xy_after_eval.P,
            mask_xy_scalar[4],
            &checkpoints.E0_xy_after_eval.Q,
            mask_xy_scalar[5],
            &checkpoints.E0_xy_after_eval.PmQ,
            &checkpoints.EB);
    xADD(&point_t, &checkpoints.EA_two_after_eval.P, &checkpoints.EA_two_after_eval.Q, &checkpoints.EA_two_after_eval.PmQ);
    xDBLMUL(&scalar_tail_r[4],
            &checkpoints.EA_two_after_eval.P,
            omega_scalar,
            &checkpoints.EA_two_after_eval.Q,
            omega_inv_scalar,
            &point_t,
            &checkpoints.EAB);
    xDBLMUL(&scalar_tail_r[5],
            &checkpoints.EA_xy_after_eval.P,
            mask_xy_scalar[0],
            &checkpoints.EA_xy_after_eval.Q,
            mask_xy_scalar[1],
            &checkpoints.EA_xy_after_eval.PmQ,
            &checkpoints.EAB);
    xDBLMUL(&scalar_tail_r[6],
            &checkpoints.EA_xy_after_eval.P,
            mask_xy_scalar[2],
            &checkpoints.EA_xy_after_eval.Q,
            mask_xy_scalar[3],
            &checkpoints.EA_xy_after_eval.PmQ,
            &checkpoints.EAB);
    xDBLMUL(&scalar_tail_r[7],
            &checkpoints.EA_xy_after_eval.P,
            mask_xy_scalar[4],
            &checkpoints.EA_xy_after_eval.Q,
            mask_xy_scalar[5],
            &checkpoints.EA_xy_after_eval.PmQ,
            &checkpoints.EAB);

    for (int i = 0; i < 8; ++i) {
        poke_encrypt_point51_to64_canonical(&vector_tail_r_i, &r_vec[i]);
        if (!poke_encrypt_projective_point_equal(&scalar_tail_r[i], &vector_tail_r_i)) {
            ibz_mat_2x2_finalize(&mask_xy);
            ibz_finalize(&tt);
            ibz_finalize(&a_mod);
            ibz_finalize(&beta);
            ibz_finalize(&omega);
            ibz_finalize(&omega_inv);
            return emit_mismatch_and_fail((poke_encrypt_stage_t)(POKE_ENCRYPT_STAGE_TAIL_R0 + i));
        }
    }

    poke_encrypt_curve_a24_51_to64_canonical(&vector_ct.EB, &eb_a24);
    poke_encrypt_curve_a24_51_to64_canonical(&vector_ct.EAB, &eab_a24);
    poke_encrypt_point51_to64_canonical(&vector_ct.PQ2_B.P, &pts[0]);
    poke_encrypt_point51_to64_canonical(&vector_ct.PQ2_B.Q, &pts[1]);
    poke_encrypt_point51_to64_canonical(&vector_ct.PQ2_B.PmQ, &r_vec[0]);
    poke_encrypt_point51_to64_canonical(&vector_ct.PQxy_B.P, &r_vec[1]);
    poke_encrypt_point51_to64_canonical(&vector_ct.PQxy_B.Q, &r_vec[2]);
    poke_encrypt_point51_to64_canonical(&vector_ct.PQxy_B.PmQ, &r_vec[3]);
    poke_encrypt_point51_to64_canonical(&vector_ct.PQ2_AB.P, &pts1[0]);
    poke_encrypt_point51_to64_canonical(&vector_ct.PQ2_AB.Q, &pts1[1]);
    poke_encrypt_point51_to64_canonical(&vector_ct.PQ2_AB.PmQ, &r_vec[4]);
    poke_encrypt_point51_to64_canonical(&eab_xy_vector.P, &r_vec[5]);
    poke_encrypt_point51_to64_canonical(&eab_xy_vector.Q, &r_vec[6]);
    poke_encrypt_point51_to64_canonical(&eab_xy_vector.PmQ, &r_vec[7]);

    if (!poke_encrypt_curve_equal(&scalar_ct.EB, &vector_ct.EB)
        || !compare_basis64(&scalar_ct.PQ2_B, &vector_ct.PQ2_B)
        || !compare_basis64(&scalar_ct.PQxy_B, &vector_ct.PQxy_B)) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return emit_mismatch_and_fail(POKE_ENCRYPT_STAGE_CT_FIELD_EB);
    }

    if (!poke_encrypt_curve_equal(&scalar_ct.EAB, &vector_ct.EAB)
        || !compare_basis64(&scalar_ct.PQ2_AB, &vector_ct.PQ2_AB)) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return emit_mismatch_and_fail(POKE_ENCRYPT_STAGE_CT_FIELD_EAB);
    }

    build_hash_input(hash_input_scalar, checkpoints.EAB_xy);
    build_hash_input(hash_input_vector, eab_xy_vector);
    if (memcmp(hash_input_scalar, hash_input_vector, sizeof(hash_input_scalar)) != 0) {
        ibz_mat_2x2_finalize(&mask_xy);
        ibz_finalize(&tt);
        ibz_finalize(&a_mod);
        ibz_finalize(&beta);
        ibz_finalize(&omega);
        ibz_finalize(&omega_inv);
        return emit_mismatch_and_fail(POKE_ENCRYPT_STAGE_HASH_INPUT);
    }

    ibz_mat_2x2_finalize(&mask_xy);
    ibz_finalize(&tt);
    ibz_finalize(&a_mod);
    ibz_finalize(&beta);
    ibz_finalize(&omega);
    ibz_finalize(&omega_inv);

    printf("FIRST_MISMATCH_STAGE=NONE\n");
    printf("FULL_ENCRYPT_MATCH=YES\n");
    return 0;
}
