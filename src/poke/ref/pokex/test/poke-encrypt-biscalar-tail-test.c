#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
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

typedef struct tail_scalars_t {
    digit_t beta_scalar[NWORDS_ORDER];
    digit_t omega_scalar[NWORDS_ORDER];
    digit_t omega_inv_scalar[NWORDS_ORDER];
    digit_t mask_xy_scalar[6][NWORDS_ORDER];
} tail_scalars_t;

static void
fill_case_seed(uint8_t seed[32], const uint8_t base_seed[32], int case_index)
{
    memcpy(seed, base_seed, 32);
    if (case_index == 0) {
        return;
    }

    for (size_t i = 0; i < 32; ++i) {
        seed[i] ^= (uint8_t)(0xa5u + (uint8_t)(17 * case_index) + (uint8_t)(29 * i));
    }
    seed[(size_t)case_index % 32] ^= (uint8_t)(0x3du + (uint8_t)case_index);
}

static int
derive_tail_scalars_from_seed(tail_scalars_t *scalars, const uint8_t seed[32])
{
    ibz_mat_2x2_t mask_xy;
    ibz_t beta;
    ibz_t omega;
    ibz_t omega_inv;
    ibz_t tt;
    ibz_t a_mod;
    shake256ctx state;

    memset(scalars, 0, sizeof(*scalars));

    ibz_init(&beta);
    ibz_init(&omega);
    ibz_init(&omega_inv);
    ibz_init(&tt);
    ibz_init(&a_mod);
    ibz_mat_2x2_init(&mask_xy);

    ibz_div_2exp(&a_mod, &TORSION_PLUS_2POWER, 2);
    shake256_absorb(&state, seed, 32);
    ibz_random_unit(&beta, &TORSION_PLUS_3POWER, &state);
    ibz_random_unit(&omega, &a_mod, &state);
    ibz_random_matrix(mask_xy, &TORSION_PLUS_CPOWER, &state);
    shake256_ctx_release(&state);

    ibz_invmod(&omega_inv, &omega, &a_mod);
    ibz_to_digits(scalars->beta_scalar, &beta);
    ibz_to_digits(scalars->omega_scalar, &omega);
    ibz_to_digits(scalars->omega_inv_scalar, &omega_inv);

    for (int i = 0; i < 4; ++i) {
        ibz_to_digits(scalars->mask_xy_scalar[i], &mask_xy[i / 2][i % 2]);
    }
    ibz_sub(&tt, &mask_xy[0][0], &mask_xy[1][0]);
    ibz_mod(&tt, &tt, &TORSION_PLUS_CPOWER);
    ibz_to_digits(scalars->mask_xy_scalar[4], &tt);
    ibz_sub(&tt, &mask_xy[0][1], &mask_xy[1][1]);
    ibz_mod(&tt, &tt, &TORSION_PLUS_CPOWER);
    ibz_to_digits(scalars->mask_xy_scalar[5], &tt);

    ibz_mat_2x2_finalize(&mask_xy);
    ibz_finalize(&tt);
    ibz_finalize(&a_mod);
    ibz_finalize(&beta);
    ibz_finalize(&omega);
    ibz_finalize(&omega_inv);
    return 1;
}

static void
set_tail_scalar_arrays(digit_t k[8][NWORDS_ORDER],
                       digit_t l[8][NWORDS_ORDER],
                       const tail_scalars_t *scalars)
{
    memset(k, 0, sizeof(digit_t) * 8 * NWORDS_ORDER);
    memset(l, 0, sizeof(digit_t) * 8 * NWORDS_ORDER);

    memcpy(k[0], scalars->omega_scalar, sizeof(k[0]));
    memcpy(l[0], scalars->omega_inv_scalar, sizeof(l[0]));
    memcpy(k[4], scalars->omega_scalar, sizeof(k[4]));
    memcpy(l[4], scalars->omega_inv_scalar, sizeof(l[4]));
    for (int i = 0; i < 3; ++i) {
        memcpy(k[1 + i], scalars->mask_xy_scalar[2 * i], sizeof(k[1 + i]));
        memcpy(l[1 + i], scalars->mask_xy_scalar[2 * i + 1], sizeof(l[1 + i]));
        memcpy(k[5 + i], scalars->mask_xy_scalar[2 * i], sizeof(k[5 + i]));
        memcpy(l[5 + i], scalars->mask_xy_scalar[2 * i + 1], sizeof(l[5 + i]));
    }
}

static void
build_tail_points_from_scalar_replay(ec_point_t X[8],
                                     ec_point_t Y[8],
                                     ec_point_t XmY[8],
                                     const scalar_encrypt_replay_checkpoints_t *checkpoints,
                                     const tail_scalars_t *scalars)
{
    xMUL(&X[0], &checkpoints->E0_two_after_eval.P, scalars->omega_scalar, &checkpoints->EB);
    xMUL(&Y[0], &checkpoints->E0_two_after_eval.Q, scalars->omega_inv_scalar, &checkpoints->EB);
    xADD(&XmY[0],
         &checkpoints->E0_two_after_eval.P,
         &checkpoints->E0_two_after_eval.Q,
         &checkpoints->E0_two_after_eval.PmQ);

    for (int i = 1; i < 4; ++i) {
        X[i] = checkpoints->E0_xy_after_eval.P;
        Y[i] = checkpoints->E0_xy_after_eval.Q;
        XmY[i] = checkpoints->E0_xy_after_eval.PmQ;
    }

    xMUL(&X[4], &checkpoints->EA_two_after_eval.P, scalars->omega_scalar, &checkpoints->EAB);
    xMUL(&Y[4], &checkpoints->EA_two_after_eval.Q, scalars->omega_inv_scalar, &checkpoints->EAB);
    xADD(&XmY[4],
         &checkpoints->EA_two_after_eval.P,
         &checkpoints->EA_two_after_eval.Q,
         &checkpoints->EA_two_after_eval.PmQ);

    for (int i = 5; i < 8; ++i) {
        X[i] = checkpoints->EA_xy_after_eval.P;
        Y[i] = checkpoints->EA_xy_after_eval.Q;
        XmY[i] = checkpoints->EA_xy_after_eval.PmQ;
    }
}

static void
convert_tail_inputs_to52(ec_point_52t X52[8],
                         ec_point_52t Y52[8],
                         ec_point_52t XmY52[8],
                         const ec_point_t X[8],
                         const ec_point_t Y[8],
                         const ec_point_t XmY[8])
{
    for (int i = 0; i < 8; ++i) {
        ec64to52(&X52[i], &X[i]);
        ec64to52(&Y52[i], &Y[i]);
        ec64to52(&XmY52[i], &XmY[i]);
    }
}

static int
run_biscalar_tail_case(const char *case_name,
                       const scalar_encrypt_replay_checkpoints_t *checkpoints,
                       const tail_scalars_t *scalars)
{
    digit_t k[8][NWORDS_ORDER];
    digit_t l[8][NWORDS_ORDER];
    ec_point_t X[8] = { 0 };
    ec_point_t Y[8] = { 0 };
    ec_point_t XmY[8] = { 0 };
    ec_point_t scalar_R[8] = { 0 };
    ec_point_t vector_R_i = { 0 };
    ec_point_t eb_a24_64 = { 0 };
    ec_point_t eab_a24_64 = { 0 };
    ec_point_52t X52[8] = { 0 };
    ec_point_52t Y52[8] = { 0 };
    ec_point_52t XmY52[8] = { 0 };
    ec_point_52t R52[8] = { 0 };
    ec_point_52t eb_a24_52 = { 0 };
    ec_point_52t eab_a24_52 = { 0 };

    set_tail_scalar_arrays(k, l, scalars);
    build_tail_points_from_scalar_replay(X, Y, XmY, checkpoints, scalars);

    for (int i = 0; i < 4; ++i) {
        xDBLMUL(&scalar_R[i], &X[i], k[i], &Y[i], l[i], &XmY[i], &checkpoints->EB);
    }
    for (int i = 4; i < 8; ++i) {
        xDBLMUL(&scalar_R[i], &X[i], k[i], &Y[i], l[i], &XmY[i], &checkpoints->EAB);
    }

    AC_to_A24(&eb_a24_64, &checkpoints->EB);
    AC_to_A24(&eab_a24_64, &checkpoints->EAB);
    ec64to52(&eb_a24_52, &eb_a24_64);
    ec64to52(&eab_a24_52, &eab_a24_64);
    convert_tail_inputs_to52(X52, Y52, XmY52, X, Y, XmY);

    vec_biscalar_8x1w(R52,
                      X52,
                      Y52,
                      XmY52,
                      (const uint64_t *)k,
                      (const uint64_t *)l,
                      &eb_a24_52.X,
                      &eb_a24_52.Z,
                      &eab_a24_52.X,
                      &eab_a24_52.Z);

    for (int i = 0; i < 8; ++i) {
        poke_encrypt_point52_to64_canonical(&vector_R_i, &R52[i]);
        if (!poke_encrypt_projective_point_equal(&scalar_R[i], &vector_R_i)) {
            printf("BISCALAR_TAIL_CASE=%s SLOT=%d status=FAIL\n", case_name, i);
            return 0;
        }
    }

    printf("BISCALAR_TAIL_CASE=%s status=PASS\n", case_name);
    return 1;
}

int
main(int argc, char **argv)
{
    const poke_encrypt_fixture_t *fixture = poke_encrypt_fixture_get();
    scalar_encrypt_replay_checkpoints_t checkpoints = { 0 };
    poke_ct_t scalar_ct = { 0 };
    int cases = 6;

    if (argc > 1) {
        cases = atoi(argv[1]);
        if (cases < 1) {
            cases = 1;
        }
    }

    if (!scalar_encrypt_replay(&scalar_ct, &checkpoints)) {
        printf("BISCALAR_TAIL_SETUP=SCALAR_REPLAY_FAIL\n");
        return 1;
    }

    if (poke_encrypt_curve_equal(&checkpoints.EB, &checkpoints.EAB)) {
        printf("BISCALAR_TAIL_CURVE_PARAMS status=FAIL reason=EB_EQUALS_EAB\n");
        return 1;
    }
    printf("BISCALAR_TAIL_CURVE_PARAMS status=PASS count=2\n");

    for (int i = 0; i < cases; ++i) {
        uint8_t seed[32];
        tail_scalars_t scalars;
        char case_name[32];

        fill_case_seed(seed, fixture->seed, i);
        if (!derive_tail_scalars_from_seed(&scalars, seed)) {
            printf("BISCALAR_TAIL_CASE=%d status=SCALAR_DERIVE_FAIL\n", i);
            return 1;
        }

        snprintf(case_name, sizeof(case_name), "seed_%02d", i);
        if (!run_biscalar_tail_case(case_name, &checkpoints, &scalars)) {
            return 1;
        }
    }

    printf("BISCALAR_TAIL_SCALAR_CASES=%d\n", cases);
    printf("BISCALAR_TAIL_MATCH=YES\n");
    return 0;
}
