#include <stdio.h>

#include <curve.h>

#include "poke-encrypt-comparison.h"

#define main poke_encrypt_fixture_embedded_main
#include "poke-encrypt-fixture.c"
#undef main

#define main poke_encrypt_comparison_embedded_main
#include "poke-encrypt-comparison.c"
#undef main

typedef enum lane_decouple_mode_t {
    LANE_DECOUPLE_MODE_E0_E0 = 0,
    LANE_DECOUPLE_MODE_EA_EA,
    LANE_DECOUPLE_MODE_E0_EA
} lane_decouple_mode_t;

typedef struct lane_mode_result_t {
    int lane_ok[2];
} lane_mode_result_t;

static lane_mode_result_t
run_lane_mode(lane_decouple_mode_t mode,
              const poke_encrypt_fixture_t *fixture,
              const scalar_encrypt_replay_checkpoints_t *checkpoints,
              const ec_point_t *scalar_k_e0,
              const ec_point_t *scalar_k_ea)
{
    lane_mode_result_t result = {{0, 0}};

    ec_basis_52t E0_three = {0};
    ec_basis_52t E0_three_dup = {0};
    ec_basis_52t EA_three = {0};
    ec_basis_52t EA_three_dup = {0};
    ec_curve_t E0_64;
    ec_curve_52t E0 = {0};
    ec_curve_52t EA = {0};
    fp2_52t E0_A_dup = {0};
    fp2_52t EA_A_dup = {0};
    ec_point_52t vec_lane0_52 = {0};
    ec_point_52t vec_lane1_52 = {0};

    const ec_basis_52t *lane0_basis = NULL;
    const ec_basis_52t *lane1_basis = NULL;
    fp2_52t *lane0_curve_a = NULL;
    fp2_52t *lane1_curve_a = NULL;
    const ec_point_t *lane0_scalar = NULL;
    const ec_point_t *lane1_scalar = NULL;
    const char *lane0_payload_label = NULL;
    const char *lane1_payload_label = NULL;
    const char *mode_name = NULL;

    ec_point_t vector_lane0 = {0};
    ec_point_t vector_lane1 = {0};

    E0_64 = CURVE_E0;
    AC_to_A24(&E0_64.A24, &E0_64);

    mp_64to52(&E0.A.re, &E0_64.A.re);
    mp_64to52(&E0.A.im, &E0_64.A.im);
    mp_64to52(&E0.C.re, &E0_64.C.re);
    mp_64to52(&E0.C.im, &E0_64.C.im);
    ec64to52(&E0.A24, &E0_64.A24);
    E0.is_A24_computed_and_normalized = true;

    mp_64to52(&EA.A.re, &fixture->pk.EA.A.re);
    mp_64to52(&EA.A.im, &fixture->pk.EA.A.im);
    mp_64to52(&EA.C.re, &fixture->pk.EA.C.re);
    mp_64to52(&EA.C.im, &fixture->pk.EA.C.im);
    ec64to52(&EA.A24, &fixture->pk.EA.A24);
    EA.is_A24_computed_and_normalized = fixture->pk.EA.is_A24_computed_and_normalized;

    ec64to52(&E0_three.P, &BASIS_THREE.P);
    ec64to52(&E0_three.Q, &BASIS_THREE.Q);
    ec64to52(&E0_three.PmQ, &BASIS_THREE.PmQ);
    E0_three_dup = E0_three;

    ec64to52(&EA_three.P, &fixture->pk.PQ3.P);
    ec64to52(&EA_three.Q, &fixture->pk.PQ3.Q);
    ec64to52(&EA_three.PmQ, &fixture->pk.PQ3.PmQ);
    EA_three_dup = EA_three;
    E0_A_dup = E0.A;
    EA_A_dup = EA.A;

    switch (mode) {
    case LANE_DECOUPLE_MODE_E0_E0:
        mode_name = "E0_E0";
        lane0_basis = &E0_three;
        lane1_basis = &E0_three_dup;
        lane0_curve_a = &E0.A;
        lane1_curve_a = &E0_A_dup;
        lane0_scalar = scalar_k_e0;
        lane1_scalar = scalar_k_e0;
        lane0_payload_label = "E0";
        lane1_payload_label = "E0";
        break;
    case LANE_DECOUPLE_MODE_EA_EA:
        mode_name = "EA_EA";
        lane0_basis = &EA_three;
        lane1_basis = &EA_three_dup;
        lane0_curve_a = &EA.A;
        lane1_curve_a = &EA_A_dup;
        lane0_scalar = scalar_k_ea;
        lane1_scalar = scalar_k_ea;
        lane0_payload_label = "EA";
        lane1_payload_label = "EA";
        break;
    case LANE_DECOUPLE_MODE_E0_EA:
        mode_name = "E0_EA";
        lane0_basis = &E0_three;
        lane1_basis = &EA_three;
        lane0_curve_a = &E0.A;
        lane1_curve_a = &EA.A;
        lane0_scalar = scalar_k_e0;
        lane1_scalar = scalar_k_ea;
        lane0_payload_label = "E0";
        lane1_payload_label = "EA";
        break;
    }

    ladder3pt_2x4x1x1w(&vec_lane0_52,
                       &vec_lane1_52,
                       &lane0_basis->P,
                       &lane0_basis->Q,
                       &lane0_basis->PmQ,
                       &lane1_basis->P,
                       &lane1_basis->Q,
                       &lane1_basis->PmQ,
                       lane0_curve_a,
                       lane1_curve_a,
                       checkpoints->beta_scalar,
                       260);

    poke_encrypt_point52_to64_canonical(&vector_lane0, &vec_lane0_52);
    poke_encrypt_point52_to64_canonical(&vector_lane1, &vec_lane1_52);

    result.lane_ok[0] = poke_encrypt_projective_point_equal(lane0_scalar, &vector_lane0);
    result.lane_ok[1] = poke_encrypt_projective_point_equal(lane1_scalar, &vector_lane1);

    printf("LANE_DECOUPLE_MODE=%s\n", mode_name);
    printf("LANE_DECOUPLE_LANE mode=%s lane=0 input=%s status=%s\n",
           mode_name,
           lane0_payload_label,
           result.lane_ok[0] ? "PASS" : "FAIL");
    printf("LANE_DECOUPLE_LANE mode=%s lane=1 input=%s status=%s\n",
           mode_name,
           lane1_payload_label,
           result.lane_ok[1] ? "PASS" : "FAIL");

    return result;
}

int
main(void)
{
    const poke_encrypt_fixture_t *fixture = poke_encrypt_fixture_get();
    scalar_encrypt_replay_checkpoints_t checkpoints = {0};

    digit_t one_scalar[NWORDS_ORDER] = {1};
    ec_curve_t E0_64;
    ec_point_t scalar_k_e0 = {0};
    ec_point_t scalar_k_ea = {0};

    lane_mode_result_t mode_e0_e0;
    lane_mode_result_t mode_ea_ea;
    lane_mode_result_t mode_e0_ea;

    int mixed_ea_fail;
    int ea_intrinsic_fail;
    int cross_lane_coupling;

    if (!scalar_encrypt_replay(&(poke_ct_t){0}, &checkpoints)) {
        printf("LANE_DECOUPLE_SETUP=FAIL\n");
        printf("LANE_DECOUPLE_RESULT=NO_CROSS_LANE_COUPLING\n");
        return 1;
    }

    E0_64 = CURVE_E0;
    AC_to_A24(&E0_64.A24, &E0_64);

    xDBLMUL(&scalar_k_e0,
            &BASIS_THREE.P,
            one_scalar,
            &BASIS_THREE.Q,
            checkpoints.beta_scalar,
            &BASIS_THREE.PmQ,
            &E0_64);
    xDBLMUL(&scalar_k_ea,
            &fixture->pk.PQ3.P,
            one_scalar,
            &fixture->pk.PQ3.Q,
            checkpoints.beta_scalar,
            &fixture->pk.PQ3.PmQ,
            &fixture->pk.EA);

    mode_e0_e0 = run_lane_mode(LANE_DECOUPLE_MODE_E0_E0, fixture, &checkpoints, &scalar_k_e0, &scalar_k_e0);
    mode_ea_ea = run_lane_mode(LANE_DECOUPLE_MODE_EA_EA, fixture, &checkpoints, &scalar_k_e0, &scalar_k_ea);
    mode_e0_ea = run_lane_mode(LANE_DECOUPLE_MODE_E0_EA, fixture, &checkpoints, &scalar_k_e0, &scalar_k_ea);

    mixed_ea_fail = !mode_e0_ea.lane_ok[1];
    ea_intrinsic_fail = !mode_ea_ea.lane_ok[0] || !mode_ea_ea.lane_ok[1];
    cross_lane_coupling = mixed_ea_fail && !ea_intrinsic_fail;

    printf("LANE_DECOUPLE_ANALYSIS e0_e0=%s ea_ea=%s mixed_e0=%s mixed_ea=%s\n",
           (mode_e0_e0.lane_ok[0] && mode_e0_e0.lane_ok[1]) ? "PASS" : "FAIL",
           (mode_ea_ea.lane_ok[0] && mode_ea_ea.lane_ok[1]) ? "PASS" : "FAIL",
           mode_e0_ea.lane_ok[0] ? "PASS" : "FAIL",
           mode_e0_ea.lane_ok[1] ? "PASS" : "FAIL");
    printf("LANE_DECOUPLE_RESULT=%s\n",
           cross_lane_coupling ? "CROSS_LANE_COUPLING" : "NO_CROSS_LANE_COUPLING");

    return 0;
}
