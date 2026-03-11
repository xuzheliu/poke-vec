#include <stdio.h>

#include <curve.h>

#include "poke-encrypt-comparison.h"

#define main poke_encrypt_fixture_embedded_main
#include "poke-encrypt-fixture.c"
#undef main

#define main poke_encrypt_comparison_embedded_main
#include "poke-encrypt-comparison.c"
#undef main

typedef struct lane_swap_mode_result_t {
    int lane_ok[2];
} lane_swap_mode_result_t;

static lane_swap_mode_result_t
run_lane_swap_mode(const char *mode_name,
                   int swap_payloads,
                   const poke_encrypt_fixture_t *fixture,
                   const scalar_encrypt_replay_checkpoints_t *checkpoints,
                   const ec_point_t *scalar_k_e0,
                   const ec_point_t *scalar_k_ea)
{
    lane_swap_mode_result_t result = {{0, 0}};

    ec_basis_52t E0_three = {0};
    ec_basis_52t EA_three = {0};
    ec_curve_t E0_64;
    ec_curve_52t E0 = {0};
    ec_curve_52t EA = {0};
    ec_point_52t vec_lane0_52 = {0};
    ec_point_52t vec_lane1_52 = {0};

    const ec_basis_52t *lane0_basis;
    const ec_basis_52t *lane1_basis;
    fp2_52t *lane0_curve_a;
    fp2_52t *lane1_curve_a;
    const ec_point_t *lane0_scalar;
    const ec_point_t *lane1_scalar;
    const char *lane0_payload_label;
    const char *lane1_payload_label;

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

    ec64to52(&EA_three.P, &fixture->pk.PQ3.P);
    ec64to52(&EA_three.Q, &fixture->pk.PQ3.Q);
    ec64to52(&EA_three.PmQ, &fixture->pk.PQ3.PmQ);

    if (!swap_payloads) {
        lane0_basis = &E0_three;
        lane1_basis = &EA_three;
        lane0_curve_a = &E0.A;
        lane1_curve_a = &EA.A;
        lane0_scalar = scalar_k_e0;
        lane1_scalar = scalar_k_ea;
        lane0_payload_label = "E0";
        lane1_payload_label = "EA";
    } else {
        lane0_basis = &EA_three;
        lane1_basis = &E0_three;
        lane0_curve_a = &EA.A;
        lane1_curve_a = &E0.A;
        lane0_scalar = scalar_k_ea;
        lane1_scalar = scalar_k_e0;
        lane0_payload_label = "EA";
        lane1_payload_label = "E0";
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

    printf("LANE_SWAP_MODE mode=%s lane=0 payload=%s status=%s\n",
           mode_name,
           lane0_payload_label,
           result.lane_ok[0] ? "PASS" : "FAIL");
    printf("LANE_SWAP_MODE mode=%s lane=1 payload=%s status=%s\n",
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

    lane_swap_mode_result_t mode_a;
    lane_swap_mode_result_t mode_b;

    int lane_index_score;
    int ea_data_score;

    if (!scalar_encrypt_replay(&(poke_ct_t){0}, &checkpoints)) {
        printf("LANE_SWAP_SETUP=FAIL\n");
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

    mode_a = run_lane_swap_mode("A", 0, fixture, &checkpoints, &scalar_k_e0, &scalar_k_ea);
    mode_b = run_lane_swap_mode("B", 1, fixture, &checkpoints, &scalar_k_e0, &scalar_k_ea);

    lane_index_score = 0;
    if (mode_a.lane_ok[0] == mode_b.lane_ok[0]) {
        lane_index_score++;
    }
    if (mode_a.lane_ok[1] == mode_b.lane_ok[1]) {
        lane_index_score++;
    }

    ea_data_score = 0;
    if (mode_a.lane_ok[0] == mode_b.lane_ok[1]) {
        ea_data_score++;
    }
    if (mode_a.lane_ok[1] == mode_b.lane_ok[0]) {
        ea_data_score++;
    }

    if (ea_data_score > lane_index_score) {
        printf("LANE_SWAP_RESULT=FOLLOWS_EA_DATA\n");
        printf("LANE_SWAP_HYPOTHESIS=CALL_ORDER_HYPOTHESIS_DOWNGRADED\n");
    } else {
        printf("LANE_SWAP_RESULT=FOLLOWS_LANE_INDEX\n");
        printf("LANE_SWAP_HYPOTHESIS=CALL_ORDER_PACKING_STILL_VIABLE\n");
    }

    return 0;
}
