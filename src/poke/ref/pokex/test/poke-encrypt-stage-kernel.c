#include <stdio.h>
#include <string.h>

#include <curve.h>
#include <torsion_constants.h>

#include "poke-encrypt-comparison.h"

#define main poke_encrypt_fixture_embedded_main
#include "poke-encrypt-fixture.c"
#undef main

#define main poke_encrypt_comparison_embedded_main
#include "poke-encrypt-comparison.c"
#undef main

static void
print_lane_mismatch(poke_encrypt_stage_t stage,
                    const char *kernel_name,
                    int lane,
                    const ec_point_t *scalar_point,
                    const ec_point_t *vector_point)
{
    printf("KERNEL_LANE_MISMATCH stage=%s lane=%d kernel=%s\n",
           poke_encrypt_stage_name(stage),
           lane,
           kernel_name);
    printf("KERNEL_LANE_MISMATCH_DETAIL scalar_x_re0=0x%016llx scalar_z_re0=0x%016llx vector_x_re0=0x%016llx vector_z_re0=0x%016llx\n",
           (unsigned long long)scalar_point->x.re[0],
           (unsigned long long)scalar_point->z.re[0],
           (unsigned long long)vector_point->x.re[0],
           (unsigned long long)vector_point->z.re[0]);
}

int
main(void)
{
    const poke_encrypt_fixture_t *fixture = poke_encrypt_fixture_get();
    scalar_encrypt_replay_checkpoints_t checkpoints = {0};

    digit_t one_scalar[NWORDS_ORDER] = {1};

    ec_point_t scalar_k1 = {0};
    ec_point_t scalar_k2 = {0};
    ec_point_t vector_k1 = {0};
    ec_point_t vector_k2 = {0};

    ec_basis_52t E0_three = {0};
    ec_basis_52t EA_three = {0};
    ec_curve_t E0_64;
    ec_curve_52t E0 = {0};
    ec_curve_52t EA = {0};
    ec_point_52t vec_k1_52 = {0};
    ec_point_52t vec_k2_52 = {0};

    printf("CONTRACT_STATUS=NORMALIZED_A_OVER_C\n");

    int kernel_e0_ok;
    int kernel_ea_ok;
    poke_encrypt_stage_t first_mismatch_stage;

    if (!scalar_encrypt_replay(&(poke_ct_t){0}, &checkpoints)) {
        printf("KERNEL_STAGE_SETUP=FAIL\n");
        printf("FIRST_MISMATCH_STAGE=NONE\n");
        return 1;
    }

    E0_64 = CURVE_E0;
    AC_to_A24(&E0_64.A24, &E0_64);

    xDBLMUL(&scalar_k1,
            &BASIS_THREE.P,
            one_scalar,
            &BASIS_THREE.Q,
            checkpoints.beta_scalar,
            &BASIS_THREE.PmQ,
            &E0_64);
    xDBLMUL(&scalar_k2,
            &fixture->pk.PQ3.P,
            one_scalar,
            &fixture->pk.PQ3.Q,
            checkpoints.beta_scalar,
            &fixture->pk.PQ3.PmQ,
            &fixture->pk.EA);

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

    ladder3pt_2x4x1x1w(&vec_k1_52,
                       &vec_k2_52,
                       &E0_three.P,
                       &E0_three.Q,
                       &E0_three.PmQ,
                       &EA_three.P,
                       &EA_three.Q,
                       &EA_three.PmQ,
                       &E0.A,
                       &EA.A,
                       checkpoints.beta_scalar,
                       260);

    poke_encrypt_point52_to64_canonical(&vector_k1, &vec_k1_52);
    poke_encrypt_point52_to64_canonical(&vector_k2, &vec_k2_52);

    kernel_e0_ok = poke_encrypt_projective_point_equal(&scalar_k1, &vector_k1);
    kernel_ea_ok = poke_encrypt_projective_point_equal(&scalar_k2, &vector_k2);

    printf("KERNEL_STAGE_STATUS stage=%s status=%s\n",
           poke_encrypt_stage_name(POKE_ENCRYPT_STAGE_KERNEL_E0),
           kernel_e0_ok ? "PASS" : "FAIL");
    printf("KERNEL_STAGE_STATUS stage=%s status=%s\n",
           poke_encrypt_stage_name(POKE_ENCRYPT_STAGE_KERNEL_EA),
           kernel_ea_ok ? "PASS" : "FAIL");

    if (!kernel_e0_ok) {
        print_lane_mismatch(POKE_ENCRYPT_STAGE_KERNEL_E0, "K1", 0, &scalar_k1, &vector_k1);
    }
    if (!kernel_ea_ok) {
        print_lane_mismatch(POKE_ENCRYPT_STAGE_KERNEL_EA, "K2", 1, &scalar_k2, &vector_k2);
    }

    if (!kernel_e0_ok) {
        first_mismatch_stage = POKE_ENCRYPT_STAGE_KERNEL_E0;
    } else if (!kernel_ea_ok) {
        first_mismatch_stage = POKE_ENCRYPT_STAGE_KERNEL_EA;
    } else {
        first_mismatch_stage = POKE_ENCRYPT_STAGE_COUNT;
    }

    if (first_mismatch_stage == POKE_ENCRYPT_STAGE_COUNT) {
        printf("FIRST_MISMATCH_STAGE=NONE\n");
    } else {
        printf("FIRST_MISMATCH_STAGE=%s\n", poke_encrypt_stage_name(first_mismatch_stage));
    }

    return 0;
}
