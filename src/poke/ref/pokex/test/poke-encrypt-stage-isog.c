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

static int
compare_basis(const ec_basis_t *scalar_basis, const ec_point_52t *vector_pts)
{
    ec_point_t vec_p = {0};
    ec_point_t vec_q = {0};
    ec_point_t vec_pmq = {0};

    poke_encrypt_point52_to64_canonical(&vec_p, &vector_pts[0]);
    poke_encrypt_point52_to64_canonical(&vec_q, &vector_pts[1]);
    poke_encrypt_point52_to64_canonical(&vec_pmq, &vector_pts[2]);

    return poke_encrypt_projective_point_equal(&scalar_basis->P, &vec_p)
        && poke_encrypt_projective_point_equal(&scalar_basis->Q, &vec_q)
        && poke_encrypt_projective_point_equal(&scalar_basis->PmQ, &vec_pmq);
}

int
main(void)
{
    const poke_encrypt_fixture_t *fixture = poke_encrypt_fixture_get();
    scalar_encrypt_replay_checkpoints_t checkpoints = {0};

    digit_t one_scalar[NWORDS_ORDER] = {1};

    ec_basis_52t E0_two = {0};
    ec_basis_52t E0_xy = {0};
    ec_basis_52t EA_two = {0};
    ec_basis_52t EA_xy = {0};
    ec_basis_52t E0_three = {0};
    ec_basis_52t EA_three = {0};
    ec_curve_t E0_64;
    ec_curve_52t E0 = {0};
    ec_curve_52t EA = {0};
    ec_point_52t vec_k1_52 = {0};
    ec_point_52t vec_k2_52 = {0};

    ec_point_52t pts[6] = {0};
    ec_point_52t pts1[6] = {0};
    ec_point_52t EB_A24 = {0};
    ec_point_52t EAB_A24 = {0};

    ec_curve_t vector_eb_curve = {0};
    ec_curve_t vector_eab_curve = {0};

    int eb_curve_ok;
    int eab_curve_ok;
    int eb_points_ok;
    int eab_points_ok;
    poke_encrypt_stage_t first_mismatch_stage;

    if (!scalar_encrypt_replay(&(poke_ct_t){0}, &checkpoints)) {
        printf("ISOG_STAGE_SETUP=FAIL\n");
        printf("FIRST_MISMATCH_STAGE=NONE\n");
        return 1;
    }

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

    ec64to52(&E0_two.P, &BASIS_EVEN.P);
    ec64to52(&E0_two.Q, &BASIS_EVEN.Q);
    ec64to52(&E0_two.PmQ, &BASIS_EVEN.PmQ);
    ec64to52(&E0_xy.P, &BASIS_C.P);
    ec64to52(&E0_xy.Q, &BASIS_C.Q);
    ec64to52(&E0_xy.PmQ, &BASIS_C.PmQ);
    ec64to52(&EA_two.P, &fixture->pk.PQ2.P);
    ec64to52(&EA_two.Q, &fixture->pk.PQ2.Q);
    ec64to52(&EA_two.PmQ, &fixture->pk.PQ2.PmQ);
    ec64to52(&EA_xy.P, &fixture->pk.PQxy.P);
    ec64to52(&EA_xy.Q, &fixture->pk.PQxy.Q);
    ec64to52(&EA_xy.PmQ, &fixture->pk.PQxy.PmQ);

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

    pts[0] = E0_two.P;
    pts[1] = E0_two.Q;
    pts[2] = E0_two.PmQ;
    pts[3] = E0_xy.P;
    pts[4] = E0_xy.Q;
    pts[5] = E0_xy.PmQ;

    pts1[0] = EA_two.P;
    pts1[1] = EA_two.Q;
    pts1[2] = EA_two.PmQ;
    pts1[3] = EA_xy.P;
    pts1[4] = EA_xy.Q;
    pts1[5] = EA_xy.PmQ;

    EB_A24 = E0.A24;
    EAB_A24 = EA.A24;
    vec_3isog(&vec_k1_52, &EB_A24, pts, 164);
    vec_3isog(&vec_k2_52, &EAB_A24, pts1, 164);

    poke_encrypt_curve_a24_52_to64_canonical(&vector_eb_curve, &EB_A24);
    poke_encrypt_curve_a24_52_to64_canonical(&vector_eab_curve, &EAB_A24);

    eb_curve_ok = poke_encrypt_curve_equal(&checkpoints.EB, &vector_eb_curve);
    eab_curve_ok = poke_encrypt_curve_equal(&checkpoints.EAB, &vector_eab_curve);

    eb_points_ok = compare_basis(&checkpoints.E0_two_after_eval, &pts[0])
        && compare_basis(&checkpoints.E0_xy_after_eval, &pts[3]);
    eab_points_ok = compare_basis(&checkpoints.EA_two_after_eval, &pts1[0])
        && compare_basis(&checkpoints.EA_xy_after_eval, &pts1[3]);

    printf("ISOG_STAGE_STATUS stage=%s status=%s\n",
           poke_encrypt_stage_name(POKE_ENCRYPT_STAGE_ISOG_EB_CURVE),
           eb_curve_ok ? "PASS" : "FAIL");
    printf("ISOG_STAGE_STATUS stage=%s status=%s\n",
           poke_encrypt_stage_name(POKE_ENCRYPT_STAGE_ISOG_EAB_CURVE),
           eab_curve_ok ? "PASS" : "FAIL");
    printf("ISOG_STAGE_STATUS stage=%s status=%s\n",
           poke_encrypt_stage_name(POKE_ENCRYPT_STAGE_ISOG_EB_POINTS),
           eb_points_ok ? "PASS" : "FAIL");
    printf("ISOG_STAGE_STATUS stage=%s status=%s\n",
           poke_encrypt_stage_name(POKE_ENCRYPT_STAGE_ISOG_EAB_POINTS),
           eab_points_ok ? "PASS" : "FAIL");

    if (!eb_curve_ok) {
        first_mismatch_stage = POKE_ENCRYPT_STAGE_ISOG_EB_CURVE;
    } else if (!eab_curve_ok) {
        first_mismatch_stage = POKE_ENCRYPT_STAGE_ISOG_EAB_CURVE;
    } else if (!eb_points_ok) {
        first_mismatch_stage = POKE_ENCRYPT_STAGE_ISOG_EB_POINTS;
    } else if (!eab_points_ok) {
        first_mismatch_stage = POKE_ENCRYPT_STAGE_ISOG_EAB_POINTS;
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
