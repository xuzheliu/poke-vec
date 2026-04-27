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
compare_pair(const ec_point_t *scalar_p,
             const ec_point_t *scalar_q,
             const ec_point_52t *vector_p,
             const ec_point_52t *vector_q)
{
    ec_point_t vec_p = {0};
    ec_point_t vec_q = {0};

    poke_encrypt_point52_to64_canonical(&vec_p, vector_p);
    poke_encrypt_point52_to64_canonical(&vec_q, vector_q);

    return poke_encrypt_projective_point_equal(scalar_p, &vec_p)
        && poke_encrypt_projective_point_equal(scalar_q, &vec_q);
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
    ec_point_52t PaQ1 = {0};
    ec_point_52t PaQ2 = {0};

    ec_point_t scalar_eb_p = {0};
    ec_point_t scalar_eb_q = {0};
    ec_point_t scalar_eab_p = {0};
    ec_point_t scalar_eab_q = {0};
    ec_point_t scalar_paq_eb = {0};
    ec_point_t scalar_paq_eab = {0};

    int xmul_eb_ok;
    int xmul_eab_ok;
    int paq_eb_ok;
    int paq_eab_ok;
    poke_encrypt_stage_t first_mismatch_stage;

    if (!scalar_encrypt_replay(&(poke_ct_t){0}, &checkpoints)) {
        printf("MASK_STAGE_SETUP=FAIL\n");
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

    E0_two.P = pts[0];
    E0_two.Q = pts[1];
    E0_two.PmQ = pts[2];
    E0_xy.P = pts[3];
    E0_xy.Q = pts[4];
    E0_xy.PmQ = pts[5];
    EA_two.P = pts1[0];
    EA_two.Q = pts1[1];
    EA_two.PmQ = pts1[2];
    EA_xy.P = pts1[3];
    EA_xy.Q = pts1[4];
    EA_xy.PmQ = pts1[5];

    xMUL_4x1x1x2w(&pts[0],
                  &pts[1],
                  &pts1[0],
                  &pts1[1],
                  checkpoints.omega_scalar,
                  checkpoints.omega_inv_scalar,
                  129,
                  &EB_A24.X,
                  &EAB_A24.X,
                  &EB_A24.Z,
                  &EAB_A24.Z);

    vxadd_2x4x1x1w(&PaQ1,
                   &PaQ2,
                   &E0_two.P,
                   &E0_two.Q,
                   &E0_two.PmQ,
                   &EA_two.P,
                   &EA_two.Q,
                   &EA_two.PmQ);

    xMUL(&scalar_eb_p, &checkpoints.E0_two_after_eval.P, checkpoints.omega_scalar, &checkpoints.EB);
    xMUL(&scalar_eb_q, &checkpoints.E0_two_after_eval.Q, checkpoints.omega_inv_scalar, &checkpoints.EB);
    xMUL(&scalar_eab_p, &checkpoints.EA_two_after_eval.P, checkpoints.omega_scalar, &checkpoints.EAB);
    xMUL(&scalar_eab_q, &checkpoints.EA_two_after_eval.Q, checkpoints.omega_inv_scalar, &checkpoints.EAB);
    xADD(&scalar_paq_eb,
         &checkpoints.E0_two_after_eval.P,
         &checkpoints.E0_two_after_eval.Q,
         &checkpoints.E0_two_after_eval.PmQ);
    xADD(&scalar_paq_eab,
         &checkpoints.EA_two_after_eval.P,
         &checkpoints.EA_two_after_eval.Q,
         &checkpoints.EA_two_after_eval.PmQ);

    xmul_eb_ok = compare_pair(&scalar_eb_p, &scalar_eb_q, &pts[0], &pts[1]);
    xmul_eab_ok = compare_pair(&scalar_eab_p, &scalar_eab_q, &pts1[0], &pts1[1]);

    {
        ec_point_t paq1_64 = {0};
        ec_point_t paq2_64 = {0};
        poke_encrypt_point52_to64_canonical(&paq1_64, &PaQ1);
        poke_encrypt_point52_to64_canonical(&paq2_64, &PaQ2);
        paq_eb_ok = poke_encrypt_projective_point_equal(&scalar_paq_eb, &paq1_64);
        paq_eab_ok = poke_encrypt_projective_point_equal(&scalar_paq_eab, &paq2_64);
    }

    printf("MASK_STAGE_STATUS stage=%s status=%s\n",
           poke_encrypt_stage_name(POKE_ENCRYPT_STAGE_XMUL_EB_PQ2),
           xmul_eb_ok ? "PASS" : "FAIL");
    printf("MASK_STAGE_STATUS stage=%s status=%s\n",
           poke_encrypt_stage_name(POKE_ENCRYPT_STAGE_XMUL_EAB_PQ2),
           xmul_eab_ok ? "PASS" : "FAIL");
    printf("MASK_STAGE_STATUS stage=%s status=%s\n",
           poke_encrypt_stage_name(POKE_ENCRYPT_STAGE_PAQ_EB),
           paq_eb_ok ? "PASS" : "FAIL");
    printf("MASK_STAGE_STATUS stage=%s status=%s\n",
           poke_encrypt_stage_name(POKE_ENCRYPT_STAGE_PAQ_EAB),
           paq_eab_ok ? "PASS" : "FAIL");

    if (!xmul_eb_ok) {
        first_mismatch_stage = POKE_ENCRYPT_STAGE_XMUL_EB_PQ2;
    } else if (!xmul_eab_ok) {
        first_mismatch_stage = POKE_ENCRYPT_STAGE_XMUL_EAB_PQ2;
    } else if (!paq_eb_ok) {
        first_mismatch_stage = POKE_ENCRYPT_STAGE_PAQ_EB;
    } else if (!paq_eab_ok) {
        first_mismatch_stage = POKE_ENCRYPT_STAGE_PAQ_EAB;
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
