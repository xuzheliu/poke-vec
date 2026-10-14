#include "poke.h"
#include "poke-encrypt-vec-fixtures.h"
#include <curve_extras.h>
#include <endomorphism_action.h>
#include <torsion_constants.h>
#include <stdio.h>
#include <string.h>
#include <curve.h>

static void
init_layout_fixture(poke_encrypt_vec_fixture_t *fixture)
{
    ec_curve_t curve = CURVE_E0;
    ec_point_t a24;
    ec_point_t pts64[6], pts_mixed[6];

    memset(fixture, 0, sizeof(*fixture));

    pts64[0] = BASIS_EVEN.P;
    pts64[1] = BASIS_EVEN.Q;
    pts64[2] = BASIS_EVEN.PmQ;
    pts64[3] = BASIS_THREE.P;
    pts64[4] = BASIS_THREE.Q;
    pts64[5] = BASIS_THREE.PmQ;

    pts_mixed[0] = BASIS_C.P;
    pts_mixed[1] = BASIS_C.Q;
    pts_mixed[2] = BASIS_C.PmQ;
    pts_mixed[3] = BASIS_EVEN.P;
    pts_mixed[4] = BASIS_EVEN.Q;
    pts_mixed[5] = BASIS_EVEN.PmQ;

    for (int i = 0; i < 6; i++) {
        ec64to51(&fixture->pts[i], &pts64[i]);
        ec64to51(&fixture->pts1[i], &pts_mixed[i]);
    }

    AC_to_A24(&a24, &curve);
    ec64to51(&fixture->EB_A24, &a24);
    ec64to51(&fixture->EAB_A24, &a24);

    fixture->omega_scalar[0] = 0x1D;
    fixture->omega_inv_scalar[0] = 0x25;

    fixture->mask_xy_scalar[0][0] = 0x03;
    fixture->mask_xy_scalar[1][0] = 0x09;
    fixture->mask_xy_scalar[2][0] = 0x0D;
    fixture->mask_xy_scalar[3][0] = 0x11;
    fixture->mask_xy_scalar[4][0] = 0x15;
    fixture->mask_xy_scalar[5][0] = 0x19;
}

static int
run_layout_test_once(void)
{
    poke_encrypt_vec_fixture_t fixture;
    ec_point_t pristine_pts[6], pristine_pts1[6];
    ec_point_51t pts[6], pts1[6], PaQ1, PaQ2;
    ec_point_51t X[8], Y[8], XmY[8], R[8];
    ec_point_t scalar_paq1, scalar_paq2, scalar_r[8], vec_lane;
    digit_t k[8][NWORDS_ORDER], l[8][NWORDS_ORDER];

    init_layout_fixture(&fixture);

    for (int i = 0; i < 6; i++) {
        copy_ec_point_51t_local(&pts[i], &fixture.pts[i]);
        copy_ec_point_51t_local(&pts1[i], &fixture.pts1[i]);
        ec51to64(&pristine_pts[i], &fixture.pts[i]);
        ec51to64(&pristine_pts1[i], &fixture.pts1[i]);
    }

    vxadd_2x4x1x1w(&PaQ1, &PaQ2, &pts[0], &pts[1], &pts[2], &pts1[0], &pts1[1], &pts1[2]);

    X[0] = pts[0];
    Y[0] = pts[1];
    XmY[0] = PaQ1;
    X[1] = pts[3];
    Y[1] = pts[4];
    XmY[1] = pts[5];
    X[2] = pts[3];
    Y[2] = pts[4];
    XmY[2] = pts[5];
    X[3] = pts[3];
    Y[3] = pts[4];
    XmY[3] = pts[5];
    X[4] = pts1[0];
    Y[4] = pts1[1];
    XmY[4] = PaQ2;
    X[5] = pts1[3];
    Y[5] = pts1[4];
    XmY[5] = pts1[5];
    X[6] = pts1[3];
    Y[6] = pts1[4];
    XmY[6] = pts1[5];
    X[7] = pts1[3];
    Y[7] = pts1[4];
    XmY[7] = pts1[5];

    memset(k, 0, sizeof(k));
    memset(l, 0, sizeof(l));
    memcpy(k[0], fixture.omega_scalar, sizeof(k[0]));
    memcpy(l[0], fixture.omega_inv_scalar, sizeof(l[0]));
    memcpy(k[4], fixture.omega_scalar, sizeof(k[4]));
    memcpy(l[4], fixture.omega_inv_scalar, sizeof(l[4]));
    for (int i = 0; i < 3; i++) {
        memcpy(k[1 + i], fixture.mask_xy_scalar[2 * i], sizeof(k[1 + i]));
        memcpy(l[1 + i], fixture.mask_xy_scalar[2 * i + 1], sizeof(l[1 + i]));
        memcpy(k[5 + i], fixture.mask_xy_scalar[2 * i], sizeof(k[5 + i]));
        memcpy(l[5 + i], fixture.mask_xy_scalar[2 * i + 1], sizeof(l[5 + i]));
    }

    vec_biscalar_8x1w(R,
                      X,
                      Y,
                      XmY,
                      (const uint64_t *)k,
                      (const uint64_t *)l,
                      &fixture.EB_A24.X,
                      &fixture.EB_A24.Z,
                      POWER_OF_2 - 2,
                      &fixture.EAB_A24.X,
                      &fixture.EAB_A24.Z);

    if (!scalar_tail_replay(&fixture,
                            pristine_pts,
                            pristine_pts1,
                            &scalar_paq1,
                            &scalar_paq2,
                            scalar_r)) {
        printf("FAIL: scalar replay setup failed\n");
        return 1;
    }

    for (int i = 0; i < 8; i++) {
        ec51to64(&vec_lane, &R[i]);
        if (!projective_point_equal(&vec_lane, &scalar_r[i])) {
            printf("FAIL: lane %d mismatch against scalar xDBLMUL replay\n", i);
            return 1;
        }
    }

    return 0;
}

int
poke_encrypt_layout_test(void)
{
    int rc = run_layout_test_once();

    if (rc == 0) {
        printf("PASS: poke encrypt vec layout matches scalar replay\n");
    }

    return rc;
}




static const digit_t FIXTURE_BETA[NWORDS_ORDER] = { 0x15, 0, 0, 0, 0, 0, 0 };
static const digit_t FIXTURE_OMEGA[NWORDS_ORDER] = { 0x33, 0, 0, 0, 0, 0, 0 };
static const digit_t FIXTURE_OMEGA_INV[NWORDS_ORDER] = { 0x11, 0, 0, 0, 0, 0, 0 };

static const digit_t FIXTURE_MASK_XY[6][NWORDS_ORDER] = {
    { 0x03, 0, 0, 0, 0, 0, 0 },
    { 0x05, 0, 0, 0, 0, 0, 0 },
    { 0x07, 0, 0, 0, 0, 0, 0 },
    { 0x09, 0, 0, 0, 0, 0, 0 },
    { 0x0b, 0, 0, 0, 0, 0, 0 },
    { 0x0d, 0, 0, 0, 0, 0, 0 },
};

static int
basis_equal_local(const ec_basis_t *a, const ec_basis_t *b)
{
    return projective_point_equal(&a->P, &b->P)
        && projective_point_equal(&a->Q, &b->Q)
        && projective_point_equal(&a->PmQ, &b->PmQ);
}

static int
point64_all_zero_local(const ec_point_t *p)
{
    return fp2_is_zero(&p->x) && fp2_is_zero(&p->z);
}

static void
report_tail_zero_status(const ec_point_51t R_vec[8],
                        const poke_ct_t *ct,
                        const ec_basis_t *EAB_xy)
{
    static const char *labels[8] = {
        "ct->PQ2_B.PmQ",
        "ct->PQxy_B.P",
        "ct->PQxy_B.Q",
        "ct->PQxy_B.PmQ",
        "ct->PQ2_AB.PmQ",
        "EAB_xy.P",
        "EAB_xy.Q",
        "EAB_xy.PmQ",
    };
    const ec_point_t *mapped_points[8] = {
        &ct->PQ2_B.PmQ,
        &ct->PQxy_B.P,
        &ct->PQxy_B.Q,
        &ct->PQxy_B.PmQ,
        &ct->PQ2_AB.PmQ,
        &EAB_xy->P,
        &EAB_xy->Q,
        &EAB_xy->PmQ,
    };

    printf("TAIL_ZERO_STATUS_BEGIN\n");
    for (int i = 0; i < 8; ++i) {
        ec_point_t r64;
        int r_is_zero;
        int mapped_is_zero;

        ec51to64(&r64, &R_vec[i]);
        r_is_zero = point64_all_zero_local(&r64);
        mapped_is_zero = point64_all_zero_local(mapped_points[i]);

        printf("R[%d]=%s ; %s=%s\n",
               i,
               r_is_zero ? "ZERO" : "NONZERO",
               labels[i],
               mapped_is_zero ? "ZERO" : "NONZERO");
    }
    printf("TAIL_ZERO_STATUS_END\n");
}

static int
compare_tail_slots_against_oracle(const ec_point_51t R_vec[8],
                                  const ec_point_t R_oracle[8])
{
    int pass = 1;
    ec_point_t converted;

    for (int i = 0; i < 8; ++i) {
        ec51to64(&converted, &R_vec[i]);
        if (!projective_point_equal(&converted, &R_oracle[i])) {
            printf("FAIL: R[%d] mismatch against scalar oracle\n", i);
            pass = 0;
        }
    }

    return pass;
}

static int
validate_production_tail_mapping(const poke_ct_t *ct,
                                 const ec_basis_t *EAB_xy,
                                 const ec_point_51t pts_vec[6],
                                 const ec_point_51t pts1_vec[6],
                                 const ec_point_51t R_vec[8])
{
    int pass = 1;
    ec_point_t expected;

    ec51to64(&expected, &pts_vec[0]);
    if (!projective_point_equal(&ct->PQ2_B.P, &expected)) {
        printf("FAIL: production mapping mismatch ct->PQ2_B.P\n");
        pass = 0;
    }
    ec51to64(&expected, &pts_vec[1]);
    if (!projective_point_equal(&ct->PQ2_B.Q, &expected)) {
        printf("FAIL: production mapping mismatch ct->PQ2_B.Q\n");
        pass = 0;
    }
    ec51to64(&expected, &pts1_vec[0]);
    if (!projective_point_equal(&ct->PQ2_AB.P, &expected)) {
        printf("FAIL: production mapping mismatch ct->PQ2_AB.P\n");
        pass = 0;
    }
    ec51to64(&expected, &pts1_vec[1]);
    if (!projective_point_equal(&ct->PQ2_AB.Q, &expected)) {
        printf("FAIL: production mapping mismatch ct->PQ2_AB.Q\n");
        pass = 0;
    }

    ec51to64(&expected, &R_vec[0]);
    if (!projective_point_equal(&ct->PQ2_B.PmQ, &expected)) {
        printf("FAIL: production mapping mismatch ct->PQ2_B.PmQ\n");
        pass = 0;
    }
    ec51to64(&expected, &R_vec[1]);
    if (!projective_point_equal(&ct->PQxy_B.P, &expected)) {
        printf("FAIL: production mapping mismatch ct->PQxy_B.P\n");
        pass = 0;
    }
    ec51to64(&expected, &R_vec[2]);
    if (!projective_point_equal(&ct->PQxy_B.Q, &expected)) {
        printf("FAIL: production mapping mismatch ct->PQxy_B.Q\n");
        pass = 0;
    }
    ec51to64(&expected, &R_vec[3]);
    if (!projective_point_equal(&ct->PQxy_B.PmQ, &expected)) {
        printf("FAIL: production mapping mismatch ct->PQxy_B.PmQ\n");
        pass = 0;
    }
    ec51to64(&expected, &R_vec[4]);
    if (!projective_point_equal(&ct->PQ2_AB.PmQ, &expected)) {
        printf("FAIL: production mapping mismatch ct->PQ2_AB.PmQ\n");
        pass = 0;
    }
    ec51to64(&expected, &R_vec[5]);
    if (!projective_point_equal(&EAB_xy->P, &expected)) {
        printf("FAIL: production mapping mismatch EAB_xy.P\n");
        pass = 0;
    }
    ec51to64(&expected, &R_vec[6]);
    if (!projective_point_equal(&EAB_xy->Q, &expected)) {
        printf("FAIL: production mapping mismatch EAB_xy.Q\n");
        pass = 0;
    }
    ec51to64(&expected, &R_vec[7]);
    if (!projective_point_equal(&EAB_xy->PmQ, &expected)) {
        printf("FAIL: production mapping mismatch EAB_xy.PmQ\n");
        pass = 0;
    }

    return pass;
}

static int
build_frozen_tail_fixture(poke_encrypt_vec_fixture_t *fixture,
                          ec_point_51t e0_two_isog[3],
                          ec_point_51t ea_two_isog[3])
{
    ec_curve_51t E0 = { 0 };
    ec_curve_51t EA = { 0 };
    ec_basis_51t E0_two = { 0 };
    ec_basis_51t E0_xy = { 0 };
    ec_basis_51t E0_three = { 0 };
    ec_basis_51t EA_two = { 0 };
    ec_basis_51t EA_xy = { 0 };
    ec_basis_51t EA_three = { 0 };
    ec_point_51t K1 = { 0 }, K2 = { 0 };
    ec_point_51t pts[6] = { 0 }, pts1[6] = { 0 };

    memset(fixture, 0, sizeof(*fixture));
    fixture->EA = CURVE_E0;
    fixture->PQ2 = BASIS_EVEN;
    fixture->PQxy = BASIS_C;
    fixture->PQ3 = BASIS_THREE;

    memcpy(fixture->beta_scalar, FIXTURE_BETA, sizeof(FIXTURE_BETA));
    memcpy(fixture->omega_scalar, FIXTURE_OMEGA, sizeof(FIXTURE_OMEGA));
    memcpy(fixture->omega_inv_scalar, FIXTURE_OMEGA_INV, sizeof(FIXTURE_OMEGA_INV));
    memcpy(fixture->mask_xy_scalar, FIXTURE_MASK_XY, sizeof(FIXTURE_MASK_XY));

    mp_64to51(&E0.A.re, &CURVE_E0.A.re);
    mp_64to51(&E0.A.im, &CURVE_E0.A.im);
    mp_64to51(&E0.C.re, &CURVE_E0.C.re);
    mp_64to51(&E0.C.im, &CURVE_E0.C.im);
    ec64to51(&E0.A24, &CURVE_E0.A24);
    E0.is_A24_computed_and_normalized = CURVE_E0.is_A24_computed_and_normalized;

    mp_64to51(&EA.A.re, &fixture->EA.A.re);
    mp_64to51(&EA.A.im, &fixture->EA.A.im);
    mp_64to51(&EA.C.re, &fixture->EA.C.re);
    mp_64to51(&EA.C.im, &fixture->EA.C.im);
    ec64to51(&EA.A24, &fixture->EA.A24);
    EA.is_A24_computed_and_normalized = fixture->EA.is_A24_computed_and_normalized;

    ec64to51(&E0_two.P, &BASIS_EVEN.P);
    ec64to51(&E0_two.Q, &BASIS_EVEN.Q);
    ec64to51(&E0_two.PmQ, &BASIS_EVEN.PmQ);
    ec64to51(&E0_xy.P, &BASIS_C.P);
    ec64to51(&E0_xy.Q, &BASIS_C.Q);
    ec64to51(&E0_xy.PmQ, &BASIS_C.PmQ);

    ec64to51(&EA_two.P, &fixture->PQ2.P);
    ec64to51(&EA_two.Q, &fixture->PQ2.Q);
    ec64to51(&EA_two.PmQ, &fixture->PQ2.PmQ);
    ec64to51(&EA_xy.P, &fixture->PQxy.P);
    ec64to51(&EA_xy.Q, &fixture->PQxy.Q);
    ec64to51(&EA_xy.PmQ, &fixture->PQxy.PmQ);

    ec64to51(&E0_three.P, &BASIS_THREE.P);
    ec64to51(&E0_three.Q, &BASIS_THREE.Q);
    ec64to51(&E0_three.PmQ, &BASIS_THREE.PmQ);
    ec64to51(&EA_three.P, &fixture->PQ3.P);
    ec64to51(&EA_three.Q, &fixture->PQ3.Q);
    ec64to51(&EA_three.PmQ, &fixture->PQ3.PmQ);

    ladder3pt_2x4x1x1w(&K1,
                       &K2,
                       &E0_three.P,
                       &E0_three.Q,
                       &E0_three.PmQ,
                       &EA_three.P,
                       &EA_three.Q,
                       &EA_three.PmQ,
                       &E0.A,
                       &EA.A,
                       fixture->beta_scalar,
                       THREEpF_bitlen);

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

    fixture->EB_A24 = E0.A24;
    fixture->EAB_A24 = EA.A24;

    vec_3isog(&K1, &fixture->EB_A24, pts, POWER_OF_3);
    vec_3isog(&K2, &fixture->EAB_A24, pts1, POWER_OF_3);

    copy_ec_point_51t_local(&e0_two_isog[0], &pts[0]);
    copy_ec_point_51t_local(&e0_two_isog[1], &pts[1]);
    copy_ec_point_51t_local(&e0_two_isog[2], &pts[2]);
    copy_ec_point_51t_local(&ea_two_isog[0], &pts1[0]);
    copy_ec_point_51t_local(&ea_two_isog[1], &pts1[1]);
    copy_ec_point_51t_local(&ea_two_isog[2], &pts1[2]);

    xMUL_4x1x2x1w(&pts[0], &pts[1], &pts1[0], &pts1[1],
        (const digit_t *const[]){fixture->omega_scalar, fixture->omega_inv_scalar, fixture->omega_scalar, fixture->omega_inv_scalar}, POWER_OF_2,
        (const fp2_vec_t *const[]){&fixture->EB_A24.X, &fixture->EB_A24.X, &fixture->EAB_A24.X, &fixture->EAB_A24.X},
        (const fp2_vec_t *const[]){&fixture->EB_A24.Z, &fixture->EB_A24.Z, &fixture->EAB_A24.Z, &fixture->EAB_A24.Z});

    for (int i = 0; i < 6; ++i) {
        copy_ec_point_51t_local(&fixture->pts[i], &pts[i]);
        copy_ec_point_51t_local(&fixture->pts1[i], &pts1[i]);
    }

    return 1;
}

int
poke_encrypt_mapping_test(void)
{
    poke_encrypt_vec_fixture_t fixture;
    ec_point_51t e0_two_isog[3] = { 0 };
    ec_point_51t ea_two_isog[3] = { 0 };

    ec_point_51t pts_vec[6] = { 0 };
    ec_point_51t pts1_vec[6] = { 0 };
    ec_point_51t PaQ1_vec = { 0 }, PaQ2_vec = { 0 };
    ec_point_51t R_vec[8] = { 0 }, X_vec[8] = { 0 }, Y_vec[8] = { 0 }, XmY_vec[8] = { 0 };
    digit_t k[8][NWORDS_ORDER] = { 0 }, l[8][NWORDS_ORDER] = { 0 };

    poke_ct_t ct_vec;
    poke_ct_t ct_oracle;
    ec_basis_t EAB_xy_vec;
    ec_basis_t EAB_xy_oracle;
    ec_point_t R_scalar_oracle[8] = { 0 };
    int pass = 1;

    memset(&ct_vec, 0, sizeof(ct_vec));
    memset(&ct_oracle, 0, sizeof(ct_oracle));
    memset(&EAB_xy_vec, 0, sizeof(EAB_xy_vec));
    memset(&EAB_xy_oracle, 0, sizeof(EAB_xy_oracle));

    if (!build_frozen_tail_fixture(&fixture, e0_two_isog, ea_two_isog)) {
        printf("FAIL: fixture setup failed\n");
        return 1;
    }

    for (int i = 0; i < 6; ++i) {
        copy_ec_point_51t_local(&pts_vec[i], &fixture.pts[i]);
        copy_ec_point_51t_local(&pts1_vec[i], &fixture.pts1[i]);
    }

    vxadd_2x4x1x1w(&PaQ1_vec,
                   &PaQ2_vec,
                   &e0_two_isog[0],
                   &e0_two_isog[1],
                   &e0_two_isog[2],
                   &ea_two_isog[0],
                   &ea_two_isog[1],
                   &ea_two_isog[2]);

    X_vec[0] = e0_two_isog[0];
    Y_vec[0] = e0_two_isog[1];
    XmY_vec[0] = PaQ1_vec;
    X_vec[1] = pts_vec[3];
    Y_vec[1] = pts_vec[4];
    XmY_vec[1] = pts_vec[5];
    X_vec[2] = pts_vec[3];
    Y_vec[2] = pts_vec[4];
    XmY_vec[2] = pts_vec[5];
    X_vec[3] = pts_vec[3];
    Y_vec[3] = pts_vec[4];
    XmY_vec[3] = pts_vec[5];

    X_vec[4] = ea_two_isog[0];
    Y_vec[4] = ea_two_isog[1];
    XmY_vec[4] = PaQ2_vec;
    X_vec[5] = pts1_vec[3];
    Y_vec[5] = pts1_vec[4];
    XmY_vec[5] = pts1_vec[5];
    X_vec[6] = pts1_vec[3];
    Y_vec[6] = pts1_vec[4];
    XmY_vec[6] = pts1_vec[5];
    X_vec[7] = pts1_vec[3];
    Y_vec[7] = pts1_vec[4];
    XmY_vec[7] = pts1_vec[5];

    memcpy(k[0], fixture.omega_scalar, sizeof(k[0]));
    memcpy(l[0], fixture.omega_inv_scalar, sizeof(l[0]));
    memcpy(k[4], fixture.omega_scalar, sizeof(k[4]));
    memcpy(l[4], fixture.omega_inv_scalar, sizeof(l[4]));
    for (int i = 0; i < 3; ++i) {
        memcpy(k[1 + i], fixture.mask_xy_scalar[2 * i], sizeof(k[1 + i]));
        memcpy(l[1 + i], fixture.mask_xy_scalar[2 * i + 1], sizeof(l[1 + i]));
        memcpy(k[5 + i], fixture.mask_xy_scalar[2 * i], sizeof(k[5 + i]));
        memcpy(l[5 + i], fixture.mask_xy_scalar[2 * i + 1], sizeof(l[5 + i]));
    }

    vec_biscalar_8x1w(R_vec,
                      X_vec,
                      Y_vec,
                      XmY_vec,
                      (const uint64_t *)k,
                      (const uint64_t *)l,
                      &fixture.EB_A24.X,
                      &fixture.EB_A24.Z,
                      POWER_OF_2 - 2,
                      &fixture.EAB_A24.X,
                      &fixture.EAB_A24.Z);

    ec51to64(&ct_vec.PQ2_B.P, &pts_vec[0]);
    ec51to64(&ct_vec.PQ2_B.Q, &pts_vec[1]);
    ec51to64(&ct_vec.PQ2_AB.P, &pts1_vec[0]);
    ec51to64(&ct_vec.PQ2_AB.Q, &pts1_vec[1]);
    ec51to64(&ct_vec.PQ2_B.PmQ, &R_vec[0]);
    ec51to64(&ct_vec.PQxy_B.P, &R_vec[1]);
    ec51to64(&ct_vec.PQxy_B.Q, &R_vec[2]);
    ec51to64(&ct_vec.PQxy_B.PmQ, &R_vec[3]);
    ec51to64(&ct_vec.PQ2_AB.PmQ, &R_vec[4]);
    ec51to64(&EAB_xy_vec.P, &R_vec[5]);
    ec51to64(&EAB_xy_vec.Q, &R_vec[6]);
    ec51to64(&EAB_xy_vec.PmQ, &R_vec[7]);

    {
        ec_point_t pts_scalar[6] = { 0 }, pts1_scalar[6] = { 0 };
        ec_point_t e0_two_scalar[3] = { 0 }, ea_two_scalar[3] = { 0 };
        ec_point_t PaQ1_scalar = { 0 }, PaQ2_scalar = { 0 };
        ec_point_t X_scalar[8] = { 0 }, Y_scalar[8] = { 0 }, XmY_scalar[8] = { 0 }, R_scalar[8] = { 0 };
        ec_curve_t curve_EB = { 0 }, curve_EAB = { 0 };

        for (int i = 0; i < 6; ++i) {
            ec51to64(&pts_scalar[i], &fixture.pts[i]);
            ec51to64(&pts1_scalar[i], &fixture.pts1[i]);
        }
        ec51to64(&e0_two_scalar[0], &e0_two_isog[0]);
        ec51to64(&e0_two_scalar[1], &e0_two_isog[1]);
        ec51to64(&e0_two_scalar[2], &e0_two_isog[2]);
        ec51to64(&ea_two_scalar[0], &ea_two_isog[0]);
        ec51to64(&ea_two_scalar[1], &ea_two_isog[1]);
        ec51to64(&ea_two_scalar[2], &ea_two_isog[2]);

        xADD(&PaQ1_scalar, &e0_two_scalar[0], &e0_two_scalar[1], &e0_two_scalar[2]);
        xADD(&PaQ2_scalar, &ea_two_scalar[0], &ea_two_scalar[1], &ea_two_scalar[2]);

        X_scalar[0] = e0_two_scalar[0];
        Y_scalar[0] = e0_two_scalar[1];
        XmY_scalar[0] = PaQ1_scalar;
        X_scalar[1] = pts_scalar[3];
        Y_scalar[1] = pts_scalar[4];
        XmY_scalar[1] = pts_scalar[5];
        X_scalar[2] = pts_scalar[3];
        Y_scalar[2] = pts_scalar[4];
        XmY_scalar[2] = pts_scalar[5];
        X_scalar[3] = pts_scalar[3];
        Y_scalar[3] = pts_scalar[4];
        XmY_scalar[3] = pts_scalar[5];
        X_scalar[4] = ea_two_scalar[0];
        Y_scalar[4] = ea_two_scalar[1];
        XmY_scalar[4] = PaQ2_scalar;
        X_scalar[5] = pts1_scalar[3];
        Y_scalar[5] = pts1_scalar[4];
        XmY_scalar[5] = pts1_scalar[5];
        X_scalar[6] = pts1_scalar[3];
        Y_scalar[6] = pts1_scalar[4];
        XmY_scalar[6] = pts1_scalar[5];
        X_scalar[7] = pts1_scalar[3];
        Y_scalar[7] = pts1_scalar[4];
        XmY_scalar[7] = pts1_scalar[5];

        ec51to64(&curve_EB.A24, &fixture.EB_A24);
        ec51to64(&curve_EAB.A24, &fixture.EAB_A24);
        curve_EB.is_A24_computed_and_normalized = true;
        curve_EAB.is_A24_computed_and_normalized = true;

        for (int i = 0; i < 4; ++i) {
            xDBLMUL(&R_scalar[i],
                    &X_scalar[i],
                    k[i],
                    &Y_scalar[i],
                    l[i],
                    &XmY_scalar[i],
                    &curve_EB);
        }
        for (int i = 4; i < 8; ++i) {
            xDBLMUL(&R_scalar[i],
                    &X_scalar[i],
                    k[i],
                    &Y_scalar[i],
                    l[i],
                    &XmY_scalar[i],
                    &curve_EAB);
        }

        copy_ec_point_local(&ct_oracle.PQ2_B.P, &pts_scalar[0]);
        copy_ec_point_local(&ct_oracle.PQ2_B.Q, &pts_scalar[1]);
        copy_ec_point_local(&ct_oracle.PQ2_AB.P, &pts1_scalar[0]);
        copy_ec_point_local(&ct_oracle.PQ2_AB.Q, &pts1_scalar[1]);
        copy_ec_point_local(&ct_oracle.PQ2_B.PmQ, &R_scalar[0]);
        copy_ec_point_local(&ct_oracle.PQxy_B.P, &R_scalar[1]);
        copy_ec_point_local(&ct_oracle.PQxy_B.Q, &R_scalar[2]);
        copy_ec_point_local(&ct_oracle.PQxy_B.PmQ, &R_scalar[3]);
        copy_ec_point_local(&ct_oracle.PQ2_AB.PmQ, &R_scalar[4]);
        copy_ec_point_local(&EAB_xy_oracle.P, &R_scalar[5]);
        copy_ec_point_local(&EAB_xy_oracle.Q, &R_scalar[6]);
        copy_ec_point_local(&EAB_xy_oracle.PmQ, &R_scalar[7]);

        for (int i = 0; i < 8; ++i) {
            copy_ec_point_local(&R_scalar_oracle[i], &R_scalar[i]);
        }
    }

    if (!compare_tail_slots_against_oracle(R_vec, R_scalar_oracle)) {
        pass = 0;
    }

    if (!validate_production_tail_mapping(&ct_vec, &EAB_xy_vec, pts_vec, pts1_vec, R_vec)) {
        pass = 0;
    }

    if (!basis_equal_local(&ct_vec.PQ2_B, &ct_oracle.PQ2_B)) {
        printf("FAIL: ct->PQ2_B mismatch\n");
        pass = 0;
    }
    if (!basis_equal_local(&ct_vec.PQxy_B, &ct_oracle.PQxy_B)) {
        printf("FAIL: ct->PQxy_B mismatch\n");
        pass = 0;
    }
    if (!basis_equal_local(&ct_vec.PQ2_AB, &ct_oracle.PQ2_AB)) {
        printf("FAIL: ct->PQ2_AB mismatch\n");
        pass = 0;
    }
    if (!basis_equal_local(&EAB_xy_vec, &EAB_xy_oracle)) {
        printf("FAIL: EAB_xy mismatch\n");
        pass = 0;
    }

    if (!validate_slot_mapping(R_vec, &ct_oracle, &EAB_xy_oracle)) {
        printf("FAIL: slot-to-ciphertext mapping mismatch\n");
        pass = 0;
    }

    report_tail_zero_status(R_vec, &ct_vec, &EAB_xy_vec);

    if (pass) {
        printf("TAIL_MAPPING_CONFIRMED\n");
    }
    printf("[tail] post-xMUL vxadd+vec_biscalar ciphertext mapping: %s\n", pass ? "PASS" : "FAIL");
    return pass ? 0 : 1;
}
