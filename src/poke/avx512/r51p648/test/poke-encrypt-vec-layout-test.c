#include "poke.h"
#include "poke-encrypt-vec-fixtures.h"

#include <curve_extras.h>
#include <endomorphism_action.h>
#include <torsion_constants.h>

#include <stdio.h>
#include <string.h>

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
main(void)
{
    int rc = run_layout_test_once();

    if (rc == 0) {
        printf("PASS: poke encrypt vec layout matches scalar replay\n");
    }

    return rc;
}
