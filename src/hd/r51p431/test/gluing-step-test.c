#include <bench.h>
#include <curve.h>
#include <fp431_vec.h>
#include <hd.h>
#include <hd_opt.h>
#include <theta_isogenies.h>
#include <ec_params.h>
#include "hd-test-interface.h"

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void base_change(theta_point_t *out, const theta_gluing_t *phi, const theta_couple_point_t *T);
void gluing_eval_point(theta_point_t *image1,
                       const theta_couple_point_t *P,
                       const theta_couple_point_t *Pt,
                       const theta_gluing_t *phi);
void gluing_eval_point_special_case(theta_point_t *image,
                                    const theta_couple_point_t *P,
                                    const theta_gluing_t *phi);
void gluing_eval_components_2x(theta_point_2x51_t *out,
                               const fp8_51 *add_u,
                               const fp8_51 *add_v,
                               const fp8_51 *add_w,
                               const vfp2_t *yyxx,
                               const vfp2_t N[THETA_MATRIX_COLUMNS]);

void gluing_eval_2x(theta_point_2x51_t *out,
                    const fp8_51 *PX,
                    const fp8_51 *PY,
                    const fp8_51 *PZ,
                    const fp8_51 *QX,
                    const fp8_51 *QY,
	                    const fp8_51 *QZ,
	                    const fp8_51 *A,
	                    const vfp2_t *yyxx,
	                    const vfp2_t N[THETA_MATRIX_COLUMNS]);

void gluing_eval_components_sqisign_2x(theta_point_2x51_t *out,
                                       const fp8_51 *add_u,
                                       const fp8_51 *add_v,
                                       const fp8_51 *add_w,
                                       const vfp2_t *yyxx,
                                       const vfp2_t N[THETA_MATRIX_COLUMNS]);
void gluing_eval_sqisign_2x(theta_point_2x51_t *out,
                            const fp8_51 *PX,
                            const fp8_51 *PY,
                            const fp8_51 *PZ,
                            const fp8_51 *QX,
                            const fp8_51 *QY,
                            const fp8_51 *QZ,
                            const fp8_51 *A,
                            const vfp2_t *yyxx,
                            const vfp2_t N[THETA_MATRIX_COLUMNS]);

static void ref_change_of_basis_fragment(theta_gluing_t *phi);
extern const ec_basis_t BASIS_EVEN;
extern const ec_curve_t CURVE_E0;

static void make_precomputation(theta_gluing_t *phi, int round);

static volatile uint64_t bench_sink;

static fp2_t *
theta_coord(theta_point_t *P, int idx)
{
    switch (idx) {
    case 0:
        return &P->x;
    case 1:
        return &P->y;
    case 2:
        return &P->z;
    default:
        return &P->t;
    }
}

static const fp2_t *
theta_coord_const(const theta_point_t *P, int idx)
{
    switch (idx) {
    case 0:
        return &P->x;
    case 1:
        return &P->y;
    case 2:
        return &P->z;
    default:
        return &P->t;
    }
}

static fp2_t *
gluing_matrix_coord(theta_gluing_t *phi, int row, int col)
{
    switch (4 * row + col) {
    case 0:
        return &phi->M00;
    case 1:
        return &phi->M01;
    case 2:
        return &phi->M02;
    case 3:
        return &phi->M03;
    case 4:
        return &phi->M10;
    case 5:
        return &phi->M11;
    case 6:
        return &phi->M12;
    case 7:
        return &phi->M13;
    case 8:
        return &phi->M20;
    case 9:
        return &phi->M21;
    case 10:
        return &phi->M22;
    case 11:
        return &phi->M23;
    case 12:
        return &phi->M30;
    case 13:
        return &phi->M31;
    case 14:
        return &phi->M32;
    default:
        return &phi->M33;
    }
}

static const fp2_t *
gluing_matrix_coord_const(const theta_gluing_t *phi, int row, int col)
{
    switch (4 * row + col) {
    case 0:
        return &phi->M00;
    case 1:
        return &phi->M01;
    case 2:
        return &phi->M02;
    case 3:
        return &phi->M03;
    case 4:
        return &phi->M10;
    case 5:
        return &phi->M11;
    case 6:
        return &phi->M12;
    case 7:
        return &phi->M13;
    case 8:
        return &phi->M20;
    case 9:
        return &phi->M21;
    case 10:
        return &phi->M22;
    case 11:
        return &phi->M23;
    case 12:
        return &phi->M30;
    case 13:
        return &phi->M31;
    case 14:
        return &phi->M32;
    default:
        return &phi->M33;
    }
}

static void
fp2_set_pair(fp2_t *x, digit_t re, digit_t im)
{
    fp_set_small(&x->re, re);
    fp_set_small(&x->im, im);
}

static void
fp2_64to51_local(fp2_51t *out, const fp2_t *in)
{
    mp_64to51(&out->re, &in->re);
    mp_64to51(&out->im, &in->im);
}

static void
fp2_51to64_local(fp2_t *out, const fp2_51t *in)
{
    mp_51to64(&out->re, &in->re);
    mp_51to64(&out->im, &in->im);
}

static int
fp51_lt_p_local(const fp51_t a)
{
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        if (a[i] < P51[i]) {
            return 1;
        }
        if (a[i] > P51[i]) {
            return 0;
        }
    }
    return 0;
}

static void
fp51_sub_p_once_local(fp51_t a)
{
    uint64_t borrow = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        const uint64_t bi = P51[i] + borrow;

        if (a[i] >= bi) {
            a[i] -= bi;
            borrow = 0;
        } else {
            a[i] = (a[i] + (1ULL << FP51_RADIX)) - bi;
            borrow = 1;
        }
    }
}

static void
fp51_normalize_lazy_local(fp51_t out, const fp51_t in)
{
    memcpy(out, in, sizeof(fp51_t));
    for (int i = 0; i < 8 && !fp51_lt_p_local(out); i++) {
        fp51_sub_p_once_local(out);
    }
}

static int
fp8_51_is_lt_np_local(const fp8_51 *a, int n)
{
    fp51_t lane;

    for (int ch = 0; ch < 8; ch++) {
        get_channel_8x1w(lane, a, ch);
        for (int i = 0; i < n - 1 && !fp51_lt_p_local(lane); i++) {
            fp51_sub_p_once_local(lane);
        }
        if (!fp51_lt_p_local(lane)) {
            return 0;
        }
    }
    return 1;
}

static int
check_vfp2_lt8p_local(const char *label, const vfp2_t *a)
{
    if (!fp8_51_is_lt_np_local(&a->re, 8) || !fp8_51_is_lt_np_local(&a->im, 8)) {
        printf("%s is not reduced below 8p\n", label);
        return 0;
    }
    return 1;
}

static void
fp2_51to64_lazy(fp2_t *out, const fp2_51t *in)
{
    fp51_t re, im;

    fp51_normalize_lazy_local(re, in->re);
    fp51_normalize_lazy_local(im, in->im);
    mp_51to64(&out->re, &re);
    mp_51to64(&out->im, &im);
}

static void
pack_fp2_4x2x1w(fp8_51 *out, const fp2_t in[4])
{
    fp2_51t a[4];

    for (int lane = 0; lane < 4; lane++) {
        fp2_64to51_local(&a[lane], &in[lane]);
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        out->limb[i] = _SET(a[0].im[i], a[0].re[i],
                            a[1].im[i], a[1].re[i],
                            a[2].im[i], a[2].re[i],
                            a[3].im[i], a[3].re[i]);
    }
}

static void
unpack_fp2_4x2x1w(fp2_t out[4], const fp8_51 *in)
{
    fp2_51t a[4];

    get_channel_8x1w(a[0].re, in, 6);
    get_channel_8x1w(a[0].im, in, 7);
    get_channel_8x1w(a[1].re, in, 4);
    get_channel_8x1w(a[1].im, in, 5);
    get_channel_8x1w(a[2].re, in, 2);
    get_channel_8x1w(a[2].im, in, 3);
    get_channel_8x1w(a[3].re, in, 0);
    get_channel_8x1w(a[3].im, in, 1);

    for (int lane = 0; lane < 4; lane++) {
        fp2_51to64_local(&out[lane], &a[lane]);
    }
}

static void
pack_changeofbasis_xonly_inputs(fp8_51 *K8X,
                                fp8_51 *K8Z,
                                fp8_51 *A24v,
                                fp8_51 *C24v,
                                const theta_couple_curve_t *E12,
                                const theta_couple_point_t *K1_8,
                                const theta_couple_point_t *K2_8)
{
    fp2_t x8[4], z8[4], a24[4], c24[4], c2;

    fp2_copy(&x8[0], &K1_8->P1.x); fp2_copy(&z8[0], &K1_8->P1.z);
    fp2_copy(&x8[1], &K1_8->P2.x); fp2_copy(&z8[1], &K1_8->P2.z);
    fp2_copy(&x8[2], &K2_8->P1.x); fp2_copy(&z8[2], &K2_8->P1.z);
    fp2_copy(&x8[3], &K2_8->P2.x); fp2_copy(&z8[3], &K2_8->P2.z);

    fp2_add(&c2, &E12->E1.C, &E12->E1.C);
    fp2_add(&a24[0], &E12->E1.A, &c2);
    fp2_add(&c24[0], &c2, &c2);
    fp2_copy(&a24[2], &a24[0]); fp2_copy(&c24[2], &c24[0]);

    fp2_add(&c2, &E12->E2.C, &E12->E2.C);
    fp2_add(&a24[1], &E12->E2.A, &c2);
    fp2_add(&c24[1], &c2, &c2);
    fp2_copy(&a24[3], &a24[1]); fp2_copy(&c24[3], &c24[1]);

    pack_fp2_4x2x1w(K8X, x8);
    pack_fp2_4x2x1w(K8Z, z8);
    pack_fp2_4x2x1w(A24v, a24);
    pack_fp2_4x2x1w(C24v, c24);
}

static void
pack_jac_4x2x1w(fp8_51 *PX, fp8_51 *PY, fp8_51 *PZ, const jac_point_t P[4])
{
    fp2_t x[4], y[4], z[4];

    for (int lane = 0; lane < 4; lane++) {
        fp2_copy(&x[lane], &P[lane].x);
        fp2_copy(&y[lane], &P[lane].y);
        fp2_copy(&z[lane], &P[lane].z);
    }
    pack_fp2_4x2x1w(PX, x);
    pack_fp2_4x2x1w(PY, y);
    pack_fp2_4x2x1w(PZ, z);
}

static void
pack_product_point_2x(vfp2_t out[THETA_PRODUCT_2X_WORDS], const theta_couple_point_t T[2])
{
    fp2_t x1[2], z1[2], x2[2], z2[2];
    fp2_51t X1[2], Z1[2], X2[2], Z2[2];

    for (int p = 0; p < 2; p++) {
        if (fp2_is_zero(&T[p].P1.x) && fp2_is_zero(&T[p].P1.z)) {
            fp2_set_one(&x1[p]);
        } else {
            fp2_copy(&x1[p], &T[p].P1.x);
        }
        if (fp2_is_zero(&T[p].P2.x) && fp2_is_zero(&T[p].P2.z)) {
            fp2_set_one(&x2[p]);
        } else {
            fp2_copy(&x2[p], &T[p].P2.x);
        }
        fp2_copy(&z1[p], &T[p].P1.z);
        fp2_copy(&z2[p], &T[p].P2.z);
        fp2_64to51_local(&X1[p], &x1[p]);
        fp2_64to51_local(&Z1[p], &z1[p]);
        fp2_64to51_local(&X2[p], &x2[p]);
        fp2_64to51_local(&Z2[p], &z2[p]);
    }

    for (int i = 0; i < FP51_LIMBS; i++) {
        out[THETA_PRODUCT_LEFT].re.limb[i] =
            _SET(X1[0].re[i], X1[0].re[i], Z1[0].re[i], Z1[0].re[i],
                 X1[1].re[i], X1[1].re[i], Z1[1].re[i], Z1[1].re[i]);
        out[THETA_PRODUCT_LEFT].im.limb[i] =
            _SET(X1[0].im[i], X1[0].im[i], Z1[0].im[i], Z1[0].im[i],
                 X1[1].im[i], X1[1].im[i], Z1[1].im[i], Z1[1].im[i]);
        out[THETA_PRODUCT_RIGHT].re.limb[i] =
            _SET(X2[0].re[i], Z2[0].re[i], X2[0].re[i], Z2[0].re[i],
                 X2[1].re[i], Z2[1].re[i], X2[1].re[i], Z2[1].re[i]);
        out[THETA_PRODUCT_RIGHT].im.limb[i] =
            _SET(X2[0].im[i], Z2[0].im[i], X2[0].im[i], Z2[0].im[i],
                 X2[1].im[i], Z2[1].im[i], X2[1].im[i], Z2[1].im[i]);
    }
}

static void
pack_change_matrix_2x(vfp2_t out[THETA_MATRIX_COLUMNS], const theta_gluing_t *phi)
{
    fp2_51t M[4][4];

    for (int row = 0; row < 4; row++) {
        for (int col = 0; col < 4; col++) {
            fp2_64to51_local(&M[row][col], gluing_matrix_coord_const(phi, row, col));
        }
    }
    for (int col = 0; col < 4; col++) {
        for (int i = 0; i < FP51_LIMBS; i++) {
            out[col].re.limb[i] = _SET(M[0][col].re[i], M[1][col].re[i], M[2][col].re[i], M[3][col].re[i],
                                       M[0][col].re[i], M[1][col].re[i], M[2][col].re[i], M[3][col].re[i]);
            out[col].im.limb[i] = _SET(M[0][col].im[i], M[1][col].im[i], M[2][col].im[i], M[3][col].im[i],
                                       M[0][col].im[i], M[1][col].im[i], M[2][col].im[i], M[3][col].im[i]);
        }
    }
}

static void
unpack_2x(theta_point_t P[2], const theta_point_2x51_t *in)
{
    const int ch[2][4] = { { 7, 6, 5, 4 }, { 3, 2, 1, 0 } };
    fp2_51t p[2][4];

    for (int point = 0; point < 2; point++) {
        for (int coord = 0; coord < 4; coord++) {
            get_channel_8x1w(p[point][coord].re, &in->c.re, ch[point][coord]);
            get_channel_8x1w(p[point][coord].im, &in->c.im, ch[point][coord]);
            fp2_51to64_local(theta_coord(&P[point], coord), &p[point][coord]);
        }
    }
}

static void
pack_theta_point_2x(theta_point_2x51_t *out, const theta_point_t T[2])
{
    fp2_51t X[2], Y[2], Z[2], W[2];

    for (int p = 0; p < 2; p++) {
        fp2_64to51_local(&X[p], &T[p].x);
        fp2_64to51_local(&Y[p], &T[p].y);
        fp2_64to51_local(&Z[p], &T[p].z);
        fp2_64to51_local(&W[p], &T[p].t);
    }

    for (int i = 0; i < FP51_LIMBS; i++) {
        out->c.re.limb[i] = _SET(X[0].re[i], Y[0].re[i], Z[0].re[i], W[0].re[i],
                                 X[1].re[i], Y[1].re[i], Z[1].re[i], W[1].re[i]);
        out->c.im.limb[i] = _SET(X[0].im[i], Y[0].im[i], Z[0].im[i], W[0].im[i],
                                 X[1].im[i], Y[1].im[i], Z[1].im[i], W[1].im[i]);
    }
}

static void
pack_product_point_4x(vfp2_t out[THETA_PRODUCT_4X_WORDS], const theta_couple_point_t T[4])
{
    fp2_t x1[4], z1[4], x2[4], z2[4];
    fp2_51t X1[4], Z1[4], X2[4], Z2[4];

    for (int p = 0; p < 4; p++) {
        if (fp2_is_zero(&T[p].P1.x) && fp2_is_zero(&T[p].P1.z)) {
            fp2_set_one(&x1[p]);
        } else {
            fp2_copy(&x1[p], &T[p].P1.x);
        }
        if (fp2_is_zero(&T[p].P2.x) && fp2_is_zero(&T[p].P2.z)) {
            fp2_set_one(&x2[p]);
        } else {
            fp2_copy(&x2[p], &T[p].P2.x);
        }
        fp2_copy(&z1[p], &T[p].P1.z);
        fp2_copy(&z2[p], &T[p].P2.z);
        fp2_64to51_local(&X1[p], &x1[p]);
        fp2_64to51_local(&Z1[p], &z1[p]);
        fp2_64to51_local(&X2[p], &x2[p]);
        fp2_64to51_local(&Z2[p], &z2[p]);
    }

    for (int i = 0; i < FP51_LIMBS; i++) {
        out[THETA_PRODUCT_4X_LEFT_XY].re.limb[i] =
            _SET(X1[0].re[i], X1[0].re[i], X1[1].re[i], X1[1].re[i],
                 X1[2].re[i], X1[2].re[i], X1[3].re[i], X1[3].re[i]);
        out[THETA_PRODUCT_4X_LEFT_XY].im.limb[i] =
            _SET(X1[0].im[i], X1[0].im[i], X1[1].im[i], X1[1].im[i],
                 X1[2].im[i], X1[2].im[i], X1[3].im[i], X1[3].im[i]);
        out[THETA_PRODUCT_4X_RIGHT_XY].re.limb[i] =
            _SET(X2[0].re[i], Z2[0].re[i], X2[1].re[i], Z2[1].re[i],
                 X2[2].re[i], Z2[2].re[i], X2[3].re[i], Z2[3].re[i]);
        out[THETA_PRODUCT_4X_RIGHT_XY].im.limb[i] =
            _SET(X2[0].im[i], Z2[0].im[i], X2[1].im[i], Z2[1].im[i],
                 X2[2].im[i], Z2[2].im[i], X2[3].im[i], Z2[3].im[i]);
        out[THETA_PRODUCT_4X_LEFT_ZT].re.limb[i] =
            _SET(Z1[0].re[i], Z1[0].re[i], Z1[1].re[i], Z1[1].re[i],
                 Z1[2].re[i], Z1[2].re[i], Z1[3].re[i], Z1[3].re[i]);
        out[THETA_PRODUCT_4X_LEFT_ZT].im.limb[i] =
            _SET(Z1[0].im[i], Z1[0].im[i], Z1[1].im[i], Z1[1].im[i],
                 Z1[2].im[i], Z1[2].im[i], Z1[3].im[i], Z1[3].im[i]);
        out[THETA_PRODUCT_4X_RIGHT_ZT].re.limb[i] = out[THETA_PRODUCT_4X_RIGHT_XY].re.limb[i];
        out[THETA_PRODUCT_4X_RIGHT_ZT].im.limb[i] = out[THETA_PRODUCT_4X_RIGHT_XY].im.limb[i];
    }
}

static void
pack_change_matrix_4x(vfp2_t out[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS], const theta_gluing_t *phi)
{
    fp2_51t M[4][4];

    for (int row = 0; row < 4; row++) {
        for (int col = 0; col < 4; col++) {
            fp2_64to51_local(&M[row][col], gluing_matrix_coord_const(phi, row, col));
        }
    }
    for (int col = 0; col < 4; col++) {
        for (int i = 0; i < FP51_LIMBS; i++) {
            out[THETA_MATRIX_XY][col].re.limb[i] = _SET(M[0][col].re[i], M[1][col].re[i],
                                                           M[0][col].re[i], M[1][col].re[i],
                                                           M[0][col].re[i], M[1][col].re[i],
                                                           M[0][col].re[i], M[1][col].re[i]);
            out[THETA_MATRIX_XY][col].im.limb[i] = _SET(M[0][col].im[i], M[1][col].im[i],
                                                           M[0][col].im[i], M[1][col].im[i],
                                                           M[0][col].im[i], M[1][col].im[i],
                                                           M[0][col].im[i], M[1][col].im[i]);
            out[THETA_MATRIX_ZT][col].re.limb[i] = _SET(M[2][col].re[i], M[3][col].re[i],
                                                           M[2][col].re[i], M[3][col].re[i],
                                                           M[2][col].re[i], M[3][col].re[i],
                                                           M[2][col].re[i], M[3][col].re[i]);
            out[THETA_MATRIX_ZT][col].im.limb[i] = _SET(M[2][col].im[i], M[3][col].im[i],
                                                           M[2][col].im[i], M[3][col].im[i],
                                                           M[2][col].im[i], M[3][col].im[i],
                                                           M[2][col].im[i], M[3][col].im[i]);
        }
    }
}

static void
unpack_4x(theta_point_t P[4], const vfp2_t in[THETA_POINT_4X_WORDS])
{
    const int ch[4][2] = { { 7, 6 }, { 5, 4 }, { 3, 2 }, { 1, 0 } };
    fp2_51t p[4][4];

    for (int point = 0; point < 4; point++) {
        get_channel_8x1w(p[point][0].re, &in[THETA_4X_XY].re, ch[point][0]);
        get_channel_8x1w(p[point][0].im, &in[THETA_4X_XY].im, ch[point][0]);
        get_channel_8x1w(p[point][1].re, &in[THETA_4X_XY].re, ch[point][1]);
        get_channel_8x1w(p[point][1].im, &in[THETA_4X_XY].im, ch[point][1]);
        get_channel_8x1w(p[point][2].re, &in[THETA_4X_ZT].re, ch[point][0]);
        get_channel_8x1w(p[point][2].im, &in[THETA_4X_ZT].im, ch[point][0]);
        get_channel_8x1w(p[point][3].re, &in[THETA_4X_ZT].re, ch[point][1]);
        get_channel_8x1w(p[point][3].im, &in[THETA_4X_ZT].im, ch[point][1]);
        for (int coord = 0; coord < 4; coord++) {
            fp2_51to64_local(theta_coord(&P[point], coord), &p[point][coord]);
        }
    }
}

static void
unpack_4x_lazy(theta_point_t P[4], const vfp2_t in[THETA_POINT_4X_WORDS])
{
    const int ch[4][2] = { { 7, 6 }, { 5, 4 }, { 3, 2 }, { 1, 0 } };
    fp2_51t p[4][4];

    for (int point = 0; point < 4; point++) {
        get_channel_8x1w(p[point][0].re, &in[THETA_4X_XY].re, ch[point][0]);
        get_channel_8x1w(p[point][0].im, &in[THETA_4X_XY].im, ch[point][0]);
        get_channel_8x1w(p[point][1].re, &in[THETA_4X_XY].re, ch[point][1]);
        get_channel_8x1w(p[point][1].im, &in[THETA_4X_XY].im, ch[point][1]);
        get_channel_8x1w(p[point][2].re, &in[THETA_4X_ZT].re, ch[point][0]);
        get_channel_8x1w(p[point][2].im, &in[THETA_4X_ZT].im, ch[point][0]);
        get_channel_8x1w(p[point][3].re, &in[THETA_4X_ZT].re, ch[point][1]);
        get_channel_8x1w(p[point][3].im, &in[THETA_4X_ZT].im, ch[point][1]);
        for (int coord = 0; coord < 4; coord++) {
            fp2_51to64_lazy(theta_coord(&P[point], coord), &p[point][coord]);
        }
    }
}

static void
unpack_change_matrix_4x(theta_gluing_t *phi,
                        const vfp2_t in[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS])
{
    fp2_51t x;

    memset(phi, 0, sizeof(*phi));
    for (int col = 0; col < 4; col++) {
        get_channel_8x1w(x.re, &in[THETA_MATRIX_XY][col].re, 7);
        get_channel_8x1w(x.im, &in[THETA_MATRIX_XY][col].im, 7);
        fp2_51to64_local(gluing_matrix_coord(phi, 0, col), &x);

        get_channel_8x1w(x.re, &in[THETA_MATRIX_XY][col].re, 6);
        get_channel_8x1w(x.im, &in[THETA_MATRIX_XY][col].im, 6);
        fp2_51to64_local(gluing_matrix_coord(phi, 1, col), &x);

        get_channel_8x1w(x.re, &in[THETA_MATRIX_ZT][col].re, 7);
        get_channel_8x1w(x.im, &in[THETA_MATRIX_ZT][col].im, 7);
        fp2_51to64_local(gluing_matrix_coord(phi, 2, col), &x);

        get_channel_8x1w(x.re, &in[THETA_MATRIX_ZT][col].re, 6);
        get_channel_8x1w(x.im, &in[THETA_MATRIX_ZT][col].im, 6);
        fp2_51to64_local(gluing_matrix_coord(phi, 3, col), &x);
    }
}

static int
compare_theta_pair(const theta_point_t got[2], const theta_point_t want[2])
{
    for (int point = 0; point < 2; point++) {
        for (int coord = 0; coord < 4; coord++) {
            if (!fp2_is_equal(theta_coord_const(&got[point], coord), theta_coord_const(&want[point], coord))) {
                printf("ProductToTheta2x mismatch point=%d coord=%d\n", point, coord);
                return 0;
            }
        }
    }
    return 1;
}

static int
compare_theta_point_projective(const theta_point_t *got, const theta_point_t *want, int point)
{
    int base = -1;
    fp2_t lhs, rhs;

    for (int coord = 0; coord < 4; coord++) {
        if (!fp2_is_zero(theta_coord_const(got, coord)) && !fp2_is_zero(theta_coord_const(want, coord))) {
            base = coord;
            break;
        }
    }
    if (base < 0) {
        for (int coord = 0; coord < 4; coord++) {
            if (!fp2_is_zero(theta_coord_const(got, coord)) || !fp2_is_zero(theta_coord_const(want, coord))) {
                printf("projective theta mismatch point=%d: no common nonzero coordinate\n", point);
                return 0;
            }
        }
        return 1;
    }

    for (int coord = 0; coord < 4; coord++) {
        fp2_mul(&lhs, theta_coord_const(got, coord), theta_coord_const(want, base));
        fp2_mul(&rhs, theta_coord_const(want, coord), theta_coord_const(got, base));
        if (!fp2_is_equal(&lhs, &rhs)) {
            printf("projective theta mismatch point=%d coord=%d base=%d\n", point, coord, base);
            return 0;
        }
    }
    return 1;
}

static int
compare_theta_pair_projective(const theta_point_t got[2], const theta_point_t want[2])
{
    for (int point = 0; point < 2; point++) {
        if (!compare_theta_point_projective(&got[point], &want[point], point)) {
            return 0;
        }
    }
    return 1;
}

static int
compare_theta_four(const theta_point_t got[4], const theta_point_t want[4])
{
    for (int point = 0; point < 4; point++) {
        for (int coord = 0; coord < 4; coord++) {
            if (!fp2_is_equal(theta_coord_const(&got[point], coord), theta_coord_const(&want[point], coord))) {
                printf("ProductToTheta4x mismatch point=%d coord=%d\n", point, coord);
                return 0;
            }
        }
    }
    return 1;
}

static void
apply_change_matrix(theta_point_t *out, const theta_gluing_t *phi, const fp2_t in[4])
{
    fp2_t acc, term;

    for (int row = 0; row < 4; row++) {
        fp2_mul(&acc, in, gluing_matrix_coord_const(phi, row, 0));
        for (int col = 1; col < 4; col++) {
            fp2_mul(&term, &in[col], gluing_matrix_coord_const(phi, row, col));
            fp2_add(&acc, &acc, &term);
        }
        fp2_copy(theta_coord(out, row), &acc);
    }
}

static void
ref_gluing_eval_components(theta_point_t out[2],
                           const add_components_t comp[4],
                           const fp2_t yy[2],
                           const fp2_t xx[2],
                           const theta_gluing_t *phi)
{
    fp2_t u1p, u2p, u1m, u2m, Up_in[4], Um_in[4];
    theta_point_t Up, Um, D, T;

    for (int point = 0; point < 2; point++) {
        const add_components_t *c1 = &comp[2 * point];
        const add_components_t *c2 = &comp[2 * point + 1];

        fp2_add(&u1p, &c1->u, &c1->v);
        fp2_add(&u2p, &c2->u, &c2->v);
        fp2_sub(&u1m, &c1->u, &c1->v);
        fp2_sub(&u2m, &c2->u, &c2->v);

        fp2_mul(&Up_in[0], &u1p, &u2p);
        fp2_mul(&Up_in[1], &u1p, &c2->w);
        fp2_mul(&Up_in[2], &c1->w, &u2p);
        fp2_mul(&Up_in[3], &c1->w, &c2->w);

        fp2_mul(&Um_in[0], &u1m, &u2m);
        fp2_mul(&Um_in[1], &u1m, &c2->w);
        fp2_mul(&Um_in[2], &c1->w, &u2m);
        fp2_mul(&Um_in[3], &c1->w, &c2->w);

        apply_change_matrix(&Up, phi, Up_in);
        apply_change_matrix(&Um, phi, Um_in);

        fp2_mul(&D.x, &Up.x, &Um.x);
        fp2_mul(&D.y, &Up.y, &Um.y);
        fp2_mul(&D.z, &Up.z, &Um.z);
        fp2_mul(&D.t, &Up.t, &Um.t);

        hadamard(&T, &D);
        fp2_mul(&T.x, &T.x, &yy[point]);
        fp2_mul(&T.y, &T.y, &yy[point]);
        fp2_mul(&T.z, &T.z, &xx[point]);
        fp2_mul(&T.t, &T.t, &xx[point]);
        hadamard(&out[point], &T);
    }
}

// Independent scalar transcription of SQIsign-on-ARM Algorithm 13.  Unlike
// ref_gluing_eval_components(), this keeps U and V separate through N and
// forms S(N*U)-S(N*V).
static void
ref_gluing_eval_components_sqisign(theta_point_t out[2],
                                   const add_components_t comp[4],
                                   const fp2_t yy[2],
                                   const fp2_t xx[2],
                                   const theta_gluing_t *phi)
{
    fp2_t cross1, cross2, U_in[4], V_in[4];
    theta_point_t NU, NV, D, T;

    for (int point = 0; point < 2; point++) {
        const add_components_t *c1 = &comp[2 * point];
        const add_components_t *c2 = &comp[2 * point + 1];

        fp2_mul(&U_in[0], &c1->u, &c2->u);
        fp2_mul(&cross1, &c1->v, &c2->v);
        fp2_add(&U_in[0], &U_in[0], &cross1);
        fp2_mul(&U_in[1], &c1->u, &c2->w);
        fp2_mul(&U_in[2], &c1->w, &c2->u);
        fp2_mul(&U_in[3], &c1->w, &c2->w);

        fp2_add(&cross1, &c1->u, &c1->v);
        fp2_add(&cross2, &c2->u, &c2->v);
        fp2_mul(&V_in[0], &cross1, &cross2);
        fp2_sub(&V_in[0], &V_in[0], &U_in[0]);
        fp2_mul(&V_in[1], &c1->v, &c2->w);
        fp2_mul(&V_in[2], &c1->w, &c2->v);
        fp2_set_zero(&V_in[3]);

        apply_change_matrix(&NU, phi, U_in);
        apply_change_matrix(&NV, phi, V_in);
        fp2_sqr(&D.x, &NU.x);
        fp2_sqr(&D.y, &NU.y);
        fp2_sqr(&D.z, &NU.z);
        fp2_sqr(&D.t, &NU.t);
        fp2_sqr(&T.x, &NV.x);
        fp2_sqr(&T.y, &NV.y);
        fp2_sqr(&T.z, &NV.z);
        fp2_sqr(&T.t, &NV.t);
        fp2_sub(&D.x, &D.x, &T.x);
        fp2_sub(&D.y, &D.y, &T.y);
        fp2_sub(&D.z, &D.z, &T.z);
        fp2_sub(&D.t, &D.t, &T.t);

        hadamard(&T, &D);
        fp2_mul(&T.x, &T.x, &yy[point]);
        fp2_mul(&T.y, &T.y, &yy[point]);
        fp2_mul(&T.z, &T.z, &xx[point]);
        fp2_mul(&T.t, &T.t, &xx[point]);
        hadamard(&out[point], &T);
    }
}

static void
pack_yyxx_2x(vfp2_t *out, const fp2_t yy[2], const fp2_t xx[2])
{
    fp2_51t Y[2], X[2];

    for (int point = 0; point < 2; point++) {
        fp2_64to51_local(&Y[point], &yy[point]);
        fp2_64to51_local(&X[point], &xx[point]);
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        out->re.limb[i] = _SET(Y[0].re[i], Y[0].re[i], X[0].re[i], X[0].re[i],
                               Y[1].re[i], Y[1].re[i], X[1].re[i], X[1].re[i]);
        out->im.limb[i] = _SET(Y[0].im[i], Y[0].im[i], X[0].im[i], X[0].im[i],
                               Y[1].im[i], Y[1].im[i], X[1].im[i], X[1].im[i]);
    }
}

static int
compare_change_matrix(const theta_gluing_t *got, const theta_gluing_t *want)
{
    for (int row = 0; row < 4; row++) {
        for (int col = 0; col < 4; col++) {
            if (!fp2_is_equal(gluing_matrix_coord_const(got, row, col),
                              gluing_matrix_coord_const(want, row, col))) {
                printf("change-of-basis matrix mismatch row=%d col=%d\n", row, col);
                return 0;
            }
        }
    }
    return 1;
}

static void
ref_gluing_codomain_lanes(fp2_t want[8], const theta_point_t T[2])
{
    theta_point_t F[2];

    to_squared_theta(&F[0], &T[0]);
    to_squared_theta(&F[1], &T[1]);

    fp2_mul(&want[0], &F[0].x, &F[1].x);  // alpha
    fp2_mul(&want[1], &F[0].y, &F[1].x);  // beta
    fp2_mul(&want[2], &F[0].x, &F[1].z);  // gamma
    fp2_mul(&want[3], &F[0].z, &F[1].x);  // eta
    fp2_mul(&want[4], &F[0].y, &F[1].z);  // alpha_inv
    fp2_copy(&want[5], &want[2]);         // gamma
    fp2_copy(&want[6], &want[1]);         // beta
    fp2_set_zero(&want[7]);
}

static int
compare_codomain_lanes(const vfp2_t *got, const fp2_t want[8])
{
    fp2_51t got51;
    fp2_t got64;

    for (int lane = 0; lane < 8; lane++) {
        const int ch = 7 - lane;

        get_channel_8x1w(got51.re, &got->re, ch);
        get_channel_8x1w(got51.im, &got->im, ch);
        fp2_51to64_local(&got64, &got51);
        if (!fp2_is_equal(&got64, &want[lane])) {
            printf("gluing_codomain_lowlat_1x8x1x1w mismatch lane=%d\n", lane);
            return 0;
        }
    }
    return 1;
}

static uint64_t
bench_ref_gluing_codomain_2x(const theta_gluing_t *phi, const theta_couple_point_t T[2], int reps)
{
    theta_point_t theta_T[2];
    fp2_t out[8];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        base_change(&theta_T[0], phi, &T[0]);
        base_change(&theta_T[1], phi, &T[1]);
        ref_gluing_codomain_lanes(out, theta_T);
        bench_sink ^= out[0].re[0];
        bench_sink ^= out[3].im[0];
        bench_sink ^= out[4].re[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_gluing_codomain_2x(const vfp2_t packed_T[THETA_PRODUCT_2X_WORDS],
                         const vfp2_t packed_N[THETA_MATRIX_COLUMNS],
                         int reps)
{
    vfp2_t out;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        gluing_codomain_lowlat_1x8x1x1w(&out, packed_T, packed_N);
        bench_sink ^= ((uint64_t *)&out.re.limb[0])[0];
        bench_sink ^= ((uint64_t *)&out.im.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_scalar_base_change_4x(const theta_gluing_t *phi, const theta_couple_point_t T[4], int reps)
{
    theta_point_t out[4];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        for (int point = 0; point < 4; point++) {
            base_change(&out[point], phi, &T[point]);
            bench_sink ^= out[point].x.re[0];
        }
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_ref_change_of_basis(theta_gluing_t *phi, int reps)
{
    theta_gluing_t out = *phi;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        ref_change_of_basis_fragment(&out);
        bench_sink ^= out.M00.re[0];
        bench_sink ^= out.M33.im[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_ref_change_of_basis_from8(theta_gluing_t *phi,
                                const theta_couple_point_t *K1_8,
                                const theta_couple_point_t *K2_8,
                                int reps)
{
    theta_gluing_t out = *phi;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        double_couple_point(&out.K1_4, &out.domain, K1_8);
        double_couple_point(&out.K2_4, &out.domain, K2_8);
        ref_change_of_basis_fragment(&out);
        bench_sink ^= out.M00.re[0];
        bench_sink ^= out.M33.im[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_changeofbasis_packed_1x8x1x1w(const fp8_51 *K8X,
                                    const fp8_51 *K8Z,
                                    const fp8_51 *A24v,
                                    const fp8_51 *C24v,
                                    int reps)
{
    vfp2_t out[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        gluing_changeofbasis_packed_1x8x1x1w(out, K8X, K8Z, A24v, C24v);
        bench_sink ^= ((uint64_t *)&out[THETA_MATRIX_XY][0].re.limb[0])[0];
        bench_sink ^= ((uint64_t *)&out[THETA_MATRIX_ZT][3].im.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_gluing_2x_as_4x(const vfp2_t packed_T[2][THETA_PRODUCT_2X_WORDS],
                     const vfp2_t packed_N[THETA_MATRIX_COLUMNS],
                     int reps)
{
    theta_point_2x51_t out0, out1;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        gluing_product_to_theta_2x(&out0, packed_T[0], packed_N);
        gluing_product_to_theta_2x(&out1, packed_T[1], packed_N);
        bench_sink ^= ((uint64_t *)&out0.c.re.limb[0])[0];
        bench_sink ^= ((uint64_t *)&out1.c.re.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_gluing_4x(const vfp2_t packed_T[THETA_PRODUCT_4X_WORDS],
                const vfp2_t packed_N[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS],
                int reps)
{
    vfp2_t out[THETA_POINT_4X_WORDS];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        gluing_product_to_theta_4x(out, packed_T, packed_N);
        bench_sink ^= ((uint64_t *)&out[THETA_4X_XY].re.limb[0])[0];
        bench_sink ^= ((uint64_t *)&out[THETA_4X_ZT].re.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_ref_gluing_eval_special_2x(const theta_gluing_t *phi,
                                 const theta_couple_point_t T[2],
                                 int reps)
{
    theta_point_t out0, out1;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        gluing_eval_point_special_case(&out0, &T[0], phi);
        gluing_eval_point_special_case(&out1, &T[1], phi);
        bench_sink ^= out0.x.re[0];
        bench_sink ^= out1.x.re[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_gluing_eval_special_2x(const vfp2_t packed_T[THETA_PRODUCT_2X_WORDS],
                             const theta_point_2x51_t *packed_I,
                             const vfp2_t packed_N[THETA_MATRIX_COLUMNS],
                             int reps)
{
    theta_point_2x51_t out;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        gluing_eval_special_2x(&out, packed_T, packed_I, packed_N);
        bench_sink ^= ((uint64_t *)&out.c.re.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static void
make_matrix(theta_gluing_t *phi, int round)
{
    memset(phi, 0, sizeof(*phi));
    for (int row = 0; row < 4; row++) {
        for (int col = 0; col < 4; col++) {
            fp2_set_pair(gluing_matrix_coord(phi, row, col),
                         (digit_t)(3 + 17 * round + 11 * row + 5 * col),
                         (digit_t)(7 + 19 * round + 13 * row + 3 * col));
        }
    }
}

static void
ref_change_of_basis_fragment(theta_gluing_t *phi)
{
    fp2_t M1100, M1101, M1110, M1111;
    fp2_t M1200, M1201, M1210, M1211;
    fp2_t M2100, M2101, M2110, M2111;
    fp2_t M2200, M2201, M2210, M2211;
    fp2_t t001, t101, t002, t102, temp, temp_fp;
    ec_point_t P11, P12, P21, P22;
    fp2_t t[8];

    ec_dbl(&P11, &phi->domain.E1, &phi->K1_4.P1);
    ec_dbl(&P12, &phi->domain.E2, &phi->K1_4.P2);
    ec_dbl(&P21, &phi->domain.E1, &phi->K2_4.P1);
    ec_dbl(&P22, &phi->domain.E2, &phi->K2_4.P2);

    fp2_copy(&t[0], &phi->K1_4.P1.z);
    fp2_copy(&t[1], &phi->K1_4.P2.z);
    fp2_copy(&t[2], &phi->K2_4.P1.z);
    fp2_copy(&t[3], &phi->K2_4.P2.z);

    fp2_mul(&t[4], &phi->K1_4.P1.x, &P11.z);
    fp2_mul(&temp_fp, &phi->K1_4.P1.z, &P11.x);
    fp2_sub(&t[4], &t[4], &temp_fp);
    fp2_mul(&t[5], &phi->K1_4.P2.x, &P12.z);
    fp2_mul(&temp_fp, &phi->K1_4.P2.z, &P12.x);
    fp2_sub(&t[5], &t[5], &temp_fp);
    fp2_mul(&t[6], &phi->K2_4.P1.x, &P21.z);
    fp2_mul(&temp_fp, &phi->K2_4.P1.z, &P21.x);
    fp2_sub(&t[6], &t[6], &temp_fp);
    fp2_mul(&t[7], &phi->K2_4.P2.x, &P22.z);
    fp2_mul(&temp_fp, &phi->K2_4.P2.z, &P22.x);
    fp2_sub(&t[7], &t[7], &temp_fp);

    fp2_batched_inv(t, 8);

    fp2_mul(&temp_fp, &phi->K1_4.P1.x, &t[0]);
    fp2_mul(&M1110, &phi->K1_4.P1.x, &P11.x);
    fp2_mul(&M1110, &M1110, &t[4]);
    fp2_sub(&M1110, &M1110, &temp_fp);
    fp2_mul(&temp_fp, &phi->K1_4.P2.x, &t[1]);
    fp2_mul(&M1210, &phi->K1_4.P2.x, &P12.x);
    fp2_mul(&M1210, &M1210, &t[5]);
    fp2_sub(&M1210, &M1210, &temp_fp);
    fp2_mul(&temp_fp, &phi->K2_4.P1.x, &t[2]);
    fp2_mul(&M2110, &phi->K2_4.P1.x, &P21.x);
    fp2_mul(&M2110, &M2110, &t[6]);
    fp2_sub(&M2110, &M2110, &temp_fp);
    fp2_mul(&temp_fp, &phi->K2_4.P2.x, &t[3]);
    fp2_mul(&M2210, &phi->K2_4.P2.x, &P22.x);
    fp2_mul(&M2210, &M2210, &t[7]);
    fp2_sub(&M2210, &M2210, &temp_fp);

    fp2_mul(&M1111, &P11.x, &t[4]);
    fp2_mul(&M1111, &M1111, &phi->K1_4.P1.z);
    fp2_mul(&M1211, &P12.x, &t[5]);
    fp2_mul(&M1211, &M1211, &phi->K1_4.P2.z);
    fp2_mul(&M2111, &P21.x, &t[6]);
    fp2_mul(&M2111, &M2111, &phi->K2_4.P1.z);
    fp2_mul(&M2211, &P22.x, &t[7]);
    fp2_mul(&M2211, &M2211, &phi->K2_4.P2.z);

    fp2_neg(&M1100, &M1111);
    fp2_neg(&M1200, &M1211);
    fp2_neg(&M2100, &M2111);
    fp2_neg(&M2200, &M2211);

    fp2_mul(&M1101, &P11.z, &t[4]);
    fp2_mul(&M1101, &M1101, &phi->K1_4.P1.z);
    fp2_neg(&M1101, &M1101);
    fp2_mul(&M1201, &P12.z, &t[5]);
    fp2_mul(&M1201, &M1201, &phi->K1_4.P2.z);
    fp2_neg(&M1201, &M1201);
    fp2_mul(&M2101, &P21.z, &t[6]);
    fp2_mul(&M2101, &M2101, &phi->K2_4.P1.z);
    fp2_neg(&M2101, &M2101);
    fp2_mul(&M2201, &P22.z, &t[7]);
    fp2_mul(&M2201, &M2201, &phi->K2_4.P2.z);
    fp2_neg(&M2201, &M2201);

    fp2_mul(&t001, &M1100, &M2100);
    fp2_mul(&temp, &M1101, &M2110);
    fp2_add(&t001, &t001, &temp);
    fp2_mul(&t101, &M1110, &M2100);
    fp2_mul(&temp, &M1111, &M2110);
    fp2_add(&t101, &t101, &temp);
    fp2_mul(&t002, &M1200, &M2200);
    fp2_mul(&temp, &M1201, &M2210);
    fp2_add(&t002, &t002, &temp);
    fp2_mul(&t102, &M1210, &M2200);
    fp2_mul(&temp, &M1211, &M2210);
    fp2_add(&t102, &t102, &temp);

    fp2_set_one(&phi->M00);
    fp2_mul(&temp, &t001, &t002);
    fp2_add(&phi->M00, &phi->M00, &temp);
    fp2_mul(&temp, &M2100, &M2200);
    fp2_add(&phi->M00, &phi->M00, &temp);
    fp2_mul(&temp, &M1100, &M1200);
    fp2_add(&phi->M00, &phi->M00, &temp);
    fp2_mul(&phi->M01, &t001, &t102);
    fp2_mul(&temp, &M2100, &M2210);
    fp2_add(&phi->M01, &phi->M01, &temp);
    fp2_mul(&temp, &M1100, &M1210);
    fp2_add(&phi->M01, &phi->M01, &temp);
    fp2_mul(&phi->M02, &t101, &t002);
    fp2_mul(&temp, &M2110, &M2200);
    fp2_add(&phi->M02, &phi->M02, &temp);
    fp2_mul(&temp, &M1110, &M1200);
    fp2_add(&phi->M02, &phi->M02, &temp);
    fp2_mul(&phi->M03, &t101, &t102);
    fp2_mul(&temp, &M2110, &M2210);
    fp2_add(&phi->M03, &phi->M03, &temp);
    fp2_mul(&temp, &M1110, &M1210);
    fp2_add(&phi->M03, &phi->M03, &temp);

    fp2_mul(&temp, &M2201, &phi->M01);
    fp2_mul(&phi->M10, &M2200, &phi->M00);
    fp2_add(&phi->M10, &phi->M10, &temp);
    fp2_mul(&temp, &M2211, &phi->M01);
    fp2_mul(&phi->M11, &M2210, &phi->M00);
    fp2_add(&phi->M11, &phi->M11, &temp);
    fp2_mul(&temp, &M2201, &phi->M03);
    fp2_mul(&phi->M12, &M2200, &phi->M02);
    fp2_add(&phi->M12, &phi->M12, &temp);
    fp2_mul(&temp, &M2211, &phi->M03);
    fp2_mul(&phi->M13, &M2210, &phi->M02);
    fp2_add(&phi->M13, &phi->M13, &temp);

    fp2_mul(&temp, &M1101, &phi->M02);
    fp2_mul(&phi->M20, &M1100, &phi->M00);
    fp2_add(&phi->M20, &phi->M20, &temp);
    fp2_mul(&temp, &M1101, &phi->M03);
    fp2_mul(&phi->M21, &M1100, &phi->M01);
    fp2_add(&phi->M21, &phi->M21, &temp);
    fp2_mul(&temp, &M1111, &phi->M02);
    fp2_mul(&phi->M22, &M1110, &phi->M00);
    fp2_add(&phi->M22, &phi->M22, &temp);
    fp2_mul(&temp, &M1111, &phi->M03);
    fp2_mul(&phi->M23, &M1110, &phi->M01);
    fp2_add(&phi->M23, &phi->M23, &temp);

    fp2_mul(&temp, &M1101, &phi->M12);
    fp2_mul(&phi->M30, &M1100, &phi->M10);
    fp2_add(&phi->M30, &phi->M30, &temp);
    fp2_mul(&temp, &M1101, &phi->M13);
    fp2_mul(&phi->M31, &M1100, &phi->M11);
    fp2_add(&phi->M31, &phi->M31, &temp);
    fp2_mul(&temp, &M1111, &phi->M12);
    fp2_mul(&phi->M32, &M1110, &phi->M10);
    fp2_add(&phi->M32, &phi->M32, &temp);
    fp2_mul(&temp, &M1111, &phi->M13);
    fp2_mul(&phi->M33, &M1110, &phi->M11);
    fp2_add(&phi->M33, &phi->M33, &temp);
}

static void
make_jac_addcomponents_fixture(ec_curve_t *curve, jac_point_t P[4], jac_point_t Q[4])
{
    memset(curve, 0, sizeof(*curve));
    fp2_set_one(&curve->C);
    fp2_set_pair(&curve->A, 101, 103);

    for (int lane = 0; lane < 4; lane++) {
        digit_t p = (digit_t)(11 + 31 * lane);
        digit_t q = (digit_t)(19 + 37 * lane);

        fp2_set_pair(&P[lane].x, p, (digit_t)(p + 1));
        fp2_set_pair(&P[lane].y, (digit_t)(p + 3), (digit_t)(p + 5));
        fp2_set_pair(&P[lane].z, (digit_t)(p + 7), (digit_t)(p + 11));
        fp2_set_pair(&Q[lane].x, q, (digit_t)(q + 1));
        fp2_set_pair(&Q[lane].y, (digit_t)(q + 3), (digit_t)(q + 5));
        fp2_set_pair(&Q[lane].z, (digit_t)(q + 7), (digit_t)(q + 11));
    }
}

static int
check_jac_addcomponents_4x2x1w(void)
{
    ec_curve_t curve;
    jac_point_t P[4], Q[4];
    add_components_t want[4];
    fp2_t A[4], got_u[4], got_v[4], got_w[4];
    fp8_51 PX, PY, PZ, QX, QY, QZ, Av, U, V, W;

    make_jac_addcomponents_fixture(&curve, P, Q);
    for (int lane = 0; lane < 4; lane++) {
        jac_to_xz_add_components(&want[lane], &P[lane], &Q[lane], &curve);
        fp2_copy(&A[lane], &curve.A);
    }

    pack_jac_4x2x1w(&PX, &PY, &PZ, P);
    pack_jac_4x2x1w(&QX, &QY, &QZ, Q);
    pack_fp2_4x2x1w(&Av, A);
    jac_addcomponents_4x2x1w(&U, &V, &W, &PX, &PY, &PZ, &QX, &QY, &QZ, &Av);
    unpack_fp2_4x2x1w(got_u, &U);
    unpack_fp2_4x2x1w(got_v, &V);
    unpack_fp2_4x2x1w(got_w, &W);

    for (int lane = 0; lane < 4; lane++) {
        if (!fp2_is_equal(&got_u[lane], &want[lane].u)) {
            printf("jac_addcomponents_4x2x1w u mismatch lane=%d\n", lane);
            return 0;
        }
        if (!fp2_is_equal(&got_v[lane], &want[lane].v)) {
            printf("jac_addcomponents_4x2x1w v mismatch lane=%d\n", lane);
            return 0;
        }
        if (!fp2_is_equal(&got_w[lane], &want[lane].w)) {
            printf("jac_addcomponents_4x2x1w w mismatch lane=%d\n", lane);
            return 0;
        }
    }
    return 1;
}

static uint64_t
bench_ref_gluing_eval_components_2x(const add_components_t comp[4],
                                    const fp2_t yy[2],
                                    const fp2_t xx[2],
                                    const theta_gluing_t *phi,
                                    int reps)
{
    theta_point_t out[2];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        ref_gluing_eval_components(out, comp, yy, xx, phi);
        bench_sink ^= out[0].x.re[0];
        bench_sink ^= out[0].z.im[0];
        bench_sink ^= out[1].y.re[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_gluing_eval_components_2x(const fp8_51 *U,
                                const fp8_51 *V,
                                const fp8_51 *W,
                                const vfp2_t *yyxx,
                                const vfp2_t N[THETA_MATRIX_COLUMNS],
                                int reps)
{
    theta_point_2x51_t out;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        gluing_eval_components_2x(&out, U, V, W, yyxx, N);
        bench_sink ^= ((uint64_t *)&out.c.re.limb[0])[0];
        bench_sink ^= ((uint64_t *)&out.c.im.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_gluing_eval_components_sqisign_2x(const fp8_51 *U,
                                        const fp8_51 *V,
                                        const fp8_51 *W,
                                        const vfp2_t *yyxx,
                                        const vfp2_t N[THETA_MATRIX_COLUMNS],
                                        int reps)
{
    theta_point_2x51_t out;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        gluing_eval_components_sqisign_2x(&out, U, V, W, yyxx, N);
        bench_sink ^= ((uint64_t *)&out.c.re.limb[0])[0];
        bench_sink ^= ((uint64_t *)&out.c.im.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static int
check_gluing_eval_components_2x(void)
{
    theta_gluing_t phi;
    vfp2_t packed_N[THETA_MATRIX_COLUMNS];
    theta_point_2x51_t packed_out;
    theta_point_t got[2], want[2];
    ec_curve_t curve;
    jac_point_t P[4], Q[4];
    add_components_t comp[4];
    fp2_t A[4], yy[2], xx[2];
    fp8_51 PX, PY, PZ, QX, QY, QZ, Av, U, V, W;
    vfp2_t yyxx;

    for (int round = 0; round < 6; round++) {
        make_matrix(&phi, round + 3);
        make_jac_addcomponents_fixture(&curve, P, Q);
        fp2_set_pair(&yy[0], (digit_t)(307 + round), (digit_t)(311 + round));
        fp2_set_pair(&xx[0], (digit_t)(313 + round), (digit_t)(317 + round));
        fp2_set_pair(&yy[1], (digit_t)(331 + round), (digit_t)(337 + round));
        fp2_set_pair(&xx[1], (digit_t)(347 + round), (digit_t)(349 + round));

        for (int lane = 0; lane < 4; lane++) {
            jac_to_xz_add_components(&comp[lane], &P[lane], &Q[lane], &curve);
            fp2_copy(&A[lane], &curve.A);
        }

        ref_gluing_eval_components(want, comp, yy, xx, &phi);
        pack_jac_4x2x1w(&PX, &PY, &PZ, P);
        pack_jac_4x2x1w(&QX, &QY, &QZ, Q);
        pack_fp2_4x2x1w(&Av, A);
        jac_addcomponents_4x2x1w(&U, &V, &W, &PX, &PY, &PZ, &QX, &QY, &QZ, &Av);
        pack_change_matrix_2x(packed_N, &phi);
        pack_yyxx_2x(&yyxx, yy, xx);
        gluing_eval_components_2x(&packed_out, &U, &V, &W, &yyxx, packed_N);
        unpack_2x(got, &packed_out);

        if (!compare_theta_pair(got, want)) {
            printf("gluing_eval_components_2x round=%d\n", round);
            return 0;
        }
    }
    return 1;
}

static int
check_gluing_eval_sqisign_2x(void)
{
    theta_gluing_t phi;
    vfp2_t packed_N[THETA_MATRIX_COLUMNS];
    theta_point_2x51_t packed_out, packed_full, packed_poke;
    theta_point_t got[2], full[2], poke[2], want[2];
    ec_curve_t curve;
    jac_point_t P[4], Q[4];
    add_components_t comp[4];
    fp2_t A[4], yy[2], xx[2];
    fp8_51 PX, PY, PZ, QX, QY, QZ, Av, U, V, W;
    vfp2_t yyxx;

    for (int round = 0; round < 6; round++) {
        make_matrix(&phi, round + 9);
        make_jac_addcomponents_fixture(&curve, P, Q);
        fp2_set_pair(&yy[0], (digit_t)(401 + round), (digit_t)(409 + round));
        fp2_set_pair(&xx[0], (digit_t)(419 + round), (digit_t)(421 + round));
        fp2_set_pair(&yy[1], (digit_t)(431 + round), (digit_t)(433 + round));
        fp2_set_pair(&xx[1], (digit_t)(439 + round), (digit_t)(443 + round));

        for (int lane = 0; lane < 4; lane++) {
            jac_to_xz_add_components(&comp[lane], &P[lane], &Q[lane], &curve);
            fp2_copy(&A[lane], &curve.A);
        }

        ref_gluing_eval_components_sqisign(want, comp, yy, xx, &phi);
        pack_jac_4x2x1w(&PX, &PY, &PZ, P);
        pack_jac_4x2x1w(&QX, &QY, &QZ, Q);
        pack_fp2_4x2x1w(&Av, A);
        jac_addcomponents_4x2x1w(&U, &V, &W, &PX, &PY, &PZ, &QX, &QY, &QZ, &Av);
        pack_change_matrix_2x(packed_N, &phi);
        pack_yyxx_2x(&yyxx, yy, xx);

        gluing_eval_components_sqisign_2x(&packed_out, &U, &V, &W, &yyxx, packed_N);
        unpack_2x(got, &packed_out);
        if (!compare_theta_pair(got, want)) {
            printf("gluing_eval_components_sqisign_2x round=%d\n", round);
            return 0;
        }
        gluing_eval_components_2x(&packed_poke, &U, &V, &W, &yyxx, packed_N);
        unpack_2x(poke, &packed_poke);
        if (!compare_theta_pair(got, poke)) {
            printf("SQIsign U/V vs POKE U+V/U-V components round=%d\n", round);
            return 0;
        }

        gluing_eval_sqisign_2x(&packed_full,
                               &PX, &PY, &PZ,
                               &QX, &QY, &QZ,
                               &Av, &yyxx, packed_N);
        unpack_2x(full, &packed_full);
        if (!compare_theta_pair(full, want)) {
            printf("gluing_eval_sqisign_2x round=%d\n", round);
            return 0;
        }
        if (!compare_theta_pair(full, poke)) {
            printf("SQIsign U/V full vs POKE U+V/U-V components round=%d\n", round);
            return 0;
        }
    }
    return 1;
}

static const ec_curve_t *
legacy_lane_curve(const theta_gluing_t *phi, int lane)
{
    return (lane & 1) ? &phi->domain.E2 : &phi->domain.E1;
}

static void
legacy_eval_from_jac(theta_point_t out[2], const theta_gluing_t *phi, const jac_point_t P[4])
{
    theta_couple_point_t P_xz, Pt_xz;
    jac_point_t sum;

    for (int point = 0; point < 2; point++) {
        int left = 2 * point;
        int right = left + 1;

        jac_to_xz(&P_xz.P1, &P[left]);
        jac_to_xz(&P_xz.P2, &P[right]);
        ADD(&sum, &P[left], &phi->xyK1_4.P1, &phi->domain.E1);
        jac_to_xz(&Pt_xz.P1, &sum);
        ADD(&sum, &P[right], &phi->xyK1_4.P2, &phi->domain.E2);
        jac_to_xz(&Pt_xz.P2, &sum);
        gluing_eval_point(&out[point], &P_xz, &Pt_xz, phi);
    }
}

static void
legacy_components_from_jac(add_components_t comp[4], fp2_t A[4], const theta_gluing_t *phi, const jac_point_t P[4], const jac_point_t K[4])
{
    for (int lane = 0; lane < 4; lane++) {
        const ec_curve_t *curve = legacy_lane_curve(phi, lane);
        jac_to_xz_add_components(&comp[lane], &P[lane], &K[lane], curve);
        fp2_copy(&A[lane], &curve->A);
    }
}

static uint64_t
bench_ref_oracle_gluing_eval_2x(const theta_gluing_t *phi,
                                const jac_point_t P[4],
                                const jac_point_t K[4],
                                const fp2_t yy[2],
                                const fp2_t xx[2],
                                int reps)
{
    add_components_t comp[4];
    theta_point_t out[2];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        for (int lane = 0; lane < 4; lane++) {
            jac_to_xz_add_components(&comp[lane], &P[lane], &K[lane], legacy_lane_curve(phi, lane));
        }
        ref_gluing_eval_components(out, comp, yy, xx, phi);
        bench_sink ^= out[0].x.re[0];
        bench_sink ^= out[0].z.im[0];
        bench_sink ^= out[1].y.re[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_ref_legacy_gluing_eval_2x(const theta_gluing_t *phi, const jac_point_t P[4], int reps)
{
    theta_point_t out[2];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        legacy_eval_from_jac(out, phi, P);
        bench_sink ^= out[0].x.re[0];
        bench_sink ^= out[0].z.im[0];
        bench_sink ^= out[1].y.re[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_vec_legacy_gluing_eval_2x(const fp8_51 *PX,
                                const fp8_51 *PY,
                                const fp8_51 *PZ,
                                const fp8_51 *QX,
                                const fp8_51 *QY,
                                const fp8_51 *QZ,
                                const fp8_51 *Av,
                                const vfp2_t *yyxx,
                                const vfp2_t N[THETA_MATRIX_COLUMNS],
                                int reps)
{
    fp8_51 U, V, W;
    theta_point_2x51_t out;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        gluing_eval_2x(&out, PX, PY, PZ, QX, QY, QZ, Av, yyxx, N);
        bench_sink ^= ((uint64_t *)&out.c.re.limb[0])[0];
        bench_sink ^= ((uint64_t *)&out.c.im.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_vec_sqisign_gluing_eval_2x(const fp8_51 *PX,
                                 const fp8_51 *PY,
                                 const fp8_51 *PZ,
                                 const fp8_51 *QX,
                                 const fp8_51 *QY,
                                 const fp8_51 *QZ,
                                 const fp8_51 *Av,
                                 const vfp2_t *yyxx,
                                 const vfp2_t N[THETA_MATRIX_COLUMNS],
                                 int reps)
{
    theta_point_2x51_t out;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        gluing_eval_sqisign_2x(&out, PX, PY, PZ, QX, QY, QZ, Av, yyxx, N);
        bench_sink ^= ((uint64_t *)&out.c.re.limb[0])[0];
        bench_sink ^= ((uint64_t *)&out.c.im.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static int
compare_u64_ascending(const void *left, const void *right)
{
    uint64_t a = *(const uint64_t *)left;
    uint64_t b = *(const uint64_t *)right;

    return (a > b) - (a < b);
}

static int
compare_double_ascending(const void *left, const void *right)
{
    double a = *(const double *)left;
    double b = *(const double *)right;

    return (a > b) - (a < b);
}

static double
median_u64_samples(uint64_t *samples, int count)
{
    qsort(samples, (size_t)count, sizeof(*samples), compare_u64_ascending);
    if ((count & 1) != 0) {
        return (double)samples[count / 2];
    }
    return ((double)samples[count / 2 - 1] + (double)samples[count / 2]) / 2.0;
}

static double
median_double_samples(double *samples, int count)
{
    qsort(samples, (size_t)count, sizeof(*samples), compare_double_ascending);
    if ((count & 1) != 0) {
        return samples[count / 2];
    }
    return (samples[count / 2 - 1] + samples[count / 2]) / 2.0;
}

static int
make_real_gluing_eval_fixture(theta_gluing_t *phi, jac_point_t P[4], jac_point_t K[4], fp2_t A[4], fp2_t yy[2], fp2_t xx[2])
{
    theta_couple_curve_t E12;
    ec_basis_t basis;
    jac_point_t xyP, xyQ, xyP8, xyQ8;
    theta_couple_jac_point_t xyK1_8, xyK2_8;
    theta_point_t TT1, TT2;
    fp2_t gamma, eta;

    E12.E1 = CURVE_E0;
    E12.E2 = CURVE_E0;
    copy_point(&basis.P, &BASIS_EVEN.P);
    copy_point(&basis.Q, &BASIS_EVEN.Q);
    copy_point(&basis.PmQ, &BASIS_EVEN.PmQ);
    lift_basis(&xyP, &xyQ, &basis, &E12.E1);

    xyP8 = xyP;
    xyQ8 = xyQ;
    for (int i = 0; i < TORSION_PLUS_EVEN_POWER - 3; i++) {
        DBL(&xyP8, &xyP8, &E12.E1);
        DBL(&xyQ8, &xyQ8, &E12.E1);
    }

    xyK1_8.P1 = xyP8;
    xyK1_8.P2 = xyQ8;
    xyK2_8.P1 = xyQ8;
    xyK2_8.P2 = xyP8;
    gluing_comput(phi, &E12, &xyK1_8, &xyK2_8);
    if (phi->zero_idx != 3) {
        printf("real gluing fixture zero_idx=%d; current packed J' test expects zero_idx=3\n", phi->zero_idx);
        return 0;
    }

    P[0] = xyP;
    P[1] = xyQ;
    P[2] = xyQ;
    P[3] = xyP;
    K[0] = xyK1_8.P1;
    K[1] = xyK1_8.P2;
    K[2] = xyK1_8.P1;
    K[3] = xyK1_8.P2;
    fp2_copy(&A[0], &phi->domain.E1.A);
    fp2_copy(&A[1], &phi->domain.E2.A);
    fp2_copy(&A[2], &phi->domain.E1.A);
    fp2_copy(&A[3], &phi->domain.E2.A);

    to_squared_theta(&TT1, &phi->T1_8);
    to_squared_theta(&TT2, &phi->T2_8);
    fp2_mul(&gamma, &TT1.x, &TT2.z);
    fp2_mul(&eta, &TT1.z, &TT2.x);
    for (int point = 0; point < 2; point++) {
        fp2_copy(&yy[point], &eta);
        fp2_copy(&xx[point], &gamma);
    }
    return 1;
}

static int
check_gluing_eval_components_vs_legacy_ref(void)
{
    theta_gluing_t phi;
    vfp2_t packed_N[THETA_MATRIX_COLUMNS];
    theta_point_2x51_t packed_out, packed_sqisign;
    theta_point_t got[2], sqisign[2], want[2];
    jac_point_t P[4], K[4];
    add_components_t comp[4];
    fp2_t A[4], yy[2], xx[2];
    fp8_51 PX, PY, PZ, QX, QY, QZ, Av, U, V, W;
    vfp2_t yyxx;

    if (!make_real_gluing_eval_fixture(&phi, P, K, A, yy, xx)) {
        return 0;
    }

    legacy_components_from_jac(comp, A, &phi, P, K);
    legacy_eval_from_jac(want, &phi, P);
    ref_gluing_eval_components(got, comp, yy, xx, &phi);
    if (!compare_theta_pair_projective(got, want)) {
        printf("scalar components vs legacy gluing_eval_point real fixture zero_idx=%d\n", phi.zero_idx);
        return 0;
    }

    pack_jac_4x2x1w(&PX, &PY, &PZ, P);
    pack_jac_4x2x1w(&QX, &QY, &QZ, K);
    pack_fp2_4x2x1w(&Av, A);
    jac_addcomponents_4x2x1w(&U, &V, &W, &PX, &PY, &PZ, &QX, &QY, &QZ, &Av);
    pack_change_matrix_2x(packed_N, &phi);
    pack_yyxx_2x(&yyxx, yy, xx);
    gluing_eval_components_2x(&packed_out, &U, &V, &W, &yyxx, packed_N);
    unpack_2x(got, &packed_out);

    if (!compare_theta_pair_projective(got, want)) {
        printf("gluing_eval_components_2x vs legacy gluing_eval_point real fixture zero_idx=%d\n", phi.zero_idx);
        return 0;
    }

    gluing_eval_components_sqisign_2x(&packed_sqisign, &U, &V, &W, &yyxx, packed_N);
    unpack_2x(sqisign, &packed_sqisign);
    if (!compare_theta_pair(sqisign, got)) {
        printf("SQIsign U/V vs POKE U+V/U-V components real fixture zero_idx=%d\n", phi.zero_idx);
        return 0;
    }
    if (!compare_theta_pair_projective(sqisign, want)) {
        printf("gluing_eval_components_sqisign_2x vs legacy gluing_eval_point real fixture zero_idx=%d\n", phi.zero_idx);
        return 0;
    }

    gluing_eval_2x(&packed_out, &PX, &PY, &PZ, &QX, &QY, &QZ, &Av, &yyxx, packed_N);
    theta_point_t wrapped[2];
    unpack_2x(wrapped, &packed_out);
    if (!compare_theta_pair(wrapped, got)) {
        printf("gluing_eval_2x wrapper mismatch against split vector path real fixture zero_idx=%d\n", phi.zero_idx);
        return 0;
    }
    if (!compare_theta_pair_projective(wrapped, want)) {
        printf("gluing_eval_2x wrapper vs legacy gluing_eval_point real fixture zero_idx=%d\n", phi.zero_idx);
        return 0;
    }

    gluing_eval_sqisign_2x(&packed_sqisign, &PX, &PY, &PZ, &QX, &QY, &QZ, &Av, &yyxx, packed_N);
    theta_point_t sqisign_wrapped[2];
    unpack_2x(sqisign_wrapped, &packed_sqisign);
    if (!compare_theta_pair(sqisign_wrapped, sqisign)) {
        printf("gluing_eval_sqisign_2x wrapper mismatch against split vector path real fixture zero_idx=%d\n", phi.zero_idx);
        return 0;
    }
    if (!compare_theta_pair(sqisign_wrapped, wrapped)) {
        printf("SQIsign U/V vs POKE U+V/U-V full real fixture zero_idx=%d\n", phi.zero_idx);
        return 0;
    }
    if (!compare_theta_pair_projective(sqisign_wrapped, want)) {
        printf("gluing_eval_sqisign_2x wrapper vs legacy gluing_eval_point real fixture zero_idx=%d\n", phi.zero_idx);
        return 0;
    }
    return 1;
}

static uint64_t
bench_ref_jac_addcomponents_4x2x1w(const ec_curve_t *curve, const jac_point_t P[4], const jac_point_t Q[4], int reps)
{
    add_components_t out[4];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        for (int lane = 0; lane < 4; lane++) {
            jac_to_xz_add_components(&out[lane], &P[lane], &Q[lane], curve);
            bench_sink ^= out[lane].u.re[0];
            bench_sink ^= out[lane].v.im[0];
            bench_sink ^= out[lane].w.re[0];
        }
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_jac_addcomponents_4x2x1w(const ec_curve_t *curve, const jac_point_t P[4], const jac_point_t Q[4], int reps)
{
    fp2_t A[4];
    fp8_51 PX, PY, PZ, QX, QY, QZ, Av, U, V, W;
    int64_t start;

    for (int lane = 0; lane < 4; lane++) {
        fp2_copy(&A[lane], &curve->A);
    }
    pack_jac_4x2x1w(&PX, &PY, &PZ, P);
    pack_jac_4x2x1w(&QX, &QY, &QZ, Q);
    pack_fp2_4x2x1w(&Av, A);

    start = cpucycles();
    for (int r = 0; r < reps; r++) {
        jac_addcomponents_4x2x1w(&U, &V, &W, &PX, &PY, &PZ, &QX, &QY, &QZ, &Av);
        bench_sink ^= ((uint64_t *)&U.limb[0])[0];
        bench_sink ^= ((uint64_t *)&V.limb[0])[0];
        bench_sink ^= ((uint64_t *)&W.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static void
make_precomputation(theta_gluing_t *phi, int round)
{
    theta_point_t *I = &phi->precomputation;

    phi->zero_idx = round % 4;
    fp2_set_pair(&I->x, (digit_t)(211 + round), (digit_t)(223 + round));
    fp2_set_pair(&I->y, (digit_t)(227 + round), (digit_t)(229 + round));
    fp2_set_pair(&I->z, (digit_t)(233 + round), (digit_t)(239 + round));
    fp2_set_pair(&I->t, (digit_t)(241 + round), (digit_t)(251 + round));
    fp2_set_zero(theta_coord(I, phi->zero_idx));
    fp2_set_one(theta_coord(I, 3 ^ phi->zero_idx));
}

static void
make_product_points(theta_couple_point_t T[4], int round)
{
    memset(T, 0, 4 * sizeof(*T));
    for (int point = 0; point < 4; point++) {
        digit_t base = (digit_t)(2 + 19 * point + round);

        fp2_set_pair(&T[point].P1.x, base, (digit_t)(base + 1 + round));
        fp2_set_pair(&T[point].P1.z, (digit_t)(base + 3), (digit_t)(base + 5 + round));
        fp2_set_pair(&T[point].P2.x, (digit_t)(base + 7), (digit_t)(base + 11 + round));
        fp2_set_pair(&T[point].P2.z, (digit_t)(base + 13), (digit_t)(base + 17 + round));
    }
    if (round == 1) {
        fp2_set_zero(&T[1].P1.x);
        fp2_set_zero(&T[1].P1.z);
    }
    if (round == 2) {
        fp2_set_zero(&T[3].P2.x);
        fp2_set_zero(&T[3].P2.z);
    }
}

static void
make_special_product_points(theta_couple_point_t T[2], int round)
{
    theta_couple_point_t base[4];

    make_product_points(base, round);
    T[0] = base[0];
    T[1] = base[2];
    fp2_set_zero(&T[0].P2.x);
    fp2_set_zero(&T[0].P2.z);
    fp2_set_zero(&T[1].P1.x);
    fp2_set_zero(&T[1].P1.z);
}

#ifdef HD_TEST_BENCH
int
hd_gluing_bench(int reps)
#else
int
hd_gluing_correctness(void)
#endif
{
#ifndef HD_TEST_BENCH
    const int reps = 1;
#endif
    theta_gluing_t phi;
    theta_couple_point_t T[4];
    theta_point_t want[4], got[4];
    theta_couple_point_t special_T[2];
    theta_point_t special_want[2], special_got[2], special_I[2];
    vfp2_t packed_T[2][THETA_PRODUCT_2X_WORDS];
    vfp2_t packed_special_T[THETA_PRODUCT_2X_WORDS];
    vfp2_t packed_N2[THETA_MATRIX_COLUMNS];
    theta_point_2x51_t packed_I2;
    vfp2_t packed_T4[THETA_PRODUCT_4X_WORDS];
    vfp2_t packed_N4[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS];
    theta_point_2x51_t packed_out2;
    theta_point_2x51_t packed_special_out2;
    vfp2_t packed_out4[THETA_POINT_4X_WORDS];
    vfp2_t packed_codomain_l;
    fp2_t want_codomain_l[8];

#ifndef HD_TEST_BENCH
    if (!check_jac_addcomponents_4x2x1w()) {
        return 1;
    }
    if (!check_gluing_eval_components_2x()) {
        return 1;
    }
    if (!check_gluing_eval_sqisign_2x()) {
        return 1;
    }
    if (!check_gluing_eval_components_vs_legacy_ref()) {
        return 1;
    }

    for (int round = 0; round < 6; round++) {
        make_matrix(&phi, round);
        make_precomputation(&phi, round);
        make_product_points(T, round);
        phi.K1_4 = T[0];
        phi.K2_4 = T[1];
        fp2_set_one(&phi.domain.E1.C);
        fp2_set_one(&phi.domain.E2.C);
        fp2_set_pair(&phi.domain.E1.A, (digit_t)(101 + round), (digit_t)(103 + round));
        fp2_set_pair(&phi.domain.E2.A, (digit_t)(107 + round), (digit_t)(109 + round));

        for (int point = 0; point < 4; point++) {
            base_change(&want[point], &phi, &T[point]);
        }

        pack_product_point_2x(packed_T[0], &T[0]);
        pack_product_point_2x(packed_T[1], &T[2]);
        pack_change_matrix_2x(packed_N2, &phi);
        gluing_product_to_theta_2x(&packed_out2, packed_T[0], packed_N2);
        unpack_2x(&got[0], &packed_out2);
        gluing_product_to_theta_2x(&packed_out2, packed_T[1], packed_N2);
        unpack_2x(&got[2], &packed_out2);

        if (!compare_theta_pair(&got[0], &want[0]) || !compare_theta_pair(&got[2], &want[2])) {
            printf("2x round=%d\n", round);
            return 1;
        }

        ref_gluing_codomain_lanes(want_codomain_l, &want[0]);
        gluing_codomain_lowlat_1x8x1x1w(&packed_codomain_l, packed_T[0], packed_N2);
        if (!compare_codomain_lanes(&packed_codomain_l, want_codomain_l)) {
            printf("gluing_codomain_lowlat_1x8x1x1w round=%d\n", round);
            return 1;
        }

        pack_product_point_4x(packed_T4, T);
        pack_change_matrix_4x(packed_N4, &phi);
        gluing_product_to_theta_4x(packed_out4, packed_T4, packed_N4);
        unpack_4x(got, packed_out4);

        if (!compare_theta_four(got, want)) {
            printf("4x round=%d\n", round);
            return 1;
        }
        gluing_product_to_theta_4x_lazy(packed_out4, packed_T4, packed_N4);
        if (!check_vfp2_lt8p_local("gluing_product_to_theta_4x_lazy xy", &packed_out4[THETA_4X_XY]) ||
            !check_vfp2_lt8p_local("gluing_product_to_theta_4x_lazy zt", &packed_out4[THETA_4X_ZT])) {
            return 1;
        }
        unpack_4x_lazy(got, packed_out4);
        if (!compare_theta_four(got, want)) {
            printf("4x lazy round=%d\n", round);
            return 1;
        }

        make_special_product_points(special_T, round);
        gluing_eval_point_special_case(&special_want[0], &special_T[0], &phi);
        gluing_eval_point_special_case(&special_want[1], &special_T[1], &phi);
        special_I[0] = phi.precomputation;
        special_I[1] = phi.precomputation;
        pack_product_point_2x(packed_special_T, special_T);
        pack_theta_point_2x(&packed_I2, special_I);
        gluing_eval_special_2x(&packed_special_out2, packed_special_T, &packed_I2, packed_N2);
        unpack_2x(special_got, &packed_special_out2);
        if (!compare_theta_pair(special_got, special_want)) {
            printf("gluing_eval_special_2x round=%d zero_idx=%d\n", round, phi.zero_idx);
            return 1;
        }

        theta_couple_point_t K1_8 = T[0];
        theta_couple_point_t K2_8 = T[1];
        theta_gluing_t ref_phi = phi;
        double_couple_point(&ref_phi.K1_4, &ref_phi.domain, &K1_8);
        double_couple_point(&ref_phi.K2_4, &ref_phi.domain, &K2_8);
        ref_change_of_basis_fragment(&ref_phi);
        for (int point = 0; point < 4; point++) {
            base_change(&want[point], &ref_phi, &T[point]);
        }
        gluing_changeofbasis_1x8x1x1w(packed_N4, &ref_phi.domain, &K1_8, &K2_8);
        theta_gluing_t got_phi;
        unpack_change_matrix_4x(&got_phi, packed_N4);
        if (!compare_change_matrix(&got_phi, &ref_phi)) {
            printf("changeofbasis_1x8x1x1w matrix round=%d\n", round);
            return 1;
        }

        fp8_51 K8X, K8Z, A24v, C24v;
        vfp2_t packed_N4_from_xonly[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS];
        pack_changeofbasis_xonly_inputs(&K8X, &K8Z, &A24v, &C24v, &ref_phi.domain, &K1_8, &K2_8);
        gluing_changeofbasis_packed_1x8x1x1w(packed_N4_from_xonly, &K8X, &K8Z, &A24v, &C24v);
        unpack_change_matrix_4x(&got_phi, packed_N4_from_xonly);
        if (!compare_change_matrix(&got_phi, &ref_phi)) {
            printf("changeofbasis_packed_1x8x1x1w matrix round=%d\n", round);
            return 1;
        }

        gluing_product_to_theta_4x(packed_out4, packed_T4, packed_N4_from_xonly);
        unpack_4x(got, packed_out4);

        if (!compare_theta_four(got, want)) {
            printf("changeofbasis_1x8x1x1w output round=%d\n", round);
            return 1;
        }
        gluing_product_to_theta_4x_lazy(packed_out4, packed_T4, packed_N4_from_xonly);
        if (!check_vfp2_lt8p_local("gluing_product_to_theta_4x_lazy xonly xy", &packed_out4[THETA_4X_XY]) ||
            !check_vfp2_lt8p_local("gluing_product_to_theta_4x_lazy xonly zt", &packed_out4[THETA_4X_ZT])) {
            return 1;
        }
        unpack_4x_lazy(got, packed_out4);
        if (!compare_theta_four(got, want)) {
            printf("changeofbasis_1x8x1x1w lazy output round=%d\n", round);
            return 1;
        }
    }
    printf("hd gluing ProductToTheta2x/4x matches ref base_change\n");
    return 0;
#else
    make_matrix(&phi, 0);
    make_precomputation(&phi, 0);
    make_product_points(T, 0);
    make_special_product_points(special_T, 0);
    phi.K1_4 = T[0];
    phi.K2_4 = T[1];
    fp2_set_one(&phi.domain.E1.C);
    fp2_set_one(&phi.domain.E2.C);
    fp2_set_pair(&phi.domain.E1.A, 101, 103);
    fp2_set_pair(&phi.domain.E2.A, 107, 109);
    pack_product_point_2x(packed_T[0], &T[0]);
    pack_product_point_2x(packed_T[1], &T[2]);
    pack_change_matrix_2x(packed_N2, &phi);
    special_I[0] = phi.precomputation;
    special_I[1] = phi.precomputation;
    pack_product_point_2x(packed_special_T, special_T);
    pack_theta_point_2x(&packed_I2, special_I);
    pack_product_point_4x(packed_T4, T);
    pack_change_matrix_4x(packed_N4, &phi);

    theta_couple_point_t bench_K1_8 = T[0];
    theta_couple_point_t bench_K2_8 = T[1];
    theta_gluing_t bench_basis_phi = phi;
    double_couple_point(&bench_basis_phi.K1_4, &bench_basis_phi.domain, &bench_K1_8);
    double_couple_point(&bench_basis_phi.K2_4, &bench_basis_phi.domain, &bench_K2_8);
    fp8_51 bench_basis_K8X, bench_basis_K8Z, bench_basis_A24v, bench_basis_C24v;
    pack_changeofbasis_xonly_inputs(&bench_basis_K8X,
                                    &bench_basis_K8Z,
                                    &bench_basis_A24v,
                                    &bench_basis_C24v,
                                    &bench_basis_phi.domain,
                                    &bench_K1_8,
                                    &bench_K2_8);

    ec_curve_t jac_add_curve;
    jac_point_t jac_add_P[4], jac_add_Q[4];
    make_jac_addcomponents_fixture(&jac_add_curve, jac_add_P, jac_add_Q);

    uint64_t scalar_cycles = bench_scalar_base_change_4x(&phi, T, reps);
    uint64_t ref_basis_full_cycles = bench_ref_change_of_basis_from8(&bench_basis_phi, &bench_K1_8, &bench_K2_8, reps);
    uint64_t packed_basis_cycles = bench_changeofbasis_packed_1x8x1x1w(&bench_basis_K8X,
                                                                       &bench_basis_K8Z,
                                                                       &bench_basis_A24v,
                                                                       &bench_basis_C24v,
                                                                       reps);
    uint64_t ref_codomain_cycles = bench_ref_gluing_codomain_2x(&phi, T, reps);
    uint64_t gluing_codomain_cycles = bench_gluing_codomain_2x(packed_T[0], packed_N2, reps);
    uint64_t gluing_2x_cycles = bench_gluing_2x_as_4x(packed_T, packed_N2, reps);
    uint64_t gluing_4x_cycles = bench_gluing_4x(packed_T4, packed_N4, reps);
    uint64_t ref_special_cycles = bench_ref_gluing_eval_special_2x(&phi, special_T, reps);
    uint64_t gluing_special_2x_cycles = bench_gluing_eval_special_2x(packed_special_T, &packed_I2, packed_N2, reps);
    add_components_t eval_comp[4];
    fp2_t eval_A[4], eval_yy[2], eval_xx[2];
    fp8_51 eval_PX, eval_PY, eval_PZ, eval_QX, eval_QY, eval_QZ, eval_Av, eval_U, eval_V, eval_W;
    vfp2_t eval_yyxx;
    vfp2_t eval_N2[THETA_MATRIX_COLUMNS];
    for (int lane = 0; lane < 4; lane++) {
        jac_to_xz_add_components(&eval_comp[lane], &jac_add_P[lane], &jac_add_Q[lane], &jac_add_curve);
        fp2_copy(&eval_A[lane], &jac_add_curve.A);
    }
    fp2_set_pair(&eval_yy[0], 307, 311);
    fp2_set_pair(&eval_xx[0], 313, 317);
    fp2_set_pair(&eval_yy[1], 331, 337);
    fp2_set_pair(&eval_xx[1], 347, 349);
    pack_jac_4x2x1w(&eval_PX, &eval_PY, &eval_PZ, jac_add_P);
    pack_jac_4x2x1w(&eval_QX, &eval_QY, &eval_QZ, jac_add_Q);
    pack_fp2_4x2x1w(&eval_Av, eval_A);
    jac_addcomponents_4x2x1w(&eval_U, &eval_V, &eval_W, &eval_PX, &eval_PY, &eval_PZ, &eval_QX, &eval_QY, &eval_QZ, &eval_Av);
    pack_yyxx_2x(&eval_yyxx, eval_yy, eval_xx);
    pack_change_matrix_2x(eval_N2, &phi);

    theta_gluing_t legacy_phi;
    jac_point_t legacy_P[4], legacy_K[4];
    fp2_t legacy_A[4], legacy_yy[2], legacy_xx[2];
    fp8_51 legacy_PX, legacy_PY, legacy_PZ, legacy_QX, legacy_QY, legacy_QZ, legacy_Av;
    fp8_51 legacy_U, legacy_V, legacy_W;
    vfp2_t legacy_yyxx;
    vfp2_t legacy_N2[THETA_MATRIX_COLUMNS];
    if (!make_real_gluing_eval_fixture(&legacy_phi, legacy_P, legacy_K, legacy_A, legacy_yy, legacy_xx)) {
        return 1;
    }
    pack_jac_4x2x1w(&legacy_PX, &legacy_PY, &legacy_PZ, legacy_P);
    pack_jac_4x2x1w(&legacy_QX, &legacy_QY, &legacy_QZ, legacy_K);
    pack_fp2_4x2x1w(&legacy_Av, legacy_A);
    pack_yyxx_2x(&legacy_yyxx, legacy_yy, legacy_xx);
    pack_change_matrix_2x(legacy_N2, &legacy_phi);
    jac_addcomponents_4x2x1w(&legacy_U,
                             &legacy_V,
                             &legacy_W,
                             &legacy_PX,
                             &legacy_PY,
                             &legacy_PZ,
                             &legacy_QX,
                             &legacy_QY,
                             &legacy_QZ,
                             &legacy_Av);

    uint64_t ref_jac_add_cycles = bench_ref_jac_addcomponents_4x2x1w(&jac_add_curve, jac_add_P, jac_add_Q, reps);
    uint64_t vec_jac_add_cycles = bench_jac_addcomponents_4x2x1w(&jac_add_curve, jac_add_P, jac_add_Q, reps);
    uint64_t ref_eval_components_cycles = bench_ref_gluing_eval_components_2x(eval_comp, eval_yy, eval_xx, &phi, reps);
    uint64_t vec_eval_components_cycles = bench_gluing_eval_components_2x(&eval_U, &eval_V, &eval_W, &eval_yyxx, eval_N2, reps);
    uint64_t ref_oracle_eval_cycles = bench_ref_oracle_gluing_eval_2x(&legacy_phi,
                                                                        legacy_P,
                                                                        legacy_K,
                                                                        legacy_yy,
                                                                        legacy_xx,
                                                                        reps);
    uint64_t ref_legacy_eval_cycles = bench_ref_legacy_gluing_eval_2x(&legacy_phi, legacy_P, reps);
    uint64_t vec_legacy_eval_cycles = bench_vec_legacy_gluing_eval_2x(&legacy_PX,
                                                                      &legacy_PY,
                                                                      &legacy_PZ,
                                                                      &legacy_QX,
                                                                      &legacy_QY,
                                                                      &legacy_QZ,
                                                                      &legacy_Av,
                                                                      &legacy_yyxx,
                                                                      legacy_N2,
                                                                      reps);
    // Matched real-fixture boundaries, measured as adjacent one-call pairs.
    // Even pairs run POKE then SQIsign; odd pairs reverse the order.  Core
    // starts after ADDComponents; full includes the same ADDComponents call.
    uint64_t *poke_core_samples = malloc((size_t)reps * sizeof(*poke_core_samples));
    uint64_t *sqisign_core_samples = malloc((size_t)reps * sizeof(*sqisign_core_samples));
    uint64_t *poke_full_samples = malloc((size_t)reps * sizeof(*poke_full_samples));
    uint64_t *sqisign_full_samples = malloc((size_t)reps * sizeof(*sqisign_full_samples));
    double *core_ratio_samples = malloc((size_t)reps * sizeof(*core_ratio_samples));
    double *full_ratio_samples = malloc((size_t)reps * sizeof(*full_ratio_samples));
    int poke_core_wins = 0, sqisign_core_wins = 0, core_ties = 0;
    int poke_full_wins = 0, sqisign_full_wins = 0, full_ties = 0;
    theta_point_2x51_t compare_warmup_out;

    if (poke_core_samples == NULL || sqisign_core_samples == NULL ||
        poke_full_samples == NULL || sqisign_full_samples == NULL ||
        core_ratio_samples == NULL || full_ratio_samples == NULL) {
        fprintf(stderr, "failed to allocate paired gluing benchmark samples\n");
        free(poke_core_samples);
        free(sqisign_core_samples);
        free(poke_full_samples);
        free(sqisign_full_samples);
        free(core_ratio_samples);
        free(full_ratio_samples);
        return 1;
    }

    // Warm both full paths equally; this also warms both component kernels.
    for (int pair = 0; pair < 4; pair++) {
        if ((pair & 1) == 0) {
            gluing_eval_2x(&compare_warmup_out,
                           &legacy_PX, &legacy_PY, &legacy_PZ,
                           &legacy_QX, &legacy_QY, &legacy_QZ,
                           &legacy_Av, &legacy_yyxx, legacy_N2);
            gluing_eval_sqisign_2x(&compare_warmup_out,
                                   &legacy_PX, &legacy_PY, &legacy_PZ,
                                   &legacy_QX, &legacy_QY, &legacy_QZ,
                                   &legacy_Av, &legacy_yyxx, legacy_N2);
        } else {
            gluing_eval_sqisign_2x(&compare_warmup_out,
                                   &legacy_PX, &legacy_PY, &legacy_PZ,
                                   &legacy_QX, &legacy_QY, &legacy_QZ,
                                   &legacy_Av, &legacy_yyxx, legacy_N2);
            gluing_eval_2x(&compare_warmup_out,
                           &legacy_PX, &legacy_PY, &legacy_PZ,
                           &legacy_QX, &legacy_QY, &legacy_QZ,
                           &legacy_Av, &legacy_yyxx, legacy_N2);
        }
    }
    bench_sink ^= ((uint64_t *)&compare_warmup_out.c.re.limb[0])[0];
    bench_sink ^= ((uint64_t *)&compare_warmup_out.c.im.limb[0])[0];

    for (int pair = 0; pair < reps; pair++) {
        uint64_t poke_pair_cycles, sqisign_pair_cycles;

        if ((pair & 1) == 0) {
            poke_pair_cycles = bench_gluing_eval_components_2x(&legacy_U,
                                                                &legacy_V,
                                                                &legacy_W,
                                                                &legacy_yyxx,
                                                                legacy_N2,
                                                                1);
            sqisign_pair_cycles = bench_gluing_eval_components_sqisign_2x(&legacy_U,
                                                                           &legacy_V,
                                                                           &legacy_W,
                                                                           &legacy_yyxx,
                                                                           legacy_N2,
                                                                           1);
        } else {
            sqisign_pair_cycles = bench_gluing_eval_components_sqisign_2x(&legacy_U,
                                                                           &legacy_V,
                                                                           &legacy_W,
                                                                           &legacy_yyxx,
                                                                           legacy_N2,
                                                                           1);
            poke_pair_cycles = bench_gluing_eval_components_2x(&legacy_U,
                                                                &legacy_V,
                                                                &legacy_W,
                                                                &legacy_yyxx,
                                                                legacy_N2,
                                                                1);
        }
        poke_core_samples[pair] = poke_pair_cycles;
        sqisign_core_samples[pair] = sqisign_pair_cycles;
        core_ratio_samples[pair] = (double)sqisign_pair_cycles / (double)poke_pair_cycles;
        if (poke_pair_cycles < sqisign_pair_cycles) {
            poke_core_wins++;
        } else if (sqisign_pair_cycles < poke_pair_cycles) {
            sqisign_core_wins++;
        } else {
            core_ties++;
        }
    }
    for (int pair = 0; pair < reps; pair++) {
        uint64_t poke_pair_cycles, sqisign_pair_cycles;

        if ((pair & 1) == 0) {
            poke_pair_cycles = bench_vec_legacy_gluing_eval_2x(&legacy_PX,
                                                                &legacy_PY,
                                                                &legacy_PZ,
                                                                &legacy_QX,
                                                                &legacy_QY,
                                                                &legacy_QZ,
                                                                &legacy_Av,
                                                                &legacy_yyxx,
                                                                legacy_N2,
                                                                1);
            sqisign_pair_cycles = bench_vec_sqisign_gluing_eval_2x(&legacy_PX,
                                                                    &legacy_PY,
                                                                    &legacy_PZ,
                                                                    &legacy_QX,
                                                                    &legacy_QY,
                                                                    &legacy_QZ,
                                                                    &legacy_Av,
                                                                    &legacy_yyxx,
                                                                    legacy_N2,
                                                                    1);
        } else {
            sqisign_pair_cycles = bench_vec_sqisign_gluing_eval_2x(&legacy_PX,
                                                                    &legacy_PY,
                                                                    &legacy_PZ,
                                                                    &legacy_QX,
                                                                    &legacy_QY,
                                                                    &legacy_QZ,
                                                                    &legacy_Av,
                                                                    &legacy_yyxx,
                                                                    legacy_N2,
                                                                    1);
            poke_pair_cycles = bench_vec_legacy_gluing_eval_2x(&legacy_PX,
                                                                &legacy_PY,
                                                                &legacy_PZ,
                                                                &legacy_QX,
                                                                &legacy_QY,
                                                                &legacy_QZ,
                                                                &legacy_Av,
                                                                &legacy_yyxx,
                                                                legacy_N2,
                                                                1);
        }
        poke_full_samples[pair] = poke_pair_cycles;
        sqisign_full_samples[pair] = sqisign_pair_cycles;
        full_ratio_samples[pair] = (double)sqisign_pair_cycles / (double)poke_pair_cycles;
        if (poke_pair_cycles < sqisign_pair_cycles) {
            poke_full_wins++;
        } else if (sqisign_pair_cycles < poke_pair_cycles) {
            sqisign_full_wins++;
        } else {
            full_ties++;
        }
    }
    double scalar_batch = (double)scalar_cycles / (double)reps;
    double ref_basis_full_batch = (double)ref_basis_full_cycles / (double)reps;
    double packed_basis_batch = (double)packed_basis_cycles / (double)reps;
    double ref_codomain_batch = (double)ref_codomain_cycles / (double)reps;
    double gluing_codomain_batch = (double)gluing_codomain_cycles / (double)reps;
    double gluing_2x_batch = (double)gluing_2x_cycles / (double)reps;
    double gluing_4x_batch = (double)gluing_4x_cycles / (double)reps;
    double ref_special_batch = (double)ref_special_cycles / (double)reps;
    double gluing_special_2x_batch = (double)gluing_special_2x_cycles / (double)reps;
    double ref_jac_add_batch = (double)ref_jac_add_cycles / (double)reps;
    double vec_jac_add_batch = (double)vec_jac_add_cycles / (double)reps;
    double ref_eval_components_batch = (double)ref_eval_components_cycles / (double)reps;
    double vec_eval_components_batch = (double)vec_eval_components_cycles / (double)reps;
    double ref_oracle_eval_batch = (double)ref_oracle_eval_cycles / (double)reps;
    double ref_legacy_eval_batch = (double)ref_legacy_eval_cycles / (double)reps;
    double vec_legacy_eval_batch = (double)vec_legacy_eval_cycles / (double)reps;
    double poke_core_median = median_u64_samples(poke_core_samples, reps);
    double sqisign_core_median = median_u64_samples(sqisign_core_samples, reps);
    double core_ratio_median = median_double_samples(core_ratio_samples, reps);
    double poke_full_median = median_u64_samples(poke_full_samples, reps);
    double sqisign_full_median = median_u64_samples(sqisign_full_samples, reps);
    double full_ratio_median = median_double_samples(full_ratio_samples, reps);

    printf("hd gluing_eval algorithm-compare core paired median %s: boundary=addcomponents_4x2x1w+yyxx+N->packed_theta2x fixture=real poke_uplusminus=%.2f sqisign_uv=%.2f paired_sqisign_over_poke=%.4fx warmup=paired-both warmup_pairs=4 order=paired-AB/BA pairs=%d poke_wins=%d sqisign_wins=%d ties=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           poke_core_median,
           sqisign_core_median,
           core_ratio_median,
           reps,
           poke_core_wins,
           sqisign_core_wins,
           core_ties,
           bench_sink);
    printf("hd gluing_eval algorithm-compare full paired median %s: boundary=packed_PQZA+yyxx+N->packed_theta2x fixture=real poke_uplusminus=%.2f sqisign_uv=%.2f paired_sqisign_over_poke=%.4fx warmup=paired-both warmup_pairs=4 order=paired-AB/BA pairs=%d poke_wins=%d sqisign_wins=%d ties=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           poke_full_median,
           sqisign_full_median,
           full_ratio_median,
           reps,
           poke_full_wins,
           sqisign_full_wins,
           full_ties,
           bench_sink);
    free(poke_core_samples);
    free(sqisign_core_samples);
    free(poke_full_samples);
    free(sqisign_full_samples);
    free(core_ratio_samples);
    free(full_ratio_samples);

    printf("hd gluing_eval_components_2x core avg %s: ref_scalar_2point_batch=%.2f ref_scalar_point=%.2f vector_2x_batch=%.2f vector_point=%.2f speedup=%.2fx reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           ref_eval_components_batch,
           ref_eval_components_batch / 2.0,
           vec_eval_components_batch,
           vec_eval_components_batch / 2.0,
           ref_eval_components_batch / vec_eval_components_batch,
           reps,
           bench_sink);
    printf("hd gluing_eval_2x scalar-oracle avg %s: ref_scalar_addcomponents_eval_2point_batch=%.2f ref_scalar_point=%.2f vector_gluing_eval_2x_batch=%.2f vector_point=%.2f speedup=%.2fx reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           ref_oracle_eval_batch,
           ref_oracle_eval_batch / 2.0,
           vec_legacy_eval_batch,
           vec_legacy_eval_batch / 2.0,
           ref_oracle_eval_batch / vec_legacy_eval_batch,
           reps,
           bench_sink);
    printf("hd gluing_eval_2x legacy-ref avg %s: ref_legacy_jacadd_eval_2point_batch=%.2f ref_legacy_point=%.2f vector_gluing_eval_2x_batch=%.2f vector_point=%.2f speedup=%.2fx reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           ref_legacy_eval_batch,
           ref_legacy_eval_batch / 2.0,
           vec_legacy_eval_batch,
           vec_legacy_eval_batch / 2.0,
           ref_legacy_eval_batch / vec_legacy_eval_batch,
           reps,
           bench_sink);
    printf("hd gluing jac_addcomponents_4x2x1w avg %s: ref_scalar_4call=%.2f vector_packed_4x=%.2f speedup=%.2fx reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           ref_jac_add_batch,
           vec_jac_add_batch,
           ref_jac_add_batch / vec_jac_add_batch,
           reps,
           bench_sink);
    printf("hd gluing changeofbasis_packed_1x8x1x1w avg %s: ref_full_from8=%.2f packed_production=%.2f speedup=%.2fx reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           ref_basis_full_batch,
           packed_basis_batch,
           ref_basis_full_batch / packed_basis_batch,
           reps,
           bench_sink);
    printf("hd gluing_codomain_lowlat_1x8x1x1w avg %s: ref_scalar_2point_batch=%.2f ref_scalar_point=%.2f vector_2x_batch=%.2f vector_point=%.2f speedup=%.2fx reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           ref_codomain_batch,
           ref_codomain_batch / 2.0,
           gluing_codomain_batch,
           gluing_codomain_batch / 2.0,
           ref_codomain_batch / gluing_codomain_batch,
           reps,
           bench_sink);
    printf("hd gluing_step avg %s: ref_scalar_4point_batch=%.2f ref_scalar_point=%.2f gluing_2x_as_4point_batch=%.2f gluing_2x_point=%.2f gluing_4x_batch=%.2f gluing_4x_point=%.2f speedup_4x_vs_ref=%.2fx speedup_4x_vs_2x=%.2fx reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           scalar_batch,
           scalar_batch / 4.0,
           gluing_2x_batch,
           gluing_2x_batch / 4.0,
           gluing_4x_batch,
           gluing_4x_batch / 4.0,
           scalar_batch / gluing_4x_batch,
           gluing_2x_batch / gluing_4x_batch,
           reps,
           bench_sink);
    printf("hd gluing_eval_special_2x avg %s: ref_scalar_2point_batch=%.2f ref_scalar_point=%.2f vector_2x_batch=%.2f vector_2x_point=%.2f speedup=%.2fx reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           ref_special_batch,
           ref_special_batch / 2.0,
           gluing_special_2x_batch,
           gluing_special_2x_batch / 2.0,
           ref_special_batch / gluing_special_2x_batch,
           reps,
           bench_sink);
    return 0;
#endif
}
