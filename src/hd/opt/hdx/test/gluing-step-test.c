#include <bench.h>
#include <curve.h>
#include <hd.h>
#include <hd_opt.h>
#include <theta_isogenies.h>

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void base_change(theta_point_t *out, const theta_gluing_t *phi, const theta_couple_point_t *T);
void gluing_eval_point_special_case(theta_point_t *image,
                                    const theta_couple_point_t *P,
                                    const theta_gluing_t *phi);

static void ref_change_of_basis_fragment(theta_gluing_t *phi);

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
fp2_64to52(fp2_52t *out, const fp2_t *in)
{
    mp_64to52(&out->re, &in->re);
    mp_64to52(&out->im, &in->im);
}

static void
fp2_52to64(fp2_t *out, const fp2_52t *in)
{
    mp_52to64(&out->re, &in->re);
    mp_52to64(&out->im, &in->im);
}

static void
pack_product_point_2x(theta_product_point_2x52_t *out, const theta_couple_point_t T[2])
{
    fp2_t x1[2], z1[2], x2[2], z2[2];
    fp2_52t X1[2], Z1[2], X2[2], Z2[2];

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
        fp2_64to52(&X1[p], &x1[p]);
        fp2_64to52(&Z1[p], &z1[p]);
        fp2_64to52(&X2[p], &x2[p]);
        fp2_64to52(&Z2[p], &z2[p]);
    }

    for (int i = 0; i < FP52_LIMBS; i++) {
        out->left.re.limb[i] = _SET(X1[0].re[i], X1[0].re[i], Z1[0].re[i], Z1[0].re[i],
                                    X1[1].re[i], X1[1].re[i], Z1[1].re[i], Z1[1].re[i]);
        out->left.im.limb[i] = _SET(X1[0].im[i], X1[0].im[i], Z1[0].im[i], Z1[0].im[i],
                                    X1[1].im[i], X1[1].im[i], Z1[1].im[i], Z1[1].im[i]);
        out->right.re.limb[i] = _SET(X2[0].re[i], Z2[0].re[i], X2[0].re[i], Z2[0].re[i],
                                     X2[1].re[i], Z2[1].re[i], X2[1].re[i], Z2[1].re[i]);
        out->right.im.limb[i] = _SET(X2[0].im[i], Z2[0].im[i], X2[0].im[i], Z2[0].im[i],
                                     X2[1].im[i], Z2[1].im[i], X2[1].im[i], Z2[1].im[i]);
    }
}

static void
pack_change_matrix_2x(theta_change_matrix_2x52_t *out, const theta_gluing_t *phi)
{
    fp2_52t M[4][4];

    for (int row = 0; row < 4; row++) {
        for (int col = 0; col < 4; col++) {
            fp2_64to52(&M[row][col], gluing_matrix_coord_const(phi, row, col));
        }
    }
    for (int col = 0; col < 4; col++) {
        for (int i = 0; i < FP52_LIMBS; i++) {
            out->column[col].re.limb[i] = _SET(M[0][col].re[i], M[1][col].re[i], M[2][col].re[i], M[3][col].re[i],
                                               M[0][col].re[i], M[1][col].re[i], M[2][col].re[i], M[3][col].re[i]);
            out->column[col].im.limb[i] = _SET(M[0][col].im[i], M[1][col].im[i], M[2][col].im[i], M[3][col].im[i],
                                               M[0][col].im[i], M[1][col].im[i], M[2][col].im[i], M[3][col].im[i]);
        }
    }
}

static void
unpack_2x(theta_point_t P[2], const theta_point_2x52_t *in)
{
    const int ch[2][4] = { { 7, 6, 5, 4 }, { 3, 2, 1, 0 } };
    fp2_52t p[2][4];

    for (int point = 0; point < 2; point++) {
        for (int coord = 0; coord < 4; coord++) {
            get_channel_8x1w(p[point][coord].re, &in->c.re, ch[point][coord]);
            get_channel_8x1w(p[point][coord].im, &in->c.im, ch[point][coord]);
            fp2_52to64(theta_coord(&P[point], coord), &p[point][coord]);
        }
    }
}

static void
pack_theta_point_2x(theta_point_2x52_t *out, const theta_point_t T[2])
{
    fp2_52t X[2], Y[2], Z[2], W[2];

    for (int p = 0; p < 2; p++) {
        fp2_64to52(&X[p], &T[p].x);
        fp2_64to52(&Y[p], &T[p].y);
        fp2_64to52(&Z[p], &T[p].z);
        fp2_64to52(&W[p], &T[p].t);
    }

    for (int i = 0; i < FP52_LIMBS; i++) {
        out->c.re.limb[i] = _SET(X[0].re[i], Y[0].re[i], Z[0].re[i], W[0].re[i],
                                 X[1].re[i], Y[1].re[i], Z[1].re[i], W[1].re[i]);
        out->c.im.limb[i] = _SET(X[0].im[i], Y[0].im[i], Z[0].im[i], W[0].im[i],
                                 X[1].im[i], Y[1].im[i], Z[1].im[i], W[1].im[i]);
    }
}

static void
pack_product_point_4x(theta_product_point_4x52_t *out, const theta_couple_point_t T[4])
{
    fp2_t x1[4], z1[4], x2[4], z2[4];
    fp2_52t X1[4], Z1[4], X2[4], Z2[4];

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
        fp2_64to52(&X1[p], &x1[p]);
        fp2_64to52(&Z1[p], &z1[p]);
        fp2_64to52(&X2[p], &x2[p]);
        fp2_64to52(&Z2[p], &z2[p]);
    }

    for (int i = 0; i < FP52_LIMBS; i++) {
        out->left_xy.re.limb[i] = _SET(X1[0].re[i], X1[0].re[i], X1[1].re[i], X1[1].re[i],
                                       X1[2].re[i], X1[2].re[i], X1[3].re[i], X1[3].re[i]);
        out->left_xy.im.limb[i] = _SET(X1[0].im[i], X1[0].im[i], X1[1].im[i], X1[1].im[i],
                                       X1[2].im[i], X1[2].im[i], X1[3].im[i], X1[3].im[i]);
        out->right_xy.re.limb[i] = _SET(X2[0].re[i], Z2[0].re[i], X2[1].re[i], Z2[1].re[i],
                                        X2[2].re[i], Z2[2].re[i], X2[3].re[i], Z2[3].re[i]);
        out->right_xy.im.limb[i] = _SET(X2[0].im[i], Z2[0].im[i], X2[1].im[i], Z2[1].im[i],
                                        X2[2].im[i], Z2[2].im[i], X2[3].im[i], Z2[3].im[i]);
        out->left_zt.re.limb[i] = _SET(Z1[0].re[i], Z1[0].re[i], Z1[1].re[i], Z1[1].re[i],
                                       Z1[2].re[i], Z1[2].re[i], Z1[3].re[i], Z1[3].re[i]);
        out->left_zt.im.limb[i] = _SET(Z1[0].im[i], Z1[0].im[i], Z1[1].im[i], Z1[1].im[i],
                                       Z1[2].im[i], Z1[2].im[i], Z1[3].im[i], Z1[3].im[i]);
        out->right_zt.re.limb[i] = out->right_xy.re.limb[i];
        out->right_zt.im.limb[i] = out->right_xy.im.limb[i];
    }
}

static void
pack_change_matrix_4x(theta_change_matrix_4x52_t *out, const theta_gluing_t *phi)
{
    fp2_52t M[4][4];

    for (int row = 0; row < 4; row++) {
        for (int col = 0; col < 4; col++) {
            fp2_64to52(&M[row][col], gluing_matrix_coord_const(phi, row, col));
        }
    }
    for (int col = 0; col < 4; col++) {
        for (int i = 0; i < FP52_LIMBS; i++) {
            out->xy_column[col].re.limb[i] = _SET(M[0][col].re[i], M[1][col].re[i],
                                                  M[0][col].re[i], M[1][col].re[i],
                                                  M[0][col].re[i], M[1][col].re[i],
                                                  M[0][col].re[i], M[1][col].re[i]);
            out->xy_column[col].im.limb[i] = _SET(M[0][col].im[i], M[1][col].im[i],
                                                  M[0][col].im[i], M[1][col].im[i],
                                                  M[0][col].im[i], M[1][col].im[i],
                                                  M[0][col].im[i], M[1][col].im[i]);
            out->zt_column[col].re.limb[i] = _SET(M[2][col].re[i], M[3][col].re[i],
                                                  M[2][col].re[i], M[3][col].re[i],
                                                  M[2][col].re[i], M[3][col].re[i],
                                                  M[2][col].re[i], M[3][col].re[i]);
            out->zt_column[col].im.limb[i] = _SET(M[2][col].im[i], M[3][col].im[i],
                                                  M[2][col].im[i], M[3][col].im[i],
                                                  M[2][col].im[i], M[3][col].im[i],
                                                  M[2][col].im[i], M[3][col].im[i]);
        }
    }
}

static void
unpack_4x(theta_point_t P[4], const theta_point_4x52_t *in)
{
    const int ch[4][2] = { { 7, 6 }, { 5, 4 }, { 3, 2 }, { 1, 0 } };
    fp2_52t p[4][4];

    for (int point = 0; point < 4; point++) {
        get_channel_8x1w(p[point][0].re, &in->xy.re, ch[point][0]);
        get_channel_8x1w(p[point][0].im, &in->xy.im, ch[point][0]);
        get_channel_8x1w(p[point][1].re, &in->xy.re, ch[point][1]);
        get_channel_8x1w(p[point][1].im, &in->xy.im, ch[point][1]);
        get_channel_8x1w(p[point][2].re, &in->zt.re, ch[point][0]);
        get_channel_8x1w(p[point][2].im, &in->zt.im, ch[point][0]);
        get_channel_8x1w(p[point][3].re, &in->zt.re, ch[point][1]);
        get_channel_8x1w(p[point][3].im, &in->zt.im, ch[point][1]);
        for (int coord = 0; coord < 4; coord++) {
            fp2_52to64(theta_coord(&P[point], coord), &p[point][coord]);
        }
    }
}

static void
unpack_change_matrix_4x(theta_gluing_t *phi, const theta_change_matrix_4x52_t *in)
{
    fp2_52t x;

    memset(phi, 0, sizeof(*phi));
    for (int col = 0; col < 4; col++) {
        get_channel_8x1w(x.re, &in->xy_column[col].re, 7);
        get_channel_8x1w(x.im, &in->xy_column[col].im, 7);
        fp2_52to64(gluing_matrix_coord(phi, 0, col), &x);

        get_channel_8x1w(x.re, &in->xy_column[col].re, 6);
        get_channel_8x1w(x.im, &in->xy_column[col].im, 6);
        fp2_52to64(gluing_matrix_coord(phi, 1, col), &x);

        get_channel_8x1w(x.re, &in->zt_column[col].re, 7);
        get_channel_8x1w(x.im, &in->zt_column[col].im, 7);
        fp2_52to64(gluing_matrix_coord(phi, 2, col), &x);

        get_channel_8x1w(x.re, &in->zt_column[col].re, 6);
        get_channel_8x1w(x.im, &in->zt_column[col].im, 6);
        fp2_52to64(gluing_matrix_coord(phi, 3, col), &x);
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
    fp2_mul(&want[4], &F[0].y, &F[1].z);  // alpha_i
    fp2_copy(&want[5], &want[2]);         // gamma
    fp2_copy(&want[6], &want[1]);         // beta
    fp2_set_zero(&want[7]);
}

static int
compare_codomain_lanes(const vfp2_t *got, const fp2_t want[8])
{
    fp2_52t got52;
    fp2_t got64;

    for (int lane = 0; lane < 8; lane++) {
        const int ch = 7 - lane;

        get_channel_8x1w(got52.re, &got->re, ch);
        get_channel_8x1w(got52.im, &got->im, ch);
        fp2_52to64(&got64, &got52);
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
bench_gluing_codomain_2x(const theta_product_point_2x52_t *packed_T,
                         const theta_change_matrix_2x52_t *packed_N,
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
bench_changeofbasis_1x8x1x1w(const theta_gluing_t *phi, int reps)
{
    theta_change_matrix_4x52_t out;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        gluing_changeofbasis_1x8x1x1w(&out, &phi->domain, &phi->K1_4, &phi->K2_4);
        bench_sink ^= ((uint64_t *)&out.xy_column[0].re.limb[0])[0];
        bench_sink ^= ((uint64_t *)&out.zt_column[3].im.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_gluing_2x_as_4x(const theta_product_point_2x52_t packed_T[2],
                     const theta_change_matrix_2x52_t *packed_N,
                     int reps)
{
    theta_point_2x52_t out0, out1;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        gluing_product_to_theta_2x(&out0, &packed_T[0], packed_N);
        gluing_product_to_theta_2x(&out1, &packed_T[1], packed_N);
        bench_sink ^= ((uint64_t *)&out0.c.re.limb[0])[0];
        bench_sink ^= ((uint64_t *)&out1.c.re.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_gluing_4x(const theta_product_point_4x52_t *packed_T,
                const theta_change_matrix_4x52_t *packed_N,
                int reps)
{
    theta_point_4x52_t out;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        gluing_product_to_theta_4x(&out, packed_T, packed_N);
        bench_sink ^= ((uint64_t *)&out.xy.re.limb[0])[0];
        bench_sink ^= ((uint64_t *)&out.zt.re.limb[0])[0];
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
bench_gluing_eval_special_2x(const theta_product_point_2x52_t *packed_T,
                             const theta_point_2x52_t *packed_I,
                             const theta_change_matrix_2x52_t *packed_N,
                             int reps)
{
    theta_point_2x52_t out;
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

int
main(int argc, char **argv)
{
    int reps = argc > 1 ? atoi(argv[1]) : 20000;
    theta_gluing_t phi;
    theta_couple_point_t T[4];
    theta_point_t want[4], got[4];
    theta_couple_point_t special_T[2];
    theta_point_t special_want[2], special_got[2], special_I[2];
    theta_product_point_2x52_t packed_T[2];
    theta_product_point_2x52_t packed_special_T;
    theta_change_matrix_2x52_t packed_N2;
    theta_point_2x52_t packed_I2;
    theta_product_point_4x52_t packed_T4;
    theta_change_matrix_4x52_t packed_N4;
    theta_point_2x52_t packed_out2;
    theta_point_2x52_t packed_special_out2;
    theta_point_4x52_t packed_out4;
    vfp2_t packed_codomain_l;
    fp2_t want_codomain_l[8];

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

        pack_product_point_2x(&packed_T[0], &T[0]);
        pack_product_point_2x(&packed_T[1], &T[2]);
        pack_change_matrix_2x(&packed_N2, &phi);
        gluing_product_to_theta_2x(&packed_out2, &packed_T[0], &packed_N2);
        unpack_2x(&got[0], &packed_out2);
        gluing_product_to_theta_2x(&packed_out2, &packed_T[1], &packed_N2);
        unpack_2x(&got[2], &packed_out2);

        if (!compare_theta_pair(&got[0], &want[0]) || !compare_theta_pair(&got[2], &want[2])) {
            printf("2x round=%d\n", round);
            return 1;
        }

        ref_gluing_codomain_lanes(want_codomain_l, &want[0]);
        gluing_codomain_lowlat_1x8x1x1w(&packed_codomain_l, &packed_T[0], &packed_N2);
        if (!compare_codomain_lanes(&packed_codomain_l, want_codomain_l)) {
            printf("gluing_codomain_lowlat_1x8x1x1w round=%d\n", round);
            return 1;
        }

        pack_product_point_4x(&packed_T4, T);
        pack_change_matrix_4x(&packed_N4, &phi);
        gluing_product_to_theta_4x(&packed_out4, &packed_T4, &packed_N4);
        unpack_4x(got, &packed_out4);

        if (!compare_theta_four(got, want)) {
            printf("4x round=%d\n", round);
            return 1;
        }

        make_special_product_points(special_T, round);
        gluing_eval_point_special_case(&special_want[0], &special_T[0], &phi);
        gluing_eval_point_special_case(&special_want[1], &special_T[1], &phi);
        special_I[0] = phi.precomputation;
        special_I[1] = phi.precomputation;
        pack_product_point_2x(&packed_special_T, special_T);
        pack_theta_point_2x(&packed_I2, special_I);
        gluing_eval_special_2x(&packed_special_out2, &packed_special_T, &packed_I2, &packed_N2);
        unpack_2x(special_got, &packed_special_out2);
        if (!compare_theta_pair(special_got, special_want)) {
            printf("gluing_eval_special_2x round=%d zero_idx=%d\n", round, phi.zero_idx);
            return 1;
        }

        theta_gluing_t ref_phi = phi;
        ref_change_of_basis_fragment(&ref_phi);
        for (int point = 0; point < 4; point++) {
            base_change(&want[point], &ref_phi, &T[point]);
        }
        gluing_changeofbasis_1x8x1x1w(&packed_N4, &ref_phi.domain, &ref_phi.K1_4, &ref_phi.K2_4);
        theta_gluing_t got_phi;
        unpack_change_matrix_4x(&got_phi, &packed_N4);
        if (!compare_change_matrix(&got_phi, &ref_phi)) {
            printf("changeofbasis_1x8x1x1w matrix round=%d\n", round);
            return 1;
        }
        gluing_product_to_theta_4x(&packed_out4, &packed_T4, &packed_N4);
        unpack_4x(got, &packed_out4);

        if (!compare_theta_four(got, want)) {
            printf("changeofbasis_1x8x1x1w output round=%d\n", round);
            return 1;
        }
    }
    printf("hd gluing ProductToTheta2x/4x matches ref base_change\n");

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
    pack_product_point_2x(&packed_T[0], &T[0]);
    pack_product_point_2x(&packed_T[1], &T[2]);
    pack_change_matrix_2x(&packed_N2, &phi);
    special_I[0] = phi.precomputation;
    special_I[1] = phi.precomputation;
    pack_product_point_2x(&packed_special_T, special_T);
    pack_theta_point_2x(&packed_I2, special_I);
    pack_product_point_4x(&packed_T4, T);
    pack_change_matrix_4x(&packed_N4, &phi);

    uint64_t scalar_cycles = bench_scalar_base_change_4x(&phi, T, reps);
    uint64_t ref_basis_cycles = bench_ref_change_of_basis(&phi, reps);
    uint64_t fused_basis_cycles = bench_changeofbasis_1x8x1x1w(&phi, reps);
    uint64_t ref_codomain_cycles = bench_ref_gluing_codomain_2x(&phi, T, reps);
    uint64_t gluing_codomain_cycles = bench_gluing_codomain_2x(&packed_T[0], &packed_N2, reps);
    uint64_t gluing_2x_cycles = bench_gluing_2x_as_4x(packed_T, &packed_N2, reps);
    uint64_t gluing_4x_cycles = bench_gluing_4x(&packed_T4, &packed_N4, reps);
    uint64_t ref_special_cycles = bench_ref_gluing_eval_special_2x(&phi, special_T, reps);
    uint64_t gluing_special_2x_cycles = bench_gluing_eval_special_2x(&packed_special_T, &packed_I2, &packed_N2, reps);
    double scalar_batch = (double)scalar_cycles / (double)reps;
    double ref_basis_batch = (double)ref_basis_cycles / (double)reps;
    double fused_basis_batch = (double)fused_basis_cycles / (double)reps;
    double ref_codomain_batch = (double)ref_codomain_cycles / (double)reps;
    double gluing_codomain_batch = (double)gluing_codomain_cycles / (double)reps;
    double gluing_2x_batch = (double)gluing_2x_cycles / (double)reps;
    double gluing_4x_batch = (double)gluing_4x_cycles / (double)reps;
    double ref_special_batch = (double)ref_special_cycles / (double)reps;
    double gluing_special_2x_batch = (double)gluing_special_2x_cycles / (double)reps;

    printf("hd gluing changeofbasis_1x8x1x1w avg %s: ref_fragment=%.2f fused=%.2f speedup=%.2fx reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           ref_basis_batch,
           fused_basis_batch,
           ref_basis_batch / fused_basis_batch,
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
}
