#include "poke.h"
#include <hd.h>
#include <hd_opt.h>
#include <endomorphism_action.h>
#include <torsion_constants.h>
#include <klpt.h>
#include <quaternion.h>
#include <intbig.h>
#include <ec.h>
#include <rng.h>
#include <id2iso.h>
#include <biextension.h>
#include <fips202.h>
#include <poke_component_profile.h>
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "curve.h"
#include "fpx.h"

static int
thetachain(ec_point_51t out_curve[2],
                  ec_point_51t out_point1[6],
                  ec_point_51t out_point2[6],
                  fp2_vec_t A_aff_out[2],
                  const fp2_vec_t A_aff_in[2],
                  const fp2_vec_t A[2],
                  const fp2_vec_t C[2],
                  const ec_point_51t kernel[4],
                  const ec_point_51t t1m2[2],
                  const theta_chain_eval_point_51t eval51[6],
                  int e,
                  const int *strategy)
{
    fp2_vec_t A_aff[2], xP51[4], yP51[4], a24[4], c24[4];
    fp2_vec_t kernel_X51[4], kernel_Z51[4], A_lift51[4];
    fp2_vec_t x_seed51[2], inv_2yP51[2], xQ51[2], xPmQ51[2], recovered_yQ51[2];
    fp8_t kernel_X8, kernel_Z8, A248, C248, A_lift8, xP8, yP8, product_curve51;
    fp8_t x_seed2, inv_2yP2, xQ2, xPmQ2, A2, recovered_yQ2;
    vfp2_t chain_out[HD_OPT_CHAIN_FIXED_SLOTS];
    int inv_offset = 0;

    // Reuse affine curve parameters prepared for xMUL when supplied.
    // Otherwise include both curve denominators in the kernel Z batch.
    // Scalar preparation stays in the ASM Montgomery domain until packing.
    fp2_t inv64[8], a64[2], x64[4], y64[2], iy64[2], t, c;
    if (A_aff_in == 0) {
        fp2_51to64(&inv64[0], &C[0]);
        fp2_51to64(&inv64[1], &C[1]);
        inv_offset = 2;
    } else {
        fp2_51to64(&a64[0], &A_aff_in[0]);
        fp2_51to64(&a64[1], &A_aff_in[1]);
    }
    for (int i = 0; i < 4; i++) {
        fp2_51to64(&inv64[inv_offset + i], &kernel[i].Z);
    }
    fp2_51to64(&inv64[inv_offset + 4], &t1m2[0].Z);
    fp2_51to64(&inv64[inv_offset + 5], &t1m2[1].Z);
    const int inv_len = inv_offset + 6;
    for (int i = 0; i < inv_len; i++) {
        if (fp2_is_zero(&inv64[i])) {
#ifndef NDEBUG
            fprintf(stderr, "HD_DEBUG prepare-inverse: e=%d index=%d curve_entries=%d\n",
                    e, i, inv_offset);
#endif
            return 0;
        }
    }
    fp2_batched_inv(inv64, inv_len);
    for (int i = 0; i < 2; i++) {
        if (A_aff_in == 0) {
            fp2_51to64(&a64[i], &A[i]);
            fp2_mul(&a64[i], &a64[i], &inv64[i]);
        }
        fp2_64to51(&A_aff[i], &a64[i]);
        if (A_aff_out != 0) {
            A_aff_out[i] = A_aff[i];
        }
    }
    for (int i = 0; i < 4; i++) {
        fp2_51to64(&x64[i], &kernel[i].X);
        fp2_mul(&x64[i], &x64[i], &inv64[inv_offset + i]);
        fp2_64to51(&xP51[i], &x64[i]);
    }
    for (int i = 0; i < 2; i++) {
        fp2_51to64(&t, &t1m2[i].X);
        fp2_mul(&t, &t, &inv64[inv_offset + 4 + i]);
        fp2_64to51(&xPmQ51[i], &t);
        fp2_sqr(&t, &x64[i]);
        fp2_mul(&y64[i], &t, &a64[i]);
        fp2_add(&y64[i], &y64[i], &x64[i]);
        fp2_mul(&t, &t, &x64[i]);
        fp2_add(&y64[i], &y64[i], &t);
        fp2_sqrt(&y64[i]);
        fp2_add(&iy64[i], &y64[i], &y64[i]);
        if (fp2_is_zero(&iy64[i])) {
#ifndef NDEBUG
            fprintf(stderr, "HD_DEBUG prepare-lift: e=%d factor=%d zero 2*y\n", e, i);
#endif
            return 0;
        }
        fp2_64to51(&yP51[i], &y64[i]);
    }
    fp2_batched_inv(iy64, 2);
    for (int i = 0; i < 2; i++) {
        fp2_64to51(&inv_2yP51[i], &iy64[i]);
        x_seed51[i] = xP51[i];
        xQ51[i] = xP51[2 + i];
    }
    {
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&x_seed2)->limb[i] = VSET(0, (&x_seed51[1])->im[i], 0, (&x_seed51[1])->re[i],
                                      0, (&x_seed51[0])->im[i], 0, (&x_seed51[0])->re[i]);
        }
    }
    {
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&inv_2yP2)->limb[i] = VSET(0, (&inv_2yP51[1])->im[i], 0, (&inv_2yP51[1])->re[i],
                                      0, (&inv_2yP51[0])->im[i], 0, (&inv_2yP51[0])->re[i]);
        }
    }
    {
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&xQ2)->limb[i] = VSET(0, (&xQ51[1])->im[i], 0, (&xQ51[1])->re[i],
                                      0, (&xQ51[0])->im[i], 0, (&xQ51[0])->re[i]);
        }
    }
    {
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&xPmQ2)->limb[i] = VSET(0, (&xPmQ51[1])->im[i], 0, (&xPmQ51[1])->re[i],
                                      0, (&xPmQ51[0])->im[i], 0, (&xPmQ51[0])->re[i]);
        }
    }
    {
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&A2)->limb[i] = VSET(0, (&A_aff[1])->im[i], 0, (&A_aff[1])->re[i],
                                      0, (&A_aff[0])->im[i], 0, (&A_aff[0])->re[i]);
        }
    }
    recover_y_from_p_and_pmQ_2x4x1w(&recovered_yQ2, &x_seed2, &inv_2yP2, &xQ2, &xPmQ2, &A2);
    {
        // Extract the low/high fp2 pair from 2x4x1w lanes 0/2 and 4/6.
        get_channel_8x1w((&recovered_yQ51[0])->re, (&recovered_yQ2), 0);
        get_channel_8x1w((&recovered_yQ51[0])->im, (&recovered_yQ2), 2);
        get_channel_8x1w((&recovered_yQ51[1])->re, (&recovered_yQ2), 4);
        get_channel_8x1w((&recovered_yQ51[1])->im, (&recovered_yQ2), 6);
    }
    yP51[2] = recovered_yQ51[0];
    yP51[3] = recovered_yQ51[1];

    for (int lane = 0; lane < 4; lane++) {
        kernel_X51[lane] = kernel[lane].X;
        kernel_Z51[lane] = kernel[lane].Z;
        A_lift51[lane] = A_aff[lane & 1];
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&kernel_X8)->limb[i] = VSET((&kernel_X51[0])->im[i], (&kernel_X51[0])->re[i],
                                      (&kernel_X51[1])->im[i], (&kernel_X51[1])->re[i],
                                      (&kernel_X51[2])->im[i], (&kernel_X51[2])->re[i],
                                      (&kernel_X51[3])->im[i], (&kernel_X51[3])->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&kernel_Z8)->limb[i] = VSET((&kernel_Z51[0])->im[i], (&kernel_Z51[0])->re[i],
                                      (&kernel_Z51[1])->im[i], (&kernel_Z51[1])->re[i],
                                      (&kernel_Z51[2])->im[i], (&kernel_Z51[2])->re[i],
                                      (&kernel_Z51[3])->im[i], (&kernel_Z51[3])->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&A_lift8)->limb[i] = VSET((&A_lift51[0])->im[i], (&A_lift51[0])->re[i],
                                      (&A_lift51[1])->im[i], (&A_lift51[1])->re[i],
                                      (&A_lift51[2])->im[i], (&A_lift51[2])->re[i],
                                      (&A_lift51[3])->im[i], (&A_lift51[3])->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&xP8)->limb[i] = VSET((&xP51[0])->im[i], (&xP51[0])->re[i],
                                      (&xP51[1])->im[i], (&xP51[1])->re[i],
                                      (&xP51[2])->im[i], (&xP51[2])->re[i],
                                      (&xP51[3])->im[i], (&xP51[3])->re[i]);
        }
    }
    // A24=A+2C and C24=4C are packed as E1|E2|E1|E2 for 4x2x1w kernels.
    fp2_51to64(&c, &C[0]);
    fp2_51to64(&t, &A[0]);
    fp2_add(&c, &c, &c);
    fp2_add(&t, &t, &c);
    fp2_add(&c, &c, &c);
    fp2_64to51(&a24[0], &t);
    fp2_64to51(&c24[0], &c);
    a24[2] = a24[0];
    c24[2] = c24[0];

    fp2_51to64(&c, &C[1]);
    fp2_51to64(&t, &A[1]);
    fp2_add(&c, &c, &c);
    fp2_add(&t, &t, &c);
    fp2_add(&c, &c, &c);
    fp2_64to51(&a24[1], &t);
    fp2_64to51(&c24[1], &c);
    a24[3] = a24[1];
    c24[3] = c24[1];
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&A248)->limb[i] = VSET((&a24[0])->im[i], (&a24[0])->re[i],
                                      (&a24[1])->im[i], (&a24[1])->re[i],
                                      (&a24[2])->im[i], (&a24[2])->re[i],
                                      (&a24[3])->im[i], (&a24[3])->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&C248)->limb[i] = VSET((&c24[0])->im[i], (&c24[0])->re[i],
                                      (&c24[1])->im[i], (&c24[1])->re[i],
                                      (&c24[2])->im[i], (&c24[2])->re[i],
                                      (&c24[3])->im[i], (&c24[3])->re[i]);
        }
    }

    int chain_ok = 0;
    for (int sign = 0; sign < 4 && !chain_ok; sign++) {
        fp2_vec_t y_try[4];

        for (int lane = 0; lane < 4; lane++) {
            y_try[lane] = yP51[lane];
        }
        if (sign & 1) {
            fp2_51to64(&t, &y_try[0]);
            fp2_neg(&t, &t);
            fp2_64to51(&y_try[0], &t);
            fp2_51to64(&t, &y_try[2]);
            fp2_neg(&t, &t);
            fp2_64to51(&y_try[2], &t);
        }
        if (sign & 2) {
            fp2_51to64(&t, &y_try[1]);
            fp2_neg(&t, &t);
            fp2_64to51(&y_try[1], &t);
            fp2_51to64(&t, &y_try[3]);
            fp2_neg(&t, &t);
            fp2_64to51(&y_try[3], &t);
        }
        {
            // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
            for (int i = 0; i < FP51_LIMBS; i++) {
                (&yP8)->limb[i] = VSET((&y_try[0])->im[i], (&y_try[0])->re[i],
                                          (&y_try[1])->im[i], (&y_try[1])->re[i],
                                          (&y_try[2])->im[i], (&y_try[2])->re[i],
                                          (&y_try[3])->im[i], (&y_try[3])->re[i]);
            }
        }
        chain_ok = theta_chain_compute1x(chain_out,
                                         &product_curve51,
                                         &kernel_X8,
                                         &kernel_Z8,
                                         &A248,
                                         &C248,
                                         &A_lift8,
                                         &xP8,
                                         &yP8,
                                         eval51,
                                         e,
                                         strategy);
    }
    if (!chain_ok) {
#ifndef NDEBUG
        fprintf(stderr, "HD_DEBUG chain-rejected: e=%d all four sign choices failed\n", e);
#endif
        return 0;
    }

    const int point_ch[2][4] = { { 7, 6, 5, 4 }, { 3, 2, 1, 0 } };

    // product_curve channels 7..0 = A.im, A.re, C.im, C.re, A2.im, A2.re, C2.im, C2.re.
    get_channel_8x1w(out_curve[0].X.re, &product_curve51, 6);
    get_channel_8x1w(out_curve[0].X.im, &product_curve51, 7);
    get_channel_8x1w(out_curve[0].Z.re, &product_curve51, 4);
    get_channel_8x1w(out_curve[0].Z.im, &product_curve51, 5);
    get_channel_8x1w(out_curve[1].X.re, &product_curve51, 2);
    get_channel_8x1w(out_curve[1].X.im, &product_curve51, 3);
    get_channel_8x1w(out_curve[1].Z.re, &product_curve51, 0);
    get_channel_8x1w(out_curve[1].Z.im, &product_curve51, 1);

    for (int batch = 0; batch < 3; batch++) {
        for (int point = 0; point < 2; point++) {
            const int out = 2 * batch + point;
            // product_point lanes are X1, Z1, X2, Z2 for each packed theta point.
            get_channel_8x1w(out_point1[out].X.re, &chain_out[batch].re, point_ch[point][0]);
            get_channel_8x1w(out_point1[out].X.im, &chain_out[batch].im, point_ch[point][0]);
            get_channel_8x1w(out_point1[out].Z.re, &chain_out[batch].re, point_ch[point][1]);
            get_channel_8x1w(out_point1[out].Z.im, &chain_out[batch].im, point_ch[point][1]);
            get_channel_8x1w(out_point2[out].X.re, &chain_out[batch].re, point_ch[point][2]);
            get_channel_8x1w(out_point2[out].X.im, &chain_out[batch].im, point_ch[point][2]);
            get_channel_8x1w(out_point2[out].Z.re, &chain_out[batch].re, point_ch[point][3]);
            get_channel_8x1w(out_point2[out].Z.im, &chain_out[batch].im, point_ch[point][3]);
        }
    }
    return 1;
}

static void
endomorphism_matrix(ibz_mat_2x2_t *mat, quat_alg_elem_t *theta)
{
    ibz_t tmp, content;
    ibz_vec_4_t coeffs;

    ibz_init(&tmp);
    ibz_init(&content);
    ibz_vec_4_init(&coeffs);

    quat_alg_make_primitive(&coeffs, &content, theta, &MAXORD_O0, &QUATALG_PINFTY);
    assert(ibz_get(&content) % 2 == 1);

    ibz_set(&(*mat)[0][0], 0);
    ibz_set(&(*mat)[0][1], 0);
    ibz_set(&(*mat)[1][0], 0);
    ibz_set(&(*mat)[1][1], 0);

    for (unsigned i = 0; i < 2; ++i) {
        ibz_add(&(*mat)[i][i], &(*mat)[i][i], &coeffs[0]);
        for (unsigned j = 0; j < 2; ++j) {
            ibz_mul(&tmp, &ACTION_GEN2[i][j], &coeffs[1]);
            ibz_add(&(*mat)[i][j], &(*mat)[i][j], &tmp);
            ibz_mul(&tmp, &ACTION_GEN3[i][j], &coeffs[2]);
            ibz_add(&(*mat)[i][j], &(*mat)[i][j], &tmp);
            ibz_mul(&tmp, &ACTION_GEN4[i][j], &coeffs[3]);
            ibz_add(&(*mat)[i][j], &(*mat)[i][j], &tmp);
            ibz_mul(&(*mat)[i][j], &(*mat)[i][j], &content);
        }
    }

    ibz_vec_4_finalize(&coeffs);
    ibz_finalize(&content);
    ibz_finalize(&tmp);
}

static void
matrix_application(digit_t k[3][NWORDS_ORDER],
                   digit_t l[3][NWORDS_ORDER],
                   const ibz_mat_2x2_t *mat,
                   const ibz_t *modulus)
{
    ibz_t m00, m01, m10, m11, tmp;

    ibz_init(&m00);
    ibz_init(&m01);
    ibz_init(&m10);
    ibz_init(&m11);
    ibz_init(&tmp);

    ibz_mod(&m00, &(*mat)[0][0], modulus);
    ibz_mod(&m01, &(*mat)[0][1], modulus);
    ibz_mod(&m10, &(*mat)[1][0], modulus);
    ibz_mod(&m11, &(*mat)[1][1], modulus);

    ibz_to_digits(k[0], &m00);
    ibz_to_digits(l[0], &m10);
    ibz_to_digits(k[1], &m01);
    ibz_to_digits(l[1], &m11);

    ibz_sub(&tmp, &m00, &m01);
    ibz_mod(&tmp, &tmp, modulus);
    ibz_to_digits(k[2], &tmp);
    ibz_sub(&tmp, &m10, &m11);
    ibz_mod(&tmp, &tmp, modulus);
    ibz_to_digits(l[2], &tmp);

    ibz_finalize(&tmp);
    ibz_finalize(&m11);
    ibz_finalize(&m10);
    ibz_finalize(&m01);
    ibz_finalize(&m00);
}

/* Affinize 0..8 RADIX-51 points, sharing one inversion; reject Z=0. */
static int
ec_affine_batch(ec_point_51t **points, int count)
{
    ec_point_51t *need_inv[8];
    fp2_t inv[8], z, x;
    int inv_len = 0;

    for (int i = 0; i < count; i++) {
        fp2_51to64(&z, &points[i]->Z);
        if (fp2_is_zero(&z)) {
            return 0;
        }
        if (!fp2_is_one(&z)) {
            inv[inv_len] = z;
            need_inv[inv_len++] = points[i];
        }
    }
    if (inv_len == 0) {
        return 1;
    }
    fp2_batched_inv(inv, inv_len);
    for (int i = 0; i < inv_len; i++) {
        fp2_51to64(&x, &need_inv[i]->X);
        fp2_mul(&x, &x, &inv[i]);
        fp2_64to51(&need_inv[i]->X, &x);
        memcpy(need_inv[i]->Z.re, ONE_51, sizeof(need_inv[i]->Z.re));
        memset(need_inv[i]->Z.im, 0, sizeof(need_inv[i]->Z.im));
    }
    return 1;
}

static int
endomorphism_apply_basis(ec_basis_t *three_basis,
                         ec_basis_t *even_basis,
                         const ec_curve_t *curve,
                         quat_alg_elem_t *theta)
{
    ibz_mat_2x2_t mat;
    ibz_t pow_three, pow_two;
    digit_t three_k[3][NWORDS_ORDER] = {{ 0 }};
    digit_t three_l[3][NWORDS_ORDER] = {{ 0 }};
    digit_t even_k[3][NWORDS_ORDER] = {{ 0 }};
    digit_t even_l[3][NWORDS_ORDER] = {{ 0 }};
    ec_basis_t in_three, in_even;
    ec_point_51t P_norm[2], Q_norm[2], PpQ_norm[2], PmQ_norm[2];
    ec_point_51t out[3];
    fp2_vec_t A_affine[2];
    ec_point_t *three_out[3] = { &three_basis->P, &three_basis->Q, &three_basis->PmQ };
    ec_point_t *even_out[3] = { &even_basis->P, &even_basis->Q, &even_basis->PmQ };
    int ok = 1;

    ibz_mat_2x2_init(&mat);
    ibz_init(&pow_three);
    ibz_init(&pow_two);

    copy_point(&in_three.P, &three_basis->P);
    copy_point(&in_three.Q, &three_basis->Q);
    copy_point(&in_three.PmQ, &three_basis->PmQ);
    copy_point(&in_even.P, &even_basis->P);
    copy_point(&in_even.Q, &even_basis->Q);
    copy_point(&in_even.PmQ, &even_basis->PmQ);

    endomorphism_matrix(&mat, theta);
    ibz_pow(&pow_three, &ibz_const_three, POWER_OF_3);
    ibz_pow(&pow_two, &ibz_const_two, POWER_OF_2);
    matrix_application(three_k, three_l, &mat, &pow_three);
    matrix_application(even_k, even_l, &mat, &pow_two);

    {
        const ec_basis_t *basis[2] = { &in_three, &in_even };
        ec_point_51t *points[8] = {
            &P_norm[0], &Q_norm[0], &PpQ_norm[0], &PmQ_norm[0],
            &P_norm[1], &Q_norm[1], &PpQ_norm[1], &PmQ_norm[1]
        };

        for (int lane = 0; lane < 2; lane++) {
            ec_point_t PpQ;

            xADD(&PpQ, &basis[lane]->P, &basis[lane]->Q, &basis[lane]->PmQ);
            ec64to51(&P_norm[lane], &basis[lane]->P);
            ec64to51(&Q_norm[lane], &basis[lane]->Q);
            ec64to51(&PpQ_norm[lane], &PpQ);
            ec64to51(&PmQ_norm[lane], &basis[lane]->PmQ);
        }
        /* Both bases use the same affine curve coefficient, carried below p. */
        mp_64to51(&A_affine[0].re, &curve->A.re);
        mp_64to51(&A_affine[0].im, &curve->A.im);
        A_affine[1] = A_affine[0];
        if (!ec_affine_batch(points, 8)) {
            ok = 0;
            goto cleanup;
        }
    }

    /* Per basis: the P and Q images in one (2x4x1x1)-way call and the P-Q
     * image in one (1x4x2x1)-way call, both at the basis' scalar length. */
    for (int b = 0; b < 2; b++) {
        digit_t (*k)[NWORDS_ORDER] = b ? even_k : three_k;
        digit_t (*l)[NWORDS_ORDER] = b ? even_l : three_l;
        ec_point_t **dst = b ? even_out : three_out;
        const unsigned bits = b ? POWER_OF_2 : THREEpF_bitlen;
        const unsigned kbits[2] = { bits, bits };
        const ec_point_51t P2[2] = { P_norm[b], P_norm[b] }, Q2[2] = { Q_norm[b], Q_norm[b] };
        const ec_point_51t S2[2] = { PpQ_norm[b], PpQ_norm[b] }, D2[2] = { PmQ_norm[b], PmQ_norm[b] };
        const fp2_vec_t A2[2] = { A_affine[b], A_affine[b] };
        xdbmul_1x4x2x1w_package_t pack;

        if (!xDBLMUL_2x4x1x1w(out, P2, k, Q2, l, S2, D2, kbits, A2) ||
            !xDBLMUL_1x4x2x1w_package(&pack, &P_norm[b], k[2], &Q_norm[b], l[2],
                                      &PpQ_norm[b], &PmQ_norm[b], bits, &A_affine[b]) ||
            !xDBLMUL_1x4x2x1w(&out[2], &pack)) {
            ok = 0;
            goto cleanup;
        }
        for (int i = 0; i < 3; i++) {
            ec51to64(dst[i], &out[i]);
        }
    }

cleanup:
    ibz_finalize(&pow_two);
    ibz_finalize(&pow_three);
    ibz_mat_2x2_finalize(&mat);
    return ok;
}

int ibz_random_matrix(ibz_mat_2x2_t mat22, const ibz_t *modulus, shake256ctx *state) {
    ibz_t gcd, det;
    ibz_init(&gcd);
    ibz_init(&det);
    while (1) {
        if (state != NULL) {
            ibz_rand_interval_with_state(&mat22[0][0], &ibz_const_zero, modulus, state);
            ibz_rand_interval_with_state(&mat22[0][1], &ibz_const_zero, modulus, state);
            ibz_rand_interval_with_state(&mat22[1][0], &ibz_const_zero, modulus, state);
            ibz_rand_interval_with_state(&mat22[1][1], &ibz_const_zero, modulus, state);
        } else {
            ibz_rand_interval(&mat22[0][0], &ibz_const_zero, modulus);
            ibz_rand_interval(&mat22[0][1], &ibz_const_zero, modulus);
            ibz_rand_interval(&mat22[1][0], &ibz_const_zero, modulus);
            ibz_rand_interval(&mat22[1][1], &ibz_const_zero, modulus);
        }
        ibz_mul(&det, &mat22[0][0], &mat22[1][1]);
        ibz_mul(&gcd, &mat22[0][1], &mat22[1][0]);
        ibz_sub(&det, &det, &gcd);
        ibz_gcd(&gcd, &det, modulus);
        if (ibz_is_one(&gcd)) {
            break;
        }
    }
    ibz_finalize(&gcd);
    ibz_finalize(&det);
    return 1;
}

int ibz_random_unit(ibz_t *q, const ibz_t *modulus, shake256ctx *state) {
    ibz_t gcd;
    ibz_init(&gcd);
    while (1) {
        if (state != NULL) {
            ibz_rand_interval_with_state(q, &ibz_const_zero, modulus, state);
        } else {
            ibz_rand_interval(q, &ibz_const_zero, modulus);
        }
        ibz_gcd(&gcd, q, modulus);
        if (ibz_is_one(&gcd)) {
            break;
        }
    }
    ibz_finalize(&gcd);
    return 1;
}

int keygen(poke_sk_t *sk, poke_pk_t *pk) {
    ibz_t q, alpha, beta, gamma, delta, rhs, deg;
    ibz_t A, q_bound;

    ibz_init(&q); ibz_init(&alpha); ibz_init(&beta);
    ibz_init(&gamma); ibz_init(&delta); ibz_init(&rhs); ibz_init(&deg);
    ibz_init(&A); ibz_init(&q_bound);
    ibz_div_2exp(&A, &TORSION_PLUS_2POWER, 2);
    ibz_div_2exp(&q_bound, &TORSION_PLUS_2POWER, 4);
    // Set q to a random value in the range [0, TORSION_PLUS_2POWER)
    for(int i = 0; i < 1000; i++) {
        ibz_rand_interval(&q, &ibz_const_zero, &q_bound);
        ibz_sub(&deg, &A, &q);
        if (ibz_divides(&q, &ibz_const_two) == 0 && ibz_divides(&q, &ibz_const_three) == 0 && ibz_divides(&q, &ibz_const_five) == 0
            && ibz_divides(&deg, &ibz_const_three) == 0 && ibz_divides(&deg, &ibz_const_five) == 0) {
            break;
        }
    }
    ibz_mul(&rhs, &deg, &q);
    ibz_mul(&rhs, &rhs, &TORSION_PLUS_3POWER);
    ibz_random_unit(&alpha, &A, NULL);
    ibz_random_unit(&beta, &A, NULL);
    ibz_random_unit(&gamma, &TORSION_PLUS_3POWER, NULL);
    ibz_random_unit(&delta, &TORSION_PLUS_CPOWER, NULL);

    memset(&sk->deg, 0, NWORDS_ORDER * RADIX / 8);
    memset(&sk->alpha, 0, NWORDS_ORDER * RADIX / 8);
    memset(&sk->beta, 0, NWORDS_ORDER * RADIX / 8);
    memset(&sk->delta, 0, NWORDS_ORDER * RADIX / 8);

    ibz_to_digits(sk->deg, &q);
    ibz_to_digits(sk->alpha, &alpha);
    ibz_to_digits(sk->beta, &beta);
    ibz_to_digits(sk->delta, &delta);

    ec_curve_t curve = CURVE_E0;

    quat_alg_elem_t tau;
    quat_alg_elem_init(&tau);
    if(represent_integer(&tau, &rhs, &QUATALG_PINFTY) == 0) {
        printf("Failed to represent integer in non-diagonal form\n");
        return 1;
    }
    ec_basis_t E0_two, E0_three, E0_five;
    copy_point(&E0_two.P, &BASIS_EVEN.P);
    copy_point(&E0_two.Q, &BASIS_EVEN.Q);
    copy_point(&E0_two.PmQ, &BASIS_EVEN.PmQ);
    copy_point(&E0_three.P, &BASIS_THREE.P);
    copy_point(&E0_three.Q, &BASIS_THREE.Q);
    copy_point(&E0_three.PmQ, &BASIS_THREE.PmQ);

    if (!endomorphism_apply_basis(&E0_three, &E0_two, &curve, &tau)) {
        quat_alg_elem_finalize(&tau);
        fprintf(stderr, "keygen fail: endomorphism_apply_basis\n");
        return 0;
    }
    quat_alg_elem_finalize(&tau);

    ec_point_51t isog_kernel_51;

    ibz_t three_m1_order, remainder;
    ibz_init(&three_m1_order);
    ibz_init(&remainder);
    ibz_div(&three_m1_order, &remainder, &TORSION_PLUS_3POWER, &ibz_const_three);
    ec_point_51t test_input[2], test_output[2];
    fp2_vec_t E0_affine_A;
    digit_t three_m1_scalar[NWORDS_ORDER] = { 0 };
    ibz_to_digits(three_m1_scalar, &three_m1_order);
    ec64to51(&test_input[0], &E0_three.P);
    ec64to51(&test_input[1], &E0_three.Q);
    E0_affine_A = (fp2_vec_t){0};
    xMUL_2x4x1x1w(&test_output[0],
                  &test_output[1],
                  &test_input[0],
                  &test_input[1],
                  three_m1_scalar,
                  three_m1_scalar,
                  ibz_bitsize(&three_m1_order),
                  &E0_affine_A,
                  &E0_affine_A);
    if (fp2_vec_is_zero(&test_output[0].Z) != 0xffffffffu) {
        isog_kernel_51 = test_input[0];
    } else if (fp2_vec_is_zero(&test_output[1].Z) != 0xffffffffu) {
        isog_kernel_51 = test_input[1];
    } else {
        printf("invalid 3^b-torsion points\n");
        return 1;
    }

    ec_curve_t E1;
    ec_point_t E1_A24;
    ec_point_51t E0_two_51[3], curve_A24_51, E1_A24_51;

    ec64to51(&E0_two_51[0], &E0_two.P);
    ec64to51(&E0_two_51[1], &E0_two.Q);
    ec64to51(&E0_two_51[2], &E0_two.PmQ);
    fp2_set_one(&E1_A24.x);
    fp2_add(&E1_A24.x, &E1_A24.x, &E1_A24.x);
    fp2_add(&E1_A24.z, &E1_A24.x, &E1_A24.x);
    ec64to51(&curve_A24_51, &E1_A24);
    E1_A24_51 = curve_A24_51;
    vec_3isog_strategy(&isog_kernel_51, &E1_A24_51, E0_two_51, 3, POWER_OF_3);
    ec51to64(&E1_A24, &E1_A24_51);
    A24_to_AC(&E1, &E1_A24);
    E1.is_A24_computed_and_normalized = false;

    // Evaluating the theta-based 2-dim isogeny
    theta_couple_curve_t E01;
    theta_couple_point_t T1, T2, T1m2;
    E01.E1 = curve; E01.E2 = E1;

    copy_point(&T1.P1, &BASIS_EVEN.P);
    copy_point(&T2.P1, &BASIS_EVEN.Q);
    copy_point(&T1m2.P1, &BASIS_EVEN.PmQ);
    ibz_t inverse;
    ibz_init(&inverse);
    ibz_invmod(&inverse, &TORSION_PLUS_3POWER, &TORSION_PLUS_2POWER);
    /* This public inverse has 126/189/256 bits, at least the q bound a-4. */

    ec_point_51t pre_mul[6];
    digit_t pre_mul_k[2][NWORDS_ORDER] = {{0}};
    fp2_vec_t E01_aff[2];
    E01_aff[0] = E0_affine_A;
    {
        fp2_t a = E1.C;
        fp2_inv(&a);
        fp2_mul(&a, &E1.A, &a);
        fp2_64to51(&E01_aff[1], &a);
    }
    ec64to51(&pre_mul[0], &T1.P1);
    ec64to51(&pre_mul[1], &T2.P1);
    ec64to51(&pre_mul[2], &T1m2.P1);
    pre_mul[3] = E0_two_51[0];
    pre_mul[4] = E0_two_51[1];
    pre_mul[5] = E0_two_51[2];
    ibz_to_digits(pre_mul_k[0], &q);
    ibz_to_digits(pre_mul_k[1], &inverse);

    // Three E0/q tasks and one E1/inverse task, then the remaining two E1 tasks.
    xMUL_4x2x1x1w(&pre_mul[0], &pre_mul[1], &pre_mul[2], &pre_mul[3],
        (const digit_t *const[]){pre_mul_k[0], pre_mul_k[0], pre_mul_k[0], pre_mul_k[1]},
        ibz_bitsize(&inverse),
        (const fp2_vec_t *const[]){&curve_A24_51.X, &curve_A24_51.X, &curve_A24_51.X, &E1_A24_51.X},
        (const fp2_vec_t *const[]){&curve_A24_51.Z, &curve_A24_51.Z, &curve_A24_51.Z, &E1_A24_51.Z});
    xMUL_2x4x1x1w(&pre_mul[4], &pre_mul[5], &pre_mul[4], &pre_mul[5],
        pre_mul_k[1], pre_mul_k[1], ibz_bitsize(&inverse), &E01_aff[1], &E01_aff[1]);
    ec51to64(&T1.P1, &pre_mul[0]);
    ec51to64(&T2.P1, &pre_mul[1]);
    ec51to64(&T1m2.P1, &pre_mul[2]);
    ec51to64(&E0_two.P, &pre_mul[3]);
    ec51to64(&E0_two.Q, &pre_mul[4]);
    ec51to64(&E0_two.PmQ, &pre_mul[5]);

    T1.P2 = E0_two.P;
    T2.P2 = E0_two.Q;
    T1m2.P2 = E0_two.PmQ;


    // Point evaluation via vectorized 2-dim isogeny chain.
    jac_point_t R, S, X, Y, T;
    ec_basis_t tmp_basis;
    copy_point(&tmp_basis.P, &E0_two.P);
    copy_point(&tmp_basis.Q, &E0_two.Q);
    copy_point(&tmp_basis.PmQ, &E0_two.PmQ);

    copy_point(&E0_three.P, &BASIS_THREE.P);
    copy_point(&E0_three.Q, &BASIS_THREE.Q);
    copy_point(&E0_three.PmQ, &BASIS_THREE.PmQ);
    copy_point(&E0_five.P, &BASIS_C.P);
    copy_point(&E0_five.Q, &BASIS_C.Q);
    copy_point(&E0_five.PmQ, &BASIS_C.PmQ);

    lift_basis(&R, &S, &E0_three, &curve);
    lift_basis(&X, &Y, &E0_five, &curve);

    // P23x = R + X and Q23x = S + Y.
    jac_point_t P23x, Q23x, PmQ23x;
    ADD(&P23x, &R, &X, &curve);
    ADD(&Q23x, &S, &Y, &curve);
    jac_neg(&T, &Q23x);
    ADD(&PmQ23x, &P23x, &T, &curve);

    ec_basis_t eval_points, RS;
    jac_to_xz(&eval_points.P, &P23x);
    jac_to_xz(&eval_points.Q, &Q23x);
    jac_to_xz(&eval_points.PmQ, &PmQ23x);
    ec_curve_to_basis_35(&RS, &E01.E2);

    theta_couple_point_t chain_eval_input[6];
    theta_chain_eval_point_51t eval51[6];
    ec_point_51t out_curve51[2], out_point1_51[6], out_point2_51[6];
    ec_point_51t chain_kernel51[4], chain_t1m2_51[2];
    fp2_vec_t chain_A51[2], chain_C51[2], chain_A_aff[2];

    for (int point = 0; point < 6; point++) {
        ec_set_zero(&chain_eval_input[point].P1);
        ec_set_zero(&chain_eval_input[point].P2);
    }
    copy_point(&chain_eval_input[0].P1, &eval_points.P);
    copy_point(&chain_eval_input[1].P1, &eval_points.Q);
    copy_point(&chain_eval_input[2].P1, &eval_points.PmQ);
    copy_point(&chain_eval_input[3].P2, &RS.P);
    copy_point(&chain_eval_input[4].P2, &RS.Q);
    copy_point(&chain_eval_input[5].P2, &RS.PmQ);

    {
        mp_64to51(&(&chain_A51[0])->re, &(&E01.E1.A)->re);
        mp_64to51(&(&chain_A51[0])->im, &(&E01.E1.A)->im);
    }
    {
        mp_64to51(&(&chain_A51[1])->re, &(&E01.E2.A)->re);
        mp_64to51(&(&chain_A51[1])->im, &(&E01.E2.A)->im);
    }
    {
        mp_64to51(&(&chain_C51[0])->re, &(&E01.E1.C)->re);
        mp_64to51(&(&chain_C51[0])->im, &(&E01.E1.C)->im);
    }
    {
        mp_64to51(&(&chain_C51[1])->re, &(&E01.E2.C)->re);
        mp_64to51(&(&chain_C51[1])->im, &(&E01.E2.C)->im);
    }
    ec64to51(&chain_kernel51[0], &T1.P1);
    ec64to51(&chain_kernel51[1], &T1.P2);
    ec64to51(&chain_kernel51[2], &T2.P1);
    ec64to51(&chain_kernel51[3], &T2.P2);
    ec64to51(&chain_t1m2_51[0], &T1m2.P1);
    ec64to51(&chain_t1m2_51[1], &T1m2.P2);
    for (int point = 0; point < 6; point++) {
        ec64to51(&eval51[point].P1, &chain_eval_input[point].P1);
        ec64to51(&eval51[point].P2, &chain_eval_input[point].P2);
    }

    int theta_ok;
    POKE_COMPONENT_PROFILE_CALL(
        POKE_COMPONENT_STAGE_TWO_TWO_ISOGENY_CHAIN,
        theta_ok,
        thetachain(out_curve51,
                   out_point1_51,
                   out_point2_51,
                   chain_A_aff,
                   E01_aff,
                   chain_A51,
                   chain_C51,
                   chain_kernel51,
                   chain_t1m2_51,
                   eval51,
                   POWER_OF_2 - 2,
                   strategies[2]));
    if (!theta_ok) {
        fprintf(stderr, "keygen fail: theta_chain\n");
        return 0;
    }

    ec_basis_51t imPQ_basis51, imRS_basis51;
    imPQ_basis51.P = out_point1_51[0];
    imPQ_basis51.Q = out_point1_51[1];
    imPQ_basis51.PmQ = out_point1_51[2];
    imRS_basis51.P = out_point1_51[3];
    imRS_basis51.Q = out_point1_51[4];
    imRS_basis51.PmQ = out_point1_51[5];

    digit_t x1[NWORDS_ORDER] = {0}, x2[NWORDS_ORDER] = {0};
    digit_t x3[NWORDS_ORDER] = {0}, x4[NWORDS_ORDER] = {0};
    digit_t x5[NWORDS_ORDER] = {0}, x6[NWORDS_ORDER] = {0};
    digit_t t[NWORDS_ORDER] = {0};
    const int nwords = (THREE_FIVE_bitlen + RADIX) / RADIX;

    ec_dlog_weil_35_pairing_parallel_51(x1, x2, x3, x4, &imRS_basis51, &imPQ_basis51, &out_curve51[0]);
    mp_add(x5, x1, THREE_FIVE_pF, nwords);
    mp_sub(t, x5, x3, nwords);
    if (mp_compare(t, THREE_FIVE_pF, nwords) != -1) {
        mp_sub(x5, t, THREE_FIVE_pF, nwords);
    } else {
        memcpy(x5, t, NWORDS_ORDER * RADIX / 8);
    }

    mp_add(x6, x2, THREE_FIVE_pF, nwords);
    mp_sub(t, x6, x4, nwords);
    if (mp_compare(t, THREE_FIVE_pF, nwords) != -1) {
        mp_sub(x6, t, THREE_FIVE_pF, nwords);
    } else {
        memcpy(x6, t, NWORDS_ORDER * RADIX / 8);
    }

    ec_point_51t imPQ23x51[3];
    ec_point_51t db_P_norm[2], db_Q_norm[2], db_PpQ_norm[2], db_PmQ_norm[2];
    fp2_vec_t db_A_affine[2];
    digit_t db_k[2][NWORDS_ORDER] = {{0}};
    digit_t db_l[2][NWORDS_ORDER] = {{0}};
    const unsigned db_kbits[2] = { THREE_FIVE_bitlen, THREE_FIVE_bitlen };
    xdbmul_1x4x2x1w_package_t db_pack;

    {
        ec_point_t PpQ;
        ec_point_51t *points[4] = {
            &db_P_norm[0], &db_Q_norm[0], &db_PpQ_norm[0], &db_PmQ_norm[0]
        };

        xADD(&PpQ, &RS.P, &RS.Q, &RS.PmQ);
        ec64to51(&db_P_norm[0], &RS.P);
        ec64to51(&db_Q_norm[0], &RS.Q);
        ec64to51(&db_PpQ_norm[0], &PpQ);
        ec64to51(&db_PmQ_norm[0], &RS.PmQ);
        if (!ec_affine_batch(points, 4)) {
            fprintf(stderr, "keygen fail: ec_affine_batch\n");
            return 0;
        }
        db_P_norm[1] = db_P_norm[0];  db_Q_norm[1] = db_Q_norm[0];
        db_PpQ_norm[1] = db_PpQ_norm[0];  db_PmQ_norm[1] = db_PmQ_norm[0];
        db_A_affine[0] = chain_A_aff[1];  db_A_affine[1] = chain_A_aff[1];
    }
    memcpy(db_k[0], x1, sizeof(x1));
    memcpy(db_l[0], x2, sizeof(x2));
    memcpy(db_k[1], x3, sizeof(x3));
    memcpy(db_l[1], x4, sizeof(x4));

    if (!xDBLMUL_2x4x1x1w(imPQ23x51, db_P_norm, db_k, db_Q_norm, db_l,
                           db_PpQ_norm, db_PmQ_norm, db_kbits,
                           db_A_affine)) {
        fprintf(stderr, "keygen fail: xdbmul 2x4\n");
        return 0;
    }
    if (!xDBLMUL_1x4x2x1w_package(&db_pack, &db_P_norm[0], x5,
                                  &db_Q_norm[0], x6, &db_PpQ_norm[0],
                                  &db_PmQ_norm[0], THREE_FIVE_bitlen,
                                  &db_A_affine[0])) {
        fprintf(stderr, "keygen fail: xdbmul package\n");
        return 0;
    }
    if (!xDBLMUL_1x4x2x1w(&imPQ23x51[2], &db_pack)) {
        fprintf(stderr, "keygen fail: xdbmul 1x4\n");
        return 0;
    }
    // Compute X_A, Y_B
    ibz_t cofactor;
    ibz_init(&cofactor);
    ibz_invmod(&cofactor, &TORSION_PLUS_23POWER, &TORSION_PLUS_CPOWER);
    ibz_mul(&cofactor, &cofactor, &TORSION_PLUS_23POWER);
    ec_point_51t pk_mul_in[8], pk_mul_out[8];
    fp2_vec_t pk_mul_A24[8], pk_mul_C24[8];
    digit_t pk_mul_k[8][NWORDS_ORDER] = {{0}};
    ibz_t combined_scalar;
    ibz_init(&combined_scalar);

    ibz_mul(&combined_scalar, &cofactor, &delta);
    ibz_mod(&combined_scalar, &combined_scalar, &TORSION_PLUS_3CPOWER);
    ibz_to_digits(pk_mul_k[0], &combined_scalar);
    memcpy(pk_mul_k[1], pk_mul_k[0], sizeof(pk_mul_k[1]));
    memcpy(pk_mul_k[2], pk_mul_k[0], sizeof(pk_mul_k[2]));
    ibz_invmod(&cofactor, &TORSION_PLUS_2CPOWER, &TORSION_PLUS_3POWER);
    ibz_mul(&cofactor, &cofactor, &TORSION_PLUS_2CPOWER);
    ibz_mul(&combined_scalar, &cofactor, &gamma);
    ibz_mod(&combined_scalar, &combined_scalar, &TORSION_PLUS_3CPOWER);
    ibz_to_digits(pk_mul_k[3], &combined_scalar);
    memcpy(pk_mul_k[4], pk_mul_k[3], sizeof(pk_mul_k[4]));
    memcpy(pk_mul_k[5], pk_mul_k[3], sizeof(pk_mul_k[5]));
    pk_mul_in[0] = imPQ23x51[0];
    pk_mul_in[1] = imPQ23x51[1];
    pk_mul_in[2] = imPQ23x51[2];
    for (int lane = 3; lane < 6; lane++) {
        pk_mul_in[lane] = pk_mul_in[lane - 3];
    }
    {
        fp2_t a, x, z;
        fp2_51to64(&a, &chain_A_aff[1]);
        fp2_set_one(&z);
        fp2_add(&x, &z, &z);
        fp2_add(&z, &x, &x);
        fp2_add(&x, &a, &x);
        fp2_64to51(&pk_mul_A24[0], &x);
        fp2_64to51(&pk_mul_C24[0], &z);
    }
    /* Fill the last two lanes with the independent P2/Q2 multiplications.
     * alpha,beta <2^(POWER_OF_2-2); leading zero bits up to THREE_FIVE_bitlen
     * preserve their values and keep the entire batch on one public schedule. */
    ec64to51(&pk_mul_in[6], &tmp_basis.P);
    ec64to51(&pk_mul_in[7], &tmp_basis.Q);
    memcpy(pk_mul_k[6], sk->alpha, sizeof(pk_mul_k[6]));
    memcpy(pk_mul_k[7], sk->beta, sizeof(pk_mul_k[7]));
    for (int lane = 0; lane < 8; lane++) {
        pk_mul_A24[lane] = pk_mul_A24[0];
        pk_mul_C24[lane] = pk_mul_C24[0];
    }
    xMUL_8x1x1x1w(pk_mul_out, pk_mul_in, pk_mul_k, THREE_FIVE_bitlen,
                  pk_mul_A24, pk_mul_C24);
    ec51to64(&pk->PQxy.P, &pk_mul_out[0]);
    ec51to64(&pk->PQxy.Q, &pk_mul_out[1]);
    ec51to64(&pk->PQxy.PmQ, &pk_mul_out[2]);
    ec51to64(&pk->PQ3.P, &pk_mul_out[3]);
    ec51to64(&pk->PQ3.Q, &pk_mul_out[4]);
    ec51to64(&pk->PQ3.PmQ, &pk_mul_out[5]);
    ibz_finalize(&combined_scalar);

    // Compute P2, Q2
    ec_point_51t pq2_P, pq2_Q, pq2_PmQ, pq2_PpQ, pq2_out;
    ec_point_t pq2_PpQ64;
    xdbmul_1x4x2x1w_package_t pq2_pack;
    ec64to51(&pq2_P, &tmp_basis.P);
    ec64to51(&pq2_Q, &tmp_basis.Q);
    ec51to64(&pk->PQ2.P, &pk_mul_out[6]);
    ec51to64(&pk->PQ2.Q, &pk_mul_out[7]);
    xADD(&pq2_PpQ64, &tmp_basis.P, &tmp_basis.Q, &tmp_basis.PmQ);
    ec64to51(&pq2_PmQ, &tmp_basis.PmQ);
    ec64to51(&pq2_PpQ, &pq2_PpQ64);
    {
        ec_point_51t *points[4] = {
            &pq2_P, &pq2_Q, &pq2_PpQ, &pq2_PmQ
        };

        if (!ec_affine_batch(points, 4)) {
            fprintf(stderr, "keygen fail: normalize pq2\n");
            return 0;
        }
    }
    if (!xDBLMUL_1x4x2x1w_package(&pq2_pack,
                                  &pq2_P,
                                  sk->alpha,
                                  &pq2_Q,
                                  sk->beta,
                                  &pq2_PpQ,
                                  &pq2_PmQ,
                                  POWER_OF_2 - 2,
                                  &chain_A_aff[1])) {
        fprintf(stderr, "keygen fail: pq2 package\n");
        return 0;
    }
    if (!xDBLMUL_1x4x2x1w(&pq2_out, &pq2_pack)) {
        fprintf(stderr, "keygen fail: pq2 xdbmul\n");
        return 0;
    }
    ec51to64(&pk->PQ2.PmQ, &pq2_out);

    pk->EA = E01.E2;
    mp_51to64(&pk->EA.A.re, &chain_A_aff[1].re);
    mp_51to64(&pk->EA.A.im, &chain_A_aff[1].im);
    fp2_set_one(&pk->EA.C);

    /* C=1: normalized A24 is (A+2)/4, with no inversion. */
    fp2_add(&pk->EA.A24.x, &pk->EA.C, &pk->EA.C);
    fp2_add(&pk->EA.A24.x, &pk->EA.A24.x, &pk->EA.A);
    fp_half(&pk->EA.A24.x.re, &pk->EA.A24.x.re);
    fp_half(&pk->EA.A24.x.im, &pk->EA.A24.x.im);
    fp_half(&pk->EA.A24.x.re, &pk->EA.A24.x.re);
    fp_half(&pk->EA.A24.x.im, &pk->EA.A24.x.im);
    fp2_set_one(&pk->EA.A24.z);
    pk->EA.is_A24_computed_and_normalized = true;

    ibz_finalize(&three_m1_order);
    ibz_finalize(&cofactor);
    ibz_finalize(&remainder);
    ibz_finalize(&inverse);
    ibz_finalize(&q);
    ibz_finalize(&alpha);
    ibz_finalize(&beta);
    ibz_finalize(&delta);
    ibz_finalize(&gamma);
    ibz_finalize(&rhs);
    ibz_finalize(&deg);
    ibz_finalize(&A);
    ibz_finalize(&q_bound);
    return 1;
}

int encrypt(poke_ct_t *ct, const poke_pk_t *pk, const unsigned char *m, const size_t m_len, const unsigned char *seed, const size_t seed_len) {
    ibz_mat_2x2_t mask_xy;
    ibz_t beta, omega, omega_inv, TT, A;
    shake256ctx state;

    digit_t beta_scalar[NWORDS_ORDER] = {0}, omega_scalar[NWORDS_ORDER] = {0}, omega_inv_scalar[NWORDS_ORDER] = {0};
    digit_t mask_xy_scalar[6][NWORDS_ORDER] = {0};

    ibz_init(&beta);
    ibz_init(&omega);
    ibz_init(&omega_inv);
    ibz_init(&TT);
    ibz_init(&A);
    ibz_mat_2x2_init(&mask_xy);

    ibz_div_2exp(&A, &TORSION_PLUS_2POWER, 2);
    if (seed != NULL) {
        shake256_absorb(&state, seed, seed_len);
        ibz_random_unit(&beta, &TORSION_PLUS_3POWER, &state);
        ibz_random_unit(&omega, &A, &state);
        ibz_random_matrix(mask_xy, &TORSION_PLUS_CPOWER, &state);
        shake256_ctx_release(&state);
    }
    else {
        ibz_random_unit(&beta, &TORSION_PLUS_3POWER, NULL);
        ibz_random_unit(&omega, &A, NULL);
        ibz_random_matrix(mask_xy, &TORSION_PLUS_CPOWER, NULL);
    }
    ibz_invmod(&omega_inv, &omega, &A);
    ibz_to_digits(omega_scalar, &omega);
    ibz_to_digits(omega_inv_scalar, &omega_inv);
    ibz_to_digits(beta_scalar, &beta);

    for(int i = 0; i < 4; i++) {
        ibz_to_digits(mask_xy_scalar[i], &mask_xy[i / 2][i % 2]);
    }
    ibz_sub(&TT, &mask_xy[0][0], &mask_xy[1][0]);
    ibz_mod(&TT, &TT, &TORSION_PLUS_CPOWER);
    ibz_to_digits(mask_xy_scalar[4], &TT);
    ibz_sub(&TT, &mask_xy[0][1], &mask_xy[1][1]);
    ibz_mod(&TT, &TT, &TORSION_PLUS_CPOWER);
    ibz_to_digits(mask_xy_scalar[5], &TT);
//--------------------------------------------------------------------------------------------------------------------------
// init paramas for parallel computation
    ec_basis_51t E0_two, E0_xy, E0_three, EA_two, EA_xy, EA_three;
    ec_curve_t E0_64;

    ec_curve_51t E0, EA;
    ec_curve_init(&E0_64);
    E0_64 = CURVE_E0;
    AC_to_A24(&E0_64.A24, &E0_64);
    mp_64to51(&E0.A.re, &E0_64.A.re); mp_64to51(&E0.A.im, &E0_64.A.im);
    mp_64to51(&E0.C.re, &E0_64.C.re); mp_64to51(&E0.C.im, &E0_64.C.im);
    ec64to51(&E0.A24, &E0_64.A24);
    E0.is_A24_computed_and_normalized = true;
    mp_64to51(&EA.A.re,&pk->EA.A.re); mp_64to51(&EA.A.im,&pk->EA.A.im);
    mp_64to51(&EA.C.re,&pk->EA.C.re); mp_64to51(&EA.C.im,&pk->EA.C.im);
    ec64to51(&EA.A24, &pk->EA.A24);
    EA.is_A24_computed_and_normalized = pk->EA.is_A24_computed_and_normalized;

    ec64to51(&E0_two.P, &BASIS_EVEN.P);
    ec64to51(&E0_two.Q, &BASIS_EVEN.Q);
    ec64to51(&E0_two.PmQ, &BASIS_EVEN.PmQ);
    ec64to51(&E0_xy.P, &BASIS_C.P);
    ec64to51(&E0_xy.Q, &BASIS_C.Q);
    ec64to51(&E0_xy.PmQ, &BASIS_C.PmQ);
    ec64to51(&EA_two.P, &pk->PQ2.P);
    ec64to51(&EA_two.Q, &pk->PQ2.Q);
    ec64to51(&EA_two.PmQ, &pk->PQ2.PmQ);
    ec64to51(&EA_xy.P, &pk->PQxy.P);
    ec64to51(&EA_xy.Q, &pk->PQxy.Q);
    ec64to51(&EA_xy.PmQ, &pk->PQxy.PmQ);

    ec64to51(&E0_three.P, &BASIS_THREE.P);
    ec64to51(&E0_three.Q, &BASIS_THREE.Q);
    ec64to51(&E0_three.PmQ, &BASIS_THREE.PmQ);
    ec64to51(&EA_three.P, &pk->PQ3.P);
    ec64to51(&EA_three.Q, &pk->PQ3.Q);
    ec64to51(&EA_three.PmQ, &pk->PQ3.PmQ);


//--------------------------------------------------------------------------------------------------------------------------
// parallel computation of encryption key
    ec_point_51t K1,K2;
    // compute K1=P0+beta*Q0 and K2=PA+beta*QA beta scalar uses the 3^POWER_OF_3 bit length
    ladder3pt_2x4x1x1w(&K1,&K2,&E0_three.P,&E0_three.Q,&E0_three.PmQ,&EA_three.P,&EA_three.Q,&EA_three.PmQ,&E0.A,&EA.A,beta_scalar,THREEpF_bitlen);

    // Compute the isogeny E0 -> EB
    ec_point_51t pts[6];
    pts[0] = E0_two.P;pts[1] = E0_two.Q;pts[2] = E0_two.PmQ;
    pts[3] = E0_xy.P;pts[4] = E0_xy.Q;pts[5] = E0_xy.PmQ;
    ec_point_51t pts1[6];
    pts1[0] = EA_two.P;pts1[1] = EA_two.Q;pts1[2] = EA_two.PmQ;
    pts1[3] = EA_xy.P;pts1[4] = EA_xy.Q;pts1[5] = EA_xy.PmQ;
    ec_point_51t EB_A24,EAB_A24;
    EB_A24=E0.A24;EAB_A24=EA.A24;
    vec_3isog_strategy(&K1,&EB_A24, pts, 6, POWER_OF_3);
    vec_3isog_strategy(&K2,&EAB_A24, pts1, 6, POWER_OF_3);
    // the following points actually on EB and EAB
    E0_two.P=pts[0];E0_two.Q=pts[1];E0_two.PmQ=pts[2];
    E0_xy.P=pts[3];E0_xy.Q=pts[4];E0_xy.PmQ=pts[5];
    EA_two.P=pts1[0];EA_two.Q=pts1[1];EA_two.PmQ=pts1[2];
    EA_xy.P=pts1[3];EA_xy.Q=pts1[4];EA_xy.PmQ=pts1[5];

    // MASK USING:XMUL PB=omega*Φ(P) QB=omega_inv*Φ(Q) PAB=omega*φ(PAB) QAB=omega_inv*φ(QAB)
    xMUL_4x2x1x1w(&pts[0], &pts[1], &pts1[0], &pts1[1],
        (const digit_t *const[]){omega_scalar, omega_inv_scalar, omega_scalar, omega_inv_scalar}, POWER_OF_2 - 2,
        (const fp2_vec_t *const[]){&EB_A24.X, &EB_A24.X, &EAB_A24.X, &EAB_A24.X},
        (const fp2_vec_t *const[]){&EB_A24.Z, &EB_A24.Z, &EAB_A24.Z, &EAB_A24.Z});
    // 取相反的差分点
    ec_point_51t PaQ1,PaQ2;
    vxadd_2x4x1x1w(&PaQ1,&PaQ2,&E0_two.P,&E0_two.Q,&E0_two.PmQ,&EA_two.P,&EA_two.Q,&EA_two.PmQ);
    // 5-torsion mask.
    ec_point_51t R[7],X[7],Y[7],XmY[7];
    X[0]=E0_two.P;Y[0]=E0_two.Q;XmY[0]=PaQ1;
    X[1]=pts[3];Y[1]=pts[4];XmY[1]=pts[5];
    X[2]=pts[3];Y[2]=pts[4];XmY[2]=pts[5];
    X[3]=pts[3];Y[3]=pts[4];XmY[3]=pts[5];
    X[4]=EA_two.P;Y[4]=EA_two.Q;XmY[4]=PaQ2;
    X[5]=pts1[3];Y[5]=pts1[4];XmY[5]=pts1[5];
    X[6]=pts1[3];Y[6]=pts1[4];XmY[6]=pts1[5];
    // k[0]=Omega_scalar l[0]=Omega_inv_scalar k[1]=mask_xy_scalar[0] l[1]=mask_xy_scalar[1] k[2]=mask_xy_scalar[2] l[2]=mask_xy_scalar[3] k[3]=mask_xy_scalar[4] l[3]=mask_xy_scalar[5]
    // k[4]=omega_scalar l[4]=omega_inv_scalar k[5]=mask_xy_scalar[0] l[5]=mask_xy_scalar[1] k[6]=mask_xy_scalar[2] l[6]=mask_xy_scalar[3]
    digit_t k[7][NWORDS_ORDER], l[7][NWORDS_ORDER];
    memcpy(k[0], omega_scalar, sizeof(k[0]));
    memcpy(l[0], omega_inv_scalar, sizeof(l[0]));
    memcpy(k[4], omega_scalar, sizeof(k[4]));
    memcpy(l[4], omega_inv_scalar, sizeof(l[4]));
    for (int i = 0; i < 3; i++) {
        memcpy(k[1 + i], mask_xy_scalar[2 * i], sizeof(k[1 + i]));
        memcpy(l[1 + i], mask_xy_scalar[2 * i + 1], sizeof(l[1 + i]));
    }
    for (int i = 0; i < 2; i++) {
        memcpy(k[5 + i], mask_xy_scalar[2 * i], sizeof(k[5 + i]));
        memcpy(l[5 + i], mask_xy_scalar[2 * i + 1], sizeof(l[5 + i]));
    }
    /* Seven outputs: long 2, then short 2+2+1; one shared input inversion. */
    {
        const int basis[4] = { 0, 1, 4, 5 };
        const int group[7] = { 0, 1, 1, 1, 2, 3, 3 };
        const int pair[3][2] = { { 0, 4 }, { 1, 2 }, { 3, 5 } };
        ec_point_t points[4][4];
        ec_point_51t affine[4][4];
        ec_curve_t curves[2] = { 0 };
        fp2_t inv[18];
        fp2_vec_t A[2];

        /* P, Q, P+Q, P-Q for each distinct basis, followed by the two C's. */
        for (int b = 0; b < 4; b++) {
            int i = basis[b];
            ec51to64(&points[b][0], &X[i]);
            ec51to64(&points[b][1], &Y[i]);
            ec51to64(&points[b][3], &XmY[i]);
            xADD(&points[b][2], &points[b][0], &points[b][1], &points[b][3]);
            for (int j = 0; j < 4; j++) {
                if (fp2_is_zero(&points[b][j].z)) return 0;
                inv[4 * b + j] = points[b][j].z;
            }
        }
        ec51to64(&curves[0].A24, &EB_A24);
        ec51to64(&curves[1].A24, &EAB_A24);
        for (int c = 0; c < 2; c++) {
            A24_to_AC(&curves[c], &curves[c].A24);
            if (fp2_is_zero(&curves[c].C)) return 0;
            inv[16 + c] = curves[c].C;
        }
        fp2_batched_inv(inv, 18);
        for (int b = 0; b < 4; b++) for (int j = 0; j < 4; j++) {
            fp2_mul(&points[b][j].x, &points[b][j].x, &inv[4 * b + j]);
            fp2_set_one(&points[b][j].z);
            ec64to51(&affine[b][j], &points[b][j]);
        }
        for (int c = 0; c < 2; c++) {
            fp2_mul(&curves[c].A, &curves[c].A, &inv[16 + c]);
            fp2_64to51(&A[c], &curves[c].A);
        }

        for (int batch = 0; batch < 3; batch++) {
            ec_point_51t P2[2], Q2[2], S2[2], D2[2], out[2];
            fp2_vec_t A2[2];
            digit_t k2[2][NWORDS_ORDER], l2[2][NWORDS_ORDER];
            unsigned bits = batch == 0 ? POWER_OF_2 - 2 : FIVEpF_bitlen;
            const unsigned lengths[2] = { bits, bits };
            for (int lane = 0; lane < 2; lane++) {
                int i = pair[batch][lane], b = group[i];
                P2[lane] = affine[b][0]; Q2[lane] = affine[b][1];
                S2[lane] = affine[b][2]; D2[lane] = affine[b][3];
                A2[lane] = A[i / 4];
                memcpy(k2[lane], k[i], sizeof(k2[lane]));
                memcpy(l2[lane], l[i], sizeof(l2[lane]));
            }
            if (!xDBLMUL_2x4x1x1w(out, P2, k2, Q2, l2, S2, D2, lengths, A2)) return 0;
            R[pair[batch][0]] = out[0]; R[pair[batch][1]] = out[1];
        }
        xdbmul_1x4x2x1w_package_t pack;
        if (!xDBLMUL_1x4x2x1w_package(&pack, &affine[3][0], k[6], &affine[3][1], l[6],
                &affine[3][2], &affine[3][3], FIVEpF_bitlen, &A[1]) ||
            !xDBLMUL_1x4x2x1w(&R[6], &pack)) return 0;
    }
//--------------------------------------------------------------------------------------------------------------------------
// 将点转回RADIX-64
    ec_basis_t EAB_xy;
    ec51to64(&ct->PQ2_B.P,&pts[0]); ec51to64(&ct->PQ2_B.Q,&pts[1]);
    ec51to64(&ct->PQ2_AB.P,&pts1[0]); ec51to64(&ct->PQ2_AB.Q,&pts1[1]);
    ec51to64(&ct->PQ2_B.PmQ,&R[0]);
    ec51to64(&ct->PQxy_B.P,&R[1]);
    ec51to64(&ct->PQxy_B.Q,&R[2]);
    ec51to64(&ct->PQxy_B.PmQ,&R[3]);
    ec51to64(&ct->PQ2_AB.PmQ,&R[4]);
    ec51to64(&EAB_xy.P,&R[5]);
    ec51to64(&EAB_xy.Q,&R[6]);

    ec51to64(&ct->EB.A24,&EB_A24);
    A24_to_AC(&ct->EB,&ct->EB.A24);
    ct->EB.is_A24_computed_and_normalized = false;
    ec51to64(&ct->EAB.A24,&EAB_A24);
    A24_to_AC(&ct->EAB,&ct->EAB.A24);
    ct->EAB.is_A24_computed_and_normalized = false;
    // TODO : ct <- SHA256(EAB_xy.P || EAB_xy.Q) xor m
    unsigned char hash_input[4 * NWORDS_FIELD * RADIX / 8] = {0};
    unsigned char hash_output[32] = {0};

    ec_normalize_point(&EAB_xy.P);
    ec_normalize_point(&EAB_xy.Q);

    memcpy(hash_input, &EAB_xy.P.x.re[0], NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + NWORDS_FIELD * RADIX / 8, &EAB_xy.P.x.im[0], NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + 2 * NWORDS_FIELD * RADIX / 8, &EAB_xy.Q.x.re[0], NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + 3 * NWORDS_FIELD * RADIX / 8, &EAB_xy.Q.x.im[0], NWORDS_FIELD * RADIX / 8);


    SHAKE256(hash_output, sizeof(hash_output), hash_input, sizeof(hash_input));

    // ct->ct = m xor hash_output
    memset(ct->ct, 0, sizeof(ct->ct));
    for (size_t i = 0; i < 32; i++) {
        if (i >= m_len) {
            ct->ct[i] = hash_output[i];
        } else {
            ct->ct[i] = m[i] ^ hash_output[i];
        }
    }

    ibz_mat_2x2_finalize(&mask_xy);
    ibz_finalize(&TT);
    ibz_finalize(&A);
    ibz_finalize(&beta);
    ibz_finalize(&omega);
    ibz_finalize(&omega_inv);
    return 1;
}

int decrypt(unsigned char *m, size_t *m_len, const poke_ct_t *ct, const poke_sk_t *sk) {
    unsigned char hash_input[4 * NWORDS_FIELD * RADIX / 8] = {0};
    unsigned char hash_output[32] = {0};
    digit_t T1_scalar[NWORDS_ORDER] = {0}, T2_scalar[NWORDS_ORDER] = {0};
    digit_t deg_scalar[NWORDS_ORDER] = {0};
    theta_couple_curve_t EBAB;
    ec_basis_t eval_points;
    ibz_t alpha_inv, beta_inv, deg;

    ibz_init(&alpha_inv);
    ibz_init(&beta_inv);
    ibz_init(&deg);

    ibz_copy_digits(&deg, sk->deg, NWORDS_ORDER);
    ibz_copy_digits(&alpha_inv, sk->alpha, NWORDS_ORDER);
    ibz_copy_digits(&beta_inv, sk->beta, NWORDS_ORDER);
    ibz_invmod(&alpha_inv, &alpha_inv, &TORSION_PLUS_2POWER);
    ibz_invmod(&beta_inv, &beta_inv, &TORSION_PLUS_2POWER);
    ibz_to_digits(deg_scalar, &deg);
    ibz_to_digits(T1_scalar, &alpha_inv);
    ibz_to_digits(T2_scalar, &beta_inv);
    EBAB.E1 = ct->EB;
    EBAB.E2 = ct->EAB;
    ec_basis_t RS;
    ec_curve_to_basis_5(&RS, &EBAB.E2);

    fp2_vec_t EBAB_A51[2], EBAB_C51[2], EBAB_A_aff[2];
    mp_64to51(&EBAB_A51[0].re, &EBAB.E1.A.re);
    mp_64to51(&EBAB_A51[0].im, &EBAB.E1.A.im);
    mp_64to51(&EBAB_C51[0].re, &EBAB.E1.C.re);
    mp_64to51(&EBAB_C51[0].im, &EBAB.E1.C.im);
    mp_64to51(&EBAB_A51[1].re, &EBAB.E2.A.re);
    mp_64to51(&EBAB_A51[1].im, &EBAB.E2.A.im);
    mp_64to51(&EBAB_C51[1].re, &EBAB.E2.C.re);
    mp_64to51(&EBAB_C51[1].im, &EBAB.E2.C.im);
    if (fp2_vec_is_zero(&EBAB_C51[0]) || fp2_vec_is_zero(&EBAB_C51[1])) {
        fprintf(stderr, "decrypt fail: zero curve denominator\n");
        return 0;
    }
    {
        fp2_t inv[2] = { EBAB.E1.C, EBAB.E2.C };
        fp2_t a[2];

        fp2_batched_inv(inv, 2);
        fp2_mul(&a[0], &EBAB.E1.A, &inv[0]);
        fp2_mul(&a[1], &EBAB.E2.A, &inv[1]);
        fp2_64to51(&EBAB_A_aff[0], &a[0]);
        fp2_64to51(&EBAB_A_aff[1], &a[1]);
    }

    ec_point_51t deg_mul[4];
    ec_point_51t PQ2_AB_P, PQ2_AB_Q, PQ2_AB_PmQ, PQ2_AB_PpQ;
    ec_point_51t mul_out[2], kernel51[4], t1m2_51[2];
    ec64to51(&deg_mul[0], &ct->PQ2_B.P);
    ec64to51(&deg_mul[1], &ct->PQ2_B.Q);
    ec64to51(&deg_mul[2], &ct->PQ2_B.PmQ);
    deg_mul[3] = deg_mul[2];
    {
        fp2_vec_t A24, C24;
        fp8_t a, one, two, four;
        /* Alternating real/imaginary lanes; affine A<2p and ONE<p. */
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = VSET(EBAB_A_aff[0].im[i], EBAB_A_aff[0].re[i],
                            EBAB_A_aff[0].im[i], EBAB_A_aff[0].re[i],
                            EBAB_A_aff[0].im[i], EBAB_A_aff[0].re[i],
                            EBAB_A_aff[0].im[i], EBAB_A_aff[0].re[i]);
            one.limb[i] = VSET(0, ONE_51[i], 0, ONE_51[i], 0, ONE_51[i], 0, ONE_51[i]);
        }
        /* A+2*ONE<4p and 4*ONE<4p: one contraction each gives carried <2p. */
        mp_add8x1w(&two, &one, &one);
        mp_add8x1w(&four, &two, &two);
        fp_condsub_8x1w(&four, &four, P51_X2);
        mp_add8x1w(&a, &a, &two);
        fp_condsub_8x1w(&a, &a, P51_X2);
        get_channel_8x1w(A24.re, &a, 0); get_channel_8x1w(A24.im, &a, 1);
        get_channel_8x1w(C24.re, &four, 0); get_channel_8x1w(C24.im, &four, 1);
        xMUL_4x2x1x1w(&deg_mul[0], &deg_mul[1], &deg_mul[2], &deg_mul[3],
            (const digit_t *const[]){deg_scalar, deg_scalar, deg_scalar, deg_scalar}, POWER_OF_2 - 4,
            (const fp2_vec_t *const[]){&A24, &A24, &A24, &A24},
            (const fp2_vec_t *const[]){&C24, &C24, &C24, &C24});
    }
    kernel51[0] = deg_mul[0];
    kernel51[2] = deg_mul[1];
    t1m2_51[0] = deg_mul[2];

    ec64to51(&PQ2_AB_P, &ct->PQ2_AB.P);
    ec64to51(&PQ2_AB_Q, &ct->PQ2_AB.Q);
    xMUL_2x4x1x1w(&mul_out[0],
                  &mul_out[1],
                  &PQ2_AB_P,
                  &PQ2_AB_Q,
                  T1_scalar,
                  T2_scalar,
                  POWER_OF_2,
                  &EBAB_A_aff[1],
                  &EBAB_A_aff[1]);
    kernel51[1] = mul_out[0];
    kernel51[3] = mul_out[1];
    xdbmul_1x4x2x1w_package_t PQ2_AB_pack;
    ec_point_t PQ2_AB_PpQ64;
    xADD(&PQ2_AB_PpQ64, &ct->PQ2_AB.P, &ct->PQ2_AB.Q, &ct->PQ2_AB.PmQ);
    ec64to51(&PQ2_AB_PmQ, &ct->PQ2_AB.PmQ);
    ec64to51(&PQ2_AB_PpQ, &PQ2_AB_PpQ64);
    {
        ec_point_51t *points[4] = {
            &PQ2_AB_P, &PQ2_AB_Q, &PQ2_AB_PpQ, &PQ2_AB_PmQ
        };

        if (!ec_affine_batch(points, 4)) {
            fprintf(stderr, "decrypt fail: normalize PQ2_AB\n");
            return 0;
        }
    }
    if (!xDBLMUL_1x4x2x1w_package(&PQ2_AB_pack,
                                  &PQ2_AB_P,
                                  T1_scalar,
                                  &PQ2_AB_Q,
                                  T2_scalar,
                                  &PQ2_AB_PpQ,
                                  &PQ2_AB_PmQ,
                                  POWER_OF_2,
                                  &EBAB_A_aff[1])) {
        fprintf(stderr, "decrypt fail: package PQ2_AB\n");
        return 0;
    }
    if (!xDBLMUL_1x4x2x1w(&mul_out[0], &PQ2_AB_pack)) {
        fprintf(stderr, "decrypt fail: xdbmul PQ2_AB\n");
        return 0;
    }
    t1m2_51[1] = mul_out[0];

    eval_points.P = ct->PQxy_B.P;
    eval_points.Q = ct->PQxy_B.Q;
    eval_points.PmQ = ct->PQxy_B.PmQ;

    theta_couple_point_t chain_eval_input[6];
    theta_chain_eval_point_51t eval51[6];
    ec_point_51t out_curve51[2], out_point1_51[6], out_point2_51[6];

    for (int point = 0; point < 6; point++) {
        ec_set_zero(&chain_eval_input[point].P1);
        ec_set_zero(&chain_eval_input[point].P2);
    }
    copy_point(&chain_eval_input[0].P1, &eval_points.P);
    copy_point(&chain_eval_input[1].P1, &eval_points.Q);
    copy_point(&chain_eval_input[2].P1, &eval_points.PmQ);
    copy_point(&chain_eval_input[3].P2, &RS.P);
    copy_point(&chain_eval_input[4].P2, &RS.Q);
    copy_point(&chain_eval_input[5].P2, &RS.PmQ);

    for (int point = 0; point < 6; point++) {
        ec64to51(&eval51[point].P1, &chain_eval_input[point].P1);
        ec64to51(&eval51[point].P2, &chain_eval_input[point].P2);
    }

    int theta_ok;
    POKE_COMPONENT_PROFILE_CALL(
        POKE_COMPONENT_STAGE_TWO_TWO_ISOGENY_CHAIN,
        theta_ok,
        thetachain(out_curve51,
                   out_point1_51,
                   out_point2_51,
                   0,
                   EBAB_A_aff,
                   EBAB_A51,
                   EBAB_C51,
                   kernel51,
                   t1m2_51,
                   eval51,
                   POWER_OF_2 - 2,
                   strategies[2]));
    if (!theta_ok) {
        fprintf(stderr, "decrypt fail: theta_chain\n");
        return 0;
    }

    ec_basis_51t imPQ_basis51, imRS_basis51;
    imPQ_basis51.P = out_point1_51[0];
    imPQ_basis51.Q = out_point1_51[1];
    imPQ_basis51.PmQ = out_point1_51[2];
    imRS_basis51.P = out_point1_51[3];
    imRS_basis51.Q = out_point1_51[4];
    imRS_basis51.PmQ = out_point1_51[5];

    digit_t x1[NWORDS_ORDER] = {0}, x2[NWORDS_ORDER] = {0};
    digit_t x3[NWORDS_ORDER] = {0}, x4[NWORDS_ORDER] = {0};
    digit_t x5[NWORDS_ORDER] = {0}, x6[NWORDS_ORDER] = {0};
    digit_t t[NWORDS_ORDER] = {0};
    const int nwords = (FIVEpF_bitlen + RADIX) / RADIX;

    ec_dlog_weil_5_pairing_parallel_51(x1, x2, x3, x4, &imRS_basis51, &imPQ_basis51, &out_curve51[0]);

    mp_add(x5, x1, FIVEpF, nwords);
    mp_sub(t, x5, x3, nwords);
    if (mp_compare(t, FIVEpF, nwords) != -1) {
        mp_sub(x5, t, FIVEpF, nwords);
    } else {
        memcpy(x5, t, NWORDS_ORDER * RADIX / 8);
    }

    mp_add(x6, x2, FIVEpF, nwords);
    mp_sub(t, x6, x4, nwords);
    if (mp_compare(t, FIVEpF, nwords) != -1) {
        mp_sub(x6, t, FIVEpF, nwords);
    } else {
        memcpy(x6, t, NWORDS_ORDER * RADIX / 8);
    }

    ec_point_51t eval51_dec[3];
    ec_point_51t db_dec_P_norm[2], db_dec_Q_norm[2];
    ec_point_51t db_dec_PpQ_norm[2], db_dec_PmQ_norm[2];
    fp2_vec_t db_dec_A_affine[2];
    digit_t db_dec_k[2][NWORDS_ORDER] = {{0}};
    digit_t db_dec_l[2][NWORDS_ORDER] = {{0}};
    const unsigned db_dec_kbits[2] = { FIVEpF_bitlen, FIVEpF_bitlen };
    xdbmul_1x4x2x1w_package_t db_dec_pack;

    {
        ec_point_t PpQ;
        ec_point_51t *points[4] = {
            &db_dec_P_norm[0], &db_dec_Q_norm[0], &db_dec_PpQ_norm[0], &db_dec_PmQ_norm[0]
        };

        xADD(&PpQ, &RS.P, &RS.Q, &RS.PmQ);
        ec64to51(&db_dec_P_norm[0], &RS.P);
        ec64to51(&db_dec_Q_norm[0], &RS.Q);
        ec64to51(&db_dec_PpQ_norm[0], &PpQ);
        ec64to51(&db_dec_PmQ_norm[0], &RS.PmQ);
        if (!ec_affine_batch(points, 4)) {
            fprintf(stderr, "decrypt fail: repeat dec inputs\n");
            return 0;
        }
        db_dec_P_norm[1] = db_dec_P_norm[0];  db_dec_Q_norm[1] = db_dec_Q_norm[0];
        db_dec_PpQ_norm[1] = db_dec_PpQ_norm[0];  db_dec_PmQ_norm[1] = db_dec_PmQ_norm[0];
        db_dec_A_affine[0] = EBAB_A_aff[1];  db_dec_A_affine[1] = EBAB_A_aff[1];
    }
    memcpy(db_dec_k[0], x1, sizeof(x1));
    memcpy(db_dec_l[0], x2, sizeof(x2));
    memcpy(db_dec_k[1], x3, sizeof(x3));
    memcpy(db_dec_l[1], x4, sizeof(x4));
    if (!xDBLMUL_2x4x1x1w(eval51_dec,
                           db_dec_P_norm,
                           db_dec_k,
                           db_dec_Q_norm,
                           db_dec_l,
                           db_dec_PpQ_norm,
                           db_dec_PmQ_norm,
                           db_dec_kbits,
                           db_dec_A_affine)) {
        fprintf(stderr, "decrypt fail: dec 2x4 xdbmul\n");
        return 0;
    }
    if (!xDBLMUL_1x4x2x1w_package(&db_dec_pack, &db_dec_P_norm[0], x5,
                                  &db_dec_Q_norm[0], x6,
                                  &db_dec_PpQ_norm[0],
                                  &db_dec_PmQ_norm[0], FIVEpF_bitlen,
                                  &db_dec_A_affine[0])) {
        fprintf(stderr, "decrypt fail: dec package\n");
        return 0;
    }
    if (!xDBLMUL_1x4x2x1w(&eval51_dec[2], &db_dec_pack)) {
        fprintf(stderr, "decrypt fail: dec 1x4 xdbmul\n");
        return 0;
    }

    ec_point_51t delta_out[2];
    xMUL_2x4x1x1w(&delta_out[0],
                  &delta_out[1],
                  &eval51_dec[0],
                  &eval51_dec[1],
                  sk->delta,
                  sk->delta,
                  FIVEpF_bitlen,
                  &EBAB_A_aff[1],
                  &EBAB_A_aff[1]);
    eval51_dec[0] = delta_out[0];
    eval51_dec[1] = delta_out[1];
    ec51to64(&eval_points.P, &eval51_dec[0]);
    ec51to64(&eval_points.Q, &eval51_dec[1]);

    ec_normalize_point(&eval_points.P);
    ec_normalize_point(&eval_points.Q);

    memcpy(hash_input, &eval_points.P.x.re[0], NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + NWORDS_FIELD * RADIX / 8, &eval_points.P.x.im[0], NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + 2 * NWORDS_FIELD * RADIX / 8, &eval_points.Q.x.re[0], NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + 3 * NWORDS_FIELD * RADIX / 8, &eval_points.Q.x.im[0], NWORDS_FIELD * RADIX / 8);

    SHAKE256(hash_output, sizeof(hash_output), hash_input, sizeof(hash_input));

    // m = ct->ct xor hash_output
    memset(m, 0, sizeof(hash_output));
    for (size_t i = 0; i < sizeof(hash_output); i++) {
        m[i] = ct->ct[i] ^ hash_output[i];
    }
    *m_len = sizeof(hash_output);

    ibz_finalize(&alpha_inv);
    ibz_finalize(&beta_inv);
    ibz_finalize(&deg);
    return 1;
}

int check_ct(const poke_ct_t *ct, const poke_pk_t *pk, const unsigned char *seed, const size_t seed_len) {
    ibz_mat_2x2_t mask_xy;
    ec_isog_odd_t isogB;
    ibz_t beta, omega, omega_inv, A, TT;
    ec_curve_t EB;
    ec_basis_t eval_basis[2], PQ2_B, PQxy_B;
    bool validation_check;
    shake256ctx state;

    digit_t beta_scalar[NWORDS_ORDER] = {0}, one_scalar[NWORDS_ORDER] = {1};
    digit_t omega_scalar[NWORDS_ORDER] = {0}, omega_inv_scalar[NWORDS_ORDER] = {0};
    digit_t mask_xy_scalar[6][NWORDS_ORDER] = {0};

    ibz_init(&beta);
    ibz_init(&omega);
    ibz_init(&omega_inv);
    ibz_init(&A); ibz_init(&TT);
    ibz_mat_2x2_init(&mask_xy);

    ibz_div_2exp(&A, &TORSION_PLUS_2POWER, 2);
    if (seed != NULL) {
        shake256_absorb(&state, seed, seed_len);
        ibz_random_unit(&beta, &TORSION_PLUS_3POWER, &state);
        ibz_random_unit(&omega, &A, &state);
        ibz_random_matrix(mask_xy, &TORSION_PLUS_CPOWER, &state);
        shake256_ctx_release(&state);
    }
    else {
        // Error: seed is required for checking
        return 0;
    }
    ibz_invmod(&omega_inv, &omega, &A);
    ibz_to_digits(omega_scalar, &omega);
    ibz_to_digits(omega_inv_scalar, &omega_inv);
    ibz_to_digits(beta_scalar, &beta);

    for(int i = 0; i < 4; i++) {
        ibz_to_digits(mask_xy_scalar[i], &mask_xy[i / 2][i % 2]);
    }
    ibz_sub(&TT, &mask_xy[0][0], &mask_xy[1][0]);
    ibz_mod(&TT, &TT, &TORSION_PLUS_CPOWER);
    ibz_to_digits(mask_xy_scalar[4], &TT);
    ibz_sub(&TT, &mask_xy[0][1], &mask_xy[1][1]);
    ibz_mod(&TT, &TT, &TORSION_PLUS_CPOWER);
    ibz_to_digits(mask_xy_scalar[5], &TT);

    // Compute the isogeny E0 -> EB
    isogB.curve = CURVE_E0;
    isogB.degree[0] = POWER_OF_3;
    for(int i = 1; i < P_LEN + M_LEN; i++) {
        isogB.degree[i] = 0;
    }
    ec_set_zero(&isogB.ker_minus);
    // kernel = P + beta * Q
    xDBLMUL_bounded(&isogB.ker_plus, &BASIS_THREE.P, one_scalar, &BASIS_THREE.Q, beta_scalar, &BASIS_THREE.PmQ, &isogB.curve, TORSION_3POWER_BYTES * 8);

    copy_point(&eval_basis[0].P, &BASIS_EVEN.P);
    copy_point(&eval_basis[0].Q, &BASIS_EVEN.Q);
    copy_point(&eval_basis[0].PmQ, &BASIS_EVEN.PmQ);
    copy_point(&eval_basis[1].P, &BASIS_C.P);
    copy_point(&eval_basis[1].Q, &BASIS_C.Q);
    copy_point(&eval_basis[1].PmQ, &BASIS_C.PmQ);

    ec_eval_three(&EB, &isogB, (ec_point_t*)eval_basis, 6);
    xMUL(&PQ2_B.P, &eval_basis[0].P, omega_scalar, &EB);
    xMUL(&PQ2_B.Q, &eval_basis[0].Q, omega_inv_scalar, &EB);
    xADD(&eval_basis[0].PmQ, &eval_basis[0].P, &eval_basis[0].Q, &eval_basis[0].PmQ);
    ec_biscalar_mul_bounded(&PQ2_B.PmQ, &EB, omega_scalar, omega_inv_scalar, &eval_basis[0], TORSION_2POWER_BYTES * 8);

    ec_biscalar_mul_bounded(&PQxy_B.P, &EB, mask_xy_scalar[0], mask_xy_scalar[1], &eval_basis[1], TORSION_2POWER_BYTES * 8);
    ec_biscalar_mul_bounded(&PQxy_B.Q, &EB, mask_xy_scalar[2], mask_xy_scalar[3], &eval_basis[1], TORSION_2POWER_BYTES * 8);
    ec_biscalar_mul_bounded(&PQxy_B.PmQ, &EB, mask_xy_scalar[4], mask_xy_scalar[5], &eval_basis[1], TORSION_2POWER_BYTES * 8);

    validation_check = ec_is_equal(&ct->PQ2_B.P, &PQ2_B.P) & ec_is_equal(&ct->PQ2_B.Q, &PQ2_B.Q) & ec_is_equal(&ct->PQ2_B.PmQ, &PQ2_B.PmQ)
                        & ec_is_equal(&ct->PQxy_B.P, &PQxy_B.P) & ec_is_equal(&ct->PQxy_B.Q, &PQxy_B.Q) & ec_is_equal(&ct->PQxy_B.PmQ, &PQxy_B.PmQ);
    fp2_t j1, j2;
    ec_j_inv(&j1, &EB);
    ec_j_inv(&j2, &ct->EB);

    ibz_mat_2x2_finalize(&mask_xy);
    ibz_finalize(&A);
    ibz_finalize(&TT);
    ibz_finalize(&beta);
    ibz_finalize(&omega);
    ibz_finalize(&omega_inv);
    return (fp2_is_equal(&j1, &j2) != 0) & validation_check;
}


////
//// Key Encapsulation Mechanism using Fujisaki-Okamoto transform
////

const unsigned char G_hash_str[9] = "encrypt_";
const size_t G_hash_str_len = 8;

int ct_encode(unsigned char *encoded_ct, poke_ct_t *ct) {
    ec_basis_t added_basis;
    jac_point_t P2, Q2, Px, Qx;
    jac_point_t R, S, RmS;
    // total_len += NWORDS_FIELD * 2; // EB
    // total_len += NWORDS_ORDER * 6; // PQ2_B + PQxy_B -> 4/3 * lambda
    // total_len += NWORDS_FIELD * 2; // EAB
    // total_len += NWORDS_ORDER * 6; // PQ2_AB -> lambda
    lift_basis(&P2, &Q2, &ct->PQ2_B, &ct->EB);
    lift_basis(&Px, &Qx, &ct->PQxy_B, &ct->EB);
    ADD(&R, &P2, &Px, &ct->EB);
    ADD(&S, &Q2, &Qx, &ct->EB);
    jac_neg(&RmS, &S);
    ADD(&RmS, &R, &RmS, &ct->EB);
    jac_to_xz(&added_basis.P, &R);
    jac_to_xz(&added_basis.Q, &S);
    jac_to_xz(&added_basis.PmQ, &RmS);

    fp2_encode(encoded_ct, &ct->EB.A);
    fp2_encode(encoded_ct + NWORDS_FIELD * RADIX * 2 / 8, &added_basis.P.x);
    fp2_encode(encoded_ct + NWORDS_FIELD * RADIX * 4 / 8, &added_basis.Q.x);
    fp2_encode(encoded_ct + NWORDS_FIELD * RADIX * 6 / 8, &added_basis.PmQ.x);
    fp2_encode(encoded_ct + NWORDS_FIELD * RADIX * 8 / 8, &ct->EAB.A);
    fp2_encode(encoded_ct + NWORDS_FIELD * RADIX * 10 / 8, &ct->PQ2_AB.P.x);
    fp2_encode(encoded_ct + NWORDS_FIELD * RADIX * 12 / 8, &ct->PQ2_AB.Q.x);
    fp2_encode(encoded_ct + NWORDS_FIELD * RADIX * 14 / 8, &ct->PQ2_AB.PmQ.x);

    return 1;
}

int encaps(unsigned char *key, poke_ct_t *ct, const poke_pk_t *pk) {
    unsigned char m[32];
    unsigned char tt[32 + G_hash_str_len];
    unsigned char gm[32];
    unsigned char encoded_ct[32 + NWORDS_FIELD * 16 * RADIX / 8];

    randombytes(m, 32);
    memcpy(tt, G_hash_str, G_hash_str_len);
    memcpy(tt, m, 32);
    SHAKE256(gm, 32, tt, 32);
    encrypt(ct, pk, m, 32, gm, 32);        // ct <- Enc(pk, m; G(m))
    memcpy(encoded_ct, m, 32);
    ct_encode(encoded_ct + 32, ct);
    SHAKE256(key, 32, encoded_ct, 32 + NWORDS_FIELD * 16 * RADIX / 8);    // K <- H(m, ct)
    return 1;
}

int decaps(unsigned char *key, poke_ct_t *ct, const poke_pk_t *pk, const poke_sk_t *sk, unsigned char *dummy_m) {
    unsigned char m[32];
    unsigned char tt[32 + G_hash_str_len];
    unsigned char gm[32];
    unsigned char test_ct_bytes[NWORDS_FIELD * 16 * RADIX / 8];
    unsigned char ct_bytes[32 + NWORDS_FIELD * 16 * RADIX / 8];
    size_t m_len;
    poke_ct_t test_ct;

    ct_encode(ct_bytes + 32, ct);
    if(!decrypt(m, &m_len, ct, sk)) {
        memcpy(ct_bytes, m, 32);
    } else {
        memcpy(tt, G_hash_str, G_hash_str_len);
        memcpy(tt, m, 32);
        SHAKE256(gm, 32, tt, 32);
        if (check_ct(ct, pk, gm, 32) != 1) {
            memcpy(ct_bytes, dummy_m, 32);  // K <- H(s || ct)
        } else {
            memcpy(ct_bytes, m, 32);        // K <- H(m || ct)
        }
    }
    SHAKE256(key, 32, ct_bytes, 32 + NWORDS_FIELD * 16 * RADIX / 8);

    return 1;
}
