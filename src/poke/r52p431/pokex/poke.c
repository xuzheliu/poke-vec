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
#include <assert.h>
#include <stdio.h>
#include <string.h>
#include "curve.h"
#include "fp431_vec.h"
#include "fp2_52.h"

#ifndef POKE_PRE_XMUL_C24_TRACE
#define POKE_PRE_XMUL_C24_TRACE 0
#endif

static void
poke_eval_three_vec(ec_curve_t *image,
                    const ec_isog_odd_t *phi,
                    ec_point_t *points,
                    unsigned short length)
{
    ec_point_t A24_64;
    ec_point_52t R_52, A24_52, pts_52[6];

    assert(length <= 6);

    AC_to_A24(&A24_64, &phi->curve);
    ec64to52(&R_52, &phi->ker_plus);
    ec64to52(&A24_52, &A24_64);

    for (unsigned short i = 0; i < length; i++) {
        ec64to52(&pts_52[i], &points[i]);
    }

    vec_3isog_strategy(&R_52, &A24_52, pts_52, length, (uint8_t)phi->degree[0]);

    for (unsigned short i = 0; i < length; i++) {
        ec52to64(&points[i], &pts_52[i]);
    }
    ec52to64(&A24_64, &A24_52);
    A24_to_AC(image, &A24_64);
    image->is_A24_computed_and_normalized = false;
}

static int
theta_chain_run52(ec_point_52t out_curve[2],
                  ec_point_52t out_point1[6],
                  ec_point_52t out_point2[6],
                  fp2_52t A_aff_out[2],
                  const fp2_52t A_aff_in[2],
                  const fp2_52t A[2],
                  const fp2_52t C[2],
                  const ec_point_52t kernel[4],
                  const ec_point_52t t1m2[2],
                  const theta_chain_eval_point_52t eval52[6],
                  int e,
                  const int *strategy)
{
    fp2_52t inv[8], A_aff[2], xP52[4], yP52[4], a24[4], c24[4];
    fp2_52t kernel_X52[4], kernel_Z52[4], A_lift52[4], t52, c2;
    fp2_52t x_seed52[2], inv_2yP52[2], xQ52[2], xPmQ52[2], recovered_yQ52[2];
    fp8_52 kernel_X8, kernel_Z8, A248, C248, A_lift8, xP8, yP8, product_curve52;
    fp8_52 x_seed2, inv_2yP2, xQ2, xPmQ2, A2, recovered_yQ2;
    vfp2_t chain_out[HD_OPT_CHAIN_FIXED_SLOTS];
    int inv_offset = 0;

    // Keygen folds C[0/1] into the same batch inversion as the kernel Z values.
    // Decrypt already needs affine A for xMUL, so it supplies A_aff_in and only
    // batches the four kernel Zs plus the two T1m2 Zs here.
    if (A_aff_in == 0) {
        if (fp2_52_is_zero(&C[0]) || fp2_52_is_zero(&C[1])) {
            return 0;
        }
        inv[0] = C[0];
        inv[1] = C[1];
        inv_offset = 2;
    } else {
        A_aff[0] = A_aff_in[0];
        A_aff[1] = A_aff_in[1];
    }
    inv[inv_offset + 0] = kernel[0].Z;
    inv[inv_offset + 1] = kernel[1].Z;
    inv[inv_offset + 2] = kernel[2].Z;
    inv[inv_offset + 3] = kernel[3].Z;
    inv[inv_offset + 4] = t1m2[0].Z;
    inv[inv_offset + 5] = t1m2[1].Z;
    const int inv_len = inv_offset + 6;
    for (int i = 0; i < inv_len; i++) {
        if (fp2_52_is_zero(&inv[i])) {
            return 0;
        }
    }
    fp2_52_batched_inv(inv, inv_len);

    if (A_aff_in == 0) {
        fp2_52_mul(&A_aff[0], &A[0], &inv[0]);
        fp2_52_mul(&A_aff[1], &A[1], &inv[1]);
        fp2_52_normalize(&A_aff[0]);
        fp2_52_normalize(&A_aff[1]);
    }
    if (A_aff_out != 0) {
        A_aff_out[0] = A_aff[0];
        A_aff_out[1] = A_aff[1];
    }

    // Normalize the x-only kernel points. Lanes 0/1 seed y with sqrt; lanes
    // 2/3 recover y from the corresponding x(P-Q) relation in t1m2.
    for (int lane = 0; lane < 4; lane++) {
        fp2_52_mul(&xP52[lane], &kernel[lane].X, &inv[inv_offset + lane]);
        fp2_52_normalize(&xP52[lane]);
    }
    fp2_52_mul(&xPmQ52[0], &t1m2[0].X, &inv[inv_offset + 4]);
    fp2_52_mul(&xPmQ52[1], &t1m2[1].X, &inv[inv_offset + 5]);
    fp2_52_normalize(&xPmQ52[0]);
    fp2_52_normalize(&xPmQ52[1]);

    for (int lane = 0; lane < 2; lane++) {
        fp2_52_sqr(&t52, &xP52[lane]);
        fp2_52_mul(&yP52[lane], &t52, &A_aff[lane]);
        fp2_52_add(&yP52[lane], &yP52[lane], &xP52[lane]);
        fp2_52_mul(&t52, &t52, &xP52[lane]);
        fp2_52_add(&yP52[lane], &yP52[lane], &t52);
        fp2_52_sqrt(&yP52[lane]);
        fp2_52_normalize(&yP52[lane]);
        fp2_52_add(&inv_2yP52[lane], &yP52[lane], &yP52[lane]);
        if (fp2_52_is_zero(&inv_2yP52[lane])) {
            return 0;
        }
    }
    fp2_52_batched_inv(inv_2yP52, 2);
    for (int lane = 0; lane < 2; lane++) {
        fp2_52_normalize(&inv_2yP52[lane]);
        x_seed52[lane] = xP52[lane];
        xQ52[lane] = xP52[2 + lane];
    }
    {
        // Pack the low/high fp2 pair for the next 2x4x1w kernel:
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP52_LIMBS; i++) {
            (&x_seed2)->limb[i] = VSET(0, (&x_seed52[1])->im[i], 0, (&x_seed52[1])->re[i],
                                      0, (&x_seed52[0])->im[i], 0, (&x_seed52[0])->re[i]);
        }
    }
    {
        // Pack the low/high fp2 pair for the next 2x4x1w kernel:
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP52_LIMBS; i++) {
            (&inv_2yP2)->limb[i] = VSET(0, (&inv_2yP52[1])->im[i], 0, (&inv_2yP52[1])->re[i],
                                      0, (&inv_2yP52[0])->im[i], 0, (&inv_2yP52[0])->re[i]);
        }
    }
    {
        // Pack the low/high fp2 pair for the next 2x4x1w kernel:
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP52_LIMBS; i++) {
            (&xQ2)->limb[i] = VSET(0, (&xQ52[1])->im[i], 0, (&xQ52[1])->re[i],
                                      0, (&xQ52[0])->im[i], 0, (&xQ52[0])->re[i]);
        }
    }
    {
        // Pack the low/high fp2 pair for the next 2x4x1w kernel:
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP52_LIMBS; i++) {
            (&xPmQ2)->limb[i] = VSET(0, (&xPmQ52[1])->im[i], 0, (&xPmQ52[1])->re[i],
                                      0, (&xPmQ52[0])->im[i], 0, (&xPmQ52[0])->re[i]);
        }
    }
    {
        // Pack the low/high fp2 pair for the next 2x4x1w kernel:
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP52_LIMBS; i++) {
            (&A2)->limb[i] = VSET(0, (&A_aff[1])->im[i], 0, (&A_aff[1])->re[i],
                                      0, (&A_aff[0])->im[i], 0, (&A_aff[0])->re[i]);
        }
    }
    recover_y_from_p_and_pmQ_2x4x1w(&recovered_yQ2, &x_seed2, &inv_2yP2, &xQ2, &xPmQ2, &A2);
    {
        // Extract the low/high fp2 pair from 2x4x1w lanes 0/2 and 4/6.
        get_channel_8x1w((&recovered_yQ52[0])->re, (&recovered_yQ2), 0);
        get_channel_8x1w((&recovered_yQ52[0])->im, (&recovered_yQ2), 2);
        get_channel_8x1w((&recovered_yQ52[1])->re, (&recovered_yQ2), 4);
        get_channel_8x1w((&recovered_yQ52[1])->im, (&recovered_yQ2), 6);
    }
    yP52[2] = recovered_yQ52[0];
    yP52[3] = recovered_yQ52[1];

    for (int lane = 0; lane < 4; lane++) {
        kernel_X52[lane] = kernel[lane].X;
        kernel_Z52[lane] = kernel[lane].Z;
        A_lift52[lane] = A_aff[lane & 1];
    }
    {
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP52_LIMBS; i++) {
            (&kernel_X8)->limb[i] = VSET((&kernel_X52[0])->im[i], (&kernel_X52[0])->re[i],
                                      (&kernel_X52[1])->im[i], (&kernel_X52[1])->re[i],
                                      (&kernel_X52[2])->im[i], (&kernel_X52[2])->re[i],
                                      (&kernel_X52[3])->im[i], (&kernel_X52[3])->re[i]);
        }
    }
    {
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP52_LIMBS; i++) {
            (&kernel_Z8)->limb[i] = VSET((&kernel_Z52[0])->im[i], (&kernel_Z52[0])->re[i],
                                      (&kernel_Z52[1])->im[i], (&kernel_Z52[1])->re[i],
                                      (&kernel_Z52[2])->im[i], (&kernel_Z52[2])->re[i],
                                      (&kernel_Z52[3])->im[i], (&kernel_Z52[3])->re[i]);
        }
    }
    {
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP52_LIMBS; i++) {
            (&A_lift8)->limb[i] = VSET((&A_lift52[0])->im[i], (&A_lift52[0])->re[i],
                                      (&A_lift52[1])->im[i], (&A_lift52[1])->re[i],
                                      (&A_lift52[2])->im[i], (&A_lift52[2])->re[i],
                                      (&A_lift52[3])->im[i], (&A_lift52[3])->re[i]);
        }
    }
    {
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP52_LIMBS; i++) {
            (&xP8)->limb[i] = VSET((&xP52[0])->im[i], (&xP52[0])->re[i],
                                      (&xP52[1])->im[i], (&xP52[1])->re[i],
                                      (&xP52[2])->im[i], (&xP52[2])->re[i],
                                      (&xP52[3])->im[i], (&xP52[3])->re[i]);
        }
    }
    {
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP52_LIMBS; i++) {
            (&yP8)->limb[i] = VSET((&yP52[0])->im[i], (&yP52[0])->re[i],
                                      (&yP52[1])->im[i], (&yP52[1])->re[i],
                                      (&yP52[2])->im[i], (&yP52[2])->re[i],
                                      (&yP52[3])->im[i], (&yP52[3])->re[i]);
        }
    }

    // A24=A+2C and C24=4C are packed as E1|E2|E1|E2 for 4x2x1w kernels.
    fp2_52_add(&c2, &C[0], &C[0]);
    fp2_52_add(&a24[0], &A[0], &c2);
    fp2_52_add(&c24[0], &c2, &c2);
    fp2_52_normalize(&a24[0]);
    fp2_52_normalize(&c24[0]);
    a24[2] = a24[0];
    c24[2] = c24[0];

    fp2_52_add(&c2, &C[1], &C[1]);
    fp2_52_add(&a24[1], &A[1], &c2);
    fp2_52_add(&c24[1], &c2, &c2);
    fp2_52_normalize(&a24[1]);
    fp2_52_normalize(&c24[1]);
    a24[3] = a24[1];
    c24[3] = c24[1];
    {
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP52_LIMBS; i++) {
            (&A248)->limb[i] = VSET((&a24[0])->im[i], (&a24[0])->re[i],
                                      (&a24[1])->im[i], (&a24[1])->re[i],
                                      (&a24[2])->im[i], (&a24[2])->re[i],
                                      (&a24[3])->im[i], (&a24[3])->re[i]);
        }
    }
    {
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP52_LIMBS; i++) {
            (&C248)->limb[i] = VSET((&c24[0])->im[i], (&c24[0])->re[i],
                                      (&c24[1])->im[i], (&c24[1])->re[i],
                                      (&c24[2])->im[i], (&c24[2])->re[i],
                                      (&c24[3])->im[i], (&c24[3])->re[i]);
        }
    }

    if (!theta_chain_compute1x(chain_out,
                               &product_curve52,
                               &kernel_X8,
                               &kernel_Z8,
                               &A248,
                               &C248,
                               &A_lift8,
                               &xP8,
                               &yP8,
                               eval52,
                               e,
                               strategy)) {
        return 0;
    }

    const int point_ch[2][4] = { { 7, 6, 5, 4 }, { 3, 2, 1, 0 } };

    // product_curve channels 7..0 = A.im, A.re, C.im, C.re, A2.im, A2.re, C2.im, C2.re.
    get_channel_8x1w(out_curve[0].X.re, &product_curve52, 6);
    get_channel_8x1w(out_curve[0].X.im, &product_curve52, 7);
    get_channel_8x1w(out_curve[0].Z.re, &product_curve52, 4);
    get_channel_8x1w(out_curve[0].Z.im, &product_curve52, 5);
    get_channel_8x1w(out_curve[1].X.re, &product_curve52, 2);
    get_channel_8x1w(out_curve[1].X.im, &product_curve52, 3);
    get_channel_8x1w(out_curve[1].Z.re, &product_curve52, 0);
    get_channel_8x1w(out_curve[1].Z.im, &product_curve52, 1);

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

static void
normalize_point52(ec_point_52t *P, const fp2_52t *inv_z)
{
    fp2_52_mul(&P->X, &P->X, inv_z);
    fp2_52_set_one(&P->Z);
    fp2_52_normalize(&P->X);
}

static int
normalize_basis_inputs(ec_point_52t *P_norm,
                       ec_point_52t *Q_norm,
                       ec_point_52t *PpQ_norm,
                       ec_point_52t *PmQ_norm)
{
    ec_point_52t *points[4] = { P_norm, Q_norm, PpQ_norm, PmQ_norm };
    ec_point_52t *need_inv[4];
    fp2_52t inv[4];
    fp2_52t one;
    int inv_len = 0;

    fp2_52_set_one(&one);
    for (int i = 0; i < 4; i++) {
        if (fp2_52_is_zero(&points[i]->Z) == 0xffffffffu) {
            return 0;
        }
        if (fp2_52_is_equal(&points[i]->Z, &one) != 0xffffffffu) {
            inv[inv_len] = points[i]->Z;
            need_inv[inv_len] = points[i];
            inv_len++;
        }
    }

    if (inv_len == 0) {
        return 1;
    }

    fp2_52_batched_inv(inv, inv_len);
    for (int i = 0; i < inv_len; i++) {
        normalize_point52(need_inv[i], &inv[i]);
    }
    return 1;
}

static int
basis_xdbmul_inputs(ec_point_52t *P_norm,
                    ec_point_52t *Q_norm,
                    ec_point_52t *PpQ_norm,
                    ec_point_52t *PmQ_norm,
                    const ec_basis_t *basis)
{
    ec_point_t PpQ;

    xADD(&PpQ, &basis->P, &basis->Q, &basis->PmQ);
    ec64to52(P_norm, &basis->P);
    ec64to52(Q_norm, &basis->Q);
    ec64to52(PpQ_norm, &PpQ);
    ec64to52(PmQ_norm, &basis->PmQ);
    return normalize_basis_inputs(P_norm, Q_norm, PpQ_norm, PmQ_norm);
}

static int
repeat_xdbmul_inputs(ec_point_52t P_norm[2],
                     ec_point_52t Q_norm[2],
                     ec_point_52t PpQ_norm[2],
                     ec_point_52t PmQ_norm[2],
                     fp2_52t A_affine[2],
                     const ec_basis_t *basis,
                     const fp2_52t *curve_A_affine)
{
    if (!basis_xdbmul_inputs(&P_norm[0], &Q_norm[0],
                             &PpQ_norm[0], &PmQ_norm[0], basis)) {
        return 0;
    }

    P_norm[1] = P_norm[0];
    Q_norm[1] = Q_norm[0];
    PpQ_norm[1] = PpQ_norm[0];
    PmQ_norm[1] = PmQ_norm[0];
    A_affine[0] = *curve_A_affine;
    A_affine[1] = *curve_A_affine;
    return 1;
}

static int
normalize_pair_inputs(ec_point_52t P_norm[2],
                      ec_point_52t Q_norm[2],
                      ec_point_52t PpQ_norm[2],
                      ec_point_52t PmQ_norm[2])
{
    ec_point_52t *points[8] = {
        &P_norm[0], &Q_norm[0], &PpQ_norm[0], &PmQ_norm[0],
        &P_norm[1], &Q_norm[1], &PpQ_norm[1], &PmQ_norm[1]
    };
    ec_point_52t *need_inv[8];
    fp2_52t inv[8];
    fp2_52t one;
    int inv_len = 0;

    fp2_52_set_one(&one);
    for (int i = 0; i < 8; i++) {
        if (fp2_52_is_zero(&points[i]->Z) == 0xffffffffu) {
            return 0;
        }
        if (fp2_52_is_equal(&points[i]->Z, &one) != 0xffffffffu) {
            inv[inv_len] = points[i]->Z;
            need_inv[inv_len] = points[i];
            inv_len++;
        }
    }

    if (inv_len == 0) {
        return 1;
    }

    fp2_52_batched_inv(inv, inv_len);
    for (int i = 0; i < inv_len; i++) {
        normalize_point52(need_inv[i], &inv[i]);
    }
    return 1;
}

static void
basis_pair_inputs(ec_point_52t P_norm[2],
                  ec_point_52t Q_norm[2],
                  ec_point_52t PpQ_norm[2],
                  ec_point_52t PmQ_norm[2],
                  fp2_52t A_affine[2],
                  const ec_basis_t *three_basis,
                  const ec_basis_t *even_basis,
                  const ec_curve_t *curve)
{
    const ec_basis_t *basis[2] = { three_basis, even_basis };

    for (int lane = 0; lane < 2; lane++) {
        ec_point_t PpQ;

        xADD(&PpQ, &basis[lane]->P, &basis[lane]->Q, &basis[lane]->PmQ);
        ec64to52(&P_norm[lane], &basis[lane]->P);
        ec64to52(&Q_norm[lane], &basis[lane]->Q);
        ec64to52(&PpQ_norm[lane], &PpQ);
        ec64to52(&PmQ_norm[lane], &basis[lane]->PmQ);
        mp_64to52(&A_affine[lane].re, &curve->A.re);
        mp_64to52(&A_affine[lane].im, &curve->A.im);
        fp2_52_normalize(&A_affine[lane]);
    }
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
    ec_point_52t P_norm[2], Q_norm[2], PpQ_norm[2], PmQ_norm[2];
    ec_point_52t out[2];
    fp2_52t A_affine[2];
    const unsigned kbits[2] = { THREEpF_bitlen, THREEpF_bitlen };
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

    basis_pair_inputs(P_norm, Q_norm, PpQ_norm, PmQ_norm, A_affine,
                      &in_three, &in_even, curve);
    if (!normalize_pair_inputs(P_norm, Q_norm, PpQ_norm, PmQ_norm)) {
        ok = 0;
        goto cleanup;
    }

    for (int i = 0; i < 3; i++) {
        digit_t k[2][NWORDS_ORDER] = {{ 0 }};
        digit_t l[2][NWORDS_ORDER] = {{ 0 }};

        memcpy(k[0], three_k[i], sizeof(k[0]));
        memcpy(l[0], three_l[i], sizeof(l[0]));
        memcpy(k[1], even_k[i], sizeof(k[1]));
        memcpy(l[1], even_l[i], sizeof(l[1]));

        if (!xDBLMUL_2x4x1x1w(out, P_norm, k, Q_norm, l, PpQ_norm, PmQ_norm,
                              kbits, A_affine)) {
            ok = 0;
            goto cleanup;
        }
        ec52to64(three_out[i], &out[0]);
        ec52to64(even_out[i], &out[1]);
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
        return 0;
    }
    quat_alg_elem_finalize(&tau);

    ec_point_52t isog_kernel_52;

    ibz_t three_m1_order, remainder;
    ibz_init(&three_m1_order);
    ibz_init(&remainder);
    ibz_div(&three_m1_order, &remainder, &TORSION_PLUS_3POWER, &ibz_const_three);
    ec_point_52t test_input[2], test_output[2];
    fp2_52t E0_affine_A;
    digit_t three_m1_scalar[NWORDS_ORDER] = { 0 };
    ibz_to_digits(three_m1_scalar, &three_m1_order);
    ec64to52(&test_input[0], &E0_three.P);
    ec64to52(&test_input[1], &E0_three.Q);
    fp2_52_set_zero(&E0_affine_A);
    xMUL_2x4x1x1w(&test_output[0],
                  &test_output[1],
                  &test_input[0],
                  &test_input[1],
                  three_m1_scalar,
                  three_m1_scalar,
                  THREEpF_bitlen,
                  &E0_affine_A,
                  &E0_affine_A);
    if (fp2_52_is_zero(&test_output[0].Z) != 0xffffffffu) {
        isog_kernel_52 = test_input[0];
    } else if (fp2_52_is_zero(&test_output[1].Z) != 0xffffffffu) {
        isog_kernel_52 = test_input[1];
    } else {
        printf("invalid 3^b-torsion points\n");
        return 1;
    }

    ec_curve_t E1;
    ec_point_t E1_A24;
    ec_point_52t E0_two_52[3], curve_A24_52, E1_A24_52;

    ec64to52(&E0_two_52[0], &E0_two.P);
    ec64to52(&E0_two_52[1], &E0_two.Q);
    ec64to52(&E0_two_52[2], &E0_two.PmQ);
    fp2_52_set_one(&curve_A24_52.X);
    fp2_52_add(&curve_A24_52.X, &curve_A24_52.X, &curve_A24_52.X);
    fp2_52_add(&curve_A24_52.Z, &curve_A24_52.X, &curve_A24_52.X);
    E1_A24_52 = curve_A24_52;
    vec_3isog_strategy(&isog_kernel_52, &E1_A24_52, E0_two_52, 3, POWER_OF_3);
    ec52to64(&E1_A24, &E1_A24_52);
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

    ec_point_52t pre_mul_in[8], pre_mul_out[8];
    fp2_52t pre_mul_A24[8], pre_mul_C24[8];
    digit_t pre_mul_k[8][7] = {{0}};
    ec64to52(&pre_mul_in[0], &T1.P1);
    ec64to52(&pre_mul_in[1], &T2.P1);
    ec64to52(&pre_mul_in[2], &T1m2.P1);
    pre_mul_in[3] = E0_two_52[0];
    pre_mul_in[4] = E0_two_52[1];
    pre_mul_in[5] = E0_two_52[2];
    ibz_to_digits(pre_mul_k[0], &q);
    memcpy(pre_mul_k[1], pre_mul_k[0], sizeof(pre_mul_k[1]));
    memcpy(pre_mul_k[2], pre_mul_k[0], sizeof(pre_mul_k[2]));
    ibz_to_digits(pre_mul_k[3], &inverse);
    memcpy(pre_mul_k[4], pre_mul_k[3], sizeof(pre_mul_k[4]));
    memcpy(pre_mul_k[5], pre_mul_k[3], sizeof(pre_mul_k[5]));
    for (int lane = 0; lane < 8; lane++) {
        if (lane < 3) {
            pre_mul_A24[lane] = curve_A24_52.X;
            pre_mul_C24[lane] = curve_A24_52.Z;
        } else {
            if (lane >= 6) {
                pre_mul_in[lane] = pre_mul_in[3 + (lane % 3)];
            }
            pre_mul_A24[lane] = E1_A24_52.X;
            pre_mul_C24[lane] = E1_A24_52.Z;
        }
    }
    xMUL_8x1x1x1w(pre_mul_out, pre_mul_in, pre_mul_k, POWER_OF_2, pre_mul_A24, pre_mul_C24);
    ec52to64(&T1.P1, &pre_mul_out[0]);
    ec52to64(&T2.P1, &pre_mul_out[1]);
    ec52to64(&T1m2.P1, &pre_mul_out[2]);
    ec52to64(&E0_two.P, &pre_mul_out[3]);
    ec52to64(&E0_two.Q, &pre_mul_out[4]);
    ec52to64(&E0_two.PmQ, &pre_mul_out[5]);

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
    theta_chain_eval_point_52t eval52[6];
    ec_point_52t out_curve52[2], out_point1_52[6], out_point2_52[6];
    ec_point_52t chain_kernel52[4], chain_t1m2_52[2];
    fp2_52t chain_A52[2], chain_C52[2], chain_A_aff[2];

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
        // Convert this scalar fp2 boundary into radix-52 limbs for the vector path.
        mp_64to52(&(&chain_A52[0])->re, &(&E01.E1.A)->re);
        mp_64to52(&(&chain_A52[0])->im, &(&E01.E1.A)->im);
    }
    {
        // Convert this scalar fp2 boundary into radix-52 limbs for the vector path.
        mp_64to52(&(&chain_A52[1])->re, &(&E01.E2.A)->re);
        mp_64to52(&(&chain_A52[1])->im, &(&E01.E2.A)->im);
    }
    {
        // Convert this scalar fp2 boundary into radix-52 limbs for the vector path.
        mp_64to52(&(&chain_C52[0])->re, &(&E01.E1.C)->re);
        mp_64to52(&(&chain_C52[0])->im, &(&E01.E1.C)->im);
    }
    {
        // Convert this scalar fp2 boundary into radix-52 limbs for the vector path.
        mp_64to52(&(&chain_C52[1])->re, &(&E01.E2.C)->re);
        mp_64to52(&(&chain_C52[1])->im, &(&E01.E2.C)->im);
    }
    ec64to52(&chain_kernel52[0], &T1.P1);
    ec64to52(&chain_kernel52[1], &T1.P2);
    ec64to52(&chain_kernel52[2], &T2.P1);
    ec64to52(&chain_kernel52[3], &T2.P2);
    ec64to52(&chain_t1m2_52[0], &T1m2.P1);
    ec64to52(&chain_t1m2_52[1], &T1m2.P2);
    for (int point = 0; point < 6; point++) {
        ec64to52(&eval52[point].P1, &chain_eval_input[point].P1);
        ec64to52(&eval52[point].P2, &chain_eval_input[point].P2);
    }

    if (!theta_chain_run52(out_curve52,
                           out_point1_52,
                           out_point2_52,
                           chain_A_aff,
                           0,
                           chain_A52,
                           chain_C52,
                           chain_kernel52,
                           chain_t1m2_52,
                           eval52,
                           POWER_OF_2 - 2,
                           strategies[2])) {
        return 0;
    }

    ec_basis_52t imPQ_basis52, imRS_basis52;
    imPQ_basis52.P = out_point1_52[0];
    imPQ_basis52.Q = out_point1_52[1];
    imPQ_basis52.PmQ = out_point1_52[2];
    imRS_basis52.P = out_point1_52[3];
    imRS_basis52.Q = out_point1_52[4];
    imRS_basis52.PmQ = out_point1_52[5];

    digit_t x1[NWORDS_ORDER] = {0}, x2[NWORDS_ORDER] = {0};
    digit_t x3[NWORDS_ORDER] = {0}, x4[NWORDS_ORDER] = {0};
    digit_t x5[NWORDS_ORDER] = {0}, x6[NWORDS_ORDER] = {0};
    digit_t t[NWORDS_ORDER] = {0};
    const int nwords = (THREE_FIVE_bitlen + RADIX) / RADIX;

    ec_dlog_weil_35_pairing_parallel_52(x1, x2, x3, x4, &imRS_basis52, &imPQ_basis52, &out_curve52[0]);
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

    ec_point_52t imPQ23x52[3];
    ec_point_52t db_P_norm[2], db_Q_norm[2], db_PpQ_norm[2], db_PmQ_norm[2];
    fp2_52t db_A_affine[2];
    digit_t db_k[2][NWORDS_ORDER] = {{0}};
    digit_t db_l[2][NWORDS_ORDER] = {{0}};
    const unsigned db_kbits[2] = { THREE_FIVE_bitlen, THREE_FIVE_bitlen };
    xdbmul_1x4x2x1w_package_t db_pack;

    if (!repeat_xdbmul_inputs(db_P_norm, db_Q_norm,
                              db_PpQ_norm, db_PmQ_norm,
                              db_A_affine, &RS,
                              &chain_A_aff[1])) {
        return 0;
    }
    memcpy(db_k[0], x1, sizeof(x1));
    memcpy(db_l[0], x2, sizeof(x2));
    memcpy(db_k[1], x3, sizeof(x3));
    memcpy(db_l[1], x4, sizeof(x4));

    if (!xDBLMUL_2x4x1x1w(imPQ23x52, db_P_norm, db_k, db_Q_norm, db_l,
                           db_PpQ_norm, db_PmQ_norm, db_kbits,
                           db_A_affine)) {
        return 0;
    }
    if (!xDBLMUL_1x4x2x1w_package(&db_pack, &db_P_norm[0], x5,
                                  &db_Q_norm[0], x6, &db_PpQ_norm[0],
                                  &db_PmQ_norm[0], THREE_FIVE_bitlen,
                                  &db_A_affine[0])) {
        return 0;
    }
    if (!xDBLMUL_1x4x2x1w(&imPQ23x52[2], &db_pack)) {
        return 0;
    }
    // Compute X_A, Y_B
    ibz_t cofactor;
    ibz_init(&cofactor);
    ibz_invmod(&cofactor, &TORSION_PLUS_23POWER, &TORSION_PLUS_CPOWER);
    ibz_mul(&cofactor, &cofactor, &TORSION_PLUS_23POWER);
    ec_point_52t pk_mul_in[8], pk_mul_out[8];
    fp2_52t E2_A24_X, E2_A24_Z;
    fp2_52t pk_mul_A24[8], pk_mul_C24[8];
    digit_t pk_mul_k[8][7] = {{0}};
    ibz_t combined_scalar;
    ibz_init(&combined_scalar);
    fp2_52_set_one(&E2_A24_Z);
    fp2_52_add(&E2_A24_X, &E2_A24_Z, &E2_A24_Z);
    fp2_52_add(&E2_A24_Z, &E2_A24_X, &E2_A24_X);
    fp2_52_add(&E2_A24_X, &chain_A_aff[1], &E2_A24_X);
    fp2_52_normalize(&E2_A24_X);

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
    pk_mul_in[0] = imPQ23x52[0];
    pk_mul_in[1] = imPQ23x52[1];
    pk_mul_in[2] = imPQ23x52[2];
    for (int lane = 0; lane < 8; lane++) {
        if (lane >= 3) {
            pk_mul_in[lane] = pk_mul_in[lane % 3];
        }
        pk_mul_A24[lane] = E2_A24_X;
        pk_mul_C24[lane] = E2_A24_Z;
    }
    xMUL_8x1x1x1w(pk_mul_out, pk_mul_in, pk_mul_k, THREE_FIVE_bitlen, pk_mul_A24, pk_mul_C24);
    ec52to64(&pk->PQxy.P, &pk_mul_out[0]);
    ec52to64(&pk->PQxy.Q, &pk_mul_out[1]);
    ec52to64(&pk->PQxy.PmQ, &pk_mul_out[2]);
    ec52to64(&pk->PQ3.P, &pk_mul_out[3]);
    ec52to64(&pk->PQ3.Q, &pk_mul_out[4]);
    ec52to64(&pk->PQ3.PmQ, &pk_mul_out[5]);
    ibz_finalize(&combined_scalar);

    // Compute P2, Q2
    ec_point_52t pq2_P, pq2_Q, pq2_PmQ, pq2_PpQ, pq2_out[2];
    ec_point_t pq2_PpQ64;
    xdbmul_1x4x2x1w_package_t pq2_pack;
    ec64to52(&pq2_P, &tmp_basis.P);
    ec64to52(&pq2_Q, &tmp_basis.Q);
    xMUL_2x4x1x1w(&pq2_out[0],
                  &pq2_out[1],
                  &pq2_P,
                  &pq2_Q,
                  sk->alpha,
                  sk->beta,
                  POWER_OF_2,
                  &chain_A_aff[1],
                  &chain_A_aff[1]);
    ec52to64(&pk->PQ2.P, &pq2_out[0]);
    ec52to64(&pk->PQ2.Q, &pq2_out[1]);
    xADD(&pq2_PpQ64, &tmp_basis.P, &tmp_basis.Q, &tmp_basis.PmQ);
    ec64to52(&pq2_PmQ, &tmp_basis.PmQ);
    ec64to52(&pq2_PpQ, &pq2_PpQ64);
    if (!normalize_basis_inputs(&pq2_P,
                                &pq2_Q,
                                &pq2_PpQ,
                                &pq2_PmQ)) {
        return 0;
    }
    if (!xDBLMUL_1x4x2x1w_package(&pq2_pack,
                                  &pq2_P,
                                  sk->alpha,
                                  &pq2_Q,
                                  sk->beta,
                                  &pq2_PpQ,
                                  &pq2_PmQ,
                                  POWER_OF_2,
                                  &chain_A_aff[1])) {
        return 0;
    }
    if (!xDBLMUL_1x4x2x1w(&pq2_out[0], &pq2_pack)) {
        return 0;
    }
    ec52to64(&pk->PQ2.PmQ, &pq2_out[0]);

    pk->EA = E01.E2;
    mp_52to64(&pk->EA.A.re, &chain_A_aff[1].re);
    mp_52to64(&pk->EA.A.im, &chain_A_aff[1].im);
    fp2_set_one(&pk->EA.C);

    ec52to64(&pk->EA.A24, &(ec_point_52t){ .X = E2_A24_X, .Z = E2_A24_Z });
    ec_normalize_point(&pk->EA.A24);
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
    ec_basis_52t E0_two, E0_xy, E0_three, EA_two, EA_xy, EA_three;
    ec_curve_t E0_64;

    ec_curve_52t E0, EA;
    ec_curve_init(&E0_64);
    E0_64 = CURVE_E0;
    AC_to_A24(&E0_64.A24, &E0_64);
    mp_64to52(&E0.A.re, &E0_64.A.re); mp_64to52(&E0.A.im, &E0_64.A.im);
    mp_64to52(&E0.C.re, &E0_64.C.re); mp_64to52(&E0.C.im, &E0_64.C.im);
    ec64to52(&E0.A24, &E0_64.A24);
    E0.is_A24_computed_and_normalized = true;
    mp_64to52(&EA.A.re,&pk->EA.A.re); mp_64to52(&EA.A.im,&pk->EA.A.im);
    mp_64to52(&EA.C.re,&pk->EA.C.re); mp_64to52(&EA.C.im,&pk->EA.C.im);
    ec64to52(&EA.A24, &pk->EA.A24);
    EA.is_A24_computed_and_normalized = pk->EA.is_A24_computed_and_normalized;

    ec64to52(&E0_two.P, &BASIS_EVEN.P);
    ec64to52(&E0_two.Q, &BASIS_EVEN.Q);
    ec64to52(&E0_two.PmQ, &BASIS_EVEN.PmQ);
    ec64to52(&E0_xy.P, &BASIS_C.P);
    ec64to52(&E0_xy.Q, &BASIS_C.Q);
    ec64to52(&E0_xy.PmQ, &BASIS_C.PmQ);
    ec64to52(&EA_two.P, &pk->PQ2.P);
    ec64to52(&EA_two.Q, &pk->PQ2.Q);
    ec64to52(&EA_two.PmQ, &pk->PQ2.PmQ);
    ec64to52(&EA_xy.P, &pk->PQxy.P);
    ec64to52(&EA_xy.Q, &pk->PQxy.Q);
    ec64to52(&EA_xy.PmQ, &pk->PQxy.PmQ);

    ec64to52(&E0_three.P, &BASIS_THREE.P);
    ec64to52(&E0_three.Q, &BASIS_THREE.Q);
    ec64to52(&E0_three.PmQ, &BASIS_THREE.PmQ);
    ec64to52(&EA_three.P, &pk->PQ3.P);
    ec64to52(&EA_three.Q, &pk->PQ3.Q);
    ec64to52(&EA_three.PmQ, &pk->PQ3.PmQ);


//--------------------------------------------------------------------------------------------------------------------------
// parallel computation of encryption key
    ec_point_52t K1,K2;
    // compute K1=P0+beta*Q0 and K2=PA+beta*QA beta scalar uses the 3^POWER_OF_3 bit length
    ladder3pt_2x4x1x1w(&K1,&K2,&E0_three.P,&E0_three.Q,&E0_three.PmQ,&EA_three.P,&EA_three.Q,&EA_three.PmQ,&E0.A,&EA.A,beta_scalar,THREEpF_bitlen);

    // Compute the isogeny E0 -> EB
    ec_point_52t pts[6];
    pts[0] = E0_two.P;pts[1] = E0_two.Q;pts[2] = E0_two.PmQ;
    pts[3] = E0_xy.P;pts[4] = E0_xy.Q;pts[5] = E0_xy.PmQ;
    ec_point_52t pts1[6];
    pts1[0] = EA_two.P;pts1[1] = EA_two.Q;pts1[2] = EA_two.PmQ;
    pts1[3] = EA_xy.P;pts1[4] = EA_xy.Q;pts1[5] = EA_xy.PmQ;
    ec_point_52t EB_A24,EAB_A24;
    EB_A24=E0.A24;EAB_A24=EA.A24;
    vec_3isog_strategy(&K1,&EB_A24, pts, 6, POWER_OF_3);
    vec_3isog_strategy(&K2,&EAB_A24, pts1, 6, POWER_OF_3);
    // the following points actually on EB and EAB
    E0_two.P=pts[0];E0_two.Q=pts[1];E0_two.PmQ=pts[2];
    E0_xy.P=pts[3];E0_xy.Q=pts[4];E0_xy.PmQ=pts[5];
    EA_two.P=pts1[0];EA_two.Q=pts1[1];EA_two.PmQ=pts1[2];
    EA_xy.P=pts1[3];EA_xy.Q=pts1[4];EA_xy.PmQ=pts1[5];

    // MASK USING:XMUL PB=omega*Φ(P) QB=omega_inv*Φ(Q) PAB=omega*φ(PAB) QAB=omega_inv*φ(QAB)
    // sth wrong here A24 is not normalized _A24 is not normalized
#if POKE_PRE_XMUL_C24_TRACE
    printf("[poke pre-xMUL] vec_3isog curve params\n");

    printf("EB_A24.Z.re = [");
    for (int i = 0; i < FP52_LIMBS; i++) {
        printf("0x%013llx", (unsigned long long)EB_A24.Z.re[i]);
        if (i + 1 != FP52_LIMBS) printf(", ");
    }
    printf("]\n");

    printf("EB_A24.Z.im = [");
    for (int i = 0; i < FP52_LIMBS; i++) {
        printf("0x%013llx", (unsigned long long)EB_A24.Z.im[i]);
        if (i + 1 != FP52_LIMBS) printf(", ");
    }
    printf("]\n");

    printf("EAB_A24.Z.re = [");
    for (int i = 0; i < FP52_LIMBS; i++) {
        printf("0x%013llx", (unsigned long long)EAB_A24.Z.re[i]);
        if (i + 1 != FP52_LIMBS) printf(", ");
    }
    printf("]\n");

    printf("EAB_A24.Z.im = [");
    for (int i = 0; i < FP52_LIMBS; i++) {
        printf("0x%013llx", (unsigned long long)EAB_A24.Z.im[i]);
        if (i + 1 != FP52_LIMBS) printf(", ");
    }
    printf("]\n");
#endif
    //换成两个2x4x1x1的xmuls，是否可以节省一些时间
    xMUL_4x2x1x1w(&pts[0],&pts[1],&pts1[0],&pts1[1],omega_scalar,omega_inv_scalar,POWER_OF_2 - 2,&EB_A24.X,&EAB_A24.X,&EB_A24.Z,&EAB_A24.Z);
    // 取相反的差分点
    ec_point_52t PaQ1,PaQ2;
    vxadd_2x4x1x1w(&PaQ1,&PaQ2,&E0_two.P,&E0_two.Q,&E0_two.PmQ,&EA_two.P,&EA_two.Q,&EA_two.PmQ);
    // 5-torsion mask.
    ec_point_52t R[8],X[8],Y[8],XmY[8];
    X[0]=E0_two.P;Y[0]=E0_two.Q;XmY[0]=PaQ1;
    X[1]=pts[3];Y[1]=pts[4];XmY[1]=pts[5];
    X[2]=pts[3];Y[2]=pts[4];XmY[2]=pts[5];
    X[3]=pts[3];Y[3]=pts[4];XmY[3]=pts[5];
    X[4]=EA_two.P;Y[4]=EA_two.Q;XmY[4]=PaQ2;
    X[5]=pts1[3];Y[5]=pts1[4];XmY[5]=pts1[5];
    X[6]=pts1[3];Y[6]=pts1[4];XmY[6]=pts1[5];
    X[7]=pts1[3];Y[7]=pts1[4];XmY[7]=pts1[5];
    // k[0]=Omega_scalar l[0]=Omega_inv_scalar k[1]=mask_xy_scalar[0] l[1]=mask_xy_scalar[1] k[2]=mask_xy_scalar[2] l[2]=mask_xy_scalar[3] k[3]=mask_xy_scalar[4] l[3]=mask_xy_scalar[5]
    // k[4]=omega_scalar l[4]=omega_inv_scalar k[5]=mask_xy_scalar[0] l[5]=mask_xy_scalar[1] k[6]=mask_xy_scalar[2] l[6]=mask_xy_scalar[3] k[7]=mask_xy_scalar[4] l[7]=mask_xy_scalar[5]
    digit_t k[8][NWORDS_ORDER], l[8][NWORDS_ORDER];
    memcpy(k[0], omega_scalar, sizeof(k[0]));
    memcpy(l[0], omega_inv_scalar, sizeof(l[0]));
    memcpy(k[4], omega_scalar, sizeof(k[4]));
    memcpy(l[4], omega_inv_scalar, sizeof(l[4]));
    for (int i = 0; i < 3; i++) {
        memcpy(k[1 + i], mask_xy_scalar[2 * i], sizeof(k[1 + i]));
        memcpy(l[1 + i], mask_xy_scalar[2 * i + 1], sizeof(l[1 + i]));
        memcpy(k[5 + i], mask_xy_scalar[2 * i], sizeof(k[5 + i]));
        memcpy(l[5 + i], mask_xy_scalar[2 * i + 1], sizeof(l[5 + i]));
    }
    vec_biscalar_8x1w(R,X,Y,XmY,(const uint64_t*)k,(const uint64_t*)l,&EB_A24.X,&EB_A24.Z,POWER_OF_2 - 2,&EAB_A24.X,&EAB_A24.Z);
//--------------------------------------------------------------------------------------------------------------------------
// 将点转回RADIX-64
    ec_basis_t EAB_xy;
    ec52to64(&ct->PQ2_B.P,&pts[0]); ec52to64(&ct->PQ2_B.Q,&pts[1]);
    ec52to64(&ct->PQ2_AB.P,&pts1[0]); ec52to64(&ct->PQ2_AB.Q,&pts1[1]);
    ec52to64(&ct->PQ2_B.PmQ,&R[0]);
    ec52to64(&ct->PQxy_B.P,&R[1]);
    ec52to64(&ct->PQxy_B.Q,&R[2]);
    ec52to64(&ct->PQxy_B.PmQ,&R[3]);
    ec52to64(&ct->PQ2_AB.PmQ,&R[4]);
    ec52to64(&EAB_xy.P,&R[5]);
    ec52to64(&EAB_xy.Q,&R[6]);

    ec52to64(&ct->EB.A24,&EB_A24);
    A24_to_AC(&ct->EB,&ct->EB.A24);
    ct->EB.is_A24_computed_and_normalized = false;
    ec52to64(&ct->EAB.A24,&EAB_A24);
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

    fp2_52t EBAB_A52[2], EBAB_C52[2], EBAB_A_aff[2];
    mp_64to52(&EBAB_A52[0].re, &EBAB.E1.A.re);
    mp_64to52(&EBAB_A52[0].im, &EBAB.E1.A.im);
    mp_64to52(&EBAB_C52[0].re, &EBAB.E1.C.re);
    mp_64to52(&EBAB_C52[0].im, &EBAB.E1.C.im);
    mp_64to52(&EBAB_A52[1].re, &EBAB.E2.A.re);
    mp_64to52(&EBAB_A52[1].im, &EBAB.E2.A.im);
    mp_64to52(&EBAB_C52[1].re, &EBAB.E2.C.re);
    mp_64to52(&EBAB_C52[1].im, &EBAB.E2.C.im);
    if (fp2_52_is_zero(&EBAB_C52[0]) || fp2_52_is_zero(&EBAB_C52[1])) {
        return 0;
    }
    {
        fp2_52t inv[2];

        inv[0] = EBAB_C52[0];
        inv[1] = EBAB_C52[1];
        fp2_52_batched_inv(inv, 2);
        fp2_52_mul(&EBAB_A_aff[0], &EBAB_A52[0], &inv[0]);
        fp2_52_mul(&EBAB_A_aff[1], &EBAB_A52[1], &inv[1]);
        fp2_52_normalize(&EBAB_A_aff[0]);
        fp2_52_normalize(&EBAB_A_aff[1]);
    }

    ec_point_52t PQ2_B_P, PQ2_B_Q, PQ2_B_PmQ;
    ec_point_52t PQ2_AB_P, PQ2_AB_Q, PQ2_AB_PmQ, PQ2_AB_PpQ;
    ec_point_52t mul_out[2], kernel52[4], t1m2_52[2];
    ec64to52(&PQ2_B_P, &ct->PQ2_B.P);
    ec64to52(&PQ2_B_Q, &ct->PQ2_B.Q);
    xMUL_2x4x1x1w(&mul_out[0],
                  &mul_out[1],
                  &PQ2_B_P,
                  &PQ2_B_Q,
                  deg_scalar,
                  deg_scalar,
                  POWER_OF_2,
                  &EBAB_A_aff[0],
                  &EBAB_A_aff[0]);
    kernel52[0] = mul_out[0];
    kernel52[2] = mul_out[1];
    ec64to52(&PQ2_B_PmQ, &ct->PQ2_B.PmQ);
    xMUL_2x4x1x1w(&mul_out[0],
                  &mul_out[1],
                  &PQ2_B_PmQ,
                  &PQ2_B_PmQ,
                  deg_scalar,
                  deg_scalar,
                  POWER_OF_2,
                  &EBAB_A_aff[0],
                  &EBAB_A_aff[0]);
    t1m2_52[0] = mul_out[0];

    ec64to52(&PQ2_AB_P, &ct->PQ2_AB.P);
    ec64to52(&PQ2_AB_Q, &ct->PQ2_AB.Q);
    xMUL_2x4x1x1w(&mul_out[0],
                  &mul_out[1],
                  &PQ2_AB_P,
                  &PQ2_AB_Q,
                  T1_scalar,
                  T2_scalar,
                  POWER_OF_2,
                  &EBAB_A_aff[1],
                  &EBAB_A_aff[1]);
    kernel52[1] = mul_out[0];
    kernel52[3] = mul_out[1];
    xdbmul_1x4x2x1w_package_t PQ2_AB_pack;
    ec_point_t PQ2_AB_PpQ64;
    xADD(&PQ2_AB_PpQ64, &ct->PQ2_AB.P, &ct->PQ2_AB.Q, &ct->PQ2_AB.PmQ);
    ec64to52(&PQ2_AB_PmQ, &ct->PQ2_AB.PmQ);
    ec64to52(&PQ2_AB_PpQ, &PQ2_AB_PpQ64);
    if (!normalize_basis_inputs(&PQ2_AB_P,
                                &PQ2_AB_Q,
                                &PQ2_AB_PpQ,
                                &PQ2_AB_PmQ)) {
        return 0;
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
        return 0;
    }
    if (!xDBLMUL_1x4x2x1w(&mul_out[0], &PQ2_AB_pack)) {
        return 0;
    }
    t1m2_52[1] = mul_out[0];
    eval_points.P = ct->PQxy_B.P;
    eval_points.Q = ct->PQxy_B.Q;
    eval_points.PmQ = ct->PQxy_B.PmQ;

    theta_couple_point_t chain_eval_input[6];
    theta_chain_eval_point_52t eval52[6];
    ec_point_52t out_curve52[2], out_point1_52[6], out_point2_52[6];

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
        ec64to52(&eval52[point].P1, &chain_eval_input[point].P1);
        ec64to52(&eval52[point].P2, &chain_eval_input[point].P2);
    }

    if (!theta_chain_run52(out_curve52,
                           out_point1_52,
                           out_point2_52,
                           0,
                           EBAB_A_aff,
                           EBAB_A52,
                           EBAB_C52,
                           kernel52,
                           t1m2_52,
                           eval52,
                           POWER_OF_2 - 2,
                           strategies[2])) {
        return 0;
    }

    ec_basis_52t imPQ_basis52, imRS_basis52;
    imPQ_basis52.P = out_point1_52[0];
    imPQ_basis52.Q = out_point1_52[1];
    imPQ_basis52.PmQ = out_point1_52[2];
    imRS_basis52.P = out_point1_52[3];
    imRS_basis52.Q = out_point1_52[4];
    imRS_basis52.PmQ = out_point1_52[5];

    digit_t x1[NWORDS_ORDER] = {0}, x2[NWORDS_ORDER] = {0};
    digit_t x3[NWORDS_ORDER] = {0}, x4[NWORDS_ORDER] = {0};
    digit_t x5[NWORDS_ORDER] = {0}, x6[NWORDS_ORDER] = {0};
    digit_t t[NWORDS_ORDER] = {0};
    const int nwords = (FIVEpF_bitlen + RADIX) / RADIX;

    ec_dlog_weil_5_pairing_parallel_52(x1, x2, x3, x4, &imRS_basis52, &imPQ_basis52, &out_curve52[0]);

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

    ec_point_52t eval52_dec[3];
    ec_point_52t db_dec_P_norm[2], db_dec_Q_norm[2];
    ec_point_52t db_dec_PpQ_norm[2], db_dec_PmQ_norm[2];
    fp2_52t db_dec_A_affine[2];
    digit_t db_dec_k[2][NWORDS_ORDER] = {{0}};
    digit_t db_dec_l[2][NWORDS_ORDER] = {{0}};
    const unsigned db_dec_kbits[2] = { FIVEpF_bitlen, FIVEpF_bitlen };
    xdbmul_1x4x2x1w_package_t db_dec_pack;

    if (!repeat_xdbmul_inputs(db_dec_P_norm,
                              db_dec_Q_norm,
                              db_dec_PpQ_norm,
                              db_dec_PmQ_norm,
                              db_dec_A_affine,
                              &RS,
                              &EBAB_A_aff[1])) {
        return 0;
    }
    memcpy(db_dec_k[0], x1, sizeof(x1));
    memcpy(db_dec_l[0], x2, sizeof(x2));
    memcpy(db_dec_k[1], x3, sizeof(x3));
    memcpy(db_dec_l[1], x4, sizeof(x4));
    if (!xDBLMUL_2x4x1x1w(eval52_dec,
                           db_dec_P_norm,
                           db_dec_k,
                           db_dec_Q_norm,
                           db_dec_l,
                           db_dec_PpQ_norm,
                           db_dec_PmQ_norm,
                           db_dec_kbits,
                           db_dec_A_affine)) {
        return 0;
    }
    if (!xDBLMUL_1x4x2x1w_package(&db_dec_pack, &db_dec_P_norm[0], x5,
                                  &db_dec_Q_norm[0], x6,
                                  &db_dec_PpQ_norm[0],
                                  &db_dec_PmQ_norm[0], FIVEpF_bitlen,
                                  &db_dec_A_affine[0])) {
        return 0;
    }
    if (!xDBLMUL_1x4x2x1w(&eval52_dec[2], &db_dec_pack)) {
        return 0;
    }

    ec_point_52t delta_out[2];
    xMUL_2x4x1x1w(&delta_out[0],
                  &delta_out[1],
                  &eval52_dec[0],
                  &eval52_dec[1],
                  sk->delta,
                  sk->delta,
                  FIVEpF_bitlen,
                  &EBAB_A_aff[1],
                  &EBAB_A_aff[1]);
    eval52_dec[0] = delta_out[0];
    eval52_dec[1] = delta_out[1];
    ec52to64(&eval_points.P, &eval52_dec[0]);
    ec52to64(&eval_points.Q, &eval52_dec[1]);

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

    poke_eval_three_vec(&EB, &isogB, (ec_point_t*)eval_basis, 6);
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
