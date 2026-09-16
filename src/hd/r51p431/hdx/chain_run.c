#include <curve.h>
#include "hd_opt.h"
#include "fp431_vec.h"

int
theta_chain_run51(ec_point_51t out_curve[2],
                  ec_point_51t out_point1[6],
                  ec_point_51t out_point2[6],
                  fp2_51t A_aff_out[2],
                  const fp2_51t A_aff_in[2],
                  const fp2_51t A[2],
                  const fp2_51t C[2],
                  const ec_point_51t kernel[4],
                  const ec_point_51t t1m2[2],
                  const theta_chain_eval_point_51t eval51[6],
                  int e,
                  const int *strategy)
{
    fp2_51t A_aff[2], xP51[4], yP51[4], a24[4], c24[4];
    fp2_51t kernel_X51[4], kernel_Z51[4], A_lift51[4];
    fp2_51t x_seed51[2], inv_2yP51[2], xQ51[2], xPmQ51[2], recovered_yQ51[2];
    fp8_51 kernel_X8, kernel_Z8, A248, C248, A_lift8, xP8, yP8, product_curve51;
    fp8_51 x_seed2, inv_2yP2, xQ2, xPmQ2, A2, recovered_yQ2;
    vfp2_t chain_out[HD_OPT_CHAIN_FIXED_SLOTS];
    int inv_offset = 0;

    // Keygen folds C[0/1] into the same batch inversion as the kernel Z values.
    // Decrypt already needs affine A for xMUL, so it supplies A_aff_in and only
    // batches the four kernel Zs plus the two T1m2 Zs here.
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
        // Pack the low/high fp2 pair for the next 2x4x1w kernel:
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&x_seed2)->limb[i] = VSET(0, (&x_seed51[1])->im[i], 0, (&x_seed51[1])->re[i],
                                      0, (&x_seed51[0])->im[i], 0, (&x_seed51[0])->re[i]);
        }
    }
    {
        // Pack the low/high fp2 pair for the next 2x4x1w kernel:
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&inv_2yP2)->limb[i] = VSET(0, (&inv_2yP51[1])->im[i], 0, (&inv_2yP51[1])->re[i],
                                      0, (&inv_2yP51[0])->im[i], 0, (&inv_2yP51[0])->re[i]);
        }
    }
    {
        // Pack the low/high fp2 pair for the next 2x4x1w kernel:
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&xQ2)->limb[i] = VSET(0, (&xQ51[1])->im[i], 0, (&xQ51[1])->re[i],
                                      0, (&xQ51[0])->im[i], 0, (&xQ51[0])->re[i]);
        }
    }
    {
        // Pack the low/high fp2 pair for the next 2x4x1w kernel:
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&xPmQ2)->limb[i] = VSET(0, (&xPmQ51[1])->im[i], 0, (&xPmQ51[1])->re[i],
                                      0, (&xPmQ51[0])->im[i], 0, (&xPmQ51[0])->re[i]);
        }
    }
    {
        // Pack the low/high fp2 pair for the next 2x4x1w kernel:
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
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&kernel_X8)->limb[i] = VSET((&kernel_X51[0])->im[i], (&kernel_X51[0])->re[i],
                                      (&kernel_X51[1])->im[i], (&kernel_X51[1])->re[i],
                                      (&kernel_X51[2])->im[i], (&kernel_X51[2])->re[i],
                                      (&kernel_X51[3])->im[i], (&kernel_X51[3])->re[i]);
        }
    }
    {
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&kernel_Z8)->limb[i] = VSET((&kernel_Z51[0])->im[i], (&kernel_Z51[0])->re[i],
                                      (&kernel_Z51[1])->im[i], (&kernel_Z51[1])->re[i],
                                      (&kernel_Z51[2])->im[i], (&kernel_Z51[2])->re[i],
                                      (&kernel_Z51[3])->im[i], (&kernel_Z51[3])->re[i]);
        }
    }
    {
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&A_lift8)->limb[i] = VSET((&A_lift51[0])->im[i], (&A_lift51[0])->re[i],
                                      (&A_lift51[1])->im[i], (&A_lift51[1])->re[i],
                                      (&A_lift51[2])->im[i], (&A_lift51[2])->re[i],
                                      (&A_lift51[3])->im[i], (&A_lift51[3])->re[i]);
        }
    }
    {
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&xP8)->limb[i] = VSET((&xP51[0])->im[i], (&xP51[0])->re[i],
                                      (&xP51[1])->im[i], (&xP51[1])->re[i],
                                      (&xP51[2])->im[i], (&xP51[2])->re[i],
                                      (&xP51[3])->im[i], (&xP51[3])->re[i]);
        }
    }
    {
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&yP8)->limb[i] = VSET((&yP51[0])->im[i], (&yP51[0])->re[i],
                                      (&yP51[1])->im[i], (&yP51[1])->re[i],
                                      (&yP51[2])->im[i], (&yP51[2])->re[i],
                                      (&yP51[3])->im[i], (&yP51[3])->re[i]);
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
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&A248)->limb[i] = VSET((&a24[0])->im[i], (&a24[0])->re[i],
                                      (&a24[1])->im[i], (&a24[1])->re[i],
                                      (&a24[2])->im[i], (&a24[2])->re[i],
                                      (&a24[3])->im[i], (&a24[3])->re[i]);
        }
    }
    {
        // Pack four fp2 values for the next 4x2x1w kernel:
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&C248)->limb[i] = VSET((&c24[0])->im[i], (&c24[0])->re[i],
                                      (&c24[1])->im[i], (&c24[1])->re[i],
                                      (&c24[2])->im[i], (&c24[2])->re[i],
                                      (&c24[3])->im[i], (&c24[3])->re[i]);
        }
    }

    if (!theta_chain_compute1x(chain_out,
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
                               strategy)) {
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
