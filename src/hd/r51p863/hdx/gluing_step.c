#include "hd_opt.h"
#include "fpx.h"
#include <curve.h>
#include <string.h>

static void
gluing_broadcast_product_coord_2x(vfp2_t *out, const vfp2_t *product, int coord)
{
    __m512i idx;

    // product lanes 7..0 = x0|y0|z0|t0|x1|y1|z1|t1.
    // Broadcast the selected coordinate within each 4-lane point group.
    switch (coord) {
    case 0:
        idx = VSET(7, 7, 7, 7, 3, 3, 3, 3);
        break;
    case 1:
        idx = VSET(6, 6, 6, 6, 2, 2, 2, 2);
        break;
    case 2:
        idx = VSET(5, 5, 5, 5, 1, 1, 1, 1);
        break;
    default:
        idx = VSET(4, 4, 4, 4, 0, 0, 0, 0);
        break;
    }

    for (int i = 0; i < FP51_LIMBS; i++) {
        out->re.limb[i] = VPERMV(idx, product->re.limb[i]);
        out->im.limb[i] = VPERMV(idx, product->im.limb[i]);
    }
}


static void
gluing_vfp2_reduce_lt8p_to_lt4p(vfp2_t *r)
{
    fp_condsub_8x1w(&r->re, &r->re, P51_X4);
    fp_condsub_8x1w(&r->im, &r->im, P51_X4);
}

static __attribute__((noinline)) void
gluing_vfp2_reduce_lt8p_to_lt2p(vfp2_t *r)
{
    fp_condsub_8x1w(&r->re, &r->re, P51_X4);
    fp_condsub_8x1w(&r->re, &r->re, P51_X2);
    fp_condsub_8x1w(&r->im, &r->im, P51_X4);
    fp_condsub_8x1w(&r->im, &r->im, P51_X2);
}

// INPUT  P*, Q*, A : four Jacobian ADDComponents lanes in fp8_t 4x2x1w form.
//                  Each coordinate stores < P0.im | P0.re | ... | P3.im | P3.re >.
// OUTPUT U,V,W    : lane-wise add_components_t fields for the four scalar calls.
void
jac_addcomponents_4x2x1w(fp8_t *U,
                         fp8_t *V,
                         fp8_t *W,
                         const fp8_t *PX,
                         const fp8_t *PY,
                         const fp8_t *PZ,
                         const fp8_t *QX,
                         const fp8_t *QY,
                         const fp8_t *QZ,
                         const fp8_t *A)
{
    fp8_t t0, t1, t2, t3, t4, t5, t6;

    fp2_sqr2p_4x2x1w(&t0, PZ);            // t0 = z1^2 [2p]
    fp2_sqr2p_4x2x1w(&t1, QZ);            // t1 = z2^2 [2p]
    fp2_mullazy_4x2x1w(&t2, PX, &t1);       // t2 = x1*z2^2 [2p]
    fp2_mullazy_4x2x1w(&t3, &t0, QX);       // t3 = z1^2*x2 [2p]

    fp2_mullazy_4x2x1w(&t4, PY, QZ);        // t4 = y1*z2 [2p]
    fp2_mullazy_4x2x1w(&t4, &t4, &t1);      // t4 = y1*z2^3 [2p]
    fp2_mullazy_4x2x1w(&t5, PZ, QY);        // t5 = z1*y2 [2p]
    fp2_mullazy_4x2x1w(&t5, &t5, &t0);      // t5 = z1^3*y2 [2p]

    fp2_mullazy_4x2x1w(&t0, &t0, &t1);      // t0 = (z1*z2)^2 [2p]
    fp2_mullazy_4x2x1w(&t6, &t4, &t5);      // t6 = (z1*z2)^3*y1*y2 [2p]
    mp_add8x1w(V, &t6, &t6);    // V  = 2*(z1*z2)^3*y1*y2 [4p]
    fp_condsub_8x1w(V, V, P51_X2);              // V [2p]

    fp2_sqr2p_4x2x1w(&t4, &t4);           // t4 = y1^2*z2^6 [2p]
    fp2_sqr2p_4x2x1w(&t5, &t5);           // t5 = z1^6*y2^2 [2p]
    mp_add8x1w(&t4, &t4, &t5);  // t4 = z1^6*y2^2 + y1^2*z2^6 [4p]
    fp_condsub_8x1w(&t4, &t4, P51_X2);          // t4 [2p]
    mp_add8x1w(&t5, &t2, &t3);  // t5 = x1*z2^2 + z1^2*x2 [4p]
    fp_condsub_8x1w(&t5, &t5, P51_X2);          // t5 [2p]
    mp_add8x1w(&t6, &t3, &t3);  // t6 = 2*z1^2*x2 [4p]
    fp_condsub_8x1w(&t6, &t6, P51_X2);          // t6 [2p]
    mp_subadd8x1w(&t6, &t5, &t6, P51_X2); // t6 = lambda = x1*z2^2 - z1^2*x2 [4p], consumed by sqr
    fp2_sqr4p_4x2x1w(&t6, &t6);           // t6 = lambda^2 [2p]

    fp2_mullazy_4x2x1w(&t1, A, &t0);        // t1 = A*(z1*z2)^2 [2p]
    mp_add8x1w(&t1, &t5, &t1);  // t1 = gamma = A*(z1*z2)^2 + x1*z2^2 + z1^2*x2 [4p]
    fp2_mullazy_4x2x1w(&t1, &t1, &t6);      // t1 = gamma*lambda^2 [2p]
    mp_subadd8x1w(U, &t4, &t1, P51_X2);  // U  = t4 - gamma*lambda^2 [4p]
    fp_condsub_8x1w(U, U, P51_X2);              // U [2p]
    fp2_mullazy_4x2x1w(W, &t6, &t0);        // W  = (z1*z2)^2*lambda^2 [2p]
}



// INPUT  K8X/K8Z, A24/C24 : packed 8-torsion x-only points and curve constants.
// OUTPUT out: columns of the 2x matrix, lanes 7..0 = M0j|M1j|M2j|M3j twice.
// This is one change-of-basis instance scheduled across 8 fp2 lanes, not four
// independent matrices. The only scalar island is the RADIX-51 batch inverse.
void
changeofbasis_1x8x1x1w(vfp2_t out[THETA_MATRIX_COLUMNS],
                         const fp8_t *K8X,
                         const fp8_t *K8Z,
                         const fp8_t *A24,
                         const fp8_t *C24)
{
    fp8_t K4X, K4Z, K2X, K2Z;
    fp2_vec_t x[4], z[4], u[4], w[4];
    fp2_vec_t a[8], b[8], den[8];
    fp2_vec_t one, zero;
    vfp2_t p0, p1, p0_pair, detv;
    vfp2_t q0_l, q0_r, q0, q1_l, q1_r, q1, diff, neg_q0, neg_q1, zv;
    vfp2_t term0, term1, term2, acc, pair;
    fp2_vec_t M00[4], M01[4], M10[4], M11[4];
    fp2_vec_t t001, t101, t002, t102;
    vfp2_t row1;
    const __m512i adj = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i first_row_terms = VSET(7, 5, 3, 1, 0, 0, 0, 0);

    zero = (fp2_vec_t){0};
    memcpy(one.re, ONE_51, sizeof(one.re));
    memset(one.im, 0, sizeof(one.im));

    // K8 -> K4 -> K2 with two packed xDBL calls, then derive the ProductToTheta matrix.
    xDBL_4x1x2x1w(&K4X, &K4Z, K8X, K8Z, A24, C24);
    xDBL_4x1x2x1w(&K2X, &K2Z, &K4X, &K4Z, A24, C24);

    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&x[0])->re, (&K4X), re_lane);
        get_channel_8x1w((&x[0])->im, (&K4X), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&x[1])->re, (&K4X), re_lane);
        get_channel_8x1w((&x[1])->im, (&K4X), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&x[2])->re, (&K4X), re_lane);
        get_channel_8x1w((&x[2])->im, (&K4X), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(3);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&x[3])->re, (&K4X), re_lane);
        get_channel_8x1w((&x[3])->im, (&K4X), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&z[0])->re, (&K4Z), re_lane);
        get_channel_8x1w((&z[0])->im, (&K4Z), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&z[1])->re, (&K4Z), re_lane);
        get_channel_8x1w((&z[1])->im, (&K4Z), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&z[2])->re, (&K4Z), re_lane);
        get_channel_8x1w((&z[2])->im, (&K4Z), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(3);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&z[3])->re, (&K4Z), re_lane);
        get_channel_8x1w((&z[3])->im, (&K4Z), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&u[0])->re, (&K2X), re_lane);
        get_channel_8x1w((&u[0])->im, (&K2X), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&u[1])->re, (&K2X), re_lane);
        get_channel_8x1w((&u[1])->im, (&K2X), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&u[2])->re, (&K2X), re_lane);
        get_channel_8x1w((&u[2])->im, (&K2X), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(3);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&u[3])->re, (&K2X), re_lane);
        get_channel_8x1w((&u[3])->im, (&K2X), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&w[0])->re, (&K2Z), re_lane);
        get_channel_8x1w((&w[0])->im, (&K2Z), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&w[1])->re, (&K2Z), re_lane);
        get_channel_8x1w((&w[1])->im, (&K2Z), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&w[2])->re, (&K2Z), re_lane);
        get_channel_8x1w((&w[2])->im, (&K2Z), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(3);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&w[3])->re, (&K2Z), re_lane);
        get_channel_8x1w((&w[3])->im, (&K2Z), im_lane);
    }

    // Component records:
    //   K_i = (x_i:z_i), [2]K_i = (u_i:w_i),
    //   den_i = z_i, det_i = x_i*w_i - u_i*z_i.
    // p0 = x*w | u*z, channels 7..0 = xw11 | xw12 | xw21 | xw22 | uz11 | uz12 | uz21 | uz22.
    a[0] = x[0]; a[1] = x[1]; a[2] = x[2]; a[3] = x[3];
    a[4] = u[0]; a[5] = u[1]; a[6] = u[2]; a[7] = u[3];
    b[0] = w[0]; b[1] = w[1]; b[2] = w[2]; b[3] = w[3];
    b[4] = z[0]; b[5] = z[1]; b[6] = z[2]; b[7] = z[3];
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&q0_l)->re.limb[i] = VSET((a)[0].re[i], (a)[1].re[i], (a)[2].re[i], (a)[3].re[i],
                                          (a)[4].re[i], (a)[5].re[i], (a)[6].re[i], (a)[7].re[i]);
            (&q0_l)->im.limb[i] = VSET((a)[0].im[i], (a)[1].im[i], (a)[2].im[i], (a)[3].im[i],
                                          (a)[4].im[i], (a)[5].im[i], (a)[6].im[i], (a)[7].im[i]);
        }
    }
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&q0_r)->re.limb[i] = VSET((b)[0].re[i], (b)[1].re[i], (b)[2].re[i], (b)[3].re[i],
                                          (b)[4].re[i], (b)[5].re[i], (b)[6].re[i], (b)[7].re[i]);
            (&q0_r)->im.limb[i] = VSET((b)[0].im[i], (b)[1].im[i], (b)[2].im[i], (b)[3].im[i],
                                          (b)[4].im[i], (b)[5].im[i], (b)[6].im[i], (b)[7].im[i]);
        }
    }
    fp2_mul_8x1x1w(&p0, &q0_l, &q0_r);

    // p1 = x*u | w*z, channels 7..0 = xu11 | xu12 | xu21 | xu22 | wz11 | wz12 | wz21 | wz22.
    a[0] = x[0]; a[1] = x[1]; a[2] = x[2]; a[3] = x[3];
    a[4] = w[0]; a[5] = w[1]; a[6] = w[2]; a[7] = w[3];
    b[0] = u[0]; b[1] = u[1]; b[2] = u[2]; b[3] = u[3];
    b[4] = z[0]; b[5] = z[1]; b[6] = z[2]; b[7] = z[3];
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&q0_l)->re.limb[i] = VSET((a)[0].re[i], (a)[1].re[i], (a)[2].re[i], (a)[3].re[i],
                                          (a)[4].re[i], (a)[5].re[i], (a)[6].re[i], (a)[7].re[i]);
            (&q0_l)->im.limb[i] = VSET((a)[0].im[i], (a)[1].im[i], (a)[2].im[i], (a)[3].im[i],
                                          (a)[4].im[i], (a)[5].im[i], (a)[6].im[i], (a)[7].im[i]);
        }
    }
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&q0_r)->re.limb[i] = VSET((b)[0].re[i], (b)[1].re[i], (b)[2].re[i], (b)[3].re[i],
                                          (b)[4].re[i], (b)[5].re[i], (b)[6].re[i], (b)[7].re[i]);
            (&q0_r)->im.limb[i] = VSET((b)[0].im[i], (b)[1].im[i], (b)[2].im[i], (b)[3].im[i],
                                          (b)[4].im[i], (b)[5].im[i], (b)[6].im[i], (b)[7].im[i]);
        }
    }
    fp2_mul_8x1x1w(&p1, &q0_l, &q0_r);

    // detv high half = x*w - u*z for the four component matrices.
    for (int i = 0; i < FP51_LIMBS; i++) {
        p0_pair.re.limb[i] = VPERMV(VSET(3, 2, 1, 0, 3, 2, 1, 0), p0.re.limb[i]);
        p0_pair.im.limb[i] = VPERMV(VSET(3, 2, 1, 0, 3, 2, 1, 0), p0.im.limb[i]);
    }
    fp2_sub_8x1x1w(&detv, &p0, &p0_pair);

    den[0] = z[0]; den[1] = z[1]; den[2] = z[2]; den[3] = z[3];
    {
        const int physical_channel = 7 - (0);
        get_channel_8x1w((&den[4])->re, &(&detv)->re, physical_channel);
        get_channel_8x1w((&den[4])->im, &(&detv)->im, physical_channel);
    }
    {
        const int physical_channel = 7 - (1);
        get_channel_8x1w((&den[5])->re, &(&detv)->re, physical_channel);
        get_channel_8x1w((&den[5])->im, &(&detv)->im, physical_channel);
    }
    {
        const int physical_channel = 7 - (2);
        get_channel_8x1w((&den[6])->re, &(&detv)->re, physical_channel);
        get_channel_8x1w((&den[6])->im, &(&detv)->im, physical_channel);
    }
    {
        const int physical_channel = 7 - (3);
        get_channel_8x1w((&den[7])->re, &(&detv)->re, physical_channel);
        get_channel_8x1w((&den[7])->im, &(&detv)->im, physical_channel);
    }
    // Scalar island: invert z_i and det_i together, then return to packed rows.
    fp2_t inverse[8];
    for (int i = 0; i < 8; i++) {
        fp2_51to64(&inverse[i], &den[i]);
    }
    fp2_batched_inv(inverse, 8);
    for (int i = 0; i < 8; i++) {
        fp2_64to51(&den[i], &inverse[i]);
    }

    // q0 = (x*u)*det^-1 | (u*z)*det^-1.
    for (int i = 0; i < FP51_LIMBS; i++) {
        q0_l.re.limb[i] = VMBLEND(0x0F, p1.re.limb[i], p0.re.limb[i]);
        q0_l.im.limb[i] = VMBLEND(0x0F, p1.im.limb[i], p0.im.limb[i]);
    }
    a[0] = den[4]; a[1] = den[5]; a[2] = den[6]; a[3] = den[7];
    a[4] = den[4]; a[5] = den[5]; a[6] = den[6]; a[7] = den[7];
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&q0_r)->re.limb[i] = VSET((a)[0].re[i], (a)[1].re[i], (a)[2].re[i], (a)[3].re[i],
                                          (a)[4].re[i], (a)[5].re[i], (a)[6].re[i], (a)[7].re[i]);
            (&q0_r)->im.limb[i] = VSET((a)[0].im[i], (a)[1].im[i], (a)[2].im[i], (a)[3].im[i],
                                          (a)[4].im[i], (a)[5].im[i], (a)[6].im[i], (a)[7].im[i]);
        }
    }
    fp2_mul_8x1x1w(&q0, &q0_l, &q0_r);

    // q1 = x*z^-1 | (w*z)*det^-1.
    a[0] = x[0]; a[1] = x[1]; a[2] = x[2]; a[3] = x[3];
    {
        const int physical_channel = 7 - (4);
        get_channel_8x1w((&a[4])->re, &(&p1)->re, physical_channel);
        get_channel_8x1w((&a[4])->im, &(&p1)->im, physical_channel);
    }
    {
        const int physical_channel = 7 - (5);
        get_channel_8x1w((&a[5])->re, &(&p1)->re, physical_channel);
        get_channel_8x1w((&a[5])->im, &(&p1)->im, physical_channel);
    }
    {
        const int physical_channel = 7 - (6);
        get_channel_8x1w((&a[6])->re, &(&p1)->re, physical_channel);
        get_channel_8x1w((&a[6])->im, &(&p1)->im, physical_channel);
    }
    {
        const int physical_channel = 7 - (7);
        get_channel_8x1w((&a[7])->re, &(&p1)->re, physical_channel);
        get_channel_8x1w((&a[7])->im, &(&p1)->im, physical_channel);
    }
    b[0] = den[0]; b[1] = den[1]; b[2] = den[2]; b[3] = den[3];
    b[4] = den[4]; b[5] = den[5]; b[6] = den[6]; b[7] = den[7];
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&q1_l)->re.limb[i] = VSET((a)[0].re[i], (a)[1].re[i], (a)[2].re[i], (a)[3].re[i],
                                          (a)[4].re[i], (a)[5].re[i], (a)[6].re[i], (a)[7].re[i]);
            (&q1_l)->im.limb[i] = VSET((a)[0].im[i], (a)[1].im[i], (a)[2].im[i], (a)[3].im[i],
                                          (a)[4].im[i], (a)[5].im[i], (a)[6].im[i], (a)[7].im[i]);
        }
    }
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&q1_r)->re.limb[i] = VSET((b)[0].re[i], (b)[1].re[i], (b)[2].re[i], (b)[3].re[i],
                                          (b)[4].re[i], (b)[5].re[i], (b)[6].re[i], (b)[7].re[i]);
            (&q1_r)->im.limb[i] = VSET((b)[0].im[i], (b)[1].im[i], (b)[2].im[i], (b)[3].im[i],
                                          (b)[4].im[i], (b)[5].im[i], (b)[6].im[i], (b)[7].im[i]);
        }
    }
    fp2_mul_8x1x1w(&q1, &q1_l, &q1_r);

    memset(&zv, 0, sizeof(zv));
    mp2_subadd2p_8x1x1w(&diff, &q0, &q1);        // high half = M_i10.
    mp2_subadd2p_8x1x1w(&neg_q0, &zv, &q0);      // low half = M_i00.
    mp2_subadd2p_8x1x1w(&neg_q1, &zv, &q1);      // low half = M_i01.

    // Extract the four 2x2 component matrices M_i before building rows M[0..3].
    for (int i = 0; i < 4; i++) {
        {
            const int physical_channel = 7 - (i);
            get_channel_8x1w((&M10[i])->re, &(&diff)->re, physical_channel);
            get_channel_8x1w((&M10[i])->im, &(&diff)->im, physical_channel);
        }
        {
            const int physical_channel = 7 - (4 + i);
            get_channel_8x1w((&M11[i])->re, &(&q0)->re, physical_channel);
            get_channel_8x1w((&M11[i])->im, &(&q0)->im, physical_channel);
        }
        {
            const int physical_channel = 7 - (4 + i);
            get_channel_8x1w((&M00[i])->re, &(&neg_q0)->re, physical_channel);
            get_channel_8x1w((&M00[i])->im, &(&neg_q0)->im, physical_channel);
        }
        {
            const int physical_channel = 7 - (4 + i);
            get_channel_8x1w((&M01[i])->re, &(&neg_q1)->re, physical_channel);
            get_channel_8x1w((&M01[i])->im, &(&neg_q1)->im, physical_channel);
        }
    }

    // t001/t101/t002/t102 = first columns of M11*M21 and M12*M22,
    // used to form row 0 of the ProductToTheta change matrix.
    a[0] = M00[0]; a[1] = M01[0]; a[2] = M10[0]; a[3] = M11[0];
    a[4] = M00[1]; a[5] = M01[1]; a[6] = M10[1]; a[7] = M11[1];
    b[0] = M00[2]; b[1] = M10[2]; b[2] = M00[2]; b[3] = M10[2];
    b[4] = M00[3]; b[5] = M10[3]; b[6] = M00[3]; b[7] = M10[3];
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&term0)->re.limb[i] = VSET((a)[0].re[i], (a)[1].re[i], (a)[2].re[i], (a)[3].re[i],
                                          (a)[4].re[i], (a)[5].re[i], (a)[6].re[i], (a)[7].re[i]);
            (&term0)->im.limb[i] = VSET((a)[0].im[i], (a)[1].im[i], (a)[2].im[i], (a)[3].im[i],
                                          (a)[4].im[i], (a)[5].im[i], (a)[6].im[i], (a)[7].im[i]);
        }
    }
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&term1)->re.limb[i] = VSET((b)[0].re[i], (b)[1].re[i], (b)[2].re[i], (b)[3].re[i],
                                          (b)[4].re[i], (b)[5].re[i], (b)[6].re[i], (b)[7].re[i]);
            (&term1)->im.limb[i] = VSET((b)[0].im[i], (b)[1].im[i], (b)[2].im[i], (b)[3].im[i],
                                          (b)[4].im[i], (b)[5].im[i], (b)[6].im[i], (b)[7].im[i]);
        }
    }
    fp2_mul_8x1x1w(&term2, &term0, &term1);
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(adj, term2.re.limb[i]);
        pair.im.limb[i] = VPERMV(adj, term2.im.limb[i]);
    }
    fp2_add_8x1x1w(&term2, &term2, &pair);
    {
        const int physical_channel = 7 - (0);
        get_channel_8x1w((&t001)->re, &(&term2)->re, physical_channel);
        get_channel_8x1w((&t001)->im, &(&term2)->im, physical_channel);
    }
    {
        const int physical_channel = 7 - (2);
        get_channel_8x1w((&t101)->re, &(&term2)->re, physical_channel);
        get_channel_8x1w((&t101)->im, &(&term2)->im, physical_channel);
    }
    {
        const int physical_channel = 7 - (4);
        get_channel_8x1w((&t002)->re, &(&term2)->re, physical_channel);
        get_channel_8x1w((&t002)->im, &(&term2)->im, physical_channel);
    }
    {
        const int physical_channel = 7 - (6);
        get_channel_8x1w((&t102)->re, &(&term2)->re, physical_channel);
        get_channel_8x1w((&t102)->im, &(&term2)->im, physical_channel);
    }

    // First row: three product vectors plus the affine 1 in M00.
    a[0] = t001; a[1] = t001; a[2] = t101; a[3] = t101;
    a[4] = zero; a[5] = zero; a[6] = zero; a[7] = zero;
    b[0] = t002; b[1] = t102; b[2] = t002; b[3] = t102;
    b[4] = zero; b[5] = zero; b[6] = zero; b[7] = zero;
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&term0)->re.limb[i] = VSET((a)[0].re[i], (a)[1].re[i], (a)[2].re[i], (a)[3].re[i],
                                          (a)[4].re[i], (a)[5].re[i], (a)[6].re[i], (a)[7].re[i]);
            (&term0)->im.limb[i] = VSET((a)[0].im[i], (a)[1].im[i], (a)[2].im[i], (a)[3].im[i],
                                          (a)[4].im[i], (a)[5].im[i], (a)[6].im[i], (a)[7].im[i]);
        }
    } {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&term1)->re.limb[i] = VSET((b)[0].re[i], (b)[1].re[i], (b)[2].re[i], (b)[3].re[i],
                                          (b)[4].re[i], (b)[5].re[i], (b)[6].re[i], (b)[7].re[i]);
            (&term1)->im.limb[i] = VSET((b)[0].im[i], (b)[1].im[i], (b)[2].im[i], (b)[3].im[i],
                                          (b)[4].im[i], (b)[5].im[i], (b)[6].im[i], (b)[7].im[i]);
        }
    }
    fp2_mul_8x1x1w(&acc, &term0, &term1);

    // Fold the remaining two 4-product groups into one M8.  Pairwise sums in
    // logical lanes 0,2,4,6 are compacted to logical lanes 0..3 before adding.
    a[0] = M00[2]; a[1] = M00[0]; a[2] = M00[2]; a[3] = M00[0];
    a[4] = M10[2]; a[5] = M10[0]; a[6] = M10[2]; a[7] = M10[0];
    b[0] = M00[3]; b[1] = M00[1]; b[2] = M10[3]; b[3] = M10[1];
    b[4] = M00[3]; b[5] = M00[1]; b[6] = M10[3]; b[7] = M10[1];
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&term0)->re.limb[i] = VSET((a)[0].re[i], (a)[1].re[i], (a)[2].re[i], (a)[3].re[i],
                                          (a)[4].re[i], (a)[5].re[i], (a)[6].re[i], (a)[7].re[i]);
            (&term0)->im.limb[i] = VSET((a)[0].im[i], (a)[1].im[i], (a)[2].im[i], (a)[3].im[i],
                                          (a)[4].im[i], (a)[5].im[i], (a)[6].im[i], (a)[7].im[i]);
        }
    } {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&term1)->re.limb[i] = VSET((b)[0].re[i], (b)[1].re[i], (b)[2].re[i], (b)[3].re[i],
                                          (b)[4].re[i], (b)[5].re[i], (b)[6].re[i], (b)[7].re[i]);
            (&term1)->im.limb[i] = VSET((b)[0].im[i], (b)[1].im[i], (b)[2].im[i], (b)[3].im[i],
                                          (b)[4].im[i], (b)[5].im[i], (b)[6].im[i], (b)[7].im[i]);
        }
    }
    fp2_mul_8x1x1w(&term2, &term0, &term1);
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(adj, term2.re.limb[i]);
        pair.im.limb[i] = VPERMV(adj, term2.im.limb[i]);
    }
    fp2_add_8x1x1w(&term2, &term2, &pair);
    for (int i = 0; i < FP51_LIMBS; i++) {
        term2.re.limb[i] = VPERMV(first_row_terms, term2.re.limb[i]);
        term2.im.limb[i] = VPERMV(first_row_terms, term2.im.limb[i]);
        term2.re.limb[i] = VMBLEND(0x0F, term2.re.limb[i], VZERO);
        term2.im.limb[i] = VMBLEND(0x0F, term2.im.limb[i], VZERO);
    }
    fp2_add_8x1x1w(&acc, &acc, &term2);
    a[0] = one; a[1] = zero; a[2] = zero; a[3] = zero;
    a[4] = zero; a[5] = zero; a[6] = zero; a[7] = zero;
    {
        // physical lanes 7..0 = in[0] | in[1] | ... | in[7].
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&term0)->re.limb[i] = VSET((a)[0].re[i], (a)[1].re[i], (a)[2].re[i], (a)[3].re[i],
                                          (a)[4].re[i], (a)[5].re[i], (a)[6].re[i], (a)[7].re[i]);
            (&term0)->im.limb[i] = VSET((a)[0].im[i], (a)[1].im[i], (a)[2].im[i], (a)[3].im[i],
                                          (a)[4].im[i], (a)[5].im[i], (a)[6].im[i], (a)[7].im[i]);
        }
    }
    fp2_add_8x1x1w(&acc, &acc, &term0);
    // Store row 0 directly in N[col] = M0j|M1j|M2j|M3j, duplicated.
    for (int col = 0; col < THETA_MATRIX_COLUMNS; col++) {
        const __m512i index = VSET1(7 - col);
        for (int i = 0; i < FP51_LIMBS; i++) {
            out[col].re.limb[i] = VPERMV(index, acc.re.limb[i]);
            out[col].im.limb[i] = VPERMV(index, acc.im.limb[i]);
        }
    }

    // Row 1: translation action on row 0.
    {
        const __m512i index = VSET(7, 6, 7, 6, 5, 4, 5, 4);
        for (int i = 0; i < FP51_LIMBS; i++) {
            term0.re.limb[i] = VSET(M00[3].re[i], M01[3].re[i], M10[3].re[i], M11[3].re[i],
                                    M00[3].re[i], M01[3].re[i], M10[3].re[i], M11[3].re[i]);
            term1.re.limb[i] = VPERMV(index, acc.re.limb[i]);
            term0.im.limb[i] = VSET(M00[3].im[i], M01[3].im[i], M10[3].im[i], M11[3].im[i],
                                    M00[3].im[i], M01[3].im[i], M10[3].im[i], M11[3].im[i]);
            term1.im.limb[i] = VPERMV(index, acc.im.limb[i]);
        }
    }
    fp2_mul_8x1x1w(&term2, &term0, &term1);
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(adj, term2.re.limb[i]);
        pair.im.limb[i] = VPERMV(adj, term2.im.limb[i]);
    }
    fp2_add_8x1x1w(&term2, &term2, &pair);
    row1 = term2;
    // Store row 1 directly in N[col] = M0j|M1j|M2j|M3j, duplicated.
    for (int col = 0; col < THETA_MATRIX_COLUMNS; col++) {
        const __m512i index = VSET1(7 - 2 * col);
        for (int i = 0; i < FP51_LIMBS; i++) {
            out[col].re.limb[i] = VMBLEND(0x44, out[col].re.limb[i], VPERMV(index, term2.re.limb[i]));
            out[col].im.limb[i] = VMBLEND(0x44, out[col].im.limb[i], VPERMV(index, term2.im.limb[i]));
        }
    }

    // Row 2: translation action on row 0.
    {
        const __m512i index = VSET(7, 5, 6, 4, 7, 5, 6, 4);
        for (int i = 0; i < FP51_LIMBS; i++) {
            term0.re.limb[i] = VSET(M00[0].re[i], M01[0].re[i], M00[0].re[i], M01[0].re[i],
                                    M10[0].re[i], M11[0].re[i], M10[0].re[i], M11[0].re[i]);
            term1.re.limb[i] = VPERMV(index, acc.re.limb[i]);
            term0.im.limb[i] = VSET(M00[0].im[i], M01[0].im[i], M00[0].im[i], M01[0].im[i],
                                    M10[0].im[i], M11[0].im[i], M10[0].im[i], M11[0].im[i]);
            term1.im.limb[i] = VPERMV(index, acc.im.limb[i]);
        }
    }
    fp2_mul_8x1x1w(&term2, &term0, &term1);
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(adj, term2.re.limb[i]);
        pair.im.limb[i] = VPERMV(adj, term2.im.limb[i]);
    }
    fp2_add_8x1x1w(&term2, &term2, &pair);
    // Store row 2 directly in N[col] = M0j|M1j|M2j|M3j, duplicated.
    for (int col = 0; col < THETA_MATRIX_COLUMNS; col++) {
        const __m512i index = VSET1(7 - 2 * col);
        for (int i = 0; i < FP51_LIMBS; i++) {
            out[col].re.limb[i] = VMBLEND(0x22, out[col].re.limb[i], VPERMV(index, term2.re.limb[i]));
            out[col].im.limb[i] = VMBLEND(0x22, out[col].im.limb[i], VPERMV(index, term2.im.limb[i]));
        }
    }

    // Row 3: translation action on row 1.
    {
        const __m512i index = VSET(7, 3, 5, 1, 7, 3, 5, 1);
        for (int i = 0; i < FP51_LIMBS; i++) {
            term1.re.limb[i] = VPERMV(index, row1.re.limb[i]);
            term1.im.limb[i] = VPERMV(index, row1.im.limb[i]);
        }
    }
    fp2_mul_8x1x1w(&term2, &term0, &term1);
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(adj, term2.re.limb[i]);
        pair.im.limb[i] = VPERMV(adj, term2.im.limb[i]);
    }
    fp2_add_8x1x1w(&term2, &term2, &pair);
    // Store row 3 directly in N[col] = M0j|M1j|M2j|M3j, duplicated.
    for (int col = 0; col < THETA_MATRIX_COLUMNS; col++) {
        const __m512i index = VSET1(7 - 2 * col);
        for (int i = 0; i < FP51_LIMBS; i++) {
            out[col].re.limb[i] = VMBLEND(0x11, out[col].re.limb[i], VPERMV(index, term2.re.limb[i]));
            out[col].im.limb[i] = VMBLEND(0x11, out[col].im.limb[i], VPERMV(index, term2.im.limb[i]));
        }
    }
}

// INPUT  P : ProductToTheta 2x operands, indexed by THETA_PRODUCT_*.
// OUTPUT out            : channels 7..0 = x0 | y0 | z0 | t0 | x1 | y1 | z1 | t1.
//                         Components are below <8p>; callers must reduce to
//                         <4p> before unrestricted fp2_mul; fp2_sqr accepts <8p>.
static void
gluing_product_to_theta_2x_lazy(theta_point_2x51_t *out,
                                const vfp2_t P[THETA_PRODUCT_2X_WORDS],
                                const vfp2_t N[THETA_MATRIX_COLUMNS])
{
    vfp2_t product, coord, acc, term;

    fp2_mul_8x1x1w(&product, &P[THETA_PRODUCT_LEFT], &P[THETA_PRODUCT_RIGHT]); // product = x|y|z|t [2p]

    // Accumulate coord_j * N[j].  Output stays lazy below 8p for immediate consumers.
    gluing_broadcast_product_coord_2x(&coord, &product, 0);
    fp2_mul_8x1x1w(&acc, &coord, &N[0]);

    gluing_broadcast_product_coord_2x(&coord, &product, 1);
    fp2_mul_8x1x1w(&term, &coord, &N[1]);
    mp2_add_8x1x1w(&acc, &acc, &term);    // acc [4p]

    gluing_broadcast_product_coord_2x(&coord, &product, 2);
    fp2_mul_8x1x1w(&term, &coord, &N[2]);
    mp2_add_8x1x1w(&acc, &acc, &term);    // acc [6p]

    gluing_broadcast_product_coord_2x(&coord, &product, 3);
    fp2_mul_8x1x1w(&term, &coord, &N[3]);
    mp2_add_8x1x1w(&out->c, &acc, &term); // out [8p]
}

void
gluing_product_to_theta_2x(theta_point_2x51_t *out,
                           const vfp2_t P[THETA_PRODUCT_2X_WORDS],
                           const vfp2_t N[THETA_MATRIX_COLUMNS])
{
    gluing_product_to_theta_2x_lazy(out, P, N);
    gluing_vfp2_reduce_lt8p_to_lt2p(&out->c); // Public ProductToTheta output [2p]
}

// INPUT  P              : ProductToTheta 2x operands, indexed by THETA_PRODUCT_*.
// INPUT  N              : change-of-basis columns for ProductToTheta2x.
// OUTPUT out            : channels 7..0 =
//                         alpha | beta | gamma | eta | alpha_inv | gamma | beta | 0.
void
gluing_codomain1x8x1x1w(vfp2_t *out,
                  theta_point_2x51_t *squared_theta,
                                const vfp2_t P[THETA_PRODUCT_2X_WORDS],
                                const vfp2_t N[THETA_MATRIX_COLUMNS])
{
    theta_point_2x51_t t1;
    vfp2_t t0, t2, t3, t4, t5;
    const __m512i swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i pair_diff_idx = VSET(7, 7, 5, 5, 3, 3, 1, 1);
    const __m512i cdab = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i coord_diff_idx = VSET(7, 6, 7, 6, 3, 2, 3, 2);
    const __m512i op_a = VSET(7, 6, 7, 5, 6, 7, 6, 0);
    const __m512i op_b = VSET(3, 3, 1, 3, 1, 1, 3, 0);

    memset(&t0, 0, sizeof(t0));

    gluing_product_to_theta_2x_lazy(&t1, P, N);       // t1.c [8p] = ProductToTheta2x(P, N), consumed by sqr
    fp2_sqr_8x1x1w(&t2, &t1.c);                      // t2 = S8(t1)

    // t3 = H4x2(t2), channels 7..0 stay x1|y1|z1|w1|x2|y2|z2|w2.
    for (int i = 0; i < FP51_LIMBS; i++) {
        t4.re.limb[i] = VPERMV(swap, t2.re.limb[i]);
        t4.im.limb[i] = VPERMV(swap, t2.im.limb[i]);
    }
    fp2_add_8x1x1w(&t1.c, &t2, &t4);                 // t1 = x+y | x+y | z+w | z+w
    fp2_sub_8x1x1w(&t5, &t2, &t4);                   // t5 = x-y | y-x | z-w | w-z
    for (int i = 0; i < FP51_LIMBS; i++) {
        t4.re.limb[i] = VPERMV(pair_diff_idx, t5.re.limb[i]);
        t4.im.limb[i] = VPERMV(pair_diff_idx, t5.im.limb[i]);
        t3.re.limb[i] = VMBLEND(0x55, t1.c.re.limb[i], t4.re.limb[i]);
        t3.im.limb[i] = VMBLEND(0x55, t1.c.im.limb[i], t4.im.limb[i]);
    }                                                // t3 = x+y | x-y | z+w | z-w

    for (int i = 0; i < FP51_LIMBS; i++) {
        t4.re.limb[i] = VPERMV(cdab, t3.re.limb[i]);
        t4.im.limb[i] = VPERMV(cdab, t3.im.limb[i]);
    }
    mp2_add_8x1x1w(&t1.c, &t3, &t4);             // t1 [4p] = xy+zw contributions, consumed by final mul
    mp2_subadd2p_8x1x1w(&t5, &t3, &t4);             // t5 [4p] = xy-zw contributions, consumed by final mul
    for (int i = 0; i < FP51_LIMBS; i++) {
        t4.re.limb[i] = VPERMV(coord_diff_idx, t5.re.limb[i]);
        t4.im.limb[i] = VPERMV(coord_diff_idx, t5.im.limb[i]);
        t3.re.limb[i] = VMBLEND(0x33, t1.c.re.limb[i], t4.re.limb[i]);
        t3.im.limb[i] = VMBLEND(0x33, t1.c.im.limb[i], t4.im.limb[i]);
    }                                                // t3 = X1|Y1|Z1|0 | X2|Y2|Z2|0

    if (squared_theta != NULL) {
        squared_theta->c = t3;
    }

    for (int i = 0; i < FP51_LIMBS; i++) {
        t4.re.limb[i] = VPERMV(op_a, t3.re.limb[i]);
        t4.im.limb[i] = VPERMV(op_a, t3.im.limb[i]);
        t5.re.limb[i] = VPERMV(op_b, t3.re.limb[i]);
        t5.im.limb[i] = VPERMV(op_b, t3.im.limb[i]);
        t4.re.limb[i] = VMBLEND(0x01, t4.re.limb[i], t0.re.limb[i]);
        t4.im.limb[i] = VMBLEND(0x01, t4.im.limb[i], t0.im.limb[i]);
        t5.re.limb[i] = VMBLEND(0x01, t5.re.limb[i], t0.re.limb[i]);
        t5.im.limb[i] = VMBLEND(0x01, t5.im.limb[i], t0.im.limb[i]);
    }                                                // t4/t5 = operands for alpha|beta|gamma|eta|alpha_inv|gamma|beta|0
    fp2_mul_8x1x1w(out, &t4, &t5);                   // out = L
}

// SQIsign-on-ARM Algorithm 13 dataflow, adapted to the RADIX-51 AVX-512
// layout.  The two four-coordinate theta points share each M8/S8 layer.
// INPUT  add_u/add_v/add_w : logical lanes point0.E1, point0.E2,
//                            point1.E1, point1.E2 in 4x2x1w form.
// INPUT  yyxx : channels 7..0 = y0 | y0 | x0 | x0 | y1 | y1 | x1 | x1.
// INPUT  N    : change-of-basis columns duplicated for both evaluated points.
// OUTPUT out  : channels 7..0 = out0.x | out0.y | out0.z | out0.t |
//                                      out1.x | out1.y | out1.z | out1.t.
void
gluing_eval_components_sqisign_2x(theta_point_2x51_t *out,
                                  const fp8_t *add_u,
                                  const fp8_t *add_v,
                                  const fp8_t *add_w,
                                  const vfp2_t *yyxx,
                                  const vfp2_t N[THETA_MATRIX_COLUMNS])
{
    fp8_t add_p;
    vfp2_t op0, op1, p0, p1, U, V, NU, NV;
    theta_point_2x51_t T;
    __m512i lane;
    const __m512i e1_re = VSET(6, 6, 6, 6, 2, 2, 2, 2);
    const __m512i e1_im = VSET(7, 7, 7, 7, 3, 3, 3, 3);
    const __m512i e2_re = VSET(4, 4, 4, 4, 0, 0, 0, 0);
    const __m512i e2_im = VSET(5, 5, 5, 5, 1, 1, 1, 1);
    const __m512i swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i pair_diff_idx = VSET(7, 7, 5, 5, 3, 3, 1, 1);
    const __m512i cdab = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i coord_diff_idx = VSET(7, 6, 7, 6, 3, 2, 3, 2);

    // p0 = u1*u2 | v1*v2 | u1*w2 | w1*u2 for both evaluated points.
    for (int i = 0; i < FP51_LIMBS; i++) {
        op0.re.limb[i] = VPERMV(e1_re, add_u->limb[i]);
        lane = VPERMV(e1_re, add_v->limb[i]);
        op0.re.limb[i] = VMBLEND(0x44, op0.re.limb[i], lane);
        lane = VPERMV(e1_re, add_w->limb[i]);
        op0.re.limb[i] = VMBLEND(0x11, op0.re.limb[i], lane);
        op0.im.limb[i] = VPERMV(e1_im, add_u->limb[i]);
        lane = VPERMV(e1_im, add_v->limb[i]);
        op0.im.limb[i] = VMBLEND(0x44, op0.im.limb[i], lane);
        lane = VPERMV(e1_im, add_w->limb[i]);
        op0.im.limb[i] = VMBLEND(0x11, op0.im.limb[i], lane);

        op1.re.limb[i] = VPERMV(e2_re, add_u->limb[i]);
        lane = VPERMV(e2_re, add_v->limb[i]);
        op1.re.limb[i] = VMBLEND(0x44, op1.re.limb[i], lane);
        lane = VPERMV(e2_re, add_w->limb[i]);
        op1.re.limb[i] = VMBLEND(0x22, op1.re.limb[i], lane);
        op1.im.limb[i] = VPERMV(e2_im, add_u->limb[i]);
        lane = VPERMV(e2_im, add_v->limb[i]);
        op1.im.limb[i] = VMBLEND(0x44, op1.im.limb[i], lane);
        lane = VPERMV(e2_im, add_w->limb[i]);
        op1.im.limb[i] = VMBLEND(0x22, op1.im.limb[i], lane);
    }
    fp2_mul_8x1x1w(&p0, &op0, &op1);

    // p1 = w1*w2 | (u1+v1)*(u2+v2) | v1*w2 | w1*v2 for both points.
    mp_add8x1w(&add_p, add_u, add_v); // [4p], immediately multiplied
    for (int i = 0; i < FP51_LIMBS; i++) {
        op0.re.limb[i] = VPERMV(e1_re, add_w->limb[i]);
        lane = VPERMV(e1_re, add_p.limb[i]);
        op0.re.limb[i] = VMBLEND(0x44, op0.re.limb[i], lane);
        lane = VPERMV(e1_re, add_v->limb[i]);
        op0.re.limb[i] = VMBLEND(0x22, op0.re.limb[i], lane);
        op0.im.limb[i] = VPERMV(e1_im, add_w->limb[i]);
        lane = VPERMV(e1_im, add_p.limb[i]);
        op0.im.limb[i] = VMBLEND(0x44, op0.im.limb[i], lane);
        lane = VPERMV(e1_im, add_v->limb[i]);
        op0.im.limb[i] = VMBLEND(0x22, op0.im.limb[i], lane);

        op1.re.limb[i] = VPERMV(e2_re, add_w->limb[i]);
        lane = VPERMV(e2_re, add_p.limb[i]);
        op1.re.limb[i] = VMBLEND(0x44, op1.re.limb[i], lane);
        lane = VPERMV(e2_re, add_v->limb[i]);
        op1.re.limb[i] = VMBLEND(0x11, op1.re.limb[i], lane);
        op1.im.limb[i] = VPERMV(e2_im, add_w->limb[i]);
        lane = VPERMV(e2_im, add_p.limb[i]);
        op1.im.limb[i] = VMBLEND(0x44, op1.im.limb[i], lane);
        lane = VPERMV(e2_im, add_v->limb[i]);
        op1.im.limb[i] = VMBLEND(0x11, op1.im.limb[i], lane);
    }
    fp2_mul_8x1x1w(&p1, &op0, &op1);

    // U = (u1*u2+v1*v2, u1*w2, w1*u2, w1*w2), below 4p.
    gluing_broadcast_product_coord_2x(&op0, &p0, 0);
    gluing_broadcast_product_coord_2x(&op1, &p0, 1);
    mp2_add_8x1x1w(&op1, &op0, &op1);             // U.x [4p], repeated.
    U = op1;
    gluing_broadcast_product_coord_2x(&op0, &p0, 2);
    for (int i = 0; i < FP51_LIMBS; i++) {
        U.re.limb[i] = VMBLEND(0x44, U.re.limb[i], op0.re.limb[i]);
        U.im.limb[i] = VMBLEND(0x44, U.im.limb[i], op0.im.limb[i]);
    }
    gluing_broadcast_product_coord_2x(&op0, &p0, 3);
    for (int i = 0; i < FP51_LIMBS; i++) {
        U.re.limb[i] = VMBLEND(0x22, U.re.limb[i], op0.re.limb[i]);
        U.im.limb[i] = VMBLEND(0x22, U.im.limb[i], op0.im.limb[i]);
    }
    gluing_broadcast_product_coord_2x(&op0, &p1, 0);
    for (int i = 0; i < FP51_LIMBS; i++) {
        U.re.limb[i] = VMBLEND(0x11, U.re.limb[i], op0.re.limb[i]);
        U.im.limb[i] = VMBLEND(0x11, U.im.limb[i], op0.im.limb[i]);
    }

    // V = (v1*u2+u1*v2, v1*w2, w1*v2, 0), below 6p.
    gluing_broadcast_product_coord_2x(&op0, &p1, 1);
    mp2_subadd4p_8x1x1w(&V, &op0, &op1);             // V.x [6p], repeated.
    gluing_broadcast_product_coord_2x(&op0, &p1, 2);
    for (int i = 0; i < FP51_LIMBS; i++) {
        V.re.limb[i] = VMBLEND(0x44, V.re.limb[i], op0.re.limb[i]);
        V.im.limb[i] = VMBLEND(0x44, V.im.limb[i], op0.im.limb[i]);
    }
    gluing_broadcast_product_coord_2x(&op0, &p1, 3);
    for (int i = 0; i < FP51_LIMBS; i++) {
        V.re.limb[i] = VMBLEND(0x22, V.re.limb[i], op0.re.limb[i]);
        V.im.limb[i] = VMBLEND(0x22, V.im.limb[i], op0.im.limb[i]);
        V.re.limb[i] = VMBLEND(0x11, V.re.limb[i], VZERO);
        V.im.limb[i] = VMBLEND(0x11, V.im.limb[i], VZERO);
    }

    // V < 6p and change-of-basis N < 2p: |real product| < 12p^2,
    // imaginary product < 24p^2 < pR. M8 therefore still returns <2p.

    // NU = N*U.  Four column products are full M8 operations; the lazy sum
    // remains below 8p, which S8 accepts directly.
    gluing_broadcast_product_coord_2x(&op0, &U, 0);
    fp2_mul_8x1x1w(&p0, &op0, &N[0]);
    gluing_broadcast_product_coord_2x(&op0, &U, 1);
    fp2_mul_8x1x1w(&p1, &op0, &N[1]);
    mp2_add_8x1x1w(&p0, &p0, &p1);
    gluing_broadcast_product_coord_2x(&op0, &U, 2);
    fp2_mul_8x1x1w(&p1, &op0, &N[2]);
    mp2_add_8x1x1w(&p0, &p0, &p1);
    gluing_broadcast_product_coord_2x(&op0, &U, 3);
    fp2_mul_8x1x1w(&p1, &op0, &N[3]);
    mp2_add_8x1x1w(&NU, &p0, &p1);

    // NV = N*V.  The official apply_isomorphism_vec_2 skips V.t == 0,
    // so only three column products are needed (Algorithm 13, lines 11/15).
    gluing_broadcast_product_coord_2x(&op0, &V, 0);
    fp2_mul_8x1x1w(&p0, &op0, &N[0]);
    gluing_broadcast_product_coord_2x(&op0, &V, 1);
    fp2_mul_8x1x1w(&p1, &op0, &N[1]);
    mp2_add_8x1x1w(&p0, &p0, &p1);
    gluing_broadcast_product_coord_2x(&op0, &V, 2);
    fp2_mul_8x1x1w(&p1, &op0, &N[2]);
    mp2_add_8x1x1w(&NV, &p0, &p1);            // NV [6p]

    fp2_sqr_8x1x1w(&NU, &NU);
    fp2_sqr_8x1x1w(&NV, &NV);
    fp2_sub_8x1x1w(&T.c, &NU, &NV);                   // T = S(N*U)-S(N*V).

    // T = H4x2(T), without cross-talk between the evaluated points.
    for (int i = 0; i < FP51_LIMBS; i++) {
        op0.re.limb[i] = VPERMV(swap, T.c.re.limb[i]);
        op0.im.limb[i] = VPERMV(swap, T.c.im.limb[i]);
    }
    fp2_add_8x1x1w(&op1, &T.c, &op0);
    fp2_sub_8x1x1w(&p0, &T.c, &op0);
    for (int i = 0; i < FP51_LIMBS; i++) {
        p1.re.limb[i] = VPERMV(pair_diff_idx, p0.re.limb[i]);
        p1.im.limb[i] = VPERMV(pair_diff_idx, p0.im.limb[i]);
        T.c.re.limb[i] = VMBLEND(0x55, op1.re.limb[i], p1.re.limb[i]);
        T.c.im.limb[i] = VMBLEND(0x55, op1.im.limb[i], p1.im.limb[i]);
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        op0.re.limb[i] = VPERMV(cdab, T.c.re.limb[i]);
        op0.im.limb[i] = VPERMV(cdab, T.c.im.limb[i]);
    }
    mp2_add_8x1x1w(&op1, &T.c, &op0);
    mp2_subadd2p_8x1x1w(&p0, &T.c, &op0);
    for (int i = 0; i < FP51_LIMBS; i++) {
        p1.re.limb[i] = VPERMV(coord_diff_idx, p0.re.limb[i]);
        p1.im.limb[i] = VPERMV(coord_diff_idx, p0.im.limb[i]);
        T.c.re.limb[i] = VMBLEND(0x33, op1.re.limb[i], p1.re.limb[i]);
        T.c.im.limb[i] = VMBLEND(0x33, op1.im.limb[i], p1.im.limb[i]);
    }

    fp2_mul_8x1x1w(&T.c, &T.c, yyxx);

    // out = H4x2(T), retaining the packed two-point output boundary.
    for (int i = 0; i < FP51_LIMBS; i++) {
        op0.re.limb[i] = VPERMV(swap, T.c.re.limb[i]);
        op0.im.limb[i] = VPERMV(swap, T.c.im.limb[i]);
    }
    mp2_add_8x1x1w(&op1, &T.c, &op0);
    mp2_subadd2p_8x1x1w(&p0, &T.c, &op0);
    for (int i = 0; i < FP51_LIMBS; i++) {
        p1.re.limb[i] = VPERMV(pair_diff_idx, p0.re.limb[i]);
        p1.im.limb[i] = VPERMV(pair_diff_idx, p0.im.limb[i]);
        T.c.re.limb[i] = VMBLEND(0x55, op1.re.limb[i], p1.re.limb[i]);
        T.c.im.limb[i] = VMBLEND(0x55, op1.im.limb[i], p1.im.limb[i]);
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        op0.re.limb[i] = VPERMV(cdab, T.c.re.limb[i]);
        op0.im.limb[i] = VPERMV(cdab, T.c.im.limb[i]);
    }
    mp2_add_8x1x1w(&op1, &T.c, &op0);
    mp2_subadd4p_8x1x1w(&p0, &T.c, &op0);
    for (int i = 0; i < FP51_LIMBS; i++) {
        p1.re.limb[i] = VPERMV(coord_diff_idx, p0.re.limb[i]);
        p1.im.limb[i] = VPERMV(coord_diff_idx, p0.im.limb[i]);
        out->c.re.limb[i] = VMBLEND(0x33, op1.re.limb[i], p1.re.limb[i]);
        out->c.im.limb[i] = VMBLEND(0x33, op1.im.limb[i], p1.im.limb[i]);
    }

    // H4: [2p] -> [4p] -> [8p]; preserve the [2p] output boundary.
    fp_condsub_8x1w(&out->c.re, &out->c.re, P51_X4);
    fp_condsub_8x1w(&out->c.re, &out->c.re, P51_X2);
    fp_condsub_8x1w(&out->c.im, &out->c.im, P51_X4);
    fp_condsub_8x1w(&out->c.im, &out->c.im, P51_X2);
}

// INPUT  add_u/add_v/add_w : 4x2x1w ADDComponents outputs with logical lanes
//   lane0 = point0.E1, lane1 = point0.E2, lane2 = point1.E1, lane3 = point1.E2.
// INPUT  yyxx : channels 7..0 = y0 | y0 | x0 | x0 | y1 | y1 | x1 | x1.
// INPUT  N    : change-of-basis columns for both points.
// OUTPUT out  : channels 7..0 = out0.x | out0.y | out0.z | out0.t | out1.x | out1.y | out1.z | out1.t.
void
gluing_eval_components_2x(theta_point_2x51_t *out,
                          const fp8_t *add_u,
                          const fp8_t *add_v,
                          const fp8_t *add_w,
                          const vfp2_t *yyxx,
                          const vfp2_t N[THETA_MATRIX_COLUMNS])
{
    vfp2_t Pp[THETA_PRODUCT_2X_WORDS], Pm[THETA_PRODUCT_2X_WORDS];
    theta_point_2x51_t Up, Um, T;
    fp8_t add_p, add_m;
    vfp2_t t1, t2, pair, sum, diff, diff_aligned;
    const __m512i idx13_re = VSET(6, 6, 6, 6, 2, 2, 2, 2);
    const __m512i idx13_im = VSET(7, 7, 7, 7, 3, 3, 3, 3);
    const __m512i idx24_re = VSET(4, 4, 4, 4, 0, 0, 0, 0);
    const __m512i idx24_im = VSET(5, 5, 5, 5, 1, 1, 1, 1);
    const __m512i swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i pair_diff_idx = VSET(7, 7, 5, 5, 3, 3, 1, 1);
    const __m512i cdab = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i coord_diff_idx = VSET(7, 6, 7, 6, 3, 2, 3, 2);

    mp_add8x1w(&add_p, add_u, add_v); // [4p], immediately multiplied            // add_p = u+v for E1/E2 lanes.
    mp_subadd8x1w(&add_m, add_u, add_v, P51_X2); // [4p], immediately multiplied            // add_m = u-v for E1/E2 lanes.

    for (int i = 0; i < FP51_LIMBS; i++) {
        // Pp.left = u1+v1 | u1+v1 | w1 | w1 for both evaluated points.
        t1.re.limb[i] = VPERMV(idx13_re, add_p.limb[i]);
        t1.im.limb[i] = VPERMV(idx13_im, add_p.limb[i]);
        t2.re.limb[i] = VPERMV(idx13_re, add_w->limb[i]);
        t2.im.limb[i] = VPERMV(idx13_im, add_w->limb[i]);
        Pp[THETA_PRODUCT_LEFT].re.limb[i] = VMBLEND(0x33, t1.re.limb[i], t2.re.limb[i]);
        Pp[THETA_PRODUCT_LEFT].im.limb[i] = VMBLEND(0x33, t1.im.limb[i], t2.im.limb[i]);

        // Pp.right = u2+v2 | w2 | u2+v2 | w2 for both evaluated points.
        t1.re.limb[i] = VPERMV(idx24_re, add_p.limb[i]);
        t1.im.limb[i] = VPERMV(idx24_im, add_p.limb[i]);
        t2.re.limb[i] = VPERMV(idx24_re, add_w->limb[i]);
        t2.im.limb[i] = VPERMV(idx24_im, add_w->limb[i]);
        Pp[THETA_PRODUCT_RIGHT].re.limb[i] = VMBLEND(0x55, t1.re.limb[i], t2.re.limb[i]);
        Pp[THETA_PRODUCT_RIGHT].im.limb[i] = VMBLEND(0x55, t1.im.limb[i], t2.im.limb[i]);

        // Pm.left = u1-v1 | u1-v1 | w1 | w1 for both evaluated points.
        t1.re.limb[i] = VPERMV(idx13_re, add_m.limb[i]);
        t1.im.limb[i] = VPERMV(idx13_im, add_m.limb[i]);
        t2.re.limb[i] = VPERMV(idx13_re, add_w->limb[i]);
        t2.im.limb[i] = VPERMV(idx13_im, add_w->limb[i]);
        Pm[THETA_PRODUCT_LEFT].re.limb[i] = VMBLEND(0x33, t1.re.limb[i], t2.re.limb[i]);
        Pm[THETA_PRODUCT_LEFT].im.limb[i] = VMBLEND(0x33, t1.im.limb[i], t2.im.limb[i]);

        // Pm.right = u2-v2 | w2 | u2-v2 | w2 for both evaluated points.
        t1.re.limb[i] = VPERMV(idx24_re, add_m.limb[i]);
        t1.im.limb[i] = VPERMV(idx24_im, add_m.limb[i]);
        t2.re.limb[i] = VPERMV(idx24_re, add_w->limb[i]);
        t2.im.limb[i] = VPERMV(idx24_im, add_w->limb[i]);
        Pm[THETA_PRODUCT_RIGHT].re.limb[i] = VMBLEND(0x55, t1.re.limb[i], t2.re.limb[i]);
        Pm[THETA_PRODUCT_RIGHT].im.limb[i] = VMBLEND(0x55, t1.im.limb[i], t2.im.limb[i]);
    }

    /* The two products have the same fourth coordinate w1*w2.
     * Apply the adapted column schedule with that contribution shared. */
    vfp2_t pp, pm, column, term, common;
    fp2_mul_8x1x1w(&pp, &Pp[THETA_PRODUCT_LEFT], &Pp[THETA_PRODUCT_RIGHT]);
    fp2_mul_8x1x1w(&pm, &Pm[THETA_PRODUCT_LEFT], &Pm[THETA_PRODUCT_RIGHT]);
    gluing_broadcast_product_coord_2x(&column, &pp, 0);
    fp2_mul_8x1x1w(&Up.c, &column, &N[0]);
    gluing_broadcast_product_coord_2x(&column, &pp, 1);
    fp2_mul_8x1x1w(&term, &column, &N[1]);
    mp2_add_8x1x1w(&Up.c, &Up.c, &term);
    gluing_broadcast_product_coord_2x(&column, &pp, 2);
    fp2_mul_8x1x1w(&term, &column, &N[2]);
    mp2_add_8x1x1w(&Up.c, &Up.c, &term);
    gluing_broadcast_product_coord_2x(&column, &pm, 0);
    fp2_mul_8x1x1w(&Um.c, &column, &N[0]);
    gluing_broadcast_product_coord_2x(&column, &pm, 1);
    fp2_mul_8x1x1w(&term, &column, &N[1]);
    mp2_add_8x1x1w(&Um.c, &Um.c, &term);
    gluing_broadcast_product_coord_2x(&column, &pm, 2);
    fp2_mul_8x1x1w(&term, &column, &N[2]);
    mp2_add_8x1x1w(&Um.c, &Um.c, &term);
    gluing_broadcast_product_coord_2x(&column, &pp, 3);
    fp2_mul_8x1x1w(&common, &column, &N[3]);
    mp2_add_8x1x1w(&Up.c, &Up.c, &common); // [8p] = N*(U+V)
    mp2_add_8x1x1w(&Um.c, &Um.c, &common); // [8p] = N*(U-V)
    gluing_vfp2_reduce_lt8p_to_lt4p(&Up.c);
    gluing_vfp2_reduce_lt8p_to_lt4p(&Um.c);
    fp2_mul_8x1x1w(&T.c, &Up.c, &Um.c);              // T = S(N*U)-S(N*V).

    // T = H4x2(T), with no cross-talk across the point0 | point1 boundary.
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(swap, T.c.re.limb[i]);
        pair.im.limb[i] = VPERMV(swap, T.c.im.limb[i]);
    }
    fp2_add_8x1x1w(&sum, &T.c, &pair);               // sum  = x+y | x+y | z+t | z+t per point.
    fp2_sub_8x1x1w(&diff, &T.c, &pair);              // diff = x-y | y-x | z-t | t-z per point.
    for (int i = 0; i < FP51_LIMBS; i++) {
        diff_aligned.re.limb[i] = VPERMV(pair_diff_idx, diff.re.limb[i]);
        diff_aligned.im.limb[i] = VPERMV(pair_diff_idx, diff.im.limb[i]);
        T.c.re.limb[i] = VMBLEND(0x55, sum.re.limb[i], diff_aligned.re.limb[i]);
        T.c.im.limb[i] = VMBLEND(0x55, sum.im.limb[i], diff_aligned.im.limb[i]);
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(cdab, T.c.re.limb[i]);
        pair.im.limb[i] = VPERMV(cdab, T.c.im.limb[i]);
    }
    mp2_add_8x1x1w(&sum, &T.c, &pair);           // sum [4p], consumed by yyxx mul
    mp2_subadd2p_8x1x1w(&diff, &T.c, &pair);        // diff [4p], consumed by yyxx mul
    for (int i = 0; i < FP51_LIMBS; i++) {
        diff_aligned.re.limb[i] = VPERMV(coord_diff_idx, diff.re.limb[i]);
        diff_aligned.im.limb[i] = VPERMV(coord_diff_idx, diff.im.limb[i]);
        T.c.re.limb[i] = VMBLEND(0x33, sum.re.limb[i], diff_aligned.re.limb[i]);
        T.c.im.limb[i] = VMBLEND(0x33, sum.im.limb[i], diff_aligned.im.limb[i]);
    }

    fp2_mul_8x1x1w(&T.c, &T.c, yyxx);                // T *= y|y|x|x per point.

    // out = H4x2(T), same lane-preserving theta Hadamard schedule.
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(swap, T.c.re.limb[i]);
        pair.im.limb[i] = VPERMV(swap, T.c.im.limb[i]);
    }
    mp2_add_8x1x1w(&sum, &T.c, &pair);
    mp2_subadd2p_8x1x1w(&diff, &T.c, &pair);
    for (int i = 0; i < FP51_LIMBS; i++) {
        diff_aligned.re.limb[i] = VPERMV(pair_diff_idx, diff.re.limb[i]);
        diff_aligned.im.limb[i] = VPERMV(pair_diff_idx, diff.im.limb[i]);
        T.c.re.limb[i] = VMBLEND(0x55, sum.re.limb[i], diff_aligned.re.limb[i]);
        T.c.im.limb[i] = VMBLEND(0x55, sum.im.limb[i], diff_aligned.im.limb[i]);
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(cdab, T.c.re.limb[i]);
        pair.im.limb[i] = VPERMV(cdab, T.c.im.limb[i]);
    }
    mp2_add_8x1x1w(&sum, &T.c, &pair);
    mp2_subadd4p_8x1x1w(&diff, &T.c, &pair);
    for (int i = 0; i < FP51_LIMBS; i++) {
        diff_aligned.re.limb[i] = VPERMV(coord_diff_idx, diff.re.limb[i]);
        diff_aligned.im.limb[i] = VPERMV(coord_diff_idx, diff.im.limb[i]);
        out->c.re.limb[i] = VMBLEND(0x33, sum.re.limb[i], diff_aligned.re.limb[i]);
        out->c.im.limb[i] = VMBLEND(0x33, sum.im.limb[i], diff_aligned.im.limb[i]);
    }
    // H4: <2p -> <4p -> <8p, then restore the public <2p boundary.
    gluing_vfp2_reduce_lt8p_to_lt2p(&out->c);
}

// INPUT  P*, Q*, A : already-packed four-lane Jacobian ADDComponents operands.
// INPUT  yyxx     : channels 7..0 = y0 | y0 | x0 | x0 | y1 | y1 | x1 | x1.
// INPUT  N        : change-of-basis columns for both evaluated points.
// OUTPUT out      : packed two-point theta image. No scalar pack/unpack is performed here.
void
gluing_eval_2x(theta_point_2x51_t *out,
                const fp8_t *PX,
                const fp8_t *PY,
                const fp8_t *PZ,
                const fp8_t *QX,
                const fp8_t *QY,
                const fp8_t *QZ,
                const fp8_t *A,
                const vfp2_t *yyxx,
                const vfp2_t N[THETA_MATRIX_COLUMNS])
{
    fp8_t U, V, W;

    jac_addcomponents_4x2x1w(&U, &V, &W, PX, PY, PZ, QX, QY, QZ, A);
    gluing_eval_components_2x(out, &U, &V, &W, yyxx, N);
}

// Same packed Jacobian input/output boundary as gluing_eval_2x, using the
// separate U,V schedule from SQIsign-on-ARM Algorithm 13 after ADDComponents.
void
VectorizedBatchedGluingEvalBasis(theta_point_2x51_t *out,
                       const fp8_t *PX,
                       const fp8_t *PY,
                       const fp8_t *PZ,
                       const fp8_t *QX,
                       const fp8_t *QY,
                       const fp8_t *QZ,
                       const fp8_t *A,
                       const vfp2_t *yyxx,
                       const vfp2_t N[THETA_MATRIX_COLUMNS])
{
    fp8_t U, V, W;

    jac_addcomponents_4x2x1w(&U, &V, &W, PX, PY, PZ, QX, QY, QZ, A);
    gluing_eval_components_sqisign_2x(out, &U, &V, &W, yyxx, N);
}

// INPUT  P              : ProductToTheta 2x operands, indexed by THETA_PRODUCT_*.
// INPUT  I              : channels 7..0 = I.x, I.y, I.z, I.t repeated twice.
// INPUT  N              : change-of-basis columns for ProductToTheta.
// OUTPUT out            : channels 7..0 = x0 | y0 | z0 | t0 | x1 | y1 | z1 | t1.
void
gluing_eval_special_2x(theta_point_2x51_t *out,
                       const vfp2_t P[THETA_PRODUCT_2X_WORDS],
                       const theta_point_2x51_t *I,
                       const vfp2_t N[THETA_MATRIX_COLUMNS])
{
    theta_point_2x51_t t1, t2;
    vfp2_t pair, sum, diff, diff_aligned;
    const __m512i swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i pair_diff_idx = VSET(7, 7, 5, 5, 3, 3, 1, 1);
    const __m512i cdab = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i coord_diff_idx = VSET(7, 6, 7, 6, 3, 2, 3, 2);

    gluing_product_to_theta_2x_lazy(&t1, P, N);        // t1 [8p], consumed by sqr
    fp2_sqr_8x1x1w(&t1.c, &t1.c);                     // t1 = S(t1)

    // t2 = H(t1), channels 7..0 stay x0|y0|z0|t0|x1|y1|z1|t1.
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(swap, t1.c.re.limb[i]);
        pair.im.limb[i] = VPERMV(swap, t1.c.im.limb[i]);
    }
    fp2_add_8x1x1w(&sum, &t1.c, &pair);               // sum  = x+y | x+y | z+t | z+t per point
    fp2_sub_8x1x1w(&diff, &t1.c, &pair);              // diff = x-y | y-x | z-t | t-z per point
    for (int i = 0; i < FP51_LIMBS; i++) {
        diff_aligned.re.limb[i] = VPERMV(pair_diff_idx, diff.re.limb[i]);
        diff_aligned.im.limb[i] = VPERMV(pair_diff_idx, diff.im.limb[i]);
        t2.c.re.limb[i] = VMBLEND(0x55, sum.re.limb[i], diff_aligned.re.limb[i]);
        t2.c.im.limb[i] = VMBLEND(0x55, sum.im.limb[i], diff_aligned.im.limb[i]);
    }                                                   // t2 = x+y | x-y | z+t | z-t per point
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(cdab, t2.c.re.limb[i]);
        pair.im.limb[i] = VPERMV(cdab, t2.c.im.limb[i]);
    }
    mp2_add_8x1x1w(&sum, &t2.c, &pair);           // sum [4p], consumed by frame mul
    mp2_subadd2p_8x1x1w(&diff, &t2.c, &pair);        // diff [4p], consumed by frame mul
    for (int i = 0; i < FP51_LIMBS; i++) {
        diff_aligned.re.limb[i] = VPERMV(coord_diff_idx, diff.re.limb[i]);
        diff_aligned.im.limb[i] = VPERMV(coord_diff_idx, diff.im.limb[i]);
        t2.c.re.limb[i] = VMBLEND(0x33, sum.re.limb[i], diff_aligned.re.limb[i]);
        t2.c.im.limb[i] = VMBLEND(0x33, sum.im.limb[i], diff_aligned.im.limb[i]);
    }                                                   // t2 = H(S(ProductToTheta(P, N)))

    fp2_mul_8x1x1w(&t2.c, &t2.c, &I->c);              // t2 *= alpha^-1|beta^-1|gamma^-1|0 frame

    // out = H(t2), same lane-preserving theta Hadamard schedule.
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(swap, t2.c.re.limb[i]);
        pair.im.limb[i] = VPERMV(swap, t2.c.im.limb[i]);
    }
    mp2_add_8x1x1w(&sum, &t2.c, &pair);
    mp2_subadd2p_8x1x1w(&diff, &t2.c, &pair);
    for (int i = 0; i < FP51_LIMBS; i++) {
        diff_aligned.re.limb[i] = VPERMV(pair_diff_idx, diff.re.limb[i]);
        diff_aligned.im.limb[i] = VPERMV(pair_diff_idx, diff.im.limb[i]);
        t1.c.re.limb[i] = VMBLEND(0x55, sum.re.limb[i], diff_aligned.re.limb[i]);
        t1.c.im.limb[i] = VMBLEND(0x55, sum.im.limb[i], diff_aligned.im.limb[i]);
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(cdab, t1.c.re.limb[i]);
        pair.im.limb[i] = VPERMV(cdab, t1.c.im.limb[i]);
    }
    mp2_add_8x1x1w(&sum, &t1.c, &pair);
    mp2_subadd4p_8x1x1w(&diff, &t1.c, &pair);
    for (int i = 0; i < FP51_LIMBS; i++) {
        diff_aligned.re.limb[i] = VPERMV(coord_diff_idx, diff.re.limb[i]);
        diff_aligned.im.limb[i] = VPERMV(coord_diff_idx, diff.im.limb[i]);
        out->c.re.limb[i] = VMBLEND(0x33, sum.re.limb[i], diff_aligned.re.limb[i]);
        out->c.im.limb[i] = VMBLEND(0x33, sum.im.limb[i], diff_aligned.im.limb[i]);
    }

    // H4: [2p] -> [4p] -> [8p]; preserve the [2p] output boundary.
    fp_condsub_8x1w(&out->c.re, &out->c.re, P51_X4);
    fp_condsub_8x1w(&out->c.re, &out->c.re, P51_X2);
    fp_condsub_8x1w(&out->c.im, &out->c.im, P51_X4);
    fp_condsub_8x1w(&out->c.im, &out->c.im, P51_X2);
}

// INPUT  P : four product points split into THETA_PRODUCT_4X_* registers.
//   LEFT_XY  | RIGHT_XY -> x0 | y0 | x1 | y1 | x2 | y2 | x3 | y3
//   LEFT_ZT  | RIGHT_ZT -> z0 | t0 | z1 | t1 | z2 | t2 | z3 | t3
// INPUT  N[THETA_MATRIX_XY][j] : M0j | M1j repeated for points 0..3.
// INPUT  N[THETA_MATRIX_ZT][j] : M2j | M3j repeated for points 0..3.
// OUTPUT out[THETA_4X_XY]      : X0 | Y0 | X1 | Y1 | X2 | Y2 | X3 | Y3
// OUTPUT out[THETA_4X_ZT]      : Z0 | T0 | Z1 | T1 | Z2 | T2 | Z3 | T3
void
gluing_product_to_theta_4x_lazy(vfp2_t out[THETA_POINT_4X_WORDS],
                                const vfp2_t P[THETA_PRODUCT_4X_WORDS],
                                const vfp2_t N[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS])
{
    vfp2_t xy, zt;
    vfp2_t t1, t2, t3, t4;
    const __m512i even_coord = VSET(7, 7, 5, 5, 3, 3, 1, 1);
    const __m512i odd_coord = VSET(6, 6, 4, 4, 2, 2, 0, 0);

    fp2_mul_8x1x1w(&xy, &P[THETA_PRODUCT_4X_LEFT_XY], &P[THETA_PRODUCT_4X_RIGHT_XY]);
    fp2_mul_8x1x1w(&zt, &P[THETA_PRODUCT_4X_LEFT_ZT], &P[THETA_PRODUCT_4X_RIGHT_ZT]);

    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.re.limb[i] = VPERMV(even_coord, xy.re.limb[i]);
        t1.im.limb[i] = VPERMV(even_coord, xy.im.limb[i]);
    }
    fp2_mul_8x1x1w(&t2, &t1, &N[THETA_MATRIX_XY][0]);
    fp2_mul_8x1x1w(&t3, &t1, &N[THETA_MATRIX_ZT][0]);

    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.re.limb[i] = VPERMV(odd_coord, xy.re.limb[i]);
        t1.im.limb[i] = VPERMV(odd_coord, xy.im.limb[i]);
    }
    fp2_mul_8x1x1w(&t4, &t1, &N[THETA_MATRIX_XY][1]);
    mp2_add_8x1x1w(&t2, &t2, &t4);               // t2 [4p]
    fp2_mul_8x1x1w(&t4, &t1, &N[THETA_MATRIX_ZT][1]);
    mp2_add_8x1x1w(&t3, &t3, &t4);               // t3 [4p]

    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.re.limb[i] = VPERMV(even_coord, zt.re.limb[i]);
        t1.im.limb[i] = VPERMV(even_coord, zt.im.limb[i]);
    }
    fp2_mul_8x1x1w(&t4, &t1, &N[THETA_MATRIX_XY][2]);
    mp2_add_8x1x1w(&t2, &t2, &t4);               // t2 [6p]
    fp2_mul_8x1x1w(&t4, &t1, &N[THETA_MATRIX_ZT][2]);
    mp2_add_8x1x1w(&t3, &t3, &t4);               // t3 [6p]

    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.re.limb[i] = VPERMV(odd_coord, zt.re.limb[i]);
        t1.im.limb[i] = VPERMV(odd_coord, zt.im.limb[i]);
    }
    fp2_mul_8x1x1w(&t4, &t1, &N[THETA_MATRIX_XY][3]);
    mp2_add_8x1x1w(&out[THETA_4X_XY], &t2, &t4); // out xy [8p]
    fp2_mul_8x1x1w(&t4, &t1, &N[THETA_MATRIX_ZT][3]);
    mp2_add_8x1x1w(&out[THETA_4X_ZT], &t3, &t4); // out zt [8p]
}

void
gluing_product_to_theta_4x(vfp2_t out[THETA_POINT_4X_WORDS],
                           const vfp2_t P[THETA_PRODUCT_4X_WORDS],
                           const vfp2_t N[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS])
{
    gluing_product_to_theta_4x_lazy(out, P, N);
    gluing_vfp2_reduce_lt8p_to_lt2p(&out[THETA_4X_XY]);
    gluing_vfp2_reduce_lt8p_to_lt2p(&out[THETA_4X_ZT]);
}
