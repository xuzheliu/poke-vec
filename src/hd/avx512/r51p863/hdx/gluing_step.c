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
    fp2_mul_4x2x1w(&t2, PX, &t1);       // t2 = x1*z2^2 [2p]
    fp2_mul_4x2x1w(&t3, &t0, QX);       // t3 = z1^2*x2 [2p]

    fp2_mul_4x2x1w(&t4, PY, QZ);        // t4 = y1*z2 [2p]
    fp2_mul_4x2x1w(&t4, &t4, &t1);      // t4 = y1*z2^3 [2p]
    fp2_mul_4x2x1w(&t5, PZ, QY);        // t5 = z1*y2 [2p]
    fp2_mul_4x2x1w(&t5, &t5, &t0);      // t5 = z1^3*y2 [2p]

    fp2_mul_4x2x1w(&t0, &t0, &t1);      // t0 = (z1*z2)^2 [2p]
    fp2_mul_4x2x1w(&t6, &t4, &t5);      // t6 = (z1*z2)^3*y1*y2 [2p]
    mp_add8x1w(V, &t6, &t6);    // V  = 2*(z1*z2)^3*y1*y2 [4p]
    fp_condsub_8x1w(V, V, P51_X2);              // V [2p]

    fp2_sqr2p_4x2x1w(&t4, &t4);           // t4 = y1^2*z2^6 [2p]
    fp2_sqr2p_4x2x1w(&t5, &t5);           // t5 = z1^6*y2^2 [2p]
    mp_add8x1w(&t4, &t4, &t5);  // t4 = z1^6*y2^2 + y1^2*z2^6 [4p]
    fp_condsub_8x1w(&t4, &t4, P51_X2);          // t4 [2p]
    mp_add8x1w(&t5, &t2, &t3);  // t5 = x1*z2^2 + z1^2*x2 <4p.
    mp_subadd8x1w(&t6, &t2, &t3, P51_X2); // lambda <4p.
    fp2_sqr4p_4x2x1w(&t6, &t6); // lambda^2: re<2.304p, im<2.159p.

    fp2_mul_4x2x1w(&t1, A, &t0);        // t1 = A*(z1*z2)^2 [2p]
    mp_add8x1w(&t1, &t5, &t1);  // gamma <6p.
    /* 6*(2+68/(R/p)) <26.775<R/p: the product's imaginary numerator
     * stays below pR, so both output components return below 2p. */
    fp2_mul_4x2x1w(&t1, &t1, &t6);      // t1 = gamma*lambda^2 [2p]
    mp_subadd8x1w(U, &t4, &t1, P51_X2);  // U  = t4 - gamma*lambda^2 [4p]
    fp_condsub_8x1w(U, U, P51_X2);              // U [2p]
    fp2_mul_4x2x1w(W, &t6, &t0);        // W  = (z1*z2)^2*lambda^2 [2p]
}



// INPUT  K8X/K8Z, A24/C24 : packed 8-torsion x-only points and curve constants.
// OUTPUT out: columns of the 2x matrix, lanes 7..0 = M0j|M1j|M2j|M3j twice.
// Fully carried Montgomery components: row 0 <3p, rows 1..3 <2p.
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
    fp8_t a4, b4, acc4;
    vfp2_t p0, p1, p0_pair, detv;
    vfp2_t q0_l, q0_r, q0, q1_l, q1_r, q1, diff, neg_q0, neg_q1, zv;
    vfp2_t term0, term1, term2, acc, pair;
    fp2_vec_t M00[4], M01[4], M10[4], M11[4];
    vfp2_t row1;
    const __m512i adj = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i first_row_terms = VSET(15, 7, 13, 5, 11, 3, 9, 1);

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
    mp2_subadd2p_8x1x1w(&detv, &p0, &p0_pair);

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
    mp2_add_8x1x1w(&term2, &term2, &pair);
    /* term2 lanes 7..0 = t001|t001|t101|t101|t002|t002|t102|t102, <4p.
     * Interleave re/im directly; logical products are t001*t002, t001*t102,
     * t101*t002, t101*t102. Each physical lane pair is (re,im), low to high. */
    {
        const __m512i left = VSET(15, 7, 15, 7, 13, 5, 13, 5);
        const __m512i right = VSET(11, 3, 9, 1, 11, 3, 9, 1);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a4.limb[i] = _mm512_permutex2var_epi64(term2.re.limb[i], left, term2.im.limb[i]);
            b4.limb[i] = _mm512_permutex2var_epi64(term2.re.limb[i], right, term2.im.limb[i]);
        }
    }
    fp2_mul_4x2x1w(&acc4, &a4, &b4); // 4p x 4p; natural output, carried.

    // Fold the remaining two 4-product groups into one M8. Keep the pair
    // sums raw until all row-0 terms have been accumulated.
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
    mp2_add_8x1x1w(&term2, &term2, &pair);
    /* Row 0 = acc4 + raw paired sums + (1,0,0,0): re<7p, im<9p.
     * Add Montgomery one only in physical lane 6, then carry once.
     * The next row products require row 0 <3p: subtract 4p, then 2p. */
    {
        __m512i c = VZERO, t;
        for (int i = 0; i < FP51_LIMBS; i++) {
            t = _mm512_permutex2var_epi64(term2.re.limb[i], first_row_terms, term2.im.limb[i]);
            t = VADD(VADD(acc4.limb[i], t), VSET(0, ONE_51[i], 0, 0, 0, 0, 0, 0));
            t = VADD(t, c);
            acc4.limb[i] = VAND(t, FP51_VEC_MASK);  c = VSHR(t, FP51_RADIX);
        }
    }
    fp_condsub_8x1w(&acc4, &acc4, P51_X4);
    fp_condsub_8x1w(&acc4, &acc4, P51_X2); // Row 0 <3p.
    {
        const __m512i re = VSET(6, 4, 2, 0, 0, 0, 0, 0);
        const __m512i im = VSET(7, 5, 3, 1, 0, 0, 0, 0);
        for (int i = 0; i < FP51_LIMBS; i++) {
            acc.re.limb[i] = _mm512_maskz_permutexvar_epi64(0xF0, re, acc4.limb[i]);
            acc.im.limb[i] = _mm512_maskz_permutexvar_epi64(0xF0, im, acc4.limb[i]);
        }
    }
    // Store row 0 directly in N[col] = M0j|M1j|M2j|M3j, duplicated.
    for (int col = 0; col < THETA_MATRIX_COLUMNS; col++) {
        const __m512i index = VSET1(7 - col);
        for (int i = 0; i < FP51_LIMBS; i++) {
            out[col].re.limb[i] = VPERMV(index, acc.re.limb[i]);
            out[col].im.limb[i] = VPERMV(index, acc.im.limb[i]);
        }
    }

    // Row 1: translation action on row 0, <4p * <3p -> <2p products.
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
    mp2_add_8x1x1w(&term2, &term2, &pair);
    fp_condsub_8x1w(&term2.re, &term2.re, P51_X2);
    fp_condsub_8x1w(&term2.im, &term2.im, P51_X2);
    row1 = term2;
    // Store row 1 directly in N[col] = M0j|M1j|M2j|M3j, duplicated.
    for (int col = 0; col < THETA_MATRIX_COLUMNS; col++) {
        const __m512i index = VSET1(7 - 2 * col);
        for (int i = 0; i < FP51_LIMBS; i++) {
            out[col].re.limb[i] = VMBLEND(0x44, out[col].re.limb[i], VPERMV(index, term2.re.limb[i]));
            out[col].im.limb[i] = VMBLEND(0x44, out[col].im.limb[i], VPERMV(index, term2.im.limb[i]));
        }
    }

    // Row 2: translation action on row 0, <4p * <3p -> <2p products.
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
    mp2_add_8x1x1w(&term2, &term2, &pair);
    fp_condsub_8x1w(&term2.re, &term2.re, P51_X2);
    fp_condsub_8x1w(&term2.im, &term2.im, P51_X2);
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
    mp2_add_8x1x1w(&term2, &term2, &pair);
    fp_condsub_8x1w(&term2.re, &term2.re, P51_X2);
    fp_condsub_8x1w(&term2.im, &term2.im, P51_X2);
    // Store row 3 directly in N[col] = M0j|M1j|M2j|M3j, duplicated.
    for (int col = 0; col < THETA_MATRIX_COLUMNS; col++) {
        const __m512i index = VSET1(7 - 2 * col);
        for (int i = 0; i < FP51_LIMBS; i++) {
            out[col].re.limb[i] = VMBLEND(0x11, out[col].re.limb[i], VPERMV(index, term2.re.limb[i]));
            out[col].im.limb[i] = VMBLEND(0x11, out[col].im.limb[i], VPERMV(index, term2.im.limb[i]));
        }
    }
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
    const __m512i op_a = VSET(7, 6, 7, 5, 6, 7, 6, 0);
    const __m512i op_b = VSET(3, 3, 1, 3, 1, 1, 3, 0);

    memset(&t0, 0, sizeof(t0));

    {
        vfp2_t product, coord, acc, term;

        fp2_mul_8x1x1w(&product, &P[THETA_PRODUCT_LEFT], &P[THETA_PRODUCT_RIGHT]); // product = x|y|z|t [2p]

        // t1.c = N * (x1*x2, x1*z2, z1*x2, z1*z2), carried <8p.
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
        mp2_add_8x1x1w(&t1.c, &acc, &term); // t1.c [8p], consumed by the following square
    }
    fp2_sqr_8x1x1w(&t2, &t1.c);                      // t2 = S8(t1)
    /* Contract at the following H/subtraction boundary. */
    fp_condsub_8x1w(&t2.re, &t2.re, P51_X4);
    fp_condsub_8x1w(&t2.im, &t2.im, P51_X4);
    fp_condsub_8x1w(&t2.re, &t2.re, P51_X2);
    fp_condsub_8x1w(&t2.im, &t2.im, P51_X2);

    theta_hadamard_2x(&t3, &t2);
    /* Both final factors use the H4 result; contract to <4p once. */
    fp_condsub_8x1w(&t3.re, &t3.re, P51_X4);
    fp_condsub_8x1w(&t3.im, &t3.im, P51_X4);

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
    fp_condsub_8x1w(&out->im, &out->im, P51_X2); // Frame and initial H consumers require <2p.
}

// Two theta points share each M8/S8 layer.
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

    // V = (v1*u2+u1*v2, v1*w2, w1*v2, 0), below 7p.
    gluing_broadcast_product_coord_2x(&op0, &p1, 1);
    mp2_subadd4p_8x1x1w(&V, &op0, &op1);             // V.x <7p, repeated; the subtrahend remains <4p.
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

    // V <7p; N row 0 <3p and rows 1..3 <2p, so AB<=21<=24.
    // Signed real reduction and the imaginary output correction retain <2p.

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

    // NV = N*V; V.t=0 leaves three column products.
    gluing_broadcast_product_coord_2x(&op0, &V, 0);
    fp2_mul_8x1x1w(&p0, &op0, &N[0]);
    fp_condsub_8x1w(&p0.im, &p0.im, P51_X2); // Keep the three-column sum below 6p.
    gluing_broadcast_product_coord_2x(&op0, &V, 1);
    fp2_mul_8x1x1w(&p1, &op0, &N[1]);
    mp2_add_8x1x1w(&p0, &p0, &p1);
    gluing_broadcast_product_coord_2x(&op0, &V, 2);
    fp2_mul_8x1x1w(&p1, &op0, &N[2]);
    mp2_add_8x1x1w(&NV, &p0, &p1);            // NV [6p]

    fp2_sqr_8x1x1w(&NU, &NU);
    /* Contract at the following H/subtraction boundary. */
    fp_condsub_8x1w(&NU.re, &NU.re, P51_X4);
    fp_condsub_8x1w(&NU.im, &NU.im, P51_X4);
    fp_condsub_8x1w(&NU.re, &NU.re, P51_X2);
    fp_condsub_8x1w(&NU.im, &NU.im, P51_X2);
    fp2_sqr_8x1x1w(&NV, &NV);
    /* Contract at the following H/subtraction boundary. */
    fp_condsub_8x1w(&NV.re, &NV.re, P51_X4);
    fp_condsub_8x1w(&NV.im, &NV.im, P51_X4);
    fp_condsub_8x1w(&NV.re, &NV.re, P51_X2);
    fp_condsub_8x1w(&NV.im, &NV.im, P51_X2);
    mp2_subadd2p_8x1x1w(&T.c, &NU, &NV);                   // T = S(N*U)-S(N*V).
    fp_condsub_8x1w(&T.c.re, &T.c.re, P51_X2);
    fp_condsub_8x1w(&T.c.im, &T.c.im, P51_X2);

    // T = H4x2(T), without cross-talk between the evaluated points.
    for (int i = 0; i < FP51_LIMBS; i++) {
        op0.re.limb[i] = VPERMV(swap, T.c.re.limb[i]);
        op0.im.limb[i] = VPERMV(swap, T.c.im.limb[i]);
    }
    mp2_add_8x1x1w(&op1, &T.c, &op0);
    fp_condsub_8x1w(&op1.re, &op1.re, P51_X2);
    fp_condsub_8x1w(&op1.im, &op1.im, P51_X2);
    mp2_subadd2p_8x1x1w(&p0, &T.c, &op0);
    fp_condsub_8x1w(&p0.re, &p0.re, P51_X2);
    fp_condsub_8x1w(&p0.im, &p0.im, P51_X2);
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

    // H4: [2p] -> [4p] -> [8p]. Same <8p output boundary as
    // gluing_eval_components_2x; the following theta square consumes it.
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
    vfp2_t t1, t2;
    const __m512i idx13_re = VSET(6, 6, 6, 6, 2, 2, 2, 2);
    const __m512i idx13_im = VSET(7, 7, 7, 7, 3, 3, 3, 3);
    const __m512i idx24_re = VSET(4, 4, 4, 4, 0, 0, 0, 0);
    const __m512i idx24_im = VSET(5, 5, 5, 5, 1, 1, 1, 1);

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
    /* The 4x4 products may have im<3p. Each following column product
     * is at most 3x3, returns <2p, and keeps the four-term sums <8p. */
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
    // Carried components <8p -> <4p before the next product.
    fp_condsub_8x1w(&Up.c.re, &Up.c.re, P51_X4);
    fp_condsub_8x1w(&Up.c.im, &Up.c.im, P51_X4);
    fp_condsub_8x1w(&Um.c.re, &Um.c.re, P51_X4);
    fp_condsub_8x1w(&Um.c.im, &Um.c.im, P51_X4);
    fp2_mul_8x1x1w(&T.c, &Up.c, &Um.c);              // T = S(N*U)-S(N*V).
    fp_condsub_8x1w(&T.c.im, &T.c.im, P51_X2); // H4 uses <2p inputs.

    theta_hadamard_2x(&T.c, &T.c);                // H4(T) [8p]

    fp2_mul_8x1x1w(&T.c, &T.c, yyxx);                // T *= y|y|x|x per point.
    fp_condsub_8x1w(&T.c.im, &T.c.im, P51_X2); // 8x2 product, then H4.

    theta_hadamard_2x(&out->c, &T.c);

    // The following theta S8 consumes this carried <8p image directly.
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

// ADDComponents followed by S(N*U)-S(N*V).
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

    {
        vfp2_t product, coord, acc, term;

        fp2_mul_8x1x1w(&product, &P[THETA_PRODUCT_LEFT], &P[THETA_PRODUCT_RIGHT]); // product = x|y|z|t [2p]

        // t1.c = N * (x1*x2, x1*z2, z1*x2, z1*z2), carried <8p.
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
        mp2_add_8x1x1w(&t1.c, &acc, &term); // t1.c [8p], consumed by the following square
    }
    fp2_sqr_8x1x1w(&t1.c, &t1.c);                     // t1 = S(t1)
    /* Contract at the following H/subtraction boundary. */
    fp_condsub_8x1w(&t1.c.re, &t1.c.re, P51_X4);
    fp_condsub_8x1w(&t1.c.im, &t1.c.im, P51_X4);
    fp_condsub_8x1w(&t1.c.re, &t1.c.re, P51_X2);
    fp_condsub_8x1w(&t1.c.im, &t1.c.im, P51_X2);

    theta_hadamard_2x(&t2.c, &t1.c);              // H(S(ProductToTheta(P,N))) [8p]

    fp2_mul_8x1x1w(&t2.c, &t2.c, &I->c);              // t2 *= alpha^-1|beta^-1|gamma^-1|0 frame
    fp_condsub_8x1w(&t2.c.im, &t2.c.im, P51_X2); // I<2p; H4 consumes the 8x2 product below 2p.

    theta_hadamard_2x(&out->c, &t2.c);

    // The following theta S8 consumes this carried <8p image directly.
}

/* SQIsign-on-ARM, Algorithm 10.
 * Four elliptic-curve points fill the eight Fp2 slots. The RADIX-51
 * range corrections are shared by the three POKE parameter sets.
 * P431/P648 keep linear intermediates below 8p: the second square takes
 * <6p and the last product takes at most 6p by 8p. Since R/p>38309,
 * these products and the 12p-biased squares return <2p directly.
 * P863 doubles the first S2 result without reduction. Its second S4
 * consumes components below 2.652p and still returns <2p naturally;
 * each multiplication has bounds at most 2p by 4p.
 * Output coordinates have carried limbs and are below 2p.
 */
static void
gluing_dblw(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz)
{
    vfp2_t t0, t1, t2, t3, t4, t5, a, b, d, xz;
    vfp2_t result_xy, result_tz;
    // Fp2 slots: xy[0] | xy[2] | tz[1] | tz[3] | xy[4] | xy[6] | tz[5] | tz[7].
    {
        const __m512i idx = VSET(7, 5, 14, 12, 3, 1, 10, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            xz.re.limb[i] = _mm512_permutex2var_epi64(xy->re.limb[i], idx, tz->re.limb[i]);
            xz.im.limb[i] = _mm512_permutex2var_epi64(xy->im.limb[i], idx, tz->im.limb[i]);
        }
    }
    // Preserve (X,Z)=(0,0) independently for all four points.
    /* Carried inputs are <2p, so each zero component is exactly 0 or p. */
    __m512i re0 = VZERO, im0 = VZERO, rep = VZERO, imp = VZERO;
    for (int i = 0; i < FP51_LIMBS; i++) {
        re0 = VOR(re0, xz.re.limb[i]);
        im0 = VOR(im0, xz.im.limb[i]);
        rep = VOR(rep, VXOR(xz.re.limb[i], VSET1(P51[i])));
        imp = VOR(imp, VXOR(xz.im.limb[i], VSET1(P51[i])));
    }
    const unsigned z = (_mm512_cmpeq_epi64_mask(re0, VZERO) |
                        _mm512_cmpeq_epi64_mask(rep, VZERO)) &
                       (_mm512_cmpeq_epi64_mask(im0, VZERO) |
                        _mm512_cmpeq_epi64_mask(imp, VZERO));
    const unsigned m0 = 0u - ((z & 0xa0u) == 0xa0u);
    const unsigned m1 = 0u - ((z & 0x50u) == 0x50u);
    const unsigned m2 = 0u - ((z & 0x0au) == 0x0au);
    const unsigned m3 = 0u - ((z & 0x05u) == 0x05u);
    const __mmask8 xmask = (m0 & 0x80u) | (m1 & 0x20u) | (m2 & 0x08u) | (m3 & 0x02u);
    const __mmask8 zmask = (m0 & 0x40u) | (m1 & 0x10u) | (m2 & 0x04u) | (m3 & 0x01u);

#if FP51_LIMBS == 17
    fp2_sqr2p_8x1x1w(&t0, xy);                          /* 1: X^2,Y^2 */
#else
    fp2_sqr_8x1x1w(&t0, xy);                          /* 1: X^2,Y^2 */
#endif
    mp_add8x1w(&t1.re, &t0.re, &t0.re);
    mp_add8x1w(&t1.im, &t0.im, &t0.im);                         /* 2: 2X^2,2Y^2 */
    /* V: S2<(1.326,1.290)p, so t1<(2.652,2.580)p. */
    // Fp2 slots: tz[0] | t1[1] | tz[2] | t1[3] | tz[4] | t1[5] | tz[6] | t1[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(tz->re.limb[i], idx, t1.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(tz->im.limb[i], idx, t1.im.limb[i]);
        }
    }
    mp_add8x1w(&t2.re, &t1.re, &a.re);
    mp_add8x1w(&t2.im, &t1.im, &a.im);                          /* 3: 2X^2+T,4Y^2 */
#if FP51_LIMBS == 17
    /* X: 2Sx+T -> <2.652p; Y: 4Sy -> <3.304p. */
    fp_condsub_8x1w(&t2.re, &t2.re, P51_X2);
    fp_condsub_8x1w(&t2.im, &t2.im, P51_X2);
#endif
    // Fp2 slots: t2[1] | tz[1] | t2[3] | tz[3] | t2[5] | tz[5] | t2[7] | tz[7].
    {
        const __m512i idx = VSET(6, 14, 4, 12, 2, 10, 0, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t2.re.limb[i], idx, tz->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t2.im.limb[i], idx, tz->im.limb[i]);
        }
    }
    fp2_mul_8x1x1w(&t3, &a, xy);                      /* 4: d=4XY^2,YZ */
    d = t3;
    // Fp2 slots: t0[0] | t3[1] | t0[2] | t3[3] | t0[4] | t3[5] | t0[6] | t3[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, t3.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, t3.im.limb[i]);
        }
    }
    // Fp2 slots: t2[0] | t3[1] | t2[2] | t3[3] | t2[4] | t3[5] | t2[6] | t3[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(t2.re.limb[i], idx, t3.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(t2.im.limb[i], idx, t3.im.limb[i]);
        }
    }
    mp_add8x1w(&t4.re, &a.re, &b.re);
    mp_add8x1w(&t4.im, &a.im, &b.im);                           /* 5: m=3X^2+T,2YZ */
    /* I/III: m<8p -> <6p, 2YZ<4p -> <2p. V: both <4p -> <2p. */
    fp_condsub_8x1w(&t4.re, &t4.re, P51_X2);
    fp_condsub_8x1w(&t4.im, &t4.im, P51_X2);
    // Fp2 slots: t4[0] | t1[1] | t4[2] | t1[3] | t4[4] | t1[5] | t4[6] | t1[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t4.re.limb[i], idx, t1.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t4.im.limb[i], idx, t1.im.limb[i]);
        }
    }
#if FP51_LIMBS == 17
    /* max(a)<2.652p: (2.652+2)^2*p^2<pR, so S4 returns <2p. */
    fp2_sqr4p_8x1x1w(&t1, &a);                               /* 6: m^2,4Y^4 */
#else
    fp2_sqr_8x1x1w(&t1, &a);                               /* 6: m^2,4Y^4 */
#endif
    // Fp2 slots: t3[0] | t1[1] | t3[2] | t1[3] | t3[4] | t1[5] | t3[6] | t1[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t3.re.limb[i], idx, t1.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t3.im.limb[i], idx, t1.im.limb[i]);
        }
    }
    mp_add8x1w(&t3.re, &a.re, &a.re);
    mp_add8x1w(&t3.im, &a.im, &a.im);                           /* 7: 2d,r=8Y^4 */
#if FP51_LIMBS == 17
    fp_condsub_8x1w(&t3.re, &t3.re, P51_X2);
    fp_condsub_8x1w(&t3.im, &t3.im, P51_X2);
#endif
    // Fp2 slots: t3[0] | t1[0] | t3[2] | t1[2] | t3[4] | t1[4] | t3[6] | t1[6].
    {
        const __m512i idx = VSET(7, 15, 5, 13, 3, 11, 1, 9);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t3.re.limb[i], idx, t1.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t3.im.limb[i], idx, t1.im.limb[i]);
        }
    }
    // Fp2 slots: t1[0] | d[0] | t1[2] | d[2] | t1[4] | d[4] | t1[6] | d[6].
    {
        const __m512i idx = VSET(7, 15, 5, 13, 3, 11, 1, 9);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(t1.re.limb[i], idx, d.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(t1.im.limb[i], idx, d.im.limb[i]);
        }
    }
    mp_subadd8x1w(&t2.re, &a.re, &b.re, P51_X2);
    mp_subadd8x1w(&t2.im, &a.im, &b.im, P51_X2);                           /* 8: 2d-m^2,m^2-d */
#if FP51_LIMBS == 17
    fp_condsub_8x1w(&t2.re, &t2.re, P51_X2);
    fp_condsub_8x1w(&t2.im, &t2.im, P51_X2);
#endif
    // Fp2 slots: tz[0] | d[0] | tz[2] | d[2] | tz[4] | d[4] | tz[6] | d[6].
    {
        const __m512i idx = VSET(7, 15, 5, 13, 3, 11, 1, 9);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(tz->re.limb[i], idx, d.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(tz->im.limb[i], idx, d.im.limb[i]);
        }
    }
    // Fp2 slots: tz[0] | t2[0] | tz[2] | t2[2] | tz[4] | t2[4] | tz[6] | t2[6].
    {
        const __m512i idx = VSET(7, 15, 5, 13, 3, 11, 1, 9);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(tz->re.limb[i], idx, t2.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(tz->im.limb[i], idx, t2.im.limb[i]);
        }
    }
    mp_add8x1w(&t5.re, &a.re, &b.re);
    mp_add8x1w(&t5.im, &a.im, &b.im);                       /* 9: 2T<4p; 3d-m^2<8p (V: <4p) */
    // Fp2 slots: t3[1] | t4[0] | t3[3] | t4[2] | t3[5] | t4[4] | t3[7] | t4[6].
    {
        const __m512i idx = VSET(6, 15, 4, 13, 2, 11, 0, 9);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t3.re.limb[i], idx, t4.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t3.im.limb[i], idx, t4.im.limb[i]);
        }
    }
    /* I/III: at most 6p by 8p, with 2*6*8*p<R; both outputs <2p. */
    fp2_mul_8x1x1w(&t5, &a, &t5);                          /* 10: T',m(d-X') */
    // Fp2 slots: t2[1] | t5[1] | t2[3] | t5[3] | t2[5] | t5[5] | t2[7] | t5[7].
    {
        const __m512i idx = VSET(6, 14, 4, 12, 2, 10, 0, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t2.re.limb[i], idx, t5.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t2.im.limb[i], idx, t5.im.limb[i]);
        }
    }
    // Fp2 slots: d[0] | t3[1] | d[2] | t3[3] | d[4] | t3[5] | d[6] | t3[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(d.re.limb[i], idx, t3.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(d.im.limb[i], idx, t3.im.limb[i]);
        }
    }
#if FP51_LIMBS == 17
    mp_subadd8x1w(&result_xy.re, &a.re, &b.re, P51_X2);
    mp_subadd8x1w(&result_xy.im, &a.im, &b.im, P51_X2);        /* X',Y' <4p */
#else
    /* a<4p and b<4p; keep the accumulated differences until output. */
    mp_subadd8x1w(&result_xy.re, &a.re, &b.re, P51_X4);
    mp_subadd8x1w(&result_xy.im, &a.im, &b.im, P51_X4);        /* X',Y' <8p */
    fp_condsub_8x1w(&result_xy.re, &result_xy.re, P51_X4);
    fp_condsub_8x1w(&result_xy.im, &result_xy.im, P51_X4);
#endif
    fp_condsub_8x1w(&result_xy.re, &result_xy.re, P51_X2);
    fp_condsub_8x1w(&result_xy.im, &result_xy.im, P51_X2);
    // Fp2 slots: t5[0] | t4[1] | t5[2] | t4[3] | t5[4] | t4[5] | t5[6] | t4[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_tz.re.limb[i] = _mm512_permutex2var_epi64(t5.re.limb[i], idx, t4.re.limb[i]);
            result_tz.im.limb[i] = _mm512_permutex2var_epi64(t5.im.limb[i], idx, t4.im.limb[i]);
        }
    }             /* 12: T',Z'; <2p */
    // Restore the special infinity coordinates before writing out (outputs may alias inputs).
    for (int i = 0; i < FP51_LIMBS; i++) {
        result_xy.re.limb[i] = VMBLEND(xmask, result_xy.re.limb[i], xy->re.limb[i]);
        result_xy.im.limb[i] = VMBLEND(xmask, result_xy.im.limb[i], xy->im.limb[i]);
        result_tz.re.limb[i] = VMBLEND(zmask, result_tz.re.limb[i], tz->re.limb[i]);
        result_tz.im.limb[i] = VMBLEND(zmask, result_tz.im.limb[i], tz->im.limb[i]);
    }
    *out_xy = result_xy;
    *out_tz = result_tz;
}

/* Compute A/3 per call, multiplying re/im by the precomputed 1/3. */
static void
gluing_to_ws(vfp2_t *out_xy, vfp2_t *out_tz, vfp2_t *ao3,
          const vfp2_t *xy, const vfp2_t *tz, const vfp2_t *A, const fp8_t *inv3, const vfp2_t *one)
{
    vfp2_t z2, shifted_x, za, a, b, t;
    vfp2_t result_xy, result_tz;
    /* A and inv3 are <2p: T<4p^2<pR, so REDC already gives ao3<2p. */
    fpmul_mont_8x1w(&ao3->re, &A->re, inv3);
    fpmul_mont_8x1w(&ao3->im, &A->im, inv3);
    // Fp2 slots: tz[1] | tz[3] | tz[1] | tz[3] | tz[5] | tz[7] | tz[5] | tz[7].
    {
        const __m512i idx = VSET(6, 4, 6, 4, 2, 0, 2, 0);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(tz->re.limb[i], idx, tz->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(tz->im.limb[i], idx, tz->im.limb[i]);
        }
    }
#if FP51_LIMBS == 17
    fp2_sqr2p_8x1x1w(&z2, &a);
#else
    fp2_sqr_8x1x1w(&z2, &a);
#endif
    fp2_mul_8x1x1w(&shifted_x, &z2, ao3);
    // Fp2 slots: xy[0] | xy[2] | xy[0] | xy[2] | xy[4] | xy[6] | xy[4] | xy[6].
    {
        const __m512i idx = VSET(7, 5, 7, 5, 3, 1, 3, 1);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(xy->re.limb[i], idx, xy->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(xy->im.limb[i], idx, xy->im.limb[i]);
        }
    }
    mp2_add_8x1x1w(&shifted_x, &shifted_x, &a);
    fp_condsub_8x1w(&shifted_x.re, &shifted_x.re, P51_X2);
    fp_condsub_8x1w(&shifted_x.im, &shifted_x.im, P51_X2);
    // Fp2 slots: z2[0] | z2[1] | ao3[0] | ao3[1] | z2[4] | z2[5] | ao3[4] | ao3[5].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(z2.re.limb[i], idx, ao3->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(z2.im.limb[i], idx, ao3->im.limb[i]);
        }
    }
    // Fp2 slots: z2[0] | z2[1] | A[0] | A[1] | z2[4] | z2[5] | A[4] | A[5].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(z2.re.limb[i], idx, A->re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(z2.im.limb[i], idx, A->im.limb[i]);
        }
    }
    fp2_mul_8x1x1w(&za, &a, &b);                           /* Z^4 | A^2/3, per four-slot half */
    // Fp2 slots: za[2] | za[3] | za[2] | za[3] | za[6] | za[7] | za[6] | za[7].
    {
        const __m512i idx = VSET(5, 4, 5, 4, 1, 0, 1, 0);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(za.re.limb[i], idx, za.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(za.im.limb[i], idx, za.im.limb[i]);
        }
    }
    // Raw subtraction requires output distinct from the second operand.
    mp_subadd8x1w(&b.re, &one->re, &a.re, P51_X2);
    mp_subadd8x1w(&b.im, &one->im, &a.im, P51_X2);             /* a=1-A^2/3 <4p */
    a = b;
    fp2_mul_8x1x1w(&t, &za, &a);                           /* slots 0/1/4/5 hold T */
    // Fp2 slots: shifted_x[0] | xy[1] | shifted_x[1] | xy[3] | shifted_x[4] | xy[5] | shifted_x[5] | xy[7].
    {
        const __m512i idx = VSET(7, 14, 6, 12, 3, 10, 2, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_xy.re.limb[i] = _mm512_permutex2var_epi64(shifted_x.re.limb[i], idx, xy->re.limb[i]);
            result_xy.im.limb[i] = _mm512_permutex2var_epi64(shifted_x.im.limb[i], idx, xy->im.limb[i]);
        }
    }
    // Fp2 slots: t[0] | tz[1] | t[1] | tz[3] | t[4] | tz[5] | t[5] | tz[7].
    {
        const __m512i idx = VSET(7, 14, 6, 12, 3, 10, 2, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_tz.re.limb[i] = _mm512_permutex2var_epi64(t.re.limb[i], idx, tz->re.limb[i]);
            result_tz.im.limb[i] = _mm512_permutex2var_epi64(t.im.limb[i], idx, tz->im.limb[i]);
        }
    }
    *out_xy = result_xy;
    *out_tz = result_tz;
}

static void
gluing_from_ws(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz,
            const vfp2_t *ao3)
{
    vfp2_t z2, delta, a, x;
    const vfp2_t zero = {0};
    vfp2_t result_xy, result_tz;
    // Fp2 slots: tz[1] | tz[3] | tz[1] | tz[3] | tz[5] | tz[7] | tz[5] | tz[7].
    {
        const __m512i idx = VSET(6, 4, 6, 4, 2, 0, 2, 0);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(tz->re.limb[i], idx, tz->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(tz->im.limb[i], idx, tz->im.limb[i]);
        }
    }
#if FP51_LIMBS == 17
    fp2_sqr2p_8x1x1w(&z2, &a);
#else
    fp2_sqr_8x1x1w(&z2, &a);
#endif
    fp2_mul_8x1x1w(&delta, &z2, ao3);
    // Fp2 slots: xy[0] | xy[2] | xy[0] | xy[2] | xy[4] | xy[6] | xy[4] | xy[6].
    {
        const __m512i idx = VSET(7, 5, 7, 5, 3, 1, 3, 1);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(xy->re.limb[i], idx, xy->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(xy->im.limb[i], idx, xy->im.limb[i]);
        }
    }
    mp2_subadd2p_8x1x1w(&x, &a, &delta);
    fp_condsub_8x1w(&x.re, &x.re, P51_X2);
    fp_condsub_8x1w(&x.im, &x.im, P51_X2);
    // Fp2 slots: x[0] | xy[1] | x[1] | xy[3] | x[4] | xy[5] | x[5] | xy[7].
    {
        const __m512i idx = VSET(7, 14, 6, 12, 3, 10, 2, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_xy.re.limb[i] = _mm512_permutex2var_epi64(x.re.limb[i], idx, xy->re.limb[i]);
            result_xy.im.limb[i] = _mm512_permutex2var_epi64(x.im.limb[i], idx, xy->im.limb[i]);
        }
    }
    // Fp2 slots: zero[0] | tz[1] | zero[0] | tz[3] | zero[4] | tz[5] | zero[4] | tz[7].
    {
        const __m512i idx = VSET(7, 14, 7, 12, 3, 10, 3, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_tz.re.limb[i] = _mm512_permutex2var_epi64(zero.re.limb[i], idx, tz->re.limb[i]);
            result_tz.im.limb[i] = _mm512_permutex2var_epi64(zero.im.limb[i], idx, tz->im.limb[i]);
        }
    }
    *out_xy = result_xy;
    *out_tz = result_tz;
}

void
gluing_dblw_iter(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz,
                          const vfp2_t *A, const fp8_t *inv3, const vfp2_t *one, unsigned n)
{
    if (n == 0) {
        *out_xy = *xy;
        *out_tz = *tz;
        return;
    }
    vfp2_t ao3;
    gluing_to_ws(out_xy, out_tz, &ao3, xy, tz, A, inv3, one);
    for (unsigned i = 0; i < n; ++i)
        gluing_dblw(out_xy, out_tz, out_xy, out_tz);
    gluing_from_ws(out_xy, out_tz, out_xy, out_tz, &ao3);
}
