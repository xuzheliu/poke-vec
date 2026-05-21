#include "hd_opt.h"
#include <curve.h>
#include <string.h>

static void
gluing_broadcast_product_coord_2x(vfp2_t *out, const vfp2_t *product, int coord)
{
    __m512i idx;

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

    for (int i = 0; i < FP52_LIMBS; i++) {
        out->re.limb[i] = VPERMV(idx, product->re.limb[i]);
        out->im.limb[i] = VPERMV(idx, product->im.limb[i]);
    }
}


void fp2_52_batched_inv(fp2_52t *x, int len);

// INPUT  a[0..7] : logical channels 7..0.
// OUTPUT r       : a0 | a1 | a2 | a3 | a4 | a5 | a6 | a7.
static void
gluing_pack8_8x1x1w(vfp2_t *r, const fp2_52t a[8])
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->re.limb[i] = _SET(a[0].re[i], a[1].re[i], a[2].re[i], a[3].re[i],
                             a[4].re[i], a[5].re[i], a[6].re[i], a[7].re[i]);
        r->im.limb[i] = _SET(a[0].im[i], a[1].im[i], a[2].im[i], a[3].im[i],
                             a[4].im[i], a[5].im[i], a[6].im[i], a[7].im[i]);
    }
}

static void
gluing_get_logical_channel_8x1x1w(fp2_52t *r, const vfp2_t *a, int logical)
{
    const int ch = 7 - logical;

    get_channel_8x1w(r->re, &a->re, ch);
    get_channel_8x1w(r->im, &a->im, ch);
}

static void
gluing_fp2_to52(fp2_52t *out, const fp2_t *in)
{
    mp_64to52(&out->re, &in->re);
    mp_64to52(&out->im, &in->im);
}

static void
gluing_pack_change_matrix_4x(theta_change_matrix_4x52_t *out, const fp2_52t M[4][4])
{
    fp2_52t xy[8], zt[8];

    for (int col = 0; col < 4; col++) {
        xy[0] = M[0][col]; xy[1] = M[1][col];
        xy[2] = M[0][col]; xy[3] = M[1][col];
        xy[4] = M[0][col]; xy[5] = M[1][col];
        xy[6] = M[0][col]; xy[7] = M[1][col];
        zt[0] = M[2][col]; zt[1] = M[3][col];
        zt[2] = M[2][col]; zt[3] = M[3][col];
        zt[4] = M[2][col]; zt[5] = M[3][col];
        zt[6] = M[2][col]; zt[7] = M[3][col];
        gluing_pack8_8x1x1w(&out->xy_column[col], xy);
        gluing_pack8_8x1x1w(&out->zt_column[col], zt);
    }
}

// INPUT  E12, K1_4, K2_4 : scalar ref objects in the same Montgomery field.
// OUTPUT out              : 4x ProductToTheta matrix columns in RADIX-52 lanes.
// This is one change-of-basis instance scheduled across 8 fp2 lanes, not four
// independent matrices. The only scalar island is the RADIX-52 batch inverse.
void
gluing_changeofbasis_1x8x1x1w(theta_change_matrix_4x52_t *out,
                              const theta_couple_curve_t *E12,
                              const theta_couple_point_t *K1_4,
                              const theta_couple_point_t *K2_4)
{
    ec_point_t P11, P12, P21, P22;
    fp2_52t x[4], z[4], u[4], w[4];
    fp2_52t a[8], b[8], den[8];
    fp2_52t one, zero;
    fp2_t one64;
    vfp2_t p0, p1, p0_pair, detv;
    vfp2_t q0_l, q0_r, q0, q1_l, q1_r, q1, diff, neg_q0, neg_q1, zv;
    vfp2_t term0, term1, term2, acc, pair;
    fp2_52t M00[4], M01[4], M10[4], M11[4];
    fp2_52t t001, t101, t002, t102;
    fp2_52t M[4][4];
    const __m512i adj = VSET(6, 7, 4, 5, 2, 3, 0, 1);

    memset(&zero, 0, sizeof(zero));
    fp2_set_one(&one64);
    gluing_fp2_to52(&one, &one64);

    ec_dbl(&P11, &E12->E1, &K1_4->P1);
    ec_dbl(&P12, &E12->E2, &K1_4->P2);
    ec_dbl(&P21, &E12->E1, &K2_4->P1);
    ec_dbl(&P22, &E12->E2, &K2_4->P2);

    gluing_fp2_to52(&x[0], &K1_4->P1.x); gluing_fp2_to52(&z[0], &K1_4->P1.z);
    gluing_fp2_to52(&x[1], &K1_4->P2.x); gluing_fp2_to52(&z[1], &K1_4->P2.z);
    gluing_fp2_to52(&x[2], &K2_4->P1.x); gluing_fp2_to52(&z[2], &K2_4->P1.z);
    gluing_fp2_to52(&x[3], &K2_4->P2.x); gluing_fp2_to52(&z[3], &K2_4->P2.z);
    gluing_fp2_to52(&u[0], &P11.x);      gluing_fp2_to52(&w[0], &P11.z);
    gluing_fp2_to52(&u[1], &P12.x);      gluing_fp2_to52(&w[1], &P12.z);
    gluing_fp2_to52(&u[2], &P21.x);      gluing_fp2_to52(&w[2], &P21.z);
    gluing_fp2_to52(&u[3], &P22.x);      gluing_fp2_to52(&w[3], &P22.z);

    // p0 = x*w | u*z, channels 7..0 = xw11 | xw12 | xw21 | xw22 | uz11 | uz12 | uz21 | uz22.
    a[0] = x[0]; a[1] = x[1]; a[2] = x[2]; a[3] = x[3];
    a[4] = u[0]; a[5] = u[1]; a[6] = u[2]; a[7] = u[3];
    b[0] = w[0]; b[1] = w[1]; b[2] = w[2]; b[3] = w[3];
    b[4] = z[0]; b[5] = z[1]; b[6] = z[2]; b[7] = z[3];
    gluing_pack8_8x1x1w(&q0_l, a);
    gluing_pack8_8x1x1w(&q0_r, b);
    fp2_mul_8x1x1w(&p0, &q0_l, &q0_r);

    // p1 = x*u | w*z, channels 7..0 = xu11 | xu12 | xu21 | xu22 | wz11 | wz12 | wz21 | wz22.
    a[0] = x[0]; a[1] = x[1]; a[2] = x[2]; a[3] = x[3];
    a[4] = w[0]; a[5] = w[1]; a[6] = w[2]; a[7] = w[3];
    b[0] = u[0]; b[1] = u[1]; b[2] = u[2]; b[3] = u[3];
    b[4] = z[0]; b[5] = z[1]; b[6] = z[2]; b[7] = z[3];
    gluing_pack8_8x1x1w(&q0_l, a);
    gluing_pack8_8x1x1w(&q0_r, b);
    fp2_mul_8x1x1w(&p1, &q0_l, &q0_r);

    // detv high half = x*w - u*z for the four component matrices.
    for (int i = 0; i < FP52_LIMBS; i++) {
        p0_pair.re.limb[i] = VPERMV(VSET(3, 2, 1, 0, 3, 2, 1, 0), p0.re.limb[i]);
        p0_pair.im.limb[i] = VPERMV(VSET(3, 2, 1, 0, 3, 2, 1, 0), p0.im.limb[i]);
    }
    fp2_sub_8x1x1w(&detv, &p0, &p0_pair);

    den[0] = z[0]; den[1] = z[1]; den[2] = z[2]; den[3] = z[3];
    gluing_get_logical_channel_8x1x1w(&den[4], &detv, 0);
    gluing_get_logical_channel_8x1x1w(&den[5], &detv, 1);
    gluing_get_logical_channel_8x1x1w(&den[6], &detv, 2);
    gluing_get_logical_channel_8x1x1w(&den[7], &detv, 3);
    fp2_52_batched_inv(den, 8);

    // q0 = (x*u)*det^-1 | (u*z)*det^-1.
    for (int i = 0; i < FP52_LIMBS; i++) {
        q0_l.re.limb[i] = VMBLEND(0x0F, p1.re.limb[i], p0.re.limb[i]);
        q0_l.im.limb[i] = VMBLEND(0x0F, p1.im.limb[i], p0.im.limb[i]);
    }
    a[0] = den[4]; a[1] = den[5]; a[2] = den[6]; a[3] = den[7];
    a[4] = den[4]; a[5] = den[5]; a[6] = den[6]; a[7] = den[7];
    gluing_pack8_8x1x1w(&q0_r, a);
    fp2_mul_8x1x1w(&q0, &q0_l, &q0_r);

    // q1 = x*z^-1 | (w*z)*det^-1.
    a[0] = x[0]; a[1] = x[1]; a[2] = x[2]; a[3] = x[3];
    gluing_get_logical_channel_8x1x1w(&a[4], &p1, 4);
    gluing_get_logical_channel_8x1x1w(&a[5], &p1, 5);
    gluing_get_logical_channel_8x1x1w(&a[6], &p1, 6);
    gluing_get_logical_channel_8x1x1w(&a[7], &p1, 7);
    b[0] = den[0]; b[1] = den[1]; b[2] = den[2]; b[3] = den[3];
    b[4] = den[4]; b[5] = den[5]; b[6] = den[6]; b[7] = den[7];
    gluing_pack8_8x1x1w(&q1_l, a);
    gluing_pack8_8x1x1w(&q1_r, b);
    fp2_mul_8x1x1w(&q1, &q1_l, &q1_r);

    memset(&zv, 0, sizeof(zv));
    fp2_sub_8x1x1w(&diff, &q0, &q1);        // high half = M_i10.
    fp2_sub_8x1x1w(&neg_q0, &zv, &q0);      // low half = M_i00.
    fp2_sub_8x1x1w(&neg_q1, &zv, &q1);      // low half = M_i01.

    for (int i = 0; i < 4; i++) {
        gluing_get_logical_channel_8x1x1w(&M10[i], &diff, i);
        gluing_get_logical_channel_8x1x1w(&M11[i], &q0, 4 + i);
        gluing_get_logical_channel_8x1x1w(&M00[i], &neg_q0, 4 + i);
        gluing_get_logical_channel_8x1x1w(&M01[i], &neg_q1, 4 + i);
    }

    // t001/t101/t002/t102 = first columns of M11*M21 and M12*M22.
    a[0] = M00[0]; a[1] = M01[0]; a[2] = M10[0]; a[3] = M11[0];
    a[4] = M00[1]; a[5] = M01[1]; a[6] = M10[1]; a[7] = M11[1];
    b[0] = M00[2]; b[1] = M10[2]; b[2] = M00[2]; b[3] = M10[2];
    b[4] = M00[3]; b[5] = M10[3]; b[6] = M00[3]; b[7] = M10[3];
    gluing_pack8_8x1x1w(&term0, a);
    gluing_pack8_8x1x1w(&term1, b);
    fp2_mul_8x1x1w(&term2, &term0, &term1);
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(adj, term2.re.limb[i]);
        pair.im.limb[i] = VPERMV(adj, term2.im.limb[i]);
    }
    fp2_add_8x1x1w(&term2, &term2, &pair);
    gluing_get_logical_channel_8x1x1w(&t001, &term2, 0);
    gluing_get_logical_channel_8x1x1w(&t101, &term2, 2);
    gluing_get_logical_channel_8x1x1w(&t002, &term2, 4);
    gluing_get_logical_channel_8x1x1w(&t102, &term2, 6);

    // First row: three product vectors plus the affine 1 in M00.
    a[0] = t001; a[1] = t001; a[2] = t101; a[3] = t101;
    a[4] = zero; a[5] = zero; a[6] = zero; a[7] = zero;
    b[0] = t002; b[1] = t102; b[2] = t002; b[3] = t102;
    b[4] = zero; b[5] = zero; b[6] = zero; b[7] = zero;
    gluing_pack8_8x1x1w(&term0, a); gluing_pack8_8x1x1w(&term1, b);
    fp2_mul_8x1x1w(&acc, &term0, &term1);
    a[0] = M00[2]; a[1] = M00[2]; a[2] = M10[2]; a[3] = M10[2];
    a[4] = zero; a[5] = zero; a[6] = zero; a[7] = zero;
    b[0] = M00[3]; b[1] = M10[3]; b[2] = M00[3]; b[3] = M10[3];
    b[4] = zero; b[5] = zero; b[6] = zero; b[7] = zero;
    gluing_pack8_8x1x1w(&term0, a); gluing_pack8_8x1x1w(&term1, b);
    fp2_mul_8x1x1w(&term2, &term0, &term1);
    fp2_add_8x1x1w(&acc, &acc, &term2);
    a[0] = M00[0]; a[1] = M00[0]; a[2] = M10[0]; a[3] = M10[0];
    a[4] = zero; a[5] = zero; a[6] = zero; a[7] = zero;
    b[0] = M00[1]; b[1] = M10[1]; b[2] = M00[1]; b[3] = M10[1];
    b[4] = zero; b[5] = zero; b[6] = zero; b[7] = zero;
    gluing_pack8_8x1x1w(&term0, a); gluing_pack8_8x1x1w(&term1, b);
    fp2_mul_8x1x1w(&term2, &term0, &term1);
    fp2_add_8x1x1w(&acc, &acc, &term2);
    a[0] = one; a[1] = zero; a[2] = zero; a[3] = zero;
    a[4] = zero; a[5] = zero; a[6] = zero; a[7] = zero;
    gluing_pack8_8x1x1w(&term0, a);
    fp2_add_8x1x1w(&acc, &acc, &term0);
    for (int i = 0; i < 4; i++) {
        gluing_get_logical_channel_8x1x1w(&M[0][i], &acc, i);
    }

    // Second row: action of (0, K2_4.P2).
    a[0] = M00[3]; a[1] = M01[3]; a[2] = M10[3]; a[3] = M11[3];
    a[4] = M00[3]; a[5] = M01[3]; a[6] = M10[3]; a[7] = M11[3];
    b[0] = M[0][0]; b[1] = M[0][1]; b[2] = M[0][0]; b[3] = M[0][1];
    b[4] = M[0][2]; b[5] = M[0][3]; b[6] = M[0][2]; b[7] = M[0][3];
    gluing_pack8_8x1x1w(&term0, a); gluing_pack8_8x1x1w(&term1, b);
    fp2_mul_8x1x1w(&term2, &term0, &term1);
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(adj, term2.re.limb[i]);
        pair.im.limb[i] = VPERMV(adj, term2.im.limb[i]);
    }
    fp2_add_8x1x1w(&term2, &term2, &pair);
    gluing_get_logical_channel_8x1x1w(&M[1][0], &term2, 0);
    gluing_get_logical_channel_8x1x1w(&M[1][1], &term2, 2);
    gluing_get_logical_channel_8x1x1w(&M[1][2], &term2, 4);
    gluing_get_logical_channel_8x1x1w(&M[1][3], &term2, 6);

    // Third row: action of (K1_4.P1, 0).
    a[0] = M00[0]; a[1] = M01[0]; a[2] = M00[0]; a[3] = M01[0];
    a[4] = M10[0]; a[5] = M11[0]; a[6] = M10[0]; a[7] = M11[0];
    b[0] = M[0][0]; b[1] = M[0][2]; b[2] = M[0][1]; b[3] = M[0][3];
    b[4] = M[0][0]; b[5] = M[0][2]; b[6] = M[0][1]; b[7] = M[0][3];
    gluing_pack8_8x1x1w(&term0, a); gluing_pack8_8x1x1w(&term1, b);
    fp2_mul_8x1x1w(&term2, &term0, &term1);
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(adj, term2.re.limb[i]);
        pair.im.limb[i] = VPERMV(adj, term2.im.limb[i]);
    }
    fp2_add_8x1x1w(&term2, &term2, &pair);
    gluing_get_logical_channel_8x1x1w(&M[2][0], &term2, 0);
    gluing_get_logical_channel_8x1x1w(&M[2][1], &term2, 2);
    gluing_get_logical_channel_8x1x1w(&M[2][2], &term2, 4);
    gluing_get_logical_channel_8x1x1w(&M[2][3], &term2, 6);

    // Fourth row: action of (K1_4.P1, K2_4.P2).
    a[0] = M00[0]; a[1] = M01[0]; a[2] = M00[0]; a[3] = M01[0];
    a[4] = M10[0]; a[5] = M11[0]; a[6] = M10[0]; a[7] = M11[0];
    b[0] = M[1][0]; b[1] = M[1][2]; b[2] = M[1][1]; b[3] = M[1][3];
    b[4] = M[1][0]; b[5] = M[1][2]; b[6] = M[1][1]; b[7] = M[1][3];
    gluing_pack8_8x1x1w(&term0, a); gluing_pack8_8x1x1w(&term1, b);
    fp2_mul_8x1x1w(&term2, &term0, &term1);
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(adj, term2.re.limb[i]);
        pair.im.limb[i] = VPERMV(adj, term2.im.limb[i]);
    }
    fp2_add_8x1x1w(&term2, &term2, &pair);
    gluing_get_logical_channel_8x1x1w(&M[3][0], &term2, 0);
    gluing_get_logical_channel_8x1x1w(&M[3][1], &term2, 2);
    gluing_get_logical_channel_8x1x1w(&M[3][2], &term2, 4);
    gluing_get_logical_channel_8x1x1w(&M[3][3], &term2, 6);

    gluing_pack_change_matrix_4x(out, M);
}

// INPUT  P.left/P.right : packed operands for two product points.
// OUTPUT out            : channels 7..0 = x0 | y0 | z0 | t0 | x1 | y1 | z1 | t1.
void
gluing_product_to_theta_2x(theta_point_2x52_t *out,
                           const theta_product_point_2x52_t *P,
                           const theta_change_matrix_2x52_t *N)
{
    vfp2_t product, coord, acc, term;

    fp2_mul_8x1x1w(&product, &P->left, &P->right);

    gluing_broadcast_product_coord_2x(&coord, &product, 0);
    fp2_mul_8x1x1w(&acc, &coord, &N->column[0]);

    gluing_broadcast_product_coord_2x(&coord, &product, 1);
    fp2_mul_8x1x1w(&term, &coord, &N->column[1]);
    fp2_add_8x1x1w(&acc, &acc, &term);

    gluing_broadcast_product_coord_2x(&coord, &product, 2);
    fp2_mul_8x1x1w(&term, &coord, &N->column[2]);
    fp2_add_8x1x1w(&acc, &acc, &term);

    gluing_broadcast_product_coord_2x(&coord, &product, 3);
    fp2_mul_8x1x1w(&term, &coord, &N->column[3]);
    fp2_add_8x1x1w(&out->c, &acc, &term);
}

// INPUT  P.left/P.right : packed operands for two product points.
// INPUT  N              : change-of-basis columns for ProductToTheta2x.
// OUTPUT out            : channels 7..0 =
//                         alpha | beta | gamma | eta | alpha_i | gamma | beta | 0.
void
gluing_codomain_lowlat_1x8x1x1w(vfp2_t *out,
                                const theta_product_point_2x52_t *P,
                                const theta_change_matrix_2x52_t *N)
{
    theta_point_2x52_t t1;
    vfp2_t t0, t2, t3, t4, t5;
    const __m512i swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i pair_diff_idx = VSET(7, 7, 5, 5, 3, 3, 1, 1);
    const __m512i cdab = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i coord_diff_idx = VSET(7, 6, 7, 6, 3, 2, 3, 2);
    const __m512i op_a = VSET(7, 6, 7, 5, 6, 7, 6, 0);
    const __m512i op_b = VSET(3, 3, 1, 3, 1, 1, 3, 0);

    memset(&t0, 0, sizeof(t0));

    gluing_product_to_theta_2x(&t1, P, N);            // t1.c = ProductToTheta2x(P, N)
    fp2_sqr_8x1x1w(&t2, &t1.c);                      // t2 = S8(t1)

    // t3 = H4x2(t2), channels 7..0 stay x1|y1|z1|w1|x2|y2|z2|w2.
    for (int i = 0; i < FP52_LIMBS; i++) {
        t4.re.limb[i] = VPERMV(swap, t2.re.limb[i]);
        t4.im.limb[i] = VPERMV(swap, t2.im.limb[i]);
    }
    fp2_add_8x1x1w(&t1.c, &t2, &t4);                 // t1 = x+y | x+y | z+w | z+w
    fp2_sub_8x1x1w(&t5, &t2, &t4);                   // t5 = x-y | y-x | z-w | w-z
    for (int i = 0; i < FP52_LIMBS; i++) {
        t4.re.limb[i] = VPERMV(pair_diff_idx, t5.re.limb[i]);
        t4.im.limb[i] = VPERMV(pair_diff_idx, t5.im.limb[i]);
        t3.re.limb[i] = VMBLEND(0x55, t1.c.re.limb[i], t4.re.limb[i]);
        t3.im.limb[i] = VMBLEND(0x55, t1.c.im.limb[i], t4.im.limb[i]);
    }                                                // t3 = x+y | x-y | z+w | z-w

    for (int i = 0; i < FP52_LIMBS; i++) {
        t4.re.limb[i] = VPERMV(cdab, t3.re.limb[i]);
        t4.im.limb[i] = VPERMV(cdab, t3.im.limb[i]);
    }
    fp2_add_8x1x1w(&t1.c, &t3, &t4);                 // t1 = xy+zw contributions
    fp2_sub_8x1x1w(&t5, &t3, &t4);                   // t5 = xy-zw contributions
    for (int i = 0; i < FP52_LIMBS; i++) {
        t4.re.limb[i] = VPERMV(coord_diff_idx, t5.re.limb[i]);
        t4.im.limb[i] = VPERMV(coord_diff_idx, t5.im.limb[i]);
        t3.re.limb[i] = VMBLEND(0x33, t1.c.re.limb[i], t4.re.limb[i]);
        t3.im.limb[i] = VMBLEND(0x33, t1.c.im.limb[i], t4.im.limb[i]);
    }                                                // t3 = X1|Y1|Z1|0 | X2|Y2|Z2|0

    for (int i = 0; i < FP52_LIMBS; i++) {
        t4.re.limb[i] = VPERMV(op_a, t3.re.limb[i]);
        t4.im.limb[i] = VPERMV(op_a, t3.im.limb[i]);
        t5.re.limb[i] = VPERMV(op_b, t3.re.limb[i]);
        t5.im.limb[i] = VPERMV(op_b, t3.im.limb[i]);
        t4.re.limb[i] = VMBLEND(0x01, t4.re.limb[i], t0.re.limb[i]);
        t4.im.limb[i] = VMBLEND(0x01, t4.im.limb[i], t0.im.limb[i]);
        t5.re.limb[i] = VMBLEND(0x01, t5.re.limb[i], t0.re.limb[i]);
        t5.im.limb[i] = VMBLEND(0x01, t5.im.limb[i], t0.im.limb[i]);
    }                                                // t4/t5 = operands for alpha|beta|gamma|eta|alpha_i|gamma|beta|0
    fp2_mul_8x1x1w(out, &t4, &t5);                   // out = L
}

// INPUT  P.left/P.right : packed operands for two special product points.
// INPUT  I              : channels 7..0 = I.x, I.y, I.z, I.t repeated twice.
// INPUT  N              : change-of-basis columns for ProductToTheta.
// OUTPUT out            : channels 7..0 = x0 | y0 | z0 | t0 | x1 | y1 | z1 | t1.
void
gluing_eval_special_2x(theta_point_2x52_t *out,
                       const theta_product_point_2x52_t *P,
                       const theta_point_2x52_t *I,
                       const theta_change_matrix_2x52_t *N)
{
    theta_point_2x52_t t1, t2;
    vfp2_t pair, sum, diff, diff_aligned;
    const __m512i swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i pair_diff_idx = VSET(7, 7, 5, 5, 3, 3, 1, 1);
    const __m512i cdab = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i coord_diff_idx = VSET(7, 6, 7, 6, 3, 2, 3, 2);

    gluing_product_to_theta_2x(&t1, P, N);             // t1 = ProductToTheta(P, N)
    fp2_sqr_8x1x1w(&t1.c, &t1.c);                     // t1 = S(t1)

    // t2 = H(t1), channels 7..0 stay x0|y0|z0|t0|x1|y1|z1|t1.
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(swap, t1.c.re.limb[i]);
        pair.im.limb[i] = VPERMV(swap, t1.c.im.limb[i]);
    }
    fp2_add_8x1x1w(&sum, &t1.c, &pair);               // sum  = x+y | x+y | z+t | z+t per point
    fp2_sub_8x1x1w(&diff, &t1.c, &pair);              // diff = x-y | y-x | z-t | t-z per point
    for (int i = 0; i < FP52_LIMBS; i++) {
        diff_aligned.re.limb[i] = VPERMV(pair_diff_idx, diff.re.limb[i]);
        diff_aligned.im.limb[i] = VPERMV(pair_diff_idx, diff.im.limb[i]);
        t2.c.re.limb[i] = VMBLEND(0x55, sum.re.limb[i], diff_aligned.re.limb[i]);
        t2.c.im.limb[i] = VMBLEND(0x55, sum.im.limb[i], diff_aligned.im.limb[i]);
    }                                                   // t2 = x+y | x-y | z+t | z-t per point
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(cdab, t2.c.re.limb[i]);
        pair.im.limb[i] = VPERMV(cdab, t2.c.im.limb[i]);
    }
    fp2_add_8x1x1w(&sum, &t2.c, &pair);               // sum  = xy+zt contributions
    fp2_sub_8x1x1w(&diff, &t2.c, &pair);              // diff = xy-zt contributions
    for (int i = 0; i < FP52_LIMBS; i++) {
        diff_aligned.re.limb[i] = VPERMV(coord_diff_idx, diff.re.limb[i]);
        diff_aligned.im.limb[i] = VPERMV(coord_diff_idx, diff.im.limb[i]);
        t2.c.re.limb[i] = VMBLEND(0x33, sum.re.limb[i], diff_aligned.re.limb[i]);
        t2.c.im.limb[i] = VMBLEND(0x33, sum.im.limb[i], diff_aligned.im.limb[i]);
    }                                                   // t2 = H(S(ProductToTheta(P, N)))

    fp2_mul_8x1x1w(&t2.c, &t2.c, &I->c);              // t2 *= alpha^-1|beta^-1|gamma^-1|0 frame

    // out = H(t2), same lane-preserving theta Hadamard schedule.
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(swap, t2.c.re.limb[i]);
        pair.im.limb[i] = VPERMV(swap, t2.c.im.limb[i]);
    }
    fp2_add_8x1x1w(&sum, &t2.c, &pair);
    fp2_sub_8x1x1w(&diff, &t2.c, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        diff_aligned.re.limb[i] = VPERMV(pair_diff_idx, diff.re.limb[i]);
        diff_aligned.im.limb[i] = VPERMV(pair_diff_idx, diff.im.limb[i]);
        t1.c.re.limb[i] = VMBLEND(0x55, sum.re.limb[i], diff_aligned.re.limb[i]);
        t1.c.im.limb[i] = VMBLEND(0x55, sum.im.limb[i], diff_aligned.im.limb[i]);
    }
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(cdab, t1.c.re.limb[i]);
        pair.im.limb[i] = VPERMV(cdab, t1.c.im.limb[i]);
    }
    fp2_add_8x1x1w(&sum, &t1.c, &pair);
    fp2_sub_8x1x1w(&diff, &t1.c, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        diff_aligned.re.limb[i] = VPERMV(coord_diff_idx, diff.re.limb[i]);
        diff_aligned.im.limb[i] = VPERMV(coord_diff_idx, diff.im.limb[i]);
        out->c.re.limb[i] = VMBLEND(0x33, sum.re.limb[i], diff_aligned.re.limb[i]);
        out->c.im.limb[i] = VMBLEND(0x33, sum.im.limb[i], diff_aligned.im.limb[i]);
    }
}

// INPUT  P : four product points split into two 8x1x1w register groups.
//   P.left_xy  | P.right_xy -> x0 | y0 | x1 | y1 | x2 | y2 | x3 | y3
//   P.left_zt  | P.right_zt -> z0 | t0 | z1 | t1 | z2 | t2 | z3 | t3
// INPUT  N.xy_column[j] : M0j | M1j repeated for points 0..3.
// INPUT  N.zt_column[j] : M2j | M3j repeated for points 0..3.
// OUTPUT out.xy         : X0 | Y0 | X1 | Y1 | X2 | Y2 | X3 | Y3
// OUTPUT out.zt         : Z0 | T0 | Z1 | T1 | Z2 | T2 | Z3 | T3
void
gluing_product_to_theta_4x(theta_point_4x52_t *out,
                           const theta_product_point_4x52_t *P,
                           const theta_change_matrix_4x52_t *N)
{
    vfp2_t xy, zt;
    vfp2_t t1, t2, t3, t4;
    const __m512i even_coord = VSET(7, 7, 5, 5, 3, 3, 1, 1);
    const __m512i odd_coord = VSET(6, 6, 4, 4, 2, 2, 0, 0);

    fp2_mul_8x1x1w(&xy, &P->left_xy, &P->right_xy);  // xy = x0 | y0 | x1 | y1 | x2 | y2 | x3 | y3
    fp2_mul_8x1x1w(&zt, &P->left_zt, &P->right_zt);  // zt = z0 | t0 | z1 | t1 | z2 | t2 | z3 | t3

    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.re.limb[i] = VPERMV(even_coord, xy.re.limb[i]);
        t1.im.limb[i] = VPERMV(even_coord, xy.im.limb[i]);
    }
    fp2_mul_8x1x1w(&t2, &t1, &N->xy_column[0]);      // t2 = x * (M00 | M10) for points 0..3
    fp2_mul_8x1x1w(&t3, &t1, &N->zt_column[0]);      // t3 = x * (M20 | M30) for points 0..3

    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.re.limb[i] = VPERMV(odd_coord, xy.re.limb[i]);
        t1.im.limb[i] = VPERMV(odd_coord, xy.im.limb[i]);
    }
    fp2_mul_8x1x1w(&t4, &t1, &N->xy_column[1]);      // t4 = y * (M01 | M11)
    fp2_add_8x1x1w(&t2, &t2, &t4);                   // t2 += y contribution to output x/y
    fp2_mul_8x1x1w(&t4, &t1, &N->zt_column[1]);      // t4 = y * (M21 | M31)
    fp2_add_8x1x1w(&t3, &t3, &t4);                   // t3 += y contribution to output z/t

    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.re.limb[i] = VPERMV(even_coord, zt.re.limb[i]);
        t1.im.limb[i] = VPERMV(even_coord, zt.im.limb[i]);
    }
    fp2_mul_8x1x1w(&t4, &t1, &N->xy_column[2]);      // t4 = z * (M02 | M12)
    fp2_add_8x1x1w(&t2, &t2, &t4);                   // t2 += z contribution to output x/y
    fp2_mul_8x1x1w(&t4, &t1, &N->zt_column[2]);      // t4 = z * (M22 | M32)
    fp2_add_8x1x1w(&t3, &t3, &t4);                   // t3 += z contribution to output z/t

    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.re.limb[i] = VPERMV(odd_coord, zt.re.limb[i]);
        t1.im.limb[i] = VPERMV(odd_coord, zt.im.limb[i]);
    }
    fp2_mul_8x1x1w(&t4, &t1, &N->xy_column[3]);      // t4 = t * (M03 | M13)
    fp2_add_8x1x1w(&out->xy, &t2, &t4);              // out.xy = N rows 0/1 applied to x/y/z/t
    fp2_mul_8x1x1w(&t4, &t1, &N->zt_column[3]);      // t4 = t * (M23 | M33)
    fp2_add_8x1x1w(&out->zt, &t3, &t4);              // out.zt = N rows 2/3 applied to x/y/z/t
}
