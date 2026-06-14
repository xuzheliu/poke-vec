#include <curve.h>
#include "hd_opt.h"
#include "fp431_vec_impl.h"

static void
theta_chain_fp2_set_zero_52(fp2_52t *out)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->re[i] = 0;
        out->im[i] = 0;
    }
}

static void
theta_chain_fp2_set_one_52(fp2_52t *out)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->re[i] = ONE_52[i];
        out->im[i] = 0;
    }
}

static void
theta_chain_pack8_8x1x1w(vfp2_t *out, const fp2_52t in[8])
{
    // OUTPUT channels 7..0 = in[0] | in[1] | ... | in[7].
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->re.limb[i] = VSET(in[0].re[i], in[1].re[i], in[2].re[i], in[3].re[i],
                               in[4].re[i], in[5].re[i], in[6].re[i], in[7].re[i]);
        out->im.limb[i] = VSET(in[0].im[i], in[1].im[i], in[2].im[i], in[3].im[i],
                               in[4].im[i], in[5].im[i], in[6].im[i], in[7].im[i]);
    }
}

static void
theta_chain_get_logical_channel_8x1x1w(fp2_52t *out, const vfp2_t *in, int logical)
{
    const int ch = 7 - logical;

    get_channel_8x1w(out->re, &in->re, ch);
    get_channel_8x1w(out->im, &in->im, ch);
}

static void
theta_chain_fp2_64to52(fp2_52t *out, const fp2_t *in)
{
    mp_64to52(&out->re, &in->re);
    mp_64to52(&out->im, &in->im);
}

static void
theta_chain_pack4_fp8_52(fp8_52 *out, const fp2_52t in[4])
{
    // OUTPUT fp8_52 lanes 7..0 = < in0.im | in0.re | ... | in3.im | in3.re >.
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->limb[i] = VSET(in[0].im[i], in[0].re[i],
                            in[1].im[i], in[1].re[i],
                            in[2].im[i], in[2].re[i],
                            in[3].im[i], in[3].re[i]);
    }
}

static void
theta_chain_pack2_fp8_52(fp8_52 *out, const fp2_52t in[2])
{
    // OUTPUT pair layout lanes 7..0 = < 0 | in1.im | 0 | in1.re | 0 | in0.im | 0 | in0.re >.
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->limb[i] = VSET(0, in[1].im[i], 0, in[1].re[i],
                            0, in[0].im[i], 0, in[0].re[i]);
    }
}

static void
theta_chain_unpack2_fp8_52(fp2_52t out[2], const fp8_52 *in)
{
    get_channel_8x1w(out[0].re, in, 0);
    get_channel_8x1w(out[0].im, in, 2);
    get_channel_8x1w(out[1].re, in, 4);
    get_channel_8x1w(out[1].im, in, 6);
}

static void
theta_chain_change_matrix_2x_from_4x(vfp2_t out[HD_THETA_MATRIX_COLUMNS],
                                     const vfp2_t in[HD_THETA_MATRIX_4X_ROWS][HD_THETA_MATRIX_COLUMNS])
{
    const __m512i xy_idx = VSET(7, 6, 7, 6, 7, 6, 7, 6);

    // Collapse the 4x change matrix into the 2x ProductToTheta layout:
    // N[col] lanes 7..0 = M0j|M1j|M2j|M3j repeated for both points.
    for (int col = 0; col < 4; col++) {
        for (int i = 0; i < FP52_LIMBS; i++) {
            const __m512i xy_re = VPERMV(xy_idx, in[HD_THETA_MATRIX_XY][col].re.limb[i]);
            const __m512i xy_im = VPERMV(xy_idx, in[HD_THETA_MATRIX_XY][col].im.limb[i]);
            const __m512i zt_re = VPERMV(xy_idx, in[HD_THETA_MATRIX_ZT][col].re.limb[i]);
            const __m512i zt_im = VPERMV(xy_idx, in[HD_THETA_MATRIX_ZT][col].im.limb[i]);

            out[col].re.limb[i] = VMBLEND(0x33, xy_re, zt_re);
            out[col].im.limb[i] = VMBLEND(0x33, xy_im, zt_im);
        }
    }
}

static void
theta_chain_product_point_from_4x2x1w(vfp2_t out[HD_THETA_PRODUCT_2X_WORDS],
                                      const fp8_52 *X,
                                      const fp8_52 *Z)
{
    const __m512i x1_re = VSET(6, 6, 6, 6, 2, 2, 2, 2);
    const __m512i x1_im = VSET(7, 7, 7, 7, 3, 3, 3, 3);
    const __m512i x2_re = VSET(4, 4, 4, 4, 0, 0, 0, 0);
    const __m512i x2_im = VSET(5, 5, 5, 5, 1, 1, 1, 1);

    // Convert four 4x2x1w Montgomery product coordinates into the 2x
    // ProductToTheta input layout:
    // LEFT = x1|x1|z1|z1 per point, RIGHT = x2|z2|x2|z2 per point.
    for (int i = 0; i < FP52_LIMBS; i++) {
        const __m512i left_x_re = VPERMV(x1_re, X->limb[i]);
        const __m512i left_x_im = VPERMV(x1_im, X->limb[i]);
        const __m512i left_z_re = VPERMV(x1_re, Z->limb[i]);
        const __m512i left_z_im = VPERMV(x1_im, Z->limb[i]);
        const __m512i right_x_re = VPERMV(x2_re, X->limb[i]);
        const __m512i right_x_im = VPERMV(x2_im, X->limb[i]);
        const __m512i right_z_re = VPERMV(x2_re, Z->limb[i]);
        const __m512i right_z_im = VPERMV(x2_im, Z->limb[i]);

        out[HD_THETA_PRODUCT_LEFT].re.limb[i] = VMBLEND(0x33, left_x_re, left_z_re);
        out[HD_THETA_PRODUCT_LEFT].im.limb[i] = VMBLEND(0x33, left_x_im, left_z_im);
        out[HD_THETA_PRODUCT_RIGHT].re.limb[i] = VMBLEND(0x55, right_x_re, right_z_re);
        out[HD_THETA_PRODUCT_RIGHT].im.limb[i] = VMBLEND(0x55, right_x_im, right_z_im);
    }
}

static void
theta_chain_hadamard_2x52(theta_point_2x52_t *out, const theta_point_2x52_t *in)
{
    vfp2_t pair, sum, diff, diff_aligned, t;
    const __m512i swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i pair_diff_idx = VSET(7, 7, 5, 5, 3, 3, 1, 1);
    const __m512i cdab = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i coord_diff_idx = VSET(7, 6, 7, 6, 3, 2, 3, 2);

    // H4x2 over two packed theta points.  The high half is the live null point
    // for the first gluing state; low lanes may be scratch.
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(swap, in->c.re.limb[i]);
        pair.im.limb[i] = VPERMV(swap, in->c.im.limb[i]);
    }
    fp2_add_8x1x1w(&sum, &in->c, &pair);
    fp2_sub_8x1x1w(&diff, &in->c, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        diff_aligned.re.limb[i] = VPERMV(pair_diff_idx, diff.re.limb[i]);
        diff_aligned.im.limb[i] = VPERMV(pair_diff_idx, diff.im.limb[i]);
        t.re.limb[i] = VMBLEND(0x55, sum.re.limb[i], diff_aligned.re.limb[i]);
        t.im.limb[i] = VMBLEND(0x55, sum.im.limb[i], diff_aligned.im.limb[i]);
    }
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(cdab, t.re.limb[i]);
        pair.im.limb[i] = VPERMV(cdab, t.im.limb[i]);
    }
    fp2_add_8x1x1w_raw(&sum, &t, &pair);   // sum [4p], high half feeds theta precomp sqr
    fp2_sub_8x1x1w_add2p(&diff, &t, &pair); // diff [4p], high half feeds theta precomp sqr
    for (int i = 0; i < FP52_LIMBS; i++) {
        diff_aligned.re.limb[i] = VPERMV(coord_diff_idx, diff.re.limb[i]);
        diff_aligned.im.limb[i] = VPERMV(coord_diff_idx, diff.im.limb[i]);
        out->c.re.limb[i] = VMBLEND(0x33, sum.re.limb[i], diff_aligned.re.limb[i]);
        out->c.im.limb[i] = VMBLEND(0x33, sum.im.limb[i], diff_aligned.im.limb[i]);
    }
}

static void
theta_chain_neg_one_52(uint64_t out[FP52_LIMBS])
{
    uint64_t borrow = 0;

    for (int i = 0; i < FP52_LIMBS; i++) {
        const uint64_t pi = P52[i];
        const uint64_t oi = ONE_52[i];
        const uint64_t t0 = pi - oi;
        out[i] = (t0 - borrow) & FP52_MASK;
        borrow = (pi < oi) | (t0 < borrow);
    }
}

static uint64_t
theta_chain_coeff_re_limb(int coeff, int limb, const uint64_t neg_one[FP52_LIMBS])
{
    if (coeff == 1) {
        return ONE_52[limb];
    }
    if (coeff == -1) {
        return neg_one[limb];
    }
    return 0;
}

static uint64_t
theta_chain_coeff_im_limb(int coeff, int limb, const uint64_t neg_one[FP52_LIMBS])
{
    if (coeff == 2) {
        return ONE_52[limb];
    }
    if (coeff == -2) {
        return neg_one[limb];
    }
    return 0;
}

static int
theta_chain_splitting_matrix_index(int split_i, int split_j)
{
    static const int even_i[10] = { 0, 0, 0, 0, 1, 1, 2, 2, 3, 3 };
    static const int even_j[10] = { 0, 1, 2, 3, 0, 2, 0, 1, 0, 3 };

    for (int i = 0; i < 10; i++) {
        if (even_i[i] == split_i && even_j[i] == split_j) {
            return i;
        }
    }
    return -1;
}

static void
theta_chain_duplicate_high_half_2x(theta_point_2x52_t *out, const theta_point_2x52_t *in)
{
    const __m512i high_to_both = VSET(7, 6, 5, 4, 7, 6, 5, 4);

    for (int i = 0; i < FP52_LIMBS; i++) {
        out->c.re.limb[i] = VPERMV(high_to_both, in->c.re.limb[i]);
        out->c.im.limb[i] = VPERMV(high_to_both, in->c.im.limb[i]);
    }
}

static void
theta_chain_apply_splitting_slot_2x52(theta_point_2x52_t *out,
                                      const theta_point_2x52_t *P,
                                      int matrix_idx)
{
    static const int8_t M[10][16] = {
        {  1,  2,  1,  2,   1, -2, -1,  2,   1,  2, -1, -2,  -1,  2, -1,  2 },
        {  1,  0,  0,  0,   0,  0,  0,  1,   0,  0,  1,  0,   0, -1,  0,  0 },
        {  1,  0,  0,  0,   0,  1,  0,  0,   0,  0,  0,  1,   0,  0, -1,  0 },
        {  1,  0,  0,  0,   0,  1,  0,  0,   0,  0,  1,  0,   0,  0,  0, -1 },
        {  1,  1,  1,  1,   1, -1, -1,  1,   1,  1, -1, -1,  -1,  1, -1,  1 },
        {  1,  0,  0,  0,   0,  1,  0,  0,   0,  0,  0,  1,   0,  0,  1,  0 },
        {  1,  1,  1,  1,   1, -1,  1, -1,   1, -1, -1,  1,  -1, -1,  1,  1 },
        {  1,  1,  1,  1,   1, -1,  1, -1,   1, -1, -1,  1,   1,  1, -1, -1 },
        {  1,  1,  1,  1,   1, -1,  1, -1,   1,  1, -1, -1,  -1,  1,  1, -1 },
        {  1,  0,  0,  0,   0,  1,  0,  0,   0,  0,  1,  0,   0,  0,  0,  1 }
    };
    const __m512i pair_swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i half_swap = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __mmask8 row_mask[4] = { 0x88, 0x44, 0x22, 0x11 };
    uint64_t neg_one[FP52_LIMBS];
    vfp2_t L, prod, pair, sum, cross, row_sum;

    theta_chain_neg_one_52(neg_one);
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->c.re.limb[i] = VZERO;
        out->c.im.limb[i] = VZERO;
    }

    for (int row = 0; row < 4; row++) {
        const int c0 = M[matrix_idx][4 * row + 0];
        const int c1 = M[matrix_idx][4 * row + 1];
        const int c2 = M[matrix_idx][4 * row + 2];
        const int c3 = M[matrix_idx][4 * row + 3];

        // L = row(M) | row(M). R = x0|y0|z0|t0|x1|y1|z1|t1.
        for (int i = 0; i < FP52_LIMBS; i++) {
            L.re.limb[i] = VSET(theta_chain_coeff_re_limb(c0, i, neg_one),
                                theta_chain_coeff_re_limb(c1, i, neg_one),
                                theta_chain_coeff_re_limb(c2, i, neg_one),
                                theta_chain_coeff_re_limb(c3, i, neg_one),
                                theta_chain_coeff_re_limb(c0, i, neg_one),
                                theta_chain_coeff_re_limb(c1, i, neg_one),
                                theta_chain_coeff_re_limb(c2, i, neg_one),
                                theta_chain_coeff_re_limb(c3, i, neg_one));
            L.im.limb[i] = VSET(theta_chain_coeff_im_limb(c0, i, neg_one),
                                theta_chain_coeff_im_limb(c1, i, neg_one),
                                theta_chain_coeff_im_limb(c2, i, neg_one),
                                theta_chain_coeff_im_limb(c3, i, neg_one),
                                theta_chain_coeff_im_limb(c0, i, neg_one),
                                theta_chain_coeff_im_limb(c1, i, neg_one),
                                theta_chain_coeff_im_limb(c2, i, neg_one),
                                theta_chain_coeff_im_limb(c3, i, neg_one));
        }

        fp2_mul_8x1x1w(&prod, &L, &P->c);           // prod = mij * Pj for both packed points.
        for (int i = 0; i < FP52_LIMBS; i++) {
            pair.re.limb[i] = VPERMV(pair_swap, prod.re.limb[i]);
            pair.im.limb[i] = VPERMV(pair_swap, prod.im.limb[i]);
        }
        fp2_add_8x1x1w(&sum, &prod, &pair);         // sum adjacent pairs inside each point half.
        for (int i = 0; i < FP52_LIMBS; i++) {
            cross.re.limb[i] = VPERMV(half_swap, sum.re.limb[i]);
            cross.im.limb[i] = VPERMV(half_swap, sum.im.limb[i]);
        }
        fp2_add_8x1x1w_raw(&row_sum, &sum, &cross); // row_sum [4p], final splitting consumers reset by sqr/mul.
        for (int i = 0; i < FP52_LIMBS; i++) {
            out->c.re.limb[i] = VMBLEND(row_mask[row], out->c.re.limb[i], row_sum.re.limb[i]);
            out->c.im.limb[i] = VMBLEND(row_mask[row], out->c.im.limb[i], row_sum.im.limb[i]);
        }
    }
}

static void
theta_chain_high_half_to_1x4x2x1w(fp8_52 *out, const theta_point_2x52_t *in)
{
    const __m512i high_dup = VSET(7, 7, 6, 6, 5, 5, 4, 4);

    for (int i = 0; i < FP52_LIMBS; i++) {
        const __m512i re = VPERMV(high_dup, in->c.re.limb[i]);
        const __m512i im = VPERMV(high_dup, in->c.im.limb[i]);
        out->limb[i] = VMBLEND(0xaa, re, im);
    }
}

static void
theta_chain_precomp_from_high_null_2x52(vfp2_t *dual_products,
                                        vfp2_t *null_products,
                                        const theta_point_2x52_t *current_null)
{
    fp8_52 A4, null4, dual4;
    const __m512i re_idx = VSET(6, 4, 2, 0, 6, 4, 2, 0);
    const __m512i im_idx = VSET(7, 5, 3, 1, 7, 5, 3, 1);

    theta_chain_high_half_to_1x4x2x1w(&A4, current_null);
    theta_precomp_1x4x2x1w_3m1s(&null4, &dual4, &A4);
    for (int i = 0; i < FP52_LIMBS; i++) {
        null_products->re.limb[i] = VPERMV(re_idx, null4.limb[i]);
        null_products->im.limb[i] = VPERMV(im_idx, null4.limb[i]);
        dual_products->re.limb[i] = VPERMV(re_idx, dual4.limb[i]);
        dual_products->im.limb[i] = VPERMV(im_idx, dual4.limb[i]);
    }
}

static void
theta_chain_keep_high_half_2x52(theta_point_2x52_t *out, const theta_point_2x52_t *in)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->c.re.limb[i] = VMBLEND(0x0f, in->c.re.limb[i], VZERO);
        out->c.im.limb[i] = VMBLEND(0x0f, in->c.im.limb[i], VZERO);
    }
}

static void
theta_chain_first_gluing_state_2x52(theta_point_2x52_t *current_null,
                                    vfp2_t *current_dual_products,
                                    vfp2_t *current_null_products,
                                    theta_point_2x52_t *gluing_I,
                                    const vfp2_t *L)
{
    fp2_52t alpha, beta, gamma, inv[3], one, zero;
    fp2_52t null_num[8], null_mul[8], I_num[8], I_mul[8];
    theta_point_2x52_t pre_hadamard;
    vfp2_t numv, mulv;

    theta_chain_get_logical_channel_8x1x1w(&alpha, L, 0);
    theta_chain_get_logical_channel_8x1x1w(&beta, L, 1);
    theta_chain_get_logical_channel_8x1x1w(&gamma, L, 2);
    // L = alpha | beta | gamma | eta | alpha_i | gamma | beta | 0.
    // The first 0A uses H(1, beta/alpha, gamma/alpha, 0);
    // the gluing frame uses I=(1, alpha/beta, alpha/gamma, 0).
    inv[0] = alpha;
    inv[1] = beta;
    inv[2] = gamma;
    fp2_52_batched_inv(inv, 3);
    theta_chain_fp2_set_one_52(&one);
    theta_chain_fp2_set_zero_52(&zero);

    // First gluing codomain has zero_idx = 3:
    // pre-H null = (1, beta/alpha, gamma/alpha, 0).
    null_num[0] = one;   null_mul[0] = one;
    null_num[1] = beta;  null_mul[1] = inv[0];
    null_num[2] = gamma; null_mul[2] = inv[0];
    null_num[3] = zero;  null_mul[3] = one;
    for (int i = 4; i < 8; i++) {
        null_num[i] = zero;
        null_mul[i] = one;
    }
    theta_chain_pack8_8x1x1w(&numv, null_num);
    theta_chain_pack8_8x1x1w(&mulv, null_mul);
    fp2_mul_8x1x1w(&pre_hadamard.c, &numv, &mulv);
    theta_chain_hadamard_2x52(current_null, &pre_hadamard);
    theta_chain_keep_high_half_2x52(current_null, current_null);
    theta_chain_precomp_from_high_null_2x52(current_dual_products, current_null_products, current_null);

    // Special gluing eval uses I = (1, alpha/beta, alpha/gamma, 0), duplicated.
    I_num[0] = one;   I_mul[0] = one;
    I_num[1] = alpha; I_mul[1] = inv[1];
    I_num[2] = alpha; I_mul[2] = inv[2];
    I_num[3] = zero;  I_mul[3] = one;
    for (int i = 4; i < 8; i++) {
        I_num[i] = I_num[i - 4];
        I_mul[i] = I_mul[i - 4];
    }
    theta_chain_pack8_8x1x1w(&numv, I_num);
    theta_chain_pack8_8x1x1w(&mulv, I_mul);
    fp2_mul_8x1x1w(&gluing_I->c, &numv, &mulv);
}

static void
theta_chain_broadcast_eval_I_2x52(theta_point_2x52_t *out, const theta_point_2x52_t *BI)
{
    const __m512i low_to_both = VSET(3, 2, 1, 0, 3, 2, 1, 0);

    for (int i = 0; i < FP52_LIMBS; i++) {
        out->c.re.limb[i] = VPERMV(low_to_both, BI->c.re.limb[i]);
        out->c.im.limb[i] = VPERMV(low_to_both, BI->c.im.limb[i]);
    }
}

static int
theta_chain_apply_final_splitting_2x52(vfp2_t out[HD_OPT_CHAIN_FIXED_SLOTS],
                                 fp8_52 *out_curve,
                                 const theta_point_2x52_t slots[3],
                                 const theta_point_2x52_t *current_null)
{
    int split_i = -1, split_j = -1;
    const int found = get_index_splitting_1x(&split_i, &split_j, current_null);
    if (!found) {
        return 0;
    }

    const int matrix_idx = theta_chain_splitting_matrix_index(split_i, split_j);
    if (matrix_idx < 0) {
        return 0;
    }

    theta_point_2x52_t B0, B0_slot, product_slot;
    fp8_52 B0_4x;

    // B0 = M * current_null. Only the high half of current_null is live here.
    theta_chain_apply_splitting_slot_2x52(&B0, current_null, matrix_idx);
    theta_chain_high_half_to_1x4x2x1w(&B0_4x, &B0);
    theta_to_product_1x4x2x1w(out_curve, &B0_4x);
    theta_chain_duplicate_high_half_2x(&B0_slot, &B0);

    for (int slot = 0; slot < 3; slot++) {
        // P_product = M * P, then write two Montgomery product points in RADIX-52.
        theta_chain_apply_splitting_slot_2x52(&product_slot, &slots[slot], matrix_idx);
        theta_product_point_to_montgomery_2x(&out[slot], &product_slot, &B0_slot);
    }
    return 1;
}

static int
theta_chain_compute_glued_2x52(vfp2_t out[HD_OPT_CHAIN_FIXED_SLOTS],
                               fp8_52 *out_curve,
                               theta_point_2x52_t slots[HD_OPT_CHAIN_FIXED_SLOTS + HD_OPT_CHAIN_MAX_STACK],
                               uint16_t level[HD_OPT_CHAIN_MAX_STACK],
                               size_t stack_len,
                               const theta_point_2x52_t *current_null,
                               const vfp2_t *current_dual_products,
                               const vfp2_t *current_null_products,
                               int n,
                               const int *strategy,
                               int strategy_index,
                               int adjusting)
{
    theta_point_2x52_t current_null_work = *current_null;
    vfp2_t current_dual_products_work = *current_dual_products;
    vfp2_t current_null_products_work = *current_null_products;
    size_t stack = stack_len;
    int strategy_pos = strategy_index;

    if (adjusting != 0 || n < 2 || stack == 0 || stack > HD_OPT_CHAIN_MAX_STACK) {
        return 0;
    }

    // Continue from the gluing handoff through n-1 generic 8-torsion rounds.
    for (int round = 0; round < n - 1; round++) {
        int level_sum = 0;
        for (size_t i = 0; i < stack; i++) {
            level_sum += level[i];
        }

        const int target = n - round - 2;
        // Push along the strategy until the top stack point has the target level.
        while (level_sum != target) {
            if (strategy == 0 || stack >= HD_OPT_CHAIN_MAX_STACK) {
                return 0;
            }
            const int d = strategy[strategy_pos];
            if (d <= 0 || level_sum + d > target) {
                return 0;
            }

            slots[HD_OPT_CHAIN_FIXED_SLOTS + stack] = slots[HD_OPT_CHAIN_FIXED_SLOTS + stack - 1];
            for (int j = 0; j < d; j++) {
                theta_dbl_2x(&slots[HD_OPT_CHAIN_FIXED_SLOTS + stack],
                             &slots[HD_OPT_CHAIN_FIXED_SLOTS + stack],
                             &current_dual_products_work,
                             &current_null_products_work);
            }
            level[stack] = (uint16_t)d;
            level_sum += d;
            strategy_pos++;
            stack++;
        }
        if (stack == 0) {
            return 0;
        }

        theta_point_2x52_t T8 = slots[HD_OPT_CHAIN_FIXED_SLOTS + stack - 1];
        theta_point_2x52_t BI, I2;

        const int input_is_dual_frame = 0;
        const int output_has_hadamard = (round < n - 2);
        // Compute the next codomain B and frame I; final round skips the trailing H.
        theta_codomain_8torsion_1x4x2x1w_3m4(&BI,
                                             &T8,
                                             &current_dual_products_work,
                                             input_is_dual_frame,
                                             output_has_hadamard);

        stack--;
        theta_chain_broadcast_eval_I_2x52(&I2, &BI);
        const size_t active_slots = HD_OPT_CHAIN_FIXED_SLOTS + stack;
        // Evaluate fixed slots plus remaining stack slots under the new frame.
        if (output_has_hadamard) {
            generic_eval_hp(slots, 2 * active_slots, &I2);
        } else {
            generic_eval_hp_no_h(slots, 2 * active_slots, &I2);
        }

        theta_chain_keep_high_half_2x52(&current_null_work, &BI);
        if (round + 1 < n - 1) {
            // Refresh null/dual products from the new high-half null point.
            theta_chain_precomp_from_high_null_2x52(&current_dual_products_work,
                                                    &current_null_products_work,
                                                    &current_null_work);
        }
    }

    // Convert final theta coordinates back to product Montgomery coordinates.
    return theta_chain_apply_final_splitting_2x52(out, out_curve, slots, &current_null_work);
}

int
theta_chain_prepare_affine_A_52(fp2_52t A_aff[2],
                                const fp2_52t A[2],
                                const fp2_52t C[2])
{
    fp2_52t inv[2];

    if (A_aff == 0 || A == 0 || C == 0 ||
        fp2_52_is_zero(&C[0]) || fp2_52_is_zero(&C[1])) {
        return 0;
    }

    inv[0] = C[0];
    inv[1] = C[1];
    fp2_52_batched_inv(inv, 2);
    fp2_52_mul(&A_aff[0], &A[0], &inv[0]);
    fp2_52_mul(&A_aff[1], &A[1], &inv[1]);
    fp2_52_normalize(&A_aff[0]);
    fp2_52_normalize(&A_aff[1]);
    return 1;
}

static int
theta_chain_prepare_compute1x_inputs_52_core(fp8_52 *kernel_X,
                                             fp8_52 *kernel_Z,
                                             fp8_52 *A24,
                                             fp8_52 *C24,
                                             fp8_52 *A_lift,
                                             fp8_52 *xP,
                                             fp8_52 *yP,
                                             fp2_52t A_aff_out[2],
                                             const fp2_52t A_aff_in[2],
                                             const fp2_52t A[2],
                                             const fp2_52t C[2],
                                             const ec_point_52t kernel[4],
                                             const ec_point_52t t1m2[2])
{
    fp2_52t inv[8], A_aff[2], xP52[4], yP52[4], a24[4], c24[4];
    fp2_52t kernel_X52[4], kernel_Z52[4], A_lift52[4], t52, c2;
    fp2_52t x_seed52[2], inv_2yP52[2], xQ52[2], xPmQ52[2], recovered_yQ52[2];
    fp8_52 x_seed2, inv_2yP2, xQ2, xPmQ2, A2, recovered_yQ2;
    int inv_offset = 0;
    int inv_len;

    if (kernel_X == 0 || kernel_Z == 0 || A24 == 0 || C24 == 0 ||
        A_lift == 0 || xP == 0 || yP == 0 || A == 0 || C == 0 ||
        kernel == 0 || t1m2 == 0 ||
        fp2_52_is_zero(&C[0]) || fp2_52_is_zero(&C[1])) {
        return 0;
    }

    if (A_aff_in == 0) {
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
    inv_len = inv_offset + 6;
    // Batch inversion covers optional C values, all four kernel Zs, and both T1m2.Z values.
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
    // Normalize kernel x-coordinates; lanes 0/1 are P seeds and 2/3 are Q seeds.
    for (int lane = 0; lane < 4; lane++) {
        fp2_52_mul(&xP52[lane], &kernel[lane].X, &inv[inv_offset + lane]);
        fp2_52_normalize(&xP52[lane]);
    }
    fp2_52_mul(&xPmQ52[0], &t1m2[0].X, &inv[inv_offset + 4]);
    fp2_52_mul(&xPmQ52[1], &t1m2[1].X, &inv[inv_offset + 5]);
    fp2_52_normalize(&xPmQ52[0]);
    fp2_52_normalize(&xPmQ52[1]);

    // Recover y(P) by sqrt for the two seed points, then recover y(Q) from
    // x(P), y(P), x(Q), and x(P-Q) using the Okeya-Sakurai-style helper.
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
    theta_chain_pack2_fp8_52(&x_seed2, x_seed52);
    theta_chain_pack2_fp8_52(&inv_2yP2, inv_2yP52);
    theta_chain_pack2_fp8_52(&xQ2, xQ52);
    theta_chain_pack2_fp8_52(&xPmQ2, xPmQ52);
    theta_chain_pack2_fp8_52(&A2, A_aff);
    recover_y_from_p_and_pmQ_2x4x1w(&recovered_yQ2, &x_seed2, &inv_2yP2, &xQ2, &xPmQ2, &A2);
    theta_chain_unpack2_fp8_52(recovered_yQ52, &recovered_yQ2);
    yP52[2] = recovered_yQ52[0];
    yP52[3] = recovered_yQ52[1];

    for (int lane = 0; lane < 4; lane++) {
        kernel_X52[lane] = kernel[lane].X;
        kernel_Z52[lane] = kernel[lane].Z;
        A_lift52[lane] = A_aff[lane & 1];
    }
    // Pack kernel_X/Z, affine A_lift, and recovered xP/yP into 4x2x1w lanes.
    theta_chain_pack4_fp8_52(kernel_X, kernel_X52);
    theta_chain_pack4_fp8_52(kernel_Z, kernel_Z52);
    theta_chain_pack4_fp8_52(A_lift, A_lift52);
    theta_chain_pack4_fp8_52(xP, xP52);
    theta_chain_pack4_fp8_52(yP, yP52);

    // Pack A24=A+2C and C24=4C as E1|E2|E1|E2 for the curve-side kernels.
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
    theta_chain_pack4_fp8_52(A24, a24);
    theta_chain_pack4_fp8_52(C24, c24);
    return 1;
}

int
theta_chain_prepare_compute1x_inputs_52_with_affine_A(fp8_52 *kernel_X,
                                                      fp8_52 *kernel_Z,
                                                      fp8_52 *A24,
                                                      fp8_52 *C24,
                                                      fp8_52 *A_lift,
                                                      fp8_52 *xP,
                                                      fp8_52 *yP,
                                                      fp2_52t A_aff_out[2],
                                                      const fp2_52t A[2],
                                                      const fp2_52t C[2],
                                                      const ec_point_52t kernel[4],
                                                      const ec_point_52t t1m2[2])
{
    return theta_chain_prepare_compute1x_inputs_52_core(kernel_X,
                                                        kernel_Z,
                                                        A24,
                                                        C24,
                                                        A_lift,
                                                        xP,
                                                        yP,
                                                        A_aff_out,
                                                        0,
                                                        A,
                                                        C,
                                                        kernel,
                                                        t1m2);
}

int
theta_chain_prepare_compute1x_inputs_52(fp8_52 *kernel_X,
                                        fp8_52 *kernel_Z,
                                        fp8_52 *A24,
                                        fp8_52 *C24,
                                        fp8_52 *A_lift,
                                        fp8_52 *xP,
                                        fp8_52 *yP,
                                        const fp2_52t A[2],
                                        const fp2_52t C[2],
                                        const ec_point_52t kernel[4],
                                        const ec_point_52t t1m2[2])
{
    return theta_chain_prepare_compute1x_inputs_52_with_affine_A(kernel_X,
                                                                 kernel_Z,
                                                                 A24,
                                                                 C24,
                                                                 A_lift,
                                                                 xP,
                                                                 yP,
                                                                 0,
                                                                 A,
                                                                 C,
                                                                 kernel,
                                                                 t1m2);
}

int
theta_chain_prepare_compute1x_inputs_52_with_precomputed_affine_A(
    fp8_52 *kernel_X,
    fp8_52 *kernel_Z,
    fp8_52 *A24,
    fp8_52 *C24,
    fp8_52 *A_lift,
    fp8_52 *xP,
    fp8_52 *yP,
    const fp2_52t A[2],
    const fp2_52t C[2],
    const fp2_52t A_aff[2],
    const ec_point_52t kernel[4],
    const ec_point_52t t1m2[2])
{
    return theta_chain_prepare_compute1x_inputs_52_core(kernel_X,
                                                        kernel_Z,
                                                        A24,
                                                        C24,
                                                        A_lift,
                                                        xP,
                                                        yP,
                                                        0,
                                                        A_aff,
                                                        A,
                                                        C,
                                                        kernel,
                                                        t1m2);
}

int
theta_chain_prepare_compute1x_inputs_with_affine_A(fp8_52 *kernel_X,
                                                   fp8_52 *kernel_Z,
                                                   fp8_52 *A24,
                                                   fp8_52 *C24,
                                                   fp8_52 *A_lift,
                                                   fp8_52 *xP,
                                                   fp8_52 *yP,
                                                   fp2_52t A_aff_out[2],
                                                   theta_chain_eval_point_52t eval52[6],
                                                   const theta_couple_curve_t *E12,
                                                   const theta_couple_point_t *T1,
                                                   const theta_couple_point_t *T2,
                                                   const theta_couple_point_t *T1m2,
                                                   const theta_couple_point_t eval_input[6])
{
    fp2_52t A[2], C[2];
    ec_point_52t kernel[4], t1m2[2];

    if (eval52 == 0 || E12 == 0 || T1 == 0 || T2 == 0 || T1m2 == 0 || eval_input == 0) {
        return 0;
    }

    theta_chain_fp2_64to52(&A[0], &E12->E1.A);
    theta_chain_fp2_64to52(&A[1], &E12->E2.A);
    theta_chain_fp2_64to52(&C[0], &E12->E1.C);
    theta_chain_fp2_64to52(&C[1], &E12->E2.C);
    ec64to52(&kernel[0], &T1->P1);
    ec64to52(&kernel[1], &T1->P2);
    ec64to52(&kernel[2], &T2->P1);
    ec64to52(&kernel[3], &T2->P2);
    ec64to52(&t1m2[0], &T1m2->P1);
    ec64to52(&t1m2[1], &T1m2->P2);
    for (int point = 0; point < 6; point++) {
        ec64to52(&eval52[point].P1, &eval_input[point].P1);
        ec64to52(&eval52[point].P2, &eval_input[point].P2);
    }

    return theta_chain_prepare_compute1x_inputs_52_with_affine_A(kernel_X,
                                                                 kernel_Z,
                                                                 A24,
                                                                 C24,
                                                                 A_lift,
                                                                 xP,
                                                                 yP,
                                                                 A_aff_out,
                                                                 A,
                                                                 C,
                                                                 kernel,
                                                                 t1m2);
}

int
theta_chain_prepare_compute1x_inputs_with_precomputed_affine_A(
    fp8_52 *kernel_X,
    fp8_52 *kernel_Z,
    fp8_52 *A24,
    fp8_52 *C24,
    fp8_52 *A_lift,
    fp8_52 *xP,
    fp8_52 *yP,
    theta_chain_eval_point_52t eval52[6],
    const theta_couple_curve_t *E12,
    const fp2_52t A_aff[2],
    const theta_couple_point_t *T1,
    const theta_couple_point_t *T2,
    const theta_couple_point_t *T1m2,
    const theta_couple_point_t eval_input[6])
{
    fp2_52t A[2], C[2];
    ec_point_52t kernel[4], t1m2[2];

    if (eval52 == 0 || E12 == 0 || A_aff == 0 ||
        T1 == 0 || T2 == 0 || T1m2 == 0 || eval_input == 0) {
        return 0;
    }

    theta_chain_fp2_64to52(&A[0], &E12->E1.A);
    theta_chain_fp2_64to52(&A[1], &E12->E2.A);
    theta_chain_fp2_64to52(&C[0], &E12->E1.C);
    theta_chain_fp2_64to52(&C[1], &E12->E2.C);
    ec64to52(&kernel[0], &T1->P1);
    ec64to52(&kernel[1], &T1->P2);
    ec64to52(&kernel[2], &T2->P1);
    ec64to52(&kernel[3], &T2->P2);
    ec64to52(&t1m2[0], &T1m2->P1);
    ec64to52(&t1m2[1], &T1m2->P2);
    for (int point = 0; point < 6; point++) {
        ec64to52(&eval52[point].P1, &eval_input[point].P1);
        ec64to52(&eval52[point].P2, &eval_input[point].P2);
    }

    return theta_chain_prepare_compute1x_inputs_52_with_precomputed_affine_A(
        kernel_X,
        kernel_Z,
        A24,
        C24,
        A_lift,
        xP,
        yP,
        A,
        C,
        A_aff,
        kernel,
        t1m2);
}

int
theta_chain_prepare_compute1x_inputs(fp8_52 *kernel_X,
                                      fp8_52 *kernel_Z,
                                      fp8_52 *A24,
                                      fp8_52 *C24,
                                      fp8_52 *A_lift,
                                      fp8_52 *xP,
                                      fp8_52 *yP,
                                      theta_chain_eval_point_52t eval52[6],
                                      const theta_couple_curve_t *E12,
                                      const theta_couple_point_t *T1,
                                      const theta_couple_point_t *T2,
                                      const theta_couple_point_t *T1m2,
                                      const theta_couple_point_t eval_input[6])
{
    return theta_chain_prepare_compute1x_inputs_with_affine_A(kernel_X,
                                                              kernel_Z,
                                                              A24,
                                                              C24,
                                                              A_lift,
                                                              xP,
                                                              yP,
                                                              0,
                                                              eval52,
                                                              E12,
                                                              T1,
                                                              T2,
                                                              T1m2,
                                                              eval_input);
}

static int
theta_chain_prepare_gluing_handoff(theta_chain_gluing_debug_t *debug,
                                   const fp8_52 *kernel_X,
                                   const fp8_52 *kernel_Z,
                                   const fp8_52 *A24,
                                   const fp8_52 *C24,
                                   const fp8_52 *A_lift,
                                   const fp8_52 *xP,
                                   const fp8_52 *yP,
                                   const theta_chain_eval_point_52t eval[6],
                                   int e,
                                   const int *strategy)
{
    vfp2_t N4[HD_THETA_MATRIX_4X_ROWS][HD_THETA_MATRIX_COLUMNS];
    vfp2_t N[HD_THETA_MATRIX_COLUMNS];
    vfp2_t fixed_eval[HD_OPT_CHAIN_FIXED_SLOTS][HD_THETA_PRODUCT_2X_WORDS];
    vfp2_t kernel_product[HD_THETA_PRODUCT_2X_WORDS];
    theta_point_2x52_t slots[HD_OPT_CHAIN_FIXED_SLOTS + HD_OPT_CHAIN_MAX_STACK];
    theta_point_2x52_t current_null, gluing_I;
    vfp2_t current_dual_products, current_null_products;
    fp8_52 stack_X[HD_OPT_CHAIN_MAX_STACK], stack_Z[HD_OPT_CHAIN_MAX_STACK];
    fp8_52 stack_Xp[HD_OPT_CHAIN_MAX_STACK], stack_Zp[HD_OPT_CHAIN_MAX_STACK];
    fp8_52 K8JX, K8JY, K8JZ, K1JX, K1JY, K1JZ;
    uint16_t level_work[HD_OPT_CHAIN_MAX_STACK] = { 0 };
    vfp2_t L;
    vfp2_t yyxx;
    size_t gluing_stack_len = 1;
    int level_sum = 0;
    int strategy_index = 0;

    if (debug == 0 || kernel_X == 0 || kernel_Z == 0 ||
        A24 == 0 || C24 == 0 || A_lift == 0 || xP == 0 || yP == 0 || eval == 0 ||
        e < 2 || strategy == 0) {
        return 0;
    }

    // The caller owns all RADIX-64 work needed to form xP/yP and affine A_lift.
    // This chain body consumes packed RADIX-52 inputs only.
    stack_X[0] = *kernel_X;
    stack_Z[0] = *kernel_Z;
    xDBL_4x2x1x1w(&stack_Xp[0], &stack_Zp[0], kernel_X, kernel_Z, A24, C24);
    level_work[0] = 0;
    // Build the x-only strategy stack in packed 4x2x1w form.  Each entry also
    // keeps its adjacent successor stack_Xp/Zp for later y-lifting.
    while (level_sum != e - 1) {
        if (strategy_index >= e + 10 || gluing_stack_len >= HD_OPT_CHAIN_MAX_STACK) {
            return 0;
        }
        const int d = strategy[strategy_index];
        if (d <= 0 || level_sum + d > e - 1) {
            return 0;
        }

        stack_X[gluing_stack_len] = stack_X[gluing_stack_len - 1];
        stack_Z[gluing_stack_len] = stack_Z[gluing_stack_len - 1];
        stack_Xp[gluing_stack_len] = stack_Xp[gluing_stack_len - 1];
        stack_Zp[gluing_stack_len] = stack_Zp[gluing_stack_len - 1];
        for (int j = 0; j < d; j++) {
            xDBLADD_4x2x1x1w(&stack_X[gluing_stack_len],
                              &stack_Z[gluing_stack_len],
                              &stack_Xp[gluing_stack_len],
                              &stack_Zp[gluing_stack_len],
                              kernel_X,
                              kernel_Z,
                              A24,
                              C24);
        }
        level_work[gluing_stack_len] = (uint16_t)d;
        level_sum += d;
        strategy_index++;
        gluing_stack_len++;
    }
    if (gluing_stack_len <= 1 || gluing_stack_len > HD_OPT_CHAIN_MAX_STACK) {
        return 0;
    }
    const size_t generic_stack_len = gluing_stack_len - 1;

    // Top 8-torsion point: build N, ProductToTheta input, lowlat L, then the
    // first theta null point 0A and the special eval frame I.
    gluing_changeofbasis_packed_1x8x1x1w(N4,
                                          &stack_X[gluing_stack_len - 1],
                                          &stack_Z[gluing_stack_len - 1],
                                          A24,
                                          C24);
    theta_chain_change_matrix_2x_from_4x(N, N4);
    theta_chain_product_point_from_4x2x1w(kernel_product,
                                          &stack_X[gluing_stack_len - 1],
                                          &stack_Z[gluing_stack_len - 1]);
    gluing_codomain_lowlat_1x8x1x1w(&L, kernel_product, N);
    theta_chain_first_gluing_state_2x52(&current_null,
                                        &current_dual_products,
                                        &current_null_products,
                                        &gluing_I,
                                        &L);

    // Fixed six eval points enter through gluing_eval_special_2x in three 2x batches.
    for (int batch = 0; batch < HD_OPT_CHAIN_FIXED_SLOTS; batch++) {
        fp2_52t X1[2], Z1[2], X2[2], Z2[2];

        for (int p = 0; p < 2; p++) {
            const theta_chain_eval_point_52t *E = &eval[2 * batch + p];
            int zero1 = 1;
            int zero2 = 1;

            X1[p] = E->P1.X;
            Z1[p] = E->P1.Z;
            X2[p] = E->P2.X;
            Z2[p] = E->P2.Z;
            for (int i = 0; i < FP52_LIMBS; i++) {
                zero1 &= (X1[p].re[i] == 0 && X1[p].im[i] == 0 &&
                          Z1[p].re[i] == 0 && Z1[p].im[i] == 0);
                zero2 &= (X2[p].re[i] == 0 && X2[p].im[i] == 0 &&
                          Z2[p].re[i] == 0 && Z2[p].im[i] == 0);
            }
            if (zero1) {
                for (int i = 0; i < FP52_LIMBS; i++) {
                    X1[p].re[i] = ONE_52[i];
                    X1[p].im[i] = 0;
                }
            }
            if (zero2) {
                for (int i = 0; i < FP52_LIMBS; i++) {
                    X2[p].re[i] = ONE_52[i];
                    X2[p].im[i] = 0;
                }
            }
        }
        for (int i = 0; i < FP52_LIMBS; i++) {
            fixed_eval[batch][HD_THETA_PRODUCT_LEFT].re.limb[i] =
                VSET(X1[0].re[i], X1[0].re[i], Z1[0].re[i], Z1[0].re[i],
                     X1[1].re[i], X1[1].re[i], Z1[1].re[i], Z1[1].re[i]);
            fixed_eval[batch][HD_THETA_PRODUCT_LEFT].im.limb[i] =
                VSET(X1[0].im[i], X1[0].im[i], Z1[0].im[i], Z1[0].im[i],
                     X1[1].im[i], X1[1].im[i], Z1[1].im[i], Z1[1].im[i]);
            fixed_eval[batch][HD_THETA_PRODUCT_RIGHT].re.limb[i] =
                VSET(X2[0].re[i], Z2[0].re[i], X2[0].re[i], Z2[0].re[i],
                     X2[1].re[i], Z2[1].re[i], X2[1].re[i], Z2[1].re[i]);
            fixed_eval[batch][HD_THETA_PRODUCT_RIGHT].im.limb[i] =
                VSET(X2[0].im[i], Z2[0].im[i], X2[0].im[i], Z2[0].im[i],
                     X2[1].im[i], Z2[1].im[i], X2[1].im[i], Z2[1].im[i]);
        }
    }
    for (int slot = 0; slot < HD_OPT_CHAIN_FIXED_SLOTS; slot++) {
        gluing_eval_special_2x(&slots[slot], fixed_eval[slot], &gluing_I, N);
    }

    // Lift the top stack entry once; it is the second argument for ordinary gluing eval.
    lift_point_from_y_and_next_4x2x1w(&K8JX, &K8JY, &K8JZ,
                                      xP,
                                      yP,
                                      &stack_X[gluing_stack_len - 1],
                                      &stack_Z[gluing_stack_len - 1],
                                      &stack_Xp[gluing_stack_len - 1],
                                      &stack_Zp[gluing_stack_len - 1],
                                      A_lift);
    for (int i = 0; i < FP52_LIMBS; i++) {
        const __m512i k1_to_both = VSET(7, 6, 5, 4, 7, 6, 5, 4);

        K1JX.limb[i] = VPERMV(k1_to_both, K8JX.limb[i]);
        K1JY.limb[i] = VPERMV(k1_to_both, K8JY.limb[i]);
        K1JZ.limb[i] = VPERMV(k1_to_both, K8JZ.limb[i]);
    }
    {
        fp2_52t gamma, eta;

        theta_chain_get_logical_channel_8x1x1w(&gamma, &L, 2);
        theta_chain_get_logical_channel_8x1x1w(&eta, &L, 3);
        for (int i = 0; i < FP52_LIMBS; i++) {
            yyxx.re.limb[i] = VSET(eta.re[i], eta.re[i], gamma.re[i], gamma.re[i],
                                   eta.re[i], eta.re[i], gamma.re[i], gamma.re[i]);
            yyxx.im.limb[i] = VSET(eta.im[i], eta.im[i], gamma.im[i], gamma.im[i],
                                   eta.im[i], eta.im[i], gamma.im[i], gamma.im[i]);
        }
    }
    for (size_t slot = 0; slot < generic_stack_len; slot++) {
        fp8_52 PX, PY, PZ;

        // Lift each remaining x-only stack point and evaluate it through ordinary gluing.
        lift_point_from_y_and_next_4x2x1w(&PX, &PY, &PZ,
                                          xP,
                                          yP,
                                          &stack_X[slot],
                                          &stack_Z[slot],
                                          &stack_Xp[slot],
                                          &stack_Zp[slot],
                                          A_lift);
        gluing_eval_2x(&slots[HD_OPT_CHAIN_FIXED_SLOTS + slot],
                       &PX,
                       &PY,
                       &PZ,
                       &K1JX,
                       &K1JY,
                       &K1JZ,
                       A_lift,
                       &yyxx,
                       N);
    }

    // Store the complete handoff so compute_glued can continue the generic chain.
    debug->current_null = current_null;
    debug->current_dual_products = current_dual_products;
    debug->current_null_products = current_null_products;
    debug->gluing_I = gluing_I;
    for (size_t slot = 0; slot < HD_OPT_CHAIN_FIXED_SLOTS + generic_stack_len; slot++) {
        debug->slots[slot] = slots[slot];
    }
    for (size_t slot = 0; slot < generic_stack_len; slot++) {
        debug->level[slot] = level_work[slot];
    }
    debug->generic_stack_len = generic_stack_len;
    debug->strategy_index = strategy_index;
    return 1;
}
int
theta_chain_debug_gluing_handoff(theta_chain_gluing_debug_t *debug,
                                     const fp8_52 *kernel_X,
                                     const fp8_52 *kernel_Z,
                                     const fp8_52 *A24,
                                     const fp8_52 *C24,
                                     const fp8_52 *A_lift,
                                     const fp8_52 *xP,
                                     const fp8_52 *yP,
                                     const theta_chain_eval_point_52t eval[6],
                                     int e,
                                     const int *strategy)
{
    return theta_chain_prepare_gluing_handoff(debug,
                                             kernel_X,
                                             kernel_Z,
                                             A24,
                                             C24,
                                             A_lift,
                                             xP,
                                             yP,
                                             eval,
                                             e,
                                             strategy);
}

int
theta_chain_compute1x(vfp2_t out[HD_OPT_CHAIN_FIXED_SLOTS],
                      fp8_52 *out_curve,
                      const fp8_52 *kernel_X,
                      const fp8_52 *kernel_Z,
                      const fp8_52 *A24,
                      const fp8_52 *C24,
                      const fp8_52 *A_lift,
                      const fp8_52 *xP,
                      const fp8_52 *yP,
                      const theta_chain_eval_point_52t eval[6],
                      int e,
                      const int *strategy)
{
    theta_chain_gluing_debug_t handoff;

    if (out == 0 || out_curve == 0) {
        return 0;
    }
    if (!theta_chain_prepare_gluing_handoff(&handoff,
                                            kernel_X,
                                            kernel_Z,
                                            A24,
                                            C24,
                                            A_lift,
                                            xP,
                                            yP,
                                            eval,
                                            e,
                                            strategy)) {
        return 0;
    }
    return theta_chain_compute_glued_2x52(out,
                                          out_curve,
                                          handoff.slots,
                                          handoff.level,
                                          handoff.generic_stack_len,
                                          &handoff.current_null,
                                          &handoff.current_dual_products,
                                          &handoff.current_null_products,
                                          e,
                                          strategy,
                                          handoff.strategy_index,
                                          0);
}


void
theta_chain_writeback_ec_point_52(ec_point_52t out_curve[2],
                                  ec_point_52t out_point1[6],
                                  ec_point_52t out_point2[6],
                                  const fp8_52 *product_curve,
                                  const vfp2_t product_point[HD_OPT_CHAIN_FIXED_SLOTS])
{
    const int point_ch[2][4] = { { 7, 6, 5, 4 }, { 3, 2, 1, 0 } };

    // product_curve channels 7..0 = A.im, A.re, C.im, C.re, A2.im, A2.re, C2.im, C2.re.
    get_channel_8x1w(out_curve[0].X.re, product_curve, 6);
    get_channel_8x1w(out_curve[0].X.im, product_curve, 7);
    get_channel_8x1w(out_curve[0].Z.re, product_curve, 4);
    get_channel_8x1w(out_curve[0].Z.im, product_curve, 5);
    get_channel_8x1w(out_curve[1].X.re, product_curve, 2);
    get_channel_8x1w(out_curve[1].X.im, product_curve, 3);
    get_channel_8x1w(out_curve[1].Z.re, product_curve, 0);
    get_channel_8x1w(out_curve[1].Z.im, product_curve, 1);

    for (int batch = 0; batch < 3; batch++) {
        for (int point = 0; point < 2; point++) {
            const int out = 2 * batch + point;

            // product_point[batch] point lanes = X1, Z1, X2, Z2 for each packed theta point.
            get_channel_8x1w(out_point1[out].X.re, &product_point[batch].re, point_ch[point][0]);
            get_channel_8x1w(out_point1[out].X.im, &product_point[batch].im, point_ch[point][0]);
            get_channel_8x1w(out_point1[out].Z.re, &product_point[batch].re, point_ch[point][1]);
            get_channel_8x1w(out_point1[out].Z.im, &product_point[batch].im, point_ch[point][1]);
            get_channel_8x1w(out_point2[out].X.re, &product_point[batch].re, point_ch[point][2]);
            get_channel_8x1w(out_point2[out].X.im, &product_point[batch].im, point_ch[point][2]);
            get_channel_8x1w(out_point2[out].Z.re, &product_point[batch].re, point_ch[point][3]);
            get_channel_8x1w(out_point2[out].Z.im, &product_point[batch].im, point_ch[point][3]);
        }
    }
}
