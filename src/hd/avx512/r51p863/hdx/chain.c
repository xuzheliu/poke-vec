#include <curve.h>
#include "hd_opt.h"
#include "fpx.h"

#include <assert.h>
#ifndef NDEBUG
#include <stdio.h>
#endif

/* Each 16-bit plane marks +1, -1, +i, -i in the sixteen coefficients.
 * Bits 4*r+3 .. 4*r hold columns 0..3, matching VSET's lane order.
 * The caller supplies a ten-bit one-hot selector (or zero). */
void
theta_chain_select_splitting_matrix_2x51(vfp2_t matrix[4], uint32_t selector)
{
    static const uint64_t planes[10] = {
        UINT64_C(0x01405415a220088a),
        UINT64_C(0x0000000040000218),
        UINT64_C(0x0000000020000148),
        UINT64_C(0x0000000010000248),
        UINT64_C(0x00000000a3605c9f),
        UINT64_C(0x0000000000002148),
        UINT64_C(0x00000000c65039af),
        UINT64_C(0x000000003650c9af),
        UINT64_C(0x0000000093506caf),
        UINT64_C(0x0000000000001248)
    };
    uint64_t code = 0, borrow = 0;
    __mmask8 pos[4], neg[4], ipos[4], ineg[4];

    for (int k = 0; k < 10; k++) {
        uint64_t mask = 0 - (uint64_t)((selector >> k) & 1u);
        code |= planes[k] & mask;
    }
    for (int row = 0; row < 4; row++) {
        uint8_t p = (code >> (4 * row)) & 15u;
        uint8_t n = (code >> (16 + 4 * row)) & 15u;
        uint8_t ip = (code >> (32 + 4 * row)) & 15u;
        uint8_t in = (code >> (48 + 4 * row)) & 15u;
        pos[row] = p | (p << 4);
        neg[row] = n | (n << 4);
        ipos[row] = ip | (ip << 4);
        ineg[row] = in | (in << 4);
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        uint64_t t = P51[i] - ONE_51[i];
        uint64_t minus = (t - borrow) & FP51_MASK;
        borrow = (P51[i] < ONE_51[i]) | (t < borrow);
        __m512i one = VSET1(ONE_51[i]), neg_one = VSET1(minus);
        for (int row = 0; row < 4; row++) {
            matrix[row].re.limb[i] = VMBLEND(neg[row], VZMOV(pos[row], one), neg_one);
            matrix[row].im.limb[i] = VMBLEND(ineg[row], VZMOV(ipos[row], one), neg_one);
        }
    }
}

static void
theta_chain_apply_splitting_slot_2x51(theta_point_2x51_t *out,
                                      const theta_point_2x51_t *P,
                                      const vfp2_t matrix[4])
{
    const __m512i pair_swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i half_swap = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __mmask8 row_mask[4] = { 0x88, 0x44, 0x22, 0x11 };
    vfp2_t Pwork = P->c;
    vfp2_t prod, pair, sum, cross, row_sum;

    for (int i = 0; i < FP51_LIMBS; i++) {
        out->c.re.limb[i] = VZERO;
        out->c.im.limb[i] = VZERO;
    }

    // Each matrix entry is 0, +/-1, or +/-i, encoded with one component <p.
    // With Pwork <8p, each product is <8p^2 <pR and M8 returns <2p.
    for (int row = 0; row < 4; row++) {
        fp2_mul_8x1x1w(&prod, &matrix[row], &Pwork); // prod = mij * Pj for both packed points.
        for (int i = 0; i < FP51_LIMBS; i++) {
            pair.re.limb[i] = VPERMV(pair_swap, prod.re.limb[i]);
            pair.im.limb[i] = VPERMV(pair_swap, prod.im.limb[i]);
        }
        mp2_add_8x1x1w(&sum, &prod, &pair);         // sum adjacent pairs inside each point half.
        for (int i = 0; i < FP51_LIMBS; i++) {
            cross.re.limb[i] = VPERMV(half_swap, sum.re.limb[i]);
            cross.im.limb[i] = VPERMV(half_swap, sum.im.limb[i]);
        }
        mp2_add_8x1x1w(&row_sum, &sum, &cross); // row_sum <8p; the shared frame is narrowed after packing.
        for (int i = 0; i < FP51_LIMBS; i++) {
            out->c.re.limb[i] = VMBLEND(row_mask[row], out->c.re.limb[i], row_sum.re.limb[i]);
            out->c.im.limb[i] = VMBLEND(row_mask[row], out->c.im.limb[i], row_sum.im.limb[i]);
        }
    }
}

int
gluingisogeny(theta_chain_handoff_51t *handoff,
              theta_chain_gluing_trace_51t *trace,
              const fp8_t *kernel_X,
              const fp8_t *kernel_Z,
              const fp8_t *A24,
              const fp8_t *C24,
              const fp8_t *A_lift,
              const fp8_t *xP,
              const fp8_t *yP,
              const theta_chain_eval_point_51t eval[6],
              int e,
              const int *strategy)
{
    vfp2_t N[THETA_MATRIX_COLUMNS];
    vfp2_t fixed_eval[HD_OPT_CHAIN_FIXED_SLOTS][THETA_PRODUCT_2X_WORDS];
    vfp2_t kernel_product[THETA_PRODUCT_2X_WORDS];
    theta_point_2x51_t current_null, gluing_I;
    vfp2_t current_dual_products, current_null_products;
    vfp2_t stack_xy[HD_OPT_CHAIN_MAX_STACK], stack_tz[HD_OPT_CHAIN_MAX_STACK];
    vfp2_t curve_A, one;
    fp8_t inv3, top_X, top_Z;
    /* R/3 mod p, R = 2^(51*FP51_LIMBS). */
    static const uint64_t third[FP51_LIMBS] = {
        0x2aaaaaaaaaab3ULL, 0x5555555555555ULL, 0x2aaaaaaaaaaaaULL,
        0x5555555555555ULL, 0x2aaaaaaaaaaaaULL, 0x1170b53e073e3ULL,
        0x2aa662f1cb195ULL, 0x5911e82f89cb6ULL, 0x2fee6676ca805ULL,
        0x6a78d383eaddbULL, 0x478dd0053d4c4ULL, 0x19d2293bb24c9ULL,
        0x3da31c72b14c2ULL, 0x28fa17ecda216ULL, 0x0726f3ca67f8fULL,
        0x00d0be203fe9bULL, 0x040a0deb30bf6ULL,
    };
    fp8_t K8JX, K8JY, K8JZ, K1JX, K1JY, K1JZ;
    uint16_t level_work[HD_OPT_CHAIN_MAX_STACK] = { 0 };
    vfp2_t yyxx;
    size_t gluing_stack_len = 1;
    int level_sum = 0;
    int strategy_index = 0;

    if (handoff == 0 || kernel_X == 0 || kernel_Z == 0 ||
        A24 == 0 || C24 == 0 || A_lift == 0 || xP == 0 || yP == 0 || eval == 0 ||
        e < 2 || strategy == 0) {
        return 0;
    }

    // The caller owns all RADIX-64 work needed to form xP/yP and affine A_lift.
    // This chain body consumes packed RADIX-51 inputs only.
    /* Pack affine seeds as four Jacobian points; each retained slot holds
     * XY and 0Z, in the same two-vector layout used by the DBLW schedule. */
    const __m512i xy_re = VSET(6, 14, 4, 12, 2, 10, 0, 8);
    const __m512i xy_im = VSET(7, 15, 5, 13, 3, 11, 1, 9);
    const __m512i a_re = VSET(6, 4, 6, 4, 2, 0, 2, 0);
    const __m512i a_im = VSET(7, 5, 7, 5, 3, 1, 3, 1);
    for (int i = 0; i < FP51_LIMBS; i++) {
        stack_xy[0].re.limb[i] = _mm512_permutex2var_epi64(xP->limb[i], xy_re, yP->limb[i]);
        stack_xy[0].im.limb[i] = _mm512_permutex2var_epi64(xP->limb[i], xy_im, yP->limb[i]);
#ifdef POKE_COMPARE_SQISIGN
        stack_tz[0].re.limb[i] = VZMOV(0x55, kernel_Z->limb[i]);
        stack_tz[0].im.limb[i] = VZPERM(0x55, kernel_Z->limb[i], 0xf5);
#else
        stack_tz[0].re.limb[i] = VSET(0, ONE_51[i], 0, ONE_51[i], 0, ONE_51[i], 0, ONE_51[i]);
        stack_tz[0].im.limb[i] = VZERO;
#endif
        curve_A.re.limb[i] = VPERMV(a_re, A_lift->limb[i]);
        curve_A.im.limb[i] = VPERMV(a_im, A_lift->limb[i]);
        inv3.limb[i] = VSET1(third[i]);
        one.re.limb[i] = VSET1(ONE_51[i]);
        one.im.limb[i] = VZERO;
    }
    level_work[0] = 0;
    while (level_sum != e - 1) {
        if (strategy_index >= e + 10 || gluing_stack_len >= HD_OPT_CHAIN_MAX_STACK) {
            return 0;
        }
        const int d = strategy[strategy_index];
        if (d <= 0 || level_sum + d > e - 1) {
            return 0;
        }

        gluing_dblw_iter(&stack_xy[gluing_stack_len], &stack_tz[gluing_stack_len],
                         &stack_xy[gluing_stack_len - 1], &stack_tz[gluing_stack_len - 1],
                         &curve_A, &inv3, &one, (unsigned)d);
        level_work[gluing_stack_len] = (uint16_t)d;
        level_sum += d;
        strategy_index++;
        gluing_stack_len++;
    }
    if (gluing_stack_len <= 1 || gluing_stack_len > HD_OPT_CHAIN_MAX_STACK) {
        return 0;
    }
    const size_t generic_stack_len = gluing_stack_len - 1;
    const __m512i jac_x = VSET(15, 7, 13, 5, 11, 3, 9, 1);
    const __m512i jac_yz = VSET(14, 6, 12, 4, 10, 2, 8, 0);
    const vfp2_t *top_xy = &stack_xy[generic_stack_len];
    const vfp2_t *top_tz = &stack_tz[generic_stack_len];
    for (int i = 0; i < FP51_LIMBS; i++) {
        K8JX.limb[i] = _mm512_permutex2var_epi64(top_xy->re.limb[i], jac_x, top_xy->im.limb[i]);
        K8JY.limb[i] = _mm512_permutex2var_epi64(top_xy->re.limb[i], jac_yz, top_xy->im.limb[i]);
        K8JZ.limb[i] = _mm512_permutex2var_epi64(top_tz->re.limb[i], jac_yz, top_tz->im.limb[i]);
    }
    /* Montgomery x-only coordinates of a Jacobian point are (X : Z^2). */
#ifdef POKE_COMPARE_SQISIGN
    if (!sqisign_gluing_frame(N, &current_null, &gluing_I, &yyxx,
                              &K8JX, &K8JY, &K8JZ, A_lift)) return 0;
    chain_precomp51(&current_dual_products, &current_null_products, &current_null);
#else
    top_X = K8JX;
    fp2_sqr2p_4x2x1w(&top_Z, &K8JZ);


#ifndef NDEBUG
    {
        // SQIsign 2.0.1, Algorithms 8.36/8.38: the top points have exact
        // order 8, and their [4] images are distinct nonzero points on each E.
        fp8_t X2, Z2, X0, Z0, other_X, other_Z, lhs, rhs;
        const __m512i other_kernel = VSET(3, 2, 1, 0, 7, 6, 5, 4);
        xDBL_4x1x2x1w(&X2, &Z2, &top_X,
                       &top_Z, A24, C24);
        xDBL_4x1x2x1w(&X2, &Z2, &X2, &Z2, A24, C24);
        xDBL_4x1x2x1w(&X0, &Z0, &X2, &Z2, A24, C24);
        fp8_t *coords[] = { &Z2, &Z0, &X0 };
        unsigned zero[3];
        for (int part = 0; part < 3; part++) {
            fp_condsub_8x1w(coords[part], coords[part], P51_X4);
            fp_condsub_8x1w(coords[part], coords[part], P51_X2);
            fp_condsub_8x1w(coords[part], coords[part], P51);
            __mmask8 lanes = 0xff;
            for (int i = 0; i < FP51_LIMBS; i++) {
                lanes &= VCMPEQM(coords[part]->limb[i], VZERO);
            }
            zero[part] = (lanes & (lanes >> 1)) & 0x55u;
        }
        const int exact_order = zero[0] == 0 && zero[1] == 0x55 && zero[2] == 0;
        if (!exact_order) {
            fprintf(stderr, "HD_DEBUG gluing-order: e=%d strategy=%d Z4=0x%x Z8=0x%x X8=0x%x\n",
                    e, strategy_index, zero[0], zero[1], zero[2]);
        }
        assert(exact_order && "gluing-order: top kernel must have exact order 8");
        for (int i = 0; i < FP51_LIMBS; i++) {
            other_X.limb[i] = VPERMV(other_kernel, X2.limb[i]);
            other_Z.limb[i] = VPERMV(other_kernel, Z2.limb[i]);
        }
        fp2_mul_4x2x1w(&lhs, &X2, &other_Z);
        fp2_mul_4x2x1w(&rhs, &Z2, &other_X);
        mp_subadd8x1w(&lhs, &lhs, &rhs, P51_X2);
        fp_condsub_8x1w(&lhs, &lhs, P51_X2);
        fp_condsub_8x1w(&lhs, &lhs, P51);
        __mmask8 lanes = 0xff;
        for (int i = 0; i < FP51_LIMBS; i++) {
            lanes &= VCMPEQM(lhs.limb[i], VZERO);
        }
        const unsigned equal = (lanes & (lanes >> 1)) & 0x55u;
        if (equal != 0) {
            fprintf(stderr, "HD_DEBUG gluing-independent: e=%d equal=0x%x\n", e, equal);
        }
        assert(equal == 0 && "gluing-independent: two distinct 2-torsion images per factor");
    }
#endif

    // Top 8-torsion point: build N, ProductToTheta input, codomain coefficients L, then the
    // first theta null point 0A and the special eval frame I.
    if (trace != NULL) {
        trace->first_top_X = top_X;
        trace->first_top_Z = top_Z;
    }
    changeofbasis_1x8x1x1w(N,
                         &top_X,
                         &top_Z,
                         A24,
                         C24);
    if (trace != NULL) {
        for (int col = 0; col < THETA_MATRIX_COLUMNS; col++) {
            const __m512i xy = VSET(7, 6, 7, 6, 7, 6, 7, 6);
            const __m512i zt = VSET(5, 4, 5, 4, 5, 4, 5, 4);
            for (int i = 0; i < FP51_LIMBS; i++) {
                trace->first_N4[0][col].re.limb[i] = VPERMV(xy, N[col].re.limb[i]);
                trace->first_N4[0][col].im.limb[i] = VPERMV(xy, N[col].im.limb[i]);
                trace->first_N4[1][col].re.limb[i] = VPERMV(zt, N[col].re.limb[i]);
                trace->first_N4[1][col].im.limb[i] = VPERMV(zt, N[col].im.limb[i]);
            }
        }
    }

    {
        const __m512i x1_re = VSET(6, 6, 6, 6, 2, 2, 2, 2);
        const __m512i x1_im = VSET(7, 7, 7, 7, 3, 3, 3, 3);
        const __m512i x2_re = VSET(4, 4, 4, 4, 0, 0, 0, 0);
        const __m512i x2_im = VSET(5, 5, 5, 5, 1, 1, 1, 1);

        // Convert four 4x2x1w Montgomery product coordinates into the 2x
        // ProductToTheta input layout:
        // LEFT = x1|x1|z1|z1 per point, RIGHT = x2|z2|x2|z2 per point.
        for (int i = 0; i < FP51_LIMBS; i++) {
            const __m512i left_x_re = VPERMV(x1_re, top_X.limb[i]);
            const __m512i left_x_im = VPERMV(x1_im, top_X.limb[i]);
            const __m512i left_z_re = VPERMV(x1_re, top_Z.limb[i]);
            const __m512i left_z_im = VPERMV(x1_im, top_Z.limb[i]);
            const __m512i right_x_re = VPERMV(x2_re, top_X.limb[i]);
            const __m512i right_x_im = VPERMV(x2_im, top_X.limb[i]);
            const __m512i right_z_re = VPERMV(x2_re, top_Z.limb[i]);
            const __m512i right_z_im = VPERMV(x2_im, top_Z.limb[i]);

            kernel_product[THETA_PRODUCT_LEFT].re.limb[i] = VMBLEND(0x33, left_x_re, left_z_re);
            kernel_product[THETA_PRODUCT_LEFT].im.limb[i] = VMBLEND(0x33, left_x_im, left_z_im);
            kernel_product[THETA_PRODUCT_RIGHT].re.limb[i] = VMBLEND(0x55, right_x_re, right_z_re);
            kernel_product[THETA_PRODUCT_RIGHT].im.limb[i] = VMBLEND(0x55, right_x_im, right_z_im);
        }
    }
    {
        const int ch[2][4] = { { 7, 6, 5, 4 }, { 3, 2, 1, 0 } };
        fp2_vec_t T[2][4];
        theta_point_2x51_t squared, pre_hadamard;
        vfp2_t L;
        int zero_idx = -1;
        int forced_default_zero_idx = 0;
        uint8_t zero_mask[2] = { 0, 0 };

        gluing_codomain1x8x1x1w(&L, &squared, kernel_product, N);
        if (trace != NULL) {
            trace->first_squared_theta = squared;
        }
        for (int point = 0; point < 2; point++) {
            for (int coord = 0; coord < 4; coord++) {
                get_channel_8x1w(T[point][coord].re, &squared.c.re, ch[point][coord]);
                get_channel_8x1w(T[point][coord].im, &squared.c.im, ch[point][coord]);
                if (fp2_vec_is_zero(&T[point][coord])) {
                    zero_mask[point] |= (uint8_t)(1u << coord);
                }
            }
        }
#ifndef NDEBUG
        // SQIsign Algorithm 8.38, lines 9/11. Check the two conditions
        // separately: W1=W2=0, then X1,Y1,X2,Z2 nonzero.
        if ((zero_mask[0] & zero_mask[1] & 8u) == 0) {
            fprintf(stderr, "HD_DEBUG gluing-frame: e=%d zero_masks=0x%x/0x%x\n",
                    e, zero_mask[0], zero_mask[1]);
        }
        assert((zero_mask[0] & zero_mask[1] & 8u) != 0 && "gluing-frame: W1=W2=0");
        if ((zero_mask[0] & 3u) != 0 || (zero_mask[1] & 5u) != 0) {
            fprintf(stderr, "HD_DEBUG gluing-factors: e=%d zero_masks=0x%x/0x%x\n",
                    e, zero_mask[0], zero_mask[1]);
        }
        assert((zero_mask[0] & 3u) == 0 && (zero_mask[1] & 5u) == 0 &&
               "gluing-factors: X1,Y1,X2,Z2 must be nonzero");
#endif
        for (int coord = 0; coord < 4; coord++) {
            if (((zero_mask[0] & zero_mask[1]) & (uint8_t)(1u << coord)) != 0) {
                zero_idx = coord;
                break;
            }
        }
        if (zero_idx < 0) {
            zero_idx = 3;
            forced_default_zero_idx = 1;
        }
        if (trace != NULL) {
            trace->first_zero_idx = zero_idx;
            trace->first_forced_default_zero_idx = forced_default_zero_idx;
        }
        if (zero_idx != 3 || forced_default_zero_idx) {
            return 0;
        }

        // L high lanes hold alpha, beta, gamma; the remaining coordinates are zero.
        for (int i = 0; i < FP51_LIMBS; i++) {
            pre_hadamard.c.re.limb[i] = VMBLEND(0x1f, L.re.limb[i], VZERO);
            pre_hadamard.c.im.limb[i] = VMBLEND(0x1f, L.im.limb[i], VZERO);
        }
        theta_hadamard_2x(&current_null.c, &pre_hadamard.c);
        /* Precomputation accepts <4p; merge both H4 layers before reducing. */
        fp_condsub_8x1w(&current_null.c.re, &current_null.c.re, P51_X4);
        fp_condsub_8x1w(&current_null.c.im, &current_null.c.im, P51_X4);
        // Keep lanes 7..4 and clear lanes 3..0.
        for (int i = 0; i < FP51_LIMBS; i++) {
            current_null.c.re.limb[i] = VMBLEND(0x0f, current_null.c.re.limb[i], VZERO);
            current_null.c.im.limb[i] = VMBLEND(0x0f, current_null.c.im.limb[i], VZERO);
        }
        {
            fp8_t A4, null4, dual4;
            const __m512i re_idx = VSET(6, 4, 2, 0, 6, 4, 2, 0);
            const __m512i im_idx = VSET(7, 5, 3, 1, 7, 5, 3, 1);

            {
                // Pack high lanes X,Y,Z,T as im|re pairs for 4x2x1w.
                const __m512i high_dup = VSET(7, 7, 6, 6, 5, 5, 4, 4);

                for (int i = 0; i < FP51_LIMBS; i++) {
                    const __m512i re = VPERMV(high_dup, current_null.c.re.limb[i]);
                    const __m512i im = VPERMV(high_dup, current_null.c.im.limb[i]);
                    A4.limb[i] = VMBLEND(0xaa, re, im);
                }
            }
            theta_precomp_1x4x2x1w_3m1s(&null4, &dual4, &A4);
            for (int i = 0; i < FP51_LIMBS; i++) {
                current_null_products.re.limb[i] = VPERMV(re_idx, null4.limb[i]);
                current_null_products.im.limb[i] = VPERMV(im_idx, null4.limb[i]);
                current_dual_products.re.limb[i] = VPERMV(re_idx, dual4.limb[i]);
                current_dual_products.im.limb[i] = VPERMV(im_idx, dual4.limb[i]);
            }
        }

        const __m512i i_idx = VSET(3, 2, 1, 0, 3, 2, 1, 0);
        for (int i = 0; i < FP51_LIMBS; i++) {
            gluing_I.c.re.limb[i] = VPERMV(i_idx, L.re.limb[i]);
            gluing_I.c.im.limb[i] = VPERMV(i_idx, L.im.limb[i]);
        }

#ifndef NDEBUG
        {
            theta_point_2x51_t null_check = current_null;
            fp_condsub_8x1w(&null_check.c.re, &null_check.c.re, P51_X2);
            fp_condsub_8x1w(&null_check.c.im, &null_check.c.im, P51_X2);
            const uint32_t split = get_index_splitting_zero_mask_1x(&null_check);
            if (split != 0) {
                fprintf(stderr, "HD_DEBUG early-splitting: step=1/%d mask=0x%x\n", e, split);
            }
            assert(split == 0 && "early-splitting: gluing codomain must be indecomposable");
        }
#endif

        // L lanes 5/4 hold gamma/eta; keep the duplicated frame in vector lanes.
        const __m512i yyxx_idx = VSET(4, 4, 5, 5, 4, 4, 5, 5);
        for (int i = 0; i < FP51_LIMBS; i++) {
            yyxx.re.limb[i] = VPERMV(yyxx_idx, L.re.limb[i]);
            yyxx.im.limb[i] = VPERMV(yyxx_idx, L.im.limb[i]);
        }
    }

#endif
    // Fixed six eval points enter through gluing_eval_special_2x in three 2x batches.
    for (int batch = 0; batch < HD_OPT_CHAIN_FIXED_SLOTS; batch++) {
        fp2_vec_t X1[2], Z1[2], X2[2], Z2[2];

        for (int p = 0; p < 2; p++) {
            const theta_chain_eval_point_51t *E = &eval[2 * batch + p];
            int zero1 = 1;
            int zero2 = 1;

            X1[p] = E->P1.X;
            Z1[p] = E->P1.Z;
            X2[p] = E->P2.X;
            Z2[p] = E->P2.Z;
            for (int i = 0; i < FP51_LIMBS; i++) {
                zero1 &= (X1[p].re[i] == 0 && X1[p].im[i] == 0 &&
                          Z1[p].re[i] == 0 && Z1[p].im[i] == 0);
                zero2 &= (X2[p].re[i] == 0 && X2[p].im[i] == 0 &&
                          Z2[p].re[i] == 0 && Z2[p].im[i] == 0);
            }
            if (zero1) {
                for (int i = 0; i < FP51_LIMBS; i++) {
                    X1[p].re[i] = ONE_51[i];
                    X1[p].im[i] = 0;
                }
            }
            if (zero2) {
                for (int i = 0; i < FP51_LIMBS; i++) {
                    X2[p].re[i] = ONE_51[i];
                    X2[p].im[i] = 0;
                }
            }
        }
        for (int i = 0; i < FP51_LIMBS; i++) {
            fixed_eval[batch][THETA_PRODUCT_LEFT].re.limb[i] =
                VSET(X1[0].re[i], X1[0].re[i], Z1[0].re[i], Z1[0].re[i],
                     X1[1].re[i], X1[1].re[i], Z1[1].re[i], Z1[1].re[i]);
            fixed_eval[batch][THETA_PRODUCT_LEFT].im.limb[i] =
                VSET(X1[0].im[i], X1[0].im[i], Z1[0].im[i], Z1[0].im[i],
                     X1[1].im[i], X1[1].im[i], Z1[1].im[i], Z1[1].im[i]);
            fixed_eval[batch][THETA_PRODUCT_RIGHT].re.limb[i] =
                VSET(X2[0].re[i], Z2[0].re[i], X2[0].re[i], Z2[0].re[i],
                     X2[1].re[i], Z2[1].re[i], X2[1].re[i], Z2[1].re[i]);
            fixed_eval[batch][THETA_PRODUCT_RIGHT].im.limb[i] =
                VSET(X2[0].im[i], Z2[0].im[i], X2[0].im[i], Z2[0].im[i],
                     X2[1].im[i], Z2[1].im[i], X2[1].im[i], Z2[1].im[i]);
        }
    }
    for (int slot = 0; slot < HD_OPT_CHAIN_FIXED_SLOTS; slot++) {
        gluing_eval_special_2x(&handoff->slots[slot], fixed_eval[slot], &gluing_I, N);
    }

    // Reuse the top Jacobian point as the ordinary gluing-evaluation argument.
    for (int i = 0; i < FP51_LIMBS; i++) {
        const __m512i k1_to_both = VSET(7, 6, 5, 4, 7, 6, 5, 4);

        K1JX.limb[i] = VPERMV(k1_to_both, K8JX.limb[i]);
        K1JY.limb[i] = VPERMV(k1_to_both, K8JY.limb[i]);
        K1JZ.limb[i] = VPERMV(k1_to_both, K8JZ.limb[i]);
    }
    for (size_t slot = 0; slot < generic_stack_len; slot++) {
        fp8_t PX, PY, PZ;

        for (int i = 0; i < FP51_LIMBS; i++) {
            PX.limb[i] = _mm512_permutex2var_epi64(stack_xy[slot].re.limb[i], jac_x, stack_xy[slot].im.limb[i]);
            PY.limb[i] = _mm512_permutex2var_epi64(stack_xy[slot].re.limb[i], jac_yz, stack_xy[slot].im.limb[i]);
            PZ.limb[i] = _mm512_permutex2var_epi64(stack_tz[slot].re.limb[i], jac_yz, stack_tz[slot].im.limb[i]);
        }
        gluing_eval_2x(&handoff->slots[HD_OPT_CHAIN_FIXED_SLOTS + slot],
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
    handoff->current_null = current_null;
    handoff->current_dual_products = current_dual_products;
    handoff->current_null_products = current_null_products;
    handoff->gluing_I = gluing_I;
    for (size_t slot = 0; slot < generic_stack_len; slot++) {
        handoff->level[slot] = level_work[slot];
    }
    handoff->generic_stack_len = generic_stack_len;
    handoff->strategy_index = strategy_index;
    return 1;
}

int
theta_chain_compute1x(vfp2_t out[HD_OPT_CHAIN_FIXED_SLOTS],
                      fp8_t *out_curve,
                      const fp8_t *kernel_X,
                      const fp8_t *kernel_Z,
                      const fp8_t *A24,
                      const fp8_t *C24,
                      const fp8_t *A_lift,
                      const fp8_t *xP,
                      const fp8_t *yP,
                      const theta_chain_eval_point_51t eval[6],
                      int e,
                      const int *strategy)
{
    theta_chain_handoff_51t handoff;
#ifndef POKE_COMPARE_SQISIGN
    vfp2_t points[(HD_OPT_CHAIN_MAX_STACK + HD_OPT_CHAIN_FIXED_SLOTS + 3) / 4][THETA_COORDS];
    vfp2_t P4[THETA_POINT_4X_WORDS];
    size_t packed_slots = 0;
#endif
    theta_point_2x51_t current_null_work;
    vfp2_t current_dual_products_work, current_null_products_work;
    size_t stack;
    int strategy_pos;

    if (out == 0 || out_curve == 0) {
        return 0;
    }
    if (!gluingisogeny(&handoff,
                       NULL,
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
    current_null_work = handoff.current_null;
    current_dual_products_work = handoff.current_dual_products;
    current_null_products_work = handoff.current_null_products;
    stack = handoff.generic_stack_len;
    strategy_pos = handoff.strategy_index;

    if (e < 2 || stack == 0 || stack > HD_OPT_CHAIN_MAX_STACK) {
        return 0;
    }

    // Continue from the gluing handoff through e-1 generic 8-torsion rounds.
    for (int round = 0; round < e - 1; round++) {
        int level_sum = 0;
        for (size_t i = 0; i < stack; i++) {
            level_sum += handoff.level[i];
        }

        const int target = e - round - 2;
        // Push along the strategy until the top stack point has the target level.
        while (level_sum != target) {
            if (strategy == 0 || stack >= HD_OPT_CHAIN_MAX_STACK) {
                return 0;
            }
#ifndef NDEBUG
            assert(strategy_pos >= 0 && strategy_pos < e - 1 && "generic strategy index out of range");
#endif
            const int d = strategy[strategy_pos];
            if (d <= 0 || level_sum + d > target) {
                return 0;
            }

            handoff.slots[HD_OPT_CHAIN_FIXED_SLOTS + stack] =
                handoff.slots[HD_OPT_CHAIN_FIXED_SLOTS + stack - 1];
            for (int j = 0; j < d; j++) {
                theta_dbl_2x(&handoff.slots[HD_OPT_CHAIN_FIXED_SLOTS + stack],
                             &handoff.slots[HD_OPT_CHAIN_FIXED_SLOTS + stack],
                             &current_dual_products_work,
                             &current_null_products_work);
            }
            handoff.level[stack] = (uint16_t)d;
            level_sum += d;
            strategy_pos++;
            stack++;
        }
        if (stack == 0) {
            return 0;
        }

        theta_point_2x51_t T8 = handoff.slots[HD_OPT_CHAIN_FIXED_SLOTS + stack - 1];
        theta_point_2x51_t BI, I2;
        fp8_t A4;

        const int input_is_dual_frame = 0;
        const int output_has_hadamard = (round < e - 2);
        // Compute the next codomain B and frame I; final round skips the trailing H.
        generic_codomain_8torsion1x4x2x1w(output_has_hadamard ? 0 : &BI,
                                          &T8,
                                          &current_dual_products_work,
                                          input_is_dual_frame,
                                          output_has_hadamard,
                                          &I2,
                                          output_has_hadamard ? &A4 : 0);

#ifndef NDEBUG
        if (output_has_hadamard) {
            // SQIsign Algorithm 8.31. Using the actual evaluation frame also
            // checks the cached-inverse path. The terminal step has no next kernel.
            theta_point_2x51_t image;
            const __m512i paired = VSET(6, 7, 4, 5, 1, 0, 3, 2);
            generic_eval_2x_no_h(&image, &T8, &I2);
            fp_condsub_8x1w(&image.c.re, &image.c.re, P51);
            fp_condsub_8x1w(&image.c.im, &image.c.im, P51);
            __mmask8 equal = 0xff;
            for (int i = 0; i < FP51_LIMBS; i++) {
                equal &= VCMPEQM(image.c.re.limb[i], VPERMV(paired, image.c.re.limb[i]));
                equal &= VCMPEQM(image.c.im.limb[i], VPERMV(paired, image.c.im.limb[i]));
            }
            if (equal != 0xff) {
                fprintf(stderr, "HD_DEBUG generic-isotropic: step=%d/%d round=%d equal=0x%x\n",
                        round + 2, e, round, (unsigned)equal);
            }
            assert(equal == 0xff && "generic-isotropic: expected (x:x:y:y) and (z:w:z:w)");

            // Test the new codomain immediately, before another doubling uses it.
            // A4 is <8p; GetIndexSplitting requires a temporary reduced to <2p.
            fp8_t normalized = A4;
            theta_point_2x51_t null_check;
            const __m512i re_idx = VSET(6, 4, 2, 0, 6, 4, 2, 0);
            const __m512i im_idx = VSET(7, 5, 3, 1, 7, 5, 3, 1);
            fp_condsub_8x1w(&normalized, &normalized, P51_X4);
            fp_condsub_8x1w(&normalized, &normalized, P51_X2);
            for (int i = 0; i < FP51_LIMBS; i++) {
                null_check.c.re.limb[i] = VPERMV(re_idx, normalized.limb[i]);
                null_check.c.im.limb[i] = VPERMV(im_idx, normalized.limb[i]);
            }
            const uint32_t split = get_index_splitting_zero_mask_1x(&null_check);
            if (split != 0) {
                fprintf(stderr, "HD_DEBUG early-splitting: step=%d/%d round=%d mask=0x%x\n",
                        round + 2, e, round, split);
            }
            assert(split == 0 && "early-splitting: a nonterminal codomain must be indecomposable");
        }
#endif

        stack--;
        const size_t active_slots = HD_OPT_CHAIN_FIXED_SLOTS + stack;
#ifdef POKE_COMPARE_SQISIGN
        sqisign_eval(handoff.slots, active_slots, &I2, output_has_hadamard);
#else
        const size_t old_full = packed_slots & ~(size_t)3;
        const size_t full = active_slots & ~(size_t)3;
        const size_t top = active_slots - 1;
        const unsigned old_tail = packed_slots & 3;
        const unsigned tail = active_slots & 3;

        if (active_slots < packed_slots && (tail & 1)) {
            if (old_tail == 0) {
                const int h = 7 - 2 * (top & 3), l = h - 1;
                const __m512i pair = VSET(h, h + 8, l, l + 8, h, h + 8, l, l + 8);
                const __m512i join = VSET(7, 6, 15, 14, 5, 4, 13, 12);
                for (int i = 0; i < FP51_LIMBS; i++) {
                    __m512i xy_re = _mm512_permutex2var_epi64(
                        points[top / 4][0].re.limb[i], pair, points[top / 4][1].re.limb[i]);
                    __m512i zt_re = _mm512_permutex2var_epi64(
                        points[top / 4][2].re.limb[i], pair, points[top / 4][3].re.limb[i]);
                    handoff.slots[top].c.re.limb[i] = _mm512_permutex2var_epi64(xy_re, join, zt_re);
                    __m512i xy_im = _mm512_permutex2var_epi64(
                        points[top / 4][0].im.limb[i], pair, points[top / 4][1].im.limb[i]);
                    __m512i zt_im = _mm512_permutex2var_epi64(
                        points[top / 4][2].im.limb[i], pair, points[top / 4][3].im.limb[i]);
                    handoff.slots[top].c.im.limb[i] = _mm512_permutex2var_epi64(xy_im, join, zt_im);
                }
            } else {
                const __m512i ix = VSET(7, 6, 15, 14, 5, 4, 13, 12);
                for (int i = 0; i < FP51_LIMBS; i++) {
                    handoff.slots[top].c.re.limb[i] = _mm512_permutex2var_epi64(P4[0].re.limb[i], ix, P4[1].re.limb[i]);
                    handoff.slots[top].c.im.limb[i] = _mm512_permutex2var_epi64(P4[0].im.limb[i], ix, P4[1].im.limb[i]);
                }
            }
        }

        size_t slot = old_full;
        if (full > old_full && old_tail >= 2) {
            const __m512i odd = VSET(7, 5, 3, 1, 7, 5, 3, 1);
            const __m512i even = VSET(6, 4, 2, 0, 6, 4, 2, 0);
            for (int i = 0; i < FP51_LIMBS; i++) {
                points[slot / 4][0].re.limb[i] = VPERMV(odd, P4[0].re.limb[i]);
                points[slot / 4][0].im.limb[i] = VPERMV(odd, P4[0].im.limb[i]);
                points[slot / 4][1].re.limb[i] = VPERMV(even, P4[0].re.limb[i]);
                points[slot / 4][1].im.limb[i] = VPERMV(even, P4[0].im.limb[i]);
                points[slot / 4][2].re.limb[i] = VPERMV(odd, P4[1].re.limb[i]);
                points[slot / 4][2].im.limb[i] = VPERMV(odd, P4[1].im.limb[i]);
                points[slot / 4][3].re.limb[i] = VPERMV(even, P4[1].re.limb[i]);
                points[slot / 4][3].im.limb[i] = VPERMV(even, P4[1].im.limb[i]);
            }
            slot += 2;
        }
        for (; slot + 1 < full; slot += 2) {
            for (int c = 0; c < THETA_COORDS; c++) {
                const __m512i ix = VSET(7 - c, 3 - c, 15 - c, 11 - c, 7 - c, 3 - c, 15 - c, 11 - c);
                for (int i = 0; i < FP51_LIMBS; i++) {
                    __m512i re = _mm512_permutex2var_epi64(
                        handoff.slots[slot].c.re.limb[i], ix, handoff.slots[slot + 1].c.re.limb[i]);
                    __m512i im = _mm512_permutex2var_epi64(
                        handoff.slots[slot].c.im.limb[i], ix, handoff.slots[slot + 1].c.im.limb[i]);
                    if ((slot & 3) == 0) {
                        points[slot / 4][c].re.limb[i] = re;
                        points[slot / 4][c].im.limb[i] = im;
                    } else {
                        points[slot / 4][c].re.limb[i] = VMBLEND(0x0f, points[slot / 4][c].re.limb[i], re);
                        points[slot / 4][c].im.limb[i] = VMBLEND(0x0f, points[slot / 4][c].im.limb[i], im);
                    }
                }
            }
        }
        if (tail >= 2 && !(full == old_full && old_tail >= 2)) {
            if (full < old_full) {
                const __m512i high = VSET(7, 15, 6, 14, 5, 13, 4, 12);
                for (int i = 0; i < FP51_LIMBS; i++) {
                    P4[0].re.limb[i] = _mm512_permutex2var_epi64(
                        points[full / 4][0].re.limb[i], high, points[full / 4][1].re.limb[i]);
                    P4[0].im.limb[i] = _mm512_permutex2var_epi64(
                        points[full / 4][0].im.limb[i], high, points[full / 4][1].im.limb[i]);
                    P4[1].re.limb[i] = _mm512_permutex2var_epi64(
                        points[full / 4][2].re.limb[i], high, points[full / 4][3].re.limb[i]);
                    P4[1].im.limb[i] = _mm512_permutex2var_epi64(
                        points[full / 4][2].im.limb[i], high, points[full / 4][3].im.limb[i]);
                }
            } else {
                const __m512i xy = VSET(7, 6, 3, 2, 15, 14, 11, 10);
                const __m512i zt = VSET(5, 4, 1, 0, 13, 12, 9, 8);
                for (int i = 0; i < FP51_LIMBS; i++) {
                    P4[0].re.limb[i] = _mm512_permutex2var_epi64(
                        handoff.slots[full].c.re.limb[i], xy, handoff.slots[full + 1].c.re.limb[i]);
                    P4[0].im.limb[i] = _mm512_permutex2var_epi64(
                        handoff.slots[full].c.im.limb[i], xy, handoff.slots[full + 1].c.im.limb[i]);
                    P4[1].re.limb[i] = _mm512_permutex2var_epi64(
                        handoff.slots[full].c.re.limb[i], zt, handoff.slots[full + 1].c.re.limb[i]);
                    P4[1].im.limb[i] = _mm512_permutex2var_epi64(
                        handoff.slots[full].c.im.limb[i], zt, handoff.slots[full + 1].c.im.limb[i]);
                }
            }
        }

        vfp2_t I8[THETA_COORDS], I4[THETA_POINT_4X_WORDS];
        for (int c = 0; c < THETA_COORDS; c++) {
            const __m512i ix = VSET1(7 - c);
            for (int i = 0; i < FP51_LIMBS; i++) {
                I8[c].re.limb[i] = VPERMV(ix, I2.c.re.limb[i]);
                I8[c].im.limb[i] = VPERMV(ix, I2.c.im.limb[i]);
            }
        }
        for (size_t block = 0; block < full / 4; block++) {
            fp2_sqr_8x1x1w(&points[block][THETA_COORD_X], &points[block][THETA_COORD_X]);
            fp_condsub_8x1w(&points[block][THETA_COORD_X].re, &points[block][THETA_COORD_X].re, P51_X4);
            fp_condsub_8x1w(&points[block][THETA_COORD_X].im, &points[block][THETA_COORD_X].im, P51_X4);
            fp_condsub_8x1w(&points[block][THETA_COORD_X].re, &points[block][THETA_COORD_X].re, P51_X2);
            fp_condsub_8x1w(&points[block][THETA_COORD_X].im, &points[block][THETA_COORD_X].im, P51_X2);
            fp2_sqr_8x1x1w(&points[block][THETA_COORD_Y], &points[block][THETA_COORD_Y]);
            fp_condsub_8x1w(&points[block][THETA_COORD_Y].re, &points[block][THETA_COORD_Y].re, P51_X4);
            fp_condsub_8x1w(&points[block][THETA_COORD_Y].im, &points[block][THETA_COORD_Y].im, P51_X4);
            fp_condsub_8x1w(&points[block][THETA_COORD_Y].re, &points[block][THETA_COORD_Y].re, P51_X2);
            fp_condsub_8x1w(&points[block][THETA_COORD_Y].im, &points[block][THETA_COORD_Y].im, P51_X2);
            fp2_sqr_8x1x1w(&points[block][THETA_COORD_Z], &points[block][THETA_COORD_Z]);
            fp_condsub_8x1w(&points[block][THETA_COORD_Z].re, &points[block][THETA_COORD_Z].re, P51_X4);
            fp_condsub_8x1w(&points[block][THETA_COORD_Z].im, &points[block][THETA_COORD_Z].im, P51_X4);
            fp_condsub_8x1w(&points[block][THETA_COORD_Z].re, &points[block][THETA_COORD_Z].re, P51_X2);
            fp_condsub_8x1w(&points[block][THETA_COORD_Z].im, &points[block][THETA_COORD_Z].im, P51_X2);
            fp2_sqr_8x1x1w(&points[block][THETA_COORD_T], &points[block][THETA_COORD_T]);
            fp_condsub_8x1w(&points[block][THETA_COORD_T].re, &points[block][THETA_COORD_T].re, P51_X4);
            fp_condsub_8x1w(&points[block][THETA_COORD_T].im, &points[block][THETA_COORD_T].im, P51_X4);
            fp_condsub_8x1w(&points[block][THETA_COORD_T].re, &points[block][THETA_COORD_T].re, P51_X2);
            fp_condsub_8x1w(&points[block][THETA_COORD_T].im, &points[block][THETA_COORD_T].im, P51_X2);
            theta_lazy_hadamard_8x(points[block], points[block]);
            fp2_mul_8x1x1w(&points[block][THETA_COORD_X], &points[block][THETA_COORD_X], &I8[THETA_COORD_X]);
            fp_condsub_8x1w(&points[block][THETA_COORD_X].im, &points[block][THETA_COORD_X].im, P51_X2);
            fp2_mul_8x1x1w(&points[block][THETA_COORD_Y], &points[block][THETA_COORD_Y], &I8[THETA_COORD_Y]);
            fp_condsub_8x1w(&points[block][THETA_COORD_Y].im, &points[block][THETA_COORD_Y].im, P51_X2);
            fp2_mul_8x1x1w(&points[block][THETA_COORD_Z], &points[block][THETA_COORD_Z], &I8[THETA_COORD_Z]);
            fp_condsub_8x1w(&points[block][THETA_COORD_Z].im, &points[block][THETA_COORD_Z].im, P51_X2);
            fp2_mul_8x1x1w(&points[block][THETA_COORD_T], &points[block][THETA_COORD_T], &I8[THETA_COORD_T]);
            fp_condsub_8x1w(&points[block][THETA_COORD_T].im, &points[block][THETA_COORD_T].im, P51_X2);
            theta_lazy_hadamard_8x(points[block], points[block]);
        }
        if (tail >= 2) {
            const __m512i xy = VSET(7, 6, 3, 2, 7, 6, 3, 2);
            const __m512i zt = VSET(5, 4, 1, 0, 5, 4, 1, 0);
            for (int i = 0; i < FP51_LIMBS; i++) {
                I4[0].re.limb[i] = VPERMV(xy, I2.c.re.limb[i]);
                I4[0].im.limb[i] = VPERMV(xy, I2.c.im.limb[i]);
                I4[1].re.limb[i] = VPERMV(zt, I2.c.re.limb[i]);
                I4[1].im.limb[i] = VPERMV(zt, I2.c.im.limb[i]);
            }
            fp2_sqr_8x1x1w(&P4[THETA_4X_XY], &P4[THETA_4X_XY]);
            fp_condsub_8x1w(&P4[THETA_4X_XY].re, &P4[THETA_4X_XY].re, P51_X4);
            fp_condsub_8x1w(&P4[THETA_4X_XY].im, &P4[THETA_4X_XY].im, P51_X4);
            fp_condsub_8x1w(&P4[THETA_4X_XY].re, &P4[THETA_4X_XY].re, P51_X2);
            fp_condsub_8x1w(&P4[THETA_4X_XY].im, &P4[THETA_4X_XY].im, P51_X2);
            fp2_sqr_8x1x1w(&P4[THETA_4X_ZT], &P4[THETA_4X_ZT]);
            fp_condsub_8x1w(&P4[THETA_4X_ZT].re, &P4[THETA_4X_ZT].re, P51_X4);
            fp_condsub_8x1w(&P4[THETA_4X_ZT].im, &P4[THETA_4X_ZT].im, P51_X4);
            fp_condsub_8x1w(&P4[THETA_4X_ZT].re, &P4[THETA_4X_ZT].re, P51_X2);
            fp_condsub_8x1w(&P4[THETA_4X_ZT].im, &P4[THETA_4X_ZT].im, P51_X2);
            theta_lazy_hadamard_4x(P4, P4);
            fp2_mul_8x1x1w(&P4[THETA_4X_XY], &P4[THETA_4X_XY], &I4[THETA_4X_XY]);
            fp_condsub_8x1w(&P4[THETA_4X_XY].im, &P4[THETA_4X_XY].im, P51_X2);
            fp2_mul_8x1x1w(&P4[THETA_4X_ZT], &P4[THETA_4X_ZT], &I4[THETA_4X_ZT]);
            fp_condsub_8x1w(&P4[THETA_4X_ZT].im, &P4[THETA_4X_ZT].im, P51_X2);
            if (output_has_hadamard) {
                theta_lazy_hadamard_4x(P4, P4);
            }
        }
        if (tail == 0) {
            const int h = 7 - 2 * (top & 3), l = h - 1;
            const __m512i pair = VSET(h, h + 8, l, l + 8, h, h + 8, l, l + 8);
            const __m512i join = VSET(7, 6, 15, 14, 5, 4, 13, 12);
            for (int i = 0; i < FP51_LIMBS; i++) {
                __m512i xy_re = _mm512_permutex2var_epi64(
                    points[top / 4][0].re.limb[i], pair, points[top / 4][1].re.limb[i]);
                __m512i zt_re = _mm512_permutex2var_epi64(
                    points[top / 4][2].re.limb[i], pair, points[top / 4][3].re.limb[i]);
                handoff.slots[top].c.re.limb[i] = _mm512_permutex2var_epi64(xy_re, join, zt_re);
                __m512i xy_im = _mm512_permutex2var_epi64(
                    points[top / 4][0].im.limb[i], pair, points[top / 4][1].im.limb[i]);
                __m512i zt_im = _mm512_permutex2var_epi64(
                    points[top / 4][2].im.limb[i], pair, points[top / 4][3].im.limb[i]);
                handoff.slots[top].c.im.limb[i] = _mm512_permutex2var_epi64(xy_im, join, zt_im);
            }
        } else if (tail == 2) {
            const __m512i ix = VSET(3, 2, 11, 10, 1, 0, 9, 8);
            for (int i = 0; i < FP51_LIMBS; i++) {
                handoff.slots[top].c.re.limb[i] = _mm512_permutex2var_epi64(P4[0].re.limb[i], ix, P4[1].re.limb[i]);
                handoff.slots[top].c.im.limb[i] = _mm512_permutex2var_epi64(P4[0].im.limb[i], ix, P4[1].im.limb[i]);
            }
        } else {
            vfp2_t *P = &handoff.slots[top].c;
            fp2_sqr_8x1x1w(P, P);
            fp_condsub_8x1w(&P->re, &P->re, P51_X4);
            fp_condsub_8x1w(&P->im, &P->im, P51_X4);
            fp_condsub_8x1w(&P->re, &P->re, P51_X2);
            fp_condsub_8x1w(&P->im, &P->im, P51_X2);
            theta_hadamard_2x(P, P);
            fp2_mul_8x1x1w(P, P, &I2.c);
            fp_condsub_8x1w(&P->im, &P->im, P51_X2);
            if (output_has_hadamard) {
                theta_hadamard_2x(P, P);
            }
        }
        packed_slots = active_slots;
        if (!output_has_hadamard) {
            const __m512i ix = VSET(7, 6, 15, 14, 5, 4, 13, 12);
            for (int i = 0; i < FP51_LIMBS; i++) {
                handoff.slots[0].c.re.limb[i] = _mm512_permutex2var_epi64(P4[0].re.limb[i], ix, P4[1].re.limb[i]);
                handoff.slots[0].c.im.limb[i] = _mm512_permutex2var_epi64(P4[0].im.limb[i], ix, P4[1].im.limb[i]);
            }
            const __m512i ix1 = VSET(3, 2, 11, 10, 1, 0, 9, 8);
            for (int i = 0; i < FP51_LIMBS; i++) {
                handoff.slots[1].c.re.limb[i] = _mm512_permutex2var_epi64(P4[0].re.limb[i], ix1, P4[1].re.limb[i]);
                handoff.slots[1].c.im.limb[i] = _mm512_permutex2var_epi64(P4[0].im.limb[i], ix1, P4[1].im.limb[i]);
            }
        }
#endif

        if (round + 1 < e - 1) {
            // Refresh null/dual products from the new high-half null point.
            fp8_t null4, dual4;
            const __m512i re_idx = VSET(6, 4, 2, 0, 6, 4, 2, 0);
            const __m512i im_idx = VSET(7, 5, 3, 1, 7, 5, 3, 1);

            fp_condsub_8x1w(&A4, &A4, P51_X4);
            theta_precomp_1x4x2x1w_3m1s(&null4, &dual4, &A4);
            for (int i = 0; i < FP51_LIMBS; i++) {
                current_null_products_work.re.limb[i] = VPERMV(re_idx, null4.limb[i]);
                current_null_products_work.im.limb[i] = VPERMV(im_idx, null4.limb[i]);
                current_dual_products_work.re.limb[i] = VPERMV(re_idx, dual4.limb[i]);
                current_dual_products_work.im.limb[i] = VPERMV(im_idx, dual4.limb[i]);
            }
        } else {
            // Keep lanes 7..4 and clear lanes 3..0.
            for (int i = 0; i < FP51_LIMBS; i++) {
                current_null_work.c.re.limb[i] = VMBLEND(0x0f, BI.c.re.limb[i], VZERO);
                current_null_work.c.im.limb[i] = VMBLEND(0x0f, BI.c.im.limb[i], VZERO);
            }
        }
    }

    const uint32_t splitting_selector = get_index_splitting_zero_mask_1x(&current_null_work);
#ifndef NDEBUG
    assert(stack == 0 && strategy_pos == e - 1 && "chain strategy must be exhausted at the last step");
    if (splitting_selector == 0 || (splitting_selector & (splitting_selector - 1u)) != 0) {
        fprintf(stderr, "HD_DEBUG final-splitting: step=%d/%d mask=0x%x\n", e, e, splitting_selector);
    }
    assert(splitting_selector != 0 &&
           (splitting_selector & (splitting_selector - 1u)) == 0);
#endif

    theta_point_2x51_t B0, B0_slot, product_slot;
    vfp2_t splitting_matrix[4];
    fp8_t B0_4x;

#ifdef POKE_COMPARE_SQISIGN
    sqisign_select_matrix(splitting_matrix, splitting_selector);
#else
    theta_chain_select_splitting_matrix_2x51(splitting_matrix, splitting_selector);
#endif

    // B0 = M * current_null. Only the high half of current_null is live here.
    theta_chain_apply_splitting_slot_2x51(&B0, &current_null_work, splitting_matrix);
    // Four raw products sum to <8p. Narrow only the shared frame; each
    // evaluated point remains <8p until its multiplication by this <2p frame.
    {
        // Pack high lanes X,Y,Z,T as im|re pairs for 4x2x1w.
        const __m512i high_dup = VSET(7, 7, 6, 6, 5, 5, 4, 4);

        for (int i = 0; i < FP51_LIMBS; i++) {
            const __m512i re = VPERMV(high_dup, B0.c.re.limb[i]);
            const __m512i im = VPERMV(high_dup, B0.c.im.limb[i]);
            B0_4x.limb[i] = VMBLEND(0xaa, re, im);
        }
    }
    fp_condsub_8x1w(&B0_4x, &B0_4x, P51_X4);
    fp_condsub_8x1w(&B0_4x, &B0_4x, P51_X2);
    {
        const __m512i re_idx = VSET(6, 4, 2, 0, 6, 4, 2, 0);
        const __m512i im_idx = VSET(7, 5, 3, 1, 7, 5, 3, 1);

        for (int i = 0; i < FP51_LIMBS; i++) {
            B0_slot.c.re.limb[i] = VPERMV(re_idx, B0_4x.limb[i]);
            B0_slot.c.im.limb[i] = VPERMV(im_idx, B0_4x.limb[i]);
        }
    }
#ifndef NDEBUG
    {
        // Algorithm 8.44: the chosen matrix must produce a*d=b*c.
        vfp2_t normalized = B0_slot.c, left, right, products;
        const __m512i l = VSET(7, 6, 7, 6, 7, 6, 7, 6);
        const __m512i r = VSET(4, 5, 4, 5, 4, 5, 4, 5);
        const __m512i swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
        for (int i = 0; i < FP51_LIMBS; i++) {
            left.re.limb[i] = VPERMV(l, normalized.re.limb[i]);
            left.im.limb[i] = VPERMV(l, normalized.im.limb[i]);
            right.re.limb[i] = VPERMV(r, normalized.re.limb[i]);
            right.im.limb[i] = VPERMV(r, normalized.im.limb[i]);
        }
        fp2_mul_8x1x1w(&products, &left, &right);
        fp_condsub_8x1w(&products.re, &products.re, P51);
        fp_condsub_8x1w(&products.im, &products.im, P51);
        __mmask8 equal = 0xff;
        for (int i = 0; i < FP51_LIMBS; i++) {
            equal &= VCMPEQM(products.re.limb[i], VPERMV(swap, products.re.limb[i]));
            equal &= VCMPEQM(products.im.limb[i], VPERMV(swap, products.im.limb[i]));
        }
        assert(equal == 0xff && "final-product: splitting matrix must give a*d=b*c");
    }
#endif
    theta_to_product_1x4x2x1w(out_curve, &B0_4x);
#ifndef NDEBUG
    {
        // A Montgomery curve needs C != 0 and A^2-4*C^2 != 0.
        fp8_t normalized, squares, a2, c2, discriminant;
        fp_condsub_8x1w(&normalized, out_curve, P51);
        __mmask8 zero = 0xff;
        for (int i = 0; i < FP51_LIMBS; i++) {
            zero &= VCMPEQM(normalized.limb[i], VZERO);
        }
        assert(((zero & (zero >> 1)) & 0x11u) == 0 && "final-product: zero Montgomery denominator");
        fp2_sqr2p_4x2x1w(&squares, out_curve);
        const __m512i a_idx = VSET(7, 6, 7, 6, 3, 2, 3, 2);
        const __m512i c_idx = VSET(5, 4, 5, 4, 1, 0, 1, 0);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a2.limb[i] = VPERMV(a_idx, squares.limb[i]);
            c2.limb[i] = VPERMV(c_idx, squares.limb[i]);
        }
        mp_add8x1w(&c2, &c2, &c2);
        fp_condsub_8x1w(&c2, &c2, P51_X2);
        mp_add8x1w(&c2, &c2, &c2);
        fp_condsub_8x1w(&c2, &c2, P51_X2);
        mp_subadd8x1w(&discriminant, &a2, &c2, P51_X2);
        fp_condsub_8x1w(&discriminant, &discriminant, P51_X2);
        fp_condsub_8x1w(&discriminant, &discriminant, P51);
        zero = 0xff;
        for (int i = 0; i < FP51_LIMBS; i++) {
            zero &= VCMPEQM(discriminant.limb[i], VZERO);
        }
        assert(((zero & (zero >> 1)) & 0x55u) == 0 && "final-product: singular Montgomery curve");
    }
#endif

    for (int slot = 0; slot < 3; slot++) {
        // P_product = M * P, then write two Montgomery product points in RADIX-51.
        theta_chain_apply_splitting_slot_2x51(&product_slot, &handoff.slots[slot], splitting_matrix);
        theta_product_point_to_montgomery_2x(&out[slot], &product_slot, &B0_slot);
    }
    return 1;
}
