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
    vfp2_t prod, pair, sum, cross, row_sum;

    for (int i = 0; i < FP51_LIMBS; i++) {
        out->c.re.limb[i] = VZERO;
        out->c.im.limb[i] = VZERO;
    }

    for (int row = 0; row < 4; row++) {
        fp2_mul_8x1x1w(&prod, &matrix[row], &P->c); // prod = mij * Pj for both packed points.
        for (int i = 0; i < FP51_LIMBS; i++) {
            pair.re.limb[i] = VPERMV(pair_swap, prod.re.limb[i]);
            pair.im.limb[i] = VPERMV(pair_swap, prod.im.limb[i]);
        }
        mp2_add_8x1x1w(&sum, &prod, &pair); // Pair sums <4p; the four-term row stays <8p.
        for (int i = 0; i < FP51_LIMBS; i++) {
            cross.re.limb[i] = VPERMV(half_swap, sum.re.limb[i]);
            cross.im.limb[i] = VPERMV(half_swap, sum.im.limb[i]);
        }
        mp2_add_8x1x1w(&row_sum, &sum, &cross); // row_sum <8p; Level I/III final square and 8x8 products return <2p.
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
    vfp2_t stack_xy[HD_OPT_CHAIN_MAX_STACK], stack_tz[HD_OPT_CHAIN_MAX_STACK];
    vfp2_t curve_A, one;
    fp8_t inv3, top_X, top_Z;
    /* R/3 mod p, R = 2^(51*FP51_LIMBS). */
    static const uint64_t third[FP51_LIMBS] = {
        0x2aaaab11aa527ULL, 0x5555555555555ULL, 0x0b4e0b2aaaaaaULL,
        0x0978f842932b9ULL, 0x3a390c7e65cb8ULL, 0x1050a8b968955ULL,
        0x70334805d0759ULL, 0x6b3a02036ba80ULL, 0x0000000169569ULL,
    };
    fp8_t K8JX, K8JY, K8JZ, K1JX, K1JY, K1JZ;
    vfp2_t L;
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
    handoff->level[0] = 0;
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
        handoff->level[gluing_stack_len] = (uint16_t)d;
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
    chain_precomp51(&handoff->current_dual_products, &handoff->current_null_products, &current_null);
#else
    top_X = K8JX;
    fp2_sqr_4x2x1w(&top_Z, &K8JZ);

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
    changeofbasis_1x8x1x1w(N,
                         &top_X,
                         &top_Z,
                         A24,
                         C24);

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
#ifndef NDEBUG
    {
        // SQIsign Algorithm 8.38: W1=W2=0 and X1,Y1,X2,Z2 are nonzero.
        // These are chain input conditions; the primitive also serves formula tests.
        theta_point_2x51_t squared;
        vfp2_t product, coord, term;

        // Compute N times the tensor product for the frame assertions.
        fp2_mul_8x1x1w(&product, &kernel_product[THETA_PRODUCT_LEFT],
                       &kernel_product[THETA_PRODUCT_RIGHT]);
        for (int col = 0; col < THETA_MATRIX_COLUMNS; col++) {
            const __m512i idx = VSET(7-col, 7-col, 7-col, 7-col, 3-col, 3-col, 3-col, 3-col);
            for (int i = 0; i < FP51_LIMBS; i++) {
                coord.re.limb[i] = VPERMV(idx, product.re.limb[i]);
                coord.im.limb[i] = VPERMV(idx, product.im.limb[i]);
            }
            fp2_mul_8x1x1w(&term, &coord, &N[col]);
            if (col == 0) {
                squared.c = term;
            } else {
                mp2_add_8x1x1w(&squared.c, &squared.c, &term);
            }
        }
        // Contract <8p -> <4p -> <2p before the assertion's square.
        fp_condsub_8x1w(&squared.c.re, &squared.c.re, P51_X4);
        fp_condsub_8x1w(&squared.c.re, &squared.c.re, P51_X2);
        fp_condsub_8x1w(&squared.c.im, &squared.c.im, P51_X4);
        fp_condsub_8x1w(&squared.c.im, &squared.c.im, P51_X2);
        fp2_sqr_8x1x1w(&squared.c, &squared.c);
        theta_hadamard_2x(&squared.c, &squared.c); // <8p; only the zero test below needs contraction.
        vfp2_t normalized = squared.c;
        fp_condsub_8x1w(&normalized.re, &normalized.re, P51_X4);
        fp_condsub_8x1w(&normalized.im, &normalized.im, P51_X4);
        fp_condsub_8x1w(&normalized.re, &normalized.re, P51_X2);
        fp_condsub_8x1w(&normalized.im, &normalized.im, P51_X2);
        fp_condsub_8x1w(&normalized.re, &normalized.re, P51);
        fp_condsub_8x1w(&normalized.im, &normalized.im, P51);
        __mmask8 zero = 0xff;
        for (int i = 0; i < FP51_LIMBS; i++) {
            zero &= VCMPEQM(normalized.re.limb[i], VZERO);
            zero &= VCMPEQM(normalized.im.limb[i], VZERO);
        }
        assert((zero & 0x11u) == 0x11u && "gluing-frame: W1=W2=0");
        assert((zero & 0xcau) == 0 && "gluing-factors: X1,Y1,X2,Z2 must be nonzero");
    }
#endif
    gluing_codomain1x8x1x1w(&L, kernel_product, N);
    {
        const theta_point_2x51_t pre_hadamard = { .c = L };
        const __m512i i_idx = VSET(3, 2, 1, 4, 3, 2, 1, 4);

        // L = alpha | beta | gamma | 0 | alpha_inv | gamma | beta | y.
        // H4x2 keeps the halves independent; the low half is discarded below.
        theta_hadamard_2x(&current_null.c, &pre_hadamard.c); // <8p; precomputation consumes this directly.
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
                handoff->current_null_products.re.limb[i] = VPERMV(re_idx, null4.limb[i]);
                handoff->current_null_products.im.limb[i] = VPERMV(im_idx, null4.limb[i]);
                handoff->current_dual_products.re.limb[i] = VPERMV(re_idx, dual4.limb[i]);
                handoff->current_dual_products.im.limb[i] = VPERMV(im_idx, dual4.limb[i]);
            }
        }

        // Special gluing eval frame I = (alpha_inv, gamma, beta, 0), duplicated.
        for (int i = 0; i < FP51_LIMBS; i++) {
            gluing_I.c.re.limb[i] = VPERMV(i_idx, L.re.limb[i]);
            gluing_I.c.im.limb[i] = VPERMV(i_idx, L.im.limb[i]);
        }
    }

#ifndef NDEBUG
    {
        theta_point_2x51_t null_check = current_null;
        fp_condsub_8x1w(&null_check.c.re, &null_check.c.re, P51_X4);
        fp_condsub_8x1w(&null_check.c.im, &null_check.c.im, P51_X4);
        fp_condsub_8x1w(&null_check.c.re, &null_check.c.re, P51_X2);
        fp_condsub_8x1w(&null_check.c.im, &null_check.c.im, P51_X2);
        const uint32_t split = get_index_splitting_zero_mask_1x(&null_check);
        if (split != 0) {
            fprintf(stderr, "HD_DEBUG early-splitting: step=1/%d mask=0x%x\n", e, split);
        }
        assert(split == 0 && "early-splitting: gluing codomain must be indecomposable");
    }
#endif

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
#ifndef POKE_COMPARE_SQISIGN
    {

        // J = (gamma,gamma,y,y); feed the duplicated y|y|gamma|gamma order directly.
        const __m512i yyxx_idx = VSET(0, 0, 5, 5, 0, 0, 5, 5);
        for (int i = 0; i < FP51_LIMBS; i++) {
            yyxx.re.limb[i] = VPERMV(yyxx_idx, L.re.limb[i]);
            yyxx.im.limb[i] = VPERMV(yyxx_idx, L.im.limb[i]);
        }
    }
#endif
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

    handoff->generic_stack_len = generic_stack_len;
    handoff->strategy_index = strategy_index;
    if (trace != 0) {
        trace->current_null = current_null;
        trace->gluing_I = gluing_I;
    }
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
    vfp2_t points[(HD_OPT_CHAIN_MAX_STACK + HD_OPT_CHAIN_FIXED_SLOTS + 1) / 2][THETA_POINT_4X_WORDS];
    size_t packed_slots = 0;
#endif
    theta_point_2x51_t current_null_work;
    size_t stack;
    int strategy_pos;

    if (out == 0 || out_curve == 0) {
        return 0;
    }
    if (!gluingisogeny(&handoff, 0,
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

            theta_point_2x51_t *next =
                &handoff.slots[HD_OPT_CHAIN_FIXED_SLOTS + stack];
            const theta_point_2x51_t *top =
                &handoff.slots[HD_OPT_CHAIN_FIXED_SLOTS + stack - 1];

            theta_dbl_2x(next,
                         top,
                         &handoff.current_dual_products,
                         &handoff.current_null_products);
            for (int j = 1; j < d; j++) {
                theta_dbl_2x(next,
                             next,
                             &handoff.current_dual_products,
                             &handoff.current_null_products);
            }
            handoff.level[stack] = (uint16_t)d;
            level_sum += d;
            strategy_pos++;
            stack++;
        }
        if (stack == 0) {
            return 0;
        }

        const theta_point_2x51_t *T8 =
            &handoff.slots[HD_OPT_CHAIN_FIXED_SLOTS + stack - 1];
        theta_point_2x51_t BI, I2;
        fp8_t A4;

        const int input_is_dual_frame = 0;
        const int output_has_hadamard = (round < e - 2);
        // Compute the next codomain B and frame I; final round skips the trailing H.
        generic_codomain_8torsion1x4x2x1w(output_has_hadamard ? 0 : &BI,
                                          T8,
                                          &handoff.current_dual_products,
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
            generic_eval_2x_no_h(&image, T8, &I2);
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
            // GetIndexSplitting requires a temporary reduced to <2p.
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
        const size_t full = active_slots & ~(size_t)1;
        const size_t old_full = packed_slots & ~(size_t)1;
        const size_t top = active_slots - 1;
        if (active_slots < packed_slots && (active_slots & 1)) {
            const __m512i ix = VSET(7, 6, 15, 14, 5, 4, 13, 12);
            for (int i = 0; i < FP51_LIMBS; i++) {
                handoff.slots[top].c.re.limb[i] = _mm512_permutex2var_epi64(
                    points[top / 2][THETA_4X_XY].re.limb[i], ix, points[top / 2][THETA_4X_ZT].re.limb[i]);
                handoff.slots[top].c.im.limb[i] = _mm512_permutex2var_epi64(
                    points[top / 2][THETA_4X_XY].im.limb[i], ix, points[top / 2][THETA_4X_ZT].im.limb[i]);
            }
        }
        const __m512i xy = VSET(7, 6, 3, 2, 7, 6, 3, 2);
        const __m512i zt = VSET(5, 4, 1, 0, 5, 4, 1, 0);
        const __m512i pair_xy = VSET(7, 6, 3, 2, 15, 14, 11, 10);
        const __m512i pair_zt = VSET(5, 4, 1, 0, 13, 12, 9, 8);
        for (size_t slot = old_full; slot + 1 < full; slot += 2) {
            for (int i = 0; i < FP51_LIMBS; i++) {
                points[slot / 2][THETA_4X_XY].re.limb[i] = _mm512_permutex2var_epi64(
                    handoff.slots[slot].c.re.limb[i], pair_xy, handoff.slots[slot + 1].c.re.limb[i]);
                points[slot / 2][THETA_4X_XY].im.limb[i] = _mm512_permutex2var_epi64(
                    handoff.slots[slot].c.im.limb[i], pair_xy, handoff.slots[slot + 1].c.im.limb[i]);
                points[slot / 2][THETA_4X_ZT].re.limb[i] = _mm512_permutex2var_epi64(
                    handoff.slots[slot].c.re.limb[i], pair_zt, handoff.slots[slot + 1].c.re.limb[i]);
                points[slot / 2][THETA_4X_ZT].im.limb[i] = _mm512_permutex2var_epi64(
                    handoff.slots[slot].c.im.limb[i], pair_zt, handoff.slots[slot + 1].c.im.limb[i]);
            }
        }
        vfp2_t I4[THETA_POINT_4X_WORDS];
        for (int i = 0; i < FP51_LIMBS; i++) {
            I4[THETA_4X_XY].re.limb[i] = VPERMV(xy, I2.c.re.limb[i]);
            I4[THETA_4X_XY].im.limb[i] = VPERMV(xy, I2.c.im.limb[i]);
            I4[THETA_4X_ZT].re.limb[i] = VPERMV(zt, I2.c.re.limb[i]);
            I4[THETA_4X_ZT].im.limb[i] = VPERMV(zt, I2.c.im.limb[i]);
        }
        size_t block = 0;
        for (; block < active_slots / 2; block++) {
            if (output_has_hadamard) {
                generic_eval_4x(points[block], points[block], I4);
            } else {
                generic_eval_4x_no_h(points[block], points[block], I4);
            }
        }

        if (!(active_slots & 1)) {
            const __m512i ix = VSET(3, 2, 11, 10, 1, 0, 9, 8);
            for (int i = 0; i < FP51_LIMBS; i++) {
                handoff.slots[top].c.re.limb[i] = _mm512_permutex2var_epi64(
                    points[top / 2][THETA_4X_XY].re.limb[i], ix, points[top / 2][THETA_4X_ZT].re.limb[i]);
                handoff.slots[top].c.im.limb[i] = _mm512_permutex2var_epi64(
                    points[top / 2][THETA_4X_XY].im.limb[i], ix, points[top / 2][THETA_4X_ZT].im.limb[i]);
            }
        } else {
            if (output_has_hadamard) {
                generic_eval_2x(&handoff.slots[top], &handoff.slots[top], &I2);
            } else {
                generic_eval_2x_no_h(&handoff.slots[top], &handoff.slots[top], &I2);
            }
        }
        packed_slots = active_slots;
        if (!output_has_hadamard) {
            for (size_t slot = 0; slot + 1 < HD_OPT_CHAIN_FIXED_SLOTS; slot++) {
                const __m512i ix = (slot & 1) ? VSET(3, 2, 11, 10, 1, 0, 9, 8)
                                           : VSET(7, 6, 15, 14, 5, 4, 13, 12);
                for (int i = 0; i < FP51_LIMBS; i++) {
                    handoff.slots[slot].c.re.limb[i] = _mm512_permutex2var_epi64(
                        points[slot / 2][THETA_4X_XY].re.limb[i], ix, points[slot / 2][THETA_4X_ZT].re.limb[i]);
                    handoff.slots[slot].c.im.limb[i] = _mm512_permutex2var_epi64(
                        points[slot / 2][THETA_4X_XY].im.limb[i], ix, points[slot / 2][THETA_4X_ZT].im.limb[i]);
                }
            }
        }
#endif

        if (round + 1 < e - 1) {
            // Refresh null/dual products from the new high-half null point.
            fp8_t null4, dual4;
            const __m512i re_idx = VSET(6, 4, 2, 0, 6, 4, 2, 0);
            const __m512i im_idx = VSET(7, 5, 3, 1, 7, 5, 3, 1);

            theta_precomp_1x4x2x1w_3m1s(&null4, &dual4, &A4);
            for (int i = 0; i < FP51_LIMBS; i++) {
                handoff.current_null_products.re.limb[i] = VPERMV(re_idx, null4.limb[i]);
                handoff.current_null_products.im.limb[i] = VPERMV(im_idx, null4.limb[i]);
                handoff.current_dual_products.re.limb[i] = VPERMV(re_idx, dual4.limb[i]);
                handoff.current_dual_products.im.limb[i] = VPERMV(im_idx, dual4.limb[i]);
            }
        } else {
            // Keep lanes 7..4 and clear lanes 3..0.
            for (int i = 0; i < FP51_LIMBS; i++) {
                current_null_work.c.re.limb[i] = VMBLEND(0x0f, BI.c.re.limb[i], VZERO);
                current_null_work.c.im.limb[i] = VMBLEND(0x0f, BI.c.im.limb[i], VZERO);
            }
        }
    }

    // The final theta null has exactly one vanishing even candidate.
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
#ifndef NDEBUG
    {
        // Algorithm 8.44: the chosen matrix must produce a*d=b*c.
        vfp2_t normalized = B0.c, left, right, products;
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
    {
        // Pack high lanes X,Y,Z,T as im|re pairs for 4x2x1w.
        const __m512i high_dup = VSET(7, 7, 6, 6, 5, 5, 4, 4);

        for (int i = 0; i < FP51_LIMBS; i++) {
            const __m512i re = VPERMV(high_dup, B0.c.re.limb[i]);
            const __m512i im = VPERMV(high_dup, B0.c.im.limb[i]);
            B0_4x.limb[i] = VMBLEND(0xaa, re, im);
        }
    }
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
        fp2_sqr_4x2x1w(&squares, out_curve);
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
    {
        const __m512i high_to_both = VSET(7, 6, 5, 4, 7, 6, 5, 4);

        for (int i = 0; i < FP51_LIMBS; i++) {
            B0_slot.c.re.limb[i] = VPERMV(high_to_both, B0.c.re.limb[i]);
            B0_slot.c.im.limb[i] = VPERMV(high_to_both, B0.c.im.limb[i]);
        }
    }

    for (int slot = 0; slot < 3; slot++) {
        // P_product = M * P, then write two Montgomery product points in RADIX-51.
        theta_chain_apply_splitting_slot_2x51(&product_slot, &handoff.slots[slot], splitting_matrix);
        theta_product_point_to_montgomery_2x(&out[slot], &product_slot, &B0_slot);
    }
    return 1;
}

int
theta_chain_run51(ec_point_51t out_curve[2],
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
    {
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
