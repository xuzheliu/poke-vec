#include <curve.h>
#include <fp2_52.h>
#include <fp2_vec.h>
#include <vec_layout.h>

#include <stdint.h>
#include <string.h>

enum {
    XDBLMUL_BENCH_SCALAR_WORDS = 7,
    XDBLMUL_BENCH_SCALAR_MAXBITS = 64 * XDBLMUL_BENCH_SCALAR_WORDS,
    XDBLMUL_BENCH_FP2_LANE0_MASK = 0xc0,
    XDBLMUL_BENCH_FP2_LANE1_MASK = 0x30,
    XDBLMUL_BENCH_FP2_LANE2_MASK = 0x0c,
    XDBLMUL_BENCH_FP2_LANE3_MASK = 0x03
};

static void
xdbmul_bench_fp2_52_normalize_boundary(fp2_52t *a)
{
    fp52_normalize_boundary(a->re, a->re);
    fp52_normalize_boundary(a->im, a->im);
}

static void
xdbmul_bench_ec_point_52_normalize_boundary(ec_point_52t *P)
{
    xdbmul_bench_fp2_52_normalize_boundary(&P->X);
    xdbmul_bench_fp2_52_normalize_boundary(&P->Z);
}

static int
xdbmul_bench_fp2_52_is_zero_raw(const fp2_52t *a)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        if (a->re[i] != 0 || a->im[i] != 0) {
            return 0;
        }
    }

    return 1;
}

static int
xdbmul_bench_ec_point_52_has_zero_coordinate(const ec_point_52t *P)
{
    return xdbmul_bench_fp2_52_is_zero_raw(&P->X) ||
           xdbmul_bench_fp2_52_is_zero_raw(&P->Z);
}

static void
xdbmul_bench_ec_point_52_set_infty(ec_point_52t *P)
{
    fp2_52_set_one(&P->X);
    fp2_52_set_zero(&P->Z);
}

static void
xdbmul_bench_ec_point_52_select_bit(ec_point_52t *R,
                                    const ec_point_52t *A,
                                    const ec_point_52t *B,
                                    unsigned bit)
{
    const uint32_t ctl = (uint32_t)0 - (uint32_t)(bit & 1u);

    fp2_52_select(&R->X, &A->X, &B->X, ctl);
    fp2_52_select(&R->Z, &A->Z, &B->Z, ctl);
}

static void
xdbmul_bench_fp2_52_cswap_bit(fp2_52t *A, fp2_52t *B, unsigned bit)
{
    const digit_t mask = (digit_t)0 - (digit_t)(bit & 1u);

    for (int i = 0; i < FP52_LIMBS; i++) {
        digit_t c = mask & (A->re[i] ^ B->re[i]);

        A->re[i] ^= c;
        B->re[i] ^= c;
        c = mask & (A->im[i] ^ B->im[i]);
        A->im[i] ^= c;
        B->im[i] ^= c;
    }
}

static void
xdbmul_bench_ec_point_52_cswap_bit(ec_point_52t *A, ec_point_52t *B, unsigned bit)
{
    xdbmul_bench_fp2_52_cswap_bit(&A->X, &B->X, bit);
    xdbmul_bench_fp2_52_cswap_bit(&A->Z, &B->Z, bit);
}

static void
xdbmul_bench_clear_tail_bits(digit_t scalar[XDBLMUL_BENCH_SCALAR_WORDS], unsigned kbits)
{
    const unsigned used_words = (kbits + 63u) / 64u;
    const unsigned top_bits = kbits - 64u * (used_words - 1u);
    const digit_t top_mask = (top_bits == 64u) ? ~(digit_t)0 : (((digit_t)1 << top_bits) - 1u);

    scalar[used_words - 1u] &= top_mask;
    for (unsigned w = used_words; w < XDBLMUL_BENCH_SCALAR_WORDS; w++) {
        scalar[w] = 0;
    }
}

static void
xdbmul_bench_sub_one(digit_t scalar[XDBLMUL_BENCH_SCALAR_WORDS], unsigned kbits)
{
    digit_t borrow = 1;

    for (unsigned w = 0; w < XDBLMUL_BENCH_SCALAR_WORDS; w++) {
        const digit_t x = scalar[w];

        scalar[w] = x - borrow;
        borrow &= (digit_t)(x == 0);
        if (!borrow) {
            break;
        }
    }
    xdbmul_bench_clear_tail_bits(scalar, kbits);
}

static void
xdbmul_bench_shiftr1(digit_t scalar[XDBLMUL_BENCH_SCALAR_WORDS])
{
    digit_t carry = 0;

    for (int w = XDBLMUL_BENCH_SCALAR_WORDS - 1; w >= 0; w--) {
        const digit_t x = scalar[w];

        scalar[w] = (x >> 1) | (carry << 63);
        carry = x & 1u;
    }
}

static void
xdbmul_bench_select_kbits1(ec_point_52t *S,
                           const ec_point_52t *P,
                           const digit_t k[XDBLMUL_BENCH_SCALAR_WORDS],
                           const ec_point_52t *Q,
                           const digit_t l[XDBLMUL_BENCH_SCALAR_WORDS],
                           const ec_point_52t *PmQ)
{
    const unsigned bitk = (unsigned)(k[0] & 1u);
    const unsigned bitl = (unsigned)(l[0] & 1u);
    ec_point_52t O;

    xdbmul_bench_ec_point_52_set_infty(&O);
    *S = O;
    xdbmul_bench_ec_point_52_select_bit(S, S, P, bitk);
    xdbmul_bench_ec_point_52_select_bit(S, S, Q, (bitk ^ 1u) & bitl);
    xdbmul_bench_ec_point_52_select_bit(S, S, PmQ, bitk & bitl);
}

static void
xdbmul_bench_recode_one(uint8_t r_table[2 * XDBLMUL_BENCH_SCALAR_MAXBITS],
                        uint8_t sigma[2],
                        uint8_t *k0,
                        uint8_t *l0,
                        const digit_t k[XDBLMUL_BENCH_SCALAR_WORDS],
                        const digit_t l[XDBLMUL_BENCH_SCALAR_WORDS],
                        unsigned kbits)
{
    digit_t k_t[XDBLMUL_BENCH_SCALAR_WORDS];
    digit_t l_t[XDBLMUL_BENCH_SCALAR_WORDS];
    uint8_t pre_sigma0 = 0;

    memcpy(k_t, k, sizeof(k_t));
    memcpy(l_t, l, sizeof(l_t));
    xdbmul_bench_clear_tail_bits(k_t, kbits);
    xdbmul_bench_clear_tail_bits(l_t, kbits);

    *k0 = (uint8_t)(k_t[0] & 1u);
    *l0 = (uint8_t)(l_t[0] & 1u);
    if (*k0 == 0 && *l0 == 1) {
        sigma[0] = 1;
        sigma[1] = 0;
    } else {
        sigma[0] = 0;
        sigma[1] = 1;
    }

    if (*k0 == 0) {
        xdbmul_bench_sub_one(k_t, kbits);
    }
    if (*l0 == 0) {
        xdbmul_bench_sub_one(l_t, kbits);
    }

    for (unsigned bit = 0; bit < kbits; bit++) {
        if ((sigma[0] ^ pre_sigma0) & 1u) {
            for (int w = 0; w < XDBLMUL_BENCH_SCALAR_WORDS; w++) {
                digit_t t = k_t[w];

                k_t[w] = l_t[w];
                l_t[w] = t;
            }
        }

        const uint8_t bs1_i = (uint8_t)(k_t[0] & 1u);
        const uint8_t bs2_i = (uint8_t)(l_t[0] & 1u);
        uint8_t bs1_ip1 = 0;
        uint8_t bs2_ip1 = 0;

        if (bit != kbits - 1u) {
            xdbmul_bench_shiftr1(k_t);
            xdbmul_bench_shiftr1(l_t);
            bs1_ip1 = (uint8_t)(k_t[0] & 1u);
            bs2_ip1 = (uint8_t)(l_t[0] & 1u);
        }

        r_table[2 * bit] = (uint8_t)(bs1_i ^ bs1_ip1);
        r_table[2 * bit + 1] = (uint8_t)(bs2_i ^ bs2_ip1);

        pre_sigma0 = sigma[0];
        if (r_table[2 * bit + 1]) {
            uint8_t t = sigma[0];

            sigma[0] = sigma[1];
            sigma[1] = t;
        }
    }
}

static void
xdbmul_bench_pair_sumdiff_4x2w(fp8_52 *R, const fp8_52 *A)
{
    fp8_52 rev, sum, diff, diff_rev;

    for (int i = 0; i < FP52_LIMBS; i++) {
        rev.limb[i] = VPERM(A->limb[i], 0x4e);
    }
    fp2_add_4x2x1w_raw(&sum, A, &rev);
    fp2_sub_4x2x1w_add2p(&diff, A, &rev);
    for (int i = 0; i < FP52_LIMBS; i++) {
        diff_rev.limb[i] = VPERM(diff.limb[i], 0x4e);
        R->limb[i] = VMBLEND(XDBLMUL_BENCH_FP2_LANE1_MASK | XDBLMUL_BENCH_FP2_LANE3_MASK,
                             sum.limb[i], diff_rev.limb[i]);
    }
}

static void
xdbmul_bench_xadd_pair_4x2x1w(ec_point_52t *R0,
                              ec_point_52t *R1,
                              const ec_point_52t *A0,
                              const ec_point_52t *B0,
                              const ec_point_52t *E0,
                              const ec_point_52t *A1,
                              const ec_point_52t *B1,
                              const ec_point_52t *E1)
{
    fp8_52 ax, az, bx, bz, a_plus, a_minus, b_plus, b_minus;
    fp8_52 uv_left, uv_right, uv, sq_in, sq, left, right, out;
    fp2_52t sx0, sz0, sx1, sz1;

    fp8_pack_fp2_4x2x1w(&ax, &A0->X, &A0->X, &A1->X, &A1->X);
    fp8_pack_fp2_4x2x1w(&az, &A0->Z, &A0->Z, &A1->Z, &A1->Z);
    fp8_pack_fp2_4x2x1w(&bx, &B0->X, &B0->X, &B1->X, &B1->X);
    fp8_pack_fp2_4x2x1w(&bz, &B0->Z, &B0->Z, &B1->Z, &B1->Z);
    fp2_add_4x2x1w_raw(&a_plus, &ax, &az);
    fp2_sub_4x2x1w_add2p(&a_minus, &ax, &az);
    fp2_add_4x2x1w_raw(&b_plus, &bx, &bz);
    fp2_sub_4x2x1w_add2p(&b_minus, &bx, &bz);
    for (int i = 0; i < FP52_LIMBS; i++) {
        uv_left.limb[i] = VMBLEND(XDBLMUL_BENCH_FP2_LANE1_MASK | XDBLMUL_BENCH_FP2_LANE3_MASK,
                                  a_plus.limb[i], a_minus.limb[i]);
        uv_right.limb[i] = VMBLEND(XDBLMUL_BENCH_FP2_LANE0_MASK | XDBLMUL_BENCH_FP2_LANE2_MASK,
                                   b_plus.limb[i], b_minus.limb[i]);
    }
    fp2_mul_4x2x1w(&uv, &uv_left, &uv_right);

    xdbmul_bench_pair_sumdiff_4x2w(&sq_in, &uv);
    fp2_sqr_4x2x1w(&sq, &sq_in);

    fp8_unpack_fp2_slot_4x2x1w(&sx0, &sq, 0);
    fp8_unpack_fp2_slot_4x2x1w(&sz0, &sq, 1);
    fp8_unpack_fp2_slot_4x2x1w(&sx1, &sq, 2);
    fp8_unpack_fp2_slot_4x2x1w(&sz1, &sq, 3);
    fp8_pack_fp2_4x2x1w(&left, &E0->Z, &E0->X, &E1->Z, &E1->X);
    fp8_pack_fp2_4x2x1w(&right, &sx0, &sz0, &sx1, &sz1);
    fp2_mul_4x2x1w(&out, &left, &right);

    fp8_unpack_fp2_slot_4x2x1w(&R0->X, &out, 0);
    fp8_unpack_fp2_slot_4x2x1w(&R0->Z, &out, 1);
    fp8_unpack_fp2_slot_4x2x1w(&R1->X, &out, 2);
    fp8_unpack_fp2_slot_4x2x1w(&R1->Z, &out, 3);
}

static void
xdbmul_bench_step_1x_4x2x1w(ec_point_52t T[3],
                            const ec_point_52t *D,
                            const ec_point_52t *A1,
                            const ec_point_52t *B1,
                            const ec_point_52t *E1,
                            const ec_point_52t *A2,
                            const ec_point_52t *B2,
                            const ec_point_52t *E2,
                            const fp2_52t *A24plus,
                            const fp2_52t *C24)
{
    fp8_52 dbl_x, dbl_z, dbl_x_plus_z, dbl_x_minus_z, dbl_sq_in, dbl_sq;
    fp8_52 ax, az, bx, bz, a_plus, a_minus, b_plus, b_minus;
    fp8_52 uv_left, uv_right, uv, add_sq_in, add_sq;
    fp8_52 m1_left, m1_right, m1_out;
    fp8_52 m2_left, m2_right, m2_out;
    fp2_52t dbl_aa, dbl_bb, dbl_e, dbl_z0, dbl_t, dbl_t_z0;
    fp2_52t add1_sx, add1_sz, add2_sx, add2_sz;
    fp8_52 dbl_sub_a, dbl_sub_b, dbl_sub_r, dbl_add_a, dbl_add_b, dbl_add_r;

    fp8_pack_fp2_4x2x1w(&dbl_x, &D->X, &D->X, &D->X, &D->X);
    fp8_pack_fp2_4x2x1w(&dbl_z, &D->Z, &D->Z, &D->Z, &D->Z);
    fp2_add_4x2x1w_raw(&dbl_x_plus_z, &dbl_x, &dbl_z);
    fp2_sub_4x2x1w_add2p(&dbl_x_minus_z, &dbl_x, &dbl_z);
    for (int i = 0; i < FP52_LIMBS; i++) {
        dbl_sq_in.limb[i] =
            VMBLEND(XDBLMUL_BENCH_FP2_LANE1_MASK | XDBLMUL_BENCH_FP2_LANE3_MASK,
                    dbl_x_plus_z.limb[i], dbl_x_minus_z.limb[i]);
    }
    fp2_sqr_4x2x1w(&dbl_sq, &dbl_sq_in);
    fp8_unpack_fp2_slot_4x2x1w(&dbl_aa, &dbl_sq, 0);
    fp8_unpack_fp2_slot_4x2x1w(&dbl_bb, &dbl_sq, 1);
    fp8_pack_fp2_4x2x1w(&dbl_sub_a, &dbl_aa, &dbl_aa, &dbl_aa, &dbl_aa);
    fp8_pack_fp2_4x2x1w(&dbl_sub_b, &dbl_bb, &dbl_bb, &dbl_bb, &dbl_bb);
    fp2_sub_4x2x1w_add2p(&dbl_sub_r, &dbl_sub_a, &dbl_sub_b);
    fp8_unpack_fp2_slot_4x2x1w(&dbl_e, &dbl_sub_r, 0);

    fp8_pack_fp2_4x2x1w(&ax, &A1->X, &A1->X, &A2->X, &A2->X);
    fp8_pack_fp2_4x2x1w(&az, &A1->Z, &A1->Z, &A2->Z, &A2->Z);
    fp8_pack_fp2_4x2x1w(&bx, &B1->X, &B1->X, &B2->X, &B2->X);
    fp8_pack_fp2_4x2x1w(&bz, &B1->Z, &B1->Z, &B2->Z, &B2->Z);
    fp2_add_4x2x1w_raw(&a_plus, &ax, &az);
    fp2_sub_4x2x1w_add2p(&a_minus, &ax, &az);
    fp2_add_4x2x1w_raw(&b_plus, &bx, &bz);
    fp2_sub_4x2x1w_add2p(&b_minus, &bx, &bz);
    for (int i = 0; i < FP52_LIMBS; i++) {
        uv_left.limb[i] = VMBLEND(XDBLMUL_BENCH_FP2_LANE1_MASK | XDBLMUL_BENCH_FP2_LANE3_MASK,
                                  a_plus.limb[i], a_minus.limb[i]);
        uv_right.limb[i] = VMBLEND(XDBLMUL_BENCH_FP2_LANE0_MASK | XDBLMUL_BENCH_FP2_LANE2_MASK,
                                   b_plus.limb[i], b_minus.limb[i]);
    }
    fp2_mul_4x2x1w(&uv, &uv_left, &uv_right);
    xdbmul_bench_pair_sumdiff_4x2w(&add_sq_in, &uv);
    fp2_sqr_4x2x1w(&add_sq, &add_sq_in);
    fp8_unpack_fp2_slot_4x2x1w(&add1_sx, &add_sq, 0);
    fp8_unpack_fp2_slot_4x2x1w(&add1_sz, &add_sq, 1);
    fp8_unpack_fp2_slot_4x2x1w(&add2_sx, &add_sq, 2);
    fp8_unpack_fp2_slot_4x2x1w(&add2_sz, &add_sq, 3);

    fp8_pack_fp2_4x2x1w(&m1_left, C24, A24plus, &E1->Z, &E1->X);
    fp8_pack_fp2_4x2x1w(&m1_right, &dbl_bb, &dbl_e, &add1_sx, &add1_sz);
    fp2_mul_4x2x1w(&m1_out, &m1_left, &m1_right);
    fp8_unpack_fp2_slot_4x2x1w(&dbl_z0, &m1_out, 0);
    fp8_unpack_fp2_slot_4x2x1w(&dbl_t, &m1_out, 1);
    fp8_unpack_fp2_slot_4x2x1w(&T[1].X, &m1_out, 2);
    fp8_unpack_fp2_slot_4x2x1w(&T[1].Z, &m1_out, 3);
    fp8_pack_fp2_4x2x1w(&dbl_add_a, &dbl_t, &dbl_t, &dbl_t, &dbl_t);
    fp8_pack_fp2_4x2x1w(&dbl_add_b, &dbl_z0, &dbl_z0, &dbl_z0, &dbl_z0);
    fp2_add_4x2x1w_raw(&dbl_add_r, &dbl_add_a, &dbl_add_b);
    fp8_unpack_fp2_slot_4x2x1w(&dbl_t_z0, &dbl_add_r, 0);

    fp8_pack_fp2_4x2x1w(&m2_left, &dbl_aa, &dbl_t_z0, &E2->Z, &E2->X);
    fp8_pack_fp2_4x2x1w(&m2_right, &dbl_z0, &dbl_e, &add2_sx, &add2_sz);
    fp2_mul_4x2x1w(&m2_out, &m2_left, &m2_right);
    fp8_unpack_fp2_slot_4x2x1w(&T[0].X, &m2_out, 0);
    fp8_unpack_fp2_slot_4x2x1w(&T[0].Z, &m2_out, 1);
    fp8_unpack_fp2_slot_4x2x1w(&T[2].X, &m2_out, 2);
    fp8_unpack_fp2_slot_4x2x1w(&T[2].Z, &m2_out, 3);
}

static void
xdbmul_bench_step_2x_4x2x1w(ec_point_52t T[2][3],
                            const ec_point_52t D[2],
                            const ec_point_52t A0[2],
                            const ec_point_52t B0[2],
                            const ec_point_52t E0[2],
                            const ec_point_52t A1[2],
                            const ec_point_52t B1[2],
                            const ec_point_52t E1[2],
                            const fp2_52t A24plus[2],
                            const fp2_52t C24[2])
{
    fp8_52 dbl_x, dbl_z, dbl_x_plus_z, dbl_x_minus_z, dbl_sq_in, dbl_sq;
    fp8_52 m0_left, m0_right, m0_out;
    fp8_52 ax, az, bx, bz, a_plus, a_minus, b_plus, b_minus;
    fp8_52 uv_left, uv_right;
    fp8_52 uv0, sq0_in, sq0;
    fp8_52 uv1, sq1_in, sq1;
    fp8_52 m3_left, m3_right, m3_out;
    fp8_52 m4_left, m4_right, m4_out;
    fp8_52 m5_left, m5_right, m5_out;
    fp8_52 dbl_sub_a, dbl_sub_b, dbl_sub_r, dbl_add_a, dbl_add_b, dbl_add_r;
    fp2_52t dbl_aa[2], dbl_bb[2], dbl_e[2], dbl_z0[2], dbl_t[2], dbl_t_z0[2];
    fp2_52t add0_sx[2], add0_sz[2], add1_sx[2], add1_sz[2];

    fp8_pack_fp2_4x2x1w(&dbl_x, &D[0].X, &D[0].X, &D[1].X, &D[1].X);
    fp8_pack_fp2_4x2x1w(&dbl_z, &D[0].Z, &D[0].Z, &D[1].Z, &D[1].Z);
    fp2_add_4x2x1w_raw(&dbl_x_plus_z, &dbl_x, &dbl_z);
    fp2_sub_4x2x1w_add2p(&dbl_x_minus_z, &dbl_x, &dbl_z);
    for (int i = 0; i < FP52_LIMBS; i++) {
        dbl_sq_in.limb[i] =
            VMBLEND(XDBLMUL_BENCH_FP2_LANE1_MASK | XDBLMUL_BENCH_FP2_LANE3_MASK,
                    dbl_x_plus_z.limb[i], dbl_x_minus_z.limb[i]);
    }
    fp2_sqr_4x2x1w(&dbl_sq, &dbl_sq_in);
    fp8_unpack_fp2_slot_4x2x1w(&dbl_aa[0], &dbl_sq, 0);
    fp8_unpack_fp2_slot_4x2x1w(&dbl_bb[0], &dbl_sq, 1);
    fp8_unpack_fp2_slot_4x2x1w(&dbl_aa[1], &dbl_sq, 2);
    fp8_unpack_fp2_slot_4x2x1w(&dbl_bb[1], &dbl_sq, 3);
    fp8_pack_fp2_4x2x1w(&dbl_sub_a, &dbl_aa[0], &dbl_aa[0], &dbl_aa[1], &dbl_aa[1]);
    fp8_pack_fp2_4x2x1w(&dbl_sub_b, &dbl_bb[0], &dbl_bb[0], &dbl_bb[1], &dbl_bb[1]);
    fp2_sub_4x2x1w_add2p(&dbl_sub_r, &dbl_sub_a, &dbl_sub_b);
    fp8_unpack_fp2_slot_4x2x1w(&dbl_e[0], &dbl_sub_r, 0);
    fp8_unpack_fp2_slot_4x2x1w(&dbl_e[1], &dbl_sub_r, 2);

    fp8_pack_fp2_4x2x1w(&m0_left, &C24[0], &A24plus[0], &C24[1], &A24plus[1]);
    fp8_pack_fp2_4x2x1w(&m0_right, &dbl_bb[0], &dbl_e[0], &dbl_bb[1], &dbl_e[1]);
    fp2_mul_4x2x1w(&m0_out, &m0_left, &m0_right);
    fp8_unpack_fp2_slot_4x2x1w(&dbl_z0[0], &m0_out, 0);
    fp8_unpack_fp2_slot_4x2x1w(&dbl_t[0], &m0_out, 1);
    fp8_unpack_fp2_slot_4x2x1w(&dbl_z0[1], &m0_out, 2);
    fp8_unpack_fp2_slot_4x2x1w(&dbl_t[1], &m0_out, 3);
    fp8_pack_fp2_4x2x1w(&dbl_add_a, &dbl_t[0], &dbl_t[0], &dbl_t[1], &dbl_t[1]);
    fp8_pack_fp2_4x2x1w(&dbl_add_b, &dbl_z0[0], &dbl_z0[0], &dbl_z0[1], &dbl_z0[1]);
    fp2_add_4x2x1w_raw(&dbl_add_r, &dbl_add_a, &dbl_add_b);
    fp8_unpack_fp2_slot_4x2x1w(&dbl_t_z0[0], &dbl_add_r, 0);
    fp8_unpack_fp2_slot_4x2x1w(&dbl_t_z0[1], &dbl_add_r, 2);

    fp8_pack_fp2_4x2x1w(&ax, &A0[0].X, &A0[0].X, &A1[0].X, &A1[0].X);
    fp8_pack_fp2_4x2x1w(&az, &A0[0].Z, &A0[0].Z, &A1[0].Z, &A1[0].Z);
    fp8_pack_fp2_4x2x1w(&bx, &B0[0].X, &B0[0].X, &B1[0].X, &B1[0].X);
    fp8_pack_fp2_4x2x1w(&bz, &B0[0].Z, &B0[0].Z, &B1[0].Z, &B1[0].Z);
    fp2_add_4x2x1w_raw(&a_plus, &ax, &az);
    fp2_sub_4x2x1w_add2p(&a_minus, &ax, &az);
    fp2_add_4x2x1w_raw(&b_plus, &bx, &bz);
    fp2_sub_4x2x1w_add2p(&b_minus, &bx, &bz);
    for (int i = 0; i < FP52_LIMBS; i++) {
        uv_left.limb[i] = VMBLEND(XDBLMUL_BENCH_FP2_LANE1_MASK | XDBLMUL_BENCH_FP2_LANE3_MASK,
                                  a_plus.limb[i], a_minus.limb[i]);
        uv_right.limb[i] = VMBLEND(XDBLMUL_BENCH_FP2_LANE0_MASK | XDBLMUL_BENCH_FP2_LANE2_MASK,
                                   b_plus.limb[i], b_minus.limb[i]);
    }
    fp2_mul_4x2x1w(&uv0, &uv_left, &uv_right);
    xdbmul_bench_pair_sumdiff_4x2w(&sq0_in, &uv0);
    fp2_sqr_4x2x1w(&sq0, &sq0_in);
    fp8_unpack_fp2_slot_4x2x1w(&add0_sx[0], &sq0, 0);
    fp8_unpack_fp2_slot_4x2x1w(&add0_sz[0], &sq0, 1);
    fp8_unpack_fp2_slot_4x2x1w(&add1_sx[0], &sq0, 2);
    fp8_unpack_fp2_slot_4x2x1w(&add1_sz[0], &sq0, 3);

    fp8_pack_fp2_4x2x1w(&ax, &A0[1].X, &A0[1].X, &A1[1].X, &A1[1].X);
    fp8_pack_fp2_4x2x1w(&az, &A0[1].Z, &A0[1].Z, &A1[1].Z, &A1[1].Z);
    fp8_pack_fp2_4x2x1w(&bx, &B0[1].X, &B0[1].X, &B1[1].X, &B1[1].X);
    fp8_pack_fp2_4x2x1w(&bz, &B0[1].Z, &B0[1].Z, &B1[1].Z, &B1[1].Z);
    fp2_add_4x2x1w_raw(&a_plus, &ax, &az);
    fp2_sub_4x2x1w_add2p(&a_minus, &ax, &az);
    fp2_add_4x2x1w_raw(&b_plus, &bx, &bz);
    fp2_sub_4x2x1w_add2p(&b_minus, &bx, &bz);
    for (int i = 0; i < FP52_LIMBS; i++) {
        uv_left.limb[i] = VMBLEND(XDBLMUL_BENCH_FP2_LANE1_MASK | XDBLMUL_BENCH_FP2_LANE3_MASK,
                                  a_plus.limb[i], a_minus.limb[i]);
        uv_right.limb[i] = VMBLEND(XDBLMUL_BENCH_FP2_LANE0_MASK | XDBLMUL_BENCH_FP2_LANE2_MASK,
                                   b_plus.limb[i], b_minus.limb[i]);
    }
    fp2_mul_4x2x1w(&uv1, &uv_left, &uv_right);
    xdbmul_bench_pair_sumdiff_4x2w(&sq1_in, &uv1);
    fp2_sqr_4x2x1w(&sq1, &sq1_in);
    fp8_unpack_fp2_slot_4x2x1w(&add0_sx[1], &sq1, 0);
    fp8_unpack_fp2_slot_4x2x1w(&add0_sz[1], &sq1, 1);
    fp8_unpack_fp2_slot_4x2x1w(&add1_sx[1], &sq1, 2);
    fp8_unpack_fp2_slot_4x2x1w(&add1_sz[1], &sq1, 3);

    fp8_pack_fp2_4x2x1w(&m3_left, &dbl_aa[0], &dbl_t_z0[0], &dbl_aa[1], &dbl_t_z0[1]);
    fp8_pack_fp2_4x2x1w(&m3_right, &dbl_z0[0], &dbl_e[0], &dbl_z0[1], &dbl_e[1]);
    fp2_mul_4x2x1w(&m3_out, &m3_left, &m3_right);
    fp8_unpack_fp2_slot_4x2x1w(&T[0][0].X, &m3_out, 0);
    fp8_unpack_fp2_slot_4x2x1w(&T[0][0].Z, &m3_out, 1);
    fp8_unpack_fp2_slot_4x2x1w(&T[1][0].X, &m3_out, 2);
    fp8_unpack_fp2_slot_4x2x1w(&T[1][0].Z, &m3_out, 3);

    fp8_pack_fp2_4x2x1w(&m4_left, &E0[0].Z, &E0[0].X, &E1[0].Z, &E1[0].X);
    fp8_pack_fp2_4x2x1w(&m4_right, &add0_sx[0], &add0_sz[0], &add1_sx[0], &add1_sz[0]);
    fp2_mul_4x2x1w(&m4_out, &m4_left, &m4_right);
    fp8_unpack_fp2_slot_4x2x1w(&T[0][1].X, &m4_out, 0);
    fp8_unpack_fp2_slot_4x2x1w(&T[0][1].Z, &m4_out, 1);
    fp8_unpack_fp2_slot_4x2x1w(&T[0][2].X, &m4_out, 2);
    fp8_unpack_fp2_slot_4x2x1w(&T[0][2].Z, &m4_out, 3);

    fp8_pack_fp2_4x2x1w(&m5_left, &E0[1].Z, &E0[1].X, &E1[1].Z, &E1[1].X);
    fp8_pack_fp2_4x2x1w(&m5_right, &add0_sx[1], &add0_sz[1], &add1_sx[1], &add1_sz[1]);
    fp2_mul_4x2x1w(&m5_out, &m5_left, &m5_right);
    fp8_unpack_fp2_slot_4x2x1w(&T[1][1].X, &m5_out, 0);
    fp8_unpack_fp2_slot_4x2x1w(&T[1][1].Z, &m5_out, 1);
    fp8_unpack_fp2_slot_4x2x1w(&T[1][2].X, &m5_out, 2);
    fp8_unpack_fp2_slot_4x2x1w(&T[1][2].Z, &m5_out, 3);
}

int
xdbmul_bench_1x_4x2x1w(ec_point_52t *S,
                       const ec_point_52t *P,
                       const digit_t k[XDBLMUL_BENCH_SCALAR_WORDS],
                       const ec_point_52t *Q,
                       const digit_t l[XDBLMUL_BENCH_SCALAR_WORDS],
                       const ec_point_52t *PmQ,
                       unsigned kbits,
                       const fp2_52t *A24plus,
                       const fp2_52t *C24)
{
    uint8_t r_table[2 * XDBLMUL_BENCH_SCALAR_MAXBITS] = { 0 };
    uint8_t sigma[2] = { 0 };
    uint8_t k0 = 0;
    uint8_t l0 = 0;
    ec_point_52t R[3], T[3];
    ec_point_52t DIFF1a, DIFF1b, DIFF2a, DIFF2b;

    if (kbits > XDBLMUL_BENCH_SCALAR_MAXBITS) {
        kbits = XDBLMUL_BENCH_SCALAR_MAXBITS;
    }
    if (kbits == 0) {
        xdbmul_bench_ec_point_52_set_infty(S);
        return 1;
    }
    if (kbits == 1) {
        if (xdbmul_bench_fp2_52_is_zero_raw(&PmQ->Z)) {
            return 0;
        }
        xdbmul_bench_select_kbits1(S, P, k, Q, l, PmQ);
        return 1;
    }
    if (xdbmul_bench_ec_point_52_has_zero_coordinate(P) ||
        xdbmul_bench_ec_point_52_has_zero_coordinate(Q) ||
        xdbmul_bench_ec_point_52_has_zero_coordinate(PmQ)) {
        return 0;
    }

    xdbmul_bench_recode_one(r_table, sigma, &k0, &l0, k, l, kbits);
    xdbmul_bench_ec_point_52_set_infty(&R[0]);
    xdbmul_bench_ec_point_52_select_bit(&R[1], P, Q, sigma[0]);
    xdbmul_bench_ec_point_52_select_bit(&R[2], Q, P, sigma[0]);
    DIFF1a = R[1];
    DIFF1b = R[2];
    xdbmul_bench_xadd_pair_4x2x1w(&R[2], &T[0], &R[2], &R[1], PmQ,
                                  &R[2], &R[1], PmQ);
    xdbmul_bench_ec_point_52_normalize_boundary(&R[2]);
    if (xdbmul_bench_ec_point_52_has_zero_coordinate(&R[2])) {
        return 0;
    }
    DIFF2a = R[2];
    DIFF2b = *PmQ;

    for (int bit_index = (int)kbits - 1; bit_index >= 0; bit_index--) {
        const uint8_t r0 = r_table[2 * (unsigned)bit_index];
        const uint8_t r1 = r_table[2 * (unsigned)bit_index + 1];
        const uint8_t h = (uint8_t)(r0 + r1);
        ec_point_52t D, A1, B1;

        xdbmul_bench_ec_point_52_select_bit(&D, &R[0], &R[1], h & 1u);
        xdbmul_bench_ec_point_52_select_bit(&D, &D, &R[2], h >> 1);
        xdbmul_bench_ec_point_52_select_bit(&A1, &R[0], &R[1], r1);
        xdbmul_bench_ec_point_52_select_bit(&B1, &R[1], &R[2], r1);
        xdbmul_bench_ec_point_52_cswap_bit(&DIFF1a, &DIFF1b, r1);

        xdbmul_bench_step_1x_4x2x1w(T, &D, &A1, &B1, &DIFF1a,
                                    &R[0], &R[2], &DIFF2a, A24plus, C24);
        xdbmul_bench_ec_point_52_cswap_bit(&DIFF2a, &DIFF2b, h & 1u);
        R[0] = T[0];
        R[1] = T[1];
        R[2] = T[2];
    }

    *S = R[1];
    xdbmul_bench_ec_point_52_select_bit(S, S, &R[0],
                                        (unsigned)((k0 ^ 1u) & (l0 ^ 1u)));
    xdbmul_bench_ec_point_52_select_bit(S, S, &R[2], (unsigned)(k0 & l0));
    return 1;
}

int
xdbmul_bench_2x_4x2x1w(ec_point_52t S[2],
                       const ec_point_52t P[2],
                       const digit_t k[2][XDBLMUL_BENCH_SCALAR_WORDS],
                       const ec_point_52t Q[2],
                       const digit_t l[2][XDBLMUL_BENCH_SCALAR_WORDS],
                       const ec_point_52t PmQ[2],
                       const unsigned kbits[2],
                       const fp2_52t A24plus[2],
                       const fp2_52t C24[2])
{
    uint8_t r_table[2][2 * XDBLMUL_BENCH_SCALAR_MAXBITS] = {{ 0 }};
    uint8_t sigma[2][2] = {{ 0 }};
    uint8_t k0[2] = { 0 };
    uint8_t l0[2] = { 0 };
    ec_point_52t R[2][3], T[2][3];
    ec_point_52t DIFF1a[2], DIFF1b[2], DIFF2a[2], DIFF2b[2];
    unsigned bits = kbits[0];

    if (bits > XDBLMUL_BENCH_SCALAR_MAXBITS) {
        bits = XDBLMUL_BENCH_SCALAR_MAXBITS;
    }
    if (kbits[0] != kbits[1]) {
        const int ok0 = xdbmul_bench_1x_4x2x1w(&S[0], &P[0], k[0], &Q[0], l[0],
                                               &PmQ[0], kbits[0], &A24plus[0], &C24[0]);
        const int ok1 = xdbmul_bench_1x_4x2x1w(&S[1], &P[1], k[1], &Q[1], l[1],
                                               &PmQ[1], kbits[1], &A24plus[1], &C24[1]);
        return ok0 & ok1;
    }
    if (bits == 0) {
        xdbmul_bench_ec_point_52_set_infty(&S[0]);
        xdbmul_bench_ec_point_52_set_infty(&S[1]);
        return 1;
    }
    if (bits == 1) {
        for (int lane = 0; lane < 2; lane++) {
            if (xdbmul_bench_fp2_52_is_zero_raw(&PmQ[lane].Z)) {
                return 0;
            }
            xdbmul_bench_select_kbits1(&S[lane], &P[lane], k[lane], &Q[lane],
                                       l[lane], &PmQ[lane]);
        }
        return 1;
    }
    for (int lane = 0; lane < 2; lane++) {
        if (xdbmul_bench_ec_point_52_has_zero_coordinate(&P[lane]) ||
            xdbmul_bench_ec_point_52_has_zero_coordinate(&Q[lane]) ||
            xdbmul_bench_ec_point_52_has_zero_coordinate(&PmQ[lane])) {
            return 0;
        }
    }

    for (int lane = 0; lane < 2; lane++) {
        xdbmul_bench_recode_one(r_table[lane], sigma[lane], &k0[lane], &l0[lane],
                                k[lane], l[lane], bits);
        xdbmul_bench_ec_point_52_set_infty(&R[lane][0]);
        xdbmul_bench_ec_point_52_select_bit(&R[lane][1], &P[lane], &Q[lane], sigma[lane][0]);
        xdbmul_bench_ec_point_52_select_bit(&R[lane][2], &Q[lane], &P[lane], sigma[lane][0]);
        DIFF1a[lane] = R[lane][1];
        DIFF1b[lane] = R[lane][2];
    }

    xdbmul_bench_xadd_pair_4x2x1w(&R[0][2], &R[1][2],
                                  &R[0][2], &R[0][1], &PmQ[0],
                                  &R[1][2], &R[1][1], &PmQ[1]);
    for (int lane = 0; lane < 2; lane++) {
        xdbmul_bench_ec_point_52_normalize_boundary(&R[lane][2]);
        if (xdbmul_bench_ec_point_52_has_zero_coordinate(&R[lane][2])) {
            return 0;
        }
        DIFF2a[lane] = R[lane][2];
        DIFF2b[lane] = PmQ[lane];
    }

    for (int bit_index = (int)bits - 1; bit_index >= 0; bit_index--) {
        ec_point_52t D[2], A0[2], B0[2], E0[2], A1[2], B1[2], E1[2];
        uint8_t h[2];

        for (int lane = 0; lane < 2; lane++) {
            const uint8_t r0 = r_table[lane][2 * (unsigned)bit_index];
            const uint8_t r1 = r_table[lane][2 * (unsigned)bit_index + 1];

            h[lane] = (uint8_t)(r0 + r1);
            xdbmul_bench_ec_point_52_select_bit(&D[lane], &R[lane][0], &R[lane][1],
                                                h[lane] & 1u);
            xdbmul_bench_ec_point_52_select_bit(&D[lane], &D[lane], &R[lane][2],
                                                h[lane] >> 1);
            xdbmul_bench_ec_point_52_select_bit(&A0[lane], &R[lane][0], &R[lane][1], r1);
            xdbmul_bench_ec_point_52_select_bit(&B0[lane], &R[lane][1], &R[lane][2], r1);
            xdbmul_bench_ec_point_52_cswap_bit(&DIFF1a[lane], &DIFF1b[lane], r1);
            E0[lane] = DIFF1a[lane];
            A1[lane] = R[lane][0];
            B1[lane] = R[lane][2];
            E1[lane] = DIFF2a[lane];
        }

        xdbmul_bench_step_2x_4x2x1w(T, D, A0, B0, E0, A1, B1, E1, A24plus, C24);
        for (int lane = 0; lane < 2; lane++) {
            xdbmul_bench_ec_point_52_cswap_bit(&DIFF2a[lane], &DIFF2b[lane],
                                               h[lane] & 1u);
            R[lane][0] = T[lane][0];
            R[lane][1] = T[lane][1];
            R[lane][2] = T[lane][2];
        }
    }

    for (int lane = 0; lane < 2; lane++) {
        S[lane] = R[lane][1];
        xdbmul_bench_ec_point_52_select_bit(&S[lane], &S[lane], &R[lane][0],
                                            (unsigned)((k0[lane] ^ 1u) & (l0[lane] ^ 1u)));
        xdbmul_bench_ec_point_52_select_bit(&S[lane], &S[lane], &R[lane][2],
                                            (unsigned)(k0[lane] & l0[lane]));
    }
    return 1;
}
