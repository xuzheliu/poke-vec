#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include <curve.h>
#include <endomorphism_action.h>

#include "poke-encrypt-comparison.h"

#define main poke_encrypt_fixture_embedded_main
#include "poke-encrypt-fixture.c"
#undef main

#define main poke_encrypt_comparison_embedded_main
#include "poke-encrypt-comparison.c"
#undef main

#define PROTOCOL_SCALAR_BITS 260U

typedef struct shape_result_t {
    int scalar_oracle_ok;
    int vector_matches_scalar;
} shape_result_t;

static void
copy_ec_point_local(ec_point_t *dst, const ec_point_t *src)
{
    fp2_copy(&dst->x, &src->x);
    fp2_copy(&dst->z, &src->z);
}

static void
ec_ladder3pt_bits_local(ec_point_t *r,
                        const digit_t *m,
                        size_t mbitlen,
                        const ec_point_t *p,
                        const ec_point_t *q,
                        const ec_point_t *pq,
                        const ec_curve_t *curve)
{
    ec_point_t x0;
    ec_point_t x1;
    ec_point_t x2;

    copy_ec_point_local(&x0, q);
    copy_ec_point_local(&x1, p);
    copy_ec_point_local(&x2, pq);

    for (size_t i = 0; i < mbitlen; i++) {
        int bit = (int)((m[i >> 6] >> (i & 63U)) & 1U);
        digit_t mask = 0 - (digit_t)(bit == 0);

        swap_points(&x1, &x2, mask);
        xDBLADD(&x0, &x1, &x0, &x1, &x2, &curve->A24);
        swap_points(&x1, &x2, mask);
    }

    copy_ec_point_local(r, &x1);
}

static void
xDBLMUL_bits_local(ec_point_t *s,
                   const ec_point_t *p,
                   const digit_t *k,
                   const ec_point_t *q,
                   const digit_t *l,
                   const ec_point_t *pq,
                   const ec_curve_t *curve,
                   size_t mbitlen)
{
    int i;
    digit_t evens, mevens, bitk0, bitl0, maskk, maskl, temp, bs1_ip1, bs2_ip1, bs1_i, bs2_i, h;
    digit_t sigma[2] = {0}, pre_sigma = 0;
    digit_t k_t[NWORDS_ORDER], l_t[NWORDS_ORDER], one[NWORDS_ORDER] = {0};
    digit_t r[2 * mbitlen];
    ec_point_t a24, diff1a, diff1b, diff2a, diff2b, R[3] = {0}, T[3];
    ec_curve_t E;

    memset(r, 0, sizeof(r));

    bitk0 = (k[0] & 1);
    bitl0 = (l[0] & 1);
    maskk = 0 - bitk0;
    maskl = 0 - bitl0;
    sigma[0] = (bitk0 ^ 1);
    sigma[1] = (bitl0 ^ 1);
    evens = sigma[0] + sigma[1];
    mevens = 0 - (evens & 1);

    sigma[0] = (sigma[0] & mevens);
    sigma[1] = (sigma[1] & mevens) | (1 & ~mevens);

    one[0] = 1;
    mp_sub(k_t, k, one, NWORDS_ORDER);
    mp_sub(l_t, l, one, NWORDS_ORDER);
    select_ct(k_t, k_t, k, maskk, NWORDS_ORDER);
    select_ct(l_t, l_t, l, maskl, NWORDS_ORDER);

    for (i = 0; i < (int)mbitlen; i++) {
        maskk = 0 - (sigma[0] ^ pre_sigma);
        swap_ct(k_t, l_t, maskk, NWORDS_ORDER);

        if (i == (int)mbitlen - 1) {
            bs1_ip1 = 0;
            bs2_ip1 = 0;
        } else {
            bs1_ip1 = mp_shiftr(k_t, 1, NWORDS_ORDER);
            bs2_ip1 = mp_shiftr(l_t, 1, NWORDS_ORDER);
        }

        bs1_i = k_t[0] & 1;
        bs2_i = l_t[0] & 1;
        r[2 * i] = bs1_i ^ bs1_ip1;
        r[2 * i + 1] = bs2_i ^ bs2_ip1;

        pre_sigma = sigma[0];
        maskk = 0 - r[2 * i + 1];
        select_ct(&temp, &sigma[0], &sigma[1], maskk, 1);
        select_ct(&sigma[1], &sigma[1], &sigma[0], maskk, 1);
        sigma[0] = temp;
    }

    ec_point_init(&R[0]);
    maskk = 0 - sigma[0];
    select_point(&R[1], p, q, maskk);
    select_point(&R[2], q, p, maskk);

    fp2_copy(&diff1a.x, &R[1].x);
    fp2_copy(&diff1a.z, &R[1].z);
    fp2_copy(&diff1b.x, &R[2].x);
    fp2_copy(&diff1b.z, &R[2].z);

    xADD(&R[2], &R[1], &R[2], pq);
    fp2_copy(&diff2a.x, &R[2].x);
    fp2_copy(&diff2a.z, &R[2].z);
    fp2_copy(&diff2b.x, &pq->x);
    fp2_copy(&diff2b.z, &pq->z);

    copy_curve(&E, curve);
    ec_curve_normalize_A24(&E);
    copy_point(&a24, &E.A24);

    for (i = (int)mbitlen - 1; i >= 0; i--) {
        h = r[2 * i] + r[2 * i + 1];
        maskk = 0 - (h & 1);
        select_point(&T[0], &R[0], &R[1], maskk);
        maskk = 0 - (h >> 1);
        select_point(&T[0], &T[0], &R[2], maskk);
        xDBL_A24_normalized(&T[0], &T[0], &a24);

        maskk = 0 - r[2 * i + 1];
        select_point(&T[1], &R[0], &R[1], maskk);
        select_point(&T[2], &R[1], &R[2], maskk);

        swap_points(&diff1a, &diff1b, maskk);
        xADD(&T[1], &T[1], &T[2], &diff1a);
        xADD(&T[2], &R[0], &R[2], &diff2a);

        maskk = 0 - (h & 1);
        swap_points(&diff2a, &diff2b, maskk);

        copy_point(&R[0], &T[0]);
        copy_point(&R[1], &T[1]);
        copy_point(&R[2], &T[2]);
    }

    select_point(s, &R[0], &R[1], mevens);
    maskk = 0 - (bitk0 & bitl0);
    select_point(s, s, &R[2], maskk);
}

static void
scalar_truncate_to_bits(digit_t out[NWORDS_ORDER], const digit_t in[NWORDS_ORDER], size_t bits)
{
    const size_t word_bits = sizeof(digit_t) * 8U;
    const size_t full_words = bits / word_bits;
    const size_t rem_bits = bits % word_bits;
    const size_t keep_words = full_words + (rem_bits != 0U ? 1U : 0U);

    memcpy(out, in, sizeof(digit_t) * NWORDS_ORDER);

    for (size_t i = keep_words; i < NWORDS_ORDER; i++) {
        out[i] = 0;
    }

    if (rem_bits != 0U) {
        out[full_words] &= ((((digit_t)1) << rem_bits) - 1U);
    }
}

static int
scalar_words_equal(const digit_t a[NWORDS_ORDER], const digit_t b[NWORDS_ORDER])
{
    return memcmp(a, b, sizeof(digit_t) * NWORDS_ORDER) == 0;
}

static void
curve64_to_52(ec_curve_52t *dst, const ec_curve_t *src)
{
    mp_64to52(&dst->A.re, &src->A.re);
    mp_64to52(&dst->A.im, &src->A.im);
    mp_64to52(&dst->C.re, &src->C.re);
    mp_64to52(&dst->C.im, &src->C.im);
    ec64to52(&dst->A24, &src->A24);
    dst->is_A24_computed_and_normalized = src->is_A24_computed_and_normalized;
}

static shape_result_t
run_protocol_shape(const poke_encrypt_fixture_t *fixture, const digit_t beta_260[NWORDS_ORDER])
{
    shape_result_t result = {1, 1};

    ec_curve_t e0_64 = CURVE_E0;
    ec_curve_t ea_64 = fixture->pk.EA;
    ec_curve_52t e0_52 = {0};
    ec_curve_52t ea_52 = {0};
    ec_basis_52t e0_three_52 = {0};
    ec_basis_52t ea_three_52 = {0};

    digit_t one_scalar[NWORDS_ORDER] = {1};

    ec_point_t oracle_xdblmul_lane0 = {0};
    ec_point_t oracle_xdblmul_lane1 = {0};
    ec_point_t oracle_xdblmul_bits_lane0 = {0};
    ec_point_t oracle_xdblmul_bits_lane1 = {0};
    ec_point_t oracle_ladder_lane0 = {0};
    ec_point_t oracle_ladder_lane1 = {0};
    digit_t dlog_xdblmul_lane1_p[NWORDS_ORDER] = {0};
    digit_t dlog_xdblmul_lane1_q[NWORDS_ORDER] = {0};
    digit_t dlog_ladder_lane1_p[NWORDS_ORDER] = {0};
    digit_t dlog_ladder_lane1_q[NWORDS_ORDER] = {0};
    digit_t dlog_vector_lane1_p[NWORDS_ORDER] = {0};
    digit_t dlog_vector_lane1_q[NWORDS_ORDER] = {0};

    ec_point_52t vec_lane0_52 = {0};
    ec_point_52t vec_lane1_52 = {0};
    ec_point_t vec_lane0 = {0};
    ec_point_t vec_lane1 = {0};

    AC_to_A24(&e0_64.A24, &e0_64);
    if (!ea_64.is_A24_computed_and_normalized) {
        AC_to_A24(&ea_64.A24, &ea_64);
        ea_64.is_A24_computed_and_normalized = true;
    }
    curve64_to_52(&e0_52, &e0_64);
    curve64_to_52(&ea_52, &ea_64);

    ec64to52(&e0_three_52.P, &BASIS_THREE.P);
    ec64to52(&e0_three_52.Q, &BASIS_THREE.Q);
    ec64to52(&e0_three_52.PmQ, &BASIS_THREE.PmQ);

    ec64to52(&ea_three_52.P, &fixture->pk.PQ3.P);
    ec64to52(&ea_three_52.Q, &fixture->pk.PQ3.Q);
    ec64to52(&ea_three_52.PmQ, &fixture->pk.PQ3.PmQ);

    xDBLMUL(&oracle_xdblmul_lane0,
            &BASIS_THREE.P,
            one_scalar,
            &BASIS_THREE.Q,
            beta_260,
            &BASIS_THREE.PmQ,
            &e0_64);
    xDBLMUL(&oracle_xdblmul_lane1,
            &fixture->pk.PQ3.P,
            one_scalar,
            &fixture->pk.PQ3.Q,
            beta_260,
            &fixture->pk.PQ3.PmQ,
            &ea_64);
    xDBLMUL_bits_local(&oracle_xdblmul_bits_lane0,
                       &BASIS_THREE.P,
                       one_scalar,
                       &BASIS_THREE.Q,
                       beta_260,
                       &BASIS_THREE.PmQ,
                       &e0_64,
                       PROTOCOL_SCALAR_BITS);
    xDBLMUL_bits_local(&oracle_xdblmul_bits_lane1,
                       &fixture->pk.PQ3.P,
                       one_scalar,
                       &fixture->pk.PQ3.Q,
                       beta_260,
                       &fixture->pk.PQ3.PmQ,
                       &ea_64,
                       PROTOCOL_SCALAR_BITS);

    ec_ladder3pt_bits_local(&oracle_ladder_lane0,
                            beta_260,
                            PROTOCOL_SCALAR_BITS,
                            &BASIS_THREE.P,
                            &BASIS_THREE.Q,
                            &BASIS_THREE.PmQ,
                            &e0_64);
    ec_ladder3pt_bits_local(&oracle_ladder_lane1,
                            beta_260,
                            PROTOCOL_SCALAR_BITS,
                            &fixture->pk.PQ3.P,
                            &fixture->pk.PQ3.Q,
                            &fixture->pk.PQ3.PmQ,
                            &ea_64);

    ladder3pt_2x4x1x1w(&vec_lane0_52,
                       &vec_lane1_52,
                       &e0_three_52.P,
                       &e0_three_52.Q,
                       &e0_three_52.PmQ,
                       &ea_three_52.P,
                       &ea_three_52.Q,
                       &ea_three_52.PmQ,
                       &e0_52.A,
                       &ea_52.A,
                       beta_260,
                       PROTOCOL_SCALAR_BITS);

    poke_encrypt_point52_to64_canonical(&vec_lane0, &vec_lane0_52);
    poke_encrypt_point52_to64_canonical(&vec_lane1, &vec_lane1_52);

    result.scalar_oracle_ok =
        poke_encrypt_projective_point_equal(&oracle_xdblmul_lane0, &oracle_ladder_lane0) &&
        poke_encrypt_projective_point_equal(&oracle_xdblmul_lane1, &oracle_ladder_lane1);

    result.vector_matches_scalar =
        poke_encrypt_projective_point_equal(&oracle_ladder_lane0, &vec_lane0) &&
        poke_encrypt_projective_point_equal(&oracle_ladder_lane1, &vec_lane1);

    ec_dlog_3(dlog_xdblmul_lane1_p, dlog_xdblmul_lane1_q, &fixture->pk.PQ3, &oracle_xdblmul_lane1, &ea_64);
    ec_dlog_3(dlog_ladder_lane1_p, dlog_ladder_lane1_q, &fixture->pk.PQ3, &oracle_ladder_lane1, &ea_64);
    ec_dlog_3(dlog_vector_lane1_p, dlog_vector_lane1_q, &fixture->pk.PQ3, &vec_lane1, &ea_64);

    printf("PQ3_ORDER_STATUS point=P status=%s\n",
           test_point_order_threef(&fixture->pk.PQ3.P, &ea_64, (int)TORSION_PLUS_ODD_POWERS[0]) ? "PASS" : "FAIL");
    printf("PQ3_ORDER_STATUS point=Q status=%s\n",
           test_point_order_threef(&fixture->pk.PQ3.Q, &ea_64, (int)TORSION_PLUS_ODD_POWERS[0]) ? "PASS" : "FAIL");
    printf("PQ3_ORDER_STATUS point=PmQ status=%s\n",
           test_point_order_threef(&fixture->pk.PQ3.PmQ, &ea_64, (int)TORSION_PLUS_ODD_POWERS[0]) ? "PASS" : "FAIL");
    printf("EA_RESULT_ORDER oracle=FULL_XDBLMUL status=%s\n",
           test_point_order_threef(&oracle_xdblmul_lane1, &ea_64, (int)TORSION_PLUS_ODD_POWERS[0]) ? "PASS" : "FAIL");
    printf("EA_RESULT_ORDER oracle=BOUNDED_LADDER status=%s\n",
           test_point_order_threef(&oracle_ladder_lane1, &ea_64, (int)TORSION_PLUS_ODD_POWERS[0]) ? "PASS" : "FAIL");
    printf("EA_RESULT_ORDER oracle=VECTOR_LADDER status=%s\n",
           test_point_order_threef(&vec_lane1, &ea_64, (int)TORSION_PLUS_ODD_POWERS[0]) ? "PASS" : "FAIL");
    printf("EA_RESULT_ZERO oracle=FULL_XDBLMUL status=%s\n", ec_is_zero(&oracle_xdblmul_lane1) ? "YES" : "NO");
    printf("EA_RESULT_ZERO oracle=BOUNDED_LADDER status=%s\n", ec_is_zero(&oracle_ladder_lane1) ? "YES" : "NO");
    printf("EA_RESULT_ZERO oracle=VECTOR_LADDER status=%s\n", ec_is_zero(&vec_lane1) ? "YES" : "NO");

    printf("SCALAR_ORACLE_SHAPE shape=PROTOCOL lane=0 status=%s\n",
           poke_encrypt_projective_point_equal(&oracle_xdblmul_lane0, &oracle_ladder_lane0)
               ? "PASS"
               : "FAIL");
    printf("SCALAR_ORACLE_SHAPE shape=PROTOCOL lane=1 status=%s\n",
           poke_encrypt_projective_point_equal(&oracle_xdblmul_lane1, &oracle_ladder_lane1)
               ? "PASS"
               : "FAIL");
    printf("XDBLMUL_BITS_ORACLE_SHAPE shape=PROTOCOL lane=0 status=%s\n",
           poke_encrypt_projective_point_equal(&oracle_xdblmul_bits_lane0, &oracle_ladder_lane0)
               ? "PASS"
               : "FAIL");
    printf("XDBLMUL_BITS_ORACLE_SHAPE shape=PROTOCOL lane=1 status=%s\n",
           poke_encrypt_projective_point_equal(&oracle_xdblmul_bits_lane1, &oracle_ladder_lane1)
               ? "PASS"
               : "FAIL");
    printf("XDBLMUL_FULL_VS_BITS shape=PROTOCOL lane=0 status=%s\n",
           poke_encrypt_projective_point_equal(&oracle_xdblmul_lane0, &oracle_xdblmul_bits_lane0)
               ? "PASS"
               : "FAIL");
    printf("XDBLMUL_FULL_VS_BITS shape=PROTOCOL lane=1 status=%s\n",
           poke_encrypt_projective_point_equal(&oracle_xdblmul_lane1, &oracle_xdblmul_bits_lane1)
               ? "PASS"
               : "FAIL");
    printf("EA_DLOG_COMPARE oracle=FULL_XDBLMUL status=%s\n",
           scalar_words_equal(dlog_xdblmul_lane1_p, dlog_ladder_lane1_p) &&
                   scalar_words_equal(dlog_xdblmul_lane1_q, dlog_ladder_lane1_q)
               ? "PASS"
               : "FAIL");
    printf("EA_DLOG_COMPARE oracle=VECTOR_LADDER status=%s\n",
           scalar_words_equal(dlog_vector_lane1_p, dlog_ladder_lane1_p) &&
                   scalar_words_equal(dlog_vector_lane1_q, dlog_ladder_lane1_q)
               ? "PASS"
               : "FAIL");
    printf("EA_DLOG_LIMB full_p0=0x%016llx full_q0=0x%016llx ladder_p0=0x%016llx ladder_q0=0x%016llx vector_p0=0x%016llx vector_q0=0x%016llx\n",
           (unsigned long long)dlog_xdblmul_lane1_p[0],
           (unsigned long long)dlog_xdblmul_lane1_q[0],
           (unsigned long long)dlog_ladder_lane1_p[0],
           (unsigned long long)dlog_ladder_lane1_q[0],
           (unsigned long long)dlog_vector_lane1_p[0],
           (unsigned long long)dlog_vector_lane1_q[0]);
    printf("VECTOR_ORACLE_SHAPE shape=PROTOCOL lane=0 status=%s\n",
           poke_encrypt_projective_point_equal(&oracle_ladder_lane0, &vec_lane0) ? "PASS" : "FAIL");
    printf("VECTOR_ORACLE_SHAPE shape=PROTOCOL lane=1 status=%s\n",
           poke_encrypt_projective_point_equal(&oracle_ladder_lane1, &vec_lane1) ? "PASS" : "FAIL");

    return result;
}

static shape_result_t
run_same_curve_shape(const digit_t beta_260[NWORDS_ORDER])
{
    shape_result_t result = {1, 1};

    ec_curve_t e0_64 = CURVE_E0;
    ec_curve_52t e0_52 = {0};
    ec_basis_52t e0_three_52 = {0};

    digit_t one_scalar[NWORDS_ORDER] = {1};

    ec_point_t oracle_xdblmul_lane0 = {0};
    ec_point_t oracle_xdblmul_lane1 = {0};
    ec_point_t oracle_xdblmul_bits_lane0 = {0};
    ec_point_t oracle_xdblmul_bits_lane1 = {0};
    ec_point_t oracle_ladder_lane0 = {0};
    ec_point_t oracle_ladder_lane1 = {0};

    ec_point_52t vec_lane0_52 = {0};
    ec_point_52t vec_lane1_52 = {0};
    ec_point_t vec_lane0 = {0};
    ec_point_t vec_lane1 = {0};

    AC_to_A24(&e0_64.A24, &e0_64);
    curve64_to_52(&e0_52, &e0_64);

    ec64to52(&e0_three_52.P, &BASIS_THREE.P);
    ec64to52(&e0_three_52.Q, &BASIS_THREE.Q);
    ec64to52(&e0_three_52.PmQ, &BASIS_THREE.PmQ);

    xDBLMUL(&oracle_xdblmul_lane0,
            &BASIS_THREE.P,
            one_scalar,
            &BASIS_THREE.Q,
            beta_260,
            &BASIS_THREE.PmQ,
            &e0_64);
    xDBLMUL(&oracle_xdblmul_lane1,
            &BASIS_THREE.Q,
            one_scalar,
            &BASIS_THREE.P,
            beta_260,
            &BASIS_THREE.PmQ,
            &e0_64);
    xDBLMUL_bits_local(&oracle_xdblmul_bits_lane0,
                       &BASIS_THREE.P,
                       one_scalar,
                       &BASIS_THREE.Q,
                       beta_260,
                       &BASIS_THREE.PmQ,
                       &e0_64,
                       PROTOCOL_SCALAR_BITS);
    xDBLMUL_bits_local(&oracle_xdblmul_bits_lane1,
                       &BASIS_THREE.Q,
                       one_scalar,
                       &BASIS_THREE.P,
                       beta_260,
                       &BASIS_THREE.PmQ,
                       &e0_64,
                       PROTOCOL_SCALAR_BITS);

    ec_ladder3pt_bits_local(&oracle_ladder_lane0,
                            beta_260,
                            PROTOCOL_SCALAR_BITS,
                            &BASIS_THREE.P,
                            &BASIS_THREE.Q,
                            &BASIS_THREE.PmQ,
                            &e0_64);
    ec_ladder3pt_bits_local(&oracle_ladder_lane1,
                            beta_260,
                            PROTOCOL_SCALAR_BITS,
                            &BASIS_THREE.Q,
                            &BASIS_THREE.P,
                            &BASIS_THREE.PmQ,
                            &e0_64);

    ladder3pt_2x4x1x1w(&vec_lane0_52,
                       &vec_lane1_52,
                       &e0_three_52.P,
                       &e0_three_52.Q,
                       &e0_three_52.PmQ,
                       &e0_three_52.Q,
                       &e0_three_52.P,
                       &e0_three_52.PmQ,
                       &e0_52.A,
                       &e0_52.A,
                       beta_260,
                       PROTOCOL_SCALAR_BITS);

    poke_encrypt_point52_to64_canonical(&vec_lane0, &vec_lane0_52);
    poke_encrypt_point52_to64_canonical(&vec_lane1, &vec_lane1_52);

    result.scalar_oracle_ok =
        poke_encrypt_projective_point_equal(&oracle_xdblmul_lane0, &oracle_ladder_lane0) &&
        poke_encrypt_projective_point_equal(&oracle_xdblmul_lane1, &oracle_ladder_lane1);

    result.vector_matches_scalar =
        poke_encrypt_projective_point_equal(&oracle_ladder_lane0, &vec_lane0) &&
        poke_encrypt_projective_point_equal(&oracle_ladder_lane1, &vec_lane1);

    printf("SCALAR_ORACLE_SHAPE shape=SAME_CURVE lane=0 status=%s\n",
           poke_encrypt_projective_point_equal(&oracle_xdblmul_lane0, &oracle_ladder_lane0)
               ? "PASS"
               : "FAIL");
    printf("SCALAR_ORACLE_SHAPE shape=SAME_CURVE lane=1 status=%s\n",
           poke_encrypt_projective_point_equal(&oracle_xdblmul_lane1, &oracle_ladder_lane1)
               ? "PASS"
               : "FAIL");
    printf("XDBLMUL_BITS_ORACLE_SHAPE shape=SAME_CURVE lane=0 status=%s\n",
           poke_encrypt_projective_point_equal(&oracle_xdblmul_bits_lane0, &oracle_ladder_lane0)
               ? "PASS"
               : "FAIL");
    printf("XDBLMUL_BITS_ORACLE_SHAPE shape=SAME_CURVE lane=1 status=%s\n",
           poke_encrypt_projective_point_equal(&oracle_xdblmul_bits_lane1, &oracle_ladder_lane1)
               ? "PASS"
               : "FAIL");
    printf("XDBLMUL_FULL_VS_BITS shape=SAME_CURVE lane=0 status=%s\n",
           poke_encrypt_projective_point_equal(&oracle_xdblmul_lane0, &oracle_xdblmul_bits_lane0)
               ? "PASS"
               : "FAIL");
    printf("XDBLMUL_FULL_VS_BITS shape=SAME_CURVE lane=1 status=%s\n",
           poke_encrypt_projective_point_equal(&oracle_xdblmul_lane1, &oracle_xdblmul_bits_lane1)
               ? "PASS"
               : "FAIL");
    printf("VECTOR_ORACLE_SHAPE shape=SAME_CURVE lane=0 status=%s\n",
           poke_encrypt_projective_point_equal(&oracle_ladder_lane0, &vec_lane0) ? "PASS" : "FAIL");
    printf("VECTOR_ORACLE_SHAPE shape=SAME_CURVE lane=1 status=%s\n",
           poke_encrypt_projective_point_equal(&oracle_ladder_lane1, &vec_lane1) ? "PASS" : "FAIL");

    return result;
}

int
main(void)
{
    const poke_encrypt_fixture_t *fixture = poke_encrypt_fixture_get();
    scalar_encrypt_replay_checkpoints_t checkpoints = {0};
    digit_t beta_260[NWORDS_ORDER] = {0};
    shape_result_t protocol_shape;
    shape_result_t same_curve_shape;
    int scalar_oracle_all_ok;
    int standalone_under_covers;

    printf("CONTRACT_STATUS=NORMALIZED_A_OVER_C\n");

    if (!scalar_encrypt_replay(&(poke_ct_t){0}, &checkpoints)) {
        printf("SCALAR_SHAPE_SETUP=FAIL\n");
        return 1;
    }

    scalar_truncate_to_bits(beta_260, checkpoints.beta_scalar, PROTOCOL_SCALAR_BITS);

    protocol_shape = run_protocol_shape(fixture, beta_260);
    same_curve_shape = run_same_curve_shape(beta_260);

    scalar_oracle_all_ok = protocol_shape.scalar_oracle_ok && same_curve_shape.scalar_oracle_ok;
    standalone_under_covers =
        (!protocol_shape.scalar_oracle_ok && same_curve_shape.scalar_oracle_ok) ||
        (protocol_shape.vector_matches_scalar != same_curve_shape.vector_matches_scalar);

    printf("SCALAR_ORACLE_STATUS=%s\n", scalar_oracle_all_ok ? "AGREE_260" : "MISMATCH");

    if (standalone_under_covers) {
        printf("STANDALONE_SHAPE_STATUS=UNDER_COVERS_PROTOCOL\n");
    } else {
        printf("STANDALONE_SHAPE_STATUS=MATCHES_PROTOCOL\n");
    }

    return 0;
}
