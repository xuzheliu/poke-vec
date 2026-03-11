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
    ec_point_t oracle_ladder_lane0 = {0};
    ec_point_t oracle_ladder_lane1 = {0};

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

    printf("SCALAR_ORACLE_SHAPE shape=PROTOCOL lane=0 status=%s\n",
           poke_encrypt_projective_point_equal(&oracle_xdblmul_lane0, &oracle_ladder_lane0)
               ? "PASS"
               : "FAIL");
    printf("SCALAR_ORACLE_SHAPE shape=PROTOCOL lane=1 status=%s\n",
           poke_encrypt_projective_point_equal(&oracle_xdblmul_lane1, &oracle_ladder_lane1)
               ? "PASS"
               : "FAIL");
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
