#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include <curve.h>
#include <fips202.h>
#include <torsion_constants.h>

#include "poke-encrypt-comparison.h"

#define PROTOCOL_SCALAR_BITS 260U
#define FULL_SCALAR_BITS ((size_t)NWORDS_FIELD * RADIX)

#define main poke_encrypt_fixture_embedded_main
#include "poke-encrypt-fixture.c"
#undef main

#define main poke_encrypt_comparison_embedded_main
#include "poke-encrypt-comparison.c"
#undef main

static void
fp2_64to52_local(fp2_52t *dst, const fp2_t *src)
{
    mp_64to52(&dst->re, &src->re);
    mp_64to52(&dst->im, &src->im);
}

static void
fp2_52to64_local(fp2_t *dst, const fp2_52t *src)
{
    mp_52to64(&dst->re, &src->re);
    mp_52to64(&dst->im, &src->im);
}

static void
curve64_to_52_local(ec_curve_52t *dst, const ec_curve_t *src)
{
    fp2_64to52_local(&dst->A, &src->A);
    fp2_64to52_local(&dst->C, &src->C);
    ec64to52(&dst->A24, &src->A24);
    dst->is_A24_computed_and_normalized = src->is_A24_computed_and_normalized;
}

static void
curve_recompute_normalized_a24(ec_curve_t *curve)
{
    AC_to_A24(&curve->A24, curve);
    ec_normalize_point(&curve->A24);
    curve->is_A24_computed_and_normalized = true;
}

static void
curve_affine_a(fp2_t *out, const ec_curve_t *curve)
{
    fp2_t c_inv;

    fp2_copy(&c_inv, &curve->C);
    fp2_inv(&c_inv);
    fp2_mul(out, &curve->A, &c_inv);
}

static int
check_affine_a_matches(const char *label, const ec_curve_t *curve, const fp2_52t *vector_a)
{
    fp2_t expected;
    fp2_t actual;
    int c_is_one = fp2_is_one(&curve->C) != 0;
    int a_matches;

    curve_affine_a(&expected, curve);
    fp2_52to64_local(&actual, vector_a);
    a_matches = fp2_is_equal(&actual, &expected) != 0;

    printf("LADDER3PT_AFFINE_A curve=%s c_is_one=%s a_over_c=%s\n",
           label,
           c_is_one ? "YES" : "NO",
           a_matches ? "PASS" : "FAIL");

    return a_matches;
}

static void
scalar_truncate_to_bits(digit_t out[NWORDS_ORDER], const digit_t in[NWORDS_ORDER], size_t bits)
{
    const size_t word_bits = sizeof(digit_t) * 8U;
    const size_t full_words = bits / word_bits;
    const size_t rem_bits = bits % word_bits;
    const size_t keep_words = full_words + (rem_bits != 0U ? 1U : 0U);

    memcpy(out, in, sizeof(digit_t) * NWORDS_ORDER);

    if (keep_words < NWORDS_ORDER) {
        memset(out + keep_words, 0, sizeof(digit_t) * (NWORDS_ORDER - keep_words));
    }

    if (rem_bits != 0U && full_words < NWORDS_ORDER) {
        out[full_words] &= (((digit_t)1 << rem_bits) - 1);
    }
}

static int
print_order_status(const char *curve_label,
                   const char *stage,
                   const char *point_label,
                   const ec_point_t *point,
                   const ec_curve_t *curve)
{
    const size_t exponent = TORSION_PLUS_ODD_POWERS[0];
    digit_t three[NWORDS_ORDER] = {0};
    ec_point_t test;
    const char *kind;
    int ok = 0;

    three[0] = 3;
    test = *point;

    if (ec_is_zero(&test)) {
        kind = "ZERO";
    } else {
        for (size_t i = 0; i + 1 < exponent; i++) {
            ec_mul(&test, curve, three, &test);
        }

        if (ec_is_zero(&test)) {
            kind = "LOWER_ORDER";
        } else {
            ec_mul(&test, curve, three, &test);
            if (ec_is_zero(&test)) {
                kind = "FULL_ORDER";
                ok = 1;
            } else {
                kind = "NOT_KILLED_BY_3E";
            }
        }
    }

    printf("LADDER3PT_ORDER curve=%s stage=%s point=%s status=%s kind=%s\n",
           curve_label,
           stage,
           point_label,
           ok ? "PASS" : "FAIL",
           kind);

    return ok;
}

static int
check_input_orders(const char *curve_label, const ec_basis_t *basis, const ec_curve_t *curve)
{
    int ok = 1;

    ok &= print_order_status(curve_label, "input", "P", &basis->P, curve);
    ok &= print_order_status(curve_label, "input", "Q", &basis->Q, curve);
    ok &= print_order_status(curve_label, "input", "PmQ", &basis->PmQ, curve);

    return ok;
}

static void
print_lane_input_fingerprint(int lane,
                             const char *label,
                             const ec_basis_52t *basis,
                             const fp2_52t *curve_a,
                             const digit_t beta_scalar[NWORDS_ORDER])
{
    unsigned char material[sizeof(ec_basis_52t) + sizeof(fp2_52t) + sizeof(digit_t) * NWORDS_ORDER] = {0};
    unsigned char digest[16] = {0};
    char digest_hex[33] = {0};
    size_t offset = 0;

    memcpy(material + offset, basis, sizeof(ec_basis_52t));
    offset += sizeof(ec_basis_52t);
    memcpy(material + offset, curve_a, sizeof(fp2_52t));
    offset += sizeof(fp2_52t);
    memcpy(material + offset, beta_scalar, sizeof(digit_t) * NWORDS_ORDER);

    SHAKE256(digest, sizeof(digest), material, sizeof(material));
    hex_encode(digest_hex, digest, sizeof(digest));

    printf("PROTOCOL_SHAPE_INPUT lane=%d label=%s fingerprint=%s\n", lane, label, digest_hex);
}

int
main(void)
{
    const poke_encrypt_fixture_t *fixture = poke_encrypt_fixture_get();
    scalar_encrypt_replay_checkpoints_t checkpoints = {0};
    digit_t beta_scalar[NWORDS_ORDER] = {0};
    digit_t beta_e0[NWORDS_ORDER] = {0};
    digit_t beta_ea[NWORDS_ORDER] = {0};
    digit_t one_scalar[NWORDS_ORDER] = {1};

    ec_point_t scalar_k1 = {0};
    ec_point_t scalar_k2 = {0};
    ec_point_t xdblmul_e0_pmq = {0};
    ec_point_t xdblmul_ea_pmq = {0};
    ec_point_t xdblmul_e0_plus = {0};
    ec_point_t xdblmul_ea_plus = {0};
    ec_point_t e0_plus = {0};
    ec_point_t ea_plus = {0};
    ec_point_t vector_k1 = {0};
    ec_point_t vector_k2 = {0};
    ec_point_t vector_full_k1 = {0};
    ec_point_t vector_full_k2 = {0};

    ec_basis_52t E0_three = {0};
    ec_basis_52t EA_three = {0};
    ec_curve_t E0_64;
    ec_curve_t EA_64;

    printf("CONTRACT_STATUS=NORMALIZED_A_OVER_C\n");
    ec_curve_52t E0 = {0};
    ec_curve_52t EA = {0};
    ec_point_52t vec_k1_52 = {0};
    ec_point_52t vec_k2_52 = {0};
    ec_point_52t vec_full_k1_52 = {0};
    ec_point_52t vec_full_k2_52 = {0};

    int lane_e0_ok;
    int lane_ea_ok;
    int full_lane_e0_ok;
    int full_lane_ea_ok;
    int xdblmul_e0_pmq_ladder_ok;
    int xdblmul_e0_pmq_vector_ok;
    int xdblmul_ea_pmq_ladder_ok;
    int xdblmul_ea_pmq_vector_ok;
    int xdblmul_e0_plus_ladder_ok;
    int xdblmul_e0_plus_vector_ok;
    int xdblmul_ea_plus_ladder_ok;
    int xdblmul_ea_plus_vector_ok;
    int xdblmul_convention_ok;
    int order_ok;
    int affine_a_ok;

    printf("COVERAGE_CLASS=PROTOCOL_SHAPED_MIXED_LANE\n");
    printf("SCALAR_ORACLE=ec_ladder3pt\n");

    if (!scalar_encrypt_replay(&(poke_ct_t){0}, &checkpoints)) {
        printf("PROTOCOL_SHAPED_MIXED_LANE setup=FAIL\n");
        return 1;
    }

    scalar_truncate_to_bits(beta_scalar, checkpoints.beta_scalar, PROTOCOL_SCALAR_BITS);
    memcpy(beta_e0, beta_scalar, sizeof(beta_e0));
    memcpy(beta_ea, beta_scalar, sizeof(beta_ea));

    E0_64 = CURVE_E0;
    EA_64 = fixture->pk.EA;
    curve_recompute_normalized_a24(&E0_64);
    curve_recompute_normalized_a24(&EA_64);

    ec_ladder3pt(&scalar_k1, beta_e0, &BASIS_THREE.P, &BASIS_THREE.Q, &BASIS_THREE.PmQ, &E0_64);
    ec_ladder3pt(&scalar_k2, beta_ea, &fixture->pk.PQ3.P, &fixture->pk.PQ3.Q, &fixture->pk.PQ3.PmQ, &EA_64);
    xDBLMUL(&xdblmul_e0_pmq,
            &BASIS_THREE.P,
            one_scalar,
            &BASIS_THREE.Q,
            beta_scalar,
            &BASIS_THREE.PmQ,
            &E0_64);
    xDBLMUL(&xdblmul_ea_pmq,
            &fixture->pk.PQ3.P,
            one_scalar,
            &fixture->pk.PQ3.Q,
            beta_scalar,
            &fixture->pk.PQ3.PmQ,
            &EA_64);
    xADD(&e0_plus, &BASIS_THREE.P, &BASIS_THREE.Q, &BASIS_THREE.PmQ);
    xADD(&ea_plus, &fixture->pk.PQ3.P, &fixture->pk.PQ3.Q, &fixture->pk.PQ3.PmQ);
    xDBLMUL(&xdblmul_e0_plus,
            &BASIS_THREE.P,
            one_scalar,
            &BASIS_THREE.Q,
            beta_scalar,
            &e0_plus,
            &E0_64);
    xDBLMUL(&xdblmul_ea_plus,
            &fixture->pk.PQ3.P,
            one_scalar,
            &fixture->pk.PQ3.Q,
            beta_scalar,
            &ea_plus,
            &EA_64);

    curve64_to_52_local(&E0, &E0_64);
    curve64_to_52_local(&EA, &EA_64);

    affine_a_ok = check_affine_a_matches("E0", &E0_64, &E0.A);
    affine_a_ok &= check_affine_a_matches("EA", &EA_64, &EA.A);

    order_ok = check_input_orders("E0", &BASIS_THREE, &E0_64);
    order_ok &= check_input_orders("EA", &fixture->pk.PQ3, &EA_64);

    ec64to52(&E0_three.P, &BASIS_THREE.P);
    ec64to52(&E0_three.Q, &BASIS_THREE.Q);
    ec64to52(&E0_three.PmQ, &BASIS_THREE.PmQ);

    ec64to52(&EA_three.P, &fixture->pk.PQ3.P);
    ec64to52(&EA_three.Q, &fixture->pk.PQ3.Q);
    ec64to52(&EA_three.PmQ, &fixture->pk.PQ3.PmQ);

    print_lane_input_fingerprint(0, "E0", &E0_three, &E0.A, beta_scalar);
    print_lane_input_fingerprint(1, "EA", &EA_three, &EA.A, beta_scalar);

    ladder3pt_2x4x1x1w(&vec_k1_52,
                       &vec_k2_52,
                       &E0_three.P,
                       &E0_three.Q,
                       &E0_three.PmQ,
                       &EA_three.P,
                       &EA_three.Q,
                       &EA_three.PmQ,
                       &E0.A,
                       &EA.A,
                       beta_scalar,
                       PROTOCOL_SCALAR_BITS);

    poke_encrypt_point52_to64_canonical(&vector_k1, &vec_k1_52);
    poke_encrypt_point52_to64_canonical(&vector_k2, &vec_k2_52);

    ladder3pt_2x4x1x1w(&vec_full_k1_52,
                       &vec_full_k2_52,
                       &E0_three.P,
                       &E0_three.Q,
                       &E0_three.PmQ,
                       &EA_three.P,
                       &EA_three.Q,
                       &EA_three.PmQ,
                       &E0.A,
                       &EA.A,
                       beta_scalar,
                       FULL_SCALAR_BITS);

    poke_encrypt_point52_to64_canonical(&vector_full_k1, &vec_full_k1_52);
    poke_encrypt_point52_to64_canonical(&vector_full_k2, &vec_full_k2_52);

    order_ok &= print_order_status("E0", "output", "scalar", &scalar_k1, &E0_64);
    order_ok &= print_order_status("E0", "output", "vector", &vector_k1, &E0_64);
    order_ok &= print_order_status("EA", "output", "scalar", &scalar_k2, &EA_64);
    order_ok &= print_order_status("EA", "output", "vector", &vector_k2, &EA_64);
    (void)print_order_status("E0", "full_bits_vector", "vector", &vector_full_k1, &E0_64);
    (void)print_order_status("EA", "full_bits_vector", "vector", &vector_full_k2, &EA_64);

    lane_e0_ok = poke_encrypt_projective_point_equal(&scalar_k1, &vector_k1);
    lane_ea_ok = poke_encrypt_projective_point_equal(&scalar_k2, &vector_k2);
    full_lane_e0_ok = poke_encrypt_projective_point_equal(&scalar_k1, &vector_full_k1);
    full_lane_ea_ok = poke_encrypt_projective_point_equal(&scalar_k2, &vector_full_k2);
    xdblmul_e0_pmq_ladder_ok = poke_encrypt_projective_point_equal(&xdblmul_e0_pmq, &scalar_k1);
    xdblmul_e0_pmq_vector_ok = poke_encrypt_projective_point_equal(&xdblmul_e0_pmq, &vector_k1);
    xdblmul_ea_pmq_ladder_ok = poke_encrypt_projective_point_equal(&xdblmul_ea_pmq, &scalar_k2);
    xdblmul_ea_pmq_vector_ok = poke_encrypt_projective_point_equal(&xdblmul_ea_pmq, &vector_k2);
    xdblmul_e0_plus_ladder_ok = poke_encrypt_projective_point_equal(&xdblmul_e0_plus, &scalar_k1);
    xdblmul_e0_plus_vector_ok = poke_encrypt_projective_point_equal(&xdblmul_e0_plus, &vector_k1);
    xdblmul_ea_plus_ladder_ok = poke_encrypt_projective_point_equal(&xdblmul_ea_plus, &scalar_k2);
    xdblmul_ea_plus_vector_ok = poke_encrypt_projective_point_equal(&xdblmul_ea_plus, &vector_k2);
    xdblmul_convention_ok = xdblmul_e0_pmq_ladder_ok
        && xdblmul_e0_pmq_vector_ok
        && xdblmul_ea_pmq_ladder_ok
        && xdblmul_ea_pmq_vector_ok
        && !xdblmul_e0_plus_ladder_ok
        && !xdblmul_e0_plus_vector_ok
        && !xdblmul_ea_plus_ladder_ok
        && !xdblmul_ea_plus_vector_ok;

    printf("PROTOCOL_SHAPED_MIXED_LANE lane=0 label=E0 status=%s\n", lane_e0_ok ? "PASS" : "FAIL");
    printf("PROTOCOL_SHAPED_MIXED_LANE lane=1 label=EA status=%s\n", lane_ea_ok ? "PASS" : "FAIL");
    printf("FULL_BITS_LADDER_COMPARE lane=0 label=E0 scalar_vs_vector status=%s\n",
           full_lane_e0_ok ? "PASS" : "FAIL");
    printf("FULL_BITS_LADDER_COMPARE lane=1 label=EA scalar_vs_vector status=%s\n",
           full_lane_ea_ok ? "PASS" : "FAIL");
    printf("XDBLMUL_CONVENTION curve=E0 expression=P+rQ pq=x(P-Q) ladder3pt=%s vector=%s\n",
           xdblmul_e0_pmq_ladder_ok ? "PASS" : "FAIL",
           xdblmul_e0_pmq_vector_ok ? "PASS" : "FAIL");
    printf("XDBLMUL_CONVENTION curve=EA expression=P+rQ pq=x(P-Q) ladder3pt=%s vector=%s\n",
           xdblmul_ea_pmq_ladder_ok ? "PASS" : "FAIL",
           xdblmul_ea_pmq_vector_ok ? "PASS" : "FAIL");
    printf("XDBLMUL_CONVENTION curve=E0 expression=P+rQ pq=x(P+Q) ladder3pt=%s vector=%s\n",
           xdblmul_e0_plus_ladder_ok ? "PASS" : "FAIL",
           xdblmul_e0_plus_vector_ok ? "PASS" : "FAIL");
    printf("XDBLMUL_CONVENTION curve=EA expression=P+rQ pq=x(P+Q) ladder3pt=%s vector=%s\n",
           xdblmul_ea_plus_ladder_ok ? "PASS" : "FAIL",
           xdblmul_ea_plus_vector_ok ? "PASS" : "FAIL");

    if (lane_e0_ok && !lane_ea_ok) {
        printf("PROTOCOL_SHAPED_MIXED_LANE result=E0_PASS_EA_FAIL\n");
    } else {
        printf("PROTOCOL_SHAPED_MIXED_LANE result=NO_MISMATCH\n");
    }

    printf("LADDER3PT_ORDER_STATUS=%s\n", order_ok ? "PASS" : "FAIL");
    printf("LADDER3PT_AFFINE_A_STATUS=%s\n", affine_a_ok ? "PASS" : "FAIL");
    printf("LADDER3PT_COMPARE_STATUS=%s\n", (lane_e0_ok && lane_ea_ok) ? "PASS" : "FAIL");
    printf("XDBLMUL_CONVENTION_STATUS=%s\n", xdblmul_convention_ok ? "PASS" : "FAIL");

    return (order_ok && affine_a_ok && lane_e0_ok && lane_ea_ok && xdblmul_convention_ok) ? 0 : 1;
}
