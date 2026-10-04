#include "poke.h"

#include "curve.h"
#include "curve_extras.h"
#include "endomorphism_action.h"
#include "fp2.h"
#include "torsion_constants.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct xmul4_boundary_t {
    ec_point_51t slot_points[4];
    fp2_vec_t eb_a24_x;
    fp2_vec_t eb_a24_z;
    fp2_vec_t eab_a24_x;
    fp2_vec_t eab_a24_z;
    digit_t omega_scalar[NWORDS_ORDER];
    digit_t omega_inv_scalar[NWORDS_ORDER];
} xmul4_boundary_t;

typedef struct xmul4_case_t {
    const char *name;
    digit_t w1[NWORDS_ORDER];
    digit_t w2[NWORDS_ORDER];
    unsigned kbits;
} xmul4_case_t;

static void
fp2_51to64_local(fp2_t *out, const fp2_vec_t *in)
{
    mp_51to64(&out->re, &in->re);
    mp_51to64(&out->im, &in->im);
}

static int
fp2_vec_all_zero(const fp2_vec_t *a)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        if (a->re[i] != 0 || a->im[i] != 0) {
            return 0;
        }
    }
    return 1;
}

static int
point51_all_zero(const ec_point_51t *p)
{
    return fp2_vec_all_zero(&p->X) && fp2_vec_all_zero(&p->Z);
}

static int
point64_all_zero(const ec_point_t *p)
{
    return fp2_is_zero(&p->x) && fp2_is_zero(&p->z);
}

static int
projective_point_equal(const ec_point_t *a, const ec_point_t *b)
{
    int a_zero = point64_all_zero(a);
    int b_zero = point64_all_zero(b);
    fp2_t lhs;
    fp2_t rhs;

    if (a_zero || b_zero) {
        return a_zero && b_zero;
    }

    fp2_mul(&lhs, &a->x, &b->z);
    fp2_mul(&rhs, &b->x, &a->z);
    fp2_sub(&lhs, &lhs, &rhs);
    return fp2_is_zero(&lhs);
}

static int
a24_points_equal(const fp2_vec_t *x1,
                 const fp2_vec_t *z1,
                 const fp2_vec_t *x2,
                 const fp2_vec_t *z2)
{
    ec_point_t a;
    ec_point_t b;

    fp2_51to64_local(&a.x, x1);
    fp2_51to64_local(&a.z, z1);
    fp2_51to64_local(&b.x, x2);
    fp2_51to64_local(&b.z, z2);

    return projective_point_equal(&a, &b);
}

static void
copy_scalar_words(digit_t dst[NWORDS_ORDER], const digit_t src[NWORDS_ORDER])
{
    memcpy(dst, src, NWORDS_ORDER * sizeof(digit_t));
}

static void
clear_scalar_words(digit_t dst[NWORDS_ORDER])
{
    memset(dst, 0, NWORDS_ORDER * sizeof(digit_t));
}

static int
scalar_all_zero(const digit_t src[NWORDS_ORDER])
{
    for (int i = 0; i < NWORDS_ORDER; i++) {
        if (src[i] != 0) {
            return 0;
        }
    }
    return 1;
}

static int
local_ibz_random_unit(ibz_t *q, const ibz_t *modulus)
{
    ibz_t gcd;
    ibz_init(&gcd);

    while (1) {
        ibz_rand_interval(q, &ibz_const_zero, modulus);
        ibz_gcd(&gcd, q, modulus);
        if (ibz_is_one(&gcd)) {
            break;
        }
    }

    ibz_finalize(&gcd);
    return 1;
}

static void
set_one_scalar(digit_t dst[NWORDS_ORDER])
{
    clear_scalar_words(dst);
    dst[0] = 1;
}

static void
set_topbit_power_of_2_scalar(digit_t dst[NWORDS_ORDER])
{
    clear_scalar_words(dst);
    dst[(POWER_OF_2 - 1) / RADIX] = (digit_t)1 << ((POWER_OF_2 - 1) % RADIX);
}

static int
capture_protocol_boundary(xmul4_boundary_t *boundary)
{
    poke_sk_t sk;
    poke_pk_t pk;
    ibz_t beta, omega, omega_inv, modulus;
    digit_t beta_scalar[NWORDS_ORDER] = { 0 };
    ec_basis_51t e0_two, e0_xy, e0_three, ea_two, ea_xy, ea_three;
    ec_curve_t e0_64;
    ec_curve_51t e0, ea;
    ec_point_51t k1, k2;
    ec_point_51t pts[6], pts1[6];
    ec_point_51t eb_a24, eab_a24;

    memset(&sk, 0, sizeof(sk));
    memset(&pk, 0, sizeof(pk));
    memset(boundary, 0, sizeof(*boundary));
    memset(&e0, 0, sizeof(e0));
    memset(&ea, 0, sizeof(ea));

    ibz_init(&beta);
    ibz_init(&omega);
    ibz_init(&omega_inv);
    ibz_init(&modulus);

    ibz_div_2exp(&modulus, &TORSION_PLUS_2POWER, 2);
    local_ibz_random_unit(&beta, &TORSION_PLUS_3POWER);
    local_ibz_random_unit(&omega, &modulus);
    ibz_invmod(&omega_inv, &omega, &modulus);
    ibz_to_digits(beta_scalar, &beta);
    ibz_to_digits(boundary->omega_scalar, &omega);
    ibz_to_digits(boundary->omega_inv_scalar, &omega_inv);

    if (!keygen(&sk, &pk)) {
        printf("XMUL4_PROTOCOL_SETUP keygen=FAIL\n");
        ibz_finalize(&modulus);
        ibz_finalize(&omega_inv);
        ibz_finalize(&omega);
        ibz_finalize(&beta);
        return 0;
    }

    e0_64 = CURVE_E0;
    AC_to_A24(&e0_64.A24, &e0_64);

    mp_64to51(&e0.A.re, &e0_64.A.re);
    mp_64to51(&e0.A.im, &e0_64.A.im);
    mp_64to51(&e0.C.re, &e0_64.C.re);
    mp_64to51(&e0.C.im, &e0_64.C.im);
    ec64to51(&e0.A24, &e0_64.A24);
    e0.is_A24_computed_and_normalized = true;

    mp_64to51(&ea.A.re, &pk.EA.A.re);
    mp_64to51(&ea.A.im, &pk.EA.A.im);
    mp_64to51(&ea.C.re, &pk.EA.C.re);
    mp_64to51(&ea.C.im, &pk.EA.C.im);
    ec64to51(&ea.A24, &pk.EA.A24);
    ea.is_A24_computed_and_normalized = pk.EA.is_A24_computed_and_normalized;

    ec64to51(&e0_two.P, &BASIS_EVEN.P);
    ec64to51(&e0_two.Q, &BASIS_EVEN.Q);
    ec64to51(&e0_two.PmQ, &BASIS_EVEN.PmQ);
    ec64to51(&e0_xy.P, &BASIS_C.P);
    ec64to51(&e0_xy.Q, &BASIS_C.Q);
    ec64to51(&e0_xy.PmQ, &BASIS_C.PmQ);
    ec64to51(&e0_three.P, &BASIS_THREE.P);
    ec64to51(&e0_three.Q, &BASIS_THREE.Q);
    ec64to51(&e0_three.PmQ, &BASIS_THREE.PmQ);

    ec64to51(&ea_two.P, &pk.PQ2.P);
    ec64to51(&ea_two.Q, &pk.PQ2.Q);
    ec64to51(&ea_two.PmQ, &pk.PQ2.PmQ);
    ec64to51(&ea_xy.P, &pk.PQxy.P);
    ec64to51(&ea_xy.Q, &pk.PQxy.Q);
    ec64to51(&ea_xy.PmQ, &pk.PQxy.PmQ);
    ec64to51(&ea_three.P, &pk.PQ3.P);
    ec64to51(&ea_three.Q, &pk.PQ3.Q);
    ec64to51(&ea_three.PmQ, &pk.PQ3.PmQ);

    ladder3pt_2x4x1x1w(&k1,
                       &k2,
                       &e0_three.P,
                       &e0_three.Q,
                       &e0_three.PmQ,
                       &ea_three.P,
                       &ea_three.Q,
                       &ea_three.PmQ,
                       &e0.A,
                       &ea.A,
                       beta_scalar,
                       THREEpF_bitlen);

    pts[0] = e0_two.P;
    pts[1] = e0_two.Q;
    pts[2] = e0_two.PmQ;
    pts[3] = e0_xy.P;
    pts[4] = e0_xy.Q;
    pts[5] = e0_xy.PmQ;

    pts1[0] = ea_two.P;
    pts1[1] = ea_two.Q;
    pts1[2] = ea_two.PmQ;
    pts1[3] = ea_xy.P;
    pts1[4] = ea_xy.Q;
    pts1[5] = ea_xy.PmQ;

    eb_a24 = e0.A24;
    eab_a24 = ea.A24;
    vec_3isog(&k1, &eb_a24, pts, POWER_OF_3);
    vec_3isog(&k2, &eab_a24, pts1, POWER_OF_3);

    boundary->slot_points[0] = pts[0];
    boundary->slot_points[1] = pts[1];
    boundary->slot_points[2] = pts1[0];
    boundary->slot_points[3] = pts1[1];
    memcpy(&boundary->eb_a24_x, &eb_a24.X, sizeof(fp2_vec_t));
    memcpy(&boundary->eb_a24_z, &eb_a24.Z, sizeof(fp2_vec_t));
    memcpy(&boundary->eab_a24_x, &eab_a24.X, sizeof(fp2_vec_t));
    memcpy(&boundary->eab_a24_z, &eab_a24.Z, sizeof(fp2_vec_t));

    ibz_finalize(&modulus);
    ibz_finalize(&omega_inv);
    ibz_finalize(&omega);
    ibz_finalize(&beta);
    return 1;
}

static int
validate_boundary(const xmul4_boundary_t *boundary, int report)
{
    int ok = 1;

    if (fp2_vec_all_zero(&boundary->eb_a24_x) || fp2_vec_all_zero(&boundary->eb_a24_z)) {
        if (report) {
            printf("XMUL4_PROTOCOL_BOUNDARY check=EB_A24_NONZERO status=FAIL\n");
        }
        ok = 0;
    }
    if (fp2_vec_all_zero(&boundary->eab_a24_x) || fp2_vec_all_zero(&boundary->eab_a24_z)) {
        if (report) {
            printf("XMUL4_PROTOCOL_BOUNDARY check=EAB_A24_NONZERO status=FAIL\n");
        }
        ok = 0;
    }
    if (a24_points_equal(&boundary->eb_a24_x,
                         &boundary->eb_a24_z,
                         &boundary->eab_a24_x,
                         &boundary->eab_a24_z)) {
        if (report) {
            printf("XMUL4_PROTOCOL_BOUNDARY check=TWO_DISTINCT_CURVES status=FAIL\n");
        }
        ok = 0;
    }
    for (int lane = 0; lane < 4; lane++) {
        if (point51_all_zero(&boundary->slot_points[lane])) {
            if (report) {
                printf("XMUL4_PROTOCOL_BOUNDARY check=INPUT_NONZERO lane=%d status=FAIL\n", lane);
            }
            ok = 0;
        }
    }

    if (ok && report) {
        printf("XMUL4_PROTOCOL_BOUNDARY status=PASS\n");
    }
    return ok;
}

static int
generate_fresh_omega_pair(digit_t w1[NWORDS_ORDER], digit_t w2[NWORDS_ORDER])
{
    ibz_t omega, omega_inv, modulus;

    ibz_init(&omega);
    ibz_init(&omega_inv);
    ibz_init(&modulus);

    ibz_div_2exp(&modulus, &TORSION_PLUS_2POWER, 2);
    local_ibz_random_unit(&omega, &modulus);
    ibz_invmod(&omega_inv, &omega, &modulus);
    ibz_to_digits(w1, &omega);
    ibz_to_digits(w2, &omega_inv);

    ibz_finalize(&modulus);
    ibz_finalize(&omega_inv);
    ibz_finalize(&omega);
    return 1;
}

static int
build_scalar_cases(xmul4_case_t cases[6], const xmul4_boundary_t *boundary)
{
    memset(cases, 0, 6 * sizeof(xmul4_case_t));

    cases[0].name = "real_omega";
    copy_scalar_words(cases[0].w1, boundary->omega_scalar);
    copy_scalar_words(cases[0].w2, boundary->omega_inv_scalar);
    cases[0].kbits = POWER_OF_2;

    cases[1].name = "fresh_omega";
    generate_fresh_omega_pair(cases[1].w1, cases[1].w2);
    cases[1].kbits = POWER_OF_2;

    cases[2].name = "w1_one_w2_real_inv";
    set_one_scalar(cases[2].w1);
    copy_scalar_words(cases[2].w2, boundary->omega_inv_scalar);
    cases[2].kbits = POWER_OF_2;

    cases[3].name = "w1_real_w2_one";
    copy_scalar_words(cases[3].w1, boundary->omega_scalar);
    set_one_scalar(cases[3].w2);
    cases[3].kbits = POWER_OF_2;

    cases[4].name = "top_bit_only_power_of_2";
    set_topbit_power_of_2_scalar(cases[4].w1);
    set_topbit_power_of_2_scalar(cases[4].w2);
    cases[4].kbits = POWER_OF_2;

    cases[5].name = "one_one_1bit";
    set_one_scalar(cases[5].w1);
    set_one_scalar(cases[5].w2);
    cases[5].kbits = 1;

    return 6;
}

static int
run_scalar_case(const xmul4_boundary_t *boundary, const xmul4_case_t *test_case, int round)
{
    ec_point_51t vec_out51[4];
    ec_point_51t exp_out51[4];
    ec_point_t scalar_in[4];
    ec_point_t scalar_out[4];
    ec_point_t vec_out[4];
    ec_point_t exp_out[4];
    ec_point_t eb_a24_64;
    ec_point_t eab_a24_64;
    int ok = 1;

    if (scalar_all_zero(test_case->w1) && scalar_all_zero(test_case->w2)) {
        printf("XMUL4_PROTOCOL_CASE case=%s round=%d check=SCALARS_NONZERO status=FAIL\n",
               test_case->name,
               round);
        return 0;
    }

    for (int lane = 0; lane < 4; lane++) {
        vec_out51[lane] = boundary->slot_points[lane];
        exp_out51[lane] = boundary->slot_points[lane];
        ec51to64(&scalar_in[lane], &boundary->slot_points[lane]);
    }

    fp2_51to64_local(&eb_a24_64.x, &boundary->eb_a24_x);
    fp2_51to64_local(&eb_a24_64.z, &boundary->eb_a24_z);
    fp2_51to64_local(&eab_a24_64.x, &boundary->eab_a24_x);
    fp2_51to64_local(&eab_a24_64.z, &boundary->eab_a24_z);

    xMUL_4x1x2x1w(&vec_out51[0], &vec_out51[1], &vec_out51[2], &vec_out51[3],
        (const digit_t *const[]){test_case->w1, test_case->w2, test_case->w1, test_case->w2}, test_case->kbits,
        (const fp2_vec_t *const[]){&boundary->eb_a24_x, &boundary->eb_a24_x, &boundary->eab_a24_x, &boundary->eab_a24_x},
        (const fp2_vec_t *const[]){&boundary->eb_a24_z, &boundary->eb_a24_z, &boundary->eab_a24_z, &boundary->eab_a24_z});

    xMUL_4x1x2x1w(&exp_out51[0], &exp_out51[1], &exp_out51[2], &exp_out51[3],
        (const digit_t *const[]){test_case->w1, test_case->w2, test_case->w1, test_case->w2}, test_case->kbits,
        (const fp2_vec_t *const[]){&boundary->eb_a24_x, &boundary->eb_a24_x, &boundary->eab_a24_x, &boundary->eab_a24_x},
        (const fp2_vec_t *const[]){&boundary->eb_a24_z, &boundary->eb_a24_z, &boundary->eab_a24_z, &boundary->eab_a24_z});

    for (int lane = 0; lane < 4; lane++) {
        const digit_t *lane_scalar = (lane == 0 || lane == 2) ? test_case->w1 : test_case->w2;
        const ec_point_t *lane_a24 = (lane < 2) ? &eb_a24_64 : &eab_a24_64;
        const char *curve_id = (lane < 2) ? "EB" : "EAB";
        const char *scalar_id = (lane == 0 || lane == 2) ? "w1" : "w2";
        int input_zero;
        int scalar_zero;
        int vector_zero;
        int experiment_zero;
        int eq;
        int exp_eq;
        int vec_exp_eq;

        ec51to64(&vec_out[lane], &vec_out51[lane]);
        ec51to64(&exp_out[lane], &exp_out51[lane]);
        xMULv2(&scalar_out[lane], &scalar_in[lane], lane_scalar, (int)test_case->kbits, lane_a24);

        input_zero = point64_all_zero(&scalar_in[lane]);
        scalar_zero = point64_all_zero(&scalar_out[lane]);
        vector_zero = point64_all_zero(&vec_out[lane]);
        experiment_zero = point64_all_zero(&exp_out[lane]);
        eq = projective_point_equal(&scalar_out[lane], &vec_out[lane]);
        exp_eq = projective_point_equal(&scalar_out[lane], &exp_out[lane]);
        vec_exp_eq = projective_point_equal(&vec_out[lane], &exp_out[lane]);

        printf("XMUL4_PROTOCOL_LANE case=%s round=%d lane=%d curve=%s scalar=%s input_zero=%d scalar_zero=%d vector_zero=%d experiment_zero=%d current_eq=%s experiment_eq=%s current_experiment_eq=%s\n",
               test_case->name,
               round,
               lane,
               curve_id,
               scalar_id,
               input_zero,
               scalar_zero,
               vector_zero,
               experiment_zero,
               eq ? "PASS" : "FAIL",
               exp_eq ? "PASS" : "FAIL",
               vec_exp_eq ? "PASS" : "FAIL");

        if (!eq || !exp_eq || !vec_exp_eq) {
            ok = 0;
        }
        if (!input_zero && scalar_zero && vector_zero && experiment_zero) {
            ok = 0;
        }
    }

    printf("XMUL4_PROTOCOL_CASE case=%s round=%d status=%s\n",
           test_case->name,
           round,
           ok ? "PASS" : "FAIL");
    return ok;
}

int
main(int argc, char **argv)
{
    int rounds = 1;
    int ok = 1;
    int total_cases = 0;
    int total_lanes = 0;

    if (argc > 1) {
        rounds = atoi(argv[1]);
        if (rounds <= 0) {
            rounds = 1;
        }
    }

    for (int round = 0; round < rounds; round++) {
        xmul4_boundary_t boundary;
        xmul4_case_t cases[6];
        int case_count;
        int have_boundary = 0;

        for (int attempt = 0; attempt < 32; attempt++) {
            if (!capture_protocol_boundary(&boundary)) {
                continue;
            }
            if (validate_boundary(&boundary, 0)) {
                have_boundary = 1;
                break;
            }
        }
        if (!have_boundary) {
            validate_boundary(&boundary, 1);
            ok = 0;
            break;
        }
        validate_boundary(&boundary, 1);

        case_count = build_scalar_cases(cases, &boundary);
        for (int i = 0; i < case_count; i++) {
            total_cases++;
            total_lanes += 4;
            if (!run_scalar_case(&boundary, &cases[i], round)) {
                ok = 0;
            }
        }
    }

    printf("XMUL4_PROTOCOL_SUMMARY rounds=%d cases=%d lanes=%d status=%s\n",
           rounds,
           total_cases,
           total_lanes,
           ok ? "PASS" : "FAIL");
    return ok ? 0 : 1;
}
