#include "poke.h"
#include <hd.h>
#include <endomorphism_action.h>
#include <torsion_constants.h>
#include <klpt.h>
#include <quaternion.h>
#include <intbig.h>
#include <ec.h>
#include <rng.h>
#include <id2iso.h>
#include <biextension.h>
#include <fips202.h>
#include <stdio.h>
#include <string.h>
#include "curve.h"
#include "fp431_vec.h"

#ifndef POKE_PRE_XMUL_C24_TRACE
#define POKE_PRE_XMUL_C24_TRACE 0
#endif

#ifndef POKE_ENCRYPT_PROFILE
#define POKE_ENCRYPT_PROFILE 0
#endif

#if POKE_ENCRYPT_PROFILE
#include <bench.h>
#include <inttypes.h>
#include <stdlib.h>

typedef enum {
    POKE_ENC_PROF_PRE_VECTOR_SETUP = 0,
    POKE_ENC_PROF_VEC_CONVERT_INPUTS,
    POKE_ENC_PROF_LADDER3PT,
    POKE_ENC_PROF_VEC3ISOG_EB,
    POKE_ENC_PROF_VEC3ISOG_EAB,
    POKE_ENC_PROF_XMUL4_MASK,
    POKE_ENC_PROF_VXADD,
    POKE_ENC_PROF_VEC_BISCALAR,
    POKE_ENC_PROF_TO_SCALAR_CT,
    POKE_ENC_PROF_HASH_XOR,
    POKE_ENC_PROF_FINALIZE,
    POKE_ENC_PROF_COUNT
} poke_encrypt_profile_stage_t;

static const char *const poke_encrypt_profile_names[POKE_ENC_PROF_COUNT] = {
    "pre_vector_setup",
    "vec_convert_inputs",
    "ladder3pt_2x4",
    "vec_3isog_EB",
    "vec_3isog_EAB",
    "xMUL_4x",
    "vxadd_2x4",
    "vec_biscalar_8x",
    "to_scalar_ct",
    "hash_xor",
    "finalize"
};

static uint64_t poke_encrypt_profile_totals[POKE_ENC_PROF_COUNT];
static uint64_t poke_encrypt_profile_count;
static int poke_encrypt_profile_registered;

static void
poke_encrypt_profile_report(void)
{
    if (poke_encrypt_profile_count == 0) {
        return;
    }

    uint64_t total = 0;
    for (int i = 0; i < POKE_ENC_PROF_COUNT; i++) {
        total += poke_encrypt_profile_totals[i];
    }

    printf("poke_encrypt_profile loops: %" PRIu64 "\n", poke_encrypt_profile_count);
    printf("  total %28.2f %s\n",
           (double)total / (double)poke_encrypt_profile_count,
           BENCH_UNITS);
    for (int i = 0; i < POKE_ENC_PROF_COUNT; i++) {
        const double avg = (double)poke_encrypt_profile_totals[i] /
                           (double)poke_encrypt_profile_count;
        const double pct = (total == 0) ? 0.0 :
                           ((double)poke_encrypt_profile_totals[i] * 100.0 / (double)total);
        printf("  %-20s %14.2f %s %6.2f%%\n",
               poke_encrypt_profile_names[i],
               avg,
               BENCH_UNITS,
               pct);
    }
}

static void
poke_encrypt_profile_register_once(void)
{
    if (!poke_encrypt_profile_registered) {
        atexit(poke_encrypt_profile_report);
        poke_encrypt_profile_registered = 1;
    }
}

#define POKE_PROFILE_BEGIN() \
    poke_encrypt_profile_register_once(); \
    uint64_t poke_profile_last = (uint64_t)cpucycles()

#define POKE_PROFILE_MARK(stage) \
    do { \
        uint64_t poke_profile_now = (uint64_t)cpucycles(); \
        poke_encrypt_profile_totals[(stage)] += poke_profile_now - poke_profile_last; \
        poke_profile_last = poke_profile_now; \
    } while (0)

#define POKE_PROFILE_END() \
    do { \
        uint64_t poke_profile_now = (uint64_t)cpucycles(); \
        poke_encrypt_profile_totals[POKE_ENC_PROF_FINALIZE] += poke_profile_now - poke_profile_last; \
        poke_encrypt_profile_count++; \
    } while (0)
#else
#define POKE_PROFILE_BEGIN() do { } while (0)
#define POKE_PROFILE_MARK(stage) do { } while (0)
#define POKE_PROFILE_END() do { } while (0)
#endif

int ibz_random_matrix(ibz_mat_2x2_t mat22, const ibz_t *modulus, shake256ctx *state) {
    ibz_t gcd, det;
    ibz_init(&gcd);
    ibz_init(&det);
    while (1) {
        if (state != NULL) {
            ibz_rand_interval_with_state(&mat22[0][0], &ibz_const_zero, modulus, state);
            ibz_rand_interval_with_state(&mat22[0][1], &ibz_const_zero, modulus, state);
            ibz_rand_interval_with_state(&mat22[1][0], &ibz_const_zero, modulus, state);
            ibz_rand_interval_with_state(&mat22[1][1], &ibz_const_zero, modulus, state);
        } else {
            ibz_rand_interval(&mat22[0][0], &ibz_const_zero, modulus);
            ibz_rand_interval(&mat22[0][1], &ibz_const_zero, modulus);
            ibz_rand_interval(&mat22[1][0], &ibz_const_zero, modulus);
            ibz_rand_interval(&mat22[1][1], &ibz_const_zero, modulus);
        }
        ibz_mul(&det, &mat22[0][0], &mat22[1][1]);
        ibz_mul(&gcd, &mat22[0][1], &mat22[1][0]);
        ibz_sub(&det, &det, &gcd);
        ibz_gcd(&gcd, &det, modulus);
        if (ibz_is_one(&gcd)) {
            break;
        }
    }
    ibz_finalize(&gcd);
    ibz_finalize(&det);
    return 1;
}

int ibz_random_unit(ibz_t *q, const ibz_t *modulus, shake256ctx *state) {
    ibz_t gcd;
    ibz_init(&gcd);
    while (1) {
        if (state != NULL) {
            ibz_rand_interval_with_state(q, &ibz_const_zero, modulus, state);
        } else {
            ibz_rand_interval(q, &ibz_const_zero, modulus);
        }
        ibz_gcd(&gcd, q, modulus);
        if (ibz_is_one(&gcd)) {
            break;
        }
    }
    ibz_finalize(&gcd);
    return 1;
}

int eval_dimtwo_isog(theta_chain_t *phi, ibz_t *q, ec_basis_t *evalPQ, ec_basis_t *PQ, theta_couple_curve_t *E01, bool is_five) {
    theta_couple_point_t output_points, input_points;
    ec_point_t imP, imQ, imPQ, imR, imS, imRS;

    input_points.P1 = PQ->P;
    ec_set_zero(&input_points.P2);
    theta_chain_eval_special_case(&output_points, phi, &input_points, E01);
    copy_point(&imP, &output_points.P1);

    input_points.P1 = PQ->Q;
    ec_set_zero(&input_points.P2);
    theta_chain_eval_special_case(&output_points, phi, &input_points, E01);
    copy_point(&imQ, &output_points.P1);

    input_points.P1 = PQ->PmQ;
    ec_set_zero(&input_points.P2);
    theta_chain_eval_special_case(&output_points, phi, &input_points, E01);
    copy_point(&imPQ, &output_points.P1);

    ec_basis_t RS;
    if (is_five) ec_curve_to_basis_5(&RS, &E01->E2);
    else ec_curve_to_basis_35(&RS, &E01->E2);

    input_points.P2 = RS.P;
    ec_set_zero(&input_points.P1);
    theta_chain_eval_special_case(&output_points, phi, &input_points, E01);
    copy_point(&imR, &output_points.P1);

    input_points.P2 = RS.Q;
    ec_set_zero(&input_points.P1);
    theta_chain_eval_special_case(&output_points, phi, &input_points, E01);
    copy_point(&imS, &output_points.P1);

    input_points.P2 = RS.PmQ;
    ec_set_zero(&input_points.P1);
    theta_chain_eval_special_case(&output_points, phi, &input_points, E01);
    copy_point(&imRS, &output_points.P1);

    ec_basis_t imRS_basis;
    imRS_basis.P = imR;
    imRS_basis.Q = imS;
    imRS_basis.PmQ = imRS;
    digit_t x[NWORDS_FIELD] = {0}, y[NWORDS_FIELD] = {0};
    jac_point_t jacR, jacS;
    jac_point_t evalP, evalQ, evalPmQ, pointT;
    ibz_t t1,t2,t3,t4;
    ibz_init(&t1);
    ibz_init(&t2);
    ibz_init(&t3);
    ibz_init(&t4);

    lift_basis(&jacR, &jacS, &RS, &E01->E2);

    if (is_five) ec_dlog_5(x, y, &imRS_basis, &imP, &phi->codomain.E1);
    else ec_dlog_35(x, y, &imRS_basis, &imP, &phi->codomain.E1);
    ec_point_t test_point;

    ibz_copy_digits(&t1, x, NWORDS_ORDER);
    ibz_copy_digits(&t2, y, NWORDS_ORDER);

    DBLMUL_generic(&evalP, &jacR, x, &jacS, y, &E01->E2, NWORDS_ORDER);

    if (is_five) ec_dlog_5(x, y, &imRS_basis, &imQ, &phi->codomain.E1);
    else ec_dlog_35(x, y, &imRS_basis, &imQ, &phi->codomain.E1);
    
    ibz_copy_digits(&t3, x, NWORDS_ORDER);
    ibz_copy_digits(&t4, y, NWORDS_ORDER);

    DBLMUL_generic(&evalQ, &jacR, x, &jacS, y, &E01->E2, NWORDS_ORDER);

    // Test if (t1 - t3) * imR + (t2 - t4) * imS = imP - imQ
    // If not, evalQ = -evalQ
    ibz_sub(&t1, &t1, &t3);
    ibz_sub(&t2, &t2, &t4);
    
    if (is_five) {
        ibz_mod(&t1, &t1, &TORSION_PLUS_CPOWER);
        ibz_mod(&t2, &t2, &TORSION_PLUS_CPOWER);
    } else {
        ibz_mod(&t1, &t1, &TORSION_PLUS_3CPOWER);
        ibz_mod(&t2, &t2, &TORSION_PLUS_3CPOWER);
    }
    // ibz_mod(&t1, &t1, &TORSION_PLUS_23CPOWER);
    // ibz_mod(&t2, &t2, &TORSION_PLUS_23CPOWER);
    memset(x, 0, NWORDS_ORDER * RADIX / 8);
    memset(y, 0, NWORDS_ORDER * RADIX / 8);
    ibz_to_digits(x, &t1);
    ibz_to_digits(y, &t2);
    xDBLMUL(&test_point, &imRS_basis.P, x, &imRS_basis.Q, y, &imRS_basis.PmQ, &phi->codomain.E1);
    if (!ec_is_equal(&test_point, &imPQ)) {
        jac_neg(&evalQ, &evalQ);
    }


    jac_neg(&pointT, &evalQ);
    ADD(&evalPmQ, &evalP, &pointT, &E01->E2);
    
    jac_to_xz(&evalPQ->P, &evalP);
    jac_to_xz(&evalPQ->Q, &evalQ);
    jac_to_xz(&evalPQ->PmQ, &evalPmQ);

    ibz_finalize(&t1);
    ibz_finalize(&t2);
    ibz_finalize(&t3);
    ibz_finalize(&t4);
    return 1;
}

int keygen(poke_sk_t *sk, poke_pk_t *pk) {
    ibz_t q, alpha, beta, gamma, delta, rhs, deg;
    ibz_t A, q_bound;
    ec_point_t pointT;
    
    ibz_init(&q); ibz_init(&alpha); ibz_init(&beta);
    ibz_init(&gamma); ibz_init(&delta); ibz_init(&rhs); ibz_init(&deg);
    ibz_init(&A); ibz_init(&q_bound);
    
    ibz_div_2exp(&A, &TORSION_PLUS_2POWER, 2);
    ibz_div_2exp(&q_bound, &TORSION_PLUS_2POWER, 4);
    // Set q to a random value in the range [0, TORSION_PLUS_2POWER)
    for(int i = 0; i < 1000; i++) {
        ibz_rand_interval(&q, &ibz_const_zero, &q_bound);
        ibz_sub(&deg, &A, &q);
        if (ibz_divides(&q, &ibz_const_two) == 0 && ibz_divides(&q, &ibz_const_three) == 0 && ibz_divides(&q, &ibz_const_five) == 0
            && ibz_divides(&deg, &ibz_const_three) == 0 && ibz_divides(&deg, &ibz_const_five) == 0) {
            break;
        }
    }
    ibz_mul(&rhs, &deg, &q);
    ibz_mul(&rhs, &rhs, &TORSION_PLUS_3POWER);//rhs=q(2^a - q)*3^b
    ibz_random_unit(&alpha, &A, NULL);
    ibz_random_unit(&beta, &A, NULL);
    ibz_random_unit(&gamma, &TORSION_PLUS_3POWER, NULL);
    ibz_random_unit(&delta, &TORSION_PLUS_CPOWER, NULL);

    memset(&sk->deg, 0, NWORDS_ORDER * RADIX / 8);
    memset(&sk->alpha, 0, NWORDS_ORDER * RADIX / 8);
    memset(&sk->beta, 0, NWORDS_ORDER * RADIX / 8);
    memset(&sk->delta, 0, NWORDS_ORDER * RADIX / 8);

    ibz_to_digits(sk->deg, &q);
    ibz_to_digits(sk->alpha, &alpha);
    ibz_to_digits(sk->beta, &beta);
    ibz_to_digits(sk->delta, &delta);

    ec_curve_t curve = CURVE_E0;

    quat_alg_elem_t tau;
    quat_alg_elem_init(&tau);
    if(represent_integer(&tau, &rhs, &QUATALG_PINFTY) == 0) {
        printf("Failed to represent integer in non-diagonal form\n");
        return 1;
    }

    ec_basis_t E0_two, E0_three, E0_five;
    copy_point(&E0_two.P, &BASIS_EVEN.P);
    copy_point(&E0_two.Q, &BASIS_EVEN.Q);
    copy_point(&E0_two.PmQ, &BASIS_EVEN.PmQ);
    copy_point(&E0_three.P, &BASIS_THREE.P);
    copy_point(&E0_three.Q, &BASIS_THREE.Q);
    copy_point(&E0_three.PmQ, &BASIS_THREE.PmQ);
    
    //ROSO在自同态下的像
    endomorphism_application_three_basis(&E0_three, &curve, &tau, TORSION_PLUS_ODD_POWERS[0]);
    endomorphism_application_even_basis(&E0_two, &curve, &tau, TORSION_PLUS_EVEN_POWER);
    quat_alg_elem_finalize(&tau);

    ec_point_t kernel_point;
    ec_isog_odd_t isog;
    isog.curve = curve;

    ibz_t three_m1_order, remainder;
    ibz_init(&three_m1_order);
    ibz_init(&remainder);
    //3^(b-1)θ(P) 找θ(P)和theta(Q)中有一个为3^b阶点
    ibz_div(&three_m1_order, &remainder, &TORSION_PLUS_3POWER, &ibz_const_three);
    ec_point_t test_point;
    ec_mul_ibz(&test_point, &curve, &three_m1_order, &E0_three.P);
    // [3^(b-1)]θ（P）==0
    if (ec_is_zero(&test_point)) {
        ec_mul_ibz(&test_point, &curve, &three_m1_order, &E0_three.Q);
        if (ec_is_zero(&test_point)) {
            printf("invalid 3^b-torsion points\n");
            return 1;
        }
        //ker_plus = θ(Q)
        copy_point(&isog.ker_plus, &E0_three.Q);
    } else {
        ec_mul_ibz(&test_point, &curve, &three_m1_order, &E0_three.P);
        if (ec_is_zero(&test_point)) {
            printf("invalid 3^b-torsion points\n");
            return 1;
        }
        copy_point(&isog.ker_plus, &E0_three.P);
    }

    ec_set_zero(&isog.ker_minus);
   
    ec_mul_ibz(&test_point, &curve, &three_m1_order, &isog.ker_plus);
    if (ec_is_zero(&test_point)){
        printf("the order of the kernel point is not 3^m\n");
        return 1;
    }
    
    ec_mul_ibz(&test_point,&curve,&TORSION_PLUS_3POWER,&isog.ker_plus);
    if (!ec_is_zero(&test_point)){
        printf("the order of the kernel point is not 3^m\n");
        return 1;
    } else {
        printf("the order of the kernel point is 3^m\n");
    }

    
    isog.degree[0] = TORSION_PLUS_ODD_POWERS[0];
    for(int i = 1; i < P_LEN + M_LEN; i++) {
        isog.degree[i] = 0;
    }
    ec_curve_t E1;
    // 利用2扭点恢复陪域曲线
    ec_eval_three(&E1, &isog, (ec_point_t *)&E0_two, 3);

    // Evaluating the theta-based 2-dim isogeny
    theta_couple_curve_t E01;
    theta_couple_point_t T1, T2, T1m2;
    theta_chain_t hd_isog;

    E01.E1 = curve; E01.E2 = E1;

    copy_point(&T1.P1, &BASIS_EVEN.P);
    copy_point(&T2.P1, &BASIS_EVEN.Q);
    copy_point(&T1m2.P1, &BASIS_EVEN.PmQ);
    ec_mul_ibz(&T1.P1, &curve, &q, &T1.P1);
    ec_mul_ibz(&T2.P1, &curve, &q, &T2.P1);
    ec_mul_ibz(&T1m2.P1, &curve, &q, &T1m2.P1);

    ibz_t inverse;
    ibz_init(&inverse);
    ibz_invmod(&inverse, &TORSION_PLUS_3POWER, &TORSION_PLUS_2POWER);

    ec_mul_ibz(&E0_two.P, &E1, &inverse, &E0_two.P);
    ec_mul_ibz(&E0_two.Q, &E1, &inverse, &E0_two.Q);
    ec_mul_ibz(&E0_two.PmQ, &E1, &inverse, &E0_two.PmQ);

    T1.P2 = E0_two.P;
    T2.P2 = E0_two.Q;
    T1m2.P2 = E0_two.PmQ;

    theta_chain_comput_strategy(&hd_isog, TORSION_PLUS_EVEN_POWER - 2, &E01, &T1, &T2, &T1m2, strategies[2], 1);

    // Point evaluation via 2-dim isogeny
    jac_point_t P, Q, R, S, X, Y, T;
    ec_basis_t tmp_basis;
    copy_point(&tmp_basis.P, &E0_two.P);
    copy_point(&tmp_basis.Q, &E0_two.Q);
    copy_point(&tmp_basis.PmQ, &E0_two.PmQ);

    copy_point(&E0_three.P, &BASIS_THREE.P);
    copy_point(&E0_three.Q, &BASIS_THREE.Q);
    copy_point(&E0_three.PmQ, &BASIS_THREE.PmQ);
    copy_point(&E0_five.P, &BASIS_C.P);
    copy_point(&E0_five.Q, &BASIS_C.Q);
    copy_point(&E0_five.PmQ, &BASIS_C.PmQ);

    // lift_basis(&P, &Q, &E0_two, &curve);
    lift_basis(&R, &S, &E0_three, &curve);
    lift_basis(&X, &Y, &E0_five, &curve);

    // P23x = R + X and Q23x = S + Y
    jac_point_t P23x, Q23x, PmQ23x;
    ADD(&P23x, &R, &X, &curve);
    ADD(&Q23x, &S, &Y, &curve);
    jac_neg(&T, &Q23x);
    ADD(&PmQ23x, &P23x, &T, &curve);

    ec_basis_t eval_points, imPQ23x;
    jac_to_xz(&eval_points.P, &P23x);
    jac_to_xz(&eval_points.Q, &Q23x);
    jac_to_xz(&eval_points.PmQ, &PmQ23x);
    
    eval_dimtwo_isog(&hd_isog, &deg, &imPQ23x, &eval_points, &E01, false);

    ibz_t cofactor;
    // Compute X_A, Y_B
    ibz_init(&cofactor);
    ibz_invmod(&cofactor, &TORSION_PLUS_23POWER, &TORSION_PLUS_CPOWER);
    ibz_mul(&cofactor, &cofactor, &TORSION_PLUS_23POWER);
    ec_mul_ibz(&pk->PQxy.P, &E01.E2, &cofactor, &imPQ23x.P);
    ec_mul_ibz(&pk->PQxy.P, &E01.E2, &delta, &pk->PQxy.P);
    ec_mul_ibz(&pk->PQxy.Q, &E01.E2, &cofactor, &imPQ23x.Q);
    ec_mul_ibz(&pk->PQxy.Q, &E01.E2, &delta, &pk->PQxy.Q);
    ec_mul_ibz(&pk->PQxy.PmQ, &E01.E2, &cofactor, &imPQ23x.PmQ);
    ec_mul_ibz(&pk->PQxy.PmQ, &E01.E2, &delta, &pk->PQxy.PmQ);

    // Compute P2, Q2
    ec_mul(&pk->PQ2.P, &E01.E2, sk->alpha, &tmp_basis.P);
    ec_mul(&pk->PQ2.Q, &E01.E2, sk->beta, &tmp_basis.Q);
    xADD(&pointT, &tmp_basis.P, &tmp_basis.Q, &tmp_basis.PmQ);
    xDBLMUL(&pk->PQ2.PmQ, &tmp_basis.P, sk->alpha, &tmp_basis.Q, sk->beta, &pointT, &E01.E2);  

    // Compute P3, Q3
    ibz_invmod(&cofactor, &TORSION_PLUS_2CPOWER, &TORSION_PLUS_3POWER);
    ibz_mul(&cofactor, &cofactor, &TORSION_PLUS_2CPOWER);
    ec_mul_ibz(&pk->PQ3.P, &E01.E2, &cofactor, &imPQ23x.P);
    ec_mul_ibz(&pk->PQ3.P, &E01.E2, &gamma, &pk->PQ3.P);
    ec_mul_ibz(&pk->PQ3.Q, &E01.E2, &cofactor, &imPQ23x.Q);
    ec_mul_ibz(&pk->PQ3.Q, &E01.E2, &gamma, &pk->PQ3.Q);
    ec_mul_ibz(&pk->PQ3.PmQ, &E01.E2, &cofactor, &imPQ23x.PmQ);
    ec_mul_ibz(&pk->PQ3.PmQ, &E01.E2, &gamma, &pk->PQ3.PmQ);

    // 这里的归一化在keygen()中并没有相关运算
    pk->EA = E01.E2;
    fp2_t C_inv;
    fp2_copy(&C_inv, &pk->EA.C);
    fp2_inv(&C_inv);
    fp2_mul(&pk->EA.A, &pk->EA.A, &C_inv);
    fp2_set_one(&pk->EA.C);
    
    AC_to_A24(&pk->EA.A24, &pk->EA);
    ec_normalize_point(&pk->EA.A24);
    pk->EA.is_A24_computed_and_normalized = true;

    ibz_finalize(&three_m1_order);
    ibz_finalize(&cofactor);
    ibz_finalize(&remainder);
    ibz_finalize(&inverse);
    ibz_finalize(&q);
    ibz_finalize(&alpha);
    ibz_finalize(&beta);
    ibz_finalize(&delta);
    ibz_finalize(&gamma);
    ibz_finalize(&rhs);
    ibz_finalize(&deg);
    ibz_finalize(&A);
    ibz_finalize(&q_bound);
    return 1; 
}

int encrypt(poke_ct_t *ct, const poke_pk_t *pk, const unsigned char *m, const size_t m_len, const unsigned char *seed, const size_t seed_len) {
    ibz_mat_2x2_t mask_xy;
    ibz_t beta, omega, omega_inv, TT, A;
    shake256ctx state;

    digit_t beta_scalar[NWORDS_ORDER] = {0}, omega_scalar[NWORDS_ORDER] = {0}, omega_inv_scalar[NWORDS_ORDER] = {0}, one_scalar[NWORDS_ORDER] = {1};
    digit_t mask_xy_scalar[6][NWORDS_ORDER] = {0};

    POKE_PROFILE_BEGIN();

    ibz_init(&beta);
    ibz_init(&omega);
    ibz_init(&omega_inv);
    ibz_init(&TT);
    ibz_init(&A);
    ibz_mat_2x2_init(&mask_xy);

    ibz_div_2exp(&A, &TORSION_PLUS_2POWER, 2);
    if (seed != NULL) {
        shake256_absorb(&state, seed, seed_len);
        ibz_random_unit(&beta, &TORSION_PLUS_3POWER, &state);
        ibz_random_unit(&omega, &A, &state);
        ibz_random_matrix(mask_xy, &TORSION_PLUS_CPOWER, &state);
        shake256_ctx_release(&state);
    }
    else {
        ibz_random_unit(&beta, &TORSION_PLUS_3POWER, NULL);
        ibz_random_unit(&omega, &A, NULL);
        ibz_random_matrix(mask_xy, &TORSION_PLUS_CPOWER, NULL);
    }
    ibz_invmod(&omega_inv, &omega, &A);
    ibz_to_digits(omega_scalar, &omega);
    ibz_to_digits(omega_inv_scalar, &omega_inv);
    ibz_to_digits(beta_scalar, &beta);
   
    for(int i = 0; i < 4; i++) {
        ibz_to_digits(mask_xy_scalar[i], &mask_xy[i / 2][i % 2]);
    }
    ibz_sub(&TT, &mask_xy[0][0], &mask_xy[1][0]);
    ibz_mod(&TT, &TT, &TORSION_PLUS_CPOWER);
    ibz_to_digits(mask_xy_scalar[4], &TT);
    ibz_sub(&TT, &mask_xy[0][1], &mask_xy[1][1]);
    ibz_mod(&TT, &TT, &TORSION_PLUS_CPOWER);
    ibz_to_digits(mask_xy_scalar[5], &TT);
    POKE_PROFILE_MARK(POKE_ENC_PROF_PRE_VECTOR_SETUP);
//--------------------------------------------------------------------------------------------------------------------------
// init paramas for parallel computation
    ec_basis_52t E0_two, E0_xy, E0_three, EA_two, EA_xy, EA_three;
    ec_curve_t E0_64;
    
    ec_curve_52t E0, EA;
    ec_curve_init(&E0_64);
    E0_64 = CURVE_E0;
    AC_to_A24(&E0_64.A24, &E0_64);
    mp_64to52(&E0.A.re, &E0_64.A.re); mp_64to52(&E0.A.im, &E0_64.A.im);
    mp_64to52(&E0.C.re, &E0_64.C.re); mp_64to52(&E0.C.im, &E0_64.C.im);
    ec64to52(&E0.A24, &E0_64.A24);
    E0.is_A24_computed_and_normalized = true;
    mp_64to52(&EA.A.re,&pk->EA.A.re); mp_64to52(&EA.A.im,&pk->EA.A.im);
    mp_64to52(&EA.C.re,&pk->EA.C.re); mp_64to52(&EA.C.im,&pk->EA.C.im);
    ec64to52(&EA.A24, &pk->EA.A24);
    EA.is_A24_computed_and_normalized = pk->EA.is_A24_computed_and_normalized;

    ec64to52(&E0_two.P, &BASIS_EVEN.P);
    ec64to52(&E0_two.Q, &BASIS_EVEN.Q);
    ec64to52(&E0_two.PmQ, &BASIS_EVEN.PmQ);
    ec64to52(&E0_xy.P, &BASIS_C.P);
    ec64to52(&E0_xy.Q, &BASIS_C.Q);
    ec64to52(&E0_xy.PmQ, &BASIS_C.PmQ);
    ec64to52(&EA_two.P, &pk->PQ2.P);
    ec64to52(&EA_two.Q, &pk->PQ2.Q);
    ec64to52(&EA_two.PmQ, &pk->PQ2.PmQ);
    ec64to52(&EA_xy.P, &pk->PQxy.P);
    ec64to52(&EA_xy.Q, &pk->PQxy.Q);
    ec64to52(&EA_xy.PmQ, &pk->PQxy.PmQ);

    ec64to52(&E0_three.P, &BASIS_THREE.P);
    ec64to52(&E0_three.Q, &BASIS_THREE.Q);
    ec64to52(&E0_three.PmQ, &BASIS_THREE.PmQ);
    ec64to52(&EA_three.P, &pk->PQ3.P);
    ec64to52(&EA_three.Q, &pk->PQ3.Q);
    ec64to52(&EA_three.PmQ, &pk->PQ3.PmQ);
    POKE_PROFILE_MARK(POKE_ENC_PROF_VEC_CONVERT_INPUTS);
    
    
//--------------------------------------------------------------------------------------------------------------------------
// parallel computation of encryption key
    ec_point_52t K1,K2;
    // compute K1=P0+beta*Q0 and K2=PA+beta*QA beta的bit位按3^164的二进制位来取
    ladder3pt_2x4x1x1w(&K1,&K2,&E0_three.P,&E0_three.Q,&E0_three.PmQ,&EA_three.P,&EA_three.Q,&EA_three.PmQ,&E0.A,&EA.A,beta_scalar,260);
    POKE_PROFILE_MARK(POKE_ENC_PROF_LADDER3PT);
    
    // Compute the isogeny E0 -> EB
    ec_point_52t pts[6];
    pts[0] = E0_two.P;pts[1] = E0_two.Q;pts[2] = E0_two.PmQ;
    pts[3] = E0_xy.P;pts[4] = E0_xy.Q;pts[5] = E0_xy.PmQ;
    ec_point_52t pts1[6];
    pts1[0] = EA_two.P;pts1[1] = EA_two.Q;pts1[2] = EA_two.PmQ;
    pts1[3] = EA_xy.P;pts1[4] = EA_xy.Q;pts1[5] = EA_xy.PmQ;
    ec_point_52t EB_A24,EAB_A24;
    EB_A24=E0.A24;EAB_A24=EA.A24;
    vec_3isog(&K1,&EB_A24, pts, 164);
    POKE_PROFILE_MARK(POKE_ENC_PROF_VEC3ISOG_EB);
    vec_3isog(&K2,&EAB_A24, pts1, 164);
    POKE_PROFILE_MARK(POKE_ENC_PROF_VEC3ISOG_EAB);
    // the following points actually on EB and EAB
    E0_two.P=pts[0];E0_two.Q=pts[1];E0_two.PmQ=pts[2];
    E0_xy.P=pts[3];E0_xy.Q=pts[4];E0_xy.PmQ=pts[5];
    EA_two.P=pts1[0];EA_two.Q=pts1[1];EA_two.PmQ=pts1[2];
    EA_xy.P=pts1[3];EA_xy.Q=pts1[4];EA_xy.PmQ=pts1[5];

    // MASK USING:XMUL PB=omega*Φ(P) QB=omega_inv*Φ(Q) PAB=omega*φ(PAB) QAB=omega_inv*φ(QAB)
    // sth wrong here A24 is not normalized _A24 is not normalized
#if POKE_PRE_XMUL_C24_TRACE
    printf("[poke pre-xMUL] vec_3isog curve params\n");

    printf("EB_A24.Z.re = [");
    for (int i = 0; i < FP52_LIMBS; i++) {
        printf("0x%013llx", (unsigned long long)EB_A24.Z.re[i]);
        if (i + 1 != FP52_LIMBS) printf(", ");
    }
    printf("]\n");

    printf("EB_A24.Z.im = [");
    for (int i = 0; i < FP52_LIMBS; i++) {
        printf("0x%013llx", (unsigned long long)EB_A24.Z.im[i]);
        if (i + 1 != FP52_LIMBS) printf(", ");
    }
    printf("]\n");

    printf("EAB_A24.Z.re = [");
    for (int i = 0; i < FP52_LIMBS; i++) {
        printf("0x%013llx", (unsigned long long)EAB_A24.Z.re[i]);
        if (i + 1 != FP52_LIMBS) printf(", ");
    }
    printf("]\n");

    printf("EAB_A24.Z.im = [");
    for (int i = 0; i < FP52_LIMBS; i++) {
        printf("0x%013llx", (unsigned long long)EAB_A24.Z.im[i]);
        if (i + 1 != FP52_LIMBS) printf(", ");
    }
    printf("]\n");
#endif

    xMUL_4x1x1x2w(&pts[0],&pts[1],&pts1[0],&pts1[1],omega_scalar,omega_inv_scalar,129,&EB_A24.X,&EAB_A24.X,&EB_A24.Z,&EAB_A24.Z);
    POKE_PROFILE_MARK(POKE_ENC_PROF_XMUL4_MASK);
    // 取相反的差分点
    ec_point_52t PaQ1,PaQ2;
    vxadd_2x4x1x1w(&PaQ1,&PaQ2,&E0_two.P,&E0_two.Q,&E0_two.PmQ,&EA_two.P,&EA_two.Q,&EA_two.PmQ);
    POKE_PROFILE_MARK(POKE_ENC_PROF_VXADD);
    // 5-torsion mask.
    ec_point_52t R[8],X[8],Y[8],XmY[8];
    X[0]=E0_two.P;Y[0]=E0_two.Q;XmY[0]=PaQ1;
    X[1]=pts[3];Y[1]=pts[4];XmY[1]=pts[5];
    X[2]=pts[3];Y[2]=pts[4];XmY[2]=pts[5];
    X[3]=pts[3];Y[3]=pts[4];XmY[3]=pts[5];
    X[4]=EA_two.P;Y[4]=EA_two.Q;XmY[4]=PaQ2;
    X[5]=pts1[3];Y[5]=pts1[4];XmY[5]=pts1[5];
    X[6]=pts1[3];Y[6]=pts1[4];XmY[6]=pts1[5];
    X[7]=pts1[3];Y[7]=pts1[4];XmY[7]=pts1[5];
    // k[0]=Omega_scalar l[0]=Omega_inv_scalar k[1]=mask_xy_scalar[0] l[1]=mask_xy_scalar[1] k[2]=mask_xy_scalar[2] l[2]=mask_xy_scalar[3] k[3]=mask_xy_scalar[4] l[3]=mask_xy_scalar[5] 
    // k[4]=omega_scalar l[4]=omega_inv_scalar k[5]=mask_xy_scalar[0] l[5]=mask_xy_scalar[1] k[6]=mask_xy_scalar[2] l[6]=mask_xy_scalar[3] k[7]=mask_xy_scalar[4] l[7]=mask_xy_scalar[5]
    digit_t k[8][7],l[8][7];
    memcpy(k[0], omega_scalar, sizeof(k[0]));
    memcpy(l[0], omega_inv_scalar, sizeof(l[0]));
    memcpy(k[4], omega_scalar, sizeof(k[4]));
    memcpy(l[4], omega_inv_scalar, sizeof(l[4]));
    for (int i = 0; i < 3; i++) {
        memcpy(k[1 + i], mask_xy_scalar[2 * i], sizeof(k[1 + i]));
        memcpy(l[1 + i], mask_xy_scalar[2 * i + 1], sizeof(l[1 + i]));
        memcpy(k[5 + i], mask_xy_scalar[2 * i], sizeof(k[5 + i]));
        memcpy(l[5 + i], mask_xy_scalar[2 * i + 1], sizeof(l[5 + i]));
    }
    vec_biscalar_8x1w(R,X,Y,XmY,(const uint64_t*)k,(const uint64_t*)l,&EB_A24.X,&EB_A24.Z,&EAB_A24.X,&EAB_A24.Z);
    POKE_PROFILE_MARK(POKE_ENC_PROF_VEC_BISCALAR);
//--------------------------------------------------------------------------------------------------------------------------
// 将点转回RADIX-64 
    ec_basis_t EAB_xy;
    ec52to64(&ct->PQ2_B.P,&pts[0]); ec52to64(&ct->PQ2_B.Q,&pts[1]); 
    ec52to64(&ct->PQ2_AB.P,&pts1[0]); ec52to64(&ct->PQ2_AB.Q,&pts1[1]); 
    ec52to64(&ct->PQ2_B.PmQ,&R[0]);
    ec52to64(&ct->PQxy_B.P,&R[1]);
    ec52to64(&ct->PQxy_B.Q,&R[2]); 
    ec52to64(&ct->PQxy_B.PmQ,&R[3]); 
    ec52to64(&ct->PQ2_AB.PmQ,&R[4]);
    ec52to64(&EAB_xy.P,&R[5]);
    ec52to64(&EAB_xy.Q,&R[6]);
    ec52to64(&EAB_xy.PmQ,&R[7]);
    
    ec52to64(&ct->EB.A24,&EB_A24);
    A24_to_AC(&ct->EB,&ct->EB.A24);
    ct->EB.is_A24_computed_and_normalized = false;
    ec52to64(&ct->EAB.A24,&EAB_A24);
    A24_to_AC(&ct->EAB,&ct->EAB.A24);
    ct->EAB.is_A24_computed_and_normalized = false;
    POKE_PROFILE_MARK(POKE_ENC_PROF_TO_SCALAR_CT);
    // TODO : ct <- SHA256(EAB_xy.P || EAB_xy.Q) xor m
    unsigned char hash_input[4 * NWORDS_FIELD * RADIX / 8] = {0};
    unsigned char hash_output[32] = {0};

    ec_normalize_point(&EAB_xy.P);
    ec_normalize_point(&EAB_xy.Q);

    memcpy(hash_input, &EAB_xy.P.x.re[0], NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + NWORDS_FIELD * RADIX / 8, &EAB_xy.P.x.im[0], NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + 2 * NWORDS_FIELD * RADIX / 8, &EAB_xy.Q.x.re[0], NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + 3 * NWORDS_FIELD * RADIX / 8, &EAB_xy.Q.x.im[0], NWORDS_FIELD * RADIX / 8);
    

    SHAKE256(hash_output, sizeof(hash_output), hash_input, sizeof(hash_input));

    // ct->ct = m xor hash_output
    memset(ct->ct, 0, sizeof(ct->ct));
    for (size_t i = 0; i < 32; i++) {
        if (i >= m_len) {
            ct->ct[i] = hash_output[i];
        } else {
            ct->ct[i] = m[i] ^ hash_output[i];
        }
    }
    POKE_PROFILE_MARK(POKE_ENC_PROF_HASH_XOR);

    ibz_mat_2x2_finalize(&mask_xy);
    ibz_finalize(&TT);
    ibz_finalize(&A);
    ibz_finalize(&beta);
    ibz_finalize(&omega);
    ibz_finalize(&omega_inv);
    POKE_PROFILE_END();
    return 1;
}

int decrypt(unsigned char *m, size_t *m_len, const poke_ct_t *ct, const poke_sk_t *sk) {
    unsigned char hash_input[4 * NWORDS_FIELD * RADIX / 8] = {0};
    unsigned char hash_output[32] = {0};
    digit_t T1_scalar[NWORDS_ORDER] = {0}, T2_scalar[NWORDS_ORDER] = {0};
    theta_chain_t hd_isog;
    theta_couple_curve_t EBAB;
    theta_couple_point_t T1, T2, T1m2;
    ec_basis_t eval_points;
    ibz_t alpha_inv, beta_inv, deg, A;
    ec_point_t pointT;

    ibz_init(&alpha_inv);
    ibz_init(&beta_inv);
    ibz_init(&deg);
    ibz_init(&A);

    ibz_copy_digits(&deg, sk->deg, NWORDS_ORDER);
    ibz_div_2exp(&A, &TORSION_PLUS_2POWER, 2);
    ibz_copy_digits(&alpha_inv, sk->alpha, NWORDS_ORDER);
    ibz_copy_digits(&beta_inv, sk->beta, NWORDS_ORDER);
    ibz_invmod(&alpha_inv, &alpha_inv, &TORSION_PLUS_2POWER);
    ibz_invmod(&beta_inv, &beta_inv, &TORSION_PLUS_2POWER);

    EBAB.E1 = ct->EB;
    EBAB.E2 = ct->EAB;

    ec_mul_ibz(&T1.P1, &EBAB.E1, &deg, &ct->PQ2_B.P);
    ec_mul_ibz(&T2.P1, &EBAB.E1, &deg, &ct->PQ2_B.Q);
    ec_mul_ibz(&T1m2.P1, &EBAB.E1, &deg, &ct->PQ2_B.PmQ);
    ibz_to_digits(T1_scalar, &alpha_inv);
    ibz_to_digits(T2_scalar, &beta_inv);
    xMUL(&T1.P2, &ct->PQ2_AB.P, T1_scalar, &EBAB.E2);
    xMUL(&T2.P2, &ct->PQ2_AB.Q, T2_scalar, &EBAB.E2);
    xADD(&pointT, &ct->PQ2_AB.P, &ct->PQ2_AB.Q, &ct->PQ2_AB.PmQ);
    xDBLMUL(&T1m2.P2, &ct->PQ2_AB.P, T1_scalar, &ct->PQ2_AB.Q, T2_scalar, &pointT, &EBAB.E2);

    theta_chain_comput_strategy(&hd_isog, TORSION_PLUS_EVEN_POWER - 2, &EBAB, &T1, &T2, &T1m2, strategies[2], 1);

    eval_points.P = ct->PQxy_B.P;
    eval_points.Q = ct->PQxy_B.Q;
    eval_points.PmQ = ct->PQxy_B.PmQ;
    ibz_sub(&deg, &A, &deg);
    if (!eval_dimtwo_isog(&hd_isog, &deg, &eval_points, &eval_points, &EBAB, true)) {
        printf("Failed to evaluate the 2-dim isogeny\n");
        return 0;
    }

    xMUL(&eval_points.P, &eval_points.P, sk->delta, &EBAB.E2);
    xMUL(&eval_points.Q, &eval_points.Q, sk->delta, &EBAB.E2);
    xMUL(&eval_points.PmQ, &eval_points.PmQ, sk->delta, &EBAB.E2);

    ec_normalize_point(&eval_points.P);
    ec_normalize_point(&eval_points.Q);

    memcpy(hash_input, &eval_points.P.x.re[0], NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + NWORDS_FIELD * RADIX / 8, &eval_points.P.x.im[0], NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + 2 * NWORDS_FIELD * RADIX / 8, &eval_points.Q.x.re[0], NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + 3 * NWORDS_FIELD * RADIX / 8, &eval_points.Q.x.im[0], NWORDS_FIELD * RADIX / 8);

    SHAKE256(hash_output, sizeof(hash_output), hash_input, sizeof(hash_input));

    // m = ct->ct xor hash_output
    memset(m, 0, sizeof(hash_output));
    for (size_t i = 0; i < sizeof(hash_output); i++) {
        m[i] = ct->ct[i] ^ hash_output[i];
    }
    *m_len = sizeof(hash_output);

    ibz_finalize(&alpha_inv);
    ibz_finalize(&beta_inv);
    ibz_finalize(&deg);
    ibz_finalize(&A);
    return 1;
}

////
//// Key Encapsulation Mechanism using Fujisaki-Okamoto transform
////

const unsigned char G_hash_str[9] = "encrypt_";
const size_t G_hash_str_len = 8;

int ct_encode(unsigned char *encoded_ct, poke_ct_t *ct) {
    ec_basis_t added_basis;
    jac_point_t P2, Q2, Px, Qx;
    jac_point_t R, S, RmS;
    // total_len += NWORDS_FIELD * 2; // EB
    // total_len += NWORDS_ORDER * 6; // PQ2_B + PQxy_B -> 4/3 * lambda
    // total_len += NWORDS_FIELD * 2; // EAB
    // total_len += NWORDS_ORDER * 6; // PQ2_AB -> lambda
    lift_basis(&P2, &Q2, &ct->PQ2_B, &ct->EB);
    lift_basis(&Px, &Qx, &ct->PQxy_B, &ct->EB);
    ADD(&R, &P2, &Px, &ct->EB);
    ADD(&S, &Q2, &Qx, &ct->EB);
    jac_neg(&RmS, &S);
    ADD(&RmS, &R, &RmS, &ct->EB);
    jac_to_xz(&added_basis.P, &R);
    jac_to_xz(&added_basis.Q, &S);
    jac_to_xz(&added_basis.PmQ, &RmS);

    fp2_encode(encoded_ct, &ct->EB.A);
    fp2_encode(encoded_ct + NWORDS_FIELD * RADIX * 2 / 8, &added_basis.P.x);
    fp2_encode(encoded_ct + NWORDS_FIELD * RADIX * 4 / 8, &added_basis.Q.x);
    fp2_encode(encoded_ct + NWORDS_FIELD * RADIX * 6 / 8, &added_basis.PmQ.x);
    fp2_encode(encoded_ct + NWORDS_FIELD * RADIX * 8 / 8, &ct->EAB.A);
    fp2_encode(encoded_ct + NWORDS_FIELD * RADIX * 10 / 8, &ct->PQ2_AB.P.x);
    fp2_encode(encoded_ct + NWORDS_FIELD * RADIX * 12 / 8, &ct->PQ2_AB.Q.x);
    fp2_encode(encoded_ct + NWORDS_FIELD * RADIX * 14 / 8, &ct->PQ2_AB.PmQ.x);

    return 1;
}

int ct_decode(poke_ct_t *ct, const unsigned char *encoded_ct) {
    ec_basis_t added_basis;
    ibz_t five_inv, two_inv;
    ibz_init(&five_inv); ibz_init(&two_inv);

    fp2_decode(&ct->EB.A, encoded_ct);
    fp2_decode(&added_basis.P.x, encoded_ct + NWORDS_FIELD * RADIX * 2 / 8);
    fp2_decode(&added_basis.Q.x, encoded_ct + NWORDS_FIELD * RADIX * 4 / 8);
    fp2_decode(&added_basis.PmQ.x, encoded_ct + NWORDS_FIELD * RADIX * 6 / 8);
    fp2_set_one(&added_basis.P.z);
    fp2_set_one(&added_basis.Q.z);
    fp2_set_one(&added_basis.PmQ.z);
    fp2_decode(&ct->EAB.A, encoded_ct + NWORDS_FIELD * RADIX * 8 / 8);
    fp2_decode(&ct->PQ2_AB.P.x, encoded_ct + NWORDS_FIELD * RADIX * 10 / 8);
    fp2_decode(&ct->PQ2_AB.Q.x, encoded_ct + NWORDS_FIELD * RADIX * 12 / 8);
    fp2_decode(&ct->PQ2_AB.PmQ.x, encoded_ct + NWORDS_FIELD * RADIX * 14 / 8);
    fp2_set_one(&ct->PQ2_AB.P.z);
    fp2_set_one(&ct->PQ2_AB.Q.z);
    fp2_set_one(&ct->PQ2_AB.PmQ.z);

    ibz_invmod(&five_inv, &TORSION_PLUS_CPOWER, &TORSION_PLUS_2POWER);
    ibz_invmod(&two_inv, &TORSION_PLUS_2POWER, &TORSION_PLUS_CPOWER);

    ec_mul_ibz(&ct->PQ2_B.P, &ct->EB, &TORSION_PLUS_CPOWER, &added_basis.P);
    ec_mul_ibz(&ct->PQ2_B.Q, &ct->EB, &TORSION_PLUS_CPOWER, &added_basis.Q);
    ec_mul_ibz(&ct->PQ2_B.PmQ, &ct->EB, &TORSION_PLUS_CPOWER, &added_basis.PmQ);
    ec_mul_ibz(&ct->PQ2_B.P, &ct->EB, &five_inv, &added_basis.P);
    ec_mul_ibz(&ct->PQ2_B.Q, &ct->EB, &five_inv, &added_basis.Q);
    ec_mul_ibz(&ct->PQ2_B.PmQ, &ct->EB, &five_inv, &added_basis.PmQ);

    ec_mul_ibz(&ct->PQxy_B.P, &ct->EB, &TORSION_PLUS_2POWER, &added_basis.P);
    ec_mul_ibz(&ct->PQxy_B.Q, &ct->EB, &TORSION_PLUS_2POWER, &added_basis.Q);
    ec_mul_ibz(&ct->PQxy_B.PmQ, &ct->EB, &TORSION_PLUS_2POWER, &added_basis.PmQ);
    ec_mul_ibz(&ct->PQxy_B.P, &ct->EB, &two_inv, &added_basis.P);
    ec_mul_ibz(&ct->PQxy_B.Q, &ct->EB, &two_inv, &added_basis.Q);
    ec_mul_ibz(&ct->PQxy_B.PmQ, &ct->EB, &two_inv, &added_basis.PmQ);

    ibz_finalize(&five_inv);
    ibz_finalize(&two_inv);

    return 1;
}

int encaps(unsigned char *key, poke_ct_t *ct, const poke_pk_t *pk) {
    unsigned char m[32];
    unsigned char tt[32 + G_hash_str_len];
    unsigned char gm[32];
    unsigned char encoded_ct[32 + NWORDS_FIELD * 16 * RADIX / 8];

    randombytes(m, 32);
    memcpy(tt, G_hash_str, G_hash_str_len);
    memcpy(tt, m, 32);
    SHAKE256(gm, 32, tt, 32);
    encrypt(ct, pk, m, 32, gm, 32);        // ct <- Enc(pk, m; G(m))
    memcpy(encoded_ct, m, 32);
    ct_encode(encoded_ct + 32, ct);
    SHAKE256(key, 32, encoded_ct, 32 + NWORDS_FIELD * 16 * RADIX / 8);    // K <- H(m, ct)
    return 1;
}

int decaps(unsigned char *key, poke_ct_t *ct, const poke_pk_t *pk, const poke_sk_t *sk, unsigned char *dummy_m) {
    unsigned char m[32];
    unsigned char tt[32 + G_hash_str_len];
    unsigned char gm[32];
    unsigned char test_ct_bytes[NWORDS_FIELD * 16 * RADIX / 8];
    unsigned char ct_bytes[32 + NWORDS_FIELD * 16 * RADIX / 8];
    size_t m_len;
    poke_ct_t test_ct;

    decrypt(m, &m_len, ct, sk);
    memcpy(tt, G_hash_str, G_hash_str_len);
    memcpy(tt, m, 32);
    SHAKE256(gm, 32, tt, 32);
    encrypt(&test_ct, pk, m, m_len, gm, 32);    // ct <- Enc(pk, m; G(m))
    ct_encode(test_ct_bytes, &test_ct);
    ct_encode(ct_bytes + 32, ct);
    if (memcmp(ct_bytes + 32, test_ct_bytes, NWORDS_FIELD * 16 * RADIX / 8) != 0) {
        memcpy(ct_bytes, dummy_m, 32);  // K <- H(s, ct)
    } else {
        memcpy(ct_bytes, m, 32);        // K <- H(m, ct)
    }
    SHAKE256(key, 32, ct_bytes, 32 + NWORDS_FIELD * 16 * RADIX / 8);

    return 1;
}
