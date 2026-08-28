#include <assert.h>

#include <curve_extras.h>
#include <ec.h>
#include <endomorphism_action.h>
#include <id2iso.h>
#include <intbig.h>
#include <poke_component_profile.h>
#include <poke_modified.h>
#include <torsion_constants.h>

void xDBLADD_normalized(ec_point_t *R,
                        ec_point_t *S,
                        const ec_point_t *P,
                        const ec_point_t *Q,
                        const ec_point_t *PmQ,
                        const ec_point_t *A24);

#ifndef POKE_MODIFIED_EVEN_MATRIX_BITS
#define POKE_MODIFIED_EVEN_MATRIX_BITS POWER_OF_2
#endif

static void
modified_xmul(ec_point_t *out,
              const ec_point_t *point,
              const digit_t *scalar,
              const ec_curve_t *curve,
              int kbits)
{
    ec_point_t A24;
    POKE_COMPONENT_PROFILE_SCOPE_BEGIN(profile_scalar);

    fp2_add(&A24.x, &curve->C, &curve->C);
    fp2_add(&A24.z, &A24.x, &A24.x);
    fp2_add(&A24.x, &A24.x, &curve->A);
    xMULv2(out, point, scalar, kbits, &A24);
    POKE_COMPONENT_PROFILE_SCOPE_END(profile_scalar,
                                     POKE_COMPONENT_STAGE_SCALAR);
}

void
poke_modified_ladder3pt(ec_point_t *result,
                        const digit_t *scalar,
                        size_t scalar_bits,
                        const ec_point_t *P,
                        const ec_point_t *Q,
                        const ec_point_t *PmQ,
                        const ec_curve_t *curve)
{
    ec_curve_t normalized_curve;
    ec_point_t X0, X1, X2;
    POKE_COMPONENT_PROFILE_SCOPE_BEGIN(profile_scalar);

    assert(scalar_bits <= RADIX * NWORDS_ORDER);
    copy_curve(&normalized_curve, curve);
    if (fp2_is_zero(&normalized_curve.A)) {
        fp2_set_one(&normalized_curve.A24.x);
        fp2_half(&normalized_curve.A24.x, &normalized_curve.A24.x);
        fp2_set_one(&normalized_curve.A24.z);
        normalized_curve.is_A24_computed_and_normalized = true;
    } else {
        ec_curve_normalize_A24(&normalized_curve);
    }

    copy_point(&X0, Q);
    copy_point(&X1, P);
    copy_point(&X2, PmQ);
    for (size_t i = 0; i < scalar_bits; i++) {
        digit_t bit =
            (scalar[i >> LOG2RADIX] >> (i & (RADIX - 1))) & 1;
        digit_t mask = 0 - (digit_t)(bit == 0);

        swap_points(&X1, &X2, mask);
        xDBLADD_normalized(&X0,
                           &X1,
                           &X0,
                           &X1,
                           &X2,
                           &normalized_curve.A24);
        swap_points(&X1, &X2, mask);
    }
    copy_point(result, &X1);
    POKE_COMPONENT_PROFILE_SCOPE_END(profile_scalar,
                                     POKE_COMPONENT_STAGE_SCALAR);
}

static void
modified_mul_ibz(ec_point_t *out,
                 const ec_curve_t *curve,
                 const ibz_t *scalar,
                 const ec_point_t *point,
                 int kbits)
{
    digit_t digits[NWORDS_ORDER] = { 0 };

    ibz_to_digits(digits, scalar);
    modified_xmul(out, point, digits, curve, kbits);
}

static int
modified_biscalar_mul(ec_point_t *out,
                      const ec_curve_t *curve,
                      const digit_t *k,
                      const digit_t *l,
                      const ec_basis_t *basis,
                      int kbits)
{
    int k_is_zero = mp_is_zero(k, NWORDS_ORDER);
    int l_is_zero = mp_is_zero(l, NWORDS_ORDER);
    int result;
    POKE_COMPONENT_PROFILE_SCOPE_BEGIN(profile_double_scalar);

    if (k_is_zero && l_is_zero) {
        ec_set_zero(out);
        result = 1;
        goto cleanup;
    }
    /* The bounded biladder recoding subtracts one from each scalar, so route
     * zero coefficients through the ordinary bounded x-only ladder. */
    if (k_is_zero || l_is_zero) {
        modified_xmul(out,
                      k_is_zero ? &basis->Q : &basis->P,
                      k_is_zero ? l : k,
                      curve,
                      kbits);
        result = 1;
        goto cleanup;
    }
    result = ec_biscalar_mul_bounded(out, curve, k, l, basis, kbits);

cleanup:
    POKE_COMPONENT_PROFILE_SCOPE_END(profile_double_scalar,
                                     POKE_COMPONENT_STAGE_DOUBLE_SCALAR);
    return result;
}

static int
modified_biscalar_mul_prepared(ec_point_t *out,
                               const ec_curve_t *curve,
                               const digit_t *k,
                               const digit_t *l,
                               const ec_basis_t *basis,
                               int kbits)
{
    int k_is_zero = mp_is_zero(k, NWORDS_ORDER);
    int l_is_zero = mp_is_zero(l, NWORDS_ORDER);
    int result;
    POKE_COMPONENT_PROFILE_SCOPE_BEGIN(profile_double_scalar);

    assert(curve->is_A24_computed_and_normalized);
    if (fp2_is_zero(&basis->PmQ.z)) {
        result = 0;
        goto cleanup;
    }
    if (k_is_zero && l_is_zero) {
        ec_set_zero(out);
        result = 1;
        goto cleanup;
    }
    if (k_is_zero || l_is_zero) {
        modified_xmul(out,
                      k_is_zero ? &basis->Q : &basis->P,
                      k_is_zero ? l : k,
                      curve,
                      kbits);
        result = 1;
        goto cleanup;
    }
    xDBLMUL_bounded(out,
                    &basis->P,
                    k,
                    &basis->Q,
                    l,
                    &basis->PmQ,
                    curve,
                    kbits);
    result = 1;

cleanup:
    POKE_COMPONENT_PROFILE_SCOPE_END(profile_double_scalar,
                                     POKE_COMPONENT_STAGE_DOUBLE_SCALAR);
    return result;
}

static int
matrix_application_basis_modified(ec_basis_t *bas,
                                  const ec_curve_t *curve,
                                  ibz_mat_2x2_t *mat,
                                  const ibz_t *base,
                                  int exponent,
                                  int kbits)
{
    digit_t scalars[2][NWORDS_ORDER] = { 0 };
    ec_basis_t input = *bas;
    ibz_t modulus, tmp;
    int ok = 0;

    ibz_init(&modulus);
    ibz_init(&tmp);
    ibz_pow(&modulus, base, exponent);

    for (unsigned i = 0; i < 2; i++) {
        for (unsigned j = 0; j < 2; j++) {
            ibz_mod(&(*mat)[i][j], &(*mat)[i][j], &modulus);
        }
    }

    ibz_to_digit_array(scalars[0], &(*mat)[0][0]);
    ibz_to_digit_array(scalars[1], &(*mat)[1][0]);
    if (!modified_biscalar_mul(&bas->P,
                               curve,
                               scalars[0],
                               scalars[1],
                               &input,
                               kbits)) {
        goto cleanup;
    }

    ibz_to_digit_array(scalars[0], &(*mat)[0][1]);
    ibz_to_digit_array(scalars[1], &(*mat)[1][1]);
    if (!modified_biscalar_mul(&bas->Q,
                               curve,
                               scalars[0],
                               scalars[1],
                               &input,
                               kbits)) {
        goto cleanup;
    }

    ibz_sub(&tmp, &(*mat)[0][0], &(*mat)[0][1]);
    ibz_mod(&tmp, &tmp, &modulus);
    ibz_to_digit_array(scalars[0], &tmp);
    ibz_sub(&tmp, &(*mat)[1][0], &(*mat)[1][1]);
    ibz_mod(&tmp, &tmp, &modulus);
    ibz_to_digit_array(scalars[1], &tmp);
    if (!modified_biscalar_mul(&bas->PmQ,
                               curve,
                               scalars[0],
                               scalars[1],
                               &input,
                               kbits)) {
        goto cleanup;
    }

    ok = 1;

cleanup:
    ibz_finalize(&tmp);
    ibz_finalize(&modulus);
    return ok;
}

int
matrix_application_three_basis_modified(ec_basis_t *bas,
                                        ec_curve_t *curve,
                                        ibz_mat_2x2_t *mat,
                                        int exponent)
{
    return matrix_application_basis_modified(bas,
                                             curve,
                                             mat,
                                             &ibz_const_three,
                                             exponent,
                                             THREEpF_bitlen);
}

static void
endomorphism_matrix_modified(ibz_mat_2x2_t *mat, quat_alg_elem_t *theta)
{
    ibz_t content, tmp;
    ibz_vec_4_t coeffs;

    ibz_init(&content);
    ibz_init(&tmp);
    ibz_vec_4_init(&coeffs);
    quat_alg_make_primitive(&coeffs,
                            &content,
                            theta,
                            &MAXORD_O0,
                            &QUATALG_PINFTY);
    assert(ibz_get(&content) % 2 == 1);

    for (unsigned i = 0; i < 2; i++) {
        for (unsigned j = 0; j < 2; j++) {
            ibz_set(&(*mat)[i][j], 0);
        }
    }
    for (unsigned i = 0; i < 2; i++) {
        ibz_add(&(*mat)[i][i], &(*mat)[i][i], &coeffs[0]);
        for (unsigned j = 0; j < 2; j++) {
            ibz_mul(&tmp, &ACTION_GEN2[i][j], &coeffs[1]);
            ibz_add(&(*mat)[i][j], &(*mat)[i][j], &tmp);
            ibz_mul(&tmp, &ACTION_GEN3[i][j], &coeffs[2]);
            ibz_add(&(*mat)[i][j], &(*mat)[i][j], &tmp);
            ibz_mul(&tmp, &ACTION_GEN4[i][j], &coeffs[3]);
            ibz_add(&(*mat)[i][j], &(*mat)[i][j], &tmp);
            ibz_mul(&(*mat)[i][j], &(*mat)[i][j], &content);
        }
    }

    ibz_vec_4_finalize(&coeffs);
    ibz_finalize(&tmp);
    ibz_finalize(&content);
}

static int
endomorphism_apply_basis_modified(ec_basis_t *three_basis,
                                  ec_basis_t *even_basis,
                                  const ec_curve_t *curve,
                                  quat_alg_elem_t *theta)
{
    ibz_mat_2x2_t three_mat, even_mat;
    int ok;
    POKE_COMPONENT_PROFILE_SCOPE_BEGIN(profile_endomorphism);

    ibz_mat_2x2_init(&three_mat);
    ibz_mat_2x2_init(&even_mat);
    endomorphism_matrix_modified(&three_mat, theta);
    for (unsigned i = 0; i < 2; i++) {
        for (unsigned j = 0; j < 2; j++) {
            ibz_copy(&even_mat[i][j], &three_mat[i][j]);
        }
    }

    ok = matrix_application_basis_modified(three_basis,
                                           curve,
                                           &three_mat,
                                           &ibz_const_three,
                                           POWER_OF_3,
                                           THREEpF_bitlen) &&
         matrix_application_basis_modified(even_basis,
                                           curve,
                                           &even_mat,
                                           &ibz_const_two,
                                           POWER_OF_2,
                                           POKE_MODIFIED_EVEN_MATRIX_BITS);

    ibz_mat_2x2_finalize(&even_mat);
    ibz_mat_2x2_finalize(&three_mat);
    POKE_COMPONENT_PROFILE_SCOPE_END(profile_endomorphism,
                                     POKE_COMPONENT_STAGE_DOUBLE_SCALAR);
    return ok;
}

/* Import the public implementation under private names so that shared
 * encoding/check helpers stay identical while this file replaces only the
 * protocol operations whose workload is matched to the vector path. */
#define eval_dimtwo_isog poke_modified_original_eval_dimtwo_isog
#define keygen poke_modified_original_keygen
#define encrypt poke_modified_original_encrypt
#define decrypt poke_modified_original_decrypt
#define encaps poke_modified_original_encaps
#define decaps poke_modified_original_decaps
#include "poke.c"
#undef decaps
#undef encaps
#undef decrypt
#undef encrypt
#undef keygen
#undef eval_dimtwo_isog

int
eval_dimtwo_isog(theta_chain_t *phi,
                 ibz_t *q,
                 ec_basis_t *evalPQ,
                 ec_basis_t *PQ,
                 theta_couple_curve_t *E01,
                 bool is_five)
{
    theta_couple_point_t output_points, input_points;
    ec_point_t imP, imQ, imPQ, imR, imS, imRS;
    ec_basis_t RS, imRS_basis, imPQ_basis;
    digit_t x1[NWORDS_ORDER] = { 0 }, x2[NWORDS_ORDER] = { 0 };
    digit_t x3[NWORDS_ORDER] = { 0 }, x4[NWORDS_ORDER] = { 0 };
    digit_t x5[NWORDS_ORDER] = { 0 }, x6[NWORDS_ORDER] = { 0 };
    digit_t t[NWORDS_ORDER] = { 0 };
    int kbits = is_five ? FIVEpF_bitlen : THREE_FIVE_bitlen;
    int nwords = (kbits + RADIX) / RADIX;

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

    if (is_five) {
        ec_curve_to_basis_5(&RS, &E01->E2);
    } else {
        ec_curve_to_basis_35(&RS, &E01->E2);
    }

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

    imRS_basis.P = imR;
    imRS_basis.Q = imS;
    imRS_basis.PmQ = imRS;
    imPQ_basis.P = imP;
    imPQ_basis.Q = imQ;
    imPQ_basis.PmQ = imPQ;

    if (is_five) {
        ec_dlog_weil_5(x1,
                       x2,
                       x3,
                       x4,
                       &imRS_basis,
                       &imPQ_basis,
                       &phi->codomain.E1);
    } else {
        ec_dlog_weil_35(x1,
                        x2,
                        x3,
                        x4,
                        &imRS_basis,
                        &imPQ_basis,
                        &phi->codomain.E1);
    }

    if (!modified_biscalar_mul(&evalPQ->P,
                               &E01->E2,
                               x1,
                               x2,
                               &RS,
                               kbits) ||
        !modified_biscalar_mul(&evalPQ->Q,
                               &E01->E2,
                               x3,
                               x4,
                               &RS,
                               kbits)) {
        return 0;
    }

    if (is_five) {
        mp_add(x5, x1, FIVEpF, nwords);
        mp_sub(t, x5, x3, nwords);
        if (mp_compare(t, FIVEpF, nwords) != -1) {
            mp_sub(x5, t, FIVEpF, nwords);
        } else {
            memcpy(x5, t, sizeof(x5));
        }

        mp_add(x6, x2, FIVEpF, nwords);
        mp_sub(t, x6, x4, nwords);
        if (mp_compare(t, FIVEpF, nwords) != -1) {
            mp_sub(x6, t, FIVEpF, nwords);
        } else {
            memcpy(x6, t, sizeof(x6));
        }
    } else {
        mp_add(x5, x1, THREE_FIVE_pF, nwords);
        mp_sub(t, x5, x3, nwords);
        if (mp_compare(t, THREE_FIVE_pF, nwords) != -1) {
            mp_sub(x5, t, THREE_FIVE_pF, nwords);
        } else {
            memcpy(x5, t, sizeof(x5));
        }

        mp_add(x6, x2, THREE_FIVE_pF, nwords);
        mp_sub(t, x6, x4, nwords);
        if (mp_compare(t, THREE_FIVE_pF, nwords) != -1) {
            mp_sub(x6, t, THREE_FIVE_pF, nwords);
        } else {
            memcpy(x6, t, sizeof(x6));
        }
    }

    return modified_biscalar_mul(&evalPQ->PmQ,
                                 &E01->E2,
                                 x5,
                                 x6,
                                 &RS,
                                 kbits);
}

int
keygen(poke_sk_t *sk, poke_pk_t *pk)
{
    ibz_t q, alpha, beta, gamma, delta, rhs, deg;
    ibz_t A, q_bound;

    ibz_init(&q);
    ibz_init(&alpha);
    ibz_init(&beta);
    ibz_init(&gamma);
    ibz_init(&delta);
    ibz_init(&rhs);
    ibz_init(&deg);
    ibz_init(&A);
    ibz_init(&q_bound);
    ibz_div_2exp(&A, &TORSION_PLUS_2POWER, 2);
    ibz_div_2exp(&q_bound, &TORSION_PLUS_2POWER, 4);
    for (int i = 0; i < 1000; i++) {
        ibz_rand_interval(&q, &ibz_const_zero, &q_bound);
        ibz_sub(&deg, &A, &q);
        if (ibz_divides(&q, &ibz_const_two) == 0 &&
            ibz_divides(&q, &ibz_const_three) == 0 &&
            ibz_divides(&q, &ibz_const_five) == 0 &&
            ibz_divides(&deg, &ibz_const_three) == 0 &&
            ibz_divides(&deg, &ibz_const_five) == 0) {
            break;
        }
    }
    ibz_mul(&rhs, &deg, &q);
    ibz_mul(&rhs, &rhs, &TORSION_PLUS_3POWER);
    ibz_random_unit(&alpha, &A, NULL);
    ibz_random_unit(&beta, &A, NULL);
    ibz_random_unit(&gamma, &TORSION_PLUS_3POWER, NULL);
    ibz_random_unit(&delta, &TORSION_PLUS_CPOWER, NULL);

    memset(sk->deg, 0, sizeof(sk->deg));
    memset(sk->alpha, 0, sizeof(sk->alpha));
    memset(sk->beta, 0, sizeof(sk->beta));
    memset(sk->delta, 0, sizeof(sk->delta));
    ibz_to_digits(sk->deg, &q);
    ibz_to_digits(sk->alpha, &alpha);
    ibz_to_digits(sk->beta, &beta);
    ibz_to_digits(sk->delta, &delta);

    ec_curve_t curve = CURVE_E0;
    quat_alg_elem_t tau;
    quat_alg_elem_init(&tau);
    if (!represent_integer(&tau, &rhs, &QUATALG_PINFTY)) {
        printf("Failed to represent integer in non-diagonal form\n");
        quat_alg_elem_finalize(&tau);
        ibz_finalize(&q);
        ibz_finalize(&alpha);
        ibz_finalize(&beta);
        ibz_finalize(&gamma);
        ibz_finalize(&delta);
        ibz_finalize(&rhs);
        ibz_finalize(&deg);
        ibz_finalize(&A);
        ibz_finalize(&q_bound);
        return 0;
    }

    ec_basis_t E0_two = BASIS_EVEN;
    ec_basis_t E0_three = BASIS_THREE;
    ec_basis_t E0_five;
    if (!endomorphism_apply_basis_modified(&E0_three,
                                           &E0_two,
                                           &curve,
                                           &tau)) {
        quat_alg_elem_finalize(&tau);
        return 0;
    }
    quat_alg_elem_finalize(&tau);

    ibz_t three_m1_order, remainder;
    ibz_init(&three_m1_order);
    ibz_init(&remainder);
    ibz_div(&three_m1_order,
            &remainder,
            &TORSION_PLUS_3POWER,
            &ibz_const_three);
    digit_t three_m1_scalar[NWORDS_ORDER] = { 0 };
    ec_point_t order_tests[2];
    ibz_to_digits(three_m1_scalar, &three_m1_order);
    modified_xmul(&order_tests[0],
                  &E0_three.P,
                  three_m1_scalar,
                  &curve,
                  THREEpF_bitlen);
    modified_xmul(&order_tests[1],
                  &E0_three.Q,
                  three_m1_scalar,
                  &curve,
                  THREEpF_bitlen);

    ec_isog_odd_t isog;
    isog.curve = curve;
    if (!fp2_is_zero(&order_tests[0].z)) {
        copy_point(&isog.ker_plus, &E0_three.P);
    } else if (!fp2_is_zero(&order_tests[1].z)) {
        copy_point(&isog.ker_plus, &E0_three.Q);
    } else {
        printf("invalid 3^b-torsion points\n");
        return 1;
    }
    ec_set_zero(&isog.ker_minus);
    isog.degree[0] = POWER_OF_3;
    for (int i = 1; i < P_LEN + M_LEN; i++) {
        isog.degree[i] = 0;
    }

    ec_curve_t E1;
    ec_eval_three(&E1, &isog, (ec_point_t *)&E0_two, 3);

    theta_couple_curve_t E01;
    theta_couple_point_t T1, T2, T1m2;
    theta_chain_t hd_isog;
    E01.E1 = curve;
    E01.E2 = E1;

    copy_point(&T1.P1, &BASIS_EVEN.P);
    copy_point(&T2.P1, &BASIS_EVEN.Q);
    copy_point(&T1m2.P1, &BASIS_EVEN.PmQ);
    modified_mul_ibz(&T1.P1, &curve, &q, &T1.P1, POWER_OF_2);
    modified_mul_ibz(&T2.P1, &curve, &q, &T2.P1, POWER_OF_2);
    modified_mul_ibz(&T1m2.P1, &curve, &q, &T1m2.P1, POWER_OF_2);

    ibz_t inverse;
    ibz_init(&inverse);
    ibz_invmod(&inverse,
               &TORSION_PLUS_3POWER,
               &TORSION_PLUS_2POWER);
    modified_mul_ibz(&E0_two.P, &E1, &inverse, &E0_two.P, POWER_OF_2);
    modified_mul_ibz(&E0_two.Q, &E1, &inverse, &E0_two.Q, POWER_OF_2);
    modified_mul_ibz(&E0_two.PmQ,
                     &E1,
                     &inverse,
                     &E0_two.PmQ,
                     POWER_OF_2);

    T1.P2 = E0_two.P;
    T2.P2 = E0_two.Q;
    T1m2.P2 = E0_two.PmQ;
    if (!theta_chain_comput_strategy(&hd_isog,
                                     POWER_OF_2 - 2,
                                     &E01,
                                     &T1,
                                     &T2,
                                     &T1m2,
                                     strategies[2],
                                     1)) {
        return 0;
    }

    ec_basis_t tmp_basis = E0_two;
    E0_three = BASIS_THREE;
    E0_five = BASIS_C;
    jac_point_t R, S, X, Y, T;
    lift_basis(&R, &S, &E0_three, &curve);
    lift_basis(&X, &Y, &E0_five, &curve);

    jac_point_t P23x, Q23x, PmQ23x;
    ADD(&P23x, &R, &X, &curve);
    ADD(&Q23x, &S, &Y, &curve);
    jac_neg(&T, &Q23x);
    ADD(&PmQ23x, &P23x, &T, &curve);

    ec_basis_t eval_points, imPQ23x;
    jac_to_xz(&eval_points.P, &P23x);
    jac_to_xz(&eval_points.Q, &Q23x);
    jac_to_xz(&eval_points.PmQ, &PmQ23x);
    if (!eval_dimtwo_isog(&hd_isog,
                          &deg,
                          &imPQ23x,
                          &eval_points,
                          &E01,
                          false)) {
        return 0;
    }

    ibz_t cofactor, combined_scalar;
    ibz_init(&cofactor);
    ibz_init(&combined_scalar);
    ibz_invmod(&cofactor,
               &TORSION_PLUS_23POWER,
               &TORSION_PLUS_CPOWER);
    ibz_mul(&cofactor, &cofactor, &TORSION_PLUS_23POWER);
    /* [delta]([cofactor]P) = [delta * cofactor]P; reduce in the
     * 3^b*5^c torsion order before the single bounded ladder. */
    ibz_mul(&combined_scalar, &cofactor, &delta);
    ibz_mod(&combined_scalar,
            &combined_scalar,
            &TORSION_PLUS_3CPOWER);
    modified_mul_ibz(&pk->PQxy.P,
                     &E01.E2,
                     &combined_scalar,
                     &imPQ23x.P,
                     THREE_FIVE_bitlen);
    modified_mul_ibz(&pk->PQxy.Q,
                     &E01.E2,
                     &combined_scalar,
                     &imPQ23x.Q,
                     THREE_FIVE_bitlen);
    modified_mul_ibz(&pk->PQxy.PmQ,
                     &E01.E2,
                     &combined_scalar,
                     &imPQ23x.PmQ,
                     THREE_FIVE_bitlen);

    modified_xmul(&pk->PQ2.P,
                  &tmp_basis.P,
                  sk->alpha,
                  &E01.E2,
                  POWER_OF_2);
    modified_xmul(&pk->PQ2.Q,
                  &tmp_basis.Q,
                  sk->beta,
                  &E01.E2,
                  POWER_OF_2);
    xADD(&tmp_basis.PmQ,
         &tmp_basis.P,
         &tmp_basis.Q,
         &tmp_basis.PmQ);
    if (!modified_biscalar_mul(&pk->PQ2.PmQ,
                               &E01.E2,
                               sk->alpha,
                               sk->beta,
                               &tmp_basis,
                               POWER_OF_2)) {
        return 0;
    }

    ibz_invmod(&cofactor,
               &TORSION_PLUS_2CPOWER,
               &TORSION_PLUS_3POWER);
    ibz_mul(&cofactor, &cofactor, &TORSION_PLUS_2CPOWER);
    ibz_mul(&combined_scalar, &cofactor, &gamma);
    ibz_mod(&combined_scalar,
            &combined_scalar,
            &TORSION_PLUS_3CPOWER);
    modified_mul_ibz(&pk->PQ3.P,
                     &E01.E2,
                     &combined_scalar,
                     &imPQ23x.P,
                     THREE_FIVE_bitlen);
    modified_mul_ibz(&pk->PQ3.Q,
                     &E01.E2,
                     &combined_scalar,
                     &imPQ23x.Q,
                     THREE_FIVE_bitlen);
    modified_mul_ibz(&pk->PQ3.PmQ,
                     &E01.E2,
                     &combined_scalar,
                     &imPQ23x.PmQ,
                     THREE_FIVE_bitlen);

    pk->EA = E01.E2;

    ibz_finalize(&combined_scalar);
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

int
encrypt(poke_ct_t *ct,
        const poke_pk_t *pk,
        const unsigned char *message,
        const size_t message_len,
        const unsigned char *seed,
        const size_t seed_len)
{
    ibz_mat_2x2_t mask_xy;
    ec_isog_odd_t isogB, isogB_prime;
    ibz_t beta, omega, omega_inv, tmp, A;
    ec_curve_t EB, EAB;
    ec_basis_t E0_two, E0_xy, EA_two, EA_xy, EAB_xy, eval_basis[2];
    shake256ctx state;
    digit_t beta_scalar[NWORDS_ORDER] = { 0 };
    digit_t omega_scalar[NWORDS_ORDER] = { 0 };
    digit_t omega_inv_scalar[NWORDS_ORDER] = { 0 };
    digit_t mask_xy_scalar[6][NWORDS_ORDER] = { 0 };

    ibz_init(&beta);
    ibz_init(&omega);
    ibz_init(&omega_inv);
    ibz_init(&tmp);
    ibz_init(&A);
    ibz_mat_2x2_init(&mask_xy);

    ibz_div_2exp(&A, &TORSION_PLUS_2POWER, 2);
    if (seed != NULL) {
        shake256_absorb(&state, seed, seed_len);
        ibz_random_unit(&beta, &TORSION_PLUS_3POWER, &state);
        ibz_random_unit(&omega, &A, &state);
        ibz_random_matrix(mask_xy, &TORSION_PLUS_CPOWER, &state);
        shake256_ctx_release(&state);
    } else {
        ibz_random_unit(&beta, &TORSION_PLUS_3POWER, NULL);
        ibz_random_unit(&omega, &A, NULL);
        ibz_random_matrix(mask_xy, &TORSION_PLUS_CPOWER, NULL);
    }
    ibz_invmod(&omega_inv, &omega, &A);
    ibz_to_digits(omega_scalar, &omega);
    ibz_to_digits(omega_inv_scalar, &omega_inv);
    ibz_to_digits(beta_scalar, &beta);

    for (int i = 0; i < 4; i++) {
        ibz_to_digits(mask_xy_scalar[i], &mask_xy[i / 2][i % 2]);
    }
    ibz_sub(&tmp, &mask_xy[0][0], &mask_xy[1][0]);
    ibz_mod(&tmp, &tmp, &TORSION_PLUS_CPOWER);
    ibz_to_digits(mask_xy_scalar[4], &tmp);
    ibz_sub(&tmp, &mask_xy[0][1], &mask_xy[1][1]);
    ibz_mod(&tmp, &tmp, &TORSION_PLUS_CPOWER);
    ibz_to_digits(mask_xy_scalar[5], &tmp);

    E0_two = BASIS_EVEN;
    E0_xy = BASIS_C;
    EA_two = pk->PQ2;
    EA_xy = pk->PQxy;

    isogB.curve = CURVE_E0;
    isogB.degree[0] = POWER_OF_3;
    for (int i = 1; i < P_LEN + M_LEN; i++) {
        isogB.degree[i] = 0;
    }
    ec_set_zero(&isogB.ker_minus);
    poke_modified_ladder3pt(&isogB.ker_plus,
                            beta_scalar,
                            THREEpF_bitlen,
                            &BASIS_THREE.P,
                            &BASIS_THREE.Q,
                            &BASIS_THREE.PmQ,
                            &isogB.curve);

    eval_basis[0] = E0_two;
    eval_basis[1] = E0_xy;
    ec_eval_three(&EB, &isogB, (ec_point_t *)eval_basis, 6);
    E0_two = eval_basis[0];
    E0_xy = eval_basis[1];
    ct->EB = EB;

    modified_xmul(&ct->PQ2_B.P,
                  &E0_two.P,
                  omega_scalar,
                  &EB,
                  POWER_OF_2 - 2);
    modified_xmul(&ct->PQ2_B.Q,
                  &E0_two.Q,
                  omega_inv_scalar,
                  &EB,
                  POWER_OF_2 - 2);
    xADD(&E0_two.PmQ, &E0_two.P, &E0_two.Q, &E0_two.PmQ);
    ec_curve_normalize_A24(&EB);
    if (!modified_biscalar_mul_prepared(&ct->PQ2_B.PmQ,
                                        &EB,
                                        omega_scalar,
                                        omega_inv_scalar,
                                        &E0_two,
                                        POWER_OF_2 - 2) ||
        !modified_biscalar_mul_prepared(&ct->PQxy_B.P,
                                        &EB,
                                        mask_xy_scalar[0],
                                        mask_xy_scalar[1],
                                        &E0_xy,
                                        POWER_OF_2 - 2) ||
        !modified_biscalar_mul_prepared(&ct->PQxy_B.Q,
                                        &EB,
                                        mask_xy_scalar[2],
                                        mask_xy_scalar[3],
                                        &E0_xy,
                                        POWER_OF_2 - 2) ||
        !modified_biscalar_mul_prepared(&ct->PQxy_B.PmQ,
                                        &EB,
                                        mask_xy_scalar[4],
                                        mask_xy_scalar[5],
                                        &E0_xy,
                                        POWER_OF_2 - 2)) {
        return 0;
    }

    isogB_prime.curve = pk->EA;
    isogB_prime.degree[0] = POWER_OF_3;
    for (int i = 1; i < P_LEN + M_LEN; i++) {
        isogB_prime.degree[i] = 0;
    }
    ec_set_zero(&isogB_prime.ker_minus);
    poke_modified_ladder3pt(&isogB_prime.ker_plus,
                            beta_scalar,
                            THREEpF_bitlen,
                            &pk->PQ3.P,
                            &pk->PQ3.Q,
                            &pk->PQ3.PmQ,
                            &isogB_prime.curve);

    eval_basis[0] = EA_two;
    eval_basis[1] = EA_xy;
    ec_eval_three(&EAB, &isogB_prime, (ec_point_t *)eval_basis, 6);
    EA_two = eval_basis[0];
    EA_xy = eval_basis[1];
    ct->EAB = EAB;

    modified_xmul(&ct->PQ2_AB.P,
                  &EA_two.P,
                  omega_scalar,
                  &EAB,
                  POWER_OF_2 - 2);
    modified_xmul(&ct->PQ2_AB.Q,
                  &EA_two.Q,
                  omega_inv_scalar,
                  &EAB,
                  POWER_OF_2 - 2);
    xADD(&EA_two.PmQ, &EA_two.P, &EA_two.Q, &EA_two.PmQ);
    ec_curve_normalize_A24(&EAB);
    if (!modified_biscalar_mul_prepared(&ct->PQ2_AB.PmQ,
                                        &EAB,
                                        omega_scalar,
                                        omega_inv_scalar,
                                        &EA_two,
                                        POWER_OF_2 - 2) ||
        !modified_biscalar_mul_prepared(&EAB_xy.P,
                                        &EAB,
                                        mask_xy_scalar[0],
                                        mask_xy_scalar[1],
                                        &EA_xy,
                                        POWER_OF_2 - 2) ||
        !modified_biscalar_mul_prepared(&EAB_xy.Q,
                                        &EAB,
                                        mask_xy_scalar[2],
                                        mask_xy_scalar[3],
                                        &EA_xy,
                                        POWER_OF_2 - 2) ||
        !modified_biscalar_mul_prepared(&EAB_xy.PmQ,
                                        &EAB,
                                        mask_xy_scalar[4],
                                        mask_xy_scalar[5],
                                        &EA_xy,
                                        POWER_OF_2 - 2)) {
        return 0;
    }

    unsigned char hash_input[4 * NWORDS_FIELD * RADIX / 8] = { 0 };
    unsigned char hash_output[32] = { 0 };
    ec_normalize_point(&EAB_xy.P);
    ec_normalize_point(&EAB_xy.Q);
    memcpy(hash_input,
           &EAB_xy.P.x.re[0],
           NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + NWORDS_FIELD * RADIX / 8,
           &EAB_xy.P.x.im[0],
           NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + 2 * NWORDS_FIELD * RADIX / 8,
           &EAB_xy.Q.x.re[0],
           NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + 3 * NWORDS_FIELD * RADIX / 8,
           &EAB_xy.Q.x.im[0],
           NWORDS_FIELD * RADIX / 8);
    SHAKE256(hash_output,
             sizeof(hash_output),
             hash_input,
             sizeof(hash_input));

    memset(ct->ct, 0, sizeof(ct->ct));
    for (size_t i = 0; i < sizeof(ct->ct); i++) {
        ct->ct[i] = i < message_len ? message[i] ^ hash_output[i]
                                     : hash_output[i];
    }

    ibz_mat_2x2_finalize(&mask_xy);
    ibz_finalize(&tmp);
    ibz_finalize(&A);
    ibz_finalize(&beta);
    ibz_finalize(&omega);
    ibz_finalize(&omega_inv);
    return 1;
}

int
decrypt(unsigned char *message,
        size_t *message_len,
        const poke_ct_t *ct,
        const poke_sk_t *sk)
{
    unsigned char hash_input[4 * NWORDS_FIELD * RADIX / 8] = { 0 };
    unsigned char hash_output[32] = { 0 };
    digit_t alpha_inv_scalar[NWORDS_ORDER] = { 0 };
    digit_t beta_inv_scalar[NWORDS_ORDER] = { 0 };
    theta_chain_t hd_isog;
    theta_couple_curve_t EBAB;
    theta_couple_point_t T1, T2, T1m2;
    ec_basis_t eval_points, PQ2_AB;
    ibz_t alpha_inv, beta_inv, deg, A;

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
    PQ2_AB = ct->PQ2_AB;
    EBAB.E1 = ct->EB;
    EBAB.E2 = ct->EAB;

    modified_mul_ibz(&T1.P1,
                     &EBAB.E1,
                     &deg,
                     &ct->PQ2_B.P,
                     POWER_OF_2);
    modified_mul_ibz(&T2.P1,
                     &EBAB.E1,
                     &deg,
                     &ct->PQ2_B.Q,
                     POWER_OF_2);
    modified_mul_ibz(&T1m2.P1,
                     &EBAB.E1,
                     &deg,
                     &ct->PQ2_B.PmQ,
                     POWER_OF_2);
    ibz_to_digits(alpha_inv_scalar, &alpha_inv);
    ibz_to_digits(beta_inv_scalar, &beta_inv);
    modified_xmul(&T1.P2,
                  &ct->PQ2_AB.P,
                  alpha_inv_scalar,
                  &EBAB.E2,
                  POWER_OF_2);
    modified_xmul(&T2.P2,
                  &ct->PQ2_AB.Q,
                  beta_inv_scalar,
                  &EBAB.E2,
                  POWER_OF_2);
    xADD(&PQ2_AB.PmQ,
         &PQ2_AB.P,
         &PQ2_AB.Q,
         &PQ2_AB.PmQ);
    if (!modified_biscalar_mul(&T1m2.P2,
                               &EBAB.E2,
                               alpha_inv_scalar,
                               beta_inv_scalar,
                               &PQ2_AB,
                               POWER_OF_2)) {
        return 0;
    }

    if (!theta_chain_comput_strategy(&hd_isog,
                                     POWER_OF_2 - 2,
                                     &EBAB,
                                     &T1,
                                     &T2,
                                     &T1m2,
                                     strategies[2],
                                     1)) {
        return 0;
    }

    eval_points = ct->PQxy_B;
    ibz_sub(&deg, &A, &deg);
    if (!eval_dimtwo_isog(&hd_isog,
                          &deg,
                          &eval_points,
                          &eval_points,
                          &EBAB,
                          true)) {
        printf("Failed to evaluate the 2-dim isogeny\n");
        return 0;
    }

    modified_xmul(&eval_points.P,
                  &eval_points.P,
                  sk->delta,
                  &EBAB.E2,
                  FIVEpF_bitlen);
    modified_xmul(&eval_points.Q,
                  &eval_points.Q,
                  sk->delta,
                  &EBAB.E2,
                  FIVEpF_bitlen);

    /* PmQ is not normalized or hashed below, so the vector-matched path does
     * not perform the baseline's dead final scalar multiplication on it. */

    ec_normalize_point(&eval_points.P);
    ec_normalize_point(&eval_points.Q);
    memcpy(hash_input,
           &eval_points.P.x.re[0],
           NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + NWORDS_FIELD * RADIX / 8,
           &eval_points.P.x.im[0],
           NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + 2 * NWORDS_FIELD * RADIX / 8,
           &eval_points.Q.x.re[0],
           NWORDS_FIELD * RADIX / 8);
    memcpy(hash_input + 3 * NWORDS_FIELD * RADIX / 8,
           &eval_points.Q.x.im[0],
           NWORDS_FIELD * RADIX / 8);
    SHAKE256(hash_output,
             sizeof(hash_output),
             hash_input,
             sizeof(hash_input));

    memset(message, 0, sizeof(hash_output));
    for (size_t i = 0; i < sizeof(hash_output); i++) {
        message[i] = ct->ct[i] ^ hash_output[i];
    }
    *message_len = sizeof(hash_output);

    ibz_finalize(&alpha_inv);
    ibz_finalize(&beta_inv);
    ibz_finalize(&deg);
    ibz_finalize(&A);
    return 1;
}

int
encaps(unsigned char *key, poke_ct_t *ct, const poke_pk_t *pk)
{
    unsigned char message[32];
    unsigned char input[32 + G_hash_str_len];
    unsigned char seed[32];
    unsigned char encoded_ct[32 + NWORDS_FIELD * 16 * RADIX / 8];

    randombytes(message, sizeof(message));
    memcpy(input, G_hash_str, G_hash_str_len);
    memcpy(input, message, sizeof(message));
    SHAKE256(seed, sizeof(seed), input, sizeof(message));
    encrypt(ct, pk, message, sizeof(message), seed, sizeof(seed));
    memcpy(encoded_ct, message, sizeof(message));
    ct_encode(encoded_ct + sizeof(message), ct);
    SHAKE256(key, 32, encoded_ct, sizeof(encoded_ct));
    return 1;
}

int
decaps(unsigned char *key,
       poke_ct_t *ct,
       const poke_pk_t *pk,
       const poke_sk_t *sk,
       unsigned char *dummy_message)
{
    unsigned char message[32];
    unsigned char input[32 + G_hash_str_len];
    unsigned char seed[32];
    unsigned char encoded_ct[32 + NWORDS_FIELD * 16 * RADIX / 8];
    size_t message_len;

    ct_encode(encoded_ct + 32, ct);
    if (!decrypt(message, &message_len, ct, sk)) {
        memcpy(encoded_ct, message, sizeof(message));
    } else {
        memcpy(input, G_hash_str, G_hash_str_len);
        memcpy(input, message, sizeof(message));
        SHAKE256(seed, sizeof(seed), input, sizeof(message));
        if (check_ct(ct, pk, seed, sizeof(seed)) != 1) {
            memcpy(encoded_ct, dummy_message, sizeof(message));
        } else {
            memcpy(encoded_ct, message, sizeof(message));
        }
    }
    SHAKE256(key, 32, encoded_ct, sizeof(encoded_ct));
    return 1;
}
