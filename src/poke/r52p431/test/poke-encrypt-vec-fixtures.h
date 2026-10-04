/**
 * @file poke-encrypt-vec-fixtures.h
 * @brief Deterministic fixtures and oracle helpers for POKE vector encryption tests
 * 
 * This header provides:
 * - Frozen legal encryption fixture structure
 * - Helper routines for pristine-copy replay
 * - Projective equality checks (RADIX-agnostic)
 * - Scalar tail replay functions
 * - Slot-to-ciphertext mapping validation
 */

#ifndef POKE_ENCRYPT_VEC_FIXTURES_H
#define POKE_ENCRYPT_VEC_FIXTURES_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

// Scalar implementation (RADIX-64)
#include <ec.h>
#include <curve_extras.h>
#include <torsion_constants.h>
#include <ec_params.h>
#include <endomorphism_action.h>

#include <curve.h>
#include <curve.h>

// Vectorized implementation (RADIX-52)

// ============================================================================
// Fixture Structure - Frozen Legal Encryption State
// ============================================================================

/**
 * @brief Complete fixture for POKE encryption vector testing
 * 
 * Contains all inputs needed to replay the encryption tail starting from
 * post-xMUL state through vec_biscalar_8x1w and ciphertext assignment.
 * 
 * This fixture should be populated by running a legal keygen once and
 * freezing the resulting values as constants.
 */
typedef struct {
    // Public key components (RADIX-64)
    ec_curve_t EA;           // pk->EA
    ec_basis_t PQ2;          // pk->PQ2
    ec_basis_t PQxy;         // pk->PQxy
    ec_basis_t PQ3;          // pk->PQ3
    
    // Scalars (7 words each for poke_lvl1)
    digit_t beta_scalar[7];      // beta scalar for ladder3pt
    digit_t omega_scalar[7];     // omega scalar for masking
    digit_t omega_inv_scalar[7]; // omega inverse scalar
    digit_t mask_xy_scalar[6][7]; // mask scalars (6 arrays of 7 words)
    
    // Post-xMUL state (RADIX-52) - expected results after xMUL_4x1x2x1w
    ec_point_52t pts[6];     // E0 points after isogeny and xMUL (slots 0-5)
    ec_point_52t pts1[6];    // EA points after isogeny and xMUL (slots 0-5)
    ec_point_52t EB_A24;     // Curve A24 for EB
    ec_point_52t EAB_A24;    // Curve A24 for EAB
    
    // Expected final outputs (RADIX-64)
    ec_basis_t expected_PQ2_B;   // Expected ct->PQ2_B
    ec_basis_t expected_PQxy_B;  // Expected ct->PQxy_B
    ec_basis_t expected_PQ2_AB;  // Expected ct->PQ2_AB
    ec_basis_t expected_EAB_xy;  // Expected EAB_xy (from R[5..7])
    
} poke_encrypt_vec_fixture_t;

// ============================================================================
// Helper Functions
// ============================================================================

/**
 * @brief Projective point equality check (RADIX-agnostic)
 * 
 * Compares two projective points using X/Z cross-products.
 * Safe for RADIX-64 to RADIX-52 comparison.
 * 
 * @param a First point (RADIX-64)
 * @param b Second point (RADIX-64)
 * @return 1 if equal, 0 otherwise
 */
static inline int projective_point_equal(const ec_point_t *a, const ec_point_t *b)
{
    int a_zero = fp2_is_zero(&a->x) && fp2_is_zero(&a->z);
    int b_zero = fp2_is_zero(&b->x) && fp2_is_zero(&b->z);
    
    if (a_zero || b_zero) {
        return a_zero && b_zero;
    }
    
    fp2_t lhs, rhs;
    fp2_mul(&lhs, &a->x, &b->z);
    fp2_mul(&rhs, &b->x, &a->z);
    fp2_sub(&lhs, &lhs, &rhs);
    return fp2_is_zero(&lhs);
}

/**
 * @brief Convert RADIX-64 fp2 to RADIX-52 fp2_52t
 */
static inline void fp2_64to52_local(fp2_52t *dst, const fp2_t *src)
{
    mp_64to52(&dst->re, &src->re);
    mp_64to52(&dst->im, &src->im);
}

/**
 * @brief Convert RADIX-52 fp2_52t to RADIX-64 fp2
 */
static inline void fp2_52to64_local(fp2_t *dst, const fp2_52t *src)
{
    mp_52to64(&dst->re, &src->re);
    mp_52to64(&dst->im, &src->im);
}

/**
 * @brief Copy ec_point_t (pristine copy)
 */
static inline void copy_ec_point_local(ec_point_t *dst, const ec_point_t *src)
{
    fp2_copy(&dst->x, &src->x);
    fp2_copy(&dst->z, &src->z);
}

/**
 * @brief Copy ec_basis_t (pristine copy)
 */
static inline void copy_ec_basis_local(ec_basis_t *dst, const ec_basis_t *src)
{
    copy_ec_point_local(&dst->P, &src->P);
    copy_ec_point_local(&dst->Q, &src->Q);
    copy_ec_point_local(&dst->PmQ, &src->PmQ);
}

/**
 * @brief Copy ec_curve_t (pristine copy)
 */
static inline void copy_ec_curve_local(ec_curve_t *dst, const ec_curve_t *src)
{
    fp2_copy(&dst->A, &src->A);
    fp2_copy(&dst->C, &src->C);
    copy_ec_point_local(&dst->A24, &src->A24);
    dst->is_A24_computed_and_normalized = src->is_A24_computed_and_normalized;
}

/**
 * @brief Copy ec_point_52t (pristine copy)
 */
static inline void copy_ec_point_52t_local(ec_point_52t *dst, const ec_point_52t *src)
{
    memcpy(&dst->X, &src->X, sizeof(fp2_52t));
    memcpy(&dst->Z, &src->Z, sizeof(fp2_52t));
}

/**
 * @brief Check if fp2_52t is all zeros
 */
static inline int fp2_52_all_zero_local(const fp2_52t *a)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        if (a->re[i] != 0 || a->im[i] != 0) {
            return 0;
        }
    }
    return 1;
}

/**
 * @brief Check if ec_point_52t is all zeros
 */
static inline int point52_all_zero_local(const ec_point_52t *p)
{
    return fp2_52_all_zero_local(&p->X) && fp2_52_all_zero_local(&p->Z);
}

/**
 * @brief Validate slot-to-ciphertext mapping
 * 
 * Checks that R[0..7] from vec_biscalar_8x1w map correctly to:
 * - R[0] -> ct->PQ2_B.PmQ
 * - R[1] -> ct->PQxy_B.P
 * - R[2] -> ct->PQxy_B.Q
 * - R[3] -> ct->PQxy_B.PmQ
 * - R[4] -> ct->PQ2_AB.PmQ
 * - R[5] -> EAB_xy.P
 * - R[6] -> EAB_xy.Q
 * - R[7] -> EAB_xy.PmQ
 * 
 * @param R Array of 8 points from vec_biscalar_8x1w (RADIX-52)
 * @param ct_expected Expected ciphertext structure (RADIX-64)
 * @param EAB_xy_expected Expected EAB_xy basis (RADIX-64)
 * @return 1 if mapping is correct, 0 otherwise
 */
static inline int validate_slot_mapping(const ec_point_52t R[8],
                                         const poke_ct_t *ct_expected,
                                         const ec_basis_t *EAB_xy_expected)
{
    int pass = 1;
    ec_point_t temp;
    
    // Validate each slot mapping
    // R[0] -> ct->PQ2_B.PmQ
    ec52to64(&temp, &R[0]);
    if (!projective_point_equal(&temp, &ct_expected->PQ2_B.PmQ)) {
        printf("FAIL: R[0] mapping mismatch\n");
        pass = 0;
    }
    
    // R[1] -> ct->PQxy_B.P
    ec52to64(&temp, &R[1]);
    if (!projective_point_equal(&temp, &ct_expected->PQxy_B.P)) {
        printf("FAIL: R[1] mapping mismatch\n");
        pass = 0;
    }
    
    // R[2] -> ct->PQxy_B.Q
    ec52to64(&temp, &R[2]);
    if (!projective_point_equal(&temp, &ct_expected->PQxy_B.Q)) {
        printf("FAIL: R[2] mapping mismatch\n");
        pass = 0;
    }
    
    // R[3] -> ct->PQxy_B.PmQ
    ec52to64(&temp, &R[3]);
    if (!projective_point_equal(&temp, &ct_expected->PQxy_B.PmQ)) {
        printf("FAIL: R[3] mapping mismatch\n");
        pass = 0;
    }
    
    // R[4] -> ct->PQ2_AB.PmQ
    ec52to64(&temp, &R[4]);
    if (!projective_point_equal(&temp, &ct_expected->PQ2_AB.PmQ)) {
        printf("FAIL: R[4] mapping mismatch\n");
        pass = 0;
    }
    
    // R[5] -> EAB_xy.P
    ec52to64(&temp, &R[5]);
    if (!projective_point_equal(&temp, &EAB_xy_expected->P)) {
        printf("FAIL: R[5] mapping mismatch\n");
        pass = 0;
    }
    
    // R[6] -> EAB_xy.Q
    ec52to64(&temp, &R[6]);
    if (!projective_point_equal(&temp, &EAB_xy_expected->Q)) {
        printf("FAIL: R[6] mapping mismatch\n");
        pass = 0;
    }
    
    // R[7] -> EAB_xy.PmQ
    ec52to64(&temp, &R[7]);
    if (!projective_point_equal(&temp, &EAB_xy_expected->PmQ)) {
        printf("FAIL: R[7] mapping mismatch\n");
        pass = 0;
    }
    
    return pass;
}

/**
 * @brief Initialize fixture with precomputed legal values
 * 
 * NOTE: This is a template function. In production, the fixture should be
 * populated by running keygen once and freezing the resulting values as
 * compile-time constants.
 * 
 * @param fixture Pointer to fixture structure to populate
 */
static inline void init_poke_encrypt_vec_fixture_template(poke_encrypt_vec_fixture_t *fixture)
{
    memset(fixture, 0, sizeof(*fixture));
    
    // Initialize with CURVE_E0 for E0 components
    fixture->EA = CURVE_E0;  // Will be overwritten by actual keygen
    
    // Basis points would come from keygen output
    // fixture->PQ2 = pk->PQ2;
    // fixture->PQxy = pk->PQxy;
    // fixture->PQ3 = pk->PQ3;
    
    // Scalars would be generated/frozen from a legal run
    // fixture->beta_scalar[...] = ...;
    // fixture->omega_scalar[...] = ...;
    // fixture->omega_inv_scalar[...] = ...;
    
    // Post-xMUL state would be computed and frozen
    // fixture->pts[...] = ...;
    // fixture->pts1[...] = ...;
    // fixture->EB_A24 = ...;
    // fixture->EAB_A24 = ...;
    
    // Expected outputs would be captured from scalar replay
    // fixture->expected_PQ2_B = ...;
    // etc.
}

/**
 * @brief Scalar oracle replay for the encryption tail
 * 
 * Replays the post-xMUL encryption tail using scalar operations:
 * - xADD for PaQ computation
 * - xDBLMUL for each of the 8 slots
 * 
 * @param fixture Input fixture with pre-xMUL state
 * @param pts Input points (after xMUL) in RADIX-64
 * @param pts1 Input points (after xMUL) in RADIX-64
 * @param PaQ1 Output PaQ1 from scalar xADD
 * @param PaQ2 Output PaQ2 from scalar xADD
 * @param R Output array of 8 points from scalar xDBLMUL
 * @return 1 on success, 0 on failure
 */
static inline int scalar_tail_replay(const poke_encrypt_vec_fixture_t *fixture,
                                      const ec_point_t pts[6],
                                      const ec_point_t pts1[6],
                                      ec_point_t *PaQ1,
                                      ec_point_t *PaQ2,
                                      ec_point_t R[8])
{
    // Compute PaQ1, PaQ2 using scalar xADD
    // PaQ1 = E0_two.P + E0_two.Q (with diff E0_two.PmQ)
    // But we need to reconstruct E0_two from fixture/pts
    
    // For now, use pts directly (they contain the post-isogeny points)
    xADD(PaQ1, &pts[0], &pts[1], &pts[2]);  // P + Q with PmQ diff
    xADD(PaQ2, &pts1[0], &pts1[1], &pts1[2]); // P + Q with PmQ diff
    
    // Build X, Y, XmY arrays as in poke.c
    ec_point_t X[8], Y[8], XmY[8];
    
    X[0] = pts[0]; Y[0] = pts[1]; XmY[0] = *PaQ1;
    X[1] = pts[3]; Y[1] = pts[4]; XmY[1] = pts[5];
    X[2] = pts[3]; Y[2] = pts[4]; XmY[2] = pts[5];
    X[3] = pts[3]; Y[3] = pts[4]; XmY[3] = pts[5];
    X[4] = pts1[0]; Y[4] = pts1[1]; XmY[4] = *PaQ2;
    X[5] = pts1[3]; Y[5] = pts1[4]; XmY[5] = pts1[5];
    X[6] = pts1[3]; Y[6] = pts1[4]; XmY[6] = pts1[5];
    X[7] = pts1[3]; Y[7] = pts1[4]; XmY[7] = pts1[5];
    
    // Compute A24 for scalar operations
    ec_curve_t curve_EB, curve_EAB;
    ec_curve_init(&curve_EB);
    ec_curve_init(&curve_EAB);
    
    // Convert from fixture's RADIX-52 A24 to RADIX-64
    ec_point_t EB_A24_64, EAB_A24_64;
    ec52to64(&EB_A24_64, &fixture->EB_A24);
    ec52to64(&EAB_A24_64, &fixture->EAB_A24);
    
    curve_EB.A24 = EB_A24_64;
    curve_EAB.A24 = EAB_A24_64;
    
    // Build k, l arrays as in poke.c
    digit_t k[8][7], l[8][7];
    memcpy(k[0], fixture->omega_scalar, sizeof(k[0]));
    memcpy(l[0], fixture->omega_inv_scalar, sizeof(l[0]));
    memcpy(k[4], fixture->omega_scalar, sizeof(k[4]));
    memcpy(l[4], fixture->omega_inv_scalar, sizeof(l[4]));
    
    for (int i = 0; i < 3; i++) {
        memcpy(k[1 + i], fixture->mask_xy_scalar[2 * i], sizeof(k[1 + i]));
        memcpy(l[1 + i], fixture->mask_xy_scalar[2 * i + 1], sizeof(l[1 + i]));
        memcpy(k[5 + i], fixture->mask_xy_scalar[2 * i], sizeof(k[5 + i]));
        memcpy(l[5 + i], fixture->mask_xy_scalar[2 * i + 1], sizeof(l[5 + i]));
    }
    
    // Compute each R[i] using scalar xDBLMUL
    // Slots 0-3 use curve_EB
    for (int i = 0; i < 4; i++) {
        xDBLMUL(&R[i], &X[i], k[i], &Y[i], l[i], &XmY[i], &curve_EB);
    }
    
    // Slots 4-7 use curve_EAB
    for (int i = 4; i < 8; i++) {
        xDBLMUL(&R[i], &X[i], k[i], &Y[i], l[i], &XmY[i], &curve_EAB);
    }
    
    return 1;
}

#endif // POKE_ENCRYPT_VEC_FIXTURES_H
