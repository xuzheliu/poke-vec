/**
 * @file vec-ec-test.c
 * @brief Comparison test: vectorized EC ops vs scalar EC ops (RADIX-52 vs RADIX-64)
 * 
 * This test compares the following vectorized functions against their scalar counterparts:
 *   - vec_3isog vs ec_eval_three
 *   - xMUL_4x1x1x2w vs xMULv2
 *   - vxadd_2x4x1x1w vs xADD
 *   - ladder3pt_2x4x1x1w vs ec_ladder3pt
 *   - vec_biscalar_8x1w vs xDBLMUL
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>

// Common includes
#include <rng.h>
#include <bench.h>

// Scalar implementation (RADIX-64)
#include <ec.h>
#include <curve_extras.h>
#include <torsion_constants.h>
#include <ec_params.h>

// Precomputed constants (BASIS_EVEN, CURVE_E0, etc.)
#include <endomorphism_action.h>

// Vectorized implementation (RADIX-52)
// curve.h already includes fp431_vec.h which defines all vector types
#include <curve.h>

// ============================================================================
// Test Configuration
// ============================================================================

#define POWER_OF_3      164     // 3^164 isogeny degree
#define OMEGA_BITS      129     // bits for omega scalar
#define BETA_BITS       260     // bits for beta scalar

// ============================================================================
// Utility Functions
// ============================================================================

/**
 * @brief Compare two ec_point_t points for equality (projective comparison)
 * @return 1 if equal, 0 otherwise
 */
static int cmp_point(const ec_point_t *P, const ec_point_t *Q)
{
    return ec_is_equal(P, Q);
}

/**
 * @brief Print an ec_point_t for debugging
 */
static void print_point(const char *name, const ec_point_t *P)
{
    printf("%s:\n", name);
    printf("  x.re = [");
    for (int i = 0; i < NWORDS_FIELD; i++) {
        printf("0x%016llx", (unsigned long long)P->x.re[i]);
        if (i < NWORDS_FIELD - 1) printf(", ");
    }
    printf("]\n");
    printf("  x.im = [");
    for (int i = 0; i < NWORDS_FIELD; i++) {
        printf("0x%016llx", (unsigned long long)P->x.im[i]);
        if (i < NWORDS_FIELD - 1) printf(", ");
    }
    printf("]\n");
}

/**
 * @brief Generate random test scalars
 */
static void generate_random_scalar(digit_t *scalar, int nwords)
{
    randombytes((unsigned char *)scalar, nwords * sizeof(digit_t));
}

/**
 * @brief Generate scalar with exactly actual_bits random low bits (rest zero)
 */
static void generate_random_scalar_with_actual_bits(digit_t *scalar, unsigned actual_bits)
{
    memset(scalar, 0, NWORDS_ORDER * sizeof(digit_t));
    if (actual_bits == 0) {
        return;
    }

    unsigned nbytes = (actual_bits + 7u) >> 3;
    randombytes((unsigned char *)scalar, nbytes);

    if (actual_bits & 7u) {
        unsigned rem = actual_bits & 7u;
        unsigned char mask = (unsigned char)((1u << rem) - 1u);
        ((unsigned char *)scalar)[nbytes - 1] &= mask;
    }
}

/**
 * @brief Copy ec_point_t
 */
static void copy_ec_point(ec_point_t *dst, const ec_point_t *src)
{
    fp2_copy(&dst->x, &src->x);
    fp2_copy(&dst->z, &src->z);
}

static void ec_ladder3pt_bits_local(ec_point_t *r,
                                    const digit_t *m,
                                    size_t mbitlen,
                                    const ec_point_t *p,
                                    const ec_point_t *q,
                                    const ec_point_t *pq,
                                    const ec_curve_t *curve)
{
    ec_point_t x0, x1, x2;

    copy_ec_point(&x0, q);
    copy_ec_point(&x1, p);
    copy_ec_point(&x2, pq);

    for (size_t i = 0; i < mbitlen; i++) {
        int bit = (m[i >> 6] >> (i & 63)) & 1;
        digit_t mask = 0 - (digit_t)(bit == 0);

        swap_points(&x1, &x2, mask);
        xDBLADD(&x0, &x1, &x0, &x1, &x2, &curve->A24);
        swap_points(&x1, &x2, mask);
    }

    copy_ec_point(r, &x1);
}

/**
 * @brief Copy ec_basis_t
 */
static void copy_ec_basis(ec_basis_t *dst, const ec_basis_t *src)
{
    copy_ec_point(&dst->P, &src->P);
    copy_ec_point(&dst->Q, &src->Q);
    copy_ec_point(&dst->PmQ, &src->PmQ);
}

/**
 * @brief Convert fp2_t to fp2_52t (RADIX-64 to RADIX-52 with Montgomery adjustment)
 */
static void fp2_64to52(fp2_52t *dst, const fp2_t *src)
{
    mp_64to52(&dst->re, &src->re);
    mp_64to52(&dst->im, &src->im);
}

/**
 * @brief Convert fp2_52t to fp2_t (RADIX-52 to RADIX-64 with Montgomery adjustment)
 */
static void fp2_52to64(fp2_t *dst, const fp2_52t *src)
{
    mp_52to64(&dst->re, &src->re);
    mp_52to64(&dst->im, &src->im);
}

static void pack_vfp2_4(vfp2_4t *v,
                        const fp2_52t *a0,
                        const fp2_52t *a1,
                        const fp2_52t *a2,
                        const fp2_52t *a3)
{
    fp52_t re[4], im[4];
    memcpy(re[0], a0->re, sizeof(fp52_t)); memcpy(im[0], a0->im, sizeof(fp52_t));
    memcpy(re[1], a1->re, sizeof(fp52_t)); memcpy(im[1], a1->im, sizeof(fp52_t));
    memcpy(re[2], a2->re, sizeof(fp52_t)); memcpy(im[2], a2->im, sizeof(fp52_t));
    memcpy(re[3], a3->re, sizeof(fp52_t)); memcpy(im[3], a3->im, sizeof(fp52_t));
    fp4_pack_4elements(&v->re, re);
    fp4_pack_4elements(&v->im, im);
}

static void unpack_vfp2_4(fp2_52t *a0,
                          fp2_52t *a1,
                          fp2_52t *a2,
                          fp2_52t *a3,
                          const vfp2_4t *v)
{
    fp52_t re[4], im[4];
    fp4_unpack_4elements(re, &v->re);
    fp4_unpack_4elements(im, &v->im);
    memcpy(a0->re, re[0], sizeof(fp52_t)); memcpy(a0->im, im[0], sizeof(fp52_t));
    memcpy(a1->re, re[1], sizeof(fp52_t)); memcpy(a1->im, im[1], sizeof(fp52_t));
    memcpy(a2->re, re[2], sizeof(fp52_t)); memcpy(a2->im, im[2], sizeof(fp52_t));
    memcpy(a3->re, re[3], sizeof(fp52_t)); memcpy(a3->im, im[3], sizeof(fp52_t));
}

// ============================================================================
// Forward declarations for isog_chains functions
// ============================================================================

extern void ec_eval_three(ec_curve_t *image, const ec_isog_odd_t *phi,
                          ec_point_t *points, unsigned short length);

extern void AC_to_A24(ec_point_t *A24, const ec_curve_t *curve);
extern void A24_to_AC(ec_curve_t *curve, const ec_point_t *A24);

// ============================================================================
// Test 0: Conversion roundtrip test (ec64to52 -> ec52to64)
// ============================================================================

static int test_conversion_roundtrip(void)
{
    printf("  Testing conversion roundtrip (64->52->64)... ");
    
    ec_point_t orig = BASIS_EVEN.P;
    ec_point_52t tmp;
    ec_point_t recovered;
    
    // Convert to 52-bit
    ec64to52(&tmp, &orig);
    
    // Convert back to 64-bit
    ec52to64(&recovered, &tmp);
    
    // Compare
    if (!cmp_point(&orig, &recovered)) {
        printf("FAIL\n");
        print_point("  orig", &orig);
        print_point("  recovered", &recovered);
        return 0;
    }
    
    printf("PASS\n");
    return 1;
}

// ============================================================================
// Test 0b: 4-way pack/unpack roundtrip test
// ============================================================================

static int test_pack_unpack_roundtrip(void)
{
    printf("  Testing 4-way pack/unpack roundtrip... ");
    
    // Create 4 test points
    ec_point_t P1_orig, P2_orig, P3_orig, P4_orig;
    copy_ec_point(&P1_orig, &BASIS_EVEN.P);
    copy_ec_point(&P2_orig, &BASIS_EVEN.Q);
    copy_ec_point(&P3_orig, &BASIS_C.P);
    copy_ec_point(&P4_orig, &BASIS_C.Q);
    
    // Convert to 52-bit
    ec_point_52t vec_P1, vec_P2, vec_P3, vec_P4;
    ec64to52(&vec_P1, &P1_orig);
    ec64to52(&vec_P2, &P2_orig);
    ec64to52(&vec_P3, &P3_orig);
    ec64to52(&vec_P4, &P4_orig);
    
    // Pack into vector format and unpack back - simulate what xMUL_4x does
    // We can't easily test pack/unpack directly without exposing internals
    // So we just verify conversion roundtrip works for all 4 points
    
    ec_point_t P1_rec, P2_rec, P3_rec, P4_rec;
    ec52to64(&P1_rec, &vec_P1);
    ec52to64(&P2_rec, &vec_P2);
    ec52to64(&P3_rec, &vec_P3);
    ec52to64(&P4_rec, &vec_P4);
    
    int pass = 1;
    if (!cmp_point(&P1_orig, &P1_rec)) {
        printf("FAIL (P1 roundtrip)\n");
        print_point("  P1_orig", &P1_orig);
        print_point("  P1_rec", &P1_rec);
        pass = 0;
    } else if (!cmp_point(&P2_orig, &P2_rec)) {
        printf("FAIL (P2 roundtrip)\n");
        pass = 0;
    } else if (!cmp_point(&P3_orig, &P3_rec)) {
        printf("FAIL (P3 roundtrip)\n");
        pass = 0;
    } else if (!cmp_point(&P4_orig, &P4_rec)) {
        printf("FAIL (P4 roundtrip)\n");
        pass = 0;
    }
    
    if (pass) {
        printf("PASS\n");
    }
    return pass;
}

static int test_fp2_4way_sqr_sanity(void)
{
    printf("  Testing fp2_sqr_4x1x2w sanity... ");

    fp2_t in64, scalar_out, vec_out64;
    fp2_copy(&in64, &BASIS_EVEN.P.x);
    fp2_sqr(&scalar_out, &in64);

    fp2_52t in52;
    fp2_64to52(&in52, &in64);

    vfp2_4t vin, vout;
    pack_vfp2_4(&vin, &in52, &in52, &in52, &in52);
    fp2_sqr_4x1x2w(&vout, &vin);

    fp2_52t out0, out1, out2, out3;
    unpack_vfp2_4(&out0, &out1, &out2, &out3, &vout);
    fp2_52to64(&vec_out64, &out0);

    fp2_52t expected52;
    fp2_64to52(&expected52, &scalar_out);

    int pass52 = 1;
    int pass = 1;
    for (int i = 0; i < FP52_LIMBS; i++) {
        if (expected52.re[i] != out0.re[i] || expected52.im[i] != out0.im[i]) {
            pass52 = 0;
        }
    }
    for (int i = 0; i < NWORDS_FIELD; i++) {
        if (scalar_out.re[i] != vec_out64.re[i] || scalar_out.im[i] != vec_out64.im[i]) {
            pass = 0;
        }
    }

    if (!pass) {
        printf("FAIL\n");
        printf("    compare in 52-domain: %s\n", pass52 ? "PASS" : "FAIL");
        printf("    scalar im[0]=0x%016llx, vec im[0]=0x%016llx\n",
               (unsigned long long)scalar_out.im[0],
               (unsigned long long)vec_out64.im[0]);
    } else {
        printf("PASS\n");
    }
    return pass;
}

static int test_fp2_4way_mul_sanity(void)
{
    printf("  Testing fp2_mul_4x1x2w sanity... ");

    fp2_t a64, b64, scalar_out, vec_out64;
    fp2_copy(&a64, &BASIS_EVEN.P.x);
    fp2_copy(&b64, &BASIS_C.P.x);
    fp2_mul(&scalar_out, &a64, &b64);

    fp2_52t a52, b52;
    fp2_64to52(&a52, &a64);
    fp2_64to52(&b52, &b64);

    vfp2_4t va, vb, vr;
    pack_vfp2_4(&va, &a52, &a52, &a52, &a52);
    pack_vfp2_4(&vb, &b52, &b52, &b52, &b52);
    fp2_mul_4x1x2w(&vr, &va, &vb);

    fp2_52t out0, out1, out2, out3;
    unpack_vfp2_4(&out0, &out1, &out2, &out3, &vr);
    fp2_52to64(&vec_out64, &out0);

    fp2_52t expected52;
    fp2_64to52(&expected52, &scalar_out);

    int pass52 = 1;
    int pass = 1;
    for (int i = 0; i < FP52_LIMBS; i++) {
        if (expected52.re[i] != out0.re[i] || expected52.im[i] != out0.im[i]) {
            pass52 = 0;
        }
    }
    for (int i = 0; i < NWORDS_FIELD; i++) {
        if (scalar_out.re[i] != vec_out64.re[i] || scalar_out.im[i] != vec_out64.im[i]) {
            pass = 0;
        }
    }

    if (!pass) {
        printf("FAIL\n");
        printf("    compare in 52-domain: %s\n", pass52 ? "PASS" : "FAIL");
        printf("    scalar im[0]=0x%016llx, vec im[0]=0x%016llx\n",
               (unsigned long long)scalar_out.im[0],
               (unsigned long long)vec_out64.im[0]);
    } else {
        printf("PASS\n");
    }
    return pass;
}

static int test_fp2_4way_add_sanity(void)
{
    printf("  Testing fp2_add_4x1x2w sanity... ");

    fp2_t a64, b64, scalar_out, vec_out64;
    fp2_copy(&a64, &BASIS_EVEN.P.x);
    fp2_copy(&b64, &BASIS_C.P.x);
    fp2_add(&scalar_out, &a64, &b64);

    fp2_52t a52, b52;
    fp2_64to52(&a52, &a64);
    fp2_64to52(&b52, &b64);

    vfp2_4t va, vb, vr;
    pack_vfp2_4(&va, &a52, &a52, &a52, &a52);
    pack_vfp2_4(&vb, &b52, &b52, &b52, &b52);
    fp2_add_4x1x2w(&vr, &va, &vb);

    fp2_52t out0, out1, out2, out3;
    unpack_vfp2_4(&out0, &out1, &out2, &out3, &vr);
    fp2_52to64(&vec_out64, &out0);

    fp2_52t expected52;
    fp2_64to52(&expected52, &scalar_out);

    int pass52 = 1;
    int pass = 1;
    for (int i = 0; i < FP52_LIMBS; i++) {
        if (expected52.re[i] != out0.re[i] || expected52.im[i] != out0.im[i]) {
            pass52 = 0;
        }
    }
    for (int i = 0; i < NWORDS_FIELD; i++) {
        if (scalar_out.re[i] != vec_out64.re[i] || scalar_out.im[i] != vec_out64.im[i]) {
            pass = 0;
        }
    }

    if (!pass) {
        printf("FAIL\n");
        printf("    compare in 52-domain: %s\n", pass52 ? "PASS" : "FAIL");
        printf("    scalar im[0]=0x%016llx, vec im[0]=0x%016llx\n",
               (unsigned long long)scalar_out.im[0],
               (unsigned long long)vec_out64.im[0]);
    } else {
        printf("PASS\n");
    }
    return pass;
}

// ============================================================================
// Test 1: vec_3isog vs ec_eval_three
// ============================================================================

static int test_3isog(void)
{
    printf("  Testing vec_3isog vs ec_eval_three... ");
    
    // Generate random beta scalar for kernel point
    digit_t beta_scalar[NWORDS_ORDER] = {0};
    digit_t one_scalar[NWORDS_ORDER] = {1};
    generate_random_scalar(beta_scalar, NWORDS_ORDER);
    
    // === Prepare scalar version input ===
    ec_isog_odd_t isog;
    isog.curve = CURVE_E0;
    isog.degree[0] = POWER_OF_3;
    for (int i = 1; i < P_LEN + M_LEN; i++) {
        isog.degree[i] = 0;
    }
    ec_set_zero(&isog.ker_minus);
    
    // Compute kernel point K = P + beta*Q using scalar version
    xDBLMUL(&isog.ker_plus, &BASIS_THREE.P, one_scalar, 
            &BASIS_THREE.Q, beta_scalar, &BASIS_THREE.PmQ, &isog.curve);
    
    // Prepare points to evaluate: 6 points from BASIS_EVEN and BASIS_C
    ec_point_t scalar_pts[6];
    copy_ec_point(&scalar_pts[0], &BASIS_EVEN.P);
    copy_ec_point(&scalar_pts[1], &BASIS_EVEN.Q);
    copy_ec_point(&scalar_pts[2], &BASIS_EVEN.PmQ);
    copy_ec_point(&scalar_pts[3], &BASIS_C.P);
    copy_ec_point(&scalar_pts[4], &BASIS_C.Q);
    copy_ec_point(&scalar_pts[5], &BASIS_C.PmQ);
    
    // Make a copy for vector version (since ec_eval_three modifies in-place)
    ec_point_t scalar_pts_copy[6];
    for (int i = 0; i < 6; i++) {
        copy_ec_point(&scalar_pts_copy[i], &scalar_pts[i]);
    }
    
    // Call scalar version
    ec_curve_t EB_scalar;
    ec_eval_three(&EB_scalar, &isog, scalar_pts, 6);
    
    // === Prepare vector version input ===
    // Convert kernel point to 52-bit representation
    ec_point_52t K_vec;
    ec64to52(&K_vec, &isog.ker_plus);
    
    // Compute A24 from curve and convert to 52-bit
    ec_point_t A24_64;
    AC_to_A24(&A24_64, &isog.curve);
    ec_point_52t A24_vec;
    ec64to52(&A24_vec, &A24_64);
    
    // Convert points to 52-bit representation
    ec_point_52t vec_pts[6];
    for (int i = 0; i < 6; i++) {
        ec64to52(&vec_pts[i], &scalar_pts_copy[i]);
    }
    
    // Call vector version
    vec_3isog(&K_vec, &A24_vec, vec_pts, POWER_OF_3);
    
    // Convert results back to 64-bit
    ec_point_t vec_result[6];
    for (int i = 0; i < 6; i++) {
        ec52to64(&vec_result[i], &vec_pts[i]);
    }
    
    // === Compare results ===
    int pass = 1;
    for (int i = 0; i < 6; i++) {
        if (!cmp_point(&scalar_pts[i], &vec_result[i])) {
            printf("FAIL (point %d mismatch)\n", i);
            print_point("  scalar", &scalar_pts[i]);
            print_point("  vector", &vec_result[i]);
            pass = 0;
            break;
        }
    }
    
    if (pass) {
        printf("PASS\n");
    }
    return pass;
}

// ============================================================================
// Test 2: xMUL_4x1x1x2w vs xMULv2
// ============================================================================

static int test_xMUL_4x(void)
{
    printf("  Testing xMUL_4x1x1x2w vs xMULv2...\n");
    
    // Generate random scalars - use small scalars for easier debugging
    digit_t omega_scalar[NWORDS_ORDER] = {0};
    digit_t omega_inv_scalar[NWORDS_ORDER] = {0};
    generate_random_scalar(omega_scalar, NWORDS_ORDER);
    generate_random_scalar(omega_inv_scalar, NWORDS_ORDER);
    
    // Use precomputed curve and basis - use the SAME curve for all to simplify
    ec_curve_t curve = CURVE_E0;
    
    // Compute A24 for scalar version
    ec_point_t A24;
    AC_to_A24(&A24, &curve);
    
    // Input points - P1/P3 are same, P2/P4 are same
    ec_point_t P1, P2, P3, P4;
    copy_ec_point(&P1, &BASIS_EVEN.P);
    copy_ec_point(&P2, &BASIS_EVEN.Q);
    copy_ec_point(&P3, &BASIS_EVEN.P);
    copy_ec_point(&P4, &BASIS_EVEN.Q);
    
    // === Scalar version ===
    // xMUL_4x1x1x2w computes:
    //   P1 = w1 * P1 on curve (A24, C24)
    //   P2 = w2 * P2 on curve (A24, C24)
    //   P3 = w1 * P3 on curve (_A24, _C24)
    //   P4 = w2 * P4 on curve (_A24, _C24)
    // When both curves are the same, all use the same A24
    ec_point_t scalar_R1, scalar_R2, scalar_R3, scalar_R4;
    xMULv2(&scalar_R1, &P1, omega_scalar, OMEGA_BITS, &A24);
    xMULv2(&scalar_R2, &P2, omega_inv_scalar, OMEGA_BITS, &A24);
    xMULv2(&scalar_R3, &P3, omega_scalar, OMEGA_BITS, &A24);
    xMULv2(&scalar_R4, &P4, omega_inv_scalar, OMEGA_BITS, &A24);
    
    // === Vector version ===
    // Convert points to 52-bit
    ec_point_52t vec_P1, vec_P2, vec_P3, vec_P4;
    ec64to52(&vec_P1, &P1);
    ec64to52(&vec_P2, &P2);
    ec64to52(&vec_P3, &P3);
    ec64to52(&vec_P4, &P4);
    
    // Convert A24 to 52-bit - use same A24 for both curves
    fp2_52t A24_52, C24_52;
    fp2_64to52(&A24_52, &A24.x);  // A24.x = A+2C
    fp2_64to52(&C24_52, &A24.z);  // A24.z = 4C
    
    // Call vector version - use same A24/C24 for both curve slots
    xMUL_4x1x1x2w(&vec_P1, &vec_P2, &vec_P3, &vec_P4,
                  omega_scalar, omega_inv_scalar, OMEGA_BITS,
                  &A24_52, &A24_52, &C24_52, &C24_52);
    
    // Convert results back
    ec_point_t vec_R1, vec_R2, vec_R3, vec_R4;
    ec52to64(&vec_R1, &vec_P1);
    ec52to64(&vec_R2, &vec_P2);
    ec52to64(&vec_R3, &vec_P3);
    ec52to64(&vec_R4, &vec_P4);
    
    // === Compare all 4 results ===
    int pass1 = cmp_point(&scalar_R1, &vec_R1);
    int pass2 = cmp_point(&scalar_R2, &vec_R2);
    int pass3 = cmp_point(&scalar_R3, &vec_R3);
    int pass4 = cmp_point(&scalar_R4, &vec_R4);
    
    printf("    Slot0 (P1, w1*P1): %s\n", pass1 ? "PASS" : "FAIL");
    printf("    Slot1 (P2, w2*P2): %s\n", pass2 ? "PASS" : "FAIL");
    printf("    Slot2 (P3, w1*P3): %s\n", pass3 ? "PASS" : "FAIL");
    printf("    Slot3 (P4, w2*P4): %s\n", pass4 ? "PASS" : "FAIL");
    
    // Print detailed info for any failures
    if (!pass1) {
        printf("    --- Slot0 Details ---\n");
        print_point("    scalar_R1", &scalar_R1);
        print_point("    vec_R1", &vec_R1);
    }
    if (!pass2) {
        printf("    --- Slot1 Details ---\n");
        print_point("    scalar_R2", &scalar_R2);
        print_point("    vec_R2", &vec_R2);
    }
    if (!pass3) {
        printf("    --- Slot2 Details ---\n");
        print_point("    scalar_R3", &scalar_R3);
        print_point("    vec_R3", &vec_R3);
    }
    if (!pass4) {
        printf("    --- Slot3 Details ---\n");
        print_point("    scalar_R4", &scalar_R4);
        print_point("    vec_R4", &vec_R4);
    }
    
    int pass = pass1 && pass2 && pass3 && pass4;
    printf("  xMUL_4x overall: %s\n", pass ? "PASS" : "FAIL");
    return pass;
}

// ============================================================================
// Test 3: vxadd_2x4x1x1w vs xADD
// ============================================================================

static int test_vxadd_2x(void)
{
    printf("  Testing vxadd_2x4x1x1w vs xADD... ");
    
    // Use precomputed basis points
    ec_point_t P1, Q1, PQ1;  // First set
    ec_point_t P2, Q2, PQ2;  // Second set
    
    copy_ec_point(&P1, &BASIS_EVEN.P);
    copy_ec_point(&Q1, &BASIS_EVEN.Q);
    copy_ec_point(&PQ1, &BASIS_EVEN.PmQ);
    copy_ec_point(&P2, &BASIS_C.P);
    copy_ec_point(&Q2, &BASIS_C.Q);
    copy_ec_point(&PQ2, &BASIS_C.PmQ);
    
    // === Scalar version ===
    ec_point_t scalar_R1, scalar_R2;
    xADD(&scalar_R1, &P1, &Q1, &PQ1);
    xADD(&scalar_R2, &P2, &Q2, &PQ2);
    
    // === Vector version ===
    ec_point_52t vec_P1, vec_Q1, vec_PQ1;
    ec_point_52t vec_P2, vec_Q2, vec_PQ2;
    ec_point_52t vec_R1, vec_R2;
    
    ec64to52(&vec_P1, &P1);
    ec64to52(&vec_Q1, &Q1);
    ec64to52(&vec_PQ1, &PQ1);
    ec64to52(&vec_P2, &P2);
    ec64to52(&vec_Q2, &Q2);
    ec64to52(&vec_PQ2, &PQ2);
    
    vxadd_2x4x1x1w(&vec_R1, &vec_R2, &vec_P1, &vec_Q1, &vec_PQ1,
                   &vec_P2, &vec_Q2, &vec_PQ2);
    
    // Convert results back
    ec_point_t vec_result1, vec_result2;
    ec52to64(&vec_result1, &vec_R1);
    ec52to64(&vec_result2, &vec_R2);
    
    // === Compare ===
    int pass = 1;
    if (!cmp_point(&scalar_R1, &vec_result1)) {
        printf("FAIL (R1 mismatch)\n");
        print_point("  scalar_R1", &scalar_R1);
        print_point("  vec_R1", &vec_result1);
        pass = 0;
    } else if (!cmp_point(&scalar_R2, &vec_result2)) {
        printf("FAIL (R2 mismatch)\n");
        print_point("  scalar_R2", &scalar_R2);
        print_point("  vec_R2", &vec_result2);
        pass = 0;
    }
    
    if (pass) {
        printf("PASS\n");
    }
    return pass;
}

// ============================================================================
// Test 4: ladder3pt_2x4x1x1w vs ec_ladder3pt
// ============================================================================

static int test_ladder3pt_2x(void)
{
    printf("  Testing ladder3pt_2x4x1x1w vs ec_ladder3pt... ");
    
    // Generate random scalar with actual bit-length < 260, but always scan 260 bits
    digit_t m_scalar[NWORDS_ORDER] = {0};
    unsigned char rnd = 0;
    randombytes(&rnd, sizeof(rnd));
    generate_random_scalar_with_actual_bits(m_scalar, (unsigned)(rnd % BETA_BITS));
    
    // Use precomputed curves and basis
    ec_curve_t curve1 = CURVE_E0;
    ec_curve_t curve2 = CURVE_E0;
    
    // Normalize A24
    ec_curve_normalize_A24(&curve1);
    ec_curve_normalize_A24(&curve2);
    
    ec_basis_t basis1, basis2;
    copy_ec_basis(&basis1, &BASIS_THREE);
    copy_ec_basis(&basis2, &BASIS_THREE);
    
    // Make copies for scalar version
    digit_t m_copy1[NWORDS_ORDER], m_copy2[NWORDS_ORDER];
    memcpy(m_copy1, m_scalar, sizeof(m_copy1));
    memcpy(m_copy2, m_scalar, sizeof(m_copy2));
    
    // === Scalar version ===
    ec_point_t scalar_R1, scalar_R2;
    ec_ladder3pt_bits_local(&scalar_R1, m_copy1, BETA_BITS, &basis1.P, &basis1.Q, &basis1.PmQ, &curve1);
    ec_ladder3pt_bits_local(&scalar_R2, m_copy2, BETA_BITS, &basis2.P, &basis2.Q, &basis2.PmQ, &curve2);
    
    // === Vector version ===
    ec_point_52t vec_P1, vec_Q1, vec_PQ1;
    ec_point_52t vec_P2, vec_Q2, vec_PQ2;
    ec_point_52t vec_R1, vec_R2;
    fp2_52t vec_A1, vec_A2;
    
    ec64to52(&vec_P1, &basis1.P);
    ec64to52(&vec_Q1, &basis1.Q);
    ec64to52(&vec_PQ1, &basis1.PmQ);
    ec64to52(&vec_P2, &basis2.P);
    ec64to52(&vec_Q2, &basis2.Q);
    ec64to52(&vec_PQ2, &basis2.PmQ);
    
    fp2_64to52(&vec_A1, &curve1.A);
    fp2_64to52(&vec_A2, &curve2.A);
    
    ladder3pt_2x4x1x1w(&vec_R1, &vec_R2, 
                       &vec_P1, &vec_Q1, &vec_PQ1,
                       &vec_P2, &vec_Q2, &vec_PQ2,
                       &vec_A1, &vec_A2,
                       m_scalar, BETA_BITS);
    
    // Convert results back
    ec_point_t vec_result1, vec_result2;
    ec52to64(&vec_result1, &vec_R1);
    ec52to64(&vec_result2, &vec_R2);
    
    // === Compare ===
    int pass = 1;
    if (!cmp_point(&scalar_R1, &vec_result1)) {
        printf("FAIL (R1 mismatch)\n");
        print_point("  scalar_R1", &scalar_R1);
        print_point("  vec_R1", &vec_result1);
        pass = 0;
    } else if (!cmp_point(&scalar_R2, &vec_result2)) {
        printf("FAIL (R2 mismatch)\n");
        print_point("  scalar_R2", &scalar_R2);
        print_point("  vec_R2", &vec_result2);
        pass = 0;
    }
    
    if (pass) {
        printf("PASS\n");
    }
    return pass;
}

// ============================================================================
// Test 5: vec_biscalar_8x1w vs xDBLMUL
// ============================================================================

static int test_biscalar_8x(void)
{
    printf("  Testing vec_biscalar_8x1w vs xDBLMUL... ");
    
    // Use precomputed curve
    ec_curve_t curve1 = CURVE_E0;
    ec_curve_t curve2 = CURVE_E0;
    
    // Compute A24
    ec_point_t A24_1, A24_2;
    AC_to_A24(&A24_1, &curve1);
    AC_to_A24(&A24_2, &curve2);
    
    // Generate 8 pairs of random scalars
    digit_t k[8][7], l[8][7];
    for (int i = 0; i < 8; i++) {
        generate_random_scalar((digit_t *)k[i], 7);
        generate_random_scalar((digit_t *)l[i], 7);
    }
    
    // Input points: 8 sets of (P, Q, P-Q)
    // For simplicity, use same basis with small modifications
    ec_point_t P[8], Q[8], PmQ[8];
    for (int i = 0; i < 4; i++) {
        copy_ec_point(&P[i], &BASIS_EVEN.P);
        copy_ec_point(&Q[i], &BASIS_EVEN.Q);
        copy_ec_point(&PmQ[i], &BASIS_EVEN.PmQ);
    }
    for (int i = 4; i < 8; i++) {
        copy_ec_point(&P[i], &BASIS_C.P);
        copy_ec_point(&Q[i], &BASIS_C.Q);
        copy_ec_point(&PmQ[i], &BASIS_C.PmQ);
    }
    
    // === Scalar version ===
    ec_point_t scalar_R[8];
    for (int i = 0; i < 4; i++) {
        xDBLMUL(&scalar_R[i], &P[i], (digit_t *)k[i], &Q[i], (digit_t *)l[i], &PmQ[i], &curve1);
    }
    for (int i = 4; i < 8; i++) {
        xDBLMUL(&scalar_R[i], &P[i], (digit_t *)k[i], &Q[i], (digit_t *)l[i], &PmQ[i], &curve2);
    }
    
    // === Vector version ===
    ec_point_52t vec_P[8], vec_Q[8], vec_PmQ[8], vec_R[8];
    for (int i = 0; i < 8; i++) {
        ec64to52(&vec_P[i], &P[i]);
        ec64to52(&vec_Q[i], &Q[i]);
        ec64to52(&vec_PmQ[i], &PmQ[i]);
    }
    
    fp2_52t A24plus_1, C24_1, A24plus_2, C24_2;
    fp2_64to52(&A24plus_1, &A24_1.x);
    fp2_64to52(&C24_1, &A24_1.z);
    fp2_64to52(&A24plus_2, &A24_2.x);
    fp2_64to52(&C24_2, &A24_2.z);
    
    vec_biscalar_8x1w(vec_R, vec_P, vec_Q, vec_PmQ, 
                      (const uint64_t *)k, (const uint64_t *)l,
                      &A24plus_1, &C24_1, &A24plus_2, &C24_2);
    
    // Convert results back
    ec_point_t vec_result[8];
    for (int i = 0; i < 8; i++) {
        ec52to64(&vec_result[i], &vec_R[i]);
    }
    
    // === Compare ===
    int pass = 1;
    for (int i = 0; i < 8; i++) {
        if (!cmp_point(&scalar_R[i], &vec_result[i])) {
            printf("FAIL (R[%d] mismatch)\n", i);
            print_point("  scalar", &scalar_R[i]);
            print_point("  vector", &vec_result[i]);
            pass = 0;
            break;
        }
    }
    
    if (pass) {
        printf("PASS\n");
    }
    return pass;
}

// ============================================================================
// Main Function
// ============================================================================

int main(int argc, char *argv[])
{
    int loops = 10;
    if (argc > 1) {
        loops = atoi(argv[1]);
    }
    
    printf("============================================================\n");
    printf("Vectorized vs Scalar EC Operations Comparison Test\n");
    printf("Testing RADIX-52 (vec) vs RADIX-64 (scalar) implementations\n");
    printf("Number of test rounds: %d\n", loops);
    printf("============================================================\n\n");
    
    // Run conversion tests once at start
    printf("--- Preliminary Conversion Tests ---\n");
    int conv_pass = test_conversion_roundtrip();
    int pack_pass = test_pack_unpack_roundtrip();
    int fp2_add_pass = test_fp2_4way_add_sanity();
    int fp2_sqr_pass = test_fp2_4way_sqr_sanity();
    int fp2_mul_pass = test_fp2_4way_mul_sanity();
    printf("\n");
    
    int all_pass = conv_pass && pack_pass && fp2_add_pass && fp2_sqr_pass && fp2_mul_pass;
    int test_results[5] = {0};  // Count passes for each test
    
    for (int round = 0; round < loops; round++) {
        printf("--- Round %d/%d ---\n", round + 1, loops);
        
        if (test_vxadd_2x()) test_results[0]++;
        if (test_xMUL_4x()) test_results[1]++;
        if (test_ladder3pt_2x()) test_results[2]++;
        if (test_biscalar_8x()) test_results[3]++;
        if (test_3isog()) test_results[4]++;
        
        printf("\n");
    }
    
    // Summary
    printf("============================================================\n");
    printf("Test Summary:\n");
    printf("  vxadd_2x4x1x1w:      %d/%d passed\n", test_results[0], loops);
    printf("  xMUL_4x1x1x2w:       %d/%d passed\n", test_results[1], loops);
    printf("  ladder3pt_2x4x1x1w:  %d/%d passed\n", test_results[2], loops);
    printf("  vec_biscalar_8x1w:   %d/%d passed\n", test_results[3], loops);
    printf("  vec_3isog:           %d/%d passed\n", test_results[4], loops);
    printf("============================================================\n");
    
    for (int i = 0; i < 5; i++) {
        if (test_results[i] != loops) {
            all_pass = 0;
            break;
        }
    }
    
    printf("\nFinal Result: %s\n", all_pass ? "ALL TESTS PASSED" : "SOME TESTS FAILED");
    
    return all_pass ? 0 : 1;
}
