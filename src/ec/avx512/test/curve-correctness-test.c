/* Generated once from the former focused runners, then maintained as source. */

/* ---- vec_ec ---- */
#define add_strategy_eval_batches vec_ec_add_strategy_eval_batches
#define affine_x_from_projective vec_ec_affine_x_from_projective
#define check_vec_3isog_strategy_power_of_3_test vec_ec_check_vec_3isog_strategy_power_of_3_test
#define cmp_fp2_value vec_ec_cmp_fp2_value
#define cmp_point vec_ec_cmp_point
#define cmp_point51_local vec_ec_cmp_point51_local
#define copy_ec_basis vec_ec_copy_ec_basis
#define copy_ec_point vec_ec_copy_ec_point
#define ec_ladder3pt_bits_local vec_ec_ec_ladder3pt_bits_local

#define fp2_64to51_local vec_ec_fp2_64to51_local
#define generate_deterministic_scalar vec_ec_generate_deterministic_scalar
#define generate_deterministic_scalar_with_actual_bits vec_ec_generate_deterministic_scalar_with_actual_bits
#define main vec_ec_main
#define pack_a24_fp4_local vec_ec_pack_a24_fp4_local
#define pack_eval2_local vec_ec_pack_eval2_local
#define pack_eval4_local vec_ec_pack_eval4_local
#define pack_eval8_local vec_ec_pack_eval8_local
#define pack_eval_coeffs_local vec_ec_pack_eval_coeffs_local
#define pack_fp2_2x4x1_local vec_ec_pack_fp2_2x4x1_local
#define pack_fp2_4x2x1_local vec_ec_pack_fp2_4x2x1_local
#define pack_point_fp4_local vec_ec_pack_point_fp4_local
#define prepare_basis_recovery_lane vec_ec_prepare_basis_recovery_lane
#define print_point vec_ec_print_point
#define recover_y_affine_rhs vec_ec_recover_y_affine_rhs
#define recover_y_from_p_and_pmQ_scalar vec_ec_recover_y_from_p_and_pmQ_scalar
#define test_3isog vec_ec_test_3isog
#define test_3isog_lower_width_eval_kernels vec_ec_test_3isog_lower_width_eval_kernels
#define test_3isog_strategy_walker vec_ec_test_3isog_strategy_walker
#define test_biscalar_8x vec_ec_test_biscalar_8x
#define test_conversion_roundtrip vec_ec_test_conversion_roundtrip
#define test_fp2_4x2x1_mul_sanity vec_ec_test_fp2_4x2x1_mul_sanity
#define test_fp2_4x2x1_sqr_sanity vec_ec_test_fp2_4x2x1_sqr_sanity
#define test_ladder3pt_2x vec_ec_test_ladder3pt_2x
#define test_lift_point_from_y_and_next_4x2x1w vec_ec_test_lift_point_from_y_and_next_4x2x1w
#define test_pack_unpack_roundtrip vec_ec_test_pack_unpack_roundtrip
#define test_recover_y_from_p_and_pmQ_2x4x1w vec_ec_test_recover_y_from_p_and_pmQ_2x4x1w
#define test_vxadd_2x vec_ec_test_vxadd_2x
#define test_xMUL_2x4x1x1w vec_ec_test_xMUL_2x4x1x1w
#define test_xMUL_8x1x1x1w vec_ec_test_xMUL_8x1x1x1w
#define test_xMULv3_4x1x2x1w vec_ec_test_xMULv3_4x1x2x1w
#define unpack_eval2_local vec_ec_unpack_eval2_local
#define unpack_eval4_local vec_ec_unpack_eval4_local
#define unpack_eval8_local vec_ec_unpack_eval8_local
#define unpack_fp2_2x4x1_local vec_ec_unpack_fp2_2x4x1_local
#define unpack_fp2_4x2x1_local vec_ec_unpack_fp2_4x2x1_local
#define unpack_point_fp4_local vec_ec_unpack_point_fp4_local
#define vec_3isog_strategy_stats_t vec_ec_vec_3isog_strategy_stats_t
#define xorshift64 vec_ec_xorshift64
/**
 * @file vec-ec-test.c
 * @brief Comparison test: vectorized EC ops vs scalar EC ops (RADIX-51 vs RADIX-64)
 *
 * This test compares the following vectorized functions against their scalar counterparts:
 *   - vec_3isog vs ec_eval_three
 *   - xMUL_2x4x1x1w vs xMULv2
 *   - xMUL_8x1x1x1w vs xMULv2
 *   - xMULv3_4x1x2x1w vs xMULv3
 *   - vxadd_2x4x1x1w vs xADD
 *   - ladder3pt_2x4x1x1w vs ec_ladder3pt
 *   - vec_biscalar_8x1w vs xDBLMUL
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <stdint.h>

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

// Vectorized implementation (RADIX-51)
#include <curve.h>
#include <fpx.h>

// ============================================================================
// Test Configuration
// ============================================================================

#define OMEGA_BITS      POWER_OF_2
#define BETA_BITS       THREEpF_bitlen

#define VEC_3ISOG_STRATEGY_LEN (POWER_OF_3 - 1)

#if POKE_TEST_LEVEL == 1
#ifndef STRATEGY3_VEC_AVAILABLE
#error "POKE lvl1 opt build requires STRATEGY3_VEC"
#endif

#endif
#ifdef STRATEGY3_VEC_STACK_BOUND
#define VEC_3ISOG_STRATEGY_STACK_BOUND STRATEGY3_VEC_STACK_BOUND
#else
#define VEC_3ISOG_STRATEGY_STACK_BOUND 16
#endif

#if POKE_TEST_LEVEL == 1
#define VEC_3ISOG_STRATEGY STRATEGY3_VEC
#else
#ifdef STRATEGY3_VEC_AVAILABLE
#define VEC_3ISOG_STRATEGY STRATEGY3_VEC
#else
#define VEC_3ISOG_STRATEGY STRATEGY3
#endif
#endif

typedef struct vec_3isog_strategy_stats_t {
    int consumed;
    int max_stack;
    int xtpl_steps;
    int batch8;
    int batch4;
    int batch2;
    int batch1;
} vec_3isog_strategy_stats_t;

static void
add_strategy_eval_batches(vec_3isog_strategy_stats_t *stats, int total_targets)
{
    stats->batch8 += total_targets / 8;
    total_targets %= 8;
    if (total_targets > 4) {
        stats->batch8++;
    } else if (total_targets > 0) {
        stats->batch4++;
    }
}

static const char *
check_vec_3isog_strategy_power_of_3_test(vec_3isog_strategy_stats_t *stats)
{
    int stack_index[POWER_OF_3];
    int index = 0;
    int npts = 0;
    int max_npts = 0;
    int ii = 0;
    int xtpl_steps = 0;

    memset(stats, 0, sizeof(*stats));

    for (int row = 1; row < POWER_OF_3; row++) {
        const int target = POWER_OF_3 - row;

        while (index < target) {
            if (npts >= POWER_OF_3) {
                return "stack overflow";
            }
            stack_index[npts++] = index;
            if (npts > max_npts) {
                max_npts = npts;
            }
            if (max_npts > VEC_3ISOG_STRATEGY_STACK_BOUND) {
                return "max depth bound failure";
            }
            if (ii >= VEC_3ISOG_STRATEGY_LEN) {
                return "strategy exhaustion";
            }

            const uint8_t m = (uint8_t)VEC_3ISOG_STRATEGY[ii++];
            if (m == 0) {
                return "zero step";
            }
            if (index + (int)m > target) {
                return "row overshoot";
            }
            index += (int)m;
            xtpl_steps += (int)m;
        }

        if (npts == 0) {
            return "pop underflow";
        }
        add_strategy_eval_batches(stats, npts + 6);
        index = stack_index[npts - 1];
        npts--;
    }
    add_strategy_eval_batches(stats, npts + 6);

    if (npts != 0) {
        return "non-empty final stack";
    }
    if (ii != VEC_3ISOG_STRATEGY_LEN || ii != POWER_OF_3 - 1) {
        return "consumed count mismatch";
    }

    stats->consumed = ii;
    stats->max_stack = max_npts;
    stats->xtpl_steps = xtpl_steps;
    return NULL;
}

// ============================================================================
// Utility Functions
// ============================================================================

static uint64_t
xorshift64(uint64_t *state)
{
    uint64_t x = *state;

    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    return x;
}

static int
cmp_point(const ec_point_t *a, const ec_point_t *b)
{
    int a_zero = fp2_is_zero(&a->x) && fp2_is_zero(&a->z);
    int b_zero = fp2_is_zero(&b->x) && fp2_is_zero(&b->z);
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

static int cmp_fp2_value(const fp2_t *a, const fp2_t *b)
{
    fp2_t diff;

    fp2_sub(&diff, a, b);
    return fp2_is_zero(&diff);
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
static void
generate_deterministic_scalar(digit_t *scalar, int nwords, uint64_t seed)
{
    uint64_t state = seed;

    for (int i = 0; i < nwords; i++) {
        scalar[i] = (digit_t)xorshift64(&state);
    }
}

/**
 * @brief Generate scalar with exactly actual_bits random low bits (rest zero)
 */
static void
generate_deterministic_scalar_with_actual_bits(digit_t *scalar, unsigned actual_bits, uint64_t seed)
{
    uint64_t state = seed;

    memset(scalar, 0, NWORDS_ORDER * sizeof(digit_t));
    if (actual_bits == 0) {
        return;
    }

    for (unsigned i = 0; i < (actual_bits >> 6); i++) {
        scalar[i] = (digit_t)xorshift64(&state);
    }

    if (actual_bits & 63u) {
        scalar[actual_bits >> 6] = (digit_t)xorshift64(&state);
    }

    if (actual_bits & 63u) {
        unsigned rem = actual_bits & 63u;
        scalar[actual_bits >> 6] &= (((digit_t)1u << rem) - 1u);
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
 * @brief Convert fp2_t to fp2_vec_t (RADIX-64 to RADIX-51 with Montgomery adjustment)
 */
static void fp2_64to51_local(fp2_vec_t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}



static void
pack_fp2_4x2x1_local(fp8_t *packed,
                     const fp2_vec_t *a0,
                     const fp2_vec_t *a1,
                     const fp2_vec_t *a2,
                     const fp2_vec_t *a3)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        packed->limb[i] = _SET(a0->im[i], a0->re[i],
                               a1->im[i], a1->re[i],
                               a2->im[i], a2->re[i],
                               a3->im[i], a3->re[i]);
    }
}

static void
unpack_fp2_4x2x1_local(fp2_vec_t *a0,
                       fp2_vec_t *a1,
                       fp2_vec_t *a2,
                       fp2_vec_t *a3,
                       const fp8_t *packed)
{
    get_channel_8x1w(a0->re, packed, 6);
    get_channel_8x1w(a0->im, packed, 7);
    get_channel_8x1w(a1->re, packed, 4);
    get_channel_8x1w(a1->im, packed, 5);
    get_channel_8x1w(a2->re, packed, 2);
    get_channel_8x1w(a2->im, packed, 3);
    get_channel_8x1w(a3->re, packed, 0);
    get_channel_8x1w(a3->im, packed, 1);
}

static void
pack_fp2_2x4x1_local(fp8_t *packed,
                     const fp2_vec_t *a0,
                     const fp2_vec_t *a1)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        packed->limb[i] = _SET(0, a1->im[i], 0, a1->re[i],
                               0, a0->im[i], 0, a0->re[i]);
    }
}

static void
unpack_fp2_2x4x1_local(fp2_vec_t *a0,
                       fp2_vec_t *a1,
                       const fp8_t *packed)
{
    get_channel_8x1w(a0->re, packed, 0);
    get_channel_8x1w(a0->im, packed, 2);
    get_channel_8x1w(a1->re, packed, 4);
    get_channel_8x1w(a1->im, packed, 6);
}

// ============================================================================
// Forward declarations for isog_chains functions
// ============================================================================

extern void ec_eval_three(ec_curve_t *image, const ec_isog_odd_t *phi,
                          ec_point_t *points, unsigned short length);

extern void AC_to_A24(ec_point_t *A24, const ec_curve_t *curve);
extern void A24_to_AC(ec_curve_t *curve, const ec_point_t *A24);

// ============================================================================
// Test 0: Conversion roundtrip test (ec64to51 -> ec51to64)
// ============================================================================

static int test_conversion_roundtrip(void)
{
    printf("  Testing conversion roundtrip (64->51->64)... ");

    ec_point_t orig = BASIS_EVEN.P;
    ec_point_51t tmp;
    ec_point_t recovered;

    // Convert to 51-bit
    ec64to51(&tmp, &orig);

    // Convert back to 64-bit
    ec51to64(&recovered, &tmp);

    // Compare
    if (!cmp_point(&orig, &recovered)) {
        printf("FAIL\n");
        print_point("  orig", &orig);
        print_point("  recovered", &recovered);
        return 0;
    }

    /* Adding k*p must preserve the exact canonical scalar representation.
     * Exercise zero, +/-1, nonzero coordinates, and uncarried input limbs. */
    for (unsigned sample = 0; sample < 4; sample++) {
        ec_point_51t base = { 0 };
        ec_point_t expected;
        if (sample == 3) {
            ec64to51(&base, &orig);
        } else {
            uint64_t *v[4] = { base.X.re, base.X.im, base.Z.re, base.Z.im };
            for (int c = 0; c < 4; c++) {
                if (sample == 2) {
                    memcpy(v[c], P51, sizeof(fp_vec_t));
                    v[c][0]--;
                } else {
                    v[c][0] = sample;
                }
            }
        }
        ec51to64(&expected, &base);
        for (unsigned k = 0; k <= 12; k++) {
            for (unsigned carried = 0; carried < 2; carried++) {
                tmp = base;
                uint64_t *v[4] = { tmp.X.re, tmp.X.im, tmp.Z.re, tmp.Z.im };
                for (int c = 0; c < 4; c++) {
                    uint64_t carry = 0;
                    for (int i = 0; i < FP51_LIMBS; i++) {
                        v[c][i] += k * P51[i] + carry;
                        if (carried) {
                            carry = v[c][i] >> FP51_RADIX;
                            v[c][i] &= FP51_MASK;
                        }
                    }
                }
                ec51to64(&recovered, &tmp);
                if (memcmp(&recovered, &expected, sizeof(recovered)) != 0) {
                    printf("FAIL (lazy conversion sample=%u k=%u carried=%u)\n",
                           sample, k, carried);
                    return 0;
                }
            }
        }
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
    ec_point_51t vec_P1, vec_P2, vec_P3, vec_P4;
    ec64to51(&vec_P1, &P1_orig);
    ec64to51(&vec_P2, &P2_orig);
    ec64to51(&vec_P3, &P3_orig);
    ec64to51(&vec_P4, &P4_orig);

    // Pack into vector format and unpack back - simulate what xMUL_4x does
    // We can't easily test pack/unpack directly without exposing internals
    // So we just verify conversion roundtrip works for all 4 points

    ec_point_t P1_rec, P2_rec, P3_rec, P4_rec;
    ec51to64(&P1_rec, &vec_P1);
    ec51to64(&P2_rec, &vec_P2);
    ec51to64(&P3_rec, &vec_P3);
    ec51to64(&P4_rec, &vec_P4);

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

static int test_fp2_4x2x1_mul_sanity(void)
{
    printf("  Testing fp2_mul_4x2x1w sanity... ");

    fp2_t a64[4], b64[4], scalar_out[4], vec_out64[4];
    fp2_copy(&a64[0], &BASIS_EVEN.P.x);
    fp2_copy(&a64[1], &BASIS_EVEN.Q.x);
    fp2_copy(&a64[2], &BASIS_C.P.x);
    fp2_copy(&a64[3], &BASIS_C.Q.x);
    fp2_copy(&b64[0], &BASIS_C.P.x);
    fp2_copy(&b64[1], &BASIS_C.Q.x);
    fp2_copy(&b64[2], &BASIS_EVEN.P.x);
    fp2_copy(&b64[3], &BASIS_EVEN.Q.x);

    fp2_vec_t a51[4], b51[4];
    for (int i = 0; i < 4; i++) {
        fp2_mul(&scalar_out[i], &a64[i], &b64[i]);
        fp2_64to51_local(&a51[i], &a64[i]);
        fp2_64to51_local(&b51[i], &b64[i]);
    }

    fp8_t va, vb, vr;
    pack_fp2_4x2x1_local(&va, &a51[0], &a51[1], &a51[2], &a51[3]);
    pack_fp2_4x2x1_local(&vb, &b51[0], &b51[1], &b51[2], &b51[3]);
    fp2_mul_4x2x1w(&vr, &va, &vb);

    fp2_vec_t out51[4];
    unpack_fp2_4x2x1_local(&out51[0], &out51[1], &out51[2], &out51[3], &vr);

    for (int i = 0; i < 4; i++) {
        fp2_51to64(&vec_out64[i], &out51[i]);
        if (!cmp_fp2_value(&scalar_out[i], &vec_out64[i])) {
            printf("FAIL (lane %d)\n", i);
            printf("    scalar re[0]=0x%016llx, vec re[0]=0x%016llx\n",
                   (unsigned long long)scalar_out[i].re[0],
                   (unsigned long long)vec_out64[i].re[0]);
            return 0;
        }
    }

    fp2_t one_minus_one;
    fp_set_one(&one_minus_one.re);
    fp_sub(&one_minus_one.im, (fp_t *)&ZERO, (fp_t *)&ONE);
    for (int i = 0; i < 4; i++) {
        fp2_copy(&a64[i], &one_minus_one);
        fp2_copy(&b64[i], &one_minus_one);
        fp2_mul(&scalar_out[i], &a64[i], &b64[i]);
        fp2_64to51_local(&a51[i], &a64[i]);
        fp2_64to51_local(&b51[i], &b64[i]);
    }

    pack_fp2_4x2x1_local(&va, &a51[0], &a51[1], &a51[2], &a51[3]);
    pack_fp2_4x2x1_local(&vb, &b51[0], &b51[1], &b51[2], &b51[3]);
    fp2_mul_4x2x1w(&vr, &va, &vb);
    unpack_fp2_4x2x1_local(&out51[0], &out51[1], &out51[2], &out51[3], &vr);

    for (int i = 0; i < 4; i++) {
        fp2_51to64(&vec_out64[i], &out51[i]);
        if (!cmp_fp2_value(&scalar_out[i], &vec_out64[i])) {
            printf("FAIL (carry-heavy lane %d)\n", i);
            return 0;
        }
    }

    printf("PASS\n");
    return 1;
}

static int test_fp2_4x2x1_sqr_sanity(void)
{
    printf("  Testing fp2_sqr_4x2x1w sanity... ");

    fp2_t a64[4], scalar_out[4], vec_out64[4];
    fp2_copy(&a64[0], &BASIS_EVEN.P.x);
    fp2_copy(&a64[1], &BASIS_EVEN.Q.x);
    fp2_copy(&a64[2], &BASIS_C.P.x);
    fp2_copy(&a64[3], &BASIS_C.Q.x);

    fp2_vec_t a51[4];
    for (int i = 0; i < 4; i++) {
        fp2_sqr(&scalar_out[i], &a64[i]);
        fp2_64to51_local(&a51[i], &a64[i]);
    }

    fp8_t va, vr;
    pack_fp2_4x2x1_local(&va, &a51[0], &a51[1], &a51[2], &a51[3]);
    fp2_sqr_4x2x1w(&vr, &va);

    fp2_vec_t out51[4];
    unpack_fp2_4x2x1_local(&out51[0], &out51[1], &out51[2], &out51[3], &vr);

    for (int i = 0; i < 4; i++) {
        fp2_51to64(&vec_out64[i], &out51[i]);
        if (!cmp_fp2_value(&scalar_out[i], &vec_out64[i])) {
            printf("FAIL (lane %d)\n", i);
            printf("    scalar im[0]=0x%016llx, vec im[0]=0x%016llx\n",
                   (unsigned long long)scalar_out[i].im[0],
                   (unsigned long long)vec_out64[i].im[0]);
            return 0;
        }
    }

    printf("PASS\n");
    return 1;
}

// ============================================================================
// Test 1: vec_3isog vs ec_eval_three
// ============================================================================

static int test_3isog_strategy_walker(void)
{
    printf("  Testing vec_3isog strategy walker invariants... ");

    vec_3isog_strategy_stats_t stats;
    const char *failure = check_vec_3isog_strategy_power_of_3_test(&stats);
    if (failure != NULL) {
        printf("FAIL (%s)\n", failure);
        return 0;
    }
    if (stats.consumed != POWER_OF_3 - 1 || stats.max_stack <= 0) {
        printf("FAIL (strategy walker stats consumed=%d max_stack=%d)\n",
               stats.consumed, stats.max_stack);
        return 0;
    }
#if POKE_TEST_LEVEL == 1
    const int eval_batches = stats.batch8 + stats.batch4;
    if (stats.xtpl_steps > 430 || eval_batches > 315 || stats.batch2 != 0 || stats.batch1 != 0 ||
        stats.max_stack > VEC_3ISOG_STRATEGY_STACK_BOUND) {
        printf("FAIL (strategy cost shape xtpl=%d max_stack=%d batches 8/4/2/1=%d/%d/%d/%d)\n",
#else
    const int eval_batches = stats.batch8 + stats.batch4 + stats.batch2 + stats.batch1;
    if (stats.xtpl_steps <= 0 || eval_batches <= 0 ||
        stats.max_stack > VEC_3ISOG_STRATEGY_STACK_BOUND) {
        printf("FAIL (strategy shape xtpl=%d max_stack=%d batches 8/4/2/1=%d/%d/%d/%d)\n",
#endif
               stats.xtpl_steps,
               stats.max_stack,
               stats.batch8,
               stats.batch4,
               stats.batch2,
               stats.batch1);
        return 0;
    }

    printf("PASS\n");
    return 1;
}

static void pack_point_fp4_local(fp4_t *packed, const ec_point_51t *point)
{
#if POKE_TEST_LEVEL == 1
    for (int i = 0; i < 5; i++) {
        packed->zmm[i] = _SET(
            (i + 5 < FP51_LIMBS ? point->X.im[i + 5] : 0), point->X.im[i],
            (i + 5 < FP51_LIMBS ? point->X.re[i + 5] : 0), point->X.re[i],
            (i + 5 < FP51_LIMBS ? point->Z.im[i + 5] : 0), point->Z.im[i],
            (i + 5 < FP51_LIMBS ? point->Z.re[i + 5] : 0), point->Z.re[i]);
#else
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        packed->zmm[i] = _SET(
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? point->X.im[i + FP51_PACKED_WORDS] : 0), point->X.im[i],
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? point->X.re[i + FP51_PACKED_WORDS] : 0), point->X.re[i],
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? point->Z.im[i + FP51_PACKED_WORDS] : 0), point->Z.im[i],
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? point->Z.re[i + FP51_PACKED_WORDS] : 0), point->Z.re[i]);
#endif
    }
}

static void pack_a24_fp4_local(fp4_t *packed, const ec_point_51t *a24)
{
#if POKE_TEST_LEVEL == 1
    for (int i = 0; i < 5; i++) {
        packed->zmm[i] = _SET(
            (i + 5 < FP51_LIMBS ? a24->Z.im[i + 5] : 0), a24->Z.im[i],
            (i + 5 < FP51_LIMBS ? a24->Z.re[i + 5] : 0), a24->Z.re[i],
            (i + 5 < FP51_LIMBS ? a24->X.im[i + 5] : 0), a24->X.im[i],
            (i + 5 < FP51_LIMBS ? a24->X.re[i + 5] : 0), a24->X.re[i]);
#else
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        packed->zmm[i] = _SET(
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? a24->Z.im[i + FP51_PACKED_WORDS] : 0), a24->Z.im[i],
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? a24->Z.re[i + FP51_PACKED_WORDS] : 0), a24->Z.re[i],
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? a24->X.im[i + FP51_PACKED_WORDS] : 0), a24->X.im[i],
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? a24->X.re[i + FP51_PACKED_WORDS] : 0), a24->X.re[i]);
#endif
    }
}

static void unpack_point_fp4_local(ec_point_51t *point, const fp4_t *packed)
{
    get_channel_4x2w(point->X.re, packed, 4);
    get_channel_4x2w(point->X.im, packed, 6);
    get_channel_4x2w(point->Z.re, packed, 0);
    get_channel_4x2w(point->Z.im, packed, 2);
}

static int cmp_point51_local(const ec_point_51t *a, const ec_point_51t *b)
{
    ec_point_t a64, b64;

    ec51to64(&a64, a);
    ec51to64(&b64, b);
    return cmp_point(&a64, &b64);
}

static void pack_eval8_local(vpoint_proj_t *packed, const ec_point_51t points[4])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        packed->X.re.limb[i] = _SET(points[0].X.re[i], points[1].X.re[i],
                                     points[2].X.re[i], points[3].X.re[i],
                                     0, 0, 0, 0);
        packed->X.im.limb[i] = _SET(points[0].X.im[i], points[1].X.im[i],
                                     points[2].X.im[i], points[3].X.im[i],
                                     0, 0, 0, 0);
        packed->Z.re.limb[i] = _SET(points[0].Z.re[i], points[1].Z.re[i],
                                     points[2].Z.re[i], points[3].Z.re[i],
                                     0, 0, 0, 0);
        packed->Z.im.limb[i] = _SET(points[0].Z.im[i], points[1].Z.im[i],
                                     points[2].Z.im[i], points[3].Z.im[i],
                                     0, 0, 0, 0);
    }
}

static void unpack_eval8_local(ec_point_51t points[4], const vpoint_proj_t *packed)
{
    for (int i = 0; i < 4; i++) {
        int lane = 7 - i;
        get_channel_8x1w(points[i].X.re, &packed->X.re, lane);
        get_channel_8x1w(points[i].X.im, &packed->X.im, lane);
        get_channel_8x1w(points[i].Z.re, &packed->Z.re, lane);
        get_channel_8x1w(points[i].Z.im, &packed->Z.im, lane);
    }
}

static void pack_eval4_local(vfp2_t *packed, const ec_point_51t points[4])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        packed->re.limb[i] = _SET(points[0].X.re[i], points[0].Z.re[i],
                                  points[1].X.re[i], points[1].Z.re[i],
                                  points[2].X.re[i], points[2].Z.re[i],
                                  points[3].X.re[i], points[3].Z.re[i]);
        packed->im.limb[i] = _SET(points[0].X.im[i], points[0].Z.im[i],
                                  points[1].X.im[i], points[1].Z.im[i],
                                  points[2].X.im[i], points[2].Z.im[i],
                                  points[3].X.im[i], points[3].Z.im[i]);
    }
}

static void unpack_eval4_local(ec_point_51t points[4], const vfp2_t *packed)
{
    for (int i = 0; i < 4; i++) {
        int x_lane = 7 - (2 * i);
        int z_lane = x_lane - 1;
        get_channel_8x1w(points[i].X.re, &packed->re, x_lane);
        get_channel_8x1w(points[i].X.im, &packed->im, x_lane);
        get_channel_8x1w(points[i].Z.re, &packed->re, z_lane);
        get_channel_8x1w(points[i].Z.im, &packed->im, z_lane);
    }
}

static void pack_eval2_local(fp8_t *packed, const ec_point_51t points[2])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        packed->limb[i] = _SET(points[0].X.im[i], points[0].X.re[i],
                               points[0].Z.im[i], points[0].Z.re[i],
                               points[1].X.im[i], points[1].X.re[i],
                               points[1].Z.im[i], points[1].Z.re[i]);
    }
}

static void unpack_eval2_local(ec_point_51t points[2], const fp8_t *packed)
{
    get_channel_8x1w(points[0].X.re, packed, 6);
    get_channel_8x1w(points[0].X.im, packed, 7);
    get_channel_8x1w(points[0].Z.re, packed, 4);
    get_channel_8x1w(points[0].Z.im, packed, 5);
    get_channel_8x1w(points[1].X.re, packed, 2);
    get_channel_8x1w(points[1].X.im, packed, 3);
    get_channel_8x1w(points[1].Z.re, packed, 0);
    get_channel_8x1w(points[1].Z.im, packed, 1);
}

static void pack_eval_coeffs_local(vfp2_t coeff8[2], vfp2_t *coeff4,
                                   fp8_t *coeff2, fp4_t *coeff1,
                                   const fp4_t *coeff1_0)
{
    fp_vec_t cf00, cf01, cf10, cf11;

    get_channel_4x2w(cf00, coeff1_0, 0);
    get_channel_4x2w(cf01, coeff1_0, 2);
    get_channel_4x2w(cf10, coeff1_0, 4);
    get_channel_4x2w(cf11, coeff1_0, 6);

    for (int i = 0; i < FP51_LIMBS; i++) {
        coeff8[0].re.limb[i] = VSET1(cf00[i]);
        coeff8[0].im.limb[i] = VSET1(cf01[i]);
        coeff8[1].re.limb[i] = VSET1(cf10[i]);
        coeff8[1].im.limb[i] = VSET1(cf11[i]);

        coeff4->re.limb[i] = _SET(cf00[i], cf10[i], cf00[i], cf10[i],
                                  cf00[i], cf10[i], cf00[i], cf10[i]);
        coeff4->im.limb[i] = _SET(cf01[i], cf11[i], cf01[i], cf11[i],
                                  cf01[i], cf11[i], cf01[i], cf11[i]);
        coeff2->limb[i] = _SET(cf01[i], cf00[i], cf11[i], cf10[i],
                               cf01[i], cf00[i], cf11[i], cf10[i]);
    }

#if POKE_TEST_LEVEL == 1
    for (int i = 0; i < 4; i++) {
        coeff1->zmm[i] = _SET(cf01[i + 5], cf01[i], cf00[i + 5], cf00[i],
                              cf11[i + 5], cf11[i], cf10[i + 5], cf10[i]);
    }
    coeff1->zmm[4] = _SET(0, cf01[4], 0, cf00[4], 0, cf11[4], 0, cf10[4]);
#else
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        const int hi = i + FP51_PACKED_WORDS;
        coeff1->zmm[i] = _SET((hi < FP51_LIMBS ? cf01[hi] : 0), cf01[i],
                              (hi < FP51_LIMBS ? cf00[hi] : 0), cf00[i],
                              (hi < FP51_LIMBS ? cf11[hi] : 0), cf11[i],
                              (hi < FP51_LIMBS ? cf10[hi] : 0), cf10[i]);
    }
#endif
}

static int test_3isog_lower_width_eval_kernels(void)
{
    printf("  Testing lower-width eval_3_isog kernels... ");

    ec_point_t A24_64;
    ec_point_51t a24_51, kernel_51;
    fp4_t c24_a24plus, kernel, coeff1_0, coeff1;
    vfp2_t coeff8[2], coeff4, eval4;
    fp8_t coeff2, eval2;
    vpoint_proj_t eval8;
    ec_point_51t points[4], oracle[4], got4[4], got2[2], got1;
    fp4_t eval1;

    AC_to_A24(&A24_64, &CURVE_E0);
    ec64to51(&a24_51, &A24_64);
    ec64to51(&kernel_51, &BASIS_THREE.P);
    pack_a24_fp4_local(&c24_a24plus, &a24_51);
    pack_point_fp4_local(&kernel, &kernel_51);
    get_3_isog_1x2x2x2w(&kernel, &c24_a24plus, &coeff1_0);

    ec64to51(&points[0], &BASIS_EVEN.P);
    ec64to51(&points[1], &BASIS_EVEN.Q);
    ec64to51(&points[2], &BASIS_C.P);
    ec64to51(&points[3], &BASIS_C.Q);
    pack_eval_coeffs_local(coeff8, &coeff4, &coeff2, &coeff1, &coeff1_0);

    pack_eval8_local(&eval8, points);
    eval_3_isog_8x1x1x1w(&eval8, coeff8);
    unpack_eval8_local(oracle, &eval8);

    pack_eval4_local(&eval4, points);
    eval_3_isog_4x2x1x1w(&eval4, &coeff4);
    unpack_eval4_local(got4, &eval4);

    pack_eval2_local(&eval2, points);
    eval_3_isog_2x2x2x1w(&eval2, &coeff2);
    unpack_eval2_local(got2, &eval2);

    pack_point_fp4_local(&eval1, &points[0]);
    eval_3_isog_1x2x2x2w(&eval1, &coeff1);
    unpack_point_fp4_local(&got1, &eval1);

    for (int i = 0; i < 4; i++) {
        if (!cmp_point51_local(&got4[i], &oracle[i])) {
            printf("FAIL (4-way point %d mismatch)\n", i);
            return 0;
        }
    }
    for (int i = 0; i < 2; i++) {
        if (!cmp_point51_local(&got2[i], &oracle[i])) {
            ec_point_t oracle64, got64;
            ec51to64(&oracle64, &oracle[i]);
            ec51to64(&got64, &got2[i]);
            printf("FAIL (2-way point %d mismatch)\n", i);
            print_point("  oracle", &oracle64);
            print_point("  got2", &got64);
            return 0;
        }
    }
    if (!cmp_point51_local(&got1, &oracle[0])) {
        printf("FAIL (1-way point mismatch)\n");
        return 0;
    }

#if POKE_TEST_LEVEL == 5
    /* Use raw Montgomery representatives near 2p and coefficients near 4p.
     * Compare each in-place layout with the scalar formula and check raw bounds. */
    for (int round = 0; round < 4; round++) {
        ec_point_t coeff64, expected[4];
        uint64_t *cf[4] = { kernel_51.X.re, kernel_51.X.im,
                             kernel_51.Z.re, kernel_51.Z.im };
        for (int part = 0; part < 4; part++) {
            memcpy(cf[part], P51_X4, sizeof(fp_vec_t));
            cf[part][0] -= 1 + round + part;
        }
        for (int lane = 0; lane < 4; lane++) {
            uint64_t *parts[4] = { points[lane].X.re, points[lane].X.im,
                                  points[lane].Z.re, points[lane].Z.im };
            for (int part = 0; part < 4; part++) {
                memcpy(parts[part], P51_X2, sizeof(fp_vec_t));
                parts[part][0] -= 1 + round + lane + part;
                if (round == part) memset(parts[part], 0, sizeof(fp_vec_t));
            }
        }
        pack_point_fp4_local(&coeff1_0, &kernel_51);
        pack_eval_coeffs_local(coeff8, &coeff4, &coeff2, &coeff1, &coeff1_0);
        ec51to64(&coeff64, &kernel_51); // (X,Z) holds (coeff1,coeff0).
        for (int lane = 0; lane < 4; lane++) {
            ec_point_t point;
            fp2_t u, v, sum, diff;
            ec51to64(&point, &points[lane]);
            fp2_add(&u, &point.x, &point.z);
            fp2_sub(&v, &point.x, &point.z);
            fp2_mul(&u, &u, &coeff64.z);
            fp2_mul(&v, &v, &coeff64.x);
            fp2_add(&sum, &u, &v);
            fp2_sub(&diff, &v, &u);
            fp2_sqr(&sum, &sum);
            fp2_sqr(&diff, &diff);
            fp2_mul(&expected[lane].x, &point.x, &sum);
            fp2_mul(&expected[lane].z, &point.z, &diff);
        }
        pack_eval8_local(&eval8, points);
        eval_3_isog_8x1x1x1w(&eval8, coeff8);
        unpack_eval8_local(oracle, &eval8);
        pack_eval4_local(&eval4, points);
        eval_3_isog_4x2x1x1w(&eval4, &coeff4);
        unpack_eval4_local(got4, &eval4);
        pack_eval2_local(&eval2, points);
        eval_3_isog_2x2x2x1w(&eval2, &coeff2);
        unpack_eval2_local(got2, &eval2);
        pack_point_fp4_local(&eval1, &points[0]);
        eval_3_isog_1x2x2x2w(&eval1, &coeff1);
        unpack_point_fp4_local(&got1, &eval1);
        for (int layout = 0; layout < 4; layout++) {
            const ec_point_51t *got = layout == 0 ? oracle : layout == 1 ? got4 : layout == 2 ? got2 : &got1;
            const int count = layout < 2 ? 4 : layout == 2 ? 2 : 1;
            for (int lane = 0; lane < count; lane++) {
                ec_point_t actual;
                const uint64_t *parts[4] = { got[lane].X.re, got[lane].X.im,
                                            got[lane].Z.re, got[lane].Z.im };
                for (int part = 0; part < 4; part++) {
                    int limb = FP51_LIMBS - 1;
                    while (limb > 0 && parts[part][limb] == P51_X2[limb]) limb--;
                    if (parts[part][limb] >= P51_X2[limb]) return 0;
                    for (limb = 0; limb < FP51_LIMBS; limb++) {
                        if (parts[part][limb] > FP51_MASK) return 0;
                    }
                }
                ec51to64(&actual, &got[lane]);
                if (!fp2_is_equal(&actual.x, &expected[lane].x) ||
                    !fp2_is_equal(&actual.z, &expected[lane].z)) {
                    printf("FAIL (eval boundary round %d layout %d lane %d)\n", round, layout, lane);
                    return 0;
                }
            }
        }
        uint64_t padding[8];
        memcpy(padding, &eval1.zmm[FP51_PACKED_WORDS - 1], sizeof(padding));
        if (padding[1] || padding[3] || padding[5] || padding[7]) return 0;
    }

#endif
    printf("PASS\n");
    return 1;
}

static int test_3isog(int round)
{
    printf("  Testing vec_3isog vs ec_eval_three... ");

    uint64_t seed = UINT64_C(0x3451a22f5f0d19c3) ^ (uint64_t)(round + 1);
    digit_t beta_scalar[NWORDS_ORDER] = {0};
    digit_t one_scalar[NWORDS_ORDER] = {1};
    generate_deterministic_scalar(beta_scalar, NWORDS_ORDER, seed);

    ec_isog_odd_t isog;
    isog.curve = CURVE_E0;
    isog.degree[0] = POWER_OF_3;
    for (int i = 1; i < P_LEN + M_LEN; i++) {
        isog.degree[i] = 0;
    }
    ec_set_zero(&isog.ker_minus);

    xDBLMUL(&isog.ker_plus, &BASIS_THREE.P, one_scalar,
            &BASIS_THREE.Q, beta_scalar, &BASIS_THREE.PmQ, &isog.curve);

    ec_point_t pts_template[6];
    ec_point_t scalar_pts[6];
    ec_point_t vector_pts_src[6];
    copy_ec_point(&pts_template[0], &BASIS_EVEN.P);
    copy_ec_point(&pts_template[1], &BASIS_EVEN.Q);
    copy_ec_point(&pts_template[2], &BASIS_EVEN.PmQ);
    copy_ec_point(&pts_template[3], &BASIS_C.P);
    copy_ec_point(&pts_template[4], &BASIS_C.Q);
    copy_ec_point(&pts_template[5], &BASIS_C.PmQ);
    for (int i = 0; i < 6; i++) {
        copy_ec_point(&scalar_pts[i], &pts_template[i]);
        copy_ec_point(&vector_pts_src[i], &pts_template[i]);
    }

    ec_curve_t EB_scalar;
    ec_eval_three(&EB_scalar, &isog, scalar_pts, 6);

    ec_point_51t K_vec;
    ec64to51(&K_vec, &isog.ker_plus);

    ec_point_t A24_64;
    AC_to_A24(&A24_64, &isog.curve);
    ec_point_51t A24_vec;
    ec64to51(&A24_vec, &A24_64);

    ec_point_51t vec_pts[6];
    for (int i = 0; i < 6; i++) {
        ec64to51(&vec_pts[i], &vector_pts_src[i]);
    }

    ec_point_51t K_strategy = K_vec;
    ec_point_51t A24_strategy = A24_vec;
    ec_point_51t strategy_pts[6];
    for (int i = 0; i < 6; i++) {
        strategy_pts[i] = vec_pts[i];
    }

    vec_3isog_strategy(&K_strategy, &A24_strategy, strategy_pts, 6, POWER_OF_3);
    vec_3isog(&K_vec, &A24_vec, vec_pts, POWER_OF_3);

    ec_point_t vec_result[6];
    ec_point_t strategy_result[6];
    for (int i = 0; i < 6; i++) {
        ec51to64(&vec_result[i], &vec_pts[i]);
        ec51to64(&strategy_result[i], &strategy_pts[i]);
    }

    int pass = 1;
    for (int i = 0; i < 6; i++) {
        if (pass && !cmp_point(&scalar_pts[i], &vec_result[i])) {
            printf("FAIL (point %d mismatch)\n", i);
            print_point("  scalar", &scalar_pts[i]);
            print_point("  vector", &vec_result[i]);
            pass = 0;
            break;
        }
    }

    for (int i = 0; pass && i < 6; i++) {
        if (!cmp_point(&scalar_pts[i], &strategy_result[i])) {
            printf("FAIL (strategy point %d mismatch)\n", i);
            print_point("  scalar", &scalar_pts[i]);
            print_point("  strategy", &strategy_result[i]);
            pass = 0;
            break;
        }
    }

    if (pass) {
        ec_point_t vec_a24, strategy_a24;
        ec51to64(&vec_a24, &A24_vec);
        ec51to64(&strategy_a24, &A24_strategy);
        if (!cmp_point(&vec_a24, &strategy_a24)) {
            printf("FAIL (strategy A24 mismatch)\n");
            print_point("  vector A24", &vec_a24);
            print_point("  strategy A24", &strategy_a24);
            pass = 0;
        }
    }

    if (pass) {
        ec_point_t scalar_three_pts[3];
        ec_point_t strategy_three_result[3];
        ec_curve_t EB_three_scalar;
        ec_point_51t K_three_strategy;
        ec_point_51t A24_three_strategy;
        ec_point_51t strategy_three_pts[3];

        ec64to51(&K_three_strategy, &isog.ker_plus);
        ec64to51(&A24_three_strategy, &A24_64);
        for (int i = 0; i < 3; i++) {
            copy_ec_point(&scalar_three_pts[i], &pts_template[i]);
            ec64to51(&strategy_three_pts[i], &pts_template[i]);
        }

        ec_eval_three(&EB_three_scalar, &isog, scalar_three_pts, 3);
        vec_3isog_strategy(&K_three_strategy, &A24_three_strategy,
                           strategy_three_pts, 3, POWER_OF_3);

        for (int i = 0; i < 3; i++) {
            ec51to64(&strategy_three_result[i], &strategy_three_pts[i]);
            if (!cmp_point(&scalar_three_pts[i], &strategy_three_result[i])) {
                printf("FAIL (strategy 3-point point %d mismatch)\n", i);
                print_point("  scalar", &scalar_three_pts[i]);
                print_point("  strategy", &strategy_three_result[i]);
                pass = 0;
                break;
            }
        }
    }

    if (pass) {
        printf("PASS\n");
    }
    return pass;
}
static int test_xMUL_2x4x1x1w(int round)
{
    printf("  Testing xMUL_2x4x1x1w vs xMULv2...\n");

    uint64_t seed_w0 = UINT64_C(0xb893164a2d7c51e9) ^ (uint64_t)(round + 1);
    uint64_t seed_w1 = UINT64_C(0x4dc21f9708ab36f5) ^ (uint64_t)(round + 1);
    digit_t scalar0[NWORDS_ORDER] = {0};
    digit_t scalar1[NWORDS_ORDER] = {0};
    unsigned bits0 = (unsigned)((round * 37) % (OMEGA_BITS + 1));
    unsigned bits1 = (unsigned)((round * 53 + 17) % (OMEGA_BITS + 1));

    generate_deterministic_scalar_with_actual_bits(scalar0, bits0, seed_w0);
    generate_deterministic_scalar_with_actual_bits(scalar1, bits1, seed_w1);

    ec_curve_t curve0 = CURVE_E0;
    ec_curve_t curve1 = CURVE_E0;
    ec_point_t A24_0, A24_1;
    ec_curve_normalize_A24(&curve0);
    ec_curve_normalize_A24(&curve1);
    AC_to_A24(&A24_0, &curve0);
    AC_to_A24(&A24_1, &curve1);

    ec_point_t scalar_in0, scalar_in1;
    copy_ec_point(&scalar_in0, &BASIS_EVEN.P);
    copy_ec_point(&scalar_in1, &BASIS_EVEN.Q);

    ec_point_t scalar_R0, scalar_R1;
    xMULv2(&scalar_R0, &scalar_in0, scalar0, OMEGA_BITS, &A24_0);
    xMULv2(&scalar_R1, &scalar_in1, scalar1, OMEGA_BITS, &A24_1);

    ec_point_51t vec_P0, vec_P1;
    ec_point_51t vec_R0, vec_R1;
    fp2_vec_t A0_51, A1_51;

    ec64to51(&vec_P0, &scalar_in0);
    ec64to51(&vec_P1, &scalar_in1);
    fp2_64to51_local(&A0_51, &curve0.A);
    fp2_64to51_local(&A1_51, &curve1.A);

    xMUL_2x4x1x1w(&vec_R0, &vec_R1,
                  &vec_P0, &vec_P1,
                  scalar0, scalar1, OMEGA_BITS,
                  &A0_51, &A1_51);

    ec_point_t vec_result0, vec_result1;
    ec51to64(&vec_result0, &vec_R0);
    ec51to64(&vec_result1, &vec_R1);

    int pass0 = cmp_point(&scalar_R0, &vec_result0);
    int pass1 = cmp_point(&scalar_R1, &vec_result1);

    printf("    Lane0 ([k0]P0): %s\n", pass0 ? "PASS" : "FAIL");
    printf("    Lane1 ([k1]P1): %s\n", pass1 ? "PASS" : "FAIL");

    if (!pass0) {
        print_point("    scalar lane0", &scalar_R0);
        print_point("    vector lane0", &vec_result0);
    }
    if (!pass1) {
        print_point("    scalar lane1", &scalar_R1);
        print_point("    vector lane1", &vec_result1);
    }

    int pass = pass0 && pass1;
    printf("  xMUL_2x4x1x1w overall: %s\n", pass ? "PASS" : "FAIL");
    return pass;
}

static int test_xMUL_8x1x1x1w(int round)
{
    printf("  Testing xMUL_8x1x1x1w vs xMULv2...\n");

    ec_curve_t curve = CURVE_E0;
    ec_point_t A24;
    ec_point_t scalar_in[8];
    ec_point_t scalar_out[8];
    ec_point_51t vec_in[8];
    ec_point_51t vec_out[8];
    fp2_vec_t A24plus[8];
    fp2_vec_t C24[8];
#if POKE_TEST_LEVEL == 1
    digit_t scalar[8][7];
#else
    digit_t scalar[8][NWORDS_ORDER];
#endif
    int pass = 1;

    AC_to_A24(&A24, &curve);

    copy_ec_point(&scalar_in[0], &BASIS_EVEN.P);
    copy_ec_point(&scalar_in[1], &BASIS_EVEN.Q);
    copy_ec_point(&scalar_in[2], &BASIS_EVEN.PmQ);
    copy_ec_point(&scalar_in[3], &BASIS_C.P);
    copy_ec_point(&scalar_in[4], &BASIS_C.Q);
    copy_ec_point(&scalar_in[5], &BASIS_C.PmQ);
    copy_ec_point(&scalar_in[6], &BASIS_EVEN.P);
    copy_ec_point(&scalar_in[7], &BASIS_C.Q);

    for (int lane = 0; lane < 8; lane++) {
        const unsigned bits = (unsigned)((round * 41 + lane * 29) % (OMEGA_BITS + 1));
        const uint64_t seed = UINT64_C(0xc42ef6a35b91d70f) ^
                              (uint64_t)((round + 1) * 31 + lane);

        generate_deterministic_scalar_with_actual_bits(scalar[lane], bits, seed);
        xMULv2(&scalar_out[lane], &scalar_in[lane], scalar[lane], OMEGA_BITS, &A24);

        ec64to51(&vec_in[lane], &scalar_in[lane]);
        fp2_64to51_local(&A24plus[lane], &A24.x);
        fp2_64to51_local(&C24[lane], &A24.z);
    }

    xMUL_8x1x1x1w(vec_out, vec_in, scalar, OMEGA_BITS, A24plus, C24);

    for (int lane = 0; lane < 8; lane++) {
        ec_point_t vec_result;

        ec51to64(&vec_result, &vec_out[lane]);
        if (!cmp_point(&scalar_out[lane], &vec_result)) {
            printf("    Lane%d ([k%d]P%d): FAIL\n", lane, lane, lane);
            print_point("    scalar", &scalar_out[lane]);
            print_point("    vector", &vec_result);
            pass = 0;
        } else {
            printf("    Lane%d ([k%d]P%d): PASS\n", lane, lane, lane);
        }
    }

    printf("  xMUL_8x1x1x1w overall: %s\n", pass ? "PASS" : "FAIL");
    return pass;
}

static int test_xMULv3_4x1x2x1w(int round)
{
#if POKE_TEST_LEVEL == 1
    enum { XMULV3_BITS = 64 * 7 };
#else
    enum {
        XMULV3_BITS = OMEGA_BITS,
        XMULV3_WORDS = (OMEGA_BITS + 63) / 64
    };
#endif
    printf("  Testing xMULv3_4x1x2x1w vs xMULv3...\n");

    uint64_t seed_w = UINT64_C(0x7e11c0d97a42f531) ^ (uint64_t)(round + 1);
    uint64_t seed_winv = UINT64_C(0x5a88f91de063b72d) ^ (uint64_t)(round + 1);
    digit_t omega_scalar[NWORDS_ORDER] = {0};
    digit_t omega_inv_scalar[NWORDS_ORDER] = {0};
    generate_deterministic_scalar_with_actual_bits(omega_scalar, OMEGA_BITS, seed_w);
    generate_deterministic_scalar_with_actual_bits(omega_inv_scalar, OMEGA_BITS, seed_winv);

    ec_curve_t curve = CURVE_E0;
    ec_point_t A24;
    AC_to_A24(&A24, &curve);

    ec_point_t scalar_in[4];
    copy_ec_point(&scalar_in[0], &BASIS_EVEN.P);
    copy_ec_point(&scalar_in[1], &BASIS_EVEN.Q);
    copy_ec_point(&scalar_in[2], &BASIS_EVEN.P);
    copy_ec_point(&scalar_in[3], &BASIS_EVEN.Q);

    ec_point_t scalar_k[4];
    ec_point_t scalar_k1[4];
    for (int lane = 0; lane < 4; lane++) {
        const digit_t *lane_scalar = (lane == 0 || lane == 2) ? omega_scalar : omega_inv_scalar;
#if POKE_TEST_LEVEL == 1
        xMULv3(&scalar_k[lane], &scalar_k1[lane], &scalar_in[lane], lane_scalar, 7, &curve);
#else
        xMULv3(&scalar_k[lane], &scalar_k1[lane], &scalar_in[lane],
               lane_scalar, XMULV3_WORDS, &curve);
#endif
    }

    ec_point_51t vec_in[4];
    ec_point_51t vec_k[4];
    ec_point_51t vec_k1[4];
    for (int lane = 0; lane < 4; lane++) {
        ec64to51(&vec_in[lane], &scalar_in[lane]);
    }

    fp2_vec_t A24_51, C24_51;
    fp2_64to51_local(&A24_51, &A24.x);
    fp2_64to51_local(&C24_51, &A24.z);

    xMULv3_4x1x2x1w(&vec_k[0], &vec_k[1], &vec_k[2], &vec_k[3],
                    &vec_k1[0], &vec_k1[1], &vec_k1[2], &vec_k1[3],
                    &vec_in[0], &vec_in[1], &vec_in[2], &vec_in[3],
                    omega_scalar, omega_inv_scalar, XMULV3_BITS,
                    &A24_51, &A24_51, &C24_51, &C24_51);

    int pass = 1;
    for (int lane = 0; lane < 4; lane++) {
        ec_point_t vec_k64;
        ec_point_t vec_k1_64;
        int pass_k;
        int pass_k1;

        ec51to64(&vec_k64, &vec_k[lane]);
        ec51to64(&vec_k1_64, &vec_k1[lane]);
        pass_k = cmp_point(&scalar_k[lane], &vec_k64);
        pass_k1 = cmp_point(&scalar_k1[lane], &vec_k1_64);

        printf("    Lane%d ([s]P): %s, ([s+1]P): %s\n",
               lane,
               pass_k ? "PASS" : "FAIL",
               pass_k1 ? "PASS" : "FAIL");

        if (!pass_k || !pass_k1) {
            pass = 0;
            print_point("    scalar [s]P", &scalar_k[lane]);
            print_point("    vector [s]P", &vec_k64);
            print_point("    scalar [s+1]P", &scalar_k1[lane]);
            print_point("    vector [s+1]P", &vec_k1_64);
#if POKE_TEST_LEVEL == 5
        }
    }

    /* Bits above kbits must not enter either ladder result. */
    if (round == 0) {
        const unsigned lengths[] = {0, 1, 63, 64, 65, OMEGA_BITS,
                                        64 * NWORDS_ORDER, 64 * NWORDS_ORDER + 1};
        for (unsigned t = 0; t < sizeof(lengths) / sizeof(lengths[0]); t++) {
            const unsigned bits = lengths[t];
            digit_t masked[NWORDS_ORDER] = {0};
            digit_t dirty[NWORDS_ORDER] = {0};
            if (bits >= 64 * NWORDS_ORDER) {
                memset(masked, 0xff, sizeof(masked));
            } else if (bits != 0) {
                masked[0] = 1;
            }
            memcpy(dirty, masked, sizeof(dirty));
            if (bits < 64 * NWORDS_ORDER) {
                dirty[bits / 64] |= (digit_t)1 << (bits % 64);
            }
            xMULv3_4x1x2x1w(&vec_k[0], &vec_k[1], &vec_k[2], &vec_k[3],
                            &vec_k1[0], &vec_k1[1], &vec_k1[2], &vec_k1[3],
                            &vec_in[0], &vec_in[1], &vec_in[2], &vec_in[3],
                            dirty, dirty, bits, &A24_51, &A24_51, &C24_51, &C24_51);
            for (int lane = 0; lane < 4; lane++) {
                ec_point_t got, next;
                xMULv3(&scalar_k[lane], &scalar_k1[lane], &scalar_in[lane],
                       masked, NWORDS_ORDER, &curve);
                ec51to64(&got, &vec_k[lane]);
                ec51to64(&next, &vec_k1[lane]);
                if (!cmp_point(&scalar_k[lane], &got) ||
                    !cmp_point(&scalar_k1[lane], &next)) {
                    printf("    kbits=%u lane=%d ignored-tail: FAIL\n", bits, lane);
                    pass = 0;
                }
            }
            memcpy(vec_k, vec_in, sizeof(vec_k));
            xMUL_4x1x2x1w(&vec_k[0], &vec_k[1], &vec_k[2], &vec_k[3],
        (const digit_t *const[]){dirty, dirty, dirty, dirty}, bits,
        (const fp2_vec_t *const[]){&A24_51, &A24_51, &A24_51, &A24_51},
        (const fp2_vec_t *const[]){&C24_51, &C24_51, &C24_51, &C24_51});
            for (int lane = 0; lane < 4; lane++) {
                ec_point_t got;
                ec51to64(&got, &vec_k[lane]);
                if (!cmp_point(&scalar_k[lane], &got)) pass = 0;
            }
#endif
        }
    }

    printf("  xMULv3_4x1x2x1w overall: %s\n", pass ? "PASS" : "FAIL");
    return pass;
}

static int test_lift_point_from_y_and_next_4x2x1w(int round)
{
    printf("  Testing lift_point_from_y_and_next_4x2x1w vs scalar recovery...\n");

    ec_curve_t curve = CURVE_E0;
    ec_point_t base_x[4];
    jac_point_t base[4];
    ec_point_t xS[4], xSp[4];
    jac_point_t scalar_S[4], got_S[4];
    digit_t scalar1[NWORDS_ORDER] = {0};
    digit_t scalar2[NWORDS_ORDER] = {0};

    scalar1[0] = (digit_t)(7 + round);
    scalar2[0] = (digit_t)(13 + 2 * round);

    copy_ec_point(&base_x[0], &BASIS_EVEN.P);
    copy_ec_point(&base_x[1], &BASIS_EVEN.Q);
    copy_ec_point(&base_x[2], &BASIS_EVEN.P);
    copy_ec_point(&base_x[3], &BASIS_EVEN.Q);

    for (int lane = 0; lane < 4; lane++) {
        const digit_t *lane_scalar = (lane == 0 || lane == 2) ? scalar1 : scalar2;
        lift_point(&base[lane], &base_x[lane], &curve);
        xMULv3(&xS[lane], &xSp[lane], &base_x[lane], lane_scalar, NWORDS_ORDER, &curve);
        lift_point_from_y_and_next(&scalar_S[lane],
                                   &base[lane].x,
                                   &base[lane].y,
                                   &xS[lane],
                                   &xSp[lane],
                                   &curve);
    }

    fp2_vec_t xP51[4], yP51[4], xS51[4], zS51[4], xSp51[4], zSp51[4], A51[4];
    for (int lane = 0; lane < 4; lane++) {
        fp2_64to51_local(&xP51[lane], &base[lane].x);
        fp2_64to51_local(&yP51[lane], &base[lane].y);
        fp2_64to51_local(&xS51[lane], &xS[lane].x);
        fp2_64to51_local(&zS51[lane], &xS[lane].z);
        fp2_64to51_local(&xSp51[lane], &xSp[lane].x);
        fp2_64to51_local(&zSp51[lane], &xSp[lane].z);
        fp2_64to51_local(&A51[lane], &curve.A);
    }

    fp8_t xP4, yP4, xS4, zS4, xSp4, zSp4, A4;
    fp8_t SX4, SY4, SZ4;
    fp2_vec_t SX51[4], SY51[4], SZ51[4];
    pack_fp2_4x2x1_local(&xP4, &xP51[0], &xP51[1], &xP51[2], &xP51[3]);
    pack_fp2_4x2x1_local(&yP4, &yP51[0], &yP51[1], &yP51[2], &yP51[3]);
    pack_fp2_4x2x1_local(&xS4, &xS51[0], &xS51[1], &xS51[2], &xS51[3]);
    pack_fp2_4x2x1_local(&zS4, &zS51[0], &zS51[1], &zS51[2], &zS51[3]);
    pack_fp2_4x2x1_local(&xSp4, &xSp51[0], &xSp51[1], &xSp51[2], &xSp51[3]);
    pack_fp2_4x2x1_local(&zSp4, &zSp51[0], &zSp51[1], &zSp51[2], &zSp51[3]);
    pack_fp2_4x2x1_local(&A4, &A51[0], &A51[1], &A51[2], &A51[3]);

    lift_point_from_y_and_next_4x2x1w(&SX4, &SY4, &SZ4,
                                      &xP4, &yP4,
                                      &xS4, &zS4,
                                      &xSp4, &zSp4,
                                      &A4);

    unpack_fp2_4x2x1_local(&SX51[0], &SX51[1], &SX51[2], &SX51[3], &SX4);
    unpack_fp2_4x2x1_local(&SY51[0], &SY51[1], &SY51[2], &SY51[3], &SY4);
    unpack_fp2_4x2x1_local(&SZ51[0], &SZ51[1], &SZ51[2], &SZ51[3], &SZ4);

    int pass = 1;
    for (int lane = 0; lane < 4; lane++) {
        fp2_51to64(&got_S[lane].x, &SX51[lane]);
        fp2_51to64(&got_S[lane].y, &SY51[lane]);
        fp2_51to64(&got_S[lane].z, &SZ51[lane]);
        if (!is_jac_equal(&got_S[lane], &scalar_S[lane])) {
            printf("    Lane%d recovery: FAIL\n", lane);
            pass = 0;
        } else {
            printf("    Lane%d recovery: PASS\n", lane);
        }
    }

    printf("  lift_point_from_y_and_next_4x2x1w overall: %s\n", pass ? "PASS" : "FAIL");
    return pass;
}

static void affine_x_from_projective(fp2_t *x, const ec_point_t *P)
{
    fp2_t iz;

    fp2_copy(&iz, &P->z);
    fp2_inv(&iz);
    fp2_mul(x, &P->x, &iz);
}

static void recover_y_affine_rhs(fp2_t *y, const fp2_t *x, const fp2_t *A)
{
    fp2_t x2, x3;

    fp2_sqr(&x2, x);
    fp2_mul(y, &x2, A);
    fp2_add(y, y, x);
    fp2_mul(&x3, &x2, x);
    fp2_add(y, y, &x3);
    fp2_sqrt(y);
}

static void recover_y_from_p_and_pmQ_scalar(fp2_t *yQ,
                                            const fp2_t *xP,
                                            const fp2_t *inv_2yP,
                                            const fp2_t *xQ,
                                            const fp2_t *xPmQ,
                                            const fp2_t *A)
{
    fp2_t v1, v2, v3, v4;

    fp2_add(&v2, xQ, xP);
    fp2_sub(&v3, xQ, xP);
    fp2_sqr(&v3, &v3);
    fp2_mul(&v3, &v3, xPmQ);

    fp2_add(&v1, A, A);
    fp2_add(&v2, &v2, &v1);
    fp2_mul(&v4, xP, xQ);
    fp2_set_one(yQ);
    fp2_add(&v4, &v4, yQ);
    fp2_mul(&v2, &v2, &v4);
    fp2_sub(&v2, &v2, &v1);
    fp2_sub(yQ, &v3, &v2);
    fp2_mul(yQ, yQ, inv_2yP);
}

static void prepare_basis_recovery_lane(fp2_t *xP,
                                        fp2_t *inv_2yP,
                                        fp2_t *xQ,
                                        fp2_t *xPmQ,
                                        fp2_t *A,
                                        fp2_t *expected_yQ,
                                        const ec_basis_t *basis,
                                        const ec_curve_t *curve)
{
    fp2_t inv_2yP_work, yP;

    affine_x_from_projective(xP, &basis->P);
    affine_x_from_projective(xQ, &basis->Q);
    affine_x_from_projective(xPmQ, &basis->PmQ);

    fp2_copy(&inv_2yP_work, &curve->C);
    fp2_inv(&inv_2yP_work);
    fp2_mul(A, &curve->A, &inv_2yP_work);

    recover_y_affine_rhs(&yP, xP, A);
    fp2_add(inv_2yP, &yP, &yP);
    fp2_inv(inv_2yP);

    recover_y_from_p_and_pmQ_scalar(expected_yQ, xP, inv_2yP, xQ, xPmQ, A);
}

static int test_recover_y_from_p_and_pmQ_2x4x1w(int round)
{
    printf("  Testing recover_y_from_p_and_pmQ_2x4x1w vs scalar affine recovery...\n");

    ec_curve_t curve[2];
    ec_basis_t basis[2];
    fp2_t xP[2], inv_2yP[2], xQ[2], xPmQ[2], A[2], expected_yQ[2];
    fp2_vec_t xP51[2], inv_2yP51[2], xQ51[2], xPmQ51[2], A51[2];
    fp2_vec_t got51[2];
    fp8_t vxP, vinv_2yP, vxQ, vxPmQ, vA, vyQ;

    (void)round;
    curve[0] = CURVE_E0;
    copy_ec_basis(&basis[0], &BASIS_EVEN);

    ec_curve_init(&curve[1]);
    fp2_set_small(&curve[1].A, 6);
    fp2_set_one(&curve[1].C);
    ec_curve_normalize_A24(&curve[1]);
    ec_curve_to_basis_2(&basis[1], &curve[1], TORSION_PLUS_EVEN_POWER);

    for (int lane = 0; lane < 2; lane++) {
        prepare_basis_recovery_lane(&xP[lane],
                                    &inv_2yP[lane],
                                    &xQ[lane],
                                    &xPmQ[lane],
                                    &A[lane],
                                    &expected_yQ[lane],
                                    &basis[lane],
                                    &curve[lane]);
        fp2_64to51_local(&xP51[lane], &xP[lane]);
        fp2_64to51_local(&inv_2yP51[lane], &inv_2yP[lane]);
        fp2_64to51_local(&xQ51[lane], &xQ[lane]);
        fp2_64to51_local(&xPmQ51[lane], &xPmQ[lane]);
        fp2_64to51_local(&A51[lane], &A[lane]);
    }

    pack_fp2_2x4x1_local(&vxP, &xP51[0], &xP51[1]);
    pack_fp2_2x4x1_local(&vinv_2yP, &inv_2yP51[0], &inv_2yP51[1]);
    pack_fp2_2x4x1_local(&vxQ, &xQ51[0], &xQ51[1]);
    pack_fp2_2x4x1_local(&vxPmQ, &xPmQ51[0], &xPmQ51[1]);
    pack_fp2_2x4x1_local(&vA, &A51[0], &A51[1]);

    int pass = 1;
    for (int lifted = 0; lifted < 2; lifted++) {
        for (int alias = 0; alias < 6; alias++) {
            fp8_t input[5] = { vxP, vinv_2yP, vxQ, vxPmQ, vA }, prime;
            fp8_t *out = alias ? &input[alias - 1] : &vyQ;

            for (int i = 0; i < FP51_LIMBS; i++) {
                prime.limb[i] = VSET(0, P51[i], 0, P51[i], 0, P51[i], 0, P51[i]);
            }
            for (int j = 0; j < 5; j++) {
                fp_condsub_8x1w(&input[j], &input[j], P51);
                if (lifted) mp_add8x1w(&input[j], &input[j], &prime);
            }
            recover_y_from_p_and_pmQ_2x4x1w(out, &input[0], &input[1], &input[2], &input[3], &input[4]);
            unpack_fp2_2x4x1_local(&got51[0], &got51[1], out);
            for (int lane = 0; lane < 2; lane++) {
                fp2_t got64;

                fp2_51to64(&got64, &got51[lane]);
                if (!fp2_is_equal(&got64, &expected_yQ[lane])) {
                    printf("    Recovery mismatch: lift=%d alias=%d lane=%d\n", lifted, alias, lane);
                    pass = 0;
                }
            }
            uint64_t limb[FP51_LIMBS][8];
            for (int i = 0; i < FP51_LIMBS; i++) memcpy(limb[i], &out->limb[i], sizeof(limb[i]));
            for (int lane = 0; lane < 8; lane++) {
                for (int i = 0; i < FP51_LIMBS; i++) {
                    if (limb[i][lane] > FP51_MASK || ((lane & 1) && limb[i][lane])) pass = 0;
                }
                if (!(lane & 1)) {
                    int i = FP51_LIMBS - 1;
                    while (i > 0 && limb[i][lane] == P51_X2[i]) i--;
                    if (limb[i][lane] >= P51_X2[i]) pass = 0;
                }
            }
        }
    }

    printf("  recover_y_from_p_and_pmQ_2x4x1w overall: %s\n", pass ? "PASS" : "FAIL");
    return pass;
}

// ============================================================================
// Test 3: vxadd_2x4x1x1w vs xADD
// ============================================================================

static int test_vxadd_2x(int round)
{
    (void)round;
    printf("  Testing vxadd_2x4x1x1w vs xADD... ");

    ec_point_t template_pts[6];
    copy_ec_point(&template_pts[0], &BASIS_EVEN.P);
    copy_ec_point(&template_pts[1], &BASIS_EVEN.Q);
    copy_ec_point(&template_pts[2], &BASIS_EVEN.PmQ);
    copy_ec_point(&template_pts[3], &BASIS_C.P);
    copy_ec_point(&template_pts[4], &BASIS_C.Q);
    copy_ec_point(&template_pts[5], &BASIS_C.PmQ);

    ec_point_t scalar_pts[6];
    ec_point_t vector_pts[6];
    for (int i = 0; i < 6; i++) {
        copy_ec_point(&scalar_pts[i], &template_pts[i]);
        copy_ec_point(&vector_pts[i], &template_pts[i]);
    }

    ec_point_t scalar_R1, scalar_R2;
    xADD(&scalar_R1, &scalar_pts[0], &scalar_pts[1], &scalar_pts[2]);
    xADD(&scalar_R2, &scalar_pts[3], &scalar_pts[4], &scalar_pts[5]);

    ec_point_51t vec_P1, vec_Q1, vec_PQ1;
    ec_point_51t vec_P2, vec_Q2, vec_PQ2;
    ec_point_51t vec_R1, vec_R2;

    ec64to51(&vec_P1, &vector_pts[0]);
    ec64to51(&vec_Q1, &vector_pts[1]);
    ec64to51(&vec_PQ1, &vector_pts[2]);
    ec64to51(&vec_P2, &vector_pts[3]);
    ec64to51(&vec_Q2, &vector_pts[4]);
    ec64to51(&vec_PQ2, &vector_pts[5]);

    vxadd_2x4x1x1w(&vec_R1, &vec_R2, &vec_P1, &vec_Q1, &vec_PQ1,
                   &vec_P2, &vec_Q2, &vec_PQ2);

    ec_point_t vec_result1, vec_result2;
    ec51to64(&vec_result1, &vec_R1);
    ec51to64(&vec_result2, &vec_R2);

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
#if POKE_TEST_LEVEL == 1
// Test 3b: 4x2x1x1w xADD/xDBL kernels vs scalar formulas
// ============================================================================

static int test_xadd_4x2x1x1w(int round)
{
    ec_point_t scalar[4], input_p[4], input_q[4], input_d[4], vector[4];
    const ec_point_t AC = { CURVE_E0.A, CURVE_E0.C };
    ec_point_51t p51[4], q51[4], d51[4], r51[4];
    vfp2_t p, q, d, r;
    int pass = 1;

    (void)round;
    input_p[0] = BASIS_EVEN.P; input_q[0] = BASIS_EVEN.Q; input_d[0] = BASIS_EVEN.PmQ;
    input_p[1] = BASIS_C.P;    input_q[1] = BASIS_C.Q;    input_d[1] = BASIS_C.PmQ;
    xDBL(&input_p[2], &BASIS_EVEN.P, &AC);
    xDBL(&input_q[2], &BASIS_EVEN.Q, &AC);
    xDBL(&input_d[2], &BASIS_EVEN.PmQ, &AC);
    xDBL(&input_p[3], &BASIS_C.P, &AC);
    xDBL(&input_q[3], &BASIS_C.Q, &AC);
    xDBL(&input_d[3], &BASIS_C.PmQ, &AC);

    for (int i = 0; i < 4; i++) {
        xADD(&scalar[i], &input_p[i], &input_q[i], &input_d[i]);
        ec64to51(&p51[i], &input_p[i]);
        ec64to51(&q51[i], &input_q[i]);
        ec64to51(&d51[i], &input_d[i]);
    }
    pack_eval4_local(&p, p51);
    pack_eval4_local(&q, q51);
    pack_eval4_local(&d, d51);
    xADD_4x2x1x1w(&r, &p, &q, &d);
    unpack_eval4_local(r51, &r);

    for (int i = 0; i < 4; i++) {
        ec51to64(&vector[i], &r51[i]);
        if (!cmp_point(&scalar[i], &vector[i])) {
            printf("FAIL (xADD lane %d mismatch)\n", i);
            pass = 0;
        }
    }
    if (pass) {
        printf("  Testing xADD_4x2x1x1w vs xADD... PASS\n");
    }
    return pass;
}

static int test_xdbl_4x2x1x1w(int round)
{
    ec_point_t scalar[4], input[4], vector[4], A24;
    const ec_point_t AC = { CURVE_E0.A, CURVE_E0.C };
    ec_point_51t p51[4], q51[4], A24_51[4];
    vfp2_t p, q, A24plus_C24;
    int pass = 1;

    (void)round;
    input[0] = BASIS_EVEN.P;
    input[1] = BASIS_EVEN.Q;
    input[2] = BASIS_C.P;
    input[3] = BASIS_C.Q;
    AC_to_A24(&A24, &CURVE_E0); // A24 = (A+2C : 4C)

    for (int i = 0; i < 4; i++) {
        xDBL(&scalar[i], &input[i], &AC);
        ec64to51(&p51[i], &input[i]);
        ec64to51(&A24_51[i], &A24);
    }
    pack_eval4_local(&p, p51);
    pack_eval4_local(&A24plus_C24, A24_51);
    xDBL_4x2x1x1w(&q, &p, &A24plus_C24);
    unpack_eval4_local(q51, &q);

    for (int i = 0; i < 4; i++) {
        ec51to64(&vector[i], &q51[i]);
        if (!cmp_point(&scalar[i], &vector[i])) {
            printf("FAIL (xDBL lane %d mismatch)\n", i);
            pass = 0;
        }
    }
    if (pass) {
        printf("  Testing xDBL_4x2x1x1w vs xDBL... PASS\n");
    }
    return pass;
}

// ============================================================================
#endif
// Test 4: ladder3pt_2x4x1x1w vs ec_ladder3pt
// ============================================================================

static int test_ladder3pt_2x(int round)
{
    printf("  Testing ladder3pt_2x4x1x1w vs ec_ladder3pt... ");

    uint64_t seed = UINT64_C(0x7ea41bd9a0f5c36d) ^ (uint64_t)(round + 1);
    digit_t m_scalar[NWORDS_ORDER] = {0};
    unsigned actual_bits = (unsigned)((round * 53 + 17) % BETA_BITS);
    generate_deterministic_scalar_with_actual_bits(m_scalar, actual_bits, seed);

    ec_curve_t curve1 = CURVE_E0;
    ec_curve_t curve2 = CURVE_E0;

    ec_curve_normalize_A24(&curve1);
    ec_curve_normalize_A24(&curve2);

    ec_basis_t basis1, basis2;
    copy_ec_basis(&basis1, &BASIS_THREE);
    copy_ec_basis(&basis2, &BASIS_THREE);

    digit_t m_copy1[NWORDS_ORDER], m_copy2[NWORDS_ORDER];
    memcpy(m_copy1, m_scalar, sizeof(m_copy1));
    memcpy(m_copy2, m_scalar, sizeof(m_copy2));

    ec_point_t scalar_R1, scalar_R2;
    ec_ladder3pt_bits_local(&scalar_R1, m_copy1, BETA_BITS, &basis1.P, &basis1.Q, &basis1.PmQ, &curve1);
    ec_ladder3pt_bits_local(&scalar_R2, m_copy2, BETA_BITS, &basis2.P, &basis2.Q, &basis2.PmQ, &curve2);

    ec_point_51t vec_P1, vec_Q1, vec_PQ1;
    ec_point_51t vec_P2, vec_Q2, vec_PQ2;
    ec_point_51t vec_R1, vec_R2;
    fp2_vec_t vec_A1, vec_A2;

    ec64to51(&vec_P1, &basis1.P);
    ec64to51(&vec_Q1, &basis1.Q);
    ec64to51(&vec_PQ1, &basis1.PmQ);
    ec64to51(&vec_P2, &basis2.P);
    ec64to51(&vec_Q2, &basis2.Q);
    ec64to51(&vec_PQ2, &basis2.PmQ);

    fp2_64to51_local(&vec_A1, &curve1.A);
    fp2_64to51_local(&vec_A2, &curve2.A);

    ladder3pt_2x4x1x1w(&vec_R1, &vec_R2,
                       &vec_P1, &vec_Q1, &vec_PQ1,
                       &vec_P2, &vec_Q2, &vec_PQ2,
                       &vec_A1, &vec_A2,
                       m_scalar, BETA_BITS);

    // Convert results back
    ec_point_t vec_result1, vec_result2;
    ec51to64(&vec_result1, &vec_R1);
    ec51to64(&vec_result2, &vec_R2);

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

static int test_biscalar_8x(int round)
{
    printf("  Testing vec_biscalar_8x1w vs xDBLMUL... ");

    ec_curve_t curve1 = CURVE_E0;
    ec_curve_t curve2 = CURVE_E0;

    ec_point_t A24_1, A24_2;
    AC_to_A24(&A24_1, &curve1);
    AC_to_A24(&A24_2, &curve2);

#if POKE_TEST_LEVEL == 1
    digit_t k[8][7], l[8][7];
#else
    digit_t k[8][NWORDS_ORDER], l[8][NWORDS_ORDER];
#endif
    for (int i = 0; i < 8; i++) {
        uint64_t seed_k = UINT64_C(0x31a6e592f7c84bbd) ^ (uint64_t)((round + 1) * 19 + i);
        uint64_t seed_l = UINT64_C(0x4f9183ac62de10e7) ^ (uint64_t)((round + 1) * 23 + i);
        generate_deterministic_scalar_with_actual_bits((digit_t *)k[i], POWER_OF_2, seed_k);
        generate_deterministic_scalar_with_actual_bits((digit_t *)l[i], POWER_OF_2, seed_l);
    }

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
#if POKE_TEST_LEVEL == 5
        if (!xDBLMUL_bounded(&scalar_R[i], &P[i], (digit_t *)k[i], &Q[i],
                             (digit_t *)l[i], &PmQ[i], &curve1, POWER_OF_2)) {
            printf("FAIL (scalar oracle rejected R[%d])\n", i);
            return 0;
        }
    }
    for (int i = 4; i < 8; i++) {
        if (!xDBLMUL_bounded(&scalar_R[i], &P[i], (digit_t *)k[i], &Q[i],
                             (digit_t *)l[i], &PmQ[i], &curve2, POWER_OF_2)) {
            printf("FAIL (scalar oracle rejected R[%d])\n", i);
            return 0;
        }
#else
        xDBLMUL(&scalar_R[i], &P[i], (digit_t *)k[i], &Q[i], (digit_t *)l[i], &PmQ[i], &curve1);
    }
    for (int i = 4; i < 8; i++) {
        xDBLMUL(&scalar_R[i], &P[i], (digit_t *)k[i], &Q[i], (digit_t *)l[i], &PmQ[i], &curve2);
#endif
    }

    // === Vector version ===
    ec_point_51t vec_P[8], vec_Q[8], vec_PmQ[8], vec_R[8];
    for (int i = 0; i < 8; i++) {
        ec64to51(&vec_P[i], &P[i]);
        ec64to51(&vec_Q[i], &Q[i]);
        ec64to51(&vec_PmQ[i], &PmQ[i]);
    }

    fp2_vec_t A24plus_1, C24_1, A24plus_2, C24_2;
    fp2_64to51_local(&A24plus_1, &A24_1.x);
    fp2_64to51_local(&C24_1, &A24_1.z);
    fp2_64to51_local(&A24plus_2, &A24_2.x);
    fp2_64to51_local(&C24_2, &A24_2.z);

    vec_biscalar_8x1w(vec_R, vec_P, vec_Q, vec_PmQ,
                      (const uint64_t *)k, (const uint64_t *)l,
                      &A24plus_1, &C24_1, POWER_OF_2, &A24plus_2, &C24_2);

    // Convert results back
    ec_point_t vec_result[8];
    for (int i = 0; i < 8; i++) {
        ec51to64(&vec_result[i], &vec_R[i]);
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

static int
test_biscalar_curves(void)
{
    ec_curve_t curves[2] = { CURVE_E0, CURVE_E0 };
    ec_basis_t basis[2];
    ec_point_t a24[2], expected, actual;
    fp2_vec_t a[2], c[2];
    ec_point_51t P[8], Q[8], PQ[8], PpQ[8], out[8];
    ec_point_t sum;
    digit_t k[8][NWORDS_ORDER] = {{0}}, l[8][NWORDS_ORDER] = {{0}};
    fp2_t scale;

    basis[0] = BASIS_EVEN;
    {
        ec_point_51t kernel, curve51, points[3];
        AC_to_A24(&a24[0], &curves[0]);
        ec64to51(&kernel, &BASIS_THREE.P);
        ec64to51(&curve51, &a24[0]);
        ec64to51(&points[0], &basis[0].P);
        ec64to51(&points[1], &basis[0].Q);
        ec64to51(&points[2], &basis[0].PmQ);
        vec_3isog_strategy(&kernel, &curve51, points, 3, POWER_OF_3);
        ec51to64(&a24[1], &curve51);
        A24_to_AC(&curves[1], &a24[1]);
        curves[1].is_A24_computed_and_normalized = false;
        ec_curve_normalize_A24(&curves[1]);
        ec51to64(&basis[1].P, &points[0]);
        ec51to64(&basis[1].Q, &points[1]);
        ec51to64(&basis[1].PmQ, &points[2]);
        if (fp2_is_zero(&curves[1].A)) return 0;
    }
    for (int j = 0; j < 2; j++) {
        AC_to_A24(&a24[j], &curves[j]);
        fp2_set_small(&scale, 3 + j);
        fp2_mul(&a24[j].x, &a24[j].x, &scale);
        fp2_mul(&a24[j].z, &a24[j].z, &scale);
        fp2_64to51(&a[j], &a24[j].x);
        fp2_64to51(&c[j], &a24[j].z);
    }
    /* Cover masks ff, f0, 0f, 00 with scaled projective curve constants. */
    for (int pattern = 0; pattern < 4; pattern++) {
        for (int lane = 0; lane < 8; lane++) {
            int j = (pattern >> (lane / 4)) & 1;
            ec64to51(&P[lane], &basis[j].P);
            ec64to51(&Q[lane], &basis[j].Q);
            ec64to51(&PQ[lane], &basis[j].PmQ);
            xADD(&sum, &basis[j].P, &basis[j].Q, &basis[j].PmQ);
            ec64to51(&PpQ[lane], &sum);
            k[lane][0] = lane + 2;
            l[lane][0] = 2 * lane + 1;
        }
        for (int mode = 0; mode < 3; mode++) {
        ec_point_51t *result = mode == 2 ? PpQ : out;
        if (mode == 0) vec_biscalar_8x1w(result, P, Q, PQ, (const uint64_t *)k, (const uint64_t *)l,
                           &a[pattern & 1], &c[pattern & 1], 8,
                           &a[pattern >> 1], &c[pattern >> 1]);
        else vec_biscalar_8x1w_precomputed(result, P, Q, PQ, PpQ,
                           (const uint64_t *)k, (const uint64_t *)l,
                           &a[pattern & 1], &c[pattern & 1], 8,
                           &a[pattern >> 1], &c[pattern >> 1]);
        for (int lane = 0; lane < 8; lane++) {
            int j = (pattern >> (lane / 4)) & 1;
            if (!xDBLMUL_bounded(&expected, &basis[j].P, k[lane], &basis[j].Q,
                                  l[lane], &basis[j].PmQ, &curves[j], 8)) return 0;
            ec51to64(&actual, &result[lane]);
            if (!cmp_point(&actual, &expected)) {
                printf("FAIL biscalar curve pattern %d lane %d\n", pattern, lane);
                return 0;
            }
        }
        }
    }
    printf("Biscalar E0/generic curves and projective scales: PASS\n");
    return 1;
}

static int
test_e0_doubling(void)
{
    vpoint_proj_t P, Q, alias;
    ec_point_51t in[8], out;
    ec_curve_t curve = CURVE_E0;
    ec_point_t scalar, expected, actual, AC;
    AC.x = curve.A;
    AC.z = curve.C;

    for (int lane = 0; lane < 8; lane++) {
        scalar = (lane & 1) ? BASIS_EVEN.Q : BASIS_EVEN.P;
        if (lane == 0) ec_set_zero(&scalar);
        if (lane == 1) fp2_set_small(&scalar.x, 0);
        ec64to51(&in[lane], &scalar);
        if (lane >= 4) {
            for (int i = 0; i < FP51_LIMBS; i++) {
                in[lane].X.re[i] = P51_X2[i];
                in[lane].X.im[i] = P51_X2[i];
                in[lane].Z.re[i] = P51_X2[i];
                in[lane].Z.im[i] = P51_X2[i];
            }
            in[lane].X.re[0] -= lane;
            in[lane].X.im[0] -= lane + 1;
            in[lane].Z.re[0] -= lane + 2;
            in[lane].Z.im[0] -= lane + 3;
        }
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        P.X.re.limb[i] = _SET(in[7].X.re[i], in[6].X.re[i], in[5].X.re[i], in[4].X.re[i], in[3].X.re[i], in[2].X.re[i], in[1].X.re[i], in[0].X.re[i]);
        P.X.im.limb[i] = _SET(in[7].X.im[i], in[6].X.im[i], in[5].X.im[i], in[4].X.im[i], in[3].X.im[i], in[2].X.im[i], in[1].X.im[i], in[0].X.im[i]);
        P.Z.re.limb[i] = _SET(in[7].Z.re[i], in[6].Z.re[i], in[5].Z.re[i], in[4].Z.re[i], in[3].Z.re[i], in[2].Z.re[i], in[1].Z.re[i], in[0].Z.re[i]);
        P.Z.im.limb[i] = _SET(in[7].Z.im[i], in[6].Z.im[i], in[5].Z.im[i], in[4].Z.im[i], in[3].Z.im[i], in[2].Z.im[i], in[1].Z.im[i], in[0].Z.im[i]);
    }
#if POKE_TEST_LEVEL == 5
    vfp2_t A24plus, C24;
    ec_point_51t constants;
    ec_point_t a24;
    for (int i = 0; i < FP51_LIMBS; i++) {
        constants.X.re[i] = P51_X2[i]; constants.X.im[i] = P51_X2[i];
        constants.Z.re[i] = P51_X2[i]; constants.Z.im[i] = P51_X2[i];
    }
    constants.X.re[0] -= 1; constants.X.im[0] -= 2;
    constants.Z.re[0] -= 3; constants.Z.im[0] -= 4;
    for (int i = 0; i < FP51_LIMBS; i++) {
        A24plus.re.limb[i] = VSET1(constants.X.re[i]);
        A24plus.im.limb[i] = VSET1(constants.X.im[i]);
        C24.re.limb[i] = VSET1(constants.Z.re[i]);
        C24.im.limb[i] = VSET1(constants.Z.im[i]);
    }
    ec51to64(&a24, &constants);
    for (int operation = 0; operation < 2; operation++) {
        alias = P;
        if (operation) {
            xDBL_8x1x1x1w(&P, &Q, &A24plus, &C24);
            xDBL_8x1x1x1w(&alias, &alias, &A24plus, &C24);
        } else {
            xDBL_E0_8x1x1x1w(&P, &Q);
            xDBL_E0_8x1x1x1w(&alias, &alias);
        }
        if (memcmp(&Q, &alias, sizeof(Q)) != 0) return 0;
        for (int lane = 0; lane < 8; lane++) {
            get_channel_8x1w(out.X.re, &Q.X.re, lane);
            get_channel_8x1w(out.X.im, &Q.X.im, lane);
            get_channel_8x1w(out.Z.re, &Q.Z.re, lane);
            get_channel_8x1w(out.Z.im, &Q.Z.im, lane);
            const uint64_t *coord[4] = { out.X.re, out.X.im, out.Z.re, out.Z.im };
            for (int j = 0; j < 4; j++) {
                int i = FP51_LIMBS - 1;
                while (i > 0 && coord[j][i] == P51_X2[i]) i--;
                if (coord[j][i] >= P51_X2[i]) return 0;
                for (i = 0; i < FP51_LIMBS - 1; i++) {
                    if (coord[j][i] >> 51) return 0;
                }
            }
            ec51to64(&scalar, &in[lane]);
            if (operation) xDBL_A24(&expected, &scalar, &a24);
            else xDBL(&expected, &scalar, &AC);
            ec51to64(&actual, &out);
            if (!cmp_point(&expected, &actual)) {
                printf("FAIL doubling operation %d lane %d\n", operation, lane);
                return 0;
            }
        }
    }
    printf("E0/generic doubling, boundary representatives and aliasing: PASS\n");
#else
    alias = P;
    xDBL_E0_8x1x1x1w(&P, &Q);
    xDBL_E0_8x1x1x1w(&alias, &alias);
    if (memcmp(&Q, &alias, sizeof(Q)) != 0) return 0;
    for (int lane = 0; lane < 8; lane++) {
        get_channel_8x1w(out.X.re, &Q.X.re, lane);
        get_channel_8x1w(out.X.im, &Q.X.im, lane);
        get_channel_8x1w(out.Z.re, &Q.Z.re, lane);
        get_channel_8x1w(out.Z.im, &Q.Z.im, lane);
        const uint64_t *coord[4] = { out.X.re, out.X.im, out.Z.re, out.Z.im };
        for (int j = 0; j < 4; j++) {
            int i = FP51_LIMBS - 1;
            while (i > 0 && coord[j][i] == P51_X2[i]) i--;
            if (coord[j][i] >= P51_X2[i]) return 0;
            for (i = 0; i < FP51_LIMBS - 1; i++) {
                if (coord[j][i] >> 51) return 0;
            }
        }
        ec51to64(&scalar, &in[lane]);
        xDBL(&expected, &scalar, &AC);
        ec51to64(&actual, &out);
        if (!cmp_point(&expected, &actual)) {
            printf("FAIL E0 doubling lane %d\n", lane);
            return 0;
        }
    }
    printf("E0 doubling, boundary representatives and aliasing: PASS\n");
#endif
    return 1;
}

int main(int argc, char *argv[])
{
    int loops = 10;
    if (argc > 1) {
        loops = atoi(argv[1]);
    }

    printf("============================================================\n");
    printf("Vectorized vs Scalar EC Operations Comparison Test\n");
    printf("Testing RADIX-51 (vec) vs RADIX-64 (scalar) implementations\n");
    printf("Number of test rounds: %d\n", loops);
    printf("============================================================\n\n");

    // Run conversion tests once at start
    printf("--- Preliminary Conversion Tests ---\n");
    int conv_pass = test_conversion_roundtrip();
    int pack_pass = test_pack_unpack_roundtrip();
    int strategy_pass = test_3isog_strategy_walker();
    int eval_width_pass = test_3isog_lower_width_eval_kernels();
    printf("\n");

    int all_pass = test_e0_doubling() && test_biscalar_curves() && conv_pass && pack_pass && strategy_pass && eval_width_pass;
#if POKE_TEST_LEVEL == 1
    int test_results[9] = {0};
#else
    int test_results[7] = {0};
#endif

    for (int round = 0; round < loops; round++) {
        printf("--- Round %d/%d ---\n", round + 1, loops);

        if (test_vxadd_2x(round)) test_results[0]++;
        if (test_xMUL_2x4x1x1w(round)) test_results[1]++;
        if (test_xMUL_8x1x1x1w(round)) test_results[2]++;
        if (test_xMULv3_4x1x2x1w(round)) test_results[3]++;
        if (test_lift_point_from_y_and_next_4x2x1w(round)) test_results[4]++;
        if (test_recover_y_from_p_and_pmQ_2x4x1w(round)) test_results[5]++;
        if (test_3isog(round)) test_results[6]++;
#if POKE_TEST_LEVEL == 1
        if (test_xadd_4x2x1x1w(round)) test_results[7]++;
        if (test_xdbl_4x2x1x1w(round)) test_results[8]++;
#endif

        printf("\n");
    }

    // Summary
    printf("============================================================\n");
    printf("Test Summary:\n");
    printf("  vxadd_2x4x1x1w:      %d/%d passed\n", test_results[0], loops);
    printf("  xMUL_2x4x1x1w:       %d/%d passed\n", test_results[1], loops);
    printf("  xMUL_8x1x1x1w:       %d/%d passed\n", test_results[2], loops);
    printf("  xMULv3_4x1x2x1w:     %d/%d passed\n", test_results[3], loops);
    printf("  lift_point_from_y_and_next_4x2x1w: %d/%d passed\n", test_results[4], loops);
    printf("  recover_y_from_p_and_pmQ_2x4x1w: %d/%d passed\n", test_results[5], loops);
    printf("  vec_3isog:           %d/%d passed\n", test_results[6], loops);
#if POKE_TEST_LEVEL == 1
    printf("  xADD_4x2x1x1w:       %d/%d passed\n", test_results[7], loops);
    printf("  xDBL_4x2x1x1w:       %d/%d passed\n", test_results[8], loops);
    printf("============================================================\n");

    for (int i = 0; i < 9; i++) {
#else
    printf("============================================================\n");

    for (int i = 0; i < 7; i++) {
#endif
        if (test_results[i] != loops) {
            all_pass = 0;
            break;
        }
    }

    printf("\nFinal Result: %s\n", all_pass ? "ALL TESTS PASSED" : "SOME TESTS FAILED");

    return all_pass ? 0 : 1;
}

#undef add_strategy_eval_batches
#undef affine_x_from_projective
#undef check_vec_3isog_strategy_power_of_3_test
#undef cmp_fp2_value
#undef cmp_point
#undef cmp_point51_local
#undef copy_ec_basis
#undef copy_ec_point
#undef ec_ladder3pt_bits_local

#undef fp2_64to51_local
#undef generate_deterministic_scalar
#undef generate_deterministic_scalar_with_actual_bits
#undef main
#undef pack_a24_fp4_local
#undef pack_eval2_local
#undef pack_eval4_local
#undef pack_eval8_local
#undef pack_eval_coeffs_local
#undef pack_fp2_2x4x1_local
#undef pack_fp2_4x2x1_local
#undef pack_point_fp4_local
#undef prepare_basis_recovery_lane
#undef print_point
#undef recover_y_affine_rhs
#undef recover_y_from_p_and_pmQ_scalar
#undef test_3isog
#undef test_3isog_lower_width_eval_kernels
#undef test_3isog_strategy_walker
#undef test_biscalar_8x
#undef test_conversion_roundtrip
#undef test_fp2_4x2x1_mul_sanity
#undef test_fp2_4x2x1_sqr_sanity
#undef test_ladder3pt_2x
#undef test_lift_point_from_y_and_next_4x2x1w
#undef test_pack_unpack_roundtrip
#undef test_recover_y_from_p_and_pmQ_2x4x1w
#undef test_vxadd_2x
#undef test_xMUL_2x4x1x1w
#undef test_xMUL_8x1x1x1w
#undef test_xMULv3_4x1x2x1w
#undef unpack_eval2_local
#undef unpack_eval4_local
#undef unpack_eval8_local
#undef unpack_fp2_2x4x1_local
#undef unpack_fp2_4x2x1_local
#undef unpack_point_fp4_local
#undef vec_3isog_strategy_stats_t
#undef xorshift64
#undef BETA_BITS
#undef OMEGA_BITS
#undef VEC_3ISOG_STRATEGY
#undef VEC_3ISOG_STRATEGY_LEN
#undef VEC_3ISOG_STRATEGY_STACK_BOUND

/* ---- ladder3pt ---- */
#define fp2_64to51_local ladder3pt_fp2_64to51_local
#define gen_scalar_from_seed ladder3pt_gen_scalar_from_seed
#define main ladder3pt_main
#define print_fp ladder3pt_print_fp
#define print_fp2 ladder3pt_print_fp2
#define print_scalar ladder3pt_print_scalar
#define print_xz ladder3pt_print_xz
#define run_triple_case ladder3pt_run_triple_case
#define xorshift64 ladder3pt_xorshift64
#define xz_projective_equal ladder3pt_xz_projective_equal

#include <inttypes.h>

#define DEFAULT_ITERS 200U
#define SCALAR_WORDS NWORDS_FIELD
#define SCALAR_BITS ((size_t)SCALAR_WORDS * RADIX)

static uint64_t
xorshift64(uint64_t *state)
{
    uint64_t x = *state;

    if (x == 0) {
        x = UINT64_C(0x9e3779b97f4a7c15);
    }

    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    return x;
}

static void
gen_scalar_from_seed(digit_t k[SCALAR_WORDS], uint64_t seed, uint64_t stream)
{
    uint64_t state = seed ^ stream;

    if (state == 0) {
        state = UINT64_C(0x243f6a8885a308d3);
    }

    for (size_t i = 0; i < SCALAR_WORDS; i++) {
        k[i] = (digit_t)xorshift64(&state);
    }
}

static void
fp2_64to51_local(fp2_vec_t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

static int
xz_projective_equal(const ec_point_t *a, const ec_point_t *b)
{
    int a_zero = fp2_is_zero(&a->x) && fp2_is_zero(&a->z);
    int b_zero = fp2_is_zero(&b->x) && fp2_is_zero(&b->z);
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

static void
print_scalar(const char *label, const digit_t k[SCALAR_WORDS])
{
    printf("%s=0x", label);
    for (int i = SCALAR_WORDS - 1; i >= 0; i--) {
        printf("%016llx", (unsigned long long)k[i]);
    }
    printf("\n");
}

static void
print_fp(const fp_t *a)
{
    printf("[");
    for (int i = NWORDS_FIELD - 1; i >= 0; i--) {
        printf("%016llx", (unsigned long long)(*a)[i]);
        if (i != 0) {
            printf(" ");
        }
    }
    printf("]");
}

static void
print_fp2(const fp2_t *a)
{
    printf("{re=");
    print_fp(&a->re);
    printf(", im=");
    print_fp(&a->im);
    printf("}");
}

static void
print_xz(const char *label, const ec_point_t *p)
{
    printf("%s X=", label);
    print_fp2(&p->x);
    printf(" Z=");
    print_fp2(&p->z);
    printf("\n");
}

static int
run_triple_case(const char *name,
                const ec_basis_t *basis,
                const ec_curve_t *curve,
                const digit_t k[SCALAR_WORDS],
                uint64_t seed)
{
    digit_t ka[SCALAR_WORDS];
    digit_t kb[SCALAR_WORDS];
    ec_point_t ref_a;
    ec_point_t ref_b;
    ec_point_t out_a;
    ec_point_t out_b;
    ec_point_51t p51;
    ec_point_51t q51;
    ec_point_51t pmq51;
    ec_point_51t out_a51;
    ec_point_51t out_b51;
    fp2_vec_t a0_51;
    fp2_vec_t a1_51;

    memcpy(ka, k, sizeof(ka));
    memcpy(kb, k, sizeof(kb));

    ec_ladder3pt(&ref_a, ka, &basis->P, &basis->Q, &basis->PmQ, curve);
    ec_ladder3pt(&ref_b, kb, &basis->Q, &basis->P, &basis->PmQ, curve);

    ec64to51(&p51, &basis->P);
    ec64to51(&q51, &basis->Q);
    ec64to51(&pmq51, &basis->PmQ);
    fp2_64to51_local(&a0_51, &curve->A);
    fp2_64to51_local(&a1_51, &curve->A);

    ladder3pt_2x4x1x1w(&out_a51,
                       &out_b51,
                       &p51,
                       &q51,
                       &pmq51,
                       &q51,
                       &p51,
                       &pmq51,
                       &a0_51,
                       &a1_51,
                       k,
                       SCALAR_BITS);

    ec51to64(&out_a, &out_a51);
    ec51to64(&out_b, &out_b51);

    if (xz_projective_equal(&out_a, &ref_a) && xz_projective_equal(&out_b, &ref_b))
        //(xz_projective_equal(&out_a, &ref_b) && xz_projective_equal(&out_b, &ref_a)))

        return 1;


    printf("FAIL mismatch in %s\n", name);
    printf("seed=0x%016" PRIx64 "\n", seed);
    print_scalar("k", k);
    print_xz("ref_a", &ref_a);
    print_xz("ref_b", &ref_b);
    print_xz("out_a", &out_a);
    print_xz("out_b", &out_b);
    return 0;
}

int
main(int argc, char **argv)
{
    unsigned loops = DEFAULT_ITERS;
    ec_curve_t curve = CURVE_E0;

    if (argc > 2) {
        fprintf(stderr, "usage: %s [loops]\n", argv[0]);
        return 2;
    }

    if (argc == 2) {
        char *endptr = NULL;
        unsigned long parsed = strtoul(argv[1], &endptr, 10);
        if ((endptr == argv[1]) || (*endptr != '\0') || (parsed == 0)) {
            fprintf(stderr, "invalid loops: %s\n", argv[1]);
            return 2;
        }
        loops = (unsigned)parsed;
    }

    printf("COVERAGE_CLASS=SAME_CURVE_SANITY\n");
    printf("SAME_CURVE_SANITY loops=%u\n", loops);

    ec_curve_normalize_A24(&curve);

    for (unsigned i = 0; i < loops; i++) {
        uint64_t seed = 0;
        digit_t k1[SCALAR_WORDS];
        digit_t k2[SCALAR_WORDS];
        int rng_ok = randombytes((unsigned char *)&seed, sizeof(seed));

        if (rng_ok != 0) {
            seed = UINT64_C(0x4d595df4d0f33173) ^ (uint64_t)i;
        }

        gen_scalar_from_seed(k1, seed, UINT64_C(0x6a09e667f3bcc909));
        gen_scalar_from_seed(k2, seed, UINT64_C(0xbb67ae8584caa73b));

        if (!run_triple_case("T1=BASIS_THREE", &BASIS_THREE, &curve, k1, seed)) {
            return 1;
        }

        if (!run_triple_case("T2=BASIS_C", &BASIS_C, &curve, k2, seed)) {
            return 1;
        }
    }

    printf("SAME_CURVE_SANITY result=PASS loops=%u\n", loops);
    return 0;
}

#undef fp2_64to51_local
#undef gen_scalar_from_seed
#undef main
#undef print_fp
#undef print_fp2
#undef print_scalar
#undef print_xz
#undef run_triple_case
#undef xorshift64
#undef xz_projective_equal
#undef DEFAULT_ITERS
#undef SCALAR_BITS
#undef SCALAR_WORDS

/* ---- cubical2x ---- */
#define check_ladder_points cubical2x_check_ladder_points
#define cubical_ladder2x_fn cubical2x_cubical_ladder2x_fn
#define fp2_64to51_local cubical2x_fp2_64to51_local
#define main cubical2x_main
#define print_fp2_equal_failure cubical2x_print_fp2_equal_failure
#define run_weil_case cubical2x_run_weil_case
#define weil_from_ladder_outputs cubical2x_weil_from_ladder_outputs
#define xz_exact_equal cubical2x_xz_exact_equal
#define xz_projective_equal cubical2x_xz_projective_equal
#include <fp2.h>


void to_cubical_odd_i(ec_point_t *P, ec_point_t *Q, ec_point_t *PQ, fp2_t *ixP, fp2_t *ixQ, fp2_t *ixPQ);
void biext_ladder(const digit_t *n,
                  const int n_bitlen,
                  ec_point_t *QnP,
                  ec_point_t *nP,
                  ec_point_t const *P,
                  ec_point_t const *Q,
                  ec_point_t const *PQ,
                  fp2_t const *ixP,
                  fp2_t const *ixQ,
                  fp2_t const *ixPQ,
                  ec_point_t const *A24);
void biext_ladder_qq4_reference(const digit_t *n,
                                const int n_bitlen,
                                ec_point_t *QnP,
                                ec_point_t *nP,
                                ec_point_t const *P,
                                ec_point_t const *Q,
                                ec_point_t const *PQ,
                                fp2_t const *ixP,
                                fp2_t const *ixQ,
                                fp2_t const *ixPQ,
                                ec_point_t const *A24);
void ratio(fp2_t *r, ec_point_t const *PnQ, ec_point_t const *nQ, ec_point_t const *P);
void weil_odd(fp2_t *r, const digit_t *n, const int n_bitlen, ec_point_t *P, ec_point_t *Q, ec_point_t *PQ, const ec_point_t *A24);

typedef void (*cubical_ladder2x_fn)(ec_point_51t *QnP,
                                    ec_point_51t *nP,
                                    ec_point_51t *PnQ,
                                    ec_point_51t *nQ,
                                    const ec_point_51t *P,
                                    const ec_point_51t *Q,
                                    const ec_point_51t *PQ,
                                    const fp2_vec_t *ixP,
                                    const fp2_vec_t *ixQ,
                                    const fp2_vec_t *ixPQ,
                                    const fp2_vec_t *A,
                                    const digit_t *m,
                                    size_t mbitlen);

static void
fp2_64to51_local(fp2_vec_t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

static void
print_fp2_equal_failure(const char *label, const fp2_t *expected, const fp2_t *actual)
{
    (void)expected;
    (void)actual;
    printf("%s result=FAIL\n", label);
}

static int
xz_projective_equal(const ec_point_t *a, const ec_point_t *b)
{
    fp2_t lhs;
    fp2_t rhs;

    if (ec_is_zero(a) || ec_is_zero(b)) {
        return ec_is_zero(a) && ec_is_zero(b);
    }

    fp2_mul(&lhs, &a->x, &b->z);
    fp2_mul(&rhs, &b->x, &a->z);
    fp2_sub(&lhs, &lhs, &rhs);
    return fp2_is_zero(&lhs);
}

static int
xz_exact_equal(const ec_point_t *a, const ec_point_t *b)
{
    return fp2_is_equal(&a->x, &b->x) && fp2_is_equal(&a->z, &b->z);
}

static void
weil_from_ladder_outputs(fp2_t *r,
                         const ec_point_51t *QnP51,
                         const ec_point_51t *nP51,
                         const ec_point_51t *PnQ51,
                         const ec_point_51t *nQ51,
                         const ec_point_t *P,
                         const ec_point_t *Q)
{
    fp2_t qnp_ratio;
    fp2_t pnq_ratio;
    ec_point_t QnP;
    ec_point_t nP;
    ec_point_t PnQ;
    ec_point_t nQ;

    ec51to64(&QnP, QnP51);
    ec51to64(&nP, nP51);
    ec51to64(&PnQ, PnQ51);
    ec51to64(&nQ, nQ51);

    ratio(&qnp_ratio, &QnP, &nP, Q);
    ratio(&pnq_ratio, &PnQ, &nQ, P);
    fp2_inv(&pnq_ratio);
    fp2_mul(r, &qnp_ratio, &pnq_ratio);
}

static int
check_ladder_points(const char *label,
                    const ec_point_51t *QnP51,
                    const ec_point_51t *nP51,
                    const ec_point_51t *PnQ51,
                    const ec_point_51t *nQ51,
                    const ec_point_t *ref_QnP,
                    const ec_point_t *ref_nP,
                    const ec_point_t *ref_PnQ,
                    const ec_point_t *ref_nQ)
{
    ec_point_t QnP;
    ec_point_t nP;
    ec_point_t PnQ;
    ec_point_t nQ;
    int projective_ok;
    int exact_ok;

    ec51to64(&QnP, QnP51);
    ec51to64(&nP, nP51);
    ec51to64(&PnQ, PnQ51);
    ec51to64(&nQ, nQ51);

    projective_ok = xz_projective_equal(&QnP, ref_QnP) &&
                    xz_projective_equal(&nP, ref_nP) &&
                    xz_projective_equal(&PnQ, ref_PnQ) &&
                    xz_projective_equal(&nQ, ref_nQ);
    exact_ok = xz_exact_equal(&QnP, ref_QnP) &&
               xz_exact_equal(&nP, ref_nP) &&
               xz_exact_equal(&PnQ, ref_PnQ) &&
               xz_exact_equal(&nQ, ref_nQ);

    printf("%s projective QnP=%s nP=%s PnQ=%s nQ=%s\n",
           label,
           xz_projective_equal(&QnP, ref_QnP) ? "PASS" : "FAIL",
           xz_projective_equal(&nP, ref_nP) ? "PASS" : "FAIL",
           xz_projective_equal(&PnQ, ref_PnQ) ? "PASS" : "FAIL",
           xz_projective_equal(&nQ, ref_nQ) ? "PASS" : "FAIL");
    printf("%s exact QnP=%s nP=%s PnQ=%s nQ=%s\n",
           label,
           xz_exact_equal(&QnP, ref_QnP) ? "PASS" : "FAIL",
           xz_exact_equal(&nP, ref_nP) ? "PASS" : "FAIL",
           xz_exact_equal(&PnQ, ref_PnQ) ? "PASS" : "FAIL",
           xz_exact_equal(&nQ, ref_nQ) ? "PASS" : "FAIL");
    return projective_ok && exact_ok;
}

#if POKE_TEST_LEVEL == 1
/* Zero-length, both swaps, word crossing and lazy representatives share the
 * same exact QQ*4 reference. Check raw output before scalar conversion. */
static int
cubical_range_cases(cubical_ladder2x_fn ladder)
{
    ec_curve_t curve = CURVE_E0;
    ec_point_t P = BASIS_THREE.P, Q = BASIS_THREE.Q, PQ = BASIS_THREE.PmQ;
    fp2_t ixP, ixQ, ixPQ;
    const int bits[8] = { 0, 1, 1, 2, 2, 65, 65, THREEpF_bitlen };

    ec_curve_normalize_A24(&curve);
    to_cubical_odd_i(&P, &Q, &PQ, &ixP, &ixQ, &ixPQ);
    for (int test = 0; test < 8; test++) {
        digit_t m[NWORDS_ORDER] = { 0 };
        ec_point_t expected[4];
        if (test == 2) m[0] = 1;
        if (test == 3) m[0] = 2;
        if (test == 4) m[0] = 3;
        if (test == 5) { m[0] = UINT64_MAX; m[1] = 1; }
        if (test == 6) { m[0] = UINT64_C(0xaaaaaaaaaaaaaaaa); m[1] = 1; }
        if (test == 7) memcpy(m, THREEpF, sizeof(m));
        biext_ladder_qq4_reference(m, bits[test], &expected[0], &expected[1],
                                    &P, &Q, &PQ, &ixP, &ixQ, &ixPQ, &curve.A24);
        biext_ladder_qq4_reference(m, bits[test], &expected[2], &expected[3],
                                    &Q, &P, &PQ, &ixQ, &ixP, &ixPQ, &curve.A24);
        for (int lift = 0; lift < 2; lift++) {
            ec_point_51t input[3];
            fp2_vec_t inverse[3], coefficient;
            ec64to51(&input[0], &P);
            ec64to51(&input[1], &Q);
            ec64to51(&input[2], &PQ);
            fp2_64to51_local(&inverse[0], &ixP);
            fp2_64to51_local(&inverse[1], &ixQ);
            fp2_64to51_local(&inverse[2], &ixPQ);
            fp2_64to51_local(&coefficient, &curve.A);
            fp2_vec_t *parts[10] = { &input[0].X, &input[0].Z, &input[1].X, &input[1].Z,
                                &input[2].X, &input[2].Z, &inverse[0], &inverse[1],
                                &inverse[2], &coefficient };
            for (int part = 0; part < 10; part++) {
                fp2_vec_normalize(parts[part]);
                if (lift) {
                    uint64_t *words[2] = { parts[part]->re, parts[part]->im };
                    for (int component = 0; component < 2; component++) {
                        uint64_t carry = 0;
                        for (int limb = 0; limb < FP51_LIMBS; limb++) {
                            const uint64_t sum = words[component][limb] + P51[limb] + carry;
                            words[component][limb] = sum & FP51_MASK;
                            carry = sum >> FP51_RADIX;
                        }
                    }
                }
            }
            for (int alias = 0; alias < 2; alias++) {
                ec_point_51t points[3] = { input[0], input[1], input[2] }, output[4];
                if (alias) {
                    ladder(&points[0], &output[1], &points[1], &output[3],
                           &points[0], &points[1], &points[2], &inverse[0], &inverse[1],
                           &inverse[2], &coefficient, m, (size_t)bits[test]);
                    output[0] = points[0]; output[2] = points[1];
                } else {
                    ladder(&output[0], &output[1], &output[2], &output[3],
                           &points[0], &points[1], &points[2], &inverse[0], &inverse[1],
                           &inverse[2], &coefficient, m, (size_t)bits[test]);
                }
                for (int point = 0; point < 4; point++) {
                    const uint64_t *coordinates[4] = { output[point].X.re, output[point].X.im,
                                                       output[point].Z.re, output[point].Z.im };
                    for (int component = 0; component < 4; component++) {
                        const uint64_t *a = coordinates[component];
                        for (int limb = 0; limb < FP51_LIMBS; limb++) {
                            if (a[limb] > FP51_MASK) {
                                printf("cubical uncarried test=%d lift=%d alias=%d point=%d\n",
                                       test, lift, alias, point);
                                return 0;
                            }
                        }
                        int limb = FP51_LIMBS - 1;
                        while (limb > 0 && a[limb] == P51_X2[limb]) limb--;
                        if (a[limb] >= P51_X2[limb]) {
                            printf("cubical output >=2p test=%d lift=%d alias=%d point=%d\n",
                                   test, lift, alias, point);
                            return 0;
                        }
                    }
                    ec_point_t actual;
                    ec51to64(&actual, &output[point]);
                    if (!xz_exact_equal(&actual, &expected[point])) {
                        printf("cubical exact mismatch test=%d lift=%d alias=%d point=%d\n",
                               test, lift, alias, point);
                        return 0;
                    }
                }
            }
        }
    }
    return 1;
}

static int
direct_ladder_boundaries(void)
{
    ec_curve_t curve = CURVE_E0;
    ec_point_t P = BASIS_THREE.P, Q = BASIS_THREE.Q, PQ = BASIS_THREE.PmQ;
    ec_point_t expected[4];
    fp2_t ix[3];
    ec_point_51t base[3];
    fp2_vec_t constants[4];
    const digit_t values[] = { 0, 1, 2, 3, 0xa5, 0x100 };
    const unsigned bits[] = { 0, 1, 2, 2, 8, 9 };

    ec_curve_normalize_A24(&curve);
    to_cubical_odd_i(&P, &Q, &PQ, &ix[0], &ix[1], &ix[2]);
    ec64to51(&base[0], &P); ec64to51(&base[1], &Q); ec64to51(&base[2], &PQ);
    for (int i = 0; i < 3; i++) fp2_64to51_local(&constants[i], &ix[i]);
    fp2_64to51_local(&constants[3], &curve.A24.x);

    for (unsigned c = 0; c < sizeof(bits) / sizeof(bits[0]); c++) {
        digit_t scalar[NWORDS_ORDER] = { 0 };
        scalar[0] = values[c];
        biext_ladder(scalar, bits[c], &expected[0], &expected[1],
                     &P, &Q, &PQ, &ix[0], &ix[1], &ix[2], &curve.A24);
        biext_ladder(scalar, bits[c], &expected[2], &expected[3],
                     &Q, &P, &PQ, &ix[1], &ix[0], &ix[2], &curve.A24);
        for (int rep = 0; rep < 2; rep++) {
            for (int alias = -1; alias < 12; alias++) {
                ec_point_51t input[3], output[4];
                fp2_vec_t k[4];
                ec_point_51t *out[4] = { &output[0], &output[1], &output[2], &output[3] };
                memcpy(input, base, sizeof(input));
                memcpy(k, constants, sizeof(k));
                if (rep) {
                    for (int i = 0; i < 5; i++) {
                        uint64_t *part[4];
                        if (i < 3) {
                            part[0] = input[i].X.re; part[1] = input[i].X.im;
                            part[2] = input[i].Z.re; part[3] = input[i].Z.im;
                        } else {
                            part[0] = k[2 * (i - 3)].re; part[1] = k[2 * (i - 3)].im;
                            part[2] = k[2 * (i - 3) + 1].re; part[3] = k[2 * (i - 3) + 1].im;
                        }
                        for (int j = 0; j < 4; j++) {
                            uint64_t carry = 0;
                            for (int limb = 0; limb < FP51_LIMBS; limb++) {
                                const uint64_t value = part[j][limb] + P51[limb] + carry;
                                part[j][limb] = value & FP51_MASK;
                                carry = value >> FP51_RADIX;
                            }
                        }
                    }
                }
                if (alias >= 0) out[alias / 3] = &input[alias % 3];
                ladder2x_direct_2x1x4x1w(out[0], out[1], out[2], out[3],
                                         &input[0], &input[1], &input[2],
                                         &k[0], &k[1], &k[2], &k[3], scalar, bits[c]);
                for (int i = 0; i < 4; i++) {
                    ec_point_t actual;
                    const uint64_t *part[4] = { out[i]->X.re, out[i]->X.im,
                                               out[i]->Z.re, out[i]->Z.im };
                    for (int j = 0; j < 4; j++) {
                        int limb = FP51_LIMBS - 1;
                        while (limb > 0 && part[j][limb] == P51_X2[limb]) limb--;
                        if (part[j][limb] >= P51_X2[limb]) return 0;
                        for (limb = 0; limb < FP51_LIMBS; limb++) {
                            if (part[j][limb] > FP51_MASK) return 0;
                        }
                    }
                    ec51to64(&actual, out[i]);
                    if (!xz_exact_equal(&actual, &expected[i])) {
                        printf("direct ladder boundary failure bits=%u rep=%d alias=%d out=%d\n",
                               bits[c], rep, alias, i);
                        return 0;
                    }
                }
            }
        }
    }
    printf("Direct 2x ladder ranges, zero-bit output and aliases: PASS\n");
    return 1;
}

static int
run_weil_case(const char *label, cubical_ladder2x_fn ladder, int qq4_reference, int use_a24)
#elif POKE_TEST_LEVEL == 5
static int
run_weil_case(const char *label,
              cubical_ladder2x_fn ladder,
              int qq4_reference,
              int use_a24,
              const digit_t *m,
              int mbitlen)
#else
static int
direct_ladder_boundaries(void)
{
    ec_curve_t curve = CURVE_E0;
    ec_point_t P = BASIS_THREE.P, Q = BASIS_THREE.Q, PQ = BASIS_THREE.PmQ;
    ec_point_t expected[4];
    fp2_t ix[3];
    ec_point_51t base[3];
    fp2_vec_t constants[4];
    const digit_t values[] = { 0, 1, 2, 3, 0xa5, 0x100 };
    const unsigned bits[] = { 0, 1, 2, 2, 8, 9 };

    ec_curve_normalize_A24(&curve);
    to_cubical_odd_i(&P, &Q, &PQ, &ix[0], &ix[1], &ix[2]);
    ec64to51(&base[0], &P); ec64to51(&base[1], &Q); ec64to51(&base[2], &PQ);
    for (int i = 0; i < 3; i++) fp2_64to51_local(&constants[i], &ix[i]);
    fp2_64to51_local(&constants[3], &curve.A24.x);

    for (unsigned c = 0; c < sizeof(bits) / sizeof(bits[0]); c++) {
        digit_t scalar[NWORDS_ORDER] = { 0 };
        scalar[0] = values[c];
        biext_ladder(scalar, bits[c], &expected[0], &expected[1],
                     &P, &Q, &PQ, &ix[0], &ix[1], &ix[2], &curve.A24);
        biext_ladder(scalar, bits[c], &expected[2], &expected[3],
                     &Q, &P, &PQ, &ix[1], &ix[0], &ix[2], &curve.A24);
        for (int rep = 0; rep < 2; rep++) {
            for (int alias = -1; alias < 12; alias++) {
                ec_point_51t input[3], output[4];
                fp2_vec_t k[4];
                ec_point_51t *out[4] = { &output[0], &output[1], &output[2], &output[3] };
                memcpy(input, base, sizeof(input));
                memcpy(k, constants, sizeof(k));
                if (rep) {
                    for (int i = 0; i < 5; i++) {
                        uint64_t *part[4];
                        if (i < 3) {
                            part[0] = input[i].X.re; part[1] = input[i].X.im;
                            part[2] = input[i].Z.re; part[3] = input[i].Z.im;
                        } else {
                            part[0] = k[2 * (i - 3)].re; part[1] = k[2 * (i - 3)].im;
                            part[2] = k[2 * (i - 3) + 1].re; part[3] = k[2 * (i - 3) + 1].im;
                        }
                        for (int j = 0; j < 4; j++) {
                            uint64_t carry = 0;
                            for (int limb = 0; limb < FP51_LIMBS; limb++) {
                                const uint64_t value = part[j][limb] + P51[limb] + carry;
                                part[j][limb] = value & FP51_MASK;
                                carry = value >> FP51_RADIX;
                            }
                        }
                    }
                }
                if (alias >= 0) out[alias / 3] = &input[alias % 3];
                ladder2x_direct_2x1x4x1w(out[0], out[1], out[2], out[3],
                                         &input[0], &input[1], &input[2],
                                         &k[0], &k[1], &k[2], &k[3], scalar, bits[c]);
                for (int i = 0; i < 4; i++) {
                    ec_point_t actual;
                    const uint64_t *part[4] = { out[i]->X.re, out[i]->X.im,
                                               out[i]->Z.re, out[i]->Z.im };
                    for (int j = 0; j < 4; j++) {
                        int limb = FP51_LIMBS - 1;
                        while (limb > 0 && part[j][limb] == P51_X2[limb]) limb--;
                        if (part[j][limb] >= P51_X2[limb]) return 0;
                        for (limb = 0; limb < FP51_LIMBS; limb++) {
                            if (part[j][limb] > FP51_MASK) return 0;
                        }
                    }
                    ec51to64(&actual, out[i]);
                    if (!xz_exact_equal(&actual, &expected[i])) {
                        printf("direct ladder boundary failure bits=%u rep=%d alias=%d out=%d\n",
                               bits[c], rep, alias, i);
                        return 0;
                    }
                }
            }
        }
    }
    printf("Direct 2x ladder ranges, zero-bit output and aliases: PASS\n");
    return 1;
}

static int
run_weil_case(const char *label, cubical_ladder2x_fn ladder, int qq4_reference, int use_a24)
#endif
{
    ec_curve_t curve = CURVE_E0;
    ec_point_t ref_P = BASIS_THREE.P;
    ec_point_t ref_Q = BASIS_THREE.Q;
    ec_point_t ref_PQ = BASIS_THREE.PmQ;
    ec_point_t P = BASIS_THREE.P;
    ec_point_t Q = BASIS_THREE.Q;
    ec_point_t PQ = BASIS_THREE.PmQ;
    fp2_t ixP;
    fp2_t ixQ;
    fp2_t ixPQ;
    fp2_t expected;
    fp2_t actual;
    ec_point_t ref_QnP;
    ec_point_t ref_nP;
    ec_point_t ref_PnQ;
    ec_point_t ref_nQ;
    ec_point_51t P51;
    ec_point_51t Q51;
    ec_point_51t PQ51;
    ec_point_51t QnP51;
    ec_point_51t nP51;
    ec_point_51t PnQ51;
    ec_point_51t nQ51;
    fp2_vec_t ixP51;
    fp2_vec_t ixQ51;
    fp2_vec_t ixPQ51;
    fp2_vec_t A51;

    ec_curve_normalize_A24(&curve);
#if POKE_TEST_LEVEL == 1 || POKE_TEST_LEVEL == 3
    weil_odd(&expected, THREEpF, THREEpF_bitlen, &ref_P, &ref_Q, &ref_PQ, &curve.A24);
#endif

    to_cubical_odd_i(&P, &Q, &PQ, &ixP, &ixQ, &ixPQ);
    if (qq4_reference) {
        // The internally reordered 2x vector cladders keep cubical DBL outputs
        // in the QQx4 representative used by their pairing path.
#if POKE_TEST_LEVEL == 5
        biext_ladder_qq4_reference(m, mbitlen, &ref_QnP, &ref_nP, &P, &Q, &PQ, &ixP, &ixQ, &ixPQ, &curve.A24);
        biext_ladder_qq4_reference(m, mbitlen, &ref_PnQ, &ref_nQ, &Q, &P, &PQ, &ixQ, &ixP, &ixPQ, &curve.A24);
    } else {
        biext_ladder(m, mbitlen, &ref_QnP, &ref_nP, &P, &Q, &PQ, &ixP, &ixQ, &ixPQ, &curve.A24);
        biext_ladder(m, mbitlen, &ref_PnQ, &ref_nQ, &Q, &P, &PQ, &ixQ, &ixP, &ixPQ, &curve.A24);
#else
        biext_ladder_qq4_reference(THREEpF, THREEpF_bitlen, &ref_QnP, &ref_nP, &P, &Q, &PQ, &ixP, &ixQ, &ixPQ, &curve.A24);
        biext_ladder_qq4_reference(THREEpF, THREEpF_bitlen, &ref_PnQ, &ref_nQ, &Q, &P, &PQ, &ixQ, &ixP, &ixPQ, &curve.A24);
    } else {
        biext_ladder(THREEpF, THREEpF_bitlen, &ref_QnP, &ref_nP, &P, &Q, &PQ, &ixP, &ixQ, &ixPQ, &curve.A24);
        biext_ladder(THREEpF, THREEpF_bitlen, &ref_PnQ, &ref_nQ, &Q, &P, &PQ, &ixQ, &ixP, &ixPQ, &curve.A24);
#endif
    }

    ec64to51(&P51, &P);
    ec64to51(&Q51, &Q);
    ec64to51(&PQ51, &PQ);
    fp2_64to51_local(&ixP51, &ixP);
    fp2_64to51_local(&ixQ51, &ixQ);
    fp2_64to51_local(&ixPQ51, &ixPQ);
    fp2_64to51_local(&A51, use_a24 ? &curve.A24.x : &curve.A);

    ladder(&QnP51,
           &nP51,
           &PnQ51,
           &nQ51,
           &P51,
           &Q51,
           &PQ51,
           &ixP51,
           &ixQ51,
           &ixPQ51,
           &A51,
#if POKE_TEST_LEVEL == 1
           THREEpF,
           THREEpF_bitlen);

    weil_from_ladder_outputs(&actual, &QnP51, &nP51, &PnQ51, &nQ51, &P, &Q);
    int points_ok = check_ladder_points(label,
                                        &QnP51,
                                        &nP51,
                                        &PnQ51,
                                        &nQ51,
                                        &ref_QnP,
                                        &ref_nP,
                                        &ref_PnQ,
                                        &ref_nQ);
#elif POKE_TEST_LEVEL == 5
           m,
           (size_t)mbitlen);

    int points_ok = check_ladder_points(label, &QnP51, &nP51, &PnQ51, &nQ51,
                                        &ref_QnP, &ref_nP, &ref_PnQ, &ref_nQ);

    // The m=1,2,3 cases exercise the ladder, not a pairing on this 3^f basis.
    // ratio() requires [m]P=[m]Q=0; only the full-order cases satisfy that.
    if (mbitlen <= 2) {
        return points_ok;
    }
    weil_odd(&expected, m, mbitlen, &ref_P, &ref_Q, &ref_PQ, &curve.A24);
    weil_from_ladder_outputs(&actual, &QnP51, &nP51, &PnQ51, &nQ51, &P, &Q);
#else
           THREEpF,
           THREEpF_bitlen);

    weil_from_ladder_outputs(&actual, &QnP51, &nP51, &PnQ51, &nQ51, &P, &Q);
    int points_ok = check_ladder_points(label, &QnP51, &nP51, &PnQ51, &nQ51,
                                        &ref_QnP, &ref_nP, &ref_PnQ, &ref_nQ);
#endif

    if (points_ok && fp2_is_equal(&actual, &expected)) {
        printf("%s result=PASS\n", label);
        return 1;
    }

    print_fp2_equal_failure(label, &expected, &actual);
    return 0;
}

int
main(void)
{
#if POKE_TEST_LEVEL == 1
    int ok = 1;

    ok &= cubical_range_cases(cubical_ladder2x4x1x1w);
    ok &= cubical_range_cases(cubical_ladder2x_mixed_2x4x1x1w);
    ok &= run_weil_case("cubical_ladder2x_weil_odd", cubical_ladder2x4x1x1w, 1, 0);
    ok &= run_weil_case("cubical_ladder2x_mixed_weil_odd", cubical_ladder2x_mixed_2x4x1x1w, 1, 0);
    ok &= run_weil_case("ladder2x_direct_2x1x4x1w_weil_odd", ladder2x_direct_2x1x4x1w, 0, 1);
    ok &= direct_ladder_boundaries();
#elif POKE_TEST_LEVEL == 5
    const digit_t one[NWORDS_ORDER] = { 1 };
    const digit_t two[NWORDS_ORDER] = { 2 };
    const digit_t three[NWORDS_ORDER] = { 3 };
    int ok = 1;

    ok &= run_weil_case("cubical_ladder2x_weil_odd_m1", cubical_ladder2x4x1x1w, 1, 0, one, 1);
    ok &= run_weil_case("cubical_ladder2x_weil_odd_m2", cubical_ladder2x4x1x1w, 1, 0, two, 2);
    ok &= run_weil_case("cubical_ladder2x_weil_odd_m3", cubical_ladder2x4x1x1w, 1, 0, three, 2);
    ok &= run_weil_case("cubical_ladder2x_weil_odd", cubical_ladder2x4x1x1w, 1, 0, THREEpF, THREEpF_bitlen);
    ok &= run_weil_case("ladder2x_direct_2x1x4x1w_weil_odd", ladder2x_direct_2x1x4x1w, 0, 1, THREEpF, THREEpF_bitlen);
#else
    int ok = 1;

    ok &= run_weil_case("cubical_ladder2x_weil_odd", cubical_ladder2x4x1x1w, 1, 0);
    ok &= run_weil_case("ladder2x_direct_2x1x4x1w_weil_odd", ladder2x_direct_2x1x4x1w, 0, 1);
    ok &= direct_ladder_boundaries();
#endif

    return ok ? 0 : 1;
}

#undef check_ladder_points
#undef cubical_ladder2x_fn
#undef fp2_64to51_local
#undef main
#undef print_fp2_equal_failure
#undef run_weil_case
#undef weil_from_ladder_outputs
#undef xz_exact_equal
#undef xz_projective_equal

/* ---- cubical8x ---- */
#define check_lane cubical8x_check_lane
#define fp2_64to51_local cubical8x_fp2_64to51_local
#define main cubical8x_main
#define prepare_lane cubical8x_prepare_lane
#define run_cladder4x_case cubical8x_run_cladder4x_case
#define run_weil_ratio_case cubical8x_run_weil_ratio_case
#define weil_from_ladder_pair cubical8x_weil_from_ladder_pair
#define xz_projective_equal cubical8x_xz_projective_equal


void to_cubical_odd_i(ec_point_t *P, ec_point_t *Q, ec_point_t *PQ, fp2_t *ixP, fp2_t *ixQ, fp2_t *ixPQ);
void biext_ladder(const digit_t *n,
                  const int n_bitlen,
                  ec_point_t *QnP,
                  ec_point_t *nP,
                  ec_point_t const *P,
                  ec_point_t const *Q,
                  ec_point_t const *PQ,
                  fp2_t const *ixP,
                  fp2_t const *ixQ,
                  fp2_t const *ixPQ,
                  ec_point_t const *A24);
void ratio(fp2_t *r, ec_point_t const *PnQ, ec_point_t const *nQ, ec_point_t const *P);
void weil_odd(fp2_t *r, const digit_t *n, const int n_bitlen, ec_point_t *P, ec_point_t *Q, ec_point_t *PQ, const ec_point_t *A24);

static void
fp2_64to51_local(fp2_vec_t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

static int
xz_projective_equal(const ec_point_t *a, const ec_point_t *b)
{
    fp2_t lhs;
    fp2_t rhs;

    if (ec_is_zero(a) || ec_is_zero(b)) {
        return ec_is_zero(a) && ec_is_zero(b);
    }

    fp2_mul(&lhs, &a->x, &b->z);
    fp2_mul(&rhs, &b->x, &a->z);
    fp2_sub(&lhs, &lhs, &rhs);
    return fp2_is_zero(&lhs);
}

static void
#if POKE_TEST_LEVEL == 5
prepare_lane(ec_point_51t *Pv,
             ec_point_51t *Qv,
             ec_point_51t *PQv,
#else
prepare_lane(ec_point_51t *P51,
             ec_point_51t *Q51,
             ec_point_51t *PQ51,
#endif
             fp2_vec_t *ixP51,
             fp2_vec_t *ixQ51,
             fp2_vec_t *ixPQ51,
             fp2_vec_t *A2451,
             ec_point_t *ref_QnP,
             ec_point_t *ref_nP,
             const ec_basis_t *basis,
             int swap,
             const digit_t *n,
             int n_bitlen,
             const ec_point_t *A24)
{
    ec_point_t P = swap ? basis->Q : basis->P;
    ec_point_t Q = swap ? basis->P : basis->Q;
    ec_point_t PQ = basis->PmQ;
    fp2_t ixP;
    fp2_t ixQ;
    fp2_t ixPQ;

    to_cubical_odd_i(&P, &Q, &PQ, &ixP, &ixQ, &ixPQ);
    biext_ladder(n, n_bitlen, ref_QnP, ref_nP, &P, &Q, &PQ, &ixP, &ixQ, &ixPQ, A24);

#if POKE_TEST_LEVEL == 5
    ec64to51(Pv, &P);
    ec64to51(Qv, &Q);
    ec64to51(PQv, &PQ);
#else
    ec64to51(P51, &P);
    ec64to51(Q51, &Q);
    ec64to51(PQ51, &PQ);
#endif
    fp2_64to51_local(ixP51, &ixP);
    fp2_64to51_local(ixQ51, &ixQ);
    fp2_64to51_local(ixPQ51, &ixPQ);
    fp2_64to51_local(A2451, &A24->x);
#if POKE_TEST_LEVEL == 5
    /* Alternate canonical and +p representatives across physical lanes. */
    if (swap) {
        uint64_t *part[] = { Pv->X.re, Pv->X.im, Pv->Z.re, Pv->Z.im,
                             Qv->X.re, Qv->X.im, Qv->Z.re, Qv->Z.im,
                             PQv->X.re, PQv->X.im, PQv->Z.re, PQv->Z.im,
                             ixP51->re, ixP51->im, ixQ51->re, ixQ51->im,
                             ixPQ51->re, ixPQ51->im, A2451->re, A2451->im };
        for (unsigned j = 0; j < sizeof(part) / sizeof(part[0]); j++) {
            uint64_t carry = 0;
            for (int limb = 0; limb < FP51_LIMBS; limb++) {
                const uint64_t value = part[j][limb] + P51[limb] + carry;
                part[j][limb] = value & FP51_MASK;
                carry = value >> FP51_RADIX;
            }
        }
    }
#endif
}

static int
check_lane(int lane, const ec_point_51t *QnP51, const ec_point_51t *nP51, const ec_point_t *ref_QnP, const ec_point_t *ref_nP)
{
    ec_point_t QnP;
    ec_point_t nP;
    int ok;

#if POKE_TEST_LEVEL == 5
    const uint64_t *part[] = { QnP51->X.re, QnP51->X.im, QnP51->Z.re, QnP51->Z.im,
                               nP51->X.re, nP51->X.im, nP51->Z.re, nP51->Z.im };
    for (unsigned j = 0; j < sizeof(part) / sizeof(part[0]); j++) {
        int limb = FP51_LIMBS - 1;
        while (limb > 0 && part[j][limb] == P51_X2[limb]) limb--;
        if (part[j][limb] >= P51_X2[limb]) return 0;
        for (limb = 0; limb < FP51_LIMBS; limb++) {
            if (part[j][limb] > FP51_MASK) return 0;
        }
    }
#endif
    ec51to64(&QnP, QnP51);
    ec51to64(&nP, nP51);
    ok = xz_projective_equal(&QnP, ref_QnP) && xz_projective_equal(&nP, ref_nP);
    printf("ladder_8x1x1x1w lane=%d result=%s\n", lane, ok ? "PASS" : "FAIL");
    return ok;
}

static void
weil_from_ladder_pair(fp2_t *r,
                      const ec_point_51t *QnP51,
                      const ec_point_51t *nP51,
                      const ec_point_51t *PnQ51,
                      const ec_point_51t *nQ51,
                      const ec_point_t *P,
                      const ec_point_t *Q)
{
    fp2_t qnp_ratio;
    fp2_t pnq_ratio;
    ec_point_t QnP;
    ec_point_t nP;
    ec_point_t PnQ;
    ec_point_t nQ;

    ec51to64(&QnP, QnP51);
    ec51to64(&nP, nP51);
    ec51to64(&PnQ, PnQ51);
    ec51to64(&nQ, nQ51);

    ratio(&qnp_ratio, &QnP, &nP, Q);
    ratio(&pnq_ratio, &PnQ, &nQ, P);
    fp2_inv(&pnq_ratio);
    fp2_mul(r, &qnp_ratio, &pnq_ratio);
}

static int
run_weil_ratio_case(const char *label, const ec_basis_t *basis, const digit_t *n, int n_bitlen)
{
    ec_curve_t curve = CURVE_E0;
    ec_point_51t P[8];
    ec_point_51t Q[8];
    ec_point_51t PQ[8];
    ec_point_51t QnP[8];
    ec_point_51t nP[8];
    ec_point_t ref_QnP[8];
    ec_point_t ref_nP[8];
    fp2_vec_t ixP[8];
    fp2_vec_t ixQ[8];
    fp2_vec_t ixPQ[8];
    fp2_vec_t A24[8];
    int ok = 1;

    ec_curve_normalize_A24(&curve);
    for (int i = 0; i < 8; i++) {
        prepare_lane(&P[i],
                     &Q[i],
                     &PQ[i],
                     &ixP[i],
                     &ixQ[i],
                     &ixPQ[i],
                     &A24[i],
                     &ref_QnP[i],
                     &ref_nP[i],
                     basis,
                     i & 1,
                     n,
                     n_bitlen,
                     &curve.A24);
    }

    ladder_8x1x1x1w(QnP, nP, P, Q, PQ, ixP, ixQ, ixPQ, A24, n, n_bitlen);

    for (int i = 0; i < 4; i++) {
        fp2_t expected;
        fp2_t actual;
        ec_point_t expected_P = basis->P;
        ec_point_t expected_Q = basis->Q;
        ec_point_t expected_PQ = basis->PmQ;
        ec_point_t cubical_P;
        ec_point_t cubical_Q;

        ec51to64(&cubical_P, &P[2 * i]);
        ec51to64(&cubical_Q, &Q[2 * i]);
        weil_odd(&expected, n, n_bitlen, &expected_P, &expected_Q, &expected_PQ, &curve.A24);
        weil_from_ladder_pair(&actual,
                              &QnP[2 * i],
                              &nP[2 * i],
                              &QnP[2 * i + 1],
                              &nP[2 * i + 1],
                              &cubical_P,
                              &cubical_Q);
        if (!fp2_is_equal(&actual, &expected)) {
            printf("ladder_8x1x1x1w %s pair=%d weil-ratio=FAIL\n", label, i);
            ok = 0;
        } else {
            printf("ladder_8x1x1x1w %s pair=%d weil-ratio=PASS\n", label, i);
        }
    }

    return ok;
}

static int
run_cladder4x_case(const ec_basis_t *basis, const digit_t *n, int n_bitlen)
{
    ec_curve_t curve = CURVE_E0;
    ec_point_51t P[4];
    ec_point_51t Q[4];
    ec_point_51t PQ[4];
    ec_point_51t QnP[4];
    ec_point_51t nP[4];
    ec_point_t ref_QnP[4];
    ec_point_t ref_nP[4];
    fp2_vec_t ixP[4];
    fp2_vec_t ixQ[4];
    fp2_vec_t ixPQ[4];
    fp2_vec_t A24[4];
    int ok = 1;

    ec_curve_normalize_A24(&curve);
    for (int i = 0; i < 4; i++) {
        prepare_lane(&P[i],
                     &Q[i],
                     &PQ[i],
                     &ixP[i],
                     &ixQ[i],
                     &ixPQ[i],
                     &A24[i],
                     &ref_QnP[i],
                     &ref_nP[i],
                     basis,
                     i & 1,
                     n,
                     n_bitlen,
                     &curve.A24);
    }

    cladder_4x1x2x1w(QnP, nP, P, Q, PQ, ixP, ixQ, ixPQ, A24, n, n_bitlen);

    for (int i = 0; i < 4; i++) {
        ok &= check_lane(i, &QnP[i], &nP[i], &ref_QnP[i], &ref_nP[i]);
    }
#if POKE_TEST_LEVEL == 5
    cladder_4x1x2x1w(P, Q, P, Q, PQ, ixP, ixQ, ixPQ, A24, n, n_bitlen);
    for (int i = 0; i < 4; i++) {
        ok &= check_lane(i, &P[i], &Q[i], &ref_QnP[i], &ref_nP[i]);
    }
#endif

    return ok;
}

int
main(void)
{
    const ec_basis_t *basis[4] = { &BASIS_THREE, &BASIS_C, &BASIS_EVEN, &BASIS_ODD_PLUS };
    ec_curve_t curve = CURVE_E0;
    ec_point_51t P[8];
    ec_point_51t Q[8];
    ec_point_51t PQ[8];
    ec_point_51t QnP[8];
    ec_point_51t nP[8];
    ec_point_t ref_QnP[8];
    ec_point_t ref_nP[8];
    fp2_vec_t ixP[8];
    fp2_vec_t ixQ[8];
    fp2_vec_t ixPQ[8];
    fp2_vec_t A24[8];
    int ok = 1;

    ec_curve_normalize_A24(&curve);
    for (int i = 0; i < 8; i++) {
        prepare_lane(&P[i],
                     &Q[i],
                     &PQ[i],
                     &ixP[i],
                     &ixQ[i],
                     &ixPQ[i],
                     &A24[i],
                     &ref_QnP[i],
                     &ref_nP[i],
                     basis[i >> 1],
                     i & 1,
                     THREEpF,
                     THREEpF_bitlen,
                     &curve.A24);
    }

    ladder_8x1x1x1w(QnP, nP, P, Q, PQ, ixP, ixQ, ixPQ, A24, THREEpF, THREEpF_bitlen);

    for (int i = 0; i < 8; i++) {
        ok &= check_lane(i, &QnP[i], &nP[i], &ref_QnP[i], &ref_nP[i]);
    }

#if POKE_TEST_LEVEL == 5
    ladder_8x1x1x1w(P, Q, P, Q, PQ, ixP, ixQ, ixPQ, A24, THREEpF, THREEpF_bitlen);
    for (int i = 0; i < 8; i++) {
        ok &= check_lane(i, &P[i], &Q[i], &ref_QnP[i], &ref_nP[i]);
    }

    ok &= run_weil_ratio_case("THREEpF", &BASIS_THREE, THREEpF, THREEpF_bitlen);
    ok &= run_weil_ratio_case("FIVEpF", &BASIS_C, FIVEpF, FIVEpF_bitlen);
    // BASIS_CHALLENGE is 2-power torsion. Remove the 547 cofactor from the
    // odd basis to obtain the 3^f*5^g torsion required by this pairing case.
    ec_basis_t basis35;
    const digit_t cofactor[NWORDS_ORDER] = { 547 };
#else
    ok &= run_weil_ratio_case("THREEpF", &BASIS_THREE, THREEpF, THREEpF_bitlen);
    ok &= run_weil_ratio_case("FIVEpF", &BASIS_C, FIVEpF, FIVEpF_bitlen);
    // The 3^f*5^g pairing requires odd torsion; BASIS_CHALLENGE is 2-power torsion.
    ec_basis_t basis35;
    const digit_t cofactor[NWORDS_ORDER] = { p_cofactor_for_235fgh[0] };
#endif
    ec_mul(&basis35.P, &curve, cofactor, &BASIS_ODD_PLUS.P);
    ec_mul(&basis35.Q, &curve, cofactor, &BASIS_ODD_PLUS.Q);
    ec_mul(&basis35.PmQ, &curve, cofactor, &BASIS_ODD_PLUS.PmQ);
    ok &= run_weil_ratio_case("THREE_FIVE_pF", &basis35, THREE_FIVE_pF, THREE_FIVE_bitlen);
    ok &= run_cladder4x_case(&BASIS_CHALLENGE, THREE_FIVE_pF, THREE_FIVE_bitlen);

    return ok ? 0 : 1;
}

#undef check_lane
#undef fp2_64to51_local
#undef main
#undef prepare_lane
#undef run_cladder4x_case
#undef run_weil_ratio_case
#undef weil_from_ladder_pair
#undef xz_projective_equal

/* ---- dlog ---- */
#define curve_64to51_local dlog_curve_64to51_local
#define dirty_basis_51_raw dlog_dirty_basis_51_raw
#define dirty_fp2_51_raw dlog_dirty_fp2_51_raw
#define dirty_point_51_raw dlog_dirty_point_51_raw
#define dlog_51_fn_t dlog_dlog_51_fn_t
#define dlog_fn_t dlog_dlog_fn_t
#define ec_basis_64to51_local dlog_ec_basis_64to51_local
#define fp2_64to51_test_local dlog_fp2_64to51_test_local
#define fp2_mul_red_4x_local dlog_fp2_mul_red_4x_local
#define fp2_pow3_4x_local dlog_fp2_pow3_4x_local
#define fp2_pow5_4x_local dlog_fp2_pow5_4x_local
#define fp2_sqr_red_4x_local dlog_fp2_sqr_red_4x_local
#define main dlog_main
#define make_composite_35_generator dlog_make_composite_35_generator
#define make_dlog_input dlog_make_dlog_input
#define make_weil_generator dlog_make_weil_generator
#define pack_fp2_4x_local dlog_pack_fp2_4x_local
#define print_scalar_hex dlog_print_scalar_hex
#define run_case dlog_run_case
#define run_direct_35_4x_case dlog_run_direct_35_4x_case
#define run_direct_51_4x_case dlog_run_direct_51_4x_case
#define run_direct_5e_4x_case dlog_run_direct_5e_4x_case
#define run_direct_pow_chains_4x_case dlog_run_direct_pow_chains_4x_case
#define run_is_one_mask_4x_case dlog_run_is_one_mask_4x_case
#define run_pairing_51_case dlog_run_pairing_51_case
#if POKE_TEST_LEVEL == 1 || POKE_TEST_LEVEL == 3
#define run_tate_51_case dlog_run_tate_51_case
#define tate_coordinates_match dlog_tate_coordinates_match
#endif
#define run_root_inverse_case dlog_run_root_inverse_case
#define scalar_mod_sub dlog_scalar_mod_sub
#define scalars_equal dlog_scalars_equal
#define set_order_minus_small dlog_set_order_minus_small
#define set_small_scalar dlog_set_small_scalar
#define unpack_fp2_4x_local dlog_unpack_fp2_4x_local
#include "curve.h"
#include "fpx.h"

#include <biextension.h>
#include <mp.h>

#include <stdbool.h>

bool fp2_dlog_5e(digit_t *scal, const fp2_t *f, const fp2_t *g, int e);
bool fp2_dlog_3e(digit_t *scal, const fp2_t *f, const fp2_t *g, int e);
bool fp2_dlog_35(digit_t *scal, const fp2_t *f, const fp2_t *g);
bool fp2_dlog_5e_4x(digit_t *scal[4], const fp2_t f[4], const fp2_t *g, int e);
bool fp2_dlog_35_4x(digit_t *scal[4], const fp2_t f[4], const fp2_t *g);
bool fp2_dlog_5e_4x51(digit_t *scal[4], const fp2_vec_t f[4], const fp2_vec_t *g, int e);
bool fp2_dlog_35_4x51(digit_t *scal[4], const fp2_vec_t f[4], const fp2_vec_t *g);
unsigned fp2_is_one_mask_4x_packed(const fp8_t *a);
unsigned fp2_is_one_mask_4x_packed_2p(const fp8_t *a);
void fp2_pow3(fp2_t *a, const fp2_t *b);
void fp2_pow5(fp2_t *a, const fp2_t *b);
void weil_odd(fp2_t *r,
              const digit_t *n,
              const int n_bitlen,
              ec_point_t *P,
              ec_point_t *Q,
              ec_point_t *PQ,
              const ec_point_t *A24);

typedef void (*dlog_fn_t)(digit_t *scalarP1,
                          digit_t *scalarQ1,
                          digit_t *scalarP2,
                          digit_t *scalarQ2,
                          ec_basis_t *PQ,
                          ec_basis_t *basis,
                          ec_curve_t *curve);
typedef void (*dlog_51_fn_t)(digit_t *scalarP1,
                             digit_t *scalarQ1,
                             digit_t *scalarP2,
                             digit_t *scalarQ2,
                             ec_basis_51t *PQ,
                             ec_basis_51t *basis,
                             ec_point_51t *curve);

static void
set_small_scalar(digit_t *scalar, digit_t value)
{
    memset(scalar, 0, NWORDS_ORDER * sizeof(digit_t));
    scalar[0] = value;
}

static void
set_order_minus_small(digit_t *scalar, const digit_t *order, digit_t value)
{
    digit_t small[NWORDS_ORDER];

    set_small_scalar(small, value);
    mp_sub(scalar, order, small, NWORDS_ORDER);
}

static void
scalar_mod_sub(digit_t *out, const digit_t *a, const digit_t *b, const digit_t *order)
{
    digit_t a_tmp[NWORDS_ORDER];
    digit_t b_tmp[NWORDS_ORDER];
    digit_t tmp[NWORDS_ORDER];

    memcpy(a_tmp, a, sizeof(a_tmp));
    memcpy(b_tmp, b, sizeof(b_tmp));
    if (mp_compare(a_tmp, b_tmp, NWORDS_ORDER) >= 0) {
        mp_sub(out, a, b, NWORDS_ORDER);
        return;
    }

    mp_add(tmp, a, order, NWORDS_ORDER);
    mp_sub(out, tmp, b, NWORDS_ORDER);
}

static int
scalars_equal(const digit_t *a, const digit_t *b)
{
    return memcmp(a, b, NWORDS_ORDER * sizeof(digit_t)) == 0;
}

static void
print_scalar_hex(const char *label, const digit_t *a)
{
    printf("%s=0x", label);
    for (int i = NWORDS_ORDER - 1; i >= 0; i--) {
        printf("%016lx", a[i]);
    }
    printf("\n");
}

static void
make_weil_generator(fp2_t *g, const ec_basis_t *source, const digit_t *n, int n_bitlen)
{
    ec_basis_t PQ = *source;
    ec_curve_t curve = CURVE_E0;
    ec_point_t AC;
    ec_point_t A24;

    fp2_copy(&AC.x, &curve.A);
    fp2_copy(&AC.z, &curve.C);
    A24_from_AC(&A24, &AC);
    weil_odd(g, n, n_bitlen, &PQ.P, &PQ.Q, &PQ.PmQ, &A24);
}

static void
make_composite_35_generator(fp2_t *g)
{
    fp2_t g3;
    fp2_t g5;

    make_weil_generator(&g3, &BASIS_THREE, THREEpF, THREEpF_bitlen);
    make_weil_generator(&g5, &BASIS_C, FIVEpF, FIVEpF_bitlen);
    fp2_mul(g, &g3, &g5);
}

static void
pack_fp2_4x_local(fp8_t *packed, const fp2_t a[4])
{
    fp2_vec_t a51[4];

    for (int i = 0; i < 4; i++) {
        mp_64to51(&a51[i].re, &a[i].re);
        mp_64to51(&a51[i].im, &a[i].im);
    }

    for (int i = 0; i < FP51_LIMBS; i++) {
        packed->limb[i] = _SET(a51[0].im[i], a51[0].re[i],
                               a51[1].im[i], a51[1].re[i],
                               a51[2].im[i], a51[2].re[i],
                               a51[3].im[i], a51[3].re[i]);
    }
}

static void
unpack_fp2_4x_local(fp2_t out[4], const fp8_t *packed)
{
    fp2_vec_t out51[4];

    get_channel_8x1w(out51[0].re, packed, 6);
    get_channel_8x1w(out51[0].im, packed, 7);
    get_channel_8x1w(out51[1].re, packed, 4);
    get_channel_8x1w(out51[1].im, packed, 5);
    get_channel_8x1w(out51[2].re, packed, 2);
    get_channel_8x1w(out51[2].im, packed, 3);
    get_channel_8x1w(out51[3].re, packed, 0);
    get_channel_8x1w(out51[3].im, packed, 1);

    for (int i = 0; i < 4; i++) {
        mp_51to64(&out[i].re, &out51[i].re);
        mp_51to64(&out[i].im, &out51[i].im);
    }
}

static void
fp2_mul_red_4x_local(fp8_t *r, const fp8_t *a, const fp8_t *b)
{
    fp2_mul_4x2x1w(r, a, b);
    fp_condsub_8x1w(r, r, P51);
}

static void
fp2_sqr_red_4x_local(fp8_t *r, const fp8_t *a)
{
#if POKE_TEST_LEVEL == 5
    fp2_sqr2p_4x2x1w(r, a);
#else
    fp2_sqr_4x2x1w(r, a);
#endif
    fp_condsub_8x1w(r, r, P51);
}

static void
fp2_pow3_4x_local(fp8_t *r, const fp8_t *a)
{
    fp8_t tmp;

    fp2_sqr_red_4x_local(&tmp, a);
    fp2_mul_red_4x_local(r, &tmp, a);
}

static void
fp2_pow5_4x_local(fp8_t *r, const fp8_t *a)
{
    fp8_t tmp;

    fp2_sqr_red_4x_local(&tmp, a);
    fp2_sqr_red_4x_local(&tmp, &tmp);
    fp2_mul_red_4x_local(r, &tmp, a);
}

static int
run_is_one_mask_4x_case(void)
{
    fp2_t values[4];
    fp8_t packed;
    fp8_t p_all;
    unsigned mask;

    fp2_set_one(&values[0]);
    fp2_copy(&values[1], &BASIS_C.P.x);
    fp2_set_one(&values[2]);
    fp2_copy(&values[3], &BASIS_C.Q.x);

    pack_fp2_4x_local(&packed, values);
    mask = fp2_is_one_mask_4x_packed(&packed);
    if (mask != 0x5) {
        printf("fp2_is_one_mask_4x result=FAIL canonical mask=0x%x\n", mask);
        return 0;
    }

    for (int i = 0; i < FP51_LIMBS; i++) {
        p_all.limb[i] = _SET(P51[i], P51[i],
                             P51[i], P51[i],
                             P51[i], P51[i],
                             P51[i], P51[i]);
    }
    mp_add8x1w(&packed, &packed, &p_all);

    mask = fp2_is_one_mask_4x_packed(&packed);
    if (mask != 0x5) {
        printf("fp2_is_one_mask_4x result=FAIL noncanonical mask=0x%x\n", mask);
        return 0;
    }

    mask = fp2_is_one_mask_4x_packed_2p(&packed);
    if (mask != 0x5) {
        printf("fp2_is_one_mask_4x_2p result=FAIL noncanonical mask=0x%x\n", mask);
        return 0;
    }

    printf("fp2_is_one_mask_4x result=PASS\n");
    printf("fp2_is_one_mask_4x_2p result=PASS\n");
    return 1;
}

static int
run_direct_pow_chains_4x_case(void)
{
    static const digit_t exponents[4] = { 0, 1, 0, 1 };
    fp2_t g;
    fp2_t scalar3[4];
    fp2_t scalar5[4];
    fp8_t vec3;
    fp8_t vec5;

    make_composite_35_generator(&g);

    for (int i = 0; i < 4; i++) {
        digit_t exp[NWORDS_ORDER] = { 0 };

        exp[0] = exponents[i];
        fp2_pow_vartime(&scalar3[i], &g, exp, NWORDS_ORDER);
        fp2_copy(&scalar5[i], &scalar3[i]);
    }

    pack_fp2_4x_local(&vec3, scalar3);
    vec5 = vec3;

    for (int step = 0; step < POWER_OF_3; step++) {
        fp2_t got[4];

        for (int i = 0; i < 4; i++) {
            fp2_pow3(&scalar3[i], &scalar3[i]);
        }
        fp2_pow3_4x_local(&vec3, &vec3);
        unpack_fp2_4x_local(got, &vec3);

        for (int i = 0; i < 4; i++) {
            if (!fp2_is_equal(&got[i], &scalar3[i])) {
                printf("fp2_pow3_4x chain result=FAIL step=%d lane=%d\n", step + 1, i);
                return 0;
            }
        }
    }

    for (int step = 0; step < POWER_OF_5; step++) {
        fp2_t got[4];

        for (int i = 0; i < 4; i++) {
            fp2_pow5(&scalar5[i], &scalar5[i]);
        }
        fp2_pow5_4x_local(&vec5, &vec5);
        unpack_fp2_4x_local(got, &vec5);

        for (int i = 0; i < 4; i++) {
            if (!fp2_is_equal(&got[i], &scalar5[i])) {
                printf("fp2_pow5_4x chain result=FAIL step=%d lane=%d\n", step + 1, i);
                return 0;
            }
        }
    }

    printf("fp2_pow3_4x chain result=PASS\n");
    printf("fp2_pow5_4x chain result=PASS\n");
    return 1;
}

static int
run_root_inverse_case(void)
{
    fp2_t g;
    fp2_t inv;
    fp2_t conj;

    make_composite_35_generator(&g);
    fp2_copy(&inv, &g);
    fp2_inv(&inv);
    fp2_conj(&conj, &g);
    if (!fp2_is_equal(&inv, &conj)) {
        printf("fp2 root inverse result=FAIL\n");
        return 0;
    }

    for (int i = 0; i < POWER_OF_5; i++) {
        fp2_pow5(&g, &g);
    }
    fp2_copy(&inv, &g);
    fp2_inv(&inv);
    fp2_conj(&conj, &g);
    if (!fp2_is_equal(&inv, &conj)) {
        printf("fp2 root inverse after pow5 result=FAIL\n");
        return 0;
    }

    printf("fp2 root inverse result=PASS\n");
    return 1;
}

static int
run_direct_5e_4x_case(void)
{
    static const digit_t offsets[4] = { 7, 17, 103, 409 };
    fp2_t g;
    fp2_t f[4];
    digit_t expected[4][NWORDS_ORDER] = { 0 };
    digit_t got[4][NWORDS_ORDER] = { 0 };
    digit_t *got_ptr[4] = { got[0], got[1], got[2], got[3] };

    make_weil_generator(&g, &BASIS_C, FIVEpF, FIVEpF_bitlen);

    for (int i = 0; i < 4; i++) {
        digit_t exp[NWORDS_ORDER] = { 0 };

        set_order_minus_small(exp, FIVEpF, offsets[i]);
        fp2_pow_vartime(&f[i], &g, exp, NWORDS_ORDER);
        if (!fp2_dlog_5e(expected[i], &f[i], &g, POWER_OF_5)) {
            printf("scalar fp2_dlog_5e result=FAIL\n");
            return 0;
        }
    }

    if (!fp2_dlog_5e_4x(got_ptr, f, &g, POWER_OF_5)) {
        printf("fp2_dlog_5e_4x result=FAIL\n");
        return 0;
    }

    for (int i = 0; i < 4; i++) {
        if (!scalars_equal(got[i], expected[i])) {
            printf("fp2_dlog_5e_4x result=FAIL\n");
            print_scalar_hex("expected", expected[i]);
            print_scalar_hex("got", got[i]);
            return 0;
        }
    }

    printf("fp2_dlog_5e_4x result=PASS\n");
    return 1;
}

static int
run_direct_35_4x_case(void)
{
    static const digit_t offsets[4] = { 7, 17, 103, 409 };
    fp2_t g;
    fp2_t f[4];
    digit_t expected[4][NWORDS_ORDER] = { 0 };
    digit_t got[4][NWORDS_ORDER] = { 0 };
    digit_t *got_ptr[4] = { got[0], got[1], got[2], got[3] };

    make_composite_35_generator(&g);

    for (int i = 0; i < 4; i++) {
        digit_t exp[NWORDS_ORDER] = { 0 };
        fp2_t f3;
        fp2_t g3;
        digit_t a3[NWORDS_ORDER] = { 0 };

        set_order_minus_small(exp, THREE_FIVE_pF, offsets[i]);
        fp2_pow_vartime(&f[i], &g, exp, NWORDS_ORDER);
        fp2_copy(&f3, &f[i]);
        fp2_copy(&g3, &g);
        for (int j = 0; j < POWER_OF_5; j++) {
            fp2_pow5(&f3, &f3);
            fp2_pow5(&g3, &g3);
        }
        if (!fp2_dlog_3e(a3, &f3, &g3, POWER_OF_3)) {
            printf("scalar fp2_dlog_3e component result=FAIL lane=%d\n", i);
            return 0;
        }
        if (!fp2_dlog_35(expected[i], &f[i], &g)) {
            printf("scalar fp2_dlog_35 result=FAIL\n");
            return 0;
        }
    }

    if (!fp2_dlog_35_4x(got_ptr, f, &g)) {
        printf("fp2_dlog_35_4x result=FAIL\n");
        return 0;
    }

    for (int i = 0; i < 4; i++) {
        if (!scalars_equal(got[i], expected[i])) {
            printf("fp2_dlog_35_4x result=FAIL\n");
            print_scalar_hex("expected", expected[i]);
            print_scalar_hex("got", got[i]);
            return 0;
        }
    }

    printf("fp2_dlog_35_4x result=PASS\n");
    return 1;
}

static void
fp2_64to51_test_local(fp2_vec_t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

static int
run_direct_51_4x_case(void)
{
    static const digit_t offsets[4] = { 7, 17, 103, 409 };
    fp2_t g5, g35;
    fp2_t f5[4], f35[4];
    fp2_vec_t g5_51, g35_51;
    fp2_vec_t f5_51[4], f35_51[4];
    digit_t expected5[4][NWORDS_ORDER] = { 0 };
    digit_t expected35[4][NWORDS_ORDER] = { 0 };
    digit_t got5[4][NWORDS_ORDER] = { 0 };
    digit_t got35[4][NWORDS_ORDER] = { 0 };
    digit_t *expected5_ptr[4] = { expected5[0], expected5[1], expected5[2], expected5[3] };
    digit_t *expected35_ptr[4] = { expected35[0], expected35[1], expected35[2], expected35[3] };
    digit_t *got5_ptr[4] = { got5[0], got5[1], got5[2], got5[3] };
    digit_t *got35_ptr[4] = { got35[0], got35[1], got35[2], got35[3] };

    make_weil_generator(&g5, &BASIS_C, FIVEpF, FIVEpF_bitlen);
    make_composite_35_generator(&g35);
    fp2_64to51_test_local(&g5_51, &g5);
    fp2_64to51_test_local(&g35_51, &g35);

    for (int i = 0; i < 4; i++) {
        digit_t exp5[NWORDS_ORDER] = { 0 };
        digit_t exp35[NWORDS_ORDER] = { 0 };

        set_order_minus_small(exp5, FIVEpF, offsets[i]);
        set_order_minus_small(exp35, THREE_FIVE_pF, offsets[i]);
        fp2_pow_vartime(&f5[i], &g5, exp5, NWORDS_ORDER);
        fp2_pow_vartime(&f35[i], &g35, exp35, NWORDS_ORDER);
        fp2_64to51_test_local(&f5_51[i], &f5[i]);
        fp2_64to51_test_local(&f35_51[i], &f35[i]);
    }

    if (!fp2_dlog_5e_4x(expected5_ptr, f5, &g5, POWER_OF_5) ||
        !fp2_dlog_5e_4x51(got5_ptr, f5_51, &g5_51, POWER_OF_5)) {
        printf("fp2_dlog_5e_4x51 result=FAIL\n");
        return 0;
    }
    if (!fp2_dlog_35_4x(expected35_ptr, f35, &g35) ||
        !fp2_dlog_35_4x51(got35_ptr, f35_51, &g35_51)) {
        printf("fp2_dlog_35_4x51 result=FAIL\n");
        return 0;
    }

    for (int i = 0; i < 4; i++) {
        if (!scalars_equal(got5[i], expected5[i])) {
            printf("fp2_dlog_5e_4x51 result=FAIL\n");
            print_scalar_hex("expected", expected5[i]);
            print_scalar_hex("got", got5[i]);
            return 0;
        }
        if (!scalars_equal(got35[i], expected35[i])) {
            printf("fp2_dlog_35_4x51 result=FAIL\n");
            print_scalar_hex("expected", expected35[i]);
            print_scalar_hex("got", got35[i]);
            return 0;
        }
    }

    printf("fp2_dlog_5e_4x51 result=PASS\n");
    printf("fp2_dlog_35_4x51 result=PASS\n");
    return 1;
}

static void
make_dlog_input(ec_basis_t *PQ, ec_basis_t *basis, ec_curve_t *curve, const ec_basis_t *source, const digit_t *order)
{
    digit_t p1[NWORDS_ORDER];
    digit_t q1[NWORDS_ORDER];
    digit_t p2[NWORDS_ORDER];
    digit_t q2[NWORDS_ORDER];
    digit_t pmq_p[NWORDS_ORDER];
    digit_t pmq_q[NWORDS_ORDER];

    *curve = CURVE_E0;
    *PQ = *source;

    set_order_minus_small(p1, order, 7);
    set_order_minus_small(q1, order, 17);
    set_order_minus_small(p2, order, 103);
    set_order_minus_small(q2, order, 409);
    scalar_mod_sub(pmq_p, p1, p2, order);
    scalar_mod_sub(pmq_q, q1, q2, order);

    ec_biscalar_mul(&basis->P, curve, p1, q1, PQ);
    ec_biscalar_mul(&basis->Q, curve, p2, q2, PQ);
    ec_biscalar_mul(&basis->PmQ, curve, pmq_p, pmq_q, PQ);
}

static int
run_case(const char *label, const ec_basis_t *source, dlog_fn_t scalar_fn, dlog_fn_t parallel_fn)
{
    digit_t scalar_p1[NWORDS_ORDER] = { 0 };
    digit_t scalar_q1[NWORDS_ORDER] = { 0 };
    digit_t scalar_p2[NWORDS_ORDER] = { 0 };
    digit_t scalar_q2[NWORDS_ORDER] = { 0 };
    digit_t parallel_p1[NWORDS_ORDER] = { 0 };
    digit_t parallel_q1[NWORDS_ORDER] = { 0 };
    digit_t parallel_p2[NWORDS_ORDER] = { 0 };
    digit_t parallel_q2[NWORDS_ORDER] = { 0 };
    ec_basis_t scalar_pq;
    ec_basis_t scalar_basis;
    ec_curve_t scalar_curve;
    ec_basis_t parallel_pq;
    ec_basis_t parallel_basis;
    ec_curve_t parallel_curve;

    make_dlog_input(&scalar_pq,
                    &scalar_basis,
                    &scalar_curve,
                    source,
                    source == &BASIS_C ? FIVEpF : THREE_FIVE_pF);
    parallel_pq = scalar_pq;
    parallel_basis = scalar_basis;
    parallel_curve = scalar_curve;

    scalar_fn(scalar_p1, scalar_q1, scalar_p2, scalar_q2, &scalar_pq, &scalar_basis, &scalar_curve);
    parallel_fn(parallel_p1, parallel_q1, parallel_p2, parallel_q2, &parallel_pq, &parallel_basis, &parallel_curve);

    if (!scalars_equal(scalar_p1, parallel_p1) ||
        !scalars_equal(scalar_q1, parallel_q1) ||
        !scalars_equal(scalar_p2, parallel_p2) ||
        !scalars_equal(scalar_q2, parallel_q2)) {
        printf("%s result=FAIL\n", label);
        print_scalar_hex("scalar_p1", scalar_p1);
        print_scalar_hex("parallel_p1", parallel_p1);
        print_scalar_hex("scalar_q1", scalar_q1);
        print_scalar_hex("parallel_q1", parallel_q1);
        print_scalar_hex("scalar_p2", scalar_p2);
        print_scalar_hex("parallel_p2", parallel_p2);
        print_scalar_hex("scalar_q2", scalar_q2);
        print_scalar_hex("parallel_q2", parallel_q2);
        return 0;
    }

    printf("%s result=PASS\n", label);
    return 1;
}

static void
ec_basis_64to51_local(ec_basis_51t *dst, const ec_basis_t *src)
{
    ec64to51(&dst->P, &src->P);
    ec64to51(&dst->Q, &src->Q);
    ec64to51(&dst->PmQ, &src->PmQ);
}

static void
curve_64to51_local(ec_point_51t *dst, const ec_curve_t *src)
{
    mp_64to51(&dst->X.re, &src->A.re);
    mp_64to51(&dst->X.im, &src->A.im);
    mp_64to51(&dst->Z.re, &src->C.re);
    mp_64to51(&dst->Z.im, &src->C.im);
}

static void
dirty_fp2_51_raw(fp2_vec_t *x)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        x->re[i] += P51[i];
        x->im[i] += P51[i];
    }
}

static void
dirty_point_51_raw(ec_point_51t *P)
{
    dirty_fp2_51_raw(&P->X);
    dirty_fp2_51_raw(&P->Z);
}

static void
dirty_basis_51_raw(ec_basis_51t *basis)
{
    dirty_point_51_raw(&basis->P);
    dirty_point_51_raw(&basis->Q);
    dirty_point_51_raw(&basis->PmQ);
}

static int
run_pairing_51_case(const char *label,
                    const ec_basis_t *source,
                    dlog_fn_t parallel_fn,
                    dlog_51_fn_t parallel_51_fn,
                    int dirty_raw)
{
    digit_t baseline_p1[NWORDS_ORDER] = { 0 };
    digit_t baseline_q1[NWORDS_ORDER] = { 0 };
    digit_t baseline_p2[NWORDS_ORDER] = { 0 };
    digit_t baseline_q2[NWORDS_ORDER] = { 0 };
    digit_t got_p1[NWORDS_ORDER] = { 0 };
    digit_t got_q1[NWORDS_ORDER] = { 0 };
    digit_t got_p2[NWORDS_ORDER] = { 0 };
    digit_t got_q2[NWORDS_ORDER] = { 0 };
    ec_basis_t pq;
    ec_basis_t basis;
    ec_curve_t curve;
    ec_basis_t baseline_pq;
    ec_basis_t baseline_basis;
    ec_curve_t baseline_curve;
    ec_basis_51t pq51;
    ec_basis_51t basis51;
    ec_point_51t curve51;

    make_dlog_input(&pq,
                    &basis,
                    &curve,
                    source,
                    source == &BASIS_C ? FIVEpF : THREE_FIVE_pF);
    baseline_pq = pq;
    baseline_basis = basis;
    baseline_curve = curve;

    parallel_fn(baseline_p1,
                baseline_q1,
                baseline_p2,
                baseline_q2,
                &baseline_pq,
                &baseline_basis,
                &baseline_curve);

    ec_basis_64to51_local(&pq51, &pq);
    ec_basis_64to51_local(&basis51, &basis);
    curve_64to51_local(&curve51, &curve);
    if (dirty_raw) {
        dirty_basis_51_raw(&pq51);
        dirty_basis_51_raw(&basis51);
        dirty_point_51_raw(&curve51);
    }
    parallel_51_fn(got_p1, got_q1, got_p2, got_q2, &pq51, &basis51, &curve51);

    if (!scalars_equal(baseline_p1, got_p1) ||
        !scalars_equal(baseline_q1, got_q1) ||
        !scalars_equal(baseline_p2, got_p2) ||
        !scalars_equal(baseline_q2, got_q2)) {
        printf("%s result=FAIL\n", label);
        print_scalar_hex("baseline_p1", baseline_p1);
        print_scalar_hex("got_p1", got_p1);
        print_scalar_hex("baseline_q1", baseline_q1);
        print_scalar_hex("got_q1", got_q1);
        print_scalar_hex("baseline_p2", baseline_p2);
        print_scalar_hex("got_p2", got_p2);
        print_scalar_hex("baseline_q2", baseline_q2);
        print_scalar_hex("got_q2", got_q2);
        return 0;
    }

    printf("%s result=PASS\n", label);
    return 1;
}

#if POKE_TEST_LEVEL == 1 || POKE_TEST_LEVEL == 3
static int
tate_coordinates_match(const digit_t *p1,
                       const digit_t *q1,
                       const digit_t *p2,
                       const digit_t *q2,
                       const ec_basis_t *source,
                       const ec_basis_t *target,
                       const ec_curve_t *curve,
                       const digit_t *order)
{
    digit_t p1_minus_p2[NWORDS_ORDER];
    digit_t q1_minus_q2[NWORDS_ORDER];
    ec_point_t reconstructed;

    ec_biscalar_mul(&reconstructed, curve, p1, q1, source);
    if (!ec_is_equal(&reconstructed, &target->P)) {
        return 0;
    }

    ec_biscalar_mul(&reconstructed, curve, p2, q2, source);
    if (!ec_is_equal(&reconstructed, &target->Q)) {
        return 0;
    }

    scalar_mod_sub(p1_minus_p2, p1, p2, order);
    scalar_mod_sub(q1_minus_q2, q1, q2, order);
    ec_biscalar_mul(&reconstructed, curve, p1_minus_p2, q1_minus_q2, source);
    return ec_is_equal(&reconstructed, &target->PmQ);
}

static int
run_tate_51_case(const char *label,
                 const digit_t *order,
                 bool is_5_power)
{
    const tate_ladder_layout_t layouts[2] = {
        TATE_LADDER_8X,
        TATE_LADDER_4X2X
    };
    ec_basis_t source;
    ec_basis_t pq;
    ec_basis_t target;
    ec_curve_t curve = CURVE_E0;

    if (is_5_power) {
        ec_curve_to_basis_5(&source, &curve);
    } else {
        ec_curve_to_basis_35(&source, &curve);
    }
    make_dlog_input(&pq, &target, &curve, &source, order);

    for (size_t i = 0; i < sizeof(layouts) / sizeof(layouts[0]); i++) {
        digit_t p1[NWORDS_ORDER] = { 0 };
        digit_t q1[NWORDS_ORDER] = { 0 };
        digit_t p2[NWORDS_ORDER] = { 0 };
        digit_t q2[NWORDS_ORDER] = { 0 };
        ec_basis_51t pq51;
        ec_basis_51t target51;
        ec_point_51t curve51;
        tate_dlog_profile_t profile;
        bool ok;

        ec_basis_64to51_local(&pq51, &pq);
        ec_basis_64to51_local(&target51, &target);
        curve_64to51_local(&curve51, &curve);

        if (is_5_power) {
            ok = ec_dlog_tate_5_51(p1, q1, p2, q2,
                                   &pq51, &target51, &curve51,
                                   layouts[i], &profile);
        } else {
            ok = ec_dlog_tate_35_51(p1, q1, p2, q2,
                                    &pq51, &target51, &curve51,
                                    layouts[i], &profile);
        }

        if (!ok) {
            printf("%s layout=%s result=FAIL stage=%s\n",
                   label,
                   layouts[i] == TATE_LADDER_8X ? "8x" : "4x2x",
                   profile.recovery == 0 ? "field-dlog" : "recovery");
            return 0;
        }
        if (!tate_coordinates_match(p1, q1, p2, q2,
                                    &pq, &target, &curve, order)) {
            digit_t expected_p1[NWORDS_ORDER];
            digit_t expected_q1[NWORDS_ORDER];
            digit_t expected_p2[NWORDS_ORDER];
            digit_t expected_q2[NWORDS_ORDER];

            printf("%s layout=%s result=FAIL stage=reconstruction\n",
                   label,
                   layouts[i] == TATE_LADDER_8X ? "8x" : "4x2x");
            set_order_minus_small(expected_p1, order, 7);
            set_order_minus_small(expected_q1, order, 17);
            set_order_minus_small(expected_p2, order, 103);
            set_order_minus_small(expected_q2, order, 409);
            print_scalar_hex("expected_p1", expected_p1);
            print_scalar_hex("got_p1", p1);
            print_scalar_hex("expected_q1", expected_q1);
            print_scalar_hex("got_q1", q1);
            print_scalar_hex("expected_p2", expected_p2);
            print_scalar_hex("got_p2", p2);
            print_scalar_hex("expected_q2", expected_q2);
            print_scalar_hex("got_q2", q2);
            return 0;
        }
    }

    printf("%s result=PASS\n", label);
    return 1;
}

#endif
int
main(void)
{
    int ok = 1;

    ok &= run_is_one_mask_4x_case();
    ok &= run_root_inverse_case();
    ok &= run_direct_pow_chains_4x_case();
    ok &= run_direct_5e_4x_case();
    ok &= run_direct_35_4x_case();
    ok &= run_direct_51_4x_case();
#if POKE_TEST_LEVEL == 5
    // Pairing-based 3^f*5^g DLOG requires a basis of that torsion order.
    ec_curve_t curve = CURVE_E0;
    ec_basis_t basis35;
    const digit_t cofactor[NWORDS_ORDER] = { 547 };
#else
    ec_curve_t curve = CURVE_E0;
    // The 3^f*5^g pairing requires odd torsion; BASIS_CHALLENGE is 2-power torsion.
    ec_basis_t basis35;
    const digit_t cofactor[NWORDS_ORDER] = { p_cofactor_for_235fgh[0] };
#endif
    ec_mul(&basis35.P, &curve, cofactor, &BASIS_ODD_PLUS.P);
    ec_mul(&basis35.Q, &curve, cofactor, &BASIS_ODD_PLUS.Q);
    ec_mul(&basis35.PmQ, &curve, cofactor, &BASIS_ODD_PLUS.PmQ);
    ok &= run_case("ec_dlog_weil_5_pairing_parallel",
                   &BASIS_C,
                   ec_dlog_weil_5,
                   ec_dlog_weil_5_pairing_parallel);
    ok &= run_case("ec_dlog_weil_35_pairing_parallel",
                   &basis35,
                   ec_dlog_weil_35,
                   ec_dlog_weil_35_pairing_parallel);
    ok &= run_pairing_51_case("ec_dlog_weil_5_pairing_parallel_51",
                              &BASIS_C,
                              ec_dlog_weil_5_pairing_parallel,
                              ec_dlog_weil_5_pairing_parallel_51,
                              0);
    ok &= run_pairing_51_case("ec_dlog_weil_35_pairing_parallel_51",
                              &basis35,
                              ec_dlog_weil_35_pairing_parallel,
                              ec_dlog_weil_35_pairing_parallel_51,
                              0);
    ok &= run_pairing_51_case("ec_dlog_weil_35_pairing_parallel_51_dirty_raw",
                              &basis35,
                              ec_dlog_weil_35_pairing_parallel,
                              ec_dlog_weil_35_pairing_parallel_51,
                              1);
#if POKE_TEST_LEVEL == 1 || POKE_TEST_LEVEL == 3
    ok &= run_tate_51_case("ec_dlog_tate_5_51",
                           FIVEpF,
                           true);
    ok &= run_tate_51_case("ec_dlog_tate_35_51",
                           THREE_FIVE_pF,
                           false);
#endif

    return ok ? 0 : 1;
}

#undef curve_64to51_local
#undef dirty_basis_51_raw
#undef dirty_fp2_51_raw
#undef dirty_point_51_raw
#undef dlog_51_fn_t
#undef dlog_fn_t
#undef ec_basis_64to51_local
#undef fp2_64to51_test_local
#undef fp2_mul_red_4x_local
#undef fp2_pow3_4x_local
#undef fp2_pow5_4x_local
#undef fp2_sqr_red_4x_local
#undef main
#undef make_composite_35_generator
#undef make_dlog_input
#undef make_weil_generator
#undef pack_fp2_4x_local
#undef print_scalar_hex
#undef run_case
#undef run_direct_35_4x_case
#undef run_direct_51_4x_case
#undef run_direct_5e_4x_case
#undef run_direct_pow_chains_4x_case
#undef run_is_one_mask_4x_case
#undef run_pairing_51_case
#if POKE_TEST_LEVEL == 1 || POKE_TEST_LEVEL == 3
#undef run_tate_51_case
#undef tate_coordinates_match
#endif
#undef run_root_inverse_case
#undef scalar_mod_sub
#undef scalars_equal
#undef set_order_minus_small
#undef set_small_scalar
#undef unpack_fp2_4x_local

/* ---- xdbmul_small ---- */
#define copy_ec_point_local xdbmul_small_copy_ec_point_local
#define expected_kbits1_local xdbmul_small_expected_kbits1_local
#define fp2_64to51_local xdbmul_small_fp2_64to51_local
#define main xdbmul_small_main
#define mask_scalar_to_bits xdbmul_small_mask_scalar_to_bits
#define prepare_inputs xdbmul_small_prepare_inputs
#define run_1x4_case xdbmul_small_run_1x4_case
#define run_2x4_case xdbmul_small_run_2x4_case
#define set_small_scalar xdbmul_small_set_small_scalar
#define test_kats xdbmul_small_test_kats
#define test_protocol_width xdbmul_small_test_protocol_width
#define test_random xdbmul_small_test_random



enum {
    XDBLMUL_SMALL_BITS = POWER_OF_2,
    XDBLMUL_PROTOCOL_BITS = THREE_FIVE_bitlen
};

static void
fp2_64to51_local(fp2_vec_t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

static void
copy_ec_point_local(ec_point_t *dst, const ec_point_t *src)
{
    fp2_copy(&dst->x, &src->x);
    fp2_copy(&dst->z, &src->z);
}

static void
expected_kbits1_local(ec_point_t *dst,
                      const ec_point_t *P,
                      const digit_t *k,
                      const ec_point_t *Q,
                      const digit_t *l,
                      const ec_point_t *PmQ)
{
    const digit_t bitk = k[0] & 1u;
    const digit_t bitl = l[0] & 1u;

    if (bitk == 0 && bitl == 0) {
        ec_point_init(dst);
    } else if (bitk == 1 && bitl == 0) {
        copy_ec_point_local(dst, P);
    } else if (bitk == 0 && bitl == 1) {
        copy_ec_point_local(dst, Q);
    } else {
        copy_ec_point_local(dst, PmQ);
    }
}

static void
mask_scalar_to_bits(digit_t scalar[NWORDS_ORDER], unsigned bits)
{
    const unsigned used_words = (bits + 63u) / 64u;
    const unsigned top_bits = bits - 64u * (used_words - 1u);
    const digit_t top_mask = (top_bits == 64u) ? ~(digit_t)0 : (((digit_t)1 << top_bits) - 1u);

    scalar[used_words - 1u] &= top_mask;
    for (unsigned i = used_words; i < NWORDS_ORDER; i++) {
        scalar[i] = 0;
    }
}

static void
set_small_scalar(digit_t scalar[NWORDS_ORDER], digit_t value)
{
    memset(scalar, 0, sizeof(digit_t) * NWORDS_ORDER);
    scalar[0] = value;
}

static void
prepare_inputs(ec_point_t P[2],
               ec_point_t Q[2],
               ec_point_t PmQ[2],
               ec_point_51t P51[2],
               ec_point_51t Q51[2],
               ec_point_51t PmQ51[2],
               fp2_vec_t A24plus[2],
               fp2_vec_t C24[2],
               ec_curve_t curve[2])
{
    ec_point_t A24;

    for (int lane = 0; lane < 2; lane++) {
        curve[lane] = CURVE_E0;
        AC_to_A24(&A24, &curve[lane]);
        fp2_64to51_local(&A24plus[lane], &A24.x);
        fp2_64to51_local(&C24[lane], &A24.z);
    }

    copy_ec_point_local(&P[0], &BASIS_EVEN.P);
    copy_ec_point_local(&Q[0], &BASIS_EVEN.Q);
    copy_ec_point_local(&PmQ[0], &BASIS_EVEN.PmQ);
    copy_ec_point_local(&P[1], &BASIS_C.P);
    copy_ec_point_local(&Q[1], &BASIS_C.Q);
    copy_ec_point_local(&PmQ[1], &BASIS_C.PmQ);

    for (int lane = 0; lane < 2; lane++) {
        ec64to51(&P51[lane], &P[lane]);
        ec64to51(&Q51[lane], &Q[lane]);
        ec64to51(&PmQ51[lane], &PmQ[lane]);
    }
}

static int
run_1x4_case(const char *name,
             const digit_t k[NWORDS_ORDER],
             const digit_t l[NWORDS_ORDER],
             unsigned kbits)
{
    ec_curve_t curve[2];
    ec_point_t P[2], Q[2], PmQ[2], scalar_R, vector_R64;
    ec_point_51t P_vec[2], Q51[2], PmQ51[2], vector_R51;
    fp2_vec_t A24plus[2], C24[2];
    xdbmul_1x4x2x1w_package_t pack;

    prepare_inputs(P, Q, PmQ, P_vec, Q51, PmQ51, A24plus, C24, curve);
    if (kbits == 1) {
        expected_kbits1_local(&scalar_R, &P[0], k, &Q[0], l, &PmQ[0]);
    } else if (!xDBLMUL_bounded(&scalar_R, &P[0], k, &Q[0], l, &PmQ[0], &curve[0], (int)kbits)) {
        printf("1x4 %s: scalar oracle rejected input\n", name);
        return 0;
    }
    if (!xDBLMUL_1x4x2x1w_prepare(&pack, &P_vec[0], k, &Q51[0], l,
                                  &PmQ51[0], kbits, &A24plus[0], &C24[0])) {
        printf("1x4 %s: prepare rejected input\n", name);
        return 0;
    }
    if (!xDBLMUL_1x4x2x1w(&vector_R51, &pack)) {
        printf("1x4 %s: vector rejected input\n", name);
        return 0;
    }

    {
        const uint64_t *v[4] = { vector_R51.X.re, vector_R51.X.im, vector_R51.Z.re, vector_R51.Z.im };
        for (int c = 0; c < 4; c++) {
            int less = 0, greater = 0;
            for (int i = FP51_LIMBS - 1; i >= 0; i--) {
                if (v[c][i] > FP51_MASK) {
                    printf("xDBLMUL %s: uncarried output\n", name);
                    return 0;
                }
                if (!less && !greater) {
                    less = v[c][i] < P51[i];
                    greater = v[c][i] > P51[i];
                }
            }
            if (!less) {
                printf("xDBLMUL %s: noncanonical output\n", name);
                return 0;
            }
        }
    }
    ec51to64(&vector_R64, &vector_R51);
    if (!ec_is_equal(&scalar_R, &vector_R64)) {
        printf("1x4 %s: mismatch\n", name);
        return 0;
    }

    return 1;
}

static int
run_2x4_case(const char *name,
             const digit_t k[2][NWORDS_ORDER],
             const digit_t l[2][NWORDS_ORDER],
             const unsigned kbits[2])
{
    ec_curve_t curve[2];
    ec_point_t P[2], Q[2], PmQ[2], scalar_R[2], vector_R64[2];
    ec_point_51t P_vec[2], Q51[2], PmQ51[2], vector_R51[2];
    ec_point_51t P_norm[2], Q_norm[2], PpQ_norm[2], PmQ_norm[2];
    fp2_vec_t A24plus[2], C24[2], A_affine[2];

    prepare_inputs(P, Q, PmQ, P_vec, Q51, PmQ51, A24plus, C24, curve);
    for (int lane = 0; lane < 2; lane++) {
        if (kbits[lane] == 1) {
            expected_kbits1_local(&scalar_R[lane], &P[lane], k[lane], &Q[lane],
                                  l[lane], &PmQ[lane]);
        } else if (!xDBLMUL_bounded(&scalar_R[lane], &P[lane], k[lane], &Q[lane], l[lane],
                                    &PmQ[lane], &curve[lane], (int)kbits[lane])) {
            printf("2x4 %s lane %d: scalar oracle rejected input\n", name, lane);
            return 0;
        }
    }
    if (!xDBLMUL_2x4x1x1w_prepare(P_norm, Q_norm, PpQ_norm, PmQ_norm, A_affine,
                                      P_vec, Q51, PmQ51, A24plus, C24)) {
        printf("2x4 %s: prepare rejected input\n", name);
        return 0;
    }
    if (!xDBLMUL_2x4x1x1w(vector_R51, P_norm, k, Q_norm, l, PpQ_norm,
                          PmQ_norm, kbits, A_affine)) {
        printf("2x4 %s: vector rejected input\n", name);
        return 0;
    }

    for (int lane = 0; lane < 2; lane++) {
        {
            const uint64_t *v[4] = { vector_R51[lane].X.re, vector_R51[lane].X.im,
                                     vector_R51[lane].Z.re, vector_R51[lane].Z.im };
            for (int c = 0; c < 4; c++) {
                int less = 0, greater = 0;
                for (int i = FP51_LIMBS - 1; i >= 0; i--) {
                    if (v[c][i] > FP51_MASK) {
                        printf("xDBLMUL %s: uncarried output\n", name);
                        return 0;
                    }
                    if (!less && !greater) {
                        less = v[c][i] < P51[i];
                        greater = v[c][i] > P51[i];
                    }
                }
                if (!less) {
                    printf("xDBLMUL %s: noncanonical output\n", name);
                    return 0;
                }
            }
        }
        ec51to64(&vector_R64[lane], &vector_R51[lane]);
        if (!ec_is_equal(&scalar_R[lane], &vector_R64[lane])) {
            printf("2x4 %s lane %d: mismatch\n", name, lane);
            return 0;
        }
    }

    return 1;
}

static int
test_kats(void)
{
    digit_t k[2][NWORDS_ORDER], l[2][NWORDS_ORDER];
    unsigned kbits[2] = { XDBLMUL_SMALL_BITS, XDBLMUL_SMALL_BITS };

    /* Force either xADD output coordinate to zero, in every packed point.
     * P=Q gives Z=0; (X_Q:Z_Q)=(Z_P:X_P) gives X=0. Inputs are nonzero. */
    for (unsigned coord = 0; coord < 2; coord++) {
        for (unsigned bad = 0; bad < 4; bad++) {
            ec_curve_t curve[2];
            ec_point_t P[2], Q[2], D[2], exceptional;
            ec_point_51t pv[4], qv[4], dv[4], out[4];
            ec_point_51t pn[2], qn[2], sn[2], dn[2];
            fp2_vec_t a[4], c[4], affine[2];
            digit_t km[4][NWORDS_ORDER] = {{0}}, lm[4][NWORDS_ORDER] = {{0}};
            xdbmul_1x4x2x1w_package_t pack;

            prepare_inputs(P, Q, D, pv, qv, dv, a, c, curve);
            for (unsigned lane = 0; lane < 4; lane++) {
                if (lane >= 2) {
                    pv[lane] = pv[lane - 2]; qv[lane] = qv[lane - 2];
                    dv[lane] = dv[lane - 2];
                    a[lane] = a[lane - 2]; c[lane] = c[lane - 2];
                }
                km[lane][0] = 2; lm[lane][0] = 4;
            }
            exceptional = P[bad % 2];
            if (coord == 0) {
                exceptional.x = P[bad % 2].z;
                exceptional.z = P[bad % 2].x;
            }
            ec64to51(&qv[bad], &exceptional);
            if (xDBLMUL_1x4x2x1w_prepare(&pack, &pv[bad], km[bad],
                                         &qv[bad], lm[bad], &dv[bad], 8,
                                         &a[bad], &c[bad]) ||
                xDBLMUL_2x4x1x1w_prepare(pn, qn, sn, dn, affine,
                                         &pv[bad & 2u], &qv[bad & 2u],
                                         &dv[bad & 2u], &a[bad & 2u], &c[bad & 2u]) ||
                xDBLMUL_4x1x2x1w(out, pv, km, qv, lm, dv, 8, a, c)) {
                printf("FAIL (xADD zero coordinate=%u point=%u)\n", coord, bad);
                return 0;
            }
        }
    }

    set_small_scalar(k[0], 2);
    set_small_scalar(l[0], 4);
    set_small_scalar(k[1], 7);
    set_small_scalar(l[1], 5);

    if (!run_1x4_case("both-even", k[0], l[0], XDBLMUL_SMALL_BITS)) {
        return 0;
    }
    if (!run_1x4_case("both-odd", k[1], l[1], XDBLMUL_SMALL_BITS)) {
        return 0;
    }
    if (!run_2x4_case("parity-mix", k, l, kbits)) {
        return 0;
    }

    /* Opposite lane patterns exercise q, next_b1, and both difference selectors
     * across word boundaries and at the first/last recoded bits. */
    const digit_t patterns[4] = { UINT64_C(0), UINT64_MAX,
                                 UINT64_C(0xaaaaaaaaaaaaaaaa), UINT64_C(0x5555555555555555) };
    kbits[0] = kbits[1] = XDBLMUL_PROTOCOL_BITS;
    for (unsigned a = 0; a < 4; a++) {
        for (unsigned b = 0; b < 4; b++) {
            for (unsigned lane = 0; lane < 2; lane++) {
                for (unsigned w = 0; w < NWORDS_ORDER; w++) {
                    k[lane][w] = patterns[a ^ (3 * lane)];
                    l[lane][w] = patterns[b ^ (3 * lane)];
                }
                mask_scalar_to_bits(k[lane], XDBLMUL_PROTOCOL_BITS);
                mask_scalar_to_bits(l[lane], XDBLMUL_PROTOCOL_BITS);
                k[lane][0] |= 2;
                l[lane][0] |= 2;
                if (!run_1x4_case("routing-pattern", k[lane], l[lane], XDBLMUL_PROTOCOL_BITS)) {
                    return 0;
                }
            }
            if (!run_2x4_case("routing-pattern", k, l, kbits)) {
                return 0;
            }
        }
    }

    kbits[0] = 1;
    kbits[1] = 1;
    set_small_scalar(k[0], 0);
    set_small_scalar(l[0], 1);
    set_small_scalar(k[1], 1);
    set_small_scalar(l[1], 1);

    if (!run_1x4_case("kbits1", k[0], l[0], 1)) {
        return 0;
    }
    return run_2x4_case("kbits1", k, l, kbits);
}

static int
test_random(unsigned loops)
{
    digit_t k[2][NWORDS_ORDER], l[2][NWORDS_ORDER];
    unsigned kbits[2] = { XDBLMUL_SMALL_BITS, XDBLMUL_SMALL_BITS };

    for (unsigned round = 0; round < loops; round++) {
        for (int lane = 0; lane < 2; lane++) {
            randombytes((unsigned char *)k[lane], sizeof(k[lane]));
            randombytes((unsigned char *)l[lane], sizeof(l[lane]));
            mask_scalar_to_bits(k[lane], XDBLMUL_SMALL_BITS);
            mask_scalar_to_bits(l[lane], XDBLMUL_SMALL_BITS);
            k[lane][0] |= 2;
            l[lane][0] |= 2;
        }

        if (!run_1x4_case("random", k[0], l[0], XDBLMUL_SMALL_BITS)) {
            printf("1x4 random round %u failed\n", round);
            return 0;
        }
        if (!run_2x4_case("random", k, l, kbits)) {
            printf("2x4 random round %u failed\n", round);
            return 0;
        }
    }

    return 1;
}

static int
test_protocol_width(unsigned loops)
{
    digit_t k[2][NWORDS_ORDER], l[2][NWORDS_ORDER];
    unsigned kbits[2] = { XDBLMUL_PROTOCOL_BITS, XDBLMUL_PROTOCOL_BITS };

    for (unsigned round = 0; round < loops; round++) {
        for (int lane = 0; lane < 2; lane++) {
            randombytes((unsigned char *)k[lane], sizeof(k[lane]));
            randombytes((unsigned char *)l[lane], sizeof(l[lane]));
            mask_scalar_to_bits(k[lane], XDBLMUL_PROTOCOL_BITS);
            mask_scalar_to_bits(l[lane], XDBLMUL_PROTOCOL_BITS);
            k[lane][0] |= 2;
            l[lane][0] |= 2;
        }

        if (!run_1x4_case("three-five-width", k[0], l[0], XDBLMUL_PROTOCOL_BITS)) {
            printf("1x4 protocol-width round %u failed\n", round);
            return 0;
        }
        if (!run_2x4_case("three-five-width", k, l, kbits)) {
            printf("2x4 protocol-width round %u failed\n", round);
            return 0;
        }
    }

    return 1;
}

int
main(int argc, char **argv)
{
    unsigned loops = 20;
    unsigned protocol_loops;

    if (argc > 1) {
        loops = (unsigned)atoi(argv[1]);
    }
    protocol_loops = (loops < 3) ? loops : 3;

    if (!test_kats()) {
        return 1;
    }
    if (!test_random(loops)) {
        return 1;
    }
    if (!test_protocol_width(protocol_loops)) {
        return 1;
    }

    printf("xDBLMUL_1x4x2x1w / xDBLMUL_2x4x1x1w correctness: PASS (%u random rounds, %u protocol-width rounds)\n",
           loops, protocol_loops);
    return 0;
}

#undef copy_ec_point_local
#undef expected_kbits1_local
#undef fp2_64to51_local
#undef main
#undef mask_scalar_to_bits
#undef prepare_inputs
#undef run_1x4_case
#undef run_2x4_case
#undef set_small_scalar
#undef test_kats
#undef test_protocol_width
#undef test_random

/* ---- xdbmul_4x ---- */
#define copy_ec_point_local xdbmul_4x_copy_ec_point_local
#define fp2_64to51_local xdbmul_4x_fp2_64to51_local
#define main xdbmul_4x_main
#define mask_scalar_to_bits xdbmul_4x_mask_scalar_to_bits
#define prepare_vectors xdbmul_4x_prepare_vectors
#define run_case xdbmul_4x_run_case
#define set_small_scalar xdbmul_4x_set_small_scalar
#define test_parity_kats xdbmul_4x_test_parity_kats
#define test_random xdbmul_4x_test_random



#include <gmp.h>

static int
xdbmul4_range(const vfp2_t *a)
{
    mpz_t p, value;
    uint64_t limbs[FP51_LIMBS];
    int ok = 1;
    mpz_inits(p, value, NULL);
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        mpz_mul_2exp(p, p, 51);
        mpz_add_ui(p, p, P51[i]);
    }
    mpz_mul_2exp(p, p, 1);
    for (int component = 0; component < 2; component++) {
        const fp8_t *v = component ? &a->im : &a->re;
        for (int lane = 0; lane < 8; lane++) {
            get_channel_8x1w(limbs, v, lane);
            mpz_set_ui(value, 0);
            for (int i = FP51_LIMBS - 1; i >= 0; i--) {
                ok &= limbs[i] <= ((UINT64_C(1) << 51) - 1);
                mpz_mul_2exp(value, value, 51);
                mpz_add_ui(value, value, limbs[i]);
            }
            ok &= mpz_cmp(value, p) < 0;
        }
    }
    mpz_clears(p, value, NULL);
    return ok;
}

// Raw Montgomery representatives at both sides of p and the [2p] boundary.
static int
xdbmul4_boundaries(void)
{
    mpz_t prime, values[7], word;
    ec_point_51t raw[4][4], output[4];
    vfp2_t packed[4], result;
    mpz_inits(prime, word, NULL);
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        mpz_mul_2exp(prime, prime, 51);
        mpz_add_ui(prime, prime, P51[i]);
    }
    for (int i = 0; i < 7; i++) mpz_init(values[i]);
    mpz_set_ui(values[0], 0);
    mpz_set_ui(values[1], 1);
    mpz_sub_ui(values[2], prime, 1);
    mpz_set(values[3], prime);
    mpz_add_ui(values[4], prime, 1);
    mpz_mul_2exp(values[5], prime, 1);
    mpz_sub_ui(values[5], values[5], 2);
    mpz_add_ui(values[6], values[5], 1);

    for (int round = 0; round < 7; round++) {
        for (int input = 0; input < 4; input++) {
            for (int lane = 0; lane < 4; lane++) {
                uint64_t *parts[4] = { raw[input][lane].X.re, raw[input][lane].X.im,
                                       raw[input][lane].Z.re, raw[input][lane].Z.im };
                for (int component = 0; component < 4; component++) {
                    mpz_set(word, values[(round + input + lane + component) % 7]);
                    for (int limb = 0; limb < FP51_LIMBS; limb++) {
                        parts[component][limb] = mpz_get_ui(word) & FP51_MASK;
                        mpz_tdiv_q_2exp(word, word, 51);
                    }
                }
            }
            vec_ec_pack_eval4_local(&packed[input], raw[input]);
        }
        // Input 3 supplies (A+2C,4C). Test formulas even for arbitrary coordinates.
        for (int operation = 0; operation < 2; operation++) {
            for (int alias = -1; alias < (operation ? 2 : 3); alias++) {
                vfp2_t inputs[4];
                memcpy(inputs, packed, sizeof(inputs));
                int dst_slot = alias < 0 ? -1 : (operation && alias == 1 ? 3 : alias);
                vfp2_t *dst = dst_slot < 0 ? &result : &inputs[dst_slot];
                if (operation) xDBL_4x2x1x1w(dst, &inputs[0], &inputs[3]);
                else xADD_4x2x1x1w(dst, &inputs[0], &inputs[1], &inputs[2]);
                if (!xdbmul4_range(dst)) {
                    printf("packed formula range failure round=%d op=%d alias=%d\n",
                           round, operation, alias);
                    goto fail;
                }
                vec_ec_unpack_eval4_local(output, dst);
                for (int lane = 0; lane < 4; lane++) {
                    ec_point_t P, Q, D, A24, expected, actual;
                    ec51to64(&P, &raw[0][lane]);
                    ec51to64(&Q, &raw[1][lane]);
                    ec51to64(&D, &raw[2][lane]);
                    ec51to64(&A24, &raw[3][lane]);
                    ec51to64(&actual, &output[lane]);
                    if (operation) xDBL_A24(&expected, &P, &A24);
                    else xADD(&expected, &P, &Q, &D);
                    if (!fp2_is_equal(&expected.x, &actual.x) ||
                        !fp2_is_equal(&expected.z, &actual.z)) {
                        printf("packed formula oracle failure round=%d op=%d lane=%d alias=%d\n",
                               round, operation, lane, alias);
                        goto fail;
                    }
                }
            }
        }
#if POKE_TEST_LEVEL == 5
        /* The independent four-way xADD keeps M and S8 outputs above 2p
         * until its final multiplication. Exercise every input lane with
         * noncanonical representatives and exact P/Q output aliasing. */
        for (int alias = -1; alias < 2; alias++) {
            fp8_t px[3], pz[3], rx, rz;
            for (int input = 0; input < 3; input++) {
                for (int limb = 0; limb < FP51_LIMBS; limb++) {
                    uint64_t x[8], z[8];
                    for (int lane = 0; lane < 4; lane++) {
                        x[2 * lane] = raw[input][lane].X.re[limb];
                        x[2 * lane + 1] = raw[input][lane].X.im[limb];
                        z[2 * lane] = raw[input][lane].Z.re[limb];
                        z[2 * lane + 1] = raw[input][lane].Z.im[limb];
                    }
                    memcpy(&px[input].limb[limb], x, sizeof(x));
                    memcpy(&pz[input].limb[limb], z, sizeof(z));
                }
            }
            fp8_t *dst_x = alias < 0 ? &rx : &px[alias];
            fp8_t *dst_z = alias < 0 ? &rz : &pz[alias];
            xADD_4x1x2x1w(dst_x, dst_z, &px[0], &pz[0], &px[1], &pz[1], &px[2], &pz[2]);
            result.re = *dst_x;
            result.im = *dst_z;
            if (!xdbmul4_range(&result)) {
                printf("four-way xADD range failure round=%d alias=%d\n", round, alias);
                goto fail;
            }
            for (int lane = 0; lane < 4; lane++) {
                ec_point_t P, Q, D, expected, actual;
                get_channel_8x1w(output[lane].X.re, dst_x, 2 * lane);
                get_channel_8x1w(output[lane].X.im, dst_x, 2 * lane + 1);
                get_channel_8x1w(output[lane].Z.re, dst_z, 2 * lane);
                get_channel_8x1w(output[lane].Z.im, dst_z, 2 * lane + 1);
                ec51to64(&P, &raw[0][lane]);
                ec51to64(&Q, &raw[1][lane]);
                ec51to64(&D, &raw[2][lane]);
                ec51to64(&actual, &output[lane]);
                xADD(&expected, &P, &Q, &D);
                if (!fp2_is_equal(&expected.x, &actual.x) ||
                    !fp2_is_equal(&expected.z, &actual.z)) {
                    printf("four-way xADD oracle failure round=%d lane=%d alias=%d\n",
                           round, lane, alias);
                    goto fail;
                }
            }
        }
#endif
    }
    for (int i = 0; i < 7; i++) mpz_clear(values[i]);
    mpz_clears(prime, word, NULL);
    return 1;
fail:
    for (int i = 0; i < 7; i++) mpz_clear(values[i]);
    mpz_clears(prime, word, NULL);
    return 0;
}

static void
xdbmul4_add_p(vfp2_t *a)
{
    for (int component = 0; component < 2; component++) {
        fp8_t *v = component ? &a->im : &a->re;
        __m512i carry = VZERO;
        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i sum = VADD(VADD(v->limb[i], VSET1(P51[i])), carry);
            carry = VSRA(sum, 51);
            v->limb[i] = VAND(sum, VSET1((UINT64_C(1) << 51) - 1));
        }
    }
}

enum {
    XDBLMUL4_LANES = 4,
    XDBLMUL4_BITS = POWER_OF_2
};

static void
fp2_64to51_local(fp2_vec_t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

static void
copy_ec_point_local(ec_point_t *dst, const ec_point_t *src)
{
    fp2_copy(&dst->x, &src->x);
    fp2_copy(&dst->z, &src->z);
}

static void
mask_scalar_to_bits(digit_t scalar[NWORDS_ORDER], unsigned bits)
{
    const unsigned used_words = (bits + 63u) / 64u;
    const unsigned top_bits = bits - 64u * (used_words - 1u);
    const digit_t top_mask = (top_bits == 64u) ? ~(digit_t)0 : (((digit_t)1 << top_bits) - 1u);

    scalar[used_words - 1u] &= top_mask;
    for (unsigned i = used_words; i < NWORDS_ORDER; i++) {
        scalar[i] = 0;
    }
}

static void
set_small_scalar(digit_t scalar[NWORDS_ORDER], digit_t value)
{
    memset(scalar, 0, sizeof(digit_t) * NWORDS_ORDER);
    scalar[0] = value;
}

static int
prepare_vectors(ec_point_t P[XDBLMUL4_LANES],
                ec_point_t Q[XDBLMUL4_LANES],
                ec_point_t PmQ[XDBLMUL4_LANES],
                ec_point_51t points_P51[XDBLMUL4_LANES],
                ec_point_51t Q51[XDBLMUL4_LANES],
                ec_point_51t PmQ51[XDBLMUL4_LANES],
                fp2_vec_t A24plus[XDBLMUL4_LANES],
                fp2_vec_t C24[XDBLMUL4_LANES],
                ec_curve_t curve[XDBLMUL4_LANES])
{
    ec_point_t A24;

    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
        curve[lane] = CURVE_E0;
        AC_to_A24(&A24, &curve[lane]);
        fp2_64to51_local(&A24plus[lane], &A24.x);
        fp2_64to51_local(&C24[lane], &A24.z);
    }

    copy_ec_point_local(&P[0], &BASIS_EVEN.P);
    copy_ec_point_local(&Q[0], &BASIS_EVEN.Q);
    copy_ec_point_local(&PmQ[0], &BASIS_EVEN.PmQ);
    copy_ec_point_local(&P[1], &BASIS_EVEN.Q);
    copy_ec_point_local(&Q[1], &BASIS_EVEN.P);
    copy_ec_point_local(&PmQ[1], &BASIS_EVEN.PmQ);
    copy_ec_point_local(&P[2], &BASIS_C.P);
    copy_ec_point_local(&Q[2], &BASIS_C.Q);
    copy_ec_point_local(&PmQ[2], &BASIS_C.PmQ);
    copy_ec_point_local(&P[3], &BASIS_C.Q);
    copy_ec_point_local(&Q[3], &BASIS_C.P);
    copy_ec_point_local(&PmQ[3], &BASIS_C.PmQ);

    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
        ec64to51(&points_P51[lane], &P[lane]);
        ec64to51(&Q51[lane], &Q[lane]);
        ec64to51(&PmQ51[lane], &PmQ[lane]);
    }

    return 1;
}

static int
run_case(const char *name,
         digit_t k[XDBLMUL4_LANES][NWORDS_ORDER],
         digit_t l[XDBLMUL4_LANES][NWORDS_ORDER],
         unsigned kbits)
{
    ec_curve_t curve[XDBLMUL4_LANES];
    ec_point_t P[XDBLMUL4_LANES], Q[XDBLMUL4_LANES], PmQ[XDBLMUL4_LANES];
    ec_point_t scalar_R[XDBLMUL4_LANES], vector_R64[XDBLMUL4_LANES], packed_R64[XDBLMUL4_LANES];
    ec_point_51t points_P51[XDBLMUL4_LANES], Q51[XDBLMUL4_LANES], PmQ51[XDBLMUL4_LANES];
    ec_point_51t vector_R51[XDBLMUL4_LANES], packed_R51[XDBLMUL4_LANES], A24_51[XDBLMUL4_LANES];
    fp2_vec_t A24plus[XDBLMUL4_LANES], C24[XDBLMUL4_LANES];
    vfp2_t vP, vQ, vxPQ, vA24plus_C24, vS;

    prepare_vectors(P, Q, PmQ, points_P51, Q51, PmQ51, A24plus, C24, curve);
    if (strcmp(name, "mixed-curves") == 0) {
        ec_isog_odd_t phi;
        ec_curve_t image;
        ec_point_t points[12];
        phi.curve = CURVE_E0;
        phi.ker_plus = BASIS_THREE.P;
        ec_set_zero(&phi.ker_minus);
        for (int i = 0; i < P_LEN + M_LEN; i++) phi.degree[i] = 0;
        phi.degree[0] = POWER_OF_3;
        for (int lane = 0; lane < 4; lane++) {
            points[3*lane] = P[lane];
            points[3*lane+1] = Q[lane];
            points[3*lane+2] = PmQ[lane];
        }
        ec_eval_three(&image, &phi, points, 12);
        if (fp2_is_zero(&image.A)) return 0;
        for (int lane = 1; lane < 4; lane += 2) {
            ec_point_t A24;
            P[lane] = points[3*lane];
            Q[lane] = points[3*lane+1];
            PmQ[lane] = points[3*lane+2];
            curve[lane] = image;
            ec_curve_normalize_A24(&curve[lane]); // scalar biladder requires cached affine A24.
            ec64to51(&points_P51[lane], &P[lane]);
            ec64to51(&Q51[lane], &Q[lane]);
            ec64to51(&PmQ51[lane], &PmQ[lane]);
            AC_to_A24(&A24, &curve[lane]);
            fp2_64to51_local(&A24plus[lane], &A24.x);
            fp2_64to51_local(&C24[lane], &A24.z);
        }
    }

    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
        if (!xDBLMUL_bounded(&scalar_R[lane], &P[lane], k[lane], &Q[lane], l[lane],
                             &PmQ[lane], &curve[lane], (int)kbits)) {
            printf("case %s lane %d: scalar oracle rejected input\n", name, lane);
            return 0;
        }
    }

    if (!xDBLMUL_4x1x2x1w(vector_R51, points_P51, k, Q51, l, PmQ51, kbits, A24plus, C24)) {
        printf("case %s: vector xDBLMUL_4x rejected input\n", name);
        return 0;
    }

    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
        A24_51[lane].X = A24plus[lane];
        A24_51[lane].Z = C24[lane];
    }
    vec_ec_pack_eval4_local(&vP, points_P51);
    vec_ec_pack_eval4_local(&vQ, Q51);
    vec_ec_pack_eval4_local(&vxPQ, PmQ51);
    vec_ec_pack_eval4_local(&vA24plus_C24, A24_51);
    xDBLMUL_4x2x1x1w(&vS, &vP, k, &vQ, l, &vxPQ, kbits, &vA24plus_C24);
    vec_ec_unpack_eval4_local(packed_R51, &vS);
    if (!xdbmul4_range(&vS)) {
        printf("case %s: packed output exceeds carried [2p] contract\n", name);
        return 0;
    }

    for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
        ec51to64(&vector_R64[lane], &vector_R51[lane]);
        if (!ec_is_equal(&scalar_R[lane], &vector_R64[lane])) {
            printf("case %s lane %d: mismatch\n", name, lane);
            return 0;
        }
        ec51to64(&packed_R64[lane], &packed_R51[lane]);
        if (!ec_is_equal(&scalar_R[lane], &packed_R64[lane])) {
            printf("case %s packed lane %d: mismatch\n", name, lane);
            return 0;
        }
    }

    for (int alias = 0; alias < 4; alias++) {
        vfp2_t pp = vP, qq = vQ, dd = vxPQ, aa = vA24plus_C24;
        vfp2_t *dst = alias == 0 ? &pp : (alias == 1 ? &qq : (alias == 2 ? &dd : &aa));
        xDBLMUL_4x2x1x1w(dst, &pp, k, &qq, l, &dd, kbits, &aa);
        vec_ec_unpack_eval4_local(packed_R51, dst);
        if (!xdbmul4_range(dst)) return 0;
        for (int lane = 0; lane < 4; lane++) {
            ec51to64(&packed_R64[lane], &packed_R51[lane]);
            if (!ec_is_equal(&scalar_R[lane], &packed_R64[lane])) {
                printf("case %s alias %d lane %d: mismatch\n", name, alias, lane);
                return 0;
            }
        }
    }
    fp_condsub_8x1w(&vP.re, &vP.re, P51);
    fp_condsub_8x1w(&vP.im, &vP.im, P51);
    fp_condsub_8x1w(&vQ.re, &vQ.re, P51);
    fp_condsub_8x1w(&vQ.im, &vQ.im, P51);
    fp_condsub_8x1w(&vxPQ.re, &vxPQ.re, P51);
    fp_condsub_8x1w(&vxPQ.im, &vxPQ.im, P51);
    fp_condsub_8x1w(&vA24plus_C24.re, &vA24plus_C24.re, P51);
    fp_condsub_8x1w(&vA24plus_C24.im, &vA24plus_C24.im, P51);
    xdbmul4_add_p(&vP); xdbmul4_add_p(&vQ);
    xdbmul4_add_p(&vxPQ); xdbmul4_add_p(&vA24plus_C24);
    xDBLMUL_4x2x1x1w(&vS, &vP, k, &vQ, l, &vxPQ, kbits, &vA24plus_C24);
    vec_ec_unpack_eval4_local(packed_R51, &vS);
    if (!xdbmul4_range(&vS)) return 0;
    for (int lane = 0; lane < 4; lane++) {
        ec51to64(&packed_R64[lane], &packed_R51[lane]);
        if (!ec_is_equal(&scalar_R[lane], &packed_R64[lane])) {
            printf("case %s lazy lane %d: mismatch\n", name, lane);
            return 0;
        }
    }
    return 1;
}

static int
test_parity_kats(void)
{
    digit_t k[XDBLMUL4_LANES][NWORDS_ORDER];
    digit_t l[XDBLMUL4_LANES][NWORDS_ORDER];

    set_small_scalar(k[0], 2);
    set_small_scalar(l[0], 4);
    set_small_scalar(k[1], 2);
    set_small_scalar(l[1], 5);
    set_small_scalar(k[2], 7);
    set_small_scalar(l[2], 4);
    set_small_scalar(k[3], 7);
    set_small_scalar(l[3], 5);

    return run_case("parity-kats", k, l, XDBLMUL4_BITS);
}

static int
test_random(unsigned loops)
{
    digit_t k[XDBLMUL4_LANES][NWORDS_ORDER];
    digit_t l[XDBLMUL4_LANES][NWORDS_ORDER];

    for (unsigned round = 0; round < loops; round++) {
        for (int lane = 0; lane < XDBLMUL4_LANES; lane++) {
            randombytes((unsigned char *)k[lane], sizeof(k[lane]));
            randombytes((unsigned char *)l[lane], sizeof(l[lane]));
            mask_scalar_to_bits(k[lane], THREEpF_bitlen);
            mask_scalar_to_bits(l[lane], THREEpF_bitlen);
            k[lane][0] |= 2;
            l[lane][0] |= 2;
        }

        if (!run_case("random-long", k, l, THREEpF_bitlen)) {
            printf("random round %u failed\n", round);
            return 0;
        }
    }

    return 1;
}

int
main(int argc, char **argv)
{
    unsigned loops = 20;

    if (argc > 1) {
        loops = (unsigned)atoi(argv[1]);
    }

    if (!xdbmul4_boundaries()) return 1;
    {
        digit_t k[4][NWORDS_ORDER] = {{0}}, l[4][NWORDS_ORDER] = {{0}};
        k[1][0] = 1; l[2][0] = 1; k[3][0] = 1; l[3][0] = 1;
        if (!run_case("zero-and-one-bit", k, l, 1)) return 1;
        for (int lane = 0; lane < 4; lane++) { k[lane][0] = 11+lane; l[lane][0] = 21+lane; }
        if (!run_case("mixed-curves", k, l, THREEpF_bitlen)) return 1;
    }

    if (!test_parity_kats()) {
        return 1;
    }

    if (!test_random(loops)) {
        return 1;
    }

    printf("xDBLMUL_4x1x2x1w / xDBLMUL_4x2x1x1w correctness: PASS (%u random rounds)\n", loops);
    return 0;
}

#undef copy_ec_point_local
#undef fp2_64to51_local
#undef main
#undef mask_scalar_to_bits
#undef prepare_vectors
#undef run_case
#undef set_small_scalar
#undef test_parity_kats
#undef test_random

/* ---- biscalar ---- */
#define assert_scalar_in_contract biscalar_assert_scalar_in_contract
#define capture_mismatch biscalar_capture_mismatch
#define cmp_point biscalar_cmp_point
#define compare_recoding_case biscalar_compare_recoding_case
#define copy_ec_point biscalar_copy_ec_point
#define fp2_51to64_local biscalar_fp2_51to64_local
#define fp2_64to51_local biscalar_fp2_64to51_local
#define generate_random_scalar biscalar_generate_random_scalar
#define generate_random_scalar_masked biscalar_generate_random_scalar_masked
#define kat_vector_t biscalar_kat_vector_t
#define main biscalar_main
#define mask_scalar_to_bits biscalar_mask_scalar_to_bits
#if POKE_TEST_LEVEL == 5
#define mask_scalar_to_nbits biscalar_mask_scalar_to_nbits
#endif
#define print_point biscalar_print_point
#define recode_scalar_style biscalar_recode_scalar_style
#define recode_vector_style biscalar_recode_vector_style
#define test_biscalar_8x biscalar_test_biscalar_8x
#define test_kat_vector biscalar_test_kat_vector
#define test_recoding_comparison biscalar_test_recoding_comparison
/**
 * @file biscalar-8x-test.c
 * @brief Isolated test for vec_biscalar_8x1w vs xDBLMUL
 *
 * This test isolates the biscalar comparison to debug vector/scalar mismatch.
 */



// Common includes

// Scalar implementation (RADIX-64)

// Precomputed constants (BASIS_EVEN, BASIS_C, CURVE_E0, etc.)

// Vectorized implementation (RADIX-51)

#define BISCALAR_TEST_BITS POWER_OF_2

// ============================================================================
// Utility Functions
// ============================================================================

/**
 * @brief Convert fp2_t to fp2_vec_t (RADIX-64 to RADIX-51 with Montgomery adjustment)
 */
static void fp2_64to51_local(fp2_vec_t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

/**
 * @brief Convert fp2_vec_t to fp2_t (RADIX-51 to RADIX-64 with Montgomery adjustment)
 */
static void fp2_51to64_local(fp2_t *dst, const fp2_vec_t *src)
{
    mp_51to64(&dst->re, &src->re);
    mp_51to64(&dst->im, &src->im);
}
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
 * @brief Copy ec_point_t
 */
static void copy_ec_point(ec_point_t *dst, const ec_point_t *src)
{
    fp2_copy(&dst->x, &src->x);
    fp2_copy(&dst->z, &src->z);
}

/**
 * @brief Generate random test scalars
 */
static void generate_random_scalar(digit_t *scalar, int nwords)
{
    randombytes((unsigned char *)scalar, nwords * sizeof(digit_t));
}

#if POKE_TEST_LEVEL == 5
static void mask_scalar_to_nbits(digit_t *scalar, int nwords, unsigned bits)
{
    const int used_words = (bits + 63) / 64;
    const int top_bits = (int)bits - 64 * (used_words - 1);
#else
static void mask_scalar_to_bits(digit_t *scalar, int nwords)
{
    const int used_words = (BISCALAR_TEST_BITS + 63) / 64;
    const int top_bits = BISCALAR_TEST_BITS - 64 * (used_words - 1);
#endif
    const uint64_t top_mask = (top_bits == 64) ? ~0ULL : ((1ULL << top_bits) - 1);

    scalar[used_words - 1] &= (digit_t)top_mask;
    for (int i = used_words; i < nwords; i++) {
        scalar[i] = 0;
    }
#if POKE_TEST_LEVEL == 5
}

static void mask_scalar_to_bits(digit_t *scalar, int nwords)
{
    mask_scalar_to_nbits(scalar, nwords, BISCALAR_TEST_BITS);
#endif
}

static int assert_scalar_in_contract(const digit_t *scalar, int nwords)
{
    const int used_words = (BISCALAR_TEST_BITS + 63) / 64;
    const int top_bits = BISCALAR_TEST_BITS - 64 * (used_words - 1);
    const uint64_t top_mask = (top_bits == 64) ? ~0ULL : ((1ULL << top_bits) - 1);
    const uint64_t top_limb = (uint64_t)scalar[used_words - 1];

    if ((top_limb & ~top_mask) != 0) {
        printf("ERROR: Scalar violates %d-bit contract\n", BISCALAR_TEST_BITS);
        printf("  top_limb = 0x%016llx, top_mask = 0x%016llx\n",
               (unsigned long long)top_limb, (unsigned long long)top_mask);
        return 0;
    }
    for (int i = used_words; i < nwords; i++) {
        if (scalar[i] != 0) {
            printf("ERROR: Scalar violates %d-bit contract (word %d is nonzero)\n",
                   BISCALAR_TEST_BITS, i);
            return 0;
        }
    }
    return 1;
}

static void generate_random_scalar_masked(digit_t *scalar, int nwords)
{
    generate_random_scalar(scalar, nwords);
    mask_scalar_to_bits(scalar, nwords);

    // Verify contract is satisfied
    if (!assert_scalar_in_contract(scalar, nwords)) {
        printf("WARNING: Generated scalar violates contract after masking!\n");
    }
}

static void
recode_scalar_style(uint8_t r_scalar[2 * BITS],
                    uint8_t sigma_scalar[2],
                    const digit_t k[NWORDS_ORDER],
                    const digit_t l[NWORDS_ORDER])
{
    int i;
    digit_t evens, mevens, bitk0, bitl0, maskk, maskl, temp, bs1_ip1, bs2_ip1, bs1_i, bs2_i, pre_sigma = 0;
    digit_t sigma[2] = { 0 };
    digit_t one[NWORDS_ORDER] = { 0 };
    digit_t k_t[NWORDS_ORDER], l_t[NWORDS_ORDER];

    memset(r_scalar, 0, sizeof(uint8_t) * (2 * BITS));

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
    mask_scalar_to_bits(k_t, NWORDS_ORDER);
    mask_scalar_to_bits(l_t, NWORDS_ORDER);

    for (i = 0; i < BISCALAR_TEST_BITS; i++) {
        maskk = 0 - (sigma[0] ^ pre_sigma);
        swap_ct(k_t, l_t, maskk, NWORDS_ORDER);

        if (i == BISCALAR_TEST_BITS - 1) {
            bs1_ip1 = 0;
            bs2_ip1 = 0;
        } else {
            bs1_ip1 = mp_shiftr(k_t, 1, NWORDS_ORDER);
            bs2_ip1 = mp_shiftr(l_t, 1, NWORDS_ORDER);
        }
        bs1_i = k_t[0] & 1;
        bs2_i = l_t[0] & 1;

        r_scalar[2 * i] = (uint8_t)(bs1_i ^ bs1_ip1);
        r_scalar[2 * i + 1] = (uint8_t)(bs2_i ^ bs2_ip1);

        pre_sigma = sigma[0];
        maskk = 0 - r_scalar[2 * i + 1];
        select_ct(&temp, &sigma[0], &sigma[1], maskk, 1);
        select_ct(&sigma[1], &sigma[1], &sigma[0], maskk, 1);
        sigma[0] = temp;
    }

    sigma_scalar[0] = (uint8_t)sigma[0];
    sigma_scalar[1] = (uint8_t)sigma[1];
}

static void
recode_vector_style(uint8_t r_vector[2 * BITS],
                    uint8_t sigma_vector[2],
                    const uint64_t k[NWORDS_ORDER],
                    const uint64_t l[NWORDS_ORDER])
{
    const int SCALAR_WORDS = NWORDS_ORDER;
    const int SCALAR_BITS = BISCALAR_TEST_BITS;
    const int SCALAR_USED_WORDS = (BISCALAR_TEST_BITS + 63) / 64;

    uint64_t k_t[NWORDS_ORDER], l_t[NWORDS_ORDER];
    uint8_t m0_lane, n0_lane;
    uint8_t pre_sigma0 = 0;

    memcpy(k_t, k, sizeof(uint64_t) * NWORDS_ORDER);
    memcpy(l_t, l, sizeof(uint64_t) * NWORDS_ORDER);
    memset(r_vector, 0, sizeof(uint8_t) * (2 * BITS));

    mask_scalar_to_bits((digit_t *)k_t, SCALAR_WORDS);
    mask_scalar_to_bits((digit_t *)l_t, SCALAR_WORDS);

    m0_lane = (uint8_t)(k_t[0] & 1);
    n0_lane = (uint8_t)(l_t[0] & 1);

    if (m0_lane == 0 && n0_lane == 1) {
        sigma_vector[0] = 1;
        sigma_vector[1] = 0;
    } else {
        sigma_vector[0] = 0;
        sigma_vector[1] = 1;
    }

    if (m0_lane == 0) {
        uint64_t borrow = 0;
        for (int w = 0; w < SCALAR_USED_WORDS; w++) {
            uint64_t x = k_t[w];
            uint64_t y = 1 + borrow;
            k_t[w] = x - y;
            borrow = (x < y);
            if (!borrow) {
                break;
            }
        }
        mask_scalar_to_bits((digit_t *)k_t, SCALAR_WORDS);
    }

    if (n0_lane == 0) {
        uint64_t borrow = 0;
        for (int w = 0; w < SCALAR_USED_WORDS; w++) {
            uint64_t x = l_t[w];
            uint64_t y = 1 + borrow;
            l_t[w] = x - y;
            borrow = (x < y);
            if (!borrow) {
                break;
            }
        }
        mask_scalar_to_bits((digit_t *)l_t, SCALAR_WORDS);
    }

    for (int i = 0; i < SCALAR_BITS; i++) {
        if (((sigma_vector[0] ^ pre_sigma0) & 1)) {
            for (int w = 0; w < SCALAR_WORDS; w++) {
                uint64_t t = k_t[w];
                k_t[w] = l_t[w];
                l_t[w] = t;
            }
        }

        uint8_t bs1_i = (uint8_t)(k_t[0] & 1);
        uint8_t bs2_i = (uint8_t)(l_t[0] & 1);
        uint8_t bs1_ip1;
        uint8_t bs2_ip1;

        if (i == SCALAR_BITS - 1) {
            bs1_ip1 = 0;
            bs2_ip1 = 0;
        } else {
            uint64_t carry_k = 0;
            uint64_t carry_l = 0;
            for (int w = SCALAR_USED_WORDS - 1; w >= 0; w--) {
                uint64_t xk = k_t[w];
                uint64_t xl = l_t[w];
                uint64_t nk = (xk >> 1) | (carry_k << 63);
                uint64_t nl = (xl >> 1) | (carry_l << 63);

                carry_k = xk & 1;
                carry_l = xl & 1;

                k_t[w] = nk;
                l_t[w] = nl;
            }

            mask_scalar_to_bits((digit_t *)k_t, SCALAR_WORDS);
            mask_scalar_to_bits((digit_t *)l_t, SCALAR_WORDS);

            bs1_ip1 = (uint8_t)(k_t[0] & 1);
            bs2_ip1 = (uint8_t)(l_t[0] & 1);
        }

        r_vector[2 * i] = (uint8_t)(bs1_i ^ bs1_ip1);
        r_vector[2 * i + 1] = (uint8_t)(bs2_i ^ bs2_ip1);

        pre_sigma0 = sigma_vector[0];
        if (r_vector[2 * i + 1]) {
            uint8_t t = sigma_vector[0];
            sigma_vector[0] = sigma_vector[1];
            sigma_vector[1] = t;
        }
    }
}

static int
compare_recoding_case(const char *name,
                      const digit_t k[NWORDS_ORDER],
                      const digit_t l[NWORDS_ORDER])
{
    uint8_t r_scalar[2 * BITS], r_vector[2 * BITS];
    uint8_t sigma_scalar[2], sigma_vector[2];
    uint64_t k_u64[NWORDS_ORDER], l_u64[NWORDS_ORDER];
    int mismatch_idx = -1;

    for (int i = 0; i < NWORDS_ORDER; i++) {
        k_u64[i] = (uint64_t)k[i];
        l_u64[i] = (uint64_t)l[i];
    }

    recode_scalar_style(r_scalar, sigma_scalar, k, l);
    recode_vector_style(r_vector, sigma_vector, k_u64, l_u64);

    for (int i = 0; i < 2 * BISCALAR_TEST_BITS; i++) {
        if (r_scalar[i] != r_vector[i]) {
            mismatch_idx = i;
            break;
        }
    }

    if (mismatch_idx >= 0) {
        printf("  %s: FAIL (r mismatch at bit %d, scalar=%u, vector=%u)\n",
               name,
               mismatch_idx,
               (unsigned)r_scalar[mismatch_idx],
               (unsigned)r_vector[mismatch_idx]);
        return 0;
    }

    if (sigma_scalar[0] != sigma_vector[0] || sigma_scalar[1] != sigma_vector[1]) {
        printf("  %s: FAIL (sigma mismatch: scalar=(%u,%u), vector=(%u,%u))\n",
               name,
               (unsigned)sigma_scalar[0],
               (unsigned)sigma_scalar[1],
               (unsigned)sigma_vector[0],
               (unsigned)sigma_vector[1]);
        return 0;
    }

    printf("  %s: PASS\n", name);
    return 1;
}

static int
test_recoding_comparison(void)
{
    static const struct {
        const char *name;
        digit_t k[NWORDS_ORDER];
        digit_t l[NWORDS_ORDER];
    } recoding_kats[] = {
        { "bothodd_k1_l1", { 1, 0, 0, 0, 0, 0, 0 }, { 1, 0, 0, 0, 0, 0, 0 } },
        { "bothodd_k3_l3", { 3, 0, 0, 0, 0, 0, 0 }, { 3, 0, 0, 0, 0, 0, 0 } },
        { "botheven_k2_l2", { 2, 0, 0, 0, 0, 0, 0 }, { 2, 0, 0, 0, 0, 0, 0 } },
#if POKE_TEST_LEVEL == 5
        { "captured_mixed_round1", {0x2fd08a4a8249afc0ULL, 0x61e9263b9c3e7ac8ULL,
                                    0x657256babd4a23d2ULL, 0x575640483b2b6277ULL,
                                    0, 0, 0},
                                   {0x7c9e61bc90bb4a9dULL, 0x6d5fcfab99f22e34ULL,
                                    0x85c565a428accf83ULL, 0x1ccc9eb532d32efcULL,
                                    0, 0, 0} },
        { "captured_even_bothodd_round13", {0xde376f335bd1018dULL, 0x51c032950c8a581eULL,
                                            0xd592bf84bc14feb8ULL, 0x49be2a935329a89dULL,
                                            0, 0, 0},
                                           {0x392b2d1a5a35a0c5ULL, 0xa7cb5858f1844831ULL,
                                            0xe0c8933302f4e14cULL, 0x53b66f52008bbc8aULL,
                                            0, 0, 0} },
        { "captured_even_mixed_round17", {0x335e9d4f1a5154d5ULL, 0xdc321854e5828318ULL,
                                          0xc12370ab07c2dcd5ULL, 0x7eae47055ce1dc84ULL,
                                          0, 0, 0},
                                         {0xe75c49fbc8cd5866ULL, 0xe9d3785f27022cbaULL,
                                          0xa0e8e52904b06aadULL, 0xa12c79a875f8025fULL,
                                          0, 0, 0} },
        { "captured_even_mixed_round163", {0x56e0042d57bac0ccULL, 0x3c5b806e2bcb356fULL,
                                           0x03ad1142817fdbcaeULL, 0x24d4246e457096c4ULL,
                                           0, 0, 0},
                                          {0x9a094cf1a79a197bULL, 0xc625a1a2328598ceULL,
                                           0xeb0e1871866efd46ULL, 0x94068081ce881dd2ULL,
                                           0, 0, 0} },
#endif
    };
    int pass = 1;

    for (size_t i = 0; i < sizeof(recoding_kats) / sizeof(recoding_kats[0]); i++) {
        if (!compare_recoding_case(recoding_kats[i].name, recoding_kats[i].k, recoding_kats[i].l)) {
            pass = 0;
        }
    }

    return pass;
}

/**
 * @brief Capture and print mismatch details for replay
 */
#if POKE_TEST_LEVEL == 1
static void capture_mismatch(int lane, const digit_t k[7], const digit_t l[7])
#else
static void capture_mismatch(int lane,
                             const digit_t k[NWORDS_ORDER],
                             const digit_t l[NWORDS_ORDER])
#endif
{
    printf("CAPTURE: lane=%d\n", lane);
    printf("  k = [");
    for (int i = 0; i < 7; i++) {
        printf("0x%016llx", (unsigned long long)k[i]);
        if (i < 6) printf(", ");
    }
    printf("]\n");
    printf("  l = [");
    for (int i = 0; i < 7; i++) {
        printf("0x%016llx", (unsigned long long)l[i]);
        if (i < 6) printf(", ");
    }
    printf("]\n");

    int k_odd = k[0] & 1;
    int l_odd = l[0] & 1;
    const char *parity_class;
    if (k_odd && l_odd) parity_class = "both-odd";
    else if (!k_odd && !l_odd) parity_class = "both-even";
    else parity_class = "mixed";

    printf("  k_odd=%d, l_odd=%d, parity=%s\n", k_odd, l_odd, parity_class);
}

// ============================================================================
// KAT (Known Answer Test) Vectors for Parity Classes
// ============================================================================

typedef struct {
    const char *name;
#if POKE_TEST_LEVEL == 1
    digit_t k[7];
    digit_t l[7];
#else
    digit_t k[NWORDS_ORDER];
    digit_t l[NWORDS_ORDER];
#endif
    const char *expected_parity;
} kat_vector_t;

// KAT vectors to exercise all parity classes
static kat_vector_t kat_vectors[] = {
    // Mixed parity (exactly one even)
    {"mixed_k2_l1", {2, 0, 0, 0, 0, 0, 0}, {1, 0, 0, 0, 0, 0, 0}, "mixed"},
    {"mixed_k1_l2", {1, 0, 0, 0, 0, 0, 0}, {2, 0, 0, 0, 0, 0, 0}, "mixed"},

    // Both odd
    {"bothodd_k1_l1", {1, 0, 0, 0, 0, 0, 0}, {1, 0, 0, 0, 0, 0, 0}, "both-odd"},
    {"bothodd_k3_l3", {3, 0, 0, 0, 0, 0, 0}, {3, 0, 0, 0, 0, 0, 0}, "both-odd"},

    // Both even (non-zero)
    {"botheven_k2_l2", {2, 0, 0, 0, 0, 0, 0}, {2, 0, 0, 0, 0, 0, 0}, "both-even"},
    {"botheven_k6_l4", {6, 0, 0, 0, 0, 0, 0}, {4, 0, 0, 0, 0, 0, 0}, "both-even"},

    // Alternating bits
    {"altbits_A5_5A", {0xAAAAAAAAAAAAAAAAULL, 0, 0, 0, 0, 0, 0},
                       {0x5555555555555555ULL, 0, 0, 0, 0, 0, 0}, "mixed"},

    // Word boundary patterns
    {"wordbound_highlow", {0x8000000000000001ULL, 0, 0, 0, 0, 0, 0},
                           {0x7FFFFFFFFFFFFFFFULL, 0, 0, 0, 0, 0, 0}, "both-odd"},
#if POKE_TEST_LEVEL == 5

    {"captured_mixed_round1", {0x2fd08a4a8249afc0ULL, 0x61e9263b9c3e7ac8ULL,
                               0x657256babd4a23d2ULL, 0x575640483b2b6277ULL,
                               0, 0, 0},
                              {0x7c9e61bc90bb4a9dULL, 0x6d5fcfab99f22e34ULL,
                               0x85c565a428accf83ULL, 0x1ccc9eb532d32efcULL,
                               0, 0, 0}, "mixed"},
    {"captured_topbit_round1", {0x2fd08a4a8249afc0ULL, 0x61e9263b9c3e7ac8ULL,
                                0x657256babd4a23d2ULL, 0xd75640483b2b6277ULL,
                                0, 0, 0},
                               {0x7c9e61bc90bb4a9dULL, 0x6d5fcfab99f22e34ULL,
                                0x85c565a428accf83ULL, 0x1ccc9eb532d32efcULL,
                                0, 0, 0}, "mixed"},
    {"captured_even_bothodd_round13", {0xde376f335bd1018dULL, 0x51c032950c8a581eULL,
                                       0xd592bf84bc14feb8ULL, 0x49be2a935329a89dULL,
                                       0, 0, 0},
                                      {0x392b2d1a5a35a0c5ULL, 0xa7cb5858f1844831ULL,
                                       0xe0c8933302f4e14cULL, 0x53b66f52008bbc8aULL,
                                       0, 0, 0}, "both-odd"},
    {"captured_even_mixed_round17", {0x335e9d4f1a5154d5ULL, 0xdc321854e5828318ULL,
                                     0xc12370ab07c2dcd5ULL, 0x7eae47055ce1dc84ULL,
                                     0, 0, 0},
                                    {0xe75c49fbc8cd5866ULL, 0xe9d3785f27022cbaULL,
                                     0xa0e8e52904b06aadULL, 0xa12c79a875f8025fULL,
                                     0, 0, 0}, "mixed"},
    {"captured_even_mixed_round163", {0x56e0042d57bac0ccULL, 0x3c5b806e2bcb356fULL,
                                      0x03ad1142817fdbcaeULL, 0x24d4246e457096c4ULL,
                                      0, 0, 0},
                                     {0x9a094cf1a79a197bULL, 0xc625a1a2328598ceULL,
                                      0xeb0e1871866efd46ULL, 0x94068081ce881dd2ULL,
                                      0, 0, 0}, "mixed"},
#endif
};

#define NUM_KAT_VECTORS (sizeof(kat_vectors) / sizeof(kat_vectors[0]))

/**
 * @brief Run KAT test for a single vector (8 lanes with same scalars)
 */
static int test_kat_vector(const kat_vector_t *kat)
{
#if POKE_TEST_LEVEL == 5
    printf("  KAT: %s (%s)... ",
           kat->name,
           kat->expected_parity);
#else
    printf("  KAT: %s (%s)... ", kat->name, kat->expected_parity);
#endif

    // Use precomputed curve
    ec_curve_t curve1 = CURVE_E0;
    ec_curve_t curve2 = CURVE_E0;

    // Compute A24
    ec_point_t A24_1, A24_2;
    AC_to_A24(&A24_1, &curve1);
    AC_to_A24(&A24_2, &curve2);

    // Use same scalars for all 8 lanes
#if POKE_TEST_LEVEL == 1
    digit_t k[8][7], l[8][7];
    for (int i = 0; i < 8; i++) {
        memcpy(k[i], kat->k, sizeof(digit_t) * 7);
        memcpy(l[i], kat->l, sizeof(digit_t) * 7);
#elif POKE_TEST_LEVEL == 5
    digit_t k[8][NWORDS_ORDER], l[8][NWORDS_ORDER];
    for (int i = 0; i < 8; i++) {
        memcpy(k[i], kat->k, sizeof(digit_t) * NWORDS_ORDER);
        memcpy(l[i], kat->l, sizeof(digit_t) * NWORDS_ORDER);
        mask_scalar_to_bits(k[i], NWORDS_ORDER);
        mask_scalar_to_bits(l[i], NWORDS_ORDER);
#else
    digit_t k[8][NWORDS_ORDER], l[8][NWORDS_ORDER];
    for (int i = 0; i < 8; i++) {
        memcpy(k[i], kat->k, sizeof(digit_t) * NWORDS_ORDER);
        memcpy(l[i], kat->l, sizeof(digit_t) * NWORDS_ORDER);
#endif
    }

    // Input points: 8 sets of (P, Q, P-Q)
    ec_point_t P[8], Q[8], PmQ[8];
#if POKE_TEST_LEVEL == 5
    for (int i = 0; i < 8; i++) {
        if (i >= 4) {
            copy_ec_point(&P[i], &BASIS_C.P);
            copy_ec_point(&Q[i], &BASIS_C.Q);
            copy_ec_point(&PmQ[i], &BASIS_C.PmQ);
        } else {
            copy_ec_point(&P[i], &BASIS_EVEN.P);
            copy_ec_point(&Q[i], &BASIS_EVEN.Q);
            copy_ec_point(&PmQ[i], &BASIS_EVEN.PmQ);
        }
#else
    for (int i = 0; i < 4; i++) {
        copy_ec_point(&P[i], &BASIS_EVEN.P);
        copy_ec_point(&Q[i], &BASIS_EVEN.Q);
        copy_ec_point(&PmQ[i], &BASIS_EVEN.PmQ);
    }
    for (int i = 4; i < 8; i++) {
        copy_ec_point(&P[i], &BASIS_C.P);
        copy_ec_point(&Q[i], &BASIS_C.Q);
        copy_ec_point(&PmQ[i], &BASIS_C.PmQ);
#endif
    }

    // === Scalar version ===
    ec_point_t scalar_R[8];
    for (int i = 0; i < 4; i++) {
#if POKE_TEST_LEVEL == 5
        if (!xDBLMUL_bounded(&scalar_R[i], &P[i], (digit_t *)k[i], &Q[i],
                             (digit_t *)l[i], &PmQ[i], &curve1, BISCALAR_TEST_BITS)) {
            printf("FAIL (scalar oracle rejected lane %d)\n", i);
            return 0;
        }
    }
    for (int i = 4; i < 8; i++) {
        if (!xDBLMUL_bounded(&scalar_R[i], &P[i], (digit_t *)k[i], &Q[i],
                             (digit_t *)l[i], &PmQ[i], &curve2, BISCALAR_TEST_BITS)) {
            printf("FAIL (scalar oracle rejected lane %d)\n", i);
            return 0;
        }
#else
        xDBLMUL(&scalar_R[i], &P[i], (digit_t *)k[i], &Q[i], (digit_t *)l[i], &PmQ[i], &curve1);
    }
    for (int i = 4; i < 8; i++) {
        xDBLMUL(&scalar_R[i], &P[i], (digit_t *)k[i], &Q[i], (digit_t *)l[i], &PmQ[i], &curve2);
#endif
    }

    // === Vector version ===
    ec_point_51t vec_P[8], vec_Q[8], vec_PmQ[8], vec_R[8];
    for (int i = 0; i < 8; i++) {
        ec64to51(&vec_P[i], &P[i]);
        ec64to51(&vec_Q[i], &Q[i]);
        ec64to51(&vec_PmQ[i], &PmQ[i]);
    }

    fp2_vec_t A24plus_1, C24_1, A24plus_2, C24_2;
    fp2_64to51_local(&A24plus_1, &A24_1.x);
    fp2_64to51_local(&C24_1, &A24_1.z);
    fp2_64to51_local(&A24plus_2, &A24_2.x);
    fp2_64to51_local(&C24_2, &A24_2.z);

    vec_biscalar_8x1w(vec_R, vec_P, vec_Q, vec_PmQ,
                      (const uint64_t *)k, (const uint64_t *)l,
#if POKE_TEST_LEVEL == 5
                      &A24plus_1, &C24_1, BISCALAR_TEST_BITS, &A24plus_2, &C24_2);
#else
                      &A24plus_1, &C24_1, POWER_OF_2, &A24plus_2, &C24_2);
#endif

    // Convert results back
    ec_point_t vec_result[8];
    for (int i = 0; i < 8; i++) {
        ec51to64(&vec_result[i], &vec_R[i]);
    }

    // === Compare all lanes ===
    int pass = 1;
#if POKE_TEST_LEVEL == 5
    int mismatches = 0;
    for (int i = 0; i < 8; i++) {
        if (!cmp_point(&scalar_R[i], &vec_result[i])) {
            if (mismatches == 0) {
                printf("FAIL (lane");
            }
            printf(" %d", i);
            mismatches++;
            pass = 0;
        }
    }
    if (mismatches != 0) {
        printf(" mismatch%s)\n", mismatches == 1 ? "" : "es");
#else
    for (int i = 0; i < 8; i++) {
        if (!cmp_point(&scalar_R[i], &vec_result[i])) {
            printf("FAIL (lane %d mismatch)\n", i);
            pass = 0;
            break;
        }
#endif
    }

    // Verify parity class matches expectation
    int k_odd = k[0][0] & 1;
    int l_odd = l[0][0] & 1;
    const char *actual_parity;
    if (k_odd && l_odd) actual_parity = "both-odd";
    else if (!k_odd && !l_odd) actual_parity = "both-even";
    else actual_parity = "mixed";

    if (strcmp(actual_parity, kat->expected_parity) != 0) {
        printf("FAIL (parity mismatch: expected %s, got %s)\n", kat->expected_parity, actual_parity);
        pass = 0;
    }

    if (pass) {
        printf("PASS\n");
    }
    return pass;
}

// ============================================================================
// Biscalar Test
// ============================================================================

static int test_biscalar_8x(void)
{
    printf("Testing vec_biscalar_8x1w vs xDBLMUL...\n");

    // Use precomputed curve
    ec_curve_t curve1 = CURVE_E0;
    ec_curve_t curve2 = CURVE_E0;

    // Compute A24
    ec_point_t A24_1, A24_2;
    AC_to_A24(&A24_1, &curve1);
    AC_to_A24(&A24_2, &curve2);

    // Generate 8 pairs of random scalars under the fixed vec_biscalar bound.
    digit_t k[8][NWORDS_ORDER], l[8][NWORDS_ORDER];
    for (int i = 0; i < 8; i++) {
        generate_random_scalar_masked((digit_t *)k[i], NWORDS_ORDER);
        generate_random_scalar_masked((digit_t *)l[i], NWORDS_ORDER);

        // Verify contract
        if (!assert_scalar_in_contract((digit_t *)k[i], NWORDS_ORDER) ||
            !assert_scalar_in_contract((digit_t *)l[i], NWORDS_ORDER)) {
            printf("FAIL (scalar contract violation in lane %d)\n", i);
            return 0;
        }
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
#if POKE_TEST_LEVEL == 5
        if (!xDBLMUL_bounded(&scalar_R[i], &P[i], (digit_t *)k[i], &Q[i],
                             (digit_t *)l[i], &PmQ[i], &curve1, POWER_OF_2)) {
            printf("FAIL (scalar oracle rejected lane %d)\n", i);
            return 0;
        }
    }
    for (int i = 4; i < 8; i++) {
        if (!xDBLMUL_bounded(&scalar_R[i], &P[i], (digit_t *)k[i], &Q[i],
                             (digit_t *)l[i], &PmQ[i], &curve2, POWER_OF_2)) {
            printf("FAIL (scalar oracle rejected lane %d)\n", i);
            return 0;
        }
#else
        xDBLMUL(&scalar_R[i], &P[i], (digit_t *)k[i], &Q[i], (digit_t *)l[i], &PmQ[i], &curve1);
    }
    for (int i = 4; i < 8; i++) {
        xDBLMUL(&scalar_R[i], &P[i], (digit_t *)k[i], &Q[i], (digit_t *)l[i], &PmQ[i], &curve2);
#endif
    }

    // === Vector version ===
    ec_point_51t vec_P[8], vec_Q[8], vec_PmQ[8], vec_R[8];
    for (int i = 0; i < 8; i++) {
        ec64to51(&vec_P[i], &P[i]);
        ec64to51(&vec_Q[i], &Q[i]);
        ec64to51(&vec_PmQ[i], &PmQ[i]);
    }

    fp2_vec_t A24plus_1, C24_1, A24plus_2, C24_2;
    fp2_64to51_local(&A24plus_1, &A24_1.x);
    fp2_64to51_local(&C24_1, &A24_1.z);
    fp2_64to51_local(&A24plus_2, &A24_2.x);
    fp2_64to51_local(&C24_2, &A24_2.z);

    vec_biscalar_8x1w(vec_R, vec_P, vec_Q, vec_PmQ,
                      (const uint64_t *)k, (const uint64_t *)l,
                      &A24plus_1, &C24_1, POWER_OF_2, &A24plus_2, &C24_2);

    // Convert results back
    ec_point_t vec_result[8];
    for (int i = 0; i < 8; i++) {
        ec51to64(&vec_result[i], &vec_R[i]);
    }

    // === Compare ===
    int pass = 1;
    for (int i = 0; i < 8; i++) {
        if (!cmp_point(&scalar_R[i], &vec_result[i])) {
            printf("FAIL (R[%d] mismatch)\n", i);
            capture_mismatch(i, k[i], l[i]);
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
    printf("Isolated Biscalar Test: vec_biscalar_8x1w vs xDBLMUL\n");
    printf("Number of random test rounds: %d\n", loops);
    printf("============================================================\n\n");

    int all_pass = 1;
    int passes = 0;

    printf("--- Recoding Comparison Tests ---\n");
    if (test_recoding_comparison()) {
        passes++;
    } else {
        all_pass = 0;
    }
    printf("\n");

    // === KAT Tests (deterministic) ===
    printf("--- KAT (Known Answer) Tests ---\n");
    for (size_t i = 0; i < NUM_KAT_VECTORS; i++) {
        if (test_kat_vector(&kat_vectors[i])) {
            passes++;
        } else {
            all_pass = 0;
        }
    }
    printf("\n");

    // === Random Tests ===
    printf("--- Random Tests ---\n");
    for (int round = 0; round < loops; round++) {
        printf("--- Round %d/%d ---\n", round + 1, loops);

        if (test_biscalar_8x()) {
            passes++;
        } else {
            all_pass = 0;
        }
        printf("\n");
    }

    // Summary

    printf("\nFinal Result: %s\n", all_pass ? "ALL TESTS PASSED" : "SOME TESTS FAILED");

    return all_pass ? 0 : 1;
}

#undef assert_scalar_in_contract
#undef capture_mismatch
#undef cmp_point
#undef compare_recoding_case
#undef copy_ec_point
#undef fp2_51to64_local
#undef fp2_64to51_local
#undef generate_random_scalar
#undef generate_random_scalar_masked
#undef kat_vector_t
#undef main
#undef mask_scalar_to_bits
#if POKE_TEST_LEVEL == 5
#undef mask_scalar_to_nbits
#endif
#undef print_point
#undef recode_scalar_style
#undef recode_vector_style
#undef test_biscalar_8x
#undef test_kat_vector
#undef test_recoding_comparison
#undef BISCALAR_TEST_BITS
#undef NUM_KAT_VECTORS

typedef int (*curve_arg_main_fn)(int argc, char **argv);
typedef int (*curve_void_main_fn)(void);

typedef struct {
    const char *name;
    curve_arg_main_fn arg_main;
    curve_void_main_fn void_main;
    unsigned default_loops;
} curve_correctness_case_t;

static int
curve_run_arg_main(curve_arg_main_fn fn, const char *name, unsigned loops)
{
    char loop_arg[32];
    char *argv[3];

    snprintf(loop_arg, sizeof(loop_arg), "%u", loops);
    argv[0] = (char *)name;
    argv[1] = loop_arg;
    argv[2] = NULL;
    return fn(2, argv);
}

static int
curve_ladder3pt_main(int argc, char **argv)
{
    unsigned loops = (argc > 1) ? (unsigned)atoi(argv[1]) : 200;
    int ok = ladder3pt_main(argc, argv) == 0;

    for (unsigned round = 0; round < loops; round++) {
        ok &= vec_ec_test_ladder3pt_2x((int)round);
    }
    return ok ? 0 : 1;
}

static int
curve_cubical_main(void)
{
    int ok = cubical2x_main() == 0;
    ok &= cubical8x_main() == 0;
    return ok ? 0 : 1;
}

static int
curve_xdbmul_main(int argc, char **argv)
{
    int ok = xdbmul_small_main(argc, argv) == 0;
    ok &= xdbmul_4x_main(argc, argv) == 0;
    return ok ? 0 : 1;
}

static int
curve_biscalar_main(int argc, char **argv)
{
    unsigned loops = (argc > 1) ? (unsigned)atoi(argv[1]) : 200;
    int ok = biscalar_main(argc, argv) == 0;

    for (unsigned round = 0; round < loops; round++) {
        ok &= vec_ec_test_biscalar_8x((int)round);
    }
    return ok ? 0 : 1;
}

/* Small raw Montgomery representatives exercise a carry that cancels a
 * negative high half after fp2addsub adds 2p.  Compare each codomain component,
 * since projective equality alone would accept an erroneous (0:0). */
static int
curve_packed_carry_main(void)
{
    int ok = 1;

    for (unsigned xcase = 0; xcase < 4; xcase++) {
        for (unsigned zcase = 0; zcase < 4; zcase++) {
            ec_point_51t point = { 0 }, got;
            ec_point_t scalar_point, scalar_got;
            fp4_t packed, codomain, coeff;
            fp2_t x2, z2, xz, a, c, factor, tmp;

            point.X.re[0] = xcase & 1;
            point.X.im[0] = xcase >> 1;
            point.Z.re[0] = 1 + (zcase & 1);
            point.Z.im[0] = zcase >> 1;
            ec51to64(&scalar_point, &point);

            /* C24 = -16 X Z^3; A24plus = (3X^2-2XZ-Z^2)(3X+Z)^2. */
            fp2_sqr(&x2, &scalar_point.x);
            fp2_sqr(&z2, &scalar_point.z);
            fp2_mul(&xz, &scalar_point.x, &scalar_point.z);
            fp2_mul(&c, &xz, &z2);
            for (int i = 0; i < 4; i++) {
                fp2_add(&c, &c, &c);
            }
            fp2_neg(&c, &c);
            fp2_add(&a, &x2, &x2);
            fp2_add(&a, &a, &x2);
            fp2_add(&tmp, &xz, &xz);
            fp2_sub(&a, &a, &tmp);
            fp2_sub(&a, &a, &z2);
            fp2_add(&factor, &scalar_point.x, &scalar_point.x);
            fp2_add(&factor, &factor, &scalar_point.x);
            fp2_add(&factor, &factor, &scalar_point.z);
            fp2_sqr(&factor, &factor);
            fp2_mul(&a, &a, &factor);

            vec_ec_pack_point_fp4_local(&packed, &point);
            get_3_isog_1x2x2x2w(&packed, &codomain, &coeff);
            vec_ec_unpack_point_fp4_local(&got, &codomain);
            ec51to64(&scalar_got, &got);
            if (!vec_ec_cmp_fp2_value(&c, &scalar_got.x) ||
                !vec_ec_cmp_fp2_value(&a, &scalar_got.z)) {
                printf("FAIL (get3 small carry X=%u Z=%u)\n", xcase, zcase);
                ok = 0;
            }
        }
    }
    return ok ? 0 : 1;
}

static const curve_correctness_case_t curve_correctness_cases[] = {
    { "packed-carry", NULL, curve_packed_carry_main, 1 },
    { "vec", vec_ec_main, NULL, 10 },
    { "ladder3pt", curve_ladder3pt_main, NULL, 200 },
    { "cubical", NULL, curve_cubical_main, 1 },
    { "dlog", NULL, dlog_main, 1 },
    { "xdbmul", curve_xdbmul_main, NULL, 20 },
    { "biscalar", curve_biscalar_main, NULL, 200 },
};

static void
curve_correctness_usage(const char *program)
{
    fprintf(stderr, "usage: %s [--case NAME] [--loops N]\n", program);
}

int
main(int argc, char **argv)
{
    const char *selected = NULL;
    unsigned loops_override = 0;
    int ok = 1;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--case") == 0 && i + 1 < argc) {
            selected = argv[++i];
        } else if (strcmp(argv[i], "--loops") == 0 && i + 1 < argc) {
            char *end = NULL;
            unsigned long parsed = strtoul(argv[++i], &end, 10);
            if (end == argv[i] || *end != '\0' || parsed == 0 || parsed > UINT32_MAX) {
                curve_correctness_usage(argv[0]);
                return 2;
            }
            loops_override = (unsigned)parsed;
        } else {
            curve_correctness_usage(argv[0]);
            return 2;
        }
    }

    for (size_t i = 0; i < sizeof(curve_correctness_cases) / sizeof(curve_correctness_cases[0]); i++) {
        const curve_correctness_case_t *test = &curve_correctness_cases[i];
        unsigned loops = loops_override ? loops_override : test->default_loops;
        int status;

        if (selected && strcmp(selected, test->name) != 0) {
            continue;
        }

        printf("\n=== curve correctness: %s ===\n", test->name);
        status = test->arg_main
                     ? curve_run_arg_main(test->arg_main, test->name, loops)
                     : test->void_main();
        printf("=== curve correctness: %s %s ===\n",
               test->name,
               status == 0 ? "PASS" : "FAIL");
        ok &= status == 0;
    }

    if (selected) {
        int found = 0;
        for (size_t i = 0; i < sizeof(curve_correctness_cases) / sizeof(curve_correctness_cases[0]); i++) {
            found |= strcmp(selected, curve_correctness_cases[i].name) == 0;
        }
        if (!found) {
            curve_correctness_usage(argv[0]);
            return 2;
        }
    }

    printf("\nCURVE_CORRECTNESS_STATUS=%s\n", ok ? "PASS" : "FAIL");
    return ok ? 0 : 1;
}
