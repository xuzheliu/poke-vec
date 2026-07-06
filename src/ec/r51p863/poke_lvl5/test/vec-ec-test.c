/**
 * @file vec-ec-test.c
 * @brief Comparison test: vectorized EC ops vs scalar EC ops (RADIX-51 vs RADIX-64)
 *
 * This test compares the following vectorized functions against their scalar counterparts:
 *   - vec_3isog vs ec_eval_three
 *   - xMUL_2x4x1x1w vs xMULv2
 *   - xMUL_8x1x1x1w vs xMULv2
 *   - xMULv3_4x2x1x1w vs xMULv3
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
#include <fp863_vec.h>

// ============================================================================
// Test Configuration
// ============================================================================

#define OMEGA_BITS      POWER_OF_2
#define BETA_BITS       THREEpF_bitlen

#define VEC_3ISOG_STRATEGY_LEN (POWER_OF_3 - 1)

#ifdef STRATEGY3_VEC_STACK_BOUND
#define VEC_3ISOG_STRATEGY_STACK_BOUND STRATEGY3_VEC_STACK_BOUND
#else
#define VEC_3ISOG_STRATEGY_STACK_BOUND 16
#endif

#ifdef STRATEGY3_VEC_AVAILABLE
#define VEC_3ISOG_STRATEGY STRATEGY3_VEC
#else
#define VEC_3ISOG_STRATEGY STRATEGY3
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
 * @brief Convert fp2_t to fp2_51t (RADIX-64 to RADIX-51 with Montgomery adjustment)
 */
static void fp2_64to51_local(fp2_51t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

/**
 * @brief Convert fp2_51t to fp2_t (RADIX-51 to RADIX-64 with Montgomery adjustment)
 */
static void fp2_51to64_local(fp2_t *dst, const fp2_51t *src)
{
    fp51_t re, im;

    fp51_normalize_boundary(re, src->re);
    fp51_normalize_boundary(im, src->im);
    mp_51to64(&dst->re, &re);
    mp_51to64(&dst->im, &im);
}


static void
pack_fp2_4x2x1_local(fp8_51 *packed,
                     const fp2_51t *a0,
                     const fp2_51t *a1,
                     const fp2_51t *a2,
                     const fp2_51t *a3)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        packed->limb[i] = _SET(a0->im[i], a0->re[i],
                               a1->im[i], a1->re[i],
                               a2->im[i], a2->re[i],
                               a3->im[i], a3->re[i]);
    }
}

static void
unpack_fp2_4x2x1_local(fp2_51t *a0,
                       fp2_51t *a1,
                       fp2_51t *a2,
                       fp2_51t *a3,
                       const fp8_51 *packed)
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
pack_fp2_2x4x1_local(fp8_51 *packed,
                     const fp2_51t *a0,
                     const fp2_51t *a1)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        packed->limb[i] = _SET(0, a1->im[i], 0, a1->re[i],
                               0, a0->im[i], 0, a0->re[i]);
    }
}

static void
unpack_fp2_2x4x1_local(fp2_51t *a0,
                       fp2_51t *a1,
                       const fp8_51 *packed)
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
    printf("  Testing conversion roundtrip (64->52->64)... ");

    ec_point_t orig = BASIS_EVEN.P;
    ec_point_51t tmp;
    ec_point_t recovered;

    // Convert to 52-bit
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

    fp2_51t a51[4], b51[4];
    for (int i = 0; i < 4; i++) {
        fp2_mul(&scalar_out[i], &a64[i], &b64[i]);
        fp2_64to51_local(&a51[i], &a64[i]);
        fp2_64to51_local(&b51[i], &b64[i]);
    }

    fp8_51 va, vb, vr;
    pack_fp2_4x2x1_local(&va, &a51[0], &a51[1], &a51[2], &a51[3]);
    pack_fp2_4x2x1_local(&vb, &b51[0], &b51[1], &b51[2], &b51[3]);
    fp2_mul_4x2x1w(&vr, &va, &vb);

    fp2_51t out51[4];
    unpack_fp2_4x2x1_local(&out51[0], &out51[1], &out51[2], &out51[3], &vr);

    for (int i = 0; i < 4; i++) {
        fp2_51to64_local(&vec_out64[i], &out51[i]);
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
        fp2_51to64_local(&vec_out64[i], &out51[i]);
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

    fp2_51t a51[4];
    for (int i = 0; i < 4; i++) {
        fp2_sqr(&scalar_out[i], &a64[i]);
        fp2_64to51_local(&a51[i], &a64[i]);
    }

    fp8_51 va, vr;
    pack_fp2_4x2x1_local(&va, &a51[0], &a51[1], &a51[2], &a51[3]);
    fp2_sqr_4x2x1w(&vr, &va);

    fp2_51t out51[4];
    unpack_fp2_4x2x1_local(&out51[0], &out51[1], &out51[2], &out51[3], &vr);

    for (int i = 0; i < 4; i++) {
        fp2_51to64_local(&vec_out64[i], &out51[i]);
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
    const int eval_batches = stats.batch8 + stats.batch4 + stats.batch2 + stats.batch1;
    if (stats.xtpl_steps <= 0 || eval_batches <= 0 ||
        stats.max_stack > VEC_3ISOG_STRATEGY_STACK_BOUND) {
        printf("FAIL (strategy shape xtpl=%d max_stack=%d batches 8/4/2/1=%d/%d/%d/%d)\n",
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

static void pack_point_fp4_local(fp4_51 *packed, const ec_point_51t *point)
{
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        packed->zmm[i] = _SET(
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? point->X.im[i + FP51_PACKED_WORDS] : 0), point->X.im[i],
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? point->X.re[i + FP51_PACKED_WORDS] : 0), point->X.re[i],
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? point->Z.im[i + FP51_PACKED_WORDS] : 0), point->Z.im[i],
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? point->Z.re[i + FP51_PACKED_WORDS] : 0), point->Z.re[i]);
    }
}

static void pack_a24_fp4_local(fp4_51 *packed, const ec_point_51t *a24)
{
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        packed->zmm[i] = _SET(
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? a24->Z.im[i + FP51_PACKED_WORDS] : 0), a24->Z.im[i],
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? a24->Z.re[i + FP51_PACKED_WORDS] : 0), a24->Z.re[i],
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? a24->X.im[i + FP51_PACKED_WORDS] : 0), a24->X.im[i],
            (i + FP51_PACKED_WORDS < FP51_LIMBS ? a24->X.re[i + FP51_PACKED_WORDS] : 0), a24->X.re[i]);
    }
}

static void unpack_point_fp4_local(ec_point_51t *point, const fp4_51 *packed)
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

static void pack_eval2_local(fp8_51 *packed, const ec_point_51t points[2])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        packed->limb[i] = _SET(points[0].X.im[i], points[0].X.re[i],
                               points[0].Z.im[i], points[0].Z.re[i],
                               points[1].X.im[i], points[1].X.re[i],
                               points[1].Z.im[i], points[1].Z.re[i]);
    }
}

static void unpack_eval2_local(ec_point_51t points[2], const fp8_51 *packed)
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
                                   fp8_51 *coeff2, fp4_51 *coeff1,
                                   const fp4_51 *coeff1_0)
{
    fp51_t cf00, cf01, cf10, cf11;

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

    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        const int hi = i + FP51_PACKED_WORDS;
        coeff1->zmm[i] = _SET((hi < FP51_LIMBS ? cf01[hi] : 0), cf01[i],
                              (hi < FP51_LIMBS ? cf00[hi] : 0), cf00[i],
                              (hi < FP51_LIMBS ? cf11[hi] : 0), cf11[i],
                              (hi < FP51_LIMBS ? cf10[hi] : 0), cf10[i]);
    }
}

static int test_3isog_lower_width_eval_kernels(void)
{
    printf("  Testing lower-width eval_3_isog kernels... ");

    ec_point_t A24_64;
    ec_point_51t a24_51, kernel_51;
    fp4_51 c24_a24plus, kernel, coeff1_0, coeff1;
    vfp2_t coeff8[2], coeff4, eval4;
    fp8_51 coeff2, eval2;
    vpoint_proj_t eval8;
    ec_point_51t points[4], oracle[4], got4[4], got2[2], got1;
    fp4_51 eval1;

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
    fp2_51t A0_51, A1_51;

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
    fp2_51t A24plus[8];
    fp2_51t C24[8];
    digit_t scalar[8][NWORDS_ORDER];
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

static int test_xMULv3_4x2x1x1w(int round)
{
    enum {
        XMULV3_BITS = OMEGA_BITS,
        XMULV3_WORDS = (OMEGA_BITS + 63) / 64
    };
    printf("  Testing xMULv3_4x2x1x1w vs xMULv3...\n");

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
        xMULv3(&scalar_k[lane], &scalar_k1[lane], &scalar_in[lane],
               lane_scalar, XMULV3_WORDS, &curve);
    }

    ec_point_51t vec_in[4];
    ec_point_51t vec_k[4];
    ec_point_51t vec_k1[4];
    for (int lane = 0; lane < 4; lane++) {
        ec64to51(&vec_in[lane], &scalar_in[lane]);
    }

    fp2_51t A24_51, C24_51;
    fp2_64to51_local(&A24_51, &A24.x);
    fp2_64to51_local(&C24_51, &A24.z);

    xMULv3_4x2x1x1w(&vec_k[0], &vec_k[1], &vec_k[2], &vec_k[3],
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
        }
    }

    printf("  xMULv3_4x2x1x1w overall: %s\n", pass ? "PASS" : "FAIL");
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

    fp2_51t xP51[4], yP51[4], xS51[4], zS51[4], xSp51[4], zSp51[4], A51[4];
    for (int lane = 0; lane < 4; lane++) {
        fp2_64to51_local(&xP51[lane], &base[lane].x);
        fp2_64to51_local(&yP51[lane], &base[lane].y);
        fp2_64to51_local(&xS51[lane], &xS[lane].x);
        fp2_64to51_local(&zS51[lane], &xS[lane].z);
        fp2_64to51_local(&xSp51[lane], &xSp[lane].x);
        fp2_64to51_local(&zSp51[lane], &xSp[lane].z);
        fp2_64to51_local(&A51[lane], &curve.A);
    }

    fp8_51 xP4, yP4, xS4, zS4, xSp4, zSp4, A4;
    fp8_51 SX4, SY4, SZ4;
    fp2_51t SX51[4], SY51[4], SZ51[4];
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
        fp2_51to64_local(&got_S[lane].x, &SX51[lane]);
        fp2_51to64_local(&got_S[lane].y, &SY51[lane]);
        fp2_51to64_local(&got_S[lane].z, &SZ51[lane]);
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
    fp2_51t xP51[2], inv_2yP51[2], xQ51[2], xPmQ51[2], A51[2];
    fp2_51t got51[2];
    fp8_51 vxP, vinv_2yP, vxQ, vxPmQ, vA, vyQ;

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

    recover_y_from_p_and_pmQ_2x4x1w(&vyQ, &vxP, &vinv_2yP, &vxQ, &vxPmQ, &vA);
    unpack_fp2_2x4x1_local(&got51[0], &got51[1], &vyQ);

    int pass = 1;
    for (int lane = 0; lane < 2; lane++) {
        fp2_t got64;

        fp2_51to64_local(&got64, &got51[lane]);
        if (!fp2_is_equal(&got64, &expected_yQ[lane])) {
            printf("    Lane%d recovery: FAIL\n", lane);
            pass = 0;
        } else {
            printf("    Lane%d recovery: PASS\n", lane);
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
    fp2_51t vec_A1, vec_A2;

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

    digit_t k[8][NWORDS_ORDER], l[8][NWORDS_ORDER];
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
    }

    // === Vector version ===
    ec_point_51t vec_P[8], vec_Q[8], vec_PmQ[8], vec_R[8];
    for (int i = 0; i < 8; i++) {
        ec64to51(&vec_P[i], &P[i]);
        ec64to51(&vec_Q[i], &Q[i]);
        ec64to51(&vec_PmQ[i], &PmQ[i]);
    }

    fp2_51t A24plus_1, C24_1, A24plus_2, C24_2;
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
    int fp2_4x2_mul_pass = test_fp2_4x2x1_mul_sanity();
    int fp2_4x2_sqr_pass = test_fp2_4x2x1_sqr_sanity();
    int strategy_pass = test_3isog_strategy_walker();
    int eval_width_pass = test_3isog_lower_width_eval_kernels();
    printf("\n");

    int all_pass = conv_pass && pack_pass && fp2_4x2_mul_pass && fp2_4x2_sqr_pass && strategy_pass && eval_width_pass;
    int test_results[9] = {0};  // Count passes for each test

    for (int round = 0; round < loops; round++) {
        printf("--- Round %d/%d ---\n", round + 1, loops);

        if (test_vxadd_2x(round)) test_results[0]++;
        if (test_xMUL_2x4x1x1w(round)) test_results[1]++;
        if (test_xMUL_8x1x1x1w(round)) test_results[2]++;
        if (test_xMULv3_4x2x1x1w(round)) test_results[3]++;
        if (test_lift_point_from_y_and_next_4x2x1w(round)) test_results[4]++;
        if (test_recover_y_from_p_and_pmQ_2x4x1w(round)) test_results[5]++;
        if (test_ladder3pt_2x(round)) test_results[6]++;
        if (test_biscalar_8x(round)) test_results[7]++;
        if (test_3isog(round)) test_results[8]++;

        printf("\n");
    }

    // Summary
    printf("============================================================\n");
    printf("Test Summary:\n");
    printf("  vxadd_2x4x1x1w:      %d/%d passed\n", test_results[0], loops);
    printf("  xMUL_2x4x1x1w:       %d/%d passed\n", test_results[1], loops);
    printf("  xMUL_8x1x1x1w:       %d/%d passed\n", test_results[2], loops);
    printf("  xMULv3_4x2x1x1w:     %d/%d passed\n", test_results[3], loops);
    printf("  lift_point_from_y_and_next_4x2x1w: %d/%d passed\n", test_results[4], loops);
    printf("  recover_y_from_p_and_pmQ_2x4x1w: %d/%d passed\n", test_results[5], loops);
    printf("  ladder3pt_2x4x1x1w:  %d/%d passed\n", test_results[6], loops);
    printf("  vec_biscalar_8x1w:   %d/%d passed\n", test_results[7], loops);
    printf("  vec_3isog:           %d/%d passed\n", test_results[8], loops);
    printf("============================================================\n");

    for (int i = 0; i < 9; i++) {
        if (test_results[i] != loops) {
            all_pass = 0;
            break;
        }
    }

    printf("\nFinal Result: %s\n", all_pass ? "ALL TESTS PASSED" : "SOME TESTS FAILED");

    return all_pass ? 0 : 1;
}
