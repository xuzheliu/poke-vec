/**
 * @file biscalar-8x-test.c
 * @brief Isolated test for vec_biscalar_8x1w vs xDBLMUL
 *
 * This test isolates the biscalar comparison to debug vector/scalar mismatch.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <mp.h>

// Common includes
#include <rng.h>
#include <bench.h>

// Scalar implementation (RADIX-64)
#include <ec.h>
#include <curve_extras.h>
#include <torsion_constants.h>
#include <ec_params.h>

// Precomputed constants (BASIS_EVEN, BASIS_C, CURVE_E0, etc.)
#include <endomorphism_action.h>

// Vectorized implementation (RADIX-51)
#include <curve.h>

#define BISCALAR_TEST_BITS POWER_OF_2

// ============================================================================
// Utility Functions
// ============================================================================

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

static void mask_scalar_to_nbits(digit_t *scalar, int nwords, unsigned bits)
{
    const int used_words = (bits + 63) / 64;
    const int top_bits = (int)bits - 64 * (used_words - 1);
    const uint64_t top_mask = (top_bits == 64) ? ~0ULL : ((1ULL << top_bits) - 1);

    scalar[used_words - 1] &= (digit_t)top_mask;
    for (int i = used_words; i < nwords; i++) {
        scalar[i] = 0;
    }
}

static void mask_scalar_to_bits(digit_t *scalar, int nwords)
{
    mask_scalar_to_nbits(scalar, nwords, BISCALAR_TEST_BITS);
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
static void capture_mismatch(int lane,
                             const digit_t k[NWORDS_ORDER],
                             const digit_t l[NWORDS_ORDER])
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
    digit_t k[NWORDS_ORDER];
    digit_t l[NWORDS_ORDER];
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
};

#define NUM_KAT_VECTORS (sizeof(kat_vectors) / sizeof(kat_vectors[0]))

/**
 * @brief Run KAT test for a single vector (8 lanes with same scalars)
 */
static int test_kat_vector(const kat_vector_t *kat)
{
    printf("  KAT: %s (%s)... ",
           kat->name,
           kat->expected_parity);

    // Use precomputed curve
    ec_curve_t curve1 = CURVE_E0;
    ec_curve_t curve2 = CURVE_E0;

    // Compute A24
    ec_point_t A24_1, A24_2;
    AC_to_A24(&A24_1, &curve1);
    AC_to_A24(&A24_2, &curve2);

    // Use same scalars for all 8 lanes
    digit_t k[8][NWORDS_ORDER], l[8][NWORDS_ORDER];
    for (int i = 0; i < 8; i++) {
        memcpy(k[i], kat->k, sizeof(digit_t) * NWORDS_ORDER);
        memcpy(l[i], kat->l, sizeof(digit_t) * NWORDS_ORDER);
        mask_scalar_to_bits(k[i], NWORDS_ORDER);
        mask_scalar_to_bits(l[i], NWORDS_ORDER);
    }

    // Input points: 8 sets of (P, Q, P-Q)
    ec_point_t P[8], Q[8], PmQ[8];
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
    }

    // === Scalar version ===
    ec_point_t scalar_R[8];
    for (int i = 0; i < 4; i++) {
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
                      &A24plus_1, &C24_1, BISCALAR_TEST_BITS, &A24plus_2, &C24_2);

    // Convert results back
    ec_point_t vec_result[8];
    for (int i = 0; i < 8; i++) {
        ec51to64(&vec_result[i], &vec_R[i]);
    }

    // === Compare all lanes ===
    int pass = 1;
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
