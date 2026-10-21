#include "poke.h"
#include <bench.h>
#include <rng.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if !POKE_TEST_LIBRARY && POKE_TEST_MATCHED
#include <poke_component_profile.h>
#include <klpt.h>
#include <curve_extras.h>
#include <endomorphism_action.h>
#include <id2iso.h>
#include <poke_modified.h>
#include <torsion_constants.h>
#endif

#ifndef POKE_TEST_LIBRARY
enum { CASE_KEM, CASE_FAIR, CASE_FAILURE };
static int scalar_case;
#endif

int
pk_kem(int argc, char **argv)
{
    int bench_loops = 10;
    if (argc > 1) {
        bench_loops = atoi(argv[1]);
    }

    poke_sk_t sk = {0};
    poke_pk_t pk = {0};
    poke_ct_t ct = {0};
    unsigned char encap_key[32] = {0};
    unsigned char decap_key[32] = {0};
    uint64_t cycles1, cycles2;
    uint64_t cycle_runs[3] = {0};
    uint8_t s[32] = {0};

    if (bench_loops <= 0) return 1;

    for (int i = 0; i < bench_loops; i++) {
        randombytes(s, sizeof(s));
        cycles1 = cpucycles();
        if (!keygen(&sk, &pk)) return 1;
        cycles2 = cpucycles();
        cycle_runs[0] += cycles2 - cycles1;

        cycles1 = cpucycles();
        if (!encaps(encap_key, &ct, &pk)) return 1;
        cycles2 = cpucycles();
        cycle_runs[1] += cycles2 - cycles1;

        cycles1 = cpucycles();
        if (!decaps(decap_key, &ct, &pk, &sk, s)) return 1;
        cycles2 = cpucycles();
        cycle_runs[2] += cycles2 - cycles1;

        for (int j = 0; j < sizeof(encap_key); j++) {
            if (encap_key[j] != decap_key[j]) return 1;
        }
    }

    printf("test loops : %d\n", bench_loops);
    printf("  gen takes .................................... %.6f %s\n",
            (double)(cycle_runs[0])/(bench_loops), BENCH_UNITS);
    printf("  ecaps takes .................................... %.6f %s\n",
            (double)(cycle_runs[1])/(bench_loops), BENCH_UNITS);
    printf("  decaps takes .................................... %.6f %s\n",
            (double)(cycle_runs[2])/(bench_loops), BENCH_UNITS);

    return 0;
}

#if !POKE_TEST_LIBRARY && POKE_TEST_MATCHED

static int
point_equal(const ec_point_t *left, const ec_point_t *right)
{
    if (ec_is_zero(left) || ec_is_zero(right)) {
        return ec_is_zero(left) && ec_is_zero(right);
    }
    return ec_is_equal(left, right);
}

static int
matrix_test(void)
{
    static const int64_t cases[][4] = {
        { 1, 0, 0, 1 },
        { 0, 1, 1, 0 },
        { 2, -1, 3, 5 },
        { 0, 0, 0, 0 },
    };

    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        ec_basis_t expected = BASIS_THREE;
        ec_basis_t actual = BASIS_THREE;
        ec_curve_t expected_curve = CURVE_E0;
        ec_curve_t actual_curve = CURVE_E0;
        ibz_mat_2x2_t expected_matrix;
        ibz_mat_2x2_t actual_matrix;

        ibz_mat_2x2_init(&expected_matrix);
        ibz_mat_2x2_init(&actual_matrix);
        for (int row = 0; row < 2; row++) {
            for (int col = 0; col < 2; col++) {
                ibz_set(&expected_matrix[row][col], cases[i][2 * row + col]);
                ibz_set(&actual_matrix[row][col], cases[i][2 * row + col]);
            }
        }

        matrix_application_three_basis(&expected,
                                       &expected_curve,
                                       &expected_matrix,
                                       POWER_OF_3);
        if (!matrix_application_three_basis_modified(&actual,
                                                     &actual_curve,
                                                     &actual_matrix,
                                                     POWER_OF_3)) {
            printf("modified matrix application failed for case %zu\n", i);
            return 1;
        }
        if (!point_equal(&actual.P, &expected.P) ||
            !point_equal(&actual.Q, &expected.Q) ||
            !point_equal(&actual.PmQ, &expected.PmQ)) {
            printf("modified matrix application mismatch for case %zu "
                   "(P=%d Q=%d PmQ=%d; expected/input=%d,%d,%d; "
                   "actual/input=%d,%d,%d)\n",
                   i,
                   ec_is_equal(&actual.P, &expected.P),
                   ec_is_equal(&actual.Q, &expected.Q),
                   ec_is_equal(&actual.PmQ, &expected.PmQ),
                   ec_is_equal(&expected.P, &BASIS_THREE.P),
                   ec_is_equal(&expected.Q, &BASIS_THREE.Q),
                   ec_is_equal(&expected.PmQ, &BASIS_THREE.PmQ),
                   ec_is_equal(&actual.P, &BASIS_THREE.P),
                   ec_is_equal(&actual.Q, &BASIS_THREE.Q),
                   ec_is_equal(&actual.PmQ, &BASIS_THREE.PmQ));
            return 1;
        }

        ibz_mat_2x2_finalize(&actual_matrix);
        ibz_mat_2x2_finalize(&expected_matrix);
    }

    printf("modified x-only three-basis matrix application: PASS\n");
    return 0;
}

static int
ladder_check(const digit_t scalar[NWORDS_ORDER],
                       size_t case_index,
                       const ec_curve_t *curve,
                       const ec_basis_t *basis)
{
    const digit_t one[NWORDS_ORDER] = { 1 };
    ec_point_t expected, actual;

    if (!ec_biscalar_mul_bounded(&expected,
                                 curve,
                                 one,
                                 scalar,
                                 basis,
                                 THREEpF_bitlen)) {
        fprintf(stderr, "bounded biscalar oracle failed for case %zu\n",
                case_index);
        return 0;
    }
    poke_modified_ladder3pt(&actual,
                            scalar,
                            THREEpF_bitlen,
                            &basis->P,
                            &basis->Q,
                            &basis->PmQ,
                            curve);
    if (!point_equal(&actual, &expected)) {
        fprintf(stderr,
                "modified ladder3pt disagrees with [1]P+[m]Q for case %zu\n",
                case_index);
        return 0;
    }
    return 1;
}

static int
ladder_test(void)
{
    digit_t cases[3][NWORDS_ORDER] = { { 0 } };
    digit_t low[NWORDS_ORDER] = { 0 };
    digit_t high[NWORDS_ORDER] = { 0 };
    ec_curve_t curve = CURVE_E0;
    ec_point_t low_result, high_result;
    poke_sk_t sk;
    poke_pk_t pk;

    cases[0][0] = 1;
    for (size_t i = 0; i < NWORDS_ORDER; i++) {
        cases[1][i] = (digit_t)(UINT64_C(0x9e3779b97f4a7c15) *
                               (uint64_t)(i + 1));
    }
    {

    const size_t word = THREEpF_bitlen >> LOG2RADIX;
    const size_t remaining = THREEpF_bitlen & (RADIX - 1);

    if (remaining != 0) {
        cases[1][word] &= (((digit_t)1 << remaining) - 1);
    }
    for (size_t i = word + (remaining != 0); i < NWORDS_ORDER; i++) {
        cases[1][i] = 0;
    }
    }
    cases[2][0] = 5;
    cases[2][(THREEpF_bitlen - 1) >> LOG2RADIX] |=
        (digit_t)1 << ((THREEpF_bitlen - 1) & (RADIX - 1));

    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        if (!ladder_check(cases[i],
                                    i,
                                    &curve,
                                    &BASIS_THREE)) {
            return 1;
        }
    }

    if (!keygen(&sk, &pk)) {
        fprintf(stderr, "keygen failed for nonzero-A ladder3pt case\n");
        return 1;
    }
    if (fp2_is_zero(&pk.EA.A)) {
        fprintf(stderr, "generated ladder3pt test curve has A=0\n");
        return 1;
    }
    if (!ladder_check(cases[1], 3, &pk.EA, &pk.PQ3)) {
        return 1;
    }

    low[0] = 7;
    memcpy(high, low, sizeof(high));
    high[THREEpF_bitlen >> LOG2RADIX] |=
        (digit_t)1 << (THREEpF_bitlen & (RADIX - 1));
    poke_modified_ladder3pt(&low_result,
                            low,
                            THREEpF_bitlen,
                            &BASIS_THREE.P,
                            &BASIS_THREE.Q,
                            &BASIS_THREE.PmQ,
                            &curve);
    poke_modified_ladder3pt(&high_result,
                            high,
                            THREEpF_bitlen,
                            &BASIS_THREE.P,
                            &BASIS_THREE.Q,
                            &BASIS_THREE.PmQ,
                            &curve);
    if (!point_equal(&low_result, &high_result)) {
        fprintf(stderr, "modified ladder3pt read bits above scalar_bits\n");
        return 1;
    }

    printf("modified bounded ladder3pt equivalence: PASS (%u bits)\n",
           (unsigned)THREEpF_bitlen);
    return 0;
}

static unsigned represent_calls;

static int
failure_test(void)
{
    represent_calls = 0;
    poke_sk_t secret_key = { 0 };
    poke_pk_t public_key = { 0 };

    if (keygen(&secret_key, &public_key) != 0) {
        printf("modified keygen accepted represent_integer failure\n");
        return 1;
    }
    if (represent_calls != 1) {
        printf("unexpected represent_integer calls: %u\n", represent_calls);
        return 1;
    }
    printf("modified keygen represent_integer failure: PASS\n");
    return 0;
}

/* Check the work performed by the compiled matched baseline, including build
 * definitions. Bounds below follow the public sampling moduli, not samples. */
static int fair_operation, fair_failures;
static unsigned fair_calls[2], direct_calls, basis_calls;
static const unsigned scalar_lengths[3][2][16] = {
    {
        { THREEpF_bitlen, THREEpF_bitlen, THREEpF_bitlen,
          POWER_OF_2, POWER_OF_2, POWER_OF_2,
          THREE_FIVE_bitlen, THREE_FIVE_bitlen, THREE_FIVE_bitlen, POWER_OF_2 - 2 },
        { THREEpF_bitlen - (POWER_OF_2 == 128 ? 1 : 2),
          THREEpF_bitlen - (POWER_OF_2 == 128 ? 1 : 2),
          POWER_OF_2 - 4, POWER_OF_2 - 4, POWER_OF_2 - 4,
          (POWER_OF_2 == 128 ? 126 : POWER_OF_2 == 192 ? 189 : 256),
          (POWER_OF_2 == 128 ? 126 : POWER_OF_2 == 192 ? 189 : 256),
          (POWER_OF_2 == 128 ? 126 : POWER_OF_2 == 192 ? 189 : 256),
          THREE_FIVE_bitlen, THREE_FIVE_bitlen, THREE_FIVE_bitlen,
          POWER_OF_2 - 2, POWER_OF_2 - 2,
          THREE_FIVE_bitlen, THREE_FIVE_bitlen, THREE_FIVE_bitlen }
    },
    {
        { POWER_OF_2 - 2, FIVEpF_bitlen, FIVEpF_bitlen, FIVEpF_bitlen,
          POWER_OF_2 - 2, FIVEpF_bitlen, FIVEpF_bitlen },
        { POWER_OF_2 - 2, POWER_OF_2 - 2, POWER_OF_2 - 2, POWER_OF_2 - 2 }
    },
    {
        { POWER_OF_2, FIVEpF_bitlen, FIVEpF_bitlen, FIVEpF_bitlen },
        { POWER_OF_2 - 4, POWER_OF_2 - 4, POWER_OF_2 - 4,
          POWER_OF_2, POWER_OF_2, FIVEpF_bitlen, FIVEpF_bitlen }
    }
};
static const unsigned scalar_counts[3][2] = { { 10, 16 }, { 7, 4 }, { 4, 7 } };

static void
scalar_length(int kind, unsigned bits, const digit_t *k, const digit_t *l)
{
    unsigned call = fair_calls[kind]++;
    if (call >= scalar_counts[fair_operation][kind] || bits != scalar_lengths[fair_operation][kind][call]) {
        fprintf(stderr, "operation=%d kind=%d call=%u bits=%u expected=%u\n",
                fair_operation, kind, call, bits,
                call < scalar_counts[fair_operation][kind] ? scalar_lengths[fair_operation][kind][call] : 0);
        fair_failures++;
    }
    for (unsigned bit = kind ? NWORDS_ORDER * RADIX : bits; bit < NWORDS_ORDER * RADIX; bit++) {
        if (((k[bit / RADIX] | l[bit / RADIX]) >> (bit % RADIX)) & 1) {
            fprintf(stderr, "scalar exceeds public loop bound\n");
            fair_failures++;
            break;
        }
    }
}

int __real_ec_biscalar_mul_bounded(ec_point_t *, const ec_curve_t *,
    const digit_t *, const digit_t *, const ec_basis_t *, int);

int __real_xDBLMUL_bounded(ec_point_t *, const ec_point_t *, const digit_t *,
    const ec_point_t *, const digit_t *, const ec_point_t *, const ec_curve_t *, int);

void __real_xMULv2(ec_point_t *, const ec_point_t *, const digit_t *, int, const ec_point_t *);

void __real_ec_curve_normalize_A24(ec_curve_t *);

static int
fair_test(void)
{
    fair_failures = 0;
    poke_sk_t sk = { 0 };
    poke_pk_t pk = { 0 };
    poke_ct_t ct = { 0 };
    unsigned char message[32] = { 0 }, output[32] = { 0 };
    size_t size = 0;
    for (fair_operation = 0; fair_operation < 3; fair_operation++) {
        int ok;
        memset(fair_calls, 0, sizeof(fair_calls));
        direct_calls = basis_calls = 0;
#if POKE_COMPONENT_PROFILE
        poke_component_profile_begin((poke_component_profile_op_t)fair_operation);
#endif
        if (fair_operation == 0) ok = keygen(&sk, &pk);
        else if (fair_operation == 1) ok = encrypt(&ct, &pk, message, sizeof(message), NULL, 0);
        else ok = decrypt(output, &size, &ct, &sk);
        if (!ok) return 1;
#if POKE_TEST_LEVEL == 1
        if (fair_operation == 1 && (basis_calls != 0 || direct_calls != 7)) {
            fprintf(stderr, "Encrypt biscalar routing: helpers=%u direct=%u\n",
                    basis_calls, direct_calls);
            fair_failures++;
        }
#endif
#if POKE_COMPONENT_PROFILE
        if (!poke_component_profile_end((poke_component_profile_op_t)fair_operation)) return 1;
#endif
        for (int kind = 0; kind < 2; kind++) {
            if (fair_calls[kind] != scalar_counts[fair_operation][kind]) fair_failures++;
        }
    }
    if (size != sizeof(message) || memcmp(output, message, size)) fair_failures++;
    printf("matched scalar bounds and preparation: %s\n", fair_failures ? "FAIL" : "PASS");
    return fair_failures != 0;
}

#endif

#ifndef POKE_TEST_LIBRARY
#if POKE_TEST_MATCHED
int __real_represent_integer(quat_alg_elem_t *, ibz_t *, const quat_alg_t *);

int
__wrap_represent_integer(quat_alg_elem_t *gamma,
                         ibz_t *norm,
                         const quat_alg_t *algebra)
{
    if (scalar_case == CASE_FAILURE) { represent_calls++; return 0; }
    return __real_represent_integer(gamma, norm, algebra);
}
#endif

#if POKE_TEST_MATCHED
int __wrap_ec_biscalar_mul_bounded(ec_point_t *r, const ec_curve_t *e,
    const digit_t *k, const digit_t *l, const ec_basis_t *b, int bits)
{
    if (scalar_case == CASE_FAIR) {
        basis_calls++;
        scalar_length(0, bits, k, l);
    }
    return __real_ec_biscalar_mul_bounded(r, e, k, l, b, bits);
}
#endif

#if POKE_TEST_MATCHED
int __wrap_xDBLMUL_bounded(ec_point_t *r, const ec_point_t *p, const digit_t *k,
    const ec_point_t *q, const digit_t *l, const ec_point_t *d, const ec_curve_t *e, int bits)
{
    if (scalar_case == CASE_FAIR) {
        direct_calls++;
        scalar_length(0, bits, k, l);
    }
    return __real_xDBLMUL_bounded(r, p, k, q, l, d, e, bits);
}
#endif

#if POKE_TEST_MATCHED
void __wrap_xMULv2(ec_point_t *r, const ec_point_t *p, const digit_t *k, int bits,
                   const ec_point_t *a24)
{
    if (scalar_case == CASE_FAIR) {
        /* Basis generation also calls xMULv2 with cofactor lengths. */
        if (bits == POWER_OF_2 || bits == POWER_OF_2 - 2 || bits == POWER_OF_2 - 4 ||
            bits == POWER_OF_2 - 3 || bits == THREEpF_bitlen || bits == THREEpF_bitlen - 1 ||
            bits == THREEpF_bitlen - 2 || bits == THREE_FIVE_bitlen || bits == FIVEpF_bitlen)
            scalar_length(1, bits, k, k);
    }
    __real_xMULv2(r, p, k, bits, a24);
}
#endif

#if POKE_TEST_MATCHED
void __wrap_ec_curve_normalize_A24(ec_curve_t *e)
{
    if (scalar_case == CASE_FAIR) {
#if POKE_COMPONENT_PROFILE
        uint64_t start;
        if (!poke_component_profile_try_stage(&start)) {
            fprintf(stderr, "curve preparation charged to a component\n");
            fair_failures++;
        } else {
            poke_component_profile_end_stage(POKE_COMPONENT_STAGE_INTEGER_INVERSION, start);
        }
#endif
    }
    __real_ec_curve_normalize_A24(e);
}
#endif

#endif

#ifndef POKE_TEST_LIBRARY
int
main(int argc, char **argv)
{
    const char *selected = "kem";
    if (argc > 1 && !strcmp(argv[1], "--case")) {
        if (argc < 3) return 2;
        selected = argv[2]; argc -= 2; argv += 2;
    }
    if (!strcmp(selected, "kem")) return pk_kem(argc, argv);
#if POKE_TEST_MATCHED
    if (!strcmp(selected, "matrix")) return matrix_test();
    if (!strcmp(selected, "ladder")) return ladder_test();
    if (!strcmp(selected, "failure")) {
        scalar_case = CASE_FAILURE;
        return failure_test();
    }
    if (!strcmp(selected, "fairness")) {
        scalar_case = CASE_FAIR;
        return fair_test();
    }
#endif
    fprintf(stderr, "unknown protocol test: %s\n", selected);
    return 2;
}
#endif
