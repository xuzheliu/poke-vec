/* Generated once from the former focused runners, then maintained as source. */

/* ---- dlog_bench ---- */
#define average_per_call dlog_bench_average_per_call
#define bench_ct_eq_u8 dlog_bench_bench_ct_eq_u8
#define bench_digit_mask_4x dlog_bench_bench_digit_mask_4x
#define bench_dlog dlog_bench_bench_dlog
#define bench_fp2_dlog_35_4x_only dlog_bench_bench_fp2_dlog_35_4x_only
#define bench_fp2_dlog_5e_4x_only dlog_bench_bench_fp2_dlog_5e_4x_only
#define bench_mp4_add dlog_bench_bench_mp4_add
#define bench_mp4_add_weighted_digits dlog_bench_bench_mp4_add_weighted_digits
#define bench_mp4_checksum dlog_bench_bench_mp4_checksum
#define bench_mp4_reconstruct_35 dlog_bench_bench_mp4_reconstruct_35
#define bench_mp4_reconstruct_5 dlog_bench_bench_mp4_reconstruct_5
#define bench_mp4_term_from_digit_multiples dlog_bench_bench_mp4_term_from_digit_multiples
#define bench_mp4_zero dlog_bench_bench_mp4_zero
#define bench_mp_multiples_for_weight dlog_bench_bench_mp_multiples_for_weight
#define check_correctness dlog_bench_check_correctness
#define checksum_fp2s dlog_bench_checksum_fp2s
#define checksum_scalar dlog_bench_checksum_scalar
#define checksum_scalars dlog_bench_checksum_scalars
#define cmp_u64 dlog_bench_cmp_u64
#define dlog_bench_fixture_t dlog_bench_dlog_bench_fixture_t
#define dlog_fn_t dlog_bench_dlog_fn_t
#define fill_mp_digits dlog_bench_fill_mp_digits
#define main dlog_bench_main
#define make_composite_35_generator dlog_bench_make_composite_35_generator
#define make_dlog_input dlog_bench_make_dlog_input
#define make_power_dlog_outputs_35 dlog_bench_make_power_dlog_outputs_35
#define make_power_dlog_outputs_5 dlog_bench_make_power_dlog_outputs_5
#define make_weil_generator dlog_bench_make_weil_generator
#define median_per_call dlog_bench_median_per_call
#define mix_u64 dlog_bench_mix_u64
#define mp4_64_bench_t dlog_bench_mp4_64_bench_t
#define print_row dlog_bench_print_row
#define print_split_row dlog_bench_print_split_row
#define run_dlog dlog_bench_run_dlog
#define scalar_mod_sub dlog_bench_scalar_mod_sub
#define scalars_equal dlog_bench_scalars_equal
#define set_order_minus_small dlog_bench_set_order_minus_small
#define set_small_scalar dlog_bench_set_small_scalar
#include "curve.h"
#include "fpx.h"

#include <curve_extras.h>
#include <bench.h>
#include <biextension.h>
#include <ec_params.h>
#include <endomorphism_action.h>
#include <mp.h>
#include <torsion_constants.h>

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>


/* A fixed degree-3 image supplies valid points on A != 0. Construct once,
 * outside all timers; scalar and vector layouts use the same images. */
static void
bench_curve(ec_curve_t *curve, ec_basis_t basis[3])
{
    ec_isog_odd_t isog = { 0 };
    digit_t scalar[NWORDS_ORDER] = { 0 };
    ibz_t order, remainder;
    ec_point_t a24;

    ibz_init(&order);
    ibz_init(&remainder);
    ibz_div(&order, &remainder, &TORSION_PLUS_3POWER, &ibz_const_three);
    ibz_to_digits(scalar, &order);
    isog.curve = CURVE_E0;
    AC_to_A24(&a24, &isog.curve);
    xMULv2(&isog.ker_plus, &BASIS_THREE.P, scalar, ibz_bitsize(&order), &a24);
    ec_set_zero(&isog.ker_minus);
    isog.degree[0] = 1;
    basis[0] = BASIS_EVEN;
    basis[1] = BASIS_C;
    basis[2] = BASIS_THREE;
    ec_point_t points[9];
    for (int i = 0; i < 3; i++) {
        points[3 * i] = basis[i].P;
        points[3 * i + 1] = basis[i].Q;
        points[3 * i + 2] = basis[i].PmQ;
    }
    ec_eval_three(curve, &isog, points, 9);
    for (int i = 0; i < 3; i++) {
        basis[i].P = points[3 * i];
        basis[i].Q = points[3 * i + 1];
        basis[i].PmQ = points[3 * i + 2];
    }
    if (fp2_is_zero(&curve->A)) {
        fprintf(stderr, "general-curve fixture has A=0\n");
        abort();
    }
    fp2_inv(&curve->C);
    fp2_mul(&curve->A, &curve->A, &curve->C);
    fp2_set_one(&curve->C);
    curve->is_A24_computed_and_normalized = false;
    ec_curve_normalize_A24(curve);
    ibz_finalize(&remainder);
    ibz_finalize(&order);
}

#define DEFAULT_OUTER_LOOPS 10
#define DEFAULT_INNER_LOOPS 1
#define MAX_OUTER_LOOPS 1001

bool fp2_dlog_5e_4x(digit_t *scal[4], const fp2_t f[4], const fp2_t *g, int e);
bool fp2_dlog_35_4x(digit_t *scal[4], const fp2_t f[4], const fp2_t *g);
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

typedef struct dlog_bench_fixture_t
{
    ec_basis_t PQ;
    ec_basis_t basis;
    ec_curve_t curve;
} dlog_bench_fixture_t;

typedef struct mp4_64_bench_t
{
    __m512i limb[NWORDS_ORDER];
} mp4_64_bench_t;

static int
cmp_u64(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a;
    const uint64_t y = *(const uint64_t *)b;

    return (x > y) - (x < y);
}

static uint64_t
mix_u64(uint64_t acc, uint64_t x)
{
    acc ^= x + UINT64_C(0x9e3779b97f4a7c15) + (acc << 6) + (acc >> 2);
    return acc;
}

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

static uint64_t
checksum_scalar(const digit_t *a)
{
    uint64_t acc = 0;

    for (int i = 0; i < NWORDS_ORDER; i++) {
        acc = mix_u64(acc, a[i]);
    }

    return acc;
}

static uint64_t
checksum_scalars(const digit_t *p1, const digit_t *q1, const digit_t *p2, const digit_t *q2)
{
    uint64_t acc = 0;

    acc = mix_u64(acc, checksum_scalar(p1));
    acc = mix_u64(acc, checksum_scalar(q1));
    acc = mix_u64(acc, checksum_scalar(p2));
    acc = mix_u64(acc, checksum_scalar(q2));
    return acc;
}

static uint64_t
checksum_fp2s(const fp2_t w[5])
{
    uint64_t acc = 0;

    for (int i = 0; i < 5; i++) {
        for (int j = 0; j < FP_LIMBS; j++) {
            acc = mix_u64(acc, w[i].re[j]);
            acc = mix_u64(acc, w[i].im[j]);
        }
    }

    return acc;
}

static void
make_dlog_input(dlog_bench_fixture_t *in, const ec_basis_t *source, const digit_t *order)
{
    digit_t p1[NWORDS_ORDER];
    digit_t q1[NWORDS_ORDER];
    digit_t p2[NWORDS_ORDER];
    digit_t q2[NWORDS_ORDER];
    digit_t pmq_p[NWORDS_ORDER];
    digit_t pmq_q[NWORDS_ORDER];

    in->curve = CURVE_E0;
    in->PQ = *source;

    set_order_minus_small(p1, order, 7);
    set_order_minus_small(q1, order, 17);
    set_order_minus_small(p2, order, 103);
    set_order_minus_small(q2, order, 409);
    scalar_mod_sub(pmq_p, p1, p2, order);
    scalar_mod_sub(pmq_q, q1, q2, order);

    ec_biscalar_mul(&in->basis.P, &in->curve, p1, q1, &in->PQ);
    ec_biscalar_mul(&in->basis.Q, &in->curve, p2, q2, &in->PQ);
    ec_biscalar_mul(&in->basis.PmQ, &in->curve, pmq_p, pmq_q, &in->PQ);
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
make_power_dlog_outputs_5(fp2_t w[5])
{
    make_weil_generator(&w[0], &BASIS_C, FIVEpF, FIVEpF_bitlen);
    for (int i = 0; i < 4; i++) {
        digit_t exp[NWORDS_ORDER] = { 0 };
        static const digit_t offsets[4] = { 7, 17, 103, 409 };

        set_order_minus_small(exp, FIVEpF, offsets[i]);
        fp2_pow_vartime(&w[i + 1], &w[0], exp, NWORDS_ORDER);
    }
}

static void
make_power_dlog_outputs_35(fp2_t w[5])
{
    make_composite_35_generator(&w[0]);
    for (int i = 0; i < 4; i++) {
        digit_t exp[NWORDS_ORDER] = { 0 };
        static const digit_t offsets[4] = { 7, 17, 103, 409 };

        set_order_minus_small(exp, THREE_FIVE_pF, offsets[i]);
        fp2_pow_vartime(&w[i + 1], &w[0], exp, NWORDS_ORDER);
    }
}

static void
run_dlog(dlog_fn_t fn,
         const dlog_bench_fixture_t *fixture,
         digit_t *p1,
         digit_t *q1,
         digit_t *p2,
         digit_t *q2)
{
    ec_basis_t PQ = fixture->PQ;
    ec_basis_t basis = fixture->basis;
    ec_curve_t curve = fixture->curve;

    memset(p1, 0, NWORDS_ORDER * sizeof(digit_t));
    memset(q1, 0, NWORDS_ORDER * sizeof(digit_t));
    memset(p2, 0, NWORDS_ORDER * sizeof(digit_t));
    memset(q2, 0, NWORDS_ORDER * sizeof(digit_t));

    fn(p1, q1, p2, q2, &PQ, &basis, &curve);
}

static uint64_t
bench_fp2_dlog_5e_4x_only(const fp2_t w[5], int outer_loops, int inner_loops, uint64_t *runs)
{
    fp2_t targets[4] = { w[1], w[2], w[3], w[4] };
    uint64_t checksum = 0;

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        digit_t q1[NWORDS_ORDER];
        digit_t p1[NWORDS_ORDER];
        digit_t q2[NWORDS_ORDER];
        digit_t p2[NWORDS_ORDER];
        digit_t *out[4] = { q1, p1, q2, p2 };
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            memset(q1, 0, NWORDS_ORDER * sizeof(digit_t));
            memset(p1, 0, NWORDS_ORDER * sizeof(digit_t));
            memset(q2, 0, NWORDS_ORDER * sizeof(digit_t));
            memset(p2, 0, NWORDS_ORDER * sizeof(digit_t));
            if (!fp2_dlog_5e_4x(out, targets, &w[0], POWER_OF_5)) {
                fprintf(stderr, "fp2_dlog_5e_4x failed during bench\n");
                exit(1);
            }
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        checksum = mix_u64(checksum, checksum_scalars(p1, q1, p2, q2));
    }

    return checksum;
}

static uint64_t
bench_fp2_dlog_35_4x_only(const fp2_t w[5], int outer_loops, int inner_loops, uint64_t *runs)
{
    fp2_t targets[4] = { w[1], w[2], w[3], w[4] };
    uint64_t checksum = 0;

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        digit_t q1[NWORDS_ORDER];
        digit_t p1[NWORDS_ORDER];
        digit_t q2[NWORDS_ORDER];
        digit_t p2[NWORDS_ORDER];
        digit_t *out[4] = { q1, p1, q2, p2 };
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            memset(q1, 0, NWORDS_ORDER * sizeof(digit_t));
            memset(p1, 0, NWORDS_ORDER * sizeof(digit_t));
            memset(q2, 0, NWORDS_ORDER * sizeof(digit_t));
            memset(p2, 0, NWORDS_ORDER * sizeof(digit_t));
            if (!fp2_dlog_35_4x(out, targets, &w[0])) {
                fprintf(stderr, "fp2_dlog_35_4x failed during bench\n");
                exit(1);
            }
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        checksum = mix_u64(checksum, checksum_scalars(p1, q1, p2, q2));
    }

    return checksum;
}

static unsigned
bench_ct_eq_u8(uint8_t a, unsigned b)
{
    unsigned x = (unsigned)a ^ b;

    x |= 0u - x;
    return 1u ^ (x >> 31);
}

static unsigned
bench_digit_mask_4x(const uint8_t digit[4], unsigned value)
{
    unsigned mask = 0;

    for (int i = 0; i < 4; i++) {
        mask |= bench_ct_eq_u8(digit[i], value) << i;
    }

    return mask;
}

static void
bench_mp4_zero(mp4_64_bench_t *r)
{
    for (int i = 0; i < NWORDS_ORDER; i++) {
        r->limb[i] = VZERO;
    }
}

static void
bench_mp4_add(mp4_64_bench_t *r, const mp4_64_bench_t *a, const mp4_64_bench_t *b)
{
    const __m512i one = VSET1(1);
    __m512i carry = VZERO;

    for (int i = 0; i < NWORDS_ORDER; i++) {
        __m512i sum_ab = VADD(a->limb[i], b->limb[i]);
        __mmask8 carry_ab = _mm512_cmplt_epu64_mask(sum_ab, a->limb[i]);
        __m512i sum = VADD(sum_ab, carry);
        __mmask8 carry_c = _mm512_cmplt_epu64_mask(sum, sum_ab);
        __mmask8 carry_mask = (carry_ab | carry_c) & 0x0f;

        r->limb[i] = sum;
        carry = _mm512_maskz_mov_epi64(carry_mask, one);
    }
}

static void
bench_mp4_term_from_digit_multiples(mp4_64_bench_t *term,
                                    const digit_t multiples[5][NWORDS_ORDER],
                                    const uint8_t digit[4],
                                    int radix)
{
    for (int i = 0; i < NWORDS_ORDER; i++) {
        term->limb[i] = VZERO;
        for (int d = 0; d < radix; d++) {
            const __m512i candidate = VSET(0,
                                           0,
                                           0,
                                           0,
                                           multiples[d][i],
                                           multiples[d][i],
                                           multiples[d][i],
                                           multiples[d][i]);
            const __mmask8 mask = (__mmask8)(bench_digit_mask_4x(digit, (unsigned)d) & 0x0f);

            term->limb[i] = VMBLEND(mask, term->limb[i], candidate);
        }
    }
}

static void
bench_mp_multiples_for_weight(digit_t multiples[5][NWORDS_ORDER], const digit_t weight[NWORDS_ORDER], int radix)
{
    memset(multiples, 0, 5 * NWORDS_ORDER * sizeof(digit_t));
    for (int i = 1; i < radix; i++) {
        mp_add(multiples[i], multiples[i - 1], weight, NWORDS_ORDER);
    }
}

static void
bench_mp4_add_weighted_digits(mp4_64_bench_t *acc,
                              uint8_t digits[][4],
                              int len,
                              int radix,
                              const digit_t start_weight[NWORDS_ORDER])
{
    digit_t weight[NWORDS_ORDER];

    memcpy(weight, start_weight, NWORDS_ORDER * sizeof(digit_t));
    for (int i = 0; i < len; i++) {
        digit_t multiples[5][NWORDS_ORDER];
        mp4_64_bench_t term;

        bench_mp_multiples_for_weight(multiples, weight, radix);
        bench_mp4_term_from_digit_multiples(&term, multiples, digits[i], radix);
        bench_mp4_add(acc, acc, &term);

        if (i + 1 < len) {
            if (radix == 3) {
                mp_mul3(weight, weight, NWORDS_ORDER);
            } else {
                mp_mul5(weight, weight, NWORDS_ORDER);
            }
        }
    }
}

static uint64_t
bench_mp4_checksum(const mp4_64_bench_t *a)
{
    uint64_t acc = 0;

    for (int i = 0; i < NWORDS_ORDER; i++) {
        uint64_t lane[8];

        _mm512_storeu_si512((__m512i *)lane, a->limb[i]);
        for (int j = 0; j < 4; j++) {
            acc = mix_u64(acc, lane[j]);
        }
    }

    return acc;
}

static void
fill_mp_digits(uint8_t digits[][4], int len, int radix)
{
    for (int i = 0; i < len; i++) {
        for (int lane = 0; lane < 4; lane++) {
            digits[i][lane] = (uint8_t)((i + 2 * lane) % radix);
        }
    }
}

static uint64_t
bench_mp4_reconstruct_5(int outer_loops, int inner_loops, uint64_t *runs)
{
    static const digit_t one[NWORDS_ORDER] = { 1 };
    uint8_t digits5[POWER_OF_5][4];
    uint64_t checksum = 0;

    fill_mp_digits(digits5, POWER_OF_5, 5);
    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        mp4_64_bench_t acc;
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            bench_mp4_zero(&acc);
            bench_mp4_add_weighted_digits(&acc, digits5, POWER_OF_5, 5, one);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        checksum = mix_u64(checksum, bench_mp4_checksum(&acc));
    }

    return checksum;
}

static uint64_t
bench_mp4_reconstruct_35(int outer_loops, int inner_loops, uint64_t *runs)
{
    static const digit_t one[NWORDS_ORDER] = { 1 };
    uint8_t digits3[POWER_OF_3][4];
    uint8_t digits5[POWER_OF_5][4];
    uint64_t checksum = 0;

    fill_mp_digits(digits3, POWER_OF_3, 3);
    fill_mp_digits(digits5, POWER_OF_5, 5);
    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        mp4_64_bench_t acc;
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            bench_mp4_zero(&acc);
            bench_mp4_add_weighted_digits(&acc, digits3, POWER_OF_3, 3, one);
            bench_mp4_add_weighted_digits(&acc, digits5, POWER_OF_5, 5, THREEpF);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        checksum = mix_u64(checksum, bench_mp4_checksum(&acc));
    }

    return checksum;
}

static int
check_correctness(const char *label, const dlog_bench_fixture_t *fixture, dlog_fn_t ref_fn, dlog_fn_t opt_fn)
{
    digit_t ref_p1[NWORDS_ORDER];
    digit_t ref_q1[NWORDS_ORDER];
    digit_t ref_p2[NWORDS_ORDER];
    digit_t ref_q2[NWORDS_ORDER];
    digit_t opt_p1[NWORDS_ORDER];
    digit_t opt_q1[NWORDS_ORDER];
    digit_t opt_p2[NWORDS_ORDER];
    digit_t opt_q2[NWORDS_ORDER];

    run_dlog(ref_fn, fixture, ref_p1, ref_q1, ref_p2, ref_q2);
    run_dlog(opt_fn, fixture, opt_p1, opt_q1, opt_p2, opt_q2);

    if (!scalars_equal(ref_p1, opt_p1) ||
        !scalars_equal(ref_q1, opt_q1) ||
        !scalars_equal(ref_p2, opt_p2) ||
        !scalars_equal(ref_q2, opt_q2)) {
        printf("%s correctness: FAIL\n", label);
        return 0;
    }

    printf("%s correctness: PASS\n", label);
    return 1;
}

static uint64_t
bench_dlog(dlog_fn_t fn, const dlog_bench_fixture_t *fixture, int outer_loops, int inner_loops, uint64_t *runs)
{
    uint64_t checksum = 0;

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        digit_t p1[NWORDS_ORDER];
        digit_t q1[NWORDS_ORDER];
        digit_t p2[NWORDS_ORDER];
        digit_t q2[NWORDS_ORDER];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            run_dlog(fn, fixture, p1, q1, p2, q2);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        checksum = mix_u64(checksum, checksum_scalars(p1, q1, p2, q2));
    }

    return checksum;
}

static double
median_per_call(uint64_t *runs, int outer_loops, int inner_loops)
{
    bench_samples(__func__, runs, outer_loops, inner_loops);
    qsort(runs, (size_t)outer_loops, sizeof(uint64_t), cmp_u64);
    return (double)runs[outer_loops / 2] / (double)inner_loops;
}

static double
average_per_call(const uint64_t *runs, int outer_loops, int inner_loops)
{
    uint64_t total = 0;

    for (int i = 0; i < outer_loops; i++) {
        total += runs[i];
    }

    return (double)total / ((double)outer_loops * (double)inner_loops);
}

static void
print_row(const char *name,
          double median,
          double average,
          double ref_median,
          uint64_t checksum,
          int is_ref)
{
    if (is_ref) {
        printf("  %-34s median=%12.2f avg=%12.2f checksum=%016llx\n",
               name,
               median,
               average,
               (unsigned long long)checksum);
    } else {
        printf("  %-34s median=%12.2f avg=%12.2f speedup=%6.3fx checksum=%016llx\n",
               name,
               median,
               average,
               ref_median / median,
               (unsigned long long)checksum);
    }
}

static void
print_split_row(const char *name, double total, double dlog)
{
    const double front = total - dlog;

    printf("  %-34s front=%12.2f (%5.1f%%) dlog=%12.2f (%5.1f%%)\n",
           name,
           front,
           100.0 * front / total,
           dlog,
           100.0 * dlog / total);
}

int
main(int argc, char **argv)
{
    int outer_loops = DEFAULT_OUTER_LOOPS;
    int inner_loops = DEFAULT_INNER_LOOPS;
    dlog_bench_fixture_t fixture5;
    dlog_bench_fixture_t fixture35;
    fp2_t w5[5];
    fp2_t w35[5];
    uint64_t ref5_runs[MAX_OUTER_LOOPS];
    uint64_t opt5_runs[MAX_OUTER_LOOPS];
    uint64_t ref35_runs[MAX_OUTER_LOOPS];
    uint64_t opt35_runs[MAX_OUTER_LOOPS];
    uint64_t dlog5_runs[MAX_OUTER_LOOPS];
    uint64_t dlog35_runs[MAX_OUTER_LOOPS];
    uint64_t mp5_runs[MAX_OUTER_LOOPS];
    uint64_t mp35_runs[MAX_OUTER_LOOPS];

    if (argc > 1) {
        outer_loops = atoi(argv[1]);
    }
    if (argc > 2) {
        inner_loops = atoi(argv[2]);
    }
    if (outer_loops <= 0 || outer_loops > MAX_OUTER_LOOPS || inner_loops <= 0) {
        fprintf(stderr, "usage: %s [outer<=%d] [inner]\n", argv[0], MAX_OUTER_LOOPS);
        return 2;
    }

    make_dlog_input(&fixture5, &BASIS_C, FIVEpF);
    make_dlog_input(&fixture35, &BASIS_CHALLENGE, THREE_FIVE_pF);
    make_power_dlog_outputs_5(w5);
    make_power_dlog_outputs_35(w35);

    if (!check_correctness("ec_dlog_weil_5", &fixture5, ec_dlog_weil_5, ec_dlog_weil_5_pairing_parallel) ||
        !check_correctness("ec_dlog_weil_35", &fixture35, ec_dlog_weil_35, ec_dlog_weil_35_pairing_parallel)) {
        return 1;
    }

    const uint64_t ref5_checksum =
        bench_dlog(ec_dlog_weil_5, &fixture5, outer_loops, inner_loops, ref5_runs);
    const uint64_t opt5_checksum =
        bench_dlog(ec_dlog_weil_5_pairing_parallel, &fixture5, outer_loops, inner_loops, opt5_runs);
    const uint64_t ref35_checksum =
        bench_dlog(ec_dlog_weil_35, &fixture35, outer_loops, inner_loops, ref35_runs);
    const uint64_t opt35_checksum =
        bench_dlog(ec_dlog_weil_35_pairing_parallel, &fixture35, outer_loops, inner_loops, opt35_runs);
    const uint64_t dlog5_checksum =
        bench_fp2_dlog_5e_4x_only(w5, outer_loops, inner_loops, dlog5_runs);
    const uint64_t dlog35_checksum =
        bench_fp2_dlog_35_4x_only(w35, outer_loops, inner_loops, dlog35_runs);

    const int mp_inner_loops = inner_loops < 1000 ? inner_loops * 1000 : inner_loops;
    const uint64_t mp5_checksum =
        bench_mp4_reconstruct_5(outer_loops, mp_inner_loops, mp5_runs);
    const uint64_t mp35_checksum =
        bench_mp4_reconstruct_35(outer_loops, mp_inner_loops, mp35_runs);

    const double ref5_median = median_per_call(ref5_runs, outer_loops, inner_loops);
    const double opt5_median = median_per_call(opt5_runs, outer_loops, inner_loops);
    const double ref35_median = median_per_call(ref35_runs, outer_loops, inner_loops);
    const double opt35_median = median_per_call(opt35_runs, outer_loops, inner_loops);
    const double dlog5_median = median_per_call(dlog5_runs, outer_loops, inner_loops);
    const double dlog35_median = median_per_call(dlog35_runs, outer_loops, inner_loops);
    const double mp5_median = median_per_call(mp5_runs, outer_loops, mp_inner_loops);
    const double mp35_median = median_per_call(mp35_runs, outer_loops, mp_inner_loops);

    printf("dlog Weil bench: ref Oracle ec_dlog_weil_* vs pairing_parallel + fp2_dlog_4x\n");
    printf("outer=%d inner=%d units=%s\n", outer_loops, inner_loops, BENCH_UNITS);
    print_row("ref_ec_dlog_weil_5",
              ref5_median,
              average_per_call(ref5_runs, outer_loops, inner_loops),
              ref5_median,
              ref5_checksum,
              1);
    print_row("opt_ec_dlog_weil_5_pairing_parallel",
              opt5_median,
              average_per_call(opt5_runs, outer_loops, inner_loops),
              ref5_median,
              opt5_checksum,
              0);
    print_row("ref_ec_dlog_weil_35",
              ref35_median,
              average_per_call(ref35_runs, outer_loops, inner_loops),
              ref35_median,
              ref35_checksum,
              1);
    print_row("opt_ec_dlog_weil_35_pairing_parallel",
              opt35_median,
              average_per_call(opt35_runs, outer_loops, inner_loops),
              ref35_median,
              opt35_checksum,
              0);

    printf("breakdown estimate: opt total minus dlog-only, units=%s\n", BENCH_UNITS);
    print_row("fp2_dlog_5e_4x_only",
              dlog5_median,
              average_per_call(dlog5_runs, outer_loops, inner_loops),
              dlog5_median,
              dlog5_checksum,
              1);
    print_split_row("opt_ec_dlog_weil_5", opt5_median, dlog5_median);
    print_row("fp2_dlog_35_4x_only",
              dlog35_median,
              average_per_call(dlog35_runs, outer_loops, inner_loops),
              dlog35_median,
              dlog35_checksum,
              1);
    print_split_row("opt_ec_dlog_weil_35", opt35_median, dlog35_median);

    printf("mp4 reconstruction microbench: inner=%d units=%s\n", mp_inner_loops, BENCH_UNITS);
    print_row("mp4_reconstruct_5_digits",
              mp5_median,
              average_per_call(mp5_runs, outer_loops, mp_inner_loops),
              mp5_median,
              mp5_checksum,
              1);
    print_row("mp4_reconstruct_35_digits",
              mp35_median,
              average_per_call(mp35_runs, outer_loops, mp_inner_loops),
              mp35_median,
              mp35_checksum,
              1);

    return 0;
}

#undef average_per_call
#undef bench_ct_eq_u8
#undef bench_digit_mask_4x
#undef bench_dlog
#undef bench_fp2_dlog_35_4x_only
#undef bench_fp2_dlog_5e_4x_only
#undef bench_mp4_add
#undef bench_mp4_add_weighted_digits
#undef bench_mp4_checksum
#undef bench_mp4_reconstruct_35
#undef bench_mp4_reconstruct_5
#undef bench_mp4_term_from_digit_multiples
#undef bench_mp4_zero
#undef bench_mp_multiples_for_weight
#undef check_correctness
#undef checksum_fp2s
#undef checksum_scalar
#undef checksum_scalars
#undef cmp_u64
#undef dlog_bench_fixture_t
#undef dlog_fn_t
#undef fill_mp_digits
#undef main
#undef make_composite_35_generator
#undef make_dlog_input
#undef make_power_dlog_outputs_35
#undef make_power_dlog_outputs_5
#undef make_weil_generator
#undef median_per_call
#undef mix_u64
#undef mp4_64_bench_t
#undef print_row
#undef print_split_row
#undef run_dlog
#undef scalar_mod_sub
#undef scalars_equal
#undef set_order_minus_small
#undef set_small_scalar
#undef DEFAULT_INNER_LOOPS
#undef DEFAULT_OUTER_LOOPS
#undef MAX_OUTER_LOOPS

/* ---- cubical_bench ---- */
#define average_per_batch cubical_bench_average_per_batch
#define bench_cladder2x_production_pairs cubical_bench_bench_cladder2x_production_pairs
#define bench_cladder4x_production_jobs cubical_bench_bench_cladder4x_production_jobs
#define bench_cladder8x_production_jobs cubical_bench_bench_cladder8x_production_jobs
#define bench_input_t cubical_bench_bench_input_t
#define bench_pair_t cubical_bench_bench_pair_t
#define bench_scalar_4x_jobs cubical_bench_bench_scalar_4x_jobs
#define bench_scalar_8x_jobs cubical_bench_bench_scalar_8x_jobs
#define bench_scalar_production_pairs cubical_bench_bench_scalar_production_pairs
#define checksum_ec cubical_bench_checksum_ec
#define checksum_ec51 cubical_bench_checksum_ec51
#define checksum_fp2 cubical_bench_checksum_fp2
#define checksum_fp2_51 cubical_bench_checksum_fp2_51
#define cmp_u64 cubical_bench_cmp_u64
#define cubical_ladder2x_fn cubical_bench_cubical_ladder2x_fn
#define fp2_64to51_local cubical_bench_fp2_64to51_local
#define main cubical_bench_main
#define make_dlog35_input cubical_bench_make_dlog35_input
#define median_per_batch cubical_bench_median_per_batch
#define mix_u64 cubical_bench_mix_u64
#define normalize_points_i cubical_bench_normalize_points_i
#define pack_4x_jobs cubical_bench_pack_4x_jobs
#define pack_8x_jobs cubical_bench_pack_8x_jobs
#define prepare_input cubical_bench_prepare_input
#define prepare_pair cubical_bench_prepare_pair
#define print_4x_row cubical_bench_print_4x_row
#define print_8x_row cubical_bench_print_8x_row
#define print_row cubical_bench_print_row
#define set_small_scalar cubical_bench_set_small_scalar
#include <curve.h>
#include <curve_extras.h>
#include <fp2.h>


#define DEFAULT_OUTER_LOOPS 20
#define DEFAULT_INNER_LOOPS 10
#define MAX_OUTER_LOOPS 1001
#define NPAIR_BATCH 5
#define NLADDER_BATCH (2 * NPAIR_BATCH)
#define NPAIR_4X 2
#define NLADDER_4X (2 * NPAIR_4X)
#define NPAIR_8X 4
#define NLADDER_8X (2 * NPAIR_8X)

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

typedef struct bench_pair_t
{
    ec_point_t P;
    ec_point_t Q;
    ec_point_t PQ;
    fp2_t ixP;
    fp2_t ixQ;
    fp2_t ixPQ;
    ec_point_51t P51;
    ec_point_51t Q51;
    ec_point_51t PQ51;
    fp2_vec_t ixP51;
    fp2_vec_t ixQ51;
    fp2_vec_t ixPQ51;
} bench_pair_t;

typedef struct bench_input_t
{
    bench_pair_t pair[NPAIR_BATCH];
    ec_point_t A24;
    fp2_vec_t A51;
    fp2_vec_t A2451;
} bench_input_t;

enum
{
    DLOG35_P = 0,
    DLOG35_Q,
    DLOG35_P1,
    DLOG35_P2,
    DLOG35_PMQ,
    DLOG35_PMP1,
    DLOG35_P1MQ,
    DLOG35_PMP2,
    DLOG35_P2MQ,
    DLOG35_NPOINTS
};

static int
cmp_u64(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a;
    const uint64_t y = *(const uint64_t *)b;

    return (x > y) - (x < y);
}

static uint64_t
mix_u64(uint64_t acc, uint64_t x)
{
    acc ^= x + UINT64_C(0x9e3779b97f4a7c15) + (acc << 6) + (acc >> 2);
    return acc;
}

static uint64_t
checksum_fp2_51(const fp2_vec_t *a)
{
    uint64_t acc = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        acc = mix_u64(acc, a->re[i]);
        acc = mix_u64(acc, a->im[i]);
    }

    return acc;
}

static uint64_t
checksum_ec51(const ec_point_51t *P)
{
    return mix_u64(checksum_fp2_51(&P->X), checksum_fp2_51(&P->Z));
}

static uint64_t
checksum_fp2(const fp2_t *a)
{
    uint64_t acc = 0;

    for (int i = 0; i < NWORDS_FIELD; i++) {
        acc = mix_u64(acc, a->re[i]);
        acc = mix_u64(acc, a->im[i]);
    }

    return acc;
}

static uint64_t
checksum_ec(const ec_point_t *P)
{
    return mix_u64(checksum_fp2(&P->x), checksum_fp2(&P->z));
}

static void
fp2_64to51_local(fp2_vec_t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

static void
set_small_scalar(digit_t *scalar, digit_t value)
{
    memset(scalar, 0, NWORDS_ORDER * sizeof(digit_t));
    scalar[0] = value;
}

static void
make_dlog35_input(ec_basis_t *PQ35, ec_basis_t *basis, ec_curve_t *curve)
{
    digit_t p1[NWORDS_ORDER];
    digit_t q1[NWORDS_ORDER];
    digit_t p2[NWORDS_ORDER];
    digit_t q2[NWORDS_ORDER];
    digit_t pmq_p[NWORDS_ORDER];
    digit_t pmq_q[NWORDS_ORDER];

    *curve = CURVE_E0;
    *PQ35 = BASIS_CHALLENGE;

    set_small_scalar(p1, 2);
    set_small_scalar(q1, 1);
    set_small_scalar(p2, 1);
    set_small_scalar(q2, 1);
    set_small_scalar(pmq_p, 1);
    set_small_scalar(pmq_q, 0);

    ec_biscalar_mul(&basis->P, curve, p1, q1, PQ35);
    ec_biscalar_mul(&basis->Q, curve, p2, q2, PQ35);
    ec_biscalar_mul(&basis->PmQ, curve, pmq_p, pmq_q, PQ35);
}

static void
normalize_points_i(ec_point_t **points, fp2_t *ix, int len)
{
    fp2_t t[2 * DLOG35_NPOINTS];

    for (int i = 0; i < len; i++) {
        fp2_copy(&t[2 * i], &points[i]->x);
        fp2_copy(&t[2 * i + 1], &points[i]->z);
    }
    fp2_batched_inv(t, 2 * len);

    for (int i = 0; i < len; i++) {
        fp2_mul(&ix[i], &points[i]->z, &t[2 * i]);
        fp2_mul(&points[i]->x, &points[i]->x, &t[2 * i + 1]);
        fp2_set_one(&points[i]->z);
    }
}

static void
prepare_pair(bench_pair_t *pair,
             const ec_point_t *P,
             const ec_point_t *Q,
             const ec_point_t *PQ,
             const fp2_t *ixP,
             const fp2_t *ixQ,
             const fp2_t *ixPQ)
{
    pair->P = *P;
    pair->Q = *Q;
    pair->PQ = *PQ;
    fp2_copy(&pair->ixP, ixP);
    fp2_copy(&pair->ixQ, ixQ);
    fp2_copy(&pair->ixPQ, ixPQ);

    ec64to51(&pair->P51, &pair->P);
    ec64to51(&pair->Q51, &pair->Q);
    ec64to51(&pair->PQ51, &pair->PQ);
    fp2_64to51_local(&pair->ixP51, &pair->ixP);
    fp2_64to51_local(&pair->ixQ51, &pair->ixQ);
    fp2_64to51_local(&pair->ixPQ51, &pair->ixPQ);
}

static void
prepare_input(bench_input_t *in)
{
    ec_basis_t PQ35;
    ec_basis_t basis;
    ec_curve_t curve;
    fp2_t ix[DLOG35_NPOINTS];
    ec_point_t AC;
    ec_point_t PmP1;
    ec_point_t P1mQ;
    ec_point_t PmP2;
    ec_point_t P2mQ;
    jac_point_t xyP;
    jac_point_t xyQ;
    jac_point_t xyP1;
    jac_point_t xyP2;
    jac_point_t temp;

    make_dlog35_input(&PQ35, &basis, &curve);

    fp2_copy(&AC.x, &curve.A);
    fp2_copy(&AC.z, &curve.C);
    A24_from_AC(&in->A24, &AC);
    fp2_64to51_local(&in->A51, &curve.A);
    fp2_64to51_local(&in->A2451, &in->A24.x);

    lift_basis(&xyP, &xyQ, &PQ35, &curve);
    lift_basis(&xyP1, &xyP2, &basis, &curve);

    jac_neg(&temp, &xyP1);
    ADD(&temp, &temp, &xyP, &curve);
    jac_to_xz(&PmP1, &temp);
    jac_neg(&temp, &xyP2);
    ADD(&temp, &temp, &xyP, &curve);
    jac_to_xz(&PmP2, &temp);
    jac_neg(&temp, &xyQ);
    ADD(&temp, &temp, &xyP1, &curve);
    jac_to_xz(&P1mQ, &temp);
    jac_neg(&temp, &xyQ);
    ADD(&temp, &temp, &xyP2, &curve);
    jac_to_xz(&P2mQ, &temp);

    ec_point_t *points[DLOG35_NPOINTS] = {
        &PQ35.P, &PQ35.Q, &basis.P, &basis.Q, &PQ35.PmQ,
        &PmP1,   &P1mQ,   &PmP2,    &P2mQ,
    };
    normalize_points_i(points, ix, DLOG35_NPOINTS);

    prepare_pair(&in->pair[0], &PQ35.P, &PQ35.Q, &PQ35.PmQ, &ix[DLOG35_P], &ix[DLOG35_Q], &ix[DLOG35_PMQ]);
    prepare_pair(&in->pair[1], &PQ35.P, &basis.P, &PmP1, &ix[DLOG35_P], &ix[DLOG35_P1], &ix[DLOG35_PMP1]);
    prepare_pair(&in->pair[2], &basis.P, &PQ35.Q, &P1mQ, &ix[DLOG35_P1], &ix[DLOG35_Q], &ix[DLOG35_P1MQ]);
    prepare_pair(&in->pair[3], &PQ35.P, &basis.Q, &PmP2, &ix[DLOG35_P], &ix[DLOG35_P2], &ix[DLOG35_PMP2]);
    prepare_pair(&in->pair[4], &basis.Q, &PQ35.Q, &P2mQ, &ix[DLOG35_P2], &ix[DLOG35_Q], &ix[DLOG35_P2MQ]);
}

static uint64_t
bench_scalar_production_pairs(const bench_input_t *in, int outer_loops, int inner_loops, uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        ec_point_t QnP[NPAIR_BATCH];
        ec_point_t nP[NPAIR_BATCH];
        ec_point_t PnQ[NPAIR_BATCH];
        ec_point_t nQ[NPAIR_BATCH];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            for (int pair = 0; pair < NPAIR_BATCH; pair++) {
                const bench_pair_t *input = &in->pair[pair];

                biext_ladder(THREE_FIVE_pF,
                             THREE_FIVE_bitlen,
                             &QnP[pair],
                             &nP[pair],
                             &input->P,
                             &input->Q,
                             &input->PQ,
                             &input->ixP,
                             &input->ixQ,
                             &input->ixPQ,
                             &in->A24);
                biext_ladder(THREE_FIVE_pF,
                             THREE_FIVE_bitlen,
                             &PnQ[pair],
                             &nQ[pair],
                             &input->Q,
                             &input->P,
                             &input->PQ,
                             &input->ixQ,
                             &input->ixP,
                             &input->ixPQ,
                             &in->A24);
            }
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        total += runs[i];
        for (int pair = 0; pair < NPAIR_BATCH; pair++) {
            checksum ^= checksum_ec(&QnP[pair]) ^ checksum_ec(&nP[pair]);
            checksum ^= checksum_ec(&PnQ[pair]) ^ checksum_ec(&nQ[pair]);
        }
    }

    return mix_u64(total, checksum);
}

static uint64_t
bench_cladder2x_production_pairs(const bench_input_t *in,
                                 cubical_ladder2x_fn ladder,
                                 const fp2_vec_t *curve_param,
                                 int outer_loops,
                                 int inner_loops,
                                 uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        ec_point_51t QnP[NPAIR_BATCH];
        ec_point_51t nP[NPAIR_BATCH];
        ec_point_51t PnQ[NPAIR_BATCH];
        ec_point_51t nQ[NPAIR_BATCH];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            for (int pair = 0; pair < NPAIR_BATCH; pair++) {
                const bench_pair_t *input = &in->pair[pair];

                ladder(&QnP[pair],
                       &nP[pair],
                       &PnQ[pair],
                       &nQ[pair],
                       &input->P51,
                       &input->Q51,
                       &input->PQ51,
                       &input->ixP51,
                       &input->ixQ51,
                       &input->ixPQ51,
                       curve_param,
                       THREE_FIVE_pF,
                       THREE_FIVE_bitlen);
            }
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        total += runs[i];
        for (int pair = 0; pair < NPAIR_BATCH; pair++) {
            checksum ^= checksum_ec51(&QnP[pair]) ^ checksum_ec51(&nP[pair]);
            checksum ^= checksum_ec51(&PnQ[pair]) ^ checksum_ec51(&nQ[pair]);
        }
    }

    return mix_u64(total, checksum);
}

static uint64_t
bench_scalar_8x_jobs(const bench_input_t *in, int outer_loops, int inner_loops, uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        ec_point_t QnP[NLADDER_8X];
        ec_point_t nP[NLADDER_8X];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            for (int pair = 0; pair < NPAIR_8X; pair++) {
                const bench_pair_t *input = &in->pair[pair];
                const int lane = 2 * pair;

                biext_ladder(THREE_FIVE_pF,
                             THREE_FIVE_bitlen,
                             &QnP[lane],
                             &nP[lane],
                             &input->P,
                             &input->Q,
                             &input->PQ,
                             &input->ixP,
                             &input->ixQ,
                             &input->ixPQ,
                             &in->A24);
                biext_ladder(THREE_FIVE_pF,
                             THREE_FIVE_bitlen,
                             &QnP[lane + 1],
                             &nP[lane + 1],
                             &input->Q,
                             &input->P,
                             &input->PQ,
                             &input->ixQ,
                             &input->ixP,
                             &input->ixPQ,
                             &in->A24);
            }
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        total += runs[i];
        for (int lane = 0; lane < NLADDER_8X; lane++) {
            checksum ^= checksum_ec(&QnP[lane]) ^ checksum_ec(&nP[lane]);
        }
    }

    return mix_u64(total, checksum);
}

static uint64_t
bench_scalar_4x_jobs(const bench_input_t *in, int outer_loops, int inner_loops, uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        ec_point_t QnP[NLADDER_4X];
        ec_point_t nP[NLADDER_4X];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            for (int pair = 0; pair < NPAIR_4X; pair++) {
                const bench_pair_t *input = &in->pair[pair];
                const int lane = 2 * pair;

                biext_ladder(THREE_FIVE_pF,
                             THREE_FIVE_bitlen,
                             &QnP[lane],
                             &nP[lane],
                             &input->P,
                             &input->Q,
                             &input->PQ,
                             &input->ixP,
                             &input->ixQ,
                             &input->ixPQ,
                             &in->A24);
                biext_ladder(THREE_FIVE_pF,
                             THREE_FIVE_bitlen,
                             &QnP[lane + 1],
                             &nP[lane + 1],
                             &input->Q,
                             &input->P,
                             &input->PQ,
                             &input->ixQ,
                             &input->ixP,
                             &input->ixPQ,
                             &in->A24);
            }
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        total += runs[i];
        for (int lane = 0; lane < NLADDER_4X; lane++) {
            checksum ^= checksum_ec(&QnP[lane]) ^ checksum_ec(&nP[lane]);
        }
    }

    return mix_u64(total, checksum);
}

static void
pack_4x_jobs(const bench_input_t *in,
             ec_point_51t P[NLADDER_4X],
             ec_point_51t Q[NLADDER_4X],
             ec_point_51t PQ[NLADDER_4X],
             fp2_vec_t ixP[NLADDER_4X],
             fp2_vec_t ixQ[NLADDER_4X],
             fp2_vec_t ixPQ[NLADDER_4X],
             fp2_vec_t A24[NLADDER_4X])
{
    for (int pair = 0; pair < NPAIR_4X; pair++) {
        const bench_pair_t *input = &in->pair[pair];
        const int lane = 2 * pair;

        P[lane] = input->P51;
        Q[lane] = input->Q51;
        PQ[lane] = input->PQ51;
        ixP[lane] = input->ixP51;
        ixQ[lane] = input->ixQ51;
        ixPQ[lane] = input->ixPQ51;
        A24[lane] = in->A2451;

        P[lane + 1] = input->Q51;
        Q[lane + 1] = input->P51;
        PQ[lane + 1] = input->PQ51;
        ixP[lane + 1] = input->ixQ51;
        ixQ[lane + 1] = input->ixP51;
        ixPQ[lane + 1] = input->ixPQ51;
        A24[lane + 1] = in->A2451;
    }
}

static uint64_t
bench_cladder4x_production_jobs(const bench_input_t *in, int outer_loops, int inner_loops, uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        ec_point_51t P[NLADDER_4X];
        ec_point_51t Q[NLADDER_4X];
        ec_point_51t PQ[NLADDER_4X];
        ec_point_51t QnP[NLADDER_4X];
        ec_point_51t nP[NLADDER_4X];
        fp2_vec_t ixP[NLADDER_4X];
        fp2_vec_t ixQ[NLADDER_4X];
        fp2_vec_t ixPQ[NLADDER_4X];
        fp2_vec_t A24[NLADDER_4X];
        const uint64_t start = (uint64_t)cpucycles();

        pack_4x_jobs(in, P, Q, PQ, ixP, ixQ, ixPQ, A24);
        for (int j = 0; j < inner_loops; j++) {
            cladder_4x1x2x1w(QnP, nP, P, Q, PQ, ixP, ixQ, ixPQ, A24, THREE_FIVE_pF, THREE_FIVE_bitlen);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        total += runs[i];
        for (int lane = 0; lane < NLADDER_4X; lane++) {
            checksum ^= checksum_ec51(&QnP[lane]) ^ checksum_ec51(&nP[lane]);
        }
    }

    return mix_u64(total, checksum);
}

static void
pack_8x_jobs(const bench_input_t *in,
             ec_point_51t P[NLADDER_8X],
             ec_point_51t Q[NLADDER_8X],
             ec_point_51t PQ[NLADDER_8X],
             fp2_vec_t ixP[NLADDER_8X],
             fp2_vec_t ixQ[NLADDER_8X],
             fp2_vec_t ixPQ[NLADDER_8X],
             fp2_vec_t A24[NLADDER_8X])
{
    for (int pair = 0; pair < NPAIR_8X; pair++) {
        const bench_pair_t *input = &in->pair[pair];
        const int lane = 2 * pair;

        P[lane] = input->P51;
        Q[lane] = input->Q51;
        PQ[lane] = input->PQ51;
        ixP[lane] = input->ixP51;
        ixQ[lane] = input->ixQ51;
        ixPQ[lane] = input->ixPQ51;
        A24[lane] = in->A2451;

        P[lane + 1] = input->Q51;
        Q[lane + 1] = input->P51;
        PQ[lane + 1] = input->PQ51;
        ixP[lane + 1] = input->ixQ51;
        ixQ[lane + 1] = input->ixP51;
        ixPQ[lane + 1] = input->ixPQ51;
        A24[lane + 1] = in->A2451;
    }
}

static uint64_t
bench_cladder8x_production_jobs(const bench_input_t *in, int outer_loops, int inner_loops, uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        ec_point_51t P[NLADDER_8X];
        ec_point_51t Q[NLADDER_8X];
        ec_point_51t PQ[NLADDER_8X];
        ec_point_51t QnP[NLADDER_8X];
        ec_point_51t nP[NLADDER_8X];
        fp2_vec_t ixP[NLADDER_8X];
        fp2_vec_t ixQ[NLADDER_8X];
        fp2_vec_t ixPQ[NLADDER_8X];
        fp2_vec_t A24[NLADDER_8X];
        const uint64_t start = (uint64_t)cpucycles();

        pack_8x_jobs(in, P, Q, PQ, ixP, ixQ, ixPQ, A24);
        for (int j = 0; j < inner_loops; j++) {
            ladder_8x1x1x1w(QnP, nP, P, Q, PQ, ixP, ixQ, ixPQ, A24, THREE_FIVE_pF, THREE_FIVE_bitlen);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        total += runs[i];
        for (int lane = 0; lane < NLADDER_8X; lane++) {
            checksum ^= checksum_ec51(&QnP[lane]) ^ checksum_ec51(&nP[lane]);
        }
    }

    return mix_u64(total, checksum);
}

static double
median_per_batch(uint64_t runs[MAX_OUTER_LOOPS], int outer_loops, int inner_loops)
{
    bench_samples(__func__, runs, outer_loops, inner_loops);
    qsort(runs, (size_t)outer_loops, sizeof(runs[0]), cmp_u64);
    return (double)runs[outer_loops / 2] / inner_loops;
}

static double
average_per_batch(const uint64_t runs[MAX_OUTER_LOOPS], int outer_loops, int inner_loops)
{
    uint64_t total = 0;

    for (int i = 0; i < outer_loops; i++) {
        total += runs[i];
    }

    return (double)total / ((double)outer_loops * inner_loops);
}

static void
print_row(const char *name, double batch_median, double batch_average, double scalar_ladder_median, uint64_t checksum)
{
    const double pair_median = batch_median / NPAIR_BATCH;
    const double pair_average = batch_average / NPAIR_BATCH;
    const double ladder_median = batch_median / NLADDER_BATCH;
    const double ladder_average = batch_average / NLADDER_BATCH;
    const double pair_bit_median = pair_median / THREE_FIVE_bitlen;
    const double ladder_bit_median = ladder_median / THREE_FIVE_bitlen;

    printf("  %-18s batch_median=%12.2f per_2x=%12.2f per_2x_bit=%10.2f per_ladder=%12.2f per_ladder_bit=%10.2f avg_per_2x=%12.2f avg_per_ladder=%12.2f %s speedup=%6.3fx checksum=%016llx\n",
           name,
           batch_median,
           pair_median,
           pair_bit_median,
           ladder_median,
           ladder_bit_median,
           pair_average,
           ladder_average,
           BENCH_UNITS,
           scalar_ladder_median / ladder_median,
           (unsigned long long)checksum);
}

static void
print_4x_row(const char *name, double batch_median, double batch_average, double scalar_ladder_median, uint64_t checksum)
{
    const double ladder_median = batch_median / NLADDER_4X;
    const double ladder_average = batch_average / NLADDER_4X;
    const double ladder_bit_median = ladder_median / THREE_FIVE_bitlen;

    printf("  %-18s batch_median=%12.2f per_ladder=%12.2f per_ladder_bit=%10.2f avg_per_ladder=%12.2f %s speedup=%6.3fx checksum=%016llx\n",
           name,
           batch_median,
           ladder_median,
           ladder_bit_median,
           ladder_average,
           BENCH_UNITS,
           scalar_ladder_median / ladder_median,
           (unsigned long long)checksum);
}

static void
print_8x_row(const char *name, double batch_median, double batch_average, double scalar_ladder_median, uint64_t checksum)
{
    const double ladder_median = batch_median / NLADDER_8X;
    const double ladder_average = batch_average / NLADDER_8X;
    const double ladder_bit_median = ladder_median / THREE_FIVE_bitlen;

    printf("  %-18s batch_median=%12.2f per_ladder=%12.2f per_ladder_bit=%10.2f avg_per_ladder=%12.2f %s speedup=%6.3fx checksum=%016llx\n",
           name,
           batch_median,
           ladder_median,
           ladder_bit_median,
           ladder_average,
           BENCH_UNITS,
           scalar_ladder_median / ladder_median,
           (unsigned long long)checksum);
}

int
main(int argc, char **argv)
{
    int outer_loops = DEFAULT_OUTER_LOOPS;
    int inner_loops = DEFAULT_INNER_LOOPS;
    bench_input_t input;
    uint64_t scalar_runs[MAX_OUTER_LOOPS];
    uint64_t ladder2x_runs[MAX_OUTER_LOOPS];
#if POKE_TEST_LEVEL == 1
    uint64_t mixed_runs[MAX_OUTER_LOOPS];
#endif
    uint64_t direct_runs[MAX_OUTER_LOOPS];
    uint64_t scalar4_runs[MAX_OUTER_LOOPS];
    uint64_t ladder4_runs[MAX_OUTER_LOOPS];
    uint64_t scalar8_runs[MAX_OUTER_LOOPS];
    uint64_t ladder8_runs[MAX_OUTER_LOOPS];

    if (argc > 1) {
        outer_loops = atoi(argv[1]);
    }
    if (argc > 2) {
        inner_loops = atoi(argv[2]);
    }
    if (outer_loops <= 0 || outer_loops > MAX_OUTER_LOOPS || inner_loops <= 0) {
        fprintf(stderr, "usage: %s [outer<=%d] [inner]\n", argv[0], MAX_OUTER_LOOPS);
        return 2;
    }

    prepare_input(&input);

    const uint64_t scalar_checksum = bench_scalar_production_pairs(&input, outer_loops, inner_loops, scalar_runs);
    const uint64_t ladder2x_checksum = bench_cladder2x_production_pairs(&input, cubical_ladder2x4x1x1w, &input.A51, outer_loops, inner_loops, ladder2x_runs);
#if POKE_TEST_LEVEL == 1
    const uint64_t mixed_checksum = bench_cladder2x_production_pairs(&input, cubical_ladder2x_mixed_2x4x1x1w, &input.A51, outer_loops, inner_loops, mixed_runs);
#endif
    const uint64_t direct_checksum = bench_cladder2x_production_pairs(&input, ladder2x_direct_2x1x4x1w, &input.A2451, outer_loops, inner_loops, direct_runs);
    const uint64_t scalar4_checksum = bench_scalar_4x_jobs(&input, outer_loops, inner_loops, scalar4_runs);
    const uint64_t ladder4_checksum = bench_cladder4x_production_jobs(&input, outer_loops, inner_loops, ladder4_runs);
    const uint64_t scalar8_checksum = bench_scalar_8x_jobs(&input, outer_loops, inner_loops, scalar8_runs);
    const uint64_t ladder8_checksum = bench_cladder8x_production_jobs(&input, outer_loops, inner_loops, ladder8_runs);

    const double scalar_batch_median = median_per_batch(scalar_runs, outer_loops, inner_loops);
    const double scalar_ladder_median = scalar_batch_median / NLADDER_BATCH;
    const double ladder2x_batch_median = median_per_batch(ladder2x_runs, outer_loops, inner_loops);
#if POKE_TEST_LEVEL == 1
    const double mixed_batch_median = median_per_batch(mixed_runs, outer_loops, inner_loops);
#endif
    const double direct_batch_median = median_per_batch(direct_runs, outer_loops, inner_loops);
    const double scalar4_batch_median = median_per_batch(scalar4_runs, outer_loops, inner_loops);
    const double scalar4_ladder_median = scalar4_batch_median / NLADDER_4X;
    const double ladder4_batch_median = median_per_batch(ladder4_runs, outer_loops, inner_loops);
    const double scalar8_batch_median = median_per_batch(scalar8_runs, outer_loops, inner_loops);
    const double scalar8_ladder_median = scalar8_batch_median / NLADDER_8X;
    const double ladder8_batch_median = median_per_batch(ladder8_runs, outer_loops, inner_loops);

    printf("cubical ladder bench: prod_weil_dlog35 fixture, one measured batch = %d Weil pairs = %d logical THREE_FIVE_pF ladders, bitlen=%d\n",
           NPAIR_BATCH,
           NLADDER_BATCH,
           THREE_FIVE_bitlen);
    printf("outer=%d inner=%d units=%s\n", outer_loops, inner_loops, BENCH_UNITS);
    printf("per_2x_bit is one production Weil pair per scalar bit; per_ladder_bit is one logical ladder per scalar bit\n");
    printf("cladder2x_direct uses the direct biextension_vec.c loop over fp2_*_2x4x1w and A24.x; cladder2x uses the curve.c packed-state path and curve.A\n");
    printf("cladder4x uses the first %d Weil pairs as %d directed ladder jobs and is normalized per logical ladder\n", NPAIR_4X, NLADDER_4X);
    printf("cladder8x uses the first %d Weil pairs as %d directed ladder jobs and is normalized per logical ladder\n", NPAIR_8X, NLADDER_8X);
    print_row("ref_biext_2x",
              scalar_batch_median,
              average_per_batch(scalar_runs, outer_loops, inner_loops),
              scalar_ladder_median,
              scalar_checksum);
    print_row("cladder2x",
              ladder2x_batch_median,
              average_per_batch(ladder2x_runs, outer_loops, inner_loops),
              scalar_ladder_median,
              ladder2x_checksum);
#if POKE_TEST_LEVEL == 1
    print_row("cladder2x_mixed",
              mixed_batch_median,
              average_per_batch(mixed_runs, outer_loops, inner_loops),
              scalar_ladder_median,
              mixed_checksum);
#endif
    print_row("cladder2x_direct",
              direct_batch_median,
              average_per_batch(direct_runs, outer_loops, inner_loops),
              scalar_ladder_median,
              direct_checksum);
    print_4x_row("ref_biext_4x",
                 scalar4_batch_median,
                 average_per_batch(scalar4_runs, outer_loops, inner_loops),
                 scalar4_ladder_median,
                 scalar4_checksum);
    print_4x_row("cladder4x",
                 ladder4_batch_median,
                 average_per_batch(ladder4_runs, outer_loops, inner_loops),
                 scalar4_ladder_median,
                 ladder4_checksum);
    print_8x_row("ref_biext_8x",
                 scalar8_batch_median,
                 average_per_batch(scalar8_runs, outer_loops, inner_loops),
                 scalar8_ladder_median,
                 scalar8_checksum);
    print_8x_row("cladder8x",
                 ladder8_batch_median,
                 average_per_batch(ladder8_runs, outer_loops, inner_loops),
                 scalar8_ladder_median,
                 ladder8_checksum);

    return 0;
}

#undef average_per_batch
#undef bench_cladder2x_production_pairs
#undef bench_cladder4x_production_jobs
#undef bench_cladder8x_production_jobs
#undef bench_input_t
#undef bench_pair_t
#undef bench_scalar_4x_jobs
#undef bench_scalar_8x_jobs
#undef bench_scalar_production_pairs
#undef checksum_ec
#undef checksum_ec51
#undef checksum_fp2
#undef checksum_fp2_51
#undef cmp_u64
#undef cubical_ladder2x_fn
#undef fp2_64to51_local
#undef main
#undef make_dlog35_input
#undef median_per_batch
#undef mix_u64
#undef normalize_points_i
#undef pack_4x_jobs
#undef pack_8x_jobs
#undef prepare_input
#undef prepare_pair
#undef print_4x_row
#undef print_8x_row
#undef print_row
#undef set_small_scalar
#undef DEFAULT_INNER_LOOPS
#undef DEFAULT_OUTER_LOOPS
#undef MAX_OUTER_LOOPS
#undef NLADDER_4X
#undef NLADDER_8X
#undef NLADDER_BATCH
#undef NPAIR_4X
#undef NPAIR_8X
#undef NPAIR_BATCH

/* ---- vec3isog_bench ---- */
#define average_per_call vec3isog_bench_average_per_call
#define bench_scalar vec3isog_bench_bench_scalar
#define bench_vector vec3isog_bench_bench_vector
#define check_vec3isog_correctness vec3isog_bench_check_vec3isog_correctness
#define checksum_ec vec3isog_bench_checksum_ec
#define checksum_ec51 vec3isog_bench_checksum_ec51
#define checksum_fp2 vec3isog_bench_checksum_fp2
#define checksum_fp2_51 vec3isog_bench_checksum_fp2_51
#define cmp_point vec3isog_bench_cmp_point
#define cmp_u64 vec3isog_bench_cmp_u64
#define copy_points vec3isog_bench_copy_points
#define copy_vec_points vec3isog_bench_copy_vec_points
#define generate_deterministic_scalar vec3isog_bench_generate_deterministic_scalar
#define main vec3isog_bench_main
#define median_per_call vec3isog_bench_median_per_call
#define mix_u64 vec3isog_bench_mix_u64
#define prepare_input vec3isog_bench_prepare_input
#define print_row vec3isog_bench_print_row
#define vec3isog_bench_input_t vec3isog_bench_vec3isog_bench_input_t
#define vec3isog_fn vec3isog_bench_vec3isog_fn
#define vec_3isog_strategy_bench vec3isog_bench_vec_3isog_strategy_bench
#define xorshift64 vec3isog_bench_xorshift64


#define DEFAULT_OUTER_LOOPS 20
#define DEFAULT_INNER_LOOPS 1
#define MAX_OUTER_LOOPS 1001
#define EVAL_POINTS 6

typedef void (*vec3isog_fn)(ec_point_51t *R,
                            ec_point_51t *A24,
                            ec_point_51t *pts,
#if POKE_TEST_LEVEL == 1
                            uint8_t e);
#else
                            unsigned e);
#endif

typedef struct vec3isog_bench_input_t
{
    ec_isog_odd_t isog;
    ec_point_t scalar_pts[EVAL_POINTS];
    ec_point_51t kernel51;
    ec_point_51t a2451;
    ec_point_51t vec_pts[EVAL_POINTS];
} vec3isog_bench_input_t;

static void
vec_3isog_strategy_bench(ec_point_51t *R,
                         ec_point_51t *A24,
                         ec_point_51t *pts,
#if POKE_TEST_LEVEL == 1
                         uint8_t e)
#else
                         unsigned e)
#endif
{
    vec_3isog_strategy(R, A24, pts, EVAL_POINTS, e);
}

static int
cmp_u64(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a;
    const uint64_t y = *(const uint64_t *)b;

    return (x > y) - (x < y);
}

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

static uint64_t
mix_u64(uint64_t acc, uint64_t x)
{
    acc ^= x + UINT64_C(0x9e3779b97f4a7c15) + (acc << 6) + (acc >> 2);
    return acc;
}

static uint64_t
checksum_fp2(const fp2_t *a)
{
    uint64_t acc = 0;

    for (int i = 0; i < NWORDS_FIELD; i++) {
        acc = mix_u64(acc, a->re[i]);
        acc = mix_u64(acc, a->im[i]);
    }

    return acc;
}

static uint64_t
checksum_ec(const ec_point_t *P)
{
    return mix_u64(checksum_fp2(&P->x), checksum_fp2(&P->z));
}

static uint64_t
checksum_fp2_51(const fp2_vec_t *a)
{
    uint64_t acc = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        acc = mix_u64(acc, a->re[i]);
        acc = mix_u64(acc, a->im[i]);
    }

    return acc;
}

static uint64_t
checksum_ec51(const ec_point_51t *P)
{
    return mix_u64(checksum_fp2_51(&P->X), checksum_fp2_51(&P->Z));
}

static int
cmp_point(const ec_point_t *a, const ec_point_t *b)
{
    const int a_zero = fp2_is_zero(&a->x) && fp2_is_zero(&a->z);
    const int b_zero = fp2_is_zero(&b->x) && fp2_is_zero(&b->z);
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
generate_deterministic_scalar(digit_t *scalar, int nwords, uint64_t seed)
{
    uint64_t state = seed;

    for (int i = 0; i < nwords; i++) {
        scalar[i] = (digit_t)xorshift64(&state);
    }
}

static void
copy_points(ec_point_t *dst, const ec_point_t *src, int len)
{
    for (int i = 0; i < len; i++) {
        copy_point(&dst[i], &src[i]);
    }
}

static void
copy_vec_points(ec_point_51t *dst, const ec_point_51t *src, int len)
{
    for (int i = 0; i < len; i++) {
        dst[i] = src[i];
    }
}

static void
prepare_input(vec3isog_bench_input_t *in)
{
    digit_t beta_scalar[NWORDS_ORDER] = { 0 };
    digit_t one_scalar[NWORDS_ORDER] = { 0 };
    ec_point_t a24;

    memset(in, 0, sizeof(*in));
    one_scalar[0] = 1;
    generate_deterministic_scalar(beta_scalar,
                                  NWORDS_ORDER,
                                  UINT64_C(0x3451a22f5f0d19c3));

    in->isog.curve = CURVE_E0;
    in->isog.degree[0] = POWER_OF_3;
    ec_set_zero(&in->isog.ker_minus);
    xDBLMUL(&in->isog.ker_plus,
            &BASIS_THREE.P,
            one_scalar,
            &BASIS_THREE.Q,
            beta_scalar,
            &BASIS_THREE.PmQ,
            &in->isog.curve);

    copy_point(&in->scalar_pts[0], &BASIS_EVEN.P);
    copy_point(&in->scalar_pts[1], &BASIS_EVEN.Q);
    copy_point(&in->scalar_pts[2], &BASIS_EVEN.PmQ);
    copy_point(&in->scalar_pts[3], &BASIS_C.P);
    copy_point(&in->scalar_pts[4], &BASIS_C.Q);
    copy_point(&in->scalar_pts[5], &BASIS_C.PmQ);

    AC_to_A24(&a24, &in->isog.curve);
    ec64to51(&in->kernel51, &in->isog.ker_plus);
    ec64to51(&in->a2451, &a24);
    for (int i = 0; i < EVAL_POINTS; i++) {
        ec64to51(&in->vec_pts[i], &in->scalar_pts[i]);
    }
}

static int
check_vec3isog_correctness(const vec3isog_bench_input_t *in,
                           vec3isog_fn fn,
                           const char *name)
{
    ec_isog_odd_t isog = in->isog;
    ec_curve_t scalar_image;
    ec_point_t scalar_pts[EVAL_POINTS];
    ec_point_t scalar_a24;
    ec_point_51t vec_kernel = in->kernel51;
    ec_point_51t vec_a24 = in->a2451;
    ec_point_51t vec_pts[EVAL_POINTS];

    copy_points(scalar_pts, in->scalar_pts, EVAL_POINTS);
    copy_vec_points(vec_pts, in->vec_pts, EVAL_POINTS);

    ec_eval_three(&scalar_image, &isog, scalar_pts, EVAL_POINTS);
    fn(&vec_kernel, &vec_a24, vec_pts, POWER_OF_3);
    AC_to_A24(&scalar_a24, &scalar_image);

    for (int i = 0; i < EVAL_POINTS; i++) {
        ec_point_t got;

        ec51to64(&got, &vec_pts[i]);
        if (!cmp_point(&scalar_pts[i], &got)) {
            fprintf(stderr, "%s correctness mismatch at eval point %d\n", name, i);
            return 0;
        }
    }

    ec_point_t got_a24;
    ec51to64(&got_a24, &vec_a24);
    if (!cmp_point(&scalar_a24, &got_a24)) {
        fprintf(stderr, "%s correctness mismatch at output A24\n", name);
        return 0;
    }

    return 1;
}

static uint64_t
bench_scalar(const vec3isog_bench_input_t *in,
             int outer_loops,
             int inner_loops,
             uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        ec_curve_t image;
        ec_point_t pts[EVAL_POINTS];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            ec_isog_odd_t isog = in->isog;

            copy_points(pts, in->scalar_pts, EVAL_POINTS);
            ec_eval_three(&image, &isog, pts, EVAL_POINTS);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        total += runs[i];
        for (int k = 0; k < EVAL_POINTS; k++) {
            checksum ^= checksum_ec(&pts[k]);
        }
        checksum ^= checksum_fp2(&image.A);
        checksum ^= checksum_fp2(&image.C);
    }

    return mix_u64(total, checksum);
}

static uint64_t
bench_vector(const vec3isog_bench_input_t *in,
             vec3isog_fn fn,
             int outer_loops,
             int inner_loops,
             uint64_t runs[MAX_OUTER_LOOPS])
{
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        ec_point_51t kernel;
        ec_point_51t a24;
        ec_point_51t pts[EVAL_POINTS];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            kernel = in->kernel51;
            a24 = in->a2451;
            copy_vec_points(pts, in->vec_pts, EVAL_POINTS);
            fn(&kernel, &a24, pts, POWER_OF_3);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        total += runs[i];
        for (int k = 0; k < EVAL_POINTS; k++) {
            checksum ^= checksum_ec51(&pts[k]);
        }
        checksum ^= checksum_ec51(&kernel);
        checksum ^= checksum_ec51(&a24);
    }

    return mix_u64(total, checksum);
}

static double
median_per_call(uint64_t runs[MAX_OUTER_LOOPS], int outer_loops, int inner_loops)
{
    bench_samples(__func__, runs, outer_loops, inner_loops);
    qsort(runs, (size_t)outer_loops, sizeof(runs[0]), cmp_u64);
    return (double)runs[outer_loops / 2] / (double)inner_loops;
}

static double
average_per_call(const uint64_t runs[MAX_OUTER_LOOPS], int outer_loops, int inner_loops)
{
    uint64_t total = 0;

    for (int i = 0; i < outer_loops; i++) {
        total += runs[i];
    }

    return (double)total / ((double)outer_loops * (double)inner_loops);
}

static void
print_row(const char *name,
          double median,
          double average,
          double scalar_median,
          uint64_t checksum)
{
    printf("  %-20s median=%12.2f avg=%12.2f per_point=%12.2f %s speedup=%6.3fx checksum=%016llx\n",
           name,
           median,
           average,
           median / EVAL_POINTS,
           BENCH_UNITS,
           scalar_median / median,
           (unsigned long long)checksum);
}

int
main(int argc, char **argv)
{
    int outer_loops = DEFAULT_OUTER_LOOPS;
    int inner_loops = DEFAULT_INNER_LOOPS;
    vec3isog_bench_input_t input;
    uint64_t scalar_runs[MAX_OUTER_LOOPS];
    uint64_t vec_runs[MAX_OUTER_LOOPS];
    uint64_t strategy_runs[MAX_OUTER_LOOPS];

    if (argc > 1) {
        outer_loops = atoi(argv[1]);
    }
    if (argc > 2) {
        inner_loops = atoi(argv[2]);
    }
    if (outer_loops <= 0 || outer_loops > MAX_OUTER_LOOPS || inner_loops <= 0) {
        fprintf(stderr, "usage: %s [outer<=%d] [inner]\n", argv[0], MAX_OUTER_LOOPS);
        return 2;
    }

    prepare_input(&input);
    if (!check_vec3isog_correctness(&input, vec_3isog, "vec_3isog") ||
        !check_vec3isog_correctness(&input, vec_3isog_strategy_bench, "vec_3isog_strategy")) {
        return 1;
    }

    const uint64_t scalar_checksum = bench_scalar(&input, outer_loops, inner_loops, scalar_runs);
    const uint64_t vec_checksum = bench_vector(&input, vec_3isog, outer_loops, inner_loops, vec_runs);
    const uint64_t strategy_checksum = bench_vector(&input, vec_3isog_strategy_bench, outer_loops, inner_loops, strategy_runs);

    const double scalar_median = median_per_call(scalar_runs, outer_loops, inner_loops);
    const double vec_median = median_per_call(vec_runs, outer_loops, inner_loops);
    const double strategy_median = median_per_call(strategy_runs, outer_loops, inner_loops);

    printf("vec3isog bench: fixture=E0 3^e chain, eval_points=%d, e=%d\n",
           EVAL_POINTS,
           POWER_OF_3);
    printf("outer=%d inner=%d units=%s\n", outer_loops, inner_loops, BENCH_UNITS);
    printf("timings include per-iteration input copies so each call starts from the same fixture\n");
    print_row("ec_eval_three",
              scalar_median,
              average_per_call(scalar_runs, outer_loops, inner_loops),
              scalar_median,
              scalar_checksum);
    print_row("vec_3isog",
              vec_median,
              average_per_call(vec_runs, outer_loops, inner_loops),
              scalar_median,
              vec_checksum);
    print_row("vec_3isog_strategy",
              strategy_median,
              average_per_call(strategy_runs, outer_loops, inner_loops),
              scalar_median,
              strategy_checksum);

    return 0;
}

#undef average_per_call
#undef bench_scalar
#undef bench_vector
#undef check_vec3isog_correctness
#undef checksum_ec
#undef checksum_ec51
#undef checksum_fp2
#undef checksum_fp2_51
#undef cmp_point
#undef cmp_u64
#undef copy_points
#undef copy_vec_points
#undef generate_deterministic_scalar
#undef main
#undef median_per_call
#undef mix_u64
#undef prepare_input
#undef print_row
#undef vec3isog_bench_input_t
#undef vec3isog_fn
#undef vec_3isog_strategy_bench
#undef xorshift64
#undef DEFAULT_INNER_LOOPS
#undef DEFAULT_OUTER_LOOPS
#undef EVAL_POINTS
#undef MAX_OUTER_LOOPS

/* ---- xmulv3_bench ---- */
#define average_per_call xmulv3_bench_average_per_call
#define bench_scalar xmulv3_bench_bench_scalar
#define bench_vector xmulv3_bench_bench_vector
#define check_correctness xmulv3_bench_check_correctness
#define checksum_ec xmulv3_bench_checksum_ec
#define checksum_ec_array xmulv3_bench_checksum_ec_array
#if POKE_TEST_LEVEL == 3 || POKE_TEST_LEVEL == 5
#define checksum_ec_projective xmulv3_bench_checksum_ec_projective
#endif
#define checksum_fp2 xmulv3_bench_checksum_fp2
#define cmp_point xmulv3_bench_cmp_point
#define cmp_u64 xmulv3_bench_cmp_u64
#define copy_ec_point_local xmulv3_bench_copy_ec_point_local
#define fp2_64to51_local xmulv3_bench_fp2_64to51_local
#define generate_deterministic_scalar_with_bits xmulv3_bench_generate_deterministic_scalar_with_bits
#define main xmulv3_bench_main
#define median_per_call xmulv3_bench_median_per_call
#define mix_u64 xmulv3_bench_mix_u64
#define prepare_input xmulv3_bench_prepare_input
#define run_scalar_4x xmulv3_bench_run_scalar_4x
#define run_vector_4x xmulv3_bench_run_vector_4x
#define xmulv3_4x_input_t xmulv3_bench_xmulv3_4x_input_t
#define xorshift64 xmulv3_bench_xorshift64


#define DEFAULT_OUTER_LOOPS 20
#define DEFAULT_INNER_LOOPS 10
#define MAX_OUTER_LOOPS 1001
#if POKE_TEST_LEVEL == 3 || POKE_TEST_LEVEL == 5
#define XMULV3_BENCH_BITS POWER_OF_2
#define XMULV3_BENCH_WORDS ((XMULV3_BENCH_BITS + 63) / 64)
#endif

typedef struct xmulv3_4x_input_t
{
    ec_curve_t curve;
    ec_point_t scalar_in[4];
    ec_point_51t vec_in[4];
    fp2_vec_t A24_51;
    fp2_vec_t C24_51;
#if POKE_TEST_LEVEL == 1
    digit_t w1[7];
    digit_t w2[7];
#else
    digit_t w1[NWORDS_ORDER];
    digit_t w2[NWORDS_ORDER];
#endif
} xmulv3_4x_input_t;

static int
cmp_u64(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a;
    const uint64_t y = *(const uint64_t *)b;

    return (x > y) - (x < y);
}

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

static uint64_t
mix_u64(uint64_t acc, uint64_t x)
{
    acc ^= x + UINT64_C(0x9e3779b97f4a7c15) + (acc << 6) + (acc >> 2);
    return acc;
}

static void
generate_deterministic_scalar_with_bits(digit_t *scalar, unsigned bits, uint64_t seed)
{
    uint64_t state = seed;

#if POKE_TEST_LEVEL == 1
    memset(scalar, 0, 7 * sizeof(digit_t));
#else
    memset(scalar, 0, NWORDS_ORDER * sizeof(digit_t));
#endif
    for (unsigned i = 0; i < (bits >> 6); i++) {
        scalar[i] = (digit_t)xorshift64(&state);
    }
    if (bits & 63u) {
        const unsigned rem = bits & 63u;
        scalar[bits >> 6] = (digit_t)xorshift64(&state);
        scalar[bits >> 6] &= (((digit_t)1u << rem) - 1u);
    }
}

static uint64_t
checksum_fp2(const fp2_t *a)
{
    uint64_t acc = 0;

    for (int i = 0; i < NWORDS_FIELD; i++) {
        acc = mix_u64(acc, a->re[i]);
        acc = mix_u64(acc, a->im[i]);
    }

    return acc;
}

static uint64_t
checksum_ec(const ec_point_t *P)
{
    return mix_u64(checksum_fp2(&P->x), checksum_fp2(&P->z));
}

static uint64_t
#if POKE_TEST_LEVEL == 3 || POKE_TEST_LEVEL == 5
checksum_ec_projective(const ec_point_t *P)
{
    ec_point_t normalized;

    fp2_copy(&normalized.x, &P->x);
    fp2_copy(&normalized.z, &P->z);
    if (!fp2_is_zero(&normalized.z)) {
        ec_normalize_point(&normalized);
    }
    return checksum_ec(&normalized);
}

static uint64_t
#endif
checksum_ec_array(const ec_point_t *P, int len)
{
    uint64_t acc = 0;

    for (int i = 0; i < len; i++) {
#if POKE_TEST_LEVEL == 1
        acc = mix_u64(acc, checksum_ec(&P[i]));
#else
        acc = mix_u64(acc, checksum_ec_projective(&P[i]));
#endif
    }

    return acc;
}

static int
cmp_point(const ec_point_t *a, const ec_point_t *b)
{
    const int a_zero = fp2_is_zero(&a->x) && fp2_is_zero(&a->z);
    const int b_zero = fp2_is_zero(&b->x) && fp2_is_zero(&b->z);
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
copy_ec_point_local(ec_point_t *dst, const ec_point_t *src)
{
    fp2_copy(&dst->x, &src->x);
    fp2_copy(&dst->z, &src->z);
}

static void
fp2_64to51_local(fp2_vec_t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

static void
prepare_input(xmulv3_4x_input_t *in)
{
    ec_point_t A24;

    memset(in, 0, sizeof(*in));
    in->curve = CURVE_E0;
    copy_ec_point_local(&in->scalar_in[0], &BASIS_EVEN.P);
    copy_ec_point_local(&in->scalar_in[1], &BASIS_EVEN.Q);
    copy_ec_point_local(&in->scalar_in[2], &BASIS_EVEN.P);
    copy_ec_point_local(&in->scalar_in[3], &BASIS_EVEN.Q);

    for (int i = 0; i < 4; i++) {
        ec64to51(&in->vec_in[i], &in->scalar_in[i]);
    }

    AC_to_A24(&A24, &in->curve);
    fp2_64to51_local(&in->A24_51, &A24.x);
    fp2_64to51_local(&in->C24_51, &A24.z);

#if POKE_TEST_LEVEL == 1
    generate_deterministic_scalar_with_bits(in->w1, POWER_OF_2, UINT64_C(0x7e11c0d97a42f531));
    generate_deterministic_scalar_with_bits(in->w2, POWER_OF_2, UINT64_C(0x5a88f91de063b72d));
#else
    generate_deterministic_scalar_with_bits(in->w1, XMULV3_BENCH_BITS, UINT64_C(0x7e11c0d97a42f531));
    generate_deterministic_scalar_with_bits(in->w2, XMULV3_BENCH_BITS, UINT64_C(0x5a88f91de063b72d));
#endif
}

static void
run_scalar_4x(const xmulv3_4x_input_t *in, ec_point_t out[4], ec_point_t outp[4])
{
#if POKE_TEST_LEVEL == 1
    xMULv3(&out[0], &outp[0], &in->scalar_in[0], in->w1, 7, &in->curve);
    xMULv3(&out[1], &outp[1], &in->scalar_in[1], in->w2, 7, &in->curve);
    xMULv3(&out[2], &outp[2], &in->scalar_in[2], in->w1, 7, &in->curve);
    xMULv3(&out[3], &outp[3], &in->scalar_in[3], in->w2, 7, &in->curve);
#else
    xMULv3(&out[0], &outp[0], &in->scalar_in[0], in->w1, XMULV3_BENCH_WORDS, &in->curve);
    xMULv3(&out[1], &outp[1], &in->scalar_in[1], in->w2, XMULV3_BENCH_WORDS, &in->curve);
    xMULv3(&out[2], &outp[2], &in->scalar_in[2], in->w1, XMULV3_BENCH_WORDS, &in->curve);
    xMULv3(&out[3], &outp[3], &in->scalar_in[3], in->w2, XMULV3_BENCH_WORDS, &in->curve);
#endif
}

static void
run_vector_4x(const xmulv3_4x_input_t *in, ec_point_t out[4], ec_point_t outp[4])
{
    ec_point_51t vec_out[4];
    ec_point_51t vec_outp[4];

    xMULv3_4x1x2x1w(&vec_out[0], &vec_out[1], &vec_out[2], &vec_out[3],
                    &vec_outp[0], &vec_outp[1], &vec_outp[2], &vec_outp[3],
                    &in->vec_in[0], &in->vec_in[1], &in->vec_in[2], &in->vec_in[3],
#if POKE_TEST_LEVEL == 1
                    in->w1, in->w2, 64 * 7,
#else
                    in->w1, in->w2, XMULV3_BENCH_BITS,
#endif
                    &in->A24_51, &in->A24_51, &in->C24_51, &in->C24_51);

    for (int i = 0; i < 4; i++) {
        ec51to64(&out[i], &vec_out[i]);
        ec51to64(&outp[i], &vec_outp[i]);
    }
}

static int
check_correctness(const xmulv3_4x_input_t *in)
{
    ec_point_t scalar_out[4], scalar_outp[4];
    ec_point_t vec_out[4], vec_outp[4];

    run_scalar_4x(in, scalar_out, scalar_outp);
    run_vector_4x(in, vec_out, vec_outp);

    for (int i = 0; i < 4; i++) {
        if (!cmp_point(&scalar_out[i], &vec_out[i]) ||
            !cmp_point(&scalar_outp[i], &vec_outp[i])) {
            printf("correctness: FAIL lane=%d\n", i);
            return 0;
        }
    }

    printf("correctness: PASS\n");
    return 1;
}

static uint64_t
bench_scalar(const xmulv3_4x_input_t *in,
             int outer_loops,
             int inner_loops,
             uint64_t *runs)
{
    uint64_t checksum = 0;

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        ec_point_t out[4], outp[4];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            run_scalar_4x(in, out, outp);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        checksum = mix_u64(checksum, checksum_ec_array(out, 4));
        checksum = mix_u64(checksum, checksum_ec_array(outp, 4));
    }

    return checksum;
}

static uint64_t
bench_vector(const xmulv3_4x_input_t *in,
             int outer_loops,
             int inner_loops,
             uint64_t *runs)
{
    uint64_t checksum = 0;

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        ec_point_t out[4], outp[4];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            run_vector_4x(in, out, outp);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        checksum = mix_u64(checksum, checksum_ec_array(out, 4));
        checksum = mix_u64(checksum, checksum_ec_array(outp, 4));
    }

    return checksum;
}

static double
median_per_call(uint64_t *runs, int outer_loops, int inner_loops)
{
    bench_samples(__func__, runs, outer_loops, inner_loops);
    qsort(runs, (size_t)outer_loops, sizeof(uint64_t), cmp_u64);
    return (double)runs[outer_loops / 2] / (double)inner_loops;
}

static double
average_per_call(const uint64_t *runs, int outer_loops, int inner_loops)
{
    uint64_t total = 0;

    for (int i = 0; i < outer_loops; i++) {
        total += runs[i];
    }

    return (double)total / ((double)outer_loops * (double)inner_loops);
}

int
main(int argc, char **argv)
{
    int outer_loops = DEFAULT_OUTER_LOOPS;
    int inner_loops = DEFAULT_INNER_LOOPS;
    xmulv3_4x_input_t input;
    uint64_t scalar_runs[MAX_OUTER_LOOPS];
    uint64_t vector_runs[MAX_OUTER_LOOPS];

    if (argc > 1) {
        outer_loops = atoi(argv[1]);
    }
    if (argc > 2) {
        inner_loops = atoi(argv[2]);
    }
    if (outer_loops <= 0 || outer_loops > MAX_OUTER_LOOPS || inner_loops <= 0) {
        fprintf(stderr, "usage: %s [outer<=%d] [inner]\n", argv[0], MAX_OUTER_LOOPS);
        return 2;
    }

    prepare_input(&input);
    if (!check_correctness(&input)) {
        return 1;
    }

    const uint64_t scalar_checksum = bench_scalar(&input, outer_loops, inner_loops, scalar_runs);
    const uint64_t vector_checksum = bench_vector(&input, outer_loops, inner_loops, vector_runs);

    const double scalar_median = median_per_call(scalar_runs, outer_loops, inner_loops);
    const double scalar_average = average_per_call(scalar_runs, outer_loops, inner_loops);
    const double vector_median = median_per_call(vector_runs, outer_loops, inner_loops);
    const double vector_average = average_per_call(vector_runs, outer_loops, inner_loops);

#if POKE_TEST_LEVEL == 1
    printf("xMULv3 4x bench: fixture=E0 BASIS_EVEN.P/Q/P/Q, bits=%d\n", 64 * 7);
#else
    printf("xMULv3 4x bench: fixture=E0 BASIS_EVEN.P/Q/P/Q, bits=%d\n", XMULV3_BENCH_BITS);
#endif
    printf("outer=%d inner=%d units=%s\n", outer_loops, inner_loops, BENCH_UNITS);
    printf("timings compare 4 scalar xMULv3 calls against 1 vector xMULv3_4x1x2x1w call\n");
    printf("  %-24s median=%12.2f avg=%12.2f per_lane=%12.2f checksum=%016llx\n",
           "scalar_xMULv3_4calls",
           scalar_median,
           scalar_average,
           scalar_median / 4.0,
           (unsigned long long)scalar_checksum);
    printf("  %-24s median=%12.2f avg=%12.2f per_lane=%12.2f speedup=%6.3fx checksum=%016llx\n",
           "vector_xMULv3_4x1x2x1w",
           vector_median,
           vector_average,
           vector_median / 4.0,
           scalar_median / vector_median,
           (unsigned long long)vector_checksum);

    return 0;
}

#undef average_per_call
#undef bench_scalar
#undef bench_vector
#undef check_correctness
#undef checksum_ec
#undef checksum_ec_array
#if POKE_TEST_LEVEL == 3 || POKE_TEST_LEVEL == 5
#undef checksum_ec_projective
#endif
#undef checksum_fp2
#undef cmp_point
#undef cmp_u64
#undef copy_ec_point_local
#undef fp2_64to51_local
#undef generate_deterministic_scalar_with_bits
#undef main
#undef median_per_call
#undef mix_u64
#undef prepare_input
#undef run_scalar_4x
#undef run_vector_4x
#undef xmulv3_4x_input_t
#undef xorshift64
#undef DEFAULT_INNER_LOOPS
#undef DEFAULT_OUTER_LOOPS
#undef MAX_OUTER_LOOPS
#if POKE_TEST_LEVEL == 3 || POKE_TEST_LEVEL == 5
#undef XMULV3_BENCH_BITS
#undef XMULV3_BENCH_WORDS
#endif

/* ---- xmul_bench ---- */
#define average_per_call xmul_bench_average_per_call
#define bench_case xmul_bench_bench_case
#define check_case xmul_bench_check_case
#define checksum_ec52_array xmul_bench_checksum_ec52_array
#define checksum_fp2_51 xmul_bench_checksum_fp2_51
#define checksum_fp51 xmul_bench_checksum_fp51
#define cmp_point xmul_bench_cmp_point
#define cmp_u64 xmul_bench_cmp_u64
#define copy_ec_point_local xmul_bench_copy_ec_point_local
#define fp2_64to51_local xmul_bench_fp2_64to51_local
#define generate_deterministic_scalar_with_bits xmul_bench_generate_deterministic_scalar_with_bits
#define main xmul_bench_main
#define median_per_call xmul_bench_median_per_call
#define mix_u64 xmul_bench_mix_u64
#define prepare_input xmul_bench_prepare_input
#define run_scalar_1x xmul_bench_run_scalar_1x
#define run_xmul_2x xmul_bench_run_xmul_2x
#define run_xmul_4x1x2x1 xmul_bench_run_xmul_4x1x2x1
#define run_xmul_8x xmul_bench_run_xmul_8x
#define run_xmulv3_4x1x2x1 xmul_bench_run_xmulv3_4x1x2x1
#define xmul_bench_case_t xmul_bench_xmul_bench_case_t
#define xmul_vector_input_t xmul_bench_xmul_vector_input_t
#define xorshift64 xmul_bench_xorshift64


#define DEFAULT_OUTER_LOOPS 20
#define DEFAULT_INNER_LOOPS 10
#define MAX_OUTER_LOOPS 1001
#define XMUL_BENCH_BITS POWER_OF_2

typedef struct xmul_vector_input_t
{
    ec_curve_t curve;
    ec_point_t A24;
    ec_point_t scalar_in[8];
    ec_point_51t vec_in[8];
    fp2_vec_t curve_A[8];
    fp2_vec_t A24plus[8];
    fp2_vec_t C24[8];
#if POKE_TEST_LEVEL == 1
    digit_t scalar[8][7];
#else
    digit_t scalar[8][NWORDS_ORDER];
#endif
} xmul_vector_input_t;

typedef struct xmul_bench_case_t
{
    const char *name;
    unsigned lanes;
    void (*run)(const xmul_vector_input_t *in, ec_point_51t out[8]);
} xmul_bench_case_t;

static int
cmp_u64(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a;
    const uint64_t y = *(const uint64_t *)b;

    return (x > y) - (x < y);
}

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

static uint64_t
mix_u64(uint64_t acc, uint64_t x)
{
    acc ^= x + UINT64_C(0x9e3779b97f4a7c15) + (acc << 6) + (acc >> 2);
    return acc;
}

static void
generate_deterministic_scalar_with_bits(digit_t *scalar, unsigned bits, uint64_t seed)
{
    uint64_t state = seed;

    memset(scalar, 0, 7 * sizeof(digit_t));
    for (unsigned i = 0; i < (bits >> 6); i++) {
        scalar[i] = (digit_t)xorshift64(&state);
    }
    if (bits & 63u) {
        const unsigned rem = bits & 63u;
        scalar[bits >> 6] = (digit_t)xorshift64(&state);
        scalar[bits >> 6] &= (((digit_t)1u << rem) - 1u);
    }
}

static uint64_t
checksum_fp51(const fp_vec_t a)
{
    uint64_t acc = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        acc = mix_u64(acc, a[i]);
    }

    return acc;
}

static uint64_t
checksum_fp2_51(const fp2_vec_t *a)
{
    return mix_u64(checksum_fp51(a->re), checksum_fp51(a->im));
}

static uint64_t
checksum_ec52_array(const ec_point_51t *P, unsigned len)
{
    uint64_t acc = 0;

    for (unsigned i = 0; i < len; i++) {
        acc = mix_u64(acc, checksum_fp2_51(&P[i].X));
        acc = mix_u64(acc, checksum_fp2_51(&P[i].Z));
    }

    return acc;
}

static int
cmp_point(const ec_point_t *a, const ec_point_t *b)
{
    const int a_zero = fp2_is_zero(&a->x) && fp2_is_zero(&a->z);
    const int b_zero = fp2_is_zero(&b->x) && fp2_is_zero(&b->z);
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
copy_ec_point_local(ec_point_t *dst, const ec_point_t *src)
{
    fp2_copy(&dst->x, &src->x);
    fp2_copy(&dst->z, &src->z);
}

static void
fp2_64to51_local(fp2_vec_t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

static void
prepare_input(xmul_vector_input_t *in)
{
    static const uint64_t seeds[4] = {
        UINT64_C(0x77e9e1be2f7b4a63),
        UINT64_C(0x33cb95d42da0ef89),
        UINT64_C(0xcac7f4d3055c96a5),
        UINT64_C(0x62df76d83c498b13),
    };

    memset(in, 0, sizeof(*in));
    ec_basis_t basis[3];
    bench_curve(&in->curve, basis);
    AC_to_A24(&in->A24, &in->curve);

    copy_ec_point_local(&in->scalar_in[0], &basis[0].P);
    copy_ec_point_local(&in->scalar_in[1], &basis[0].Q);
    copy_ec_point_local(&in->scalar_in[2], &basis[0].PmQ);
    copy_ec_point_local(&in->scalar_in[3], &basis[1].P);
    copy_ec_point_local(&in->scalar_in[4], &basis[1].Q);
    copy_ec_point_local(&in->scalar_in[5], &basis[1].PmQ);
    copy_ec_point_local(&in->scalar_in[6], &basis[0].P);
    copy_ec_point_local(&in->scalar_in[7], &basis[1].Q);

    generate_deterministic_scalar_with_bits(in->scalar[0], XMUL_BENCH_BITS, seeds[0]);
    generate_deterministic_scalar_with_bits(in->scalar[1], XMUL_BENCH_BITS, seeds[1]);
    memcpy(in->scalar[2], in->scalar[0], sizeof(in->scalar[2]));
    memcpy(in->scalar[3], in->scalar[1], sizeof(in->scalar[3]));
    generate_deterministic_scalar_with_bits(in->scalar[4], XMUL_BENCH_BITS, seeds[2]);
    generate_deterministic_scalar_with_bits(in->scalar[5], XMUL_BENCH_BITS, seeds[3]);
    memcpy(in->scalar[6], in->scalar[4], sizeof(in->scalar[6]));
    memcpy(in->scalar[7], in->scalar[5], sizeof(in->scalar[7]));

    for (int i = 0; i < 8; i++) {
        ec64to51(&in->vec_in[i], &in->scalar_in[i]);
        fp2_64to51_local(&in->curve_A[i], &in->curve.A);
        fp2_64to51_local(&in->A24plus[i], &in->A24.x);
        fp2_64to51_local(&in->C24[i], &in->A24.z);
    }
}

static void
run_scalar_1x(const xmul_vector_input_t *in, ec_point_51t out[8])
{
    ec_point_t scalar_out;

    xMULv2(&scalar_out, &in->scalar_in[0], in->scalar[0], XMUL_BENCH_BITS, &in->A24);
    ec64to51(&out[0], &scalar_out);
}

static void
run_xmul_2x(const xmul_vector_input_t *in, ec_point_51t out[8])
{
    xMUL_2x4x1x1w(&out[0], &out[1],
                  &in->vec_in[0], &in->vec_in[1],
                  in->scalar[0], in->scalar[1],
                  XMUL_BENCH_BITS,
                  &in->curve_A[0], &in->curve_A[1]);
}

static void
run_xmul_4x1x2x1(const xmul_vector_input_t *in, ec_point_51t out[8])
{
    ec_point_51t tmp[4];

    memcpy(tmp, in->vec_in, sizeof(tmp));
    xMUL_4x1x2x1w(&tmp[0], &tmp[1], &tmp[2], &tmp[3],
        (const digit_t *const[]){in->scalar[0], in->scalar[1], in->scalar[0], in->scalar[1]}, XMUL_BENCH_BITS,
        (const fp2_vec_t *const[]){&in->A24plus[0], &in->A24plus[0], &in->A24plus[2], &in->A24plus[2]},
        (const fp2_vec_t *const[]){&in->C24[0], &in->C24[0], &in->C24[2], &in->C24[2]});
    memcpy(out, tmp, sizeof(tmp));
}

static void
run_xmul_4x2x1x1(const xmul_vector_input_t *in, ec_point_51t out[8])
{
    ec_point_51t tmp[4];

    memcpy(tmp, in->vec_in, sizeof(tmp));
    xMUL_4x2x1x1w(&tmp[0], &tmp[1], &tmp[2], &tmp[3],
        (const digit_t *const[]){in->scalar[0], in->scalar[1], in->scalar[0], in->scalar[1]}, XMUL_BENCH_BITS,
        (const fp2_vec_t *const[]){&in->A24plus[0], &in->A24plus[0], &in->A24plus[2], &in->A24plus[2]},
        (const fp2_vec_t *const[]){&in->C24[0], &in->C24[0], &in->C24[2], &in->C24[2]});
    memcpy(out, tmp, sizeof(tmp));
}

static void
run_xmul_2x_twice(const xmul_vector_input_t *in, ec_point_51t out[8])
{
    for (int lane = 0; lane < 4; lane += 2)
        xMUL_2x4x1x1w(&out[lane], &out[lane+1],
                       &in->vec_in[lane], &in->vec_in[lane+1],
                       in->scalar[lane], in->scalar[lane+1], XMUL_BENCH_BITS,
                       &in->curve_A[lane], &in->curve_A[lane+1]);
}

static void
run_xmul_8x(const xmul_vector_input_t *in, ec_point_51t out[8])
{
    xMUL_8x1x1x1w(out, in->vec_in, in->scalar, XMUL_BENCH_BITS, in->A24plus, in->C24);
}

static void
run_xmulv3_4x1x2x1(const xmul_vector_input_t *in, ec_point_51t out[8])
{
    ec_point_51t successor[4];

    xMULv3_4x1x2x1w(&out[0], &out[1], &out[2], &out[3],
                    &successor[0], &successor[1], &successor[2], &successor[3],
                    &in->vec_in[0], &in->vec_in[1], &in->vec_in[2], &in->vec_in[3],
                    in->scalar[0], in->scalar[1],
                    XMUL_BENCH_BITS,
                    &in->A24plus[0], &in->A24plus[2],
                    &in->C24[0], &in->C24[2]);
}

static int
check_case(const xmul_vector_input_t *in, const xmul_bench_case_t *bench_case)
{
    ec_point_51t vec_out[8] = { 0 };

    bench_case->run(in, vec_out);
    for (unsigned lane = 0; lane < bench_case->lanes; lane++) {
        ec_point_t scalar_out;
        ec_point_t vec_result;

        xMULv2(&scalar_out, &in->scalar_in[lane], in->scalar[lane],
               XMUL_BENCH_BITS, &in->A24);
        ec51to64(&vec_result, &vec_out[lane]);
        if (!cmp_point(&scalar_out, &vec_result)) {
            printf("correctness: FAIL case=%s lane=%u\n", bench_case->name, lane);
            return 0;
        }
    }

    return 1;
}

static uint64_t
bench_case(const xmul_vector_input_t *in,
           const xmul_bench_case_t *bench_case,
           int outer_loops,
           int inner_loops,
           uint64_t *runs)
{
    uint64_t checksum = 0;

    /* Keep native scalar output observable; convert after stopping the timer. */
    if (bench_case->run == run_scalar_1x) {
        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            ec_point_t native_out;
            ec_point_51t converted;
            const uint64_t start = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                xMULv2(&native_out, &in->scalar_in[0], in->scalar[0], XMUL_BENCH_BITS, &in->A24);
            }
            __asm__ volatile("" : : "m"(native_out) : "memory");
            const uint64_t elapsed = (uint64_t)cpucycles() - start;
            if (i < 0) continue;
            runs[i] = elapsed;
            ec64to51(&converted, &native_out);
            checksum = mix_u64(checksum, checksum_ec52_array(&converted, 1));
        }
        return checksum;
    }


    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        ec_point_51t out[8] = { 0 };
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            bench_case->run(in, out);
        }

        __asm__ volatile("" : : "m"(out) : "memory");
        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        checksum = mix_u64(checksum, checksum_ec52_array(out, bench_case->lanes));
    }

    return checksum;
}

static double
median_per_call(uint64_t *runs, int outer_loops, int inner_loops)
{
    bench_samples(__func__, runs, outer_loops, inner_loops);
    qsort(runs, (size_t)outer_loops, sizeof(uint64_t), cmp_u64);
    return (double)runs[outer_loops / 2] / (double)inner_loops;
}

static double
average_per_call(const uint64_t *runs, int outer_loops, int inner_loops)
{
    uint64_t total = 0;

    for (int i = 0; i < outer_loops; i++) {
        total += runs[i];
    }

    return (double)total / ((double)outer_loops * (double)inner_loops);
}

int
main(int argc, char **argv)
{
    static const xmul_bench_case_t bench_cases[] = {
        { "scalar_xMULv2_1x", 1, run_scalar_1x },
        { "xMUL_2x4x1x1w", 2, run_xmul_2x },
        { "xMUL_4x1x2x1w", 4, run_xmul_4x1x2x1 },
        { "xMUL_4x2x1x1w", 4, run_xmul_4x2x1x1 },
        { "2*xMUL_2x4x1x1w", 4, run_xmul_2x_twice },
        { "xMUL_8x1x1x1w", 8, run_xmul_8x },
        { "xMULv3_4x1x2x1w+succ", 4, run_xmulv3_4x1x2x1 },
    };
    enum { NUM_CASES = sizeof(bench_cases) / sizeof(bench_cases[0]) };

    int outer_loops = DEFAULT_OUTER_LOOPS;
    int inner_loops = DEFAULT_INNER_LOOPS;
    xmul_vector_input_t input;
    uint64_t runs[MAX_OUTER_LOOPS];

    if (argc > 1) {
        outer_loops = atoi(argv[1]);
    }
    if (argc > 2) {
        inner_loops = atoi(argv[2]);
    }
    if (outer_loops <= 0 || outer_loops > MAX_OUTER_LOOPS || inner_loops <= 0) {
        fprintf(stderr, "usage: %s [outer<=%d] [inner]\n", argv[0], MAX_OUTER_LOOPS);
        return 2;
    }

    prepare_input(&input);

    for (unsigned i = 0; i < NUM_CASES; i++) {
        if (!check_case(&input, &bench_cases[i])) {
            return 1;
        }
    }

    printf("xMUL vector bench: fixture=general-A-nonzero, bits=%d\n", XMUL_BENCH_BITS);
    printf("outer=%d inner=%d units=%s\n", outer_loops, inner_loops, BENCH_UNITS);
    printf("  %-22s %5s %14s %14s %14s %14s %18s\n",
           "case", "lanes", "median_total", "avg_total", "median/pt", "avg/pt", "checksum");

    for (unsigned i = 0; i < NUM_CASES; i++) {
        const uint64_t checksum = bench_case(&input, &bench_cases[i],
                                             outer_loops, inner_loops, runs);
        const double median = median_per_call(runs, outer_loops, inner_loops);
        const double average = average_per_call(runs, outer_loops, inner_loops);

        printf("  %-22s %5u %14.2f %14.2f %14.2f %14.2f   %016llx\n",
               bench_cases[i].name,
               bench_cases[i].lanes,
               median,
               average,
               median / (double)bench_cases[i].lanes,
               average / (double)bench_cases[i].lanes,
               (unsigned long long)checksum);
    }

    return 0;
}

#undef average_per_call
#undef bench_case
#undef check_case
#undef checksum_ec52_array
#undef checksum_fp2_51
#undef checksum_fp51
#undef cmp_point
#undef cmp_u64
#undef copy_ec_point_local
#undef fp2_64to51_local
#undef generate_deterministic_scalar_with_bits
#undef main
#undef median_per_call
#undef mix_u64
#undef prepare_input
#undef run_scalar_1x
#undef run_xmul_2x
#undef run_xmul_4x1x2x1
#undef run_xmul_8x
#undef run_xmulv3_4x1x2x1
#undef xmul_bench_case_t
#undef xmul_vector_input_t
#undef xorshift64
#undef DEFAULT_INNER_LOOPS
#undef DEFAULT_OUTER_LOOPS
#undef MAX_OUTER_LOOPS
#undef XMUL_BENCH_BITS

#include <assert.h>

static void
xdbmul_cswap(ec_point_t *P, ec_point_t *Q, const digit_t option)
{ // Swap points in constant time
  // If option = 0 then P <- P and Q <- Q, else if option = 0xFF...FF then P <- Q and Q <- P
    digit_t temp;

    for (int i = 0; i < NWORDS_FIELD; i++) {
        temp = option & (P->x.re[i] ^ Q->x.re[i]);
        P->x.re[i] = temp ^ P->x.re[i];
        Q->x.re[i] = temp ^ Q->x.re[i];
        temp = option & (P->x.im[i] ^ Q->x.im[i]);
        P->x.im[i] = temp ^ P->x.im[i];
        Q->x.im[i] = temp ^ Q->x.im[i];
        temp = option & (P->z.re[i] ^ Q->z.re[i]);
        P->z.re[i] = temp ^ P->z.re[i];
        Q->z.re[i] = temp ^ Q->z.re[i];
        temp = option & (P->z.im[i] ^ Q->z.im[i]);
        P->z.im[i] = temp ^ P->z.im[i];
        Q->z.im[i] = temp ^ Q->z.im[i];
    }
}

/* Benchmark-only copy of xDBLMUL_bounded: replace the initial xADD by the
 * supplied P+Q. Keep recoding, initialization, the bit loop and output intact.
 * Point select/copy/init/zero checks and xDBL_E0 are expanded as the compiler
 * does in the reference translation unit.
 * Update this copy when the reference biladder changes. */
static int
xdbmul_precomputed(ec_point_t *S,
        const ec_point_t *P,
        const digit_t *k,
        const ec_point_t *Q,
        const digit_t *l,
        const ec_point_t *PQ,
        const ec_point_t *PpQ,
        const ec_curve_t *curve,
        const int kbits)
{ // The Montgomery biladder
  // Input:  projective Montgomery points P=(XP:ZP) and Q=(XQ:ZQ) such that xP=XP/ZP and xQ=XQ/ZQ, scalars k and l of
  //         bitlength kbits, the difference PQ=P-Q=(XPQ:ZPQ), and the Montgomery curve constants (A:C).
  // Output: projective Montgomery point S <- k*P + l*Q = (XS:ZS) such that x(k*P + l*Q)=XS/ZS.

    int i, A_is_zero;
    digit_t evens, mevens, bitk0, bitl0, maskk, maskl, temp, bs1_ip1, bs2_ip1, bs1_i, bs2_i, h;
    digit_t sigma[2] = { 0 }, pre_sigma = 0;
    digit_t k_t[NWORDS_ORDER], l_t[NWORDS_ORDER], one[NWORDS_ORDER] = { 0 }, r[2 * BITS] = { 0 };
    ec_point_t DIFF1a, DIFF1b, DIFF2a, DIFF2b, R[3] = { 0 }, T[3];

    // differential additions formulas are invalid in this case
    if ((fp2_is_zero(&P->x) | fp2_is_zero(&P->z)) | (fp2_is_zero(&Q->x) | fp2_is_zero(&Q->z)) | (fp2_is_zero(&PQ->x) | fp2_is_zero(&PQ->z)))
        return 0;

    // Derive sigma according to parity
    bitk0 = (k[0] & 1);
    bitl0 = (l[0] & 1);
    maskk = 0 - bitk0; // Parity masks: 0 if even, otherwise 1...1
    maskl = 0 - bitl0;
    sigma[0] = (bitk0 ^ 1);
    sigma[1] = (bitl0 ^ 1);
    evens = sigma[0] + sigma[1]; // Count number of even scalars
    mevens = 0 - (evens & 1);    // Mask mevens <- 0 if # even of scalars = 0 or 2, otherwise mevens = 1...1

    // If k and l are both even or both odd, pick sigma = (0,1)
    sigma[0] = (sigma[0] & mevens);
    sigma[1] = (sigma[1] & mevens) | (1 & ~mevens);

    // Convert even scalars to odd
    one[0] = 1;
    mp_sub(k_t, k, one, NWORDS_ORDER);
    mp_sub(l_t, l, one, NWORDS_ORDER);
    select_ct(k_t, k_t, k, maskk, NWORDS_ORDER);
    select_ct(l_t, l_t, l, maskl, NWORDS_ORDER);

    // Scalar recoding
    for (i = 0; i < kbits; i++) {
        // If sigma[0] = 1 swap k_t and l_t
        maskk = 0 - (sigma[0] ^ pre_sigma);
        swap_ct(k_t, l_t, maskk, NWORDS_ORDER);

        if (i == kbits - 1) {
            bs1_ip1 = 0;
            bs2_ip1 = 0;
        } else {
            bs1_ip1 = mp_shiftr(k_t, 1, NWORDS_ORDER);
            bs2_ip1 = mp_shiftr(l_t, 1, NWORDS_ORDER);
        }
        bs1_i = k_t[0] & 1;
        bs2_i = l_t[0] & 1;

        r[2 * i] = bs1_i ^ bs1_ip1;
        r[2 * i + 1] = bs2_i ^ bs2_ip1;

        // Revert sigma if second bit, r_(2i+1), is 1
        pre_sigma = sigma[0];
        maskk = 0 - r[2 * i + 1];
        select_ct(&temp, &sigma[0], &sigma[1], maskk, 1);
        select_ct(&sigma[1], &sigma[1], &sigma[0], maskk, 1);
        sigma[0] = temp;
    }

    // Point initialization
    fp2_set_one(&R[0].x);
    fp2_set_zero(&R[0].z);
    maskk = 0 - sigma[0];
    fp2_select(&R[1].x, &P->x, &Q->x, maskk);
    fp2_select(&R[1].z, &P->z, &Q->z, maskk);
    fp2_select(&R[2].x, &Q->x, &P->x, maskk);
    fp2_select(&R[2].z, &Q->z, &P->z, maskk);
    fp2_copy(&DIFF1a.x, &R[1].x);
    fp2_copy(&DIFF1a.z, &R[1].z);
    fp2_copy(&DIFF1b.x, &R[2].x);
    fp2_copy(&DIFF1b.z, &R[2].z);

    // Initialize DIFF2a <- P+Q, DIFF2b <- P-Q
    fp2_copy(&R[2].x, &PpQ->x);
    fp2_copy(&R[2].z, &PpQ->z);
    if ((fp2_is_zero(&R[2].x) | fp2_is_zero(&R[2].z)))
        return 0; // non valid formulas
    fp2_copy(&DIFF2a.x, &R[2].x);
    fp2_copy(&DIFF2a.z, &R[2].z);
    fp2_copy(&DIFF2b.x, &PQ->x);
    fp2_copy(&DIFF2b.z, &PQ->z);

    A_is_zero = fp2_is_zero(&curve->A);

    // Main loop
    for (i = kbits - 1; i >= 0; i--) {
        h = r[2 * i] + r[2 * i + 1]; // in {0, 1, 2}
        maskk = 0 - (h & 1);
        fp2_select(&T[0].x, &R[0].x, &R[1].x, maskk);
        fp2_select(&T[0].z, &R[0].z, &R[1].z, maskk);
        maskk = 0 - (h >> 1);
        fp2_select(&T[0].x, &T[0].x, &R[2].x, maskk);
        fp2_select(&T[0].z, &T[0].z, &R[2].z, maskk);
        if (A_is_zero) {
            fp2_t t0, t1, t2;

            fp2_add(&t0, &T[0].x, &T[0].z);
            fp2_sqr(&t0, &t0);
            fp2_sub(&t1, &T[0].x, &T[0].z);
            fp2_sqr(&t1, &t1);
            fp2_sub(&t2, &t0, &t1);
            fp2_add(&t1, &t1, &t1);
            fp2_mul(&T[0].x, &t0, &t1);
            fp2_add(&T[0].z, &t1, &t2);
            fp2_mul(&T[0].z, &T[0].z, &t2);
        } else {
            assert(fp2_is_one(&curve->A24.z));
            xDBL_A24(&T[0], &T[0], &curve->A24);
        }

        maskk = 0 - r[2 * i + 1]; // in {0, 1}
        fp2_select(&T[1].x, &R[0].x, &R[1].x, maskk);
        fp2_select(&T[1].z, &R[0].z, &R[1].z, maskk);
        fp2_select(&T[2].x, &R[1].x, &R[2].x, maskk);
        fp2_select(&T[2].z, &R[1].z, &R[2].z, maskk);

        xdbmul_cswap(&DIFF1a, &DIFF1b, maskk);
        xADD(&T[1], &T[1], &T[2], &DIFF1a);
        xADD(&T[2], &R[0], &R[2], &DIFF2a);

        // If hw (mod 2) = 1 then swap DIFF2a and DIFF2b
        maskk = 0 - (h & 1);
        xdbmul_cswap(&DIFF2a, &DIFF2b, maskk);

        // R <- T
        fp2_copy(&R[0].x, &T[0].x);
        fp2_copy(&R[0].z, &T[0].z);
        fp2_copy(&R[1].x, &T[1].x);
        fp2_copy(&R[1].z, &T[1].z);
        fp2_copy(&R[2].x, &T[2].x);
        fp2_copy(&R[2].z, &T[2].z);
    }

    // Output R[evens]
    fp2_select(&S->x, &R[0].x, &R[1].x, mevens);
    fp2_select(&S->z, &R[0].z, &R[1].z, mevens);

    maskk = 0 - (bitk0 & bitl0);
    fp2_select(&S->x, &S->x, &R[2].x, maskk);
    fp2_select(&S->z, &S->z, &R[2].z, maskk);
    return 1;
}

/* ---- xdbmul_bench ---- */
#define average_per_call xdbmul_bench_average_per_call
#define bench_case xdbmul_bench_bench_case
#define check_case xdbmul_bench_check_case
#define checksum_ec51_array xdbmul_bench_checksum_ec51_array
#define checksum_fp2_51 xdbmul_bench_checksum_fp2_51
#define checksum_fp51 xdbmul_bench_checksum_fp51
#define cmp_point xdbmul_bench_cmp_point
#define cmp_u64 xdbmul_bench_cmp_u64
#define copy_ec_point_local xdbmul_bench_copy_ec_point_local
#define fp2_64to51_local xdbmul_bench_fp2_64to51_local
#define generate_deterministic_scalar_with_bits xdbmul_bench_generate_deterministic_scalar_with_bits
#define main xdbmul_bench_main
#define median_per_call xdbmul_bench_median_per_call
#define mix_u64 xdbmul_bench_mix_u64
#define pack_eval4_local xdbmul_bench_pack_eval4_local
#define prepare_input xdbmul_bench_prepare_input
#define run_scalar_1x xdbmul_bench_run_scalar_1x
#define run_scalar_2x xdbmul_bench_run_scalar_2x
#define run_vec_biscalar_8x xdbmul_bench_run_vec_biscalar_8x
#define run_xdbmul1 xdbmul_bench_run_xdbmul1
#define run_xdbmul1_1x4 xdbmul_bench_run_xdbmul1_1x4
#define run_xdbmul2 xdbmul_bench_run_xdbmul2
#define run_xdbmul2_2x4 xdbmul_bench_run_xdbmul2_2x4
#define run_xdbmul4 xdbmul_bench_run_xdbmul4
#define run_xdbmul4_4x2 xdbmul_bench_run_xdbmul4_4x2
#define run_xdbmul6_222 xdbmul_bench_run_xdbmul6_222
#define run_xdbmul6_42 xdbmul_bench_run_xdbmul6_42
#define unpack_eval4_local xdbmul_bench_unpack_eval4_local
#define xdbmul_bench_1x_4x2x1w xdbmul_bench_xdbmul_bench_1x_4x2x1w
#define xdbmul_bench_2x_4x2x1w xdbmul_bench_xdbmul_bench_2x_4x2x1w
#define xdbmul_bench_case_t xdbmul_bench_xdbmul_bench_case_t
#define xdbmul_bench_clear_tail_bits xdbmul_bench_xdbmul_bench_clear_tail_bits
#define xdbmul_bench_ec_point_51_cswap_bit xdbmul_bench_xdbmul_bench_ec_point_51_cswap_bit
#define xdbmul_bench_ec_point_51_has_zero_coordinate xdbmul_bench_xdbmul_bench_ec_point_51_has_zero_coordinate
#define xdbmul_bench_ec_point_51_select_bit xdbmul_bench_xdbmul_bench_ec_point_51_select_bit
#define xdbmul_bench_ec_point_51_set_infty xdbmul_bench_xdbmul_bench_ec_point_51_set_infty
#define xdbmul_bench_fp2_51_cswap_bit xdbmul_bench_xdbmul_bench_fp2_51_cswap_bit
#define xdbmul_bench_fp2_51_is_zero_raw xdbmul_bench_xdbmul_bench_fp2_51_is_zero_raw
#define xdbmul_bench_pair_sumdiff_4x2w xdbmul_bench_xdbmul_bench_pair_sumdiff_4x2w
#define xdbmul_bench_recode_one xdbmul_bench_xdbmul_bench_recode_one
#define xdbmul_bench_select_kbits1 xdbmul_bench_xdbmul_bench_select_kbits1
#define xdbmul_bench_shiftr1 xdbmul_bench_xdbmul_bench_shiftr1
#define xdbmul_bench_step_1x_4x2x1w xdbmul_bench_xdbmul_bench_step_1x_4x2x1w
#define xdbmul_bench_step_2x_4x2x1w xdbmul_bench_xdbmul_bench_step_2x_4x2x1w
#define xdbmul_bench_sub_one xdbmul_bench_xdbmul_bench_sub_one
#define xdbmul_bench_xadd_pair_4x2x1w xdbmul_bench_xdbmul_bench_xadd_pair_4x2x1w
#define xdbmul_vector_input_t xdbmul_bench_xdbmul_vector_input_t
#define xorshift64 xdbmul_bench_xorshift64


#define DEFAULT_OUTER_LOOPS 20
#define DEFAULT_INNER_LOOPS 5
#define MAX_OUTER_LOOPS 1001
#define XDBLMUL_BENCH_BITS POWER_OF_2

typedef struct xdbmul_vector_input_t
{
    ec_curve_t curve;
    ec_point_t A24;
    ec_point_t P[8];
    ec_point_t Q[8];
    ec_point_t PmQ[8];
    ec_point_t PpQ[8];
    ec_point_51t PpQ51[8];
    ec_point_51t P51[8];
    ec_point_51t Q51[8];
    ec_point_51t PmQ51[8];
    fp2_vec_t A24plus[8];
    fp2_vec_t C24[8];
    ec_point_51t P_norm[8];
    ec_point_51t Q_norm[8];
    ec_point_51t PpQ_norm[8];
    ec_point_51t PmQ_norm[8];
    fp2_vec_t A_affine[8];
    vfp2_t P4;
    vfp2_t Q4;
    vfp2_t PmQ4;
    vfp2_t A24plus_C24_4;
#if POKE_TEST_LEVEL == 1
    digit_t k[8][7];
    digit_t l[8][7];
#else
    digit_t k[8][NWORDS_ORDER];
    digit_t l[8][NWORDS_ORDER];
#endif
} xdbmul_vector_input_t;

typedef struct xdbmul_bench_case_t
{
    const char *name;
    unsigned lanes;
    void (*run)(const xdbmul_vector_input_t *in, ec_point_51t out[8]);
} xdbmul_bench_case_t;

int xdbmul_bench_1x_4x2x1w(ec_point_51t *S,
                           const ec_point_51t *P,
#if POKE_TEST_LEVEL == 1
                           const digit_t k[7],
                           const ec_point_51t *Q,
                           const digit_t l[7],
#else
                           const digit_t k[NWORDS_ORDER],
                           const ec_point_51t *Q,
                           const digit_t l[NWORDS_ORDER],
#endif
                           const ec_point_51t *PmQ,
                           unsigned kbits,
                           const fp2_vec_t *A24plus,
                           const fp2_vec_t *C24);
int xdbmul_bench_2x_4x2x1w(ec_point_51t S[2],
                           const ec_point_51t P[2],
#if POKE_TEST_LEVEL == 1
                           const digit_t k[2][7],
                           const ec_point_51t Q[2],
                           const digit_t l[2][7],
#else
                           const digit_t k[2][NWORDS_ORDER],
                           const ec_point_51t Q[2],
                           const digit_t l[2][NWORDS_ORDER],
#endif
                           const ec_point_51t PmQ[2],
                           const unsigned kbits[2],
                           const fp2_vec_t A24plus[2],
                           const fp2_vec_t C24[2]);

static int
cmp_u64(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a;
    const uint64_t y = *(const uint64_t *)b;

    return (x > y) - (x < y);
}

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

static uint64_t
mix_u64(uint64_t acc, uint64_t x)
{
    acc ^= x + UINT64_C(0x9e3779b97f4a7c15) + (acc << 6) + (acc >> 2);
    return acc;
}

static void
generate_deterministic_scalar_with_bits(digit_t *scalar, unsigned bits, uint64_t seed)
{
    uint64_t state = seed;

    memset(scalar, 0, 7 * sizeof(digit_t));
    for (unsigned i = 0; i < (bits >> 6); i++) {
        scalar[i] = (digit_t)xorshift64(&state);
    }
    if (bits & 63u) {
        const unsigned rem = bits & 63u;

        scalar[bits >> 6] = (digit_t)xorshift64(&state);
        scalar[bits >> 6] &= (((digit_t)1u << rem) - 1u);
    }
    scalar[0] |= 2u;
}

static uint64_t
checksum_fp51(const fp_vec_t a)
{
    uint64_t acc = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        acc = mix_u64(acc, a[i]);
    }

    return acc;
}

static uint64_t
checksum_fp2_51(const fp2_vec_t *a)
{
    return mix_u64(checksum_fp51(a->re), checksum_fp51(a->im));
}

static uint64_t
checksum_ec51_array(const ec_point_51t *P, unsigned len)
{
    uint64_t acc = 0;

    for (unsigned i = 0; i < len; i++) {
        acc = mix_u64(acc, checksum_fp2_51(&P[i].X));
        acc = mix_u64(acc, checksum_fp2_51(&P[i].Z));
    }

    return acc;
}

static int
cmp_point(const ec_point_t *a, const ec_point_t *b)
{
    return ec_is_equal(a, b);
}

static void
copy_ec_point_local(ec_point_t *dst, const ec_point_t *src)
{
    fp2_copy(&dst->x, &src->x);
    fp2_copy(&dst->z, &src->z);
}

static void
fp2_64to51_local(fp2_vec_t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

static void
pack_eval4_local(vfp2_t *packed, const ec_point_51t points[4])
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

static void
unpack_eval4_local(ec_point_51t points[4], const vfp2_t *packed)
{
    for (int i = 0; i < 4; i++) {
        const int x_lane = 7 - 2 * i;
        const int z_lane = x_lane - 1;

        get_channel_8x1w(points[i].X.re, &packed->re, x_lane);
        get_channel_8x1w(points[i].X.im, &packed->im, x_lane);
        get_channel_8x1w(points[i].Z.re, &packed->re, z_lane);
        get_channel_8x1w(points[i].Z.im, &packed->im, z_lane);
    }
}

static void
prepare_input(xdbmul_vector_input_t *in)
{
    static const uint64_t seeds[16] = {
        UINT64_C(0x77e9e1be2f7b4a63),
        UINT64_C(0x33cb95d42da0ef89),
        UINT64_C(0xcac7f4d3055c96a5),
        UINT64_C(0x62df76d83c498b13),
        UINT64_C(0x34f6d8e526a1f13d),
        UINT64_C(0xb78d83ef17c8279b),
        UINT64_C(0x047c70ce9aa64b69),
        UINT64_C(0xd1b54a32d192ed03),
        UINT64_C(0x9c2e5c01ef16b19d),
        UINT64_C(0x6a09e667f3bcc909),
        UINT64_C(0xbb67ae8584caa73b),
        UINT64_C(0x3c6ef372fe94f82b),
        UINT64_C(0xa54ff53a5f1d36f1),
        UINT64_C(0x510e527fade682d1),
        UINT64_C(0x9b05688c2b3e6c1f),
        UINT64_C(0x1f83d9abfb41bd6b),
    };

    memset(in, 0, sizeof(*in));
    ec_basis_t basis[3];
    bench_curve(&in->curve, basis);
    AC_to_A24(&in->A24, &in->curve);

    copy_ec_point_local(&in->P[0], &basis[0].P);
    copy_ec_point_local(&in->Q[0], &basis[0].Q);
    copy_ec_point_local(&in->PmQ[0], &basis[0].PmQ);
    copy_ec_point_local(&in->P[1], &basis[0].Q);
    copy_ec_point_local(&in->Q[1], &basis[0].P);
    copy_ec_point_local(&in->PmQ[1], &basis[0].PmQ);
    copy_ec_point_local(&in->P[2], &basis[1].P);
    copy_ec_point_local(&in->Q[2], &basis[1].Q);
    copy_ec_point_local(&in->PmQ[2], &basis[1].PmQ);
    copy_ec_point_local(&in->P[3], &basis[1].Q);
    copy_ec_point_local(&in->Q[3], &basis[1].P);
    copy_ec_point_local(&in->PmQ[3], &basis[1].PmQ);

    copy_ec_point_local(&in->P[4], &basis[0].P);
    copy_ec_point_local(&in->Q[4], &basis[0].Q);
    copy_ec_point_local(&in->PmQ[4], &basis[0].PmQ);
    copy_ec_point_local(&in->P[5], &basis[0].Q);
    copy_ec_point_local(&in->Q[5], &basis[0].P);
    copy_ec_point_local(&in->PmQ[5], &basis[0].PmQ);
    copy_ec_point_local(&in->P[6], &basis[0].Q);
    copy_ec_point_local(&in->Q[6], &basis[0].P);
    copy_ec_point_local(&in->PmQ[6], &basis[0].PmQ);
    copy_ec_point_local(&in->P[7], &basis[1].Q);
    copy_ec_point_local(&in->Q[7], &basis[1].P);
    copy_ec_point_local(&in->PmQ[7], &basis[1].PmQ);

    /* The scalar and vector timed paths both receive P+Q precomputed. */
    for (int lane = 0; lane < 8; lane++) {
        xADD(&in->PpQ[lane], &in->P[lane], &in->Q[lane], &in->PmQ[lane]);
    }

    for (int lane = 0; lane < 8; lane++) {
        ec64to51(&in->P51[lane], &in->P[lane]);
        ec64to51(&in->Q51[lane], &in->Q[lane]);
        ec64to51(&in->PmQ51[lane], &in->PmQ[lane]);
        ec64to51(&in->PpQ51[lane], &in->PpQ[lane]);
        fp2_64to51_local(&in->A24plus[lane], &in->A24.x);
        fp2_64to51_local(&in->C24[lane], &in->A24.z);
        generate_deterministic_scalar_with_bits(in->k[lane], XDBLMUL_BENCH_BITS, seeds[lane]);
        generate_deterministic_scalar_with_bits(in->l[lane], XDBLMUL_BENCH_BITS, seeds[lane + 8]);
    }

    {
        ec_point_51t A24plus_C24[4];

        for (int lane = 0; lane < 4; lane++) {
            A24plus_C24[lane].X = in->A24plus[lane];
            A24plus_C24[lane].Z = in->C24[lane];
        }
        pack_eval4_local(&in->P4, in->P51);
        pack_eval4_local(&in->Q4, in->Q51);
        pack_eval4_local(&in->PmQ4, in->PmQ51);
        pack_eval4_local(&in->A24plus_C24_4, A24plus_C24);
    }

    for (int lane = 0; lane < 8; lane += 2) {
        if (!xDBLMUL_2x4x1x1w_prepare(&in->P_norm[lane], &in->Q_norm[lane],
                                      &in->PpQ_norm[lane], &in->PmQ_norm[lane],
                                      &in->A_affine[lane], &in->P51[lane],
                                      &in->Q51[lane], &in->PmQ51[lane],
                                      &in->A24plus[lane], &in->C24[lane])) {
            fprintf(stderr, "xDBLMUL_2x4x1x1w_prepare rejected benchmark pair %d\n",
                    lane / 2);
            abort();
        }
    }

}

static void
run_scalar_1x(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    ec_point_t scalar_out;

    xdbmul_precomputed(&scalar_out, &in->P[0], in->k[0], &in->Q[0], in->l[0],
                    &in->PmQ[0], &in->PpQ[0], &in->curve, XDBLMUL_BENCH_BITS);
    ec64to51(&out[0], &scalar_out);
}

static void
run_scalar_2x(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    for (int lane = 0; lane < 2; lane++) {
        ec_point_t scalar_out;

        xdbmul_precomputed(&scalar_out, &in->P[lane], in->k[lane], &in->Q[lane], in->l[lane],
                        &in->PmQ[lane], &in->PpQ[lane], &in->curve, XDBLMUL_BENCH_BITS);
        ec64to51(&out[lane], &scalar_out);
    }
}

static void
run_xdbmul1(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    xdbmul_bench_1x_4x2x1w(&out[0], &in->P51[0], in->k[0], &in->Q51[0], in->l[0],
                           &in->PmQ51[0], XDBLMUL_BENCH_BITS, &in->A24plus[0],
                           &in->C24[0]);
}

static void
run_xdbmul1_1x4(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    xdbmul_1x4x2x1w_package_t pack;

    /* Normalization is precomputed; scalar recoding and initial packing are timed. */
    if (!xDBLMUL_1x4x2x1w_package(&pack, &in->P_norm[0], in->k[0],
                                  &in->Q_norm[0], in->l[0], &in->PpQ_norm[0],
                                  &in->PmQ_norm[0], XDBLMUL_BENCH_BITS,
                                  &in->A_affine[0]) ||
        !xDBLMUL_1x4x2x1w(&out[0], &pack)) {
        abort();
    }
}

static void
run_xdbmul2(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    const unsigned kbits[2] = { XDBLMUL_BENCH_BITS, XDBLMUL_BENCH_BITS };

    xdbmul_bench_2x_4x2x1w(out, in->P51, in->k, in->Q51, in->l, in->PmQ51,
                           kbits, in->A24plus, in->C24);
}

static void
run_xdbmul2_2x4(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    const unsigned kbits[2] = { XDBLMUL_BENCH_BITS, XDBLMUL_BENCH_BITS };

    xDBLMUL_2x4x1x1w(out, in->P_norm, in->k, in->Q_norm, in->l,
                     in->PpQ_norm, in->PmQ_norm, kbits, in->A_affine);
}

static void
run_xdbmul4(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    xDBLMUL_4x1x2x1w(out, in->P51, in->k, in->Q51, in->l, in->PmQ51,
                      XDBLMUL_BENCH_BITS, in->A24plus, in->C24);
}

static void
run_xdbmul4_4x2(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    vfp2_t packed_out;

    xDBLMUL_4x2x1x1w(&packed_out, &in->P4, in->k, &in->Q4, in->l,
                      &in->PmQ4, XDBLMUL_BENCH_BITS, &in->A24plus_C24_4);
    unpack_eval4_local(out, &packed_out);
}

static void
run_vec_biscalar_8x(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    vec_biscalar_8x1w_precomputed(out, in->P51, in->Q51, in->PmQ51, in->PpQ51,
                      (const uint64_t *)in->k,
                      (const uint64_t *)in->l,
                      &in->A24plus[0], &in->C24[0],
                      XDBLMUL_BENCH_BITS,
                      &in->A24plus[4], &in->C24[4]);
}

static void
xdbmul_run_init8(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    vec_biscalar_8x1w(out, in->P51, in->Q51, in->PmQ51,
                      (const uint64_t *)in->k, (const uint64_t *)in->l,
                      &in->A24plus[0], &in->C24[0], XDBLMUL_BENCH_BITS,
                      &in->A24plus[4], &in->C24[4]);
}

static void
xdbmul_run_8x2222(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    const unsigned bits[2] = { XDBLMUL_BENCH_BITS, XDBLMUL_BENCH_BITS };
    for (int lane = 0; lane < 8; lane += 2) {
        xDBLMUL_2x4x1x1w(&out[lane], &in->P_norm[lane], &in->k[lane],
                          &in->Q_norm[lane], &in->l[lane], &in->PpQ_norm[lane],
                          &in->PmQ_norm[lane], bits, &in->A_affine[lane]);
    }
}

// Six independent instances with all input normalization/packing outside timing.
static void
run_xdbmul6_222(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    const unsigned kbits[2] = { XDBLMUL_BENCH_BITS, XDBLMUL_BENCH_BITS };

    xDBLMUL_2x4x1x1w(&out[0], &in->P_norm[0], &in->k[0],
                     &in->Q_norm[0], &in->l[0], &in->PpQ_norm[0],
                     &in->PmQ_norm[0], kbits, &in->A_affine[0]);
    xDBLMUL_2x4x1x1w(&out[2], &in->P_norm[2], &in->k[2],
                     &in->Q_norm[2], &in->l[2], &in->PpQ_norm[2],
                     &in->PmQ_norm[2], kbits, &in->A_affine[2]);
    xDBLMUL_2x4x1x1w(&out[4], &in->P_norm[4], &in->k[4],
                     &in->Q_norm[4], &in->l[4], &in->PpQ_norm[4],
                     &in->PmQ_norm[4], kbits, &in->A_affine[4]);
}

static void
run_xdbmul6_42(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    const unsigned kbits[2] = { XDBLMUL_BENCH_BITS, XDBLMUL_BENCH_BITS };
    vfp2_t packed_out;

    xDBLMUL_4x2x1x1w(&packed_out, &in->P4, in->k, &in->Q4, in->l,
                      &in->PmQ4, XDBLMUL_BENCH_BITS, &in->A24plus_C24_4);
    unpack_eval4_local(out, &packed_out);
    xDBLMUL_2x4x1x1w(&out[4], &in->P_norm[4], &in->k[4],
                     &in->Q_norm[4], &in->l[4], &in->PpQ_norm[4],
                     &in->PmQ_norm[4], kbits, &in->A_affine[4]);
}

static int
check_case(const xdbmul_vector_input_t *in, const xdbmul_bench_case_t *bench_case)
{
    ec_point_51t vec_out[8] = { 0 };

    bench_case->run(in, vec_out);
    for (unsigned lane = 0; lane < bench_case->lanes; lane++) {
        ec_point_t scalar_out;
        ec_point_t vec_result;

        if (!xDBLMUL_bounded(&scalar_out, &in->P[lane], in->k[lane], &in->Q[lane], in->l[lane],
                             &in->PmQ[lane], &in->curve, XDBLMUL_BENCH_BITS)) {
            printf("correctness: scalar oracle rejected case=%s lane=%u\n", bench_case->name, lane);
            return 0;
        }
        ec51to64(&vec_result, &vec_out[lane]);
        if (!cmp_point(&scalar_out, &vec_result)) {
            printf("correctness: FAIL case=%s lane=%u\n", bench_case->name, lane);
            return 0;
        }
    }

    /* The private comparison schedules accept carried noncanonical inputs.
     * Exercise input+p and exact output/P aliasing before entering the timer. */
    if (bench_case->run == run_xdbmul1 || bench_case->run == run_xdbmul2) {
        ec_point_51t zero_diff = in->PmQ51[0], rejected;
        memcpy(zero_diff.Z.re, P51, sizeof(zero_diff.Z.re));
        memset(zero_diff.Z.im, 0, sizeof(zero_diff.Z.im));
        if (xdbmul_bench_1x_4x2x1w(&rejected, &in->P51[0], in->k[0],
                                    &in->Q51[0], in->l[0], &zero_diff, 1,
                                    &in->A24plus[0], &in->C24[0])) {
            printf("correctness: noncanonical zero accepted case=%s\n", bench_case->name);
            return 0;
        }
        {
            ec_point_51t opposite[2], difference[2], output[2];
            const unsigned one_bit[2] = {1, 1}, two_bits[2] = {2, 2};
            ec_point_t twice;

            /* Q=-P has the same x-coordinate and P-Q=2P. The initial
             * xADD then produces infinity, which must be rejected directly. */
            for (int lane = 0; lane < 2; lane++) {
                opposite[lane] = in->P51[lane];
                ec_dbl(&twice, &in->curve, &in->P[lane]);
                ec64to51(&difference[lane], &twice);
            }
            if (xdbmul_bench_1x_4x2x1w(&output[0], &in->P51[0], in->k[0],
                                        &opposite[0], in->l[0], &difference[0], 2,
                                        &in->A24plus[0], &in->C24[0]) ||
                xdbmul_bench_2x_4x2x1w(output, in->P51, in->k, opposite, in->l,
                                        difference, two_bits, in->A24plus, in->C24)) {
                printf("correctness: zero xADD output accepted case=%s\n", bench_case->name);
                return 0;
            }
            difference[0] = zero_diff;
            if (xdbmul_bench_2x_4x2x1w(output, in->P51, in->k, in->Q51, in->l,
                                        difference, one_bit, in->A24plus, in->C24)) {
                printf("correctness: 2x noncanonical zero accepted case=%s\n", bench_case->name);
                return 0;
            }
        }
        for (int alias = 0; alias < 2; alias++) {
            xdbmul_vector_input_t lifted = *in;
            ec_point_51t output[8] = {0};
            ec_point_51t *result = alias ? lifted.P51 : output;
            const uint64_t mask = (UINT64_C(1) << 51) - 1;

            for (unsigned lane = 0; lane < bench_case->lanes; lane++) {
                uint64_t *parts[] = {
                    lifted.P51[lane].X.re, lifted.P51[lane].X.im,
                    lifted.P51[lane].Z.re, lifted.P51[lane].Z.im,
                    lifted.Q51[lane].X.re, lifted.Q51[lane].X.im,
                    lifted.Q51[lane].Z.re, lifted.Q51[lane].Z.im,
                    lifted.PmQ51[lane].X.re, lifted.PmQ51[lane].X.im,
                    lifted.PmQ51[lane].Z.re, lifted.PmQ51[lane].Z.im,
                    lifted.A24plus[lane].re, lifted.A24plus[lane].im,
                    lifted.C24[lane].re, lifted.C24[lane].im
                };
                for (unsigned part = 0; part < sizeof(parts) / sizeof(parts[0]); part++) {
                    uint64_t carry = 0;
                    for (int limb = 0; limb < FP51_LIMBS; limb++) {
                        const uint64_t sum = parts[part][limb] + P51[limb] + carry;
                        parts[part][limb] = sum & mask;
                        carry = sum >> 51;
                    }
                }
            }
            bench_case->run(&lifted, result);
            for (unsigned lane = 0; lane < bench_case->lanes; lane++) {
                ec_point_t got, want;
                const uint64_t *parts[] = { result[lane].X.re, result[lane].X.im,
                                            result[lane].Z.re, result[lane].Z.im };
                for (unsigned part = 0; part < 4; part++) {
                    int limb = FP51_LIMBS - 1;
                    while (limb > 0 && parts[part][limb] == P51_X2[limb]) limb--;
                    if (parts[part][limb] >= P51_X2[limb]) {
                        printf("correctness: range FAIL case=%s lane=%u part=%u alias=%d\n",
                               bench_case->name, lane, part, alias);
                        return 0;
                    }
                    for (limb = 0; limb < FP51_LIMBS; limb++) {
                        if (parts[part][limb] > mask) {
                            printf("correctness: carry FAIL case=%s lane=%u part=%u alias=%d\n",
                                   bench_case->name, lane, part, alias);
                            return 0;
                        }
                    }
                }
                ec51to64(&got, &result[lane]);
                ec51to64(&want, &vec_out[lane]);
                if (!cmp_point(&got, &want)) {
                    printf("correctness: lifted/alias FAIL case=%s lane=%u alias=%d\n",
                           bench_case->name, lane, alias);
                    return 0;
                }
            }
        }
    }

    if (bench_case->run == run_vec_biscalar_8x) {
        for (int alias = 0; alias < 2; alias++) {
            xdbmul_vector_input_t lifted = *in;
            ec_point_51t output[8];
            ec_point_51t *result = alias ? lifted.P51 : output;
            for (int lane = 0; lane < 8; lane++) {
                uint64_t *parts[] = {
                    lifted.P51[lane].X.re, lifted.P51[lane].X.im,
                    lifted.P51[lane].Z.re, lifted.P51[lane].Z.im,
                    lifted.Q51[lane].X.re, lifted.Q51[lane].X.im,
                    lifted.Q51[lane].Z.re, lifted.Q51[lane].Z.im,
                    lifted.PmQ51[lane].X.re, lifted.PmQ51[lane].X.im,
                    lifted.PmQ51[lane].Z.re, lifted.PmQ51[lane].Z.im,
                    lifted.PpQ51[lane].X.re, lifted.PpQ51[lane].X.im,
                    lifted.PpQ51[lane].Z.re, lifted.PpQ51[lane].Z.im
                };
                for (unsigned part = 0; part < sizeof(parts)/sizeof(parts[0]); part++) {
                    uint64_t carry = 0;
                    for (int limb = 0; limb < FP51_LIMBS; limb++) {
                        uint64_t sum = parts[part][limb] + P51[limb] + carry;
                        parts[part][limb] = sum & FP51_MASK;
                        carry = sum >> FP51_RADIX;
                    }
                }
            }
            bench_case->run(&lifted, result);
            for (unsigned lane = 0; lane < 8; lane++) {
                ec_point_t got, want;
                ec51to64(&got, &result[lane]); ec51to64(&want, &vec_out[lane]);
                if (!ec_is_equal(&got, &want)) {
                    printf("correctness: prepared lifted/alias FAIL lane=%u alias=%d\n", lane, alias);
                    return 0;
                }
            }
        }
    }

    return 1;
}

static uint64_t
bench_case(const xdbmul_vector_input_t *in,
           const xdbmul_bench_case_t *bench_case,
           int outer_loops,
           int inner_loops,
           uint64_t *runs)
{
    uint64_t checksum = 0;

    /* Retain native scalar outputs; convert only after stopping the timer. */
    if (bench_case->run == run_scalar_1x || bench_case->run == run_scalar_2x) {
        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            ec_point_t out[2];
            ec_point_51t converted[2];
            const uint64_t start = (uint64_t)cpucycles();

            for (int j = 0; j < inner_loops; j++) {
                for (unsigned lane = 0; lane < bench_case->lanes; lane++) {
                    xdbmul_precomputed(&out[lane], &in->P[lane], in->k[lane],
                                      &in->Q[lane], in->l[lane], &in->PmQ[lane],
                                      &in->PpQ[lane], &in->curve, XDBLMUL_BENCH_BITS);
                }
            }
            __asm__ volatile("" : : "m"(out) : "memory");
            const uint64_t elapsed = (uint64_t)cpucycles() - start;
            if (i < 0) {
                continue;
            }
            runs[i] = elapsed;
            for (unsigned lane = 0; lane < bench_case->lanes; lane++) {
                ec64to51(&converted[lane], &out[lane]);
            }
            checksum = mix_u64(checksum, checksum_ec51_array(converted, bench_case->lanes));
        }
        return checksum;
    }

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        ec_point_51t out[8] = { 0 };
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            bench_case->run(in, out);
        }

        __asm__ volatile("" : : "m"(out) : "memory");
        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        checksum = mix_u64(checksum, checksum_ec51_array(out, bench_case->lanes));
    }

    return checksum;
}

static double
median_per_call(uint64_t *runs, int outer_loops, int inner_loops)
{
    bench_samples(__func__, runs, outer_loops, inner_loops);
    qsort(runs, (size_t)outer_loops, sizeof(uint64_t), cmp_u64);
    return (double)runs[outer_loops / 2] / (double)inner_loops;
}

static double
average_per_call(const uint64_t *runs, int outer_loops, int inner_loops)
{
    uint64_t total = 0;

    for (int i = 0; i < outer_loops; i++) {
        total += runs[i];
    }

    return (double)total / ((double)outer_loops * (double)inner_loops);
}

int
main(int argc, char **argv)
{
    static const xdbmul_bench_case_t bench_cases[] = {
        { "scalar_xDBLMUL_1x", 1, run_scalar_1x },
        { "scalar_xDBLMUL_2x", 2, run_scalar_2x },
        { "xDBLMUL_1x_4x2x1w", 1, run_xdbmul1 },
        { "xDBLMUL_1x4x2x1w", 1, run_xdbmul1_1x4 },
        { "xDBLMUL_2x_4x2x1w", 2, run_xdbmul2 },
        { "xDBLMUL_2x4x1x1w", 2, run_xdbmul2_2x4 },
        { "xDBLMUL_4x_active1", 1, run_xdbmul4 },
        { "xDBLMUL_4x_active2", 2, run_xdbmul4 },
        { "xDBLMUL_4x1x2x1w", 4, run_xdbmul4 },
        { "xDBLMUL_4x2x1x1w", 4, run_xdbmul4_4x2 },
        { "xDBLMUL_6x_2+2+2", 6, run_xdbmul6_222 },
        { "xDBLMUL_6x_4+2", 6, run_xdbmul6_42 },
        { "vec_biscalar_7of8", 7, run_vec_biscalar_8x },
        { "vec_biscalar_8x1w", 8, run_vec_biscalar_8x },
        { "vec_biscalar_init8", 8, xdbmul_run_init8 },
        { "xDBLMUL_8x_2+2+2+2", 8, xdbmul_run_8x2222 },
    };
    enum { NUM_CASES = sizeof(bench_cases) / sizeof(bench_cases[0]) };

    int outer_loops = DEFAULT_OUTER_LOOPS;
    int inner_loops = DEFAULT_INNER_LOOPS;
    xdbmul_vector_input_t input;
    uint64_t runs[MAX_OUTER_LOOPS];

    if (argc > 1) {
        outer_loops = atoi(argv[1]);
    }
    if (argc > 2) {
        inner_loops = atoi(argv[2]);
    }
    if (outer_loops <= 0 || outer_loops > MAX_OUTER_LOOPS || inner_loops <= 0) {
        fprintf(stderr, "usage: %s [outer<=%d] [inner]\n", argv[0], MAX_OUTER_LOOPS);
        return 2;
    }

    prepare_input(&input);
    for (unsigned i = 0; i < NUM_CASES; i++) {
        if (!check_case(&input, &bench_cases[i])) {
            return 1;
        }
    }

    printf("xDBLMUL vector bench: fixture=general-A-nonzero, bits=%d\n", XDBLMUL_BENCH_BITS);
    printf("xDBLMUL_1x4x2x1w / xDBLMUL_2x4x1x1w: normalized inputs; "
           "recoding, packing and output included\n");
    printf("vec_biscalar_8x1w: projective P+Q precomputed; recoding/packing/loop/output included\n");
    printf("scalar_xDBLMUL: P+Q precomputed; recoding/init/loop/output included; conversion excluded\n");
    printf("outer=%d inner=%d units=%s\n", outer_loops, inner_loops, BENCH_UNITS);
    printf("  %-22s %5s %14s %14s %14s %14s %18s\n",
           "case", "lanes", "median_total", "avg_total", "median/pt", "avg/pt", "checksum");

    for (unsigned i = 0; i < NUM_CASES; i++) {
        const uint64_t checksum = bench_case(&input, &bench_cases[i],
                                             outer_loops, inner_loops, runs);
        const double median = median_per_call(runs, outer_loops, inner_loops);
        const double average = average_per_call(runs, outer_loops, inner_loops);

        printf("bench_samples case=%s inner=%d values=", bench_cases[i].name, inner_loops);
        for (int j = 0; j < outer_loops; j++) printf("%s%llu", j ? "," : "", (unsigned long long)runs[j]);
        putchar('\n');
        printf("  %-22s %5u %14.2f %14.2f %14.2f %14.2f   %016llx\n",
               bench_cases[i].name,
               bench_cases[i].lanes,
               median,
               average,
               median / (double)bench_cases[i].lanes,
               average / (double)bench_cases[i].lanes,
               (unsigned long long)checksum);
    }

    return 0;
}

#include <fpx.h>


enum {
    XDBLMUL_BENCH_SCALAR_WORDS = 7,
    XDBLMUL_BENCH_SCALAR_MAXBITS = 64 * XDBLMUL_BENCH_SCALAR_WORDS,
    XDBLMUL_BENCH_FP2_LANE0_MASK = 0xc0,
    XDBLMUL_BENCH_FP2_LANE1_MASK = 0x30,
    XDBLMUL_BENCH_FP2_LANE2_MASK = 0x0c,
    XDBLMUL_BENCH_FP2_LANE3_MASK = 0x03
};

static int
xdbmul_bench_fp2_51_is_zero_raw(const fp2_vec_t *a)
{
    uint64_t re0 = 0, im0 = 0, rep = 0, imp = 0;

    /* Carried components below 2p represent zero exactly as 0 or p. */
    for (int i = 0; i < FP51_LIMBS; i++) {
        re0 |= a->re[i]; im0 |= a->im[i];
        rep |= a->re[i] ^ P51[i]; imp |= a->im[i] ^ P51[i];
    }
    return (re0 == 0 || rep == 0) && (im0 == 0 || imp == 0);
}

static int
xdbmul_bench_ec_point_51_has_zero_coordinate(const ec_point_51t *P)
{
    return xdbmul_bench_fp2_51_is_zero_raw(&P->X) ||
           xdbmul_bench_fp2_51_is_zero_raw(&P->Z);
}

static void
xdbmul_bench_ec_point_51_set_infty(ec_point_51t *P)
{
    memcpy(P->X.re, ONE_51, sizeof(P->X.re));
    memset(P->X.im, 0, sizeof(P->X.im));
    P->Z = (fp2_vec_t){0};
}

static void
xdbmul_bench_ec_point_51_select_bit(ec_point_51t *R,
                                    const ec_point_51t *A,
                                    const ec_point_51t *B,
                                    unsigned bit)
{
    const uint32_t ctl = (uint32_t)0 - (uint32_t)(bit & 1u);

    fp2_vec_select(&R->X, &A->X, &B->X, ctl);
    fp2_vec_select(&R->Z, &A->Z, &B->Z, ctl);
}

static void
xdbmul_bench_fp2_51_cswap_bit(fp2_vec_t *A, fp2_vec_t *B, unsigned bit)
{
    const digit_t mask = (digit_t)0 - (digit_t)(bit & 1u);

    for (int i = 0; i < FP51_LIMBS; i++) {
        digit_t c = mask & (A->re[i] ^ B->re[i]);

        A->re[i] ^= c;
        B->re[i] ^= c;
        c = mask & (A->im[i] ^ B->im[i]);
        A->im[i] ^= c;
        B->im[i] ^= c;
    }
}

static void
xdbmul_bench_ec_point_51_cswap_bit(ec_point_51t *A, ec_point_51t *B, unsigned bit)
{
    xdbmul_bench_fp2_51_cswap_bit(&A->X, &B->X, bit);
    xdbmul_bench_fp2_51_cswap_bit(&A->Z, &B->Z, bit);
}

static void
xdbmul_bench_clear_tail_bits(digit_t scalar[XDBLMUL_BENCH_SCALAR_WORDS], unsigned kbits)
{
    const unsigned used_words = (kbits + 63u) / 64u;
    const unsigned top_bits = kbits - 64u * (used_words - 1u);
    const digit_t top_mask = (top_bits == 64u) ? ~(digit_t)0 : (((digit_t)1 << top_bits) - 1u);

    scalar[used_words - 1u] &= top_mask;
    for (unsigned w = used_words; w < XDBLMUL_BENCH_SCALAR_WORDS; w++) {
        scalar[w] = 0;
    }
}

static void
xdbmul_bench_sub_one(digit_t scalar[XDBLMUL_BENCH_SCALAR_WORDS], unsigned kbits)
{
    digit_t borrow = 1;

    for (unsigned w = 0; w < XDBLMUL_BENCH_SCALAR_WORDS; w++) {
        const digit_t x = scalar[w];

        scalar[w] = x - borrow;
        borrow &= (digit_t)(x == 0);
        if (!borrow) {
            break;
        }
    }
    xdbmul_bench_clear_tail_bits(scalar, kbits);
}

static void
xdbmul_bench_shiftr1(digit_t scalar[XDBLMUL_BENCH_SCALAR_WORDS])
{
    digit_t carry = 0;

    for (int w = XDBLMUL_BENCH_SCALAR_WORDS - 1; w >= 0; w--) {
        const digit_t x = scalar[w];

        scalar[w] = (x >> 1) | (carry << 63);
        carry = x & 1u;
    }
}

static void
xdbmul_bench_select_kbits1(ec_point_51t *S,
                           const ec_point_51t *P,
                           const digit_t k[XDBLMUL_BENCH_SCALAR_WORDS],
                           const ec_point_51t *Q,
                           const digit_t l[XDBLMUL_BENCH_SCALAR_WORDS],
                           const ec_point_51t *PmQ)
{
    const unsigned bitk = (unsigned)(k[0] & 1u);
    const unsigned bitl = (unsigned)(l[0] & 1u);
    ec_point_51t O;

    xdbmul_bench_ec_point_51_set_infty(&O);
    *S = O;
    xdbmul_bench_ec_point_51_select_bit(S, S, P, bitk);
    xdbmul_bench_ec_point_51_select_bit(S, S, Q, (bitk ^ 1u) & bitl);
    xdbmul_bench_ec_point_51_select_bit(S, S, PmQ, bitk & bitl);
}

static void
xdbmul_bench_recode_one(uint8_t r_table[2 * XDBLMUL_BENCH_SCALAR_MAXBITS],
                        uint8_t sigma[2],
                        uint8_t *k0,
                        uint8_t *l0,
                        const digit_t k[XDBLMUL_BENCH_SCALAR_WORDS],
                        const digit_t l[XDBLMUL_BENCH_SCALAR_WORDS],
                        unsigned kbits)
{
    digit_t k_t[XDBLMUL_BENCH_SCALAR_WORDS];
    digit_t l_t[XDBLMUL_BENCH_SCALAR_WORDS];
    uint8_t pre_sigma0 = 0;

    memcpy(k_t, k, sizeof(k_t));
    memcpy(l_t, l, sizeof(l_t));
    xdbmul_bench_clear_tail_bits(k_t, kbits);
    xdbmul_bench_clear_tail_bits(l_t, kbits);

    *k0 = (uint8_t)(k_t[0] & 1u);
    *l0 = (uint8_t)(l_t[0] & 1u);
    if (*k0 == 0 && *l0 == 1) {
        sigma[0] = 1;
        sigma[1] = 0;
    } else {
        sigma[0] = 0;
        sigma[1] = 1;
    }

    if (*k0 == 0) {
        xdbmul_bench_sub_one(k_t, kbits);
    }
    if (*l0 == 0) {
        xdbmul_bench_sub_one(l_t, kbits);
    }

    for (unsigned bit = 0; bit < kbits; bit++) {
        if ((sigma[0] ^ pre_sigma0) & 1u) {
            for (int w = 0; w < XDBLMUL_BENCH_SCALAR_WORDS; w++) {
                digit_t t = k_t[w];

                k_t[w] = l_t[w];
                l_t[w] = t;
            }
        }

        const uint8_t bs1_i = (uint8_t)(k_t[0] & 1u);
        const uint8_t bs2_i = (uint8_t)(l_t[0] & 1u);
        uint8_t bs1_ip1 = 0;
        uint8_t bs2_ip1 = 0;

        if (bit != kbits - 1u) {
            xdbmul_bench_shiftr1(k_t);
            xdbmul_bench_shiftr1(l_t);
            bs1_ip1 = (uint8_t)(k_t[0] & 1u);
            bs2_ip1 = (uint8_t)(l_t[0] & 1u);
        }

        r_table[2 * bit] = (uint8_t)(bs1_i ^ bs1_ip1);
        r_table[2 * bit + 1] = (uint8_t)(bs2_i ^ bs2_ip1);

        pre_sigma0 = sigma[0];
        if (r_table[2 * bit + 1]) {
            uint8_t t = sigma[0];

            sigma[0] = sigma[1];
            sigma[1] = t;
        }
    }
}

static void
xdbmul_bench_pair_sumdiff_4x2w(fp8_t *R, const fp8_t *A)
{
    fp8_t rev, sum, diff, diff_rev;

#if POKE_TEST_LEVEL == 5
    /* Raw 4p-by-4p products have re<2p, im<3p. The +4p difference
     * stays nonnegative and below 7p for the following S8. */

#endif
    for (int i = 0; i < FP51_LIMBS; i++) {
        rev.limb[i] = VPERM(A->limb[i], 0x4e);
    }
    mp_add8x1w(&sum, A, &rev);
#if POKE_TEST_LEVEL == 5
    mp_subadd8x1w(&diff, A, &rev, P51_X4);
#else
    mp_subadd8x1w(&diff, A, &rev, P51_X2);
#endif
    for (int i = 0; i < FP51_LIMBS; i++) {
        diff_rev.limb[i] = VPERM(diff.limb[i], 0x4e);
        R->limb[i] = VMBLEND(XDBLMUL_BENCH_FP2_LANE1_MASK | XDBLMUL_BENCH_FP2_LANE3_MASK,
                             sum.limb[i], diff_rev.limb[i]);
    }
}

static void
xdbmul_bench_xadd_pair_4x2x1w(ec_point_51t *R0,
                              ec_point_51t *R1,
                              const ec_point_51t *A0,
                              const ec_point_51t *B0,
                              const ec_point_51t *E0,
                              const ec_point_51t *A1,
                              const ec_point_51t *B1,
                              const ec_point_51t *E1)
{
    fp8_t ax, az, bx, bz, a_plus, a_minus, b_plus, b_minus;
    fp8_t uv_left, uv_right, uv, sq_in, sq, left, right, out;
    fp2_vec_t sx0, sz0, sx1, sz1;
#if POKE_TEST_LEVEL == 5

    /* Raw M4x4 -> +4p Hadamard -> S8 -> M2 returns <2p naturally:
     * the final imaginary numerator is <23.700p^2<pR. */
#endif

    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&ax)->limb[i] = VSET((&A0->X)->im[i], (&A0->X)->re[i],
                                      (&A0->X)->im[i], (&A0->X)->re[i],
                                      (&A1->X)->im[i], (&A1->X)->re[i],
                                      (&A1->X)->im[i], (&A1->X)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&az)->limb[i] = VSET((&A0->Z)->im[i], (&A0->Z)->re[i],
                                      (&A0->Z)->im[i], (&A0->Z)->re[i],
                                      (&A1->Z)->im[i], (&A1->Z)->re[i],
                                      (&A1->Z)->im[i], (&A1->Z)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&bx)->limb[i] = VSET((&B0->X)->im[i], (&B0->X)->re[i],
                                      (&B0->X)->im[i], (&B0->X)->re[i],
                                      (&B1->X)->im[i], (&B1->X)->re[i],
                                      (&B1->X)->im[i], (&B1->X)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&bz)->limb[i] = VSET((&B0->Z)->im[i], (&B0->Z)->re[i],
                                      (&B0->Z)->im[i], (&B0->Z)->re[i],
                                      (&B1->Z)->im[i], (&B1->Z)->re[i],
                                      (&B1->Z)->im[i], (&B1->Z)->re[i]);
        }
    }
    mp_add8x1w(&a_plus, &ax, &az);
    mp_subadd8x1w(&a_minus, &ax, &az, P51_X2);
    mp_add8x1w(&b_plus, &bx, &bz);
    mp_subadd8x1w(&b_minus, &bx, &bz, P51_X2);
    for (int i = 0; i < FP51_LIMBS; i++) {
        uv_left.limb[i] = VMBLEND(XDBLMUL_BENCH_FP2_LANE1_MASK | XDBLMUL_BENCH_FP2_LANE3_MASK,
                                  a_plus.limb[i], a_minus.limb[i]);
        uv_right.limb[i] = VMBLEND(XDBLMUL_BENCH_FP2_LANE0_MASK | XDBLMUL_BENCH_FP2_LANE2_MASK,
                                   b_plus.limb[i], b_minus.limb[i]);
    }
    fp2_mul_4x2x1w(&uv, &uv_left, &uv_right);

    xdbmul_bench_pair_sumdiff_4x2w(&sq_in, &uv);
    fp2_sqr_4x2x1w(&sq, &sq_in);

    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&sx0)->re, (&sq), re_lane);
        get_channel_8x1w((&sx0)->im, (&sq), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&sz0)->re, (&sq), re_lane);
        get_channel_8x1w((&sz0)->im, (&sq), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&sx1)->re, (&sq), re_lane);
        get_channel_8x1w((&sx1)->im, (&sq), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(3);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&sz1)->re, (&sq), re_lane);
        get_channel_8x1w((&sz1)->im, (&sq), im_lane);
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&left)->limb[i] = VSET((&E0->Z)->im[i], (&E0->Z)->re[i],
                                      (&E0->X)->im[i], (&E0->X)->re[i],
                                      (&E1->Z)->im[i], (&E1->Z)->re[i],
                                      (&E1->X)->im[i], (&E1->X)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&right)->limb[i] = VSET((&sx0)->im[i], (&sx0)->re[i],
                                      (&sz0)->im[i], (&sz0)->re[i],
                                      (&sx1)->im[i], (&sx1)->re[i],
                                      (&sz1)->im[i], (&sz1)->re[i]);
        }
    }
    fp2_mul_4x2x1w(&out, &left, &right);

    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&R0->X)->re, (&out), re_lane);
        get_channel_8x1w((&R0->X)->im, (&out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&R0->Z)->re, (&out), re_lane);
        get_channel_8x1w((&R0->Z)->im, (&out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&R1->X)->re, (&out), re_lane);
        get_channel_8x1w((&R1->X)->im, (&out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(3);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&R1->Z)->re, (&out), re_lane);
        get_channel_8x1w((&R1->Z)->im, (&out), im_lane);
    }
}

static void
xdbmul_bench_step_1x_4x2x1w(ec_point_51t T[3],
                            const ec_point_51t *D,
                            const ec_point_51t *A1,
                            const ec_point_51t *B1,
                            const ec_point_51t *E1,
                            const ec_point_51t *A2,
                            const ec_point_51t *B2,
                            const ec_point_51t *E2,
                            const fp2_vec_t *A24plus,
                            const fp2_vec_t *C24)
{
    fp8_t dbl_x, dbl_z, dbl_x_plus_z, dbl_x_minus_z, dbl_sq_in, dbl_sq;
    fp8_t ax, az, bx, bz, a_plus, a_minus, b_plus, b_minus;
    fp8_t uv_left, uv_right, uv, add_sq_in, add_sq;
    fp8_t m1_left, m1_right, m1_out;
    fp8_t m2_left, m2_right, m2_out;
    fp2_vec_t dbl_aa, dbl_bb, dbl_e, dbl_z0, dbl_t, dbl_t_z0;
    fp2_vec_t add1_sx, add1_sz, add2_sx, add2_sz;
    fp8_t dbl_sub_a, dbl_sub_b, dbl_sub_r, dbl_add_a, dbl_add_b, dbl_add_r;

#if POKE_TEST_LEVEL == 5
    /* Addition slots use S8 times <2p and return <2p. For doubling,
     * u=C24*b and v=A24*d have im<(1+8/rho)p and <(1+16/rho)p;
     * (u+v)*d has imaginary numerator <(24+96/rho)p^2<pR. */

#endif
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&dbl_x)->limb[i] = VSET((&D->X)->im[i], (&D->X)->re[i],
                                      (&D->X)->im[i], (&D->X)->re[i],
                                      (&D->X)->im[i], (&D->X)->re[i],
                                      (&D->X)->im[i], (&D->X)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&dbl_z)->limb[i] = VSET((&D->Z)->im[i], (&D->Z)->re[i],
                                      (&D->Z)->im[i], (&D->Z)->re[i],
                                      (&D->Z)->im[i], (&D->Z)->re[i],
                                      (&D->Z)->im[i], (&D->Z)->re[i]);
        }
    }
    mp_add8x1w(&dbl_x_plus_z, &dbl_x, &dbl_z);
    mp_subadd8x1w(&dbl_x_minus_z, &dbl_x, &dbl_z, P51_X2);
    for (int i = 0; i < FP51_LIMBS; i++) {
        dbl_sq_in.limb[i] =
            VMBLEND(XDBLMUL_BENCH_FP2_LANE1_MASK | XDBLMUL_BENCH_FP2_LANE3_MASK,
                    dbl_x_plus_z.limb[i], dbl_x_minus_z.limb[i]);
    }
#if POKE_TEST_LEVEL == 5
    fp2_sqr4p_4x2x1w(&dbl_sq, &dbl_sq_in);
    /* S4<3p; the next +2p difference needs a single contraction. */
    fp_condsub_8x1w(&dbl_sq, &dbl_sq, P51_X2);
#else
    fp2_sqr_4x2x1w(&dbl_sq, &dbl_sq_in);
#endif
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&dbl_aa)->re, (&dbl_sq), re_lane);
        get_channel_8x1w((&dbl_aa)->im, (&dbl_sq), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&dbl_bb)->re, (&dbl_sq), re_lane);
        get_channel_8x1w((&dbl_bb)->im, (&dbl_sq), im_lane);
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&dbl_sub_a)->limb[i] = VSET((&dbl_aa)->im[i], (&dbl_aa)->re[i],
                                      (&dbl_aa)->im[i], (&dbl_aa)->re[i],
                                      (&dbl_aa)->im[i], (&dbl_aa)->re[i],
                                      (&dbl_aa)->im[i], (&dbl_aa)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&dbl_sub_b)->limb[i] = VSET((&dbl_bb)->im[i], (&dbl_bb)->re[i],
                                      (&dbl_bb)->im[i], (&dbl_bb)->re[i],
                                      (&dbl_bb)->im[i], (&dbl_bb)->re[i],
                                      (&dbl_bb)->im[i], (&dbl_bb)->re[i]);
        }
    }
    mp_subadd8x1w(&dbl_sub_r, &dbl_sub_a, &dbl_sub_b, P51_X2);
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&dbl_e)->re, (&dbl_sub_r), re_lane);
        get_channel_8x1w((&dbl_e)->im, (&dbl_sub_r), im_lane);
    }

    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&ax)->limb[i] = VSET((&A1->X)->im[i], (&A1->X)->re[i],
                                      (&A1->X)->im[i], (&A1->X)->re[i],
                                      (&A2->X)->im[i], (&A2->X)->re[i],
                                      (&A2->X)->im[i], (&A2->X)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&az)->limb[i] = VSET((&A1->Z)->im[i], (&A1->Z)->re[i],
                                      (&A1->Z)->im[i], (&A1->Z)->re[i],
                                      (&A2->Z)->im[i], (&A2->Z)->re[i],
                                      (&A2->Z)->im[i], (&A2->Z)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&bx)->limb[i] = VSET((&B1->X)->im[i], (&B1->X)->re[i],
                                      (&B1->X)->im[i], (&B1->X)->re[i],
                                      (&B2->X)->im[i], (&B2->X)->re[i],
                                      (&B2->X)->im[i], (&B2->X)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&bz)->limb[i] = VSET((&B1->Z)->im[i], (&B1->Z)->re[i],
                                      (&B1->Z)->im[i], (&B1->Z)->re[i],
                                      (&B2->Z)->im[i], (&B2->Z)->re[i],
                                      (&B2->Z)->im[i], (&B2->Z)->re[i]);
        }
    }
    mp_add8x1w(&a_plus, &ax, &az);
    mp_subadd8x1w(&a_minus, &ax, &az, P51_X2);
    mp_add8x1w(&b_plus, &bx, &bz);
    mp_subadd8x1w(&b_minus, &bx, &bz, P51_X2);
    for (int i = 0; i < FP51_LIMBS; i++) {
        uv_left.limb[i] = VMBLEND(XDBLMUL_BENCH_FP2_LANE1_MASK | XDBLMUL_BENCH_FP2_LANE3_MASK,
                                  a_plus.limb[i], a_minus.limb[i]);
        uv_right.limb[i] = VMBLEND(XDBLMUL_BENCH_FP2_LANE0_MASK | XDBLMUL_BENCH_FP2_LANE2_MASK,
                                   b_plus.limb[i], b_minus.limb[i]);
    }
    fp2_mul_4x2x1w(&uv, &uv_left, &uv_right);
    xdbmul_bench_pair_sumdiff_4x2w(&add_sq_in, &uv);
    fp2_sqr_4x2x1w(&add_sq, &add_sq_in);
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&add1_sx)->re, (&add_sq), re_lane);
        get_channel_8x1w((&add1_sx)->im, (&add_sq), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&add1_sz)->re, (&add_sq), re_lane);
        get_channel_8x1w((&add1_sz)->im, (&add_sq), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&add2_sx)->re, (&add_sq), re_lane);
        get_channel_8x1w((&add2_sx)->im, (&add_sq), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(3);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&add2_sz)->re, (&add_sq), re_lane);
        get_channel_8x1w((&add2_sz)->im, (&add_sq), im_lane);
    }

    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&m1_left)->limb[i] = VSET((C24)->im[i], (C24)->re[i],
                                      (A24plus)->im[i], (A24plus)->re[i],
                                      (&E1->Z)->im[i], (&E1->Z)->re[i],
                                      (&E1->X)->im[i], (&E1->X)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&m1_right)->limb[i] = VSET((&dbl_bb)->im[i], (&dbl_bb)->re[i],
                                      (&dbl_e)->im[i], (&dbl_e)->re[i],
                                      (&add1_sx)->im[i], (&add1_sx)->re[i],
                                      (&add1_sz)->im[i], (&add1_sz)->re[i]);
        }
    }
    fp2_mul_4x2x1w(&m1_out, &m1_left, &m1_right);
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&dbl_z0)->re, (&m1_out), re_lane);
        get_channel_8x1w((&dbl_z0)->im, (&m1_out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&dbl_t)->re, (&m1_out), re_lane);
        get_channel_8x1w((&dbl_t)->im, (&m1_out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&T[1].X)->re, (&m1_out), re_lane);
        get_channel_8x1w((&T[1].X)->im, (&m1_out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(3);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&T[1].Z)->re, (&m1_out), re_lane);
        get_channel_8x1w((&T[1].Z)->im, (&m1_out), im_lane);
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&dbl_add_a)->limb[i] = VSET((&dbl_t)->im[i], (&dbl_t)->re[i],
                                      (&dbl_t)->im[i], (&dbl_t)->re[i],
                                      (&dbl_t)->im[i], (&dbl_t)->re[i],
                                      (&dbl_t)->im[i], (&dbl_t)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&dbl_add_b)->limb[i] = VSET((&dbl_z0)->im[i], (&dbl_z0)->re[i],
                                      (&dbl_z0)->im[i], (&dbl_z0)->re[i],
                                      (&dbl_z0)->im[i], (&dbl_z0)->re[i],
                                      (&dbl_z0)->im[i], (&dbl_z0)->re[i]);
        }
    }
    mp_add8x1w(&dbl_add_r, &dbl_add_a, &dbl_add_b);
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&dbl_t_z0)->re, (&dbl_add_r), re_lane);
        get_channel_8x1w((&dbl_t_z0)->im, (&dbl_add_r), im_lane);
    }

    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&m2_left)->limb[i] = VSET((&dbl_aa)->im[i], (&dbl_aa)->re[i],
                                      (&dbl_t_z0)->im[i], (&dbl_t_z0)->re[i],
                                      (&E2->Z)->im[i], (&E2->Z)->re[i],
                                      (&E2->X)->im[i], (&E2->X)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&m2_right)->limb[i] = VSET((&dbl_z0)->im[i], (&dbl_z0)->re[i],
                                      (&dbl_e)->im[i], (&dbl_e)->re[i],
                                      (&add2_sx)->im[i], (&add2_sx)->re[i],
                                      (&add2_sz)->im[i], (&add2_sz)->re[i]);
        }
    }
    fp2_mul_4x2x1w(&m2_out, &m2_left, &m2_right);
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&T[0].X)->re, (&m2_out), re_lane);
        get_channel_8x1w((&T[0].X)->im, (&m2_out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&T[0].Z)->re, (&m2_out), re_lane);
        get_channel_8x1w((&T[0].Z)->im, (&m2_out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&T[2].X)->re, (&m2_out), re_lane);
        get_channel_8x1w((&T[2].X)->im, (&m2_out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(3);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&T[2].Z)->re, (&m2_out), re_lane);
        get_channel_8x1w((&T[2].Z)->im, (&m2_out), im_lane);
    }
}

static void
xdbmul_bench_step_2x_4x2x1w(ec_point_51t T[2][3],
                            const ec_point_51t D[2],
                            const ec_point_51t A0[2],
                            const ec_point_51t B0[2],
                            const ec_point_51t E0[2],
                            const ec_point_51t A1[2],
                            const ec_point_51t B1[2],
                            const ec_point_51t E1[2],
                            const fp2_vec_t A24plus[2],
                            const fp2_vec_t C24[2])
{
    fp8_t dbl_x, dbl_z, dbl_x_plus_z, dbl_x_minus_z, dbl_sq_in, dbl_sq;
    fp8_t m0_left, m0_right, m0_out;
    fp8_t ax, az, bx, bz, a_plus, a_minus, b_plus, b_minus;
    fp8_t uv_left, uv_right;
    fp8_t uv0, sq0_in, sq0;
    fp8_t uv1, sq1_in, sq1;
    fp8_t m3_left, m3_right, m3_out;
    fp8_t m4_left, m4_right, m4_out;
    fp8_t m5_left, m5_right, m5_out;
    fp8_t dbl_sub_a, dbl_sub_b, dbl_sub_r, dbl_add_a, dbl_add_b, dbl_add_r;
#if POKE_TEST_LEVEL == 5

    /* Addition slots use S8 times <2p and return <2p. For doubling,
     * u=C24*b and v=A24*d have im<(1+8/rho)p and <(1+16/rho)p;
     * (u+v)*d has imaginary numerator <(24+96/rho)p^2<pR. */
#endif
    fp2_vec_t dbl_aa[2], dbl_bb[2], dbl_e[2], dbl_z0[2], dbl_t[2], dbl_t_z0[2];
    fp2_vec_t add0_sx[2], add0_sz[2], add1_sx[2], add1_sz[2];

    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&dbl_x)->limb[i] = VSET((&D[0].X)->im[i], (&D[0].X)->re[i],
                                      (&D[0].X)->im[i], (&D[0].X)->re[i],
                                      (&D[1].X)->im[i], (&D[1].X)->re[i],
                                      (&D[1].X)->im[i], (&D[1].X)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&dbl_z)->limb[i] = VSET((&D[0].Z)->im[i], (&D[0].Z)->re[i],
                                      (&D[0].Z)->im[i], (&D[0].Z)->re[i],
                                      (&D[1].Z)->im[i], (&D[1].Z)->re[i],
                                      (&D[1].Z)->im[i], (&D[1].Z)->re[i]);
        }
    }
    mp_add8x1w(&dbl_x_plus_z, &dbl_x, &dbl_z);
    mp_subadd8x1w(&dbl_x_minus_z, &dbl_x, &dbl_z, P51_X2);
    for (int i = 0; i < FP51_LIMBS; i++) {
        dbl_sq_in.limb[i] =
            VMBLEND(XDBLMUL_BENCH_FP2_LANE1_MASK | XDBLMUL_BENCH_FP2_LANE3_MASK,
                    dbl_x_plus_z.limb[i], dbl_x_minus_z.limb[i]);
    }
#if POKE_TEST_LEVEL == 5
    fp2_sqr4p_4x2x1w(&dbl_sq, &dbl_sq_in);
    /* S4<3p; the next +2p difference needs a single contraction. */
    fp_condsub_8x1w(&dbl_sq, &dbl_sq, P51_X2);
#else
    fp2_sqr_4x2x1w(&dbl_sq, &dbl_sq_in);
#endif
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&dbl_aa[0])->re, (&dbl_sq), re_lane);
        get_channel_8x1w((&dbl_aa[0])->im, (&dbl_sq), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&dbl_bb[0])->re, (&dbl_sq), re_lane);
        get_channel_8x1w((&dbl_bb[0])->im, (&dbl_sq), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&dbl_aa[1])->re, (&dbl_sq), re_lane);
        get_channel_8x1w((&dbl_aa[1])->im, (&dbl_sq), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(3);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&dbl_bb[1])->re, (&dbl_sq), re_lane);
        get_channel_8x1w((&dbl_bb[1])->im, (&dbl_sq), im_lane);
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&dbl_sub_a)->limb[i] = VSET((&dbl_aa[0])->im[i], (&dbl_aa[0])->re[i],
                                      (&dbl_aa[0])->im[i], (&dbl_aa[0])->re[i],
                                      (&dbl_aa[1])->im[i], (&dbl_aa[1])->re[i],
                                      (&dbl_aa[1])->im[i], (&dbl_aa[1])->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&dbl_sub_b)->limb[i] = VSET((&dbl_bb[0])->im[i], (&dbl_bb[0])->re[i],
                                      (&dbl_bb[0])->im[i], (&dbl_bb[0])->re[i],
                                      (&dbl_bb[1])->im[i], (&dbl_bb[1])->re[i],
                                      (&dbl_bb[1])->im[i], (&dbl_bb[1])->re[i]);
        }
    }
    mp_subadd8x1w(&dbl_sub_r, &dbl_sub_a, &dbl_sub_b, P51_X2);
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&dbl_e[0])->re, (&dbl_sub_r), re_lane);
        get_channel_8x1w((&dbl_e[0])->im, (&dbl_sub_r), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&dbl_e[1])->re, (&dbl_sub_r), re_lane);
        get_channel_8x1w((&dbl_e[1])->im, (&dbl_sub_r), im_lane);
    }

    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&m0_left)->limb[i] = VSET((&C24[0])->im[i], (&C24[0])->re[i],
                                      (&A24plus[0])->im[i], (&A24plus[0])->re[i],
                                      (&C24[1])->im[i], (&C24[1])->re[i],
                                      (&A24plus[1])->im[i], (&A24plus[1])->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&m0_right)->limb[i] = VSET((&dbl_bb[0])->im[i], (&dbl_bb[0])->re[i],
                                      (&dbl_e[0])->im[i], (&dbl_e[0])->re[i],
                                      (&dbl_bb[1])->im[i], (&dbl_bb[1])->re[i],
                                      (&dbl_e[1])->im[i], (&dbl_e[1])->re[i]);
        }
    }
    fp2_mul_4x2x1w(&m0_out, &m0_left, &m0_right);
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&dbl_z0[0])->re, (&m0_out), re_lane);
        get_channel_8x1w((&dbl_z0[0])->im, (&m0_out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&dbl_t[0])->re, (&m0_out), re_lane);
        get_channel_8x1w((&dbl_t[0])->im, (&m0_out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&dbl_z0[1])->re, (&m0_out), re_lane);
        get_channel_8x1w((&dbl_z0[1])->im, (&m0_out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(3);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&dbl_t[1])->re, (&m0_out), re_lane);
        get_channel_8x1w((&dbl_t[1])->im, (&m0_out), im_lane);
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&dbl_add_a)->limb[i] = VSET((&dbl_t[0])->im[i], (&dbl_t[0])->re[i],
                                      (&dbl_t[0])->im[i], (&dbl_t[0])->re[i],
                                      (&dbl_t[1])->im[i], (&dbl_t[1])->re[i],
                                      (&dbl_t[1])->im[i], (&dbl_t[1])->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&dbl_add_b)->limb[i] = VSET((&dbl_z0[0])->im[i], (&dbl_z0[0])->re[i],
                                      (&dbl_z0[0])->im[i], (&dbl_z0[0])->re[i],
                                      (&dbl_z0[1])->im[i], (&dbl_z0[1])->re[i],
                                      (&dbl_z0[1])->im[i], (&dbl_z0[1])->re[i]);
        }
    }
    mp_add8x1w(&dbl_add_r, &dbl_add_a, &dbl_add_b);
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&dbl_t_z0[0])->re, (&dbl_add_r), re_lane);
        get_channel_8x1w((&dbl_t_z0[0])->im, (&dbl_add_r), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&dbl_t_z0[1])->re, (&dbl_add_r), re_lane);
        get_channel_8x1w((&dbl_t_z0[1])->im, (&dbl_add_r), im_lane);
    }

    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&ax)->limb[i] = VSET((&A0[0].X)->im[i], (&A0[0].X)->re[i],
                                      (&A0[0].X)->im[i], (&A0[0].X)->re[i],
                                      (&A1[0].X)->im[i], (&A1[0].X)->re[i],
                                      (&A1[0].X)->im[i], (&A1[0].X)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&az)->limb[i] = VSET((&A0[0].Z)->im[i], (&A0[0].Z)->re[i],
                                      (&A0[0].Z)->im[i], (&A0[0].Z)->re[i],
                                      (&A1[0].Z)->im[i], (&A1[0].Z)->re[i],
                                      (&A1[0].Z)->im[i], (&A1[0].Z)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&bx)->limb[i] = VSET((&B0[0].X)->im[i], (&B0[0].X)->re[i],
                                      (&B0[0].X)->im[i], (&B0[0].X)->re[i],
                                      (&B1[0].X)->im[i], (&B1[0].X)->re[i],
                                      (&B1[0].X)->im[i], (&B1[0].X)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&bz)->limb[i] = VSET((&B0[0].Z)->im[i], (&B0[0].Z)->re[i],
                                      (&B0[0].Z)->im[i], (&B0[0].Z)->re[i],
                                      (&B1[0].Z)->im[i], (&B1[0].Z)->re[i],
                                      (&B1[0].Z)->im[i], (&B1[0].Z)->re[i]);
        }
    }
    mp_add8x1w(&a_plus, &ax, &az);
    mp_subadd8x1w(&a_minus, &ax, &az, P51_X2);
    mp_add8x1w(&b_plus, &bx, &bz);
    mp_subadd8x1w(&b_minus, &bx, &bz, P51_X2);
    for (int i = 0; i < FP51_LIMBS; i++) {
        uv_left.limb[i] = VMBLEND(XDBLMUL_BENCH_FP2_LANE1_MASK | XDBLMUL_BENCH_FP2_LANE3_MASK,
                                  a_plus.limb[i], a_minus.limb[i]);
        uv_right.limb[i] = VMBLEND(XDBLMUL_BENCH_FP2_LANE0_MASK | XDBLMUL_BENCH_FP2_LANE2_MASK,
                                   b_plus.limb[i], b_minus.limb[i]);
    }
    fp2_mul_4x2x1w(&uv0, &uv_left, &uv_right);
    xdbmul_bench_pair_sumdiff_4x2w(&sq0_in, &uv0);
    fp2_sqr_4x2x1w(&sq0, &sq0_in);
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&add0_sx[0])->re, (&sq0), re_lane);
        get_channel_8x1w((&add0_sx[0])->im, (&sq0), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&add0_sz[0])->re, (&sq0), re_lane);
        get_channel_8x1w((&add0_sz[0])->im, (&sq0), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&add1_sx[0])->re, (&sq0), re_lane);
        get_channel_8x1w((&add1_sx[0])->im, (&sq0), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(3);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&add1_sz[0])->re, (&sq0), re_lane);
        get_channel_8x1w((&add1_sz[0])->im, (&sq0), im_lane);
    }

    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&ax)->limb[i] = VSET((&A0[1].X)->im[i], (&A0[1].X)->re[i],
                                      (&A0[1].X)->im[i], (&A0[1].X)->re[i],
                                      (&A1[1].X)->im[i], (&A1[1].X)->re[i],
                                      (&A1[1].X)->im[i], (&A1[1].X)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&az)->limb[i] = VSET((&A0[1].Z)->im[i], (&A0[1].Z)->re[i],
                                      (&A0[1].Z)->im[i], (&A0[1].Z)->re[i],
                                      (&A1[1].Z)->im[i], (&A1[1].Z)->re[i],
                                      (&A1[1].Z)->im[i], (&A1[1].Z)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&bx)->limb[i] = VSET((&B0[1].X)->im[i], (&B0[1].X)->re[i],
                                      (&B0[1].X)->im[i], (&B0[1].X)->re[i],
                                      (&B1[1].X)->im[i], (&B1[1].X)->re[i],
                                      (&B1[1].X)->im[i], (&B1[1].X)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&bz)->limb[i] = VSET((&B0[1].Z)->im[i], (&B0[1].Z)->re[i],
                                      (&B0[1].Z)->im[i], (&B0[1].Z)->re[i],
                                      (&B1[1].Z)->im[i], (&B1[1].Z)->re[i],
                                      (&B1[1].Z)->im[i], (&B1[1].Z)->re[i]);
        }
    }
    mp_add8x1w(&a_plus, &ax, &az);
    mp_subadd8x1w(&a_minus, &ax, &az, P51_X2);
    mp_add8x1w(&b_plus, &bx, &bz);
    mp_subadd8x1w(&b_minus, &bx, &bz, P51_X2);
    for (int i = 0; i < FP51_LIMBS; i++) {
        uv_left.limb[i] = VMBLEND(XDBLMUL_BENCH_FP2_LANE1_MASK | XDBLMUL_BENCH_FP2_LANE3_MASK,
                                  a_plus.limb[i], a_minus.limb[i]);
        uv_right.limb[i] = VMBLEND(XDBLMUL_BENCH_FP2_LANE0_MASK | XDBLMUL_BENCH_FP2_LANE2_MASK,
                                   b_plus.limb[i], b_minus.limb[i]);
    }
    fp2_mul_4x2x1w(&uv1, &uv_left, &uv_right);
    xdbmul_bench_pair_sumdiff_4x2w(&sq1_in, &uv1);
    fp2_sqr_4x2x1w(&sq1, &sq1_in);
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&add0_sx[1])->re, (&sq1), re_lane);
        get_channel_8x1w((&add0_sx[1])->im, (&sq1), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&add0_sz[1])->re, (&sq1), re_lane);
        get_channel_8x1w((&add0_sz[1])->im, (&sq1), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&add1_sx[1])->re, (&sq1), re_lane);
        get_channel_8x1w((&add1_sx[1])->im, (&sq1), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(3);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&add1_sz[1])->re, (&sq1), re_lane);
        get_channel_8x1w((&add1_sz[1])->im, (&sq1), im_lane);
    }

    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&m3_left)->limb[i] = VSET((&dbl_aa[0])->im[i], (&dbl_aa[0])->re[i],
                                      (&dbl_t_z0[0])->im[i], (&dbl_t_z0[0])->re[i],
                                      (&dbl_aa[1])->im[i], (&dbl_aa[1])->re[i],
                                      (&dbl_t_z0[1])->im[i], (&dbl_t_z0[1])->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&m3_right)->limb[i] = VSET((&dbl_z0[0])->im[i], (&dbl_z0[0])->re[i],
                                      (&dbl_e[0])->im[i], (&dbl_e[0])->re[i],
                                      (&dbl_z0[1])->im[i], (&dbl_z0[1])->re[i],
                                      (&dbl_e[1])->im[i], (&dbl_e[1])->re[i]);
        }
    }
    fp2_mul_4x2x1w(&m3_out, &m3_left, &m3_right);
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&T[0][0].X)->re, (&m3_out), re_lane);
        get_channel_8x1w((&T[0][0].X)->im, (&m3_out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&T[0][0].Z)->re, (&m3_out), re_lane);
        get_channel_8x1w((&T[0][0].Z)->im, (&m3_out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&T[1][0].X)->re, (&m3_out), re_lane);
        get_channel_8x1w((&T[1][0].X)->im, (&m3_out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(3);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&T[1][0].Z)->re, (&m3_out), re_lane);
        get_channel_8x1w((&T[1][0].Z)->im, (&m3_out), im_lane);
    }

    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&m4_left)->limb[i] = VSET((&E0[0].Z)->im[i], (&E0[0].Z)->re[i],
                                      (&E0[0].X)->im[i], (&E0[0].X)->re[i],
                                      (&E1[0].Z)->im[i], (&E1[0].Z)->re[i],
                                      (&E1[0].X)->im[i], (&E1[0].X)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&m4_right)->limb[i] = VSET((&add0_sx[0])->im[i], (&add0_sx[0])->re[i],
                                      (&add0_sz[0])->im[i], (&add0_sz[0])->re[i],
                                      (&add1_sx[0])->im[i], (&add1_sx[0])->re[i],
                                      (&add1_sz[0])->im[i], (&add1_sz[0])->re[i]);
        }
    }
    fp2_mul_4x2x1w(&m4_out, &m4_left, &m4_right);
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&T[0][1].X)->re, (&m4_out), re_lane);
        get_channel_8x1w((&T[0][1].X)->im, (&m4_out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&T[0][1].Z)->re, (&m4_out), re_lane);
        get_channel_8x1w((&T[0][1].Z)->im, (&m4_out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&T[0][2].X)->re, (&m4_out), re_lane);
        get_channel_8x1w((&T[0][2].X)->im, (&m4_out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(3);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&T[0][2].Z)->re, (&m4_out), re_lane);
        get_channel_8x1w((&T[0][2].Z)->im, (&m4_out), im_lane);
    }

    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&m5_left)->limb[i] = VSET((&E0[1].Z)->im[i], (&E0[1].Z)->re[i],
                                      (&E0[1].X)->im[i], (&E0[1].X)->re[i],
                                      (&E1[1].Z)->im[i], (&E1[1].Z)->re[i],
                                      (&E1[1].X)->im[i], (&E1[1].X)->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&m5_right)->limb[i] = VSET((&add0_sx[1])->im[i], (&add0_sx[1])->re[i],
                                      (&add0_sz[1])->im[i], (&add0_sz[1])->re[i],
                                      (&add1_sx[1])->im[i], (&add1_sx[1])->re[i],
                                      (&add1_sz[1])->im[i], (&add1_sz[1])->re[i]);
        }
    }
    fp2_mul_4x2x1w(&m5_out, &m5_left, &m5_right);
    {
        const int re_lane = 6 - 2 * (int)(0);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&T[1][1].X)->re, (&m5_out), re_lane);
        get_channel_8x1w((&T[1][1].X)->im, (&m5_out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(1);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&T[1][1].Z)->re, (&m5_out), re_lane);
        get_channel_8x1w((&T[1][1].Z)->im, (&m5_out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(2);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&T[1][2].X)->re, (&m5_out), re_lane);
        get_channel_8x1w((&T[1][2].X)->im, (&m5_out), im_lane);
    }
    {
        const int re_lane = 6 - 2 * (int)(3);
        const int im_lane = re_lane + 1;
        get_channel_8x1w((&T[1][2].Z)->re, (&m5_out), re_lane);
        get_channel_8x1w((&T[1][2].Z)->im, (&m5_out), im_lane);
    }
}

int
xdbmul_bench_1x_4x2x1w(ec_point_51t *S,
                       const ec_point_51t *P,
                       const digit_t k[XDBLMUL_BENCH_SCALAR_WORDS],
                       const ec_point_51t *Q,
                       const digit_t l[XDBLMUL_BENCH_SCALAR_WORDS],
                       const ec_point_51t *PmQ,
                       unsigned kbits,
                       const fp2_vec_t *A24plus,
                       const fp2_vec_t *C24)
{
    uint8_t r_table[2 * XDBLMUL_BENCH_SCALAR_MAXBITS] = { 0 };
    uint8_t sigma[2] = { 0 };
    uint8_t k0 = 0;
    uint8_t l0 = 0;
    ec_point_51t R[3], T[3];
    ec_point_51t DIFF1a, DIFF1b, DIFF2a, DIFF2b;

    if (kbits > XDBLMUL_BENCH_SCALAR_MAXBITS) {
        kbits = XDBLMUL_BENCH_SCALAR_MAXBITS;
    }
    if (kbits == 0) {
        xdbmul_bench_ec_point_51_set_infty(S);
        return 1;
    }
    if (kbits == 1) {
        if (xdbmul_bench_fp2_51_is_zero_raw(&PmQ->Z)) {
            return 0;
        }
        xdbmul_bench_select_kbits1(S, P, k, Q, l, PmQ);
        return 1;
    }
    if (xdbmul_bench_ec_point_51_has_zero_coordinate(P) ||
        xdbmul_bench_ec_point_51_has_zero_coordinate(Q) ||
        xdbmul_bench_ec_point_51_has_zero_coordinate(PmQ)) {
        return 0;
    }

    xdbmul_bench_recode_one(r_table, sigma, &k0, &l0, k, l, kbits);
    xdbmul_bench_ec_point_51_set_infty(&R[0]);
    xdbmul_bench_ec_point_51_select_bit(&R[1], P, Q, sigma[0]);
    xdbmul_bench_ec_point_51_select_bit(&R[2], Q, P, sigma[0]);
    DIFF1a = R[1];
    DIFF1b = R[2];
    xdbmul_bench_xadd_pair_4x2x1w(&R[2], &T[0], &R[2], &R[1], PmQ,
                                  &R[2], &R[1], PmQ);
    if (xdbmul_bench_ec_point_51_has_zero_coordinate(&R[2])) {
        return 0;
    }
    DIFF2a = R[2];
    DIFF2b = *PmQ;

    for (int bit_index = (int)kbits - 1; bit_index >= 0; bit_index--) {
        const uint8_t r0 = r_table[2 * (unsigned)bit_index];
        const uint8_t r1 = r_table[2 * (unsigned)bit_index + 1];
        const uint8_t h = (uint8_t)(r0 + r1);
        ec_point_51t D, A1, B1;

        xdbmul_bench_ec_point_51_select_bit(&D, &R[0], &R[1], h & 1u);
        xdbmul_bench_ec_point_51_select_bit(&D, &D, &R[2], h >> 1);
        xdbmul_bench_ec_point_51_select_bit(&A1, &R[0], &R[1], r1);
        xdbmul_bench_ec_point_51_select_bit(&B1, &R[1], &R[2], r1);
        xdbmul_bench_ec_point_51_cswap_bit(&DIFF1a, &DIFF1b, r1);

        xdbmul_bench_step_1x_4x2x1w(T, &D, &A1, &B1, &DIFF1a,
                                    &R[0], &R[2], &DIFF2a, A24plus, C24);
        xdbmul_bench_ec_point_51_cswap_bit(&DIFF2a, &DIFF2b, h & 1u);
        R[0] = T[0];
        R[1] = T[1];
        R[2] = T[2];
    }

    *S = R[1];
    xdbmul_bench_ec_point_51_select_bit(S, S, &R[0],
                                        (unsigned)((k0 ^ 1u) & (l0 ^ 1u)));
    xdbmul_bench_ec_point_51_select_bit(S, S, &R[2], (unsigned)(k0 & l0));
    return 1;
}

int
xdbmul_bench_2x_4x2x1w(ec_point_51t S[2],
                       const ec_point_51t P[2],
#if POKE_TEST_LEVEL == 1
                       const digit_t k[2][XDBLMUL_BENCH_SCALAR_WORDS],
                       const ec_point_51t Q[2],
                       const digit_t l[2][XDBLMUL_BENCH_SCALAR_WORDS],
#else
                       const digit_t k[2][NWORDS_ORDER],
                       const ec_point_51t Q[2],
                       const digit_t l[2][NWORDS_ORDER],
#endif
                       const ec_point_51t PmQ[2],
                       const unsigned kbits[2],
                       const fp2_vec_t A24plus[2],
                       const fp2_vec_t C24[2])
{
    uint8_t r_table[2][2 * XDBLMUL_BENCH_SCALAR_MAXBITS] = {{ 0 }};
    uint8_t sigma[2][2] = {{ 0 }};
    uint8_t k0[2] = { 0 };
    uint8_t l0[2] = { 0 };
    ec_point_51t R[2][3], T[2][3];
    ec_point_51t DIFF1a[2], DIFF1b[2], DIFF2a[2], DIFF2b[2];
    unsigned bits = kbits[0];

    if (bits > XDBLMUL_BENCH_SCALAR_MAXBITS) {
        bits = XDBLMUL_BENCH_SCALAR_MAXBITS;
    }
    if (kbits[0] != kbits[1]) {
        const int ok0 = xdbmul_bench_1x_4x2x1w(&S[0], &P[0], k[0], &Q[0], l[0],
                                               &PmQ[0], kbits[0], &A24plus[0], &C24[0]);
        const int ok1 = xdbmul_bench_1x_4x2x1w(&S[1], &P[1], k[1], &Q[1], l[1],
                                               &PmQ[1], kbits[1], &A24plus[1], &C24[1]);
        return ok0 & ok1;
    }
    if (bits == 0) {
        xdbmul_bench_ec_point_51_set_infty(&S[0]);
        xdbmul_bench_ec_point_51_set_infty(&S[1]);
        return 1;
    }
    if (bits == 1) {
        for (int lane = 0; lane < 2; lane++) {
            if (xdbmul_bench_fp2_51_is_zero_raw(&PmQ[lane].Z)) {
                return 0;
            }
            xdbmul_bench_select_kbits1(&S[lane], &P[lane], k[lane], &Q[lane],
                                       l[lane], &PmQ[lane]);
        }
        return 1;
    }
    for (int lane = 0; lane < 2; lane++) {
        if (xdbmul_bench_ec_point_51_has_zero_coordinate(&P[lane]) ||
            xdbmul_bench_ec_point_51_has_zero_coordinate(&Q[lane]) ||
            xdbmul_bench_ec_point_51_has_zero_coordinate(&PmQ[lane])) {
            return 0;
        }
    }

    for (int lane = 0; lane < 2; lane++) {
        xdbmul_bench_recode_one(r_table[lane], sigma[lane], &k0[lane], &l0[lane],
                                k[lane], l[lane], bits);
        xdbmul_bench_ec_point_51_set_infty(&R[lane][0]);
        xdbmul_bench_ec_point_51_select_bit(&R[lane][1], &P[lane], &Q[lane], sigma[lane][0]);
        xdbmul_bench_ec_point_51_select_bit(&R[lane][2], &Q[lane], &P[lane], sigma[lane][0]);
        DIFF1a[lane] = R[lane][1];
        DIFF1b[lane] = R[lane][2];
    }

    xdbmul_bench_xadd_pair_4x2x1w(&R[0][2], &R[1][2],
                                  &R[0][2], &R[0][1], &PmQ[0],
                                  &R[1][2], &R[1][1], &PmQ[1]);
    for (int lane = 0; lane < 2; lane++) {
        if (xdbmul_bench_ec_point_51_has_zero_coordinate(&R[lane][2])) {
            return 0;
        }
        DIFF2a[lane] = R[lane][2];
        DIFF2b[lane] = PmQ[lane];
    }

    for (int bit_index = (int)bits - 1; bit_index >= 0; bit_index--) {
        ec_point_51t D[2], A0[2], B0[2], E0[2], A1[2], B1[2], E1[2];
        uint8_t h[2];

        for (int lane = 0; lane < 2; lane++) {
            const uint8_t r0 = r_table[lane][2 * (unsigned)bit_index];
            const uint8_t r1 = r_table[lane][2 * (unsigned)bit_index + 1];

            h[lane] = (uint8_t)(r0 + r1);
            xdbmul_bench_ec_point_51_select_bit(&D[lane], &R[lane][0], &R[lane][1],
                                                h[lane] & 1u);
            xdbmul_bench_ec_point_51_select_bit(&D[lane], &D[lane], &R[lane][2],
                                                h[lane] >> 1);
            xdbmul_bench_ec_point_51_select_bit(&A0[lane], &R[lane][0], &R[lane][1], r1);
            xdbmul_bench_ec_point_51_select_bit(&B0[lane], &R[lane][1], &R[lane][2], r1);
            xdbmul_bench_ec_point_51_cswap_bit(&DIFF1a[lane], &DIFF1b[lane], r1);
            E0[lane] = DIFF1a[lane];
            A1[lane] = R[lane][0];
            B1[lane] = R[lane][2];
            E1[lane] = DIFF2a[lane];
        }

        xdbmul_bench_step_2x_4x2x1w(T, D, A0, B0, E0, A1, B1, E1, A24plus, C24);
        for (int lane = 0; lane < 2; lane++) {
            xdbmul_bench_ec_point_51_cswap_bit(&DIFF2a[lane], &DIFF2b[lane],
                                               h[lane] & 1u);
            R[lane][0] = T[lane][0];
            R[lane][1] = T[lane][1];
            R[lane][2] = T[lane][2];
        }
    }

    for (int lane = 0; lane < 2; lane++) {
        S[lane] = R[lane][1];
        xdbmul_bench_ec_point_51_select_bit(&S[lane], &S[lane], &R[lane][0],
                                            (unsigned)((k0[lane] ^ 1u) & (l0[lane] ^ 1u)));
        xdbmul_bench_ec_point_51_select_bit(&S[lane], &S[lane], &R[lane][2],
                                            (unsigned)(k0[lane] & l0[lane]));
    }
    return 1;
}

#undef average_per_call
#undef bench_case
#undef check_case
#undef checksum_ec51_array
#undef checksum_fp2_51
#undef checksum_fp51
#undef cmp_point
#undef cmp_u64
#undef copy_ec_point_local
#undef fp2_64to51_local
#undef generate_deterministic_scalar_with_bits
#undef main
#undef median_per_call
#undef mix_u64
#if POKE_TEST_LEVEL == 1
#undef pack_eval4_local
#endif
#undef prepare_input
#undef run_scalar_1x
#undef run_scalar_2x
#undef run_vec_biscalar_8x
#undef run_xdbmul1
#undef run_xdbmul1_1x4
#undef run_xdbmul2
#undef run_xdbmul2_2x4
#undef run_xdbmul4
#if POKE_TEST_LEVEL == 1
#undef run_xdbmul4_4x2
#undef run_xdbmul6_222
#undef run_xdbmul6_42
#undef unpack_eval4_local
#endif
#undef xdbmul_bench_1x_4x2x1w
#undef xdbmul_bench_2x_4x2x1w
#undef xdbmul_bench_case_t
#undef xdbmul_bench_clear_tail_bits
#undef xdbmul_bench_ec_point_51_cswap_bit
#undef xdbmul_bench_ec_point_51_has_zero_coordinate
#undef xdbmul_bench_ec_point_51_select_bit
#undef xdbmul_bench_ec_point_51_set_infty
#undef xdbmul_bench_fp2_51_cswap_bit
#undef xdbmul_bench_fp2_51_is_zero_raw
#undef xdbmul_bench_pair_sumdiff_4x2w
#undef xdbmul_bench_recode_one
#undef xdbmul_bench_select_kbits1
#undef xdbmul_bench_shiftr1
#undef xdbmul_bench_step_1x_4x2x1w
#undef xdbmul_bench_step_2x_4x2x1w
#undef xdbmul_bench_sub_one
#undef xdbmul_bench_xadd_pair_4x2x1w
#undef xdbmul_vector_input_t
#undef xorshift64
#undef DEFAULT_INNER_LOOPS
#undef DEFAULT_OUTER_LOOPS
#undef MAX_OUTER_LOOPS
#undef XDBLMUL_BENCH_BITS
#if POKE_TEST_LEVEL == 3 || POKE_TEST_LEVEL == 5

#undef pack_eval4_local
#undef unpack_eval4_local
#undef run_xdbmul4_4x2
#undef run_xdbmul6_222
#undef run_xdbmul6_42
#endif

/* ---- ladder3pt_bench ---- */
#define bench_ref_1x ladder3pt_bench_bench_ref_1x
#define bench_ref_2calls ladder3pt_bench_bench_ref_2calls
#define bench_stats_t ladder3pt_bench_bench_stats_t
#define bench_vec_2x ladder3pt_bench_bench_vec_2x
#define check_vector_against_ref ladder3pt_bench_check_vector_against_ref
#define checksum_ec51_array ladder3pt_bench_checksum_ec51_array
#define checksum_fp2_51 ladder3pt_bench_checksum_fp2_51
#define checksum_fp51 ladder3pt_bench_checksum_fp51
#define cmp_u64 ladder3pt_bench_cmp_u64
#define copy_ec_point_local ladder3pt_bench_copy_ec_point_local
#define fp2_64to51_local ladder3pt_bench_fp2_64to51_local
#define generate_deterministic_scalar ladder3pt_bench_generate_deterministic_scalar
#define ladder3pt_input_t ladder3pt_bench_ladder3pt_input_t
#define main ladder3pt_bench_main
#define make_stats ladder3pt_bench_make_stats
#define mix_u64 ladder3pt_bench_mix_u64
#define prepare_input ladder3pt_bench_prepare_input
#define print_row ladder3pt_bench_print_row
#define xorshift64 ladder3pt_bench_xorshift64
#define xz_projective_equal ladder3pt_bench_xz_projective_equal
#include <ec.h>


#define DEFAULT_OUTER_LOOPS 20
#define DEFAULT_INNER_LOOPS 10
#define MAX_OUTER_LOOPS 1001
#define SCALAR_WORDS NWORDS_FIELD
#define LADDER3PT_BENCH_BITS ((size_t)SCALAR_WORDS * RADIX)

typedef struct {
    ec_curve_t curve;
    ec_point_t p;
    ec_point_t q;
    ec_point_t pmq;
    ec_point_51t p51;
    ec_point_51t q51;
    ec_point_51t pmq51;
    fp2_vec_t a51;
    digit_t scalar[SCALAR_WORDS];
} ladder3pt_input_t;

typedef struct {
    double median_call;
    double average_call;
    double median_output;
    double average_output;
    uint64_t checksum;
} bench_stats_t;

static int
cmp_u64(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a;
    const uint64_t y = *(const uint64_t *)b;

    return (x > y) - (x < y);
}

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

static uint64_t
mix_u64(uint64_t acc, uint64_t x)
{
    acc ^= x + UINT64_C(0x9e3779b97f4a7c15) + (acc << 6) + (acc >> 2);
    return acc;
}

static void
generate_deterministic_scalar(digit_t scalar[SCALAR_WORDS], uint64_t seed)
{
    uint64_t state = seed;

    for (int i = 0; i < SCALAR_WORDS; i++) {
        scalar[i] = (digit_t)xorshift64(&state);
    }
}

static uint64_t
checksum_fp51(const fp_vec_t a)
{
    uint64_t acc = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        acc = mix_u64(acc, a[i]);
    }

    return acc;
}

static uint64_t
checksum_fp2_51(const fp2_vec_t *a)
{
    return mix_u64(checksum_fp51(a->re), checksum_fp51(a->im));
}

static uint64_t
checksum_ec51_array(const ec_point_51t *p, unsigned len)
{
    uint64_t acc = 0;

    for (unsigned i = 0; i < len; i++) {
        acc = mix_u64(acc, checksum_fp2_51(&p[i].X));
        acc = mix_u64(acc, checksum_fp2_51(&p[i].Z));
    }

    return acc;
}

static void
copy_ec_point_local(ec_point_t *dst, const ec_point_t *src)
{
    fp2_copy(&dst->x, &src->x);
    fp2_copy(&dst->z, &src->z);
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
    const int a_zero = fp2_is_zero(&a->x) && fp2_is_zero(&a->z);
    const int b_zero = fp2_is_zero(&b->x) && fp2_is_zero(&b->z);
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
prepare_input(ladder3pt_input_t *in)
{
    memset(in, 0, sizeof(*in));
    ec_basis_t basis[3];
    bench_curve(&in->curve, basis);
    ec_curve_normalize_A24(&in->curve);

    copy_ec_point_local(&in->p, &basis[2].P);
    copy_ec_point_local(&in->q, &basis[2].Q);
    copy_ec_point_local(&in->pmq, &basis[2].PmQ);
    ec64to51(&in->p51, &in->p);
    ec64to51(&in->q51, &in->q);
    ec64to51(&in->pmq51, &in->pmq);
    fp2_64to51_local(&in->a51, &in->curve.A);
    generate_deterministic_scalar(in->scalar, UINT64_C(0x6a09e667f3bcc909));
}

static int
check_vector_against_ref(const ladder3pt_input_t *in)
{
    ec_point_t ref[2];
    ec_point_t got[2];
    ec_point_51t got51[2];

    ec_ladder3pt(&ref[0], (digit_t *)in->scalar, &in->p, &in->q, &in->pmq, &in->curve);
    ec_ladder3pt(&ref[1], (digit_t *)in->scalar, &in->q, &in->p, &in->pmq, &in->curve);
    ladder3pt_2x4x1x1w(&got51[0], &got51[1],
                       &in->p51, &in->q51, &in->pmq51,
                       &in->q51, &in->p51, &in->pmq51,
                       (fp2_vec_t *)&in->a51, (fp2_vec_t *)&in->a51,
                       in->scalar, LADDER3PT_BENCH_BITS);
    ec51to64(&got[0], &got51[0]);
    ec51to64(&got[1], &got51[1]);

    return xz_projective_equal(&got[0], &ref[0]) &&
           xz_projective_equal(&got[1], &ref[1]);
}

static bench_stats_t
make_stats(uint64_t runs[MAX_OUTER_LOOPS],
           uint64_t total,
           int outer_loops,
           int inner_loops,
           unsigned outputs,
           uint64_t checksum)
{
    bench_stats_t stats;

    bench_samples(__func__, runs, outer_loops, inner_loops);
    qsort(runs, (size_t)outer_loops, sizeof(runs[0]), cmp_u64);
    stats.median_call = (double)runs[outer_loops / 2] / (double)inner_loops;
    stats.average_call = (double)total / ((double)outer_loops * (double)inner_loops);
    stats.median_output = stats.median_call / (double)outputs;
    stats.average_output = stats.average_call / (double)outputs;
    stats.checksum = checksum;

    return stats;
}

static bench_stats_t
bench_ref_1x(const ladder3pt_input_t *in, int outer_loops, int inner_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        ec_point_t out;
        ec_point_51t out51;
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            ec_ladder3pt(&out, (digit_t *)in->scalar, &in->p, &in->q, &in->pmq, &in->curve);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        total += runs[i];
        ec64to51(&out51, &out);
        checksum = mix_u64(checksum, checksum_ec51_array(&out51, 1));
    }

    return make_stats(runs, total, outer_loops, inner_loops, 1, checksum);
}

static bench_stats_t
bench_ref_2calls(const ladder3pt_input_t *in, int outer_loops, int inner_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        ec_point_t out[2];
        ec_point_51t out51[2];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            ec_ladder3pt(&out[0], (digit_t *)in->scalar, &in->p, &in->q, &in->pmq, &in->curve);
            ec_ladder3pt(&out[1], (digit_t *)in->scalar, &in->q, &in->p, &in->pmq, &in->curve);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        total += runs[i];
        ec64to51(&out51[0], &out[0]);
        ec64to51(&out51[1], &out[1]);
        checksum = mix_u64(checksum, checksum_ec51_array(out51, 2));
    }

    return make_stats(runs, total, outer_loops, inner_loops, 2, checksum);
}

static bench_stats_t
bench_vec_2x(const ladder3pt_input_t *in, int outer_loops, int inner_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        ec_point_51t out[2];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            ladder3pt_2x4x1x1w(&out[0], &out[1],
                               &in->p51, &in->q51, &in->pmq51,
                               &in->q51, &in->p51, &in->pmq51,
                               (fp2_vec_t *)&in->a51, (fp2_vec_t *)&in->a51,
                               in->scalar, LADDER3PT_BENCH_BITS);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        total += runs[i];
        checksum = mix_u64(checksum, checksum_ec51_array(out, 2));
    }

    return make_stats(runs, total, outer_loops, inner_loops, 2, checksum);
}

static void
print_row(const char *name,
          unsigned outputs,
          const bench_stats_t *stats,
          double ref_output)
{
    printf("  %-22s %5u %14.2f %14.2f %14.2f %14.2f %12.2fx   %016llx\n",
           name,
           outputs,
           stats->median_call,
           stats->average_call,
           stats->median_output,
           stats->average_output,
           ref_output / stats->median_output,
           (unsigned long long)stats->checksum);
}

int
main(int argc, char **argv)
{
    int outer_loops = DEFAULT_OUTER_LOOPS;
    int inner_loops = DEFAULT_INNER_LOOPS;
    ladder3pt_input_t input;

    if (argc > 1) {
        outer_loops = atoi(argv[1]);
    }
    if (argc > 2) {
        inner_loops = atoi(argv[2]);
    }
    if (outer_loops <= 0 || outer_loops > MAX_OUTER_LOOPS || inner_loops <= 0) {
        fprintf(stderr, "usage: %s [outer<=%d] [inner]\n", argv[0], MAX_OUTER_LOOPS);
        return 2;
    }

    prepare_input(&input);
    if (!check_vector_against_ref(&input)) {
        fprintf(stderr, "correctness: FAIL ladder3pt_2x4x1x1w vs ec_ladder3pt\n");
        return 1;
    }

    bench_stats_t ref1 = bench_ref_1x(&input, outer_loops, inner_loops);
    bench_stats_t ref2 = bench_ref_2calls(&input, outer_loops, inner_loops);
    bench_stats_t vec2 = bench_vec_2x(&input, outer_loops, inner_loops);

    printf("ladder3pt vector bench: fixture=general-A-nonzero, bits=%zu\n",
           LADDER3PT_BENCH_BITS);
    printf("outer=%d inner=%d units=%s\n", outer_loops, inner_loops, BENCH_UNITS);
    printf("  %-22s %5s %14s %14s %14s %14s %12s %18s\n",
           "case", "outs", "median_total", "avg_total", "median/out",
           "avg/out", "vs_ref", "checksum");
    print_row("ec_ladder3pt_1x", 1, &ref1, ref1.median_output);
    print_row("ec_ladder3pt_2calls", 2, &ref2, ref1.median_output);
    print_row("ladder3pt_2x4x1x1w", 2, &vec2, ref1.median_output);

    return 0;
}

#undef bench_ref_1x
#undef bench_ref_2calls
#undef bench_stats_t
#undef bench_vec_2x
#undef check_vector_against_ref
#undef checksum_ec51_array
#undef checksum_fp2_51
#undef checksum_fp51
#undef cmp_u64
#undef copy_ec_point_local
#undef fp2_64to51_local
#undef generate_deterministic_scalar
#undef ladder3pt_input_t
#undef main
#undef make_stats
#undef mix_u64
#undef prepare_input
#undef print_row
#undef xorshift64
#undef xz_projective_equal
#undef DEFAULT_INNER_LOOPS
#undef DEFAULT_OUTER_LOOPS
#undef LADDER3PT_BENCH_BITS
#undef MAX_OUTER_LOOPS
#undef SCALAR_WORDS

/* ---- lift_bench ---- */
#define average_per_call lift_bench_average_per_call
#define bench_scalar lift_bench_bench_scalar
#define bench_vector_core lift_bench_bench_vector_core
#define bench_vector_pack_unpack lift_bench_bench_vector_pack_unpack
#define check_correctness lift_bench_check_correctness
#define checksum_fp2 lift_bench_checksum_fp2
#define checksum_fp8 lift_bench_checksum_fp8
#define checksum_fp8_jac lift_bench_checksum_fp8_jac
#define checksum_jac lift_bench_checksum_jac
#define cmp_u64 lift_bench_cmp_u64
#define copy_ec_point_local lift_bench_copy_ec_point_local
#define fp2_51to64_local lift_bench_fp2_51to64_local
#define fp2_64to51_local lift_bench_fp2_64to51_local
#define is_jac_equal_local lift_bench_is_jac_equal_local
#define lift_recovery_4x_input_t lift_bench_lift_recovery_4x_input_t
#define main lift_bench_main
#define median_per_call lift_bench_median_per_call
#define mix_u64 lift_bench_mix_u64
#define pack_fp2_4x2x1_local lift_bench_pack_fp2_4x2x1_local
#define prepare_input lift_bench_prepare_input
#define run_scalar_4x lift_bench_run_scalar_4x
#define run_vector_core lift_bench_run_vector_core
#define run_vector_pack_unpack lift_bench_run_vector_pack_unpack
#define unpack_fp2_4x2x1_local lift_bench_unpack_fp2_4x2x1_local
#include <fpx.h>


#define DEFAULT_OUTER_LOOPS 30
#define DEFAULT_INNER_LOOPS 1000
#define MAX_OUTER_LOOPS 1001

typedef struct lift_recovery_4x_input_t
{
    ec_curve_t curve;
    jac_point_t base[4];
    ec_point_t xS[4];
    ec_point_t xSp[4];
    fp2_vec_t xP51[4];
    fp2_vec_t yP51[4];
    fp2_vec_t xS51[4];
    fp2_vec_t zS51[4];
    fp2_vec_t xSp51[4];
    fp2_vec_t zSp51[4];
    fp2_vec_t A51[4];
    fp8_t xP4;
    fp8_t yP4;
    fp8_t xS4;
    fp8_t zS4;
    fp8_t xSp4;
    fp8_t zSp4;
    fp8_t A4;
} lift_recovery_4x_input_t;

static int
cmp_u64(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a;
    const uint64_t y = *(const uint64_t *)b;

    return (x > y) - (x < y);
}

static uint64_t
mix_u64(uint64_t acc, uint64_t x)
{
    acc ^= x + UINT64_C(0x9e3779b97f4a7c15) + (acc << 6) + (acc >> 2);
    return acc;
}

static uint64_t
checksum_fp2(const fp2_t *a)
{
    uint64_t acc = 0;

    for (int i = 0; i < NWORDS_FIELD; i++) {
        acc = mix_u64(acc, a->re[i]);
        acc = mix_u64(acc, a->im[i]);
    }

    return acc;
}

static uint64_t
checksum_jac(const jac_point_t *P)
{
    uint64_t acc = checksum_fp2(&P->x);

    acc = mix_u64(acc, checksum_fp2(&P->y));
    acc = mix_u64(acc, checksum_fp2(&P->z));
    return acc;
}

static uint64_t
checksum_fp8(const fp8_t *a)
{
    uint64_t acc = 0;
    uint64_t lanes[8];

    for (int i = 0; i < FP51_LIMBS; i++) {
        _mm512_storeu_si512((void *)lanes, a->limb[i]);
        for (int j = 0; j < 8; j++) {
            acc = mix_u64(acc, lanes[j]);
        }
    }

    return acc;
}

static uint64_t
checksum_fp8_jac(const fp8_t *SX, const fp8_t *SY, const fp8_t *SZ)
{
    uint64_t acc = checksum_fp8(SX);

    acc = mix_u64(acc, checksum_fp8(SY));
    acc = mix_u64(acc, checksum_fp8(SZ));
    return acc;
}

static void
copy_ec_point_local(ec_point_t *dst, const ec_point_t *src)
{
    fp2_copy(&dst->x, &src->x);
    fp2_copy(&dst->z, &src->z);
}

static void
fp2_64to51_local(fp2_vec_t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

static void
fp2_51to64_local(fp2_t *dst, const fp2_vec_t *src)
{
    mp_51to64(&dst->re, &src->re);
    mp_51to64(&dst->im, &src->im);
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

static int
is_jac_equal_local(const jac_point_t *a, const jac_point_t *b)
{
    fp2_t lhs_x, rhs_x, lhs_y, rhs_y;

    fp2_mul(&lhs_x, &a->x, &b->z);
    fp2_mul(&rhs_x, &b->x, &a->z);
    fp2_sub(&lhs_x, &lhs_x, &rhs_x);
    fp2_sqr(&lhs_y, &a->z);
    fp2_mul(&lhs_y, &lhs_y, &a->z);
    fp2_mul(&lhs_y, &lhs_y, &b->y);
    fp2_sqr(&rhs_y, &b->z);
    fp2_mul(&rhs_y, &rhs_y, &b->z);
    fp2_mul(&rhs_y, &rhs_y, &a->y);
    fp2_sub(&lhs_y, &lhs_y, &rhs_y);

    return fp2_is_zero(&lhs_x) && fp2_is_zero(&lhs_y);
}

static void
prepare_input(lift_recovery_4x_input_t *in)
{
    ec_point_t base_x[4];
    digit_t scalar1[NWORDS_ORDER] = { 0 };
    digit_t scalar2[NWORDS_ORDER] = { 0 };

    memset(in, 0, sizeof(*in));
    in->curve = CURVE_E0;
    scalar1[0] = 7;
    scalar2[0] = 13;

    copy_ec_point_local(&base_x[0], &BASIS_EVEN.P);
    copy_ec_point_local(&base_x[1], &BASIS_EVEN.Q);
    copy_ec_point_local(&base_x[2], &BASIS_EVEN.P);
    copy_ec_point_local(&base_x[3], &BASIS_EVEN.Q);

    for (int i = 0; i < 4; i++) {
        const digit_t *scalar = (i == 0 || i == 2) ? scalar1 : scalar2;

        lift_point(&in->base[i], &base_x[i], &in->curve);
        xMULv3(&in->xS[i], &in->xSp[i], &base_x[i], scalar, NWORDS_ORDER, &in->curve);
        fp2_64to51_local(&in->xP51[i], &in->base[i].x);
        fp2_64to51_local(&in->yP51[i], &in->base[i].y);
        fp2_64to51_local(&in->xS51[i], &in->xS[i].x);
        fp2_64to51_local(&in->zS51[i], &in->xS[i].z);
        fp2_64to51_local(&in->xSp51[i], &in->xSp[i].x);
        fp2_64to51_local(&in->zSp51[i], &in->xSp[i].z);
        fp2_64to51_local(&in->A51[i], &in->curve.A);
    }

    pack_fp2_4x2x1_local(&in->xP4, &in->xP51[0], &in->xP51[1], &in->xP51[2], &in->xP51[3]);
    pack_fp2_4x2x1_local(&in->yP4, &in->yP51[0], &in->yP51[1], &in->yP51[2], &in->yP51[3]);
    pack_fp2_4x2x1_local(&in->xS4, &in->xS51[0], &in->xS51[1], &in->xS51[2], &in->xS51[3]);
    pack_fp2_4x2x1_local(&in->zS4, &in->zS51[0], &in->zS51[1], &in->zS51[2], &in->zS51[3]);
    pack_fp2_4x2x1_local(&in->xSp4, &in->xSp51[0], &in->xSp51[1], &in->xSp51[2], &in->xSp51[3]);
    pack_fp2_4x2x1_local(&in->zSp4, &in->zSp51[0], &in->zSp51[1], &in->zSp51[2], &in->zSp51[3]);
    pack_fp2_4x2x1_local(&in->A4, &in->A51[0], &in->A51[1], &in->A51[2], &in->A51[3]);
}

static void
run_scalar_4x(const lift_recovery_4x_input_t *in, jac_point_t out[4])
{
    for (int i = 0; i < 4; i++) {
        lift_point_from_y_and_next(&out[i],
                                   &in->base[i].x,
                                   &in->base[i].y,
                                   &in->xS[i],
                                   &in->xSp[i],
                                   &in->curve);
    }
}

static void
run_vector_core(const lift_recovery_4x_input_t *in, fp8_t *SX, fp8_t *SY, fp8_t *SZ)
{
    lift_point_from_y_and_next_4x2x1w(SX, SY, SZ,
                                      &in->xP4, &in->yP4,
                                      &in->xS4, &in->zS4,
                                      &in->xSp4, &in->zSp4,
                                      &in->A4);
}

static void
run_vector_pack_unpack(const lift_recovery_4x_input_t *in, jac_point_t out[4])
{
    fp8_t xP4, yP4, xS4, zS4, xSp4, zSp4, A4;
    fp8_t SX4, SY4, SZ4;
    fp2_vec_t SX51[4], SY51[4], SZ51[4];

    pack_fp2_4x2x1_local(&xP4, &in->xP51[0], &in->xP51[1], &in->xP51[2], &in->xP51[3]);
    pack_fp2_4x2x1_local(&yP4, &in->yP51[0], &in->yP51[1], &in->yP51[2], &in->yP51[3]);
    pack_fp2_4x2x1_local(&xS4, &in->xS51[0], &in->xS51[1], &in->xS51[2], &in->xS51[3]);
    pack_fp2_4x2x1_local(&zS4, &in->zS51[0], &in->zS51[1], &in->zS51[2], &in->zS51[3]);
    pack_fp2_4x2x1_local(&xSp4, &in->xSp51[0], &in->xSp51[1], &in->xSp51[2], &in->xSp51[3]);
    pack_fp2_4x2x1_local(&zSp4, &in->zSp51[0], &in->zSp51[1], &in->zSp51[2], &in->zSp51[3]);
    pack_fp2_4x2x1_local(&A4, &in->A51[0], &in->A51[1], &in->A51[2], &in->A51[3]);

    lift_point_from_y_and_next_4x2x1w(&SX4, &SY4, &SZ4,
                                      &xP4, &yP4,
                                      &xS4, &zS4,
                                      &xSp4, &zSp4,
                                      &A4);

    unpack_fp2_4x2x1_local(&SX51[0], &SX51[1], &SX51[2], &SX51[3], &SX4);
    unpack_fp2_4x2x1_local(&SY51[0], &SY51[1], &SY51[2], &SY51[3], &SY4);
    unpack_fp2_4x2x1_local(&SZ51[0], &SZ51[1], &SZ51[2], &SZ51[3], &SZ4);
    for (int i = 0; i < 4; i++) {
        fp2_51to64_local(&out[i].x, &SX51[i]);
        fp2_51to64_local(&out[i].y, &SY51[i]);
        fp2_51to64_local(&out[i].z, &SZ51[i]);
    }
}

static int
check_correctness(const lift_recovery_4x_input_t *in)
{
    jac_point_t scalar_out[4], vector_out[4];

    run_scalar_4x(in, scalar_out);
    run_vector_pack_unpack(in, vector_out);
    for (int i = 0; i < 4; i++) {
        if (!is_jac_equal_local(&scalar_out[i], &vector_out[i])) {
            printf("correctness: FAIL lane=%d\n", i);
            return 0;
        }
    }

    printf("correctness: PASS\n");
    return 1;
}

static uint64_t
bench_scalar(const lift_recovery_4x_input_t *in,
             int outer_loops,
             int inner_loops,
             uint64_t *runs)
{
    uint64_t checksum = 0;

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        jac_point_t out[4];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            run_scalar_4x(in, out);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        for (int j = 0; j < 4; j++) {
            checksum = mix_u64(checksum, checksum_jac(&out[j]));
        }
    }

    return checksum;
}

static uint64_t
bench_vector_core(const lift_recovery_4x_input_t *in,
                  int outer_loops,
                  int inner_loops,
                  uint64_t *runs)
{
    uint64_t checksum = 0;

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        fp8_t SX, SY, SZ;
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            run_vector_core(in, &SX, &SY, &SZ);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        checksum = mix_u64(checksum, checksum_fp8_jac(&SX, &SY, &SZ));
    }

    return checksum;
}

static uint64_t
bench_vector_pack_unpack(const lift_recovery_4x_input_t *in,
                         int outer_loops,
                         int inner_loops,
                         uint64_t *runs)
{
    uint64_t checksum = 0;

    for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
        jac_point_t out[4];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            run_vector_pack_unpack(in, out);
        }

        const uint64_t elapsed = (uint64_t)cpucycles() - start;
        if (i < 0) {
            continue;
        }
        runs[i] = elapsed;
        for (int j = 0; j < 4; j++) {
            checksum = mix_u64(checksum, checksum_jac(&out[j]));
        }
    }

    return checksum;
}

static double
median_per_call(uint64_t *runs, int outer_loops, int inner_loops)
{
    bench_samples(__func__, runs, outer_loops, inner_loops);
    qsort(runs, (size_t)outer_loops, sizeof(uint64_t), cmp_u64);
    return (double)runs[outer_loops / 2] / (double)inner_loops;
}

static double
average_per_call(const uint64_t *runs, int outer_loops, int inner_loops)
{
    uint64_t total = 0;

    for (int i = 0; i < outer_loops; i++) {
        total += runs[i];
    }

    return (double)total / ((double)outer_loops * (double)inner_loops);
}

int
main(int argc, char **argv)
{
    int outer_loops = DEFAULT_OUTER_LOOPS;
    int inner_loops = DEFAULT_INNER_LOOPS;
    lift_recovery_4x_input_t input;
    uint64_t scalar_runs[MAX_OUTER_LOOPS];
    uint64_t vector_core_runs[MAX_OUTER_LOOPS];
    uint64_t vector_wrapper_runs[MAX_OUTER_LOOPS];

    if (argc > 1) {
        outer_loops = atoi(argv[1]);
    }
    if (argc > 2) {
        inner_loops = atoi(argv[2]);
    }
    if (outer_loops <= 0 || outer_loops > MAX_OUTER_LOOPS || inner_loops <= 0) {
        fprintf(stderr, "usage: %s [outer<=%d] [inner]\n", argv[0], MAX_OUTER_LOOPS);
        return 2;
    }

    prepare_input(&input);
    if (!check_correctness(&input)) {
        return 1;
    }

    const uint64_t scalar_checksum = bench_scalar(&input, outer_loops, inner_loops, scalar_runs);
    const uint64_t vector_core_checksum =
        bench_vector_core(&input, outer_loops, inner_loops, vector_core_runs);
    const uint64_t vector_wrapper_checksum =
        bench_vector_pack_unpack(&input, outer_loops, inner_loops, vector_wrapper_runs);

    const double scalar_median = median_per_call(scalar_runs, outer_loops, inner_loops);
    const double scalar_average = average_per_call(scalar_runs, outer_loops, inner_loops);
    const double vector_core_median = median_per_call(vector_core_runs, outer_loops, inner_loops);
    const double vector_core_average = average_per_call(vector_core_runs, outer_loops, inner_loops);
    const double vector_wrapper_median = median_per_call(vector_wrapper_runs, outer_loops, inner_loops);
    const double vector_wrapper_average = average_per_call(vector_wrapper_runs, outer_loops, inner_loops);

    printf("lift_point_from_y_and_next 4x bench: fixture=E0 BASIS_EVEN.P/Q/P/Q\n");
    printf("outer=%d inner=%d units=%s\n", outer_loops, inner_loops, BENCH_UNITS);
    printf("timings compare 4 scalar recoveries against 1 vector 4x recovery\n");
    printf("  %-28s median=%12.2f avg=%12.2f per_lane=%12.2f checksum=%016llx\n",
           "scalar_recovery_4calls",
           scalar_median,
           scalar_average,
           scalar_median / 4.0,
           (unsigned long long)scalar_checksum);
    printf("  %-28s median=%12.2f avg=%12.2f per_lane=%12.2f speedup=%6.3fx checksum=%016llx\n",
           "vector_recovery_core",
           vector_core_median,
           vector_core_average,
           vector_core_median / 4.0,
           scalar_median / vector_core_median,
           (unsigned long long)vector_core_checksum);
    printf("  %-28s median=%12.2f avg=%12.2f per_lane=%12.2f speedup=%6.3fx checksum=%016llx\n",
           "vector_pack_kernel_unpack",
           vector_wrapper_median,
           vector_wrapper_average,
           vector_wrapper_median / 4.0,
           scalar_median / vector_wrapper_median,
           (unsigned long long)vector_wrapper_checksum);

    return 0;
}

#undef average_per_call
#undef bench_scalar
#undef bench_vector_core
#undef bench_vector_pack_unpack
#undef check_correctness
#undef checksum_fp2
#undef checksum_fp8
#undef checksum_fp8_jac
#undef checksum_jac
#undef cmp_u64
#undef copy_ec_point_local
#undef fp2_51to64_local
#undef fp2_64to51_local
#undef is_jac_equal_local
#undef lift_recovery_4x_input_t
#undef main
#undef median_per_call
#undef mix_u64
#undef pack_fp2_4x2x1_local
#undef prepare_input
#undef run_scalar_4x
#undef run_vector_core
#undef run_vector_pack_unpack
#undef unpack_fp2_4x2x1_local
#undef DEFAULT_INNER_LOOPS
#undef DEFAULT_OUTER_LOOPS
#undef MAX_OUTER_LOOPS

/* ---- radix_bench ---- */
#define bench_fn_t radix_bench_bench_fn_t
#define bench_fp2_51_sqrt radix_bench_bench_fp2_51_sqrt
#define bench_fp2_51_square radix_bench_bench_fp2_51_square
#define bench_recover_y51 radix_bench_bench_recover_y51
#define bench_recover_y51_fn radix_bench_bench_recover_y51_fn
#define bench_recover_y64_fn radix_bench_bench_recover_y64_fn
#define bench_recover_y64_from51_fn radix_bench_bench_recover_y64_from51_fn
#define bench_rhs51 radix_bench_bench_rhs51
#define bench_sqrt51_fn radix_bench_bench_sqrt51_fn
#define bench_sqrt64_fn radix_bench_bench_sqrt64_fn
#define check_correctness radix_bench_check_correctness
#define checksum_fp2 radix_bench_checksum_fp2
#define checksum_fp2_51 radix_bench_checksum_fp2_51
#define cmp_u64 radix_bench_cmp_u64
#define fp2_51to64_local radix_bench_fp2_51to64_local
#define fp2_64to51_local radix_bench_fp2_64to51_local
#define init_inputs radix_bench_init_inputs
#define main radix_bench_main
#define mix_u64 radix_bench_mix_u64
#define recover_y64 radix_bench_recover_y64
#define rhs64 radix_bench_rhs64
#define run_bench radix_bench_run_bench


#include <inttypes.h>

#define DEFAULT_OUTER_LOOPS 31
#define DEFAULT_INNER_LOOPS 200
#define BENCH_INPUTS 4

void bench_fp2_51_sqrt(fp2_vec_t *x);
void bench_recover_y51(fp2_vec_t *y, const fp2_vec_t *x, const fp2_vec_t *A);
void bench_rhs51(fp2_vec_t *rhs, const fp2_vec_t *x, const fp2_vec_t *A);
void bench_fp2_51_square(fp2_vec_t *out, const fp2_vec_t *in);

static volatile uint64_t bench_sink;

static int
cmp_u64(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a;
    const uint64_t y = *(const uint64_t *)b;

    return (x > y) - (x < y);
}

static uint64_t
mix_u64(uint64_t acc, uint64_t x)
{
    acc ^= x + UINT64_C(0x9e3779b97f4a7c15) + (acc << 6) + (acc >> 2);
    return acc;
}

static uint64_t
checksum_fp2(const fp2_t *a)
{
    uint64_t acc = 0;

    for (int i = 0; i < NWORDS_FIELD; i++) {
        acc = mix_u64(acc, a->re[i]);
        acc = mix_u64(acc, a->im[i]);
    }
    return acc;
}

static uint64_t
checksum_fp2_51(const fp2_vec_t *a)
{
    uint64_t acc = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        acc = mix_u64(acc, a->re[i]);
        acc = mix_u64(acc, a->im[i]);
    }
    return acc;
}

static void
fp2_64to51_local(fp2_vec_t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

static void
fp2_51to64_local(fp2_t *dst, const fp2_vec_t *src)
{
    mp_51to64(&dst->re, &src->re);
    mp_51to64(&dst->im, &src->im);
}

static void
recover_y64(fp2_t *y, const fp2_t *x, const fp2_t *A)
{
    fp2_t t0;

    fp2_sqr(&t0, x);
    fp2_mul(y, &t0, A);
    fp2_add(y, y, x);
    fp2_mul(&t0, &t0, x);
    fp2_add(y, y, &t0);
    fp2_sqrt(y);
}

static void
rhs64(fp2_t *rhs, const fp2_t *x, const fp2_t *A)
{
    fp2_t t0;

    fp2_sqr(&t0, x);
    fp2_mul(rhs, &t0, A);
    fp2_add(rhs, rhs, x);
    fp2_mul(&t0, &t0, x);
    fp2_add(rhs, rhs, &t0);
}

static void
init_inputs(fp2_t A64[1], fp2_t x64[BENCH_INPUTS], fp2_vec_t A51[1], fp2_vec_t x51[BENCH_INPUTS])
{
    ec_curve_t curve = CURVE_E0;
    ec_point_t points[BENCH_INPUTS] = {
        BASIS_EVEN.P,
        BASIS_EVEN.Q,
        BASIS_THREE.P,
        BASIS_C.P,
    };

    fp2_copy(&A64[0], &curve.A);
    fp2_64to51_local(&A51[0], &A64[0]);
    for (int i = 0; i < BENCH_INPUTS; i++) {
        ec_normalize_point(&points[i]);
        fp2_copy(&x64[i], &points[i].x);
        fp2_64to51_local(&x51[i], &x64[i]);
    }
}

static int
check_correctness(void)
{
    fp2_t A64, x64[BENCH_INPUTS], y64, sq64, rhs64_value, got64;
    fp2_vec_t A51, x51[BENCH_INPUTS], y51, sq51, rhs51_value;

    init_inputs(&A64, x64, &A51, x51);
    for (int i = 0; i < BENCH_INPUTS; i++) {
        recover_y64(&y64, &x64[i], &A64);
        rhs64(&rhs64_value, &x64[i], &A64);
        fp2_sqr(&sq64, &y64);
        if (!fp2_is_equal(&sq64, &rhs64_value)) {
            printf("radix64 recover_y correctness failed input=%d\n", i);
            return 0;
        }

        bench_recover_y51(&y51, &x51[i], &A51);
        bench_rhs51(&rhs51_value, &x51[i], &A51);
        bench_fp2_51_square(&sq51, &y51);
        fp2_51to64_local(&sq64, &sq51);
        fp2_51to64_local(&got64, &rhs51_value);
        if (!fp2_is_equal(&sq64, &got64)) {
            printf("radix51 recover_y correctness failed input=%d\n", i);
            return 0;
        }
    }
    return 1;
}

typedef uint64_t (*bench_fn_t)(int inner_loops);

static uint64_t
bench_recover_y64_fn(int inner_loops)
{
    fp2_t A64, x64[BENCH_INPUTS], y;
    fp2_vec_t A51, x51[BENCH_INPUTS];
    uint64_t local = 0;
    uint64_t start;

    init_inputs(&A64, x64, &A51, x51);
    start = (uint64_t)cpucycles();
    for (int r = 0; r < inner_loops; r++) {
        for (int i = 0; i < BENCH_INPUTS; i++) {
            recover_y64(&y, &x64[i], &A64);
            local = mix_u64(local, checksum_fp2(&y));
        }
    }
    bench_sink ^= local;
    return (uint64_t)cpucycles() - start;
}

static uint64_t
bench_recover_y51_fn(int inner_loops)
{
    fp2_t A64, x64[BENCH_INPUTS];
    fp2_vec_t A51, x51[BENCH_INPUTS], y;
    uint64_t local = 0;
    uint64_t start;

    init_inputs(&A64, x64, &A51, x51);
    start = (uint64_t)cpucycles();
    for (int r = 0; r < inner_loops; r++) {
        for (int i = 0; i < BENCH_INPUTS; i++) {
            bench_recover_y51(&y, &x51[i], &A51);
            local = mix_u64(local, checksum_fp2_51(&y));
        }
    }
    bench_sink ^= local;
    return (uint64_t)cpucycles() - start;
}

static uint64_t
bench_recover_y64_from51_fn(int inner_loops)
{
    fp2_t A64, x64[BENCH_INPUTS], x, y;
    fp2_vec_t A51, x51[BENCH_INPUTS], y51;
    uint64_t local = 0;
    uint64_t start;

    init_inputs(&A64, x64, &A51, x51);
    start = (uint64_t)cpucycles();
    for (int r = 0; r < inner_loops; r++) {
        for (int i = 0; i < BENCH_INPUTS; i++) {
            fp2_51to64_local(&x, &x51[i]);
            recover_y64(&y, &x, &A64);
            fp2_64to51_local(&y51, &y);
            local = mix_u64(local, checksum_fp2_51(&y51));
        }
    }
    bench_sink ^= local;
    return (uint64_t)cpucycles() - start;
}

static uint64_t
bench_sqrt64_fn(int inner_loops)
{
    fp2_t A64, x64[BENCH_INPUTS], rhs[BENCH_INPUTS], y;
    fp2_vec_t A51, x51[BENCH_INPUTS];
    uint64_t local = 0;
    uint64_t start;

    init_inputs(&A64, x64, &A51, x51);
    for (int i = 0; i < BENCH_INPUTS; i++) {
        rhs64(&rhs[i], &x64[i], &A64);
    }
    start = (uint64_t)cpucycles();
    for (int r = 0; r < inner_loops; r++) {
        for (int i = 0; i < BENCH_INPUTS; i++) {
            y = rhs[i];
            fp2_sqrt(&y);
            local = mix_u64(local, checksum_fp2(&y));
        }
    }
    bench_sink ^= local;
    return (uint64_t)cpucycles() - start;
}

static uint64_t
bench_sqrt51_fn(int inner_loops)
{
    fp2_t A64, x64[BENCH_INPUTS];
    fp2_vec_t A51, x51[BENCH_INPUTS], rhs[BENCH_INPUTS], y;
    uint64_t local = 0;
    uint64_t start;

    init_inputs(&A64, x64, &A51, x51);
    for (int i = 0; i < BENCH_INPUTS; i++) {
        bench_rhs51(&rhs[i], &x51[i], &A51);
    }
    start = (uint64_t)cpucycles();
    for (int r = 0; r < inner_loops; r++) {
        for (int i = 0; i < BENCH_INPUTS; i++) {
            y = rhs[i];
            bench_fp2_51_sqrt(&y);
            local = mix_u64(local, checksum_fp2_51(&y));
        }
    }
    bench_sink ^= local;
    return (uint64_t)cpucycles() - start;
}

static void
run_bench(const char *name, bench_fn_t fn, int outer_loops, int inner_loops)
{
    uint64_t runs[outer_loops];

    for (int i = 0; i < outer_loops; i++) {
        runs[i] = fn(inner_loops) / (uint64_t)(inner_loops * BENCH_INPUTS);
    }
    bench_samples(__func__, runs, outer_loops, inner_loops);
    qsort(runs, (size_t)outer_loops, sizeof(runs[0]), cmp_u64);
    printf("radix sqrt bench %s median_%s_per_op=%" PRIu64 " outer=%d inner=%d inputs=%d sink=%" PRIu64 "\n",
           name,
           BENCH_UNITS,
           runs[outer_loops / 2],
           outer_loops,
           inner_loops,
           BENCH_INPUTS,
           bench_sink);
}

int
main(int argc, char **argv)
{
    int outer_loops = DEFAULT_OUTER_LOOPS;
    int inner_loops = DEFAULT_INNER_LOOPS;

    if (argc > 1) {
        outer_loops = atoi(argv[1]);
    }
    if (argc > 2) {
        inner_loops = atoi(argv[2]);
    }
    if (outer_loops <= 0 || inner_loops <= 0) {
        fprintf(stderr, "usage: %s [outer_loops] [inner_loops]\n", argv[0]);
        return 2;
    }

    if (!check_correctness()) {
        return 1;
    }

    run_bench("fp2_sqrt_radix64", bench_sqrt64_fn, outer_loops, inner_loops);
    run_bench("fp2_sqrt_radix51", bench_sqrt51_fn, outer_loops, inner_loops);
    run_bench("recover_y_radix64", bench_recover_y64_fn, outer_loops, inner_loops);
    run_bench("recover_y_radix51", bench_recover_y51_fn, outer_loops, inner_loops);
    run_bench("recover_y_radix64_from51_sharedA", bench_recover_y64_from51_fn, outer_loops, inner_loops);
    return 0;
}

#include "fpx.h"

void
bench_fp2_51_sqrt(fp2_vec_t *x)
{
    fp2_t a;
    fp2_51to64(&a, x);
    fp2_sqrt(&a);
    fp2_64to51(x, &a);
}

void
bench_recover_y51(fp2_vec_t *y, const fp2_vec_t *x, const fp2_vec_t *A)
{
    fp2_t a, xx, r, t;
    fp2_51to64(&a, A);
    fp2_51to64(&xx, x);
    fp2_sqr(&t, &xx);
    fp2_mul(&r, &t, &a);
    fp2_add(&r, &r, &xx);
    fp2_mul(&t, &t, &xx);
    fp2_add(&r, &r, &t);
    fp2_sqrt(&r);
    fp2_64to51(y, &r);
}

void
bench_rhs51(fp2_vec_t *rhs, const fp2_vec_t *x, const fp2_vec_t *A)
{
    fp2_t a, xx, r, t;
    fp2_51to64(&a, A);
    fp2_51to64(&xx, x);
    fp2_sqr(&t, &xx);
    fp2_mul(&r, &t, &a);
    fp2_add(&r, &r, &xx);
    fp2_mul(&t, &t, &xx);
    fp2_add(&r, &r, &t);
    fp2_64to51(rhs, &r);
}

void
bench_fp2_51_square(fp2_vec_t *out, const fp2_vec_t *in)
{
    fp2_t a;
    fp2_51to64(&a, in);
    fp2_sqr(&a, &a);
    fp2_64to51(out, &a);
}

#undef bench_fn_t
#undef bench_fp2_51_sqrt
#undef bench_fp2_51_square
#undef bench_recover_y51
#undef bench_recover_y51_fn
#undef bench_recover_y64_fn
#undef bench_recover_y64_from51_fn
#undef bench_rhs51
#undef bench_sqrt51_fn
#undef bench_sqrt64_fn
#undef check_correctness
#undef checksum_fp2
#undef checksum_fp2_51
#undef cmp_u64
#undef fp2_51to64_local
#undef fp2_64to51_local
#undef init_inputs
#undef main
#undef mix_u64
#undef recover_y64
#undef rhs64
#undef run_bench
#undef BENCH_INPUTS
#undef DEFAULT_INNER_LOOPS
#undef DEFAULT_OUTER_LOOPS

typedef int (*curve_bench_main_fn)(int argc, char **argv);

typedef struct {
    const char *name;
    curve_bench_main_fn first;
    curve_bench_main_fn second;
} curve_bench_case_t;

static int
curve_run_bench_main(curve_bench_main_fn fn,
                     const char *name,
                     const char *outer,
                     const char *inner)
{
    char *argv[4];
    int argc = 1;

    argv[0] = (char *)name;
    if (outer) {
        argv[argc++] = (char *)outer;
    }
    if (inner) {
        argv[argc++] = (char *)inner;
    }
    argv[argc] = NULL;
    return fn(argc, argv);
}

static const curve_bench_case_t curve_bench_cases[] = {
    { "dlog", dlog_bench_main, NULL },
    { "cubical", cubical_bench_main, NULL },
    { "vec3isog", vec3isog_bench_main, NULL },
    { "xmul", xmul_bench_main, xmulv3_bench_main },
    { "xdbmul", xdbmul_bench_main, NULL },
    { "ladder3pt", ladder3pt_bench_main, NULL },
    { "lift-recovery", lift_bench_main, NULL },
    { "radix-sqrt", radix_bench_main, NULL },
};

static void
curve_bench_usage(const char *program)
{
    fprintf(stderr,
            "usage: %s [--all|--case NAME] [outer] [inner]\n",
            program);
}

int
main(int argc, char **argv)
{
    const char *selected = NULL;
    const char *outer = NULL;
    const char *inner = NULL;
    int argi = 1;
    int ok = 1;
    int found = 0;

    if (argi < argc && strcmp(argv[argi], "--all") == 0) {
        argi++;
    } else if (argi < argc && strcmp(argv[argi], "--case") == 0) {
        if (++argi >= argc) {
            curve_bench_usage(argv[0]);
            return 2;
        }
        selected = argv[argi++];
    }

    if (argi < argc) {
        outer = argv[argi++];
    }
    if (argi < argc) {
        inner = argv[argi++];
    }
    if (argi != argc) {
        curve_bench_usage(argv[0]);
        return 2;
    }

    for (size_t i = 0; i < sizeof(curve_bench_cases) / sizeof(curve_bench_cases[0]); i++) {
        const curve_bench_case_t *bench = &curve_bench_cases[i];

        if (selected && strcmp(selected, bench->name) != 0) {
            continue;
        }
        found = 1;
        printf("\n=== curve benchmark: %s ===\n", bench->name);
        ok &= curve_run_bench_main(bench->first, bench->name, outer, inner) == 0;
        if (bench->second) {
            ok &= curve_run_bench_main(bench->second, bench->name, outer, inner) == 0;
        }
    }

    if (!found) {
        curve_bench_usage(argv[0]);
        return 2;
    }
    printf("\nCURVE_BENCH_STATUS=%s\n", ok ? "PASS" : "FAIL");
    return ok ? 0 : 1;
}
