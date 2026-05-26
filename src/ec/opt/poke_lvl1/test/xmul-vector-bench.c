#include <bench.h>
#include <curve.h>
#include <curve_extras.h>
#include <ec_params.h>
#include <endomorphism_action.h>

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DEFAULT_OUTER_LOOPS 20
#define DEFAULT_INNER_LOOPS 10
#define MAX_OUTER_LOOPS 200
#define XMUL_BENCH_BITS POWER_OF_2

typedef struct xmul_vector_input_t
{
    ec_curve_t curve;
    ec_point_t A24;
    ec_point_t scalar_in[8];
    ec_point_52t vec_in[8];
    fp2_52t curve_A[8];
    fp2_52t A24plus[8];
    fp2_52t C24[8];
    digit_t scalar[8][7];
} xmul_vector_input_t;

typedef struct xmul_bench_case_t
{
    const char *name;
    unsigned lanes;
    void (*run)(const xmul_vector_input_t *in, ec_point_52t out[8]);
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
checksum_fp52(const fp52_t a)
{
    uint64_t acc = 0;

    for (int i = 0; i < FP52_LIMBS; i++) {
        acc = mix_u64(acc, a[i]);
    }

    return acc;
}

static uint64_t
checksum_fp2_52(const fp2_52t *a)
{
    return mix_u64(checksum_fp52(a->re), checksum_fp52(a->im));
}

static uint64_t
checksum_ec52_array(const ec_point_52t *P, unsigned len)
{
    uint64_t acc = 0;

    for (unsigned i = 0; i < len; i++) {
        acc = mix_u64(acc, checksum_fp2_52(&P[i].X));
        acc = mix_u64(acc, checksum_fp2_52(&P[i].Z));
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
fp2_64to52_local(fp2_52t *dst, const fp2_t *src)
{
    mp_64to52(&dst->re, &src->re);
    mp_64to52(&dst->im, &src->im);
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
    in->curve = CURVE_E0;
    AC_to_A24(&in->A24, &in->curve);

    copy_ec_point_local(&in->scalar_in[0], &BASIS_EVEN.P);
    copy_ec_point_local(&in->scalar_in[1], &BASIS_EVEN.Q);
    copy_ec_point_local(&in->scalar_in[2], &BASIS_EVEN.PmQ);
    copy_ec_point_local(&in->scalar_in[3], &BASIS_C.P);
    copy_ec_point_local(&in->scalar_in[4], &BASIS_C.Q);
    copy_ec_point_local(&in->scalar_in[5], &BASIS_C.PmQ);
    copy_ec_point_local(&in->scalar_in[6], &BASIS_EVEN.P);
    copy_ec_point_local(&in->scalar_in[7], &BASIS_C.Q);

    generate_deterministic_scalar_with_bits(in->scalar[0], XMUL_BENCH_BITS, seeds[0]);
    generate_deterministic_scalar_with_bits(in->scalar[1], XMUL_BENCH_BITS, seeds[1]);
    memcpy(in->scalar[2], in->scalar[0], sizeof(in->scalar[2]));
    memcpy(in->scalar[3], in->scalar[1], sizeof(in->scalar[3]));
    generate_deterministic_scalar_with_bits(in->scalar[4], XMUL_BENCH_BITS, seeds[2]);
    generate_deterministic_scalar_with_bits(in->scalar[5], XMUL_BENCH_BITS, seeds[3]);
    memcpy(in->scalar[6], in->scalar[4], sizeof(in->scalar[6]));
    memcpy(in->scalar[7], in->scalar[5], sizeof(in->scalar[7]));

    for (int i = 0; i < 8; i++) {
        ec64to52(&in->vec_in[i], &in->scalar_in[i]);
        fp2_64to52_local(&in->curve_A[i], &in->curve.A);
        fp2_64to52_local(&in->A24plus[i], &in->A24.x);
        fp2_64to52_local(&in->C24[i], &in->A24.z);
    }
}

static void
run_scalar_1x(const xmul_vector_input_t *in, ec_point_52t out[8])
{
    ec_point_t scalar_out;

    xMULv2(&scalar_out, &in->scalar_in[0], in->scalar[0], XMUL_BENCH_BITS, &in->A24);
    ec64to52(&out[0], &scalar_out);
}

static void
run_xmul_2x(const xmul_vector_input_t *in, ec_point_52t out[8])
{
    xMUL_2x4x1x1w(&out[0], &out[1],
                  &in->vec_in[0], &in->vec_in[1],
                  in->scalar[0], in->scalar[1],
                  XMUL_BENCH_BITS,
                  &in->curve_A[0], &in->curve_A[1]);
}

static void
run_xmul_4x1x1x2(const xmul_vector_input_t *in, ec_point_52t out[8])
{
    ec_point_52t tmp[4];

    memcpy(tmp, in->vec_in, sizeof(tmp));
    xMUL_4x1x1x2w(&tmp[0], &tmp[1], &tmp[2], &tmp[3],
                  in->scalar[0], in->scalar[1],
                  XMUL_BENCH_BITS,
                  &in->A24plus[0], &in->A24plus[2],
                  &in->C24[0], &in->C24[2]);
    memcpy(out, tmp, sizeof(tmp));
}

static void
run_xmul_4x2x1x1(const xmul_vector_input_t *in, ec_point_52t out[8])
{
    ec_point_52t tmp[4];

    memcpy(tmp, in->vec_in, sizeof(tmp));
    xMUL_4x2x1x1w(&tmp[0], &tmp[1], &tmp[2], &tmp[3],
                  in->scalar[0], in->scalar[1],
                  XMUL_BENCH_BITS,
                  &in->A24plus[0], &in->A24plus[2],
                  &in->C24[0], &in->C24[2]);
    memcpy(out, tmp, sizeof(tmp));
}

static void
run_xmul_8x(const xmul_vector_input_t *in, ec_point_52t out[8])
{
    xMUL_8x1x1x1w(out, in->vec_in, in->scalar, XMUL_BENCH_BITS, in->A24plus, in->C24);
}

static void
run_xmulv3_4x2x1x1(const xmul_vector_input_t *in, ec_point_52t out[8])
{
    ec_point_52t successor[4];

    xMULv3_4x2x1x1w(&out[0], &out[1], &out[2], &out[3],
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
    ec_point_52t vec_out[8] = { 0 };

    bench_case->run(in, vec_out);
    for (unsigned lane = 0; lane < bench_case->lanes; lane++) {
        ec_point_t scalar_out;
        ec_point_t vec_result;

        xMULv2(&scalar_out, &in->scalar_in[lane], in->scalar[lane],
               XMUL_BENCH_BITS, &in->A24);
        ec52to64(&vec_result, &vec_out[lane]);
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

    for (int i = 0; i < outer_loops; i++) {
        ec_point_52t out[8] = { 0 };
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            bench_case->run(in, out);
        }

        runs[i] = (uint64_t)cpucycles() - start;
        checksum = mix_u64(checksum, checksum_ec52_array(out, bench_case->lanes));
    }

    return checksum;
}

static double
median_per_call(uint64_t *runs, int outer_loops, int inner_loops)
{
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
        { "xMUL_4x1x1x2w", 4, run_xmul_4x1x1x2 },
        { "xMUL_4x2x1x1w", 4, run_xmul_4x2x1x1 },
        { "xMUL_8x1x1x1w", 8, run_xmul_8x },
        { "xMULv3_4x2x1x1w+succ", 4, run_xmulv3_4x2x1x1 },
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

    printf("xMUL vector bench: fixture=E0, bits=%d\n", XMUL_BENCH_BITS);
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
