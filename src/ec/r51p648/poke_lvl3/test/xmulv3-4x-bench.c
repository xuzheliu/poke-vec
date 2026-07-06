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
#define XMULV3_BENCH_BITS POWER_OF_2
#define XMULV3_BENCH_WORDS ((XMULV3_BENCH_BITS + 63) / 64)

typedef struct xmulv3_4x_input_t
{
    ec_curve_t curve;
    ec_point_t scalar_in[4];
    ec_point_51t vec_in[4];
    fp2_51t A24_51;
    fp2_51t C24_51;
    digit_t w1[NWORDS_ORDER];
    digit_t w2[NWORDS_ORDER];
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

    memset(scalar, 0, NWORDS_ORDER * sizeof(digit_t));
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
checksum_ec_array(const ec_point_t *P, int len)
{
    uint64_t acc = 0;

    for (int i = 0; i < len; i++) {
        acc = mix_u64(acc, checksum_ec_projective(&P[i]));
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
fp2_64to51_local(fp2_51t *dst, const fp2_t *src)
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

    generate_deterministic_scalar_with_bits(in->w1, XMULV3_BENCH_BITS, UINT64_C(0x7e11c0d97a42f531));
    generate_deterministic_scalar_with_bits(in->w2, XMULV3_BENCH_BITS, UINT64_C(0x5a88f91de063b72d));
}

static void
run_scalar_4x(const xmulv3_4x_input_t *in, ec_point_t out[4], ec_point_t outp[4])
{
    xMULv3(&out[0], &outp[0], &in->scalar_in[0], in->w1, XMULV3_BENCH_WORDS, &in->curve);
    xMULv3(&out[1], &outp[1], &in->scalar_in[1], in->w2, XMULV3_BENCH_WORDS, &in->curve);
    xMULv3(&out[2], &outp[2], &in->scalar_in[2], in->w1, XMULV3_BENCH_WORDS, &in->curve);
    xMULv3(&out[3], &outp[3], &in->scalar_in[3], in->w2, XMULV3_BENCH_WORDS, &in->curve);
}

static void
run_vector_4x(const xmulv3_4x_input_t *in, ec_point_t out[4], ec_point_t outp[4])
{
    ec_point_51t vec_out[4];
    ec_point_51t vec_outp[4];

    xMULv3_4x2x1x1w(&vec_out[0], &vec_out[1], &vec_out[2], &vec_out[3],
                    &vec_outp[0], &vec_outp[1], &vec_outp[2], &vec_outp[3],
                    &in->vec_in[0], &in->vec_in[1], &in->vec_in[2], &in->vec_in[3],
                    in->w1, in->w2, XMULV3_BENCH_BITS,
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

    for (int i = 0; i < outer_loops; i++) {
        ec_point_t out[4], outp[4];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            run_scalar_4x(in, out, outp);
        }

        runs[i] = (uint64_t)cpucycles() - start;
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

    for (int i = 0; i < outer_loops; i++) {
        ec_point_t out[4], outp[4];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            run_vector_4x(in, out, outp);
        }

        runs[i] = (uint64_t)cpucycles() - start;
        checksum = mix_u64(checksum, checksum_ec_array(out, 4));
        checksum = mix_u64(checksum, checksum_ec_array(outp, 4));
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

    printf("xMULv3 4x bench: fixture=E0 BASIS_EVEN.P/Q/P/Q, bits=%d\n", XMULV3_BENCH_BITS);
    printf("outer=%d inner=%d units=%s\n", outer_loops, inner_loops, BENCH_UNITS);
    printf("timings compare 4 scalar xMULv3 calls against 1 vector xMULv3_4x2x1x1w call\n");
    printf("  %-24s median=%12.2f avg=%12.2f per_lane=%12.2f checksum=%016llx\n",
           "scalar_xMULv3_4calls",
           scalar_median,
           scalar_average,
           scalar_median / 4.0,
           (unsigned long long)scalar_checksum);
    printf("  %-24s median=%12.2f avg=%12.2f per_lane=%12.2f speedup=%6.3fx checksum=%016llx\n",
           "vector_xMULv3_4x2x1x1w",
           vector_median,
           vector_average,
           vector_median / 4.0,
           scalar_median / vector_median,
           (unsigned long long)vector_checksum);

    return 0;
}
