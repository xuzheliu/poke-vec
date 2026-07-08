#include <bench.h>
#include <curve.h>
#include <ec.h>
#include <endomorphism_action.h>

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DEFAULT_OUTER_LOOPS 20
#define DEFAULT_INNER_LOOPS 10
#define MAX_OUTER_LOOPS 200
#define SCALAR_WORDS NWORDS_FIELD
#define LADDER3PT_BENCH_BITS ((size_t)SCALAR_WORDS * RADIX)

typedef struct {
    ec_curve_t curve;
    ec_point_t p;
    ec_point_t q;
    ec_point_t pmq;
    ec_point_52t p52;
    ec_point_52t q52;
    ec_point_52t pmq52;
    fp2_52t a52;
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
checksum_ec52_array(const ec_point_52t *p, unsigned len)
{
    uint64_t acc = 0;

    for (unsigned i = 0; i < len; i++) {
        acc = mix_u64(acc, checksum_fp2_52(&p[i].X));
        acc = mix_u64(acc, checksum_fp2_52(&p[i].Z));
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
fp2_64to52_local(fp2_52t *dst, const fp2_t *src)
{
    mp_64to52(&dst->re, &src->re);
    mp_64to52(&dst->im, &src->im);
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
    in->curve = CURVE_E0;
    ec_curve_normalize_A24(&in->curve);

    copy_ec_point_local(&in->p, &BASIS_THREE.P);
    copy_ec_point_local(&in->q, &BASIS_THREE.Q);
    copy_ec_point_local(&in->pmq, &BASIS_THREE.PmQ);
    ec64to52(&in->p52, &in->p);
    ec64to52(&in->q52, &in->q);
    ec64to52(&in->pmq52, &in->pmq);
    fp2_64to52_local(&in->a52, &in->curve.A);
    generate_deterministic_scalar(in->scalar, UINT64_C(0x6a09e667f3bcc909));
}

static int
check_vector_against_ref(const ladder3pt_input_t *in)
{
    ec_point_t ref[2];
    ec_point_t got[2];
    ec_point_52t got52[2];

    ec_ladder3pt(&ref[0], (digit_t *)in->scalar, &in->p, &in->q, &in->pmq, &in->curve);
    ec_ladder3pt(&ref[1], (digit_t *)in->scalar, &in->q, &in->p, &in->pmq, &in->curve);
    ladder3pt_2x4x1x1w(&got52[0], &got52[1],
                       &in->p52, &in->q52, &in->pmq52,
                       &in->q52, &in->p52, &in->pmq52,
                       (fp2_52t *)&in->a52, (fp2_52t *)&in->a52,
                       in->scalar, LADDER3PT_BENCH_BITS);
    ec52to64(&got[0], &got52[0]);
    ec52to64(&got[1], &got52[1]);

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

    for (int i = 0; i < outer_loops; i++) {
        ec_point_t out;
        ec_point_52t out52;
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            ec_ladder3pt(&out, (digit_t *)in->scalar, &in->p, &in->q, &in->pmq, &in->curve);
        }

        runs[i] = (uint64_t)cpucycles() - start;
        total += runs[i];
        ec64to52(&out52, &out);
        checksum = mix_u64(checksum, checksum_ec52_array(&out52, 1));
    }

    return make_stats(runs, total, outer_loops, inner_loops, 1, checksum);
}

static bench_stats_t
bench_ref_2calls(const ladder3pt_input_t *in, int outer_loops, int inner_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = 0; i < outer_loops; i++) {
        ec_point_t out[2];
        ec_point_52t out52[2];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            ec_ladder3pt(&out[0], (digit_t *)in->scalar, &in->p, &in->q, &in->pmq, &in->curve);
            ec_ladder3pt(&out[1], (digit_t *)in->scalar, &in->q, &in->p, &in->pmq, &in->curve);
        }

        runs[i] = (uint64_t)cpucycles() - start;
        total += runs[i];
        ec64to52(&out52[0], &out[0]);
        ec64to52(&out52[1], &out[1]);
        checksum = mix_u64(checksum, checksum_ec52_array(out52, 2));
    }

    return make_stats(runs, total, outer_loops, inner_loops, 2, checksum);
}

static bench_stats_t
bench_vec_2x(const ladder3pt_input_t *in, int outer_loops, int inner_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    uint64_t checksum = 0;

    for (int i = 0; i < outer_loops; i++) {
        ec_point_52t out[2];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            ladder3pt_2x4x1x1w(&out[0], &out[1],
                               &in->p52, &in->q52, &in->pmq52,
                               &in->q52, &in->p52, &in->pmq52,
                               (fp2_52t *)&in->a52, (fp2_52t *)&in->a52,
                               in->scalar, LADDER3PT_BENCH_BITS);
        }

        runs[i] = (uint64_t)cpucycles() - start;
        total += runs[i];
        checksum = mix_u64(checksum, checksum_ec52_array(out, 2));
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

    printf("ladder3pt vector bench: fixture=E0 BASIS_THREE, bits=%zu\n",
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
