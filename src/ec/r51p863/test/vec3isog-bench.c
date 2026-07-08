#include <bench.h>
#include <curve.h>
#include <curve_extras.h>
#include <ec_params.h>
#include <endomorphism_action.h>
#include <torsion_constants.h>

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DEFAULT_OUTER_LOOPS 20
#define DEFAULT_INNER_LOOPS 1
#define MAX_OUTER_LOOPS 200
#define EVAL_POINTS 6

typedef void (*vec3isog_fn)(ec_point_51t *R,
                            ec_point_51t *A24,
                            ec_point_51t *pts,
                            unsigned e);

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
                         unsigned e)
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
checksum_fp2_51(const fp2_51t *a)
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

    for (int i = 0; i < outer_loops; i++) {
        ec_curve_t image;
        ec_point_t pts[EVAL_POINTS];
        const uint64_t start = (uint64_t)cpucycles();

        for (int j = 0; j < inner_loops; j++) {
            ec_isog_odd_t isog = in->isog;

            copy_points(pts, in->scalar_pts, EVAL_POINTS);
            ec_eval_three(&image, &isog, pts, EVAL_POINTS);
        }

        runs[i] = (uint64_t)cpucycles() - start;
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

    for (int i = 0; i < outer_loops; i++) {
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

        runs[i] = (uint64_t)cpucycles() - start;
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
