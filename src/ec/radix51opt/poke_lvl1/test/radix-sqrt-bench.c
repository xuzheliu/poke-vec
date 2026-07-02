#include "curve.h"

#include <bench.h>
#include <endomorphism_action.h>
#include <ec_params.h>
#include <fp2.h>

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define DEFAULT_OUTER_LOOPS 31
#define DEFAULT_INNER_LOOPS 200
#define BENCH_INPUTS 4

void bench_fp2_51_sqrt(fp2_51t *x);
void bench_recover_y51(fp2_51t *y, const fp2_51t *x, const fp2_51t *A);
void bench_rhs51(fp2_51t *rhs, const fp2_51t *x, const fp2_51t *A);
void bench_fp2_51_square(fp2_51t *out, const fp2_51t *in);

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
checksum_fp2_51(const fp2_51t *a)
{
    uint64_t acc = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        acc = mix_u64(acc, a->re[i]);
        acc = mix_u64(acc, a->im[i]);
    }
    return acc;
}

static void
fp2_64to51_local(fp2_51t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

static void
fp2_51to64_local(fp2_t *dst, const fp2_51t *src)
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
init_inputs(fp2_t A64[1], fp2_t x64[BENCH_INPUTS], fp2_51t A51[1], fp2_51t x51[BENCH_INPUTS])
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
    fp2_51t A51, x51[BENCH_INPUTS], y51, sq51, rhs51_value;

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
    fp2_51t A51, x51[BENCH_INPUTS];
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
    fp2_51t A51, x51[BENCH_INPUTS], y;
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
    fp2_51t A51, x51[BENCH_INPUTS], y51;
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
    fp2_51t A51, x51[BENCH_INPUTS];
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
    fp2_51t A51, x51[BENCH_INPUTS], rhs[BENCH_INPUTS], y;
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
