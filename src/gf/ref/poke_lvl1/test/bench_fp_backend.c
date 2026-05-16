#include <bench.h>
#include <fp2.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define MAX_OUTER_LOOPS 64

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
    acc ^= x + 0x9e3779b97f4a7c15ULL + (acc << 6) + (acc >> 2);
    return acc;
}

static uint64_t
checksum_fp(const fp_t *x)
{
    uint64_t acc = 0;

    for (unsigned int i = 0; i < FP_LIMBS; i++) {
        acc = mix_u64(acc, (*x)[i]);
    }
    return acc;
}

static uint64_t
checksum_fp2(const fp2_t *x)
{
    return mix_u64(checksum_fp(&x->re), checksum_fp(&x->im));
}

static void
set_deterministic_fp(fp_t *x, uint64_t seed)
{
    fp_t t0, t1;

    fp_set_small(x, (digit_t)(seed ^ 0x9e3779b9u));
    fp_set_small(&t0, (digit_t)((seed >> 32) ^ 0x85ebca6bu));
    fp_add(x, x, &t0);
    fp_mul(x, x, x);

    fp_set_small(&t1, (digit_t)((seed * 0xbf58476d1ce4e5b9ULL) >> 32));
    fp_add(x, x, &t1);
    fp_mul(x, x, &t0);
}

static void
set_deterministic_fp2(fp2_t *x, uint64_t seed)
{
    set_deterministic_fp(&x->re, seed ^ 0x243f6a8885a308d3ULL);
    set_deterministic_fp(&x->im, seed ^ 0x13198a2e03707344ULL);
}

static void
print_result(const char *name, uint64_t runs[MAX_OUTER_LOOPS], int outer, int inner, uint64_t checksum)
{
    uint64_t total = 0;

    for (int i = 0; i < outer; i++) {
        total += runs[i];
    }
    qsort(runs, (size_t)outer, sizeof(runs[0]), cmp_u64);
    printf("  %-8s median=%9.2f avg=%9.2f %s checksum=%016llx\n",
           name,
           (double)runs[outer / 2] / inner,
           (double)total / ((double)outer * inner),
           BENCH_UNITS,
           (unsigned long long)checksum);
}

static void
bench_fp_mul(const fp_t *a, const fp_t *b, int outer, int inner)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    fp_t r;

    for (int i = 0; i < outer; i++) {
        fp_copy(&r, a);
        uint64_t t0 = (uint64_t)cpucycles();
        for (int j = 0; j < inner; j++) {
            fp_mul(&r, &r, b);
        }
        uint64_t t1 = (uint64_t)cpucycles();
        runs[i] = t1 - t0;
    }
    print_result("fp_mul", runs, outer, inner, checksum_fp(&r));
}

static void
bench_fp_sqr(const fp_t *a, int outer, int inner)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    fp_t r;

    for (int i = 0; i < outer; i++) {
        fp_copy(&r, a);
        uint64_t t0 = (uint64_t)cpucycles();
        for (int j = 0; j < inner; j++) {
            fp_sqr(&r, &r);
        }
        uint64_t t1 = (uint64_t)cpucycles();
        runs[i] = t1 - t0;
    }
    print_result("fp_sqr", runs, outer, inner, checksum_fp(&r));
}

static void
bench_fp_inv(const fp_t *a, int outer, int inner)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    fp_t r;

    for (int i = 0; i < outer; i++) {
        uint64_t t0 = (uint64_t)cpucycles();
        for (int j = 0; j < inner; j++) {
            fp_copy(&r, a);
            fp_inv(&r);
        }
        uint64_t t1 = (uint64_t)cpucycles();
        runs[i] = t1 - t0;
    }
    print_result("fp_inv", runs, outer, inner, checksum_fp(&r));
}

static void
bench_fp2_mul(const fp2_t *a, const fp2_t *b, int outer, int inner)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    fp2_t r;

    for (int i = 0; i < outer; i++) {
        fp2_copy(&r, a);
        uint64_t t0 = (uint64_t)cpucycles();
        for (int j = 0; j < inner; j++) {
            fp2_mul(&r, &r, b);
        }
        uint64_t t1 = (uint64_t)cpucycles();
        runs[i] = t1 - t0;
    }
    print_result("fp2_mul", runs, outer, inner, checksum_fp2(&r));
}

static void
bench_fp2_sqr(const fp2_t *a, int outer, int inner)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    fp2_t r;

    for (int i = 0; i < outer; i++) {
        fp2_copy(&r, a);
        uint64_t t0 = (uint64_t)cpucycles();
        for (int j = 0; j < inner; j++) {
            fp2_sqr(&r, &r);
        }
        uint64_t t1 = (uint64_t)cpucycles();
        runs[i] = t1 - t0;
    }
    print_result("fp2_sqr", runs, outer, inner, checksum_fp2(&r));
}

static void
bench_fp2_inv(const fp2_t *a, int outer, int inner)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    fp2_t r;

    for (int i = 0; i < outer; i++) {
        uint64_t t0 = (uint64_t)cpucycles();
        for (int j = 0; j < inner; j++) {
            fp2_copy(&r, a);
            fp2_inv(&r);
        }
        uint64_t t1 = (uint64_t)cpucycles();
        runs[i] = t1 - t0;
    }
    print_result("fp2_inv", runs, outer, inner, checksum_fp2(&r));
}

int
main(int argc, char **argv)
{
    int outer = argc > 1 ? atoi(argv[1]) : 15;
    int inner = argc > 2 ? atoi(argv[2]) : 100000;
    int inner_inv = argc > 3 ? atoi(argv[3]) : 1000;
    fp_t a, b;
    fp2_t x, y;

    if (outer <= 0 || outer > MAX_OUTER_LOOPS) {
        outer = 15;
    }
    if (inner <= 0) {
        inner = 100000;
    }
    if (inner_inv <= 0) {
        inner_inv = 1000;
    }

    set_deterministic_fp(&a, 0x0123456789abcdefULL);
    set_deterministic_fp(&b, 0xfedcba9876543210ULL);
    set_deterministic_fp2(&x, 0x0f1e2d3c4b5a6978ULL);
    set_deterministic_fp2(&y, 0x8877665544332211ULL);

#ifdef POKE_GF_BACKEND_RADIX52
    printf("GF backend: modarith52, FP_LIMBS=%d\n", FP_LIMBS);
#else
    printf("GF backend: fiat64, FP_LIMBS=%d\n", FP_LIMBS);
#endif
    printf("outer=%d inner=%d inner_inv=%d\n", outer, inner, inner_inv);
    bench_fp_mul(&a, &b, outer, inner);
    bench_fp_sqr(&a, outer, inner);
    bench_fp_inv(&a, outer, inner_inv);
    bench_fp2_mul(&x, &y, outer, inner);
    bench_fp2_sqr(&x, outer, inner);
    bench_fp2_inv(&x, outer, inner_inv);

    return 0;
}
