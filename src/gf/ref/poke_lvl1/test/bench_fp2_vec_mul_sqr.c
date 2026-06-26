#include "curve.h"
#include "fp431_vec.h"

#include <bench.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_OUTER_LOOPS 64

typedef struct {
    double median_call;
    double average_call;
    double median_fp2;
    double average_fp2;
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
mix_u64(uint64_t acc, uint64_t x)
{
    acc ^= x + 0x9e3779b97f4a7c15ULL + (acc << 6) + (acc >> 2);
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
checksum_fp8(const fp8_52 *a)
{
    uint64_t acc = 0;
    uint64_t lane[8];

    for (int i = 0; i < FP52_LIMBS; i++) {
        _mm512_storeu_si512((void *)lane, a->limb[i]);
        for (int j = 0; j < 8; j++) {
            acc = mix_u64(acc, lane[j]);
        }
    }

    return acc;
}

static uint64_t
checksum_vfp2_8(const vfp2_t *a)
{
    return mix_u64(checksum_fp8(&a->re), checksum_fp8(&a->im));
}

static void
set_deterministic_fp(fp_t *x, uint64_t seed)
{
    fp_t t0, t1;

    fp_set_small(x, (uint32_t)(seed ^ 0x9e3779b9u));
    fp_set_small(&t0, (uint32_t)((seed >> 32) ^ 0x85ebca6bu));
    fp_add(x, x, &t0);
    fp_mul(x, x, x);

    fp_set_small(&t1, (uint32_t)((seed * 0xbf58476d1ce4e5b9ULL) >> 32));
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
fp2_64to52_local(fp2_52t *dst, const fp2_t *src)
{
    mp_64to52(&dst->re, &src->re);
    mp_64to52(&dst->im, &src->im);
}

static void
pack_vfp2_8(vfp2_t *v, const fp2_52t a[8])
{
    fp52_t re[8], im[8];

    for (int i = 0; i < 8; i++) {
        memcpy(re[i], a[i].re, sizeof(fp52_t));
        memcpy(im[i], a[i].im, sizeof(fp52_t));
    }

    fp8_pack_8elements(&v->re, re);
    fp8_pack_8elements(&v->im, im);
}

static void
pack_fp2_4x2x1(fp8_52 *packed, const fp2_52t a[4])
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        packed->limb[i] = _SET(a[0].im[i], a[0].re[i],
                               a[1].im[i], a[1].re[i],
                               a[2].im[i], a[2].re[i],
                               a[3].im[i], a[3].re[i]);
    }
}

static bench_stats_t
make_stats(uint64_t runs[MAX_OUTER_LOOPS],
           uint64_t total,
           int outer_loops,
           int inner_loops,
           int logical_fp2,
           uint64_t checksum)
{
    bench_stats_t stats;

    qsort(runs, (size_t)outer_loops, sizeof(runs[0]), cmp_u64);
    stats.median_call = (double)runs[outer_loops / 2] / inner_loops;
    stats.average_call = (double)total / ((double)outer_loops * inner_loops);
    stats.median_fp2 = stats.median_call / logical_fp2;
    stats.average_fp2 = stats.average_call / logical_fp2;
    stats.checksum = checksum;

    return stats;
}

static bench_stats_t
bench_scalar_mul(const fp2_t *a, const fp2_t *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp2_t r;

    for (int i = 0; i < outer_loops; i++) {
        fp2_copy(&r, a);
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp2_mul(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    return make_stats(runs, total, outer_loops, inner_loops, 1, checksum_fp2(&r));
}

static bench_stats_t
bench_scalar_sqr(const fp2_t *a, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp2_t r;

    for (int i = 0; i < outer_loops; i++) {
        fp2_copy(&r, a);
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp2_sqr(&r, &r);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    return make_stats(runs, total, outer_loops, inner_loops, 1, checksum_fp2(&r));
}

static bench_stats_t
bench_8x1x1_mul(const vfp2_t *a, const vfp2_t *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    vfp2_t r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp2_mul_8x1x1w(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    return make_stats(runs, total, outer_loops, inner_loops, 8, checksum_vfp2_8(&r));
}

static bench_stats_t
bench_8x1x1_sqr(const vfp2_t *a, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    vfp2_t r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp2_sqr_8x1x1w(&r, &r);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    return make_stats(runs, total, outer_loops, inner_loops, 8, checksum_vfp2_8(&r));
}

static bench_stats_t
bench_4x2x1_mul(const fp8_52 *a, const fp8_52 *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp8_52 r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp2_mul_4x2x1w(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    return make_stats(runs, total, outer_loops, inner_loops, 4, checksum_fp8(&r));
}

static bench_stats_t
bench_4x2x1_sqr(const fp8_52 *a, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp8_52 r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp2_sqr_4x2x1w(&r, &r);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    return make_stats(runs, total, outer_loops, inner_loops, 4, checksum_fp8(&r));
}

static void
print_header(void)
{
    printf("  %-3s %-20s %5s %12s %12s %12s %12s %10s %s\n",
           "op",
           "implementation",
           "lanes",
           "call_med",
           "call_avg",
           "fp2_med",
           "fp2_avg",
           "vs_ref",
           "checksum");
}

static void
print_row(const char *op,
          const char *implementation,
          int lanes,
          const bench_stats_t *stats,
          double ref_median_fp2)
{
    const double speedup = ref_median_fp2 / stats->median_fp2;

    printf("  %-3s %-20s %5d %12.2f %12.2f %12.2f %12.2f %9.2fx %016llx\n",
           op,
           implementation,
           lanes,
           stats->median_call,
           stats->average_call,
           stats->median_fp2,
           stats->average_fp2,
           speedup,
           (unsigned long long)stats->checksum);
}

int
main(int argc, char **argv)
{
    int outer_loops = 20;
    int inner_loops = 100000;
    fp2_t a64[8], b64[8];
    fp2_52t a52[8], b52[8];
    vfp2_t a8, b8;
    fp8_52 a4, b4;

    if (argc > 1) {
        outer_loops = atoi(argv[1]);
    }
    if (argc > 2) {
        inner_loops = atoi(argv[2]);
    }
    if (outer_loops <= 0 || outer_loops > MAX_OUTER_LOOPS) {
        outer_loops = 20;
    }
    if (inner_loops <= 0) {
        inner_loops = 100000;
    }

    for (int i = 0; i < 8; i++) {
        set_deterministic_fp2(&a64[i], 0x243f6a8885a308d3ULL + (uint64_t)i);
        set_deterministic_fp2(&b64[i], 0x13198a2e03707344ULL + (uint64_t)i);
        fp2_64to52_local(&a52[i], &a64[i]);
        fp2_64to52_local(&b52[i], &b64[i]);
    }

    pack_vfp2_8(&a8, a52);
    pack_vfp2_8(&b8, b52);
    pack_fp2_4x2x1(&a4, a52);
    pack_fp2_4x2x1(&b4, b52);

    bench_stats_t scalar_mul = bench_scalar_mul(&a64[0], &b64[0], inner_loops, outer_loops);
    bench_stats_t scalar_sqr = bench_scalar_sqr(&a64[0], inner_loops, outer_loops);
    bench_stats_t mul4 = bench_4x2x1_mul(&a4, &b4, inner_loops, outer_loops);
    bench_stats_t sqr4 = bench_4x2x1_sqr(&a4, inner_loops, outer_loops);
    bench_stats_t mul8 = bench_8x1x1_mul(&a8, &b8, inner_loops, outer_loops);
    bench_stats_t sqr8 = bench_8x1x1_sqr(&a8, inner_loops, outer_loops);

    printf("fp2 vec mul/sqr benchmark\n");
    printf("  loops: outer=%d inner=%d\n", outer_loops, inner_loops);
    printf("  units: %s\n", BENCH_UNITS);
    printf("  baseline: ref scalar fp2_mul/fp2_sqr, one logical fp2 per call\n");
    printf("  note: vector fp2 columns divide one packed call by active fp2 lanes\n\n");

    print_header();
    print_row("mul", "fp2_mul", 1, &scalar_mul, scalar_mul.median_fp2);
    print_row("mul", "fp2_mul_4x2x1w", 4, &mul4, scalar_mul.median_fp2);
    print_row("mul", "fp2_mul_8x1x1w", 8, &mul8, scalar_mul.median_fp2);
    print_row("sqr", "fp2_sqr", 1, &scalar_sqr, scalar_sqr.median_fp2);
    print_row("sqr", "fp2_sqr_4x2x1w", 4, &sqr4, scalar_sqr.median_fp2);
    print_row("sqr", "fp2_sqr_8x1x1w", 8, &sqr8, scalar_sqr.median_fp2);

    return 0;
}
