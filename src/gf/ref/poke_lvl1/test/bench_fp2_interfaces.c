#include "curve.h"

#include <bench.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_OUTER_LOOPS 32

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
pack_vfp2_4(vfp2_4t *v, const fp2_52t a[4])
{
    fp52_t re[4], im[4];

    for (int i = 0; i < 4; i++) {
        memcpy(re[i], a[i].re, sizeof(fp52_t));
        memcpy(im[i], a[i].im, sizeof(fp52_t));
    }

    fp4_pack_4elements(&v->re, re);
    fp4_pack_4elements(&v->im, im);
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

static void
pack_fp2_2x4x1(fp8_52 *packed, const fp2_52t a[2])
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        packed->limb[i] = _SET(0, a[1].im[i], 0, a[1].re[i],
                               0, a[0].im[i], 0, a[0].re[i]);
    }
}

static void
pack_fp2_2x2x2(fp4_52 *packed, const fp2_52t *high, const fp2_52t *low)
{
    for (int i = 0; i < 5; i++) {
        packed->zmm[i] = _SET(
            (i + 5 < FP52_LIMBS ? high->im[i + 5] : 0), high->im[i],
            (i + 5 < FP52_LIMBS ? high->re[i + 5] : 0), high->re[i],
            (i + 5 < FP52_LIMBS ? low->im[i + 5] : 0), low->im[i],
            (i + 5 < FP52_LIMBS ? low->re[i + 5] : 0), low->re[i]);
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
checksum_fp4(const fp4_52 *a)
{
    uint64_t acc = 0;
    uint64_t lane[8];

    for (int i = 0; i < 5; i++) {
        _mm512_storeu_si512((void *)lane, a->zmm[i]);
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

static uint64_t
checksum_vfp2_4(const vfp2_4t *a)
{
    return mix_u64(checksum_fp4(&a->re), checksum_fp4(&a->im));
}

static void
print_result(const char *name,
             const char *op,
             int logical_fp2,
             uint64_t runs[MAX_OUTER_LOOPS],
             uint64_t total,
             int outer_loops,
             int inner_loops,
             uint64_t checksum)
{
    qsort(runs, (size_t)outer_loops, sizeof(runs[0]), cmp_u64);

    const double median_per_call = (double)runs[outer_loops / 2] / inner_loops;
    const double average_per_call = (double)total / (outer_loops * inner_loops);
    const double median_per_fp2 = median_per_call / logical_fp2;
    const double average_per_fp2 = average_per_call / logical_fp2;

    printf("  %-19s %-3s call median=%9.2f avg=%9.2f %s | fp2 median=%9.2f avg=%9.2f | checksum=%016llx\n",
           name,
           op,
           median_per_call,
           average_per_call,
           BENCH_UNITS,
           median_per_fp2,
           average_per_fp2,
           (unsigned long long)checksum);
}

static void
bench_scalar_add(const fp2_t *a, const fp2_t *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp2_t r;

    for (int i = 0; i < outer_loops; i++) {
        fp2_copy(&r, a);
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp2_add(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp2_add", "add", 1, runs, total, outer_loops, inner_loops, checksum_fp2(&r));
}

static void
bench_scalar_sub(const fp2_t *a, const fp2_t *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp2_t r;

    for (int i = 0; i < outer_loops; i++) {
        fp2_copy(&r, a);
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp2_sub(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp2_sub", "sub", 1, runs, total, outer_loops, inner_loops, checksum_fp2(&r));
}

static void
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

    print_result("fp2_mul", "mul", 1, runs, total, outer_loops, inner_loops, checksum_fp2(&r));
}

static void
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

    print_result("fp2_sqr", "sqr", 1, runs, total, outer_loops, inner_loops, checksum_fp2(&r));
}

static void
bench_8x1x1_add(const vfp2_t *a, const vfp2_t *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    vfp2_t r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp2_add_8x1x1w(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp2_add_8x1x1w", "add", 8, runs, total, outer_loops, inner_loops, checksum_vfp2_8(&r));
}

static void
bench_8x1x1_sub(const vfp2_t *a, const vfp2_t *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    vfp2_t r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp2_sub_8x1x1w(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp2_sub_8x1x1w", "sub", 8, runs, total, outer_loops, inner_loops, checksum_vfp2_8(&r));
}

static void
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

    print_result("fp2_mul_8x1x1w", "mul", 8, runs, total, outer_loops, inner_loops, checksum_vfp2_8(&r));
}

static void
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

    print_result("fp2_sqr_8x1x1w", "sqr", 8, runs, total, outer_loops, inner_loops, checksum_vfp2_8(&r));
}

static void
bench_4x1x2_add(const vfp2_4t *a, const vfp2_4t *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    vfp2_4t r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp2_add_4x1x2w(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp2_add_4x1x2w", "add", 4, runs, total, outer_loops, inner_loops, checksum_vfp2_4(&r));
}

static void
bench_4x1x2_sub(const vfp2_4t *a, const vfp2_4t *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    vfp2_4t r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp2_sub_4x1x2w(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp2_sub_4x1x2w", "sub", 4, runs, total, outer_loops, inner_loops, checksum_vfp2_4(&r));
}

static void
bench_4x1x2_mul(const vfp2_4t *a, const vfp2_4t *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    vfp2_4t r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp2_mul_4x1x2w(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp2_mul_4x1x2w", "mul", 4, runs, total, outer_loops, inner_loops, checksum_vfp2_4(&r));
}

static void
bench_4x1x2_sqr(const vfp2_4t *a, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    vfp2_4t r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp2_sqr_4x1x2w(&r, &r);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp2_sqr_4x1x2w", "sqr", 4, runs, total, outer_loops, inner_loops, checksum_vfp2_4(&r));
}

static void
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

    print_result("fp2_mul_4x2x1w", "mul", 4, runs, total, outer_loops, inner_loops, checksum_fp8(&r));
}

static void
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

    print_result("fp2_sqr_4x2x1w", "sqr", 4, runs, total, outer_loops, inner_loops, checksum_fp8(&r));
}

static void
bench_2x4x1_add(const fp8_52 *a, const fp8_52 *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp8_52 r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp2_add_2x4x1w(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp2_add_2x4x1w", "add", 2, runs, total, outer_loops, inner_loops, checksum_fp8(&r));
}

static void
bench_2x4x1_sub(const fp8_52 *a, const fp8_52 *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp8_52 r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp2_sub_2x4x1w(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp2_sub_2x4x1w", "sub", 2, runs, total, outer_loops, inner_loops, checksum_fp8(&r));
}

static void
bench_2x4x1_mul(const fp8_52 *a, const fp8_52 *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp8_52 r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp2_mul_2x4x1w(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp2_mul_2x4x1w", "mul", 2, runs, total, outer_loops, inner_loops, checksum_fp8(&r));
}

static void
bench_2x4x1_sqr(const fp8_52 *a, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp8_52 r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp2_sqr_2x4x1w(&r, &r);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp2_sqr_2x4x1w", "sqr", 2, runs, total, outer_loops, inner_loops, checksum_fp8(&r));
}

static void
bench_2x2x2_mul(const fp4_52 *a, const fp4_52 *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp4_52 r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp2_mul_2x2x2w(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp2_mul_2x2x2w", "mul", 2, runs, total, outer_loops, inner_loops, checksum_fp4(&r));
}

static void
bench_2x2x2_sqr(const fp4_52 *a, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp4_52 r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp2_sqr_2x2x2w(&r, &r);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp2_sqr_2x2x2w", "sqr", 2, runs, total, outer_loops, inner_loops, checksum_fp4(&r));
}

int
main(int argc, char **argv)
{
    int inner_loops = 100000;
    int outer_loops = 20;
    fp2_t a64[8], b64[8];
    fp2_52t a52[8], b52[8];
    vfp2_t a8, b8;
    vfp2_4t a4, b4;
    fp8_52 a_4x2x1, b_4x2x1;
    fp8_52 a_2x4x1, b_2x4x1;
    fp4_52 a_2x2x2, b_2x2x2;

    if (argc > 1) {
        inner_loops = atoi(argv[1]);
    }
    if (argc > 2) {
        outer_loops = atoi(argv[2]);
    }
    if (inner_loops <= 0) {
        inner_loops = 100000;
    }
    if (outer_loops <= 0 || outer_loops > MAX_OUTER_LOOPS) {
        outer_loops = 20;
    }

    for (int i = 0; i < 8; i++) {
        set_deterministic_fp2(&a64[i], 0x243f6a8885a308d3ULL + (uint64_t)i);
        set_deterministic_fp2(&b64[i], 0x13198a2e03707344ULL + (uint64_t)i);
        fp2_64to52_local(&a52[i], &a64[i]);
        fp2_64to52_local(&b52[i], &b64[i]);
    }

    pack_vfp2_8(&a8, a52);
    pack_vfp2_8(&b8, b52);
    pack_vfp2_4(&a4, a52);
    pack_vfp2_4(&b4, b52);
    pack_fp2_4x2x1(&a_4x2x1, a52);
    pack_fp2_4x2x1(&b_4x2x1, b52);
    pack_fp2_2x4x1(&a_2x4x1, a52);
    pack_fp2_2x4x1(&b_2x4x1, b52);
    pack_fp2_2x2x2(&a_2x2x2, &a52[1], &a52[0]);
    pack_fp2_2x2x2(&b_2x2x2, &b52[1], &b52[0]);

    printf("fp2 interface benchmark\n");
    printf("  loops: outer=%d inner=%d\n", outer_loops, inner_loops);
    printf("  units: %s\n", BENCH_UNITS);
    printf("  note: vector fp2 mul/sqr rows accept lazy inputs below 4p and return below 2p.\n");
    printf("  note: 2x4x1 rows use one fp8_52 with active lanes 0/2/4/6.\n\n");

    bench_scalar_add(&a64[0], &b64[0], inner_loops, outer_loops);
    bench_scalar_sub(&a64[0], &b64[0], inner_loops, outer_loops);
    bench_scalar_mul(&a64[0], &b64[0], inner_loops, outer_loops);
    bench_scalar_sqr(&a64[0], inner_loops, outer_loops);
    bench_8x1x1_add(&a8, &b8, inner_loops, outer_loops);
    bench_8x1x1_sub(&a8, &b8, inner_loops, outer_loops);
    bench_8x1x1_mul(&a8, &b8, inner_loops, outer_loops);
    bench_8x1x1_sqr(&a8, inner_loops, outer_loops);
    bench_4x1x2_add(&a4, &b4, inner_loops, outer_loops);
    bench_4x1x2_sub(&a4, &b4, inner_loops, outer_loops);
    bench_4x1x2_mul(&a4, &b4, inner_loops, outer_loops);
    bench_4x1x2_sqr(&a4, inner_loops, outer_loops);
    bench_4x2x1_mul(&a_4x2x1, &b_4x2x1, inner_loops, outer_loops);
    bench_4x2x1_sqr(&a_4x2x1, inner_loops, outer_loops);
    bench_2x4x1_add(&a_2x4x1, &b_2x4x1, inner_loops, outer_loops);
    bench_2x4x1_sub(&a_2x4x1, &b_2x4x1, inner_loops, outer_loops);
    bench_2x4x1_mul(&a_2x4x1, &b_2x4x1, inner_loops, outer_loops);
    bench_2x4x1_sqr(&a_2x4x1, inner_loops, outer_loops);
    bench_2x2x2_mul(&a_2x2x2, &b_2x2x2, inner_loops, outer_loops);
    bench_2x2x2_sqr(&a_2x2x2, inner_loops, outer_loops);

    return 0;
}
