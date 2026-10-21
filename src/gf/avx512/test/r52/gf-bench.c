#include <bench.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint64_t
checksum(const void *input, size_t bytes)
{
    const unsigned char *p = input;
    uint64_t acc = 0, word;

    for (size_t i = 0; i < bytes; i += sizeof(word)) {
        memcpy(&word, p + i, sizeof(word));
        acc ^= word + UINT64_C(0x9e3779b97f4a7c15) + (acc << 6) + (acc >> 2);
    }
    return acc;
}

#ifdef POKE_TEST_RADIX52
#include "curve.h"
#include "fp431_vec.h"

#define MAX_OUTER_LOOPS 32

int gf_check(const fp2_t a[8], const fp2_t b[8]);

static void
fp_seed(fp_t *x, uint64_t seed)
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
bench_result(const char *unit, const char *name, const char *op, int lanes,
             uint64_t runs[MAX_OUTER_LOOPS],
             int outer_loops, int inner_loops, uint64_t checksum)
{
    bench_samples(name, runs, outer_loops, inner_loops);
    const double average_per_call = bench_mean(runs, outer_loops) / inner_loops;
    const double median_per_call = bench_median(runs, outer_loops) / inner_loops;
    const double median_per_fp = median_per_call / lanes;
    const double average_per_fp = average_per_call / lanes;

    printf("  %-20s %-3s call median=%9.2f avg=%9.2f %s | %s median=%9.2f avg=%9.2f | checksum=%016llx\n",
           name,
           op,
           median_per_call,
           average_per_call,
           BENCH_UNITS,
           unit,
           median_per_fp,
           average_per_fp,
           (unsigned long long)checksum);
}


static int
fp_bench(int argc, char **argv)
{
    int inner_loops = 100000;
    int outer_loops = 20;
    fp_t a64[8], b64[8];
    fp52_t a52[8], b52[8];
    fp8_52 a8, b8;
    fp4_52 a4, b4;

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
        fp_seed(&a64[i], 0x243f6a8885a308d3ULL + (uint64_t)i);
        fp_seed(&b64[i], 0x13198a2e03707344ULL + (uint64_t)i);
        mp_64to52((&a52[i]), (&a64[i]));
        mp_64to52((&b52[i]), (&b64[i]));
    }

    fp2_t check_a[8] = {0}, check_b[8] = {0};
    for (int i = 0; i < 8; i++) {
        fp_copy(&check_a[i].re, &a64[i]);
        fp_copy(&check_b[i].re, &b64[i]);
    }
    if (!gf_check(check_a, check_b)) return 1;

    fp8_pack_8elements((&a8), (a52));
    fp8_pack_8elements((&b8), (b52));
    fp4_pack_4elements((&a4), (a52));
    fp4_pack_4elements((&b4), (b52));

    printf("fp interface benchmark\n");
    printf("benchmark backend=r52p431 samples=%d inner=%d warmup=%d "
           "statistic=mean,median unit=%s\n", outer_loops, inner_loops,
           BENCH_WARMUP, BENCH_UNITS);
    printf("  note: fp8/fp4 vector rows are normalized by logical field lanes.\n\n");

    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp_t r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            fp_copy(&r, &a64[0]);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp_add(&r, &r, &b64[0]);
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp", "fp_add", "add", 1, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp_t r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            fp_copy(&r, &a64[0]);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp_sub(&r, &r, &b64[0]);
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp", "fp_sub", "sub", 1, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp_t r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            fp_copy(&r, &a64[0]);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp_mul(&r, &r, &b64[0]);
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp", "fp_mul", "mul", 1, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp_t r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            fp_copy(&r, &a64[0]);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp_sqr(&r, &r);
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp", "fp_sqr", "sqr", 1, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp_t r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp_frommont(&r, &a64[0]);
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp", "fp_frommont", "redc", 1, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp8_52 r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            r = *(&a8);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fpmul_mont_8x1w(&r, &r, (&b8));
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp", "fp8_mont_mul", "mul", 8, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        __m512i z[19];
        fp8_52 r;

        fp8_mul_product(z, (&a8), (&b8));
        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp8_rdc(&r, z);
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp", "fp8_rdc", "redc", 8, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp8_52 r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            r = *(&a8);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fpmul_mont_8x1w(&r, &r, &r);
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp", "fp8_mont_mul_self", "mul", 8, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp8_52 r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            r = *(&a8);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp8_montgomery_sqr(&r, &r);
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp", "fp8_mont_sqr", "sqr", 8, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp4_52 r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            r = *(&a4);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp4_mont_mul(&r, &r, (&b4));
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp", "fp4_mont_mul", "mul", 4, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        __m512i z[19];
        fp4_52 r;

        fp4_mul_product(z, (&a4), (&b4));
        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp4_rdc(&r, z);
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp", "fp4_rdc", "redc", 4, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp4_52 r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            r = *(&a4);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp4_montgomery_sqr(&r, &r);
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp", "fp4_mont_sqr", "sqr", 4, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }

    return 0;
}


static void
fp2_seed(fp2_t *x, uint64_t seed)
{
    fp_seed(&x->re, seed ^ 0x243f6a8885a308d3ULL);
    fp_seed(&x->im, seed ^ 0x13198a2e03707344ULL);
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

static int
fp2_bench(int argc, char **argv)
{
    int inner_loops = 100000;
    int outer_loops = 20;
    fp2_t a64[8], b64[8];
    fp2_52t a52[8], b52[8];
    vfp2_t a8, b8;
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
        fp2_seed(&a64[i], 0x243f6a8885a308d3ULL + (uint64_t)i);
        fp2_seed(&b64[i], 0x13198a2e03707344ULL + (uint64_t)i);
        mp_64to52(&a52[i].re, &a64[i].re);
        mp_64to52(&a52[i].im, &a64[i].im);
        mp_64to52(&b52[i].re, &b64[i].re);
        mp_64to52(&b52[i].im, &b64[i].im);
    }

    if (!gf_check(a64, b64)) return 1;

    pack_vfp2_8(&a8, a52);
    pack_vfp2_8(&b8, b52);
    pack_fp2_4x2x1(&a_4x2x1, a52);
    pack_fp2_4x2x1(&b_4x2x1, b52);
    pack_fp2_2x4x1(&a_2x4x1, a52);
    pack_fp2_2x4x1(&b_2x4x1, b52);
    pack_fp2_2x2x2(&a_2x2x2, &a52[1], &a52[0]);
    pack_fp2_2x2x2(&b_2x2x2, &b52[1], &b52[0]);

    printf("fp2 interface benchmark\n");
    printf("benchmark backend=r52p431 samples=%d inner=%d warmup=%d "
           "statistic=mean,median unit=%s\n", outer_loops, inner_loops,
           BENCH_WARMUP, BENCH_UNITS);
    printf("  note: vector mul/sqr rows return below 2p, except raw 2x4x1 outputs below 4p.\n");
    printf("  note: 2x4x1 rows use one fp8_52 with active lanes 0/2/4/6.\n\n");

    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp2_t r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            fp2_copy(&r, &a64[0]);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp2_add(&r, &r, &b64[0]);
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp2", "fp2_add", "add", 1, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp2_t r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            fp2_copy(&r, &a64[0]);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp2_sub(&r, &r, &b64[0]);
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp2", "fp2_sub", "sub", 1, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp2_t r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            fp2_copy(&r, &a64[0]);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp2_mul(&r, &r, &b64[0]);
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp2", "fp2_mul", "mul", 1, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp2_t r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            fp2_copy(&r, &a64[0]);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp2_sqr(&r, &r);
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp2", "fp2_sqr", "sqr", 1, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        vfp2_t r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            r = *(&a8);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp2_mul_8x1x1w(&r, &r, (&b8));
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp2", "fp2_mul_8x1x1w", "mul", 8, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        vfp2_t r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            r = *(&a8);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp2_mul_8x1x1w_2rdc(&r, &r, (&b8));
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp2", "fp2_mul_8x1x1w_2rdc", "mul", 8, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        vfp2_t r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            r = *(&a8);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp2_sqr_8x1x1w(&r, &r);
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp2", "fp2_sqr_8x1x1w", "sqr", 8, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp8_52 r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            r = *(&a_4x2x1);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp2_mul_4x2x1w(&r, &r, (&b_4x2x1));
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp2", "fp2_mul_4x2x1w", "mul", 4, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp8_52 r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            r = *(&a_4x2x1);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp2_mul_4x2x1w_1rdc(&r, &r, (&b_4x2x1));
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp2", "fp2_mul_4x2x1w_1rdc", "mul", 4, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp8_52 r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            r = *(&a_4x2x1);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp2_sqr_4x2x1w(&r, &r);
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp2", "fp2_sqr_4x2x1w", "sqr", 4, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp8_52 r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            r = *(&a_2x4x1);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp2_mul_2x4x1w(&r, &r, (&b_2x4x1));
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp2", "fp2_mul_2x4x1w", "mul", 2, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp8_52 r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            r = *(&a_2x4x1);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp2_sqr_2x4x1w(&r, &r);
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp2", "fp2_sqr_2x4x1w", "sqr", 2, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp4_52 r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            r = *(&a_2x2x2);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp2_mul_2x2x2w(&r, &r, (&b_2x2x2));
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp2", "fp2_mul_2x2x2w", "mul", 2, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }
    {
        uint64_t runs[MAX_OUTER_LOOPS];
        fp4_52 r;

        for (int i = -BENCH_WARMUP; i < outer_loops; i++) {
            r = *(&a_2x2x2);
            const uint64_t cycles1 = (uint64_t)cpucycles();
            for (int j = 0; j < inner_loops; j++) {
                fp2_sqr_2x2x2w(&r, &r);
            }
            const uint64_t cycles2 = (uint64_t)cpucycles();
            if (i >= 0) runs[i] = cycles2 - cycles1;
        }

        bench_result("fp2", "fp2_sqr_2x2x2w", "sqr", 2, runs, outer_loops, inner_loops, checksum(&r, sizeof(r)));
    }

    return 0;
}

#else
#include "gf-test.h"

int gf_check(const fp2_t a[8], const fp2_t b[8]);

static void
bench_result(const char *name,
                  uint64_t cycles,
                  int loops,
                  int logical_units,
                  const char *unit,
                  uint64_t checksum)
{
    const double per_call = (double)cycles / (double)loops;
    const double per_unit = per_call / (double)logical_units;

    bench_samples_ex(name, &cycles, 1, loops, 1000);
    printf("%s: total=%llu loops=%d unit=%s time/call=%.2f time/%s=%.2f checksum=%llu\n",
           name,
           (unsigned long long)cycles,
           loops,
           BENCH_UNITS,
           per_call,
           unit,
           per_unit,
           (unsigned long long)checksum);
}

static int
fp2_bench(int argc, char **argv)
{
    int loops = 10000;
    fp2_t a64[8], b64[8];
    fp2_vec_t a51[8], b51[8];
    vfp2_t a, b, r;
    fp8_t a4, b4, r4;
    fp4_t a2, b2, r2;
    __m512i z8[FP51_PRODUCT_LIMBS], z4[FP51_PRODUCT_LIMBS];
    fp_t fp_r;

    if (argc > 1) {
        loops = atoi(argv[1]);
        if (loops <= 0) {
            loops = 10000;
        }
    }

    for (int i = 0; i < 8; i++) {
        gf_seed2(&a64[i], 0x243f6a8885a308d3ULL + i);
        gf_seed2(&b64[i], 0x13198a2e03707344ULL + i);
        gf_from2(&a51[i], &a64[i]);
        gf_from2(&b51[i], &b64[i]);
    }
    if (!gf_check(a64, b64)) return 1;

    gf_pack8(&a, a51);
    gf_pack8(&b, b51);
    gf_pack4(&a4, a51);
    gf_pack4(&b4, b51);
    gf_pack2(&a2, &a51[1], &a51[0]);
    gf_pack2(&b2, &b51[1], &b51[0]);

    printf("benchmark radix=51 limbs=%d samples=1 inner=%d warmup=1000 "
           "statistic=batch_mean unit=%s\n", FP51_LIMBS, loops, BENCH_UNITS);

    /* Initial values and fixed b4 are <p. Even on P863, inputs <2p
     * give T<pR and REDC<2p, preserving both dependent chains below. */
    r4 = a4;
    for (int i = 0; i < 1000; i++) {
        fpmul_mont_8x1w(&r4, &r4, &b4);
        __asm__ volatile("" : : "m"(r4) : "memory");
    }
    uint64_t start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fpmul_mont_8x1w(&r4, &r4, &b4);
    }
    uint64_t end = (uint64_t)cpucycles();
    bench_result(("fpmul_mont_8x1w"), (end - start), (loops), (8), "Fp", (checksum(&r4, sizeof(r4))));

    fp8_mul_product(z8, &a4, &b4);
    for (int i = 0; i < 1000; i++) {
        fp8_rdc(&r4, z8);
        __asm__ volatile("" : : "m"(r4) : "memory");
    }
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp8_rdc(&r4, z8);
    }
    end = (uint64_t)cpucycles();
    bench_result(("fp8_rdc"), (end - start), (loops), (8), "Fp", (checksum(&r4, sizeof(r4))));

    r4 = a4;
    for (int i = 0; i < 1000; i++) {
        fpmul_mont_8x1w(&r4, &r4, &r4);
        __asm__ volatile("" : : "m"(r4) : "memory");
    }
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fpmul_mont_8x1w(&r4, &r4, &r4);
    }
    end = (uint64_t)cpucycles();
    bench_result(("fpmul_mont_8x1w(a,a)"), (end - start), (loops), (8), "Fp", (checksum(&r4, sizeof(r4))));

    r2 = a2;
    for (int i = 0; i < 1000; i++) {
        fp4_mont_mul(&r2, &r2, &b2);
        __asm__ volatile("" : : "m"(r2) : "memory");
    }
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp4_mont_mul(&r2, &r2, &b2);
    }
    end = (uint64_t)cpucycles();
    bench_result(("fp4_mont_mul"), (end - start), (loops), (4), "Fp", (checksum(&r2, sizeof(r2))));

    __m512i h4[FP51_PRODUCT_HIGH_LIMBS];
    fp4_product_raw(z4, h4, &a2, &b2);
    for (int i = 0; i < FP51_PRODUCT_HIGH_LIMBS; i++) {
        z4[i + 1] = VADD(z4[i + 1], h4[i]);
    }
    for (int i = 0; i < 1000; i++) {
#if FP51_LIMBS == 9
        /* Level 1 REDC consumes its input; keep the timed operands stable. */
        __m512i product[FP51_PRODUCT_LIMBS];
        memcpy(product, z4, sizeof(product));
        fp4_redc(&r2, product);
#else
        fp4_redc(&r2, z4);
#endif
        __asm__ volatile("" : : "m"(r2) : "memory");
    }
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
#if FP51_LIMBS == 9
        /* Level 1 REDC consumes its input; keep the timed operands stable. */
        __m512i product[FP51_PRODUCT_LIMBS];
        memcpy(product, z4, sizeof(product));
        fp4_redc(&r2, product);
#else
        fp4_redc(&r2, z4);
#endif
    }
    end = (uint64_t)cpucycles();
#if FP51_LIMBS == 9
    bench_result(("fp4_redc(copy)"), (end - start), (loops), (4), "Fp", (checksum(&r2, sizeof(r2))));
#else
    bench_result(("fp4_redc"), (end - start), (loops), (4), "Fp", (checksum(&r2, sizeof(r2))));
#endif

    for (int i = 0; i < 1000; i++) {
        fp_frommont(&fp_r, &a64[0].re);
        __asm__ volatile("" : : "m"(fp_r) : "memory");
    }
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp_frommont(&fp_r, &a64[0].re);
    }
    end = (uint64_t)cpucycles();
    bench_result(("fp_ref_frommont"), (end - start), (loops), (1), "Fp", (checksum(&fp_r, sizeof(fp_r))));

    r = a;
    for (int i = 0; i < 1000; i++) {
        fp2_mul_8x1x1w(&r, &r, &b);
        __asm__ volatile("" : : "m"(r) : "memory");
    }
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_mul_8x1x1w(&r, &r, &b);
    }
    end = (uint64_t)cpucycles();
    bench_result(("fp2_mul_8x1x1w"), (end - start), (loops), (8), "Fp2", (checksum(&r, sizeof(r))));

    r = a;
    for (int i = 0; i < 1000; i++) {
        fp2_mul_8x1x1w_2rdc(&r, &r, &b);
        __asm__ volatile("" : : "m"(r) : "memory");
    }
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_mul_8x1x1w_2rdc(&r, &r, &b);
    }
    end = (uint64_t)cpucycles();
    bench_result(("fp2_mul_8x1x1w_2rdc"), (end - start), (loops), (8), "Fp2", (checksum(&r, sizeof(r))));

    r = a;
    for (int i = 0; i < 1000; i++) {
        fp2_sqr_8x1x1w(&r, &r);
        __asm__ volatile("" : : "m"(r) : "memory");
    }
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_sqr_8x1x1w(&r, &r);
    }
    end = (uint64_t)cpucycles();
    bench_result(("fp2_sqr_8x1x1w"), (end - start), (loops), (8), "Fp2", (checksum(&r, sizeof(r))));

    r4 = a4;
    for (int i = 0; i < 1000; i++) {
        fp2_mul_4x2x1w(&r4, &r4, &b4);
        __asm__ volatile("" : : "m"(r4) : "memory");
    }
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_mul_4x2x1w(&r4, &r4, &b4);
    }
    end = (uint64_t)cpucycles();
    bench_result(("fp2_mul_4x2x1w"), (end - start), (loops), (4), "Fp2", (checksum(&r4, sizeof(r4))));

    r4 = a4;
    for (int i = 0; i < 1000; i++) {
        fp2_mul_4x2x1w_1rdc(&r4, &r4, &b4);
        __asm__ volatile("" : : "m"(r4) : "memory");
    }
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_mul_4x2x1w_1rdc(&r4, &r4, &b4);
    }
    end = (uint64_t)cpucycles();
    bench_result(("fp2_mul_4x2x1w_1rdc"), (end - start), (loops), (4), "Fp2", (checksum(&r4, sizeof(r4))));

    r4 = a4;
    for (int i = 0; i < 1000; i++) {
        fp2_sqr_4x2x1w(&r4, &r4);
        __asm__ volatile("" : : "m"(r4) : "memory");
    }
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_sqr_4x2x1w(&r4, &r4);
    }
    end = (uint64_t)cpucycles();
    bench_result(("fp2_sqr_4x2x1w"), (end - start), (loops), (4), "Fp2", (checksum(&r4, sizeof(r4))));

    r2 = a2;
    for (int i = 0; i < 1000; i++) {
        fp2_mul_2x2x2w(&r2, &r2, &b2);
        __asm__ volatile("" : : "m"(r2) : "memory");
    }
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_mul_2x2x2w(&r2, &r2, &b2);
    }
    end = (uint64_t)cpucycles();
    bench_result(("fp2_mul_2x2x2w"), (end - start), (loops), (2), "Fp2", (checksum(&r2, sizeof(r2))));

    r2 = a2;
    for (int i = 0; i < 1000; i++) {
        fp2_sqr_2x2x2w(&r2, &r2);
        __asm__ volatile("" : : "m"(r2) : "memory");
    }
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_sqr_2x2x2w(&r2, &r2);
    }
    end = (uint64_t)cpucycles();
    bench_result(("fp2_sqr_2x2x2w"), (end - start), (loops), (2), "Fp2", (checksum(&r2, sizeof(r2))));


#if FP51_LIMBS == 17
    /* Range-specific squares; S2 remains <2p and S4 remains <3p. */
    r = a;
    for (int i = 0; i < 1000; i++) {
        fp2_sqr2p_8x1x1w(&r, &r);
        __asm__ volatile("" : : "m"(r) : "memory");
    }
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_sqr2p_8x1x1w(&r, &r);
    }
    end = (uint64_t)cpucycles();
    bench_result(("fp2_sqr2p_8x1x1w"), (end - start), (loops), (8), "Fp2", (checksum(&r, sizeof(r))));

    r = a;
    for (int i = 0; i < 1000; i++) {
        fp2_sqr4p_8x1x1w(&r, &r);
        __asm__ volatile("" : : "m"(r) : "memory");
    }
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_sqr4p_8x1x1w(&r, &r);
    }
    end = (uint64_t)cpucycles();
    bench_result(("fp2_sqr4p_8x1x1w"), (end - start), (loops), (8), "Fp2", (checksum(&r, sizeof(r))));

    r4 = a4;
    for (int i = 0; i < 1000; i++) {
        fp2_sqr2p_4x2x1w(&r4, &r4);
        __asm__ volatile("" : : "m"(r4) : "memory");
    }
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_sqr2p_4x2x1w(&r4, &r4);
    }
    end = (uint64_t)cpucycles();
    bench_result(("fp2_sqr2p_4x2x1w"), (end - start), (loops), (4), "Fp2", (checksum(&r4, sizeof(r4))));

    r4 = a4;
    for (int i = 0; i < 1000; i++) {
        fp2_sqr4p_4x2x1w(&r4, &r4);
        __asm__ volatile("" : : "m"(r4) : "memory");
    }
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_sqr4p_4x2x1w(&r4, &r4);
    }
    end = (uint64_t)cpucycles();
    bench_result(("fp2_sqr4p_4x2x1w"), (end - start), (loops), (4), "Fp2", (checksum(&r4, sizeof(r4))));


#endif
    return 0;
}

#endif

int
main(int argc, char **argv)
{
    const char *selected = NULL;
    if (argc > 1 && !strcmp(argv[1], "--case")) {
        if (argc < 3) return 2;
        selected = argv[2]; argc -= 2; argv += 2;
    }
    int failed = 0, found = 0;
#ifdef POKE_TEST_RADIX52
    if (!selected || !strcmp(selected, "fp")) {
        failed |= fp_bench(argc, argv); found = 1;
    }
#endif
    if (!selected || !strcmp(selected, "fp2")) {
        failed |= fp2_bench(argc, argv); found = 1;
    }
    return found ? !!failed : 2;
}
