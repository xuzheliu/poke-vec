#include "curve.h"
#include "fp431_vec.h"
#include "../../../test/fp52-arith.h"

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
fp_64to52_local(fp52_t *dst, const fp_t *src)
{
    mp_64to52(dst, src);
}

static void
pack_fp8(fp8_52 *v, const fp52_t a[8])
{
    fp8_pack_8elements(v, a);
}

static void
pack_fp4(fp4_52 *v, const fp52_t a[4])
{
    fp4_pack_4elements(v, a);
}

static uint64_t
checksum_fp(const fp_t *a)
{
    uint64_t acc = 0;

    for (int i = 0; i < NWORDS_FIELD; i++) {
        acc = mix_u64(acc, (*a)[i]);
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

static void
print_result(const char *name,
             const char *op,
             int logical_fp,
             uint64_t runs[MAX_OUTER_LOOPS],
             uint64_t total,
             int outer_loops,
             int inner_loops,
             uint64_t checksum)
{
    qsort(runs, (size_t)outer_loops, sizeof(runs[0]), cmp_u64);

    const double median_per_call = (double)runs[outer_loops / 2] / inner_loops;
    const double average_per_call = (double)total / (outer_loops * inner_loops);
    const double median_per_fp = median_per_call / logical_fp;
    const double average_per_fp = average_per_call / logical_fp;

    printf("  %-20s %-3s call median=%9.2f avg=%9.2f %s | fp median=%9.2f avg=%9.2f | checksum=%016llx\n",
           name,
           op,
           median_per_call,
           average_per_call,
           BENCH_UNITS,
           median_per_fp,
           average_per_fp,
           (unsigned long long)checksum);
}

static void
bench_scalar_add(const fp_t *a, const fp_t *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp_t r;

    for (int i = 0; i < outer_loops; i++) {
        fp_copy(&r, a);
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp_add(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp_add", "add", 1, runs, total, outer_loops, inner_loops, checksum_fp(&r));
}

static void
bench_scalar_sub(const fp_t *a, const fp_t *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp_t r;

    for (int i = 0; i < outer_loops; i++) {
        fp_copy(&r, a);
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp_sub(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp_sub", "sub", 1, runs, total, outer_loops, inner_loops, checksum_fp(&r));
}

static void
bench_scalar_mul(const fp_t *a, const fp_t *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp_t r;

    for (int i = 0; i < outer_loops; i++) {
        fp_copy(&r, a);
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp_mul(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp_mul", "mul", 1, runs, total, outer_loops, inner_loops, checksum_fp(&r));
}

static void
bench_scalar_sqr(const fp_t *a, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp_t r;

    for (int i = 0; i < outer_loops; i++) {
        fp_copy(&r, a);
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp_sqr(&r, &r);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp_sqr", "sqr", 1, runs, total, outer_loops, inner_loops, checksum_fp(&r));
}

static void
bench_scalar_frommont(const fp_t *a, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp_t r;

    for (int i = 0; i < outer_loops; i++) {
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp_frommont(&r, a);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp_frommont", "redc", 1, runs, total, outer_loops, inner_loops, checksum_fp(&r));
}

static void
bench_fp8_add(const fp8_52 *a, const fp8_52 *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp8_52 r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp_add_8x1w(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp_add_8x1w", "add", 8, runs, total, outer_loops, inner_loops, checksum_fp8(&r));
}

static void
bench_fp8_sub(const fp8_52 *a, const fp8_52 *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp8_52 r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp_sub_8x1w(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp_sub_8x1w", "sub", 8, runs, total, outer_loops, inner_loops, checksum_fp8(&r));
}

static void
bench_fp8_mul(const fp8_52 *a, const fp8_52 *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp8_52 r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fpmul_mont_8x1w(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp8_mont_mul", "mul", 8, runs, total, outer_loops, inner_loops, checksum_fp8(&r));
}

static void
bench_fp8_mul_self(const fp8_52 *a, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp8_52 r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fpmul_mont_8x1w(&r, &r, &r);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp8_mont_mul_self", "mul", 8, runs, total, outer_loops, inner_loops, checksum_fp8(&r));
}

static void
bench_fp8_rdc(const fp8_52 *a, const fp8_52 *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    __m512i z[19];
    fp8_52 r;

    fp8_mul_product(z, a, b);
    for (int i = 0; i < outer_loops; i++) {
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp8_rdc(&r, z);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp8_rdc", "redc", 8, runs, total, outer_loops, inner_loops, checksum_fp8(&r));
}

static void
bench_fp8_sqr(const fp8_52 *a, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp8_52 r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp8_montgomery_sqr(&r, &r);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp8_mont_sqr", "sqr", 8, runs, total, outer_loops, inner_loops, checksum_fp8(&r));
}

static void
bench_fp4_add(const fp4_52 *a, const fp4_52 *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp4_52 r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp_add_4x1w(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp_add_4x1w", "add", 4, runs, total, outer_loops, inner_loops, checksum_fp4(&r));
}

static void
bench_fp4_sub(const fp4_52 *a, const fp4_52 *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp4_52 r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp_sub_4x1w(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp_sub_4x1w", "sub", 4, runs, total, outer_loops, inner_loops, checksum_fp4(&r));
}

static void
bench_fp4_mul(const fp4_52 *a, const fp4_52 *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp4_52 r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp4_mont_mul(&r, &r, b);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp4_mont_mul", "mul", 4, runs, total, outer_loops, inner_loops, checksum_fp4(&r));
}

static void
bench_fp4_rdc(const fp4_52 *a, const fp4_52 *b, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    __m512i z[19];
    fp4_52 r;

    fp4_mul_product(z, a, b);
    for (int i = 0; i < outer_loops; i++) {
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp4_rdc(&r, z);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp4_rdc", "redc", 4, runs, total, outer_loops, inner_loops, checksum_fp4(&r));
}

static void
bench_fp4_sqr(const fp4_52 *a, int inner_loops, int outer_loops)
{
    uint64_t runs[MAX_OUTER_LOOPS];
    uint64_t total = 0;
    fp4_52 r;

    for (int i = 0; i < outer_loops; i++) {
        r = *a;
        const uint64_t cycles1 = (uint64_t)cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp4_montgomery_sqr(&r, &r);
        }
        const uint64_t cycles2 = (uint64_t)cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    print_result("fp4_mont_sqr", "sqr", 4, runs, total, outer_loops, inner_loops, checksum_fp4(&r));
}

int
main(int argc, char **argv)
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
        set_deterministic_fp(&a64[i], 0x243f6a8885a308d3ULL + (uint64_t)i);
        set_deterministic_fp(&b64[i], 0x13198a2e03707344ULL + (uint64_t)i);
        fp_64to52_local(&a52[i], &a64[i]);
        fp_64to52_local(&b52[i], &b64[i]);
    }

    pack_fp8(&a8, a52);
    pack_fp8(&b8, b52);
    pack_fp4(&a4, a52);
    pack_fp4(&b4, b52);

    printf("fp interface benchmark\n");
    printf("  loops: outer=%d inner=%d\n", outer_loops, inner_loops);
    printf("  units: %s\n", BENCH_UNITS);
    printf("  note: fp8/fp4 vector rows are normalized by logical field lanes.\n\n");

    bench_scalar_add(&a64[0], &b64[0], inner_loops, outer_loops);
    bench_scalar_sub(&a64[0], &b64[0], inner_loops, outer_loops);
    bench_scalar_mul(&a64[0], &b64[0], inner_loops, outer_loops);
    bench_scalar_sqr(&a64[0], inner_loops, outer_loops);
    bench_scalar_frommont(&a64[0], inner_loops, outer_loops);
    bench_fp8_add(&a8, &b8, inner_loops, outer_loops);
    bench_fp8_sub(&a8, &b8, inner_loops, outer_loops);
    bench_fp8_mul(&a8, &b8, inner_loops, outer_loops);
    bench_fp8_rdc(&a8, &b8, inner_loops, outer_loops);
    bench_fp8_mul_self(&a8, inner_loops, outer_loops);
    bench_fp8_sqr(&a8, inner_loops, outer_loops);
    bench_fp4_add(&a4, &b4, inner_loops, outer_loops);
    bench_fp4_sub(&a4, &b4, inner_loops, outer_loops);
    bench_fp4_mul(&a4, &b4, inner_loops, outer_loops);
    bench_fp4_rdc(&a4, &b4, inner_loops, outer_loops);
    bench_fp4_sqr(&a4, inner_loops, outer_loops);

    return 0;
}
