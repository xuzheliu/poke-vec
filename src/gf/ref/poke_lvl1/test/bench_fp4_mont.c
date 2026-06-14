#include "curve.h"
#include "fp431_vec_impl.h"

#include <bench.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static int
cmp_u64(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a;
    const uint64_t y = *(const uint64_t *)b;

    return (x > y) - (x < y);
}

static void
set_deterministic_value(fp_t *x, uint64_t seed)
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

int
main(int argc, char **argv)
{
    int outer_loops = 20;
    int inner_loops = 100000;
    fp_t scalar;
    fp52_t lanes[4];
    fp4_52 a, b, r;
    uint64_t runs[20];
    uint64_t total = 0;
    uint64_t checksum_lanes[8];

    if (argc > 1) {
        inner_loops = atoi(argv[1]);
    }
    if (argc > 2) {
        outer_loops = atoi(argv[2]);
    }
    if (inner_loops <= 0) {
        inner_loops = 100000;
    }
    if (outer_loops <= 0 || outer_loops > 20) {
        outer_loops = 20;
    }

    for (int lane = 0; lane < 4; lane++) {
        set_deterministic_value(&scalar, 0x243f6a8885a308d3ULL + (uint64_t)lane);
        mp_64to52(&lanes[lane], &scalar);
    }
    fp4_pack_4elements(&a, lanes);

    for (int lane = 0; lane < 4; lane++) {
        set_deterministic_value(&scalar, 0x13198a2e03707344ULL + (uint64_t)lane);
        mp_64to52(&lanes[lane], &scalar);
    }
    fp4_pack_4elements(&b, lanes);
    r = a;

    for (int i = 0; i < outer_loops; i++) {
        const uint64_t cycles1 = cpucycles();
        for (int j = 0; j < inner_loops; j++) {
            fp4_mont_mul(&r, &r, &b);
        }
        const uint64_t cycles2 = cpucycles();
        runs[i] = cycles2 - cycles1;
        total += runs[i];
    }

    qsort(runs, (size_t)outer_loops, sizeof(runs[0]), cmp_u64);
    _mm512_storeu_si512((void *)checksum_lanes, r.zmm[0]);

    printf("fp4_mont_mul benchmark\n");
    printf("  loops: outer=%d inner=%d\n", outer_loops, inner_loops);
    printf("  median: %.2f %s per fp4 mul\n",
           (double)runs[outer_loops / 2] / inner_loops,
           BENCH_UNITS);
    printf("  average: %.2f %s per fp4 mul\n",
           (double)total / (outer_loops * inner_loops),
           BENCH_UNITS);
    printf("  checksum: %llu\n", (unsigned long long)checksum_lanes[0]);

    return 0;
}
