#include <bench.h>
#include "gf-test.h"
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

int
main(int argc, char **argv)
{
    int loops = 10000;
    fp2_t a64[8], b64[8];
    fp2_vec_t a51[8], b51[8];
    vfp2_t a, b, r;
    fp8_t a4, b4, r4;
    fp4_t a2, b2, r2;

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
    bench_result("fpmul_mont_8x1w", end - start, loops, 8, "Fp", checksum(&r4, sizeof(r4)));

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
    bench_result("fp4_mont_mul", end - start, loops, 4, "Fp", checksum(&r2, sizeof(r2)));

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
    bench_result("fp2_mul_8x1x1w", end - start, loops, 8, "Fp2", checksum(&r, sizeof(r)));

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
    bench_result("fp2_sqr_8x1x1w", end - start, loops, 8, "Fp2", checksum(&r, sizeof(r)));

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
    bench_result("fp2_mul_4x2x1w", end - start, loops, 4, "Fp2", checksum(&r4, sizeof(r4)));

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
    bench_result("fp2_sqr_4x2x1w", end - start, loops, 4, "Fp2", checksum(&r4, sizeof(r4)));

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
    bench_result("fp2_mul_2x2x2w", end - start, loops, 2, "Fp2", checksum(&r2, sizeof(r2)));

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
    bench_result("fp2_sqr_2x2x2w", end - start, loops, 2, "Fp2", checksum(&r2, sizeof(r2)));

    return 0;
}
