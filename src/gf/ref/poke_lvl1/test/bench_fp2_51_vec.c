#include "test_radix51_common.h"

#include <bench.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static uint64_t
mix_u64(uint64_t acc, uint64_t x)
{
    acc ^= x + 0x9e3779b97f4a7c15ULL + (acc << 6) + (acc >> 2);
    return acc;
}

static uint64_t
checksum_vfp2(const vfp2_51 *a)
{
    uint64_t acc = 0;
    uint64_t lane[8];

    for (int i = 0; i < FP51_LIMBS; i++) {
        _mm512_storeu_si512((void *)lane, a->re.limb[i]);
        for (int j = 0; j < 8; j++) {
            acc = mix_u64(acc, lane[j]);
        }
        _mm512_storeu_si512((void *)lane, a->im.limb[i]);
        for (int j = 0; j < 8; j++) {
            acc = mix_u64(acc, lane[j]);
        }
    }
    return acc;
}

static uint64_t
checksum_fp8(const fp8_51 *a)
{
    uint64_t acc = 0;
    uint64_t lane[8];

    for (int i = 0; i < FP51_LIMBS; i++) {
        _mm512_storeu_si512((void *)lane, a->limb[i]);
        for (int j = 0; j < 8; j++) {
            acc = mix_u64(acc, lane[j]);
        }
    }
    return acc;
}

static uint64_t
checksum_fp4(const fp4_51 *a)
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
print_cycles(const char *name, uint64_t cycles, int loops, int logical_fp2, uint64_t checksum)
{
    const double per_call = (double)cycles / (double)loops;
    const double per_fp2 = per_call / (double)logical_fp2;

    printf("%s: total_cycles=%llu loops=%d cycles/call=%.2f cycles/Fp2=%.2f checksum=%llu\n",
           name,
           (unsigned long long)cycles,
           loops,
           per_call,
           per_fp2,
           (unsigned long long)checksum);
}

int
main(int argc, char **argv)
{
    int loops = 10000;
    fp2_t a64[8], b64[8];
    fp2_51t a51[8], b51[8];
    vfp2_51 a, b, r;
    fp8_51 a4, b4, r4;
    fp4_51 a2, b2, r2;

    if (argc > 1) {
        loops = atoi(argv[1]);
        if (loops <= 0) {
            loops = 10000;
        }
    }

    for (int i = 0; i < 8; i++) {
        r51_set_fp2(&a64[i], 0x243f6a8885a308d3ULL + i);
        r51_set_fp2(&b64[i], 0x13198a2e03707344ULL + i);
        r51_fp2_from64(&a51[i], &a64[i]);
        r51_fp2_from64(&b51[i], &b64[i]);
    }
    r51_pack_vfp2(&a, a51);
    r51_pack_vfp2(&b, b51);
    r51_pack_fp2_4x2(&a4, a51);
    r51_pack_fp2_4x2(&b4, b51);
    r51_pack_fp2_2x2(&a2, &a51[1], &a51[0]);
    r51_pack_fp2_2x2(&b2, &b51[1], &b51[0]);

    r = a;
    uint64_t start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_51_mul8x1x1(&r, &r, &b);
    }
    uint64_t end = (uint64_t)cpucycles();
    print_cycles("fp2_51_mul8x1x1", end - start, loops, 8, checksum_vfp2(&r));

    r = a;
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_51_sqr8x1x1(&r, &r);
    }
    end = (uint64_t)cpucycles();
    print_cycles("fp2_51_sqr8x1x1", end - start, loops, 8, checksum_vfp2(&r));

    r4 = a4;
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_51_mul4x2x1(&r4, &r4, &b4);
    }
    end = (uint64_t)cpucycles();
    print_cycles("fp2_51_mul4x2x1", end - start, loops, 4, checksum_fp8(&r4));

    r4 = a4;
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_51_sqr4x2x1(&r4, &r4);
    }
    end = (uint64_t)cpucycles();
    print_cycles("fp2_51_sqr4x2x1", end - start, loops, 4, checksum_fp8(&r4));

    r2 = a2;
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_51_mul2x2x2(&r2, &r2, &b2);
    }
    end = (uint64_t)cpucycles();
    print_cycles("fp2_51_mul2x2x2", end - start, loops, 2, checksum_fp4(&r2));

    r2 = a2;
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_51_sqr2x2x2(&r2, &r2);
    }
    end = (uint64_t)cpucycles();
    print_cycles("fp2_51_sqr2x2x2", end - start, loops, 2, checksum_fp4(&r2));

    return 0;
}
