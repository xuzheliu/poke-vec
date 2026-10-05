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
checksum_vfp2(const vfp2_t *a)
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
checksum_fp8(const fp8_t *a)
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
checksum_fp4(const fp4_t *a)
{
    uint64_t acc = 0;
    uint64_t lane[8];

    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        _mm512_storeu_si512((void *)lane, a->zmm[i]);
        for (int j = 0; j < 8; j++) {
            acc = mix_u64(acc, lane[j]);
        }
    }
    return acc;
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

static void
print_cycles_unit(const char *name,
                  uint64_t cycles,
                  int loops,
                  int logical_units,
                  const char *unit,
                  uint64_t checksum)
{
    const double per_call = (double)cycles / (double)loops;
    const double per_unit = per_call / (double)logical_units;

    printf("%s: total_cycles=%llu loops=%d cycles/call=%.2f cycles/%s=%.2f checksum=%llu\n",
           name,
           (unsigned long long)cycles,
           loops,
           per_call,
           unit,
           per_unit,
           (unsigned long long)checksum);
}

static void
print_cycles_fp(const char *name, uint64_t cycles, int loops, int logical_fp, uint64_t checksum)
{
    print_cycles_unit(name, cycles, loops, logical_fp, "Fp", checksum);
}

static void
print_cycles_fp2(const char *name, uint64_t cycles, int loops, int logical_fp2, uint64_t checksum)
{
    print_cycles_unit(name, cycles, loops, logical_fp2, "Fp2", checksum);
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
    __m512i z8[FP51_PRODUCT_LIMBS], z4[FP51_PRODUCT_LIMBS];
    fp_t fp_r;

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
    print_cycles_fp("fpmul_mont_8x1w", end - start, loops, 8, checksum_fp8(&r4));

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
    print_cycles_fp("fp8_rdc", end - start, loops, 8, checksum_fp8(&r4));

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
    print_cycles_fp("fpmul_mont_8x1w(a,a)", end - start, loops, 8, checksum_fp8(&r4));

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
    print_cycles_fp("fp4_mont_mul", end - start, loops, 4, checksum_fp4(&r2));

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
    print_cycles_fp("fp4_redc(copy)", end - start, loops, 4, checksum_fp4(&r2));
#else
    print_cycles_fp("fp4_redc", end - start, loops, 4, checksum_fp4(&r2));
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
    print_cycles_fp("fp_ref_frommont", end - start, loops, 1, checksum_fp(&fp_r));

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
    print_cycles_fp2("fp2_mul_8x1x1w", end - start, loops, 8, checksum_vfp2(&r));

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
    print_cycles_fp2("fp2_mul_8x1x1w_2rdc", end - start, loops, 8, checksum_vfp2(&r));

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
    print_cycles_fp2("fp2_sqr_8x1x1w", end - start, loops, 8, checksum_vfp2(&r));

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
    print_cycles_fp2("fp2_mul_4x2x1w", end - start, loops, 4, checksum_fp8(&r4));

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
    print_cycles_fp2("fp2_mul_4x2x1w_1rdc", end - start, loops, 4, checksum_fp8(&r4));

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
    print_cycles_fp2("fp2_sqr_4x2x1w", end - start, loops, 4, checksum_fp8(&r4));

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
    print_cycles_fp2("fp2_mul_2x2x2w", end - start, loops, 2, checksum_fp4(&r2));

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
    print_cycles_fp2("fp2_sqr_2x2x2w", end - start, loops, 2, checksum_fp4(&r2));


#if FP51_LIMBS == 17
    /* Protocol range specializations; every chained result remains <2p. */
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
    print_cycles_fp2("fp2_sqr2p_8x1x1w", end - start, loops, 8, checksum_vfp2(&r));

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
    print_cycles_fp2("fp2_sqr4p_8x1x1w", end - start, loops, 8, checksum_vfp2(&r));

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
    print_cycles_fp2("fp2_sqr2p_4x2x1w", end - start, loops, 4, checksum_fp8(&r4));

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
    print_cycles_fp2("fp2_sqr4p_4x2x1w", end - start, loops, 4, checksum_fp8(&r4));

    r = a;
    for (int i = 0; i < 1000; i++) {
        fp2_mullazy_8x1x1w(&r, &r, &b);
        __asm__ volatile("" : : "m"(r) : "memory");
    }
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_mullazy_8x1x1w(&r, &r, &b);
    }
    end = (uint64_t)cpucycles();
    print_cycles_fp2("fp2_mullazy_8x1x1w", end - start, loops, 8, checksum_vfp2(&r));

    r4 = a4;
    for (int i = 0; i < 1000; i++) {
        fp2_mullazy_4x2x1w(&r4, &r4, &b4);
        __asm__ volatile("" : : "m"(r4) : "memory");
    }
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_mullazy_4x2x1w(&r4, &r4, &b4);
    }
    end = (uint64_t)cpucycles();
    print_cycles_fp2("fp2_mullazy_4x2x1w", end - start, loops, 4, checksum_fp8(&r4));

    r2 = a2;
    for (int i = 0; i < 1000; i++) {
        fp2_mul2p_2x2x2w(&r2, &r2, &b2);
        __asm__ volatile("" : : "m"(r2) : "memory");
    }
    start = (uint64_t)cpucycles();
    for (int i = 0; i < loops; i++) {
        fp2_mul2p_2x2x2w(&r2, &r2, &b2);
    }
    end = (uint64_t)cpucycles();
    print_cycles_fp2("fp2_mul2p_2x2x2w", end - start, loops, 2, checksum_fp4(&r2));

#endif
    return 0;
}
