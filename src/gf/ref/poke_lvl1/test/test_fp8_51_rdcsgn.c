#include "test_radix51_common.h"

#include <stdlib.h>

static void
fp51_add_p(fp51_t *x)
{
    __uint128_t carry = 0;

    for (size_t i = 0; i < FP51_LIMBS; i++) {
        carry += (__uint128_t)(*x)[i] + P51[i];
        (*x)[i] = (uint64_t)carry & FP51_MASK;
        carry >>= FP51_RADIX;
    }
}

static void
pack_dirty(fp8_51 *v, uint64_t seed, unsigned off)
{
    fp51_t lanes[8];
    fp_t x;

    for (int lane = 0; lane < 8; lane++) {
        r51_set_fp(&x, seed + 0x9e3779b97f4a7c15ULL * (uint64_t)(lane + 1));
        r51_from64(&lanes[lane], &x);
        for (unsigned add = 0; add < ((unsigned)lane + off) % 4; add++) {
            fp51_add_p(&lanes[lane]);
        }
    }
    fp8_51_pack(v, lanes);
}

static void
copy_prod(__m512i dst[FP51_PRODUCT_LIMBS], const __m512i src[FP51_PRODUCT_LIMBS])
{
    for (int i = 0; i < FP51_PRODUCT_LIMBS; i++) {
        dst[i] = src[i];
    }
}

static int
same_mod(const fp8_51 *a, const fp8_51 *b, const char *label)
{
    fp51_t al[8], bl[8];
    fp_t a64, b64;

    fp8_51_unpack(al, a);
    fp8_51_unpack(bl, b);
    for (int lane = 0; lane < 8; lane++) {
        r51_to64(&a64, &al[lane]);
        r51_to64(&b64, &bl[lane]);
        if (!r51_fp_equal(&a64, &b64)) {
            printf("[FAIL] %s lane %d\n", label, lane);
            return 0;
        }
    }
    return 1;
}

static int
check_rdc(__m512i z[FP51_PRODUCT_LIMBS], const char *label)
{
    __m512i tmp[FP51_PRODUCT_LIMBS];
    fp8_51 ref, got;

    fp8_51_rdc_signed(&ref, z);
    copy_prod(tmp, z);
    fp8_51_rdcsgn(&got, tmp);

    return same_mod(&ref, &got, label);
}

static int
run_case(uint64_t seed)
{
    fp8_51 a0, a1, b0, b1, as, bs;
    __m512i tt1[FP51_PRODUCT_LIMBS], tt2[FP51_PRODUCT_LIMBS];
    __m512i tt3[FP51_PRODUCT_LIMBS], z[FP51_PRODUCT_LIMBS];
    int ok = 1;

    pack_dirty(&a0, seed ^ 0x243f6a8885a308d3ULL, 0);
    pack_dirty(&a1, seed ^ 0x13198a2e03707344ULL, 1);
    pack_dirty(&b0, seed ^ 0xa4093822299f31d0ULL, 2);
    pack_dirty(&b1, seed ^ 0x082efa98ec4e6c89ULL, 3);

    fp8_51_product(tt1, &a0, &b0);              // tt1 = a0*b0
    fp8_51_product(tt2, &a1, &b1);              // tt2 = a1*b1

    for (int i = 0; i < FP51_PRODUCT_LIMBS; i++) {
        z[i] = VSUB(tt1[i], tt2[i]);            // z = tt1 - tt2, signed limbs
    }
    ok &= check_rdc(z, "tt1-tt2");

    for (int i = 0; i < FP51_PRODUCT_LIMBS; i++) {
        z[i] = VSUB(tt2[i], tt1[i]);            // z = tt2 - tt1, opposite sign
    }
    ok &= check_rdc(z, "tt2-tt1");

    fp8_51_add_raw(&as, &a0, &a1);
    fp8_51_add_raw(&bs, &b0, &b1);
    fp8_51_product(tt3, &as, &bs);              // tt3 = (a0+a1)(b0+b1)

    for (int i = 0; i < FP51_PRODUCT_LIMBS; i++) {
        z[i] = VSUB(VSUB(tt3[i], tt1[i]), tt2[i]);
    }
    ok &= check_rdc(z, "sum-tt1-tt2");

    return ok;
}

int
main(int argc, char **argv)
{
    size_t loops = 32;
    size_t failures = 0;

    if (argc > 1) {
        loops = (size_t)strtoul(argv[1], NULL, 10);
        if (loops == 0) {
            loops = 32;
        }
    }

    for (size_t i = 0; i < loops; i++) {
        failures += !run_case(0xbf58476d1ce4e5b9ULL * (uint64_t)(i + 1));
    }

    if (failures != 0) {
        printf("fp8_51_rdcsgn mismatch count: %zu\n", failures);
        return 1;
    }

    printf("fp8_51_rdcsgn: all checks passed (%zu dirty product cases)\n", loops);
    return 0;
}
