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
pack_dirty(fp4_51 *v, fp_t base[4], uint64_t seed, unsigned off)
{
    fp51_t lanes[4];

    for (int lane = 0; lane < 4; lane++) {
        r51_set_fp(&base[lane], seed + 0x9e3779b97f4a7c15ULL * (uint64_t)(lane + 1));
        r51_from64(&lanes[lane], &base[lane]);
        for (unsigned add = 0; add < ((unsigned)lane + off) % 4; add++) {
            fp51_add_p(&lanes[lane]);
        }
    }
    fp4_51_pack(v, lanes);
}

static int
same_fp4(const fp4_51 *got, const fp_t expected[4], const char *label)
{
    fp51_t lanes[4];
    fp_t got64;

    fp4_51_unpack(lanes, got);
    for (int lane = 0; lane < 4; lane++) {
        r51_to64(&got64, &lanes[lane]);
        if (!r51_fp_equal(&got64, &expected[lane])) {
            printf("[FAIL] %s lane %d\n", label, lane);
            return 0;
        }
    }
    return 1;
}

static void
expect_diff(fp_t expected[4], const fp_t a0[4], const fp_t b0[4],
            const fp_t a1[4], const fp_t b1[4])
{
    fp_t t0, t1;

    for (int lane = 0; lane < 4; lane++) {
        fp_mul(&t0, &a0[lane], &b0[lane]);
        fp_mul(&t1, &a1[lane], &b1[lane]);
        fp_sub(&expected[lane], &t0, &t1);
    }
}

static void
expect_sum(fp_t expected[4], const fp_t a0[4], const fp_t b0[4],
           const fp_t a1[4], const fp_t b1[4])
{
    fp_t as, bs, t0, t1, t2;

    for (int lane = 0; lane < 4; lane++) {
        fp_add(&as, &a0[lane], &a1[lane]);
        fp_add(&bs, &b0[lane], &b1[lane]);
        fp_mul(&t0, &as, &bs);
        fp_mul(&t1, &a0[lane], &b0[lane]);
        fp_mul(&t2, &a1[lane], &b1[lane]);
        fp_sub(&expected[lane], &t0, &t1);
        fp_sub(&expected[lane], &expected[lane], &t2);
    }
}

static int
run_case(uint64_t seed)
{
    fp4_51 a0, a1, b0, b1, as, bs, got;
    fp_t a064[4], a164[4], b064[4], b164[4], expected[4];
    __m512i tt1[FP51_PRODUCT_LIMBS], tt2[FP51_PRODUCT_LIMBS];
    __m512i tt3[FP51_PRODUCT_LIMBS], z[FP51_PRODUCT_LIMBS];
    int ok = 1;

    pack_dirty(&a0, a064, seed ^ 0x243f6a8885a308d3ULL, 0);
    pack_dirty(&a1, a164, seed ^ 0x13198a2e03707344ULL, 1);
    pack_dirty(&b0, b064, seed ^ 0xa4093822299f31d0ULL, 2);
    pack_dirty(&b1, b164, seed ^ 0x082efa98ec4e6c89ULL, 3);

    fp4_51_product(tt1, &a0, &b0);
    fp4_51_product(tt2, &a1, &b1);

    for (int i = 0; i < FP51_PRODUCT_LIMBS; i++) {
        z[i] = VSUB(tt1[i], tt2[i]);
    }
    fp4_51_rdcsgn(&got, z);
    expect_diff(expected, a064, b064, a164, b164);
    ok &= same_fp4(&got, expected, "tt1-tt2");

    for (int i = 0; i < FP51_PRODUCT_LIMBS; i++) {
        z[i] = VSUB(tt2[i], tt1[i]);
    }
    fp4_51_rdcsgn(&got, z);
    expect_diff(expected, a164, b164, a064, b064);
    ok &= same_fp4(&got, expected, "tt2-tt1");

    fp4_51_add_raw(&as, &a0, &a1);
    fp4_51_add_raw(&bs, &b0, &b1);
    fp4_51_product(tt3, &as, &bs);
    for (int i = 0; i < FP51_PRODUCT_LIMBS; i++) {
        z[i] = VSUB(VSUB(tt3[i], tt1[i]), tt2[i]);
    }
    fp4_51_rdcsgn(&got, z);
    expect_sum(expected, a064, b064, a164, b164);
    ok &= same_fp4(&got, expected, "sum-tt1-tt2");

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
        printf("fp4_51_rdcsgn mismatch count: %zu\n", failures);
        return 1;
    }

    printf("fp4_51_rdcsgn: all checks passed (%zu dirty product cases)\n", loops);
    return 0;
}
