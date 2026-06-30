#include "test_radix51_common.h"

static int
limbs_to64_raw(fp_t *dst, const fp51_t *src)
{
    __uint128_t acc = 0;
    unsigned acc_bits = 0;
    unsigned out = 0;

    for (unsigned i = 0; i < FP51_LIMBS; i++) {
        if (((*src)[i] & ~FP51_MASK) != 0) {
            return 0;
        }
        acc |= ((__uint128_t)(*src)[i]) << acc_bits;
        acc_bits += FP51_RADIX;
        while (acc_bits >= 64 && out < NWORDS_FIELD) {
            (*dst)[out++] = (uint64_t)acc;
            acc >>= 64;
            acc_bits -= 64;
        }
    }
    while (out < NWORDS_FIELD) {
        (*dst)[out++] = (uint64_t)acc;
        acc >>= 64;
    }
    return 1;
}

int
main(void)
{
    const fp_t p64 = {
        0xffffffffffffffffULL,
        0xffffffffffffffffULL,
        0x3d346b3e65f69451ULL,
        0x7ef3ecff193099d0ULL,
        0x56ff93faead91477ULL,
        0xc6124673c50d17a5ULL,
        0x00006a0bf4180690ULL
    };
    fp_t got, one, round;
    fp51_t one51;
    __uint128_t carry;
    int ok = 1;

    ok &= (FP51_LIMBS == 9);
    ok &= (FP51_RADIX == 51);
    ok &= (FP51_MASK == 0x7ffffffffffffULL);
    ok &= (P51[0] == FP51_MASK && P51[1] == FP51_MASK);
    ok &= (P51[2] + 1 == 0x7da5148000000ULL);
    carry = (__uint128_t)P51[0] + 1;
    ok &= (((uint64_t)carry & FP51_MASK) == 0);
    carry >>= FP51_RADIX;
    carry += P51[1];
    ok &= (((uint64_t)carry & FP51_MASK) == 0);
    carry >>= FP51_RADIX;
    carry += P51[2];
    ok &= ((uint64_t)carry == P51[2] + 1);
    ok &= limbs_to64_raw(&got, (const fp51_t *)&P51);
    ok &= r51_fp_equal(&got, &p64);

    fp_set_one(&one);
    r51_from64(&one51, &one);
    r51_to64(&round, &one51);
    ok &= r51_fp_equal(&round, &one);

    if (!ok) {
        printf("radix51 constants: mismatch\n");
        return 1;
    }

    printf("radix51 constants: all checks passed\n");
    return 0;
}
