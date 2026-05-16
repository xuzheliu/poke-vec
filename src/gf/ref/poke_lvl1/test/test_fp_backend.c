#include <encoded_sizes.h>
#include <fp2.h>
#include <stdint.h>
#include <stdio.h>

static int
expect_true(uint32_t mask, const char *msg)
{
    if (mask != UINT32_MAX) {
        fprintf(stderr, "%s\n", msg);
        return 0;
    }
    return 1;
}

static int
test_fp_backend_shape(void)
{
#ifdef POKE_EXPECT_GF_BACKEND_RADIX52
    if (FP_LIMBS != 9 || sizeof(fp_t) != 9 * sizeof(digit_t)) {
        fprintf(stderr, "RADIX-52 backend must expose fp_t as 9 uint64 limbs\n");
        return 0;
    }
#else
    if (FP_LIMBS != NWORDS_FIELD || sizeof(fp_t) != NWORDS_FIELD * sizeof(digit_t)) {
        fprintf(stderr, "default backend must keep the generated field limb shape\n");
        return 0;
    }
#endif
    return 1;
}

static int
test_fp_arithmetic(void)
{
    fp_t a, b, c, expected, inv;
    unsigned char enc[FP_ENCODED_BYTES];

    fp_set_small(&a, 3);
    fp_set_small(&b, 5);
    fp_mul(&c, &a, &b);
    fp_set_small(&expected, 15);
    if (!expect_true(fp_is_equal(&c, &expected), "fp_mul(3, 5) != 15")) {
        return 0;
    }

    fp_sqr(&c, &b);
    fp_set_small(&expected, 25);
    if (!expect_true(fp_is_equal(&c, &expected), "fp_sqr(5) != 25")) {
        return 0;
    }

    fp_copy(&inv, &b);
    fp_inv(&inv);
    fp_mul(&c, &inv, &b);
    fp_set_one(&expected);
    if (!expect_true(fp_is_equal(&c, &expected), "fp_inv(5) * 5 != 1")) {
        return 0;
    }

    fp_encode(enc, &c);
    fp_decode(&expected, enc);
    if (!expect_true(fp_is_equal(&c, &expected), "fp_encode/fp_decode roundtrip failed")) {
        return 0;
    }

    return 1;
}

static int
test_fp2_arithmetic(void)
{
    fp2_t x, y, sqr, mul, inv, one;
    unsigned char enc[FP2_ENCODED_BYTES];

    fp_set_small(&x.re, 3);
    fp_set_small(&x.im, 5);
    fp2_sqr(&sqr, &x);
    fp2_mul(&mul, &x, &x);
    if (!expect_true(fp2_is_equal(&sqr, &mul), "fp2_sqr(x) != fp2_mul(x, x)")) {
        return 0;
    }

    fp2_copy(&inv, &x);
    fp2_inv(&inv);
    fp2_mul(&y, &x, &inv);
    fp2_set_one(&one);
    if (!expect_true(fp2_is_equal(&y, &one), "fp2_inv(x) * x != 1")) {
        return 0;
    }

    fp2_encode(enc, &x);
    fp2_decode(&y, enc);
    if (!expect_true(fp2_is_equal(&x, &y), "fp2_encode/fp2_decode roundtrip failed")) {
        return 0;
    }

    return 1;
}

int
main(void)
{
    return !(test_fp_backend_shape() && test_fp_arithmetic() && test_fp2_arithmetic());
}
