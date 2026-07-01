#include "fp2.h"
#include "fp2_51.h"

#include <stdint.h>
#include <stdio.h>

static int
fp_exact_equal(const fp_t *a, const fp_t *b)
{
    for (size_t i = 0; i < NWORDS_FIELD; i++) {
        if ((*a)[i] != (*b)[i]) {
            return 0;
        }
    }
    return 1;
}

static int
fp2_exact_equal(const fp2_t *a, const fp2_t *b)
{
    return fp_exact_equal(&a->re, &b->re) && fp_exact_equal(&a->im, &b->im);
}

static int
fp51_exact_equal(const fp51_t *a, const fp51_t *b)
{
    for (size_t i = 0; i < FP51_LIMBS; i++) {
        if ((*a)[i] != (*b)[i]) {
            return 0;
        }
    }
    return 1;
}

static int
fp2_51_exact_equal(const fp2_51t *a, const fp2_51t *b)
{
    return fp51_exact_equal(&a->re, &b->re) && fp51_exact_equal(&a->im, &b->im);
}

static void
fp51_add_p_raw(fp51_t *x)
{
    __uint128_t carry = 0;

    for (size_t i = 0; i < FP51_LIMBS; i++) {
        carry += (__uint128_t)(*x)[i] + P51[i];
        (*x)[i] = (uint64_t)carry & FP51_MASK;
        carry >>= FP51_RADIX;
    }
}

static void
set_deterministic_fp(fp_t *x, uint64_t seed)
{
    fp_t t0, t1;

    fp_set_small(x, (digit_t)(seed & 0xffffffffu));
    fp_set_small(&t0, (digit_t)((seed >> 32) & 0xffffffffu));
    fp_set_small(&t1, (digit_t)((seed * 0x9e3779b97f4a7c15ULL) >> 32));
    fp_add(x, x, &t0);
    fp_mul(x, x, &t1);
}

static void
set_deterministic_fp2(fp2_t *x, uint64_t seed)
{
    set_deterministic_fp(&x->re, seed ^ 0x243f6a8885a308d3ULL);
    set_deterministic_fp(&x->im, seed ^ 0x13198a2e03707344ULL);
}

static int
check_match(const fp2_t *expected, const fp2_51t *got51, const char *label)
{
    fp2_t got;

    fp2_51to64(&got, got51);
    if (!fp2_exact_equal(expected, &got)) {
        printf("[FAIL] %s mismatch\n", label);
        return 0;
    }
    return 1;
}

static int
check_one(const fp2_51t *x, const char *label)
{
    fp2_t one;
    fp2_51t one51;

    fp2_set_one(&one);
    fp2_64to51(&one51, &one);
    if (fp2_51_is_equal(x, &one51) != 0xffffffffu) {
        printf("[FAIL] %s is not one\n", label);
        return 0;
    }
    return 1;
}

int
main(void)
{
    fp2_t a64, b64, expected, roundtrip;
    fp2_51t a51, b51, out51;
    int ok = 1;

    set_deterministic_fp2(&a64, 0x0123456789abcdefULL);
    set_deterministic_fp2(&b64, 0xfedcba9876543210ULL);
    fp2_64to51(&a51, &a64);
    fp2_64to51(&b51, &b64);
    fp2_51to64(&roundtrip, &a51);
    ok &= fp2_exact_equal(&roundtrip, &a64);

    fp2_51_copy(&out51, &a51);
    ok &= check_match(&a64, &out51, "copy");

    fp2_51_set_zero(&out51);
    ok &= (fp2_51_is_zero(&out51) == 0xffffffffu);

    fp2_51_set_one(&out51);
    ok &= check_one(&out51, "set_one");

    fp2_add(&expected, &a64, &b64);
    fp2_51_add(&out51, &a51, &b51);
    ok &= check_match(&expected, &out51, "add");

    fp2_sub(&expected, &a64, &b64);
    fp2_51_sub(&out51, &a51, &b51);
    ok &= check_match(&expected, &out51, "sub");

    fp2_neg(&expected, &a64);
    fp2_51_neg(&out51, &a51);
    ok &= check_match(&expected, &out51, "neg");

    fp2_sqr(&expected, &a64);
    fp2_51_sqr(&out51, &a51);
    ok &= check_match(&expected, &out51, "sqr");

    fp2_mul(&expected, &a64, &b64);
    fp2_51_mul(&out51, &a51, &b51);
    ok &= check_match(&expected, &out51, "mul");

    fp2_51_copy(&out51, &a51);
    fp51_add_p_raw(&out51.re);
    fp51_add_p_raw(&out51.im);
    fp2_51_normalize(&out51);
    if (!fp2_51_exact_equal(&out51, &a51)) {
        printf("[FAIL] normalize mismatch\n");
        ok = 0;
    }

    fp2_51_copy(&out51, &a51);
    fp2_51_inv(&out51);
    fp2_51_mul(&out51, &out51, &a51);
    ok &= check_one(&out51, "inv");

    fp2_51t batch[2] = { a51, b51 };
    fp2_51_batched_inv(batch, 2);
    fp2_51_mul(&out51, &batch[0], &a51);
    ok &= check_one(&out51, "batched_inv[0]");
    fp2_51_mul(&out51, &batch[1], &b51);
    ok &= check_one(&out51, "batched_inv[1]");

    fp2_51_sqr(&out51, &a51);
    fp2_51_sqrt(&out51);
    fp2_51_sqr(&out51, &out51);
    fp2_sqr(&expected, &a64);
    ok &= check_match(&expected, &out51, "sqrt");

    fp2_51_select(&out51, &a51, &b51, 0xffffffffu);
    ok &= (fp2_51_is_equal(&out51, &b51) == 0xffffffffu);
    fp2_51_select(&out51, &a51, &b51, 0x00000000u);
    ok &= (fp2_51_is_equal(&out51, &a51) == 0xffffffffu);

    if (!ok) {
        return 1;
    }
    printf("fp2_51 scalar API test passed\n");
    return 0;
}
