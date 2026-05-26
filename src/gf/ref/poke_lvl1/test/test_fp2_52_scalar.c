#include "fp2.h"
#include "fp2_52.h"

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
fp52_exact_equal(const fp52_t *a, const fp52_t *b)
{
    for (size_t i = 0; i < FP52_LIMBS; i++) {
        if ((*a)[i] != (*b)[i]) {
            return 0;
        }
    }
    return 1;
}

static int
fp2_52_exact_equal(const fp2_52t *a, const fp2_52t *b)
{
    return fp52_exact_equal(&a->re, &b->re) && fp52_exact_equal(&a->im, &b->im);
}

static void
fp52_add_p_raw(fp52_t *x)
{
    __uint128_t carry = 0;

    for (size_t i = 0; i < FP52_LIMBS; i++) {
        carry += (__uint128_t)(*x)[i] + P52[i];
        (*x)[i] = (uint64_t)carry & FP52_MASK;
        carry >>= FP52_RADIX;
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

static void
mp_52to64_local(fp_t *dst, const fp52_t *src)
{
    __uint128_t acc = 0;
    unsigned acc_bits = 0;
    unsigned out = 0;

    for (unsigned i = 0; i < FP52_LIMBS; i++) {
        acc |= ((__uint128_t)(*src)[i]) << acc_bits;
        acc_bits += FP52_RADIX;

        while (acc_bits >= 64 && out < NWORDS_FIELD) {
            (*dst)[out++] = (uint64_t)acc;
            acc >>= 64;
            acc_bits -= 64;
        }
    }

    while (out < NWORDS_FIELD) {
        (*dst)[out++] = 0;
    }
    fp_mul(dst, dst, (const fp_t *)&montRdiv);
}

static void
mp_64to52_local(fp52_t *dst, const fp_t *src)
{
    fp_t tmp;
    __uint128_t acc = 0;
    unsigned acc_bits = 0;
    unsigned out = 0;

    fp_mul(&tmp, src, (const fp_t *)&montRmul);
    for (unsigned i = 0; i < NWORDS_FIELD; i++) {
        acc |= ((__uint128_t)tmp[i]) << acc_bits;
        acc_bits += 64;

        while (acc_bits >= FP52_RADIX && out < FP52_LIMBS) {
            (*dst)[out++] = (uint64_t)acc & FP52_MASK;
            acc >>= FP52_RADIX;
            acc_bits -= FP52_RADIX;
        }
    }

    while (out < FP52_LIMBS) {
        (*dst)[out++] = (uint64_t)acc & FP52_MASK;
        acc >>= FP52_RADIX;
    }
}

static void
fp2_64to52(fp2_52t *dst, const fp2_t *src)
{
    mp_64to52_local(&dst->re, &src->re);
    mp_64to52_local(&dst->im, &src->im);
}

static void
fp2_52to64(fp2_t *dst, const fp2_52t *src)
{
    mp_52to64_local(&dst->re, &src->re);
    mp_52to64_local(&dst->im, &src->im);
}

static int
check_match(const fp2_t *expected, const fp2_52t *got52, const char *label)
{
    fp2_t got;

    fp2_52to64(&got, got52);
    if (!fp2_exact_equal(expected, &got)) {
        printf("[FAIL] %s mismatch\n", label);
        return 0;
    }
    return 1;
}

static int
check_one(const fp2_52t *x, const char *label)
{
    fp2_t one;
    fp2_52t one52;

    fp2_set_one(&one);
    fp2_64to52(&one52, &one);
    if (fp2_52_is_equal(x, &one52) != 0xffffffffu) {
        printf("[FAIL] %s is not one\n", label);
        return 0;
    }
    return 1;
}

int
main(void)
{
    fp2_t a64, b64, expected;
    fp2_52t a52, b52, out52;
    int ok = 1;

    set_deterministic_fp2(&a64, 0x0123456789abcdefULL);
    set_deterministic_fp2(&b64, 0xfedcba9876543210ULL);
    fp2_64to52(&a52, &a64);
    fp2_64to52(&b52, &b64);

    fp2_52_copy(&out52, &a52);
    ok &= check_match(&a64, &out52, "copy");

    fp2_52_set_zero(&out52);
    ok &= (fp2_52_is_zero(&out52) == 0xffffffffu);

    fp2_52_set_one(&out52);
    ok &= check_one(&out52, "set_one");

    fp2_add(&expected, &a64, &b64);
    fp2_52_add(&out52, &a52, &b52);
    ok &= check_match(&expected, &out52, "add");

    fp2_sub(&expected, &a64, &b64);
    fp2_52_sub(&out52, &a52, &b52);
    ok &= check_match(&expected, &out52, "sub");

    fp2_neg(&expected, &a64);
    fp2_52_neg(&out52, &a52);
    ok &= check_match(&expected, &out52, "neg");

    fp2_sqr(&expected, &a64);
    fp2_52_sqr(&out52, &a52);
    ok &= check_match(&expected, &out52, "sqr");

    fp2_mul(&expected, &a64, &b64);
    fp2_52_mul(&out52, &a52, &b52);
    ok &= check_match(&expected, &out52, "mul");

    fp2_52_copy(&out52, &a52);
    fp52_add_p_raw(&out52.re);
    fp52_add_p_raw(&out52.im);
    fp2_52_normalize(&out52);
    if (!fp2_52_exact_equal(&out52, &a52)) {
        printf("[FAIL] normalize mismatch\n");
        ok = 0;
    }

    fp2_52_copy(&out52, &a52);
    fp2_52_inv(&out52);
    fp2_52_mul(&out52, &out52, &a52);
    ok &= check_one(&out52, "inv");

    fp2_52t batch[2] = { a52, b52 };
    fp2_52_batched_inv(batch, 2);
    fp2_52_mul(&out52, &batch[0], &a52);
    ok &= check_one(&out52, "batched_inv[0]");
    fp2_52_mul(&out52, &batch[1], &b52);
    ok &= check_one(&out52, "batched_inv[1]");

    fp2_52_sqr(&out52, &a52);
    fp2_52_sqrt(&out52);
    fp2_52_sqr(&out52, &out52);
    fp2_sqr(&expected, &a64);
    ok &= check_match(&expected, &out52, "sqrt");

    fp2_52_select(&out52, &a52, &b52, 0xffffffffu);
    ok &= (fp2_52_is_equal(&out52, &b52) == 0xffffffffu);
    fp2_52_select(&out52, &a52, &b52, 0x00000000u);
    ok &= (fp2_52_is_equal(&out52, &a52) == 0xffffffffu);

    if (!ok) {
        return 1;
    }
    printf("fp2_52 scalar API test passed\n");
    return 0;
}
