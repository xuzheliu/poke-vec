#include "fp2_51.h"
#include "fp2.h"

#include <string.h>

void
mp_51to64(fp_t *dst, const fp51_t *src)
{
    __uint128_t acc = 0;
    unsigned acc_bits = 0;
    unsigned out = 0;

    for (unsigned i = 0; i < FP51_LIMBS; i++) {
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
    fp_mul(dst, dst, (const fp_t *)&montRdiv51);
}

void
mp_64to51(fp51_t *dst, const fp_t *src)
{
    fp_t tmp;
    __uint128_t acc = 0;
    unsigned acc_bits = 0;
    unsigned out = 0;

    fp_mul(&tmp, src, (const fp_t *)&montRmul51);
    for (unsigned i = 0; i < NWORDS_FIELD; i++) {
        acc |= ((__uint128_t)tmp[i]) << acc_bits;
        acc_bits += 64;

        while (acc_bits >= FP51_RADIX && out < FP51_LIMBS) {
            (*dst)[out++] = (uint64_t)acc & FP51_MASK;
            acc >>= FP51_RADIX;
            acc_bits -= FP51_RADIX;
        }
    }

    while (out < FP51_LIMBS) {
        (*dst)[out++] = (uint64_t)acc & FP51_MASK;
        acc >>= FP51_RADIX;
    }
}

void
fp2_51to64(fp2_t *dst, const fp2_51t *src)
{
    mp_51to64(&dst->re, &src->re);
    mp_51to64(&dst->im, &src->im);
}

void
fp2_64to51(fp2_51t *dst, const fp2_t *src)
{
    mp_64to51(&dst->re, &src->re);
    mp_64to51(&dst->im, &src->im);
}

void
fp2_51_copy(fp2_51t *x, const fp2_51t *y)
{
    memcpy(x, y, sizeof(*x));
}

void
fp2_51_set_zero(fp2_51t *x)
{
    memset(x, 0, sizeof(*x));
}

void
fp2_51_set_one(fp2_51t *x)
{
    memcpy(x->re, ONE_51, sizeof(x->re));
    memset(x->im, 0, sizeof(x->im));
}

uint32_t
fp2_51_is_zero(const fp2_51t *x)
{
    fp2_t x64;

    fp2_51to64(&x64, x);
    return fp2_is_zero(&x64);
}

uint32_t
fp2_51_is_equal(const fp2_51t *x, const fp2_51t *y)
{
    fp2_t x64, y64;

    fp2_51to64(&x64, x);
    fp2_51to64(&y64, y);
    return fp2_is_equal(&x64, &y64);
}

void
fp2_51_select(fp2_51t *x, const fp2_51t *a, const fp2_51t *b, uint32_t ctl)
{
    const uint64_t mask = (uint64_t)0 - (uint64_t)(ctl & 1u);

    for (size_t i = 0; i < FP51_LIMBS; i++) {
        x->re[i] = a->re[i] ^ ((a->re[i] ^ b->re[i]) & mask);
        x->im[i] = a->im[i] ^ ((a->im[i] ^ b->im[i]) & mask);
    }
}

void
fp2_51_normalize(fp2_51t *x)
{
    fp2_t x64;

    fp2_51to64(&x64, x);
    fp2_64to51(x, &x64);
}

void
fp2_51_add(fp2_51t *x, const fp2_51t *y, const fp2_51t *z)
{
    fp2_t x64, y64, z64;

    fp2_51to64(&y64, y);
    fp2_51to64(&z64, z);
    fp2_add(&x64, &y64, &z64);
    fp2_64to51(x, &x64);
}

void
fp2_51_sub(fp2_51t *x, const fp2_51t *y, const fp2_51t *z)
{
    fp2_t x64, y64, z64;

    fp2_51to64(&y64, y);
    fp2_51to64(&z64, z);
    fp2_sub(&x64, &y64, &z64);
    fp2_64to51(x, &x64);
}

void
fp2_51_neg(fp2_51t *x, const fp2_51t *y)
{
    fp2_t x64, y64;

    fp2_51to64(&y64, y);
    fp2_neg(&x64, &y64);
    fp2_64to51(x, &x64);
}

void
fp2_51_sqr(fp2_51t *x, const fp2_51t *y)
{
    fp2_t x64, y64;

    fp2_51to64(&y64, y);
    fp2_sqr(&x64, &y64);
    fp2_64to51(x, &x64);
}

void
fp2_51_mul(fp2_51t *x, const fp2_51t *y, const fp2_51t *z)
{
    fp2_t x64, y64, z64;

    fp2_51to64(&y64, y);
    fp2_51to64(&z64, z);
    fp2_mul(&x64, &y64, &z64);
    fp2_64to51(x, &x64);
}

void
fp2_51_inv(fp2_51t *x)
{
    fp2_t x64;

    fp2_51to64(&x64, x);
    fp2_inv(&x64);
    fp2_64to51(x, &x64);
}

void
fp2_51_sqrt(fp2_51t *x)
{
    fp2_t x64;

    fp2_51to64(&x64, x);
    fp2_sqrt(&x64);
    fp2_64to51(x, &x64);
}

void
fp2_51_batched_inv(fp2_51t *x, int len)
{
    if (len <= 0) {
        return;
    }

    fp2_t x64[len];

    for (int i = 0; i < len; i++) {
        fp2_51to64(&x64[i], &x[i]);
    }
    fp2_batched_inv(x64, len);
    for (int i = 0; i < len; i++) {
        fp2_64to51(&x[i], &x64[i]);
    }
}
