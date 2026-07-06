#include "fp2_51.h"
#include "fp2.h"

#include <string.h>

#include "fp648_r51_modarith.inc"

static void
fp51_copy(fp51_t *x, const fp51_t *y)
{
    memcpy(*x, *y, sizeof(*x));
}

static uint64_t
fp51_sub_limbs(fp51_t *x, const fp51_t *y, const uint64_t z[FP51_LIMBS])
{
    uint64_t borrow = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        const uint64_t yi = (*y)[i];
        const uint64_t zi = z[i] + borrow;
        const uint64_t next_borrow = (yi < zi) | ((zi == 0) & borrow);

        (*x)[i] = (yi - zi) & FP51_MASK;
        borrow = next_borrow;
    }
    return borrow;
}

static void
fp51_cond_sub_p(fp51_t *x)
{
    fp51_t t;
    const uint64_t borrow = fp51_sub_limbs(&t, x, P51);
    const uint64_t use_diff = (uint64_t)0 - (borrow ^ 1u);

    for (int i = 0; i < FP51_LIMBS; i++) {
        (*x)[i] = (t[i] & use_diff) | ((*x)[i] & ~use_diff);
    }
}

static void
fp51_carry(fp51_t *x)
{
    __uint128_t carry = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        carry += (*x)[i];
        (*x)[i] = (uint64_t)carry & FP51_MASK;
        carry >>= FP51_RADIX;
    }
}

static void
fp51_normalize(fp51_t *x)
{
    fp51_carry(x);
    fp51_cond_sub_p(x);
    fp51_cond_sub_p(x);
}

static void
fp51_set_zero(fp51_t *x)
{
    modzer(*x);
}

static void
fp51_set_one(fp51_t *x)
{
    modone(*x);
}

static uint32_t
fp51_is_zero(const fp51_t *x)
{
    return (uint32_t)0 - (uint32_t)modis0(*x);
}

static uint32_t
fp51_is_equal(const fp51_t *x, const fp51_t *y)
{
    return (uint32_t)0 - (uint32_t)modcmp(*x, *y);
}

static void
fp51_select(fp51_t *x, const fp51_t *a, const fp51_t *b, uint32_t ctl)
{
    const uint64_t mask = (uint64_t)0 - (uint64_t)(ctl & 1u);

    for (int i = 0; i < FP51_LIMBS; i++) {
        (*x)[i] = (*a)[i] ^ (((*a)[i] ^ (*b)[i]) & mask);
    }
}

static void
fp51_add(fp51_t *x, const fp51_t *y, const fp51_t *z)
{
    modadd(*y, *z, *x);
    (void)modfsb(*x);
}

static void
fp51_sub(fp51_t *x, const fp51_t *y, const fp51_t *z)
{
    modsub(*y, *z, *x);
    (void)modfsb(*x);
}

static void
fp51_neg(fp51_t *x, const fp51_t *y)
{
    modneg(*y, *x);
    (void)modfsb(*x);
}

static void
fp51_mul(fp51_t *x, const fp51_t *y, const fp51_t *z)
{
    modmul(*y, *z, *x);
    (void)modfsb(*x);
}

static void
fp51_sqr(fp51_t *x, const fp51_t *y)
{
    modsqr(*y, *x);
    (void)modfsb(*x);
}

static void
fp51_modpro(const fp51_t *w, fp51_t *z)
{
    modpro(*w, *z);
    (void)modfsb(*z);
}

static void
fp51_inv(fp51_t *x)
{
    modinv(*x, NULL, *x);
    (void)modfsb(*x);
}

static void
fp51_frommont(fp51_t *x, const fp51_t *y)
{
    redc(*y, *x);
}

static uint32_t
fp51_is_square(const fp51_t *x)
{
    return (uint32_t)0 - (uint32_t)modqr(NULL, *x);
}

static void
fp51_sqrt(fp51_t *x)
{
    fp51_t t, neg;

    fp51_modpro(x, &t);
    modmul(t, *x, *x);
    (void)modfsb(*x);
    fp51_frommont(&t, x);
    fp51_neg(&neg, x);
    fp51_select(x, x, &neg, (uint32_t)0 - (uint32_t)(t[0] & 1u));
}

static void
fp51_half(fp51_t *x, const fp51_t *y)
{
    modcpy(*y, *x);
    modhaf(*x);
    (void)modfsb(*x);
}

static uint32_t
fp51_sign(const fp51_t *x)
{
    fp51_t t;

    fp51_frommont(&t, x);
    return (uint32_t)0 - (uint32_t)(t[0] & 1u);
}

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
    fp51_set_one(&x->re);
    fp51_set_zero(&x->im);
}

uint32_t
fp2_51_is_zero(const fp2_51t *x)
{
    return fp51_is_zero(&x->re) & fp51_is_zero(&x->im);
}

uint32_t
fp2_51_is_equal(const fp2_51t *x, const fp2_51t *y)
{
    return fp51_is_equal(&x->re, &y->re) & fp51_is_equal(&x->im, &y->im);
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
    fp51_normalize(&x->re);
    fp51_normalize(&x->im);
}

void
fp2_51_add(fp2_51t *x, const fp2_51t *y, const fp2_51t *z)
{
    fp51_add(&x->re, &y->re, &z->re);
    fp51_add(&x->im, &y->im, &z->im);
}

void
fp2_51_sub(fp2_51t *x, const fp2_51t *y, const fp2_51t *z)
{
    fp51_sub(&x->re, &y->re, &z->re);
    fp51_sub(&x->im, &y->im, &z->im);
}

void
fp2_51_neg(fp2_51t *x, const fp2_51t *y)
{
    fp51_neg(&x->re, &y->re);
    fp51_neg(&x->im, &y->im);
}

void
fp2_51_sqr(fp2_51t *x, const fp2_51t *y)
{
    fp51_t sum, diff, im;

    fp51_add(&sum, &y->re, &y->im);
    fp51_sub(&diff, &y->re, &y->im);
    fp51_mul(&im, &y->re, &y->im);
    fp51_add(&x->im, &im, &im);
    fp51_mul(&x->re, &sum, &diff);
}

void
fp2_51_mul(fp2_51t *x, const fp2_51t *y, const fp2_51t *z)
{
    fp51_t t0, t1, re;

    fp51_add(&t0, &y->re, &y->im);
    fp51_add(&t1, &z->re, &z->im);
    fp51_mul(&t0, &t0, &t1);
    fp51_mul(&t1, &y->im, &z->im);
    fp51_mul(&re, &y->re, &z->re);
    fp51_sub(&x->im, &t0, &t1);
    fp51_sub(&x->im, &x->im, &re);
    fp51_sub(&x->re, &re, &t1);
}

void
fp2_51_inv(fp2_51t *x)
{
    fp51_t t0, t1;

    fp51_sqr(&t0, &x->re);
    fp51_sqr(&t1, &x->im);
    fp51_add(&t0, &t0, &t1);
    fp51_inv(&t0);
    fp51_mul(&x->re, &x->re, &t0);
    fp51_mul(&x->im, &x->im, &t0);
    fp51_neg(&x->im, &x->im);
}

void
fp2_51_sqrt(fp2_51t *x)
{
    fp51_t sqrt_delta, tmp;
    fp51_t y0, y1;

    fp51_sqr(&sqrt_delta, &x->re);
    fp51_sqr(&tmp, &x->im);
    fp51_add(&sqrt_delta, &sqrt_delta, &tmp);
    fp51_sqrt(&sqrt_delta);

    fp51_add(&y0, &x->re, &sqrt_delta);
    fp51_half(&y0, &y0);

    uint32_t x1_is_zero = fp51_is_zero(&x->im);
    fp51_select(&y0, &y0, &x->re, x1_is_zero);

    uint32_t nqr = ~fp51_is_square(&y0);
    fp51_neg(&tmp, &y0);
    fp51_select(&y0, &y0, &tmp, nqr & x1_is_zero);
    fp51_sub(&tmp, &y0, &sqrt_delta);
    fp51_select(&y0, &y0, &tmp, nqr & ~x1_is_zero);

    fp51_sqrt(&y0);
    fp51_add(&tmp, &y0, &y0);
    fp51_inv(&tmp);
    fp51_mul(&y1, &x->im, &tmp);

    fp51_t swap_tmp;
    uint32_t swap = nqr & x1_is_zero;
    fp51_copy(&swap_tmp, &y0);
    fp51_select(&y0, &y0, &y1, swap);
    fp51_select(&y1, &y1, &swap_tmp, swap);

    uint32_t y0_is_zero = fp51_is_zero(&y0);
    uint32_t y0_is_odd = fp51_sign(&y0);
    uint32_t y1_is_odd = fp51_sign(&y1);
    uint32_t negate_output = y0_is_odd | (y0_is_zero & y1_is_odd);

    fp51_neg(&tmp, &y0);
    fp51_select(&x->re, &y0, &tmp, negate_output);
    fp51_neg(&tmp, &y1);
    fp51_select(&x->im, &y1, &tmp, negate_output);
}

void
fp2_51_batched_inv(fp2_51t *x, int len)
{
    if (len <= 0) {
        return;
    }

    fp2_51t t1[len], t2[len], inverse;

    fp2_51_copy(&t1[0], &x[0]);
    for (int i = 1; i < len; i++) {
        fp2_51_mul(&t1[i], &t1[i - 1], &x[i]);
    }

    fp2_51_copy(&inverse, &t1[len - 1]);
    fp2_51_inv(&inverse);

    fp2_51_copy(&t2[0], &inverse);
    for (int i = 1; i < len; i++) {
        fp2_51_mul(&t2[i], &t2[i - 1], &x[len - i]);
    }

    fp2_51_copy(&x[0], &t2[len - 1]);
    for (int i = 1; i < len; i++) {
        fp2_51_mul(&x[i], &t1[i - 1], &t2[len - i - 1]);
    }
}
