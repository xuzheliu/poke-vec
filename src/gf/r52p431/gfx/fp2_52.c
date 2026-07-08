#define POKE_GF_BACKEND_RADIX52 1

#define p fp52_backend_p
#define ZERO fp52_backend_ZERO
#define ONE fp52_backend_ONE
#define fp_set_small fp52_backend_set_small
#define fp_set_zero fp52_backend_set_zero
#define fp_set_one fp52_backend_set_one
#define fp_is_equal fp52_backend_is_equal
#define fp_is_zero fp52_backend_is_zero
#define fp_copy fp52_backend_copy
#define fp_encode fp52_backend_encode
#define fp_decode_reduce fp52_backend_decode_reduce
#define fp_decode fp52_backend_decode
#define fp_select fp52_backend_select
#define fp_cswap fp52_backend_cswap
#define fp_add fp52_backend_add
#define fp_sub fp52_backend_sub
#define fp_neg fp52_backend_neg
#define fp_sqr fp52_backend_sqr
#define fp_mul fp52_backend_mul
#define fp_inv fp52_backend_inv
#define fp_is_square fp52_backend_is_square
#define fp_sqrt fp52_backend_sqrt
#define fp_half fp52_backend_half
#define fp_tomont fp52_backend_tomont
#define fp_frommont fp52_backend_frommont
#define fp_mont_setone fp52_backend_mont_setone

#include "fp2_52.h"

#include <stdint.h>
#include <string.h>

#undef sspint
#undef spint
#undef dpint
#undef sdpint
#undef FP52_RADIX
#undef FP52_MASK

#include "../../../gf/ref/poke_lvl1/fp_p431_radix52.c"

void
fp2_52_copy(fp2_52t *x, const fp2_52t *y)
{
    memcpy(x->re, y->re, sizeof(x->re));
    memcpy(x->im, y->im, sizeof(x->im));
}

void
fp2_52_set_zero(fp2_52t *x)
{
    fp52_backend_set_zero((fp_t *)&x->re);
    fp52_backend_set_zero((fp_t *)&x->im);
}

void
fp2_52_set_one(fp2_52t *x)
{
    fp52_backend_set_one((fp_t *)&x->re);
    fp52_backend_set_zero((fp_t *)&x->im);
}

uint32_t
fp2_52_is_zero(const fp2_52t *x)
{
    return fp52_backend_is_zero((const fp_t *)&x->re) &
           fp52_backend_is_zero((const fp_t *)&x->im);
}

uint32_t
fp2_52_is_equal(const fp2_52t *x, const fp2_52t *y)
{
    return fp52_backend_is_equal((const fp_t *)&x->re, (const fp_t *)&y->re) &
           fp52_backend_is_equal((const fp_t *)&x->im, (const fp_t *)&y->im);
}

void
fp2_52_select(fp2_52t *x, const fp2_52t *a, const fp2_52t *b, uint32_t ctl)
{
    fp52_backend_select((fp_t *)&x->re, (const fp_t *)&a->re, (const fp_t *)&b->re, ctl);
    fp52_backend_select((fp_t *)&x->im, (const fp_t *)&a->im, (const fp_t *)&b->im, ctl);
}

void
fp2_52_normalize(fp2_52t *x)
{
    (void)modfsb((spint *)x->re);
    (void)modfsb((spint *)x->im);
}

void
fp2_52_add(fp2_52t *x, const fp2_52t *y, const fp2_52t *z)
{
    fp52_backend_add((fp_t *)&x->re, (const fp_t *)&y->re, (const fp_t *)&z->re);
    fp52_backend_add((fp_t *)&x->im, (const fp_t *)&y->im, (const fp_t *)&z->im);
}

void
fp2_52_sub(fp2_52t *x, const fp2_52t *y, const fp2_52t *z)
{
    fp52_backend_sub((fp_t *)&x->re, (const fp_t *)&y->re, (const fp_t *)&z->re);
    fp52_backend_sub((fp_t *)&x->im, (const fp_t *)&y->im, (const fp_t *)&z->im);
}

void
fp2_52_neg(fp2_52t *x, const fp2_52t *y)
{
    fp52_backend_neg((fp_t *)&x->re, (const fp_t *)&y->re);
    fp52_backend_neg((fp_t *)&x->im, (const fp_t *)&y->im);
}

void
fp2_52_sqr(fp2_52t *x, const fp2_52t *y)
{
    fp_t sum, diff;

    fp52_backend_add(&sum, (const fp_t *)&y->re, (const fp_t *)&y->im);
    fp52_backend_sub(&diff, (const fp_t *)&y->re, (const fp_t *)&y->im);
    fp52_backend_mul((fp_t *)&x->im, (const fp_t *)&y->re, (const fp_t *)&y->im);
    fp52_backend_add((fp_t *)&x->im, (const fp_t *)&x->im, (const fp_t *)&x->im);
    fp52_backend_mul((fp_t *)&x->re, &sum, &diff);
}

void
fp2_52_mul(fp2_52t *x, const fp2_52t *y, const fp2_52t *z)
{
    fp_t t0, t1;

    fp52_backend_add(&t0, (const fp_t *)&y->re, (const fp_t *)&y->im);
    fp52_backend_add(&t1, (const fp_t *)&z->re, (const fp_t *)&z->im);
    fp52_backend_mul(&t0, &t0, &t1);
    fp52_backend_mul(&t1, (const fp_t *)&y->im, (const fp_t *)&z->im);
    fp52_backend_mul((fp_t *)&x->re, (const fp_t *)&y->re, (const fp_t *)&z->re);
    fp52_backend_sub((fp_t *)&x->im, &t0, &t1);
    fp52_backend_sub((fp_t *)&x->im, (const fp_t *)&x->im, (const fp_t *)&x->re);
    fp52_backend_sub((fp_t *)&x->re, (const fp_t *)&x->re, &t1);
}

void
fp2_52_inv(fp2_52t *x)
{
    fp_t t0, t1;

    fp52_backend_sqr(&t0, (const fp_t *)&x->re);
    fp52_backend_sqr(&t1, (const fp_t *)&x->im);
    fp52_backend_add(&t0, &t0, &t1);
    fp52_backend_inv(&t0);
    fp52_backend_mul((fp_t *)&x->re, (const fp_t *)&x->re, &t0);
    fp52_backend_mul((fp_t *)&x->im, (const fp_t *)&x->im, &t0);
    fp52_backend_neg((fp_t *)&x->im, (const fp_t *)&x->im);
}

void
fp2_52_sqrt(fp2_52t *x)
{
    fp_t sqrt_delta, tmp;
    fp_t y0, y1;
    uint8_t tmp_bytes[FP_ENCODED_BYTES];

    fp52_backend_sqr(&sqrt_delta, (const fp_t *)&x->re);
    fp52_backend_sqr(&tmp, (const fp_t *)&x->im);
    fp52_backend_add(&sqrt_delta, &sqrt_delta, &tmp);
    fp52_backend_sqrt(&sqrt_delta);

    fp52_backend_add(&y0, (const fp_t *)&x->re, &sqrt_delta);
    fp52_backend_half(&y0, &y0);

    uint32_t x1_is_zero = fp52_backend_is_zero((const fp_t *)&x->im);
    fp52_backend_select(&y0, &y0, (const fp_t *)&x->re, x1_is_zero);

    uint32_t nqr = ~fp52_backend_is_square(&y0);
    fp52_backend_neg(&tmp, &y0);
    fp52_backend_select(&y0, &y0, &tmp, nqr & x1_is_zero);
    fp52_backend_sub(&tmp, &y0, &sqrt_delta);
    fp52_backend_select(&y0, &y0, &tmp, nqr & ~x1_is_zero);

    fp52_backend_sqrt(&y0);
    fp52_backend_add(&tmp, &y0, &y0);
    fp52_backend_inv(&tmp);
    fp52_backend_mul(&y1, (const fp_t *)&x->im, &tmp);

    fp52_backend_cswap(&y0, &y1, nqr & x1_is_zero);

    uint32_t y0_is_zero = fp52_backend_is_zero(&y0);
    fp52_backend_encode(tmp_bytes, &y0);
    uint32_t y0_is_odd = -((uint32_t)tmp_bytes[0] & 1u);
    fp52_backend_encode(tmp_bytes, &y1);
    uint32_t y1_is_odd = -((uint32_t)tmp_bytes[0] & 1u);

    uint32_t negate_output = y0_is_odd | (y0_is_zero & y1_is_odd);
    fp52_backend_neg(&tmp, &y0);
    fp52_backend_select((fp_t *)&x->re, &y0, &tmp, negate_output);
    fp52_backend_neg(&tmp, &y1);
    fp52_backend_select((fp_t *)&x->im, &y1, &tmp, negate_output);
}

void
fp2_52_batched_inv(fp2_52t *x, int len)
{
    fp2_52t t1[len], t2[len], inverse;

    fp2_52_copy(&t1[0], &x[0]);
    for (int i = 1; i < len; i++) {
        fp2_52_mul(&t1[i], &t1[i - 1], &x[i]);
    }

    fp2_52_copy(&inverse, &t1[len - 1]);
    fp2_52_inv(&inverse);

    fp2_52_copy(&t2[0], &inverse);
    for (int i = 1; i < len; i++) {
        fp2_52_mul(&t2[i], &t2[i - 1], &x[len - i]);
    }

    fp2_52_copy(&x[0], &t2[len - 1]);
    for (int i = 1; i < len; i++) {
        fp2_52_mul(&x[i], &t1[i - 1], &t2[len - i - 1]);
    }
}
