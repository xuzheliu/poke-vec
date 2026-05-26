#include "fp431_vec.h"

#include <stdint.h>
#include <string.h>

#undef sspint
#undef spint
#undef dpint
#undef sdpint
#undef FP52_RADIX
#undef FP52_MASK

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
#include "../../../../gf/ref/poke_lvl1/fp_p431_radix52.c"

static void
fp2_52_add_scalar(fp2_52t *x, const fp2_52t *y, const fp2_52t *z)
{
    fp52_backend_add((fp_t *)&x->re, (const fp_t *)&y->re, (const fp_t *)&z->re);
    fp52_backend_add((fp_t *)&x->im, (const fp_t *)&y->im, (const fp_t *)&z->im);
}

static void
fp2_52_mul_scalar(fp2_52t *x, const fp2_52t *y, const fp2_52t *z)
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

static void
fp2_52_sqr_scalar(fp2_52t *x, const fp2_52t *y)
{
    fp_t sum, diff;

    fp52_backend_add(&sum, (const fp_t *)&y->re, (const fp_t *)&y->im);
    fp52_backend_sub(&diff, (const fp_t *)&y->re, (const fp_t *)&y->im);
    fp52_backend_mul((fp_t *)&x->im, (const fp_t *)&y->re, (const fp_t *)&y->im);
    fp52_backend_add((fp_t *)&x->im, (const fp_t *)&x->im, (const fp_t *)&x->im);
    fp52_backend_mul((fp_t *)&x->re, &sum, &diff);
}

void
bench_fp2_52_sqrt(fp2_52t *x)
{
    fp_t sqrt_delta, tmp;
    fp_t y0, y1;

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
    uint8_t tmp_bytes[FP_ENCODED_BYTES];
    fp52_backend_encode(tmp_bytes, &y0);
    uint32_t y0_is_odd = -((uint32_t)tmp_bytes[0] & 1);
    fp52_backend_encode(tmp_bytes, &y1);
    uint32_t y1_is_odd = -((uint32_t)tmp_bytes[0] & 1);

    uint32_t negate_output = y0_is_odd | (y0_is_zero & y1_is_odd);
    fp52_backend_neg(&tmp, &y0);
    fp52_backend_select((fp_t *)&x->re, &y0, &tmp, negate_output);
    fp52_backend_neg(&tmp, &y1);
    fp52_backend_select((fp_t *)&x->im, &y1, &tmp, negate_output);
}

void
bench_recover_y52(fp2_52t *y, const fp2_52t *x, const fp2_52t *A)
{
    fp2_52t t0;

    fp2_52_sqr_scalar(&t0, x);
    fp2_52_mul_scalar(y, &t0, A);
    fp2_52_add_scalar(y, y, x);
    fp2_52_mul_scalar(&t0, &t0, x);
    fp2_52_add_scalar(y, y, &t0);
    bench_fp2_52_sqrt(y);
}

void
bench_rhs52(fp2_52t *rhs, const fp2_52t *x, const fp2_52t *A)
{
    fp2_52t t0;

    fp2_52_sqr_scalar(&t0, x);
    fp2_52_mul_scalar(rhs, &t0, A);
    fp2_52_add_scalar(rhs, rhs, x);
    fp2_52_mul_scalar(&t0, &t0, x);
    fp2_52_add_scalar(rhs, rhs, &t0);
}

void
bench_fp2_52_square(fp2_52t *out, const fp2_52t *in)
{
    fp2_52_sqr_scalar(out, in);
}
