#include <stdint.h>
#include <string.h>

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
#include "../../../gf/ref/poke_lvl1/fp_p431_radix52.c"

#define FP2_52_LIMBS 9

typedef uint64_t fp2_52_limb_t[FP2_52_LIMBS];
typedef struct fp2_52_scalar_t {
    fp2_52_limb_t re;
    fp2_52_limb_t im;
} fp2_52_scalar_t;

static void
fp2_52_copy(fp2_52_scalar_t *x, const fp2_52_scalar_t *y)
{
    memcpy(x->re, y->re, sizeof(x->re));
    memcpy(x->im, y->im, sizeof(x->im));
}

static void
fp2_52_mul(fp2_52_scalar_t *x, const fp2_52_scalar_t *y, const fp2_52_scalar_t *z)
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
fp2_52_inv(fp2_52_scalar_t *x)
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
fp2_52_batched_inv(fp2_52_scalar_t *x, int len)
{
    fp2_52_scalar_t t1[len], t2[len], inverse;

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
