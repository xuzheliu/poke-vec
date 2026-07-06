#include "fp2_51.h"

void
bench_fp2_51_sqrt(fp2_51t *x)
{
    fp2_51_sqrt(x);
}

void
bench_recover_y51(fp2_51t *y, const fp2_51t *x, const fp2_51t *A)
{
    fp2_51t t0;

    fp2_51_sqr(&t0, x);
    fp2_51_mul(y, &t0, A);
    fp2_51_add(y, y, x);
    fp2_51_mul(&t0, &t0, x);
    fp2_51_add(y, y, &t0);
    fp2_51_sqrt(y);
}

void
bench_rhs51(fp2_51t *rhs, const fp2_51t *x, const fp2_51t *A)
{
    fp2_51t t0;

    fp2_51_sqr(&t0, x);
    fp2_51_mul(rhs, &t0, A);
    fp2_51_add(rhs, rhs, x);
    fp2_51_mul(&t0, &t0, x);
    fp2_51_add(rhs, rhs, &t0);
}

void
bench_fp2_51_square(fp2_51t *out, const fp2_51t *in)
{
    fp2_51_sqr(out, in);
}
