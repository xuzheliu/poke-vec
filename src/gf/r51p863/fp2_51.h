#ifndef FP2_51_H
#define FP2_51_H

#include "fp2.h"
#include "fp863_r51_vec_params.h"

#include <stdint.h>

void mp_51to64(fp_t *dst, const fp51_t *src);
void mp_64to51(fp51_t *dst, const fp_t *src);
void fp2_51to64(fp2_t *dst, const fp2_51t *src);
void fp2_64to51(fp2_51t *dst, const fp2_t *src);

void fp2_51_copy(fp2_51t *x, const fp2_51t *y);
void fp2_51_set_zero(fp2_51t *x);
void fp2_51_set_one(fp2_51t *x);
uint32_t fp2_51_is_zero(const fp2_51t *x);
uint32_t fp2_51_is_equal(const fp2_51t *x, const fp2_51t *y);
void fp2_51_select(fp2_51t *x, const fp2_51t *a, const fp2_51t *b, uint32_t ctl);
void fp2_51_normalize(fp2_51t *x);
void fp2_51_add(fp2_51t *x, const fp2_51t *y, const fp2_51t *z);
void fp2_51_sub(fp2_51t *x, const fp2_51t *y, const fp2_51t *z);
void fp2_51_neg(fp2_51t *x, const fp2_51t *y);
void fp2_51_sqr(fp2_51t *x, const fp2_51t *y);
void fp2_51_mul(fp2_51t *x, const fp2_51t *y, const fp2_51t *z);
void fp2_51_inv(fp2_51t *x);
void fp2_51_sqrt(fp2_51t *x);
void fp2_51_batched_inv(fp2_51t *x, int len);

#endif
