#ifndef FP2_51_H
#define FP2_51_H

#include "fp2.h"
#include "fp431_r51_vec_params.h"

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

#ifndef POKE_R51_NO_LEGACY_FP2_52_ALIASES
#define fp2_52_copy fp2_51_copy
#define fp2_52_set_zero fp2_51_set_zero
#define fp2_52_set_one fp2_51_set_one
#define fp2_52_is_zero fp2_51_is_zero
#define fp2_52_is_equal fp2_51_is_equal
#define fp2_52_select fp2_51_select
#define fp2_52_normalize fp2_51_normalize
#define fp2_52_add fp2_51_add
#define fp2_52_sub fp2_51_sub
#define fp2_52_neg fp2_51_neg
#define fp2_52_sqr fp2_51_sqr
#define fp2_52_mul fp2_51_mul
#define fp2_52_inv fp2_51_inv
#define fp2_52_sqrt fp2_51_sqrt
#define fp2_52_batched_inv fp2_51_batched_inv
#endif

#endif
