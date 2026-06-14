#ifndef FP2_52_H
#define FP2_52_H

#include "fp.h"
#include "../poke_lvl1/fp431_vec_params.h"

#include <stdint.h>

void fp2_52_copy(fp2_52t *x, const fp2_52t *y);
void fp2_52_set_zero(fp2_52t *x);
void fp2_52_set_one(fp2_52t *x);
uint32_t fp2_52_is_zero(const fp2_52t *x);
uint32_t fp2_52_is_equal(const fp2_52t *x, const fp2_52t *y);
void fp2_52_select(fp2_52t *x, const fp2_52t *a, const fp2_52t *b, uint32_t ctl);
void fp2_52_normalize(fp2_52t *x);
void fp2_52_add(fp2_52t *x, const fp2_52t *y, const fp2_52t *z);
void fp2_52_sub(fp2_52t *x, const fp2_52t *y, const fp2_52t *z);
void fp2_52_neg(fp2_52t *x, const fp2_52t *y);
void fp2_52_sqr(fp2_52t *x, const fp2_52t *y);
void fp2_52_mul(fp2_52t *x, const fp2_52t *y, const fp2_52t *z);
void fp2_52_inv(fp2_52t *x);
void fp2_52_sqrt(fp2_52t *x);
void fp2_52_batched_inv(fp2_52t *x, int len);

#endif
