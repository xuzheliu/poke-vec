#ifndef POKE_HD_FP2_VEC_TEST_H
#define POKE_HD_FP2_VEC_TEST_H

#include "fpx.h"

/* Compare field values after converting potentially lazy vector limbs. */
static uint32_t
test_fp2_vec_is_equal(const fp2_vec_t *x, const fp2_vec_t *y)
{
    fp2_t a, b;
    fp2_51to64(&a, x);
    fp2_51to64(&b, y);
    return fp2_is_equal(&a, &b);
}

#endif /* POKE_HD_FP2_VEC_TEST_H */
