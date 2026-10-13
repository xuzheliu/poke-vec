#ifndef POKE_TEST_FP8_LAYOUT_H
#define POKE_TEST_FP8_LAYOUT_H

#include "fpx.h"

static void
test_fp8_pack_8elements(fp8_t *r, const fp_vec_t arr[8])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = VSET(
            (long long)(arr[7][i] & FP51_MASK),
            (long long)(arr[6][i] & FP51_MASK),
            (long long)(arr[5][i] & FP51_MASK),
            (long long)(arr[4][i] & FP51_MASK),
            (long long)(arr[3][i] & FP51_MASK),
            (long long)(arr[2][i] & FP51_MASK),
            (long long)(arr[1][i] & FP51_MASK),
            (long long)(arr[0][i] & FP51_MASK));
    }
}

/* Preserve lvl1 raw extraction and lvl3/lvl5 masked extraction. */
static void
test_fp8_unpack_8elements(fp_vec_t arr[8], const fp8_t *a)
{
    uint64_t temp[8];

    for (int i = 0; i < FP51_LIMBS; i++) {
        _mm512_storeu_si512((__m512i *)temp, a->limb[i]);
        for (int j = 0; j < 8; j++) {
#if FP51_LIMBS == 9
            arr[j][i] = temp[j];
#else
            arr[j][i] = temp[j] & FP51_MASK;
#endif
        }
    }
}

#endif /* POKE_TEST_FP8_LAYOUT_H */
