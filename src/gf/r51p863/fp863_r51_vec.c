#include "fp863_r51_vec.h"

#include <string.h>

/* Generated from the P431 RADIX-51 schedule shape for this modulus. */

static void
fp51_copy(fp51_t dst, const fp51_t src)
{
    memcpy(dst, src, sizeof(fp51_t));
}

static uint64_t
fp51_sub_limbs(fp51_t r, const fp51_t a, const uint64_t b[FP51_LIMBS])
{
    uint64_t borrow = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        const uint64_t bi = b[i] + borrow;
        const uint64_t next_borrow = (a[i] < bi) | ((bi == 0) & borrow);

        r[i] = (a[i] - bi) & FP51_MASK;
        borrow = next_borrow;
    }
    return borrow;
}

static void
fp51_add_const(fp51_t r, const fp51_t a, const uint64_t cst[FP51_LIMBS])
{
    __uint128_t carry = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        carry += (__uint128_t)a[i] + cst[i];
        r[i] = (uint64_t)carry & FP51_MASK;
        carry >>= FP51_RADIX;
    }
}

static void
fp51_cond_sub_p(fp51_t a)
{
    fp51_t t;
    const uint64_t borrow = fp51_sub_limbs(t, a, P51);
    const uint64_t use_t = (uint64_t)0 - (borrow ^ 1u);

    for (int i = 0; i < FP51_LIMBS; i++) {
        a[i] = (t[i] & use_t) | (a[i] & ~use_t);
    }
}

void
fp8_51_load(fp8_51 *r, const uint64_t a[FP51_LIMBS])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = VSET1((long long)(a[i] & FP51_MASK));
    }
}

void
fp8_51_pack(fp8_51 *r, const fp51_t arr[8])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = VSET((long long)(arr[7][i] & FP51_MASK),
                          (long long)(arr[6][i] & FP51_MASK),
                          (long long)(arr[5][i] & FP51_MASK),
                          (long long)(arr[4][i] & FP51_MASK),
                          (long long)(arr[3][i] & FP51_MASK),
                          (long long)(arr[2][i] & FP51_MASK),
                          (long long)(arr[1][i] & FP51_MASK),
                          (long long)(arr[0][i] & FP51_MASK));
    }
}

void
fp8_51_unpack(fp51_t arr[8], const fp8_51 *a)
{
    uint64_t lane[8];

    for (int i = 0; i < FP51_LIMBS; i++) {
        _mm512_storeu_si512((void *)lane, a->limb[i]);
        for (int j = 0; j < 8; j++) {
            arr[j][i] = lane[j] & FP51_MASK;
        }
    }
}

void
fp8_51_product(__m512i z[FP51_PRODUCT_LIMBS], const fp8_51 *a, const fp8_51 *b)
{
    z[0] = VZERO; z[1] = VZERO; z[2] = VZERO;
    z[3] = VZERO; z[4] = VZERO; z[5] = VZERO;
    z[6] = VZERO; z[7] = VZERO; z[8] = VZERO;
    z[9] = VZERO; z[10] = VZERO; z[11] = VZERO;
    z[12] = VZERO; z[13] = VZERO; z[14] = VZERO;
    z[15] = VZERO; z[16] = VZERO; z[17] = VZERO;
    z[18] = VZERO; z[19] = VZERO; z[20] = VZERO;
    z[21] = VZERO; z[22] = VZERO; z[23] = VZERO;
    z[24] = VZERO; z[25] = VZERO; z[26] = VZERO;
    z[27] = VZERO; z[28] = VZERO; z[29] = VZERO;
    z[30] = VZERO; z[31] = VZERO; z[32] = VZERO;
    z[33] = VZERO; z[34] = VZERO;

    z[0] = VMACLO(z[0], a->limb[0], b->limb[0]);  z[1] = VMACHI51(z[1], a->limb[0], b->limb[0]);

    z[1] = VMACLO(z[1], a->limb[0], b->limb[1]);  z[2] = VMACHI51(z[2], a->limb[0], b->limb[1]);
    z[1] = VMACLO(z[1], a->limb[1], b->limb[0]);  z[2] = VMACHI51(z[2], a->limb[1], b->limb[0]);

    z[2] = VMACLO(z[2], a->limb[0], b->limb[2]);  z[3] = VMACHI51(z[3], a->limb[0], b->limb[2]);
    z[2] = VMACLO(z[2], a->limb[1], b->limb[1]);  z[3] = VMACHI51(z[3], a->limb[1], b->limb[1]);
    z[2] = VMACLO(z[2], a->limb[2], b->limb[0]);  z[3] = VMACHI51(z[3], a->limb[2], b->limb[0]);

    z[3] = VMACLO(z[3], a->limb[0], b->limb[3]);  z[4] = VMACHI51(z[4], a->limb[0], b->limb[3]);
    z[3] = VMACLO(z[3], a->limb[1], b->limb[2]);  z[4] = VMACHI51(z[4], a->limb[1], b->limb[2]);
    z[3] = VMACLO(z[3], a->limb[2], b->limb[1]);  z[4] = VMACHI51(z[4], a->limb[2], b->limb[1]);
    z[3] = VMACLO(z[3], a->limb[3], b->limb[0]);  z[4] = VMACHI51(z[4], a->limb[3], b->limb[0]);

    z[4] = VMACLO(z[4], a->limb[0], b->limb[4]);  z[5] = VMACHI51(z[5], a->limb[0], b->limb[4]);
    z[4] = VMACLO(z[4], a->limb[1], b->limb[3]);  z[5] = VMACHI51(z[5], a->limb[1], b->limb[3]);
    z[4] = VMACLO(z[4], a->limb[2], b->limb[2]);  z[5] = VMACHI51(z[5], a->limb[2], b->limb[2]);
    z[4] = VMACLO(z[4], a->limb[3], b->limb[1]);  z[5] = VMACHI51(z[5], a->limb[3], b->limb[1]);
    z[4] = VMACLO(z[4], a->limb[4], b->limb[0]);  z[5] = VMACHI51(z[5], a->limb[4], b->limb[0]);

    z[5] = VMACLO(z[5], a->limb[0], b->limb[5]);  z[6] = VMACHI51(z[6], a->limb[0], b->limb[5]);
    z[5] = VMACLO(z[5], a->limb[1], b->limb[4]);  z[6] = VMACHI51(z[6], a->limb[1], b->limb[4]);
    z[5] = VMACLO(z[5], a->limb[2], b->limb[3]);  z[6] = VMACHI51(z[6], a->limb[2], b->limb[3]);
    z[5] = VMACLO(z[5], a->limb[3], b->limb[2]);  z[6] = VMACHI51(z[6], a->limb[3], b->limb[2]);
    z[5] = VMACLO(z[5], a->limb[4], b->limb[1]);  z[6] = VMACHI51(z[6], a->limb[4], b->limb[1]);
    z[5] = VMACLO(z[5], a->limb[5], b->limb[0]);  z[6] = VMACHI51(z[6], a->limb[5], b->limb[0]);

    z[6] = VMACLO(z[6], a->limb[0], b->limb[6]);  z[7] = VMACHI51(z[7], a->limb[0], b->limb[6]);
    z[6] = VMACLO(z[6], a->limb[1], b->limb[5]);  z[7] = VMACHI51(z[7], a->limb[1], b->limb[5]);
    z[6] = VMACLO(z[6], a->limb[2], b->limb[4]);  z[7] = VMACHI51(z[7], a->limb[2], b->limb[4]);
    z[6] = VMACLO(z[6], a->limb[3], b->limb[3]);  z[7] = VMACHI51(z[7], a->limb[3], b->limb[3]);
    z[6] = VMACLO(z[6], a->limb[4], b->limb[2]);  z[7] = VMACHI51(z[7], a->limb[4], b->limb[2]);
    z[6] = VMACLO(z[6], a->limb[5], b->limb[1]);  z[7] = VMACHI51(z[7], a->limb[5], b->limb[1]);
    z[6] = VMACLO(z[6], a->limb[6], b->limb[0]);  z[7] = VMACHI51(z[7], a->limb[6], b->limb[0]);

    z[7] = VMACLO(z[7], a->limb[0], b->limb[7]);  z[8] = VMACHI51(z[8], a->limb[0], b->limb[7]);
    z[7] = VMACLO(z[7], a->limb[1], b->limb[6]);  z[8] = VMACHI51(z[8], a->limb[1], b->limb[6]);
    z[7] = VMACLO(z[7], a->limb[2], b->limb[5]);  z[8] = VMACHI51(z[8], a->limb[2], b->limb[5]);
    z[7] = VMACLO(z[7], a->limb[3], b->limb[4]);  z[8] = VMACHI51(z[8], a->limb[3], b->limb[4]);
    z[7] = VMACLO(z[7], a->limb[4], b->limb[3]);  z[8] = VMACHI51(z[8], a->limb[4], b->limb[3]);
    z[7] = VMACLO(z[7], a->limb[5], b->limb[2]);  z[8] = VMACHI51(z[8], a->limb[5], b->limb[2]);
    z[7] = VMACLO(z[7], a->limb[6], b->limb[1]);  z[8] = VMACHI51(z[8], a->limb[6], b->limb[1]);
    z[7] = VMACLO(z[7], a->limb[7], b->limb[0]);  z[8] = VMACHI51(z[8], a->limb[7], b->limb[0]);

    z[8] = VMACLO(z[8], a->limb[0], b->limb[8]);  z[9] = VMACHI51(z[9], a->limb[0], b->limb[8]);
    z[8] = VMACLO(z[8], a->limb[1], b->limb[7]);  z[9] = VMACHI51(z[9], a->limb[1], b->limb[7]);
    z[8] = VMACLO(z[8], a->limb[2], b->limb[6]);  z[9] = VMACHI51(z[9], a->limb[2], b->limb[6]);
    z[8] = VMACLO(z[8], a->limb[3], b->limb[5]);  z[9] = VMACHI51(z[9], a->limb[3], b->limb[5]);
    z[8] = VMACLO(z[8], a->limb[4], b->limb[4]);  z[9] = VMACHI51(z[9], a->limb[4], b->limb[4]);
    z[8] = VMACLO(z[8], a->limb[5], b->limb[3]);  z[9] = VMACHI51(z[9], a->limb[5], b->limb[3]);
    z[8] = VMACLO(z[8], a->limb[6], b->limb[2]);  z[9] = VMACHI51(z[9], a->limb[6], b->limb[2]);
    z[8] = VMACLO(z[8], a->limb[7], b->limb[1]);  z[9] = VMACHI51(z[9], a->limb[7], b->limb[1]);
    z[8] = VMACLO(z[8], a->limb[8], b->limb[0]);  z[9] = VMACHI51(z[9], a->limb[8], b->limb[0]);

    z[9] = VMACLO(z[9], a->limb[0], b->limb[9]);  z[10] = VMACHI51(z[10], a->limb[0], b->limb[9]);
    z[9] = VMACLO(z[9], a->limb[1], b->limb[8]);  z[10] = VMACHI51(z[10], a->limb[1], b->limb[8]);
    z[9] = VMACLO(z[9], a->limb[2], b->limb[7]);  z[10] = VMACHI51(z[10], a->limb[2], b->limb[7]);
    z[9] = VMACLO(z[9], a->limb[3], b->limb[6]);  z[10] = VMACHI51(z[10], a->limb[3], b->limb[6]);
    z[9] = VMACLO(z[9], a->limb[4], b->limb[5]);  z[10] = VMACHI51(z[10], a->limb[4], b->limb[5]);
    z[9] = VMACLO(z[9], a->limb[5], b->limb[4]);  z[10] = VMACHI51(z[10], a->limb[5], b->limb[4]);
    z[9] = VMACLO(z[9], a->limb[6], b->limb[3]);  z[10] = VMACHI51(z[10], a->limb[6], b->limb[3]);
    z[9] = VMACLO(z[9], a->limb[7], b->limb[2]);  z[10] = VMACHI51(z[10], a->limb[7], b->limb[2]);
    z[9] = VMACLO(z[9], a->limb[8], b->limb[1]);  z[10] = VMACHI51(z[10], a->limb[8], b->limb[1]);
    z[9] = VMACLO(z[9], a->limb[9], b->limb[0]);  z[10] = VMACHI51(z[10], a->limb[9], b->limb[0]);

    z[10] = VMACLO(z[10], a->limb[0], b->limb[10]);  z[11] = VMACHI51(z[11], a->limb[0], b->limb[10]);
    z[10] = VMACLO(z[10], a->limb[1], b->limb[9]);  z[11] = VMACHI51(z[11], a->limb[1], b->limb[9]);
    z[10] = VMACLO(z[10], a->limb[2], b->limb[8]);  z[11] = VMACHI51(z[11], a->limb[2], b->limb[8]);
    z[10] = VMACLO(z[10], a->limb[3], b->limb[7]);  z[11] = VMACHI51(z[11], a->limb[3], b->limb[7]);
    z[10] = VMACLO(z[10], a->limb[4], b->limb[6]);  z[11] = VMACHI51(z[11], a->limb[4], b->limb[6]);
    z[10] = VMACLO(z[10], a->limb[5], b->limb[5]);  z[11] = VMACHI51(z[11], a->limb[5], b->limb[5]);
    z[10] = VMACLO(z[10], a->limb[6], b->limb[4]);  z[11] = VMACHI51(z[11], a->limb[6], b->limb[4]);
    z[10] = VMACLO(z[10], a->limb[7], b->limb[3]);  z[11] = VMACHI51(z[11], a->limb[7], b->limb[3]);
    z[10] = VMACLO(z[10], a->limb[8], b->limb[2]);  z[11] = VMACHI51(z[11], a->limb[8], b->limb[2]);
    z[10] = VMACLO(z[10], a->limb[9], b->limb[1]);  z[11] = VMACHI51(z[11], a->limb[9], b->limb[1]);
    z[10] = VMACLO(z[10], a->limb[10], b->limb[0]);  z[11] = VMACHI51(z[11], a->limb[10], b->limb[0]);

    z[11] = VMACLO(z[11], a->limb[0], b->limb[11]);  z[12] = VMACHI51(z[12], a->limb[0], b->limb[11]);
    z[11] = VMACLO(z[11], a->limb[1], b->limb[10]);  z[12] = VMACHI51(z[12], a->limb[1], b->limb[10]);
    z[11] = VMACLO(z[11], a->limb[2], b->limb[9]);  z[12] = VMACHI51(z[12], a->limb[2], b->limb[9]);
    z[11] = VMACLO(z[11], a->limb[3], b->limb[8]);  z[12] = VMACHI51(z[12], a->limb[3], b->limb[8]);
    z[11] = VMACLO(z[11], a->limb[4], b->limb[7]);  z[12] = VMACHI51(z[12], a->limb[4], b->limb[7]);
    z[11] = VMACLO(z[11], a->limb[5], b->limb[6]);  z[12] = VMACHI51(z[12], a->limb[5], b->limb[6]);
    z[11] = VMACLO(z[11], a->limb[6], b->limb[5]);  z[12] = VMACHI51(z[12], a->limb[6], b->limb[5]);
    z[11] = VMACLO(z[11], a->limb[7], b->limb[4]);  z[12] = VMACHI51(z[12], a->limb[7], b->limb[4]);
    z[11] = VMACLO(z[11], a->limb[8], b->limb[3]);  z[12] = VMACHI51(z[12], a->limb[8], b->limb[3]);
    z[11] = VMACLO(z[11], a->limb[9], b->limb[2]);  z[12] = VMACHI51(z[12], a->limb[9], b->limb[2]);
    z[11] = VMACLO(z[11], a->limb[10], b->limb[1]);  z[12] = VMACHI51(z[12], a->limb[10], b->limb[1]);
    z[11] = VMACLO(z[11], a->limb[11], b->limb[0]);  z[12] = VMACHI51(z[12], a->limb[11], b->limb[0]);

    z[12] = VMACLO(z[12], a->limb[0], b->limb[12]);  z[13] = VMACHI51(z[13], a->limb[0], b->limb[12]);
    z[12] = VMACLO(z[12], a->limb[1], b->limb[11]);  z[13] = VMACHI51(z[13], a->limb[1], b->limb[11]);
    z[12] = VMACLO(z[12], a->limb[2], b->limb[10]);  z[13] = VMACHI51(z[13], a->limb[2], b->limb[10]);
    z[12] = VMACLO(z[12], a->limb[3], b->limb[9]);  z[13] = VMACHI51(z[13], a->limb[3], b->limb[9]);
    z[12] = VMACLO(z[12], a->limb[4], b->limb[8]);  z[13] = VMACHI51(z[13], a->limb[4], b->limb[8]);
    z[12] = VMACLO(z[12], a->limb[5], b->limb[7]);  z[13] = VMACHI51(z[13], a->limb[5], b->limb[7]);
    z[12] = VMACLO(z[12], a->limb[6], b->limb[6]);  z[13] = VMACHI51(z[13], a->limb[6], b->limb[6]);
    z[12] = VMACLO(z[12], a->limb[7], b->limb[5]);  z[13] = VMACHI51(z[13], a->limb[7], b->limb[5]);
    z[12] = VMACLO(z[12], a->limb[8], b->limb[4]);  z[13] = VMACHI51(z[13], a->limb[8], b->limb[4]);
    z[12] = VMACLO(z[12], a->limb[9], b->limb[3]);  z[13] = VMACHI51(z[13], a->limb[9], b->limb[3]);
    z[12] = VMACLO(z[12], a->limb[10], b->limb[2]);  z[13] = VMACHI51(z[13], a->limb[10], b->limb[2]);
    z[12] = VMACLO(z[12], a->limb[11], b->limb[1]);  z[13] = VMACHI51(z[13], a->limb[11], b->limb[1]);
    z[12] = VMACLO(z[12], a->limb[12], b->limb[0]);  z[13] = VMACHI51(z[13], a->limb[12], b->limb[0]);

    z[13] = VMACLO(z[13], a->limb[0], b->limb[13]);  z[14] = VMACHI51(z[14], a->limb[0], b->limb[13]);
    z[13] = VMACLO(z[13], a->limb[1], b->limb[12]);  z[14] = VMACHI51(z[14], a->limb[1], b->limb[12]);
    z[13] = VMACLO(z[13], a->limb[2], b->limb[11]);  z[14] = VMACHI51(z[14], a->limb[2], b->limb[11]);
    z[13] = VMACLO(z[13], a->limb[3], b->limb[10]);  z[14] = VMACHI51(z[14], a->limb[3], b->limb[10]);
    z[13] = VMACLO(z[13], a->limb[4], b->limb[9]);  z[14] = VMACHI51(z[14], a->limb[4], b->limb[9]);
    z[13] = VMACLO(z[13], a->limb[5], b->limb[8]);  z[14] = VMACHI51(z[14], a->limb[5], b->limb[8]);
    z[13] = VMACLO(z[13], a->limb[6], b->limb[7]);  z[14] = VMACHI51(z[14], a->limb[6], b->limb[7]);
    z[13] = VMACLO(z[13], a->limb[7], b->limb[6]);  z[14] = VMACHI51(z[14], a->limb[7], b->limb[6]);
    z[13] = VMACLO(z[13], a->limb[8], b->limb[5]);  z[14] = VMACHI51(z[14], a->limb[8], b->limb[5]);
    z[13] = VMACLO(z[13], a->limb[9], b->limb[4]);  z[14] = VMACHI51(z[14], a->limb[9], b->limb[4]);
    z[13] = VMACLO(z[13], a->limb[10], b->limb[3]);  z[14] = VMACHI51(z[14], a->limb[10], b->limb[3]);
    z[13] = VMACLO(z[13], a->limb[11], b->limb[2]);  z[14] = VMACHI51(z[14], a->limb[11], b->limb[2]);
    z[13] = VMACLO(z[13], a->limb[12], b->limb[1]);  z[14] = VMACHI51(z[14], a->limb[12], b->limb[1]);
    z[13] = VMACLO(z[13], a->limb[13], b->limb[0]);  z[14] = VMACHI51(z[14], a->limb[13], b->limb[0]);

    z[14] = VMACLO(z[14], a->limb[0], b->limb[14]);  z[15] = VMACHI51(z[15], a->limb[0], b->limb[14]);
    z[14] = VMACLO(z[14], a->limb[1], b->limb[13]);  z[15] = VMACHI51(z[15], a->limb[1], b->limb[13]);
    z[14] = VMACLO(z[14], a->limb[2], b->limb[12]);  z[15] = VMACHI51(z[15], a->limb[2], b->limb[12]);
    z[14] = VMACLO(z[14], a->limb[3], b->limb[11]);  z[15] = VMACHI51(z[15], a->limb[3], b->limb[11]);
    z[14] = VMACLO(z[14], a->limb[4], b->limb[10]);  z[15] = VMACHI51(z[15], a->limb[4], b->limb[10]);
    z[14] = VMACLO(z[14], a->limb[5], b->limb[9]);  z[15] = VMACHI51(z[15], a->limb[5], b->limb[9]);
    z[14] = VMACLO(z[14], a->limb[6], b->limb[8]);  z[15] = VMACHI51(z[15], a->limb[6], b->limb[8]);
    z[14] = VMACLO(z[14], a->limb[7], b->limb[7]);  z[15] = VMACHI51(z[15], a->limb[7], b->limb[7]);
    z[14] = VMACLO(z[14], a->limb[8], b->limb[6]);  z[15] = VMACHI51(z[15], a->limb[8], b->limb[6]);
    z[14] = VMACLO(z[14], a->limb[9], b->limb[5]);  z[15] = VMACHI51(z[15], a->limb[9], b->limb[5]);
    z[14] = VMACLO(z[14], a->limb[10], b->limb[4]);  z[15] = VMACHI51(z[15], a->limb[10], b->limb[4]);
    z[14] = VMACLO(z[14], a->limb[11], b->limb[3]);  z[15] = VMACHI51(z[15], a->limb[11], b->limb[3]);
    z[14] = VMACLO(z[14], a->limb[12], b->limb[2]);  z[15] = VMACHI51(z[15], a->limb[12], b->limb[2]);
    z[14] = VMACLO(z[14], a->limb[13], b->limb[1]);  z[15] = VMACHI51(z[15], a->limb[13], b->limb[1]);
    z[14] = VMACLO(z[14], a->limb[14], b->limb[0]);  z[15] = VMACHI51(z[15], a->limb[14], b->limb[0]);

    z[15] = VMACLO(z[15], a->limb[0], b->limb[15]);  z[16] = VMACHI51(z[16], a->limb[0], b->limb[15]);
    z[15] = VMACLO(z[15], a->limb[1], b->limb[14]);  z[16] = VMACHI51(z[16], a->limb[1], b->limb[14]);
    z[15] = VMACLO(z[15], a->limb[2], b->limb[13]);  z[16] = VMACHI51(z[16], a->limb[2], b->limb[13]);
    z[15] = VMACLO(z[15], a->limb[3], b->limb[12]);  z[16] = VMACHI51(z[16], a->limb[3], b->limb[12]);
    z[15] = VMACLO(z[15], a->limb[4], b->limb[11]);  z[16] = VMACHI51(z[16], a->limb[4], b->limb[11]);
    z[15] = VMACLO(z[15], a->limb[5], b->limb[10]);  z[16] = VMACHI51(z[16], a->limb[5], b->limb[10]);
    z[15] = VMACLO(z[15], a->limb[6], b->limb[9]);  z[16] = VMACHI51(z[16], a->limb[6], b->limb[9]);
    z[15] = VMACLO(z[15], a->limb[7], b->limb[8]);  z[16] = VMACHI51(z[16], a->limb[7], b->limb[8]);
    z[15] = VMACLO(z[15], a->limb[8], b->limb[7]);  z[16] = VMACHI51(z[16], a->limb[8], b->limb[7]);
    z[15] = VMACLO(z[15], a->limb[9], b->limb[6]);  z[16] = VMACHI51(z[16], a->limb[9], b->limb[6]);
    z[15] = VMACLO(z[15], a->limb[10], b->limb[5]);  z[16] = VMACHI51(z[16], a->limb[10], b->limb[5]);
    z[15] = VMACLO(z[15], a->limb[11], b->limb[4]);  z[16] = VMACHI51(z[16], a->limb[11], b->limb[4]);
    z[15] = VMACLO(z[15], a->limb[12], b->limb[3]);  z[16] = VMACHI51(z[16], a->limb[12], b->limb[3]);
    z[15] = VMACLO(z[15], a->limb[13], b->limb[2]);  z[16] = VMACHI51(z[16], a->limb[13], b->limb[2]);
    z[15] = VMACLO(z[15], a->limb[14], b->limb[1]);  z[16] = VMACHI51(z[16], a->limb[14], b->limb[1]);
    z[15] = VMACLO(z[15], a->limb[15], b->limb[0]);  z[16] = VMACHI51(z[16], a->limb[15], b->limb[0]);

    z[16] = VMACLO(z[16], a->limb[0], b->limb[16]);  z[17] = VMACHI51(z[17], a->limb[0], b->limb[16]);
    z[16] = VMACLO(z[16], a->limb[1], b->limb[15]);  z[17] = VMACHI51(z[17], a->limb[1], b->limb[15]);
    z[16] = VMACLO(z[16], a->limb[2], b->limb[14]);  z[17] = VMACHI51(z[17], a->limb[2], b->limb[14]);
    z[16] = VMACLO(z[16], a->limb[3], b->limb[13]);  z[17] = VMACHI51(z[17], a->limb[3], b->limb[13]);
    z[16] = VMACLO(z[16], a->limb[4], b->limb[12]);  z[17] = VMACHI51(z[17], a->limb[4], b->limb[12]);
    z[16] = VMACLO(z[16], a->limb[5], b->limb[11]);  z[17] = VMACHI51(z[17], a->limb[5], b->limb[11]);
    z[16] = VMACLO(z[16], a->limb[6], b->limb[10]);  z[17] = VMACHI51(z[17], a->limb[6], b->limb[10]);
    z[16] = VMACLO(z[16], a->limb[7], b->limb[9]);  z[17] = VMACHI51(z[17], a->limb[7], b->limb[9]);
    z[16] = VMACLO(z[16], a->limb[8], b->limb[8]);  z[17] = VMACHI51(z[17], a->limb[8], b->limb[8]);
    z[16] = VMACLO(z[16], a->limb[9], b->limb[7]);  z[17] = VMACHI51(z[17], a->limb[9], b->limb[7]);
    z[16] = VMACLO(z[16], a->limb[10], b->limb[6]);  z[17] = VMACHI51(z[17], a->limb[10], b->limb[6]);
    z[16] = VMACLO(z[16], a->limb[11], b->limb[5]);  z[17] = VMACHI51(z[17], a->limb[11], b->limb[5]);
    z[16] = VMACLO(z[16], a->limb[12], b->limb[4]);  z[17] = VMACHI51(z[17], a->limb[12], b->limb[4]);
    z[16] = VMACLO(z[16], a->limb[13], b->limb[3]);  z[17] = VMACHI51(z[17], a->limb[13], b->limb[3]);
    z[16] = VMACLO(z[16], a->limb[14], b->limb[2]);  z[17] = VMACHI51(z[17], a->limb[14], b->limb[2]);
    z[16] = VMACLO(z[16], a->limb[15], b->limb[1]);  z[17] = VMACHI51(z[17], a->limb[15], b->limb[1]);
    z[16] = VMACLO(z[16], a->limb[16], b->limb[0]);  z[17] = VMACHI51(z[17], a->limb[16], b->limb[0]);

    z[17] = VMACLO(z[17], a->limb[1], b->limb[16]);  z[18] = VMACHI51(z[18], a->limb[1], b->limb[16]);
    z[17] = VMACLO(z[17], a->limb[2], b->limb[15]);  z[18] = VMACHI51(z[18], a->limb[2], b->limb[15]);
    z[17] = VMACLO(z[17], a->limb[3], b->limb[14]);  z[18] = VMACHI51(z[18], a->limb[3], b->limb[14]);
    z[17] = VMACLO(z[17], a->limb[4], b->limb[13]);  z[18] = VMACHI51(z[18], a->limb[4], b->limb[13]);
    z[17] = VMACLO(z[17], a->limb[5], b->limb[12]);  z[18] = VMACHI51(z[18], a->limb[5], b->limb[12]);
    z[17] = VMACLO(z[17], a->limb[6], b->limb[11]);  z[18] = VMACHI51(z[18], a->limb[6], b->limb[11]);
    z[17] = VMACLO(z[17], a->limb[7], b->limb[10]);  z[18] = VMACHI51(z[18], a->limb[7], b->limb[10]);
    z[17] = VMACLO(z[17], a->limb[8], b->limb[9]);  z[18] = VMACHI51(z[18], a->limb[8], b->limb[9]);
    z[17] = VMACLO(z[17], a->limb[9], b->limb[8]);  z[18] = VMACHI51(z[18], a->limb[9], b->limb[8]);
    z[17] = VMACLO(z[17], a->limb[10], b->limb[7]);  z[18] = VMACHI51(z[18], a->limb[10], b->limb[7]);
    z[17] = VMACLO(z[17], a->limb[11], b->limb[6]);  z[18] = VMACHI51(z[18], a->limb[11], b->limb[6]);
    z[17] = VMACLO(z[17], a->limb[12], b->limb[5]);  z[18] = VMACHI51(z[18], a->limb[12], b->limb[5]);
    z[17] = VMACLO(z[17], a->limb[13], b->limb[4]);  z[18] = VMACHI51(z[18], a->limb[13], b->limb[4]);
    z[17] = VMACLO(z[17], a->limb[14], b->limb[3]);  z[18] = VMACHI51(z[18], a->limb[14], b->limb[3]);
    z[17] = VMACLO(z[17], a->limb[15], b->limb[2]);  z[18] = VMACHI51(z[18], a->limb[15], b->limb[2]);
    z[17] = VMACLO(z[17], a->limb[16], b->limb[1]);  z[18] = VMACHI51(z[18], a->limb[16], b->limb[1]);

    z[18] = VMACLO(z[18], a->limb[2], b->limb[16]);  z[19] = VMACHI51(z[19], a->limb[2], b->limb[16]);
    z[18] = VMACLO(z[18], a->limb[3], b->limb[15]);  z[19] = VMACHI51(z[19], a->limb[3], b->limb[15]);
    z[18] = VMACLO(z[18], a->limb[4], b->limb[14]);  z[19] = VMACHI51(z[19], a->limb[4], b->limb[14]);
    z[18] = VMACLO(z[18], a->limb[5], b->limb[13]);  z[19] = VMACHI51(z[19], a->limb[5], b->limb[13]);
    z[18] = VMACLO(z[18], a->limb[6], b->limb[12]);  z[19] = VMACHI51(z[19], a->limb[6], b->limb[12]);
    z[18] = VMACLO(z[18], a->limb[7], b->limb[11]);  z[19] = VMACHI51(z[19], a->limb[7], b->limb[11]);
    z[18] = VMACLO(z[18], a->limb[8], b->limb[10]);  z[19] = VMACHI51(z[19], a->limb[8], b->limb[10]);
    z[18] = VMACLO(z[18], a->limb[9], b->limb[9]);  z[19] = VMACHI51(z[19], a->limb[9], b->limb[9]);
    z[18] = VMACLO(z[18], a->limb[10], b->limb[8]);  z[19] = VMACHI51(z[19], a->limb[10], b->limb[8]);
    z[18] = VMACLO(z[18], a->limb[11], b->limb[7]);  z[19] = VMACHI51(z[19], a->limb[11], b->limb[7]);
    z[18] = VMACLO(z[18], a->limb[12], b->limb[6]);  z[19] = VMACHI51(z[19], a->limb[12], b->limb[6]);
    z[18] = VMACLO(z[18], a->limb[13], b->limb[5]);  z[19] = VMACHI51(z[19], a->limb[13], b->limb[5]);
    z[18] = VMACLO(z[18], a->limb[14], b->limb[4]);  z[19] = VMACHI51(z[19], a->limb[14], b->limb[4]);
    z[18] = VMACLO(z[18], a->limb[15], b->limb[3]);  z[19] = VMACHI51(z[19], a->limb[15], b->limb[3]);
    z[18] = VMACLO(z[18], a->limb[16], b->limb[2]);  z[19] = VMACHI51(z[19], a->limb[16], b->limb[2]);

    z[19] = VMACLO(z[19], a->limb[3], b->limb[16]);  z[20] = VMACHI51(z[20], a->limb[3], b->limb[16]);
    z[19] = VMACLO(z[19], a->limb[4], b->limb[15]);  z[20] = VMACHI51(z[20], a->limb[4], b->limb[15]);
    z[19] = VMACLO(z[19], a->limb[5], b->limb[14]);  z[20] = VMACHI51(z[20], a->limb[5], b->limb[14]);
    z[19] = VMACLO(z[19], a->limb[6], b->limb[13]);  z[20] = VMACHI51(z[20], a->limb[6], b->limb[13]);
    z[19] = VMACLO(z[19], a->limb[7], b->limb[12]);  z[20] = VMACHI51(z[20], a->limb[7], b->limb[12]);
    z[19] = VMACLO(z[19], a->limb[8], b->limb[11]);  z[20] = VMACHI51(z[20], a->limb[8], b->limb[11]);
    z[19] = VMACLO(z[19], a->limb[9], b->limb[10]);  z[20] = VMACHI51(z[20], a->limb[9], b->limb[10]);
    z[19] = VMACLO(z[19], a->limb[10], b->limb[9]);  z[20] = VMACHI51(z[20], a->limb[10], b->limb[9]);
    z[19] = VMACLO(z[19], a->limb[11], b->limb[8]);  z[20] = VMACHI51(z[20], a->limb[11], b->limb[8]);
    z[19] = VMACLO(z[19], a->limb[12], b->limb[7]);  z[20] = VMACHI51(z[20], a->limb[12], b->limb[7]);
    z[19] = VMACLO(z[19], a->limb[13], b->limb[6]);  z[20] = VMACHI51(z[20], a->limb[13], b->limb[6]);
    z[19] = VMACLO(z[19], a->limb[14], b->limb[5]);  z[20] = VMACHI51(z[20], a->limb[14], b->limb[5]);
    z[19] = VMACLO(z[19], a->limb[15], b->limb[4]);  z[20] = VMACHI51(z[20], a->limb[15], b->limb[4]);
    z[19] = VMACLO(z[19], a->limb[16], b->limb[3]);  z[20] = VMACHI51(z[20], a->limb[16], b->limb[3]);

    z[20] = VMACLO(z[20], a->limb[4], b->limb[16]);  z[21] = VMACHI51(z[21], a->limb[4], b->limb[16]);
    z[20] = VMACLO(z[20], a->limb[5], b->limb[15]);  z[21] = VMACHI51(z[21], a->limb[5], b->limb[15]);
    z[20] = VMACLO(z[20], a->limb[6], b->limb[14]);  z[21] = VMACHI51(z[21], a->limb[6], b->limb[14]);
    z[20] = VMACLO(z[20], a->limb[7], b->limb[13]);  z[21] = VMACHI51(z[21], a->limb[7], b->limb[13]);
    z[20] = VMACLO(z[20], a->limb[8], b->limb[12]);  z[21] = VMACHI51(z[21], a->limb[8], b->limb[12]);
    z[20] = VMACLO(z[20], a->limb[9], b->limb[11]);  z[21] = VMACHI51(z[21], a->limb[9], b->limb[11]);
    z[20] = VMACLO(z[20], a->limb[10], b->limb[10]);  z[21] = VMACHI51(z[21], a->limb[10], b->limb[10]);
    z[20] = VMACLO(z[20], a->limb[11], b->limb[9]);  z[21] = VMACHI51(z[21], a->limb[11], b->limb[9]);
    z[20] = VMACLO(z[20], a->limb[12], b->limb[8]);  z[21] = VMACHI51(z[21], a->limb[12], b->limb[8]);
    z[20] = VMACLO(z[20], a->limb[13], b->limb[7]);  z[21] = VMACHI51(z[21], a->limb[13], b->limb[7]);
    z[20] = VMACLO(z[20], a->limb[14], b->limb[6]);  z[21] = VMACHI51(z[21], a->limb[14], b->limb[6]);
    z[20] = VMACLO(z[20], a->limb[15], b->limb[5]);  z[21] = VMACHI51(z[21], a->limb[15], b->limb[5]);
    z[20] = VMACLO(z[20], a->limb[16], b->limb[4]);  z[21] = VMACHI51(z[21], a->limb[16], b->limb[4]);

    z[21] = VMACLO(z[21], a->limb[5], b->limb[16]);  z[22] = VMACHI51(z[22], a->limb[5], b->limb[16]);
    z[21] = VMACLO(z[21], a->limb[6], b->limb[15]);  z[22] = VMACHI51(z[22], a->limb[6], b->limb[15]);
    z[21] = VMACLO(z[21], a->limb[7], b->limb[14]);  z[22] = VMACHI51(z[22], a->limb[7], b->limb[14]);
    z[21] = VMACLO(z[21], a->limb[8], b->limb[13]);  z[22] = VMACHI51(z[22], a->limb[8], b->limb[13]);
    z[21] = VMACLO(z[21], a->limb[9], b->limb[12]);  z[22] = VMACHI51(z[22], a->limb[9], b->limb[12]);
    z[21] = VMACLO(z[21], a->limb[10], b->limb[11]);  z[22] = VMACHI51(z[22], a->limb[10], b->limb[11]);
    z[21] = VMACLO(z[21], a->limb[11], b->limb[10]);  z[22] = VMACHI51(z[22], a->limb[11], b->limb[10]);
    z[21] = VMACLO(z[21], a->limb[12], b->limb[9]);  z[22] = VMACHI51(z[22], a->limb[12], b->limb[9]);
    z[21] = VMACLO(z[21], a->limb[13], b->limb[8]);  z[22] = VMACHI51(z[22], a->limb[13], b->limb[8]);
    z[21] = VMACLO(z[21], a->limb[14], b->limb[7]);  z[22] = VMACHI51(z[22], a->limb[14], b->limb[7]);
    z[21] = VMACLO(z[21], a->limb[15], b->limb[6]);  z[22] = VMACHI51(z[22], a->limb[15], b->limb[6]);
    z[21] = VMACLO(z[21], a->limb[16], b->limb[5]);  z[22] = VMACHI51(z[22], a->limb[16], b->limb[5]);

    z[22] = VMACLO(z[22], a->limb[6], b->limb[16]);  z[23] = VMACHI51(z[23], a->limb[6], b->limb[16]);
    z[22] = VMACLO(z[22], a->limb[7], b->limb[15]);  z[23] = VMACHI51(z[23], a->limb[7], b->limb[15]);
    z[22] = VMACLO(z[22], a->limb[8], b->limb[14]);  z[23] = VMACHI51(z[23], a->limb[8], b->limb[14]);
    z[22] = VMACLO(z[22], a->limb[9], b->limb[13]);  z[23] = VMACHI51(z[23], a->limb[9], b->limb[13]);
    z[22] = VMACLO(z[22], a->limb[10], b->limb[12]);  z[23] = VMACHI51(z[23], a->limb[10], b->limb[12]);
    z[22] = VMACLO(z[22], a->limb[11], b->limb[11]);  z[23] = VMACHI51(z[23], a->limb[11], b->limb[11]);
    z[22] = VMACLO(z[22], a->limb[12], b->limb[10]);  z[23] = VMACHI51(z[23], a->limb[12], b->limb[10]);
    z[22] = VMACLO(z[22], a->limb[13], b->limb[9]);  z[23] = VMACHI51(z[23], a->limb[13], b->limb[9]);
    z[22] = VMACLO(z[22], a->limb[14], b->limb[8]);  z[23] = VMACHI51(z[23], a->limb[14], b->limb[8]);
    z[22] = VMACLO(z[22], a->limb[15], b->limb[7]);  z[23] = VMACHI51(z[23], a->limb[15], b->limb[7]);
    z[22] = VMACLO(z[22], a->limb[16], b->limb[6]);  z[23] = VMACHI51(z[23], a->limb[16], b->limb[6]);

    z[23] = VMACLO(z[23], a->limb[7], b->limb[16]);  z[24] = VMACHI51(z[24], a->limb[7], b->limb[16]);
    z[23] = VMACLO(z[23], a->limb[8], b->limb[15]);  z[24] = VMACHI51(z[24], a->limb[8], b->limb[15]);
    z[23] = VMACLO(z[23], a->limb[9], b->limb[14]);  z[24] = VMACHI51(z[24], a->limb[9], b->limb[14]);
    z[23] = VMACLO(z[23], a->limb[10], b->limb[13]);  z[24] = VMACHI51(z[24], a->limb[10], b->limb[13]);
    z[23] = VMACLO(z[23], a->limb[11], b->limb[12]);  z[24] = VMACHI51(z[24], a->limb[11], b->limb[12]);
    z[23] = VMACLO(z[23], a->limb[12], b->limb[11]);  z[24] = VMACHI51(z[24], a->limb[12], b->limb[11]);
    z[23] = VMACLO(z[23], a->limb[13], b->limb[10]);  z[24] = VMACHI51(z[24], a->limb[13], b->limb[10]);
    z[23] = VMACLO(z[23], a->limb[14], b->limb[9]);  z[24] = VMACHI51(z[24], a->limb[14], b->limb[9]);
    z[23] = VMACLO(z[23], a->limb[15], b->limb[8]);  z[24] = VMACHI51(z[24], a->limb[15], b->limb[8]);
    z[23] = VMACLO(z[23], a->limb[16], b->limb[7]);  z[24] = VMACHI51(z[24], a->limb[16], b->limb[7]);

    z[24] = VMACLO(z[24], a->limb[8], b->limb[16]);  z[25] = VMACHI51(z[25], a->limb[8], b->limb[16]);
    z[24] = VMACLO(z[24], a->limb[9], b->limb[15]);  z[25] = VMACHI51(z[25], a->limb[9], b->limb[15]);
    z[24] = VMACLO(z[24], a->limb[10], b->limb[14]);  z[25] = VMACHI51(z[25], a->limb[10], b->limb[14]);
    z[24] = VMACLO(z[24], a->limb[11], b->limb[13]);  z[25] = VMACHI51(z[25], a->limb[11], b->limb[13]);
    z[24] = VMACLO(z[24], a->limb[12], b->limb[12]);  z[25] = VMACHI51(z[25], a->limb[12], b->limb[12]);
    z[24] = VMACLO(z[24], a->limb[13], b->limb[11]);  z[25] = VMACHI51(z[25], a->limb[13], b->limb[11]);
    z[24] = VMACLO(z[24], a->limb[14], b->limb[10]);  z[25] = VMACHI51(z[25], a->limb[14], b->limb[10]);
    z[24] = VMACLO(z[24], a->limb[15], b->limb[9]);  z[25] = VMACHI51(z[25], a->limb[15], b->limb[9]);
    z[24] = VMACLO(z[24], a->limb[16], b->limb[8]);  z[25] = VMACHI51(z[25], a->limb[16], b->limb[8]);

    z[25] = VMACLO(z[25], a->limb[9], b->limb[16]);  z[26] = VMACHI51(z[26], a->limb[9], b->limb[16]);
    z[25] = VMACLO(z[25], a->limb[10], b->limb[15]);  z[26] = VMACHI51(z[26], a->limb[10], b->limb[15]);
    z[25] = VMACLO(z[25], a->limb[11], b->limb[14]);  z[26] = VMACHI51(z[26], a->limb[11], b->limb[14]);
    z[25] = VMACLO(z[25], a->limb[12], b->limb[13]);  z[26] = VMACHI51(z[26], a->limb[12], b->limb[13]);
    z[25] = VMACLO(z[25], a->limb[13], b->limb[12]);  z[26] = VMACHI51(z[26], a->limb[13], b->limb[12]);
    z[25] = VMACLO(z[25], a->limb[14], b->limb[11]);  z[26] = VMACHI51(z[26], a->limb[14], b->limb[11]);
    z[25] = VMACLO(z[25], a->limb[15], b->limb[10]);  z[26] = VMACHI51(z[26], a->limb[15], b->limb[10]);
    z[25] = VMACLO(z[25], a->limb[16], b->limb[9]);  z[26] = VMACHI51(z[26], a->limb[16], b->limb[9]);

    z[26] = VMACLO(z[26], a->limb[10], b->limb[16]);  z[27] = VMACHI51(z[27], a->limb[10], b->limb[16]);
    z[26] = VMACLO(z[26], a->limb[11], b->limb[15]);  z[27] = VMACHI51(z[27], a->limb[11], b->limb[15]);
    z[26] = VMACLO(z[26], a->limb[12], b->limb[14]);  z[27] = VMACHI51(z[27], a->limb[12], b->limb[14]);
    z[26] = VMACLO(z[26], a->limb[13], b->limb[13]);  z[27] = VMACHI51(z[27], a->limb[13], b->limb[13]);
    z[26] = VMACLO(z[26], a->limb[14], b->limb[12]);  z[27] = VMACHI51(z[27], a->limb[14], b->limb[12]);
    z[26] = VMACLO(z[26], a->limb[15], b->limb[11]);  z[27] = VMACHI51(z[27], a->limb[15], b->limb[11]);
    z[26] = VMACLO(z[26], a->limb[16], b->limb[10]);  z[27] = VMACHI51(z[27], a->limb[16], b->limb[10]);

    z[27] = VMACLO(z[27], a->limb[11], b->limb[16]);  z[28] = VMACHI51(z[28], a->limb[11], b->limb[16]);
    z[27] = VMACLO(z[27], a->limb[12], b->limb[15]);  z[28] = VMACHI51(z[28], a->limb[12], b->limb[15]);
    z[27] = VMACLO(z[27], a->limb[13], b->limb[14]);  z[28] = VMACHI51(z[28], a->limb[13], b->limb[14]);
    z[27] = VMACLO(z[27], a->limb[14], b->limb[13]);  z[28] = VMACHI51(z[28], a->limb[14], b->limb[13]);
    z[27] = VMACLO(z[27], a->limb[15], b->limb[12]);  z[28] = VMACHI51(z[28], a->limb[15], b->limb[12]);
    z[27] = VMACLO(z[27], a->limb[16], b->limb[11]);  z[28] = VMACHI51(z[28], a->limb[16], b->limb[11]);

    z[28] = VMACLO(z[28], a->limb[12], b->limb[16]);  z[29] = VMACHI51(z[29], a->limb[12], b->limb[16]);
    z[28] = VMACLO(z[28], a->limb[13], b->limb[15]);  z[29] = VMACHI51(z[29], a->limb[13], b->limb[15]);
    z[28] = VMACLO(z[28], a->limb[14], b->limb[14]);  z[29] = VMACHI51(z[29], a->limb[14], b->limb[14]);
    z[28] = VMACLO(z[28], a->limb[15], b->limb[13]);  z[29] = VMACHI51(z[29], a->limb[15], b->limb[13]);
    z[28] = VMACLO(z[28], a->limb[16], b->limb[12]);  z[29] = VMACHI51(z[29], a->limb[16], b->limb[12]);

    z[29] = VMACLO(z[29], a->limb[13], b->limb[16]);  z[30] = VMACHI51(z[30], a->limb[13], b->limb[16]);
    z[29] = VMACLO(z[29], a->limb[14], b->limb[15]);  z[30] = VMACHI51(z[30], a->limb[14], b->limb[15]);
    z[29] = VMACLO(z[29], a->limb[15], b->limb[14]);  z[30] = VMACHI51(z[30], a->limb[15], b->limb[14]);
    z[29] = VMACLO(z[29], a->limb[16], b->limb[13]);  z[30] = VMACHI51(z[30], a->limb[16], b->limb[13]);

    z[30] = VMACLO(z[30], a->limb[14], b->limb[16]);  z[31] = VMACHI51(z[31], a->limb[14], b->limb[16]);
    z[30] = VMACLO(z[30], a->limb[15], b->limb[15]);  z[31] = VMACHI51(z[31], a->limb[15], b->limb[15]);
    z[30] = VMACLO(z[30], a->limb[16], b->limb[14]);  z[31] = VMACHI51(z[31], a->limb[16], b->limb[14]);

    z[31] = VMACLO(z[31], a->limb[15], b->limb[16]);  z[32] = VMACHI51(z[32], a->limb[15], b->limb[16]);
    z[31] = VMACLO(z[31], a->limb[16], b->limb[15]);  z[32] = VMACHI51(z[32], a->limb[16], b->limb[15]);

    z[32] = VMACLO(z[32], a->limb[16], b->limb[16]);  z[33] = VMACHI51(z[33], a->limb[16], b->limb[16]);
}

void
fp8_51_prod_norm(__m512i z[FP51_PRODUCT_LIMBS])
{
    z[1] = VADD(z[1], VSHR(z[0], FP51_RADIX));  z[0] = VAND(z[0], FP51_VEC_MASK);
    z[2] = VADD(z[2], VSHR(z[1], FP51_RADIX));  z[1] = VAND(z[1], FP51_VEC_MASK);
    z[3] = VADD(z[3], VSHR(z[2], FP51_RADIX));  z[2] = VAND(z[2], FP51_VEC_MASK);
    z[4] = VADD(z[4], VSHR(z[3], FP51_RADIX));  z[3] = VAND(z[3], FP51_VEC_MASK);
    z[5] = VADD(z[5], VSHR(z[4], FP51_RADIX));  z[4] = VAND(z[4], FP51_VEC_MASK);
    z[6] = VADD(z[6], VSHR(z[5], FP51_RADIX));  z[5] = VAND(z[5], FP51_VEC_MASK);
    z[7] = VADD(z[7], VSHR(z[6], FP51_RADIX));  z[6] = VAND(z[6], FP51_VEC_MASK);
    z[8] = VADD(z[8], VSHR(z[7], FP51_RADIX));  z[7] = VAND(z[7], FP51_VEC_MASK);
    z[9] = VADD(z[9], VSHR(z[8], FP51_RADIX));  z[8] = VAND(z[8], FP51_VEC_MASK);
    z[10] = VADD(z[10], VSHR(z[9], FP51_RADIX));  z[9] = VAND(z[9], FP51_VEC_MASK);
    z[11] = VADD(z[11], VSHR(z[10], FP51_RADIX));  z[10] = VAND(z[10], FP51_VEC_MASK);
    z[12] = VADD(z[12], VSHR(z[11], FP51_RADIX));  z[11] = VAND(z[11], FP51_VEC_MASK);
    z[13] = VADD(z[13], VSHR(z[12], FP51_RADIX));  z[12] = VAND(z[12], FP51_VEC_MASK);
    z[14] = VADD(z[14], VSHR(z[13], FP51_RADIX));  z[13] = VAND(z[13], FP51_VEC_MASK);
    z[15] = VADD(z[15], VSHR(z[14], FP51_RADIX));  z[14] = VAND(z[14], FP51_VEC_MASK);
    z[16] = VADD(z[16], VSHR(z[15], FP51_RADIX));  z[15] = VAND(z[15], FP51_VEC_MASK);
    z[17] = VADD(z[17], VSHR(z[16], FP51_RADIX));  z[16] = VAND(z[16], FP51_VEC_MASK);
    z[18] = VADD(z[18], VSHR(z[17], FP51_RADIX));  z[17] = VAND(z[17], FP51_VEC_MASK);
    z[19] = VADD(z[19], VSHR(z[18], FP51_RADIX));  z[18] = VAND(z[18], FP51_VEC_MASK);
    z[20] = VADD(z[20], VSHR(z[19], FP51_RADIX));  z[19] = VAND(z[19], FP51_VEC_MASK);
    z[21] = VADD(z[21], VSHR(z[20], FP51_RADIX));  z[20] = VAND(z[20], FP51_VEC_MASK);
    z[22] = VADD(z[22], VSHR(z[21], FP51_RADIX));  z[21] = VAND(z[21], FP51_VEC_MASK);
    z[23] = VADD(z[23], VSHR(z[22], FP51_RADIX));  z[22] = VAND(z[22], FP51_VEC_MASK);
    z[24] = VADD(z[24], VSHR(z[23], FP51_RADIX));  z[23] = VAND(z[23], FP51_VEC_MASK);
    z[25] = VADD(z[25], VSHR(z[24], FP51_RADIX));  z[24] = VAND(z[24], FP51_VEC_MASK);
    z[26] = VADD(z[26], VSHR(z[25], FP51_RADIX));  z[25] = VAND(z[25], FP51_VEC_MASK);
    z[27] = VADD(z[27], VSHR(z[26], FP51_RADIX));  z[26] = VAND(z[26], FP51_VEC_MASK);
    z[28] = VADD(z[28], VSHR(z[27], FP51_RADIX));  z[27] = VAND(z[27], FP51_VEC_MASK);
    z[29] = VADD(z[29], VSHR(z[28], FP51_RADIX));  z[28] = VAND(z[28], FP51_VEC_MASK);
    z[30] = VADD(z[30], VSHR(z[29], FP51_RADIX));  z[29] = VAND(z[29], FP51_VEC_MASK);
    z[31] = VADD(z[31], VSHR(z[30], FP51_RADIX));  z[30] = VAND(z[30], FP51_VEC_MASK);
    z[32] = VADD(z[32], VSHR(z[31], FP51_RADIX));  z[31] = VAND(z[31], FP51_VEC_MASK);
    z[33] = VADD(z[33], VSHR(z[32], FP51_RADIX));  z[32] = VAND(z[32], FP51_VEC_MASK);
    z[34] = VADD(z[34], VSHR(z[33], FP51_RADIX));  z[33] = VAND(z[33], FP51_VEC_MASK);
    z[34] = VAND(z[34], FP51_VEC_MASK);
}

void
fp8_51_mul(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    const __m512i a0 = a->limb[0], a1 = a->limb[1], a2 = a->limb[2];
    const __m512i a3 = a->limb[3], a4 = a->limb[4], a5 = a->limb[5];
    const __m512i a6 = a->limb[6], a7 = a->limb[7], a8 = a->limb[8];
    const __m512i a9 = a->limb[9], a10 = a->limb[10], a11 = a->limb[11];
    const __m512i a12 = a->limb[12], a13 = a->limb[13], a14 = a->limb[14];
    const __m512i a15 = a->limb[15], a16 = a->limb[16];
    const __m512i b0 = b->limb[0], b1 = b->limb[1], b2 = b->limb[2];
    const __m512i b3 = b->limb[3], b4 = b->limb[4], b5 = b->limb[5];
    const __m512i b6 = b->limb[6], b7 = b->limb[7], b8 = b->limb[8];
    const __m512i b9 = b->limb[9], b10 = b->limb[10], b11 = b->limb[11];
    const __m512i b12 = b->limb[12], b13 = b->limb[13], b14 = b->limb[14];
    const __m512i b15 = b->limb[15], b16 = b->limb[16];
    __m512i z0, z1, z2, z3, z4;
    __m512i z5, z6, z7, z8, z9;
    __m512i z10, z11, z12, z13, z14;
    __m512i z15, z16, z17, z18, z19;
    __m512i z20, z21, z22, z23, z24;
    __m512i z25, z26, z27, z28, z29;
    __m512i z30, z31, z32, z33, z34;
    __m512i u;
    __m512i h1, h2, h3, h4, h5;
    __m512i h6, h7, h8, h9, h10;
    __m512i h11, h12, h13, h14, h15;
    __m512i h16, h17, h18, h19, h20;
    __m512i h21, h22, h23, h24, h25;
    __m512i h26, h27, h28, h29, h30;
    __m512i h31, h32, h33;
    const __m512i pc0 = VSET1(P51[5] + 1), pc1 = VSET1(P51[6]), pc2 = VSET1(P51[7]);
    const __m512i pc3 = VSET1(P51[8]), pc4 = VSET1(P51[9]), pc5 = VSET1(P51[10]);
    const __m512i pc6 = VSET1(P51[11]), pc7 = VSET1(P51[12]), pc8 = VSET1(P51[13]);
    const __m512i pc9 = VSET1(P51[14]), pc10 = VSET1(P51[15]), pc11 = VSET1(P51[16]);

    z0 = VZERO; z1 = VZERO; z2 = VZERO; z3 = VZERO; z4 = VZERO;
    z5 = VZERO; z6 = VZERO; z7 = VZERO; z8 = VZERO; z9 = VZERO;
    z10 = VZERO; z11 = VZERO; z12 = VZERO; z13 = VZERO; z14 = VZERO;
    z15 = VZERO; z16 = VZERO; z17 = VZERO; z18 = VZERO; z19 = VZERO;
    z20 = VZERO; z21 = VZERO; z22 = VZERO; z23 = VZERO; z24 = VZERO;
    z25 = VZERO; z26 = VZERO; z27 = VZERO; z28 = VZERO; z29 = VZERO;
    z30 = VZERO; z31 = VZERO; z32 = VZERO; z33 = VZERO; z34 = VZERO;
    h1 = VZERO; h2 = VZERO; h3 = VZERO; h4 = VZERO; h5 = VZERO;
    h6 = VZERO; h7 = VZERO; h8 = VZERO; h9 = VZERO; h10 = VZERO;
    h11 = VZERO; h12 = VZERO; h13 = VZERO; h14 = VZERO; h15 = VZERO;
    h16 = VZERO; h17 = VZERO; h18 = VZERO; h19 = VZERO; h20 = VZERO;
    h21 = VZERO; h22 = VZERO; h23 = VZERO; h24 = VZERO; h25 = VZERO;
    h26 = VZERO; h27 = VZERO; h28 = VZERO; h29 = VZERO; h30 = VZERO;
    h31 = VZERO; h32 = VZERO; h33 = VZERO;

    /* Low product window first; high halves stay in h* until carried. */
    z0 = VMACLO(z0, a0, b0);  h1 = VMACHI(h1, a0, b0);

    z1 = VMACLO(z1, a0, b1);  h2 = VMACHI(h2, a0, b1);
    z1 = VMACLO(z1, a1, b0);  h2 = VMACHI(h2, a1, b0);

    z2 = VMACLO(z2, a0, b2);  h3 = VMACHI(h3, a0, b2);
    z2 = VMACLO(z2, a1, b1);  h3 = VMACHI(h3, a1, b1);
    z2 = VMACLO(z2, a2, b0);  h3 = VMACHI(h3, a2, b0);

    z3 = VMACLO(z3, a0, b3);  h4 = VMACHI(h4, a0, b3);
    z3 = VMACLO(z3, a1, b2);  h4 = VMACHI(h4, a1, b2);
    z3 = VMACLO(z3, a2, b1);  h4 = VMACHI(h4, a2, b1);
    z3 = VMACLO(z3, a3, b0);  h4 = VMACHI(h4, a3, b0);

    z4 = VMACLO(z4, a0, b4);  h5 = VMACHI(h5, a0, b4);
    z4 = VMACLO(z4, a1, b3);  h5 = VMACHI(h5, a1, b3);
    z4 = VMACLO(z4, a2, b2);  h5 = VMACHI(h5, a2, b2);
    z4 = VMACLO(z4, a3, b1);  h5 = VMACHI(h5, a3, b1);
    z4 = VMACLO(z4, a4, b0);  h5 = VMACHI(h5, a4, b0);

    z5 = VMACLO(z5, a0, b5);  h6 = VMACHI(h6, a0, b5);
    z5 = VMACLO(z5, a1, b4);  h6 = VMACHI(h6, a1, b4);
    z5 = VMACLO(z5, a2, b3);  h6 = VMACHI(h6, a2, b3);
    z5 = VMACLO(z5, a3, b2);  h6 = VMACHI(h6, a3, b2);
    z5 = VMACLO(z5, a4, b1);  h6 = VMACHI(h6, a4, b1);
    z5 = VMACLO(z5, a5, b0);  h6 = VMACHI(h6, a5, b0);

    z6 = VMACLO(z6, a0, b6);  h7 = VMACHI(h7, a0, b6);
    z6 = VMACLO(z6, a1, b5);  h7 = VMACHI(h7, a1, b5);
    z6 = VMACLO(z6, a2, b4);  h7 = VMACHI(h7, a2, b4);
    z6 = VMACLO(z6, a3, b3);  h7 = VMACHI(h7, a3, b3);
    z6 = VMACLO(z6, a4, b2);  h7 = VMACHI(h7, a4, b2);
    z6 = VMACLO(z6, a5, b1);  h7 = VMACHI(h7, a5, b1);
    z6 = VMACLO(z6, a6, b0);  h7 = VMACHI(h7, a6, b0);

    z7 = VMACLO(z7, a0, b7);  h8 = VMACHI(h8, a0, b7);
    z7 = VMACLO(z7, a1, b6);  h8 = VMACHI(h8, a1, b6);
    z7 = VMACLO(z7, a2, b5);  h8 = VMACHI(h8, a2, b5);
    z7 = VMACLO(z7, a3, b4);  h8 = VMACHI(h8, a3, b4);
    z7 = VMACLO(z7, a4, b3);  h8 = VMACHI(h8, a4, b3);
    z7 = VMACLO(z7, a5, b2);  h8 = VMACHI(h8, a5, b2);
    z7 = VMACLO(z7, a6, b1);  h8 = VMACHI(h8, a6, b1);
    z7 = VMACLO(z7, a7, b0);  h8 = VMACHI(h8, a7, b0);

    z8 = VMACLO(z8, a0, b8);  h9 = VMACHI(h9, a0, b8);
    z8 = VMACLO(z8, a1, b7);  h9 = VMACHI(h9, a1, b7);
    z8 = VMACLO(z8, a2, b6);  h9 = VMACHI(h9, a2, b6);
    z8 = VMACLO(z8, a3, b5);  h9 = VMACHI(h9, a3, b5);
    z8 = VMACLO(z8, a4, b4);  h9 = VMACHI(h9, a4, b4);
    z8 = VMACLO(z8, a5, b3);  h9 = VMACHI(h9, a5, b3);
    z8 = VMACLO(z8, a6, b2);  h9 = VMACHI(h9, a6, b2);
    z8 = VMACLO(z8, a7, b1);  h9 = VMACHI(h9, a7, b1);
    z8 = VMACLO(z8, a8, b0);  h9 = VMACHI(h9, a8, b0);

    z9 = VMACLO(z9, a0, b9);  h10 = VMACHI(h10, a0, b9);
    z9 = VMACLO(z9, a1, b8);  h10 = VMACHI(h10, a1, b8);
    z9 = VMACLO(z9, a2, b7);  h10 = VMACHI(h10, a2, b7);
    z9 = VMACLO(z9, a3, b6);  h10 = VMACHI(h10, a3, b6);
    z9 = VMACLO(z9, a4, b5);  h10 = VMACHI(h10, a4, b5);
    z9 = VMACLO(z9, a5, b4);  h10 = VMACHI(h10, a5, b4);
    z9 = VMACLO(z9, a6, b3);  h10 = VMACHI(h10, a6, b3);
    z9 = VMACLO(z9, a7, b2);  h10 = VMACHI(h10, a7, b2);
    z9 = VMACLO(z9, a8, b1);  h10 = VMACHI(h10, a8, b1);
    z9 = VMACLO(z9, a9, b0);  h10 = VMACHI(h10, a9, b0);

    z10 = VMACLO(z10, a0, b10);  h11 = VMACHI(h11, a0, b10);
    z10 = VMACLO(z10, a1, b9);  h11 = VMACHI(h11, a1, b9);
    z10 = VMACLO(z10, a2, b8);  h11 = VMACHI(h11, a2, b8);
    z10 = VMACLO(z10, a3, b7);  h11 = VMACHI(h11, a3, b7);
    z10 = VMACLO(z10, a4, b6);  h11 = VMACHI(h11, a4, b6);
    z10 = VMACLO(z10, a5, b5);  h11 = VMACHI(h11, a5, b5);
    z10 = VMACLO(z10, a6, b4);  h11 = VMACHI(h11, a6, b4);
    z10 = VMACLO(z10, a7, b3);  h11 = VMACHI(h11, a7, b3);
    z10 = VMACLO(z10, a8, b2);  h11 = VMACHI(h11, a8, b2);
    z10 = VMACLO(z10, a9, b1);  h11 = VMACHI(h11, a9, b1);
    z10 = VMACLO(z10, a10, b0);  h11 = VMACHI(h11, a10, b0);

    z11 = VMACLO(z11, a0, b11);  h12 = VMACHI(h12, a0, b11);
    z11 = VMACLO(z11, a1, b10);  h12 = VMACHI(h12, a1, b10);
    z11 = VMACLO(z11, a2, b9);  h12 = VMACHI(h12, a2, b9);
    z11 = VMACLO(z11, a3, b8);  h12 = VMACHI(h12, a3, b8);
    z11 = VMACLO(z11, a4, b7);  h12 = VMACHI(h12, a4, b7);
    z11 = VMACLO(z11, a5, b6);  h12 = VMACHI(h12, a5, b6);
    z11 = VMACLO(z11, a6, b5);  h12 = VMACHI(h12, a6, b5);
    z11 = VMACLO(z11, a7, b4);  h12 = VMACHI(h12, a7, b4);
    z11 = VMACLO(z11, a8, b3);  h12 = VMACHI(h12, a8, b3);
    z11 = VMACLO(z11, a9, b2);  h12 = VMACHI(h12, a9, b2);
    z11 = VMACLO(z11, a10, b1);  h12 = VMACHI(h12, a10, b1);
    z11 = VMACLO(z11, a11, b0);  h12 = VMACHI(h12, a11, b0);

    z12 = VMACLO(z12, a0, b12);  h13 = VMACHI(h13, a0, b12);
    z12 = VMACLO(z12, a1, b11);  h13 = VMACHI(h13, a1, b11);
    z12 = VMACLO(z12, a2, b10);  h13 = VMACHI(h13, a2, b10);
    z12 = VMACLO(z12, a3, b9);  h13 = VMACHI(h13, a3, b9);
    z12 = VMACLO(z12, a4, b8);  h13 = VMACHI(h13, a4, b8);
    z12 = VMACLO(z12, a5, b7);  h13 = VMACHI(h13, a5, b7);
    z12 = VMACLO(z12, a6, b6);  h13 = VMACHI(h13, a6, b6);
    z12 = VMACLO(z12, a7, b5);  h13 = VMACHI(h13, a7, b5);
    z12 = VMACLO(z12, a8, b4);  h13 = VMACHI(h13, a8, b4);
    z12 = VMACLO(z12, a9, b3);  h13 = VMACHI(h13, a9, b3);
    z12 = VMACLO(z12, a10, b2);  h13 = VMACHI(h13, a10, b2);
    z12 = VMACLO(z12, a11, b1);  h13 = VMACHI(h13, a11, b1);
    z12 = VMACLO(z12, a12, b0);  h13 = VMACHI(h13, a12, b0);

    z13 = VMACLO(z13, a0, b13);  h14 = VMACHI(h14, a0, b13);
    z13 = VMACLO(z13, a1, b12);  h14 = VMACHI(h14, a1, b12);
    z13 = VMACLO(z13, a2, b11);  h14 = VMACHI(h14, a2, b11);
    z13 = VMACLO(z13, a3, b10);  h14 = VMACHI(h14, a3, b10);
    z13 = VMACLO(z13, a4, b9);  h14 = VMACHI(h14, a4, b9);
    z13 = VMACLO(z13, a5, b8);  h14 = VMACHI(h14, a5, b8);
    z13 = VMACLO(z13, a6, b7);  h14 = VMACHI(h14, a6, b7);
    z13 = VMACLO(z13, a7, b6);  h14 = VMACHI(h14, a7, b6);
    z13 = VMACLO(z13, a8, b5);  h14 = VMACHI(h14, a8, b5);
    z13 = VMACLO(z13, a9, b4);  h14 = VMACHI(h14, a9, b4);
    z13 = VMACLO(z13, a10, b3);  h14 = VMACHI(h14, a10, b3);
    z13 = VMACLO(z13, a11, b2);  h14 = VMACHI(h14, a11, b2);
    z13 = VMACLO(z13, a12, b1);  h14 = VMACHI(h14, a12, b1);
    z13 = VMACLO(z13, a13, b0);  h14 = VMACHI(h14, a13, b0);

    z14 = VMACLO(z14, a0, b14);  h15 = VMACHI(h15, a0, b14);
    z14 = VMACLO(z14, a1, b13);  h15 = VMACHI(h15, a1, b13);
    z14 = VMACLO(z14, a2, b12);  h15 = VMACHI(h15, a2, b12);
    z14 = VMACLO(z14, a3, b11);  h15 = VMACHI(h15, a3, b11);
    z14 = VMACLO(z14, a4, b10);  h15 = VMACHI(h15, a4, b10);
    z14 = VMACLO(z14, a5, b9);  h15 = VMACHI(h15, a5, b9);
    z14 = VMACLO(z14, a6, b8);  h15 = VMACHI(h15, a6, b8);
    z14 = VMACLO(z14, a7, b7);  h15 = VMACHI(h15, a7, b7);
    z14 = VMACLO(z14, a8, b6);  h15 = VMACHI(h15, a8, b6);
    z14 = VMACLO(z14, a9, b5);  h15 = VMACHI(h15, a9, b5);
    z14 = VMACLO(z14, a10, b4);  h15 = VMACHI(h15, a10, b4);
    z14 = VMACLO(z14, a11, b3);  h15 = VMACHI(h15, a11, b3);
    z14 = VMACLO(z14, a12, b2);  h15 = VMACHI(h15, a12, b2);
    z14 = VMACLO(z14, a13, b1);  h15 = VMACHI(h15, a13, b1);
    z14 = VMACLO(z14, a14, b0);  h15 = VMACHI(h15, a14, b0);

    z15 = VMACLO(z15, a0, b15);  h16 = VMACHI(h16, a0, b15);
    z15 = VMACLO(z15, a1, b14);  h16 = VMACHI(h16, a1, b14);
    z15 = VMACLO(z15, a2, b13);  h16 = VMACHI(h16, a2, b13);
    z15 = VMACLO(z15, a3, b12);  h16 = VMACHI(h16, a3, b12);
    z15 = VMACLO(z15, a4, b11);  h16 = VMACHI(h16, a4, b11);
    z15 = VMACLO(z15, a5, b10);  h16 = VMACHI(h16, a5, b10);
    z15 = VMACLO(z15, a6, b9);  h16 = VMACHI(h16, a6, b9);
    z15 = VMACLO(z15, a7, b8);  h16 = VMACHI(h16, a7, b8);
    z15 = VMACLO(z15, a8, b7);  h16 = VMACHI(h16, a8, b7);
    z15 = VMACLO(z15, a9, b6);  h16 = VMACHI(h16, a9, b6);
    z15 = VMACLO(z15, a10, b5);  h16 = VMACHI(h16, a10, b5);
    z15 = VMACLO(z15, a11, b4);  h16 = VMACHI(h16, a11, b4);
    z15 = VMACLO(z15, a12, b3);  h16 = VMACHI(h16, a12, b3);
    z15 = VMACLO(z15, a13, b2);  h16 = VMACHI(h16, a13, b2);
    z15 = VMACLO(z15, a14, b1);  h16 = VMACHI(h16, a14, b1);
    z15 = VMACLO(z15, a15, b0);  h16 = VMACHI(h16, a15, b0);

    z16 = VMACLO(z16, a0, b16);  h17 = VMACHI(h17, a0, b16);
    z16 = VMACLO(z16, a1, b15);  h17 = VMACHI(h17, a1, b15);
    z16 = VMACLO(z16, a2, b14);  h17 = VMACHI(h17, a2, b14);
    z16 = VMACLO(z16, a3, b13);  h17 = VMACHI(h17, a3, b13);
    z16 = VMACLO(z16, a4, b12);  h17 = VMACHI(h17, a4, b12);
    z16 = VMACLO(z16, a5, b11);  h17 = VMACHI(h17, a5, b11);
    z16 = VMACLO(z16, a6, b10);  h17 = VMACHI(h17, a6, b10);
    z16 = VMACLO(z16, a7, b9);  h17 = VMACHI(h17, a7, b9);
    z16 = VMACLO(z16, a8, b8);  h17 = VMACHI(h17, a8, b8);
    z16 = VMACLO(z16, a9, b7);  h17 = VMACHI(h17, a9, b7);
    z16 = VMACLO(z16, a10, b6);  h17 = VMACHI(h17, a10, b6);
    z16 = VMACLO(z16, a11, b5);  h17 = VMACHI(h17, a11, b5);
    z16 = VMACLO(z16, a12, b4);  h17 = VMACHI(h17, a12, b4);
    z16 = VMACLO(z16, a13, b3);  h17 = VMACHI(h17, a13, b3);
    z16 = VMACLO(z16, a14, b2);  h17 = VMACHI(h17, a14, b2);
    z16 = VMACLO(z16, a15, b1);  h17 = VMACHI(h17, a15, b1);
    z16 = VMACLO(z16, a16, b0);  h17 = VMACHI(h17, a16, b0);

    z1 = VADD(z1, VADD(h1, h1));
    z2 = VADD(z2, VADD(h2, h2));
    z3 = VADD(z3, VADD(h3, h3));
    z4 = VADD(z4, VADD(h4, h4));
    z5 = VADD(z5, VADD(h5, h5));
    z1 = VADD(z1, VSHR(z0, FP51_RADIX));  z0 = VAND(z0, FP51_VEC_MASK);
    z2 = VADD(z2, VSHR(z1, FP51_RADIX));  z1 = VAND(z1, FP51_VEC_MASK);
    z3 = VADD(z3, VSHR(z2, FP51_RADIX));  z2 = VAND(z2, FP51_VEC_MASK);
    z4 = VADD(z4, VSHR(z3, FP51_RADIX));  z3 = VAND(z3, FP51_VEC_MASK);
    z5 = VADD(z5, VSHR(z4, FP51_RADIX));  z4 = VAND(z4, FP51_VEC_MASK);

    /* Carry-light Montgomery folds with delayed high-half injection. */
    u = z0;
    z5 = VMACLO(z5, u, pc0);  h6 = VMACHI(h6, u, pc0);
    z6 = VMACLO(z6, u, pc1);  h7 = VMACHI(h7, u, pc1);
    z7 = VMACLO(z7, u, pc2);  h8 = VMACHI(h8, u, pc2);
    z8 = VMACLO(z8, u, pc3);  h9 = VMACHI(h9, u, pc3);
    z9 = VMACLO(z9, u, pc4);  h10 = VMACHI(h10, u, pc4);
    z10 = VMACLO(z10, u, pc5);  h11 = VMACHI(h11, u, pc5);
    z11 = VMACLO(z11, u, pc6);  h12 = VMACHI(h12, u, pc6);
    z12 = VMACLO(z12, u, pc7);  h13 = VMACHI(h13, u, pc7);
    z13 = VMACLO(z13, u, pc8);  h14 = VMACHI(h14, u, pc8);
    z14 = VMACLO(z14, u, pc9);  h15 = VMACHI(h15, u, pc9);
    z15 = VMACLO(z15, u, pc10);  h16 = VMACHI(h16, u, pc10);
    z16 = VMACLO(z16, u, pc11);  h17 = VMACHI(h17, u, pc11);
    z6 = VADD(z6, VSHR(z5, FP51_RADIX));  z5 = VAND(z5, FP51_VEC_MASK);
    z6 = VADD(z6, VADD(h6, h6));

    z17 = VMACLO(z17, a1, b16);  h18 = VMACHI(h18, a1, b16);
    z17 = VMACLO(z17, a2, b15);  h18 = VMACHI(h18, a2, b15);
    z17 = VMACLO(z17, a3, b14);  h18 = VMACHI(h18, a3, b14);
    z17 = VMACLO(z17, a4, b13);  h18 = VMACHI(h18, a4, b13);
    z17 = VMACLO(z17, a5, b12);  h18 = VMACHI(h18, a5, b12);
    z17 = VMACLO(z17, a6, b11);  h18 = VMACHI(h18, a6, b11);
    z17 = VMACLO(z17, a7, b10);  h18 = VMACHI(h18, a7, b10);
    z17 = VMACLO(z17, a8, b9);  h18 = VMACHI(h18, a8, b9);
    z17 = VMACLO(z17, a9, b8);  h18 = VMACHI(h18, a9, b8);
    z17 = VMACLO(z17, a10, b7);  h18 = VMACHI(h18, a10, b7);
    z17 = VMACLO(z17, a11, b6);  h18 = VMACHI(h18, a11, b6);
    z17 = VMACLO(z17, a12, b5);  h18 = VMACHI(h18, a12, b5);
    z17 = VMACLO(z17, a13, b4);  h18 = VMACHI(h18, a13, b4);
    z17 = VMACLO(z17, a14, b3);  h18 = VMACHI(h18, a14, b3);
    z17 = VMACLO(z17, a15, b2);  h18 = VMACHI(h18, a15, b2);
    z17 = VMACLO(z17, a16, b1);  h18 = VMACHI(h18, a16, b1);

    u = z1;
    z6 = VMACLO(z6, u, pc0);  h7 = VMACHI(h7, u, pc0);
    z7 = VMACLO(z7, u, pc1);  h8 = VMACHI(h8, u, pc1);
    z8 = VMACLO(z8, u, pc2);  h9 = VMACHI(h9, u, pc2);
    z9 = VMACLO(z9, u, pc3);  h10 = VMACHI(h10, u, pc3);
    z10 = VMACLO(z10, u, pc4);  h11 = VMACHI(h11, u, pc4);
    z11 = VMACLO(z11, u, pc5);  h12 = VMACHI(h12, u, pc5);
    z12 = VMACLO(z12, u, pc6);  h13 = VMACHI(h13, u, pc6);
    z13 = VMACLO(z13, u, pc7);  h14 = VMACHI(h14, u, pc7);
    z14 = VMACLO(z14, u, pc8);  h15 = VMACHI(h15, u, pc8);
    z15 = VMACLO(z15, u, pc9);  h16 = VMACHI(h16, u, pc9);
    z16 = VMACLO(z16, u, pc10);  h17 = VMACHI(h17, u, pc10);
    z17 = VMACLO(z17, u, pc11);  h18 = VMACHI(h18, u, pc11);
    z7 = VADD(z7, VSHR(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z7 = VADD(z7, VADD(h7, h7));

    z18 = VMACLO(z18, a2, b16);  h19 = VMACHI(h19, a2, b16);
    z18 = VMACLO(z18, a3, b15);  h19 = VMACHI(h19, a3, b15);
    z18 = VMACLO(z18, a4, b14);  h19 = VMACHI(h19, a4, b14);
    z18 = VMACLO(z18, a5, b13);  h19 = VMACHI(h19, a5, b13);
    z18 = VMACLO(z18, a6, b12);  h19 = VMACHI(h19, a6, b12);
    z18 = VMACLO(z18, a7, b11);  h19 = VMACHI(h19, a7, b11);
    z18 = VMACLO(z18, a8, b10);  h19 = VMACHI(h19, a8, b10);
    z18 = VMACLO(z18, a9, b9);  h19 = VMACHI(h19, a9, b9);
    z18 = VMACLO(z18, a10, b8);  h19 = VMACHI(h19, a10, b8);
    z18 = VMACLO(z18, a11, b7);  h19 = VMACHI(h19, a11, b7);
    z18 = VMACLO(z18, a12, b6);  h19 = VMACHI(h19, a12, b6);
    z18 = VMACLO(z18, a13, b5);  h19 = VMACHI(h19, a13, b5);
    z18 = VMACLO(z18, a14, b4);  h19 = VMACHI(h19, a14, b4);
    z18 = VMACLO(z18, a15, b3);  h19 = VMACHI(h19, a15, b3);
    z18 = VMACLO(z18, a16, b2);  h19 = VMACHI(h19, a16, b2);

    u = z2;
    z7 = VMACLO(z7, u, pc0);  h8 = VMACHI(h8, u, pc0);
    z8 = VMACLO(z8, u, pc1);  h9 = VMACHI(h9, u, pc1);
    z9 = VMACLO(z9, u, pc2);  h10 = VMACHI(h10, u, pc2);
    z10 = VMACLO(z10, u, pc3);  h11 = VMACHI(h11, u, pc3);
    z11 = VMACLO(z11, u, pc4);  h12 = VMACHI(h12, u, pc4);
    z12 = VMACLO(z12, u, pc5);  h13 = VMACHI(h13, u, pc5);
    z13 = VMACLO(z13, u, pc6);  h14 = VMACHI(h14, u, pc6);
    z14 = VMACLO(z14, u, pc7);  h15 = VMACHI(h15, u, pc7);
    z15 = VMACLO(z15, u, pc8);  h16 = VMACHI(h16, u, pc8);
    z16 = VMACLO(z16, u, pc9);  h17 = VMACHI(h17, u, pc9);
    z17 = VMACLO(z17, u, pc10);  h18 = VMACHI(h18, u, pc10);
    z18 = VMACLO(z18, u, pc11);  h19 = VMACHI(h19, u, pc11);
    z8 = VADD(z8, VSHR(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z8 = VADD(z8, VADD(h8, h8));

    z19 = VMACLO(z19, a3, b16);  h20 = VMACHI(h20, a3, b16);
    z19 = VMACLO(z19, a4, b15);  h20 = VMACHI(h20, a4, b15);
    z19 = VMACLO(z19, a5, b14);  h20 = VMACHI(h20, a5, b14);
    z19 = VMACLO(z19, a6, b13);  h20 = VMACHI(h20, a6, b13);
    z19 = VMACLO(z19, a7, b12);  h20 = VMACHI(h20, a7, b12);
    z19 = VMACLO(z19, a8, b11);  h20 = VMACHI(h20, a8, b11);
    z19 = VMACLO(z19, a9, b10);  h20 = VMACHI(h20, a9, b10);
    z19 = VMACLO(z19, a10, b9);  h20 = VMACHI(h20, a10, b9);
    z19 = VMACLO(z19, a11, b8);  h20 = VMACHI(h20, a11, b8);
    z19 = VMACLO(z19, a12, b7);  h20 = VMACHI(h20, a12, b7);
    z19 = VMACLO(z19, a13, b6);  h20 = VMACHI(h20, a13, b6);
    z19 = VMACLO(z19, a14, b5);  h20 = VMACHI(h20, a14, b5);
    z19 = VMACLO(z19, a15, b4);  h20 = VMACHI(h20, a15, b4);
    z19 = VMACLO(z19, a16, b3);  h20 = VMACHI(h20, a16, b3);

    u = z3;
    z8 = VMACLO(z8, u, pc0);  h9 = VMACHI(h9, u, pc0);
    z9 = VMACLO(z9, u, pc1);  h10 = VMACHI(h10, u, pc1);
    z10 = VMACLO(z10, u, pc2);  h11 = VMACHI(h11, u, pc2);
    z11 = VMACLO(z11, u, pc3);  h12 = VMACHI(h12, u, pc3);
    z12 = VMACLO(z12, u, pc4);  h13 = VMACHI(h13, u, pc4);
    z13 = VMACLO(z13, u, pc5);  h14 = VMACHI(h14, u, pc5);
    z14 = VMACLO(z14, u, pc6);  h15 = VMACHI(h15, u, pc6);
    z15 = VMACLO(z15, u, pc7);  h16 = VMACHI(h16, u, pc7);
    z16 = VMACLO(z16, u, pc8);  h17 = VMACHI(h17, u, pc8);
    z17 = VMACLO(z17, u, pc9);  h18 = VMACHI(h18, u, pc9);
    z18 = VMACLO(z18, u, pc10);  h19 = VMACHI(h19, u, pc10);
    z19 = VMACLO(z19, u, pc11);  h20 = VMACHI(h20, u, pc11);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z9 = VADD(z9, VADD(h9, h9));

    z20 = VMACLO(z20, a4, b16);  h21 = VMACHI(h21, a4, b16);
    z20 = VMACLO(z20, a5, b15);  h21 = VMACHI(h21, a5, b15);
    z20 = VMACLO(z20, a6, b14);  h21 = VMACHI(h21, a6, b14);
    z20 = VMACLO(z20, a7, b13);  h21 = VMACHI(h21, a7, b13);
    z20 = VMACLO(z20, a8, b12);  h21 = VMACHI(h21, a8, b12);
    z20 = VMACLO(z20, a9, b11);  h21 = VMACHI(h21, a9, b11);
    z20 = VMACLO(z20, a10, b10);  h21 = VMACHI(h21, a10, b10);
    z20 = VMACLO(z20, a11, b9);  h21 = VMACHI(h21, a11, b9);
    z20 = VMACLO(z20, a12, b8);  h21 = VMACHI(h21, a12, b8);
    z20 = VMACLO(z20, a13, b7);  h21 = VMACHI(h21, a13, b7);
    z20 = VMACLO(z20, a14, b6);  h21 = VMACHI(h21, a14, b6);
    z20 = VMACLO(z20, a15, b5);  h21 = VMACHI(h21, a15, b5);
    z20 = VMACLO(z20, a16, b4);  h21 = VMACHI(h21, a16, b4);

    u = z4;
    z9 = VMACLO(z9, u, pc0);  h10 = VMACHI(h10, u, pc0);
    z10 = VMACLO(z10, u, pc1);  h11 = VMACHI(h11, u, pc1);
    z11 = VMACLO(z11, u, pc2);  h12 = VMACHI(h12, u, pc2);
    z12 = VMACLO(z12, u, pc3);  h13 = VMACHI(h13, u, pc3);
    z13 = VMACLO(z13, u, pc4);  h14 = VMACHI(h14, u, pc4);
    z14 = VMACLO(z14, u, pc5);  h15 = VMACHI(h15, u, pc5);
    z15 = VMACLO(z15, u, pc6);  h16 = VMACHI(h16, u, pc6);
    z16 = VMACLO(z16, u, pc7);  h17 = VMACHI(h17, u, pc7);
    z17 = VMACLO(z17, u, pc8);  h18 = VMACHI(h18, u, pc8);
    z18 = VMACLO(z18, u, pc9);  h19 = VMACHI(h19, u, pc9);
    z19 = VMACLO(z19, u, pc10);  h20 = VMACHI(h20, u, pc10);
    z20 = VMACLO(z20, u, pc11);  h21 = VMACHI(h21, u, pc11);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z10 = VADD(z10, VADD(h10, h10));

    z21 = VMACLO(z21, a5, b16);  h22 = VMACHI(h22, a5, b16);
    z21 = VMACLO(z21, a6, b15);  h22 = VMACHI(h22, a6, b15);
    z21 = VMACLO(z21, a7, b14);  h22 = VMACHI(h22, a7, b14);
    z21 = VMACLO(z21, a8, b13);  h22 = VMACHI(h22, a8, b13);
    z21 = VMACLO(z21, a9, b12);  h22 = VMACHI(h22, a9, b12);
    z21 = VMACLO(z21, a10, b11);  h22 = VMACHI(h22, a10, b11);
    z21 = VMACLO(z21, a11, b10);  h22 = VMACHI(h22, a11, b10);
    z21 = VMACLO(z21, a12, b9);  h22 = VMACHI(h22, a12, b9);
    z21 = VMACLO(z21, a13, b8);  h22 = VMACHI(h22, a13, b8);
    z21 = VMACLO(z21, a14, b7);  h22 = VMACHI(h22, a14, b7);
    z21 = VMACLO(z21, a15, b6);  h22 = VMACHI(h22, a15, b6);
    z21 = VMACLO(z21, a16, b5);  h22 = VMACHI(h22, a16, b5);

    u = z5;
    z10 = VMACLO(z10, u, pc0);  h11 = VMACHI(h11, u, pc0);
    z11 = VMACLO(z11, u, pc1);  h12 = VMACHI(h12, u, pc1);
    z12 = VMACLO(z12, u, pc2);  h13 = VMACHI(h13, u, pc2);
    z13 = VMACLO(z13, u, pc3);  h14 = VMACHI(h14, u, pc3);
    z14 = VMACLO(z14, u, pc4);  h15 = VMACHI(h15, u, pc4);
    z15 = VMACLO(z15, u, pc5);  h16 = VMACHI(h16, u, pc5);
    z16 = VMACLO(z16, u, pc6);  h17 = VMACHI(h17, u, pc6);
    z17 = VMACLO(z17, u, pc7);  h18 = VMACHI(h18, u, pc7);
    z18 = VMACLO(z18, u, pc8);  h19 = VMACHI(h19, u, pc8);
    z19 = VMACLO(z19, u, pc9);  h20 = VMACHI(h20, u, pc9);
    z20 = VMACLO(z20, u, pc10);  h21 = VMACHI(h21, u, pc10);
    z21 = VMACLO(z21, u, pc11);  h22 = VMACHI(h22, u, pc11);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z11 = VADD(z11, VADD(h11, h11));

    z22 = VMACLO(z22, a6, b16);  h23 = VMACHI(h23, a6, b16);
    z22 = VMACLO(z22, a7, b15);  h23 = VMACHI(h23, a7, b15);
    z22 = VMACLO(z22, a8, b14);  h23 = VMACHI(h23, a8, b14);
    z22 = VMACLO(z22, a9, b13);  h23 = VMACHI(h23, a9, b13);
    z22 = VMACLO(z22, a10, b12);  h23 = VMACHI(h23, a10, b12);
    z22 = VMACLO(z22, a11, b11);  h23 = VMACHI(h23, a11, b11);
    z22 = VMACLO(z22, a12, b10);  h23 = VMACHI(h23, a12, b10);
    z22 = VMACLO(z22, a13, b9);  h23 = VMACHI(h23, a13, b9);
    z22 = VMACLO(z22, a14, b8);  h23 = VMACHI(h23, a14, b8);
    z22 = VMACLO(z22, a15, b7);  h23 = VMACHI(h23, a15, b7);
    z22 = VMACLO(z22, a16, b6);  h23 = VMACHI(h23, a16, b6);

    u = z6;
    z11 = VMACLO(z11, u, pc0);  h12 = VMACHI(h12, u, pc0);
    z12 = VMACLO(z12, u, pc1);  h13 = VMACHI(h13, u, pc1);
    z13 = VMACLO(z13, u, pc2);  h14 = VMACHI(h14, u, pc2);
    z14 = VMACLO(z14, u, pc3);  h15 = VMACHI(h15, u, pc3);
    z15 = VMACLO(z15, u, pc4);  h16 = VMACHI(h16, u, pc4);
    z16 = VMACLO(z16, u, pc5);  h17 = VMACHI(h17, u, pc5);
    z17 = VMACLO(z17, u, pc6);  h18 = VMACHI(h18, u, pc6);
    z18 = VMACLO(z18, u, pc7);  h19 = VMACHI(h19, u, pc7);
    z19 = VMACLO(z19, u, pc8);  h20 = VMACHI(h20, u, pc8);
    z20 = VMACLO(z20, u, pc9);  h21 = VMACHI(h21, u, pc9);
    z21 = VMACLO(z21, u, pc10);  h22 = VMACHI(h22, u, pc10);
    z22 = VMACLO(z22, u, pc11);  h23 = VMACHI(h23, u, pc11);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z12 = VADD(z12, VADD(h12, h12));

    z23 = VMACLO(z23, a7, b16);  h24 = VMACHI(h24, a7, b16);
    z23 = VMACLO(z23, a8, b15);  h24 = VMACHI(h24, a8, b15);
    z23 = VMACLO(z23, a9, b14);  h24 = VMACHI(h24, a9, b14);
    z23 = VMACLO(z23, a10, b13);  h24 = VMACHI(h24, a10, b13);
    z23 = VMACLO(z23, a11, b12);  h24 = VMACHI(h24, a11, b12);
    z23 = VMACLO(z23, a12, b11);  h24 = VMACHI(h24, a12, b11);
    z23 = VMACLO(z23, a13, b10);  h24 = VMACHI(h24, a13, b10);
    z23 = VMACLO(z23, a14, b9);  h24 = VMACHI(h24, a14, b9);
    z23 = VMACLO(z23, a15, b8);  h24 = VMACHI(h24, a15, b8);
    z23 = VMACLO(z23, a16, b7);  h24 = VMACHI(h24, a16, b7);

    u = z7;
    z12 = VMACLO(z12, u, pc0);  h13 = VMACHI(h13, u, pc0);
    z13 = VMACLO(z13, u, pc1);  h14 = VMACHI(h14, u, pc1);
    z14 = VMACLO(z14, u, pc2);  h15 = VMACHI(h15, u, pc2);
    z15 = VMACLO(z15, u, pc3);  h16 = VMACHI(h16, u, pc3);
    z16 = VMACLO(z16, u, pc4);  h17 = VMACHI(h17, u, pc4);
    z17 = VMACLO(z17, u, pc5);  h18 = VMACHI(h18, u, pc5);
    z18 = VMACLO(z18, u, pc6);  h19 = VMACHI(h19, u, pc6);
    z19 = VMACLO(z19, u, pc7);  h20 = VMACHI(h20, u, pc7);
    z20 = VMACLO(z20, u, pc8);  h21 = VMACHI(h21, u, pc8);
    z21 = VMACLO(z21, u, pc9);  h22 = VMACHI(h22, u, pc9);
    z22 = VMACLO(z22, u, pc10);  h23 = VMACHI(h23, u, pc10);
    z23 = VMACLO(z23, u, pc11);  h24 = VMACHI(h24, u, pc11);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z13 = VADD(z13, VADD(h13, h13));

    z24 = VMACLO(z24, a8, b16);  h25 = VMACHI(h25, a8, b16);
    z24 = VMACLO(z24, a9, b15);  h25 = VMACHI(h25, a9, b15);
    z24 = VMACLO(z24, a10, b14);  h25 = VMACHI(h25, a10, b14);
    z24 = VMACLO(z24, a11, b13);  h25 = VMACHI(h25, a11, b13);
    z24 = VMACLO(z24, a12, b12);  h25 = VMACHI(h25, a12, b12);
    z24 = VMACLO(z24, a13, b11);  h25 = VMACHI(h25, a13, b11);
    z24 = VMACLO(z24, a14, b10);  h25 = VMACHI(h25, a14, b10);
    z24 = VMACLO(z24, a15, b9);  h25 = VMACHI(h25, a15, b9);
    z24 = VMACLO(z24, a16, b8);  h25 = VMACHI(h25, a16, b8);

    u = z8;
    z13 = VMACLO(z13, u, pc0);  h14 = VMACHI(h14, u, pc0);
    z14 = VMACLO(z14, u, pc1);  h15 = VMACHI(h15, u, pc1);
    z15 = VMACLO(z15, u, pc2);  h16 = VMACHI(h16, u, pc2);
    z16 = VMACLO(z16, u, pc3);  h17 = VMACHI(h17, u, pc3);
    z17 = VMACLO(z17, u, pc4);  h18 = VMACHI(h18, u, pc4);
    z18 = VMACLO(z18, u, pc5);  h19 = VMACHI(h19, u, pc5);
    z19 = VMACLO(z19, u, pc6);  h20 = VMACHI(h20, u, pc6);
    z20 = VMACLO(z20, u, pc7);  h21 = VMACHI(h21, u, pc7);
    z21 = VMACLO(z21, u, pc8);  h22 = VMACHI(h22, u, pc8);
    z22 = VMACLO(z22, u, pc9);  h23 = VMACHI(h23, u, pc9);
    z23 = VMACLO(z23, u, pc10);  h24 = VMACHI(h24, u, pc10);
    z24 = VMACLO(z24, u, pc11);  h25 = VMACHI(h25, u, pc11);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z14 = VADD(z14, VADD(h14, h14));

    z25 = VMACLO(z25, a9, b16);  h26 = VMACHI(h26, a9, b16);
    z25 = VMACLO(z25, a10, b15);  h26 = VMACHI(h26, a10, b15);
    z25 = VMACLO(z25, a11, b14);  h26 = VMACHI(h26, a11, b14);
    z25 = VMACLO(z25, a12, b13);  h26 = VMACHI(h26, a12, b13);
    z25 = VMACLO(z25, a13, b12);  h26 = VMACHI(h26, a13, b12);
    z25 = VMACLO(z25, a14, b11);  h26 = VMACHI(h26, a14, b11);
    z25 = VMACLO(z25, a15, b10);  h26 = VMACHI(h26, a15, b10);
    z25 = VMACLO(z25, a16, b9);  h26 = VMACHI(h26, a16, b9);

    u = z9;
    z14 = VMACLO(z14, u, pc0);  h15 = VMACHI(h15, u, pc0);
    z15 = VMACLO(z15, u, pc1);  h16 = VMACHI(h16, u, pc1);
    z16 = VMACLO(z16, u, pc2);  h17 = VMACHI(h17, u, pc2);
    z17 = VMACLO(z17, u, pc3);  h18 = VMACHI(h18, u, pc3);
    z18 = VMACLO(z18, u, pc4);  h19 = VMACHI(h19, u, pc4);
    z19 = VMACLO(z19, u, pc5);  h20 = VMACHI(h20, u, pc5);
    z20 = VMACLO(z20, u, pc6);  h21 = VMACHI(h21, u, pc6);
    z21 = VMACLO(z21, u, pc7);  h22 = VMACHI(h22, u, pc7);
    z22 = VMACLO(z22, u, pc8);  h23 = VMACHI(h23, u, pc8);
    z23 = VMACLO(z23, u, pc9);  h24 = VMACHI(h24, u, pc9);
    z24 = VMACLO(z24, u, pc10);  h25 = VMACHI(h25, u, pc10);
    z25 = VMACLO(z25, u, pc11);  h26 = VMACHI(h26, u, pc11);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z15 = VADD(z15, VADD(h15, h15));

    z26 = VMACLO(z26, a10, b16);  h27 = VMACHI(h27, a10, b16);
    z26 = VMACLO(z26, a11, b15);  h27 = VMACHI(h27, a11, b15);
    z26 = VMACLO(z26, a12, b14);  h27 = VMACHI(h27, a12, b14);
    z26 = VMACLO(z26, a13, b13);  h27 = VMACHI(h27, a13, b13);
    z26 = VMACLO(z26, a14, b12);  h27 = VMACHI(h27, a14, b12);
    z26 = VMACLO(z26, a15, b11);  h27 = VMACHI(h27, a15, b11);
    z26 = VMACLO(z26, a16, b10);  h27 = VMACHI(h27, a16, b10);

    u = z10;
    z15 = VMACLO(z15, u, pc0);  h16 = VMACHI(h16, u, pc0);
    z16 = VMACLO(z16, u, pc1);  h17 = VMACHI(h17, u, pc1);
    z17 = VMACLO(z17, u, pc2);  h18 = VMACHI(h18, u, pc2);
    z18 = VMACLO(z18, u, pc3);  h19 = VMACHI(h19, u, pc3);
    z19 = VMACLO(z19, u, pc4);  h20 = VMACHI(h20, u, pc4);
    z20 = VMACLO(z20, u, pc5);  h21 = VMACHI(h21, u, pc5);
    z21 = VMACLO(z21, u, pc6);  h22 = VMACHI(h22, u, pc6);
    z22 = VMACLO(z22, u, pc7);  h23 = VMACHI(h23, u, pc7);
    z23 = VMACLO(z23, u, pc8);  h24 = VMACHI(h24, u, pc8);
    z24 = VMACLO(z24, u, pc9);  h25 = VMACHI(h25, u, pc9);
    z25 = VMACLO(z25, u, pc10);  h26 = VMACHI(h26, u, pc10);
    z26 = VMACLO(z26, u, pc11);  h27 = VMACHI(h27, u, pc11);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z16 = VADD(z16, VADD(h16, h16));

    z27 = VMACLO(z27, a11, b16);  h28 = VMACHI(h28, a11, b16);
    z27 = VMACLO(z27, a12, b15);  h28 = VMACHI(h28, a12, b15);
    z27 = VMACLO(z27, a13, b14);  h28 = VMACHI(h28, a13, b14);
    z27 = VMACLO(z27, a14, b13);  h28 = VMACHI(h28, a14, b13);
    z27 = VMACLO(z27, a15, b12);  h28 = VMACHI(h28, a15, b12);
    z27 = VMACLO(z27, a16, b11);  h28 = VMACHI(h28, a16, b11);

    u = z11;
    z16 = VMACLO(z16, u, pc0);  h17 = VMACHI(h17, u, pc0);
    z17 = VMACLO(z17, u, pc1);  h18 = VMACHI(h18, u, pc1);
    z18 = VMACLO(z18, u, pc2);  h19 = VMACHI(h19, u, pc2);
    z19 = VMACLO(z19, u, pc3);  h20 = VMACHI(h20, u, pc3);
    z20 = VMACLO(z20, u, pc4);  h21 = VMACHI(h21, u, pc4);
    z21 = VMACLO(z21, u, pc5);  h22 = VMACHI(h22, u, pc5);
    z22 = VMACLO(z22, u, pc6);  h23 = VMACHI(h23, u, pc6);
    z23 = VMACLO(z23, u, pc7);  h24 = VMACHI(h24, u, pc7);
    z24 = VMACLO(z24, u, pc8);  h25 = VMACHI(h25, u, pc8);
    z25 = VMACLO(z25, u, pc9);  h26 = VMACHI(h26, u, pc9);
    z26 = VMACLO(z26, u, pc10);  h27 = VMACHI(h27, u, pc10);
    z27 = VMACLO(z27, u, pc11);  h28 = VMACHI(h28, u, pc11);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z17 = VADD(z17, VADD(h17, h17));

    z28 = VMACLO(z28, a12, b16);  h29 = VMACHI(h29, a12, b16);
    z28 = VMACLO(z28, a13, b15);  h29 = VMACHI(h29, a13, b15);
    z28 = VMACLO(z28, a14, b14);  h29 = VMACHI(h29, a14, b14);
    z28 = VMACLO(z28, a15, b13);  h29 = VMACHI(h29, a15, b13);
    z28 = VMACLO(z28, a16, b12);  h29 = VMACHI(h29, a16, b12);

    u = z12;
    z17 = VMACLO(z17, u, pc0);  h18 = VMACHI(h18, u, pc0);
    z18 = VMACLO(z18, u, pc1);  h19 = VMACHI(h19, u, pc1);
    z19 = VMACLO(z19, u, pc2);  h20 = VMACHI(h20, u, pc2);
    z20 = VMACLO(z20, u, pc3);  h21 = VMACHI(h21, u, pc3);
    z21 = VMACLO(z21, u, pc4);  h22 = VMACHI(h22, u, pc4);
    z22 = VMACLO(z22, u, pc5);  h23 = VMACHI(h23, u, pc5);
    z23 = VMACLO(z23, u, pc6);  h24 = VMACHI(h24, u, pc6);
    z24 = VMACLO(z24, u, pc7);  h25 = VMACHI(h25, u, pc7);
    z25 = VMACLO(z25, u, pc8);  h26 = VMACHI(h26, u, pc8);
    z26 = VMACLO(z26, u, pc9);  h27 = VMACHI(h27, u, pc9);
    z27 = VMACLO(z27, u, pc10);  h28 = VMACHI(h28, u, pc10);
    z28 = VMACLO(z28, u, pc11);  h29 = VMACHI(h29, u, pc11);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);
    z18 = VADD(z18, VADD(h18, h18));

    z29 = VMACLO(z29, a13, b16);  h30 = VMACHI(h30, a13, b16);
    z29 = VMACLO(z29, a14, b15);  h30 = VMACHI(h30, a14, b15);
    z29 = VMACLO(z29, a15, b14);  h30 = VMACHI(h30, a15, b14);
    z29 = VMACLO(z29, a16, b13);  h30 = VMACHI(h30, a16, b13);

    u = z13;
    z18 = VMACLO(z18, u, pc0);  h19 = VMACHI(h19, u, pc0);
    z19 = VMACLO(z19, u, pc1);  h20 = VMACHI(h20, u, pc1);
    z20 = VMACLO(z20, u, pc2);  h21 = VMACHI(h21, u, pc2);
    z21 = VMACLO(z21, u, pc3);  h22 = VMACHI(h22, u, pc3);
    z22 = VMACLO(z22, u, pc4);  h23 = VMACHI(h23, u, pc4);
    z23 = VMACLO(z23, u, pc5);  h24 = VMACHI(h24, u, pc5);
    z24 = VMACLO(z24, u, pc6);  h25 = VMACHI(h25, u, pc6);
    z25 = VMACLO(z25, u, pc7);  h26 = VMACHI(h26, u, pc7);
    z26 = VMACLO(z26, u, pc8);  h27 = VMACHI(h27, u, pc8);
    z27 = VMACLO(z27, u, pc9);  h28 = VMACHI(h28, u, pc9);
    z28 = VMACLO(z28, u, pc10);  h29 = VMACHI(h29, u, pc10);
    z29 = VMACLO(z29, u, pc11);  h30 = VMACHI(h30, u, pc11);
    z19 = VADD(z19, VSHR(z18, FP51_RADIX));  z18 = VAND(z18, FP51_VEC_MASK);
    z19 = VADD(z19, VADD(h19, h19));

    z30 = VMACLO(z30, a14, b16);  h31 = VMACHI(h31, a14, b16);
    z30 = VMACLO(z30, a15, b15);  h31 = VMACHI(h31, a15, b15);
    z30 = VMACLO(z30, a16, b14);  h31 = VMACHI(h31, a16, b14);

    u = z14;
    z19 = VMACLO(z19, u, pc0);  h20 = VMACHI(h20, u, pc0);
    z20 = VMACLO(z20, u, pc1);  h21 = VMACHI(h21, u, pc1);
    z21 = VMACLO(z21, u, pc2);  h22 = VMACHI(h22, u, pc2);
    z22 = VMACLO(z22, u, pc3);  h23 = VMACHI(h23, u, pc3);
    z23 = VMACLO(z23, u, pc4);  h24 = VMACHI(h24, u, pc4);
    z24 = VMACLO(z24, u, pc5);  h25 = VMACHI(h25, u, pc5);
    z25 = VMACLO(z25, u, pc6);  h26 = VMACHI(h26, u, pc6);
    z26 = VMACLO(z26, u, pc7);  h27 = VMACHI(h27, u, pc7);
    z27 = VMACLO(z27, u, pc8);  h28 = VMACHI(h28, u, pc8);
    z28 = VMACLO(z28, u, pc9);  h29 = VMACHI(h29, u, pc9);
    z29 = VMACLO(z29, u, pc10);  h30 = VMACHI(h30, u, pc10);
    z30 = VMACLO(z30, u, pc11);  h31 = VMACHI(h31, u, pc11);
    z20 = VADD(z20, VSHR(z19, FP51_RADIX));  z19 = VAND(z19, FP51_VEC_MASK);
    z20 = VADD(z20, VADD(h20, h20));

    z31 = VMACLO(z31, a15, b16);  h32 = VMACHI(h32, a15, b16);
    z31 = VMACLO(z31, a16, b15);  h32 = VMACHI(h32, a16, b15);

    u = z15;
    z20 = VMACLO(z20, u, pc0);  h21 = VMACHI(h21, u, pc0);
    z21 = VMACLO(z21, u, pc1);  h22 = VMACHI(h22, u, pc1);
    z22 = VMACLO(z22, u, pc2);  h23 = VMACHI(h23, u, pc2);
    z23 = VMACLO(z23, u, pc3);  h24 = VMACHI(h24, u, pc3);
    z24 = VMACLO(z24, u, pc4);  h25 = VMACHI(h25, u, pc4);
    z25 = VMACLO(z25, u, pc5);  h26 = VMACHI(h26, u, pc5);
    z26 = VMACLO(z26, u, pc6);  h27 = VMACHI(h27, u, pc6);
    z27 = VMACLO(z27, u, pc7);  h28 = VMACHI(h28, u, pc7);
    z28 = VMACLO(z28, u, pc8);  h29 = VMACHI(h29, u, pc8);
    z29 = VMACLO(z29, u, pc9);  h30 = VMACHI(h30, u, pc9);
    z30 = VMACLO(z30, u, pc10);  h31 = VMACHI(h31, u, pc10);
    z31 = VMACLO(z31, u, pc11);  h32 = VMACHI(h32, u, pc11);
    z21 = VADD(z21, VSHR(z20, FP51_RADIX));  z20 = VAND(z20, FP51_VEC_MASK);
    z21 = VADD(z21, VADD(h21, h21));

    z32 = VMACLO(z32, a16, b16);  h33 = VMACHI(h33, a16, b16);

    u = z16;
    z21 = VMACLO(z21, u, pc0);  h22 = VMACHI(h22, u, pc0);
    z22 = VMACLO(z22, u, pc1);  h23 = VMACHI(h23, u, pc1);
    z23 = VMACLO(z23, u, pc2);  h24 = VMACHI(h24, u, pc2);
    z24 = VMACLO(z24, u, pc3);  h25 = VMACHI(h25, u, pc3);
    z25 = VMACLO(z25, u, pc4);  h26 = VMACHI(h26, u, pc4);
    z26 = VMACLO(z26, u, pc5);  h27 = VMACHI(h27, u, pc5);
    z27 = VMACLO(z27, u, pc6);  h28 = VMACHI(h28, u, pc6);
    z28 = VMACLO(z28, u, pc7);  h29 = VMACHI(h29, u, pc7);
    z29 = VMACLO(z29, u, pc8);  h30 = VMACHI(h30, u, pc8);
    z30 = VMACLO(z30, u, pc9);  h31 = VMACHI(h31, u, pc9);
    z31 = VMACLO(z31, u, pc10);  h32 = VMACHI(h32, u, pc10);
    z32 = VMACLO(z32, u, pc11);  h33 = VMACHI(h33, u, pc11);
    z22 = VADD(z22, VSHR(z21, FP51_RADIX));  z21 = VAND(z21, FP51_VEC_MASK);
    z22 = VADD(z22, VADD(h22, h22));

    z23 = VADD(z23, VSHR(z22, FP51_RADIX));  z22 = VAND(z22, FP51_VEC_MASK);
    z23 = VADD(z23, VADD(h23, h23));
    z24 = VADD(z24, VSHR(z23, FP51_RADIX));  z23 = VAND(z23, FP51_VEC_MASK);
    z24 = VADD(z24, VADD(h24, h24));
    z25 = VADD(z25, VSHR(z24, FP51_RADIX));  z24 = VAND(z24, FP51_VEC_MASK);
    z25 = VADD(z25, VADD(h25, h25));
    z26 = VADD(z26, VSHR(z25, FP51_RADIX));  z25 = VAND(z25, FP51_VEC_MASK);
    z26 = VADD(z26, VADD(h26, h26));
    z27 = VADD(z27, VSHR(z26, FP51_RADIX));  z26 = VAND(z26, FP51_VEC_MASK);
    z27 = VADD(z27, VADD(h27, h27));
    z28 = VADD(z28, VSHR(z27, FP51_RADIX));  z27 = VAND(z27, FP51_VEC_MASK);
    z28 = VADD(z28, VADD(h28, h28));
    z29 = VADD(z29, VSHR(z28, FP51_RADIX));  z28 = VAND(z28, FP51_VEC_MASK);
    z29 = VADD(z29, VADD(h29, h29));
    z30 = VADD(z30, VSHR(z29, FP51_RADIX));  z29 = VAND(z29, FP51_VEC_MASK);
    z30 = VADD(z30, VADD(h30, h30));
    z31 = VADD(z31, VSHR(z30, FP51_RADIX));  z30 = VAND(z30, FP51_VEC_MASK);
    z31 = VADD(z31, VADD(h31, h31));
    z32 = VADD(z32, VSHR(z31, FP51_RADIX));  z31 = VAND(z31, FP51_VEC_MASK);
    z32 = VADD(z32, VADD(h32, h32));
    z33 = VADD(z33, VSHR(z32, FP51_RADIX));  z32 = VAND(z32, FP51_VEC_MASK);
    z33 = VADD(z33, VADD(h33, h33));
    z34 = VADD(z34, VSHR(z33, FP51_RADIX));  z33 = VAND(z33, FP51_VEC_MASK);
    z34 = VAND(z34, FP51_VEC_MASK);

    r->limb[0] = z17;  r->limb[1] = z18;  r->limb[2] = z19;
    r->limb[3] = z20;  r->limb[4] = z21;  r->limb[5] = z22;
    r->limb[6] = z23;  r->limb[7] = z24;  r->limb[8] = z25;
    r->limb[9] = z26;  r->limb[10] = z27;  r->limb[11] = z28;
    r->limb[12] = z29;  r->limb[13] = z30;  r->limb[14] = z31;
    r->limb[15] = z32;  r->limb[16] = z33;
    fp8_51_cond_sub4p(r, r);
    fp8_51_cond_sub2p(r, r);
    fp8_51_cond_subp(r, r);
}

void
fp8_51_sqr_product(__m512i z[FP51_PRODUCT_LIMBS], const fp8_51 *a)
{
    z[0] = VZERO; z[1] = VZERO; z[2] = VZERO;
    z[3] = VZERO; z[4] = VZERO; z[5] = VZERO;
    z[6] = VZERO; z[7] = VZERO; z[8] = VZERO;
    z[9] = VZERO; z[10] = VZERO; z[11] = VZERO;
    z[12] = VZERO; z[13] = VZERO; z[14] = VZERO;
    z[15] = VZERO; z[16] = VZERO; z[17] = VZERO;
    z[18] = VZERO; z[19] = VZERO; z[20] = VZERO;
    z[21] = VZERO; z[22] = VZERO; z[23] = VZERO;
    z[24] = VZERO; z[25] = VZERO; z[26] = VZERO;
    z[27] = VZERO; z[28] = VZERO; z[29] = VZERO;
    z[30] = VZERO; z[31] = VZERO; z[32] = VZERO;
    z[33] = VZERO; z[34] = VZERO;

    __m512i t0, t1;

    z[0] = VMACLO(z[0], a->limb[0], a->limb[0]);  z[1] = VMACHI51(z[1], a->limb[0], a->limb[0]);
    t0 = VMACLO(VZERO, a->limb[0], a->limb[1]);  t1 = VMACHI51(VZERO, a->limb[0], a->limb[1]);
    z[1] = VADD(z[1], VADD(t0, t0));  z[2] = VADD(z[2], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[0], a->limb[2]);  t1 = VMACHI51(VZERO, a->limb[0], a->limb[2]);
    z[2] = VADD(z[2], VADD(t0, t0));  z[3] = VADD(z[3], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[0], a->limb[3]);  t1 = VMACHI51(VZERO, a->limb[0], a->limb[3]);
    z[3] = VADD(z[3], VADD(t0, t0));  z[4] = VADD(z[4], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[0], a->limb[4]);  t1 = VMACHI51(VZERO, a->limb[0], a->limb[4]);
    z[4] = VADD(z[4], VADD(t0, t0));  z[5] = VADD(z[5], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[0], a->limb[5]);  t1 = VMACHI51(VZERO, a->limb[0], a->limb[5]);
    z[5] = VADD(z[5], VADD(t0, t0));  z[6] = VADD(z[6], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[0], a->limb[6]);  t1 = VMACHI51(VZERO, a->limb[0], a->limb[6]);
    z[6] = VADD(z[6], VADD(t0, t0));  z[7] = VADD(z[7], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[0], a->limb[7]);  t1 = VMACHI51(VZERO, a->limb[0], a->limb[7]);
    z[7] = VADD(z[7], VADD(t0, t0));  z[8] = VADD(z[8], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[0], a->limb[8]);  t1 = VMACHI51(VZERO, a->limb[0], a->limb[8]);
    z[8] = VADD(z[8], VADD(t0, t0));  z[9] = VADD(z[9], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[0], a->limb[9]);  t1 = VMACHI51(VZERO, a->limb[0], a->limb[9]);
    z[9] = VADD(z[9], VADD(t0, t0));  z[10] = VADD(z[10], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[0], a->limb[10]);  t1 = VMACHI51(VZERO, a->limb[0], a->limb[10]);
    z[10] = VADD(z[10], VADD(t0, t0));  z[11] = VADD(z[11], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[0], a->limb[11]);  t1 = VMACHI51(VZERO, a->limb[0], a->limb[11]);
    z[11] = VADD(z[11], VADD(t0, t0));  z[12] = VADD(z[12], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[0], a->limb[12]);  t1 = VMACHI51(VZERO, a->limb[0], a->limb[12]);
    z[12] = VADD(z[12], VADD(t0, t0));  z[13] = VADD(z[13], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[0], a->limb[13]);  t1 = VMACHI51(VZERO, a->limb[0], a->limb[13]);
    z[13] = VADD(z[13], VADD(t0, t0));  z[14] = VADD(z[14], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[0], a->limb[14]);  t1 = VMACHI51(VZERO, a->limb[0], a->limb[14]);
    z[14] = VADD(z[14], VADD(t0, t0));  z[15] = VADD(z[15], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[0], a->limb[15]);  t1 = VMACHI51(VZERO, a->limb[0], a->limb[15]);
    z[15] = VADD(z[15], VADD(t0, t0));  z[16] = VADD(z[16], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[0], a->limb[16]);  t1 = VMACHI51(VZERO, a->limb[0], a->limb[16]);
    z[16] = VADD(z[16], VADD(t0, t0));  z[17] = VADD(z[17], VADD(t1, t1));

    z[2] = VMACLO(z[2], a->limb[1], a->limb[1]);  z[3] = VMACHI51(z[3], a->limb[1], a->limb[1]);
    t0 = VMACLO(VZERO, a->limb[1], a->limb[2]);  t1 = VMACHI51(VZERO, a->limb[1], a->limb[2]);
    z[3] = VADD(z[3], VADD(t0, t0));  z[4] = VADD(z[4], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[1], a->limb[3]);  t1 = VMACHI51(VZERO, a->limb[1], a->limb[3]);
    z[4] = VADD(z[4], VADD(t0, t0));  z[5] = VADD(z[5], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[1], a->limb[4]);  t1 = VMACHI51(VZERO, a->limb[1], a->limb[4]);
    z[5] = VADD(z[5], VADD(t0, t0));  z[6] = VADD(z[6], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[1], a->limb[5]);  t1 = VMACHI51(VZERO, a->limb[1], a->limb[5]);
    z[6] = VADD(z[6], VADD(t0, t0));  z[7] = VADD(z[7], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[1], a->limb[6]);  t1 = VMACHI51(VZERO, a->limb[1], a->limb[6]);
    z[7] = VADD(z[7], VADD(t0, t0));  z[8] = VADD(z[8], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[1], a->limb[7]);  t1 = VMACHI51(VZERO, a->limb[1], a->limb[7]);
    z[8] = VADD(z[8], VADD(t0, t0));  z[9] = VADD(z[9], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[1], a->limb[8]);  t1 = VMACHI51(VZERO, a->limb[1], a->limb[8]);
    z[9] = VADD(z[9], VADD(t0, t0));  z[10] = VADD(z[10], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[1], a->limb[9]);  t1 = VMACHI51(VZERO, a->limb[1], a->limb[9]);
    z[10] = VADD(z[10], VADD(t0, t0));  z[11] = VADD(z[11], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[1], a->limb[10]);  t1 = VMACHI51(VZERO, a->limb[1], a->limb[10]);
    z[11] = VADD(z[11], VADD(t0, t0));  z[12] = VADD(z[12], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[1], a->limb[11]);  t1 = VMACHI51(VZERO, a->limb[1], a->limb[11]);
    z[12] = VADD(z[12], VADD(t0, t0));  z[13] = VADD(z[13], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[1], a->limb[12]);  t1 = VMACHI51(VZERO, a->limb[1], a->limb[12]);
    z[13] = VADD(z[13], VADD(t0, t0));  z[14] = VADD(z[14], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[1], a->limb[13]);  t1 = VMACHI51(VZERO, a->limb[1], a->limb[13]);
    z[14] = VADD(z[14], VADD(t0, t0));  z[15] = VADD(z[15], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[1], a->limb[14]);  t1 = VMACHI51(VZERO, a->limb[1], a->limb[14]);
    z[15] = VADD(z[15], VADD(t0, t0));  z[16] = VADD(z[16], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[1], a->limb[15]);  t1 = VMACHI51(VZERO, a->limb[1], a->limb[15]);
    z[16] = VADD(z[16], VADD(t0, t0));  z[17] = VADD(z[17], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[1], a->limb[16]);  t1 = VMACHI51(VZERO, a->limb[1], a->limb[16]);
    z[17] = VADD(z[17], VADD(t0, t0));  z[18] = VADD(z[18], VADD(t1, t1));

    z[4] = VMACLO(z[4], a->limb[2], a->limb[2]);  z[5] = VMACHI51(z[5], a->limb[2], a->limb[2]);
    t0 = VMACLO(VZERO, a->limb[2], a->limb[3]);  t1 = VMACHI51(VZERO, a->limb[2], a->limb[3]);
    z[5] = VADD(z[5], VADD(t0, t0));  z[6] = VADD(z[6], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[2], a->limb[4]);  t1 = VMACHI51(VZERO, a->limb[2], a->limb[4]);
    z[6] = VADD(z[6], VADD(t0, t0));  z[7] = VADD(z[7], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[2], a->limb[5]);  t1 = VMACHI51(VZERO, a->limb[2], a->limb[5]);
    z[7] = VADD(z[7], VADD(t0, t0));  z[8] = VADD(z[8], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[2], a->limb[6]);  t1 = VMACHI51(VZERO, a->limb[2], a->limb[6]);
    z[8] = VADD(z[8], VADD(t0, t0));  z[9] = VADD(z[9], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[2], a->limb[7]);  t1 = VMACHI51(VZERO, a->limb[2], a->limb[7]);
    z[9] = VADD(z[9], VADD(t0, t0));  z[10] = VADD(z[10], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[2], a->limb[8]);  t1 = VMACHI51(VZERO, a->limb[2], a->limb[8]);
    z[10] = VADD(z[10], VADD(t0, t0));  z[11] = VADD(z[11], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[2], a->limb[9]);  t1 = VMACHI51(VZERO, a->limb[2], a->limb[9]);
    z[11] = VADD(z[11], VADD(t0, t0));  z[12] = VADD(z[12], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[2], a->limb[10]);  t1 = VMACHI51(VZERO, a->limb[2], a->limb[10]);
    z[12] = VADD(z[12], VADD(t0, t0));  z[13] = VADD(z[13], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[2], a->limb[11]);  t1 = VMACHI51(VZERO, a->limb[2], a->limb[11]);
    z[13] = VADD(z[13], VADD(t0, t0));  z[14] = VADD(z[14], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[2], a->limb[12]);  t1 = VMACHI51(VZERO, a->limb[2], a->limb[12]);
    z[14] = VADD(z[14], VADD(t0, t0));  z[15] = VADD(z[15], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[2], a->limb[13]);  t1 = VMACHI51(VZERO, a->limb[2], a->limb[13]);
    z[15] = VADD(z[15], VADD(t0, t0));  z[16] = VADD(z[16], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[2], a->limb[14]);  t1 = VMACHI51(VZERO, a->limb[2], a->limb[14]);
    z[16] = VADD(z[16], VADD(t0, t0));  z[17] = VADD(z[17], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[2], a->limb[15]);  t1 = VMACHI51(VZERO, a->limb[2], a->limb[15]);
    z[17] = VADD(z[17], VADD(t0, t0));  z[18] = VADD(z[18], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[2], a->limb[16]);  t1 = VMACHI51(VZERO, a->limb[2], a->limb[16]);
    z[18] = VADD(z[18], VADD(t0, t0));  z[19] = VADD(z[19], VADD(t1, t1));

    z[6] = VMACLO(z[6], a->limb[3], a->limb[3]);  z[7] = VMACHI51(z[7], a->limb[3], a->limb[3]);
    t0 = VMACLO(VZERO, a->limb[3], a->limb[4]);  t1 = VMACHI51(VZERO, a->limb[3], a->limb[4]);
    z[7] = VADD(z[7], VADD(t0, t0));  z[8] = VADD(z[8], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[3], a->limb[5]);  t1 = VMACHI51(VZERO, a->limb[3], a->limb[5]);
    z[8] = VADD(z[8], VADD(t0, t0));  z[9] = VADD(z[9], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[3], a->limb[6]);  t1 = VMACHI51(VZERO, a->limb[3], a->limb[6]);
    z[9] = VADD(z[9], VADD(t0, t0));  z[10] = VADD(z[10], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[3], a->limb[7]);  t1 = VMACHI51(VZERO, a->limb[3], a->limb[7]);
    z[10] = VADD(z[10], VADD(t0, t0));  z[11] = VADD(z[11], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[3], a->limb[8]);  t1 = VMACHI51(VZERO, a->limb[3], a->limb[8]);
    z[11] = VADD(z[11], VADD(t0, t0));  z[12] = VADD(z[12], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[3], a->limb[9]);  t1 = VMACHI51(VZERO, a->limb[3], a->limb[9]);
    z[12] = VADD(z[12], VADD(t0, t0));  z[13] = VADD(z[13], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[3], a->limb[10]);  t1 = VMACHI51(VZERO, a->limb[3], a->limb[10]);
    z[13] = VADD(z[13], VADD(t0, t0));  z[14] = VADD(z[14], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[3], a->limb[11]);  t1 = VMACHI51(VZERO, a->limb[3], a->limb[11]);
    z[14] = VADD(z[14], VADD(t0, t0));  z[15] = VADD(z[15], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[3], a->limb[12]);  t1 = VMACHI51(VZERO, a->limb[3], a->limb[12]);
    z[15] = VADD(z[15], VADD(t0, t0));  z[16] = VADD(z[16], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[3], a->limb[13]);  t1 = VMACHI51(VZERO, a->limb[3], a->limb[13]);
    z[16] = VADD(z[16], VADD(t0, t0));  z[17] = VADD(z[17], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[3], a->limb[14]);  t1 = VMACHI51(VZERO, a->limb[3], a->limb[14]);
    z[17] = VADD(z[17], VADD(t0, t0));  z[18] = VADD(z[18], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[3], a->limb[15]);  t1 = VMACHI51(VZERO, a->limb[3], a->limb[15]);
    z[18] = VADD(z[18], VADD(t0, t0));  z[19] = VADD(z[19], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[3], a->limb[16]);  t1 = VMACHI51(VZERO, a->limb[3], a->limb[16]);
    z[19] = VADD(z[19], VADD(t0, t0));  z[20] = VADD(z[20], VADD(t1, t1));

    z[8] = VMACLO(z[8], a->limb[4], a->limb[4]);  z[9] = VMACHI51(z[9], a->limb[4], a->limb[4]);
    t0 = VMACLO(VZERO, a->limb[4], a->limb[5]);  t1 = VMACHI51(VZERO, a->limb[4], a->limb[5]);
    z[9] = VADD(z[9], VADD(t0, t0));  z[10] = VADD(z[10], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[4], a->limb[6]);  t1 = VMACHI51(VZERO, a->limb[4], a->limb[6]);
    z[10] = VADD(z[10], VADD(t0, t0));  z[11] = VADD(z[11], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[4], a->limb[7]);  t1 = VMACHI51(VZERO, a->limb[4], a->limb[7]);
    z[11] = VADD(z[11], VADD(t0, t0));  z[12] = VADD(z[12], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[4], a->limb[8]);  t1 = VMACHI51(VZERO, a->limb[4], a->limb[8]);
    z[12] = VADD(z[12], VADD(t0, t0));  z[13] = VADD(z[13], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[4], a->limb[9]);  t1 = VMACHI51(VZERO, a->limb[4], a->limb[9]);
    z[13] = VADD(z[13], VADD(t0, t0));  z[14] = VADD(z[14], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[4], a->limb[10]);  t1 = VMACHI51(VZERO, a->limb[4], a->limb[10]);
    z[14] = VADD(z[14], VADD(t0, t0));  z[15] = VADD(z[15], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[4], a->limb[11]);  t1 = VMACHI51(VZERO, a->limb[4], a->limb[11]);
    z[15] = VADD(z[15], VADD(t0, t0));  z[16] = VADD(z[16], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[4], a->limb[12]);  t1 = VMACHI51(VZERO, a->limb[4], a->limb[12]);
    z[16] = VADD(z[16], VADD(t0, t0));  z[17] = VADD(z[17], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[4], a->limb[13]);  t1 = VMACHI51(VZERO, a->limb[4], a->limb[13]);
    z[17] = VADD(z[17], VADD(t0, t0));  z[18] = VADD(z[18], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[4], a->limb[14]);  t1 = VMACHI51(VZERO, a->limb[4], a->limb[14]);
    z[18] = VADD(z[18], VADD(t0, t0));  z[19] = VADD(z[19], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[4], a->limb[15]);  t1 = VMACHI51(VZERO, a->limb[4], a->limb[15]);
    z[19] = VADD(z[19], VADD(t0, t0));  z[20] = VADD(z[20], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[4], a->limb[16]);  t1 = VMACHI51(VZERO, a->limb[4], a->limb[16]);
    z[20] = VADD(z[20], VADD(t0, t0));  z[21] = VADD(z[21], VADD(t1, t1));

    z[10] = VMACLO(z[10], a->limb[5], a->limb[5]);  z[11] = VMACHI51(z[11], a->limb[5], a->limb[5]);
    t0 = VMACLO(VZERO, a->limb[5], a->limb[6]);  t1 = VMACHI51(VZERO, a->limb[5], a->limb[6]);
    z[11] = VADD(z[11], VADD(t0, t0));  z[12] = VADD(z[12], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[5], a->limb[7]);  t1 = VMACHI51(VZERO, a->limb[5], a->limb[7]);
    z[12] = VADD(z[12], VADD(t0, t0));  z[13] = VADD(z[13], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[5], a->limb[8]);  t1 = VMACHI51(VZERO, a->limb[5], a->limb[8]);
    z[13] = VADD(z[13], VADD(t0, t0));  z[14] = VADD(z[14], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[5], a->limb[9]);  t1 = VMACHI51(VZERO, a->limb[5], a->limb[9]);
    z[14] = VADD(z[14], VADD(t0, t0));  z[15] = VADD(z[15], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[5], a->limb[10]);  t1 = VMACHI51(VZERO, a->limb[5], a->limb[10]);
    z[15] = VADD(z[15], VADD(t0, t0));  z[16] = VADD(z[16], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[5], a->limb[11]);  t1 = VMACHI51(VZERO, a->limb[5], a->limb[11]);
    z[16] = VADD(z[16], VADD(t0, t0));  z[17] = VADD(z[17], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[5], a->limb[12]);  t1 = VMACHI51(VZERO, a->limb[5], a->limb[12]);
    z[17] = VADD(z[17], VADD(t0, t0));  z[18] = VADD(z[18], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[5], a->limb[13]);  t1 = VMACHI51(VZERO, a->limb[5], a->limb[13]);
    z[18] = VADD(z[18], VADD(t0, t0));  z[19] = VADD(z[19], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[5], a->limb[14]);  t1 = VMACHI51(VZERO, a->limb[5], a->limb[14]);
    z[19] = VADD(z[19], VADD(t0, t0));  z[20] = VADD(z[20], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[5], a->limb[15]);  t1 = VMACHI51(VZERO, a->limb[5], a->limb[15]);
    z[20] = VADD(z[20], VADD(t0, t0));  z[21] = VADD(z[21], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[5], a->limb[16]);  t1 = VMACHI51(VZERO, a->limb[5], a->limb[16]);
    z[21] = VADD(z[21], VADD(t0, t0));  z[22] = VADD(z[22], VADD(t1, t1));

    z[12] = VMACLO(z[12], a->limb[6], a->limb[6]);  z[13] = VMACHI51(z[13], a->limb[6], a->limb[6]);
    t0 = VMACLO(VZERO, a->limb[6], a->limb[7]);  t1 = VMACHI51(VZERO, a->limb[6], a->limb[7]);
    z[13] = VADD(z[13], VADD(t0, t0));  z[14] = VADD(z[14], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[6], a->limb[8]);  t1 = VMACHI51(VZERO, a->limb[6], a->limb[8]);
    z[14] = VADD(z[14], VADD(t0, t0));  z[15] = VADD(z[15], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[6], a->limb[9]);  t1 = VMACHI51(VZERO, a->limb[6], a->limb[9]);
    z[15] = VADD(z[15], VADD(t0, t0));  z[16] = VADD(z[16], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[6], a->limb[10]);  t1 = VMACHI51(VZERO, a->limb[6], a->limb[10]);
    z[16] = VADD(z[16], VADD(t0, t0));  z[17] = VADD(z[17], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[6], a->limb[11]);  t1 = VMACHI51(VZERO, a->limb[6], a->limb[11]);
    z[17] = VADD(z[17], VADD(t0, t0));  z[18] = VADD(z[18], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[6], a->limb[12]);  t1 = VMACHI51(VZERO, a->limb[6], a->limb[12]);
    z[18] = VADD(z[18], VADD(t0, t0));  z[19] = VADD(z[19], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[6], a->limb[13]);  t1 = VMACHI51(VZERO, a->limb[6], a->limb[13]);
    z[19] = VADD(z[19], VADD(t0, t0));  z[20] = VADD(z[20], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[6], a->limb[14]);  t1 = VMACHI51(VZERO, a->limb[6], a->limb[14]);
    z[20] = VADD(z[20], VADD(t0, t0));  z[21] = VADD(z[21], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[6], a->limb[15]);  t1 = VMACHI51(VZERO, a->limb[6], a->limb[15]);
    z[21] = VADD(z[21], VADD(t0, t0));  z[22] = VADD(z[22], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[6], a->limb[16]);  t1 = VMACHI51(VZERO, a->limb[6], a->limb[16]);
    z[22] = VADD(z[22], VADD(t0, t0));  z[23] = VADD(z[23], VADD(t1, t1));

    z[14] = VMACLO(z[14], a->limb[7], a->limb[7]);  z[15] = VMACHI51(z[15], a->limb[7], a->limb[7]);
    t0 = VMACLO(VZERO, a->limb[7], a->limb[8]);  t1 = VMACHI51(VZERO, a->limb[7], a->limb[8]);
    z[15] = VADD(z[15], VADD(t0, t0));  z[16] = VADD(z[16], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[7], a->limb[9]);  t1 = VMACHI51(VZERO, a->limb[7], a->limb[9]);
    z[16] = VADD(z[16], VADD(t0, t0));  z[17] = VADD(z[17], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[7], a->limb[10]);  t1 = VMACHI51(VZERO, a->limb[7], a->limb[10]);
    z[17] = VADD(z[17], VADD(t0, t0));  z[18] = VADD(z[18], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[7], a->limb[11]);  t1 = VMACHI51(VZERO, a->limb[7], a->limb[11]);
    z[18] = VADD(z[18], VADD(t0, t0));  z[19] = VADD(z[19], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[7], a->limb[12]);  t1 = VMACHI51(VZERO, a->limb[7], a->limb[12]);
    z[19] = VADD(z[19], VADD(t0, t0));  z[20] = VADD(z[20], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[7], a->limb[13]);  t1 = VMACHI51(VZERO, a->limb[7], a->limb[13]);
    z[20] = VADD(z[20], VADD(t0, t0));  z[21] = VADD(z[21], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[7], a->limb[14]);  t1 = VMACHI51(VZERO, a->limb[7], a->limb[14]);
    z[21] = VADD(z[21], VADD(t0, t0));  z[22] = VADD(z[22], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[7], a->limb[15]);  t1 = VMACHI51(VZERO, a->limb[7], a->limb[15]);
    z[22] = VADD(z[22], VADD(t0, t0));  z[23] = VADD(z[23], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[7], a->limb[16]);  t1 = VMACHI51(VZERO, a->limb[7], a->limb[16]);
    z[23] = VADD(z[23], VADD(t0, t0));  z[24] = VADD(z[24], VADD(t1, t1));

    z[16] = VMACLO(z[16], a->limb[8], a->limb[8]);  z[17] = VMACHI51(z[17], a->limb[8], a->limb[8]);
    t0 = VMACLO(VZERO, a->limb[8], a->limb[9]);  t1 = VMACHI51(VZERO, a->limb[8], a->limb[9]);
    z[17] = VADD(z[17], VADD(t0, t0));  z[18] = VADD(z[18], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[8], a->limb[10]);  t1 = VMACHI51(VZERO, a->limb[8], a->limb[10]);
    z[18] = VADD(z[18], VADD(t0, t0));  z[19] = VADD(z[19], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[8], a->limb[11]);  t1 = VMACHI51(VZERO, a->limb[8], a->limb[11]);
    z[19] = VADD(z[19], VADD(t0, t0));  z[20] = VADD(z[20], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[8], a->limb[12]);  t1 = VMACHI51(VZERO, a->limb[8], a->limb[12]);
    z[20] = VADD(z[20], VADD(t0, t0));  z[21] = VADD(z[21], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[8], a->limb[13]);  t1 = VMACHI51(VZERO, a->limb[8], a->limb[13]);
    z[21] = VADD(z[21], VADD(t0, t0));  z[22] = VADD(z[22], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[8], a->limb[14]);  t1 = VMACHI51(VZERO, a->limb[8], a->limb[14]);
    z[22] = VADD(z[22], VADD(t0, t0));  z[23] = VADD(z[23], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[8], a->limb[15]);  t1 = VMACHI51(VZERO, a->limb[8], a->limb[15]);
    z[23] = VADD(z[23], VADD(t0, t0));  z[24] = VADD(z[24], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[8], a->limb[16]);  t1 = VMACHI51(VZERO, a->limb[8], a->limb[16]);
    z[24] = VADD(z[24], VADD(t0, t0));  z[25] = VADD(z[25], VADD(t1, t1));

    z[18] = VMACLO(z[18], a->limb[9], a->limb[9]);  z[19] = VMACHI51(z[19], a->limb[9], a->limb[9]);
    t0 = VMACLO(VZERO, a->limb[9], a->limb[10]);  t1 = VMACHI51(VZERO, a->limb[9], a->limb[10]);
    z[19] = VADD(z[19], VADD(t0, t0));  z[20] = VADD(z[20], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[9], a->limb[11]);  t1 = VMACHI51(VZERO, a->limb[9], a->limb[11]);
    z[20] = VADD(z[20], VADD(t0, t0));  z[21] = VADD(z[21], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[9], a->limb[12]);  t1 = VMACHI51(VZERO, a->limb[9], a->limb[12]);
    z[21] = VADD(z[21], VADD(t0, t0));  z[22] = VADD(z[22], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[9], a->limb[13]);  t1 = VMACHI51(VZERO, a->limb[9], a->limb[13]);
    z[22] = VADD(z[22], VADD(t0, t0));  z[23] = VADD(z[23], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[9], a->limb[14]);  t1 = VMACHI51(VZERO, a->limb[9], a->limb[14]);
    z[23] = VADD(z[23], VADD(t0, t0));  z[24] = VADD(z[24], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[9], a->limb[15]);  t1 = VMACHI51(VZERO, a->limb[9], a->limb[15]);
    z[24] = VADD(z[24], VADD(t0, t0));  z[25] = VADD(z[25], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[9], a->limb[16]);  t1 = VMACHI51(VZERO, a->limb[9], a->limb[16]);
    z[25] = VADD(z[25], VADD(t0, t0));  z[26] = VADD(z[26], VADD(t1, t1));

    z[20] = VMACLO(z[20], a->limb[10], a->limb[10]);  z[21] = VMACHI51(z[21], a->limb[10], a->limb[10]);
    t0 = VMACLO(VZERO, a->limb[10], a->limb[11]);  t1 = VMACHI51(VZERO, a->limb[10], a->limb[11]);
    z[21] = VADD(z[21], VADD(t0, t0));  z[22] = VADD(z[22], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[10], a->limb[12]);  t1 = VMACHI51(VZERO, a->limb[10], a->limb[12]);
    z[22] = VADD(z[22], VADD(t0, t0));  z[23] = VADD(z[23], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[10], a->limb[13]);  t1 = VMACHI51(VZERO, a->limb[10], a->limb[13]);
    z[23] = VADD(z[23], VADD(t0, t0));  z[24] = VADD(z[24], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[10], a->limb[14]);  t1 = VMACHI51(VZERO, a->limb[10], a->limb[14]);
    z[24] = VADD(z[24], VADD(t0, t0));  z[25] = VADD(z[25], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[10], a->limb[15]);  t1 = VMACHI51(VZERO, a->limb[10], a->limb[15]);
    z[25] = VADD(z[25], VADD(t0, t0));  z[26] = VADD(z[26], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[10], a->limb[16]);  t1 = VMACHI51(VZERO, a->limb[10], a->limb[16]);
    z[26] = VADD(z[26], VADD(t0, t0));  z[27] = VADD(z[27], VADD(t1, t1));

    z[22] = VMACLO(z[22], a->limb[11], a->limb[11]);  z[23] = VMACHI51(z[23], a->limb[11], a->limb[11]);
    t0 = VMACLO(VZERO, a->limb[11], a->limb[12]);  t1 = VMACHI51(VZERO, a->limb[11], a->limb[12]);
    z[23] = VADD(z[23], VADD(t0, t0));  z[24] = VADD(z[24], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[11], a->limb[13]);  t1 = VMACHI51(VZERO, a->limb[11], a->limb[13]);
    z[24] = VADD(z[24], VADD(t0, t0));  z[25] = VADD(z[25], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[11], a->limb[14]);  t1 = VMACHI51(VZERO, a->limb[11], a->limb[14]);
    z[25] = VADD(z[25], VADD(t0, t0));  z[26] = VADD(z[26], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[11], a->limb[15]);  t1 = VMACHI51(VZERO, a->limb[11], a->limb[15]);
    z[26] = VADD(z[26], VADD(t0, t0));  z[27] = VADD(z[27], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[11], a->limb[16]);  t1 = VMACHI51(VZERO, a->limb[11], a->limb[16]);
    z[27] = VADD(z[27], VADD(t0, t0));  z[28] = VADD(z[28], VADD(t1, t1));

    z[24] = VMACLO(z[24], a->limb[12], a->limb[12]);  z[25] = VMACHI51(z[25], a->limb[12], a->limb[12]);
    t0 = VMACLO(VZERO, a->limb[12], a->limb[13]);  t1 = VMACHI51(VZERO, a->limb[12], a->limb[13]);
    z[25] = VADD(z[25], VADD(t0, t0));  z[26] = VADD(z[26], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[12], a->limb[14]);  t1 = VMACHI51(VZERO, a->limb[12], a->limb[14]);
    z[26] = VADD(z[26], VADD(t0, t0));  z[27] = VADD(z[27], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[12], a->limb[15]);  t1 = VMACHI51(VZERO, a->limb[12], a->limb[15]);
    z[27] = VADD(z[27], VADD(t0, t0));  z[28] = VADD(z[28], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[12], a->limb[16]);  t1 = VMACHI51(VZERO, a->limb[12], a->limb[16]);
    z[28] = VADD(z[28], VADD(t0, t0));  z[29] = VADD(z[29], VADD(t1, t1));

    z[26] = VMACLO(z[26], a->limb[13], a->limb[13]);  z[27] = VMACHI51(z[27], a->limb[13], a->limb[13]);
    t0 = VMACLO(VZERO, a->limb[13], a->limb[14]);  t1 = VMACHI51(VZERO, a->limb[13], a->limb[14]);
    z[27] = VADD(z[27], VADD(t0, t0));  z[28] = VADD(z[28], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[13], a->limb[15]);  t1 = VMACHI51(VZERO, a->limb[13], a->limb[15]);
    z[28] = VADD(z[28], VADD(t0, t0));  z[29] = VADD(z[29], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[13], a->limb[16]);  t1 = VMACHI51(VZERO, a->limb[13], a->limb[16]);
    z[29] = VADD(z[29], VADD(t0, t0));  z[30] = VADD(z[30], VADD(t1, t1));

    z[28] = VMACLO(z[28], a->limb[14], a->limb[14]);  z[29] = VMACHI51(z[29], a->limb[14], a->limb[14]);
    t0 = VMACLO(VZERO, a->limb[14], a->limb[15]);  t1 = VMACHI51(VZERO, a->limb[14], a->limb[15]);
    z[29] = VADD(z[29], VADD(t0, t0));  z[30] = VADD(z[30], VADD(t1, t1));
    t0 = VMACLO(VZERO, a->limb[14], a->limb[16]);  t1 = VMACHI51(VZERO, a->limb[14], a->limb[16]);
    z[30] = VADD(z[30], VADD(t0, t0));  z[31] = VADD(z[31], VADD(t1, t1));

    z[30] = VMACLO(z[30], a->limb[15], a->limb[15]);  z[31] = VMACHI51(z[31], a->limb[15], a->limb[15]);
    t0 = VMACLO(VZERO, a->limb[15], a->limb[16]);  t1 = VMACHI51(VZERO, a->limb[15], a->limb[16]);
    z[31] = VADD(z[31], VADD(t0, t0));  z[32] = VADD(z[32], VADD(t1, t1));

    z[32] = VMACLO(z[32], a->limb[16], a->limb[16]);  z[33] = VMACHI51(z[33], a->limb[16], a->limb[16]);
}

void
fp8_51_rdc(fp8_51 *r, const __m512i in[FP51_PRODUCT_LIMBS])
{
    __m512i z0, z1, z2, z3, z4;
    __m512i z5, z6, z7, z8, z9;
    __m512i z10, z11, z12, z13, z14;
    __m512i z15, z16, z17, z18, z19;
    __m512i z20, z21, z22, z23, z24;
    __m512i z25, z26, z27, z28, z29;
    __m512i z30, z31, z32, z33, z34;
    __m512i u;
    __m512i h1, h2, h3, h4, h5;
    __m512i h6, h7, h8, h9, h10;
    __m512i h11, h12, h13, h14, h15;
    __m512i h16, h17, h18, h19, h20;
    __m512i h21, h22, h23, h24, h25;
    __m512i h26, h27, h28, h29, h30;
    __m512i h31, h32, h33;
    const __m512i pc0 = VSET1(P51[5] + 1), pc1 = VSET1(P51[6]), pc2 = VSET1(P51[7]);
    const __m512i pc3 = VSET1(P51[8]), pc4 = VSET1(P51[9]), pc5 = VSET1(P51[10]);
    const __m512i pc6 = VSET1(P51[11]), pc7 = VSET1(P51[12]), pc8 = VSET1(P51[13]);
    const __m512i pc9 = VSET1(P51[14]), pc10 = VSET1(P51[15]), pc11 = VSET1(P51[16]);

    z0 = in[0]; z1 = in[1]; z2 = in[2];
    z3 = in[3]; z4 = in[4]; z5 = in[5];
    z6 = in[6]; z7 = in[7]; z8 = in[8];
    z9 = in[9]; z10 = in[10]; z11 = in[11];
    z12 = in[12]; z13 = in[13]; z14 = in[14];
    z15 = in[15]; z16 = in[16]; z17 = in[17];
    z18 = in[18]; z19 = in[19]; z20 = in[20];
    z21 = in[21]; z22 = in[22]; z23 = in[23];
    z24 = in[24]; z25 = in[25]; z26 = in[26];
    z27 = in[27]; z28 = in[28]; z29 = in[29];
    z30 = in[30]; z31 = in[31]; z32 = in[32];
    z33 = in[33]; z34 = in[34];
    h1 = VZERO; h2 = VZERO; h3 = VZERO; h4 = VZERO; h5 = VZERO;
    h6 = VZERO; h7 = VZERO; h8 = VZERO; h9 = VZERO; h10 = VZERO;
    h11 = VZERO; h12 = VZERO; h13 = VZERO; h14 = VZERO; h15 = VZERO;
    h16 = VZERO; h17 = VZERO; h18 = VZERO; h19 = VZERO; h20 = VZERO;
    h21 = VZERO; h22 = VZERO; h23 = VZERO; h24 = VZERO; h25 = VZERO;
    h26 = VZERO; h27 = VZERO; h28 = VZERO; h29 = VZERO; h30 = VZERO;
    h31 = VZERO; h32 = VZERO; h33 = VZERO;

    /* Plain product-domain REDC; callers already fixed signed residues. */
    z1 = VADD(z1, VSRA(z0, FP51_RADIX));  z0 = VAND(z0, FP51_VEC_MASK);
    z2 = VADD(z2, VSRA(z1, FP51_RADIX));  z1 = VAND(z1, FP51_VEC_MASK);
    z3 = VADD(z3, VSRA(z2, FP51_RADIX));  z2 = VAND(z2, FP51_VEC_MASK);
    z4 = VADD(z4, VSRA(z3, FP51_RADIX));  z3 = VAND(z3, FP51_VEC_MASK);
    z5 = VADD(z5, VSRA(z4, FP51_RADIX));  z4 = VAND(z4, FP51_VEC_MASK);
    z6 = VADD(z6, VSRA(z5, FP51_RADIX));  z5 = VAND(z5, FP51_VEC_MASK);
    z7 = VADD(z7, VSRA(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z8 = VADD(z8, VSRA(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z9 = VADD(z9, VSRA(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z10 = VADD(z10, VSRA(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSRA(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSRA(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSRA(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSRA(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSRA(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSRA(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSRA(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);

    u = z0;
    z5 = VMACLO(z5, u, pc0);  h6 = VMACHI(h6, u, pc0);
    z6 = VMACLO(z6, u, pc1);  h7 = VMACHI(h7, u, pc1);
    z7 = VMACLO(z7, u, pc2);  h8 = VMACHI(h8, u, pc2);
    z8 = VMACLO(z8, u, pc3);  h9 = VMACHI(h9, u, pc3);
    z9 = VMACLO(z9, u, pc4);  h10 = VMACHI(h10, u, pc4);
    z10 = VMACLO(z10, u, pc5);  h11 = VMACHI(h11, u, pc5);
    z11 = VMACLO(z11, u, pc6);  h12 = VMACHI(h12, u, pc6);
    z12 = VMACLO(z12, u, pc7);  h13 = VMACHI(h13, u, pc7);
    z13 = VMACLO(z13, u, pc8);  h14 = VMACHI(h14, u, pc8);
    z14 = VMACLO(z14, u, pc9);  h15 = VMACHI(h15, u, pc9);
    z15 = VMACLO(z15, u, pc10);  h16 = VMACHI(h16, u, pc10);
    z16 = VMACLO(z16, u, pc11);  h17 = VMACHI(h17, u, pc11);
    z6 = VADD(z6, VSHR(z5, FP51_RADIX));  z5 = VAND(z5, FP51_VEC_MASK);
    z6 = VADD(z6, VADD(h6, h6));

    u = z1;
    z6 = VMACLO(z6, u, pc0);  h7 = VMACHI(h7, u, pc0);
    z7 = VMACLO(z7, u, pc1);  h8 = VMACHI(h8, u, pc1);
    z8 = VMACLO(z8, u, pc2);  h9 = VMACHI(h9, u, pc2);
    z9 = VMACLO(z9, u, pc3);  h10 = VMACHI(h10, u, pc3);
    z10 = VMACLO(z10, u, pc4);  h11 = VMACHI(h11, u, pc4);
    z11 = VMACLO(z11, u, pc5);  h12 = VMACHI(h12, u, pc5);
    z12 = VMACLO(z12, u, pc6);  h13 = VMACHI(h13, u, pc6);
    z13 = VMACLO(z13, u, pc7);  h14 = VMACHI(h14, u, pc7);
    z14 = VMACLO(z14, u, pc8);  h15 = VMACHI(h15, u, pc8);
    z15 = VMACLO(z15, u, pc9);  h16 = VMACHI(h16, u, pc9);
    z16 = VMACLO(z16, u, pc10);  h17 = VMACHI(h17, u, pc10);
    z17 = VMACLO(z17, u, pc11);  h18 = VMACHI(h18, u, pc11);
    z7 = VADD(z7, VSHR(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z7 = VADD(z7, VADD(h7, h7));

    u = z2;
    z7 = VMACLO(z7, u, pc0);  h8 = VMACHI(h8, u, pc0);
    z8 = VMACLO(z8, u, pc1);  h9 = VMACHI(h9, u, pc1);
    z9 = VMACLO(z9, u, pc2);  h10 = VMACHI(h10, u, pc2);
    z10 = VMACLO(z10, u, pc3);  h11 = VMACHI(h11, u, pc3);
    z11 = VMACLO(z11, u, pc4);  h12 = VMACHI(h12, u, pc4);
    z12 = VMACLO(z12, u, pc5);  h13 = VMACHI(h13, u, pc5);
    z13 = VMACLO(z13, u, pc6);  h14 = VMACHI(h14, u, pc6);
    z14 = VMACLO(z14, u, pc7);  h15 = VMACHI(h15, u, pc7);
    z15 = VMACLO(z15, u, pc8);  h16 = VMACHI(h16, u, pc8);
    z16 = VMACLO(z16, u, pc9);  h17 = VMACHI(h17, u, pc9);
    z17 = VMACLO(z17, u, pc10);  h18 = VMACHI(h18, u, pc10);
    z18 = VMACLO(z18, u, pc11);  h19 = VMACHI(h19, u, pc11);
    z8 = VADD(z8, VSHR(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z8 = VADD(z8, VADD(h8, h8));

    u = z3;
    z8 = VMACLO(z8, u, pc0);  h9 = VMACHI(h9, u, pc0);
    z9 = VMACLO(z9, u, pc1);  h10 = VMACHI(h10, u, pc1);
    z10 = VMACLO(z10, u, pc2);  h11 = VMACHI(h11, u, pc2);
    z11 = VMACLO(z11, u, pc3);  h12 = VMACHI(h12, u, pc3);
    z12 = VMACLO(z12, u, pc4);  h13 = VMACHI(h13, u, pc4);
    z13 = VMACLO(z13, u, pc5);  h14 = VMACHI(h14, u, pc5);
    z14 = VMACLO(z14, u, pc6);  h15 = VMACHI(h15, u, pc6);
    z15 = VMACLO(z15, u, pc7);  h16 = VMACHI(h16, u, pc7);
    z16 = VMACLO(z16, u, pc8);  h17 = VMACHI(h17, u, pc8);
    z17 = VMACLO(z17, u, pc9);  h18 = VMACHI(h18, u, pc9);
    z18 = VMACLO(z18, u, pc10);  h19 = VMACHI(h19, u, pc10);
    z19 = VMACLO(z19, u, pc11);  h20 = VMACHI(h20, u, pc11);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z9 = VADD(z9, VADD(h9, h9));

    u = z4;
    z9 = VMACLO(z9, u, pc0);  h10 = VMACHI(h10, u, pc0);
    z10 = VMACLO(z10, u, pc1);  h11 = VMACHI(h11, u, pc1);
    z11 = VMACLO(z11, u, pc2);  h12 = VMACHI(h12, u, pc2);
    z12 = VMACLO(z12, u, pc3);  h13 = VMACHI(h13, u, pc3);
    z13 = VMACLO(z13, u, pc4);  h14 = VMACHI(h14, u, pc4);
    z14 = VMACLO(z14, u, pc5);  h15 = VMACHI(h15, u, pc5);
    z15 = VMACLO(z15, u, pc6);  h16 = VMACHI(h16, u, pc6);
    z16 = VMACLO(z16, u, pc7);  h17 = VMACHI(h17, u, pc7);
    z17 = VMACLO(z17, u, pc8);  h18 = VMACHI(h18, u, pc8);
    z18 = VMACLO(z18, u, pc9);  h19 = VMACHI(h19, u, pc9);
    z19 = VMACLO(z19, u, pc10);  h20 = VMACHI(h20, u, pc10);
    z20 = VMACLO(z20, u, pc11);  h21 = VMACHI(h21, u, pc11);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z10 = VADD(z10, VADD(h10, h10));

    u = z5;
    z10 = VMACLO(z10, u, pc0);  h11 = VMACHI(h11, u, pc0);
    z11 = VMACLO(z11, u, pc1);  h12 = VMACHI(h12, u, pc1);
    z12 = VMACLO(z12, u, pc2);  h13 = VMACHI(h13, u, pc2);
    z13 = VMACLO(z13, u, pc3);  h14 = VMACHI(h14, u, pc3);
    z14 = VMACLO(z14, u, pc4);  h15 = VMACHI(h15, u, pc4);
    z15 = VMACLO(z15, u, pc5);  h16 = VMACHI(h16, u, pc5);
    z16 = VMACLO(z16, u, pc6);  h17 = VMACHI(h17, u, pc6);
    z17 = VMACLO(z17, u, pc7);  h18 = VMACHI(h18, u, pc7);
    z18 = VMACLO(z18, u, pc8);  h19 = VMACHI(h19, u, pc8);
    z19 = VMACLO(z19, u, pc9);  h20 = VMACHI(h20, u, pc9);
    z20 = VMACLO(z20, u, pc10);  h21 = VMACHI(h21, u, pc10);
    z21 = VMACLO(z21, u, pc11);  h22 = VMACHI(h22, u, pc11);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z11 = VADD(z11, VADD(h11, h11));

    u = z6;
    z11 = VMACLO(z11, u, pc0);  h12 = VMACHI(h12, u, pc0);
    z12 = VMACLO(z12, u, pc1);  h13 = VMACHI(h13, u, pc1);
    z13 = VMACLO(z13, u, pc2);  h14 = VMACHI(h14, u, pc2);
    z14 = VMACLO(z14, u, pc3);  h15 = VMACHI(h15, u, pc3);
    z15 = VMACLO(z15, u, pc4);  h16 = VMACHI(h16, u, pc4);
    z16 = VMACLO(z16, u, pc5);  h17 = VMACHI(h17, u, pc5);
    z17 = VMACLO(z17, u, pc6);  h18 = VMACHI(h18, u, pc6);
    z18 = VMACLO(z18, u, pc7);  h19 = VMACHI(h19, u, pc7);
    z19 = VMACLO(z19, u, pc8);  h20 = VMACHI(h20, u, pc8);
    z20 = VMACLO(z20, u, pc9);  h21 = VMACHI(h21, u, pc9);
    z21 = VMACLO(z21, u, pc10);  h22 = VMACHI(h22, u, pc10);
    z22 = VMACLO(z22, u, pc11);  h23 = VMACHI(h23, u, pc11);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z12 = VADD(z12, VADD(h12, h12));

    u = z7;
    z12 = VMACLO(z12, u, pc0);  h13 = VMACHI(h13, u, pc0);
    z13 = VMACLO(z13, u, pc1);  h14 = VMACHI(h14, u, pc1);
    z14 = VMACLO(z14, u, pc2);  h15 = VMACHI(h15, u, pc2);
    z15 = VMACLO(z15, u, pc3);  h16 = VMACHI(h16, u, pc3);
    z16 = VMACLO(z16, u, pc4);  h17 = VMACHI(h17, u, pc4);
    z17 = VMACLO(z17, u, pc5);  h18 = VMACHI(h18, u, pc5);
    z18 = VMACLO(z18, u, pc6);  h19 = VMACHI(h19, u, pc6);
    z19 = VMACLO(z19, u, pc7);  h20 = VMACHI(h20, u, pc7);
    z20 = VMACLO(z20, u, pc8);  h21 = VMACHI(h21, u, pc8);
    z21 = VMACLO(z21, u, pc9);  h22 = VMACHI(h22, u, pc9);
    z22 = VMACLO(z22, u, pc10);  h23 = VMACHI(h23, u, pc10);
    z23 = VMACLO(z23, u, pc11);  h24 = VMACHI(h24, u, pc11);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z13 = VADD(z13, VADD(h13, h13));

    u = z8;
    z13 = VMACLO(z13, u, pc0);  h14 = VMACHI(h14, u, pc0);
    z14 = VMACLO(z14, u, pc1);  h15 = VMACHI(h15, u, pc1);
    z15 = VMACLO(z15, u, pc2);  h16 = VMACHI(h16, u, pc2);
    z16 = VMACLO(z16, u, pc3);  h17 = VMACHI(h17, u, pc3);
    z17 = VMACLO(z17, u, pc4);  h18 = VMACHI(h18, u, pc4);
    z18 = VMACLO(z18, u, pc5);  h19 = VMACHI(h19, u, pc5);
    z19 = VMACLO(z19, u, pc6);  h20 = VMACHI(h20, u, pc6);
    z20 = VMACLO(z20, u, pc7);  h21 = VMACHI(h21, u, pc7);
    z21 = VMACLO(z21, u, pc8);  h22 = VMACHI(h22, u, pc8);
    z22 = VMACLO(z22, u, pc9);  h23 = VMACHI(h23, u, pc9);
    z23 = VMACLO(z23, u, pc10);  h24 = VMACHI(h24, u, pc10);
    z24 = VMACLO(z24, u, pc11);  h25 = VMACHI(h25, u, pc11);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z14 = VADD(z14, VADD(h14, h14));

    u = z9;
    z14 = VMACLO(z14, u, pc0);  h15 = VMACHI(h15, u, pc0);
    z15 = VMACLO(z15, u, pc1);  h16 = VMACHI(h16, u, pc1);
    z16 = VMACLO(z16, u, pc2);  h17 = VMACHI(h17, u, pc2);
    z17 = VMACLO(z17, u, pc3);  h18 = VMACHI(h18, u, pc3);
    z18 = VMACLO(z18, u, pc4);  h19 = VMACHI(h19, u, pc4);
    z19 = VMACLO(z19, u, pc5);  h20 = VMACHI(h20, u, pc5);
    z20 = VMACLO(z20, u, pc6);  h21 = VMACHI(h21, u, pc6);
    z21 = VMACLO(z21, u, pc7);  h22 = VMACHI(h22, u, pc7);
    z22 = VMACLO(z22, u, pc8);  h23 = VMACHI(h23, u, pc8);
    z23 = VMACLO(z23, u, pc9);  h24 = VMACHI(h24, u, pc9);
    z24 = VMACLO(z24, u, pc10);  h25 = VMACHI(h25, u, pc10);
    z25 = VMACLO(z25, u, pc11);  h26 = VMACHI(h26, u, pc11);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z15 = VADD(z15, VADD(h15, h15));

    u = z10;
    z15 = VMACLO(z15, u, pc0);  h16 = VMACHI(h16, u, pc0);
    z16 = VMACLO(z16, u, pc1);  h17 = VMACHI(h17, u, pc1);
    z17 = VMACLO(z17, u, pc2);  h18 = VMACHI(h18, u, pc2);
    z18 = VMACLO(z18, u, pc3);  h19 = VMACHI(h19, u, pc3);
    z19 = VMACLO(z19, u, pc4);  h20 = VMACHI(h20, u, pc4);
    z20 = VMACLO(z20, u, pc5);  h21 = VMACHI(h21, u, pc5);
    z21 = VMACLO(z21, u, pc6);  h22 = VMACHI(h22, u, pc6);
    z22 = VMACLO(z22, u, pc7);  h23 = VMACHI(h23, u, pc7);
    z23 = VMACLO(z23, u, pc8);  h24 = VMACHI(h24, u, pc8);
    z24 = VMACLO(z24, u, pc9);  h25 = VMACHI(h25, u, pc9);
    z25 = VMACLO(z25, u, pc10);  h26 = VMACHI(h26, u, pc10);
    z26 = VMACLO(z26, u, pc11);  h27 = VMACHI(h27, u, pc11);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z16 = VADD(z16, VADD(h16, h16));

    u = z11;
    z16 = VMACLO(z16, u, pc0);  h17 = VMACHI(h17, u, pc0);
    z17 = VMACLO(z17, u, pc1);  h18 = VMACHI(h18, u, pc1);
    z18 = VMACLO(z18, u, pc2);  h19 = VMACHI(h19, u, pc2);
    z19 = VMACLO(z19, u, pc3);  h20 = VMACHI(h20, u, pc3);
    z20 = VMACLO(z20, u, pc4);  h21 = VMACHI(h21, u, pc4);
    z21 = VMACLO(z21, u, pc5);  h22 = VMACHI(h22, u, pc5);
    z22 = VMACLO(z22, u, pc6);  h23 = VMACHI(h23, u, pc6);
    z23 = VMACLO(z23, u, pc7);  h24 = VMACHI(h24, u, pc7);
    z24 = VMACLO(z24, u, pc8);  h25 = VMACHI(h25, u, pc8);
    z25 = VMACLO(z25, u, pc9);  h26 = VMACHI(h26, u, pc9);
    z26 = VMACLO(z26, u, pc10);  h27 = VMACHI(h27, u, pc10);
    z27 = VMACLO(z27, u, pc11);  h28 = VMACHI(h28, u, pc11);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z17 = VADD(z17, VADD(h17, h17));

    u = z12;
    z17 = VMACLO(z17, u, pc0);  h18 = VMACHI(h18, u, pc0);
    z18 = VMACLO(z18, u, pc1);  h19 = VMACHI(h19, u, pc1);
    z19 = VMACLO(z19, u, pc2);  h20 = VMACHI(h20, u, pc2);
    z20 = VMACLO(z20, u, pc3);  h21 = VMACHI(h21, u, pc3);
    z21 = VMACLO(z21, u, pc4);  h22 = VMACHI(h22, u, pc4);
    z22 = VMACLO(z22, u, pc5);  h23 = VMACHI(h23, u, pc5);
    z23 = VMACLO(z23, u, pc6);  h24 = VMACHI(h24, u, pc6);
    z24 = VMACLO(z24, u, pc7);  h25 = VMACHI(h25, u, pc7);
    z25 = VMACLO(z25, u, pc8);  h26 = VMACHI(h26, u, pc8);
    z26 = VMACLO(z26, u, pc9);  h27 = VMACHI(h27, u, pc9);
    z27 = VMACLO(z27, u, pc10);  h28 = VMACHI(h28, u, pc10);
    z28 = VMACLO(z28, u, pc11);  h29 = VMACHI(h29, u, pc11);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);
    z18 = VADD(z18, VADD(h18, h18));

    u = z13;
    z18 = VMACLO(z18, u, pc0);  h19 = VMACHI(h19, u, pc0);
    z19 = VMACLO(z19, u, pc1);  h20 = VMACHI(h20, u, pc1);
    z20 = VMACLO(z20, u, pc2);  h21 = VMACHI(h21, u, pc2);
    z21 = VMACLO(z21, u, pc3);  h22 = VMACHI(h22, u, pc3);
    z22 = VMACLO(z22, u, pc4);  h23 = VMACHI(h23, u, pc4);
    z23 = VMACLO(z23, u, pc5);  h24 = VMACHI(h24, u, pc5);
    z24 = VMACLO(z24, u, pc6);  h25 = VMACHI(h25, u, pc6);
    z25 = VMACLO(z25, u, pc7);  h26 = VMACHI(h26, u, pc7);
    z26 = VMACLO(z26, u, pc8);  h27 = VMACHI(h27, u, pc8);
    z27 = VMACLO(z27, u, pc9);  h28 = VMACHI(h28, u, pc9);
    z28 = VMACLO(z28, u, pc10);  h29 = VMACHI(h29, u, pc10);
    z29 = VMACLO(z29, u, pc11);  h30 = VMACHI(h30, u, pc11);
    z19 = VADD(z19, VSHR(z18, FP51_RADIX));  z18 = VAND(z18, FP51_VEC_MASK);
    z19 = VADD(z19, VADD(h19, h19));

    u = z14;
    z19 = VMACLO(z19, u, pc0);  h20 = VMACHI(h20, u, pc0);
    z20 = VMACLO(z20, u, pc1);  h21 = VMACHI(h21, u, pc1);
    z21 = VMACLO(z21, u, pc2);  h22 = VMACHI(h22, u, pc2);
    z22 = VMACLO(z22, u, pc3);  h23 = VMACHI(h23, u, pc3);
    z23 = VMACLO(z23, u, pc4);  h24 = VMACHI(h24, u, pc4);
    z24 = VMACLO(z24, u, pc5);  h25 = VMACHI(h25, u, pc5);
    z25 = VMACLO(z25, u, pc6);  h26 = VMACHI(h26, u, pc6);
    z26 = VMACLO(z26, u, pc7);  h27 = VMACHI(h27, u, pc7);
    z27 = VMACLO(z27, u, pc8);  h28 = VMACHI(h28, u, pc8);
    z28 = VMACLO(z28, u, pc9);  h29 = VMACHI(h29, u, pc9);
    z29 = VMACLO(z29, u, pc10);  h30 = VMACHI(h30, u, pc10);
    z30 = VMACLO(z30, u, pc11);  h31 = VMACHI(h31, u, pc11);
    z20 = VADD(z20, VSHR(z19, FP51_RADIX));  z19 = VAND(z19, FP51_VEC_MASK);
    z20 = VADD(z20, VADD(h20, h20));

    u = z15;
    z20 = VMACLO(z20, u, pc0);  h21 = VMACHI(h21, u, pc0);
    z21 = VMACLO(z21, u, pc1);  h22 = VMACHI(h22, u, pc1);
    z22 = VMACLO(z22, u, pc2);  h23 = VMACHI(h23, u, pc2);
    z23 = VMACLO(z23, u, pc3);  h24 = VMACHI(h24, u, pc3);
    z24 = VMACLO(z24, u, pc4);  h25 = VMACHI(h25, u, pc4);
    z25 = VMACLO(z25, u, pc5);  h26 = VMACHI(h26, u, pc5);
    z26 = VMACLO(z26, u, pc6);  h27 = VMACHI(h27, u, pc6);
    z27 = VMACLO(z27, u, pc7);  h28 = VMACHI(h28, u, pc7);
    z28 = VMACLO(z28, u, pc8);  h29 = VMACHI(h29, u, pc8);
    z29 = VMACLO(z29, u, pc9);  h30 = VMACHI(h30, u, pc9);
    z30 = VMACLO(z30, u, pc10);  h31 = VMACHI(h31, u, pc10);
    z31 = VMACLO(z31, u, pc11);  h32 = VMACHI(h32, u, pc11);
    z21 = VADD(z21, VSHR(z20, FP51_RADIX));  z20 = VAND(z20, FP51_VEC_MASK);
    z21 = VADD(z21, VADD(h21, h21));

    u = z16;
    z21 = VMACLO(z21, u, pc0);  h22 = VMACHI(h22, u, pc0);
    z22 = VMACLO(z22, u, pc1);  h23 = VMACHI(h23, u, pc1);
    z23 = VMACLO(z23, u, pc2);  h24 = VMACHI(h24, u, pc2);
    z24 = VMACLO(z24, u, pc3);  h25 = VMACHI(h25, u, pc3);
    z25 = VMACLO(z25, u, pc4);  h26 = VMACHI(h26, u, pc4);
    z26 = VMACLO(z26, u, pc5);  h27 = VMACHI(h27, u, pc5);
    z27 = VMACLO(z27, u, pc6);  h28 = VMACHI(h28, u, pc6);
    z28 = VMACLO(z28, u, pc7);  h29 = VMACHI(h29, u, pc7);
    z29 = VMACLO(z29, u, pc8);  h30 = VMACHI(h30, u, pc8);
    z30 = VMACLO(z30, u, pc9);  h31 = VMACHI(h31, u, pc9);
    z31 = VMACLO(z31, u, pc10);  h32 = VMACHI(h32, u, pc10);
    z32 = VMACLO(z32, u, pc11);  h33 = VMACHI(h33, u, pc11);
    z22 = VADD(z22, VSHR(z21, FP51_RADIX));  z21 = VAND(z21, FP51_VEC_MASK);
    z22 = VADD(z22, VADD(h22, h22));

    z23 = VADD(z23, VSHR(z22, FP51_RADIX));  z22 = VAND(z22, FP51_VEC_MASK);
    z23 = VADD(z23, VADD(h23, h23));
    z24 = VADD(z24, VSHR(z23, FP51_RADIX));  z23 = VAND(z23, FP51_VEC_MASK);
    z24 = VADD(z24, VADD(h24, h24));
    z25 = VADD(z25, VSHR(z24, FP51_RADIX));  z24 = VAND(z24, FP51_VEC_MASK);
    z25 = VADD(z25, VADD(h25, h25));
    z26 = VADD(z26, VSHR(z25, FP51_RADIX));  z25 = VAND(z25, FP51_VEC_MASK);
    z26 = VADD(z26, VADD(h26, h26));
    z27 = VADD(z27, VSHR(z26, FP51_RADIX));  z26 = VAND(z26, FP51_VEC_MASK);
    z27 = VADD(z27, VADD(h27, h27));
    z28 = VADD(z28, VSHR(z27, FP51_RADIX));  z27 = VAND(z27, FP51_VEC_MASK);
    z28 = VADD(z28, VADD(h28, h28));
    z29 = VADD(z29, VSHR(z28, FP51_RADIX));  z28 = VAND(z28, FP51_VEC_MASK);
    z29 = VADD(z29, VADD(h29, h29));
    z30 = VADD(z30, VSHR(z29, FP51_RADIX));  z29 = VAND(z29, FP51_VEC_MASK);
    z30 = VADD(z30, VADD(h30, h30));
    z31 = VADD(z31, VSHR(z30, FP51_RADIX));  z30 = VAND(z30, FP51_VEC_MASK);
    z31 = VADD(z31, VADD(h31, h31));
    z32 = VADD(z32, VSHR(z31, FP51_RADIX));  z31 = VAND(z31, FP51_VEC_MASK);
    z32 = VADD(z32, VADD(h32, h32));
    z33 = VADD(z33, VSHR(z32, FP51_RADIX));  z32 = VAND(z32, FP51_VEC_MASK);
    z33 = VADD(z33, VADD(h33, h33));
    z34 = VADD(z34, VSHR(z33, FP51_RADIX));  z33 = VAND(z33, FP51_VEC_MASK);
    z34 = VAND(z34, FP51_VEC_MASK);

    r->limb[0] = z17;  r->limb[1] = z18;  r->limb[2] = z19;
    r->limb[3] = z20;  r->limb[4] = z21;  r->limb[5] = z22;
    r->limb[6] = z23;  r->limb[7] = z24;  r->limb[8] = z25;
    r->limb[9] = z26;  r->limb[10] = z27;  r->limb[11] = z28;
    r->limb[12] = z29;  r->limb[13] = z30;  r->limb[14] = z31;
    r->limb[15] = z32;  r->limb[16] = z33;
}

void
fp8_51_rdc_signed(fp8_51 *r, const __m512i in[FP51_PRODUCT_LIMBS])
{
    __m512i z[FP51_PRODUCT_LIMBS];

    for (int i = 0; i < FP51_PRODUCT_LIMBS; i++) {
        z[i] = in[i];
    }
    fp8_51_rdcsgn(r, z);
}

void
fp8_51_rdcsgn(fp8_51 *r, __m512i in[FP51_PRODUCT_LIMBS])
{
    __m512i z0, z1, z2, z3, z4;
    __m512i z5, z6, z7, z8, z9;
    __m512i z10, z11, z12, z13, z14;
    __m512i z15, z16, z17, z18, z19;
    __m512i z20, z21, z22, z23, z24;
    __m512i z25, z26, z27, z28, z29;
    __m512i z30, z31, z32, z33, z34;
    __m512i u;
    __m512i smask;
    __m512i h1, h2, h3, h4, h5;
    __m512i h6, h7, h8, h9, h10;
    __m512i h11, h12, h13, h14, h15;
    __m512i h16, h17, h18, h19, h20;
    __m512i h21, h22, h23, h24, h25;
    __m512i h26, h27, h28, h29, h30;
    __m512i h31, h32, h33;
    const __m512i pc0 = VSET1(P51[5] + 1), pc1 = VSET1(P51[6]), pc2 = VSET1(P51[7]);
    const __m512i pc3 = VSET1(P51[8]), pc4 = VSET1(P51[9]), pc5 = VSET1(P51[10]);
    const __m512i pc6 = VSET1(P51[11]), pc7 = VSET1(P51[12]), pc8 = VSET1(P51[13]);
    const __m512i pc9 = VSET1(P51[14]), pc10 = VSET1(P51[15]), pc11 = VSET1(P51[16]);

    z0 = in[0]; z1 = in[1]; z2 = in[2];
    z3 = in[3]; z4 = in[4]; z5 = in[5];
    z6 = in[6]; z7 = in[7]; z8 = in[8];
    z9 = in[9]; z10 = in[10]; z11 = in[11];
    z12 = in[12]; z13 = in[13]; z14 = in[14];
    z15 = in[15]; z16 = in[16]; z17 = in[17];
    z18 = in[18]; z19 = in[19]; z20 = in[20];
    z21 = in[21]; z22 = in[22]; z23 = in[23];
    z24 = in[24]; z25 = in[25]; z26 = in[26];
    z27 = in[27]; z28 = in[28]; z29 = in[29];
    z30 = in[30]; z31 = in[31]; z32 = in[32];
    z33 = in[33]; z34 = in[34];
    h1 = VZERO; h2 = VZERO; h3 = VZERO; h4 = VZERO; h5 = VZERO;
    h6 = VZERO; h7 = VZERO; h8 = VZERO; h9 = VZERO; h10 = VZERO;
    h11 = VZERO; h12 = VZERO; h13 = VZERO; h14 = VZERO; h15 = VZERO;
    h16 = VZERO; h17 = VZERO; h18 = VZERO; h19 = VZERO; h20 = VZERO;
    h21 = VZERO; h22 = VZERO; h23 = VZERO; h24 = VZERO; h25 = VZERO;
    h26 = VZERO; h27 = VZERO; h28 = VZERO; h29 = VZERO; h30 = VZERO;
    h31 = VZERO; h32 = VZERO; h33 = VZERO;

    /* Signed product-domain normalization and pR correction. */
    z1 = VADD(z1, VSRA(z0, FP51_RADIX));  z0 = VAND(z0, FP51_VEC_MASK);
    z2 = VADD(z2, VSRA(z1, FP51_RADIX));  z1 = VAND(z1, FP51_VEC_MASK);
    z3 = VADD(z3, VSRA(z2, FP51_RADIX));  z2 = VAND(z2, FP51_VEC_MASK);
    z4 = VADD(z4, VSRA(z3, FP51_RADIX));  z3 = VAND(z3, FP51_VEC_MASK);
    z5 = VADD(z5, VSRA(z4, FP51_RADIX));  z4 = VAND(z4, FP51_VEC_MASK);
    z6 = VADD(z6, VSRA(z5, FP51_RADIX));  z5 = VAND(z5, FP51_VEC_MASK);
    z7 = VADD(z7, VSRA(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z8 = VADD(z8, VSRA(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z9 = VADD(z9, VSRA(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z10 = VADD(z10, VSRA(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSRA(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSRA(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSRA(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSRA(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSRA(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSRA(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSRA(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSRA(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);
    z19 = VADD(z19, VSRA(z18, FP51_RADIX));  z18 = VAND(z18, FP51_VEC_MASK);
    z20 = VADD(z20, VSRA(z19, FP51_RADIX));  z19 = VAND(z19, FP51_VEC_MASK);
    z21 = VADD(z21, VSRA(z20, FP51_RADIX));  z20 = VAND(z20, FP51_VEC_MASK);
    z22 = VADD(z22, VSRA(z21, FP51_RADIX));  z21 = VAND(z21, FP51_VEC_MASK);
    z23 = VADD(z23, VSRA(z22, FP51_RADIX));  z22 = VAND(z22, FP51_VEC_MASK);
    z24 = VADD(z24, VSRA(z23, FP51_RADIX));  z23 = VAND(z23, FP51_VEC_MASK);
    z25 = VADD(z25, VSRA(z24, FP51_RADIX));  z24 = VAND(z24, FP51_VEC_MASK);
    z26 = VADD(z26, VSRA(z25, FP51_RADIX));  z25 = VAND(z25, FP51_VEC_MASK);
    z27 = VADD(z27, VSRA(z26, FP51_RADIX));  z26 = VAND(z26, FP51_VEC_MASK);
    z28 = VADD(z28, VSRA(z27, FP51_RADIX));  z27 = VAND(z27, FP51_VEC_MASK);
    z29 = VADD(z29, VSRA(z28, FP51_RADIX));  z28 = VAND(z28, FP51_VEC_MASK);
    z30 = VADD(z30, VSRA(z29, FP51_RADIX));  z29 = VAND(z29, FP51_VEC_MASK);
    z31 = VADD(z31, VSRA(z30, FP51_RADIX));  z30 = VAND(z30, FP51_VEC_MASK);
    z32 = VADD(z32, VSRA(z31, FP51_RADIX));  z31 = VAND(z31, FP51_VEC_MASK);
    z33 = VADD(z33, VSRA(z32, FP51_RADIX));  z32 = VAND(z32, FP51_VEC_MASK);
    z34 = VADD(z34, VSRA(z33, FP51_RADIX));  z33 = VAND(z33, FP51_VEC_MASK);
    smask = VSRA(z34, 63);
    z17 = VADD(z17, VAND(VSET1(P51[0]), smask));
    z18 = VADD(z18, VAND(VSET1(P51[1]), smask));
    z19 = VADD(z19, VAND(VSET1(P51[2]), smask));
    z20 = VADD(z20, VAND(VSET1(P51[3]), smask));
    z21 = VADD(z21, VAND(VSET1(P51[4]), smask));
    z22 = VADD(z22, VAND(VSET1(P51[5]), smask));
    z23 = VADD(z23, VAND(VSET1(P51[6]), smask));
    z24 = VADD(z24, VAND(VSET1(P51[7]), smask));
    z25 = VADD(z25, VAND(VSET1(P51[8]), smask));
    z26 = VADD(z26, VAND(VSET1(P51[9]), smask));
    z27 = VADD(z27, VAND(VSET1(P51[10]), smask));
    z28 = VADD(z28, VAND(VSET1(P51[11]), smask));
    z29 = VADD(z29, VAND(VSET1(P51[12]), smask));
    z30 = VADD(z30, VAND(VSET1(P51[13]), smask));
    z31 = VADD(z31, VAND(VSET1(P51[14]), smask));
    z32 = VADD(z32, VAND(VSET1(P51[15]), smask));
    z33 = VADD(z33, VAND(VSET1(P51[16]), smask));

    u = VAND(z0, FP51_VEC_MASK);
    z5 = VMACLO(z5, u, pc0);  h6 = VMACHI(h6, u, pc0);
    z6 = VMACLO(z6, u, pc1);  h7 = VMACHI(h7, u, pc1);
    z7 = VMACLO(z7, u, pc2);  h8 = VMACHI(h8, u, pc2);
    z8 = VMACLO(z8, u, pc3);  h9 = VMACHI(h9, u, pc3);
    z9 = VMACLO(z9, u, pc4);  h10 = VMACHI(h10, u, pc4);
    z10 = VMACLO(z10, u, pc5);  h11 = VMACHI(h11, u, pc5);
    z11 = VMACLO(z11, u, pc6);  h12 = VMACHI(h12, u, pc6);
    z12 = VMACLO(z12, u, pc7);  h13 = VMACHI(h13, u, pc7);
    z13 = VMACLO(z13, u, pc8);  h14 = VMACHI(h14, u, pc8);
    z14 = VMACLO(z14, u, pc9);  h15 = VMACHI(h15, u, pc9);
    z15 = VMACLO(z15, u, pc10);  h16 = VMACHI(h16, u, pc10);
    z16 = VMACLO(z16, u, pc11);  h17 = VMACHI(h17, u, pc11);
    z6 = VADD(z6, VSHR(z5, FP51_RADIX));  z5 = VAND(z5, FP51_VEC_MASK);
    z6 = VADD(z6, VADD(h6, h6));

    u = VAND(z1, FP51_VEC_MASK);
    z6 = VMACLO(z6, u, pc0);  h7 = VMACHI(h7, u, pc0);
    z7 = VMACLO(z7, u, pc1);  h8 = VMACHI(h8, u, pc1);
    z8 = VMACLO(z8, u, pc2);  h9 = VMACHI(h9, u, pc2);
    z9 = VMACLO(z9, u, pc3);  h10 = VMACHI(h10, u, pc3);
    z10 = VMACLO(z10, u, pc4);  h11 = VMACHI(h11, u, pc4);
    z11 = VMACLO(z11, u, pc5);  h12 = VMACHI(h12, u, pc5);
    z12 = VMACLO(z12, u, pc6);  h13 = VMACHI(h13, u, pc6);
    z13 = VMACLO(z13, u, pc7);  h14 = VMACHI(h14, u, pc7);
    z14 = VMACLO(z14, u, pc8);  h15 = VMACHI(h15, u, pc8);
    z15 = VMACLO(z15, u, pc9);  h16 = VMACHI(h16, u, pc9);
    z16 = VMACLO(z16, u, pc10);  h17 = VMACHI(h17, u, pc10);
    z17 = VMACLO(z17, u, pc11);  h18 = VMACHI(h18, u, pc11);
    z7 = VADD(z7, VSHR(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z7 = VADD(z7, VADD(h7, h7));

    u = VAND(z2, FP51_VEC_MASK);
    z7 = VMACLO(z7, u, pc0);  h8 = VMACHI(h8, u, pc0);
    z8 = VMACLO(z8, u, pc1);  h9 = VMACHI(h9, u, pc1);
    z9 = VMACLO(z9, u, pc2);  h10 = VMACHI(h10, u, pc2);
    z10 = VMACLO(z10, u, pc3);  h11 = VMACHI(h11, u, pc3);
    z11 = VMACLO(z11, u, pc4);  h12 = VMACHI(h12, u, pc4);
    z12 = VMACLO(z12, u, pc5);  h13 = VMACHI(h13, u, pc5);
    z13 = VMACLO(z13, u, pc6);  h14 = VMACHI(h14, u, pc6);
    z14 = VMACLO(z14, u, pc7);  h15 = VMACHI(h15, u, pc7);
    z15 = VMACLO(z15, u, pc8);  h16 = VMACHI(h16, u, pc8);
    z16 = VMACLO(z16, u, pc9);  h17 = VMACHI(h17, u, pc9);
    z17 = VMACLO(z17, u, pc10);  h18 = VMACHI(h18, u, pc10);
    z18 = VMACLO(z18, u, pc11);  h19 = VMACHI(h19, u, pc11);
    z8 = VADD(z8, VSHR(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z8 = VADD(z8, VADD(h8, h8));

    u = VAND(z3, FP51_VEC_MASK);
    z8 = VMACLO(z8, u, pc0);  h9 = VMACHI(h9, u, pc0);
    z9 = VMACLO(z9, u, pc1);  h10 = VMACHI(h10, u, pc1);
    z10 = VMACLO(z10, u, pc2);  h11 = VMACHI(h11, u, pc2);
    z11 = VMACLO(z11, u, pc3);  h12 = VMACHI(h12, u, pc3);
    z12 = VMACLO(z12, u, pc4);  h13 = VMACHI(h13, u, pc4);
    z13 = VMACLO(z13, u, pc5);  h14 = VMACHI(h14, u, pc5);
    z14 = VMACLO(z14, u, pc6);  h15 = VMACHI(h15, u, pc6);
    z15 = VMACLO(z15, u, pc7);  h16 = VMACHI(h16, u, pc7);
    z16 = VMACLO(z16, u, pc8);  h17 = VMACHI(h17, u, pc8);
    z17 = VMACLO(z17, u, pc9);  h18 = VMACHI(h18, u, pc9);
    z18 = VMACLO(z18, u, pc10);  h19 = VMACHI(h19, u, pc10);
    z19 = VMACLO(z19, u, pc11);  h20 = VMACHI(h20, u, pc11);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z9 = VADD(z9, VADD(h9, h9));

    u = VAND(z4, FP51_VEC_MASK);
    z9 = VMACLO(z9, u, pc0);  h10 = VMACHI(h10, u, pc0);
    z10 = VMACLO(z10, u, pc1);  h11 = VMACHI(h11, u, pc1);
    z11 = VMACLO(z11, u, pc2);  h12 = VMACHI(h12, u, pc2);
    z12 = VMACLO(z12, u, pc3);  h13 = VMACHI(h13, u, pc3);
    z13 = VMACLO(z13, u, pc4);  h14 = VMACHI(h14, u, pc4);
    z14 = VMACLO(z14, u, pc5);  h15 = VMACHI(h15, u, pc5);
    z15 = VMACLO(z15, u, pc6);  h16 = VMACHI(h16, u, pc6);
    z16 = VMACLO(z16, u, pc7);  h17 = VMACHI(h17, u, pc7);
    z17 = VMACLO(z17, u, pc8);  h18 = VMACHI(h18, u, pc8);
    z18 = VMACLO(z18, u, pc9);  h19 = VMACHI(h19, u, pc9);
    z19 = VMACLO(z19, u, pc10);  h20 = VMACHI(h20, u, pc10);
    z20 = VMACLO(z20, u, pc11);  h21 = VMACHI(h21, u, pc11);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z10 = VADD(z10, VADD(h10, h10));

    u = VAND(z5, FP51_VEC_MASK);
    z10 = VMACLO(z10, u, pc0);  h11 = VMACHI(h11, u, pc0);
    z11 = VMACLO(z11, u, pc1);  h12 = VMACHI(h12, u, pc1);
    z12 = VMACLO(z12, u, pc2);  h13 = VMACHI(h13, u, pc2);
    z13 = VMACLO(z13, u, pc3);  h14 = VMACHI(h14, u, pc3);
    z14 = VMACLO(z14, u, pc4);  h15 = VMACHI(h15, u, pc4);
    z15 = VMACLO(z15, u, pc5);  h16 = VMACHI(h16, u, pc5);
    z16 = VMACLO(z16, u, pc6);  h17 = VMACHI(h17, u, pc6);
    z17 = VMACLO(z17, u, pc7);  h18 = VMACHI(h18, u, pc7);
    z18 = VMACLO(z18, u, pc8);  h19 = VMACHI(h19, u, pc8);
    z19 = VMACLO(z19, u, pc9);  h20 = VMACHI(h20, u, pc9);
    z20 = VMACLO(z20, u, pc10);  h21 = VMACHI(h21, u, pc10);
    z21 = VMACLO(z21, u, pc11);  h22 = VMACHI(h22, u, pc11);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z11 = VADD(z11, VADD(h11, h11));

    u = VAND(z6, FP51_VEC_MASK);
    z11 = VMACLO(z11, u, pc0);  h12 = VMACHI(h12, u, pc0);
    z12 = VMACLO(z12, u, pc1);  h13 = VMACHI(h13, u, pc1);
    z13 = VMACLO(z13, u, pc2);  h14 = VMACHI(h14, u, pc2);
    z14 = VMACLO(z14, u, pc3);  h15 = VMACHI(h15, u, pc3);
    z15 = VMACLO(z15, u, pc4);  h16 = VMACHI(h16, u, pc4);
    z16 = VMACLO(z16, u, pc5);  h17 = VMACHI(h17, u, pc5);
    z17 = VMACLO(z17, u, pc6);  h18 = VMACHI(h18, u, pc6);
    z18 = VMACLO(z18, u, pc7);  h19 = VMACHI(h19, u, pc7);
    z19 = VMACLO(z19, u, pc8);  h20 = VMACHI(h20, u, pc8);
    z20 = VMACLO(z20, u, pc9);  h21 = VMACHI(h21, u, pc9);
    z21 = VMACLO(z21, u, pc10);  h22 = VMACHI(h22, u, pc10);
    z22 = VMACLO(z22, u, pc11);  h23 = VMACHI(h23, u, pc11);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z12 = VADD(z12, VADD(h12, h12));

    u = VAND(z7, FP51_VEC_MASK);
    z12 = VMACLO(z12, u, pc0);  h13 = VMACHI(h13, u, pc0);
    z13 = VMACLO(z13, u, pc1);  h14 = VMACHI(h14, u, pc1);
    z14 = VMACLO(z14, u, pc2);  h15 = VMACHI(h15, u, pc2);
    z15 = VMACLO(z15, u, pc3);  h16 = VMACHI(h16, u, pc3);
    z16 = VMACLO(z16, u, pc4);  h17 = VMACHI(h17, u, pc4);
    z17 = VMACLO(z17, u, pc5);  h18 = VMACHI(h18, u, pc5);
    z18 = VMACLO(z18, u, pc6);  h19 = VMACHI(h19, u, pc6);
    z19 = VMACLO(z19, u, pc7);  h20 = VMACHI(h20, u, pc7);
    z20 = VMACLO(z20, u, pc8);  h21 = VMACHI(h21, u, pc8);
    z21 = VMACLO(z21, u, pc9);  h22 = VMACHI(h22, u, pc9);
    z22 = VMACLO(z22, u, pc10);  h23 = VMACHI(h23, u, pc10);
    z23 = VMACLO(z23, u, pc11);  h24 = VMACHI(h24, u, pc11);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z13 = VADD(z13, VADD(h13, h13));

    u = VAND(z8, FP51_VEC_MASK);
    z13 = VMACLO(z13, u, pc0);  h14 = VMACHI(h14, u, pc0);
    z14 = VMACLO(z14, u, pc1);  h15 = VMACHI(h15, u, pc1);
    z15 = VMACLO(z15, u, pc2);  h16 = VMACHI(h16, u, pc2);
    z16 = VMACLO(z16, u, pc3);  h17 = VMACHI(h17, u, pc3);
    z17 = VMACLO(z17, u, pc4);  h18 = VMACHI(h18, u, pc4);
    z18 = VMACLO(z18, u, pc5);  h19 = VMACHI(h19, u, pc5);
    z19 = VMACLO(z19, u, pc6);  h20 = VMACHI(h20, u, pc6);
    z20 = VMACLO(z20, u, pc7);  h21 = VMACHI(h21, u, pc7);
    z21 = VMACLO(z21, u, pc8);  h22 = VMACHI(h22, u, pc8);
    z22 = VMACLO(z22, u, pc9);  h23 = VMACHI(h23, u, pc9);
    z23 = VMACLO(z23, u, pc10);  h24 = VMACHI(h24, u, pc10);
    z24 = VMACLO(z24, u, pc11);  h25 = VMACHI(h25, u, pc11);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z14 = VADD(z14, VADD(h14, h14));

    u = VAND(z9, FP51_VEC_MASK);
    z14 = VMACLO(z14, u, pc0);  h15 = VMACHI(h15, u, pc0);
    z15 = VMACLO(z15, u, pc1);  h16 = VMACHI(h16, u, pc1);
    z16 = VMACLO(z16, u, pc2);  h17 = VMACHI(h17, u, pc2);
    z17 = VMACLO(z17, u, pc3);  h18 = VMACHI(h18, u, pc3);
    z18 = VMACLO(z18, u, pc4);  h19 = VMACHI(h19, u, pc4);
    z19 = VMACLO(z19, u, pc5);  h20 = VMACHI(h20, u, pc5);
    z20 = VMACLO(z20, u, pc6);  h21 = VMACHI(h21, u, pc6);
    z21 = VMACLO(z21, u, pc7);  h22 = VMACHI(h22, u, pc7);
    z22 = VMACLO(z22, u, pc8);  h23 = VMACHI(h23, u, pc8);
    z23 = VMACLO(z23, u, pc9);  h24 = VMACHI(h24, u, pc9);
    z24 = VMACLO(z24, u, pc10);  h25 = VMACHI(h25, u, pc10);
    z25 = VMACLO(z25, u, pc11);  h26 = VMACHI(h26, u, pc11);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z15 = VADD(z15, VADD(h15, h15));

    u = VAND(z10, FP51_VEC_MASK);
    z15 = VMACLO(z15, u, pc0);  h16 = VMACHI(h16, u, pc0);
    z16 = VMACLO(z16, u, pc1);  h17 = VMACHI(h17, u, pc1);
    z17 = VMACLO(z17, u, pc2);  h18 = VMACHI(h18, u, pc2);
    z18 = VMACLO(z18, u, pc3);  h19 = VMACHI(h19, u, pc3);
    z19 = VMACLO(z19, u, pc4);  h20 = VMACHI(h20, u, pc4);
    z20 = VMACLO(z20, u, pc5);  h21 = VMACHI(h21, u, pc5);
    z21 = VMACLO(z21, u, pc6);  h22 = VMACHI(h22, u, pc6);
    z22 = VMACLO(z22, u, pc7);  h23 = VMACHI(h23, u, pc7);
    z23 = VMACLO(z23, u, pc8);  h24 = VMACHI(h24, u, pc8);
    z24 = VMACLO(z24, u, pc9);  h25 = VMACHI(h25, u, pc9);
    z25 = VMACLO(z25, u, pc10);  h26 = VMACHI(h26, u, pc10);
    z26 = VMACLO(z26, u, pc11);  h27 = VMACHI(h27, u, pc11);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z16 = VADD(z16, VADD(h16, h16));

    u = VAND(z11, FP51_VEC_MASK);
    z16 = VMACLO(z16, u, pc0);  h17 = VMACHI(h17, u, pc0);
    z17 = VMACLO(z17, u, pc1);  h18 = VMACHI(h18, u, pc1);
    z18 = VMACLO(z18, u, pc2);  h19 = VMACHI(h19, u, pc2);
    z19 = VMACLO(z19, u, pc3);  h20 = VMACHI(h20, u, pc3);
    z20 = VMACLO(z20, u, pc4);  h21 = VMACHI(h21, u, pc4);
    z21 = VMACLO(z21, u, pc5);  h22 = VMACHI(h22, u, pc5);
    z22 = VMACLO(z22, u, pc6);  h23 = VMACHI(h23, u, pc6);
    z23 = VMACLO(z23, u, pc7);  h24 = VMACHI(h24, u, pc7);
    z24 = VMACLO(z24, u, pc8);  h25 = VMACHI(h25, u, pc8);
    z25 = VMACLO(z25, u, pc9);  h26 = VMACHI(h26, u, pc9);
    z26 = VMACLO(z26, u, pc10);  h27 = VMACHI(h27, u, pc10);
    z27 = VMACLO(z27, u, pc11);  h28 = VMACHI(h28, u, pc11);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z17 = VADD(z17, VADD(h17, h17));

    u = VAND(z12, FP51_VEC_MASK);
    z17 = VMACLO(z17, u, pc0);  h18 = VMACHI(h18, u, pc0);
    z18 = VMACLO(z18, u, pc1);  h19 = VMACHI(h19, u, pc1);
    z19 = VMACLO(z19, u, pc2);  h20 = VMACHI(h20, u, pc2);
    z20 = VMACLO(z20, u, pc3);  h21 = VMACHI(h21, u, pc3);
    z21 = VMACLO(z21, u, pc4);  h22 = VMACHI(h22, u, pc4);
    z22 = VMACLO(z22, u, pc5);  h23 = VMACHI(h23, u, pc5);
    z23 = VMACLO(z23, u, pc6);  h24 = VMACHI(h24, u, pc6);
    z24 = VMACLO(z24, u, pc7);  h25 = VMACHI(h25, u, pc7);
    z25 = VMACLO(z25, u, pc8);  h26 = VMACHI(h26, u, pc8);
    z26 = VMACLO(z26, u, pc9);  h27 = VMACHI(h27, u, pc9);
    z27 = VMACLO(z27, u, pc10);  h28 = VMACHI(h28, u, pc10);
    z28 = VMACLO(z28, u, pc11);  h29 = VMACHI(h29, u, pc11);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);
    z18 = VADD(z18, VADD(h18, h18));

    u = VAND(z13, FP51_VEC_MASK);
    z18 = VMACLO(z18, u, pc0);  h19 = VMACHI(h19, u, pc0);
    z19 = VMACLO(z19, u, pc1);  h20 = VMACHI(h20, u, pc1);
    z20 = VMACLO(z20, u, pc2);  h21 = VMACHI(h21, u, pc2);
    z21 = VMACLO(z21, u, pc3);  h22 = VMACHI(h22, u, pc3);
    z22 = VMACLO(z22, u, pc4);  h23 = VMACHI(h23, u, pc4);
    z23 = VMACLO(z23, u, pc5);  h24 = VMACHI(h24, u, pc5);
    z24 = VMACLO(z24, u, pc6);  h25 = VMACHI(h25, u, pc6);
    z25 = VMACLO(z25, u, pc7);  h26 = VMACHI(h26, u, pc7);
    z26 = VMACLO(z26, u, pc8);  h27 = VMACHI(h27, u, pc8);
    z27 = VMACLO(z27, u, pc9);  h28 = VMACHI(h28, u, pc9);
    z28 = VMACLO(z28, u, pc10);  h29 = VMACHI(h29, u, pc10);
    z29 = VMACLO(z29, u, pc11);  h30 = VMACHI(h30, u, pc11);
    z19 = VADD(z19, VSHR(z18, FP51_RADIX));  z18 = VAND(z18, FP51_VEC_MASK);
    z19 = VADD(z19, VADD(h19, h19));

    u = VAND(z14, FP51_VEC_MASK);
    z19 = VMACLO(z19, u, pc0);  h20 = VMACHI(h20, u, pc0);
    z20 = VMACLO(z20, u, pc1);  h21 = VMACHI(h21, u, pc1);
    z21 = VMACLO(z21, u, pc2);  h22 = VMACHI(h22, u, pc2);
    z22 = VMACLO(z22, u, pc3);  h23 = VMACHI(h23, u, pc3);
    z23 = VMACLO(z23, u, pc4);  h24 = VMACHI(h24, u, pc4);
    z24 = VMACLO(z24, u, pc5);  h25 = VMACHI(h25, u, pc5);
    z25 = VMACLO(z25, u, pc6);  h26 = VMACHI(h26, u, pc6);
    z26 = VMACLO(z26, u, pc7);  h27 = VMACHI(h27, u, pc7);
    z27 = VMACLO(z27, u, pc8);  h28 = VMACHI(h28, u, pc8);
    z28 = VMACLO(z28, u, pc9);  h29 = VMACHI(h29, u, pc9);
    z29 = VMACLO(z29, u, pc10);  h30 = VMACHI(h30, u, pc10);
    z30 = VMACLO(z30, u, pc11);  h31 = VMACHI(h31, u, pc11);
    z20 = VADD(z20, VSHR(z19, FP51_RADIX));  z19 = VAND(z19, FP51_VEC_MASK);
    z20 = VADD(z20, VADD(h20, h20));

    u = VAND(z15, FP51_VEC_MASK);
    z20 = VMACLO(z20, u, pc0);  h21 = VMACHI(h21, u, pc0);
    z21 = VMACLO(z21, u, pc1);  h22 = VMACHI(h22, u, pc1);
    z22 = VMACLO(z22, u, pc2);  h23 = VMACHI(h23, u, pc2);
    z23 = VMACLO(z23, u, pc3);  h24 = VMACHI(h24, u, pc3);
    z24 = VMACLO(z24, u, pc4);  h25 = VMACHI(h25, u, pc4);
    z25 = VMACLO(z25, u, pc5);  h26 = VMACHI(h26, u, pc5);
    z26 = VMACLO(z26, u, pc6);  h27 = VMACHI(h27, u, pc6);
    z27 = VMACLO(z27, u, pc7);  h28 = VMACHI(h28, u, pc7);
    z28 = VMACLO(z28, u, pc8);  h29 = VMACHI(h29, u, pc8);
    z29 = VMACLO(z29, u, pc9);  h30 = VMACHI(h30, u, pc9);
    z30 = VMACLO(z30, u, pc10);  h31 = VMACHI(h31, u, pc10);
    z31 = VMACLO(z31, u, pc11);  h32 = VMACHI(h32, u, pc11);
    z21 = VADD(z21, VSHR(z20, FP51_RADIX));  z20 = VAND(z20, FP51_VEC_MASK);
    z21 = VADD(z21, VADD(h21, h21));

    u = VAND(z16, FP51_VEC_MASK);
    z21 = VMACLO(z21, u, pc0);  h22 = VMACHI(h22, u, pc0);
    z22 = VMACLO(z22, u, pc1);  h23 = VMACHI(h23, u, pc1);
    z23 = VMACLO(z23, u, pc2);  h24 = VMACHI(h24, u, pc2);
    z24 = VMACLO(z24, u, pc3);  h25 = VMACHI(h25, u, pc3);
    z25 = VMACLO(z25, u, pc4);  h26 = VMACHI(h26, u, pc4);
    z26 = VMACLO(z26, u, pc5);  h27 = VMACHI(h27, u, pc5);
    z27 = VMACLO(z27, u, pc6);  h28 = VMACHI(h28, u, pc6);
    z28 = VMACLO(z28, u, pc7);  h29 = VMACHI(h29, u, pc7);
    z29 = VMACLO(z29, u, pc8);  h30 = VMACHI(h30, u, pc8);
    z30 = VMACLO(z30, u, pc9);  h31 = VMACHI(h31, u, pc9);
    z31 = VMACLO(z31, u, pc10);  h32 = VMACHI(h32, u, pc10);
    z32 = VMACLO(z32, u, pc11);  h33 = VMACHI(h33, u, pc11);
    z22 = VADD(z22, VSHR(z21, FP51_RADIX));  z21 = VAND(z21, FP51_VEC_MASK);
    z22 = VADD(z22, VADD(h22, h22));

    z23 = VADD(z23, VSHR(z22, FP51_RADIX));  z22 = VAND(z22, FP51_VEC_MASK);
    z23 = VADD(z23, VADD(h23, h23));
    z24 = VADD(z24, VSHR(z23, FP51_RADIX));  z23 = VAND(z23, FP51_VEC_MASK);
    z24 = VADD(z24, VADD(h24, h24));
    z25 = VADD(z25, VSHR(z24, FP51_RADIX));  z24 = VAND(z24, FP51_VEC_MASK);
    z25 = VADD(z25, VADD(h25, h25));
    z26 = VADD(z26, VSHR(z25, FP51_RADIX));  z25 = VAND(z25, FP51_VEC_MASK);
    z26 = VADD(z26, VADD(h26, h26));
    z27 = VADD(z27, VSHR(z26, FP51_RADIX));  z26 = VAND(z26, FP51_VEC_MASK);
    z27 = VADD(z27, VADD(h27, h27));
    z28 = VADD(z28, VSHR(z27, FP51_RADIX));  z27 = VAND(z27, FP51_VEC_MASK);
    z28 = VADD(z28, VADD(h28, h28));
    z29 = VADD(z29, VSHR(z28, FP51_RADIX));  z28 = VAND(z28, FP51_VEC_MASK);
    z29 = VADD(z29, VADD(h29, h29));
    z30 = VADD(z30, VSHR(z29, FP51_RADIX));  z29 = VAND(z29, FP51_VEC_MASK);
    z30 = VADD(z30, VADD(h30, h30));
    z31 = VADD(z31, VSHR(z30, FP51_RADIX));  z30 = VAND(z30, FP51_VEC_MASK);
    z31 = VADD(z31, VADD(h31, h31));
    z32 = VADD(z32, VSHR(z31, FP51_RADIX));  z31 = VAND(z31, FP51_VEC_MASK);
    z32 = VADD(z32, VADD(h32, h32));
    z33 = VADD(z33, VSHR(z32, FP51_RADIX));  z32 = VAND(z32, FP51_VEC_MASK);
    z33 = VADD(z33, VADD(h33, h33));
    z34 = VADD(z34, VSHR(z33, FP51_RADIX));  z33 = VAND(z33, FP51_VEC_MASK);
    z34 = VAND(z34, FP51_VEC_MASK);

    r->limb[0] = z17;  r->limb[1] = z18;  r->limb[2] = z19;
    r->limb[3] = z20;  r->limb[4] = z21;  r->limb[5] = z22;
    r->limb[6] = z23;  r->limb[7] = z24;  r->limb[8] = z25;
    r->limb[9] = z26;  r->limb[10] = z27;  r->limb[11] = z28;
    r->limb[12] = z29;  r->limb[13] = z30;  r->limb[14] = z31;
    r->limb[15] = z32;  r->limb[16] = z33;
}

void
fp8_51_sqr(fp8_51 *r, const fp8_51 *a)
{
    fp8_51_mul(r, a, a);
}

void
fp4_51_load(fp4_51 *r, const uint64_t scalar[FP51_LIMBS])
{
    fp51_t lane[4];

    for (int i = 0; i < 4; i++) {
        memcpy(lane[i], scalar, sizeof(fp51_t));
    }
    fp4_51_pack(r, lane);
}

void
fp4_51_pack(fp4_51 *r, const fp51_t arr[4])
{
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        const int hi = i + FP51_PACKED_WORDS;

        r->zmm[i] = VSET((hi < FP51_LIMBS) ? (long long)(arr[3][hi] & FP51_MASK) : 0,
                         (long long)(arr[3][i] & FP51_MASK),
                         (hi < FP51_LIMBS) ? (long long)(arr[2][hi] & FP51_MASK) : 0,
                         (long long)(arr[2][i] & FP51_MASK),
                         (hi < FP51_LIMBS) ? (long long)(arr[1][hi] & FP51_MASK) : 0,
                         (long long)(arr[1][i] & FP51_MASK),
                         (hi < FP51_LIMBS) ? (long long)(arr[0][hi] & FP51_MASK) : 0,
                         (long long)(arr[0][i] & FP51_MASK));
    }
}

void
fp4_51_unpack(fp51_t arr[4], const fp4_51 *a)
{
    uint64_t lane[8];

    memset(arr, 0, 4 * sizeof(fp51_t));
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        const int hi = i + FP51_PACKED_WORDS;

        _mm512_storeu_si512((void *)lane, a->zmm[i]);
        for (int j = 0; j < 4; j++) {
            arr[j][i] = lane[2 * j] & FP51_MASK;
            if (hi < FP51_LIMBS) {
                arr[j][hi] = lane[2 * j + 1] & FP51_MASK;
            }
        }
    }
}

void
fp4_51_product_raw(__m512i z[FP51_PRODUCT_LIMBS],
                  __m512i h[FP51_PRODUCT_HIGH_LIMBS],
                  const fp4_51 *a, const fp4_51 *b)
{
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i a0, a1, a2, a3, a4, a5, a6, a7;
    __m512i a8, a9, a10, a11, a12, a13, a14, a15;
    __m512i a16;
    __m512i b0, b1, b2, b3, b4, b5, b6, b7;
    __m512i b8, b9, b10, b11, b12, b13, b14, b15;
    __m512i b16;
    __m512i z0 = VZERO, z1 = VZERO, z2 = VZERO, z3 = VZERO, z4 = VZERO;
    __m512i z5 = VZERO, z6 = VZERO, z7 = VZERO, z8 = VZERO, z9 = VZERO;
    __m512i z10 = VZERO, z11 = VZERO, z12 = VZERO, z13 = VZERO, z14 = VZERO;
    __m512i z15 = VZERO, z16 = VZERO, z17 = VZERO, z18 = VZERO, z19 = VZERO;
    __m512i z20 = VZERO, z21 = VZERO, z22 = VZERO, z23 = VZERO, z24 = VZERO;
    __m512i z25 = VZERO, z26 = VZERO, z27 = VZERO, z28 = VZERO, z29 = VZERO;
    __m512i z30 = VZERO, z31 = VZERO, z32 = VZERO, z33 = VZERO, z34 = VZERO;
    __m512i h0 = VZERO, h1 = VZERO, h2 = VZERO, h3 = VZERO, h4 = VZERO;
    __m512i h5 = VZERO, h6 = VZERO, h7 = VZERO, h8 = VZERO, h9 = VZERO;
    __m512i h10 = VZERO, h11 = VZERO, h12 = VZERO, h13 = VZERO, h14 = VZERO;
    __m512i h15 = VZERO, h16 = VZERO, h17 = VZERO, h18 = VZERO, h19 = VZERO;
    __m512i h20 = VZERO, h21 = VZERO, h22 = VZERO, h23 = VZERO, h24 = VZERO;
    __m512i h25 = VZERO, h26 = VZERO, h27 = VZERO, h28 = VZERO, h29 = VZERO;
    __m512i h30 = VZERO, h31 = VZERO, h32 = VZERO;

    a0 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[0]); a0 = VOR(a0, VPERMV(pair_idx, a0));
    a1 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[1]); a1 = VOR(a1, VPERMV(pair_idx, a1));
    a2 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[2]); a2 = VOR(a2, VPERMV(pair_idx, a2));
    a3 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[3]); a3 = VOR(a3, VPERMV(pair_idx, a3));
    a4 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[4]); a4 = VOR(a4, VPERMV(pair_idx, a4));
    a5 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[5]); a5 = VOR(a5, VPERMV(pair_idx, a5));
    a6 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[6]); a6 = VOR(a6, VPERMV(pair_idx, a6));
    a7 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[7]); a7 = VOR(a7, VPERMV(pair_idx, a7));
    a8 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[8]); a8 = VOR(a8, VPERMV(pair_idx, a8));
    a9 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[0]); a9 = VOR(a9, VPERMV(pair_idx, a9));
    a10 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[1]); a10 = VOR(a10, VPERMV(pair_idx, a10));
    a11 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[2]); a11 = VOR(a11, VPERMV(pair_idx, a11));
    a12 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[3]); a12 = VOR(a12, VPERMV(pair_idx, a12));
    a13 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[4]); a13 = VOR(a13, VPERMV(pair_idx, a13));
    a14 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[5]); a14 = VOR(a14, VPERMV(pair_idx, a14));
    a15 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[6]); a15 = VOR(a15, VPERMV(pair_idx, a15));
    a16 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[7]); a16 = VOR(a16, VPERMV(pair_idx, a16));

    b0 = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[0]); b0 = VOR(b0, VPERMV(pair_idx, b0));
    b1 = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[1]); b1 = VOR(b1, VPERMV(pair_idx, b1));
    b2 = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[2]); b2 = VOR(b2, VPERMV(pair_idx, b2));
    b3 = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[3]); b3 = VOR(b3, VPERMV(pair_idx, b3));
    b4 = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[4]); b4 = VOR(b4, VPERMV(pair_idx, b4));
    b5 = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[5]); b5 = VOR(b5, VPERMV(pair_idx, b5));
    b6 = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[6]); b6 = VOR(b6, VPERMV(pair_idx, b6));
    b7 = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[7]); b7 = VOR(b7, VPERMV(pair_idx, b7));
    b8 = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[8]); b8 = VOR(b8, VPERMV(pair_idx, b8));
    b9 = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[0]); b9 = VOR(b9, VPERMV(pair_idx, b9));
    b10 = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[1]); b10 = VOR(b10, VPERMV(pair_idx, b10));
    b11 = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[2]); b11 = VOR(b11, VPERMV(pair_idx, b11));
    b12 = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[3]); b12 = VOR(b12, VPERMV(pair_idx, b12));
    b13 = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[4]); b13 = VOR(b13, VPERMV(pair_idx, b13));
    b14 = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[5]); b14 = VOR(b14, VPERMV(pair_idx, b14));
    b15 = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[6]); b15 = VOR(b15, VPERMV(pair_idx, b15));
    b16 = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[7]); b16 = VOR(b16, VPERMV(pair_idx, b16));

    /* Schoolbook product in the unpacked 4-lane limb view. */

    z0 = VMACLO(z0, a0, b0);  h0 = VMACHI51(h0, a0, b0);

    z1 = VMACLO(z1, a0, b1);  h1 = VMACHI51(h1, a0, b1);
    z1 = VMACLO(z1, a1, b0);  h1 = VMACHI51(h1, a1, b0);

    z2 = VMACLO(z2, a0, b2);  h2 = VMACHI51(h2, a0, b2);
    z2 = VMACLO(z2, a1, b1);  h2 = VMACHI51(h2, a1, b1);
    z2 = VMACLO(z2, a2, b0);  h2 = VMACHI51(h2, a2, b0);

    z3 = VMACLO(z3, a0, b3);  h3 = VMACHI51(h3, a0, b3);
    z3 = VMACLO(z3, a1, b2);  h3 = VMACHI51(h3, a1, b2);
    z3 = VMACLO(z3, a2, b1);  h3 = VMACHI51(h3, a2, b1);
    z3 = VMACLO(z3, a3, b0);  h3 = VMACHI51(h3, a3, b0);

    z4 = VMACLO(z4, a0, b4);  h4 = VMACHI51(h4, a0, b4);
    z4 = VMACLO(z4, a1, b3);  h4 = VMACHI51(h4, a1, b3);
    z4 = VMACLO(z4, a2, b2);  h4 = VMACHI51(h4, a2, b2);
    z4 = VMACLO(z4, a3, b1);  h4 = VMACHI51(h4, a3, b1);
    z4 = VMACLO(z4, a4, b0);  h4 = VMACHI51(h4, a4, b0);

    z5 = VMACLO(z5, a0, b5);  h5 = VMACHI51(h5, a0, b5);
    z5 = VMACLO(z5, a1, b4);  h5 = VMACHI51(h5, a1, b4);
    z5 = VMACLO(z5, a2, b3);  h5 = VMACHI51(h5, a2, b3);
    z5 = VMACLO(z5, a3, b2);  h5 = VMACHI51(h5, a3, b2);
    z5 = VMACLO(z5, a4, b1);  h5 = VMACHI51(h5, a4, b1);
    z5 = VMACLO(z5, a5, b0);  h5 = VMACHI51(h5, a5, b0);

    z6 = VMACLO(z6, a0, b6);  h6 = VMACHI51(h6, a0, b6);
    z6 = VMACLO(z6, a1, b5);  h6 = VMACHI51(h6, a1, b5);
    z6 = VMACLO(z6, a2, b4);  h6 = VMACHI51(h6, a2, b4);
    z6 = VMACLO(z6, a3, b3);  h6 = VMACHI51(h6, a3, b3);
    z6 = VMACLO(z6, a4, b2);  h6 = VMACHI51(h6, a4, b2);
    z6 = VMACLO(z6, a5, b1);  h6 = VMACHI51(h6, a5, b1);
    z6 = VMACLO(z6, a6, b0);  h6 = VMACHI51(h6, a6, b0);

    z7 = VMACLO(z7, a0, b7);  h7 = VMACHI51(h7, a0, b7);
    z7 = VMACLO(z7, a1, b6);  h7 = VMACHI51(h7, a1, b6);
    z7 = VMACLO(z7, a2, b5);  h7 = VMACHI51(h7, a2, b5);
    z7 = VMACLO(z7, a3, b4);  h7 = VMACHI51(h7, a3, b4);
    z7 = VMACLO(z7, a4, b3);  h7 = VMACHI51(h7, a4, b3);
    z7 = VMACLO(z7, a5, b2);  h7 = VMACHI51(h7, a5, b2);
    z7 = VMACLO(z7, a6, b1);  h7 = VMACHI51(h7, a6, b1);
    z7 = VMACLO(z7, a7, b0);  h7 = VMACHI51(h7, a7, b0);

    z8 = VMACLO(z8, a0, b8);  h8 = VMACHI51(h8, a0, b8);
    z8 = VMACLO(z8, a1, b7);  h8 = VMACHI51(h8, a1, b7);
    z8 = VMACLO(z8, a2, b6);  h8 = VMACHI51(h8, a2, b6);
    z8 = VMACLO(z8, a3, b5);  h8 = VMACHI51(h8, a3, b5);
    z8 = VMACLO(z8, a4, b4);  h8 = VMACHI51(h8, a4, b4);
    z8 = VMACLO(z8, a5, b3);  h8 = VMACHI51(h8, a5, b3);
    z8 = VMACLO(z8, a6, b2);  h8 = VMACHI51(h8, a6, b2);
    z8 = VMACLO(z8, a7, b1);  h8 = VMACHI51(h8, a7, b1);
    z8 = VMACLO(z8, a8, b0);  h8 = VMACHI51(h8, a8, b0);

    z9 = VMACLO(z9, a0, b9);  h9 = VMACHI51(h9, a0, b9);
    z9 = VMACLO(z9, a1, b8);  h9 = VMACHI51(h9, a1, b8);
    z9 = VMACLO(z9, a2, b7);  h9 = VMACHI51(h9, a2, b7);
    z9 = VMACLO(z9, a3, b6);  h9 = VMACHI51(h9, a3, b6);
    z9 = VMACLO(z9, a4, b5);  h9 = VMACHI51(h9, a4, b5);
    z9 = VMACLO(z9, a5, b4);  h9 = VMACHI51(h9, a5, b4);
    z9 = VMACLO(z9, a6, b3);  h9 = VMACHI51(h9, a6, b3);
    z9 = VMACLO(z9, a7, b2);  h9 = VMACHI51(h9, a7, b2);
    z9 = VMACLO(z9, a8, b1);  h9 = VMACHI51(h9, a8, b1);
    z9 = VMACLO(z9, a9, b0);  h9 = VMACHI51(h9, a9, b0);

    z10 = VMACLO(z10, a0, b10);  h10 = VMACHI51(h10, a0, b10);
    z10 = VMACLO(z10, a1, b9);  h10 = VMACHI51(h10, a1, b9);
    z10 = VMACLO(z10, a2, b8);  h10 = VMACHI51(h10, a2, b8);
    z10 = VMACLO(z10, a3, b7);  h10 = VMACHI51(h10, a3, b7);
    z10 = VMACLO(z10, a4, b6);  h10 = VMACHI51(h10, a4, b6);
    z10 = VMACLO(z10, a5, b5);  h10 = VMACHI51(h10, a5, b5);
    z10 = VMACLO(z10, a6, b4);  h10 = VMACHI51(h10, a6, b4);
    z10 = VMACLO(z10, a7, b3);  h10 = VMACHI51(h10, a7, b3);
    z10 = VMACLO(z10, a8, b2);  h10 = VMACHI51(h10, a8, b2);
    z10 = VMACLO(z10, a9, b1);  h10 = VMACHI51(h10, a9, b1);
    z10 = VMACLO(z10, a10, b0);  h10 = VMACHI51(h10, a10, b0);

    z11 = VMACLO(z11, a0, b11);  h11 = VMACHI51(h11, a0, b11);
    z11 = VMACLO(z11, a1, b10);  h11 = VMACHI51(h11, a1, b10);
    z11 = VMACLO(z11, a2, b9);  h11 = VMACHI51(h11, a2, b9);
    z11 = VMACLO(z11, a3, b8);  h11 = VMACHI51(h11, a3, b8);
    z11 = VMACLO(z11, a4, b7);  h11 = VMACHI51(h11, a4, b7);
    z11 = VMACLO(z11, a5, b6);  h11 = VMACHI51(h11, a5, b6);
    z11 = VMACLO(z11, a6, b5);  h11 = VMACHI51(h11, a6, b5);
    z11 = VMACLO(z11, a7, b4);  h11 = VMACHI51(h11, a7, b4);
    z11 = VMACLO(z11, a8, b3);  h11 = VMACHI51(h11, a8, b3);
    z11 = VMACLO(z11, a9, b2);  h11 = VMACHI51(h11, a9, b2);
    z11 = VMACLO(z11, a10, b1);  h11 = VMACHI51(h11, a10, b1);
    z11 = VMACLO(z11, a11, b0);  h11 = VMACHI51(h11, a11, b0);

    z12 = VMACLO(z12, a0, b12);  h12 = VMACHI51(h12, a0, b12);
    z12 = VMACLO(z12, a1, b11);  h12 = VMACHI51(h12, a1, b11);
    z12 = VMACLO(z12, a2, b10);  h12 = VMACHI51(h12, a2, b10);
    z12 = VMACLO(z12, a3, b9);  h12 = VMACHI51(h12, a3, b9);
    z12 = VMACLO(z12, a4, b8);  h12 = VMACHI51(h12, a4, b8);
    z12 = VMACLO(z12, a5, b7);  h12 = VMACHI51(h12, a5, b7);
    z12 = VMACLO(z12, a6, b6);  h12 = VMACHI51(h12, a6, b6);
    z12 = VMACLO(z12, a7, b5);  h12 = VMACHI51(h12, a7, b5);
    z12 = VMACLO(z12, a8, b4);  h12 = VMACHI51(h12, a8, b4);
    z12 = VMACLO(z12, a9, b3);  h12 = VMACHI51(h12, a9, b3);
    z12 = VMACLO(z12, a10, b2);  h12 = VMACHI51(h12, a10, b2);
    z12 = VMACLO(z12, a11, b1);  h12 = VMACHI51(h12, a11, b1);
    z12 = VMACLO(z12, a12, b0);  h12 = VMACHI51(h12, a12, b0);

    z13 = VMACLO(z13, a0, b13);  h13 = VMACHI51(h13, a0, b13);
    z13 = VMACLO(z13, a1, b12);  h13 = VMACHI51(h13, a1, b12);
    z13 = VMACLO(z13, a2, b11);  h13 = VMACHI51(h13, a2, b11);
    z13 = VMACLO(z13, a3, b10);  h13 = VMACHI51(h13, a3, b10);
    z13 = VMACLO(z13, a4, b9);  h13 = VMACHI51(h13, a4, b9);
    z13 = VMACLO(z13, a5, b8);  h13 = VMACHI51(h13, a5, b8);
    z13 = VMACLO(z13, a6, b7);  h13 = VMACHI51(h13, a6, b7);
    z13 = VMACLO(z13, a7, b6);  h13 = VMACHI51(h13, a7, b6);
    z13 = VMACLO(z13, a8, b5);  h13 = VMACHI51(h13, a8, b5);
    z13 = VMACLO(z13, a9, b4);  h13 = VMACHI51(h13, a9, b4);
    z13 = VMACLO(z13, a10, b3);  h13 = VMACHI51(h13, a10, b3);
    z13 = VMACLO(z13, a11, b2);  h13 = VMACHI51(h13, a11, b2);
    z13 = VMACLO(z13, a12, b1);  h13 = VMACHI51(h13, a12, b1);
    z13 = VMACLO(z13, a13, b0);  h13 = VMACHI51(h13, a13, b0);

    z14 = VMACLO(z14, a0, b14);  h14 = VMACHI51(h14, a0, b14);
    z14 = VMACLO(z14, a1, b13);  h14 = VMACHI51(h14, a1, b13);
    z14 = VMACLO(z14, a2, b12);  h14 = VMACHI51(h14, a2, b12);
    z14 = VMACLO(z14, a3, b11);  h14 = VMACHI51(h14, a3, b11);
    z14 = VMACLO(z14, a4, b10);  h14 = VMACHI51(h14, a4, b10);
    z14 = VMACLO(z14, a5, b9);  h14 = VMACHI51(h14, a5, b9);
    z14 = VMACLO(z14, a6, b8);  h14 = VMACHI51(h14, a6, b8);
    z14 = VMACLO(z14, a7, b7);  h14 = VMACHI51(h14, a7, b7);
    z14 = VMACLO(z14, a8, b6);  h14 = VMACHI51(h14, a8, b6);
    z14 = VMACLO(z14, a9, b5);  h14 = VMACHI51(h14, a9, b5);
    z14 = VMACLO(z14, a10, b4);  h14 = VMACHI51(h14, a10, b4);
    z14 = VMACLO(z14, a11, b3);  h14 = VMACHI51(h14, a11, b3);
    z14 = VMACLO(z14, a12, b2);  h14 = VMACHI51(h14, a12, b2);
    z14 = VMACLO(z14, a13, b1);  h14 = VMACHI51(h14, a13, b1);
    z14 = VMACLO(z14, a14, b0);  h14 = VMACHI51(h14, a14, b0);

    z15 = VMACLO(z15, a0, b15);  h15 = VMACHI51(h15, a0, b15);
    z15 = VMACLO(z15, a1, b14);  h15 = VMACHI51(h15, a1, b14);
    z15 = VMACLO(z15, a2, b13);  h15 = VMACHI51(h15, a2, b13);
    z15 = VMACLO(z15, a3, b12);  h15 = VMACHI51(h15, a3, b12);
    z15 = VMACLO(z15, a4, b11);  h15 = VMACHI51(h15, a4, b11);
    z15 = VMACLO(z15, a5, b10);  h15 = VMACHI51(h15, a5, b10);
    z15 = VMACLO(z15, a6, b9);  h15 = VMACHI51(h15, a6, b9);
    z15 = VMACLO(z15, a7, b8);  h15 = VMACHI51(h15, a7, b8);
    z15 = VMACLO(z15, a8, b7);  h15 = VMACHI51(h15, a8, b7);
    z15 = VMACLO(z15, a9, b6);  h15 = VMACHI51(h15, a9, b6);
    z15 = VMACLO(z15, a10, b5);  h15 = VMACHI51(h15, a10, b5);
    z15 = VMACLO(z15, a11, b4);  h15 = VMACHI51(h15, a11, b4);
    z15 = VMACLO(z15, a12, b3);  h15 = VMACHI51(h15, a12, b3);
    z15 = VMACLO(z15, a13, b2);  h15 = VMACHI51(h15, a13, b2);
    z15 = VMACLO(z15, a14, b1);  h15 = VMACHI51(h15, a14, b1);
    z15 = VMACLO(z15, a15, b0);  h15 = VMACHI51(h15, a15, b0);

    z16 = VMACLO(z16, a0, b16);  h16 = VMACHI51(h16, a0, b16);
    z16 = VMACLO(z16, a1, b15);  h16 = VMACHI51(h16, a1, b15);
    z16 = VMACLO(z16, a2, b14);  h16 = VMACHI51(h16, a2, b14);
    z16 = VMACLO(z16, a3, b13);  h16 = VMACHI51(h16, a3, b13);
    z16 = VMACLO(z16, a4, b12);  h16 = VMACHI51(h16, a4, b12);
    z16 = VMACLO(z16, a5, b11);  h16 = VMACHI51(h16, a5, b11);
    z16 = VMACLO(z16, a6, b10);  h16 = VMACHI51(h16, a6, b10);
    z16 = VMACLO(z16, a7, b9);  h16 = VMACHI51(h16, a7, b9);
    z16 = VMACLO(z16, a8, b8);  h16 = VMACHI51(h16, a8, b8);
    z16 = VMACLO(z16, a9, b7);  h16 = VMACHI51(h16, a9, b7);
    z16 = VMACLO(z16, a10, b6);  h16 = VMACHI51(h16, a10, b6);
    z16 = VMACLO(z16, a11, b5);  h16 = VMACHI51(h16, a11, b5);
    z16 = VMACLO(z16, a12, b4);  h16 = VMACHI51(h16, a12, b4);
    z16 = VMACLO(z16, a13, b3);  h16 = VMACHI51(h16, a13, b3);
    z16 = VMACLO(z16, a14, b2);  h16 = VMACHI51(h16, a14, b2);
    z16 = VMACLO(z16, a15, b1);  h16 = VMACHI51(h16, a15, b1);
    z16 = VMACLO(z16, a16, b0);  h16 = VMACHI51(h16, a16, b0);

    z17 = VMACLO(z17, a1, b16);  h17 = VMACHI51(h17, a1, b16);
    z17 = VMACLO(z17, a2, b15);  h17 = VMACHI51(h17, a2, b15);
    z17 = VMACLO(z17, a3, b14);  h17 = VMACHI51(h17, a3, b14);
    z17 = VMACLO(z17, a4, b13);  h17 = VMACHI51(h17, a4, b13);
    z17 = VMACLO(z17, a5, b12);  h17 = VMACHI51(h17, a5, b12);
    z17 = VMACLO(z17, a6, b11);  h17 = VMACHI51(h17, a6, b11);
    z17 = VMACLO(z17, a7, b10);  h17 = VMACHI51(h17, a7, b10);
    z17 = VMACLO(z17, a8, b9);  h17 = VMACHI51(h17, a8, b9);
    z17 = VMACLO(z17, a9, b8);  h17 = VMACHI51(h17, a9, b8);
    z17 = VMACLO(z17, a10, b7);  h17 = VMACHI51(h17, a10, b7);
    z17 = VMACLO(z17, a11, b6);  h17 = VMACHI51(h17, a11, b6);
    z17 = VMACLO(z17, a12, b5);  h17 = VMACHI51(h17, a12, b5);
    z17 = VMACLO(z17, a13, b4);  h17 = VMACHI51(h17, a13, b4);
    z17 = VMACLO(z17, a14, b3);  h17 = VMACHI51(h17, a14, b3);
    z17 = VMACLO(z17, a15, b2);  h17 = VMACHI51(h17, a15, b2);
    z17 = VMACLO(z17, a16, b1);  h17 = VMACHI51(h17, a16, b1);

    z18 = VMACLO(z18, a2, b16);  h18 = VMACHI51(h18, a2, b16);
    z18 = VMACLO(z18, a3, b15);  h18 = VMACHI51(h18, a3, b15);
    z18 = VMACLO(z18, a4, b14);  h18 = VMACHI51(h18, a4, b14);
    z18 = VMACLO(z18, a5, b13);  h18 = VMACHI51(h18, a5, b13);
    z18 = VMACLO(z18, a6, b12);  h18 = VMACHI51(h18, a6, b12);
    z18 = VMACLO(z18, a7, b11);  h18 = VMACHI51(h18, a7, b11);
    z18 = VMACLO(z18, a8, b10);  h18 = VMACHI51(h18, a8, b10);
    z18 = VMACLO(z18, a9, b9);  h18 = VMACHI51(h18, a9, b9);
    z18 = VMACLO(z18, a10, b8);  h18 = VMACHI51(h18, a10, b8);
    z18 = VMACLO(z18, a11, b7);  h18 = VMACHI51(h18, a11, b7);
    z18 = VMACLO(z18, a12, b6);  h18 = VMACHI51(h18, a12, b6);
    z18 = VMACLO(z18, a13, b5);  h18 = VMACHI51(h18, a13, b5);
    z18 = VMACLO(z18, a14, b4);  h18 = VMACHI51(h18, a14, b4);
    z18 = VMACLO(z18, a15, b3);  h18 = VMACHI51(h18, a15, b3);
    z18 = VMACLO(z18, a16, b2);  h18 = VMACHI51(h18, a16, b2);

    z19 = VMACLO(z19, a3, b16);  h19 = VMACHI51(h19, a3, b16);
    z19 = VMACLO(z19, a4, b15);  h19 = VMACHI51(h19, a4, b15);
    z19 = VMACLO(z19, a5, b14);  h19 = VMACHI51(h19, a5, b14);
    z19 = VMACLO(z19, a6, b13);  h19 = VMACHI51(h19, a6, b13);
    z19 = VMACLO(z19, a7, b12);  h19 = VMACHI51(h19, a7, b12);
    z19 = VMACLO(z19, a8, b11);  h19 = VMACHI51(h19, a8, b11);
    z19 = VMACLO(z19, a9, b10);  h19 = VMACHI51(h19, a9, b10);
    z19 = VMACLO(z19, a10, b9);  h19 = VMACHI51(h19, a10, b9);
    z19 = VMACLO(z19, a11, b8);  h19 = VMACHI51(h19, a11, b8);
    z19 = VMACLO(z19, a12, b7);  h19 = VMACHI51(h19, a12, b7);
    z19 = VMACLO(z19, a13, b6);  h19 = VMACHI51(h19, a13, b6);
    z19 = VMACLO(z19, a14, b5);  h19 = VMACHI51(h19, a14, b5);
    z19 = VMACLO(z19, a15, b4);  h19 = VMACHI51(h19, a15, b4);
    z19 = VMACLO(z19, a16, b3);  h19 = VMACHI51(h19, a16, b3);

    z20 = VMACLO(z20, a4, b16);  h20 = VMACHI51(h20, a4, b16);
    z20 = VMACLO(z20, a5, b15);  h20 = VMACHI51(h20, a5, b15);
    z20 = VMACLO(z20, a6, b14);  h20 = VMACHI51(h20, a6, b14);
    z20 = VMACLO(z20, a7, b13);  h20 = VMACHI51(h20, a7, b13);
    z20 = VMACLO(z20, a8, b12);  h20 = VMACHI51(h20, a8, b12);
    z20 = VMACLO(z20, a9, b11);  h20 = VMACHI51(h20, a9, b11);
    z20 = VMACLO(z20, a10, b10);  h20 = VMACHI51(h20, a10, b10);
    z20 = VMACLO(z20, a11, b9);  h20 = VMACHI51(h20, a11, b9);
    z20 = VMACLO(z20, a12, b8);  h20 = VMACHI51(h20, a12, b8);
    z20 = VMACLO(z20, a13, b7);  h20 = VMACHI51(h20, a13, b7);
    z20 = VMACLO(z20, a14, b6);  h20 = VMACHI51(h20, a14, b6);
    z20 = VMACLO(z20, a15, b5);  h20 = VMACHI51(h20, a15, b5);
    z20 = VMACLO(z20, a16, b4);  h20 = VMACHI51(h20, a16, b4);

    z21 = VMACLO(z21, a5, b16);  h21 = VMACHI51(h21, a5, b16);
    z21 = VMACLO(z21, a6, b15);  h21 = VMACHI51(h21, a6, b15);
    z21 = VMACLO(z21, a7, b14);  h21 = VMACHI51(h21, a7, b14);
    z21 = VMACLO(z21, a8, b13);  h21 = VMACHI51(h21, a8, b13);
    z21 = VMACLO(z21, a9, b12);  h21 = VMACHI51(h21, a9, b12);
    z21 = VMACLO(z21, a10, b11);  h21 = VMACHI51(h21, a10, b11);
    z21 = VMACLO(z21, a11, b10);  h21 = VMACHI51(h21, a11, b10);
    z21 = VMACLO(z21, a12, b9);  h21 = VMACHI51(h21, a12, b9);
    z21 = VMACLO(z21, a13, b8);  h21 = VMACHI51(h21, a13, b8);
    z21 = VMACLO(z21, a14, b7);  h21 = VMACHI51(h21, a14, b7);
    z21 = VMACLO(z21, a15, b6);  h21 = VMACHI51(h21, a15, b6);
    z21 = VMACLO(z21, a16, b5);  h21 = VMACHI51(h21, a16, b5);

    z22 = VMACLO(z22, a6, b16);  h22 = VMACHI51(h22, a6, b16);
    z22 = VMACLO(z22, a7, b15);  h22 = VMACHI51(h22, a7, b15);
    z22 = VMACLO(z22, a8, b14);  h22 = VMACHI51(h22, a8, b14);
    z22 = VMACLO(z22, a9, b13);  h22 = VMACHI51(h22, a9, b13);
    z22 = VMACLO(z22, a10, b12);  h22 = VMACHI51(h22, a10, b12);
    z22 = VMACLO(z22, a11, b11);  h22 = VMACHI51(h22, a11, b11);
    z22 = VMACLO(z22, a12, b10);  h22 = VMACHI51(h22, a12, b10);
    z22 = VMACLO(z22, a13, b9);  h22 = VMACHI51(h22, a13, b9);
    z22 = VMACLO(z22, a14, b8);  h22 = VMACHI51(h22, a14, b8);
    z22 = VMACLO(z22, a15, b7);  h22 = VMACHI51(h22, a15, b7);
    z22 = VMACLO(z22, a16, b6);  h22 = VMACHI51(h22, a16, b6);

    z23 = VMACLO(z23, a7, b16);  h23 = VMACHI51(h23, a7, b16);
    z23 = VMACLO(z23, a8, b15);  h23 = VMACHI51(h23, a8, b15);
    z23 = VMACLO(z23, a9, b14);  h23 = VMACHI51(h23, a9, b14);
    z23 = VMACLO(z23, a10, b13);  h23 = VMACHI51(h23, a10, b13);
    z23 = VMACLO(z23, a11, b12);  h23 = VMACHI51(h23, a11, b12);
    z23 = VMACLO(z23, a12, b11);  h23 = VMACHI51(h23, a12, b11);
    z23 = VMACLO(z23, a13, b10);  h23 = VMACHI51(h23, a13, b10);
    z23 = VMACLO(z23, a14, b9);  h23 = VMACHI51(h23, a14, b9);
    z23 = VMACLO(z23, a15, b8);  h23 = VMACHI51(h23, a15, b8);
    z23 = VMACLO(z23, a16, b7);  h23 = VMACHI51(h23, a16, b7);

    z24 = VMACLO(z24, a8, b16);  h24 = VMACHI51(h24, a8, b16);
    z24 = VMACLO(z24, a9, b15);  h24 = VMACHI51(h24, a9, b15);
    z24 = VMACLO(z24, a10, b14);  h24 = VMACHI51(h24, a10, b14);
    z24 = VMACLO(z24, a11, b13);  h24 = VMACHI51(h24, a11, b13);
    z24 = VMACLO(z24, a12, b12);  h24 = VMACHI51(h24, a12, b12);
    z24 = VMACLO(z24, a13, b11);  h24 = VMACHI51(h24, a13, b11);
    z24 = VMACLO(z24, a14, b10);  h24 = VMACHI51(h24, a14, b10);
    z24 = VMACLO(z24, a15, b9);  h24 = VMACHI51(h24, a15, b9);
    z24 = VMACLO(z24, a16, b8);  h24 = VMACHI51(h24, a16, b8);

    z25 = VMACLO(z25, a9, b16);  h25 = VMACHI51(h25, a9, b16);
    z25 = VMACLO(z25, a10, b15);  h25 = VMACHI51(h25, a10, b15);
    z25 = VMACLO(z25, a11, b14);  h25 = VMACHI51(h25, a11, b14);
    z25 = VMACLO(z25, a12, b13);  h25 = VMACHI51(h25, a12, b13);
    z25 = VMACLO(z25, a13, b12);  h25 = VMACHI51(h25, a13, b12);
    z25 = VMACLO(z25, a14, b11);  h25 = VMACHI51(h25, a14, b11);
    z25 = VMACLO(z25, a15, b10);  h25 = VMACHI51(h25, a15, b10);
    z25 = VMACLO(z25, a16, b9);  h25 = VMACHI51(h25, a16, b9);

    z26 = VMACLO(z26, a10, b16);  h26 = VMACHI51(h26, a10, b16);
    z26 = VMACLO(z26, a11, b15);  h26 = VMACHI51(h26, a11, b15);
    z26 = VMACLO(z26, a12, b14);  h26 = VMACHI51(h26, a12, b14);
    z26 = VMACLO(z26, a13, b13);  h26 = VMACHI51(h26, a13, b13);
    z26 = VMACLO(z26, a14, b12);  h26 = VMACHI51(h26, a14, b12);
    z26 = VMACLO(z26, a15, b11);  h26 = VMACHI51(h26, a15, b11);
    z26 = VMACLO(z26, a16, b10);  h26 = VMACHI51(h26, a16, b10);

    z27 = VMACLO(z27, a11, b16);  h27 = VMACHI51(h27, a11, b16);
    z27 = VMACLO(z27, a12, b15);  h27 = VMACHI51(h27, a12, b15);
    z27 = VMACLO(z27, a13, b14);  h27 = VMACHI51(h27, a13, b14);
    z27 = VMACLO(z27, a14, b13);  h27 = VMACHI51(h27, a14, b13);
    z27 = VMACLO(z27, a15, b12);  h27 = VMACHI51(h27, a15, b12);
    z27 = VMACLO(z27, a16, b11);  h27 = VMACHI51(h27, a16, b11);

    z28 = VMACLO(z28, a12, b16);  h28 = VMACHI51(h28, a12, b16);
    z28 = VMACLO(z28, a13, b15);  h28 = VMACHI51(h28, a13, b15);
    z28 = VMACLO(z28, a14, b14);  h28 = VMACHI51(h28, a14, b14);
    z28 = VMACLO(z28, a15, b13);  h28 = VMACHI51(h28, a15, b13);
    z28 = VMACLO(z28, a16, b12);  h28 = VMACHI51(h28, a16, b12);

    z29 = VMACLO(z29, a13, b16);  h29 = VMACHI51(h29, a13, b16);
    z29 = VMACLO(z29, a14, b15);  h29 = VMACHI51(h29, a14, b15);
    z29 = VMACLO(z29, a15, b14);  h29 = VMACHI51(h29, a15, b14);
    z29 = VMACLO(z29, a16, b13);  h29 = VMACHI51(h29, a16, b13);

    z30 = VMACLO(z30, a14, b16);  h30 = VMACHI51(h30, a14, b16);
    z30 = VMACLO(z30, a15, b15);  h30 = VMACHI51(h30, a15, b15);
    z30 = VMACLO(z30, a16, b14);  h30 = VMACHI51(h30, a16, b14);

    z31 = VMACLO(z31, a15, b16);  h31 = VMACHI51(h31, a15, b16);
    z31 = VMACLO(z31, a16, b15);  h31 = VMACHI51(h31, a16, b15);

    z32 = VMACLO(z32, a16, b16);  h32 = VMACHI51(h32, a16, b16);

    h[0] = h0;
    h[1] = h1;
    h[2] = h2;
    h[3] = h3;
    h[4] = h4;
    h[5] = h5;
    h[6] = h6;
    h[7] = h7;
    h[8] = h8;
    h[9] = h9;
    h[10] = h10;
    h[11] = h11;
    h[12] = h12;
    h[13] = h13;
    h[14] = h14;
    h[15] = h15;
    h[16] = h16;
    h[17] = h17;
    h[18] = h18;
    h[19] = h19;
    h[20] = h20;
    h[21] = h21;
    h[22] = h22;
    h[23] = h23;
    h[24] = h24;
    h[25] = h25;
    h[26] = h26;
    h[27] = h27;
    h[28] = h28;
    h[29] = h29;
    h[30] = h30;
    h[31] = h31;
    h[32] = h32;

    z[0] = z0;
    z[1] = z1;
    z[2] = z2;
    z[3] = z3;
    z[4] = z4;
    z[5] = z5;
    z[6] = z6;
    z[7] = z7;
    z[8] = z8;
    z[9] = z9;
    z[10] = z10;
    z[11] = z11;
    z[12] = z12;
    z[13] = z13;
    z[14] = z14;
    z[15] = z15;
    z[16] = z16;
    z[17] = z17;
    z[18] = z18;
    z[19] = z19;
    z[20] = z20;
    z[21] = z21;
    z[22] = z22;
    z[23] = z23;
    z[24] = z24;
    z[25] = z25;
    z[26] = z26;
    z[27] = z27;
    z[28] = z28;
    z[29] = z29;
    z[30] = z30;
    z[31] = z31;
    z[32] = z32;
    z[33] = z33;
    z[34] = z34;
}

void
fp4_51_product(__m512i z[FP51_PRODUCT_LIMBS], const fp4_51 *a, const fp4_51 *b)
{
    __m512i h[FP51_PRODUCT_HIGH_LIMBS];

    fp4_51_product_raw(z, h, a, b);
    for (int i = 0; i < FP51_PRODUCT_HIGH_LIMBS; i++) {
        z[i + 1] = VADD(z[i + 1], h[i]);
    }
}


void
fp4_51_sqr_product_raw(__m512i z[FP51_PRODUCT_LIMBS],
                      __m512i h[FP51_PRODUCT_HIGH_LIMBS],
                      const fp4_51 *a)
{
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i a0, a1, a2, a3, a4, a5, a6, a7;
    __m512i a8, a9, a10, a11, a12, a13, a14, a15;
    __m512i a16;
    __m512i t0, t1;
    __m512i z0 = VZERO, z1 = VZERO, z2 = VZERO, z3 = VZERO, z4 = VZERO;
    __m512i z5 = VZERO, z6 = VZERO, z7 = VZERO, z8 = VZERO, z9 = VZERO;
    __m512i z10 = VZERO, z11 = VZERO, z12 = VZERO, z13 = VZERO, z14 = VZERO;
    __m512i z15 = VZERO, z16 = VZERO, z17 = VZERO, z18 = VZERO, z19 = VZERO;
    __m512i z20 = VZERO, z21 = VZERO, z22 = VZERO, z23 = VZERO, z24 = VZERO;
    __m512i z25 = VZERO, z26 = VZERO, z27 = VZERO, z28 = VZERO, z29 = VZERO;
    __m512i z30 = VZERO, z31 = VZERO, z32 = VZERO, z33 = VZERO, z34 = VZERO;
    __m512i h0 = VZERO, h1 = VZERO, h2 = VZERO, h3 = VZERO, h4 = VZERO;
    __m512i h5 = VZERO, h6 = VZERO, h7 = VZERO, h8 = VZERO, h9 = VZERO;
    __m512i h10 = VZERO, h11 = VZERO, h12 = VZERO, h13 = VZERO, h14 = VZERO;
    __m512i h15 = VZERO, h16 = VZERO, h17 = VZERO, h18 = VZERO, h19 = VZERO;
    __m512i h20 = VZERO, h21 = VZERO, h22 = VZERO, h23 = VZERO, h24 = VZERO;
    __m512i h25 = VZERO, h26 = VZERO, h27 = VZERO, h28 = VZERO, h29 = VZERO;
    __m512i h30 = VZERO, h31 = VZERO, h32 = VZERO;

    a0 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[0]); a0 = VOR(a0, VPERMV(pair_idx, a0));
    a1 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[1]); a1 = VOR(a1, VPERMV(pair_idx, a1));
    a2 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[2]); a2 = VOR(a2, VPERMV(pair_idx, a2));
    a3 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[3]); a3 = VOR(a3, VPERMV(pair_idx, a3));
    a4 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[4]); a4 = VOR(a4, VPERMV(pair_idx, a4));
    a5 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[5]); a5 = VOR(a5, VPERMV(pair_idx, a5));
    a6 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[6]); a6 = VOR(a6, VPERMV(pair_idx, a6));
    a7 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[7]); a7 = VOR(a7, VPERMV(pair_idx, a7));
    a8 = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[8]); a8 = VOR(a8, VPERMV(pair_idx, a8));
    a9 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[0]); a9 = VOR(a9, VPERMV(pair_idx, a9));
    a10 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[1]); a10 = VOR(a10, VPERMV(pair_idx, a10));
    a11 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[2]); a11 = VOR(a11, VPERMV(pair_idx, a11));
    a12 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[3]); a12 = VOR(a12, VPERMV(pair_idx, a12));
    a13 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[4]); a13 = VOR(a13, VPERMV(pair_idx, a13));
    a14 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[5]); a14 = VOR(a14, VPERMV(pair_idx, a14));
    a15 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[6]); a15 = VOR(a15, VPERMV(pair_idx, a15));
    a16 = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[7]); a16 = VOR(a16, VPERMV(pair_idx, a16));

    /* Square product with cross terms doubled before the high-half sweep. */

    z0 = VMACLO(z0, a0, a0);  h0 = VMACHI51(h0, a0, a0);
    t0 = VMACLO(VZERO, a0, a1);  t1 = VMACHI51(VZERO, a0, a1);
    z1 = VADD(z1, VADD(t0, t0));  h1 = VADD(h1, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a2);  t1 = VMACHI51(VZERO, a0, a2);
    z2 = VADD(z2, VADD(t0, t0));  h2 = VADD(h2, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a3);  t1 = VMACHI51(VZERO, a0, a3);
    z3 = VADD(z3, VADD(t0, t0));  h3 = VADD(h3, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a4);  t1 = VMACHI51(VZERO, a0, a4);
    z4 = VADD(z4, VADD(t0, t0));  h4 = VADD(h4, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a5);  t1 = VMACHI51(VZERO, a0, a5);
    z5 = VADD(z5, VADD(t0, t0));  h5 = VADD(h5, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a6);  t1 = VMACHI51(VZERO, a0, a6);
    z6 = VADD(z6, VADD(t0, t0));  h6 = VADD(h6, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a7);  t1 = VMACHI51(VZERO, a0, a7);
    z7 = VADD(z7, VADD(t0, t0));  h7 = VADD(h7, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a8);  t1 = VMACHI51(VZERO, a0, a8);
    z8 = VADD(z8, VADD(t0, t0));  h8 = VADD(h8, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a9);  t1 = VMACHI51(VZERO, a0, a9);
    z9 = VADD(z9, VADD(t0, t0));  h9 = VADD(h9, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a10);  t1 = VMACHI51(VZERO, a0, a10);
    z10 = VADD(z10, VADD(t0, t0));  h10 = VADD(h10, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a11);  t1 = VMACHI51(VZERO, a0, a11);
    z11 = VADD(z11, VADD(t0, t0));  h11 = VADD(h11, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a12);  t1 = VMACHI51(VZERO, a0, a12);
    z12 = VADD(z12, VADD(t0, t0));  h12 = VADD(h12, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a13);  t1 = VMACHI51(VZERO, a0, a13);
    z13 = VADD(z13, VADD(t0, t0));  h13 = VADD(h13, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a14);  t1 = VMACHI51(VZERO, a0, a14);
    z14 = VADD(z14, VADD(t0, t0));  h14 = VADD(h14, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a15);  t1 = VMACHI51(VZERO, a0, a15);
    z15 = VADD(z15, VADD(t0, t0));  h15 = VADD(h15, VADD(t1, t1));
    t0 = VMACLO(VZERO, a0, a16);  t1 = VMACHI51(VZERO, a0, a16);
    z16 = VADD(z16, VADD(t0, t0));  h16 = VADD(h16, VADD(t1, t1));

    z2 = VMACLO(z2, a1, a1);  h2 = VMACHI51(h2, a1, a1);
    t0 = VMACLO(VZERO, a1, a2);  t1 = VMACHI51(VZERO, a1, a2);
    z3 = VADD(z3, VADD(t0, t0));  h3 = VADD(h3, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a3);  t1 = VMACHI51(VZERO, a1, a3);
    z4 = VADD(z4, VADD(t0, t0));  h4 = VADD(h4, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a4);  t1 = VMACHI51(VZERO, a1, a4);
    z5 = VADD(z5, VADD(t0, t0));  h5 = VADD(h5, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a5);  t1 = VMACHI51(VZERO, a1, a5);
    z6 = VADD(z6, VADD(t0, t0));  h6 = VADD(h6, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a6);  t1 = VMACHI51(VZERO, a1, a6);
    z7 = VADD(z7, VADD(t0, t0));  h7 = VADD(h7, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a7);  t1 = VMACHI51(VZERO, a1, a7);
    z8 = VADD(z8, VADD(t0, t0));  h8 = VADD(h8, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a8);  t1 = VMACHI51(VZERO, a1, a8);
    z9 = VADD(z9, VADD(t0, t0));  h9 = VADD(h9, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a9);  t1 = VMACHI51(VZERO, a1, a9);
    z10 = VADD(z10, VADD(t0, t0));  h10 = VADD(h10, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a10);  t1 = VMACHI51(VZERO, a1, a10);
    z11 = VADD(z11, VADD(t0, t0));  h11 = VADD(h11, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a11);  t1 = VMACHI51(VZERO, a1, a11);
    z12 = VADD(z12, VADD(t0, t0));  h12 = VADD(h12, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a12);  t1 = VMACHI51(VZERO, a1, a12);
    z13 = VADD(z13, VADD(t0, t0));  h13 = VADD(h13, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a13);  t1 = VMACHI51(VZERO, a1, a13);
    z14 = VADD(z14, VADD(t0, t0));  h14 = VADD(h14, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a14);  t1 = VMACHI51(VZERO, a1, a14);
    z15 = VADD(z15, VADD(t0, t0));  h15 = VADD(h15, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a15);  t1 = VMACHI51(VZERO, a1, a15);
    z16 = VADD(z16, VADD(t0, t0));  h16 = VADD(h16, VADD(t1, t1));
    t0 = VMACLO(VZERO, a1, a16);  t1 = VMACHI51(VZERO, a1, a16);
    z17 = VADD(z17, VADD(t0, t0));  h17 = VADD(h17, VADD(t1, t1));

    z4 = VMACLO(z4, a2, a2);  h4 = VMACHI51(h4, a2, a2);
    t0 = VMACLO(VZERO, a2, a3);  t1 = VMACHI51(VZERO, a2, a3);
    z5 = VADD(z5, VADD(t0, t0));  h5 = VADD(h5, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a4);  t1 = VMACHI51(VZERO, a2, a4);
    z6 = VADD(z6, VADD(t0, t0));  h6 = VADD(h6, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a5);  t1 = VMACHI51(VZERO, a2, a5);
    z7 = VADD(z7, VADD(t0, t0));  h7 = VADD(h7, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a6);  t1 = VMACHI51(VZERO, a2, a6);
    z8 = VADD(z8, VADD(t0, t0));  h8 = VADD(h8, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a7);  t1 = VMACHI51(VZERO, a2, a7);
    z9 = VADD(z9, VADD(t0, t0));  h9 = VADD(h9, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a8);  t1 = VMACHI51(VZERO, a2, a8);
    z10 = VADD(z10, VADD(t0, t0));  h10 = VADD(h10, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a9);  t1 = VMACHI51(VZERO, a2, a9);
    z11 = VADD(z11, VADD(t0, t0));  h11 = VADD(h11, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a10);  t1 = VMACHI51(VZERO, a2, a10);
    z12 = VADD(z12, VADD(t0, t0));  h12 = VADD(h12, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a11);  t1 = VMACHI51(VZERO, a2, a11);
    z13 = VADD(z13, VADD(t0, t0));  h13 = VADD(h13, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a12);  t1 = VMACHI51(VZERO, a2, a12);
    z14 = VADD(z14, VADD(t0, t0));  h14 = VADD(h14, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a13);  t1 = VMACHI51(VZERO, a2, a13);
    z15 = VADD(z15, VADD(t0, t0));  h15 = VADD(h15, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a14);  t1 = VMACHI51(VZERO, a2, a14);
    z16 = VADD(z16, VADD(t0, t0));  h16 = VADD(h16, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a15);  t1 = VMACHI51(VZERO, a2, a15);
    z17 = VADD(z17, VADD(t0, t0));  h17 = VADD(h17, VADD(t1, t1));
    t0 = VMACLO(VZERO, a2, a16);  t1 = VMACHI51(VZERO, a2, a16);
    z18 = VADD(z18, VADD(t0, t0));  h18 = VADD(h18, VADD(t1, t1));

    z6 = VMACLO(z6, a3, a3);  h6 = VMACHI51(h6, a3, a3);
    t0 = VMACLO(VZERO, a3, a4);  t1 = VMACHI51(VZERO, a3, a4);
    z7 = VADD(z7, VADD(t0, t0));  h7 = VADD(h7, VADD(t1, t1));
    t0 = VMACLO(VZERO, a3, a5);  t1 = VMACHI51(VZERO, a3, a5);
    z8 = VADD(z8, VADD(t0, t0));  h8 = VADD(h8, VADD(t1, t1));
    t0 = VMACLO(VZERO, a3, a6);  t1 = VMACHI51(VZERO, a3, a6);
    z9 = VADD(z9, VADD(t0, t0));  h9 = VADD(h9, VADD(t1, t1));
    t0 = VMACLO(VZERO, a3, a7);  t1 = VMACHI51(VZERO, a3, a7);
    z10 = VADD(z10, VADD(t0, t0));  h10 = VADD(h10, VADD(t1, t1));
    t0 = VMACLO(VZERO, a3, a8);  t1 = VMACHI51(VZERO, a3, a8);
    z11 = VADD(z11, VADD(t0, t0));  h11 = VADD(h11, VADD(t1, t1));
    t0 = VMACLO(VZERO, a3, a9);  t1 = VMACHI51(VZERO, a3, a9);
    z12 = VADD(z12, VADD(t0, t0));  h12 = VADD(h12, VADD(t1, t1));
    t0 = VMACLO(VZERO, a3, a10);  t1 = VMACHI51(VZERO, a3, a10);
    z13 = VADD(z13, VADD(t0, t0));  h13 = VADD(h13, VADD(t1, t1));
    t0 = VMACLO(VZERO, a3, a11);  t1 = VMACHI51(VZERO, a3, a11);
    z14 = VADD(z14, VADD(t0, t0));  h14 = VADD(h14, VADD(t1, t1));
    t0 = VMACLO(VZERO, a3, a12);  t1 = VMACHI51(VZERO, a3, a12);
    z15 = VADD(z15, VADD(t0, t0));  h15 = VADD(h15, VADD(t1, t1));
    t0 = VMACLO(VZERO, a3, a13);  t1 = VMACHI51(VZERO, a3, a13);
    z16 = VADD(z16, VADD(t0, t0));  h16 = VADD(h16, VADD(t1, t1));
    t0 = VMACLO(VZERO, a3, a14);  t1 = VMACHI51(VZERO, a3, a14);
    z17 = VADD(z17, VADD(t0, t0));  h17 = VADD(h17, VADD(t1, t1));
    t0 = VMACLO(VZERO, a3, a15);  t1 = VMACHI51(VZERO, a3, a15);
    z18 = VADD(z18, VADD(t0, t0));  h18 = VADD(h18, VADD(t1, t1));
    t0 = VMACLO(VZERO, a3, a16);  t1 = VMACHI51(VZERO, a3, a16);
    z19 = VADD(z19, VADD(t0, t0));  h19 = VADD(h19, VADD(t1, t1));

    z8 = VMACLO(z8, a4, a4);  h8 = VMACHI51(h8, a4, a4);
    t0 = VMACLO(VZERO, a4, a5);  t1 = VMACHI51(VZERO, a4, a5);
    z9 = VADD(z9, VADD(t0, t0));  h9 = VADD(h9, VADD(t1, t1));
    t0 = VMACLO(VZERO, a4, a6);  t1 = VMACHI51(VZERO, a4, a6);
    z10 = VADD(z10, VADD(t0, t0));  h10 = VADD(h10, VADD(t1, t1));
    t0 = VMACLO(VZERO, a4, a7);  t1 = VMACHI51(VZERO, a4, a7);
    z11 = VADD(z11, VADD(t0, t0));  h11 = VADD(h11, VADD(t1, t1));
    t0 = VMACLO(VZERO, a4, a8);  t1 = VMACHI51(VZERO, a4, a8);
    z12 = VADD(z12, VADD(t0, t0));  h12 = VADD(h12, VADD(t1, t1));
    t0 = VMACLO(VZERO, a4, a9);  t1 = VMACHI51(VZERO, a4, a9);
    z13 = VADD(z13, VADD(t0, t0));  h13 = VADD(h13, VADD(t1, t1));
    t0 = VMACLO(VZERO, a4, a10);  t1 = VMACHI51(VZERO, a4, a10);
    z14 = VADD(z14, VADD(t0, t0));  h14 = VADD(h14, VADD(t1, t1));
    t0 = VMACLO(VZERO, a4, a11);  t1 = VMACHI51(VZERO, a4, a11);
    z15 = VADD(z15, VADD(t0, t0));  h15 = VADD(h15, VADD(t1, t1));
    t0 = VMACLO(VZERO, a4, a12);  t1 = VMACHI51(VZERO, a4, a12);
    z16 = VADD(z16, VADD(t0, t0));  h16 = VADD(h16, VADD(t1, t1));
    t0 = VMACLO(VZERO, a4, a13);  t1 = VMACHI51(VZERO, a4, a13);
    z17 = VADD(z17, VADD(t0, t0));  h17 = VADD(h17, VADD(t1, t1));
    t0 = VMACLO(VZERO, a4, a14);  t1 = VMACHI51(VZERO, a4, a14);
    z18 = VADD(z18, VADD(t0, t0));  h18 = VADD(h18, VADD(t1, t1));
    t0 = VMACLO(VZERO, a4, a15);  t1 = VMACHI51(VZERO, a4, a15);
    z19 = VADD(z19, VADD(t0, t0));  h19 = VADD(h19, VADD(t1, t1));
    t0 = VMACLO(VZERO, a4, a16);  t1 = VMACHI51(VZERO, a4, a16);
    z20 = VADD(z20, VADD(t0, t0));  h20 = VADD(h20, VADD(t1, t1));

    z10 = VMACLO(z10, a5, a5);  h10 = VMACHI51(h10, a5, a5);
    t0 = VMACLO(VZERO, a5, a6);  t1 = VMACHI51(VZERO, a5, a6);
    z11 = VADD(z11, VADD(t0, t0));  h11 = VADD(h11, VADD(t1, t1));
    t0 = VMACLO(VZERO, a5, a7);  t1 = VMACHI51(VZERO, a5, a7);
    z12 = VADD(z12, VADD(t0, t0));  h12 = VADD(h12, VADD(t1, t1));
    t0 = VMACLO(VZERO, a5, a8);  t1 = VMACHI51(VZERO, a5, a8);
    z13 = VADD(z13, VADD(t0, t0));  h13 = VADD(h13, VADD(t1, t1));
    t0 = VMACLO(VZERO, a5, a9);  t1 = VMACHI51(VZERO, a5, a9);
    z14 = VADD(z14, VADD(t0, t0));  h14 = VADD(h14, VADD(t1, t1));
    t0 = VMACLO(VZERO, a5, a10);  t1 = VMACHI51(VZERO, a5, a10);
    z15 = VADD(z15, VADD(t0, t0));  h15 = VADD(h15, VADD(t1, t1));
    t0 = VMACLO(VZERO, a5, a11);  t1 = VMACHI51(VZERO, a5, a11);
    z16 = VADD(z16, VADD(t0, t0));  h16 = VADD(h16, VADD(t1, t1));
    t0 = VMACLO(VZERO, a5, a12);  t1 = VMACHI51(VZERO, a5, a12);
    z17 = VADD(z17, VADD(t0, t0));  h17 = VADD(h17, VADD(t1, t1));
    t0 = VMACLO(VZERO, a5, a13);  t1 = VMACHI51(VZERO, a5, a13);
    z18 = VADD(z18, VADD(t0, t0));  h18 = VADD(h18, VADD(t1, t1));
    t0 = VMACLO(VZERO, a5, a14);  t1 = VMACHI51(VZERO, a5, a14);
    z19 = VADD(z19, VADD(t0, t0));  h19 = VADD(h19, VADD(t1, t1));
    t0 = VMACLO(VZERO, a5, a15);  t1 = VMACHI51(VZERO, a5, a15);
    z20 = VADD(z20, VADD(t0, t0));  h20 = VADD(h20, VADD(t1, t1));
    t0 = VMACLO(VZERO, a5, a16);  t1 = VMACHI51(VZERO, a5, a16);
    z21 = VADD(z21, VADD(t0, t0));  h21 = VADD(h21, VADD(t1, t1));

    z12 = VMACLO(z12, a6, a6);  h12 = VMACHI51(h12, a6, a6);
    t0 = VMACLO(VZERO, a6, a7);  t1 = VMACHI51(VZERO, a6, a7);
    z13 = VADD(z13, VADD(t0, t0));  h13 = VADD(h13, VADD(t1, t1));
    t0 = VMACLO(VZERO, a6, a8);  t1 = VMACHI51(VZERO, a6, a8);
    z14 = VADD(z14, VADD(t0, t0));  h14 = VADD(h14, VADD(t1, t1));
    t0 = VMACLO(VZERO, a6, a9);  t1 = VMACHI51(VZERO, a6, a9);
    z15 = VADD(z15, VADD(t0, t0));  h15 = VADD(h15, VADD(t1, t1));
    t0 = VMACLO(VZERO, a6, a10);  t1 = VMACHI51(VZERO, a6, a10);
    z16 = VADD(z16, VADD(t0, t0));  h16 = VADD(h16, VADD(t1, t1));
    t0 = VMACLO(VZERO, a6, a11);  t1 = VMACHI51(VZERO, a6, a11);
    z17 = VADD(z17, VADD(t0, t0));  h17 = VADD(h17, VADD(t1, t1));
    t0 = VMACLO(VZERO, a6, a12);  t1 = VMACHI51(VZERO, a6, a12);
    z18 = VADD(z18, VADD(t0, t0));  h18 = VADD(h18, VADD(t1, t1));
    t0 = VMACLO(VZERO, a6, a13);  t1 = VMACHI51(VZERO, a6, a13);
    z19 = VADD(z19, VADD(t0, t0));  h19 = VADD(h19, VADD(t1, t1));
    t0 = VMACLO(VZERO, a6, a14);  t1 = VMACHI51(VZERO, a6, a14);
    z20 = VADD(z20, VADD(t0, t0));  h20 = VADD(h20, VADD(t1, t1));
    t0 = VMACLO(VZERO, a6, a15);  t1 = VMACHI51(VZERO, a6, a15);
    z21 = VADD(z21, VADD(t0, t0));  h21 = VADD(h21, VADD(t1, t1));
    t0 = VMACLO(VZERO, a6, a16);  t1 = VMACHI51(VZERO, a6, a16);
    z22 = VADD(z22, VADD(t0, t0));  h22 = VADD(h22, VADD(t1, t1));

    z14 = VMACLO(z14, a7, a7);  h14 = VMACHI51(h14, a7, a7);
    t0 = VMACLO(VZERO, a7, a8);  t1 = VMACHI51(VZERO, a7, a8);
    z15 = VADD(z15, VADD(t0, t0));  h15 = VADD(h15, VADD(t1, t1));
    t0 = VMACLO(VZERO, a7, a9);  t1 = VMACHI51(VZERO, a7, a9);
    z16 = VADD(z16, VADD(t0, t0));  h16 = VADD(h16, VADD(t1, t1));
    t0 = VMACLO(VZERO, a7, a10);  t1 = VMACHI51(VZERO, a7, a10);
    z17 = VADD(z17, VADD(t0, t0));  h17 = VADD(h17, VADD(t1, t1));
    t0 = VMACLO(VZERO, a7, a11);  t1 = VMACHI51(VZERO, a7, a11);
    z18 = VADD(z18, VADD(t0, t0));  h18 = VADD(h18, VADD(t1, t1));
    t0 = VMACLO(VZERO, a7, a12);  t1 = VMACHI51(VZERO, a7, a12);
    z19 = VADD(z19, VADD(t0, t0));  h19 = VADD(h19, VADD(t1, t1));
    t0 = VMACLO(VZERO, a7, a13);  t1 = VMACHI51(VZERO, a7, a13);
    z20 = VADD(z20, VADD(t0, t0));  h20 = VADD(h20, VADD(t1, t1));
    t0 = VMACLO(VZERO, a7, a14);  t1 = VMACHI51(VZERO, a7, a14);
    z21 = VADD(z21, VADD(t0, t0));  h21 = VADD(h21, VADD(t1, t1));
    t0 = VMACLO(VZERO, a7, a15);  t1 = VMACHI51(VZERO, a7, a15);
    z22 = VADD(z22, VADD(t0, t0));  h22 = VADD(h22, VADD(t1, t1));
    t0 = VMACLO(VZERO, a7, a16);  t1 = VMACHI51(VZERO, a7, a16);
    z23 = VADD(z23, VADD(t0, t0));  h23 = VADD(h23, VADD(t1, t1));

    z16 = VMACLO(z16, a8, a8);  h16 = VMACHI51(h16, a8, a8);
    t0 = VMACLO(VZERO, a8, a9);  t1 = VMACHI51(VZERO, a8, a9);
    z17 = VADD(z17, VADD(t0, t0));  h17 = VADD(h17, VADD(t1, t1));
    t0 = VMACLO(VZERO, a8, a10);  t1 = VMACHI51(VZERO, a8, a10);
    z18 = VADD(z18, VADD(t0, t0));  h18 = VADD(h18, VADD(t1, t1));
    t0 = VMACLO(VZERO, a8, a11);  t1 = VMACHI51(VZERO, a8, a11);
    z19 = VADD(z19, VADD(t0, t0));  h19 = VADD(h19, VADD(t1, t1));
    t0 = VMACLO(VZERO, a8, a12);  t1 = VMACHI51(VZERO, a8, a12);
    z20 = VADD(z20, VADD(t0, t0));  h20 = VADD(h20, VADD(t1, t1));
    t0 = VMACLO(VZERO, a8, a13);  t1 = VMACHI51(VZERO, a8, a13);
    z21 = VADD(z21, VADD(t0, t0));  h21 = VADD(h21, VADD(t1, t1));
    t0 = VMACLO(VZERO, a8, a14);  t1 = VMACHI51(VZERO, a8, a14);
    z22 = VADD(z22, VADD(t0, t0));  h22 = VADD(h22, VADD(t1, t1));
    t0 = VMACLO(VZERO, a8, a15);  t1 = VMACHI51(VZERO, a8, a15);
    z23 = VADD(z23, VADD(t0, t0));  h23 = VADD(h23, VADD(t1, t1));
    t0 = VMACLO(VZERO, a8, a16);  t1 = VMACHI51(VZERO, a8, a16);
    z24 = VADD(z24, VADD(t0, t0));  h24 = VADD(h24, VADD(t1, t1));

    z18 = VMACLO(z18, a9, a9);  h18 = VMACHI51(h18, a9, a9);
    t0 = VMACLO(VZERO, a9, a10);  t1 = VMACHI51(VZERO, a9, a10);
    z19 = VADD(z19, VADD(t0, t0));  h19 = VADD(h19, VADD(t1, t1));
    t0 = VMACLO(VZERO, a9, a11);  t1 = VMACHI51(VZERO, a9, a11);
    z20 = VADD(z20, VADD(t0, t0));  h20 = VADD(h20, VADD(t1, t1));
    t0 = VMACLO(VZERO, a9, a12);  t1 = VMACHI51(VZERO, a9, a12);
    z21 = VADD(z21, VADD(t0, t0));  h21 = VADD(h21, VADD(t1, t1));
    t0 = VMACLO(VZERO, a9, a13);  t1 = VMACHI51(VZERO, a9, a13);
    z22 = VADD(z22, VADD(t0, t0));  h22 = VADD(h22, VADD(t1, t1));
    t0 = VMACLO(VZERO, a9, a14);  t1 = VMACHI51(VZERO, a9, a14);
    z23 = VADD(z23, VADD(t0, t0));  h23 = VADD(h23, VADD(t1, t1));
    t0 = VMACLO(VZERO, a9, a15);  t1 = VMACHI51(VZERO, a9, a15);
    z24 = VADD(z24, VADD(t0, t0));  h24 = VADD(h24, VADD(t1, t1));
    t0 = VMACLO(VZERO, a9, a16);  t1 = VMACHI51(VZERO, a9, a16);
    z25 = VADD(z25, VADD(t0, t0));  h25 = VADD(h25, VADD(t1, t1));

    z20 = VMACLO(z20, a10, a10);  h20 = VMACHI51(h20, a10, a10);
    t0 = VMACLO(VZERO, a10, a11);  t1 = VMACHI51(VZERO, a10, a11);
    z21 = VADD(z21, VADD(t0, t0));  h21 = VADD(h21, VADD(t1, t1));
    t0 = VMACLO(VZERO, a10, a12);  t1 = VMACHI51(VZERO, a10, a12);
    z22 = VADD(z22, VADD(t0, t0));  h22 = VADD(h22, VADD(t1, t1));
    t0 = VMACLO(VZERO, a10, a13);  t1 = VMACHI51(VZERO, a10, a13);
    z23 = VADD(z23, VADD(t0, t0));  h23 = VADD(h23, VADD(t1, t1));
    t0 = VMACLO(VZERO, a10, a14);  t1 = VMACHI51(VZERO, a10, a14);
    z24 = VADD(z24, VADD(t0, t0));  h24 = VADD(h24, VADD(t1, t1));
    t0 = VMACLO(VZERO, a10, a15);  t1 = VMACHI51(VZERO, a10, a15);
    z25 = VADD(z25, VADD(t0, t0));  h25 = VADD(h25, VADD(t1, t1));
    t0 = VMACLO(VZERO, a10, a16);  t1 = VMACHI51(VZERO, a10, a16);
    z26 = VADD(z26, VADD(t0, t0));  h26 = VADD(h26, VADD(t1, t1));

    z22 = VMACLO(z22, a11, a11);  h22 = VMACHI51(h22, a11, a11);
    t0 = VMACLO(VZERO, a11, a12);  t1 = VMACHI51(VZERO, a11, a12);
    z23 = VADD(z23, VADD(t0, t0));  h23 = VADD(h23, VADD(t1, t1));
    t0 = VMACLO(VZERO, a11, a13);  t1 = VMACHI51(VZERO, a11, a13);
    z24 = VADD(z24, VADD(t0, t0));  h24 = VADD(h24, VADD(t1, t1));
    t0 = VMACLO(VZERO, a11, a14);  t1 = VMACHI51(VZERO, a11, a14);
    z25 = VADD(z25, VADD(t0, t0));  h25 = VADD(h25, VADD(t1, t1));
    t0 = VMACLO(VZERO, a11, a15);  t1 = VMACHI51(VZERO, a11, a15);
    z26 = VADD(z26, VADD(t0, t0));  h26 = VADD(h26, VADD(t1, t1));
    t0 = VMACLO(VZERO, a11, a16);  t1 = VMACHI51(VZERO, a11, a16);
    z27 = VADD(z27, VADD(t0, t0));  h27 = VADD(h27, VADD(t1, t1));

    z24 = VMACLO(z24, a12, a12);  h24 = VMACHI51(h24, a12, a12);
    t0 = VMACLO(VZERO, a12, a13);  t1 = VMACHI51(VZERO, a12, a13);
    z25 = VADD(z25, VADD(t0, t0));  h25 = VADD(h25, VADD(t1, t1));
    t0 = VMACLO(VZERO, a12, a14);  t1 = VMACHI51(VZERO, a12, a14);
    z26 = VADD(z26, VADD(t0, t0));  h26 = VADD(h26, VADD(t1, t1));
    t0 = VMACLO(VZERO, a12, a15);  t1 = VMACHI51(VZERO, a12, a15);
    z27 = VADD(z27, VADD(t0, t0));  h27 = VADD(h27, VADD(t1, t1));
    t0 = VMACLO(VZERO, a12, a16);  t1 = VMACHI51(VZERO, a12, a16);
    z28 = VADD(z28, VADD(t0, t0));  h28 = VADD(h28, VADD(t1, t1));

    z26 = VMACLO(z26, a13, a13);  h26 = VMACHI51(h26, a13, a13);
    t0 = VMACLO(VZERO, a13, a14);  t1 = VMACHI51(VZERO, a13, a14);
    z27 = VADD(z27, VADD(t0, t0));  h27 = VADD(h27, VADD(t1, t1));
    t0 = VMACLO(VZERO, a13, a15);  t1 = VMACHI51(VZERO, a13, a15);
    z28 = VADD(z28, VADD(t0, t0));  h28 = VADD(h28, VADD(t1, t1));
    t0 = VMACLO(VZERO, a13, a16);  t1 = VMACHI51(VZERO, a13, a16);
    z29 = VADD(z29, VADD(t0, t0));  h29 = VADD(h29, VADD(t1, t1));

    z28 = VMACLO(z28, a14, a14);  h28 = VMACHI51(h28, a14, a14);
    t0 = VMACLO(VZERO, a14, a15);  t1 = VMACHI51(VZERO, a14, a15);
    z29 = VADD(z29, VADD(t0, t0));  h29 = VADD(h29, VADD(t1, t1));
    t0 = VMACLO(VZERO, a14, a16);  t1 = VMACHI51(VZERO, a14, a16);
    z30 = VADD(z30, VADD(t0, t0));  h30 = VADD(h30, VADD(t1, t1));

    z30 = VMACLO(z30, a15, a15);  h30 = VMACHI51(h30, a15, a15);
    t0 = VMACLO(VZERO, a15, a16);  t1 = VMACHI51(VZERO, a15, a16);
    z31 = VADD(z31, VADD(t0, t0));  h31 = VADD(h31, VADD(t1, t1));

    z32 = VMACLO(z32, a16, a16);  h32 = VMACHI51(h32, a16, a16);

    h[0] = h0;
    h[1] = h1;
    h[2] = h2;
    h[3] = h3;
    h[4] = h4;
    h[5] = h5;
    h[6] = h6;
    h[7] = h7;
    h[8] = h8;
    h[9] = h9;
    h[10] = h10;
    h[11] = h11;
    h[12] = h12;
    h[13] = h13;
    h[14] = h14;
    h[15] = h15;
    h[16] = h16;
    h[17] = h17;
    h[18] = h18;
    h[19] = h19;
    h[20] = h20;
    h[21] = h21;
    h[22] = h22;
    h[23] = h23;
    h[24] = h24;
    h[25] = h25;
    h[26] = h26;
    h[27] = h27;
    h[28] = h28;
    h[29] = h29;
    h[30] = h30;
    h[31] = h31;
    h[32] = h32;

    z[0] = z0;
    z[1] = z1;
    z[2] = z2;
    z[3] = z3;
    z[4] = z4;
    z[5] = z5;
    z[6] = z6;
    z[7] = z7;
    z[8] = z8;
    z[9] = z9;
    z[10] = z10;
    z[11] = z11;
    z[12] = z12;
    z[13] = z13;
    z[14] = z14;
    z[15] = z15;
    z[16] = z16;
    z[17] = z17;
    z[18] = z18;
    z[19] = z19;
    z[20] = z20;
    z[21] = z21;
    z[22] = z22;
    z[23] = z23;
    z[24] = z24;
    z[25] = z25;
    z[26] = z26;
    z[27] = z27;
    z[28] = z28;
    z[29] = z29;
    z[30] = z30;
    z[31] = z31;
    z[32] = z32;
    z[33] = z33;
    z[34] = z34;
}

void
fp4_51_sqr_product(__m512i z[FP51_PRODUCT_LIMBS], const fp4_51 *a)
{
    __m512i h[FP51_PRODUCT_HIGH_LIMBS];

    fp4_51_sqr_product_raw(z, h, a);
    for (int i = 0; i < FP51_PRODUCT_HIGH_LIMBS; i++) {
        z[i + 1] = VADD(z[i + 1], h[i]);
    }
}


void
fp4_51_redc(fp4_51 *r, const __m512i in[FP51_PRODUCT_LIMBS])
{
    __m512i z0 = in[0], z1 = in[1], z2 = in[2], z3 = in[3];
    __m512i z4 = in[4], z5 = in[5], z6 = in[6], z7 = in[7];
    __m512i z8 = in[8], z9 = in[9], z10 = in[10], z11 = in[11];
    __m512i z12 = in[12], z13 = in[13], z14 = in[14], z15 = in[15];
    __m512i z16 = in[16], z17 = in[17], z18 = in[18], z19 = in[19];
    __m512i z20 = in[20], z21 = in[21], z22 = in[22], z23 = in[23];
    __m512i z24 = in[24], z25 = in[25], z26 = in[26], z27 = in[27];
    __m512i z28 = in[28], z29 = in[29], z30 = in[30], z31 = in[31];
    __m512i z32 = in[32], z33 = in[33], z34 = in[34];

    /* Ordinary products are non-negative: normalize the low REDC half only. */
    z1 = VADD(z1, VSHR(z0, FP51_RADIX));  z0 = VAND(z0, FP51_VEC_MASK);
    z2 = VADD(z2, VSHR(z1, FP51_RADIX));  z1 = VAND(z1, FP51_VEC_MASK);
    z3 = VADD(z3, VSHR(z2, FP51_RADIX));  z2 = VAND(z2, FP51_VEC_MASK);
    z4 = VADD(z4, VSHR(z3, FP51_RADIX));  z3 = VAND(z3, FP51_VEC_MASK);
    z5 = VADD(z5, VSHR(z4, FP51_RADIX));  z4 = VAND(z4, FP51_VEC_MASK);
    z6 = VADD(z6, VSHR(z5, FP51_RADIX));  z5 = VAND(z5, FP51_VEC_MASK);
    z7 = VADD(z7, VSHR(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z8 = VADD(z8, VSHR(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);

    __m512i u;
    __m512i h6 = VZERO, h7 = VZERO, h8 = VZERO, h9 = VZERO, h10 = VZERO;
    __m512i h11 = VZERO, h12 = VZERO, h13 = VZERO, h14 = VZERO, h15 = VZERO;
    __m512i h16 = VZERO, h17 = VZERO, h18 = VZERO, h19 = VZERO, h20 = VZERO;
    __m512i h21 = VZERO, h22 = VZERO, h23 = VZERO, h24 = VZERO, h25 = VZERO;
    __m512i h26 = VZERO, h27 = VZERO, h28 = VZERO, h29 = VZERO, h30 = VZERO;
    __m512i h31 = VZERO, h32 = VZERO, h33 = VZERO;
    const __m512i pc0 = VSET1(P51[5] + 1), pc1 = VSET1(P51[6]), pc2 = VSET1(P51[7]);
    const __m512i pc3 = VSET1(P51[8]), pc4 = VSET1(P51[9]), pc5 = VSET1(P51[10]);
    const __m512i pc6 = VSET1(P51[11]), pc7 = VSET1(P51[12]), pc8 = VSET1(P51[13]);
    const __m512i pc9 = VSET1(P51[14]), pc10 = VSET1(P51[15]), pc11 = VSET1(P51[16]);

    /* P863 RADIX-51 Montgomery fold with p+1, starting at limb +5. */

    u = VAND(z0, FP51_VEC_MASK);
    z5 = VMACLO(z5, u, pc0);  h6 = VMACHI51(h6, u, pc0);
    z6 = VMACLO(z6, u, pc1);  h7 = VMACHI51(h7, u, pc1);
    z7 = VMACLO(z7, u, pc2);  h8 = VMACHI51(h8, u, pc2);
    z8 = VMACLO(z8, u, pc3);  h9 = VMACHI51(h9, u, pc3);
    z9 = VMACLO(z9, u, pc4);  h10 = VMACHI51(h10, u, pc4);
    z10 = VMACLO(z10, u, pc5);  h11 = VMACHI51(h11, u, pc5);
    z11 = VMACLO(z11, u, pc6);  h12 = VMACHI51(h12, u, pc6);
    z12 = VMACLO(z12, u, pc7);  h13 = VMACHI51(h13, u, pc7);
    z13 = VMACLO(z13, u, pc8);  h14 = VMACHI51(h14, u, pc8);
    z14 = VMACLO(z14, u, pc9);  h15 = VMACHI51(h15, u, pc9);
    z15 = VMACLO(z15, u, pc10);  h16 = VMACHI51(h16, u, pc10);
    z16 = VMACLO(z16, u, pc11);  h17 = VMACHI51(h17, u, pc11);
    z6 = VADD(z6, VSHR(z5, FP51_RADIX));  z5 = VAND(z5, FP51_VEC_MASK);
    z6 = VADD(z6, h6);

    u = VAND(z1, FP51_VEC_MASK);
    z6 = VMACLO(z6, u, pc0);  h7 = VMACHI51(h7, u, pc0);
    z7 = VMACLO(z7, u, pc1);  h8 = VMACHI51(h8, u, pc1);
    z8 = VMACLO(z8, u, pc2);  h9 = VMACHI51(h9, u, pc2);
    z9 = VMACLO(z9, u, pc3);  h10 = VMACHI51(h10, u, pc3);
    z10 = VMACLO(z10, u, pc4);  h11 = VMACHI51(h11, u, pc4);
    z11 = VMACLO(z11, u, pc5);  h12 = VMACHI51(h12, u, pc5);
    z12 = VMACLO(z12, u, pc6);  h13 = VMACHI51(h13, u, pc6);
    z13 = VMACLO(z13, u, pc7);  h14 = VMACHI51(h14, u, pc7);
    z14 = VMACLO(z14, u, pc8);  h15 = VMACHI51(h15, u, pc8);
    z15 = VMACLO(z15, u, pc9);  h16 = VMACHI51(h16, u, pc9);
    z16 = VMACLO(z16, u, pc10);  h17 = VMACHI51(h17, u, pc10);
    z17 = VMACLO(z17, u, pc11);  h18 = VMACHI51(h18, u, pc11);
    z7 = VADD(z7, VSHR(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z7 = VADD(z7, h7);

    u = VAND(z2, FP51_VEC_MASK);
    z7 = VMACLO(z7, u, pc0);  h8 = VMACHI51(h8, u, pc0);
    z8 = VMACLO(z8, u, pc1);  h9 = VMACHI51(h9, u, pc1);
    z9 = VMACLO(z9, u, pc2);  h10 = VMACHI51(h10, u, pc2);
    z10 = VMACLO(z10, u, pc3);  h11 = VMACHI51(h11, u, pc3);
    z11 = VMACLO(z11, u, pc4);  h12 = VMACHI51(h12, u, pc4);
    z12 = VMACLO(z12, u, pc5);  h13 = VMACHI51(h13, u, pc5);
    z13 = VMACLO(z13, u, pc6);  h14 = VMACHI51(h14, u, pc6);
    z14 = VMACLO(z14, u, pc7);  h15 = VMACHI51(h15, u, pc7);
    z15 = VMACLO(z15, u, pc8);  h16 = VMACHI51(h16, u, pc8);
    z16 = VMACLO(z16, u, pc9);  h17 = VMACHI51(h17, u, pc9);
    z17 = VMACLO(z17, u, pc10);  h18 = VMACHI51(h18, u, pc10);
    z18 = VMACLO(z18, u, pc11);  h19 = VMACHI51(h19, u, pc11);
    z8 = VADD(z8, VSHR(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z8 = VADD(z8, h8);

    u = VAND(z3, FP51_VEC_MASK);
    z8 = VMACLO(z8, u, pc0);  h9 = VMACHI51(h9, u, pc0);
    z9 = VMACLO(z9, u, pc1);  h10 = VMACHI51(h10, u, pc1);
    z10 = VMACLO(z10, u, pc2);  h11 = VMACHI51(h11, u, pc2);
    z11 = VMACLO(z11, u, pc3);  h12 = VMACHI51(h12, u, pc3);
    z12 = VMACLO(z12, u, pc4);  h13 = VMACHI51(h13, u, pc4);
    z13 = VMACLO(z13, u, pc5);  h14 = VMACHI51(h14, u, pc5);
    z14 = VMACLO(z14, u, pc6);  h15 = VMACHI51(h15, u, pc6);
    z15 = VMACLO(z15, u, pc7);  h16 = VMACHI51(h16, u, pc7);
    z16 = VMACLO(z16, u, pc8);  h17 = VMACHI51(h17, u, pc8);
    z17 = VMACLO(z17, u, pc9);  h18 = VMACHI51(h18, u, pc9);
    z18 = VMACLO(z18, u, pc10);  h19 = VMACHI51(h19, u, pc10);
    z19 = VMACLO(z19, u, pc11);  h20 = VMACHI51(h20, u, pc11);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z9 = VADD(z9, h9);

    u = VAND(z4, FP51_VEC_MASK);
    z9 = VMACLO(z9, u, pc0);  h10 = VMACHI51(h10, u, pc0);
    z10 = VMACLO(z10, u, pc1);  h11 = VMACHI51(h11, u, pc1);
    z11 = VMACLO(z11, u, pc2);  h12 = VMACHI51(h12, u, pc2);
    z12 = VMACLO(z12, u, pc3);  h13 = VMACHI51(h13, u, pc3);
    z13 = VMACLO(z13, u, pc4);  h14 = VMACHI51(h14, u, pc4);
    z14 = VMACLO(z14, u, pc5);  h15 = VMACHI51(h15, u, pc5);
    z15 = VMACLO(z15, u, pc6);  h16 = VMACHI51(h16, u, pc6);
    z16 = VMACLO(z16, u, pc7);  h17 = VMACHI51(h17, u, pc7);
    z17 = VMACLO(z17, u, pc8);  h18 = VMACHI51(h18, u, pc8);
    z18 = VMACLO(z18, u, pc9);  h19 = VMACHI51(h19, u, pc9);
    z19 = VMACLO(z19, u, pc10);  h20 = VMACHI51(h20, u, pc10);
    z20 = VMACLO(z20, u, pc11);  h21 = VMACHI51(h21, u, pc11);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z10 = VADD(z10, h10);

    u = VAND(z5, FP51_VEC_MASK);
    z10 = VMACLO(z10, u, pc0);  h11 = VMACHI51(h11, u, pc0);
    z11 = VMACLO(z11, u, pc1);  h12 = VMACHI51(h12, u, pc1);
    z12 = VMACLO(z12, u, pc2);  h13 = VMACHI51(h13, u, pc2);
    z13 = VMACLO(z13, u, pc3);  h14 = VMACHI51(h14, u, pc3);
    z14 = VMACLO(z14, u, pc4);  h15 = VMACHI51(h15, u, pc4);
    z15 = VMACLO(z15, u, pc5);  h16 = VMACHI51(h16, u, pc5);
    z16 = VMACLO(z16, u, pc6);  h17 = VMACHI51(h17, u, pc6);
    z17 = VMACLO(z17, u, pc7);  h18 = VMACHI51(h18, u, pc7);
    z18 = VMACLO(z18, u, pc8);  h19 = VMACHI51(h19, u, pc8);
    z19 = VMACLO(z19, u, pc9);  h20 = VMACHI51(h20, u, pc9);
    z20 = VMACLO(z20, u, pc10);  h21 = VMACHI51(h21, u, pc10);
    z21 = VMACLO(z21, u, pc11);  h22 = VMACHI51(h22, u, pc11);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z11 = VADD(z11, h11);

    u = VAND(z6, FP51_VEC_MASK);
    z11 = VMACLO(z11, u, pc0);  h12 = VMACHI51(h12, u, pc0);
    z12 = VMACLO(z12, u, pc1);  h13 = VMACHI51(h13, u, pc1);
    z13 = VMACLO(z13, u, pc2);  h14 = VMACHI51(h14, u, pc2);
    z14 = VMACLO(z14, u, pc3);  h15 = VMACHI51(h15, u, pc3);
    z15 = VMACLO(z15, u, pc4);  h16 = VMACHI51(h16, u, pc4);
    z16 = VMACLO(z16, u, pc5);  h17 = VMACHI51(h17, u, pc5);
    z17 = VMACLO(z17, u, pc6);  h18 = VMACHI51(h18, u, pc6);
    z18 = VMACLO(z18, u, pc7);  h19 = VMACHI51(h19, u, pc7);
    z19 = VMACLO(z19, u, pc8);  h20 = VMACHI51(h20, u, pc8);
    z20 = VMACLO(z20, u, pc9);  h21 = VMACHI51(h21, u, pc9);
    z21 = VMACLO(z21, u, pc10);  h22 = VMACHI51(h22, u, pc10);
    z22 = VMACLO(z22, u, pc11);  h23 = VMACHI51(h23, u, pc11);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z12 = VADD(z12, h12);

    u = VAND(z7, FP51_VEC_MASK);
    z12 = VMACLO(z12, u, pc0);  h13 = VMACHI51(h13, u, pc0);
    z13 = VMACLO(z13, u, pc1);  h14 = VMACHI51(h14, u, pc1);
    z14 = VMACLO(z14, u, pc2);  h15 = VMACHI51(h15, u, pc2);
    z15 = VMACLO(z15, u, pc3);  h16 = VMACHI51(h16, u, pc3);
    z16 = VMACLO(z16, u, pc4);  h17 = VMACHI51(h17, u, pc4);
    z17 = VMACLO(z17, u, pc5);  h18 = VMACHI51(h18, u, pc5);
    z18 = VMACLO(z18, u, pc6);  h19 = VMACHI51(h19, u, pc6);
    z19 = VMACLO(z19, u, pc7);  h20 = VMACHI51(h20, u, pc7);
    z20 = VMACLO(z20, u, pc8);  h21 = VMACHI51(h21, u, pc8);
    z21 = VMACLO(z21, u, pc9);  h22 = VMACHI51(h22, u, pc9);
    z22 = VMACLO(z22, u, pc10);  h23 = VMACHI51(h23, u, pc10);
    z23 = VMACLO(z23, u, pc11);  h24 = VMACHI51(h24, u, pc11);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z13 = VADD(z13, h13);

    u = VAND(z8, FP51_VEC_MASK);
    z13 = VMACLO(z13, u, pc0);  h14 = VMACHI51(h14, u, pc0);
    z14 = VMACLO(z14, u, pc1);  h15 = VMACHI51(h15, u, pc1);
    z15 = VMACLO(z15, u, pc2);  h16 = VMACHI51(h16, u, pc2);
    z16 = VMACLO(z16, u, pc3);  h17 = VMACHI51(h17, u, pc3);
    z17 = VMACLO(z17, u, pc4);  h18 = VMACHI51(h18, u, pc4);
    z18 = VMACLO(z18, u, pc5);  h19 = VMACHI51(h19, u, pc5);
    z19 = VMACLO(z19, u, pc6);  h20 = VMACHI51(h20, u, pc6);
    z20 = VMACLO(z20, u, pc7);  h21 = VMACHI51(h21, u, pc7);
    z21 = VMACLO(z21, u, pc8);  h22 = VMACHI51(h22, u, pc8);
    z22 = VMACLO(z22, u, pc9);  h23 = VMACHI51(h23, u, pc9);
    z23 = VMACLO(z23, u, pc10);  h24 = VMACHI51(h24, u, pc10);
    z24 = VMACLO(z24, u, pc11);  h25 = VMACHI51(h25, u, pc11);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z14 = VADD(z14, h14);

    u = VAND(z9, FP51_VEC_MASK);
    z14 = VMACLO(z14, u, pc0);  h15 = VMACHI51(h15, u, pc0);
    z15 = VMACLO(z15, u, pc1);  h16 = VMACHI51(h16, u, pc1);
    z16 = VMACLO(z16, u, pc2);  h17 = VMACHI51(h17, u, pc2);
    z17 = VMACLO(z17, u, pc3);  h18 = VMACHI51(h18, u, pc3);
    z18 = VMACLO(z18, u, pc4);  h19 = VMACHI51(h19, u, pc4);
    z19 = VMACLO(z19, u, pc5);  h20 = VMACHI51(h20, u, pc5);
    z20 = VMACLO(z20, u, pc6);  h21 = VMACHI51(h21, u, pc6);
    z21 = VMACLO(z21, u, pc7);  h22 = VMACHI51(h22, u, pc7);
    z22 = VMACLO(z22, u, pc8);  h23 = VMACHI51(h23, u, pc8);
    z23 = VMACLO(z23, u, pc9);  h24 = VMACHI51(h24, u, pc9);
    z24 = VMACLO(z24, u, pc10);  h25 = VMACHI51(h25, u, pc10);
    z25 = VMACLO(z25, u, pc11);  h26 = VMACHI51(h26, u, pc11);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z15 = VADD(z15, h15);

    u = VAND(z10, FP51_VEC_MASK);
    z15 = VMACLO(z15, u, pc0);  h16 = VMACHI51(h16, u, pc0);
    z16 = VMACLO(z16, u, pc1);  h17 = VMACHI51(h17, u, pc1);
    z17 = VMACLO(z17, u, pc2);  h18 = VMACHI51(h18, u, pc2);
    z18 = VMACLO(z18, u, pc3);  h19 = VMACHI51(h19, u, pc3);
    z19 = VMACLO(z19, u, pc4);  h20 = VMACHI51(h20, u, pc4);
    z20 = VMACLO(z20, u, pc5);  h21 = VMACHI51(h21, u, pc5);
    z21 = VMACLO(z21, u, pc6);  h22 = VMACHI51(h22, u, pc6);
    z22 = VMACLO(z22, u, pc7);  h23 = VMACHI51(h23, u, pc7);
    z23 = VMACLO(z23, u, pc8);  h24 = VMACHI51(h24, u, pc8);
    z24 = VMACLO(z24, u, pc9);  h25 = VMACHI51(h25, u, pc9);
    z25 = VMACLO(z25, u, pc10);  h26 = VMACHI51(h26, u, pc10);
    z26 = VMACLO(z26, u, pc11);  h27 = VMACHI51(h27, u, pc11);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z16 = VADD(z16, h16);

    u = VAND(z11, FP51_VEC_MASK);
    z16 = VMACLO(z16, u, pc0);  h17 = VMACHI51(h17, u, pc0);
    z17 = VMACLO(z17, u, pc1);  h18 = VMACHI51(h18, u, pc1);
    z18 = VMACLO(z18, u, pc2);  h19 = VMACHI51(h19, u, pc2);
    z19 = VMACLO(z19, u, pc3);  h20 = VMACHI51(h20, u, pc3);
    z20 = VMACLO(z20, u, pc4);  h21 = VMACHI51(h21, u, pc4);
    z21 = VMACLO(z21, u, pc5);  h22 = VMACHI51(h22, u, pc5);
    z22 = VMACLO(z22, u, pc6);  h23 = VMACHI51(h23, u, pc6);
    z23 = VMACLO(z23, u, pc7);  h24 = VMACHI51(h24, u, pc7);
    z24 = VMACLO(z24, u, pc8);  h25 = VMACHI51(h25, u, pc8);
    z25 = VMACLO(z25, u, pc9);  h26 = VMACHI51(h26, u, pc9);
    z26 = VMACLO(z26, u, pc10);  h27 = VMACHI51(h27, u, pc10);
    z27 = VMACLO(z27, u, pc11);  h28 = VMACHI51(h28, u, pc11);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z17 = VADD(z17, h17);

    u = VAND(z12, FP51_VEC_MASK);
    z17 = VMACLO(z17, u, pc0);  h18 = VMACHI51(h18, u, pc0);
    z18 = VMACLO(z18, u, pc1);  h19 = VMACHI51(h19, u, pc1);
    z19 = VMACLO(z19, u, pc2);  h20 = VMACHI51(h20, u, pc2);
    z20 = VMACLO(z20, u, pc3);  h21 = VMACHI51(h21, u, pc3);
    z21 = VMACLO(z21, u, pc4);  h22 = VMACHI51(h22, u, pc4);
    z22 = VMACLO(z22, u, pc5);  h23 = VMACHI51(h23, u, pc5);
    z23 = VMACLO(z23, u, pc6);  h24 = VMACHI51(h24, u, pc6);
    z24 = VMACLO(z24, u, pc7);  h25 = VMACHI51(h25, u, pc7);
    z25 = VMACLO(z25, u, pc8);  h26 = VMACHI51(h26, u, pc8);
    z26 = VMACLO(z26, u, pc9);  h27 = VMACHI51(h27, u, pc9);
    z27 = VMACLO(z27, u, pc10);  h28 = VMACHI51(h28, u, pc10);
    z28 = VMACLO(z28, u, pc11);  h29 = VMACHI51(h29, u, pc11);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);
    z18 = VADD(z18, h18);

    u = VAND(z13, FP51_VEC_MASK);
    z18 = VMACLO(z18, u, pc0);  h19 = VMACHI51(h19, u, pc0);
    z19 = VMACLO(z19, u, pc1);  h20 = VMACHI51(h20, u, pc1);
    z20 = VMACLO(z20, u, pc2);  h21 = VMACHI51(h21, u, pc2);
    z21 = VMACLO(z21, u, pc3);  h22 = VMACHI51(h22, u, pc3);
    z22 = VMACLO(z22, u, pc4);  h23 = VMACHI51(h23, u, pc4);
    z23 = VMACLO(z23, u, pc5);  h24 = VMACHI51(h24, u, pc5);
    z24 = VMACLO(z24, u, pc6);  h25 = VMACHI51(h25, u, pc6);
    z25 = VMACLO(z25, u, pc7);  h26 = VMACHI51(h26, u, pc7);
    z26 = VMACLO(z26, u, pc8);  h27 = VMACHI51(h27, u, pc8);
    z27 = VMACLO(z27, u, pc9);  h28 = VMACHI51(h28, u, pc9);
    z28 = VMACLO(z28, u, pc10);  h29 = VMACHI51(h29, u, pc10);
    z29 = VMACLO(z29, u, pc11);  h30 = VMACHI51(h30, u, pc11);
    z19 = VADD(z19, VSHR(z18, FP51_RADIX));  z18 = VAND(z18, FP51_VEC_MASK);
    z19 = VADD(z19, h19);

    u = VAND(z14, FP51_VEC_MASK);
    z19 = VMACLO(z19, u, pc0);  h20 = VMACHI51(h20, u, pc0);
    z20 = VMACLO(z20, u, pc1);  h21 = VMACHI51(h21, u, pc1);
    z21 = VMACLO(z21, u, pc2);  h22 = VMACHI51(h22, u, pc2);
    z22 = VMACLO(z22, u, pc3);  h23 = VMACHI51(h23, u, pc3);
    z23 = VMACLO(z23, u, pc4);  h24 = VMACHI51(h24, u, pc4);
    z24 = VMACLO(z24, u, pc5);  h25 = VMACHI51(h25, u, pc5);
    z25 = VMACLO(z25, u, pc6);  h26 = VMACHI51(h26, u, pc6);
    z26 = VMACLO(z26, u, pc7);  h27 = VMACHI51(h27, u, pc7);
    z27 = VMACLO(z27, u, pc8);  h28 = VMACHI51(h28, u, pc8);
    z28 = VMACLO(z28, u, pc9);  h29 = VMACHI51(h29, u, pc9);
    z29 = VMACLO(z29, u, pc10);  h30 = VMACHI51(h30, u, pc10);
    z30 = VMACLO(z30, u, pc11);  h31 = VMACHI51(h31, u, pc11);
    z20 = VADD(z20, VSHR(z19, FP51_RADIX));  z19 = VAND(z19, FP51_VEC_MASK);
    z20 = VADD(z20, h20);

    u = VAND(z15, FP51_VEC_MASK);
    z20 = VMACLO(z20, u, pc0);  h21 = VMACHI51(h21, u, pc0);
    z21 = VMACLO(z21, u, pc1);  h22 = VMACHI51(h22, u, pc1);
    z22 = VMACLO(z22, u, pc2);  h23 = VMACHI51(h23, u, pc2);
    z23 = VMACLO(z23, u, pc3);  h24 = VMACHI51(h24, u, pc3);
    z24 = VMACLO(z24, u, pc4);  h25 = VMACHI51(h25, u, pc4);
    z25 = VMACLO(z25, u, pc5);  h26 = VMACHI51(h26, u, pc5);
    z26 = VMACLO(z26, u, pc6);  h27 = VMACHI51(h27, u, pc6);
    z27 = VMACLO(z27, u, pc7);  h28 = VMACHI51(h28, u, pc7);
    z28 = VMACLO(z28, u, pc8);  h29 = VMACHI51(h29, u, pc8);
    z29 = VMACLO(z29, u, pc9);  h30 = VMACHI51(h30, u, pc9);
    z30 = VMACLO(z30, u, pc10);  h31 = VMACHI51(h31, u, pc10);
    z31 = VMACLO(z31, u, pc11);  h32 = VMACHI51(h32, u, pc11);
    z21 = VADD(z21, VSHR(z20, FP51_RADIX));  z20 = VAND(z20, FP51_VEC_MASK);
    z21 = VADD(z21, h21);

    u = VAND(z16, FP51_VEC_MASK);
    z21 = VMACLO(z21, u, pc0);  h22 = VMACHI51(h22, u, pc0);
    z22 = VMACLO(z22, u, pc1);  h23 = VMACHI51(h23, u, pc1);
    z23 = VMACLO(z23, u, pc2);  h24 = VMACHI51(h24, u, pc2);
    z24 = VMACLO(z24, u, pc3);  h25 = VMACHI51(h25, u, pc3);
    z25 = VMACLO(z25, u, pc4);  h26 = VMACHI51(h26, u, pc4);
    z26 = VMACLO(z26, u, pc5);  h27 = VMACHI51(h27, u, pc5);
    z27 = VMACLO(z27, u, pc6);  h28 = VMACHI51(h28, u, pc6);
    z28 = VMACLO(z28, u, pc7);  h29 = VMACHI51(h29, u, pc7);
    z29 = VMACLO(z29, u, pc8);  h30 = VMACHI51(h30, u, pc8);
    z30 = VMACLO(z30, u, pc9);  h31 = VMACHI51(h31, u, pc9);
    z31 = VMACLO(z31, u, pc10);  h32 = VMACHI51(h32, u, pc10);
    z32 = VMACLO(z32, u, pc11);  h33 = VMACHI51(h33, u, pc11);
    z22 = VADD(z22, VSHR(z21, FP51_RADIX));  z21 = VAND(z21, FP51_VEC_MASK);
    z22 = VADD(z22, h22);

    z23 = VADD(z23, VSHR(z22, FP51_RADIX));  z22 = VAND(z22, FP51_VEC_MASK);
    z23 = VADD(z23, h23);
    z24 = VADD(z24, VSHR(z23, FP51_RADIX));  z23 = VAND(z23, FP51_VEC_MASK);
    z24 = VADD(z24, h24);
    z25 = VADD(z25, VSHR(z24, FP51_RADIX));  z24 = VAND(z24, FP51_VEC_MASK);
    z25 = VADD(z25, h25);
    z26 = VADD(z26, VSHR(z25, FP51_RADIX));  z25 = VAND(z25, FP51_VEC_MASK);
    z26 = VADD(z26, h26);
    z27 = VADD(z27, VSHR(z26, FP51_RADIX));  z26 = VAND(z26, FP51_VEC_MASK);
    z27 = VADD(z27, h27);
    z28 = VADD(z28, VSHR(z27, FP51_RADIX));  z27 = VAND(z27, FP51_VEC_MASK);
    z28 = VADD(z28, h28);
    z29 = VADD(z29, VSHR(z28, FP51_RADIX));  z28 = VAND(z28, FP51_VEC_MASK);
    z29 = VADD(z29, h29);
    z30 = VADD(z30, VSHR(z29, FP51_RADIX));  z29 = VAND(z29, FP51_VEC_MASK);
    z30 = VADD(z30, h30);
    z31 = VADD(z31, VSHR(z30, FP51_RADIX));  z30 = VAND(z30, FP51_VEC_MASK);
    z31 = VADD(z31, h31);
    z32 = VADD(z32, VSHR(z31, FP51_RADIX));  z31 = VAND(z31, FP51_VEC_MASK);
    z32 = VADD(z32, h32);
    z33 = VADD(z33, VSHR(z32, FP51_RADIX));  z32 = VAND(z32, FP51_VEC_MASK);
    z33 = VADD(z33, h33);
    z34 = VADD(z34, VSHR(z33, FP51_RADIX));  z33 = VAND(z33, FP51_VEC_MASK);
    z34 = VAND(z34, FP51_VEC_MASK);

    r->zmm[0] = VMBLEND(MASK_HI, z17, z26);
    r->zmm[1] = VMBLEND(MASK_HI, z18, z27);
    r->zmm[2] = VMBLEND(MASK_HI, z19, z28);
    r->zmm[3] = VMBLEND(MASK_HI, z20, z29);
    r->zmm[4] = VMBLEND(MASK_HI, z21, z30);
    r->zmm[5] = VMBLEND(MASK_HI, z22, z31);
    r->zmm[6] = VMBLEND(MASK_HI, z23, z32);
    r->zmm[7] = VMBLEND(MASK_HI, z24, z33);
    r->zmm[8] = _mm512_maskz_mov_epi64(MASK_LO, z25);
}

void
fp4_51_rdc(fp4_51 *r, const __m512i in[FP51_PRODUCT_LIMBS])
{
    fp4_51_redc(r, in);
}

void
fp4_51_rdcsgn(fp4_51 *r, __m512i in[FP51_PRODUCT_LIMBS])
{
    __m512i z0 = in[0], z1 = in[1], z2 = in[2], z3 = in[3];
    __m512i z4 = in[4], z5 = in[5], z6 = in[6], z7 = in[7];
    __m512i z8 = in[8], z9 = in[9], z10 = in[10], z11 = in[11];
    __m512i z12 = in[12], z13 = in[13], z14 = in[14], z15 = in[15];
    __m512i z16 = in[16], z17 = in[17], z18 = in[18], z19 = in[19];
    __m512i z20 = in[20], z21 = in[21], z22 = in[22], z23 = in[23];
    __m512i z24 = in[24], z25 = in[25], z26 = in[26], z27 = in[27];
    __m512i z28 = in[28], z29 = in[29], z30 = in[30], z31 = in[31];
    __m512i z32 = in[32], z33 = in[33], z34 = in[34];
    __m512i smask;

    /* Signed 2x2x2 product boundary: sign-normalize, add pR if negative, then fold. */
    z1 = VADD(z1, VSRA(z0, FP51_RADIX));  z0 = VAND(z0, FP51_VEC_MASK);
    z2 = VADD(z2, VSRA(z1, FP51_RADIX));  z1 = VAND(z1, FP51_VEC_MASK);
    z3 = VADD(z3, VSRA(z2, FP51_RADIX));  z2 = VAND(z2, FP51_VEC_MASK);
    z4 = VADD(z4, VSRA(z3, FP51_RADIX));  z3 = VAND(z3, FP51_VEC_MASK);
    z5 = VADD(z5, VSRA(z4, FP51_RADIX));  z4 = VAND(z4, FP51_VEC_MASK);
    z6 = VADD(z6, VSRA(z5, FP51_RADIX));  z5 = VAND(z5, FP51_VEC_MASK);
    z7 = VADD(z7, VSRA(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z8 = VADD(z8, VSRA(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z9 = VADD(z9, VSRA(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z10 = VADD(z10, VSRA(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z11 = VADD(z11, VSRA(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z12 = VADD(z12, VSRA(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z13 = VADD(z13, VSRA(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z14 = VADD(z14, VSRA(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z15 = VADD(z15, VSRA(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z16 = VADD(z16, VSRA(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z17 = VADD(z17, VSRA(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z18 = VADD(z18, VSRA(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);
    z19 = VADD(z19, VSRA(z18, FP51_RADIX));  z18 = VAND(z18, FP51_VEC_MASK);
    z20 = VADD(z20, VSRA(z19, FP51_RADIX));  z19 = VAND(z19, FP51_VEC_MASK);
    z21 = VADD(z21, VSRA(z20, FP51_RADIX));  z20 = VAND(z20, FP51_VEC_MASK);
    z22 = VADD(z22, VSRA(z21, FP51_RADIX));  z21 = VAND(z21, FP51_VEC_MASK);
    z23 = VADD(z23, VSRA(z22, FP51_RADIX));  z22 = VAND(z22, FP51_VEC_MASK);
    z24 = VADD(z24, VSRA(z23, FP51_RADIX));  z23 = VAND(z23, FP51_VEC_MASK);
    z25 = VADD(z25, VSRA(z24, FP51_RADIX));  z24 = VAND(z24, FP51_VEC_MASK);
    z26 = VADD(z26, VSRA(z25, FP51_RADIX));  z25 = VAND(z25, FP51_VEC_MASK);
    z27 = VADD(z27, VSRA(z26, FP51_RADIX));  z26 = VAND(z26, FP51_VEC_MASK);
    z28 = VADD(z28, VSRA(z27, FP51_RADIX));  z27 = VAND(z27, FP51_VEC_MASK);
    z29 = VADD(z29, VSRA(z28, FP51_RADIX));  z28 = VAND(z28, FP51_VEC_MASK);
    z30 = VADD(z30, VSRA(z29, FP51_RADIX));  z29 = VAND(z29, FP51_VEC_MASK);
    z31 = VADD(z31, VSRA(z30, FP51_RADIX));  z30 = VAND(z30, FP51_VEC_MASK);
    z32 = VADD(z32, VSRA(z31, FP51_RADIX));  z31 = VAND(z31, FP51_VEC_MASK);
    z33 = VADD(z33, VSRA(z32, FP51_RADIX));  z32 = VAND(z32, FP51_VEC_MASK);
    z34 = VADD(z34, VSRA(z33, FP51_RADIX));  z33 = VAND(z33, FP51_VEC_MASK);
    smask = VSRA(z34, 63);
    z17 = VADD(z17, VAND(VSET1(P51[0]), smask));
    z18 = VADD(z18, VAND(VSET1(P51[1]), smask));
    z19 = VADD(z19, VAND(VSET1(P51[2]), smask));
    z20 = VADD(z20, VAND(VSET1(P51[3]), smask));
    z21 = VADD(z21, VAND(VSET1(P51[4]), smask));
    z22 = VADD(z22, VAND(VSET1(P51[5]), smask));
    z23 = VADD(z23, VAND(VSET1(P51[6]), smask));
    z24 = VADD(z24, VAND(VSET1(P51[7]), smask));
    z25 = VADD(z25, VAND(VSET1(P51[8]), smask));
    z26 = VADD(z26, VAND(VSET1(P51[9]), smask));
    z27 = VADD(z27, VAND(VSET1(P51[10]), smask));
    z28 = VADD(z28, VAND(VSET1(P51[11]), smask));
    z29 = VADD(z29, VAND(VSET1(P51[12]), smask));
    z30 = VADD(z30, VAND(VSET1(P51[13]), smask));
    z31 = VADD(z31, VAND(VSET1(P51[14]), smask));
    z32 = VADD(z32, VAND(VSET1(P51[15]), smask));
    z33 = VADD(z33, VAND(VSET1(P51[16]), smask));

    __m512i u;
    __m512i h6 = VZERO, h7 = VZERO, h8 = VZERO, h9 = VZERO, h10 = VZERO;
    __m512i h11 = VZERO, h12 = VZERO, h13 = VZERO, h14 = VZERO, h15 = VZERO;
    __m512i h16 = VZERO, h17 = VZERO, h18 = VZERO, h19 = VZERO, h20 = VZERO;
    __m512i h21 = VZERO, h22 = VZERO, h23 = VZERO, h24 = VZERO, h25 = VZERO;
    __m512i h26 = VZERO, h27 = VZERO, h28 = VZERO, h29 = VZERO, h30 = VZERO;
    __m512i h31 = VZERO, h32 = VZERO, h33 = VZERO;
    const __m512i pc0 = VSET1(P51[5] + 1), pc1 = VSET1(P51[6]), pc2 = VSET1(P51[7]);
    const __m512i pc3 = VSET1(P51[8]), pc4 = VSET1(P51[9]), pc5 = VSET1(P51[10]);
    const __m512i pc6 = VSET1(P51[11]), pc7 = VSET1(P51[12]), pc8 = VSET1(P51[13]);
    const __m512i pc9 = VSET1(P51[14]), pc10 = VSET1(P51[15]), pc11 = VSET1(P51[16]);

    /* P863 RADIX-51 Montgomery fold with p+1, starting at limb +5. */

    u = VAND(z0, FP51_VEC_MASK);
    z5 = VMACLO(z5, u, pc0);  h6 = VMACHI51(h6, u, pc0);
    z6 = VMACLO(z6, u, pc1);  h7 = VMACHI51(h7, u, pc1);
    z7 = VMACLO(z7, u, pc2);  h8 = VMACHI51(h8, u, pc2);
    z8 = VMACLO(z8, u, pc3);  h9 = VMACHI51(h9, u, pc3);
    z9 = VMACLO(z9, u, pc4);  h10 = VMACHI51(h10, u, pc4);
    z10 = VMACLO(z10, u, pc5);  h11 = VMACHI51(h11, u, pc5);
    z11 = VMACLO(z11, u, pc6);  h12 = VMACHI51(h12, u, pc6);
    z12 = VMACLO(z12, u, pc7);  h13 = VMACHI51(h13, u, pc7);
    z13 = VMACLO(z13, u, pc8);  h14 = VMACHI51(h14, u, pc8);
    z14 = VMACLO(z14, u, pc9);  h15 = VMACHI51(h15, u, pc9);
    z15 = VMACLO(z15, u, pc10);  h16 = VMACHI51(h16, u, pc10);
    z16 = VMACLO(z16, u, pc11);  h17 = VMACHI51(h17, u, pc11);
    z6 = VADD(z6, VSHR(z5, FP51_RADIX));  z5 = VAND(z5, FP51_VEC_MASK);
    z6 = VADD(z6, h6);

    u = VAND(z1, FP51_VEC_MASK);
    z6 = VMACLO(z6, u, pc0);  h7 = VMACHI51(h7, u, pc0);
    z7 = VMACLO(z7, u, pc1);  h8 = VMACHI51(h8, u, pc1);
    z8 = VMACLO(z8, u, pc2);  h9 = VMACHI51(h9, u, pc2);
    z9 = VMACLO(z9, u, pc3);  h10 = VMACHI51(h10, u, pc3);
    z10 = VMACLO(z10, u, pc4);  h11 = VMACHI51(h11, u, pc4);
    z11 = VMACLO(z11, u, pc5);  h12 = VMACHI51(h12, u, pc5);
    z12 = VMACLO(z12, u, pc6);  h13 = VMACHI51(h13, u, pc6);
    z13 = VMACLO(z13, u, pc7);  h14 = VMACHI51(h14, u, pc7);
    z14 = VMACLO(z14, u, pc8);  h15 = VMACHI51(h15, u, pc8);
    z15 = VMACLO(z15, u, pc9);  h16 = VMACHI51(h16, u, pc9);
    z16 = VMACLO(z16, u, pc10);  h17 = VMACHI51(h17, u, pc10);
    z17 = VMACLO(z17, u, pc11);  h18 = VMACHI51(h18, u, pc11);
    z7 = VADD(z7, VSHR(z6, FP51_RADIX));  z6 = VAND(z6, FP51_VEC_MASK);
    z7 = VADD(z7, h7);

    u = VAND(z2, FP51_VEC_MASK);
    z7 = VMACLO(z7, u, pc0);  h8 = VMACHI51(h8, u, pc0);
    z8 = VMACLO(z8, u, pc1);  h9 = VMACHI51(h9, u, pc1);
    z9 = VMACLO(z9, u, pc2);  h10 = VMACHI51(h10, u, pc2);
    z10 = VMACLO(z10, u, pc3);  h11 = VMACHI51(h11, u, pc3);
    z11 = VMACLO(z11, u, pc4);  h12 = VMACHI51(h12, u, pc4);
    z12 = VMACLO(z12, u, pc5);  h13 = VMACHI51(h13, u, pc5);
    z13 = VMACLO(z13, u, pc6);  h14 = VMACHI51(h14, u, pc6);
    z14 = VMACLO(z14, u, pc7);  h15 = VMACHI51(h15, u, pc7);
    z15 = VMACLO(z15, u, pc8);  h16 = VMACHI51(h16, u, pc8);
    z16 = VMACLO(z16, u, pc9);  h17 = VMACHI51(h17, u, pc9);
    z17 = VMACLO(z17, u, pc10);  h18 = VMACHI51(h18, u, pc10);
    z18 = VMACLO(z18, u, pc11);  h19 = VMACHI51(h19, u, pc11);
    z8 = VADD(z8, VSHR(z7, FP51_RADIX));  z7 = VAND(z7, FP51_VEC_MASK);
    z8 = VADD(z8, h8);

    u = VAND(z3, FP51_VEC_MASK);
    z8 = VMACLO(z8, u, pc0);  h9 = VMACHI51(h9, u, pc0);
    z9 = VMACLO(z9, u, pc1);  h10 = VMACHI51(h10, u, pc1);
    z10 = VMACLO(z10, u, pc2);  h11 = VMACHI51(h11, u, pc2);
    z11 = VMACLO(z11, u, pc3);  h12 = VMACHI51(h12, u, pc3);
    z12 = VMACLO(z12, u, pc4);  h13 = VMACHI51(h13, u, pc4);
    z13 = VMACLO(z13, u, pc5);  h14 = VMACHI51(h14, u, pc5);
    z14 = VMACLO(z14, u, pc6);  h15 = VMACHI51(h15, u, pc6);
    z15 = VMACLO(z15, u, pc7);  h16 = VMACHI51(h16, u, pc7);
    z16 = VMACLO(z16, u, pc8);  h17 = VMACHI51(h17, u, pc8);
    z17 = VMACLO(z17, u, pc9);  h18 = VMACHI51(h18, u, pc9);
    z18 = VMACLO(z18, u, pc10);  h19 = VMACHI51(h19, u, pc10);
    z19 = VMACLO(z19, u, pc11);  h20 = VMACHI51(h20, u, pc11);
    z9 = VADD(z9, VSHR(z8, FP51_RADIX));  z8 = VAND(z8, FP51_VEC_MASK);
    z9 = VADD(z9, h9);

    u = VAND(z4, FP51_VEC_MASK);
    z9 = VMACLO(z9, u, pc0);  h10 = VMACHI51(h10, u, pc0);
    z10 = VMACLO(z10, u, pc1);  h11 = VMACHI51(h11, u, pc1);
    z11 = VMACLO(z11, u, pc2);  h12 = VMACHI51(h12, u, pc2);
    z12 = VMACLO(z12, u, pc3);  h13 = VMACHI51(h13, u, pc3);
    z13 = VMACLO(z13, u, pc4);  h14 = VMACHI51(h14, u, pc4);
    z14 = VMACLO(z14, u, pc5);  h15 = VMACHI51(h15, u, pc5);
    z15 = VMACLO(z15, u, pc6);  h16 = VMACHI51(h16, u, pc6);
    z16 = VMACLO(z16, u, pc7);  h17 = VMACHI51(h17, u, pc7);
    z17 = VMACLO(z17, u, pc8);  h18 = VMACHI51(h18, u, pc8);
    z18 = VMACLO(z18, u, pc9);  h19 = VMACHI51(h19, u, pc9);
    z19 = VMACLO(z19, u, pc10);  h20 = VMACHI51(h20, u, pc10);
    z20 = VMACLO(z20, u, pc11);  h21 = VMACHI51(h21, u, pc11);
    z10 = VADD(z10, VSHR(z9, FP51_RADIX));  z9 = VAND(z9, FP51_VEC_MASK);
    z10 = VADD(z10, h10);

    u = VAND(z5, FP51_VEC_MASK);
    z10 = VMACLO(z10, u, pc0);  h11 = VMACHI51(h11, u, pc0);
    z11 = VMACLO(z11, u, pc1);  h12 = VMACHI51(h12, u, pc1);
    z12 = VMACLO(z12, u, pc2);  h13 = VMACHI51(h13, u, pc2);
    z13 = VMACLO(z13, u, pc3);  h14 = VMACHI51(h14, u, pc3);
    z14 = VMACLO(z14, u, pc4);  h15 = VMACHI51(h15, u, pc4);
    z15 = VMACLO(z15, u, pc5);  h16 = VMACHI51(h16, u, pc5);
    z16 = VMACLO(z16, u, pc6);  h17 = VMACHI51(h17, u, pc6);
    z17 = VMACLO(z17, u, pc7);  h18 = VMACHI51(h18, u, pc7);
    z18 = VMACLO(z18, u, pc8);  h19 = VMACHI51(h19, u, pc8);
    z19 = VMACLO(z19, u, pc9);  h20 = VMACHI51(h20, u, pc9);
    z20 = VMACLO(z20, u, pc10);  h21 = VMACHI51(h21, u, pc10);
    z21 = VMACLO(z21, u, pc11);  h22 = VMACHI51(h22, u, pc11);
    z11 = VADD(z11, VSHR(z10, FP51_RADIX));  z10 = VAND(z10, FP51_VEC_MASK);
    z11 = VADD(z11, h11);

    u = VAND(z6, FP51_VEC_MASK);
    z11 = VMACLO(z11, u, pc0);  h12 = VMACHI51(h12, u, pc0);
    z12 = VMACLO(z12, u, pc1);  h13 = VMACHI51(h13, u, pc1);
    z13 = VMACLO(z13, u, pc2);  h14 = VMACHI51(h14, u, pc2);
    z14 = VMACLO(z14, u, pc3);  h15 = VMACHI51(h15, u, pc3);
    z15 = VMACLO(z15, u, pc4);  h16 = VMACHI51(h16, u, pc4);
    z16 = VMACLO(z16, u, pc5);  h17 = VMACHI51(h17, u, pc5);
    z17 = VMACLO(z17, u, pc6);  h18 = VMACHI51(h18, u, pc6);
    z18 = VMACLO(z18, u, pc7);  h19 = VMACHI51(h19, u, pc7);
    z19 = VMACLO(z19, u, pc8);  h20 = VMACHI51(h20, u, pc8);
    z20 = VMACLO(z20, u, pc9);  h21 = VMACHI51(h21, u, pc9);
    z21 = VMACLO(z21, u, pc10);  h22 = VMACHI51(h22, u, pc10);
    z22 = VMACLO(z22, u, pc11);  h23 = VMACHI51(h23, u, pc11);
    z12 = VADD(z12, VSHR(z11, FP51_RADIX));  z11 = VAND(z11, FP51_VEC_MASK);
    z12 = VADD(z12, h12);

    u = VAND(z7, FP51_VEC_MASK);
    z12 = VMACLO(z12, u, pc0);  h13 = VMACHI51(h13, u, pc0);
    z13 = VMACLO(z13, u, pc1);  h14 = VMACHI51(h14, u, pc1);
    z14 = VMACLO(z14, u, pc2);  h15 = VMACHI51(h15, u, pc2);
    z15 = VMACLO(z15, u, pc3);  h16 = VMACHI51(h16, u, pc3);
    z16 = VMACLO(z16, u, pc4);  h17 = VMACHI51(h17, u, pc4);
    z17 = VMACLO(z17, u, pc5);  h18 = VMACHI51(h18, u, pc5);
    z18 = VMACLO(z18, u, pc6);  h19 = VMACHI51(h19, u, pc6);
    z19 = VMACLO(z19, u, pc7);  h20 = VMACHI51(h20, u, pc7);
    z20 = VMACLO(z20, u, pc8);  h21 = VMACHI51(h21, u, pc8);
    z21 = VMACLO(z21, u, pc9);  h22 = VMACHI51(h22, u, pc9);
    z22 = VMACLO(z22, u, pc10);  h23 = VMACHI51(h23, u, pc10);
    z23 = VMACLO(z23, u, pc11);  h24 = VMACHI51(h24, u, pc11);
    z13 = VADD(z13, VSHR(z12, FP51_RADIX));  z12 = VAND(z12, FP51_VEC_MASK);
    z13 = VADD(z13, h13);

    u = VAND(z8, FP51_VEC_MASK);
    z13 = VMACLO(z13, u, pc0);  h14 = VMACHI51(h14, u, pc0);
    z14 = VMACLO(z14, u, pc1);  h15 = VMACHI51(h15, u, pc1);
    z15 = VMACLO(z15, u, pc2);  h16 = VMACHI51(h16, u, pc2);
    z16 = VMACLO(z16, u, pc3);  h17 = VMACHI51(h17, u, pc3);
    z17 = VMACLO(z17, u, pc4);  h18 = VMACHI51(h18, u, pc4);
    z18 = VMACLO(z18, u, pc5);  h19 = VMACHI51(h19, u, pc5);
    z19 = VMACLO(z19, u, pc6);  h20 = VMACHI51(h20, u, pc6);
    z20 = VMACLO(z20, u, pc7);  h21 = VMACHI51(h21, u, pc7);
    z21 = VMACLO(z21, u, pc8);  h22 = VMACHI51(h22, u, pc8);
    z22 = VMACLO(z22, u, pc9);  h23 = VMACHI51(h23, u, pc9);
    z23 = VMACLO(z23, u, pc10);  h24 = VMACHI51(h24, u, pc10);
    z24 = VMACLO(z24, u, pc11);  h25 = VMACHI51(h25, u, pc11);
    z14 = VADD(z14, VSHR(z13, FP51_RADIX));  z13 = VAND(z13, FP51_VEC_MASK);
    z14 = VADD(z14, h14);

    u = VAND(z9, FP51_VEC_MASK);
    z14 = VMACLO(z14, u, pc0);  h15 = VMACHI51(h15, u, pc0);
    z15 = VMACLO(z15, u, pc1);  h16 = VMACHI51(h16, u, pc1);
    z16 = VMACLO(z16, u, pc2);  h17 = VMACHI51(h17, u, pc2);
    z17 = VMACLO(z17, u, pc3);  h18 = VMACHI51(h18, u, pc3);
    z18 = VMACLO(z18, u, pc4);  h19 = VMACHI51(h19, u, pc4);
    z19 = VMACLO(z19, u, pc5);  h20 = VMACHI51(h20, u, pc5);
    z20 = VMACLO(z20, u, pc6);  h21 = VMACHI51(h21, u, pc6);
    z21 = VMACLO(z21, u, pc7);  h22 = VMACHI51(h22, u, pc7);
    z22 = VMACLO(z22, u, pc8);  h23 = VMACHI51(h23, u, pc8);
    z23 = VMACLO(z23, u, pc9);  h24 = VMACHI51(h24, u, pc9);
    z24 = VMACLO(z24, u, pc10);  h25 = VMACHI51(h25, u, pc10);
    z25 = VMACLO(z25, u, pc11);  h26 = VMACHI51(h26, u, pc11);
    z15 = VADD(z15, VSHR(z14, FP51_RADIX));  z14 = VAND(z14, FP51_VEC_MASK);
    z15 = VADD(z15, h15);

    u = VAND(z10, FP51_VEC_MASK);
    z15 = VMACLO(z15, u, pc0);  h16 = VMACHI51(h16, u, pc0);
    z16 = VMACLO(z16, u, pc1);  h17 = VMACHI51(h17, u, pc1);
    z17 = VMACLO(z17, u, pc2);  h18 = VMACHI51(h18, u, pc2);
    z18 = VMACLO(z18, u, pc3);  h19 = VMACHI51(h19, u, pc3);
    z19 = VMACLO(z19, u, pc4);  h20 = VMACHI51(h20, u, pc4);
    z20 = VMACLO(z20, u, pc5);  h21 = VMACHI51(h21, u, pc5);
    z21 = VMACLO(z21, u, pc6);  h22 = VMACHI51(h22, u, pc6);
    z22 = VMACLO(z22, u, pc7);  h23 = VMACHI51(h23, u, pc7);
    z23 = VMACLO(z23, u, pc8);  h24 = VMACHI51(h24, u, pc8);
    z24 = VMACLO(z24, u, pc9);  h25 = VMACHI51(h25, u, pc9);
    z25 = VMACLO(z25, u, pc10);  h26 = VMACHI51(h26, u, pc10);
    z26 = VMACLO(z26, u, pc11);  h27 = VMACHI51(h27, u, pc11);
    z16 = VADD(z16, VSHR(z15, FP51_RADIX));  z15 = VAND(z15, FP51_VEC_MASK);
    z16 = VADD(z16, h16);

    u = VAND(z11, FP51_VEC_MASK);
    z16 = VMACLO(z16, u, pc0);  h17 = VMACHI51(h17, u, pc0);
    z17 = VMACLO(z17, u, pc1);  h18 = VMACHI51(h18, u, pc1);
    z18 = VMACLO(z18, u, pc2);  h19 = VMACHI51(h19, u, pc2);
    z19 = VMACLO(z19, u, pc3);  h20 = VMACHI51(h20, u, pc3);
    z20 = VMACLO(z20, u, pc4);  h21 = VMACHI51(h21, u, pc4);
    z21 = VMACLO(z21, u, pc5);  h22 = VMACHI51(h22, u, pc5);
    z22 = VMACLO(z22, u, pc6);  h23 = VMACHI51(h23, u, pc6);
    z23 = VMACLO(z23, u, pc7);  h24 = VMACHI51(h24, u, pc7);
    z24 = VMACLO(z24, u, pc8);  h25 = VMACHI51(h25, u, pc8);
    z25 = VMACLO(z25, u, pc9);  h26 = VMACHI51(h26, u, pc9);
    z26 = VMACLO(z26, u, pc10);  h27 = VMACHI51(h27, u, pc10);
    z27 = VMACLO(z27, u, pc11);  h28 = VMACHI51(h28, u, pc11);
    z17 = VADD(z17, VSHR(z16, FP51_RADIX));  z16 = VAND(z16, FP51_VEC_MASK);
    z17 = VADD(z17, h17);

    u = VAND(z12, FP51_VEC_MASK);
    z17 = VMACLO(z17, u, pc0);  h18 = VMACHI51(h18, u, pc0);
    z18 = VMACLO(z18, u, pc1);  h19 = VMACHI51(h19, u, pc1);
    z19 = VMACLO(z19, u, pc2);  h20 = VMACHI51(h20, u, pc2);
    z20 = VMACLO(z20, u, pc3);  h21 = VMACHI51(h21, u, pc3);
    z21 = VMACLO(z21, u, pc4);  h22 = VMACHI51(h22, u, pc4);
    z22 = VMACLO(z22, u, pc5);  h23 = VMACHI51(h23, u, pc5);
    z23 = VMACLO(z23, u, pc6);  h24 = VMACHI51(h24, u, pc6);
    z24 = VMACLO(z24, u, pc7);  h25 = VMACHI51(h25, u, pc7);
    z25 = VMACLO(z25, u, pc8);  h26 = VMACHI51(h26, u, pc8);
    z26 = VMACLO(z26, u, pc9);  h27 = VMACHI51(h27, u, pc9);
    z27 = VMACLO(z27, u, pc10);  h28 = VMACHI51(h28, u, pc10);
    z28 = VMACLO(z28, u, pc11);  h29 = VMACHI51(h29, u, pc11);
    z18 = VADD(z18, VSHR(z17, FP51_RADIX));  z17 = VAND(z17, FP51_VEC_MASK);
    z18 = VADD(z18, h18);

    u = VAND(z13, FP51_VEC_MASK);
    z18 = VMACLO(z18, u, pc0);  h19 = VMACHI51(h19, u, pc0);
    z19 = VMACLO(z19, u, pc1);  h20 = VMACHI51(h20, u, pc1);
    z20 = VMACLO(z20, u, pc2);  h21 = VMACHI51(h21, u, pc2);
    z21 = VMACLO(z21, u, pc3);  h22 = VMACHI51(h22, u, pc3);
    z22 = VMACLO(z22, u, pc4);  h23 = VMACHI51(h23, u, pc4);
    z23 = VMACLO(z23, u, pc5);  h24 = VMACHI51(h24, u, pc5);
    z24 = VMACLO(z24, u, pc6);  h25 = VMACHI51(h25, u, pc6);
    z25 = VMACLO(z25, u, pc7);  h26 = VMACHI51(h26, u, pc7);
    z26 = VMACLO(z26, u, pc8);  h27 = VMACHI51(h27, u, pc8);
    z27 = VMACLO(z27, u, pc9);  h28 = VMACHI51(h28, u, pc9);
    z28 = VMACLO(z28, u, pc10);  h29 = VMACHI51(h29, u, pc10);
    z29 = VMACLO(z29, u, pc11);  h30 = VMACHI51(h30, u, pc11);
    z19 = VADD(z19, VSHR(z18, FP51_RADIX));  z18 = VAND(z18, FP51_VEC_MASK);
    z19 = VADD(z19, h19);

    u = VAND(z14, FP51_VEC_MASK);
    z19 = VMACLO(z19, u, pc0);  h20 = VMACHI51(h20, u, pc0);
    z20 = VMACLO(z20, u, pc1);  h21 = VMACHI51(h21, u, pc1);
    z21 = VMACLO(z21, u, pc2);  h22 = VMACHI51(h22, u, pc2);
    z22 = VMACLO(z22, u, pc3);  h23 = VMACHI51(h23, u, pc3);
    z23 = VMACLO(z23, u, pc4);  h24 = VMACHI51(h24, u, pc4);
    z24 = VMACLO(z24, u, pc5);  h25 = VMACHI51(h25, u, pc5);
    z25 = VMACLO(z25, u, pc6);  h26 = VMACHI51(h26, u, pc6);
    z26 = VMACLO(z26, u, pc7);  h27 = VMACHI51(h27, u, pc7);
    z27 = VMACLO(z27, u, pc8);  h28 = VMACHI51(h28, u, pc8);
    z28 = VMACLO(z28, u, pc9);  h29 = VMACHI51(h29, u, pc9);
    z29 = VMACLO(z29, u, pc10);  h30 = VMACHI51(h30, u, pc10);
    z30 = VMACLO(z30, u, pc11);  h31 = VMACHI51(h31, u, pc11);
    z20 = VADD(z20, VSHR(z19, FP51_RADIX));  z19 = VAND(z19, FP51_VEC_MASK);
    z20 = VADD(z20, h20);

    u = VAND(z15, FP51_VEC_MASK);
    z20 = VMACLO(z20, u, pc0);  h21 = VMACHI51(h21, u, pc0);
    z21 = VMACLO(z21, u, pc1);  h22 = VMACHI51(h22, u, pc1);
    z22 = VMACLO(z22, u, pc2);  h23 = VMACHI51(h23, u, pc2);
    z23 = VMACLO(z23, u, pc3);  h24 = VMACHI51(h24, u, pc3);
    z24 = VMACLO(z24, u, pc4);  h25 = VMACHI51(h25, u, pc4);
    z25 = VMACLO(z25, u, pc5);  h26 = VMACHI51(h26, u, pc5);
    z26 = VMACLO(z26, u, pc6);  h27 = VMACHI51(h27, u, pc6);
    z27 = VMACLO(z27, u, pc7);  h28 = VMACHI51(h28, u, pc7);
    z28 = VMACLO(z28, u, pc8);  h29 = VMACHI51(h29, u, pc8);
    z29 = VMACLO(z29, u, pc9);  h30 = VMACHI51(h30, u, pc9);
    z30 = VMACLO(z30, u, pc10);  h31 = VMACHI51(h31, u, pc10);
    z31 = VMACLO(z31, u, pc11);  h32 = VMACHI51(h32, u, pc11);
    z21 = VADD(z21, VSHR(z20, FP51_RADIX));  z20 = VAND(z20, FP51_VEC_MASK);
    z21 = VADD(z21, h21);

    u = VAND(z16, FP51_VEC_MASK);
    z21 = VMACLO(z21, u, pc0);  h22 = VMACHI51(h22, u, pc0);
    z22 = VMACLO(z22, u, pc1);  h23 = VMACHI51(h23, u, pc1);
    z23 = VMACLO(z23, u, pc2);  h24 = VMACHI51(h24, u, pc2);
    z24 = VMACLO(z24, u, pc3);  h25 = VMACHI51(h25, u, pc3);
    z25 = VMACLO(z25, u, pc4);  h26 = VMACHI51(h26, u, pc4);
    z26 = VMACLO(z26, u, pc5);  h27 = VMACHI51(h27, u, pc5);
    z27 = VMACLO(z27, u, pc6);  h28 = VMACHI51(h28, u, pc6);
    z28 = VMACLO(z28, u, pc7);  h29 = VMACHI51(h29, u, pc7);
    z29 = VMACLO(z29, u, pc8);  h30 = VMACHI51(h30, u, pc8);
    z30 = VMACLO(z30, u, pc9);  h31 = VMACHI51(h31, u, pc9);
    z31 = VMACLO(z31, u, pc10);  h32 = VMACHI51(h32, u, pc10);
    z32 = VMACLO(z32, u, pc11);  h33 = VMACHI51(h33, u, pc11);
    z22 = VADD(z22, VSHR(z21, FP51_RADIX));  z21 = VAND(z21, FP51_VEC_MASK);
    z22 = VADD(z22, h22);

    z23 = VADD(z23, VSHR(z22, FP51_RADIX));  z22 = VAND(z22, FP51_VEC_MASK);
    z23 = VADD(z23, h23);
    z24 = VADD(z24, VSHR(z23, FP51_RADIX));  z23 = VAND(z23, FP51_VEC_MASK);
    z24 = VADD(z24, h24);
    z25 = VADD(z25, VSHR(z24, FP51_RADIX));  z24 = VAND(z24, FP51_VEC_MASK);
    z25 = VADD(z25, h25);
    z26 = VADD(z26, VSHR(z25, FP51_RADIX));  z25 = VAND(z25, FP51_VEC_MASK);
    z26 = VADD(z26, h26);
    z27 = VADD(z27, VSHR(z26, FP51_RADIX));  z26 = VAND(z26, FP51_VEC_MASK);
    z27 = VADD(z27, h27);
    z28 = VADD(z28, VSHR(z27, FP51_RADIX));  z27 = VAND(z27, FP51_VEC_MASK);
    z28 = VADD(z28, h28);
    z29 = VADD(z29, VSHR(z28, FP51_RADIX));  z28 = VAND(z28, FP51_VEC_MASK);
    z29 = VADD(z29, h29);
    z30 = VADD(z30, VSHR(z29, FP51_RADIX));  z29 = VAND(z29, FP51_VEC_MASK);
    z30 = VADD(z30, h30);
    z31 = VADD(z31, VSHR(z30, FP51_RADIX));  z30 = VAND(z30, FP51_VEC_MASK);
    z31 = VADD(z31, h31);
    z32 = VADD(z32, VSHR(z31, FP51_RADIX));  z31 = VAND(z31, FP51_VEC_MASK);
    z32 = VADD(z32, h32);
    z33 = VADD(z33, VSHR(z32, FP51_RADIX));  z32 = VAND(z32, FP51_VEC_MASK);
    z33 = VADD(z33, h33);
    z34 = VADD(z34, VSHR(z33, FP51_RADIX));  z33 = VAND(z33, FP51_VEC_MASK);
    z34 = VAND(z34, FP51_VEC_MASK);

    r->zmm[0] = VMBLEND(MASK_HI, z17, z26);
    r->zmm[1] = VMBLEND(MASK_HI, z18, z27);
    r->zmm[2] = VMBLEND(MASK_HI, z19, z28);
    r->zmm[3] = VMBLEND(MASK_HI, z20, z29);
    r->zmm[4] = VMBLEND(MASK_HI, z21, z30);
    r->zmm[5] = VMBLEND(MASK_HI, z22, z31);
    r->zmm[6] = VMBLEND(MASK_HI, z23, z32);
    r->zmm[7] = VMBLEND(MASK_HI, z24, z33);
    r->zmm[8] = _mm512_maskz_mov_epi64(MASK_LO, z25);
}

void
fp4_51_mul(fp4_51 *r, const fp4_51 *a, const fp4_51 *b)
{
    __m512i z[FP51_PRODUCT_LIMBS];
    __m512i h[FP51_PRODUCT_HIGH_LIMBS];

    fp4_51_product_raw(z, h, a, b);
    for (int i = 0; i < FP51_PRODUCT_HIGH_LIMBS; i++) {
        z[i + 1] = VADD(z[i + 1], h[i]);
    }
    fp4_51_redc(r, z);
}

void
fp4_51_sqr(fp4_51 *r, const fp4_51 *a)
{
    __m512i z[FP51_PRODUCT_LIMBS];
    __m512i h[FP51_PRODUCT_HIGH_LIMBS];

    fp4_51_sqr_product_raw(z, h, a);
    for (int i = 0; i < FP51_PRODUCT_HIGH_LIMBS; i++) {
        z[i + 1] = VADD(z[i + 1], h[i]);
    }
    fp4_51_redc(r, z);
}

void
fp4_51_cond_subp(fp4_51 *r, const fp4_51 *a)
{
    fp51_t lane[4];

    fp4_51_unpack(lane, a);
    for (int i = 0; i < 4; i++) {
        fp51_cond_sub_p(lane[i]);
        fp51_cond_sub_p(lane[i]);
    }
    fp4_51_pack(r, lane);
}

void
fp4_51_add_raw(fp4_51 *r, const fp4_51 *a, const fp4_51 *b)
{
    const __m512i pair_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    __m512i u, v;
    __m512i carry = VZERO;
    __m512i l0, l1, l2, l3, l4;
    __m512i l5, l6, l7, l8;

    u = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[0]);  u = VOR(u, VPERMV(pair_idx, u));
    v = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[0]);  v = VOR(v, VPERMV(pair_idx, v));
    l0 = VADD(VADD(u, v), carry);
    carry = VSHR(l0, FP51_RADIX);  l0 = VAND(l0, FP51_VEC_MASK);

    u = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[1]);  u = VOR(u, VPERMV(pair_idx, u));
    v = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[1]);  v = VOR(v, VPERMV(pair_idx, v));
    l1 = VADD(VADD(u, v), carry);
    carry = VSHR(l1, FP51_RADIX);  l1 = VAND(l1, FP51_VEC_MASK);

    u = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[2]);  u = VOR(u, VPERMV(pair_idx, u));
    v = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[2]);  v = VOR(v, VPERMV(pair_idx, v));
    l2 = VADD(VADD(u, v), carry);
    carry = VSHR(l2, FP51_RADIX);  l2 = VAND(l2, FP51_VEC_MASK);

    u = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[3]);  u = VOR(u, VPERMV(pair_idx, u));
    v = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[3]);  v = VOR(v, VPERMV(pair_idx, v));
    l3 = VADD(VADD(u, v), carry);
    carry = VSHR(l3, FP51_RADIX);  l3 = VAND(l3, FP51_VEC_MASK);

    u = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[4]);  u = VOR(u, VPERMV(pair_idx, u));
    v = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[4]);  v = VOR(v, VPERMV(pair_idx, v));
    l4 = VADD(VADD(u, v), carry);
    carry = VSHR(l4, FP51_RADIX);  l4 = VAND(l4, FP51_VEC_MASK);

    u = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[5]);  u = VOR(u, VPERMV(pair_idx, u));
    v = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[5]);  v = VOR(v, VPERMV(pair_idx, v));
    l5 = VADD(VADD(u, v), carry);
    carry = VSHR(l5, FP51_RADIX);  l5 = VAND(l5, FP51_VEC_MASK);

    u = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[6]);  u = VOR(u, VPERMV(pair_idx, u));
    v = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[6]);  v = VOR(v, VPERMV(pair_idx, v));
    l6 = VADD(VADD(u, v), carry);
    carry = VSHR(l6, FP51_RADIX);  l6 = VAND(l6, FP51_VEC_MASK);

    u = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[7]);  u = VOR(u, VPERMV(pair_idx, u));
    v = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[7]);  v = VOR(v, VPERMV(pair_idx, v));
    l7 = VADD(VADD(u, v), carry);
    carry = VSHR(l7, FP51_RADIX);  l7 = VAND(l7, FP51_VEC_MASK);

    u = _mm512_maskz_mov_epi64(MASK_LO, a->zmm[8]);  u = VOR(u, VPERMV(pair_idx, u));
    v = _mm512_maskz_mov_epi64(MASK_LO, b->zmm[8]);  v = VOR(v, VPERMV(pair_idx, v));
    l8 = VADD(VADD(u, v), carry);
    carry = VSHR(l8, FP51_RADIX);  l8 = VAND(l8, FP51_VEC_MASK);

    u = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[0]);  u = VOR(u, VPERMV(pair_idx, u));
    v = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[0]);  v = VOR(v, VPERMV(pair_idx, v));
    u = VADD(VADD(u, v), carry);
    carry = VSHR(u, FP51_RADIX);  u = VAND(u, FP51_VEC_MASK);
    r->zmm[0] = VMBLEND(MASK_HI, l0, u);

    u = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[1]);  u = VOR(u, VPERMV(pair_idx, u));
    v = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[1]);  v = VOR(v, VPERMV(pair_idx, v));
    u = VADD(VADD(u, v), carry);
    carry = VSHR(u, FP51_RADIX);  u = VAND(u, FP51_VEC_MASK);
    r->zmm[1] = VMBLEND(MASK_HI, l1, u);

    u = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[2]);  u = VOR(u, VPERMV(pair_idx, u));
    v = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[2]);  v = VOR(v, VPERMV(pair_idx, v));
    u = VADD(VADD(u, v), carry);
    carry = VSHR(u, FP51_RADIX);  u = VAND(u, FP51_VEC_MASK);
    r->zmm[2] = VMBLEND(MASK_HI, l2, u);

    u = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[3]);  u = VOR(u, VPERMV(pair_idx, u));
    v = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[3]);  v = VOR(v, VPERMV(pair_idx, v));
    u = VADD(VADD(u, v), carry);
    carry = VSHR(u, FP51_RADIX);  u = VAND(u, FP51_VEC_MASK);
    r->zmm[3] = VMBLEND(MASK_HI, l3, u);

    u = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[4]);  u = VOR(u, VPERMV(pair_idx, u));
    v = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[4]);  v = VOR(v, VPERMV(pair_idx, v));
    u = VADD(VADD(u, v), carry);
    carry = VSHR(u, FP51_RADIX);  u = VAND(u, FP51_VEC_MASK);
    r->zmm[4] = VMBLEND(MASK_HI, l4, u);

    u = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[5]);  u = VOR(u, VPERMV(pair_idx, u));
    v = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[5]);  v = VOR(v, VPERMV(pair_idx, v));
    u = VADD(VADD(u, v), carry);
    carry = VSHR(u, FP51_RADIX);  u = VAND(u, FP51_VEC_MASK);
    r->zmm[5] = VMBLEND(MASK_HI, l5, u);

    u = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[6]);  u = VOR(u, VPERMV(pair_idx, u));
    v = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[6]);  v = VOR(v, VPERMV(pair_idx, v));
    u = VADD(VADD(u, v), carry);
    carry = VSHR(u, FP51_RADIX);  u = VAND(u, FP51_VEC_MASK);
    r->zmm[6] = VMBLEND(MASK_HI, l6, u);

    u = _mm512_maskz_mov_epi64(MASK_HI, a->zmm[7]);  u = VOR(u, VPERMV(pair_idx, u));
    v = _mm512_maskz_mov_epi64(MASK_HI, b->zmm[7]);  v = VOR(v, VPERMV(pair_idx, v));
    u = VADD(VADD(u, v), carry);
    carry = VSHR(u, FP51_RADIX);  u = VAND(u, FP51_VEC_MASK);
    r->zmm[7] = VMBLEND(MASK_HI, l7, u);

    r->zmm[8] = _mm512_maskz_mov_epi64(MASK_LO, l8);
}

void
fp4_51_add(fp4_51 *r, const fp4_51 *a, const fp4_51 *b)
{
    fp4_51_add_raw(r, a, b);
    fp4_51_cond_subp(r, r);
}

__mmask8
fp4_51_sub_raw(fp4_51 *r, const fp4_51 *a, const fp4_51 *b)
{
    fp51_t aa[4], bb[4], rr[4];
    __mmask8 borrow_pair = 0;

    fp4_51_unpack(aa, a);
    fp4_51_unpack(bb, b);
    for (int i = 0; i < 4; i++) {
        const uint64_t borrow = fp51_sub_limbs(rr[i], aa[i], bb[i]);
        if (borrow != 0) {
            borrow_pair |= (__mmask8)(0x3u << (2 * i));
        }
    }
    fp4_51_pack(r, rr);
    return borrow_pair;
}

void
fp4_51_cond_addp(fp4_51 *r, __mmask8 add_mask_pair)
{
    fp51_t lane[4], t;

    fp4_51_unpack(lane, r);
    for (int i = 0; i < 4; i++) {
        if ((add_mask_pair & (0x3u << (2 * i))) != 0) {
            fp51_add_const(t, lane[i], P51);
            fp51_copy(lane[i], t);
        }
    }
    fp4_51_pack(r, lane);
}

void
fp4_51_sub(fp4_51 *r, const fp4_51 *a, const fp4_51 *b)
{
    const __mmask8 borrow_pair = fp4_51_sub_raw(r, a, b);

    fp4_51_cond_addp(r, borrow_pair);
    fp4_51_cond_subp(r, r);
}
