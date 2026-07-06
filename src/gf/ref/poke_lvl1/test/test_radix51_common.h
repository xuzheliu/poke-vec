#ifndef TEST_RADIX51_COMMON_H
#define TEST_RADIX51_COMMON_H

#include "fp2.h"
#include "fp2_r51_vec.h"

#include <stdint.h>
#include <stdio.h>
#include <string.h>

static int
r51_fp_equal(const fp_t *a, const fp_t *b)
{
    for (size_t i = 0; i < NWORDS_FIELD; i++) {
        if ((*a)[i] != (*b)[i]) {
            return 0;
        }
    }
    return 1;
}

static int
r51_fp2_equal(const fp2_t *a, const fp2_t *b)
{
    return r51_fp_equal(&a->re, &b->re) && r51_fp_equal(&a->im, &b->im);
}

static void
r51_set_fp(fp_t *x, uint64_t seed)
{
    fp_t t0, t1;

    fp_set_small(x, (digit_t)(seed & 0xffffffffu));
    fp_set_small(&t0, (digit_t)((seed >> 32) & 0xffffffffu));
    fp_set_small(&t1, (digit_t)((seed * 0x9e3779b97f4a7c15ULL) >> 32));
    fp_add(x, x, &t0);
    fp_mul(x, x, &t1);
}

static void
r51_set_fp2(fp2_t *x, uint64_t seed)
{
    r51_set_fp(&x->re, seed ^ 0x243f6a8885a308d3ULL);
    r51_set_fp(&x->im, seed ^ 0x13198a2e03707344ULL);
}

static void
r51_copy(fp51_t dst, const fp51_t src)
{
    memcpy(dst, src, sizeof(fp51_t));
}

static void
r51_to64(fp_t *dst, const fp51_t *src)
{
    __uint128_t acc = 0;
    unsigned acc_bits = 0;
    unsigned out = 0;

    for (unsigned i = 0; i < FP51_LIMBS; i++) {
        acc |= ((__uint128_t)(*src)[i]) << acc_bits;
        acc_bits += FP51_RADIX;

        while (acc_bits >= 64 && out < NWORDS_FIELD) {
            (*dst)[out++] = (uint64_t)acc;
            acc >>= 64;
            acc_bits -= 64;
        }
    }

    while (out < NWORDS_FIELD) {
        (*dst)[out++] = (uint64_t)acc;
        acc >>= 64;
    }
    fp_mul(dst, dst, (const fp_t *)&montRdiv51);
}

static void
r51_from64(fp51_t *dst, const fp_t *src)
{
    fp_t tmp;
    __uint128_t acc = 0;
    unsigned acc_bits = 0;
    unsigned out = 0;

    fp_mul(&tmp, src, (const fp_t *)&montRmul51);
    for (unsigned i = 0; i < NWORDS_FIELD; i++) {
        acc |= ((__uint128_t)tmp[i]) << acc_bits;
        acc_bits += 64;

        while (acc_bits >= FP51_RADIX && out < FP51_LIMBS) {
            (*dst)[out++] = (uint64_t)acc & FP51_MASK;
            acc >>= FP51_RADIX;
            acc_bits -= FP51_RADIX;
        }
    }

    while (out < FP51_LIMBS) {
        (*dst)[out++] = (uint64_t)acc & FP51_MASK;
        acc >>= FP51_RADIX;
    }
}

static void
r51_fp2_from64(fp2_51t *dst, const fp2_t *src)
{
    r51_from64(&dst->re, &src->re);
    r51_from64(&dst->im, &src->im);
}

static void
r51_fp2_to64(fp2_t *dst, const fp2_51t *src)
{
    r51_to64(&dst->re, &src->re);
    r51_to64(&dst->im, &src->im);
}

static int
r51_check_fp2(const fp2_t *expected, const fp2_51t *got51, const char *label)
{
    fp2_t got;

    r51_fp2_to64(&got, got51);
    if (!r51_fp2_equal(&got, expected)) {
        printf("[FAIL] %s\n", label);
        return 0;
    }
    return 1;
}

static void
r51_pack_vfp2(vfp2_51 *v, const fp2_51t a[8])
{
    fp51_t re[8], im[8];

    for (int i = 0; i < 8; i++) {
        r51_copy(re[i], a[i].re);
        r51_copy(im[i], a[i].im);
    }

    fp8_51_pack(&v->re, re);
    fp8_51_pack(&v->im, im);
}

static void
r51_unpack_vfp2(fp2_51t out[8], const vfp2_51 *v)
{
    fp51_t re[8], im[8];

    fp8_51_unpack(re, &v->re);
    fp8_51_unpack(im, &v->im);
    for (int i = 0; i < 8; i++) {
        r51_copy(out[i].re, re[i]);
        r51_copy(out[i].im, im[i]);
    }
}

static void
r51_pack_fp2_4x2(fp8_51 *packed, const fp2_51t a[4])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        packed->limb[i] = _SET(a[3].im[i], a[3].re[i],
                               a[2].im[i], a[2].re[i],
                               a[1].im[i], a[1].re[i],
                               a[0].im[i], a[0].re[i]);
    }
}

static void
r51_unpack_fp2_4x2(fp2_51t out[4], const fp8_51 *packed)
{
    uint64_t lane[8];

    for (int i = 0; i < FP51_LIMBS; i++) {
        _mm512_storeu_si512((void *)lane, packed->limb[i]);
        out[0].re[i] = lane[0]; out[0].im[i] = lane[1];
        out[1].re[i] = lane[2]; out[1].im[i] = lane[3];
        out[2].re[i] = lane[4]; out[2].im[i] = lane[5];
        out[3].re[i] = lane[6]; out[3].im[i] = lane[7];
    }
}

static void
r51_pack_fp2_2x2(fp4_51 *packed, const fp2_51t *high, const fp2_51t *low)
{
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        const int hi = i + FP51_PACKED_WORDS;

        packed->zmm[i] = _SET(
            (hi < FP51_LIMBS ? high->im[hi] : 0), high->im[i],
            (hi < FP51_LIMBS ? high->re[hi] : 0), high->re[i],
            (hi < FP51_LIMBS ? low->im[hi] : 0), low->im[i],
            (hi < FP51_LIMBS ? low->re[hi] : 0), low->re[i]);
    }
}

static void
r51_unpack_fp2_2x2(fp2_51t *high, fp2_51t *low, const fp4_51 *packed)
{
    fp51_t lanes[4];

    fp4_51_unpack(lanes, packed);
    r51_copy(low->re, lanes[0]);
    r51_copy(low->im, lanes[1]);
    r51_copy(high->re, lanes[2]);
    r51_copy(high->im, lanes[3]);
}

#endif
