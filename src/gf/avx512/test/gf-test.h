#ifndef POKE_GF_TEST_H
#define POKE_GF_TEST_H

#include "fp2.h"
#include "fpx.h"
#include "fp8-layout.h"

#include <stdint.h>
#include <stdio.h>
#include <string.h>

static int
gf_equal(const fp_t *a, const fp_t *b)
{
    for (size_t i = 0; i < NWORDS_FIELD; i++) {
        if ((*a)[i] != (*b)[i]) {
            return 0;
        }
    }
    return 1;
}

static void
gf_seed(fp_t *x, uint64_t seed)
{
    fp_t t0, t1;

    fp_set_small(x, (digit_t)(seed & 0xffffffffu));
    fp_set_small(&t0, (digit_t)((seed >> 32) & 0xffffffffu));
    fp_set_small(&t1, (digit_t)((seed * 0x9e3779b97f4a7c15ULL) >> 32));
    fp_add(x, x, &t0);
    fp_mul(x, x, &t1);
}

static void
gf_seed2(fp2_t *x, uint64_t seed)
{
    gf_seed(&x->re, seed ^ 0x243f6a8885a308d3ULL);
    gf_seed(&x->im, seed ^ 0x13198a2e03707344ULL);
}

static void
gf_to64(fp_t *dst, const fp_vec_t *src)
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
gf_from64(fp_vec_t *dst, const fp_t *src)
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
gf_from2(fp2_vec_t *dst, const fp2_t *src)
{
    gf_from64(&dst->re, &src->re);
    gf_from64(&dst->im, &src->im);
}

static int
gf_check2(const fp2_t *expected, const fp2_vec_t *got51, const char *label)
{
    fp2_t got;

    for (int i = 0; i < FP51_LIMBS; i++) {
        if (got51->re[i] > FP51_MASK || got51->im[i] > FP51_MASK) {
            printf("[FAIL] %s limb %d exceeds radix-51\n", label, i);
            return 0;
        }
    }
    gf_to64(&got.re, &got51->re);
    gf_to64(&got.im, &got51->im);
    if (!gf_equal(&got.re, &expected->re) || !gf_equal(&got.im, &expected->im)) {
        printf("[FAIL] %s\n", label);
        return 0;
    }
    return 1;
}

/* Lowest to highest lanes hold points 0..7. */
static void
gf_pack8(vfp2_t *v, const fp2_vec_t a[8])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        v->re.limb[i] = VSET(a[7].re[i], a[6].re[i], a[5].re[i], a[4].re[i],
                            a[3].re[i], a[2].re[i], a[1].re[i], a[0].re[i]);
        v->im.limb[i] = VSET(a[7].im[i], a[6].im[i], a[5].im[i], a[4].im[i],
                            a[3].im[i], a[2].im[i], a[1].im[i], a[0].im[i]);
    }
}

static void
gf_unpack8(fp2_vec_t out[8], const vfp2_t *v)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        uint64_t re[8] __attribute__((aligned(64))), im[8] __attribute__((aligned(64)));
        _mm512_storeu_si512(re, v->re.limb[i]);
        _mm512_storeu_si512(im, v->im.limb[i]);
        for (int lane = 0; lane < 8; lane++) {
            out[lane].re[i] = re[lane];
            out[lane].im[i] = im[lane];
        }
    }
}

/* Point 0 occupies the lowest real/imaginary lane pair. */
static void
gf_pack4(fp8_t *packed, const fp2_vec_t a[4])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        packed->limb[i] = _SET(a[3].im[i], a[3].re[i],
                               a[2].im[i], a[2].re[i],
                               a[1].im[i], a[1].re[i],
                               a[0].im[i], a[0].re[i]);
    }
}

static void
gf_unpack4(fp2_vec_t out[4], const fp8_t *packed)
{
    uint64_t lane[8] __attribute__((aligned(64)));

    for (int i = 0; i < FP51_LIMBS; i++) {
        _mm512_storeu_si512((void *)lane, packed->limb[i]);
        out[0].re[i] = lane[0]; out[0].im[i] = lane[1];
        out[1].re[i] = lane[2]; out[1].im[i] = lane[3];
        out[2].re[i] = lane[4]; out[2].im[i] = lane[5];
        out[3].re[i] = lane[6]; out[3].im[i] = lane[7];
    }
}

static void
gf_pack2(fp4_t *packed, const fp2_vec_t *high, const fp2_vec_t *low)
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
gf_unpack2(fp2_vec_t *high, fp2_vec_t *low, const fp4_t *packed)
{
    fp_vec_t lanes[4];

    {
        uint64_t words[8] __attribute__((aligned(64)));
        for (int i = 0; i < FP51_PACKED_WORDS; i++) {
            const int hi = i + FP51_PACKED_WORDS;
            _mm512_storeu_si512((void *)words, packed->zmm[i]);
            for (int j = 0; j < 4; j++) {
                lanes[j][i] = words[2 * j];
                if (hi < FP51_LIMBS) {
                    lanes[j][hi] = words[2 * j + 1];
                }
            }
        }
    }
    memcpy((low->re), (lanes[0]), sizeof(fp_vec_t));
    memcpy((low->im), (lanes[1]), sizeof(fp_vec_t));
    memcpy((high->re), (lanes[2]), sizeof(fp_vec_t));
    memcpy((high->im), (lanes[3]), sizeof(fp_vec_t));
}

#endif
