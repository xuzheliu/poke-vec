#ifndef FP648_R51_VEC_H
#define FP648_R51_VEC_H

#include "fp648_r51_vec_params.h"
#include "../r52p431/include/internal.h"

#include <stdint.h>

#define FP51_PRODUCT_HIGH_LIMBS (FP51_PRODUCT_LIMBS - 2)

#define VMACHI51(X, Y, Z) VADD(VMACHI((X), (Y), (Z)), VMACHI(VZERO, (Y), (Z)))

void fp8_51_load(fp8_51 *r, const uint64_t a[FP51_LIMBS]);
void fp8_51_pack(fp8_51 *r, const fp51_t arr[8]);
void fp8_51_unpack(fp51_t arr[8], const fp8_51 *a);
void fp8_51_product(__m512i z[FP51_PRODUCT_LIMBS], const fp8_51 *a, const fp8_51 *b);
void fp8_51_prod_norm(__m512i z[FP51_PRODUCT_LIMBS]);
void fp8_51_mul(fp8_51 *r, const fp8_51 *a, const fp8_51 *b);
void fp8_51_sqr_product(__m512i z[FP51_PRODUCT_LIMBS], const fp8_51 *a);
void fp8_51_rdc(fp8_51 *r, const __m512i in[FP51_PRODUCT_LIMBS]);
void fp8_51_rdc_signed(fp8_51 *r, const __m512i in[FP51_PRODUCT_LIMBS]);
void fp8_51_rdcsgn(fp8_51 *r, __m512i z[FP51_PRODUCT_LIMBS]);
void fp8_51_sqr(fp8_51 *r, const fp8_51 *a);
void fp4_51_load(fp4_51 *r, const uint64_t scalar[FP51_LIMBS]);
void fp4_51_pack(fp4_51 *r, const fp51_t arr[4]);
void fp4_51_unpack(fp51_t arr[4], const fp4_51 *a);
void fp4_51_product_raw(__m512i z[FP51_PRODUCT_LIMBS],
                        __m512i h[FP51_PRODUCT_HIGH_LIMBS],
                        const fp4_51 *a, const fp4_51 *b);
void fp4_51_product(__m512i z[FP51_PRODUCT_LIMBS], const fp4_51 *a, const fp4_51 *b);
void fp4_51_sqr_product_raw(__m512i z[FP51_PRODUCT_LIMBS],
                            __m512i h[FP51_PRODUCT_HIGH_LIMBS],
                            const fp4_51 *a);
void fp4_51_sqr_product(__m512i z[FP51_PRODUCT_LIMBS], const fp4_51 *a);
void fp4_51_redc(fp4_51 *r, const __m512i in[FP51_PRODUCT_LIMBS]);
void fp4_51_rdc(fp4_51 *r, const __m512i in[FP51_PRODUCT_LIMBS]);
void fp4_51_rdcsgn(fp4_51 *r, __m512i z[FP51_PRODUCT_LIMBS]);
void fp4_51_mul(fp4_51 *r, const fp4_51 *a, const fp4_51 *b);
void fp4_51_sqr(fp4_51 *r, const fp4_51 *a);
void fp4_51_cond_subp(fp4_51 *r, const fp4_51 *a);
void fp4_51_add_raw(fp4_51 *r, const fp4_51 *a, const fp4_51 *b);
void fp4_51_add(fp4_51 *r, const fp4_51 *a, const fp4_51 *b);
__mmask8 fp4_51_sub_raw(fp4_51 *r, const fp4_51 *a, const fp4_51 *b);
void fp4_51_cond_addp(fp4_51 *r, __mmask8 add_mask_pair);
void fp4_51_sub(fp4_51 *r, const fp4_51 *a, const fp4_51 *b);

static inline void
mp8_51_add(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    __m512i c = VZERO;

    for (int i = 0; i < FP51_LIMBS; i++) {
        __m512i t = VADD(VADD(a->limb[i], b->limb[i]), c);
        r->limb[i] = VAND(t, FP51_VEC_MASK);
        c = VSHR(t, FP51_RADIX);
    }
}

static inline void
fp8_51_add_raw(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    mp8_51_add(r, a, b);
}

static inline void
mp8_51_add_const(fp8_51 *r, const fp8_51 *a, const uint64_t cst[FP51_LIMBS])
{
    __m512i c = VZERO;

    for (int i = 0; i < FP51_LIMBS; i++) {
        __m512i t = VADD(VADD(a->limb[i], VSET1(cst[i])), c);
        r->limb[i] = VAND(t, FP51_VEC_MASK);
        c = VSHR(t, FP51_RADIX);
    }
}

static inline void
mp8_51_sub_noborrow(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    __m512i c = VZERO;

    for (int i = 0; i < FP51_LIMBS; i++) {
        const __m512i t = VSUB(VSUB(a->limb[i], b->limb[i]), c);
        c = VSHR(t, 63);
        r->limb[i] = VAND(t, FP51_VEC_MASK);
    }
}

static inline void
fp8_51_sub_add2p(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    fp8_51 t;

    mp8_51_add_const(&t, a, P51_X2);
    mp8_51_sub_noborrow(r, &t, b);
}

static inline void
fp8_51_sub_add4p(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    fp8_51 t;

    mp8_51_add_const(&t, a, P51_X4);
    mp8_51_sub_noborrow(r, &t, b);
}

static inline void
fp8_51_sub_add8p(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    fp8_51 t;

    mp8_51_add_const(&t, a, P51_X8);
    mp8_51_sub_noborrow(r, &t, b);
}

static inline void
fp8_51_cond_sub_const(fp8_51 *r, const fp8_51 *a, const uint64_t cst[FP51_LIMBS])
{
    __m512i c = VZERO;
    __m512i t[FP51_LIMBS];

    for (int i = 0; i < FP51_LIMBS; i++) {
        t[i] = VSUB(VSUB(a->limb[i], VSET1(cst[i])), c);
        c = VSHR(t[i], 63);
    }

    const __mmask8 smask = _mm512_cmpeq_epi64_mask(c, VZERO);
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->limb[i] = VAND(VMBLEND(smask, a->limb[i], t[i]), FP51_VEC_MASK);
    }
}

static inline void
fp8_51_cond_subp(fp8_51 *r, const fp8_51 *a)
{
    fp8_51_cond_sub_const(r, a, P51);
}

static inline void
fp8_51_cond_sub2p(fp8_51 *r, const fp8_51 *a)
{
    fp8_51_cond_sub_const(r, a, P51_X2);
}

static inline void
fp8_51_cond_sub4p(fp8_51 *r, const fp8_51 *a)
{
    fp8_51_cond_sub_const(r, a, P51_X4);
}

static inline void
fp8_51_add(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    fp8_51_add_raw(r, a, b);
    fp8_51_cond_sub2p(r, r);
    fp8_51_cond_subp(r, r);
}

static inline void
fp8_51_sub_raw(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    fp8_51_sub_add2p(r, a, b);
}

static inline void
fp8_51_sub(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    fp8_51_sub_add2p(r, a, b);
    fp8_51_cond_sub2p(r, r);
    fp8_51_cond_subp(r, r);
}

#endif
