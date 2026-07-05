#include "fp431_r51_vec.h"
#include "fp2_51.h"
#include "fp.h"

#include <string.h>

static void
fp51_normalize_bridge(fp51_t *r, const fp51_t *a)
{
    fp_t t;

    mp_51to64(&t, a);
    mp_64to51(r, &t);
}

static void
fp51_binary_bridge(fp51_t *r, const fp51_t *a, const fp51_t *b,
                   void (*op)(fp_t *, const fp_t *, const fp_t *))
{
    fp_t aa, bb, rr;

    mp_51to64(&aa, a);
    mp_51to64(&bb, b);
    op(&rr, &aa, &bb);
    mp_64to51(r, &rr);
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
        r->limb[i] = VSET(arr[7][i] & FP51_MASK, arr[6][i] & FP51_MASK,
                          arr[5][i] & FP51_MASK, arr[4][i] & FP51_MASK,
                          arr[3][i] & FP51_MASK, arr[2][i] & FP51_MASK,
                          arr[1][i] & FP51_MASK, arr[0][i] & FP51_MASK);
    }
}

void
fp8_51_unpack(fp51_t arr[8], const fp8_51 *a)
{
    uint64_t lanes[8];

    for (int i = 0; i < FP51_LIMBS; i++) {
        _mm512_storeu_si512((__m512i *)lanes, a->limb[i]);
        for (int lane = 0; lane < 8; lane++) {
            arr[lane][i] = lanes[lane] & FP51_MASK;
        }
    }
}

static void
fp8_51_normalize(fp8_51 *r, const fp8_51 *a)
{
    fp51_t lanes[8];

    fp8_51_unpack(lanes, a);
    for (int lane = 0; lane < 8; lane++) {
        fp51_normalize_bridge(&lanes[lane], &lanes[lane]);
    }
    fp8_51_pack(r, lanes);
}

static void
fp8_51_store_reduced_product(__m512i z[FP51_PRODUCT_LIMBS], const fp8_51 *a)
{
    for (int i = 0; i < FP51_PRODUCT_LIMBS; i++) {
        z[i] = (i < FP51_LIMBS) ? a->limb[i] : VZERO;
    }
}

void
fp8_51_product(__m512i z[FP51_PRODUCT_LIMBS], const fp8_51 *a, const fp8_51 *b)
{
    fp8_51 r;

    fp8_51_mul(&r, a, b);
    fp8_51_store_reduced_product(z, &r);
}

void
fp8_51_prod_norm(__m512i z[FP51_PRODUCT_LIMBS])
{
    fp8_51 r;

    fp8_51_rdc(&r, z);
    fp8_51_store_reduced_product(z, &r);
}

void
fp8_51_mul(fp8_51 *r, const fp8_51 *a, const fp8_51 *b)
{
    fp51_t aa[8], bb[8], rr[8];

    fp8_51_unpack(aa, a);
    fp8_51_unpack(bb, b);
    for (int lane = 0; lane < 8; lane++) {
        fp51_binary_bridge(&rr[lane], &aa[lane], &bb[lane], fp_mul);
    }
    fp8_51_pack(r, rr);
}

void
fp8_51_sqr_product(__m512i z[FP51_PRODUCT_LIMBS], const fp8_51 *a)
{
    fp8_51 r;

    fp8_51_sqr(&r, a);
    fp8_51_store_reduced_product(z, &r);
}

void
fp8_51_rdc(fp8_51 *r, const __m512i in[FP51_PRODUCT_LIMBS])
{
    fp8_51 t;

    for (int i = 0; i < FP51_LIMBS; i++) {
        t.limb[i] = in[i];
    }
    fp8_51_normalize(r, &t);
}

void
fp8_51_rdc_signed(fp8_51 *r, const __m512i in[FP51_PRODUCT_LIMBS])
{
    fp8_51_rdc(r, in);
}

void
fp8_51_rdcsgn(fp8_51 *r, __m512i z[FP51_PRODUCT_LIMBS])
{
    fp8_51_rdc(r, z);
}

void
fp8_51_sqr(fp8_51 *r, const fp8_51 *a)
{
    fp51_t aa[8], rr[8];
    fp_t x, y;

    fp8_51_unpack(aa, a);
    for (int lane = 0; lane < 8; lane++) {
        mp_51to64(&x, &aa[lane]);
        fp_sqr(&y, &x);
        mp_64to51(&rr[lane], &y);
    }
    fp8_51_pack(r, rr);
}

void
fp4_51_load(fp4_51 *r, const uint64_t scalar[FP51_LIMBS])
{
    fp51_t arr[4];

    for (int lane = 0; lane < 4; lane++) {
        memcpy(arr[lane], scalar, sizeof(fp51_t));
    }
    fp4_51_pack(r, arr);
}

void
fp4_51_pack(fp4_51 *r, const fp51_t arr[4])
{
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        const int hi = i + FP51_PACKED_WORDS;

        r->zmm[i] = VSET((hi < FP51_LIMBS) ? arr[3][hi] & FP51_MASK : 0,
                         arr[3][i] & FP51_MASK,
                         (hi < FP51_LIMBS) ? arr[2][hi] & FP51_MASK : 0,
                         arr[2][i] & FP51_MASK,
                         (hi < FP51_LIMBS) ? arr[1][hi] & FP51_MASK : 0,
                         arr[1][i] & FP51_MASK,
                         (hi < FP51_LIMBS) ? arr[0][hi] & FP51_MASK : 0,
                         arr[0][i] & FP51_MASK);
    }
}

void
fp4_51_unpack(fp51_t arr[4], const fp4_51 *a)
{
    uint64_t lanes[8];

    memset(arr, 0, 4 * sizeof(fp51_t));
    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        const int hi = i + FP51_PACKED_WORDS;

        _mm512_storeu_si512((__m512i *)lanes, a->zmm[i]);
        for (int lane = 0; lane < 4; lane++) {
            arr[lane][i] = lanes[2 * lane] & FP51_MASK;
            if (hi < FP51_LIMBS) {
                arr[lane][hi] = lanes[2 * lane + 1] & FP51_MASK;
            }
        }
    }
}

static void
fp4_51_normalize(fp4_51 *r, const fp4_51 *a)
{
    fp51_t lanes[4];

    fp4_51_unpack(lanes, a);
    for (int lane = 0; lane < 4; lane++) {
        fp51_normalize_bridge(&lanes[lane], &lanes[lane]);
    }
    fp4_51_pack(r, lanes);
}

static void
fp4_51_store_reduced_product(__m512i z[FP51_PRODUCT_LIMBS], const fp4_51 *a)
{
    for (int i = 0; i < FP51_PRODUCT_LIMBS; i++) {
        z[i] = (i < FP51_PACKED_WORDS) ? a->zmm[i] : VZERO;
    }
}

void
fp4_51_product(__m512i z[FP51_PRODUCT_LIMBS], const fp4_51 *a, const fp4_51 *b)
{
    fp4_51 r;

    fp4_51_mul(&r, a, b);
    fp4_51_store_reduced_product(z, &r);
}

void
fp4_51_sqr_product(__m512i z[FP51_PRODUCT_LIMBS], const fp4_51 *a)
{
    fp4_51 r;

    fp4_51_sqr(&r, a);
    fp4_51_store_reduced_product(z, &r);
}

void
fp4_51_redc(fp4_51 *r, __m512i z[FP51_PRODUCT_LIMBS])
{
    fp4_51 t;

    for (int i = 0; i < FP51_PACKED_WORDS; i++) {
        t.zmm[i] = z[i];
    }
    fp4_51_normalize(r, &t);
}

void
fp4_51_rdc(fp4_51 *r, const __m512i in[FP51_PRODUCT_LIMBS])
{
    __m512i z[FP51_PRODUCT_LIMBS];

    for (int i = 0; i < FP51_PRODUCT_LIMBS; i++) {
        z[i] = in[i];
    }
    fp4_51_redc(r, z);
}

void
fp4_51_rdcsgn(fp4_51 *r, __m512i z[FP51_PRODUCT_LIMBS])
{
    fp4_51_redc(r, z);
}

void
fp4_51_mul(fp4_51 *r, const fp4_51 *a, const fp4_51 *b)
{
    fp51_t aa[4], bb[4], rr[4];

    fp4_51_unpack(aa, a);
    fp4_51_unpack(bb, b);
    for (int lane = 0; lane < 4; lane++) {
        fp51_binary_bridge(&rr[lane], &aa[lane], &bb[lane], fp_mul);
    }
    fp4_51_pack(r, rr);
}

void
fp4_51_sqr(fp4_51 *r, const fp4_51 *a)
{
    fp51_t aa[4], rr[4];
    fp_t x, y;

    fp4_51_unpack(aa, a);
    for (int lane = 0; lane < 4; lane++) {
        mp_51to64(&x, &aa[lane]);
        fp_sqr(&y, &x);
        mp_64to51(&rr[lane], &y);
    }
    fp4_51_pack(r, rr);
}

void
fp4_51_cond_subp(fp4_51 *r, const fp4_51 *a)
{
    fp4_51_normalize(r, a);
}

void
fp4_51_add_raw(fp4_51 *r, const fp4_51 *a, const fp4_51 *b)
{
    fp51_t aa[4], bb[4], rr[4];

    fp4_51_unpack(aa, a);
    fp4_51_unpack(bb, b);
    for (int lane = 0; lane < 4; lane++) {
        fp51_binary_bridge(&rr[lane], &aa[lane], &bb[lane], fp_add);
    }
    fp4_51_pack(r, rr);
}

void
fp4_51_add(fp4_51 *r, const fp4_51 *a, const fp4_51 *b)
{
    fp4_51_add_raw(r, a, b);
}

__mmask8
fp4_51_sub_raw(fp4_51 *r, const fp4_51 *a, const fp4_51 *b)
{
    fp51_t aa[4], bb[4], rr[4];

    fp4_51_unpack(aa, a);
    fp4_51_unpack(bb, b);
    for (int lane = 0; lane < 4; lane++) {
        fp51_binary_bridge(&rr[lane], &aa[lane], &bb[lane], fp_sub);
    }
    fp4_51_pack(r, rr);
    return 0;
}

void
fp4_51_cond_addp(fp4_51 *r, __mmask8 add_mask_pair)
{
    (void)add_mask_pair;
    fp4_51_normalize(r, r);
}

void
fp4_51_sub(fp4_51 *r, const fp4_51 *a, const fp4_51 *b)
{
    (void)fp4_51_sub_raw(r, a, b);
}
