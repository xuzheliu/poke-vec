#include "sqisign_schedule.h"
#include <fp2_r51_vec.h>

/* SQIsign on ARM, Algorithms 9/10 (p. 15), and the official iteration
 * policy in the-sqisign-ref-vec/src/hd/ref/lvlx/hd.c, commit
 * 4585fdee33323c423b79f4d218253a74b170c0af.
 *
 * Each field call processes four Fp2 operations for TWO points. NEON lane
 * moves become AVX-512 permutations of pairs of 64-bit RADIX-51 limbs. The
 * mixed-operation schedule is preserved, not replaced by four-point
 * coordinate-major arithmetic. All moves use FP51_LIMBS, including the
 * partial top limb of the 431/648/863-bit backends.
 *
 * M/S inputs remain below 4p, with carried 51-bit limbs. Each complex
 * multiply has at least one operand below 2p: its imaginary integer product
 * is below 16p^2 < pR, including the tightest backend (863 bits, R/p>27).
 * Outputs are below 2p: the 863-bit base-field multiply is canonical, so its uncorrected
 * doubled square imaginary part is also below 2p. Linear operations are
 * tightened only for another linear layer or an output; raw adds and +2p
 * subtractions directly feed the next M/S wherever the bound allows it.
 */
#define ALWAYS_INLINE static inline __attribute__((always_inline))

/* Select four Fp2 slots from a||b: 0..3 name a, 4..7 name b. */
ALWAYS_INLINE int
re_index(int slot)
{
    return slot < 4 ? 6 - 2 * slot : 8 + 6 - 2 * (slot - 4);
}

ALWAYS_INLINE void
mix(fp8_51 *out, const fp8_51 *a, const fp8_51 *b,
    int s0, int s1, int s2, int s3)
{
    const __m512i idx = _mm512_set_epi64(re_index(s0) + 1, re_index(s0),
                                        re_index(s1) + 1, re_index(s1),
                                        re_index(s2) + 1, re_index(s2),
                                        re_index(s3) + 1, re_index(s3));
    for (int i = 0; i < FP51_LIMBS; ++i)
        out->limb[i] = _mm512_permutex2var_epi64(a->limb[i], idx, b->limb[i]);
}

ALWAYS_INLINE void
add(fp8_51 *out, const fp8_51 *a, const fp8_51 *b)
{
    fp2_51_add4x2x1(out, a, b);
}

ALWAYS_INLINE void
sub(fp8_51 *out, const fp8_51 *a, const fp8_51 *b)
{
    fp2_51_sub4x2x1(out, a, b);
}

ALWAYS_INLINE void
add_raw(fp8_51 *out, const fp8_51 *a, const fp8_51 *b)
{
    fp2_51_add4x2x1_raw(out, a, b);
}

ALWAYS_INLINE void
sub_raw(fp8_51 *out, const fp8_51 *a, const fp8_51 *b)
{
    /* The underlying raw subtract requires out != b. */
    fp8_51 value;
    fp2_51_sub4x2x1_add2p(&value, a, b);
    *out = value;
}

ALWAYS_INLINE void
mul(fp8_51 *out, const fp8_51 *a, const fp8_51 *b)
{
    fp2_51_mul4x2x1(out, a, b);
}

ALWAYS_INLINE void
sqr(fp8_51 *out, const fp8_51 *a)
{
    fp2_51_sqr4x2x1(out, a);
}

/* Preserve the reference's special (X,Z)=(0,0) infinity representative.
 * xz=[X0,X1,Z0,Z1] is below 2p; one subtraction of p makes zero tests
 * canonical. There is no data-dependent branch or scalar unpack. */
ALWAYS_INLINE unsigned
infinity_flags(const fp8_51 *xz)
{
    fp8_51 canonical;
    fp8_51_cond_subp(&canonical, xz);
    __m512i acc = _mm512_setzero_si512();
    for (int i = 0; i < FP51_LIMBS; ++i)
        acc = _mm512_or_si512(acc, canonical.limb[i]);
    const unsigned z = _mm512_cmpeq_epi64_mask(acc, _mm512_setzero_si512());
    return ((z & 0xccu) == 0xccu) | (((z & 0x33u) == 0x33u) << 1);
}

ALWAYS_INLINE void
preserve_infinity(sqisign_jac_pair_t *out, const sqisign_jac_pair_t *in,
                  unsigned flags)
{
    const unsigned m0 = 0u - (flags & 1u);
    const unsigned m1 = 0u - ((flags >> 1) & 1u);
    const __mmask8 xmask = (m0 & 0xc0u) | (m1 & 0x0cu);
    const __mmask8 zmask = (m0 & 0x30u) | (m1 & 0x03u);
    for (int i = 0; i < FP51_LIMBS; ++i) {
        out->xy.limb[i] = _mm512_mask_mov_epi64(out->xy.limb[i], xmask, in->xy.limb[i]);
        out->tz.limb[i] = _mm512_mask_mov_epi64(out->tz.limb[i], zmask, in->tz.limb[i]);
    }
}

void
sqisign_schedule_curve_init(sqisign_curve_pair_t *curve,
                            const fp2_t *A0, const fp2_t *A1)
{
    fp2_51t a0, a1, inv3;
    fp2_t three;
    fp2_64to51(&a0, A0);
    fp2_64to51(&a1, A1);
    fp2_set_zero(&three);
    fp_set_small(&three.re, 3);
    fp_inv(&three.re);
    fp2_64to51(&inv3, &three);
    for (int i = 0; i < FP51_LIMBS; ++i) {
        curve->A.limb[i] = _mm512_set_epi64(a0.im[i], a0.re[i], a1.im[i], a1.re[i],
                                           a0.im[i], a0.re[i], a1.im[i], a1.re[i]);
        curve->inv3.limb[i] = _mm512_set1_epi64(inv3.re[i]);
        curve->one.limb[i] = _mm512_set_epi64(0, R51[i], 0, R51[i],
                                             0, R51[i], 0, R51[i]);
    }
}

void
VectorizedBatchedDBL(sqisign_jac_pair_t *out, const sqisign_jac_pair_t *in,
                     const sqisign_curve_pair_t *curve)
{
    fp8_51 t0, t1, t2, t3, t4, a, b, xz, square, twox;
    const fp8_51 zero = {0};
    sqisign_jac_pair_t result;
    mix(&xz, &in->xy, &in->tz, 0, 2, 5, 7);
    const unsigned flags = infinity_flags(&xz);

    sqr(&t0, &xz);                                     /* 1: X^2 | Z^2 */
    mix(&a, &t0, &in->xy, 2, 3, 5, 7);
    sqr(&t1, &a);                                      /* 2: Z^4 | Y^2 */
    mix(&a, &t0, &t1, 0, 1, 6, 7);
    add(&t1, &a, &t1);                                 /* 3: X^2+Z^4 | 2Y^2 */
    mix(&a, &t0, &xz, 0, 1, 4, 5);
    add(&t2, &a, &a);                                  /* 4: 2X^2 | 2X */
    twox = t2;
    mix(&a, &t0, &t1, 2, 3, 6, 7);
    mix(&b, &curve->A, &xz, 0, 1, 4, 5);
    mul(&t0, &a, &b);                                  /* 5: AZ^2 | 2XY^2 */
    mix(&a, &t0, &t2, 2, 3, 4, 5);
    mix(&b, &t0, &t1, 2, 3, 4, 5);
    add(&t3, &a, &b);                                  /* 6: 4XY^2 | 3X^2+Z^4 */
    mix(&a, &t0, &t3, 0, 1, 4, 5);
    mix(&b, &t2, &t3, 2, 3, 4, 5);
    add_raw(&t2, &a, &b);                              /* 7: <4p, next M */
    mix(&a, &t1, &twox, 2, 3, 6, 7);
    mix(&b, &t2, &t0, 0, 1, 4, 5);
    mul(&t4, &a, &b);                                  /* 8 */
    mix(&a, &t4, &t3, 0, 1, 6, 7);
    add(&t4, &t4, &a);                                 /* 9: correction | alpha */
    mix(&a, &t4, &t1, 2, 3, 6, 7);
    sqr(&t0, &a);                                      /* 10: alpha^2 | 4Y^4 */
    square = t0;
    mix(&a, &t0, &zero, 0, 1, 4, 5);
    mix(&b, &t4, &t0, 0, 1, 6, 7);
    sub(&t0, &a, &b);                                  /* 11: X' | -4Y^4 */
    mix(&a, &t3, &t0, 0, 1, 6, 7);
    mix(&b, &t0, &square, 0, 1, 6, 7);
    sub(&t3, &a, &b);                                  /* 12: d-X' | -8Y^4 */
    /* PDF line 12 repeats overwritten t0[2:3] on both sides. The official
     * code restores the positive 4Y^4 saved at line 10. */
    mix(&a, &t4, &in->xy, 2, 3, 5, 7);
    mix(&b, &t3, &xz, 0, 1, 6, 7);
    mul(&t1, &a, &b);                                  /* 13 */
    mix(&a, &t3, &t1, 2, 3, 6, 7);
    add(&t1, &t1, &a);                                 /* 14: Y' | Z' */
    mix(&result.xy, &t0, &t1, 0, 4, 1, 5);
    mix(&result.tz, &zero, &t1, 0, 6, 0, 7);
    preserve_infinity(&result, in, flags);
    *out = result;
}

void
VectorizedBatchedDBLW(sqisign_jac_pair_t *out, const sqisign_jac_pair_t *in)
{
    fp8_51 t0, t1, t2, t3, t4, t5, a, b, d, xz;
    sqisign_jac_pair_t result;
    mix(&xz, &in->xy, &in->tz, 0, 2, 5, 7);
    const unsigned flags = infinity_flags(&xz);

    sqr(&t0, &in->xy);                                 /* 1: X^2,Y^2 */
    add(&t1, &t0, &t0);                                /* 2: 2X^2,2Y^2 */
    mix(&a, &in->tz, &t1, 0, 5, 2, 7);
    add(&t2, &t1, &a);                                 /* 3: 2X^2+T,4Y^2 */
    mix(&a, &t2, &in->tz, 1, 5, 3, 7);
    mul(&t3, &a, &in->xy);                             /* 4: d=4XY^2,YZ */
    d = t3;
    mix(&a, &t0, &t3, 0, 5, 2, 7);
    mix(&b, &t2, &t3, 0, 5, 2, 7);
    add(&t4, &a, &b);                                  /* 5: m=3X^2+T,2YZ; <2p */
    mix(&a, &t4, &t1, 0, 5, 2, 7);
    sqr(&t1, &a);                                      /* 6: m^2,4Y^4 */
    mix(&a, &t3, &t1, 0, 5, 2, 7);
    add(&t3, &a, &a);                                  /* 7: 2d,r=8Y^4 */
    mix(&a, &t3, &t1, 0, 4, 2, 6);
    mix(&b, &t1, &d, 0, 4, 2, 6);
    sub(&t2, &a, &b);                                  /* 8: 2d-m^2,m^2-d */
    mix(&a, &in->tz, &d, 0, 4, 2, 6);
    mix(&b, &in->tz, &t2, 0, 4, 2, 6);
    add_raw(&t5, &a, &b);                              /* 9: 2T,3d-m^2; <4p */
    /* PDF line 9's last t2[1] must be t2[2], as in the official code. */
    mix(&a, &t3, &t4, 1, 4, 3, 6);
    mul(&t5, &a, &t5);                                 /* 10: T',m(d-X') */
    mix(&a, &t2, &t5, 1, 5, 3, 7);
    mix(&b, &d, &t3, 0, 5, 2, 7);
    sub(&result.xy, &a, &b);                            /* 11: X',Y' */
    /* PDF line 11's third subtrahend must use point 2, not point 1. */
    mix(&result.tz, &t5, &t4, 0, 5, 2, 7);             /* 12: T',Z'; <2p */
    preserve_infinity(&result, in, flags);
    *out = result;
}

/* Conversions include curve-dependent setup on EVERY call. Only the
 * curve-independent 1/3 is prepared outside timing. A/3 uses base-field
 * multiplication of real and imaginary components, as in the official
 * NEON conversion, instead of a full Fp2 multiplication. */
static void
jac_to_ws(sqisign_jac_pair_t *out, fp8_51 *ao3,
          const sqisign_jac_pair_t *in, const sqisign_curve_pair_t *curve)
{
    fp8_51 z2, shifted_x, za, a, b, t;
    sqisign_jac_pair_t result;
    fp8_51_mul(ao3, &curve->A, &curve->inv3);
    mix(&a, &in->tz, &in->tz, 1, 3, 1, 3);
    sqr(&z2, &a);
    mul(&shifted_x, &z2, ao3);
    mix(&a, &in->xy, &in->xy, 0, 2, 0, 2);
    add(&shifted_x, &shifted_x, &a);
    mix(&a, &z2, ao3, 0, 1, 4, 5);
    mix(&b, &z2, &curve->A, 0, 1, 4, 5);
    mul(&za, &a, &b);                                  /* Z^4 | A^2/3 */
    mix(&a, &za, &za, 2, 3, 2, 3);
    sub_raw(&a, &curve->one, &a);                       /* a=1-A^2/3 <4p */
    mul(&t, &za, &a);                                  /* first two slots T */
    mix(&result.xy, &shifted_x, &in->xy, 0, 5, 1, 7);
    mix(&result.tz, &t, &in->tz, 0, 5, 1, 7);
    *out = result;
}

static void
jac_from_ws(sqisign_jac_pair_t *out, const sqisign_jac_pair_t *in,
            const fp8_51 *ao3)
{
    fp8_51 z2, delta, a, x;
    const fp8_51 zero = {0};
    sqisign_jac_pair_t result;
    mix(&a, &in->tz, &in->tz, 1, 3, 1, 3);
    sqr(&z2, &a);
    mul(&delta, &z2, ao3);
    mix(&a, &in->xy, &in->xy, 0, 2, 0, 2);
    sub(&x, &a, &delta);
    mix(&result.xy, &x, &in->xy, 0, 5, 1, 7);
    mix(&result.tz, &zero, &in->tz, 0, 5, 0, 7);
    *out = result;
}

void
VectorizedBatchedDBLIter(sqisign_jac_pair_t *out, const sqisign_jac_pair_t *in,
                         const sqisign_curve_pair_t *curve, unsigned n)
{
    *out = *in;
    for (unsigned i = 0; i < n; ++i)
        VectorizedBatchedDBL(out, out, curve);
}

void
VectorizedBatchedDBLWIter(sqisign_jac_pair_t *out, const sqisign_jac_pair_t *in,
                          const sqisign_curve_pair_t *curve, unsigned n)
{
    if (n == 0) {
        *out = *in;
        return;
    }
    fp8_51 ao3;
    jac_to_ws(out, &ao3, in, curve);
    for (unsigned i = 0; i < n; ++i)
        VectorizedBatchedDBLW(out, out);
    jac_from_ws(out, out, &ao3);
}

void
VectorizedBatchedDoubleIter(sqisign_jac_pair_t *out, const sqisign_jac_pair_t *in,
                           const sqisign_curve_pair_t *curve, unsigned n)
{
    if (n == 0)
        *out = *in;
    else if (n == 1)
        VectorizedBatchedDBL(out, in, curve);
    else
        VectorizedBatchedDBLWIter(out, in, curve, n);
}
