#include "sqisign_schedule.h"
#if FP51_LIMBS == 9
#include <fp431_vec.h>
#elif FP51_LIMBS == 13
#include <fp648_vec.h>
#elif FP51_LIMBS == 17
#include <fp863_vec.h>
#else
#error Unsupported RADIX-51 backend
#endif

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
 * Add/sub steps in Algorithms 9/10 use the inline fp8 primitives directly,
 * exposing carry propagation and conditional reduction at each call site.
 * Values are tightened only for another linear layer or an output; raw adds and +2p
 * subtractions directly feed the next M/S wherever the bound allows it.
 */
void
VectorizedBatchedDBL(fp8_51 *out_xy, fp8_51 *out_tz, const fp8_51 *xy, const fp8_51 *tz,
                     const fp8_51 *A)
{
    fp8_51 t0, t1, t2, t3, t4, a, b, xz, square, twox;
    const fp8_51 zero = {0};
    fp8_51 result_xy, result_tz;
    // Fp2 slots: xy[0] | xy[2] | tz[1] | tz[3].
    {
        const __m512i idx = VSET(7, 6, 3, 2, 13, 12, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            xz.limb[i] = _mm512_permutex2var_epi64(xy->limb[i], idx, tz->limb[i]);
        }
    }
    // Preserve (X,Z)=(0,0). Canonicalize xz=[X0,X1,Z0,Z1] for zero tests.
    fp8_51 canonical;
    fp8_cond_sub_p(&canonical, &xz);
    __m512i acc = VZERO;
    for (int i = 0; i < FP51_LIMBS; i++) {
        acc = VOR(acc, canonical.limb[i]);
    }
    const unsigned z = _mm512_cmpeq_epi64_mask(acc, VZERO);
    const unsigned m0 = 0u - ((z & 0xccu) == 0xccu);
    const unsigned m1 = 0u - ((z & 0x33u) == 0x33u);
    const __mmask8 xmask = (m0 & 0xc0u) | (m1 & 0x0cu);
    const __mmask8 zmask = (m0 & 0x30u) | (m1 & 0x03u);

    fp2_sqr_4x2x1w(&t0, &xz);                              /* 1: X^2 | Z^2 */
    // Fp2 slots: t0[2] | t0[3] | xy[1] | xy[3].
    {
        const __m512i idx = VSET(3, 2, 1, 0, 13, 12, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(t0.limb[i], idx, xy->limb[i]);
        }
    }
    fp2_sqr_4x2x1w(&t1, &a);                               /* 2: Z^4 | Y^2 */
    // Fp2 slots: t0[0] | t0[1] | t1[2] | t1[3].
    {
        const __m512i idx = VSET(7, 6, 5, 4, 11, 10, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(t0.limb[i], idx, t1.limb[i]);
        }
    }
    fp8_add_raw_carry(&t1, &a, &t1);                          /* 3: X^2+Z^4 | 2Y^2 */
    fp8_cond_sub_2p(&t1, &t1); /* <4p -> <2p; keep the next operation's input bound. */
    // Fp2 slots: t0[0] | t0[1] | xz[0] | xz[1].
    {
        const __m512i idx = VSET(7, 6, 5, 4, 15, 14, 13, 12);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(t0.limb[i], idx, xz.limb[i]);
        }
    }
    fp8_add_raw_carry(&t2, &a, &a);                           /* 4: 2X^2 | 2X */
    fp8_cond_sub_2p(&t2, &t2); /* <4p -> <2p; keep the next operation's input bound. */
    twox = t2;
    // Fp2 slots: t0[2] | t0[3] | t1[2] | t1[3].
    {
        const __m512i idx = VSET(3, 2, 1, 0, 11, 10, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(t0.limb[i], idx, t1.limb[i]);
        }
    }
    // Fp2 slots: A[0] | A[1] | xz[0] | xz[1].
    {
        const __m512i idx = VSET(7, 6, 5, 4, 15, 14, 13, 12);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.limb[i] = _mm512_permutex2var_epi64(A->limb[i], idx, xz.limb[i]);
        }
    }
    fp2_mul_4x2x1w(&t0, &a, &b);                           /* 5: AZ^2 | 2XY^2 */
    // Fp2 slots: t0[2] | t0[3] | t2[0] | t2[1].
    {
        const __m512i idx = VSET(3, 2, 1, 0, 15, 14, 13, 12);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(t0.limb[i], idx, t2.limb[i]);
        }
    }
    // Fp2 slots: t0[2] | t0[3] | t1[0] | t1[1].
    {
        const __m512i idx = VSET(3, 2, 1, 0, 15, 14, 13, 12);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.limb[i] = _mm512_permutex2var_epi64(t0.limb[i], idx, t1.limb[i]);
        }
    }
    fp8_add_raw_carry(&t3, &a, &b);                           /* 6: 4XY^2 | 3X^2+Z^4 */
    fp8_cond_sub_2p(&t3, &t3); /* <4p -> <2p; keep the next operation's input bound. */
    // Fp2 slots: t0[0] | t0[1] | t3[0] | t3[1].
    {
        const __m512i idx = VSET(7, 6, 5, 4, 15, 14, 13, 12);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(t0.limb[i], idx, t3.limb[i]);
        }
    }
    // Fp2 slots: t2[2] | t2[3] | t3[0] | t3[1].
    {
        const __m512i idx = VSET(3, 2, 1, 0, 15, 14, 13, 12);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.limb[i] = _mm512_permutex2var_epi64(t2.limb[i], idx, t3.limb[i]);
        }
    }
    fp8_add_raw_carry(&t2, &a, &b);                       /* 7: <4p, next M */
    // Fp2 slots: t1[2] | t1[3] | twox[2] | twox[3].
    {
        const __m512i idx = VSET(3, 2, 1, 0, 11, 10, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(t1.limb[i], idx, twox.limb[i]);
        }
    }
    // Fp2 slots: t2[0] | t2[1] | t0[0] | t0[1].
    {
        const __m512i idx = VSET(7, 6, 5, 4, 15, 14, 13, 12);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.limb[i] = _mm512_permutex2var_epi64(t2.limb[i], idx, t0.limb[i]);
        }
    }
    fp2_mul_4x2x1w(&t4, &a, &b);                           /* 8 */
    // Fp2 slots: t4[0] | t4[1] | t3[2] | t3[3].
    {
        const __m512i idx = VSET(7, 6, 5, 4, 11, 10, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(t4.limb[i], idx, t3.limb[i]);
        }
    }
    fp8_add_raw_carry(&t4, &t4, &a);                          /* 9: correction | alpha */
    fp8_cond_sub_2p(&t4, &t4); /* <4p -> <2p; keep the next operation's input bound. */
    // Fp2 slots: t4[2] | t4[3] | t1[2] | t1[3].
    {
        const __m512i idx = VSET(3, 2, 1, 0, 11, 10, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(t4.limb[i], idx, t1.limb[i]);
        }
    }
    fp2_sqr_4x2x1w(&t0, &a);                               /* 10: alpha^2 | 4Y^4 */
    square = t0;
    // Fp2 slots: t0[0] | t0[1] | zero[0] | zero[1].
    {
        const __m512i idx = VSET(7, 6, 5, 4, 15, 14, 13, 12);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(t0.limb[i], idx, zero.limb[i]);
        }
    }
    // Fp2 slots: t4[0] | t4[1] | t0[2] | t0[3].
    {
        const __m512i idx = VSET(7, 6, 5, 4, 11, 10, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.limb[i] = _mm512_permutex2var_epi64(t4.limb[i], idx, t0.limb[i]);
        }
    }
    fp8_sub_add2p(&t0, &a, &b);                           /* 11: X' | -4Y^4 */
    fp8_cond_sub_2p(&t0, &t0); /* <4p -> <2p; keep the next operation's input bound. */
    // Fp2 slots: t3[0] | t3[1] | t0[2] | t0[3].
    {
        const __m512i idx = VSET(7, 6, 5, 4, 11, 10, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(t3.limb[i], idx, t0.limb[i]);
        }
    }
    // Fp2 slots: t0[0] | t0[1] | square[2] | square[3].
    {
        const __m512i idx = VSET(7, 6, 5, 4, 11, 10, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.limb[i] = _mm512_permutex2var_epi64(t0.limb[i], idx, square.limb[i]);
        }
    }
    fp8_sub_add2p(&t3, &a, &b);                           /* 12: d-X' | -8Y^4 */
    fp8_cond_sub_2p(&t3, &t3); /* <4p -> <2p; keep the next operation's input bound. */
    /* PDF line 12 repeats overwritten t0[2:3] on both sides. The official
     * code restores the positive 4Y^4 saved at line 10. */
    // Fp2 slots: t4[2] | t4[3] | xy[1] | xy[3].
    {
        const __m512i idx = VSET(3, 2, 1, 0, 13, 12, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(t4.limb[i], idx, xy->limb[i]);
        }
    }
    // Fp2 slots: t3[0] | t3[1] | xz[2] | xz[3].
    {
        const __m512i idx = VSET(7, 6, 5, 4, 11, 10, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.limb[i] = _mm512_permutex2var_epi64(t3.limb[i], idx, xz.limb[i]);
        }
    }
    fp2_mul_4x2x1w(&t1, &a, &b);                           /* 13 */
    // Fp2 slots: t3[2] | t3[3] | t1[2] | t1[3].
    {
        const __m512i idx = VSET(3, 2, 1, 0, 11, 10, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(t3.limb[i], idx, t1.limb[i]);
        }
    }
    fp8_add_raw_carry(&t1, &t1, &a);                          /* 14: Y' | Z' */
    fp8_cond_sub_2p(&t1, &t1); /* <4p -> <2p; keep the next operation's input bound. */
    // Fp2 slots: t0[0] | t1[0] | t0[1] | t1[1].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 5, 4, 13, 12);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_xy.limb[i] = _mm512_permutex2var_epi64(t0.limb[i], idx, t1.limb[i]);
        }
    }
    // Fp2 slots: zero[0] | t1[2] | zero[0] | t1[3].
    {
        const __m512i idx = VSET(7, 6, 11, 10, 7, 6, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_tz.limb[i] = _mm512_permutex2var_epi64(zero.limb[i], idx, t1.limb[i]);
        }
    }
    // Restore the special infinity coordinates before writing out (outputs may alias inputs).
    for (int i = 0; i < FP51_LIMBS; i++) {
        result_xy.limb[i] = VMBLEND(xmask, result_xy.limb[i], xy->limb[i]);
        result_tz.limb[i] = VMBLEND(zmask, result_tz.limb[i], tz->limb[i]);
    }
    *out_xy = result_xy;
    *out_tz = result_tz;
}

void
VectorizedBatchedDBLW(fp8_51 *out_xy, fp8_51 *out_tz, const fp8_51 *xy, const fp8_51 *tz)
{
    fp8_51 t0, t1, t2, t3, t4, t5, a, b, d, xz;
    fp8_51 result_xy, result_tz;
    // Fp2 slots: xy[0] | xy[2] | tz[1] | tz[3].
    {
        const __m512i idx = VSET(7, 6, 3, 2, 13, 12, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            xz.limb[i] = _mm512_permutex2var_epi64(xy->limb[i], idx, tz->limb[i]);
        }
    }
    // Preserve (X,Z)=(0,0). Canonicalize xz=[X0,X1,Z0,Z1] for zero tests.
    fp8_51 canonical;
    fp8_cond_sub_p(&canonical, &xz);
    __m512i acc = VZERO;
    for (int i = 0; i < FP51_LIMBS; i++) {
        acc = VOR(acc, canonical.limb[i]);
    }
    const unsigned z = _mm512_cmpeq_epi64_mask(acc, VZERO);
    const unsigned m0 = 0u - ((z & 0xccu) == 0xccu);
    const unsigned m1 = 0u - ((z & 0x33u) == 0x33u);
    const __mmask8 xmask = (m0 & 0xc0u) | (m1 & 0x0cu);
    const __mmask8 zmask = (m0 & 0x30u) | (m1 & 0x03u);

    fp2_sqr_4x2x1w(&t0, xy);                          /* 1: X^2,Y^2 */
    fp8_add_raw_carry(&t1, &t0, &t0);                         /* 2: 2X^2,2Y^2 */
    fp8_cond_sub_2p(&t1, &t1); /* <4p -> <2p; keep the next operation's input bound. */
    // Fp2 slots: tz[0] | t1[1] | tz[2] | t1[3].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 3, 2, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(tz->limb[i], idx, t1.limb[i]);
        }
    }
    fp8_add_raw_carry(&t2, &t1, &a);                          /* 3: 2X^2+T,4Y^2 */
    fp8_cond_sub_2p(&t2, &t2); /* <4p -> <2p; keep the next operation's input bound. */
    // Fp2 slots: t2[1] | tz[1] | t2[3] | tz[3].
    {
        const __m512i idx = VSET(5, 4, 13, 12, 1, 0, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(t2.limb[i], idx, tz->limb[i]);
        }
    }
    fp2_mul_4x2x1w(&t3, &a, xy);                      /* 4: d=4XY^2,YZ */
    d = t3;
    // Fp2 slots: t0[0] | t3[1] | t0[2] | t3[3].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 3, 2, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(t0.limb[i], idx, t3.limb[i]);
        }
    }
    // Fp2 slots: t2[0] | t3[1] | t2[2] | t3[3].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 3, 2, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.limb[i] = _mm512_permutex2var_epi64(t2.limb[i], idx, t3.limb[i]);
        }
    }
    fp8_add_raw_carry(&t4, &a, &b);                           /* 5: m=3X^2+T,2YZ; <2p */
    fp8_cond_sub_2p(&t4, &t4); /* <4p -> <2p; keep the next operation's input bound. */
    // Fp2 slots: t4[0] | t1[1] | t4[2] | t1[3].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 3, 2, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(t4.limb[i], idx, t1.limb[i]);
        }
    }
    fp2_sqr_4x2x1w(&t1, &a);                               /* 6: m^2,4Y^4 */
    // Fp2 slots: t3[0] | t1[1] | t3[2] | t1[3].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 3, 2, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(t3.limb[i], idx, t1.limb[i]);
        }
    }
    fp8_add_raw_carry(&t3, &a, &a);                           /* 7: 2d,r=8Y^4 */
    fp8_cond_sub_2p(&t3, &t3); /* <4p -> <2p; keep the next operation's input bound. */
    // Fp2 slots: t3[0] | t1[0] | t3[2] | t1[2].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(t3.limb[i], idx, t1.limb[i]);
        }
    }
    // Fp2 slots: t1[0] | d[0] | t1[2] | d[2].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.limb[i] = _mm512_permutex2var_epi64(t1.limb[i], idx, d.limb[i]);
        }
    }
    fp8_sub_add2p(&t2, &a, &b);                           /* 8: 2d-m^2,m^2-d */
    fp8_cond_sub_2p(&t2, &t2); /* <4p -> <2p; keep the next operation's input bound. */
    // Fp2 slots: tz[0] | d[0] | tz[2] | d[2].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(tz->limb[i], idx, d.limb[i]);
        }
    }
    // Fp2 slots: tz[0] | t2[0] | tz[2] | t2[2].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.limb[i] = _mm512_permutex2var_epi64(tz->limb[i], idx, t2.limb[i]);
        }
    }
    fp8_add_raw_carry(&t5, &a, &b);                       /* 9: 2T,3d-m^2; <4p */
    /* PDF line 9's last t2[1] must be t2[2], as in the official code. */
    // Fp2 slots: t3[1] | t4[0] | t3[3] | t4[2].
    {
        const __m512i idx = VSET(5, 4, 15, 14, 1, 0, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(t3.limb[i], idx, t4.limb[i]);
        }
    }
    fp2_mul_4x2x1w(&t5, &a, &t5);                          /* 10: T',m(d-X') */
    // Fp2 slots: t2[1] | t5[1] | t2[3] | t5[3].
    {
        const __m512i idx = VSET(5, 4, 13, 12, 1, 0, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(t2.limb[i], idx, t5.limb[i]);
        }
    }
    // Fp2 slots: d[0] | t3[1] | d[2] | t3[3].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 3, 2, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.limb[i] = _mm512_permutex2var_epi64(d.limb[i], idx, t3.limb[i]);
        }
    }
    fp8_sub_add2p(&result_xy, &a, &b);                    /* 11: X',Y' */
    fp8_cond_sub_2p(&result_xy, &result_xy); /* <4p -> <2p; keep the next operation's input bound. */
    /* PDF line 11's third subtrahend must use point 2, not point 1. */
    // Fp2 slots: t5[0] | t4[1] | t5[2] | t4[3].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 3, 2, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_tz.limb[i] = _mm512_permutex2var_epi64(t5.limb[i], idx, t4.limb[i]);
        }
    }             /* 12: T',Z'; <2p */
    // Restore the special infinity coordinates before writing out (outputs may alias inputs).
    for (int i = 0; i < FP51_LIMBS; i++) {
        result_xy.limb[i] = VMBLEND(xmask, result_xy.limb[i], xy->limb[i]);
        result_tz.limb[i] = VMBLEND(zmask, result_tz.limb[i], tz->limb[i]);
    }
    *out_xy = result_xy;
    *out_tz = result_tz;
}

/* Conversions include curve-dependent setup on EVERY call. Only the
 * curve-independent 1/3 is prepared outside timing. A/3 uses base-field
 * multiplication of real and imaginary components, as in the official
 * NEON conversion, instead of a full Fp2 multiplication. */
static void
jac_to_ws(fp8_51 *out_xy, fp8_51 *out_tz, fp8_51 *ao3,
          const fp8_51 *xy, const fp8_51 *tz, const fp8_51 *A, const fp8_51 *inv3, const fp8_51 *one)
{
    fp8_51 z2, shifted_x, za, a, b, t;
    fp8_51 result_xy, result_tz;
    fp8_montgomery_mul(ao3, A, inv3);
    // Fp2 slots: tz[1] | tz[3] | tz[1] | tz[3].
    {
        const __m512i idx = VSET(5, 4, 1, 0, 5, 4, 1, 0);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(tz->limb[i], idx, tz->limb[i]);
        }
    }
    fp2_sqr_4x2x1w(&z2, &a);
    fp2_mul_4x2x1w(&shifted_x, &z2, ao3);
    // Fp2 slots: xy[0] | xy[2] | xy[0] | xy[2].
    {
        const __m512i idx = VSET(7, 6, 3, 2, 7, 6, 3, 2);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(xy->limb[i], idx, xy->limb[i]);
        }
    }
    fp2_add_4x2x1w(&shifted_x, &shifted_x, &a);
    // Fp2 slots: z2[0] | z2[1] | ao3[0] | ao3[1].
    {
        const __m512i idx = VSET(7, 6, 5, 4, 15, 14, 13, 12);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(z2.limb[i], idx, ao3->limb[i]);
        }
    }
    // Fp2 slots: z2[0] | z2[1] | A[0] | A[1].
    {
        const __m512i idx = VSET(7, 6, 5, 4, 15, 14, 13, 12);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.limb[i] = _mm512_permutex2var_epi64(z2.limb[i], idx, A->limb[i]);
        }
    }
    fp2_mul_4x2x1w(&za, &a, &b);                           /* Z^4 | A^2/3 */
    // Fp2 slots: za[2] | za[3] | za[2] | za[3].
    {
        const __m512i idx = VSET(3, 2, 1, 0, 3, 2, 1, 0);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(za.limb[i], idx, za.limb[i]);
        }
    }
    // Raw subtraction requires output distinct from the second operand.
    fp2_sub_4x2x1w_add2p(&b, one, &a);             /* a=1-A^2/3 <4p */
    a = b;
    fp2_mul_4x2x1w(&t, &za, &a);                           /* first two slots T */
    // Fp2 slots: shifted_x[0] | xy[1] | shifted_x[1] | xy[3].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 5, 4, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_xy.limb[i] = _mm512_permutex2var_epi64(shifted_x.limb[i], idx, xy->limb[i]);
        }
    }
    // Fp2 slots: t[0] | tz[1] | t[1] | tz[3].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 5, 4, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_tz.limb[i] = _mm512_permutex2var_epi64(t.limb[i], idx, tz->limb[i]);
        }
    }
    *out_xy = result_xy;
    *out_tz = result_tz;
}

static void
jac_from_ws(fp8_51 *out_xy, fp8_51 *out_tz, const fp8_51 *xy, const fp8_51 *tz,
            const fp8_51 *ao3)
{
    fp8_51 z2, delta, a, x;
    const fp8_51 zero = {0};
    fp8_51 result_xy, result_tz;
    // Fp2 slots: tz[1] | tz[3] | tz[1] | tz[3].
    {
        const __m512i idx = VSET(5, 4, 1, 0, 5, 4, 1, 0);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(tz->limb[i], idx, tz->limb[i]);
        }
    }
    fp2_sqr_4x2x1w(&z2, &a);
    fp2_mul_4x2x1w(&delta, &z2, ao3);
    // Fp2 slots: xy[0] | xy[2] | xy[0] | xy[2].
    {
        const __m512i idx = VSET(7, 6, 3, 2, 7, 6, 3, 2);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.limb[i] = _mm512_permutex2var_epi64(xy->limb[i], idx, xy->limb[i]);
        }
    }
    fp2_sub_4x2x1w(&x, &a, &delta);
    // Fp2 slots: x[0] | xy[1] | x[1] | xy[3].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 5, 4, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_xy.limb[i] = _mm512_permutex2var_epi64(x.limb[i], idx, xy->limb[i]);
        }
    }
    // Fp2 slots: zero[0] | tz[1] | zero[0] | tz[3].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 7, 6, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_tz.limb[i] = _mm512_permutex2var_epi64(zero.limb[i], idx, tz->limb[i]);
        }
    }
    *out_xy = result_xy;
    *out_tz = result_tz;
}

void
VectorizedBatchedDBLIter(fp8_51 *out_xy, fp8_51 *out_tz, const fp8_51 *xy, const fp8_51 *tz,
                         const fp8_51 *A, const fp8_51 *inv3, const fp8_51 *one, unsigned n)
{
    *out_xy = *xy;
    *out_tz = *tz;
    /* Keep the common iteration signature used by the comparison harness. */
    (void)inv3;
    (void)one;
    for (unsigned i = 0; i < n; ++i)
        VectorizedBatchedDBL(out_xy, out_tz, out_xy, out_tz, A);
}

void
VectorizedBatchedDBLWIter(fp8_51 *out_xy, fp8_51 *out_tz, const fp8_51 *xy, const fp8_51 *tz,
                          const fp8_51 *A, const fp8_51 *inv3, const fp8_51 *one, unsigned n)
{
    if (n == 0) {
        *out_xy = *xy;
        *out_tz = *tz;
        return;
    }
    fp8_51 ao3;
    jac_to_ws(out_xy, out_tz, &ao3, xy, tz, A, inv3, one);
    for (unsigned i = 0; i < n; ++i)
        VectorizedBatchedDBLW(out_xy, out_tz, out_xy, out_tz);
    jac_from_ws(out_xy, out_tz, out_xy, out_tz, &ao3);
}

void
VectorizedBatchedDoubleIter(fp8_51 *out_xy, fp8_51 *out_tz, const fp8_51 *xy, const fp8_51 *tz,
                           const fp8_51 *A, const fp8_51 *inv3, const fp8_51 *one, unsigned n)
{
    if (n == 0) {
        *out_xy = *xy;
        *out_tz = *tz;
    } else if (n == 1)
        VectorizedBatchedDBL(out_xy, out_tz, xy, tz, A);
    else
        VectorizedBatchedDBLWIter(out_xy, out_tz, xy, tz, A, inv3, one, n);
}
