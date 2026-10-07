#include "sqisign_schedule.h"


/* SQIsign on ARM, Algorithms 9/10 (p. 15), and the official iteration
 * policy in the-sqisign-ref-vec/src/hd/ref/lvlx/hd.c, commit
 * 4585fdee33323c423b79f4d218253a74b170c0af.
 *
 * Each field call performs eight Fp2 operations for FOUR points using
 * fp2_*_8x1x1w. Real and imaginary components occupy separate fp8_t values.
 * The original mixed-operation schedule runs in both four-lane halves:
 * points 0/1 in physical lanes 7..4, points 2/3 in lanes 3..0.
 * Permutations act identically on re/im, with no cross-component shuffles.
 * All moves use FP51_LIMBS, including partial top limbs on all backends.
 *
 * P431/P648 keep linear intermediates through the next M/S: alpha<8p
 * and the last product is at most 8p by 4p, both naturally returning <2p.
 * P863 uses S2 for the initial squares and S4 for alpha and 2Y^2.
 * With rho=R/p, r=1+9/rho, and q=1+(r+1)^2/rho, alpha.re is below
 * (3r+q-2)p<3.174p and alpha.im<2p. Thus S4 returns <2p since
 * (3.174+2)^2<rho. All inputs and outputs have carried 51-bit limbs;
 * public outputs are <2p and retain the exact input/output alias contract.
 */
void
VectorizedBatchedDBL(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz,
                     const vfp2_t *A)
{
    vfp2_t t0, t1, t2, t3, t4, a, b, xz, square, twox;
    const vfp2_t zero = {0};
    vfp2_t result_xy, result_tz;
    // Fp2 slots: xy[0] | xy[2] | tz[1] | tz[3] | xy[4] | xy[6] | tz[5] | tz[7].
    {
        const __m512i idx = VSET(7, 5, 14, 12, 3, 1, 10, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            xz.re.limb[i] = _mm512_permutex2var_epi64(xy->re.limb[i], idx, tz->re.limb[i]);
            xz.im.limb[i] = _mm512_permutex2var_epi64(xy->im.limb[i], idx, tz->im.limb[i]);
        }
    }
    // Preserve (X,Z)=(0,0) independently for all four points.
    /* Carried inputs are <2p, so each zero component is exactly 0 or p. */
    __m512i re0 = VZERO, im0 = VZERO, rep = VZERO, imp = VZERO;
    for (int i = 0; i < FP51_LIMBS; i++) {
        re0 = VOR(re0, xz.re.limb[i]);
        im0 = VOR(im0, xz.im.limb[i]);
        rep = VOR(rep, VXOR(xz.re.limb[i], VSET1(P51[i])));
        imp = VOR(imp, VXOR(xz.im.limb[i], VSET1(P51[i])));
    }
    const unsigned z = (_mm512_cmpeq_epi64_mask(re0, VZERO) |
                        _mm512_cmpeq_epi64_mask(rep, VZERO)) &
                       (_mm512_cmpeq_epi64_mask(im0, VZERO) |
                        _mm512_cmpeq_epi64_mask(imp, VZERO));
    const unsigned m0 = 0u - ((z & 0xa0u) == 0xa0u);
    const unsigned m1 = 0u - ((z & 0x50u) == 0x50u);
    const unsigned m2 = 0u - ((z & 0x0au) == 0x0au);
    const unsigned m3 = 0u - ((z & 0x05u) == 0x05u);
    const __mmask8 xmask = (m0 & 0x80u) | (m1 & 0x20u) | (m2 & 0x08u) | (m3 & 0x02u);
    const __mmask8 zmask = (m0 & 0x40u) | (m1 & 0x10u) | (m2 & 0x04u) | (m3 & 0x01u);

#if FP51_LIMBS == 17
    fp2_sqr2p_8x1x1w(&t0, &xz);                              /* 1: X^2 | Z^2 */
#else
    fp2_sqr_8x1x1w(&t0, &xz);                              /* 1: X^2 | Z^2 */
#endif
    // Fp2 slots: t0[2] | t0[3] | xy[1] | xy[3] | t0[6] | t0[7] | xy[5] | xy[7].
    {
        const __m512i idx = VSET(5, 4, 14, 12, 1, 0, 10, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, xy->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, xy->im.limb[i]);
        }
    }
#if FP51_LIMBS == 17
    fp2_sqr2p_8x1x1w(&t1, &a);                               /* 2: Z^4 | Y^2 */
#else
    fp2_sqr_8x1x1w(&t1, &a);                               /* 2: Z^4 | Y^2 */
#endif
    // Fp2 slots: t0[0] | t0[1] | t1[2] | t1[3] | t0[4] | t0[5] | t1[6] | t1[7].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 3, 2, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, t1.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, t1.im.limb[i]);
        }
    }
    mp_add8x1w(&t1.re, &a.re, &t1.re);
    mp_add8x1w(&t1.im, &a.im, &t1.im);                          /* 3: X^2+Z^4 | 2Y^2 */
    // Fp2 slots: t0[0] | t0[1] | xz[0] | xz[1] | t0[4] | t0[5] | xz[4] | xz[5].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, xz.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, xz.im.limb[i]);
        }
    }
    mp_add8x1w(&t2.re, &a.re, &a.re);
    mp_add8x1w(&t2.im, &a.im, &a.im);                           /* 4: 2X^2 | 2X */
    twox = t2;
    // Fp2 slots: t0[2] | t0[3] | t1[2] | t1[3] | t0[6] | t0[7] | t1[6] | t1[7].
    {
        const __m512i idx = VSET(5, 4, 13, 12, 1, 0, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, t1.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, t1.im.limb[i]);
        }
    }
    // Fp2 slots: A[0] | A[1] | xz[0] | xz[1] | A[4] | A[5] | xz[4] | xz[5].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(A->re.limb[i], idx, xz.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(A->im.limb[i], idx, xz.im.limb[i]);
        }
    }
    fp2_mul_8x1x1w(&t0, &a, &b);                           /* 5: AZ^2 | 2XY^2 */
    // Fp2 slots: t0[2] | t0[3] | t2[0] | t2[1] | t0[6] | t0[7] | t2[4] | t2[5].
    {
        const __m512i idx = VSET(5, 4, 15, 14, 1, 0, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, t2.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, t2.im.limb[i]);
        }
    }
    // Fp2 slots: t0[2] | t0[3] | t1[0] | t1[1] | t0[6] | t0[7] | t1[4] | t1[5].
    {
        const __m512i idx = VSET(5, 4, 15, 14, 1, 0, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, t1.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, t1.im.limb[i]);
        }
    }
    mp_add8x1w(&t3.re, &a.re, &b.re);
    mp_add8x1w(&t3.im, &a.im, &b.im);                           /* 6: 4XY^2 | 3X^2+Z^4 */
#if FP51_LIMBS == 17
    /* d<4p -> <2p; 3X^2+Z^4 -> re<3.174p and im<3p. */
    fp_condsub_8x1w(&t3.re, &t3.re, P51_X2);
    fp_condsub_8x1w(&t3.im, &t3.im, P51_X2);
#endif
    // Fp2 slots: t0[0] | t0[1] | t3[0] | t3[1] | t0[4] | t0[5] | t3[4] | t3[5].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, t3.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, t3.im.limb[i]);
        }
    }
    // Fp2 slots: t2[2] | t2[3] | t3[0] | t3[1] | t2[6] | t2[7] | t3[4] | t3[5].
    {
        const __m512i idx = VSET(5, 4, 15, 14, 1, 0, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(t2.re.limb[i], idx, t3.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(t2.im.limb[i], idx, t3.im.limb[i]);
        }
    }
    mp_add8x1w(&t2.re, &a.re, &b.re);
    mp_add8x1w(&t2.im, &a.im, &b.im);                       /* 7: AZ^2+2X<6p; the second group is unused */
    // Fp2 slots: t1[2] | t1[3] | twox[2] | twox[3] | t1[6] | t1[7] | twox[6] | twox[7].
    {
        const __m512i idx = VSET(5, 4, 13, 12, 1, 0, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t1.re.limb[i], idx, twox.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t1.im.limb[i], idx, twox.im.limb[i]);
        }
    }
    // Fp2 slots: t2[0] | t2[1] | t0[0] | t0[1] | t2[4] | t2[5] | t0[4] | t0[5].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(t2.re.limb[i], idx, t0.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(t2.im.limb[i], idx, t0.im.limb[i]);
        }
    }
    fp2_mul_8x1x1w(&t4, &a, &b);                           /* 8 */
    // Fp2 slots: t4[0] | t4[1] | t3[2] | t3[3] | t4[4] | t4[5] | t3[6] | t3[7].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 3, 2, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t4.re.limb[i], idx, t3.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t4.im.limb[i], idx, t3.im.limb[i]);
        }
    }
    mp_add8x1w(&t4.re, &t4.re, &a.re);
    mp_add8x1w(&t4.im, &t4.im, &a.im);                          /* 9: correction | alpha */
#if FP51_LIMBS == 17
    /* correction.im and alpha.im are <6p. Keep alpha.re<3.174p. */
    fp_condsub_8x1w(&t4.im, &t4.im, P51_X4);
#endif
    fp_condsub_8x1w(&t4.re, &t4.re, P51_X2);
    fp_condsub_8x1w(&t4.im, &t4.im, P51_X2);
    /* correction<2p; alpha<8p on I/III, <(3.174,2)p on V. */
    // Fp2 slots: t4[2] | t4[3] | t1[2] | t1[3] | t4[6] | t4[7] | t1[6] | t1[7].
    {
        const __m512i idx = VSET(5, 4, 13, 12, 1, 0, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t4.re.limb[i], idx, t1.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t4.im.limb[i], idx, t1.im.limb[i]);
        }
    }
#if FP51_LIMBS == 17
    /* alpha.re<3.174p, alpha.im<2p; 2Y^2<(2.652,2.580)p.
     * Both S4 numerators are <pR, so the outputs are <2p. */
    fp2_sqr4p_8x1x1w(&t0, &a);                               /* 10: alpha^2 | 4Y^4 */
#else
    fp2_sqr_8x1x1w(&t0, &a);                               /* 10: alpha^2 | 4Y^4 */
#endif
    square = t0;
    // Fp2 slots: t0[0] | t0[1] | zero[0] | zero[1] | t0[4] | t0[5] | zero[4] | zero[5].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, zero.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, zero.im.limb[i]);
        }
    }
    // Fp2 slots: t4[0] | t4[1] | t0[2] | t0[3] | t4[4] | t4[5] | t0[6] | t0[7].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 3, 2, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(t4.re.limb[i], idx, t0.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(t4.im.limb[i], idx, t0.im.limb[i]);
        }
    }
    mp_subadd8x1w(&t0.re, &a.re, &b.re, P51_X2);
    mp_subadd8x1w(&t0.im, &a.im, &b.im, P51_X2);                           /* 11: X' | -4Y^4 */
    fp_condsub_8x1w(&t0.re, &t0.re, P51_X2);
    fp_condsub_8x1w(&t0.im, &t0.im, P51_X2); /* <4p -> <2p; keep the next operation's input bound. */
    // Fp2 slots: t3[0] | t3[1] | t0[2] | t0[3] | t3[4] | t3[5] | t0[6] | t0[7].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 3, 2, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t3.re.limb[i], idx, t0.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t3.im.limb[i], idx, t0.im.limb[i]);
        }
    }
    // Fp2 slots: t0[0] | t0[1] | square[2] | square[3] | t0[4] | t0[5] | square[6] | square[7].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 3, 2, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, square.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, square.im.limb[i]);
        }
    }
    mp_subadd8x1w(&t3.re, &a.re, &b.re, P51_X2);
    mp_subadd8x1w(&t3.im, &a.im, &b.im, P51_X2);                           /* 12: d-X' | -8Y^4 */
    fp_condsub_8x1w(&t3.re, &t3.re, P51_X2);
    fp_condsub_8x1w(&t3.im, &t3.im, P51_X2);
    /* I/III: d-X'<4p, -8Y^4<2p. V: both <2p. */
    /* PDF line 12 repeats overwritten t0[2:3] in each half on both sides. The official
     * code restores the positive 4Y^4 saved at line 10. */
    // Fp2 slots: t4[2] | t4[3] | xy[1] | xy[3] | t4[6] | t4[7] | xy[5] | xy[7].
    {
        const __m512i idx = VSET(5, 4, 14, 12, 1, 0, 10, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t4.re.limb[i], idx, xy->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t4.im.limb[i], idx, xy->im.limb[i]);
        }
    }
    // Fp2 slots: t3[0] | t3[1] | xz[2] | xz[3] | t3[4] | t3[5] | xz[6] | xz[7].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 3, 2, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(t3.re.limb[i], idx, xz.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(t3.im.limb[i], idx, xz.im.limb[i]);
        }
    }
    fp2_mul_8x1x1w(&t1, &a, &b);                           /* 13 */
    // Fp2 slots: t3[2] | t3[3] | t1[2] | t1[3] | t3[6] | t3[7] | t1[6] | t1[7].
    {
        const __m512i idx = VSET(5, 4, 13, 12, 1, 0, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t3.re.limb[i], idx, t1.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t3.im.limb[i], idx, t1.im.limb[i]);
        }
    }
    mp_add8x1w(&t1.re, &t1.re, &a.re);
    mp_add8x1w(&t1.im, &t1.im, &a.im);                          /* 14: Y' | Z' */
    fp_condsub_8x1w(&t1.re, &t1.re, P51_X2);
    fp_condsub_8x1w(&t1.im, &t1.im, P51_X2); /* <4p -> <2p; keep the next operation's input bound. */
    // Fp2 slots: t0[0] | t1[0] | t0[1] | t1[1] | t0[4] | t1[4] | t0[5] | t1[5].
    {
        const __m512i idx = VSET(7, 15, 6, 14, 3, 11, 2, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_xy.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, t1.re.limb[i]);
            result_xy.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, t1.im.limb[i]);
        }
    }
    // Fp2 slots: zero[0] | t1[2] | zero[0] | t1[3] | zero[4] | t1[6] | zero[4] | t1[7].
    {
        const __m512i idx = VSET(7, 13, 7, 12, 3, 9, 3, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_tz.re.limb[i] = _mm512_permutex2var_epi64(zero.re.limb[i], idx, t1.re.limb[i]);
            result_tz.im.limb[i] = _mm512_permutex2var_epi64(zero.im.limb[i], idx, t1.im.limb[i]);
        }
    }
    // Restore the special infinity coordinates before writing out (outputs may alias inputs).
    for (int i = 0; i < FP51_LIMBS; i++) {
        result_xy.re.limb[i] = VMBLEND(xmask, result_xy.re.limb[i], xy->re.limb[i]);
        result_xy.im.limb[i] = VMBLEND(xmask, result_xy.im.limb[i], xy->im.limb[i]);
        result_tz.re.limb[i] = VMBLEND(zmask, result_tz.re.limb[i], tz->re.limb[i]);
        result_tz.im.limb[i] = VMBLEND(zmask, result_tz.im.limb[i], tz->im.limb[i]);
    }
    *out_xy = result_xy;
    *out_tz = result_tz;
}

void
VectorizedBatchedDBLW(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz)
{
    vfp2_t t0, t1, t2, t3, t4, t5, a, b, d, xz;
    vfp2_t result_xy, result_tz;
    // Fp2 slots: xy[0] | xy[2] | tz[1] | tz[3] | xy[4] | xy[6] | tz[5] | tz[7].
    {
        const __m512i idx = VSET(7, 5, 14, 12, 3, 1, 10, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            xz.re.limb[i] = _mm512_permutex2var_epi64(xy->re.limb[i], idx, tz->re.limb[i]);
            xz.im.limb[i] = _mm512_permutex2var_epi64(xy->im.limb[i], idx, tz->im.limb[i]);
        }
    }
    // Preserve (X,Z)=(0,0) independently for all four points.
    /* Carried inputs are <2p, so each zero component is exactly 0 or p. */
    __m512i re0 = VZERO, im0 = VZERO, rep = VZERO, imp = VZERO;
    for (int i = 0; i < FP51_LIMBS; i++) {
        re0 = VOR(re0, xz.re.limb[i]);
        im0 = VOR(im0, xz.im.limb[i]);
        rep = VOR(rep, VXOR(xz.re.limb[i], VSET1(P51[i])));
        imp = VOR(imp, VXOR(xz.im.limb[i], VSET1(P51[i])));
    }
    const unsigned z = (_mm512_cmpeq_epi64_mask(re0, VZERO) |
                        _mm512_cmpeq_epi64_mask(rep, VZERO)) &
                       (_mm512_cmpeq_epi64_mask(im0, VZERO) |
                        _mm512_cmpeq_epi64_mask(imp, VZERO));
    const unsigned m0 = 0u - ((z & 0xa0u) == 0xa0u);
    const unsigned m1 = 0u - ((z & 0x50u) == 0x50u);
    const unsigned m2 = 0u - ((z & 0x0au) == 0x0au);
    const unsigned m3 = 0u - ((z & 0x05u) == 0x05u);
    const __mmask8 xmask = (m0 & 0x80u) | (m1 & 0x20u) | (m2 & 0x08u) | (m3 & 0x02u);
    const __mmask8 zmask = (m0 & 0x40u) | (m1 & 0x10u) | (m2 & 0x04u) | (m3 & 0x01u);

#if FP51_LIMBS == 17
    fp2_sqr2p_8x1x1w(&t0, xy);                          /* 1: X^2,Y^2 */
#else
    fp2_sqr_8x1x1w(&t0, xy);                          /* 1: X^2,Y^2 */
#endif
    mp_add8x1w(&t1.re, &t0.re, &t0.re);
    mp_add8x1w(&t1.im, &t0.im, &t0.im);                         /* 2: 2X^2,2Y^2 */
    /* V: S2<(1.326,1.290)p, so t1<(2.652,2.580)p. */
    // Fp2 slots: tz[0] | t1[1] | tz[2] | t1[3] | tz[4] | t1[5] | tz[6] | t1[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(tz->re.limb[i], idx, t1.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(tz->im.limb[i], idx, t1.im.limb[i]);
        }
    }
    mp_add8x1w(&t2.re, &t1.re, &a.re);
    mp_add8x1w(&t2.im, &t1.im, &a.im);                          /* 3: 2X^2+T,4Y^2 */
#if FP51_LIMBS == 17
    /* X: 2Sx+T -> <2.652p; Y: 4Sy -> <3.304p. */
    fp_condsub_8x1w(&t2.re, &t2.re, P51_X2);
    fp_condsub_8x1w(&t2.im, &t2.im, P51_X2);
#endif
    // Fp2 slots: t2[1] | tz[1] | t2[3] | tz[3] | t2[5] | tz[5] | t2[7] | tz[7].
    {
        const __m512i idx = VSET(6, 14, 4, 12, 2, 10, 0, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t2.re.limb[i], idx, tz->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t2.im.limb[i], idx, tz->im.limb[i]);
        }
    }
    fp2_mul_8x1x1w(&t3, &a, xy);                      /* 4: d=4XY^2,YZ */
    d = t3;
    // Fp2 slots: t0[0] | t3[1] | t0[2] | t3[3] | t0[4] | t3[5] | t0[6] | t3[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, t3.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, t3.im.limb[i]);
        }
    }
    // Fp2 slots: t2[0] | t3[1] | t2[2] | t3[3] | t2[4] | t3[5] | t2[6] | t3[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(t2.re.limb[i], idx, t3.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(t2.im.limb[i], idx, t3.im.limb[i]);
        }
    }
    mp_add8x1w(&t4.re, &a.re, &b.re);
    mp_add8x1w(&t4.im, &a.im, &b.im);                           /* 5: m=3X^2+T,2YZ */
    /* I/III: m<8p -> <6p, 2YZ<4p -> <2p. V: both <4p -> <2p. */
    fp_condsub_8x1w(&t4.re, &t4.re, P51_X2);
    fp_condsub_8x1w(&t4.im, &t4.im, P51_X2);
    // Fp2 slots: t4[0] | t1[1] | t4[2] | t1[3] | t4[4] | t1[5] | t4[6] | t1[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t4.re.limb[i], idx, t1.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t4.im.limb[i], idx, t1.im.limb[i]);
        }
    }
#if FP51_LIMBS == 17
    /* max(a)<2.652p: (2.652+2)^2*p^2<pR, so S4 returns <2p. */
    fp2_sqr4p_8x1x1w(&t1, &a);                               /* 6: m^2,4Y^4 */
#else
    fp2_sqr_8x1x1w(&t1, &a);                               /* 6: m^2,4Y^4 */
#endif
    // Fp2 slots: t3[0] | t1[1] | t3[2] | t1[3] | t3[4] | t1[5] | t3[6] | t1[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t3.re.limb[i], idx, t1.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t3.im.limb[i], idx, t1.im.limb[i]);
        }
    }
    mp_add8x1w(&t3.re, &a.re, &a.re);
    mp_add8x1w(&t3.im, &a.im, &a.im);                           /* 7: 2d,r=8Y^4 */
#if FP51_LIMBS == 17
    fp_condsub_8x1w(&t3.re, &t3.re, P51_X2);
    fp_condsub_8x1w(&t3.im, &t3.im, P51_X2);
#endif
    // Fp2 slots: t3[0] | t1[0] | t3[2] | t1[2] | t3[4] | t1[4] | t3[6] | t1[6].
    {
        const __m512i idx = VSET(7, 15, 5, 13, 3, 11, 1, 9);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t3.re.limb[i], idx, t1.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t3.im.limb[i], idx, t1.im.limb[i]);
        }
    }
    // Fp2 slots: t1[0] | d[0] | t1[2] | d[2] | t1[4] | d[4] | t1[6] | d[6].
    {
        const __m512i idx = VSET(7, 15, 5, 13, 3, 11, 1, 9);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(t1.re.limb[i], idx, d.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(t1.im.limb[i], idx, d.im.limb[i]);
        }
    }
    mp_subadd8x1w(&t2.re, &a.re, &b.re, P51_X2);
    mp_subadd8x1w(&t2.im, &a.im, &b.im, P51_X2);                           /* 8: 2d-m^2,m^2-d */
#if FP51_LIMBS == 17
    fp_condsub_8x1w(&t2.re, &t2.re, P51_X2);
    fp_condsub_8x1w(&t2.im, &t2.im, P51_X2);
#endif
    // Fp2 slots: tz[0] | d[0] | tz[2] | d[2] | tz[4] | d[4] | tz[6] | d[6].
    {
        const __m512i idx = VSET(7, 15, 5, 13, 3, 11, 1, 9);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(tz->re.limb[i], idx, d.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(tz->im.limb[i], idx, d.im.limb[i]);
        }
    }
    // Fp2 slots: tz[0] | t2[0] | tz[2] | t2[2] | tz[4] | t2[4] | tz[6] | t2[6].
    {
        const __m512i idx = VSET(7, 15, 5, 13, 3, 11, 1, 9);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(tz->re.limb[i], idx, t2.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(tz->im.limb[i], idx, t2.im.limb[i]);
        }
    }
    mp_add8x1w(&t5.re, &a.re, &b.re);
    mp_add8x1w(&t5.im, &a.im, &b.im);                       /* 9: 2T<4p; 3d-m^2<8p (V: <4p) */
    /* PDF line 9's last t2[1] must be t2[2], as in the official code. */
    // Fp2 slots: t3[1] | t4[0] | t3[3] | t4[2] | t3[5] | t4[4] | t3[7] | t4[6].
    {
        const __m512i idx = VSET(6, 15, 4, 13, 2, 11, 0, 9);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t3.re.limb[i], idx, t4.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t3.im.limb[i], idx, t4.im.limb[i]);
        }
    }
    /* I/III: at most 6p by 8p, with 2*6*8*p<R; both outputs <2p. */
    fp2_mul_8x1x1w(&t5, &a, &t5);                          /* 10: T',m(d-X') */
    // Fp2 slots: t2[1] | t5[1] | t2[3] | t5[3] | t2[5] | t5[5] | t2[7] | t5[7].
    {
        const __m512i idx = VSET(6, 14, 4, 12, 2, 10, 0, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t2.re.limb[i], idx, t5.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t2.im.limb[i], idx, t5.im.limb[i]);
        }
    }
    // Fp2 slots: d[0] | t3[1] | d[2] | t3[3] | d[4] | t3[5] | d[6] | t3[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(d.re.limb[i], idx, t3.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(d.im.limb[i], idx, t3.im.limb[i]);
        }
    }
#if FP51_LIMBS == 17
    mp_subadd8x1w(&result_xy.re, &a.re, &b.re, P51_X2);
    mp_subadd8x1w(&result_xy.im, &a.im, &b.im, P51_X2);        /* X',Y' <4p */
#else
    /* a<4p and b<4p; keep the accumulated differences until output. */
    mp_subadd8x1w(&result_xy.re, &a.re, &b.re, P51_X4);
    mp_subadd8x1w(&result_xy.im, &a.im, &b.im, P51_X4);        /* X',Y' <8p */
    fp_condsub_8x1w(&result_xy.re, &result_xy.re, P51_X4);
    fp_condsub_8x1w(&result_xy.im, &result_xy.im, P51_X4);
#endif
    fp_condsub_8x1w(&result_xy.re, &result_xy.re, P51_X2);
    fp_condsub_8x1w(&result_xy.im, &result_xy.im, P51_X2);
    /* PDF line 11's third subtrahend must use point 2, not point 1. */
    // Fp2 slots: t5[0] | t4[1] | t5[2] | t4[3] | t5[4] | t4[5] | t5[6] | t4[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_tz.re.limb[i] = _mm512_permutex2var_epi64(t5.re.limb[i], idx, t4.re.limb[i]);
            result_tz.im.limb[i] = _mm512_permutex2var_epi64(t5.im.limb[i], idx, t4.im.limb[i]);
        }
    }             /* 12: T',Z'; <2p */
    // Restore the special infinity coordinates before writing out (outputs may alias inputs).
    for (int i = 0; i < FP51_LIMBS; i++) {
        result_xy.re.limb[i] = VMBLEND(xmask, result_xy.re.limb[i], xy->re.limb[i]);
        result_xy.im.limb[i] = VMBLEND(xmask, result_xy.im.limb[i], xy->im.limb[i]);
        result_tz.re.limb[i] = VMBLEND(zmask, result_tz.re.limb[i], tz->re.limb[i]);
        result_tz.im.limb[i] = VMBLEND(zmask, result_tz.im.limb[i], tz->im.limb[i]);
    }
    *out_xy = result_xy;
    *out_tz = result_tz;
}

/* Conversions include curve-dependent setup on EVERY call. Only the
 * curve-independent 1/3 is prepared outside timing. A/3 uses base-field
 * multiplication of real and imaginary components, as in the official
 * NEON conversion, instead of a full Fp2 multiplication. */
static void
jac_to_ws(vfp2_t *out_xy, vfp2_t *out_tz, vfp2_t *ao3,
          const vfp2_t *xy, const vfp2_t *tz, const vfp2_t *A, const fp8_t *inv3, const vfp2_t *one)
{
    vfp2_t z2, shifted_x, za, a, b, t;
    vfp2_t result_xy, result_tz;
    /* A and inv3 are <2p: T<4p^2<pR, so REDC already gives ao3<2p. */
    fpmul_mont_8x1w(&ao3->re, &A->re, inv3);
    fpmul_mont_8x1w(&ao3->im, &A->im, inv3);
    // Fp2 slots: tz[1] | tz[3] | tz[1] | tz[3] | tz[5] | tz[7] | tz[5] | tz[7].
    {
        const __m512i idx = VSET(6, 4, 6, 4, 2, 0, 2, 0);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(tz->re.limb[i], idx, tz->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(tz->im.limb[i], idx, tz->im.limb[i]);
        }
    }
#if FP51_LIMBS == 17
    fp2_sqr2p_8x1x1w(&z2, &a);
#else
    fp2_sqr_8x1x1w(&z2, &a);
#endif
    fp2_mul_8x1x1w(&shifted_x, &z2, ao3);
    // Fp2 slots: xy[0] | xy[2] | xy[0] | xy[2] | xy[4] | xy[6] | xy[4] | xy[6].
    {
        const __m512i idx = VSET(7, 5, 7, 5, 3, 1, 3, 1);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(xy->re.limb[i], idx, xy->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(xy->im.limb[i], idx, xy->im.limb[i]);
        }
    }
    mp2_add_8x1x1w(&shifted_x, &shifted_x, &a);
    fp_condsub_8x1w(&shifted_x.re, &shifted_x.re, P51_X2);
    fp_condsub_8x1w(&shifted_x.im, &shifted_x.im, P51_X2);
    // Fp2 slots: z2[0] | z2[1] | ao3[0] | ao3[1] | z2[4] | z2[5] | ao3[4] | ao3[5].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(z2.re.limb[i], idx, ao3->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(z2.im.limb[i], idx, ao3->im.limb[i]);
        }
    }
    // Fp2 slots: z2[0] | z2[1] | A[0] | A[1] | z2[4] | z2[5] | A[4] | A[5].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(z2.re.limb[i], idx, A->re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(z2.im.limb[i], idx, A->im.limb[i]);
        }
    }
    fp2_mul_8x1x1w(&za, &a, &b);                           /* Z^4 | A^2/3, per four-slot half */
    // Fp2 slots: za[2] | za[3] | za[2] | za[3] | za[6] | za[7] | za[6] | za[7].
    {
        const __m512i idx = VSET(5, 4, 5, 4, 1, 0, 1, 0);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(za.re.limb[i], idx, za.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(za.im.limb[i], idx, za.im.limb[i]);
        }
    }
    // Raw subtraction requires output distinct from the second operand.
    mp_subadd8x1w(&b.re, &one->re, &a.re, P51_X2);
    mp_subadd8x1w(&b.im, &one->im, &a.im, P51_X2);             /* a=1-A^2/3 <4p */
    a = b;
    fp2_mul_8x1x1w(&t, &za, &a);                           /* slots 0/1/4/5 hold T */
    // Fp2 slots: shifted_x[0] | xy[1] | shifted_x[1] | xy[3] | shifted_x[4] | xy[5] | shifted_x[5] | xy[7].
    {
        const __m512i idx = VSET(7, 14, 6, 12, 3, 10, 2, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_xy.re.limb[i] = _mm512_permutex2var_epi64(shifted_x.re.limb[i], idx, xy->re.limb[i]);
            result_xy.im.limb[i] = _mm512_permutex2var_epi64(shifted_x.im.limb[i], idx, xy->im.limb[i]);
        }
    }
    // Fp2 slots: t[0] | tz[1] | t[1] | tz[3] | t[4] | tz[5] | t[5] | tz[7].
    {
        const __m512i idx = VSET(7, 14, 6, 12, 3, 10, 2, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_tz.re.limb[i] = _mm512_permutex2var_epi64(t.re.limb[i], idx, tz->re.limb[i]);
            result_tz.im.limb[i] = _mm512_permutex2var_epi64(t.im.limb[i], idx, tz->im.limb[i]);
        }
    }
    *out_xy = result_xy;
    *out_tz = result_tz;
}

static void
jac_from_ws(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz,
            const vfp2_t *ao3)
{
    vfp2_t z2, delta, a, x;
    const vfp2_t zero = {0};
    vfp2_t result_xy, result_tz;
    // Fp2 slots: tz[1] | tz[3] | tz[1] | tz[3] | tz[5] | tz[7] | tz[5] | tz[7].
    {
        const __m512i idx = VSET(6, 4, 6, 4, 2, 0, 2, 0);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(tz->re.limb[i], idx, tz->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(tz->im.limb[i], idx, tz->im.limb[i]);
        }
    }
#if FP51_LIMBS == 17
    fp2_sqr2p_8x1x1w(&z2, &a);
#else
    fp2_sqr_8x1x1w(&z2, &a);
#endif
    fp2_mul_8x1x1w(&delta, &z2, ao3);
    // Fp2 slots: xy[0] | xy[2] | xy[0] | xy[2] | xy[4] | xy[6] | xy[4] | xy[6].
    {
        const __m512i idx = VSET(7, 5, 7, 5, 3, 1, 3, 1);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(xy->re.limb[i], idx, xy->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(xy->im.limb[i], idx, xy->im.limb[i]);
        }
    }
    mp2_subadd2p_8x1x1w(&x, &a, &delta);
    fp_condsub_8x1w(&x.re, &x.re, P51_X2);
    fp_condsub_8x1w(&x.im, &x.im, P51_X2);
    // Fp2 slots: x[0] | xy[1] | x[1] | xy[3] | x[4] | xy[5] | x[5] | xy[7].
    {
        const __m512i idx = VSET(7, 14, 6, 12, 3, 10, 2, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_xy.re.limb[i] = _mm512_permutex2var_epi64(x.re.limb[i], idx, xy->re.limb[i]);
            result_xy.im.limb[i] = _mm512_permutex2var_epi64(x.im.limb[i], idx, xy->im.limb[i]);
        }
    }
    // Fp2 slots: zero[0] | tz[1] | zero[0] | tz[3] | zero[4] | tz[5] | zero[4] | tz[7].
    {
        const __m512i idx = VSET(7, 14, 7, 12, 3, 10, 3, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_tz.re.limb[i] = _mm512_permutex2var_epi64(zero.re.limb[i], idx, tz->re.limb[i]);
            result_tz.im.limb[i] = _mm512_permutex2var_epi64(zero.im.limb[i], idx, tz->im.limb[i]);
        }
    }
    *out_xy = result_xy;
    *out_tz = result_tz;
}

void
VectorizedBatchedDBLIter(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz,
                         const vfp2_t *A, const fp8_t *inv3, const vfp2_t *one, unsigned n)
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
VectorizedBatchedDBLWIter(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz,
                          const vfp2_t *A, const fp8_t *inv3, const vfp2_t *one, unsigned n)
{
    if (n == 0) {
        *out_xy = *xy;
        *out_tz = *tz;
        return;
    }
    vfp2_t ao3;
    jac_to_ws(out_xy, out_tz, &ao3, xy, tz, A, inv3, one);
    for (unsigned i = 0; i < n; ++i)
        VectorizedBatchedDBLW(out_xy, out_tz, out_xy, out_tz);
    jac_from_ws(out_xy, out_tz, out_xy, out_tz, &ao3);
}

void
VectorizedBatchedDoubleIter(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz,
                           const vfp2_t *A, const fp8_t *inv3, const vfp2_t *one, unsigned n)
{
    if (n == 0) {
        *out_xy = *xy;
        *out_tz = *tz;
    } else if (n == 1)
        VectorizedBatchedDBL(out_xy, out_tz, xy, tz, A);
    else
        VectorizedBatchedDBLWIter(out_xy, out_tz, xy, tz, A, inv3, one, n);
}

/* Algorithm 11, matching jac_to_xz_add_components_vec in the author's
 * theta_isogenies.c:649 at the commit cited above. Each slot is one P/Q
 * pair throughout: this algorithm batches four independent instances.
 * The numbered field calls retain the paper/source order, including
 * interleaved YZ products, late V, A before lambda^2, and W before U.
 *
 * Lambda uses the correlated difference t2-t3+2p directly, in [0,4p).
 * P863 S4 gives lambda^2<(1+36/rho,1+32/rho)p, where rho=R/p.
 * Gamma is <6p, so its product's imaginary numerator is below
 * (12+408/rho)p^2<26.775p^2<pR; the signed real numerator is also <pR
 * in magnitude. Both W and gamma*lambda^2 therefore return <2p.
 * P431/P648's squares and products return <2p throughout. V and U retain
 * their output corrections to <2p. All limbs are carried.
 */
void
VectorizedBatchedAddComponents(fp8_t *U, fp8_t *V, fp8_t *W,
                               const fp8_t *PX, const fp8_t *PY, const fp8_t *PZ,
                               const fp8_t *QX, const fp8_t *QY, const fp8_t *QZ,
                               const fp8_t *A)
{
    fp8_t t0, t1, t2, t3, t4, t5, t6;

#if FP51_LIMBS == 17
    fp2_sqr2p_4x2x1w(&t0, PZ);           /* 1: ZP^2 */
#else
    fp2_sqr_4x2x1w(&t0, PZ);           /* 1: ZP^2 */
#endif
#if FP51_LIMBS == 17
    fp2_sqr2p_4x2x1w(&t1, QZ);           /* 2: ZQ^2 */
#else
    fp2_sqr_4x2x1w(&t1, QZ);           /* 2: ZQ^2 */
#endif
    fp2_mul_4x2x1w(&t2, PX, &t1);      /* 3: XP ZQ^2 */
    fp2_mul_4x2x1w(&t3, QX, &t0);      /* 4: XQ ZP^2 */
    fp2_mul_4x2x1w(&t4, PY, QZ);       /* 5: YP ZQ */
    fp2_mul_4x2x1w(&t5, PZ, QY);       /* 6: ZP YQ */
    fp2_mul_4x2x1w(&t5, &t5, &t0);     /* 7: ZP^3 YQ */
    fp2_mul_4x2x1w(&t4, &t4, &t1);     /* 8: YP ZQ^3 */
    fp2_mul_4x2x1w(&t0, &t0, &t1);     /* 9: ZP^2 ZQ^2 */
    fp2_mul_4x2x1w(&t6, &t4, &t5);     /* 10: YP YQ ZP^3 ZQ^3 */
#if FP51_LIMBS == 17
    fp2_sqr2p_4x2x1w(&t4, &t4);          /* 11 */
#else
    fp2_sqr_4x2x1w(&t4, &t4);          /* 11 */
#endif
#if FP51_LIMBS == 17
    fp2_sqr2p_4x2x1w(&t5, &t5);          /* 12 */
#else
    fp2_sqr_4x2x1w(&t5, &t5);          /* 12 */
#endif
    mp_add8x1w(&t4, &t4, &t5);            /* 13: YP^2 ZQ^6 + YQ^2 ZP^6, <4p */
    mp_add8x1w(&t5, &t2, &t3);            /* 14: XP ZQ^2 + XQ ZP^2, <4p */
    mp_add8x1w(V, &t6, &t6);              /* 15: V, <4p */
    fp_condsub_8x1w(V, V, P51_X2);
    fp2_mul_4x2x1w(&t1, A, &t0);       /* 17: A ZP^2 ZQ^2, <2p */
    mp_add8x1w(&t1, &t5, &t1);            /* 18: gamma, <6p */
    mp_subadd8x1w(&t3, &t2, &t3, P51_X2); /* 19: lambda, <4p */
#if FP51_LIMBS == 17
    fp2_sqr4p_4x2x1w(&t3, &t3);          /* 20: lambda^2, <(2.304,2.159)p */
#else
    fp2_sqr_4x2x1w(&t3, &t3);          /* 20: lambda^2, <2p */
#endif
    fp2_mul_4x2x1w(W, &t3, &t0);       /* 21: W */
    fp2_mul_4x2x1w(&t1, &t1, &t3);     /* 22: gamma lambda^2, <2p */
    mp_subadd8x1w(U, &t4, &t1, P51_X2);        /* 23: U, <6p */
    fp_condsub_8x1w(U, U, P51_X4);
    fp_condsub_8x1w(U, U, P51_X2);
}
