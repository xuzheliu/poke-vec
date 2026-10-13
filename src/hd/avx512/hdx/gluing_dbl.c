#include "gluing_dbl.h"

/* SQIsign on ARM, Algorithm 10, with the coordinate conversions from
 * the-sqisign-ref-vec/src/hd/ref/lvlx/hd.c at commit
 * 4585fdee33323c423b79f4d218253a74b170c0af.
 * Four elliptic-curve points fill the eight Fp2 slots. The RADIX-51
 * range corrections are shared by the three POKE parameter sets.
 * P431/P648 keep linear intermediates below 8p: the second square takes
 * <6p and the last product takes at most 6p by 8p. Since R/p>38309,
 * these products and the 12p-biased squares return <2p directly.
 * P863 doubles the first S2 result without reduction. Its second S4
 * consumes components below 2.652p and still returns <2p naturally;
 * each multiplication has bounds at most 2p by 4p.
 * Output coordinates have carried limbs and are below 2p.
 */
static void
gluing_dblw(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz)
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
gluing_to_ws(vfp2_t *out_xy, vfp2_t *out_tz, vfp2_t *ao3,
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
gluing_from_ws(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz,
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
gluing_dblw_iter(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz,
                          const vfp2_t *A, const fp8_t *inv3, const vfp2_t *one, unsigned n)
{
    if (n == 0) {
        *out_xy = *xy;
        *out_tz = *tz;
        return;
    }
    vfp2_t ao3;
    gluing_to_ws(out_xy, out_tz, &ao3, xy, tz, A, inv3, one);
    for (unsigned i = 0; i < n; ++i)
        gluing_dblw(out_xy, out_tz, out_xy, out_tz);
    gluing_from_ws(out_xy, out_tz, out_xy, out_tz, &ao3);
}
