#include <curve.h>

/* Adjacent X/Z lanes become X+Z, X-Z+bias. Signed carries retain a
 * nonnegative, fully carried result whenever the biased difference is >=0. */
static void
mp2_hadamard(vfp2_t *r, const vfp2_t *a, const uint64_t bias[FP51_LIMBS])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        __m512i re = VADD(VMBLEND(0x55, a->re.limb[i], VSET1(bias[i])),
                         VSHUF(a->re.limb[i], 0x4e));
        __m512i im = VADD(VMBLEND(0x55, a->im.limb[i], VSET1(bias[i])),
                         VSHUF(a->im.limb[i], 0x4e));
        r->re.limb[i] = VMSUB(re, 0x55, re, a->re.limb[i]);
        r->im.limb[i] = VMSUB(im, 0x55, im, a->im.limb[i]);
    }
    for (int i = 0; i < FP51_LIMBS-1; i++) {
        r->re.limb[i+1] = VADD(r->re.limb[i+1], VSRA(r->re.limb[i], 51));
        r->im.limb[i+1] = VADD(r->im.limb[i+1], VSRA(r->im.limb[i], 51));
        r->re.limb[i] = VAND(r->re.limb[i], VSET1(FP51_MASK));
        r->im.limb[i] = VAND(r->im.limb[i], VSET1(FP51_MASK));
    }
}

void
xDBLADD_4x2x1x1w(vfp2_t *P, vfp2_t *Q, const vfp2_t *D,
                  const vfp2_t *A24plus_C24)
{
    vfp2_t ab, cd, uv, squares, delta, factors, products, next, diff;
    mp2_hadamard(&ab, P, P51_X2);                /* <a,b> */
    mp2_hadamard(&cd, Q, P51_X2);                /* <c,d> */
    for (int i = 0; i < FP51_LIMBS; i++) {
        cd.re.limb[i] = VSHUF(cd.re.limb[i], 0x4e);
        cd.im.limb[i] = VSHUF(cd.im.limb[i], 0x4e);
        diff.re.limb[i] = VSHUF(D->re.limb[i], 0x4e);
        diff.im.limb[i] = VSHUF(D->im.limb[i], 0x4e);
        factors.re.limb[i] = VSHUF(A24plus_C24->re.limb[i], 0x4e);
        factors.im.limb[i] = VSHUF(A24plus_C24->im.limb[i], 0x4e);
    }
    fp2_mul_8x1x1w(&uv, &ab, &cd);           /* <ad,bc> */
#if FP51_LIMBS == 17
    fp2_sqr4p_8x1x1w(&squares, &ab);         /* raw <U,V>; no condp */
#else
    fp2_sqr_8x1x1w(&squares, &ab);
#endif
    /* Level V, rho=R/p>27.61: the correlated raw S4 results satisfy
     * |U_j-V_j| < (1+24/rho)p < 2p. Keep BOTH representatives unchanged. */
    mp2_hadamard(&delta, &squares, P51_X2);      /* <U+V,e=U-V+2p> */
    for (int i = 0; i < FP51_LIMBS; i++) {
        next.re.limb[i] = VMBLEND(0x55, VSHUF(squares.re.limb[i], 0x4e), delta.re.limb[i]);
        next.im.limb[i] = VMBLEND(0x55, VSHUF(squares.im.limb[i], 0x4e), delta.im.limb[i]);
    }
    fp2_mul_8x1x1w(&products, &next, &factors); /* <f=C24*V,g=A24plus*e>, <2p */
    mp2_hadamard(&uv, &uv, P51_X4);
    fp2_sqr_8x1x1w(&uv, &uv);               /* raw S8 <(ad+bc)^2,(ad-bc)^2> */
    for (int i = 0; i < FP51_LIMBS; i++) {
        next.re.limb[i] = VMBLEND(0x55, squares.re.limb[i], delta.re.limb[i]);
        next.im.limb[i] = VMBLEND(0x55, squares.im.limb[i], delta.im.limb[i]);
        /* Compute only f+g; the discarded difference needs no bias. */
        factors.re.limb[i] = VMBLEND(0x55, products.re.limb[i],
            VADD(products.re.limb[i], VSHUF(products.re.limb[i], 0x4e)));
        factors.im.limb[i] = VMBLEND(0x55, products.im.limb[i],
            VADD(products.im.limb[i], VSHUF(products.im.limb[i], 0x4e)));
    }
    for (int i = 0; i < FP51_LIMBS-1; i++) {
        factors.re.limb[i+1] = VADD(factors.re.limb[i+1], VSHR(factors.re.limb[i], 51));
        factors.im.limb[i+1] = VADD(factors.im.limb[i+1], VSHR(factors.im.limb[i], 51));
        factors.re.limb[i] = VAND(factors.re.limb[i], VSET1(FP51_MASK));
        factors.im.limb[i] = VAND(factors.im.limb[i], VSET1(FP51_MASK));
    }
    /* V+e=U+2p bounds (f+g).im <2.603p. The final imaginary
     * numerators are <25.546p^2 (double) and <23.700p^2 (add), below pR.
     * Signed REDC and carries remain; all four coordinates naturally <2p. */
    fp2_mul_8x1x1w(P, &next, &factors);
    fp2_mul_8x1x1w(Q, &uv, &diff);
}

void
xMUL_4x2x1x1w(ec_point_51t *P1, ec_point_51t *P2,
                ec_point_51t *P3, ec_point_51t *P4,
                const digit_t *const k[4], unsigned kbits,
                const fp2_vec_t *const A24[4], const fp2_vec_t *const C24[4])
{
    ec_point_51t *out[4] = {P1,P2,P3,P4};
    vfp2_t P, Q, D, curve;
    digit_t prev[4] = {0};
    if (kbits > 64*NWORDS_ORDER) kbits = 64*NWORDS_ORDER;
    for (int i = 0; i < FP51_LIMBS; i++) {
        P.re.limb[i] = VSET(ONE_51[i],0,ONE_51[i],0,ONE_51[i],0,ONE_51[i],0);
        P.im.limb[i] = VZERO;
        Q.re.limb[i] = VSET(P1->X.re[i],P1->Z.re[i],P2->X.re[i],P2->Z.re[i],
                           P3->X.re[i],P3->Z.re[i],P4->X.re[i],P4->Z.re[i]);
        Q.im.limb[i] = VSET(P1->X.im[i],P1->Z.im[i],P2->X.im[i],P2->Z.im[i],
                           P3->X.im[i],P3->Z.im[i],P4->X.im[i],P4->Z.im[i]);
        curve.re.limb[i] = VSET(A24[0]->re[i],C24[0]->re[i],A24[1]->re[i],C24[1]->re[i],
                               A24[2]->re[i],C24[2]->re[i],A24[3]->re[i],C24[3]->re[i]);
        curve.im.limb[i] = VSET(A24[0]->im[i],C24[0]->im[i],A24[1]->im[i],C24[1]->im[i],
                               A24[2]->im[i],C24[2]->im[i],A24[3]->im[i],C24[3]->im[i]);
    }
    D = Q;
    for (int b = (int)kbits-1; b >= -1; b--) {
        __mmask8 mask = 0;
        for (int lane = 0; lane < 4; lane++) {
            digit_t bit = b < 0 ? 0 : (k[lane][b>>6] >> (b&63)) & 1;
            mask |= (__mmask8)((bit^prev[lane])*3u << (6-2*lane));
            prev[lane] = bit;
        }
        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i re = VMXOR(VZERO,mask,P.re.limb[i],Q.re.limb[i]);
            __m512i im = VMXOR(VZERO,mask,P.im.limb[i],Q.im.limb[i]);
            P.re.limb[i] = VXOR(P.re.limb[i],re); Q.re.limb[i] = VXOR(Q.re.limb[i],re);
            P.im.limb[i] = VXOR(P.im.limb[i],im); Q.im.limb[i] = VXOR(Q.im.limb[i],im);
        }
        if (b >= 0) xDBLADD_4x2x1x1w(&P,&Q,&D,&curve);
    }
    for (int lane = 0; lane < 4; lane++) {
        get_channel_8x1w(out[lane]->X.re,&P.re,7-2*lane);
        get_channel_8x1w(out[lane]->X.im,&P.im,7-2*lane);
        get_channel_8x1w(out[lane]->Z.re,&P.re,6-2*lane);
        get_channel_8x1w(out[lane]->Z.im,&P.im,6-2*lane);
    }
}
