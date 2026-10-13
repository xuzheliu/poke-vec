#include "hd_opt.h"
#include "fpx.h"

// Input components are <2p>; pair sums/differences below are already <4p>.
// INPUT  A  : channels 7..0 = a | b | c | d | scratch | scratch | scratch | scratch.
// OUTPUT C0 : channels 7..0 = U00 | U10 | U20 | U30 | 2U01 | 2U21 | 2U02 | 2U12.
// OUTPUT C1 : channels 7..0 = 2U03 | 2U33 | unused | unused | unused | unused | unused | unused.
// Cross candidates are scaled by 2: 2Uij = 4*(...).  This preserves zero tests.
void
get_index_splitting_candidates_1x(vfp2_t *C0, vfp2_t *C1, const theta_point_2x51_t *A)
{
    vfp2_t t0, t1, t2, t3, t4, t5, t6, t7;
    vfp2_t X0, X1, Y0, Y1, H0, H1;
    const __m512i x0_l = VSET(7, 6, 5, 4, 7, 7, 5, 5);
    const __m512i x0_r = VSET(6, 7, 4, 5, 6, 6, 4, 4);
    const __m512i x1_l = VSET(7, 7, 6, 6, 7, 7, 6, 6);
    const __m512i x1_r = VSET(5, 5, 4, 4, 4, 4, 5, 5);
    const __m512i swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i diff_idx = VSET(7, 7, 5, 5, 3, 3, 1, 1);
    const __m512i cdab = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i hdiff_idx = VSET(7, 6, 7, 6, 3, 2, 3, 2);
    const __m512i c0_h0_idx = VSET(7, 6, 5, 4, 2, 0, 2, 0);
    const __m512i c0_h1_idx = VSET(7, 6, 5, 4, 6, 4, 6, 4);
    const __m512i c1_idx = VSET(2, 0, 0, 0, 0, 0, 0, 0);

    // X0 = a | b | c | d | a+b | a-b | c+d | c-d.
    for (int i = 0; i < FP51_LIMBS; i++) {
        t0.re.limb[i] = VPERMV(x0_l, A->c.re.limb[i]);
        t0.im.limb[i] = VPERMV(x0_l, A->c.im.limb[i]);
        t1.re.limb[i] = VPERMV(x0_r, A->c.re.limb[i]);
        t1.im.limb[i] = VPERMV(x0_r, A->c.im.limb[i]);
    }
    mp2_add_8x1x1w(&t2, &t0, &t1);   // t2 = a+b | b+a | c+d | d+c | a+b | a+b | c+d | c+d [4p], consumed by sqr.
    mp2_subadd2p_8x1x1w(&t3, &t0, &t1); // t3 = a-b | b-a | c-d | d-c | a-b | a-b | c-d | c-d [4p], consumed by sqr.
    for (int i = 0; i < FP51_LIMBS; i++) {
        t4.re.limb[i] = VMBLEND(0x55, t2.re.limb[i], t3.re.limb[i]);
        t4.im.limb[i] = VMBLEND(0x55, t2.im.limb[i], t3.im.limb[i]);
        X0.re.limb[i] = VMBLEND(0x0f, A->c.re.limb[i], t4.re.limb[i]);
        X0.im.limb[i] = VMBLEND(0x0f, A->c.im.limb[i], t4.im.limb[i]);
    }
    fp2_sqr4p_8x1x1w(&Y0, &X0);            // Y0 = a2 | b2 | c2 | d2 | (a+b)^2 | (a-b)^2 | (c+d)^2 | (c-d)^2.
    /* H4 requires each input component below 2p. */
    fp_condsub_8x1w(&Y0.re, &Y0.re, P51_X2);
    fp_condsub_8x1w(&Y0.im, &Y0.im, P51_X2);

    // H0 = H4(a2,b2,c2,d2) | H4((a+b)^2,(a-b)^2,(c+d)^2,(c-d)^2).
    for (int i = 0; i < FP51_LIMBS; i++) {
        t0.re.limb[i] = VPERMV(swap, Y0.re.limb[i]);
        t0.im.limb[i] = VPERMV(swap, Y0.im.limb[i]);
    }
    mp2_add_8x1x1w(&t1, &Y0, &t0);       // t1 = pair sums.
    mp2_subadd2p_8x1x1w(&t2, &Y0, &t0);       // t2 = pair differences.
    for (int i = 0; i < FP51_LIMBS; i++) {
        t3.re.limb[i] = VPERMV(diff_idx, t2.re.limb[i]);
        t3.im.limb[i] = VPERMV(diff_idx, t2.im.limb[i]);
        t4.re.limb[i] = VMBLEND(0x55, t1.re.limb[i], t3.re.limb[i]);
        t4.im.limb[i] = VMBLEND(0x55, t1.im.limb[i], t3.im.limb[i]);
        t0.re.limb[i] = VPERMV(cdab, t4.re.limb[i]);
        t0.im.limb[i] = VPERMV(cdab, t4.im.limb[i]);
    }
    mp2_add_8x1x1w(&t1, &t4, &t0);       // t1 = four-point sums.
    mp2_subadd4p_8x1x1w(&t2, &t4, &t0);       // t2 = four-point differences.
    for (int i = 0; i < FP51_LIMBS; i++) {
        t3.re.limb[i] = VPERMV(hdiff_idx, t2.re.limb[i]);
        t3.im.limb[i] = VPERMV(hdiff_idx, t2.im.limb[i]);
        H0.re.limb[i] = VMBLEND(0x33, t1.re.limb[i], t3.re.limb[i]);
        H0.im.limb[i] = VMBLEND(0x33, t1.im.limb[i], t3.im.limb[i]);
    }

    // X1 = a+c | a-c | b+d | b-d | a+d | a-d | b+c | b-c.
    for (int i = 0; i < FP51_LIMBS; i++) {
        t0.re.limb[i] = VPERMV(x1_l, A->c.re.limb[i]);
        t0.im.limb[i] = VPERMV(x1_l, A->c.im.limb[i]);
        t1.re.limb[i] = VPERMV(x1_r, A->c.re.limb[i]);
        t1.im.limb[i] = VPERMV(x1_r, A->c.im.limb[i]);
    }
    mp2_add_8x1x1w(&t2, &t0, &t1);   // t2 = cross-pair sums [4p], consumed by sqr.
    mp2_subadd2p_8x1x1w(&t3, &t0, &t1); // t3 = cross-pair differences [4p], consumed by sqr.
    for (int i = 0; i < FP51_LIMBS; i++) {
        X1.re.limb[i] = VMBLEND(0x55, t2.re.limb[i], t3.re.limb[i]);
        X1.im.limb[i] = VMBLEND(0x55, t2.im.limb[i], t3.im.limb[i]);
    }
    fp2_sqr4p_8x1x1w(&Y1, &X1);            // Y1 = (a+c)^2 | (a-c)^2 | ... | (b-c)^2.
    /* H4 requires each input component below 2p. */
    fp_condsub_8x1w(&Y1.re, &Y1.re, P51_X2);
    fp_condsub_8x1w(&Y1.im, &Y1.im, P51_X2);

    // H1 high half contains 4(ac+bd), *, 4(ac-bd), *.  Low half contains 4(ad+bc), *, 4(ad-bc), *.
    for (int i = 0; i < FP51_LIMBS; i++) {
        t0.re.limb[i] = VPERMV(swap, Y1.re.limb[i]);
        t0.im.limb[i] = VPERMV(swap, Y1.im.limb[i]);
    }
    mp2_add_8x1x1w(&t1, &Y1, &t0);       // t1 = pair sums.
    mp2_subadd2p_8x1x1w(&t2, &Y1, &t0);       // t2 = pair differences.
    for (int i = 0; i < FP51_LIMBS; i++) {
        t3.re.limb[i] = VPERMV(diff_idx, t2.re.limb[i]);
        t3.im.limb[i] = VPERMV(diff_idx, t2.im.limb[i]);
        t4.re.limb[i] = VMBLEND(0x55, t1.re.limb[i], t3.re.limb[i]);
        t4.im.limb[i] = VMBLEND(0x55, t1.im.limb[i], t3.im.limb[i]);
        t0.re.limb[i] = VPERMV(cdab, t4.re.limb[i]);
        t0.im.limb[i] = VPERMV(cdab, t4.im.limb[i]);
    }
    mp2_add_8x1x1w(&t1, &t4, &t0);       // t1 = four-point sums.
    mp2_subadd4p_8x1x1w(&t2, &t4, &t0);       // t2 = four-point differences.
    for (int i = 0; i < FP51_LIMBS; i++) {
        t3.re.limb[i] = VPERMV(hdiff_idx, t2.re.limb[i]);
        t3.im.limb[i] = VPERMV(hdiff_idx, t2.im.limb[i]);
        H1.re.limb[i] = VMBLEND(0x33, t1.re.limb[i], t3.re.limb[i]);
        H1.im.limb[i] = VMBLEND(0x33, t1.im.limb[i], t3.im.limb[i]);
    }

    // Both H4 results are <8p; zero tests consume the <2p boundary.
    fp_condsub_8x1w(&H0.re, &H0.re, P51_X4);
    fp_condsub_8x1w(&H0.re, &H0.re, P51_X2);
    fp_condsub_8x1w(&H0.im, &H0.im, P51_X4);
    fp_condsub_8x1w(&H0.im, &H0.im, P51_X2);
    fp_condsub_8x1w(&H1.re, &H1.re, P51_X4);
    fp_condsub_8x1w(&H1.re, &H1.re, P51_X2);
    fp_condsub_8x1w(&H1.im, &H1.im, P51_X4);
    fp_condsub_8x1w(&H1.im, &H1.im, P51_X2);

    // C0 high half keeps H0[7..4] = U00 | U10 | U20 | U30.
    // C0 low half picks H0[2], H0[0], H1[6], H1[4] = 2U01 | 2U21 | 2U02 | 2U12.
    for (int i = 0; i < FP51_LIMBS; i++) {
        t5.re.limb[i] = VPERMV(c0_h0_idx, H0.re.limb[i]);
        t5.im.limb[i] = VPERMV(c0_h0_idx, H0.im.limb[i]);
        t6.re.limb[i] = VPERMV(c0_h1_idx, H1.re.limb[i]);
        t6.im.limb[i] = VPERMV(c0_h1_idx, H1.im.limb[i]);
        t7.re.limb[i] = VMBLEND(0x03, t5.re.limb[i], t6.re.limb[i]);
        t7.im.limb[i] = VMBLEND(0x03, t5.im.limb[i], t6.im.limb[i]);
        C0->re.limb[i] = VMBLEND(0x0f, H0.re.limb[i], t7.re.limb[i]);
        C0->im.limb[i] = VMBLEND(0x0f, H0.im.limb[i], t7.im.limb[i]);
    }

    // C1 high lanes pick H1[2], H1[0] = 2U03 | 2U33; lower lanes are cleared.
    for (int i = 0; i < FP51_LIMBS; i++) {
        t0.re.limb[i] = VPERMV(c1_idx, H1.re.limb[i]);
        t0.im.limb[i] = VPERMV(c1_idx, H1.im.limb[i]);
        C1->re.limb[i] = VMBLEND(0xc0, VZERO, t0.re.limb[i]);
        C1->im.limb[i] = VMBLEND(0xc0, VZERO, t0.im.limb[i]);
    }
}

// INPUT  A   : V(x, y, z, t) in 4x2x1w layout; each fp2 is im | re.
// OUTPUT out : V(A1, C1, A2, C2), where
//              C1 = x^4 - y^4, A1 = -2*(x^4 + y^4),
//              C2 = y^4 - t^4, A2 = -2*(y^4 + t^4).
void
theta_to_product_1x4x2x1w(fp8_t *out, const fp8_t *A)
{
    fp8_t t0, t1, t2, t3, t4, t5, t6;
    const __m512i xy_l = VSET(7, 6, 7, 6, 5, 4, 5, 4);
    const __m512i yt_r = VSET(5, 4, 5, 4, 1, 0, 1, 0);

    fp2_sqr4p_4x2x1w(&t1, A);                         // t1 = V(x^2, y^2, z^2, t^2).
    /* First square: re<2.304p, im<2.159p. A second +4p square has
     * real numerator <=(2.304+2)^2 p^2<pR and 2re*im<pR. */
    fp2_sqr4p_4x2x1w(&t2, &t1);                       // Fourth powers return naturally below 2p.

    // t3 = V(x^4, x^4, y^4, y^4), t4 = V(y^4, y^4, t^4, t^4).
    for (int i = 0; i < FP51_LIMBS; i++) {
        t3.limb[i] = VPERMV(xy_l, t2.limb[i]);
        t4.limb[i] = VPERMV(yt_r, t2.limb[i]);
    }

    /* Fourth powers are <2p. Keep sum<4p and 2*sum<8p until packing. */
    mp_add8x1w(&t5, &t3, &t4);
    mp_subadd8x1w(&t6, &t3, &t4, P51_X2); // C1,C2 <4p.
    mp_add8x1w(&t5, &t5, &t5);
    for (int i = 0; i < FP51_LIMBS; i++) {
        t0.limb[i] = VZERO;
    }
    mp_subadd8x1w(&t5, &t0, &t5, P51_X8); // A1,A2 <=8p; zero sum gives exactly 8p.

    // Pack A1|C1|A2|C2 before recovering the public output bound <2p.
    for (int i = 0; i < FP51_LIMBS; i++) {
        out->limb[i] = VMBLEND(0xcc, t6.limb[i], t5.limb[i]);
    }
    fp_condsub_8x1w(out, out, P51_X8);
    fp_condsub_8x1w(out, out, P51_X4);
    fp_condsub_8x1w(out, out, P51_X2);
}

// INPUT  P.c : channels 7..0 = x0 | y0 | z0 | t0 | x1 | y1 | z1 | t1.
// INPUT  A.c : channels 7..0 = a0 | b0 | c0 | d0 | a1 | b1 | c1 | d1.
// OUTPUT out: X1_0 | Z1_0 | X2_0 | Z2_0 | X1_1 | Z1_1 | X2_1 | Z2_1.
void
theta_product_point_to_montgomery_2x(vfp2_t *out,
                                      const theta_point_2x51_t *P,
                                      const theta_point_2x51_t *A)
{
    vfp2_t t0, t1, t2, t3, t4, t5;
    const __m512i left_idx = VSET(6, 7, 4, 6, 2, 3, 0, 2);
    const __m512i right_idx = VSET(7, 6, 6, 4, 3, 2, 2, 0);
    const __m512i swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i diff_idx = VSET(7, 7, 5, 5, 3, 3, 1, 1);

    // t0 = b0 | a0 | d0 | b0 | b1 | a1 | d1 | b1.
    // t1 = x0 | y0 | y0 | t0 | x1 | y1 | y1 | t1.
    for (int i = 0; i < FP51_LIMBS; i++) {
        t0.re.limb[i] = VPERMV(left_idx, A->c.re.limb[i]);
        t0.im.limb[i] = VPERMV(left_idx, A->c.im.limb[i]);
        t1.re.limb[i] = VPERMV(right_idx, P->c.re.limb[i]);
        t1.im.limb[i] = VPERMV(right_idx, P->c.im.limb[i]);
    }

    fp2_mul_8x1x1w(&t2, &t0, &t1);                  // t2 = bx | ay | dy | bt for both points.
    fp_condsub_8x1w(&t2.im, &t2.im, P51_X2); // The following +/-2p arithmetic requires <2p.

    for (int i = 0; i < FP51_LIMBS; i++) {
        t3.re.limb[i] = VPERMV(swap, t2.re.limb[i]);
        t3.im.limb[i] = VPERMV(swap, t2.im.limb[i]);
    }
    mp2_add_8x1x1w(&t4, &t2, &t3);                  // t4 = X1 | X1 | X2 | X2 for both points.
    mp2_subadd2p_8x1x1w(&t5, &t3, &t2);                  // t5 high pair lanes = Z1, Z2 for each point.
    for (int i = 0; i < FP51_LIMBS; i++) {
        t3.re.limb[i] = VPERMV(diff_idx, t5.re.limb[i]);
        t3.im.limb[i] = VPERMV(diff_idx, t5.im.limb[i]);
        out->re.limb[i] = VMBLEND(0x55, t4.re.limb[i], t3.re.limb[i]);
        out->im.limb[i] = VMBLEND(0x55, t4.im.limb[i], t3.im.limb[i]);
    }
    /* X/Z are <4p; narrow the packed output once per component. */
    fp_condsub_8x1w(&out->re, &out->re, P51_X2);
    fp_condsub_8x1w(&out->im, &out->im, P51_X2);
}

// INPUT  P[THETA_4X_XY]: x0 | y0 | x1 | y1 | x2 | y2 | x3 | y3.
// INPUT  P[THETA_4X_ZT]: z0 | t0 | z1 | t1 | z2 | t2 | z3 | t3.
// OUTPUT out[THETA_MONT_P1_XZ]:
//   X1_0 | Z1_0 | X1_1 | Z1_1 | X1_2 | Z1_2 | X1_3 | Z1_3.
// OUTPUT out[THETA_MONT_P2_XZ]:
//   X2_0 | Z2_0 | X2_1 | Z2_1 | X2_2 | Z2_2 | X2_3 | Z2_3.
void
theta_product_point_to_montgomery_4x(vfp2_t out[THETA_MONT_4X_WORDS],
                                      const vfp2_t P[THETA_POINT_4X_WORDS],
                                      const vfp2_t A[THETA_POINT_4X_WORDS])
{
    vfp2_t t0, t1, t2, t3, t4, t5, t6, t7;
    const __m512i ba_idx = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i bd_idx = VSET(6, 6, 4, 4, 2, 2, 0, 0);
    const __m512i swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i diff_idx = VSET(7, 7, 5, 5, 3, 3, 1, 1);

    // First factor: t0 = b | a for four points, t1 = x | y for four points.
    for (int i = 0; i < FP51_LIMBS; i++) {
        t0.re.limb[i] = VPERMV(ba_idx, A[THETA_4X_XY].re.limb[i]);
        t0.im.limb[i] = VPERMV(ba_idx, A[THETA_4X_XY].im.limb[i]);
        t1.re.limb[i] = P[THETA_4X_XY].re.limb[i];
        t1.im.limb[i] = P[THETA_4X_XY].im.limb[i];
    }
    fp2_mul_8x1x1w(&t2, &t0, &t1);                  // t2 = bx0 | ay0 | ... | bx3 | ay3.
    fp_condsub_8x1w(&t2.im, &t2.im, P51_X2); // The following +/-2p arithmetic requires <2p.

    for (int i = 0; i < FP51_LIMBS; i++) {
        t3.re.limb[i] = VPERMV(swap, t2.re.limb[i]);
        t3.im.limb[i] = VPERMV(swap, t2.im.limb[i]);
    }
    mp2_add_8x1x1w(&t4, &t2, &t3);                  // t4 = X1 duplicated in each pair.
    mp2_subadd2p_8x1x1w(&t5, &t3, &t2);                  // t5 high pair lanes = Z1.
    for (int i = 0; i < FP51_LIMBS; i++) {
        t3.re.limb[i] = VPERMV(diff_idx, t5.re.limb[i]);
        t3.im.limb[i] = VPERMV(diff_idx, t5.im.limb[i]);
        out[THETA_MONT_P1_XZ].re.limb[i] = VMBLEND(0x55, t4.re.limb[i], t3.re.limb[i]);
        out[THETA_MONT_P1_XZ].im.limb[i] = VMBLEND(0x55, t4.im.limb[i], t3.im.limb[i]);
    }
    fp_condsub_8x1w(&out[THETA_MONT_P1_XZ].re, &out[THETA_MONT_P1_XZ].re, P51_X2);
    fp_condsub_8x1w(&out[THETA_MONT_P1_XZ].im, &out[THETA_MONT_P1_XZ].im, P51_X2);

    // Second factor: t0 = d | b and t1 = y | t for four points.
    for (int i = 0; i < FP51_LIMBS; i++) {
        t6.re.limb[i] = VPERMV(bd_idx, A[THETA_4X_ZT].re.limb[i]);
        t6.im.limb[i] = VPERMV(bd_idx, A[THETA_4X_ZT].im.limb[i]);
        t7.re.limb[i] = VPERMV(bd_idx, A[THETA_4X_XY].re.limb[i]);
        t7.im.limb[i] = VPERMV(bd_idx, A[THETA_4X_XY].im.limb[i]);
        t0.re.limb[i] = VMBLEND(0x55, t6.re.limb[i], t7.re.limb[i]);
        t0.im.limb[i] = VMBLEND(0x55, t6.im.limb[i], t7.im.limb[i]);

        t6.re.limb[i] = VPERMV(bd_idx, P[THETA_4X_XY].re.limb[i]);
        t6.im.limb[i] = VPERMV(bd_idx, P[THETA_4X_XY].im.limb[i]);
        t7.re.limb[i] = VPERMV(bd_idx, P[THETA_4X_ZT].re.limb[i]);
        t7.im.limb[i] = VPERMV(bd_idx, P[THETA_4X_ZT].im.limb[i]);
        t1.re.limb[i] = VMBLEND(0x55, t6.re.limb[i], t7.re.limb[i]);
        t1.im.limb[i] = VMBLEND(0x55, t6.im.limb[i], t7.im.limb[i]);
    }
    fp2_mul_8x1x1w(&t2, &t0, &t1);                  // t2 = dy0 | bt0 | ... | dy3 | bt3.
    fp_condsub_8x1w(&t2.im, &t2.im, P51_X2); // The following +/-2p arithmetic requires <2p.

    for (int i = 0; i < FP51_LIMBS; i++) {
        t3.re.limb[i] = VPERMV(swap, t2.re.limb[i]);
        t3.im.limb[i] = VPERMV(swap, t2.im.limb[i]);
    }
    mp2_add_8x1x1w(&t4, &t2, &t3);                  // t4 = X2 duplicated in each pair.
    mp2_subadd2p_8x1x1w(&t5, &t3, &t2);                  // t5 high pair lanes = Z2.
    for (int i = 0; i < FP51_LIMBS; i++) {
        t3.re.limb[i] = VPERMV(diff_idx, t5.re.limb[i]);
        t3.im.limb[i] = VPERMV(diff_idx, t5.im.limb[i]);
        out[THETA_MONT_P2_XZ].re.limb[i] = VMBLEND(0x55, t4.re.limb[i], t3.re.limb[i]);
        out[THETA_MONT_P2_XZ].im.limb[i] = VMBLEND(0x55, t4.im.limb[i], t3.im.limb[i]);
    }
    fp_condsub_8x1w(&out[THETA_MONT_P2_XZ].re, &out[THETA_MONT_P2_XZ].re, P51_X2);
    fp_condsub_8x1w(&out[THETA_MONT_P2_XZ].im, &out[THETA_MONT_P2_XZ].im, P51_X2);
}

// INPUT  P/A[THETA_COORD_*] : direct 4x2x1w theta coordinates.
// Each fp8_t stores < p0.im | p0.re | ... | p3.im | p3.re >.
// OUTPUT out[THETA_MONT_X1/Z1/X2/Z2]: direct 4x2x1w product coordinates.
void
theta_product_point_to_montgomery_4x2x1w_lazy(fp8_t out[THETA_MONT_COORDS],
                                               const fp8_t P[THETA_COORDS],
                                               const fp8_t A[THETA_COORDS])
{
    fp8_t t0, t1, t2, t3;

    fp2_mul_4x2x1w(&t0, &A[THETA_COORD_Y], &P[THETA_COORD_X]); // t0 = b*x [2p].
    fp_condsub_8x1w(&t0, &t0, P51_X2); // The following +/-2p arithmetic requires <2p.
    fp2_mul_4x2x1w(&t1, &A[THETA_COORD_X], &P[THETA_COORD_Y]); // t1 = a*y [2p].
    fp_condsub_8x1w(&t1, &t1, P51_X2); // The following +/-2p arithmetic requires <2p.
    fp2_mul_4x2x1w(&t2, &A[THETA_COORD_T], &P[THETA_COORD_Y]); // t2 = d*y [2p].
    fp_condsub_8x1w(&t2, &t2, P51_X2); // The following +/-2p arithmetic requires <2p.
    fp2_mul_4x2x1w(&t3, &A[THETA_COORD_Y], &P[THETA_COORD_T]); // t3 = b*t [2p].
    fp_condsub_8x1w(&t3, &t3, P51_X2); // The following +/-2p arithmetic requires <2p.

    mp_add8x1w(&out[THETA_MONT_X1], &t0, &t1); // X1 = b*x + a*y [4p].
    mp_subadd8x1w(&out[THETA_MONT_Z1], &t1, &t0, P51_X2); // Z1 = a*y - b*x [4p].
    mp_add8x1w(&out[THETA_MONT_X2], &t2, &t3); // X2 = d*y + b*t [4p].
    mp_subadd8x1w(&out[THETA_MONT_Z2], &t3, &t2, P51_X2); // Z2 = b*t - d*y [4p].
}

void
theta_product_point_to_montgomery_4x2x1w(fp8_t out[THETA_MONT_COORDS],
                                          const fp8_t P[THETA_COORDS],
                                          const fp8_t A[THETA_COORDS])
{
    theta_product_point_to_montgomery_4x2x1w_lazy(out, P, A);
    fp_condsub_8x1w(&out[THETA_MONT_X1], &out[THETA_MONT_X1], P51_X2); // X1 [2p].
    fp_condsub_8x1w(&out[THETA_MONT_Z1], &out[THETA_MONT_Z1], P51_X2); // Z1 [2p].
    fp_condsub_8x1w(&out[THETA_MONT_X2], &out[THETA_MONT_X2], P51_X2); // X2 [2p].
    fp_condsub_8x1w(&out[THETA_MONT_Z2], &out[THETA_MONT_Z2], P51_X2); // Z2 [2p].
}

// INPUT  P/A[THETA_COORD_*]: one 8x1x1w register per theta coordinate.
// OUTPUT out[THETA_MONT_X1/Z1/X2/Z2]: one product coordinate per register.
void
theta_product_point_to_montgomery_8x(vfp2_t out[THETA_MONT_COORDS],
                                      const vfp2_t P[THETA_COORDS],
                                      const vfp2_t A[THETA_COORDS])
{
    vfp2_t t0, t1, t2, t3;

    fp2_mul_8x1x1w(&t0, &A[THETA_COORD_Y], &P[THETA_COORD_X]); // t0 = b*x [2p].
    fp_condsub_8x1w(&t0.im, &t0.im, P51_X2); // The following +/-2p arithmetic requires <2p.
    fp2_mul_8x1x1w(&t1, &A[THETA_COORD_X], &P[THETA_COORD_Y]); // t1 = a*y [2p].
    fp_condsub_8x1w(&t1.im, &t1.im, P51_X2); // The following +/-2p arithmetic requires <2p.
    fp2_mul_8x1x1w(&t2, &A[THETA_COORD_T], &P[THETA_COORD_Y]); // t2 = d*y [2p].
    fp_condsub_8x1w(&t2.im, &t2.im, P51_X2); // The following +/-2p arithmetic requires <2p.
    fp2_mul_8x1x1w(&t3, &A[THETA_COORD_Y], &P[THETA_COORD_T]); // t3 = b*t [2p].
    fp_condsub_8x1w(&t3.im, &t3.im, P51_X2); // The following +/-2p arithmetic requires <2p.

    mp2_add_8x1x1w(&out[THETA_MONT_X1], &t0, &t1); // X1 = b*x + a*y.
    fp_condsub_8x1w(&out[THETA_MONT_X1].re, &out[THETA_MONT_X1].re, P51_X2);

    fp_condsub_8x1w(&out[THETA_MONT_X1].im, &out[THETA_MONT_X1].im, P51_X2);
    mp2_subadd2p_8x1x1w(&out[THETA_MONT_Z1], &t1, &t0); // Z1 = a*y - b*x.
    fp_condsub_8x1w(&out[THETA_MONT_Z1].re, &out[THETA_MONT_Z1].re, P51_X2);
    fp_condsub_8x1w(&out[THETA_MONT_Z1].im, &out[THETA_MONT_Z1].im, P51_X2);
    mp2_add_8x1x1w(&out[THETA_MONT_X2], &t2, &t3); // X2 = d*y + b*t.
    fp_condsub_8x1w(&out[THETA_MONT_X2].re, &out[THETA_MONT_X2].re, P51_X2);
    fp_condsub_8x1w(&out[THETA_MONT_X2].im, &out[THETA_MONT_X2].im, P51_X2);
    mp2_subadd2p_8x1x1w(&out[THETA_MONT_Z2], &t3, &t2); // Z2 = b*t - d*y.
    fp_condsub_8x1w(&out[THETA_MONT_Z2].re, &out[THETA_MONT_Z2].re, P51_X2);
    fp_condsub_8x1w(&out[THETA_MONT_Z2].im, &out[THETA_MONT_Z2].im, P51_X2);
}



#if defined(__GNUC__) || defined(__clang__)
#define HD_OPT_MAYBE_UNUSED __attribute__((unused))
#else
#define HD_OPT_MAYBE_UNUSED
#endif

// Carried candidates in [0, 2p) represent zero exactly as 0 or p.
static HD_OPT_MAYBE_UNUSED __mmask8
fp8_zero_mod_p_mask_8x1x1w(const fp8_t *A)
{
    __m512i zero = VZERO, prime = VZERO;

    for (int i = 0; i < FP51_LIMBS; i++) {
        zero = VOR(zero, A->limb[i]);
        prime = VOR(prime, VXOR(A->limb[i], VSET1(P51[i])));
    }
    return VCMPEQM(zero, VZERO) | VCMPEQM(prime, VZERO);
}

uint32_t
get_index_splitting_zero_mask_1x(const theta_point_2x51_t *A)
{
    vfp2_t C0, C1;

    get_index_splitting_candidates_1x(&C0, &C1, A);

    // Candidate packing is not the reference order. Return the lane-zero
    // results as a 10-bit scalar mask in splitting_comput() order.
    const uint32_t c0 = (uint32_t)(fp8_zero_mod_p_mask_8x1x1w(&C0.re) &
                                   fp8_zero_mod_p_mask_8x1x1w(&C0.im));
    const uint32_t c1 = (uint32_t)(fp8_zero_mod_p_mask_8x1x1w(&C1.re) &
                                   fp8_zero_mod_p_mask_8x1x1w(&C1.im)) & 0xc0u;
    return
        (((c0 >> 7) & 1u) << 0) |  // U00
        (((c0 >> 3) & 1u) << 1) |  // U01
        (((c0 >> 1) & 1u) << 2) |  // U02
        (((c1 >> 7) & 1u) << 3) |  // U03
        (((c0 >> 6) & 1u) << 4) |  // U10
        (((c0 >> 0) & 1u) << 5) |  // U12
        (((c0 >> 5) & 1u) << 6) |  // U20
        (((c0 >> 2) & 1u) << 7) |  // U21
        (((c0 >> 4) & 1u) << 8) |  // U30
        (((c1 >> 6) & 1u) << 9);   // U33
}

#ifndef NDEBUG
int
get_index_splitting_is_unique_1x(const theta_point_2x51_t *A)
{
    const uint32_t zero_candidates = get_index_splitting_zero_mask_1x(A);

    return zero_candidates != 0 &&
           (zero_candidates & (zero_candidates - 1u)) == 0;
}
#endif
