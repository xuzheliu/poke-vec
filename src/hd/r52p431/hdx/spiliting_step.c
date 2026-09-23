#include "hd_opt.h"
#include "fp431_vec.h"

// INPUT  A  : channels 7..0 = a | b | c | d | scratch | scratch | scratch | scratch.
// OUTPUT C0 : channels 7..0 = U00 | U10 | U20 | U30 | 2U01 | 2U21 | 2U02 | 2U12.
// OUTPUT C1 : channels 7..0 = 2U03 | 2U33 | unused | unused | unused | unused | unused | unused.
// Cross candidates are scaled by 2: 2Uij = 4*(...).  This preserves zero tests.
void
get_index_splitting_candidates_1x(vfp2_t *C0, vfp2_t *C1, const theta_point_2x52_t *A)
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
    for (int i = 0; i < FP52_LIMBS; i++) {
        t0.re.limb[i] = VPERMV(x0_l, A->c.re.limb[i]);
        t0.im.limb[i] = VPERMV(x0_l, A->c.im.limb[i]);
        t1.re.limb[i] = VPERMV(x0_r, A->c.re.limb[i]);
        t1.im.limb[i] = VPERMV(x0_r, A->c.im.limb[i]);
    }
    fp2_add_8x1x1w_raw(&t2, &t0, &t1);   // t2 = a+b | b+a | c+d | d+c | a+b | a+b | c+d | c+d [4p], consumed by sqr.
    fp2_sub_8x1x1w_add2p(&t3, &t0, &t1); // t3 = a-b | b-a | c-d | d-c | a-b | a-b | c-d | c-d [4p], consumed by sqr.
    for (int i = 0; i < FP52_LIMBS; i++) {
        t4.re.limb[i] = VMBLEND(0x55, t2.re.limb[i], t3.re.limb[i]);
        t4.im.limb[i] = VMBLEND(0x55, t2.im.limb[i], t3.im.limb[i]);
        X0.re.limb[i] = VMBLEND(0x0f, A->c.re.limb[i], t4.re.limb[i]);
        X0.im.limb[i] = VMBLEND(0x0f, A->c.im.limb[i], t4.im.limb[i]);
    }
    fp2_sqr_8x1x1w(&Y0, &X0);            // Y0 = a2 | b2 | c2 | d2 | (a+b)^2 | (a-b)^2 | (c+d)^2 | (c-d)^2.

    // H0 = H4(a2,b2,c2,d2) | H4((a+b)^2,(a-b)^2,(c+d)^2,(c-d)^2).
    for (int i = 0; i < FP52_LIMBS; i++) {
        t0.re.limb[i] = VPERMV(swap, Y0.re.limb[i]);
        t0.im.limb[i] = VPERMV(swap, Y0.im.limb[i]);
    }
    fp2_add_8x1x1w_raw(&t1, &Y0, &t0);       // t1 = pair sums.
    fp2_sub_8x1x1w_add2p(&t2, &Y0, &t0);       // t2 = pair differences.
    for (int i = 0; i < FP52_LIMBS; i++) {
        t3.re.limb[i] = VPERMV(diff_idx, t2.re.limb[i]);
        t3.im.limb[i] = VPERMV(diff_idx, t2.im.limb[i]);
        t4.re.limb[i] = VMBLEND(0x55, t1.re.limb[i], t3.re.limb[i]);
        t4.im.limb[i] = VMBLEND(0x55, t1.im.limb[i], t3.im.limb[i]);
        t0.re.limb[i] = VPERMV(cdab, t4.re.limb[i]);
        t0.im.limb[i] = VPERMV(cdab, t4.im.limb[i]);
    }
    fp2_add_8x1x1w_raw(&t1, &t4, &t0);       // t1 = four-point sums.
    fp2_sub_8x1x1w_add4p(&t2, &t4, &t0);       // t2 = four-point differences.
    for (int i = 0; i < FP52_LIMBS; i++) {
        t3.re.limb[i] = VPERMV(hdiff_idx, t2.re.limb[i]);
        t3.im.limb[i] = VPERMV(hdiff_idx, t2.im.limb[i]);
        H0.re.limb[i] = VMBLEND(0x33, t1.re.limb[i], t3.re.limb[i]);
        H0.im.limb[i] = VMBLEND(0x33, t1.im.limb[i], t3.im.limb[i]);
    }

    // X1 = a+c | a-c | b+d | b-d | a+d | a-d | b+c | b-c.
    for (int i = 0; i < FP52_LIMBS; i++) {
        t0.re.limb[i] = VPERMV(x1_l, A->c.re.limb[i]);
        t0.im.limb[i] = VPERMV(x1_l, A->c.im.limb[i]);
        t1.re.limb[i] = VPERMV(x1_r, A->c.re.limb[i]);
        t1.im.limb[i] = VPERMV(x1_r, A->c.im.limb[i]);
    }
    fp2_add_8x1x1w_raw(&t2, &t0, &t1);   // t2 = cross-pair sums [4p], consumed by sqr.
    fp2_sub_8x1x1w_add2p(&t3, &t0, &t1); // t3 = cross-pair differences [4p], consumed by sqr.
    for (int i = 0; i < FP52_LIMBS; i++) {
        X1.re.limb[i] = VMBLEND(0x55, t2.re.limb[i], t3.re.limb[i]);
        X1.im.limb[i] = VMBLEND(0x55, t2.im.limb[i], t3.im.limb[i]);
    }
    fp2_sqr_8x1x1w(&Y1, &X1);            // Y1 = (a+c)^2 | (a-c)^2 | ... | (b-c)^2.

    // H1 high half contains 4(ac+bd), *, 4(ac-bd), *.  Low half contains 4(ad+bc), *, 4(ad-bc), *.
    for (int i = 0; i < FP52_LIMBS; i++) {
        t0.re.limb[i] = VPERMV(swap, Y1.re.limb[i]);
        t0.im.limb[i] = VPERMV(swap, Y1.im.limb[i]);
    }
    fp2_add_8x1x1w_raw(&t1, &Y1, &t0);       // t1 = pair sums.
    fp2_sub_8x1x1w_add2p(&t2, &Y1, &t0);       // t2 = pair differences.
    for (int i = 0; i < FP52_LIMBS; i++) {
        t3.re.limb[i] = VPERMV(diff_idx, t2.re.limb[i]);
        t3.im.limb[i] = VPERMV(diff_idx, t2.im.limb[i]);
        t4.re.limb[i] = VMBLEND(0x55, t1.re.limb[i], t3.re.limb[i]);
        t4.im.limb[i] = VMBLEND(0x55, t1.im.limb[i], t3.im.limb[i]);
        t0.re.limb[i] = VPERMV(cdab, t4.re.limb[i]);
        t0.im.limb[i] = VPERMV(cdab, t4.im.limb[i]);
    }
    fp2_add_8x1x1w_raw(&t1, &t4, &t0);       // t1 = four-point sums.
    fp2_sub_8x1x1w_add4p(&t2, &t4, &t0);       // t2 = four-point differences.
    for (int i = 0; i < FP52_LIMBS; i++) {
        t3.re.limb[i] = VPERMV(hdiff_idx, t2.re.limb[i]);
        t3.im.limb[i] = VPERMV(hdiff_idx, t2.im.limb[i]);
        H1.re.limb[i] = VMBLEND(0x33, t1.re.limb[i], t3.re.limb[i]);
        H1.im.limb[i] = VMBLEND(0x33, t1.im.limb[i], t3.im.limb[i]);
    }

    // Both H4 results are <8p; zero tests consume the <2p boundary.
    fp8_cond_sub_4p(&H0.re, &H0.re);
    fp8_cond_sub_2p(&H0.re, &H0.re);
    fp8_cond_sub_4p(&H0.im, &H0.im);
    fp8_cond_sub_2p(&H0.im, &H0.im);
    fp8_cond_sub_4p(&H1.re, &H1.re);
    fp8_cond_sub_2p(&H1.re, &H1.re);
    fp8_cond_sub_4p(&H1.im, &H1.im);
    fp8_cond_sub_2p(&H1.im, &H1.im);

    // C0 high half keeps H0[7..4] = U00 | U10 | U20 | U30.
    // C0 low half picks H0[2], H0[0], H1[6], H1[4] = 2U01 | 2U21 | 2U02 | 2U12.
    for (int i = 0; i < FP52_LIMBS; i++) {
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
    for (int i = 0; i < FP52_LIMBS; i++) {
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
theta_to_product_1x4x2x1w(fp8_52 *out, const fp8_52 *A)
{
    fp8_52 t0, t1, t2, t3, t4, t5, t6;
    const __m512i xy_l = VSET(7, 6, 7, 6, 5, 4, 5, 4);
    const __m512i yt_r = VSET(5, 4, 5, 4, 1, 0, 1, 0);

    fp2_sqr_4x2x1w(&t1, A);                         // t1 = V(x^2, y^2, z^2, t^2).
    fp2_sqr_4x2x1w(&t2, &t1);                       // t2 = V(x^4, y^4, z^4, t^4).

    // t3 = V(x^4, x^4, y^4, y^4), t4 = V(y^4, y^4, t^4, t^4).
    for (int i = 0; i < FP52_LIMBS; i++) {
        t3.limb[i] = VPERMV(xy_l, t2.limb[i]);
        t4.limb[i] = VPERMV(yt_r, t2.limb[i]);
    }

    fp2_add_4x2x1w(&t5, &t3, &t4);                  // t5 = V(x4+y4, x4+y4, y4+t4, y4+t4).
    fp2_sub_4x2x1w(&t6, &t3, &t4);                  // t6 = V(x4-y4, x4-y4, y4-t4, y4-t4).
    fp2_add_4x2x1w(&t5, &t5, &t5);                  // t5 = V(2*(x4+y4), *, 2*(y4+t4), *).

    for (int i = 0; i < FP52_LIMBS; i++) {
        t0.limb[i] = VZERO;
    }
    fp2_sub_4x2x1w(&t5, &t0, &t5);                  // t5 = V(A1, A1, A2, A2).

    // out = V(A1, C1, A2, C2).  Select full fp2 pairs 0 and 2 from t5.
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->limb[i] = VMBLEND(0xcc, t6.limb[i], t5.limb[i]);
    }
}

// INPUT  P.c : channels 7..0 = x0 | y0 | z0 | t0 | x1 | y1 | z1 | t1.
// INPUT  A.c : channels 7..0 = a0 | b0 | c0 | d0 | a1 | b1 | c1 | d1.
// OUTPUT out: X1_0 | Z1_0 | X2_0 | Z2_0 | X1_1 | Z1_1 | X2_1 | Z2_1.
void
theta_product_point_to_montgomery_2x(vfp2_t *out,
                                      const theta_point_2x52_t *P,
                                      const theta_point_2x52_t *A)
{
    vfp2_t t0, t1, t2, t3, t4, t5;
    const __m512i left_idx = VSET(6, 7, 4, 6, 2, 3, 0, 2);
    const __m512i right_idx = VSET(7, 6, 6, 4, 3, 2, 2, 0);
    const __m512i swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i diff_idx = VSET(7, 7, 5, 5, 3, 3, 1, 1);

    // t0 = b0 | a0 | d0 | b0 | b1 | a1 | d1 | b1.
    // t1 = x0 | y0 | y0 | t0 | x1 | y1 | y1 | t1.
    for (int i = 0; i < FP52_LIMBS; i++) {
        t0.re.limb[i] = VPERMV(left_idx, A->c.re.limb[i]);
        t0.im.limb[i] = VPERMV(left_idx, A->c.im.limb[i]);
        t1.re.limb[i] = VPERMV(right_idx, P->c.re.limb[i]);
        t1.im.limb[i] = VPERMV(right_idx, P->c.im.limb[i]);
    }

    fp2_mul_8x1x1w(&t2, &t0, &t1);                  // t2 = bx | ay | dy | bt for both points.

    for (int i = 0; i < FP52_LIMBS; i++) {
        t3.re.limb[i] = VPERMV(swap, t2.re.limb[i]);
        t3.im.limb[i] = VPERMV(swap, t2.im.limb[i]);
    }
    fp2_add_8x1x1w(&t4, &t2, &t3);                  // t4 = X1 | X1 | X2 | X2 for both points.
    fp2_sub_8x1x1w(&t5, &t3, &t2);                  // t5 high pair lanes = Z1, Z2 for each point.
    for (int i = 0; i < FP52_LIMBS; i++) {
        t3.re.limb[i] = VPERMV(diff_idx, t5.re.limb[i]);
        t3.im.limb[i] = VPERMV(diff_idx, t5.im.limb[i]);
        out->re.limb[i] = VMBLEND(0x55, t4.re.limb[i], t3.re.limb[i]);
        out->im.limb[i] = VMBLEND(0x55, t4.im.limb[i], t3.im.limb[i]);
    }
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
    for (int i = 0; i < FP52_LIMBS; i++) {
        t0.re.limb[i] = VPERMV(ba_idx, A[THETA_4X_XY].re.limb[i]);
        t0.im.limb[i] = VPERMV(ba_idx, A[THETA_4X_XY].im.limb[i]);
        t1.re.limb[i] = P[THETA_4X_XY].re.limb[i];
        t1.im.limb[i] = P[THETA_4X_XY].im.limb[i];
    }
    fp2_mul_8x1x1w(&t2, &t0, &t1);                  // t2 = bx0 | ay0 | ... | bx3 | ay3.

    for (int i = 0; i < FP52_LIMBS; i++) {
        t3.re.limb[i] = VPERMV(swap, t2.re.limb[i]);
        t3.im.limb[i] = VPERMV(swap, t2.im.limb[i]);
    }
    fp2_add_8x1x1w(&t4, &t2, &t3);                  // t4 = X1 duplicated in each pair.
    fp2_sub_8x1x1w(&t5, &t3, &t2);                  // t5 high pair lanes = Z1.
    for (int i = 0; i < FP52_LIMBS; i++) {
        t3.re.limb[i] = VPERMV(diff_idx, t5.re.limb[i]);
        t3.im.limb[i] = VPERMV(diff_idx, t5.im.limb[i]);
        out[THETA_MONT_P1_XZ].re.limb[i] = VMBLEND(0x55, t4.re.limb[i], t3.re.limb[i]);
        out[THETA_MONT_P1_XZ].im.limb[i] = VMBLEND(0x55, t4.im.limb[i], t3.im.limb[i]);
    }

    // Second factor: t0 = d | b and t1 = y | t for four points.
    for (int i = 0; i < FP52_LIMBS; i++) {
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

    for (int i = 0; i < FP52_LIMBS; i++) {
        t3.re.limb[i] = VPERMV(swap, t2.re.limb[i]);
        t3.im.limb[i] = VPERMV(swap, t2.im.limb[i]);
    }
    fp2_add_8x1x1w(&t4, &t2, &t3);                  // t4 = X2 duplicated in each pair.
    fp2_sub_8x1x1w(&t5, &t3, &t2);                  // t5 high pair lanes = Z2.
    for (int i = 0; i < FP52_LIMBS; i++) {
        t3.re.limb[i] = VPERMV(diff_idx, t5.re.limb[i]);
        t3.im.limb[i] = VPERMV(diff_idx, t5.im.limb[i]);
        out[THETA_MONT_P2_XZ].re.limb[i] = VMBLEND(0x55, t4.re.limb[i], t3.re.limb[i]);
        out[THETA_MONT_P2_XZ].im.limb[i] = VMBLEND(0x55, t4.im.limb[i], t3.im.limb[i]);
    }
}

// INPUT  P/A[THETA_COORD_*] : direct 4x2x1w theta coordinates.
// Each fp8_52 stores < p0.im | p0.re | ... | p3.im | p3.re >.
// OUTPUT out[THETA_MONT_X1/Z1/X2/Z2]: direct 4x2x1w product coordinates.
void
theta_product_point_to_montgomery_4x2x1w_lazy(fp8_52 out[THETA_MONT_COORDS],
                                               const fp8_52 P[THETA_COORDS],
                                               const fp8_52 A[THETA_COORDS])
{
    fp8_52 t0, t1, t2, t3;

    fp2_mul_4x2x1w(&t0, &A[THETA_COORD_Y], &P[THETA_COORD_X]); // t0 = b*x [2p].
    fp2_mul_4x2x1w(&t1, &A[THETA_COORD_X], &P[THETA_COORD_Y]); // t1 = a*y [2p].
    fp2_mul_4x2x1w(&t2, &A[THETA_COORD_T], &P[THETA_COORD_Y]); // t2 = d*y [2p].
    fp2_mul_4x2x1w(&t3, &A[THETA_COORD_Y], &P[THETA_COORD_T]); // t3 = b*t [2p].

    fp2_add_4x2x1w_raw(&out[THETA_MONT_X1], &t0, &t1); // X1 = b*x + a*y [4p].
    fp2_sub_4x2x1w_add2p(&out[THETA_MONT_Z1], &t1, &t0); // Z1 = a*y - b*x [4p].
    fp2_add_4x2x1w_raw(&out[THETA_MONT_X2], &t2, &t3); // X2 = d*y + b*t [4p].
    fp2_sub_4x2x1w_add2p(&out[THETA_MONT_Z2], &t3, &t2); // Z2 = b*t - d*y [4p].
}

void
theta_product_point_to_montgomery_4x2x1w(fp8_52 out[THETA_MONT_COORDS],
                                          const fp8_52 P[THETA_COORDS],
                                          const fp8_52 A[THETA_COORDS])
{
    theta_product_point_to_montgomery_4x2x1w_lazy(out, P, A);
    fp8_cond_sub_2p(&out[THETA_MONT_X1], &out[THETA_MONT_X1]); // X1 [2p].
    fp8_cond_sub_2p(&out[THETA_MONT_Z1], &out[THETA_MONT_Z1]); // Z1 [2p].
    fp8_cond_sub_2p(&out[THETA_MONT_X2], &out[THETA_MONT_X2]); // X2 [2p].
    fp8_cond_sub_2p(&out[THETA_MONT_Z2], &out[THETA_MONT_Z2]); // Z2 [2p].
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
    fp2_mul_8x1x1w(&t1, &A[THETA_COORD_X], &P[THETA_COORD_Y]); // t1 = a*y [2p].
    fp2_mul_8x1x1w(&t2, &A[THETA_COORD_T], &P[THETA_COORD_Y]); // t2 = d*y [2p].
    fp2_mul_8x1x1w(&t3, &A[THETA_COORD_Y], &P[THETA_COORD_T]); // t3 = b*t [2p].

    fp2_add_8x1x1w(&out[THETA_MONT_X1], &t0, &t1); // X1 = b*x + a*y.
    fp2_sub_8x1x1w(&out[THETA_MONT_Z1], &t1, &t0); // Z1 = a*y - b*x.
    fp2_add_8x1x1w(&out[THETA_MONT_X2], &t2, &t3); // X2 = d*y + b*t.
    fp2_sub_8x1x1w(&out[THETA_MONT_Z2], &t3, &t2); // Z2 = b*t - d*y.
}



#if defined(__GNUC__) || defined(__clang__)
#define HD_OPT_MAYBE_UNUSED __attribute__((unused))
#else
#define HD_OPT_MAYBE_UNUSED
#endif

static int
fp52_is_zero_splitting_boundary(const fp52_t a)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        if (a[i] != 0) {
            return 0;
        }
    }
    return 1;
}

// Lazy-reduction zero test for splitting candidates.  This is a selection
// boundary, so unpack and canonicalize before building the physical zero mask
// instead of forcing strict reduction inside the producer kernels.
static HD_OPT_MAYBE_UNUSED __mmask8
fp8_zero_mod_p_mask_8x1x1w(const fp8_52 *A)
{
    fp52_t lane[8], reduced;
    __mmask8 mask = 0;

    fp8_unpack_8elements(lane, A);
    for (int i = 0; i < 8; i++) {
        fp52_normalize_boundary(reduced, lane[i]);
        if (fp52_is_zero_splitting_boundary(reduced)) {
            mask |= (__mmask8)(1u << i);
        }
    }
    return mask;
}

int
get_index_splitting_1x(int *out_i, int *out_j, const theta_point_2x52_t *A)
{
    static const int even_i[10] = { 0, 0, 0, 0, 1, 1, 2, 2, 3, 3 };
    static const int even_j[10] = { 0, 1, 2, 3, 0, 2, 0, 1, 0, 3 };
    vfp2_t C0, C1;

    get_index_splitting_candidates_1x(&C0, &C1, A);

    // Candidate packing is not the reference order. Build a 10-bit scalar mask
    // from the lane-zero masks, then use ctz to match splitting_comput()'s
    // first-zero semantics.
    const uint32_t c0 = (uint32_t)(fp8_zero_mod_p_mask_8x1x1w(&C0.re) &
                                   fp8_zero_mod_p_mask_8x1x1w(&C0.im));
    const uint32_t c1 = (uint32_t)(fp8_zero_mod_p_mask_8x1x1w(&C1.re) &
                                   fp8_zero_mod_p_mask_8x1x1w(&C1.im)) & 0xc0u;
    const uint32_t zero_candidates =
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

    if (zero_candidates == 0) {
        return 0;
    }

    const int idx = __builtin_ctz(zero_candidates);
    *out_i = even_i[idx];
    *out_j = even_j[idx];
    return 1;
}
