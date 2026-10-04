#include "eval.h"
static void
gluing_broadcast_product_coord_2x(vfp2_t *out, const vfp2_t *product, int coord)
{
    __m512i idx;

    // product lanes 7..0 = x0|y0|z0|t0|x1|y1|z1|t1.
    // Broadcast the selected coordinate within each 4-lane point group.
    switch (coord) {
    case 0:
        idx = VSET(7, 7, 7, 7, 3, 3, 3, 3);
        break;
    case 1:
        idx = VSET(6, 6, 6, 6, 2, 2, 2, 2);
        break;
    case 2:
        idx = VSET(5, 5, 5, 5, 1, 1, 1, 1);
        break;
    default:
        idx = VSET(4, 4, 4, 4, 0, 0, 0, 0);
        break;
    }

    for (int i = 0; i < FP51_LIMBS; i++) {
        out->re.limb[i] = VPERMV(idx, product->re.limb[i]);
        out->im.limb[i] = VPERMV(idx, product->im.limb[i]);
    }
}
static void
gluing_vfp2_reduce_lt8p_to_lt4p(vfp2_t *r)
{
    fp_condsub_8x1w(&r->re, &r->re, P51_X4);
    fp_condsub_8x1w(&r->im, &r->im, P51_X4);
}
__attribute__((noinline, aligned(64))) void
gluing_reference(theta_point_2x51_t *out,
                                  const fp8_t *add_u,
                                  const fp8_t *add_v,
                                  const fp8_t *add_w,
                                  const vfp2_t *yyxx,
                                  const vfp2_t N[THETA_MATRIX_COLUMNS])
{
    fp8_t add_p;
    vfp2_t op0, op1, p0, p1, U, V, NU, NV;
    theta_point_2x51_t T;
    __m512i lane;
    const __m512i e1_re = VSET(6, 6, 6, 6, 2, 2, 2, 2);
    const __m512i e1_im = VSET(7, 7, 7, 7, 3, 3, 3, 3);
    const __m512i e2_re = VSET(4, 4, 4, 4, 0, 0, 0, 0);
    const __m512i e2_im = VSET(5, 5, 5, 5, 1, 1, 1, 1);

    // p0 = u1*u2 | v1*v2 | u1*w2 | w1*u2 for both evaluated points.
    for (int i = 0; i < FP51_LIMBS; i++) {
        op0.re.limb[i] = VPERMV(e1_re, add_u->limb[i]);
        lane = VPERMV(e1_re, add_v->limb[i]);
        op0.re.limb[i] = VMBLEND(0x44, op0.re.limb[i], lane);
        lane = VPERMV(e1_re, add_w->limb[i]);
        op0.re.limb[i] = VMBLEND(0x11, op0.re.limb[i], lane);
        op0.im.limb[i] = VPERMV(e1_im, add_u->limb[i]);
        lane = VPERMV(e1_im, add_v->limb[i]);
        op0.im.limb[i] = VMBLEND(0x44, op0.im.limb[i], lane);
        lane = VPERMV(e1_im, add_w->limb[i]);
        op0.im.limb[i] = VMBLEND(0x11, op0.im.limb[i], lane);

        op1.re.limb[i] = VPERMV(e2_re, add_u->limb[i]);
        lane = VPERMV(e2_re, add_v->limb[i]);
        op1.re.limb[i] = VMBLEND(0x44, op1.re.limb[i], lane);
        lane = VPERMV(e2_re, add_w->limb[i]);
        op1.re.limb[i] = VMBLEND(0x22, op1.re.limb[i], lane);
        op1.im.limb[i] = VPERMV(e2_im, add_u->limb[i]);
        lane = VPERMV(e2_im, add_v->limb[i]);
        op1.im.limb[i] = VMBLEND(0x44, op1.im.limb[i], lane);
        lane = VPERMV(e2_im, add_w->limb[i]);
        op1.im.limb[i] = VMBLEND(0x22, op1.im.limb[i], lane);
    }
    fp2_mul_8x1x1w(&p0, &op0, &op1);

    // p1 = w1*w2 | (u1+v1)*(u2+v2) | v1*w2 | w1*v2 for both points.
    mp_add8x1w(&add_p, add_u, add_v); // [4p], immediately multiplied
    for (int i = 0; i < FP51_LIMBS; i++) {
        op0.re.limb[i] = VPERMV(e1_re, add_w->limb[i]);
        lane = VPERMV(e1_re, add_p.limb[i]);
        op0.re.limb[i] = VMBLEND(0x44, op0.re.limb[i], lane);
        lane = VPERMV(e1_re, add_v->limb[i]);
        op0.re.limb[i] = VMBLEND(0x22, op0.re.limb[i], lane);
        op0.im.limb[i] = VPERMV(e1_im, add_w->limb[i]);
        lane = VPERMV(e1_im, add_p.limb[i]);
        op0.im.limb[i] = VMBLEND(0x44, op0.im.limb[i], lane);
        lane = VPERMV(e1_im, add_v->limb[i]);
        op0.im.limb[i] = VMBLEND(0x22, op0.im.limb[i], lane);

        op1.re.limb[i] = VPERMV(e2_re, add_w->limb[i]);
        lane = VPERMV(e2_re, add_p.limb[i]);
        op1.re.limb[i] = VMBLEND(0x44, op1.re.limb[i], lane);
        lane = VPERMV(e2_re, add_v->limb[i]);
        op1.re.limb[i] = VMBLEND(0x11, op1.re.limb[i], lane);
        op1.im.limb[i] = VPERMV(e2_im, add_w->limb[i]);
        lane = VPERMV(e2_im, add_p.limb[i]);
        op1.im.limb[i] = VMBLEND(0x44, op1.im.limb[i], lane);
        lane = VPERMV(e2_im, add_v->limb[i]);
        op1.im.limb[i] = VMBLEND(0x11, op1.im.limb[i], lane);
    }
    fp2_mul_8x1x1w(&p1, &op0, &op1);

    // U = (u1*u2+v1*v2, u1*w2, w1*u2, w1*w2), below 4p.
    gluing_broadcast_product_coord_2x(&op0, &p0, 0);
    gluing_broadcast_product_coord_2x(&op1, &p0, 1);
    mp2_add_8x1x1w(&op1, &op0, &op1);             // U.x [4p], repeated.
    U = op1;
    gluing_broadcast_product_coord_2x(&op0, &p0, 2);
    for (int i = 0; i < FP51_LIMBS; i++) {
        U.re.limb[i] = VMBLEND(0x44, U.re.limb[i], op0.re.limb[i]);
        U.im.limb[i] = VMBLEND(0x44, U.im.limb[i], op0.im.limb[i]);
    }
    gluing_broadcast_product_coord_2x(&op0, &p0, 3);
    for (int i = 0; i < FP51_LIMBS; i++) {
        U.re.limb[i] = VMBLEND(0x22, U.re.limb[i], op0.re.limb[i]);
        U.im.limb[i] = VMBLEND(0x22, U.im.limb[i], op0.im.limb[i]);
    }
    gluing_broadcast_product_coord_2x(&op0, &p1, 0);
    for (int i = 0; i < FP51_LIMBS; i++) {
        U.re.limb[i] = VMBLEND(0x11, U.re.limb[i], op0.re.limb[i]);
        U.im.limb[i] = VMBLEND(0x11, U.im.limb[i], op0.im.limb[i]);
    }

    // V = (v1*u2+u1*v2, v1*w2, w1*v2, 0), below 6p.
    gluing_broadcast_product_coord_2x(&op0, &p1, 1);
    mp2_subadd4p_8x1x1w(&V, &op0, &op1);             // V.x [6p], repeated.
    gluing_broadcast_product_coord_2x(&op0, &p1, 2);
    for (int i = 0; i < FP51_LIMBS; i++) {
        V.re.limb[i] = VMBLEND(0x44, V.re.limb[i], op0.re.limb[i]);
        V.im.limb[i] = VMBLEND(0x44, V.im.limb[i], op0.im.limb[i]);
    }
    gluing_broadcast_product_coord_2x(&op0, &p1, 3);
    for (int i = 0; i < FP51_LIMBS; i++) {
        V.re.limb[i] = VMBLEND(0x22, V.re.limb[i], op0.re.limb[i]);
        V.im.limb[i] = VMBLEND(0x22, V.im.limb[i], op0.im.limb[i]);
        V.re.limb[i] = VMBLEND(0x11, V.re.limb[i], VZERO);
        V.im.limb[i] = VMBLEND(0x11, V.im.limb[i], VZERO);
    }

    // V < 6p and change-of-basis N < 2p: |real product| < 12p^2,
    // imaginary product < 24p^2 < pR. M8 therefore still returns <2p.

    // NU = N*U.  Four column products are full M8 operations; the lazy sum
    // remains below 8p, which S8 accepts directly.
    gluing_broadcast_product_coord_2x(&op0, &U, 0);
    fp2_mul_8x1x1w(&p0, &op0, &N[0]);
    gluing_broadcast_product_coord_2x(&op0, &U, 1);
    fp2_mul_8x1x1w(&p1, &op0, &N[1]);
    mp2_add_8x1x1w(&p0, &p0, &p1);
    gluing_broadcast_product_coord_2x(&op0, &U, 2);
    fp2_mul_8x1x1w(&p1, &op0, &N[2]);
    mp2_add_8x1x1w(&p0, &p0, &p1);
    gluing_broadcast_product_coord_2x(&op0, &U, 3);
    fp2_mul_8x1x1w(&p1, &op0, &N[3]);
    mp2_add_8x1x1w(&NU, &p0, &p1);

    // NV = N*V.  The official apply_isomorphism_vec_2 skips V.t == 0,
    // so only three column products are needed (Algorithm 13, lines 11/15).
    gluing_broadcast_product_coord_2x(&op0, &V, 0);
    fp2_mul_8x1x1w(&p0, &op0, &N[0]);
    gluing_broadcast_product_coord_2x(&op0, &V, 1);
    fp2_mul_8x1x1w(&p1, &op0, &N[1]);
    mp2_add_8x1x1w(&p0, &p0, &p1);
    gluing_broadcast_product_coord_2x(&op0, &V, 2);
    fp2_mul_8x1x1w(&p1, &op0, &N[2]);
    mp2_add_8x1x1w(&NV, &p0, &p1);            // NV [6p]

    fp2_sqr_8x1x1w(&NU, &NU);
    fp2_sqr_8x1x1w(&NV, &NV);
    fp2_sub_8x1x1w(&T.c, &NU, &NV);                   // T = S(N*U)-S(N*V).

    *out=T;
}
__attribute__((noinline, aligned(64))) void
gluing_rewrite(theta_point_2x51_t *out,
                          const fp8_t *add_u,
                          const fp8_t *add_v,
                          const fp8_t *add_w,
                          const vfp2_t *yyxx,
                          const vfp2_t N[THETA_MATRIX_COLUMNS])
{
    vfp2_t Pp[THETA_PRODUCT_2X_WORDS], Pm[THETA_PRODUCT_2X_WORDS];
    theta_point_2x51_t Up, Um, T;
    fp8_t add_p, add_m;
    vfp2_t t1, t2;
    const __m512i idx13_re = VSET(6, 6, 6, 6, 2, 2, 2, 2);
    const __m512i idx13_im = VSET(7, 7, 7, 7, 3, 3, 3, 3);
    const __m512i idx24_re = VSET(4, 4, 4, 4, 0, 0, 0, 0);
    const __m512i idx24_im = VSET(5, 5, 5, 5, 1, 1, 1, 1);

    mp_add8x1w(&add_p, add_u, add_v); // [4p], immediately multiplied            // add_p = u+v for E1/E2 lanes.
    mp_subadd8x1w(&add_m, add_u, add_v, P51_X2); // [4p], immediately multiplied            // add_m = u-v for E1/E2 lanes.

    for (int i = 0; i < FP51_LIMBS; i++) {
        // Pp.left = u1+v1 | u1+v1 | w1 | w1 for both evaluated points.
        t1.re.limb[i] = VPERMV(idx13_re, add_p.limb[i]);
        t1.im.limb[i] = VPERMV(idx13_im, add_p.limb[i]);
        t2.re.limb[i] = VPERMV(idx13_re, add_w->limb[i]);
        t2.im.limb[i] = VPERMV(idx13_im, add_w->limb[i]);
        Pp[THETA_PRODUCT_LEFT].re.limb[i] = VMBLEND(0x33, t1.re.limb[i], t2.re.limb[i]);
        Pp[THETA_PRODUCT_LEFT].im.limb[i] = VMBLEND(0x33, t1.im.limb[i], t2.im.limb[i]);

        // Pp.right = u2+v2 | w2 | u2+v2 | w2 for both evaluated points.
        t1.re.limb[i] = VPERMV(idx24_re, add_p.limb[i]);
        t1.im.limb[i] = VPERMV(idx24_im, add_p.limb[i]);
        t2.re.limb[i] = VPERMV(idx24_re, add_w->limb[i]);
        t2.im.limb[i] = VPERMV(idx24_im, add_w->limb[i]);
        Pp[THETA_PRODUCT_RIGHT].re.limb[i] = VMBLEND(0x55, t1.re.limb[i], t2.re.limb[i]);
        Pp[THETA_PRODUCT_RIGHT].im.limb[i] = VMBLEND(0x55, t1.im.limb[i], t2.im.limb[i]);

        // Pm.left = u1-v1 | u1-v1 | w1 | w1 for both evaluated points.
        t1.re.limb[i] = VPERMV(idx13_re, add_m.limb[i]);
        t1.im.limb[i] = VPERMV(idx13_im, add_m.limb[i]);
        t2.re.limb[i] = VPERMV(idx13_re, add_w->limb[i]);
        t2.im.limb[i] = VPERMV(idx13_im, add_w->limb[i]);
        Pm[THETA_PRODUCT_LEFT].re.limb[i] = VMBLEND(0x33, t1.re.limb[i], t2.re.limb[i]);
        Pm[THETA_PRODUCT_LEFT].im.limb[i] = VMBLEND(0x33, t1.im.limb[i], t2.im.limb[i]);

        // Pm.right = u2-v2 | w2 | u2-v2 | w2 for both evaluated points.
        t1.re.limb[i] = VPERMV(idx24_re, add_m.limb[i]);
        t1.im.limb[i] = VPERMV(idx24_im, add_m.limb[i]);
        t2.re.limb[i] = VPERMV(idx24_re, add_w->limb[i]);
        t2.im.limb[i] = VPERMV(idx24_im, add_w->limb[i]);
        Pm[THETA_PRODUCT_RIGHT].re.limb[i] = VMBLEND(0x55, t1.re.limb[i], t2.re.limb[i]);
        Pm[THETA_PRODUCT_RIGHT].im.limb[i] = VMBLEND(0x55, t1.im.limb[i], t2.im.limb[i]);
    }

    /* The two products have the same fourth coordinate w1*w2.
     * Apply the adapted column schedule with that contribution shared. */
    vfp2_t pp, pm, column, term, common;
    fp2_mul_8x1x1w(&pp, &Pp[THETA_PRODUCT_LEFT], &Pp[THETA_PRODUCT_RIGHT]);
    fp2_mul_8x1x1w(&pm, &Pm[THETA_PRODUCT_LEFT], &Pm[THETA_PRODUCT_RIGHT]);
    gluing_broadcast_product_coord_2x(&column, &pp, 0);
    fp2_mul_8x1x1w(&Up.c, &column, &N[0]);
    gluing_broadcast_product_coord_2x(&column, &pp, 1);
    fp2_mul_8x1x1w(&term, &column, &N[1]);
    mp2_add_8x1x1w(&Up.c, &Up.c, &term);
    gluing_broadcast_product_coord_2x(&column, &pp, 2);
    fp2_mul_8x1x1w(&term, &column, &N[2]);
    mp2_add_8x1x1w(&Up.c, &Up.c, &term);
    gluing_broadcast_product_coord_2x(&column, &pm, 0);
    fp2_mul_8x1x1w(&Um.c, &column, &N[0]);
    gluing_broadcast_product_coord_2x(&column, &pm, 1);
    fp2_mul_8x1x1w(&term, &column, &N[1]);
    mp2_add_8x1x1w(&Um.c, &Um.c, &term);
    gluing_broadcast_product_coord_2x(&column, &pm, 2);
    fp2_mul_8x1x1w(&term, &column, &N[2]);
    mp2_add_8x1x1w(&Um.c, &Um.c, &term);
    gluing_broadcast_product_coord_2x(&column, &pp, 3);
    fp2_mul_8x1x1w(&common, &column, &N[3]);
    mp2_add_8x1x1w(&Up.c, &Up.c, &common);
    mp2_add_8x1x1w(&Um.c, &Um.c, &common);
    gluing_vfp2_reduce_lt8p_to_lt4p(&Up.c);
    gluing_vfp2_reduce_lt8p_to_lt4p(&Um.c);
    fp2_mul_8x1x1w(&T.c, &Up.c, &Um.c);              // T = S(N*U)-S(N*V).

    *out=T;
}
