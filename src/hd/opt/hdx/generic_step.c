#include "hd_opt.h"
#include "fp431_vec_impl.h"

static void
theta_pair_hadamard_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
    vfp2_t pair, sum, diff, diff_aligned;
    const __m512i swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i diff_idx = VSET(7, 7, 5, 5, 3, 3, 1, 1);

    // Pair layer of H4 in each 4-lane point group:
    // lanes 7..0 = x0|y0|z0|t0|x1|y1|z1|t1 -> x+y|x-y|z+t|z-t per point.
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(swap, a->re.limb[i]);
        pair.im.limb[i] = VPERMV(swap, a->im.limb[i]);
    }
    fp2_add_8x1x1w_raw(&sum, a, &pair);        // sum = a + pair [4p], inputs [2p]
    fp2_sub_8x1x1w_add2p(&diff, a, &pair);     // diff = a - pair [4p], inputs [2p]
    for (int i = 0; i < FP52_LIMBS; i++) {
        diff_aligned.re.limb[i] = VPERMV(diff_idx, diff.re.limb[i]);
        diff_aligned.im.limb[i] = VPERMV(diff_idx, diff.im.limb[i]);
        r->re.limb[i] = VMBLEND(0x55, sum.re.limb[i], diff_aligned.re.limb[i]);
        r->im.limb[i] = VMBLEND(0x55, sum.im.limb[i], diff_aligned.im.limb[i]);
    }
}

static void
theta_pair_hadamard_strict_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
    theta_pair_hadamard_8x1x1w(r, a);
    fp8_cond_sub_2p(&r->re, &r->re);
    fp8_cond_sub_2p(&r->im, &r->im);
}

static void
theta_hadamard_vfp2_2x(vfp2_t *r, const vfp2_t *a)
{
    vfp2_t h, pair, sum, diff, diff_aligned;
    const __m512i cdab = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i diff_idx = VSET(7, 6, 7, 6, 3, 2, 3, 2);

    // Full H4x2 for two packed theta points; reduce each layer to [2p].
    theta_pair_hadamard_strict_8x1x1w(&h, a);
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(cdab, h.re.limb[i]);
        pair.im.limb[i] = VPERMV(cdab, h.im.limb[i]);
    }
    fp2_add_8x1x1w_raw(&sum, &h, &pair);       // sum = h + pair [4p], inputs [2p]
    fp8_cond_sub_2p(&sum.re, &sum.re);         // sum.re [2p]
    fp8_cond_sub_2p(&sum.im, &sum.im);         // sum.im [2p]
    fp2_sub_8x1x1w_add2p(&diff, &h, &pair);    // diff = h - pair [4p], inputs [2p]
    fp8_cond_sub_2p(&diff.re, &diff.re);       // diff.re [2p]
    fp8_cond_sub_2p(&diff.im, &diff.im);       // diff.im [2p]
    for (int i = 0; i < FP52_LIMBS; i++) {
        diff_aligned.re.limb[i] = VPERMV(diff_idx, diff.re.limb[i]);
        diff_aligned.im.limb[i] = VPERMV(diff_idx, diff.im.limb[i]);
        r->re.limb[i] = VMBLEND(0x33, sum.re.limb[i], diff_aligned.re.limb[i]);
        r->im.limb[i] = VMBLEND(0x33, sum.im.limb[i], diff_aligned.im.limb[i]);
    }
}

static void
theta_lazy_hadamard_vfp2_2x(vfp2_t *r, const vfp2_t *a)
{
    vfp2_t h, pair, sum, diff, diff_aligned;
    const __m512i cdab = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i diff_idx = VSET(7, 6, 7, 6, 3, 2, 3, 2);

    // Full H4x2 without final reduction; callers feed the [8p] lanes into REDC.
    theta_pair_hadamard_8x1x1w(&h, a);
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(cdab, h.re.limb[i]);
        pair.im.limb[i] = VPERMV(cdab, h.im.limb[i]);
    }
    fp2_add_8x1x1w_raw(&sum, &h, &pair);       // sum [8p], consumed by REDC
    fp2_sub_8x1x1w_add4p(&diff, &h, &pair);    // diff [8p], consumed by REDC
    for (int i = 0; i < FP52_LIMBS; i++) {
        diff_aligned.re.limb[i] = VPERMV(diff_idx, diff.re.limb[i]);
        diff_aligned.im.limb[i] = VPERMV(diff_idx, diff.im.limb[i]);
        r->re.limb[i] = VMBLEND(0x33, sum.re.limb[i], diff_aligned.re.limb[i]);
        r->im.limb[i] = VMBLEND(0x33, sum.im.limb[i], diff_aligned.im.limb[i]);
    }
}

static void
theta_hadamard_2x(theta_point_2x52_t *r, const theta_point_2x52_t *a)
{
    theta_hadamard_vfp2_2x(&r->c, &a->c);
}

static void
theta_lazy_hadamard_2x(theta_point_2x52_t *r, const theta_point_2x52_t *a)
{
    theta_lazy_hadamard_vfp2_2x(&r->c, &a->c);
}

static void
theta_hadamard_4x(vfp2_t r[HD_THETA_POINT_4X_WORDS],
                  const vfp2_t a[HD_THETA_POINT_4X_WORDS])
{
    vfp2_t xy, zt;

    theta_pair_hadamard_strict_8x1x1w(&xy, &a[HD_THETA_4X_XY]);
    theta_pair_hadamard_strict_8x1x1w(&zt, &a[HD_THETA_4X_ZT]);
    fp2_add_8x1x1w_raw(&r[HD_THETA_4X_XY], &xy, &zt);       // xy+zt [4p], inputs [2p]
    fp8_cond_sub_2p(&r[HD_THETA_4X_XY].re, &r[HD_THETA_4X_XY].re);
    fp8_cond_sub_2p(&r[HD_THETA_4X_XY].im, &r[HD_THETA_4X_XY].im);
    fp2_sub_8x1x1w_add2p(&r[HD_THETA_4X_ZT], &xy, &zt);     // xy-zt [4p], inputs [2p]
    fp8_cond_sub_2p(&r[HD_THETA_4X_ZT].re, &r[HD_THETA_4X_ZT].re);
    fp8_cond_sub_2p(&r[HD_THETA_4X_ZT].im, &r[HD_THETA_4X_ZT].im);
}

static void
theta_lazy_hadamard_4x(vfp2_t r[HD_THETA_POINT_4X_WORDS],
                       const vfp2_t a[HD_THETA_POINT_4X_WORDS])
{
    vfp2_t xy, zt;

    theta_pair_hadamard_8x1x1w(&xy, &a[HD_THETA_4X_XY]);
    theta_pair_hadamard_8x1x1w(&zt, &a[HD_THETA_4X_ZT]);
    fp2_add_8x1x1w_raw(&r[HD_THETA_4X_XY], &xy, &zt);       // [8p], consumed by REDC
    fp2_sub_8x1x1w_add4p(&r[HD_THETA_4X_ZT], &xy, &zt);     // [8p], consumed by REDC
}

static void
theta_hadamard_8x(vfp2_t r[HD_THETA_COORDS], const vfp2_t a[HD_THETA_COORDS])
{
    vfp2_t xy_sum, xy_diff, zt_sum, zt_diff;

    fp2_add_8x1x1w_raw(&xy_sum, &a[HD_THETA_COORD_X], &a[HD_THETA_COORD_Y]);       // x+y [4p]
    fp8_cond_sub_2p(&xy_sum.re, &xy_sum.re);
    fp8_cond_sub_2p(&xy_sum.im, &xy_sum.im);
    fp2_sub_8x1x1w_add2p(&xy_diff, &a[HD_THETA_COORD_X], &a[HD_THETA_COORD_Y]);    // x-y [4p]
    fp8_cond_sub_2p(&xy_diff.re, &xy_diff.re);
    fp8_cond_sub_2p(&xy_diff.im, &xy_diff.im);
    fp2_add_8x1x1w_raw(&zt_sum, &a[HD_THETA_COORD_Z], &a[HD_THETA_COORD_T]);       // z+t [4p]
    fp8_cond_sub_2p(&zt_sum.re, &zt_sum.re);
    fp8_cond_sub_2p(&zt_sum.im, &zt_sum.im);
    fp2_sub_8x1x1w_add2p(&zt_diff, &a[HD_THETA_COORD_Z], &a[HD_THETA_COORD_T]);    // z-t [4p]
    fp8_cond_sub_2p(&zt_diff.re, &zt_diff.re);
    fp8_cond_sub_2p(&zt_diff.im, &zt_diff.im);

    fp2_add_8x1x1w_raw(&r[HD_THETA_COORD_X], &xy_sum, &zt_sum);       // (x+y)+(z+t) [4p]
    fp8_cond_sub_2p(&r[HD_THETA_COORD_X].re, &r[HD_THETA_COORD_X].re);
    fp8_cond_sub_2p(&r[HD_THETA_COORD_X].im, &r[HD_THETA_COORD_X].im);
    fp2_add_8x1x1w_raw(&r[HD_THETA_COORD_Y], &xy_diff, &zt_diff);     // (x-y)+(z-t) [4p]
    fp8_cond_sub_2p(&r[HD_THETA_COORD_Y].re, &r[HD_THETA_COORD_Y].re);
    fp8_cond_sub_2p(&r[HD_THETA_COORD_Y].im, &r[HD_THETA_COORD_Y].im);
    fp2_sub_8x1x1w_add2p(&r[HD_THETA_COORD_Z], &xy_sum, &zt_sum);     // (x+y)-(z+t) [4p]
    fp8_cond_sub_2p(&r[HD_THETA_COORD_Z].re, &r[HD_THETA_COORD_Z].re);
    fp8_cond_sub_2p(&r[HD_THETA_COORD_Z].im, &r[HD_THETA_COORD_Z].im);
    fp2_sub_8x1x1w_add2p(&r[HD_THETA_COORD_T], &xy_diff, &zt_diff);   // (x-y)-(z-t) [4p]
    fp8_cond_sub_2p(&r[HD_THETA_COORD_T].re, &r[HD_THETA_COORD_T].re);
    fp8_cond_sub_2p(&r[HD_THETA_COORD_T].im, &r[HD_THETA_COORD_T].im);
}

static void
theta_lazy_hadamard_8x(vfp2_t r[HD_THETA_COORDS], const vfp2_t a[HD_THETA_COORDS])
{
    vfp2_t xy_sum, xy_diff, zt_sum, zt_diff;

    fp2_add_8x1x1w_raw(&xy_sum, &a[HD_THETA_COORD_X], &a[HD_THETA_COORD_Y]);
    fp2_sub_8x1x1w_add2p(&xy_diff, &a[HD_THETA_COORD_X], &a[HD_THETA_COORD_Y]);
    fp2_add_8x1x1w_raw(&zt_sum, &a[HD_THETA_COORD_Z], &a[HD_THETA_COORD_T]);
    fp2_sub_8x1x1w_add2p(&zt_diff, &a[HD_THETA_COORD_Z], &a[HD_THETA_COORD_T]);

    fp2_add_8x1x1w_raw(&r[HD_THETA_COORD_X], &xy_sum, &zt_sum);
    fp2_add_8x1x1w_raw(&r[HD_THETA_COORD_Y], &xy_diff, &zt_diff);
    fp2_sub_8x1x1w_add4p(&r[HD_THETA_COORD_Z], &xy_sum, &zt_sum);
    fp2_sub_8x1x1w_add4p(&r[HD_THETA_COORD_T], &xy_diff, &zt_diff);
}

static void
theta_lazy_hadamard_high_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
    vfp2_t h;

    theta_lazy_hadamard_vfp2_2x(&h, a);
    for (int i = 0; i < FP52_LIMBS; i++) {
        r->re.limb[i] = VMBLEND(0xf0, a->re.limb[i], h.re.limb[i]);
        r->im.limb[i] = VMBLEND(0xf0, a->im.limb[i], h.im.limb[i]);
    }
}

// INPUT  A   : channels 7..0 = a | b | c | d | scratch | scratch | scratch | scratch
// OUTPUT out : channels 7..0 = 4BCD | 4ACD | 4ABD | 4ABC | 4bcd | 4acd | 4abd | 4abc
void
theta_precomp_1x8x1x1w(vfp2_t *out, const theta_point_2x52_t *A)
{
    const vfp2_t *P = &A->c;
    vfp2_t pair, sum, diff;
    vfp2_t x0, y0, hbase, cross, u_sum, u_diff, U, x1, y1;
    vfp2_t seed, seed_null, seed_dual, third, third_null, third_dual;
    vfp2_t t1, t2;
    const __m512i ab_cd_pair = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i pair_seed = VSET(7, 7, 5, 5, 7, 7, 5, 5);
    const __m512i cd_ab_seed = VSET(5, 5, 7, 7, 1, 1, 3, 3);
    const __m512i cross_seed = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i u_seed = VSET(7, 6, 7, 6, 7, 6, 7, 6);
    const __m512i third_seed = VSET(6, 7, 4, 5, 6, 7, 4, 5);

    // X0 = a | b | c | d | a+b | a-b | c+d | c-d
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(ab_cd_pair, P->re.limb[i]);
        pair.im.limb[i] = VPERMV(ab_cd_pair, P->im.limb[i]);
    }
    fp2_add_8x1x1w_raw(&sum, P, &pair);       // sum/diff [4p], consumed by sqr
    fp2_sub_8x1x1w_add2p(&diff, P, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.re.limb[i] = VPERMV(pair_seed, sum.re.limb[i]);
        t1.im.limb[i] = VPERMV(pair_seed, sum.im.limb[i]);
        t2.re.limb[i] = VPERMV(pair_seed, diff.re.limb[i]);
        t2.im.limb[i] = VPERMV(pair_seed, diff.im.limb[i]);
        x0.re.limb[i] = VMBLEND(0x0f, P->re.limb[i], VMBLEND(0x05, t1.re.limb[i], t2.re.limb[i]));
        x0.im.limb[i] = VMBLEND(0x0f, P->im.limb[i], VMBLEND(0x05, t1.im.limb[i], t2.im.limb[i]));
    }

    fp2_sqr_8x1x1w(&y0, &x0);

    // U = H4(a^2, b^2, c^2, d^2) = A | B | C | D in channels 7..4.
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(ab_cd_pair, y0.re.limb[i]);
        pair.im.limb[i] = VPERMV(ab_cd_pair, y0.im.limb[i]);
    }
    fp2_add_8x1x1w_raw(&sum, &y0, &pair);       // pair layer [4p]
    fp2_sub_8x1x1w_add2p(&diff, &y0, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.re.limb[i] = VPERMV(pair_seed, sum.re.limb[i]);
        t1.im.limb[i] = VPERMV(pair_seed, sum.im.limb[i]);
        t2.re.limb[i] = VPERMV(pair_seed, diff.re.limb[i]);
        t2.im.limb[i] = VPERMV(pair_seed, diff.im.limb[i]);
        hbase.re.limb[i] = VMBLEND(0x50, t1.re.limb[i], t2.re.limb[i]);
        hbase.im.limb[i] = VMBLEND(0x50, t1.im.limb[i], t2.im.limb[i]);
        cross.re.limb[i] = VPERMV(cross_seed, hbase.re.limb[i]);
        cross.im.limb[i] = VPERMV(cross_seed, hbase.im.limb[i]);
    }
    fp2_add_8x1x1w_raw(&u_sum, &hbase, &cross); // U layer [8p] -> [4p]
    fp8_cond_sub_4p(&u_sum.re, &u_sum.re);
    fp8_cond_sub_4p(&u_sum.im, &u_sum.im);
    fp2_sub_8x1x1w_add4p(&u_diff, &hbase, &cross);
    fp8_cond_sub_4p(&u_diff.re, &u_diff.re);
    fp8_cond_sub_4p(&u_diff.im, &u_diff.im);
    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.re.limb[i] = VPERMV(u_seed, u_sum.re.limb[i]);
        t1.im.limb[i] = VPERMV(u_seed, u_sum.im.limb[i]);
        t2.re.limb[i] = VPERMV(u_seed, u_diff.re.limb[i]);
        t2.im.limb[i] = VPERMV(u_seed, u_diff.im.limb[i]);
        U.re.limb[i] = VMBLEND(0x30, t1.re.limb[i], t2.re.limb[i]);
        U.im.limb[i] = VMBLEND(0x30, t1.im.limb[i], t2.im.limb[i]);
    }

    // X1 = A+B | A-B | C+D | C-D | A+B | A-B | C+D | C-D
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(ab_cd_pair, U.re.limb[i]);
        pair.im.limb[i] = VPERMV(ab_cd_pair, U.im.limb[i]);
    }
    fp2_add_8x1x1w_raw(&sum, &U, &pair);      // sum/diff [8p], consumed by sqr
    fp2_sub_8x1x1w_add4p(&diff, &U, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.re.limb[i] = VPERMV(pair_seed, sum.re.limb[i]);
        t1.im.limb[i] = VPERMV(pair_seed, sum.im.limb[i]);
        t2.re.limb[i] = VPERMV(pair_seed, diff.re.limb[i]);
        t2.im.limb[i] = VPERMV(pair_seed, diff.im.limb[i]);
        x1.re.limb[i] = VMBLEND(0x55, t1.re.limb[i], t2.re.limb[i]);
        x1.im.limb[i] = VMBLEND(0x55, t1.im.limb[i], t2.im.limb[i]);
    }

    fp2_sqr_8x1x1w(&y1, &x1);

    // Seed = CD4 | CD4 | AB4 | AB4 | cd4 | cd4 | ab4 | ab4.
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(ab_cd_pair, y0.re.limb[i]);
        pair.im.limb[i] = VPERMV(ab_cd_pair, y0.im.limb[i]);
    }
    fp2_sub_8x1x1w(&diff, &y0, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        seed_null.re.limb[i] = VPERMV(cd_ab_seed, diff.re.limb[i]);
        seed_null.im.limb[i] = VPERMV(cd_ab_seed, diff.im.limb[i]);
        pair.re.limb[i] = VPERMV(ab_cd_pair, y1.re.limb[i]);
        pair.im.limb[i] = VPERMV(ab_cd_pair, y1.im.limb[i]);
    }
    fp2_sub_8x1x1w(&diff, &y1, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        seed_dual.re.limb[i] = VPERMV(cd_ab_seed, diff.re.limb[i]);
        seed_dual.im.limb[i] = VPERMV(cd_ab_seed, diff.im.limb[i]);
        seed.re.limb[i] = VMBLEND(0x0f, seed_dual.re.limb[i], seed_null.re.limb[i]);
        seed.im.limb[i] = VMBLEND(0x0f, seed_dual.im.limb[i], seed_null.im.limb[i]);
    }

    // Third = B | A | D | C | b | a | d | c.
    for (int i = 0; i < FP52_LIMBS; i++) {
        third_null.re.limb[i] = VPERMV(third_seed, P->re.limb[i]);
        third_null.im.limb[i] = VPERMV(third_seed, P->im.limb[i]);
        third_dual.re.limb[i] = VPERMV(third_seed, U.re.limb[i]);
        third_dual.im.limb[i] = VPERMV(third_seed, U.im.limb[i]);
        third.re.limb[i] = VMBLEND(0x0f, third_dual.re.limb[i], third_null.re.limb[i]);
        third.im.limb[i] = VMBLEND(0x0f, third_dual.im.limb[i], third_null.im.limb[i]);
    }

    fp2_mul_8x1x1w(out, &seed, &third);
}

// INPUT  A             : V(a, b, c, d)
// OUTPUT null_products : V(4bcd, 4acd, 4abd, 4abc)
// OUTPUT dual_products : V(4BCD, 4ACD, 4ABD, 4ABC)
void
theta_precomp_1x4x2x1w(fp8_52 *null_products, fp8_52 *dual_products, const fp8_52 *A)
{
    fp8_52 Q, U, Ppm, Ls, Upm, Hs;
    fp8_52 pair, sum, diff, t1, t2, hbase, cross, seed, third;
    const __m512i ab_cd_pair = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i pair_seed = VSET(7, 6, 7, 6, 3, 2, 3, 2);
    const __m512i cross_seed = VSET(3, 2, 1, 0, 7, 6, 5, 4);
    const __m512i cd_ab_seed = VSET(3, 2, 3, 2, 7, 6, 7, 6);
    const __m512i u_seed = VSET(7, 6, 5, 4, 7, 6, 5, 4);

    fp2_sqr_4x2x1w(&Q, A);                         // Q = V(a^2, b^2, c^2, d^2) [2p]

    // U = hadamard4(Q), inlined as pair_pm4 followed by the cross-pair layer.
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, Q.limb[i]);
    }
    fp2_add_4x2x1w_raw(&sum, &Q, &pair);       // pair layer [4p]
    fp2_sub_4x2x1w_add2p(&diff, &Q, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.limb[i] = VPERMV(pair_seed, sum.limb[i]);
        t2.limb[i] = VPERMV(pair_seed, diff.limb[i]);
        hbase.limb[i] = VMBLEND(0x33, t1.limb[i], t2.limb[i]);
        cross.limb[i] = VPERMV(cross_seed, hbase.limb[i]);
    }
    fp2_add_4x2x1w_raw(&sum, &hbase, &cross);  // U layer [8p] -> [4p]
    fp8_cond_sub_4p(&sum, &sum);
    fp2_sub_4x2x1w_add4p(&diff, &hbase, &cross);
    fp8_cond_sub_4p(&diff, &diff);
    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.limb[i] = VPERMV(u_seed, sum.limb[i]);
        t2.limb[i] = VPERMV(u_seed, diff.limb[i]);
        U.limb[i] = VMBLEND(0x0f, t1.limb[i], t2.limb[i]);
    }

    // Ppm = V(a+b, a-b, c+d, c-d)
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, A->limb[i]);
    }
    fp2_add_4x2x1w_raw(&sum, A, &pair);       // sum/diff [4p], consumed by sqr
    fp2_sub_4x2x1w_add2p(&diff, A, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.limb[i] = VPERMV(pair_seed, sum.limb[i]);
        t2.limb[i] = VPERMV(pair_seed, diff.limb[i]);
        Ppm.limb[i] = VMBLEND(0x33, t1.limb[i], t2.limb[i]);
    }
    fp2_sqr_4x2x1w(&Ls, &Ppm);                      // Ls = V((a+b)^2, (a-b)^2, ...) [2p]

    // Upm = V(A+B, A-B, C+D, C-D)
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, U.limb[i]);
    }
    fp2_add_4x2x1w_raw(&sum, &U, &pair);      // sum/diff [8p], consumed by sqr
    fp2_sub_4x2x1w_add4p(&diff, &U, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.limb[i] = VPERMV(pair_seed, sum.limb[i]);
        t2.limb[i] = VPERMV(pair_seed, diff.limb[i]);
        Upm.limb[i] = VMBLEND(0x33, t1.limb[i], t2.limb[i]);
    }
    fp2_sqr_4x2x1w(&Hs, &Upm);                      // Hs = V((A+B)^2, (A-B)^2, ...) [2p]

    // null_products = V(cd4, cd4, ab4, ab4) * V(b, a, d, c)
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, Ls.limb[i]);
    }
    fp2_sub_4x2x1w(&diff, &Ls, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        seed.limb[i] = VPERMV(cd_ab_seed, diff.limb[i]);
        third.limb[i] = VPERMV(ab_cd_pair, A->limb[i]);
    }
    fp2_mul_4x2x1w(null_products, &seed, &third);   // null_products [2p]

    // dual_products = V(CD4, CD4, AB4, AB4) * V(B, A, D, C)
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, Hs.limb[i]);
    }
    fp2_sub_4x2x1w(&diff, &Hs, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        seed.limb[i] = VPERMV(cd_ab_seed, diff.limb[i]);
        third.limb[i] = VPERMV(ab_cd_pair, U.limb[i]);
    }
    fp2_mul_4x2x1w(dual_products, &seed, &third);   // dual_products [2p]
}

// INPUT  A             : V(a, b, c, d)
// OUTPUT null_products : V(bcd, acd, abd, abc)
// OUTPUT dual_products : V(BCD, ACD, ABD, ABC)
void
theta_precomp_1x4x2x1w_3m1s(fp8_52 *null_products, fp8_52 *dual_products, const fp8_52 *A)
{
    fp8_52 Q, U, pair, sum, diff, t1, t2, hbase, cross;
    fp8_52 seed_l, seed_r, seed, third;
    const __m512i ab_cd_pair = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i pair_seed = VSET(7, 6, 7, 6, 3, 2, 3, 2);
    const __m512i cross_seed = VSET(3, 2, 1, 0, 7, 6, 5, 4);
    const __m512i u_seed = VSET(7, 6, 5, 4, 7, 6, 5, 4);
    const __m512i ca_CA = VSET(3, 2, 7, 6, 3, 2, 7, 6);
    const __m512i db_DB = VSET(1, 0, 5, 4, 1, 0, 5, 4);
    const __m512i cd_ab = VSET(7, 6, 7, 6, 5, 4, 5, 4);
    const __m512i CD_AB = VSET(3, 2, 3, 2, 1, 0, 1, 0);

    fp2_sqr_4x2x1w(&Q, A);                         // Q = V(a^2, b^2, c^2, d^2) [2p]

    // U = H4(Q), inlined as pair_pm4 followed by the cross-pair layer.
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, Q.limb[i]);
    }
    fp2_add_4x2x1w_raw(&sum, &Q, &pair);       // pair layer [4p]
    fp2_sub_4x2x1w_add2p(&diff, &Q, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.limb[i] = VPERMV(pair_seed, sum.limb[i]);
        t2.limb[i] = VPERMV(pair_seed, diff.limb[i]);
        hbase.limb[i] = VMBLEND(0x33, t1.limb[i], t2.limb[i]);
        cross.limb[i] = VPERMV(cross_seed, hbase.limb[i]);
    }
    fp2_add_4x2x1w_raw(&sum, &hbase, &cross);  // U layer [8p] -> [4p]
    fp8_cond_sub_4p(&sum, &sum);
    fp2_sub_4x2x1w_add4p(&diff, &hbase, &cross);
    fp8_cond_sub_4p(&diff, &diff);
    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.limb[i] = VPERMV(u_seed, sum.limb[i]);
        t2.limb[i] = VPERMV(u_seed, diff.limb[i]);
        U.limb[i] = VMBLEND(0x0f, t1.limb[i], t2.limb[i]);
    }

    // seed = M4(V(c, a, C, A), V(d, b, D, B)) = V(cd, ab, CD, AB).
    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.limb[i] = VPERMV(ca_CA, A->limb[i]);
        t2.limb[i] = VPERMV(ca_CA, U.limb[i]);
        seed_l.limb[i] = VMBLEND(0x0f, t1.limb[i], t2.limb[i]);
        t1.limb[i] = VPERMV(db_DB, A->limb[i]);
        t2.limb[i] = VPERMV(db_DB, U.limb[i]);
        seed_r.limb[i] = VMBLEND(0x0f, t1.limb[i], t2.limb[i]);
    }
    fp2_mul_4x2x1w(&seed, &seed_l, &seed_r);        // seed [2p]

    // null_products = M4(V(cd, cd, ab, ab), V(b, a, d, c)).
    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.limb[i] = VPERMV(cd_ab, seed.limb[i]);
        third.limb[i] = VPERMV(ab_cd_pair, A->limb[i]);
    }
    fp2_mul_4x2x1w(null_products, &t1, &third);     // null_products [2p]

    // dual_products = M4(V(CD, CD, AB, AB), V(B, A, D, C)).
    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.limb[i] = VPERMV(CD_AB, seed.limb[i]);
        third.limb[i] = VPERMV(ab_cd_pair, U.limb[i]);
    }
    fp2_mul_4x2x1w(dual_products, &t1, &third);     // dual_products [2p]
}

// INPUT  T : channels 7..0 = T1.x | T1.y | T1.z | T1.t | T2.x | T2.y | T2.z | T2.t
// INPUT  domain_dual_products, when non-null and bool1 == 0:
//   channels 7..4 = domain.YZT0 | domain.XZT0 | domain.XYT0 | domain.XYZ0
// OUTPUT out : channels 7..0 = B.x | B.y | B.z | B.t | I.x | I.y | I.z | I.t
void
theta_codomain_8torsion_1x8x1x1w(theta_point_2x52_t *out,
                                 const theta_point_2x52_t *T,
                                 const vfp2_t *domain_dual_products,
                                 int bool1,
                                 int bool2)
{
    theta_point_2x52_t Twork_storage, U, V;
    const theta_point_2x52_t *Twork = T;
    vfp2_t A, B, K, L, M;
    const __m512i idxA = VSET(7, 6, 7, 6, 1, 0, 6, 7);
    const __m512i idxB = VSET(2, 3, 2, 3, 0, 1, 3, 2);
    const __m512i idxK = VSET(3, 2, 1, 0, 6, 7, 0, 1);

    if (bool1) {
        theta_lazy_hadamard_2x(&Twork_storage, T);    // Twork = H(T1) | H(T2), then sqr
        Twork = &Twork_storage;
    }

    fp2_sqr_8x1x1w(&U.c, &Twork->c);                  // U = S(Twork)
    theta_lazy_hadamard_2x(&V, &U);                   // V = H(S(T1)) | H(S(T2)), then mul

    for (int i = 0; i < FP52_LIMBS; i++) {
        // A = r1 | r2 | r1 | r2 | s3 | s4 | r2 | r1
        A.re.limb[i] = VPERMV(idxA, V.c.re.limb[i]);
        A.im.limb[i] = VPERMV(idxA, V.c.im.limb[i]);
        // B = s2 | s1 | s2 | s1 | s4 | s3 | s1 | s2
        B.re.limb[i] = VPERMV(idxB, V.c.re.limb[i]);
        B.im.limb[i] = VPERMV(idxB, V.c.im.limb[i]);
        // K = s1 | s2 | s3 | s4 | r2 | r1 | s4 | s3
        K.re.limb[i] = VPERMV(idxK, V.c.re.limb[i]);
        K.im.limb[i] = VPERMV(idxK, V.c.im.limb[i]);
    }
    fp2_mul_8x1x1w(&L, &A, &B);                       // L = r1s2 | r2s1 | r1s2 | r2s1 | s3s4 | s3s4 | r2s1 | r1s2
    fp2_mul_8x1x1w(&M, &L, &K);                       // M = B.x | B.y | B.z | B.t | I.x | I.y | I.z | I.t

    if (!bool1 && domain_dual_products != 0) {
        vfp2_t B0, D, cached;
        const __m512i high_to_low = VSET(7, 6, 5, 4, 7, 6, 5, 4);

        for (int i = 0; i < FP52_LIMBS; i++) {
            // B0 = B.x | B.y | B.z | B.t | B.x | B.y | B.z | B.t
            B0.re.limb[i] = VPERMV(high_to_low, M.re.limb[i]);
            B0.im.limb[i] = VPERMV(high_to_low, M.im.limb[i]);
            // D = YZT0 | XZT0 | XYT0 | XYZ0 | YZT0 | XZT0 | XYT0 | XYZ0
            D.re.limb[i] = VPERMV(high_to_low, domain_dual_products->re.limb[i]);
            D.im.limb[i] = VPERMV(high_to_low, domain_dual_products->im.limb[i]);
        }
        fp2_mul_8x1x1w(&cached, &B0, &D);             // cached = B * domain dual products
        for (int i = 0; i < FP52_LIMBS; i++) {
            // Keep the codomain in lanes 7..4 and replace only I in lanes 3..0.
            M.re.limb[i] = VMBLEND(0x0f, M.re.limb[i], cached.re.limb[i]);
            M.im.limb[i] = VMBLEND(0x0f, M.im.limb[i], cached.im.limb[i]);
        }
    }

    if (bool2) {
        theta_lazy_hadamard_high_8x1x1w(&out->c, &M); // out = H(B) [4p] | I
    } else {
        out->c = M;                                   // out = B | I
    }
}

// INPUT  T : channels 7..0 = T1.x | T1.y | T1.z | T1.t | T2.x | T2.y | T2.z | T2.t
// OUTPUT out : channels 7..0 = B.x | B.y | B.z | B.t | I.x | I.y | I.z | I.t
void
theta_codomain_8torsion_1x4x2x1w_3m4(theta_point_2x52_t *out,
                                     const theta_point_2x52_t *T,
                                     const vfp2_t *domain_dual_products,
                                     int bool1,
                                     int bool2)
{
    theta_point_2x52_t Twork_storage, U, V;
    const theta_point_2x52_t *Twork = T;
    fp8_52 t1, t2, t3, t4, t5, t6;
    vfp2_t M;
    const __m512i seed_l_re = VSET(7, 7, 6, 6, 1, 1, 0, 0);
    const __m512i seed_r_re = VSET(2, 2, 3, 3, 0, 0, 0, 0);
    const __m512i seed_b_l = VSET(7, 6, 5, 4, 7, 6, 5, 4);
    const __m512i seed_i_l = VSET(3, 2, 3, 2, 5, 4, 7, 6);
    const __m512i b_r_re = VSET(3, 3, 2, 2, 1, 1, 0, 0);
    const __m512i i_r_re = VSET(6, 6, 7, 7, 0, 0, 1, 1);
    const __m512i c_re = VSET(6, 4, 2, 0, 6, 4, 2, 0);
    const __m512i c_im = VSET(7, 5, 3, 1, 7, 5, 3, 1);
    const __m512i d_idx = VSET(7, 7, 6, 6, 5, 5, 4, 4);

    if (bool1) {
        theta_lazy_hadamard_2x(&Twork_storage, T);    // Twork = H(T1) | H(T2), then sqr
        Twork = &Twork_storage;
    }

    fp2_sqr_8x1x1w(&U.c, &Twork->c);                  // U = S(Twork)
    theta_lazy_hadamard_2x(&V, &U);                   // V = H(S(T1)) | H(S(T2)), then mul

    for (int i = 0; i < FP52_LIMBS; i++) {
        // t1 = V(r1, r2, s3, s4) in 4x2x1w layout.
        t3.limb[i] = VPERMV(seed_l_re, V.c.re.limb[i]);
        t4.limb[i] = VPERMV(seed_l_re, V.c.im.limb[i]);
        t1.limb[i] = VMBLEND(0xaa, t3.limb[i], t4.limb[i]);
        // t2 = V(s2, s1, s4, s4) in 4x2x1w layout.
        t3.limb[i] = VPERMV(seed_r_re, V.c.re.limb[i]);
        t4.limb[i] = VPERMV(seed_r_re, V.c.im.limb[i]);
        t2.limb[i] = VMBLEND(0xaa, t3.limb[i], t4.limb[i]);
    }
    fp2_mul_4x2x1w(&t3, &t1, &t2);                    // t3 = V(r1*s2, r2*s1, s3*s4, _)

    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.limb[i] = VPERMV(seed_b_l, t3.limb[i]);    // t1 = V(r1s2, r2s1, r1s2, r2s1)
        // t2 = V(s1, s2, s3, s4) in 4x2x1w layout.
        t4.limb[i] = VPERMV(b_r_re, V.c.re.limb[i]);
        t5.limb[i] = VPERMV(b_r_re, V.c.im.limb[i]);
        t2.limb[i] = VMBLEND(0xaa, t4.limb[i], t5.limb[i]);
    }
    fp2_mul_4x2x1w(&t4, &t1, &t2);                    // t4 = V(B.x, B.y, B.z, B.t)

    if (!bool1 && domain_dual_products != 0) {
        for (int i = 0; i < FP52_LIMBS; i++) {
            t1.limb[i] = t4.limb[i];                  // t1 = V(B.x, B.y, B.z, B.t)
            // t2 = V(A->YZT0, A->XZT0, A->XYT0, A->XYZ0) in 4x2x1w layout.
            t5.limb[i] = VPERMV(d_idx, domain_dual_products->re.limb[i]);
            t6.limb[i] = VPERMV(d_idx, domain_dual_products->im.limb[i]);
            t2.limb[i] = VMBLEND(0xaa, t5.limb[i], t6.limb[i]);
        }
    } else {
        for (int i = 0; i < FP52_LIMBS; i++) {
            t1.limb[i] = VPERMV(seed_i_l, t3.limb[i]); // t1 = V(s3s4, s3s4, r2s1, r1s2)
            // t2 = V(r2, r1, s4, s3) in 4x2x1w layout.
            t5.limb[i] = VPERMV(i_r_re, V.c.re.limb[i]);
            t6.limb[i] = VPERMV(i_r_re, V.c.im.limb[i]);
            t2.limb[i] = VMBLEND(0xaa, t5.limb[i], t6.limb[i]);
        }
    }
    fp2_mul_4x2x1w(&t5, &t1, &t2);                    // t5 = V(I.x, I.y, I.z, I.t), direct or cached

    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.limb[i] = VPERMV(c_re, t4.limb[i]);
        t2.limb[i] = VPERMV(c_re, t5.limb[i]);
        M.re.limb[i] = VMBLEND(0x0f, t1.limb[i], t2.limb[i]);
        t1.limb[i] = VPERMV(c_im, t4.limb[i]);
        t2.limb[i] = VPERMV(c_im, t5.limb[i]);
        M.im.limb[i] = VMBLEND(0x0f, t1.limb[i], t2.limb[i]);
    }

    if (bool2) {
        theta_lazy_hadamard_high_8x1x1w(&out->c, &M); // out = H(B) [4p] | I
    } else {
        out->c = M;                                   // out = B | I
    }
}

// INPUT  P : < x0 | y0 | z0 | t0 | x1 | y1 | z1 | t1 >
// INPUT  A.dual_products :
//   < YZT0_0 | XZT0_0 | XYT0_0 | XYZ0_0 | YZT0_1 | XZT0_1 | XYT0_1 | XYZ0_1 >
// INPUT  A.null_products :
//   < yzt0_0 | xzt0_0 | xyt0_0 | xyz0_0 | yzt0_1 | xzt0_1 | xyt0_1 | xyz0_1 >
// OUTPUT out : < [2]x0 | [2]y0 | [2]z0 | [2]t0 | [2]x1 | [2]y1 | [2]z1 | [2]t1 >
void
theta_dbl_2x(theta_point_2x52_t *out,
             const theta_point_2x52_t *P,
             const vfp2_t *dual_products,
             const vfp2_t *null_products)
{
    theta_point_2x52_t t1, t2;

    fp2_sqr_8x1x1w(&t1.c, &P->c);                         // t1 = S(P)
    theta_lazy_hadamard_2x(&t1, &t1);                      // t1 = H(S(P)), then sqr
    fp2_sqr_8x1x1w(&t1.c, &t1.c);                          // t1 = S(H(S(P)))
    fp2_mul_8x1x1w(&t1.c, &t1.c, dual_products);           // t1 *= YZT0|XZT0|XYT0|XYZ0
    theta_lazy_hadamard_2x(&t2, &t1);                      // t2 = H(t1), then mul
    fp2_mul_8x1x1w(&out->c, &t2.c, null_products);         // out *= yzt0|xzt0|xyt0|xyz0
}

void
theta_generic_eval_2x(theta_point_2x52_t *out,
                      const theta_point_2x52_t *P,
                      const theta_point_2x52_t *I)
{
    theta_point_2x52_t t;

    fp2_sqr_8x1x1w(&t.c, &P->c);        // S(P)
    theta_lazy_hadamard_2x(&t, &t);      // H(S(P))
    fp2_mul_8x1x1w(&t.c, &t.c, &I->c);  // H(S(P)) * I
    theta_lazy_hadamard_2x(out, &t);     // H(H(S(P))*I)
}

void
theta_generic_eval_2x_no_h(theta_point_2x52_t *out,
                           const theta_point_2x52_t *P,
                           const theta_point_2x52_t *I)
{
    theta_point_2x52_t t;

    fp2_sqr_8x1x1w(&t.c, &P->c);        // S(P)
    theta_lazy_hadamard_2x(&t, &t);      // H(S(P))
    fp2_mul_8x1x1w(&t.c, &t.c, &I->c);  // H(S(P)) * I
    *out = t;
}

void
theta_generic_eval_4x(vfp2_t out[HD_THETA_POINT_4X_WORDS],
                      const vfp2_t P[HD_THETA_POINT_4X_WORDS],
                      const vfp2_t I[HD_THETA_POINT_4X_WORDS])
{
    vfp2_t t[HD_THETA_POINT_4X_WORDS];

    fp2_sqr_8x1x1w(&t[HD_THETA_4X_XY], &P[HD_THETA_4X_XY]); // S(P.xy)
    fp2_sqr_8x1x1w(&t[HD_THETA_4X_ZT], &P[HD_THETA_4X_ZT]); // S(P.zt)
    theta_lazy_hadamard_4x(t, t);                           // H(S(P))
    fp2_mul_8x1x1w(&t[HD_THETA_4X_XY], &t[HD_THETA_4X_XY], &I[HD_THETA_4X_XY]);
    fp2_mul_8x1x1w(&t[HD_THETA_4X_ZT], &t[HD_THETA_4X_ZT], &I[HD_THETA_4X_ZT]);
    theta_lazy_hadamard_4x(out, t);                          // H(H(S(P))*I)
}

void
theta_generic_eval_4x_no_h(vfp2_t out[HD_THETA_POINT_4X_WORDS],
                           const vfp2_t P[HD_THETA_POINT_4X_WORDS],
                           const vfp2_t I[HD_THETA_POINT_4X_WORDS])
{
    fp2_sqr_8x1x1w(&out[HD_THETA_4X_XY], &P[HD_THETA_4X_XY]); // S(P.xy)
    fp2_sqr_8x1x1w(&out[HD_THETA_4X_ZT], &P[HD_THETA_4X_ZT]); // S(P.zt)
    theta_lazy_hadamard_4x(out, out);                         // H(S(P))
    fp2_mul_8x1x1w(&out[HD_THETA_4X_XY], &out[HD_THETA_4X_XY], &I[HD_THETA_4X_XY]);
    fp2_mul_8x1x1w(&out[HD_THETA_4X_ZT], &out[HD_THETA_4X_ZT], &I[HD_THETA_4X_ZT]);
}

void
theta_generic_eval_8x(vfp2_t out[HD_THETA_COORDS],
                      const vfp2_t P[HD_THETA_COORDS],
                      const vfp2_t I[HD_THETA_COORDS])
{
    vfp2_t t[HD_THETA_COORDS];

    fp2_sqr_8x1x1w(&t[HD_THETA_COORD_X], &P[HD_THETA_COORD_X]); // S(P.x)
    fp2_sqr_8x1x1w(&t[HD_THETA_COORD_Y], &P[HD_THETA_COORD_Y]); // S(P.y)
    fp2_sqr_8x1x1w(&t[HD_THETA_COORD_Z], &P[HD_THETA_COORD_Z]); // S(P.z)
    fp2_sqr_8x1x1w(&t[HD_THETA_COORD_T], &P[HD_THETA_COORD_T]); // S(P.t)
    theta_lazy_hadamard_8x(t, t);                               // H(S(P))
    fp2_mul_8x1x1w(&t[HD_THETA_COORD_X], &t[HD_THETA_COORD_X], &I[HD_THETA_COORD_X]);
    fp2_mul_8x1x1w(&t[HD_THETA_COORD_Y], &t[HD_THETA_COORD_Y], &I[HD_THETA_COORD_Y]);
    fp2_mul_8x1x1w(&t[HD_THETA_COORD_Z], &t[HD_THETA_COORD_Z], &I[HD_THETA_COORD_Z]);
    fp2_mul_8x1x1w(&t[HD_THETA_COORD_T], &t[HD_THETA_COORD_T], &I[HD_THETA_COORD_T]);
    theta_lazy_hadamard_8x(out, t);                              // H(H(S(P))*I)
}

void
generic_eval_hp(theta_point_2x52_t slots[],
                size_t point_count,
                const theta_point_2x52_t *I)
{
    const __m512i xy_lo_idx = VSET(7, 6, 3, 2, 0, 0, 0, 0);
    const __m512i xy_hi_idx = VSET(0, 0, 0, 0, 7, 6, 3, 2);
    const __m512i zt_lo_idx = VSET(5, 4, 1, 0, 0, 0, 0, 0);
    const __m512i zt_hi_idx = VSET(0, 0, 0, 0, 5, 4, 1, 0);
    const __m512i xy_scatter_lo_idx = VSET(7, 6, 0, 0, 5, 4, 0, 0);
    const __m512i zt_scatter_lo_idx = VSET(0, 0, 7, 6, 0, 0, 5, 4);
    const __m512i xy_scatter_hi_idx = VSET(3, 2, 0, 0, 1, 0, 0, 0);
    const __m512i zt_scatter_hi_idx = VSET(0, 0, 3, 2, 0, 0, 1, 0);
    const __m512i high_to_both = VSET(7, 6, 5, 4, 7, 6, 5, 4);
    const __m512i x0_idx = VSET(7, 3, 0, 0, 0, 0, 0, 0);
    const __m512i x1_idx = VSET(0, 0, 7, 3, 0, 0, 0, 0);
    const __m512i x2_idx = VSET(0, 0, 0, 0, 7, 3, 0, 0);
    const __m512i x3_idx = VSET(0, 0, 0, 0, 0, 0, 7, 3);
    const __m512i y0_idx = VSET(6, 2, 0, 0, 0, 0, 0, 0);
    const __m512i y1_idx = VSET(0, 0, 6, 2, 0, 0, 0, 0);
    const __m512i y2_idx = VSET(0, 0, 0, 0, 6, 2, 0, 0);
    const __m512i y3_idx = VSET(0, 0, 0, 0, 0, 0, 6, 2);
    const __m512i z0_idx = VSET(5, 1, 0, 0, 0, 0, 0, 0);
    const __m512i z1_idx = VSET(0, 0, 5, 1, 0, 0, 0, 0);
    const __m512i z2_idx = VSET(0, 0, 0, 0, 5, 1, 0, 0);
    const __m512i z3_idx = VSET(0, 0, 0, 0, 0, 0, 5, 1);
    const __m512i t0_idx = VSET(4, 0, 0, 0, 0, 0, 0, 0);
    const __m512i t1_idx = VSET(0, 0, 4, 0, 0, 0, 0, 0);
    const __m512i t2_idx = VSET(0, 0, 0, 0, 4, 0, 0, 0);
    const __m512i t3_idx = VSET(0, 0, 0, 0, 0, 0, 4, 0);
    size_t slot = 0;
    const size_t rem = point_count & 7;
    const size_t eight_batches = (point_count / 8) + (rem == 7);
    const size_t tail = (rem == 7) ? 0 : rem;

    if (slots == 0 || I == 0 || point_count == 0) {
        return;
    }

    if ((point_count & 1) != 0) {
        const size_t pad_slot = point_count / 2;

        // Odd tail: duplicate the high point of the last 2x slot into both halves
        // so subsequent 2x/4x/8x kernels can run without scalar special cases.
        for (int i = 0; i < FP52_LIMBS; i++) {
            slots[pad_slot].c.re.limb[i] = VPERMV(high_to_both, slots[pad_slot].c.re.limb[i]);
            slots[pad_slot].c.im.limb[i] = VPERMV(high_to_both, slots[pad_slot].c.im.limb[i]);
        }
    }

    for (size_t batch = 0; batch < eight_batches; batch++) {
        vfp2_t P8[HD_THETA_COORDS], I8[HD_THETA_COORDS], O8[HD_THETA_COORDS];
        const theta_point_2x52_t *P0 = &slots[slot + 0];
        const theta_point_2x52_t *P1 = &slots[slot + 1];
        const theta_point_2x52_t *P2 = &slots[slot + 2];
        const theta_point_2x52_t *P3 = &slots[slot + 3];
        const theta_point_2x52_t *I0 = I;
        const theta_point_2x52_t *I1 = I;
        const theta_point_2x52_t *I2 = I;
        const theta_point_2x52_t *I3 = I;

        // Gather four theta_point_2x52_t slots into an 8x coordinate view:
        // P8[X/Y/Z/T] lanes 7..0 = point0..point7 for that coordinate.
        // I is broadcast through the same layout.
        for (int i = 0; i < FP52_LIMBS; i++) {
            __m512i hi0, hi1, lo0, lo1, hi, lo;

            hi0 = VPERMV(x0_idx, P0->c.re.limb[i]);
            hi1 = VPERMV(x1_idx, P1->c.re.limb[i]);
            lo0 = VPERMV(x2_idx, P2->c.re.limb[i]);
            lo1 = VPERMV(x3_idx, P3->c.re.limb[i]);
            hi = VMBLEND(0x30, hi0, hi1);
            lo = VMBLEND(0x03, lo0, lo1);
            P8[HD_THETA_COORD_X].re.limb[i] = VMBLEND(0x0f, hi, lo);
            hi0 = VPERMV(x0_idx, I0->c.re.limb[i]);
            hi1 = VPERMV(x1_idx, I1->c.re.limb[i]);
            lo0 = VPERMV(x2_idx, I2->c.re.limb[i]);
            lo1 = VPERMV(x3_idx, I3->c.re.limb[i]);
            hi = VMBLEND(0x30, hi0, hi1);
            lo = VMBLEND(0x03, lo0, lo1);
            I8[HD_THETA_COORD_X].re.limb[i] = VMBLEND(0x0f, hi, lo);

            hi0 = VPERMV(x0_idx, P0->c.im.limb[i]);
            hi1 = VPERMV(x1_idx, P1->c.im.limb[i]);
            lo0 = VPERMV(x2_idx, P2->c.im.limb[i]);
            lo1 = VPERMV(x3_idx, P3->c.im.limb[i]);
            hi = VMBLEND(0x30, hi0, hi1);
            lo = VMBLEND(0x03, lo0, lo1);
            P8[HD_THETA_COORD_X].im.limb[i] = VMBLEND(0x0f, hi, lo);
            hi0 = VPERMV(x0_idx, I0->c.im.limb[i]);
            hi1 = VPERMV(x1_idx, I1->c.im.limb[i]);
            lo0 = VPERMV(x2_idx, I2->c.im.limb[i]);
            lo1 = VPERMV(x3_idx, I3->c.im.limb[i]);
            hi = VMBLEND(0x30, hi0, hi1);
            lo = VMBLEND(0x03, lo0, lo1);
            I8[HD_THETA_COORD_X].im.limb[i] = VMBLEND(0x0f, hi, lo);

            hi0 = VPERMV(y0_idx, P0->c.re.limb[i]);
            hi1 = VPERMV(y1_idx, P1->c.re.limb[i]);
            lo0 = VPERMV(y2_idx, P2->c.re.limb[i]);
            lo1 = VPERMV(y3_idx, P3->c.re.limb[i]);
            hi = VMBLEND(0x30, hi0, hi1);
            lo = VMBLEND(0x03, lo0, lo1);
            P8[HD_THETA_COORD_Y].re.limb[i] = VMBLEND(0x0f, hi, lo);
            hi0 = VPERMV(y0_idx, I0->c.re.limb[i]);
            hi1 = VPERMV(y1_idx, I1->c.re.limb[i]);
            lo0 = VPERMV(y2_idx, I2->c.re.limb[i]);
            lo1 = VPERMV(y3_idx, I3->c.re.limb[i]);
            hi = VMBLEND(0x30, hi0, hi1);
            lo = VMBLEND(0x03, lo0, lo1);
            I8[HD_THETA_COORD_Y].re.limb[i] = VMBLEND(0x0f, hi, lo);

            hi0 = VPERMV(y0_idx, P0->c.im.limb[i]);
            hi1 = VPERMV(y1_idx, P1->c.im.limb[i]);
            lo0 = VPERMV(y2_idx, P2->c.im.limb[i]);
            lo1 = VPERMV(y3_idx, P3->c.im.limb[i]);
            hi = VMBLEND(0x30, hi0, hi1);
            lo = VMBLEND(0x03, lo0, lo1);
            P8[HD_THETA_COORD_Y].im.limb[i] = VMBLEND(0x0f, hi, lo);
            hi0 = VPERMV(y0_idx, I0->c.im.limb[i]);
            hi1 = VPERMV(y1_idx, I1->c.im.limb[i]);
            lo0 = VPERMV(y2_idx, I2->c.im.limb[i]);
            lo1 = VPERMV(y3_idx, I3->c.im.limb[i]);
            hi = VMBLEND(0x30, hi0, hi1);
            lo = VMBLEND(0x03, lo0, lo1);
            I8[HD_THETA_COORD_Y].im.limb[i] = VMBLEND(0x0f, hi, lo);

            hi0 = VPERMV(z0_idx, P0->c.re.limb[i]);
            hi1 = VPERMV(z1_idx, P1->c.re.limb[i]);
            lo0 = VPERMV(z2_idx, P2->c.re.limb[i]);
            lo1 = VPERMV(z3_idx, P3->c.re.limb[i]);
            hi = VMBLEND(0x30, hi0, hi1);
            lo = VMBLEND(0x03, lo0, lo1);
            P8[HD_THETA_COORD_Z].re.limb[i] = VMBLEND(0x0f, hi, lo);
            hi0 = VPERMV(z0_idx, I0->c.re.limb[i]);
            hi1 = VPERMV(z1_idx, I1->c.re.limb[i]);
            lo0 = VPERMV(z2_idx, I2->c.re.limb[i]);
            lo1 = VPERMV(z3_idx, I3->c.re.limb[i]);
            hi = VMBLEND(0x30, hi0, hi1);
            lo = VMBLEND(0x03, lo0, lo1);
            I8[HD_THETA_COORD_Z].re.limb[i] = VMBLEND(0x0f, hi, lo);

            hi0 = VPERMV(z0_idx, P0->c.im.limb[i]);
            hi1 = VPERMV(z1_idx, P1->c.im.limb[i]);
            lo0 = VPERMV(z2_idx, P2->c.im.limb[i]);
            lo1 = VPERMV(z3_idx, P3->c.im.limb[i]);
            hi = VMBLEND(0x30, hi0, hi1);
            lo = VMBLEND(0x03, lo0, lo1);
            P8[HD_THETA_COORD_Z].im.limb[i] = VMBLEND(0x0f, hi, lo);
            hi0 = VPERMV(z0_idx, I0->c.im.limb[i]);
            hi1 = VPERMV(z1_idx, I1->c.im.limb[i]);
            lo0 = VPERMV(z2_idx, I2->c.im.limb[i]);
            lo1 = VPERMV(z3_idx, I3->c.im.limb[i]);
            hi = VMBLEND(0x30, hi0, hi1);
            lo = VMBLEND(0x03, lo0, lo1);
            I8[HD_THETA_COORD_Z].im.limb[i] = VMBLEND(0x0f, hi, lo);

            hi0 = VPERMV(t0_idx, P0->c.re.limb[i]);
            hi1 = VPERMV(t1_idx, P1->c.re.limb[i]);
            lo0 = VPERMV(t2_idx, P2->c.re.limb[i]);
            lo1 = VPERMV(t3_idx, P3->c.re.limb[i]);
            hi = VMBLEND(0x30, hi0, hi1);
            lo = VMBLEND(0x03, lo0, lo1);
            P8[HD_THETA_COORD_T].re.limb[i] = VMBLEND(0x0f, hi, lo);
            hi0 = VPERMV(t0_idx, I0->c.re.limb[i]);
            hi1 = VPERMV(t1_idx, I1->c.re.limb[i]);
            lo0 = VPERMV(t2_idx, I2->c.re.limb[i]);
            lo1 = VPERMV(t3_idx, I3->c.re.limb[i]);
            hi = VMBLEND(0x30, hi0, hi1);
            lo = VMBLEND(0x03, lo0, lo1);
            I8[HD_THETA_COORD_T].re.limb[i] = VMBLEND(0x0f, hi, lo);

            hi0 = VPERMV(t0_idx, P0->c.im.limb[i]);
            hi1 = VPERMV(t1_idx, P1->c.im.limb[i]);
            lo0 = VPERMV(t2_idx, P2->c.im.limb[i]);
            lo1 = VPERMV(t3_idx, P3->c.im.limb[i]);
            hi = VMBLEND(0x30, hi0, hi1);
            lo = VMBLEND(0x03, lo0, lo1);
            P8[HD_THETA_COORD_T].im.limb[i] = VMBLEND(0x0f, hi, lo);
            hi0 = VPERMV(t0_idx, I0->c.im.limb[i]);
            hi1 = VPERMV(t1_idx, I1->c.im.limb[i]);
            lo0 = VPERMV(t2_idx, I2->c.im.limb[i]);
            lo1 = VPERMV(t3_idx, I3->c.im.limb[i]);
            hi = VMBLEND(0x30, hi0, hi1);
            lo = VMBLEND(0x03, lo0, lo1);
            I8[HD_THETA_COORD_T].im.limb[i] = VMBLEND(0x0f, hi, lo);
        }

        theta_generic_eval_8x(O8, P8, I8);
        // Scatter the 8x coordinate view back into the original four 2x slots.
        for (int i = 0; i < FP52_LIMBS; i++) {
            for (int out_slot = 0; out_slot < 4; out_slot++) {
                const int ch0 = 7 - 2 * out_slot;
                const int ch1 = ch0 - 1;
                const __m512i x_idx = VSET(ch0, 0, 0, 0, ch1, 0, 0, 0);
                const __m512i y_idx = VSET(0, ch0, 0, 0, 0, ch1, 0, 0);
                const __m512i z_idx = VSET(0, 0, ch0, 0, 0, 0, ch1, 0);
                const __m512i t_idx = VSET(0, 0, 0, ch0, 0, 0, 0, ch1);
                __m512i v = VPERMV(x_idx, O8[HD_THETA_COORD_X].re.limb[i]);
                __m512i vy = VPERMV(y_idx, O8[HD_THETA_COORD_Y].re.limb[i]);
                __m512i vz = VPERMV(z_idx, O8[HD_THETA_COORD_Z].re.limb[i]);
                __m512i vt = VPERMV(t_idx, O8[HD_THETA_COORD_T].re.limb[i]);

                v = VMBLEND(0x44, v, vy);
                v = VMBLEND(0x22, v, vz);
                v = VMBLEND(0x11, v, vt);
                slots[slot + out_slot].c.re.limb[i] = v;

                v = VPERMV(x_idx, O8[HD_THETA_COORD_X].im.limb[i]);
                vy = VPERMV(y_idx, O8[HD_THETA_COORD_Y].im.limb[i]);
                vz = VPERMV(z_idx, O8[HD_THETA_COORD_Z].im.limb[i]);
                vt = VPERMV(t_idx, O8[HD_THETA_COORD_T].im.limb[i]);
                v = VMBLEND(0x44, v, vy);
                v = VMBLEND(0x22, v, vz);
                v = VMBLEND(0x11, v, vt);
                slots[slot + out_slot].c.im.limb[i] = v;
            }
        }
        slot += 4;
    }

    if (tail >= 3 && tail <= 6) {
        vfp2_t P4[HD_THETA_POINT_4X_WORDS], I4[HD_THETA_POINT_4X_WORDS], O4[HD_THETA_POINT_4X_WORDS];
        const theta_point_2x52_t *P0 = &slots[slot + 0];
        const theta_point_2x52_t *P1 = &slots[slot + 1];

        // Tail of 3..6 points uses two 2x slots as a compact 4x XY/ZT view.
        for (int i = 0; i < FP52_LIMBS; i++) {
            __m512i xy_lo = VPERMV(xy_lo_idx, P0->c.re.limb[i]);
            __m512i xy_hi = VPERMV(xy_hi_idx, P1->c.re.limb[i]);
            __m512i zt_lo = VPERMV(zt_lo_idx, P0->c.re.limb[i]);
            __m512i zt_hi = VPERMV(zt_hi_idx, P1->c.re.limb[i]);

            P4[HD_THETA_4X_XY].re.limb[i] = VMBLEND(0x0f, xy_lo, xy_hi);
            P4[HD_THETA_4X_ZT].re.limb[i] = VMBLEND(0x0f, zt_lo, zt_hi);
            xy_lo = VPERMV(xy_lo_idx, P0->c.im.limb[i]);
            xy_hi = VPERMV(xy_hi_idx, P1->c.im.limb[i]);
            zt_lo = VPERMV(zt_lo_idx, P0->c.im.limb[i]);
            zt_hi = VPERMV(zt_hi_idx, P1->c.im.limb[i]);
            P4[HD_THETA_4X_XY].im.limb[i] = VMBLEND(0x0f, xy_lo, xy_hi);
            P4[HD_THETA_4X_ZT].im.limb[i] = VMBLEND(0x0f, zt_lo, zt_hi);

            xy_lo = VPERMV(xy_lo_idx, I->c.re.limb[i]);
            xy_hi = VPERMV(xy_hi_idx, I->c.re.limb[i]);
            zt_lo = VPERMV(zt_lo_idx, I->c.re.limb[i]);
            zt_hi = VPERMV(zt_hi_idx, I->c.re.limb[i]);
            I4[HD_THETA_4X_XY].re.limb[i] = VMBLEND(0x0f, xy_lo, xy_hi);
            I4[HD_THETA_4X_ZT].re.limb[i] = VMBLEND(0x0f, zt_lo, zt_hi);
            xy_lo = VPERMV(xy_lo_idx, I->c.im.limb[i]);
            xy_hi = VPERMV(xy_hi_idx, I->c.im.limb[i]);
            zt_lo = VPERMV(zt_lo_idx, I->c.im.limb[i]);
            zt_hi = VPERMV(zt_hi_idx, I->c.im.limb[i]);
            I4[HD_THETA_4X_XY].im.limb[i] = VMBLEND(0x0f, xy_lo, xy_hi);
            I4[HD_THETA_4X_ZT].im.limb[i] = VMBLEND(0x0f, zt_lo, zt_hi);
        }
        theta_generic_eval_4x(O4, P4, I4);
        // Scatter the 4x XY/ZT result back into the two tail slots.
        for (int i = 0; i < FP52_LIMBS; i++) {
            __m512i xy_lo = VPERMV(xy_scatter_lo_idx, O4[HD_THETA_4X_XY].re.limb[i]);
            __m512i zt_lo = VPERMV(zt_scatter_lo_idx, O4[HD_THETA_4X_ZT].re.limb[i]);
            __m512i xy_hi = VPERMV(xy_scatter_hi_idx, O4[HD_THETA_4X_XY].re.limb[i]);
            __m512i zt_hi = VPERMV(zt_scatter_hi_idx, O4[HD_THETA_4X_ZT].re.limb[i]);

            slots[slot + 0].c.re.limb[i] = VMBLEND(0x33, xy_lo, zt_lo);
            slots[slot + 1].c.re.limb[i] = VMBLEND(0x33, xy_hi, zt_hi);
            xy_lo = VPERMV(xy_scatter_lo_idx, O4[HD_THETA_4X_XY].im.limb[i]);
            zt_lo = VPERMV(zt_scatter_lo_idx, O4[HD_THETA_4X_ZT].im.limb[i]);
            xy_hi = VPERMV(xy_scatter_hi_idx, O4[HD_THETA_4X_XY].im.limb[i]);
            zt_hi = VPERMV(zt_scatter_hi_idx, O4[HD_THETA_4X_ZT].im.limb[i]);
            slots[slot + 0].c.im.limb[i] = VMBLEND(0x33, xy_lo, zt_lo);
            slots[slot + 1].c.im.limb[i] = VMBLEND(0x33, xy_hi, zt_hi);
        }
        slot += 2;
    }

    if (tail == 1 || tail == 2 || tail == 5 || tail == 6) {
        // Remaining one 2x slot after the 4x tail path.
        theta_generic_eval_2x(&slots[slot], &slots[slot], I);
    }
}


void
generic_eval_hp_no_h(theta_point_2x52_t slots[],
                     size_t point_count,
                     const theta_point_2x52_t *I)
{
    const __m512i xy_lo_idx = VSET(7, 6, 3, 2, 0, 0, 0, 0);
    const __m512i xy_hi_idx = VSET(0, 0, 0, 0, 7, 6, 3, 2);
    const __m512i zt_lo_idx = VSET(5, 4, 1, 0, 0, 0, 0, 0);
    const __m512i zt_hi_idx = VSET(0, 0, 0, 0, 5, 4, 1, 0);
    const __m512i xy_scatter_lo_idx = VSET(7, 6, 0, 0, 5, 4, 0, 0);
    const __m512i zt_scatter_lo_idx = VSET(0, 0, 7, 6, 0, 0, 5, 4);
    const __m512i xy_scatter_hi_idx = VSET(3, 2, 0, 0, 1, 0, 0, 0);
    const __m512i zt_scatter_hi_idx = VSET(0, 0, 3, 2, 0, 0, 1, 0);
    const __m512i high_to_both = VSET(7, 6, 5, 4, 7, 6, 5, 4);
    size_t slot = 0;
    size_t slot_count;

    if (slots == 0 || I == 0 || point_count == 0) {
        return;
    }

    if ((point_count & 1) != 0) {
        const size_t pad_slot = point_count / 2;

        // Odd tail: duplicate the high point of the last 2x slot before packing.
        for (int i = 0; i < FP52_LIMBS; i++) {
            slots[pad_slot].c.re.limb[i] = VPERMV(high_to_both, slots[pad_slot].c.re.limb[i]);
            slots[pad_slot].c.im.limb[i] = VPERMV(high_to_both, slots[pad_slot].c.im.limb[i]);
        }
        point_count++;
    }
    slot_count = point_count / 2;

    while (slot + 1 < slot_count) {
        vfp2_t P4[HD_THETA_POINT_4X_WORDS], I4[HD_THETA_POINT_4X_WORDS], O4[HD_THETA_POINT_4X_WORDS];
        const theta_point_2x52_t *P0 = &slots[slot + 0];
        const theta_point_2x52_t *P1 = &slots[slot + 1];

        // Gather two 2x slots into the 4x XY/ZT view; I is broadcast in the same view.
        for (int i = 0; i < FP52_LIMBS; i++) {
            __m512i xy_lo = VPERMV(xy_lo_idx, P0->c.re.limb[i]);
            __m512i xy_hi = VPERMV(xy_hi_idx, P1->c.re.limb[i]);
            __m512i zt_lo = VPERMV(zt_lo_idx, P0->c.re.limb[i]);
            __m512i zt_hi = VPERMV(zt_hi_idx, P1->c.re.limb[i]);

            P4[HD_THETA_4X_XY].re.limb[i] = VMBLEND(0x0f, xy_lo, xy_hi);
            P4[HD_THETA_4X_ZT].re.limb[i] = VMBLEND(0x0f, zt_lo, zt_hi);
            xy_lo = VPERMV(xy_lo_idx, P0->c.im.limb[i]);
            xy_hi = VPERMV(xy_hi_idx, P1->c.im.limb[i]);
            zt_lo = VPERMV(zt_lo_idx, P0->c.im.limb[i]);
            zt_hi = VPERMV(zt_hi_idx, P1->c.im.limb[i]);
            P4[HD_THETA_4X_XY].im.limb[i] = VMBLEND(0x0f, xy_lo, xy_hi);
            P4[HD_THETA_4X_ZT].im.limb[i] = VMBLEND(0x0f, zt_lo, zt_hi);

            xy_lo = VPERMV(xy_lo_idx, I->c.re.limb[i]);
            xy_hi = VPERMV(xy_hi_idx, I->c.re.limb[i]);
            zt_lo = VPERMV(zt_lo_idx, I->c.re.limb[i]);
            zt_hi = VPERMV(zt_hi_idx, I->c.re.limb[i]);
            I4[HD_THETA_4X_XY].re.limb[i] = VMBLEND(0x0f, xy_lo, xy_hi);
            I4[HD_THETA_4X_ZT].re.limb[i] = VMBLEND(0x0f, zt_lo, zt_hi);
            xy_lo = VPERMV(xy_lo_idx, I->c.im.limb[i]);
            xy_hi = VPERMV(xy_hi_idx, I->c.im.limb[i]);
            zt_lo = VPERMV(zt_lo_idx, I->c.im.limb[i]);
            zt_hi = VPERMV(zt_hi_idx, I->c.im.limb[i]);
            I4[HD_THETA_4X_XY].im.limb[i] = VMBLEND(0x0f, xy_lo, xy_hi);
            I4[HD_THETA_4X_ZT].im.limb[i] = VMBLEND(0x0f, zt_lo, zt_hi);
        }
        theta_generic_eval_4x_no_h(O4, P4, I4);
        // Scatter the 4x no-H result back into the two source slots.
        for (int i = 0; i < FP52_LIMBS; i++) {
            __m512i xy_lo = VPERMV(xy_scatter_lo_idx, O4[HD_THETA_4X_XY].re.limb[i]);
            __m512i zt_lo = VPERMV(zt_scatter_lo_idx, O4[HD_THETA_4X_ZT].re.limb[i]);
            __m512i xy_hi = VPERMV(xy_scatter_hi_idx, O4[HD_THETA_4X_XY].re.limb[i]);
            __m512i zt_hi = VPERMV(zt_scatter_hi_idx, O4[HD_THETA_4X_ZT].re.limb[i]);

            slots[slot + 0].c.re.limb[i] = VMBLEND(0x33, xy_lo, zt_lo);
            slots[slot + 1].c.re.limb[i] = VMBLEND(0x33, xy_hi, zt_hi);
            xy_lo = VPERMV(xy_scatter_lo_idx, O4[HD_THETA_4X_XY].im.limb[i]);
            zt_lo = VPERMV(zt_scatter_lo_idx, O4[HD_THETA_4X_ZT].im.limb[i]);
            xy_hi = VPERMV(xy_scatter_hi_idx, O4[HD_THETA_4X_XY].im.limb[i]);
            zt_hi = VPERMV(zt_scatter_hi_idx, O4[HD_THETA_4X_ZT].im.limb[i]);
            slots[slot + 0].c.im.limb[i] = VMBLEND(0x33, xy_lo, zt_lo);
            slots[slot + 1].c.im.limb[i] = VMBLEND(0x33, xy_hi, zt_hi);
        }
        slot += 2;
    }

    if (slot < slot_count) {
        // Final single 2x slot, keeping the no-final-H contract.
        theta_generic_eval_2x_no_h(&slots[slot], &slots[slot], I);
    }
}
