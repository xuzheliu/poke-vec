#include "hd_opt.h"

static void
theta_pair_hadamard_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
    vfp2_t pair, sum, diff, diff_aligned;
    const __m512i swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i diff_idx = VSET(7, 7, 5, 5, 3, 3, 1, 1);

    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(swap, a->re.limb[i]);
        pair.im.limb[i] = VPERMV(swap, a->im.limb[i]);
    }
    fp2_add_8x1x1w(&sum, a, &pair);
    fp2_sub_8x1x1w(&diff, a, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        diff_aligned.re.limb[i] = VPERMV(diff_idx, diff.re.limb[i]);
        diff_aligned.im.limb[i] = VPERMV(diff_idx, diff.im.limb[i]);
        r->re.limb[i] = VMBLEND(0x55, sum.re.limb[i], diff_aligned.re.limb[i]);
        r->im.limb[i] = VMBLEND(0x55, sum.im.limb[i], diff_aligned.im.limb[i]);
    }
}

static void
theta_hadamard_vfp2_2x(vfp2_t *r, const vfp2_t *a)
{
    vfp2_t h, pair, sum, diff, diff_aligned;
    const __m512i cdab = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i diff_idx = VSET(7, 6, 7, 6, 3, 2, 3, 2);

    theta_pair_hadamard_8x1x1w(&h, a);
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(cdab, h.re.limb[i]);
        pair.im.limb[i] = VPERMV(cdab, h.im.limb[i]);
    }
    fp2_add_8x1x1w(&sum, &h, &pair);
    fp2_sub_8x1x1w(&diff, &h, &pair);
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
theta_hadamard_4x(theta_point_4x52_t *r, const theta_point_4x52_t *a)
{
    vfp2_t xy, zt;

    theta_pair_hadamard_8x1x1w(&xy, &a->xy);
    theta_pair_hadamard_8x1x1w(&zt, &a->zt);
    fp2_add_8x1x1w(&r->xy, &xy, &zt);
    fp2_sub_8x1x1w(&r->zt, &xy, &zt);
}

static void
theta_hadamard_8x(theta_point_8x52_t *r, const theta_point_8x52_t *a)
{
    vfp2_t xy_sum, xy_diff, zt_sum, zt_diff;

    fp2_add_8x1x1w(&xy_sum, &a->x, &a->y);
    fp2_sub_8x1x1w(&xy_diff, &a->x, &a->y);
    fp2_add_8x1x1w(&zt_sum, &a->z, &a->t);
    fp2_sub_8x1x1w(&zt_diff, &a->z, &a->t);

    fp2_add_8x1x1w(&r->x, &xy_sum, &zt_sum);
    fp2_add_8x1x1w(&r->y, &xy_diff, &zt_diff);
    fp2_sub_8x1x1w(&r->z, &xy_sum, &zt_sum);
    fp2_sub_8x1x1w(&r->t, &xy_diff, &zt_diff);
}

static void
theta_hadamard_high_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
    vfp2_t h;

    theta_hadamard_vfp2_2x(&h, a);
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
    fp2_add_8x1x1w(&sum, P, &pair);
    fp2_sub_8x1x1w(&diff, P, &pair);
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
    fp2_add_8x1x1w(&sum, &y0, &pair);
    fp2_sub_8x1x1w(&diff, &y0, &pair);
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
    fp2_add_8x1x1w(&u_sum, &hbase, &cross);
    fp2_sub_8x1x1w(&u_diff, &hbase, &cross);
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
    fp2_add_8x1x1w(&sum, &U, &pair);
    fp2_sub_8x1x1w(&diff, &U, &pair);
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

    fp2_sqr_4x2x1w(&Q, A);                         // Q = V(a^2, b^2, c^2, d^2)

    // U = hadamard4(Q), inlined as pair_pm4 followed by the cross-pair layer.
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, Q.limb[i]);
    }
    fp2_add_4x2x1w(&sum, &Q, &pair);
    fp2_sub_4x2x1w(&diff, &Q, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.limb[i] = VPERMV(pair_seed, sum.limb[i]);
        t2.limb[i] = VPERMV(pair_seed, diff.limb[i]);
        hbase.limb[i] = VMBLEND(0x33, t1.limb[i], t2.limb[i]);
        cross.limb[i] = VPERMV(cross_seed, hbase.limb[i]);
    }
    fp2_add_4x2x1w(&sum, &hbase, &cross);
    fp2_sub_4x2x1w(&diff, &hbase, &cross);
    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.limb[i] = VPERMV(u_seed, sum.limb[i]);
        t2.limb[i] = VPERMV(u_seed, diff.limb[i]);
        U.limb[i] = VMBLEND(0x0f, t1.limb[i], t2.limb[i]);
    }

    // Ppm = V(a+b, a-b, c+d, c-d)
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, A->limb[i]);
    }
    fp2_add_4x2x1w(&sum, A, &pair);
    fp2_sub_4x2x1w(&diff, A, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.limb[i] = VPERMV(pair_seed, sum.limb[i]);
        t2.limb[i] = VPERMV(pair_seed, diff.limb[i]);
        Ppm.limb[i] = VMBLEND(0x33, t1.limb[i], t2.limb[i]);
    }
    fp2_sqr_4x2x1w(&Ls, &Ppm);                      // Ls = V((a+b)^2, (a-b)^2, ...)

    // Upm = V(A+B, A-B, C+D, C-D)
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, U.limb[i]);
    }
    fp2_add_4x2x1w(&sum, &U, &pair);
    fp2_sub_4x2x1w(&diff, &U, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.limb[i] = VPERMV(pair_seed, sum.limb[i]);
        t2.limb[i] = VPERMV(pair_seed, diff.limb[i]);
        Upm.limb[i] = VMBLEND(0x33, t1.limb[i], t2.limb[i]);
    }
    fp2_sqr_4x2x1w(&Hs, &Upm);                      // Hs = V((A+B)^2, (A-B)^2, ...)

    // null_products = V(cd4, cd4, ab4, ab4) * V(b, a, d, c)
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, Ls.limb[i]);
    }
    fp2_sub_4x2x1w(&diff, &Ls, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        seed.limb[i] = VPERMV(cd_ab_seed, diff.limb[i]);
        third.limb[i] = VPERMV(ab_cd_pair, A->limb[i]);
    }
    fp2_mul_4x2x1w(null_products, &seed, &third);

    // dual_products = V(CD4, CD4, AB4, AB4) * V(B, A, D, C)
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, Hs.limb[i]);
    }
    fp2_sub_4x2x1w(&diff, &Hs, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        seed.limb[i] = VPERMV(cd_ab_seed, diff.limb[i]);
        third.limb[i] = VPERMV(ab_cd_pair, U.limb[i]);
    }
    fp2_mul_4x2x1w(dual_products, &seed, &third);
}

// INPUT  A             : V(a, b, c, d)
// OUTPUT null_products : V(4bcd, 4acd, 4abd, 4abc)
// OUTPUT dual_products : V(4BCD, 4ACD, 4ABD, 4ABC)
void
theta_precomp_1x4x2x1w_3m1s(fp8_52 *null_products, fp8_52 *dual_products, const fp8_52 *A)
{
    fp8_52 Q, U, pair, sum, diff, t1, t2, hbase, cross;
    fp8_52 seed_l, seed_r, seed, seed4, third;
    const __m512i ab_cd_pair = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i pair_seed = VSET(7, 6, 7, 6, 3, 2, 3, 2);
    const __m512i cross_seed = VSET(3, 2, 1, 0, 7, 6, 5, 4);
    const __m512i u_seed = VSET(7, 6, 5, 4, 7, 6, 5, 4);
    const __m512i ca_CA = VSET(3, 2, 7, 6, 3, 2, 7, 6);
    const __m512i db_DB = VSET(1, 0, 5, 4, 1, 0, 5, 4);
    const __m512i cd_ab = VSET(7, 6, 7, 6, 5, 4, 5, 4);
    const __m512i CD_AB = VSET(3, 2, 3, 2, 1, 0, 1, 0);

    fp2_sqr_4x2x1w(&Q, A);                         // Q = V(a^2, b^2, c^2, d^2)

    // U = H4(Q), inlined as pair_pm4 followed by the cross-pair layer.
    for (int i = 0; i < FP52_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, Q.limb[i]);
    }
    fp2_add_4x2x1w(&sum, &Q, &pair);
    fp2_sub_4x2x1w(&diff, &Q, &pair);
    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.limb[i] = VPERMV(pair_seed, sum.limb[i]);
        t2.limb[i] = VPERMV(pair_seed, diff.limb[i]);
        hbase.limb[i] = VMBLEND(0x33, t1.limb[i], t2.limb[i]);
        cross.limb[i] = VPERMV(cross_seed, hbase.limb[i]);
    }
    fp2_add_4x2x1w(&sum, &hbase, &cross);
    fp2_sub_4x2x1w(&diff, &hbase, &cross);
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
    fp2_mul_4x2x1w(&seed, &seed_l, &seed_r);
    fp2_add_4x2x1w(&seed4, &seed, &seed);           // seed4 = V(2cd, 2ab, 2CD, 2AB)
    fp2_add_4x2x1w(&seed4, &seed4, &seed4);         // seed4 = V(4cd, 4ab, 4CD, 4AB)

    // null_products = M4(V(4cd, 4cd, 4ab, 4ab), V(b, a, d, c)).
    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.limb[i] = VPERMV(cd_ab, seed4.limb[i]);
        third.limb[i] = VPERMV(ab_cd_pair, A->limb[i]);
    }
    fp2_mul_4x2x1w(null_products, &t1, &third);

    // dual_products = M4(V(4CD, 4CD, 4AB, 4AB), V(B, A, D, C)).
    for (int i = 0; i < FP52_LIMBS; i++) {
        t1.limb[i] = VPERMV(CD_AB, seed4.limb[i]);
        third.limb[i] = VPERMV(ab_cd_pair, U.limb[i]);
    }
    fp2_mul_4x2x1w(dual_products, &t1, &third);
}

// INPUT  T : channels 7..0 = T1.x | T1.y | T1.z | T1.t | T2.x | T2.y | T2.z | T2.t
// INPUT  domain_dual_products, when non-null and bool1 == 0:
//   channels 7..4 = domain.YZT0 | domain.XZT0 | domain.XYT0 | domain.XYZ0
// OUTPUT out : channels 7..0 = B.x | B.y | B.z | B.t | I.x | I.y | I.z | I.t
void
theta_codomain_8torsion_1x8x1x1w(theta_point_2x52_t *out,
                                 const theta_point_2x52_t *T,
                                 const theta_point_2x52_t *domain_dual_products,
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
        theta_hadamard_2x(&Twork_storage, T);          // Twork = H(T1) | H(T2)
        Twork = &Twork_storage;
    }

    fp2_sqr_8x1x1w(&U.c, &Twork->c);                  // U = S(Twork)
    theta_hadamard_2x(&V, &U);                        // V = H(S(T1)) | H(S(T2))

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
            D.re.limb[i] = VPERMV(high_to_low, domain_dual_products->c.re.limb[i]);
            D.im.limb[i] = VPERMV(high_to_low, domain_dual_products->c.im.limb[i]);
        }
        fp2_mul_8x1x1w(&cached, &B0, &D);             // cached = B * domain dual products
        for (int i = 0; i < FP52_LIMBS; i++) {
            // Keep the codomain in lanes 7..4 and replace only I in lanes 3..0.
            M.re.limb[i] = VMBLEND(0x0f, M.re.limb[i], cached.re.limb[i]);
            M.im.limb[i] = VMBLEND(0x0f, M.im.limb[i], cached.im.limb[i]);
        }
    }

    if (bool2) {
        theta_hadamard_high_8x1x1w(&out->c, &M);      // out = H(B) | I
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
             const theta_dbl_precomp_2x52_t *A)
{
    theta_point_2x52_t t1, t2;

    fp2_sqr_8x1x1w(&t1.c, &P->c);                         // t1 = S(P)
    theta_hadamard_2x(&t1, &t1);                           // t1 = H(S(P))
    fp2_sqr_8x1x1w(&t1.c, &t1.c);                          // t1 = S(H(S(P)))
    fp2_mul_8x1x1w(&t1.c, &t1.c, &A->dual_products);       // t1 *= YZT0|XZT0|XYT0|XYZ0
    theta_hadamard_2x(&t2, &t1);                           // t2 = H(t1)
    fp2_mul_8x1x1w(&out->c, &t2.c, &A->null_products);     // out *= yzt0|xzt0|xyt0|xyz0
}

void
theta_generic_eval_2x(theta_point_2x52_t *out,
                      const theta_point_2x52_t *P,
                      const theta_point_2x52_t *I)
{
    theta_point_2x52_t t;

    fp2_sqr_8x1x1w(&t.c, &P->c);
    theta_hadamard_2x(&t, &t);
    fp2_mul_8x1x1w(&t.c, &t.c, &I->c);
    theta_hadamard_2x(out, &t);
}

void
theta_generic_eval_4x(theta_point_4x52_t *out,
                      const theta_point_4x52_t *P,
                      const theta_point_4x52_t *I)
{
    theta_point_4x52_t t;

    fp2_sqr_8x1x1w(&t.xy, &P->xy);
    fp2_sqr_8x1x1w(&t.zt, &P->zt);
    theta_hadamard_4x(&t, &t);
    fp2_mul_8x1x1w(&t.xy, &t.xy, &I->xy);
    fp2_mul_8x1x1w(&t.zt, &t.zt, &I->zt);
    theta_hadamard_4x(out, &t);
}

void
theta_generic_eval_8x(theta_point_8x52_t *out,
                      const theta_point_8x52_t *P,
                      const theta_point_8x52_t *I)
{
    theta_point_8x52_t t;

    fp2_sqr_8x1x1w(&t.x, &P->x);
    fp2_sqr_8x1x1w(&t.y, &P->y);
    fp2_sqr_8x1x1w(&t.z, &P->z);
    fp2_sqr_8x1x1w(&t.t, &P->t);
    theta_hadamard_8x(&t, &t);
    fp2_mul_8x1x1w(&t.x, &t.x, &I->x);
    fp2_mul_8x1x1w(&t.y, &t.y, &I->y);
    fp2_mul_8x1x1w(&t.z, &t.z, &I->z);
    fp2_mul_8x1x1w(&t.t, &t.t, &I->t);
    theta_hadamard_8x(out, &t);
}
