#include "hd_opt.h"
#include "fp863_vec.h"

#include <assert.h>

#ifndef NDEBUG
int
splittingdection(const theta_point_2x51_t *HS)
{
    fp8_51 re, im;
    __mmask8 re_zero = 0xff;
    __mmask8 im_zero = 0xff;

    // HS has already crossed the backend's existing <4p reduction boundary.
    // Canonicalize all lanes before checking lanes 7, 6, 3, 2, 1, and 0.
    fp8_cond_sub_2p(&re, &HS->c.re);
    fp8_cond_sub_p(&re, &re);
    fp8_cond_sub_2p(&im, &HS->c.im);
    fp8_cond_sub_p(&im, &im);
    for (int i = 0; i < FP51_LIMBS; i++) {
        re_zero &= _mm512_cmpeq_epi64_mask(re.limb[i], VZERO);
        im_zero &= _mm512_cmpeq_epi64_mask(im.limb[i], VZERO);
    }
    return ((re_zero & im_zero) & 0xcf) != 0;
}
#endif


static void
theta_lazy_hadamard_vfp2_2x(vfp2_t *r, const vfp2_t *a)
{
    const __m512i swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i pair_diff = VSET(7, 7, 5, 5, 3, 3, 1, 1);
    const __m512i cdab = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i cross_diff = VSET(7, 6, 7, 6, 3, 2, 3, 2);
    const __m512i mask = FP51_VEC_MASK;

    // H4 in each four-lane point group: [2p] -> [4p] -> [8p].
    // Preserve each lane's carry/borrow before selecting the pair/cross outputs.
    for (int part = 0; part < 2; part++) {
        const fp8_51 *A = part ? &a->im : &a->re;
        fp8_51 *R = part ? &r->im : &r->re;
        __m512i c0 = VZERO, k0 = VZERO, b0 = VZERO;
        __m512i c1 = VZERO, k1 = VZERO, b1 = VZERO;

        for (int i = 0; i < FP51_LIMBS; i++) {
            const __m512i a0 = A->limb[i];
            __m512i pair = VPERMV(swap, a0), u, sum, diff, h;

            u = VADD(VADD(a0, pair), c0);            // pair sum [4p]
            c0 = VSHR(u, FP51_RADIX); sum = VAND(u, mask);
            u = VADD(VADD(a0, VSET1(P51_X2[i])), k0);
            k0 = VSHR(u, FP51_RADIX); u = VAND(u, mask);
            u = VSUB(VSUB(u, pair), b0);             // pair difference [4p]
            b0 = VSHR(u, 63); diff = VAND(u, mask);
            h = VMBLEND(0x55, sum, VPERMV(pair_diff, diff));

            pair = VPERMV(cdab, h);
            u = VADD(VADD(h, pair), c1);             // cross sum [8p]
            c1 = VSHR(u, FP51_RADIX); sum = VAND(u, mask);
            u = VADD(VADD(h, VSET1(P51_X4[i])), k1);
            k1 = VSHR(u, FP51_RADIX); u = VAND(u, mask);
            u = VSUB(VSUB(u, pair), b1);             // cross difference [8p]
            b1 = VSHR(u, 63); diff = VAND(u, mask);
            R->limb[i] = VMBLEND(0x33, sum, VPERMV(cross_diff, diff));
        }
    }
}

static void
theta_lazy_hadamard_2x(theta_point_2x51_t *r, const theta_point_2x51_t *a)
{
    theta_lazy_hadamard_vfp2_2x(&r->c, &a->c);
}


// Shared range boundary: the underlying 17-limb reductions are fully unrolled.
// Keeping the real/imaginary pair here avoids repeating that code at every stage.
static void
theta_reduce_8x1x1w_lt8p_to_lt4p(vfp2_t *r)
{
    fp8_cond_sub_4p(&r->re, &r->re);
    fp8_cond_sub_4p(&r->im, &r->im);
}

static void
theta_lazy_hadamard_4x(vfp2_t r[THETA_POINT_4X_WORDS],
                       const vfp2_t a[THETA_POINT_4X_WORDS])
{
    const __m512i swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i diff_idx = VSET(7, 7, 5, 5, 3, 3, 1, 1);
    const __m512i mask = FP51_VEC_MASK;

    // Pair transforms in XY/ZT, then cross sums/differences: [2p] -> [8p].
    for (int part = 0; part < 2; part++) {
        const fp8_51 *A = part ? &a[THETA_4X_XY].im : &a[THETA_4X_XY].re;
        const fp8_51 *B = part ? &a[THETA_4X_ZT].im : &a[THETA_4X_ZT].re;
        fp8_51 *R = part ? &r[THETA_4X_XY].im : &r[THETA_4X_XY].re;
        fp8_51 *S = part ? &r[THETA_4X_ZT].im : &r[THETA_4X_ZT].re;
        __m512i c0 = VZERO, k0 = VZERO, b0 = VZERO;
        __m512i c1 = VZERO, k1 = VZERO, b1 = VZERO;
        __m512i c2 = VZERO, k2 = VZERO, b2 = VZERO;

        for (int i = 0; i < FP51_LIMBS; i++) {
            const __m512i a0 = A->limb[i], a1 = B->limb[i];
            const __m512i p2 = VSET1(P51_X2[i]);
            __m512i pair, sum, diff, u, xy, zt;

            pair = VPERMV(swap, a0);
            u = VADD(VADD(a0, pair), c0);            // XY pair sum [4p]
            c0 = VSHR(u, FP51_RADIX); sum = VAND(u, mask);
            u = VADD(VADD(a0, p2), k0);
            k0 = VSHR(u, FP51_RADIX); u = VAND(u, mask);
            u = VSUB(VSUB(u, pair), b0);
            b0 = VSHR(u, 63); diff = VAND(u, mask);
            xy = VMBLEND(0x55, sum, VPERMV(diff_idx, diff));

            pair = VPERMV(swap, a1);
            u = VADD(VADD(a1, pair), c1);            // ZT pair sum [4p]
            c1 = VSHR(u, FP51_RADIX); sum = VAND(u, mask);
            u = VADD(VADD(a1, p2), k1);
            k1 = VSHR(u, FP51_RADIX); u = VAND(u, mask);
            u = VSUB(VSUB(u, pair), b1);
            b1 = VSHR(u, 63); diff = VAND(u, mask);
            zt = VMBLEND(0x55, sum, VPERMV(diff_idx, diff));

            u = VADD(VADD(xy, zt), c2);              // cross sum [8p]
            c2 = VSHR(u, FP51_RADIX); R->limb[i] = VAND(u, mask);
            u = VADD(VADD(xy, VSET1(P51_X4[i])), k2);
            k2 = VSHR(u, FP51_RADIX); u = VAND(u, mask);
            u = VSUB(VSUB(u, zt), b2);               // cross difference [8p]
            b2 = VSHR(u, 63); S->limb[i] = VAND(u, mask);
        }
    }
}

static void
theta_lazy_hadamard_8x(vfp2_t r[THETA_COORDS], const vfp2_t a[THETA_COORDS])
{
    const __m512i mask = FP51_VEC_MASK;

    // Stream each component through both H4 layers; keep only carry/borrow state.
    // Inputs [2p] -> pair sums/differences [4p] -> outputs [8p].
    for (int part = 0; part < 2; part++) {
        const fp8_51 *X = part ? &a[THETA_COORD_X].im : &a[THETA_COORD_X].re;
        const fp8_51 *Y = part ? &a[THETA_COORD_Y].im : &a[THETA_COORD_Y].re;
        const fp8_51 *Z = part ? &a[THETA_COORD_Z].im : &a[THETA_COORD_Z].re;
        const fp8_51 *T = part ? &a[THETA_COORD_T].im : &a[THETA_COORD_T].re;
        fp8_51 *RX = part ? &r[THETA_COORD_X].im : &r[THETA_COORD_X].re;
        fp8_51 *RY = part ? &r[THETA_COORD_Y].im : &r[THETA_COORD_Y].re;
        fp8_51 *RZ = part ? &r[THETA_COORD_Z].im : &r[THETA_COORD_Z].re;
        fp8_51 *RT = part ? &r[THETA_COORD_T].im : &r[THETA_COORD_T].re;
        __m512i c0 = VZERO, c1 = VZERO, c2 = VZERO, c3 = VZERO;
        __m512i k0 = VZERO, k1 = VZERO, k2 = VZERO, k3 = VZERO;
        __m512i b0 = VZERO, b1 = VZERO, b2 = VZERO, b3 = VZERO;

        for (int i = 0; i < FP51_LIMBS; i++) {
            // Read all four inputs before writing this limb (r may equal a).
            const __m512i x = X->limb[i], y = Y->limb[i];
            const __m512i z = Z->limb[i], t = T->limb[i];
            const __m512i p2 = VSET1(P51_X2[i]), p4 = VSET1(P51_X4[i]);
            __m512i u, s0, d0, s1, d1;

            u = VADD(VADD(x, y), c0);                // s0 = X + Y
            c0 = VSHR(u, FP51_RADIX); s0 = VAND(u, mask);
            u = VADD(VADD(z, t), c1);                // s1 = Z + T
            c1 = VSHR(u, FP51_RADIX); s1 = VAND(u, mask);

            // Preserve the separate add-constant carry and subtraction borrow.
            u = VADD(VADD(x, p2), k0);               // d0 = (X + 2p) - Y
            k0 = VSHR(u, FP51_RADIX); u = VAND(u, mask);
            u = VSUB(VSUB(u, y), b0);
            b0 = VSHR(u, 63); d0 = VAND(u, mask);
            u = VADD(VADD(z, p2), k1);               // d1 = (Z + 2p) - T
            k1 = VSHR(u, FP51_RADIX); u = VAND(u, mask);
            u = VSUB(VSUB(u, t), b1);
            b1 = VSHR(u, 63); d1 = VAND(u, mask);

            u = VADD(VADD(s0, s1), c2);              // X' = s0 + s1
            c2 = VSHR(u, FP51_RADIX); RX->limb[i] = VAND(u, mask);
            u = VADD(VADD(d0, d1), c3);              // Y' = d0 + d1
            c3 = VSHR(u, FP51_RADIX); RY->limb[i] = VAND(u, mask);
            u = VADD(VADD(s0, p4), k2);              // Z' = (s0 + 4p) - s1
            k2 = VSHR(u, FP51_RADIX); u = VAND(u, mask);
            u = VSUB(VSUB(u, s1), b2);
            b2 = VSHR(u, 63); RZ->limb[i] = VAND(u, mask);
            u = VADD(VADD(d0, p4), k3);              // T' = (d0 + 4p) - d1
            k3 = VSHR(u, FP51_RADIX); u = VAND(u, mask);
            u = VSUB(VSUB(u, d1), b3);
            b3 = VSHR(u, 63); RT->limb[i] = VAND(u, mask);
        }
    }
}

static void
theta_lazy_hadamard_high_8x1x1w(vfp2_t *r, const vfp2_t *a)
{
    vfp2_t h;

    theta_lazy_hadamard_vfp2_2x(&h, a);
    for (int i = 0; i < FP51_LIMBS; i++) {
        r->re.limb[i] = VMBLEND(0xf0, a->re.limb[i], h.re.limb[i]);
        r->im.limb[i] = VMBLEND(0xf0, a->im.limb[i], h.im.limb[i]);
    }
}

// INPUT  A   : channels 7..0 = a | b | c | d | scratch | scratch | scratch | scratch
// OUTPUT out : channels 7..0 = 4BCD | 4ACD | 4ABD | 4ABC | 4bcd | 4acd | 4abd | 4abc
void
theta_precomp_1x8x1x1w(vfp2_t *out, const theta_point_2x51_t *A)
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
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(ab_cd_pair, P->re.limb[i]);
        pair.im.limb[i] = VPERMV(ab_cd_pair, P->im.limb[i]);
    }
    fp2_add_8x1x1w_raw(&sum, P, &pair);       // sum/diff [4p], consumed by sqr
    fp2_sub_8x1x1w_add2p(&diff, P, &pair);
    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.re.limb[i] = VPERMV(pair_seed, sum.re.limb[i]);
        t1.im.limb[i] = VPERMV(pair_seed, sum.im.limb[i]);
        t2.re.limb[i] = VPERMV(pair_seed, diff.re.limb[i]);
        t2.im.limb[i] = VPERMV(pair_seed, diff.im.limb[i]);
        x0.re.limb[i] = VMBLEND(0x0f, P->re.limb[i], VMBLEND(0x05, t1.re.limb[i], t2.re.limb[i]));
        x0.im.limb[i] = VMBLEND(0x0f, P->im.limb[i], VMBLEND(0x05, t1.im.limb[i], t2.im.limb[i]));
    }

    fp2_sqr_8x1x1w(&y0, &x0);

    // U = H4(a^2, b^2, c^2, d^2) = A | B | C | D in channels 7..4.
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(ab_cd_pair, y0.re.limb[i]);
        pair.im.limb[i] = VPERMV(ab_cd_pair, y0.im.limb[i]);
    }
    fp2_add_8x1x1w_raw(&sum, &y0, &pair);       // pair layer [4p]
    fp2_sub_8x1x1w_add2p(&diff, &y0, &pair);
    for (int i = 0; i < FP51_LIMBS; i++) {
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
    fp2_sub_8x1x1w_add4p(&u_diff, &hbase, &cross);
    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.re.limb[i] = VPERMV(u_seed, u_sum.re.limb[i]);
        t1.im.limb[i] = VPERMV(u_seed, u_sum.im.limb[i]);
        t2.re.limb[i] = VPERMV(u_seed, u_diff.re.limb[i]);
        t2.im.limb[i] = VPERMV(u_seed, u_diff.im.limb[i]);
        U.re.limb[i] = VMBLEND(0x30, t1.re.limb[i], t2.re.limb[i]);
        U.im.limb[i] = VMBLEND(0x30, t1.im.limb[i], t2.im.limb[i]);
    }

    theta_reduce_8x1x1w_lt8p_to_lt4p(&U);

    // X1 = A+B | A-B | C+D | C-D | A+B | A-B | C+D | C-D
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(ab_cd_pair, U.re.limb[i]);
        pair.im.limb[i] = VPERMV(ab_cd_pair, U.im.limb[i]);
    }
    fp2_add_8x1x1w_raw(&sum, &U, &pair);      // sum/diff [8p], consumed directly by sqr
    fp2_sub_8x1x1w_add4p(&diff, &U, &pair);
    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.re.limb[i] = VPERMV(pair_seed, sum.re.limb[i]);
        t1.im.limb[i] = VPERMV(pair_seed, sum.im.limb[i]);
        t2.re.limb[i] = VPERMV(pair_seed, diff.re.limb[i]);
        t2.im.limb[i] = VPERMV(pair_seed, diff.im.limb[i]);
        x1.re.limb[i] = VMBLEND(0x55, t1.re.limb[i], t2.re.limb[i]);
        x1.im.limb[i] = VMBLEND(0x55, t1.im.limb[i], t2.im.limb[i]);
    }

    fp2_sqr_8x1x1w(&y1, &x1);

    // Seed = CD4 | CD4 | AB4 | AB4 | cd4 | cd4 | ab4 | ab4.
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(ab_cd_pair, y0.re.limb[i]);
        pair.im.limb[i] = VPERMV(ab_cd_pair, y0.im.limb[i]);
    }
    fp2_sub_8x1x1w(&diff, &y0, &pair);
    for (int i = 0; i < FP51_LIMBS; i++) {
        seed_null.re.limb[i] = VPERMV(cd_ab_seed, diff.re.limb[i]);
        seed_null.im.limb[i] = VPERMV(cd_ab_seed, diff.im.limb[i]);
        pair.re.limb[i] = VPERMV(ab_cd_pair, y1.re.limb[i]);
        pair.im.limb[i] = VPERMV(ab_cd_pair, y1.im.limb[i]);
    }
    fp2_sub_8x1x1w(&diff, &y1, &pair);
    for (int i = 0; i < FP51_LIMBS; i++) {
        seed_dual.re.limb[i] = VPERMV(cd_ab_seed, diff.re.limb[i]);
        seed_dual.im.limb[i] = VPERMV(cd_ab_seed, diff.im.limb[i]);
        seed.re.limb[i] = VMBLEND(0x0f, seed_dual.re.limb[i], seed_null.re.limb[i]);
        seed.im.limb[i] = VMBLEND(0x0f, seed_dual.im.limb[i], seed_null.im.limb[i]);
    }

    // Third = B | A | D | C | b | a | d | c.
    for (int i = 0; i < FP51_LIMBS; i++) {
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
theta_precomp_1x4x2x1w(fp8_51 *null_products, fp8_51 *dual_products, const fp8_51 *A)
{
    fp8_51 Q, U, Ppm, Ls, Upm, Hs;
    fp8_51 pair, sum, diff, t1, t2, hbase, cross, seed, third;
    const __m512i ab_cd_pair = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i pair_seed = VSET(7, 6, 7, 6, 3, 2, 3, 2);
    const __m512i cross_seed = VSET(3, 2, 1, 0, 7, 6, 5, 4);
    const __m512i cd_ab_seed = VSET(3, 2, 3, 2, 7, 6, 7, 6);
    const __m512i u_seed = VSET(7, 6, 5, 4, 7, 6, 5, 4);

    fp2_sqr_4x2x1w(&Q, A);                         // Q = V(a^2, b^2, c^2, d^2) [2p]

    // U = hadamard4(Q), inlined as pair_pm4 followed by the cross-pair layer.
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, Q.limb[i]);
    }
    fp2_add_4x2x1w_raw(&sum, &Q, &pair);       // pair layer [4p]
    fp2_sub_4x2x1w_add2p(&diff, &Q, &pair);
    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.limb[i] = VPERMV(pair_seed, sum.limb[i]);
        t2.limb[i] = VPERMV(pair_seed, diff.limb[i]);
        hbase.limb[i] = VMBLEND(0x33, t1.limb[i], t2.limb[i]);
        cross.limb[i] = VPERMV(cross_seed, hbase.limb[i]);
    }
    fp2_add_4x2x1w_raw(&sum, &hbase, &cross);  // U layer [8p] -> [4p]
    fp2_sub_4x2x1w_add4p(&diff, &hbase, &cross);
    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.limb[i] = VPERMV(u_seed, sum.limb[i]);
        t2.limb[i] = VPERMV(u_seed, diff.limb[i]);
        U.limb[i] = VMBLEND(0x0f, t1.limb[i], t2.limb[i]);
    }

    fp8_cond_sub_4p(&U, &U); // Preserve the following add4p subtraction bound.

    // Ppm = V(a+b, a-b, c+d, c-d)
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, A->limb[i]);
    }
    fp2_add_4x2x1w_raw(&sum, A, &pair);       // sum/diff [4p], consumed by sqr
    fp2_sub_4x2x1w_add2p(&diff, A, &pair);
    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.limb[i] = VPERMV(pair_seed, sum.limb[i]);
        t2.limb[i] = VPERMV(pair_seed, diff.limb[i]);
        Ppm.limb[i] = VMBLEND(0x33, t1.limb[i], t2.limb[i]);
    }
    fp2_sqr_4x2x1w(&Ls, &Ppm);                      // Ls = V((a+b)^2, (a-b)^2, ...) [2p]

    // Upm = V(A+B, A-B, C+D, C-D)
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, U.limb[i]);
    }
    fp2_add_4x2x1w_raw(&sum, &U, &pair);      // sum/diff [8p], consumed directly by sqr
    fp2_sub_4x2x1w_add4p(&diff, &U, &pair);
    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.limb[i] = VPERMV(pair_seed, sum.limb[i]);
        t2.limb[i] = VPERMV(pair_seed, diff.limb[i]);
        Upm.limb[i] = VMBLEND(0x33, t1.limb[i], t2.limb[i]);
    }
    fp2_sqr_4x2x1w(&Hs, &Upm);                      // Hs = V((A+B)^2, (A-B)^2, ...) [2p]

    // null_products = V(cd4, cd4, ab4, ab4) * V(b, a, d, c)
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, Ls.limb[i]);
    }
    fp2_sub_4x2x1w(&diff, &Ls, &pair);
    for (int i = 0; i < FP51_LIMBS; i++) {
        seed.limb[i] = VPERMV(cd_ab_seed, diff.limb[i]);
        third.limb[i] = VPERMV(ab_cd_pair, A->limb[i]);
    }
    fp2_mul_4x2x1w(null_products, &seed, &third);   // null_products [2p]

    // dual_products = V(CD4, CD4, AB4, AB4) * V(B, A, D, C)
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, Hs.limb[i]);
    }
    fp2_sub_4x2x1w(&diff, &Hs, &pair);
    for (int i = 0; i < FP51_LIMBS; i++) {
        seed.limb[i] = VPERMV(cd_ab_seed, diff.limb[i]);
        third.limb[i] = VPERMV(ab_cd_pair, U.limb[i]);
    }
    fp2_mul_4x2x1w(dual_products, &seed, &third);   // dual_products [2p]
}

// INPUT  A             : V(a, b, c, d)
// OUTPUT null_products : V(bcd, acd, abd, abc)
// OUTPUT dual_products : V(BCD, ACD, ABD, ABC)
void
theta_precomp_1x4x2x1w_3m1s(fp8_51 *null_products, fp8_51 *dual_products, const fp8_51 *A)
{
    fp8_51 Q, U, t1, t2;
    fp8_51 seed_l, seed_r, seed, third;
    const __m512i ab_cd_pair = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i pair_seed = VSET(7, 6, 7, 6, 3, 2, 3, 2);
    const __m512i cross_seed = VSET(3, 2, 1, 0, 7, 6, 5, 4);
    const __m512i u_seed = VSET(7, 6, 5, 4, 7, 6, 5, 4);
    const __m512i ca_CA = VSET(3, 2, 7, 6, 3, 2, 7, 6);
    const __m512i db_DB = VSET(1, 0, 5, 4, 1, 0, 5, 4);
    const __m512i cd_ab = VSET(7, 6, 7, 6, 5, 4, 5, 4);
    const __m512i CD_AB = VSET(3, 2, 3, 2, 1, 0, 1, 0);

    fp2_sqr_4x2x1w(&Q, A);                         // Q = V(a^2, b^2, c^2, d^2) [2p]

    // U = H4(Q): carry/borrow chains stay in the pre-selection lane order.
    __m512i c0 = VZERO, k0 = VZERO, b0 = VZERO;
    __m512i c1 = VZERO, k1 = VZERO, b1 = VZERO;
    const __m512i mask = FP51_VEC_MASK;
    for (int i = 0; i < FP51_LIMBS; i++) {
        const __m512i q = Q.limb[i];
        __m512i pair = VPERMV(ab_cd_pair, q), u, sum, diff, h, cross;

        u = VADD(VADD(q, pair), c0);                 // pair sum [4p]
        c0 = VSHR(u, FP51_RADIX); sum = VAND(u, mask);
        u = VADD(VADD(q, VSET1(P51_X2[i])), k0);
        k0 = VSHR(u, FP51_RADIX); u = VAND(u, mask);
        u = VSUB(VSUB(u, pair), b0);
        b0 = VSHR(u, 63); diff = VAND(u, mask);
        h = VMBLEND(0x33, VPERMV(pair_seed, sum), VPERMV(pair_seed, diff));
        cross = VPERMV(cross_seed, h);

        u = VADD(VADD(h, cross), c1);                // U layer [8p]
        c1 = VSHR(u, FP51_RADIX); sum = VAND(u, mask);
        u = VADD(VADD(h, VSET1(P51_X4[i])), k1);
        k1 = VSHR(u, FP51_RADIX); u = VAND(u, mask);
        u = VSUB(VSUB(u, cross), b1);
        b1 = VSHR(u, 63); diff = VAND(u, mask);
        U.limb[i] = VMBLEND(0x0f, VPERMV(u_seed, sum), VPERMV(u_seed, diff));
    }
    fp8_cond_sub_4p(&U, &U); // < 8p -> < 4p

    // seed = M4(V(c, a, C, A), V(d, b, D, B)) = V(cd, ab, CD, AB).
    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.limb[i] = VPERMV(ca_CA, A->limb[i]);
        t2.limb[i] = VPERMV(ca_CA, U.limb[i]);
        seed_l.limb[i] = VMBLEND(0x0f, t1.limb[i], t2.limb[i]);
        t1.limb[i] = VPERMV(db_DB, A->limb[i]);
        t2.limb[i] = VPERMV(db_DB, U.limb[i]);
        seed_r.limb[i] = VMBLEND(0x0f, t1.limb[i], t2.limb[i]);
    }
    fp2_mul_4x2x1w(&seed, &seed_l, &seed_r);        // seed [2p]

    // null_products = M4(V(cd, cd, ab, ab), V(b, a, d, c)).
    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.limb[i] = VPERMV(cd_ab, seed.limb[i]);
        third.limb[i] = VPERMV(ab_cd_pair, A->limb[i]);
    }
    fp2_mul_4x2x1w(null_products, &t1, &third);     // null_products [2p]

    // dual_products = M4(V(CD, CD, AB, AB), V(B, A, D, C)).
    for (int i = 0; i < FP51_LIMBS; i++) {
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
theta_codomain_8torsion_1x8x1x1w(theta_point_2x51_t *out,
                                 const theta_point_2x51_t *T,
                                 const vfp2_t *domain_dual_products,
                                 int bool1,
                                 int bool2)
{
    theta_point_2x51_t Twork_storage, U, V;
    const theta_point_2x51_t *Twork = T;
    vfp2_t A, B, K, L, M;
    const __m512i idxA = VSET(7, 6, 7, 6, 1, 0, 6, 7);
    const __m512i idxB = VSET(2, 3, 2, 3, 0, 1, 3, 2);
    const __m512i idxK = VSET(3, 2, 1, 0, 6, 7, 0, 1);

    if (bool1) {
        theta_lazy_hadamard_2x(&Twork_storage, T);    // Twork = H(T1) | H(T2), <8p, accepted directly by sqr
        Twork = &Twork_storage;
    }

    fp2_sqr_8x1x1w(&U.c, &Twork->c);                  // U = S(Twork)
    theta_lazy_hadamard_2x(&V, &U);                   // V = H(S(T1)) | H(S(T2)), reduced before mul
    theta_reduce_8x1x1w_lt8p_to_lt4p(&V.c);
#ifndef NDEBUG
    assert(!splittingdection(&V));
#endif

    for (int i = 0; i < FP51_LIMBS; i++) {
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

        for (int i = 0; i < FP51_LIMBS; i++) {
            // B0 = B.x | B.y | B.z | B.t | B.x | B.y | B.z | B.t
            B0.re.limb[i] = VPERMV(high_to_low, M.re.limb[i]);
            B0.im.limb[i] = VPERMV(high_to_low, M.im.limb[i]);
            // D = YZT0 | XZT0 | XYT0 | XYZ0 | YZT0 | XZT0 | XYT0 | XYZ0
            D.re.limb[i] = VPERMV(high_to_low, domain_dual_products->re.limb[i]);
            D.im.limb[i] = VPERMV(high_to_low, domain_dual_products->im.limb[i]);
        }
        fp2_mul_8x1x1w(&cached, &B0, &D);             // cached = B * domain dual products
        for (int i = 0; i < FP51_LIMBS; i++) {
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
generic_codomain_8torsion1x4x2x1w(theta_point_2x51_t *out,
                                     const theta_point_2x51_t *T,
                                     const vfp2_t *domain_dual_products,
                                     int bool1,
                                     int bool2,
                                     theta_point_2x51_t *I2,
                                     fp8_51 *A4)
{
    theta_point_2x51_t Twork_storage, U, V;
    const theta_point_2x51_t *Twork = T;
    fp8_51 t1, t2, t3, t4, t5, t6;
    vfp2_t M;
    const __m512i ab_cd_pair = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i pair_seed = VSET(7, 6, 7, 6, 3, 2, 3, 2);
    const __m512i cross_seed = VSET(3, 2, 1, 0, 7, 6, 5, 4);
    const __m512i u_seed = VSET(7, 6, 5, 4, 7, 6, 5, 4);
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
        theta_lazy_hadamard_2x(&Twork_storage, T);    // Twork = H(T1) | H(T2), <8p, accepted directly by sqr
        Twork = &Twork_storage;
    }

    fp2_sqr_8x1x1w(&U.c, &Twork->c);                  // U = S(Twork)
    theta_lazy_hadamard_2x(&V, &U);                   // V = H(S(T1)) | H(S(T2)), reduced before mul
    theta_reduce_8x1x1w_lt8p_to_lt4p(&V.c);
#ifndef NDEBUG
    assert(!splittingdection(&V));
#endif

    for (int i = 0; i < FP51_LIMBS; i++) {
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

    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.limb[i] = VPERMV(seed_b_l, t3.limb[i]);    // t1 = V(r1s2, r2s1, r1s2, r2s1)
        // t2 = V(s1, s2, s3, s4) in 4x2x1w layout.
        t4.limb[i] = VPERMV(b_r_re, V.c.re.limb[i]);
        t5.limb[i] = VPERMV(b_r_re, V.c.im.limb[i]);
        t2.limb[i] = VMBLEND(0xaa, t4.limb[i], t5.limb[i]);
    }
    fp2_mul_4x2x1w(&t4, &t1, &t2);                    // t4 = V(B.x, B.y, B.z, B.t)

    if (!bool1 && domain_dual_products != 0) {
        for (int i = 0; i < FP51_LIMBS; i++) {
            t1.limb[i] = t4.limb[i];                  // t1 = V(B.x, B.y, B.z, B.t)
            // t2 = V(A->YZT0, A->XZT0, A->XYT0, A->XYZ0) in 4x2x1w layout.
            t5.limb[i] = VPERMV(d_idx, domain_dual_products->re.limb[i]);
            t6.limb[i] = VPERMV(d_idx, domain_dual_products->im.limb[i]);
            t2.limb[i] = VMBLEND(0xaa, t5.limb[i], t6.limb[i]);
        }
    } else {
        for (int i = 0; i < FP51_LIMBS; i++) {
            t1.limb[i] = VPERMV(seed_i_l, t3.limb[i]); // t1 = V(s3s4, s3s4, r2s1, r1s2)
            // t2 = V(r2, r1, s4, s3) in 4x2x1w layout.
            t5.limb[i] = VPERMV(i_r_re, V.c.re.limb[i]);
            t6.limb[i] = VPERMV(i_r_re, V.c.im.limb[i]);
            t2.limb[i] = VMBLEND(0xaa, t5.limb[i], t6.limb[i]);
        }
    }
    fp2_mul_4x2x1w(&t5, &t1, &t2);                    // t5 = V(I.x, I.y, I.z, I.t), direct or cached

    for (int i = 0; i < FP51_LIMBS; i++) {
        t2.limb[i] = VPERMV(c_re, t5.limb[i]);
        if (I2 != 0) {
            I2->c.re.limb[i] = t2.limb[i];
        }
        if (out != 0) {
            t1.limb[i] = VPERMV(c_re, t4.limb[i]);
            M.re.limb[i] = VMBLEND(0x0f, t1.limb[i], t2.limb[i]);
        }
        t2.limb[i] = VPERMV(c_im, t5.limb[i]);
        if (I2 != 0) {
            I2->c.im.limb[i] = t2.limb[i];
        }
        if (out != 0) {
            t1.limb[i] = VPERMV(c_im, t4.limb[i]);
            M.im.limb[i] = VMBLEND(0x0f, t1.limb[i], t2.limb[i]);
        }
    }

    if (A4 != 0) {
        // A4 = H4(V(B.x, B.y, B.z, B.t)) in 4x2x1w layout.
        for (int i = 0; i < FP51_LIMBS; i++) {
            t1.limb[i] = VPERMV(ab_cd_pair, t4.limb[i]);
        }
        fp2_add_4x2x1w_raw(&t2, &t4, &t1);
        fp2_sub_4x2x1w_add2p(&t3, &t4, &t1);
        for (int i = 0; i < FP51_LIMBS; i++) {
            t1.limb[i] = VPERMV(pair_seed, t2.limb[i]);
            t6.limb[i] = VPERMV(pair_seed, t3.limb[i]);
            t2.limb[i] = VMBLEND(0x33, t1.limb[i], t6.limb[i]);
            t3.limb[i] = VPERMV(cross_seed, t2.limb[i]);
        }
        fp2_add_4x2x1w_raw(&t1, &t2, &t3);
        fp2_sub_4x2x1w_add4p(&t3, &t2, &t3);
        for (int i = 0; i < FP51_LIMBS; i++) {
            t2.limb[i] = VPERMV(u_seed, t1.limb[i]);
            t6.limb[i] = VPERMV(u_seed, t3.limb[i]);
            A4->limb[i] = VMBLEND(0x0f, t2.limb[i], t6.limb[i]);
        }
    }

    if (out != 0) {
        if (bool2) {
            theta_lazy_hadamard_high_8x1x1w(&out->c, &M); // out = H(B) [4p] | I
        } else {
            out->c = M;                                   // out = B | I
        }
    }
}

// INPUT  P : < x0 | y0 | z0 | t0 | x1 | y1 | z1 | t1 >
// INPUT  A.dual_products :
//   < YZT0_0 | XZT0_0 | XYT0_0 | XYZ0_0 | YZT0_1 | XZT0_1 | XYT0_1 | XYZ0_1 >
// INPUT  A.null_products :
//   < yzt0_0 | xzt0_0 | xyt0_0 | xyz0_0 | yzt0_1 | xzt0_1 | xyt0_1 | xyz0_1 >
// OUTPUT out : < [2]x0 | [2]y0 | [2]z0 | [2]t0 | [2]x1 | [2]y1 | [2]z1 | [2]t1 >
void
theta_dbl_2x(theta_point_2x51_t *out,
             const theta_point_2x51_t *P,
             const vfp2_t *dual_products,
             const vfp2_t *null_products)
{
    theta_point_2x51_t t1, t2;

    fp2_sqr_8x1x1w(&t1.c, &P->c);                         // t1 = S(P)
    theta_lazy_hadamard_2x(&t1, &t1);                      // t1 = H(S(P)), <8p, accepted directly by sqr
    fp2_sqr_8x1x1w(&t1.c, &t1.c);                          // t1 = S(H(S(P)))
    fp2_mul_8x1x1w(&t1.c, &t1.c, dual_products);           // t1 *= YZT0|XZT0|XYT0|XYZ0
    theta_lazy_hadamard_2x(&t2, &t1);                      // t2 = H(t1), reduced before mul
    theta_reduce_8x1x1w_lt8p_to_lt4p(&t2.c);
    fp2_mul_8x1x1w(&out->c, &t2.c, null_products);         // out *= yzt0|xzt0|xyt0|xyz0
}

void
generic_eval_2x(theta_point_2x51_t *out,
                      const theta_point_2x51_t *P,
                      const theta_point_2x51_t *I)
{
    theta_point_2x51_t Iwork = *I;
    theta_reduce_8x1x1w_lt8p_to_lt4p(&Iwork.c);
    // S(P), H, multiply by the prepared I, then H.
    theta_point_2x51_t t;

    fp2_sqr_8x1x1w(&t.c, &P->c);        // S(P)
    theta_lazy_hadamard_2x(&t, &t);      // H(S(P))
    theta_reduce_8x1x1w_lt8p_to_lt4p(&t.c);
    fp2_mul_8x1x1w(&t.c, &t.c, &Iwork.c);  // H(S(P)) * I
    theta_lazy_hadamard_2x(out, &t);     // H(H(S(P))*I)
}

void
generic_eval_2x_no_h(theta_point_2x51_t *out,
                           const theta_point_2x51_t *P,
                           const theta_point_2x51_t *I)
{
    theta_point_2x51_t Iwork = *I;
    theta_reduce_8x1x1w_lt8p_to_lt4p(&Iwork.c);
    // S(P), H, multiply by the prepared I (no final H).
    theta_point_2x51_t t;

    fp2_sqr_8x1x1w(&t.c, &P->c);        // S(P)
    theta_lazy_hadamard_2x(&t, &t);      // H(S(P))
    theta_reduce_8x1x1w_lt8p_to_lt4p(&t.c);
    fp2_mul_8x1x1w(&t.c, &t.c, &Iwork.c);  // H(S(P)) * I
    *out = t;
}

void
generic_eval_4x(vfp2_t out[THETA_POINT_4X_WORDS],
                      const vfp2_t P[THETA_POINT_4X_WORDS],
                      const vfp2_t I[THETA_POINT_4X_WORDS])
{
    vfp2_t Iwork[THETA_POINT_4X_WORDS];
    for (int coord = 0; coord < THETA_POINT_4X_WORDS; coord++) {
        Iwork[coord] = I[coord];
        theta_reduce_8x1x1w_lt8p_to_lt4p(&Iwork[coord]);
    }
    // S(P), H, multiply by the prepared I, then H.
    vfp2_t t[THETA_POINT_4X_WORDS];

    fp2_sqr_8x1x1w(&t[THETA_4X_XY], &P[THETA_4X_XY]); // S(P.xy)
    fp2_sqr_8x1x1w(&t[THETA_4X_ZT], &P[THETA_4X_ZT]); // S(P.zt)
    theta_lazy_hadamard_4x(t, t);                           // H(S(P))
    theta_reduce_8x1x1w_lt8p_to_lt4p(&t[THETA_4X_XY]);
    theta_reduce_8x1x1w_lt8p_to_lt4p(&t[THETA_4X_ZT]);
    fp2_mul_8x1x1w(&t[THETA_4X_XY], &t[THETA_4X_XY], &Iwork[THETA_4X_XY]);
    fp2_mul_8x1x1w(&t[THETA_4X_ZT], &t[THETA_4X_ZT], &Iwork[THETA_4X_ZT]);
    theta_lazy_hadamard_4x(out, t);                          // H(H(S(P))*I)
}

void
generic_eval_4x_no_h(vfp2_t out[THETA_POINT_4X_WORDS],
                           const vfp2_t P[THETA_POINT_4X_WORDS],
                           const vfp2_t I[THETA_POINT_4X_WORDS])
{
    vfp2_t Iwork[THETA_POINT_4X_WORDS];
    for (int coord = 0; coord < THETA_POINT_4X_WORDS; coord++) {
        Iwork[coord] = I[coord];
        theta_reduce_8x1x1w_lt8p_to_lt4p(&Iwork[coord]);
    }
    // S(P), H, multiply by the prepared I (no final H).

    fp2_sqr_8x1x1w(&out[THETA_4X_XY], &P[THETA_4X_XY]); // S(P.xy)
    fp2_sqr_8x1x1w(&out[THETA_4X_ZT], &P[THETA_4X_ZT]); // S(P.zt)
    theta_lazy_hadamard_4x(out, out);                         // H(S(P))
    theta_reduce_8x1x1w_lt8p_to_lt4p(&out[THETA_4X_XY]);
    theta_reduce_8x1x1w_lt8p_to_lt4p(&out[THETA_4X_ZT]);
    fp2_mul_8x1x1w(&out[THETA_4X_XY], &out[THETA_4X_XY], &Iwork[THETA_4X_XY]);
    fp2_mul_8x1x1w(&out[THETA_4X_ZT], &out[THETA_4X_ZT], &Iwork[THETA_4X_ZT]);
}

void
generic_eval_8x(vfp2_t out[THETA_COORDS],
                      const vfp2_t P[THETA_COORDS],
                      const vfp2_t I[THETA_COORDS])
{
    vfp2_t Iwork[THETA_COORDS];
    for (int coord = 0; coord < THETA_COORDS; coord++) {
        Iwork[coord] = I[coord];
        theta_reduce_8x1x1w_lt8p_to_lt4p(&Iwork[coord]);
    }
    // S(P), H, multiply by the prepared I, then H.
    vfp2_t t[THETA_COORDS];

    fp2_sqr_8x1x1w(&t[THETA_COORD_X], &P[THETA_COORD_X]); // S(P.x)
    fp2_sqr_8x1x1w(&t[THETA_COORD_Y], &P[THETA_COORD_Y]); // S(P.y)
    fp2_sqr_8x1x1w(&t[THETA_COORD_Z], &P[THETA_COORD_Z]); // S(P.z)
    fp2_sqr_8x1x1w(&t[THETA_COORD_T], &P[THETA_COORD_T]); // S(P.t)
    theta_lazy_hadamard_8x(t, t);                               // H(S(P))
    theta_reduce_8x1x1w_lt8p_to_lt4p(&t[THETA_COORD_X]);
    theta_reduce_8x1x1w_lt8p_to_lt4p(&t[THETA_COORD_Y]);
    theta_reduce_8x1x1w_lt8p_to_lt4p(&t[THETA_COORD_Z]);
    theta_reduce_8x1x1w_lt8p_to_lt4p(&t[THETA_COORD_T]);
    fp2_mul_8x1x1w(&t[THETA_COORD_X], &t[THETA_COORD_X], &Iwork[THETA_COORD_X]);
    fp2_mul_8x1x1w(&t[THETA_COORD_Y], &t[THETA_COORD_Y], &Iwork[THETA_COORD_Y]);
    fp2_mul_8x1x1w(&t[THETA_COORD_Z], &t[THETA_COORD_Z], &Iwork[THETA_COORD_Z]);
    fp2_mul_8x1x1w(&t[THETA_COORD_T], &t[THETA_COORD_T], &Iwork[THETA_COORD_T]);
    theta_lazy_hadamard_8x(out, t);                              // H(H(S(P))*I)
}

static void
theta_pack_4x_from_2x_slots(vfp2_t out[THETA_POINT_4X_WORDS],
                            const theta_point_2x51_t *P0,
                            const theta_point_2x51_t *P1)
{
    const __m512i xy_lo_idx = VSET(7, 6, 3, 2, 0, 0, 0, 0);
    const __m512i xy_hi_idx = VSET(0, 0, 0, 0, 7, 6, 3, 2);
    const __m512i zt_lo_idx = VSET(5, 4, 1, 0, 0, 0, 0, 0);
    const __m512i zt_hi_idx = VSET(0, 0, 0, 0, 5, 4, 1, 0);

    for (int i = 0; i < FP51_LIMBS; i++) {
        __m512i xy_lo = VPERMV(xy_lo_idx, P0->c.re.limb[i]);
        __m512i xy_hi = VPERMV(xy_hi_idx, P1->c.re.limb[i]);
        __m512i zt_lo = VPERMV(zt_lo_idx, P0->c.re.limb[i]);
        __m512i zt_hi = VPERMV(zt_hi_idx, P1->c.re.limb[i]);

        out[THETA_4X_XY].re.limb[i] = VMBLEND(0x0f, xy_lo, xy_hi);
        out[THETA_4X_ZT].re.limb[i] = VMBLEND(0x0f, zt_lo, zt_hi);
        xy_lo = VPERMV(xy_lo_idx, P0->c.im.limb[i]);
        xy_hi = VPERMV(xy_hi_idx, P1->c.im.limb[i]);
        zt_lo = VPERMV(zt_lo_idx, P0->c.im.limb[i]);
        zt_hi = VPERMV(zt_hi_idx, P1->c.im.limb[i]);
        out[THETA_4X_XY].im.limb[i] = VMBLEND(0x0f, xy_lo, xy_hi);
        out[THETA_4X_ZT].im.limb[i] = VMBLEND(0x0f, zt_lo, zt_hi);
    }
}

static void
theta_pack_8x_coord_from_2x_slots(vfp2_t *out,
                                  const theta_point_2x51_t *P0,
                                  const theta_point_2x51_t *P1,
                                  const theta_point_2x51_t *P2,
                                  const theta_point_2x51_t *P3,
                                  int ch0,
                                  int ch1)
{
    const __m512i p0_idx = VSET(ch0, ch1, 0, 0, 0, 0, 0, 0);
    const __m512i p1_idx = VSET(0, 0, ch0, ch1, 0, 0, 0, 0);
    const __m512i p2_idx = VSET(0, 0, 0, 0, ch0, ch1, 0, 0);
    const __m512i p3_idx = VSET(0, 0, 0, 0, 0, 0, ch0, ch1);

    for (int i = 0; i < FP51_LIMBS; i++) {
        __m512i hi0 = VPERMV(p0_idx, P0->c.re.limb[i]);
        __m512i hi1 = VPERMV(p1_idx, P1->c.re.limb[i]);
        __m512i lo0 = VPERMV(p2_idx, P2->c.re.limb[i]);
        __m512i lo1 = VPERMV(p3_idx, P3->c.re.limb[i]);
        __m512i hi = VMBLEND(0x30, hi0, hi1);
        __m512i lo = VMBLEND(0x03, lo0, lo1);

        out->re.limb[i] = VMBLEND(0x0f, hi, lo);
        hi0 = VPERMV(p0_idx, P0->c.im.limb[i]);
        hi1 = VPERMV(p1_idx, P1->c.im.limb[i]);
        lo0 = VPERMV(p2_idx, P2->c.im.limb[i]);
        lo1 = VPERMV(p3_idx, P3->c.im.limb[i]);
        hi = VMBLEND(0x30, hi0, hi1);
        lo = VMBLEND(0x03, lo0, lo1);
        out->im.limb[i] = VMBLEND(0x0f, hi, lo);
    }
}

static void
theta_pack_8x_from_2x_slots(vfp2_t out[THETA_COORDS],
                            const theta_point_2x51_t *P0,
                            const theta_point_2x51_t *P1,
                            const theta_point_2x51_t *P2,
                            const theta_point_2x51_t *P3)
{
    theta_pack_8x_coord_from_2x_slots(&out[THETA_COORD_X], P0, P1, P2, P3, 7, 3);
    theta_pack_8x_coord_from_2x_slots(&out[THETA_COORD_Y], P0, P1, P2, P3, 6, 2);
    theta_pack_8x_coord_from_2x_slots(&out[THETA_COORD_Z], P0, P1, P2, P3, 5, 1);
    theta_pack_8x_coord_from_2x_slots(&out[THETA_COORD_T], P0, P1, P2, P3, 4, 0);
}

void
generic_eval_hp(theta_point_2x51_t slots[],
                size_t point_count,
                const theta_point_2x51_t *I)
{
    const __m512i xy_scatter_lo_idx = VSET(7, 6, 0, 0, 5, 4, 0, 0);
    const __m512i zt_scatter_lo_idx = VSET(0, 0, 7, 6, 0, 0, 5, 4);
    const __m512i xy_scatter_hi_idx = VSET(3, 2, 0, 0, 1, 0, 0, 0);
    const __m512i zt_scatter_hi_idx = VSET(0, 0, 3, 2, 0, 0, 1, 0);
    const __m512i high_to_both = VSET(7, 6, 5, 4, 7, 6, 5, 4);
    vfp2_t I8_cache[THETA_COORDS], I4_cache[THETA_POINT_4X_WORDS];
    size_t slot = 0;
    const size_t rem = point_count & 7;
    const size_t eight_batches = (point_count / 8) + (rem == 7);
    const size_t tail = (rem == 7) ? 0 : rem;

    if (slots == 0 || I == 0 || point_count == 0) {
        return;
    }

    theta_point_2x51_t Iwork = *I;
    theta_reduce_8x1x1w_lt8p_to_lt4p(&Iwork.c);
    I = &Iwork;

    if ((point_count & 1) != 0) {
        const size_t pad_slot = point_count / 2;

        // Odd tail: duplicate the high point of the last 2x slot into both halves
        // so subsequent 2x/4x/8x kernels can run without scalar special cases.
        for (int i = 0; i < FP51_LIMBS; i++) {
            slots[pad_slot].c.re.limb[i] = VPERMV(high_to_both, slots[pad_slot].c.re.limb[i]);
            slots[pad_slot].c.im.limb[i] = VPERMV(high_to_both, slots[pad_slot].c.im.limb[i]);
        }
    }

    if (eight_batches != 0) {
        theta_pack_8x_from_2x_slots(I8_cache, I, I, I, I);
    }
    if (tail >= 3 && tail <= 6) {
        theta_pack_4x_from_2x_slots(I4_cache, I, I);
    }

    for (size_t batch = 0; batch < eight_batches; batch++) {
        vfp2_t P8[THETA_COORDS], O8[THETA_COORDS];
        const theta_point_2x51_t *P0 = &slots[slot + 0];
        const theta_point_2x51_t *P1 = &slots[slot + 1];
        const theta_point_2x51_t *P2 = &slots[slot + 2];
        const theta_point_2x51_t *P3 = &slots[slot + 3];

        // Gather four theta_point_2x51_t slots into an 8x coordinate view:
        // P8[X/Y/Z/T] lanes 7..0 = point0..point7 for that coordinate.
        theta_pack_8x_from_2x_slots(P8, P0, P1, P2, P3);
        {
            // S(P), H, multiply by the prepared I, then H.
            vfp2_t t[THETA_COORDS];

            fp2_sqr_8x1x1w(&t[THETA_COORD_X], &P8[THETA_COORD_X]); // S(P8.x)
            fp2_sqr_8x1x1w(&t[THETA_COORD_Y], &P8[THETA_COORD_Y]); // S(P8.y)
            fp2_sqr_8x1x1w(&t[THETA_COORD_Z], &P8[THETA_COORD_Z]); // S(P8.z)
            fp2_sqr_8x1x1w(&t[THETA_COORD_T], &P8[THETA_COORD_T]); // S(P8.t)
            theta_lazy_hadamard_8x(t, t);                               // H(S(P8))
            theta_reduce_8x1x1w_lt8p_to_lt4p(&t[THETA_COORD_X]);
            theta_reduce_8x1x1w_lt8p_to_lt4p(&t[THETA_COORD_Y]);
            theta_reduce_8x1x1w_lt8p_to_lt4p(&t[THETA_COORD_Z]);
            theta_reduce_8x1x1w_lt8p_to_lt4p(&t[THETA_COORD_T]);
            fp2_mul_8x1x1w(&t[THETA_COORD_X], &t[THETA_COORD_X], &I8_cache[THETA_COORD_X]);
            fp2_mul_8x1x1w(&t[THETA_COORD_Y], &t[THETA_COORD_Y], &I8_cache[THETA_COORD_Y]);
            fp2_mul_8x1x1w(&t[THETA_COORD_Z], &t[THETA_COORD_Z], &I8_cache[THETA_COORD_Z]);
            fp2_mul_8x1x1w(&t[THETA_COORD_T], &t[THETA_COORD_T], &I8_cache[THETA_COORD_T]);
            theta_lazy_hadamard_8x(O8, t);                              // H(H(S(P8))*I8_cache)
        }
        // Scatter the 8x coordinate view back into the original four 2x slots.
        for (int i = 0; i < FP51_LIMBS; i++) {
            for (int out_slot = 0; out_slot < 4; out_slot++) {
                const int ch0 = 7 - 2 * out_slot;
                const int ch1 = ch0 - 1;
                const __m512i x_idx = VSET(ch0, 0, 0, 0, ch1, 0, 0, 0);
                const __m512i y_idx = VSET(0, ch0, 0, 0, 0, ch1, 0, 0);
                const __m512i z_idx = VSET(0, 0, ch0, 0, 0, 0, ch1, 0);
                const __m512i t_idx = VSET(0, 0, 0, ch0, 0, 0, 0, ch1);
                __m512i v = VPERMV(x_idx, O8[THETA_COORD_X].re.limb[i]);
                __m512i vy = VPERMV(y_idx, O8[THETA_COORD_Y].re.limb[i]);
                __m512i vz = VPERMV(z_idx, O8[THETA_COORD_Z].re.limb[i]);
                __m512i vt = VPERMV(t_idx, O8[THETA_COORD_T].re.limb[i]);

                v = VMBLEND(0x44, v, vy);
                v = VMBLEND(0x22, v, vz);
                v = VMBLEND(0x11, v, vt);
                slots[slot + out_slot].c.re.limb[i] = v;

                v = VPERMV(x_idx, O8[THETA_COORD_X].im.limb[i]);
                vy = VPERMV(y_idx, O8[THETA_COORD_Y].im.limb[i]);
                vz = VPERMV(z_idx, O8[THETA_COORD_Z].im.limb[i]);
                vt = VPERMV(t_idx, O8[THETA_COORD_T].im.limb[i]);
                v = VMBLEND(0x44, v, vy);
                v = VMBLEND(0x22, v, vz);
                v = VMBLEND(0x11, v, vt);
                slots[slot + out_slot].c.im.limb[i] = v;
            }
        }
        slot += 4;
    }

    if (tail >= 3 && tail <= 6) {
        vfp2_t P4[THETA_POINT_4X_WORDS], O4[THETA_POINT_4X_WORDS];
        const theta_point_2x51_t *P0 = &slots[slot + 0];
        const theta_point_2x51_t *P1 = &slots[slot + 1];

        // Tail of 3..6 points uses two 2x slots as a compact 4x XY/ZT view.
        theta_pack_4x_from_2x_slots(P4, P0, P1);
        {
            // S(P), H, multiply by the prepared I, then H.
            vfp2_t t[THETA_POINT_4X_WORDS];

            fp2_sqr_8x1x1w(&t[THETA_4X_XY], &P4[THETA_4X_XY]); // S(P4.xy)
            fp2_sqr_8x1x1w(&t[THETA_4X_ZT], &P4[THETA_4X_ZT]); // S(P4.zt)
            theta_lazy_hadamard_4x(t, t);                           // H(S(P4))
            theta_reduce_8x1x1w_lt8p_to_lt4p(&t[THETA_4X_XY]);
            theta_reduce_8x1x1w_lt8p_to_lt4p(&t[THETA_4X_ZT]);
            fp2_mul_8x1x1w(&t[THETA_4X_XY], &t[THETA_4X_XY], &I4_cache[THETA_4X_XY]);
            fp2_mul_8x1x1w(&t[THETA_4X_ZT], &t[THETA_4X_ZT], &I4_cache[THETA_4X_ZT]);
            theta_lazy_hadamard_4x(O4, t);                          // H(H(S(P4))*I4_cache)
        }
        // Scatter the 4x XY/ZT result back into the two tail slots.
        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i xy_lo = VPERMV(xy_scatter_lo_idx, O4[THETA_4X_XY].re.limb[i]);
            __m512i zt_lo = VPERMV(zt_scatter_lo_idx, O4[THETA_4X_ZT].re.limb[i]);
            __m512i xy_hi = VPERMV(xy_scatter_hi_idx, O4[THETA_4X_XY].re.limb[i]);
            __m512i zt_hi = VPERMV(zt_scatter_hi_idx, O4[THETA_4X_ZT].re.limb[i]);

            slots[slot + 0].c.re.limb[i] = VMBLEND(0x33, xy_lo, zt_lo);
            slots[slot + 1].c.re.limb[i] = VMBLEND(0x33, xy_hi, zt_hi);
            xy_lo = VPERMV(xy_scatter_lo_idx, O4[THETA_4X_XY].im.limb[i]);
            zt_lo = VPERMV(zt_scatter_lo_idx, O4[THETA_4X_ZT].im.limb[i]);
            xy_hi = VPERMV(xy_scatter_hi_idx, O4[THETA_4X_XY].im.limb[i]);
            zt_hi = VPERMV(zt_scatter_hi_idx, O4[THETA_4X_ZT].im.limb[i]);
            slots[slot + 0].c.im.limb[i] = VMBLEND(0x33, xy_lo, zt_lo);
            slots[slot + 1].c.im.limb[i] = VMBLEND(0x33, xy_hi, zt_hi);
        }
        slot += 2;
    }

    if (tail == 1 || tail == 2 || tail == 5 || tail == 6) {
        // Remaining one 2x slot after the 4x tail path.
        {
            // S(P), H, multiply by the prepared I, then H.
            theta_point_2x51_t t;

            fp2_sqr_8x1x1w(&t.c, &slots[slot].c);        // S(&slots[slot])
            theta_lazy_hadamard_2x(&t, &t);      // H(S(&slots[slot]))
            theta_reduce_8x1x1w_lt8p_to_lt4p(&t.c);
            fp2_mul_8x1x1w(&t.c, &t.c, &I->c);  // H(S(&slots[slot])) * I
            theta_lazy_hadamard_2x(&slots[slot], &t);     // H(H(S(&slots[slot]))*I)
        }
    }
}


void
generic_eval_hp_no_h(theta_point_2x51_t slots[],
                     size_t point_count,
                     const theta_point_2x51_t *I)
{
    const __m512i xy_scatter_lo_idx = VSET(7, 6, 0, 0, 5, 4, 0, 0);
    const __m512i zt_scatter_lo_idx = VSET(0, 0, 7, 6, 0, 0, 5, 4);
    const __m512i xy_scatter_hi_idx = VSET(3, 2, 0, 0, 1, 0, 0, 0);
    const __m512i zt_scatter_hi_idx = VSET(0, 0, 3, 2, 0, 0, 1, 0);
    const __m512i high_to_both = VSET(7, 6, 5, 4, 7, 6, 5, 4);
    vfp2_t I4_cache[THETA_POINT_4X_WORDS];
    size_t slot = 0;
    size_t slot_count;

    if (slots == 0 || I == 0 || point_count == 0) {
        return;
    }

    theta_point_2x51_t Iwork = *I;
    theta_reduce_8x1x1w_lt8p_to_lt4p(&Iwork.c);
    I = &Iwork;

    if ((point_count & 1) != 0) {
        const size_t pad_slot = point_count / 2;

        // Odd tail: duplicate the high point of the last 2x slot before packing.
        for (int i = 0; i < FP51_LIMBS; i++) {
            slots[pad_slot].c.re.limb[i] = VPERMV(high_to_both, slots[pad_slot].c.re.limb[i]);
            slots[pad_slot].c.im.limb[i] = VPERMV(high_to_both, slots[pad_slot].c.im.limb[i]);
        }
        point_count++;
    }
    slot_count = point_count / 2;
    if (slot_count > 1) {
        theta_pack_4x_from_2x_slots(I4_cache, I, I);
    }

    while (slot + 1 < slot_count) {
        vfp2_t P4[THETA_POINT_4X_WORDS], O4[THETA_POINT_4X_WORDS];
        const theta_point_2x51_t *P0 = &slots[slot + 0];
        const theta_point_2x51_t *P1 = &slots[slot + 1];

        // Gather two 2x slots into the 4x XY/ZT view; I is broadcast in the same view.
        theta_pack_4x_from_2x_slots(P4, P0, P1);
        {
            // S(P), H, multiply by the prepared I (no final H).

            fp2_sqr_8x1x1w(&O4[THETA_4X_XY], &P4[THETA_4X_XY]); // S(P4.xy)
            fp2_sqr_8x1x1w(&O4[THETA_4X_ZT], &P4[THETA_4X_ZT]); // S(P4.zt)
            theta_lazy_hadamard_4x(O4, O4);                         // H(S(P4))
            theta_reduce_8x1x1w_lt8p_to_lt4p(&O4[THETA_4X_XY]);
            theta_reduce_8x1x1w_lt8p_to_lt4p(&O4[THETA_4X_ZT]);
            fp2_mul_8x1x1w(&O4[THETA_4X_XY], &O4[THETA_4X_XY], &I4_cache[THETA_4X_XY]);
            fp2_mul_8x1x1w(&O4[THETA_4X_ZT], &O4[THETA_4X_ZT], &I4_cache[THETA_4X_ZT]);
        }
        // Scatter the 4x no-H result back into the two source slots.
        for (int i = 0; i < FP51_LIMBS; i++) {
            __m512i xy_lo = VPERMV(xy_scatter_lo_idx, O4[THETA_4X_XY].re.limb[i]);
            __m512i zt_lo = VPERMV(zt_scatter_lo_idx, O4[THETA_4X_ZT].re.limb[i]);
            __m512i xy_hi = VPERMV(xy_scatter_hi_idx, O4[THETA_4X_XY].re.limb[i]);
            __m512i zt_hi = VPERMV(zt_scatter_hi_idx, O4[THETA_4X_ZT].re.limb[i]);

            slots[slot + 0].c.re.limb[i] = VMBLEND(0x33, xy_lo, zt_lo);
            slots[slot + 1].c.re.limb[i] = VMBLEND(0x33, xy_hi, zt_hi);
            xy_lo = VPERMV(xy_scatter_lo_idx, O4[THETA_4X_XY].im.limb[i]);
            zt_lo = VPERMV(zt_scatter_lo_idx, O4[THETA_4X_ZT].im.limb[i]);
            xy_hi = VPERMV(xy_scatter_hi_idx, O4[THETA_4X_XY].im.limb[i]);
            zt_hi = VPERMV(zt_scatter_hi_idx, O4[THETA_4X_ZT].im.limb[i]);
            slots[slot + 0].c.im.limb[i] = VMBLEND(0x33, xy_lo, zt_lo);
            slots[slot + 1].c.im.limb[i] = VMBLEND(0x33, xy_hi, zt_hi);
        }
        slot += 2;
    }

    if (slot < slot_count) {
        // Final single 2x slot, keeping the no-final-H contract.
        {
            // S(P), H, multiply by the prepared I (no final H).
            theta_point_2x51_t t;

            fp2_sqr_8x1x1w(&t.c, &slots[slot].c);        // S(&slots[slot])
            theta_lazy_hadamard_2x(&t, &t);      // H(S(&slots[slot]))
            theta_reduce_8x1x1w_lt8p_to_lt4p(&t.c);
            fp2_mul_8x1x1w(&t.c, &t.c, &I->c);  // H(S(&slots[slot])) * I
            slots[slot] = t;
        }
    }
}
