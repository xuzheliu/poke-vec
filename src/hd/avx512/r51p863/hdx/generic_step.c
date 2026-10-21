#include "hd_opt.h"
#include "fpx.h"

#include <assert.h>

#ifndef NDEBUG
int
splittingdection(const theta_point_2x51_t *HS)
{
    fp8_t re, im;
    __mmask8 re_zero = 0xff;
    __mmask8 im_zero = 0xff;

    // HS has already crossed the backend's existing <4p reduction boundary.
    // Canonicalize all lanes before checking lanes 7, 6, 3, 2, 1, and 0.
    fp_condsub_8x1w(&re, &HS->c.re, P51_X2);
    fp_condsub_8x1w(&re, &re, P51);
    fp_condsub_8x1w(&im, &HS->c.im, P51_X2);
    fp_condsub_8x1w(&im, &im, P51);
    for (int i = 0; i < FP51_LIMBS; i++) {
        re_zero &= VCMPEQM(re.limb[i], VZERO);
        im_zero &= VCMPEQM(im.limb[i], VZERO);
    }
    return ((re_zero & im_zero) & 0xcf) != 0;
}
#endif

// Shared range boundary: the underlying 17-limb reductions are fully unrolled.
// Keeping the real/imaginary pair here avoids repeating that code at every stage.
static void
theta_reduce_8x1x1w_lt8p_to_lt4p(vfp2_t *r)
{
    fp_condsub_8x1w(&r->re, &r->re, P51_X4);
    fp_condsub_8x1w(&r->im, &r->im, P51_X4);
}

static void
theta_lazy_hadamard_4x(vfp2_t r[THETA_POINT_4X_WORDS],
                       const vfp2_t a[THETA_POINT_4X_WORDS])
{
    const __m512i swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i mask = FP51_VEC_MASK;

    // XY/ZT pair layers share a carry across sum/difference lanes.
    // Both cross outputs are needed: [2p] -> [4p] -> [8p].
    for (int part = 0; part < 2; part++) {
        const fp8_t *A = part ? &a[THETA_4X_XY].im : &a[THETA_4X_XY].re;
        const fp8_t *B = part ? &a[THETA_4X_ZT].im : &a[THETA_4X_ZT].re;
        fp8_t *R = part ? &r[THETA_4X_XY].im : &r[THETA_4X_XY].re;
        fp8_t *S = part ? &r[THETA_4X_ZT].im : &r[THETA_4X_ZT].re;
        __m512i c0 = VZERO, c1 = VZERO, c2 = VZERO, k2 = VZERO;

        for (int i = 0; i < FP51_LIMBS; i++) {
            const __m512i a0 = A->limb[i], a1 = B->limb[i];
            const __m512i p2 = VSET1(P51_X2[i]);
            __m512i pair = VPERMV(swap, a0);
            __m512i u = VMSUB(a0, 0x55, p2, a0);
            u = VADD(u, pair);
            u = VADD(u, c0);
            c0 = VSRA(u, FP51_RADIX);
            const __m512i xy = VAND(u, mask);

            pair = VPERMV(swap, a1);
            u = VMSUB(a1, 0x55, p2, a1);
            u = VADD(u, pair);
            u = VADD(u, c1);
            c1 = VSRA(u, FP51_RADIX);
            const __m512i zt = VAND(u, mask);

            u = VADD(VADD(xy, zt), c2);
            c2 = VSHR(u, FP51_RADIX); R->limb[i] = VAND(u, mask);
            u = VADD(VSUB(VADD(xy, VSET1(P51_X4[i])), zt), k2);
            k2 = VSRA(u, FP51_RADIX); S->limb[i] = VAND(u, mask);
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
        const fp8_t *X = part ? &a[THETA_COORD_X].im : &a[THETA_COORD_X].re;
        const fp8_t *Y = part ? &a[THETA_COORD_Y].im : &a[THETA_COORD_Y].re;
        const fp8_t *Z = part ? &a[THETA_COORD_Z].im : &a[THETA_COORD_Z].re;
        const fp8_t *T = part ? &a[THETA_COORD_T].im : &a[THETA_COORD_T].re;
        fp8_t *RX = part ? &r[THETA_COORD_X].im : &r[THETA_COORD_X].re;
        fp8_t *RY = part ? &r[THETA_COORD_Y].im : &r[THETA_COORD_Y].re;
        fp8_t *RZ = part ? &r[THETA_COORD_Z].im : &r[THETA_COORD_Z].re;
        fp8_t *RT = part ? &r[THETA_COORD_T].im : &r[THETA_COORD_T].re;
        __m512i c0 = VZERO, c1 = VZERO, c2 = VZERO, c3 = VZERO;
        __m512i k0 = VZERO, k1 = VZERO, k2 = VZERO, k3 = VZERO;
        __m512i b0 = VZERO, b1 = VZERO, b2 = VZERO;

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

            // One signed carry combines the bias addition and subtraction.
            u = VADD(VSUB(VADD(x, p2), y), k0);
            k0 = VSRA(u, FP51_RADIX); d0 = VAND(u, mask);
            u = VADD(VSUB(VADD(z, p2), t), k1);
            k1 = VSRA(u, FP51_RADIX); d1 = VAND(u, mask);

            u = VADD(VADD(s0, s1), c2);              // X' = s0 + s1
            c2 = VSHR(u, FP51_RADIX); RX->limb[i] = VAND(u, mask);
            u = VADD(VADD(d0, d1), c3);              // Y' = d0 + d1
            c3 = VSHR(u, FP51_RADIX); RY->limb[i] = VAND(u, mask);
            u = VADD(VSUB(VADD(s0, p4), s1), k2);
            k2 = VSRA(u, FP51_RADIX); RZ->limb[i] = VAND(u, mask);
            u = VADD(VSUB(VADD(d0, p4), d1), k3);
            k3 = VSRA(u, FP51_RADIX); RT->limb[i] = VAND(u, mask);
        }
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
    mp2_add_8x1x1w(&sum, P, &pair);       // sum/diff [4p], consumed by sqr
    mp2_subadd2p_8x1x1w(&diff, P, &pair);
    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.re.limb[i] = VPERMV(pair_seed, sum.re.limb[i]);
        t1.im.limb[i] = VPERMV(pair_seed, sum.im.limb[i]);
        t2.re.limb[i] = VPERMV(pair_seed, diff.re.limb[i]);
        t2.im.limb[i] = VPERMV(pair_seed, diff.im.limb[i]);
        x0.re.limb[i] = VMBLEND(0x0f, P->re.limb[i], VMBLEND(0x05, t1.re.limb[i], t2.re.limb[i]));
        x0.im.limb[i] = VMBLEND(0x0f, P->im.limb[i], VMBLEND(0x05, t1.im.limb[i], t2.im.limb[i]));
    }

    fp2_sqr4p_8x1x1w(&y0, &x0);
    /* The following H/add/sub uses components below 2p. */
    fp_condsub_8x1w(&y0.re, &y0.re, P51_X2);
    fp_condsub_8x1w(&y0.im, &y0.im, P51_X2);

    // U = H4(a^2, b^2, c^2, d^2) = A | B | C | D in channels 7..4.
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(ab_cd_pair, y0.re.limb[i]);
        pair.im.limb[i] = VPERMV(ab_cd_pair, y0.im.limb[i]);
    }
    mp2_add_8x1x1w(&sum, &y0, &pair);       // pair layer [4p]
    mp2_subadd2p_8x1x1w(&diff, &y0, &pair);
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
    mp2_add_8x1x1w(&u_sum, &hbase, &cross); // U layer [8p] -> [4p]
    mp2_subadd4p_8x1x1w(&u_diff, &hbase, &cross);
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
    mp2_add_8x1x1w(&sum, &U, &pair);      // sum/diff [8p], consumed directly by sqr
    mp2_subadd4p_8x1x1w(&diff, &U, &pair);
    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.re.limb[i] = VPERMV(pair_seed, sum.re.limb[i]);
        t1.im.limb[i] = VPERMV(pair_seed, sum.im.limb[i]);
        t2.re.limb[i] = VPERMV(pair_seed, diff.re.limb[i]);
        t2.im.limb[i] = VPERMV(pair_seed, diff.im.limb[i]);
        x1.re.limb[i] = VMBLEND(0x55, t1.re.limb[i], t2.re.limb[i]);
        x1.im.limb[i] = VMBLEND(0x55, t1.im.limb[i], t2.im.limb[i]);
    }

    fp2_sqr_8x1x1w(&y1, &x1);
    /* The following H/add/sub uses components below 2p. */
    fp_condsub_8x1w(&y1.re, &y1.re, P51_X4);
    fp_condsub_8x1w(&y1.im, &y1.im, P51_X4);
    fp_condsub_8x1w(&y1.re, &y1.re, P51_X2);
    fp_condsub_8x1w(&y1.im, &y1.im, P51_X2);

    // Seed = CD4 | CD4 | AB4 | AB4 | cd4 | cd4 | ab4 | ab4.
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.re.limb[i] = VPERMV(ab_cd_pair, y0.re.limb[i]);
        pair.im.limb[i] = VPERMV(ab_cd_pair, y0.im.limb[i]);
    }
    mp2_subadd2p_8x1x1w(&diff, &y0, &pair); // [4p], next consumed by mul
    for (int i = 0; i < FP51_LIMBS; i++) {
        seed_null.re.limb[i] = VPERMV(cd_ab_seed, diff.re.limb[i]);
        seed_null.im.limb[i] = VPERMV(cd_ab_seed, diff.im.limb[i]);
        pair.re.limb[i] = VPERMV(ab_cd_pair, y1.re.limb[i]);
        pair.im.limb[i] = VPERMV(ab_cd_pair, y1.im.limb[i]);
    }
    mp2_subadd2p_8x1x1w(&diff, &y1, &pair); // [4p], next consumed by mul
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
    fp_condsub_8x1w(&out->im, &out->im, P51_X2); // Restore the <2p output boundary.
}

// INPUT  A             : V(a, b, c, d)
// OUTPUT null_products : V(4bcd, 4acd, 4abd, 4abc)
// OUTPUT dual_products : V(4BCD, 4ACD, 4ABD, 4ABC)
void
theta_precomp_1x4x2x1w(fp8_t *null_products, fp8_t *dual_products, const fp8_t *A)
{
    fp8_t Q, U, Ppm, Ls, Upm, Hs;
    fp8_t pair, sum, diff, t1, t2, hbase, cross, seed, third;
    const __m512i ab_cd_pair = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i pair_seed = VSET(7, 6, 7, 6, 3, 2, 3, 2);
    const __m512i cross_seed = VSET(3, 2, 1, 0, 7, 6, 5, 4);
    const __m512i cd_ab_seed = VSET(3, 2, 3, 2, 7, 6, 7, 6);
    const __m512i u_seed = VSET(7, 6, 5, 4, 7, 6, 5, 4);

    fp2_sqr2p_4x2x1w(&Q, A);                         // Q = V(a^2, b^2, c^2, d^2) [2p]

    // U = hadamard4(Q), inlined as pair_pm4 followed by the cross-pair layer.
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, Q.limb[i]);
    }
    mp_add8x1w(&sum, &Q, &pair);       // pair layer [4p]
    mp_subadd8x1w(&diff, &Q, &pair, P51_X2);
    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.limb[i] = VPERMV(pair_seed, sum.limb[i]);
        t2.limb[i] = VPERMV(pair_seed, diff.limb[i]);
        hbase.limb[i] = VMBLEND(0x33, t1.limb[i], t2.limb[i]);
        cross.limb[i] = VPERMV(cross_seed, hbase.limb[i]);
    }
    mp_add8x1w(&sum, &hbase, &cross);  // U layer [8p] -> [4p]
    mp_subadd8x1w(&diff, &hbase, &cross, P51_X4);
    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.limb[i] = VPERMV(u_seed, sum.limb[i]);
        t2.limb[i] = VPERMV(u_seed, diff.limb[i]);
        U.limb[i] = VMBLEND(0x0f, t1.limb[i], t2.limb[i]);
    }

    fp_condsub_8x1w(&U, &U, P51_X4); // Preserve the following add4p subtraction bound.

    // Ppm = V(a+b, a-b, c+d, c-d)
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, A->limb[i]);
    }
    mp_add8x1w(&sum, A, &pair);       // sum/diff [4p], consumed by sqr
    mp_subadd8x1w(&diff, A, &pair, P51_X2);
    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.limb[i] = VPERMV(pair_seed, sum.limb[i]);
        t2.limb[i] = VPERMV(pair_seed, diff.limb[i]);
        Ppm.limb[i] = VMBLEND(0x33, t1.limb[i], t2.limb[i]);
    }
    fp2_sqr4p_4x2x1w(&Ls, &Ppm);                      // Ls = V((a+b)^2, (a-b)^2, ...) [2p]
    /* The following H/add/sub uses components below 2p. */
    fp_condsub_8x1w(&Ls, &Ls, P51_X2);

    // Upm = V(A+B, A-B, C+D, C-D)
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, U.limb[i]);
    }
    mp_add8x1w(&sum, &U, &pair);      // sum/diff [8p], consumed directly by sqr
    mp_subadd8x1w(&diff, &U, &pair, P51_X4);
    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.limb[i] = VPERMV(pair_seed, sum.limb[i]);
        t2.limb[i] = VPERMV(pair_seed, diff.limb[i]);
        Upm.limb[i] = VMBLEND(0x33, t1.limb[i], t2.limb[i]);
    }
    fp2_sqr_4x2x1w(&Hs, &Upm);                      // Hs = V((A+B)^2, (A-B)^2, ...) [2p]
    /* The following H/add/sub uses components below 2p. */
    fp_condsub_8x1w(&Hs, &Hs, P51_X4);
    fp_condsub_8x1w(&Hs, &Hs, P51_X2);

    // null_products = V(cd4, cd4, ab4, ab4) * V(b, a, d, c)
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, Ls.limb[i]);
    }
    mp_subadd8x1w(&diff, &Ls, &pair, P51_X2); // [4p], next consumed by mul
    for (int i = 0; i < FP51_LIMBS; i++) {
        seed.limb[i] = VPERMV(cd_ab_seed, diff.limb[i]);
        third.limb[i] = VPERMV(ab_cd_pair, A->limb[i]);
    }
    fp2_mul_4x2x1w(null_products, &seed, &third);   // null_products [2p]

    // dual_products = V(CD4, CD4, AB4, AB4) * V(B, A, D, C)
    for (int i = 0; i < FP51_LIMBS; i++) {
        pair.limb[i] = VPERMV(ab_cd_pair, Hs.limb[i]);
    }
    mp_subadd8x1w(&diff, &Hs, &pair, P51_X2); // [4p], next consumed by mul
    for (int i = 0; i < FP51_LIMBS; i++) {
        seed.limb[i] = VPERMV(cd_ab_seed, diff.limb[i]);
        third.limb[i] = VPERMV(ab_cd_pair, U.limb[i]);
    }
    fp2_mul_4x2x1w(dual_products, &seed, &third);   // dual_products [2p]
    fp_condsub_8x1w(dual_products, dual_products, P51_X2); // Restore the <2p output boundary.
}

// INPUT  A             : V(a, b, c, d)
// OUTPUT null_products : V(bcd, acd, abd, abc)
// OUTPUT dual_products : V(BCD, ACD, ABD, ABC)
void
theta_precomp_1x4x2x1w_3m1s(fp8_t *null_products, fp8_t *dual_products, const fp8_t *A)
{
    fp8_t Q, U, t1, t2;
    fp8_t seed_l, seed_r, seed, third;
    const __m512i ab_cd_pair = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i ca_CA = VSET(3, 2, 7, 6, 3, 2, 7, 6);
    const __m512i db_DB = VSET(1, 0, 5, 4, 1, 0, 5, 4);
    const __m512i cd_ab = VSET(7, 6, 7, 6, 5, 4, 5, 4);
    const __m512i CD_AB = VSET(3, 2, 3, 2, 1, 0, 1, 0);

    fp2_sqr4p_4x2x1w(&Q, A);                         // Q = V(a^2, b^2, c^2, d^2) [2p]
    /* The following H/add/sub uses components below 2p. */
    fp_condsub_8x1w(&Q, &Q, P51_X2);

    theta_hadamard_4x2x1w(&U, &Q);                  // U = H4(Q) [8p]
    fp_condsub_8x1w(&U, &U, P51_X4);                // <8p -> <4p before U*U

    // seed = M4(V(c, a, C, A), V(d, b, D, B)) = V(cd, ab, CD, AB).
    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.limb[i] = VPERMV(ca_CA, A->limb[i]);
        t2.limb[i] = VPERMV(ca_CA, U.limb[i]);
        seed_l.limb[i] = VMBLEND(0x0f, t1.limb[i], t2.limb[i]);
        t1.limb[i] = VPERMV(db_DB, A->limb[i]);
        t2.limb[i] = VPERMV(db_DB, U.limb[i]);
        seed_r.limb[i] = VMBLEND(0x0f, t1.limb[i], t2.limb[i]);
    }
    fp2_mul_4x2x1w(&seed, &seed_l, &seed_r);        // seed re<2p, im<3p; the next 3x4 products return <2p.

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
        theta_hadamard_2x(&Twork_storage.c, &T->c);    // Twork = H(T1) | H(T2), <8p, accepted directly by sqr
        Twork = &Twork_storage;
    }

    fp2_sqr_8x1x1w(&U.c, &Twork->c);                  // U = S(Twork)
    /* The following H/add/sub uses components below 2p. */
    fp_condsub_8x1w(&U.c.re, &U.c.re, P51_X4);
    fp_condsub_8x1w(&U.c.im, &U.c.im, P51_X4);
    fp_condsub_8x1w(&U.c.re, &U.c.re, P51_X2);
    fp_condsub_8x1w(&U.c.im, &U.c.im, P51_X2);
    theta_hadamard_2x(&V.c, &U.c);                   // V = H(S(T1)) | H(S(T2)), reduced before mul
    theta_reduce_8x1x1w_lt8p_to_lt4p(&V.c);
#ifndef NDEBUG
    assert(!splittingdection(&V));
#endif

    if (!bool1 && domain_dual_products != 0) {
        const __m512i idxD = VSET(2, 3, 2, 3, 15, 14, 13, 12);
        const __m512i idxQ = VSET(7, 6, 7, 6, 7, 6, 7, 6);

        // First M8: V * (s2,s1,s2,s1 | D) = (q1,q2,*,* | u), u=s*D.
        for (int i = 0; i < FP51_LIMBS; i++) {
            B.re.limb[i] = _mm512_permutex2var_epi64(V.c.re.limb[i], idxD,
                                                     domain_dual_products->re.limb[i]);
            B.im.limb[i] = _mm512_permutex2var_epi64(V.c.im.limb[i], idxD,
                                                     domain_dual_products->im.limb[i]);
        }
        // V<4p, D<2p: the seed may have im<3p; the next 3x4 product returns <2p.
        fp2_mul_8x1x1w(&L, &V.c, &B);              // q1=r1s2, q2=r2s1; real<2p, imaginary<3p

        // Second M8: duplicate (q1,q2) and join the low halves as s | u.
        for (int i = 0; i < FP51_LIMBS; i++) {
            K.re.limb[i] = _mm512_shuffle_i64x2(L.re.limb[i], V.c.re.limb[i], 0x44);
            K.im.limb[i] = _mm512_shuffle_i64x2(L.im.limb[i], V.c.im.limb[i], 0x44);
            L.re.limb[i] = VPERMV(idxQ, L.re.limb[i]);
            L.im.limb[i] = VPERMV(idxQ, L.im.limb[i]);
        }
    } else {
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
    }
    // L<3p, K<4p (cached low half <2p): AB<=12, output <2p.
    fp2_mul_8x1x1w(&M, &L, &K);                     // B | I

    if (bool2) {
        vfp2_t h;

        // Apply H4 to B in lanes 7..4; preserve I in lanes 3..0.
        theta_hadamard_2x(&h, &M);
        for (int i = 0; i < FP51_LIMBS; i++) {
            out->c.re.limb[i] = VMBLEND(0xf0, M.re.limb[i], h.re.limb[i]);
            out->c.im.limb[i] = VMBLEND(0xf0, M.im.limb[i], h.im.limb[i]);
        }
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
                                     fp8_t *A4)
{
    theta_point_2x51_t Twork_storage, U, V;
    const theta_point_2x51_t *Twork = T;
    fp8_t t1, t2, t3, t4, t5;
    vfp2_t M;
    const __m512i seed_l = VSET(15, 7, 14, 6, 9, 1, 8, 0);
    const __m512i seed_r = VSET(10, 2, 11, 3, 8, 0, 8, 0);
    const __m512i seed_b_l = VSET(7, 6, 5, 4, 7, 6, 5, 4);
    const __m512i seed_i_l = VSET(3, 2, 3, 2, 5, 4, 7, 6);
    const __m512i b_r = VSET(11, 3, 10, 2, 9, 1, 8, 0);
    const __m512i i_r = VSET(14, 6, 15, 7, 8, 0, 9, 1);
    const __m512i c_re = VSET(6, 4, 2, 0, 6, 4, 2, 0);
    const __m512i c_im = VSET(7, 5, 3, 1, 7, 5, 3, 1);
    const __m512i d_idx = VSET(15, 7, 14, 6, 13, 5, 12, 4);

    if (bool1) {
        theta_hadamard_2x(&Twork_storage.c, &T->c);    // Twork = H(T1) | H(T2), <8p, accepted directly by sqr
        Twork = &Twork_storage;
    }

    fp2_sqr_8x1x1w(&U.c, &Twork->c);                  // U = S(Twork)
    /* The following H/add/sub uses components below 2p. */
    fp_condsub_8x1w(&U.c.re, &U.c.re, P51_X4);
    fp_condsub_8x1w(&U.c.im, &U.c.im, P51_X4);
    fp_condsub_8x1w(&U.c.re, &U.c.re, P51_X2);
    fp_condsub_8x1w(&U.c.im, &U.c.im, P51_X2);
    theta_hadamard_2x(&V.c, &U.c);                   // V = H(S(T1)) | H(S(T2)), reduced before mul
    theta_reduce_8x1x1w_lt8p_to_lt4p(&V.c);
#ifndef NDEBUG
    assert(!splittingdection(&V));
#endif

    for (int i = 0; i < FP51_LIMBS; i++) {
        // t1 = V(r1, r2, s3, s4) in 4x2x1w layout.
        t1.limb[i] = _mm512_permutex2var_epi64(V.c.re.limb[i], seed_l,
                                               V.c.im.limb[i]);
        // t2 = V(s2, s1, s4, s4) in 4x2x1w layout.
        t2.limb[i] = _mm512_permutex2var_epi64(V.c.re.limb[i], seed_r,
                                               V.c.im.limb[i]);
    }
    fp2_mul_4x2x1w(&t3, &t1, &t2);                    // seed <3p; both following 3x4 products return <2p.

    for (int i = 0; i < FP51_LIMBS; i++) {
        t1.limb[i] = VPERMV(seed_b_l, t3.limb[i]);    // t1 = V(r1s2, r2s1, r1s2, r2s1)
        // t2 = V(s1, s2, s3, s4) in 4x2x1w layout.
        t2.limb[i] = _mm512_permutex2var_epi64(V.c.re.limb[i], b_r,
                                               V.c.im.limb[i]);
    }
    fp2_mul_4x2x1w(&t4, &t1, &t2);                    // t4 = V(B.x, B.y, B.z, B.t)

    if (!bool1 && domain_dual_products != 0) {
        for (int i = 0; i < FP51_LIMBS; i++) {
            t1.limb[i] = t4.limb[i];                  // t1 = V(B.x, B.y, B.z, B.t)
            // t2 = V(A->YZT0, A->XZT0, A->XYT0, A->XYZ0) in 4x2x1w layout.
            t2.limb[i] = _mm512_permutex2var_epi64(domain_dual_products->re.limb[i], d_idx,
                                                   domain_dual_products->im.limb[i]);
        }
    } else {
        for (int i = 0; i < FP51_LIMBS; i++) {
            t1.limb[i] = VPERMV(seed_i_l, t3.limb[i]); // t1 = V(s3s4, s3s4, r2s1, r1s2)
            // t2 = V(r2, r1, s4, s3) in 4x2x1w layout.
            t2.limb[i] = _mm512_permutex2var_epi64(V.c.re.limb[i], i_r,
                                                   V.c.im.limb[i]);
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
        theta_hadamard_4x2x1w(A4, &t4);             // A4 = H4(B) [8p]
    }

    if (out != 0) {
        if (bool2) {
            vfp2_t h;

            // Apply H4 to B in lanes 7..4; preserve I in lanes 3..0.
            theta_hadamard_2x(&h, &M);
            for (int i = 0; i < FP51_LIMBS; i++) {
                out->c.re.limb[i] = VMBLEND(0xf0, M.re.limb[i], h.re.limb[i]);
                out->c.im.limb[i] = VMBLEND(0xf0, M.im.limb[i], h.im.limb[i]);
            }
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
    /* The following H/add/sub uses components below 2p. */
    fp_condsub_8x1w(&t1.c.re, &t1.c.re, P51_X4);
    fp_condsub_8x1w(&t1.c.im, &t1.c.im, P51_X4);
    fp_condsub_8x1w(&t1.c.re, &t1.c.re, P51_X2);
    fp_condsub_8x1w(&t1.c.im, &t1.c.im, P51_X2);
    theta_hadamard_2x(&t1.c, &t1.c);                      // t1 = H(S(P)), <8p, accepted directly by sqr
    /* S8 gives re<6.215p, im<5.636p. Multiplication by <2p has
     * imaginary numerator <23.700p^2<pR and returns both parts <2p. */
    fp2_sqr_8x1x1w(&t1.c, &t1.c);                          // t1 = S(H(S(P)))
    fp2_mul_8x1x1w(&t1.c, &t1.c, dual_products);           // t1 *= YZT0|XZT0|XYT0|XYZ0
    theta_hadamard_2x(&t2.c, &t1.c);                      // t2 = H(t1), <8p; null_products <2p
    fp2_mul_8x1x1w(&out->c, &t2.c, null_products);         // out *= yzt0|xzt0|xyt0|xyz0
    fp_condsub_8x1w(&out->c.im, &out->c.im, P51_X2); // Restore the <2p output boundary.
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
    /* The following H/add/sub uses components below 2p. */
    fp_condsub_8x1w(&t.c.re, &t.c.re, P51_X4);
    fp_condsub_8x1w(&t.c.im, &t.c.im, P51_X4);
    fp_condsub_8x1w(&t.c.re, &t.c.re, P51_X2);
    fp_condsub_8x1w(&t.c.im, &t.c.im, P51_X2);
    theta_hadamard_2x(&t.c, &t.c);      // H(S(P))
    theta_reduce_8x1x1w_lt8p_to_lt4p(&t.c);
    fp2_mul_8x1x1w(&t.c, &t.c, &Iwork.c);  // H(S(P)) * I
    fp_condsub_8x1w(&t.c.im, &t.c.im, P51_X2); // H/no-H output requires <2p.
    theta_hadamard_2x(&out->c, &t.c);     // H(H(S(P))*I)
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
    /* The following H/add/sub uses components below 2p. */
    fp_condsub_8x1w(&t.c.re, &t.c.re, P51_X4);
    fp_condsub_8x1w(&t.c.im, &t.c.im, P51_X4);
    fp_condsub_8x1w(&t.c.re, &t.c.re, P51_X2);
    fp_condsub_8x1w(&t.c.im, &t.c.im, P51_X2);
    theta_hadamard_2x(&t.c, &t.c);      // H(S(P))
    theta_reduce_8x1x1w_lt8p_to_lt4p(&t.c);
    fp2_mul_8x1x1w(&t.c, &t.c, &Iwork.c);  // H(S(P)) * I
    fp_condsub_8x1w(&t.c.im, &t.c.im, P51_X2); // H/no-H output requires <2p.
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
    /* The following H/add/sub uses components below 2p. */
    fp_condsub_8x1w(&t[THETA_4X_XY].re, &t[THETA_4X_XY].re, P51_X4);
    fp_condsub_8x1w(&t[THETA_4X_XY].im, &t[THETA_4X_XY].im, P51_X4);
    fp_condsub_8x1w(&t[THETA_4X_XY].re, &t[THETA_4X_XY].re, P51_X2);
    fp_condsub_8x1w(&t[THETA_4X_XY].im, &t[THETA_4X_XY].im, P51_X2);
    fp2_sqr_8x1x1w(&t[THETA_4X_ZT], &P[THETA_4X_ZT]); // S(P.zt)
    /* The following H/add/sub uses components below 2p. */
    fp_condsub_8x1w(&t[THETA_4X_ZT].re, &t[THETA_4X_ZT].re, P51_X4);
    fp_condsub_8x1w(&t[THETA_4X_ZT].im, &t[THETA_4X_ZT].im, P51_X4);
    fp_condsub_8x1w(&t[THETA_4X_ZT].re, &t[THETA_4X_ZT].re, P51_X2);
    fp_condsub_8x1w(&t[THETA_4X_ZT].im, &t[THETA_4X_ZT].im, P51_X2);
    theta_lazy_hadamard_4x(t, t);                           // H(S(P))
    theta_reduce_8x1x1w_lt8p_to_lt4p(&t[THETA_4X_XY]);
    theta_reduce_8x1x1w_lt8p_to_lt4p(&t[THETA_4X_ZT]);
    fp2_mul_8x1x1w(&t[THETA_4X_XY], &t[THETA_4X_XY], &Iwork[THETA_4X_XY]);
    fp_condsub_8x1w(&t[THETA_4X_XY].im, &t[THETA_4X_XY].im, P51_X2); // H/no-H output requires <2p.
    fp2_mul_8x1x1w(&t[THETA_4X_ZT], &t[THETA_4X_ZT], &Iwork[THETA_4X_ZT]);
    fp_condsub_8x1w(&t[THETA_4X_ZT].im, &t[THETA_4X_ZT].im, P51_X2); // H/no-H output requires <2p.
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
    /* The following H/add/sub uses components below 2p. */
    fp_condsub_8x1w(&out[THETA_4X_XY].re, &out[THETA_4X_XY].re, P51_X4);
    fp_condsub_8x1w(&out[THETA_4X_XY].im, &out[THETA_4X_XY].im, P51_X4);
    fp_condsub_8x1w(&out[THETA_4X_XY].re, &out[THETA_4X_XY].re, P51_X2);
    fp_condsub_8x1w(&out[THETA_4X_XY].im, &out[THETA_4X_XY].im, P51_X2);
    fp2_sqr_8x1x1w(&out[THETA_4X_ZT], &P[THETA_4X_ZT]); // S(P.zt)
    /* The following H/add/sub uses components below 2p. */
    fp_condsub_8x1w(&out[THETA_4X_ZT].re, &out[THETA_4X_ZT].re, P51_X4);
    fp_condsub_8x1w(&out[THETA_4X_ZT].im, &out[THETA_4X_ZT].im, P51_X4);
    fp_condsub_8x1w(&out[THETA_4X_ZT].re, &out[THETA_4X_ZT].re, P51_X2);
    fp_condsub_8x1w(&out[THETA_4X_ZT].im, &out[THETA_4X_ZT].im, P51_X2);
    theta_lazy_hadamard_4x(out, out);                         // H(S(P))
    theta_reduce_8x1x1w_lt8p_to_lt4p(&out[THETA_4X_XY]);
    theta_reduce_8x1x1w_lt8p_to_lt4p(&out[THETA_4X_ZT]);
    fp2_mul_8x1x1w(&out[THETA_4X_XY], &out[THETA_4X_XY], &Iwork[THETA_4X_XY]);
    fp_condsub_8x1w(&out[THETA_4X_XY].im, &out[THETA_4X_XY].im, P51_X2); // H/no-H output requires <2p.
    fp2_mul_8x1x1w(&out[THETA_4X_ZT], &out[THETA_4X_ZT], &Iwork[THETA_4X_ZT]);
    fp_condsub_8x1w(&out[THETA_4X_ZT].im, &out[THETA_4X_ZT].im, P51_X2); // H/no-H output requires <2p.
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
    /* The following H/add/sub uses components below 2p. */
    fp_condsub_8x1w(&t[THETA_COORD_X].re, &t[THETA_COORD_X].re, P51_X4);
    fp_condsub_8x1w(&t[THETA_COORD_X].im, &t[THETA_COORD_X].im, P51_X4);
    fp_condsub_8x1w(&t[THETA_COORD_X].re, &t[THETA_COORD_X].re, P51_X2);
    fp_condsub_8x1w(&t[THETA_COORD_X].im, &t[THETA_COORD_X].im, P51_X2);
    fp2_sqr_8x1x1w(&t[THETA_COORD_Y], &P[THETA_COORD_Y]); // S(P.y)
    /* The following H/add/sub uses components below 2p. */
    fp_condsub_8x1w(&t[THETA_COORD_Y].re, &t[THETA_COORD_Y].re, P51_X4);
    fp_condsub_8x1w(&t[THETA_COORD_Y].im, &t[THETA_COORD_Y].im, P51_X4);
    fp_condsub_8x1w(&t[THETA_COORD_Y].re, &t[THETA_COORD_Y].re, P51_X2);
    fp_condsub_8x1w(&t[THETA_COORD_Y].im, &t[THETA_COORD_Y].im, P51_X2);
    fp2_sqr_8x1x1w(&t[THETA_COORD_Z], &P[THETA_COORD_Z]); // S(P.z)
    /* The following H/add/sub uses components below 2p. */
    fp_condsub_8x1w(&t[THETA_COORD_Z].re, &t[THETA_COORD_Z].re, P51_X4);
    fp_condsub_8x1w(&t[THETA_COORD_Z].im, &t[THETA_COORD_Z].im, P51_X4);
    fp_condsub_8x1w(&t[THETA_COORD_Z].re, &t[THETA_COORD_Z].re, P51_X2);
    fp_condsub_8x1w(&t[THETA_COORD_Z].im, &t[THETA_COORD_Z].im, P51_X2);
    fp2_sqr_8x1x1w(&t[THETA_COORD_T], &P[THETA_COORD_T]); // S(P.t)
    /* The following H/add/sub uses components below 2p. */
    fp_condsub_8x1w(&t[THETA_COORD_T].re, &t[THETA_COORD_T].re, P51_X4);
    fp_condsub_8x1w(&t[THETA_COORD_T].im, &t[THETA_COORD_T].im, P51_X4);
    fp_condsub_8x1w(&t[THETA_COORD_T].re, &t[THETA_COORD_T].re, P51_X2);
    fp_condsub_8x1w(&t[THETA_COORD_T].im, &t[THETA_COORD_T].im, P51_X2);
    theta_lazy_hadamard_8x(t, t);                               // H(S(P))
    theta_reduce_8x1x1w_lt8p_to_lt4p(&t[THETA_COORD_X]);
    theta_reduce_8x1x1w_lt8p_to_lt4p(&t[THETA_COORD_Y]);
    theta_reduce_8x1x1w_lt8p_to_lt4p(&t[THETA_COORD_Z]);
    theta_reduce_8x1x1w_lt8p_to_lt4p(&t[THETA_COORD_T]);
    fp2_mul_8x1x1w(&t[THETA_COORD_X], &t[THETA_COORD_X], &Iwork[THETA_COORD_X]);
    fp_condsub_8x1w(&t[THETA_COORD_X].im, &t[THETA_COORD_X].im, P51_X2); // H/no-H output requires <2p.
    fp2_mul_8x1x1w(&t[THETA_COORD_Y], &t[THETA_COORD_Y], &Iwork[THETA_COORD_Y]);
    fp_condsub_8x1w(&t[THETA_COORD_Y].im, &t[THETA_COORD_Y].im, P51_X2); // H/no-H output requires <2p.
    fp2_mul_8x1x1w(&t[THETA_COORD_Z], &t[THETA_COORD_Z], &Iwork[THETA_COORD_Z]);
    fp_condsub_8x1w(&t[THETA_COORD_Z].im, &t[THETA_COORD_Z].im, P51_X2); // H/no-H output requires <2p.
    fp2_mul_8x1x1w(&t[THETA_COORD_T], &t[THETA_COORD_T], &Iwork[THETA_COORD_T]);
    fp_condsub_8x1w(&t[THETA_COORD_T].im, &t[THETA_COORD_T].im, P51_X2); // H/no-H output requires <2p.
    theta_lazy_hadamard_8x(out, t);                              // H(H(S(P))*I)
}

static void
theta_pack_4x_from_2x_slots(vfp2_t out[THETA_POINT_4X_WORDS],
                            const theta_point_2x51_t *P0,
                            const theta_point_2x51_t *P1)
{
    const __m512i xy = VSET(7, 6, 3, 2, 15, 14, 11, 10);
    const __m512i zt = VSET(5, 4, 1, 0, 13, 12, 9, 8);

    // P0 supplies the high four lanes, P1 the low four lanes.
    for (int i = 0; i < FP51_LIMBS; i++) {
        out[THETA_4X_XY].re.limb[i] = _mm512_permutex2var_epi64(P0->c.re.limb[i], xy, P1->c.re.limb[i]);
        out[THETA_4X_ZT].re.limb[i] = _mm512_permutex2var_epi64(P0->c.re.limb[i], zt, P1->c.re.limb[i]);
        out[THETA_4X_XY].im.limb[i] = _mm512_permutex2var_epi64(P0->c.im.limb[i], xy, P1->c.im.limb[i]);
        out[THETA_4X_ZT].im.limb[i] = _mm512_permutex2var_epi64(P0->c.im.limb[i], zt, P1->c.im.limb[i]);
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
    const __m512i idx = VSET(ch0, ch1, ch0 + 8, ch1 + 8,
                             ch0, ch1, ch0 + 8, ch1 + 8);

    // Join point pairs from P0/P1 and P2/P3, then select the two halves.
    for (int i = 0; i < FP51_LIMBS; i++) {
        __m512i hi = _mm512_permutex2var_epi64(P0->c.re.limb[i], idx, P1->c.re.limb[i]);
        __m512i lo = _mm512_permutex2var_epi64(P2->c.re.limb[i], idx, P3->c.re.limb[i]);
        out->re.limb[i] = VMBLEND(0x0f, hi, lo);
        hi = _mm512_permutex2var_epi64(P0->c.im.limb[i], idx, P1->c.im.limb[i]);
        lo = _mm512_permutex2var_epi64(P2->c.im.limb[i], idx, P3->c.im.limb[i]);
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
generic_eval_hp_2p(theta_point_2x51_t slots[],
                size_t point_count,
                const theta_point_2x51_t *I)
{
    const __m512i scatter0 = VSET(7, 6, 15, 14, 5, 4, 13, 12);
    const __m512i scatter1 = VSET(3, 2, 11, 10, 1, 0, 9, 8);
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
            /* The following H/add/sub uses components below 2p. */
            fp_condsub_8x1w(&t[THETA_COORD_X].re, &t[THETA_COORD_X].re, P51_X4);
            fp_condsub_8x1w(&t[THETA_COORD_X].im, &t[THETA_COORD_X].im, P51_X4);
            fp_condsub_8x1w(&t[THETA_COORD_X].re, &t[THETA_COORD_X].re, P51_X2);
            fp_condsub_8x1w(&t[THETA_COORD_X].im, &t[THETA_COORD_X].im, P51_X2);
            fp2_sqr_8x1x1w(&t[THETA_COORD_Y], &P8[THETA_COORD_Y]); // S(P8.y)
            /* The following H/add/sub uses components below 2p. */
            fp_condsub_8x1w(&t[THETA_COORD_Y].re, &t[THETA_COORD_Y].re, P51_X4);
            fp_condsub_8x1w(&t[THETA_COORD_Y].im, &t[THETA_COORD_Y].im, P51_X4);
            fp_condsub_8x1w(&t[THETA_COORD_Y].re, &t[THETA_COORD_Y].re, P51_X2);
            fp_condsub_8x1w(&t[THETA_COORD_Y].im, &t[THETA_COORD_Y].im, P51_X2);
            fp2_sqr_8x1x1w(&t[THETA_COORD_Z], &P8[THETA_COORD_Z]); // S(P8.z)
            /* The following H/add/sub uses components below 2p. */
            fp_condsub_8x1w(&t[THETA_COORD_Z].re, &t[THETA_COORD_Z].re, P51_X4);
            fp_condsub_8x1w(&t[THETA_COORD_Z].im, &t[THETA_COORD_Z].im, P51_X4);
            fp_condsub_8x1w(&t[THETA_COORD_Z].re, &t[THETA_COORD_Z].re, P51_X2);
            fp_condsub_8x1w(&t[THETA_COORD_Z].im, &t[THETA_COORD_Z].im, P51_X2);
            fp2_sqr_8x1x1w(&t[THETA_COORD_T], &P8[THETA_COORD_T]); // S(P8.t)
            /* The following H/add/sub uses components below 2p. */
            fp_condsub_8x1w(&t[THETA_COORD_T].re, &t[THETA_COORD_T].re, P51_X4);
            fp_condsub_8x1w(&t[THETA_COORD_T].im, &t[THETA_COORD_T].im, P51_X4);
            fp_condsub_8x1w(&t[THETA_COORD_T].re, &t[THETA_COORD_T].re, P51_X2);
            fp_condsub_8x1w(&t[THETA_COORD_T].im, &t[THETA_COORD_T].im, P51_X2);
            theta_lazy_hadamard_8x(t, t);                               // H(S(P8)) <8p, I <2p
            fp2_mul_8x1x1w(&t[THETA_COORD_X], &t[THETA_COORD_X], &I8_cache[THETA_COORD_X]);
            fp_condsub_8x1w(&t[THETA_COORD_X].im, &t[THETA_COORD_X].im, P51_X2); // H/no-H output requires <2p.
            fp2_mul_8x1x1w(&t[THETA_COORD_Y], &t[THETA_COORD_Y], &I8_cache[THETA_COORD_Y]);
            fp_condsub_8x1w(&t[THETA_COORD_Y].im, &t[THETA_COORD_Y].im, P51_X2); // H/no-H output requires <2p.
            fp2_mul_8x1x1w(&t[THETA_COORD_Z], &t[THETA_COORD_Z], &I8_cache[THETA_COORD_Z]);
            fp_condsub_8x1w(&t[THETA_COORD_Z].im, &t[THETA_COORD_Z].im, P51_X2); // H/no-H output requires <2p.
            fp2_mul_8x1x1w(&t[THETA_COORD_T], &t[THETA_COORD_T], &I8_cache[THETA_COORD_T]);
            fp_condsub_8x1w(&t[THETA_COORD_T].im, &t[THETA_COORD_T].im, P51_X2); // H/no-H output requires <2p.
            theta_lazy_hadamard_8x(O8, t);                              // H(H(S(P8))*I8_cache)
        }
        // Scatter the 8x coordinate view back into the original four 2x slots.
        for (int i = 0; i < FP51_LIMBS; i++) {
            for (int out_slot = 0; out_slot < 4; out_slot++) {
                const int ch0 = 7 - 2 * out_slot;
                const int ch1 = ch0 - 1;
                const __m512i idx = VSET(ch0, ch0 + 8, ch0, ch0 + 8,
                                         ch1, ch1 + 8, ch1, ch1 + 8);
                __m512i xy = _mm512_permutex2var_epi64(O8[THETA_COORD_X].re.limb[i], idx,
                                                       O8[THETA_COORD_Y].re.limb[i]);
                __m512i zt = _mm512_permutex2var_epi64(O8[THETA_COORD_Z].re.limb[i], idx,
                                                       O8[THETA_COORD_T].re.limb[i]);
                slots[slot + out_slot].c.re.limb[i] = VMBLEND(0x33, xy, zt);
                xy = _mm512_permutex2var_epi64(O8[THETA_COORD_X].im.limb[i], idx,
                                               O8[THETA_COORD_Y].im.limb[i]);
                zt = _mm512_permutex2var_epi64(O8[THETA_COORD_Z].im.limb[i], idx,
                                               O8[THETA_COORD_T].im.limb[i]);
                slots[slot + out_slot].c.im.limb[i] = VMBLEND(0x33, xy, zt);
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
            /* The following H/add/sub uses components below 2p. */
            fp_condsub_8x1w(&t[THETA_4X_XY].re, &t[THETA_4X_XY].re, P51_X4);
            fp_condsub_8x1w(&t[THETA_4X_XY].im, &t[THETA_4X_XY].im, P51_X4);
            fp_condsub_8x1w(&t[THETA_4X_XY].re, &t[THETA_4X_XY].re, P51_X2);
            fp_condsub_8x1w(&t[THETA_4X_XY].im, &t[THETA_4X_XY].im, P51_X2);
            fp2_sqr_8x1x1w(&t[THETA_4X_ZT], &P4[THETA_4X_ZT]); // S(P4.zt)
            /* The following H/add/sub uses components below 2p. */
            fp_condsub_8x1w(&t[THETA_4X_ZT].re, &t[THETA_4X_ZT].re, P51_X4);
            fp_condsub_8x1w(&t[THETA_4X_ZT].im, &t[THETA_4X_ZT].im, P51_X4);
            fp_condsub_8x1w(&t[THETA_4X_ZT].re, &t[THETA_4X_ZT].re, P51_X2);
            fp_condsub_8x1w(&t[THETA_4X_ZT].im, &t[THETA_4X_ZT].im, P51_X2);
            theta_lazy_hadamard_4x(t, t);                           // H(S(P4)) <8p, I <2p
            fp2_mul_8x1x1w(&t[THETA_4X_XY], &t[THETA_4X_XY], &I4_cache[THETA_4X_XY]);
            fp_condsub_8x1w(&t[THETA_4X_XY].im, &t[THETA_4X_XY].im, P51_X2); // H/no-H output requires <2p.
            fp2_mul_8x1x1w(&t[THETA_4X_ZT], &t[THETA_4X_ZT], &I4_cache[THETA_4X_ZT]);
            fp_condsub_8x1w(&t[THETA_4X_ZT].im, &t[THETA_4X_ZT].im, P51_X2); // H/no-H output requires <2p.
            theta_lazy_hadamard_4x(O4, t);                          // H(H(S(P4))*I4_cache)
        }
        // Scatter the 4x XY/ZT result back into the two tail slots.
        for (int i = 0; i < FP51_LIMBS; i++) {
            slots[slot + 0].c.re.limb[i] = _mm512_permutex2var_epi64(O4[THETA_4X_XY].re.limb[i], scatter0,
                                                                     O4[THETA_4X_ZT].re.limb[i]);
            slots[slot + 1].c.re.limb[i] = _mm512_permutex2var_epi64(O4[THETA_4X_XY].re.limb[i], scatter1,
                                                                     O4[THETA_4X_ZT].re.limb[i]);
            slots[slot + 0].c.im.limb[i] = _mm512_permutex2var_epi64(O4[THETA_4X_XY].im.limb[i], scatter0,
                                                                     O4[THETA_4X_ZT].im.limb[i]);
            slots[slot + 1].c.im.limb[i] = _mm512_permutex2var_epi64(O4[THETA_4X_XY].im.limb[i], scatter1,
                                                                     O4[THETA_4X_ZT].im.limb[i]);
        }
        slot += 2;
    }

    if (tail == 1 || tail == 2 || tail == 5 || tail == 6) {
        // Remaining one 2x slot after the 4x tail path.
        {
            // S(P), H, multiply by the prepared I, then H.
            theta_point_2x51_t t;

            fp2_sqr_8x1x1w(&t.c, &slots[slot].c);        // S(&slots[slot])
            /* The following H/add/sub uses components below 2p. */
            fp_condsub_8x1w(&t.c.re, &t.c.re, P51_X4);
            fp_condsub_8x1w(&t.c.im, &t.c.im, P51_X4);
            fp_condsub_8x1w(&t.c.re, &t.c.re, P51_X2);
            fp_condsub_8x1w(&t.c.im, &t.c.im, P51_X2);
            theta_hadamard_2x(&t.c, &t.c);      // H(S(&slots[slot])) <8p, I <2p
            fp2_mul_8x1x1w(&t.c, &t.c, &I->c);  // H(S(&slots[slot])) * I
            fp_condsub_8x1w(&t.c.im, &t.c.im, P51_X2); // H/no-H output requires <2p.
            theta_hadamard_2x(&slots[slot].c, &t.c);     // H(H(S(&slots[slot]))*I)
        }
    }
}


void
generic_eval_hp_no_h_2p(theta_point_2x51_t slots[],
                     size_t point_count,
                     const theta_point_2x51_t *I)
{
    const __m512i scatter0 = VSET(7, 6, 15, 14, 5, 4, 13, 12);
    const __m512i scatter1 = VSET(3, 2, 11, 10, 1, 0, 9, 8);
    const __m512i high_to_both = VSET(7, 6, 5, 4, 7, 6, 5, 4);
    vfp2_t I4_cache[THETA_POINT_4X_WORDS];
    size_t slot = 0;
    size_t slot_count;

    if (slots == 0 || I == 0 || point_count == 0) {
        return;
    }

    theta_point_2x51_t Iwork = *I;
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
            /* The following H/add/sub uses components below 2p. */
            fp_condsub_8x1w(&O4[THETA_4X_XY].re, &O4[THETA_4X_XY].re, P51_X4);
            fp_condsub_8x1w(&O4[THETA_4X_XY].im, &O4[THETA_4X_XY].im, P51_X4);
            fp_condsub_8x1w(&O4[THETA_4X_XY].re, &O4[THETA_4X_XY].re, P51_X2);
            fp_condsub_8x1w(&O4[THETA_4X_XY].im, &O4[THETA_4X_XY].im, P51_X2);
            fp2_sqr_8x1x1w(&O4[THETA_4X_ZT], &P4[THETA_4X_ZT]); // S(P4.zt)
            /* The following H/add/sub uses components below 2p. */
            fp_condsub_8x1w(&O4[THETA_4X_ZT].re, &O4[THETA_4X_ZT].re, P51_X4);
            fp_condsub_8x1w(&O4[THETA_4X_ZT].im, &O4[THETA_4X_ZT].im, P51_X4);
            fp_condsub_8x1w(&O4[THETA_4X_ZT].re, &O4[THETA_4X_ZT].re, P51_X2);
            fp_condsub_8x1w(&O4[THETA_4X_ZT].im, &O4[THETA_4X_ZT].im, P51_X2);
            theta_lazy_hadamard_4x(O4, O4);                         // H(S(P4)) <8p, I <2p
            fp2_mul_8x1x1w(&O4[THETA_4X_XY], &O4[THETA_4X_XY], &I4_cache[THETA_4X_XY]);
            fp_condsub_8x1w(&O4[THETA_4X_XY].im, &O4[THETA_4X_XY].im, P51_X2); // H/no-H output requires <2p.
            fp2_mul_8x1x1w(&O4[THETA_4X_ZT], &O4[THETA_4X_ZT], &I4_cache[THETA_4X_ZT]);
            fp_condsub_8x1w(&O4[THETA_4X_ZT].im, &O4[THETA_4X_ZT].im, P51_X2); // H/no-H output requires <2p.
        }
        // Scatter the 4x no-H result back into the two source slots.
        for (int i = 0; i < FP51_LIMBS; i++) {
            slots[slot + 0].c.re.limb[i] = _mm512_permutex2var_epi64(O4[THETA_4X_XY].re.limb[i], scatter0,
                                                                     O4[THETA_4X_ZT].re.limb[i]);
            slots[slot + 1].c.re.limb[i] = _mm512_permutex2var_epi64(O4[THETA_4X_XY].re.limb[i], scatter1,
                                                                     O4[THETA_4X_ZT].re.limb[i]);
            slots[slot + 0].c.im.limb[i] = _mm512_permutex2var_epi64(O4[THETA_4X_XY].im.limb[i], scatter0,
                                                                     O4[THETA_4X_ZT].im.limb[i]);
            slots[slot + 1].c.im.limb[i] = _mm512_permutex2var_epi64(O4[THETA_4X_XY].im.limb[i], scatter1,
                                                                     O4[THETA_4X_ZT].im.limb[i]);
        }
        slot += 2;
    }

    if (slot < slot_count) {
        // Final single 2x slot, keeping the no-final-H contract.
        {
            // S(P), H, multiply by the prepared I (no final H).
            theta_point_2x51_t t;

            fp2_sqr_8x1x1w(&t.c, &slots[slot].c);        // S(&slots[slot])
            /* The following H/add/sub uses components below 2p. */
            fp_condsub_8x1w(&t.c.re, &t.c.re, P51_X4);
            fp_condsub_8x1w(&t.c.im, &t.c.im, P51_X4);
            fp_condsub_8x1w(&t.c.re, &t.c.re, P51_X2);
            fp_condsub_8x1w(&t.c.im, &t.c.im, P51_X2);
            theta_hadamard_2x(&t.c, &t.c);      // H(S(&slots[slot])) <8p, I <2p
            fp2_mul_8x1x1w(&t.c, &t.c, &I->c);  // H(S(&slots[slot])) * I
            fp_condsub_8x1w(&t.c.im, &t.c.im, P51_X2); // H/no-H output requires <2p.
            slots[slot] = t;
        }
    }
}

void
generic_eval_hp(theta_point_2x51_t slots[], size_t point_count,
                     const theta_point_2x51_t *I)
{
    if (slots == 0 || I == 0 || point_count == 0) {
        return;
    }
    theta_point_2x51_t bounded = *I;
    theta_reduce_8x1x1w_lt8p_to_lt4p(&bounded.c);
    fp_condsub_8x1w(&bounded.c.re, &bounded.c.re, P51_X2);
    fp_condsub_8x1w(&bounded.c.im, &bounded.c.im, P51_X2);
    generic_eval_hp_2p(slots, point_count, &bounded);
}

void
generic_eval_hp_no_h(theta_point_2x51_t slots[], size_t point_count,
                     const theta_point_2x51_t *I)
{
    if (slots == 0 || I == 0 || point_count == 0) {
        return;
    }
    theta_point_2x51_t bounded = *I;
    theta_reduce_8x1x1w_lt8p_to_lt4p(&bounded.c);
    fp_condsub_8x1w(&bounded.c.re, &bounded.c.re, P51_X2);
    fp_condsub_8x1w(&bounded.c.im, &bounded.c.im, P51_X2);
    generic_eval_hp_no_h_2p(slots, point_count, &bounded);
}
