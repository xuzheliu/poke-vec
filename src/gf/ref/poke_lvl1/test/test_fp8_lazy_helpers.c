#include "curve.h"

#include <gmp.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

static int
mpz_to_fp52(fp52_t out, const mpz_t in)
{
    mpz_t tmp;

    if (mpz_sgn(in) < 0) {
        return 0;
    }

    mpz_init_set(tmp, in);
    for (int i = 0; i < FP52_LIMBS; i++) {
        out[i] = mpz_get_ui(tmp) & FP52_MASK;
        mpz_fdiv_q_2exp(tmp, tmp, FP52_RADIX);
    }

    int ok = (mpz_sgn(tmp) == 0);
    mpz_clear(tmp);
    return ok;
}

static int
fp52_to_mpz_checked(mpz_t out, const fp52_t in)
{
    mpz_set_ui(out, 0);
    for (int i = FP52_LIMBS - 1; i >= 0; i--) {
        if (in[i] > FP52_MASK) {
            return 0;
        }
        mpz_mul_2exp(out, out, FP52_RADIX);
        mpz_add_ui(out, out, in[i]);
    }
    return 1;
}

static int
fp52_lt_p_local(const fp52_t a)
{
    for (int i = FP52_LIMBS - 1; i >= 0; i--) {
        if (a[i] < P52[i]) {
            return 1;
        }
        if (a[i] > P52[i]) {
            return 0;
        }
    }
    return 0;
}

static void
fp52_sub_p_once_local(fp52_t a)
{
    uint64_t borrow = 0;

    for (int i = 0; i < FP52_LIMBS; i++) {
        const uint64_t bi = P52[i] + borrow;

        if (a[i] >= bi) {
            a[i] -= bi;
            borrow = 0;
        } else {
            a[i] = (a[i] + (1ULL << FP52_RADIX)) - bi;
            borrow = 1;
        }
    }
}

static void
fp52_normalize_lazy_local(fp52_t out, const fp52_t in)
{
    memcpy(out, in, sizeof(fp52_t));
    if (!fp52_lt_p_local(out)) {
        fp52_sub_p_once_local(out);
    }
}

static void
set_p(mpz_t p)
{
    mpz_set_ui(p, 0);
    for (int i = FP52_LIMBS - 1; i >= 0; i--) {
        mpz_mul_2exp(p, p, FP52_RADIX);
        mpz_add_ui(p, p, P52[i]);
    }
}

static int
fp_exact_equal(const fp_t *a, const fp_t *b)
{
    for (size_t i = 0; i < NWORDS_FIELD; i++) {
        if ((*a)[i] != (*b)[i]) {
            return 0;
        }
    }
    return 1;
}

static int
fp2_exact_equal(const fp2_t *a, const fp2_t *b)
{
    return fp_exact_equal(&a->re, &b->re) && fp_exact_equal(&a->im, &b->im);
}

static void
set_deterministic_fp(fp_t *x, uint64_t seed)
{
    fp_t t0, t1;
    const uint32_t lo = (uint32_t)(seed & 0xFFFFFFFFu);
    const uint32_t hi = (uint32_t)((seed >> 32) & 0xFFFFFFFFu);

    fp_set_small(x, lo ^ 0x9e3779b9u);
    fp_set_small(&t0, hi ^ 0x85ebca6bu);
    fp_add(x, x, &t0);
    fp_mul(x, x, x);

    fp_set_small(&t1, (uint32_t)((seed * 0xbf58476d1ce4e5b9ULL) >> 32));
    fp_add(x, x, &t1);
    fp_mul(x, x, &t0);
}

static void
set_deterministic_fp2(fp2_t *x, uint64_t seed)
{
    set_deterministic_fp(&x->re, seed ^ 0x243f6a8885a308d3ULL);
    set_deterministic_fp(&x->im, seed ^ 0x13198a2e03707344ULL);
}

static void
set_factor_p_minus_ui(mpz_t out, const mpz_t p, unsigned long factor, unsigned long delta)
{
    mpz_mul_ui(out, p, factor);
    mpz_sub_ui(out, out, delta);
}

static void
set_factor_p_plus_ui(mpz_t out, const mpz_t p, unsigned long factor, unsigned long delta)
{
    mpz_mul_ui(out, p, factor);
    mpz_add_ui(out, out, delta);
}

static int
pack_broadcast(fp8_52 *out, const mpz_t value)
{
    fp52_t scalar;
    fp52_t lanes[8];

    if (!mpz_to_fp52(scalar, value)) {
        return 0;
    }
    for (int lane = 0; lane < 8; lane++) {
        memcpy(lanes[lane], scalar, sizeof(fp52_t));
    }
    fp8_pack_8elements(out, lanes);
    return 1;
}

static int
check_all_lanes(const fp8_52 *got, const mpz_t expected, const mpz_t bound, const char *label)
{
    fp52_t lane52;
    mpz_t lane;
    int failures = 0;

    mpz_init(lane);
    for (int i = 0; i < 8; i++) {
        get_channel_8x1w(lane52, got, i);
        if (!fp52_to_mpz_checked(lane, lane52)) {
            printf("[FAIL] %s lane %d has a limb above 52 bits\n", label, i);
            failures++;
            continue;
        }
        if (mpz_cmp(lane, expected) != 0 || mpz_cmp(lane, bound) >= 0) {
            gmp_printf("[FAIL] %s lane %d got %Zd expected %Zd bound %Zd\n",
                       label, i, lane, expected, bound);
            failures++;
        }
    }
    mpz_clear(lane);
    return failures;
}

static int
check_all_lanes_mod_bound(const fp8_52 *got,
                          const mpz_t expected_mod,
                          const mpz_t p,
                          const mpz_t bound,
                          const char *label)
{
    fp52_t lane52;
    mpz_t lane, lane_mod;
    int failures = 0;

    mpz_inits(lane, lane_mod, NULL);
    for (int i = 0; i < 8; i++) {
        get_channel_8x1w(lane52, got, i);
        if (!fp52_to_mpz_checked(lane, lane52)) {
            printf("[FAIL] %s lane %d has a limb above 52 bits\n", label, i);
            failures++;
            continue;
        }
        mpz_mod(lane_mod, lane, p);
        if (mpz_cmp(lane_mod, expected_mod) != 0 || mpz_cmp(lane, bound) >= 0) {
            gmp_printf("[FAIL] %s lane %d got %Zd expected mod %Zd bound %Zd\n",
                       label, i, lane, expected_mod, bound);
            failures++;
        }
    }
    mpz_clears(lane, lane_mod, NULL);
    return failures;
}

static int
check_4x2_lanes_mod_bound(const fp8_52 *got,
                          const mpz_t expected_re,
                          const mpz_t expected_im,
                          const mpz_t p,
                          const mpz_t bound,
                          const char *label)
{
    fp52_t lane52;
    mpz_t lane, lane_mod;
    int failures = 0;

    mpz_inits(lane, lane_mod, NULL);
    for (int i = 0; i < 8; i++) {
        mpz_srcptr expected = (i & 1) ? expected_im : expected_re;

        get_channel_8x1w(lane52, got, i);
        if (!fp52_to_mpz_checked(lane, lane52)) {
            printf("[FAIL] %s lane %d has a limb above 52 bits\n", label, i);
            failures++;
            continue;
        }
        mpz_mod(lane_mod, lane, p);
        if (mpz_cmp(lane_mod, expected) != 0 || mpz_cmp(lane, bound) >= 0) {
            gmp_printf("[FAIL] %s lane %d got %Zd expected mod %Zd bound %Zd\n",
                       label, i, lane, expected, bound);
            failures++;
        }
    }
    mpz_clears(lane, lane_mod, NULL);
    return failures;
}

static int
check_2x4_lanes_mod_bound(const fp8_52 *got,
                          const mpz_t expected_re,
                          const mpz_t expected_im,
                          const mpz_t p,
                          const mpz_t bound,
                          const char *label)
{
    fp52_t lane52;
    mpz_t lane, lane_mod;
    int failures = 0;

    mpz_inits(lane, lane_mod, NULL);
    for (int idx = 0; idx < 2; idx++) {
        const int re_lane = 4 * idx;
        const int im_lane = re_lane + 2;
        const int lanes[2] = { re_lane, im_lane };
        mpz_srcptr expected[2] = { expected_re, expected_im };

        for (int j = 0; j < 2; j++) {
            get_channel_8x1w(lane52, got, lanes[j]);
            if (!fp52_to_mpz_checked(lane, lane52)) {
                printf("[FAIL] %s lane %d has a limb above 52 bits\n", label, lanes[j]);
                failures++;
                continue;
            }
            mpz_mod(lane_mod, lane, p);
            if (mpz_cmp(lane_mod, expected[j]) != 0 || mpz_cmp(lane, bound) >= 0) {
                gmp_printf("[FAIL] %s lane %d got %Zd expected mod %Zd bound %Zd\n",
                           label, lanes[j], lane, expected[j], bound);
                failures++;
            }
        }
    }

    for (int pad_lane = 1; pad_lane < 8; pad_lane += 2) {
        get_channel_8x1w(lane52, got, pad_lane);
        if (!fp52_to_mpz_checked(lane, lane52) || mpz_sgn(lane) != 0) {
            printf("[FAIL] %s padding lane %d is nonzero\n", label, pad_lane);
            failures++;
        }
    }

    mpz_clears(lane, lane_mod, NULL);
    return failures;
}

static int
check_fp4_lanes_mod_bound(const fp4_52 *got,
                          const mpz_t expected0,
                          const mpz_t expected1,
                          const mpz_t expected2,
                          const mpz_t expected3,
                          const mpz_t p,
                          const mpz_t bound,
                          const char *label)
{
    fp52_t lanes52[4];
    mpz_t lane, lane_mod;
    mpz_srcptr expected[4] = { expected0, expected1, expected2, expected3 };
    uint64_t padding[8];
    int failures = 0;

    fp4_unpack_4elements(lanes52, got);
    mpz_inits(lane, lane_mod, NULL);
    for (int i = 0; i < 4; i++) {
        if (!fp52_to_mpz_checked(lane, lanes52[i])) {
            printf("[FAIL] %s lane %d has a limb above 52 bits\n", label, i);
            failures++;
            continue;
        }
        mpz_mod(lane_mod, lane, p);
        if (mpz_cmp(lane_mod, expected[i]) != 0 || mpz_cmp(lane, bound) >= 0) {
            gmp_printf("[FAIL] %s lane %d got %Zd expected mod %Zd bound %Zd\n",
                       label, i, lane, expected[i], bound);
            failures++;
        }
    }

    _mm512_storeu_si512((void *)padding, got->zmm[4]);
    if (padding[1] != 0 || padding[3] != 0 || padding[5] != 0 || padding[7] != 0) {
        printf("[FAIL] %s zmm[4] padding lanes are nonzero\n", label);
        failures++;
    }

    mpz_clears(lane, lane_mod, NULL);
    return failures;
}

static int
run_fp8_helper_cases(const mpz_t p)
{
    fp8_52 va, vb, vr;
    mpz_t a, b, expected, bound;
    int failures = 0;

    mpz_inits(a, b, expected, bound, NULL);

    set_factor_p_minus_ui(a, p, 2, 3);
    set_factor_p_minus_ui(b, p, 1, 5);
    mpz_add(expected, a, b);
    mpz_mul_ui(bound, p, 4);
    if (!pack_broadcast(&va, a) || !pack_broadcast(&vb, b)) {
        printf("[FAIL] raw add input does not fit\n");
        failures++;
        goto out;
    }
    fp8_add_raw_carry(&vr, &va, &vb);
    failures += check_all_lanes(&vr, expected, bound, "fp8_add_raw_carry");

    mpz_set_ui(a, 5);
    set_factor_p_minus_ui(b, p, 2, 3);
    mpz_mul_ui(expected, p, 2);
    mpz_add(expected, expected, a);
    mpz_sub(expected, expected, b);
    mpz_mul_ui(bound, p, 4);
    pack_broadcast(&va, a);
    pack_broadcast(&vb, b);
    fp8_sub_add2p(&vr, &va, &vb);
    failures += check_all_lanes(&vr, expected, bound, "fp8_sub_add2p");

    set_factor_p_plus_ui(a, p, 3, 1);
    set_factor_p_minus_ui(b, p, 4, 10);
    mpz_mul_ui(expected, p, 4);
    mpz_add(expected, expected, a);
    mpz_sub(expected, expected, b);
    mpz_mul_ui(bound, p, 8);
    pack_broadcast(&va, a);
    pack_broadcast(&vb, b);
    fp8_sub_add4p(&vr, &va, &vb);
    failures += check_all_lanes(&vr, expected, bound, "fp8_sub_add4p");

    set_factor_p_minus_ui(a, p, 3, 7);
    mpz_sub(expected, a, p);
    mpz_sub(expected, expected, p);
    mpz_mul_ui(bound, p, 2);
    pack_broadcast(&va, a);
    fp8_cond_sub_2p(&vr, &va);
    failures += check_all_lanes(&vr, expected, bound, "fp8_cond_sub_2p high");

    set_factor_p_plus_ui(a, p, 1, 9);
    mpz_set(expected, a);
    pack_broadcast(&va, a);
    fp8_cond_sub_2p(&vr, &va);
    failures += check_all_lanes(&vr, expected, bound, "fp8_cond_sub_2p low");

    set_factor_p_minus_ui(a, p, 7, 11);
    mpz_sub(expected, a, p);
    mpz_sub(expected, expected, p);
    mpz_sub(expected, expected, p);
    mpz_sub(expected, expected, p);
    mpz_mul_ui(bound, p, 4);
    pack_broadcast(&va, a);
    fp8_cond_sub_4p(&vr, &va);
    failures += check_all_lanes(&vr, expected, bound, "fp8_cond_sub_4p high");

    set_factor_p_plus_ui(a, p, 3, 1);
    mpz_set(expected, a);
    pack_broadcast(&va, a);
    fp8_cond_sub_4p(&vr, &va);
    failures += check_all_lanes(&vr, expected, bound, "fp8_cond_sub_4p low");

out:
    mpz_clears(a, b, expected, bound, NULL);
    return failures;
}

static int
run_fp2_layout_helper_cases(const mpz_t p)
{
    vfp2_t a8, b8, r8;
    fp8_52 a4, b4, r4;
    mpz_t a, b, expected, bound;
    int failures = 0;

    mpz_inits(a, b, expected, bound, NULL);

    set_factor_p_minus_ui(a, p, 1, 3);
    set_factor_p_minus_ui(b, p, 2, 7);
    mpz_add(expected, a, b);
    mpz_mul_ui(bound, p, 4);
    pack_broadcast(&a8.re, a);
    pack_broadcast(&a8.im, a);
    pack_broadcast(&b8.re, b);
    pack_broadcast(&b8.im, b);
    fp2_add_8x1x1w_raw(&r8, &a8, &b8);
    failures += check_all_lanes(&r8.re, expected, bound, "fp2_add_8x1x1w_raw re");
    failures += check_all_lanes(&r8.im, expected, bound, "fp2_add_8x1x1w_raw im");

    mpz_set_ui(a, 17);
    set_factor_p_minus_ui(b, p, 2, 19);
    mpz_mul_ui(expected, p, 2);
    mpz_add(expected, expected, a);
    mpz_sub(expected, expected, b);
    mpz_mul_ui(bound, p, 4);
    pack_broadcast(&a8.re, a);
    pack_broadcast(&a8.im, a);
    pack_broadcast(&b8.re, b);
    pack_broadcast(&b8.im, b);
    fp2_sub_8x1x1w_add2p(&r8, &a8, &b8);
    failures += check_all_lanes(&r8.re, expected, bound, "fp2_sub_8x1x1w_add2p re");
    failures += check_all_lanes(&r8.im, expected, bound, "fp2_sub_8x1x1w_add2p im");

    set_factor_p_plus_ui(a, p, 3, 4);
    set_factor_p_minus_ui(b, p, 4, 23);
    mpz_mul_ui(expected, p, 4);
    mpz_add(expected, expected, a);
    mpz_sub(expected, expected, b);
    mpz_mul_ui(bound, p, 8);
    pack_broadcast(&a4, a);
    pack_broadcast(&b4, b);
    fp2_sub_4x2x1w_add4p(&r4, &a4, &b4);
    failures += check_all_lanes(&r4, expected, bound, "fp2_sub_4x2x1w_add4p");

    fp2_sub_2x4x1w_add4p(&r4, &a4, &b4);
    failures += check_all_lanes(&r4, expected, bound, "fp2_sub_2x4x1w_add4p");

    set_factor_p_minus_ui(a, p, 203648, 3);
    set_factor_p_minus_ui(b, p, 203648, 5);
    mpz_add(expected, a, b);
    mpz_mul_ui(bound, p, 407297);
    pack_broadcast(&a8.re, a);
    pack_broadcast(&a8.im, a);
    pack_broadcast(&b8.re, b);
    pack_broadcast(&b8.im, b);
    fp2_add_8x1x1w_raw(&r8, &a8, &b8);
    failures += check_all_lanes(&r8.re, expected, bound, "fp2 pre-add REDC bound re");
    failures += check_all_lanes(&r8.im, expected, bound, "fp2 pre-add REDC bound im");

    mpz_clears(a, b, expected, bound, NULL);
    return failures;
}

static int
run_fp8_mul_product_redc_cases(const mpz_t p)
{
    fp8_52 va, vb, got, want;
    __m512i z[19];
    mpz_t a, b, two_p, inv_r, r, expected, got_lane, got_mod;
    fp52_t lane52;
    int failures = 0;

    mpz_inits(a, b, two_p, inv_r, r, expected, got_lane, got_mod, NULL);
    mpz_mul_2exp(two_p, p, 1);
    mpz_ui_pow_ui(r, 2, FP52_RADIX * FP52_LIMBS);
    if (mpz_invert(inv_r, r, p) == 0) {
        printf("[FAIL] R is not invertible modulo p\n");
        failures++;
        goto out;
    }

    set_factor_p_minus_ui(a, p, 203648, 17);
    set_factor_p_minus_ui(b, p, 203648, 29);
    if (!pack_broadcast(&va, a) || !pack_broadcast(&vb, b)) {
        printf("[FAIL] fp8_mul_product_redc input does not fit\n");
        failures++;
        goto out;
    }

    fp8_mul_product(z, &va, &vb);
    fp8_rdc_mont_fips_logical(&got, z);
    fp8_montgomery_mul(&want, &va, &vb);

    mpz_mul(expected, a, b);
    mpz_mul(expected, expected, inv_r);
    mpz_mod(expected, expected, p);

    for (int lane = 0; lane < 8; lane++) {
        get_channel_8x1w(lane52, &got, lane);
        if (!fp52_to_mpz_checked(got_lane, lane52)) {
            printf("[FAIL] fp8_mul_product_redc lane %d has a limb above 52 bits\n", lane);
            failures++;
            continue;
        }
        mpz_mod(got_mod, got_lane, p);
        if (mpz_cmp(got_mod, expected) != 0 || mpz_cmp(got_lane, two_p) >= 0) {
            gmp_printf("[FAIL] fp8_mul_product_redc lane %d got %Zd expected mod %Zd\n",
                       lane, got_lane, expected);
            failures++;
        }

        get_channel_8x1w(lane52, &want, lane);
        if (!fp52_to_mpz_checked(got_mod, lane52) || mpz_cmp(got_mod, got_lane) != 0) {
            printf("[FAIL] fp8_mul_product_redc lane %d differs from fp8_montgomery_mul\n", lane);
            failures++;
        }
    }

out:
    mpz_clears(a, b, two_p, inv_r, r, expected, got_lane, got_mod, NULL);
    return failures;
}

static int
run_fp8_product_diff_redc_cases(const mpz_t p)
{
    fp8_52 va, vb, vc, vd, got;
    __m512i za[19], zb[19], zdiff[19];
    mpz_t a, b, c, d, two_p, inv_r, r, expected, got_lane, got_mod;
    fp52_t lane52;
    int failures = 0;

    mpz_inits(a, b, c, d, two_p, inv_r, r, expected, got_lane, got_mod, NULL);
    mpz_mul_2exp(two_p, p, 1);
    mpz_ui_pow_ui(r, 2, FP52_RADIX * FP52_LIMBS);
    if (mpz_invert(inv_r, r, p) == 0) {
        printf("[FAIL] R is not invertible modulo p\n");
        failures++;
        goto out;
    }

    mpz_set_ui(a, 17);
    mpz_set_ui(b, 19);
    set_factor_p_minus_ui(c, p, 1, 1);
    set_factor_p_minus_ui(d, p, 1, 2);

    pack_broadcast(&va, a);
    pack_broadcast(&vb, b);
    pack_broadcast(&vc, c);
    pack_broadcast(&vd, d);
    fp8_mul_product(za, &va, &vb);
    fp8_mul_product(zb, &vc, &vd);
    for (int i = 0; i < 19; i++) {
        zdiff[i] = VSUB(za[i], zb[i]);
    }
    fp8_product_normalize_mod_pR(zdiff);
    fp8_rdc_mont_fips_logical(&got, zdiff);

    mpz_mul(expected, a, b);
    mpz_submul(expected, c, d);
    mpz_mul(expected, expected, inv_r);
    mpz_mod(expected, expected, p);

    for (int lane = 0; lane < 8; lane++) {
        get_channel_8x1w(lane52, &got, lane);
        if (!fp52_to_mpz_checked(got_lane, lane52)) {
            printf("[FAIL] fp8_product_diff_redc lane %d has a limb above 52 bits\n", lane);
            failures++;
            continue;
        }
        mpz_mod(got_mod, got_lane, p);
        if (mpz_cmp(got_mod, expected) != 0 || mpz_cmp(got_lane, two_p) >= 0) {
            gmp_printf("[FAIL] fp8_product_diff_redc lane %d got %Zd expected mod %Zd\n",
                       lane, got_lane, expected);
            failures++;
        }
    }

out:
    mpz_clears(a, b, c, d, two_p, inv_r, r, expected, got_lane, got_mod, NULL);
    return failures;
}

static void
pack_vfp2_8(vfp2_t *out, const fp2_52t in[8])
{
    fp52_t re[8], im[8];

    for (int i = 0; i < 8; i++) {
        memcpy(re[i], in[i].re, sizeof(fp52_t));
        memcpy(im[i], in[i].im, sizeof(fp52_t));
    }
    fp8_pack_8elements(&out->re, re);
    fp8_pack_8elements(&out->im, im);
}

static void
unpack_vfp2_8(fp2_t out[8], const vfp2_t *in)
{
    fp52_t re[8], im[8], re_norm, im_norm;

    fp8_unpack_8elements(re, &in->re);
    fp8_unpack_8elements(im, &in->im);
    for (int i = 0; i < 8; i++) {
        fp52_normalize_lazy_local(re_norm, re[i]);
        fp52_normalize_lazy_local(im_norm, im[i]);
        mp_52to64(&out[i].re, &re_norm);
        mp_52to64(&out[i].im, &im_norm);
    }
}

static int
run_fp2_8x1x1w_scalar_cases(void)
{
    fp2_t a[8], b[8], got[8], want_mul[8], want_sqr[8];
    fp2_52t a52[8], b52[8];
    vfp2_t va, vb, vr;
    int failures = 0;

    for (int lane = 0; lane < 8; lane++) {
        set_deterministic_fp2(&a[lane], 0x9e3779b97f4a7c15ULL * (uint64_t)(lane + 1));
        set_deterministic_fp2(&b[lane], 0xbf58476d1ce4e5b9ULL * (uint64_t)(lane + 1));
        fp2_mul(&want_mul[lane], &a[lane], &b[lane]);
        fp2_sqr(&want_sqr[lane], &a[lane]);
        mp_64to52(&a52[lane].re, &a[lane].re);
        mp_64to52(&a52[lane].im, &a[lane].im);
        mp_64to52(&b52[lane].re, &b[lane].re);
        mp_64to52(&b52[lane].im, &b[lane].im);
    }

    pack_vfp2_8(&va, a52);
    pack_vfp2_8(&vb, b52);

    fp2_mul_8x1x1w(&vr, &va, &vb);
    unpack_vfp2_8(got, &vr);
    for (int lane = 0; lane < 8; lane++) {
        if (!fp2_exact_equal(&got[lane], &want_mul[lane])) {
            printf("[FAIL] fp2_mul_8x1x1w lane %d scalar mismatch\n", lane);
            failures++;
        }
    }

    fp2_sqr_8x1x1w(&vr, &va);
    unpack_vfp2_8(got, &vr);
    for (int lane = 0; lane < 8; lane++) {
        if (!fp2_exact_equal(&got[lane], &want_sqr[lane])) {
            printf("[FAIL] fp2_sqr_8x1x1w lane %d scalar mismatch\n", lane);
            failures++;
        }
    }

    return failures;
}

static void
pack_4x2_same_fp2(fp8_52 *out, const fp52_t re, const fp52_t im)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->limb[i] = _SET(im[i], re[i], im[i], re[i], im[i], re[i], im[i], re[i]);
    }
}

static void
pack_2x4_same_fp2(fp8_52 *out, const fp52_t re, const fp52_t im)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->limb[i] = _SET(0, im[i], 0, re[i], 0, im[i], 0, re[i]);
    }
}

static void
pack_4x1x2_same_fp2(vfp2_4t *out, const fp52_t re, const fp52_t im)
{
    fp52_t re_lanes[4], im_lanes[4];

    for (int i = 0; i < 4; i++) {
        memcpy(re_lanes[i], re, sizeof(fp52_t));
        memcpy(im_lanes[i], im, sizeof(fp52_t));
    }
    fp4_pack_4elements(&out->re, re_lanes);
    fp4_pack_4elements(&out->im, im_lanes);
}

static void
pack_2x2_same_fp2(fp4_52 *out, const fp52_t re, const fp52_t im)
{
    fp52_t lanes[4];

    memcpy(lanes[0], re, sizeof(fp52_t));
    memcpy(lanes[1], im, sizeof(fp52_t));
    memcpy(lanes[2], re, sizeof(fp52_t));
    memcpy(lanes[3], im, sizeof(fp52_t));
    fp4_pack_4elements(out, lanes);
}

static int
run_fp2_4x1x2_lazy_add_sub_cases(const mpz_t p)
{
    vfp2_4t a, b, r;
    fp52_t ar52, ai52, br52, bi52;
    mpz_t ar, ai, br, bi, expected_re, expected_im, four_p;
    int failures = 0;

    mpz_inits(ar, ai, br, bi, expected_re, expected_im, four_p, NULL);
    mpz_mul_2exp(four_p, p, 2);

    set_factor_p_minus_ui(ar, p, 2, 7);
    set_factor_p_plus_ui(ai, p, 1, 11);
    set_factor_p_plus_ui(br, p, 1, 5);
    set_factor_p_minus_ui(bi, p, 2, 13);
    if (!mpz_to_fp52(ar52, ar) || !mpz_to_fp52(ai52, ai) ||
        !mpz_to_fp52(br52, br) || !mpz_to_fp52(bi52, bi)) {
        printf("[FAIL] 4x1x2 lazy add/sub input does not fit fp52\n");
        failures++;
        goto out;
    }

    pack_4x1x2_same_fp2(&a, ar52, ai52);
    pack_4x1x2_same_fp2(&b, br52, bi52);
    r = a;
    fp2_add_4x1x2w_raw(&r, &r, &b);
    mpz_add(expected_re, ar, br);
    mpz_add(expected_im, ai, bi);
    mpz_mod(expected_re, expected_re, p);
    mpz_mod(expected_im, expected_im, p);
    failures += check_fp4_lanes_mod_bound(&r.re, expected_re, expected_re, expected_re, expected_re,
                                          p, four_p, "fp2_add_4x1x2w_raw alias re");
    failures += check_fp4_lanes_mod_bound(&r.im, expected_im, expected_im, expected_im, expected_im,
                                          p, four_p, "fp2_add_4x1x2w_raw alias im");

    pack_4x1x2_same_fp2(&b, br52, bi52);
    fp2_sub_4x1x2w_add2p(&b, &a, &b);
    mpz_mul_ui(expected_re, p, 2);
    mpz_add(expected_re, expected_re, ar);
    mpz_sub(expected_re, expected_re, br);
    mpz_mul_ui(expected_im, p, 2);
    mpz_add(expected_im, expected_im, ai);
    mpz_sub(expected_im, expected_im, bi);
    mpz_mod(expected_re, expected_re, p);
    mpz_mod(expected_im, expected_im, p);
    failures += check_fp4_lanes_mod_bound(&b.re, expected_re, expected_re, expected_re, expected_re,
                                          p, four_p, "fp2_sub_4x1x2w_add2p alias re");
    failures += check_fp4_lanes_mod_bound(&b.im, expected_im, expected_im, expected_im, expected_im,
                                          p, four_p, "fp2_sub_4x1x2w_add2p alias im");

out:
    mpz_clears(ar, ai, br, bi, expected_re, expected_im, four_p, NULL);
    return failures;
}

static void
fp2_mul_expected(mpz_t expected_re,
                 mpz_t expected_im,
                 const mpz_t ar,
                 const mpz_t ai,
                 const mpz_t br,
                 const mpz_t bi,
                 const mpz_t inv_r,
                 const mpz_t p)
{
    mpz_t t0, t1;

    mpz_inits(t0, t1, NULL);
    mpz_mul(expected_re, ar, br);
    mpz_mul(t0, ai, bi);
    mpz_sub(expected_re, expected_re, t0);
    mpz_mul(expected_re, expected_re, inv_r);
    mpz_mod(expected_re, expected_re, p);

    mpz_mul(expected_im, ar, bi);
    mpz_mul(t1, ai, br);
    mpz_add(expected_im, expected_im, t1);
    mpz_mul(expected_im, expected_im, inv_r);
    mpz_mod(expected_im, expected_im, p);
    mpz_clears(t0, t1, NULL);
}

static int
run_fp2_dirty_mul_sqr_cases(const mpz_t p)
{
    vfp2_t a8, b8, r8;
    vfp2_4t a4x1, b4x1, r4x1;
    fp8_52 a4x2, b4x2, r4x2, a2x4, b2x4, r2x4;
    fp4_52 a2x2, b2x2, r2x2;
    fp52_t ar52, ai52, br52, bi52, re_lanes[8], im_lanes[8];
    mpz_t ar, ai, br, bi, two_p, inv_r, mont_r, expected_re, expected_im, tmp;
    int failures = 0;

    mpz_inits(ar, ai, br, bi, two_p, inv_r, mont_r, expected_re, expected_im, tmp, NULL);
    mpz_mul_2exp(two_p, p, 1);
    mpz_ui_pow_ui(mont_r, 2, FP52_RADIX * FP52_LIMBS);
    if (mpz_invert(inv_r, mont_r, p) == 0) {
        printf("[FAIL] R is not invertible modulo p\n");
        failures++;
        goto out;
    }

    mpz_set_ui(ar, 12345);
    set_factor_p_plus_ui(ai, p, 3, 17);
    set_factor_p_plus_ui(br, p, 2, 29);
    set_factor_p_plus_ui(bi, p, 3, 6789);
    if (!mpz_to_fp52(ar52, ar) || !mpz_to_fp52(ai52, ai) ||
        !mpz_to_fp52(br52, br) || !mpz_to_fp52(bi52, bi)) {
        printf("[FAIL] dirty fp2 input does not fit fp52\n");
        failures++;
        goto out;
    }

    fp2_mul_expected(expected_re, expected_im, ar, ai, br, bi, inv_r, p);

    for (int lane = 0; lane < 8; lane++) {
        memcpy(re_lanes[lane], ar52, sizeof(fp52_t));
        memcpy(im_lanes[lane], ai52, sizeof(fp52_t));
    }
    fp8_pack_8elements(&a8.re, re_lanes);
    fp8_pack_8elements(&a8.im, im_lanes);
    for (int lane = 0; lane < 8; lane++) {
        memcpy(re_lanes[lane], br52, sizeof(fp52_t));
        memcpy(im_lanes[lane], bi52, sizeof(fp52_t));
    }
    fp8_pack_8elements(&b8.re, re_lanes);
    fp8_pack_8elements(&b8.im, im_lanes);
    fp2_mul_8x1x1w(&r8, &a8, &b8);
    failures += check_all_lanes_mod_bound(&r8.re, expected_re, p, two_p, "fp2_mul_8x1x1w dirty re");
    failures += check_all_lanes_mod_bound(&r8.im, expected_im, p, two_p, "fp2_mul_8x1x1w dirty im");

    pack_4x2_same_fp2(&a4x2, ar52, ai52);
    pack_4x2_same_fp2(&b4x2, br52, bi52);
    fp2_mul_4x2x1w(&r4x2, &a4x2, &b4x2);
    failures += check_4x2_lanes_mod_bound(&r4x2, expected_re, expected_im, p, two_p, "fp2_mul_4x2x1w dirty");

    pack_2x4_same_fp2(&a2x4, ar52, ai52);
    pack_2x4_same_fp2(&b2x4, br52, bi52);
    fp2_mul_2x4x1w(&r2x4, &a2x4, &b2x4);
    failures += check_2x4_lanes_mod_bound(&r2x4, expected_re, expected_im, p, two_p, "fp2_mul_2x4x1w dirty");

    pack_4x1x2_same_fp2(&a4x1, ar52, ai52);
    pack_4x1x2_same_fp2(&b4x1, br52, bi52);
    fp2_mul_4x1x2w(&r4x1, &a4x1, &b4x1);
    failures += check_fp4_lanes_mod_bound(&r4x1.re, expected_re, expected_re, expected_re, expected_re,
                                          p, two_p, "fp2_mul_4x1x2w dirty re");
    failures += check_fp4_lanes_mod_bound(&r4x1.im, expected_im, expected_im, expected_im, expected_im,
                                          p, two_p, "fp2_mul_4x1x2w dirty im");

    pack_2x2_same_fp2(&a2x2, ar52, ai52);
    pack_2x2_same_fp2(&b2x2, br52, bi52);
    fp2_mul_2x2x2w(&r2x2, &a2x2, &b2x2);
    failures += check_fp4_lanes_mod_bound(&r2x2, expected_re, expected_im, expected_re, expected_im,
                                          p, two_p, "fp2_mul_2x2x2w dirty");

    set_factor_p_plus_ui(ar, p, 7, 13);
    set_factor_p_minus_ui(ai, p, 6, 17);
    set_factor_p_minus_ui(br, p, 5, 19);
    set_factor_p_plus_ui(bi, p, 7, 23);
    if (!mpz_to_fp52(ar52, ar) || !mpz_to_fp52(ai52, ai) ||
        !mpz_to_fp52(br52, br) || !mpz_to_fp52(bi52, bi)) {
        printf("[FAIL] dirty fp2 <8p multiply input does not fit fp52\n");
        failures++;
        goto out;
    }
    fp2_mul_expected(expected_re, expected_im, ar, ai, br, bi, inv_r, p);

    for (int lane = 0; lane < 8; lane++) {
        memcpy(re_lanes[lane], ar52, sizeof(fp52_t));
        memcpy(im_lanes[lane], ai52, sizeof(fp52_t));
    }
    fp8_pack_8elements(&a8.re, re_lanes);
    fp8_pack_8elements(&a8.im, im_lanes);
    for (int lane = 0; lane < 8; lane++) {
        memcpy(re_lanes[lane], br52, sizeof(fp52_t));
        memcpy(im_lanes[lane], bi52, sizeof(fp52_t));
    }
    fp8_pack_8elements(&b8.re, re_lanes);
    fp8_pack_8elements(&b8.im, im_lanes);
    fp2_mul_8x1x1w(&r8, &a8, &b8);
    failures += check_all_lanes_mod_bound(&r8.re, expected_re, p, two_p,
                                          "fp2_mul_8x1x1w dirty <8p re");
    failures += check_all_lanes_mod_bound(&r8.im, expected_im, p, two_p,
                                          "fp2_mul_8x1x1w dirty <8p im");

    pack_4x2_same_fp2(&a4x2, ar52, ai52);
    pack_4x2_same_fp2(&b4x2, br52, bi52);
    fp2_mul_4x2x1w(&r4x2, &a4x2, &b4x2);
    failures += check_4x2_lanes_mod_bound(&r4x2, expected_re, expected_im, p, two_p,
                                          "fp2_mul_4x2x1w dirty <8p");

    mpz_mul(expected_re, ar, ar);
    mpz_mul(tmp, ai, ai);
    mpz_sub(expected_re, expected_re, tmp);
    mpz_mul(expected_re, expected_re, inv_r);
    mpz_mod(expected_re, expected_re, p);

    mpz_mul(expected_im, ar, ai);
    mpz_mul_2exp(expected_im, expected_im, 1);
    mpz_mul(expected_im, expected_im, inv_r);
    mpz_mod(expected_im, expected_im, p);

    for (int lane = 0; lane < 8; lane++) {
        memcpy(re_lanes[lane], ar52, sizeof(fp52_t));
        memcpy(im_lanes[lane], ai52, sizeof(fp52_t));
    }
    fp8_pack_8elements(&a8.re, re_lanes);
    fp8_pack_8elements(&a8.im, im_lanes);
    fp2_sqr_8x1x1w(&r8, &a8);
    failures += check_all_lanes_mod_bound(&r8.re, expected_re, p, two_p, "fp2_sqr_8x1x1w dirty re");
    failures += check_all_lanes_mod_bound(&r8.im, expected_im, p, two_p, "fp2_sqr_8x1x1w dirty im");

    pack_4x2_same_fp2(&a4x2, ar52, ai52);
    fp2_sqr_4x2x1w(&r4x2, &a4x2);
    failures += check_4x2_lanes_mod_bound(&r4x2, expected_re, expected_im, p, two_p, "fp2_sqr_4x2x1w dirty");

    pack_2x4_same_fp2(&a2x4, ar52, ai52);
    fp2_sqr_2x4x1w(&r2x4, &a2x4);
    failures += check_2x4_lanes_mod_bound(&r2x4, expected_re, expected_im, p, two_p, "fp2_sqr_2x4x1w dirty");

    pack_4x1x2_same_fp2(&a4x1, ar52, ai52);
    fp2_sqr_4x1x2w(&r4x1, &a4x1);
    failures += check_fp4_lanes_mod_bound(&r4x1.re, expected_re, expected_re, expected_re, expected_re,
                                          p, two_p, "fp2_sqr_4x1x2w dirty re");
    failures += check_fp4_lanes_mod_bound(&r4x1.im, expected_im, expected_im, expected_im, expected_im,
                                          p, two_p, "fp2_sqr_4x1x2w dirty im");

    pack_2x2_same_fp2(&a2x2, ar52, ai52);
    fp2_sqr_2x2x2w(&r2x2, &a2x2);
    failures += check_fp4_lanes_mod_bound(&r2x2, expected_re, expected_im, expected_re, expected_im,
                                          p, two_p, "fp2_sqr_2x2x2w dirty");

    set_factor_p_plus_ui(ar, p, 1, 123);
    set_factor_p_minus_ui(ai, p, 7, 5);
    if (!mpz_to_fp52(ar52, ar) || !mpz_to_fp52(ai52, ai)) {
        printf("[FAIL] dirty fp2 <8p square input does not fit fp52\n");
        failures++;
        goto out;
    }

    mpz_mul(expected_re, ar, ar);
    mpz_mul(tmp, ai, ai);
    mpz_sub(expected_re, expected_re, tmp);
    mpz_mul(expected_re, expected_re, inv_r);
    mpz_mod(expected_re, expected_re, p);

    mpz_mul(expected_im, ar, ai);
    mpz_mul_2exp(expected_im, expected_im, 1);
    mpz_mul(expected_im, expected_im, inv_r);
    mpz_mod(expected_im, expected_im, p);

    for (int lane = 0; lane < 8; lane++) {
        memcpy(re_lanes[lane], ar52, sizeof(fp52_t));
        memcpy(im_lanes[lane], ai52, sizeof(fp52_t));
    }
    fp8_pack_8elements(&a8.re, re_lanes);
    fp8_pack_8elements(&a8.im, im_lanes);
    fp2_sqr_8x1x1w(&r8, &a8);
    failures += check_all_lanes_mod_bound(&r8.re, expected_re, p, two_p,
                                          "fp2_sqr_8x1x1w dirty <8p re");
    failures += check_all_lanes_mod_bound(&r8.im, expected_im, p, two_p,
                                          "fp2_sqr_8x1x1w dirty <8p im");

    pack_4x2_same_fp2(&a4x2, ar52, ai52);
    fp2_sqr_4x2x1w(&r4x2, &a4x2);
    failures += check_4x2_lanes_mod_bound(&r4x2, expected_re, expected_im, p, two_p,
                                          "fp2_sqr_4x2x1w dirty <8p");

out:
    mpz_clears(ar, ai, br, bi, two_p, inv_r, mont_r, expected_re, expected_im, tmp, NULL);
    return failures;
}

static int
run_vec_boundary_normalize_cases(const mpz_t p)
{
    fp52_t in, out;
    mpz_t value, got, expected;
    int failures = 0;

    mpz_inits(value, got, expected, NULL);

    mpz_mul_ui(value, p, 16);
    mpz_add_ui(value, value, 12345);
    mpz_set_ui(expected, 12345);
    if (!mpz_to_fp52(in, value)) {
        printf("[FAIL] boundary normalize input did not fit fp52\n");
        failures++;
        goto out;
    }

    fp52_normalize_lazy_vec_boundary(out, in);
    if (!fp52_to_mpz_checked(got, out) || mpz_cmp(got, expected) != 0) {
        gmp_printf("[FAIL] boundary normalize got %Zd expected %Zd\n", got, expected);
        failures++;
    }

out:
    mpz_clears(value, got, expected, NULL);
    return failures;
}

int
main(void)
{
    mpz_t p;
    int failures = 0;

    mpz_init(p);
    set_p(p);

    failures += run_fp8_helper_cases(p);
    failures += run_fp2_layout_helper_cases(p);
    failures += run_fp8_mul_product_redc_cases(p);
    failures += run_fp8_product_diff_redc_cases(p);
    failures += run_fp2_8x1x1w_scalar_cases();
    failures += run_fp2_4x1x2_lazy_add_sub_cases(p);
    failures += run_fp2_dirty_mul_sqr_cases(p);
    failures += run_vec_boundary_normalize_cases(p);

    if (failures != 0) {
        printf("fp8_lazy_helpers failures: %d\n", failures);
    } else {
        printf("fp8_lazy_helpers: all checks passed\n");
    }

    mpz_clear(p);
    return failures == 0 ? 0 : 1;
}
