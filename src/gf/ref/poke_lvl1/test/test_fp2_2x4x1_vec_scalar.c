#include "curve.h"
#include "fp431_vec_impl.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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

static int
fp52_lt_p(const fp52_t a)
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

static int
fp52_lt_2p(const fp52_t a)
{
    for (int i = FP52_LIMBS - 1; i >= 0; i--) {
        if (a[i] < P52_X2[i]) {
            return 1;
        }
        if (a[i] > P52_X2[i]) {
            return 0;
        }
    }
    return 0;
}

static void
fp52_sub_p_once(fp52_t a)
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
fp52_normalize_lazy(fp52_t out, const fp52_t in)
{
    memcpy(out, in, sizeof(fp52_t));
    if (!fp52_lt_p(out)) {
        fp52_sub_p_once(out);
    }
}

static int
fp52_is_zero(const fp52_t a)
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        if (a[i] != 0) {
            return 0;
        }
    }
    return 1;
}

static void
set_carry_heavy(fp_t *x)
{
    fp_sub(x, (fp_t *)&ZERO, (fp_t *)&ONE);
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
set_fp2_zero(fp2_t *x)
{
    fp_set_zero(&x->re);
    fp_set_zero(&x->im);
}

static void
set_fp2_one(fp2_t *x)
{
    fp_set_one(&x->re);
    fp_set_zero(&x->im);
}

static void
set_fp2_carry_heavy(fp2_t *x)
{
    set_carry_heavy(&x->re);
    set_carry_heavy(&x->im);
}

static void
pack_fp2_2x4x1(fp8_52 *packed, const fp2_52t a[2])
{
    for (int i = 0; i < FP52_LIMBS; i++) {
        packed->limb[i] = _SET(0, a[1].im[i], 0, a[1].re[i],
                               0, a[0].im[i], 0, a[0].re[i]);
    }
}

static int
unpack_fp2_2x4x1(fp2_t out[2], const fp8_52 *packed, const char *label, const char *op)
{
    fp52_t lanes[8];
    int ok = 1;

    fp8_unpack_8elements(lanes, packed);

    for (int lane = 1; lane < 8; lane += 2) {
        if (!fp52_is_zero(lanes[lane])) {
            printf("[FAIL] %s %s: odd padding lane %d is nonzero\n", label, op, lane);
            ok = 0;
        }
    }

    for (int idx = 0; idx < 2; idx++) {
        const int re_lane = 4 * idx;
        const int im_lane = re_lane + 2;
        fp52_t re, im;

        if (!fp52_lt_2p(lanes[re_lane])) {
            printf("[FAIL] %s %s lane %d re is not below 2p\n", label, op, idx);
            ok = 0;
        }
        if (!fp52_lt_2p(lanes[im_lane])) {
            printf("[FAIL] %s %s lane %d im is not below 2p\n", label, op, idx);
            ok = 0;
        }

        fp52_normalize_lazy(re, lanes[re_lane]);
        fp52_normalize_lazy(im, lanes[im_lane]);
        mp_52to64(&out[idx].re, &re);
        mp_52to64(&out[idx].im, &im);
    }

    return ok;
}

static int
check_result(const fp2_t expected[2], const fp8_52 *packed, const char *label, const char *op)
{
    fp2_t got[2];
    int ok = unpack_fp2_2x4x1(got, packed, label, op);

    for (int idx = 0; idx < 2; idx++) {
        if (!fp2_exact_equal(&expected[idx], &got[idx])) {
            printf("[FAIL] %s %s lane %d scalar/vector mismatch\n", label, op, idx);
            printf("       scalar.re[0]=0x%016llx vec.re[0]=0x%016llx\n",
                   (unsigned long long)expected[idx].re[0],
                   (unsigned long long)got[idx].re[0]);
            ok = 0;
        }
    }

    return ok;
}

static int
run_case(const fp2_t a64[2], const fp2_t b64[2], const char *label)
{
    fp2_t add_ref[2], sub_ref[2], mul_ref[2], sqr_ref[2], sqr_mul_ref[2];
    fp2_52t a52[2], b52[2];
    fp8_52 va, vb, vr, vs;
    int ok = 1;

    for (int idx = 0; idx < 2; idx++) {
        fp2_add(&add_ref[idx], &a64[idx], &b64[idx]);
        fp2_sub(&sub_ref[idx], &a64[idx], &b64[idx]);
        fp2_mul(&mul_ref[idx], &a64[idx], &b64[idx]);
        fp2_sqr(&sqr_ref[idx], &a64[idx]);
        fp2_mul(&sqr_mul_ref[idx], &sqr_ref[idx], &sqr_ref[idx]);
        mp_64to52(&a52[idx].re, &a64[idx].re);
        mp_64to52(&a52[idx].im, &a64[idx].im);
        mp_64to52(&b52[idx].re, &b64[idx].re);
        mp_64to52(&b52[idx].im, &b64[idx].im);
    }

    pack_fp2_2x4x1(&va, a52);
    pack_fp2_2x4x1(&vb, b52);

    fp2_add_2x4x1w(&vr, &va, &vb);
    ok &= check_result(add_ref, &vr, label, "add");

    fp2_sub_2x4x1w(&vr, &va, &vb);
    ok &= check_result(sub_ref, &vr, label, "sub");

    fp2_mul_2x4x1w(&vr, &va, &vb);
    ok &= check_result(mul_ref, &vr, label, "mul");

    fp2_sqr_2x4x1w(&vr, &va);
    ok &= check_result(sqr_ref, &vr, label, "sqr");

    vs = vr;
    fp2_mul_2x4x1w(&vr, &vs, &vs);
    ok &= check_result(sqr_mul_ref, &vr, label, "lazy-sqr-mul");

    fp2_add_2x4x1w(&va, &va, &vb);
    ok &= check_result(add_ref, &va, label, "alias-add-left");

    pack_fp2_2x4x1(&va, a52);
    fp2_sub_2x4x1w(&vb, &va, &vb);
    ok &= check_result(sub_ref, &vb, label, "alias-sub-right");

    pack_fp2_2x4x1(&vb, b52);
    fp2_mul_2x4x1w(&va, &va, &vb);
    ok &= check_result(mul_ref, &va, label, "alias-mul-left");

    pack_fp2_2x4x1(&va, a52);
    fp2_sqr_2x4x1w(&va, &va);
    ok &= check_result(sqr_ref, &va, label, "alias-sqr");

    return ok;
}

int
main(int argc, char **argv)
{
    size_t deterministic_loops = 32;
    size_t mismatches = 0;
    fp2_t a[2], b[2];

    if (argc > 1) {
        deterministic_loops = (size_t)strtoul(argv[1], NULL, 10);
        if (deterministic_loops == 0) {
            deterministic_loops = 32;
        }
    }

    for (int i = 0; i < 2; i++) {
        set_fp2_zero(&a[i]);
        set_fp2_zero(&b[i]);
    }
    if (!run_case(a, b, "zero")) {
        mismatches++;
    }

    for (int i = 0; i < 2; i++) {
        set_fp2_one(&a[i]);
        set_fp2_one(&b[i]);
    }
    if (!run_case(a, b, "one")) {
        mismatches++;
    }

    for (int i = 0; i < 2; i++) {
        set_fp2_carry_heavy(&a[i]);
        set_fp2_carry_heavy(&b[i]);
    }
    if (!run_case(a, b, "carry-heavy")) {
        mismatches++;
    }

    set_fp2_zero(&a[0]);
    set_fp2_one(&a[1]);
    set_fp2_carry_heavy(&b[0]);
    set_deterministic_fp2(&b[1], 0x243f6a8885a308d3ULL);
    if (!run_case(a, b, "mixed-edge")) {
        mismatches++;
    }

    for (size_t i = 0; i < deterministic_loops; i++) {
        char label[96];

        for (int lane = 0; lane < 2; lane++) {
            const uint64_t s0 = 0x243f6a8885a308d3ULL ^
                                (0x9e3779b97f4a7c15ULL * (i + 1 + (size_t)lane));
            const uint64_t s1 = 0x13198a2e03707344ULL ^
                                (0xbf58476d1ce4e5b9ULL * (i + 5 + (size_t)lane));
            set_deterministic_fp2(&a[lane], s0);
            set_deterministic_fp2(&b[lane], s1);
        }

        (void)snprintf(label, sizeof(label), "deterministic-random-%zu", i);
        if (!run_case(a, b, label)) {
            mismatches++;
        }
    }

    if (mismatches != 0) {
        printf("fp2_2x4x1_vec_scalar mismatch count: %zu\n", mismatches);
        return 1;
    }

    printf("fp2_2x4x1_vec_scalar: all checks passed (%zu deterministic vectors)\n",
           deterministic_loops);
    return 0;
}
