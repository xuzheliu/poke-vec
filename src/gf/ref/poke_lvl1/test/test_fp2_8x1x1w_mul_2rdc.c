#include "fp.h"
#include "fp2.h"
#include "curve.h"
#include "fp431_vec.h"

#include <immintrin.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void
set_deterministic_fp(fp_t *x, uint64_t seed)
{
    fp_t t0, t1;

    fp_set_small(x, (uint32_t)(seed ^ 0x9e3779b9u));
    fp_set_small(&t0, (uint32_t)((seed >> 32) ^ 0x85ebca6bu));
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
set_pminus1_fp2(fp2_t *x)
{
    fp_sub(&x->re, (fp_t *)&ZERO, (fp_t *)&ONE);
    fp_sub(&x->im, (fp_t *)&ZERO, (fp_t *)&ONE);
}

static void
pack_vfp2_8(vfp2_t *v, const fp2_52t a[8])
{
    fp52_t re[8], im[8];

    for (int i = 0; i < 8; i++) {
        memcpy(re[i], a[i].re, sizeof(fp52_t));
        memcpy(im[i], a[i].im, sizeof(fp52_t));
    }

    fp8_pack_8elements(&v->re, re);
    fp8_pack_8elements(&v->im, im);
}

static void
scale_lazy_vfp2(vfp2_t *r, const vfp2_t *base, int copies)
{
    vfp2_t t;

    *r = *base;
    for (int i = 1; i < copies; i++) {
        fp2_add_8x1x1w_raw(&t, r, base);
        *r = t;
    }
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

static int
output_fp8_lt_2p(const fp8_52 *a, const char *label, const char *part)
{
    fp52_t lanes[8];
    int ok = 1;

    fp8_unpack_8elements(lanes, a);
    for (int lane = 0; lane < 8; lane++) {
        if (!fp52_lt_2p(lanes[lane])) {
            printf("[FAIL] %s %s lane %d is not below 2p\n", label, part, lane);
            ok = 0;
        }
    }

    return ok;
}

static int
output_vfp2_lt_2p(const vfp2_t *a, const char *label)
{
    int ok = output_fp8_lt_2p(&a->re, label, "re");

    ok &= output_fp8_lt_2p(&a->im, label, "im");
    return ok;
}

static void
canonicalize_vfp2(vfp2_t *r)
{
    fp8_cond_sub_p(&r->re, &r->re);
    fp8_cond_sub_p(&r->im, &r->im);
}

static int
same_fp8(const fp8_52 *a, const fp8_52 *b)
{
    uint64_t wa[8], wb[8];

    for (int i = 0; i < FP52_LIMBS; i++) {
        _mm512_storeu_si512((void *)wa, a->limb[i]);
        _mm512_storeu_si512((void *)wb, b->limb[i]);
        for (int lane = 0; lane < 8; lane++) {
            if (wa[lane] != wb[lane]) {
                return 0;
            }
        }
    }

    return 1;
}

static int
same_vfp2_canonical(vfp2_t a, vfp2_t b)
{
    canonicalize_vfp2(&a);
    canonicalize_vfp2(&b);

    return same_fp8(&a.re, &b.re) && same_fp8(&a.im, &b.im);
}

static int
check_mul_result(const vfp2_t *ref, const vfp2_t *opt, const char *label)
{
    int ok = output_vfp2_lt_2p(ref, label);

    ok &= output_vfp2_lt_2p(opt, label);
    if (!same_vfp2_canonical(*ref, *opt)) {
        printf("[FAIL] %s canonical mismatch\n", label);
        ok = 0;
    }

    return ok;
}

static int
run_mul_case(const vfp2_t *a, const vfp2_t *b, const char *label)
{
    vfp2_t ref, opt;
    vfp2_t ref_alias, opt_alias;
    char alias_label[160];
    int ok = 1;

    fp2_mul_8x1x1w(&ref, a, b);
    fp2_mul_8x1x1w_2rdc(&opt, a, b);
    ok &= check_mul_result(&ref, &opt, label);

    ref_alias = *a;
    opt_alias = *a;
    fp2_mul_8x1x1w(&ref_alias, &ref_alias, b);
    fp2_mul_8x1x1w_2rdc(&opt_alias, &opt_alias, b);
    (void)snprintf(alias_label, sizeof(alias_label), "%s r == a", label);
    ok &= check_mul_result(&ref_alias, &opt_alias, alias_label);

    ref_alias = *b;
    opt_alias = *b;
    fp2_mul_8x1x1w(&ref_alias, a, &ref_alias);
    fp2_mul_8x1x1w_2rdc(&opt_alias, a, &opt_alias);
    (void)snprintf(alias_label, sizeof(alias_label), "%s r == b", label);
    ok &= check_mul_result(&ref_alias, &opt_alias, alias_label);

    ref_alias = *a;
    opt_alias = *a;
    fp2_mul_8x1x1w(&ref_alias, &ref_alias, &ref_alias);
    fp2_mul_8x1x1w_2rdc(&opt_alias, &opt_alias, &opt_alias);
    (void)snprintf(alias_label, sizeof(alias_label), "%s r == a == b", label);
    ok &= check_mul_result(&ref_alias, &opt_alias, alias_label);

    return ok;
}

static void
make_input(vfp2_t *out, uint64_t seed, int lazy_copies)
{
    fp2_t a64[8];
    fp2_52t a52[8];
    vfp2_t base;

    for (int lane = 0; lane < 8; lane++) {
        if (seed == 0) {
            fp2_set_zero(&a64[lane]);
        } else if (seed == 1) {
            fp2_set_one(&a64[lane]);
        } else if (seed == 2) {
            set_pminus1_fp2(&a64[lane]);
        } else {
            set_deterministic_fp2(&a64[lane], seed + (uint64_t)lane);
        }
        mp_64to52(&a52[lane].re, &a64[lane].re);
        mp_64to52(&a52[lane].im, &a64[lane].im);
    }

    pack_vfp2_8(&base, a52);
    scale_lazy_vfp2(out, &base, lazy_copies);
}

int
main(int argc, char **argv)
{
    int loops = 32;
    size_t failures = 0;
    const int lazy_scales[] = {1, 2, 4, 8};

    if (argc > 1) {
        loops = atoi(argv[1]);
        if (loops <= 0) {
            loops = 32;
        }
    }

    for (size_t scale_a = 0; scale_a < sizeof(lazy_scales) / sizeof(lazy_scales[0]); scale_a++) {
        for (size_t scale_b = 0; scale_b < sizeof(lazy_scales) / sizeof(lazy_scales[0]); scale_b++) {
            for (int i = 0; i < loops + 3; i++) {
                vfp2_t a, b;
                char label[128];
                uint64_t seed_a = (i < 3) ? (uint64_t)i :
                    (0x243f6a8885a308d3ULL ^ (0x9e3779b97f4a7c15ULL * (uint64_t)i));
                uint64_t seed_b = (i < 3) ? (uint64_t)((i + 1) % 3) :
                    (0x13198a2e03707344ULL ^ (0xbf58476d1ce4e5b9ULL * (uint64_t)i));

                make_input(&a, seed_a, lazy_scales[scale_a]);
                make_input(&b, seed_b, lazy_scales[scale_b]);

                (void)snprintf(label, sizeof(label),
                               "case=%d lazy_a=%dp lazy_b=%dp",
                               i, lazy_scales[scale_a], lazy_scales[scale_b]);
                if (!run_mul_case(&a, &b, label)) {
                    failures++;
                }
            }
        }
    }

    if (failures != 0) {
        printf("fp2_mul_8x1x1w_2rdc mismatch count: %zu\n", failures);
        return 1;
    }

    printf("fp2_mul_8x1x1w_2rdc: all checks passed (%d deterministic vectors, 4 lazy scales)\n",
           loops);
    return 0;
}
