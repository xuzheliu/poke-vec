#include <fpx.h>
#include "../../../../gf/avx512/test/fp8-layout.h"
#include <hd_opt.h>
#include <gmp.h>

#include <stdint.h>
#include <stdio.h>
#include <string.h>

static int
fp51_lt_p_local(const fp_vec_t a)
{
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        if (a[i] < P51[i]) {
            return 1;
        }
        if (a[i] > P51[i]) {
            return 0;
        }
    }
    return 0;
}

static void
fp51_sub_p_once_local(fp_vec_t a)
{
    uint64_t borrow = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        const uint64_t bi = P51[i] + borrow;

        if (a[i] >= bi) {
            a[i] -= bi;
            borrow = 0;
        } else {
            a[i] = (a[i] + (1ULL << FP51_RADIX)) - bi;
            borrow = 1;
        }
    }
}

static void
fp51_add_p_once_local(fp_vec_t a)
{
    __uint128_t carry = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        carry += (__uint128_t)a[i] + P51[i];
        a[i] = (uint64_t)carry & FP51_MASK;
        carry >>= FP51_RADIX;
    }
}

static void
fp51_add_p_times_local(fp_vec_t a, unsigned count)
{
    for (unsigned i = 0; i < count; i++) {
        fp51_add_p_once_local(a);
    }
}

static void
fp51_normalize_mod_p_local(fp_vec_t out, const fp_vec_t in)
{
    memcpy(out, in, sizeof(fp_vec_t));
    for (int i = 0; i < 32 && !fp51_lt_p_local(out); i++) {
        fp51_sub_p_once_local(out);
    }
}

static int
fp51_equal_mod_p_local(const fp_vec_t a, const fp_vec_t b)
{
    fp_vec_t ar, br;

    fp51_normalize_mod_p_local(ar, a);
    fp51_normalize_mod_p_local(br, b);
    return memcmp(ar, br, sizeof(fp_vec_t)) == 0;
}

static int
fp51_lt_np_local(const fp_vec_t a, int n)
{
    fp_vec_t t;

    memcpy(t, a, sizeof(fp_vec_t));
    for (int i = 0; i < n - 1 && !fp51_lt_p_local(t); i++) {
        fp51_sub_p_once_local(t);
    }
    return fp51_lt_p_local(t);
}

static void
fp51_set_p_minus_u64(fp_vec_t out, uint64_t delta)
{
    memcpy(out, P51, sizeof(fp_vec_t));
    out[0] -= delta;
}

static void
fp8_near_p(fp8_t *out, uint64_t seed)
{
    fp_vec_t lane[8];

    for (int ch = 0; ch < 8; ch++) {
        fp51_set_p_minus_u64(lane[ch], seed + (uint64_t)(17 * ch + 1));
    }
    test_fp8_pack_8elements(out, lane);
}

static void
vfp2_near_p(vfp2_t *out, uint64_t seed)
{
    fp8_near_p(&out->re, seed);
    fp8_near_p(&out->im, seed + 211);
}

static void
fp8_add_p_times(fp8_t *out, const fp8_t *in, unsigned count)
{
    fp_vec_t lane[8];

    test_fp8_unpack_8elements(lane, in);
    for (int ch = 0; ch < 8; ch++) {
        fp51_add_p_times_local(lane[ch], count);
    }
    test_fp8_pack_8elements(out, lane);
}

static void
vfp2_add_p_times(vfp2_t *out, const vfp2_t *in, unsigned count)
{
    fp8_add_p_times(&out->re, &in->re, count);
    fp8_add_p_times(&out->im, &in->im, count);
}

static int
fp8_limbs_normalized(const fp8_t *a)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        if (_mm512_cmp_epu64_mask(a->limb[i], _mm512_set1_epi64(FP51_MASK), _MM_CMPINT_GT)) {
            return 0;
        }
    }
    return 1;
}

static int
fp8_lt_np_local(const fp8_t *a, int n)
{
    fp_vec_t lane[8];

    if (!fp8_limbs_normalized(a)) {
        return 0;
    }
    test_fp8_unpack_8elements(lane, a);
    for (int ch = 0; ch < 8; ch++) {
        if (!fp51_lt_np_local(lane[ch], n)) {
            return 0;
        }
    }
    return 1;
}

static int
vfp2_lt_np_local(const vfp2_t *a, int n)
{
    return fp8_lt_np_local(&a->re, n) && fp8_lt_np_local(&a->im, n);
}

static int
fp8_equal_mod_p_local(const char *label, const fp8_t *got, const fp8_t *want)
{
    fp_vec_t g[8], w[8];

    test_fp8_unpack_8elements(g, got);
    test_fp8_unpack_8elements(w, want);
    for (int ch = 0; ch < 8; ch++) {
        if (!fp51_equal_mod_p_local(g[ch], w[ch])) {
            printf("%s mismatch channel=%d\n", label, ch);
            return 0;
        }
    }
    return 1;
}

static int
vfp2_equal_mod_p_local(const char *label, const vfp2_t *got, const vfp2_t *want)
{
    return fp8_equal_mod_p_local(label, &got->re, &want->re) &&
           fp8_equal_mod_p_local(label, &got->im, &want->im);
}

static void
vfp2_reduce_lt8p_to_lt4p(vfp2_t *r)
{
    fp_condsub_8x1w(&r->re, &r->re, P51_X4);
    fp_condsub_8x1w(&r->im, &r->im, P51_X4);
}

static void
vfp2_reduce_lt8p_to_lt2p(vfp2_t *r)
{
    vfp2_reduce_lt8p_to_lt4p(r);
    fp_condsub_8x1w(&r->re, &r->re, P51_X2);
    fp_condsub_8x1w(&r->im, &r->im, P51_X2);
}

static void
fp8_reduce_lt8p_to_lt4p(fp8_t *r)
{
    fp_condsub_8x1w(r, r, P51_X4);
}

static void
fp8_reduce_lt8p_to_lt2p(fp8_t *r)
{
    fp8_reduce_lt8p_to_lt4p(r);
    fp_condsub_8x1w(r, r, P51_X2);
}

static uint64_t
next_u64(uint64_t *state)
{
    uint64_t x = *state;

    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    return x;
}

static void
random_fp51_lt_p(fp_vec_t out, uint64_t *state)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        out[i] = next_u64(state) & FP51_MASK;
    }
    for (int i = 0; i < 32 && !fp51_lt_p_local(out); i++) {
        fp51_sub_p_once_local(out);
    }
}

static void
random_fp8_lt_p(fp8_t *out, uint64_t *state)
{
    fp_vec_t lane[8];

    for (int ch = 0; ch < 8; ch++) {
        random_fp51_lt_p(lane[ch], state);
    }
    test_fp8_pack_8elements(out, lane);
}

static void
random_vfp2_lt_p(vfp2_t *out, uint64_t *state)
{
    random_fp8_lt_p(&out->re, state);
    random_fp8_lt_p(&out->im, state);
}

static void
product_coord_2x(vfp2_t *out, const vfp2_t *product, int coord)
{
    __m512i idx;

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
product_to_theta_2x_lazy_shape(theta_point_2x51_t *out,
                               const vfp2_t P[THETA_PRODUCT_2X_WORDS],
                               const vfp2_t N[THETA_MATRIX_COLUMNS])
{
    vfp2_t product, coord, acc, term;

    fp2_mul_8x1x1w(&product, &P[THETA_PRODUCT_LEFT], &P[THETA_PRODUCT_RIGHT]);
    product_coord_2x(&coord, &product, 0);
    fp2_mul_8x1x1w(&acc, &coord, &N[0]);
    product_coord_2x(&coord, &product, 1);
    fp2_mul_8x1x1w(&term, &coord, &N[1]);
    mp2_add_8x1x1w(&acc, &acc, &term);
    product_coord_2x(&coord, &product, 2);
    fp2_mul_8x1x1w(&term, &coord, &N[2]);
    mp2_add_8x1x1w(&acc, &acc, &term);
    product_coord_2x(&coord, &product, 3);
    fp2_mul_8x1x1w(&term, &coord, &N[3]);
    mp2_add_8x1x1w(&out->c, &acc, &term);
}

static int
check_lt4p_consumer_contract(void)
{
    vfp2_t a, b, lazy_a, lazy_b;
    vfp2_t strict, lazy;

    vfp2_near_p(&a, 19);
    vfp2_near_p(&b, 503);
    vfp2_add_p_times(&lazy_a, &a, 3);
    vfp2_add_p_times(&lazy_b, &b, 3);

    if (!vfp2_lt_np_local(&lazy_a, 4) || !vfp2_lt_np_local(&lazy_b, 4)) {
        printf("lazy <4p input construction exceeded 4p\n");
        return 0;
    }

    fp2_sqr_8x1x1w(&strict, &a);
    if (!vfp2_lt_np_local(&strict, 8)) {
        printf("sqr strict output exceeded 8p\n");
        return 0;
    }
    fp2_sqr_8x1x1w(&lazy, &lazy_a);
    if (!vfp2_equal_mod_p_local("sqr lazy <4p", &lazy, &strict)) {
        return 0;
    }
    if (!vfp2_lt_np_local(&lazy, 8)) {
        printf("sqr lazy <4p output exceeded 8p\n");
        return 0;
    }

    fp2_mul_8x1x1w(&strict, &a, &b);
    if (!vfp2_lt_np_local(&strict, 8)) {
        printf("mul strict output exceeded 8p\n");
        return 0;
    }
    fp2_mul_8x1x1w(&lazy, &lazy_a, &lazy_b);
    if (!vfp2_equal_mod_p_local("mul lazy <4p", &lazy, &strict)) {
        return 0;
    }
    if (!vfp2_lt_np_local(&lazy, 8)) {
        printf("mul lazy <4p output exceeded 8p\n");
        return 0;
    }
    return 1;
}

static int
check_4x2_lt4p_consumer_contract(void)
{
    fp8_t a, b, lazy_a, lazy_b;
    fp8_t strict, lazy;

    fp8_near_p(&a, 733);
    fp8_near_p(&b, 1291);
    fp8_add_p_times(&lazy_a, &a, 3);
    fp8_add_p_times(&lazy_b, &b, 3);

    if (!fp8_lt_np_local(&lazy_a, 4) || !fp8_lt_np_local(&lazy_b, 4)) {
        printf("4x2 lazy <4p input construction exceeded 4p\n");
        return 0;
    }

    fp2_sqr_4x2x1w(&strict, &a);
    if (!fp8_lt_np_local(&strict, 8)) {
        printf("4x2 sqr strict output exceeded 8p\n");
        return 0;
    }
    fp2_sqr_4x2x1w(&lazy, &lazy_a);
    if (!fp8_equal_mod_p_local("4x2 sqr lazy <4p", &lazy, &strict)) {
        return 0;
    }
    if (!fp8_lt_np_local(&lazy, 8)) {
        printf("4x2 sqr lazy <4p output exceeded 8p\n");
        return 0;
    }

    fp2_mul_4x2x1w(&strict, &a, &b);
    if (!fp8_lt_np_local(&strict, 8)) {
        printf("4x2 mul strict output exceeded 8p\n");
        return 0;
    }
    fp2_mul_4x2x1w(&lazy, &lazy_a, &lazy_b);
    if (!fp8_equal_mod_p_local("4x2 mul lazy <4p", &lazy, &strict)) {
        return 0;
    }
    if (!fp8_lt_np_local(&lazy, 8)) {
        printf("4x2 mul lazy <4p output exceeded 8p\n");
        return 0;
    }
    return 1;
}

static int
check_raw_sum_lt8p_square_contract(void)
{
    vfp2_t terms[4], lazy, reduced, strict, sq_reduced, sq_strict, sq_lazy;

    for (int i = 0; i < 4; i++) {
        vfp2_near_p(&terms[i], 1009 + (uint64_t)(263 * i));
        vfp2_add_p_times(&terms[i], &terms[i], 1);
    }

    mp2_add_8x1x1w(&lazy, &terms[0], &terms[1]);
    mp2_add_8x1x1w(&lazy, &lazy, &terms[2]);
    mp2_add_8x1x1w(&lazy, &lazy, &terms[3]);
    if (!vfp2_lt_np_local(&lazy, 8)) {
        printf("raw ProductToTheta-style sum exceeded 8p\n");
        return 0;
    }
    if (vfp2_lt_np_local(&lazy, 4)) {
        printf("raw ProductToTheta-style sum did not exercise the high <8p range\n");
        return 0;
    }

    reduced = lazy;
    vfp2_reduce_lt8p_to_lt4p(&reduced);
    if (!vfp2_lt_np_local(&reduced, 4)) {
        printf("raw ProductToTheta-style sum reduction did not reach 4p\n");
        return 0;
    }
    strict = lazy;
    vfp2_reduce_lt8p_to_lt2p(&strict);
    fp2_sqr_8x1x1w(&sq_reduced, &reduced);
    fp2_sqr_8x1x1w(&sq_strict, &strict);
    fp2_sqr_8x1x1w(&sq_lazy, &lazy);
    if (!vfp2_equal_mod_p_local("sqr raw-sum direct <8p", &sq_lazy, &sq_strict) ||
        !fp8_lt_np_local(&sq_lazy.re, 7) || !fp8_lt_np_local(&sq_lazy.im, 6)) {
        printf("raw-sum S8 natural range or value mismatch\n");
        return 0;
    }
    if (!vfp2_equal_mod_p_local("sqr raw-sum reduced <4p", &sq_reduced, &sq_strict)) {
        return 0;
    }
    if (!vfp2_lt_np_local(&sq_strict, 8)) {
        printf("sqr raw-sum strict output exceeded 8p\n");
        return 0;
    }
    if (!vfp2_lt_np_local(&sq_reduced, 8)) {
        printf("sqr raw-sum reduced <4p output exceeded 8p\n");
        return 0;
    }
    return 1;
}

static int
check_raw_sum_4x2_lt8p_square_contract(void)
{
    fp8_t terms[4], lazy, reduced, strict, sq_reduced, sq_strict, sq_lazy;

    for (int i = 0; i < 4; i++) {
        fp8_near_p(&terms[i], 2333 + (uint64_t)(181 * i));
        fp8_add_p_times(&terms[i], &terms[i], 1);
    }

    mp_add8x1w(&lazy, &terms[0], &terms[1]);
    mp_add8x1w(&lazy, &lazy, &terms[2]);
    mp_add8x1w(&lazy, &lazy, &terms[3]);
    if (!fp8_lt_np_local(&lazy, 8)) {
        printf("4x2 raw sum exceeded 8p\n");
        return 0;
    }
    if (fp8_lt_np_local(&lazy, 4)) {
        printf("4x2 raw sum did not exercise the high <8p range\n");
        return 0;
    }

    reduced = lazy;
    fp8_reduce_lt8p_to_lt4p(&reduced);
    if (!fp8_lt_np_local(&reduced, 4)) {
        printf("4x2 raw sum reduction did not reach 4p\n");
        return 0;
    }
    strict = lazy;
    fp8_reduce_lt8p_to_lt2p(&strict);
    fp2_sqr_4x2x1w(&sq_reduced, &reduced);
    fp2_sqr_4x2x1w(&sq_strict, &strict);
    fp2_sqr_4x2x1w(&sq_lazy, &lazy);
    if (!fp8_equal_mod_p_local("4x2 sqr raw-sum direct <8p", &sq_lazy, &sq_strict) ||
        !fp8_lt_np_local(&sq_lazy, 7)) {
        printf("4x2 raw-sum S8 natural range or value mismatch\n");
        return 0;
    }
    if (!fp8_equal_mod_p_local("4x2 sqr raw-sum reduced <4p", &sq_reduced, &sq_strict)) {
        return 0;
    }
    if (!fp8_lt_np_local(&sq_strict, 8)) {
        printf("4x2 sqr raw-sum strict output exceeded 8p\n");
        return 0;
    }
    if (!fp8_lt_np_local(&sq_reduced, 8)) {
        printf("4x2 sqr raw-sum reduced <4p output exceeded 8p\n");
        return 0;
    }
    return 1;
}

static int
check_product_to_theta_2x_lazy_square_contract(void)
{
    uint64_t state = 0x4d595df4d0f33173ULL;

    for (int round = 0; round < 96; round++) {
        vfp2_t P[THETA_PRODUCT_2X_WORDS];
        vfp2_t N[THETA_MATRIX_COLUMNS];
        theta_point_2x51_t lazy, strict, public_strict;
        vfp2_t reduced, sq_reduced, sq_strict, sq_lazy;

        random_vfp2_lt_p(&P[THETA_PRODUCT_LEFT], &state);
        random_vfp2_lt_p(&P[THETA_PRODUCT_RIGHT], &state);
        for (int i = 0; i < THETA_MATRIX_COLUMNS; i++) {
            random_vfp2_lt_p(&N[i], &state);
        }

        product_to_theta_2x_lazy_shape(&lazy, P, N);
        if (!vfp2_lt_np_local(&lazy.c, 8)) {
            printf("ProductToTheta2x lazy shape exceeded 8p round=%d\n", round);
            return 0;
        }

        strict = lazy;
        vfp2_reduce_lt8p_to_lt2p(&strict.c);
        reduced = lazy.c;
        vfp2_reduce_lt8p_to_lt4p(&reduced);
        if (!vfp2_lt_np_local(&reduced, 4)) {
            printf("ProductToTheta2x lazy reduction did not reach 4p round=%d\n", round);
            return 0;
        }
        gluing_product_to_theta_2x(&public_strict, P, N);
        if (!vfp2_equal_mod_p_local("ProductToTheta2x public strict", &public_strict.c, &strict.c)) {
            printf("ProductToTheta2x strict mismatch round=%d\n", round);
            return 0;
        }

        fp2_sqr_8x1x1w(&sq_reduced, &reduced);
        fp2_sqr_8x1x1w(&sq_strict, &strict.c);
        fp2_sqr_8x1x1w(&sq_lazy, &lazy.c);
        if (!vfp2_equal_mod_p_local("ProductToTheta2x direct lazy sqr", &sq_lazy, &sq_strict) ||
            !fp8_lt_np_local(&sq_lazy.re, 7) || !fp8_lt_np_local(&sq_lazy.im, 6)) {
            printf("ProductToTheta S8 natural range or value mismatch\n");
            return 0;
        }
        if (!vfp2_equal_mod_p_local("ProductToTheta2x reduced lazy sqr", &sq_reduced, &sq_strict)) {
            printf("ProductToTheta2x lazy square mismatch round=%d\n", round);
            return 0;
        }
        if (!vfp2_lt_np_local(&sq_strict, 8)) {
            printf("ProductToTheta2x strict square output exceeded 8p round=%d\n", round);
            return 0;
        }
        if (!vfp2_lt_np_local(&sq_reduced, 8)) {
            printf("ProductToTheta2x reduced lazy square output exceeded 8p round=%d\n", round);
            return 0;
        }
    }
    return 1;
}

/* Independent integer oracle for raw Montgomery integers, natural REDC output
 * bounds, normalized limbs, and in-place squaring. */
static void
fp51_to_mpz(mpz_t out, const fp_vec_t in)
{
    mpz_set_ui(out, 0);
    for (int i = FP51_LIMBS - 1; i >= 0; i--) {
        mpz_mul_2exp(out, out, FP51_RADIX);
        mpz_add_ui(out, out, in[i]);
    }
}

static int
check_wide_square_oracle(void)
{
    const unsigned edge_multiple[] = { 0, 0, 1, 1, 1, 2, 2, 4, 4, 4, 6, 8, 8 };
    const int edge_delta[] = { 0, 1, -1, 0, 1, -1, 0, -1, 0, 1, 0, -2, -1 };
    const unsigned edges = sizeof(edge_multiple) / sizeof(edge_multiple[0]);
    uint64_t state = 0xf38a5c672194de0bULL;
    mpz_t p, rinv, x, y, want, tmp, got, bound;
    int ok = 1;

    mpz_inits(p, rinv, x, y, want, tmp, got, bound, NULL);
    fp51_to_mpz(p, P51);
    mpz_set_ui(rinv, 1);
    mpz_mul_2exp(rinv, rinv, FP51_RADIX * FP51_LIMBS);
    mpz_invert(rinv, rinv, p);

    for (unsigned round = 0; round < 4096 && ok; round++) {
        fp_vec_t re[8], im[8], got_re[8], got_im[8], packed[8], got_packed[8];
        vfp2_t a, square, alias;
        fp8_t a4, square4, alias4;

        for (unsigned lane = 0; lane < 8; lane++) {
            const unsigned sample = round * 8 + lane;
            fp_vec_t *parts[] = { &re[lane], &im[lane] };
            for (unsigned part = 0; part < 2; part++) {
                fp_vec_t *v = parts[part];
                if (sample < edges * edges) {
                    const unsigned edge = part == 0 ? sample / edges : sample % edges;
                    mpz_mul_ui(tmp, p, edge_multiple[edge]);
                    if (edge_delta[edge] < 0) {
                        mpz_sub_ui(tmp, tmp, -edge_delta[edge]);
                    } else {
                        mpz_add_ui(tmp, tmp, edge_delta[edge]);
                    }
                    for (int i = 0; i < FP51_LIMBS; i++) {
                        (*v)[i] = mpz_get_ui(tmp) & FP51_MASK;
                        mpz_fdiv_q_2exp(tmp, tmp, FP51_RADIX);
                    }
                } else {
                    random_fp51_lt_p(*v, &state);
                    fp51_add_p_times_local(*v, next_u64(&state) & 7);
                }
            }
        }
        test_fp8_pack_8elements(&a.re, re);
        test_fp8_pack_8elements(&a.im, im);
        fp2_sqr_8x1x1w(&square, &a);
        if (!fp8_limbs_normalized(&square.re) || !fp8_limbs_normalized(&square.im)) {
            printf("wide square 8x limb overflow round=%u\n", round);
            ok = 0;
            break;
        }
        alias = a;
        fp2_sqr_8x1x1w(&alias, &alias);
        if (memcmp(&alias, &square, sizeof(square)) != 0) {
            printf("wide square 8x alias mismatch round=%u\n", round);
            ok = 0;
            break;
        }
        test_fp8_unpack_8elements(got_re, &square.re);
        test_fp8_unpack_8elements(got_im, &square.im);
        for (unsigned lane = 0; lane < 4; lane++) {
            memcpy(packed[2 * lane], re[lane], sizeof(fp_vec_t));
            memcpy(packed[2 * lane + 1], im[lane], sizeof(fp_vec_t));
        }
        test_fp8_pack_8elements(&a4, packed);
        fp2_sqr_4x2x1w(&square4, &a4);
        if (!fp8_limbs_normalized(&square4)) {
            printf("wide square 4x limb overflow round=%u\n", round);
            ok = 0;
            break;
        }
        alias4 = a4;
        fp2_sqr_4x2x1w(&alias4, &alias4);
        if (memcmp(&alias4, &square4, sizeof(square4)) != 0) {
            printf("wide square 4x alias mismatch round=%u\n", round);
            ok = 0;
            break;
        }
        test_fp8_unpack_8elements(got_packed, &square4);

        for (unsigned lane = 0; lane < 8 && ok; lane++) {
            fp51_to_mpz(x, re[lane]);
            fp51_to_mpz(y, im[lane]);
            for (unsigned part = 0; part < 2; part++) {
                if (part == 0) {
                    mpz_mul(want, x, x);
                    mpz_mul(tmp, y, y);
                    mpz_sub(want, want, tmp);
                } else {
                    mpz_mul(want, x, y);
                    mpz_mul_ui(want, want, 2);
                }
                mpz_mul(want, want, rinv);
                mpz_mod(want, want, p);
                fp51_to_mpz(got, part == 0 ? got_re[lane] : got_im[lane]);
                mpz_mul_ui(bound, p, part == 0 ? 7 : 6);
                if (mpz_cmp(got, bound) >= 0) {
                    printf("wide square range mismatch round=%u lane=%u part=%u\n", round, lane, part);
                    ok = 0;
                    break;
                }
                mpz_mod(got, got, p);
                if (mpz_cmp(got, want) != 0 ||
                    (lane < 4 && memcmp(got_packed[2 * lane + part],
                                       part == 0 ? got_re[lane] : got_im[lane], sizeof(fp_vec_t)) != 0)) {
                    printf("wide square oracle mismatch round=%u lane=%u part=%u\n", round, lane, part);
                    ok = 0;
                    break;
                }
            }
        }
    }
    mpz_clears(p, rinv, x, y, want, tmp, got, bound, NULL);
    if (ok) {
        printf("wide square: 32768 S8 / 16384 S4 inputs and aliases, GMP oracle PASS\n");
    }
    return ok;
}

/* The 4p-5 case produces a natural imaginary component above 2p.
 * Main multiplication permits it; comparison entries still contract to <2p. */
static int
check_symmetric_mul_oracle(void)
{
    const unsigned multiple[] = { 0, 0, 1, 1, 1, 2, 2, 3, 3, 4, 4 };
    const int delta[] = { 0, 1, -1, 0, 1, -1, 0, -1, 0, -5, -1 };
    const unsigned edges = sizeof(multiple) / sizeof(multiple[0]);
    uint64_t state = 0xb47ce582d1906fa3ULL;
    mpz_t p, rinv, x[4], want, tmp, got, bound;
    int ok = 1;

    mpz_inits(p, rinv, x[0], x[1], x[2], x[3], want, tmp, got, bound, NULL);
    fp51_to_mpz(p, P51);
    mpz_set_ui(rinv, 1);
    mpz_mul_2exp(rinv, rinv, FP51_RADIX * FP51_LIMBS);
    mpz_invert(rinv, rinv, p);
    for (unsigned round = 0; round < 4096 && ok; round++) {
        fp_vec_t input[4][8], packed_a[8], packed_b[8], output[4][2][8], packed_out[8];
        vfp2_t a, b, product[2], alias;
        fp8_t a4, b4, product4, alias4;

        random_vfp2_lt_p(&a, &state);
        random_vfp2_lt_p(&b, &state);
        vfp2_add_p_times(&a, &a, 3);
        vfp2_add_p_times(&b, &b, 3);
        test_fp8_unpack_8elements(input[0], &a.re);
        test_fp8_unpack_8elements(input[1], &a.im);
        test_fp8_unpack_8elements(input[2], &b.re);
        test_fp8_unpack_8elements(input[3], &b.im);
        for (unsigned lane = 0; lane < 8; lane++) {
            unsigned sample = round == 0 ? 0 : round * 8 + lane - 8;
            for (unsigned part = 0; part < 4; part++) {
                if (round == 0 || round * 8 + lane < edges * edges * edges * edges + 8) {
                    const unsigned edge = round == 0 ? 9 : sample % edges;
                    sample /= edges;
                    mpz_mul_ui(tmp, p, multiple[edge]);
                    if (delta[edge] < 0) {
                        mpz_sub_ui(tmp, tmp, -delta[edge]);
                    } else {
                        mpz_add_ui(tmp, tmp, delta[edge]);
                    }
                    for (int i = 0; i < FP51_LIMBS; i++) {
                        input[part][lane][i] = mpz_get_ui(tmp) & FP51_MASK;
                        mpz_fdiv_q_2exp(tmp, tmp, FP51_RADIX);
                    }
                }
            }
        }
        test_fp8_pack_8elements(&a.re, input[0]);
        test_fp8_pack_8elements(&a.im, input[1]);
        test_fp8_pack_8elements(&b.re, input[2]);
        test_fp8_pack_8elements(&b.im, input[3]);
        for (int implementation = 0; implementation < 2; implementation++) {
            void (*mul)(vfp2_t *, const vfp2_t *, const vfp2_t *) =
                implementation == 0 ? fp2_mul_8x1x1w : fp2_mul_8x1x1w_2rdc;
            mul(&product[implementation], &a, &b);
            alias = a;
            mul(&alias, &alias, &b);
            ok &= memcmp(&alias, &product[implementation], sizeof(alias)) == 0;
            alias = b;
            mul(&alias, &a, &alias);
            ok &= memcmp(&alias, &product[implementation], sizeof(alias)) == 0;
            ok &= fp8_limbs_normalized(&product[implementation].re) &&
                  fp8_limbs_normalized(&product[implementation].im);
            test_fp8_unpack_8elements(output[implementation][0], &product[implementation].re);
            test_fp8_unpack_8elements(output[implementation][1], &product[implementation].im);
        }
        for (unsigned batch = 0; batch < 2; batch++) {
            for (unsigned lane = 0; lane < 4; lane++) {
                memcpy(packed_a[2 * lane], input[0][4 * batch + lane], sizeof(fp_vec_t));
                memcpy(packed_a[2 * lane + 1], input[1][4 * batch + lane], sizeof(fp_vec_t));
                memcpy(packed_b[2 * lane], input[2][4 * batch + lane], sizeof(fp_vec_t));
                memcpy(packed_b[2 * lane + 1], input[3][4 * batch + lane], sizeof(fp_vec_t));
            }
            test_fp8_pack_8elements(&a4, packed_a);
            test_fp8_pack_8elements(&b4, packed_b);
            for (int implementation = 2; implementation < 4; implementation++) {
                void (*mul)(fp8_t *, const fp8_t *, const fp8_t *) =
                    implementation == 2 ? fp2_mul_4x2x1w : fp2_mul_4x2x1w_1rdc;
                mul(&product4, &a4, &b4);
                alias4 = a4;
                mul(&alias4, &alias4, &b4);
                ok &= memcmp(&alias4, &product4, sizeof(alias4)) == 0;
                alias4 = b4;
                mul(&alias4, &a4, &alias4);
                ok &= memcmp(&alias4, &product4, sizeof(alias4)) == 0;
                ok &= fp8_limbs_normalized(&product4);
                test_fp8_unpack_8elements(packed_out, &product4);
                for (unsigned lane = 0; lane < 4; lane++) {
                    memcpy(output[implementation][0][4 * batch + lane], packed_out[2 * lane], sizeof(fp_vec_t));
                    memcpy(output[implementation][1][4 * batch + lane], packed_out[2 * lane + 1], sizeof(fp_vec_t));
                }
            }
        }
        if (!ok) {
            printf("symmetric mul alias/limb failure round=%u\n", round);
        }
        for (unsigned lane = 0; lane < 8 && ok; lane++) {
            for (unsigned part = 0; part < 4; part++) {
                fp51_to_mpz(x[part], input[part][lane]);
            }
            for (unsigned part = 0; part < 2 && ok; part++) {
                mpz_mul(want, x[0], x[2 + part]);
                mpz_mul(tmp, x[1], x[3 - part]);
                if (part == 0) {
                    mpz_sub(want, want, tmp);
                } else {
                    mpz_add(want, want, tmp);
                }
                mpz_mul(want, want, rinv);
                mpz_mod(want, want, p);
                for (int implementation = 0; implementation < 4; implementation++) {
                    fp51_to_mpz(got, output[implementation][part][lane]);
                    mpz_mul_ui(bound, p, part == 1 ? 3 : 2);
                    if (mpz_cmp(got, bound) >= 0) {
                        printf("symmetric mul range: impl=%d round=%u lane=%u part=%u\n",
                               implementation, round, lane, part);
                        ok = 0;
                    }
                    mpz_mod(got, got, p);
                    if (mpz_cmp(got, want) != 0) {
                        printf("symmetric mul value: impl=%d round=%u lane=%u part=%u\n",
                               implementation, round, lane, part);
                        ok = 0;
                    }
                }
            }
        }
        if (!ok) {
            printf("symmetric mul mismatch round=%u\n", round);
        }
    }
    mpz_clears(p, rinv, x[0], x[1], x[2], x[3], want, tmp, got, bound, NULL);
    printf("symmetric multiplication: 32768 inputs per M8/M4 implementation and aliases, GMP oracle %s\n",
           ok ? "PASS" : "FAIL");
    return ok;
}

static int
check_asymmetric_mul_oracle(void)
{
    uint64_t state = 0x768e291baf3465cdULL;
    mpz_t p, rinv, ar, ai, br, bi, want, tmp, got, bound;
    int ok = 1;

    mpz_inits(p, rinv, ar, ai, br, bi, want, tmp, got, bound, NULL);
    fp51_to_mpz(p, P51);
    mpz_set_ui(rinv, 1);
    mpz_mul_2exp(rinv, rinv, FP51_RADIX * FP51_LIMBS);
    mpz_invert(rinv, rinv, p);
    for (int mode = 0; mode < 4 && ok; mode++) {
        for (int round = 0; round < 1024 && ok; round++) {
            vfp2_t a, b, product, alias, matrix[4];
            fp_vec_t a_re[8], a_im[8], b_re[8], b_im[8], re[8], im[8];

            random_vfp2_lt_p(&a, &state);
            if (mode == 0) {
                random_vfp2_lt_p(&b, &state);
                vfp2_add_p_times(&a, &a, 5);
                vfp2_add_p_times(&b, &b, 1);
            } else if (mode >= 2) {
                /* Change-of-basis N0 <3p, consumed by <6p or <4p operands. */
                random_vfp2_lt_p(&b, &state);
                if (round < 4) {
                    vfp2_near_p(&a, 1 + (uint64_t)round);
                    vfp2_near_p(&b, 101 + (uint64_t)round);
                }
                vfp2_add_p_times(&a, &a, mode == 2 ? 5 : 3);
                vfp2_add_p_times(&b, &b, 2);
            } else {
                vfp2_add_p_times(&a, &a, 7);
                theta_chain_select_splitting_matrix_2x51(matrix, 1u << (round % 10));
                b = matrix[(round / 10) % 4];
            }
            fp2_mul_8x1x1w(&product, &a, &b);
            if (!fp8_lt_np_local(&product.re, 2) ||
                !fp8_lt_np_local(&product.im, mode == 2 ? 3 : 2)) {
                ok = 0;
                break;
            }
            alias = a;
            fp2_mul_8x1x1w(&alias, &alias, &b);
            if (memcmp(&alias, &product, sizeof(product)) != 0) {
                ok = 0;
                break;
            }
            alias = b;
            fp2_mul_8x1x1w(&alias, &a, &alias);
            if (memcmp(&alias, &product, sizeof(product)) != 0) {
                ok = 0;
                break;
            }
            test_fp8_unpack_8elements(a_re, &a.re);
            test_fp8_unpack_8elements(a_im, &a.im);
            test_fp8_unpack_8elements(b_re, &b.re);
            test_fp8_unpack_8elements(b_im, &b.im);
            test_fp8_unpack_8elements(re, &product.re);
            test_fp8_unpack_8elements(im, &product.im);
            for (int lane = 0; lane < 8 && ok; lane++) {
                fp51_to_mpz(ar, a_re[lane]);
                fp51_to_mpz(ai, a_im[lane]);
                fp51_to_mpz(br, b_re[lane]);
                fp51_to_mpz(bi, b_im[lane]);
                for (int part = 0; part < 2; part++) {
                    mpz_mul(want, ar, part == 0 ? br : bi);
                    mpz_mul(tmp, ai, part == 0 ? bi : br);
                    if (part == 0) {
                        mpz_sub(want, want, tmp);
                    } else {
                        mpz_add(want, want, tmp);
                    }
                    mpz_mul(want, want, rinv);
                    mpz_mod(want, want, p);
                    fp51_to_mpz(got, part == 0 ? re[lane] : im[lane]);
                    mpz_mul_ui(bound, p, (mode == 2 && part == 1) ? 3 : 2);
                    if (mpz_cmp(got, bound) >= 0) {
                        ok = 0;
                        break;
                    }
                    mpz_mod(got, got, p);
                    if (mpz_cmp(got, want) != 0) {
                        ok = 0;
                        break;
                    }
                }
            }
        }
    }
    mpz_clears(p, rinv, ar, ai, br, bi, want, tmp, got, bound, NULL);
    printf("asymmetric multiplication: 32768 inputs (including 6p x 3p and 4p x 3p) and aliases, GMP oracle %s\n", ok ? "PASS" : "FAIL");
    return ok;
}

/* Adding multiples of p must not change any evaluated field element. Exercise
 * the removed input reductions, including every hp tail and output aliasing. */
/* Match the real HD consumers: seed M4 -> M4, S8 -> M8, and the
 * ADDComponents S4 -> M6 path. Strict temporaries supply an independent
 * reduction placement; natural intermediates must actually cross 2p. */
static int
check_natural_consumer_chains(void)
{
    uint64_t state = 0x6894ced57a82b013ULL;
    unsigned wide_square = 0, wide_seed = 0;

    for (unsigned round = 0; round < 1024; round++) {
        vfp2_t a, b, wide, bounded, got, expected;
        fp8_t a4, b4, wide4, bounded4, got4, expected4;

        random_vfp2_lt_p(&a, &state);
        random_vfp2_lt_p(&b, &state);
        vfp2_add_p_times(&a, &a, 7);
        vfp2_add_p_times(&b, &b, 1);
        fp2_sqr_8x1x1w(&wide, &a);
        wide_square |= !vfp2_lt_np_local(&wide, 2);
        bounded = wide;
        vfp2_reduce_lt8p_to_lt2p(&bounded);
        fp2_mul_8x1x1w(&expected, &bounded, &b);
        fp2_mul_8x1x1w(&got, &wide, &b);
        if (!vfp2_lt_np_local(&got, 2) ||
            !vfp2_equal_mod_p_local("S8 -> M2", &got, &expected)) return 0;
        fp2_mul_8x1x1w(&wide, &wide, &b);
        if (memcmp(&wide, &got, sizeof(got)) != 0) return 0;

        fp8_near_p(&a4, 5 + round);
        fp8_near_p(&b4, 7 + round);
        fp8_add_p_times(&a4, &a4, 3);
        fp8_add_p_times(&b4, &b4, 3);
        fp2_mul_4x2x1w(&wide4, &a4, &b4);
        wide_seed |= !fp8_lt_np_local(&wide4, 2);
        fp_condsub_8x1w(&bounded4, &wide4, P51_X2);
        fp2_mul_4x2x1w(&expected4, &bounded4, &b4);
        fp2_mul_4x2x1w(&got4, &wide4, &b4);
        if (!fp8_lt_np_local(&got4, 2) ||
            !fp8_equal_mod_p_local("M4x4 -> M4", &got4, &expected4)) return 0;

        fp2_sqr4p_4x2x1w(&wide4, &a4);
        fp_condsub_8x1w(&bounded4, &wide4, P51_X2);
        fp8_add_p_times(&b4, &b4, 2);
        fp2_mul_4x2x1w(&expected4, &bounded4, &b4);
        fp2_mul_4x2x1w(&got4, &wide4, &b4);
        if (!fp8_lt_np_local(&got4, 2) ||
            !fp8_equal_mod_p_local("S4 -> M6", &got4, &expected4)) return 0;

        fp2_sqr2p_4x2x1w(&expected4, &bounded4);
        fp2_sqr4p_4x2x1w(&got4, &wide4);
        if (!fp8_lt_np_local(&got4, 2) ||
            !fp8_equal_mod_p_local("S4 -> S4", &got4, &expected4)) return 0;
    }
    if (!wide_square || !wide_seed) {
        printf("natural consumers did not exercise an intermediate above 2p\n");
        return 0;
    }
    printf("natural HD consumers: S8->M2, M4x4->M4, S4->M6/S4 PASS\n");
    return 1;
}

static int
check_lifted_hd_inputs(void)
{
    uint64_t state = 0x387926ac154bd0efULL;

    for (int round = 0; round < 64; round++) {
        theta_point_2x51_t P, wide, I, lifted_I, expected, got, hp[9], hp_ref[9];
        vfp2_t p8[4], wide8[4], i8[4], expected8[4], got8[4];
        vfp2_t dual, null;
        random_vfp2_lt_p(&P.c, &state);
        random_vfp2_lt_p(&I.c, &state);
        random_vfp2_lt_p(&dual, &state);
        random_vfp2_lt_p(&null, &state);
        vfp2_add_p_times(&wide.c, &P.c, round & 7);
        vfp2_add_p_times(&lifted_I.c, &I.c, 4);
        for (int no_h = 0; no_h < 2; no_h++) {
            if (no_h) {
                generic_eval_2x_no_h(&expected, &P, &I);
                got = wide;
                generic_eval_2x_no_h(&got, &got, &lifted_I);
            } else {
                generic_eval_2x(&expected, &P, &I);
                got = wide;
                generic_eval_2x(&got, &got, &lifted_I);
            }
            if (!vfp2_equal_mod_p_local("lifted generic 2x", &got.c, &expected.c)) return 0;
            for (int count = 1; count <= 17; count++) {
                for (int slot = 0; slot < (count + 1) / 2; slot++) {
                    hp[slot] = wide;
                    hp_ref[slot] = P;
                }
                if (no_h) {
                    generic_eval_hp_no_h(hp_ref, count, &I);
                    generic_eval_hp_no_h(hp, count, &lifted_I);
                } else {
                    generic_eval_hp(hp_ref, count, &I);
                    generic_eval_hp(hp, count, &lifted_I);
                }
                for (int slot = 0; slot < (count + 1) / 2; slot++) {
                    if (!vfp2_equal_mod_p_local("lifted generic hp", &hp[slot].c, &hp_ref[slot].c)) return 0;
                }
            }
        }
        theta_dbl_2x(&expected, &P, &dual, &null);
        got = wide;
        theta_dbl_2x(&got, &got, &dual, &null);
        if (!vfp2_equal_mod_p_local("lifted theta dbl", &got.c, &expected.c)) return 0;
        for (int coord = 0; coord < 4; coord++) {
            random_vfp2_lt_p(&p8[coord], &state);
            vfp2_add_p_times(&wide8[coord], &p8[coord], (round + coord) & 7);
            i8[coord] = I.c;
        }
        generic_eval_8x(expected8, p8, i8);
        generic_eval_8x(got8, wide8, i8);
        for (int coord = 0; coord < 4; coord++) {
            if (!vfp2_equal_mod_p_local("lifted generic 8x", &got8[coord], &expected8[coord])) return 0;
        }
        generic_eval_4x(expected8, p8, i8);
        generic_eval_4x(got8, wide8, i8);
        for (int coord = 0; coord < 2; coord++) {
            if (!vfp2_equal_mod_p_local("lifted generic 4x", &got8[coord], &expected8[coord])) return 0;
        }
        generic_eval_4x_no_h(expected8, p8, i8);
        generic_eval_4x_no_h(got8, wide8, i8);
        for (int coord = 0; coord < 2; coord++) {
            if (!vfp2_equal_mod_p_local("lifted generic 4x no_h", &got8[coord], &expected8[coord])) return 0;
        }
    }
    printf("lifted HD inputs: 64 batches, 2x/4x/8x/dbl and hp sizes 1..17 PASS\n");
    return 1;
}

int
hd_boundary_correctness(void)
{
    if (!check_wide_square_oracle()) {
        return 1;
    }
    if (!check_symmetric_mul_oracle() || !check_asymmetric_mul_oracle() ||
        !check_natural_consumer_chains() || !check_lifted_hd_inputs()) {
        return 1;
    }
    if (!check_lt4p_consumer_contract()) {
        return 1;
    }
    if (!check_4x2_lt4p_consumer_contract()) {
        return 1;
    }
    if (!check_raw_sum_lt8p_square_contract()) {
        return 1;
    }
    if (!check_raw_sum_4x2_lt8p_square_contract()) {
        return 1;
    }
    if (!check_product_to_theta_2x_lazy_square_contract()) {
        return 1;
    }

    printf("hd-boundary: r51p863 <8p square, asymmetric mul and lazy producer contracts passed\n");
    return 0;
}
