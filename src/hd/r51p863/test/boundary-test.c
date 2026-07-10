#include <fp863_vec.h>
#include <hd_opt.h>

#include <stdint.h>
#include <stdio.h>
#include <string.h>

static int
fp51_lt_p_local(const fp51_t a)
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
fp51_sub_p_once_local(fp51_t a)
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
fp51_add_p_once_local(fp51_t a)
{
    __uint128_t carry = 0;

    for (int i = 0; i < FP51_LIMBS; i++) {
        carry += (__uint128_t)a[i] + P51[i];
        a[i] = (uint64_t)carry & FP51_MASK;
        carry >>= FP51_RADIX;
    }
}

static void
fp51_add_p_times_local(fp51_t a, unsigned count)
{
    for (unsigned i = 0; i < count; i++) {
        fp51_add_p_once_local(a);
    }
}

static void
fp51_normalize_mod_p_local(fp51_t out, const fp51_t in)
{
    memcpy(out, in, sizeof(fp51_t));
    for (int i = 0; i < 32 && !fp51_lt_p_local(out); i++) {
        fp51_sub_p_once_local(out);
    }
}

static int
fp51_equal_mod_p_local(const fp51_t a, const fp51_t b)
{
    fp51_t ar, br;

    fp51_normalize_mod_p_local(ar, a);
    fp51_normalize_mod_p_local(br, b);
    return memcmp(ar, br, sizeof(fp51_t)) == 0;
}

static int
fp51_lt_np_local(const fp51_t a, int n)
{
    fp51_t t;

    memcpy(t, a, sizeof(fp51_t));
    for (int i = 0; i < n - 1 && !fp51_lt_p_local(t); i++) {
        fp51_sub_p_once_local(t);
    }
    return fp51_lt_p_local(t);
}

static void
fp51_set_p_minus_u64(fp51_t out, uint64_t delta)
{
    memcpy(out, P51, sizeof(fp51_t));
    out[0] -= delta;
}

static void
fp8_near_p(fp8_51 *out, uint64_t seed)
{
    fp51_t lane[8];

    for (int ch = 0; ch < 8; ch++) {
        fp51_set_p_minus_u64(lane[ch], seed + (uint64_t)(17 * ch + 1));
    }
    fp8_51_pack(out, lane);
}

static void
vfp2_near_p(vfp2_t *out, uint64_t seed)
{
    fp8_near_p(&out->re, seed);
    fp8_near_p(&out->im, seed + 211);
}

static void
fp8_add_p_times(fp8_51 *out, const fp8_51 *in, unsigned count)
{
    fp51_t lane[8];

    fp8_51_unpack(lane, in);
    for (int ch = 0; ch < 8; ch++) {
        fp51_add_p_times_local(lane[ch], count);
    }
    fp8_51_pack(out, lane);
}

static void
vfp2_add_p_times(vfp2_t *out, const vfp2_t *in, unsigned count)
{
    fp8_add_p_times(&out->re, &in->re, count);
    fp8_add_p_times(&out->im, &in->im, count);
}

static int
fp8_lt_np_local(const fp8_51 *a, int n)
{
    fp51_t lane[8];

    fp8_51_unpack(lane, a);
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
fp8_equal_mod_p_local(const char *label, const fp8_51 *got, const fp8_51 *want)
{
    fp51_t g[8], w[8];

    fp8_51_unpack(g, got);
    fp8_51_unpack(w, want);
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
    fp8_cond_sub_4p(&r->re, &r->re);
    fp8_cond_sub_4p(&r->im, &r->im);
}

static void
vfp2_reduce_lt8p_to_lt2p(vfp2_t *r)
{
    vfp2_reduce_lt8p_to_lt4p(r);
    fp8_cond_sub_2p(&r->re, &r->re);
    fp8_cond_sub_2p(&r->im, &r->im);
}

static void
fp8_reduce_lt8p_to_lt4p(fp8_51 *r)
{
    fp8_cond_sub_4p(r, r);
}

static void
fp8_reduce_lt8p_to_lt2p(fp8_51 *r)
{
    fp8_reduce_lt8p_to_lt4p(r);
    fp8_cond_sub_2p(r, r);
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
random_fp51_lt_p(fp51_t out, uint64_t *state)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        out[i] = next_u64(state) & FP51_MASK;
    }
    for (int i = 0; i < 32 && !fp51_lt_p_local(out); i++) {
        fp51_sub_p_once_local(out);
    }
}

static void
random_fp8_lt_p(fp8_51 *out, uint64_t *state)
{
    fp51_t lane[8];

    for (int ch = 0; ch < 8; ch++) {
        random_fp51_lt_p(lane[ch], state);
    }
    fp8_51_pack(out, lane);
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
    fp2_add_8x1x1w_raw(&acc, &acc, &term);
    product_coord_2x(&coord, &product, 2);
    fp2_mul_8x1x1w(&term, &coord, &N[2]);
    fp2_add_8x1x1w_raw(&acc, &acc, &term);
    product_coord_2x(&coord, &product, 3);
    fp2_mul_8x1x1w(&term, &coord, &N[3]);
    fp2_add_8x1x1w_raw(&out->c, &acc, &term);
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
    fp8_51 a, b, lazy_a, lazy_b;
    fp8_51 strict, lazy;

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
    vfp2_t terms[4], lazy, reduced, strict, sq_reduced, sq_strict;

    for (int i = 0; i < 4; i++) {
        vfp2_near_p(&terms[i], 1009 + (uint64_t)(263 * i));
        vfp2_add_p_times(&terms[i], &terms[i], 1);
    }

    fp2_add_8x1x1w_raw(&lazy, &terms[0], &terms[1]);
    fp2_add_8x1x1w_raw(&lazy, &lazy, &terms[2]);
    fp2_add_8x1x1w_raw(&lazy, &lazy, &terms[3]);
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
    fp8_51 terms[4], lazy, reduced, strict, sq_reduced, sq_strict;

    for (int i = 0; i < 4; i++) {
        fp8_near_p(&terms[i], 2333 + (uint64_t)(181 * i));
        fp8_add_p_times(&terms[i], &terms[i], 1);
    }

    fp2_add_4x2x1w_raw(&lazy, &terms[0], &terms[1]);
    fp2_add_4x2x1w_raw(&lazy, &lazy, &terms[2]);
    fp2_add_4x2x1w_raw(&lazy, &lazy, &terms[3]);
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
        vfp2_t reduced, sq_reduced, sq_strict;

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

int
hd_boundary_correctness(void)
{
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

    printf("hd-boundary: r51p863 lazy producer and <4p> consumer contracts passed\n");
    return 0;
}
