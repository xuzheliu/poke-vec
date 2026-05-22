#include <bench.h>
#include <curve.h>
#include <hd.h>
#include <hd_opt.h>
#include <theta_isogenies.h>
#include <theta_structure.h>

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static volatile uint64_t bench_sink;

void fp2_sett(fp2_t *a, int t);
void theta_product_structure_to_elliptic_product(theta_couple_curve_t *E12, theta_structure_t *A);

#define EVAL_POINTS 8

static fp2_t *
theta_coord(theta_point_t *P, int idx)
{
    switch (idx) {
    case 0:
        return &P->x;
    case 1:
        return &P->y;
    case 2:
        return &P->z;
    default:
        return &P->t;
    }
}

static const fp2_t *
theta_coord_const(const theta_point_t *P, int idx)
{
    switch (idx) {
    case 0:
        return &P->x;
    case 1:
        return &P->y;
    case 2:
        return &P->z;
    default:
        return &P->t;
    }
}

static void
fp2_set_pair(fp2_t *x, digit_t re, digit_t im)
{
    fp_set_small(&x->re, re);
    fp_set_small(&x->im, im);
}

static void
make_inputs(theta_point_t P[EVAL_POINTS], theta_point_t I[EVAL_POINTS])
{
    for (int p = 0; p < EVAL_POINTS; p++) {
        for (int c = 0; c < 4; c++) {
            fp2_set_pair(theta_coord(&P[p], c),
                         (digit_t)(3 + 17 * p + 2 * c),
                         (digit_t)(5 + 11 * p + 3 * c));
            fp2_set_pair(theta_coord(&I[p], c),
                         (digit_t)(29 + 13 * p + 5 * c),
                         (digit_t)(7 + 19 * p + 2 * c));
        }
    }
}

static void
make_dbl_structures(theta_structure_t A[4])
{
    memset(A, 0, 4 * sizeof(*A));
    for (int p = 0; p < 4; p++) {
        for (int c = 0; c < 4; c++) {
            fp2_set_pair(theta_coord(&A[p].null_point, c),
                         (digit_t)(41 + 23 * p + 7 * c),
                         (digit_t)(13 + 29 * p + 5 * c));
        }
        theta_precomputation(&A[p]);
    }
}

static void
scalar_eval(theta_point_t out[EVAL_POINTS], const theta_point_t P[EVAL_POINTS], const theta_point_t I[EVAL_POINTS])
{
    theta_isogeny_t phi;

    memset(&phi, 0, sizeof(phi));
    phi.bool1 = 0;
    phi.bool2 = 1;
    for (int i = 0; i < EVAL_POINTS; i++) {
        phi.precomputation = I[i];
        theta_isogeny_eval(&out[i], &phi, &P[i]);
    }
}

static void
scalar_dbl(theta_point_t out[4], theta_structure_t A[4], const theta_point_t P[4])
{
    for (int i = 0; i < 4; i++) {
        double_point(&out[i], &A[i], &P[i]);
    }
}

static void
fp2_64to52(fp2_52t *out, const fp2_t *in)
{
    mp_64to52(&out->re, &in->re);
    mp_64to52(&out->im, &in->im);
}

static void
fp2_52to64(fp2_t *out, const fp2_52t *in)
{
    mp_52to64(&out->re, &in->re);
    mp_52to64(&out->im, &in->im);
}

static void
pack_2x(theta_point_2x52_t *out, const theta_point_t P[2])
{
    fp2_52t p[2][4];

    for (int i = 0; i < 2; i++) {
        for (int c = 0; c < 4; c++) {
            fp2_64to52(&p[i][c], theta_coord_const(&P[i], c));
        }
    }
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->c.re.limb[i] = _SET(p[0][0].re[i], p[0][1].re[i], p[0][2].re[i], p[0][3].re[i],
                                 p[1][0].re[i], p[1][1].re[i], p[1][2].re[i], p[1][3].re[i]);
        out->c.im.limb[i] = _SET(p[0][0].im[i], p[0][1].im[i], p[0][2].im[i], p[0][3].im[i],
                                 p[1][0].im[i], p[1][1].im[i], p[1][2].im[i], p[1][3].im[i]);
    }
}

static void
pack_1x8(theta_point_2x52_t *out, const theta_point_t *P)
{
    fp2_52t p[4];

    for (int c = 0; c < 4; c++) {
        fp2_64to52(&p[c], theta_coord_const(P, c));
    }
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->c.re.limb[i] = _SET(p[0].re[i], p[1].re[i], p[2].re[i], p[3].re[i], 0, 0, 0, 0);
        out->c.im.limb[i] = _SET(p[0].im[i], p[1].im[i], p[2].im[i], p[3].im[i], 0, 0, 0, 0);
    }
}

static void
pack_dbl_precomp_2x(theta_dbl_precomp_2x52_t *out, const theta_structure_t A[2])
{
    theta_point_t dual[2], null[2];
    theta_point_2x52_t dual2, null2;

    for (int i = 0; i < 2; i++) {
        dual[i].x = A[i].YZT0;
        dual[i].y = A[i].XZT0;
        dual[i].z = A[i].XYT0;
        dual[i].t = A[i].XYZ0;
        null[i].x = A[i].yzt0;
        null[i].y = A[i].xzt0;
        null[i].z = A[i].xyt0;
        null[i].t = A[i].xyz0;
    }
    pack_2x(&dual2, dual);
    pack_2x(&null2, null);
    out->dual_products = dual2.c;
    out->null_products = null2.c;
}

static void
pack_1x4(fp8_52 *out, const theta_point_t *P)
{
    fp2_52t p[4];

    for (int c = 0; c < 4; c++) {
        fp2_64to52(&p[c], theta_coord_const(P, c));
    }
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->limb[i] = _SET(p[0].im[i], p[0].re[i],
                            p[1].im[i], p[1].re[i],
                            p[2].im[i], p[2].re[i],
                            p[3].im[i], p[3].re[i]);
    }
}

static void
unpack_2x(theta_point_t P[2], const theta_point_2x52_t *in)
{
    const int ch[2][4] = { { 7, 6, 5, 4 }, { 3, 2, 1, 0 } };
    fp2_52t p[2][4];

    for (int i = 0; i < 2; i++) {
        for (int c = 0; c < 4; c++) {
            get_channel_8x1w(p[i][c].re, &in->c.re, ch[i][c]);
            get_channel_8x1w(p[i][c].im, &in->c.im, ch[i][c]);
            fp2_52to64(theta_coord(&P[i], c), &p[i][c]);
        }
    }
}

static void
unpack_precomp_1x8(theta_point_t *null, theta_point_t *dual, const vfp2_t *in)
{
    const int dual_ch[4] = { 7, 6, 5, 4 };
    const int null_ch[4] = { 3, 2, 1, 0 };
    fp2_52t p[4];

    for (int c = 0; c < 4; c++) {
        get_channel_8x1w(p[c].re, &in->re, null_ch[c]);
        get_channel_8x1w(p[c].im, &in->im, null_ch[c]);
        fp2_52to64(theta_coord(null, c), &p[c]);

        get_channel_8x1w(p[c].re, &in->re, dual_ch[c]);
        get_channel_8x1w(p[c].im, &in->im, dual_ch[c]);
        fp2_52to64(theta_coord(dual, c), &p[c]);
    }
}

static void
pack_4x(theta_point_4x52_t *out, const theta_point_t P[4])
{
    fp2_52t p[4][4];

    for (int i = 0; i < 4; i++) {
        for (int c = 0; c < 4; c++) {
            fp2_64to52(&p[i][c], theta_coord_const(&P[i], c));
        }
    }
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->xy.re.limb[i] = _SET(p[0][0].re[i], p[0][1].re[i],
                                  p[1][0].re[i], p[1][1].re[i],
                                  p[2][0].re[i], p[2][1].re[i],
                                  p[3][0].re[i], p[3][1].re[i]);
        out->xy.im.limb[i] = _SET(p[0][0].im[i], p[0][1].im[i],
                                  p[1][0].im[i], p[1][1].im[i],
                                  p[2][0].im[i], p[2][1].im[i],
                                  p[3][0].im[i], p[3][1].im[i]);
        out->zt.re.limb[i] = _SET(p[0][2].re[i], p[0][3].re[i],
                                  p[1][2].re[i], p[1][3].re[i],
                                  p[2][2].re[i], p[2][3].re[i],
                                  p[3][2].re[i], p[3][3].re[i]);
        out->zt.im.limb[i] = _SET(p[0][2].im[i], p[0][3].im[i],
                                  p[1][2].im[i], p[1][3].im[i],
                                  p[2][2].im[i], p[2][3].im[i],
                                  p[3][2].im[i], p[3][3].im[i]);
    }
}


static void
pack_8x(theta_point_8x52_t *out, const theta_point_t P[EVAL_POINTS])
{
    fp2_52t p[EVAL_POINTS][4];

    for (int point = 0; point < EVAL_POINTS; point++) {
        for (int coord = 0; coord < 4; coord++) {
            fp2_64to52(&p[point][coord], theta_coord_const(&P[point], coord));
        }
    }
    for (int i = 0; i < FP52_LIMBS; i++) {
        out->x.re.limb[i] = _SET(p[0][0].re[i], p[1][0].re[i], p[2][0].re[i], p[3][0].re[i],
                                 p[4][0].re[i], p[5][0].re[i], p[6][0].re[i], p[7][0].re[i]);
        out->x.im.limb[i] = _SET(p[0][0].im[i], p[1][0].im[i], p[2][0].im[i], p[3][0].im[i],
                                 p[4][0].im[i], p[5][0].im[i], p[6][0].im[i], p[7][0].im[i]);
        out->y.re.limb[i] = _SET(p[0][1].re[i], p[1][1].re[i], p[2][1].re[i], p[3][1].re[i],
                                 p[4][1].re[i], p[5][1].re[i], p[6][1].re[i], p[7][1].re[i]);
        out->y.im.limb[i] = _SET(p[0][1].im[i], p[1][1].im[i], p[2][1].im[i], p[3][1].im[i],
                                 p[4][1].im[i], p[5][1].im[i], p[6][1].im[i], p[7][1].im[i]);
        out->z.re.limb[i] = _SET(p[0][2].re[i], p[1][2].re[i], p[2][2].re[i], p[3][2].re[i],
                                 p[4][2].re[i], p[5][2].re[i], p[6][2].re[i], p[7][2].re[i]);
        out->z.im.limb[i] = _SET(p[0][2].im[i], p[1][2].im[i], p[2][2].im[i], p[3][2].im[i],
                                 p[4][2].im[i], p[5][2].im[i], p[6][2].im[i], p[7][2].im[i]);
        out->t.re.limb[i] = _SET(p[0][3].re[i], p[1][3].re[i], p[2][3].re[i], p[3][3].re[i],
                                 p[4][3].re[i], p[5][3].re[i], p[6][3].re[i], p[7][3].re[i]);
        out->t.im.limb[i] = _SET(p[0][3].im[i], p[1][3].im[i], p[2][3].im[i], p[3][3].im[i],
                                 p[4][3].im[i], p[5][3].im[i], p[6][3].im[i], p[7][3].im[i]);
    }
}

static void
unpack_1x4(theta_point_t *P, const fp8_52 *in)
{
    const int re_ch[4] = { 6, 4, 2, 0 };
    const int im_ch[4] = { 7, 5, 3, 1 };
    fp2_52t p[4];

    for (int c = 0; c < 4; c++) {
        get_channel_8x1w(p[c].re, in, re_ch[c]);
        get_channel_8x1w(p[c].im, in, im_ch[c]);
        fp2_52to64(theta_coord(P, c), &p[c]);
    }
}

static void
unpack_4x(theta_point_t P[4], const theta_point_4x52_t *in)
{
    const int ch[4][2] = { { 7, 6 }, { 5, 4 }, { 3, 2 }, { 1, 0 } };
    fp2_52t p[4][4];

    for (int i = 0; i < 4; i++) {
        get_channel_8x1w(p[i][0].re, &in->xy.re, ch[i][0]);
        get_channel_8x1w(p[i][0].im, &in->xy.im, ch[i][0]);
        get_channel_8x1w(p[i][1].re, &in->xy.re, ch[i][1]);
        get_channel_8x1w(p[i][1].im, &in->xy.im, ch[i][1]);
        get_channel_8x1w(p[i][2].re, &in->zt.re, ch[i][0]);
        get_channel_8x1w(p[i][2].im, &in->zt.im, ch[i][0]);
        get_channel_8x1w(p[i][3].re, &in->zt.re, ch[i][1]);
        get_channel_8x1w(p[i][3].im, &in->zt.im, ch[i][1]);
        for (int c = 0; c < 4; c++) {
            fp2_52to64(theta_coord(&P[i], c), &p[i][c]);
        }
    }
}


static void
unpack_8x(theta_point_t P[EVAL_POINTS], const theta_point_8x52_t *in)
{
    fp2_52t p[EVAL_POINTS][4];

    for (int point = 0; point < EVAL_POINTS; point++) {
        int channel = 7 - point;

        get_channel_8x1w(p[point][0].re, &in->x.re, channel);
        get_channel_8x1w(p[point][0].im, &in->x.im, channel);
        get_channel_8x1w(p[point][1].re, &in->y.re, channel);
        get_channel_8x1w(p[point][1].im, &in->y.im, channel);
        get_channel_8x1w(p[point][2].re, &in->z.re, channel);
        get_channel_8x1w(p[point][2].im, &in->z.im, channel);
        get_channel_8x1w(p[point][3].re, &in->t.re, channel);
        get_channel_8x1w(p[point][3].im, &in->t.im, channel);
        for (int coord = 0; coord < 4; coord++) {
            fp2_52to64(theta_coord(&P[point], coord), &p[point][coord]);
        }
    }
}

static void
make_scaled_precomp(theta_point_t *null, theta_point_t *dual, const theta_structure_t *A)
{
    dual->x = A->YZT0;
    dual->y = A->XZT0;
    dual->z = A->XYT0;
    dual->t = A->XYZ0;
    null->x = A->yzt0;
    null->y = A->xzt0;
    null->z = A->xyt0;
    null->t = A->xyz0;

    for (int c = 0; c < 4; c++) {
        fp2_add(theta_coord(dual, c), theta_coord_const(dual, c), theta_coord_const(dual, c));
        fp2_add(theta_coord(dual, c), theta_coord_const(dual, c), theta_coord_const(dual, c));
        fp2_add(theta_coord(null, c), theta_coord_const(null, c), theta_coord_const(null, c));
        fp2_add(theta_coord(null, c), theta_coord_const(null, c), theta_coord_const(null, c));
    }
}

static void
make_domain_dual(theta_point_t *dual, const theta_structure_t *A)
{
    dual->x = A->YZT0;
    dual->y = A->XZT0;
    dual->z = A->XYT0;
    dual->t = A->XYZ0;
}

static int
compare_theta(const char *name, const theta_point_t got[4], const theta_point_t want[4], int n)
{
    for (int i = 0; i < n; i++) {
        for (int c = 0; c < 4; c++) {
            if (!fp2_is_equal(theta_coord_const(&got[i], c), theta_coord_const(&want[i], c))) {
                printf("%s mismatch point=%d coord=%d\n", name, i, c);
                return 0;
            }
        }
    }
    return 1;
}

static int
compare_precomp(const char *name,
                const theta_point_t *got_null,
                const theta_point_t *got_dual,
                const theta_point_t *want_null,
                const theta_point_t *want_dual)
{
    for (int c = 0; c < 4; c++) {
        if (!fp2_is_equal(theta_coord_const(got_null, c), theta_coord_const(want_null, c))) {
            printf("%s null mismatch coord=%d\n", name, c);
            return 0;
        }
        if (!fp2_is_equal(theta_coord_const(got_dual, c), theta_coord_const(want_dual, c))) {
            printf("%s dual mismatch coord=%d\n", name, c);
            return 0;
        }
    }
    return 1;
}

static void
theta_to_product_scalar(theta_point_t *out, const theta_point_t *A)
{
    fp2_t x2, y2, t2;
    fp2_t x4, y4, t4;
    fp2_t s;

    fp2_sqr(&x2, &A->x);
    fp2_sqr(&y2, &A->y);
    fp2_sqr(&t2, &A->t);
    fp2_sqr(&x4, &x2);
    fp2_sqr(&y4, &y2);
    fp2_sqr(&t4, &t2);

    fp2_add(&s, &x4, &y4);
    fp2_add(&out->x, &s, &s);
    fp2_neg(&out->x, &out->x);
    fp2_sub(&out->y, &x4, &y4);

    fp2_add(&s, &y4, &t4);
    fp2_add(&out->z, &s, &s);
    fp2_neg(&out->z, &out->z);
    fp2_sub(&out->t, &y4, &t4);
}

static int
check_theta_to_product_1x4x2x1w(const theta_point_t *A)
{
    fp8_52 A4, out4;
    theta_point_t got, want;

    pack_1x4(&A4, A);
    theta_to_product_scalar(&want, A);
    theta_to_product_1x4x2x1w(&out4, &A4);
    unpack_1x4(&got, &out4);

    for (int c = 0; c < 4; c++) {
        if (!fp2_is_equal(theta_coord_const(&got, c), theta_coord_const(&want, c))) {
            printf("theta_to_product_1x4x2x1w mismatch coord=%d\n", c);
            return 0;
        }
    }
    return 1;
}

static void
fp2_mul_small_local(fp2_t *out, const fp2_t *in, int n)
{
    fp2_set_zero(out);
    for (int i = 0; i < n; i++) {
        fp2_add(out, out, in);
    }
}

static void
splitting_scalar_candidates(fp2_t want[10], const theta_point_t *A)
{
    fp2_t a2, b2, c2, d2;
    fp2_t ab, ac, ad, bc, bd, cd;
    fp2_t p0, p1, p2, p3;

    fp2_sqr(&a2, &A->x);
    fp2_sqr(&b2, &A->y);
    fp2_sqr(&c2, &A->z);
    fp2_sqr(&d2, &A->t);

    fp2_add(&p0, &a2, &b2);
    fp2_sub(&p1, &a2, &b2);
    fp2_add(&p2, &c2, &d2);
    fp2_sub(&p3, &c2, &d2);

    fp2_add(&want[0], &p0, &p2);
    fp2_add(&want[1], &p1, &p3);
    fp2_sub(&want[2], &p0, &p2);
    fp2_sub(&want[3], &p1, &p3);

    fp2_mul(&ab, &A->x, &A->y);
    fp2_mul(&ac, &A->x, &A->z);
    fp2_mul(&ad, &A->x, &A->t);
    fp2_mul(&bc, &A->y, &A->z);
    fp2_mul(&bd, &A->y, &A->t);
    fp2_mul(&cd, &A->z, &A->t);

    fp2_add(&p0, &ab, &cd);
    fp2_sub(&p1, &ab, &cd);
    fp2_mul_small_local(&want[4], &p0, 4);
    fp2_mul_small_local(&want[5], &p1, 4);

    fp2_add(&p0, &ac, &bd);
    fp2_sub(&p1, &ac, &bd);
    fp2_mul_small_local(&want[6], &p0, 4);
    fp2_mul_small_local(&want[7], &p1, 4);

    fp2_add(&p0, &ad, &bc);
    fp2_sub(&p1, &ad, &bc);
    fp2_mul_small_local(&want[8], &p0, 4);
    fp2_mul_small_local(&want[9], &p1, 4);
}

static int
splitting_scalar_first_index(int *out_i, int *out_j, const theta_point_t *A)
{
    static const int candidate_to_want[10] = { 0, 4, 6, 8, 1, 7, 2, 5, 3, 9 };
    static const int even_i[10] = { 0, 0, 0, 0, 1, 1, 2, 2, 3, 3 };
    static const int even_j[10] = { 0, 1, 2, 3, 0, 2, 0, 1, 0, 3 };
    fp2_t want[10];

    splitting_scalar_candidates(want, A);
    for (int idx = 0; idx < 10; idx++) {
        if (fp2_is_zero(&want[candidate_to_want[idx]])) {
            *out_i = even_i[idx];
            *out_j = even_j[idx];
            return 1;
        }
    }
    return 0;
}

static void
fp2_set_int_local(fp2_t *out, int v)
{
    if (v >= 0) {
        fp2_sett(out, v);
    } else {
        fp2_sett(out, -v);
        fp2_neg(out, out);
    }
}

static void
make_splitting_case(theta_point_t *A, int a, int b, int c, int d)
{
    fp2_set_int_local(&A->x, a);
    fp2_set_int_local(&A->y, b);
    fp2_set_int_local(&A->z, c);
    fp2_set_int_local(&A->t, d);
}

static int
check_get_index_splitting_1x(const theta_point_2x52_t *A52, const theta_point_t *A)
{
    vfp2_t C0, C1;
    fp2_t got[10], want[10];
    fp2_52t got52;
    const int c0_ch[8] = { 7, 6, 5, 4, 3, 2, 1, 0 };
    const int c1_ch[2] = { 7, 6 };

    get_index_splitting_candidates_1x(&C0, &C1, A52);
    splitting_scalar_candidates(want, A);

    for (int i = 0; i < 8; i++) {
        get_channel_8x1w(got52.re, &C0.re, c0_ch[i]);
        get_channel_8x1w(got52.im, &C0.im, c0_ch[i]);
        fp2_52to64(&got[i], &got52);
    }
    for (int i = 0; i < 2; i++) {
        get_channel_8x1w(got52.re, &C1.re, c1_ch[i]);
        get_channel_8x1w(got52.im, &C1.im, c1_ch[i]);
        fp2_52to64(&got[8 + i], &got52);
    }

    for (int i = 0; i < 10; i++) {
        if (!fp2_is_equal(&got[i], &want[i])) {
            printf("get_index_splitting_1x candidate mismatch index=%d\n", i);
            return 0;
        }
    }
    return 1;
}

static int
check_get_index_splitting_1x_index(const theta_point_2x52_t *A52, const theta_point_t *A)
{
    int got_i = -1, got_j = -1;
    int want_i = -1, want_j = -1;
    int got_found = get_index_splitting_1x(&got_i, &got_j, A52);
    int want_found = splitting_scalar_first_index(&want_i, &want_j, A);

    if (got_found != want_found) {
        printf("get_index_splitting_1x found mismatch got=%d want=%d\n", got_found, want_found);
        return 0;
    }
    if (got_found && (got_i != want_i || got_j != want_j)) {
        printf("get_index_splitting_1x index mismatch got=(%d,%d) want=(%d,%d)\n",
               got_i,
               got_j,
               want_i,
               want_j);
        return 0;
    }
    return 1;
}

static uint64_t
bench_scalar(const theta_point_t P[EVAL_POINTS], const theta_point_t I[EVAL_POINTS], int reps)
{
    theta_point_t out[EVAL_POINTS];
    theta_isogeny_t phi;
    int64_t start = cpucycles();

    memset(&phi, 0, sizeof(phi));
    phi.bool1 = 0;
    phi.bool2 = 1;
    for (int r = 0; r < reps; r++) {
        for (int i = 0; i < EVAL_POINTS; i++) {
            phi.precomputation = I[i];
            theta_isogeny_eval(&out[i], &phi, &P[i]);
            bench_sink ^= out[i].x.re[0];
        }
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_scalar_dbl(theta_structure_t A[4], const theta_point_t P[4], int reps)
{
    theta_point_t out[4];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        for (int i = 0; i < 4; i++) {
            double_point(&out[i], &A[i], &P[i]);
            bench_sink ^= out[i].x.re[0];
        }
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_precomp_scalar(theta_structure_t *A, int reps)
{
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        A->precomputation = 0;
        theta_precomputation(A);
        bench_sink ^= A->xyz0.re[0];
    }
    return (uint64_t)(cpucycles() - start);
}


static uint64_t
bench_theta_to_product_ref(theta_structure_t *A, int reps)
{
    theta_couple_curve_t E12;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        theta_product_structure_to_elliptic_product(&E12, A);
        bench_sink ^= E12.E1.A.re[0];
        bench_sink ^= E12.E1.C.re[0];
        bench_sink ^= E12.E2.A.re[0];
        bench_sink ^= E12.E2.C.re[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_theta_to_product_1x4x2x1w(const fp8_52 *A, int reps)
{
    fp8_52 out;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        theta_to_product_1x4x2x1w(&out, A);
        bench_sink ^= ((uint64_t *)&out.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_get_index_splitting_ref_all10(const theta_point_t *A, int reps)
{
    static const int even_index[10][2] = {
        { 0, 0 },
        { 0, 1 },
        { 0, 2 },
        { 0, 3 },
        { 1, 0 },
        { 1, 2 },
        { 2, 0 },
        { 2, 1 },
        { 3, 0 },
        { 3, 3 }
    };
    static const int chi_eval[4][4] = {
        { 1,  1,  1,  1 },
        { 1, -1,  1, -1 },
        { 1,  1, -1, -1 },
        { 1, -1, -1,  1 }
    };
    fp2_t U_cst, temp, temp2;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        for (int i = 0; i < 10; i++) {
            fp2_sett(&U_cst, 0);
            for (int t = 0; t < 4; t++) {
                fp2_copy(&temp2, theta_coord_const(A, t));
                fp2_copy(&temp, theta_coord_const(A, t ^ even_index[i][1]));
                fp2_mul(&temp, &temp, &temp2);
                fp2_sett(&temp2, chi_eval[even_index[i][0]][t]);
                fp2_mul(&temp, &temp, &temp2);
                fp2_add(&U_cst, &U_cst, &temp);
            }
            bench_sink ^= (uint64_t)fp2_is_zero(&U_cst);
            bench_sink ^= U_cst.re[0];
        }
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_get_index_splitting_1x(const theta_point_2x52_t *A, int reps)
{
    int idx_i = 0, idx_j = 0;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        bench_sink ^= (uint64_t)get_index_splitting_1x(&idx_i, &idx_j, A);
        bench_sink ^= (uint64_t)(idx_i + 4 * idx_j);
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_precomp_1x8x1x1w(const theta_point_2x52_t *A, int reps)
{
    vfp2_t out;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        theta_precomp_1x8x1x1w(&out, A);
        bench_sink ^= ((uint64_t *)&out.re.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_precomp_1x4x2x1w(const fp8_52 *A, int reps)
{
    fp8_52 null_products, dual_products;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        theta_precomp_1x4x2x1w(&null_products, &dual_products, A);
        bench_sink ^= ((uint64_t *)&null_products.limb[0])[0];
        bench_sink ^= ((uint64_t *)&dual_products.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_precomp_1x4x2x1w_3m1s(const fp8_52 *A, int reps)
{
    fp8_52 null_products, dual_products;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        theta_precomp_1x4x2x1w_3m1s(&null_products, &dual_products, A);
        bench_sink ^= ((uint64_t *)&null_products.limb[0])[0];
        bench_sink ^= ((uint64_t *)&dual_products.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_codomain_scalar(const theta_structure_t *A,
                      const theta_point_t T[2],
                      int bool1,
                      int bool2,
                      int reps)
{
    theta_isogeny_t phi;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        theta_isogeny_comput(&phi, A, &T[0], &T[1], bool1, bool2);
        bench_sink ^= phi.codomain.null_point.x.re[0];
        bench_sink ^= phi.precomputation.x.re[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_codomain_1x8x1x1w(const theta_point_2x52_t *T,
                        const theta_point_2x52_t *domain_dual_products,
                        int bool1,
                        int bool2,
                        int reps)
{
    theta_point_2x52_t out;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        theta_codomain_8torsion_1x8x1x1w(&out, T, domain_dual_products, bool1, bool2);
        bench_sink ^= ((uint64_t *)&out.c.re.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_2x(const theta_point_2x52_t P[4], const theta_point_2x52_t I[4], int reps)
{
    theta_point_2x52_t out[4];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        for (int batch = 0; batch < 4; batch++) {
            theta_generic_eval_2x(&out[batch], &P[batch], &I[batch]);
            bench_sink ^= ((uint64_t *)&out[batch].c.re.limb[0])[0];
        }
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_dbl_2x(const theta_point_2x52_t P[2], const theta_dbl_precomp_2x52_t A[2], int reps)
{
    theta_point_2x52_t out;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        theta_dbl_2x(&out, &P[0], &A[0]);
        theta_dbl_2x(&out, &P[1], &A[1]);
        bench_sink ^= ((uint64_t *)&out.c.re.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_4x(const theta_point_4x52_t P[2], const theta_point_4x52_t I[2], int reps)
{
    theta_point_4x52_t out[2];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        for (int batch = 0; batch < 2; batch++) {
            theta_generic_eval_4x(&out[batch], &P[batch], &I[batch]);
            bench_sink ^= ((uint64_t *)&out[batch].xy.re.limb[0])[0];
        }
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_8x(const theta_point_8x52_t *P, const theta_point_8x52_t *I, int reps)
{
    theta_point_8x52_t out;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        theta_generic_eval_8x(&out, P, I);
        bench_sink ^= ((uint64_t *)&out.x.re.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

int
main(int argc, char **argv)
{
    int reps = argc > 1 ? atoi(argv[1]) : 400;
    theta_point_t P[EVAL_POINTS], I[EVAL_POINTS], ref[EVAL_POINTS], got[EVAL_POINTS];
    theta_point_t dbl_ref[4];
    theta_structure_t A[4];
    theta_point_2x52_t P2[4], I2[4], O2[4];
    theta_dbl_precomp_2x52_t A2[2];
    theta_point_4x52_t P4[2], I4[2], O4[2];
    theta_point_8x52_t P8, I8, O8;
    theta_point_2x52_t N1;
    theta_point_2x52_t T8, D8, C8;
    vfp2_t pre8;
    fp8_52 N4, null4, dual4, null4_3m1s, dual4_3m1s;
    theta_point_t want_null, want_dual, got_null, got_dual;
    theta_point_t T[2], D, codomain_ref[2], codomain_got[2];
    theta_isogeny_t phi;

    make_inputs(P, I);
    make_dbl_structures(A);
    scalar_eval(ref, P, I);
    scalar_dbl(dbl_ref, A, P);
    make_scaled_precomp(&want_null, &want_dual, &A[0]);
    T[0] = P[0];
    T[1] = P[1];
    make_domain_dual(&D, &A[0]);
    pack_2x(&T8, T);
    pack_1x8(&D8, &D);

    pack_1x8(&N1, &A[0].null_point);
    if (!check_get_index_splitting_1x(&N1, &A[0].null_point)) {
        return 1;
    }
    if (!check_get_index_splitting_1x_index(&N1, &A[0].null_point)) {
        return 1;
    }

    theta_point_t split_case;
    theta_point_2x52_t split_case52;
    make_splitting_case(&split_case, 1, 2, 3, -6);
    pack_1x8(&split_case52, &split_case);
    if (!check_get_index_splitting_1x_index(&split_case52, &split_case)) {
        return 1;
    }
    make_splitting_case(&split_case, 1, 2, 3, 6);
    pack_1x8(&split_case52, &split_case);
    if (!check_get_index_splitting_1x_index(&split_case52, &split_case)) {
        return 1;
    }

    theta_precomp_1x8x1x1w(&pre8, &N1);
    unpack_precomp_1x8(&got_null, &got_dual, &pre8);
    if (!compare_precomp("theta_precomp_1x8x1x1w", &got_null, &got_dual, &want_null, &want_dual)) {
        return 1;
    }

    pack_1x4(&N4, &A[0].null_point);
    theta_precomp_1x4x2x1w(&null4, &dual4, &N4);
    unpack_1x4(&got_null, &null4);
    unpack_1x4(&got_dual, &dual4);
    if (!compare_precomp("theta_precomp_1x4x2x1w", &got_null, &got_dual, &want_null, &want_dual)) {
        return 1;
    }

    if (!check_theta_to_product_1x4x2x1w(&A[0].null_point)) {
        return 1;
    }
    if (!check_theta_to_product_1x4x2x1w(&split_case)) {
        return 1;
    }

    theta_precomp_1x4x2x1w_3m1s(&null4_3m1s, &dual4_3m1s, &N4);
    unpack_1x4(&got_null, &null4_3m1s);
    unpack_1x4(&got_dual, &dual4_3m1s);
    if (!compare_precomp("theta_precomp_1x4x2x1w_3m1s", &got_null, &got_dual, &want_null, &want_dual)) {
        return 1;
    }

    const int direct_frames[3][2] = { { 0, 0 }, { 0, 1 }, { 1, 0 } };
    for (int i = 0; i < 3; i++) {
        theta_structure_t A_direct = A[0];
        A_direct.precomputation = 0;
        theta_isogeny_comput(&phi, &A_direct, &T[0], &T[1], direct_frames[i][0], direct_frames[i][1]);
        theta_codomain_8torsion_1x8x1x1w(&C8, &T8, NULL, direct_frames[i][0], direct_frames[i][1]);
        unpack_2x(codomain_got, &C8);
        codomain_ref[0] = phi.codomain.null_point;
        codomain_ref[1] = phi.precomputation;
        if (!compare_theta("theta_codomain_8torsion_1x8x1x1w_direct", codomain_got, codomain_ref, 2)) {
            return 1;
        }
    }
    for (int bool2 = 0; bool2 <= 1; bool2++) {
        theta_isogeny_comput(&phi, &A[0], &T[0], &T[1], 0, bool2);
        theta_codomain_8torsion_1x8x1x1w(&C8, &T8, &D8, 0, bool2);
        unpack_2x(codomain_got, &C8);
        codomain_ref[0] = phi.codomain.null_point;
        codomain_ref[1] = phi.precomputation;
        if (!compare_theta("theta_codomain_8torsion_1x8x1x1w_cached", codomain_got, codomain_ref, 2)) {
            return 1;
        }
    }

    for (int batch = 0; batch < 4; batch++) {
        pack_2x(&P2[batch], &P[2 * batch]);
        pack_2x(&I2[batch], &I[2 * batch]);
        theta_generic_eval_2x(&O2[batch], &P2[batch], &I2[batch]);
        unpack_2x(&got[2 * batch], &O2[batch]);
    }
    if (!compare_theta("2x", got, ref, EVAL_POINTS)) {
        return 1;
    }

    pack_dbl_precomp_2x(&A2[0], &A[0]);
    pack_dbl_precomp_2x(&A2[1], &A[2]);
    theta_dbl_2x(&O2[0], &P2[0], &A2[0]);
    theta_dbl_2x(&O2[1], &P2[1], &A2[1]);
    unpack_2x(&got[0], &O2[0]);
    unpack_2x(&got[2], &O2[1]);
    if (!compare_theta("theta_dbl_2x", got, dbl_ref, 4)) {
        return 1;
    }

    for (int batch = 0; batch < 2; batch++) {
        pack_4x(&P4[batch], &P[4 * batch]);
        pack_4x(&I4[batch], &I[4 * batch]);
        theta_generic_eval_4x(&O4[batch], &P4[batch], &I4[batch]);
        unpack_4x(&got[4 * batch], &O4[batch]);
    }
    if (!compare_theta("4x", got, ref, EVAL_POINTS)) {
        return 1;
    }

    pack_8x(&P8, P);
    pack_8x(&I8, I);
    theta_generic_eval_8x(&O8, &P8, &I8);
    unpack_8x(got, &O8);
    if (!compare_theta("8x", got, ref, EVAL_POINTS)) {
        return 1;
    }

    uint64_t scalar_cycles = bench_scalar(P, I, reps);
    uint64_t scalar_dbl_cycles = bench_scalar_dbl(A, P, reps);
    uint64_t two_cycles = bench_2x(P2, I2, reps);
    uint64_t four_cycles = bench_4x(P4, I4, reps);
    uint64_t eight_cycles = bench_8x(&P8, &I8, reps);
    uint64_t dbl_two_cycles = bench_dbl_2x(P2, A2, reps);
    const int precomp_reps = reps * 256;
    uint64_t precomp_scalar_cycles = bench_precomp_scalar(&A[0], precomp_reps);
    const int splitting_reps = reps * 256;
    uint64_t splitting_ref_cycles = bench_get_index_splitting_ref_all10(&A[0].null_point, splitting_reps);
    uint64_t splitting_1x_cycles = bench_get_index_splitting_1x(&N1, splitting_reps);
    uint64_t precomp_1x8_cycles = bench_precomp_1x8x1x1w(&N1, precomp_reps);
    uint64_t precomp_1x4_cycles = bench_precomp_1x4x2x1w(&N4, precomp_reps);
    uint64_t precomp_1x4_3m1s_cycles = bench_precomp_1x4x2x1w_3m1s(&N4, precomp_reps);
    uint64_t theta_to_product_ref_cycles = bench_theta_to_product_ref(&A[0], precomp_reps);
    uint64_t theta_to_product_1x4_cycles = bench_theta_to_product_1x4x2x1w(&N4, precomp_reps);
    const int codomain_reps = reps * 256;
    theta_structure_t A_direct = A[0];
    A_direct.precomputation = 0;
    uint64_t codomain_scalar_direct_cycles =
        bench_codomain_scalar(&A_direct, T, 0, 1, codomain_reps);
    uint64_t codomain_1x8_direct_cycles =
        bench_codomain_1x8x1x1w(&T8, NULL, 0, 1, codomain_reps);
    uint64_t codomain_scalar_cached_cycles =
        bench_codomain_scalar(&A[0], T, 0, 1, codomain_reps);
    uint64_t codomain_1x8_cached_cycles =
        bench_codomain_1x8x1x1w(&T8, &D8, 0, 1, codomain_reps);

    double eval_scalar_point = (double)scalar_cycles / (double)(EVAL_POINTS * reps);
    double eval_2x_batch = (double)two_cycles / (double)(4 * reps);
    double eval_2x_point = (double)two_cycles / (double)(EVAL_POINTS * reps);
    double eval_4x_batch = (double)four_cycles / (double)(2 * reps);
    double eval_4x_point = (double)four_cycles / (double)(EVAL_POINTS * reps);
    double eval_8x_batch = (double)eight_cycles / (double)reps;
    double eval_8x_point = (double)eight_cycles / (double)(EVAL_POINTS * reps);

    printf("hd generic_step avg %s: eval_scalar_point=%.2f eval_2x_batch=%.2f eval_2x_point=%.2f eval_4x_batch=%.2f eval_4x_point=%.2f eval_8x_batch=%.2f eval_8x_point=%.2f eval_speedup_8x_vs_scalar=%.2fx eval_speedup_8x_vs_2x=%.2fx eval_speedup_8x_vs_4x=%.2fx dbl_scalar_point=%.2f dbl_2x_batch=%.2f dbl_2x_point=%.2f sink=%" PRIu64 "\n",
           BENCH_UNITS,
           eval_scalar_point,
           eval_2x_batch,
           eval_2x_point,
           eval_4x_batch,
           eval_4x_point,
           eval_8x_batch,
           eval_8x_point,
           eval_scalar_point / eval_8x_point,
           eval_2x_point / eval_8x_point,
           eval_4x_point / eval_8x_point,
           (double)scalar_dbl_cycles / (double)(4 * reps),
           (double)dbl_two_cycles / (double)(2 * reps),
           (double)dbl_two_cycles / (double)(4 * reps),
           bench_sink);
    const char *faster = "1x8x1x1w";
    uint64_t faster_cycles = precomp_1x8_cycles;
    if (precomp_1x4_cycles < faster_cycles) {
        faster = "1x4x2x1w_2s2m";
        faster_cycles = precomp_1x4_cycles;
    }
    if (precomp_1x4_3m1s_cycles < faster_cycles) {
        faster = "1x4x2x1w_3m1s";
    }

    printf("hd theta_precomp avg %s: ref_scalar=%.2f precomp_1x8x1x1w=%.2f precomp_1x4x2x1w_2s2m=%.2f precomp_1x4x2x1w_3m1s=%.2f speedup_1x8=%.2fx speedup_1x4_2s2m=%.2fx speedup_1x4_3m1s=%.2fx faster=%s reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           (double)precomp_scalar_cycles / (double)precomp_reps,
           (double)precomp_1x8_cycles / (double)precomp_reps,
           (double)precomp_1x4_cycles / (double)precomp_reps,
           (double)precomp_1x4_3m1s_cycles / (double)precomp_reps,
           (double)precomp_scalar_cycles / (double)precomp_1x8_cycles,
           (double)precomp_scalar_cycles / (double)precomp_1x4_cycles,
           (double)precomp_scalar_cycles / (double)precomp_1x4_3m1s_cycles,
           faster,
           precomp_reps,
           bench_sink);
    printf("hd theta_to_product avg %s: ref_scalar=%.2f opt_1x4x2x1w=%.2f speedup=%.2fx reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           (double)theta_to_product_ref_cycles / (double)precomp_reps,
           (double)theta_to_product_1x4_cycles / (double)precomp_reps,
           (double)theta_to_product_ref_cycles / (double)theta_to_product_1x4_cycles,
           precomp_reps,
           bench_sink);
    printf("hd get_index_splitting avg %s: ref_all10=%.2f opt_1x=%.2f speedup=%.2fx reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           (double)splitting_ref_cycles / (double)splitting_reps,
           (double)splitting_1x_cycles / (double)splitting_reps,
           (double)splitting_ref_cycles / (double)splitting_1x_cycles,
           splitting_reps,
           bench_sink);
    printf("hd generic_codomain8 avg %s: ref_direct=%.2f codomain_1x8_direct=%.2f speedup_direct=%.2fx ref_cached=%.2f codomain_1x8_cached=%.2f speedup_cached=%.2fx reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           (double)codomain_scalar_direct_cycles / (double)codomain_reps,
           (double)codomain_1x8_direct_cycles / (double)codomain_reps,
           (double)codomain_scalar_direct_cycles / (double)codomain_1x8_direct_cycles,
           (double)codomain_scalar_cached_cycles / (double)codomain_reps,
           (double)codomain_1x8_cached_cycles / (double)codomain_reps,
           (double)codomain_scalar_cached_cycles / (double)codomain_1x8_cached_cycles,
           codomain_reps,
           bench_sink);
    return 0;
}
