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
make_inputs(theta_point_t P[4], theta_point_t I[4])
{
    for (int p = 0; p < 4; p++) {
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
scalar_eval(theta_point_t out[4], const theta_point_t P[4], const theta_point_t I[4])
{
    theta_isogeny_t phi;

    memset(&phi, 0, sizeof(phi));
    phi.bool1 = 0;
    phi.bool2 = 1;
    for (int i = 0; i < 4; i++) {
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

static uint64_t
bench_scalar(const theta_point_t P[4], const theta_point_t I[4], int reps)
{
    theta_point_t out[4];
    theta_isogeny_t phi;
    int64_t start = cpucycles();

    memset(&phi, 0, sizeof(phi));
    phi.bool1 = 0;
    phi.bool2 = 1;
    for (int r = 0; r < reps; r++) {
        for (int i = 0; i < 4; i++) {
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
bench_2x(const theta_point_2x52_t P[2], const theta_point_2x52_t I[2], int reps)
{
    theta_point_2x52_t out;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        theta_generic_eval_2x(&out, &P[0], &I[0]);
        theta_generic_eval_2x(&out, &P[1], &I[1]);
        bench_sink ^= ((uint64_t *)&out.c.re.limb[0])[0];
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
bench_4x(const theta_point_4x52_t *P, const theta_point_4x52_t *I, int reps)
{
    theta_point_4x52_t out;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        theta_generic_eval_4x(&out, P, I);
        bench_sink ^= ((uint64_t *)&out.xy.re.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

int
main(int argc, char **argv)
{
    int reps = argc > 1 ? atoi(argv[1]) : 400;
    theta_point_t P[4], I[4], ref[4], dbl_ref[4], got[4];
    theta_structure_t A[4];
    theta_point_2x52_t P2[2], I2[2], O2[2];
    theta_dbl_precomp_2x52_t A2[2];
    theta_point_4x52_t P4, I4, O4;
    theta_point_2x52_t N1;
    vfp2_t pre8;
    fp8_52 N4, null4, dual4, null4_3m1s, dual4_3m1s;
    theta_point_t want_null, want_dual, got_null, got_dual;

    make_inputs(P, I);
    make_dbl_structures(A);
    scalar_eval(ref, P, I);
    scalar_dbl(dbl_ref, A, P);
    make_scaled_precomp(&want_null, &want_dual, &A[0]);

    pack_1x8(&N1, &A[0].null_point);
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
    theta_precomp_1x4x2x1w_3m1s(&null4_3m1s, &dual4_3m1s, &N4);
    unpack_1x4(&got_null, &null4_3m1s);
    unpack_1x4(&got_dual, &dual4_3m1s);
    if (!compare_precomp("theta_precomp_1x4x2x1w_3m1s", &got_null, &got_dual, &want_null, &want_dual)) {
        return 1;
    }

    pack_2x(&P2[0], &P[0]);
    pack_2x(&P2[1], &P[2]);
    pack_2x(&I2[0], &I[0]);
    pack_2x(&I2[1], &I[2]);
    theta_generic_eval_2x(&O2[0], &P2[0], &I2[0]);
    theta_generic_eval_2x(&O2[1], &P2[1], &I2[1]);
    unpack_2x(&got[0], &O2[0]);
    unpack_2x(&got[2], &O2[1]);
    if (!compare_theta("2x", got, ref, 4)) {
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

    pack_4x(&P4, P);
    pack_4x(&I4, I);
    theta_generic_eval_4x(&O4, &P4, &I4);
    unpack_4x(got, &O4);
    if (!compare_theta("4x", got, ref, 4)) {
        return 1;
    }

    uint64_t scalar_cycles = bench_scalar(P, I, reps);
    uint64_t scalar_dbl_cycles = bench_scalar_dbl(A, P, reps);
    uint64_t two_cycles = bench_2x(P2, I2, reps);
    uint64_t four_cycles = bench_4x(&P4, &I4, reps);
    uint64_t dbl_two_cycles = bench_dbl_2x(P2, A2, reps);
    const int precomp_reps = reps * 256;
    uint64_t precomp_scalar_cycles = bench_precomp_scalar(&A[0], precomp_reps);
    uint64_t precomp_1x8_cycles = bench_precomp_1x8x1x1w(&N1, precomp_reps);
    uint64_t precomp_1x4_cycles = bench_precomp_1x4x2x1w(&N4, precomp_reps);
    uint64_t precomp_1x4_3m1s_cycles = bench_precomp_1x4x2x1w_3m1s(&N4, precomp_reps);

    printf("hd generic_step avg %s: eval_scalar_point=%.2f eval_2x_batch=%.2f eval_2x_point=%.2f eval_4x_batch=%.2f eval_4x_point=%.2f dbl_scalar_point=%.2f dbl_2x_batch=%.2f dbl_2x_point=%.2f sink=%" PRIu64 "\n",
           BENCH_UNITS,
           (double)scalar_cycles / (double)(4 * reps),
           (double)two_cycles / (double)(2 * reps),
           (double)two_cycles / (double)(4 * reps),
           (double)four_cycles / (double)reps,
           (double)four_cycles / (double)(4 * reps),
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
    return 0;
}
