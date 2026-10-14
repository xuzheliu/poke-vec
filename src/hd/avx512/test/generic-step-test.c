#include <bench.h>
#include <curve.h>
#include <fpx.h>
#include <ec_params.h>
#include <hd.h>
#include <hd_opt.h>
#include <id2iso.h>
#include <klpt.h>
#include <quaternion.h>
#include <theta_isogenies.h>
#include <theta_structure.h>
#include "hd-test-interface.h"
#include "fp2-vec-test.h"

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(HD_DEBUG_CONTRACT_TEST) && !defined(NDEBUG)
#include <signal.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

static volatile uint64_t bench_sink;
static int fair_generic_active;
#ifdef HD_FAIR_LEVEL
static int fair_generic_reps, fair_generic_samples, fair_generic_warmup;
static int split_capture_active, split_capture_seen;
static theta_point_2x51_t split_capture_null, split_capture_slots[3];
static unsigned char fair_generic_counts_seen[HD_OPT_CHAIN_FIXED_SLOTS + HD_OPT_CHAIN_MAX_STACK];
static int fair_generic_state(theta_structure_t *, const theta_point_t *, const theta_point_t *,
                              const theta_point_2x51_t *, const vfp2_t *,
                              const theta_point_2x51_t *, size_t, int, int);
#endif


extern const ec_basis_t BASIS_EVEN;
extern const ec_basis_t BASIS_THREE;
extern const ec_basis_t BASIS_C;
extern const ec_curve_t CURVE_E0;

void fp2_sett(fp2_t *a, int t);
void theta_product_structure_to_elliptic_product(theta_couple_curve_t *E12, theta_structure_t *A);
void theta_point_to_montgomery_point(theta_couple_point_t *P12,
                                     const theta_point_t *P,
                                     const theta_structure_t *A);
void apply_isomorphism(theta_point_t *res,
                       const theta_splitting_t *out,
                       const theta_point_t *P);
void gluing_eval_point_special_case(theta_point_t *image,
                                    const theta_couple_point_t *P,
                                    const theta_gluing_t *phi);
static void make_splitting_case(theta_point_t *A, int a, int b, int c, int d);

#define EVAL_POINTS 8
#define HP_EVAL_POINTS 40
#define CHAIN_EVAL_POINTS 6
#if POKE_TEST_LEVEL == 1
#define CHAIN_FULL_FIXTURE_CASES 8
#elif POKE_TEST_LEVEL == 5
#define CHAIN_FULL_FIXTURE_CASES 128
#define stragey22 strategies[2]
#else
#define CHAIN_FULL_FIXTURE_CASES 8
#define stragey22 strategies[2]
#endif

typedef struct hd_chain_fixture_t {
    theta_couple_curve_t E12;
    theta_couple_point_t T1;
    theta_couple_point_t T2;
    theta_couple_point_t T1m2;
    theta_couple_point_t eval_input[CHAIN_EVAL_POINTS];
    ec_point_51t kernel[4];
    theta_chain_eval_point_51t eval51[CHAIN_EVAL_POINTS];
    fp8_t kernel_X;
    fp8_t kernel_Z;
    fp8_t A24;
    fp8_t C24;
    fp8_t A_lift;
    fp8_t xP;
    fp8_t yP;
} hd_chain_fixture_t;

// Test adapters for unpacking chain outputs and inspecting splitting indices.
static void
theta_chain_writeback_ec_point_51(ec_point_51t out_curve[2],
                                  ec_point_51t out_point1[6],
                                  ec_point_51t out_point2[6],
                                  const fp8_t *product_curve,
                                  const vfp2_t product_point[HD_OPT_CHAIN_FIXED_SLOTS])
{
    const int point_ch[2][4] = { { 7, 6, 5, 4 }, { 3, 2, 1, 0 } };

    // product_curve channels 7..0 = A.im, A.re, C.im, C.re, A2.im, A2.re, C2.im, C2.re.
    get_channel_8x1w(out_curve[0].X.re, product_curve, 6);
    get_channel_8x1w(out_curve[0].X.im, product_curve, 7);
    get_channel_8x1w(out_curve[0].Z.re, product_curve, 4);
    get_channel_8x1w(out_curve[0].Z.im, product_curve, 5);
    get_channel_8x1w(out_curve[1].X.re, product_curve, 2);
    get_channel_8x1w(out_curve[1].X.im, product_curve, 3);
    get_channel_8x1w(out_curve[1].Z.re, product_curve, 0);
    get_channel_8x1w(out_curve[1].Z.im, product_curve, 1);

    for (int batch = 0; batch < 3; batch++) {
        for (int point = 0; point < 2; point++) {
            const int out = 2 * batch + point;

            // product_point[batch] point lanes = X1, Z1, X2, Z2 for each packed theta point.
            get_channel_8x1w(out_point1[out].X.re, &product_point[batch].re, point_ch[point][0]);
            get_channel_8x1w(out_point1[out].X.im, &product_point[batch].im, point_ch[point][0]);
            get_channel_8x1w(out_point1[out].Z.re, &product_point[batch].re, point_ch[point][1]);
            get_channel_8x1w(out_point1[out].Z.im, &product_point[batch].im, point_ch[point][1]);
            get_channel_8x1w(out_point2[out].X.re, &product_point[batch].re, point_ch[point][2]);
            get_channel_8x1w(out_point2[out].X.im, &product_point[batch].im, point_ch[point][2]);
            get_channel_8x1w(out_point2[out].Z.re, &product_point[batch].re, point_ch[point][3]);
            get_channel_8x1w(out_point2[out].Z.im, &product_point[batch].im, point_ch[point][3]);
        }
    }
}

static int
get_index_splitting_1x(int *out_i, int *out_j, const theta_point_2x51_t *A)
{
    static const int even_i[10] = { 0, 0, 0, 0, 1, 1, 2, 2, 3, 3 };
    static const int even_j[10] = { 0, 1, 2, 3, 0, 2, 0, 1, 0, 3 };
    const uint32_t zero_candidates = get_index_splitting_zero_mask_1x(A);

    if (zero_candidates == 0) {
        return 0;
    }

    const int idx = __builtin_ctz(zero_candidates);
    *out_i = even_i[idx];
    *out_j = even_j[idx];
    return 1;
}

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
#if POKE_TEST_LEVEL == 5
}

static fp2_t *
gluing_matrix_coord(theta_gluing_t *phi, int row, int col)
{
    switch (4 * row + col) {
    case 0: return &phi->M00;
    case 1: return &phi->M01;
    case 2: return &phi->M02;
    case 3: return &phi->M03;
    case 4: return &phi->M10;
    case 5: return &phi->M11;
    case 6: return &phi->M12;
    case 7: return &phi->M13;
    case 8: return &phi->M20;
    case 9: return &phi->M21;
    case 10: return &phi->M22;
    case 11: return &phi->M23;
    case 12: return &phi->M30;
    case 13: return &phi->M31;
    case 14: return &phi->M32;
    default: return &phi->M33;
    }
}

static const fp2_t *
gluing_matrix_coord_const(const theta_gluing_t *phi, int row, int col)
{
    return gluing_matrix_coord((theta_gluing_t *)phi, row, col);
#endif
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
fp2_64to51_local(fp2_vec_t *out, const fp2_t *in)
{
    mp_64to51(&out->re, &in->re);
    mp_64to51(&out->im, &in->im);
}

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
fp51_normalize_lazy_local(fp_vec_t out, const fp_vec_t in)
{
    memcpy(out, in, sizeof(fp_vec_t));
    for (int i = 0; i < 8 && !fp51_lt_p_local(out); i++) {
        fp51_sub_p_once_local(out);
    }
}

static void
fp2_51to64_local(fp2_t *out, const fp2_vec_t *in)
{
    fp_vec_t re, im;

    fp51_normalize_lazy_local(re, in->re);
    fp51_normalize_lazy_local(im, in->im);
    mp_51to64(&out->re, &re);
    mp_51to64(&out->im, &im);
}

static int
fp8_is_strict_local(const fp8_t *a)
{
    fp_vec_t lane;

    for (int ch = 0; ch < 8; ch++) {
        get_channel_8x1w(lane, a, ch);
        if (!fp51_lt_p_local(lane)) {
            return 0;
        }
    }
    return 1;
}

static int
check_fp8_51_strict_local(const char *label, const fp8_t *a)
{
    if (!fp8_is_strict_local(a)) {
        printf("%s is not strictly reduced\n", label);
        return 0;
    }
    return 1;
}

static int
fp8_is_lt2p_local(const fp8_t *a)
{
    fp_vec_t lane;

    for (int ch = 0; ch < 8; ch++) {
        get_channel_8x1w(lane, a, ch);
        if (!fp51_lt_p_local(lane)) {
            fp51_sub_p_once_local(lane);
            if (!fp51_lt_p_local(lane)) {
                return 0;
            }
        }
    }
    return 1;
}

static int
fp8_is_lt4p_local(const fp8_t *a)
{
    fp_vec_t lane;

    for (int ch = 0; ch < 8; ch++) {
        get_channel_8x1w(lane, a, ch);
        for (int i = 0; i < 3 && !fp51_lt_p_local(lane); i++) {
            fp51_sub_p_once_local(lane);
        }
        if (!fp51_lt_p_local(lane)) {
            return 0;
        }
    }
    return 1;
}

static int
check_fp8_51_lt2p_local(const char *label, const fp8_t *a)
{
    if (!fp8_is_lt2p_local(a)) {
        printf("%s is not reduced below 2p\n", label);
        return 0;
    }
    return 1;
}

static int
check_fp8_51_lt4p_local(const char *label, const fp8_t *a)
{
    if (!fp8_is_lt4p_local(a)) {
        printf("%s is not reduced below 4p\n", label);
        return 0;
    }
    return 1;
}

static void
point_64to51(ec_point_51t *out, const ec_point_t *in)
{
    fp2_64to51_local(&out->X, &in->x);
    fp2_64to51_local(&out->Z, &in->z);
}

static int
theta_chain_prepare_affine_A(fp2_vec_t A_aff[2], const fp2_vec_t A[2], const fp2_vec_t C[2])
{
    fp2_vec_t inv[2];

    if (fp2_vec_is_zero(&C[0]) || fp2_vec_is_zero(&C[1])) {
        return 0;
    }

    inv[0] = C[0];
    inv[1] = C[1];
    fp2_t d[2], a;
    fp2_51to64(&d[0], &inv[0]);
    fp2_51to64(&d[1], &inv[1]);
    fp2_batched_inv(d, 2);
    for (int i = 0; i < 2; i++) {
        fp2_51to64(&a, &A[i]);
        fp2_mul(&a, &a, &d[i]);
        fp2_64to51(&A_aff[i], &a);
    }
    fp2_vec_normalize(&A_aff[0]);
    fp2_vec_normalize(&A_aff[1]);
    return 1;
}

static int
theta_chain_prepare(fp8_t *kernel_X,
                    fp8_t *kernel_Z,
                    fp8_t *A24,
                    fp8_t *C24,
                    fp8_t *A_lift,
                    fp8_t *xP,
                    fp8_t *yP,
                    fp2_vec_t A_aff_out[2],
                    const fp2_vec_t A_aff_in[2],
                    const fp2_vec_t A[2],
                    const fp2_vec_t C[2],
                    const ec_point_51t kernel[4],
                    const ec_point_51t t1m2[2])
{
    fp2_vec_t A_aff[2], xP51[4], yP51[4], a24[4], c24[4];
    fp2_vec_t kernel_X51[4], kernel_Z51[4], A_lift51[4];
    fp2_vec_t x_seed51[2], inv_2yP51[2], xQ51[2], xPmQ51[2], recovered_yQ51[2];
    fp8_t x_seed2, inv_2yP2, xQ2, xPmQ2, A2, recovered_yQ2;
    int inv_offset = 0;

    if (fp2_vec_is_zero(&C[0]) || fp2_vec_is_zero(&C[1])) {
        return 0;
    }

    // Scalar preparation stays in the ASM Montgomery domain until packing.
    fp2_t inv64[8], a64[2], x64[4], y64[2], iy64[2], t, c;
    if (A_aff_in == 0) {
        fp2_51to64(&inv64[0], &C[0]);
        fp2_51to64(&inv64[1], &C[1]);
        inv_offset = 2;
    } else {
        fp2_51to64(&a64[0], &A_aff_in[0]);
        fp2_51to64(&a64[1], &A_aff_in[1]);
    }
    for (int i = 0; i < 4; i++) {
        fp2_51to64(&inv64[inv_offset + i], &kernel[i].Z);
    }
    fp2_51to64(&inv64[inv_offset + 4], &t1m2[0].Z);
    fp2_51to64(&inv64[inv_offset + 5], &t1m2[1].Z);
    const int inv_len = inv_offset + 6;
    for (int i = 0; i < inv_len; i++) {
        if (fp2_is_zero(&inv64[i])) {
            return 0;
        }
    }
    fp2_batched_inv(inv64, inv_len);
    for (int i = 0; i < 2; i++) {
        if (A_aff_in == 0) {
            fp2_51to64(&a64[i], &A[i]);
            fp2_mul(&a64[i], &a64[i], &inv64[i]);
        }
        fp2_64to51(&A_aff[i], &a64[i]);
        if (A_aff_out != 0) {
            A_aff_out[i] = A_aff[i];
        }
    }
    for (int i = 0; i < 4; i++) {
        fp2_51to64(&x64[i], &kernel[i].X);
        fp2_mul(&x64[i], &x64[i], &inv64[inv_offset + i]);
        fp2_64to51(&xP51[i], &x64[i]);
    }
    for (int i = 0; i < 2; i++) {
        fp2_51to64(&t, &t1m2[i].X);
        fp2_mul(&t, &t, &inv64[inv_offset + 4 + i]);
        fp2_64to51(&xPmQ51[i], &t);
        fp2_sqr(&t, &x64[i]);
        fp2_mul(&y64[i], &t, &a64[i]);
        fp2_add(&y64[i], &y64[i], &x64[i]);
        fp2_mul(&t, &t, &x64[i]);
        fp2_add(&y64[i], &y64[i], &t);
        fp2_sqrt(&y64[i]);
        fp2_add(&iy64[i], &y64[i], &y64[i]);
        if (fp2_is_zero(&iy64[i])) {
            return 0;
        }
        fp2_64to51(&yP51[i], &y64[i]);
    }
    fp2_batched_inv(iy64, 2);
    for (int i = 0; i < 2; i++) {
        fp2_64to51(&inv_2yP51[i], &iy64[i]);
        x_seed51[i] = xP51[i];
        xQ51[i] = xP51[2 + i];
    }
    {
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&x_seed2)->limb[i] = VSET(0, (&x_seed51[1])->im[i], 0, (&x_seed51[1])->re[i],
                                      0, (&x_seed51[0])->im[i], 0, (&x_seed51[0])->re[i]);
        }
    }
    {
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&inv_2yP2)->limb[i] = VSET(0, (&inv_2yP51[1])->im[i], 0, (&inv_2yP51[1])->re[i],
                                      0, (&inv_2yP51[0])->im[i], 0, (&inv_2yP51[0])->re[i]);
        }
    }
    {
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&xQ2)->limb[i] = VSET(0, (&xQ51[1])->im[i], 0, (&xQ51[1])->re[i],
                                      0, (&xQ51[0])->im[i], 0, (&xQ51[0])->re[i]);
        }
    }
    {
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&xPmQ2)->limb[i] = VSET(0, (&xPmQ51[1])->im[i], 0, (&xPmQ51[1])->re[i],
                                      0, (&xPmQ51[0])->im[i], 0, (&xPmQ51[0])->re[i]);
        }
    }
    {
        // lanes 7..0 = 0 | high.im | 0 | high.re | 0 | low.im | 0 | low.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (&A2)->limb[i] = VSET(0, (&A_aff[1])->im[i], 0, (&A_aff[1])->re[i],
                                      0, (&A_aff[0])->im[i], 0, (&A_aff[0])->re[i]);
        }
    }
    recover_y_from_p_and_pmQ_2x4x1w(&recovered_yQ2, &x_seed2, &inv_2yP2, &xQ2, &xPmQ2, &A2);
    {
        // Extract the low/high fp2 pair from 2x4x1w lanes 0/2 and 4/6.
        get_channel_8x1w((&recovered_yQ51[0])->re, (&recovered_yQ2), 0);
        get_channel_8x1w((&recovered_yQ51[0])->im, (&recovered_yQ2), 2);
        get_channel_8x1w((&recovered_yQ51[1])->re, (&recovered_yQ2), 4);
        get_channel_8x1w((&recovered_yQ51[1])->im, (&recovered_yQ2), 6);
    }
    yP51[2] = recovered_yQ51[0];
    yP51[3] = recovered_yQ51[1];

    for (int lane = 0; lane < 4; lane++) {
        kernel_X51[lane] = kernel[lane].X;
        kernel_Z51[lane] = kernel[lane].Z;
        A_lift51[lane] = A_aff[lane & 1];
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (kernel_X)->limb[i] = VSET((&kernel_X51[0])->im[i], (&kernel_X51[0])->re[i],
                                      (&kernel_X51[1])->im[i], (&kernel_X51[1])->re[i],
                                      (&kernel_X51[2])->im[i], (&kernel_X51[2])->re[i],
                                      (&kernel_X51[3])->im[i], (&kernel_X51[3])->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (kernel_Z)->limb[i] = VSET((&kernel_Z51[0])->im[i], (&kernel_Z51[0])->re[i],
                                      (&kernel_Z51[1])->im[i], (&kernel_Z51[1])->re[i],
                                      (&kernel_Z51[2])->im[i], (&kernel_Z51[2])->re[i],
                                      (&kernel_Z51[3])->im[i], (&kernel_Z51[3])->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (A_lift)->limb[i] = VSET((&A_lift51[0])->im[i], (&A_lift51[0])->re[i],
                                      (&A_lift51[1])->im[i], (&A_lift51[1])->re[i],
                                      (&A_lift51[2])->im[i], (&A_lift51[2])->re[i],
                                      (&A_lift51[3])->im[i], (&A_lift51[3])->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (xP)->limb[i] = VSET((&xP51[0])->im[i], (&xP51[0])->re[i],
                                      (&xP51[1])->im[i], (&xP51[1])->re[i],
                                      (&xP51[2])->im[i], (&xP51[2])->re[i],
                                      (&xP51[3])->im[i], (&xP51[3])->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (yP)->limb[i] = VSET((&yP51[0])->im[i], (&yP51[0])->re[i],
                                      (&yP51[1])->im[i], (&yP51[1])->re[i],
                                      (&yP51[2])->im[i], (&yP51[2])->re[i],
                                      (&yP51[3])->im[i], (&yP51[3])->re[i]);
        }
    }

    fp2_51to64(&c, &C[0]);
    fp2_51to64(&t, &A[0]);
    fp2_add(&c, &c, &c);
    fp2_add(&t, &t, &c);
    fp2_add(&c, &c, &c);
    fp2_64to51(&a24[0], &t);
    fp2_64to51(&c24[0], &c);
    a24[2] = a24[0];
    c24[2] = c24[0];

    fp2_51to64(&c, &C[1]);
    fp2_51to64(&t, &A[1]);
    fp2_add(&c, &c, &c);
    fp2_add(&t, &t, &c);
    fp2_add(&c, &c, &c);
    fp2_64to51(&a24[1], &t);
    fp2_64to51(&c24[1], &c);
    a24[3] = a24[1];
    c24[3] = c24[1];
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (A24)->limb[i] = VSET((&a24[0])->im[i], (&a24[0])->re[i],
                                      (&a24[1])->im[i], (&a24[1])->re[i],
                                      (&a24[2])->im[i], (&a24[2])->re[i],
                                      (&a24[3])->im[i], (&a24[3])->re[i]);
        }
    }
    {
        // lanes 7..0 = a0.im | a0.re | a1.im | a1.re | a2.im | a2.re | a3.im | a3.re.
        for (int i = 0; i < FP51_LIMBS; i++) {
            (C24)->limb[i] = VSET((&c24[0])->im[i], (&c24[0])->re[i],
                                      (&c24[1])->im[i], (&c24[1])->re[i],
                                      (&c24[2])->im[i], (&c24[2])->re[i],
                                      (&c24[3])->im[i], (&c24[3])->re[i]);
        }
    }
    return 1;
}

static void
pack4_fp8_51(fp8_t *out, const fp2_vec_t in[4])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        out->limb[i] = VSET(in[0].im[i], in[0].re[i],
                            in[1].im[i], in[1].re[i],
                            in[2].im[i], in[2].re[i],
                            in[3].im[i], in[3].re[i]);
    }
}

static void
pack2_fp8_51(fp8_t *out, const fp2_vec_t in[2])
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        out->limb[i] = VSET(0, in[1].im[i], 0, in[1].re[i],
                            0, in[0].im[i], 0, in[0].re[i]);
    }
}

static void
unpack2_fp8_51(fp2_vec_t out[2], const fp8_t *in)
{
    get_channel_8x1w(out[0].re, in, 0);
    get_channel_8x1w(out[0].im, in, 2);
    get_channel_8x1w(out[1].re, in, 4);
    get_channel_8x1w(out[1].im, in, 6);
}

static int
prepare_fixture_theta_chain_inputs(hd_chain_fixture_t *fixture)
{
    fp2_vec_t A_aff[2];
    fp2_vec_t A51[2], C51[2];
    ec_point_51t t1m2_51[2];

    fp2_64to51_local(&A51[0], &fixture->E12.E1.A);
    fp2_64to51_local(&A51[1], &fixture->E12.E2.A);
    fp2_64to51_local(&C51[0], &fixture->E12.E1.C);
    fp2_64to51_local(&C51[1], &fixture->E12.E2.C);
    point_64to51(&fixture->kernel[0], &fixture->T1.P1);
    point_64to51(&fixture->kernel[1], &fixture->T1.P2);
    point_64to51(&fixture->kernel[2], &fixture->T2.P1);
    point_64to51(&fixture->kernel[3], &fixture->T2.P2);
    point_64to51(&t1m2_51[0], &fixture->T1m2.P1);
    point_64to51(&t1m2_51[1], &fixture->T1m2.P2);
    for (int point = 0; point < CHAIN_EVAL_POINTS; point++) {
        point_64to51(&fixture->eval51[point].P1, &fixture->eval_input[point].P1);
        point_64to51(&fixture->eval51[point].P2, &fixture->eval_input[point].P2);
    }

    return theta_chain_prepare(&fixture->kernel_X,
                               &fixture->kernel_Z,
                               &fixture->A24,
                               &fixture->C24,
                               &fixture->A_lift,
                               &fixture->xP,
                               &fixture->yP,
                               A_aff,
                               0,
                               A51,
                               C51,
                               fixture->kernel,
                               t1m2_51);
}

static int compare_xz_projective(const ec_point_t *got, const ec_point_t *want);

static void
point51_to_point(ec_point_t *out, const ec_point_51t *in)
{
    fp2_51to64_local(&out->x, &in->X);
    fp2_51to64_local(&out->z, &in->Z);
}

static void
montgomery51_to_couple(theta_couple_point_t *out,
                       const ec_point_51t *P1,
                       const ec_point_51t *P2)
{
    point51_to_point(&out->P1, P1);
    point51_to_point(&out->P2, P2);
}

static int
compare_product_curve51(const char *label,
                        const ec_point_51t got_curve[2],
                        const theta_point_t *want)
{
    ec_point_t got[2], expected[2];

    point51_to_point(&got[0], &got_curve[0]);
    point51_to_point(&got[1], &got_curve[1]);
    expected[0].x = want->x;
    expected[0].z = want->y;
    expected[1].x = want->z;
    expected[1].z = want->t;

    for (int curve = 0; curve < 2; curve++) {
        if (!compare_xz_projective(&got[curve], &expected[curve])) {
            printf("%s curve mismatch curve=%d\n", label, curve);
            return 0;
        }
    }
    return 1;
}

static void
pack_2x(theta_point_2x51_t *out, const theta_point_t P[2])
{
    fp2_vec_t p[2][4];

    for (int i = 0; i < 2; i++) {
        for (int c = 0; c < 4; c++) {
            fp2_64to51_local(&p[i][c], theta_coord_const(&P[i], c));
        }
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        out->c.re.limb[i] = _SET(p[0][0].re[i], p[0][1].re[i], p[0][2].re[i], p[0][3].re[i],
                                 p[1][0].re[i], p[1][1].re[i], p[1][2].re[i], p[1][3].re[i]);
        out->c.im.limb[i] = _SET(p[0][0].im[i], p[0][1].im[i], p[0][2].im[i], p[0][3].im[i],
                                 p[1][0].im[i], p[1][1].im[i], p[1][2].im[i], p[1][3].im[i]);
    }
}

static void
pack_1x8(theta_point_2x51_t *out, const theta_point_t *P)
{
    fp2_vec_t p[4];

    for (int c = 0; c < 4; c++) {
        fp2_64to51_local(&p[c], theta_coord_const(P, c));
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        out->c.re.limb[i] = _SET(p[0].re[i], p[1].re[i], p[2].re[i], p[3].re[i], 0, 0, 0, 0);
        out->c.im.limb[i] = _SET(p[0].im[i], p[1].im[i], p[2].im[i], p[3].im[i], 0, 0, 0, 0);
    }
}

static void
pack_dbl_precomp_2x(vfp2_t *dual_products, vfp2_t *null_products, const theta_structure_t A[2])
{
    theta_point_t dual[2], null[2];
    theta_point_2x51_t dual2, null2;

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
    *dual_products = dual2.c;
    *null_products = null2.c;
}

static void
pack_1x4(fp8_t *out, const theta_point_t *P)
{
    fp2_vec_t p[4];

    for (int c = 0; c < 4; c++) {
        fp2_64to51_local(&p[c], theta_coord_const(P, c));
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        out->limb[i] = _SET(p[0].im[i], p[0].re[i],
                            p[1].im[i], p[1].re[i],
                            p[2].im[i], p[2].re[i],
                            p[3].im[i], p[3].re[i]);
    }
}

static void
unpack_2x(theta_point_t P[2], const theta_point_2x51_t *in)
{
    const int ch[2][4] = { { 7, 6, 5, 4 }, { 3, 2, 1, 0 } };
    fp2_vec_t p[2][4];

    for (int i = 0; i < 2; i++) {
        for (int c = 0; c < 4; c++) {
            get_channel_8x1w(p[i][c].re, &in->c.re, ch[i][c]);
            get_channel_8x1w(p[i][c].im, &in->c.im, ch[i][c]);
            fp2_51to64_local(theta_coord(&P[i], c), &p[i][c]);
        }
    }
}

static void
#if POKE_TEST_LEVEL == 5
unpack_change_matrix_4x(theta_gluing_t *phi,
                        const vfp2_t in[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS])
{
    fp2_vec_t x;

    memset(phi, 0, sizeof(*phi));
    for (int col = 0; col < 4; col++) {
        get_channel_8x1w(x.re, &in[THETA_MATRIX_XY][col].re, 7);
        get_channel_8x1w(x.im, &in[THETA_MATRIX_XY][col].im, 7);
        fp2_51to64_local(gluing_matrix_coord(phi, 0, col), &x);

        get_channel_8x1w(x.re, &in[THETA_MATRIX_XY][col].re, 6);
        get_channel_8x1w(x.im, &in[THETA_MATRIX_XY][col].im, 6);
        fp2_51to64_local(gluing_matrix_coord(phi, 1, col), &x);

        get_channel_8x1w(x.re, &in[THETA_MATRIX_ZT][col].re, 7);
        get_channel_8x1w(x.im, &in[THETA_MATRIX_ZT][col].im, 7);
        fp2_51to64_local(gluing_matrix_coord(phi, 2, col), &x);

        get_channel_8x1w(x.re, &in[THETA_MATRIX_ZT][col].re, 6);
        get_channel_8x1w(x.im, &in[THETA_MATRIX_ZT][col].im, 6);
        fp2_51to64_local(gluing_matrix_coord(phi, 3, col), &x);
    }
}

static int
compare_change_matrix(const theta_gluing_t *got, const theta_gluing_t *want)
{
    for (int row = 0; row < 4; row++) {
        for (int col = 0; col < 4; col++) {
            if (!fp2_is_equal(gluing_matrix_coord_const(got, row, col),
                              gluing_matrix_coord_const(want, row, col))) {
                printf("change-of-basis matrix mismatch row=%d col=%d\n", row, col);
                return 0;
            }
        }
    }
    return 1;
}

static void
#endif
unpack_precomp_1x8(theta_point_t *null, theta_point_t *dual, const vfp2_t *in)
{
    const int dual_ch[4] = { 7, 6, 5, 4 };
    const int null_ch[4] = { 3, 2, 1, 0 };
    fp2_vec_t p[4];

    for (int c = 0; c < 4; c++) {
        get_channel_8x1w(p[c].re, &in->re, null_ch[c]);
        get_channel_8x1w(p[c].im, &in->im, null_ch[c]);
        fp2_51to64_local(theta_coord(null, c), &p[c]);

        get_channel_8x1w(p[c].re, &in->re, dual_ch[c]);
        get_channel_8x1w(p[c].im, &in->im, dual_ch[c]);
        fp2_51to64_local(theta_coord(dual, c), &p[c]);
    }
}

static void
pack_4x(vfp2_t out[THETA_POINT_4X_WORDS], const theta_point_t P[4])
{
    fp2_vec_t p[4][4];

    for (int i = 0; i < 4; i++) {
        for (int c = 0; c < 4; c++) {
            fp2_64to51_local(&p[i][c], theta_coord_const(&P[i], c));
        }
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        out[THETA_4X_XY].re.limb[i] = _SET(p[0][0].re[i], p[0][1].re[i],
                                              p[1][0].re[i], p[1][1].re[i],
                                              p[2][0].re[i], p[2][1].re[i],
                                              p[3][0].re[i], p[3][1].re[i]);
        out[THETA_4X_XY].im.limb[i] = _SET(p[0][0].im[i], p[0][1].im[i],
                                              p[1][0].im[i], p[1][1].im[i],
                                              p[2][0].im[i], p[2][1].im[i],
                                              p[3][0].im[i], p[3][1].im[i]);
        out[THETA_4X_ZT].re.limb[i] = _SET(p[0][2].re[i], p[0][3].re[i],
                                              p[1][2].re[i], p[1][3].re[i],
                                              p[2][2].re[i], p[2][3].re[i],
                                              p[3][2].re[i], p[3][3].re[i]);
        out[THETA_4X_ZT].im.limb[i] = _SET(p[0][2].im[i], p[0][3].im[i],
                                              p[1][2].im[i], p[1][3].im[i],
                                              p[2][2].im[i], p[2][3].im[i],
                                              p[3][2].im[i], p[3][3].im[i]);
    }
}


static void
pack_4x2x1w(fp8_t out[THETA_COORDS], const theta_point_t P[4])
{
    fp2_vec_t p[4][4];

    for (int point = 0; point < 4; point++) {
        for (int coord = 0; coord < 4; coord++) {
            fp2_64to51_local(&p[point][coord], theta_coord_const(&P[point], coord));
        }
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        out[THETA_COORD_X].limb[i] = _SET(p[0][0].im[i], p[0][0].re[i],
                                             p[1][0].im[i], p[1][0].re[i],
                                             p[2][0].im[i], p[2][0].re[i],
                                             p[3][0].im[i], p[3][0].re[i]);
        out[THETA_COORD_Y].limb[i] = _SET(p[0][1].im[i], p[0][1].re[i],
                                             p[1][1].im[i], p[1][1].re[i],
                                             p[2][1].im[i], p[2][1].re[i],
                                             p[3][1].im[i], p[3][1].re[i]);
        out[THETA_COORD_Z].limb[i] = _SET(p[0][2].im[i], p[0][2].re[i],
                                             p[1][2].im[i], p[1][2].re[i],
                                             p[2][2].im[i], p[2][2].re[i],
                                             p[3][2].im[i], p[3][2].re[i]);
        out[THETA_COORD_T].limb[i] = _SET(p[0][3].im[i], p[0][3].re[i],
                                             p[1][3].im[i], p[1][3].re[i],
                                             p[2][3].im[i], p[2][3].re[i],
                                             p[3][3].im[i], p[3][3].re[i]);
    }
}

static void
pack_8x(vfp2_t out[THETA_COORDS], const theta_point_t P[EVAL_POINTS])
{
    fp2_vec_t p[EVAL_POINTS][4];

    for (int point = 0; point < EVAL_POINTS; point++) {
        for (int coord = 0; coord < 4; coord++) {
            fp2_64to51_local(&p[point][coord], theta_coord_const(&P[point], coord));
        }
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        out[THETA_COORD_X].re.limb[i] = _SET(p[0][0].re[i], p[1][0].re[i], p[2][0].re[i], p[3][0].re[i],
                                                p[4][0].re[i], p[5][0].re[i], p[6][0].re[i], p[7][0].re[i]);
        out[THETA_COORD_X].im.limb[i] = _SET(p[0][0].im[i], p[1][0].im[i], p[2][0].im[i], p[3][0].im[i],
                                                p[4][0].im[i], p[5][0].im[i], p[6][0].im[i], p[7][0].im[i]);
        out[THETA_COORD_Y].re.limb[i] = _SET(p[0][1].re[i], p[1][1].re[i], p[2][1].re[i], p[3][1].re[i],
                                                p[4][1].re[i], p[5][1].re[i], p[6][1].re[i], p[7][1].re[i]);
        out[THETA_COORD_Y].im.limb[i] = _SET(p[0][1].im[i], p[1][1].im[i], p[2][1].im[i], p[3][1].im[i],
                                                p[4][1].im[i], p[5][1].im[i], p[6][1].im[i], p[7][1].im[i]);
        out[THETA_COORD_Z].re.limb[i] = _SET(p[0][2].re[i], p[1][2].re[i], p[2][2].re[i], p[3][2].re[i],
                                                p[4][2].re[i], p[5][2].re[i], p[6][2].re[i], p[7][2].re[i]);
        out[THETA_COORD_Z].im.limb[i] = _SET(p[0][2].im[i], p[1][2].im[i], p[2][2].im[i], p[3][2].im[i],
                                                p[4][2].im[i], p[5][2].im[i], p[6][2].im[i], p[7][2].im[i]);
        out[THETA_COORD_T].re.limb[i] = _SET(p[0][3].re[i], p[1][3].re[i], p[2][3].re[i], p[3][3].re[i],
                                                p[4][3].re[i], p[5][3].re[i], p[6][3].re[i], p[7][3].re[i]);
        out[THETA_COORD_T].im.limb[i] = _SET(p[0][3].im[i], p[1][3].im[i], p[2][3].im[i], p[3][3].im[i],
                                                p[4][3].im[i], p[5][3].im[i], p[6][3].im[i], p[7][3].im[i]);
    }
}

static void
unpack_1x4(theta_point_t *P, const fp8_t *in)
{
    const int re_ch[4] = { 6, 4, 2, 0 };
    const int im_ch[4] = { 7, 5, 3, 1 };
    fp2_vec_t p[4];

    for (int c = 0; c < 4; c++) {
        get_channel_8x1w(p[c].re, in, re_ch[c]);
        get_channel_8x1w(p[c].im, in, im_ch[c]);
        fp2_51to64_local(theta_coord(P, c), &p[c]);
    }
}

static void
unpack_4x(theta_point_t P[4], const vfp2_t in[THETA_POINT_4X_WORDS])
{
    const int ch[4][2] = { { 7, 6 }, { 5, 4 }, { 3, 2 }, { 1, 0 } };
    fp2_vec_t p[4][4];

    for (int i = 0; i < 4; i++) {
        get_channel_8x1w(p[i][0].re, &in[THETA_4X_XY].re, ch[i][0]);
        get_channel_8x1w(p[i][0].im, &in[THETA_4X_XY].im, ch[i][0]);
        get_channel_8x1w(p[i][1].re, &in[THETA_4X_XY].re, ch[i][1]);
        get_channel_8x1w(p[i][1].im, &in[THETA_4X_XY].im, ch[i][1]);
        get_channel_8x1w(p[i][2].re, &in[THETA_4X_ZT].re, ch[i][0]);
        get_channel_8x1w(p[i][2].im, &in[THETA_4X_ZT].im, ch[i][0]);
        get_channel_8x1w(p[i][3].re, &in[THETA_4X_ZT].re, ch[i][1]);
        get_channel_8x1w(p[i][3].im, &in[THETA_4X_ZT].im, ch[i][1]);
        for (int c = 0; c < 4; c++) {
            fp2_51to64_local(theta_coord(&P[i], c), &p[i][c]);
        }
    }
}


static void
unpack_8x(theta_point_t P[EVAL_POINTS], const vfp2_t in[THETA_COORDS])
{
    fp2_vec_t p[EVAL_POINTS][4];

    for (int point = 0; point < EVAL_POINTS; point++) {
        int channel = 7 - point;

        get_channel_8x1w(p[point][0].re, &in[THETA_COORD_X].re, channel);
        get_channel_8x1w(p[point][0].im, &in[THETA_COORD_X].im, channel);
        get_channel_8x1w(p[point][1].re, &in[THETA_COORD_Y].re, channel);
        get_channel_8x1w(p[point][1].im, &in[THETA_COORD_Y].im, channel);
        get_channel_8x1w(p[point][2].re, &in[THETA_COORD_Z].re, channel);
        get_channel_8x1w(p[point][2].im, &in[THETA_COORD_Z].im, channel);
        get_channel_8x1w(p[point][3].re, &in[THETA_COORD_T].re, channel);
        get_channel_8x1w(p[point][3].im, &in[THETA_COORD_T].im, channel);
        for (int coord = 0; coord < 4; coord++) {
            fp2_51to64_local(theta_coord(&P[point], coord), &p[point][coord]);
        }
    }
}

static void
pack_4x_from_2x_fp8(fp8_t *out_xy, fp8_t *out_zt, const fp8_t *lo, const fp8_t *hi)
{
    const __m512i xy_lo_idx = VSET(7, 6, 3, 2, 0, 0, 0, 0);
    const __m512i xy_hi_idx = VSET(0, 0, 0, 0, 7, 6, 3, 2);
    const __m512i zt_lo_idx = VSET(5, 4, 1, 0, 0, 0, 0, 0);
    const __m512i zt_hi_idx = VSET(0, 0, 0, 0, 5, 4, 1, 0);

    for (int i = 0; i < FP51_LIMBS; i++) {
        __m512i xy_lo = VPERMV(xy_lo_idx, lo->limb[i]);
        __m512i xy_hi = VPERMV(xy_hi_idx, hi->limb[i]);
        __m512i zt_lo = VPERMV(zt_lo_idx, lo->limb[i]);
        __m512i zt_hi = VPERMV(zt_hi_idx, hi->limb[i]);

        out_xy->limb[i] = VMBLEND(0x0F, xy_lo, xy_hi);
        out_zt->limb[i] = VMBLEND(0x0F, zt_lo, zt_hi);
    }
}

static void
pack_4x_from_2x_slots(vfp2_t out[THETA_POINT_4X_WORDS], const theta_point_2x51_t in[2])
{
    pack_4x_from_2x_fp8(&out[THETA_4X_XY].re, &out[THETA_4X_ZT].re, &in[0].c.re, &in[1].c.re);
    pack_4x_from_2x_fp8(&out[THETA_4X_XY].im, &out[THETA_4X_ZT].im, &in[0].c.im, &in[1].c.im);
}

static void
scatter_4x_to_2x_fp8(fp8_t *lo, fp8_t *hi, const fp8_t *in_xy, const fp8_t *in_zt)
{
    const __m512i xy_lo_idx = VSET(7, 6, 0, 0, 5, 4, 0, 0);
    const __m512i zt_lo_idx = VSET(0, 0, 7, 6, 0, 0, 5, 4);
    const __m512i xy_hi_idx = VSET(3, 2, 0, 0, 1, 0, 0, 0);
    const __m512i zt_hi_idx = VSET(0, 0, 3, 2, 0, 0, 1, 0);

    for (int i = 0; i < FP51_LIMBS; i++) {
        __m512i xy_lo = VPERMV(xy_lo_idx, in_xy->limb[i]);
        __m512i zt_lo = VPERMV(zt_lo_idx, in_zt->limb[i]);
        __m512i xy_hi = VPERMV(xy_hi_idx, in_xy->limb[i]);
        __m512i zt_hi = VPERMV(zt_hi_idx, in_zt->limb[i]);

        lo->limb[i] = VMBLEND(0x33, xy_lo, zt_lo);
        hi->limb[i] = VMBLEND(0x33, xy_hi, zt_hi);
    }
}

static void
scatter_4x_to_2x_slots(theta_point_2x51_t out[2], const vfp2_t in[THETA_POINT_4X_WORDS])
{
    scatter_4x_to_2x_fp8(&out[0].c.re, &out[1].c.re, &in[THETA_4X_XY].re, &in[THETA_4X_ZT].re);
    scatter_4x_to_2x_fp8(&out[0].c.im, &out[1].c.im, &in[THETA_4X_XY].im, &in[THETA_4X_ZT].im);
}

static void
pack_8x_coord_from_2x_fp8(fp8_t *out,
                          const fp8_t *s0,
                          const fp8_t *s1,
                          const fp8_t *s2,
                          const fp8_t *s3,
                          int ch0,
                          int ch1)
{
    const __m512i s0_idx = VSET(ch0, ch1, 0, 0, 0, 0, 0, 0);
    const __m512i s1_idx = VSET(0, 0, ch0, ch1, 0, 0, 0, 0);
    const __m512i s2_idx = VSET(0, 0, 0, 0, ch0, ch1, 0, 0);
    const __m512i s3_idx = VSET(0, 0, 0, 0, 0, 0, ch0, ch1);

    for (int i = 0; i < FP51_LIMBS; i++) {
        __m512i hi0 = VPERMV(s0_idx, s0->limb[i]);
        __m512i hi1 = VPERMV(s1_idx, s1->limb[i]);
        __m512i lo0 = VPERMV(s2_idx, s2->limb[i]);
        __m512i lo1 = VPERMV(s3_idx, s3->limb[i]);
        __m512i hi = VMBLEND(0x30, hi0, hi1);
        __m512i lo = VMBLEND(0x03, lo0, lo1);

        out->limb[i] = VMBLEND(0x0F, hi, lo);
    }
}

static void
pack_8x_from_2x_slots(vfp2_t out[THETA_COORDS], const theta_point_2x51_t in[4])
{
    pack_8x_coord_from_2x_fp8(&out[THETA_COORD_X].re, &in[0].c.re, &in[1].c.re, &in[2].c.re, &in[3].c.re, 7, 3);
    pack_8x_coord_from_2x_fp8(&out[THETA_COORD_X].im, &in[0].c.im, &in[1].c.im, &in[2].c.im, &in[3].c.im, 7, 3);
    pack_8x_coord_from_2x_fp8(&out[THETA_COORD_Y].re, &in[0].c.re, &in[1].c.re, &in[2].c.re, &in[3].c.re, 6, 2);
    pack_8x_coord_from_2x_fp8(&out[THETA_COORD_Y].im, &in[0].c.im, &in[1].c.im, &in[2].c.im, &in[3].c.im, 6, 2);
    pack_8x_coord_from_2x_fp8(&out[THETA_COORD_Z].re, &in[0].c.re, &in[1].c.re, &in[2].c.re, &in[3].c.re, 5, 1);
    pack_8x_coord_from_2x_fp8(&out[THETA_COORD_Z].im, &in[0].c.im, &in[1].c.im, &in[2].c.im, &in[3].c.im, 5, 1);
    pack_8x_coord_from_2x_fp8(&out[THETA_COORD_T].re, &in[0].c.re, &in[1].c.re, &in[2].c.re, &in[3].c.re, 4, 0);
    pack_8x_coord_from_2x_fp8(&out[THETA_COORD_T].im, &in[0].c.im, &in[1].c.im, &in[2].c.im, &in[3].c.im, 4, 0);
}

static void
scatter_8x_slot_to_2x_fp8(fp8_t *out,
                          const fp8_t *x,
                          const fp8_t *y,
                          const fp8_t *z,
                          const fp8_t *t,
                          int ch0,
                          int ch1)
{
    const __m512i x_idx = VSET(ch0, 0, 0, 0, ch1, 0, 0, 0);
    const __m512i y_idx = VSET(0, ch0, 0, 0, 0, ch1, 0, 0);
    const __m512i z_idx = VSET(0, 0, ch0, 0, 0, 0, ch1, 0);
    const __m512i t_idx = VSET(0, 0, 0, ch0, 0, 0, 0, ch1);

    for (int i = 0; i < FP51_LIMBS; i++) {
        __m512i v = VPERMV(x_idx, x->limb[i]);
        __m512i vy = VPERMV(y_idx, y->limb[i]);
        __m512i vz = VPERMV(z_idx, z->limb[i]);
        __m512i vt = VPERMV(t_idx, t->limb[i]);

        v = VMBLEND(0x44, v, vy);
        v = VMBLEND(0x22, v, vz);
        v = VMBLEND(0x11, v, vt);
        out->limb[i] = v;
    }
}

static void
scatter_8x_to_2x_slots(theta_point_2x51_t out[4], const vfp2_t in[THETA_COORDS])
{
    for (int slot = 0; slot < 4; slot++) {
        const int ch0 = 7 - 2 * slot;
        const int ch1 = ch0 - 1;

        scatter_8x_slot_to_2x_fp8(&out[slot].c.re,
                                   &in[THETA_COORD_X].re,
                                   &in[THETA_COORD_Y].re,
                                   &in[THETA_COORD_Z].re,
                                   &in[THETA_COORD_T].re,
                                   ch0,
                                   ch1);
        scatter_8x_slot_to_2x_fp8(&out[slot].c.im,
                                   &in[THETA_COORD_X].im,
                                   &in[THETA_COORD_Y].im,
                                   &in[THETA_COORD_Z].im,
                                   &in[THETA_COORD_T].im,
                                   ch0,
                                   ch1);
    }
}

static void
theta_generic_eval_4x_from_2x_slots(theta_point_2x51_t out[2],
                                    const theta_point_2x51_t P[2],
                                    const theta_point_2x51_t I[2])
{
    vfp2_t P4[THETA_POINT_4X_WORDS];
    vfp2_t I4[THETA_POINT_4X_WORDS];
    vfp2_t O4[THETA_POINT_4X_WORDS];

    pack_4x_from_2x_slots(P4, P);
    pack_4x_from_2x_slots(I4, I);
    generic_eval_4x(O4, P4, I4);
    scatter_4x_to_2x_slots(out, O4);
}

static void
theta_generic_eval_8x_from_2x_slots(theta_point_2x51_t out[4],
                                    const theta_point_2x51_t P[4],
                                    const theta_point_2x51_t I[4])
{
    vfp2_t P8[THETA_COORDS];
    vfp2_t I8[THETA_COORDS];
    vfp2_t O8[THETA_COORDS];

    pack_8x_from_2x_slots(P8, P);
    pack_8x_from_2x_slots(I8, I);
    generic_eval_8x(O8, P8, I8);
    scatter_8x_to_2x_slots(out, O8);
}

static void
scalar_theta_point_to_montgomery(theta_couple_point_t out[EVAL_POINTS],
                                 const theta_point_t P[EVAL_POINTS],
                                 const theta_point_t A[EVAL_POINTS])
{
    theta_structure_t S;

    for (int i = 0; i < EVAL_POINTS; i++) {
        memset(&S, 0, sizeof(S));
        S.null_point = A[i];
        theta_point_to_montgomery_point(&out[i], &P[i], &S);
    }
}

static int
compare_xz_projective(const ec_point_t *got, const ec_point_t *want)
{
    fp2_t lhs, rhs;

    fp2_mul(&lhs, &got->x, &want->z);
    fp2_mul(&rhs, &want->x, &got->z);
    return fp2_is_equal(&lhs, &rhs);
}

static int
compare_montgomery_products(const char *name,
                            const theta_couple_point_t *got,
                            const theta_couple_point_t *want,
                            int count)
{
    for (int i = 0; i < count; i++) {
        if (!compare_xz_projective(&got[i].P1, &want[i].P1)) {
            printf("%s P1 mismatch point=%d\n", name, i);
            return 0;
        }
        if (!compare_xz_projective(&got[i].P2, &want[i].P2)) {
            printf("%s P2 mismatch point=%d\n", name, i);
            return 0;
        }
    }
    return 1;
}

static void
unpack_montgomery_2x(theta_couple_point_t P[2], const vfp2_t *in)
{
    const int ch[2][4] = { { 7, 6, 5, 4 }, { 3, 2, 1, 0 } };
    fp2_vec_t p[2][4];

    for (int point = 0; point < 2; point++) {
        for (int coord = 0; coord < 4; coord++) {
            get_channel_8x1w(p[point][coord].re, &in->re, ch[point][coord]);
            get_channel_8x1w(p[point][coord].im, &in->im, ch[point][coord]);
        }
        fp2_51to64_local(&P[point].P1.x, &p[point][0]);
        fp2_51to64_local(&P[point].P1.z, &p[point][1]);
        fp2_51to64_local(&P[point].P2.x, &p[point][2]);
        fp2_51to64_local(&P[point].P2.z, &p[point][3]);
    }
}

static void
unpack_montgomery_4x(theta_couple_point_t P[4], const vfp2_t in[THETA_MONT_4X_WORDS])
{
    const int ch[4][2] = { { 7, 6 }, { 5, 4 }, { 3, 2 }, { 1, 0 } };
    fp2_vec_t x1[4], z1[4], x2[4], z2[4];

    for (int point = 0; point < 4; point++) {
        get_channel_8x1w(x1[point].re, &in[THETA_MONT_P1_XZ].re, ch[point][0]);
        get_channel_8x1w(x1[point].im, &in[THETA_MONT_P1_XZ].im, ch[point][0]);
        get_channel_8x1w(z1[point].re, &in[THETA_MONT_P1_XZ].re, ch[point][1]);
        get_channel_8x1w(z1[point].im, &in[THETA_MONT_P1_XZ].im, ch[point][1]);
        get_channel_8x1w(x2[point].re, &in[THETA_MONT_P2_XZ].re, ch[point][0]);
        get_channel_8x1w(x2[point].im, &in[THETA_MONT_P2_XZ].im, ch[point][0]);
        get_channel_8x1w(z2[point].re, &in[THETA_MONT_P2_XZ].re, ch[point][1]);
        get_channel_8x1w(z2[point].im, &in[THETA_MONT_P2_XZ].im, ch[point][1]);
        fp2_51to64_local(&P[point].P1.x, &x1[point]);
        fp2_51to64_local(&P[point].P1.z, &z1[point]);
        fp2_51to64_local(&P[point].P2.x, &x2[point]);
        fp2_51to64_local(&P[point].P2.z, &z2[point]);
    }
}

static void
unpack_montgomery_4x2x1w(theta_couple_point_t P[4],
                         const fp8_t in[THETA_MONT_COORDS])
{
    const int re_ch[4] = { 6, 4, 2, 0 };
    const int im_ch[4] = { 7, 5, 3, 1 };
    fp2_vec_t x1[4], z1[4], x2[4], z2[4];

    for (int point = 0; point < 4; point++) {
        get_channel_8x1w(x1[point].re, &in[THETA_MONT_X1], re_ch[point]);
        get_channel_8x1w(x1[point].im, &in[THETA_MONT_X1], im_ch[point]);
        get_channel_8x1w(z1[point].re, &in[THETA_MONT_Z1], re_ch[point]);
        get_channel_8x1w(z1[point].im, &in[THETA_MONT_Z1], im_ch[point]);
        get_channel_8x1w(x2[point].re, &in[THETA_MONT_X2], re_ch[point]);
        get_channel_8x1w(x2[point].im, &in[THETA_MONT_X2], im_ch[point]);
        get_channel_8x1w(z2[point].re, &in[THETA_MONT_Z2], re_ch[point]);
        get_channel_8x1w(z2[point].im, &in[THETA_MONT_Z2], im_ch[point]);
        fp2_51to64_local(&P[point].P1.x, &x1[point]);
        fp2_51to64_local(&P[point].P1.z, &z1[point]);
        fp2_51to64_local(&P[point].P2.x, &x2[point]);
        fp2_51to64_local(&P[point].P2.z, &z2[point]);
    }
}

static void
unpack_montgomery_8x(theta_couple_point_t P[EVAL_POINTS], const vfp2_t in[THETA_MONT_COORDS])
{
    fp2_vec_t x1[EVAL_POINTS], z1[EVAL_POINTS], x2[EVAL_POINTS], z2[EVAL_POINTS];

    for (int point = 0; point < EVAL_POINTS; point++) {
        int channel = 7 - point;

        get_channel_8x1w(x1[point].re, &in[THETA_MONT_X1].re, channel);
        get_channel_8x1w(x1[point].im, &in[THETA_MONT_X1].im, channel);
        get_channel_8x1w(z1[point].re, &in[THETA_MONT_Z1].re, channel);
        get_channel_8x1w(z1[point].im, &in[THETA_MONT_Z1].im, channel);
        get_channel_8x1w(x2[point].re, &in[THETA_MONT_X2].re, channel);
        get_channel_8x1w(x2[point].im, &in[THETA_MONT_X2].im, channel);
        get_channel_8x1w(z2[point].re, &in[THETA_MONT_Z2].re, channel);
        get_channel_8x1w(z2[point].im, &in[THETA_MONT_Z2].im, channel);
        fp2_51to64_local(&P[point].P1.x, &x1[point]);
        fp2_51to64_local(&P[point].P1.z, &z1[point]);
        fp2_51to64_local(&P[point].P2.x, &x2[point]);
        fp2_51to64_local(&P[point].P2.z, &z2[point]);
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
make_unscaled_precomp(theta_point_t *null, theta_point_t *dual, const theta_structure_t *A)
{
    dual->x = A->YZT0;
    dual->y = A->XZT0;
    dual->z = A->XYT0;
    dual->t = A->XYZ0;
    null->x = A->yzt0;
    null->y = A->xzt0;
    null->z = A->xyt0;
    null->t = A->xyz0;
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
compare_theta(const char *name, const theta_point_t *got, const theta_point_t *want, int n)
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
compare_theta_point_projective(const char *name,
                               const theta_point_t *got,
                               const theta_point_t *want,
                               int point)
{
    int base = -1;
    fp2_t lhs, rhs;

    for (int coord = 0; coord < 4; coord++) {
        if (!fp2_is_zero(theta_coord_const(got, coord)) &&
            !fp2_is_zero(theta_coord_const(want, coord))) {
            base = coord;
            break;
        }
    }
    if (base < 0) {
        for (int coord = 0; coord < 4; coord++) {
            if (!fp2_is_zero(theta_coord_const(got, coord)) ||
                !fp2_is_zero(theta_coord_const(want, coord))) {
                printf("%s projective mismatch point=%d no common nonzero coord\n", name, point);
                return 0;
            }
        }
        return 1;
    }

    for (int coord = 0; coord < 4; coord++) {
        fp2_mul(&lhs, theta_coord_const(got, coord), theta_coord_const(want, base));
        fp2_mul(&rhs, theta_coord_const(want, coord), theta_coord_const(got, base));
        if (!fp2_is_equal(&lhs, &rhs)) {
            printf("%s projective mismatch point=%d coord=%d base=%d\n",
                   name,
                   point,
                   coord,
                   base);
            return 0;
        }
    }
    return 1;
}

static int
compare_theta_pair_projective(const char *name,
                              const theta_point_t got[2],
                              const theta_point_t want[2])
{
    for (int point = 0; point < 2; point++) {
        if (!compare_theta_point_projective(name, &got[point], &want[point], point)) {
            return 0;
        }
    }
    return 1;
}

static void
test_chain_high_half_to_1x4x2x1w(fp8_t *out, const theta_point_2x51_t *in)
{
    const __m512i high_dup = VSET(7, 7, 6, 6, 5, 5, 4, 4);

    for (int i = 0; i < FP51_LIMBS; i++) {
        const __m512i re = VPERMV(high_dup, in->c.re.limb[i]);
        const __m512i im = VPERMV(high_dup, in->c.im.limb[i]);
        out->limb[i] = VMBLEND(0xaa, re, im);
    }
}

static void
test_chain_precomp_from_high_null_2x51(vfp2_t *dual_products,
                                           vfp2_t *null_products,
                                           const theta_point_2x51_t *current_null)
{
    fp8_t A4, null4, dual4;
    const __m512i re_idx = VSET(6, 4, 2, 0, 6, 4, 2, 0);
    const __m512i im_idx = VSET(7, 5, 3, 1, 7, 5, 3, 1);

    test_chain_high_half_to_1x4x2x1w(&A4, current_null);
#if POKE_TEST_LEVEL == 5
    // Match chain.c: a codomain Hadamard gives <8p, while 3m1s accepts <4p.
    fp_condsub_8x1w(&A4, &A4, P51_X4);
#endif
    theta_precomp_1x4x2x1w_3m1s(&null4, &dual4, &A4);
    for (int i = 0; i < FP51_LIMBS; i++) {
        null_products->re.limb[i] = VPERMV(re_idx, null4.limb[i]);
        null_products->im.limb[i] = VPERMV(im_idx, null4.limb[i]);
        dual_products->re.limb[i] = VPERMV(re_idx, dual4.limb[i]);
        dual_products->im.limb[i] = VPERMV(im_idx, dual4.limb[i]);
    }
}

static void
test_chain_keep_high_half_2x51(theta_point_2x51_t *out, const theta_point_2x51_t *in)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        out->c.re.limb[i] = VMBLEND(0x0f, in->c.re.limb[i], VZERO);
        out->c.im.limb[i] = VMBLEND(0x0f, in->c.im.limb[i], VZERO);
    }
}

static void
test_chain_broadcast_eval_I_2x51(theta_point_2x51_t *out, const theta_point_2x51_t *BI)
{
    const __m512i low_to_both = VSET(3, 2, 1, 0, 3, 2, 1, 0);

    for (int i = 0; i < FP51_LIMBS; i++) {
        out->c.re.limb[i] = VPERMV(low_to_both, BI->c.re.limb[i]);
        out->c.im.limb[i] = VPERMV(low_to_both, BI->c.im.limb[i]);
    }
}

static int
check_generic_eval_hp_policy(void)
{
    theta_point_t P[HP_EVAL_POINTS], I[HP_EVAL_POINTS], ref[HP_EVAL_POINTS], got[HP_EVAL_POINTS];
    theta_point_t I_pair[2];
    theta_point_2x51_t slots[HP_EVAL_POINTS / 2], I2;
    theta_isogeny_t phi;

    memset(&phi, 0, sizeof(phi));
    phi.bool1 = 0;
#if POKE_TEST_LEVEL == 5
    // Exercise both codomain conventions and both accepted I ranges and the protocol I<2p entry.
#else
    // Include multiple 8x batches, every tail, and the terminal no-H frame.
#endif
    for (int final_h = 0; final_h <= 1; final_h++) {
        phi.bool2 = final_h;
        for (int p = 0; p < HP_EVAL_POINTS; p++) {
            for (int c = 0; c < 4; c++) {
                fp2_set_pair(theta_coord(&P[p], c),
                             (digit_t)(101 + 19 * p + 3 * c),
                             (digit_t)(113 + 23 * p + 5 * c));
                fp2_set_pair(theta_coord(&I[p], c),
                             (digit_t)(211 + 7 * c),
                             (digit_t)(227 + 11 * c));
            }
            phi.precomputation = I[p];
            theta_isogeny_eval(&ref[p], &phi, &P[p]);
        }
        I_pair[0] = I[0];
        I_pair[1] = I[0];
#if POKE_TEST_LEVEL == 5
        for (int lifted = 0; lifted <= 2; lifted++) {
            pack_2x(&I2, I_pair);
            if (lifted == 1) {
                fp8_t four_p;
                uint64_t carry = 0;
                for (int limb = 0; limb < FP51_LIMBS; limb++) {
                    uint64_t word = 4 * P51[limb] + carry;
                    four_p.limb[limb] = VSET1(word & FP51_MASK);
                    carry = word >> 51;
                }
                // Same field elements, represented in [4p, 6p), before batch preparation.
                mp_add8x1w(&I2.c.re, &I2.c.re, &four_p);
                mp_add8x1w(&I2.c.im, &I2.c.im, &four_p);
            }

            for (int point_count = 1; point_count <= HP_EVAL_POINTS; point_count++) {
                const int slot_count = (point_count + 1) / 2;

                for (int slot = 0; slot < slot_count; slot++) {
                    pack_2x(&slots[slot], &P[2 * slot]);
                }
                if (lifted == 2) {
                    if (final_h) {
                        generic_eval_hp_2p(slots, (size_t)point_count, &I2);
                    } else {
                        generic_eval_hp_no_h_2p(slots, (size_t)point_count, &I2);
                    }
                } else if (final_h) {
                    generic_eval_hp(slots, (size_t)point_count, &I2);
                } else {
                    generic_eval_hp_no_h(slots, (size_t)point_count, &I2);
                }
                for (int slot = 0; slot < slot_count; slot++) {
                    unpack_2x(&got[2 * slot], &slots[slot]);
                }
                for (int point = 0; point < point_count; point++) {
                    for (int coord = 0; coord < 4; coord++) {
                        if (!fp2_is_equal(theta_coord_const(&got[point], coord),
                                          theta_coord_const(&ref[point], coord))) {
                            printf("generic_eval_hp mismatch point_count=%d point=%d coord=%d\n",
                                   point_count,
                                   point,
                                   coord);
                            return 0;
                        }
#else
        pack_2x(&I2, I_pair);

        for (int point_count = 1; point_count <= HP_EVAL_POINTS; point_count++) {
            const int slot_count = (point_count + 1) / 2;

            for (int slot = 0; slot < slot_count; slot++) {
                pack_2x(&slots[slot], &P[2 * slot]);
            }
            if (final_h) generic_eval_hp(slots, (size_t)point_count, &I2);
            else generic_eval_hp_no_h(slots, (size_t)point_count, &I2);
            for (int slot = 0; slot < slot_count; slot++) {
                unpack_2x(&got[2 * slot], &slots[slot]);
            }
            for (int point = 0; point < point_count; point++) {
                for (int coord = 0; coord < 4; coord++) {
                    if (!fp2_is_equal(theta_coord_const(&got[point], coord),
                                      theta_coord_const(&ref[point], coord))) {
                        printf("generic_eval_hp mismatch point_count=%d point=%d coord=%d\n",
                               point_count,
                               point,
                               coord);
                        return 0;
#endif
                    }
                }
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
    fp8_t A4, out4, p4;
    theta_point_t got, want;

    theta_to_product_scalar(&want, A);
    for (int i = 0; i < FP51_LIMBS; i++) {
        p4.limb[i] = VSET1(P51[i]);
    }
#if POKE_TEST_LEVEL == 5
    for (int lift = 0; lift < 4; lift++) {
#else
    for (int lift = 0; lift < 8; lift++) {
#endif
        pack_1x4(&A4, A);
        for (int j = 0; j < lift; j++) {
            mp_add8x1w(&A4, &A4, &p4);
        }
        for (int alias = 0; alias < 2; alias++) {
            if (alias) {
                out4 = A4;
                theta_to_product_1x4x2x1w(&out4, &out4);
            } else {
                theta_to_product_1x4x2x1w(&out4, &A4);
            }
            if (!fp8_is_lt2p_local(&out4)) {
                printf("theta_to_product output >=2p lift=%d alias=%d\n", lift, alias);
                return 0;
            }
            for (int i = 0; i < FP51_LIMBS; i++) {
                uint64_t words[8];
                memcpy(words, &out4.limb[i], sizeof(words));
                for (int lane = 0; lane < 8; lane++) {
                    if ((words[lane] & ~FP51_MASK) != 0) {
                        printf("theta_to_product uncarried output limb=%d lane=%d\n", i, lane);
                        return 0;
                    }
                }
            }
            unpack_1x4(&got, &out4);
            for (int c = 0; c < 4; c++) {
                if (!fp2_is_equal(theta_coord_const(&got, c), theta_coord_const(&want, c))) {
                    printf("theta_to_product mismatch coord=%d lift=%d alias=%d\n", c, lift, alias);
                    return 0;
                }
            }
        }
    }
    return 1;
}

static int
check_theta_chain_writeback_ec_point_51(const theta_point_t P[EVAL_POINTS],
                                       const theta_point_t *A)
{
    theta_point_2x51_t slots[3], A2[3];
    vfp2_t got_mont[HD_OPT_CHAIN_FIXED_SLOTS];
    theta_couple_point_t got_points[EVAL_POINTS], want_points[EVAL_POINTS];
    ec_point_51t got_curve51[2], got_point1_51[EVAL_POINTS], got_point2_51[EVAL_POINTS];
    theta_point_t product_curve_want;
    theta_structure_t A_structure;
    fp8_t A4, product_curve51;
    theta_point_t A_pair[2];

    memset(&A_structure, 0, sizeof(A_structure));
    A_structure.null_point = *A;
    A_pair[0] = *A;
    A_pair[1] = *A;
    for (int batch = 0; batch < 3; batch++) {
        pack_2x(&slots[batch], &P[2 * batch]);
        pack_2x(&A2[batch], A_pair);
        theta_product_point_to_montgomery_2x(&got_mont[batch], &slots[batch], &A2[batch]);
#if POKE_TEST_LEVEL == 5
        /* Matrix rows stay <8p; only the shared frame is contracted to <2p. */
        fp8_t prime;
        for (int limb = 0; limb < FP51_LIMBS; limb++) {
            prime.limb[limb] = VSET1(P51[limb]);
        }
        theta_point_2x51_t wide = slots[batch], frame = A2[batch];
        fp_condsub_8x1w(&wide.c.re, &wide.c.re, P51);
        fp_condsub_8x1w(&wide.c.im, &wide.c.im, P51);
        fp_condsub_8x1w(&frame.c.re, &frame.c.re, P51);
        fp_condsub_8x1w(&frame.c.im, &frame.c.im, P51);
        mp_add8x1w(&frame.c.re, &frame.c.re, &prime);
        mp_add8x1w(&frame.c.im, &frame.c.im, &prime);
        for (int lift = 0; lift < 8; lift++) {
            if (lift) {
                mp_add8x1w(&wide.c.re, &wide.c.re, &prime);
                mp_add8x1w(&wide.c.im, &wide.c.im, &prime);
            }
            for (int alias = 0; alias < 3; alias++) {
                theta_point_2x51_t point_copy = wide, frame_copy = frame;
                vfp2_t result;
                if (alias == 1) {
                    theta_product_point_to_montgomery_2x(&point_copy.c, &point_copy, &frame_copy);
                    result = point_copy.c;
                } else if (alias == 2) {
                    theta_product_point_to_montgomery_2x(&frame_copy.c, &point_copy, &frame_copy);
                    result = frame_copy.c;
                } else {
                    theta_product_point_to_montgomery_2x(&result, &point_copy, &frame_copy);
                }
                if (!fp8_is_lt2p_local(&result.re) || !fp8_is_lt2p_local(&result.im)) {
                    printf("matrix writeback output >=2p lift=%d alias=%d\n", lift, alias);
                    return 0;
                }
                for (int limb = 0; limb < FP51_LIMBS; limb++) {
                    uint64_t re[8], im[8];
                    memcpy(re, &result.re.limb[limb], sizeof(re));
                    memcpy(im, &result.im.limb[limb], sizeof(im));
                    for (int lane = 0; lane < 8; lane++) {
                        if (((re[lane] | im[lane]) & ~FP51_MASK) != 0) {
                            printf("matrix writeback uncarried lift=%d alias=%d\n", lift, alias);
                            return 0;
                        }
                    }
                }
                theta_couple_point_t got_pair[EVAL_POINTS], want_pair[EVAL_POINTS];
                unpack_montgomery_2x(got_pair, &result);
                for (int point = 0; point < 2; point++) {
                    theta_point_to_montgomery_point(&want_pair[point], &P[2 * batch + point], &A_structure);
                }
                if (!compare_montgomery_products("matrix writeback 8x2", got_pair, want_pair, 2)) {
                    return 0;
                }
            }
        }
#endif
    }
    pack_1x4(&A4, A);
    theta_to_product_1x4x2x1w(&product_curve51, &A4);

    theta_chain_writeback_ec_point_51(got_curve51,
                                      got_point1_51,
                                      got_point2_51,
                                      &product_curve51,
                                      got_mont);

    theta_to_product_scalar(&product_curve_want, A);
    if (!compare_product_curve51("theta_chain_writeback_ec_point_51", got_curve51, &product_curve_want)) {
        return 0;
    }

    for (int point = 0; point < 6; point++) {
        montgomery51_to_couple(&got_points[point], &got_point1_51[point], &got_point2_51[point]);
        theta_point_to_montgomery_point(&want_points[point], &P[point], &A_structure);
    }
    return compare_montgomery_products("theta_chain_writeback_ec_point_51", got_points, want_points, 6);
}

static void
make_protocol_eval_inputs(theta_couple_point_t eval_input[CHAIN_EVAL_POINTS],
                          const theta_couple_curve_t *E12)
{
    ec_curve_t curve = E12->E1;
    jac_point_t P, Q, R, S, X, Y, T;
    jac_point_t P23x, Q23x, PmQ23x;
    ec_basis_t E0_two, E0_three, E0_five;
    ec_basis_t tmp_basis;
    ec_basis_t eval_points, imPQ23x;
    ec_basis_t RS;

    copy_point(&E0_two.P, &BASIS_EVEN.P);
    copy_point(&E0_two.Q, &BASIS_EVEN.Q);
    copy_point(&E0_two.PmQ, &BASIS_EVEN.PmQ);
    copy_point(&tmp_basis.P, &E0_two.P);
    copy_point(&tmp_basis.Q, &E0_two.Q);
    copy_point(&tmp_basis.PmQ, &E0_two.PmQ);

    copy_point(&E0_three.P, &BASIS_THREE.P);
    copy_point(&E0_three.Q, &BASIS_THREE.Q);
    copy_point(&E0_three.PmQ, &BASIS_THREE.PmQ);
    copy_point(&E0_five.P, &BASIS_C.P);
    copy_point(&E0_five.Q, &BASIS_C.Q);
    copy_point(&E0_five.PmQ, &BASIS_C.PmQ);

    // lift_basis(&P, &Q, &E0_two, curve);
    (void)P;
    (void)Q;
    (void)tmp_basis;
    (void)imPQ23x;
    lift_basis(&R, &S, &E0_three, &curve);
    lift_basis(&X, &Y, &E0_five, &curve);

    ADD(&P23x, &R, &X, &curve);
    ADD(&Q23x, &S, &Y, &curve);
    jac_neg(&T, &Q23x);
    ADD(&PmQ23x, &P23x, &T, &curve);

    jac_to_xz(&eval_points.P, &P23x);
    jac_to_xz(&eval_points.Q, &Q23x);
    jac_to_xz(&eval_points.PmQ, &PmQ23x);

    ec_curve_to_basis_35(&RS, &E12->E2);

    copy_point(&eval_input[0].P1, &eval_points.P);
    ec_set_zero(&eval_input[0].P2);
    copy_point(&eval_input[1].P1, &eval_points.Q);
    ec_set_zero(&eval_input[1].P2);
    copy_point(&eval_input[2].P1, &eval_points.PmQ);
    ec_set_zero(&eval_input[2].P2);

    ec_set_zero(&eval_input[3].P1);
    copy_point(&eval_input[3].P2, &RS.P);
    ec_set_zero(&eval_input[4].P1);
    copy_point(&eval_input[4].P2, &RS.Q);
    ec_set_zero(&eval_input[5].P1);
    copy_point(&eval_input[5].P2, &RS.PmQ);
}

static int
keygen_fixture_eval_three_vec(ec_curve_t *image,
                              const ec_isog_odd_t *phi,
                              ec_point_t *points,
                              unsigned short length)
{
    ec_point_t A24_64;
    ec_point_51t R_51, A24_51, pts_51[6];

    if (length > 6) {
        return 0;
    }

    AC_to_A24(&A24_64, &phi->curve);
    ec64to51(&R_51, &phi->ker_plus);
    ec64to51(&A24_51, &A24_64);

    for (unsigned short i = 0; i < length; i++) {
        ec64to51(&pts_51[i], &points[i]);
    }

#if POKE_TEST_LEVEL == 1
    vec_3isog_strategy(&R_51, &A24_51, pts_51, length, (uint8_t)phi->degree[0]);
#else
    vec_3isog_strategy(&R_51, &A24_51, pts_51, length, (unsigned)phi->degree[0]);
#endif

    for (unsigned short i = 0; i < length; i++) {
        ec51to64(&points[i], &pts_51[i]);
    }
    ec51to64(&A24_64, &A24_51);
    A24_to_AC(image, &A24_64);
    A24_to_AC(image, &A24_64);
    image->is_A24_computed_and_normalized = false;
    return 1;
}

static int
make_chain_bench_inputs(theta_couple_curve_t *E12,
                        theta_couple_point_t *T1,
                        theta_couple_point_t *T2,
                        theta_couple_point_t *T1m2,
                        theta_couple_point_t eval_input[CHAIN_EVAL_POINTS])
{
    ibz_t q, rhs, deg, A, q_bound, three_m1_order, remainder, inverse;
    quat_alg_elem_t tau;
    ec_curve_t curve = CURVE_E0;
    ec_curve_t E1;
    ec_basis_t E0_two, E0_three;
    ec_isog_odd_t isog;
    ec_point_t test_point;
    int ok = 0;
    int found_q = 0;

    ibz_init(&q);
    ibz_init(&rhs);
    ibz_init(&deg);
    ibz_init(&A);
    ibz_init(&q_bound);
    ibz_init(&three_m1_order);
    ibz_init(&remainder);
    ibz_init(&inverse);
    quat_alg_elem_init(&tau);

    ibz_div_2exp(&A, &TORSION_PLUS_2POWER, 2);
    ibz_div_2exp(&q_bound, &TORSION_PLUS_2POWER, 4);
    for (int i = 0; i < 1000; i++) {
        ibz_rand_interval(&q, &ibz_const_zero, &q_bound);
        ibz_sub(&deg, &A, &q);
        if (ibz_divides(&q, &ibz_const_two) == 0 &&
            ibz_divides(&q, &ibz_const_three) == 0 &&
            ibz_divides(&q, &ibz_const_five) == 0 &&
            ibz_divides(&deg, &ibz_const_three) == 0 &&
            ibz_divides(&deg, &ibz_const_five) == 0) {
            found_q = 1;
            break;
        }
    }
    if (!found_q) {
        printf("production chain fixture could not find a keygen q\n");
        goto cleanup;
    }

    ibz_mul(&rhs, &deg, &q);
    ibz_mul(&rhs, &rhs, &TORSION_PLUS_3POWER);
    if (represent_integer(&tau, &rhs, &QUATALG_PINFTY) == 0) {
        printf("production chain fixture represent_integer failed\n");
        goto cleanup;
    }

    copy_point(&E0_two.P, &BASIS_EVEN.P);
    copy_point(&E0_two.Q, &BASIS_EVEN.Q);
    copy_point(&E0_two.PmQ, &BASIS_EVEN.PmQ);
    copy_point(&E0_three.P, &BASIS_THREE.P);
    copy_point(&E0_three.Q, &BASIS_THREE.Q);
    copy_point(&E0_three.PmQ, &BASIS_THREE.PmQ);

    endomorphism_application_three_basis(&E0_three, &curve, &tau, POWER_OF_3);
    endomorphism_application_even_basis(&E0_two, &curve, &tau, POWER_OF_2);

    isog.curve = curve;
    ibz_div(&three_m1_order, &remainder, &TORSION_PLUS_3POWER, &ibz_const_three);
    ec_mul_ibz(&test_point, &curve, &three_m1_order, &E0_three.P);
    if (ec_is_zero(&test_point)) {
        ec_mul_ibz(&test_point, &curve, &three_m1_order, &E0_three.Q);
        if (ec_is_zero(&test_point)) {
            printf("production chain fixture invalid 3^b torsion points\n");
            goto cleanup;
        }
        copy_point(&isog.ker_plus, &E0_three.Q);
    } else {
        ec_mul_ibz(&test_point, &curve, &three_m1_order, &E0_three.P);
        if (ec_is_zero(&test_point)) {
            printf("production chain fixture invalid 3^b torsion points\n");
            goto cleanup;
        }
        copy_point(&isog.ker_plus, &E0_three.P);
    }
    ec_set_zero(&isog.ker_minus);
    ec_mul_ibz(&test_point, &curve, &three_m1_order, &isog.ker_plus);
    if (ec_is_zero(&test_point)) {
        printf("production chain fixture 3-isogeny kernel has wrong order\n");
        goto cleanup;
    }
    isog.degree[0] = POWER_OF_3;
    for (int i = 1; i < P_LEN + M_LEN; i++) {
        isog.degree[i] = 0;
    }
    if (!keygen_fixture_eval_three_vec(&E1, &isog, (ec_point_t *)&E0_two, 3)) {
        printf("production chain fixture 3-isogeny evaluation failed\n");
        goto cleanup;
    }

    E12->E1 = curve;
    E12->E2 = E1;

    copy_point(&T1->P1, &BASIS_EVEN.P);
    copy_point(&T2->P1, &BASIS_EVEN.Q);
    copy_point(&T1m2->P1, &BASIS_EVEN.PmQ);
    ec_mul_ibz(&T1->P1, &curve, &q, &T1->P1);
    ec_mul_ibz(&T2->P1, &curve, &q, &T2->P1);
    ec_mul_ibz(&T1m2->P1, &curve, &q, &T1m2->P1);

    ibz_invmod(&inverse, &TORSION_PLUS_3POWER, &TORSION_PLUS_2POWER);
    ec_mul_ibz(&E0_two.P, &E1, &inverse, &E0_two.P);
    ec_mul_ibz(&E0_two.Q, &E1, &inverse, &E0_two.Q);
    ec_mul_ibz(&E0_two.PmQ, &E1, &inverse, &E0_two.PmQ);
    T1->P2 = E0_two.P;
    T2->P2 = E0_two.Q;
    T1m2->P2 = E0_two.PmQ;

    make_protocol_eval_inputs(eval_input, E12);
    ok = 1;

cleanup:
    quat_alg_elem_finalize(&tau);
    ibz_finalize(&inverse);
    ibz_finalize(&remainder);
    ibz_finalize(&three_m1_order);
    ibz_finalize(&q_bound);
    ibz_finalize(&A);
    ibz_finalize(&deg);
    ibz_finalize(&rhs);
    ibz_finalize(&q);
    return ok;
}

static int
make_opt_chain_fixture(hd_chain_fixture_t *fixture)
{
    const int n = POWER_OF_2 - 2;
    int *strategy = strategies[2];
    int len_count = 0;
    int index = 0;

    memset(fixture, 0, sizeof(*fixture));
    if (!make_chain_bench_inputs(&fixture->E12,
                                 &fixture->T1,
                                 &fixture->T2,
                                 &fixture->T1m2,
                                 fixture->eval_input)) {
        return 0;
    }

    if (!prepare_fixture_theta_chain_inputs(fixture)) {
        return 0;
    }

    while (len_count != n - 1 && index < n + 10) {
        len_count += strategy[index];
        index++;
    }
    if (len_count != n - 1) {
        printf("opt chain fixture could not match initial strategy length\n");
        return 0;
    }
    if (index + 1 <= 1 || index + 1 > HD_OPT_CHAIN_MAX_STACK) {
        printf("opt chain fixture stack length out of range: %d\n", index + 1);
        return 0;
    }
    return 1;
}

static int
compare_curve_to_product_curve51(const char *label,
                                 const ec_point_51t got_curve[2],
                                 const theta_couple_curve_t *want)
{
    theta_point_t want_product;

    want_product.x = want->E1.A;
    want_product.y = want->E1.C;
    want_product.z = want->E2.A;
    want_product.t = want->E2.C;
    return compare_product_curve51(label, got_curve, &want_product);
}

static void
free_theta_chain(theta_chain_t *chain)
{
    free(chain->steps);
    chain->steps = NULL;
}

static int
run_ref_chain(theta_chain_t *out, const hd_chain_fixture_t *fixture)
{
    theta_couple_curve_t E12 = fixture->E12;

    memset(out, 0, sizeof(*out));
    return theta_chain_comput_strategy(out,
                                       POWER_OF_2 - 2,
                                       &E12,
                                       &fixture->T1,
                                       &fixture->T2,
                                       &fixture->T1m2,
                                       strategies[2],
                                       1);
}

static void
eval_ref_chain(theta_couple_point_t out[CHAIN_EVAL_POINTS],
               theta_chain_t *chain,
               const hd_chain_fixture_t *fixture)
{
    theta_couple_curve_t E12 = fixture->E12;

    for (int point = 0; point < CHAIN_EVAL_POINTS; point++) {
        theta_couple_point_t input = fixture->eval_input[point];
        theta_chain_eval_special_case(&out[point], chain, &input, &E12);
    }
}

static int
check_theta_chain_gluing_handoff(const hd_chain_fixture_t *fixture)
{
    const int n = POWER_OF_2 - 2;
    const int *strategy = strategies[2];
    theta_chain_handoff_51t handoff;
#if POKE_TEST_LEVEL == 1
    theta_chain_gluing_trace_51t trace;
#endif
    theta_couple_curve_t E12 = fixture->E12;
    theta_couple_jac_point_t xyT1, xyT2, xyK1, xyK2;
    theta_couple_jac_point_t points1[HD_OPT_CHAIN_MAX_STACK];
    theta_couple_jac_point_t points2[HD_OPT_CHAIN_MAX_STACK];
    theta_point_t Q1[HD_OPT_CHAIN_MAX_STACK], Q2[HD_OPT_CHAIN_MAX_STACK];
    theta_point_t fixed[CHAIN_EVAL_POINTS];
    theta_point_t got_pair[2], want_pair[2];
    theta_point_t got_null[2], got_dual[2];
    theta_point_t want_null, want_dual;
    theta_point_2x51_t packed_precomp;
    theta_point_2x51_t BI, I2;
    theta_gluing_t phi;
    theta_isogeny_t step;
    theta_structure_t codomain;
    ec_basis_t bas1, bas2;
    int level[HD_OPT_CHAIN_MAX_STACK] = { 0 };
    int len_count = 0;
    int index = 0;
    size_t len_list;
    size_t ref_stack_len;

#if POKE_TEST_LEVEL == 1
    if (!gluingisogeny(&handoff, &trace,
#elif POKE_TEST_LEVEL == 5
    theta_chain_gluing_trace_51t trace;
    if (!gluingisogeny(&handoff,
                      &trace,
#else
    if (!gluingisogeny(&handoff,
#endif
                                          &fixture->kernel_X,
                                          &fixture->kernel_Z,
                                          &fixture->A24,
                                          &fixture->C24,
                                          &fixture->A_lift,
                                          &fixture->xP,
                                          &fixture->yP,
                                          fixture->eval51,
                                          n,
                                          strategy)) {
        printf("gluingisogeny returned failure\n");
        return 0;
    }

    copy_point(&bas1.P, &fixture->T1.P1);
    copy_point(&bas1.Q, &fixture->T2.P1);
    copy_point(&bas1.PmQ, &fixture->T1m2.P1);
    copy_point(&bas2.P, &fixture->T1.P2);
    copy_point(&bas2.Q, &fixture->T2.P2);
    copy_point(&bas2.PmQ, &fixture->T1m2.P2);

    lift_basis(&xyT1.P1, &xyT2.P1, &bas1, &E12.E1);
    lift_basis(&xyT1.P2, &xyT2.P2, &bas2, &E12.E2);

    while (len_count != n - 1 && index < n + 10) {
        const int d = strategy[index];
        if (d <= 0 || len_count + d > n - 1) {
            printf("ref gluing handoff strategy invalid index=%d d=%d len_count=%d\n",
                   index,
                   d,
                   len_count);
            return 0;
        }
        len_count += d;
        index++;
    }
    if (len_count != n - 1) {
        printf("ref gluing handoff could not match initial strategy length\n");
        return 0;
    }
    len_list = (size_t)index + 1;
    if (len_list <= 1 || len_list > HD_OPT_CHAIN_MAX_STACK) {
        printf("ref gluing handoff stack length out of range: %zu\n", len_list);
        return 0;
    }

    copy_jac_point(&points1[0].P1, &xyT1.P1);
    copy_jac_point(&points1[0].P2, &xyT1.P2);
    copy_jac_point(&points2[0].P1, &xyT2.P1);
    copy_jac_point(&points2[0].P2, &xyT2.P2);
    level[0] = 0;
    for (size_t i = 1; i < len_list; i++) {
        double_couple_jac_point_iter(&points1[i], strategy[i - 1], &E12, &points1[i - 1]);
        double_couple_jac_point_iter(&points2[i], strategy[i - 1], &E12, &points2[i - 1]);
        level[i] = strategy[i - 1];
    }

    copy_jac_point(&xyK1.P1, &points1[len_list - 1].P1);
    copy_jac_point(&xyK1.P2, &points1[len_list - 1].P2);
    copy_jac_point(&xyK2.P1, &points2[len_list - 1].P1);
    copy_jac_point(&xyK2.P2, &points2[len_list - 1].P2);
    gluing_comput(&phi, &E12, &xyK1, &xyK2);
#if POKE_TEST_LEVEL == 5

    {
        const jac_point_t *want_jac[4] = {
            &points1[len_list - 1].P1,
            &points1[len_list - 1].P2,
            &points2[len_list - 1].P1,
            &points2[len_list - 1].P2
        };
        for (int lane = 0; lane < 4; lane++) {
            ec_point_51t got51;
            ec_point_t got64, want64;

            {
                const int re_lane = 6 - 2 * (int)((unsigned)lane);
                const int im_lane = re_lane + 1;
                get_channel_8x1w((&got51.X)->re, (&trace.first_top_X), re_lane);
                get_channel_8x1w((&got51.X)->im, (&trace.first_top_X), im_lane);
            }
            {
                const int re_lane = 6 - 2 * (int)((unsigned)lane);
                const int im_lane = re_lane + 1;
                get_channel_8x1w((&got51.Z)->re, (&trace.first_top_Z), re_lane);
                get_channel_8x1w((&got51.Z)->im, (&trace.first_top_Z), im_lane);
            }
            point51_to_point(&got64, &got51);
            jac_to_xz(&want64, want_jac[lane]);
            if (!compare_xz_projective(&got64, &want64)) {
                printf("gluing handoff top stack mismatch lane=%d zero_idx=%d forced=%d\n",
                       lane,
                       trace.first_zero_idx,
                       trace.first_forced_default_zero_idx);
                return 0;
            }
        }
    }

    {
        theta_gluing_t got_phi;

        unpack_change_matrix_4x(&got_phi, trace.first_N4);
        if (!compare_change_matrix(&got_phi, &phi)) {
            printf("gluing handoff change-of-basis zero_idx=%d forced=%d\n",
                   trace.first_zero_idx,
                   trace.first_forced_default_zero_idx);
        }
    }

    unpack_2x(got_pair, &trace.first_squared_theta);
    to_squared_theta(&want_pair[0], &phi.T1_8);
    to_squared_theta(&want_pair[1], &phi.T2_8);
    if (!compare_theta_pair_projective("gluing handoff first squared theta", got_pair, want_pair)) {
        printf("gluing handoff first squared zero_idx=%d forced=%d\n",
               trace.first_zero_idx,
               trace.first_forced_default_zero_idx);
        return 0;
    }
#endif

    ref_stack_len = len_list - 1;
    if (handoff.generic_stack_len != ref_stack_len) {
        printf("gluing handoff stack_len mismatch got=%zu want=%zu\n",
               handoff.generic_stack_len,
               ref_stack_len);
        return 0;
    }
    if (handoff.strategy_index != index) {
        printf("gluing handoff strategy_index mismatch got=%d want=%d\n",
               handoff.strategy_index,
               index);
        return 0;
    }
    for (size_t i = 0; i < ref_stack_len; i++) {
        if (handoff.level[i] != (uint16_t)level[i]) {
            printf("gluing handoff level mismatch slot=%zu got=%u want=%d\n",
                   i,
                   (unsigned)handoff.level[i],
                   level[i]);
            return 0;
        }
    }

#if POKE_TEST_LEVEL == 1
    unpack_2x(got_pair, &trace.current_null);
#else
    unpack_2x(got_pair, &handoff.current_null);
#endif
    if (!compare_theta_point_projective("gluing handoff current_null",
                                        &got_pair[0],
                                        &phi.codomain,
                                        0)) {
        return 0;
    }

    codomain.null_point = got_pair[0];
    codomain.precomputation = 0;
    theta_precomputation(&codomain);
    make_unscaled_precomp(&want_null, &want_dual, &codomain);
    packed_precomp.c = handoff.current_null_products;
    unpack_2x(got_null, &packed_precomp);
    packed_precomp.c = handoff.current_dual_products;
    unpack_2x(got_dual, &packed_precomp);
    for (int point = 0; point < 2; point++) {
        char label[96];

        snprintf(label, sizeof(label), "gluing handoff theta_precomp point=%d", point);
        if (!compare_precomp(label, &got_null[point], &got_dual[point], &want_null, &want_dual)) {
            return 0;
        }
    }

#if POKE_TEST_LEVEL == 1
    unpack_2x(got_pair, &trace.gluing_I);
#else
    unpack_2x(got_pair, &handoff.gluing_I);
#endif
    want_pair[0] = phi.precomputation;
    want_pair[1] = phi.precomputation;
    if (!compare_theta_pair_projective("gluing handoff gluing_I", got_pair, want_pair)) {
        return 0;
    }

    for (int batch = 0; batch < HD_OPT_CHAIN_FIXED_SLOTS; batch++) {
        char label[96];

        gluing_eval_point_special_case(&want_pair[0], &fixture->eval_input[2 * batch], &phi);
        gluing_eval_point_special_case(&want_pair[1], &fixture->eval_input[2 * batch + 1], &phi);
        fixed[2 * batch] = want_pair[0];
        fixed[2 * batch + 1] = want_pair[1];
        unpack_2x(got_pair, &handoff.slots[batch]);
        snprintf(label, sizeof(label), "gluing handoff special slot=%d", batch);
        if (!compare_theta_pair_projective(label, got_pair, want_pair)) {
            return 0;
        }
    }

    for (size_t slot = 0; slot < ref_stack_len; slot++) {
        char label[96];

        gluing_eval_basis(&want_pair[0], &want_pair[1], &points1[slot], &points2[slot], &E12, &phi);
        Q1[slot] = want_pair[0];
        Q2[slot] = want_pair[1];
        unpack_2x(got_pair, &handoff.slots[HD_OPT_CHAIN_FIXED_SLOTS + slot]);
        snprintf(label, sizeof(label), "gluing handoff stack slot=%zu", slot);
        if (!compare_theta_pair_projective(label, got_pair, want_pair)) {
            return 0;
        }
    }

    {
#if POKE_TEST_LEVEL == 1
        theta_point_2x51_t current_null = trace.current_null;
#else
        theta_point_2x51_t current_null = handoff.current_null;
#endif
        vfp2_t current_dual_products = handoff.current_dual_products;
        vfp2_t current_null_products = handoff.current_null_products;
        size_t opt_stack = handoff.generic_stack_len;
        size_t scalar_stack = ref_stack_len;
        int opt_index = handoff.strategy_index;
        int scalar_index = index;

        for (int round = 0; round < n - 1; round++) {
            int opt_len_count = 0;
            int scalar_len_count = 0;
            const int target = n - round - 2;
            const int bool1 = 0;
            const int bool2 = (round < n - 2);

            for (size_t slot = 0; slot < opt_stack; slot++) {
                opt_len_count += handoff.level[slot];
            }
            while (opt_len_count != target) {
                if (opt_index >= n + 10 || opt_stack >= HD_OPT_CHAIN_MAX_STACK) {
                    printf("generic trace opt stack growth out of range round=%d stack=%zu index=%d\n",
                           round,
                           opt_stack,
                           opt_index);
                    return 0;
                }
                const int d = strategy[opt_index];
                if (d <= 0 || opt_len_count + d > target) {
                    printf("generic trace opt strategy invalid round=%d index=%d d=%d len=%d target=%d\n",
                           round,
                           opt_index,
                           d,
                           opt_len_count,
                           target);
                    return 0;
                }
                handoff.slots[HD_OPT_CHAIN_FIXED_SLOTS + opt_stack] =
                    handoff.slots[HD_OPT_CHAIN_FIXED_SLOTS + opt_stack - 1];
                for (int j = 0; j < d; j++) {
                    theta_dbl_2x(&handoff.slots[HD_OPT_CHAIN_FIXED_SLOTS + opt_stack],
                                 &handoff.slots[HD_OPT_CHAIN_FIXED_SLOTS + opt_stack],
                                 &current_dual_products,
                                 &current_null_products);
                }
                handoff.level[opt_stack] = (uint16_t)d;
                opt_len_count += d;
                opt_index++;
                opt_stack++;
            }

            for (size_t slot = 0; slot < scalar_stack; slot++) {
                scalar_len_count += level[slot];
            }
            while (scalar_len_count != target) {
                if (scalar_index >= n + 10 || scalar_stack >= HD_OPT_CHAIN_MAX_STACK) {
                    printf("generic trace scalar stack growth out of range round=%d stack=%zu index=%d\n",
                           round,
                           scalar_stack,
                           scalar_index);
                    return 0;
                }
                const int d = strategy[scalar_index];
                if (d <= 0 || scalar_len_count + d > target) {
                    printf("generic trace scalar strategy invalid round=%d index=%d d=%d len=%d target=%d\n",
                           round,
                           scalar_index,
                           d,
                           scalar_len_count,
                           target);
                    return 0;
                }
                double_iter(&Q1[scalar_stack], &codomain, &Q1[scalar_stack - 1], d);
                double_iter(&Q2[scalar_stack], &codomain, &Q2[scalar_stack - 1], d);
                level[scalar_stack] = d;
                scalar_len_count += d;
                scalar_index++;
                scalar_stack++;
            }

            if (opt_stack != scalar_stack || opt_index != scalar_index) {
                printf("generic trace stack metadata mismatch round=%d opt_stack=%zu scalar_stack=%zu opt_index=%d scalar_index=%d\n",
                       round,
                       opt_stack,
                       scalar_stack,
                       opt_index,
                       scalar_index);
                return 0;
            }
            if (opt_stack == 0) {
                printf("generic trace empty kernel stack before round=%d\n", round);
                return 0;
            }

            unpack_2x(got_pair, &handoff.slots[HD_OPT_CHAIN_FIXED_SLOTS + opt_stack - 1]);
            want_pair[0] = Q1[scalar_stack - 1];
            want_pair[1] = Q2[scalar_stack - 1];
            {
                char label[96];
                snprintf(label, sizeof(label), "generic trace kernel round=%d", round);
                if (!compare_theta_pair_projective(label, got_pair, want_pair)) {
                    return 0;
                }
            }

#ifdef HD_FAIR_LEVEL
            if (fair_generic_active && (round == 0 || round == (n - 1) / 2 || !bool2 ||
                !fair_generic_counts_seen[HD_OPT_CHAIN_FIXED_SLOTS + opt_stack - 1])) {
                fair_generic_counts_seen[HD_OPT_CHAIN_FIXED_SLOTS + opt_stack - 1] = 1;
                if (!fair_generic_state(&codomain, &Q1[scalar_stack - 1], &Q2[scalar_stack - 1],
                                        &handoff.slots[HD_OPT_CHAIN_FIXED_SLOTS + opt_stack - 1],
                                        &current_dual_products, handoff.slots,
                                        2 * (HD_OPT_CHAIN_FIXED_SLOTS + opt_stack - 1), bool2, round)) return 0;
            }
#endif
            theta_isogeny_comput(&step, &codomain, &Q1[scalar_stack - 1], &Q2[scalar_stack - 1], bool1, bool2);
#if POKE_TEST_LEVEL == 5
            generic_codomain_8torsion1x4x2x1w(&BI,
                                                 &handoff.slots[HD_OPT_CHAIN_FIXED_SLOTS + opt_stack - 1],
                                                 &current_dual_products,
                                                 bool1,
                                                 bool2,
                                                 0,
                                                 0);
#else
            theta_codomain_8torsion_1x8x1x1w(&BI,
                                             &handoff.slots[HD_OPT_CHAIN_FIXED_SLOTS + opt_stack - 1],
                                             &current_dual_products,
                                             bool1,
                                             bool2);
#endif
            unpack_2x(got_pair, &BI);
            want_pair[0] = step.codomain.null_point;
            want_pair[1] = step.precomputation;
            {
                char label[96];
                snprintf(label, sizeof(label), "generic trace codomain round=%d", round);
                if (!compare_theta_pair_projective(label, got_pair, want_pair)) {
                    return 0;
                }
            }

            codomain = step.codomain;
            opt_stack--;
            scalar_stack--;
            test_chain_broadcast_eval_I_2x51(&I2, &BI);
            if (bool2) {
                generic_eval_hp(handoff.slots, 2 * (HD_OPT_CHAIN_FIXED_SLOTS + opt_stack), &I2);
            } else {
                generic_eval_hp_no_h(handoff.slots, 2 * (HD_OPT_CHAIN_FIXED_SLOTS + opt_stack), &I2);
            }

            for (int point = 0; point < CHAIN_EVAL_POINTS; point++) {
                theta_isogeny_eval(&fixed[point], &step, &fixed[point]);
            }
            for (size_t slot = 0; slot < scalar_stack; slot++) {
                theta_isogeny_eval(&Q1[slot], &step, &Q1[slot]);
                theta_isogeny_eval(&Q2[slot], &step, &Q2[slot]);
            }

            for (int batch = 0; batch < HD_OPT_CHAIN_FIXED_SLOTS; batch++) {
                char label[96];

                want_pair[0] = fixed[2 * batch];
                want_pair[1] = fixed[2 * batch + 1];
                unpack_2x(got_pair, &handoff.slots[batch]);
                snprintf(label, sizeof(label), "generic trace fixed round=%d slot=%d", round, batch);
                if (!compare_theta_pair_projective(label, got_pair, want_pair)) {
                    return 0;
                }
            }
            for (size_t slot = 0; slot < scalar_stack; slot++) {
                char label[96];

                want_pair[0] = Q1[slot];
                want_pair[1] = Q2[slot];
                unpack_2x(got_pair, &handoff.slots[HD_OPT_CHAIN_FIXED_SLOTS + slot]);
                snprintf(label, sizeof(label), "generic trace stack round=%d slot=%zu", round, slot);
                if (!compare_theta_pair_projective(label, got_pair, want_pair)) {
                    return 0;
                }
            }

            test_chain_keep_high_half_2x51(&current_null, &BI);
            if (round + 1 < n - 1) {
                test_chain_precomp_from_high_null_2x51(&current_dual_products,
                                                       &current_null_products,
                                                       &current_null);
            }
        }

#ifdef HD_FAIR_LEVEL
        if (split_capture_active) {
            split_capture_null = current_null;
            for (int i = 0; i < 3; i++) split_capture_slots[i] = handoff.slots[i];
            split_capture_seen = 1;
        }
#endif
        {
            int split_i = -1;
            int split_j = -1;
            if (!get_index_splitting_1x(&split_i, &split_j, &current_null)) {
                printf("generic trace matched projectively, but final opt splitting index is missing\n");
                return 0;
            }
#if POKE_TEST_LEVEL == 1
            if (!fair_generic_active
#ifdef HD_FAIR_LEVEL
                && !split_capture_active
#endif
            ) printf("generic trace final opt splitting i=%d j=%d\n", split_i, split_j);
#endif
        }
    }

    return 1;
}

static int
check_theta_chain_full_fixture_strategy(const hd_chain_fixture_t *fixture,
                                        const int *strategy,
                                        const char *label)
{
    theta_chain_t ref_chain;
    theta_couple_point_t got[CHAIN_EVAL_POINTS], want[CHAIN_EVAL_POINTS];
    vfp2_t got_mont[HD_OPT_CHAIN_FIXED_SLOTS];
    ec_point_51t got_curve51[2], got_point1_51[CHAIN_EVAL_POINTS], got_point2_51[CHAIN_EVAL_POINTS];
    fp8_t product_curve51;
    int ok;

    if (!run_ref_chain(&ref_chain, fixture)) {
        printf("reference theta_chain_comput_strategy failed\n");
        return 0;
    }
    eval_ref_chain(want, &ref_chain, fixture);

    ok = theta_chain_compute1x(got_mont,
                               &product_curve51,
                               &fixture->kernel_X,
                               &fixture->kernel_Z,
                               &fixture->A24,
                               &fixture->C24,
                               &fixture->A_lift,
                               &fixture->xP,
                               &fixture->yP,
                               fixture->eval51,
                               POWER_OF_2 - 2,
                               strategy);
    if (!ok) {
        printf("%s returned failure\n", label);
        free_theta_chain(&ref_chain);
        return 0;
    }

    theta_chain_writeback_ec_point_51(got_curve51,
                                      got_point1_51,
                                      got_point2_51,
                                      &product_curve51,
                                      got_mont);
    if (!compare_curve_to_product_curve51(label,
                                          got_curve51,
                                          &ref_chain.codomain)) {
        free_theta_chain(&ref_chain);
        return 0;
    }

    for (int point = 0; point < CHAIN_EVAL_POINTS; point++) {
        montgomery51_to_couple(&got[point], &got_point1_51[point], &got_point2_51[point]);
    }
    ok = compare_montgomery_products(label,
                                     got,
                                     want,
                                     CHAIN_EVAL_POINTS);
    free_theta_chain(&ref_chain);
    return ok;
}

static int
check_theta_chain_full_fixture(const hd_chain_fixture_t *fixture)
{
    return check_theta_chain_full_fixture_strategy(fixture,
                                                  strategies[2],
                                                  "theta_chain_compute1x strategies[2] full fixture") &&
           check_theta_chain_full_fixture_strategy(fixture,
                                                  stragey22,
                                                  "theta_chain_compute1x stragey22 full fixture");
}

#if defined(HD_DEBUG_CONTRACT_TEST)
#ifndef NDEBUG
static int debug_fault;
#endif

void __real_generic_codomain_8torsion1x4x2x1w(theta_point_2x51_t *, const theta_point_2x51_t *,
                                            const vfp2_t *, int, int, theta_point_2x51_t *, fp8_t *);

void
__wrap_generic_codomain_8torsion1x4x2x1w(theta_point_2x51_t *out, const theta_point_2x51_t *T,
                                       const vfp2_t *dual, int bool1, int bool2,
                                       theta_point_2x51_t *I2, fp8_t *A4)
{
    __real_generic_codomain_8torsion1x4x2x1w(out, T, dual, bool1, bool2, I2, A4);
#ifndef NDEBUG
    if (debug_fault == 2 && I2 != NULL) {
        // A zero x component breaks P.x == P.y after applying the inverse frame.
        for (int i = 0; i < FP51_LIMBS; i++) {
            I2->c.re.limb[i] = VMBLEND(0x88, I2->c.re.limb[i], VZERO);
            I2->c.im.limb[i] = VMBLEND(0x88, I2->c.im.limb[i], VZERO);
        }
    } else if (debug_fault == 3 && A4 != NULL) {
        // The hand-checked product null (1:2:3:6) satisfies a*d=b*c.
        theta_point_t product;
        make_splitting_case(&product, 1, 2, 3, 6);
        pack_1x4(A4, &product);
    }
    debug_fault = 0;
#endif
}

#ifndef NDEBUG
static int
check_theta_chain_debug_contracts(const hd_chain_fixture_t *fixture)
{
    const char *stage[] = { "", "gluing-order", "generic-isotropic", "early-splitting" };
    int ok = 1;

    for (int fault = 1; fault <= 3; fault++) {
        int pipefd[2], status;
        if (pipe(pipefd) != 0) {
            return 0;
        }
        fflush(NULL);
        pid_t child = fork();
        if (child == 0) {
            const struct rlimit no_core = { 0, 0 };
            setrlimit(RLIMIT_CORE, &no_core);
            close(pipefd[0]);
            dup2(pipefd[1], STDERR_FILENO);
            close(pipefd[1]);
            fp8_t xP = fixture->xP, yP = fixture->yP, product_curve;
            vfp2_t out[HD_OPT_CHAIN_FIXED_SLOTS];
            if (fault == 1) {
                /* DBLW consumes the affine seeds. (0,0) has order two,
                 * so its doubled top point cannot have exact order eight. */
                memset(&xP, 0, sizeof(xP));
                memset(&yP, 0, sizeof(yP));
            }
            debug_fault = fault;
            theta_chain_compute1x(out, &product_curve, &fixture->kernel_X, &fixture->kernel_Z,
                                  &fixture->A24, &fixture->C24, &fixture->A_lift,
                                  &xP, &yP, fixture->eval51,
                                  POWER_OF_2 - 2, strategies[2]);
            _exit(0);
        }
        close(pipefd[1]);
        if (child < 0) {
            close(pipefd[0]);
            return 0;
        }
        char diagnostic[4096];
        size_t used = 0;
        ssize_t n;
        while (used + 1 < sizeof(diagnostic) &&
               (n = read(pipefd[0], diagnostic + used, sizeof(diagnostic) - used - 1)) > 0) {
            used += (size_t)n;
        }
        diagnostic[used] = '\0';
        close(pipefd[0]);
        if (waitpid(child, &status, 0) != child || !WIFSIGNALED(status) ||
            WTERMSIG(status) != SIGABRT || strstr(diagnostic, stage[fault]) == NULL) {
            printf("debug contract %s: expected assertion at the failing stage; got %s\n",
                   stage[fault], diagnostic);
            ok = 0;
        } else {
            printf("debug contract %s: PASS (caught at the failing stage)\n", stage[fault]);
        }
    }
    return ok;
}
#endif
#endif

static int
check_theta_chain_precomputed_affine_prepare(const hd_chain_fixture_t *fixture)
{
    fp8_t kernel_X, kernel_Z, A24, C24, A_lift, xP, yP;
    fp2_vec_t A51[2], C51[2];
    ec_point_51t t1m2_51[2];
    fp2_vec_t A_aff[2];

    fp2_64to51_local(&A51[0], &fixture->E12.E1.A);
    fp2_64to51_local(&A51[1], &fixture->E12.E2.A);
    fp2_64to51_local(&C51[0], &fixture->E12.E1.C);
    fp2_64to51_local(&C51[1], &fixture->E12.E2.C);
    point_64to51(&t1m2_51[0], &fixture->T1m2.P1);
    point_64to51(&t1m2_51[1], &fixture->T1m2.P2);
    if (!theta_chain_prepare_affine_A(A_aff, A51, C51)) {
        printf("affine-A prepare failed\n");
        return 0;
    }

    memset(&kernel_X, 0, sizeof(kernel_X));
    memset(&kernel_Z, 0, sizeof(kernel_Z));
    memset(&A24, 0, sizeof(A24));
    memset(&C24, 0, sizeof(C24));
    memset(&A_lift, 0, sizeof(A_lift));
    memset(&xP, 0, sizeof(xP));
    memset(&yP, 0, sizeof(yP));
    if (!theta_chain_prepare(&kernel_X,
                             &kernel_Z,
                             &A24,
                             &C24,
                             &A_lift,
                             &xP,
                             &yP,
                             0,
                             A_aff,
                             A51,
                             C51,
                             fixture->kernel,
                             t1m2_51)) {
        printf("precomputed affine-A 52-bit prepare failed\n");
        return 0;
    }
    if (memcmp(&kernel_X, &fixture->kernel_X, sizeof(kernel_X)) != 0 ||
        memcmp(&kernel_Z, &fixture->kernel_Z, sizeof(kernel_Z)) != 0 ||
        memcmp(&A24, &fixture->A24, sizeof(A24)) != 0 ||
        memcmp(&C24, &fixture->C24, sizeof(C24)) != 0 ||
        memcmp(&A_lift, &fixture->A_lift, sizeof(A_lift)) != 0 ||
        memcmp(&xP, &fixture->xP, sizeof(xP)) != 0 ||
        memcmp(&yP, &fixture->yP, sizeof(yP)) != 0) {
        printf("precomputed affine-A 52-bit prepare mismatch\n");
        return 0;
    }

    return 1;
}

static uint64_t
bench_ref_chain_strategy(const hd_chain_fixture_t *fixture, int reps)
{
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        theta_chain_t chain;

        if (!run_ref_chain(&chain, fixture)) {
            bench_sink ^= 1;
            continue;
        }
        bench_sink ^= (uint64_t)chain.length;
        free_theta_chain(&chain);
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_ref_chain_six_eval(const hd_chain_fixture_t *fixture, int reps)
{
    theta_chain_t chain;
    int64_t start;

    if (!run_ref_chain(&chain, fixture)) {
        return 0;
    }

    start = cpucycles();
    for (int r = 0; r < reps; r++) {
        theta_couple_point_t out[CHAIN_EVAL_POINTS];

        eval_ref_chain(out, &chain, fixture);
        bench_sink ^= out[0].P1.x.re[0];
        bench_sink ^= out[CHAIN_EVAL_POINTS - 1].P2.x.re[0];
    }
    free_theta_chain(&chain);
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_ref_chain_strategy_six_eval(const hd_chain_fixture_t *fixture, int reps)
{
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        theta_chain_t chain;
        theta_couple_point_t out[CHAIN_EVAL_POINTS];

        if (!run_ref_chain(&chain, fixture)) {
            bench_sink ^= 1;
            continue;
        }
        eval_ref_chain(out, &chain, fixture);
        bench_sink ^= out[0].P1.x.re[0];
        bench_sink ^= out[CHAIN_EVAL_POINTS - 1].P1.x.re[0];
        free_theta_chain(&chain);
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_opt_theta_chain_compute1x_strategy(const hd_chain_fixture_t *fixture,
                                         int reps,
                                         const int *strategy)
{
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        vfp2_t out[HD_OPT_CHAIN_FIXED_SLOTS];
        fp8_t out_curve;
        int ok;

        ok = theta_chain_compute1x(out,
                                   &out_curve,
                                   &fixture->kernel_X,
                                   &fixture->kernel_Z,
                                   &fixture->A24,
                                   &fixture->C24,
                                   &fixture->A_lift,
                                   &fixture->xP,
                                   &fixture->yP,
                                   fixture->eval51,
                                   POWER_OF_2 - 2,
                                   strategy);
        bench_sink ^= (uint64_t)ok;
        if (ok) {
            bench_sink ^= ((uint64_t *)&out_curve.limb[0])[0];
            bench_sink ^= ((uint64_t *)&out[0].re.limb[0])[0];
        }
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_opt_theta_chain_compute1x(const hd_chain_fixture_t *fixture, int reps)
{
    return bench_opt_theta_chain_compute1x_strategy(fixture, reps, strategies[2]);
}

static uint64_t
bench_opt_theta_chain_writeback_ec_point_51(const hd_chain_fixture_t *fixture, int reps)
{
    vfp2_t out[HD_OPT_CHAIN_FIXED_SLOTS];
    fp8_t out_curve;
    int ok;
    int64_t start;

    ok = theta_chain_compute1x(out,
                               &out_curve,
                               &fixture->kernel_X,
                               &fixture->kernel_Z,
                               &fixture->A24,
                               &fixture->C24,
                               &fixture->A_lift,
                               &fixture->xP,
                               &fixture->yP,
                               fixture->eval51,
                               POWER_OF_2 - 2,
                               strategies[2]);
    if (!ok) {
        return 0;
    }

    start = cpucycles();
    for (int r = 0; r < reps; r++) {
        ec_point_51t out_curve51[2], out_point1_51[CHAIN_EVAL_POINTS], out_point2_51[CHAIN_EVAL_POINTS];

        theta_chain_writeback_ec_point_51(out_curve51,
                                          out_point1_51,
                                          out_point2_51,
                                          &out_curve,
                                          out);
        bench_sink ^= out_curve51[0].X.re[0];
        bench_sink ^= out_point1_51[0].X.re[0];
        bench_sink ^= out_point2_51[CHAIN_EVAL_POINTS - 1].X.re[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_opt_theta_chain_compute1x_writeback_strategy(const hd_chain_fixture_t *fixture,
                                                   int reps,
                                                   const int *strategy)
{
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        vfp2_t out[HD_OPT_CHAIN_FIXED_SLOTS];
        ec_point_51t out_curve51[2], out_point1_51[CHAIN_EVAL_POINTS], out_point2_51[CHAIN_EVAL_POINTS];
        fp8_t out_curve;
        int ok;

        ok = theta_chain_compute1x(out,
                                   &out_curve,
                                   &fixture->kernel_X,
                                   &fixture->kernel_Z,
                                   &fixture->A24,
                                   &fixture->C24,
                                   &fixture->A_lift,
                                   &fixture->xP,
                                   &fixture->yP,
                                   fixture->eval51,
                                   POWER_OF_2 - 2,
                                   strategy);
        if (ok) {
            theta_chain_writeback_ec_point_51(out_curve51,
                                              out_point1_51,
                                              out_point2_51,
                                              &out_curve,
                                              out);
            bench_sink ^= out_curve51[0].X.re[0];
            bench_sink ^= out_point1_51[0].X.re[0];
            bench_sink ^= out_point2_51[CHAIN_EVAL_POINTS - 1].X.re[0];
        }
        bench_sink ^= (uint64_t)ok;
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_opt_theta_chain_compute1x_writeback(const hd_chain_fixture_t *fixture, int reps)
{
    return bench_opt_theta_chain_compute1x_writeback_strategy(fixture, reps, strategies[2]);
}

static uint64_t
bench_opt_theta_chain_prepare_compute1x_inputs(const hd_chain_fixture_t *fixture, int reps)
{
    hd_chain_fixture_t work = *fixture;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        int ok = prepare_fixture_theta_chain_inputs(&work);

        bench_sink ^= (uint64_t)ok;
        bench_sink ^= ((uint64_t *)&work.kernel_X.limb[0])[0];
        bench_sink ^= ((uint64_t *)&work.xP.limb[0])[0];
        bench_sink ^= work.eval51[CHAIN_EVAL_POINTS - 1].P2.X.re[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static void
copy_chain_fixed_inputs_51(fp2_vec_t A[2],
                           fp2_vec_t C[2],
                           ec_point_51t kernel[4],
                           ec_point_51t t1m2[2],
                           const hd_chain_fixture_t *fixture);

static uint64_t
bench_opt_theta_chain_prepare51_compute1x(const hd_chain_fixture_t *fixture, int reps)
{
    fp2_vec_t A51[2], C51[2];
    ec_point_51t kernel51[4], t1m2_51[2];
    int64_t start;

    copy_chain_fixed_inputs_51(A51, C51, kernel51, t1m2_51, fixture);
    start = cpucycles();
    for (int r = 0; r < reps; r++) {
        vfp2_t out[HD_OPT_CHAIN_FIXED_SLOTS];
        fp8_t kernel_X, kernel_Z, A24, C24, A_lift, xP, yP, out_curve;
        fp2_vec_t A_aff[2];
        int ok;

        ok = theta_chain_prepare_affine_A(A_aff, A51, C51);
        if (ok) {
            ok = theta_chain_prepare(&kernel_X,
                                     &kernel_Z,
                                     &A24,
                                     &C24,
                                     &A_lift,
                                     &xP,
                                     &yP,
                                     0,
                                     A_aff,
                                     A51,
                                     C51,
                                     kernel51,
                                     t1m2_51);
        }
        if (ok) {
            ok = theta_chain_compute1x(out,
                                       &out_curve,
                                       &kernel_X,
                                       &kernel_Z,
                                       &A24,
                                       &C24,
                                       &A_lift,
                                       &xP,
                                       &yP,
                                       fixture->eval51,
                                       POWER_OF_2 - 2,
                                       strategies[2]);
        }
        bench_sink ^= (uint64_t)ok;
        if (ok) {
            bench_sink ^= ((uint64_t *)&out_curve.limb[0])[0];
            bench_sink ^= ((uint64_t *)&out[0].re.limb[0])[0];
        }
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_opt_theta_chain_kernel_normalized_compute1x_writeback(const hd_chain_fixture_t *fixture,
                                                            int reps)
{
    fp2_vec_t A51[2], C51[2], A_aff[2];
    ec_point_51t kernel51[4], t1m2_51[2];
    int64_t start;

    copy_chain_fixed_inputs_51(A51, C51, kernel51, t1m2_51, fixture);
    if (!theta_chain_prepare_affine_A(A_aff, A51, C51)) {
        return 0;
    }

    start = cpucycles();
    for (int r = 0; r < reps; r++) {
        vfp2_t out[HD_OPT_CHAIN_FIXED_SLOTS];
        ec_point_51t out_curve51[2], out_point1_51[CHAIN_EVAL_POINTS], out_point2_51[CHAIN_EVAL_POINTS];
        fp8_t kernel_X, kernel_Z, A24, C24, A_lift, xP, yP, out_curve;
        int ok;

        ok = theta_chain_prepare(&kernel_X,
                                 &kernel_Z,
                                 &A24,
                                 &C24,
                                 &A_lift,
                                 &xP,
                                 &yP,
                                 0,
                                 A_aff,
                                 A51,
                                 C51,
                                 kernel51,
                                 t1m2_51);
        if (ok) {
            ok = theta_chain_compute1x(out,
                                       &out_curve,
                                       &kernel_X,
                                       &kernel_Z,
                                       &A24,
                                       &C24,
                                       &A_lift,
                                       &xP,
                                       &yP,
                                       fixture->eval51,
                                       POWER_OF_2 - 2,
                                       strategies[2]);
        }
        if (ok) {
            theta_chain_writeback_ec_point_51(out_curve51,
                                              out_point1_51,
                                              out_point2_51,
                                              &out_curve,
                                              out);
            bench_sink ^= out_curve51[0].X.re[0];
            bench_sink ^= out_point1_51[0].X.re[0];
            bench_sink ^= out_point2_51[CHAIN_EVAL_POINTS - 1].X.re[0];
        }
        bench_sink ^= (uint64_t)ok;
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_opt_theta_chain_prepare_compute1x_writeback(const hd_chain_fixture_t *fixture, int reps)
{
    hd_chain_fixture_t work = *fixture;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        vfp2_t out[HD_OPT_CHAIN_FIXED_SLOTS];
        ec_point_51t out_curve51[2], out_point1_51[CHAIN_EVAL_POINTS], out_point2_51[CHAIN_EVAL_POINTS];
        fp8_t out_curve;
        int ok;

        ok = prepare_fixture_theta_chain_inputs(&work);
        if (ok) {
            ok = theta_chain_compute1x(out,
                                       &out_curve,
                                       &work.kernel_X,
                                       &work.kernel_Z,
                                       &work.A24,
                                       &work.C24,
                                       &work.A_lift,
                                       &work.xP,
                                       &work.yP,
                                       work.eval51,
                                       POWER_OF_2 - 2,
                                       strategies[2]);
        }
        if (ok) {
            theta_chain_writeback_ec_point_51(out_curve51,
                                              out_point1_51,
                                              out_point2_51,
                                              &out_curve,
                                              out);
            bench_sink ^= out_curve51[0].X.re[0];
            bench_sink ^= out_point1_51[0].X.re[0];
            bench_sink ^= out_point2_51[CHAIN_EVAL_POINTS - 1].X.re[0];
        }
        bench_sink ^= (uint64_t)ok;
    }
    return (uint64_t)(cpucycles() - start);
}

static void
copy_chain_inverse_inputs_64(fp2_t inv[6], const hd_chain_fixture_t *fixture)
{
    inv[0] = fixture->E12.E1.C;
    inv[1] = fixture->E12.E2.C;
    inv[2] = fixture->T1.P1.z;
    inv[3] = fixture->T1.P2.z;
    inv[4] = fixture->T2.P1.z;
    inv[5] = fixture->T2.P2.z;
}

static void
copy_chain_basis_inverse_inputs_64(fp2_t inv[8], const hd_chain_fixture_t *fixture)
{
    inv[0] = fixture->E12.E1.C;
    inv[1] = fixture->E12.E2.C;
    inv[2] = fixture->T1.P1.z;
    inv[3] = fixture->T1.P2.z;
    inv[4] = fixture->T2.P1.z;
    inv[5] = fixture->T2.P2.z;
    inv[6] = fixture->T1m2.P1.z;
    inv[7] = fixture->T1m2.P2.z;
}

static void
copy_chain_fixed_inputs_51(fp2_vec_t A[2],
                           fp2_vec_t C[2],
                           ec_point_51t kernel[4],
                           ec_point_51t t1m2[2],
                           const hd_chain_fixture_t *fixture)
{
    fp2_64to51_local(&A[0], &fixture->E12.E1.A);
    fp2_64to51_local(&A[1], &fixture->E12.E2.A);
    fp2_64to51_local(&C[0], &fixture->E12.E1.C);
    fp2_64to51_local(&C[1], &fixture->E12.E2.C);
    memcpy(kernel, fixture->kernel, 4 * sizeof(kernel[0]));
    point_64to51(&t1m2[0], &fixture->T1m2.P1);
    point_64to51(&t1m2[1], &fixture->T1m2.P2);
}

static uint64_t
bench_prepare_kernel_eval_64to51(const hd_chain_fixture_t *fixture, int reps)
{
    ec_point_51t kernel[4];
    theta_chain_eval_point_51t eval51[CHAIN_EVAL_POINTS];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        point_64to51(&kernel[0], &fixture->T1.P1);
        point_64to51(&kernel[1], &fixture->T1.P2);
        point_64to51(&kernel[2], &fixture->T2.P1);
        point_64to51(&kernel[3], &fixture->T2.P2);
        for (int point = 0; point < CHAIN_EVAL_POINTS; point++) {
            point_64to51(&eval51[point].P1, &fixture->eval_input[point].P1);
            point_64to51(&eval51[point].P2, &fixture->eval_input[point].P2);
        }
        bench_sink ^= kernel[0].X.re[0];
        bench_sink ^= kernel[3].Z.im[0];
        bench_sink ^= eval51[CHAIN_EVAL_POINTS - 1].P2.X.re[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_prepare_precomputed_points_51(const hd_chain_fixture_t *fixture, int reps)
{
    fp2_vec_t A51[2], C51[2];
    ec_point_51t kernel51[4], t1m2_51[2];
    int64_t start;

    copy_chain_fixed_inputs_51(A51, C51, kernel51, t1m2_51, fixture);
    start = cpucycles();
    for (int r = 0; r < reps; r++) {
        fp8_t kernel_X, kernel_Z, A24, C24, A_lift, xP, yP;
        fp2_vec_t A_aff[2];

        int ok = theta_chain_prepare_affine_A(A_aff, A51, C51);
        if (ok) {
            ok = theta_chain_prepare(&kernel_X,
                                     &kernel_Z,
                                     &A24,
                                     &C24,
                                     &A_lift,
                                     &xP,
                                     &yP,
                                     0,
                                     A_aff,
                                     A51,
                                     C51,
                                     kernel51,
                                     t1m2_51);
        }

        bench_sink ^= (uint64_t)ok;
        bench_sink ^= ((uint64_t *)&kernel_X.limb[0])[0];
        bench_sink ^= ((uint64_t *)&xP.limb[0])[0];
        bench_sink ^= ((uint64_t *)&A24.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_prepare_batch_inv64_only(const hd_chain_fixture_t *fixture, int reps)
{
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        fp2_t inv[6];

        copy_chain_inverse_inputs_64(inv, fixture);
        for (int i = 0; i < 6; i++) {
            bench_sink ^= (uint64_t)fp2_is_zero(&inv[i]);
        }
        fp2_batched_inv(inv, 6);
        bench_sink ^= inv[0].re[0];
        bench_sink ^= inv[5].im[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_prepare_batch_inv8_64_only(const hd_chain_fixture_t *fixture, int reps)
{
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        fp2_t inv[8];

        copy_chain_basis_inverse_inputs_64(inv, fixture);
        for (int i = 0; i < 8; i++) {
            bench_sink ^= (uint64_t)fp2_is_zero(&inv[i]);
        }
        fp2_batched_inv(inv, 8);
        bench_sink ^= inv[0].re[0];
        bench_sink ^= inv[7].im[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_prepare_batch_inv52_only(const hd_chain_fixture_t *fixture, int reps)
{
    fp2_vec_t inv_template[6];
    int64_t start;

    fp2_64to51_local(&inv_template[0], &fixture->E12.E1.C);
    fp2_64to51_local(&inv_template[1], &fixture->E12.E2.C);
    fp2_64to51_local(&inv_template[2], &fixture->T1.P1.z);
    fp2_64to51_local(&inv_template[3], &fixture->T1.P2.z);
    fp2_64to51_local(&inv_template[4], &fixture->T2.P1.z);
    fp2_64to51_local(&inv_template[5], &fixture->T2.P2.z);

    start = cpucycles();
    for (int r = 0; r < reps; r++) {
        fp2_vec_t inv[6];

        memcpy(inv, inv_template, sizeof(inv));
        fp2_t d[6];
        for (int i = 0; i < 6; i++) fp2_51to64(&d[i], &inv[i]);
        fp2_batched_inv(d, 6);
        for (int i = 0; i < 6; i++) fp2_64to51(&inv[i], &d[i]);
        bench_sink ^= inv[0].re[0];
        bench_sink ^= inv[5].im[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_prepare_batch_inv_affine64(const hd_chain_fixture_t *fixture, int reps)
{
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        fp2_t inv[6], A_aff64[2];

        copy_chain_inverse_inputs_64(inv, fixture);
        for (int i = 0; i < 6; i++) {
            bench_sink ^= (uint64_t)fp2_is_zero(&inv[i]);
        }
        fp2_batched_inv(inv, 6);
        fp2_mul(&A_aff64[0], &fixture->E12.E1.A, &inv[0]);
        fp2_mul(&A_aff64[1], &fixture->E12.E2.A, &inv[1]);
        bench_sink ^= A_aff64[0].re[0];
        bench_sink ^= A_aff64[1].im[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static int prepare_chain_recovered_affine64(const hd_chain_fixture_t *fixture,
                                            fp2_t A_aff64[2],
                                            fp2_t x64[4],
                                            fp2_t y64[4]);

static uint64_t
bench_prepare_xy_recover64(const hd_chain_fixture_t *fixture, int reps)
{
    fp2_t inv[6], A_aff64[2];
    const ec_point_t *kernel64[4] = {
        &fixture->T1.P1,
        &fixture->T1.P2,
        &fixture->T2.P1,
        &fixture->T2.P2,
    };
    int64_t start;

    copy_chain_inverse_inputs_64(inv, fixture);
    fp2_batched_inv(inv, 6);
    fp2_mul(&A_aff64[0], &fixture->E12.E1.A, &inv[0]);
    fp2_mul(&A_aff64[1], &fixture->E12.E2.A, &inv[1]);

    start = cpucycles();
    for (int r = 0; r < reps; r++) {
        fp2_t x64[4], y64[4], t64;

        for (int lane = 0; lane < 4; lane++) {
            const int c = lane & 1;

            fp2_mul(&x64[lane], &kernel64[lane]->x, &inv[2 + lane]);
            fp2_sqr(&t64, &x64[lane]);
            fp2_mul(&y64[lane], &t64, &A_aff64[c]);
            fp2_add(&y64[lane], &y64[lane], &x64[lane]);
            fp2_mul(&t64, &t64, &x64[lane]);
            fp2_add(&y64[lane], &y64[lane], &t64);
            fp2_sqrt(&y64[lane]);
        }
        bench_sink ^= x64[0].re[0];
        bench_sink ^= y64[3].im[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_prepare_xy_rhs64_no_sqrt(const hd_chain_fixture_t *fixture, int reps)
{
    fp2_t inv[6], A_aff64[2];
    const ec_point_t *kernel64[4] = {
        &fixture->T1.P1,
        &fixture->T1.P2,
        &fixture->T2.P1,
        &fixture->T2.P2,
    };
    int64_t start;

    copy_chain_inverse_inputs_64(inv, fixture);
    fp2_batched_inv(inv, 6);
    fp2_mul(&A_aff64[0], &fixture->E12.E1.A, &inv[0]);
    fp2_mul(&A_aff64[1], &fixture->E12.E2.A, &inv[1]);

    start = cpucycles();
    for (int r = 0; r < reps; r++) {
        fp2_t x64[4], y64[4], t64;

        for (int lane = 0; lane < 4; lane++) {
            const int c = lane & 1;

            fp2_mul(&x64[lane], &kernel64[lane]->x, &inv[2 + lane]);
            fp2_sqr(&t64, &x64[lane]);
            fp2_mul(&y64[lane], &t64, &A_aff64[c]);
            fp2_add(&y64[lane], &y64[lane], &x64[lane]);
            fp2_mul(&t64, &t64, &x64[lane]);
            fp2_add(&y64[lane], &y64[lane], &t64);
        }
        bench_sink ^= x64[0].re[0];
        bench_sink ^= y64[3].im[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_prepare_sqrt4_64(const hd_chain_fixture_t *fixture, int reps)
{
    fp2_t inv[6], A_aff64[2], x64, y_template[4], t64;
    const ec_point_t *kernel64[4] = {
        &fixture->T1.P1,
        &fixture->T1.P2,
        &fixture->T2.P1,
        &fixture->T2.P2,
    };
    int64_t start;

    copy_chain_inverse_inputs_64(inv, fixture);
    for (int i = 0; i < 6; i++) {
        if (fp2_is_zero(&inv[i])) {
            return 0;
        }
    }
    fp2_batched_inv(inv, 6);
    fp2_mul(&A_aff64[0], &fixture->E12.E1.A, &inv[0]);
    fp2_mul(&A_aff64[1], &fixture->E12.E2.A, &inv[1]);
    for (int lane = 0; lane < 4; lane++) {
        const int c = lane & 1;

        fp2_mul(&x64, &kernel64[lane]->x, &inv[2 + lane]);
        fp2_sqr(&t64, &x64);
        fp2_mul(&y_template[lane], &t64, &A_aff64[c]);
        fp2_add(&y_template[lane], &y_template[lane], &x64);
        fp2_mul(&t64, &t64, &x64);
        fp2_add(&y_template[lane], &y_template[lane], &t64);
    }

    start = cpucycles();
    for (int r = 0; r < reps; r++) {
        fp2_t y64[4];

        for (int lane = 0; lane < 4; lane++) {
            y64[lane] = y_template[lane];
            fp2_sqrt(&y64[lane]);
        }
        bench_sink ^= y64[0].re[0];
        bench_sink ^= y64[3].im[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_prepare_sqrt2_64(const hd_chain_fixture_t *fixture, int reps)
{
    fp2_t inv[8], A_aff64[2], x64, y_template[2], t64;
    const ec_point_t *seed64[2] = {
        &fixture->T1.P1,
        &fixture->T1.P2,
    };
    int64_t start;

    copy_chain_basis_inverse_inputs_64(inv, fixture);
    for (int i = 0; i < 8; i++) {
        if (fp2_is_zero(&inv[i])) {
            return 0;
        }
    }
    fp2_batched_inv(inv, 8);
    fp2_mul(&A_aff64[0], &fixture->E12.E1.A, &inv[0]);
    fp2_mul(&A_aff64[1], &fixture->E12.E2.A, &inv[1]);
    for (int lane = 0; lane < 2; lane++) {
        fp2_mul(&x64, &seed64[lane]->x, &inv[2 + lane]);
        fp2_sqr(&t64, &x64);
        fp2_mul(&y_template[lane], &t64, &A_aff64[lane]);
        fp2_add(&y_template[lane], &y_template[lane], &x64);
        fp2_mul(&t64, &t64, &x64);
        fp2_add(&y_template[lane], &y_template[lane], &t64);
    }

    start = cpucycles();
    for (int r = 0; r < reps; r++) {
        fp2_t y64[2];

        for (int lane = 0; lane < 2; lane++) {
            y64[lane] = y_template[lane];
            fp2_sqrt(&y64[lane]);
        }
        bench_sink ^= y64[0].re[0];
        bench_sink ^= y64[1].im[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_prepare_inv2yp64_only(const hd_chain_fixture_t *fixture, int reps)
{
    fp2_t inv[8], A_aff64[2], x64, y64[2], t64, inv_2yP_template[2];
    const ec_point_t *seed64[2] = {
        &fixture->T1.P1,
        &fixture->T1.P2,
    };
    int64_t start;

    copy_chain_basis_inverse_inputs_64(inv, fixture);
    for (int i = 0; i < 8; i++) {
        if (fp2_is_zero(&inv[i])) {
            return 0;
        }
    }
    fp2_batched_inv(inv, 8);
    fp2_mul(&A_aff64[0], &fixture->E12.E1.A, &inv[0]);
    fp2_mul(&A_aff64[1], &fixture->E12.E2.A, &inv[1]);
    for (int lane = 0; lane < 2; lane++) {
        fp2_mul(&x64, &seed64[lane]->x, &inv[2 + lane]);
        fp2_sqr(&t64, &x64);
        fp2_mul(&y64[lane], &t64, &A_aff64[lane]);
        fp2_add(&y64[lane], &y64[lane], &x64);
        fp2_mul(&t64, &t64, &x64);
        fp2_add(&y64[lane], &y64[lane], &t64);
        fp2_sqrt(&y64[lane]);
        fp2_add(&inv_2yP_template[lane], &y64[lane], &y64[lane]);
    }

    start = cpucycles();
    for (int r = 0; r < reps; r++) {
        fp2_t inv_2yP[2];

        inv_2yP[0] = inv_2yP_template[0];
        inv_2yP[1] = inv_2yP_template[1];
        fp2_batched_inv(inv_2yP, 2);
        bench_sink ^= inv_2yP[0].re[0];
        bench_sink ^= inv_2yP[1].im[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_prepare_recover2_51(const hd_chain_fixture_t *fixture, int reps)
{
    fp2_t inv[8], inv_2yP64[2], A_aff64[2], x64[4], y64[2], xPmQ64[2], t64;
    fp2_vec_t A51[2], x_seed51[2], inv_2yP51[2], xQ51[2], xPmQ51[2];
    fp8_t x_seed2, inv_2yP2, xQ2, xPmQ2, A2;
    const ec_point_t *kernel64[4] = {
        &fixture->T1.P1,
        &fixture->T1.P2,
        &fixture->T2.P1,
        &fixture->T2.P2,
    };
    int64_t start;

    copy_chain_basis_inverse_inputs_64(inv, fixture);
    for (int i = 0; i < 8; i++) {
        if (fp2_is_zero(&inv[i])) {
            return 0;
        }
    }
    fp2_batched_inv(inv, 8);
    fp2_mul(&A_aff64[0], &fixture->E12.E1.A, &inv[0]);
    fp2_mul(&A_aff64[1], &fixture->E12.E2.A, &inv[1]);
    for (int lane = 0; lane < 4; lane++) {
        fp2_mul(&x64[lane], &kernel64[lane]->x, &inv[2 + lane]);
    }
    fp2_mul(&xPmQ64[0], &fixture->T1m2.P1.x, &inv[6]);
    fp2_mul(&xPmQ64[1], &fixture->T1m2.P2.x, &inv[7]);
    for (int lane = 0; lane < 2; lane++) {
        fp2_sqr(&t64, &x64[lane]);
        fp2_mul(&y64[lane], &t64, &A_aff64[lane]);
        fp2_add(&y64[lane], &y64[lane], &x64[lane]);
        fp2_mul(&t64, &t64, &x64[lane]);
        fp2_add(&y64[lane], &y64[lane], &t64);
        fp2_sqrt(&y64[lane]);
        fp2_add(&inv_2yP64[lane], &y64[lane], &y64[lane]);
    }
    fp2_batched_inv(inv_2yP64, 2);
    for (int lane = 0; lane < 2; lane++) {
        fp2_64to51_local(&A51[lane], &A_aff64[lane]);
        fp2_64to51_local(&x_seed51[lane], &x64[lane]);
        fp2_64to51_local(&inv_2yP51[lane], &inv_2yP64[lane]);
        fp2_64to51_local(&xQ51[lane], &x64[2 + lane]);
        fp2_64to51_local(&xPmQ51[lane], &xPmQ64[lane]);
    }
    pack2_fp8_51(&x_seed2, x_seed51);
    pack2_fp8_51(&inv_2yP2, inv_2yP51);
    pack2_fp8_51(&xQ2, xQ51);
    pack2_fp8_51(&xPmQ2, xPmQ51);
    pack2_fp8_51(&A2, A51);

    start = cpucycles();
    for (int r = 0; r < reps; r++) {
        fp8_t yQ2;

        recover_y_from_p_and_pmQ_2x4x1w(&yQ2, &x_seed2, &inv_2yP2, &xQ2, &xPmQ2, &A2);
        bench_sink ^= ((uint64_t *)&yQ2.limb[0])[0];
        bench_sink ^= ((uint64_t *)&yQ2.limb[FP51_LIMBS - 1])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static int
prepare_chain_recovered_affine64(const hd_chain_fixture_t *fixture,
                                 fp2_t A_aff64[2],
                                 fp2_t x64[4],
                                 fp2_t y64[4])
{
    fp2_t inv[6], t64;
    const ec_point_t *kernel64[4] = {
        &fixture->T1.P1,
        &fixture->T1.P2,
        &fixture->T2.P1,
        &fixture->T2.P2,
    };

    copy_chain_inverse_inputs_64(inv, fixture);
    for (int i = 0; i < 6; i++) {
        if (fp2_is_zero(&inv[i])) {
            return 0;
        }
    }
    fp2_batched_inv(inv, 6);
    fp2_mul(&A_aff64[0], &fixture->E12.E1.A, &inv[0]);
    fp2_mul(&A_aff64[1], &fixture->E12.E2.A, &inv[1]);

    for (int lane = 0; lane < 4; lane++) {
        const int c = lane & 1;

        fp2_mul(&x64[lane], &kernel64[lane]->x, &inv[2 + lane]);
        fp2_sqr(&t64, &x64[lane]);
        fp2_mul(&y64[lane], &t64, &A_aff64[c]);
        fp2_add(&y64[lane], &y64[lane], &x64[lane]);
        fp2_mul(&t64, &t64, &x64[lane]);
        fp2_add(&y64[lane], &y64[lane], &t64);
        fp2_sqrt(&y64[lane]);
    }
    return 1;
}

static uint64_t
bench_prepare_output51_pack(const hd_chain_fixture_t *fixture, int reps)
{
    fp2_t A_aff64[2], x64[4], y64[4], c2, a24_64, c24_64;
    int64_t start;

    if (!prepare_chain_recovered_affine64(fixture, A_aff64, x64, y64)) {
        return 0;
    }

    start = cpucycles();
    for (int r = 0; r < reps; r++) {
        fp2_vec_t A_aff51[2], xP51[4], yP51[4], a24[4], c24[4], kernel_X[4], kernel_Z[4], A_lift[4];
        fp8_t kernel_X8, kernel_Z8, A_lift8, xP8, yP8, A248, C248;

        fp2_64to51_local(&A_aff51[0], &A_aff64[0]);
        fp2_64to51_local(&A_aff51[1], &A_aff64[1]);
        for (int lane = 0; lane < 4; lane++) {
            fp2_64to51_local(&xP51[lane], &x64[lane]);
            fp2_64to51_local(&yP51[lane], &y64[lane]);
            kernel_X[lane] = fixture->kernel[lane].X;
            kernel_Z[lane] = fixture->kernel[lane].Z;
            A_lift[lane] = A_aff51[lane & 1];
        }
        pack4_fp8_51(&kernel_X8, kernel_X);
        pack4_fp8_51(&kernel_Z8, kernel_Z);
        pack4_fp8_51(&A_lift8, A_lift);
        pack4_fp8_51(&xP8, xP51);
        pack4_fp8_51(&yP8, yP51);

        fp2_add(&c2, &fixture->E12.E1.C, &fixture->E12.E1.C);
        fp2_add(&a24_64, &fixture->E12.E1.A, &c2);
        fp2_add(&c24_64, &c2, &c2);
        fp2_64to51_local(&a24[0], &a24_64);
        fp2_64to51_local(&c24[0], &c24_64);
        a24[2] = a24[0];
        c24[2] = c24[0];

        fp2_add(&c2, &fixture->E12.E2.C, &fixture->E12.E2.C);
        fp2_add(&a24_64, &fixture->E12.E2.A, &c2);
        fp2_add(&c24_64, &c2, &c2);
        fp2_64to51_local(&a24[1], &a24_64);
        fp2_64to51_local(&c24[1], &c24_64);
        a24[3] = a24[1];
        c24[3] = c24[1];
        pack4_fp8_51(&A248, a24);
        pack4_fp8_51(&C248, c24);

        bench_sink ^= ((uint64_t *)&kernel_X8.limb[0])[0];
        bench_sink ^= ((uint64_t *)&xP8.limb[0])[0];
        bench_sink ^= ((uint64_t *)&A248.limb[0])[0];
        bench_sink ^= ((uint64_t *)&C248.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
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
#if POKE_TEST_LEVEL == 1
check_get_index_splitting_1x(const theta_point_2x51_t *A51,
                             const theta_point_t *A,
                             int expected_zero_count)
#else
check_get_index_splitting_1x(const theta_point_2x51_t *A51, const theta_point_t *A)
#endif
{
    vfp2_t C0, C1;
    fp2_t got[10], want[10];
    fp2_vec_t got51;
    const int c0_ch[8] = { 7, 6, 5, 4, 3, 2, 1, 0 };
    const int c1_ch[2] = { 7, 6 };
#if POKE_TEST_LEVEL == 1
    /* Public mask order differs from the packed arithmetic candidate order. */
    static const int mask_to_candidate[10] = { 0, 4, 6, 8, 1, 7, 2, 5, 3, 9 };
    const uint32_t zero_mask = get_index_splitting_zero_mask_1x(A51);
    int zero_count = 0;
#endif

    get_index_splitting_candidates_1x(&C0, &C1, A51);
    splitting_scalar_candidates(want, A);

    for (int i = 0; i < 8; i++) {
        get_channel_8x1w(got51.re, &C0.re, c0_ch[i]);
        get_channel_8x1w(got51.im, &C0.im, c0_ch[i]);
        fp2_51to64_local(&got[i], &got51);
    }
    for (int i = 0; i < 2; i++) {
        get_channel_8x1w(got51.re, &C1.re, c1_ch[i]);
        get_channel_8x1w(got51.im, &C1.im, c1_ch[i]);
        fp2_51to64_local(&got[8 + i], &got51);
    }

    for (int i = 0; i < 10; i++) {
        if (!fp2_is_equal(&got[i], &want[i])) {
            printf("get_index_splitting_1x candidate mismatch index=%d\n", i);
            return 0;
        }
#if POKE_TEST_LEVEL == 1
        if (((zero_mask >> i) & 1u) != (unsigned)(fp2_is_zero(&want[mask_to_candidate[i]]) != 0)) {
            fprintf(stderr, "splitting zero mask bit mismatch index=%d\n", i);
            return 0;
        }
        zero_count += fp2_is_zero(&got[i]) != 0;
    }
    if (zero_count != expected_zero_count) {
        printf("get_index_splitting_1x zero candidate count mismatch got=%d want=%d\n",
               zero_count,
               expected_zero_count);
        return 0;
    }
    if ((int)__builtin_popcount(zero_mask) != expected_zero_count) {
        printf("get_index_splitting_1x zero mask count mismatch mask=0x%03x want=%d\n",
               zero_mask,
               expected_zero_count);
        return 0;
#endif
    }
    return 1;
}
#if POKE_TEST_LEVEL == 1
#elif POKE_TEST_LEVEL == 5

#ifndef NDEBUG
static void
set_splittingdection_nonzero(theta_point_2x51_t *HS)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        HS->c.re.limb[i] = VSET1(ONE_51[i]);
        HS->c.im.limb[i] = VSET1(ONE_51[i]);
    }
}

static int
check_splittingdection(void)
{
    static const int checked_lanes[6] = { 7, 6, 3, 2, 1, 0 };
    static const int excluded_lanes[2] = { 5, 4 };
    theta_point_2x51_t HS;

    set_splittingdection_nonzero(&HS);
    if (splittingdection(&HS)) {
        printf("splittingdection rejected nonzero coordinates\n");
        return 0;
    }
    for (int test = 0; test < 6; test++) {
        const __mmask8 lane_mask = (__mmask8)(1u << checked_lanes[test]);

        set_splittingdection_nonzero(&HS);
        for (int i = 0; i < FP51_LIMBS; i++) {
            HS.c.re.limb[i] = VMBLEND(lane_mask, HS.c.re.limb[i], VZERO);
            HS.c.im.limb[i] = VMBLEND(lane_mask, HS.c.im.limb[i], VZERO);
        }
        if (!splittingdection(&HS)) {
            printf("splittingdection missed checked lane=%d\n", checked_lanes[test]);
            return 0;
        }
    }
    for (int test = 0; test < 2; test++) {
        const __mmask8 lane_mask = (__mmask8)(1u << excluded_lanes[test]);

        set_splittingdection_nonzero(&HS);
        for (int i = 0; i < FP51_LIMBS; i++) {
            HS.c.re.limb[i] = VMBLEND(lane_mask, HS.c.re.limb[i], VZERO);
            HS.c.im.limb[i] = VMBLEND(lane_mask, HS.c.im.limb[i], VZERO);
        }
        if (splittingdection(&HS)) {
            printf("splittingdection checked excluded lane=%d\n", excluded_lanes[test]);
            return 0;
        }
    }
    for (int multiple = 1; multiple < 4; multiple++) {
        uint64_t zero_mod_p[FP51_LIMBS];
        uint64_t carry = 0;

        for (int i = 0; i < FP51_LIMBS; i++) {
            const unsigned __int128 t =
                (unsigned __int128)P51[i] * (unsigned)multiple + carry;

            zero_mod_p[i] = (uint64_t)t & FP51_MASK;
            carry = (uint64_t)(t >> FP51_RADIX);
        }
        set_splittingdection_nonzero(&HS);
        for (int i = 0; i < FP51_LIMBS; i++) {
            const __m512i zero_lane = VSET1(zero_mod_p[i]);

            HS.c.re.limb[i] = VMBLEND(0x80, HS.c.re.limb[i], zero_lane);
            HS.c.im.limb[i] = VMBLEND(0x80, HS.c.im.limb[i], zero_lane);
        }
        if (!splittingdection(&HS)) {
            printf("splittingdection missed noncanonical zero representative=%d*p\n",
                   multiple);
            return 0;
        }
    }
    return 1;
}
#endif
#else

#ifndef NDEBUG
static void
set_splittingdection_nonzero(theta_point_2x51_t *HS)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        HS->c.re.limb[i] = VSET1(ONE_51[i]);
        HS->c.im.limb[i] = VSET1(ONE_51[i]);
    }
}

static int
check_splittingdection(void)
{
    static const int checked_lanes[6] = { 7, 6, 3, 2, 1, 0 };
    static const int excluded_lanes[2] = { 5, 4 };
    theta_point_2x51_t HS;

    set_splittingdection_nonzero(&HS);
    if (splittingdection(&HS)) {
        printf("splittingdection rejected nonzero coordinates\n");
        return 0;
    }
    for (int test = 0; test < 6; test++) {
        const __mmask8 lane_mask = (__mmask8)(1u << checked_lanes[test]);

        set_splittingdection_nonzero(&HS);
        for (int i = 0; i < FP51_LIMBS; i++) {
            HS.c.re.limb[i] = VMBLEND(lane_mask, HS.c.re.limb[i], VZERO);
            HS.c.im.limb[i] = VMBLEND(lane_mask, HS.c.im.limb[i], VZERO);
        }
        if (!splittingdection(&HS)) {
            printf("splittingdection missed checked lane=%d\n", checked_lanes[test]);
            return 0;
        }
    }
    for (int test = 0; test < 2; test++) {
        const __mmask8 lane_mask = (__mmask8)(1u << excluded_lanes[test]);

        set_splittingdection_nonzero(&HS);
        for (int i = 0; i < FP51_LIMBS; i++) {
            HS.c.re.limb[i] = VMBLEND(lane_mask, HS.c.re.limb[i], VZERO);
            HS.c.im.limb[i] = VMBLEND(lane_mask, HS.c.im.limb[i], VZERO);
        }
        if (splittingdection(&HS)) {
            printf("splittingdection checked excluded lane=%d\n", excluded_lanes[test]);
            return 0;
        }
    }
    for (int multiple = 1; multiple < 8; multiple++) {
        uint64_t zero_mod_p[FP51_LIMBS];
        uint64_t carry = 0;

        for (int i = 0; i < FP51_LIMBS; i++) {
            const unsigned __int128 t =
                (unsigned __int128)P51[i] * (unsigned)multiple + carry;

            zero_mod_p[i] = (uint64_t)t & FP51_MASK;
            carry = (uint64_t)(t >> FP51_RADIX);
        }
        set_splittingdection_nonzero(&HS);
        for (int i = 0; i < FP51_LIMBS; i++) {
            const __m512i zero_lane = VSET1(zero_mod_p[i]);

            HS.c.re.limb[i] = VMBLEND(0x80, HS.c.re.limb[i], zero_lane);
            HS.c.im.limb[i] = VMBLEND(0x80, HS.c.im.limb[i], zero_lane);
        }
        if (!splittingdection(&HS)) {
            printf("splittingdection missed noncanonical zero representative=%d*p\n",
                   multiple);
            return 0;
        }
    }
    return 1;
}
#endif
#endif

static int
check_splitting_matrix_selection_2x51(void)
{
    static const int8_t M[10][16] = {
        {  1,  2,  1,  2,   1, -2, -1,  2,   1,  2, -1, -2,  -1,  2, -1,  2 },
        {  1,  0,  0,  0,   0,  0,  0,  1,   0,  0,  1,  0,   0, -1,  0,  0 },
        {  1,  0,  0,  0,   0,  1,  0,  0,   0,  0,  0,  1,   0,  0, -1,  0 },
        {  1,  0,  0,  0,   0,  1,  0,  0,   0,  0,  1,  0,   0,  0,  0, -1 },
        {  1,  1,  1,  1,   1, -1, -1,  1,   1,  1, -1, -1,  -1,  1, -1,  1 },
        {  1,  0,  0,  0,   0,  1,  0,  0,   0,  0,  0,  1,   0,  0,  1,  0 },
        {  1,  1,  1,  1,   1, -1,  1, -1,   1, -1, -1,  1,  -1, -1,  1,  1 },
        {  1,  1,  1,  1,   1, -1,  1, -1,   1, -1, -1,  1,   1,  1, -1, -1 },
        {  1,  1,  1,  1,   1, -1,  1, -1,   1,  1, -1, -1,  -1,  1,  1, -1 },
        {  1,  0,  0,  0,   0,  1,  0,  0,   0,  0,  1,  0,   0,  0,  0,  1 }
    };
    vfp2_t matrix[4];

    for (int candidate = -1; candidate < 10; candidate++) {
        theta_chain_select_splitting_matrix_2x51(matrix, candidate < 0 ? 0 : 1u << candidate);
        for (int row = 0; row < 4; row++) {
            for (int col = 0; col < 4; col++) {
                fp2_vec_t got[2], expected, positive;
                const int coeff = candidate < 0 ? 0 : M[candidate][4 * row + col];

                get_channel_8x1w(got[0].re, &matrix[row].re, 7 - col);
                get_channel_8x1w(got[0].im, &matrix[row].im, 7 - col);
                get_channel_8x1w(got[1].re, &matrix[row].re, 3 - col);
                get_channel_8x1w(got[1].im, &matrix[row].im, 3 - col);
                positive = (fp2_vec_t){0};
                if (coeff == 1 || coeff == -1) {
                    memcpy(positive.re, ONE_51, sizeof(positive.re));
                } else if (coeff == 2 || coeff == -2) {
                    memcpy(positive.im, ONE_51, sizeof(positive.im));
                }
                if (coeff < 0) {
                    fp2_t a;
                    fp2_51to64(&a, &positive);
                    fp2_neg(&a, &a);
                    fp2_64to51(&expected, &a);
                } else {
                    expected = positive;
                }
                if (!test_fp2_vec_is_equal(&got[0], &expected) ||
                    !test_fp2_vec_is_equal(&got[1], &expected)) {
                    printf("splitting matrix selection mismatch candidate=%d row=%d col=%d\n",
#if POKE_TEST_LEVEL == 1
                           candidate,
                           row,
                           col);
#else
                           candidate, row, col);
#endif
                    return 0;
                }
            }
        }
    }
    return 1;
}
#if POKE_TEST_LEVEL == 1

#ifndef NDEBUG
static void
set_splittingdection_nonzero(theta_point_2x51_t *HS)
{
    for (int i = 0; i < FP51_LIMBS; i++) {
        HS->c.re.limb[i] = VSET1(ONE_51[i]);
        HS->c.im.limb[i] = VSET1(ONE_51[i]);
    }
}

static int
check_splittingdection(void)
{
    static const int checked_lanes[6] = { 7, 6, 3, 2, 1, 0 };
    static const int excluded_lanes[2] = { 5, 4 };
    const uint64_t *zero_representatives[3] = { P51, P51_X2, P51_X4 };
    theta_point_2x51_t HS;

    set_splittingdection_nonzero(&HS);
    if (splittingdection(&HS)) {
        printf("splittingdection rejected nonzero coordinates\n");
        return 0;
    }
    for (int test = 0; test < 6; test++) {
        const __mmask8 lane_mask = (__mmask8)(1u << checked_lanes[test]);

        set_splittingdection_nonzero(&HS);
        for (int i = 0; i < FP51_LIMBS; i++) {
            HS.c.re.limb[i] = VMBLEND(lane_mask, HS.c.re.limb[i], VZERO);
            HS.c.im.limb[i] = VMBLEND(lane_mask, HS.c.im.limb[i], VZERO);
        }
        if (!splittingdection(&HS)) {
            printf("splittingdection missed checked lane=%d\n", checked_lanes[test]);
            return 0;
        }
    }
    for (int test = 0; test < 2; test++) {
        const __mmask8 lane_mask = (__mmask8)(1u << excluded_lanes[test]);

        set_splittingdection_nonzero(&HS);
        for (int i = 0; i < FP51_LIMBS; i++) {
            HS.c.re.limb[i] = VMBLEND(lane_mask, HS.c.re.limb[i], VZERO);
            HS.c.im.limb[i] = VMBLEND(lane_mask, HS.c.im.limb[i], VZERO);
        }
        if (splittingdection(&HS)) {
            printf("splittingdection checked excluded lane=%d\n", excluded_lanes[test]);
            return 0;
        }
    }
    for (int test = 0; test < 3; test++) {
        set_splittingdection_nonzero(&HS);
        for (int i = 0; i < FP51_LIMBS; i++) {
            const __m512i zero_mod_p = VSET1(zero_representatives[test][i]);

            HS.c.re.limb[i] = VMBLEND(0x80, HS.c.re.limb[i], zero_mod_p);
            HS.c.im.limb[i] = VMBLEND(0x80, HS.c.im.limb[i], zero_mod_p);
        }
        if (!splittingdection(&HS)) {
            printf("splittingdection missed noncanonical zero representative=%d*p\n",
                   1 << test);
            return 0;
        }
    }
    return 1;
}
#endif
#endif

static int
check_get_index_splitting_1x_index(const theta_point_2x51_t *A51, const theta_point_t *A)
{
    int want_i = -1, want_j = -1;
    const int want_found = splitting_scalar_first_index(&want_i, &want_j, A);
    theta_point_2x51_t lifted = *A51;
    fp8_t prime;

    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        prime.limb[limb] = VSET1(P51[limb]);
    }
    for (int lift = 0; lift < 2; lift++) {
        int got_i = -1, got_j = -1;
        if (lift) {
            fp_condsub_8x1w(&lifted.c.re, &lifted.c.re, P51);
            fp_condsub_8x1w(&lifted.c.im, &lifted.c.im, P51);
            mp_add8x1w(&lifted.c.re, &lifted.c.re, &prime);
            mp_add8x1w(&lifted.c.im, &lifted.c.im, &prime);
        }
        const int got_found = get_index_splitting_1x(&got_i, &got_j, &lifted);
        if (got_found != want_found ||
            (got_found && (got_i != want_i || got_j != want_j))) {
            printf("get_index_splitting_1x mismatch lift=%d found=%d/%d index=(%d,%d)/(%d,%d)\n",
                   lift, got_found, want_found, got_i, got_j, want_i, want_j);
            return 0;
        }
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
bench_theta_to_product_1x4x2x1w(const fp8_t *A, int reps)
{
    fp8_t out;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        theta_to_product_1x4x2x1w(&out, A);
        bench_sink ^= ((uint64_t *)&out.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_theta_point_to_montgomery_ref(const theta_point_t P[EVAL_POINTS],
                                    const theta_point_t A[EVAL_POINTS],
                                    int reps)
{
    theta_couple_point_t out;
    theta_structure_t S;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        for (int i = 0; i < EVAL_POINTS; i++) {
            memset(&S, 0, sizeof(S));
            S.null_point = A[i];
            theta_point_to_montgomery_point(&out, &P[i], &S);
            bench_sink ^= out.P1.x.re[0];
            bench_sink ^= out.P2.x.re[0];
        }
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_theta_point_to_montgomery_2x(const theta_point_2x51_t P[4],
                                   const theta_point_2x51_t A[4],
                                   int reps)
{
    vfp2_t out[4];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        for (int batch = 0; batch < 4; batch++) {
            theta_product_point_to_montgomery_2x(&out[batch], &P[batch], &A[batch]);
            bench_sink ^= ((uint64_t *)&out[batch].re.limb[0])[0];
        }
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_theta_point_to_montgomery_4x(const vfp2_t P[2][THETA_POINT_4X_WORDS],
                                   const vfp2_t A[2][THETA_POINT_4X_WORDS],
                                   int reps)
{
    vfp2_t out[2][THETA_MONT_4X_WORDS];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        for (int batch = 0; batch < 2; batch++) {
            theta_product_point_to_montgomery_4x(out[batch], P[batch], A[batch]);
            bench_sink ^= ((uint64_t *)&out[batch][THETA_MONT_P1_XZ].re.limb[0])[0];
        }
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_theta_point_to_montgomery_4x2x1w(const fp8_t P[2][THETA_COORDS],
                                       const fp8_t A[2][THETA_COORDS],
                                       int reps)
{
    fp8_t out[2][THETA_MONT_COORDS];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        for (int batch = 0; batch < 2; batch++) {
            theta_product_point_to_montgomery_4x2x1w(out[batch], P[batch], A[batch]);
            bench_sink ^= ((uint64_t *)&out[batch][THETA_MONT_X1].limb[0])[0];
        }
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_theta_point_to_montgomery_8x(const vfp2_t P[THETA_COORDS],
                                   const vfp2_t A[THETA_COORDS],
                                   int reps)
{
    vfp2_t out[THETA_MONT_COORDS];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        theta_product_point_to_montgomery_8x(out, P, A);
        bench_sink ^= ((uint64_t *)&out[THETA_MONT_X1].re.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_get_index_splitting_ref_mask(const theta_point_t *A, int reps)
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
        uint32_t mask = 0;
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
            mask |= (uint32_t)(fp2_is_zero(&U_cst) != 0) << i;
        }
        bench_sink ^= mask;
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_get_index_splitting_1x(const theta_point_2x51_t *A, int reps)
{
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        bench_sink ^= get_index_splitting_zero_mask_1x(A);
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_precomp_1x8x1x1w(const theta_point_2x51_t *A, int reps)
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
bench_precomp_1x4x2x1w(const fp8_t *A, int reps)
{
    fp8_t null_products, dual_products;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        theta_precomp_1x4x2x1w(&null_products, &dual_products, A);
        bench_sink ^= ((uint64_t *)&null_products.limb[0])[0];
        bench_sink ^= ((uint64_t *)&dual_products.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_precomp_1x4x2x1w_3m1s(const fp8_t *A, int reps)
{
    fp8_t null_products, dual_products;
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
bench_codomain_1x8x1x1w(const theta_point_2x51_t *T,
                        const vfp2_t *domain_dual_products,
                        int bool1,
                        int bool2,
                        int reps)
{
    theta_point_2x51_t out;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        theta_codomain_8torsion_1x8x1x1w(&out, T, domain_dual_products, bool1, bool2);
        bench_sink ^= ((uint64_t *)&out.c.re.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_codomain_1x4x2x1w_3m4(const theta_point_2x51_t *T,
                            const vfp2_t *domain_dual_products,
                            int bool1,
                            int bool2,
                            int reps)
{
    theta_point_2x51_t out;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        generic_codomain_8torsion1x4x2x1w(&out, T, domain_dual_products, bool1, bool2, 0, 0);
        bench_sink ^= ((uint64_t *)&out.c.re.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_2x(const theta_point_2x51_t P[4], const theta_point_2x51_t I[4], int reps)
{
    theta_point_2x51_t out[4];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        for (int batch = 0; batch < 4; batch++) {
            generic_eval_2x(&out[batch], &P[batch], &I[batch]);
            bench_sink ^= ((uint64_t *)&out[batch].c.re.limb[0])[0];
        }
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_dbl_2x(const theta_point_2x51_t P[2],
             const vfp2_t dual_products[2],
             const vfp2_t null_products[2],
             int reps)
{
    theta_point_2x51_t out;
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        theta_dbl_2x(&out, &P[0], &dual_products[0], &null_products[0]);
        theta_dbl_2x(&out, &P[1], &dual_products[1], &null_products[1]);
        bench_sink ^= ((uint64_t *)&out.c.re.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_4x(const vfp2_t P[2][THETA_POINT_4X_WORDS],
         const vfp2_t I[2][THETA_POINT_4X_WORDS],
         int reps)
{
    vfp2_t out[2][THETA_POINT_4X_WORDS];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        for (int batch = 0; batch < 2; batch++) {
            generic_eval_4x(out[batch], P[batch], I[batch]);
            bench_sink ^= ((uint64_t *)&out[batch][THETA_4X_XY].re.limb[0])[0];
        }
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_8x(const vfp2_t P[THETA_COORDS], const vfp2_t I[THETA_COORDS], int reps)
{
    vfp2_t out[THETA_COORDS];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        generic_eval_8x(out, P, I);
        bench_sink ^= ((uint64_t *)&out[THETA_COORD_X].re.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_4x_from_2x_slots(const theta_point_2x51_t P[4], const theta_point_2x51_t I[4], int reps)
{
    theta_point_2x51_t out[4];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        for (int batch = 0; batch < 2; batch++) {
            theta_generic_eval_4x_from_2x_slots(&out[2 * batch], &P[2 * batch], &I[2 * batch]);
            bench_sink ^= ((uint64_t *)&out[2 * batch].c.re.limb[0])[0];
        }
    }
    return (uint64_t)(cpucycles() - start);
}

static uint64_t
bench_8x_from_2x_slots(const theta_point_2x51_t P[4], const theta_point_2x51_t I[4], int reps)
{
    theta_point_2x51_t out[4];
    int64_t start = cpucycles();

    for (int r = 0; r < reps; r++) {
        theta_generic_eval_8x_from_2x_slots(out, P, I);
        bench_sink ^= ((uint64_t *)&out[0].c.re.limb[0])[0];
    }
    return (uint64_t)(cpucycles() - start);
}

#ifdef HD_TEST_BENCH
int
hd_generic_bench(hd_bench_case_t which, int reps, int chain_reps)
#else
int
hd_generic_correctness(void)
#endif
{
#ifndef HD_TEST_BENCH
    const int reps = 1;
    int chain_reps = 1;
#endif
    theta_point_t P[EVAL_POINTS], I[EVAL_POINTS], ref[EVAL_POINTS], got[EVAL_POINTS];
    theta_couple_point_t mont_ref[EVAL_POINTS], mont_got[EVAL_POINTS];
    theta_point_t dbl_ref[4];
    theta_structure_t A[4];
    hd_chain_fixture_t chain_fixture;
    theta_point_2x51_t P2[4], I2[4], O2[4], O2_4wrap[4], O2_8wrap[4];
    vfp2_t M2[4];
    vfp2_t A2_dual[2], A2_null[2];
    vfp2_t P4[2][THETA_POINT_4X_WORDS], I4[2][THETA_POINT_4X_WORDS], O4[2][THETA_POINT_4X_WORDS];
    vfp2_t M4[2][THETA_MONT_4X_WORDS];
    fp8_t P4d[2][THETA_COORDS], I4d[2][THETA_COORDS];
    fp8_t M4d[2][THETA_MONT_COORDS];
    vfp2_t P8[THETA_COORDS], I8[THETA_COORDS], O8[THETA_COORDS];
    vfp2_t M8[THETA_MONT_COORDS];
    theta_point_2x51_t N1;
    theta_point_2x51_t T8, D8, C8;
    vfp2_t pre8;
    fp8_t N4, null4, dual4, null4_3m1s, dual4_3m1s;
    theta_point_t want_null, want_dual, got_null, got_dual;
    theta_point_t T[2], D, codomain_ref[2], codomain_got[2];
    theta_isogeny_t phi;

    if (chain_reps <= 0) {
        chain_reps = 1;
    }

    make_inputs(P, I);
    make_dbl_structures(A);
    scalar_eval(ref, P, I);
    scalar_theta_point_to_montgomery(mont_ref, P, I);
    scalar_dbl(dbl_ref, A, P);
    make_scaled_precomp(&want_null, &want_dual, &A[0]);
    T[0] = P[0];
    T[1] = P[1];
    make_domain_dual(&D, &A[0]);
    pack_2x(&T8, T);
    pack_1x8(&D8, &D);

#ifndef HD_TEST_BENCH
#if POKE_TEST_LEVEL == 3 || POKE_TEST_LEVEL == 5
    if (!check_splitting_matrix_selection_2x51()) {
        return 1;
    }
#endif
#ifndef NDEBUG
    if (!check_splittingdection()) {
        return 1;
    }
#endif
#if POKE_TEST_LEVEL == 1
    if (!check_splitting_matrix_selection_2x51()) {
        return 1;
    }
    pack_1x8(&N1, &A[0].null_point);
    if (!check_get_index_splitting_1x(&N1, &A[0].null_point, 0)) {
#else
    pack_1x8(&N1, &A[0].null_point);
    if (get_index_splitting_zero_mask_1x(&N1) != 0) {
        printf("ordinary theta null unexpectedly has a zero candidate mask\n");
        return 1;
    }
#ifndef NDEBUG
    theta_point_2x51_t multiple_zero_candidates = {0};
    if (get_index_splitting_is_unique_1x(&multiple_zero_candidates)) {
        printf("multiple splitting candidates unexpectedly accepted as unique\n");
        return 1;
    }
    if (get_index_splitting_is_unique_1x(&N1)) {
        printf("ordinary theta null unexpectedly has a unique splitting candidate\n");
        return 1;
    }
#endif
    if (!check_get_index_splitting_1x(&N1, &A[0].null_point)) {
#endif
        return 1;
    }
    if (!check_get_index_splitting_1x_index(&N1, &A[0].null_point)) {
        return 1;
    }

    theta_point_t split_case;
    theta_point_2x51_t split_case51;
    make_splitting_case(&split_case, 1, 2, 3, -6);
    pack_1x8(&split_case51, &split_case);
#if POKE_TEST_LEVEL == 1
    if (!check_get_index_splitting_1x(&split_case51, &split_case, 1) ||
        !check_get_index_splitting_1x_index(&split_case51, &split_case)) {
#else
    if (__builtin_popcount(get_index_splitting_zero_mask_1x(&split_case51)) != 1) {
        printf("negative splitting case does not have a one-hot zero mask\n");
        return 1;
    }
#ifndef NDEBUG
    if (!get_index_splitting_is_unique_1x(&split_case51)) {
        printf("negative splitting case does not have a unique candidate\n");
        return 1;
    }
#endif
    if (!check_get_index_splitting_1x_index(&split_case51, &split_case)) {
#endif
        return 1;
    }
    make_splitting_case(&split_case, 1, 2, 3, 6);
    pack_1x8(&split_case51, &split_case);
#if POKE_TEST_LEVEL == 1
    if (!check_get_index_splitting_1x(&split_case51, &split_case, 1) ||
        !check_get_index_splitting_1x_index(&split_case51, &split_case)) {
#else
    if (__builtin_popcount(get_index_splitting_zero_mask_1x(&split_case51)) != 1) {
        printf("positive splitting case does not have a one-hot zero mask\n");
        return 1;
    }
#ifndef NDEBUG
    if (!get_index_splitting_is_unique_1x(&split_case51)) {
        printf("positive splitting case does not have a unique candidate\n");
        return 1;
    }
#endif
    if (!check_get_index_splitting_1x_index(&split_case51, &split_case)) {
#endif
        return 1;
    }

    theta_precomp_1x8x1x1w(&pre8, &N1);
    unpack_precomp_1x8(&got_null, &got_dual, &pre8);
    if (!compare_precomp("theta_precomp_1x8x1x1w", &got_null, &got_dual, &want_null, &want_dual)) {
        return 1;
    }

    pack_1x4(&N4, &A[0].null_point);
    theta_precomp_1x4x2x1w(&null4, &dual4, &N4);
    if (!check_fp8_51_lt2p_local("theta_precomp_1x4x2x1w null", &null4) ||
        !check_fp8_51_lt2p_local("theta_precomp_1x4x2x1w dual", &dual4)) {
        return 1;
    }
    unpack_1x4(&got_null, &null4);
    unpack_1x4(&got_dual, &dual4);
    if (!compare_precomp("theta_precomp_1x4x2x1w", &got_null, &got_dual, &want_null, &want_dual)) {
        return 1;
    }

    /* Zero and its p/2p/3p representatives exercise the closed 8p negation endpoint. */
    {
        theta_point_t zero = {0};
        if (!check_theta_to_product_1x4x2x1w(&zero)) {
            return 0;
        }
    }
    if (!check_theta_to_product_1x4x2x1w(&A[0].null_point)) {
        return 1;
    }
    if (!check_theta_to_product_1x4x2x1w(&split_case)) {
        return 1;
    }
    if (!check_theta_chain_writeback_ec_point_51(P, &split_case)) {
        return 1;
    }
    for (int fixture_id = 0; fixture_id < CHAIN_FULL_FIXTURE_CASES; fixture_id++) {
        if (!make_opt_chain_fixture(&chain_fixture)) {
            printf("theta_chain full fixture setup failed case=%d\n", fixture_id);
            return 1;
        }
#if POKE_TEST_LEVEL == 1 || POKE_TEST_LEVEL == 3
        if (!check_theta_chain_gluing_handoff(&chain_fixture)) {
            printf("theta_chain gluing handoff failed case=%d\n", fixture_id);
            return 1;
        }
#endif
#if defined(HD_DEBUG_CONTRACT_TEST) && !defined(NDEBUG)
        if (fixture_id == 0 && !check_theta_chain_debug_contracts(&chain_fixture)) {
            return 1;
        }
#endif
#if POKE_TEST_LEVEL == 5
        if (!check_theta_chain_gluing_handoff(&chain_fixture)) {
            printf("theta_chain gluing handoff failed case=%d\n", fixture_id);
            return 1;
        }
#endif
        if (!check_theta_chain_full_fixture(&chain_fixture)) {
            printf("theta_chain full fixture failed case=%d\n", fixture_id);
            return 1;
        }
        if (!check_theta_chain_precomputed_affine_prepare(&chain_fixture)) {
            printf("theta_chain precomputed affine prepare failed case=%d\n", fixture_id);
            return 1;
        }
    }

    for (int batch = 0; batch < 4; batch++) {
        pack_2x(&P2[batch], &P[2 * batch]);
        pack_2x(&I2[batch], &I[2 * batch]);
        theta_product_point_to_montgomery_2x(&M2[batch], &P2[batch], &I2[batch]);
        unpack_montgomery_2x(&mont_got[2 * batch], &M2[batch]);
    }
    if (!compare_montgomery_products("theta_product_point_to_montgomery_2x", mont_got, mont_ref, EVAL_POINTS)) {
        return 1;
    }

    for (int batch = 0; batch < 2; batch++) {
        pack_4x(P4[batch], &P[4 * batch]);
        pack_4x(I4[batch], &I[4 * batch]);
        theta_product_point_to_montgomery_4x(M4[batch], P4[batch], I4[batch]);
        unpack_montgomery_4x(&mont_got[4 * batch], M4[batch]);
    }
    if (!compare_montgomery_products("theta_product_point_to_montgomery_4x", mont_got, mont_ref, EVAL_POINTS)) {
        return 1;
    }

    for (int batch = 0; batch < 2; batch++) {
        pack_4x2x1w(P4d[batch], &P[4 * batch]);
        pack_4x2x1w(I4d[batch], &I[4 * batch]);
        theta_product_point_to_montgomery_4x2x1w(M4d[batch], P4d[batch], I4d[batch]);
        for (int coord = 0; coord < THETA_MONT_COORDS; coord++) {
            if (!check_fp8_51_lt2p_local("theta_product_point_to_montgomery_4x2x1w", &M4d[batch][coord])) {
                return 1;
            }
        }
        unpack_montgomery_4x2x1w(&mont_got[4 * batch], M4d[batch]);
    }
    if (!compare_montgomery_products("theta_product_point_to_montgomery_4x2x1w", mont_got, mont_ref, EVAL_POINTS)) {
        return 1;
    }

    for (int batch = 0; batch < 2; batch++) {
        pack_4x2x1w(P4d[batch], &P[4 * batch]);
        pack_4x2x1w(I4d[batch], &I[4 * batch]);
        theta_product_point_to_montgomery_4x2x1w_lazy(M4d[batch], P4d[batch], I4d[batch]);
        for (int coord = 0; coord < THETA_MONT_COORDS; coord++) {
            if (!check_fp8_51_lt4p_local("theta_product_point_to_montgomery_4x2x1w_lazy", &M4d[batch][coord])) {
                return 1;
            }
        }
        unpack_montgomery_4x2x1w(&mont_got[4 * batch], M4d[batch]);
    }
    if (!compare_montgomery_products("theta_product_point_to_montgomery_4x2x1w_lazy", mont_got, mont_ref, EVAL_POINTS)) {
        return 1;
    }

    pack_8x(P8, P);
    pack_8x(I8, I);
    theta_product_point_to_montgomery_8x(M8, P8, I8);
    unpack_montgomery_8x(mont_got, M8);
    if (!compare_montgomery_products("theta_product_point_to_montgomery_8x", mont_got, mont_ref, EVAL_POINTS)) {
        return 1;
    }

    theta_precomp_1x4x2x1w_3m1s(&null4_3m1s, &dual4_3m1s, &N4);
    if (!check_fp8_51_lt2p_local("theta_precomp_1x4x2x1w_3m1s null", &null4_3m1s) ||
        !check_fp8_51_lt2p_local("theta_precomp_1x4x2x1w_3m1s dual", &dual4_3m1s)) {
        return 1;
    }
    unpack_1x4(&got_null, &null4_3m1s);
    unpack_1x4(&got_dual, &dual4_3m1s);
    make_unscaled_precomp(&want_null, &want_dual, &A[0]);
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
        generic_codomain_8torsion1x4x2x1w(&C8, &T8, NULL, direct_frames[i][0], direct_frames[i][1], 0, 0);
        unpack_2x(codomain_got, &C8);
        if (!compare_theta("generic_codomain_8torsion1x4x2x1w_direct", codomain_got, codomain_ref, 2)) {
            return 1;
        }
    }
    for (int bool2 = 0; bool2 <= 1; bool2++) {
        theta_isogeny_comput(&phi, &A[0], &T[0], &T[1], 0, bool2);
        theta_codomain_8torsion_1x8x1x1w(&C8, &T8, &D8.c, 0, bool2);
        unpack_2x(codomain_got, &C8);
        codomain_ref[0] = phi.codomain.null_point;
        codomain_ref[1] = phi.precomputation;
        if (!compare_theta("theta_codomain_8torsion_1x8x1x1w_cached", codomain_got, codomain_ref, 2)) {
            return 1;
        }
        generic_codomain_8torsion1x4x2x1w(&C8, &T8, &D8.c, 0, bool2, 0, 0);
        unpack_2x(codomain_got, &C8);
        if (!compare_theta("generic_codomain_8torsion1x4x2x1w_cached", codomain_got, codomain_ref, 2)) {
            return 1;
        }

        // Both input and cache may share the output storage.
        C8 = T8;
        theta_codomain_8torsion_1x8x1x1w(&C8, &C8, &D8.c, 0, bool2);
        unpack_2x(codomain_got, &C8);
        if (!compare_theta("codomain_cached_alias_T", codomain_got, codomain_ref, 2)) {
            return 1;
        }
        C8 = D8;
        theta_codomain_8torsion_1x8x1x1w(&C8, &T8, &C8.c, 0, bool2);
        unpack_2x(codomain_got, &C8);
        if (!compare_theta("codomain_cached_alias_D", codomain_got, codomain_ref, 2)) {
            return 1;
        }
        if (!bool2 &&
            (!check_fp8_51_lt2p_local("codomain_cached re", &C8.c.re) ||
             !check_fp8_51_lt2p_local("codomain_cached im", &C8.c.im))) {
            return 1;
        }
        // Equivalent cache representatives in [p,2p), with carried limbs.
        fp8_t pvec;
        C8 = D8;
        fp_condsub_8x1w(&C8.c.re, &C8.c.re, P51);
        fp_condsub_8x1w(&C8.c.im, &C8.c.im, P51);
        for (int limb = 0; limb < FP51_LIMBS; limb++) {
            pvec.limb[limb] = VSET1(P51[limb]);
        }
        mp_add8x1w(&C8.c.re, &C8.c.re, &pvec);
        mp_add8x1w(&C8.c.im, &C8.c.im, &pvec);
        theta_codomain_8torsion_1x8x1x1w(&C8, &T8, &C8.c, 0, bool2);
        unpack_2x(codomain_got, &C8);
        if (!compare_theta("codomain_cached_lazy_D", codomain_got, codomain_ref, 2)) {
            return 1;
        }
        if (!bool2 &&
            (!check_fp8_51_lt2p_local("codomain_cached_lazy re", &C8.c.re) ||
             !check_fp8_51_lt2p_local("codomain_cached_lazy im", &C8.c.im))) {
            return 1;
        }
        // Only cache lanes 7..4 are meaningful; change the unused half.
        C8 = D8;
        for (int limb = 0; limb < FP51_LIMBS; limb++) {
            C8.c.re.limb[limb] = VMBLEND(0x0f, C8.c.re.limb[limb], T8.c.re.limb[limb]);
            C8.c.im.limb[limb] = VMBLEND(0x0f, C8.c.im.limb[limb], T8.c.im.limb[limb]);
        }
        theta_codomain_8torsion_1x8x1x1w(&C8, &T8, &C8.c, 0, bool2);
        unpack_2x(codomain_got, &C8);
        if (!compare_theta("codomain_cached_unused_lanes", codomain_got, codomain_ref, 2)) {
            return 1;
        }
    }

    for (int batch = 0; batch < 4; batch++) {
        pack_2x(&P2[batch], &P[2 * batch]);
        pack_2x(&I2[batch], &I[2 * batch]);
        generic_eval_2x(&O2[batch], &P2[batch], &I2[batch]);
        unpack_2x(&got[2 * batch], &O2[batch]);
    }
    if (!compare_theta("2x", got, ref, EVAL_POINTS)) {
        return 1;
    }

    for (int batch = 0; batch < 2; batch++) {
        theta_generic_eval_4x_from_2x_slots(&O2_4wrap[2 * batch], &P2[2 * batch], &I2[2 * batch]);
        unpack_2x(&got[4 * batch], &O2_4wrap[2 * batch]);
        unpack_2x(&got[4 * batch + 2], &O2_4wrap[2 * batch + 1]);
    }
    if (!compare_theta("4x_from_2x_slots", got, ref, EVAL_POINTS)) {
        return 1;
    }

    theta_generic_eval_8x_from_2x_slots(O2_8wrap, P2, I2);
    for (int batch = 0; batch < 4; batch++) {
        unpack_2x(&got[2 * batch], &O2_8wrap[batch]);
    }
    if (!compare_theta("8x_from_2x_slots", got, ref, EVAL_POINTS)) {
        return 1;
    }
    if (!check_generic_eval_hp_policy()) {
        return 1;
    }

    pack_dbl_precomp_2x(&A2_dual[0], &A2_null[0], &A[0]);
    pack_dbl_precomp_2x(&A2_dual[1], &A2_null[1], &A[2]);
    theta_dbl_2x(&O2[0], &P2[0], &A2_dual[0], &A2_null[0]);
    theta_dbl_2x(&O2[1], &P2[1], &A2_dual[1], &A2_null[1]);
    unpack_2x(&got[0], &O2[0]);
    unpack_2x(&got[2], &O2[1]);
    if (!compare_theta("theta_dbl_2x", got, dbl_ref, 4)) {
        return 1;
    }

    for (int batch = 0; batch < 2; batch++) {
        pack_4x(P4[batch], &P[4 * batch]);
        pack_4x(I4[batch], &I[4 * batch]);
        generic_eval_4x(O4[batch], P4[batch], I4[batch]);
        unpack_4x(&got[4 * batch], O4[batch]);
    }
    if (!compare_theta("4x", got, ref, EVAL_POINTS)) {
        return 1;
    }

    pack_8x(P8, P);
    pack_8x(I8, I);
    generic_eval_8x(O8, P8, I8);
    unpack_8x(got, O8);
    if (!compare_theta("8x", got, ref, EVAL_POINTS)) {
        return 1;
    }

#else
    pack_1x8(&N1, &A[0].null_point);
    pack_1x4(&N4, &A[0].null_point);
    for (int batch = 0; batch < 4; batch++) {
        pack_2x(&P2[batch], &P[2 * batch]);
        pack_2x(&I2[batch], &I[2 * batch]);
    }
    for (int batch = 0; batch < 2; batch++) {
        pack_4x(P4[batch], &P[4 * batch]);
        pack_4x(I4[batch], &I[4 * batch]);
        pack_4x2x1w(P4d[batch], &P[4 * batch]);
        pack_4x2x1w(I4d[batch], &I[4 * batch]);
    }
    pack_8x(P8, P);
    pack_8x(I8, I);
    pack_dbl_precomp_2x(&A2_dual[0], &A2_null[0], &A[0]);
    pack_dbl_precomp_2x(&A2_dual[1], &A2_null[1], &A[2]);
    if (!make_opt_chain_fixture(&chain_fixture)) {
        fprintf(stderr, "theta-chain benchmark fixture setup failed\n");
        return 1;
    }
#endif

#ifndef HD_TEST_BENCH
    return 0;
#else
    if (which == HD_BENCH_THETA_CHAIN_CORE) {
        const uint64_t cycles = bench_opt_theta_chain_compute1x(&chain_fixture, chain_reps);
#if POKE_TEST_LEVEL == 1
        const double average = (double)cycles / (double)chain_reps;

        printf("hd theta-chain-core avg %s: vector_compute1x=%.2f chain_reps=%d sink=%" PRIu64 "\n",
               BENCH_UNITS,
               average,
               chain_reps,
               bench_sink);
#else
        printf("hd theta-chain-core avg %s: vector_compute1x=%.2f chain_reps=%d sink=%" PRIu64 "\n",
               BENCH_UNITS, (double)cycles / (double)chain_reps, chain_reps, bench_sink);
#endif
        return 0;
    }
    if (which == HD_BENCH_THETA_CHAIN_SAME_INPUT) {
        uint64_t ref_runs[chain_reps], vector_runs[chain_reps];
        uint64_t ref_cycles = 0, vector_cycles = 0;

        for (int r = -BENCH_WARMUP; r < chain_reps; r++) {
            uint64_t ref, vector;
            /* Alternate order within a process, including the warm-up calls. */
            if (r & 1) {
                vector = bench_opt_theta_chain_prepare_compute1x_writeback(&chain_fixture, 1);
                ref = bench_ref_chain_strategy_six_eval(&chain_fixture, 1);
            } else {
                ref = bench_ref_chain_strategy_six_eval(&chain_fixture, 1);
                vector = bench_opt_theta_chain_prepare_compute1x_writeback(&chain_fixture, 1);
            }
            if (r >= 0) {
                ref_runs[r] = ref; vector_runs[r] = vector;
                ref_cycles += ref; vector_cycles += vector;
            }
        }
        bench_samples("theta_ref", ref_runs, chain_reps, 1);
        bench_samples("theta_vector", vector_runs, chain_reps, 1);
        const double ref_average = (double)ref_cycles / (double)chain_reps;
        const double vector_average = (double)vector_cycles / (double)chain_reps;
        printf("hd theta-chain-same-input avg %s: ref_strategy_6eval=%.2f vector_prepare_compute_writeback=%.2f speedup=%.2fx chain_reps=%d sink=%" PRIu64 "\n",
               BENCH_UNITS, ref_average, vector_average, ref_average / vector_average,
               chain_reps, bench_sink);
        return 0;
    }
    if (which != HD_BENCH_GENERIC) {
        return 2;
    }

    uint64_t scalar_cycles = bench_scalar(P, I, reps);
    uint64_t scalar_dbl_cycles = bench_scalar_dbl(A, P, reps);
    uint64_t two_cycles = bench_2x(P2, I2, reps);
    uint64_t four_cycles = bench_4x(P4, I4, reps);
    uint64_t eight_cycles = bench_8x(P8, I8, reps);
    uint64_t four_from_2x_cycles = bench_4x_from_2x_slots(P2, I2, reps);
    uint64_t eight_from_2x_cycles = bench_8x_from_2x_slots(P2, I2, reps);
    uint64_t dbl_two_cycles = bench_dbl_2x(P2, A2_dual, A2_null, reps);
    const int precomp_reps = reps * 256;
    uint64_t precomp_scalar_cycles = bench_precomp_scalar(&A[0], precomp_reps);
    const int splitting_reps = reps * 256;
    uint64_t splitting_ref_cycles = bench_get_index_splitting_ref_mask(&A[0].null_point, splitting_reps);
    uint64_t splitting_1x_cycles = bench_get_index_splitting_1x(&N1, splitting_reps);
    uint64_t precomp_1x8_cycles = bench_precomp_1x8x1x1w(&N1, precomp_reps);
    uint64_t precomp_1x4_cycles = bench_precomp_1x4x2x1w(&N4, precomp_reps);
    uint64_t precomp_1x4_3m1s_cycles = bench_precomp_1x4x2x1w_3m1s(&N4, precomp_reps);
    uint64_t theta_to_product_ref_cycles = bench_theta_to_product_ref(&A[0], precomp_reps);
    uint64_t theta_to_product_1x4_cycles = bench_theta_to_product_1x4x2x1w(&N4, precomp_reps);
    uint64_t theta_mont_ref_cycles = bench_theta_point_to_montgomery_ref(P, I, reps);
    uint64_t theta_mont_2x_cycles = bench_theta_point_to_montgomery_2x(P2, I2, reps);
    uint64_t theta_mont_4x_cycles = bench_theta_point_to_montgomery_4x(P4, I4, reps);
    uint64_t theta_mont_4x2x1w_cycles = bench_theta_point_to_montgomery_4x2x1w(P4d, I4d, reps);
    uint64_t theta_mont_8x_cycles = bench_theta_point_to_montgomery_8x(P8, I8, reps);
    const int codomain_reps = reps * 256;
    theta_structure_t A_direct = A[0];
    A_direct.precomputation = 0;
    uint64_t codomain_scalar_direct_cycles =
        bench_codomain_scalar(&A_direct, T, 0, 1, codomain_reps);
    uint64_t codomain_1x8_direct_cycles =
        bench_codomain_1x8x1x1w(&T8, NULL, 0, 1, codomain_reps);
    uint64_t codomain_1x4_3m4_direct_cycles =
        bench_codomain_1x4x2x1w_3m4(&T8, NULL, 0, 1, codomain_reps);
    bench_codomain_scalar(&A[0], T, 0, 1, 1000);
    bench_codomain_1x8x1x1w(&T8, &D8.c, 0, 1, 1000);
    bench_codomain_1x4x2x1w_3m4(&T8, &D8.c, 0, 1, 1000);
    uint64_t codomain_scalar_cached_cycles =
        bench_codomain_scalar(&A[0], T, 0, 1, codomain_reps);
    uint64_t codomain_1x8_cached_cycles =
        bench_codomain_1x8x1x1w(&T8, &D8.c, 0, 1, codomain_reps);
    uint64_t codomain_1x4_3m4_cached_cycles =
        bench_codomain_1x4x2x1w_3m4(&T8, &D8.c, 0, 1, codomain_reps);
    uint64_t ref_chain_strategy_cycles =
        bench_ref_chain_strategy(&chain_fixture, chain_reps);
    uint64_t ref_chain_six_eval_cycles =
        bench_ref_chain_six_eval(&chain_fixture, chain_reps);
    uint64_t ref_chain_strategy_six_eval_cycles =
        bench_ref_chain_strategy_six_eval(&chain_fixture, chain_reps);
    uint64_t opt_chain_compute_cycles = bench_opt_theta_chain_compute1x(&chain_fixture, chain_reps);
    uint64_t opt_chain_stragey22_compute_cycles =
        bench_opt_theta_chain_compute1x_strategy(&chain_fixture, chain_reps, stragey22);
    uint64_t opt_chain_writeback_cycles =
        bench_opt_theta_chain_writeback_ec_point_51(&chain_fixture, chain_reps);
    uint64_t opt_chain_cycles = bench_opt_theta_chain_compute1x_writeback(&chain_fixture, chain_reps);
    uint64_t opt_chain_stragey22_cycles =
        bench_opt_theta_chain_compute1x_writeback_strategy(&chain_fixture, chain_reps, stragey22);
    uint64_t opt_chain_prepare_input_cycles =
        bench_opt_theta_chain_prepare_compute1x_inputs(&chain_fixture, chain_reps);
    uint64_t opt_chain_prepare51_compute_cycles =
        bench_opt_theta_chain_prepare51_compute1x(&chain_fixture, chain_reps);
    uint64_t opt_chain_kernel_normalized_cycles =
        bench_opt_theta_chain_kernel_normalized_compute1x_writeback(&chain_fixture, chain_reps);
    uint64_t opt_chain_prepare_cycles =
        bench_opt_theta_chain_prepare_compute1x_writeback(&chain_fixture, chain_reps);
    double ref_chain_strategy_avg = (double)ref_chain_strategy_cycles / (double)chain_reps;
    double ref_chain_six_eval_avg = (double)ref_chain_six_eval_cycles / (double)chain_reps;
    double ref_chain_strategy_six_eval_avg = (double)ref_chain_strategy_six_eval_cycles / (double)chain_reps;
    double opt_chain_compute_avg = (double)opt_chain_compute_cycles / (double)chain_reps;
    double opt_chain_stragey22_compute_avg =
        (double)opt_chain_stragey22_compute_cycles / (double)chain_reps;
    double opt_chain_writeback_avg = (double)opt_chain_writeback_cycles / (double)chain_reps;
    double opt_chain_avg = (double)opt_chain_cycles / (double)chain_reps;
    double opt_chain_stragey22_avg = (double)opt_chain_stragey22_cycles / (double)chain_reps;
    double opt_chain_prepare_input_avg = (double)opt_chain_prepare_input_cycles / (double)chain_reps;
    double opt_chain_prepare51_compute_avg =
        (double)opt_chain_prepare51_compute_cycles / (double)chain_reps;
    double opt_chain_kernel_normalized_avg =
        (double)opt_chain_kernel_normalized_cycles / (double)chain_reps;
    double opt_chain_prepare_avg = (double)opt_chain_prepare_cycles / (double)chain_reps;
    double opt_chain_stage_sum_avg =
        opt_chain_prepare_input_avg + opt_chain_compute_avg + opt_chain_writeback_avg;
    double opt_chain_stage_vs_measured_delta_pct =
        100.0 * (opt_chain_stage_sum_avg - opt_chain_prepare_avg) / opt_chain_prepare_avg;
    const int prepare_breakdown_reps = reps;
    uint64_t prep_full_cycles =
        bench_opt_theta_chain_prepare_compute1x_inputs(&chain_fixture, prepare_breakdown_reps);
    uint64_t prep_kernel_eval_64to51_cycles =
        bench_prepare_kernel_eval_64to51(&chain_fixture, prepare_breakdown_reps);
    uint64_t prep_precomputed_points_cycles =
        bench_prepare_precomputed_points_51(&chain_fixture, prepare_breakdown_reps);
    uint64_t prep_batch_inv64_cycles =
        bench_prepare_batch_inv64_only(&chain_fixture, prepare_breakdown_reps);
    uint64_t prep_batch_inv8_64_cycles =
        bench_prepare_batch_inv8_64_only(&chain_fixture, prepare_breakdown_reps);
    uint64_t prep_batch_inv52_cycles =
        bench_prepare_batch_inv52_only(&chain_fixture, prepare_breakdown_reps);
    uint64_t prep_batch_inv_affine64_cycles =
        bench_prepare_batch_inv_affine64(&chain_fixture, prepare_breakdown_reps);
    uint64_t prep_xy_recover64_cycles =
        bench_prepare_xy_recover64(&chain_fixture, prepare_breakdown_reps);
    uint64_t prep_xy_rhs64_no_sqrt_cycles =
        bench_prepare_xy_rhs64_no_sqrt(&chain_fixture, prepare_breakdown_reps);
    uint64_t prep_sqrt4_64_cycles =
        bench_prepare_sqrt4_64(&chain_fixture, prepare_breakdown_reps);
    uint64_t prep_sqrt2_64_cycles =
        bench_prepare_sqrt2_64(&chain_fixture, prepare_breakdown_reps);
    uint64_t prep_inv2yp64_cycles =
        bench_prepare_inv2yp64_only(&chain_fixture, prepare_breakdown_reps);
    uint64_t prep_recover2_51_cycles =
        bench_prepare_recover2_51(&chain_fixture, prepare_breakdown_reps);
    uint64_t prep_output51_pack_cycles =
        bench_prepare_output51_pack(&chain_fixture, prepare_breakdown_reps);
    double prep_full_avg = (double)prep_full_cycles / (double)prepare_breakdown_reps;
    double prep_kernel_eval_64to51_avg =
        (double)prep_kernel_eval_64to51_cycles / (double)prepare_breakdown_reps;
    double prep_precomputed_points_avg =
        (double)prep_precomputed_points_cycles / (double)prepare_breakdown_reps;
    double prep_batch_inv64_avg = (double)prep_batch_inv64_cycles / (double)prepare_breakdown_reps;
    double prep_batch_inv8_64_avg = (double)prep_batch_inv8_64_cycles / (double)prepare_breakdown_reps;
    double prep_batch_inv52_avg = (double)prep_batch_inv52_cycles / (double)prepare_breakdown_reps;
    double prep_batch_inv_affine64_avg =
        (double)prep_batch_inv_affine64_cycles / (double)prepare_breakdown_reps;
    double prep_xy_recover64_avg = (double)prep_xy_recover64_cycles / (double)prepare_breakdown_reps;
    double prep_xy_rhs64_no_sqrt_avg =
        (double)prep_xy_rhs64_no_sqrt_cycles / (double)prepare_breakdown_reps;
    double prep_sqrt4_64_avg = (double)prep_sqrt4_64_cycles / (double)prepare_breakdown_reps;
    double prep_sqrt2_64_avg = (double)prep_sqrt2_64_cycles / (double)prepare_breakdown_reps;
    double prep_inv2yp64_avg = (double)prep_inv2yp64_cycles / (double)prepare_breakdown_reps;
    double prep_recover2_51_avg = (double)prep_recover2_51_cycles / (double)prepare_breakdown_reps;
    double prep_output51_pack_avg =
        (double)prep_output51_pack_cycles / (double)prepare_breakdown_reps;

    double eval_scalar_point = (double)scalar_cycles / (double)(EVAL_POINTS * reps);
    double eval_2x_batch = (double)two_cycles / (double)(4 * reps);
    double eval_2x_point = (double)two_cycles / (double)(EVAL_POINTS * reps);
    double eval_4x_batch = (double)four_cycles / (double)(2 * reps);
    double eval_4x_point = (double)four_cycles / (double)(EVAL_POINTS * reps);
    double eval_8x_batch = (double)eight_cycles / (double)reps;
    double eval_8x_point = (double)eight_cycles / (double)(EVAL_POINTS * reps);
    double eval_2x_slots8 = (double)two_cycles / (double)reps;
    double eval_4x_from_2x_slots8 = (double)four_from_2x_cycles / (double)reps;
    double eval_4x_from_2x_point = (double)four_from_2x_cycles / (double)(EVAL_POINTS * reps);
    double eval_8x_from_2x_slots8 = (double)eight_from_2x_cycles / (double)reps;
    double eval_8x_from_2x_point = (double)eight_from_2x_cycles / (double)(EVAL_POINTS * reps);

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
    printf("hd generic_eval_slots avg %s: direct_2x_8points=%.2f direct_2x_point=%.2f from2x_4x_8points=%.2f from2x_4x_point=%.2f from2x_8x_8points=%.2f from2x_8x_point=%.2f speedup_4x_vs_direct_2x=%.2fx speedup_8x_vs_direct_2x=%.2fx reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           eval_2x_slots8,
           eval_2x_point,
           eval_4x_from_2x_slots8,
           eval_4x_from_2x_point,
           eval_8x_from_2x_slots8,
           eval_8x_from_2x_point,
           eval_2x_point / eval_4x_from_2x_point,
           eval_2x_point / eval_8x_from_2x_point,
           reps,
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
    printf("hd theta_point_to_montgomery avg %s: ref_scalar_point=%.2f mont_2x_batch=%.2f mont_2x_point=%.2f mont_4x_batch=%.2f mont_4x_point=%.2f mont_4x2x1w_batch=%.2f mont_4x2x1w_point=%.2f mont_8x_batch=%.2f mont_8x_point=%.2f speedup_2x=%.2fx speedup_4x=%.2fx speedup_4x2x1w=%.2fx speedup_8x=%.2fx reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           (double)theta_mont_ref_cycles / (double)(EVAL_POINTS * reps),
           (double)theta_mont_2x_cycles / (double)(4 * reps),
           (double)theta_mont_2x_cycles / (double)(EVAL_POINTS * reps),
           (double)theta_mont_4x_cycles / (double)(2 * reps),
           (double)theta_mont_4x_cycles / (double)(EVAL_POINTS * reps),
           (double)theta_mont_4x2x1w_cycles / (double)(2 * reps),
           (double)theta_mont_4x2x1w_cycles / (double)(EVAL_POINTS * reps),
           (double)theta_mont_8x_cycles / (double)reps,
           (double)theta_mont_8x_cycles / (double)(EVAL_POINTS * reps),
           (double)theta_mont_ref_cycles / (double)theta_mont_2x_cycles,
           (double)theta_mont_ref_cycles / (double)theta_mont_4x_cycles,
           (double)theta_mont_ref_cycles / (double)theta_mont_4x2x1w_cycles,
           (double)theta_mont_ref_cycles / (double)theta_mont_8x_cycles,
           reps,
           bench_sink);
    printf("hd get_index_splitting avg %s: ref_mask=%.2f opt_mask=%.2f speedup=%.2fx reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           (double)splitting_ref_cycles / (double)splitting_reps,
           (double)splitting_1x_cycles / (double)splitting_reps,
           (double)splitting_ref_cycles / (double)splitting_1x_cycles,
           splitting_reps,
           bench_sink);
    printf("hd generic_codomain8 avg %s: ref_direct=%.2f codomain_1x8_direct=%.2f codomain_1x4_3m4_direct=%.2f speedup_direct_1x8=%.2fx speedup_direct_3m4=%.2fx ref_cached=%.2f codomain_1x8_cached=%.2f codomain_1x4_3m4_cached=%.2f speedup_cached_1x8=%.2fx speedup_cached_3m4=%.2fx ratio_3m4_vs_1x8_direct=%.2fx ratio_3m4_vs_1x8_cached=%.2fx reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           (double)codomain_scalar_direct_cycles / (double)codomain_reps,
           (double)codomain_1x8_direct_cycles / (double)codomain_reps,
           (double)codomain_1x4_3m4_direct_cycles / (double)codomain_reps,
           (double)codomain_scalar_direct_cycles / (double)codomain_1x8_direct_cycles,
           (double)codomain_scalar_direct_cycles / (double)codomain_1x4_3m4_direct_cycles,
           (double)codomain_scalar_cached_cycles / (double)codomain_reps,
           (double)codomain_1x8_cached_cycles / (double)codomain_reps,
           (double)codomain_1x4_3m4_cached_cycles / (double)codomain_reps,
           (double)codomain_scalar_cached_cycles / (double)codomain_1x8_cached_cycles,
           (double)codomain_scalar_cached_cycles / (double)codomain_1x4_3m4_cached_cycles,
           (double)codomain_1x4_3m4_direct_cycles / (double)codomain_1x8_direct_cycles,
           (double)codomain_1x4_3m4_cached_cycles / (double)codomain_1x8_cached_cycles,
           codomain_reps,
           bench_sink);
    return 0;
#endif
#if 0
    printf("hd chain_compute avg %s: ref_strategy_6eval=%.2f opt_radix51_chain_plus_writeback=%.2f speedup_vs_ref_strategy_6eval=%.2fx chain_reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           ref_chain_strategy_six_eval_avg,
           opt_chain_avg,
           ref_chain_strategy_six_eval_avg / opt_chain_avg,
           chain_reps,
           bench_sink);
    printf("hd chain_ref_split avg %s: theta_chain_comput_strategy=%.2f six_theta_chain_eval_special_case=%.2f split_total=%.2f measured_strategy_6eval=%.2f split_vs_measured_delta_pct=%.2f strategy_share_vs_measured=%.2f six_eval_share_vs_measured=%.2f chain_reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           ref_chain_strategy_avg,
           ref_chain_six_eval_avg,
           ref_chain_strategy_avg + ref_chain_six_eval_avg,
           ref_chain_strategy_six_eval_avg,
           100.0 * (ref_chain_strategy_avg + ref_chain_six_eval_avg - ref_chain_strategy_six_eval_avg) /
               ref_chain_strategy_six_eval_avg,
           100.0 * ref_chain_strategy_avg / ref_chain_strategy_six_eval_avg,
           100.0 * ref_chain_six_eval_avg / ref_chain_strategy_six_eval_avg,
           chain_reps,
           bench_sink);
    printf("hd chain_compute_fixed51 avg %s: ref_strategy_6eval=%.2f opt_prepare51_plus_theta_chain_compute1x=%.2f speedup_vs_ref_strategy_6eval=%.2fx chain_reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           ref_chain_strategy_six_eval_avg,
           opt_chain_prepare51_compute_avg,
           ref_chain_strategy_six_eval_avg / opt_chain_prepare51_compute_avg,
           chain_reps,
           bench_sink);
    printf("hd chain_compute_kernel_normalized avg %s: ref_strategy_6eval=%.2f opt_kernel_normalize_plus_radix51_chain_plus_writeback=%.2f opt_kernel_normalize_over_chain_only=%.2f speedup_vs_ref_strategy_6eval=%.2fx chain_reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           ref_chain_strategy_six_eval_avg,
           opt_chain_kernel_normalized_avg,
           opt_chain_kernel_normalized_avg - opt_chain_avg,
           ref_chain_strategy_six_eval_avg / opt_chain_kernel_normalized_avg,
           chain_reps,
           bench_sink);
    printf("hd chain_strategy22_compare avg %s: strategies2_compute=%.2f stragey22_compute=%.2f speedup_compute=%.4fx strategies2_compute_plus_writeback=%.2f stragey22_compute_plus_writeback=%.2f speedup_compute_plus_writeback=%.4fx chain_reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           opt_chain_compute_avg,
           opt_chain_stragey22_compute_avg,
           opt_chain_compute_avg / opt_chain_stragey22_compute_avg,
           opt_chain_avg,
           opt_chain_stragey22_avg,
           opt_chain_avg / opt_chain_stragey22_avg,
           chain_reps,
           bench_sink);
    printf("hd chain_compute_stages avg %s: prepare64_full_inputs=%.2f prepare51_inputs=%.2f theta_chain_compute1x=%.2f writeback=%.2f fullprep_staged_estimate=%.2f measured_prepare51_plus_compute1x=%.2f measured_compute_plus_writeback=%.2f measured_fullprep_plus_compute_plus_writeback=%.2f staged_vs_measured_delta_pct=%.2f speedup_prepare51_compute_vs_ref_strategy_6eval=%.2fx speedup_fullprep_staged_vs_ref_strategy_6eval=%.2fx speedup_measured_fullprep_vs_ref_strategy_6eval=%.2fx chain_reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           opt_chain_prepare_input_avg,
           prep_precomputed_points_avg,
           opt_chain_compute_avg,
           opt_chain_writeback_avg,
           opt_chain_stage_sum_avg,
           opt_chain_prepare51_compute_avg,
           opt_chain_avg,
           opt_chain_prepare_avg,
           opt_chain_stage_vs_measured_delta_pct,
           ref_chain_strategy_six_eval_avg / opt_chain_prepare51_compute_avg,
           ref_chain_strategy_six_eval_avg / opt_chain_stage_sum_avg,
           ref_chain_strategy_six_eval_avg / opt_chain_prepare_avg,
           chain_reps,
           bench_sink);
    printf("hd chain_compute_fullprep avg %s: ref_strategy_6eval=%.2f opt_prepare_inputs=%.2f opt_prepare_pack_plus_radix51_chain_plus_writeback=%.2f opt_fullprep_over_chain_only=%.2f speedup_vs_ref_strategy_6eval=%.2fx chain_reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           ref_chain_strategy_six_eval_avg,
           opt_chain_prepare_input_avg,
           opt_chain_prepare_avg,
           opt_chain_prepare_avg - opt_chain_avg,
           ref_chain_strategy_six_eval_avg / opt_chain_prepare_avg,
           chain_reps,
           bench_sink);
    printf("hd chain_prepare_breakdown avg %s: full_prepare=%.2f kernel_eval_64to51=%.2f precomputed_points_prepare=%.2f batch_inv64_only=%.2f batch_inv8_64_only=%.2f batch_inv52_only=%.2f batch_inv_affine64=%.2f xy_recover64=%.2f xy_rhs64_no_sqrt=%.2f sqrt4_64_old=%.2f sqrt2_64=%.2f inv2yp64=%.2f recover2_51=%.2f output51_pack=%.2f saved_if_kernel_eval_already_51=%.2f remaining_if_kernel_eval_already_51=%.2f inv52_minus_inv64=%.2f reps=%d sink=%" PRIu64 "\n",
           BENCH_UNITS,
           prep_full_avg,
           prep_kernel_eval_64to51_avg,
           prep_precomputed_points_avg,
           prep_batch_inv64_avg,
           prep_batch_inv8_64_avg,
           prep_batch_inv52_avg,
           prep_batch_inv_affine64_avg,
           prep_xy_recover64_avg,
           prep_xy_rhs64_no_sqrt_avg,
           prep_sqrt4_64_avg,
           prep_sqrt2_64_avg,
           prep_inv2yp64_avg,
           prep_recover2_51_avg,
           prep_output51_pack_avg,
           prep_kernel_eval_64to51_avg,
           prep_precomputed_points_avg,
           prep_batch_inv52_avg - prep_batch_inv64_avg,
           prepare_breakdown_reps,
           bench_sink);
    return 0;
#endif
}

#ifdef HD_FAIR_LEVEL
#include "generic-fair.h"
#include "splitting-fair.h"
#endif
