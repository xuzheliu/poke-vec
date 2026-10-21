#ifndef POKE_HD_TEST_H
#define POKE_HD_TEST_H

#include <bench.h>
#include <curve.h>
#include <ec_params.h>
#include <hd.h>
#include <hd_opt.h>
#include <id2iso.h>
#include <klpt.h>
#include <quaternion.h>
#include <theta_isogenies.h>
#include <theta_structure.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>
#include <gmp.h>

extern const ec_basis_t BASIS_C;
extern const ec_basis_t BASIS_EVEN;
extern const ec_basis_t BASIS_THREE;
extern const ec_curve_t CURVE_E0;

#if HD_RADIX52
#include <fp431_vec.h>
#define FP51_LIMBS FP52_LIMBS
#define FP51_MASK FP52_MASK
#define FP51_RADIX FP52_RADIX
#define P51 P52
#define R_51 R_52
#define ec51to64 ec52to64
#define ec64to51 ec64to52
#define ec_point_51t ec_point_52t
#define fp2_51_batched_inv fp2_52_batched_inv
#define fp8_t fp8_52
#define mp_51to64 mp_52to64
#define mp_64to51 mp_64to52
#define theta_chain_eval_point_51t theta_chain_eval_point_52t
#define theta_chain_handoff_51t theta_chain_handoff_52t
#define theta_chain_prepare_affine_A_51 theta_chain_prepare_affine_A_52
#define theta_chain_prepare_compute1x_inputs_51_with_precomputed_affine_A theta_chain_prepare_compute1x_inputs_52_with_precomputed_affine_A
#define theta_chain_writeback_ec_point_51 theta_chain_writeback_ec_point_52
#define theta_point_2x51_t theta_point_2x52_t
#define fp_vec_t fp52_t
#define fp2_vec_t fp2_52t
#else
#include <fpx.h>
#endif
#ifndef POKE_HD_TEST_INTERFACE_H
#define POKE_HD_TEST_INTERFACE_H

typedef enum {
    HD_BENCH_THETA_CHAIN_CORE = 2,
    HD_BENCH_THETA_CHAIN_SAME_INPUT,
} hd_bench_case_t;

int hd_generic_correctness(void);
int hd_gluing_correctness(void);
#ifdef HD_FAIR_LEVEL
int hd_generic_fair(int reps, int samples, int warmup);
int hd_gluing_fair(int reps, int samples, int warmup);
int hd_splitting_fair(int reps, int samples, int warmup);
int hd_basis_fair(int reps, int samples, int warmup);
#endif

#ifdef HD_HAS_LVL5_CONTRACTS
int hd_boundary_correctness(void);
#endif

#endif

static volatile uint64_t bench_sink;
#if !HD_RADIX52

/* Compare field values after converting potentially lazy vector limbs. */
static uint32_t
fp2_vec_equal(const fp2_vec_t *x, const fp2_vec_t *y)
{
    fp2_t a, b;
    fp2_51to64(&a, x);
    fp2_51to64(&b, y);
    return fp2_is_equal(&a, &b);
}

#if defined(HD_DEBUG_CONTRACT_TEST) && !defined(NDEBUG)
#include <signal.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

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
#else
#if POKE_TEST_LEVEL == 5
#define CHAIN_FULL_FIXTURE_CASES 128
#define stragey22 strategies[2]
#else
#define CHAIN_FULL_FIXTURE_CASES 8
#define stragey22 strategies[2]
#endif
#endif

typedef struct chain_fixture_t {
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
} chain_fixture_t;

// Test adapters for unpacking chain outputs and inspecting splitting indices.

static int xz_equal(const ec_point_t *got, const ec_point_t *want);

#if defined(HD_DEBUG_CONTRACT_TEST)
#ifndef NDEBUG
static int debug_fault;
#endif

void __real_generic_codomain_8torsion1x4x2x1w(theta_point_2x51_t *, const theta_point_2x51_t *,
                                            const vfp2_t *, int, int, theta_point_2x51_t *, fp8_t *);

#endif

#endif

#if !HD_RADIX52

void base_change(theta_point_t *out, const theta_gluing_t *phi, const theta_couple_point_t *T);
void gluing_eval_point(theta_point_t *image1,
                       const theta_couple_point_t *P,
                       const theta_couple_point_t *Pt,
                       const theta_gluing_t *phi);
void gluing_eval_point_special_case(theta_point_t *image,
                                    const theta_couple_point_t *P,
                                    const theta_gluing_t *phi);
void gluing_eval_components_2x(theta_point_2x51_t *out,
                               const fp8_t *add_u,
                               const fp8_t *add_v,
                               const fp8_t *add_w,
                               const vfp2_t *yyxx,
                               const vfp2_t N[THETA_MATRIX_COLUMNS]);

void gluing_eval_2x(theta_point_2x51_t *out,
                    const fp8_t *PX,
                    const fp8_t *PY,
                    const fp8_t *PZ,
                    const fp8_t *QX,
                    const fp8_t *QY,
	                    const fp8_t *QZ,
	                    const fp8_t *A,
	                    const vfp2_t *yyxx,
	                    const vfp2_t N[THETA_MATRIX_COLUMNS]);
#if POKE_TEST_LEVEL == 1

void gluing_eval_components_sqisign_2x(theta_point_2x51_t *out,
                                       const fp8_t *add_u,
                                       const fp8_t *add_v,
                                       const fp8_t *add_w,
                                       const vfp2_t *yyxx,
                                       const vfp2_t N[THETA_MATRIX_COLUMNS]);
void VectorizedBatchedGluingEvalBasis(theta_point_2x51_t *out,
                            const fp8_t *PX,
                            const fp8_t *PY,
                            const fp8_t *PZ,
                            const fp8_t *QX,
                            const fp8_t *QY,
                            const fp8_t *QZ,
                            const fp8_t *A,
                            const vfp2_t *yyxx,
                            const vfp2_t N[THETA_MATRIX_COLUMNS]);
#endif

static void basis_scalar_fragment(theta_gluing_t *phi);

static void make_precomputation(theta_gluing_t *phi, int round);

/* The packed XY rows alternate M0j (<3p) and M1j (<2p); ZT stays <2p. */

#if POKE_TEST_LEVEL == 1

#endif

/* Exercise the actual S8 consumer before scalar exports normalize the image. */

/* Shared RADIX-51 tests; included after each backend's fixture helpers. */

typedef struct {
    fp8_t PX, PY, PZ, QX, QY, QZ, A, U, V, W;
    vfp2_t yyxx, N[THETA_MATRIX_COLUMNS];
} gluing_compare_inputs_t;

/* Exercise the advertised [0,2p) input contract with representatives in [p,2p). */

/* Select outside the timed interval; every timed call has a static target. */
#else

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
#define HP_EVAL_POINTS 16
#define CHAIN_EVAL_POINTS 6
#define CHAIN_FULL_FIXTURE_CASES 8

typedef struct chain_fixture_t {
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
} chain_fixture_t;

static int xz_equal(const ec_point_t *got, const ec_point_t *want);

#endif

#if HD_RADIX52

void base_change(theta_point_t *out, const theta_gluing_t *phi, const theta_couple_point_t *T);
void gluing_eval_point(theta_point_t *image1,
                       const theta_couple_point_t *P,
                       const theta_couple_point_t *Pt,
                       const theta_gluing_t *phi);
void gluing_eval_point_special_case(theta_point_t *image,
                                    const theta_couple_point_t *P,
                                    const theta_gluing_t *phi);
void gluing_eval_components_2x(theta_point_2x51_t *out,
                               const fp8_t *add_u,
                               const fp8_t *add_v,
                               const fp8_t *add_w,
                               const vfp2_t *yyxx,
                               const vfp2_t N[THETA_MATRIX_COLUMNS]);

void gluing_eval_2x(theta_point_2x51_t *out,
                    const fp8_t *PX,
                    const fp8_t *PY,
                    const fp8_t *PZ,
                    const fp8_t *QX,
                    const fp8_t *QY,
	                    const fp8_t *QZ,
	                    const fp8_t *A,
	                    const vfp2_t *yyxx,
	                    const vfp2_t N[THETA_MATRIX_COLUMNS]);

static void basis_scalar_fragment(theta_gluing_t *phi);

static void make_precomputation(theta_gluing_t *phi, int round);

/* Exercise the actual S8 consumer before scalar exports normalize the image. */
#endif

#if !HD_RADIX52 && POKE_TEST_LEVEL == 5
#include "../../../gf/avx512/test/fp8-layout.h"

/* Independent integer oracle for raw Montgomery integers, natural REDC output
 * bounds, normalized limbs, and in-place squaring. */

/* The 4p-5 case produces a natural imaginary component above 2p.
 * Main multiplication permits it; comparison entries still contract to <2p. */

/* Adding multiples of p must not change any evaluated field element. Exercise
 * the removed input reductions, including every hp tail and output aliasing. */
/* Match the real HD consumers: seed M4 -> M4, S8 -> M8, and the
 * ADDComponents S4 -> M6 path. Strict temporaries supply an independent
 * reduction placement; natural intermediates must actually cross 2p. */
#endif

#if !HD_RADIX52

/* Check raw integers, including the 2p/4p biases, rather than only mod p.
 * Wrong subtraction orientation, carry routing, or a point/component mix
 * must fail even if a later multiplication hides the redundant range. */
#endif

#if !HD_RADIX52

static unsigned ladder_doublings, dblw_doublings;
void __real_xDBLADD_4x2x1x1w(vfp2_t *, vfp2_t *, const vfp2_t *, const vfp2_t *);
void __real_gluing_dblw_iter(vfp2_t *, vfp2_t *, const vfp2_t *, const vfp2_t *,
                            const vfp2_t *, const fp8_t *, const vfp2_t *, unsigned);
#endif

#if !HD_RADIX52
/* SQIsign-on-ARM, Algorithms 9/10.
 * Eight Fp2 slots hold four points; re/im use separate fp8_t values.
 * Points 0/1 occupy lanes 7..4, points 2/3 occupy lanes 3..0.
 * P431/P648: alpha<8p; final product at most 8p by 4p, output <2p.
 * P863: S2 for initial squares, S4 for alpha and 2Y^2.
 * rho=R/p, r=1+9/rho, q=1+(r+1)^2/rho:
 * alpha.re<(3r+q-2)p<3.174p, alpha.im<2p; (3.174+2)^2<rho.
 * Inputs and outputs have carried 51-bit limbs; outputs are <2p.
 */

/* Compute A/3 per call, multiplying re/im by the precomputed 1/3. */

/* SQIsign-on-ARM, Algorithm 11: four independent P/Q pairs.
 * Lambda=t2-t3+2p is in [0,4p). For P863, with rho=R/p,
 * S4 gives lambda^2<(1+36/rho,1+32/rho)p and gamma<6p.
 * The imaginary numerator of gamma*lambda^2 is below
 * (12+408/rho)p^2<26.775p^2<pR; the real numerator has magnitude <pR.
 * W and gamma*lambda^2 return <2p. All outputs are <2p with carried limbs.
 */
#endif

#if !HD_RADIX52
#if FP51_LIMBS == 9
#define BACKEND_NAME "r51p431"
#define STACK_XDBL xDBL_4x1x2x1w
#else
#if FP51_LIMBS == 13
#define BACKEND_NAME "r51p648"
#define STACK_XDBL xDBL_4x1x2x1w
#else
#if FP51_LIMBS == 17
#define BACKEND_NAME "r51p863"
#define STACK_XDBL xDBL_4x1x2x1w
#else
#error Unsupported RADIX-51 backend
#endif
#endif
#endif

enum { LANES = 4, STACK_CAPACITY = POWER_OF_2 + 1 };

typedef struct {
    fp8_t X, Y, Z;
} jac_pack_t;

typedef struct {
    const char *name;
    ec_curve_t curve[LANES];
    jac_point_t affine[LANES];
    fp2_vec_t x[LANES], y[LANES], one[LANES], A[LANES];
    fp2_vec_t A24[LANES], C24[LANES];
} schedule_fixture_t;

/* Match the production 4x2x1w ABI: point 0 occupies physical lanes 6/7. */

/* Distinct projective scales catch mistaken X/Z versus X/Z^2 conversions. */

/* Each component holds [X0,Y0,X1,Y1,X2,Y2,X3,Y3], high lane first. */

typedef void (*double_iter_fn)(vfp2_t *, vfp2_t *, const vfp2_t *, const vfp2_t *,
                               const vfp2_t *, const fp8_t *, const vfp2_t *, unsigned);

/* Use a+p for each base-field value, retaining normalized limbs and [0,2p). */

/* Check before scalar conversion, which would hide an out-of-range result. */

/* Detect wrong paper formulas, WS conversion, doubling counts and aliasing. */

typedef void (*add_components_fn)(fp8_t *, fp8_t *, fp8_t *, const fp8_t *, const fp8_t *,
                                  const fp8_t *, const fp8_t *, const fp8_t *, const fp8_t *,
                                  const fp8_t *);

typedef struct {
    jac_pack_t P, Q;
    fp8_t A;
} add_components_input_t;

/* A swapped operand, incorrect lazy range, or missing curve term must fail
 * against both scalar components and independent full Jacobian additions. */

/* The differential point is P throughout: (P,2P) -> (2P,3P) -> (4P,5P).
 * Scalar Jacobian DBL/ADD independently check both output points, including
 * projective input scales and the full permitted a+p representative range. */

typedef struct {
    const schedule_fixture_t *fixture;
    const char *strategy_name;
    const int *strategy;
    unsigned segments, doublings, e;
    fp8_t A, A24, C24;
    fp8_t kernel_X, kernel_Z;
    jac_pack_t seed;
    vfp2_t curve_A, one;
    fp8_t inv3;
} stack_job_t;

/* Exact production x-only stack schedule, including its initial xDBL and
 * recovery of every retained slot, including the original point and the top. */

enum { ADD_COMPONENTS_INNER = 64 };
#endif

#if !HD_RADIX52
static void
chain_writeback_ec_point_51(ec_point_51t out_curve[2],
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
#endif

#if !HD_RADIX52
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
#endif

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

#if ((!HD_RADIX52) && (POKE_TEST_LEVEL == 5)) || ((!HD_RADIX52)) || ((HD_RADIX52))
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
#endif

#if ((!HD_RADIX52) && (POKE_TEST_LEVEL == 5)) || ((!HD_RADIX52)) || ((HD_RADIX52))
static const fp2_t *
gluing_matrix_coord_const(const theta_gluing_t *phi, int row, int col)
{
    switch (4 * row + col) {
    case 0:
        return &phi->M00;
    case 1:
        return &phi->M01;
    case 2:
        return &phi->M02;
    case 3:
        return &phi->M03;
    case 4:
        return &phi->M10;
    case 5:
        return &phi->M11;
    case 6:
        return &phi->M12;
    case 7:
        return &phi->M13;
    case 8:
        return &phi->M20;
    case 9:
        return &phi->M21;
    case 10:
        return &phi->M22;
    case 11:
        return &phi->M23;
    case 12:
        return &phi->M30;
    case 13:
        return &phi->M31;
    case 14:
        return &phi->M32;
    default:
        return &phi->M33;
    }
}
#endif

static void
make_inputs(theta_point_t P[EVAL_POINTS], theta_point_t I[EVAL_POINTS])
{
    for (int p = 0; p < EVAL_POINTS; p++) {
        for (int c = 0; c < 4; c++) {
            {
        fp_set_small(&(theta_coord(&P[p], c))->re, ((digit_t)(3 + 17 * p + 2 * c)));
            fp_set_small(&(theta_coord(&P[p], c))->im, ((digit_t)(5 + 11 * p + 3 * c)));
    }
            {
        fp_set_small(&(theta_coord(&I[p], c))->re, ((digit_t)(29 + 13 * p + 5 * c)));
            fp_set_small(&(theta_coord(&I[p], c))->im, ((digit_t)(7 + 19 * p + 2 * c)));
    }
        }
    }
}

static void
make_dbl_structures(theta_structure_t A[4])
{
    memset(A, 0, 4 * sizeof(*A));
    for (int p = 0; p < 4; p++) {
        for (int c = 0; c < 4; c++) {
            {
        fp_set_small(&(theta_coord(&A[p].null_point, c))->re, ((digit_t)(41 + 23 * p + 7 * c)));
            fp_set_small(&(theta_coord(&A[p].null_point, c))->im, ((digit_t)(13 + 29 * p + 5 * c)));
    }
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
fp2_to51(fp2_vec_t *out, const fp2_t *in)
{
    mp_64to51(&out->re, &in->re);
    mp_64to51(&out->im, &in->im);
}

#if ((!HD_RADIX52)) || ((HD_RADIX52)) || ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static int
fp51_lt_p(const fp_vec_t a)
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
#endif

#if ((!HD_RADIX52)) || ((HD_RADIX52)) || ((!HD_RADIX52 && POKE_TEST_LEVEL == 5))
static void
fp51_subp(fp_vec_t a)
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
#endif

static void
fp51_reduce_lazy(fp_vec_t out, const fp_vec_t in)
{
    memcpy(out, in, sizeof(fp_vec_t));
    for (int i = 0; i < 8 && !fp51_lt_p(out); i++) {
        fp51_subp(out);
    }
}

static void
fp2_from51(fp2_t *out, const fp2_vec_t *in)
{
    fp_vec_t re, im;

    fp51_reduce_lazy(re, in->re);
    fp51_reduce_lazy(im, in->im);
    mp_51to64(&out->re, &re);
    mp_51to64(&out->im, &im);
}

static int
fp8_is_lt2p(const fp8_t *a)
{
    fp_vec_t lane;

    for (int ch = 0; ch < 8; ch++) {
        get_channel_8x1w(lane, a, ch);
        if (!fp51_lt_p(lane)) {
            fp51_subp(lane);
            if (!fp51_lt_p(lane)) {
                return 0;
            }
        }
    }
    return 1;
}

static void
point_64to51(ec_point_51t *out, const ec_point_t *in)
{
    fp2_to51(&out->X, &in->x);
    fp2_to51(&out->Z, &in->z);
}

#if !HD_RADIX52
static int
chain_prepare_affine_A(fp2_vec_t A_aff[2], const fp2_vec_t A[2], const fp2_vec_t C[2])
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
#endif

#if !HD_RADIX52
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
#else
static int
chain_fixture_prepare(chain_fixture_t *fixture)
{
    fp2_vec_t A_aff[2];

    return theta_chain_prepare_compute1x_inputs_with_affine_A(&fixture->kernel_X,
                                                              &fixture->kernel_Z,
                                                              &fixture->A24,
                                                              &fixture->C24,
                                                              &fixture->A_lift,
                                                              &fixture->xP,
                                                              &fixture->yP,
                                                              A_aff,
                                                              fixture->eval51,
                                                              &fixture->E12,
                                                              &fixture->T1,
                                                              &fixture->T2,
                                                              &fixture->T1m2,
                                                              fixture->eval_input);
}
#endif

#if !HD_RADIX52
static int
chain_fixture_prepare(chain_fixture_t *fixture)
{
    fp2_vec_t A_aff[2];
    fp2_vec_t A51[2], C51[2];
    ec_point_51t t1m2_51[2];

    fp2_to51(&A51[0], &fixture->E12.E1.A);
    fp2_to51(&A51[1], &fixture->E12.E2.A);
    fp2_to51(&C51[0], &fixture->E12.E1.C);
    fp2_to51(&C51[1], &fixture->E12.E2.C);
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
#endif

static void
point51_to_point(ec_point_t *out, const ec_point_51t *in)
{
    fp2_from51(&out->x, &in->X);
    fp2_from51(&out->z, &in->Z);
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
xz_equal(const ec_point_t *got, const ec_point_t *want)
{
    fp2_t lhs, rhs;

    if ((fp2_is_zero(&got->x) && fp2_is_zero(&got->z)) ||
        (fp2_is_zero(&want->x) && fp2_is_zero(&want->z))) return 0;
    fp2_mul(&lhs, &got->x, &want->z);
    fp2_mul(&rhs, &want->x, &got->z);
    return fp2_is_equal(&lhs, &rhs);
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
        if (!xz_equal(&got[curve], &expected[curve])) {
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
            fp2_to51(&p[i][c], theta_coord_const(&P[i], c));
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
        fp2_to51(&p[c], theta_coord_const(P, c));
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
        fp2_to51(&p[c], theta_coord_const(P, c));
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
            fp2_from51(theta_coord(&P[i], c), &p[i][c]);
        }
    }
}

#if ((!HD_RADIX52) && (POKE_TEST_LEVEL == 5))
static void
unpack_change_matrix_4x(theta_gluing_t *phi,
                        const vfp2_t in[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS])
{
    fp2_vec_t x;

    memset(phi, 0, sizeof(*phi));
    for (int col = 0; col < 4; col++) {
        get_channel_8x1w(x.re, &in[THETA_MATRIX_XY][col].re, 7);
        get_channel_8x1w(x.im, &in[THETA_MATRIX_XY][col].im, 7);
        fp2_from51(gluing_matrix_coord(phi, 0, col), &x);

        get_channel_8x1w(x.re, &in[THETA_MATRIX_XY][col].re, 6);
        get_channel_8x1w(x.im, &in[THETA_MATRIX_XY][col].im, 6);
        fp2_from51(gluing_matrix_coord(phi, 1, col), &x);

        get_channel_8x1w(x.re, &in[THETA_MATRIX_ZT][col].re, 7);
        get_channel_8x1w(x.im, &in[THETA_MATRIX_ZT][col].im, 7);
        fp2_from51(gluing_matrix_coord(phi, 2, col), &x);

        get_channel_8x1w(x.re, &in[THETA_MATRIX_ZT][col].re, 6);
        get_channel_8x1w(x.im, &in[THETA_MATRIX_ZT][col].im, 6);
        fp2_from51(gluing_matrix_coord(phi, 3, col), &x);
    }
}
#endif

#if ((!HD_RADIX52) && (POKE_TEST_LEVEL == 5)) || ((!HD_RADIX52)) || ((HD_RADIX52))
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
#endif

static void
pack_4x(vfp2_t out[THETA_POINT_4X_WORDS], const theta_point_t P[4])
{
    fp2_vec_t p[4][4];

    for (int i = 0; i < 4; i++) {
        for (int c = 0; c < 4; c++) {
            fp2_to51(&p[i][c], theta_coord_const(&P[i], c));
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
pack_8x(vfp2_t out[THETA_COORDS], const theta_point_t P[EVAL_POINTS])
{
    fp2_vec_t p[EVAL_POINTS][4];

    for (int point = 0; point < EVAL_POINTS; point++) {
        for (int coord = 0; coord < 4; coord++) {
            fp2_to51(&p[point][coord], theta_coord_const(&P[point], coord));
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
        fp2_from51(theta_coord(P, c), &p[c]);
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
            fp2_from51(theta_coord(&P[i], c), &p[i][c]);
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
            fp2_from51(theta_coord(&P[point], coord), &p[point][coord]);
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
generic_eval4_slots(theta_point_2x51_t out[2],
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
generic_eval8_slots(theta_point_2x51_t out[4],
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
scalar_theta_mont(theta_couple_point_t out[EVAL_POINTS],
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

#if HD_RADIX52
static int
compare_montgomery_products(const char *name,
                            const theta_couple_point_t got[EVAL_POINTS],
                            const theta_couple_point_t want[EVAL_POINTS],
                            int count)
#else
static int
compare_montgomery_products(const char *name,
                            const theta_couple_point_t *got,
                            const theta_couple_point_t *want,
                            int count)
#endif
{
    for (int i = 0; i < count; i++) {
        if (!xz_equal(&got[i].P1, &want[i].P1)) {
            printf("%s P1 mismatch point=%d\n", name, i);
            return 0;
        }
        if (!xz_equal(&got[i].P2, &want[i].P2)) {
            printf("%s P2 mismatch point=%d\n", name, i);
            return 0;
        }
    }
    return 1;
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

static int
theta_equal(const char *name,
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
theta_pair_equal(const char *name,
                              const theta_point_t got[2],
                              const theta_point_t want[2])
{
    for (int point = 0; point < 2; point++) {
        if (!theta_equal(name, &got[point], &want[point], point)) {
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
chain_precomp51(vfp2_t *dual_products,
                                           vfp2_t *null_products,
                                           const theta_point_2x51_t *current_null)
{
    fp8_t A4, null4, dual4;
    const __m512i re_idx = VSET(6, 4, 2, 0, 6, 4, 2, 0);
    const __m512i im_idx = VSET(7, 5, 3, 1, 7, 5, 3, 1);

    test_chain_high_half_to_1x4x2x1w(&A4, current_null);
#if HD_RADIX52
#else
#if POKE_TEST_LEVEL == 5
    // Match chain.c: a codomain Hadamard gives <8p, while 3m1s accepts <4p.
    fp_condsub_8x1w(&A4, &A4, P51_X4);
#endif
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
fixture_three_eval(ec_curve_t *image,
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

#if HD_RADIX52
    vec_3isog_strategy(&R_51, &A24_51, pts_51, length, (uint8_t)phi->degree[0]);
#else
#if POKE_TEST_LEVEL == 1
    vec_3isog_strategy(&R_51, &A24_51, pts_51, length, (uint8_t)phi->degree[0]);
#else
    vec_3isog_strategy(&R_51, &A24_51, pts_51, length, (unsigned)phi->degree[0]);
#endif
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
    if (!fixture_three_eval(&E1, &isog, (ec_point_t *)&E0_two, 3)) {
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

#if HD_RADIX52
static void
prepare_fixture_kernel51(chain_fixture_t *fixture)
{
    point_64to51(&fixture->kernel[0], &fixture->T1.P1);
    point_64to51(&fixture->kernel[1], &fixture->T1.P2);
    point_64to51(&fixture->kernel[2], &fixture->T2.P1);
    point_64to51(&fixture->kernel[3], &fixture->T2.P2);
}
#endif

static int
make_opt_chain_fixture(chain_fixture_t *fixture)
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

#if HD_RADIX52
    prepare_fixture_kernel51(fixture);
#endif
    if (!chain_fixture_prepare(fixture)) {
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
product_curve51_check(const char *label,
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

static int
run_ref_chain(theta_chain_t *out, const chain_fixture_t *fixture)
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
               const chain_fixture_t *fixture)
{
    theta_couple_curve_t E12 = fixture->E12;

    for (int point = 0; point < CHAIN_EVAL_POINTS; point++) {
        theta_couple_point_t input = fixture->eval_input[point];
        theta_chain_eval_special_case(&out[point], chain, &input, &E12);
    }
}

static int
chain_gluing_check(const chain_fixture_t *fixture)
{
    const int n = POWER_OF_2 - 2;
    const int *strategy = strategies[2];
    theta_chain_handoff_51t handoff;
#if HD_RADIX52
#else
#if POKE_TEST_LEVEL == 1
    theta_chain_gluing_trace_51t trace;
#endif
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

#if HD_RADIX52
    if (!gluingisogeny(&handoff,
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
#else
#if POKE_TEST_LEVEL == 1
    if (!gluingisogeny(&handoff, &trace,
#else
#if POKE_TEST_LEVEL == 5
    theta_chain_gluing_trace_51t trace;
    if (!gluingisogeny(&handoff,
                      &trace,
#else
    if (!gluingisogeny(&handoff,
#endif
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
#endif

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
#if HD_RADIX52
#else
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
            if (!xz_equal(&got64, &want64)) {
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
    if (!theta_pair_equal("gluing handoff first squared theta", got_pair, want_pair)) {
        printf("gluing handoff first squared zero_idx=%d forced=%d\n",
               trace.first_zero_idx,
               trace.first_forced_default_zero_idx);
        return 0;
    }
#endif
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

#if HD_RADIX52
    unpack_2x(got_pair, &handoff.current_null);
#else
#if POKE_TEST_LEVEL == 1
    unpack_2x(got_pair, &trace.current_null);
#else
    unpack_2x(got_pair, &handoff.current_null);
#endif
#endif
    if (!theta_equal("gluing handoff current_null",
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

#if HD_RADIX52
    unpack_2x(got_pair, &handoff.gluing_I);
#else
#if POKE_TEST_LEVEL == 1
    unpack_2x(got_pair, &trace.gluing_I);
#else
    unpack_2x(got_pair, &handoff.gluing_I);
#endif
#endif
    want_pair[0] = phi.precomputation;
    want_pair[1] = phi.precomputation;
    if (!theta_pair_equal("gluing handoff gluing_I", got_pair, want_pair)) {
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
        if (!theta_pair_equal(label, got_pair, want_pair)) {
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
        if (!theta_pair_equal(label, got_pair, want_pair)) {
            return 0;
        }
    }

    {
#if HD_RADIX52
        theta_point_2x51_t current_null = handoff.current_null;
#else
#if POKE_TEST_LEVEL == 1
        theta_point_2x51_t current_null = trace.current_null;
#else
        theta_point_2x51_t current_null = handoff.current_null;
#endif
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
                if (!theta_pair_equal(label, got_pair, want_pair)) {
                    return 0;
                }
            }

#if HD_RADIX52
            theta_isogeny_comput(&step, &codomain, &Q1[scalar_stack - 1], &Q2[scalar_stack - 1], bool1, bool2);
            theta_codomain_8torsion_1x8x1x1w(&BI,
                                             &handoff.slots[HD_OPT_CHAIN_FIXED_SLOTS + opt_stack - 1],
                                             &current_dual_products,
                                             bool1,
                                             bool2);
#else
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
#endif
            unpack_2x(got_pair, &BI);
            want_pair[0] = step.codomain.null_point;
            want_pair[1] = step.precomputation;
            {
                char label[96];
                snprintf(label, sizeof(label), "generic trace codomain round=%d", round);
                if (!theta_pair_equal(label, got_pair, want_pair)) {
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
                if (!theta_pair_equal(label, got_pair, want_pair)) {
                    return 0;
                }
            }
            for (size_t slot = 0; slot < scalar_stack; slot++) {
                char label[96];

                want_pair[0] = Q1[slot];
                want_pair[1] = Q2[slot];
                unpack_2x(got_pair, &handoff.slots[HD_OPT_CHAIN_FIXED_SLOTS + slot]);
                snprintf(label, sizeof(label), "generic trace stack round=%d slot=%zu", round, slot);
                if (!theta_pair_equal(label, got_pair, want_pair)) {
                    return 0;
                }
            }

            test_chain_keep_high_half_2x51(&current_null, &BI);
            if (round + 1 < n - 1) {
                chain_precomp51(&current_dual_products,
                                                       &current_null_products,
                                                       &current_null);
            }
        }

#if HD_RADIX52
#else
#ifdef HD_FAIR_LEVEL
        if (split_capture_active) {
            split_capture_null = current_null;
            for (int i = 0; i < 3; i++) split_capture_slots[i] = handoff.slots[i];
            split_capture_seen = 1;
        }
#endif
#endif
        {
            int split_i = -1;
            int split_j = -1;
            if (!get_index_splitting_1x(&split_i, &split_j, &current_null)) {
                printf("generic trace matched projectively, but final opt splitting index is missing\n");
                return 0;
            }
#if HD_RADIX52
            printf("generic trace final opt splitting i=%d j=%d\n", split_i, split_j);
#else
#if POKE_TEST_LEVEL == 1
            if (!fair_generic_active
#ifdef HD_FAIR_LEVEL
                && !split_capture_active
#endif
            ) printf("generic trace final opt splitting i=%d j=%d\n", split_i, split_j);
#endif
#endif
        }
    }

    return 1;
}

static void
fp2_set_int(fp2_t *out, int v)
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
    fp2_set_int(&A->x, a);
    fp2_set_int(&A->y, b);
    fp2_set_int(&A->z, c);
    fp2_set_int(&A->t, d);
}

#if ((!HD_RADIX52) && (defined(HD_DEBUG_CONTRACT_TEST)))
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
#endif

static void
glue_fp2_from51(fp2_t *out, const fp2_vec_t *in)
{
    mp_51to64(&out->re, &in->re);
    mp_51to64(&out->im, &in->im);
}

static int
fp8_belownp(const fp8_t *a, int n)
{
    fp_vec_t lane;

    for (int ch = 0; ch < 8; ch++) {
        get_channel_8x1w(lane, a, ch);
        for (int i = 0; i < n - 1 && !fp51_lt_p(lane); i++) {
            fp51_subp(lane);
        }
        if (!fp51_lt_p(lane)) {
            return 0;
        }
    }
    return 1;
}

static int
check_vfp2_lt8p(const char *label, const vfp2_t *a)
{
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        uint64_t re[8], im[8];
        memcpy(re, &a->re.limb[limb], sizeof(re));
        memcpy(im, &a->im.limb[limb], sizeof(im));
        for (int lane = 0; lane < 8; lane++) {
            if (((re[lane] | im[lane]) & ~FP51_MASK) != 0) {
                printf("%s has an uncarried limb\n", label);
                return 0;
            }
        }
    }
    if (!fp8_belownp(&a->re, 8) || !fp8_belownp(&a->im, 8)) {
        printf("%s is not reduced below 8p\n", label);
        return 0;
    }
    return 1;
}

static void
pack_fp2_4x2x1w(fp8_t *out, const fp2_t in[4])
{
    fp2_vec_t a[4];

    for (int lane = 0; lane < 4; lane++) {
        fp2_to51(&a[lane], &in[lane]);
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        out->limb[i] = _SET(a[0].im[i], a[0].re[i],
                            a[1].im[i], a[1].re[i],
                            a[2].im[i], a[2].re[i],
                            a[3].im[i], a[3].re[i]);
    }
}

static void
unpack_fp2_4x2x1w(fp2_t out[4], const fp8_t *in)
{
    fp2_vec_t a[4];

    get_channel_8x1w(a[0].re, in, 6);
    get_channel_8x1w(a[0].im, in, 7);
    get_channel_8x1w(a[1].re, in, 4);
    get_channel_8x1w(a[1].im, in, 5);
    get_channel_8x1w(a[2].re, in, 2);
    get_channel_8x1w(a[2].im, in, 3);
    get_channel_8x1w(a[3].re, in, 0);
    get_channel_8x1w(a[3].im, in, 1);

    for (int lane = 0; lane < 4; lane++) {
        glue_fp2_from51(&out[lane], &a[lane]);
    }
}

static void
basis_pack_inputs(fp8_t *K8X,
                                fp8_t *K8Z,
                                fp8_t *A24v,
                                fp8_t *C24v,
                                const theta_couple_curve_t *E12,
                                const theta_couple_point_t *K1_8,
                                const theta_couple_point_t *K2_8)
{
    fp2_t x8[4], z8[4], a24[4], c24[4], c2;

    fp2_copy(&x8[0], &K1_8->P1.x); fp2_copy(&z8[0], &K1_8->P1.z);
    fp2_copy(&x8[1], &K1_8->P2.x); fp2_copy(&z8[1], &K1_8->P2.z);
    fp2_copy(&x8[2], &K2_8->P1.x); fp2_copy(&z8[2], &K2_8->P1.z);
    fp2_copy(&x8[3], &K2_8->P2.x); fp2_copy(&z8[3], &K2_8->P2.z);

    fp2_add(&c2, &E12->E1.C, &E12->E1.C);
    fp2_add(&a24[0], &E12->E1.A, &c2);
    fp2_add(&c24[0], &c2, &c2);
    fp2_copy(&a24[2], &a24[0]); fp2_copy(&c24[2], &c24[0]);

    fp2_add(&c2, &E12->E2.C, &E12->E2.C);
    fp2_add(&a24[1], &E12->E2.A, &c2);
    fp2_add(&c24[1], &c2, &c2);
    fp2_copy(&a24[3], &a24[1]); fp2_copy(&c24[3], &c24[1]);

    pack_fp2_4x2x1w(K8X, x8);
    pack_fp2_4x2x1w(K8Z, z8);
    pack_fp2_4x2x1w(A24v, a24);
    pack_fp2_4x2x1w(C24v, c24);
}

static void
pack_jac_4x2x1w(fp8_t *PX, fp8_t *PY, fp8_t *PZ, const jac_point_t P[4])
{
    fp2_t x[4], y[4], z[4];

    for (int lane = 0; lane < 4; lane++) {
        fp2_copy(&x[lane], &P[lane].x);
        fp2_copy(&y[lane], &P[lane].y);
        fp2_copy(&z[lane], &P[lane].z);
    }
    pack_fp2_4x2x1w(PX, x);
    pack_fp2_4x2x1w(PY, y);
    pack_fp2_4x2x1w(PZ, z);
}

static void
pack_product_point_2x(vfp2_t out[THETA_PRODUCT_2X_WORDS], const theta_couple_point_t T[2])
{
    fp2_t x1[2], z1[2], x2[2], z2[2];
    fp2_vec_t X1[2], Z1[2], X2[2], Z2[2];

    for (int p = 0; p < 2; p++) {
        if (fp2_is_zero(&T[p].P1.x) && fp2_is_zero(&T[p].P1.z)) {
            fp2_set_one(&x1[p]);
        } else {
            fp2_copy(&x1[p], &T[p].P1.x);
        }
        if (fp2_is_zero(&T[p].P2.x) && fp2_is_zero(&T[p].P2.z)) {
            fp2_set_one(&x2[p]);
        } else {
            fp2_copy(&x2[p], &T[p].P2.x);
        }
        fp2_copy(&z1[p], &T[p].P1.z);
        fp2_copy(&z2[p], &T[p].P2.z);
        fp2_to51(&X1[p], &x1[p]);
        fp2_to51(&Z1[p], &z1[p]);
        fp2_to51(&X2[p], &x2[p]);
        fp2_to51(&Z2[p], &z2[p]);
    }

    for (int i = 0; i < FP51_LIMBS; i++) {
        out[THETA_PRODUCT_LEFT].re.limb[i] =
            _SET(X1[0].re[i], X1[0].re[i], Z1[0].re[i], Z1[0].re[i],
                 X1[1].re[i], X1[1].re[i], Z1[1].re[i], Z1[1].re[i]);
        out[THETA_PRODUCT_LEFT].im.limb[i] =
            _SET(X1[0].im[i], X1[0].im[i], Z1[0].im[i], Z1[0].im[i],
                 X1[1].im[i], X1[1].im[i], Z1[1].im[i], Z1[1].im[i]);
        out[THETA_PRODUCT_RIGHT].re.limb[i] =
            _SET(X2[0].re[i], Z2[0].re[i], X2[0].re[i], Z2[0].re[i],
                 X2[1].re[i], Z2[1].re[i], X2[1].re[i], Z2[1].re[i]);
        out[THETA_PRODUCT_RIGHT].im.limb[i] =
            _SET(X2[0].im[i], Z2[0].im[i], X2[0].im[i], Z2[0].im[i],
                 X2[1].im[i], Z2[1].im[i], X2[1].im[i], Z2[1].im[i]);
    }
}

static void
pack_change_matrix_2x(vfp2_t out[THETA_MATRIX_COLUMNS], const theta_gluing_t *phi)
{
    fp2_vec_t M[4][4];

    for (int row = 0; row < 4; row++) {
        for (int col = 0; col < 4; col++) {
            fp2_to51(&M[row][col], gluing_matrix_coord_const(phi, row, col));
        }
    }
    for (int col = 0; col < 4; col++) {
        for (int i = 0; i < FP51_LIMBS; i++) {
            out[col].re.limb[i] = _SET(M[0][col].re[i], M[1][col].re[i], M[2][col].re[i], M[3][col].re[i],
                                       M[0][col].re[i], M[1][col].re[i], M[2][col].re[i], M[3][col].re[i]);
            out[col].im.limb[i] = _SET(M[0][col].im[i], M[1][col].im[i], M[2][col].im[i], M[3][col].im[i],
                                       M[0][col].im[i], M[1][col].im[i], M[2][col].im[i], M[3][col].im[i]);
        }
    }
}

static void
glue_unpack_2x(theta_point_t P[2], const theta_point_2x51_t *in)
{
    const int ch[2][4] = { { 7, 6, 5, 4 }, { 3, 2, 1, 0 } };
    fp2_vec_t p[2][4];

    for (int point = 0; point < 2; point++) {
        for (int coord = 0; coord < 4; coord++) {
            get_channel_8x1w(p[point][coord].re, &in->c.re, ch[point][coord]);
            get_channel_8x1w(p[point][coord].im, &in->c.im, ch[point][coord]);
            glue_fp2_from51(theta_coord(&P[point], coord), &p[point][coord]);
        }
    }
}

static int
compare_theta_pair(const theta_point_t got[2], const theta_point_t want[2])
{
    for (int point = 0; point < 2; point++) {
        for (int coord = 0; coord < 4; coord++) {
            if (!fp2_is_equal(theta_coord_const(&got[point], coord), theta_coord_const(&want[point], coord))) {
                printf("ProductToTheta2x mismatch point=%d coord=%d\n", point, coord);
                return 0;
            }
        }
    }
    return 1;
}

static void
apply_change_matrix(theta_point_t *out, const theta_gluing_t *phi, const fp2_t in[4])
{
    fp2_t acc, term;

    for (int row = 0; row < 4; row++) {
        fp2_mul(&acc, in, gluing_matrix_coord_const(phi, row, 0));
        for (int col = 1; col < 4; col++) {
            fp2_mul(&term, &in[col], gluing_matrix_coord_const(phi, row, col));
            fp2_add(&acc, &acc, &term);
        }
        fp2_copy(theta_coord(out, row), &acc);
    }
}

static void
ref_gluing_eval_components(theta_point_t out[2],
                           const add_components_t comp[4],
                           const fp2_t yy[2],
                           const fp2_t xx[2],
                           const theta_gluing_t *phi)
{
    fp2_t u1p, u2p, u1m, u2m, Up_in[4], Um_in[4];
    theta_point_t Up, Um, D, T;

    for (int point = 0; point < 2; point++) {
        const add_components_t *c1 = &comp[2 * point];
        const add_components_t *c2 = &comp[2 * point + 1];

        fp2_add(&u1p, &c1->u, &c1->v);
        fp2_add(&u2p, &c2->u, &c2->v);
        fp2_sub(&u1m, &c1->u, &c1->v);
        fp2_sub(&u2m, &c2->u, &c2->v);

        fp2_mul(&Up_in[0], &u1p, &u2p);
        fp2_mul(&Up_in[1], &u1p, &c2->w);
        fp2_mul(&Up_in[2], &c1->w, &u2p);
        fp2_mul(&Up_in[3], &c1->w, &c2->w);

        fp2_mul(&Um_in[0], &u1m, &u2m);
        fp2_mul(&Um_in[1], &u1m, &c2->w);
        fp2_mul(&Um_in[2], &c1->w, &u2m);
        fp2_mul(&Um_in[3], &c1->w, &c2->w);

        apply_change_matrix(&Up, phi, Up_in);
        apply_change_matrix(&Um, phi, Um_in);

        fp2_mul(&D.x, &Up.x, &Um.x);
        fp2_mul(&D.y, &Up.y, &Um.y);
        fp2_mul(&D.z, &Up.z, &Um.z);
        fp2_mul(&D.t, &Up.t, &Um.t);

        hadamard(&T, &D);
        fp2_mul(&T.x, &T.x, &yy[point]);
        fp2_mul(&T.y, &T.y, &yy[point]);
        fp2_mul(&T.z, &T.z, &xx[point]);
        fp2_mul(&T.t, &T.t, &xx[point]);
        hadamard(&out[point], &T);
    }
}

static void
pack_yyxx_2x(vfp2_t *out, const fp2_t yy[2], const fp2_t xx[2])
{
    fp2_vec_t Y[2], X[2];

    for (int point = 0; point < 2; point++) {
        fp2_to51(&Y[point], &yy[point]);
        fp2_to51(&X[point], &xx[point]);
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        out->re.limb[i] = _SET(Y[0].re[i], Y[0].re[i], X[0].re[i], X[0].re[i],
                               Y[1].re[i], Y[1].re[i], X[1].re[i], X[1].re[i]);
        out->im.limb[i] = _SET(Y[0].im[i], Y[0].im[i], X[0].im[i], X[0].im[i],
                               Y[1].im[i], Y[1].im[i], X[1].im[i], X[1].im[i]);
    }
}

#if HD_RADIX52
static void
ref_gluing_codomain_lanes(fp2_t want[8], const theta_point_t T[2])
{
    theta_point_t F[2];

    to_squared_theta(&F[0], &T[0]);
    to_squared_theta(&F[1], &T[1]);

    fp2_mul(&want[0], &F[0].x, &F[1].x);  // alpha
    fp2_mul(&want[1], &F[0].y, &F[1].x);  // beta
    fp2_mul(&want[2], &F[0].x, &F[1].z);  // gamma
    fp2_mul(&want[3], &F[0].z, &F[1].x);  // eta
    fp2_mul(&want[4], &F[0].y, &F[1].z);  // alpha_inv
    fp2_copy(&want[5], &want[2]);         // gamma
    fp2_copy(&want[6], &want[1]);         // beta
    fp2_set_zero(&want[7]);
}
#else
static void
ref_gluing_codomain_lanes(fp2_t want[8], const theta_point_t T[2])
{
    theta_point_t F[2];

    to_squared_theta(&F[0], &T[0]);
    to_squared_theta(&F[1], &T[1]);

    fp2_mul(&want[0], &F[0].x, &F[1].x);  // alpha
    fp2_mul(&want[1], &F[0].y, &F[1].x);  // beta
    fp2_mul(&want[2], &F[0].x, &F[1].z);  // gamma
#if POKE_TEST_LEVEL == 5
    fp2_mul(&want[3], &F[0].z, &F[1].x);  // eta
#else
    fp2_set_zero(&want[3]);
#endif
    fp2_mul(&want[4], &F[0].y, &F[1].z);  // alpha_inv
    fp2_copy(&want[5], &want[2]);         // gamma
    fp2_copy(&want[6], &want[1]);         // beta
#if POKE_TEST_LEVEL == 5
    fp2_set_zero(&want[7]);
#else
    fp2_mul(&want[7], &F[0].z, &F[1].x);  // y
#endif
}
#endif

static void
make_matrix(theta_gluing_t *phi, int round)
{
    memset(phi, 0, sizeof(*phi));
    for (int row = 0; row < 4; row++) {
        for (int col = 0; col < 4; col++) {
            {
        fp_set_small(&(gluing_matrix_coord(phi, row, col))->re, ((digit_t)(3 + 17 * round + 11 * row + 5 * col)));
            fp_set_small(&(gluing_matrix_coord(phi, row, col))->im, ((digit_t)(7 + 19 * round + 13 * row + 3 * col)));
    }
        }
    }
}

static void
basis_scalar_fragment(theta_gluing_t *phi)
{
    fp2_t M1100, M1101, M1110, M1111;
    fp2_t M1200, M1201, M1210, M1211;
    fp2_t M2100, M2101, M2110, M2111;
    fp2_t M2200, M2201, M2210, M2211;
    fp2_t t001, t101, t002, t102, temp, temp_fp;
    ec_point_t P11, P12, P21, P22;
    fp2_t t[8];

    ec_dbl(&P11, &phi->domain.E1, &phi->K1_4.P1);
    ec_dbl(&P12, &phi->domain.E2, &phi->K1_4.P2);
    ec_dbl(&P21, &phi->domain.E1, &phi->K2_4.P1);
    ec_dbl(&P22, &phi->domain.E2, &phi->K2_4.P2);

    fp2_copy(&t[0], &phi->K1_4.P1.z);
    fp2_copy(&t[1], &phi->K1_4.P2.z);
    fp2_copy(&t[2], &phi->K2_4.P1.z);
    fp2_copy(&t[3], &phi->K2_4.P2.z);

    fp2_mul(&t[4], &phi->K1_4.P1.x, &P11.z);
    fp2_mul(&temp_fp, &phi->K1_4.P1.z, &P11.x);
    fp2_sub(&t[4], &t[4], &temp_fp);
    fp2_mul(&t[5], &phi->K1_4.P2.x, &P12.z);
    fp2_mul(&temp_fp, &phi->K1_4.P2.z, &P12.x);
    fp2_sub(&t[5], &t[5], &temp_fp);
    fp2_mul(&t[6], &phi->K2_4.P1.x, &P21.z);
    fp2_mul(&temp_fp, &phi->K2_4.P1.z, &P21.x);
    fp2_sub(&t[6], &t[6], &temp_fp);
    fp2_mul(&t[7], &phi->K2_4.P2.x, &P22.z);
    fp2_mul(&temp_fp, &phi->K2_4.P2.z, &P22.x);
    fp2_sub(&t[7], &t[7], &temp_fp);

    fp2_batched_inv(t, 8);

    fp2_mul(&temp_fp, &phi->K1_4.P1.x, &t[0]);
    fp2_mul(&M1110, &phi->K1_4.P1.x, &P11.x);
    fp2_mul(&M1110, &M1110, &t[4]);
    fp2_sub(&M1110, &M1110, &temp_fp);
    fp2_mul(&temp_fp, &phi->K1_4.P2.x, &t[1]);
    fp2_mul(&M1210, &phi->K1_4.P2.x, &P12.x);
    fp2_mul(&M1210, &M1210, &t[5]);
    fp2_sub(&M1210, &M1210, &temp_fp);
    fp2_mul(&temp_fp, &phi->K2_4.P1.x, &t[2]);
    fp2_mul(&M2110, &phi->K2_4.P1.x, &P21.x);
    fp2_mul(&M2110, &M2110, &t[6]);
    fp2_sub(&M2110, &M2110, &temp_fp);
    fp2_mul(&temp_fp, &phi->K2_4.P2.x, &t[3]);
    fp2_mul(&M2210, &phi->K2_4.P2.x, &P22.x);
    fp2_mul(&M2210, &M2210, &t[7]);
    fp2_sub(&M2210, &M2210, &temp_fp);

    fp2_mul(&M1111, &P11.x, &t[4]);
    fp2_mul(&M1111, &M1111, &phi->K1_4.P1.z);
    fp2_mul(&M1211, &P12.x, &t[5]);
    fp2_mul(&M1211, &M1211, &phi->K1_4.P2.z);
    fp2_mul(&M2111, &P21.x, &t[6]);
    fp2_mul(&M2111, &M2111, &phi->K2_4.P1.z);
    fp2_mul(&M2211, &P22.x, &t[7]);
    fp2_mul(&M2211, &M2211, &phi->K2_4.P2.z);

    fp2_neg(&M1100, &M1111);
    fp2_neg(&M1200, &M1211);
    fp2_neg(&M2100, &M2111);
    fp2_neg(&M2200, &M2211);

    fp2_mul(&M1101, &P11.z, &t[4]);
    fp2_mul(&M1101, &M1101, &phi->K1_4.P1.z);
    fp2_neg(&M1101, &M1101);
    fp2_mul(&M1201, &P12.z, &t[5]);
    fp2_mul(&M1201, &M1201, &phi->K1_4.P2.z);
    fp2_neg(&M1201, &M1201);
    fp2_mul(&M2101, &P21.z, &t[6]);
    fp2_mul(&M2101, &M2101, &phi->K2_4.P1.z);
    fp2_neg(&M2101, &M2101);
    fp2_mul(&M2201, &P22.z, &t[7]);
    fp2_mul(&M2201, &M2201, &phi->K2_4.P2.z);
    fp2_neg(&M2201, &M2201);

    fp2_mul(&t001, &M1100, &M2100);
    fp2_mul(&temp, &M1101, &M2110);
    fp2_add(&t001, &t001, &temp);
    fp2_mul(&t101, &M1110, &M2100);
    fp2_mul(&temp, &M1111, &M2110);
    fp2_add(&t101, &t101, &temp);
    fp2_mul(&t002, &M1200, &M2200);
    fp2_mul(&temp, &M1201, &M2210);
    fp2_add(&t002, &t002, &temp);
    fp2_mul(&t102, &M1210, &M2200);
    fp2_mul(&temp, &M1211, &M2210);
    fp2_add(&t102, &t102, &temp);

    fp2_set_one(&phi->M00);
    fp2_mul(&temp, &t001, &t002);
    fp2_add(&phi->M00, &phi->M00, &temp);
    fp2_mul(&temp, &M2100, &M2200);
    fp2_add(&phi->M00, &phi->M00, &temp);
    fp2_mul(&temp, &M1100, &M1200);
    fp2_add(&phi->M00, &phi->M00, &temp);
    fp2_mul(&phi->M01, &t001, &t102);
    fp2_mul(&temp, &M2100, &M2210);
    fp2_add(&phi->M01, &phi->M01, &temp);
    fp2_mul(&temp, &M1100, &M1210);
    fp2_add(&phi->M01, &phi->M01, &temp);
    fp2_mul(&phi->M02, &t101, &t002);
    fp2_mul(&temp, &M2110, &M2200);
    fp2_add(&phi->M02, &phi->M02, &temp);
    fp2_mul(&temp, &M1110, &M1200);
    fp2_add(&phi->M02, &phi->M02, &temp);
    fp2_mul(&phi->M03, &t101, &t102);
    fp2_mul(&temp, &M2110, &M2210);
    fp2_add(&phi->M03, &phi->M03, &temp);
    fp2_mul(&temp, &M1110, &M1210);
    fp2_add(&phi->M03, &phi->M03, &temp);

    fp2_mul(&temp, &M2201, &phi->M01);
    fp2_mul(&phi->M10, &M2200, &phi->M00);
    fp2_add(&phi->M10, &phi->M10, &temp);
    fp2_mul(&temp, &M2211, &phi->M01);
    fp2_mul(&phi->M11, &M2210, &phi->M00);
    fp2_add(&phi->M11, &phi->M11, &temp);
    fp2_mul(&temp, &M2201, &phi->M03);
    fp2_mul(&phi->M12, &M2200, &phi->M02);
    fp2_add(&phi->M12, &phi->M12, &temp);
    fp2_mul(&temp, &M2211, &phi->M03);
    fp2_mul(&phi->M13, &M2210, &phi->M02);
    fp2_add(&phi->M13, &phi->M13, &temp);

    fp2_mul(&temp, &M1101, &phi->M02);
    fp2_mul(&phi->M20, &M1100, &phi->M00);
    fp2_add(&phi->M20, &phi->M20, &temp);
    fp2_mul(&temp, &M1101, &phi->M03);
    fp2_mul(&phi->M21, &M1100, &phi->M01);
    fp2_add(&phi->M21, &phi->M21, &temp);
    fp2_mul(&temp, &M1111, &phi->M02);
    fp2_mul(&phi->M22, &M1110, &phi->M00);
    fp2_add(&phi->M22, &phi->M22, &temp);
    fp2_mul(&temp, &M1111, &phi->M03);
    fp2_mul(&phi->M23, &M1110, &phi->M01);
    fp2_add(&phi->M23, &phi->M23, &temp);

    fp2_mul(&temp, &M1101, &phi->M12);
    fp2_mul(&phi->M30, &M1100, &phi->M10);
    fp2_add(&phi->M30, &phi->M30, &temp);
    fp2_mul(&temp, &M1101, &phi->M13);
    fp2_mul(&phi->M31, &M1100, &phi->M11);
    fp2_add(&phi->M31, &phi->M31, &temp);
    fp2_mul(&temp, &M1111, &phi->M12);
    fp2_mul(&phi->M32, &M1110, &phi->M10);
    fp2_add(&phi->M32, &phi->M32, &temp);
    fp2_mul(&temp, &M1111, &phi->M13);
    fp2_mul(&phi->M33, &M1110, &phi->M11);
    fp2_add(&phi->M33, &phi->M33, &temp);
}

static void
make_jac_add_fixture(ec_curve_t *curve, jac_point_t P[4], jac_point_t Q[4])
{
    memset(curve, 0, sizeof(*curve));
    fp2_set_one(&curve->C);
    {
        fp_set_small(&(&curve->A)->re, (101));
            fp_set_small(&(&curve->A)->im, (103));
    }

    for (int lane = 0; lane < 4; lane++) {
        digit_t p = (digit_t)(11 + 31 * lane);
        digit_t q = (digit_t)(19 + 37 * lane);

        {
        fp_set_small(&(&P[lane].x)->re, (p));
            fp_set_small(&(&P[lane].x)->im, ((digit_t)(p + 1)));
    }
        {
        fp_set_small(&(&P[lane].y)->re, ((digit_t)(p + 3)));
            fp_set_small(&(&P[lane].y)->im, ((digit_t)(p + 5)));
    }
        {
        fp_set_small(&(&P[lane].z)->re, ((digit_t)(p + 7)));
            fp_set_small(&(&P[lane].z)->im, ((digit_t)(p + 11)));
    }
        {
        fp_set_small(&(&Q[lane].x)->re, (q));
            fp_set_small(&(&Q[lane].x)->im, ((digit_t)(q + 1)));
    }
        {
        fp_set_small(&(&Q[lane].y)->re, ((digit_t)(q + 3)));
            fp_set_small(&(&Q[lane].y)->im, ((digit_t)(q + 5)));
    }
        {
        fp_set_small(&(&Q[lane].z)->re, ((digit_t)(q + 7)));
            fp_set_small(&(&Q[lane].z)->im, ((digit_t)(q + 11)));
    }
    }
}

static int
check_gluing_consumer(const theta_point_2x51_t *image, const vfp2_t *frame)
{
    theta_point_2x51_t raw = *image, narrow = *image, I;
    theta_point_t got[2], want[2];

    if (!check_vfp2_lt8p("gluing raw image", &image->c)) {
        return 0;
    }
    I.c = *frame;
#if HD_RADIX52
    fp_condsub4p_8x1w(&narrow.c.re, &narrow.c.re);
    fp_condsub2p_8x1w(&narrow.c.re, &narrow.c.re);
    fp_condsub4p_8x1w(&narrow.c.im, &narrow.c.im);
    fp_condsub2p_8x1w(&narrow.c.im, &narrow.c.im);
#else
    fp_condsub_8x1w(&narrow.c.re, &narrow.c.re, P51_X4);
    fp_condsub_8x1w(&narrow.c.re, &narrow.c.re, P51_X2);
    fp_condsub_8x1w(&narrow.c.im, &narrow.c.im, P51_X4);
    fp_condsub_8x1w(&narrow.c.im, &narrow.c.im, P51_X2);
#endif
    generic_eval_2x(&raw, &raw, &I);
    generic_eval_2x(&narrow, &narrow, &I);
    if (!check_vfp2_lt8p("gluing square consumer", &raw.c)) {
        return 0;
    }
    glue_unpack_2x(got, &raw);
    glue_unpack_2x(want, &narrow);
    return compare_theta_pair(got, want);
}

static void
legacy_eval_from_jac(theta_point_t out[2], const theta_gluing_t *phi, const jac_point_t P[4])
{
    theta_couple_point_t P_xz, Pt_xz;
    jac_point_t sum;

    for (int point = 0; point < 2; point++) {
        int left = 2 * point;
        int right = left + 1;

        jac_to_xz(&P_xz.P1, &P[left]);
        jac_to_xz(&P_xz.P2, &P[right]);
        ADD(&sum, &P[left], &phi->xyK1_4.P1, &phi->domain.E1);
        jac_to_xz(&Pt_xz.P1, &sum);
        ADD(&sum, &P[right], &phi->xyK1_4.P2, &phi->domain.E2);
        jac_to_xz(&Pt_xz.P2, &sum);
        gluing_eval_point(&out[point], &P_xz, &Pt_xz, phi);
    }
}

static void
legacy_components_from_jac(add_components_t comp[4], fp2_t A[4], const theta_gluing_t *phi, const jac_point_t P[4], const jac_point_t K[4])
{
    for (int lane = 0; lane < 4; lane++) {
        const ec_curve_t *curve = (((lane) & 1) ? &(phi)->domain.E2 : &(phi)->domain.E1);
        jac_to_xz_add_components(&comp[lane], &P[lane], &K[lane], curve);
        fp2_copy(&A[lane], &curve->A);
    }
}

static int
gluing_fixture_make(theta_gluing_t *phi, jac_point_t P[4], jac_point_t K[4], fp2_t A[4], fp2_t yy[2], fp2_t xx[2])
{
    theta_couple_curve_t E12;
    ec_basis_t basis;
    jac_point_t xyP, xyQ, xyP8, xyQ8;
    theta_couple_jac_point_t xyK1_8, xyK2_8;
    theta_point_t TT1, TT2;
    fp2_t gamma, eta;

    E12.E1 = CURVE_E0;
    E12.E2 = CURVE_E0;
    copy_point(&basis.P, &BASIS_EVEN.P);
    copy_point(&basis.Q, &BASIS_EVEN.Q);
    copy_point(&basis.PmQ, &BASIS_EVEN.PmQ);
    lift_basis(&xyP, &xyQ, &basis, &E12.E1);

    xyP8 = xyP;
    xyQ8 = xyQ;
    for (int i = 0; i < TORSION_PLUS_EVEN_POWER - 3; i++) {
        DBL(&xyP8, &xyP8, &E12.E1);
        DBL(&xyQ8, &xyQ8, &E12.E1);
    }

    xyK1_8.P1 = xyP8;
    xyK1_8.P2 = xyQ8;
    xyK2_8.P1 = xyQ8;
    xyK2_8.P2 = xyP8;
    gluing_comput(phi, &E12, &xyK1_8, &xyK2_8);
    /* The scalar ADDComponents oracle reads the fixture domain. */
    phi->domain = E12;
#if HD_RADIX52
    if (phi->zero_idx != 3) {
        printf("real gluing fixture zero_idx=%d; current packed J' test expects zero_idx=3\n", phi->zero_idx);
        return 0;
    }
#else
#if POKE_TEST_LEVEL == 1 || POKE_TEST_LEVEL == 3
    if (phi->zero_idx != 3) {
        printf("real gluing fixture zero_idx=%d; current packed J' test expects zero_idx=3\n", phi->zero_idx);
        return 0;
    }
#endif
#endif

    P[0] = xyP;
    P[1] = xyQ;
    P[2] = xyQ;
    P[3] = xyP;
    K[0] = xyK1_8.P1;
    K[1] = xyK1_8.P2;
    K[2] = xyK1_8.P1;
    K[3] = xyK1_8.P2;
    fp2_copy(&A[0], &phi->domain.E1.A);
    fp2_copy(&A[1], &phi->domain.E2.A);
    fp2_copy(&A[2], &phi->domain.E1.A);
    fp2_copy(&A[3], &phi->domain.E2.A);

    to_squared_theta(&TT1, &phi->T1_8);
    to_squared_theta(&TT2, &phi->T2_8);
#if HD_RADIX52
    fp2_mul(&gamma, &TT1.x, &TT2.z);
    fp2_mul(&eta, &TT1.z, &TT2.x);
#else
#if POKE_TEST_LEVEL == 5
    fp2_mul(&eta,
            theta_coord(&TT1, 1 ^ phi->zero_idx),
            theta_coord(&TT2, 3 ^ phi->zero_idx));
    fp2_mul(&gamma,
            theta_coord(&TT1, 3 ^ phi->zero_idx),
            theta_coord(&TT2, 1 ^ phi->zero_idx));
#else
    fp2_mul(&gamma, &TT1.x, &TT2.z);
    fp2_mul(&eta, &TT1.z, &TT2.x);
#endif
#endif
    for (int point = 0; point < 2; point++) {
        fp2_copy(&yy[point], &eta);
        fp2_copy(&xx[point], &gamma);
    }
    return 1;
}

static void
make_precomputation(theta_gluing_t *phi, int round)
{
    theta_point_t *I = &phi->precomputation;

    phi->zero_idx = round % 4;
    {
        fp_set_small(&(&I->x)->re, ((digit_t)(211 + round)));
            fp_set_small(&(&I->x)->im, ((digit_t)(223 + round)));
    }
    {
        fp_set_small(&(&I->y)->re, ((digit_t)(227 + round)));
            fp_set_small(&(&I->y)->im, ((digit_t)(229 + round)));
    }
    {
        fp_set_small(&(&I->z)->re, ((digit_t)(233 + round)));
            fp_set_small(&(&I->z)->im, ((digit_t)(239 + round)));
    }
    {
        fp_set_small(&(&I->t)->re, ((digit_t)(241 + round)));
            fp_set_small(&(&I->t)->im, ((digit_t)(251 + round)));
    }
    fp2_set_zero(theta_coord(I, phi->zero_idx));
    fp2_set_one(theta_coord(I, 3 ^ phi->zero_idx));
}

static void
make_product_points(theta_couple_point_t T[4], int round)
{
    memset(T, 0, 4 * sizeof(*T));
    for (int point = 0; point < 4; point++) {
        digit_t base = (digit_t)(2 + 19 * point + round);

        {
        fp_set_small(&(&T[point].P1.x)->re, (base));
            fp_set_small(&(&T[point].P1.x)->im, ((digit_t)(base + 1 + round)));
    }
        {
        fp_set_small(&(&T[point].P1.z)->re, ((digit_t)(base + 3)));
            fp_set_small(&(&T[point].P1.z)->im, ((digit_t)(base + 5 + round)));
    }
        {
        fp_set_small(&(&T[point].P2.x)->re, ((digit_t)(base + 7)));
            fp_set_small(&(&T[point].P2.x)->im, ((digit_t)(base + 11 + round)));
    }
        {
        fp_set_small(&(&T[point].P2.z)->re, ((digit_t)(base + 13)));
            fp_set_small(&(&T[point].P2.z)->im, ((digit_t)(base + 17 + round)));
    }
    }
    if (round == 1) {
        fp2_set_zero(&T[1].P1.x);
        fp2_set_zero(&T[1].P1.z);
    }
    if (round == 2) {
        fp2_set_zero(&T[3].P2.x);
        fp2_set_zero(&T[3].P2.z);
    }
}

static void
make_special_product_points(theta_couple_point_t T[2], int round)
{
    theta_couple_point_t base[4];

    make_product_points(base, round);
    T[0] = base[0];
    T[1] = base[2];
    fp2_set_zero(&T[0].P2.x);
    fp2_set_zero(&T[0].P2.z);
    fp2_set_zero(&T[1].P1.x);
    fp2_set_zero(&T[1].P1.z);
}

#if !HD_RADIX52
static void
gluing_compare_rescale(jac_point_t *P, unsigned seed)
{
    fp2_t lambda, lambda2, lambda3;
    {
        fp_set_small(&(&lambda)->re, ((digit_t)(17 + seed)));
            fp_set_small(&(&lambda)->im, ((digit_t)(31 + 3 * seed)));
    }
    fp2_sqr(&lambda2, &lambda);
    fp2_mul(&lambda3, &lambda2, &lambda);
    fp2_mul(&P->x, &P->x, &lambda2);
    fp2_mul(&P->y, &P->y, &lambda3);
    fp2_mul(&P->z, &P->z, &lambda);
}
#endif

#if !HD_RADIX52
static void
gluing_compare_add_p(fp8_t *a)
{
    uint64_t limbs[FP51_LIMBS][8];
    for (int lane = 0; lane < 8; lane++) {
        fp_vec_t value, reduced;
        uint64_t carry = 0;
        get_channel_8x1w(value, a, lane);
        fp51_reduce_lazy(reduced, value);
        for (int i = 0; i < FP51_LIMBS; i++) {
            const uint64_t sum = reduced[i] + P51[i] + carry;
            limbs[i][lane] = sum & ((UINT64_C(1) << FP51_RADIX) - 1);
            carry = sum >> FP51_RADIX;
        }
    }
    for (int i = 0; i < FP51_LIMBS; i++) {
        a->limb[i] = _mm512_loadu_si512(limbs[i]);
    }
}
#endif

#if !HD_RADIX52
static int
make_gluing_compare_inputs(gluing_compare_inputs_t *in,
                          theta_point_t want[2], int round)
{
    theta_gluing_t phi;
    jac_point_t P[4], Q[4];
    fp2_t A[4], yy[2], xx[2];
    add_components_t comp[4];

    if (!gluing_fixture_make(&phi, P, Q, A, yy, xx)) {
        return 0;
    }
    if (round != 0) {
        for (int lane = 0; lane < 4; lane++) {
            gluing_compare_rescale(&P[lane], (unsigned)(11 * round + lane));
            gluing_compare_rescale(&Q[lane], (unsigned)(23 * round + lane));
        }
    }
    legacy_components_from_jac(comp, A, &phi, P, Q);
    if (round >= 3) {
        /* Matrix linearity holds for arbitrary columns, too. */
        make_matrix(&phi, round + 19);
    }
    ref_gluing_eval_components(want, comp, yy, xx, &phi);
    pack_jac_4x2x1w(&in->PX, &in->PY, &in->PZ, P);
    pack_jac_4x2x1w(&in->QX, &in->QY, &in->QZ, Q);
    pack_fp2_4x2x1w(&in->A, A);
    pack_change_matrix_2x(in->N, &phi);
    pack_yyxx_2x(&in->yyxx, yy, xx);
    jac_addcomponents_4x2x1w(&in->U, &in->V, &in->W,
                            &in->PX, &in->PY, &in->PZ,
                            &in->QX, &in->QY, &in->QZ, &in->A);
    fp2_t u[4], v[4], w[4];
    unpack_fp2_4x2x1w(u, &in->U);
    unpack_fp2_4x2x1w(v, &in->V);
    unpack_fp2_4x2x1w(w, &in->W);
    for (int lane = 0; lane < 4; lane++) {
        if (!fp2_is_equal(&u[lane], &comp[lane].u) ||
            !fp2_is_equal(&v[lane], &comp[lane].v) ||
            !fp2_is_equal(&w[lane], &comp[lane].w)) {
            printf("ADDComponents scalar oracle round=%d lane=%d\n", round, lane);
            return 0;
        }
    }
    if (round & 1) {
        fp8_t *packed[] = { &in->PX, &in->PY, &in->PZ,
            &in->QX, &in->QY, &in->QZ, &in->A, &in->U, &in->V, &in->W,
            &in->yyxx.re, &in->yyxx.im };
        for (size_t i = 0; i < sizeof(packed) / sizeof(packed[0]); i++) {
            gluing_compare_add_p(packed[i]);
        }
        for (int col = 0; col < THETA_MATRIX_COLUMNS; col++) {
            gluing_compare_add_p(&in->N[col].re);
            gluing_compare_add_p(&in->N[col].im);
        }
    }
    return 1;
}
#endif

#if !HD_RADIX52
void
schedule_dbl(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz,
                     const vfp2_t *A)
{
    vfp2_t t0, t1, t2, t3, t4, a, b, xz, square, twox;
    const vfp2_t zero = {0};
    vfp2_t result_xy, result_tz;
    // Fp2 slots: xy[0] | xy[2] | tz[1] | tz[3] | xy[4] | xy[6] | tz[5] | tz[7].
    {
        const __m512i idx = VSET(7, 5, 14, 12, 3, 1, 10, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            xz.re.limb[i] = _mm512_permutex2var_epi64(xy->re.limb[i], idx, tz->re.limb[i]);
            xz.im.limb[i] = _mm512_permutex2var_epi64(xy->im.limb[i], idx, tz->im.limb[i]);
        }
    }
    // Preserve (X,Z)=(0,0) independently for all four points.
    /* Carried inputs are <2p, so each zero component is exactly 0 or p. */
    __m512i re0 = VZERO, im0 = VZERO, rep = VZERO, imp = VZERO;
    for (int i = 0; i < FP51_LIMBS; i++) {
        re0 = VOR(re0, xz.re.limb[i]);
        im0 = VOR(im0, xz.im.limb[i]);
        rep = VOR(rep, VXOR(xz.re.limb[i], VSET1(P51[i])));
        imp = VOR(imp, VXOR(xz.im.limb[i], VSET1(P51[i])));
    }
    const unsigned z = (_mm512_cmpeq_epi64_mask(re0, VZERO) |
                        _mm512_cmpeq_epi64_mask(rep, VZERO)) &
                       (_mm512_cmpeq_epi64_mask(im0, VZERO) |
                        _mm512_cmpeq_epi64_mask(imp, VZERO));
    const unsigned m0 = 0u - ((z & 0xa0u) == 0xa0u);
    const unsigned m1 = 0u - ((z & 0x50u) == 0x50u);
    const unsigned m2 = 0u - ((z & 0x0au) == 0x0au);
    const unsigned m3 = 0u - ((z & 0x05u) == 0x05u);
    const __mmask8 xmask = (m0 & 0x80u) | (m1 & 0x20u) | (m2 & 0x08u) | (m3 & 0x02u);
    const __mmask8 zmask = (m0 & 0x40u) | (m1 & 0x10u) | (m2 & 0x04u) | (m3 & 0x01u);

#if FP51_LIMBS == 17
    fp2_sqr2p_8x1x1w(&t0, &xz);                              /* 1: X^2 | Z^2 */
#else
    fp2_sqr_8x1x1w(&t0, &xz);                              /* 1: X^2 | Z^2 */
#endif
    // Fp2 slots: t0[2] | t0[3] | xy[1] | xy[3] | t0[6] | t0[7] | xy[5] | xy[7].
    {
        const __m512i idx = VSET(5, 4, 14, 12, 1, 0, 10, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, xy->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, xy->im.limb[i]);
        }
    }
#if FP51_LIMBS == 17
    fp2_sqr2p_8x1x1w(&t1, &a);                               /* 2: Z^4 | Y^2 */
#else
    fp2_sqr_8x1x1w(&t1, &a);                               /* 2: Z^4 | Y^2 */
#endif
    // Fp2 slots: t0[0] | t0[1] | t1[2] | t1[3] | t0[4] | t0[5] | t1[6] | t1[7].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 3, 2, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, t1.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, t1.im.limb[i]);
        }
    }
    mp_add8x1w(&t1.re, &a.re, &t1.re);
    mp_add8x1w(&t1.im, &a.im, &t1.im);                          /* 3: X^2+Z^4 | 2Y^2 */
    // Fp2 slots: t0[0] | t0[1] | xz[0] | xz[1] | t0[4] | t0[5] | xz[4] | xz[5].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, xz.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, xz.im.limb[i]);
        }
    }
    mp_add8x1w(&t2.re, &a.re, &a.re);
    mp_add8x1w(&t2.im, &a.im, &a.im);                           /* 4: 2X^2 | 2X */
    twox = t2;
    // Fp2 slots: t0[2] | t0[3] | t1[2] | t1[3] | t0[6] | t0[7] | t1[6] | t1[7].
    {
        const __m512i idx = VSET(5, 4, 13, 12, 1, 0, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, t1.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, t1.im.limb[i]);
        }
    }
    // Fp2 slots: A[0] | A[1] | xz[0] | xz[1] | A[4] | A[5] | xz[4] | xz[5].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(A->re.limb[i], idx, xz.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(A->im.limb[i], idx, xz.im.limb[i]);
        }
    }
    fp2_mul_8x1x1w(&t0, &a, &b);                           /* 5: AZ^2 | 2XY^2 */
    // Fp2 slots: t0[2] | t0[3] | t2[0] | t2[1] | t0[6] | t0[7] | t2[4] | t2[5].
    {
        const __m512i idx = VSET(5, 4, 15, 14, 1, 0, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, t2.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, t2.im.limb[i]);
        }
    }
    // Fp2 slots: t0[2] | t0[3] | t1[0] | t1[1] | t0[6] | t0[7] | t1[4] | t1[5].
    {
        const __m512i idx = VSET(5, 4, 15, 14, 1, 0, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, t1.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, t1.im.limb[i]);
        }
    }
    mp_add8x1w(&t3.re, &a.re, &b.re);
    mp_add8x1w(&t3.im, &a.im, &b.im);                           /* 6: 4XY^2 | 3X^2+Z^4 */
#if FP51_LIMBS == 17
    /* d<4p -> <2p; 3X^2+Z^4 -> re<3.174p and im<3p. */
    fp_condsub_8x1w(&t3.re, &t3.re, P51_X2);
    fp_condsub_8x1w(&t3.im, &t3.im, P51_X2);
#endif
    // Fp2 slots: t0[0] | t0[1] | t3[0] | t3[1] | t0[4] | t0[5] | t3[4] | t3[5].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, t3.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, t3.im.limb[i]);
        }
    }
    // Fp2 slots: t2[2] | t2[3] | t3[0] | t3[1] | t2[6] | t2[7] | t3[4] | t3[5].
    {
        const __m512i idx = VSET(5, 4, 15, 14, 1, 0, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(t2.re.limb[i], idx, t3.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(t2.im.limb[i], idx, t3.im.limb[i]);
        }
    }
    mp_add8x1w(&t2.re, &a.re, &b.re);
    mp_add8x1w(&t2.im, &a.im, &b.im);                       /* 7: AZ^2+2X<6p; the second group is unused */
    // Fp2 slots: t1[2] | t1[3] | twox[2] | twox[3] | t1[6] | t1[7] | twox[6] | twox[7].
    {
        const __m512i idx = VSET(5, 4, 13, 12, 1, 0, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t1.re.limb[i], idx, twox.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t1.im.limb[i], idx, twox.im.limb[i]);
        }
    }
    // Fp2 slots: t2[0] | t2[1] | t0[0] | t0[1] | t2[4] | t2[5] | t0[4] | t0[5].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(t2.re.limb[i], idx, t0.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(t2.im.limb[i], idx, t0.im.limb[i]);
        }
    }
    fp2_mul_8x1x1w(&t4, &a, &b);                           /* 8 */
    // Fp2 slots: t4[0] | t4[1] | t3[2] | t3[3] | t4[4] | t4[5] | t3[6] | t3[7].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 3, 2, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t4.re.limb[i], idx, t3.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t4.im.limb[i], idx, t3.im.limb[i]);
        }
    }
    mp_add8x1w(&t4.re, &t4.re, &a.re);
    mp_add8x1w(&t4.im, &t4.im, &a.im);                          /* 9: correction | alpha */
#if FP51_LIMBS == 17
    /* correction.im and alpha.im are <6p. Keep alpha.re<3.174p. */
    fp_condsub_8x1w(&t4.im, &t4.im, P51_X4);
#endif
    fp_condsub_8x1w(&t4.re, &t4.re, P51_X2);
    fp_condsub_8x1w(&t4.im, &t4.im, P51_X2);
    /* correction<2p; alpha<8p on I/III, <(3.174,2)p on V. */
    // Fp2 slots: t4[2] | t4[3] | t1[2] | t1[3] | t4[6] | t4[7] | t1[6] | t1[7].
    {
        const __m512i idx = VSET(5, 4, 13, 12, 1, 0, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t4.re.limb[i], idx, t1.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t4.im.limb[i], idx, t1.im.limb[i]);
        }
    }
#if FP51_LIMBS == 17
    /* alpha.re<3.174p, alpha.im<2p; 2Y^2<(2.652,2.580)p.
     * Both S4 numerators are <pR, so the outputs are <2p. */
    fp2_sqr4p_8x1x1w(&t0, &a);                               /* 10: alpha^2 | 4Y^4 */
#else
    fp2_sqr_8x1x1w(&t0, &a);                               /* 10: alpha^2 | 4Y^4 */
#endif
    square = t0;
    // Fp2 slots: t0[0] | t0[1] | zero[0] | zero[1] | t0[4] | t0[5] | zero[4] | zero[5].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, zero.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, zero.im.limb[i]);
        }
    }
    // Fp2 slots: t4[0] | t4[1] | t0[2] | t0[3] | t4[4] | t4[5] | t0[6] | t0[7].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 3, 2, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(t4.re.limb[i], idx, t0.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(t4.im.limb[i], idx, t0.im.limb[i]);
        }
    }
    mp_subadd8x1w(&t0.re, &a.re, &b.re, P51_X2);
    mp_subadd8x1w(&t0.im, &a.im, &b.im, P51_X2);                           /* 11: X' | -4Y^4 */
    fp_condsub_8x1w(&t0.re, &t0.re, P51_X2);
    fp_condsub_8x1w(&t0.im, &t0.im, P51_X2); /* <4p -> <2p; keep the next operation's input bound. */
    // Fp2 slots: t3[0] | t3[1] | t0[2] | t0[3] | t3[4] | t3[5] | t0[6] | t0[7].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 3, 2, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t3.re.limb[i], idx, t0.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t3.im.limb[i], idx, t0.im.limb[i]);
        }
    }
    // Fp2 slots: t0[0] | t0[1] | square[2] | square[3] | t0[4] | t0[5] | square[6] | square[7].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 3, 2, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, square.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, square.im.limb[i]);
        }
    }
    mp_subadd8x1w(&t3.re, &a.re, &b.re, P51_X2);
    mp_subadd8x1w(&t3.im, &a.im, &b.im, P51_X2);                           /* 12: d-X' | -8Y^4 */
    fp_condsub_8x1w(&t3.re, &t3.re, P51_X2);
    fp_condsub_8x1w(&t3.im, &t3.im, P51_X2);
    /* I/III: d-X'<4p, -8Y^4<2p. V: both <2p. */
    // Fp2 slots: t4[2] | t4[3] | xy[1] | xy[3] | t4[6] | t4[7] | xy[5] | xy[7].
    {
        const __m512i idx = VSET(5, 4, 14, 12, 1, 0, 10, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t4.re.limb[i], idx, xy->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t4.im.limb[i], idx, xy->im.limb[i]);
        }
    }
    // Fp2 slots: t3[0] | t3[1] | xz[2] | xz[3] | t3[4] | t3[5] | xz[6] | xz[7].
    {
        const __m512i idx = VSET(7, 6, 13, 12, 3, 2, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(t3.re.limb[i], idx, xz.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(t3.im.limb[i], idx, xz.im.limb[i]);
        }
    }
    fp2_mul_8x1x1w(&t1, &a, &b);                           /* 13 */
    // Fp2 slots: t3[2] | t3[3] | t1[2] | t1[3] | t3[6] | t3[7] | t1[6] | t1[7].
    {
        const __m512i idx = VSET(5, 4, 13, 12, 1, 0, 9, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t3.re.limb[i], idx, t1.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t3.im.limb[i], idx, t1.im.limb[i]);
        }
    }
    mp_add8x1w(&t1.re, &t1.re, &a.re);
    mp_add8x1w(&t1.im, &t1.im, &a.im);                          /* 14: Y' | Z' */
    fp_condsub_8x1w(&t1.re, &t1.re, P51_X2);
    fp_condsub_8x1w(&t1.im, &t1.im, P51_X2); /* <4p -> <2p; keep the next operation's input bound. */
    // Fp2 slots: t0[0] | t1[0] | t0[1] | t1[1] | t0[4] | t1[4] | t0[5] | t1[5].
    {
        const __m512i idx = VSET(7, 15, 6, 14, 3, 11, 2, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_xy.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, t1.re.limb[i]);
            result_xy.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, t1.im.limb[i]);
        }
    }
    // Fp2 slots: zero[0] | t1[2] | zero[0] | t1[3] | zero[4] | t1[6] | zero[4] | t1[7].
    {
        const __m512i idx = VSET(7, 13, 7, 12, 3, 9, 3, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_tz.re.limb[i] = _mm512_permutex2var_epi64(zero.re.limb[i], idx, t1.re.limb[i]);
            result_tz.im.limb[i] = _mm512_permutex2var_epi64(zero.im.limb[i], idx, t1.im.limb[i]);
        }
    }
    // Restore the special infinity coordinates before writing out (outputs may alias inputs).
    for (int i = 0; i < FP51_LIMBS; i++) {
        result_xy.re.limb[i] = VMBLEND(xmask, result_xy.re.limb[i], xy->re.limb[i]);
        result_xy.im.limb[i] = VMBLEND(xmask, result_xy.im.limb[i], xy->im.limb[i]);
        result_tz.re.limb[i] = VMBLEND(zmask, result_tz.re.limb[i], tz->re.limb[i]);
        result_tz.im.limb[i] = VMBLEND(zmask, result_tz.im.limb[i], tz->im.limb[i]);
    }
    *out_xy = result_xy;
    *out_tz = result_tz;
}
#endif

#if !HD_RADIX52
void
schedule_dblw(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz)
{
    vfp2_t t0, t1, t2, t3, t4, t5, a, b, d, xz;
    vfp2_t result_xy, result_tz;
    // Fp2 slots: xy[0] | xy[2] | tz[1] | tz[3] | xy[4] | xy[6] | tz[5] | tz[7].
    {
        const __m512i idx = VSET(7, 5, 14, 12, 3, 1, 10, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            xz.re.limb[i] = _mm512_permutex2var_epi64(xy->re.limb[i], idx, tz->re.limb[i]);
            xz.im.limb[i] = _mm512_permutex2var_epi64(xy->im.limb[i], idx, tz->im.limb[i]);
        }
    }
    // Preserve (X,Z)=(0,0) independently for all four points.
    /* Carried inputs are <2p, so each zero component is exactly 0 or p. */
    __m512i re0 = VZERO, im0 = VZERO, rep = VZERO, imp = VZERO;
    for (int i = 0; i < FP51_LIMBS; i++) {
        re0 = VOR(re0, xz.re.limb[i]);
        im0 = VOR(im0, xz.im.limb[i]);
        rep = VOR(rep, VXOR(xz.re.limb[i], VSET1(P51[i])));
        imp = VOR(imp, VXOR(xz.im.limb[i], VSET1(P51[i])));
    }
    const unsigned z = (_mm512_cmpeq_epi64_mask(re0, VZERO) |
                        _mm512_cmpeq_epi64_mask(rep, VZERO)) &
                       (_mm512_cmpeq_epi64_mask(im0, VZERO) |
                        _mm512_cmpeq_epi64_mask(imp, VZERO));
    const unsigned m0 = 0u - ((z & 0xa0u) == 0xa0u);
    const unsigned m1 = 0u - ((z & 0x50u) == 0x50u);
    const unsigned m2 = 0u - ((z & 0x0au) == 0x0au);
    const unsigned m3 = 0u - ((z & 0x05u) == 0x05u);
    const __mmask8 xmask = (m0 & 0x80u) | (m1 & 0x20u) | (m2 & 0x08u) | (m3 & 0x02u);
    const __mmask8 zmask = (m0 & 0x40u) | (m1 & 0x10u) | (m2 & 0x04u) | (m3 & 0x01u);

#if FP51_LIMBS == 17
    fp2_sqr2p_8x1x1w(&t0, xy);                          /* 1: X^2,Y^2 */
#else
    fp2_sqr_8x1x1w(&t0, xy);                          /* 1: X^2,Y^2 */
#endif
    mp_add8x1w(&t1.re, &t0.re, &t0.re);
    mp_add8x1w(&t1.im, &t0.im, &t0.im);                         /* 2: 2X^2,2Y^2 */
    /* V: S2<(1.326,1.290)p, so t1<(2.652,2.580)p. */
    // Fp2 slots: tz[0] | t1[1] | tz[2] | t1[3] | tz[4] | t1[5] | tz[6] | t1[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(tz->re.limb[i], idx, t1.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(tz->im.limb[i], idx, t1.im.limb[i]);
        }
    }
    mp_add8x1w(&t2.re, &t1.re, &a.re);
    mp_add8x1w(&t2.im, &t1.im, &a.im);                          /* 3: 2X^2+T,4Y^2 */
#if FP51_LIMBS == 17
    /* X: 2Sx+T -> <2.652p; Y: 4Sy -> <3.304p. */
    fp_condsub_8x1w(&t2.re, &t2.re, P51_X2);
    fp_condsub_8x1w(&t2.im, &t2.im, P51_X2);
#endif
    // Fp2 slots: t2[1] | tz[1] | t2[3] | tz[3] | t2[5] | tz[5] | t2[7] | tz[7].
    {
        const __m512i idx = VSET(6, 14, 4, 12, 2, 10, 0, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t2.re.limb[i], idx, tz->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t2.im.limb[i], idx, tz->im.limb[i]);
        }
    }
    fp2_mul_8x1x1w(&t3, &a, xy);                      /* 4: d=4XY^2,YZ */
    d = t3;
    // Fp2 slots: t0[0] | t3[1] | t0[2] | t3[3] | t0[4] | t3[5] | t0[6] | t3[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t0.re.limb[i], idx, t3.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t0.im.limb[i], idx, t3.im.limb[i]);
        }
    }
    // Fp2 slots: t2[0] | t3[1] | t2[2] | t3[3] | t2[4] | t3[5] | t2[6] | t3[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(t2.re.limb[i], idx, t3.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(t2.im.limb[i], idx, t3.im.limb[i]);
        }
    }
    mp_add8x1w(&t4.re, &a.re, &b.re);
    mp_add8x1w(&t4.im, &a.im, &b.im);                           /* 5: m=3X^2+T,2YZ */
    /* I/III: m<8p -> <6p, 2YZ<4p -> <2p. V: both <4p -> <2p. */
    fp_condsub_8x1w(&t4.re, &t4.re, P51_X2);
    fp_condsub_8x1w(&t4.im, &t4.im, P51_X2);
    // Fp2 slots: t4[0] | t1[1] | t4[2] | t1[3] | t4[4] | t1[5] | t4[6] | t1[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t4.re.limb[i], idx, t1.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t4.im.limb[i], idx, t1.im.limb[i]);
        }
    }
#if FP51_LIMBS == 17
    /* max(a)<2.652p: (2.652+2)^2*p^2<pR, so S4 returns <2p. */
    fp2_sqr4p_8x1x1w(&t1, &a);                               /* 6: m^2,4Y^4 */
#else
    fp2_sqr_8x1x1w(&t1, &a);                               /* 6: m^2,4Y^4 */
#endif
    // Fp2 slots: t3[0] | t1[1] | t3[2] | t1[3] | t3[4] | t1[5] | t3[6] | t1[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t3.re.limb[i], idx, t1.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t3.im.limb[i], idx, t1.im.limb[i]);
        }
    }
    mp_add8x1w(&t3.re, &a.re, &a.re);
    mp_add8x1w(&t3.im, &a.im, &a.im);                           /* 7: 2d,r=8Y^4 */
#if FP51_LIMBS == 17
    fp_condsub_8x1w(&t3.re, &t3.re, P51_X2);
    fp_condsub_8x1w(&t3.im, &t3.im, P51_X2);
#endif
    // Fp2 slots: t3[0] | t1[0] | t3[2] | t1[2] | t3[4] | t1[4] | t3[6] | t1[6].
    {
        const __m512i idx = VSET(7, 15, 5, 13, 3, 11, 1, 9);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t3.re.limb[i], idx, t1.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t3.im.limb[i], idx, t1.im.limb[i]);
        }
    }
    // Fp2 slots: t1[0] | d[0] | t1[2] | d[2] | t1[4] | d[4] | t1[6] | d[6].
    {
        const __m512i idx = VSET(7, 15, 5, 13, 3, 11, 1, 9);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(t1.re.limb[i], idx, d.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(t1.im.limb[i], idx, d.im.limb[i]);
        }
    }
    mp_subadd8x1w(&t2.re, &a.re, &b.re, P51_X2);
    mp_subadd8x1w(&t2.im, &a.im, &b.im, P51_X2);                           /* 8: 2d-m^2,m^2-d */
#if FP51_LIMBS == 17
    fp_condsub_8x1w(&t2.re, &t2.re, P51_X2);
    fp_condsub_8x1w(&t2.im, &t2.im, P51_X2);
#endif
    // Fp2 slots: tz[0] | d[0] | tz[2] | d[2] | tz[4] | d[4] | tz[6] | d[6].
    {
        const __m512i idx = VSET(7, 15, 5, 13, 3, 11, 1, 9);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(tz->re.limb[i], idx, d.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(tz->im.limb[i], idx, d.im.limb[i]);
        }
    }
    // Fp2 slots: tz[0] | t2[0] | tz[2] | t2[2] | tz[4] | t2[4] | tz[6] | t2[6].
    {
        const __m512i idx = VSET(7, 15, 5, 13, 3, 11, 1, 9);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(tz->re.limb[i], idx, t2.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(tz->im.limb[i], idx, t2.im.limb[i]);
        }
    }
    mp_add8x1w(&t5.re, &a.re, &b.re);
    mp_add8x1w(&t5.im, &a.im, &b.im);                       /* 9: 2T<4p; 3d-m^2<8p (V: <4p) */
    // Fp2 slots: t3[1] | t4[0] | t3[3] | t4[2] | t3[5] | t4[4] | t3[7] | t4[6].
    {
        const __m512i idx = VSET(6, 15, 4, 13, 2, 11, 0, 9);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t3.re.limb[i], idx, t4.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t3.im.limb[i], idx, t4.im.limb[i]);
        }
    }
    /* I/III: at most 6p by 8p, with 2*6*8*p<R; both outputs <2p. */
    fp2_mul_8x1x1w(&t5, &a, &t5);                          /* 10: T',m(d-X') */
    // Fp2 slots: t2[1] | t5[1] | t2[3] | t5[3] | t2[5] | t5[5] | t2[7] | t5[7].
    {
        const __m512i idx = VSET(6, 14, 4, 12, 2, 10, 0, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(t2.re.limb[i], idx, t5.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(t2.im.limb[i], idx, t5.im.limb[i]);
        }
    }
    // Fp2 slots: d[0] | t3[1] | d[2] | t3[3] | d[4] | t3[5] | d[6] | t3[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(d.re.limb[i], idx, t3.re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(d.im.limb[i], idx, t3.im.limb[i]);
        }
    }
#if FP51_LIMBS == 17
    mp_subadd8x1w(&result_xy.re, &a.re, &b.re, P51_X2);
    mp_subadd8x1w(&result_xy.im, &a.im, &b.im, P51_X2);        /* X',Y' <4p */
#else
    /* a<4p and b<4p; keep the accumulated differences until output. */
    mp_subadd8x1w(&result_xy.re, &a.re, &b.re, P51_X4);
    mp_subadd8x1w(&result_xy.im, &a.im, &b.im, P51_X4);        /* X',Y' <8p */
    fp_condsub_8x1w(&result_xy.re, &result_xy.re, P51_X4);
    fp_condsub_8x1w(&result_xy.im, &result_xy.im, P51_X4);
#endif
    fp_condsub_8x1w(&result_xy.re, &result_xy.re, P51_X2);
    fp_condsub_8x1w(&result_xy.im, &result_xy.im, P51_X2);
    // Fp2 slots: t5[0] | t4[1] | t5[2] | t4[3] | t5[4] | t4[5] | t5[6] | t4[7].
    {
        const __m512i idx = VSET(7, 14, 5, 12, 3, 10, 1, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_tz.re.limb[i] = _mm512_permutex2var_epi64(t5.re.limb[i], idx, t4.re.limb[i]);
            result_tz.im.limb[i] = _mm512_permutex2var_epi64(t5.im.limb[i], idx, t4.im.limb[i]);
        }
    }             /* 12: T',Z'; <2p */
    // Restore the special infinity coordinates before writing out (outputs may alias inputs).
    for (int i = 0; i < FP51_LIMBS; i++) {
        result_xy.re.limb[i] = VMBLEND(xmask, result_xy.re.limb[i], xy->re.limb[i]);
        result_xy.im.limb[i] = VMBLEND(xmask, result_xy.im.limb[i], xy->im.limb[i]);
        result_tz.re.limb[i] = VMBLEND(zmask, result_tz.re.limb[i], tz->re.limb[i]);
        result_tz.im.limb[i] = VMBLEND(zmask, result_tz.im.limb[i], tz->im.limb[i]);
    }
    *out_xy = result_xy;
    *out_tz = result_tz;
}
#endif

#if !HD_RADIX52
static void
jac_to_ws(vfp2_t *out_xy, vfp2_t *out_tz, vfp2_t *ao3,
          const vfp2_t *xy, const vfp2_t *tz, const vfp2_t *A, const fp8_t *inv3, const vfp2_t *one)
{
    vfp2_t z2, shifted_x, za, a, b, t;
    vfp2_t result_xy, result_tz;
    /* A and inv3 are <2p: T<4p^2<pR, so REDC already gives ao3<2p. */
    fpmul_mont_8x1w(&ao3->re, &A->re, inv3);
    fpmul_mont_8x1w(&ao3->im, &A->im, inv3);
    // Fp2 slots: tz[1] | tz[3] | tz[1] | tz[3] | tz[5] | tz[7] | tz[5] | tz[7].
    {
        const __m512i idx = VSET(6, 4, 6, 4, 2, 0, 2, 0);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(tz->re.limb[i], idx, tz->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(tz->im.limb[i], idx, tz->im.limb[i]);
        }
    }
#if FP51_LIMBS == 17
    fp2_sqr2p_8x1x1w(&z2, &a);
#else
    fp2_sqr_8x1x1w(&z2, &a);
#endif
    fp2_mul_8x1x1w(&shifted_x, &z2, ao3);
    // Fp2 slots: xy[0] | xy[2] | xy[0] | xy[2] | xy[4] | xy[6] | xy[4] | xy[6].
    {
        const __m512i idx = VSET(7, 5, 7, 5, 3, 1, 3, 1);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(xy->re.limb[i], idx, xy->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(xy->im.limb[i], idx, xy->im.limb[i]);
        }
    }
    mp2_add_8x1x1w(&shifted_x, &shifted_x, &a);
    fp_condsub_8x1w(&shifted_x.re, &shifted_x.re, P51_X2);
    fp_condsub_8x1w(&shifted_x.im, &shifted_x.im, P51_X2);
    // Fp2 slots: z2[0] | z2[1] | ao3[0] | ao3[1] | z2[4] | z2[5] | ao3[4] | ao3[5].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(z2.re.limb[i], idx, ao3->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(z2.im.limb[i], idx, ao3->im.limb[i]);
        }
    }
    // Fp2 slots: z2[0] | z2[1] | A[0] | A[1] | z2[4] | z2[5] | A[4] | A[5].
    {
        const __m512i idx = VSET(7, 6, 15, 14, 3, 2, 11, 10);
        for (int i = 0; i < FP51_LIMBS; i++) {
            b.re.limb[i] = _mm512_permutex2var_epi64(z2.re.limb[i], idx, A->re.limb[i]);
            b.im.limb[i] = _mm512_permutex2var_epi64(z2.im.limb[i], idx, A->im.limb[i]);
        }
    }
    fp2_mul_8x1x1w(&za, &a, &b);                           /* Z^4 | A^2/3, per four-slot half */
    // Fp2 slots: za[2] | za[3] | za[2] | za[3] | za[6] | za[7] | za[6] | za[7].
    {
        const __m512i idx = VSET(5, 4, 5, 4, 1, 0, 1, 0);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(za.re.limb[i], idx, za.re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(za.im.limb[i], idx, za.im.limb[i]);
        }
    }
    // Raw subtraction requires output distinct from the second operand.
    mp_subadd8x1w(&b.re, &one->re, &a.re, P51_X2);
    mp_subadd8x1w(&b.im, &one->im, &a.im, P51_X2);             /* a=1-A^2/3 <4p */
    a = b;
    fp2_mul_8x1x1w(&t, &za, &a);                           /* slots 0/1/4/5 hold T */
    // Fp2 slots: shifted_x[0] | xy[1] | shifted_x[1] | xy[3] | shifted_x[4] | xy[5] | shifted_x[5] | xy[7].
    {
        const __m512i idx = VSET(7, 14, 6, 12, 3, 10, 2, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_xy.re.limb[i] = _mm512_permutex2var_epi64(shifted_x.re.limb[i], idx, xy->re.limb[i]);
            result_xy.im.limb[i] = _mm512_permutex2var_epi64(shifted_x.im.limb[i], idx, xy->im.limb[i]);
        }
    }
    // Fp2 slots: t[0] | tz[1] | t[1] | tz[3] | t[4] | tz[5] | t[5] | tz[7].
    {
        const __m512i idx = VSET(7, 14, 6, 12, 3, 10, 2, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_tz.re.limb[i] = _mm512_permutex2var_epi64(t.re.limb[i], idx, tz->re.limb[i]);
            result_tz.im.limb[i] = _mm512_permutex2var_epi64(t.im.limb[i], idx, tz->im.limb[i]);
        }
    }
    *out_xy = result_xy;
    *out_tz = result_tz;
}
#endif

#if !HD_RADIX52
static void
jac_from_ws(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz,
            const vfp2_t *ao3)
{
    vfp2_t z2, delta, a, x;
    const vfp2_t zero = {0};
    vfp2_t result_xy, result_tz;
    // Fp2 slots: tz[1] | tz[3] | tz[1] | tz[3] | tz[5] | tz[7] | tz[5] | tz[7].
    {
        const __m512i idx = VSET(6, 4, 6, 4, 2, 0, 2, 0);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(tz->re.limb[i], idx, tz->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(tz->im.limb[i], idx, tz->im.limb[i]);
        }
    }
#if FP51_LIMBS == 17
    fp2_sqr2p_8x1x1w(&z2, &a);
#else
    fp2_sqr_8x1x1w(&z2, &a);
#endif
    fp2_mul_8x1x1w(&delta, &z2, ao3);
    // Fp2 slots: xy[0] | xy[2] | xy[0] | xy[2] | xy[4] | xy[6] | xy[4] | xy[6].
    {
        const __m512i idx = VSET(7, 5, 7, 5, 3, 1, 3, 1);
        for (int i = 0; i < FP51_LIMBS; i++) {
            a.re.limb[i] = _mm512_permutex2var_epi64(xy->re.limb[i], idx, xy->re.limb[i]);
            a.im.limb[i] = _mm512_permutex2var_epi64(xy->im.limb[i], idx, xy->im.limb[i]);
        }
    }
    mp2_subadd2p_8x1x1w(&x, &a, &delta);
    fp_condsub_8x1w(&x.re, &x.re, P51_X2);
    fp_condsub_8x1w(&x.im, &x.im, P51_X2);
    // Fp2 slots: x[0] | xy[1] | x[1] | xy[3] | x[4] | xy[5] | x[5] | xy[7].
    {
        const __m512i idx = VSET(7, 14, 6, 12, 3, 10, 2, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_xy.re.limb[i] = _mm512_permutex2var_epi64(x.re.limb[i], idx, xy->re.limb[i]);
            result_xy.im.limb[i] = _mm512_permutex2var_epi64(x.im.limb[i], idx, xy->im.limb[i]);
        }
    }
    // Fp2 slots: zero[0] | tz[1] | zero[0] | tz[3] | zero[4] | tz[5] | zero[4] | tz[7].
    {
        const __m512i idx = VSET(7, 14, 7, 12, 3, 10, 3, 8);
        for (int i = 0; i < FP51_LIMBS; i++) {
            result_tz.re.limb[i] = _mm512_permutex2var_epi64(zero.re.limb[i], idx, tz->re.limb[i]);
            result_tz.im.limb[i] = _mm512_permutex2var_epi64(zero.im.limb[i], idx, tz->im.limb[i]);
        }
    }
    *out_xy = result_xy;
    *out_tz = result_tz;
}
#endif

#if !HD_RADIX52
void
schedule_dbl_iter(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz,
                         const vfp2_t *A, const fp8_t *inv3, const vfp2_t *one, unsigned n)
{
    *out_xy = *xy;
    *out_tz = *tz;
    /* Keep the common iteration signature used by the comparison harness. */
    (void)inv3;
    (void)one;
    for (unsigned i = 0; i < n; ++i)
        schedule_dbl(out_xy, out_tz, out_xy, out_tz, A);
}
#endif

#if !HD_RADIX52
void
schedule_dblw_iter(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz,
                          const vfp2_t *A, const fp8_t *inv3, const vfp2_t *one, unsigned n)
{
    if (n == 0) {
        *out_xy = *xy;
        *out_tz = *tz;
        return;
    }
    vfp2_t ao3;
    jac_to_ws(out_xy, out_tz, &ao3, xy, tz, A, inv3, one);
    for (unsigned i = 0; i < n; ++i)
        schedule_dblw(out_xy, out_tz, out_xy, out_tz);
    jac_from_ws(out_xy, out_tz, out_xy, out_tz, &ao3);
}
#endif

#if !HD_RADIX52
void
schedule_double(vfp2_t *out_xy, vfp2_t *out_tz, const vfp2_t *xy, const vfp2_t *tz,
                           const vfp2_t *A, const fp8_t *inv3, const vfp2_t *one, unsigned n)
{
    if (n == 0) {
        *out_xy = *xy;
        *out_tz = *tz;
    } else if (n == 1)
        schedule_dbl(out_xy, out_tz, xy, tz, A);
    else
        schedule_dblw_iter(out_xy, out_tz, xy, tz, A, inv3, one, n);
}
#endif

#if !HD_RADIX52
void
schedule_add(fp8_t *U, fp8_t *V, fp8_t *W,
                               const fp8_t *PX, const fp8_t *PY, const fp8_t *PZ,
                               const fp8_t *QX, const fp8_t *QY, const fp8_t *QZ,
                               const fp8_t *A)
{
    fp8_t t0, t1, t2, t3, t4, t5, t6;

#if FP51_LIMBS == 17
    fp2_sqr2p_4x2x1w(&t0, PZ);           /* 1: ZP^2 */
#else
    fp2_sqr_4x2x1w(&t0, PZ);           /* 1: ZP^2 */
#endif
#if FP51_LIMBS == 17
    fp2_sqr2p_4x2x1w(&t1, QZ);           /* 2: ZQ^2 */
#else
    fp2_sqr_4x2x1w(&t1, QZ);           /* 2: ZQ^2 */
#endif
    fp2_mul_4x2x1w(&t2, PX, &t1);      /* 3: XP ZQ^2 */
    fp2_mul_4x2x1w(&t3, QX, &t0);      /* 4: XQ ZP^2 */
    fp2_mul_4x2x1w(&t4, PY, QZ);       /* 5: YP ZQ */
    fp2_mul_4x2x1w(&t5, PZ, QY);       /* 6: ZP YQ */
    fp2_mul_4x2x1w(&t5, &t5, &t0);     /* 7: ZP^3 YQ */
    fp2_mul_4x2x1w(&t4, &t4, &t1);     /* 8: YP ZQ^3 */
    fp2_mul_4x2x1w(&t0, &t0, &t1);     /* 9: ZP^2 ZQ^2 */
    fp2_mul_4x2x1w(&t6, &t4, &t5);     /* 10: YP YQ ZP^3 ZQ^3 */
#if FP51_LIMBS == 17
    fp2_sqr2p_4x2x1w(&t4, &t4);          /* 11 */
#else
    fp2_sqr_4x2x1w(&t4, &t4);          /* 11 */
#endif
#if FP51_LIMBS == 17
    fp2_sqr2p_4x2x1w(&t5, &t5);          /* 12 */
#else
    fp2_sqr_4x2x1w(&t5, &t5);          /* 12 */
#endif
    mp_add8x1w(&t4, &t4, &t5);            /* 13: YP^2 ZQ^6 + YQ^2 ZP^6, <4p */
    mp_add8x1w(&t5, &t2, &t3);            /* 14: XP ZQ^2 + XQ ZP^2, <4p */
    mp_add8x1w(V, &t6, &t6);              /* 15: V, <4p */
    fp_condsub_8x1w(V, V, P51_X2);
    fp2_mul_4x2x1w(&t1, A, &t0);       /* 17: A ZP^2 ZQ^2, <2p */
    mp_add8x1w(&t1, &t5, &t1);            /* 18: gamma, <6p */
    mp_subadd8x1w(&t3, &t2, &t3, P51_X2); /* 19: lambda, <4p */
#if FP51_LIMBS == 17
    fp2_sqr4p_4x2x1w(&t3, &t3);          /* 20: lambda^2, <(2.304,2.159)p */
#else
    fp2_sqr_4x2x1w(&t3, &t3);          /* 20: lambda^2, <2p */
#endif
    fp2_mul_4x2x1w(W, &t3, &t0);       /* 21: W */
    fp2_mul_4x2x1w(&t1, &t1, &t3);     /* 22: gamma lambda^2, <2p */
    mp_subadd8x1w(U, &t4, &t1, P51_X2);        /* 23: U, <6p */
    fp_condsub_8x1w(U, U, P51_X4);
    fp_condsub_8x1w(U, U, P51_X2);
}
#endif

#if !HD_RADIX52
static void
pack4(fp8_t *out, const fp2_vec_t values[LANES])
{
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        out->limb[limb] = _mm512_set_epi64(
            values[0].im[limb], values[0].re[limb],
            values[1].im[limb], values[1].re[limb],
            values[2].im[limb], values[2].re[limb],
            values[3].im[limb], values[3].re[limb]);
    }
}
#endif

#if !HD_RADIX52
static void
unpack4(fp2_t out[LANES], const fp8_t *in)
{
    fp2_vec_t values[LANES];
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        uint64_t words[8];
        _mm512_storeu_si512(words, in->limb[limb]);
        for (int lane = 0; lane < LANES; lane++) {
            values[lane].re[limb] = words[6 - 2 * lane];
            values[lane].im[limb] = words[7 - 2 * lane];
        }
    }
    for (int lane = 0; lane < LANES; lane++) {
        fp2_51to64(&out[lane], &values[lane]);
    }
}
#endif

#if !HD_RADIX52
static void
pack_jacobian(jac_pack_t *out, const jac_point_t points[LANES])
{
    fp2_vec_t x[LANES], y[LANES], z[LANES];
    for (int lane = 0; lane < LANES; lane++) {
        fp2_64to51(&x[lane], &points[lane].x);
        fp2_64to51(&y[lane], &points[lane].y);
        fp2_64to51(&z[lane], &points[lane].z);
    }
    pack4(&out->X, x);
    pack4(&out->Y, y);
    pack4(&out->Z, z);
}
#endif

#if !HD_RADIX52
static int
compare_jacobian(const char *label, const jac_pack_t *got,
                 const jac_point_t want[LANES], int index)
{
    fp2_t x[LANES], y[LANES], z[LANES];
    unpack4(x, &got->X);
    unpack4(y, &got->Y);
    unpack4(z, &got->Z);
    for (int lane = 0; lane < LANES; lane++) {
        jac_point_t point = { .x = x[lane], .y = y[lane], .z = z[lane] };
        /* Reject zero triples: cross-multiplication alone would accept them. */
        if ((fp2_is_zero(&point.x) && fp2_is_zero(&point.y) && fp2_is_zero(&point.z)) ||
            !is_jac_equal(&point, &want[lane]) ||
            (!!fp2_is_zero(&point.z) != !!fp2_is_zero(&want[lane].z))) {
            fprintf(stderr, "%s mismatch index=%d lane=%d\n", label, index, lane);
            return 0;
        }
    }
    return 1;
}
#endif

#if !HD_RADIX52
static void
finish_fixture(schedule_fixture_t *fixture)
{
    for (int lane = 0; lane < LANES; lane++) {
        fp2_t a24, c24;
        fp2_64to51(&fixture->x[lane], &fixture->affine[lane].x);
        fp2_64to51(&fixture->y[lane], &fixture->affine[lane].y);
        fp2_64to51(&fixture->one[lane], &fixture->affine[lane].z);
        fp2_64to51(&fixture->A[lane], &fixture->curve[lane].A);
        {
        fp_set_small(&(&c24)->re, (2));
            fp_set_small(&(&c24)->im, (0));
    }
        fp2_add(&a24, &fixture->curve[lane].A, &c24);
        {
        fp_set_small(&(&c24)->re, (4));
            fp_set_small(&(&c24)->im, (0));
    }
        fp2_64to51(&fixture->A24[lane], &a24);
        fp2_64to51(&fixture->C24[lane], &c24);
    }
}
#endif

#if !HD_RADIX52
static int
schedule_fixture(schedule_fixture_t *fixture, int nonzero_A)
{
    fixture->name = nonzero_A ? "nonzero_A" : "E0_even_basis";
    for (int lane = 0; lane < LANES; lane++) {
        fixture->curve[lane] = CURVE_E0;
        if (!nonzero_A) {
            ec_point_t point = (lane & 1) ? BASIS_EVEN.Q : BASIS_EVEN.P;
            lift_point(&fixture->affine[lane], &point, &fixture->curve[lane]);
            if (lane >= 2) {
                fp2_neg(&fixture->affine[lane].y, &fixture->affine[lane].y);
            }
        } else {
            fp2_t square, rhs, check;
            {
        fp_set_small(&(&fixture->curve[lane].A)->re, (5 + 2 * lane));
            fp_set_small(&(&fixture->curve[lane].A)->im, (1 + lane));
    }
            fp2_set_one(&fixture->curve[lane].C);
            int found = 0;
            for (unsigned candidate = 2; candidate < 512; candidate++) {
                {
        fp_set_small(&(&fixture->affine[lane].x)->re, (candidate));
            fp_set_small(&(&fixture->affine[lane].x)->im, (3 + lane));
    }
                fp2_sqr(&square, &fixture->affine[lane].x);
                fp2_mul(&rhs, &square, &fixture->curve[lane].A);
                fp2_mul(&square, &square, &fixture->affine[lane].x);
                fp2_add(&rhs, &rhs, &square);
                fp2_add(&rhs, &rhs, &fixture->affine[lane].x);
                if (!fp2_is_zero(&rhs) && fp2_is_square(&rhs)) {
                    fixture->affine[lane].y = rhs;
                    fp2_sqrt(&fixture->affine[lane].y);
                    fp2_sqr(&check, &fixture->affine[lane].y);
                    if (!fp2_is_equal(&check, &rhs)) {
                        return 0;
                    }
                    fp2_set_one(&fixture->affine[lane].z);
                    found = 1;
                    break;
                }
            }
            if (!found) {
                return 0;
            }
        }
    }
    finish_fixture(fixture);
    return 1;
}
#endif

#if !HD_RADIX52
static void
rescale_points(jac_point_t out[LANES], const schedule_fixture_t *fixture, unsigned round)
{
    for (int lane = 0; lane < LANES; lane++) {
        fp2_t z, z2, z3;
        if (round == 0) {
            fp2_set_one(&z);
        } else {
            {
        fp_set_small(&(&z)->re, (2 + lane + round));
            fp_set_small(&(&z)->im, (lane + round));
    }
        }
        fp2_sqr(&z2, &z);
        fp2_mul(&z3, &z2, &z);
        fp2_mul(&out[lane].x, &fixture->affine[lane].x, &z2);
        fp2_mul(&out[lane].y, &fixture->affine[lane].y, &z3);
        out[lane].z = z;
    }
}
#endif

#if !HD_RADIX52
static void
to_four(vfp2_t *xy, vfp2_t *tz, const jac_pack_t *in)
{
    const __m512i re = VSET(6, 14, 4, 12, 2, 10, 0, 8);
    const __m512i im = VSET(7, 15, 5, 13, 3, 11, 1, 9);
    const __m512i zr = VSET(0, 6, 0, 4, 0, 2, 0, 0);
    const __m512i zi = VSET(0, 7, 0, 5, 0, 3, 0, 1);
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        xy->re.limb[limb] = _mm512_permutex2var_epi64(in->X.limb[limb], re, in->Y.limb[limb]);
        xy->im.limb[limb] = _mm512_permutex2var_epi64(in->X.limb[limb], im, in->Y.limb[limb]);
        tz->re.limb[limb] = _mm512_maskz_permutexvar_epi64(0x55, zr, in->Z.limb[limb]);
        tz->im.limb[limb] = _mm512_maskz_permutexvar_epi64(0x55, zi, in->Z.limb[limb]);
    }
}
#endif

#if !HD_RADIX52
static void
from_four(jac_pack_t *out, const vfp2_t *xy, const vfp2_t *tz)
{
    const __m512i x = VSET(15, 7, 13, 5, 11, 3, 9, 1);
    const __m512i yz = VSET(14, 6, 12, 4, 10, 2, 8, 0);
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        out->X.limb[limb] = _mm512_permutex2var_epi64(xy->re.limb[limb], x, xy->im.limb[limb]);
        out->Y.limb[limb] = _mm512_permutex2var_epi64(xy->re.limb[limb], yz, xy->im.limb[limb]);
        out->Z.limb[limb] = _mm512_permutex2var_epi64(tz->re.limb[limb], yz, tz->im.limb[limb]);
    }
}
#endif

#if !HD_RADIX52
static void
init_curves(vfp2_t *A, fp8_t *inv3, vfp2_t *one, const schedule_fixture_t *fixture)
{
    fp2_t three;
    fp2_vec_t third;
    fp2_set_zero(&three);
    fp_set_small(&three.re, 3);
    fp_inv(&three.re);
    fp2_64to51(&third, &three);
    for (int i = 0; i < FP51_LIMBS; ++i) {
        inv3->limb[i] = VSET1(third.re[i]);
        one->re.limb[i] = VSET1(R51[i]);
        one->im.limb[i] = VZERO;
        A->re.limb[i] = VSET(fixture->A[0].re[i], fixture->A[1].re[i],
                            fixture->A[0].re[i], fixture->A[1].re[i],
                            fixture->A[2].re[i], fixture->A[3].re[i],
                            fixture->A[2].re[i], fixture->A[3].re[i]);
        A->im.limb[i] = VSET(fixture->A[0].im[i], fixture->A[1].im[i],
                            fixture->A[0].im[i], fixture->A[1].im[i],
                            fixture->A[2].im[i], fixture->A[3].im[i],
                            fixture->A[2].im[i], fixture->A[3].im[i]);
    }
}
#endif

#if !HD_RADIX52
static void
add_modulus_representative(fp8_t *value)
{
    uint64_t words[FP51_LIMBS][8];
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        _mm512_storeu_si512(words[limb], value->limb[limb]);
    }
    for (int lane = 0; lane < 8; lane++) {
        int compare = 0;
        for (int limb = FP51_LIMBS - 1; limb >= 0 && compare == 0; limb--) {
            compare = (words[limb][lane] > P51[limb]) - (words[limb][lane] < P51[limb]);
        }
        if (compare >= 0) {
            int64_t borrow = 0;
            for (int limb = 0; limb < FP51_LIMBS; limb++) {
                int64_t difference = (int64_t)words[limb][lane] - (int64_t)P51[limb] - borrow;
                borrow = difference < 0;
                words[limb][lane] = (uint64_t)(difference + (borrow << FP51_RADIX));
            }
        }
        uint64_t carry = 0;
        for (int limb = 0; limb < FP51_LIMBS; limb++) {
            const uint64_t sum = words[limb][lane] + P51[limb] + carry;
            words[limb][lane] = sum & FP51_MASK;
            carry = sum >> FP51_RADIX;
        }
    }
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        value->limb[limb] = _mm512_loadu_si512(words[limb]);
    }
}
#endif

#if !HD_RADIX52
static int
check_fp8_range(const fp8_t *value)
{
    uint64_t words[FP51_LIMBS][8];
    for (int limb = 0; limb < FP51_LIMBS; limb++) {
        _mm512_storeu_si512(words[limb], value->limb[limb]);
        for (int lane = 0; lane < 8; lane++) {
            if (words[limb][lane] > FP51_MASK) return 0;
        }
    }
    for (int lane = 0; lane < 8; lane++) {
        int compare = 0;
        for (int limb = FP51_LIMBS - 1; limb >= 0 && compare == 0; limb--) {
            compare = (words[limb][lane] > P51_X2[limb]) -
                      (words[limb][lane] < P51_X2[limb]);
        }
        if (compare >= 0) return 0;
    }
    return 1;
}
#endif

#if !HD_RADIX52
static int
check_doubling(const schedule_fixture_t *fixture)
{
    const unsigned counts[] = { 0, 1, 2, 3, 7, 31 };
    const double_iter_fn methods[] = {
        schedule_dbl_iter, schedule_dblw_iter, schedule_double,
        gluing_dblw_iter
    };
    const char *names[] = {
        "VectorizedBatchedDBLIter", "VectorizedBatchedDBLWIter", "VectorizedBatchedDoubleIter",
        "production gluing_dblw_iter"
    };
    for (unsigned scenario = 0; scenario < 12; scenario++) {
        const unsigned scale = scenario < 3 ? scenario : 1;
        const int special = scenario >= 4;
        const int dirty = scenario == 3 || (special && (scenario & 1));
        vfp2_t curve_A, one;
        fp8_t inv3;
        jac_point_t input[LANES];
        jac_pack_t packed, output;
        vfp2_t xy, tz;
        init_curves(&curve_A, &inv3, &one, fixture);
        rescale_points(input, fixture, scale);
        if (special) {
            /* Rotate both infinity encodings and the rational 2-torsion
             * point through every lane to catch incorrect restore masks.
             * The remaining finite point detects leakage between lanes. */
            const unsigned first = (scenario - 4) / 2;
            jac_point_t *inf0 = &input[first];
            jac_point_t *inf1 = &input[(first + 1) % LANES];
            jac_point_t *torsion = &input[(first + 2) % LANES];
            fp2_set_zero(&inf0->x);
            fp2_set_one(&inf0->y);
            fp2_set_zero(&inf0->z);
            fp2_set_one(&inf1->x);
            fp2_set_one(&inf1->y);
            fp2_set_zero(&inf1->z);
            fp2_set_zero(&torsion->x);
            fp2_set_zero(&torsion->y);
            fp2_set_one(&torsion->z);
        }
        pack_jacobian(&packed, input);
        to_four(&xy, &tz, &packed);
        if (dirty) {
            /* Exercise both matching and mixed 0/p encodings of Fp2 zero. */
            add_modulus_representative(&xy.re);
            add_modulus_representative(&tz.im);
            if ((scenario & 2) == 0) {
                add_modulus_representative(&xy.im);
                add_modulus_representative(&tz.re);
            }
            add_modulus_representative(&curve_A.re);
            add_modulus_representative(&curve_A.im);
        }
        from_four(&output, &xy, &tz);
        if (!compare_jacobian("four-point packing roundtrip", &output, input, (int)scale)) {
            return 0;
        }
        for (size_t n_index = 0; n_index < sizeof(counts) / sizeof(counts[0]); n_index++) {
            const unsigned n = counts[n_index];
            jac_point_t want[LANES];
            memcpy(want, input, sizeof(want));
            for (unsigned j = 0; j < n; j++) {
                for (int lane = 0; lane < LANES; lane++) {
                    DBL(&want[lane], &want[lane], &fixture->curve[lane]);
                }
            }
            for (size_t method = 0; method < sizeof(methods) / sizeof(methods[0]); method++) {
                for (int alias = 0; alias < 2; alias++) {
                    vfp2_t result_xy = xy, result_tz = tz;
                    methods[method](&result_xy, &result_tz,
                                    alias ? &result_xy : &xy,
                                    alias ? &result_tz : &tz,
                                    &curve_A, &inv3, &one, n);
                    if (!check_fp8_range(&result_xy.re) || !check_fp8_range(&result_xy.im) ||
                        !check_fp8_range(&result_tz.re) || !check_fp8_range(&result_tz.im)) {
                        fprintf(stderr, "%s output range scenario=%u n=%u alias=%d\n",
                                names[method], scenario, n, alias);
                        return 0;
                    }
                    from_four(&output, &result_xy, &result_tz);
                    if (!compare_jacobian(names[method], &output, want, (int)n)) {
                        fprintf(stderr, "fixture=%s scenario=%u scale=%u alias=%d special=%d dirty=%d\n",
                                fixture->name, scenario, scale, alias, special, dirty);
                        return 0;
                    }
                }
            }
        }
    }
    return 1;
}
#endif

#if !HD_RADIX52
static void
prepare_add_components(add_components_input_t *packed, jac_point_t P[LANES],
                       jac_point_t Q[LANES], ec_curve_t curves[LANES],
                       const schedule_fixture_t *fixture, unsigned round, int shared_Q)
{
    schedule_fixture_t pfixture = *fixture, qfixture;
    if (shared_Q) {
        /* The paper's two curves and two repeated Q operands, with four
         * different P points. The general case uses four different curves. */
        for (int lane = 2; lane < LANES; lane++) {
            pfixture.curve[lane] = pfixture.curve[lane - 2];
            pfixture.A[lane] = pfixture.A[lane - 2];
            pfixture.affine[lane] = pfixture.affine[lane - 2];
            fp2_neg(&pfixture.affine[lane].y, &pfixture.affine[lane].y);
        }
    }
    qfixture = pfixture;
    for (int lane = 0; lane < LANES; lane++) {
        const int source = shared_Q ? lane % 2 : lane;
        curves[lane] = pfixture.curve[lane];
        DBL(&qfixture.affine[lane], &pfixture.affine[source], &curves[lane]);
    }
    rescale_points(P, &pfixture, round);
    rescale_points(Q, &qfixture, round + 4);
    if (shared_Q) {
        Q[2] = Q[0];
        Q[3] = Q[1];
    }
    pack_jacobian(&packed->P, P);
    pack_jacobian(&packed->Q, Q);
    pack4(&packed->A, pfixture.A);
    if (round & 1U) {
        add_modulus_representative(&packed->P.X);
        add_modulus_representative(&packed->P.Y);
        add_modulus_representative(&packed->P.Z);
        add_modulus_representative(&packed->Q.X);
        add_modulus_representative(&packed->Q.Y);
        add_modulus_representative(&packed->Q.Z);
        add_modulus_representative(&packed->A);
    }
}
#endif

#if !HD_RADIX52
static int
components_in_range(const fp8_t *value)
{
    uint64_t limbs[FP51_LIMBS][8];
    for (int i = 0; i < FP51_LIMBS; i++) {
        _mm512_storeu_si512(limbs[i], value->limb[i]);
        for (int lane = 0; lane < 8; lane++)
            if (limbs[i][lane] > FP51_MASK)
                return 0;
    }
    for (int lane = 0; lane < 8; lane++) {
        int cmp = 0;
        for (int i = FP51_LIMBS - 1; i >= 0 && cmp == 0; i--)
            cmp = (limbs[i][lane] > P51_X2[i]) - (limbs[i][lane] < P51_X2[i]);
        if (cmp >= 0)
            return 0;
    }
    return 1;
}
#endif

#if !HD_RADIX52
static int
check_add_components(const schedule_fixture_t *fixture)
{
    const add_components_fn methods[] = {
        jac_addcomponents_4x2x1w, schedule_add
    };
    const char *names[] = { "POKE ADDComponents", "Alg11 ADDComponents" };
    for (int shared_Q = 0; shared_Q < 2; shared_Q++) {
        for (unsigned round = 0; round < 8; round++) {
            jac_point_t P[LANES], Q[LANES];
            ec_curve_t curves[LANES];
            add_components_input_t in;
            add_components_t want[LANES];
            prepare_add_components(&in, P, Q, curves, fixture, round, shared_Q);
            for (int lane = 0; lane < LANES; lane++)
                jac_to_xz_add_components(&want[lane], &P[lane], &Q[lane], &curves[lane]);
            for (unsigned method = 0; method < sizeof(methods) / sizeof(methods[0]); method++) {
                fp8_t U, V, W;
                fp2_t u[LANES], v[LANES], w[LANES];
                methods[method](&U, &V, &W, &in.P.X, &in.P.Y, &in.P.Z,
                                &in.Q.X, &in.Q.Y, &in.Q.Z, &in.A);
                if (!components_in_range(&U) || !components_in_range(&V) || !components_in_range(&W)) {
                    fprintf(stderr, "%s output outside [0,2p) fixture=%s round=%u shared_Q=%d\n",
                            names[method], fixture->name, round, shared_Q);
                    return 0;
                }
                unpack4(u, &U);
                unpack4(v, &V);
                unpack4(w, &W);
                for (int lane = 0; lane < LANES; lane++) {
                    if (!fp2_is_equal(&u[lane], &want[lane].u) ||
                        !fp2_is_equal(&v[lane], &want[lane].v) ||
                        !fp2_is_equal(&w[lane], &want[lane].w)) {
                        fprintf(stderr, "%s scalar mismatch fixture=%s round=%u shared_Q=%d lane=%d\n",
                                names[method], fixture->name, round, shared_Q, lane);
                        return 0;
                    }
                    jac_point_t sum, difference, negQ = Q[lane];
                    ec_point_t plus, minus;
                    fp2_neg(&negQ.y, &negQ.y);
                    ADD(&sum, &P[lane], &Q[lane], &curves[lane]);
                    ADD(&difference, &P[lane], &negQ, &curves[lane]);
                    fp2_sub(&plus.x, &u[lane], &v[lane]);
                    fp2_add(&minus.x, &u[lane], &v[lane]);
                    plus.z = minus.z = w[lane];
                    if (!is_jac_xz_equal(&sum, &plus) || !is_jac_xz_equal(&difference, &minus)) {
                        fprintf(stderr, "%s P+/-Q mismatch fixture=%s round=%u shared_Q=%d lane=%d\n",
                                names[method], fixture->name, round, shared_Q, lane);
                        return 0;
                    }
                }
            }
        }
    }
    return 1;
}
#endif

#if !HD_RADIX52
static void
pack_xz(fp8_t *X, fp8_t *Z, const jac_point_t points[LANES])
{
    fp2_vec_t x[LANES], z[LANES];
    for (int lane = 0; lane < LANES; lane++) {
        fp2_t z2;
        fp2_sqr(&z2, &points[lane].z);
        fp2_64to51(&x[lane], &points[lane].x);
        fp2_64to51(&z[lane], &z2);
    }
    pack4(X, x);
    pack4(Z, z);
}
#endif

#if !HD_RADIX52
static int
compare_xz(const char *label, const fp8_t *X, const fp8_t *Z,
           const jac_point_t want[LANES], int index)
{
    fp2_t x[LANES], z[LANES];
    unpack4(x, X);
    unpack4(z, Z);
    for (int lane = 0; lane < LANES; lane++) {
        ec_point_t point = { .x = x[lane], .z = z[lane] };
        if ((fp2_is_zero(&point.x) && fp2_is_zero(&point.z)) ||
            !is_jac_xz_equal(&want[lane], &point) ||
            (!!fp2_is_zero(&point.z) != !!fp2_is_zero(&want[lane].z))) {
            fprintf(stderr, "%s mismatch index=%d lane=%d\n", label, index, lane);
            return 0;
        }
    }
    return 1;
}
#endif

#if !HD_RADIX52
static int
check_production_doubling(const schedule_fixture_t *fixture)
{
    for (int dirty = 0; dirty < 2; dirty++) {
        jac_point_t points[LANES], next[LANES], doubled[LANES], added[LANES];
        fp8_t X, Z, Xnext, Znext, XD, ZD, A24, C24;
        rescale_points(points, fixture, 2);
        for (int lane = 0; lane < LANES; lane++) {
            DBL(&next[lane], &points[lane], &fixture->curve[lane]);
        }
        pack_xz(&X, &Z, points);
        pack_xz(&Xnext, &Znext, next);
        XD = X;
        ZD = Z;
        pack4(&A24, fixture->A24);
        pack4(&C24, fixture->C24);
        if (dirty) {
            add_modulus_representative(&X);
            add_modulus_representative(&Z);
            add_modulus_representative(&Xnext);
            add_modulus_representative(&Znext);
            add_modulus_representative(&XD);
            add_modulus_representative(&ZD);
            add_modulus_representative(&A24);
            add_modulus_representative(&C24);
        }
        for (int alias = 0; alias < 2; alias++) {
            fp8_t outX = X, outZ = Z;
            STACK_XDBL(&outX, &outZ, alias ? &outX : &X, alias ? &outZ : &Z, &A24, &C24);
            if (!compare_xz("production xDBL", &outX, &outZ, next, dirty)) {
                fprintf(stderr, "fixture=%s alias=%d dirty=%d\n", fixture->name, alias, dirty);
                return 0;
            }
        }
        for (int step = 0; step < 5; step++) {
            for (int lane = 0; lane < LANES; lane++) {
                DBL(&doubled[lane], &points[lane], &fixture->curve[lane]);
                ADD(&added[lane], &points[lane], &next[lane], &fixture->curve[lane]);
            }
            xDBLADD_4x1x2x1w(&X, &Z, &Xnext, &Znext, &XD, &ZD, &A24, &C24);
            if (!compare_xz("xDBLADD doubled", &X, &Z, doubled, step) ||
                !compare_xz("xDBLADD added", &Xnext, &Znext, added, step)) {
                fprintf(stderr, "fixture=%s dirty=%d\n", fixture->name, dirty);
                return 0;
            }
            memcpy(points, doubled, sizeof(points));
            memcpy(next, added, sizeof(next));
            if (dirty) {
                add_modulus_representative(&X);
                add_modulus_representative(&Z);
                add_modulus_representative(&Xnext);
                add_modulus_representative(&Znext);
            }
        }
    }
    return 1;
}
#endif

#if !HD_RADIX52
static int
prepare_job(stack_job_t *job, const schedule_fixture_t *fixture, const char *name,
            const int *strategy, unsigned strategy_size, unsigned e)
{
    if (e == 0 || e > POWER_OF_2) {
        return 0;
    }
    job->fixture = fixture;
    job->strategy_name = name;
    job->strategy = strategy;
    job->e = e;
    job->segments = 0;
    job->doublings = 0;
    while (job->doublings != e - 1) {
        if (job->segments >= strategy_size || job->segments + 1 >= STACK_CAPACITY ||
            strategy[job->segments] <= 0 ||
            (unsigned)strategy[job->segments] > e - 1 - job->doublings) {
            fprintf(stderr, "invalid strategy=%s e=%u index=%u\n", name, e, job->segments);
            return 0;
        }
        job->doublings += (unsigned)strategy[job->segments++];
    }
    /* Fixed curve constants and common input preparation are not timed. */
    pack4(&job->A, fixture->A);
    pack4(&job->A24, fixture->A24);
    pack4(&job->C24, fixture->C24);
    pack4(&job->seed.X, fixture->x);
    pack4(&job->seed.Y, fixture->y);
    pack4(&job->seed.Z, fixture->one);
    /* gluingisogeny receives projective kernel X/Z and already-packed
     * affine xP/yP. Exercise independent non-unit kernel Z coordinates. */
    jac_point_t projective[LANES];
    rescale_points(projective, fixture, 2);
    pack_xz(&job->kernel_X, &job->kernel_Z, projective);
    init_curves(&job->curve_A, &job->inv3, &job->one, fixture);
    return 1;
}
#endif

#if !HD_RADIX52
static void
run_poke_stack(jac_pack_t out[STACK_CAPACITY], const stack_job_t *job)
{
    fp8_t X[STACK_CAPACITY], Z[STACK_CAPACITY];
    fp8_t Xnext[STACK_CAPACITY], Znext[STACK_CAPACITY];
    fp8_t xP, yP;
    xP = job->seed.X;
    yP = job->seed.Y;
    X[0] = job->kernel_X;
    Z[0] = job->kernel_Z;
    STACK_XDBL(&Xnext[0], &Znext[0], &X[0], &Z[0], &job->A24, &job->C24);
    for (unsigned slot = 1; slot <= job->segments; slot++) {
        X[slot] = X[slot - 1];
        Z[slot] = Z[slot - 1];
        Xnext[slot] = Xnext[slot - 1];
        Znext[slot] = Znext[slot - 1];
        for (int j = 0; j < job->strategy[slot - 1]; j++) {
            xDBLADD_4x1x2x1w(&X[slot], &Z[slot], &Xnext[slot], &Znext[slot],
                              &X[0], &Z[0], &job->A24, &job->C24);
        }
    }
    for (unsigned slot = 0; slot <= job->segments; slot++) {
        lift_point_from_y_and_next_4x2x1w(&out[slot].X, &out[slot].Y, &out[slot].Z,
                                          &xP, &yP, &X[slot], &Z[slot],
                                          &Xnext[slot], &Znext[slot], &job->A);
    }
}
#endif

#if !HD_RADIX52
static void
run_poke_stack_packed(jac_pack_t out[STACK_CAPACITY], const stack_job_t *job)
{
    vfp2_t P[STACK_CAPACITY], Q[STACK_CAPACITY], curve;
    /* fp8_t lanes [im0,re0,...,im3,re3] to vfp2_t [X0,Z0,...,X3,Z3]. */
    const __m512i re = VSET(6,14,4,12,2,10,0,8);
    const __m512i im = VSET(7,15,5,13,3,11,1,9);
    for (int i = 0; i < FP51_LIMBS; i++) {
        P[0].re.limb[i] = _mm512_permutex2var_epi64(job->kernel_X.limb[i], re, job->kernel_Z.limb[i]);
        P[0].im.limb[i] = _mm512_permutex2var_epi64(job->kernel_X.limb[i], im, job->kernel_Z.limb[i]);
        curve.re.limb[i] = _mm512_permutex2var_epi64(job->A24.limb[i], re, job->C24.limb[i]);
        curve.im.limb[i] = _mm512_permutex2var_epi64(job->A24.limb[i], im, job->C24.limb[i]);
    }
    xDBL_4x2x1x1w(&Q[0], &P[0], &curve);
    for (unsigned slot = 1; slot <= job->segments; slot++) {
        P[slot] = P[slot-1]; Q[slot] = Q[slot-1];
        for (int j = 0; j < job->strategy[slot-1]; j++)
            xDBLADD_4x2x1x1w(&P[slot], &Q[slot], &P[0], &curve);
    }
    const __m512i x = VSET(15,7,13,5,11,3,9,1);
    const __m512i z = VSET(14,6,12,4,10,2,8,0);
    for (unsigned slot = 0; slot <= job->segments; slot++) {
        fp8_t PX, PZ, QX, QZ;
        for (int i = 0; i < FP51_LIMBS; i++) {
            PX.limb[i] = _mm512_permutex2var_epi64(P[slot].re.limb[i], x, P[slot].im.limb[i]);
            PZ.limb[i] = _mm512_permutex2var_epi64(P[slot].re.limb[i], z, P[slot].im.limb[i]);
            QX.limb[i] = _mm512_permutex2var_epi64(Q[slot].re.limb[i], x, Q[slot].im.limb[i]);
            QZ.limb[i] = _mm512_permutex2var_epi64(Q[slot].re.limb[i], z, Q[slot].im.limb[i]);
        }
        lift_point_from_y_and_next_4x2x1w(&out[slot].X, &out[slot].Y, &out[slot].Z,
                                          &job->seed.X, &job->seed.Y, &PX, &PZ, &QX, &QZ, &job->A);
    }
}
#endif

#if !HD_RADIX52
static void
run_sqisign_stack(jac_pack_t out[STACK_CAPACITY], const stack_job_t *job,
                  double_iter_fn method)
{
    vfp2_t xy[STACK_CAPACITY], tz[STACK_CAPACITY];
    vfp2_t curve_A;
    const __m512i re = VSET(6,4,6,4,2,0,2,0);
    const __m512i im = VSET(7,5,7,5,3,1,3,1);
    for (int i = 0; i < FP51_LIMBS; i++) {
        curve_A.re.limb[i] = VPERMV(re, job->A.limb[i]);
        curve_A.im.limb[i] = VPERMV(im, job->A.limb[i]);
    }
    to_four(&xy[0], &tz[0], &job->seed);
    for (unsigned slot = 1; slot <= job->segments; slot++) {
        method(&xy[slot], &tz[slot], &xy[slot - 1], &tz[slot - 1],
               &curve_A, &job->inv3, &job->one,
               (unsigned)job->strategy[slot - 1]);
    }
    for (unsigned slot = 0; slot <= job->segments; slot++) {
        from_four(&out[slot], &xy[slot], &tz[slot]);
    }
}
#endif

#if !HD_RADIX52
static int
check_stack(const stack_job_t *job)
{
    const double_iter_fn methods[] = {
        NULL, NULL, schedule_dbl_iter, schedule_dblw_iter, schedule_double,
        gluing_dblw_iter
    };
    const char *names[] = {
        "xDBLADD_4x2x1x1w+lift", "xDBLADD_4x1x2x1w+lift", "VectorizedBatchedDBLIter stack",
        "VectorizedBatchedDBLWIter stack", "VectorizedBatchedDoubleIter stack",
        "retained gluing_dblw_iter stack"
    };
    jac_pack_t output[STACK_CAPACITY];
    for (size_t method = 0; method < sizeof(methods) / sizeof(methods[0]); method++) {
        jac_point_t want[LANES];
        memcpy(want, job->fixture->affine, sizeof(want));
        if (method == 0) {
            run_poke_stack_packed(output, job);
        } else if (method == 1) {
            run_poke_stack(output, job);

        } else {
            run_sqisign_stack(output, job, methods[method]);
        }
        for (unsigned slot = 0; slot <= job->segments; slot++) {
            if (slot != 0) {
                for (int j = 0; j < job->strategy[slot - 1]; j++) {
                    for (int lane = 0; lane < LANES; lane++) {
                        DBL(&want[lane], &want[lane], &job->fixture->curve[lane]);
                    }
                }
            }
            if (!compare_jacobian(names[method], &output[slot], want, (int)slot)) {
                fprintf(stderr, "fixture=%s strategy=%s e=%u\n",
                        job->fixture->name, job->strategy_name, job->e);
                return 0;
            }
        }
    }
    return 1;
}
#endif

#if !HD_RADIX52
static int
check_strategies(const schedule_fixture_t *fixture)
{
    const int empty[] = { 0 }, one[] = { 1 }, two[] = { 2 }, multi[] = { 1, 2, 3, 1 };
    const struct {
        const char *name;
        const int *steps;
        unsigned length, e;
    } cases[] = {
        { "empty", empty, 0, 1 }, { "one", one, 1, 2 }, { "two", two, 1, 3 },
        { "multi", multi, 4, 8 },
        { "strategies[2]", strategies[2], sizeof(strategies[2]) / sizeof(int), POWER_OF_2 - 2 },
#if FP51_LIMBS == 9
        { "stragey22", stragey22, sizeof(stragey22) / sizeof(int), POWER_OF_2 - 2 },
#endif
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        stack_job_t job;
        if (!prepare_job(&job, fixture, cases[i].name, cases[i].steps, cases[i].length, cases[i].e) ||
            !check_stack(&job)) {
            return 0;
        }
    }
    return 1;
}
#endif

#if !HD_RADIX52
static int
schedule_check(schedule_fixture_t fixtures[3])
{
    for (int i = 0; i < 2; i++) {
        if (!schedule_fixture(&fixtures[i], i) || !check_doubling(&fixtures[i]) ||
            !check_production_doubling(&fixtures[i]) || !check_add_components(&fixtures[i]) ||
            !check_strategies(&fixtures[i])) {
            return 0;
        }
    }
    /* Mixed lanes catch a curve-wide E0 decision incorrectly applied to
     * other slots. Production permits a distinct curve in each Fp2 slot. */
    fixtures[2] = fixtures[1];
    schedule_fixture_t *mixed = &fixtures[2];
    mixed->name = "mixed_E0_nonzero_A";
    for (int lane = 0; lane < LANES; lane += 2) {
        mixed->curve[lane] = fixtures[0].curve[lane];
        mixed->affine[lane] = fixtures[0].affine[lane];
        mixed->x[lane] = fixtures[0].x[lane];
        mixed->y[lane] = fixtures[0].y[lane];
        mixed->one[lane] = fixtures[0].one[lane];
        mixed->A[lane] = fixtures[0].A[lane];
        mixed->A24[lane] = fixtures[0].A24[lane];
        mixed->C24[lane] = fixtures[0].C24[lane];
    }
    if (!check_doubling(mixed) || !check_production_doubling(mixed) ||
        !check_add_components(mixed) || !check_strategies(mixed))
        return 0;
    return 1;
}
#endif

#endif
