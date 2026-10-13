#ifndef HD_OPT_H
#define HD_OPT_H

#include "fpx.h"
#include <curve.h>
#include <hd.h>
#include <stddef.h>
#include <stdint.h>

#define HD_OPT_CHAIN_FIXED_SLOTS 3
#define HD_OPT_CHAIN_MAX_STACK 256

/*
 * Packed-layout indexes and word counts.  These stay as enum constants so they
 * are C integer constant expressions usable in public array bounds.
 */

/* ProductToTheta 2x product point: two factor streams. */
enum {
    THETA_PRODUCT_LEFT = 0,
    THETA_PRODUCT_RIGHT = 1,
    THETA_PRODUCT_2X_WORDS = 2
};

/* Theta point 4x temporary view: one interleaved xy word and one zt word. */
enum {
    THETA_4X_XY = 0,
    THETA_4X_ZT = 1,
    THETA_POINT_4X_WORDS = 2
};

/* Coordinate-major theta point view used by 4x2x1w and 8x kernels. */
enum {
    THETA_COORD_X = 0,
    THETA_COORD_Y = 1,
    THETA_COORD_Z = 2,
    THETA_COORD_T = 3,
    THETA_COORDS = 4
};

/* ProductToTheta 4x product point: left/right factors split by xy and zt. */
enum {
    THETA_PRODUCT_4X_LEFT_XY = 0,
    THETA_PRODUCT_4X_RIGHT_XY = 1,
    THETA_PRODUCT_4X_LEFT_ZT = 2,
    THETA_PRODUCT_4X_RIGHT_ZT = 3,
    THETA_PRODUCT_4X_WORDS = 4
};

/* ProductToTheta change matrix: rows are split into xy and zt blocks. */
enum {
    THETA_MATRIX_XY = 0,
    THETA_MATRIX_ZT = 1,
    THETA_MATRIX_4X_ROWS = 2,
    THETA_MATRIX_COLUMNS = 4
};

/* Montgomery product 4x output: paired X/Z words for product factors P1/P2. */
enum {
    THETA_MONT_P1_XZ = 0,
    THETA_MONT_P2_XZ = 1,
    THETA_MONT_4X_WORDS = 2
};

/* Montgomery coordinate-major output used by 4x2x1w and 8x kernels. */
enum {
    THETA_MONT_X1 = 0,
    THETA_MONT_Z1 = 1,
    THETA_MONT_X2 = 2,
    THETA_MONT_Z2 = 3,
    THETA_MONT_COORDS = 4
};

typedef struct theta_point_2x51_t {
    /*
     * Channels 7..0:
     *   x0, y0, z0, t0, x1, y1, z1, t1
     */
    vfp2_t c;
} theta_point_2x51_t;

/*
 * Raw HD opt layouts used below:
 *
 * ProductToTheta 2x product point: vfp2_t P[THETA_PRODUCT_2X_WORDS]
 *   P[THETA_PRODUCT_LEFT] channels 7..0 =
 *     p0.x1, p0.x1, p0.z1, p0.z1, p1.x1, p1.x1, p1.z1, p1.z1
 *   P[THETA_PRODUCT_RIGHT] channels 7..0 =
 *     p0.x2, p0.z2, p0.x2, p0.z2, p1.x2, p1.z2, p1.x2, p1.z2
 *
 * ProductToTheta 2x change matrix: vfp2_t N[THETA_MATRIX_COLUMNS]
 *   N[j] stores column j with channels 7..0 =
 *     M0j, M1j, M2j, M3j, M0j, M1j, M2j, M3j
 *
 * Theta point 4x temporary view: vfp2_t P[THETA_POINT_4X_WORDS]
 *   P[THETA_4X_XY] channels 7..0 = x0, y0, x1, y1, x2, y2, x3, y3
 *   P[THETA_4X_ZT] channels 7..0 = z0, t0, z1, t1, z2, t2, z3, t3
 *
 * Theta point 4x2x1w temporary view: fp8_t P[THETA_COORDS]
 *   P[THETA_COORD_X/Y/Z/T] stores one coordinate for four points.
 *   Each fp8_t uses channels 7..0 =
 *     p0.im, p0.re, p1.im, p1.re, p2.im, p2.re, p3.im, p3.re
 *
 * Theta point 8x temporary view: vfp2_t P[THETA_COORDS]
 *   P[THETA_COORD_X/Y/Z/T] stores one coordinate for eight points.
 *   Each vfp2_t uses channels 7..0 = point0..point7.
 *
 * ProductToTheta 4x product point: vfp2_t P[THETA_PRODUCT_4X_WORDS]
 *   P[THETA_PRODUCT_4X_LEFT_XY] channels 7..0 =
 *     p0.x1, p0.x1, p1.x1, p1.x1, p2.x1, p2.x1, p3.x1, p3.x1
 *   P[THETA_PRODUCT_4X_RIGHT_XY] channels 7..0 =
 *     p0.x2, p0.z2, p1.x2, p1.z2, p2.x2, p2.z2, p3.x2, p3.z2
 *   P[THETA_PRODUCT_4X_LEFT_ZT] channels 7..0 =
 *     p0.z1, p0.z1, p1.z1, p1.z1, p2.z1, p2.z1, p3.z1, p3.z1
 *   P[THETA_PRODUCT_4X_RIGHT_ZT] has the same layout as RIGHT_XY.
 *
 * ProductToTheta 4x change matrix: vfp2_t N[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS]
 *   N[THETA_MATRIX_XY][j] channels 7..0 = M0j, M1j repeated for points 0..3
 *   N[THETA_MATRIX_ZT][j] channels 7..0 = M2j, M3j repeated for points 0..3
 *
 * Montgomery product 2x output: vfp2_t product_point
 *   channels 7..0 = point0.X1, point0.Z1, point0.X2, point0.Z2,
 *                   point1.X1, point1.Z1, point1.X2, point1.Z2
 *
 * Montgomery product 4x output: vfp2_t out[THETA_MONT_4X_WORDS]
 *   out[THETA_MONT_P1_XZ] channels 7..0 =
 *     X1_0, Z1_0, X1_1, Z1_1, X1_2, Z1_2, X1_3, Z1_3
 *   out[THETA_MONT_P2_XZ] channels 7..0 =
 *     X2_0, Z2_0, X2_1, Z2_1, X2_2, Z2_2, X2_3, Z2_3
 *
 * Montgomery product 4x2x1w and 8x outputs:
 *   out[THETA_MONT_X1/Z1/X2/Z2] stores one product coordinate.
 *
 * theta_dbl_2x precomputation uses two vfp2_t inputs:
 *   dual_products channels 7..0 =
 *     YZT0_0, XZT0_0, XYT0_0, XYZ0_0, YZT0_1, XZT0_1, XYT0_1, XYZ0_1
 *   null_products channels 7..0 =
 *     yzt0_0, xzt0_0, xyt0_0, xyz0_0, yzt0_1, xzt0_1, xyt0_1, xyz0_1
 */

typedef struct theta_chain_eval_point_51t {
    ec_point_51t P1;
    ec_point_51t P2;
} theta_chain_eval_point_51t;

typedef struct theta_chain_gluing_trace_51t {
    fp8_t first_top_X;
    fp8_t first_top_Z;
    vfp2_t first_N4[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS];
    theta_point_2x51_t first_squared_theta;
    int first_zero_idx;
    int first_forced_default_zero_idx;
} theta_chain_gluing_trace_51t;

typedef struct theta_chain_handoff_51t {
    theta_point_2x51_t current_null;
    vfp2_t current_dual_products;
    vfp2_t current_null_products;
    theta_point_2x51_t gluing_I;
    theta_point_2x51_t slots[HD_OPT_CHAIN_FIXED_SLOTS + HD_OPT_CHAIN_MAX_STACK];
    uint16_t level[HD_OPT_CHAIN_MAX_STACK];
    size_t generic_stack_len;
    int strategy_index;
} theta_chain_handoff_51t;

void gluing_product_to_theta_2x(theta_point_2x51_t *out,
                                const vfp2_t P[THETA_PRODUCT_2X_WORDS],
                                const vfp2_t N[THETA_MATRIX_COLUMNS]);
// squared_theta optionally receives H(S(ProductToTheta(P, N))) for the chain guard.
void gluing_codomain1x8x1x1w(vfp2_t *out,
                       theta_point_2x51_t *squared_theta,
                       const vfp2_t P[THETA_PRODUCT_2X_WORDS],
                       const vfp2_t N[THETA_MATRIX_COLUMNS]);
// P components <4p; I components <2p; N uses the change-of-basis bounds below.
// Carried output components <8p; subsequent theta squaring consumes them directly.
void gluing_eval_special_2x(theta_point_2x51_t *out,
                            const vfp2_t P[THETA_PRODUCT_2X_WORDS],
                            const theta_point_2x51_t *I,
                            const vfp2_t N[THETA_MATRIX_COLUMNS]);
// ADDComponents and yyxx components <2p; N row 0 <3p, other rows <2p.
// The initial 4x4 products may exceed 2p until their column multiplications.
// Carried output components <8p; callers preserve the next consumer's range.
void gluing_eval_components_2x(theta_point_2x51_t *out,
                                const fp8_t *add_u,
                                const fp8_t *add_v,
                                const fp8_t *add_w,
                                const vfp2_t *yyxx,
                                const vfp2_t N[THETA_MATRIX_COLUMNS]);
// Same input component bounds as gluing_eval_components_2x; output <2p.
void gluing_eval_components_sqisign_2x(theta_point_2x51_t *out,
                                       const fp8_t *add_u,
                                       const fp8_t *add_v,
                                       const fp8_t *add_w,
                                       const vfp2_t *yyxx,
                         const vfp2_t N[THETA_MATRIX_COLUMNS]);
// Same output range <8p as gluing_eval_components_2x.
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
// SQIsign-on-ARM Algorithm 13, including shared Algorithm 11 components.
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
void gluing_product_to_theta_4x(vfp2_t out[THETA_POINT_4X_WORDS],
                                const vfp2_t P[THETA_PRODUCT_4X_WORDS],
                                const vfp2_t N[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS]);
void gluing_product_to_theta_4x_lazy(vfp2_t out[THETA_POINT_4X_WORDS],
                                     const vfp2_t P[THETA_PRODUCT_4X_WORDS],
                                     const vfp2_t N[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS]);
// Writes N[col] lanes 7..0 = M0j|M1j|M2j|M3j repeated for two points.
// Fully carried Montgomery components: M0j <3p; M1j, M2j, M3j <2p.
void changeofbasis_1x8x1x1w(vfp2_t out[THETA_MATRIX_COLUMNS],
                         const fp8_t *K8X,
                         const fp8_t *K8Z,
                         const fp8_t *A24,
                         const fp8_t *C24);
void jac_addcomponents_4x2x1w(fp8_t *U,
                              fp8_t *V,
                              fp8_t *W,
                              const fp8_t *PX,
                              const fp8_t *PY,
                              const fp8_t *PZ,
                              const fp8_t *QX,
                              const fp8_t *QY,
                              const fp8_t *QZ,
                              const fp8_t *A);
// P <8p; dual_products and null_products are precomputation outputs <2p.
void theta_dbl_2x(theta_point_2x51_t *out,
                  const theta_point_2x51_t *P,
                  const vfp2_t *dual_products,
                  const vfp2_t *null_products);
void theta_precomp_1x8x1x1w(vfp2_t *out,
                            const theta_point_2x51_t *A);
void theta_precomp_1x4x2x1w(fp8_t *null_products,
                            fp8_t *dual_products,
                            const fp8_t *A);
// Carried A components <4p; outputs <2p. The chain reduces its <8p H4 output.
void theta_precomp_1x4x2x1w_3m1s(fp8_t *null_products,
                                 fp8_t *dual_products,
                                 const fp8_t *A);
// Convert one product theta-null point 0_A = V(x,y,z,t) into
// V(A1,C1,A2,C2) for the two Montgomery product factors.
// Inputs <4p; carried outputs <2p, including zero and noncanonical inputs.
// A1=-2*(x^4+y^4), C1=x^4-y^4, A2=-2*(y^4+t^4), C2=y^4-t^4.
void theta_to_product_1x4x2x1w(fp8_t *out, const fp8_t *A);
// Carried P <Ap and frame <Bp, A,B <=12 and AB <=24; output <2p.
// The chain uses P <8p and a shared frame <2p; exact output/input aliases work.
void theta_product_point_to_montgomery_2x(vfp2_t *out,
                                          const theta_point_2x51_t *P,
                                          const theta_point_2x51_t *A);
void theta_product_point_to_montgomery_4x(vfp2_t out[THETA_MONT_4X_WORDS],
                                          const vfp2_t P[THETA_POINT_4X_WORDS],
                                          const vfp2_t A[THETA_POINT_4X_WORDS]);
void theta_product_point_to_montgomery_4x2x1w(fp8_t out[THETA_MONT_COORDS],
                                              const fp8_t P[THETA_COORDS],
                                              const fp8_t A[THETA_COORDS]);
void theta_product_point_to_montgomery_4x2x1w_lazy(fp8_t out[THETA_MONT_COORDS],
                                                   const fp8_t P[THETA_COORDS],
                                                   const fp8_t A[THETA_COORDS]);
void theta_product_point_to_montgomery_8x(vfp2_t out[THETA_MONT_COORDS],
                                          const vfp2_t P[THETA_COORDS],
                                          const vfp2_t A[THETA_COORDS]);
int theta_chain_compute1x(vfp2_t out[HD_OPT_CHAIN_FIXED_SLOTS],
                          fp8_t *out_curve,
                          const fp8_t *kernel_X,
                          const fp8_t *kernel_Z,
                          const fp8_t *A24,
                          const fp8_t *C24,
                          const fp8_t *A_lift,
                          const fp8_t *xP,
                          const fp8_t *yP,
                          const theta_chain_eval_point_51t eval[6],
                          int e,
                          const int *strategy);
int gluingisogeny(theta_chain_handoff_51t *handoff,
                  theta_chain_gluing_trace_51t *trace,
                                     const fp8_t *kernel_X,
                                     const fp8_t *kernel_Z,
                                     const fp8_t *A24,
                                     const fp8_t *C24,
                                     const fp8_t *A_lift,
                                     const fp8_t *xP,
                                     const fp8_t *yP,
                                     const theta_chain_eval_point_51t eval[6],
                                     int e,
                                     const int *strategy);
void theta_codomain_8torsion_1x8x1x1w(theta_point_2x51_t *out,
                                      const theta_point_2x51_t *T,
                                      const vfp2_t *domain_dual_products,
                                      int bool1,
                                      int bool2);
// T components <8p when bool1 == 0; <2p when bool1 != 0 starts with H4.
void generic_codomain_8torsion1x4x2x1w(theta_point_2x51_t *out,
                                          const theta_point_2x51_t *T,
                                          const vfp2_t *domain_dual_products,
                                          int bool1,
                                          int bool2,
                                          theta_point_2x51_t *I2,
                                          fp8_t *A4);
// Compute the ten splitting-index zero-test candidates for one theta-null point.
// C0 channels 7..0 = U00 | U10 | U20 | U30 | 2U01 | 2U21 | 2U02 | 2U12.
// C1 channels 7..6 = 2U03 | 2U33; lower lanes are unused.
// The cross terms are scaled by 2 and must only be used as zero-test values.
// Input A components must be <2p.
void get_index_splitting_candidates_1x(vfp2_t *C0,
                                       vfp2_t *C1,
                                       const theta_point_2x51_t *A);
// Candidates are in [0, 2p). Return a ten-bit mask in reference order.
uint32_t get_index_splitting_zero_mask_1x(const theta_point_2x51_t *A);
void theta_chain_select_splitting_matrix_2x51(vfp2_t matrix[4],
                                              uint32_t selector);
// Return 1 if a zero candidate is found, and write the first (i,j) in the
// reference even-index order. Return 0 if none of the ten candidates is zero.
#ifndef NDEBUG
// Detect an unexpected zero among the six required nonzero coordinates of
// H(S(T1)) | H(S(T2)); input lanes have already been reduced to [0, 4p).
int splittingdection(const theta_point_2x51_t *HS);
int get_index_splitting_is_unique_1x(const theta_point_2x51_t *A);
#endif
// General evaluation accepts P and I components <8p. Squaring consumes P
// directly; I and the Hadamard result are reduced before general multiplication.
void generic_eval_2x(theta_point_2x51_t *out,
                           const theta_point_2x51_t *P,
                           const theta_point_2x51_t *I);
void generic_eval_2x_no_h(theta_point_2x51_t *out,
                                const theta_point_2x51_t *P,
                                const theta_point_2x51_t *I);
void generic_eval_4x_no_h(vfp2_t out[THETA_POINT_4X_WORDS],
                                const vfp2_t P[THETA_POINT_4X_WORDS],
                                const vfp2_t I[THETA_POINT_4X_WORDS]);
void generic_eval_4x(vfp2_t out[THETA_POINT_4X_WORDS],
                           const vfp2_t P[THETA_POINT_4X_WORDS],
                           const vfp2_t I[THETA_POINT_4X_WORDS]);
void generic_eval_8x(vfp2_t out[THETA_COORDS],
                           const vfp2_t P[THETA_COORDS],
                           const vfp2_t I[THETA_COORDS]);
// Protocol entries: P <8p, I <2p; multiplication consumes H(S(P)) <8p directly.
// Contract its imaginary result before H4, or at the <2p no-H output boundary.
void generic_eval_hp_2p(theta_point_2x51_t slots[], size_t point_count,
                        const theta_point_2x51_t *I);
void generic_eval_hp_no_h_2p(theta_point_2x51_t slots[], size_t point_count,
                             const theta_point_2x51_t *I);
// General batch entries accept I <8p and contract it once before batching.
void generic_eval_hp(theta_point_2x51_t slots[],
                     size_t point_count,
                     const theta_point_2x51_t *I);
void generic_eval_hp_no_h(theta_point_2x51_t slots[],
                          size_t point_count,
                          const theta_point_2x51_t *I);

/* H4 on two points, lanes 7..0 = x0,y0,z0,t0,x1,y1,z1,t1.
 * Carried inputs <2p give carried outputs <8p. The three difference
 * coordinates have bias 4p; X is the ordinary sum. Exact aliasing is valid.
 * Select the subtraction direction before carrying, so sums/differences
 * share one signed carry per layer in their final lane positions. */
static inline void
theta_hadamard_2x(vfp2_t *r, const vfp2_t *a)
{
    const __m512i swap = VSET(6, 7, 4, 5, 2, 3, 0, 1);
    const __m512i cross = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i mask = FP51_VEC_MASK;

    for (int part = 0; part < 2; part++) {
        const fp8_t *A = part ? &a->im : &a->re;
        fp8_t *R = part ? &r->im : &r->re;
        __m512i c0 = VZERO, c1 = VZERO;

        for (int i = 0; i < FP51_LIMBS; i++) {
            const __m512i x = A->limb[i];
            __m512i y = VPERMV(swap, x);
            __m512i u = VMSUB(x, 0x55, VSET1(P51_X2[i]), x);
            u = VADD(u, y);
            u = VADD(u, c0);
            c0 = VSRA(u, FP51_RADIX);
            const __m512i h = VAND(u, mask);   // x+y,x-y+2p,z+t,z-t+2p

            y = VPERMV(cross, h);
            u = VMSUB(h, 0x33, VSET1(P51_X4[i]), h);
            u = VADD(u, y);
            u = VADD(u, c1);
            c1 = VSRA(u, FP51_RADIX); R->limb[i] = VAND(u, mask);
        }
    }
}

/* One H4 in 4x2x1w: lanes 7..0 = xi,xr,yi,yr,zi,zr,ti,tr.
 * Same <2p -> <8p range, 4p biases and exact-alias contract as above. */
static inline void
theta_hadamard_4x2x1w(fp8_t *r, const fp8_t *a)
{
    const __m512i swap = VSET(5, 4, 7, 6, 1, 0, 3, 2);
    const __m512i cross = VSET(3, 2, 1, 0, 7, 6, 5, 4);
    const __m512i mask = FP51_VEC_MASK;
    __m512i c0 = VZERO, c1 = VZERO;

    for (int i = 0; i < FP51_LIMBS; i++) {
        const __m512i x = a->limb[i];
        __m512i y = VPERMV(swap, x);
        __m512i u = VMSUB(x, 0x33, VSET1(P51_X2[i]), x);
        u = VADD(u, y);
        u = VADD(u, c0);
        c0 = VSRA(u, FP51_RADIX);
        const __m512i h = VAND(u, mask);

        y = VPERMV(cross, h);
        u = VMSUB(h, 0x0f, VSET1(P51_X4[i]), h);
        u = VADD(u, y);
        u = VADD(u, c1);
        c1 = VSRA(u, FP51_RADIX); r->limb[i] = VAND(u, mask);
    }
}

#endif
