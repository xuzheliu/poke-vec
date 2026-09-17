#ifndef HD_OPT_H
#define HD_OPT_H

#include "fp2_51.h"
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
 * Theta point 4x2x1w temporary view: fp8_51 P[THETA_COORDS]
 *   P[THETA_COORD_X/Y/Z/T] stores one coordinate for four points.
 *   Each fp8_51 uses channels 7..0 =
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

typedef struct theta_chain_handoff_51t {
    vfp2_t current_dual_products;
    vfp2_t current_null_products;
    theta_point_2x51_t slots[HD_OPT_CHAIN_FIXED_SLOTS + HD_OPT_CHAIN_MAX_STACK];
    uint16_t level[HD_OPT_CHAIN_MAX_STACK];
    size_t generic_stack_len;
    int strategy_index;
} theta_chain_handoff_51t;

typedef struct theta_chain_gluing_trace_51t {
    theta_point_2x51_t current_null;
    theta_point_2x51_t gluing_I;
} theta_chain_gluing_trace_51t;

int theta_chain_run51(ec_point_51t out_curve[2],
                      ec_point_51t out_point1[6],
                      ec_point_51t out_point2[6],
                      fp2_51t A_aff_out[2],
                      const fp2_51t A_aff_in[2],
                      const fp2_51t A[2],
                      const fp2_51t C[2],
                      const ec_point_51t kernel[4],
                      const ec_point_51t t1m2[2],
                      const theta_chain_eval_point_51t eval[6],
                      int e,
                      const int *strategy);

void gluing_product_to_theta_2x(theta_point_2x51_t *out,
                                const vfp2_t P[THETA_PRODUCT_2X_WORDS],
                                const vfp2_t N[THETA_MATRIX_COLUMNS]);
void gluing_codomain_lowlat_1x8x1x1w(vfp2_t *out,
                                     const vfp2_t P[THETA_PRODUCT_2X_WORDS],
                                     const vfp2_t N[THETA_MATRIX_COLUMNS]);
void gluing_eval_special_2x(theta_point_2x51_t *out,
                            const vfp2_t P[THETA_PRODUCT_2X_WORDS],
                            const theta_point_2x51_t *I,
                            const vfp2_t N[THETA_MATRIX_COLUMNS]);
void gluing_eval_components_2x(theta_point_2x51_t *out,
                                const fp8_51 *add_u,
                                const fp8_51 *add_v,
                                const fp8_51 *add_w,
                                const vfp2_t *yyxx,
                                const vfp2_t N[THETA_MATRIX_COLUMNS]);
void gluing_eval_components_sqisign_2x(theta_point_2x51_t *out,
                                       const fp8_51 *add_u,
                                       const fp8_51 *add_v,
                                       const fp8_51 *add_w,
                                       const vfp2_t *yyxx,
                                       const vfp2_t N[THETA_MATRIX_COLUMNS]);
void gluing_eval_2x(theta_point_2x51_t *out,
                    const fp8_51 *PX,
                    const fp8_51 *PY,
                    const fp8_51 *PZ,
                    const fp8_51 *QX,
                    const fp8_51 *QY,
                    const fp8_51 *QZ,
                    const fp8_51 *A,
                    const vfp2_t *yyxx,
                    const vfp2_t N[THETA_MATRIX_COLUMNS]);
// SQIsign-on-ARM Algorithm 13, including shared Algorithm 11 components.
void VectorizedBatchedGluingEvalBasis(theta_point_2x51_t *out,
                            const fp8_51 *PX,
                            const fp8_51 *PY,
                            const fp8_51 *PZ,
                            const fp8_51 *QX,
                            const fp8_51 *QY,
                            const fp8_51 *QZ,
                            const fp8_51 *A,
                            const vfp2_t *yyxx,
                            const vfp2_t N[THETA_MATRIX_COLUMNS]);
void gluing_eval_sqisign_2x(theta_point_2x51_t *out,
                            const fp8_51 *PX,
                            const fp8_51 *PY,
                            const fp8_51 *PZ,
                            const fp8_51 *QX,
                            const fp8_51 *QY,
                            const fp8_51 *QZ,
                            const fp8_51 *A,
                            const vfp2_t *yyxx,
                            const vfp2_t N[THETA_MATRIX_COLUMNS]);
void gluing_product_to_theta_4x(vfp2_t out[THETA_POINT_4X_WORDS],
                                const vfp2_t P[THETA_PRODUCT_4X_WORDS],
                                const vfp2_t N[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS]);
void gluing_product_to_theta_4x_lazy(vfp2_t out[THETA_POINT_4X_WORDS],
                                     const vfp2_t P[THETA_PRODUCT_4X_WORDS],
                                     const vfp2_t N[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS]);
void gluing_changeofbasis_packed_1x8x1x1w(vfp2_t out[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS],
                                          const fp8_51 *K8X,
                                          const fp8_51 *K8Z,
                                          const fp8_51 *A24,
                                          const fp8_51 *C24);
void gluing_changeofbasis_1x8x1x1w(vfp2_t out[THETA_MATRIX_4X_ROWS][THETA_MATRIX_COLUMNS],
                                   const theta_couple_curve_t *E12,
                                   const theta_couple_point_t *K1_8,
                                   const theta_couple_point_t *K2_8);
void jac_addcomponents_4x2x1w(fp8_51 *U,
                              fp8_51 *V,
                              fp8_51 *W,
                              const fp8_51 *PX,
                              const fp8_51 *PY,
                              const fp8_51 *PZ,
                              const fp8_51 *QX,
                              const fp8_51 *QY,
                              const fp8_51 *QZ,
                              const fp8_51 *A);
void theta_dbl_2x(theta_point_2x51_t *out,
                  const theta_point_2x51_t *P,
                  const vfp2_t *dual_products,
                  const vfp2_t *null_products);
void theta_precomp_1x8x1x1w(vfp2_t *out,
                            const theta_point_2x51_t *A);
void theta_precomp_1x4x2x1w(fp8_51 *null_products,
                            fp8_51 *dual_products,
                            const fp8_51 *A);
void theta_precomp_1x4x2x1w_3m1s(fp8_51 *null_products,
                                 fp8_51 *dual_products,
                                 const fp8_51 *A);
// Convert one product theta-null point 0_A = V(x,y,z,t) into
// V(A1,C1,A2,C2) for the two Montgomery product factors.
void theta_to_product_1x4x2x1w(fp8_51 *out, const fp8_51 *A);
void theta_product_point_to_montgomery_2x(vfp2_t *out,
                                          const theta_point_2x51_t *P,
                                          const theta_point_2x51_t *A);
void theta_product_point_to_montgomery_4x(vfp2_t out[THETA_MONT_4X_WORDS],
                                          const vfp2_t P[THETA_POINT_4X_WORDS],
                                          const vfp2_t A[THETA_POINT_4X_WORDS]);
void theta_product_point_to_montgomery_4x2x1w(fp8_51 out[THETA_MONT_COORDS],
                                              const fp8_51 P[THETA_COORDS],
                                              const fp8_51 A[THETA_COORDS]);
void theta_product_point_to_montgomery_4x2x1w_lazy(fp8_51 out[THETA_MONT_COORDS],
                                                   const fp8_51 P[THETA_COORDS],
                                                   const fp8_51 A[THETA_COORDS]);
void theta_product_point_to_montgomery_8x(vfp2_t out[THETA_MONT_COORDS],
                                          const vfp2_t P[THETA_COORDS],
                                          const vfp2_t A[THETA_COORDS]);
int theta_chain_compute1x(vfp2_t out[HD_OPT_CHAIN_FIXED_SLOTS],
                          fp8_51 *out_curve,
                          const fp8_51 *kernel_X,
                          const fp8_51 *kernel_Z,
                          const fp8_51 *A24,
                          const fp8_51 *C24,
                          const fp8_51 *A_lift,
                          const fp8_51 *xP,
                          const fp8_51 *yP,
                          const theta_chain_eval_point_51t eval[6],
                          int e,
                          const int *strategy);
int gluingisogeny(theta_chain_handoff_51t *handoff,
                  theta_chain_gluing_trace_51t *trace,
                  const fp8_51 *kernel_X,
                  const fp8_51 *kernel_Z,
                  const fp8_51 *A24,
                  const fp8_51 *C24,
                  const fp8_51 *A_lift,
                  const fp8_51 *xP,
                  const fp8_51 *yP,
                  const theta_chain_eval_point_51t eval[6],
                  int e,
                  const int *strategy);
void theta_chain_writeback_ec_point_51(ec_point_51t out_curve[2],
                                       ec_point_51t out_point1[6],
                                       ec_point_51t out_point2[6],
                                       const fp8_51 *product_curve,
                                       const vfp2_t product_point[HD_OPT_CHAIN_FIXED_SLOTS]);
void theta_codomain_8torsion_1x8x1x1w(theta_point_2x51_t *out,
                                      const theta_point_2x51_t *T,
                                      const vfp2_t *domain_dual_products,
                                      int bool1,
                                      int bool2);
void generic_codomain_8torsion1x4x2x1w(theta_point_2x51_t *out,
                                       const theta_point_2x51_t *T,
                                       const vfp2_t *domain_dual_products,
                                       int bool1,
                                       int bool2,
                                       theta_point_2x51_t *I2,
                                       fp8_51 *A4);
// Compute the ten splitting-index zero-test candidates for one theta-null point.
// C0 channels 7..0 = U00 | U10 | U20 | U30 | 2U01 | 2U21 | 2U02 | 2U12.
// C1 channels 7..6 = 2U03 | 2U33; lower lanes are unused.
// The cross terms are scaled by 2 and must only be used as zero-test values.
void get_index_splitting_candidates_1x(vfp2_t *C0,
                                       vfp2_t *C1,
                                       const theta_point_2x51_t *A);
// Candidates are in [0, 2p). Return a ten-bit mask in the reference even-index
// order; bit k is set when candidate k vanishes modulo p.
uint32_t get_index_splitting_zero_mask_1x(const theta_point_2x51_t *A);
// Materialize the four packed matrix rows selected by a ten-bit one-hot mask.
void theta_chain_select_splitting_matrix_2x51(vfp2_t matrix[4],
                                              uint32_t selector);
#ifndef NDEBUG
// Detect an unexpected zero among the six required nonzero coordinates of
// H(S(T1)) | H(S(T2)); input lanes are lazy in [0, 8p).
int splittingdection(const theta_point_2x51_t *HS);
#endif
// Return 1 if a zero candidate is found, and write the first (i,j) in the
// reference even-index order. Return 0 if none of the ten candidates is zero.
int get_index_splitting_1x(int *out_i,
                           int *out_j,
                           const theta_point_2x51_t *A);
void theta_generic_eval_2x(theta_point_2x51_t *out,
                           const theta_point_2x51_t *P,
                           const theta_point_2x51_t *I);
void theta_generic_eval_2x_no_h(theta_point_2x51_t *out,
                                const theta_point_2x51_t *P,
                                const theta_point_2x51_t *I);
void theta_generic_eval_4x_no_h(vfp2_t out[THETA_POINT_4X_WORDS],
                                const vfp2_t P[THETA_POINT_4X_WORDS],
                                const vfp2_t I[THETA_POINT_4X_WORDS]);
void theta_generic_eval_4x(vfp2_t out[THETA_POINT_4X_WORDS],
                           const vfp2_t P[THETA_POINT_4X_WORDS],
                           const vfp2_t I[THETA_POINT_4X_WORDS]);
void theta_generic_eval_8x(vfp2_t out[THETA_COORDS],
                           const vfp2_t P[THETA_COORDS],
                           const vfp2_t I[THETA_COORDS]);
void generic_eval_hp(theta_point_2x51_t slots[],
                     size_t point_count,
                     const theta_point_2x51_t *I);
void generic_eval_hp_no_h(theta_point_2x51_t slots[],
                          size_t point_count,
                          const theta_point_2x51_t *I);

#endif
