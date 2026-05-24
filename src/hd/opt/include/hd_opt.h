#ifndef HD_OPT_H
#define HD_OPT_H

#include "fp431_vec.h"
#include <curve.h>
#include <hd.h>
#include <stddef.h>

#define HD_OPT_CHAIN_FIXED_SLOTS 3
#define HD_OPT_CHAIN_MAX_STACK 256

typedef struct theta_point_2x52_t {
    /*
     * Channels 7..0:
     *   x0, y0, z0, t0, x1, y1, z1, t1
     */
    vfp2_t c;
} theta_point_2x52_t;

typedef struct theta_point_4x52_t {
    /*
     * Channels 7..0:
     *   xy = x0, y0, x1, y1, x2, y2, x3, y3
     *   zt = z0, t0, z1, t1, z2, t2, z3, t3
     */
    vfp2_t xy;
    vfp2_t zt;
} theta_point_4x52_t;

typedef struct theta_point_4x2x1w52_t {
    /*
     * Direct 4x2x1w form.  Each fp8_52 stores four fp2 values with
     * channels 7..0 = p0.im, p0.re, p1.im, p1.re, p2.im, p2.re, p3.im, p3.re.
     */
    fp8_52 x;
    fp8_52 y;
    fp8_52 z;
    fp8_52 t;
} theta_point_4x2x1w52_t;

typedef struct theta_point_8x52_t {
    /*
     * Each register stores one theta coordinate for eight independent points.
     * Channels 7..0 in x/y/z/t are point0..point7.
     */
    vfp2_t x;
    vfp2_t y;
    vfp2_t z;
    vfp2_t t;
} theta_point_8x52_t;

typedef struct theta_product_point_2x52_t {
    /*
     * left/right are the two multiplication operands for ProductToTheta.
     * Channels 7..0:
     *   left  = p0.x1, p0.x1, p0.z1, p0.z1, p1.x1, p1.x1, p1.z1, p1.z1
     *   right = p0.x2, p0.z2, p0.x2, p0.z2, p1.x2, p1.z2, p1.x2, p1.z2
     */
    vfp2_t left;
    vfp2_t right;
} theta_product_point_2x52_t;

typedef struct theta_change_matrix_2x52_t {
    /*
     * column[j] stores matrix column j for both points.
     * For example, column[0] channels 7..0 are
     * M00, M10, M20, M30, M00, M10, M20, M30.
     */
    vfp2_t column[4];
} theta_change_matrix_2x52_t;

typedef struct theta_product_point_4x52_t {
    /*
     * Two 8x1x1w register groups hold four ProductToTheta inputs.
     * Channels 7..0:
     *   left_xy  = p0.x1, p0.x1, p1.x1, p1.x1, p2.x1, p2.x1, p3.x1, p3.x1
     *   right_xy = p0.x2, p0.z2, p1.x2, p1.z2, p2.x2, p2.z2, p3.x2, p3.z2
     *   left_zt  = p0.z1, p0.z1, p1.z1, p1.z1, p2.z1, p2.z1, p3.z1, p3.z1
     *   right_zt = right_xy
     */
    vfp2_t left_xy;
    vfp2_t right_xy;
    vfp2_t left_zt;
    vfp2_t right_zt;
} theta_product_point_4x52_t;

typedef struct theta_product_montgomery_2x52_t {
    /*
     * Channels 7..0:
     *   point0: X1, Z1, X2, Z2
     *   point1: X1, Z1, X2, Z2
     */
    vfp2_t c;
} theta_product_montgomery_2x52_t;

typedef struct theta_product_montgomery_4x52_t {
    /*
     * p1_xz channels 7..0 = X1_0, Z1_0, X1_1, Z1_1, X1_2, Z1_2, X1_3, Z1_3.
     * p2_xz channels 7..0 = X2_0, Z2_0, X2_1, Z2_1, X2_2, Z2_2, X2_3, Z2_3.
     */
    vfp2_t p1_xz;
    vfp2_t p2_xz;
} theta_product_montgomery_4x52_t;

typedef struct theta_product_montgomery_4x2x1w52_t {
    /* Direct 4x2x1w Montgomery output: four fp2 lanes per coordinate. */
    fp8_52 x1;
    fp8_52 z1;
    fp8_52 x2;
    fp8_52 z2;
} theta_product_montgomery_4x2x1w52_t;

typedef struct theta_product_montgomery_8x52_t {
    /* Each register stores one Montgomery product coordinate for eight points. */
    vfp2_t x1;
    vfp2_t z1;
    vfp2_t x2;
    vfp2_t z2;
} theta_product_montgomery_8x52_t;

typedef struct theta_change_matrix_4x52_t {
    /*
     * xy_column[j] channels 7..0 are M0j, M1j repeated for points 0..3.
     * zt_column[j] channels 7..0 are M2j, M3j repeated for points 0..3.
     */
    vfp2_t xy_column[4];
    vfp2_t zt_column[4];
} theta_change_matrix_4x52_t;

typedef struct theta_dbl_precomp_2x52_t {
    /*
     * Each vfp2_t stores real parts in re.limb[] and imaginary parts in
     * im.limb[]; each fp8_52 limb register uses channels 7..0.
     *
     * dual_products:
     *   re/im channels = YZT0_0, XZT0_0, XYT0_0, XYZ0_0,
     *                    YZT0_1, XZT0_1, XYT0_1, XYZ0_1
     * null_products:
     *   re/im channels = yzt0_0, xzt0_0, xyt0_0, xyz0_0,
     *                    yzt0_1, xzt0_1, xyt0_1, xyz0_1
     */
    vfp2_t dual_products;
    vfp2_t null_products;
} theta_dbl_precomp_2x52_t;

typedef struct theta_chain_eval_point_52t {
    ec_point_52t P1;
    ec_point_52t P2;
} theta_chain_eval_point_52t;

void gluing_product_to_theta_2x(theta_point_2x52_t *out,
                                const theta_product_point_2x52_t *P,
                                const theta_change_matrix_2x52_t *N);
void gluing_codomain_lowlat_1x8x1x1w(vfp2_t *out,
                                     const theta_product_point_2x52_t *P,
                                     const theta_change_matrix_2x52_t *N);
void gluing_eval_special_2x(theta_point_2x52_t *out,
                            const theta_product_point_2x52_t *P,
                            const theta_point_2x52_t *I,
                            const theta_change_matrix_2x52_t *N);
void gluing_eval_components_2x(theta_point_2x52_t *out,
                                const fp8_52 *add_u,
                                const fp8_52 *add_v,
                                const fp8_52 *add_w,
                                const vfp2_t *yyxx,
                                const theta_change_matrix_2x52_t *N);
void gluing_eval_2x(theta_point_2x52_t *out,
                    const fp8_52 *PX,
                    const fp8_52 *PY,
                    const fp8_52 *PZ,
                    const fp8_52 *QX,
                    const fp8_52 *QY,
                    const fp8_52 *QZ,
                    const fp8_52 *A,
                    const vfp2_t *yyxx,
                    const theta_change_matrix_2x52_t *N);
void gluing_product_to_theta_4x(theta_point_4x52_t *out,
                                const theta_product_point_4x52_t *P,
                                const theta_change_matrix_4x52_t *N);
void gluing_changeofbasis_packed_1x8x1x1w(theta_change_matrix_4x52_t *out,
                                          const fp8_52 *K8X,
                                          const fp8_52 *K8Z,
                                          const fp8_52 *A24,
                                          const fp8_52 *C24);
void gluing_changeofbasis_1x8x1x1w(theta_change_matrix_4x52_t *out,
                                   const theta_couple_curve_t *E12,
                                   const theta_couple_point_t *K1_8,
                                   const theta_couple_point_t *K2_8);
void jac_addcomponents_4x2x1w(fp8_52 *U,
                              fp8_52 *V,
                              fp8_52 *W,
                              const fp8_52 *PX,
                              const fp8_52 *PY,
                              const fp8_52 *PZ,
                              const fp8_52 *QX,
                              const fp8_52 *QY,
                              const fp8_52 *QZ,
                              const fp8_52 *A);
void theta_dbl_2x(theta_point_2x52_t *out,
                  const theta_point_2x52_t *P,
                  const theta_dbl_precomp_2x52_t *A);
void theta_precomp_1x8x1x1w(vfp2_t *out,
                            const theta_point_2x52_t *A);
void theta_precomp_1x4x2x1w(fp8_52 *null_products,
                            fp8_52 *dual_products,
                            const fp8_52 *A);
void theta_precomp_1x4x2x1w_3m1s(fp8_52 *null_products,
                                 fp8_52 *dual_products,
                                 const fp8_52 *A);
// Convert one product theta-null point 0_A = V(x,y,z,t) into
// V(A1,C1,A2,C2) for the two Montgomery product factors.
void theta_to_product_1x4x2x1w(fp8_52 *out, const fp8_52 *A);
void theta_product_point_to_montgomery_2x(theta_product_montgomery_2x52_t *out,
                                          const theta_point_2x52_t *P,
                                          const theta_point_2x52_t *A);
void theta_product_point_to_montgomery_4x(theta_product_montgomery_4x52_t *out,
                                          const theta_point_4x52_t *P,
                                          const theta_point_4x52_t *A);
void theta_product_point_to_montgomery_4x2x1w(theta_product_montgomery_4x2x1w52_t *out,
                                              const theta_point_4x2x1w52_t *P,
                                              const theta_point_4x2x1w52_t *A);
void theta_product_point_to_montgomery_8x(theta_product_montgomery_8x52_t *out,
                                          const theta_point_8x52_t *P,
                                          const theta_point_8x52_t *A);
int theta_chain_compute1x(theta_product_montgomery_2x52_t out[3],
                          fp8_52 *out_curve,
                          const ec_point_52t kernel[4],
                          const theta_chain_eval_point_52t eval[6],
                          const ec_curve_52t curve[2],
                          int e,
                          const int *strategy);
void theta_chain_writeback_ec_point_52(ec_point_52t out_curve[2],
                                      ec_point_52t out_point1[6],
                                      ec_point_52t out_point2[6],
                                      const fp8_52 *product_curve,
                                      const theta_product_montgomery_2x52_t product_point[3]);
void theta_codomain_8torsion_1x8x1x1w(theta_point_2x52_t *out,
                                      const theta_point_2x52_t *T,
                                      const theta_point_2x52_t *domain_dual_products,
                                      int bool1,
                                      int bool2);
// Compute the ten splitting-index zero-test candidates for one theta-null point.
// C0 channels 7..0 = U00 | U10 | U20 | U30 | 2U01 | 2U21 | 2U02 | 2U12.
// C1 channels 7..6 = 2U03 | 2U33; lower lanes are unused.
// The cross terms are scaled by 2 and must only be used as zero-test values.
void get_index_splitting_candidates_1x(vfp2_t *C0,
                                       vfp2_t *C1,
                                       const theta_point_2x52_t *A);
// Return 1 if a zero candidate is found, and write the first (i,j) in the
// reference even-index order. Return 0 if none of the ten candidates is zero.
int get_index_splitting_1x(int *out_i,
                           int *out_j,
                           const theta_point_2x52_t *A);
void theta_generic_eval_2x(theta_point_2x52_t *out,
                           const theta_point_2x52_t *P,
                           const theta_point_2x52_t *I);
void theta_generic_eval_4x(theta_point_4x52_t *out,
                           const theta_point_4x52_t *P,
                           const theta_point_4x52_t *I);
void theta_generic_eval_8x(theta_point_8x52_t *out,
                           const theta_point_8x52_t *P,
                           const theta_point_8x52_t *I);

#endif
