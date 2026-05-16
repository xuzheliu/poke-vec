#ifndef HD_OPT_H
#define HD_OPT_H

#include "fp431_vec.h"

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
void theta_codomain_8torsion_1x8x1x1w(theta_point_2x52_t *out,
                                      const theta_point_2x52_t *T,
                                      const theta_point_2x52_t *domain_dual_products,
                                      int bool1,
                                      int bool2);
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
