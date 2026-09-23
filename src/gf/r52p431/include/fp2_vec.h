#ifndef FP2_VEC_H
#define FP2_VEC_H

#include "../fp431_vec_params.h"

// 8x1x1 way fp2 add/sub/mul/sqr
void fp2_add_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_sub_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_mul_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_mul_8x1x1w_2rdc(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_sqr_8x1x1w(vfp2_t *r, const vfp2_t *a);
void fp2_add_8x1x1w_raw(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_sub_8x1x1w_add2p(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_sub_8x1x1w_add4p(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);

// 4x2x1 way fp2 add/sub/mul/sqr
void fp2_add_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sub_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_mul_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_mul_4x2x1w_1rdc(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sqr_4x2x1w(fp8_52 *r, const fp8_52 *a);
void fp2_add_4x2x1w_raw(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sub_4x2x1w_add2p(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sub_4x2x1w_add4p(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);

// 2x4x1 way fp2 add/sub/mul/sqr
void fp2_add_2x4x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sub_2x4x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_mul_2x4x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sqr_2x4x1w(fp8_52 *r, const fp8_52 *a);
void fp2_add_2x4x1w_raw(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sub_2x4x1w_add2p(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sub_2x4x1w_add4p(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);

// 2x2x2 way fp2 mul/sqr
/* Fully carried components <4p; output components <2p with zero padding.
 * Both operations support output/input aliasing.
 */
void fp2_mul_2x2x2w(fp4_52 *r, const fp4_52 *a, const fp4_52 *b);
void fp2_sqr_2x2x2w(fp4_52 *r, const fp4_52 *a);

#endif // FP2_VEC_H
