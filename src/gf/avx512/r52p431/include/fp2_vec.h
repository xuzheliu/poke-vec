#ifndef FP2_VEC_H
#define FP2_VEC_H

#include "../fp431_vec_params.h"

// 8x1x1 way fp2 add/sub/mul/sqr
void fp2_mul_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void fp2_mul_8x1x1w_2rdc(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
/* Square: carried real <12p and imaginary <8p. The +8p bias makes
 * (re+im)(re-im+8p) nonnegative and <256p^2; 2re*im<192p^2.
 * Both fit pR and return <2p, with exact output/input aliasing. */
void fp2_sqr_8x1x1w(vfp2_t *r, const vfp2_t *a);
/* Integer component sums and fixed-bias differences, without reduction.
 * Inputs are carried and each result must lie in [0,R). Subtract requires
 * 0<=a-b+kp<R for its stated k. Outputs are carried; exact aliases work.
 * Packed 4x2/2x4 callers use mp_add8x1w/mp_subadd8x1w directly. */
void mp2_add_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void mp2_subadd2p_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);
void mp2_subadd4p_8x1x1w(vfp2_t *r, const vfp2_t *a, const vfp2_t *b);

// 4x2x1 way fp2 add/sub/mul/sqr
void fp2_mul_4x2x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_mul_4x2x1w_1rdc(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
/* Same asymmetric square contract as the 8x1x1w entry. */
void fp2_sqr_4x2x1w(fp8_52 *r, const fp8_52 *a);
void fp2_add_4x2x1w_raw(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sub_4x2x1w_add2p(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);

// 2x4x1 way fp2 add/sub/mul/sqr
/* Carried components <12p for multiply and square: component products
 * are <144p^2<pR and each REDC returns <2p. Output is the integer
 * re=REDC(ac)-REDC(bd)+2p, im=REDC(ad)+REDC(bc), both <4p, carried
 * with zero inactive lanes. No conditional subtraction; exact aliases work. */
void fp2_mul_2x4x1w(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sqr_2x4x1w(fp8_52 *r, const fp8_52 *a);
void fp2_add_2x4x1w_raw(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);
void fp2_sub_2x4x1w_add2p(fp8_52 *r, const fp8_52 *a, const fp8_52 *b);

// 2x2x2 way fp2 mul/sqr
/* Multiply: fully carried components <12p; |real numerator|<144p^2,
 * imaginary numerator<288p^2<pR. Square: carried components <4p.
 * Both return components <2p with zero padding and support exact aliases.
 */
void fp2_mul_2x2x2w(fp4_52 *r, const fp4_52 *a, const fp4_52 *b);
void fp2_sqr_2x2x2w(fp4_52 *r, const fp4_52 *a);

#endif // FP2_VEC_H
