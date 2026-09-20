#ifndef FP2_R51_VEC_H
#define FP2_R51_VEC_H

#include "fp863_r51_vec.h"
#include "fp2_51.h"

void fp2_51_add8x1x1(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b);
void fp2_51_sub8x1x1(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b);
/* Both multiplication implementations accept normalized components <4p and
 * return components <2p. r==a and r==b are supported.
 * The signed real product lies in (-16p^2,16p^2), while the imaginary sum
 * is <32p^2. With R=2^867>27p, the latter needs a final 2p subtraction.
 * Asymmetric <6p times <2p inputs satisfy the same output bound. */
void fp2_51_mul8x1x1(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b);
void fp2_51_mul8x1x1_2rdc(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b);
/* Squaring accepts normalized components <8p, returning re<p and im<2p.
 * R=2^867>27p: (x+y)(x-y+8p)<144p^2, so REDC<7p. The 4p,2p,p
 * corrections in fp8_51_mul are required for this wider input range.
 * r==a is supported. This bound does not extend to general Fp2 multiplication. */
void fp2_51_sqr8x1x1(vfp2_51 *r, const vfp2_51 *a);
void fp2_51_add8x1x1_raw(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b);
void fp2_51_sub8x1x1_add2p(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b);
void fp2_51_sub8x1x1_add4p(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b);

void fp2_51_add4x2x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b);
void fp2_51_sub4x2x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b);
/* Same multiplication ranges and aliasing guarantees as fp2_51_mul8x1x1. */
void fp2_51_mul4x2x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b);
void fp2_51_mul4x2x1_1rdc(fp8_51 *r, const fp8_51 *a, const fp8_51 *b);
/* Same component ranges and aliasing guarantee as fp2_51_sqr8x1x1. */
void fp2_51_sqr4x2x1(fp8_51 *r, const fp8_51 *a);
void fp2_51_add4x2x1_raw(fp8_51 *r, const fp8_51 *a, const fp8_51 *b);
void fp2_51_sub4x2x1_add2p(fp8_51 *r, const fp8_51 *a, const fp8_51 *b);
void fp2_51_sub4x2x1_add4p(fp8_51 *r, const fp8_51 *a, const fp8_51 *b);

void fp2_51_add2x4x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b);
void fp2_51_sub2x4x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b);
void fp2_51_mul2x4x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b);
void fp2_51_sqr2x4x1(fp8_51 *r, const fp8_51 *a);
void fp2_51_add2x4x1_raw(fp8_51 *r, const fp8_51 *a, const fp8_51 *b);
void fp2_51_sub2x4x1_add2p(fp8_51 *r, const fp8_51 *a, const fp8_51 *b);
void fp2_51_sub2x4x1_add4p(fp8_51 *r, const fp8_51 *a, const fp8_51 *b);

void fp2_51_mul2x2x2(fp4_51 *r, const fp4_51 *a, const fp4_51 *b);
void fp2_51_sqr2x2x2(fp4_51 *r, const fp4_51 *a);

#endif
