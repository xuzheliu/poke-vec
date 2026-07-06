#ifndef FP2_R51_VEC_H
#define FP2_R51_VEC_H

#include "fp648_r51_vec.h"
#include "fp2_51.h"

void fp2_51_add8x1x1(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b);
void fp2_51_sub8x1x1(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b);
void fp2_51_mul8x1x1(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b);
void fp2_51_mul8x1x1_2rdc(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b);
void fp2_51_sqr8x1x1(vfp2_51 *r, const vfp2_51 *a);
void fp2_51_add8x1x1_raw(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b);
void fp2_51_sub8x1x1_add2p(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b);
void fp2_51_sub8x1x1_add4p(vfp2_51 *r, const vfp2_51 *a, const vfp2_51 *b);

void fp2_51_add4x2x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b);
void fp2_51_sub4x2x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b);
void fp2_51_mul4x2x1(fp8_51 *r, const fp8_51 *a, const fp8_51 *b);
void fp2_51_mul4x2x1_1rdc(fp8_51 *r, const fp8_51 *a, const fp8_51 *b);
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
