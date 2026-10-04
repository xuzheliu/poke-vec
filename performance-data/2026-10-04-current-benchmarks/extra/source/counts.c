#include "fpx.h"
unsigned audit_counts[4];
void __real_fp2_mul_8x1x1w(vfp2_t *r,const vfp2_t *a,const vfp2_t *b);
void __wrap_fp2_mul_8x1x1w(vfp2_t *r,const vfp2_t *a,const vfp2_t *b){audit_counts[0]++;__real_fp2_mul_8x1x1w(r,a,b);}
void __real_fp2_sqr_8x1x1w(vfp2_t *r,const vfp2_t *a);
void __wrap_fp2_sqr_8x1x1w(vfp2_t *r,const vfp2_t *a){audit_counts[1]++;__real_fp2_sqr_8x1x1w(r,a);}
void __real_fp2_mul_4x2x1w(fp8_t *r,const fp8_t *a,const fp8_t *b);
void __wrap_fp2_mul_4x2x1w(fp8_t *r,const fp8_t *a,const fp8_t *b){audit_counts[2]++;__real_fp2_mul_4x2x1w(r,a,b);}
void __real_fp2_sqr_4x2x1w(fp8_t *r,const fp8_t *a);
void __wrap_fp2_sqr_4x2x1w(fp8_t *r,const fp8_t *a){audit_counts[3]++;__real_fp2_sqr_4x2x1w(r,a);}
