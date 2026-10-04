#ifndef GLUING_EVAL_H
#define GLUING_EVAL_H
#include "hd_opt.h"
#include "fpx.h"
typedef void (*gluing_core_fn)(theta_point_2x51_t *, const fp8_t *,
    const fp8_t *, const fp8_t *, const vfp2_t *, const vfp2_t *);
void gluing_reference(theta_point_2x51_t *, const fp8_t *, const fp8_t *,
    const fp8_t *, const vfp2_t *, const vfp2_t *);
void gluing_rewrite(theta_point_2x51_t *, const fp8_t *, const fp8_t *,
    const fp8_t *, const vfp2_t *, const vfp2_t *);
void gluing_eval(theta_point_2x51_t *, const fp8_t *, const fp8_t *,
    const fp8_t *, const vfp2_t *, const vfp2_t *, gluing_core_fn);
#endif
