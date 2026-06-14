#ifndef FP431_VEC_H
#define FP431_VEC_H

/*
 * Compatibility umbrella for existing lvl1 vector-field users.
 *
 * New public headers should include fp2_vec.h or fp431_vec_params.h.  New
 * AVX-512 implementation files that need low-level static helpers should
 * include fp431_vec_impl.h directly.
 */
#include "../include/fp2_vec.h"
#include "fp431_vec_impl.h"

#endif // FP431_VEC_H
